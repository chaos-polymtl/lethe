# SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

"""
Renders the results of the Galton board example with Blender (version 5 or
newer), as a sequence of PNG frames.

The board does not move: it is built from board_params.py. Only the particles
are read from the simulation results.

Usage:
    blender --background --factory-startup --python render_galton_board.py

Options are given after a double dash. For example, to render one frame out of 30:
    blender --background --factory-startup --python render_galton_board.py -- --stride 30

The frames are assembled into a video with:
    ffmpeg -framerate 30 -i frames/frame_%04d.png -c:v libx264 -pix_fmt yuv420p \
        -crf 18 galton-board.mp4
"""

import argparse
import base64
import colorsys
import math
import sys
import xml.etree.ElementTree as ET
import zlib
from pathlib import Path

import bpy
import numpy as np
from mathutils import Vector

EXAMPLE_DIR = Path(__file__).resolve().parent
LOGO = EXAMPLE_DIR.parents[2] / "logo" / "lethe-logo-white-without-bkgd.png"

sys.path.insert(0, str(EXAMPLE_DIR))
import board_params as bp  # noqa: E402

# Height of the camera view and of its center
VIEW_HEIGHT = 1.15 * bp.y_top
VIEW_CENTER = 0.46 * bp.y_top


# ------------------------------------------------------------------------------
# Simulation results
# ------------------------------------------------------------------------------

def decode_array(data_array):
    """Decode a compressed VTK array: a base64 header, followed by base64 data.

    The header contains the number of blocks, the block size, the size of the
    last block and the compressed size of each block.
    """
    text = data_array.text.strip()
    n_blocks = np.frombuffer(base64.b64decode(text[:8]), "<u4", count=1)[0]
    header_length = 4 * math.ceil(4 * (3 + n_blocks) / 3)
    header = np.frombuffer(base64.b64decode(text[:header_length]), "<u4")
    data = base64.b64decode(text[header_length:])

    ends = np.cumsum(header[3:3 + n_blocks], dtype=int)
    starts = [0, *ends[:-1]]
    blocks = [zlib.decompress(data[i:j]) for i, j in zip(starts, ends)]
    return np.frombuffer(b"".join(blocks), data_array.get("type").lower())


def read_particles(pvtu_file):
    """Return the ID and the position of all the particles."""
    ids = [np.empty(0, int)]
    positions = [np.empty((0, 3))]
    for source in ET.parse(pvtu_file).iterfind(".//Piece"):
        vtu = ET.parse(pvtu_file.parent / source.get("Source"))
        # There is one piece per MPI process
        for piece in vtu.iterfind(".//Piece"):
            if int(piece.get("NumberOfPoints")) == 0:
                continue
            ids.append(decode_array(
                piece.find("PointData/DataArray[@Name='ID']")).astype(int))
            positions.append(decode_array(
                piece.find("Points/DataArray")).reshape(-1, 3))
    return np.concatenate(ids), np.concatenate(positions)


def list_outputs(pvd_file):
    """Return the .pvtu file of every output, in chronological order."""
    return [pvd_file.parent / dataset.get("file")
            for dataset in ET.parse(pvd_file).iterfind(".//DataSet")]


# ------------------------------------------------------------------------------
# Scene
# ------------------------------------------------------------------------------

def to_blender(x, y, z):
    """The vertical axis is y in the simulation and z in Blender."""
    return Vector((x, -z, y))


def add_object(name, data):
    obj = bpy.data.objects.new(name, data)
    bpy.context.scene.collection.objects.link(obj)
    return obj


def look_at(obj, target):
    obj.rotation_euler = (target - obj.location).to_track_quat("-Z", "Y").to_euler()


def make_material(name, color=(1, 1, 1), **properties):
    material = bpy.data.materials.new(name)
    inputs = material.node_tree.nodes["Principled BSDF"].inputs
    inputs["Base Color"].default_value = (*color, 1)
    for key, value in properties.items():
        inputs[key.replace("_", " ")].default_value = value
    return material


def add_plate(name, start, end, width, material):
    """Add a plate from start to end (x, y), which covers the board thickness."""
    start, end = Vector(start), Vector(end)
    normal = (end - start).orthogonal().normalized() * width / 2
    corners = [start - normal, end - normal, end + normal, start + normal]
    vertices = [to_blender(*c, z) for z in (0, bp.thickness) for c in corners]
    faces = [(0, 1, 2, 3), (7, 6, 5, 4),
             (0, 4, 5, 1), (1, 5, 6, 2), (2, 6, 7, 3), (3, 7, 4, 0)]
    mesh = bpy.data.meshes.new(name)
    mesh.from_pydata(vertices, [], faces)
    mesh.materials.append(material)
    add_object(name, mesh)


def add_board():
    peg_material = make_material("peg", (0.68, 0.69, 0.72),
                                 Metallic=0.6, Roughness=0.55)
    plate_material = make_material("plate", (0.08, 0.08, 0.10),
                                   Metallic=0.3, Roughness=0.5)

    # All the pegs share the mesh of the first one
    bpy.ops.mesh.primitive_cylinder_add(vertices=64, radius=bp.peg_radius,
                                        depth=bp.thickness,
                                        rotation=(math.pi / 2, 0, 0))
    first_peg = bpy.context.object
    bpy.ops.object.shade_auto_smooth()
    first_peg.data.materials.append(peg_material)
    for i, (x, y) in enumerate(bp.peg_centers):
        peg = first_peg if i == 0 else first_peg.copy()
        if i > 0:
            bpy.context.scene.collection.objects.link(peg)
        peg.location = to_blender(x, y, bp.thickness / 2)

    for x in bp.divider_x:
        add_plate("divider", (x, 0), (x, bp.bin_height), 0.0025, plate_material)

    for side in (-1, 1):
        add_plate("funnel", (side * bp.half_W, bp.y_funnel_mouth),
                  (side * bp.funnel_throat_half_width, bp.y_funnel_throat),
                  0.0018, plate_material)


def add_backdrop():
    """Plane behind the board, lighter at the bottom than at the top."""
    material = make_material("backdrop", Roughness=0.9)
    nodes, links = material.node_tree.nodes, material.node_tree.links
    coordinates = nodes.new("ShaderNodeTexCoord")
    separate = nodes.new("ShaderNodeSeparateXYZ")
    ramp = nodes.new("ShaderNodeValToRGB")
    ramp.color_ramp.elements[0].color = (0.10, 0.10, 0.115, 1)
    ramp.color_ramp.elements[1].color = (0.008, 0.009, 0.016, 1)
    links.new(coordinates.outputs["Generated"], separate.inputs["Vector"])
    links.new(separate.outputs["Y"], ramp.inputs["Fac"])
    links.new(ramp.outputs["Color"],
              nodes["Principled BSDF"].inputs["Base Color"])

    bpy.ops.mesh.primitive_plane_add(size=1.5 * VIEW_HEIGHT,
                                     location=to_blender(0, VIEW_CENTER, -0.002),
                                     rotation=(math.pi / 2, 0, 0))
    bpy.context.object.data.materials.append(material)


def add_camera():
    data = bpy.data.cameras.new("camera")
    data.type = "ORTHO"
    data.sensor_fit = "VERTICAL"
    data.ortho_scale = VIEW_HEIGHT
    camera = add_object("camera", data)

    # Slightly turned, to give some depth to the board
    yaw, pitch = math.radians(8), math.radians(3)
    direction = Vector((math.sin(yaw) * math.cos(pitch),
                        math.cos(yaw) * math.cos(pitch), math.sin(pitch)))
    target = to_blender(0, VIEW_CENTER, bp.thickness / 2)
    camera.location = target - 3 * direction
    look_at(camera, target)
    bpy.context.scene.camera = camera


def add_lights():
    # Name, position, power [W], size, color
    lights = [("key", (0, 0.32, 0.72), 3.0, 0.33, (1, 1, 1)),
              ("rim", (0.24, 0.50, -0.36), 1.5, 0.22, (0.75, 0.82, 1)),
              ("fill", (-0.20, 0.25, 0.54), 0.8, 0.30, (1, 0.95, 0.85))]
    for name, position, power, size, color in lights:
        data = bpy.data.lights.new(name, "AREA")
        data.energy, data.size, data.color = power, size, color
        light = add_object(name, data)
        light.location = to_blender(*position)
        look_at(light, to_blender(0, 0.42 * bp.y_top, bp.thickness / 2))

    world = bpy.data.worlds.new("world")
    world.node_tree.nodes["Background"].inputs["Color"].default_value = (
        0.008, 0.009, 0.016, 1)
    bpy.context.scene.world = world


def add_particles(n_particles):
    """Add one hidden sphere per particle, colored by order of insertion."""
    material = make_material("particle", Roughness=0.25, Coat_Weight=0.3,
                             Coat_Roughness=0.1)
    info = material.node_tree.nodes.new("ShaderNodeObjectInfo")
    material.node_tree.links.new(
        info.outputs["Color"],
        material.node_tree.nodes["Principled BSDF"].inputs["Base Color"])

    bpy.ops.mesh.primitive_ico_sphere_add(subdivisions=3, radius=bp.dp / 2)
    template = bpy.context.object
    template.hide_render = True
    template.data.shade_smooth()
    template.data.materials.append(material)

    particles = []
    for i in range(n_particles):
        particle = add_object(f"particle_{i}", template.data)
        hue = 0.8 * i / n_particles
        particle.color = (*colorsys.hsv_to_rgb(hue, 0.75, 1), 1)
        particle.hide_render = True
        particles.append(particle)
    return particles


def add_gaussian(positions):
    """Add the Gaussian which has the mean and the standard deviation of the
    final position of the particles."""
    x, y = positions[:, 0], positions[:, 1]
    mean, sigma = x.mean(), x.std()

    # Convert a number of particles per bin into a height with the fullest bin
    bins = ((x + bp.half_W) / bp.bin_pitch).astype(int)
    count = np.bincount(bins)
    height_per_particle = y[bins == count.argmax()].max() / count.max()
    peak = (len(x) * bp.bin_pitch / (sigma * math.sqrt(2 * math.pi))
            * height_per_particle)

    color = (1, 0.78, 0.25)
    curve = bpy.data.curves.new("gaussian", "CURVE")
    curve.dimensions = "3D"
    curve.bevel_depth = 0.0012
    curve.materials.append(make_material("gaussian", color,
                                         Emission_Color=(*color, 1),
                                         Emission_Strength=1.2))
    x_curve = np.linspace(-bp.half_W, bp.half_W, 200)
    spline = curve.splines.new("POLY")
    spline.points.add(len(x_curve) - 1)
    for point, x_i in zip(spline.points, x_curve):
        y_i = peak * math.exp(-(x_i - mean)**2 / (2 * sigma**2))
        point.co = (*to_blender(x_i, y_i, bp.thickness + 0.004), 1)
    return add_object("gaussian", curve)


# ------------------------------------------------------------------------------
# Rendering
# ------------------------------------------------------------------------------

def configure_render(engine, samples, resolution):
    scene = bpy.context.scene
    scene.render.resolution_x, scene.render.resolution_y = resolution
    scene.render.image_settings.file_format = "PNG"
    scene.view_settings.look = "AgX - High Contrast"
    if engine == "cycles":
        scene.render.engine = "CYCLES"
        scene.cycles.samples = samples
        scene.cycles.use_denoising = True
    else:
        scene.render.engine = "BLENDER_EEVEE"
        scene.eevee.taa_render_samples = samples
        scene.eevee.use_raytracing = True


def add_logo(resolution):
    """Add the Lethe logo to the top right corner of every frame."""
    tree = bpy.data.node_groups.new("logo", "CompositorNodeTree")
    tree.interface.new_socket("Image", in_out="OUTPUT",
                              socket_type="NodeSocketColor")
    bpy.context.scene.compositing_node_group = tree

    render = tree.nodes.new("CompositorNodeRLayers")
    logo = tree.nodes.new("CompositorNodeImage")
    logo.image = bpy.data.images.load(str(LOGO))
    scale = tree.nodes.new("CompositorNodeScale")
    translate = tree.nodes.new("CompositorNodeTranslate")
    overlay = tree.nodes.new("CompositorNodeAlphaOver")
    output = tree.nodes.new("NodeGroupOutput")

    width, height = resolution
    logo_width, logo_height = logo.image.size
    factor = 0.035 * height / logo_height
    scale.inputs["X"].default_value = factor
    scale.inputs["Y"].default_value = factor
    translate.inputs["X"].default_value = 0.47 * width - factor * logo_width / 2
    translate.inputs["Y"].default_value = 0.47 * height - factor * logo_height / 2

    tree.links.new(logo.outputs["Image"], scale.inputs["Image"])
    tree.links.new(scale.outputs["Image"], translate.inputs["Image"])
    tree.links.new(render.outputs["Image"], overlay.inputs["Background"])
    tree.links.new(translate.outputs["Image"], overlay.inputs["Foreground"])
    tree.links.new(overlay.outputs["Image"], output.inputs[0])


def parse_arguments():
    parser = argparse.ArgumentParser(prog="render_galton_board.py")
    parser.add_argument("--start", type=int, default=0,
                        help="first simulation output to render")
    parser.add_argument("--end", type=int,
                        help="simulation output at which to stop")
    parser.add_argument("--stride", type=int, default=3,
                        help="render one simulation output out of STRIDE")
    parser.add_argument("--engine", choices=["eevee", "cycles"], default="eevee")
    parser.add_argument("--samples", type=int, default=32)
    parser.add_argument("--resolution", type=int, nargs=2, default=[1080, 1350],
                        metavar=("WIDTH", "HEIGHT"))
    parser.add_argument("--gaussian-frames", type=int, default=100,
                        help="number of final frames which show the Gaussian")
    parser.add_argument("--output", type=Path, default=EXAMPLE_DIR / "frames")
    parser.add_argument("--overwrite", action="store_true",
                        help="render the frames which already exist")
    arguments = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []
    return parser.parse_args(arguments)


def main():
    args = parse_arguments()
    outputs = list_outputs(EXAMPLE_DIR / "output" / "galton-board.pvd")
    final_ids, final_positions = read_particles(outputs[-1])

    bpy.ops.wm.read_factory_settings(use_empty=True)
    configure_render(args.engine, args.samples, args.resolution)
    add_logo(args.resolution)
    add_board()
    add_backdrop()
    add_camera()
    add_lights()
    particles = add_particles(final_ids.max() + 1)
    gaussian = add_gaussian(final_positions)

    outputs = outputs[args.start:args.end:args.stride]
    for i, pvtu_file in enumerate(outputs):
        frame = args.output.resolve() / f"frame_{i:04d}.png"
        if frame.exists() and not args.overwrite:
            continue

        ids, positions = read_particles(pvtu_file)
        for particle_id, position in zip(ids, positions):
            particles[particle_id].location = to_blender(*position)
            particles[particle_id].hide_render = False
        gaussian.hide_render = i < len(outputs) - args.gaussian_frames

        bpy.context.scene.render.filepath = str(frame)
        bpy.ops.render.render(write_still=True)
        print(f"Frame {i + 1}/{len(outputs)}: {len(ids)} particles")


if __name__ == "__main__":
    main()
