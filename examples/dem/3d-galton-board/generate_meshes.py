#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

"""
Generates the surface meshes of the solid objects: pegs.msh, funnel.msh and
dividers.msh. It also prints the grid arguments of the background mesh, to be
used in the mesh subsection of galton-board.prm.

Requires the Gmsh Python module (pip install gmsh).

Usage: python3 generate_meshes.py
"""

import math

import gmsh

import board_params as bp

occ = gmsh.model.occ

# Number of elements along the height and the thickness of the flat plates
n_plate_elements = 6

# Number of facets around a peg and of elements along its axis. More elements
# slow down the simulation.
n_peg_facets = 24
n_peg_layers = 3


def add_peg(x, y):
    """Lateral surface of a cylinder of axis z."""
    circle = occ.addCircle(x, y, 0, bp.peg_radius)
    occ.extrude([(1, circle)], 0, 0, bp.thickness, numElements=[n_peg_layers])
    occ.synchronize()
    gmsh.model.mesh.setTransfiniteCurve(circle, n_peg_facets + 1)


def add_plate(x0, y0, x1, y1):
    """Flat plate which goes from (x0, y0) to (x1, y1)."""
    line = occ.addLine(occ.addPoint(x0, y0, 0), occ.addPoint(x1, y1, 0))
    occ.extrude([(1, line)], 0, 0, bp.thickness, numElements=[n_plate_elements])
    occ.synchronize()
    gmsh.model.mesh.setTransfiniteCurve(line, n_plate_elements + 1)


def write_mesh(file_name):
    """Mesh the surfaces of the current model, write them and clear the model."""
    occ.synchronize()

    # Only the elements of physical groups are written. Lethe requires a mesh
    # made of triangles only, without the lines used to build the surfaces.
    surfaces = [tag for _, tag in gmsh.model.getEntities(2)]
    gmsh.model.addPhysicalGroup(2, surfaces, 1)
    gmsh.model.mesh.generate(2)
    gmsh.write(file_name)
    print(f"{file_name} written ({len(surfaces)} surfaces)")
    gmsh.clear()


gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)

for x, y in bp.peg_centers:
    add_peg(x, y)
write_mesh("pegs.msh")

for side in (-1, 1):
    add_plate(side * bp.half_W, bp.y_funnel_mouth,
              side * bp.funnel_throat_half_width, bp.y_funnel_throat)
write_mesh("funnel.msh")

for x in bp.divider_x:
    add_plate(x, 0, x, bp.bin_height)
write_mesh("dividers.msh")

gmsh.finalize()

# Background mesh: the cells must be larger than the particles
cell_size = 3 * bp.dp
n_x = round(2 * bp.half_W / cell_size)
n_y = round(bp.y_top / cell_size)
n_z = 3
print(f"grid arguments = {n_x}, {n_y}, {n_z} : {-bp.half_W}, 0, 0 : "
      f"{bp.half_W}, {bp.y_top:.6f}, {bp.thickness} : true")
