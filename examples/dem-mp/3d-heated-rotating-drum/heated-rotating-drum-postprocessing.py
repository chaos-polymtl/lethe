# SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

# Post-processing of the heated rotating drum example. The script reads the
# particle outputs of the heating simulation and plots:
#   1. the heating power P(t) = dE/dt, where E(t) = sum of m cp (T - T0) is the
#      energy received by the particles, and the time-averaged power from the
#      start of the heating, E(t) / t. Both are divided by the mean power during
#      the first second of the heating, P_1s. E(t) is plotted on a second axis,
#      on the right;
#   2. the mean, minimum, maximum, and 10th and 90th percentiles of the particle
#      temperature;
#   3. the mean and standard deviation of the particle temperature against the
#      radial position r / R, where r is the distance to the axis of the drum
#      and R its radius, and against the axial position l / H, where l is the
#      distance to the middle of the drum along its axis and H the length of
#      the drum, so that l / H goes from -0.5 to 0.5, at a few times;
#   4. a cross section of the bed at mid-length of the drum: the particles of a
#      slab one diameter thick, drawn to scale and colored by their velocity or
#      temperature, at a few times.
# The figures are displayed. With --png, they are written as PNG files instead.
# The time evolution (heating-time-series.dat) and the PNG files are written in
# the folder where the script is launched.
#
# Usage, from the folder where the simulations were run:
#   python3 heated-rotating-drum-postprocessing.py
# or, from another folder:
#   python3 heated-rotating-drum-postprocessing.py --folder path/to/run
# To write the figures as PNG files:
#   python3 heated-rotating-drum-postprocessing.py --png

import argparse
import os
import xml.etree.ElementTree as ElementTree

import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv
from matplotlib.collections import EllipseCollection
from matplotlib.colors import LinearSegmentedColormap

######################################################################
# Parameters

# Output folder and .pvd file of the heating simulation, as in its parameter
# file, here we give the default values.
output_folder = "output"
pvd_file = "out.pvd"

# Only one output out of output_step is read for the time evolution. The
# heating writes an output every 0.05 s (1200 outputs). Reading one output
# takes about 0.8 s, so reading all of them takes about 15 min.
output_step = 1

# Heating times (s) at which the temperature profiles are plotted. The closest
# output is used.
profile_times = [5.0, 15.0, 30.0, 60.0]

# Initial temperature of the particles and wall temperature (°C), as in the
# parameter files
initial_temperature = 20.0
wall_temperature = 120.0

# The power is divided by the mean power during the first
# reference_power_duration seconds of the heating
reference_power_duration = 1.0

# Drum: axis (parallel to z), radius and position of the end caps (m)
axis_x = 0.115535
axis_y = 0.02159
drum_radius = 0.069
z_bottom = -0.04932
z_top = 0.13568

# Waveguide: width along y and length along x, from the port at x = 0 to the
# drum, as the first two grid arguments of the parameter files (m)
waveguide_width = 0.04318
waveguide_length = 0.05

# Particle diameter (m)
particle_diameter = 0.001

# Width of the bins of the profiles (m): one particle diameter for the radial
# position
radial_bin_width = 0.001
axial_bin_width = 0.0025

# The particles closer than this distance (m) to an end cap are not used for
# the profile against the radial position, since the end caps heat them too
end_cap_margin = 0.02

# The bins with fewer particles are not plotted, since their mean is noisy
minimum_particles_per_bin = 100

# Panels of the cross section: heating time (s) and field that colors the
# particles, "velocity" or "temperature". The closest output is used.
cross_section_panels = [(60.0, "velocity"), (5.0, "temperature"),
                        (20.0, "temperature"), (60.0, "temperature")]

# Upper bound of the color scale of the particle velocity (m/s)
maximum_velocity = 0.15

# Color of the curves of the heating power and of the temperature statistics
# (green of ColorBrewer Dark2, as in other Lethe examples)
line_color = "#1b9e77"

# Color of the energy received by the particles, on the right axis of the
# heating power figure
energy_color = "#4d4d4d"

# Colors of the temperature, from cold to hot (ColorBrewer Oranges): one color
# per time for the temperature profiles, and the color scale of the cross
# sections
temperature_palette = ["#feedde", "#fdbe85", "#fd8d3c", "#e6550d", "#a63603"]

# Colors of the particle velocity in the cross sections, from slow to fast
# (ColorBrewer Blues)
velocity_palette = ["#eff3ff", "#bdd7e7", "#6baed6", "#3182bd", "#08519c"]

plt.rcParams["font.size"] = 14
plt.rcParams["lines.linewidth"] = 2
plt.rcParams["savefig.bbox"] = "tight"
plt.rcParams["savefig.dpi"] = 150


def binned_mean_and_std(positions, values, bin_edges):
    """Mean and standard deviation of the values of the particles whose
    position falls in each bin, NaN for the bins with fewer than
    minimum_particles_per_bin particles."""
    count, _ = np.histogram(positions, bins=bin_edges)
    total, _ = np.histogram(positions, bins=bin_edges, weights=values)
    total_of_squares, _ = np.histogram(positions, bins=bin_edges,
                                       weights=values**2)
    mean = np.full(len(count), np.nan)
    std = np.full(len(count), np.nan)
    filled = count >= minimum_particles_per_bin
    mean[filled] = total[filled] / count[filled]
    variance = total_of_squares[filled] / count[filled] - mean[filled]**2
    std[filled] = np.sqrt(np.maximum(variance, 0.0))
    return mean, std


def plot_mean_and_std(ax, position, mean, std, color):
    """Mean as a solid line, mean plus or minus the standard deviation as
    dashed lines with the area between them shaded."""
    ax.fill_between(position, mean - std, mean + std, color=color, alpha=0.25,
                    linewidth=0)
    ax.plot(position, mean - std, "--", color=color, linewidth=1)
    ax.plot(position, mean + std, "--", color=color, linewidth=1)
    ax.plot(position, mean, color=color)


######################################################################
# Outputs of the heating simulation

parser = argparse.ArgumentParser(
    description="Post-processing of the heated rotating drum example")
parser.add_argument("-f", "--folder", type=str, default="./",
                    help="Folder where the simulations were run "
                         "(default: current folder)")
parser.add_argument("--png", action="store_true",
                    help="Write the figures as PNG files in the current "
                         "folder instead of displaying them")
args = parser.parse_args()
output_path = os.path.join(args.folder, output_folder)

# Time and file name of each output listed in the .pvd file
time = []
output_files = []
pvd_root = ElementTree.parse(os.path.join(output_path, pvd_file)).getroot()
for dataset in pvd_root.iter("DataSet"):
    time.append(float(dataset.get("timestep")))
    output_files.append(dataset.get("file"))
time = np.array(time)

# The .pvd file of the heating simulation also lists the outputs of the
# loading, which it inherits from the checkpoint, but whose files are in the
# output folder of the loading. The heating starts at the time of the last of
# them, which is the time of the checkpoint: all the particles are then at the
# initial temperature.
output_exists = [os.path.isfile(os.path.join(output_path, output_file))
                 for output_file in output_files]
first_heating_output = output_exists.index(True)
if first_heating_output > 0:
    heating_start_time = time[first_heating_output - 1]
else:
    heating_start_time = 0.0

heating_outputs = list(range(first_heating_output, len(time), output_step))
if heating_outputs[-1] != len(time) - 1:
    heating_outputs.append(len(time) - 1)

# The output closest to the end of the reference duration is always read, so
# that the reference power does not depend on output_step
heating_output_times = time[first_heating_output:] - heating_start_time
reference_output = first_heating_output + np.argmin(
    np.abs(heating_output_times - reference_power_duration))
heating_outputs = sorted(set(heating_outputs) | {reference_output})

######################################################################
# Time evolution of the energy and of the temperature

heating_time = [0.0]
energy = [0.0]
mean_temperature = [initial_temperature]
standard_deviation = [0.0]
minimum_temperature = [initial_temperature]
maximum_temperature = [initial_temperature]
percentile_10 = [initial_temperature]
percentile_90 = [initial_temperature]

for i in heating_outputs:
    print(f"Reading {output_files[i]}")
    data = pv.read(os.path.join(output_path, output_files[i]))
    temperature = np.asarray(data["temperature"], dtype=float)
    mass = np.asarray(data["mass"], dtype=float)
    specific_heat = np.asarray(data["specific_heat"], dtype=float)

    heating_time.append(time[i] - heating_start_time)
    energy.append(np.sum(mass * specific_heat
                         * (temperature - initial_temperature)))
    mean_temperature.append(np.mean(temperature))
    standard_deviation.append(np.std(temperature))
    minimum_temperature.append(np.min(temperature))
    maximum_temperature.append(np.max(temperature))
    percentile_10.append(np.percentile(temperature, 10))
    percentile_90.append(np.percentile(temperature, 90))

heating_time = np.array(heating_time)
energy = np.array(energy)
mean_temperature = np.array(mean_temperature)
standard_deviation = np.array(standard_deviation)
minimum_temperature = np.array(minimum_temperature)
maximum_temperature = np.array(maximum_temperature)
percentile_10 = np.array(percentile_10)
percentile_90 = np.array(percentile_90)

power = np.gradient(energy, heating_time)

# Mean power during the first seconds of the heating, when the walls heat cold
# particles
reference_power = (np.interp(reference_power_duration, heating_time, energy)
                   / reference_power_duration)

heating_duration = heating_time[-1]
print("=" * 80)
print(f"Heating from t = {heating_start_time:.4f} s, "
      f"for {heating_duration:.4f} s")
print(f"Energy received by the particles: {energy[-1] / 1000:.3f} kJ "
      f"(mean power {energy[-1] / heating_duration:.1f} W)")
print(f"Mean power during the first {reference_power_duration:g} s of the "
      f"heating: {reference_power:.1f} W")
print(f"Mean particle temperature at the end: {mean_temperature[-1]:.2f} °C")
print("=" * 80)

np.savetxt("heating-time-series.dat",
           np.column_stack((heating_time, energy, power, mean_temperature,
                            standard_deviation, minimum_temperature,
                            maximum_temperature, percentile_10,
                            percentile_90)),
           header="t (s)  E (J)  P (W)  mean T (C)  standard deviation of T "
                  "(C)  min T (C)  max T (C)  10th percentile of T (C)  "
                  "90th percentile of T (C)")

######################################################################
# Figure 1: heating power

fig, ax = plt.subplots(figsize=(8, 5))
power_line, = ax.plot(heating_time, power / reference_power, color=line_color,
                      label="Heating power, $P(t)$")
# The time-averaged power is not defined at t = 0
average_power_line, = ax.plot(
    heating_time[1:], energy[1:] / heating_time[1:] / reference_power, "--",
    color=line_color, label=r"Time-averaged power, $\bar{P}(t) = E(t)/t$")
ax.set_xlim(0, round(heating_time[-1]))
ax.set_ylim(0, 1.4)
ax.set_xlabel("Heating time (s)")
ax.set_ylabel(r"Power / $P_\mathrm{1s}$")
ax.grid()

# Energy received by the particles, on a second axis on the right
ax_energy = ax.twinx()
energy_line, = ax_energy.plot(heating_time, energy / 1000.0, "-.",
                              color=energy_color,
                              label="Energy received, $E(t)$")
# The right axis has the same 7 intervals as the left one (0 to 1.4 by 0.2),
# so that its ticks fall on the grid lines
n_intervals = 7
energy_step = np.ceil(energy[-1] / 1000.0 / n_intervals)
ax_energy.set_ylim(0, n_intervals * energy_step)
ax_energy.set_yticks(energy_step * np.arange(n_intervals + 1))
ax_energy.set_ylabel("Energy received (kJ)")

ax.legend(handles=[power_line, average_power_line, energy_line],
          loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2,
          frameon=False)
if args.png:
    fig.savefig("heating-power.png")

######################################################################
# Figure 2: temperature statistics

fig, ax = plt.subplots(figsize=(8, 5))
band = ax.fill_between(heating_time, percentile_10, percentile_90,
                       color=line_color, alpha=0.25, linewidth=0,
                       label="10th to 90th percentile")
mean_line, = ax.plot(heating_time, mean_temperature, color=line_color,
                     label="Mean")
extreme_line, = ax.plot(heating_time, minimum_temperature, "--",
                        color=line_color, linewidth=1,
                        label="Minimum and maximum")
ax.plot(heating_time, maximum_temperature, "--", color=line_color, linewidth=1)
wall_line = ax.axhline(wall_temperature, color="k", linestyle=":",
                       label="Wall temperature")
ax.set_xlim(0, round(heating_time[-1]))
ax.set_ylim(0, 140)
ax.set_xlabel("Heating time (s)")
ax.set_ylabel("Particle temperature (°C)")
# Legend above the plot, as for the temperature profiles: the mean and its
# band in the first column, the extremes and the wall in the second
ax.legend(handles=[mean_line, band, extreme_line, wall_line],
          loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2,
          frameon=False)
ax.grid()
if args.png:
    fig.savefig("temperature-statistics.png")

######################################################################
# Figure 3: temperature profiles, one column per time, so that the standard
# deviations of the different times do not overlap

drum_length = z_top - z_bottom
n_radial_bins = round(drum_radius / radial_bin_width)
radial_edges = np.linspace(0.0, drum_radius, n_radial_bins + 1)
radial_centers = 0.5 * (radial_edges[1:] + radial_edges[:-1])
drum_middle = 0.5 * (z_bottom + z_top)
n_axial_bins = round(drum_length / axial_bin_width)
axial_edges = np.linspace(-0.5 * drum_length, 0.5 * drum_length,
                          n_axial_bins + 1)
axial_centers = 0.5 * (axial_edges[1:] + axial_edges[:-1])

# One color per time, from the palette, the lightest color excluded
profile_colors = LinearSegmentedColormap.from_list(
    "profiles", temperature_palette)(np.linspace(0.4, 1.0, len(profile_times)))

fig, axes = plt.subplots(2, len(profile_times),
                         figsize=(4 * len(profile_times), 8),
                         sharex="row", sharey=True)

for column, profile_time in enumerate(profile_times):
    i = first_heating_output + np.argmin(np.abs(heating_output_times
                                                - profile_time))
    print(f"Reading {output_files[i]}")
    data = pv.read(os.path.join(output_path, output_files[i]))
    x = data.points[:, 0]
    y = data.points[:, 1]
    z = data.points[:, 2]
    temperature = np.asarray(data["temperature"], dtype=float)
    color = profile_colors[column]

    # Radial position r, away from the end caps
    radial_position = np.hypot(x - axis_x, y - axis_y)
    away_from_end_caps = ((z > z_bottom + end_cap_margin)
                          & (z < z_top - end_cap_margin))
    mean, std = binned_mean_and_std(radial_position[away_from_end_caps],
                                    temperature[away_from_end_caps],
                                    radial_edges)
    ax_radial = axes[0, column]
    plot_mean_and_std(ax_radial, radial_centers / drum_radius, mean, std,
                      color)
    ax_radial.set_title(f"t = {time[i] - heating_start_time:.0f} s")
    ax_radial.set_xlabel("$r/R$")
    ax_radial.grid()

    # Axial position l, measured from the middle of the drum
    mean, std = binned_mean_and_std(z - drum_middle, temperature, axial_edges)
    ax_axial = axes[1, column]
    plot_mean_and_std(ax_axial, axial_centers / drum_length, mean, std, color)
    ax_axial.set_xlabel("$l/H$")
    ax_axial.grid()

axes[0, 0].set_ylabel("Particle temperature (°C)")
axes[1, 0].set_ylabel("Particle temperature (°C)")

# Full ranges of r/R and l/H; the rows share their x-axis, and all the panels
# share their y-axis
axes[0, 0].set_xlim(0, 1)
axes[1, 0].set_xlim(-0.5, 0.5)
axes[0, 0].set_ylim(0, 120)

# Legend of the line styles, above the figure
mean_line, = axes[0, 0].plot([], [], color="grey", label="Mean")
std_line, = axes[0, 0].plot([], [], "--", color="grey", linewidth=1,
                            label="Mean ± standard deviation")
fig.legend(handles=[mean_line, std_line], loc="lower center",
           bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=False)
fig.tight_layout()

if args.png:
    fig.savefig("temperature-profiles.png")

######################################################################
# Figure 4: cross section at mid-length of the drum, seen along its axis with
# gravity (+x) pointing down: the horizontal axis is y and the vertical axis is
# -x

temperature_color_map = LinearSegmentedColormap.from_list("temperature",
                                                          temperature_palette)
velocity_color_map = LinearSegmentedColormap.from_list("velocity",
                                                       velocity_palette)

# Lateral wall of the drum, from one edge of its junction with the waveguide,
# at x = waveguide_length, to the other, around the bottom of the drum
junction_half_angle = np.arcsin(0.5 * waveguide_width / drum_radius)
wall_angle = np.linspace(junction_half_angle,
                         2.0 * np.pi - junction_half_angle, 400)
wall_x = axis_x - drum_radius * np.cos(wall_angle)
wall_y = axis_y - drum_radius * np.sin(wall_angle)

# Space between the drum and the edges of the panels (m)
panel_margin = 0.003

fig, axes = plt.subplots(1, len(cross_section_panels),
                         figsize=(4.2 * len(cross_section_panels), 5.2))

for column, (panel_time, field) in enumerate(cross_section_panels):
    i = first_heating_output + np.argmin(np.abs(heating_output_times
                                                - panel_time))
    print(f"Reading {output_files[i]}")
    data = pv.read(os.path.join(output_path, output_files[i]))

    # Particles whose center is within half a diameter of the middle of the
    # drum
    in_slab = (np.abs(data.points[:, 2] - drum_middle)
               < 0.5 * particle_diameter)
    x = data.points[in_slab, 0]
    y = data.points[in_slab, 1]
    diameter = np.asarray(data["diameter"], dtype=float)[in_slab]

    if field == "velocity":
        values = np.linalg.norm(data["velocity"][in_slab], axis=1)
        color_map = velocity_color_map
        color_range = (0.0, maximum_velocity)
        color_ticks = np.linspace(0.0, maximum_velocity, 4)
        color_label = "Velocity (m/s)"
    else:
        values = np.asarray(data["temperature"], dtype=float)[in_slab]
        color_map = temperature_color_map
        color_range = (initial_temperature, wall_temperature)
        color_ticks = np.linspace(initial_temperature, wall_temperature, 6)
        color_label = "Temperature (°C)"

    # Each particle is a circle whose diameter is given in the units of the
    # axes (m), so that the particles are drawn to scale. Their thin grey edge
    # keeps the coldest particles, which are almost white, visible.
    ax = axes[column]
    particles = EllipseCollection(diameter, diameter, np.zeros_like(diameter),
                                  units="xy",
                                  offsets=np.column_stack((y, -x)),
                                  offset_transform=ax.transData,
                                  cmap=color_map, edgecolors=(0, 0, 0, 0.25),
                                  linewidths=0.15)
    particles.set_array(values)
    particles.set_clim(*color_range)
    ax.add_collection(particles)

    # Lateral wall of the drum, walls of the waveguide (y = 0 and
    # y = waveguide_width) and floating wall that closes the waveguide
    # (x = waveguide_length)
    ax.plot(wall_y, -wall_x, color="k", linewidth=1.5)
    ax.plot([0.0, 0.0], [0.0, -waveguide_length], color="k", linewidth=1.5)
    ax.plot([waveguide_width, waveguide_width], [0.0, -waveguide_length],
            color="k", linewidth=1.5)
    ax.plot([0.0, waveguide_width], [-waveguide_length, -waveguide_length],
            color="k", linewidth=1.5)

    ax.set_aspect("equal")
    ax.set_xlim(axis_y - drum_radius - panel_margin,
                axis_y + drum_radius + panel_margin)
    ax.set_ylim(-axis_x - drum_radius - panel_margin, panel_margin)
    ax.axis("off")
    ax.set_title(f"t = {time[i] - heating_start_time:.0f} s")
    fig.colorbar(particles, ax=ax, orientation="horizontal", fraction=0.05,
                 pad=0.02, ticks=color_ticks, label=color_label)

if args.png:
    fig.savefig("cross-section.png")
    print("Figures written: heating-power.png, temperature-statistics.png, "
          "temperature-profiles.png, cross-section.png")
else:
    plt.show()
