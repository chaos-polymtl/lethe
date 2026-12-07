# SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

# Post-processing of the heated rotating drum example. The script reads the
# particle outputs of the heating simulation and plots:
#   1. the energy received by the particles, E(t) = sum of m cp (T - T0), and
#      the heating power P(t) = dE/dt. It also prints the wall temperature that
#      delivers, during the same time, the energy of a microwave source of
#      constant power;
#   2. the mean, minimum, maximum, and 10th and 90th percentiles of the particle
#      temperature, and the relative spread of its rise;
#   3. the mean particle temperature against the distance to the lateral wall
#      of the drum, and against the position along its axis, at a few times.
# The figures and the time evolution (heating-time-series.dat) are written in
# the folder where the script is launched.
#
# Usage: python3 heated-rotating-drum-postprocessing.py --folder ./

import argparse
import os
import xml.etree.ElementTree as ElementTree

import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv

######################################################################
# Parameters

# Output folder and .pvd file of the heating simulation, as in its parameter
# file
output_folder = "output"
pvd_file = "out.pvd"

# Only one output out of output_step is read for the time evolution. The
# heating writes an output every 0.05 s (1201 outputs). Reading one output
# takes about 0.35 s, so reading all of them takes about 7 min.
output_step = 1

# Heating times (s) at which the temperature profiles are plotted. The closest
# output is used.
profile_times = [5.0, 15.0, 30.0, 60.0]

# Initial temperature of the particles and wall temperature of the simulation
# (°C), as in the parameter files
initial_temperature = 20.0
wall_temperature = 120.0

# Power (W) of the microwave source whose energy the walls must deliver
microwave_power = 1000.0

# Drum: axis (parallel to z), radius and position of the end caps (m)
axis_x = 0.115535
axis_y = 0.02159
drum_radius = 0.069
z_bottom = -0.04932
z_top = 0.13568

# Waveguide opening along z (m), shown on the axial profile
waveguide_z_start = 0.0
waveguide_z_end = 0.08636

# Width of the bins of the profiles (m): one particle diameter for the distance
# to the lateral wall
wall_distance_bin_width = 0.001
z_bin_width = 0.0025

# The particles closer than this distance (m) to an end cap are not used for
# the profile against the distance to the lateral wall, since the end caps heat
# them too
end_cap_margin = 0.02

plt.rcParams["font.size"] = 14
plt.rcParams["lines.linewidth"] = 2
plt.rcParams["savefig.bbox"] = "tight"
plt.rcParams["savefig.dpi"] = 150


def binned_mean(positions, values, bin_edges):
    """Mean of the values of the particles whose position falls in each bin,
    NaN for the empty bins."""
    count, _ = np.histogram(positions, bins=bin_edges)
    total, _ = np.histogram(positions, bins=bin_edges, weights=values)
    mean = np.full(len(count), np.nan)
    mean[count > 0] = total[count > 0] / count[count > 0]
    return mean


######################################################################
# Outputs of the heating simulation

parser = argparse.ArgumentParser(
    description="Post-processing of the heated rotating drum example")
parser.add_argument("-f", "--folder", type=str, required=True,
                    help="Folder that contains the .prm files")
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

# Calibration of the wall temperature. The heat transfer coefficients depend on
# the contacts, but not on the temperature, and the motion of the particles does
# not depend on the temperature either. The temperature rise of every particle
# is therefore proportional to the temperature difference T_w - T0, and so is
# the energy received by the particles: with a wall temperature T_w, it is
# E(t) (T_w - T0) / (T_w,ref - T0), where E(t) is the energy of this simulation
# (wall temperature T_w,ref). The walls deliver the energy of the microwave
# source, P t_heat, at the end of the heating when
#   T_w = T0 + (T_w,ref - T0) P t_heat / E(t_heat).
heating_duration = heating_time[-1]
microwave_energy = microwave_power * heating_duration
calibration_factor = microwave_energy / energy[-1]
calibrated_wall_temperature = (initial_temperature
                               + (wall_temperature - initial_temperature)
                               * calibration_factor)
calibrated_mean_temperature = (initial_temperature
                               + (mean_temperature[-1] - initial_temperature)
                               * calibration_factor)

print("=" * 80)
print(f"Heating from t = {heating_start_time:.4f} s, "
      f"for {heating_duration:.4f} s")
print(f"Energy received by the particles: {energy[-1] / 1000:.3f} kJ "
      f"(mean power {energy[-1] / heating_duration:.1f} W)")
print(f"Mean particle temperature at the end: {mean_temperature[-1]:.2f} °C")
print(f"Energy of the {microwave_power:.0f} W microwave source: "
      f"{microwave_energy / 1000:.3f} kJ")
print(f"Calibrated wall temperature: {calibrated_wall_temperature:.2f} °C")
print(f"Mean particle temperature at the end with the calibrated wall "
      f"temperature: {calibrated_mean_temperature:.2f} °C")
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
# Figure 1: energy and heating power

fig, (ax_energy, ax_power) = plt.subplots(1, 2, figsize=(14, 5))

ax_energy.plot(heating_time, energy / 1000,
               label=f"Lethe, $T_w$ = {wall_temperature:.0f} °C")
ax_energy.plot(heating_time, calibration_factor * energy / 1000, "--",
               label=f"Rescaled, $T_w$ = {calibrated_wall_temperature:.0f} °C")
ax_energy.plot(heating_time, microwave_power * heating_time / 1000, "k:",
               label=f"Microwave source, {microwave_power:.0f} W")
ax_energy.set_xlabel("Heating time (s)")
ax_energy.set_ylabel("Energy received by the particles (kJ)")
ax_energy.legend()
ax_energy.grid()

ax_power.plot(heating_time, power,
              label=f"Lethe, $T_w$ = {wall_temperature:.0f} °C")
ax_power.plot(heating_time, calibration_factor * power, "--",
              label=f"Rescaled, $T_w$ = {calibrated_wall_temperature:.0f} °C")
ax_power.axhline(microwave_power, color="k", linestyle=":",
                 label=f"Microwave source, {microwave_power:.0f} W")
ax_power.set_xlabel("Heating time (s)")
ax_power.set_ylabel("Heating power (W)")
ax_power.legend()
ax_power.grid()

fig.savefig("energy-and-power.png")

######################################################################
# Figure 2: temperature statistics

fig, (ax_temperature, ax_spread) = plt.subplots(1, 2, figsize=(14, 5))

# The distribution of the temperature is skewed (most particles stay cold while
# those near the walls are hot), so the band shows the 10th and 90th
# percentiles rather than the mean plus or minus the standard deviation
ax_temperature.fill_between(heating_time, percentile_10, percentile_90,
                            alpha=0.3, label="10th to 90th percentile")
ax_temperature.plot(heating_time, mean_temperature, label="Mean")
ax_temperature.plot(heating_time, minimum_temperature, "--", label="Minimum")
ax_temperature.plot(heating_time, maximum_temperature, "--", label="Maximum")
ax_temperature.axhline(wall_temperature, color="k", linestyle=":",
                       label="Wall")
ax_temperature.set_ylim(top=initial_temperature
                        + 1.6 * (wall_temperature - initial_temperature))
ax_temperature.set_xlabel("Heating time (s)")
ax_temperature.set_ylabel("Particle temperature (°C)")
ax_temperature.legend(loc="upper center", ncol=3, fontsize=11)
ax_temperature.grid()

# Relative spread of the temperature rise of the particles. It does not depend
# on the wall temperature, since all the temperature rises are proportional to
# T_w - T0. The initial time, where the mean temperature rise is zero, is
# skipped.
ax_spread.plot(heating_time[1:],
               standard_deviation[1:]
               / (mean_temperature[1:] - initial_temperature))
ax_spread.set_xlabel("Heating time (s)")
ax_spread.set_ylabel(r"$\sigma_T \, / \, (\langle T \rangle - T_0)$")
ax_spread.grid()

fig.savefig("temperature-statistics.png")

######################################################################
# Figure 3: temperature profiles

fig, (ax_wall, ax_axial) = plt.subplots(1, 2, figsize=(14, 5))

wall_distance_edges = np.arange(0.0, drum_radius + wall_distance_bin_width,
                                wall_distance_bin_width)
wall_distance_centers = 0.5 * (wall_distance_edges[1:]
                               + wall_distance_edges[:-1])
n_z_bins = round((z_top - z_bottom) / z_bin_width)
z_edges = np.linspace(z_bottom, z_top, n_z_bins + 1)
z_centers = 0.5 * (z_edges[1:] + z_edges[:-1])

heating_output_times = time[first_heating_output:] - heating_start_time
for profile_time in profile_times:
    i = first_heating_output + np.argmin(np.abs(heating_output_times
                                                - profile_time))
    print(f"Reading {output_files[i]}")
    data = pv.read(os.path.join(output_path, output_files[i]))
    x = data.points[:, 0]
    y = data.points[:, 1]
    z = data.points[:, 2]
    temperature = np.asarray(data["temperature"], dtype=float)
    label = f"t = {time[i] - heating_start_time:.1f} s"

    wall_distance = drum_radius - np.hypot(x - axis_x, y - axis_y)
    away_from_end_caps = ((z > z_bottom + end_cap_margin)
                          & (z < z_top - end_cap_margin))
    ax_wall.plot(1000 * wall_distance_centers,
                 binned_mean(wall_distance[away_from_end_caps],
                             temperature[away_from_end_caps],
                             wall_distance_edges),
                 label=label)

    ax_axial.plot(1000 * (z_centers - z_bottom),
                  binned_mean(z, temperature, z_edges),
                  label=label)

ax_wall.set_xlabel("Distance to the lateral wall (mm)")
ax_wall.set_ylabel("Mean particle temperature (°C)")
ax_wall.legend()
ax_wall.grid()

ax_axial.axvspan(1000 * (waveguide_z_start - z_bottom),
                 1000 * (waveguide_z_end - z_bottom),
                 color="grey", alpha=0.15, label="Waveguide opening")
ax_axial.set_xlabel("Distance to the bottom end cap (mm)")
ax_axial.set_ylabel("Mean particle temperature (°C)")
ax_axial.legend()
ax_axial.grid()

fig.savefig("temperature-profiles.png")

print("Figures written: energy-and-power.png, temperature-statistics.png, "
      "temperature-profiles.png")
