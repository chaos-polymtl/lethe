# SPDX-FileCopyrightText: Copyright (c) 2023-2026 The Lethe Authors
# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#############################################################################
"""
Postprocessing code for the sloshing in a fixed rectangular tank example.
This code extracts and compares the evolution of the relative amplitude of
the wave.
"""
#############################################################################

#############################################################################
'''Importing Libraries'''
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from tqdm import tqdm


import argparse
import sys
sys.path.append("$LETHE_PATH/contrib/postprocessing/")
from lethe_pyvista_tools import *

#############################################################################

#############################################################################
# Run script : python3 path_to_sloshing_postprocessing.py path_to_case prm_file_name

#Take case path as argument
parser = argparse.ArgumentParser(description='Arguments for the post-processing of the sloshing in a rectangular tank')
parser.add_argument("simulation_path", type=str, help="Path to the case")
parser.add_argument("prm_file_name", type=str, help="Name of the parameter file")
parser.add_argument("--validate", action="store_true", help="Launches the script in validation mode. This will log the content of the graph and prevent the display of figures", default=False)
args, leftovers=parser.parse_known_args()

simulation_path = args.simulation_path
prm_file_name = args.prm_file_name

# Name of the pvd file
Re = int(prm_file_name[31:-4])
pvd_file_name = prm_file_name[:-8] + f"{Re}.pvd"

# Create the fluids object
fluids = lethe_pyvista_tools(simulation_path, prm_file_name, pvd_file_name)

# Set phase_limit to search for height values
phase_limit = 0.5

# Get active times
time_list = fluids.time_list

# Create list to hold wave heights
H = []

# Create beginning and end points for height lines
H_a = [0,-0.02, 0]
H_b = [0, 0.02, 0]

# Read PVTU files
pbar = tqdm(total = len(fluids.list_vtu), desc="Calculate H_max")
for i in tqdm(range(len(fluids.list_vtu))):

    # Store results in 'df'
    df = fluids.get_df(i)

    # Extract phase values and points over the center line. The pyvista
    # arrays are converted to plain numpy arrays, since pandas otherwise uses
    # their name (if any) as the column label
    sampled_data = df.sample_over_line(H_a, H_b, resolution=5000)
    phase_over_line = pd.DataFrame(np.array(sampled_data["phase"]))
    points_over_line = pd.DataFrame(np.array(sampled_data.points))

    # Find highest point of fluid 1
    fluid1_points = points_over_line[phase_over_line[0] > phase_limit].values
    H_max = fluid1_points[0][1]
    for point in fluid1_points:
        if point[1] > H_max:
            H_max = point[1]
    if i == 0:
        amplitude_0 = H_max

    H.append(H_max)

    pbar.update(1)

# Calculate relative
relative_amplitude = [h/amplitude_0 for h in H]

# Validation data
g = 1
if Re >= 2000 :
    k = np.pi
    nu = 0.0005
    tf = time_list[len(time_list)-1]
    analytical_time = np.linspace(0,tf,1000)
    analytical_solution = [1-(1/(1+4*nu*nu*k*k*k/g)*(1-np.exp(-2*nu*k*k*t)*(np.cos(np.sqrt(k*g)*t)+2*nu*k*k*np.sin(np.sqrt(k*g)*t)/np.sqrt(k*g)))) for t in analytical_time] # this solution is only valid for high Re [1]
else :
    validation_file_name = f"{simulation_path}/analytical_solution_Re{Re}.csv"
    analytical_values = pd.read_csv(validation_file_name)
    analytical_time = np.array(analytical_values['x'])
    analytical_solution = np.array(-analytical_values[f"Re{Re}"])

# Figures
plt.rcParams['font.size'] = '16'

# Figure name
output_path = fluids.prm_dict["output path"]
figure_name = output_path[9:-1]

# Plot heights
fig0 = plt.figure(figsize=(9.5, 6))
ax0 = fig0.add_subplot(111)
plt.plot(time_list, relative_amplitude, "sk", mfc="none", linewidth=2, label=f'Re={Re} — Lethe')
plt.plot(analytical_time, analytical_solution, "--r", linewidth=2, label=f'Re={Re} — Analytical')
plt.xlabel('Time')
plt.ylabel('Relative amplitude')
plt.legend(loc="best")
plt.tight_layout()
if (not args.validate):
    plt.savefig(f'{simulation_path}/figure_' + figure_name + '.png')
    plt.show()
else:
    plt.savefig(f"sloshing-amplitude-Re{Re}.pdf")
    # Store the relative amplitude and the analytical solution so that they can
    # be compared between validation runs. The time step is adaptive, so the
    # number of outputs can change from one run to another. The values are thus
    # interpolated at fixed times (every 0.1 time unit), and are not a number
    # after the last output.
    time_end = fluids.prm_dict["time end"]
    fixed_time = np.linspace(0, time_end, round(10*time_end)+1)
    np.savetxt(f"solution-amplitude-Re{Re}.dat",
               np.column_stack((fixed_time,
                                np.interp(fixed_time, time_list, relative_amplitude, right=np.nan),
                                np.interp(fixed_time, analytical_time, analytical_solution, right=np.nan))),
               header="t relative_amplitude relative_amplitude_analytical")

# REFERENCE
# G. X. Wu, R. Eatock Taylor, and D. M. Greaves, “The effect of viscosity on the transient free-surface waves
# in a two-dimensional tank,” J. Eng. Math., vol. 40, no. 1, pp. 77–90, May 2001, doi: 10.1023/A:1017558826258.
