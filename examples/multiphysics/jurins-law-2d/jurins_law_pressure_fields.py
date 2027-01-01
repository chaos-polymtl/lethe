# SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

"""
Postprocessing code for Jurin's law example
This code plots the pressure field and the interface at the end of the
simulations, side by side and with the same color scale.

How to use this script?

Execute it with the path of the folder which contains one output folder per
simulation, each named after its angle of contact in degrees (e.g. outputs/wall_energy,
which contains outputs/wall_energy/50).
"""
# -------------------------------------------
# Modules
# -------------------------------------------

import argparse
import os

import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv
from matplotlib.tri import Triangulation
from natsort import os_sorted

parser = argparse.ArgumentParser(description="Arguments for the pressure fields of the Jurin's law example")
parser.add_argument("rootdir", type=str, help="Folder which contains one output folder per simulation")
args = parser.parse_args()


# Returns the triangulation, the pressure and the phase order of the last output of a simulation, and its time.
def read_last_output(output_path):
    # The boundaries files written by "output boundaries" do not contain the pressure
    pvd_file = [x for x in os.listdir(output_path) if (x.endswith(".pvd") and "boundaries" not in x)][0]
    reader = pv.get_reader(f"{output_path}/{pvd_file}")
    time = reader.time_values[-1]
    reader.set_active_time_value(time)

    sim = reader.read()[0].triangulate()
    triangles = sim.cells_dict[pv.CellType.TRIANGLE]
    triangulation = Triangulation(sim.points[:, 0], sim.points[:, 1], triangles)

    return triangulation, np.asarray(sim["pressure"]), np.asarray(sim["phase_order"]), time


angles = os_sorted(next(os.walk(args.rootdir))[1])
results = [read_last_output(f"{args.rootdir}/{angle}") for angle in angles]

# The color scale is common to all the angles, and centered on the pressure of the upper fluid (p=0)
p_max = max(np.abs(pressure).max() for _, pressure, _, _ in results)

fig, axes = plt.subplots(1, len(angles), figsize=(1.5 * len(angles), 3.4), sharey=True, squeeze=False,
                         layout="constrained")

for ax, angle, (triangulation, pressure, phase_order, _) in zip(axes[0], angles, results):
    # The background is only visible in the hole of the mesh, which is the wall
    ax.set_facecolor("0.35")
    field = ax.tripcolor(triangulation, pressure, shading="gouraud", cmap="coolwarm", vmin=-p_max, vmax=p_max,
                         rasterized=True)
    ax.tricontour(triangulation, phase_order, levels=[0], colors="k", linewidths=1)
    ax.set_title(rf"$\alpha_c={angle}^\circ$")
    ax.set_xlim(triangulation.x.min(), triangulation.x.max())
    ax.set_ylim(triangulation.y.min(), triangulation.y.max())
    ax.set_aspect("equal")
    ax.set_xticks([])

axes[0, 0].set_ylabel(r"$y$ [mm]")

# The unit of length is the millimeter, hence the unit of the pressure is the kPa
fig.colorbar(field, ax=axes, orientation="horizontal", shrink=0.5, aspect=30, label="Pressure [kPa]")
fig.suptitle(rf"$t={results[0][3]:.1f}$ s", x=0.01, ha="left", fontsize="medium")

fig.savefig("pressure_difference.png", dpi=300)
