# SPDX-FileCopyrightText: Copyright (c) 2023-2024, 2026 The Lethe Authors
# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

"""
Postprocessing code for Jurin's law example
This code extracts the difference in height between the meniscus
and the fluid on the side.

Quick user guide:

This python script is used to plot the difference in height between the meniscus
and the fluid on the side for different cases of capillary rise, with one panel
per model of the angle of contact boundary condition.

How to use this script?

1- Run the simulations and store the results of each of them in the folder outputs/<angle model>/<angle>,
   with the angle of contact in degrees (e.g. outputs/geometric/50 and outputs/wall_energy/50).
2- Execute the script with the path of outputs as argument. If there are results for only one model, only its panel is plotted.
3- Enjoy your plots. Each curve is given the name of the directory containing the data required to plot it.
"""
# -------------------------------------------
# Modules
# -------------------------------------------

import argparse
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from natsort import os_sorted

from postprocessing_jurins_law_dimensioned import (analytical_solution,
                                                   get_deltaH)

parser = argparse.ArgumentParser(description="Arguments for the post-processing of the Jurin's law example")
parser.add_argument("rootdir", type=str, help="Folder which contains one folder per angle model (geometric, wall_energy), with one output folder per simulation")
parser.add_argument("--validate", action="store_true", help="Launches the script in validation mode. This will log the content of the graph and prevent the display of figures", default=False)
args, leftovers=parser.parse_known_args()


class parametres():
    g=9.810
    phase_limit=0.0
    mu = 3.00e-2
    sigma = 7.3e-2
    rho_l = 2.00e3
    r = 1e-3


prm=parametres()

# Angles simulated with each model
angles = {model: os_sorted(next(os.walk(f"{args.rootdir}/{model}"))[1])
          for model in ("geometric", "wall_energy") if os.path.isdir(f"{args.rootdir}/{model}")}
if not angles:
    sys.exit(f"Error: {args.rootdir} contains no geometric or wall_energy folder")

# An angle has the same color in all the panels
all_angles = os_sorted(set().union(*angles.values()))
n_colors = len(all_angles)
# The middle color is white, and is only reached with an odd number of colors. It can only be used for 90 degrees, which is black
if all_angles[n_colors // 2] != "90":
    n_colors += n_colors % 2
colors = dict(zip(all_angles, plt.cm.seismic(np.linspace(0, 1, n_colors))))
colors["90"] = "k"

plt.rcParams.update({"font.size": 13, "lines.linewidth": 2})
fig, axes = plt.subplots(1, len(angles), figsize=(1.5 + 4.75 * len(angles), 4.5), sharey=True, squeeze=False,
                         layout="constrained")

for ax, model in zip(axes[0], angles):
    for angle in angles[model]:
        deltaH, time_list = get_deltaH(f"{args.rootdir}/{model}/{angle}", prm)
        ax.plot(time_list, deltaH, color=colors[angle])

        # The expression of the analytical solution is undefined at 90 degrees
        if (angle != "90"):
            a_solution = analytical_solution(prm, float(angle))
            ax.axhline(a_solution, color="k", ls="dotted", lw=1.5)

            # Store the plotted height difference so that it can be compared between validation runs
            if (args.validate):
                np.savetxt(f"solution-height-difference-{model}-{angle}.dat",
                           np.column_stack((time_list, deltaH, np.full(len(deltaH), a_solution))),
                           header="t deltaH deltaH_analytical")

    ax.set_title(model)
    ax.set_xlabel(r"$t$ [s]")

axes[0, 0].set_ylabel(r"$\Delta H$ [mm]")
axes[0, 0].set_ylim([-4, 4])

handles = [Line2D([], [], color=colors[angle], label=f"{angle}°") for angle in all_angles]
handles.append(Line2D([], [], color="k", ls="dotted", lw=1.5, label="Analytical"))
axes[0, -1].legend(handles=handles, loc="center left", bbox_to_anchor=(1, 0.5))

fig.savefig("height_differences.pdf")
fig.savefig("height_differences.png", dpi=300)
