# SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

"""
Postprocessing code for Jurin's law example
This code compares the final difference in height obtained with the two models of
the angle of contact boundary condition (geometric and wall_energy) with the
analytical value, as a function of the angle of contact.

How to use this script?

Execute it with the path of the folder which contains the results of both models,
with one output folder per simulation, named after its angle of contact in
degrees (e.g. outputs/geometric/50 and outputs/wall_energy/50).
This is the same folder as for jurins_law_multiple_folders.py.
"""
# -------------------------------------------
# Modules
# -------------------------------------------

import argparse
import os

import matplotlib.pyplot as plt
import numpy as np
from natsort import os_sorted

from postprocessing_jurins_law_dimensioned import (analytical_solution,
                                                   get_deltaH)

parser = argparse.ArgumentParser(description="Arguments for the comparison of the angle of contact models")
parser.add_argument("rootdir", type=str, help="Folder which contains the geometric and wall_energy folders, with one output folder per simulation")
args = parser.parse_args()


class parametres():
    g=9.810
    phase_limit=0.0
    mu = 3.00e-2
    sigma = 7.3e-2
    rho_l = 2.00e3
    r = 1e-3


prm = parametres()

plt.rcParams.update({"font.size": 13, "lines.linewidth": 2, "lines.markersize": 8})
fig, (ax_height, ax_error) = plt.subplots(1, 2, figsize=(11, 4.5), layout="constrained")

# The analytical solution is plotted at least from 30 to 150 degrees
all_angles = {30, 150}
for label, color, marker in (("geometric", "#1b9e77", "o"), ("wall_energy", "#d95f02", "s")):
    rootdir = f"{args.rootdir}/{label}"
    # The height difference is zero at 90 degrees, for which the relative error is not defined
    folders = [x for x in os_sorted(next(os.walk(rootdir))[1]) if x != "90"]
    angles = np.array([float(x) for x in folders])
    height = np.array([get_deltaH(f"{rootdir}/{x}", prm)[0][-1] for x in folders])
    analytical = np.array([analytical_solution(prm, x) for x in angles])
    error = 100 * (height / analytical - 1)
    all_angles.update(angles)

    ax_height.plot(angles, height, color=color, marker=marker, ls="none", label=label)
    ax_error.plot(angles, error, color=color, marker=marker, label=label)
    for angle, h, e in zip(angles, height, error):
        print(f"{label} {angle:.0f} degrees: {h:.3f} mm, error {e:+.1f} %")

# An even number of points avoids 90 degrees, where the expression of the analytical solution is undefined
angles = np.linspace(min(all_angles), max(all_angles), 100)
ax_height.plot(angles, [analytical_solution(prm, x) for x in angles], color="k", label="Analytical", zorder=0)
ax_error.axhline(0, color="k", zorder=0)

ax_height.set_ylabel(r"$\Delta H$ [mm]")
ax_error.set_ylabel(r"Relative error on $\Delta H$ [%]")
for ax in (ax_height, ax_error):
    ax.set_xlabel(r"$\alpha_c$ [°]")
    ax.set_xticks(sorted(all_angles))
    ax.legend()

fig.savefig("angle_models.png", dpi=300)
