# SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

"""
Postprocessing code for 2D-sudden-expansion-flow example
Plots the velocity magnitude and the streamlines downstream of the expansion
"""

import numpy as np
import matplotlib.pyplot as plt
import pyvista as pv
import sys
import xml.etree.ElementTree as ET
import argparse

########################################
########################################

# NOTE: This file must be in the "2d-sudden-expansion-flow" directory to work properly

# Parse Reynolds number
parser = argparse.ArgumentParser(description='Arguments to plot the streamlines')
parser.add_argument("-Re", "--Reynolds", type=int, help="Reynolds number (only 70 and 610 supported)", required=True)

args, leftovers = parser.parse_known_args()
Re = args.Reynolds

if (Re != 70 and Re != 610):
    sys.exit("This Reynolds number is not supported. Only Re = 70 and Re = 610.")

#Define folder path according to Re
folder = "./Reynolds" + str(Re) +'/'

# Variables
L_in = 0.08                     # Inlet length
h = 0.01                        # constriction diameter
h_out = 2*h                     # outlet channel height
u_max = 1                       # maximum inlet velocity
x_min = 0.07                    # start of the plotted region
if (Re == 70):
    x_max = 0.16                # end of the plotted region
elif (Re == 610):
    x_max = 0.30
resolution = 1e-4               # spacing of the sampling grid

# The last data set listed in the .pvd file is the last output of the
# simulation. Output files left over from earlier runs are not listed in it.
pvd = ET.parse(folder + 'sudden-expansion-flow-output.pvd')
file = folder + pvd.getroot().findall('.//DataSet')[-1].get('file')
data = pv.read(file)

# Sample the velocity on a uniform grid. The points outside of the domain,
# above and below the inlet channel, are masked.
nx = int((x_max - x_min)/resolution) + 1
ny = int(h_out/resolution) + 1
grid = pv.ImageData(dimensions=(nx, ny, 1), origin=(x_min, 0, 0),
                    spacing=((x_max - x_min)/(nx - 1), h_out/(ny - 1), 1))
sampled = grid.sample(data)
velocity = np.array(sampled["velocity"]).reshape(ny, nx, 3)
mask = np.array(sampled["vtkValidPointMask"]).reshape(ny, nx) == 0
u = np.ma.array(velocity[:, :, 0], mask=mask)
v = np.ma.array(velocity[:, :, 1], mask=mask)
x = np.linspace(x_min, x_max, nx)
y = np.linspace(0, h_out, ny)

# The streamlines are the contours of the stream function psi, the integral of
# u along y. Psi is 0 on the lower wall and equal to the flow rate Q on the
# upper wall. The levels below 0 and above Q show the recirculation zones.
psi = np.ma.array(np.cumsum(u.filled(0.0), axis=0)*h_out/(ny - 1), mask=mask)
Q = psi[-1, -1]
levels = np.concatenate((np.linspace(psi.min(), 0, 6)[1:-1],
                         np.linspace(0, Q, 16)[1:-1],
                         np.linspace(Q, psi.max(), 6)[1:-1]))

# Plot
plt.rcParams.update({"font.size": 13})
fig, ax = plt.subplots(figsize=(16, 16*h_out/(x_max - x_min) + 1.6))
image = ax.imshow(np.ma.sqrt(u**2 + v**2), origin="lower", extent=(x_min, x_max, 0, h_out),
                  cmap="GnBu", vmin=0, vmax=u_max, interpolation="bilinear")
ax.contour(x, y, psi, levels=np.unique(levels), colors="0.25", linewidths=0.7,
           linestyles="solid")
# Walls of the domain, drawn instead of the frame of the axes
d = (h_out - h)/2
ax.plot([x_min, L_in, L_in, x_max], [d, d, 0, 0], color="k", linewidth=2, clip_on=False)
ax.plot([x_min, L_in, L_in, x_max], [d + h, d + h, h_out, h_out], color="k", linewidth=2,
        clip_on=False)
for spine in ax.spines.values():
    spine.set_visible(False)
ax.set_aspect("equal")
ax.set_xlim(x_min, x_max)
ax.set_ylim(0, h_out)
ax.set_xlabel("x [m]")
ax.set_ylabel("y [m]")
ax.set_yticks([0, h, h_out])
colorbar = fig.colorbar(image, ax=ax, orientation="horizontal", fraction=0.08, pad=0.25,
                        aspect=40, shrink=0.5)
colorbar.set_label("Velocity magnitude [m/s]")
fig.savefig(f'streamlines-Re{Re}.png', dpi=150, bbox_inches='tight')
