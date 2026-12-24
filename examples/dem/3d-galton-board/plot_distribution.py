#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

"""
Plots the number of particles in each bin at the end of the simulation and
compares it with the distribution of an ideal Galton board.

Usage: python3 plot_distribution.py
"""

import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv

import board_params as bp

colors = ['#1b9e77', '#d95f02', '#7570b3', '#e7298a', '#66a61e', '#e6ab02']
plt.rc('font', weight='normal', size=13)

# Position x of the particles at the last output
reader = pv.get_reader("output/galton-board.pvd")
reader.set_active_time_value(reader.time_values[-1])
x = reader.read()[0].points[:, 0]

# Number of particles in each bin
edges = np.linspace(-bp.half_W, bp.half_W, bp.n_bins + 1)
count, _ = np.histogram(x, bins=edges)

# In an ideal board, each row moves a particle by half the distance between two
# pegs, to the left or to the right with the same probability. If the number of
# rows is odd, the top row has a gap below the funnel, so it does not deflect them.
n_deflections = 2 * (bp.n_peg_rows // 2)
sigma = np.sqrt(n_deflections) * bp.sx / 2
x_ideal = np.linspace(-bp.half_W, bp.half_W, 500)
ideal = (len(x) * bp.bin_pitch / (sigma * np.sqrt(2 * np.pi))
         * np.exp(-x_ideal**2 / (2 * sigma**2)))

print(f"Number of particles: {len(x)}")
print(f"Mean: {1000 * x.mean():.1f} mm (ideal: 0 mm)")
print(f"Standard deviation: {1000 * x.std():.1f} mm (ideal: {1000 * sigma:.1f} mm)")

plt.bar(1000 * (edges[:-1] + edges[1:]) / 2, count, width=900 * bp.bin_pitch,
        color=colors[0], label="Lethe")
plt.plot(1000 * x_ideal, ideal, 'k', lw=2, label="Ideal Galton board")
plt.xlabel("Position $x$ [mm]")
plt.ylabel("Number of particles per bin")
plt.ylim(0, 1.35 * ideal.max())
plt.legend()
plt.tight_layout()
plt.savefig("galton-board-distribution.png", dpi=200)
plt.show()
