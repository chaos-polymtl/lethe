# SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

"""
Dimensions of the Galton board, in meters.

The other scripts import their dimensions from this file. If you change it, run
generate_meshes.py again and update galton-board.prm accordingly.

Axes: x = width, y = height (gravity along -y), z = thickness.
"""

import math

# Particles
dp = 0.003                      # Diameter

# Board
half_W = 0.150                  # Half-width
thickness = 0.018

# Pegs: staggered rows forming a lattice of equilateral triangles
peg_radius = 0.006
sx = 0.020                      # Horizontal distance between pegs
sy = sx * math.sqrt(3) / 2      # Vertical distance between rows
n_peg_rows = 9
y_first_row = 50 * dp           # Height of the lowest row

# Bins, separated by vertical dividers
n_bins = 15
bin_pitch = 2 * half_W / n_bins
bin_height = y_first_row - sy / 2

# Funnel
y_funnel_throat = y_first_row + (n_peg_rows - 0.5) * sy + 0.020
y_funnel_mouth = y_funnel_throat + 0.080
funnel_throat_half_width = 0.005

# Top of the domain, which leaves room to insert particles above the funnel
y_top = y_funnel_mouth + 0.060

# Position (x, y) of the pegs. Even rows have 14 pegs and odd rows have 13.
peg_centers = []
for row in range(n_peg_rows):
    n_pegs = 14 if row % 2 == 0 else 13
    for i in range(n_pegs):
        x = (i - (n_pegs - 1) / 2) * sx
        peg_centers.append((x, y_first_row + row * sy))

# Position x of the dividers
divider_x = [-half_W + i * bin_pitch for i in range(1, n_bins)]
