# SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

"""
Plot the evolution of the number of lines of code of Lethe.

The input file is the output of count_line.sh: one line per commit, made of
the date (YYYY-MM-DD), the number of lines of the source code and the number
of lines of the tests, separated by spaces. The lines may be in any order.

Usage: python3 plot_lines.py line_number.txt [-o lines.png] [--no-show]
"""

import argparse

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import pandas as pd

colors = ['#1B9E77', '#D95F02', '#7570B3', '#E7298A', '#66A61E', '#E6AB02']

parser = argparse.ArgumentParser(
    description="Plot the number of lines of code given by count_line.sh.")
parser.add_argument("data_file", help="output file of count_line.sh")
parser.add_argument("-o", "--output", default="lines.png",
                    help="name of the image file (default: lines.png)")
parser.add_argument("--no-show", action="store_true",
                    help="only save the figure, without opening a window")
args = parser.parse_args()

plt.rcParams.update({
    "font.size": 14,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

df = pd.read_csv(args.data_file, sep=r"\s+", names=["date", "code", "tests"],
                 parse_dates=["date"]).sort_values("date")

fig, ax = plt.subplots(figsize=(8, 4.5))

for column, label, color in [("code", "Code", colors[0]),
                             ("tests", "Tests", colors[1])]:
    ax.plot(df["date"], df[column], lw=2, color=color, label=label)
    # Write the latest value at the right end of the curve
    ax.annotate(f"{df[column].iloc[-1] / 1000:.0f} k",
                xy=(df["date"].iloc[-1], df[column].iloc[-1]),
                xytext=(6, 0), textcoords="offset points", va="center",
                color=color, fontweight="bold")

locator = mdates.AutoDateLocator()
ax.xaxis.set_major_locator(locator)
ax.xaxis.set_major_formatter(mdates.ConciseDateFormatter(locator))
ax.set_xlim(df["date"].iloc[0], df["date"].iloc[-1])

ax.yaxis.set_major_formatter(
    mticker.FuncFormatter(
        lambda value, _: f"{value / 1000:.0f} k" if value else "0"))
ax.set_ylim(bottom=0)
ax.set_ylabel("Number of lines")
ax.grid(axis="y", linestyle="--", alpha=0.4)

ax.legend(loc="upper left", frameon=False)
fig.tight_layout()
fig.savefig(args.output, dpi=300)
if not args.no_show:
    plt.show()
