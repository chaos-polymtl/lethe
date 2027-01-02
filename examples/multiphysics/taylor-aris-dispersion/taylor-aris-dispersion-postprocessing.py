# SPDX-FileCopyrightText: Copyright (c) 2027 The Lethe Authors
# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

"""
Post-processing of the Taylor-Aris dispersion example. The mean position and the
variance of the tracer slug are compared with the exact solution, for all the
simulations whose folder (output-<cg|dg>-r<refinement>) is found.
"""

import argparse
import os

import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv
from matplotlib.tri import Triangulation

parser = argparse.ArgumentParser(description='Arguments for the post-processing of the Taylor-Aris dispersion')
parser.add_argument("--validate", action="store_true", help="Launches the script in validation mode. This will log the content of the graph and prevent the display of figures", default=False)
args = parser.parse_args()

# Parameters of the simulations. The half-height of the channel and the mean
# velocity are 1.
peclet = 50
diffusivity = 1 / peclet
initial_position = 5
initial_variance = 1

effective_diffusivity = diffusivity * (1 + 2 / 105 * peclet**2)

formulations = ["cg", "dg"]
refinements = [2, 3, 4]
labels = {"cg": "CG", "dg": "DG"}
colors = {"cg": "#1B9E77", "dg": "#D95F02"}
markers = {"cg": "o", "dg": "s"}
exact_color = "#333333"

plt.rcParams.update({"font.size": 12, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True,
                     "grid.color": "#E0E0E0", "axes.axisbelow": True})


def exact_variance(time):
    """Variance of a slug that is initially uniform over the height"""
    n = np.arange(1, 101)
    time = np.atleast_1d(time)[:, None]
    transient = np.sum((1 - np.exp(-n**2 * np.pi**2 * diffusivity * time)) / n**8, axis=1)
    return (initial_variance + 2 * effective_diffusivity * time[:, 0]
            - 36 * peclet**2 / np.pi**8 * transient)


class Simulation:
    """Moments of the concentration at every output time of a simulation"""

    def __init__(self, folder):
        self.reader = pv.get_reader(f"{folder}/taylor-aris-dispersion.pvd")
        self.times = np.array(self.reader.time_values)
        self.mass, self.mean, self.variance = np.transpose(
            [self.moments(time) for time in self.times])

    def fields(self, time):
        """Return the cells, the position, the concentration and the quadrature
        weight of the points. With a subdivision of 2, every Q2 element is written
        as a quadratic cell of 9 nodes: 4 corners, 4 mid-sides and the center. The
        weights are those of Simpson's rule."""
        self.reader.set_active_time_point(int(np.argmin(np.abs(self.times - time))))
        mesh = self.reader.read()[0]
        cells = mesh.cells.reshape(-1, 10)[:, 1:]
        areas = mesh.compute_cell_sizes()["Area"]
        simpson = np.array([1, 1, 1, 1, 4, 4, 4, 4, 16]) / 36
        weights = np.bincount(cells.ravel(), np.outer(areas, simpson).ravel(), mesh.n_points)
        return cells, mesh.points[:, 0], mesh.points[:, 1], mesh["tracer"], weights

    def moments(self, time):
        _, x, _, tracer, weights = self.fields(time)
        mass = np.sum(weights * tracer)
        mean = np.sum(weights * tracer * x) / mass
        return mass, mean, np.sum(weights * tracer * (x - mean)**2) / mass

    def profile(self, time):
        """Concentration averaged over the height of the channel"""
        _, x, _, tracer, weights = self.fields(time)
        x, index = np.unique(np.round(x, 6), return_inverse=True)
        return x, np.bincount(index, weights * tracer) / np.bincount(index, weights)


def save(figure, name):
    if args.validate:
        figure.savefig(f"{name}.pdf")
    else:
        figure.savefig(f"{name}.png", dpi=200)


simulations = {}
for formulation in formulations:
    for refinement in refinements:
        folder = f"output-{formulation}-r{refinement}"
        if os.path.isfile(f"{folder}/taylor-aris-dispersion.pvd"):
            simulations[formulation, refinement] = Simulation(folder)
if not simulations:
    raise SystemExit("No simulation was found. Launch the simulations before the post-processing.")

# Summary of the results
print(f"Theoretical effective diffusivity: {effective_diffusivity:.4f}")
print("The effective diffusivity is half the slope of the variance over the last 5 time units")
print(f"{'case':>8} {'D_eff':>8} {'variance error':>15} {'mean error':>11} {'mass change':>12}")
errors = {}
for (formulation, refinement), simulation in simulations.items():
    times, variance = simulation.times, simulation.variance
    last = times >= times[-1] - 5 - 1e-6
    slope = np.polyfit(times[last], variance[last], 1)[0]
    errors[formulation, refinement] = variance[-1] / exact_variance(times[-1])[0] - 1
    print(f"{labels[formulation] + ' r' + str(refinement):>8} {slope / 2:8.4f} "
          f"{100 * errors[formulation, refinement]:13.3f} % "
          f"{simulation.mean[-1] - initial_position - times[-1]:11.1e} "
          f"{simulation.mass[-1] / simulation.mass[0] - 1:12.1e}")
slope = np.polyfit(times[last], exact_variance(times[last]), 1)[0]
print(f"{'exact':>8} {slope / 2:8.4f}")

# Figure 1: concentration in the channel, with the finest simulation. The
# vertical direction is stretched.
finest = simulations[max(simulations, key=lambda case: (case[1], case[0]))]
figure, axes = plt.subplots(4, 1, figsize=(9, 5.5), sharex=True, layout="constrained")
for axis, time in zip(axes, [0, 10, 20, 30]):
    cells, x, y, tracer, _ = finest.fields(time)
    # The 8 triangles between the center of a cell and its contour
    contour = [0, 4, 1, 5, 2, 6, 3, 7]
    triangles = np.vstack([cells[:, [8, contour[i - 1], contour[i]]] for i in range(8)])
    image = axis.tripcolor(Triangulation(x, y, triangles), tracer / tracer.max(),
                           shading="gouraud", cmap="Blues", vmin=0, vmax=1, rasterized=True)
    axis.set_ylabel("$y/h$")
    axis.set_title(f"$Ut/h = {time}$", loc="left", fontsize=12)
    axis.grid(False)
axes[-1].set_xlabel("$x/h$")
figure.colorbar(image, ax=axes, label=r"$C / \max(C)$")
save(figure, "taylor-aris-dispersion-field")

# Figure 2: concentration averaged over the height, on the default mesh
refinement = 3 if any(case[1] == 3 for case in simulations) else max(case[1] for case in simulations)
figure, axes = plt.subplots(1, 3, figsize=(12, 4), sharex=True, sharey=True, layout="constrained")
for axis, time in zip(axes, [10, 20, 30]):
    for formulation in formulations:
        if (formulation, refinement) in simulations:
            x, profile = simulations[formulation, refinement].profile(time)
            axis.plot(x - initial_position - time, profile, color=colors[formulation], lw=2,
                      label=labels[formulation])
    variance = exact_variance(time)[0]
    x = np.linspace(-25, 25, 501)
    axis.plot(x, np.sqrt(initial_variance / variance) * np.exp(-x**2 / (2 * variance)), "--",
              color=exact_color, lw=1.5, label="Gaussian (long-time limit)")
    axis.set_title(f"$Ut/h = {time}$", loc="left", fontsize=12)
    axis.set_xlabel("$(x - x_0 - Ut)/h$")
    axis.set_xlim(-25, 25)
axes[0].set_ylabel(r"$\overline{C}$")
axes[-1].legend(frameon=False, fontsize=10)
save(figure, "taylor-aris-dispersion-profiles")

# Figure 3: variance on the coarsest mesh, and error at the end on every mesh
coarsest = min(case[1] for case in simulations)
figure, (left, right) = plt.subplots(1, 2, figsize=(12, 4.5), layout="constrained")
time = np.linspace(0, 30, 301)
left.plot(time, exact_variance(time), color=exact_color, lw=2, label="Exact")
for formulation in formulations:
    if (formulation, coarsest) in simulations:
        simulation = simulations[formulation, coarsest]
        left.plot(simulation.times[::2], simulation.variance[::2], markers[formulation], ms=7,
                  mfc="none", mew=1.8, color=colors[formulation],
                  label=f"{labels[formulation]}, $\\Delta x/h = {2 / 2**coarsest:g}$")
    cases = [case for case in simulations if case[0] == formulation]
    right.loglog([2 / 2**case[1] for case in cases], [100 * abs(errors[case]) for case in cases],
                 "-" + markers[formulation], color=colors[formulation], lw=2, ms=8,
                 label=labels[formulation])
left.set_xlabel("$Ut/h$")
left.set_ylabel(r"$\sigma^2/h^2$")
left.legend(frameon=False)
right.set_xlabel(r"$\Delta x/h$")
right.set_ylabel(r"Error on $\sigma^2$ at $Ut/h = 30$ [%]")
ticks = [2 / 2**refinement for refinement in refinements]
right.set_xticks(ticks, [f"{tick:g}" for tick in ticks])
right.minorticks_off()
right.legend(frameon=False)
save(figure, "taylor-aris-dispersion-variance")

if args.validate:
    # Store the plotted quantities so that they can be compared between
    # validation runs
    cases = list(simulations)
    names = " ".join(f"{formulation}_r{refinement}" for formulation, refinement in cases)
    times = simulations[cases[0]].times
    np.savetxt("solution-variance.dat",
               np.column_stack([times, exact_variance(times)] + [simulations[case].variance for case in cases]),
               header=f"time exact {names}")
    np.savetxt("solution-error.dat", [[100 * errors[case] for case in cases]],
               header=f"relative error on the final variance [%]: {names}")
else:
    plt.show()
