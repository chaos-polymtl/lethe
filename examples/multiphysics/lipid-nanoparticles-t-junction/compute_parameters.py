# SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

"""
Compute the parameters of lipid_nanoparticles_t_junction.prm.

1. Select the minimum-loss case of the 0D calibration sweep
   (lhs_samples_and_loss.csv of the empty-LNP 24 h sweep).
2. Derive the operating point of the T-mixer from the experimental
   conditions of the 0D model (FRR, lipid concentration) and from the
   geometry chosen in the parameter file.
3. Derive the velocities and Reynolds numbers of the branches at the
   experimental flow rate.

The computations are in SI units. The values of the parameter file that
involve a length (velocities, viscosity, diffusivities) are printed in mm.

Usage:
    python3 compute_parameters.py <sweep directory>
"""

import math
import sys
from pathlib import Path

import pandas as pd

# Physical constants and process parameters, identical in the 0D model and in
# the defaults of the "lipid nanoparticle production" subsection of Lethe
boltzmann_constant = 1.380649e-23  # J/K
avogadro_number = 6.02214076e23  # 1/mol
temperature = 295.0  # K
density_aqueous = 997.0  # kg/m^3
molar_mass_aqueous = 0.018015  # kg/mol
mole_fraction_solubility_aqueous = 2e-8
density_organic = 789.0  # kg/m^3
molar_mass_organic = 0.046069  # kg/mol
mole_fraction_solubility_organic = 2.6e-4 + (temperature - 273.0) * 1.2e-4
viscosity_mixture = 2e-3  # Pa s
lipid_molecular_volume = 6.0173e-28  # m^3 (cholesterol)
lipid_molar_mass = 0.38665  # kg/mol (cholesterol)
ion_concentration_aqueous = 25.0  # mol/m^3, 0D model

# Experimental operating conditions of the empty-LNP dataset (0D model)
flow_rate_ratio = 3.0  # aqueous:organic
experimental_total_flow_rate = 10.0 / 60.0 * 1e-6  # 10 mL/min, in m^3/s
lipid_concentration_organic = 11.73  # kg/m^3

# Geometry of the parameter file, in m: width of the outlet (side) branch,
# depth of the channels, which the 2D model does not resolve, and length of
# the outlet branch. The widths of the inlets follow the flow rate ratio and
# add up to that of the outlet, so the mean velocity is the same in every
# branch.
outlet_width = 200e-6
channel_depth = 200e-6
outlet_length = 1.2e-3
aqueous_width = outlet_width * flow_rate_ratio / (flow_rate_ratio + 1.0)
organic_width = outlet_width / (flow_rate_ratio + 1.0)



def solubility(organic_volume_fraction):
    """Lipid solubility C_inf (kg/m^3), as in Lethe and in the 0D model."""
    aqueous_volume_fraction = 1.0 - organic_volume_fraction
    mole_fraction = math.exp(
        aqueous_volume_fraction * math.log(mole_fraction_solubility_aqueous)
        + organic_volume_fraction * math.log(mole_fraction_solubility_organic))
    return (lipid_molar_mass * mole_fraction / (1.0 - mole_fraction)
            * (aqueous_volume_fraction * density_aqueous / molar_mass_aqueous
               + organic_volume_fraction * density_organic / molar_mass_organic))


def stokes_einstein_diffusivity(molecular_volume):
    """Diffusivity (m^2/s) of a sphere of the given volume in the mixture."""
    radius = (3.0 * molecular_volume / (4.0 * math.pi)) ** (1.0 / 3.0)
    return (boltzmann_constant * temperature
            / (6.0 * math.pi * viscosity_mixture * radius))


if len(sys.argv) != 2:
    sys.exit(__doc__)

# 1. Calibrated kinetic parameters
sweep = pd.read_csv(Path(sys.argv[1]) / "lhs_samples_and_loss.csv")
sweep = sweep[sweep["loss-function"].apply(math.isfinite)]
best = sweep.loc[sweep["loss-function"].idxmin()]
print(f"Minimum loss: case_{best.name + 1:04d} of {len(sweep)} cases, "
      f"loss {best['loss-function']:.4g}")
for name in ["nucleation-factor", "growth-factor", "peg-factor",
             "surface-tension"]:
    print(f"  {name:18s} = {best[name]:.17g}")
ten_best = sweep.nsmallest(10, "loss-function")
ratio = ten_best["growth-factor"] / ten_best["nucleation-factor"]
print(f"  10 best cases: growth/nucleation factor in "
      f"[{ratio.min():.2g}, {ratio.max():.2g}], nucleation factor in "
      f"[{ten_best['nucleation-factor'].min():.2g}, "
      f"{ten_best['nucleation-factor'].max():.2g}]")

# 2. Operating point
organic_volume_fraction = 1.0 / (flow_rate_ratio + 1.0)
lipid_concentration_mixture = (lipid_concentration_organic
                               * organic_volume_fraction)
supersaturation_mixture = (lipid_concentration_mixture
                           / solubility(organic_volume_fraction))
supersaturation_organic = lipid_concentration_organic / solubility(1.0)
thermal_energy = boltzmann_constant * temperature
capillary_length = (4.0 * best["surface-tension"] * lipid_molecular_volume
                    / thermal_energy)
exponent_coefficient = (16.0 * math.pi * best["surface-tension"] ** 3
                        * lipid_molecular_volume ** 2
                        / (3.0 * thermal_energy ** 3))
nucleation_rate = best["nucleation-factor"] * math.exp(
    -exponent_coefficient / math.log(supersaturation_mixture) ** 2)
density_mixture = (organic_volume_fraction * density_organic
                   + (1.0 - organic_volume_fraction) * density_aqueous)
kinematic_viscosity = viscosity_mixture / density_mixture

print("\nOperating point (perfectly mixed stream, FRR = 3)")
print(f"  ethanol concentration, organic inlet = {density_organic:.6g} kg/m^3")
print(f"  ethanol concentration, mixture       = "
      f"{organic_volume_fraction * density_organic:.6g} kg/m^3")
print(f"  free lipids, mixture                 = "
      f"{lipid_concentration_mixture:.6g} kg/m^3")
print(f"  supersaturation, mixture             = {supersaturation_mixture:.4g}")
print(f"  supersaturation, organic inlet       = {supersaturation_organic:.4g}")
print(f"  critical nucleus size, mixture       = "
      f"{capillary_length / math.log(supersaturation_mixture):.4g} m")
print(f"  nucleation rate, mixture             = {nucleation_rate:.4g} 1/m^3/s")
print(f"  ion concentration, mixture           = "
      f"{ion_concentration_aqueous * (1.0 - organic_volume_fraction):.6g} "
      f"mol/m^3")
print(f"  density, mixture                     = {density_mixture:.6g} kg/m^3")
print(f"  kinematic viscosity, mixture         = "
      f"{kinematic_viscosity * 1e6:.4g} mm^2/s")
print(f"  diffusivity, ethanol (Stokes-Einstein) = "
      f"{stokes_einstein_diffusivity(molar_mass_organic / (density_organic * avogadro_number)) * 1e6:.3g} mm^2/s")
print(f"  diffusivity, lipid (Stokes-Einstein)   = "
      f"{stokes_einstein_diffusivity(lipid_molecular_volume) * 1e6:.3g} mm^2/s")

# 3. Flow in the T-mixer at the experimental flow rate
outlet_area = outlet_width * channel_depth
total_flow_rate = experimental_total_flow_rate
outlet_velocity = total_flow_rate / outlet_area
print(f"\nFlow in the T-mixer, total flow rate {total_flow_rate * 6e7:.4g} "
      f"mL/min, residence time {outlet_length / outlet_velocity:.3g} s in the "
      f"outlet branch")
for name, flow_rate, width in [
        ("aqueous inlet", total_flow_rate * flow_rate_ratio
         / (flow_rate_ratio + 1.0), aqueous_width),
        ("organic inlet", total_flow_rate / (flow_rate_ratio + 1.0),
         organic_width),
        ("outlet", total_flow_rate, outlet_width)]:
    mean_velocity = flow_rate / (width * channel_depth)
    print(f"  {name:13s}: width {width * 1e3:.4g} mm, mean velocity "
          f"{mean_velocity * 1e3:.10g} mm/s, "
          f"Re = {mean_velocity * width / kinematic_viscosity:.3g}")
