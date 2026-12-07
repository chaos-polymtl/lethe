# Parameter selection for the lipid nanoparticle T-junction

`lipid_nanoparticles_t_junction.prm` simulates the production of empty lipid
nanoparticles (LNP) in a 2D T-junction. The aqueous buffer enters from the left
(boundary 0), the lipids dissolved in ethanol from the side branch (boundary 2),
and the mixture leaves from the right (boundary 1). The kinetic parameters come
from the calibration of the 0D model of DG-QMOM
(`QMOM_pharma_arena_0D/post-processing/empty_24h_sweep`). The other values are
those of the 0D model, or are derived from them.

**Units.** Lengths are in mm and times in s: the mesh, the velocities (mm/s),
the kinematic viscosity and the diffusivities (mm²/s). The QMOM scalars,
moments and process parameters stay in SI units, per m³ of mixture. Mixing the
two is consistent:
- rescaling the lengths, velocities and diffusivities together leaves the
  transport equations unchanged;
- the phase-space step only uses the local values per unit volume, never a
  length of the mesh.

`compute_parameters.py` reproduces every number below:

```bash
python3 compute_parameters.py <DG-QMOM>/QMOM_pharma_arena_0D/post-processing/empty_24h_sweep
```

## 1. Kinetic parameters: best fit of the 0D calibration

The 0D model (`qmom_pharma_arena`) is a perfectly mixed batch:
- the lipids (11.73 kg/m³ in ethanol) are diluted at the flow rate ratio
  aqueous:organic = 3, to 2.9325 kg/m³;
- 8 moments are evolved over 30 h by nucleation, growth and coalescence.

The sweep calibrated 4 parameters against the dynamic light scattering (DLS)
measurements of the empty LNPs at 24 h:
- **Measurements:** 7 samples at 10 mL/min, 3 runs each.
- **Sampling:** 2000 Latin-hypercube samples, log-uniform for the nucleation,
  growth and PEG factors.
- **Loss:** the integral of the squared difference between the measured and
  the simulated intensity-weighted size distributions, below 1 µm. The
  simulated distribution is the log-normal rebuilt from M5, M6 and M7.

The parameter file uses the minimum-loss case, `case_1865`, whose loss is 66.0:

| Parameter (`lipid nanoparticle production`) | Sampled range | Selected |
|---|---|---|
| `nucleation factor` (1/m³/s) | 1e19 – 1e23 | 2.7198e21 |
| `growth factor` (m³/kg/s) | 0.1 – 30 | 1.5243 |
| `peg factor` (-) | 1e-12 – 1e-7 | 2.1990e-10 |
| `surface tension` (N/m) | 3e-3 – 6e-3 | 3.9500e-3 |

The 24 h distribution doesn't pin down every parameter. The 10 best cases
share:
- a ratio growth/nucleation factor of 3.5e-22 to 6.5e-22;
- a surface tension of 3.6 to 4.0 mN/m.

However, their nucleation factor spans 4e20 to 4e22, and their PEG factor
1e-11 to 1e-8.

## 2. Other process parameters: those of the 0D model

The Lethe defaults of the `lipid nanoparticle production` subsection already
equal the values of the 0D model, so the parameter file doesn't repeat them:
- temperature (295 K);
- densities, molar masses, mole fraction solubilities and permittivities of
  water and ethanol;
- mixture viscosity (2e-3 Pa s);
- cholesterol properties;
- nuclei standard deviation (0.2 nm);
- surface potential and Hamaker constant.

The only exception is the ion concentration:
- **0D model:** 25 mol/m³ in the aqueous buffer, multiplied by the aqueous
  volume fraction of the mixture.
- **Lethe:** it is a constant, so the file sets it to its value in the mixed
  stream, `ion concentration mixture = 18.75` (25 × 3/4). It only affects the
  coalescence.

## 3. Operating conditions and inlets

The operating point is that of the experiments: flow rate ratio 3 and total
flow rate 10 mL/min. The `ethanol_concentration` scalar sets the composition
through the organic volume fraction, its value divided by 789 kg/m³.

| | Aqueous inlet (0) | Organic inlet (2) | Fully mixed |
|---|---|---|---|
| `ethanol_concentration` (kg/m³) | 0 | 789 | 197.25 |
| `free_lipids_concentration` (kg/m³) | 0 | 11.73 | 2.9325 |
| Supersaturation | 0 | 0.61 | 424.4 |

- The fully mixed state is the initial state of the 0D model: S = 424.4,
  critical size 0.386 nm, nucleation rate 2.34e21 1/m³/s.
- The organic inlet is undersaturated, so the particles only nucleate where the
  streams mix.

**Geometry (assumed).** The sweep doesn't describe the mixer, so I assumed
branches 0.2 mm wide, a 0.2 mm mixing zone, and branch lengths of 1 mm (inlets)
and 4 mm (outlet). The 2D model doesn't resolve the depth of the channels: the
inlet velocities assume a depth of 0.2 mm, U = Q / (w h). The inlets impose
Poiseuille profiles of these mean velocities.

| Branch | Mean velocity (mm/s) | Re |
|---|---|---|
| Aqueous inlet (7.5 mL/min) | 3125 | 295 |
| Organic inlet (2.5 mL/min) | 1041.67 | 98 |
| Outlet (10 mL/min) | 4166.67 | 394 |

**Fluid.** It's a single fluid with the mixture properties of the 0D model:
- μ = 2e-3 Pa s;
- ρ = 945 kg/m³, the density of the 3:1 mixture;
- hence ν = 2.116 mm²/s.

The variation of the density and viscosity with the composition is neglected.
The parameter file doesn't set the density, which the incompressible solver
doesn't use: the pressure is the kinematic pressure p/ρ, in mm²/s².

**Diffusivities.** The 0D model has no diffusion. The `scalar diffusivities`
are Stokes-Einstein estimates in the mixture:
- ethanol: 3.79e-4 mm²/s;
- lipid: 2.06e-4 mm²/s.

Their exact value hardly matters here. The cell Péclet number is about 1e5, so
the mixing on this mesh is set by the numerical diffusion of the upwind scheme,
not by the diffusivities.

## 4. Numerical parameters

- **`qmom degree = 0` with `bdf1`.** Lethe has no realizability limiter.
  - An implicit first-order upwind step writes the new moments of a cell as a
    non-negative combination of the old and inflow moments, which keeps them
    realizable.
  - This holds while the system matrix is an M-matrix, i.e. while the
    cell volume divided by the time step dominates the discrete divergence of
    the velocity. This is the case at a CFL of about 1.
  - A higher degree or BDF2 can produce unrealizable moments at the edge of
    the organic stream.
- **Time step 2e-6 s.** This gives a CFL of about 1 with the maximum velocity
  (6250 mm/s) and 0.0125 mm cells (`initial refinement = 4`: 16 cells per
  width).
  - The phase-space step uses the scalars at the start of the step. This is
    accurate as long as the time step is much shorter than the depletion of
    the lipids, about 1 s (section 5).
- **End time 5 ms.** The organic stream reaches the junction after about
  1 ms, and the outlet holds the flow for 0.96 ms.
- **Fluid tolerances.** The momentum residuals scale as length³/time².
  Expressed in mm, they are 1e9 times larger than in m, so the non-linear
  `tolerance` is 1 and the linear `minimum residual` is 1e-2.
- **QMOM `minimum residual = 1e-100`.** Moment M_k scales as M_0 (1e-9 m)^k,
  e.g. M_7 ≈ 1e-46 for M_0 ≈ 1e18 1/m³. The minimum residual must stay far
  below it.

## 5. What to expect

- **Only the onset of the precipitation.**
  - In the 0D best fit, the nucleation runs at a nearly constant rate, then
    growth depletes the lipids between 0.5 and 1.4 s. The coalescence then
    acts over hours.
  - The fluid spends about 1 ms in the T-junction. The example therefore
    resolves the mixing and the first nuclei: M_0 ≈ 2e18 1/m³, about 1 nm,
    with a negligible consumption of lipids.
  - Following the growth would take about 1 s of residence time, i.e. meters
    of outlet at this flow rate.
- **The onset is set by the nucleation factor alone.** At S ≫ 1, the
  nucleation rate is almost the nucleation factor: here the exponential term
  is 0.86. The 24 h data leave this factor uncertain by two orders of
  magnitude (section 1).
- **Growth model.**
  - The 0D model clips the growth rate at zero (`size_dependent`). Lethe lets
    particles smaller than the equilibrium size shrink.
  - Both agree while S ≫ S*(ξ): S*(1.3 nm) ≈ 6 against S ≈ 424, i.e. in the
    whole T-junction. They differ after the lipids are depleted.
- **First use of the process.** No application test uses
  `process = lipid_nanoparticle_production` yet. The parameter file passes
  `lethe-parameter-check`, but hasn't been run.
