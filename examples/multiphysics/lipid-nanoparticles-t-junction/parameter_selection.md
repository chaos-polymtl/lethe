# Parameter selection for the lipid nanoparticle T-junction

`lipid_nanoparticles_t_junction.prm` simulates the production of empty lipid
nanoparticles (LNP) in a 2D T-mixer. The aqueous buffer enters from the left
(boundary 0), the lipids dissolved in ethanol from the right (boundary 1), and
the mixture leaves through the middle (side) branch (boundary 2). The kinetic
parameters come from the calibration of the 0D model of DG-QMOM
(`QMOM_pharma_arena_0D/post-processing/empty_24h_sweep`). The other values are
those of the 0D model, or are derived from them, except the flow rate, which is
lowered about 1000 times (section 3).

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

The composition is that of the experiments, at the flow rate ratio 3. The
`ethanol_concentration` scalar sets the composition through the organic volume
fraction, its value divided by 789 kg/m³.

| | Aqueous inlet (0) | Organic inlet (1) | Fully mixed |
|---|---|---|---|
| `ethanol_concentration` (kg/m³) | 0 | 789 | 197.25 |
| `free_lipids_concentration` (kg/m³) | 0 | 11.73 | 2.9325 |
| Supersaturation | 0 | 0.61 | 424.4 |

- The fully mixed state is the initial state of the 0D model: S = 424.4,
  critical size 0.386 nm, nucleation rate 2.34e21 1/m³/s.
- The organic inlet is undersaturated, so the particles only nucleate where the
  streams mix.

**Geometry (assumed).** The sweep doesn't describe the mixer, so I assumed:
- an outlet branch 0.2 mm wide and 0.6 mm long;
- inlet branches 0.1 mm long, whose widths follow the flow rate ratio, 0.15
  and 0.05 mm, and add up to that of the outlet. The mean velocity is then the
  same in every branch;
- a mixing zone that is the crossing of the aqueous channel and the outlet,
  0.2 × 0.15 mm (`L_mix = 0.15`). The mesh generator centers both inlets on
  the same axis, so the organic inlet opens in the middle of the right side
  of the mixing zone.

The 2D model doesn't resolve the depth of the channels: the velocities assume
a depth of 0.2 mm, U = Q / (w h). The inlets impose Poiseuille profiles of
these mean velocities.

**Flow rate (lowered).** At the experimental 10 mL/min, the fluid spends
0.14 ms in a 0.6 mm outlet, while the lipids are depleted between 0.5 and
1.4 s in the 0D best fit. The flow rate is lowered 1042 times, to
0.0096 mL/min, for a mean velocity of 4 mm/s in every branch. The mean
residence time in the outlet branch is then 0.15 s, so most of the growth
still happens after the outlet (section 5).

| Branch | Width (mm) | Mean velocity (mm/s) | Re (experiments) | Re (simulation) |
|---|---|---|---|---|
| Aqueous inlet | 0.15 | 4 | 295 | 0.28 |
| Organic inlet | 0.05 | 4 | 98 | 0.095 |
| Outlet | 0.2 | 4 | 394 | 0.38 |

Re = U w / ν equals the flow rate per unit depth divided by ν, so the widths
don't change it: the Re of the inlets keep the flow rate ratio 3:1.

This keeps the kinetics and the composition, but not the mixing (section 5).

**Initial state.** The fluid is at rest and contains no particles. The organic
branch is filled with the organic phase and the rest of the channels with the
aqueous buffer, so that the organic phase doesn't need to fill its branch
first.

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

They set the mixing across the outlet branch:
- the cell Péclet number is about 66 (4 mm/s, 0.00625 mm cells). The
  numerical diffusion of the upwind scheme acts along the streamlines, which
  follow the grid in the branches, so it doesn't mix the streams;
- after 0.15 s, the diffusion length of ethanol, sqrt(D t), is 0.0075 mm,
  about one cell. The particles therefore form in a thin layer along the
  interface between the two streams (section 5).

## 4. Numerical parameters

- **Taylor-Hood pair (`velocity degree = 2`, `pressure degree = 1`).** The QMOM
  transport is conservative, so a discrete velocity that isn't divergence-free
  in a cell pushes the scalars beyond their bounds there. Over the first
  0.1 s, with inlets 0.2 mm wide and 0.025 mm cells, the ethanol exceeds its
  inlet value (789 kg/m³) by up to 77 % with Q1-Q1, against 9.4 % with Q2-Q1.
  - The warning "QMOM scalars … outside their physical bounds", printed at
    every time step, counts the cells above the bounds: 804 cells (18.5 %) at
    3 s. They are in the nearly pure organic phase (S at most 0.87, no
    nucleation), from the organic inlet to the end of the outlet, along its
    right wall. Their excess is below 2.3 % in 90 % of them and above 10 % in
    two cells.
  - The excess is largest, 32 %, in the slow recirculation below the organic
    inlet, in the corner of the mixing zone, where the fluid stays for long.
    It was 77 % with 0.0125 mm cells and a 6 mm outlet. With inlets 0.2 mm
    wide, this corner didn't exist.
- **`qmom degree = 0` with `bdf1`.** Lethe has no realizability limiter.
  - An implicit first-order upwind step writes the new moments of a cell as a
    non-negative combination of the old and inflow moments, which keeps them
    realizable.
  - This holds while the system matrix is an M-matrix, i.e. while the
    cell volume divided by the time step dominates the discrete divergence of
    the velocity.
  - A higher degree or BDF2 can produce unrealizable moments at the edge of
    the organic stream.
- **Mesh.** The mesh generator makes square cells as wide as the narrowest
  branch, 0.05 mm. `initial refinement = 3` divides them into 0.00625 mm
  cells: 32 across the outlet, 8 across the organic inlet, 4352 cells in all.
- **Time step 2e-3 s.** The CFL number printed by Lethe is 3.4. The implicit
  upwind step doesn't need a CFL number below 1 to stay positive.
  - The phase-space step uses the scalars at the start of the step. This is
    accurate as long as the time step is much shorter than the depletion of
    the lipids, about 1 s.
- **End time 3 s,** 20 times the mean residence time in the outlet branch.
  The number density, the conversion and d30 at the outlet are steady after
  about 1.5 s (section 5).
- **Checkpoints** every 0.5 s of simulated time (`restart` subsection). To
  extend the simulation, set `restart = true` and a later `time end`.
- **`enable adaptive node count = true`.** The moments of fresh nuclei, almost
  monodisperse, can be too close to the boundary of the realizable set for 4
  quadrature nodes. QMOMKit then fails ("supports at most 2 nodes") unless it
  may use fewer nodes.
- **Fluid tolerances.** The momentum residuals scale as length³/time². In mm
  and at these velocities, they are about 0.1 per cell, so the non-linear
  `tolerance` is 1e-7.
- **QMOM `minimum residual = 1e-100`.** Moment M_k scales as M_0 (1e-9 m)^k,
  e.g. M_7 ≈ 1e-46 for M_0 ≈ 1e18 1/m³. The minimum residual must stay far
  below it.

## 5. Results

The simulation takes 6 min on 10 MPI ranks; 69 % of the time goes to the
phase-space evolution. Averages over the outlet opening, weighted by the flow
rate:

| t (s) | Ethanol (kg/m³) | M0 (1/m³) | Lipids in particles | d30 (nm) | d43 (nm) | z-average d65 (nm) | PDI |
|---|---|---|---|---|---|---|---|
| 0.5 | 184 | 7.4e19 | 0.2 % | 5.1 | 120 | 240 | 0.36 |
| 1.0 | 196.4 | 6.0e19 | 21 % | 26.2 | 1250 | 3100 | 0.53 |
| 2.0 | 197.8 | 5.7e19 | 19 % | 26.2 | 2800 | 9000 | 0.65 |
| 3.0 | 197.9 | 5.6e19 | 20 % | 26.5 | 5300 | 19000 | 0.42 |

The lipids in particles are ρ_l k_v M3, as a fraction of all the lipids,
d_pq = (M_p / M_q)^(1/(p-q)), and PDI = M4 M6 / M5² − 1, the cumulant PDI of
DLS for a scattered intensity proportional to d⁶.

- **Particles form and leave the outlet.** They nucleate at the interface
  between the streams, right after the junction, and reach the outlet within
  0.2 s. The ethanol, M0, the lipids in particles and d30 at the outlet are
  steady after about 1.5 s. The ethanol and the total lipids are then within
  0.4 % of their fully mixed values, 197.25 and 2.9325 kg/m³.
- **Low conversion.** Only 20 % of the lipids are in particles at the outlet:
  the fluid crosses the outlet branch in 0.15 s, while the 0D best fit depletes
  the lipids between 0.5 and 1.4 s.
- **Diffusion-limited mixing.** At Re = 0.4, nothing mixes the streams across
  the branch but molecular diffusion (section 3). The organic stream stays
  along the right wall of the outlet as a layer about 0.06 mm wide. At
  0.6 mm from the junction, the particles (M0 above 1e19 1/m³) are in 0.3 to
  69 % ethanol, instead of the 25 % of the fully mixed 0D model.
- **Broad size distribution.**
  - Most particles are nuclei frozen near the critical size (d10 of 0.4 to
    1.2 nm where the particles are), as in the 0D model: once S drops, the
    nuclei below the new critical size stop growing.
  - The mass goes to a few large particles in the core of the organic stream,
    at 50 to 85 % ethanol, where the lipids are abundant (3 to 10 kg/m³) and
    the particles few (1e19 to 7e19 1/m³). The growth rate is proportional to
    the size, so these particles grow exponentially, at k_g C_inf (S − S*) of
    about 4 to 8 1/s. Along x = 0.04 mm, d65 goes from 7 µm at y = 0.1 mm to
    21 µm at y = 0.6 mm.
  - d43 and d65 aren't steady at 3 s, and the PDI varies between 0.2 and 0.7:
    the large particles that enter the outlet keep growing with time. Their
    source upstream of the outlet isn't identified.
  - These mass-weighted sizes are outside the validity of the model, whose
    growth rate is proportional to the size and was calibrated on a mixed
    batch. They aren't comparable to the DLS measurements (z-average 77 to
    88 nm and PDI 0.19 to 0.26, 24 h after mixing).
- **Mesh dependence.** Not assessed with this geometry.
- **Growth model.** Like the 0D model (`size_dependent`), Lethe clips the
  growth rate at zero: particles smaller than their equilibrium size neither
  grow nor dissolve.
