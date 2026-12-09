# Parameter selection for the lipid nanoparticle T-junction

`lipid_nanoparticles_t_junction.prm` simulates the production of empty lipid
nanoparticles (LNP) in a 2D T-mixer. The aqueous buffer enters from the left
(boundary 0), the lipids dissolved in ethanol from the right (boundary 1), and
the mixture leaves through the middle (side) branch (boundary 2). The kinetic
parameters come from the calibration of the 0D model of DG-QMOM
(`QMOM_pharma_arena_0D/post-processing/empty_24h_sweep`), with the nucleation
and growth sped up 10⁴ times (section 1). The flow rate is that of the
experiments, 10 mL/min. The other values are those of the 0D model, or are
derived from them.

**Units.** Lengths are in mm and times in s: the mesh, the velocities (mm/s),
the kinematic viscosity and the diffusivities (mm²/s). The QMOM scalars,
moments and process parameters stay in SI units, per m³ of mixture. Mixing the
two is consistent:
- rescaling the lengths, velocities and diffusivities together leaves the
  transport equations unchanged;
- the phase-space step only uses the local values per unit volume, never a
  length of the mesh.

`compute_parameters.py` reproduces the calibrated parameters, the operating
point and the flow of sections 1 to 3:

```bash
python3 compute_parameters.py <DG-QMOM>/QMOM_pharma_arena_0D/post-processing/empty_24h_sweep
```

`mesh_annotated.png` shows the mesh, the dimensions and the residence times.

## 1. Kinetic parameters: best fit of the 0D calibration, sped up 10⁴ times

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

The minimum-loss case is `case_1865`, whose loss is 66.0:

| Parameter (`lipid nanoparticle production`) | Sampled range | Best fit | Parameter file (× 10⁴) |
|---|---|---|---|
| `nucleation factor` (1/m³/s) | 1e19 – 1e23 | 2.7198e21 | 2.7198e25 |
| `growth factor` (m³/kg/s) | 0.1 – 30 | 1.5243 | 1.5243e4 |
| `peg factor` (-) | 1e-12 – 1e-7 | 2.1990e-10 | 2.1990e-10 |
| `surface tension` (N/m) | 3e-3 – 6e-3 | 3.9500e-3 | 3.9500e-3 |

The 24 h distribution doesn't pin down every parameter. The 10 best cases
share:
- a ratio growth/nucleation factor of 3.5e-22 to 6.5e-22;
- a surface tension of 3.6 to 4.0 mN/m.

However, their nucleation factor spans 4e20 to 4e22, and their PEG factor
1e-11 to 1e-8.

**Speed-up.** At 10 mL/min, the fluid takes 0.32 ms from the junction to the
outlet (section 3), while the best fit depletes the lipids between 0.5 and
1.4 s. The parameter file therefore multiplies the nucleation and growth
factors by 10⁴. The 0D model then depletes the lipids between 0.05 and
0.14 ms.
- **Why it was considered acceptable:** in the 0D model with the growth
  limited by the surface integration only, multiplying both factors by any
  value from 1e-2 to 1e4, with the PEG factor fixed, gives the same 24 h
  distribution (z-average 73.05 nm, PDI 0.310). The calibration fixes the
  ratio of the factors, not their magnitude.
- **Other values tried:** with 10³, the lipids don't precipitate within the
  mixer. With 10⁵, they are depleted in about 4 time steps of 1e-6 s, and the
  phase-space step, which uses the scalars at the start of the step, drives
  them negative.
- **Not valid with the diffusion-limited growth (open issue).** The example
  limits the growth by the diffusion of the free lipids (section 2), whose
  diffusivity isn't sped up. The diffusion limits the growth of the particles
  larger than ξ_c = sqrt(4 D / (k_g ρ_l)), which is 0.71 µm with the
  calibrated growth factor and 7.1 nm with the sped-up one. Above 7 nm, the
  growth is therefore much slower than 10⁴ times the calibrated one, while
  the nucleation is still sped up 10⁴ times. The invariance above wasn't
  checked with this growth law and is not expected to hold. A speed-up that
  keeps ξ_c close to the measured sizes, about 70 nm or more, is at most 100
  (ξ_c scales as 1/sqrt(speed-up)), but the lipids would then be depleted in
  5 to 14 ms, much longer than the residence time in the mixer.

The factor 10⁴ is a choice for this demonstration, not a calibrated value.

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

There are two exceptions.

**Ion concentration.**
- **0D model:** 25 mol/m³ in the aqueous buffer, multiplied by the aqueous
  volume fraction of the mixture.
- **Lethe:** it is a constant, so the file sets it to its value in the mixed
  stream, `ion concentration mixture = 18.75` (25 × 3/4). It only affects the
  coalescence.

**Growth limitation.** The 0D model limits the growth by the integration of
the lipids at the surface of the particles only. The file sets
`growth limitation = surface_integration_and_diffusion`, which adds the
diffusion of the free lipids to the particles in series:
G = max(k_g ξ C_inf (S − S*) / (1 + k_g ρ_l ξ² / (4 D)), 0), with
`lipid diffusivity` D = 2.06e-10 m²/s, the Stokes-Einstein estimate of
section 3.
- **Why:** with the sped-up surface-integration growth, which is proportional
  to the size, the few particles that stay long in the supersaturated fluid
  of the recirculations grow exponentially without bound, to sizes of 0.1 mm
  to 4 m. M4 to M7 then fluctuate by orders of magnitude, as the adaptive node
  count drops the node of the largest particles. With the diffusion, their
  size grows as the square root of time above ξ_c.
- **Effect:** in a former geometry of the example (organic inlet centered on
  the axis of the aqueous inlet, outlet 0.6 mm long), after 1 ms, the fraction
  of the lipids in particles at the outlet dropped from about 70 % to about
  19 %, and d30 from 24 to 10 nm. The outlet d65 became steady (31 nm,
  changes of at most 0.3 % between outputs), and no particle in the domain
  exceeded 1 µm.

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
  critical size 0.386 nm, nucleation rate 2.34e21 1/m³/s (2.34e25 1/m³/s
  with the speed-up).
- The organic inlet is undersaturated, so the particles only nucleate where the
  streams mix.

**Geometry (assumed).** The sweep doesn't describe the mixer, so I assumed:
- an outlet branch 0.2 mm wide and 1.2 mm long;
- inlet branches 0.1 mm long, whose widths follow the flow rate ratio, 0.15
  and 0.05 mm, and add up to that of the outlet. The mean velocity is then the
  same in every branch;
- a mixing zone that is the crossing of the aqueous channel and the outlet,
  0.2 × 0.15 mm (`L_mix = 0.15`);
- an organic inlet flush with the end wall of the mixing zone, opposite the
  outlet (`flush`). Centered on the axis of the aqueous inlet, it left a dead
  corner between it and the end wall, where the fluid recirculated and the
  particles accumulated.

The outlet branch is 1.2 mm long so that it contains the separation bubble
that forms behind the corner of the aqueous inlet, about 0.8 mm long. With a
0.6 mm outlet, the bubble reached the outlet, and 0.1 % of the flow entered
through it.

The 2D model doesn't resolve the depth of the channels: the velocities assume
a depth of 0.2 mm, U = Q / (w h). The inlets impose Poiseuille profiles of
these mean velocities. The axis of the flush organic inlet is at
y = −0.05 mm, on which its profile is centered.

**Flow rate.** It is the experimental 10 mL/min, for a mean velocity of
4167 mm/s in every branch:

| Branch | Width (mm) | Flow rate (mL/min) | Re |
|---|---|---|---|
| Aqueous inlet | 0.15 | 7.5 | 295 |
| Organic inlet | 0.05 | 2.5 | 98 |
| Outlet | 0.2 | 10 | 394 |

Re = U w / ν equals the flow rate per unit depth divided by ν, so the widths
don't change it: the Re of the inlets keep the flow rate ratio 3:1. The mean
residence time is 0.036 ms in the mixing zone and 0.288 ms in the outlet
branch.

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

The mesh doesn't resolve this molecular diffusion:
- the cell Péclet number is about 7e4 (4167 mm/s, 0.00625 mm cells);
- over the 0.32 ms from the junction to the outlet, the diffusion length of
  ethanol, sqrt(D t), is 0.35 µm, 0.06 cell.

The flow is steady (section 5), so only diffusion can mix the streams. Yet, at
the outlet, the ethanol rises from 17 to 733 kg/m³ over about 0.1 mm
(16 cells). This mixing layer therefore comes from the numerical
diffusion of the first-order upwind transport, not from the molecular
diffusion.

## 4. Numerical parameters

- **Taylor-Hood pair (`velocity degree = 2`, `pressure degree = 1`).** The QMOM
  transport is conservative, so a discrete velocity that isn't divergence-free
  in a cell pushes the scalars beyond their bounds there. In an earlier
  version of the example (inlets 0.2 mm wide, 0.025 mm cells), the ethanol
  exceeded its inlet value by up to 77 % with Q1-Q1 over the first 0.1 s,
  against 9.4 % with Q2-Q1. This wasn't measured again in the current
  configuration.
- **Scalars beyond their bounds.** Even with Q2-Q1, the warning "QMOM scalars …
  outside their physical bounds" is printed at every time step:
  - it concerns 0.8 to 3.3 % of the cells (246 cells at 5 ms);
  - the ethanol reaches 887 kg/m³ and the free lipids 13.16 kg/m³ (12 %
    above their inlet values), in the cell at the re-entrant corner of the
    organic inlet;
  - at the re-entrant corners, the discrete velocity has a net inflow into
    some cells, where the conservative upwind transport accumulates the
    scalars and the moments;
  - Lethe computes the rates of the phase-space step with the scalars clipped
    to their bounds, but doesn't change the scalars;
  - with the centered organic inlet and the 0.6 mm outlet, the excess was
    37 %.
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
  cells: 32 across the outlet, 8 across the organic inlet, 7424 cells in all
  (68219 velocity and pressure degrees of freedom).
- **Time step 1e-6 s.** The sped-up 0D model depletes the lipids within 50
  to 140 time steps. The CFL number printed by Lethe is 2.4 (3.3 during the
  first time steps). The implicit upwind step doesn't need a CFL number below
  1 to stay positive.
  - The phase-space step uses the scalars at the start of the step. This is
    accurate as long as the time step is much shorter than the depletion of
    the lipids.
- **End time 5 ms,** 15 times the mean residence time from the junction to
  the outlet. The outlet averages are nearly steady after about 2.5 ms, but
  still drift slowly at 5 ms (section 5).
- **Outputs every 13 time steps.** An odd period reveals oscillations with a
  period of 2 or 4 time steps.
- **Checkpoints** every 0.5 ms of simulated time (`restart` subsection). To
  extend the simulation, set `restart = true` and a later `time end`.
- **`enable adaptive node count = true`.** The moments of fresh nuclei, almost
  monodisperse, can be too close to the boundary of the realizable set for 4
  quadrature nodes. QMOMKit then fails ("supports at most 2 nodes") unless it
  may use fewer nodes.
- **Fluid tolerances.** The momentum residuals scale as length³/time², i.e.
  mm³/s² here. The non-linear `tolerance` is 1e-4.
- **QMOM `minimum residual = 1e-100`.** Moment M_k scales as M_0 (1e-9 m)^k,
  e.g. M_7 ≈ 1e-42 for M_0 ≈ 1e21 1/m³. The minimum residual must stay far
  below it.
- **`calculate qmom statistics = true`.** The minimum, maximum, average and
  standard deviation of the QMOM fields are computed at every time step and
  written to `output/qmom_statistics.dat` every 100 time steps.

## 5. Results

The simulation takes 61 min on 10 MPI ranks for 5000 time steps:
- the phase-space evolution takes 42 % of the time;
- the linear solves of the fluid take 31 %, and the setup of their ILU
  preconditioner 13 %.

Averages over the outlet opening, weighted by the flow rate:

| t (ms) | Ethanol (kg/m³) | M0 (1/m³) | Lipids in particles | d30 (nm) | d43 (nm) | z-average d65 (nm) | PDI |
|---|---|---|---|---|---|---|---|
| 0.3 | 65 | 3.8e21 | 54 % | 6.2 | 15.1 | 20.9 | 0.17 |
| 0.5 | 193 | 3.0e21 | 79 % | 11.0 | 23.8 | 29.0 | 0.10 |
| 1.0 | 197.3 | 2.8e21 | 65 % | 10.7 | 26.2 | 32.6 | 0.11 |
| 2.0 | 197.5 | 2.5e21 | 56 % | 10.5 | 26.0 | 32.9 | 0.12 |
| 3.0 | 198.2 | 2.5e21 | 55 % | 10.5 | 25.7 | 31.8 | 0.11 |
| 4.0 | 198.3 | 2.4e21 | 55 % | 10.6 | 25.6 | 31.7 | 0.10 |
| 5.0 | 198.8 | 2.4e21 | 54 % | 10.7 | 25.8 | 32.4 | 0.12 |

The lipids in particles are ρ_l k_v M3, as a fraction of all the lipids,
d_pq = (M_p / M_q)^(1/(p-q)), and PDI = M4 M6 / M5² − 1, the cumulant PDI of
DLS for a scattered intensity proportional to d⁶. The table is the closest
output (every 13 µs) to each time.

- **Flow.** It is steady: between 4 and 5 ms, the velocity changes by at most
  1.6e-6 of its maximum, 8.4 m/s.
  - The flow separates at the corner of the aqueous inlet. The separation
    bubble runs along the aqueous-side wall of the outlet branch to
    y = 0.88 mm, 0.4 mm before the outlet.
  - No fluid enters through the outlet.
- **Particles reach the outlet.** The first particles leave between 0.1 and
  0.2 ms, and the flow-weighted ethanol reaches its fully mixed value at
  about 0.5 ms. The fraction of the lipids in particles peaks at 79 % at
  0.5 ms, then settles at 54 to 55 % from 2.5 ms.
- **Streams not mixed at the outlet.** Across the outlet, the ethanol goes
  from 0 on the aqueous side to 740 kg/m³ on the organic side, instead of the
  uniform 197.25 kg/m³ of the 0D model. The flow-weighted ethanol and total
  lipids are within 0.8 % of their fully mixed values, 197.25 and
  2.9325 kg/m³.
- **Small and narrow particles.** d30 is 10.5 nm and the z-average 32 nm,
  with a PDI of 0.10 to 0.12. The growth of the particles above ξ_c = 7 nm is
  limited by diffusion (section 1).
- **Not fully steady at 5 ms.**
  - M0 at the outlet decreases by about 3 % per ms between 2 and 5 ms.
  - From 4 ms, d65 rises from 31.7 to 32.4 nm and the PDI from 0.10 to 0.12.
    A patch of larger particles moves slowly along the organic-side wall of
    the outlet branch: the largest d65 in the domain at 5 ms, 78 nm, is next
    to this wall at y = 1.14 mm. The fluid next to this wall takes about
    10 ms to cross the outlet branch, so a longer simulation is needed to see
    where the outlet settles.
- **Not comparable to the DLS measurements** (z-average 77 to 88 nm and PDI
  0.19 to 0.26, 24 h after mixing). The outlet is 0.3 ms after mixing, and
  45 % of the lipids are still free there.
- **Mesh dependence.** Not assessed. Since the mixing of the streams comes
  from numerical diffusion (section 3), the supersaturation where the
  particles nucleate likely depends on the mesh.
- **Growth model.** Like the 0D model (`size_dependent`), Lethe clips the
  growth rate at zero: particles smaller than their equilibrium size neither
  grow nor dissolve.
