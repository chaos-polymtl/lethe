## [Master] - 2026/12/14

### Added

- MAJOR This PR adds the possibility to use the mortar method in a simulation using lethe-fluid-vans. The void fraction needs to be given analytically in the .prm file, but aside from this it can be used the same way as with lethe-fluid. [#2262](https://github.com/chaos-polymtl/lethe/pull/2262)

### Fixed

- MAJOR In the VANS matrix-based solver, the cell-wise drag coefficient `beta_drag` was never initialized when the drag force was disabled, and the explicit particle volumetric acceleration on the fluid was only reset in cells containing particles, so cells without particles kept the value of the previously assembled cell. The fluid-particle interaction assembler then read uninitialized memory, which caused a numerical breakdown of GMRES in Release builds. Both quantities are now reset for every cell in `NavierStokesScratchData::reinit_particle_fluid_forces`. This slightly changes the results of the explicit-particle-sedimentation, liquid_fluidized_bed and periodic_particles_qcm tests. [#2262](https://github.com/chaos-polymtl/lethe/pull/2262)
