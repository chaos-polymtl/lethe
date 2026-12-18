## [Master] - 2026/12/16

### Changed

- MINOR This adds a new parameter to the particle_solid_surface_fine_search function, called the distance_threshold (double). Only the particles that are closer to the triangle than this gap threshold are kept in the contact candidate list of that triangle. Currently, the distance_threshold is fixed at DBL_MAX to keep the exact same behaviour as before. [#2294](https://github.com/chaos-polymtl/lethe/pull/2294)
