## [Master] - 2026/12/01

### Added

- MAJOR This PR adds the `t_junction` grid type of the `lethe` meshes: a 2D T-junction made of a left, a right and a side branch, each with its own width and length, attached to a rectangular mixing zone of prescribed size, whose openings and walls have their own boundary IDs. The left and right branches are centered, or flush with the face of the mixing zone opposite the side branch with the optional `flush` grid argument. [#PR](https://github.com/chaos-polymtl/lethe/pull/PR)
- MAJOR This PR adds the `y_junction` grid type of the `lethe` meshes: a 2D Y-junction made of a left and a right branch and a stem, each with its own width and length, whose openings and walls have their own boundary IDs, with a prescribed angle between the left and right branches. Its cells are all quadrilaterals. [#PR](https://github.com/chaos-polymtl/lethe/pull/PR)
