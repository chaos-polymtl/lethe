## [Master] - 2026/12/07

### Fixed

- MINOR This PR fixes the QMOM phase-space evolution, which aborted when the transport left a degree of freedom with a negative number density of round-off size (e.g. -1e-305 particles/m^3). QMOMKit considers the moments empty when the number density is non-negative and below its cutoff (1e-30), but rejects any negative one. A number density smaller than this cutoff in magnitude is now empty, whatever its sign. [#PR](link)
