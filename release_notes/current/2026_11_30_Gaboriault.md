## [Master] - 2026/11/30

### Changed

- MINOR The broad search of the particle-solid surface contacts is faster, and its result is unchanged. The mapping of a solid surface now returns each triangle with the background cells to which it is mapped. After each mapping, each triangle is paired once with its background cells: the background cells to which it is mapped and their neighbors. Each broad search then keeps, for each triangle, the background cells that hold particles, instead of storing a map of every candidate particle per triangle. The fine search builds the particle-triangle pairs from the particles of these background cells and keeps the contact history of the pairs it finds again. [#2253](https://github.com/chaos-polymtl/lethe/pull/2253)
