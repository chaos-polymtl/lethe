..
  SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
  SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#######################
Anderson-Jackson Filter
#######################

The ``lethe-fluid-sharp-filter`` application filters a snapshot of a resolved CFD-DEM simulation of ``lethe-fluid-sharp`` to obtain the fluid and solid volume fractions and the phase-averaged velocity and pressure of the fluid. These are the fields described by an unresolved CFD-DEM model. Their definition and the algorithm of the filter are presented in :doc:`../../theory/multiphase/cfd_dem/filtering_resolved_cfd-dem`.

The parameter file of the application is the one of the simulation, with the additional ``anderson jackson filter`` subsection:

.. code-block:: text

  mpirun -np 8 lethe-fluid-sharp-filter snapshot.prm

If ``restart = true`` in the ``restart`` subsection (see :doc:`../cfd/restart`), the checkpoint of the simulation is filtered. Otherwise, its initial condition is. The simulation is not advanced in time.

.. note::

  ``lethe-fluid-sharp`` does not know the ``anderson jackson filter`` subsection and rejects a parameter file that contains it.

.. code-block:: text

  subsection anderson jackson filter
    set kernel type                    = gaussian
    set filter width                   = 1
    set gaussian cutoff                = 3
    set quadrature points              = 0
    set cut cell subdivisions          = 4
    set normalize at domain boundaries = false
    set extend velocity beyond walls   = true
    set verbosity                      = quiet
  end

* The ``kernel type`` parameter selects the kernel of the filter. The choices are:

  * ``gaussian``: a Gaussian, truncated at a finite radius and normalized to a unit mass;
  * ``spherical``: a uniform weight in a sphere;
  * ``wendland_c2``: a Wendland C2 kernel, which vanishes smoothly at its support radius. Its quadrature is the most accurate if the support radius covers more than three cells.

* The ``filter width`` parameter is the standard deviation :math:`\sigma` of the ``gaussian`` kernel or the support radius :math:`R` of the two other kernels. The cost of the filter grows as :math:`(R/h)^3` in 3D, where :math:`h` is the size of the cells.

* The ``gaussian cutoff`` parameter is the ratio :math:`R/\sigma` at which the ``gaussian`` kernel is truncated. A value between 3 and 4 is recommended.

* The ``quadrature points`` parameter is the number of Gauss points per direction in a cell. If it is 0, the degree of the velocity plus one is used.

* The ``cut cell subdivisions`` parameter is the number of subdivisions per direction of the quadrature of the cells cut by a particle.

* The ``normalize at domain boundaries`` parameter divides the volume fractions by their sum where the kernel reaches a non-periodic boundary, so that they sum to one. They always do elsewhere.

* The ``extend velocity beyond walls`` parameter fills the part of the kernel that lies beyond the walls with fluid moving at the velocity of the walls. The walls are the boundaries of type ``noslip``, ``function`` and ``function_weak``. If it is ``false``, this part of the kernel is ignored.

* The ``verbosity`` parameter controls the printing of the statistics of the filter. The choices are ``quiet`` and ``verbose``. Two of the statistics measure the quality of the results: the kernel mass must be close to one away from the boundaries, and the integral of the solid volume fraction must be close to the volume of the particles if the domain is periodic.

*******
Outputs
*******

The filtered fields have the degree of the velocity and are written in the output folder of the simulation (see :doc:`../cfd/simulation_control`). The suffix ``_filtered`` is added to the name of the files, which are numbered with the time step of the snapshot. They contain:

* ``filtered_velocity`` and ``filtered_pressure``: phase-averaged velocity and pressure of the fluid;
* ``velocity_gradient``: gradient of the filtered velocity, which is not the average of the gradient of the velocity;
* ``fluid_volume_fraction`` and ``solid_volume_fraction``;
* ``kernel_mass``: integral of the kernel over the domain;
* ``valid``: 1 where the kernel contains fluid. Elsewhere, the filtered velocity and pressure are undefined and set to zero.

***********
Limitations
***********

* Only quadrilateral and hexahedral meshes are supported.
* The shapes defined by IGES files are not supported, since they do not have a signed distance function.
* The cells cut by a particle are found with its signed distance function. Some of them can be missed for the ``rbf`` shapes, whose function overestimates the distance outside of the bounding box of their nodes.
* As in ``lethe-fluid-sharp``, the particles do not have periodic images.
