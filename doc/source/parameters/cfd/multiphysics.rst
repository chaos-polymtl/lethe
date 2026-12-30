============
Multiphysics
============

This subsection defines the multiphysics interface of Lethe and enables the solution of Auxiliary Physics in addition to traditional fluid dynamics simulations.

.. code-block:: text

  subsection multiphysics
    set fluid dynamics                  = true

    # Thermal physics
    set heat transfer                   = false
    set viscous dissipation             = false
    set thermal buoyancy force          = false

    # Tracer
    set tracer                          = false

    # Multiphase flow
    # Conservative Level-Set method
    set cls                             = false

    # Cahn-Hilliard equations
    set cahn hilliard                   = false

    # Electromagnetics
    set electromagnetics                = false
    set microwave heating               = false

    #Euler-Euler model for solid phase
    set continuum solid dynamics        = false

    # Quadrature method of moments (requires QMOMKit)
    set qmom                            = false
  end



* ``fluid dynamics``: controls if the fluid dynamics are solved. This is ``true`` by default and can be turned to ``false`` to enable calculation of an auxiliary physic only. When appropriate, this can decrease drastically the computation time. 

.. tip::

  ``fluid dynamics = false`` and ``heat transfer = true`` enables to solve the heat transfer equations with a large time step, with the fluid velocity being defined from the :doc:`initial_conditions`.

* ``heat transfer``: controls if the heat transfer auxiliary physics are solved. This is an advection-diffusion equation. 

  When ``set heat transfer = true``, these optional parameters can be used:
   * ``viscous dissipation``: controls if the viscous dissipation is taken into account in the heat transfer equation.

   * ``thermal buoyancy force``: controls if the thermal buoyancy force is taken into account in the Navier-Stokes equations. The thermal buoyancy force is calculated using the Boussinesq approximation.

  With the solvers of the volume-averaged Navier-Stokes (VANS) equations (``lethe-fluid-vans``, ``lethe-fluid-vans-matrix-free``, ``lethe-fluid-particles`` and ``lethe-fluid-particles-matrix-free``), the :ref:`volume-averaged heat equation <volume-averaged heat equation>` is solved. It does not support ``viscous dissipation``, ``thermal buoyancy force``, ``microwave heating``, the laser heat source, ``calculate heat flux`` in the :doc:`post_processing`, nor a viscosity that depends on the temperature. The simulation stops with an error message if one of them is used.

.. warning::

  In the unresolved CFD-DEM solvers (``lethe-fluid-particles`` and ``lethe-fluid-particles-matrix-free``), the fluid and the particles do not exchange heat yet. The temperature of the fluid is only affected by the particles through the void fraction and the velocity.

.. seealso::

  The heat transfer solver is used in the example :doc:`../../examples/multiphysics/warming-up-a-viscous-fluid/warming-up-a-viscous-fluid`.

* The ``tracer`` parameter adds a passive tracer auxiliary physics. This is an advection-diffusion equation.

.. seealso::

  The tracer solver is used in the example :doc:`../../examples/multiphysics/tracer-in-static-mixer/tracer-in-static-mixer`.

* ``CLS``: enables multiphase flow simulations, with two fluids separated by a free surface, using the Conservative Level-Set method. 

  See :doc:`conservative_level_set` for advanced CLS parameters, :doc:`initial_conditions` for the definition of the CLS conditions and `Physical properties - two phase simulations <https://chaos-polymtl.github.io/lethe/documentation/parameters/cfd/physical_properties.html#two-phase-simulations>`_ for the definition of the physical properties of both fluids.

.. seealso::

  The CLS solver is used in the example :doc:`../../examples/multiphysics/dam-break/dam-break`.

* The ``cahn hilliard`` parameter enables multiphase flow simulations, with two fluids separated by a free surface, using the Cahn-Hilliard equations. 

  See :doc:`cahn_hilliard` for advanced Cahn-Hilliard parameters, :doc:`initial_conditions` for the definition of the Cahn-Hilliard conditions and `Physical properties - two phase simulations <https://chaos-polymtl.github.io/lethe/documentation/parameters/cfd/physical_properties.html#two-phase-simulations>`_ for the definition of the physical properties of both fluids. 

* The ``electromagnetics`` parameter enables the solution of the time-harmonic Maxwell equations. 

  See :doc:`time_harmonic_maxwell` for advanced time-harmonic Maxwell parameters, :doc:`boundary_conditions_multiphysics` for the definition of the electromagnetic boundary conditions and :doc:`physical_properties` for the definition of the physical properties of the medium.

  With the unresolved CFD-DEM solvers (``lethe-fluid-vans`` and ``lethe-fluid-particles``), the electromagnetic properties of the fluid region can account for the particles through an effective medium model. See :ref:`Physical properties - Unresolved dispersed phase <unresolved dispersed phase>`.

  When ``set heat transfer = true``, in addition to the electromagnetic solver, the optional parameter ``microwave heating`` can be used to enable the calculation of the heat source due to the electromagnetic fields. If ``set microwave heating = true``, the following heat source is calculated and added to the right-hand side of the heat transfer equation:

  .. math::

      Q_\text{em}=-\nabla \cdot \overline{\mathbf{S}} = \frac{1}{2}\sigma|\mathbf{E}|^2 + \frac{1}{2}\omega\varepsilon_0\varepsilon_\mathrm{im}|\mathbf{E}|^2 + \frac{1}{2}\omega\mu_0\mu_\mathrm{im}|\mathbf{H}|^2,

  where :math:`\overline{\mathbf{S}}` is the time-averaged Poynting vector, :math:`\sigma` is the conductivity, :math:`\varepsilon_0` is the vacuum permittivity, :math:`\varepsilon_\mathrm{im}` is the imaginary part of the relative permittivity, :math:`\mu_0` is the vacuum permeability, :math:`\mu_\mathrm{im}` is the imaginary part of the relative permeability, and :math:`\mathbf{E}` and :math:`\mathbf{H}` are the electric and magnetic fields, respectively.

.. seealso::

  The electromagnetic solver can be used on its own, an example is available in :doc:`../../examples/multiphysics/waveguide/waveguide`.


* ``continuum solid dynamics``: enables the solid phase of the Euler-Euler model, in which the particles are treated as an interpenetrating continuum described by a solid velocity and a solid volume fraction. It can only be enabled with a volume-averaged Navier-Stokes (VANS) solver.

.. warning::

  The solid phase is under development. Its fields are allocated, written to the output files and checkpointed, but its equations are not solved yet.

* ``qmom``: enables the quadrature method of moments (QMOM) auxiliary physics, which transports user-defined scalars, together with the moments of the particle size distribution. The numbers of user-defined scalars and moments are set in the ``QMOM`` subsection. The moments of particle size distributions, the reconstruction of the quadrature and the evolution of the moments in phase space are computed by the `QMOMKit <https://github.com/polycfd/QMOMKit>`_ library, so Lethe must be compiled with ``-DLETHE_WITH_QMOMKIT=ON`` (see :doc:`../../installation/regular_installation`). Its parameters are described in :doc:`qmom`.

.. warning::

  The QMOM physics is under development. Only the transport of the moments in physical space, with their source terms, is implemented: the scalars and the evolution of the moments in phase space are not available yet (see :doc:`qmom`).
