..
  SPDX-FileCopyrightText: Copyright (c) 2022-2026 The Lethe Authors
  SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

===============
Post-processing
===============

This subsection controls the post-processing other than the forces and torque on the boundary conditions. Default values are

.. code-block:: text

  subsection post-processing
    set verbosity             = quiet
    set output frequency      = 1
    set calculation frequency = 1

    #---------------------------------------------------
    # Fluid dynamics post-processing
    #---------------------------------------------------
    # Kinetic energy calculation
    set calculate kinetic energy = false
    set kinetic energy name      = kinetic_energy

    # Average velocities calculation
    set calculate average velocities      = false
    set initial time for average velocity = 0.0

    # Average temperature calculation
    set calculate average temperature and heat flux        = false
    set initial time for average temperature and heat flux = 0.0

    # Pressure drop calculation
    set calculate pressure drop = false
    set pressure drop name      = pressure_drop
    set inlet boundary id       = 0
    set outlet boundary id      = 1

    # Flow rate at boundaries calculation
    set calculate flow rate = false
    set flow rate name      = flow_rate

    # Enstrophy calculation
    set calculate enstrophy = false
    set enstrophy name      = enstrophy

    # Viscous dissipation
    set calculate viscous dissipation = false
    set viscous dissipation name      = viscous_dissipation

    # Pressure power
    set calculate pressure power = false
    set pressure power name      = pressure_power

    # Output Q-criterion
    set output qcriterion = true

    # Output vorticity
    set output vorticity = true

    # Output velocity gradient
    set output velocity gradient = true

    #---------------------------------------------------
    # Physical properties post-processing
    #---------------------------------------------------
    set calculate apparent viscosity = false
    set apparent viscosity name      = apparent_viscosity

    #---------------------------------------------------
    # Multiphysics post-processing
    #---------------------------------------------------
    # Tracer postprocessing
    set calculate tracer statistics = false
    set tracer statistics name      = tracer_statistics
    set calculate tracer flow rate  = false
    set tracer flow rate name       = tracer_flow_rate

    # QMOM postprocessing
    set calculate qmom statistics = false
    set qmom statistics name      = qmom_statistics
    set calculate qmom flow rate  = false
    set qmom flow rate name       = qmom_flow_rate

    # Thermal postprocessing
    set postprocessed fluid               = both
    set calculate temperature statistics  = false
    set temperature statistics name       = temperature_statistics
    set calculate heat flux               = false
    set heat flux name                    = heat_flux
    set monitored fluid with phase change = fluid_0
    set calculate algebraic melt volume   = false
    set algebraic melt volume name        = melt_volume_alge
    set calculate geometric melt volume   = false
    set geometric melt volume name        = melt_volume_geo
    set melting temperature               = 0

    # Electromagnetic postprocessing
    set calculate electromagnetic power = false
    set electromagnetic power name      = electromagnetic_power

    #---------------------------------------------------
    # Multiphase post-processing
    #---------------------------------------------------
    # CLS and Cahn-Hilliard postprocessing
    set calculate barycenter        = false
    set barycenter name             = barycenter_information
    set calculate mass conservation = true
    set mass conservation name      = mass_conservation_information

    # Other Cahn-Hilliard postprocessing
    set calculate phase statistics = false
    set phase statistics name      = phase_statistics
    set calculate phase energy     = false
    set phase energy name          = phase_energy

    # CFD-DEM postprocessing
    set calculate volume phases = false
    set phase volumes name      = phase_volumes
    set calculate particle energy balance = false
    set particle energy balance name      = particle_energy_balance

    #---------------------------------------------------
    # Isocontour bounding box
    #---------------------------------------------------
    subsection isocontour bounding box
      set number of isocontour bounding boxes = 0
      set variable                            = temperature
      set isovalue                            = 0.0
      set bounding box filename               = isocontour_bounding_box
    end

    #---------------------------------------------------
    # Probing points
    #---------------------------------------------------
    subsection probing points
      set number of probing points = 0
      subsection probe 0
        set location               = 0, 0     # 0, 0, 0 (in 3D)
        set variable               = velocity
        set probing point filename = probe_00
      end
    end

  end

General Parameters
~~~~~~~~~~~~~~~~~~
* ``verbosity``: enables the display of the post-processing values in the terminal. This does not affect the printing of output files. Choices are: ``quiet`` (default, no output) or ``verbose`` (output at every iteration).

* ``calculation frequency``: frequency at which the post-processed quantities are computed.

  .. note::
    Regardless of the value of the ``calculation frequency``, the quantities will be post-processed at the first and last time steps.

* ``output frequency``: frequency at which the enabled post-processing is outputted in the respective file. For ``output frequency = 1`` (default value), results are outputted at each iteration.

  .. attention::
    The ``output frequency`` must be a multiple of the ``calculation frequency``.

Fluid Dynamics Post-processing
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* ``calculate kinetic energy``: controls if calculation of kinetic energy is enabled. 
    * ``kinetic energy name``: output filename for kinetic energy calculations.
    * The kinetic energy :math:`{E}_k` is calculated as 

    .. math::
      {E}_k =  \frac{1}{2 \Omega} \int_{\Omega} \mathbf{u} \cdot \mathbf{u} \ \mathrm{d} \Omega

    with :math:`\Omega` representing the volume of the domain and :math:`\mathbf{u}` the velocity.
    

* ``calculate average velocities``: controls if calculation of time-averaged velocities is enabled.
    * ``initial time for average velocity``: initial time used for the average velocities calculations.
    * In the solvers of the volume-averaged Navier-Stokes equations (``lethe-fluid-vans``, ``lethe-fluid-vans-matrix-free``, ``lethe-fluid-particles`` and ``lethe-fluid-particles-matrix-free``), the time averages weighted by the void fraction :math:`\varepsilon` are also calculated. On top of the time-averaged velocities, pressure and Reynolds stresses, the following fields are written in the output files:

      * ``average_void_fraction_velocity``: :math:`\langle \varepsilon \mathbf{u} \rangle`, the time average of the product of the void fraction and the velocity;
      * ``average_void_fraction``: :math:`\langle \varepsilon \rangle`;
      * ``void_fraction_velocity_covariance``: :math:`\langle \varepsilon' \mathbf{u}' \rangle`, the covariance of the void fraction and of the velocity;
      * ``void_fraction_variance``: :math:`\langle \varepsilon' \varepsilon' \rangle`.

      The fluctuations are defined with respect to the time averages, :math:`\varepsilon' = \varepsilon - \langle \varepsilon \rangle` and :math:`\mathbf{u}' = \mathbf{u} - \langle \mathbf{u} \rangle`, so that :math:`\langle \varepsilon \mathbf{u} \rangle = \langle \varepsilon \rangle \langle \mathbf{u} \rangle + \langle \varepsilon' \mathbf{u}' \rangle`. The covariance and the variance are accumulated with the weighted Welford algorithm, which gives the exact time-weighted covariance of the samples, also with an adaptive time step. The void fraction is interpolated at the velocity support points, where all these fields are calculated. ``average_void_fraction`` and ``void_fraction_variance`` use the pressure interpolation, so every pressure support point must also be a velocity support point: Q3-Q2 elements, for example, are not supported.
* ``calculate average temperature and heat flux``: controls if calculation of time-averaged temperature and time-averaged heat flux is enabled.
    * ``initial time for average temperature and heat flux``: initial time used for the average temperature and heat flux calculations.

.. tip::

    The ``initial time for average temperature and heat flux`` or ``initial time for average velocity`` can be modified before restarting a simulation. If the ``initial time for average temperature heat flux`` or ``initial time for average velocity`` parameters are greater than the simulation time at the restart, the time-averaged temperature and heat flux are reinitialized. This approach allows the use of completed simulations as initial conditions while still enabling the computation of time-averaged quantities.

* ``calculate pressure drop``: controls if calculation of the pressure drop from the inlet boundary to the outlet boundary is enabled.
    * ``inlet boundary id`` and ``outlet boundary id``: define the IDs for inlet and outlet boundaries, respectively. 
    * ``pressure drop name``: output filename for pressure drop calculations.
    * The pressure drop :math:`\Delta p` and total pressure drop :math:`\Delta p_\text{total}` are calculated as:

    .. math::
      \Delta p =  \frac{ \int_{\Gamma_\text{inlet}} p \mathrm{d} \Gamma}{\int_{\Gamma_\text{inlet}} 1 \mathrm{d} \Gamma} - \frac{ \int_{\Gamma_\text{outlet}} p \mathrm{d} \Gamma}{\int_{\Gamma_\text{outlet}} 1 \mathrm{d} \Gamma}

    .. math::
      \Delta p_\text{total} =  \frac{ \int_{\Gamma_\text{inlet}} (p + \frac{1}{2} \mathbf{u} \cdot \mathbf{u}) \mathrm{d} \Gamma}{\int_{\Gamma_\text{inlet}} \mathrm{d} \Gamma} - \frac{ \int_{\Gamma_\text{outlet}} (p + \frac{1}{2} \mathbf{u} \cdot \mathbf{u}) \mathrm{d} \Gamma}{\int_{\Gamma_\text{outlet}} \mathrm{d} \Gamma}

    with :math:`\Gamma` representing the boundary, :math:`\mathbf{u}` the velocity  and :math:`p` the pressure.

* ``calculate flow rate``: controls if calculation of the volumetric flow rates at every boundary is enabled.
    * ``flow rate name``: output filename for flow rate calculations.
    * The flow rate :math:`Q` is calculated as such, with :math:`\Gamma` representing the boundary, :math:`\mathbf{u}` the velocity and :math:`\mathbf{n}` the vector normal to the surface:

.. math::
    Q =  \int_{\Gamma} \mathbf{n} \cdot \mathbf{u} d \Gamma

* ``calculate enstrophy``: controls if the volume-averaged enstrophy is calculated.
    * ``enstrophy name``: output filename for enstrophy calculations.
    * The enstrophy :math:`\mathcal{E}` is calculated as 

    .. math::
      \mathcal{E} =  \frac{1}{2 \Omega} \int_{\Omega} \mathbf{\omega} \cdot \mathbf{\omega} \mathrm{d} \Omega

    with :math:`\Omega` representing the volume of the domain and :math:`\mathbf{\omega}` the vorticity.

* ``calculate viscous dissipation``: controls if the viscous dissipation is calculated.
    * ``viscous dissipation name``: output filename for the viscous dissipation calculations.
    * The viscous dissipation is calculated as 

    .. math::
       \frac{1}{\Omega} \int_{\Omega} \mathbf{\tau} : \nabla\mathbf{u} \mathrm{d} \Omega

    with :math:`\Omega` representing the volume of the domain and :math:`\mathbf{\tau}` the deviatoric stress tensor.

* ``calculate pressure power``: controls if the pressure power is calculated.
    * ``pressure power name``: output filename for the pressure power calculations.
    * The pressure power is calculated as

    .. math::
       \frac{1}{\Omega} \int_{\Omega}  \nabla p \cdot \mathbf{u} \mathrm{d} \Omega

    with :math:`\Omega` representing the volume of the domain, :math:`\mathbf{u}` the velocity  and :math:`p` the pressure.

* ``output qcriterion``, ``output vorticity``, ``output velocity gradient``: control whether the Q-criterion, vorticity, and velocity gradient fields, respectively, are included in the output files.

  .. tip::
    When the size of ``.pvd`` / ``.vtu`` files is a concern, consider disabling the output of some/all of these three fields if they are unnecessary in the analysis.

  .. warning::
    ``output qcriterion``, ``output vorticity``, ``output velocity gradient`` are only applicable to ``lethe-fluid`` solvers.

Physical Properties Post-processing
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* ``calculate apparent viscosity``: controls if parameter calculation of an apparent viscosity is enabled, when using a non Newtonian flow (see section Physical properties - :ref:`rheological_models`). This is mainly used to define the Reynolds number `a posteriori`. 
    * ``apparent viscosity name``: output filename for apparent viscosity calculations.

Multiphysics Post-processing
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* ``calculate tracer statistics``: controls if calculation of tracer statistics is enabled. Statistics include: minimum, maximum, average and standard-deviation.

    * ``tracer statistics name``: output filename for tracer statistics calculations.

* ``calculate tracer flow rate``: controls if the tracer flow rate through every boundary is calculated. For every boundary :math:`\Gamma`, the tracer flow rate :math:`F` is the sum of its diffusive and advective fluxes:

  .. math::
      F = \int_{\Gamma} \left( D \nabla \phi \cdot \mathbf{n} - \phi \, \mathbf{u} \cdot \mathbf{n} \right) d \Gamma

  with :math:`\phi` the tracer concentration inside the domain, :math:`D` the tracer diffusivity, :math:`\mathbf{u}` the velocity and :math:`\mathbf{n}` the outward normal vector, so that the flow rate is positive where the tracer enters the domain.

    * ``tracer flow rate name``: output filename for tracer flow rate calculations.

* ``calculate qmom statistics``: controls if calculation of the statistics of the scalars and moments of the QMOM physics is enabled. Statistics include: minimum, maximum, average and standard-deviation of each scalar and moment. The output table has one column per statistic and per field, named after the field, for example ``moment_0_average``.

.. warning::
    Do not forget to ``set qmom = true`` in the :doc:`multiphysics` subsection of the ``.prm``.

    * ``qmom statistics name``: output filename for QMOM statistics calculations.

* ``calculate qmom flow rate``: controls if the flow rates of the QMOM scalars and moments through every boundary are calculated. For every boundary :math:`\Gamma`, the output file has the volumetric flow rate :math:`Q` and the flow rate :math:`F_c` of every scalar and moment :math:`\zeta_c`:

  .. math::
      Q = \int_{\Gamma} \mathbf{u} \cdot \mathbf{n} \, d \Gamma, \qquad F_c = \int_{\Gamma} \zeta_c \, \mathbf{u} \cdot \mathbf{n} \, d \Gamma

  with :math:`\mathbf{u}` the velocity and :math:`\mathbf{n}` the outward normal vector, so that the flow rates are positive where the flow leaves the domain. :math:`\zeta_c` is the value of the scalar or moment inside the domain.

  * ``qmom flow rate name``: output filename for QMOM flow rates calculations.

* ``postprocessed fluid``: fluid domain used for thermal postprocesses. Choices are : ``fluid_0``, ``fluid_1``, or ``both`` (default).
    * For monophasic simulations (``set cls = false`` in :doc:`multiphysics`), ``both`` and ``fluid_0`` are equivalent and the temperature statistics are computed over the entire domain.
    * For multiphasic simulations (``set cls = true`` in :doc:`multiphysics`), temperature statistics can be computed over the entire domain (``both``) or inside a given fluid only (``fluid_0`` or ``fluid_1``), with the fluid IDs defined in Physical properties - :ref:`two phase simulations`.

    .. note::

        The output files will have a suffix depending on the ``postprocessed fluid``: ``fluid_0``, ``fluid_1`` and ``all_domain``.

* ``calculate temperature statistics``: controls if calculation of temperature statistics is enabled. Statistics include: minimum, maximum, average and standard-deviation.

    * ``temperature statistics name``: output filename for temperature statistics calculations.

    .. admonition:: Example of temperature statistics table:

        .. code-block:: text

             time  min    max    average std-dev 
            0.0000 0.0000 3.9434  0.1515  0.6943 
            0.2000 2.5183 4.9390  3.3917  0.7229 

* ``calculate heat flux``: controls if calculation of heat flux is enabled. If enabled, these quantities are postprocessed: 

  1. the total heat flux :math:`q_{tot}` for each :ref:`heat transfer bc` boundary condition. The total heat flux on a boundary :math:`\Gamma` is defined as:

  .. math:: 

      q_\text{tot} = \int_\Gamma (\rho C_p \mathbf{u} \mathbf{T} - k \nabla \mathbf{T}) \cdot \mathbf{n}


  The output table is appended with one column per :ref:`heat transfer bc` boundary condition, named ``bc_i`` where ``i`` is the index of the boundary in the parameter file.

  2. the convective heat flux :math:`q_\text{conv}` for each :ref:`heat transfer bc` boundary condition. The convective heat flux on a boundary :math:`\Gamma` is defined as:

  .. math:: 

      q_\text{conv} = \int_\Gamma  h (\mathbf{T}-\mathbf{T}_\infty)

  The output table is appended with one column per :ref:`heat transfer bc` boundary condition, named ``bc_i`` where ``i`` is the index of the boundary in the parameter file.

  3. the thermal energy (:math:`\mathbf{Q} = m c_p \mathbf{T}`) over the domain defined by ``postprocessed fluid``. 

  4. if there is a :doc:`nitsche`, the total heat fluxes on each solid: :math:`q_\text{nitsche} = \beta_\text{heat} \left( \mathbf{T}_\text{nitsche} - \mathbf{T} \right)`

  The output table is appended with one column per solid, named ``nitsche_solid_i`` where ``i`` is the index of the ``nitsche solid`` in the parameter file.

  .. warning ::

      Do not forget to ``set enable heat boundary condition = true`` in the :doc:`nitsche` subsection of the ``.prm``.


  * ``heat flux name``: output filename for heat flux calculations.

    .. admonition:: Example of heat flux table:

        .. code-block:: text

		 time  total_flux_bc_0 convective_flux_bc_0 thermal_energy_fluid flux_nitsche_solid_0 
		0.0000          0.0000               0.0000               0.0000            1000.0000 
		1.0000         -0.9732               0.0000               1.4856               0.9732 

* ``monitored fluid with phase change``:  fluid with phase change properties, either ``fluid_0`` or ``fluid_1`` (for CLS multiphase flows). The current implementation does not track two melt volumes simultaneously.

* ``calculate algebraic melt volume``: calculates the algebraic melt volume in simulations with phase change. The algebraic melt volume (:math:`V_\mathrm{i,melt,alge}` with :math:`i \in \{0,1\}` depending on the fluid) corresponds to the volume (surface, in 2D) integral of the liquid fraction in the specified ``monitored fluid with phase change`` domain:

  .. math::
    V_{i\mathrm{,melt,alge}} = \int_{\Omega_i} \alpha_{i\mathrm{,liquid}} \, \mathrm{d}\Omega

  where :math:`\alpha_{i\mathrm{,liquid}} = \frac{T-T_{i\mathrm{,solidus}}}{T_{i\mathrm{,liquidus}} - T_{i\mathrm{,solidus}}}` is the liquid fraction of fluid :math:`i` with :math:`T_{i\mathrm{,solidus}}` and :math:`T_{i\mathrm{,liquidus}}` respectively the solidus and liquidus temperatures of fluid :math:`i`, and :math:`T` is the temperature.

  .. warning::

    This is compatible with CLS two-phase flows. However, only one of the two fluids can be a fluid identified with phase change using the parameter ``monitored fluid with phase change``.

  .. attention::

    At least one of the :doc:`physical property models<./physical_properties>` have to be defined as ``phase_change`` and ``liquidus temperature`` as well as ``solidus temperature`` have to be set to compute the algebraic melt volume.

  * ``algebraic melt volume name``: name of the output file containing the time evolution of the algebraic melt volume.

* ``calculate geometric melt volume``: computes the geometric melt volume (surface, in 2D) and contour area (length, in 2D) in simulations with phase change. The melt volume corresponds to the volume integral of the melted phase of the fluid with phase change. The geometric melt volume (:math:`V_\mathrm{i,melt,geo}` with :math:`i \in \{0,1\}` depending on the fluid) is characterized by temperatures above the fluid's melting temperature (:math:`T_\mathrm{melt}`):

  .. math::
    V_\mathrm{i,melt,geo} = \int_{\Omega_\mathrm{i,melt,geo}} \mathrm{d}\Omega

  with  :math:`\Omega_\mathrm{i,melt,geo} = \{\vec{x} \in \Omega_i | T > T_\mathrm{melt} \}`.

  .. warning::

    This is compatible with CLS two-phase flows. However, only one of the two fluids can be a fluid identified with phase change using the parameter ``monitored fluid with phase change``.

  * ``geometric melt volume name``: name of the output file containing the time evolution of the geometric melt volume.
  * ``melting temperature``: temperature above which the fluid is considered melted.

* ``calculate electromagnetic power``: controls if the calculation of the electromagnetic powers is enabled for the time-harmonic Maxwell equations. The powers are computed after each solve of the time-harmonic Maxwell equations and written in the file ``<electromagnetic power name>.dat`` of the output folder. They are defined below with the non-dimensional fields :math:`\mathbf{E}` and :math:`\mathbf{H}` of the time-harmonic Maxwell equations. If the ``electromagnetic scaling type`` is not ``none``, they are converted to W by the factor :math:`E_0^2 L^2 / Z_0`, where :math:`E_0` is the electric field amplitude used to scale the solution (in V/m), :math:`L` is the length unit of the mesh (in m) and :math:`Z_0` is the impedance of free space. Otherwise, they are non-dimensional. The following powers are computed:

  1. The net power entering the domain through each boundary :math:`\Gamma`, i.e. the flux of the time-averaged Poynting vector through :math:`\Gamma`, where :math:`\mathbf{n}` is the outward normal and :math:`\mathbf{E}_T` is the tangential electric field:

  .. math::

      P_\text{net} = -\frac{1}{2}\int_\Gamma \mathrm{Re}\left(\mathbf{E}\times\mathbf{H}^*\right)\cdot\mathbf{n} \,\mathrm{d}\Gamma = \frac{1}{2}\int_\Gamma \mathrm{Re}\left(\mathbf{E}_T \cdot (\mathbf{n}\times\mathbf{H})^*\right) \mathrm{d}\Gamma

  For each boundary with a ``pec``, ``pmc``, ``electric_field`` or ``magnetic_field`` boundary condition, the output table is appended with one column, named ``net_power_bc_i``, where ``i`` is the boundary id.

  .. Tip::
    The net power through the ``pec`` and ``pmc`` boundaries must vanish, which provides a sanity check.

  2. The incident power :math:`P_\text{in}`, the outgoing power :math:`P_\text{out}` and the cross power :math:`P_\text{cross}` (the Poynting flux due to the interaction between the incident and outgoing waves) for each Robin boundary, i.e. each boundary with a ``silver_muller``, ``impedance_boundary`` or ``waveguide_port`` boundary condition, which all follow the same boundary condition :math:`\mathbf{n}\times\mathbf{H} + Y\mathbf{E}_T = \mathbf{g}`. The total tangential electric field on the boundary :math:`\mathbf{E}_T` is split into an incident wave entering the domain, :math:`\mathbf{n}\times\mathbf{H}_\text{in} = Y\mathbf{E}_\text{in}`, and an outgoing wave, :math:`\mathbf{n}\times\mathbf{H}_\text{out} = -Y\mathbf{E}_\text{out}`. The boundary condition then gives :math:`\mathbf{E}_\text{in} = \mathbf{g}/(2Y)` and :math:`\mathbf{E}_\text{out} = \mathbf{E}_T - \mathbf{E}_\text{in}`. Consequently, the powers are defined from the Poynting flux of each wave as:

  .. math::

      P_\text{in} = \frac{1}{2}\int_\Gamma \mathrm{Re}(Y)|\mathbf{E}_\text{in}|^2 \,\mathrm{d}\Gamma \qquad P_\text{out} = \frac{1}{2}\int_\Gamma \mathrm{Re}(Y)|\mathbf{E}_\text{out}|^2 \,\mathrm{d}\Gamma \qquad P_\text{cross} = \int_\Gamma \mathrm{Im}(Y)\,\mathrm{Im}\left(\mathbf{E}_\text{out}\cdot\mathbf{E}_\text{in}^*\right) \mathrm{d}\Gamma

  such that the net power entering the domain through the boundary is :math:`P_\text{net} = P_\text{in} - P_\text{out} + P_\text{cross}`. The output table is appended with the columns ``incident_power_bc_i``, ``outgoing_power_bc_i`` and ``cross_power_bc_i``, where ``i`` is the boundary id.

  3. The power absorbed in each material :math:`\Omega_m`:

  .. math::

      P_\text{abs} = \frac{\omega}{2}\int_{\Omega_m} \left((\varepsilon_r'' + \sigma_r)|\mathbf{E}|^2 + \mu_r''|\mathbf{H}|^2\right) \mathrm{d}\Omega

  where :math:`\omega` is the non-dimensional angular frequency, :math:`\varepsilon_r''` and :math:`\mu_r''` are the imaginary parts of the relative electric permittivity and magnetic permeability, and :math:`\sigma_r` is the dimensionless electric conductivity (see :doc:`physical properties <physical_properties>`). The output table is appended with one column per material, named ``absorbed_power_material_i``, where ``i`` is the material id (``0`` for the fluid and ``i`` for the i-th solid). With an effective medium (e.g., the ``bruggeman`` model of the unresolved CFD-DEM solvers), the fluid and the unresolved dispersed phase form a single mixture, so the power absorbed by the particles is included in the power of the fluid (material ``0``). With thermal particles, this power is given to the particles as a heat source (see :ref:`particle-microwave-heating`).

  If ``verbosity = verbose``, a summary is also printed in the terminal. It lists the powers of all the boundaries, the power absorbed in each material and the power balance, with the labels of the summary:

  .. math::

      \begin{align}
        \text{incident} &= \sum_{\text{Robin}} P_\text{in}, &
        \text{reflected} &= \sum_{\text{Robin},\, P_\text{in} > 0} P_\text{out}, &
        \text{transmitted} &= \sum_{\text{Robin},\, P_\text{in} = 0} P_\text{out}, \\
        \text{cross} &= \sum_{\text{Robin}} P_\text{cross}, &
        \text{imposed} &= \sum_{\text{non-Robin}} P_\text{net}, &
        \text{absorbed} &= \sum_{\Omega_m} P_\text{abs},
      \end{align}

  where the sums are over the boundaries of the indicated type and over the materials. The reflected power is the outgoing power of the excited Robin boundaries. If several boundaries are excited (e.g., several waveguide ports), the outgoing power of each of them also contains the power transmitted from the other excited boundaries, which cannot be distinguished from the reflected power. The imbalance is:

  .. math::

      \text{imbalance} = \text{incident} - \text{reflected} - \text{transmitted} + \text{cross} + \text{imposed} - \text{absorbed}

  The percentages are relative to the incident power. If no Robin boundary is excited, for instance when the excitation is imposed with an ``electric_field`` boundary condition, there is no incident power and the percentages are relative to the power entering the domain, i.e. the sum of the positive net powers of the boundaries. If this power is also zero, the percentages are not defined and are written as ``-``.

  .. Tip::
    The power imbalance, which vanishes for the exact solution by the Poynting theorem, can be used as a proxy to measure the numerical error. It includes both the discretization error and the error of the linear solver, since the linear system is only solved up to the ``relative residual`` or the ``absolute residual`` (which ever is the biggest) of the ``electromagnetics`` linear solver. If the imbalance does not decrease when the mesh is refined, the tolerance of the linear solver is likely too loose.

  * ``electromagnetic power name``: output filename for the electromagnetic power calculations.

Multiphase Post-processing
~~~~~~~~~~~~~~~~~~~~~~~~~~

* ``calculate barycenter``: calculates the barycenter of ``fluid 1`` and its velocity in CLS and Cahn-Hilliard simulations.

  Two definitions are used for CLS simulation:

  * the algebraic definition where the barycenter :math:`\mathbf{x_b}` and its velocity :math:`\mathbf{v_b}` are

    .. math::

        \mathbf{x_b} = \frac{\int_{\Omega} \psi \mathbf{x} \mathrm{d}\Omega }{\int_{\Omega} \psi \mathrm{d}\Omega}

    .. math::

        \mathbf{v_b} = \frac{\int_{\Omega} \psi \mathbf{u} \mathrm{d}\Omega }{\int_{\Omega} \psi \mathrm{d}\Omega}

    with :math:`\psi \in [0,1]` corresponding to the filtered phase indicator, and

  * the geometric definition where the barycenter :math:`\mathbf{x_{b,geo}}` and its velocity :math:`\mathbf{v_{b,geo}}` are

    .. math::

        \mathbf{x_{b,geo}} = \frac{\int_{\Omega_1} \mathbf{x} \mathrm{d}\Omega }{\int_{\Omega_1}  \mathrm{d}\Omega}

    .. math::

        \mathbf{v_{b,geo}} = \frac{\int_{\Omega_1} \mathbf{u} \mathrm{d}\Omega }{\int_{\Omega_1} \mathrm{d}\Omega}

    where :math:`\Omega_1 = \{\mathbf{x} \in \Omega | \phi \geq 0.5 \}`.

  
  For Cahn-Hilliard the formula is slightly different since the phase order parameter :math:`\phi` belongs to the :math:`[-1,1]` interval:
  
  .. math::

      \mathbf{x_b} = \frac{\int_{\Omega} 0.5(1-\phi) \mathbf{x} \mathrm{d}\Omega }{\int_{\Omega} 0.5(1-\phi) \mathrm{d}\Omega}

  .. math::

      \mathbf{v_b} = \frac{\int_{\Omega} 0.5(1-\phi) \mathbf{u} \mathrm{d}\Omega }{\int_{\Omega} 0.5(1-\phi) \mathrm{d}\Omega}
      
  where :math:`\phi` is the phase order parameter.
  
  
* ``barycenter name``: name of the output file containing the position and velocity of the barycenter for CLS and Cahn-Hilliard simulations. The default file name is ``barycenter_information``.

* ``calculate mass conservation``: calculates the mass and momentum of both fluids for CLS simulations.

* ``mass conservation name``: name of the output file containing the mass of both fluids for CLS simulations. The default file name is ``mass_conservation_information``.
  
* ``calculate phase statistics``: outputs Cahn-Hilliard phase statistics, including minimum, maximum, average, integral of the phase order parameter, and the volume of each phase.

  .. warning ::

      ``calculate phase statistics = true`` only works with the :doc:`cahn_hilliard` solver.

* ``phase statistics name``: name of the output file containing phase order parameter statistics from Cahn-Hilliard simulations. The default file name is ``phase_statistics``. It is stored in the output folder with in a  ``.dat`` file.

* ``calculate phase energy``: outputs Cahn-Hilliard phase energies, including bulk energy, interface energy and total energy. The energies are computed as follow:

  .. math::

     E_{bulk} = \int_{\Omega} (1-\phi^2)^2 \mathrm{d}\Omega 
      
  .. math::

     E_{interface} = \int_{\Omega} 0.5\epsilon^2|\nabla \phi |^2 \mathrm{d}\Omega 
      
  .. math::

     E_{total} = E_{bulk} + E_{interface}  
    
  where :math:`\epsilon` is the numerical interface thickness. Note that these energies are not homogeneous to physical energies. Nonetheless, they are a convenient way to track the system's evolution.
  
  .. warning ::

      ``calculate phase energy = true`` only works with the :doc:`cahn_hilliard` solver.


* ``phase energy name``: name of the output file containing phase energies from Cahn-Hilliard simulations. The default file name is ``phase_energy``.

* ``calculate phase volumes``: outputs total volume of fluid phase and total volume of solid phase in CFD-DEM simulation. These volumes are computed as follow:

  .. math::

     V_{fluid} = \int_{\Omega} \varepsilon_f \mathrm{d}\Omega 
      
  .. math::

     V_{solid} = \int_{\Omega} (1 - \varepsilon_f) \mathrm{d}\Omega 
      
  where :math:`\varepsilon` is the void fraction.  This is a convenient way to check if the volume of each phase is conserved.
  
  .. warning ::

      ``calculate phase volumes = true`` only works with the ``lethe-fluid-particle`` solver.


* ``phase volumes name``: name of the output file containing phase energies from Cahn-Hilliard simulations. The default file name is ``phase_volumes``.

* ``calculate particle energy balance``: outputs the energy balance of the thermal particles (``solver type = dem_mp``) at every CFD time step in CFD-DEM simulations. The rate of change of the thermal energy of the particles over the DEM iterations of the time step is compared with the sum of their heat sources:

  .. math::

     \frac{1}{\Delta t} \sum_i m_i c_{p,i} \left( T_i^{n+1} - T_i^{n} \right) = \sum_i Q_i

  where :math:`m_i`, :math:`c_{p,i}`, :math:`T_i` and :math:`Q_i` are the mass, specific heat, temperature and heat source of particle :math:`i`, and :math:`\Delta t` is the CFD time step. When the electromagnetics are solved, the balance also contains the electromagnetic power dissipated in the mixture, the power lost (dissipated at the quadrature points that no particle covers) and the power given to the particles, which is the difference of the first two. The balance is printed when ``verbosity = verbose``, with the number of digits set by ``log precision`` in the simulation control.

  .. warning ::

      ``calculate particle energy balance = true`` only works with the ``lethe-fluid-particles`` and ``lethe-fluid-particles-matrix-free`` solvers and thermal particles.

* ``particle energy balance name``: name of the output file containing the energy balance of the particles in CFD-DEM simulations. The file is stored in the output folder. The default file name is ``particle_energy_balance``.

Isocontour Bounding Box
~~~~~~~~~~~~~~~~~~~~~~~
The ``isocontour bounding box`` subsection defines isocontours to be monitored. This is used to get the time evolution of the bounding boxes of isocontours of one or multiple fields:
  - In 2D: :math:`x_\mathrm{min}`, :math:`x_\mathrm{max}`, :math:`y_\mathrm{min}`, and :math:`y_\mathrm{max}`;
  - In 3D: :math:`x_\mathrm{min}`, :math:`x_\mathrm{max}`, :math:`y_\mathrm{min}`, :math:`y_\mathrm{max}`, :math:`z_\mathrm{min}`, and :math:`z_\mathrm{max}`.

This feature can be used to evaluate heights, depths, or lengths when quantities of interests are known prior to running simulations. Each isocontour's bounding values in function of time is stored in a separate ``.dat`` file with named as specified with ``bounding box filename``.

.. warning::
  If, during simulation, a tracked isocontour is not detected within the simulated domain at a given simulation time, no entry will be made for that time. This means that if an empty ``.dat`` file is outputted, the tracked isocontour was not present in the domain during the simulated time.

* ``number of isocontour bounding boxes``: number of monitored isocontours.

* ``variable``: variable(s) used to define the monitored isocontour(s). Each entry corresponds to a different isocontour. When multiple isocontours are defined, the different variables must be separated by commas (e.g., ``set variable = phase, temperature, temperature``) and follow the same order as ``isovalue`` and ``bounding box filename``.

  .. note::
    At the moment, only isocontours on the ``temperature`` and ``phase`` (:doc:`CLS<../../../theory/multiphase/cfd/cls>` phase indicator) are implemented.

* ``isovalue``: isovalue(s) of monitored isocontour(s). When multiple isocontours are defined, the different isovalues must be separated by commas (e.g., ``set isovalue = 0.5, 300, 500``) and follow the same order as ``variable`` and ``bounding box filename``.

* ``bounding box filename``: filename(s) for outputted isocontour(s). When multiple isocontours are defined, the different filenames must be separated by commas (e.g., ``set bounding box filename = interface_bounding_box, solidus_bounding_box, liquidus_bounding_box``) and follow the same order as ``variable`` and ``isovalue``.

Probing points
~~~~~~~~~~~~~~

The ``probing points`` subsection defines probes that can evaluate ``variable`` (e.g., velocity) values at remote locations of the domain throughout the simulation. Each probe has its own subsection ``probe x``, where ``x`` is the ID of the probe ranging from ``0`` to  ``number of probing points - 1``. The monitored time-evolving values are saved in a ``.dat`` file (``probing point filename``). Each probe has its own ``location``, list of variables and output file. A given probe can evaluate multiple variables as specified below. All variable values of a same probe are saved in the same output file. Each scalar field represents a column and the same goes for each component of vector fields.

* ``number of probing points``: number of probes defined.

  .. attention::
    A maximum of 100 probes can be defined.

* ``location``: location of the probing point. Separate components of the points with commas.

* ``variable``: variable or list of variables (separated by commas) to evaluate at the probing location.

  .. note::
    The current implementation only allows for probing the ``velocity``, the ``pressure``, the CLS ``phase`` indicator, and the ``temperature``. Other variables will follow in a subsequent implementation.

* ``probing point filename``: base name for the output file of the probe. The file written by the solver is ``probe_<id>_<probing point filename>.dat``, where ``<id>`` is the two-digit ID of the probe. For instance, ``set probing point filename = wake_center`` in ``subsection probe 3`` yields ``probe_03_wake_center.dat``. The file is written in the ``output path`` specified in the :doc:`simulation_control` subsection.

  .. note::
    The first column of the output file is the ``time``. It is followed by one column per probed scalar variable (``pressure``, ``phase`` or ``temperature``) and by one column per component for vector variables (``velocity_x``, ``velocity_y`` and, in 3D, ``velocity_z``).

.. tip::
  The probes are evaluated at every ``calculation frequency`` iteration and the output files are (re)written at every ``output frequency`` iteration. Setting ``calculation frequency = 1`` and a larger ``output frequency`` is convenient to monitor a signal at every time step without writing to the disk too often. The values accumulated by the probes are stored in the checkpoint files, so they are recovered when a simulation is restarted.
