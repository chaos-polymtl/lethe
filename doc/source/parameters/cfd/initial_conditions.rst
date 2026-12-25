==================
Initial Conditions
==================

It is often necessary to set-up complex initial conditions when simulating transient problems. Furthermore, setting a coherent initial condition can greatly help the convergence of steady-state problems. Lethe offers three different strategies to set initial conditions : Nodal (through a function), L2 projection (through a function) and viscous. The viscous strategy solves the same CFD problem but with a user-defined kinematic viscosity. This can allow the user to initialize the velocity field with a Stokes-like flow for which convergence can be obtained more easily.

.. code-block:: text

  subsection initial conditions
    # Type of initial conditions. Choices are L2projection, viscous, nodal or average_velocity_profile
    set type                = nodal

    # Kinematic viscosity for viscous initial conditions
    set kinematic viscosity = 1

    subsection uvwp
      set Function expression = 0; 0; 0; 0
    end

    subsection CLS
      set Function expression = if (x<0.5 & y<1, 1, 0)
      set smoothing type = none # <none|diffusive|geometric>
      set diffusion factor = 1
    end

    subsection temperature
      set Function expression = 0
    end

    subsection cahn hilliard
     set Function expression = if (x<0.5 & y<1, 1, -1); 0
    end


    subsection continuum solid dynamics
      set Function expression = 0; 0; if (y<0.5, 0.55, 0)
    end

    subsection QMOM
      subsection scalars
        set Function expression = 0
      end
      subsection particle distribution
        set type                = none
        set Function expression = 0
      end
    end

    subsection ramp
      subsection kinematic viscosity
        set initial kinematic viscosity = 1.0
        set iterations                  = 0
        set alpha                       = 0.5
      end
      subsection n
        set initial n  = 1.0
        set iterations = 0
        set alpha      = 0.5
      end
    end

    subsection average velocity profile
      set checkpoint folder    = ./
      set checkpoint file name = restart
    end
  end


* The ``type`` parameter indicates which strategy is used to impose the initial conditions. The choices are : ``L2projection``, ``viscous``, ``nodal``, ``ramp`` or ``average_velocity_profile``.

* The ``kinematic viscosity`` parameter controls the kinematic viscosity that is  used to solve the Navier-Stokes equations when the viscous initial condition is chosen.

* The ``subsection uvwp`` allows the user to select a function (velocity-pressure) to set a nodal or L2 projection initial condition.

* The ``subsection CLS`` defines the areas where both fluids lay at the initial state (see section :doc:`multiphysics`). In this example, the ``Function expression`` is used with a boolean condition to establish the region where the fluid indicator is :math:`0` or :math:`1`: ``if (condition, value if true, value if false)``. ``if (x<0.5 & y<1, 1, 0)`` means that ``fluid 1`` initially fills the surface where ``x<0.5`` and ``y<1``, the rest being filled with ``fluid 0``.

  .. note::
    The ``Function expression`` can be used to establish an even more complex free surface initial geometry. For example, one can create a circle of fluid : ``if ( (x^2+y^2)<=(r)^2 ,1,0)``

  * The ``smoothing type`` allows to smooth the CLS initial condition and avoid a staircase definition of the free surface.

    * When the parameter ``smoothing type = diffusive``, the initial condition is projected following:

    .. math::
      \psi(\Omega_K) = \int_{\Omega_K} \phi d\Omega

    .. math::
      \int_\Omega \left( \psi^* v + \eta_\psi \nabla \psi^* \cdot \nabla v  \right) d\Omega = \int_\Omega \psi v  d\Omega

    where :math:`\psi(\Omega_K)` corresponds to a color function value on the Kth element, :math:`\phi` is the phase indicator, :math:`\psi^*` is the smoothed phase indicator, :math:`\eta_\psi = \alpha h^2` with :math:`\alpha` corresponding to the ``diffusion factor`` and :math:`h` to the cell size, and :math:`v` is a test function.
    
    * When the parameter ``smoothing type = geometric``, the initial condition is smoothed using a geometric redistanciation method. In that case, the parameters for the geometric redistanciation method are declared in the :ref:`Geometric Interface Reinitialization <geometric-interface-reinitialization>` subsection such as described in the :doc:`Conservative Level-Set (Multiphase Flow)<./conservative_level_set>` documentation.

* The ``subsection cahn hilliard`` defines the areas where both fluids lay at the initial state (see section :doc:`multiphysics`). It works similarly to the ``subsection CLS`` for the first component, which corresponds to the phase order parameter. The user also has the choice to specify initial conditions for the chemical potential, although it is often more suitable to leave it at :math:`0`.
* The ``subsection temperature`` allows the user to define an initial temperature for the fluid domain (if ``set heat transfer = true`` in :doc:`multiphysics`).
* The ``subsection QMOM`` defines the initial scalars and particle size distribution of the quadrature method of moments (if ``set qmom = true`` in :doc:`multiphysics`). The format of this subsection is described in :doc:`qmom`. With the default ``none`` distribution type, there are initially no particles.

* The ``subsection continuum solid dynamics`` defines the initial solid velocity and solid volume fraction of the Euler-Euler model (if ``set continuum solid dynamics = true`` in :doc:`multiphysics`). The function has ``dim + 1`` components: the components of the solid velocity followed by the solid volume fraction. In this example, the solid is initially at rest and fills the bottom half of the domain with a solid volume fraction of :math:`0.55`.

* The ``subsection ramp`` holds the parameters to operate a ramp on either or both the kinematic viscosity and the ``n`` parameter in rheological models (see :doc:`physical_properties` for more information on this parameter). When ramping on the kinematic viscosity value,

  * The ``initial kinematic viscosity`` is the kinematic viscosity with which the initial condition starts off. An initial kinematic viscosity of :math:`1.0` is suggested.
  * The ``iterations`` parameter sets the number of kinematic viscosity iterations before reaching the simulation kinematic viscosity.
  * The ``alpha`` parameter sets the stepping length between kinematic viscosity iterations, as seen in the following equation, where :math:`\eta` is the kinematic viscosity and :math:`i` stands for the iteration number.

.. math::
  \eta_{i+1} = \eta_i + \alpha (\eta_{\text{end}} - \eta_i)

.. note::
  The ramped up kinematic viscosity in the Carreau model in :math:`\eta_0`, and :math:`\eta_{\infty}` stays unchanged. See :doc:`physical_properties` for more details.


Likewise, in the ``subection n``, the parameters for ramping on the ``n`` value are the following.
  * The ``initial n`` is the :math:`n` value with which the initial condition starts off. An initial :math:`n` of :math:`1.0` is suggested.
  * The ``iterations`` parameter sets the number of :math:`n` iterations before reaching the simulation :math:`n`.
  * The ``alpha`` parameter sets the stepping length between :math:`n` iterations, as seen in the following equation, :math:`i` stands for the iteration number.

.. math::
  n_{i+1} = n_i + \alpha (n_{\text{end}} - n_i)


* The subsection ``average velocity profile`` uses the time averaged fluid velocity calculated in a previous simulation as an initial condition. This is useful when the flow dynamics and the subphysics reach a pseudo-steady state at different time scales. Physics can then be run independently, one to solve for the fluid dynamics and one for the subphysics. To use this feature, the user should launch a simulation with the fluid mechanics solver while using the time averaging and checkpointing feature. Once the time average of the velocity field is sufficiently established, the simulation should be stopped and a new simulation can be restarted without the fluid mechanics solver. The subphysics can then be solved using a larger time step.

.. important::
   * If only an auxiliary physic must be solved without the fluid dynamics, ``set fluid dynamics = false`` needs to be specified in the ``multiphysics`` section. The average velocity field will then be used for the whole duration of the simulation.
   * This feature uses the checkpoint mechanism to load the time averaged velocity field. Make sure to activate checkpointing in the restart section of the first simulation. 
   * The same mesh needs to be used for the fluid dynamics and the auxiliary physics simulations. The mesh should not be modified between the two simulations.
