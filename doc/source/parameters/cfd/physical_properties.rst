===================
Physical Properties
===================

.. note::
    Lethe supports single phase, two phase (using Conservative Level-Set or Cahn-Hilliard) and conjugate simulations. This is managed using the fluid and solid subsections. In unresolved CFD-DEM simulations, the electromagnetic properties of the particles can also be defined with the unresolved dispersed phase subsection (see `Unresolved Dispersed Phase`_).

.. code-block:: text

  subsection physical properties
    set number of fluids      = 1
    set reference temperature = 0
    subsection fluid 0
      # Rheology
      set rheological model   = newtonian
      set kinematic viscosity = 1

      # Density
      set density model = constant
      set density       = 1

      # Specific heat
      set specific heat model = constant
      set specific heat       = 1

      # Thermal conductivity
      set thermal conductivity model = constant
      set thermal conductivity       = 1

      # Thermal expansion
      set thermal expansion model = constant
      set thermal expansion       = 0

      # Tracer diffusivity
      set tracer diffusivity model = constant
      set tracer diffusivity       = 0

      # Tracer reaction
      set tracer reaction constant model = none
      set tracer reaction constant       = 0
      set tracer reaction order          = 1
      set tracer reaction threshold      = 1e-8

      # Electromagnetic material properties
      set electric conductivity model = <constant|polynomial>
      set electric conductivity       = 0.
      set electric conductivity polynomial coefficients = 0.

      set electric permittivity model     = <constant|polynomial>
      set electric permittivity real part = 1.
      set electric permittivity imag part = 0.
      set electric permittivity real part polynomial coefficients = 1.
      set electric permittivity imag part polynomial coefficients = 0.

      set magnetic permeability model     = <constant|polynomial>
      set magnetic permeability real part = 1.
      set magnetic permeability imag part = 0.
      set magnetic permeability real part polynomial coefficients = 1.
      set magnetic permeability imag part polynomial coefficients = 0.

    end

    set number of solids = 0

    set number of unresolved dispersed phases = 0

    set number of material interactions = 1 #by default it is set to 0
    subsection material interaction 0
      set type = fluid_fluid
      subsection fluid-fluid interaction
        set first fluid id  = 0
        set second fluid id = 1

        # Surface tension
        set surface tension model                       = constant
        set surface tension coefficient                 = 0
        set reference state temperature                 = 0
        set temperature-driven surface tension gradient = 0
        set liquidus temperature                        = 0
        set solidus temperature                         = 0

        # Mobility Cahn-Hilliard
        set cahn hilliard mobility model    = constant
        set cahn hilliard mobility constant = 1e-7
      end

      # if fluid-solid interaction
      subsection fluid-solid interaction
        set fluid id = 0
        set solid id = 0

        # Surface tension
        set surface tension model                       = constant
        set surface tension coefficient                 = 0
        set reference state temperature                 = 0
        set temperature-driven surface tension gradient = 0
        set liquidus temperature                        = 0
        set solidus temperature                         = 0
      end

      # if fluid-dispersed phase interaction
      subsection fluid-dispersed phase interaction
        set fluid id           = 0
        set dispersed phase id = 0

        # Effective medium models
        set electric permittivity effective medium model = none
        set magnetic permeability effective medium model = none
      end
    end
  end

* The ``number of fluids`` parameter controls the number of fluids in the simulation. This parameter is set to ``1`` except in `Two Phase Simulations`_ .

* The ``reference temperature`` parameter specifies the reference temperature used in the calculation of some physical properties or the thermal expansion force.

  * The ``rheological model`` parameter sets the choice of rheological model. The choices are between ``newtonian``, ``powerlaw``, ``carreau`` and ``phase_change``. For more details on the rheological models, see  `Rheological Models`_ .

  * The ``kinematic viscosity`` parameter is the kinematic viscosity of the newtonian fluid in units of :math:`\text{Length}^{2} \cdot \text{Time}^{-1}`. In SI, this is :math:`\text{m}^{2} \cdot \text{s}^{-1}`. This viscosity is only used when ``rheological model = newtonian``.

  * The ``density model`` specifies the model used to calculate the density. At the moment, a ``constant`` density and an ``isothermal_ideal_gas`` model are supported. For more details on the density models, see `Density Models`_.

  * The ``density`` parameter is the constant density of the fluid in units of :math:`\text{Mass} \cdot \text{Length}^{-3}`

  * The ``specific heat model`` specifies the model used to calculate the specific heat. At the moment, only a constant specific heat is supported.

  * The ``specific heat`` parameter is the constant specific heat of the fluid in units of :math:`\text{Energy} \cdot \text{Temperature}^{-1} \cdot \text{Mass}^{-1}` .

  * The ``thermal conductivity model`` specifies the model used to calculate the thermal conductivity. At the moment, ``constant`` and ``linear`` thermal conductivity are available. For more details on the thermal conductivity models, see `Thermal Conductivity Models`_.

  * The ``thermal conductivity`` parameter is the thermal conductivity coefficient of the fluid with units of :math:`\text{Power} \cdot \text{Temperature}^{-1} \cdot \text{Length}^{-1}`.

  * The ``thermal expansion model`` specifies the model used to calculate the thermal expansion coefficient. At the moment, ``constant`` and ``phase_change`` thermal expansion are supported. For more details on the thermal expansion models, see `Thermal Expansion Models`_.

  * The ``thermal expansion`` parameter is the thermal expansion coefficient of the fluid with dimension of :math:`\text{Temperature}^{-1}`. It is used to define the buoyancy-driven flow (natural convection) using the Boussinesq approximation, which leads to the definition of the following source term that is added to the Navier-Stokes equation:

    .. math::

      {\bf{F_{B}}} = -\beta {\bf{g}} (T-T_\text{ref})

    where :math:`F_B` denotes the buoyant force source term, :math:`\beta` is the thermal expansion coefficient, :math:`T` is temperature, and :math:`T_\text{ref}` is the reference temperature. This is only used when a constant thermal expansion model is used.

* The ``tracer diffusivity model`` specifies the model used to calculate the tracer diffusivity. At the moment, a constant tracer diffusivity, a level set based :math:`\tanh` model and a Gaussian level set based models are supported. The ``immersed_boundary_tanh`` and ``immersed_boundary_gaussian`` models are intended to be used with immersed solids with the ``lethe-fluid-sharp`` executable as a way to set diffusivity inside solids as well (described more in `Immersed Solid Models`_).

* The ``tracer diffusivity`` parameter is the diffusivity coefficient of the tracer in units of :math:`\text{Length}^{2} \cdot \text{Time}^{-1}` . In SI, this is :math:`\text{m}^{2} \cdot \text{s}^{-1}`.

* The ``tracer reaction constant model`` specifies the model used to calculate the tracer reaction constant :math:`\alpha`. At the moment, a constant tracer reaction constant, a level set based :math:`\tanh` model and a Gaussian level set based models are supported, as well as no reaction. The alternatives are therefore <``none``, ``constant``, ``immersed_boundary_tanh``, ``immersed_boundary_gaussian``>. The ``immersed_boundary_tanh`` and ``immersed_boundary_gaussian`` models are intended to be used with immersed solids with the ``lethe-fluid-sharp`` executable as a way to set reaction constant inside solids as well (described more in `Immersed Solid Models`_). At the moment, only power law reaction consumption rates (:math:`-R`) are implemented:

  .. math::

    S = - R = - (\alpha C^{(n-1)}) C

* The ``tracer reaction constant`` parameter (:math:`\alpha`) is the reaction constant coefficient of the tracer in units of :math:`\text{Concentration}^{1-\text{order}}\text{Time}^{-\text{order}}` . In SI, this is :math:`(\text{m}^{\text{dim}}\text{g}^{-1})^{1-\text{order}} \text{s}^{-\text{order}}`.

* The ``tracer reaction order`` parameter (:math:`n`) is the reaction order of the tracer.

* The ``tracer reaction threshold`` parameter (:math:`\varepsilon`) is the minimal value of the tracer concentration used to calculate the reaction rate. For a reaction order below 1, a value of ``tracer reaction threshold > 0`` prevents numerical issues that would otherwise arise if :math:`C = 0` when computing the reaction rate. The effective concentration is defined as:

  .. math::

    C_\text{effective} = \sqrt{C^2 + \varepsilon^2}

  .. note::
    The threshold parameter indicates the concentration value below which modifications to the reaction rate become dominant. Depending on the scale, it can be modified as a way to keep numerical stability while keeping a realistic reaction rate as long as :math:`C_\text{interest} \gg \varepsilon`. A scenario where the threshold might need to be lowered is for extremely fast heterogeneous reactions, where the concentration at the surface is close to 0.

* The ``electric conductivity model`` specifies the model used to calculate the electric conductivity. The choice of model are ``<constant|polynomial>``. 

* The ``electric conductivity`` parameter is used by the constant model to specify the electric conductivity of the material in its dimensionless form, i.e., the quantity to input is:

  .. math::

    \sigma_r = \frac{\sigma}{\omega \varepsilon_0}

  with :math:`\sigma` the dimensional electric conductivity, :math:`\omega` the angular frequency of the electromagnetic wave, and :math:`\varepsilon_0` the vacuum permittivity.

* The ``electric conductivity polynomial coefficients`` parameter is used by the polynomial model to specify the coefficients of the polynomial used to calculate the electric conductivity. The coefficients needs to be given in decreasing order of the polynomial degree. For example, if the polynomial is :math:`\sigma_r(T)= a_2 T^2 + a_0`, the coefficients are given as ``set electric conductivity polynomial coefficients = a_2, 0, a_0``. 

* The ``electric permittivity model`` specifies the model used to calculate the electric permittivity. The choice of model are ``<constant|polynomial>``. The polynomial model is used to calculate the electric permittivity as a polynomial function of the temperature (i.e., :math:`\varepsilon_r(T)`).

* The ``electric permittivity real part`` parameter is the real part of the electric permittivity of the material in its dimensionless form, i.e., the quantity to input is the relative permittivity: 

  .. math::

    \Re{(\varepsilon_{r})} = \Re{\left(\frac{\varepsilon}{\varepsilon_0}\right)}

  with :math:`\varepsilon` the dimensional effective electric permittivity, and :math:`\varepsilon_0` the vacuum permittivity.

* The ``electric permittivity imag part`` parameter is the imaginary part of the electric permittivity of the material in its dimensionless form, i.e., the quantity to input is the relative permittivity: 

  .. math::

    \Im{(\varepsilon_{r})} = \Im{\left(\frac{\varepsilon}{\varepsilon_0}\right)}

  with :math:`\varepsilon` the dimensional effective electric permittivity, and :math:`\varepsilon_0` the vacuum permittivity.

* The ``electric permittivity real part polynomial coefficients`` parameter is used by the polynomial model to specify the coefficients of the polynomial used to calculate the real part of the electric permittivity. It follows the same rules as the ``electric conductivity polynomial coefficients`` parameter.

* The ``electric permittivity imag part polynomial coefficients`` parameter is used by the polynomial model to specify the coefficients of the polynomial used to calculate the imaginary part of the electric permittivity. It follows the same rules as the ``electric conductivity polynomial coefficients`` parameter.

* The ``magnetic permeability model`` specifies the model used to calculate the magnetic permeability. The choice of model are ``<constant|polynomial>``. The polynomial model is used to calculate the magnetic permeability as a polynomial function of the temperature (i.e., :math:`\mu_r(T)`).

* The ``magnetic permeability real part`` parameter is the real part of the magnetic permeability of the material in its dimensionless form, i.e., the quantity to input is the relative permeability: 

  .. math::

    \Re{(\mu_{r})} = \Re{\left(\frac{\mu}{\mu_0}\right)}

  with :math:`\mu` the dimensional effective magnetic permeability, and :math:`\mu_0` the vacuum permeability.

* The ``magnetic permeability imag part`` parameter is the imaginary part of the magnetic permeability of the material in its dimensionless form, i.e., the quantity to input is the relative permeability: 

  .. math::

    \Im{(\mu_{r})} = \Im{\left(\frac{\mu}{\mu_0}\right)}

  with :math:`\mu` the dimensional effective magnetic permeability, and :math:`\mu_0` the vacuum permeability.

* The ``magnetic permeability real part polynomial coefficients`` parameter is used by the polynomial model to specify the coefficients of the polynomial used to calculate the real part of the magnetic permeability. It follows the same rules as the ``electric conductivity polynomial coefficients`` parameter.

* The ``magnetic permeability imag part polynomial coefficients`` parameter is used by the polynomial model to specify the coefficients of the polynomial used to calculate the imaginary part of the magnetic permeability. It follows the same rules as the ``electric conductivity polynomial coefficients`` parameter.

.. warning::
  When using the polynomial model for the electric permittivity or magnetic permeability, the ``heat transfer`` physics must be enabled in the :doc:`./multiphysics` section of the input file. This is because the polynomial model is a function of the temperature, which is only available when the heat transfer physics is enabled. Additionally, since the time-harmonic Maxwell solver is solved before the heat transfer solver, the temperature field  should be initialized to a realistic guess value in the :doc:`./initial_conditions` section of the input file. 

* The ``number of solids`` parameter controls the number of solid regions. Solid regions are currently only implemented for `Conjugate Heat Transfer`_.

* The ``number of unresolved dispersed phases`` parameter controls the number of unresolved dispersed phases, i.e., phases that are not resolved by the mesh, but that would affect a given property. This includes, for example, a suspension of particles in a fluid that is not resolved by the mesh. At the moment, at most one unresolved dispersed phase is supported, and its properties are defined in the ``unresolved dispersed phase 0`` subsection (see `Unresolved Dispersed Phase`_).

* The ``number of material interactions`` parameter controls the number of physical properties that are due to the interaction between two materials. At the moment only two categories of material interactions are supported: the surface tension between two fluids is implemented in `Two Phase Simulations`_ and the blending of material properties of a fluid containing an unresolved dispersed phase is implemented in `Effective Medium Models`_.

  * The material interaction ``type`` can either be ``fluid_fluid`` (default), ``fluid_solid`` or ``fluid_dispersed_phase``.

  * In the ``fluid-fluid`` subsection we define the pair of fluids and their physical properties.

    * The ``first fluid id`` is the id of the first fluid.

    * The ``second fluid id`` is the id of the second fluid.

      .. attention::
          The ``second fluid id`` should be greater than the ``first fluid id``.

    * The ``surface tension model`` specifies the model used to calculate the surface tension coefficient of the fluid-fluid pair. At the moment, ``constant``, ``linear``, and ``phase_change`` models are supported. For more details on the surface tension models, see `Surface Tension Models`_.

    * The ``surface tension coefficient`` parameter is a constant surface tension coefficient of the two interacting fluids in units of :math:`\text{Mass} \cdot \text{Time}^{-2}`. In SI, this is :math:`\text{N} \cdot \text{m}^{-1}`. The surface tension coefficient is used as defined in the Weber number (:math:`We`):

      .. math::
          We = Re \cdot \frac{\mu_\text{ref} \; u_\text{ref}}{\sigma}

      where :math:`Re` is the Reynolds number, :math:`\mu_\text{ref}` and :math:`u_\text{ref}` are some reference viscosity and velocity characterizing the flow problem, and :math:`\sigma` is the surface tension coefficient.

    * The ``reference state temperature`` parameter is the temperature of the reference state at which the ``surface tension coefficient`` is evaluated. This parameter is used in the calculation of the surface tension using the ``linear`` surface tension model (see `Surface Tension Models`_).

    * The ``temperature-driven surface tension gradient`` parameter is the surface tension gradient with respect to the temperature of the two interacting fluids in units of :math:`\text{Mass} \cdot \text{Time}^{-2} \cdot \text{Temperature}^{-1}`. In SI, this is :math:`\text{N} \cdot \text{m}^{-1} \cdot \text{K}^{-1}`. This parameter is used in the calculation of the surface tension using the ``linear`` surface tension model (see `Surface Tension Models`_).

    * The ``solidus temperature`` and ``liquidus temperature`` parameters are used in the calculation of the surface tension using the ``phase_change`` surface tension model (see `Surface Tension Models`_).

    * The ``cahn hilliard mobility model`` specifies the model used to calculate the mobility used in the Cahn-Hilliard equations for the pair of fluid. Two models are available: a ``constant`` mobility and a ``quartic`` mobility. The reader is referred to the :doc:`Cahn-Hilliard theory guide <cahn_hilliard>` for more details.

    * The ``cahn hilliard mobility coefficient`` parameter is the constant mobility coefficient of the two interacting fluids used in the Cahn-Hilliard equations. Its units are :math:`\text{Length}^{2} \cdot \text{Time}^{-1}`.

  * In the ``fluid-solid`` subsection we define the fluid-solid pair and their physical properties.

    * The ``fluid id`` is the id of the fluid.

    * The ``solid id`` is the id of the solid.

    * The ``surface tension model``  and ``surface tension coefficient`` are the same as described in the ``fluid-fluid`` subsection above.

  * In the ``fluid-dispersed phase`` subsection we define the mixture of a fluid and of an unresolved dispersed phase, and the models used to compute its effective properties (mixing of the properties of the fluid and of the dispersed phase).

    * The ``fluid id`` is the id of the fluid hosting the unresolved dispersed phase.

    * The ``dispersed phase id`` is the id of the unresolved dispersed phase.

    * The ``electric permittivity effective medium model`` and ``magnetic permeability effective medium model`` specify the models used to compute the effective electric permittivity and the effective magnetic permeability of the mixture. They are the only effective properties that can be computed for a mixture of a fluid with an unresolved dispersed phase at the moment. The choices of models are ``none`` (default) and ``bruggeman``. For more details on these models, see `Effective Medium Models`_.

.. note::
  The default values for all physical properties models in Lethe is ``constant``. Consequently, it is not necessary (and not recommended) to specify the physical property model unless this model is not constant. This generates parameter files that are easier to read.


Material Physical Property Models
**********************************

.. _two phase simulations:

Two Phase Simulations
~~~~~~~~~~~~~~~~~~~~~~
.. note::
  Two phase simulations require that either ``set cls = true`` or ``set cahn hilliard = true`` in the :doc:`multiphysics` subsection. By convention, air is usually the ``fluid 0`` and the other fluid of interest is the ``fluid 1``.

For two phases, the properties are defined for each fluid. Default values are:

.. code-block:: text

  subsection physical properties
  set number of fluids = 2
      subsection fluid 0
         set density              = 1
         set kinematic viscosity  = 1
         set specific heat        = 1
         set thermal conductivity = 1
         set tracer diffusivity   = 0
      end
      subsection fluid 1
         set density              = 1
         set kinematic viscosity  = 1
         set specific heat        = 1
         set thermal conductivity = 1
         set tracer diffusivity   = 0
      end
  end

* ``number of fluids = 2`` is required for a free surface simulation, otherwise an error will be thrown in the terminal.
* ``subsection fluid 0`` indicates the properties of fluid where the phase indicator = 0 (Conservative Level-Set method), as defined when initializing the free surface (see the :doc:`initial_conditions` subsection), and correspondingly ``fluid 1`` is located where the phase indicator = 1.

.. warning::
  Lethe now supports the use of physical properties models that are different for both phases. For example, the liquid could have a carreau rheological model and the air could have a newtonian rheological model. However, this feature has not been fully tested and could lead to unpredictable results. Use with caution.

.. Note::
  Microwave heating simulations are not supported with the current two-phase flow models (CLS or Cahn-Hilliard).


.. _conjugate heat transfer:

Conjugate Heat Transfer
~~~~~~~~~~~~~~~~~~~~~~~~

Conjugate heat transfer enables the addition of solid regions in which the fluid dynamics is not solved for. To enable the presence of a solid region, ``number of solids`` must be set to 1. By default, the region with the ``material_id=0`` will be the fluid region whereas the region with ``material_id=1`` will be the solid region. The physical properties of the solid region are set in an identical fashion as those of the fluid.

.. warning::
  This is an experimental feature. It has not been tested on a large range of application cases.

.. code-block:: text

  subsection physical properties
    set number of fluids = 1
    subsection fluid 0
      ...
    end
    set number of solids = 1
    subsection solid 0
      # Density
      set density model              = constant
      set density                    = 1

      # Specific heat
      set specific heat model        = constant
      set specific heat              = 1

      # Thermal conductivity
      set thermal conductivity model = constant
      set thermal conductivity       = 1
    end
  end

.. _unresolved dispersed phase:

Unresolved Dispersed Phase
~~~~~~~~~~~~~~~~~~~~~~~~~~~

In unresolved CFD-DEM simulations (``lethe-fluid-vans`` and ``lethe-fluid-particles``), the particles are smaller than the mesh cells and are not resolved by the mesh. The electromagnetic fields are then solved in the fluid-particle mixture, whose electromagnetic properties depend on the properties of the fluid, on those of the particles and on the local void fraction. The particles form an unresolved dispersed phase, whose properties are defined in the ``unresolved dispersed phase 0`` subsection, in an identical fashion as those of the fluids. The mixture is defined by a ``fluid_dispersed_phase`` material interaction between the fluid and the dispersed phase, in which the effective medium models are selected (see `Effective Medium Models`_).

.. code-block:: text

  subsection physical properties
    set number of fluids = 1
    subsection fluid 0
      set electric permittivity real part = 1
      set electric permittivity imag part = 0
    end

    set number of unresolved dispersed phases = 1
    subsection unresolved dispersed phase 0
      set electric permittivity real part = 6
      set electric permittivity imag part = 0.4
      set electric conductivity           = 0
    end

    set number of material interactions = 1
    subsection material interaction 0
      set type = fluid_dispersed_phase
      subsection fluid-dispersed phase interaction
        set fluid id           = 0
        set dispersed phase id = 0

        set electric permittivity effective medium model = bruggeman
        set magnetic permeability effective medium model = none
      end
    end
  end

In the fluid region (``material_id=0``), the time-harmonic Maxwell solver then uses the effective properties of the mixture instead of the properties of the fluid. The meshed solid regions (``material_id>0``) keep their own properties.

.. warning::
  * The ``bruggeman`` model depends on the void fraction, which is only available with the volume-averaged Navier-Stokes (VANS) solvers.
  * Temperature-dependent electromagnetic properties (``polynomial`` models) of the fluid and of the unresolved dispersed phase of a ``fluid_dispersed_phase`` interaction are only supported in ``lethe-fluid-particles`` and ``lethe-fluid-particles-matrix-free`` with thermal particles (``solver type = dem_mp``). They are then evaluated at the projected temperature of the particles (see :ref:`particle-microwave-heating`).

.. _immersed solid models:

Immersed Solid Models
~~~~~~~~~~~~~~~~~~~~~~

Immersed solid models can be used to affect specific behavior to immersed solids when ``lethe-fluid-sharp`` is used. At the moment, such a model is only available for the ``tracer`` multiphysics, but additional physics will be included in the future.

The immersed solid properties models are based on the signed distance function of the immersed solids, and therefore depend on the depth inside the solid. The intent behind these models is to define physical properties in the fluid and solid phases as well as in the transition regions.

The ``tracer diffusivity model`` and ``tracer reaction constant model`` parameters set which models are used. The default models are ``constant``, which use constant ``tracer diffusivity`` and ``tracer reaction constant``.

The equation of the ``immersed_boundary_tanh`` model is defined as follows. :math:`D` is the tracer property (outside and inside), :math:`\lambda` is the signed distance and :math:`\sigma` the thickness of the transition zone between both property values:

.. math::

  D(\lambda) = D_\text{inside} + \left(D_\text{outside} - D_\text{inside}\right) \left( 0.5 + 0.5 \tanh \left(\frac{\lambda}{\sigma}\right)\right)

The equation of the ``immersed_boundary_gaussian`` model is defined as follows. :math:`D` is the tracer property (interface and bulk), :math:`\lambda` is the signed distance and :math:`\sigma` the thickness (standard deviation) of the Gaussian function:

.. math::

  D(\lambda) = D_\text{bulk} + \left(D_\text{interface} - D_\text{bulk}\right) \exp \left( - \frac{\lambda^2}{\sigma^2}\right)

.. code-block:: text

    subsection physical properties
      set number of fluids = 1
      subsection fluid 0
        set kinematic viscosity       = 0.01
        set tracer diffusivity model  = immersed_boundary_tanh # or immersed_boundary_gaussian
        set tracer reaction order     = 1
        set tracer reaction threshold = 1e-8
        subsection immersed solid tanh
          set tracer diffusivity inside        = 1
          set tracer diffusivity outside       = 1
          set tracer reaction constant inside  = 0
          set tracer reaction constant outside = 0
          set thickness                        = 1
        end
        subsection immersed solid gaussian
          set tracer diffusivity interface       = 0
          set tracer diffusivity bulk            = 1
          set tracer reaction constant interface = 0
          set tracer reaction constant bulk      = 0
          set thickness                          = 1
        end
      end
    end

* The ``tracer diffusivity inside`` and ``tracer diffusivity outside`` parameters are the desired diffusivities inside and outside of the solid.

* The ``tracer reaction constant inside`` and ``tracer reaction constant outside`` parameters are the desired reaction constants inside and outside of the solid.

* The ``tracer diffusivity interface`` and ``tracer diffusivity bulk`` parameters are the desired diffusivities at the fluid-solid interface of the immersed solid and in the bulk of each phase, respectively. It can be used to allow diffusion in each phase while blocking interphase exchange, for example.

* The ``tracer reaction constant interface`` and ``tracer reaction constant bulk`` parameters are the desired reaction constants at the fluid-solid interface of the immersed solid and in the bulk of each phase, respectively. It can be used to enable localized reaction, for example when active catalytic sites are only at the surface of a solid.

* The ``thickness`` parameters in ``immersed solid tanh`` and ``immersed solid gaussian`` subsections represent the thickness of the applied models. They can be different.

.. _rheological_models:

Rheological Models
~~~~~~~~~~~~~~~~~~~

Two families of rheological models are supported in Lethe. The first one are generalized non Newtonian rheologies (for shear thinning and shear thickening flows). In these models, the viscosity depends on the shear rate. The second family of rheological models possess a viscosity that is independent of the shear rate, but that may depend on other fields such as the temperature.

The ``rheological model`` parameter sets which rheological model you are using. The default ``rheological model`` is ``newtonian``, which uses a constant ``kinematic viscosity``.

.. code-block:: text

    subsection physical properties
      set number of fluids = 1
      subsection fluid 0
        set rheological model   = newtonian
        set kinematic viscosity = 1.0
      end
    end

The rheological model available options are:
    * ``newtonian``
    * ``powerlaw`` 
    * ``carreau``
    * ``phase_change``

Power-Law Model
^^^^^^^^^^^^^^^

The power-law model is the simplest rheological model, using only 2 parameters 

.. math::

  \eta(\dot{\gamma}) = K \dot{\gamma}^{n-1}


where :math:`\eta` is the **kinematic viscosity** and :math:`\dot{\gamma}` is the local shear rate magnitude.

.. image:: images/physical_properties_powerlaw.png
    :width: 600
    :align: center

When using the power-law model, the default values are:

.. code-block:: text

  subsection physical properties
    set number of fluids = 1
    subsection fluid 0
      set rheological model   = powerlaw
      subsection non newtonian
        subsection power-law
          set K               = 1.0
          set n               = 0.5
          set shear rate min  = 1e-3
        end
      end
    end
  end

* The ``K`` parameter is a fluid consistency index. It represents the fluid viscosity for a local shear rate of :math:`1.0`.

* The ``n`` parameter is the flow behavior index. It sets the slope in the log-log :math:`\eta = f(\dot{\gamma})` graph.

* The ``shear rate min`` parameter yields the magnitude of the shear rate tensor for which the viscosity is calculated. Since the model uses a power operation, a null shear rate magnitude leads to an invalid viscosity. To ensure numerical stability, the shear rate cannot go below this threshold when the viscosity  calculated.

Carreau Model
^^^^^^^^^^^^^^^

The Carreau model is in reality the five parameter Carreau model:

.. math::

  \eta(\dot{\gamma}) =\eta_{\infty} + (\eta_0 - \eta_{\infty}) \left[ 1 + (\dot{\gamma}\lambda)^a\right]^{\frac{n-1}{a}}
 
where :math:`\eta` is the **kinematic viscosity** and :math:`\dot{\gamma}` is the shear rate.

.. image:: images/physical_properties_carreau.png
    :width: 600
    :align: center

The parameters for the Carreau model are defined by the ``carreau`` subsection. The default values are:

.. code-block:: text

  subsection physical properties
    set number of fluids = 1
    subsection fluid 0
      set rheological model   = carreau
      subsection non newtonian
        subsection carreau
          set viscosity_0     = 1.0
          set viscosity_inf   = 1.0
          set a               = 2.0
          set lambda          = 1.0
          set n               = 0.5
        end
      end
    end
  end

* The ``viscosity_0`` parameter represents the viscosity when the shear rate on the fluid tends to 0.

* The ``viscosity_inf`` parameter represents the viscosity when the shear rate on the fluid becomes large.

* The ``a`` is the Carreau parameter, generally set to 2.

* The ``lambda`` is the relaxation time associated to the fluid.

* The ``n`` is a power parameter. It sets the slope in the log-log :math:`\eta = f(\dot{\gamma})` graph just like in the power-law model.

.. note::
    The Carreau model is only suitable for Newtonian and shear-thinning flows.

.. _rheological phase change model:

Phase-Change Model
^^^^^^^^^^^^^^^^^^^ 

The phase change model is a simple rheological model in which the viscosity depends on the temperature. This model is used to model melting and freezing of components. The kinematic viscosity :math:`\nu` is given by :

.. math::

  \nu =   c^{*}_\text{p}  = \begin{cases} \nu_\text{s} & \text{if} \; T<T_\text{s} \\
              \frac{T-T_\text{s}}{T_\text{l}-T_\text{s}} \nu_\text{l} + \left(1-\frac{T-T_\text{s}}{T_\text{l}-T_\text{s}}\right) \nu_\text{s} & \text{if} \; T_\text{l}>T>T_\text{s}\\
              \nu_\text{l} & \text{if} \; T>T_\text{l}
              \end{cases}

where :math:`T_\text{l}` and :math:`T_\text{s}` are the liquidus and solidus temperature. The underlying hypothesis of this model is that the melting and the solidification occur over a phase change interval. Melting will occur between :math:`T_\text{s}` and :math:`T_\text{l}` and solidification will occur between :math:`T_\text{l}` and :math:`T_\text{s}`.

This model is parameterized using the ``phase change`` subsection

.. code-block:: text

  subsection phase change
    # Temperature of the liquidus
    set liquidus temperature = 1
  
    # Temperature of the solidus
    set solidus temperature  = 0

    # Viscosity of the liquid phase
    set viscosity liquid     = 1
  
    # Viscosity of the solid phase
    set viscosity solid      = 1
  end


* The ``liquidus temperature`` is :math:`T_\text{l}`

* The ``solidus temperature`` is :math:`T_\text{s}`

* The ``viscosity liquid`` is :math:`\nu_\text{l}`

* The ``viscosity solid`` is :math:`\nu_\text{s}`

.. note::
  The phase change subsection is used to parametrize *both* ``rheological model = phase_change`` *and* ``specific heat model = phase_change``. This prevents parameter duplication.

.. _density_models:

Density Models
~~~~~~~~~~~~~~~

Lethe supports both ``constant`` and ``isothermal_ideal_gas`` density models. Constant density assumes a constant density value. Isothermal ideal gas density assumes that the fluid's density varies according the following state equation:

.. math::
  \rho = \rho_\text{ref} + \psi p = \rho_\text{ref} + \frac{1}{R T} \ p

where :math:`\rho_\text{ref}` is the density of the fluid at the reference state, :math:`\psi = \frac{1}{R T}` is the compressibility factor derived from the ideal gas law with :math:`R= \frac{R_u}{M}` the specific gas constant (universal gas constant (:math:`R_u`) divided by the molar mass of the gas (:math:`M`)) and :math:`T` the temperature of the gas, finally, :math:`p` is the differential pressure between the reference state and the current state. This model is used for weakly compressible flows when temperature fluctuations' influence on density can be neglected.

This model is parametrized using the ``isothermal_ideal_gas`` subsection:

.. code-block:: text

  subsection physical properties
    set number of fluids = 1
    subsection fluid 0
      set density model = isothermal_ideal_gas
      subsection isothermal_ideal_gas
        set density_ref = 1.2
        set R           = 287.05
        set T           = 293.15
      end
    end
  end

where:

* ``density_ref`` corresponds to :math:`\rho_\text{ref}`

* ``R`` corresponds to :math:`R`

* ``T`` corresponds to :math:`T`

By default, parameters are set to the values of dry air evaluated under normal temperature and pressure conditions :math:`(20 \ \text{°C}`, :math:`1 \ \text{atm})`.

.. caution::
  When defining the initial pressure condition in the ``initial conditions`` subsection (see :doc:`initial_conditions`), make sure to set it to :math:`0`, as it represents the reference state for the calculated pressure. In solving the Navier-Stokes equations, the pressure is defined to within a constant. Therefore, it is more appropriate to interpret it as a differential pressure.

.. _thermal_conductivity_models:

Thermal Conductivity Models
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``constant``, ``linear`` and ``phase_change`` thermal conductivity models are supported in Lethe. Constant thermal conductivity assumes a constant value of the thermal conductivity. Linear thermal conductivity assumes that the thermal conductivity :math:`k` varies linearly with the temperature, taking the following form:

.. math::
  k = k_{A,0}+ k_{A,1} T 

where :math:`k_{A,0}` and :math:`k_{A,1}` are constants and :math:`T` is the temperature. This enables a linear variation of the thermal conductivity as a function of the temperature.

.. _thermal conductivity phase change model:

In the ``phase_change`` thermal conductivity model, two different values (``thermal conductivity liquid``, and ``thermal conductivity solid``) are required for calculating the thermal conductivities of the liquid and solid phases, respectively. For the liquid phase (:math:`T>T_\text{liquidus}`), the ``thermal conductivity liquid`` is applied, while for the solid phase (:math:`T<T_\text{solidus}`), the model uses the ``thermal conductivity solid``. In the mushy zone between :math:`T_\text{solidus}` and :math:`T_\text{liquidus}`, the thermal conductivity is equal to:

.. math::

  k = \alpha_\text{l} k_\text{l} + (1 - \alpha_\text{l}) k_\text{s}


where :math:`k_\text{l}`, :math:`k_\text{s}` and  :math:`\alpha_\text{l}` denote thermal conductivities of the liquid and solid phases and the liquid fraction.

This model is parameterized using the following section:

.. code-block:: text

  subsection phase change
    # Temperature of the liquidus
    set liquidus temperature = 1

    # Temperature of the solidus
    set solidus temperature  = 0

    # Thermal conductivity of the liquid phase
    set thermal conductivity liquid = 1

    # Thermal conductivity of the solid phase
    set thermal conductivity solid  = 1
  end

* The ``liquidus temperature`` is :math:`T_\text{l}`

* The ``solidus temperature`` is :math:`T_\text{s}`

* The ``thermal conductivity liquid`` is :math:`k_\text{l}`

* The ``thermal conductivity solid`` is :math:`k_\text{s}`


.. _specific heat phase change model:

Specific Heat Models
~~~~~~~~~~~~~~~~~~~~~

Lethe supports two types of specific heat models. Setting ``specific heat=constant`` sets a constant specific heat. Lethe also supports a ``phase_change`` specific heat model. This model can simulate the melting and solidification of a material. The model follows the work of Blais & Ilinca `[1] <https://doi.org/10.1016/j.compfluid.2018.03.037>`_. This approach defines the specific heat :math:`C_\text{p}` as:

.. math::

  C_\text{p} = \frac{H(T)-H(T_0)}{T-T_0}


where :math:`T` is the temperature, :math:`T_0` is the temperature at the previous time and :math:`H(T)` is the enthalpy, as a function of the temperature, to be:

.. math::
  H(T) = H_0 + \int_{T_0}^{T} c^{*}_\text{p} (T^*) dT


where :math:`H_0` is a reference enthalpy, taken to be 0, and :math:`c^{*}_\text{p}` is:

.. math::
  c^{*}_\text{p}  = \begin{cases} C_\text{p,s} & \text{if} \; T<T_\text{s}\\
              \frac{C_\text{p,s}+C_\text{p,l}}{2}+\frac{h_\text{l}}{T_\text{l}-T_\text{s}} & \text{if} \; T\in[T_\text{s},T_\text{l}]\\
              C_\text{p,l} & \text{if} \; T>T_\text{l}
              \end{cases}

where :math:`C_\text{p,s}` and :math:`C_\text{p,l}` are the solid and liquid specific heat, respectively. :math:`h_\text{l}` is the latent enthalpy (enthalpy related to the phase change), :math:`T_\text{l}` and :math:`T_\text{s}` are the liquidus and solidus temperature. The underlying hypothesis of this model is that the melting and the solidification occurs over a phase change interval. Melting will occur between :math:`T_\text{s}` and :math:`T_\text{l}` and solidification will occur between :math:`T_\text{l}` and :math:`T_\text{s}`.

The time derivative of the energy equation is discretized in enthalpy form. For a BDF scheme of order :math:`k` and coefficients :math:`b_p`, the time term is :math:`\rho \sum_{p=0}^{k} b_p H(T^{n+1-p})`, where :math:`T^{n+1}=T` is the temperature at the current time and :math:`T^{n+1-p}` the temperature :math:`p` time steps earlier. The specific heat :math:`C_\text{p}` defined above, which is the mean of :math:`c^{*}_\text{p}` between :math:`T_0` and :math:`T`, is used in the advective and stabilization terms, for every BDF scheme. It always lies between the smallest and the largest value of :math:`c^{*}_\text{p}`. When :math:`|T-T_0|<\delta T` with :math:`\delta T=10^{-6}`, it is computed between :math:`T_\text{min}` and :math:`T_\text{min}+\delta T`, where :math:`T_\text{min}=\min(T,T_0)`. This model supports the ``bdf1`` and ``bdf2`` time-stepping methods.

This model is parameterized using the following section:

.. code-block:: text

  subsection phase change
    # Enthalpy of the phase change
    set latent enthalpy      = 1
  
    # Temperature of the liquidus
    set liquidus temperature = 1
  
    # Temperature of the solidus
    set solidus temperature  = 0
  
    # Specific heat of the liquid phase
    set specific heat liquid = 1
  
    # Specific heat of the solid phase
    set specific heat solid  = 1
  end

* The ``latent enthalpy`` is the latent enthalpy of the phase change: :math:`h_\text{l}`

* The ``liquidus temperature`` is :math:`T_\text{l}`

* The ``solidus temperature`` is :math:`T_\text{s}`

* The ``specific heat liquid`` is :math:`C_\text{p,l}`

* The ``specific heat solid`` is :math:`C_\text{p,s}`

.. _thermal expansion phase change model:

Thermal Expansion Models
~~~~~~~~~~~~~~~~~~~~~~~~~
Lethe supports two types of thermal expansion heat models. Setting ``thermal expansion model=constant`` sets a constant thermal expansion. Lethe also supports a ``phase_change`` thermal expansion model. This model can simulate the melting and solidification of a material with natural convection. It works by defining a different value of the thermal expansion coefficient depending on the value of the temperature:

.. math::
  \beta = \begin{cases} \beta_\text{s} & \text{if}\;T \leq T_\text{l}\\
              \beta_\text{l} & \text{if}\;T > T_\text{l}
              \end{cases}


This model is parameterized using the following section:

.. code-block:: text

  subsection phase change
    # Temperature of the liquidus
    set liquidus temperature = 1
  
    # Temperature of the solidus
    set solidus temperature  = 0
  
    # Thermal expansion of the liquid phase
    set thermal expansion liquid = 1
  
    # Thermal expansion of the solid phase
    set thermal expansion solid  = 0
  end

* The ``liquidus temperature`` is :math:`T_\text{l}`

* The ``solidus temperature`` is :math:`T_\text{s}`

* The ``thermal expansion liquid`` is :math:`\beta_\text{l}`

* The ``thermal expansion solid`` is :math:`\beta_\text{s}`

Phase Change
~~~~~~~~~~~~~

The current section recapitulates the ``phase change`` subsection.
Snippets of this subsection can be found across the different physical property models' descriptions.

.. code-block:: text

  subsection phase change
    set liquidus temperature = 1
    set solidus temperature  = 0

    # Rheology
    set viscosity liquid = 1
    set viscosity solid  = 1

    # Specific heat
    set latent enthalpy      = 1
    set specific heat liquid = 1
    set specific heat solid  = 1

    # Thermal conductivity
    set thermal conductivity liquid = 1
    set thermal conductivity solid  = 1

    # Thermal expansion
    set thermal expansion liquid = 1
    set thermal expansion solid  = 0

    # Darcy penalization
    set Darcy penalty liquid = 0
    set Darcy penalty solid  = 0
  end

The phase change is modelled with the underlying hypothesis that melting and solidification occur over a phase change interval. Melting occurs between :math:`T_\text{s}` and :math:`T_\text{l}`, respectively the ``solidus temperature`` and the ``liquidus temperature``. Analogously, solidification occurs between :math:`T_\text{l}` and :math:`T_\text{s}`.

* Rheology (see `rheological phase change model`_):

  * ``viscosity liquid``: kinematic viscosity of the liquid phase :math:`(\nu_\text{l})`
  * ``viscosity solid``: kinematic viscosity of the solid phase :math:`(\nu_\text{s})`

* Specific heat (see `specific heat phase change model`_):

  * ``latent enthalpy``: latent enthalpy of the phase change :math:`(h_\text{l})`
  * ``specific heat liquid``: specific heat of the liquid phase :math:`(C_\text{p,l})`
  * ``specific heat solid``: specific heat of the solid phase :math:`(C_\text{p,s})`

* Thermal conductivity (see `thermal conductivity phase change model`_):

  * ``thermal conductivity liquid``: thermal conductivity of the liquid phase :math:`(k_\text{l})`
  * ``thermal conductivity solid``: thermal conductivity of the solid phase :math:`(k_\text{s})`


* Thermal expansion (see `thermal expansion phase change model`_):

  * ``thermal expansion liquid``: thermal expansion of the liquid phase :math:`(\beta_\text{l})`
  * ``thermal expansion solid``: thermal expansion of the solid phase :math:`(\beta_\text{s})`

* Darcy penalization (see `Darcy penalization <https://chaos-polymtl.github.io/lethe/documentation/parameters/cfd/velocity_source.html#darcy-penalization>`_):

  * ``Darcy penalty liquid``: Darcy penalty coefficient for the liquid phase
  * ``Darcy penalty solid``: Darcy penalty coefficient for the solid phase

Interface Physical Property Models
***********************************

.. _surface_tension_models:

Surface Tension Models
~~~~~~~~~~~~~~~~~~~~~~~

Lethe supports three types of surface tension models: ``constant``, ``linear``, and ``phase_change``. A ``constant`` surface tension model assumes a constant value of surface tension, while a ``linear`` surface tension assumes that the surface tension evolves linearly with the temperature:

.. math::
  \sigma(T) = \sigma_0 + \frac{d\sigma}{dT} (T-T_0)

where :math:`\sigma_0` is the ``surface tension coefficient`` evaluated at ``reference state temperature`` :math:`T_0` and :math:`\frac{d\sigma}{dT}` is the ``surface tension gradient`` with respect to the temperature :math:`T`.

For problems treating solid-liquid phase change, the ``phase_change`` model is intended to apply the surface tension force only when the fluid is liquid such that:

.. math::
  \sigma(T) = 
    \begin{cases}
        0 &\quad\text{if}\; T<T_\mathrm{s}\\
        \alpha_\mathrm{l}\left(\sigma_0 + \dfrac{d\sigma}{dT} (T-T_0)\right) &\quad\text{if}\; T_\mathrm{l}\le T \le T_\mathrm{s}\\
        \sigma_0 + \dfrac{d\sigma}{dT} (T-T_0) &\quad\text{if}\; T_\mathrm{l} <T
    \end{cases}
    
where :math:`T_\mathrm{s}` and :math:`T_\mathrm{l}` correspond to the ``solidus temperature`` and ``liquidus temperature`` defined in the ``material interaction`` subsection, and :math:`\alpha_{\mathrm{l}}` is the liquid fraction. The latter is defined as:

.. math::
  \alpha_{\mathrm{l}} = 
    \begin{cases}
        0 &\quad\text{if}\; T<T_\mathrm{s}\\
        \dfrac{T-T_\mathrm{s}}{T_\mathrm{l}-T_\mathrm{s}} &\quad\text{if}\; T_\mathrm{l}\le T \le T_\mathrm{s}\\
        1 &\quad\text{if}\; T_\mathrm{l} <T
    \end{cases}

.. Warning::
    In Lethe, the ``linear`` and ``phase_change`` surface tension models are only used to account for the thermocapillary effect known as the Marangoni effect. Therefore, to enable the Marangoni effect, the surface tension model must be set to ``linear`` or ``phase_change`` and a ``surface tension gradient`` different from zero :math:`(\frac{d\sigma}{dT} \neq 0)` must be specified.

Cahn-Hilliard Mobility Models
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Lethe supports two types of mobility models for the Cahn-Hilliard equations. Setting ``cahn hilliard mobility model = constant`` sets a constant mobility. Setting a ``cahn hilliard mobility model = quartic`` sets a quartic model for mobility:

.. math::
  M(\phi) = D(1-\phi^2)^2

with :math:`D` the value set for ``cahn hilliard mobility constant``. A quartic mobility is required to recover a correct velocity according to Bretin *et al.* `[2] <https://doi.org/10.48550/arXiv.2105.09627>`_ Therefore, it is preferable to use it when solving the coupled Cahn-Hilliard and Navier-Stokes equations. A good rule of thumb for setting the mobility constant is to have it proportionnal to the square of the minimum cell size. This rule may depend on the duration of the simulation, so a finer tuning may be necessary.

Time-Harmonic Maxwell Models
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Lethe supports two types of models for the time-harmonic Maxwell equations. Setting ``electric conductivity model = constant`` sets a constant electric conductivity. Setting a ``electric conductivity model = polynomial`` sets a polynomial model for the electric conductivity depending on the temperature. The order of the polynomial can be anything and is determined by the number of coefficients specified in the ``electric conductivity polynomial coefficients`` parameter. The polynomial model is defined as follows:

.. math::
  \sigma_r(T) = \sum_{i=0}^{n} a_i T^i

where :math:`\sigma_r(T)` is the dimensionless electric conductivity at temperature :math:`T`, :math:`a_i` are the polynomial coefficients, and :math:`n` is the order of the polynomial.

The same polynomial model is also available for the ``electric permittivity model`` parameter and ``magnetic permeability model`` parameter.

.. _effective medium models:

Effective Medium Models (Blending Rules of Properties in Mixtures)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The effective medium models compute the electromagnetic properties of the mixture defined by a ``fluid_dispersed_phase`` material interaction (see `Unresolved Dispersed Phase`_). They combine the properties of the fluid (phase 1), the properties of the unresolved dispersed phase (phase 2) and the void fraction :math:`\varepsilon_f`, which is the volume fraction of the fluid. The electric permittivity and the magnetic permeability are mixed independently, with the models selected by the ``electric permittivity effective medium model`` and ``magnetic permeability effective medium model`` parameters, respectively.

In the following, :math:`\alpha` denotes either the complex effective relative permittivity :math:`\varepsilon_{r,\text{eff}} = \varepsilon_r + i\sigma_r` or the complex relative permeability :math:`\mu_r`. The conductivity of each phase is included in its effective permittivity before the mixing, so the conductivity of both phases contributes to the imaginary part of the effective permittivity of the mixture.

* ``none`` (default): the mixture has the properties of the fluid, and the dispersed phase is ignored:

  .. math::
    \alpha_\text{eff} = \alpha_1

* ``bruggeman``: the symmetric Bruggeman effective medium approximation for spherical inclusions `[3] <https://doi.org/10.1002/andp.19354160705>`_. The effective property :math:`\alpha_\text{eff}` is the solution of:

  .. math::
    \varepsilon_f \frac{\alpha_1 - \alpha_\text{eff}}{\alpha_1 + 2\alpha_\text{eff}} + (1-\varepsilon_f) \frac{\alpha_2 - \alpha_\text{eff}}{\alpha_2 + 2\alpha_\text{eff}} = 0

  which is a quadratic equation in :math:`\alpha_\text{eff}` whose roots are:

  .. math::
    \alpha_\text{eff} = \frac{1}{4}\left(b \pm \sqrt{b^2 + 8\alpha_1\alpha_2}\right), \quad b = (3\varepsilon_f - 1)\alpha_1 + (2 - 3\varepsilon_f)\alpha_2

  The physically admissible root, i.e., the one with a positive real part and a non-negative imaginary part, is retained. The model recovers the properties of the fluid when :math:`\varepsilon_f = 1` and those of the dispersed phase when :math:`\varepsilon_f = 0`.

.. note::
  The Bruggeman model requires the real part of the properties of both phases to be positive and their imaginary part to be non-negative, which is the case for passive (lossless or lossy) media with the time convention used by Lethe.

References
***********

`[1] <https://doi.org/10.1016/j.compfluid.2018.03.037>`_ B. Blais and F. Ilinca, “Development and validation of a stabilized immersed boundary CFD model for freezing and melting with natural convection,” *Comput. Fluids*, vol. 172, pp. 564–581, Aug. 2018, doi: 10.1016/j.compfluid.2018.03.037.

`[2] <https://doi.org/10.48550/arXiv.2105.09627>`_  E. Bretin, R. Denis, S. Masnou, A. Sengers, and G. Terii, “A multiphase Cahn-Hilliard system with mobilities and the numerical simulation of dewetting.” arXiv, Apr. 18, 2023. doi: 10.48550/arXiv.2105.09627.

`[3] <https://doi.org/10.1002/andp.19354160705>`_ D. A. G. Bruggeman, “Berechnung verschiedener physikalischer Konstanten von heterogenen Substanzen. I. Dielektrizitätskonstanten und Leitfähigkeiten der Mischkörper aus isotropen Substanzen,” *Ann. Phys.*, vol. 416, no. 7, pp. 636–664, 1935, doi: 10.1002/andp.19354160705.
