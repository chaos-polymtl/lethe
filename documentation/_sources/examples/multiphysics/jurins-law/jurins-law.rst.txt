===============================
Jurin's Law
===============================

This example simulates the capillary rise of a fluid between two planes caused by a constraint on the angle of contact between the wall and the fluid.


----------------------------------
Features
----------------------------------

- Solver: ``lethe-fluid`` (Q1-Q1)
- Two phase flow handled by the Cahn-Hilliard-Navier-Stokes (CHNS) approach
- Angle of contact boundary condition, with a comparison of its two models
- Dimensionality of the length
- Parametric sweep on the value of the angle of contact
- Post-processing of the height difference between the outside fluid and the meniscus


--------------------------
Files Used in This Example
--------------------------

All files mentioned below are located in the example's folder (``examples/multiphysics/jurins-law-2d``).

- Pointwise mesh file: ``mesh/jurins-law-2d-dimensioned.pw``
- Mesh file: ``mesh/jurins-law-2d-mesh-dimensioned.msh``
- Parameter file with the ``wall_energy`` model of the angle of contact: ``jurins-law-2d.prm``
- Parameter file with the ``geometric`` model of the angle of contact: ``jurins-law-2d-geometric.prm``
- Postprocessing Python script for the height difference: ``jurins_law_multiple_folders.py`` (using the functions of ``postprocessing_jurins_law_dimensioned.py``)
- Postprocessing Python script for the pressure fields: ``jurins_law_pressure_fields.py``
- Postprocessing Python script for the comparison of the angle of contact models: ``jurins_law_angle_models.py``


-------------------------
Description of the Case
-------------------------

Have you ever wondered why does your coffee goes up the sugar cube when it touches the surface of your drink? Or how the sap goes up in the tree? Or how the wax that keeps the flame of a candle alive is brought to the flame? These phenomena are all consequences of capillary action, a force that appears in narrow spaces and that seemingly opposes the gravitational forces.
A simple case of capillary rise is described in this example, and compared to an analytical solution to check the implementation of our model. It consists of a 2D case, in which a dense fluid climbs the narrow space between two walls because of capillary actions.

Thanks to the symmetry of the problem, only one side is considered in the example. At :math:`t = 0`, a denser fluid (fluid 1) occupies the lower half of the domain with a lighter fluid (fluid 0) on the top. The wall is half-way submerged in both fluids. Because of the boundary condition imposing an angle of contact between the wall and the denser fluid, the surface is curved and a pressure gradient appears. Depending on the value of the angle, the height of the fluid will increase (or decrease) and reach an equilibrium height.
The computational domain is described in the following figure (not to scale):

+-------------------------------------------------------------------------------------------------------------------+
|  .. figure:: images/jurins-law.svg                                                                                |
|     :alt: Computational domain definition and example of a capillary rise for an arbitrary (<90°) angle of contact|
|     :align: center                                                                                                |
|     :name: Computational domain and example of a capillary rise for an arbitrary (<90°) angle of contact          |
|                                                                                                                   |
|     Representation of the initial (left) and final (right) states of the capillary rise                           |
|                                                                                                                   |
+-------------------------------------------------------------------------------------------------------------------+

The quantity of interest of this problem is the difference in height (:math:`\Delta H` in the figure above) between the meniscus, measured on the wall, and the surface of the fluid outside of the central part. The Jurin's law [#liu2018]_ gives an asymptotic value of the mean height :math:`H` of the meniscus:

.. math::
    H = \frac{\sigma\cos{\alpha_c}}{\rho_1gR}

with :math:`\sigma` the surface tension coefficient, :math:`\alpha_c` the angle of contact imposed on the wall, :math:`\rho_1` the density of the denser fluid, :math:`g` the gravitational acceleration and :math:`R` the half-distance between the walls. On the wall, a meniscus shaped as a circular arc is higher than its mean height (lower if :math:`\alpha_c>90^\circ`), so that:

.. math::
    \Delta H = \frac{\sigma\cos{\alpha_c}}{\rho_1gR} + \frac{R}{2\cos{\alpha_c}}\left(\frac{\arcsin{(\cos{\alpha_c})}}{\cos{\alpha_c}} - \sin{\alpha_c}\right)

-----------------
Parameter File
-----------------

Simulation Control
~~~~~~~~~~~~~~~~~~

Time integration is handled by a 1st order backward differentiation scheme (`bdf1`), for a :math:`0.5 \ \text{s}` simulation time with an initial time step of :math:`0.0005 \ \text{s}`. Time-step adaptation is enabled using ``adapt time step to respect CFL = true`` and the max CFL is :math:`0.8`. ``output boundaries`` is set to ``true`` to get a ``.vtu`` file containing the indices of the boundaries of the domain.

.. code-block:: text

    subsection simulation control
      set method                         = bdf1
      set output name                    = jurins-law-2d
      set output frequency               = 10
      set output path                    = ./outputs/wall_energy/50/
      set max time step                  = 5e-4
      set adapt time step to respect CFL = true
      set max cfl                        = 0.8
      set time end                       = 0.5
      set time step                      = 5e-4
      set output boundaries              = true
    end

Multiphysics
~~~~~~~~~~~~

The ``multiphysics`` subsection is used to enable the ``cahn hilliard`` solver.
Note that the fluid dynamics are solved by default.

.. code-block:: text

    subsection multiphysics
      set cahn hilliard = true
    end

Dimensionality
~~~~~~~~~~~~~~

The ``dimensionality`` subsection is used to define the unit length as :math:`0.001 \text{m} = 1 \ \text{mm}`. This setting helps with the convergence of the solver.

.. Note:: When using the dimensionality parameters, the problem and the physical properties are rescaled using the new units specified by the user. This means that physical properties can be given their value in SI units and will automatically be rescaled. The resulting fields (velocity and pressure for instance) will also be rescaled accordingly. One exception to this is the source terms, which need to be specified in rescaled units.


.. code-block:: text

    subsection dimensionality
      set length = 0.001 # meter
    end

Mesh
~~~~

In the ``mesh`` subsection, we specify the mesh used in this example. The structured mesh used in this example was designed using Fidelity Pointwise. The source file is ``jurins-law-2d-dimensioned.pw``. It was then exported into a readable format: ``jurins-law-2d-mesh-dimensioned.msh``. The initial refinement is set to :math:`2`.

.. code-block:: text

    subsection mesh
      set type               = gmsh
      set file name          = ./mesh/jurins-law-2d-mesh-dimensioned.msh
      set initial refinement = 2
    end

Mesh Adaptation
~~~~~~~~~~~~~~~

The ``mesh adaptation`` section controls the dynamic mesh adaptation. Here, we choose ``phase_cahn_hilliard`` as the refinement ``variable``. The maximum and minimum refinement levels are respectively set to :math:`4` and :math:`2` with the number of ``initial refinement steps`` set to :math:`2`.

.. code-block:: text

    subsection mesh adaptation
      set type                     = adaptive
      set error estimator          = kelly
      set variable                 = phase_cahn_hilliard
      set fraction type            = fraction
      set max refinement level     = 4
      set min refinement level     = 2
      set frequency                = 1
      set fraction refinement      = 0.99
      set fraction coarsening      = 0.01
      set initial refinement steps = 2
    end

Physical Properties
~~~~~~~~~~~~~~~~~~~

The ``physical properties`` subsection defines the physical properties of the fluids. In this example, we need first to define the properties of the fluid rising due to the capillary effects. We set :math:`\rho_1 = 2000 \ \text{kg}\cdot\text{m}^{-3}` and :math:`\nu_1 = 10^{-4} \ \text{m}^2\cdot\text{s}^{-1}`. The upper fluid should be much lighter, hence the choice of :math:`\rho_0 = 1 \ \text{kg}\cdot\text{m}^{-3}`. The surface tension coefficient was chosen equal to that of the water-air interface : :math:`\sigma = 0.073 \ \text{N}\cdot\text{m}^{-1}`. 

.. Note:: When using the Cahn-Hilliard solver, the mobility constant (:math:`D`) is usually set proportionnal to :math:`\epsilon^2`, with :math:`\epsilon` the interface thickness. This example does not follow this rule of thumb, and :math:`D` was fine-tuned before the correction of the angle of contact boundary condition (`#2322 <https://github.com/chaos-polymtl/lethe/pull/2322>`_).

.. code-block:: text

    subsection physical properties
      set number of fluids = 2
      subsection fluid 0
        set kinematic viscosity = 8e-5
        set density             = 1
      end
      subsection fluid 1
        set kinematic viscosity = 1e-4
        set density             = 2000
      end
      set number of material interactions = 1
      subsection material interaction 0
        subsection fluid-fluid interaction
          set surface tension coefficient     = 7.3e-2
          set cahn hilliard mobility model    = constant
          set cahn hilliard mobility constant = 1e-7
        end
      end
    end

Cahn-Hilliard
~~~~~~~~~~~~~

In the ``cahn hilliard`` subsection, we set the ``potential smoothing coefficient`` (soon to be deprecated) to :math:`0`. The interface thickness is set to be determined automatically based on the mesh size in the ``epsilon`` subsection. We also output the interface thickness for each time step by setting the ``verbosity`` to ``verbose`` to know its exact value for the initial conditions.

.. code-block:: text

    subsection cahn hilliard
      set potential smoothing coefficient = 0

      subsection epsilon
        set method    = automatic
        set verbosity = verbose
      end
    end


Initial Conditions
~~~~~~~~~~~~~~~~~~

In the ``initial conditions`` subsection, we only need to initialize the phase field in the ``cahn hilliard`` subsection. The chemical potential field is set to :math:`0` uniformly. The phase field is initialized with a hyperbolic tangent profile centered at :math:`y = 4`, with an interface thickness :math:`\epsilon = 0.02`. This is thinner than the interface thickness determined automatically by the solver from the size of the smallest cell (:math:`\epsilon = 0.04419` at the maximum refinement level), which is outputted at every iteration.

.. code-block:: text

    subsection initial conditions
      subsection cahn hilliard
        set Function expression = tanh((y-4)/(1.41*2e-2));0
      end
    end

Boundary Conditions
~~~~~~~~~~~~~~~~~~~

We need to set boundary conditions both for the fluid dynamics solver and the Cahn-Hilliard solver. For the latter, we constrain the angle of contact between the left side of the plate and the fluid using the ``angle_of_contact`` boundary condition of the Cahn-Hilliard solver. It imposes :math:`\nabla \phi \cdot \mathbf{n} = -g\cos{\alpha_c}`, where the norm of the gradient of the phase order :math:`g` is given by the ``angle model`` (see :doc:`../../../parameters/cfd/boundary_conditions_multiphysics`):

- the ``geometric`` model, which is the default, uses the gradient calculated on the wall, :math:`g=|\nabla \phi|`;
- the ``wall_energy`` model uses the gradient of an interface at equilibrium, :math:`g=(1-\phi^2)/(\sqrt{2}\epsilon)`.

This example compares the two models. The two parameter files only differ by the ``angle model`` and the ``output path``. The boundary conditions of ``jurins-law-2d.prm`` are:

.. code-block:: text

    subsection boundary conditions cahn hilliard
      set number = 4
      subsection bc 0
        set id          = 2
        set type        = angle_of_contact
        set angle value = 50
        set angle model = wall_energy
      end
      subsection bc 1
        set id   = 3
        set type = noflux
      end
      subsection bc 2
        set id   = 4
        set type = noflux
      end
      subsection bc 3
        set id   = 5
        set type = noflux
      end
    end

Then, a ``slip`` boundary condition is applied everywhere, except for the upper boundary, where it is set as ``none``.

.. code-block:: text

    subsection boundary conditions
      set number = 4
      subsection bc 0
        set id   = 2 # angle of contact
        set type = slip
      end
      subsection bc 1
        set id   = 5 # walls
        set type = slip
      end
      subsection bc 2
        set id   = 4 # upper surface
        set type = none
      end
      subsection bc 3
        set id   = 3 # middle
        set type = slip
      end
    end

Source Term
~~~~~~~~~~~

In the ``source term`` subsection, we define the gravitational acceleration. Since the unit length is the millimeter, the usual value of :math:`g` needs to be multiplied by :math:`1000`.

.. code-block:: text

    subsection source term
      subsection fluid dynamics
        set Function expression = 0; -9810; 0
      end
    end

-----------------------
Running the Simulation
-----------------------

We call ``lethe-fluid`` by invoking:

.. code-block:: text
  :class: copy-button
  
   mpirun -np 10 lethe-fluid jurins-law-2d.prm

to run the simulation with the ``wall_energy`` model using ten CPU cores, and:

.. code-block:: text
  :class: copy-button

   mpirun -np 10 lethe-fluid jurins-law-2d-geometric.prm

to run it with the ``geometric`` model. Feel free to use more CPU cores.

.. warning::
    Make sure to compile Lethe in `Release` mode and run in parallel using ``mpirun``. Each simulation should take 3-4 minutes for 10 processors.

-----------------
Results
-----------------

The height difference is computed for different values of :math:`\alpha_c` with the two models of the angle of contact. The parameter files write the results of the simulations with :math:`\alpha_c=50^\circ` in ``./outputs/wall_energy/50/`` and ``./outputs/geometric/50/``. To add other angles, change the ``angle value`` and the ``output path`` of the parameter files accordingly: each output folder is named after its angle of contact in degrees. The Python packages required by the scripts are listed in ``requirements.txt``.

Once the simulations are complete, the evolution of the height difference is plotted by launching the following command from the folder of the example:

.. code-block:: text
  :class: copy-button

  python3 jurins_law_multiple_folders.py outputs/

+-------------------------------------------------------------------------------------------------------------------+
|  .. figure:: images/results_delta_h.png                                                                           |
|     :alt: Height difference with respect to time for different angles of contact, with one panel per model.       |
|      The height reaches a steady value after half a second. Far from 90°, this value is further from the          |
|      analytical one with the geometric model than with the wall_energy model.                                     |
|     :align: center                                                                                                |
|     :name: Height differences for different angles of contact with respect to time.                               |
|                                                                                                                   |
|     Height difference evolution for different angles of contact (>90° and <90°) with respect to time, with the    |
|     ``geometric`` model (left) and the ``wall_energy`` model (right).                                             |
|                                                                                                                   |
+-------------------------------------------------------------------------------------------------------------------+

With both models, the height difference reaches a steady value after half a second. The following command compares this value with the analytical one:

.. code-block:: text
  :class: copy-button

  python3 jurins_law_angle_models.py outputs/

+-------------------------------------------------------------------------------------------------------------------+
|  .. figure:: images/angle_models.png                                                                              |
|     :alt: Height difference and its relative error as a function of the angle of contact for the two models. The  |
|      error of the geometric model increases far from 90°, whereas the one of the wall_energy model stays small.   |
|     :align: center                                                                                                |
|     :name: Comparison of the angle of contact models                                                              |
|                                                                                                                   |
|     Height difference at the end of the simulation (left) and its relative error (right) for the two models.      |
|                                                                                                                   |
+-------------------------------------------------------------------------------------------------------------------+

The ``wall_energy`` model is within 3 % of the analytical value for all the angles. The ``geometric`` model is within 1 % at :math:`70^\circ` and :math:`110^\circ`, but its error increases to 7-8 % at :math:`50^\circ` and :math:`130^\circ`, and to 17 % at :math:`40^\circ` and :math:`140^\circ`. At :math:`30^\circ` and :math:`150^\circ`, the interface reaches the end of the wall with this model, which is why these results are not shown.

The error of the ``geometric`` model comes from the resolution of the interface, since this model uses the gradient calculated on the wall. With one more level of refinement and the same interface thickness (``method = manual``), it decreases from 7 % to 5 % at :math:`50^\circ`, and from 17 % to 9 % at :math:`40^\circ`. With ``method = automatic``, the interface thickness decreases with the size of the cells, so that refining the mesh does not improve the resolution of the interface.

Furthermore, by visualizing the pressure fields in the vicinity of the meniscus at the end of the simulation, we observe in the following figure that they correspond well qualitatively to the pressure jumps predicted by Young-Laplace's law. We conclude that the contact angle boundary condition is adequately coupled with the Navier-Stokes equations. The figure shows the results of the ``wall_energy`` model, and is generated with the following command:

.. code-block:: text
  :class: copy-button

  python3 jurins_law_pressure_fields.py outputs/wall_energy/

+-------------------------------------------------------------------------------------------------------------------+
|  .. figure:: images/pressure_difference.png                                                                       |
|     :alt: Representation of the pressure field at the last time step of the simulation (t = 0.5 s). The           |
|      pressure gradient at the vicinity of the interface corresponds to that expected by the Young-Laplace         |
|       equation,                                                                                                   |
|      with an overpressure at positive curvature interfaces and depressions at negative curvature interfaces.      |
|     :align: center                                                                                                |
|     :name: Pressure field at the end of the simulation                                                            |
|                                                                                                                   |
|     Pressure fields at the end of the simulation for different angles of contact. The black line is the interface.|
|                                                                                                                   |
+-------------------------------------------------------------------------------------------------------------------+

---------------------------
Possibilities for Extension
---------------------------

- **Going 3D**: the mesh can be extruded into the third dimension and there is an adaptation of the Jurin's law in three dimensions. Some results are available in the literature for comparison (see Lovrić *et al.* [#lovric2019]_)

- **Investigate the effect of a no-slip boundary condition**: instead of the slip boundary condition imposed on the inner face of the wall, we could try to use a no-slip boundary condition. This situation would be closer to a real capillary rise experiment. We expect to observe a different transient state with this new boundary condition.

-----------
References
-----------


.. [#liu2018] \S. Liu, S. Li, and J. Liu, ‘Jurin’s law revisited: Exact meniscus shape and column height’, Eur. Phys. J. E, vol. 41, no. 3, p. 46, Mar. 2018, doi: 10.1140/epje/i2018-11648-1.

.. [#lovric2019] \A. Lovrić, W. G. Dettmer, and D. Perić, ‘Low Order Finite Element Methods for the Navier-Stokes-Cahn-Hilliard Equations’, Nov. 15, 2019, arXiv: arXiv:1911.06718. doi: 10.48550/arXiv.1911.06718.
