===============
Mesh Adaptation
===============

This subsection controls the mesh adaptation method, with default values given below.

.. code-block:: text

  subsection mesh adaptation
    # Type of mesh adaptation. Choices are  none, uniform or adaptive.
    set type                     = none

    # Variable(s) for adaptive refinement. 
    # For multi-variables refinement, separate the different variables with a comma.
    set variable                 = velocity

    # Choice of error estimator for adaptive refinement. Choices are <kelly|dpg|residual|vms>. For multi-variables refinement, separate the different error estimators with a comma. The order of the error estimators should be the same as the order of the variables defined in the "set variable" parameter.
    set error estimator            = kelly

    # Frequency of the mesh refinement
    set frequency                = 1

    # Minimum refinement level
    set min refinement level     = 0

    # Maximum refinement level
    set max refinement level     = 10

    # Fraction of coarsened elements
    # For multi-variables refinement, separate the different fractions with a comma
    set fraction coarsening      = 0.05

    # Fraction of refined elements
    # For multi-variables refinement, separate the different fractions with a comma
    set fraction refinement      = 0.1

    # How the fraction of refinement/coarsening are interpreted
    # Choices are number or fraction
    set fraction type            = number

    # Maximum number of elements
    set max number elements      = 100000000

    # Enabling the mesh adaptation controller to obtain a constant number of elements
    mesh refinement controller   = false

    # Number of initial (pre-solve) refinement steps
    set initial refinement steps = 0

    # Fix the boundary mesh size at the initial refinement level when the kelly mesh refinement estimator is used.
    set fix boundary refinement = false

    # List of boundaries next to which the mesh refinement level should not be modified. The list must contain the boundary ids separated by commas.
    set boundaries fixed = 0, 1
  end


* Two ``type`` of mesh adaptation are available. The ``uniform`` mesh adaptation refines the mesh at every cell, whereas the ``adaptive`` mesh adaptation refines the mesh only at cells where the error estimator (see below) indicates that the error is too high.
* The variable for adaptive refinement should be specified with ``set variable``, and can be: velocity, pressure, phase (for CLS multiphase flows), temperature, phase_cahn_hilliard, chemical_potential_cahn_hilliard, tracer, electric_field, magnetic_field or electromagnetic_fields. 
	* Mesh adaptation can be defined on multiple variables, separated with a coma (e.g. ``set variable = velocity,temperature``, or ``set variable = velocity,phase,pressure`` etc.).

  .. note::  
    Note that the ``electromagnetic_fields`` is used to compute the error estimator for both electric and magnetic fields simultaneously and is the only choice of ``variable`` when using the ``dpg`` error estimator. If the user wants to use the ``kelly`` error estimator for the electric and magnetic fields separately, they should specify ``set variable = electric_field,magnetic_field`` and ``set error estimator = kelly,kelly``. If fractions for refinement and coarsening are the same for both electric and magnetic fields, the user could also only specify ``set variable = electromagnetic_fields`` with ``set error estimator = kelly`` for the same result.  

    .. warning::  
      The different ``fraction refinement`` and ``fraction coarsening`` must be defined explicitly (see these parameters definition below).  

.. important::
	In the case of multiple variable mesh adaptation, the cells are:
		* refined if refinement is necessary for at least one variable
		* coarsened if coarsening is necessary for *all* variables

* The error estimator for adaptive mesh refinement is specified with the ``set error estimator`` parameter. The main available error estimator at the moment is ``kelly`` which uses a `kelly error estimator <https://www.dealii.org/current/doxygen/deal.II/classKellyErrorEstimator.html>`_ to decide which cell are refined, by estimating the error per cell for a given variable. This estimator is available for all physics. The second error estimator is the ``dpg`` error estimator, which is only available for the electromagnetics physics, and uses the built-in error estimator of the `DPG method <https://www.cambridge.org/core/journals/acta-numerica/article/discontinuous-petrovgalerkin-method/71BCF32CDE92B0924051FA31E8F54DC2>`_ to decide which cell are refined. In case of multiple variables, the user can also choose to use different error estimators for each variables (e.g. ``set error estimator = kelly,dpg``). 

* For the ``velocity`` variable, two estimators based on the strong residual of the Navier-Stokes equations are also available. With the momentum residual :math:`\mathbf{R}_M = (\mathbf{u}_h \cdot \nabla)\mathbf{u}_h + \nabla p_h - \nu \Delta \mathbf{u}_h - \mathbf{f}` and the continuity residual :math:`R_C = \nabla \cdot \mathbf{u}_h`:

  * ``residual`` is the explicit residual estimator `(Verfürth, 2013) <https://doi.org/10.1093/acprof:oso/9780199679423.001.0001>`_, :math:`\eta_K^2 = \frac{1}{\nu} \left( h_K^2 \|\mathbf{R}_M\|_K^2 + \nu^2 \eta_{\mathrm{Kelly},K}^2 \right) + \nu \|R_C\|_K^2`, where :math:`\eta_{\mathrm{Kelly},K}` holds the jumps of the normal derivative of the velocity across the faces of cell :math:`K`. It adds the cell residual to the ``kelly`` estimator.
  * ``vms`` is the norm of the subgrid-scale velocity of the variational multiscale method `(Hauke et al., 2006) <https://doi.org/10.1016/j.cma.2005.05.029>`_, :math:`\eta_K = \|\tau \mathbf{R}_M\|_K`, with :math:`\tau` the steady stabilization parameter. It weighs the residual according to the local cell Reynolds number.

  Both require a ``steady`` or ``steady_bdf`` simulation of a single Newtonian fluid of constant density, without CLS, Cahn-Hilliard, thermal buoyancy, velocity source, flow control or VANS.

* The frequency at which the mesh is refined is controlled with the ``frequency`` parameter. If ``set frequency = 1``, the mesh is refined at every iteration. 
	* For transient simulation, this means at every time step.
	* For steady-state simulation in which the steady-state problem is solved on successively refined meshes, the user should have ``set frequency = 1``, which is the default value.

* The minimal and maximal refinement level reachable for a cell are controlled respectively with the ``min refinement`` and ``max refinement`` parameters.
  * for ``deal.ii`` meshes, if the ``min refinement level`` is equal to the ``initial refinement`` (see `Mesh parameter <https://chaos-polymtl.github.io/lethe/documentation/parameters/cfd/mesh.html>`_), no cell will be coarser than the initial mesh.
  * for ``gmsh`` imported meshes, if ``set min refinement level = 0``, no cell will be coarser than the initial mesh.

.. tip:: 
	For a ``gmsh`` mesh, a cell cannot be coarsened more than it's initial level. Consequently, adaptively refined simulations should start with a mesh as coarse as possible. 

.. tip:: 
	For a good compromise between speed and precision, ``max refinement level`` should be set to ``2`` or ``3`` more than the ``min refinement level``

* The fraction of cell that are refined and coarsened are controlled with the ``fraction refinement`` and ``fraction coarsening`` parameters. 
	* Fractions for mesh adaptation on multiple variables must be separated with a coma (e.g. ``set fraction refinement = 0.2,0.2``, or ``set fraction coarsening = 0.1,0.3`` etc.).

	.. warning::
		The different ``variable`` must be defined explicitly (see this parameter definition above).

.. tip:: 
	For ``set type = adaptive`` with ``set error estimator = kelly``, and ``set variable = velocity`` or ``pressure``, a good first start is achieved with ``set fraction refinement = 0.2`` and ``set fraction coarsening = 0.1``.

	For ``set type = adaptive`` with ``set error estimator = kelly``, and ``set variable = phase``, use ``fraction type = fraction`` (explained below) and ``set fraction refinement = 0.8`` for a good tracking of the entire free surface.

* The fraction of refinement/coarsening can be interpreted in ``number`` or ``fraction``  depending on the parameter ``fraction type``. At first sight, this is a relatively difficult concept to understand that is inherited from deal.II. 
	* When ``fraction type = number``  the  `refine_and_coarsen_fixed_number <https://www.dealii.org/current/doxygen/deal.II/namespaceGridRefinement.html#a48e5395381ed87155942a61a1edd134d>`_ strategy of deal.II is used. This function provides a strategy to mark cells for refinement and coarsening with the goal of providing predictable growth in the size of the mesh by refining  and coarsening a given fraction of all cells.  
	* When ``fraction type = fraction``,  the `refine_and_coarsen_fixed_fraction <https://www.dealii.org/current/doxygen/deal.II/namespaceGridRefinement.html#ae90dc87c4db158b8d01f6d564ac614e5>`_ strategy is used. This function provides a strategy to mark cells for refinement and coarsening with the goal of controlling the reduction of the error estimate. Also known as the bulk criterion or Dörfler marking, this function computes the thresholds for refinement and coarsening such that the criteria of cells getting flagged for refinement make up for a certain fraction of the total error.


* The maximum number of elements in the entire domain can be controlled with the ``max number elements`` parameter.

* The boolean parameter ``mesh refinement controller`` activates a controller that overrides the value of the ``fraction coarsening`` parameter. If activated, the controller will try to maintain the total number of elements in the domain equal to the value of ``max number elements`` parameter. The control is done using a PID controller.

.. note:: 
    If the ``fraction refinement`` parameter is too high, the controller may not be able to maintain the number of elements constant. If ``fraction type = number``, the maximal ``fraction refinement`` that is stable in 3D is 0.125. In 2D, it is 0.25.

.. tip:: 
	When using the mesh refinement controller, try reducing the ``fraction refinement`` parameter if elements alternate between being refined and coarsened.

.. warning::
	If ``mesh refinement controller`` is set to ``false``, the ``max number elements`` parameter puts a hard limit on the number of cells in the domain, even if the ``fraction refinement`` is increased. 

* The number of initial (before solving) adaptive refinement steps is controlled by the ``initial refinement steps`` parameter. With an ``initial refinement steps`` larger than 0, the triangulation is refined adaptively before the solver starts solving the problem. This enables the user to adapt the initial mesh to the initial condition. For example, if the simulation is a CLS simulation, it is ideal to have an initial mesh that captures the interface between the fluids accurately. This is achieved by refining the mesh using the dynamic mesh adaptation parameters and reapplying the initial condition after each adaptation. This process will be repeated ``initial refinement steps`` times.

* The ``fix boundary refinement`` parameter, when enabled, indicates that the boundary mesh size of specified boundaries (with ``boundaries fixed``) should be fixed at the defined initial refinement level.

  .. warning::
   This only works during adaptive mesh refinement and coarsening with the ``kelly`` error estimator. Cells on the boundary will still be refined when global refinement is active or when neighbouring cells force the refinement of a boundary mesh cell.

* As mentioned above, ``boundaries fixed`` is used when ``fix boundary refinement`` is enabled to specify which boundary IDs will not be refined or coarsened when the kelly mesh adaptation is used.  The ``boundaries fixed`` parameter must list at least one boundary ID when ``fix boundary refinement`` is set to ``true``, otherwise an error is thrown.

  .. attention::
    ``boundaries fixed`` is independent from the ``boundaries refined`` parameter of the :doc:`mesh` subsection: refining a boundary with ``initial boundary refinement`` does not prevent that boundary from being coarsened afterwards, its ID must also be listed in ``boundaries fixed``.