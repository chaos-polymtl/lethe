=====================================
Rushton Mixer Using the Mortar Method
=====================================

This example simulates the flow in a baffled stirred tank agitated by a Rushton turbine at a Reynolds number of 1000. The rotating and the fixed parts of the tank are meshed separately and coupled with the mortar method.

---------
Features
---------

- Solver: ``lethe-fluid-matrix-free`` (with Q1-Q1)
- Transient problem
- Mortar method for a rotating geometry in three dimensions
- Usage of the built-in :ref:`Rushton Mixer <rushton-mixer>` grid
- Calculation of the torque on the impeller


---------------------------
Files Used in This Example
---------------------------

- Parameter file: ``examples/incompressible-flow/3d-rushton-mixer-mortar/rushton-mixer-mortar.prm``

No mesh file is needed, since Lethe generates the mesh from the dimensions given in the parameter file.


-----------------------
Description of the Case
-----------------------

A Rushton turbine is a radial impeller made of a flat disc carrying six vertical blades. It discharges a radial jet towards the wall of the tank, where four baffles limit the swirl.

The domain is split into two parts, coupled by mortar elements across a cylindrical interface coaxial with the tank:

- the **rotor**, inside the interface, contains the shaft, the disc and the blades, and its mesh rotates;
- the **stator**, outside the interface, contains the baffles and the tank wall, and is fixed.

.. image:: images/geometry-description.png
    :alt: The coarse mesh of the tank, with a part cut away
    :align: center
    :name: geometry_description
    :width: 560

The geometry follows the standard Rushton proportions, normalized by the tank diameter :math:`T = 1`:

.. list-table::
   :header-rows: 1

   * - Dimension
     - Value
   * - Liquid height :math:`H`
     - :math:`T`
   * - Impeller diameter :math:`D`
     - :math:`T/3`
   * - Clearance between the floor and the middle of the disc
     - :math:`T/3`
   * - Blade length, height and thickness
     - :math:`D/4`, :math:`D/5` and :math:`0.03D`
   * - Disc diameter and thickness
     - :math:`3D/4` and :math:`0.03D`
   * - Shaft diameter
     - :math:`0.3D`
   * - Baffle width and thickness
     - :math:`T/10` and :math:`T/100`
   * - Number of blades and of baffles
     - 6 and 4

The impeller turns at :math:`N = 1` revolution per unit of time. The kinematic viscosity :math:`\nu` is chosen so that the Reynolds number of the impeller is

.. math::
   Re = \frac{N D^2}{\nu} = 1000


--------------
Parameter File
--------------

Mesh
~~~~

The ``mesh`` subsection describes the stator. The ``grid arguments`` give the main dimensions of the tank and of the impeller by their names. The dimensions that are not given follow the standard Rushton proportions. All the names are listed in the documentation of the :ref:`Rushton Mixer <rushton-mixer>` grid.

.. code-block:: text

  subsection mesh
    set type                        = lethe
    set grid type                   = rushton_stator
    set grid arguments              = tank diameter = 1 : impeller diameter = 0.3333333333333333 : impeller clearance = 0.3333333333333333 : number of blades = 6 : number of baffles = 4
    set initial refinement          = 2
    set initial boundary refinement = 0
    set boundaries refined          = 5, 6, 7
  end

The coarse mesh has 3398 cells. It is refined twice, which gives 217 472 cells, 949 444 degrees of freedom and 12 cells over the height of the blades. The figure below shows the coarse mesh around the impeller: the cells follow the blades and grow away from the impeller.

The cells next to the shaft, the disc and the blades, whose boundary ids are ``5``, ``6`` and ``7``, can be refined further with ``initial boundary refinement``, which is disabled by default. One level gives 277 952 cells and 1 304 456 degrees of freedom.

.. image:: images/impeller-mesh.png
    :alt: The coarse mesh around the impeller
    :align: center
    :name: impeller_mesh
    :width: 560

Mortar
~~~~~~

The ``mortar`` subsection contains a second ``mesh`` subsection, which describes the rotor. Its ``grid arguments`` must be the same as those of the stator. The refinements given for the stator also apply to the rotor.

.. code-block:: text

  subsection mortar
    set enable = true
    subsection mesh
      set type           = lethe
      set grid type      = rushton_rotor
      set grid arguments = tank diameter = 1 : impeller diameter = 0.3333333333333333 : impeller clearance = 0.3333333333333333 : number of blades = 6 : number of baffles = 4
    end
    set rotor boundary id       = 10
    set stator boundary id      = 0
    set center of rotation      = 0, 0, 0
    set rotation axis direction = 2
    subsection rotor rotation angle
      set Function constants  = omega=6.283185307179586
      set Function expression = omega*t
    end
    subsection rotor angular velocity
      set Function constants  = omega=6.283185307179586
      set Function expression = omega
    end
  end

.. warning::
  The ``rotor angular velocity`` must be the time derivative of the ``rotor rotation angle``.

Boundary Conditions
~~~~~~~~~~~~~~~~~~~

The stator has five boundary ids, so the ids of the rotor are shifted by five when the two meshes are merged:

.. list-table::
   :header-rows: 1

   * - Id
     - Surface
     - Condition
   * - 0, 10
     - Stator and rotor sides of the mortar interface
     - ``none``
   * - 1, 2, 3, 8
     - Tank wall, baffles and floor (stator and rotor)
     - ``noslip``
   * - 4, 9
     - Free surface (stator and rotor)
     - ``slip``
   * - 5, 6, 7
     - Shaft, disc and blades
     - ``function``

The shaft, the disc and the blades have the velocity of a solid body in rotation, :math:`\mathbf{u} = \boldsymbol{\omega} \times \mathbf{r}`:

.. code-block:: text

  subsection boundary conditions
    set number                = 4
    set fix pressure constant = true
    subsection bc 0
      set type = none
      set id   = 0, 10
    end
    subsection bc 1
      set type = noslip
      set id   = 1, 2, 3, 8
    end
    subsection bc 2
      set type = slip
      set id   = 4, 9
    end
    subsection bc 3
      set type = function
      set id   = 5, 6, 7
      subsection u
        set Function constants  = omega=6.283185307179586
        set Function expression = -omega*y
      end
      subsection v
        set Function constants  = omega=6.283185307179586
        set Function expression = omega*x
      end
      subsection w
        set Function expression = 0
      end
    end
  end

No boundary condition sets the level of the pressure, so ``fix pressure constant`` is enabled for the coarse-grid solver of the multigrid preconditioner.

.. note::
  The floor and the free surface of the rotor are annuli centered on the axis of rotation. They are not modified by the rotation of the mesh, so the no-slip and slip conditions imposed on them are those of a fixed tank.

Simulation Control
~~~~~~~~~~~~~~~~~~

Ten revolutions of the impeller are simulated with the second-order ``bdf2`` scheme. The results are written 120 times per revolution, i.e. every 3 degrees, which is suitable for an animation.

.. code-block:: text

  subsection simulation control
    set method                         = bdf2
    set time step                      = 0.004166666666666667
    set max time step                  = 0.004166666666666667
    set time end                       = 10
    set adapt time step to respect CFL = true
    set max cfl                        = 1
    set output control                 = time
    set output time frequency          = 0.008333333333333333
    set output path                    = ./output/
    set output name                    = rushton-mixer
    set output boundaries              = true
  end

The results are written at the first time step that reaches each output time. The ``max time step`` is therefore half of the ``output time frequency``, so that the outputs are evenly spaced. The time step is only reduced if the CFL number exceeds 1, in which case the spacing becomes irregular. Since each additional level of ``initial refinement`` or ``initial boundary refinement`` doubles the CFL number, ``time step`` and ``max time step`` should be divided by two for each of them.

.. note::
  Each output takes about 120 MB with this mesh, so the ten revolutions require about 140 GB. Another level of ``initial refinement`` multiplies this size by eight. Use ``set output time interval = 9, 10`` to write only the last revolution.

Restart and Timer
~~~~~~~~~~~~~~~~~

A checkpoint is written every 500 time steps in the output folder. If the simulation is interrupted, launch it again with ``set restart = true`` to continue from the last checkpoint. The time spent in each part of the solver is printed at every time step.

.. code-block:: text

  subsection restart
    set checkpoint = true
    set frequency  = 500
    set filename   = restart
    set restart    = false
  end

  subsection timer
    set type = iteration
  end

Forces
~~~~~~

The torque on each boundary is calculated at every time step:

.. code-block:: text

  subsection forces
    set verbosity        = quiet
    set calculate torque = true
  end

Linear Solver
~~~~~~~~~~~~~

The linear system is preconditioned by a global-coarsening multigrid (``gcmg``) with three levels: the coarse mesh and its two refinements. The coarse level is solved with ``amg``, which is faster than the default ``direct`` solver for this case. The preconditioner uses double precision, since single precision hinders the convergence of the linear solver for this case.

.. code-block:: text

  subsection linear solver
    subsection fluid dynamics
      set verbosity          = verbose
      set method             = gmres
      set max iters          = 200
      set max krylov vectors = 200
      set relative residual  = 1e-3
      set minimum residual   = 1e-6
      set preconditioner     = gcmg

      # Multigrid parameters
      set mg verbosity                   = quiet
      set mg enable hessians in jacobian = false
      set mg precision                   = double_precision

      # Smoother
      set mg smoother iterations     = 5
      set mg smoother eig estimation = true

      # Eigenvalue estimation parameters
      set eig estimation smoothing range = 5
      set eig estimation cg n iterations = 20
      set eig estimation verbosity       = quiet

      # Coarse-grid solver
      set mg coarse grid solver = amg
    end
  end


-----------------------
Running the Simulation
-----------------------

The simulation is launched on 8 processes with:

.. code-block:: text
  :class: copy-button

  mpirun -np 8 lethe-fluid-matrix-free rushton-mixer-mortar.prm

The simulation takes between 12 and 24 hours on 8 processes.


---------
Results
---------

The expected flow is that of a radial impeller. A jet leaves the tips of the blades and reaches the tank wall, where it splits into two recirculation loops, one above the impeller and one below it.

The torque on the shaft, the disc and the blades is written to ``torque.05.dat``, ``torque.06.dat`` and ``torque.07.dat``. The sum of their components along the axis of rotation, ``T_z``, is the torque on the impeller :math:`\Gamma`. Once its time average no longer changes, the power number is

.. math::
   N_p = \frac{2 \pi N \left| \Gamma \right|}{\rho N^3 D^5}

where the density :math:`\rho` is 1.


---------------------------
Possibilities for Extension
---------------------------

- **Change the mixer:** modify the ``impeller diameter``, the ``impeller clearance``, the ``number of blades`` or the ``number of baffles`` in both ``grid arguments``, and compare the power numbers.
- **Change the mesh:** use ``initial refinement = 1`` for a faster and less accurate simulation, or ``initial refinement = 3`` to verify that the power number does not depend on the mesh. Refine the cells next to the impeller with ``initial boundary refinement = 1``. Adapt the time step to the refinement.
- **Vary the Reynolds number:** change the kinematic viscosity to obtain the power curve of the impeller, and compare it with the literature.
- **Increase the order of the elements:** use Q2-Q2 elements with ``set mg coarsening type = hp``.
- **Study the mixing time:** add a tracer to the tank.
