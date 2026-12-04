====================================
Sudden-Expansion Flow
====================================

--------
Features
--------

- Solver: ``lethe-fluid`` (with Q1-Q1 and Q2-Q1)
- Steady-state solutions, including pseudo-time stepping (``steady_bdf``)
- Comparison with experimental and numerical results

----------------------------
Files Used in This Example
----------------------------

All files mentioned below are located in the example's folder (``examples/incompressible-flow/2d-sudden-expansion-flow``).

- Geometry file: ``two-dimensional-jet.geo``
- Parameter file for the symmetric case: ``Reynolds70-jet.prm``
- Parameter file for the asymmetric case: ``Reynolds610-jet.prm``
- Postprocessing Python script for computing velocity distribution: ``velocity_profiles.py``
- Postprocessing Python script for plotting the streamlines: ``streamlines.py``
- Reference data for velocity profile comparison: ``.txt`` files in ``Reference-Data`` folders

-----------------------
Description of the Case
-----------------------

A two-dimensional flow goes past a symmetric sudden expansion. The flow enters from the left inlet, where :math:`x=0` m, with a fully developed (parabolic) velocity profile of maximum velocity :math:`u_{\mathrm{max}} = 1` m/s; the inlet slot height is :math:`h = 0.010` m. At :math:`x = L_{\mathrm{inlet}} = 8h`, a sudden expansion with ratio 2 is placed (:math:`d = h/2`). The outlet length is given by :math:`L_{\mathrm{outlet}} = 100h`; all dimensions are identified in the figure below.

.. image:: image/expansion-geometry.svg

The sudden-expansion flow is a common fluid dynamics problem in which a fluid jet discharge can be either confined by boundaries or not (free jet). Here a symmetric boundary setup is simulated; at low Reynolds number, the steady-state flow remains symmetric. As the Reynolds number increases, however, the flow symmetry is lost and asymmetric recirculation zones appear. 
Two steady-state cases are presented here, :math:`\textrm{Re} = 70` and :math:`\textrm{Re} = 610`, in which we observe the symmetric and asymmetric behaviors, respectively.

.. note::

  As in Durst et al. (1993) [#durst1993]_, the positions of the velocity profiles are given as :math:`x/H`, where :math:`x` is measured from the expansion and :math:`H = d = h/2` is the step height.

--------------
Parameter File
--------------

The following subsections detail the simulation parameters for both low- and high-Reynolds number simulations, highlighting the differences and similarities between them.

Simulation Control and Initial Conditions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

At :math:`\textrm{Re} = 70`, the steady-state solver can be used as follows:

.. code-block:: text

    subsection simulation control
      set method                       = steady
      set number mesh adapt            = 9
      set output name                  = sudden-expansion-flow-output
    end

For :math:`\textrm{Re} = 610`, the flow is also steady, but the symmetric solution is unstable. The steady state is reached with pseudo-time stepping (``steady_bdf``), which follows the evolution of the flow towards the stable asymmetric solution:

.. code-block:: text

    subsection simulation control
      set method                         = steady_bdf
      set output name                    = sudden-expansion-flow-output
      set output frequency               = 50
      set time step                      = 0.005
      set adapt time step to respect CFL = true
      set max cfl                        = 1e5
      set adaptative time step scaling   = 1.1
      set stop tolerance                 = 1e-10
    end

The time step starts small, so that the asymmetry can develop, and then increases by 10% at every iteration. The simulation stops when the steady-state residual is lower than the ``stop tolerance``. This tolerance must be strict, because the recirculation zones evolve very slowly. The asymmetry is triggered by a small perturbation of the vertical velocity in the expanded section of the channel (i.e., :math:`x>L_{\mathrm{inlet}}`), set as initial condition:

.. code-block:: text

    subsection initial conditions
      set type = nodal
      subsection uvwp
        set Function expression = 0; if(x>0.08, 0.05*sin(pi*y/0.02), 0); 0
      end
    end

Physical Properties
~~~~~~~~~~~~~~~~~~~

As in Durst et al. (1993) [#durst1993]_, the Reynolds number is based on the maximum inlet velocity:

.. math::
    \mathrm{Re} = \frac{u_{\mathrm{max}} h}{\nu}

where :math:`\nu` is the kinematic viscosity. Considering that :math:`u_{\mathrm{max}} = 1` m/s, the kinematic viscosity is :math:`\nu = 1.42857 \times 10^{-4}\ \mathrm{m}^2/\mathrm{s}` for :math:`\textrm{Re} = 70`, and for :math:`\textrm{Re} = 610`, it is :math:`\nu = 1.6393 \times 10^{-5}\ \mathrm{m}^2/\mathrm{s}`. For :math:`\textrm{Re} = 70`, the physical properties are:

.. code-block:: text

    subsection physical properties
        set number of fluids = 1
        subsection fluid 0
            set kinematic viscosity = 1.42857e-4 # Re=u_max*h/nu
        end
    end

Mesh
~~~~

The mesh is composed of bilinear quadrilateral elements, and the problem geometry was taken from Durst et. al. (1993) [#durst1993]_. Since a fully developed profile is imposed at the inlet, the inlet channel only needs to be long enough for this profile not to be affected by the expansion.

.. code-block:: text

    subsection mesh
      set type      = gmsh
      set file name = ../two-dimensional-jet.msh
    end

For :math:`\textrm{Re} = 610`, the mesh is refined once before the simulation starts (``set initial refinement = 1``).

.. note::

  The mesh can be generated from the folder of the example using the following line:

  .. code-block:: text
    :class: copy-button

    gmsh -2 two-dimensional-jet.geo

Mesh Adaptation
~~~~~~~~~~~~~~~

The mesh adaptation algorithm is based on the Kelly error estimator applied on the velocity variable. For :math:`\textrm{Re} = 70` the corresponding parameter section looks as follows:

.. code-block:: text

    subsection mesh adaptation
      set variable             = velocity
      set type                 = adaptive 
      set error estimator      = kelly
      set fraction refinement  = 0.2
      set fraction coarsening  = 0
      set frequency            = 1
      set min refinement level = 0
      set max refinement level = 8
    end

In this case, the algorithm thoroughly discretizes the mesh around the expansion section, where the recirculation zones appear:

.. image:: image/mesh-adaptation-Re70.png

For :math:`\textrm{Re} = 610`, the mesh is adapted every 50 pseudo-time iterations, and the number of cells is limited by ``max number elements``:

.. code-block:: text

    subsection mesh adaptation
      set variable             = velocity
      set type                 = adaptive
      set error estimator      = kelly
      set fraction refinement  = 0.2
      set fraction coarsening  = 0
      set frequency            = 50
      set min refinement level = 0
      set max refinement level = 3
      set max number elements  = 150000
    end

The maximum refinement level is lower than for :math:`\textrm{Re} = 70` because the velocity is interpolated with quadratic elements for :math:`\textrm{Re} = 610` (see below): each cell then resolves the flow as finely as several linear cells would.

FEM
~~~

A linear interpolation is chosen for the velocity and pressure fields for :math:`\textrm{Re} = 70`:

.. code-block:: text

    subsection FEM
      set pressure degree = 1
      set velocity degree = 1
    end

For :math:`\textrm{Re} = 610`, a quadratic interpolation is used for the velocity (``set velocity degree = 2``) to resolve the thin shear layers of the jet.

Boundary Conditions
~~~~~~~~~~~~~~~~~~~

A parabolic velocity profile of maximum velocity :math:`u_{\mathrm{max}} = 1` m/s is prescribed on the inlet (ID 0), which spans :math:`0.005 \leq y \leq 0.015` m, and the outlet (ID 1) has an ``outlet`` boundary condition. The upper and lower walls (ID 2) have a no-slip Dirichlet boundary condition.

.. code-block:: text

    subsection boundary conditions
      set number = 3
      subsection bc 0
        set id   = 0
        set type = function
        subsection u
          set Function expression = 4*(y-0.005)*(0.015-y)/(0.01^2)
        end
        subsection v
          set Function expression = 0
        end
        subsection w
          set Function expression = 0
        end
      end
      subsection bc 1
        set id   = 1
        set type = outlet
      end
      subsection bc 2
        set id   = 2
        set type = noslip
      end
    end

Non-linear Solver
~~~~~~~~~~~~~~~~~

The default ``newton`` non-linear solver is herein adopted: 

.. code-block:: text

    subsection non-linear solver
      subsection fluid dynamics
        set verbosity = verbose
        set tolerance = 1e-6
      end
    end

Whilst the tolerance is kept at ``1e-6`` for :math:`\textrm{Re} = 70`, it is decreased to ``1e-11`` for :math:`\textrm{Re} = 610`, below the ``stop tolerance``.

Linear Solver
~~~~~~~~~~~~~

A GMRES iterative solver with AMG preconditioner is used:

.. code-block:: text

    subsection linear solver
      subsection fluid dynamics
        set verbosity                             = verbose
        set method                                = gmres
        set max iters                             = 500
        set max krylov vectors                    = 500
        set relative residual                     = 1e-3
        set minimum residual                      = 1e-7
        set preconditioner                        = amg
        set amg preconditioner ilu fill           = 0
      end
    end

The only parameter changed between the low- and high-Reynolds number simulations is the minimum residual, which is changed to ``1e-13`` for :math:`\textrm{Re} = 610`.

-----------------------
Running the Simulations
-----------------------

Assuming that the ``lethe-fluid`` executable is within your path, the simulation can be launched by typing

.. code-block:: text
  :class: copy-button

  mpirun -np j lethe-fluid Reynolds70-jet.prm

where ``j`` is the number of processes for parallel computation. For the case where :math:`\textrm{Re} = 610`, the parameter file should be named ``Reynolds610-jet.prm`` instead. 
Using 16 cores, the :math:`\textrm{Re} = 70` simulation takes less than a minute, and the :math:`\textrm{Re} = 610` simulation takes approximately 11 minutes.

----------------------
Results and Discussion
----------------------

:math:`\mathrm{Re}=70`
~~~~~~~~~~~~~~~~~~~~~~~

After successfully running the simulation, the file ``sudden-expansion-flow-output.pvd`` can be opened with Paraview. The velocity magnitude and the streamlines downstream of the expansion can also be plotted with ``python3 streamlines.py -Re 70`` (or ``-Re 610``):

.. image:: image/streamlines-Re70.png

It is noticeable that two recirculation zones appear right after the channel expansion, and the flow is still symmetric. Using the data presented by Durst et. al. (1993) [#durst1993]_, the velocity profile can be compared with previous numerical and experimental data by running the following Python script:

.. code-block:: text
  :class: copy-button

  python3 velocity_profiles.py -Re 70

in which the flag ``-Re`` indicates the Reynolds number. The figures we obtain are:

.. image:: image/Reynolds70-0.png
    :width: 400

.. image:: image/Reynolds70-1.png
    :width: 400

.. image:: image/Reynolds70-2.png
    :width: 400

.. image:: image/Reynolds70-3.png
    :width: 400

The first plot at :math:`x/H = -1` shows the Poiseuille flow before the channel expansion. Lethe agrees well with Durst et al. at :math:`x/H = -1` and :math:`x/H = 14`. At :math:`x/H = 3.6` and :math:`x/H = 5`, the shapes of the profiles agree, but their maximum velocity does not: in Durst et al. (1993) [#durst1993]_, it increases from :math:`x/H = 3.6` to :math:`x/H = 5`, whereas it can only decrease downstream of the expansion. Their profiles match the ones of Lethe at :math:`x/H \approx 4.8` and :math:`x/H \approx 4`, respectively, which suggests that the positions of these two profiles are inconsistent in the reference, and possibly swapped.

At :math:`x = L_{\mathrm{outlet}}` the velocity distribution is compared with analytical data, and a great agreement is found:

.. image:: image/Reynolds70-poiseuille.png
    :align: center
    :width: 500

:math:`\mathrm{Re}=610`
~~~~~~~~~~~~~~~~~~~~~~~

At :math:`\textrm{Re} = 610`, the steady-state flow is asymmetric: the jet attaches to one of the walls, and the upper and lower recirculation zones at the beginning of the expanded section (:math:`x = L_{\mathrm{inlet}}`) are uneven. A third recirculation zone appears further downstream:

.. image:: image/streamlines-Re610.png

The wall to which the jet attaches depends on the initial perturbation, so the post-processing script mirrors the profiles when this brings them closer to the results of Durst et al. (1993) [#durst1993]_. The velocity profiles at different cross-sections can be visualized using the following command:

.. code-block:: text
  :class: copy-button

  python3 velocity_profiles.py -Re 610

The profiles at :math:`x/H = 3.5`, :math:`5`, :math:`14`, :math:`29`, :math:`44` and :math:`60` are:

.. list-table::

    * - .. image:: image/Reynolds610-1.png
           :width: 300
      - .. image:: image/Reynolds610-2.png
           :width: 300
    * - .. image:: image/Reynolds610-3.png
           :width: 300
      - .. image:: image/Reynolds610-5.png
           :width: 300
    * - .. image:: image/Reynolds610-6.png
           :width: 300
      - .. image:: image/Reynolds610-7.png
           :width: 300

Lethe agrees well with the numerical results of Durst et al. (1993) [#durst1993]_ at all the cross-sections. The largest deviation from the experimental measurements occurs at :math:`x/H = 29`, where Durst et al. (1993) [#durst1993]_ also report their largest deviation and question the two-dimensionality of the flow.

Similarly to the low-Reynolds number case, the outlet velocity profile is compared to the analytical Poiseuille flow solution, and a great agreement is obtained:

.. image:: image/Reynolds610-poiseuille.png
    :align: center
    :width: 500

---------------------------
Possibilities for Extension
---------------------------

- **Run the simulation with different Reynolds numbers**: the sudden-expansion flow allows symmetric flow only up to a certain value of :math:`\textrm{Re}`, after which a bifurcation happens and asymmetric detachment appears. It can be interesting to change :math:`\textrm{Re}` values to find the symmetric/asymmetric flow range.
- **Simulate a three-dimensional case**: asymmetric effects can be even more pronounced once a three-dimensional flow is simulated and cross-sectional effects are taken into account. 

----------
References
----------
.. [#durst1993] \F. Durst, J. C. F. Pereira, C. Tropea. "The plane symmetric sudden-expansion flow at low Reynolds numbers", *J. Fluid Mech.*, vol. 248, pp. 567-581, Mar. 1993, doi: `10.1017/S0022112093000916 <https://doi.org/10.1017/S0022112093000916>`_\.