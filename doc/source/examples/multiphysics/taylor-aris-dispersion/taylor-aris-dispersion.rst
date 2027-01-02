======================
Taylor-Aris Dispersion
======================

This example couples the fluid dynamics with the transport of a passive tracer. It reproduces the dispersion of a slug of tracer in a laminar channel flow, for which there is an exact solution, and compares the continuous (CG) and discontinuous (DG) Galerkin formulations of the tracer.


--------
Features
--------

- Solver: ``lethe-fluid-matrix-free`` (with Q2-Q2 elements)
- Transient problem
- Tracer physics, with the CG and DG formulations
- Exact solution and mesh refinement study


--------------------------
Files Used in This Example
--------------------------

All files mentioned below are located in the example's folder (``examples/multiphysics/taylor-aris-dispersion``).

- Bash script to launch the mesh refinement study: ``run-mesh-refinement.sh``
- Parameter file with the CG formulation: ``taylor-aris-dispersion-cg.prm``
- Parameter file with the DG formulation: ``taylor-aris-dispersion-dg.prm``
- Postprocessing Python script: ``taylor-aris-dispersion-postprocessing.py``


-----------------------
Description of the Case
-----------------------

A slug of tracer is released in a fully developed flow between two parallel plates, located at :math:`y = \pm h`. With :math:`U` the mean velocity, the velocity is

.. math::
  u(y) = \frac{3}{2} U \left( 1 - \frac{y^2}{h^2} \right)

The fluid carries the tracer faster at the center of the channel than near the walls, which stretches the slug. The transverse diffusion mixes the tracer over the height of the channel and opposes this stretching. Taylor [#taylor1953]_ and Aris [#aris1956]_ showed, for a circular tube, that the combination of both effects is equivalent at long times to a diffusion along the flow with a much larger diffusivity.

In the frame that moves at the velocity :math:`U`, the deviation :math:`C'` from the height-averaged concentration :math:`\overline{C}` obeys :math:`D \, \partial_y^2 C' = (u - U) \, \partial_x \overline{C}` at long times. The solution for :math:`C'` with impermeable walls gives the flux :math:`\overline{(u - U) C'}`, and the effective diffusivity of the channel:

.. math::
  D_\text{eff} = D \left( 1 + \frac{2}{105} \mathrm{Pe}^2 \right), \qquad \mathrm{Pe} = \frac{U h}{D}

The slug then tends to a Gaussian that moves at the velocity :math:`U`. If the slug is initially uniform over the height, with a variance :math:`\sigma_0^2`, its variance is known exactly at all times:

.. math::
  \sigma^2(t) = \sigma_0^2 + 2 D_\text{eff} t - \frac{36 \, \mathrm{Pe}^2 h^2}{\pi^8} \sum_{n=1}^{\infty} \frac{1}{n^8} \left[ 1 - \exp \left( - \frac{n^2 \pi^2 D t}{h^2} \right) \right]

We use :math:`h = 1`, :math:`U = 1` and :math:`D = 0.02`. The Péclet number is then :math:`\mathrm{Pe} = 50` and :math:`D_\text{eff} = 0.972`, which is 49 times the diffusivity of the tracer. The simulation lasts :math:`t = 30`, which is six times the characteristic time of the transverse diffusion, :math:`h^2 / (\pi^2 D) = 5.1`.


--------------
Parameter File
--------------

The two parameter files only differ by the formulation of the tracer and the output folder.

FEM
~~~

The velocity, the pressure and the tracer are interpolated with second-order polynomials. The DG formulation is enabled with ``tracer uses dg``.

.. code-block:: text

    subsection FEM
      set velocity degree = 2
      set pressure degree = 2
      set tracer degree   = 2
      set tracer uses dg  = true
    end

Both formulations solve the same equation, but the CG formulation adds two stabilization terms to it. One of them is the DCDD shock-capturing scheme, which is always active and adds a diffusion that depends on the gradient of the concentration and on the size of the cells (see the :doc:`theory guide of the tracer <../../../theory/multiphysics/passive_tracer/passive_tracer_equations>`).

Mesh
~~~~

The channel has a length of :math:`70h`, so that the slug stays far from the inlet and the outlet. With ``initial refinement = 3``, the cells are squares with a side of :math:`0.25h`.

.. code-block:: text

    subsection mesh
      set type               = dealii
      set grid type          = subdivided_hyper_rectangle
      set grid arguments     = 35, 1 : 0, -1 : 70, 1 : true
      set initial refinement = 3
    end

Initial Conditions
~~~~~~~~~~~~~~~~~~

The flow is initially at its steady state, with a linear pressure that balances the viscous stress (the kinematic viscosity is 1). The slug is a Gaussian centered at :math:`x_0 = 5`, with :math:`\sigma_0 = 1`.

.. code-block:: text

    subsection initial conditions
      set type = nodal
      subsection uvwp
        set Function expression = 1.5*(1-y*y); 0; 3*(70-x)
      end
      subsection tracer
        set Function expression = exp(-(x-5)^2/2)
      end
    end

Boundary Conditions
~~~~~~~~~~~~~~~~~~~

The velocity profile is imposed at the inlet (``id = 0``). The fluid leaves the channel at the outlet (``id = 1``) and does not slip on the walls (``id = 2`` and ``id = 3``). For the tracer, the concentration is zero at the inlet, and the ``none`` condition makes the walls impermeable.

.. code-block:: text

    subsection boundary conditions tracer
      set number = 4
      subsection bc 0
        set id   = 0
        set type = dirichlet
        subsection dirichlet
          set Function expression = 0
        end
      end
      subsection bc 1
        set id   = 1
        set type = outlet
      end
      subsection bc 2
        set id   = 2
        set type = none
      end
      subsection bc 3
        set id   = 3
        set type = none
      end
    end


----------------------
Running the Simulation
----------------------

Assuming that the ``lethe-fluid-matrix-free`` executable is within your path, the simulation with the DG formulation can be launched on 4 cores with:

.. code-block:: text
  :class: copy-button

  mpirun -np 4 lethe-fluid-matrix-free taylor-aris-dispersion-dg.prm

The following script launches the simulations with both formulations on three meshes, with an ``initial refinement`` of 2, 3 and 4. It takes about 4 minutes on 4 cores of a laptop:

.. code-block:: text
  :class: copy-button

  ./run-mesh-refinement.sh 4

The results of all the simulations are then post-processed with:

.. code-block:: text
  :class: copy-button

  python3 taylor-aris-dispersion-postprocessing.py

The script requires the ``matplotlib``, ``numpy`` and ``pyvista`` packages.


----------------------
Results and Discussion
----------------------

The following figure shows the concentration, divided by its maximum, obtained with the DG formulation on the finest mesh. The vertical direction is stretched. The flow first deforms the slug into a parabola, then the transverse diffusion progressively makes the concentration uniform over the height.

.. image:: images/taylor-aris-dispersion-field.png
    :alt: Concentration in the channel at four times
    :width: 800
    :align: center

The height-averaged concentration, here with ``initial refinement = 3``, approaches the Gaussian of variance :math:`\sigma^2(t)`. The Gaussian is only the limit at long times: the slug is still asymmetric at :math:`t = 30`, and the difference with the Gaussian is not a numerical error.

.. image:: images/taylor-aris-dispersion-profiles.png
    :alt: Height-averaged concentration at three times, with the CG and DG formulations
    :width: 900
    :align: center

The variance, which is known exactly at all times, is thus a better measure of the accuracy. The left panel of the following figure shows the variance on the coarsest mesh, and the right panel shows its relative error at :math:`t = 30` on the three meshes, with :math:`\Delta x` the size of the cells.

.. image:: images/taylor-aris-dispersion-variance.png
    :alt: Variance as a function of time, and its error as a function of the cell size
    :width: 900
    :align: center

.. list-table::
   :header-rows: 1
   :align: center

   * - :math:`\Delta x / h`
     - Tracer DoFs (CG)
     - Tracer DoFs (DG)
     - Error on :math:`\sigma^2` (CG)
     - Error on :math:`\sigma^2` (DG)
   * - 0.5
     - 2 529
     - 5 040
     - -17.9 %
     - -0.83 %
   * - 0.25
     - 9 537
     - 20 160
     - -3.5 %
     - -0.043 %
   * - 0.125
     - 36 993
     - 80 640
     - -0.49 %
     - -0.0007 %

Both formulations converge to the exact solution, but the CG formulation underestimates the dispersion. The DCDD scheme adds diffusion mostly in the direction normal to the flow. This helps the transverse mixing, which reduces the stretching of the slug by the flow. The added diffusion vanishes as the mesh is refined. The DG formulation does not need it: on the coarsest mesh, it is more accurate than the CG formulation on the intermediate mesh, with about half the degrees of freedom.

.. note::
  The DCDD scheme prevents oscillations near sharp concentration fronts. There are none in this example, because the initial slug is smooth.


---------------------------
Possibilities for Extension
---------------------------

- **Change the Péclet number**: the effective diffusivity increases with :math:`\mathrm{Pe}^2`. The length of the channel and the duration of the simulation must be adapted.
- **Simulate the circular tube** of Taylor and Aris, for which :math:`D_\text{eff} = D \left( 1 + \mathrm{Pe}^2 / 48 \right)`, with :math:`\mathrm{Pe}` based on the radius of the tube.
- **Measure the residence time distribution**: enable ``calculate tracer flow rate`` and let the slug leave the channel.


----------
References
----------

.. [#taylor1953] \G. I. Taylor, “Dispersion of soluble matter in solvent flowing slowly through a tube,” *Proc. R. Soc. Lond. A*, vol. 219, no. 1137, pp. 186–203, Aug. 1953, doi: `10.1098/rspa.1953.0139 <https://doi.org/10.1098/rspa.1953.0139>`_\.

.. [#aris1956] \R. Aris, “On the dispersion of a solute in a fluid flowing through a tube,” *Proc. R. Soc. Lond. A*, vol. 235, no. 1200, pp. 67–77, Apr. 1956, doi: `10.1098/rspa.1956.0065 <https://doi.org/10.1098/rspa.1956.0065>`_\.
