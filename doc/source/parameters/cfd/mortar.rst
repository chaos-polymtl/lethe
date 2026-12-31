======
Mortar
======

The mortar section is used when simulating rotor-stator geometries, in which the rotor mesh is attached to the stator by mortar elements. 

.. code-block:: text

  subsection mortar
    set enable          = true
    set interface type  = circular 
    subsection mesh
      set type                   = dealii
      set grid type              = subdivided_hyper_rectangle
      set grid arguments         = 1,1,1 : -1,-1,-1 : 1,1,1 : true
      set initial refinement     = 0
    end
    set rotor boundary id         = 4
    set stator boundary id        = 2
    set center of rotation        = 0, 0
    set rotation axis direction   = 2
    subsection rotor rotation angle
      set Function expression = 0
    end
    subsection rotor angular velocity
      set Function expression = 0
    end
    set penalty factor      = 1.0
    set oversampling factor = 2
    set radius tolerance    = 1e-8
    set cell weight         = 1000
    set verbosity           = quiet
  end

* The available options for the mortar ``interface type`` are ``circular`` and ``linear``.

.. warning::
  The ``linear`` interface type supports only two-dimensional problems. It assumes that the domain is rectangular, and that the mortar interface is parallel to the y axis.

* The mesh parameters in the :doc:`../cfd/mesh` subsection refer to the stator domain. The ``mesh`` subsection herein mentioned contains the parameters of the rotor domain; nonetheless, the input format is the same as in :doc:`../cfd/mesh`. The rotor and the stator meshes must be of the same ``type``, which may be ``dealii``, ``gmsh`` or ``lethe``. The :ref:`Rushton Mixer <rushton-mixer>` grid is the built-in ``lethe`` grid designed for this purpose: it generates the rotor and the stator parts of a stirred tank from a single set of dimensions.

.. note::
  The initial number of cells at the rotor-stator interface has to be the same; the simulation will be aborted if that is not respected. This restriction will be automatically constrained throughout the simulation if the mesh is refined.
 
* The ``rotor boundary id`` and ``stator boundary id`` refer to the boundary index at the rotor-stator interface.

.. warning::
  In ``dealii`` meshes the boundary IDs are automatically assigned to the geometries using the deal.II `colorization <https://www.dealii.org/current/doxygen/deal.II/DEALGlossary.html#GlossColorization>`_ function, and thus the rotor/stator IDs might be duplicated. The same applies to ``lethe`` meshes, whose boundary IDs are assigned by the grid generator.
  To circumvent this, the rotor boundary IDs are shifted. The ``rotor boundary id`` entry refers to the shifted ID number, which is the ID of the rotor mesh plus the largest stator boundary ID plus one.

* The ``center of rotation`` is the reference point for the prescribed rotation at the rotor domain.

* The ``rotation axis direction`` is the direction of the rotation axis given by 0, 1, or 2, corresponding to the x, y, or z axis respectively. In 2D, this parameter is ignored and the rotation is always about the z axis.

* The ``rotor rotation angle`` subsection allows the imposition of a constant or time-dependent rotation angle for the rotor.

* The ``rotor angular velocity`` subsection allows the imposition of a constant or time-dependent angular velocity for the rotor.

.. warning::
  The ``rotor angular velocity`` expression needs to correspond to the time derivative of the ``rotor rotation angle``.

* The ``penalty factor`` is used for the weak imposition of the mortar coupling at the interface. This parameter is akin to the symmetric interior penalty factor in SIPG (Symmetric Interior penalty Galerkin Method) [#larson2013]_.

* The ``oversampling factor`` is used to increase the number of quadrature points. This feature is used to better approximate the weak imposition of the interface coupling.

* When computing the rotor-stator interface radius, the radial distance of every node at both rotor and stator boundaries to the ``center of rotation`` is computed, and the following check is performed:

.. math::
   |r_{max} - r_{min}| < tol

where :math:`r_{max}`, :math:`r_{min}` are the maximum and minimum values obtained, respectively, and  :math:`tol` is the prescribed ``radius tolerance`` parameter.

.. note::
  The default value for ``radius tolerance`` is :math:`10^{-8}`, which should cover the precision range of deal.II-generated grids. The tolerance might need to be increased for some ``gmsh`` mesh type cases or for large simulations running in multiple cores, when the above verification fails even if the mesh discretization is coherent.

* The ``cell weight`` allows the imposition of a higher cell weight for the cells located at the mortar interface, which is then accounted for in the workload balancing between processors. The default value of ``1000`` assumes that mortar cells have the same weight as other cells.

* When enabling ``verbosity`` (``set verbosity = verbose``), the rotor rotation information is printed at every iteration. The option ``extra_verbose`` also prints the workload imbalance of mortar cells. We consider that an ideal work imbalance is given by:

.. math::
  \text{ideal} = \dfrac{\sum_i^{n_{proc}} cells_{(i)}}{n_{proc}}

where :math:`n_{proc}` is the total number of processes and :math:`cells_{(i)}` is the number of cells at each process :math:`i`. The actual workload imbalance is given by the ratio between the maximum number of cells in a processor, :math:`cells_{(max)}`, and the ideal workload:

.. math::
  \text{workload} = \dfrac{cells_{(max)}}{\text{ideal}}

Ideally, this parallel distribution imbalance is equal to 1; values greater than 1 indicate a slowdown compared to a perfectly distributed scenario in which all processes would contain the same number of mortar cells.

.. seealso::
  The workload imbalance computation used here follows the same idea as the deal.II ``workload_imbalance()`` function used in the `geometric multigrid setup <https://dealii.org/current/doxygen/deal.II/namespaceMGTools.html>`_, enabled in the :doc:`../cfd/linear_solver_control` when ``set preconditioner = gcmg`` and ``set mg verbosity = extra_verbose``.

Reference
---------
.. [#larson2013] \M. G. Larson, F. Bengzon. *The Finite Element Method: Theory, Implementation, and Applications*, vol. 10. Springer Berlin, Heidelberg, 2013. 
