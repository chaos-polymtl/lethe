#####################
Compatibility Matrix
#####################

Lethe has several fluid dynamics applications (see :doc:`applications`) and
many features: auxiliary physics, time integrators, boundary conditions and
numerical options. Not every application supports every feature. This page
gives, for each application and each feature, what is known about the
combination.

Each cell uses one of four states:

.. list-table::
   :header-rows: 1
   :widths: 10 90

   * - State
     - Meaning
   * - ✅
     - Supported, and covered by at least one test of the application in
       ``applications_tests/``.
   * - 🟡
     - Supported by the code (the application contains or inherits the
       implementation), but no test of this application covers it. Use it with
       care and check your results.
   * - ❌
     - Refused: the application stops with an error message when the feature
       is requested.
   * - ❓
     - Unknown: the feature is neither tested nor refused by this application,
       and the code does not show that it is handled. The simulation may run
       and still ignore the feature. Avoid these combinations, or verify them
       carefully.

The columns are the fluid dynamics applications:

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Column
     - Application
   * - fluid
     - ``lethe-fluid``
   * - fluid-mf
     - ``lethe-fluid-matrix-free``
   * - block
     - ``lethe-fluid-block``
   * - nitsche
     - ``lethe-fluid-nitsche``
   * - sharp
     - ``lethe-fluid-sharp``
   * - vans
     - ``lethe-fluid-vans``
   * - vans-mf
     - ``lethe-fluid-vans-matrix-free``
   * - particles
     - ``lethe-fluid-particles``
   * - particles-mf
     - ``lethe-fluid-particles-matrix-free``

The DEM applications (``lethe-particles`` and ``lethe-particles-ray-tracing``)
do not solve the fluid and are not covered by this page.

.. note::
  This page was produced by auditing the source code and the application tests.
  A ✅ means that a test exercises the combination, not that every sub-option
  of the feature is supported. If you find a cell that is wrong, please open an
  issue or a pull request.


Auxiliary Physics
-----------------

The auxiliary physics are enabled in the ``multiphysics`` subsection (see
:doc:`parameters/cfd/multiphysics`).

.. list-table::
   :header-rows: 1
   :stub-columns: 1

   * - Physics
     - fluid
     - fluid-mf
     - block
     - nitsche
     - sharp
     - vans
     - vans-mf
     - particles
     - particles-mf
   * - Heat transfer
     - ✅
     - ✅
     - ✅
     - ✅
     - ❓
     - ❌
     - ❌
     - ❌
     - ❌
   * - Thermal buoyancy force
     - ✅
     - 🟡
     - 🟡
     - 🟡
     - ❓
     - ❌
     - ❌
     - ❌
     - ❌
   * - Tracer
     - ✅
     - ✅
     - 🟡
     - 🟡
     - ✅
     - ❌
     - ❌
     - ❌
     - ❌
   * - Conservative level set (CLS)
     - ✅
     - ❓
     - 🟡
     - 🟡
     - 🟡
     - ❌
     - ❌
     - ❌
     - ❌
   * - Cahn-Hilliard
     - ✅
     - ❓
     - ❓
     - 🟡
     - ❓
     - ❌
     - ❌
     - ❌
     - ❌
   * - Time-harmonic Maxwell (electromagnetics)
     - ✅
     - 🟡
     - 🟡
     - 🟡
     - ❓
     - ✅
     - 🟡
     - 🟡
     - 🟡
   * - QMOM (requires QMOMKit)
     - ✅
     - 🟡
     - 🟡
     - 🟡
     - ❓
     - ❌
     - ❌
     - ❌
     - ❌
   * - Continuum solid dynamics
     - ❌
     - ❌
     - ❌
     - ❌
     - ❌
     - ❓
     - ❓
     - ❓
     - ❓


Time Integration
----------------

The time integrator is chosen with the ``method`` parameter of the
``simulation control`` subsection (see :doc:`parameters/cfd/simulation_control`).

.. list-table::
   :header-rows: 1
   :stub-columns: 1

   * - Method
     - fluid
     - fluid-mf
     - block
     - nitsche
     - sharp
     - vans
     - vans-mf
     - particles
     - particles-mf
   * - ``steady``
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - ❌
     - ❓
   * - ``bdf1``, ``bdf2``, ``bdf3``
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
   * - ``sdirk22``, ``sdirk33``, ``sdirk45``
     - ✅
     - ✅
     - ❌
     - ❓
     - ❌
     - ❌
     - ❌
     - ❌
     - ❌


Boundary Conditions
-------------------

These are the fluid dynamics boundary condition types (see
:doc:`parameters/cfd/boundary_conditions_cfd`).

.. list-table::
   :header-rows: 1
   :stub-columns: 1

   * - Type
     - fluid
     - fluid-mf
     - block
     - nitsche
     - sharp
     - vans
     - vans-mf
     - particles
     - particles-mf
   * - ``noslip``
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - 🟡
   * - ``slip``
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
   * - ``function``
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - 🟡
   * - ``periodic``
     - ✅
     - ✅
     - ✅
     - ❓
     - ✅
     - ❓
     - ❓
     - ✅
     - ❓
   * - ``function_weak``
     - ✅
     - ✅
     - ❌
     - 🟡
     - ✅
     - ✅
     - ❓
     - 🟡
     - ❓
   * - ``partial_slip``
     - ✅
     - ❌
     - ❌
     - 🟡
     - 🟡
     - 🟡
     - ❌
     - 🟡
     - ❌
   * - ``pressure``
     - ✅
     - ✅
     - ❌
     - 🟡
     - 🟡
     - 🟡
     - ❓
     - 🟡
     - ❓
   * - ``outlet``
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - ❓
   * - ``neumann_traction``
     - ✅
     - ✅
     - ❓
     - 🟡
     - ❓
     - ❓
     - ❓
     - ❓
     - ❓


Other Features
--------------

.. list-table::
   :header-rows: 1
   :stub-columns: 1

   * - Feature
     - fluid
     - fluid-mf
     - block
     - nitsche
     - sharp
     - vans
     - vans-mf
     - particles
     - particles-mf
   * - Arbitrary Lagrangian-Eulerian (ALE)
     - ✅
     - 🟡
     - ❓
     - 🟡
     - ❓
     - ❓
     - ❓
     - ❓
     - ❓
   * - Mortar method
     - ✅
     - ✅
     - ❓
     - ❓
     - ❓
     - ❓
     - 🟡
     - ❓
     - ❓
   * - Single rotating frame (SRF)
     - ✅
     - ❓
     - 🟡
     - 🟡
     - 🟡
     - ❓
     - ❓
     - ❓
     - ❓
   * - Mesh adaptation
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - ✅
     - ❌
     - ❌
   * - Restart
     - ✅
     - ✅
     - ❓
     - ✅
     - ✅
     - 🟡
     - 🟡
     - ✅
     - ✅
   * - Simplex meshes
     - ✅
     - ❓
     - ❓
     - ✅
     - ❓
     - 🟡
     - ❌
     - ❓
     - ❌
   * - Non-Newtonian rheology
     - ✅
     - ✅
     - ✅
     - 🟡
     - ✅
     - ❓
     - ❓
     - ❓
     - ❓
   * - Different velocity and pressure degrees
     - ✅
     - ❌
     - ✅
     - ✅
     - ❓
     - ❓
     - ❌
     - ❓
     - ❌
