===========================
Unresolved CFD-DEM
===========================

Unresolved CFD-DEM is a technique with high potential for designing and analyzing multiphase flows involving particles and fluid. Some examples of these systems are fluidized beds, stirred-tanks, and flocculation processes. In this approach, we apply Newton's second law of motion to each particle individually such that their movement is described at a micro-scale (as in DEM simulations). On the other hand, the fluid is represented at a meso-scale by a mesh of cells, to which we apply the Volume-Averaged Navier-Stokes (VANS) equations.

The micro-meso scale approach allows for particle-fluid simulations involving large numbers of particles, with reasonable computational cost and highly detailed results (in both time and space). As a counterpart, the interchanged momentum between phases needs to be modeled, i.e., it is not obtained straightforwardly from the application of a no-slip boundary condition at the interface between the fluid and the particles. The following image represents the micro-meso scale approach applied in unresolved CFD-DEM simulations, where the rectangles represent the mesh of the geometry and the gray spots represent the particles.

.. image:: images/schematic_unresolve_cfd-dem.png
    :alt: Schematic represantion of micro-meso scale approach in unresolved CFD-DEM
    :align: center
    :name: geometry
    :scale: 40

In this guide, we summarize the theory behind Unresolved CFD-DEM. For further details, we refer the reader to the articles by Bérard *et al.* [#berard2020]_, and Zhou *et al.* [#zhou2010]_.

Particles
----------

Applying Newton's second law and Euler's law of angular motion on the particle :math:`i` surrounded by fluid :math:`f`, we find:

.. math::
    m_i \frac{\mathrm{d}\mathbf{v}_i}{\mathrm{d}t} = \mathbf{F}_{\mathrm{fp},i} + \mathbf{F}_{\mathbf{g},i} + \sum_{j} \left( \mathbf{F}_{\mathrm{c},ij} + \mathbf{F}_{\mathrm{nc},ij} \right) \\
    I_i \frac{\mathrm{d}\mathbf{\omega}_i}{\mathrm{d}t} = \mathbf{M}_{\mathrm{fp},i} + \sum_{j}\left ( \mathbf{M}_{\mathrm{c},ij} + \mathbf{M}_{\mathrm{r},ij} \right )

where:

* :math:`m_i` is the mass of the particle :math:`i`;
* :math:`\mathbf{v}_i` is the velocity of the particle :math:`i`;
* :math:`\mathbf{F}_{\mathrm{fp},i}` is the force exerted by the surrounding fluid over particle :math:`i`. Here, the subscript :math:`\mathrm{fp}` indicates the force exerted by the fluid on the particles;
* :math:`\mathbf{F}_{\mathbf{g},i}` is the gravitational force;
* :math:`\mathbf{F}_{\mathrm{c},ij}` are the contact forces (normal and tangential) between particles :math:`i` and :math:`j` (detailed in the DEM section of this guide);
* :math:`\mathbf{F}_{\mathrm{nc},ij}` are the non-contact forces between particles :math:`i` and :math:`j`, such as cohesive and lubrication forces [#nitsche1994]_;
* :math:`I_i` is the moment of inertia;
* :math:`\mathbf{\omega}_i` is the angular velocity;
* :math:`\mathbf{M}_{\mathrm{fp},i}` is the torque exerted by the surrounding fluid over the particle :math:`i`.
* :math:`\mathbf{M}_{\mathrm{c},ij}` is the contact torque between particles :math:`i` and :math:`j`. Since only spherical particles are currently supported the unresolved CFD-DEM implementation of Lethe, this torque is only due to tangential forces;
* :math:`\mathbf{M}_{\mathrm{r},ij}` is the rolling friction between particles :math:`i` and :math:`j`;

The momentum transfer between phases, :math:`\mathbf{F}_{\mathrm{fp},i}`, can be written as:

.. math::
    \mathbf{F}_{\mathrm{fp},i} = \mathbf{F}_{\nabla p,i} + \mathbf{F}_{\nabla \cdot \mathbf{\tau},i} + \mathbf{F}_{\mathrm{d},i} + \mathbf{F}_{\mathrm{Ar},i} + \mathbf{F}_{\mathrm{S},i} + \mathbf{F}_{\mathrm{M},i} + \mathbf{F}''_{i}

where:

* :math:`\mathbf{F}_{\nabla p,i}` is the force due to the pressure gradient;
* :math:`\mathbf{F}_{\nabla \cdot \tau,i}` is the force due to the shear stress;
* :math:`\mathbf{F}_{\mathrm{d},i}` is the drag force;
* :math:`\mathbf{F}_{\mathrm{Ar},i}` is the buoyancy (Archimedes) force;
* :math:`\mathbf{F}_{\mathrm{S},i}` is the Saffman lift force;
* :math:`\mathbf{F}_{\mathrm{M},i}` is the Magnus lift force;
* :math:`\mathbf{F}''_{i}` are the remaining forces, such as virtual mass, Basset, etc., which are not currently implemented in Lethe.

.. note::
    Since the pressure in Lethe does not account for the hydrostatic pressure, i.e., the gravity term is not taken into account in the Navier-Stokes equations (see :doc:`../../multiphysics/fluid_dynamics/navier-stokes`), :math:`\mathbf{F}_{\nabla p,i}` is computed from the reduced pressure :math:`p^*` and we explicitly insert the buoyancy :math:`\mathbf{F}_{\mathrm{Ar},i} = -\rho_f V_{\mathrm{p},i} \mathbf{g}` in :math:`\mathbf{F}_{\mathrm{fp},i}`. Its reaction is not applied to the fluid, because the hydrostatic reduction already accounts for it. In Model A, :math:`\mathbf{F}_{\nabla p,i} + \mathbf{F}_{\mathrm{Ar},i}` is the full pressure gradient force, which is excluded from :math:`\mathbf{f}_{\mathrm{pf},\mathrm{A}}`. In Model B, the reaction :math:`-\sum_i k_r \mathbf{F}_{\mathrm{Ar},i} = (1-\varepsilon_f) \rho_f \mathbf{g}` exactly cancels the term :math:`-(1-\varepsilon_f) \rho_f \mathbf{g}` left by the hydrostatic reduction of :math:`-\nabla p^{\mathrm{phys}} + \varepsilon_f \rho_f \mathbf{g}`.

In unresolved CFD-DEM, the drag force is calculated using correlations (frequently called drag models). The drag models implemented in Lethe are described in the `unresolved CFD-DEM parameters guide <../../../parameters/unresolved-cfd-dem/cfd-dem>`_.

Volume-Averaged Navier-Stokes
------------------------------

Since we represent the fluid at a meso-scale, the quantities calculated for the cells are filtered. Additionally, variations in time and space of the volume occupied by the fluid are accounted for by the void fraction (or porosity). The resulting equations are the Volumed-Averaged Navier-Stokes (VANS) equations, which are solved to obtain the velocity and the pressure of the continuous fluid phase. In Lethe, the VANS equations are presented in two different formulations, so-called Model A (or Set II) and Model B (or Set I) `[2] <https://doi.org/10.1017/S002211201000306X>`_.

The VANS equations can be derived by averaging the continuity and momentum conservation equations using a weighting function. This approach was developed by Anderson and Jackson [#Anderson1967]_ and is briefly presented here. In this approach, any weighting function :math:`k_r(\lVert \mathbf{x} \rVert)` may be chosen, provided that it satisfies a set of conditions, including :math:`k_r(\lVert \mathbf{x} \rVert) > 0, \: \forall \mathbf{x}`, and :math:`\int_{\Omega} k_r(\lVert \mathbf{x} \rVert)\,\mathrm{d}\mathbf{x} = 1`, where :math:`\Omega` refers to the whole domain.

Using this function, local mean values of any fluid- or solid-phase property, :math:`\bar{a}(\mathbf{x},t)` and :math:`\bar{b}(\mathbf{x},t)`, respectively, can be defined at a scale larger than the particle diameter yet smaller than the macroscopic length scale of the problem, as per the following:

.. math::
    :label: eq:average_definition

        \begin{align}
            \varepsilon_f(\mathbf{x},t) \bar{a}(\mathbf{x},t) &= \int_{\Omega_f} a(\mathbf{y},t) k_r \left (\lVert \mathbf{x} - \mathbf{y} \rVert \right ) \mathrm{d}\mathbf{y} \\
            \left[1-\varepsilon_f(\mathbf{x},t)\right] \bar{b}(\mathbf{x},t) &= \int_{\Omega_s} b(\mathbf{y},t) k_r \left (\lVert \mathbf{x} - \mathbf{y} \rVert \right ) \mathrm{d}\mathbf{y} \approx \sum_{i} V_{\mathrm{p},i} \bar{b}_i(t)k_r(\lVert \mathbf{x}-\mathbf{x_i} \rVert)
        \end{align}

where :math:`\varepsilon_f(\mathbf{x},t)` is the void fraction at position :math:`\mathbf{x}` and time :math:`t`, the subscripts :math:`f` and :math:`s` denote the fluid and solid, respectively, and :math:`a` and :math:`b` are the point values of the corresponding properties. The index :math:`i` in the summation denotes again each particle in the system, with volume :math:`V_{\mathrm{p},i}` and position :math:`\mathbf{x}_i`. :math:`\bar{b}_i(t)` represents the average of the point property :math:`b` over the volume of particle :math:`i`. For the solid-phase property :math:`b(\mathbf{x},t)`, the approximation in the second equation stems from the assumption that the weighting function varies little over the volume of a single particle. This condition must be met when selecting the weighting kernel radius. Filtering the mass and momentum conservation equations using the weighting function leads to the VANS equations presented in the following.

Considering an incompressible flow, the continuity equation for both models A and B is:

.. math::
    \frac{\partial \varepsilon_f}{\partial t} + \nabla \cdot \left ( \varepsilon_f \mathbf{u} \right ) = 0

where:

* :math:`\mathbf{u}` is the filtered fluid velocity vector;
* :math:`\varepsilon_f` is the void fraction.

Models A and B differ from each other in the way the momentum equation is calculated:

Model A:

.. math::
    \frac{\partial \left ( \varepsilon_f \mathbf{u} \right )}{\partial t} + \nabla \cdot \left ( \varepsilon_f \mathbf{u} \otimes \mathbf{u} \right )  = \frac{1}{\rho_f} \left (-\varepsilon_f \nabla p^* + \varepsilon_f \nabla \cdot \tau + \mathbf{f}_{\mathrm{pf},\mathrm{A}} \right )

Model B:

.. math::
    \frac{\partial \left ( \varepsilon_f \mathbf{u} \right )}{\partial t} + \nabla \cdot \left ( \varepsilon_f \mathbf{u} \otimes \mathbf{u} \right ) = \frac{1}{\rho_f} \left (-\nabla p^* + \nabla \cdot \tau +  \mathbf{f}_{\mathrm{pf},\mathrm{B}}\right )

where:

* :math:`\rho_f` is the density of the fluid;
* :math:`p` is the pressure;
* :math:`\tau = \rho_f \nu \left( \nabla \mathbf{u} + \nabla \mathbf{u}^T \right)` is the viscous stress tensor, with :math:`\nu` the kinematic viscosity. Since :math:`\varepsilon_f \nabla \cdot \mathbf{u} = -\left( \partial_t \varepsilon_f + \mathbf{u} \cdot \nabla \varepsilon_f \right)`, the velocity field is not solenoidal (it is not divergence free).
* :math:`\mathbf{f}_{\mathrm{pf},\mathrm{A}}` and :math:`\mathbf{f}_{\mathrm{pf},\mathrm{B}}` denote the interphase momentum exchange terms resulting from fluid–particle interactions in Models A and B, respectively.

It is worth noting that the VANS solver in Lethe solves a kinematic (or reduced) pressure variable defined as:

.. math::
    p = \frac{p^*}{\rho_f}

where :math:`p^*` is the physical pressure, not withstanding the gravitational contribution, as mentioned earlier. In fact, for numerical convenience, the governing equations are also written in a hydrostatically reduced form, in which the gravitational contribution is absorbed into the pressure definition. As a result, the solved pressure corresponds to a dynamic pressure field normalized by the fluid density.

The full physical pressure can be recovered as:

.. math::
    p^{\mathrm{phys}} = \rho_f \left(p + \mathbf{g}\cdot\mathbf{x}\right) = p^* + \rho_f \mathbf{g}\cdot\mathbf{x}

where :math:`\mathbf{g}` is the gravitational acceleration vector and :math:`\mathbf{x}` is the position vector.

The term :math:`\mathbf{f}_{\mathrm{pf}}`, which has units of a volumetric force, is obtained by regularizing the particle-fluid interaction forces using a kernel function :math:`k_r` :


.. math::
     \mathbf{f}_{\mathrm{pf},\mathrm{A}} &= \sum_{i} k_r \left (\lVert \mathbf{x} - \mathbf{x}_i \rVert \right ) \left(- \left (\mathbf{F}_{\mathrm{fp},i} - \mathbf{F}_{\nabla p,i} - \mathbf{F}_{\nabla \cdot \mathbf{\tau},i} - \mathbf{F}_{\mathrm{Ar},i} \right ) \right) \\
     \mathbf{f}_{\mathrm{pf},\mathrm{B}} &= \sum_{i} k_r \left (\lVert \mathbf{x} - \mathbf{x}_i \rVert \right ) \left(- \left (\mathbf{F}_{\mathrm{fp},i} - \mathbf{F}_{\mathrm{Ar},i} \right ) \right)

Different choices of the weighting function :math:`k_r(\lVert \mathbf{x} \rVert)` are possible, and Lethe provides two options. When the Particle-in-Cell (PIC) method is used for particle–fluid coupling, particle properties are regularized over the mesh cells by averaging them within each cell. This procedure is equivalent to using a cell-based top-hat weighting function over the cell containing the point :math:`\mathbf{x}`. However, this approach is not ideal, as it leads to force definitions that depend on the mesh resolution.

To mitigate this issue, Lethe also supports filtering of solid–fluid interaction forces using kernels centered at the quadrature points (a spherical top hat, a Gaussian or a Wendland C2 kernel), with a user-defined length that should be larger than the particle diameter. This approach, referred to as the Quadrature-Centered Method (QCM), yields a filtering operation that is independent of the mesh and depends solely on the chosen filter radius.

Lethe is capable of simulating unresolved CFD-DEM cases with both Models A and B (see the :doc:`../../../parameters/unresolved-cfd-dem/cfd-dem` page of this guide).

The temperature of the fluid can also be calculated, with the :ref:`volume-averaged heat equation <volume-averaged heat equation>`.

Weak Formulation of Model A
~~~~~~~~~~~~~~~~~~~~~~~~~~~

Let :math:`p` be the kinematic pressure, :math:`\tilde{\boldsymbol{\tau}} = \tau / \rho_f = \nu \left( \nabla \mathbf{u} + \nabla \mathbf{u}^T \right)` the kinematic viscous stress and :math:`\mathbf{f}` a body force per unit mass (source term and dynamic flow control). Lethe does not discretize the conservative left-hand side of the Model A momentum equation directly. Using mass conservation, it is rewritten as:

.. math::
    \partial_t \left( \varepsilon_f \mathbf{u} \right) + \nabla \cdot \left( \varepsilon_f \mathbf{u} \otimes \mathbf{u} \right) &= \varepsilon_f \partial_t \mathbf{u} + \varepsilon_f \left( \mathbf{u} \cdot \nabla \right) \mathbf{u} + \mathbf{u} \left( \partial_t \varepsilon_f + \nabla \cdot \left( \varepsilon_f \mathbf{u} \right) \right) \\
    &= \varepsilon_f \partial_t \mathbf{u} + \varepsilon_f \left( \mathbf{u} \cdot \nabla \right) \mathbf{u}

or, in Einstein notation:

.. math::
    \partial_t \left( \varepsilon_f u_k \right) + \partial_l \left( \varepsilon_f u_l u_k \right) &= \varepsilon_f \partial_t u_k + \varepsilon_f u_l \partial_l u_k + u_k \left( \partial_t \varepsilon_f + \partial_l \left( \varepsilon_f u_l \right) \right) \\
    &= \varepsilon_f \partial_t u_k + \varepsilon_f u_l \partial_l u_k

The conservative and rewritten forms are equivalent for the exact solution, but not after discretization, since the continuity equation is only satisfied weakly. The strong form solved by Lethe is therefore:

.. math::
    \partial_t \varepsilon_f + \nabla \cdot \left( \varepsilon_f \mathbf{u} \right) &= 0 \\
    \varepsilon_f \partial_t \mathbf{u} + \varepsilon_f \left( \mathbf{u} \cdot \nabla \right) \mathbf{u} &= -\varepsilon_f \nabla p + \varepsilon_f \nabla \cdot \tilde{\boldsymbol{\tau}} + \frac{1}{\rho_f} \mathbf{f}_{\mathrm{pf},\mathrm{A}} + \varepsilon_f \mathbf{f}

or, in Einstein notation, with :math:`\tilde{\tau}_{lk} = \nu \left( \partial_l u_k + \partial_k u_l \right)`:

.. math::
    \partial_t \varepsilon_f + \partial_l \left( \varepsilon_f u_l \right) &= 0 \\
    \varepsilon_f \partial_t u_k + \varepsilon_f u_l \partial_l u_k &= -\varepsilon_f \partial_k p + \varepsilon_f \partial_l \tilde{\tau}_{lk} + \frac{1}{\rho_f} f_{\mathrm{pf},\mathrm{A},k} + \varepsilon_f f_k

Since :math:`\varepsilon_f` remains outside the derivatives in Model A, only :math:`p` and :math:`\tilde{\boldsymbol{\tau}}` are integrated by parts, which leaves explicit void fraction gradient terms:

.. math::
    \left( \mathbf{v}, \varepsilon_f \nabla p \right)_{\Omega} &= - \left( \nabla \cdot \mathbf{v}, \varepsilon_f p \right)_{\Omega} - \left( \mathbf{v}, p \nabla \varepsilon_f \right)_{\Omega} + \left( \mathbf{v}, \varepsilon_f p \mathbf{n} \right)_{\partial \Omega} \\
    - \left( \mathbf{v}, \varepsilon_f \nabla \cdot \tilde{\boldsymbol{\tau}} \right)_{\Omega} &= \left( \nabla \mathbf{v}, \varepsilon_f \tilde{\boldsymbol{\tau}} \right)_{\Omega} + \left( \mathbf{v}, \tilde{\boldsymbol{\tau}} \nabla \varepsilon_f \right)_{\Omega} - \left( \mathbf{v}, \varepsilon_f \tilde{\boldsymbol{\tau}} \mathbf{n} \right)_{\partial \Omega}

where :math:`\varepsilon_f` is the projected finite element field described in the :ref:`unresolved-cfd-dem-void-fraction` section below, so its gradient is defined. Let :math:`\mathcal{V}` be the velocity space satisfying the Dirichlet conditions, :math:`\mathcal{V}_0` its homogeneous counterpart and :math:`\mathcal{Q}` the pressure space. The weak form is: find :math:`(\mathbf{u}, p) \in \mathcal{V} \times \mathcal{Q}` such that, for all :math:`(\mathbf{v}, q) \in \mathcal{V}_0 \times \mathcal{Q}`:

.. math::
    & \left( q, \partial_t \varepsilon_f + \varepsilon_f \nabla \cdot \mathbf{u} + \mathbf{u} \cdot \nabla \varepsilon_f \right)_{\Omega} = 0 \\
    & \left( \mathbf{v}, \varepsilon_f \partial_t \mathbf{u} + \varepsilon_f \left( \mathbf{u} \cdot \nabla \right) \mathbf{u} \right)_{\Omega} - \left( \nabla \cdot \mathbf{v}, \varepsilon_f p \right)_{\Omega} - \left( \mathbf{v}, p \nabla \varepsilon_f \right)_{\Omega} + \left( \nabla \mathbf{v}, \varepsilon_f \tilde{\boldsymbol{\tau}} \right)_{\Omega} + \left( \mathbf{v}, \tilde{\boldsymbol{\tau}} \nabla \varepsilon_f \right)_{\Omega} \\
    & \quad - \left( \mathbf{v}, \frac{1}{\rho_f} \mathbf{f}_{\mathrm{pf},\mathrm{A}} + \varepsilon_f \mathbf{f} \right)_{\Omega} + \left( \tau_{\mathrm{s}} \nabla q, \mathbf{R} \right)_{\Omega_e} + \left( \tau_{\mathrm{s}} \left( \mathbf{u} \cdot \nabla \right) \mathbf{v}, \mathbf{R} \right)_{\Omega_e} + \left( \nabla \cdot \mathbf{v}, \gamma R_c \right)_{\Omega} = 0

or, in Einstein notation:

.. math::
    & \left( q, \partial_t \varepsilon_f + \varepsilon_f \partial_l u_l + u_l \partial_l \varepsilon_f \right)_{\Omega} = 0 \\
    & \left( v_k, \varepsilon_f \partial_t u_k + \varepsilon_f u_l \partial_l u_k \right)_{\Omega} - \left( \partial_k v_k, \varepsilon_f p \right)_{\Omega} - \left( v_k, p \partial_k \varepsilon_f \right)_{\Omega} + \left( \partial_l v_k, \varepsilon_f \tilde{\tau}_{lk} \right)_{\Omega} + \left( v_k, \tilde{\tau}_{lk} \partial_l \varepsilon_f \right)_{\Omega} \\
    & \quad - \left( v_k, \frac{1}{\rho_f} f_{\mathrm{pf},\mathrm{A},k} + \varepsilon_f f_k \right)_{\Omega} + \left( \tau_{\mathrm{s}} \partial_k q, R_k \right)_{\Omega_e} + \left( \tau_{\mathrm{s}} u_l \partial_l v_k, R_k \right)_{\Omega_e} + \left( \partial_k v_k, \gamma R_c \right)_{\Omega} = 0

The boundary term :math:`\left( \mathbf{v}, \varepsilon_f \left( \tilde{\boldsymbol{\tau}} - p \mathbf{I} \right) \mathbf{n} \right)_{\partial \Omega}` is discarded, so where no Dirichlet condition is applied, the natural condition is :math:`\varepsilon_f \left( \tilde{\boldsymbol{\tau}} - p \mathbf{I} \right) \mathbf{n} = \mathbf{0}`. The SUPG/PSPG terms use the strong residual of the momentum equation, :math:`\mathbf{R}`, and the grad-div term uses the strong residual of the continuity equation, :math:`R_c`:

.. math::
    \mathbf{R} &= \varepsilon_f \partial_t \mathbf{u} + \varepsilon_f \left( \mathbf{u} \cdot \nabla \right) \mathbf{u} + \varepsilon_f \nabla p - \varepsilon_f \nu \left( \nabla^2 \mathbf{u} + \nabla \left( \nabla \cdot \mathbf{u} \right) \right) - \frac{1}{\rho_f} \mathbf{f}_{\mathrm{pf},\mathrm{A}} - \varepsilon_f \mathbf{f} \\
    R_c &= \partial_t \varepsilon_f + \varepsilon_f \nabla \cdot \mathbf{u} + \mathbf{u} \cdot \nabla \varepsilon_f

or, in Einstein notation:

.. math::
    R_k &= \varepsilon_f \partial_t u_k + \varepsilon_f u_l \partial_l u_k + \varepsilon_f \partial_k p - \varepsilon_f \nu \left( \partial_l \partial_l u_k + \partial_k \partial_l u_l \right) - \frac{1}{\rho_f} f_{\mathrm{pf},\mathrm{A},k} - \varepsilon_f f_k \\
    R_c &= \partial_t \varepsilon_f + \varepsilon_f \partial_l u_l + u_l \partial_l \varepsilon_f

where:

* :math:`\tau_{\mathrm{s}}` is the SUPG/PSPG stabilization parameter defined in :doc:`../../multiphysics/fluid_dynamics/stabilization`;
* :math:`\gamma = \nu + c^* \lVert \mathbf{u} \rVert` is the grad-div parameter, with :math:`c^*` the ``grad-div length scale``. The grad-div term is only added when ``grad div = true``;
* the time derivatives are discretized with a BDF scheme. All :math:`\varepsilon_f` factors are evaluated at :math:`t^{n+1}`, and :math:`\partial_t \varepsilon_f` is only included when ``void fraction time derivative = true``;
* the particle-fluid term is :math:`\frac{1}{\rho_f} \mathbf{f}_{\mathrm{pf},\mathrm{A}} = -\frac{1}{\rho_f} \Pi \left( \sum_i k_r \mathbf{F}^{\mathrm{tw}}_i \right) + \beta \left( \Pi \mathbf{v}_{\mathrm{p}} - \mathbf{u} \right)`, where :math:`\Pi` denotes the projection on a finite element field, :math:`\mathbf{F}^{\mathrm{tw}}_i` gathers the two-way coupled forces on particle :math:`i` (Saffman and Magnus lift, plus the drag when the coupling is fully explicit), :math:`\mathbf{v}_{\mathrm{p}}` is the particle velocity and :math:`\beta` is the momentum transfer coefficient divided by :math:`\rho_f`, which is zero when the coupling is fully explicit. The pressure gradient, shear and buoyancy forces act on the particles only.

The derivatives of :math:`\tau_{\mathrm{s}}` and :math:`\gamma` with respect to :math:`\mathbf{u}` are neglected in the Jacobian.

.. _unresolved-cfd-dem-void-fraction:

Void Fraction
--------------
Determining the void fraction is an important step in unresolved CFD-DEM, as can be noted by the VANS equations and the drag models [#rong2013]_. There exist several methods for the calculation of the void fraction in a CFD-DEM simulation. Some are approximations while others are analytical approaches. If one applies the averaging definition in equations :eq:`eq:average_definition` while taking :math:`b(\mathbf{x},t)=1`, one obtains:

.. math::
    1-\varepsilon_f(\mathbf{x},t) \approx \sum_{i} V_{\mathrm{p},i} k_r(\lVert \mathbf{x}-\mathbf{x_i} \rVert)

This equation can be used in practice to calculate the void fraction at a given point :math:`\mathbf{x}`:

.. math::
    :label: eq:eps_definition

    \varepsilon_f(\mathbf{x},t) \approx 1 - \sum_{i} V_{\mathrm{p},i} k_r(\lVert \mathbf{x}-\mathbf{x_i} \rVert)

In the finite element method, the void fraction is initially calculated at quadrature points. However, the solution of the VANS equation requires not only the void fraction, but its gradient. Therefore, it is necessary to be able to represent the void fraction using a finite element interpolation (e.g. Lagrange Q elements). The best polynomial representation of the void fraction can be obtained by solving the following minimization problem (which is essentially an  :math:`\mathcal{L}^2` projection  [#larson2013]_):

.. math::
    \min_{\varepsilon_{f,j} \in \mathbb{R}} \frac{1}{2} \sum_i \left (\sum_j \varepsilon_{f,j} \varphi_j - \epsilon_{f} \right )^2 \varphi_i

where :math:`\epsilon_{f}` is the void fraction, :math:`\varphi_j` is the finite element shape function of the void fraction, and :math:`\varepsilon_{f,j}` the nodal values of the projected void fraction. Then, we assemble and solve the following:

.. math::
    \int_{\Omega} \varepsilon_{f,j} \varphi_i  \varphi_j d \Omega = \int_{\Omega}  \epsilon_{f} \varphi_i d \Omega


Lethe also has the option of smoothing the void fraction profile, which helps to mitigate sharp discontinuities. This is specifically advantageous when using void fraction schemes that are discontinuous in space and time such as the Particle Centroid Method (PCM) and the Satellite Point Method (SPM). To do so, we add to the left hand side of the previous equation a term similar to a Poisson equation. This acts as an additional parabolic (Gaussian) filter. The resulting equation is:

.. math::
    \int_{\Omega} \varepsilon_{f,j} \varphi_i  \varphi_j d \Omega +  \iint_\Omega L^2 \varepsilon_{f,j} \nabla \varphi_i \nabla \varphi_j d\Omega = \int_{\Omega} \epsilon_{f} \varphi_i d \Omega

where :math:`L` is the smoothing length, used as parameter in Lethe unresolved CFD-DEM simulations. In Lethe, three void fraction schemes are currently supported to calculate :math:`\epsilon_{f}`. They are the particle centroid method, the satellite point method, and the quadrature centered method.

The Particle Centroid Method
~~~~~~~~~~~~~~~~~~~~~~~~~~~~
The PCM [#peng2014]_ is a simple and commonly used method. It consists of tracking the position of the centroid of each particle and applying the total volume of the particle to the calculation of the void fraction of the cell. This means that in either of the following situations the void fraction of the colored cell is the same:

.. image:: images/void_frac1.png
   :width: 49%
.. image:: images/void_frac2.png
   :width: 49%

This results in the PCM being discontinuous in space and time. Consequently, the PCM method significantly relies on the smoothing of the void fraction to lead to a sufficiently smooth void fraction field. We refer the reader to [#geitani2023]_  for an extensive discussion on this topic.

The void fraction in a cell using PCM can be written as:

.. math::
    \epsilon_f = 1 - \frac{\sum_{i,\Omega_e}^{n_\mathrm{p}} V_{\mathrm{p},i}}{V_{\Omega_e}}

where :math:`n_\mathrm{p}` is the number of particles whose centroids lie inside the cell :math:`\Omega_e` of volume :math:`V_{\Omega_e}`. Comparing this equation with equation :eq:`eq:eps_definition`, we can see that this is equivalent to using the following weighting function:

.. math::
    k_r \left (\lVert \mathbf{x} - \mathbf{x}_i \rVert \right ) = \frac{1_{\{\mathbf{x}_i \in \Omega_e\}}}{V_{\Omega_e}}

where :math:`\mathbf{1}_{\{\mathbf{x}_i \in \Omega_e\}}` is the indicator function that is equal to 1 if the centroid of particle :math:`i` lies inside cell :math:`\Omega_e` and 0 otherwise, and :math:`V_{\Omega_e}` is the volume of cell :math:`\Omega_e`. It can be verified that using this weighting function for calculating the void fraction and the interaction forces ensures the conservation of mass of both phases, as well as Newton's third law:

.. math::

    \begin{align}
        \int_{\Omega} \mathbf{f}_{\mathrm{pf},\mathrm{A}} d\mathbf{x} &= \sum_{i} -\left(\mathbf{F}_{\mathrm{fp},i}- \mathbf{F}_{\nabla p,i} - \mathbf{F}_{\nabla \cdot \mathbf{\tau},i} - \mathbf{F}_{\mathrm{Ar},i}\right)\\
        \int_{\Omega} \mathbf{f}_{\mathrm{pf},\mathrm{B}} d\mathbf{x} &= \sum_{i} -\left(\mathbf{F}_{\mathrm{fp},i} - \mathbf{F}_{\mathrm{Ar},i}\right)
    \end{align}

The Satellite Point Method
~~~~~~~~~~~~~~~~~~~~~~~~~~
This method divides each particle into pseudo-particles where the sum of the volume of all pseudo-particles in a single particle is equal to the volume of the particle. Then, each pseudo-particle is treated similarly to the PCM, that is, the centroid of each pseudo-particle is tracked, and the entire volume of the pseudo-particle is considered in a given cell if its centroid lies within.

.. image:: images/spm.png
   :width: 49%
   :align: center

The void fraction in a cell using SPM can be written as:

.. math::
       \epsilon_f = 1 - \frac{\sum_{i}^{n_\mathrm{p}}\sum_{j,\Omega_e}^{n_{\mathrm{sp}}} V_{\mathrm{sp},j}}{V_{\Omega_e}}

where :math:`n_{\mathrm{sp}}` is the number of pseudo-particles :math:`j` belonging to particle :math:`i` and with a centroid inside the cell :math:`\Omega_e` with volume :math:`V_{\Omega_e}`, and :math:`V_{\mathrm{sp}}` is the volume of the satellite point.  The corresponding weighting function is thus:

.. math::
    k_r \left (\lVert \mathbf{x} - \mathbf{x}_i \rVert \right ) = \frac{\sum_{i}^{n_\mathrm{p}}(1/V_{\mathrm{p},i})\sum_{j,\Omega_e}^{n_{\mathrm{sp}}} V_{\mathrm{sp},j}}{V_{\Omega_e}}

This function is similar to the weighting function used in the Particle-in-Cell (PCM) method, but it varies gradually (albeit discontinuously) at the cell boundaries. Hence, it suffers from the same limitations as the PCM method. However, it also conserves mass. Currently, when using the SPM void fraction scheme, Lethe only supports the calculation of the void fraction :math:`\epsilon_f` with SPM. For the calculation of the force in this scheme, Lethe uses PCM.

The Quadrature Centered Method
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
The Quadrature Centered Method (QCM) [#geitani2023]_  is an analytical method that decouples the averaging volume from the mesh cells. It constructs a weighting kernel centered at each quadrature point in a given cell, and it calculates the void fraction directly at the quadrature point. The advantage of this approach is that the void fraction varies within a cell. Additionally, particles in neighboring cells can affect the void fraction of the current cell. This allows the method to be continuous in both space and time. This is advantageous, especially in solid-liquid systems where the term :math:`\rho_f \frac{\partial \epsilon_f}{\partial t}` of the continuity equation is very stiff and unstable: even small discontinuities in the void fraction can lead to unbounded behavior of this term as :math:`\Delta t_{\mathrm{CFD}} \to 0`.

The void fraction at the quadrature point using QCM is calculated as:

.. math::
      \epsilon_f (\mathbf{x}_q,t) = 1-\sum_{i}{k_r \left (\lVert \mathbf{x}_q - \mathbf{x}_i \rVert \right ) V_{\mathrm{p},i}}

The weighting function is also used to compute the fluid–particle momentum exchange term. Integrating this term over the computational domain demonstrates that the formulation also satisfies Newton’s third law for all kernels (the corresponding expression is shown for Model B without loss of generality):

.. math::
      \int_{\Omega} \mathbf{f}_{\mathrm{pf}}  d\mathbf{x} = \sum_{q} \sum_{i}{-\left(\mathbf{F}_{\mathrm{fp},i} - \mathbf{F}_{\mathrm{Ar},i} \right) k_r \left (\lVert \mathbf{x}_q - \mathbf{x}_i \rVert \right )} \times w_q|J| = \sum_{i} -\left(\mathbf{F}_{\mathrm{fp},i} - \mathbf{F}_{\mathrm{Ar},i} \right)

where :math:`w_q|J|` is the quadrature weight of the point located at :math:`\mathbf{x}_q`, multiplied by the Jacobian determinant of the mapping at this point, i.e. the volume this point represents.

Three types of weighting kernels centered on the quadrature points can be used in Lethe. They are selected with the ``qcm filter type`` parameter (see the :doc:`../../../parameters/unresolved-cfd-dem/void-fraction` page):

* ``spherical``: a top-hat kernel defined by the intersection of the particles with a sphere centered at the quadrature point;
* ``gaussian``: a Gaussian kernel, which is smooth but has an infinite support;
* ``wendland_c2``: a Wendland C2 kernel, which is twice continuously differentiable and has a compact support.

All three kernels are radial and have a single characteristic length :math:`\ell`, equal to half of the ``qcm smoothing length`` :math:`L`:

.. math::
    \ell = \frac{L}{2}

:math:`\ell` is the radius :math:`R` of the averaging sphere for the spherical kernel, the standard deviation :math:`\sigma` for the Gaussian kernel and the support radius :math:`H` for the Wendland C2 kernel. In other words, :math:`L` is the diameter of the averaging sphere, twice the standard deviation of the Gaussian, or the diameter of the support of the Wendland C2 kernel. When :math:`L` is not specified, :math:`\ell` is calculated from the measure of each cell (see `Kernel Length and Stencil Reach`_).

The figures in the subsections below show the footprint of a single particle for each kernel, with the default length :math:`\ell = h_{\Omega}`, where :math:`h_{\Omega}` is the size of the cells. The left panel shows the intensity of the kernel in the plane that contains the particle (pink dot). The dashed square is the cell that contains the particle and the thick square is the stencil formed by this cell and its neighbors; the white dots are the quadrature points (two per direction) and the hatched region lies outside the stencil. The right panel shows the kernel along a line through the particle, as a function of the signed distance to the particle, where the grey bands lie outside the stencil. The particle is placed off-center in its cell, so the stencil is not symmetric around it.

The Particle-Sphere Intersection Kernel
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
A sphere of radius :math:`R = \ell` is constructed around each quadrature point. All particles lying in the sphere will contribute to the void fraction value at this quadrature point. Therefore, a cell will be affected by the particles lying in it and in its neighboring cells.

.. image:: images/qcm.png
   :width: 49%
   :align: center

The resulting kernel is a smoothed top-hat kernel defined by the intersection of the particles with the sphere centered at the quadrature point, as follows:

.. math::
      k_r \left (\lVert \mathbf{x}_q - \mathbf{x}_i \rVert \right )  = \frac{V_{p\cap S_q}}{\sum_{q'}{V_{p\cap S_{q'}} w_{q'}|J_{q'}|}}

where :math:`S_q` is the sphere centered at :math:`\mathbf{x}_q`, :math:`V_{p\cap S_q}` is the intersection volume of the particle with the sphere, and the sum runs over the quadrature points :math:`\mathbf{x}_{q'}` of the cell containing the particle and of the cells sharing a vertex with it. The normalization ensures mass conservation over the whole domain: :math:`\sum_{q} k_r w_q|J| = 1` for each particle. Weighting the sum by :math:`w_{q'}|J_{q'}|` gives each quadrature point a share of the particle proportional to the volume it represents, so a uniform distribution of particles gives a uniform void fraction even with a quadrature rule whose weights are unequal (Gauss rules with three points or more per direction, Gauss-Lobatto rules). Since the sum approximates :math:`V_p V_{S}`, with :math:`V_{S}` the volume of the sphere, the void fraction is close to one minus the volume of particles in the sphere divided by the volume of the sphere.

As a function of the distance :math:`d` between the particle and the quadrature point, :math:`V_{p\cap S_q}` is equal to the particle volume :math:`V_p` for :math:`d \leq R - r_p`, decreases smoothly to zero between :math:`R - r_p` and :math:`R + r_p`, and vanishes beyond. The kernel is thus a top hat of radius :math:`R` whose edge is smoothed over the particle diameter, and its support radius is :math:`R + r_p`:

.. image:: images/qcm_kernel_spherical.svg
   :width: 100%
   :align: center

Since the sphere-sphere (particle-averaging sphere) intersection is analytically easier to calculate than sphere-polyhedron (particle-mesh cell), this method is less expensive than other analytical methods as the intersection does not involve the calculation of trigonometric functions at each CFD time step.

The Gaussian Kernel
^^^^^^^^^^^^^^^^^^^
The Gaussian kernel is defined as a smooth function that assigns weights to particles based on their distance from the quadrature point, as follows:

.. math::
      k_r \left (\lVert \mathbf{x}_q - \mathbf{x}_i \rVert \right )  = \frac{G\left (\lVert \mathbf{x}_q - \mathbf{x}_i \rVert \right )}{\sum_{q'}G\left (\lVert \mathbf{x}_{q'} - \mathbf{x}_i \rVert \right ) w_{q'}|J_{q'}|}

where :math:`G\left (\lVert \mathbf{x}_q - \mathbf{x}_i \rVert \right )` is the Gaussian function defined as:

.. math::
    G\left (\lVert \mathbf{x}_q - \mathbf{x}_i \rVert \right ) = \frac{1}{(2\pi\sigma^2)^{n/2}} \exp\left(-\frac{\lVert \mathbf{x}_q - \mathbf{x}_i \rVert^2}{2\sigma^2}\right)

with :math:`n` the number of spatial dimensions and :math:`\sigma = \ell` the standard deviation of the Gaussian distribution, which controls the spread of the kernel. This kernel is also normalized to ensure mass conservation over the whole domain.

The Gaussian is smooth, but its support is infinite: the contributions beyond the stencil are dropped. The normalization redistributes the missing part over the stencil, which conserves the particle volume, but the kernel effectively becomes a truncated Gaussian (solid line in the figure below), without the shaded tails of the full Gaussian :math:`G` (dash-dotted line). For the particle position shown in the figure, the stencil contains 64% of the 3D Gaussian, so the truncated kernel is about 1.6 times higher than :math:`G`. With the default length :math:`\sigma = h_{\Omega}`, this truncation is severe (see `Kernel Length and Stencil Reach`_).

.. image:: images/qcm_kernel_gaussian.svg
   :width: 100%
   :align: center

The Wendland C2 Kernel
^^^^^^^^^^^^^^^^^^^^^^
The Wendland C2 kernel [#wendland1995]_ is a twice continuously differentiable kernel with a compact support, defined as:

.. math::
      k_r \left (\lVert \mathbf{x}_q - \mathbf{x}_i \rVert \right )  = \frac{W\left (\lVert \mathbf{x}_q - \mathbf{x}_i \rVert \right )}{\sum_{q'}W\left (\lVert \mathbf{x}_{q'} - \mathbf{x}_i \rVert \right ) w_{q'}|J_{q'}|}

with:

.. math::
    W(d) =
    \begin{cases}
      \dfrac{C_n}{H^n} \left(1 - \dfrac{d}{H}\right)^4 \left(1 + 4\dfrac{d}{H}\right) & \text{if } d < H \\
      0 & \text{otherwise}
    \end{cases}

where :math:`H = \ell` is the support radius, :math:`n` is the number of spatial dimensions, and :math:`C_2 = 7/\pi` and :math:`C_3 = 21/(2\pi)` normalize :math:`W` to a unit integral. :math:`W` is a polynomial of :math:`d/H` whose expansion at the origin has no linear term, and its value and its first two derivatives vanish at :math:`d = H`, so the kernel is twice continuously differentiable everywhere. It is also positive definite in up to three dimensions.

Like the Gaussian, the Wendland C2 kernel decreases smoothly from the particle center, but like the spherical kernel, it vanishes beyond a finite distance. As long as :math:`H` does not exceed the reach of the stencil, no contribution is truncated. It is also cheaper to evaluate than the Gaussian kernel, which requires an exponential.

.. image:: images/qcm_kernel_wendland_c2.svg
   :width: 100%
   :align: center

At the same smoothing length :math:`L`, the Wendland C2 kernel is much narrower than the Gaussian: its equivalent standard deviation is :math:`H/\sqrt{15} \approx 0.26\,H` in 3D (see the table below). A Wendland C2 kernel with the same equivalent standard deviation as a Gaussian of standard deviation :math:`\sigma` requires :math:`H = \sqrt{15}\,\sigma \approx 3.9\,\sigma`.

.. _qcm-kernel-length:

Kernel Length and Stencil Reach
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
In Lethe, the contribution of a particle is only evaluated at the quadrature points of the cell that contains it and of the cells that share a vertex with this cell. We refer to this set of cells as the stencil. Whatever the position of the particle in its cell, the stencil extends at least over the size :math:`h_{\Omega}` of one neighboring cell around the particle. The part of a kernel that extends beyond the stencil is dropped: the normalization still conserves the particle volume and satisfies Newton's third law, but the averaged fields are biased.

When the ``qcm smoothing length`` is not specified (or is set to 0), the kernel length is calculated from the measure :math:`V_{\Omega}` of each cell: :math:`\ell = h_{\Omega} = V_{\Omega}^{1/n}`, or, if ``qcm sphere equal cell volume`` is enabled, :math:`\ell` is the radius of the sphere whose volume is :math:`V_{\Omega}`.

The table below summarizes, for each kernel, the meaning of :math:`\ell`, the radius of its support and its equivalent standard deviation :math:`\sigma_{\mathrm{eq}}`, defined in each direction by :math:`\sigma_{\mathrm{eq}}^2 = \frac{1}{n}\int d^2\, k(d)\, \mathrm{d}V` for a kernel :math:`k` of unit integral. :math:`\sigma_{\mathrm{eq}}` measures how much a kernel smooths the particles. For the spherical kernel, it is given in the limit :math:`r_p \ll R`.

.. list-table::
   :header-rows: 1
   :widths: 16 22 18 20 24

   * - Kernel
     - :math:`\ell = L/2`
     - Support radius
     - :math:`\sigma_{\mathrm{eq}}` (2D / 3D)
     - No truncation if
   * - ``spherical``
     - radius :math:`R` of the sphere
     - :math:`R + r_p`
     - :math:`R/2` / :math:`R/\sqrt{5} \approx 0.45\,R`
     - :math:`R + r_p \leq h_{\Omega}`
   * - ``gaussian``
     - standard deviation :math:`\sigma`
     - infinite
     - :math:`\sigma` / :math:`\sigma`
     - never (see below)
   * - ``wendland_c2``
     - support radius :math:`H`
     - :math:`H`
     - :math:`\sqrt{5/72}\,H \approx 0.26\,H` / :math:`H/\sqrt{15} \approx 0.26\,H`
     - :math:`H \leq h_{\Omega}`

The Gaussian kernel is always truncated. The table below gives the fraction of its integral that lies within the stencil on a mesh of uniform square (2D) or cubic (3D) cells. The lower value is for a particle at a corner of its cell and the upper value for a particle at the center of its cell. These are exact integrals over the stencil, which do not depend on the position of the quadrature points.

.. list-table::
   :header-rows: 1
   :widths: 25 25 25 25

   * - Standard deviation
     - :math:`\sigma = h_{\Omega}`
     - :math:`\sigma = h_{\Omega}/2`
     - :math:`\sigma = h_{\Omega}/3`
   * - 2D
     - 0.67 to 0.75
     - 0.95 to 0.99
     - > 0.99
   * - 3D
     - 0.55 to 0.65
     - 0.93 to 0.99
     - > 0.99

With the default length :math:`\sigma = h_{\Omega}`, the stencil contains only 67% to 75% (2D) or 55% to 65% (3D) of the Gaussian. With :math:`\sigma \leq h_{\Omega}/2`, it contains at least 93%. Since the stencil extends at least :math:`h_{\Omega}` around a particle, the Wendland C2 kernel with the default length :math:`H = h_{\Omega}` is never truncated.

The figure below compares the three kernels at the same kernel length :math:`\ell` (left) and at the same equivalent standard deviation (right):

.. image:: images/qcm_kernels_comparison.svg
   :width: 100%
   :align: center

Conversely, a kernel must be wide enough compared to the spacing of the quadrature points. With a compact kernel (``spherical`` or ``wendland_c2``), a particle located farther than the support radius from every quadrature point of its stencil receives no weight: it is then ignored, and its volume is missing from the void fraction. The ``output qcm`` parameter writes the quadrature points and the kernel length :math:`\ell` to verify that the kernels cover the cells.

References
-----------
.. [#berard2020] \A. Bérard, G. S. Patience, and B. Blais, “Experimental methods in chemical engineering: Unresolved CFD-DEM,” *Can. J. Chem. Eng.*, vol. 98, no. 2, pp. 424–440, 2020, doi: `10.1002/cjce.23686 <https://doi.org/10.1002/cjce.23686>`_\.

.. [#zhou2010] \Z. Y. Zhou, S. B. Kuang, K. W. Chu, and A. B. Yu, “Discrete particle simulation of particle–fluid flow: model formulations and their applicability,” *J. Fluid Mech.*, vol. 661, pp. 482–510, Oct. 2010, doi: `10.1017/S002211201000306X <https://doi.org/10.1017/S002211201000306X>`_\.

.. [#Anderson1967] \T. B. Anderson and R. Jackson, “A Fluid Mechanical Description of Fluidized Beds,” *Ind. Eng. Chem. Fundam.*, vol. 6, no. 4 pp. 527–539, Nov. 1967, doi: `10.1021/i160024a007 <https://doi.org/10.1021/i160024a007>`_\.

.. [#nitsche1994] \L. C. Nitsche, “Microhydrodynamics: Principles and selected applications. By Sangtae Kim and Seppo J. Karrila, Butterworth-Heinemann, Boston, 1991” *AIChE J.*, vol. 40, no. 4, pp. 739–743, 1994, doi: `10.1002/aic.690400418 <https://doi.org/10.1002/aic.690400418>`_\.

.. [#rong2013] \L. W. Rong, K. J. Dong, and A. B. Yu, “Lattice-Boltzmann simulation of fluid flow through packed beds of uniform spheres: Effect of porosity,” *Chem. Eng. Sci.*, vol. 99, pp. 44–58, Aug. 2013, doi: `10.1016/j.ces.2013.05.036 <http://dx.doi.org/10.1016/j.ces.2013.05.036>`_\.

.. [#peng2014] \Z. Peng, E. Doroodchi, C. Luo, and B. Moghtaderi, “Influence of void fraction calculation on fidelity of CFD-DEM simulation of gas-solid bubbling fluidized beds,” *AIChE J.*, vol. 60, no. 6, pp. 2000–2018, 2014, doi: `10.1002/aic.14421 <https://doi.org/10.1002/aic.14421>`_\.

.. [#larson2013] \M. G. Larson and F. Bengzon, *The Finite Element Method: Theory, Implementation, and Applications*. Springer Science & Business Media, 2013. https://link.springer.com/book/10.1007/978-3-642-33287-6\.

.. [#geitani2023] \T. El Geitani and B. Blais, “Quadrature-Centered Averaging Scheme for Accurate and Continuous Void Fraction Calculation in Computational Fluid Dynamics–Discrete Element Method Simulations,” *Ind. Eng. Chem. Res.*, vol. 62, no. 12, pp. 5394–5407, Mar. 2023, doi: `10.1021/acs.iecr.3c00172 <https://doi.org/10.1021/acs.iecr.3c00172>`_\.

.. [#wendland1995] \H. Wendland, “Piecewise polynomial, positive definite and compactly supported radial functions of minimal degree,” *Adv. Comput. Math.*, vol. 4, pp. 389–396, 1995, doi: `10.1007/BF02123482 <https://doi.org/10.1007/BF02123482>`_\.
