================================
Heat Transfer Equations
================================

In Lethe, it is possible to solve heat transfer problems under various loading conditions. The main equation is derived from the energy equation in incompressible flows. Assuming a constant heat capacity :math:`C_p` and dynamic viscosity :math:`\mu`, the equation takes the following form: 

.. math::
    \rho C_p \frac{\partial T}{\partial t} + \rho C_p (\mathbf{u} \cdot \nabla)T - \nabla \cdot (k \nabla T) = \phi_v + Q

where:

* :math:`T` is the temperature;

* :math:`\mathbf{u}` is the velocity of the fluid;

* :math:`\nabla` is the `del operator <https://en.wikipedia.org/wiki/Del>`_;

* :math:`\rho` is the density;

* :math:`C_p` is the isobaric heat capacity;

* :math:`k` is the thermal conductivity;

* :math:`Q` is the energy source term or heat generation per unit of mass;

* :math:`\phi_v` is the viscous dissipation term. For an incompressible fluid it takes the following form: :math:`\phi_v = \mu (\nabla \mathbf{u} + \nabla \mathbf{u}^T):\nabla \mathbf{u}`, where :math:`\mu` is the `dynamic viscosity <https://en.wikipedia.org/wiki/Viscosity>`_;

Depending on the physics involved, the terms :math:`\phi_v` and :math:`Q` can be included or excluded and can take various definitions.

================================
Finite Element Formulation
================================

For the finite element formulation, we start from the strong form of the equation as shown above. We consider a domain :math:`\Omega` with boundary :math:`\Gamma`. The applied boundary conditions can vary depending on the problem being solved, but the main ones are the following:

* Dirichlet boundary condition: :math:`T = T_0` on :math:`\Gamma_D`;

* Neumann boundary condition: :math:`\mathbf{n} \cdot \nabla T = q` on :math:`\Gamma_N`;

* Robin boundary condition: :math:`\mathbf{n} \cdot \nabla T + h(T - T_{\infty}) = 0` on :math:`\Gamma_R`;

where :math:`\mathbf{n}` is the normal vector to the boundary, :math:`q` is the heat flux, :math:`h` is the heat transfer coefficient, and :math:`T_{\infty}` is the ambient temperature.

The weak form of the heat equation is obtained by multiplying the strong form by a test function :math:`v` and integrating over the domain :math:`\Omega`. After applying integration by parts and the Gauss-Ostrogradsky theorem, the weak form of the heat equation is given by the following equation:

.. math::
    \int_{\Omega} \left[ v \rho C_p \frac{\partial T}{\partial t} + v \rho C_p (\mathbf{u} \cdot \nabla)T + k (\nabla v \cdot \nabla T) \right] \;d\Omega - \int_{\Gamma} v k (\nabla T \cdot \mathbf{n}) \;d\Gamma = \int_{\Omega} v \left[ \phi_v + Q \right] \;d\Omega

Note that this formulation treats the thermal conductivity :math:`k` as a constant.

.. _volume-averaged heat equation:

================================
Volume-Averaged Heat Equation
================================

The solvers of the volume-averaged Navier-Stokes (VANS) equations (``lethe-fluid-vans``, ``lethe-fluid-vans-matrix-free``, ``lethe-fluid-particles`` and ``lethe-fluid-particles-matrix-free``), which are described in :doc:`../../multiphase/cfd_dem/unresolved_cfd-dem`, solve a volume-averaged form of the heat equation for the temperature of the fluid. The energy balance of the fluid is:

.. math::
    \frac{\partial \left( \varepsilon_f \rho C_p T \right)}{\partial t} + \nabla \cdot \left( \varepsilon_f \rho C_p \mathbf{u} T \right) = \nabla \cdot \left( \varepsilon_f k \nabla T \right) + \varepsilon_f Q

where :math:`\varepsilon_f` is the void fraction, :math:`\mathbf{u}` is the interstitial velocity of the fluid and :math:`Q` is the heat source per unit volume of fluid. As for the momentum equation, Lethe does not discretize this conservative form. Using the continuity equation, :math:`\partial_t \varepsilon_f + \nabla \cdot \left( \varepsilon_f \mathbf{u} \right) = 0`, it is rewritten for a constant :math:`\rho C_p` as:

.. math::
    \varepsilon_f \rho C_p \left( \frac{\partial T}{\partial t} + \mathbf{u} \cdot \nabla T \right) - \nabla \cdot \left( \varepsilon_f k \nabla T \right) = \varepsilon_f Q

With this form, a uniform temperature remains uniform for any variation of the void fraction in space and time. The weak form is:

.. math::
    \int_{\Omega} \left[ v \varepsilon_f \rho C_p \left( \frac{\partial T}{\partial t} + \mathbf{u} \cdot \nabla T \right) + \varepsilon_f k \left( \nabla v \cdot \nabla T \right) \right] \;d\Omega - \int_{\Gamma} v \varepsilon_f k \left( \nabla T \cdot \mathbf{n} \right) \;d\Gamma = \int_{\Omega} v \varepsilon_f Q \;d\Omega

The stabilization uses the strong residual of this equation, in which the conduction term is expanded as :math:`\nabla \cdot \left( \varepsilon_f k \nabla T \right) = \varepsilon_f k \nabla^2 T + k \nabla \varepsilon_f \cdot \nabla T`.

This formulation relies on the following assumptions:

* the effective conductivity of the fluid is :math:`\varepsilon_f k`: the tortuosity of the medium and the thermal dispersion are neglected;

* the fluid and the particles do not exchange heat;

* the viscous dissipation is neglected.

The standard heat equation is recovered when :math:`\varepsilon_f = 1`.

================================
Stabilization Techniques
================================

**Under construction**
