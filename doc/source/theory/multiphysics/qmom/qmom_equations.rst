==============
QMOM Equations
==============

Lethe can solve population balance equations with the quadrature method of moments (QMOM) [#mcgraw1997]_ [#marchisio2003]_. The evolution of the moments in phase space, as well as the computation of the moments of particle size distributions, are done by the `QMOMKit <https://github.com/polycfd/QMOMKit>`_ library. The parameters of the QMOM physics are described in :doc:`../../../parameters/cfd/qmom`.

Transported Quantities
----------------------

The QMOM physics transports:

* :math:`n_s` user-defined scalar fields;
* :math:`K` moments :math:`M_0, \dots, M_{K-1}` of the particle size distribution. The phase-space quadrature has :math:`N = \lceil K/2 \rceil` nodes, since :math:`N` nodes are defined by :math:`K=2N` moments.

The phase-space quadrature represents the phase distribution by :math:`N` nodes. It is different from the quadrature of the cells, used to integrate in physical space.

The moment of order :math:`k` of a particle size distribution is:

.. math::

  M_k = n \, \mathrm{E}[L^k]

where :math:`n` is the number density and :math:`L` the size of the particles. In particular, :math:`M_0` is the number density, and :math:`M_3` is proportional to the volume of the particles per unit volume.

All the scalars and moments are discretized with the same scalar discontinuous Galerkin finite element, on a single set of degrees of freedom, and each of them is stored in its own vector.

.. _qmom-operator-splitting:

Operator Splitting
------------------

Each time step :math:`\Delta t` of the fluid dynamics is split into the transport of the scalars and moments in physical space, :math:`T`, and their evolution in phase space, :math:`P`. Two splitting schemes are defined:

* Lie splitting: :math:`T(\Delta t)` followed by :math:`P(\Delta t)`. This scheme is first-order accurate in time.
* Strang splitting: :math:`P(\Delta t / 2)`, then :math:`T(\Delta t)`, then :math:`P(\Delta t / 2)`. This scheme is second-order accurate in time when both parts are at least second-order accurate.

.. warning::

  Only the Lie splitting is currently implemented.

With the Lie splitting, a time step from :math:`t^n` to :math:`t^{n+1}` starts once the velocity of the fluid at :math:`t^{n+1}` is solved, and is made of the following steps:

#. Transport of the scalars and of the moments in physical space, with their source terms, independently from each other (see `Transport in Physical Space`_).
#. Evolution in phase space, independently, at every degree of freedom (see `Evolution in Phase Space`_):

   * the scalars keep their values at the end of their transport during the whole phase-space step;
   * the moments at the end of their transport are inverted into a phase-space quadrature, which is evolved by the nucleation, the growth and the coalescence, whose rates may depend on these scalars, and the moments are rebuilt from it;
   * if the process couples the scalars to the particles, the scalars are then updated with this change of the moments, e.g. the free lipids consumed by the lipid nanoparticles (see :ref:`qmom-lipid-nanoparticle-production`).

The time step ends with the phase-space evolution. The moments of every degree of freedom with particles are therefore rebuilt from a phase-space quadrature at the end of every time step, and the scalars include the mass exchanged with the particles during the time step.

Transport in Physical Space
---------------------------

The scalars and the moments are transported by the velocity :math:`\mathbf{u}` of the fluid at the end of the time step, which is solved before the QMOM physics.

Each scalar :math:`\psi_i`, :math:`0 \le i < n_s`, is advected and diffused, with a diffusivity :math:`\mathcal{D}_i` and a source term :math:`S_{\psi_i}`:

.. math::

  \frac{\partial \psi_i}{\partial t} + \nabla \cdot (\mathbf{u} \psi_i) - \nabla \cdot (\mathcal{D}_i \nabla \psi_i) = S_{\psi_i}

The diffusivity of each scalar is constant and given by the ``scalar diffusivities`` of the QMOM subsection (see :doc:`../../../parameters/cfd/qmom`). It is zero by default, in which case the scalar is only advected.

Each moment :math:`M_k`, :math:`0 \le k < K`, has no physical diffusivity: it is advected, with a source term :math:`S_{M_k}`:

.. math::

  \frac{\partial M_k}{\partial t} + \nabla \cdot (\mathbf{u} M_k) = S_{M_k}

The advection is discretized with an upwind flux on the interior faces. The diffusion of the scalars is discretized with the symmetric interior penalty (SIPG) method on the interior faces, and the Dirichlet values are imposed weakly on the whole Dirichlet boundaries by the Nitsche method, with the same penalty factor. The ``outlet`` and ``noflux`` boundaries have no diffusive flux.

Linear Systems
^^^^^^^^^^^^^^

The scalars are advected and diffused, while the moments are only advected, so their linear systems differ:

- all the :math:`n_s + K` components (the scalars, then the moments) share one advection matrix, which also contains the time derivative, assembled once per time step;
- each scalar adds its own diffusion matrix, the unit-diffusivity matrix (assembled once per mesh) scaled by its diffusivity, so it has its own system matrix and preconditioner, built once per time step;
- the moments use the advection matrix alone, with one preconditioner, but each has its own right-hand side; with the scalars, there are :math:`n_s + K` systems to solve, one per component.

These systems are solved with GMRES and an ILU or AMG preconditioner.

The equations are linear, so no non-linear solver is used. Since the moments have very different magnitudes, the tolerance of each scalar and moment is a relative residual times its initial residual, computed with the solution at the beginning of the time step as initial guess, but at least a minimum residual. The minimum residual should therefore be much smaller than the initial residual of the smallest moment.

.. _qmom-phase-space-evolution:

Evolution in Phase Space
------------------------

The evolution in phase space is done by QMOMKit, independently at every degree of freedom: since the element is nodal and discontinuous, the moments of a degree of freedom are the moments at its support point. They are inverted into a phase-space quadrature of :math:`N` nodes, of weights :math:`w_i` and abscissas (sizes) :math:`\xi_i`, with the Wheeler algorithm, the phase-space quadrature is evolved over the time step, and the moments are rebuilt from it:

.. math::

  M_k = \sum_{i=1}^{N} w_i \xi_i^k

Since the transport in physical space is done in its own step (see :ref:`qmom-operator-splitting`), the phase-space step only integrates the source terms of the population balance equation in phase space. For the scalars, these source terms are zero: they keep their values at the end of their transport. For the moments, i.e. the components :math:`\zeta_c = M_k` with :math:`k = c - n_s`, they are the sum of the contributions of the growth, the nucleation and the coalescence:

.. math::

  \frac{\mathrm{d} M_k}{\mathrm{d} t} = k \sum_{i=1}^{N} w_i \xi_i^{k-1} G(\xi_i, t) + S_{\text{nucleation},k} + S_{\text{coalescence},k}

where:

- :math:`G` is the growth rate (see `Growth`_);
- :math:`S_{\text{nucleation},k}` is the nucleation source term of the moment :math:`M_k` (see `Nucleation`_);
- :math:`S_{\text{coalescence},k}` is the coalescence source term of the moment :math:`M_k` (see `Coalescence`_).

These phase-space source terms are distinct from the source term :math:`S_c` of the transport in physical space. Each mechanism is described below.

Growth
^^^^^^

The growth moves the abscissas with the growth rate :math:`G`, the velocity of the particle size in phase space, while the weights are unchanged:

.. math::

  \frac{\mathrm{d} \xi_i}{\mathrm{d} t} = G(\xi_i, t)

The trajectories are integrated with an adaptive Runge-Kutta method. Two particular growth rates have simple solutions:

* a constant growth rate :math:`G = a` increases all the sizes by the same amount :math:`a t`;
* a linear growth rate :math:`G = a \xi` multiplies all the sizes by :math:`\exp(a t)`, so that a log-normal distribution stays log-normal, with the mean of the logarithm of the size increased by :math:`a t`, and :math:`M_k(t) = M_k(0) \exp(k a t)`.

Nucleation
^^^^^^^^^^

The nucleation creates particles at the rate :math:`J`, the number of particles created per unit volume and time, whose sizes follow a log-normal distribution of mean :math:`m` and standard deviation :math:`\sigma` [#limpert2001]_ [#marchisio2013]_. Its source term of the moment :math:`M_k` is:

.. math::

  S_{\text{nucleation},k} = J \exp\left(k \mu + \frac{k^2 s^2}{2}\right), \quad s^2 = \ln\left(1 + \frac{\sigma^2}{m^2}\right), \quad \mu = \ln(m) - \frac{s^2}{2}

The standard deviation :math:`\sigma` must be strictly positive: nuclei of a single size would have moments that can only be inverted into a single node of the phase-space quadrature.

Coalescence
^^^^^^^^^^^

The coalescence merges two particles of sizes :math:`\xi_i` and :math:`\xi_j` at the rate given by the kernel :math:`\beta`, into a particle of the same volume, of size :math:`(\xi_i^3 + \xi_j^3)^{1/3}`. The moment :math:`M_3` is therefore conserved, and the source term of the moment :math:`M_k` is [#marchisio2003]_ [#marchisio2003b]_:

.. math::

  S_{\text{coalescence},k} = \frac{1}{2} \sum_{i=1}^{N} \sum_{j=1}^{N} w_i w_j \beta(\xi_i, \xi_j, t) \left[ \left(\xi_i^3 + \xi_j^3\right)^{k/3} - \xi_i^k - \xi_j^k \right]

With a constant kernel :math:`\beta = a`, the coalescence source term of the number density is :math:`S_{\text{coalescence},0} = -a M_0^2 / 2` [#friedlander2000]_.

Time Integration in Phase Space
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The changes of the moments due to the nucleation and the coalescence are integrated with a third-order Runge-Kutta method, and combined with the growth within the phase-space step by a Strang splitting, the default of QMOMKit. This inner splitting is distinct from the splitting of the transport and the phase-space evolution. QMOMKit also provides two first-order alternatives (growth then sources, or sources then growth), which are not exposed as parameters.

The rates of the three mechanisms can depend on the scalars of the degree of freedom, which keep their values at the end of their transport during the whole phase-space step (see :ref:`qmom-operator-splitting`): the models of the generic process do not use them, while those of the lipid nanoparticle production process compute the supersaturation of the lipid from them (see :ref:`qmom-lipid-nanoparticle-production`). If the process couples the scalars to the particles, the scalars are only updated at the end of the phase-space step, with the change of the moments. Without any mechanism enabled, the phase-space quadrature does not evolve and the moments are unchanged, up to the round-off of the inversion.

Realizability
^^^^^^^^^^^^^

Degrees of freedom without particles (:math:`M_0` below :math:`10^{-30}`) have no phase-space quadrature: only the nucleation changes their moments, with its rate integrated by the midpoint rule.

The moments must nevertheless be realizable, i.e. be the moments of a distribution of positive sizes: the simulation stops with an error at the first time step where they cannot be inverted, for example because of the oscillations of the transport near steep gradients. Optionally, QMOMKit may instead reduce the number of nodes of the phase-space quadrature when the moments are close to the boundary of the realizable set.

References
----------
.. [#mcgraw1997] \McGraw, R. (1997). Description of aerosol dynamics by the quadrature method of moments. Aerosol science and Technology, 27(2), 255-265. doi: `10.1080/02786829708965471 <https://doi.org/10.1080/02786829708965471>`_\.

.. [#marchisio2003] \Marchisio, D. L., Pikturna, J. T., Fox, R. O., Vigil, R. D., & Barresi, A. A. (2003). Quadrature method of moments for population‐balance equations. AIChE Journal, 49(5), 1266-1276. doi: `10.1002/aic.690490517 <https://doi.org/10.1002/aic.690490517>`_\.

.. [#limpert2001] \Limpert, E., Stahel, W. A., & Abbt, M. (2001). Log-normal distributions across the sciences: keys and clues. BioScience, 51(5), 341-352. doi: `10.1641/0006-3568(2001)051[0341:LNDATS]2.0.CO;2 <https://doi.org/10.1641/0006-3568(2001)051[0341:LNDATS]2.0.CO;2>`_\.

.. [#marchisio2013] \Marchisio, D. L., & Fox, R. O. (2013). Computational models for polydisperse particulate and multiphase systems. Cambridge University Press. doi: `10.1017/CBO9781139016599 <https://doi.org/10.1017/CBO9781139016599>`_\.

.. [#marchisio2003b] \Marchisio, D. L., Vigil, R. D., & Fox, R. O. (2003). Quadrature method of moments for aggregation–breakage processes. Journal of Colloid and Interface Science, 258(2), 322-334. doi: `10.1016/S0021-9797(02)00054-1 <https://doi.org/10.1016/S0021-9797(02)00054-1>`_\.

.. [#friedlander2000] \Friedlander, S. K. (2000). Smoke, dust, and haze: Fundamentals of aerosol dynamics (2nd ed.). Oxford University Press.
