.. _qmom-lipid-nanoparticle-production:

=============================
Lipid Nanoparticle Production
=============================

With the lipid nanoparticle production process, the nucleation, growth and coalescence follow the models of Shin et al. [#shin2025]_, whose parameters are in the ``lipid nanoparticle production`` subsection of :doc:`../../../parameters/cfd/qmom`. The generic ``nucleation``, ``growth`` and ``coalescence`` subsections are ignored, but each mechanism is still enabled by its ``enable`` parameter. The two scalars are the ethanol concentration :math:`c_e` and the free lipid concentration :math:`C`, both in :math:`\text{kg} \cdot \text{m}^{-3}`.

Solubility and Supersaturation
------------------------------

At every degree of freedom, the organic (ethanol) volume fraction is :math:`\phi_o = c_e / \rho_o`, clipped to :math:`[0, 1]`, and the aqueous volume fraction is :math:`\phi_a = 1 - \phi_o`. The mole fraction solubility :math:`x` of the lipid in the mixture, its solubility :math:`C_\infty` and the supersaturation :math:`S` are:

.. math::

  \ln x = \phi_a \ln x_a + \phi_o \ln x_o, \quad C_\infty = \frac{M_l x}{1 - x} \left(\frac{\phi_a \rho_a}{M_a} + \frac{\phi_o \rho_o}{M_o}\right), \quad S = \frac{\max(C, 0)}{C_\infty}

where:

- :math:`x` is the mole fraction solubility of the lipid in the mixture;
- :math:`x_a` and :math:`x_o` are the mole fraction solubilities of the lipid in the aqueous and organic phases;
- :math:`\rho_a` and :math:`\rho_o` are the densities of the aqueous and organic phases (:math:`\text{kg} \cdot \text{m}^{-3}`);
- :math:`M_a` and :math:`M_o` are the molar masses of the aqueous and organic phases (:math:`\text{kg} \cdot \text{mol}^{-1}`);
- :math:`M_l` is the molar mass of the lipid (:math:`\text{kg} \cdot \text{mol}^{-1}`);
- :math:`C_\infty` is the solubility of the lipid in the mixture (:math:`\text{kg} \cdot \text{m}^{-3}`);
- :math:`C` is the free lipid concentration (:math:`\text{kg} \cdot \text{m}^{-3}`);
- :math:`S` is the supersaturation.

The capillary length is :math:`\alpha = 4 \gamma v_m / (k_B T)`, where :math:`\gamma` is the surface tension, :math:`v_m` the molecular volume of the lipid, :math:`k_B` the Boltzmann constant and :math:`T` the operating temperature.

Growth
------

The growth rate is driven by the difference between the supersaturation and the equilibrium supersaturation of a particle of size :math:`\xi`, given by the Gibbs-Thomson relation. It is clipped at zero: particles smaller than their equilibrium size do not dissolve.

.. math::

  G = \max\left(k_g \xi C_\infty \left(S - S^*\right), 0\right), \quad S^* = \exp(\alpha / \xi)

where:

- :math:`G` is the growth rate;
- :math:`k_g` is the growth factor;
- :math:`\xi` is the particle size;
- :math:`C_\infty` is the solubility of the lipid in the mixture;
- :math:`S` is the supersaturation;
- :math:`S^*` is the equilibrium supersaturation of a particle of size :math:`\xi`: particles grow when :math:`S > S^*`. Their dissolution when :math:`S < S^*` is not modeled: since :math:`S^*` diverges as :math:`\xi` goes to zero, the nuclei smaller than the critical size would shrink to zero in a finite time, which the moments cannot represent;
- :math:`\alpha` is the capillary length.

This growth rate is limited by the integration of the lipids at the surface of the particles (``growth limitation = surface_integration``). With ``growth limitation = surface_integration_and_diffusion``, the free lipids must also diffuse to a particle before they integrate at its surface. The integration gives :math:`G = k_g \xi (C_s - C_\text{eq})`, where :math:`C_s` is the free lipid concentration at the surface of the particle and :math:`C_\text{eq} = C_\infty S^*` its equilibrium concentration. For a spherical particle, whose mass grows as :math:`\rho_l (\pi / 2) \xi^2 G`, the quasi-steady diffusion of the free lipids gives the mass flux :math:`2 \pi \xi D (C - C_s)`, hence :math:`G = 4 D (C - C_s) / (\rho_l \xi)`. Eliminating :math:`C_s`:

.. math::

  G = \max\left(\frac{k_g \xi C_\infty \left(S - S^*\right)}{1 + k_g \rho_l \xi^2 / (4 D)}, 0\right)

where:

- :math:`D` is the diffusivity of the free lipids in the mixture;
- :math:`\rho_l` is the density of the lipid in the particles.

The diffusion limits the growth of the particles larger than :math:`\xi_c = \sqrt{4 D / (k_g \rho_l)}` (about 0.25 µm with the default parameters): their growth rate decreases as :math:`1 / \xi` instead of increasing as :math:`\xi`, so their size grows as the square root of time instead of exponentially.

Nucleation
----------

Nucleation only happens in a supersaturated mixture (:math:`S > 1`). The nucleation source term of the moment :math:`M_k` in phase space (see :ref:`qmom-phase-space-evolution`) is the nucleation rate multiplied by the moment of order :math:`k` of a kernel centered on the critical size:

.. math::

  S_{\text{nucleation},k} = J \int_0^\infty \xi^k f(\xi) \, \mathrm{d} \xi, \quad J = A \exp\left(-\frac{16 \pi \gamma^3 v_m^2}{3 (k_B T)^3 (\ln S)^2}\right), \quad L_c = \frac{\alpha}{\ln S}

where:

- :math:`S_{\text{nucleation},k}` is the nucleation source term of the moment :math:`M_k` (:math:`\text{m}^{k-3} \cdot \text{s}^{-1}`);
- :math:`f` is the kernel of the sizes of the nuclei (:math:`\text{m}^{-1}`);
- :math:`J` is the nucleation rate (:math:`\text{m}^{-3} \cdot \text{s}^{-1}`);
- :math:`A` is the nucleation factor;
- :math:`\gamma` is the surface tension;
- :math:`v_m` is the molecular volume of the lipid;
- :math:`k_B` is the Boltzmann constant;
- :math:`T` is the operating temperature;
- :math:`S` is the supersaturation;
- :math:`L_c` is the critical size;
- :math:`\alpha` is the capillary length.

The kernel is a log-normal distribution whose mean is the critical size :math:`L_c` and whose standard deviation is the nuclei standard deviation :math:`\sigma_n`:

.. math::

  f(\xi) = \frac{1}{\xi s \sqrt{2 \pi}} \exp\left(-\frac{(\ln \xi - \mu)^2}{2 s^2}\right), \quad s^2 = \ln\left(1 + \frac{\sigma_n^2}{L_c^2}\right), \quad \mu = \ln L_c - \frac{s^2}{2}

where :math:`\mu` and :math:`s` are the mean and standard deviation of :math:`\ln \xi`. The nucleation source term of the moment :math:`M_k` is therefore:

.. math::

  S_{\text{nucleation},k} = J \exp\left(k \mu + \frac{k^2 s^2}{2}\right)

Coalescence
-----------

Two colliding particles of sizes :math:`\xi_1` and :math:`\xi_2` merge, at the rate given by the coalescence kernel :math:`\beta(\xi_1, \xi_2)`, into a particle of the same volume, of size :math:`\sqrt[3]{\xi_1^3 + \xi_2^3}`. The coalescence source term of the population balance equation is the difference between the birth term :math:`B_c` and the death term :math:`D_c` [#shin2025]_:

.. math::

  B_c(\xi) = \frac{\xi^2}{2} \int_0^\xi \frac{\beta\left(\sqrt[3]{\xi^3 - \lambda^3}, \lambda\right) n\left(\sqrt[3]{\xi^3 - \lambda^3}\right) n(\lambda)}{\left(\xi^3 - \lambda^3\right)^{2/3}} \mathrm{d} \lambda, \quad D_c(\xi) = n(\xi) \int_0^\infty \beta(\xi, \lambda) n(\lambda) \mathrm{d} \lambda

where:

- :math:`B_c` and :math:`D_c` are the birth and death terms of the coalescence (:math:`\text{m}^{-4} \cdot \text{s}^{-1}`);
- :math:`n` is the number density function of the particle sizes (:math:`\text{m}^{-4}`);
- :math:`\beta` is the coalescence kernel (:math:`\text{m}^3 \cdot \text{s}^{-1}`);
- :math:`\lambda` is the size of one of the colliding particles. In the birth term, :math:`\xi` is the size of the new particle, formed by the colliding particles :math:`\xi_1 = \sqrt[3]{\xi^3 - \lambda^3}` and :math:`\xi_2 = \lambda`, since :math:`\xi_1^3 + \xi_2^3 = \xi^3`. In the death term, the colliding particles are :math:`\xi_1 = \xi` and :math:`\xi_2 = \lambda`.

The coalescence source term of the moment :math:`M_k` in phase space (see :ref:`qmom-phase-space-evolution`) is the moment of order :math:`k` of this source term. With the phase-space quadrature of the degree of freedom, of :math:`N` nodes of weights :math:`w_i` and abscissas :math:`\xi_i`, i.e. :math:`n(\xi) \approx \sum_i w_i \delta(\xi - \xi_i)`, it becomes:

.. math::

  S_{\text{coalescence},k} = \int_0^\infty \xi^k \left(B_c(\xi) - D_c(\xi)\right) \mathrm{d} \xi \approx \frac{1}{2} \sum_{i=1}^{N} \sum_{j=1}^{N} w_i w_j \beta(\xi_i, \xi_j) \left[ \left(\xi_i^3 + \xi_j^3\right)^{k/3} - \xi_i^k - \xi_j^k \right]

The moment :math:`M_3`, proportional to the volume of the particles, is therefore conserved.

The coalescence kernel is the Smoluchowski kernel of the Brownian collisions times an attachment efficiency, the inverse of the Fuchs stability ratio limited by the PEG factor:

.. math::

  \beta(\xi_1, \xi_2) = \frac{2 k_B T (\xi_1 + \xi_2)^2}{3 \mu \xi_1 \xi_2} \min\left(\frac{k_{PEG}}{W}, k_{PEG}\right), \quad W = r_s \int_0^\infty \frac{\exp\left(\Phi(a) / (k_B T)\right)}{(a + r_s)^2} \mathrm{d} a

where:

- :math:`\mu` is the viscosity of the mixture (:math:`\text{Pa} \cdot \text{s}`);
- :math:`k_{PEG}` is the PEG factor, which accounts for the steric repulsion of the PEG lipids;
- :math:`W` is the Fuchs stability ratio;
- :math:`r_s = (\xi_1 + \xi_2) / 2` is the sum of the radii of the particles;
- :math:`a` is the distance between the surfaces of the particles;
- :math:`\Phi` is the DLVO interaction potential, the sum of the van der Waals attraction and of the electrostatic repulsion of the particles.

Consumption of the Free Lipids
------------------------------

The nucleation and growth of the particles consume and release free lipids. At the end of the phase-space step, the free lipid concentration of every degree of freedom loses the mass of lipid gained by its particles (end of step 2 of :ref:`qmom-operator-splitting`):

.. math::

  C \leftarrow C - \rho_l k_v \left(M_3 - M_3^0\right)

where:

- :math:`C` is the free lipid concentration, at the end of its transport in physical space before the update;
- :math:`\rho_l` is the density of the lipid in the particles (:math:`\text{kg} \cdot \text{m}^{-3}`);
- :math:`k_v` is the volume shape factor;
- :math:`M_3` is the third moment of the size distribution at the end of the step;
- :math:`M_3^0` is the moment :math:`M_3` at the beginning of the phase-space step, i.e. at the end of its transport in physical space.

This update is applied to the nodal values of the finite element, i.e. at the support point of every degree of freedom, and not at the physical-space quadrature points. :math:`C`, :math:`M_3` and :math:`M_3^0` are the values at each support point, and the degrees of freedom are updated independently of each other.

The ethanol concentration is not changed by the phase-space step: the particles do not exchange ethanol with the mixture, so it only changes by its transport in physical space (see :ref:`qmom-operator-splitting`).

.. note::
    Since the supersaturation is constant during the phase-space step, a time step that is too large for the kinetics consumes more free lipids than available: the simulation then stops with an error, and the time step must be reduced.

References
----------
.. [#shin2025] Shin, Devos, Udepurkar, Inguva, Myerson and Braatz, "Mechanistic modeling of lipid nanoparticle (LNP) precipitation via population balance equations (PBEs)", Chemical Engineering Journal 523 (2025) 167786. doi: `10.1016/j.cej.2025.167786 <https://doi.org/10.1016/j.cej.2025.167786>`_
