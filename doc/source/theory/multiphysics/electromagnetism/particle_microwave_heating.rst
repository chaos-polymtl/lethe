.. _particle-microwave-heating:

=========================================
Microwave Heating of Unresolved Particles
=========================================

In unresolved CFD-DEM simulations with thermal particles (``lethe-fluid-particles`` and ``lethe-fluid-particles-matrix-free`` with ``solver type = dem_mp``), the time-harmonic Maxwell equations are solved in the fluid-particle mixture, whose electromagnetic properties are given by an effective medium model (see :ref:`effective medium models`). The power dissipated in the mixture is given to the particles as a heat source, which the DEM integrates in time with the temperature equation of each particle. This page describes how this power is shared between the particles.

The effective properties depend on the void fraction and on the temperature. Since the energy equation of the fluid is not solved, both phases are evaluated at the temperature of the particles projected on the mesh with the Quadrature Centered Method (QCM).

Particle Contributions at the Quadrature Points
-----------------------------------------------

The power is shared at the quadrature points :math:`\mathbf{x}_q` of the QCM (see :ref:`unresolved-cfd-dem-void-fraction`). The figure below shows the quantities involved.

.. figure:: images/qcm_schematic.svg
   :width: 100%
   :align: center

   Left: cell :math:`K`, the cells :math:`\mathcal{N}(K)` that share a vertex with it, and the averaging sphere :math:`\Omega_g` of radius :math:`r_0` (the kernel length) centered at a quadrature point :math:`\mathbf{x}_q` of :math:`K`. Right: zoom on :math:`K`, with its :math:`2 \times 2` Gauss points and the volume :math:`J_q` that :math:`\mathbf{x}_q` represents. Particle :math:`i` is cut by the sphere and particle :math:`j` lies entirely inside it.

The kernel value :math:`\mathcal{V}_{iq}` of particle :math:`i` at :math:`\mathbf{x}_q` is the weighted volume of the particle inside the averaging sphere for the kernel (:math:`\mathcal{V}_{jq} = V_{\mathrm{p},j} g(\lVert \mathbf{x}_q - \mathbf{x}_j \rVert)` in the figure, with :math:`g` being the kernel function). With :math:`J_q = w_q|J|`, the weighted Jacobian determinant of the transformation from the reference element to the physical element, the contribution of particle :math:`i` to the solid fraction at :math:`\mathbf{x}_q` is:

.. math::
    \phi_{iq} = \frac{V_{\mathrm{p},i}\, \mathcal{V}_{iq}}{\sum_{q'} \mathcal{V}_{iq'} J_{q'}} = V_{\mathrm{p},i}\, k_r(\lVert \mathbf{x}_q - \mathbf{x}_i \rVert)

where the sum runs over the quadrature points of the cell of the particle and of its neighboring cells, and :math:`k_r` is the weighting kernel of the unresolved CFD-DEM theory (see :ref:`unresolved-cfd-dem-void-fraction`). It follows that the void fraction is :math:`\varepsilon_f(\mathbf{x}_q) = 1 - \sum_i \phi_{iq}`, and :math:`\sum_q \phi_{iq} J_q = V_{\mathrm{p},i}`.

Dissipated Power
----------------

The power dissipated in the volume :math:`J_q` is:

.. math::
    P_q = \frac{\omega}{2} \left( \varepsilon_0\, \varepsilon''_\mathrm{eff}(\mathbf{x}_q)\, |\mathbf{E}(\mathbf{x}_q)|^2 + \mu_0\, \mu''_\mathrm{eff}(\mathbf{x}_q)\, |\mathbf{H}(\mathbf{x}_q)|^2 \right) J_q

where :math:`\omega` is the angular frequency, :math:`\varepsilon_0` and :math:`\mu_0` are the vacuum permittivity and permeability, and :math:`\varepsilon''_\mathrm{eff}` and :math:`\mu''_\mathrm{eff}` are the imaginary parts of the effective relative permittivity :math:`\varepsilon_{r,\mathrm{eff}} = \varepsilon_r + i\sigma_r` and permeability :math:`\mu_{r,\mathrm{eff}}` of the mixture. The fields :math:`\mathbf{E}` and :math:`\mathbf{H}` are those of the last solution of the time-harmonic Maxwell equations, and the effective properties are evaluated with the current void fraction and particle temperature.

Sharing Between the Particles
-----------------------------

The power :math:`P_q` is shared between the particles that contribute to the solid fraction at :math:`\mathbf{x}_q`. Particle :math:`i` receives:

.. math::
    Q_i = \sum_q \frac{w_{iq}}{W_q} P_q, \qquad W_q = \sum_j w_{jq}

with the weight:

.. math::
    w_{iq} = \left( \varepsilon_0\, \varepsilon''_i\, |\mathbf{E}(\mathbf{x}_q)|^2 + \mu_0\, \mu''_i\, |\mathbf{H}(\mathbf{x}_q)|^2 \right) \phi_{iq}

where :math:`\varepsilon''_i` and :math:`\mu''_i` are the imaginary parts of the relative permittivity (conductivity included) and permeability of the dispersed phase at the temperature :math:`T_i` of particle :math:`i`. The weight is thus proportional to the power per unit volume that the material of the particle would dissipate in the fields at :math:`\mathbf{x}_q`, times its contribution to the solid fraction at this point. If the particles around :math:`\mathbf{x}_q` have the same properties, each one receives its share of the solid fraction, :math:`\phi_{iq} / \sum_j \phi_{jq}`.

Summing over the particles gives:

.. math::
    \sum_i Q_i = \sum_{q,\, W_q > 0} P_q

The power is therefore conserved, except at the quadrature points that no particle covers (:math:`W_q = 0`), where the void fraction can still be smaller than one because of its projection on the finite element space. This power is lost. It is reported, with the energy balance of the particles, by the ``calculate particle energy balance`` parameter (see :doc:`../../../parameters/cfd/post_processing`).

:math:`\sum_q P_q` is equal, to the quadrature accuracy, to the power absorbed by the mixture calculated by the time-harmonic Maxwell solver.

Algorithm
---------

The heat sources are calculated at every CFD time step, after the void fraction and the time-harmonic Maxwell equations, including the time steps where the coupling strategy does not solve the Maxwell equations again. The algorithm is as follows:

#. For each quadrature point of the locally owned cells, :math:`P_q` and :math:`W_q` are calculated. The powers per unit weight:

   .. math::
       R^E_q = \varepsilon_0 |\mathbf{E}(\mathbf{x}_q)|^2 P_q / W_q, \qquad \text{and} \qquad R^H_q = \mu_0 |\mathbf{H}(\mathbf{x}_q)|^2 P_q / W_q,

   are stored, and are zero if :math:`W_q = 0`.

#. For each locally owned particle, the heat source is:

   .. math::
       Q_i = \varepsilon''_i \sum_q \phi_{iq} R^E_q + \mu''_i \sum_q \phi_{iq} R^H_q

   where the sums run over the quadrature points of the cell of the particle and of its neighboring cells.

#. :math:`Q_i` is added to the heat source of the particle, which the DEM integrates at each DEM time step of the CFD time step.

.. warning::
    The heat source of the particles requires the QCM for the void fraction, a lossless fluid (since all the dissipated power is given to the particles), and an ``electromagnetic scaling type`` other than ``none``, so that :math:`P_q` is a power. Periodic boundaries are not supported.
