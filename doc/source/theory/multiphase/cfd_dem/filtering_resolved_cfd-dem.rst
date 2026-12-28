..
  SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
  SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

==================================
Filtering Resolved CFD-DEM Results
==================================

A resolved CFD-DEM simulation (see :doc:`resolved_cfd-dem`) describes the flow between the particles, whereas an unresolved CFD-DEM model (see :doc:`unresolved_cfd-dem`) describes fields averaged over a region that contains several particles. To develop the closures of an unresolved model from a resolved simulation, the resolved flow must be averaged with the operator that defines the Volume-Averaged Navier-Stokes equations. The ``lethe-fluid-sharp-filter`` application applies this operator to a snapshot of ``lethe-fluid-sharp`` (see :doc:`../../../parameters/sharp-immersed-boundary/anderson-jackson-filter`).

Phase Averages
--------------

Anderson and Jackson [#anderson1967]_ define the local averages with a radial kernel :math:`g` of unit integral. Let :math:`I_f` be the indicator of the fluid, equal to one in the fluid and to zero in the particles. For a filter centered at :math:`\mathbf{x}`, the mass of the kernel in the domain :math:`\Omega`, the volume of fluid in the kernel and the phase averages of the velocity and of the pressure are:

.. math::
    M(\mathbf{x}) &= \int_\Omega g(\lVert \mathbf{x}-\mathbf{y} \rVert) \, \mathrm{d}\mathbf{y} \\
    E(\mathbf{x}) &= \int_\Omega I_f(\mathbf{y}) \, g(\lVert \mathbf{x}-\mathbf{y} \rVert) \, \mathrm{d}\mathbf{y} \\
    \bar{\mathbf{u}}_f(\mathbf{x}) &= \frac{1}{E(\mathbf{x})} \int_\Omega I_f(\mathbf{y}) \, \mathbf{u}(\mathbf{y}) \, g(\lVert \mathbf{x}-\mathbf{y} \rVert) \, \mathrm{d}\mathbf{y} \\
    \bar{p}_f(\mathbf{x}) &= \frac{1}{E(\mathbf{x})} \int_\Omega I_f(\mathbf{y}) \, p(\mathbf{y}) \, g(\lVert \mathbf{x}-\mathbf{y} \rVert) \, \mathrm{d}\mathbf{y}

The phase averages are undefined where the kernel does not contain any fluid.

Away from the boundaries of the domain, :math:`M = 1`, and the volume fractions of the fluid and of the solid are :math:`\varepsilon_f = E` and :math:`\varepsilon_s = M - E`. Since the numerical value of :math:`M` differs from one by the quadrature error of the kernel, both are divided by it, so that they sum to one. Across a periodic boundary, the kernel covers the periodic images of the domain, and its support can be larger than the period.

The integral of :math:`\varepsilon_s` over a periodic domain is the volume of the particles, because the integral of the kernel is one. The application prints both to verify the filter.

.. note::

  The gradient of a phase average is not the phase average of the gradient. The two differ by an integral over the surface of the particles within the kernel, from which the interphase momentum exchange terms of the volume-averaged equations originate. The application writes the gradient of :math:`\bar{\mathbf{u}}_f`.

Kernels
~~~~~~~

The kernels have a support of radius :math:`R`, beyond which they are zero:

* ``spherical``: :math:`g` is the inverse of the volume of the ball of radius :math:`R` in :math:`d` dimensions;
* ``wendland_c2``: :math:`g` is the function :math:`W` of support radius :math:`H=R` defined in :doc:`unresolved_cfd-dem`;
* ``gaussian``: the Gaussian of standard deviation :math:`\sigma` is truncated at :math:`R = c \, \sigma` and divided by the fraction :math:`m_d` of its integral that it keeps, which is only 97% in 3D for :math:`c=3`:

.. math::
    g(r) = \frac{\exp\left(-r^2 / 2\sigma^2\right)}{(2\pi\sigma^2)^{d/2} \, m_d}, \qquad
    m_2 = 1 - e^{-c^2/2}, \qquad
    m_3 = \mathrm{erf}\left(\frac{c}{\sqrt{2}}\right) - \sqrt{\frac{2}{\pi}} \, c \, e^{-c^2/2}

The standard deviations of the three kernels are compared in :ref:`qcm-kernel-length`.

Treatment of the Boundaries
~~~~~~~~~~~~~~~~~~~~~~~~~~~

Where the kernel reaches a boundary that is not periodic, :math:`M < 1`: a part :math:`1-M` of the kernel lies outside of the domain. It is attributed to the walls, where the velocity :math:`\mathbf{u}_w` is imposed, in proportion to the integral of the kernel over the walls :math:`\Gamma_w` and over all the non-periodic boundaries :math:`\Gamma`:

.. math::
    E_w(\mathbf{x}) = \left(1 - M(\mathbf{x})\right) \frac{\int_{\Gamma_w} g \, \mathrm{d}S}{\int_{\Gamma} g \, \mathrm{d}S}

If ``extend velocity beyond walls`` is enabled, this part of the kernel is filled with fluid moving at the average velocity of the walls:

.. math::
    \varepsilon_f = E + E_w, \qquad
    \bar{\mathbf{u}}_f = \frac{1}{E + E_w} \left( \int_\Omega I_f \, \mathbf{u} \, g \, \mathrm{d}\mathbf{y} + E_w \, \frac{\int_{\Gamma_w} \mathbf{u}_w \, g \, \mathrm{d}S}{\int_{\Gamma_w} g \, \mathrm{d}S} \right)

The product :math:`\varepsilon_f \bar{\mathbf{u}}_f` is thus the flux of fluid seen by the kernel, and :math:`\varepsilon_f + \varepsilon_s = 1` near the walls. The pressure and the solid volume fraction are not modified. If the option is disabled, :math:`E_w = 0` and the averages are those of the truncated kernel.

If ``normalize at domain boundaries`` is enabled, the volume fractions are also divided by their sum :math:`M + E_w` near the boundaries. The phase averages do not depend on this option.

.. warning::

  The gradient of the filtered velocity is underestimated within a distance :math:`R` of the walls. For a linear velocity profile, the gradient of the filtered velocity on the wall is half of the exact one if the fluid is extended beyond the walls. Otherwise, it is 37% of the exact one with the Gaussian and Wendland kernels, and 44% (3D) or 46% (2D) with the spherical kernel.

Discretization
--------------

The filtered fields are finite element fields of the degree of the velocity, defined on the mesh of the simulation. The filter centers are their nodes, except the hanging nodes, whose values are interpolated.

The integrals are computed with a Gauss quadrature in every cell. Their accuracy depends on the number of quadrature points within the support of the kernel and on the smoothness of the kernel. The error is the largest for the spherical kernel, which is discontinuous. It is the smallest for the Wendland kernel, provided that its support radius covers more than three cells.

The indicator of the fluid is discontinuous in the cells cut by the particles. The cells are classified with the signed distance :math:`\phi` to each particle, which varies by at most the distance between two points. If :math:`r` is the radius of a ball that encloses the cell, and :math:`\mathbf{c}` its center:

* the cell is in the particle if :math:`\phi(\mathbf{c}) < -r`;
* the cell is outside of the particle if :math:`\phi(\mathbf{c}) > r`;
* otherwise, the cell may be cut. It is integrated with a Gauss quadrature repeated on a regular subdivision of the cell, and the sign of :math:`\phi` gives the value of the indicator at every quadrature point.

Parallel Algorithm
------------------

The support of the kernel can cover many subdomains, but a process only knows the solution in its own cells and in one layer of ghost cells. The positions of the filter centers are therefore exchanged rather than the solution:

1. Every process describes its cells with a few bounding boxes, which are shared with all the processes.
2. Every process sends its filter centers and their periodic images to the processes whose boxes are within the distance :math:`R`.
3. Every process integrates its own cells once. The quadrature points of neighboring cells are gathered in batches, and an R-tree gives the filter centers to which a batch contributes.
4. The partial integrals are returned to the owners of the filter centers, which sum them and calculate the filtered fields.

The cost is dominated by the evaluations of the kernel. It is proportional to the number of filter centers times the number of quadrature points within the support of the kernel, i.e. to :math:`(R/h)^d` for each filter center, where :math:`h` is the size of the cells.

References
----------

.. [#anderson1967] \T. B. Anderson and R. Jackson, “Fluid Mechanical Description of Fluidized Beds. Equations of Motion,” *Ind. Eng. Chem. Fundam.*, vol. 6, no. 4, pp. 527–539, Nov. 1967, doi: `10.1021/i160024a007 <https://doi.org/10.1021/i160024a007>`_\.
