=============
Void Fraction
=============
In this subsection, all parameters required for the calculation of the void fraction are introduced.

.. code-block:: text

  subsection void fraction
    set mode                       = pcm
    set read dem                   = true
    set dem file name              = dem
    set l2 smoothing length        = 0
    set particle refinement factor = 0
  end

* The ``mode`` parameter allows the user to choose the method for void fraction calculation. Currently, there are two methods implemented. The first one is to calculate the void fraction from `function`. In this case, an additional subsection is required to insert the function such as:

.. code-block:: text

   # in the void fraction subsection
   subsection function
   set Function expression = 0.5 + 0.25*sin(pi*x)*sin(pi*y)
   end
     
If the ``mode`` chosen is ``pcm``, then the void fraction is calculated using the Particle Centered Method. If it is set to ``qcm``, then the void fraction is calculated using the Quadrature Centered Method. If it is set to ``spm``, then the void fraction is calculated using the satellite point method (divided approach). In these methods, the remaining parameters are required:

.. code-block:: text

  # in the void fraction subsection
  set qcm smoothing length         = 0
  set qcm sphere equal cell volume = false
  set qcm filter type              = spherical
  set particle refinement factor   = 0
  set quadrature rule              = gauss
  set n quadrature points          = 0
  set output qcm                   = false
  set project particle velocity    = false


* The ``read dem`` allows us to read an already existing dem simulation result which can be obtained from checkpointing the Lethe-DEM simulation. This is important as the `lethe-fluid-vans` solver requires reading an initial dem triangulation and particle information to simulate flows in the presence of particles. 
* The ``dem_file_name`` parameter specifies the prefix of the dem files that must be read.
* The ``l2 smoothing length`` is a smoothing length used for smoothing the L2 projection of the void fraction to avoid sharp discontinuities which can lead to instabilities in the simulation.
* The ``qcm smoothing length`` :math:`L` sets the size of the QCM kernel. The kernel length is :math:`\ell = L/2`: it is the radius :math:`R` of the averaging sphere for the ``spherical`` filter, the standard deviation :math:`\sigma` for the ``gaussian`` filter and the support radius :math:`H` for the ``wendland_c2`` filter. In other words, :math:`L` is the diameter of the averaging sphere, :math:`2\sigma` for the Gaussian kernel, or the diameter of the support of the Wendland C2 kernel. If this option is used (a value other than 0 is specified), it overrides the default calculation based on the local cell measure.
* The ``qcm sphere equal cell volume`` determines how the kernel length :math:`\ell` is calculated from each cell when the ``qcm smoothing length`` is not used or is set to 0. If it is enabled, :math:`\ell` is the radius of the sphere that has the same volume as the cell in which it is located. If it is disabled, :math:`\ell` is equal to the size of the cell :math:`h_{\Omega}`, the square root of its area in 2D and the cube root of its volume in 3D.
* The ``qcm filter type`` selects the kernel used to project particle contributions onto the mesh in the ``qcm`` method. Three options are available: ``spherical`` (default), ``gaussian`` and ``wendland_c2``. For each particle of radius :math:`r_p` and volume :math:`V_p`, the kernel value at distance :math:`d` from the particle center to a quadrature point is evaluated and then normalized by the sum of all kernel values over the neighbor-cell stencil, each weighted by the volume its quadrature point represents (:math:`w_q|J|`), so that the total particle volume is conserved and a uniform distribution of particles gives a uniform void fraction for any quadrature rule. The meaning of the kernel length :math:`\ell = L/2` depends on the kernel:

  .. list-table::
     :header-rows: 1
     :widths: 20 30 25 25

     * - ``qcm filter type``
       - :math:`\ell = L/2`
       - Support radius
       - Equivalent standard deviation :math:`\sigma_{\mathrm{eq}}` (3D)
     * - ``spherical``
       - radius :math:`R` of the averaging sphere
       - :math:`R + r_p`
       - :math:`R/\sqrt{5} \approx 0.45\,R`
     * - ``gaussian``
       - standard deviation :math:`\sigma`
       - infinite (truncated by the stencil)
       - :math:`\sigma`
     * - ``wendland_c2``
       - support radius :math:`H`
       - :math:`H`
       - :math:`H/\sqrt{15} \approx 0.26\,H`

  The equivalent standard deviation :math:`\sigma_{\mathrm{eq}}` measures the width of a kernel, so that kernels of different shapes can be compared. It is the standard deviation, in each direction, of the kernel seen as a probability density: :math:`\sigma_{\mathrm{eq}}^2 = \frac{1}{n}\int d^2\, k(d)\, \mathrm{d}V`, where :math:`k` is the kernel scaled to a unit integral and :math:`n` is the spatial dimension. For the Gaussian, it is :math:`\sigma` itself. Two kernels with the same :math:`\sigma_{\mathrm{eq}}` spread the particle volume over a similar distance, even if their kernel lengths :math:`\ell` differ. For the spherical kernel, the value is given for :math:`r_p \ll R`.

  * **Spherical** (``spherical``): the kernel is the intersection volume between the particle sphere (radius :math:`r_p`) and an averaging sphere of radius :math:`R = \ell`, centered at the quadrature point. In 3D, for an overlap distance :math:`0 < d < r_p + R`, this is

    .. math::

       K_{\text{sph}}(r_p,R,d) = \frac{\pi\,(r_p + R - d)^2
         \left(d^2 + 2d\,r_p - 3r_p^2 + 2d\,R + 6\,r_p\,R - 3R^2\right)}
         {12\,d}

    and zero when :math:`d \geq r_p + R`, or :math:`V_p` when :math:`d \leq R - r_p`.

  * **Gaussian** (``gaussian``): the kernel is the :math:`n`-dimensional isotropic Gaussian probability density scaled by the particle volume,

    .. math::

       K_{\text{gauss}}(r_p,\sigma,d) = V_p \cdot \frac{1}{(2\pi\sigma^2)^{n/2}}
         \exp\!\left(-\frac{d^2}{2\sigma^2}\right)

    where :math:`n` is the spatial dimension and :math:`\sigma = \ell` is the standard deviation. The Gaussian has non-compact support: contributions outside the QCM neighbor-cell stencil are silently dropped, but the discrete renormalization absorbs the missing mass to preserve conservation. :math:`\sigma` should be chosen small relative to the neighbor-cell stencil reach to avoid bias from the truncation: with the default length :math:`\sigma = h_{\Omega}`, the stencil contains only 55% to 65% of the 3D Gaussian for cubic cells.

  * **Wendland C2** (``wendland_c2``): the kernel is the Wendland C2 function scaled by the particle volume,

    .. math::

       K_{\text{wend}}(r_p,H,d) = V_p \cdot \frac{C_n}{H^n}
         \left(1 - \frac{d}{H}\right)^4 \left(1 + 4\frac{d}{H}\right)

    for :math:`d < H` and zero otherwise, where :math:`H = \ell` is the support radius, :math:`C_2 = 7/\pi` and :math:`C_3 = 21/(2\pi)`. The kernel is twice continuously differentiable and has a compact support: no contribution is truncated as long as :math:`H` does not exceed the size of the neighboring cells. The default length (``qcm smoothing length = 0``) gives :math:`H = h_{\Omega}`, which satisfies this condition. At the same :math:`L`, this kernel is much narrower than the Gaussian: to obtain the same equivalent standard deviation as a Gaussian of standard deviation :math:`\sigma`, use :math:`H \approx 3.9\,\sigma` in 3D.

  See :ref:`qcm-kernel-length` in the theory guide for a comparison of the three kernels and for the constraints on the kernel length.

* The ``quadrature rule`` is only required for the ``qcm``. The parameter allows us to choose the quadrature rule for the calculation of the void fraction. Such quadrature rule dictates the position of the quadrature points in the void fraction calculation. Currently, the implemented quadrature rules are Gauss (``gauss``) and Gauss-Lobatto (``gauss_lobatto``). The default behavior is ``set quadrature rule = gauss``.
* The ``n quadrature points`` is only required for the ``qcm``. The parameter allows us to specify the number of quadrature points to be used in the void fraction calculation. If the number of quadrature points is not specified or it is set to ``0``, the default value will be void_fraction_degree + 1 (in general 2) for the case of Gauss quadrature rule and void_fraction_degree+2 (in general 3) for the case of Gauss-Lobatto quadrature rule.

.. note::
  When the particles are heated by an electromagnetic field (``lethe-fluid-particles`` with the time-harmonic Maxwell solver), the power dissipated by the field is distributed among the particles at the QCM quadrature points. This power equals the absorbed power computed by the time-harmonic Maxwell solver only if both use the same quadrature, that is, with ``set quadrature rule = gauss`` and ``n quadrature points`` equal to the ``electromagnetics test degree`` plus 2. Otherwise, the two powers differ by the quadrature error (see :ref:`particle-microwave-heating`).

* The ``output qcm`` allows us to output the QCM quadrature points and the QCM filter smoothing length for visualization in paraview. Using the cell index, the user can visualize the QCM quadrature points and the QCM filter smoothing length for a selected cell in the mesh. This is done primarily to verify that the cell area is fully covered by the QCM filters and that the filters do not extend beyond the neighboring cell. The radius written for each quadrature point is the kernel length :math:`\ell` (:math:`R`, :math:`\sigma` or :math:`H`). The output file name is ``qcm_quadrature_points`` and it is written in the output folder specified in the ``.prm`` file. This option is only compatible with the ``qcm`` method.
* The ``particle refinement factor`` is only required for the ``spm``. It allows to determine the number of pseudo-particles that we want to divide our particle into. By default, it is set to 0 refinements, and results in no refinement of the original meshed particle (division into 7 particles in 3D). Every additional refinement results in a :math:`2^{dim}` times more particles. The figure below shows how the number of pseudo-particles change with every refinement. Every cell in the particle mesh represents a pseudo-particle in the satellite point method.
* The ``project particle velocity`` allows to project the particle velocity field onto the fluid mesh. This is useful to visualize the particle velocity field in paraview. This option is only compatible with the ``qcm`` method since it relies on the same mechanisms.

.. image:: images/refinement.png
