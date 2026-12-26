..
  SPDX-FileCopyrightText: Copyright (c) 2022-2026 The Lethe Authors
  SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

=================
Laser Heat Source
=================

If a laser heat source is present in a simulation, it can be added in this section. The default parameters are:

.. code-block:: text

  subsection laser parameters
    set enable                               = false
    set type                                 = gaussian_heat_flux_cls_interface
    set enable angle of incidence dependence = true
    set concentration factor                 = 2.0
    set power                                = 0.0
    set absorptivity                         = 0.5
    set penetration depth                    = 1.0
    set beam radius                          = 0.0
    set start time                           = 0.0
    set end time                             = 1.0
    set beam orientation                     = z-
    set beam rotation angle                  = 0.0
    set beam rotation axis                   = 0.0, 0.0, 1.0

    subsection path
      set Function expression = 0.0; 0.0
    end

    subsection free surface radiation
      set enable                    = false
      set emissivity                = 0.6
      set Tinf                      = 0.0
      set Stefan-Boltzmann constant = 5.6703e-8
    end
  end


* The ``enable`` parameter is set to ``true`` if the problem has a laser heat source term and enables its calculation.

* The ``type`` parameter is set to ``gaussian_heat_flux_cls_interface`` (default) if we assume that the laser behaves as a surface heat flux with a normal irradiation distribution.  If the laser is assumed to have a uniform surface heat flux, the ``type`` can be set at ``uniform_heat_flux_cls_interface``. In both cases, the laser model must be used in conjunction with the :doc:`CLS auxiliary physic <./conservative_level_set>`. The third available laser model is the  ``exponential_decay`` and considers that the laser behaves as a volumetric source. The different models are detailed :ref:`below <LaserTypes>`.

* When ``enable angle of incidence dependence`` is set to ``true`` (by default), the laser heat source is dampened following a factor :math:`\cos(\beta)` when the angle of incidence of the laser with respect to the heated surface :math:`(\beta)` is greater than :math:`0` degrees (i.e. the laser source is not perpendicular to the surface).

  .. figure:: images/angle_of_incidence.svg
    :alt: Schematic of the angle of incidence
    :align: center
    :width: 45%

  .. note::

    The angle of incidence dependence is only implemented for 2 laser types: ``gaussian_heat_flux_cls_interface`` and ``uniform_heat_flux_cls_interface`` (see :ref:`laser types <LaserTypes>`).

* Laser ``concentration factor`` parameter indicates the definition of the beam radius. In almost all the articles, it is assumed equal to :math:`2.0`.

* The ``power`` parameter sets the power of the laser :math:`[ML^2T^{-3}]`.

* The ``absorptivity`` parameter is defined as the fraction of incident radiation that is absorbed by the surface, and it is measured using diffuse reﬂectance spectroscopy (DRS). Generally, a constant value in the range of :math:`0.3`-:math:`0.8` (for welding processes with titanium) is used in the literature. However, recent studies show that it varies with powder particle size distribution and the angle of incidence that changes due to the dynamic melt pool surface [#zhang2019]_.

* The ``penetration depth`` parameter determines the penetration depth of the laser in the simulation domain in the direction of emission.

  .. attention::
    The ``penetration depth`` value should be greater than :math:`0` and it is only taken into account if the laser ``type`` is set to ``exponential_decay``.

* The ``beam radius`` parameter defines the radius of the laser beam.

* The ``start time`` and ``end time`` parameters define the operation time window of the laser.

* The ``beam orientation`` parameter shows the orientation and direction of the laser beam. For instance, if a laser beam is emitted perpendicular to a plane in :math:`x`-:math:`y` coordinates, the orientation of the laser beam will be in the z-direction. Negative (-) or positive (+) defines the direction of the laser beam. For instance if the laser beam is emitted in the negative :math:`z` direction, the value of ``beam orientation`` will be ``z-``.

  .. attention::
      In two-dimensional simulations, the laser beam orientation cannot be in the z-direction.

* The ``beam rotation angle`` and ``beam rotation axis`` parameters allow to rotate the beam axis (given by ``beam orientation``) of an angle :math:`\theta` in radians around the specified rotation axis, described by its tangent vector :math:`\vec{t}_\text{rot}`. It is only available for the ``gaussian_heat_flux_cls_interface`` model, and the ``beam rotation axis`` is only used in 3D simulations. The rotation is performed using the matrix for rotation :math:`R(\vec{t}_\text{rot}, \theta)` following:

  .. math::
    \vec{t}_\text{laser,rot} = R(\vec{t}_\text{rot}, \theta)\vec{t}_\text{laser}
 
  where :math:`\vec{t}_\text{laser}` is the initial beam tangent vector, given by the ``beam orientation`` parameter, and :math:`\vec{t}_\text{laser}` is the rotated one.

* In the ``path`` subsection, the laser scanning path is defined using a ``Function expression``.

----------------------
Free Surface Radiation
----------------------

* ``subsection free surface radiation``: In additive manufacturing simulations, radiation at the interface between the air and the metal is a significant cooling mechanism. When this interface (i.e., free surface) is resolved by the :doc:`conservative_level_set` solver, the ``free surface radiation`` subsection defines the parameters to impose this radiation cooling following the Stefan-Boltzmann law of radiation:

  .. math::
      q_\text{rad} = \epsilon \sigma (T^4 - T_\text{inf}^4)

  * ``enable``: controls if the radiation cooling is enabled. The radiation sink is modulated by the filtered phase indicator gradient norm, :math:`|\nabla \psi|`, in such way that the flux is applied at the interface between the fluids.

    .. warning::
        To apply this radiation cooling, the ``CLS`` parameter must be set to ``true`` in the :doc:`multiphysics` subsection.

  * ``emissivity``, ``Tinf``, and ``Stefan-Boltzmann constant`` are respectively the emissivity :math:`\epsilon` of the surface, the environment temperature :math:`T_\text{inf}`, and the Stefan-Boltzmann constant :math:`\sigma`.

.. _LaserTypes:

-----------
Laser types
-----------

* When the ``type`` is set to ``gaussian_heat_flux_cls_interface`` or ``uniform_heat_flux_cls_interface``, it **must be used in conjunction with the** :doc:`CLS auxiliary physic <./conservative_level_set>`.

  * The ``gaussian_heat_flux_cls_interface`` model is used to apply a gaussian heat flux only at the interface.

    In 3D, this heat flux is given by:
  
    .. math::
      
        q(x,y,z) = \frac{|\nabla \psi| \eta \alpha P}{\pi R^2} \exp{\left(-\eta \frac{r^2}{R^2}\right)} \max\left(0, \vec{n}_\Gamma\cdot \vec{d}_\mathrm{laser}\right)
        
    where :math:`r` is the radial distance from the laser's axis, :math:`|\nabla \psi|` is the :math:`L^2` norm of the filtered phase indicator gradient, :math:`\vec{n}_\Gamma` is the surface unit normal, which points from fluid 0 to fluid 1, and :math:`\vec{d}_\mathrm{laser}` is the unit direction vector of the laser.

    In 2D, the pre-exponential factor accounts for the change in the receiving area (going from a disk of radius :math:`R` in 3D to a line segment of length :math:`2R` in 2D):
    
    .. math::

        q(x,y) = \frac{2|\nabla \psi| \sqrt{\eta\;} \alpha P}{\sqrt{\pi^3} R^2} \exp{\left(-\eta \frac{r^2}{R^2}\right)}\max\left(0, \vec{n}_\Gamma\cdot \vec{d}_\mathrm{laser}\right)
        
    
  * The ``uniform_heat_flux_cls_interface`` model is used to apply a uniform heat flux, given by the expression below, only at the interface.
  
    .. math::
      
        q(x,y,z) = \frac{|\nabla \psi| \alpha P}{\pi R^2}\max\left(0, \vec{n}_\Gamma\cdot \vec{d}_\mathrm{laser}\right)


  .. caution::

    The factor :math:`\max\left(0, \vec{n}_\Gamma\cdot \vec{d}_\mathrm{laser}\right) = \max(0, \cos(\beta))` (with :math:`\beta` the angle of incidence of the laser) is zero on the surfaces that face away from the laser, which are not heated. Fluid 1 must therefore be the irradiated material. This factor is replaced by the value of :math:`1.0` when ``enable angle of incidence dependence`` is set to ``false``.

* When the ``type`` parameter is set to ``exponential_decay``, the exponential model from Liu *et al.* [#liu2018]_ is used to simulate the laser heat source:

  .. math::
      q(x,y,z) = \frac{\eta \alpha P}{\pi R^2 \mu} \exp{\left(-\eta \frac{r^2}{R^2}\right)} \exp{\left(- \frac{|z|}{\mu}\right)}

  where :math:`\eta`, :math:`\alpha`, :math:`P`, :math:`R`, :math:`\mu`, :math:`r`, and :math:`z` denote the concentration factor, absorptivity, laser power, beam radius, penetration depth, radial distance from the laser focal point, and axial distance from the laser focal point, respectively.

  When the ``exponential_decay`` is used in conjunction with the :doc:`CLS auxiliary physic <./conservative_level_set>` the equation takes the following form:

  .. math::
      q(x,y,z) = \frac{\psi \eta \alpha P}{\pi R^2 \mu} \exp{\left(-\eta \frac{r^2}{R^2}\right)} \exp{\left(- \frac{|z|}{\mu}\right)}

  where :math:`\psi` is the filtered phase indicator.

  .. attention::
    In this case, the heat affects the fluid initialized as ``fluid 1``.
    
-----------
References
-----------
.. [#zhang2019] \Z. Zhang *et al.*, “3-Dimensional heat transfer modeling for laser powder-bed fusion additive manufacturing with volumetric heat sources based on varied thermal conductivity and absorptivity,” *Opt. Laser Technol.*, vol. 109, pp. 297–312, Jan. 2019, doi: `10.1016/j.optlastec.2018.08.012 <https://doi.org/10.1016/j.optlastec.2018.08.012>`_\.

.. [#liu2018] \S. Liu, H. Zhu, G. Peng, J. Yin, and X. Zeng, “Microstructure prediction of selective laser melting AlSi10Mg using finite element analysis,” *Mater. Des.*, vol. 142, pp. 319–328, Mar. 2018, doi: `10.1016/j.matdes.2018.01.022 <https://doi.org/10.1016/j.matdes.2018.01.022>`_\.
