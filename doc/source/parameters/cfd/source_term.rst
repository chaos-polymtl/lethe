===========
Source Term
===========

If the problem being simulated has a source, it can be added in this section. The default parameters are:

.. code-block:: text

  subsection source term
    subsection fluid dynamics
      set Function expression = 0; 0; 0 #In 2D
      set Function expression = 0; 0; 0; 0 #In 3D
      set enable              = true
    end

    subsection heat transfer
      set Function expression = 0
    end

    subsection tracer
      set Function expression = 0
    end

    subsection cahn hilliard
      set Function expression = 0; 0
    end

    subsection QMOM
      subsection scalars
        set Function expression = 0
      end
      subsection particle distribution
        set type                = none
        set Function expression = 0
      end
    end

    subsection electromagnetics
      subsection electric current density
        set Function expression = 0; 0; 0; 0; 0; 0
      end
      subsection magnetic current density
        set Function expression = 0; 0; 0; 0; 0; 0
      end
    end
  end

.. tip::
  ``Function expression``, used in this subsection (but also in :doc:`./initial_conditions`, :doc:`./analytical_solution`, namely), give access to several tools:

  * define ``Function constants``
  * use :math:`\pi` variable, as ``pi`` or ``Pi``
  * use common functions such as :math:`\sin`, :math:`\cos`
  * use ``if`` statements

  Check the :ref:`ex function` for further help.

* ``subsection fluid dynamics``: defines the parameters for a Navier-Stokes source term. This source term is defined by a ``Function expression`` and can depend on both space and time.

  * In 2D, the first two terms are the source terms for  the :math:`x`, :math:`y` component of the momentum equation. The third term is the mass source term.
  * In 3D, the first three terms are for the :math:`x`, :math:`y` and :math:`z` component of the momentum equation and the fourth term is for the mass source term.
  * The mass source term :math:`m` is added to the continuity equation and its momentum, :math:`m\mathbf{u}`, is added to the momentum equation. The mass source term is not supported by ``lethe-fluid-matrix-free``.

  .. tip::

	For ``subsection fluid dynamics``, each term can depend on both space (``x``, ``y`` and, if 3D, ``z``) and time (``t``). See :ref:`ex function`.

  .. tip::

	If you are using the ``lethe-fluid-matrix-free`` application the usage of a source term significantly affects performance, since it is evaluated at every quadrature point at each time step. If you are not using it, we advise you to disable it explicitly by setting ``enable = false``.

* ``subsection heat transfer``: defines the parameters for a heat source term. This source term is defined by a ``Function expression`` and can depend on both space (``x``, ``y`` and, if 3D, ``z``) and time (``t``). See :ref:`ex function`. With the solvers of the volume-averaged Navier-Stokes equations, it is the heat source per unit volume of fluid: it is multiplied by the void fraction.

* ``subsection tracer``: defines the parameters for the a source term for a tracer. This source term is defined by a ``Function expression`` and can depend on both space (``x``, ``y`` and, if 3D, ``z``) and time (``t``). See :ref:`ex function`.

* ``subsection cahn hilliard``: defines the parameters for a source term in the Cahn-Hilliard equations. This source term is defined by a ``Function expression`` and can depend on both space (``x``, ``y`` and, if 3D, ``z``) and time (``t``). Both the phase order parameter (first component) and chemical potential (second component) can have source terms, hence the two components. See :ref:`ex function`.

* ``subsection QMOM``: defines the source terms of the scalars and of the moments of the quadrature method of moments, in addition to those handled by QMOMKit. The source terms of the moments are the moments of a particle size distribution, whose number density is in :math:`\text{particles} \cdot \text{m}^{-3} \cdot \text{s}^{-1}`. The format of this subsection is described in :doc:`qmom`. 

* ``subsection electromagnetics``: defines the source terms of the time-harmonic Maxwell equations (see :doc:`./time_harmonic_maxwell`).

  * ``subsection electric current density``: externally imposed electric current density :math:`\tilde{\mathbf{J}}`, which enters the dimensionless Ampère law :math:`\nabla \times \tilde{\mathbf{H}} + i \tilde{\omega} \varepsilon_{r,\text{eff}} \tilde{\mathbf{E}} = \tilde{\mathbf{J}}`. It is defined by a ``Function expression`` with six components: the real parts of the :math:`x`, :math:`y` and :math:`z` components, followed by their imaginary parts. It can depend on both space (``x``, ``y`` and ``z``) and time (``t``). See :ref:`ex function`. The electric current density is a phasor: the physical current is :math:`\Re(\mathbf{J}(\mathbf{x}) e^{-i\omega t})`, so its imaginary part sets its phase relative to the other sources. It is given in the dimensionless system of the solver, :math:`\tilde{\mathbf{J}} = (L Z_0/E_0)\,\mathbf{J}`, and it is zero by default.
  * ``subsection magnetic current density``: externally imposed magnetic current density :math:`\tilde{\mathbf{M}}`, which enters the dimensionless Faraday law :math:`\nabla \times \tilde{\mathbf{E}} - i \tilde{\omega} \mu_r \tilde{\mathbf{H}} = -\tilde{\mathbf{M}}`. Its six components follow the same convention as the ``electric current density``. A magnetic current does not exist physically, but it is used as an equivalent source and to impose the electric and magnetic fields independently in verification tests with manufactured solutions. It is given in the dimensionless system of the solver, :math:`\tilde{\mathbf{M}} = (L/E_0)\,\mathbf{M}`, and it is zero by default.


.. _ex function:

Examples of Function Expression
--------------------------------

CFD source term with ``Function constants``:

.. code-block:: text

    subsection fluid dynamics
      set Function constants = A=2.0, B=1.0
      set Function expression = A*y; -B*x; 0
    end

CFD source term varying in time:

.. code-block:: text

    subsection fluid dynamics
        set Function expression = 0; -10*cos(2*pi*t); 0
    end

Heat transfer source term with ``if()`` condition:

.. code-block:: text

    subsection heat transfer
      set Function expression = if(sin(x) > pi, 1, 0)
	# if ( condition , value if true , value if false )
    end

.. note::
  The first parameter in the ``if()`` function is the statement. If this statement is :
    * ``true``, then the function expression takes the second parameter as value
    * ``false``, the function expression takes the third parameter as value.

  In this example, the heat source term will vary within the calculation domain.