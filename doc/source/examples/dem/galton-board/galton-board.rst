==================================
Galton Board
==================================

This example simulates a `Galton board <https://en.wikipedia.org/wiki/Galton_board>`_: particles fall through staggered rows of pegs and pile up in bins, where they form a bell-shaped distribution.


----------------------------------
Features
----------------------------------

- Solvers: ``lethe-particles``
- Three-dimensional problem
- Static obstacles modeled with solid objects
- `Gmsh <https://gmsh.info/>`_ meshes generated with Python
- Animation rendered with `Blender <https://www.blender.org/>`_


----------------------------
Files Used in This Example
----------------------------

All files mentioned below are located in the example's folder (``examples/dem/3d-galton-board``).

- Dimensions of the board, used by all the scripts: ``board_params.py``
- Parameter file: ``galton-board.prm``
- Script to generate the meshes of the solid objects: ``generate_meshes.py``
- Script to plot the distribution of the particles: ``plot_distribution.py``
- Script to render the animation: ``render_galton_board.py``


-----------------------
Description of the Case
-----------------------

The board is :math:`300 \ \text{mm}` wide and :math:`18 \ \text{mm}` thick. A funnel guides :math:`5000` particles with a diameter of :math:`3 \ \text{mm}` toward the center of the board. The particles then cross 9 staggered rows of pegs, which have a diameter of :math:`12 \ \text{mm}` and are :math:`20 \ \text{mm}` apart, and fall into 15 bins.

.. figure:: images/galton-board-schematic.svg
    :width: 80%
    :alt: Schematic of the Galton board
    :align: center

    Front view of the Galton board.

In an ideal board, each row moves a particle by half the distance between two pegs (:math:`s/2 = 10 \ \text{mm}`), to the left or to the right with the same probability. The top row is an exception: the particles fall through the gap at its center, right below the funnel, without being deflected. After the :math:`n = 8` other rows, the position of the particles follows a binomial distribution, which is close to a Gaussian with a mean of zero and a standard deviation of:

.. math::
    \sigma = \frac{s}{2}\sqrt{n} = 28.3 \ \text{mm}


--------------
Parameter File
--------------

Mesh
~~~~

The background mesh is a simple box. The pegs, the funnel, and the dividers are not part of it.

.. code-block:: text

    subsection mesh
      set type           = dealii
      set grid type      = subdivided_hyper_rectangle
      set grid arguments = 33, 51, 3 : -0.15, 0, 0 : 0.15, 0.457224, 0.018 : true
    end

Solid Objects
~~~~~~~~~~~~~

The pegs, the funnel, and the dividers are three `solid objects <../../../parameters/dem/solid_objects.html>`_, each with its own surface mesh. The background mesh therefore does not need to conform to their shape, and its cells can remain larger than the particles. The solid objects do not move, since their velocity is zero by default.

.. code-block:: text

    subsection solid objects
      subsection solid surfaces
        set number of solids = 3
        subsection solid object 0
          subsection mesh
            set type      = gmsh
            set file name = pegs.msh
            set simplex   = true
          end
          set output solid object = true
        end
        subsection solid object 1
          subsection mesh
            set type      = gmsh
            set file name = funnel.msh
            set simplex   = true
          end
          set output solid object = true
        end
        subsection solid object 2
          subsection mesh
            set type      = gmsh
            set file name = dividers.msh
            set simplex   = true
          end
          set output solid object = true
        end
      end
    end

Insertion Info
~~~~~~~~~~~~~~

The particles are inserted in batches above the funnel. The insertion box holds 312 particles, fewer than the 400 requested, so each batch contains at most 312 particles. A batch is inserted every :math:`0.15 \ \text{s}`, which gives the previous one enough time to fall out of the box.

.. code-block:: text

    subsection insertion info
      set insertion method                               = volume
      set inserted number of particles at each time step = 400
      set insertion frequency                            = 7500
      set insertion box points coordinates               = -0.06, 0.41, 0.004 : 0.06, 0.44, 0.014
      set insertion distance threshold                   = 1.5
      set insertion maximum offset                       = 0.1
      set insertion prn seed                             = 20
    end

Lagrangian Physical Properties
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The particles have the density of glass, but a much lower Young's modulus, which allows a larger time step. The high restitution coefficients make the particles bounce on the pegs.

.. code-block:: text

    subsection lagrangian physical properties
      set g                        = 0, -9.81, 0
      set number of particle types = 1
      subsection particle type 0
        set size distribution type            = uniform
        set diameter                          = 0.003
        set number of particles               = 5000
        set density particles                 = 2500
        set young modulus particles           = 1e6
        set poisson ratio particles           = 0.3
        set restitution coefficient particles = 0.9
        set friction coefficient particles    = 0.3
        set rolling friction particles        = 0.1
      end
      set young modulus wall           = 1e6
      set poisson ratio wall           = 0.3
      set restitution coefficient wall = 0.85
      set friction coefficient wall    = 0.3
      set rolling friction wall        = 0.1
    end

Simulation Control
~~~~~~~~~~~~~~~~~~

The simulation lasts :math:`10 \ \text{s}`, after which all the particles have settled in the bins. The results are written every :math:`0.01 \ \text{s}` to obtain a smooth animation.

.. code-block:: text

    subsection simulation control
      set time step         = 2e-5
      set time end          = 10
      set log frequency     = 500
      set output frequency  = 500
      set output path       = ./output/
      set output name       = galton-board
      set output boundaries = true
    end


----------------------
Running the Simulation
----------------------

First, generate the meshes of the solid objects. The script requires the Gmsh Python module (``pip install gmsh``):

.. code-block:: text
  :class: copy-button

  python3 generate_meshes.py

Then, launch the simulation:

.. code-block:: text
  :class: copy-button

  mpirun -np 16 lethe-particles galton-board.prm

.. note::
  This simulation takes approximately 11 minutes on 16 cores and writes 6 GB of results.


-------
Results
-------

.. Add the video of the animation here:
.. .. raw:: html
..
..     <iframe width="500" height="600" src="https://www.youtube.com/embed/VIDEO_ID" frameborder="0" allowfullscreen></iframe>

The following figure shows the board after 0.51, 2.01, and 10 s. The colors correspond to the order of insertion of the particles. The Gaussian curve has the mean and the standard deviation of the final position of the particles.

.. figure:: images/galton-board-frames.png
    :width: 100%
    :alt: Particles in the Galton board at three different times
    :align: center

Distribution of the Particles
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The number of particles in each bin is plotted with:

.. code-block:: text
  :class: copy-button

  python3 plot_distribution.py

.. figure:: images/galton-board-distribution.png
    :width: 70%
    :alt: Number of particles in each bin compared with the ideal distribution
    :align: center

The distribution is bell-shaped and centered, but wider than that of the ideal board: its standard deviation is :math:`38.3 \ \text{mm}` instead of :math:`28.3 \ \text{mm}`. The ideal board assumes that the deflections are independent and always equal to :math:`s/2`. This is likely not the case here, since the particles can keep part of their horizontal velocity from one row to the next and collide with each other below the funnel.

Animation
~~~~~~~~~

The animation is rendered with Blender (version 5 or newer), then assembled with `FFmpeg <https://ffmpeg.org/>`_:

.. code-block:: text
  :class: copy-button

  blender --background --factory-startup --python render_galton_board.py
  ffmpeg -framerate 30 -i frames/frame_%04d.png -c:v libx264 -pix_fmt yuv420p -crf 18 galton-board.mp4

.. note::
  The script must be launched with the ``blender`` command, not with ``python3``, since the ``bpy`` module that it uses is provided by Blender.

The script renders one output out of three, which gives a video close to real time. If the rendering is interrupted, launch the same command again: the existing frames are skipped. For a quick preview, render fewer frames in a separate folder:

.. code-block:: text
  :class: copy-button

  blender --background --factory-startup --python render_galton_board.py -- --stride 30 --output preview


----------------------------
Possibilities for Extension
----------------------------

- Change the number of rows of pegs in ``board_params.py`` and verify how the standard deviation evolves. Remember to generate the meshes again and to update the grid arguments and the insertion box in the parameter file.
- Lower the restitution coefficients to see if the distribution gets closer to that of the ideal board.
- Widen the funnel to study the effect of the collisions between the particles.
