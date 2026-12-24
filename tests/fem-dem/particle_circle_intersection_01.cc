// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief Test the area of intersection between a circular particle and a
 * circle, which is the 2D spherical kernel of the QCM.
 *
 * Two partial overlaps are tested: two unit disks that are almost tangent, for
 * which the area is small, and a particle centered on the edge of a larger
 * circle. The radii of the second case are different, so that an error in the
 * contribution of either circle changes the result. The reference areas were
 * verified by numerical integration of the overlap.
 */

// Deal.II includes
#include <deal.II/base/mpi.h>

// Lethe
#include <fem-dem/particle_projector.h>

// Tests
#include <../tests/tests.h>

void
test()
{
  deallog << "Two unit disks, distance = 1.99: area = "
          << particle_circle_intersection_2d(1., 1., 1.99) << std::endl;
  deallog << "Particle of radius 1, circle of radius 5, distance = 5: area = "
          << particle_circle_intersection_2d(1., 5., 5.) << std::endl;
}

int
main(int argc, char *argv[])
{
  try
    {
      initlog();

      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);

      test();
    }
  catch (std::exception &exc)
    {
      std::cerr << std::endl
                << std::endl
                << "----------------------------------------------------"
                << std::endl;
      std::cerr << "Exception on processing: " << std::endl
                << exc.what() << std::endl
                << "Aborting!" << std::endl
                << "----------------------------------------------------"
                << std::endl;
      return 1;
    }
  catch (...)
    {
      std::cerr << std::endl
                << std::endl
                << "----------------------------------------------------"
                << std::endl;
      std::cerr << "Unknown exception!" << std::endl
                << "Aborting!" << std::endl
                << "----------------------------------------------------"
                << std::endl;
      return 1;
    }

  return 0;
}
