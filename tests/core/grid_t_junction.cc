// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief Tests the generation of the 2D T-junction mesh. For each set of grid
 * arguments, the number of active cells, the area of the mesh and the length
 * of each boundary ID are reported.
 *
 * With equal main branches, "1 : 1 : 1 : 3 : 3 : 2", the area is
 * 1 * (3 + 1 + 3) + 1 * 2 = 9, the openings have the lengths 1, 1 and 1, and
 * the walls 2 * 3 + 2 * 3 + 1 + 2 * 2 = 17.
 *
 * With main branches of different widths, "1 : 2 : 0.5 : 3 : 4 : 2.5", the
 * junction is a trapezoid. The area is 1 * 3 + 2 * 4 + 0.5 * (1 + 2) / 2 +
 * 0.5 * (3.5 - (0.5 + 1) / 2) = 13.125, the openings have the lengths 1, 2
 * and 0.5, and the walls 2 * 3 + 2 * 4 + sqrt(0.5^2 + 0.5^2) + 3 + 2.5 =
 * 20.2071.
 *
 * With main branches of close widths, "1 : 1.01 : 1 : 3 : 3 : 2", the mesh
 * has as many cells as with equal widths. The area is 1 * 3 + 1.01 * 3 +
 * 1 * (1 + 1.01) / 2 + 1 * (2.505 - (0.5 + 0.505) / 2) = 9.0375, the openings
 * have the lengths 1, 1.01 and 1, and the walls 2 * 3 + 2 * 3 +
 * sqrt(1 + 0.005^2) + 2.005 + 2 = 17.0050.
 *
 * A negative width is rejected.
 */

// Deal.II
#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/tria.h>

// Lethe
#include <core/grid_t_junction.h>

// Tests (with common definitions)
#include <../tests/tests.h>

#include <map>
#include <string>

void
test(const std::string &grid_arguments)
{
  deallog << "Grid arguments: \"" << grid_arguments << "\"" << std::endl;

  Triangulation<2>    triangulation;
  GridTJunction<2, 2> grid(grid_arguments);
  grid.make_grid(triangulation);

  std::map<types::boundary_id, double> boundary_lengths;
  for (const auto &cell : triangulation.active_cell_iterators())
    for (const auto &face : cell->face_iterators())
      if (face->at_boundary())
        boundary_lengths[face->boundary_id()] += face->measure();

  deallog << "Number of active cells: " << triangulation.n_active_cells()
          << std::endl;
  deallog << "Area: " << GridTools::volume(triangulation) << std::endl;
  for (const auto &[boundary_id, length] : boundary_lengths)
    deallog << "Length of boundary " << boundary_id << ": " << length
            << std::endl;
}

int
main()
{
  try
    {
      initlog();

      // Arguments: d_left : d_right : d_side : L_left : L_right : L_side
      test("1 : 1 : 1 : 3 : 3 : 2");
      test("1 : 2 : 0.5 : 3 : 4 : 2.5");
      test("1 : 1.01 : 1 : 3 : 3 : 2");

      try
        {
          test("1 : -1 : 1 : 3 : 3 : 2");
        }
      catch (const std::exception &)
        {
          deallog << "Negative width rejected" << std::endl;
        }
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
