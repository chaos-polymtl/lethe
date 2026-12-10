// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief Test LetheGridTools::find_cell_around_point_with_tree on a mesh with a
 * single level. The level-search cap used to underflow on such a mesh.
 */

// Lethe
#include <core/lethe_grid_tools.h>

// Deal.II
#include <deal.II/dofs/dof_handler.h>

#include <deal.II/fe/fe_q.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/tria.h>

// Tests
#include <../tests/tests.h>

void
test()
{
  // 3x3 cells on level 0, without refinement
  Triangulation<2> triangulation;
  GridGenerator::subdivided_hyper_cube(triangulation, 3, 0, 1);

  const FE_Q<2> fe(1);
  DoFHandler<2> dof_handler(triangulation);
  dof_handler.distribute_dofs(fe);

  deallog << "Number of levels: " << triangulation.n_levels() << std::endl;

  const std::vector<Point<2>> points = {Point<2>(0.5, 0.5),
                                        Point<2>(0.1, 0.9),
                                        Point<2>(0.9, 0.1)};

  for (const auto &point : points)
    {
      const auto cell =
        LetheGridTools::find_cell_around_point_with_tree(dof_handler, point);
      deallog << "Point " << point << " is in the cell centered at "
              << cell->center() << std::endl;
    }
}

int
main()
{
  try
    {
      initlog();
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
