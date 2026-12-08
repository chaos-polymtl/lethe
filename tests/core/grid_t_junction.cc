// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief Tests the generation of the 2D T-junction mesh. For each set of grid
 * arguments, the number of active cells, the area of the mesh, the length of
 * each boundary ID and the extent along y of the left and right openings are
 * reported.
 *
 * The arguments are d_left : d_right : d_side : L_left : L_right : L_side :
 * L_mix, optionally followed by the alignment of the left and right branches.
 *
 * With all widths equal to the length of the mixing zone,
 * "1 : 1 : 1 : 3 : 3 : 2 : 1", the area is 1 * (3 + 1 + 3) + 1 * 2 = 9, the
 * openings have the lengths 1, 1 and 1, and the walls
 * 2 * 3 + 2 * 3 + 1 + 2 * 2 = 17.
 *
 * With a right branch wider than the mixing zone,
 * "1 : 2 : 0.5 : 3 : 4 : 2.5 : 1", the mixing zone is enlarged to 1 x 2. The
 * area is 1 * 3 + 2 * 4 + 1 * 2 + 0.5 * 2.5 = 14.25, the openings have the
 * lengths 1, 2 and 0.5, and the walls 2 * 3 + (2 - 1) + 2 * 4 + 1 + (1 - 0.5)
 * + 2 * 2.5 = 21.5.
 *
 * With all branches narrower than the mixing zone,
 * "0.5 : 1 : 1 : 3 : 3 : 2 : 1.5", the area is 0.5 * 3 + 1 * 3 + 1.5 * 1.5 +
 * 1 * 2 = 8.75, the openings have the lengths 0.5, 1 and 1, and the walls
 * 2 * 3 + (1.5 - 0.5) + 2 * 3 + (1.5 - 1) + 1.5 + (1.5 - 1) + 2 * 2 = 19.5.
 * The left and right openings span y in [-0.25, 0.25] and [-0.5, 0.5].
 *
 * With the same branches flush with the face of the mixing zone opposite the
 * side branch, "0.5 : 1 : 1 : 3 : 3 : 2 : 1.5 : flush", the area and the
 * lengths of the boundaries are the same, but the left and right openings
 * span y in [-0.75, -0.25] and [-0.75, 0.25].
 *
 * With the geometry of the lipid nanoparticle T-junction example, a left
 * branch that covers its face and a flush right branch,
 * "0.15 : 0.05 : 0.2 : 0.1 : 0.1 : 0.6 : 0.15 : flush", the area is
 * 0.15 * 0.1 + 0.05 * 0.1 + 0.2 * 0.15 + 0.2 * 0.6 = 0.17, the openings have
 * the lengths 0.15, 0.05 and 0.2, and the walls
 * 2 * 0.1 + 2 * 0.1 + (0.15 - 0.05) + 0.2 + 2 * 0.6 = 1.9. The left and right
 * openings span y in [-0.075, 0.075] and [-0.075, -0.025].
 *
 * A negative width and an unknown alignment are rejected.
 */

// Deal.II
#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/tria.h>

// Lethe
#include <core/grid_t_junction.h>

// Tests (with common definitions)
#include <../tests/tests.h>

#include <algorithm>
#include <limits>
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

  // Extent along y of the left (0) and right (1) openings
  for (const types::boundary_id opening_id : {0, 1})
    {
      double y_min = std::numeric_limits<double>::max();
      double y_max = std::numeric_limits<double>::lowest();
      for (const auto &cell : triangulation.active_cell_iterators())
        for (const auto &face : cell->face_iterators())
          if (face->at_boundary() && face->boundary_id() == opening_id)
            for (const unsigned int v : face->vertex_indices())
              {
                y_min = std::min(y_min, face->vertex(v)[1]);
                y_max = std::max(y_max, face->vertex(v)[1]);
              }
      deallog << "Opening " << opening_id << " spans y in [" << y_min << ", "
              << y_max << "]" << std::endl;
    }
}

int
main()
{
  try
    {
      initlog();

      test("1 : 1 : 1 : 3 : 3 : 2 : 1");
      test("1 : 2 : 0.5 : 3 : 4 : 2.5 : 1");
      test("0.5 : 1 : 1 : 3 : 3 : 2 : 1.5");
      test("0.5 : 1 : 1 : 3 : 3 : 2 : 1.5 : flush");
      test("0.15 : 0.05 : 0.2 : 0.1 : 0.1 : 0.6 : 0.15 : flush");

      try
        {
          test("1 : -1 : 1 : 3 : 3 : 2 : 1");
        }
      catch (const std::exception &)
        {
          deallog << "Negative width rejected" << std::endl;
        }

      try
        {
          test("1 : 1 : 1 : 3 : 3 : 2 : 1 : diagonal");
        }
      catch (const std::exception &)
        {
          deallog << "Unknown alignment rejected" << std::endl;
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
