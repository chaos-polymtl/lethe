// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief Tests the generation of the 2D Y-junction mesh. For each set of grid
 * arguments, the number of active cells, the area of the mesh, the length of
 * each boundary ID and the angle between the axes of the left and right
 * branches, through the centers of their openings, are reported.
 *
 * The arguments are d_left : d_right : d_stem : L_left : L_right : L_stem :
 * angle.
 *
 * With all widths equal to 1 and an angle of 120 degrees,
 * "1 : 1 : 1 : 3 : 3 : 2 : 120", the junction is an equilateral triangle of
 * side 1 and the branches are rectangles: the area is sqrt(3) / 4 + 3 + 3 + 2
 * = 8.43301, the openings have the lengths 1, 1 and 1, and the walls
 * 2 * 3 + 2 * 3 + 2 * 2 = 16.
 *
 * With a stem of width 2 and an angle of 90 degrees,
 * "1 : 1 : 2 : 3 : 3 : 2 : 90", the walls of the left and right branches
 * facing each other meet at (0, -1 / sqrt(2)), and those of the stem meet the
 * other walls of these branches at (-1, 1 / sqrt(2) - 1) and
 * (1, 1 / sqrt(2) - 1). The junction has the area sqrt(2) - 1, and the left
 * and right branches are trapezoids with walls of lengths 3 and
 * 3 + sqrt(2) - 1: the area is sqrt(2) - 1 + 2 * (3 + (sqrt(2) - 1) / 2)
 * + 2 * 2 = 10 + 2 * (sqrt(2) - 1) = 10.8284, the openings have the lengths
 * 1, 1 and 2, and the walls 2 * (3 + 3 + sqrt(2) - 1) + 2 * 2 = 14 +
 * 2 * sqrt(2) = 16.8284.
 *
 * With left and right branches of different widths and an angle of 60
 * degrees, "0.15 : 0.05 : 0.2 : 0.1 : 0.1 : 1.2 : 60", the openings have the
 * lengths 0.15, 0.05 and 0.2.
 *
 * An angle of 180 degrees, a stem too wide for the left and right branches,
 * "0.1 : 0.1 : 1 : 1 : 1 : 1 : 60", and a missing argument are rejected.
 */

// Deal.II
#include <deal.II/base/numbers.h>
#include <deal.II/base/point.h>

#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/tria.h>

// Lethe
#include <core/grid_y_junction.h>

// Tests (with common definitions)
#include <../tests/tests.h>

#include <cmath>
#include <map>
#include <string>

void
test(const std::string &grid_arguments)
{
  deallog << "Grid arguments: \"" << grid_arguments << "\"" << std::endl;

  Triangulation<2>    triangulation;
  GridYJunction<2, 2> grid(grid_arguments);
  grid.make_grid(triangulation);

  // Length and center of each boundary ID
  std::map<types::boundary_id, double>       boundary_lengths;
  std::map<types::boundary_id, Tensor<1, 2>> boundary_moments;
  for (const auto &cell : triangulation.active_cell_iterators())
    for (const auto &face : cell->face_iterators())
      if (face->at_boundary())
        {
          boundary_lengths[face->boundary_id()] += face->measure();
          boundary_moments[face->boundary_id()] +=
            face->measure() * face->center();
        }

  deallog << "Number of active cells: " << triangulation.n_active_cells()
          << std::endl;
  deallog << "Area: " << GridTools::volume(triangulation) << std::endl;
  for (const auto &[boundary_id, length] : boundary_lengths)
    deallog << "Length of boundary " << boundary_id << ": " << length
            << std::endl;

  // The axes of the branches meet at the origin, so the angle between the
  // left (0) and right (1) branches is that between the centers of their
  // openings
  const Tensor<1, 2> left_center  = boundary_moments[0] / boundary_lengths[0];
  const Tensor<1, 2> right_center = boundary_moments[1] / boundary_lengths[1];
  const double       angle        = std::acos(left_center * right_center /
                                 (left_center.norm() * right_center.norm())) *
                       180. / numbers::PI;
  deallog << "Angle between the left and right branches: " << angle
          << std::endl;
}

int
main()
{
  try
    {
      initlog();

      test("1 : 1 : 1 : 3 : 3 : 2 : 120");
      test("1 : 1 : 2 : 3 : 3 : 2 : 90");
      test("0.15 : 0.05 : 0.2 : 0.1 : 0.1 : 1.2 : 60");

      try
        {
          test("1 : 1 : 1 : 3 : 3 : 2 : 180");
        }
      catch (const std::exception &)
        {
          deallog << "Angle of 180 degrees rejected" << std::endl;
        }

      try
        {
          test("0.1 : 0.1 : 1 : 1 : 1 : 1 : 60");
        }
      catch (const std::exception &)
        {
          deallog << "Overlapping branches rejected" << std::endl;
        }

      try
        {
          test("1 : 1 : 1 : 3 : 3 : 2");
        }
      catch (const std::exception &)
        {
          deallog << "Missing argument rejected" << std::endl;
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
