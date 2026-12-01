// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_grid_t_junction_h
#define lethe_grid_t_junction_h

#include <deal.II/grid/tria.h>

#include <string>

using namespace dealii;

/**
 * @brief Class that creates a 2D T-junction: a main channel along x, made of a
 * left and a right branch, and a side branch along +y.
 *
 * The left and right branches share the axis y = 0 and the side branch the
 * axis x = 0. The junction, centered at the origin, has the width of the side
 * branch along x. It is a trapezoid: its left side has the width of the left
 * branch and its right side the width of the right branch, so that the walls
 * slope across the junction when these widths differ. The cells are
 * quadrilaterals for any positive widths. The lengths of the left and right
 * branches are measured from the junction, and the length of the side branch
 * from the wall of the wider main branch. The boundary IDs are 0 for the left
 * opening, 1 for the right opening, 2 for the side opening and 3 for the
 * walls.
 *
 * @tparam dim The dimension of the mesh, must be 2.
 * @tparam spacedim The dimension of the space where the mesh is defined, must
 * be 2.
 */
template <int dim, int spacedim>
class GridTJunction
{
public:
  /**
   * @brief Constructor of the T-junction grid.
   *
   * @param[in] grid_arguments A string with 6 positive values separated by
   * colons, `d_left : d_right : d_side : L_left : L_right : L_side`: the
   * widths of the left, right and side branches, then their lengths.
   */
  GridTJunction(const std::string &grid_arguments);

  /**
   * @brief Generate the T-junction mesh.
   *
   * @param[out] triangulation The triangulation to fill with the mesh.
   */
  void
  make_grid(Triangulation<dim, spacedim> &triangulation);

private:
  /// Width of the left branch
  double left_width;
  /// Width of the right branch
  double right_width;
  /// Width of the side branch
  double side_width;
  /// Length of the left branch, from the junction
  double left_length;
  /// Length of the right branch, from the junction
  double right_length;
  /// Length of the side branch, from the junction
  double side_length;
};

#endif
