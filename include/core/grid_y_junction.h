// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_grid_y_junction_h
#define lethe_grid_y_junction_h

#include <deal.II/grid/tria.h>

#include <string>

using namespace dealii;

/**
 * @brief Class that creates a 2D Y-junction: a stem along +y, and a left and a
 * right branch below it, symmetric about the axis -y.
 *
 * The axes of the three branches meet at the origin, and those of the left and
 * right branches are each at half the angle between them from the axis -y.
 * The walls of two neighboring branches meet at a corner, and the three
 * corners delimit the triangular junction, divided into three quadrilaterals.
 * Each branch has two cells across its width, and cells about half as long as
 * its width along its axis. The length of a branch is measured along its axis,
 * from the corner of the junction farthest along this axis. The boundary IDs
 * are 0 for the left opening, 1 for the right opening, 2 for the stem opening
 * and 3 for the walls.
 *
 * @tparam dim The dimension of the mesh, must be 2.
 * @tparam spacedim The dimension of the space where the mesh is defined, must
 * be 2.
 */
template <int dim, int spacedim>
class GridYJunction
{
public:
  /**
   * @brief Constructor of the Y-junction grid.
   *
   * @param[in] grid_arguments A string with 7 positive values separated by
   * colons, `d_left : d_right : d_stem : L_left : L_right : L_stem : angle`:
   * the widths of the left and right branches and of the stem, their lengths,
   * then the angle between the left and right branches, in degrees, strictly
   * between 0 and 180.
   */
  GridYJunction(const std::string &grid_arguments);

  /**
   * @brief Generate the Y-junction mesh.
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
  /// Width of the stem
  double stem_width;
  /// Length of the left branch, from the junction
  double left_length;
  /// Length of the right branch, from the junction
  double right_length;
  /// Length of the stem, from the junction
  double stem_length;
  /// Angle between the axes of the left and right branches, in degrees
  double angle_between_branches;
};

#endif
