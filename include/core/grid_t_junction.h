// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_grid_t_junction_h
#define lethe_grid_t_junction_h

#include <deal.II/grid/tria.h>

#include <cstdint>
#include <string>

using namespace dealii;

/**
 * @brief Position of the left and right branches of the T-junction along the
 * faces of the mixing zone they attach to.
 *
 * The positions are:
 *  - centered: the branches are centered on the axis y = 0;
 *  - flush: the branches are flush with the face of the mixing zone opposite
 *    the stem, so that no wall separates them from this face.
 */
enum class TJunctionBranchAlignment : std::int8_t
{
  centered,
  flush
};

/**
 * @brief Class that creates a 2D T-junction: a main channel along x, made of a
 * left and a right branch, and a stem along +y.
 *
 * The stem is centered on the axis x = 0, and the left and right branches are
 * either centered on the axis y = 0 or flush with the face of the mixing zone
 * opposite the stem. They attach perpendicularly to the faces of a rectangular
 * mixing zone, centered at the origin, of the length of the mixing zone along
 * each axis, enlarged to fit the branches wider than this length. The walls
 * meet at right angles. The lengths of the branches are measured from the faces
 * of the mixing zone. The boundary IDs are 0 for the left opening, 1 for the
 * right opening, 2 for the stem opening and 3 for the walls.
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
   * @param[in] grid_arguments A string with 7 positive values separated by
   * colons, `d_left : d_right : d_stem : L_left : L_right : L_stem : L_mix`:
   * the widths of the left and right branches and of the stem, their lengths,
   * then the length of the mixing zone. They can be followed by the alignment
   * of the left and right branches, `centered` (the default) or `flush`.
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
  /// Width of the stem
  double stem_width;
  /// Length of the left branch, measured from the face of the mixing zone
  double left_length;
  /// Length of the right branch, measured from the face of the mixing zone
  double right_length;
  /// Length of the stem, measured from the face of the mixing zone
  double stem_length;
  /// Length of the sides of the mixing zone, before it is enlarged to fit the
  /// branches
  double mixing_zone_length;
  /// Position of the left and right branches along the faces of the mixing
  /// zone
  TJunctionBranchAlignment branch_alignment =
    TJunctionBranchAlignment::centered;
};

#endif
