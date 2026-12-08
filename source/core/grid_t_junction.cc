// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/grid_t_junction.h>
#include <core/utilities.h>

#include <deal.II/base/exceptions.h>
#include <deal.II/base/point.h>
#include <deal.II/base/types.h>
#include <deal.II/base/utilities.h>

#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/tria_description.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <string>
#include <vector>

namespace
{
  /**
   * @brief Compute the number of cells that divide a length into cells as
   * close as possible to the target cell size, with at least one cell.
   *
   * @param[in] length Length to divide.
   * @param[in] target_cell_size Size the cells should have.
   *
   * @return Number of cells.
   */
  unsigned int
  compute_n_cells(const double length, const double target_cell_size)
  {
    return static_cast<unsigned int>(
      std::max(1L, std::lround(length / target_cell_size)));
  }

  /**
   * @brief Compute the coordinates of the vertices that divide a face of the
   * mixing zone, centered at the origin, where a branch attaches. The face is
   * divided at the walls of the branch that do not lie at its ends.
   *
   * @param[in] face_length Length of the face.
   * @param[in] branch_walls Coordinates of the two walls of the branch, in
   * increasing order, within the face.
   * @param[in] tolerance Difference below which two coordinates are equal.
   *
   * @return Coordinates of the vertices, in increasing order.
   */
  std::vector<double>
  compute_face_partition(const double                 face_length,
                         const std::array<double, 2> &branch_walls,
                         const double                 tolerance)
  {
    std::vector<double> partition{-0.5 * face_length};
    for (const double wall : branch_walls)
      if (std::abs(wall) < 0.5 * face_length - tolerance)
        partition.emplace_back(wall);
    partition.emplace_back(0.5 * face_length);
    return partition;
  }

  /**
   * @brief Append a structured block of quadrilaterals to the vertices and
   * cells of a mesh. The vertices of the block are the bilinear interpolation
   * of its four corners.
   *
   * @param[in] corners Corners of the block, in the deal.II order: lower left,
   * lower right, upper left and upper right.
   * @param[in] n_cells_0 Number of cells between the first two corners.
   * @param[in] n_cells_1 Number of cells between the first and third corners.
   * @param[in,out] vertices Vertices of the mesh, to which those of the block
   * are appended.
   * @param[in,out] cells Cells of the mesh, to which those of the block are
   * appended.
   */
  void
  add_block(const std::array<Point<2>, 4> &corners,
            const unsigned int             n_cells_0,
            const unsigned int             n_cells_1,
            std::vector<Point<2>>         &vertices,
            std::vector<CellData<2>>      &cells)
  {
    const unsigned int first_vertex = vertices.size();
    for (unsigned int i_1 = 0; i_1 <= n_cells_1; ++i_1)
      for (unsigned int i_0 = 0; i_0 <= n_cells_0; ++i_0)
        {
          const double u = static_cast<double>(i_0) / n_cells_0;
          const double v = static_cast<double>(i_1) / n_cells_1;
          vertices.emplace_back((1. - u) * (1. - v) * corners[0] +
                                u * (1. - v) * corners[1] +
                                (1. - u) * v * corners[2] + u * v * corners[3]);
        }

    const unsigned int n_vertices_0 = n_cells_0 + 1;
    for (unsigned int i_1 = 0; i_1 < n_cells_1; ++i_1)
      for (unsigned int i_0 = 0; i_0 < n_cells_0; ++i_0)
        {
          const unsigned int lower_left =
            first_vertex + i_1 * n_vertices_0 + i_0;
          CellData<2> cell;
          cell.vertices    = {lower_left,
                              lower_left + 1,
                              lower_left + n_vertices_0,
                              lower_left + n_vertices_0 + 1};
          cell.material_id = 0;
          cells.emplace_back(cell);
        }
  }
} // namespace

template <int dim, int spacedim>
GridTJunction<dim, spacedim>::GridTJunction(const std::string &grid_arguments)
{
  AssertThrow((dim == 2 && spacedim == 2),
              ExcMessage("The t_junction mesh is only supported in 2D space "
                         "with 2D elements."));

  const std::vector<std::string> arguments =
    Utilities::split_string_list(grid_arguments, ':');
  AssertThrow(arguments.size() == 7 || arguments.size() == 8,
              ExcMessage("The t_junction mesh needs 7 grid arguments, "
                         "d_left : d_right : d_side : L_left : L_right : "
                         "L_side : L_mix, optionally followed by the "
                         "alignment of the left and right branches, but " +
                         std::to_string(arguments.size()) + " were given."));

  const std::vector<double> values = Utilities::string_to_double(
    std::vector<std::string>(arguments.begin(), arguments.begin() + 7));
  for (const double value : values)
    AssertThrow(value > 0.,
                ExcMessage("The widths and lengths of the t_junction mesh "
                           "must be positive, but one of them is " +
                           std::to_string(value) + "."));

  left_width         = values[0];
  right_width        = values[1];
  side_width         = values[2];
  left_length        = values[3];
  right_length       = values[4];
  side_length        = values[5];
  mixing_zone_length = values[6];

  if (arguments.size() == 8)
    branch_alignment = string_to_enum<TJunctionBranchAlignment>(arguments[7]);
}

template <>
void
GridTJunction<2, 2>::make_grid(Triangulation<2, 2> &triangulation)
{
  // Tolerance, relative to the smallest width, below which two coordinates
  // are considered equal
  constexpr double relative_tolerance = 1e-10;

  const double smallest_width = std::min({left_width, right_width, side_width});
  const double tolerance      = relative_tolerance * smallest_width;

  // The mixing zone is enlarged to fit the branches wider than its length
  const double mixing_zone_width = std::max(mixing_zone_length, side_width);
  const double mixing_zone_height =
    std::max({mixing_zone_length, left_width, right_width});

  const double x_min = -0.5 * mixing_zone_width - left_length;
  const double x_max = 0.5 * mixing_zone_width + right_length;
  const double y_max = 0.5 * mixing_zone_height + side_length;

  // Coordinates along y of the walls of a left or right branch
  const auto compute_branch_walls =
    [&](const double branch_width) -> std::array<double, 2> {
    switch (branch_alignment)
      {
        case TJunctionBranchAlignment::centered:
          return {{-0.5 * branch_width, 0.5 * branch_width}};
        case TJunctionBranchAlignment::flush:
          return {{-0.5 * mixing_zone_height,
                   -0.5 * mixing_zone_height + branch_width}};
      }
    AssertThrow(false,
                ExcMessage("The alignment \"" +
                           enum_to_string(branch_alignment) +
                           "\" of the branches of the t_junction mesh is not "
                           "handled. Add a case for it to make_grid()."));
    return {};
  };
  const std::array<double, 2> left_walls  = compute_branch_walls(left_width);
  const std::array<double, 2> right_walls = compute_branch_walls(right_width);

  // The vertical lines of the mixing zone go through the walls of the side
  // branch. Its horizontal lines join the walls of the left branch to those
  // of the right branch, and are sloped if these walls are at different
  // heights. A branch that covers its whole face takes the lines of the
  // other.
  const std::vector<double> x_lines =
    compute_face_partition(mixing_zone_width,
                           {{-0.5 * side_width, 0.5 * side_width}},
                           tolerance);
  std::vector<double> left_y_lines =
    compute_face_partition(mixing_zone_height, left_walls, tolerance);
  std::vector<double> right_y_lines =
    compute_face_partition(mixing_zone_height, right_walls, tolerance);
  if (left_y_lines.size() < right_y_lines.size())
    left_y_lines = right_y_lines;
  else if (right_y_lines.size() < left_y_lines.size())
    right_y_lines = left_y_lines;

  // The cells are about as large as the narrowest branch
  std::vector<unsigned int> n_cells_per_column;
  for (unsigned int i_x = 0; i_x + 1 < x_lines.size(); ++i_x)
    n_cells_per_column.emplace_back(
      compute_n_cells(x_lines[i_x + 1] - x_lines[i_x], smallest_width));
  std::vector<unsigned int> n_cells_per_row;
  for (unsigned int i_y = 0; i_y + 1 < left_y_lines.size(); ++i_y)
    n_cells_per_row.emplace_back(
      compute_n_cells(0.5 * (left_y_lines[i_y + 1] - left_y_lines[i_y] +
                             right_y_lines[i_y + 1] - right_y_lines[i_y]),
                      smallest_width));

  std::vector<Point<2>>    vertices;
  std::vector<CellData<2>> cells;

  // Mixing zone
  const auto compute_mixing_zone_point = [&](const unsigned int i_x,
                                             const unsigned int i_y) {
    const double fraction =
      (x_lines[i_x] - x_lines.front()) / mixing_zone_width;
    return Point<2>(x_lines[i_x],
                    (1. - fraction) * left_y_lines[i_y] +
                      fraction * right_y_lines[i_y]);
  };
  for (unsigned int i_x = 0; i_x + 1 < x_lines.size(); ++i_x)
    for (unsigned int i_y = 0; i_y + 1 < left_y_lines.size(); ++i_y)
      add_block({{compute_mixing_zone_point(i_x, i_y),
                  compute_mixing_zone_point(i_x + 1, i_y),
                  compute_mixing_zone_point(i_x, i_y + 1),
                  compute_mixing_zone_point(i_x + 1, i_y + 1)}},
                n_cells_per_column[i_x],
                n_cells_per_row[i_y],
                vertices,
                cells);

  // Left and right branches, on the rows of their openings
  for (unsigned int i_y = 0; i_y + 1 < left_y_lines.size(); ++i_y)
    {
      if (left_y_lines[i_y] > left_walls[0] - tolerance &&
          left_y_lines[i_y + 1] < left_walls[1] + tolerance)
        add_block({{Point<2>(x_min, left_y_lines[i_y]),
                    Point<2>(x_lines.front(), left_y_lines[i_y]),
                    Point<2>(x_min, left_y_lines[i_y + 1]),
                    Point<2>(x_lines.front(), left_y_lines[i_y + 1])}},
                  compute_n_cells(left_length, smallest_width),
                  n_cells_per_row[i_y],
                  vertices,
                  cells);
      if (right_y_lines[i_y] > right_walls[0] - tolerance &&
          right_y_lines[i_y + 1] < right_walls[1] + tolerance)
        add_block({{Point<2>(x_lines.back(), right_y_lines[i_y]),
                    Point<2>(x_max, right_y_lines[i_y]),
                    Point<2>(x_lines.back(), right_y_lines[i_y + 1]),
                    Point<2>(x_max, right_y_lines[i_y + 1])}},
                  compute_n_cells(right_length, smallest_width),
                  n_cells_per_row[i_y],
                  vertices,
                  cells);
    }

  // Side branch, on the columns of its opening
  for (unsigned int i_x = 0; i_x + 1 < x_lines.size(); ++i_x)
    if (std::abs(x_lines[i_x] + x_lines[i_x + 1]) < side_width - tolerance)
      add_block({{Point<2>(x_lines[i_x], 0.5 * mixing_zone_height),
                  Point<2>(x_lines[i_x + 1], 0.5 * mixing_zone_height),
                  Point<2>(x_lines[i_x], y_max),
                  Point<2>(x_lines[i_x + 1], y_max)}},
                n_cells_per_column[i_x],
                compute_n_cells(side_length, smallest_width),
                vertices,
                cells);

  // Merge the vertices that the blocks share
  SubCellData               subcell_data;
  std::vector<unsigned int> considered_vertices;
  GridTools::delete_duplicated_vertices(
    vertices, cells, subcell_data, considered_vertices, tolerance);
  triangulation.create_triangulation(vertices, cells, subcell_data);

  constexpr types::boundary_id left_opening_id  = 0;
  constexpr types::boundary_id right_opening_id = 1;
  constexpr types::boundary_id side_opening_id  = 2;
  constexpr types::boundary_id wall_id          = 3;
  for (const auto &cell : triangulation.active_cell_iterators())
    for (const auto &face : cell->face_iterators())
      {
        if (!face->at_boundary())
          continue;

        const Point<2> face_center = face->center();
        if (std::abs(face_center[0] - x_min) < tolerance)
          face->set_boundary_id(left_opening_id);
        else if (std::abs(face_center[0] - x_max) < tolerance)
          face->set_boundary_id(right_opening_id);
        else if (std::abs(face_center[1] - y_max) < tolerance)
          face->set_boundary_id(side_opening_id);
        else
          face->set_boundary_id(wall_id);
      }
}

// Fallback for the unsupported dimensions, which the constructor already
// rejects
template <int dim, int spacedim>
void
GridTJunction<dim, spacedim>::make_grid(
  Triangulation<dim, spacedim> & /*triangulation*/)
{
  AssertThrow(false,
              ExcMessage("The t_junction mesh is only supported in 2D space "
                         "with 2D elements."));
}

template class GridTJunction<2, 2>;
template class GridTJunction<2, 3>;
template class GridTJunction<3, 3>;
