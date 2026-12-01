// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/grid_t_junction.h>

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
  AssertThrow(arguments.size() == 6,
              ExcMessage("The t_junction mesh needs 6 grid arguments, "
                         "d_left : d_right : d_side : L_left : L_right : "
                         "L_side, but " +
                         std::to_string(arguments.size()) + " were given."));

  const std::vector<double> values = Utilities::string_to_double(arguments);
  for (const double value : values)
    AssertThrow(value > 0.,
                ExcMessage("The widths and lengths of the branches of the "
                           "t_junction mesh must be positive, but one of them "
                           "is " +
                           std::to_string(value) + "."));

  left_width   = values[0];
  right_width  = values[1];
  side_width   = values[2];
  left_length  = values[3];
  right_length = values[4];
  side_length  = values[5];
}

template <>
void
GridTJunction<2, 2>::make_grid(Triangulation<2, 2> &triangulation)
{
  // Tolerance, relative to the smallest width, below which two coordinates
  // are considered equal
  constexpr double relative_tolerance = 1e-10;

  const double main_width     = std::max(left_width, right_width);
  const double smallest_width = std::min({left_width, right_width, side_width});
  const double tolerance      = relative_tolerance * smallest_width;

  const double x_min = -0.5 * side_width - left_length;
  const double x_max = 0.5 * side_width + right_length;
  const double y_max = 0.5 * main_width + side_length;

  // The junction is a trapezoid: its left side has the width of the left
  // branch and its right side the width of the right branch
  const Point<2> junction_lower_left(-0.5 * side_width, -0.5 * left_width);
  const Point<2> junction_lower_right(0.5 * side_width, -0.5 * right_width);
  const Point<2> junction_upper_left(-0.5 * side_width, 0.5 * left_width);
  const Point<2> junction_upper_right(0.5 * side_width, 0.5 * right_width);

  // The cells are about as large as the narrowest branch. The junction has
  // the number of cells across the main branches and across the side branch,
  // so that the blocks share their faces.
  const unsigned int n_cells_across_main =
    compute_n_cells(0.5 * (left_width + right_width), smallest_width);
  const unsigned int n_cells_across_side =
    compute_n_cells(side_width, smallest_width);

  std::vector<Point<2>>    vertices;
  std::vector<CellData<2>> cells;
  add_block({{Point<2>(x_min, -0.5 * left_width),
              junction_lower_left,
              Point<2>(x_min, 0.5 * left_width),
              junction_upper_left}},
            compute_n_cells(left_length, smallest_width),
            n_cells_across_main,
            vertices,
            cells);
  add_block({{junction_lower_left,
              junction_lower_right,
              junction_upper_left,
              junction_upper_right}},
            n_cells_across_side,
            n_cells_across_main,
            vertices,
            cells);
  add_block({{junction_lower_right,
              Point<2>(x_max, -0.5 * right_width),
              junction_upper_right,
              Point<2>(x_max, 0.5 * right_width)}},
            compute_n_cells(right_length, smallest_width),
            n_cells_across_main,
            vertices,
            cells);
  // Only the first layer of cells of the side branch connects to the sloped
  // top of the junction, the other layers are rectangular
  const unsigned int n_cells_along_side =
    compute_n_cells(side_length, smallest_width);
  const double first_layer_top =
    0.5 * main_width + side_length / n_cells_along_side;
  add_block({{junction_upper_left,
              junction_upper_right,
              Point<2>(-0.5 * side_width, first_layer_top),
              Point<2>(0.5 * side_width, first_layer_top)}},
            n_cells_across_side,
            1,
            vertices,
            cells);
  if (n_cells_along_side > 1)
    add_block({{Point<2>(-0.5 * side_width, first_layer_top),
                Point<2>(0.5 * side_width, first_layer_top),
                Point<2>(-0.5 * side_width, y_max),
                Point<2>(0.5 * side_width, y_max)}},
              n_cells_across_side,
              n_cells_along_side - 1,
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
