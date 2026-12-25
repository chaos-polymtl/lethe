// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/grid_t_junction.h>
#include <core/lethe_grid_tools.h>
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
#include <numeric>
#include <string>
#include <vector>

namespace
{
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
   * @brief Compute the number of cells of each segment of a face, between two
   * consecutive vertices of its partition, so that the cells are about as
   * large as a target size, with at least one cell per segment.
   *
   * @param[in] partition Coordinates of the vertices that divide the face, in
   * increasing order.
   * @param[in] target_cell_size Size the cells should have.
   *
   * @return Number of cells of each segment.
   */
  std::vector<unsigned int>
  compute_segment_n_cells(const std::vector<double> &partition,
                          const double               target_cell_size)
  {
    std::vector<unsigned int> segment_n_cells;
    for (unsigned int i_segment = 0; i_segment + 1 < partition.size();
         ++i_segment)
      segment_n_cells.emplace_back(LetheGridTools::compute_n_subdivisions(
        partition[i_segment + 1] - partition[i_segment], target_cell_size));
    return segment_n_cells;
  }

  /**
   * @brief Add cells to the segments of a face until it has a given number of
   * cells. Each cell goes to the segment with the largest cells, the
   * segment of the branch in case of a tie, which keeps a centered branch
   * symmetric.
   *
   * @param[in] partition Coordinates of the vertices that divide the face, in
   * increasing order.
   * @param[in] branch_segment Index of the segment where the branch attaches.
   * @param[in] n_cells Number of cells the face must have, at least its
   * current number of cells.
   * @param[in,out] segment_n_cells Number of cells of each segment.
   */
  void
  add_segment_cells(const std::vector<double> &partition,
                    const unsigned int         branch_segment,
                    const unsigned int         n_cells,
                    std::vector<unsigned int> &segment_n_cells)
  {
    // Relative difference below which two cell sizes are equal
    constexpr double relative_tolerance = 1e-10;

    const auto compute_cell_size = [&](const unsigned int i_segment) {
      return (partition[i_segment + 1] - partition[i_segment]) /
             segment_n_cells[i_segment];
    };
    for (unsigned int n_face_cells =
           std::accumulate(segment_n_cells.begin(), segment_n_cells.end(), 0U);
         n_face_cells < n_cells;
         ++n_face_cells)
      {
        unsigned int largest_segment = branch_segment;
        for (unsigned int i_segment = 0; i_segment < segment_n_cells.size();
             ++i_segment)
          if (compute_cell_size(i_segment) >
              (1. + relative_tolerance) * compute_cell_size(largest_segment))
            largest_segment = i_segment;
        ++segment_n_cells[largest_segment];
      }
  }

  /**
   * @brief Compute the coordinates of the vertices of the cells along a face,
   * equally spaced within each segment of its partition.
   *
   * @param[in] partition Coordinates of the vertices that divide the face, in
   * increasing order.
   * @param[in] segment_n_cells Number of cells of each segment.
   *
   * @return Coordinates of the vertices, in increasing order.
   */
  std::vector<double>
  compute_face_vertices(const std::vector<double>       &partition,
                        const std::vector<unsigned int> &segment_n_cells)
  {
    std::vector<double> vertices{partition.front()};
    for (unsigned int i_segment = 0; i_segment < segment_n_cells.size();
         ++i_segment)
      for (unsigned int i_cell = 1; i_cell <= segment_n_cells[i_segment];
           ++i_cell)
        vertices.emplace_back(
          partition[i_segment] +
          (partition[i_segment + 1] - partition[i_segment]) * i_cell /
            segment_n_cells[i_segment]);
    return vertices;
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
                         "d_left : d_right : d_stem : L_left : L_right : "
                         "L_stem : L_mix, optionally followed by the "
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
  stem_width         = values[2];
  left_length        = values[3];
  right_length       = values[4];
  stem_length        = values[5];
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

  const double smallest_width = std::min({left_width, right_width, stem_width});
  const double tolerance      = relative_tolerance * smallest_width;

  // The mixing zone is enlarged to fit the branches wider than its length
  const double mixing_zone_width = std::max(mixing_zone_length, stem_width);
  const double mixing_zone_height =
    std::max({mixing_zone_length, left_width, right_width});

  const double x_min = -0.5 * mixing_zone_width - left_length;
  const double x_max = 0.5 * mixing_zone_width + right_length;
  const double y_max = 0.5 * mixing_zone_height + stem_length;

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

  // Partitions of the faces of the mixing zone at the walls of the branches,
  // and index of the segment of each partition where its branch attaches: the
  // second, unless the lower wall of the branch is at the end of the face
  const std::array<double, 2> stem_walls{{-0.5 * stem_width, 0.5 * stem_width}};
  const std::vector<double>   left_partition =
    compute_face_partition(mixing_zone_height, left_walls, tolerance);
  const std::vector<double> right_partition =
    compute_face_partition(mixing_zone_height, right_walls, tolerance);
  const std::vector<double> top_partition =
    compute_face_partition(mixing_zone_width, stem_walls, tolerance);
  const auto find_branch_segment = [&](const std::vector<double>   &partition,
                                       const std::array<double, 2> &walls) {
    return std::abs(partition[1] - walls[0]) < tolerance ? 1U : 0U;
  };
  const unsigned int left_segment =
    find_branch_segment(left_partition, left_walls);
  const unsigned int right_segment =
    find_branch_segment(right_partition, right_walls);
  const unsigned int stem_segment =
    find_branch_segment(top_partition, stem_walls);

  // Along the left and right faces, the cells are about as large as the
  // narrowest branch. Each row of cells of the mixing zone joins the two
  // faces, so the face with fewer cells gets more, and the rows are sloped
  // where the faces are not divided alike.
  std::vector<unsigned int> left_segment_n_cells =
    compute_segment_n_cells(left_partition, smallest_width);
  std::vector<unsigned int> right_segment_n_cells =
    compute_segment_n_cells(right_partition, smallest_width);
  const unsigned int n_rows =
    std::max(std::accumulate(left_segment_n_cells.begin(),
                             left_segment_n_cells.end(),
                             0U),
             std::accumulate(right_segment_n_cells.begin(),
                             right_segment_n_cells.end(),
                             0U));
  add_segment_cells(left_partition, left_segment, n_rows, left_segment_n_cells);
  add_segment_cells(right_partition,
                    right_segment,
                    n_rows,
                    right_segment_n_cells);
  const std::vector<double> left_y_lines =
    compute_face_vertices(left_partition, left_segment_n_cells);
  const std::vector<double> right_y_lines =
    compute_face_vertices(right_partition, right_segment_n_cells);

  // Along the top face, the cells are about as wide as the rows of the mixing
  // zone are high on average
  const std::vector<unsigned int> top_segment_n_cells =
    compute_segment_n_cells(top_partition, mixing_zone_height / n_rows);

  std::vector<Point<2>>    vertices;
  std::vector<CellData<2>> cells;

  // Mixing zone, one block per row and segment of the top face
  const auto compute_mixing_zone_point = [&](const double       x,
                                             const unsigned int i_y) {
    const double fraction = (x - top_partition.front()) / mixing_zone_width;
    return Point<2>(x,
                    (1. - fraction) * left_y_lines[i_y] +
                      fraction * right_y_lines[i_y]);
  };
  for (unsigned int i_x = 0; i_x + 1 < top_partition.size(); ++i_x)
    for (unsigned int i_y = 0; i_y < n_rows; ++i_y)
      LetheGridTools::add_quadrilateral_block(
        {{compute_mixing_zone_point(top_partition[i_x], i_y),
          compute_mixing_zone_point(top_partition[i_x + 1], i_y),
          compute_mixing_zone_point(top_partition[i_x], i_y + 1),
          compute_mixing_zone_point(top_partition[i_x + 1], i_y + 1)}},
        top_segment_n_cells[i_x],
        1,
        vertices,
        cells);

  // Branches, with the cells of their opening on the mixing zone across their
  // width, and cells about as long as wide along their length
  const unsigned int n_left_cells  = left_segment_n_cells[left_segment];
  const unsigned int n_right_cells = right_segment_n_cells[right_segment];
  const unsigned int n_stem_cells  = top_segment_n_cells[stem_segment];
  LetheGridTools::add_quadrilateral_block(
    {{Point<2>(x_min, left_walls[0]),
      Point<2>(top_partition.front(), left_walls[0]),
      Point<2>(x_min, left_walls[1]),
      Point<2>(top_partition.front(), left_walls[1])}},
    LetheGridTools::compute_n_subdivisions(left_length,
                                           left_width / n_left_cells),
    n_left_cells,
    vertices,
    cells);
  LetheGridTools::add_quadrilateral_block(
    {{Point<2>(top_partition.back(), right_walls[0]),
      Point<2>(x_max, right_walls[0]),
      Point<2>(top_partition.back(), right_walls[1]),
      Point<2>(x_max, right_walls[1])}},
    LetheGridTools::compute_n_subdivisions(right_length,
                                           right_width / n_right_cells),
    n_right_cells,
    vertices,
    cells);
  LetheGridTools::add_quadrilateral_block(
    {{Point<2>(stem_walls[0], 0.5 * mixing_zone_height),
      Point<2>(stem_walls[1], 0.5 * mixing_zone_height),
      Point<2>(stem_walls[0], y_max),
      Point<2>(stem_walls[1], y_max)}},
    n_stem_cells,
    LetheGridTools::compute_n_subdivisions(stem_length,
                                           stem_width / n_stem_cells),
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
  constexpr types::boundary_id stem_opening_id  = 2;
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
          face->set_boundary_id(stem_opening_id);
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
