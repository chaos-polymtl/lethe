// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/grid_y_junction.h>
#include <core/lethe_grid_tools.h>

#include <deal.II/base/exceptions.h>
#include <deal.II/base/numbers.h>
#include <deal.II/base/point.h>
#include <deal.II/base/tensor.h>
#include <deal.II/base/types.h>
#include <deal.II/base/utilities.h>

#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/tria_description.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <sstream>
#include <string>
#include <vector>

namespace
{
  /**
   * @brief Compute the intersection of two lines, each made of the points
   * \f$\mathbf{p}\f$ such that \f$\mathbf{p} \cdot \mathbf{n} = c\f$, with
   * \f$\mathbf{n}\f$ a unit normal to the line and \f$c\f$ its offset.
   *
   * @param[in] first_normal Unit normal to the first line.
   * @param[in] first_offset Offset of the first line.
   * @param[in] second_normal Unit normal to the second line, not parallel to
   * the first one.
   * @param[in] second_offset Offset of the second line.
   *
   * @return Intersection of the two lines.
   */
  Point<2>
  intersect_lines(const Tensor<1, 2> &first_normal,
                  const double        first_offset,
                  const Tensor<1, 2> &second_normal,
                  const double        second_offset)
  {
    const double determinant =
      first_normal[0] * second_normal[1] - first_normal[1] * second_normal[0];
    AssertThrow(std::abs(determinant) > 0.,
                ExcMessage("Two walls of the y_junction mesh are parallel, "
                           "which the range of the angle between the left and "
                           "right branches should prevent."));
    return Point<2>(
      (first_offset * second_normal[1] - second_offset * first_normal[1]) /
        determinant,
      (first_normal[0] * second_offset - second_normal[0] * first_offset) /
        determinant);
  }

  /**
   * @brief Write a point as "(x, y)", for error messages.
   *
   * @param[in] point Point to write.
   *
   * @return The coordinates of the point, in parentheses.
   */
  std::string
  point_to_string(const Point<2> &point)
  {
    std::ostringstream stream;
    stream << "(" << point[0] << ", " << point[1] << ")";
    return stream.str();
  }
} // namespace

template <int dim, int spacedim>
GridYJunction<dim, spacedim>::GridYJunction(const std::string &grid_arguments)
{
  AssertThrow((dim == 2 && spacedim == 2),
              ExcMessage("The y_junction mesh is only supported in 2D space "
                         "with 2D elements."));

  const std::vector<std::string> arguments =
    Utilities::split_string_list(grid_arguments, ':');
  AssertThrow(arguments.size() == 7,
              ExcMessage("The y_junction mesh needs 7 grid arguments, "
                         "d_left : d_right : d_stem : L_left : L_right : "
                         "L_stem : angle, but " +
                         std::to_string(arguments.size()) + " were given."));

  const std::vector<double> values = Utilities::string_to_double(
    std::vector<std::string>(arguments.begin(), arguments.begin() + 6));
  for (const double value : values)
    AssertThrow(value > 0.,
                ExcMessage("The widths and lengths of the y_junction mesh "
                           "must be positive, but one of them is " +
                           std::to_string(value) + "."));

  left_width   = values[0];
  right_width  = values[1];
  stem_width   = values[2];
  left_length  = values[3];
  right_length = values[4];
  stem_length  = values[5];

  angle_between_branches = Utilities::string_to_double(arguments[6]);
  AssertThrow(angle_between_branches > 0. && angle_between_branches < 180.,
              ExcMessage("The angle between the left and right branches of "
                         "the y_junction mesh must be strictly between 0 and "
                         "180 degrees, but it is " +
                         std::to_string(angle_between_branches) +
                         ". Use the t_junction mesh for branches facing each "
                         "other."));
}

template <>
void
GridYJunction<2, 2>::make_grid(Triangulation<2, 2> &triangulation)
{
  // Tolerance, relative to the smallest width, below which two coordinates
  // are considered equal
  constexpr double relative_tolerance = 1e-10;

  const double smallest_width = std::min({left_width, right_width, stem_width});
  const double tolerance      = relative_tolerance * smallest_width;

  // Direction of the axis of each branch, from the junction to its opening,
  // and normal to it, turned counterclockwise from the direction. The walls
  // of a branch of width d are the lines p . normal = d / 2 and
  // p . normal = -d / 2.
  const double half_angle = 0.5 * angle_between_branches * numbers::PI / 180.;
  const Tensor<1, 2> left_direction(
    {-std::sin(half_angle), -std::cos(half_angle)});
  const Tensor<1, 2> right_direction(
    {std::sin(half_angle), -std::cos(half_angle)});
  const Tensor<1, 2> stem_direction({0., 1.});
  const auto         compute_normal = [](const Tensor<1, 2> &direction) {
    return Tensor<1, 2>({-direction[1], direction[0]});
  };
  const Tensor<1, 2> left_normal  = compute_normal(left_direction);
  const Tensor<1, 2> right_normal = compute_normal(right_direction);
  const Tensor<1, 2> stem_normal  = compute_normal(stem_direction);

  // Corners of the junction, where the walls of two neighboring branches
  // meet. The walls on the side of the normal are those of the left branch
  // facing the right branch, of the right branch facing the stem, and of the
  // stem facing the left branch.
  const Point<2> left_right_corner = intersect_lines(left_normal,
                                                     0.5 * left_width,
                                                     right_normal,
                                                     -0.5 * right_width);
  const Point<2> right_stem_corner = intersect_lines(right_normal,
                                                     0.5 * right_width,
                                                     stem_normal,
                                                     -0.5 * stem_width);
  const Point<2> stem_left_corner  = intersect_lines(stem_normal,
                                                    0.5 * stem_width,
                                                    left_normal,
                                                    -0.5 * left_width);

  // The corners, in counterclockwise order, delimit the junction. If they are
  // in clockwise order, the walls of the left and right branches facing each
  // other meet on the side of the stem, and the branches overlap.
  const std::array<Point<2>, 3> corners{
    {left_right_corner, right_stem_corner, stem_left_corner}};
  const Tensor<1, 2> first_side  = corners[1] - corners[0];
  const Tensor<1, 2> second_side = corners[2] - corners[0];
  const double       twice_junction_area =
    first_side[0] * second_side[1] - first_side[1] * second_side[0];
  AssertThrow(
    twice_junction_area > tolerance * smallest_width,
    ExcMessage(
      "With these widths and this angle, the branches of the y_junction mesh "
      "overlap: the walls of the left and right branches facing each other "
      "meet at " +
      point_to_string(left_right_corner) +
      ", which is not below the line through the corners where the walls of "
      "the stem meet those of the left and right branches, " +
      point_to_string(stem_left_corner) + " and " +
      point_to_string(right_stem_corner) +
      ". Use a narrower stem, widths of the left and right branches closer to "
      "each other, or another angle between them."));

  // Two cells across each branch, which match the two quadrilaterals of the
  // junction along each of its sides
  constexpr unsigned int n_cells_across_branch = 2;
  constexpr unsigned int n_cells_per_junction_half_side =
    n_cells_across_branch / 2;

  std::vector<Point<2>>    vertices;
  std::vector<CellData<2>> cells;

  // Junction: one quadrilateral per corner, between the corner, the middles
  // of the two sides of the junction that meet there, and the centroid of the
  // junction
  const Point<2> centroid = (corners[0] + corners[1] + corners[2]) / 3.;
  for (unsigned int i_corner = 0; i_corner < corners.size(); ++i_corner)
    {
      const Point<2> &corner      = corners[i_corner];
      const Point<2> &next_corner = corners[(i_corner + 1) % corners.size()];
      const Point<2> &previous_corner =
        corners[(i_corner + 2) % corners.size()];
      LetheGridTools::add_quadrilateral_block({{corner,
                                                0.5 * (corner + next_corner),
                                                0.5 *
                                                  (corner + previous_corner),
                                                centroid}},
                                              n_cells_per_junction_half_side,
                                              n_cells_per_junction_half_side,
                                              vertices,
                                              cells);
    }

  constexpr types::boundary_id left_opening_id  = 0;
  constexpr types::boundary_id right_opening_id = 1;
  constexpr types::boundary_id stem_opening_id  = 2;
  constexpr types::boundary_id wall_id          = 3;

  // Branches, each with the corners of the junction on its wall on the side
  // of the normal and on its other wall
  struct Branch
  {
    Tensor<1, 2>       direction;
    Tensor<1, 2>       normal;
    double             width;
    double             length;
    Point<2>           normal_side_corner;
    Point<2>           other_side_corner;
    types::boundary_id opening_id;
  };
  const std::array<Branch, 3> branches{{{left_direction,
                                         left_normal,
                                         left_width,
                                         left_length,
                                         left_right_corner,
                                         stem_left_corner,
                                         left_opening_id},
                                        {right_direction,
                                         right_normal,
                                         right_width,
                                         right_length,
                                         right_stem_corner,
                                         left_right_corner,
                                         right_opening_id},
                                        {stem_direction,
                                         stem_normal,
                                         stem_width,
                                         stem_length,
                                         stem_left_corner,
                                         right_stem_corner,
                                         stem_opening_id}}};

  // The opening of a branch is at its length, along its axis, from the corner
  // of the junction farthest along this axis. The cells are about half as
  // long as the branch is wide.
  std::array<double, 3> opening_distances{};
  for (unsigned int i_branch = 0; i_branch < branches.size(); ++i_branch)
    {
      const Branch &branch = branches[i_branch];
      opening_distances[i_branch] =
        std::max(branch.normal_side_corner * branch.direction,
                 branch.other_side_corner * branch.direction) +
        branch.length;

      const Point<2>     opening_center(opening_distances[i_branch] *
                                    branch.direction);
      const Tensor<1, 2> half_opening = 0.5 * branch.width * branch.normal;
      const double       junction_side_distance =
        0.5 * (branch.normal_side_corner + branch.other_side_corner) *
        branch.direction;
      LetheGridTools::add_quadrilateral_block(
        {{branch.normal_side_corner,
          branch.other_side_corner,
          opening_center + half_opening,
          opening_center - half_opening}},
        n_cells_across_branch,
        LetheGridTools::compute_n_cells(opening_distances[i_branch] -
                                          junction_side_distance,
                                        branch.width / n_cells_across_branch),
        vertices,
        cells);
    }

  // Merge the vertices that the blocks share
  SubCellData               subcell_data;
  std::vector<unsigned int> considered_vertices;
  GridTools::delete_duplicated_vertices(
    vertices, cells, subcell_data, considered_vertices, tolerance);

  // The junction cells do not see the lines they share with the branches in
  // the same orientation as the branch cells, and their children would not be
  // connected after a refinement
  GridTools::consistently_order_cells(cells);
  triangulation.create_triangulation(vertices, cells, subcell_data);

  for (const auto &cell : triangulation.active_cell_iterators())
    for (const auto &face : cell->face_iterators())
      {
        if (!face->at_boundary())
          continue;

        face->set_boundary_id(wall_id);
        const Point<2> face_center = face->center();
        for (unsigned int i_branch = 0; i_branch < branches.size(); ++i_branch)
          {
            const Branch &branch = branches[i_branch];
            if (std::abs(face_center * branch.direction -
                         opening_distances[i_branch]) < tolerance &&
                std::abs(face_center * branch.normal) <
                  0.5 * branch.width + tolerance)
              face->set_boundary_id(branch.opening_id);
          }
      }
}

// Fallback for the unsupported dimensions, which the constructor already
// rejects
template <int dim, int spacedim>
void
GridYJunction<dim, spacedim>::make_grid(
  Triangulation<dim, spacedim> & /*triangulation*/)
{
  AssertThrow(false,
              ExcMessage("The y_junction mesh is only supported in 2D space "
                         "with 2D elements."));
}

template class GridYJunction<2, 2>;
template class GridYJunction<2, 3>;
template class GridYJunction<3, 3>;
