// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/grid_rushton_mixer.h>
#include <core/utilities.h>

#include <deal.II/base/exceptions.h>
#include <deal.II/base/point.h>
#include <deal.II/base/tensor.h>
#include <deal.II/base/types.h>
#include <deal.II/base/utilities.h>

#include <deal.II/grid/cell_data.h>
#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/manifold_lib.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <numbers>
#include <numeric>
#include <string>
#include <vector>

using namespace dealii;

namespace
{
  // Boundary ids of the rotor, before the shift applied by the merge
  constexpr types::boundary_id rotor_shaft_boundary_id        = 0;
  constexpr types::boundary_id rotor_disc_boundary_id         = 1;
  constexpr types::boundary_id rotor_blade_boundary_id        = 2;
  constexpr types::boundary_id rotor_floor_boundary_id        = 3;
  constexpr types::boundary_id rotor_free_surface_boundary_id = 4;
  constexpr types::boundary_id rotor_interface_boundary_id    = 5;

  // Boundary ids of the stator
  constexpr types::boundary_id stator_interface_boundary_id    = 0;
  constexpr types::boundary_id stator_wall_boundary_id         = 1;
  constexpr types::boundary_id stator_baffle_boundary_id       = 2;
  constexpr types::boundary_id stator_floor_boundary_id        = 3;
  constexpr types::boundary_id stator_free_surface_boundary_id = 4;

  // Manifold id of the cylindrical manifold around the tank axis
  constexpr types::manifold_id axis_manifold_id = 0;

  // Tolerance, relative to the tank diameter, used to merge coincident grid
  // lines and to identify the part of the mixer to which a face belongs
  constexpr double relative_tolerance = 1e-8;

  // The constants below control the quality of the coarse mesh. They were
  // selected by minimizing the aspect ratio and the skewness over mixers with
  // different impeller diameters, clearances, liquid heights and numbers of
  // blades and baffles. The quality depends only weakly on their exact values.

  // Smallest default number of angular cells. With fewer cells, those at the
  // tank wall are too wide and too skewed.
  constexpr unsigned int minimum_number_of_angular_cells = 20;

  // Ratio between the heights of consecutive cells away from the impeller
  constexpr double axial_growth_ratio = 1.3;

  // Number of times the cell heights at the interface are averaged with those
  // of their neighbors, so that the thin cells of the impeller do not extend
  // to the tank wall
  constexpr unsigned int n_smoothing_passes = 8;

  // Number of layers of cells, above and below the blades, over which the
  // angular lines return to their uniform distribution
  constexpr unsigned int n_blade_transition_layers = 2;

  // Radius, relative to the impeller diameter, to which the block of cells
  // around the axis widens below the shaft
  constexpr double core_radius_ratio = 0.375;

  // Distance from the axis to the corners of the square at the center of that
  // block, relative to its radius, and bulge of the sides of the square,
  // relative to the distance from the axis to the middle of a side. The bulge
  // avoids cells with angles close to 180 degrees at the corners.
  constexpr double core_corner_ratio = 0.77;
  constexpr double core_bulge        = 0.6;

  /**
   * @brief Number of cells of size @p cell_size that fit best in a length.
   *
   * @param[in] length The length to divide.
   * @param[in] cell_size The target cell size.
   *
   * @return The number of cells, at least one.
   */
  unsigned int
  compute_n_cells(const double length, const double cell_size)
  {
    return std::max(1u,
                    static_cast<unsigned int>(std::round(length / cell_size)));
  }

  /**
   * @brief Place radial grid lines on the given radii and between them.
   *
   * @param[in] radii The radii of the parts of the mixer, in any order.
   * Coincident radii are merged.
   * @param[in] tolerance The distance below which two radii coincide.
   * @param[in] cell_size The target cell size as a function of the radius.
   *
   * @return The radii of the grid lines, in increasing order.
   */
  std::vector<double>
  compute_radial_lines(std::vector<double>                        radii,
                       const double                               tolerance,
                       const std::function<double(const double)> &cell_size)
  {
    std::ranges::sort(radii);
    const auto duplicates =
      std::ranges::unique(radii, [tolerance](const double a, const double b) {
        return std::abs(a - b) <= tolerance;
      });
    radii.erase(duplicates.begin(), duplicates.end());

    std::vector<double> lines = {radii.front()};
    for (unsigned int i = 0; i + 1 < radii.size(); ++i)
      {
        const double       length = radii[i + 1] - radii[i];
        const unsigned int n_cells =
          compute_n_cells(length, cell_size(0.5 * (radii[i] + radii[i + 1])));
        for (unsigned int k = 1; k < n_cells; ++k)
          lines.push_back(radii[i] + length * k / n_cells);
        lines.push_back(radii[i + 1]);
      }
    return lines;
  }

  /**
   * @brief Index of the grid line that lies at a given position.
   *
   * @param[in] lines The positions of the grid lines.
   * @param[in] position The position to find.
   *
   * @return The index of the closest line.
   */
  unsigned int
  find_line(const std::vector<double> &lines, const double position)
  {
    const auto closest =
      std::ranges::min_element(lines, {}, [position](const double line) {
        return std::abs(line - position);
      });
    return std::distance(lines.begin(), closest);
  }

  /**
   * @brief Fill a length with cells that grow away from the impeller.
   *
   * @param[in] length The length to fill.
   * @param[in] impeller_cell_size The height of the cells of the impeller.
   * @param[in] maximum_cell_size The size at which the growth stops.
   *
   * @return The sizes of the cells, starting from the impeller.
   */
  std::vector<double>
  compute_growing_sizes(const double length,
                        const double impeller_cell_size,
                        const double maximum_cell_size)
  {
    std::vector<double> sizes;
    double              total_size = 0.;
    double              size       = impeller_cell_size;
    while (total_size < length)
      {
        size = std::min(size * axial_growth_ratio, maximum_cell_size);
        sizes.push_back(size);
        total_size += size;
      }

    // Remove the last cell if most of it is outside, then scale the cells to
    // fill the length exactly
    if (sizes.size() > 1 && total_size - length > 0.5 * sizes.back())
      {
        total_size -= sizes.back();
        sizes.pop_back();
      }
    for (double &cell_size : sizes)
      cell_size *= length / total_size;
    return sizes;
  }

  /**
   * @brief Heights of the axial grid lines.
   *
   * The lines have the same indices in the whole tank, but their heights depend
   * on the radius.
   */
  struct AxialLines
  {
    /// Heights up to the disc rim, where two lines follow the disc
    std::vector<double> disc;
    /// Heights at the blade tips, where the lines divide the blades equally
    std::vector<double> blade_tip;
    /// Heights at the mortar interface and in the stator
    std::vector<double> interface;
    /// Index of the line at the bottom of the blades
    unsigned int blade_bottom;
    /// Index of the line at the bottom of the disc
    unsigned int disc_bottom;
    /// Index of the line at the top of the blades
    unsigned int blade_top;
  };

  /**
   * @brief Compute the heights of the axial grid lines.
   *
   * @param[in] geometry The dimensions of the mixer.
   *
   * @return The heights of the lines.
   */
  AxialLines
  compute_axial_lines(const RushtonGeometry &geometry)
  {
    // Away from the impeller, the cells are as high as they are wide at the
    // interface
    const double maximum_cell_size = std::numbers::pi *
                                     geometry.interface_diameter /
                                     geometry.number_of_angular_cells;

    // The disc has one layer of cells, with n_side_layers layers on each side
    const double side_height =
      0.5 * (geometry.blade_height - geometry.disc_thickness);
    const unsigned int n_side_layers =
      compute_n_cells(side_height, maximum_cell_size);
    const unsigned int n_blade_layers  = 2 * n_side_layers + 1;
    const double       blade_cell_size = geometry.blade_height / n_blade_layers;

    std::vector<double> sizes_below =
      compute_growing_sizes(geometry.blade_bottom(),
                            blade_cell_size,
                            maximum_cell_size);
    std::ranges::reverse(sizes_below);
    const std::vector<double> sizes_above =
      compute_growing_sizes(geometry.liquid_height - geometry.blade_top(),
                            blade_cell_size,
                            maximum_cell_size);

    AxialLines lines;
    lines.blade_bottom = sizes_below.size();
    lines.disc_bottom  = lines.blade_bottom + n_side_layers;
    lines.blade_top    = lines.blade_bottom + n_blade_layers;

    // Add the cells above and below the blades to those of the blades
    const auto add_outer_sizes = [&](const std::vector<double> &blade_sizes) {
      std::vector<double> sizes = sizes_below;
      sizes.insert(sizes.end(), blade_sizes.begin(), blade_sizes.end());
      sizes.insert(sizes.end(), sizes_above.begin(), sizes_above.end());
      return sizes;
    };
    std::vector<double> disc_layers(n_blade_layers,
                                    side_height / n_side_layers);
    disc_layers[n_side_layers]           = geometry.disc_thickness;
    const std::vector<double> disc_sizes = add_outer_sizes(disc_layers);
    const std::vector<double> blade_tip_sizes =
      add_outer_sizes(std::vector<double>(n_blade_layers, blade_cell_size));

    // The averaging conserves the sum of the cell heights
    std::vector<double> interface_sizes = blade_tip_sizes;
    const unsigned int  n_layers        = interface_sizes.size();
    for (unsigned int pass = 0; pass < n_smoothing_passes; ++pass)
      {
        const std::vector<double> sizes = interface_sizes;
        for (unsigned int k = 0; k < n_layers; ++k)
          interface_sizes[k] = 0.25 * sizes[k > 0 ? k - 1 : 0] +
                               0.5 * sizes[k] +
                               0.25 * sizes[std::min(k + 1, n_layers - 1)];
      }

    // Add the cell heights, and place the last line exactly on the free
    // surface
    const auto compute_heights = [&geometry](const std::vector<double> &sizes) {
      std::vector<double> heights(sizes.size() + 1, 0.);
      std::partial_sum(sizes.begin(), sizes.end(), heights.begin() + 1);
      heights.back() = geometry.liquid_height;
      return heights;
    };
    lines.disc      = compute_heights(disc_sizes);
    lines.blade_tip = compute_heights(blade_tip_sizes);
    lines.interface = compute_heights(interface_sizes);
    return lines;
  }

  /**
   * @brief Half of the angle covered by a plate of constant thickness.
   *
   * @param[in] thickness The thickness of the plate.
   * @param[in] radius The radius at which the angle is computed.
   *
   * @return The angle between the middle plane and one side of the plate.
   */
  double
  compute_plate_half_angle(const double thickness, const double radius)
  {
    return std::asin(0.5 * thickness / radius);
  }

  /**
   * @brief Angle of a grid line that follows equally spaced plates.
   *
   * The first cell of each of the @p n_plates sectors is the plate. The other
   * cells of the sector share the space up to the next plate.
   *
   * @param[in] i_angle The index of the line.
   * @param[in] n_angular_cells The number of angular cells.
   * @param[in] n_plates The number of plates.
   * @param[in] half_angle Half of the angle covered by a plate.
   * @param[in] weight The weight of the plates in the position of the line. The
   * lines are uniform for 0 and follow the plates for 1.
   *
   * @return The angle of the line.
   */
  double
  compute_line_angle(const unsigned int i_angle,
                     const unsigned int n_angular_cells,
                     const unsigned int n_plates,
                     const double       half_angle,
                     const double       weight)
  {
    const double uniform_angle =
      2. * std::numbers::pi * i_angle / n_angular_cells;
    if (weight <= 0.)
      return uniform_angle;

    const unsigned int n_sector_cells = n_angular_cells / n_plates;
    const unsigned int i_sector       = i_angle / n_sector_cells;
    const unsigned int i_line         = i_angle % n_sector_cells;
    const double       sector_angle   = 2. * std::numbers::pi / n_plates;
    const double       plate_angle =
      i_sector * sector_angle + std::numbers::pi / n_angular_cells;

    const double angle = (i_line == 0) ?
                           plate_angle - half_angle :
                           plate_angle + half_angle +
                             (i_line - 1) * (sector_angle - 2. * half_angle) /
                               (n_sector_cells - 1);
    return (1. - weight) * uniform_angle + weight * angle;
  }

  /**
   * @brief Structured grid in the (r, theta, z) directions.
   *
   * It gives the index of a vertex from the indices of its grid lines. The
   * angular direction is periodic.
   */
  struct PolarGrid
  {
    unsigned int n_radial_lines;
    unsigned int n_angular_cells;
    unsigned int n_axial_lines;

    unsigned int
    vertex_index(const unsigned int i_radius,
                 const unsigned int i_angle,
                 const unsigned int i_height) const
    {
      return (i_radius * n_angular_cells + i_angle % n_angular_cells) *
               n_axial_lines +
             i_height;
    }
  };

  /**
   * @brief Point at given cylindrical coordinates.
   *
   * @param[in] radius The distance to the axis.
   * @param[in] angle The angle.
   * @param[in] height The height.
   *
   * @return The point.
   */
  Point<3>
  make_point(const double radius, const double angle, const double height)
  {
    return {radius * std::cos(angle), radius * std::sin(angle), height};
  }

  /**
   * @brief Add the cells of a structured grid that are filled with fluid.
   *
   * @param[in] grid The structured grid.
   * @param[in] is_solid Whether the cell with the given radial, angular and
   * axial indices is inside a solid.
   * @param[in,out] cells The cells of the mesh.
   */
  void
  add_polar_cells(const PolarGrid                               &grid,
                  const std::function<bool(const unsigned int,
                                           const unsigned int,
                                           const unsigned int)> &is_solid,
                  std::vector<CellData<3>>                      &cells)
  {
    for (unsigned int i = 0; i + 1 < grid.n_radial_lines; ++i)
      for (unsigned int j = 0; j < grid.n_angular_cells; ++j)
        for (unsigned int k = 0; k + 1 < grid.n_axial_lines; ++k)
          {
            if (is_solid(i, j, k))
              continue;

            CellData<3> cell;
            for (unsigned int v = 0; v < 8; ++v)
              cell.vertices[v] =
                grid.vertex_index(i + v % 2, j + (v / 2) % 2, k + v / 4);
            cell.manifold_id = axis_manifold_id;
            cells.push_back(cell);
          }
  }

  /**
   * @brief Mesh the region around the axis, below the shaft.
   *
   * Each layer has a square in the center, divided into a structured grid, and
   * one ring of cells between the square and the innermost line of the polar
   * grid.
   *
   * @param[in] grid The structured grid of the rotor.
   * @param[in] n_layers The number of layers, starting from the floor.
   * @param[in,out] vertices The vertices of the mesh. Those of @p grid must be
   * the first ones.
   * @param[in,out] cells The cells of the mesh.
   */
  void
  add_core_cells(const PolarGrid          &grid,
                 const unsigned int        n_layers,
                 std::vector<Point<3>>    &vertices,
                 std::vector<CellData<3>> &cells)
  {
    // The square has n_x and n_y cells per side, so that its perimeter has as
    // many cells as the polar grid
    const unsigned int n_angular_cells = grid.n_angular_cells;
    const unsigned int n_x             = n_angular_cells / 4;
    const unsigned int n_y             = n_angular_cells / 2 - n_x;

    // Corners of the square, for a core of unit radius
    const std::array<unsigned int, 4> corner_lines = {
      {0, n_x, n_x + n_y, 2 * n_x + n_y}};
    std::array<Tensor<1, 2>, 4> corners;
    for (unsigned int c = 0; c < 4; ++c)
      {
        const double angle =
          2. * std::numbers::pi * corner_lines[c] / n_angular_cells;
        corners[c][0] = core_corner_ratio * std::cos(angle);
        corners[c][1] = core_corner_ratio * std::sin(angle);
      }

    // Point of the curved side that goes from one corner to another
    const auto get_side_point = [&corners](const unsigned int start,
                                           const unsigned int end,
                                           const double       t) {
      return (1. - t) * corners[start] + t * corners[end] +
             core_bulge * t * (1. - t) * 0.5 * (corners[start] + corners[end]);
    };

    // Vertices of the square, by transfinite interpolation of its sides
    std::vector<Tensor<1, 2>> square;
    square.reserve((n_x + 1) * (n_y + 1));
    for (unsigned int x = 0; x <= n_x; ++x)
      for (unsigned int y = 0; y <= n_y; ++y)
        {
          const double u = static_cast<double>(x) / n_x;
          const double v = static_cast<double>(y) / n_y;
          square.push_back(
            (1. - v) * get_side_point(0, 1, u) + v * get_side_point(3, 2, u) +
            (1. - u) * get_side_point(0, 3, v) + u * get_side_point(1, 2, v) -
            (1. - u) * (1. - v) * corners[0] - u * (1. - v) * corners[1] -
            u * v * corners[2] - (1. - u) * v * corners[3]);
        }

    const unsigned int first_core_vertex = vertices.size();
    for (unsigned int k = 0; k <= n_layers; ++k)
      {
        const Point<3> polar_vertex = vertices[grid.vertex_index(0, 0, k)];
        const double core_radius = std::hypot(polar_vertex[0], polar_vertex[1]);
        for (const Tensor<1, 2> &point : square)
          vertices.emplace_back(core_radius * point[0],
                                core_radius * point[1],
                                polar_vertex[2]);
      }

    const auto core_vertex_index = [&](const unsigned int x,
                                       const unsigned int y,
                                       const unsigned int k) {
      return first_core_vertex + k * (n_x + 1) * (n_y + 1) + x * (n_y + 1) + y;
    };

    // Vertex of the perimeter of the square in front of an angular line
    const auto perimeter_vertex_index = [&](const unsigned int i_angle,
                                            const unsigned int k) {
      const unsigned int j = i_angle % n_angular_cells;
      if (j < n_x)
        return core_vertex_index(j, 0, k);
      if (j < n_x + n_y)
        return core_vertex_index(n_x, j - n_x, k);
      if (j < 2 * n_x + n_y)
        return core_vertex_index(2 * n_x + n_y - j, n_y, k);
      return core_vertex_index(0, n_angular_cells - j, k);
    };

    // These cells keep the default flat manifold
    for (unsigned int k = 0; k < n_layers; ++k)
      {
        for (unsigned int x = 0; x < n_x; ++x)
          for (unsigned int y = 0; y < n_y; ++y)
            {
              CellData<3> cell;
              for (unsigned int v = 0; v < 8; ++v)
                cell.vertices[v] =
                  core_vertex_index(x + v % 2, y + (v / 2) % 2, k + v / 4);
              cells.push_back(cell);
            }

        for (unsigned int j = 0; j < n_angular_cells; ++j)
          {
            CellData<3> cell;
            for (unsigned int v = 0; v < 8; ++v)
              {
                const unsigned int i_angle  = j + (v / 2) % 2;
                const unsigned int i_height = k + v / 4;
                cell.vertices[v]            = (v % 2 == 0) ?
                                                perimeter_vertex_index(i_angle, i_height) :
                                                grid.vertex_index(0, i_angle, i_height);
              }
            cells.push_back(cell);
          }
      }
  }

  /**
   * @brief Create the vertices and the cells of the rotor.
   *
   * @param[in] geometry The dimensions of the mixer.
   * @param[out] vertices The vertices of the mesh.
   * @param[out] cells The cells of the mesh.
   */
  void
  build_rotor(const RushtonGeometry    &geometry,
              std::vector<Point<3>>    &vertices,
              std::vector<CellData<3>> &cells)
  {
    const unsigned int n_angular_cells  = geometry.number_of_angular_cells;
    const double       shaft_radius     = geometry.shaft_radius();
    const double       interface_radius = geometry.interface_radius();
    const double       blade_tip_radius = geometry.blade_tip_radius();
    const double       tolerance = relative_tolerance * geometry.tank_diameter;

    // The radial cell size is the average of the cell widths at the interface
    // and at the radius considered
    const std::vector<double> radii = compute_radial_lines(
      {shaft_radius,
       geometry.blade_root_radius(),
       geometry.disc_radius(),
       blade_tip_radius,
       interface_radius},
      tolerance,
      [interface_radius, n_angular_cells](const double radius) {
        return std::numbers::pi * (interface_radius + radius) / n_angular_cells;
      });
    const AxialLines heights = compute_axial_lines(geometry);

    const unsigned int i_root = find_line(radii, geometry.blade_root_radius());
    const unsigned int i_disc = find_line(radii, geometry.disc_radius());
    const unsigned int i_tip  = find_line(radii, blade_tip_radius);

    const PolarGrid grid{.n_radial_lines =
                           static_cast<unsigned int>(radii.size()),
                         .n_angular_cells = n_angular_cells,
                         .n_axial_lines =
                           static_cast<unsigned int>(heights.disc.size())};

    // Radius of the core at the floor, when the shaft stops at the impeller
    const bool shaft_reaches_floor =
      geometry.shaft_end == RushtonGeometry::ShaftEnd::floor;
    const double core_radius =
      std::min(std::max(shaft_radius,
                        core_radius_ratio * geometry.impeller_diameter),
               0.5 * (shaft_radius + interface_radius));

    vertices.reserve(grid.n_radial_lines * n_angular_cells *
                     grid.n_axial_lines);
    for (unsigned int i = 0; i < grid.n_radial_lines; ++i)
      for (unsigned int j = 0; j < n_angular_cells; ++j)
        for (unsigned int k = 0; k < grid.n_axial_lines; ++k)
          {
            const bool   is_below = k < heights.blade_bottom;
            const bool   is_above = k > heights.blade_top;
            const double distance_to_blades =
              is_below ? geometry.blade_bottom() - heights.disc[k] :
              is_above ? heights.disc[k] - geometry.blade_top() :
                         0.;

            // Away from the blades, the radial lines spread evenly. The
            // transition is smooth and as long as the rotor is wide.
            const double x =
              std::min(1.,
                       distance_to_blades / (interface_radius - shaft_radius));
            const double spread_weight = x * x * (3. - 2. * x);
            const double inner_radius =
              (is_below && !shaft_reaches_floor) ? core_radius : shaft_radius;
            const double spread_radius =
              inner_radius +
              (interface_radius - inner_radius) * i / (grid.n_radial_lines - 1);
            const double radius =
              (1. - spread_weight) * radii[i] + spread_weight * spread_radius;

            // The height goes from the lines of the disc to those of the blade
            // tips, and then to those of the interface
            double height = heights.disc[k];
            if (i > i_tip)
              {
                const double weight = (radii[i] - blade_tip_radius) /
                                      (interface_radius - blade_tip_radius);
                height = (1. - weight) * heights.blade_tip[k] +
                         weight * heights.interface[k];
              }
            else if (i > i_disc)
              {
                const double weight =
                  (radii[i] - geometry.disc_radius()) /
                  (blade_tip_radius - geometry.disc_radius());
                height = (1. - weight) * heights.disc[k] +
                         weight * heights.blade_tip[k];
              }

            // The angular lines follow the blades, and return to a uniform
            // distribution at the shaft, at the interface, and a few layers
            // above and below the blades
            const unsigned int n_layers_to_blades =
              is_below ? heights.blade_bottom - k :
              is_above ? k - heights.blade_top :
                         0;
            double blade_weight =
              1. - static_cast<double>(
                     std::min(n_layers_to_blades, n_blade_transition_layers)) /
                     n_blade_transition_layers;
            if (i < i_root)
              blade_weight *= (radii[i] - shaft_radius) /
                              (geometry.blade_root_radius() - shaft_radius);
            else if (i > i_tip)
              blade_weight *= (interface_radius - radii[i]) /
                              (interface_radius - blade_tip_radius);
            const double angle = compute_line_angle(
              j,
              n_angular_cells,
              geometry.number_of_blades,
              compute_plate_half_angle(geometry.blade_thickness, radii[i]),
              blade_weight);

            vertices.push_back(make_point(radius, angle, height));
          }

    const unsigned int n_sector_cells =
      n_angular_cells / geometry.number_of_blades;
    add_polar_cells(
      grid,
      [&](const unsigned int i, const unsigned int j, const unsigned int k) {
        const bool is_in_disc = i < i_disc && k == heights.disc_bottom;
        const bool is_in_blade =
          i >= i_root && i < i_tip && j % n_sector_cells == 0 &&
          k >= heights.blade_bottom && k < heights.blade_top;
        return is_in_disc || is_in_blade;
      },
      cells);

    if (!shaft_reaches_floor)
      add_core_cells(grid, heights.blade_bottom, vertices, cells);
  }

  /**
   * @brief Create the vertices and the cells of the stator.
   *
   * @param[in] geometry The dimensions of the mixer.
   * @param[out] vertices The vertices of the mesh.
   * @param[out] cells The cells of the mesh.
   */
  void
  build_stator(const RushtonGeometry    &geometry,
               std::vector<Point<3>>    &vertices,
               std::vector<CellData<3>> &cells)
  {
    const unsigned int n_angular_cells    = geometry.number_of_angular_cells;
    const double       interface_radius   = geometry.interface_radius();
    const double       baffle_root_radius = geometry.baffle_root_radius();
    const bool         has_baffles        = geometry.number_of_baffles > 0;

    // The radial cell size is the cell width at the radius considered
    std::vector<double> part_radii = {interface_radius, geometry.tank_radius()};
    if (has_baffles)
      part_radii.push_back(baffle_root_radius);
    const std::vector<double> radii =
      compute_radial_lines(part_radii,
                           relative_tolerance * geometry.tank_diameter,
                           [n_angular_cells](const double radius) {
                             return 2. * std::numbers::pi * radius /
                                    n_angular_cells;
                           });

    // The heights are those of the interface, so that both sides match
    const std::vector<double> heights = compute_axial_lines(geometry).interface;

    const PolarGrid grid{.n_radial_lines =
                           static_cast<unsigned int>(radii.size()),
                         .n_angular_cells = n_angular_cells,
                         .n_axial_lines =
                           static_cast<unsigned int>(heights.size())};

    vertices.reserve(grid.n_radial_lines * n_angular_cells *
                     grid.n_axial_lines);
    for (const double radius : radii)
      {
        // The angular lines are uniform at the interface and follow the
        // baffles from their roots to the wall
        const double baffle_weight =
          has_baffles ? std::min(1.,
                                 (radius - interface_radius) /
                                   (baffle_root_radius - interface_radius)) :
                        0.;
        const double baffle_half_angle =
          has_baffles ?
            compute_plate_half_angle(geometry.baffle_thickness, radius) :
            0.;
        for (unsigned int j = 0; j < n_angular_cells; ++j)
          {
            const double angle = compute_line_angle(j,
                                                    n_angular_cells,
                                                    geometry.number_of_baffles,
                                                    baffle_half_angle,
                                                    baffle_weight);
            for (const double height : heights)
              vertices.push_back(make_point(radius, angle, height));
          }
      }

    const unsigned int i_baffle = find_line(radii, baffle_root_radius);
    const unsigned int n_sector_cells =
      has_baffles ? n_angular_cells / geometry.number_of_baffles : 0;
    add_polar_cells(
      grid,
      [&](const unsigned int i,
          const unsigned int j,
          const unsigned int /*k*/) {
        return has_baffles && i >= i_baffle && j % n_sector_cells == 0;
      },
      cells);
  }

  /**
   * @brief Set the boundary ids, and the manifold ids of the cells and faces.
   *
   * @param[in] geometry The dimensions of the mixer.
   * @param[in] is_rotor Whether the triangulation is the rotor or the stator.
   * @param[in,out] triangulation The mesh, without refinement.
   */
  void
  set_boundary_and_manifold_ids(const RushtonGeometry &geometry,
                                const bool             is_rotor,
                                Triangulation<3, 3>   &triangulation)
  {
    const double tolerance = relative_tolerance * geometry.tank_diameter;
    const auto   is_at = [tolerance](const double value, const double target) {
      return std::abs(value - target) < tolerance;
    };

    // The faces and edges of the cells around the axis stay flat, except where
    // they are shared with a cell of the polar grid
    for (const auto &cell : triangulation.active_cell_iterators())
      if (cell->manifold_id() == axis_manifold_id)
        cell->set_all_manifold_ids(axis_manifold_id);

    for (const auto &face : triangulation.active_face_iterators())
      {
        if (!face->at_boundary())
          continue;

        double minimum_radius = std::numeric_limits<double>::max();
        double maximum_radius = 0.;
        double minimum_height = std::numeric_limits<double>::max();
        double maximum_height = 0.;
        for (const unsigned int v : face->vertex_indices())
          {
            const Point<3> &vertex = face->vertex(v);
            const double    radius = std::hypot(vertex[0], vertex[1]);
            minimum_radius         = std::min(minimum_radius, radius);
            maximum_radius         = std::max(maximum_radius, radius);
            minimum_height         = std::min(minimum_height, vertex[2]);
            maximum_height         = std::max(maximum_height, vertex[2]);
          }
        const bool is_horizontal  = is_at(minimum_height, maximum_height);
        const bool is_cylindrical = is_at(minimum_radius, maximum_radius);
        const auto is_on_cylinder = [&](const double radius) {
          return is_cylindrical && is_at(minimum_radius, radius);
        };

        types::boundary_id boundary_id;
        if (is_at(maximum_height, 0.))
          boundary_id =
            is_rotor ? rotor_floor_boundary_id : stator_floor_boundary_id;
        else if (is_at(minimum_height, geometry.liquid_height))
          boundary_id = is_rotor ? rotor_free_surface_boundary_id :
                                   stator_free_surface_boundary_id;
        else if (is_on_cylinder(geometry.interface_radius()))
          boundary_id = is_rotor ? rotor_interface_boundary_id :
                                   stator_interface_boundary_id;
        else if (!is_rotor)
          boundary_id = is_on_cylinder(geometry.tank_radius()) ?
                          stator_wall_boundary_id :
                          stator_baffle_boundary_id;
        else
          {
            const bool is_shaft_end =
              is_horizontal && is_at(minimum_height, geometry.blade_bottom()) &&
              maximum_radius < geometry.shaft_radius() + tolerance;
            const bool is_on_disc =
              std::abs(minimum_height - geometry.impeller_clearance) <
                0.5 * geometry.disc_thickness + tolerance &&
              std::abs(maximum_height - geometry.impeller_clearance) <
                0.5 * geometry.disc_thickness + tolerance &&
              maximum_radius < geometry.disc_radius() + tolerance;

            if (is_on_cylinder(geometry.shaft_radius()) || is_shaft_end)
              boundary_id = rotor_shaft_boundary_id;
            else if (is_on_disc)
              boundary_id = rotor_disc_boundary_id;
            else
              boundary_id = rotor_blade_boundary_id;
          }
        face->set_boundary_id(boundary_id);

        // The only vertical faces that are not on a cylinder are the sides of
        // the blades and baffles, which are planes
        if (!is_horizontal && !is_cylindrical)
          face->set_all_manifold_ids(numbers::flat_manifold_id);
      }
  }
} // namespace



RushtonGeometry::RushtonGeometry(const std::string &grid_arguments)
{
  // Separate the names and the values
  std::map<std::string, std::string> arguments;
  for (const std::string &argument :
       Utilities::split_string_list(grid_arguments, ':'))
    {
      const std::string::size_type position = argument.find('=');
      AssertThrow(
        position != std::string::npos && position + 1 < argument.size(),
        ExcMessage("The grid arguments of the Rushton mixer must have the "
                   "form 'name = value : name = value', but one of them is '" +
                   argument + "'."));
      const std::string name   = Utilities::trim(argument.substr(0, position));
      const std::string value  = Utilities::trim(argument.substr(position + 1));
      const bool        is_new = arguments.try_emplace(name, value).second;
      AssertThrow(is_new,
                  ExcMessage("The grid argument '" + name +
                             "' of the Rushton mixer is given twice."));
    }

  // Each value is removed from the map once read, so that only the unknown
  // arguments remain at the end
  std::string known_names;
  const auto  read_value = [&](const std::string &name,
                              const std::string &default_value) {
    known_names += (known_names.empty() ? "" : ", ") + name;
    const auto argument = arguments.find(name);
    if (argument == arguments.end())
      return default_value;
    const std::string value = argument->second;
    arguments.erase(argument);
    return value;
  };
  const auto read_length = [&](const std::string &name,
                               const double       default_value) {
    const std::string value = read_value(name, "");
    const double      length =
      value.empty() ? default_value : Utilities::string_to_double(value);
    AssertThrow(length > 0.,
                ExcMessage(
                  "The " + name +
                  " of the Rushton mixer must be positive, but it is " +
                  Utilities::to_string(length) + "."));
    return length;
  };
  const auto read_number = [&](const std::string &name,
                               const unsigned int default_value,
                               const int          minimum) {
    const int number =
      Utilities::string_to_int(read_value(name, std::to_string(default_value)));
    AssertThrow(number >= minimum,
                ExcMessage("The " + name +
                           " of the Rushton mixer must be at least " +
                           std::to_string(minimum) + ", but it is " +
                           std::to_string(number) + "."));
    return static_cast<unsigned int>(number);
  };

  tank_diameter      = read_length("tank diameter", 1.);
  liquid_height      = read_length("liquid height", tank_diameter);
  impeller_diameter  = read_length("impeller diameter", tank_diameter / 3.);
  impeller_clearance = read_length("impeller clearance", tank_diameter / 3.);
  number_of_blades   = read_number("number of blades", 6, 1);
  blade_length       = read_length("blade length", impeller_diameter / 4.);
  blade_height       = read_length("blade height", impeller_diameter / 5.);
  blade_thickness    = read_length("blade thickness", 0.03 * impeller_diameter);
  disc_diameter      = read_length("disc diameter", 0.75 * impeller_diameter);
  disc_thickness     = read_length("disc thickness", 0.03 * impeller_diameter);
  shaft_diameter     = read_length("shaft diameter", 0.3 * impeller_diameter);
  shaft_end = string_to_enum<ShaftEnd>(read_value("shaft end", "impeller"));
  number_of_baffles = read_number("number of baffles", 4, 0);
  baffle_width      = read_length("baffle width", tank_diameter / 10.);
  baffle_thickness  = read_length("baffle thickness", tank_diameter / 100.);

  // Halfway between the blade tips and the baffles, or the wall without baffles
  const double outer_diameter =
    number_of_baffles > 0 ? 2. * baffle_root_radius() : tank_diameter;
  interface_diameter = read_length("interface diameter",
                                   0.5 * (impeller_diameter + outer_diameter));

  // The angular cells must be shared equally between the blades and between the
  // baffles, with at least two cells between two of them. Their number must be
  // even to mesh the region below the shaft.
  const unsigned int multiple =
    std::lcm(2u, std::lcm(number_of_blades, std::max(1u, number_of_baffles)));
  const unsigned int minimum_number = std::max({minimum_number_of_angular_cells,
                                                3 * number_of_blades,
                                                3 * number_of_baffles});
  const unsigned int default_number =
    multiple * ((minimum_number + multiple - 1) / multiple);
  number_of_angular_cells =
    read_number("number of angular cells", default_number, 8);
  AssertThrow(
    number_of_angular_cells % multiple == 0 &&
      number_of_angular_cells >= 2 * number_of_blades &&
      number_of_angular_cells >= 2 * number_of_baffles,
    ExcMessage(
      "The number of angular cells of the Rushton mixer must be a multiple of " +
      std::to_string(multiple) +
      ", with at least two cells per blade and per baffle, but it is " +
      std::to_string(number_of_angular_cells) + " for " +
      std::to_string(number_of_blades) + " blades and " +
      std::to_string(number_of_baffles) + " baffles."));

  AssertThrow(arguments.empty(),
              ExcMessage(
                "The grid argument '" + arguments.begin()->first +
                "' of the Rushton mixer is unknown. The choices are: " +
                known_names + "."));

  check();
}



void
RushtonGeometry::check() const
{
  const double tolerance = relative_tolerance * tank_diameter;

  // Throw if a value is not smaller than another one
  const auto check_order = [](const std::string &smaller_name,
                              const double       smaller_value,
                              const std::string &larger_name,
                              const double       larger_value) {
    AssertThrow(smaller_value < larger_value,
                ExcMessage("In the Rushton mixer, the " + smaller_name + " (" +
                           Utilities::to_string(smaller_value) +
                           ") must be smaller than the " + larger_name + " (" +
                           Utilities::to_string(larger_value) + ")."));
  };

  // The blades may start at the shaft, and the disc may reach the blade tips
  check_order("shaft radius",
              shaft_radius(),
              "radius at which the blades start",
              blade_root_radius() + tolerance);
  check_order("shaft diameter", shaft_diameter, "disc diameter", disc_diameter);
  check_order("disc diameter",
              disc_diameter,
              "impeller diameter",
              impeller_diameter + tolerance);
  check_order("impeller diameter",
              impeller_diameter,
              "interface diameter",
              interface_diameter);
  check_order("interface diameter",
              interface_diameter,
              "tank diameter",
              tank_diameter);
  check_order("disc thickness", disc_thickness, "blade height", blade_height);
  check_order("height of the floor",
              0.,
              "height of the blade bottom",
              blade_bottom());
  check_order("height of the blade top",
              blade_top(),
              "liquid height",
              liquid_height);

  // Two consecutive plates must not touch each other where they are closest
  const auto check_plates = [&check_order](const std::string &name,
                                           const unsigned int n_plates,
                                           const double       thickness,
                                           const double       inner_radius) {
    check_order(name + " thickness",
                thickness,
                "space available for each " + name + " at its root",
                2. * inner_radius *
                  std::sin(std::numbers::pi / std::max(2u, n_plates)));
  };
  check_plates("blade", number_of_blades, blade_thickness, blade_root_radius());
  if (number_of_baffles > 0)
    {
      check_order("interface radius",
                  interface_radius(),
                  "radius at which the baffles start",
                  baffle_root_radius());
      check_plates("baffle",
                   number_of_baffles,
                   baffle_thickness,
                   baffle_root_radius());
    }
}



template <int dim, int spacedim>
GridRushtonMixer<dim, spacedim>::GridRushtonMixer(
  const std::string &grid_type,
  const std::string &grid_arguments)
  : generate_rotor(grid_type == "rushton_rotor")
  , geometry(grid_arguments)
{
  AssertThrow(dim == 3 && spacedim == 3,
              ExcMessage("The Rushton mixer mesh is only available in 3D."));
  AssertThrow(generate_rotor || grid_type == "rushton_stator",
              ExcMessage("The grid type '" + grid_type +
                         "' is not a part of the Rushton mixer. Use "
                         "'rushton_rotor' or 'rushton_stator'."));
}



template <int dim, int spacedim>
void
GridRushtonMixer<dim, spacedim>::make_grid(
  [[maybe_unused]] Triangulation<dim, spacedim> &triangulation)
{
  // The constructor throws for the other dimensions
  if constexpr (dim == 3 && spacedim == 3)
    {
      std::vector<Point<3>>    vertices;
      std::vector<CellData<3>> cells;
      if (generate_rotor)
        build_rotor(geometry, vertices, cells);
      else
        build_stator(geometry, vertices, cells);

      // When it merges the rotor and the stator, deal.II reorders the vertices
      // of the cells that are not consistently ordered, but it copies the
      // boundary ids by local face number. The cells are ordered here, so that
      // the merge leaves them unchanged.
      GridTools::consistently_order_cells(cells);

      triangulation.create_triangulation(vertices, cells, SubCellData());
      set_boundary_and_manifold_ids(geometry, generate_rotor, triangulation);
      triangulation.set_manifold(axis_manifold_id,
                                 CylindricalManifold<3, 3>(2));
    }
}

// Explicit template instantiations
template class GridRushtonMixer<2, 2>;
template class GridRushtonMixer<2, 3>;
template class GridRushtonMixer<3, 3>;
