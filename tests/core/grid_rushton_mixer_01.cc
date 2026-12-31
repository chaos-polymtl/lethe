// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief Test the generation of the two parts of the Rushton mixer mesh.
 *
 * For mixers with different dimensions, the number of cells and vertices, the
 * number of faces with each boundary id and the largest aspect ratio of the
 * coarse mesh are reported. The mesh is then refined once to verify, with the
 * manifolds, that the volume is exact and that the blades and baffles are
 * plates of constant thickness. The two sides of the mortar interface must have
 * the same number of faces and the same heights.
 *
 * Invalid grid arguments must be rejected.
 */

// Deal.II
#include <deal.II/base/quadrature_lib.h>

#include <deal.II/fe/mapping_q.h>

#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/tria.h>

// Lethe
#include <core/grid_rushton_mixer.h>

// Tests (with common definitions)
#include <../tests/tests.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <numbers>
#include <set>
#include <string>

// Boundary ids of the two parts, before the merge
constexpr types::boundary_id rotor_blade_boundary_id      = 2;
constexpr types::boundary_id rotor_interface_boundary_id  = 5;
constexpr types::boundary_id stator_interface_boundary_id = 0;
constexpr types::boundary_id stator_baffle_boundary_id    = 2;

/**
 * @brief Return the area of a plate of constant thickness between two
 * concentric cylinders, in a plane perpendicular to their axis.
 *
 * @param[in] thickness The thickness of the plate.
 * @param[in] inner_radius The radius at which the plate starts.
 * @param[in] outer_radius The radius at which the plate ends.
 *
 * @return The area, i.e. the integral of 2 r asin(thickness / (2 r)).
 */
double
compute_plate_area(const double thickness,
                   const double inner_radius,
                   const double outer_radius)
{
  const double half_thickness = 0.5 * thickness;
  const auto   primitive      = [half_thickness](const double radius) {
    return radius * radius * std::asin(half_thickness / radius) +
           half_thickness *
             std::sqrt(radius * radius - half_thickness * half_thickness);
  };
  return primitive(outer_radius) - primitive(inner_radius);
}

/**
 * @brief Return the exact volume of the fluid in one part of a mixer.
 *
 * The blades must start inside the disc.
 *
 * @param[in] geometry The dimensions of the mixer.
 * @param[in] is_rotor Whether the part is the rotor or the stator.
 *
 * @return The volume.
 */
double
compute_exact_volume(const RushtonGeometry &geometry, const bool is_rotor)
{
  const auto disc_area = [](const double radius) {
    return std::numbers::pi * radius * radius;
  };

  if (!is_rotor)
    {
      const double baffles_area =
        geometry.number_of_baffles *
        compute_plate_area(geometry.baffle_thickness,
                           geometry.baffle_root_radius(),
                           geometry.tank_radius());
      return (disc_area(geometry.tank_radius()) -
              disc_area(geometry.interface_radius()) - baffles_area) *
             geometry.liquid_height;
    }

  const double shaft_end_height =
    geometry.shaft_end == RushtonGeometry::ShaftEnd::floor ?
      0. :
      geometry.blade_bottom();
  const double shaft_volume = disc_area(geometry.shaft_radius()) *
                              (geometry.liquid_height - shaft_end_height);
  const double disc_volume =
    (disc_area(geometry.disc_radius()) - disc_area(geometry.shaft_radius())) *
    geometry.disc_thickness;
  // The part of the blade inside the disc is already in the volume of the disc
  const double blade_volume = compute_plate_area(geometry.blade_thickness,
                                                 geometry.blade_root_radius(),
                                                 geometry.blade_tip_radius()) *
                                geometry.blade_height -
                              compute_plate_area(geometry.blade_thickness,
                                                 geometry.blade_root_radius(),
                                                 geometry.disc_radius()) *
                                geometry.disc_thickness;
  return disc_area(geometry.interface_radius()) * geometry.liquid_height -
         shaft_volume - disc_volume - geometry.number_of_blades * blade_volume;
}

/**
 * @brief Return the largest distance from the vertices of the blades, or of the
 * baffles, to the middle plane of the closest one.
 *
 * It is half of the thickness if the sides of the plates are parallel planes.
 *
 * @param[in] triangulation The mesh of one part of the mixer.
 * @param[in] boundary_id The boundary id of the blades or baffles.
 * @param[in] n_plates The number of blades or baffles.
 * @param[in] n_angular_cells The number of angular cells of the coarse mesh.
 *
 * @return The distance.
 */
double
compute_largest_plate_offset(const Triangulation<3>  &triangulation,
                             const types::boundary_id boundary_id,
                             const unsigned int       n_plates,
                             const unsigned int       n_angular_cells)
{
  const double sector_angle      = 2. * std::numbers::pi / n_plates;
  const double first_plate_angle = std::numbers::pi / n_angular_cells;

  double largest_offset = 0.;
  for (const auto &face : triangulation.active_face_iterators())
    if (face->at_boundary() && face->boundary_id() == boundary_id)
      for (const unsigned int v : face->vertex_indices())
        {
          const Point<3> &vertex = face->vertex(v);
          const double    angle_to_plate =
            std::remainder(std::atan2(vertex[1], vertex[0]) - first_plate_angle,
                           sector_angle);
          largest_offset = std::max(largest_offset,
                                    std::hypot(vertex[0], vertex[1]) *
                                      std::abs(std::sin(angle_to_plate)));
        }
  return largest_offset;
}

/**
 * @brief Generate one part of the mixer and report its characteristics.
 *
 * @param[in] grid_type Either rushton_rotor or rushton_stator.
 * @param[in] grid_arguments The grid arguments passed to the generator.
 * @param[out] n_interface_faces The number of faces at the mortar interface.
 *
 * @return The heights of the vertices at the mortar interface, divided by the
 * tank diameter and rounded so that both parts can be compared.
 */
std::set<long long int>
test_part(const std::string &grid_type,
          const std::string &grid_arguments,
          unsigned int      &n_interface_faces)
{
  const RushtonGeometry geometry(grid_arguments);
  const bool            is_rotor = grid_type == "rushton_rotor";

  Triangulation<3>       triangulation;
  GridRushtonMixer<3, 3> grid(grid_type, grid_arguments);
  grid.make_grid(triangulation);

  deallog << "  " << grid_type << std::endl;
  deallog << "    Number of cells : " << triangulation.n_active_cells()
          << std::endl;
  deallog << "    Number of vertices : " << triangulation.n_used_vertices()
          << std::endl;

  const types::boundary_id interface_boundary_id =
    is_rotor ? rotor_interface_boundary_id : stator_interface_boundary_id;
  std::map<types::boundary_id, unsigned int> n_boundary_faces;
  std::set<long long int>                    interface_heights;
  for (const auto &face : triangulation.active_face_iterators())
    if (face->at_boundary())
      {
        n_boundary_faces[face->boundary_id()]++;
        if (face->boundary_id() == interface_boundary_id)
          for (const unsigned int v : face->vertex_indices())
            interface_heights.insert(
              std::llround(face->vertex(v)[2] / geometry.tank_diameter * 1e9));
      }
  n_interface_faces = n_boundary_faces[interface_boundary_id];
  for (const auto &[id, n_faces] : n_boundary_faces)
    deallog << "    Number of faces with boundary id " << id << " : " << n_faces
            << std::endl;

  deallog << "    Largest aspect ratio : "
          << GridTools::compute_maximum_aspect_ratio(MappingQ<3>(1),
                                                     triangulation,
                                                     QGauss<3>(2))
          << std::endl;

  // The mapping is of high order to integrate the curved faces accurately
  triangulation.refine_global(1);
  const double volume       = GridTools::volume(triangulation, MappingQ<3>(4));
  const double exact_volume = compute_exact_volume(geometry, is_rotor);
  deallog << "    Exact volume : " << exact_volume << std::endl;
  deallog << "    The volume of the refined mesh is exact : "
          << (std::abs(volume / exact_volume - 1.) < 1e-6 ? "true" : "false")
          << std::endl;

  const unsigned int n_plates =
    is_rotor ? geometry.number_of_blades : geometry.number_of_baffles;
  if (n_plates > 0)
    {
      const double largest_offset =
        compute_largest_plate_offset(triangulation,
                                     is_rotor ? rotor_blade_boundary_id :
                                                stator_baffle_boundary_id,
                                     n_plates,
                                     geometry.number_of_angular_cells);
      const double thickness =
        is_rotor ? geometry.blade_thickness : geometry.baffle_thickness;
      deallog << "    The plates have a constant thickness : "
              << (std::abs(2. * largest_offset / thickness - 1.) < 1e-8 ?
                    "true" :
                    "false")
              << std::endl;
    }

  return interface_heights;
}

/**
 * @brief Generate the two parts of a mixer and compare their interfaces.
 *
 * @param[in] grid_arguments The grid arguments passed to the generator.
 */
void
test_mixer(const std::string &grid_arguments)
{
  deallog << "Grid arguments: \"" << grid_arguments << "\"" << std::endl;

  unsigned int                  n_rotor_faces  = 0;
  unsigned int                  n_stator_faces = 0;
  const std::set<long long int> rotor_heights =
    test_part("rushton_rotor", grid_arguments, n_rotor_faces);
  const std::set<long long int> stator_heights =
    test_part("rushton_stator", grid_arguments, n_stator_faces);

  deallog << "  The interfaces match : "
          << (n_rotor_faces == n_stator_faces &&
                  rotor_heights == stator_heights ?
                "true" :
                "false")
          << std::endl;
}

/**
 * @brief Verify that invalid grid arguments are rejected.
 *
 * @param[in] grid_arguments The grid arguments passed to the generator.
 */
void
test_invalid_arguments(const std::string &grid_arguments)
{
  bool is_rejected = false;
  try
    {
      const RushtonGeometry geometry(grid_arguments);
    }
  catch (const ExceptionBase &)
    {
      is_rejected = true;
    }
  deallog << "Rejected \"" << grid_arguments
          << "\" : " << (is_rejected ? "true" : "false") << std::endl;
}

int
main()
{
  try
    {
      initlog();

      // Standard Rushton configuration
      test_mixer("");

      // Large impeller, close to the floor, on a shaft that goes to the floor
      test_mixer("impeller diameter = 0.5 : impeller clearance = 0.25 : "
                 "number of blades = 4 : number of baffles = 3 : "
                 "shaft end = floor");

      // Small unbaffled tank
      test_mixer("tank diameter = 0.3 : liquid height = 0.36 : "
                 "impeller diameter = 0.12 : shaft diameter = 0.02 : "
                 "number of blades = 5 : number of baffles = 0");

      // Unknown name, name given twice, value without a name, name without a
      // value
      test_invalid_arguments("impeller width = 0.5");
      test_invalid_arguments("tank diameter = 1 : tank diameter = 2");
      test_invalid_arguments("1 : 1 : 0.33");
      test_invalid_arguments("impeller diameter =");
      // Invalid values
      test_invalid_arguments("impeller diameter = -0.5");
      test_invalid_arguments("shaft end = wall");
      test_invalid_arguments("number of angular cells = 26");
      // Blades below the floor, impeller wider than the space between the
      // baffles, disc thicker than the blades
      test_invalid_arguments("impeller clearance = 0.02");
      test_invalid_arguments("impeller diameter = 0.85");
      test_invalid_arguments("disc thickness = 0.1");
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
