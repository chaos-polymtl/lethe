// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief Test the particle-solid surface fine search.
 *
 * The background mesh is the cube [-1, 1]^3, made of 4 x 4 x 4 cells. The
 * solid surface used here is a single horizontal triangle, in the
 * plane z = 0, with vertices:
 * (-0.5, -0.5, 0),
 *  (0.5, -0.5, 0) and
 * (-0.5, 0.5, 0).
 * Its long side lies on the line x + y = 0. The initial candidate
 * background cells of the triangle are set by hand: the cells of particles 0,
 * 1 and 3. Four particles of diameter 0.1 are placed, each in a different
 * background cell:
 * - particle 0 at (-0.2, -0.2, 0.04), 0.04 above the triangle;
 * - particle 1 at (0.2, -0.2, 0.3), 0.3 above the long side of the triangle;
 * - particle 2 at (-0.7, -0.7, -0.7), in the corner cell [-1, -0.5]^3, which
 *   is not a candidate of the triangle;
 * - particle 3 at (0.7, 0.7, 0.7), in the opposite corner cell [0.5, 1]^3,
 *   far from the triangle.
 *
 * First fine search: particles 0, 1 and 3 must be contact candidates of the
 * triangle, and particle 2 must not. Particle 3 is a contact candidate
 * although it is far from the triangle, because the fine search keeps every
 * particle stored in the candidate background cells, whatever its distance to
 * the triangle.
 *
 * A tangential displacement of (1, 2, 3) is then stored in the contact history
 * of particle 0, and the cell of particle 1 is removed from the candidates, as
 * a new broad search would if the cell were no longer near the triangle.
 *
 * Second fine search:
 * - particle 0 must stay a contact candidate, since it is in a candidate
 *   background cell, and must keep its old contact history (a tangential
 *   displacement of (1, 2, 3));
 * - particle 1 must no longer be a contact candidate;
 * - particle 2 must still not be a contact candidate;
 * - particle 3 must stay a contact candidate, without contact history (a zero
 *   tangential displacement).
 */

// Deal.II
#include <deal.II/base/point.h>
#include <deal.II/base/tensor.h>

#include <deal.II/distributed/tria.h>

#include <deal.II/fe/mapping_q.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/tria.h>
#include <deal.II/grid/tria_description.h>

#include <deal.II/particles/particle.h>
#include <deal.II/particles/particle_handler.h>

// Lethe
#include <core/dem_properties.h>

#include <dem/data_containers.h>
#include <dem/particle_wall_fine_search.h>

// Tests (with common definitions)
#include <../tests/tests.h>

#include <algorithm>
#include <string>
#include <vector>

using namespace dealii;

// Create a solid surface made of a single triangle
void
create_triangle(Triangulation<2, 3>         &solid_triangulation,
                const std::vector<Point<3>> &vertices)
{
  std::vector<CellData<2>> cells(1, CellData<2>(3));
  cells[0].vertices = {0, 1, 2};
  solid_triangulation.create_triangulation(vertices, cells, SubCellData());
}

// Insert particles of diameter particle_diameter at the given locations, with
// the index of the location as id
template <typename PropertiesIndex>
void
insert_particles(const parallel::distributed::Triangulation<3> &background_tria,
                 const std::vector<std::pair<Point<3>, std::string>> &locations,
                 const double                   particle_diameter,
                 Particles::ParticleHandler<3> &particle_handler)
{
  for (unsigned int id = 0; id < locations.size(); ++id)
    {
      const Point<3>        &location = locations[id].first;
      Particles::Particle<3> particle(location, location, id);
      const auto             cell =
        GridTools::find_active_cell_around_point(background_tria, location);
      // The properties of the particle are written through this iterator, so
      // it is not const
      Particles::ParticleIterator<3> particle_iterator =
        particle_handler.insert_particle(particle, cell);
      for (unsigned int property = 0; property < PropertiesIndex::n_properties;
           ++property)
        particle_iterator->get_properties()[property] = 0.;
      particle_iterator->get_properties()[PropertiesIndex::dp] =
        particle_diameter;
    }
}

// Print the ids of the contact candidates of the triangles, sorted
void
print_contact_candidates(
  const typename DEM::dem_data_structures<3>::
    triangle_from_mesh_to_particles_potentially_in_contact &contact_candidates,
  const std::vector<std::pair<Point<3>, std::string>>      &locations)
{
  std::vector<types::particle_index> candidate_particles;
  for (const auto &[triangle, triangle_contact_candidates] : contact_candidates)
    for (const auto &[particle_id, contact_info] : triangle_contact_candidates)
      candidate_particles.push_back(particle_id);
  std::ranges::sort(candidate_particles);
  for (const auto particle_id : candidate_particles)
    deallog << "Particle " << particle_id << " ("
            << locations[particle_id].second << ") is a contact candidate"
            << std::endl;
}

template <typename PropertiesIndex>
void
test_contact_candidates_and_history()
{
  // Background mesh of 4 x 4 x 4 cells
  parallel::distributed::Triangulation<3> background_triangulation(
    MPI_COMM_WORLD);
  GridGenerator::hyper_cube(background_triangulation, -1., 1.);
  background_triangulation.refine_global(2);
  MappingQ<3> mapping(1);

  // Solid surface made of a single horizontal triangle
  Triangulation<2, 3> solid_triangulation;
  create_triangle(solid_triangulation,
                  {Point<3>(-0.5, -0.5, 0.),
                   Point<3>(0.5, -0.5, 0.),
                   Point<3>(-0.5, 0.5, 0.)});
  const auto triangle_cell = solid_triangulation.begin_active();

  // One particle in each of four different background cells
  const std::vector<std::pair<Point<3>, std::string>> particle_locations = {
    {Point<3>(-0.2, -0.2, 0.04), "near the triangle"},
    {Point<3>(0.2, -0.2, 0.3), "above the triangle"},
    {Point<3>(-0.7, -0.7, -0.7), "in a cell that is not a candidate"},
    {Point<3>(0.7, 0.7, 0.7), "far from the triangle"}};

  Particles::ParticleHandler<3> particle_handler(background_triangulation,
                                                 mapping,
                                                 PropertiesIndex::n_properties);
  insert_particles<PropertiesIndex>(background_triangulation,
                                    particle_locations,
                                    0.1,
                                    particle_handler);

  // Background cell of each particle
  std::vector<typename Triangulation<3>::active_cell_iterator> particle_cells;
  particle_cells.reserve(particle_locations.size());
  for (const auto &[location, description] : particle_locations)
    particle_cells.push_back(
      GridTools::find_active_cell_around_point(background_triangulation,
                                               location));

  // The candidate background cells of the triangle are the cells of particles
  // 0, 1 and 3
  typename DEM::dem_data_structures<3>::triangle_background_cell_candidates
    background_cell_candidates = {
      {triangle_cell,
       {particle_cells[0], particle_cells[1], particle_cells[3]}}};

  typename DEM::dem_data_structures<3>::
    triangle_from_mesh_to_particles_potentially_in_contact contact_candidates;
  particle_solid_surface_fine_search<3>(background_cell_candidates,
                                        particle_handler,
                                        contact_candidates);

  deallog << "Fine search" << std::endl;
  print_contact_candidates(contact_candidates, particle_locations);

  // Store a contact history in the contact candidate particle 0, then remove
  // the cell of particle 1 from the candidates, as a new broad search would if
  // the cell were no longer near the triangle
  Tensor<1, 3> tangential_displacement;
  tangential_displacement[0] = 1.;
  tangential_displacement[1] = 2.;
  tangential_displacement[2] = 3.;
  contact_candidates.begin()->second.at(0).tangential_displacement =
    tangential_displacement;

  auto &background_cells_of_triangle =
    background_cell_candidates.front().second;
  background_cells_of_triangle.erase(
    std::remove_if(background_cells_of_triangle.begin(),
                   background_cells_of_triangle.end(),
                   [&](const auto &background_cell) {
                     return background_cell == particle_cells[1];
                   }),
    background_cells_of_triangle.end());

  particle_solid_surface_fine_search<3>(background_cell_candidates,
                                        particle_handler,
                                        contact_candidates);

  deallog << "Fine search after the cell of particle 1 is removed from the "
             "candidates"
          << std::endl;
  print_contact_candidates(contact_candidates, particle_locations);
  deallog << "Tangential displacement kept by particle 0: "
          << contact_candidates.begin()->second.at(0).tangential_displacement
          << std::endl;
  deallog << "Tangential displacement of particle 3: "
          << contact_candidates.begin()->second.at(3).tangential_displacement
          << std::endl;
}

int
main(int argc, char **argv)
{
  try
    {
      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);

      initlog();
      test_contact_candidates_and_history<
        DEM::DEMProperties::PropertiesIndex>();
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
