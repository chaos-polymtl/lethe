// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief Test the fine search of the particle-triangle pairs of a solid
 * surface.
 *
 * Particles are placed in the background cells around a triangle. The test
 * checks that particle_solid_surface_fine_search() makes a pair for every
 * particle of the candidate background cells, and none for the particles of
 * the other cells. It then stores a contact history in a pair and removes the
 * background cell of another particle from the candidates, as a new broad
 * search would. It checks that the pair found again keeps its contact history,
 * and that the particle whose cell is no longer a candidate loses its pair.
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

// Print the ids of the particles that have a pair with a triangle, sorted
void
print_pairs(const typename DEM::dem_data_structures<3>::
              particle_triangle_cell_from_mesh_potentially_in_contact &pairs,
            const std::vector<std::pair<Point<3>, std::string>> &locations)
{
  std::vector<types::particle_index> paired_particles;
  for (const auto &[triangle, triangle_pairs] : pairs)
    for (const auto &[particle_id, contact_info] : triangle_pairs)
      paired_particles.push_back(particle_id);
  std::ranges::sort(paired_particles);
  for (const auto particle_id : paired_particles)
    deallog << "Particle " << particle_id << " ("
            << locations[particle_id].second << ") has a pair" << std::endl;
}

template <typename PropertiesIndex>
void
test_pairs_and_contact_history()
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

  // Every background cell is a candidate of the triangle, except the cell of
  // particle 2
  std::vector<typename Triangulation<3>::active_cell_iterator>
    candidate_background_cells;
  for (const auto &background_cell :
       background_triangulation.active_cell_iterators())
    if (background_cell != particle_cells[2])
      candidate_background_cells.push_back(background_cell);

  typename DEM::dem_data_structures<3>::triangle_background_cell_candidates
    candidates = {{triangle_cell, candidate_background_cells}};

  typename DEM::dem_data_structures<
    3>::particle_triangle_cell_from_mesh_potentially_in_contact pairs;
  particle_solid_surface_fine_search<3>(candidates, particle_handler, pairs);

  deallog << "Fine search" << std::endl;
  print_pairs(pairs, particle_locations);

  // Store a contact history in the pair of particle 0, then remove the cell of
  // particle 1 from the candidates, as a new broad search would if the cell
  // were no longer near the triangle
  Tensor<1, 3> tangential_displacement;
  tangential_displacement[0]                          = 1.;
  tangential_displacement[1]                          = 2.;
  tangential_displacement[2]                          = 3.;
  pairs.begin()->second.at(0).tangential_displacement = tangential_displacement;

  auto &background_cells_of_triangle = candidates.front().second;
  background_cells_of_triangle.erase(
    std::remove_if(background_cells_of_triangle.begin(),
                   background_cells_of_triangle.end(),
                   [&](const auto &background_cell) {
                     return background_cell == particle_cells[1];
                   }),
    background_cells_of_triangle.end());

  particle_solid_surface_fine_search<3>(candidates, particle_handler, pairs);

  deallog << "Fine search after the cell of particle 1 is removed from the "
             "candidates"
          << std::endl;
  print_pairs(pairs, particle_locations);
  deallog << "Tangential displacement kept by the pair of particle 0: "
          << pairs.begin()->second.at(0).tangential_displacement << std::endl;
  deallog << "Tangential displacement of the pair of particle 3: "
          << pairs.begin()->second.at(3).tangential_displacement << std::endl;
}

int
main(int argc, char **argv)
{
  try
    {
      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);

      initlog();
      test_pairs_and_contact_history<DEM::DEMProperties::PropertiesIndex>();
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
