// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief Test the particle-solid surface fine search.
 *
 * The background mesh is the cube [-1, 1]^3, made of 4 x 4 x 4 cells of side
 * 0.5. The solid surface is a single triangle in the plane z = -0.5, with
 * vertices (-0.75, -0.75, -0.5), (0.25, -0.75, -0.5) and (-0.75, 0.25, -0.5).
 *
 * A background cell is mapped to the triangle if the distance between its
 * center and the triangle is smaller than its diameter. The candidate
 * background cells of the triangle are the mapped cells and the cells that
 * share a vertex with them. With this triangle, every background cell is a
 * candidate except the corner cell [0.5, 1]^3.
 *
 * Four particles of diameter 0.1 are placed, each in a different background
 * cell. The gap between a particle and the triangle is the distance between
 * the center of the particle and the triangle minus the radius of the
 * particle. The gap threshold is 0.1.
 * - Particle 0, at (-0.6, -0.6, -0.46), is in contact with the triangle: it
 *   overlaps it by 0.01.
 * - Particle 1, at (-0.2, -0.6, -0.4), is above the triangle with a gap of
 *   0.05, inside the gap threshold.
 * - Particle 2, at (-0.91, 0.1, -0.38), is beside the edge x = -0.75 of the
 *   triangle with a gap of 0.15, outside the gap threshold. It is closer than
 *   the gap threshold to the plane of the triangle, so the fine search
 *   discards it with its distance to the triangle itself.
 * - Particle 3, at (0.7, 0.7, 0.7), is in the corner cell [0.5, 1]^3, which is
 *   not a candidate background cell of the triangle.
 *
 * The broad search keeps the candidate background cells that hold a particle,
 * so the candidate background cells given to the fine search are the cells of
 * particles 0, 1 and 2.
 *
 * First fine search: particles 0 and 1 must be contact candidates of the
 * triangle. Particle 2 must not, since its gap is larger than the gap
 * threshold, and particle 3 must not either, since its background cell is not
 * a candidate of the triangle.
 *
 * A tangential displacement of (1, 2, 3) is then stored in the contact history
 * of particle 0, and particle 1 is moved to (-0.2, -0.6, -0.2), with a gap
 * of 0.25. The particles are not sorted into the background cells again, as
 * between two broad searches.
 *
 * Second fine search: particle 0 must stay a contact candidate and keep its
 * contact history, and particle 1 must no longer be a contact candidate.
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

#include <string>
#include <utility>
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
                 const std::vector<std::pair<Point<3>, std::string>> &particles,
                 const double                   particle_diameter,
                 Particles::ParticleHandler<3> &particle_handler)
{
  for (unsigned int id = 0; id < particles.size(); ++id)
    {
      const Point<3>        &location = particles[id].first;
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

// Print, for each particle, whether it is a contact candidate of a triangle
void
print_contact_candidates(
  const typename DEM::dem_data_structures<
    3>::triangle_to_particles_potentially_in_contact  &contact_candidates,
  const std::vector<std::pair<Point<3>, std::string>> &particles)
{
  for (types::particle_index particle_id = 0; particle_id < particles.size();
       ++particle_id)
    {
      bool is_contact_candidate = false;
      for (const auto &[triangle, triangle_contact_candidates] :
           contact_candidates)
        if (triangle_contact_candidates.find(particle_id) !=
            triangle_contact_candidates.end())
          is_contact_candidate = true;

      deallog << "Particle " << particle_id << " ("
              << particles[particle_id].second << ") is "
              << (is_contact_candidate ? "" : "not ") << "a contact candidate"
              << std::endl;
    }
}

template <typename PropertiesIndex>
void
test_particle_solid_surface_fine_search()
{
  // Background mesh of 4 x 4 x 4 cells
  parallel::distributed::Triangulation<3> background_triangulation(
    MPI_COMM_WORLD);
  GridGenerator::hyper_cube(background_triangulation, -1., 1.);
  background_triangulation.refine_global(2);
  MappingQ<3> mapping(1);

  // Solid surface made of a single triangle in the plane z = -0.5
  Triangulation<2, 3> solid_triangulation;
  create_triangle(solid_triangulation,
                  {Point<3>(-0.75, -0.75, -0.5),
                   Point<3>(0.25, -0.75, -0.5),
                   Point<3>(-0.75, 0.25, -0.5)});
  const auto triangle_cell = solid_triangulation.begin_active();

  // One particle in each of four different background cells, with a
  // description of its position
  std::vector<std::pair<Point<3>, std::string>> particles = {
    {Point<3>(-0.6, -0.6, -0.46), "in contact"},
    {Point<3>(-0.2, -0.6, -0.4), "inside the gap threshold"},
    {Point<3>(-0.91, 0.1, -0.38), "outside the gap threshold"},
    {Point<3>(0.7, 0.7, 0.7), "not in a candidate background cell"}};

  Particles::ParticleHandler<3> particle_handler(background_triangulation,
                                                 mapping,
                                                 PropertiesIndex::n_properties);
  insert_particles<PropertiesIndex>(background_triangulation,
                                    particles,
                                    0.1,
                                    particle_handler);

  // Candidate background cells of the triangle that hold a particle, as the
  // broad search gives them: the cells of particles 0, 1 and 2. The cell of
  // particle 3 is not a candidate.
  const typename DEM::dem_data_structures<
    3>::triangles_to_their_background_cells background_cell_candidates = {
    {triangle_cell,
     {GridTools::find_active_cell_around_point(background_triangulation,
                                               particles[0].first),
      GridTools::find_active_cell_around_point(background_triangulation,
                                               particles[1].first),
      GridTools::find_active_cell_around_point(background_triangulation,
                                               particles[2].first)}}};

  const double gap_threshold = 0.1;

  typename DEM::dem_data_structures<
    3>::triangle_to_particles_potentially_in_contact contact_candidates;
  particle_solid_surface_fine_search<3, PropertiesIndex>(
    background_cell_candidates,
    particle_handler,
    gap_threshold,
    contact_candidates);

  deallog << "First fine search" << std::endl;
  print_contact_candidates(contact_candidates, particles);

  // Store a contact history in particle 0, then move particle 1 outside the
  // gap threshold. The particles are not sorted into the background cells
  // again, as between two broad searches.
  Tensor<1, 3> tangential_displacement;
  tangential_displacement[0] = 1.;
  tangential_displacement[1] = 2.;
  tangential_displacement[2] = 3.;
  contact_candidates.at(triangle_cell).at(0).tangential_displacement =
    tangential_displacement;

  particles[1] = {Point<3>(-0.2, -0.6, -0.2),
                  "moved outside the gap threshold"};
  for (auto &particle : particle_handler)
    if (particle.get_id() == 1)
      particle.set_location(particles[1].first);

  particle_solid_surface_fine_search<3, PropertiesIndex>(
    background_cell_candidates,
    particle_handler,
    gap_threshold,
    contact_candidates);

  deallog << "Second fine search" << std::endl;
  print_contact_candidates(contact_candidates, particles);
  deallog << "Tangential displacement kept by particle 0: "
          << contact_candidates.at(triangle_cell).at(0).tangential_displacement
          << std::endl;
}

int
main(int argc, char **argv)
{
  try
    {
      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);

      initlog();
      test_particle_solid_surface_fine_search<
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
