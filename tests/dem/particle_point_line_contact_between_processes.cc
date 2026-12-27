// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief This test checks that the particle-point and particle-line contacts are
 * removed when they are no longer valid.
 *
 * A particle touches a line and a point on process 0. It then moves to process
 * 1, where it still touches them, while it is a ghost particle on process 0.
 * Finally, it moves away from both. Process 0 must not keep the contacts of the
 * ghost particle: the force of a ghost particle is never reset, so it would
 * accumulate until its storage is given to another particle.
 */

// Deal.II
#include <deal.II/distributed/tria.h>

#include <deal.II/fe/mapping_q.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_tools.h>

#include <deal.II/particles/particle.h>
#include <deal.II/particles/particle_handler.h>

// Lethe
#include <core/dem_properties.h>

#include <dem/contact_info.h>
#include <dem/data_containers.h>
#include <dem/dem_solver_parameters.h>
#include <dem/particle_point_line_broad_search.h>
#include <dem/particle_point_line_contact_force.h>
#include <dem/particle_point_line_fine_search.h>
#include <dem/update_local_particle_containers.h>

// Tests (with common definitions)
#include <../tests/dem/test_particles_functions.h>

#include <../tests/tests.h>

using namespace dealii;

template <int dim, typename PropertiesIndex>
void
test()
{
  using data_structures = typename DEM::dem_data_structures<dim>;

  const MPI_Comm     communicator = MPI_COMM_WORLD;
  const unsigned int this_mpi_process =
    Utilities::MPI::this_mpi_process(communicator);

  // Mesh of 64 cells: process 0 owns the cells with z < 0 and process 1 the
  // others
  parallel::distributed::Triangulation<dim> triangulation(communicator);
  GridGenerator::hyper_cube(triangulation, -0.05, 0.05);
  triangulation.refine_global(2);
  const MappingQ<dim> mapping(1);

  DEMSolverParameters<dim> dem_parameters;
  set_default_dem_parameters(1, dem_parameters);
  Parameters::Lagrangian::LagrangianPhysicalProperties &lpp =
    dem_parameters.lagrangian_physical_properties;
  lpp.youngs_modulus_wall          = 1e6;
  lpp.poisson_ratio_wall           = 0.3;
  lpp.restitution_coefficient_wall = 0.9;

  const double particle_diameter      = 0.01;
  const double neighborhood_threshold = std::pow(1.3 * particle_diameter, 2);

  // Boundary line parallel to the z axis, and boundary point on this line. They
  // are in the column of cells with 0 < x < 0.025 and 0 < y < 0.025.
  const Point<3> line_begin(0.02, 0.02, -0.05);
  const Point<3> line_end(0.02, 0.02, 0.05);
  const Point<3> boundary_point(0.02, 0.02, 0.);
  std::unordered_map<std::string, cell_line_info<dim>>  cells_with_lines;
  std::unordered_map<std::string, cell_point_info<dim>> cells_with_points;
  for (const auto &cell : triangulation.active_cell_iterators())
    if (cell->is_locally_owned() &&
        cell->center().distance(Point<dim>(0.0125, 0.0125, cell->center()[2])) <
          1e-6)
      {
        cells_with_lines.emplace(cell->id().to_string(),
                                 cell_line_info<dim>{cell,
                                                     line_begin,
                                                     line_end});
        cells_with_points.emplace(cell->id().to_string(),
                                  cell_point_info<dim>{cell, boundary_point});
      }

  // The particle overlaps the line and the point at its first two locations
  const std::vector<std::pair<std::string, Point<dim>>> locations = {
    {"In contact on process 0", Point<dim>(0.024, 0.02, -0.001)},
    {"In contact on process 1", Point<dim>(0.024, 0.02, 0.001)},
    {"Without contact on process 1", Point<dim>(-0.03, 0.02, 0.001)}};

  Particles::ParticleHandler<dim> particle_handler(
    triangulation, mapping, PropertiesIndex::n_properties);
  if (this_mpi_process == 0)
    {
      const Point<dim> &location = locations[0].second;
      auto              particle = particle_handler.insert_particle(
        Particles::Particle<dim>(location, location, 0),
        GridTools::find_active_cell_around_point(triangulation, location));
      for (double &property : particle->get_properties())
        property = 0.;
      particle->get_properties()[PropertiesIndex::dp]   = particle_diameter;
      particle->get_properties()[PropertiesIndex::mass] = 1.;
    }

  typename data_structures::particle_index_iterator_map particle_container;
  typename data_structures::particle_line_candidates    line_candidates;
  typename data_structures::particle_line_in_contact    lines_in_contact;
  typename data_structures::particle_point_candidates   point_candidates;
  typename data_structures::particle_point_in_contact   points_in_contact;
  ParticlePointLineForce<dim, PropertiesIndex>          force_object;

  for (const auto &[description, location] : locations)
    {
      // Move the particle, then search the contacts as the DEM solver does
      for (auto &particle : particle_handler)
        particle.set_location(location);
      particle_handler.sort_particles_into_subdomains_and_cells();
      particle_handler.exchange_ghost_particles();

      find_particle_point_contact_pairs<dim>(particle_handler,
                                             cells_with_points,
                                             point_candidates);
      find_particle_line_contact_pairs<dim>(particle_handler,
                                            cells_with_lines,
                                            line_candidates);

      update_particle_container<dim>(particle_container, &particle_handler);
      update_contact_container_iterators<
        dim,
        typename data_structures::particle_line_in_contact,
        ContactType::particle_line>(lines_in_contact, particle_container);
      update_contact_container_iterators<
        dim,
        typename data_structures::particle_point_in_contact,
        ContactType::particle_point>(points_in_contact, particle_container);

      particle_point_fine_search<dim, PropertiesIndex>(point_candidates,
                                                       neighborhood_threshold,
                                                       points_in_contact);
      particle_line_fine_search<dim, PropertiesIndex>(line_candidates,
                                                      neighborhood_threshold,
                                                      lines_in_contact);

      std::vector<Tensor<1, 3>> force(
        particle_handler.get_max_local_particle_index());
      force_object.calculate_particle_point_contact_force(&points_in_contact,
                                                          lpp,
                                                          force);
      force_object.calculate_particle_line_contact_force(&lines_in_contact,
                                                         lpp,
                                                         force);

      // Number of particles, and of particles on which a force is applied
      const unsigned int n_local_particles =
        particle_handler.n_locally_owned_particles();
      const unsigned int n_ghost_particles =
        std::distance(particle_handler.begin_ghost(),
                      particle_handler.end_ghost());
      unsigned int n_local_forces = 0;
      for (const auto &particle : particle_handler)
        if (force[particle.get_local_index()].norm() > 0.)
          ++n_local_forces;
      unsigned int n_ghost_forces = 0;
      for (auto particle = particle_handler.begin_ghost();
           particle != particle_handler.end_ghost();
           ++particle)
        if (force[particle->get_local_index()].norm() > 0.)
          ++n_ghost_forces;

      // Gather the results on process 0, which writes the output
      const std::vector<std::vector<unsigned int>> results =
        Utilities::MPI::gather(
          communicator,
          std::vector<unsigned int>{
            n_local_particles,
            n_ghost_particles,
            static_cast<unsigned int>(lines_in_contact.size()),
            static_cast<unsigned int>(points_in_contact.size()),
            n_local_forces,
            n_ghost_forces});
      if (this_mpi_process == 0)
        {
          deallog << description << std::endl;
          for (unsigned int process = 0; process < results.size(); ++process)
            deallog << "  Process " << process
                    << ": local particles = " << results[process][0]
                    << ", ghost particles = " << results[process][1]
                    << ", line contacts = " << results[process][2]
                    << ", point contacts = " << results[process][3]
                    << ", forces on local particles = " << results[process][4]
                    << ", forces on ghost particles = " << results[process][5]
                    << std::endl;
        }
    }
}

int
main(int argc, char **argv)
{
  try
    {
      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);

      mpi_initlog();
      test<3, DEM::DEMProperties::PropertiesIndex>();
    }
  catch (const std::exception &exc)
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
