// SPDX-FileCopyrightText: Copyright (c) 2026-2027 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief Check the list of the particle-particle contacts.
 *
 * Particles are inserted at random locations and moved several times. After
 * each contact search:
 * - the pairs of the list are compared with those found by checking all the
 *   pairs of particles;
 * - the history of the contacts is checked. A pair already in the previous list
 *   must keep its history, with the opposite sign if its particles are swapped,
 *   and a new pair must have none.
 */

// Deal.II
#include <deal.II/fe/mapping_q.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_tools.h>

// Lethe
#include <dem/dem_contact_manager.h>

// Tests (with common definitions)
#include <../tests/tests.h>

#include <random>
#include <set>

using namespace dealii;

// History given to the contact between two particles. It has to change sign if
// the particles are swapped.
Tensor<1, 3>
contact_history(const double id_i, const double id_j)
{
  return Tensor<1, 3>(
    {id_i - id_j, id_i * id_i - id_j * id_j, std::sin(id_i) - std::sin(id_j)});
}

template <int dim, typename PropertiesIndex>
void
test()
{
  parallel::distributed::Triangulation<dim> triangulation(MPI_COMM_WORLD);
  GridGenerator::hyper_cube(triangulation, -1., 1.);
  triangulation.refine_global(3);
  const MappingQ<dim> mapping(1);

  Particles::ParticleHandler<dim> particle_handler(
    triangulation, mapping, PropertiesIndex::n_properties);

  DEMContactManager<dim, PropertiesIndex> contact_manager;
  contact_manager.execute_cell_neighbors_search(triangulation,
                                                std::array<double, dim>{});
  AdaptiveSparseContacts<dim, PropertiesIndex> dummy_adaptive_sparse_contacts;

  const unsigned int n_particles                    = 1000;
  const double       neighborhood_threshold         = 0.24;
  const double       neighborhood_threshold_squared = 0.24 * 0.24;
  const double       largest_displacement           = 0.05;

  // The sequence of std::mt19937 is the same on all platforms
  std::mt19937 generator(1234);
  auto         random_number = [&](const double lower, const double upper) {
    return lower + (upper - lower) * generator() / std::mt19937::max();
  };

  for (unsigned int id = 0; id < n_particles; ++id)
    {
      Point<dim> location;
      for (int d = 0; d < dim; ++d)
        location[d] = random_number(-0.99, 0.99);
      const Particles::Particle<dim> particle(location, location, id);
      particle_handler.insert_particle(
        particle,
        GridTools::find_active_cell_around_point(triangulation, location));
    }

  // Pairs of the previous list, as (particle i, particle j)
  std::set<std::pair<types::particle_index, types::particle_index>>
    previous_pairs;

  for (unsigned int search = 0; search < 4; ++search)
    {
      particle_handler.sort_particles_into_subdomains_and_cells();
      contact_manager.execute_particle_particle_contact_search(
        triangulation,
        particle_handler,
        dummy_adaptive_sparse_contacts,
        neighborhood_threshold_squared);

      // Reference pairs, with the smallest id first
      std::set<std::pair<types::particle_index, types::particle_index>>
        reference_pairs;
      for (const auto &particle_i : particle_handler)
        for (const auto &particle_j : particle_handler)
          if (particle_i.get_id() < particle_j.get_id() &&
              particle_i.get_location().distance(particle_j.get_location()) <
                neighborhood_threshold)
            reference_pairs.emplace(particle_i.get_id(), particle_j.get_id());

      auto &contact_list = contact_manager.get_local_adjacent_particles();
      unsigned int n_wrong_pairs      = 0;
      unsigned int n_wrong_histories  = 0;
      unsigned int n_swapped_contacts = 0;
      unsigned int n_contacts         = 0;
      std::set<std::pair<types::particle_index, types::particle_index>> pairs;

      for (unsigned int entry = 0; entry < contact_list.particle_i.size();
           ++entry)
        for (unsigned int contact_candidate =
               contact_list.first_contact_candidate[entry];
             contact_candidate <
             contact_list.first_contact_candidate[entry + 1];
             ++contact_candidate)
          {
            const auto id_i = contact_list.particle_i_id[entry];
            const auto id_j = contact_list.particle_j_id[contact_candidate];
            ++n_contacts;

            // Each pair must be in the list once
            if (!reference_pairs.contains(std::minmax(id_i, id_j)) ||
                pairs.contains({id_j, id_i}) ||
                !pairs.insert({id_i, id_j}).second)
              ++n_wrong_pairs;

            const bool is_swapped = previous_pairs.contains({id_j, id_i});
            const bool is_persisting =
              is_swapped || previous_pairs.contains({id_i, id_j});
            n_swapped_contacts += is_swapped;

            const Tensor<1, 3> expected_history =
              is_persisting ? contact_history(id_i, id_j) : Tensor<1, 3>();
            if ((contact_list.tangential_displacement[contact_candidate] -
                 expected_history)
                  .norm() > 1e-12)
              ++n_wrong_histories;

            contact_list.contact_status[contact_candidate] =
              ContactStatus::interacting;
            contact_list.tangential_displacement[contact_candidate] =
              contact_history(id_i, id_j);
          }

      deallog << "Search " << search << std::endl
              << "  Missing pairs: "
              << reference_pairs.size() + n_wrong_pairs - n_contacts
              << std::endl
              << "  Wrong pairs: " << n_wrong_pairs << std::endl
              << "  Wrong histories: " << n_wrong_histories << std::endl;
      // Make sure that the test covers the contacts whose particles are swapped
      if (search > 0)
        deallog << "  Some persisting contacts are swapped: "
                << (n_swapped_contacts > 0 ? "yes" : "no") << std::endl;
      previous_pairs = pairs;

      for (auto &particle : particle_handler)
        {
          Point<dim> location = particle.get_location();
          for (int d = 0; d < dim; ++d)
            location[d] =
              std::clamp(location[d] + random_number(-largest_displacement,
                                                     largest_displacement),
                         -0.99,
                         0.99);
          particle.set_location(location);
        }
    }
}

int
main(int argc, char **argv)
{
  try
    {
      initlog();
      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
      test<3, DEM::DEMProperties::PropertiesIndex>();
    }
  catch (const std::exception &exc)
    {
      std::cerr << exc.what() << std::endl;
      return 1;
    }
  return 0;
}
