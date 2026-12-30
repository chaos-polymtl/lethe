// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief Check the lists of the particle-particle contacts with periodic
 * boundaries.
 *
 * Particles are inserted at random locations and moved several times, across
 * the periodic boundaries included. After each contact search:
 * - the pairs of the local-local and local-ghost lists are compared with those
 *   found by checking all the periodic images of all the particles. Each
 *   particle must be in contact exactly once with each image;
 * - the history of the contacts is checked. A pair already in the previous list
 *   must keep its history, even if one of its particles has crossed a periodic
 *   boundary. If several images of a particle are in the list, the closest one
 *   has the history.
 */

// Deal.II
#include <deal.II/fe/mapping_q.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_tools.h>

// Lethe
#include <dem/dem_contact_manager.h>

// Tests (with common definitions)
#include <../tests/tests.h>

#include <algorithm>
#include <map>
#include <random>
#include <set>

using namespace dealii;

// History given to the contact between two particles. It has to change sign if
// the particles are swapped.
Tensor<1, 3>
contact_history(const double id_one, const double id_two)
{
  return Tensor<1, 3>({id_one - id_two,
                       id_one * id_one - id_two * id_two,
                       std::sin(id_one) - std::sin(id_two)});
}

template <int dim, typename PropertiesIndex>
void
test(const std::string               &name,
     const std::vector<unsigned int> &repetitions,
     const std::array<bool, dim>     &is_periodic,
     const unsigned int               n_refinements,
     const bool                       refine_locally,
     const double                     neighborhood_threshold,
     const unsigned int               n_particles)
{
  const MPI_Comm mpi_communicator = MPI_COMM_WORLD;

  // The cells of the coarse mesh are unit squares or cubes
  Point<dim>              upper_corner;
  std::array<double, dim> period{};
  for (int d = 0; d < dim; ++d)
    {
      upper_corner[d] = repetitions[d];
      period[d]       = is_periodic[d] ? upper_corner[d] : 0.;
    }

  parallel::distributed::Triangulation<dim> triangulation(mpi_communicator);
  GridGenerator::subdivided_hyper_rectangle(
    triangulation, repetitions, Point<dim>(), upper_corner, true);
  std::vector<GridTools::PeriodicFacePair<
    typename parallel::distributed::Triangulation<dim>::cell_iterator>>
    periodic_faces;
  for (int d = 0; d < dim; ++d)
    if (is_periodic[d])
      GridTools::collect_periodic_faces(
        triangulation, 2 * d, 2 * d + 1, d, periodic_faces);
  triangulation.add_periodicity(periodic_faces);
  triangulation.refine_global(n_refinements);

  // Refine cells next to a periodic boundary only on one of its sides
  if (refine_locally)
    {
      for (const auto &cell : triangulation.active_cell_iterators())
        if (cell->is_locally_owned() && cell->center()[0] < 0.3 &&
            cell->center()[1] < 0.6)
          cell->set_refine_flag();
      triangulation.execute_coarsening_and_refinement();
    }

  const MappingQ<dim>             mapping(1);
  Particles::ParticleHandler<dim> particle_handler(
    triangulation, mapping, PropertiesIndex::n_properties);

  DEMContactManager<dim, PropertiesIndex> contact_manager;
  contact_manager.execute_cell_neighbors_search(triangulation, period);
  AdaptiveSparseContacts<dim, PropertiesIndex> dummy_adaptive_sparse_contacts;

  const double threshold_squared =
    neighborhood_threshold * neighborhood_threshold;
  const double largest_displacement = 0.2 * neighborhood_threshold;

  // The sequence of std::mt19937 is the same on all platforms, thus all the
  // processes know the location of all the particles
  std::mt19937 generator(1234);
  auto         random_number = [&](const double lower, const double upper) {
    return lower + (upper - lower) * generator() / std::mt19937::max();
  };
  std::vector<Point<dim>> locations(n_particles);
  for (auto &location : locations)
    for (int d = 0; d < dim; ++d)
      location[d] = random_number(0.001, 0.999) * upper_corner[d];

  for (const auto &cell : triangulation.active_cell_iterators())
    if (cell->is_locally_owned())
      for (unsigned int id = 0; id < n_particles; ++id)
        if (cell->bounding_box().point_inside(locations[id]))
          particle_handler.insert_particle(
            Particles::Particle<dim>(
              locations[id],
              mapping.transform_real_to_unit_cell(cell, locations[id]),
              id),
            cell);
  particle_handler.update_cached_numbers();

  // Offset of particle two, as a number of periods in each direction
  using Image = std::array<int, dim>;
  using Pair  = std::pair<types::particle_index, types::particle_index>;

  // Pairs of the previous lists (local-ghost and local-local) and the images of
  // their second particle
  std::array<std::map<Pair, std::set<Image>>, 2> previous_pairs;

  deallog << name << std::endl;
  for (unsigned int search = 0; search < 4; ++search)
    {
      particle_handler.sort_particles_into_subdomains_and_cells();
      particle_handler.exchange_ghost_particles(true);
      contact_manager.execute_particle_particle_contact_search(
        triangulation,
        particle_handler,
        dummy_adaptive_sparse_contacts,
        threshold_squared);

      // Location of an image of a particle
      auto image_location = [&](const types::particle_index id,
                                const Image                &image) {
        Point<dim> location = locations[id];
        for (int d = 0; d < dim; ++d)
          location[d] += image[d] * upper_corner[d];
        return location;
      };

      // Reference pairs of the particles owned by this process
      std::set<std::tuple<types::particle_index, types::particle_index, Image>>
        reference_pairs;
      for (const auto &one : particle_handler)
        for (unsigned int two = 0; two < n_particles; ++two)
          for (unsigned int i = 0; i < Utilities::pow(3U, dim); ++i)
            {
              Image image;
              bool  exists = (two != one.get_id());
              for (int d = 0; d < dim; ++d)
                {
                  image[d] =
                    static_cast<int>(i / Utilities::pow(3U, d) % 3) - 1;
                  exists = exists && (is_periodic[d] || image[d] == 0);
                }
              if (exists && one.get_location().distance_square(
                              image_location(two, image)) < threshold_squared)
                reference_pairs.emplace(one.get_id(), two, image);
            }

      unsigned int n_wrong_pairs       = 0;
      unsigned int n_wrong_histories   = 0;
      unsigned int n_periodic_contacts = 0;
      unsigned int n_crossings         = 0;
      unsigned int n_multiple_images   = 0;
      std::set<std::tuple<types::particle_index, types::particle_index, Image>>
        pairs;

      for (const bool is_local : {true, false})
        {
          auto &contact_list =
            is_local ? contact_manager.get_local_adjacent_particles() :
                       contact_manager.get_ghost_adjacent_particles();
          auto                           &previous = previous_pairs[is_local];
          std::map<Pair, std::set<Image>> current;

          auto offset_to_image = [&](const Tensor<1, dim> &offset,
                                     const int             sign) {
            Image image;
            for (int d = 0; d < dim; ++d)
              image[d] = sign * static_cast<int>(
                                  std::lround(offset[d] / upper_corner[d]));
            return image;
          };

          // The particles of a local-local pair can be swapped from a search to
          // the next one, thus its first particle is the one with the smallest
          // id. The first particle of a local-ghost pair is the local one.
          auto get_pair = [&](const types::particle_index id_one,
                              const types::particle_index id_two) -> Pair {
            if (is_local && id_two < id_one)
              return {id_two, id_one};
            return {id_one, id_two};
          };

          // Check the pairs
          for (unsigned int i = 0; i < contact_list.particle_one.size(); ++i)
            for (unsigned int contact_candidate =
                   contact_list.first_contact_candidate[i];
                 contact_candidate <
                 contact_list.first_contact_candidate[i + 1];
                 ++contact_candidate)
              {
                const auto id_one = contact_list.particle_one_id[i];
                const auto id_two =
                  contact_list.particle_two_id[contact_candidate];
                const Image image =
                  offset_to_image(contact_list.periodic_offset[i], 1);
                const Image opposite_image =
                  offset_to_image(contact_list.periodic_offset[i], -1);

                // The contact is applied on both particles if they are local
                n_wrong_pairs +=
                  !reference_pairs.contains({id_one, id_two, image}) ||
                  !pairs.emplace(id_one, id_two, image).second;
                if (is_local)
                  n_wrong_pairs +=
                    !reference_pairs.contains(
                      {id_two, id_one, opposite_image}) ||
                    !pairs.emplace(id_two, id_one, opposite_image).second;

                n_periodic_contacts += (image != Image{});
                const Pair pair = get_pair(id_one, id_two);
                current[pair].insert(pair.first == id_one ? image :
                                                            opposite_image);
              }

          // Check the history of the contacts, then change it
          for (unsigned int i = 0; i < contact_list.particle_one.size(); ++i)
            for (unsigned int contact_candidate =
                   contact_list.first_contact_candidate[i];
                 contact_candidate <
                 contact_list.first_contact_candidate[i + 1];
                 ++contact_candidate)
              {
                const auto id_one = contact_list.particle_one_id[i];
                const auto id_two =
                  contact_list.particle_two_id[contact_candidate];
                const Pair  pair = get_pair(id_one, id_two);
                const Image image =
                  offset_to_image(contact_list.periodic_offset[i],
                                  pair.first == id_one ? 1 : -1);

                bool is_closest_image = true;
                for (const Image &other_image : current[pair])
                  is_closest_image =
                    is_closest_image &&
                    locations[pair.first].distance_square(
                      image_location(pair.second, image)) <=
                      locations[pair.first].distance_square(
                        image_location(pair.second, other_image));

                n_multiple_images += current[pair].size() > 1;

                const auto previous_pair = previous.find(pair);
                const bool has_history =
                  is_closest_image && previous_pair != previous.end();
                n_crossings +=
                  has_history && !previous_pair->second.contains(image);

                const Tensor<1, 3> expected_history =
                  has_history ? contact_history(id_one, id_two) :
                                Tensor<1, 3>();
                n_wrong_histories +=
                  (contact_list.tangential_displacement[contact_candidate] -
                   expected_history)
                      .norm() > 1e-12 ||
                  (contact_list.contact_status[contact_candidate] ==
                   ContactStatus::interacting) != has_history;

                contact_list.contact_status[contact_candidate] =
                  ContactStatus::interacting;
                contact_list.tangential_displacement[contact_candidate] =
                  contact_history(id_one, id_two);
              }
          previous = current;
        }

      const auto sum = [&](const unsigned int value) {
        return Utilities::MPI::sum(value, mpi_communicator);
      };
      const unsigned int n_missing_pairs =
        std::count_if(reference_pairs.begin(),
                      reference_pairs.end(),
                      [&](const auto &pair) { return !pairs.contains(pair); });

      deallog << "Search " << search << std::endl
              << "  Missing pairs: " << sum(n_missing_pairs) << std::endl
              << "  Wrong pairs: " << sum(n_wrong_pairs) << std::endl
              << "  Wrong histories: " << sum(n_wrong_histories) << std::endl
              << "  Some contacts are periodic: "
              << (sum(n_periodic_contacts) > 0 ? "yes" : "no") << std::endl
              << "  Some pairs have several images: "
              << (sum(n_multiple_images) > 0 ? "yes" : "no") << std::endl;
      // Make sure that the test covers the contacts that cross a boundary
      if (search > 0)
        deallog << "  Some persisting contacts crossed a boundary: "
                << (sum(n_crossings) > 0 ? "yes" : "no") << std::endl;

      // Move the particles
      for (auto &location : locations)
        for (int d = 0; d < dim; ++d)
          {
            location[d] +=
              random_number(-largest_displacement, largest_displacement);
            if (is_periodic[d])
              location[d] -=
                std::floor(location[d] / upper_corner[d]) * upper_corner[d];
            else
              location[d] = std::clamp(location[d],
                                       0.001 * upper_corner[d],
                                       0.999 * upper_corner[d]);
          }
      for (auto &particle : particle_handler)
        particle.set_location(locations[particle.get_id()]);
    }
}

int
main(int argc, char **argv)
{
  try
    {
      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
      mpi_initlog();

      using PropertiesIndex = DEM::DEMProperties::PropertiesIndex;
      test<2, PropertiesIndex>("2D, one periodic direction",
                               {1, 2},
                               {{true, false}},
                               3,
                               false,
                               0.12,
                               200);
      test<2, PropertiesIndex>("2D, two periodic directions, refined mesh",
                               {1, 1},
                               {{true, true}},
                               3,
                               true,
                               0.06,
                               400);
      test<3, PropertiesIndex>("3D, two periodic directions",
                               {1, 2, 1},
                               {{true, false, true}},
                               2,
                               false,
                               0.24,
                               150);
      test<3, PropertiesIndex>("3D, three periodic directions",
                               {1, 1, 1},
                               {{true, true, true}},
                               2,
                               false,
                               0.24,
                               100);
      // The threshold is larger than half the domain, thus some particles are
      // paired with two images of the same particle. The pairs of particles two
      // cells apart cannot be found with such a threshold: there are few
      // particles, so that none of these pairs is closer than the threshold.
      test<3, PropertiesIndex>("3D, domain two cells wide",
                               {1, 1, 1},
                               {{true, false, false}},
                               1,
                               false,
                               0.55,
                               20);
    }
  catch (const std::exception &exc)
    {
      std::cerr << exc.what() << std::endl;
      return 1;
    }
  return 0;
}
