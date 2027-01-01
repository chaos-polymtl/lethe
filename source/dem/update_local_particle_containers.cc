// SPDX-FileCopyrightText: Copyright (c) 2020, 2022-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <dem/update_local_particle_containers.h>

#include <deal.II/particles/particle_handler.h>

using namespace dealii;

template <int dim>
void
update_particle_container(
  typename DEM::dem_data_structures<dim>::particle_index_iterator_map
                                        &particle_container,
  const Particles::ParticleHandler<dim> *particle_handler)
{
  // Clear the current particle container
  particle_container.clear();

  // Update the local particle container with local particles
  for (auto particle_iterator = particle_handler->begin();
       particle_iterator != particle_handler->end();
       ++particle_iterator)
    {
      particle_container.emplace(particle_iterator->get_id(),
                                 particle_iterator);
    }

  // Update the local particle container with ghost particles
  for (auto particle_iterator = particle_handler->begin_ghost();
       particle_iterator != particle_handler->end_ghost();
       ++particle_iterator)
    {
      particle_container.emplace(particle_iterator->get_id(),
                                 particle_iterator);
    }
}

template <int dim, typename pairs_structure, ContactType contact_type>
void
update_contact_container_iterators(
  pairs_structure &pairs_in_contact,
  const typename DEM::dem_data_structures<dim>::particle_index_iterator_map
    &particle_container)
{
  // Loop over particle-object (wall/line/point) pairs in contact
  for (auto pairs_in_contact_iterator = pairs_in_contact.begin();
       pairs_in_contact_iterator != pairs_in_contact.end();)
    {
      // Get the adjacent objects content
      auto adjacent_pairs_content = &pairs_in_contact_iterator->second;

      if constexpr (contact_type == ContactType::particle_wall ||
                    contact_type == ContactType::particle_floating_wall)
        {
          // Get current particle id
          unsigned int particle_id = pairs_in_contact_iterator->first;

          // Find if particle one is still on this process
          auto particle_one_container = particle_container.find(particle_id);

          // Particle one is not on this process anymore, remove the container
          // and move on
          if (particle_one_container == particle_container.end())
            {
              pairs_in_contact_iterator =
                pairs_in_contact.erase(pairs_in_contact_iterator);
              continue;
            }

          // Loop over all the other objects of contact_type in contact
          for (auto adjacent_map_iterator = adjacent_pairs_content->begin();
               adjacent_map_iterator != adjacent_pairs_content->end();)
            {
              // Particle iterator is updated
              adjacent_map_iterator->second.particle =
                particle_container.at(particle_id);
              ++adjacent_map_iterator;
            }
        }

      if constexpr (contact_type == ContactType::particle_line ||
                    contact_type == ContactType::particle_point)
        {
          // Get current particle id
          unsigned int particle_id = pairs_in_contact_iterator->first;

          // Find if particle one is still a particle on this process
          auto particle_one_container = particle_container.find(particle_id);

          // Particle one is not on this process anymore, remove the container
          // and move on
          if (particle_one_container == particle_container.end())
            {
              pairs_in_contact_iterator =
                pairs_in_contact.erase(pairs_in_contact_iterator);
              continue;
            }

          // Get current particle id and particle iterator is updated
          adjacent_pairs_content->particle = particle_container.at(particle_id);
        }

      ++pairs_in_contact_iterator;
    }
}

// Particle container
template void
update_particle_container(
  DEM::dem_data_structures<2>::particle_index_iterator_map &particle_container,
  const Particles::ParticleHandler<2>                      *particle_handler);

template void
update_particle_container(
  DEM::dem_data_structures<3>::particle_index_iterator_map &particle_container,
  const Particles::ParticleHandler<3>                      *particle_handler);

// Particle-wall contact container
template void
update_contact_container_iterators<
  2,
  DEM::dem_data_structures<2>::particle_wall_in_contact,
  ContactType::particle_wall>(
  DEM::dem_data_structures<2>::particle_wall_in_contact &pairs_in_contact,
  const DEM::dem_data_structures<2>::particle_index_iterator_map
    &particle_container);

template void
update_contact_container_iterators<
  3,
  DEM::dem_data_structures<3>::particle_wall_in_contact,
  ContactType::particle_wall>(
  DEM::dem_data_structures<3>::particle_wall_in_contact &pairs_in_contact,
  const DEM::dem_data_structures<3>::particle_index_iterator_map
    &particle_container);

// Particle-floating wall contact container
template void
update_contact_container_iterators<
  2,
  DEM::dem_data_structures<2>::particle_wall_in_contact,
  ContactType::particle_floating_wall>(
  DEM::dem_data_structures<2>::particle_wall_in_contact &pairs_in_contact,
  const DEM::dem_data_structures<2>::particle_index_iterator_map
    &particle_container);

template void
update_contact_container_iterators<
  3,
  DEM::dem_data_structures<3>::particle_wall_in_contact,
  ContactType::particle_floating_wall>(
  DEM::dem_data_structures<3>::particle_wall_in_contact &pairs_in_contact,
  const DEM::dem_data_structures<3>::particle_index_iterator_map
    &particle_container);

// Particle-point contact container
template void
update_contact_container_iterators<
  2,
  DEM::dem_data_structures<2>::particle_point_in_contact,
  ContactType::particle_point>(
  DEM::dem_data_structures<2>::particle_point_in_contact &pairs_in_contact,
  const DEM::dem_data_structures<2>::particle_index_iterator_map
    &particle_container);

template void
update_contact_container_iterators<
  3,
  DEM::dem_data_structures<3>::particle_point_in_contact,
  ContactType::particle_point>(
  DEM::dem_data_structures<3>::particle_point_in_contact &pairs_in_contact,
  const DEM::dem_data_structures<3>::particle_index_iterator_map
    &particle_container);

// Particle-line contact container
template void
update_contact_container_iterators<
  2,
  DEM::dem_data_structures<2>::particle_line_in_contact,
  ContactType::particle_line>(
  DEM::dem_data_structures<2>::particle_line_in_contact &pairs_in_contact,
  const DEM::dem_data_structures<2>::particle_index_iterator_map
    &particle_container);

template void
update_contact_container_iterators<
  3,
  DEM::dem_data_structures<3>::particle_line_in_contact,
  ContactType::particle_line>(
  DEM::dem_data_structures<3>::particle_line_in_contact &pairs_in_contact,
  const DEM::dem_data_structures<3>::particle_index_iterator_map
    &particle_container);
