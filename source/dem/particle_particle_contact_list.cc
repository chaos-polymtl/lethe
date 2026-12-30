// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/dem_properties.h>

#include <dem/particle_particle_contact_list.h>

#include <algorithm>
#include <limits>
#include <utility>

template <int dim>
template <typename PropertiesIndex>
void
ParticlesByCell<dim>::gather_particles_within_cells(
  const Triangulation<dim>                           &triangulation,
  const Particles::ParticleHandler<dim>              &particle_handler,
  const AdaptiveSparseContacts<dim, PropertiesIndex> *sparse_contacts_object)
{
  using Status = AdaptiveSparseContacts<dim, PropertiesIndex>;

  particle_storage = &particle_handler.get_property_pool();
  cells.assign(triangulation.n_active_cells(), CellParticleRange());
  locations.clear();
  local_indices.clear();
  ids.clear();

  typename Triangulation<dim>::active_cell_iterator current_cell;
  CellParticleRange                                *cell = nullptr;

  auto add_particle = [&](const Particles::ParticleAccessor<dim> &particle) {
    const Point<dim> &location = particle.get_location();

    // The particles of a cell follow each other in the particle handler
    if (cell == nullptr || particle.get_surrounding_cell() != current_cell)
      {
        current_cell       = particle.get_surrounding_cell();
        cell               = &cells[current_cell->active_cell_index()];
        cell->begin        = locations.size();
        cell->lower_corner = location;
        cell->upper_corner = location;

        if (sparse_contacts_object != nullptr)
          {
            const unsigned int status =
              sparse_contacts_object->check_cell_mobility(current_cell);
            cell->is_mobile = (status == Status::mobile);
            cell->is_skipped =
              (status == Status::inactive || status == Status::advected);
          }
      }

    // The local index of a particle is its position in the particle storage
    Assert(&location == &std::as_const(*particle_storage)
                           .get_location(particle.get_local_index()),
           ExcInternalError());

    locations.push_back(location);
    local_indices.push_back(particle.get_local_index());
    ids.push_back(particle.get_id());
    cell->end = locations.size();
    for (int d = 0; d < dim; ++d)
      {
        cell->lower_corner[d] = std::min(cell->lower_corner[d], location[d]);
        cell->upper_corner[d] = std::max(cell->upper_corner[d], location[d]);
      }
  };

  for (const auto &particle : particle_handler)
    add_particle(particle);
  for (auto particle = particle_handler.begin_ghost();
       particle != particle_handler.end_ghost();
       ++particle)
    add_particle(*particle);
}

template <int dim>
void
ParticleParticleContactList<dim>::add_contact_candidate(
  const types::particle_index one_index,
  const types::particle_index one_id,
  const types::particle_index two_index,
  const types::particle_index two_id,
  const Tensor<1, 3>         &displacement)
{
  if (particle_one.empty() || particle_one.back() != one_index)
    {
      particle_one.push_back(one_index);
      particle_one_id.push_back(one_id);
      periodic_offset.push_back(Tensor<1, dim>());
      first_contact_candidate.push_back(particle_two.size());
    }
  particle_two.push_back(two_index);
  particle_two_id.push_back(two_id);
  contact_status.push_back(ContactStatus::interacting);
  tangential_displacement.push_back(displacement);
  first_contact_candidate.back() = particle_two.size();
}

template <int dim>
template <bool local_contacts>
void
ParticleParticleContactList<dim>::rebuild(
  const ParticlesByCell<dim> &particles,
  const typename DEM::dem_data_structures<dim>::cells_neighbor_list
              &cells_neighbor_list,
  const double neighborhood_threshold_squared,
  const bool   keep_history)
{
  // Keep the previous list to recover the history of the contacts, and use its
  // size to estimate the size of the new list
  const ParticleParticleContactList<dim> previous =
    std::exchange(*this, ParticleParticleContactList<dim>());

  particle_storage = particles.particle_storage;
  particle_one.reserve(previous.particle_one.size());
  particle_one_id.reserve(previous.particle_one.size());
  periodic_offset.reserve(previous.particle_one.size());
  first_contact_candidate.reserve(previous.first_contact_candidate.size());
  particle_two.reserve(previous.particle_two.size());
  particle_two_id.reserve(previous.particle_two.size());

  // Particles of a neighbor cell and its periodic offset
  struct NeighborParticles
  {
    const typename ParticlesByCell<dim>::CellParticleRange *cell;
    Tensor<1, dim>                                          periodic_offset;
  };
  std::vector<NeighborParticles> neighbor_cells;

  for (const auto &main_and_neighbor_cells : cells_neighbor_list)
    {
      const auto &main_cell =
        particles
          .cells[main_and_neighbor_cells.front().cell->active_cell_index()];
      if (main_cell.begin == main_cell.end || main_cell.is_skipped)
        continue;

      // Select the neighbor cells with particles. The contacts between two
      // cells that are not mobile are irrelevant.
      neighbor_cells.clear();
      for (unsigned int n = 1; n < main_and_neighbor_cells.size(); ++n)
        {
          const auto &neighbor = main_and_neighbor_cells[n];
          const auto &neighbor_cell =
            particles.cells[neighbor.cell->active_cell_index()];
          if (neighbor_cell.begin != neighbor_cell.end &&
              (main_cell.is_mobile || neighbor_cell.is_mobile))
            neighbor_cells.push_back(
              {&neighbor_cell, neighbor.periodic_offset});
        }

      for (unsigned int one = main_cell.begin; one < main_cell.end; ++one)
        {
          // Location of particle one, or of its periodic image, next to the
          // particles two
          Point<dim>     location = particles.locations[one];
          Tensor<1, dim> offset;

          // Store the particles of a range that are close to particle one
          auto store_close_particles = [&](const unsigned int begin,
                                           const unsigned int end) {
            for (unsigned int two = begin; two < end; ++two)
              if (location.distance_square(particles.locations[two]) <
                  neighborhood_threshold_squared)
                {
                  particle_two.push_back(particles.local_indices[two]);
                  particle_two_id.push_back(particles.ids[two]);
                }
          };

          // Store particle one if contact candidates were found with the
          // current offset
          auto store_particle_one = [&]() {
            if (particle_two.size() > first_contact_candidate.back())
              {
                particle_one.push_back(particles.local_indices[one]);
                particle_one_id.push_back(particles.ids[one]);
                periodic_offset.push_back(offset);
                first_contact_candidate.push_back(particle_two.size());
              }
          };

          if (local_contacts && main_cell.is_mobile)
            store_close_particles(one + 1, main_cell.end);

          for (const auto &neighbor : neighbor_cells)
            {
              // The neighbors are grouped by periodic offset
              if (neighbor.periodic_offset != offset)
                {
                  store_particle_one();
                  offset   = neighbor.periodic_offset;
                  location = particles.locations[one] - offset;
                }

              // Skip the cells whose particles are all too far
              double distance_squared = 0.;
              for (int d = 0; d < dim; ++d)
                {
                  const double distance =
                    std::max({neighbor.cell->lower_corner[d] - location[d],
                              location[d] - neighbor.cell->upper_corner[d],
                              0.});
                  distance_squared += distance * distance;
                }
              if (distance_squared <= neighborhood_threshold_squared)
                store_close_particles(neighbor.cell->begin, neighbor.cell->end);
            }

          store_particle_one();
        }
    }

  contact_status.assign(particle_two.size(), ContactStatus::not_interacting);
  tangential_displacement.assign(particle_two.size(), Tensor<1, 3>());
  if (!previous.rolling_resistance_spring_torque.empty())
    rolling_resistance_spring_torque.assign(particle_two.size(),
                                            Tensor<1, 3>());

  if (keep_history)
    recover_history<local_contacts>(previous);
}

template <int dim>
template <bool local_contacts>
void
ParticleParticleContactList<dim>::recover_history(
  const ParticleParticleContactList<dim> &previous)
{
  // First position in the list of each particle one. Its other positions, which
  // have different periodic offsets, follow the first one.
  ankerl::unordered_dense::map<types::particle_index, unsigned int> position;
  position.reserve(particle_one.size());
  for (unsigned int i = 0; i < particle_one.size(); ++i)
    position.emplace(particle_one_id[i], i);

  // Squared distance between the particles of a contact candidate of
  // particle_one[i]
  auto distance_square = [&](const unsigned int i,
                             const unsigned int contact_candidate) {
    const Particles::PropertyPool<dim> &storage = *particle_storage;
    return (storage.get_location(particle_one[i]) - periodic_offset[i])
      .distance_square(storage.get_location(particle_two[contact_candidate]));
  };

  // Find the contact candidate of two particles, from their ids. All the
  // periodic offsets are considered, since a particle may have crossed a
  // periodic boundary. In a small domain, a particle can be paired with several
  // images of another one: the closest one is the one in contact.
  auto find_contact_candidate = [&](const types::particle_index id_one,
                                    const types::particle_index id_two) {
    unsigned int closest_contact_candidate = numbers::invalid_unsigned_int;
    unsigned int closest_i                 = numbers::invalid_unsigned_int;

    if (const auto it = position.find(id_one); it != position.end())
      for (unsigned int i = it->second;
           i < particle_one.size() && particle_one_id[i] == id_one;
           ++i)
        for (unsigned int contact_candidate = first_contact_candidate[i];
             contact_candidate < first_contact_candidate[i + 1];
             ++contact_candidate)
          if (particle_two_id[contact_candidate] == id_two)
            {
              if (closest_contact_candidate == numbers::invalid_unsigned_int ||
                  distance_square(i, contact_candidate) <
                    distance_square(closest_i, closest_contact_candidate))
                {
                  closest_contact_candidate = contact_candidate;
                  closest_i                 = i;
                }
              break;
            }
    return closest_contact_candidate;
  };

  for (unsigned int i = 0; i < previous.particle_one.size(); ++i)
    for (unsigned int previous_contact_candidate =
           previous.first_contact_candidate[i];
         previous_contact_candidate < previous.first_contact_candidate[i + 1];
         ++previous_contact_candidate)
      {
        if (previous.contact_status[previous_contact_candidate] ==
            ContactStatus::not_interacting)
          continue;

        const types::particle_index id_one = previous.particle_one_id[i];
        const types::particle_index id_two =
          previous.particle_two_id[previous_contact_candidate];

        double       sign              = 1.;
        unsigned int contact_candidate = find_contact_candidate(id_one, id_two);

        // Particles one and two may be swapped in the new list. For the
        // local-ghost candidates, particle one is always the local particle.
        if (local_contacts &&
            contact_candidate == numbers::invalid_unsigned_int)
          {
            sign              = -1.;
            contact_candidate = find_contact_candidate(id_two, id_one);
          }

        if (contact_candidate == numbers::invalid_unsigned_int)
          continue;

        contact_status[contact_candidate] = ContactStatus::interacting;
        tangential_displacement[contact_candidate] =
          sign * previous.tangential_displacement[previous_contact_candidate];
        if (!previous.rolling_resistance_spring_torque.empty())
          rolling_resistance_spring_torque[contact_candidate] =
            sign *
            previous
              .rolling_resistance_spring_torque[previous_contact_candidate];
      }
}

template struct ParticlesByCell<2>;
template struct ParticlesByCell<3>;
template struct ParticleParticleContactList<2>;
template struct ParticleParticleContactList<3>;
template void
ParticlesByCell<2>::gather_particles_within_cells(
  const Triangulation<2> &,
  const Particles::ParticleHandler<2> &,
  const AdaptiveSparseContacts<2, DEM::DEMProperties::PropertiesIndex> *);
template void
ParticlesByCell<2>::gather_particles_within_cells(
  const Triangulation<2> &,
  const Particles::ParticleHandler<2> &,
  const AdaptiveSparseContacts<2, DEM::CFDDEMProperties::PropertiesIndex> *);
template void
ParticlesByCell<2>::gather_particles_within_cells(
  const Triangulation<2> &,
  const Particles::ParticleHandler<2> &,
  const AdaptiveSparseContacts<2, DEM::DEMMPProperties::PropertiesIndex> *);
template void
ParticlesByCell<2>::gather_particles_within_cells(
  const Triangulation<2> &,
  const Particles::ParticleHandler<2> &,
  const AdaptiveSparseContacts<2, DEM::CFDDEMMPProperties::PropertiesIndex> *);
template void
ParticleParticleContactList<2>::rebuild<true>(
  const ParticlesByCell<2> &,
  const DEM::dem_data_structures<2>::cells_neighbor_list &,
  const double,
  const bool);
template void
ParticleParticleContactList<2>::rebuild<false>(
  const ParticlesByCell<2> &,
  const DEM::dem_data_structures<2>::cells_neighbor_list &,
  const double,
  const bool);
template void
ParticlesByCell<3>::gather_particles_within_cells(
  const Triangulation<3> &,
  const Particles::ParticleHandler<3> &,
  const AdaptiveSparseContacts<3, DEM::DEMProperties::PropertiesIndex> *);
template void
ParticlesByCell<3>::gather_particles_within_cells(
  const Triangulation<3> &,
  const Particles::ParticleHandler<3> &,
  const AdaptiveSparseContacts<3, DEM::CFDDEMProperties::PropertiesIndex> *);
template void
ParticlesByCell<3>::gather_particles_within_cells(
  const Triangulation<3> &,
  const Particles::ParticleHandler<3> &,
  const AdaptiveSparseContacts<3, DEM::DEMMPProperties::PropertiesIndex> *);
template void
ParticlesByCell<3>::gather_particles_within_cells(
  const Triangulation<3> &,
  const Particles::ParticleHandler<3> &,
  const AdaptiveSparseContacts<3, DEM::CFDDEMMPProperties::PropertiesIndex> *);
template void
ParticleParticleContactList<3>::rebuild<true>(
  const ParticlesByCell<3> &,
  const DEM::dem_data_structures<3>::cells_neighbor_list &,
  const double,
  const bool);
template void
ParticleParticleContactList<3>::rebuild<false>(
  const ParticlesByCell<3> &,
  const DEM::dem_data_structures<3>::cells_neighbor_list &,
  const double,
  const bool);
