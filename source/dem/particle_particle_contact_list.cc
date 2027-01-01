// SPDX-FileCopyrightText: Copyright (c) 2026-2027 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/dem_properties.h>

#include <dem/particle_particle_contact_list.h>

#include <algorithm>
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

  // Add a particle at the end of the vectors, and to the range and the bounding
  // box of its cell. The particles must be added cell by cell.
  auto add_particle = [&](const Particles::ParticleAccessor<dim> &particle) {
    const Point<dim> &location = particle.get_location();

    // The particles of a cell follow each other in the particle handler. Thus,
    // a particle that is not in the same cell as the previous one is the first
    // of its cell, and it initializes the range, the bounding box and the
    // mobility status of this cell.
    if (cell == nullptr || particle.get_surrounding_cell() != current_cell)
      {
        current_cell       = particle.get_surrounding_cell();
        cell               = &cells[current_cell->active_cell_index()];
        cell->begin        = locations.size();
        cell->lower_corner = location;
        cell->upper_corner = location;

        // Without adaptive sparse contacts, or as long as the mobility status
        // of the cells is not known, the cell keeps its default status: mobile
        // and not skipped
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
  const types::particle_index index_i,
  const types::particle_index id_i,
  const types::particle_index index_j,
  const types::particle_index id_j,
  const Tensor<1, 3>         &displacement)
{
  if (particle_i.empty() || particle_i.back() != index_i)
    {
      particle_i.push_back(index_i);
      particle_i_id.push_back(id_i);
      periodic_offset.push_back(Tensor<1, dim>());
      first_contact_candidate.push_back(particle_j.size());
    }
  particle_j.push_back(index_j);
  particle_j_id.push_back(id_j);
  contact_status.push_back(ContactStatus::interacting);
  tangential_displacement.push_back(displacement);
  first_contact_candidate.back() = particle_j.size();
}

template <int dim>
template <ContactType contact_type>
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
  particle_i.reserve(previous.particle_i.size());
  particle_i_id.reserve(previous.particle_i.size());
  periodic_offset.reserve(previous.particle_i.size());
  first_contact_candidate.reserve(previous.first_contact_candidate.size());
  particle_j.reserve(previous.particle_j.size());
  particle_j_id.reserve(previous.particle_j.size());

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

      for (unsigned int i = main_cell.begin; i < main_cell.end; ++i)
        {
          // Location of particle i, or of its periodic image, next to the
          // particles j
          Point<dim>     location = particles.locations[i];
          Tensor<1, dim> offset;

          // Store the particles of a range that are close to particle i
          auto store_close_particles = [&](const unsigned int begin,
                                           const unsigned int end) {
            for (unsigned int j = begin; j < end; ++j)
              if (location.distance_square(particles.locations[j]) <
                  neighborhood_threshold_squared)
                {
                  particle_j.push_back(particles.local_indices[j]);
                  particle_j_id.push_back(particles.ids[j]);
                }
          };

          // Store particle i if contact candidates were found with the
          // current offset
          auto store_particle_i = [&]() {
            if (particle_j.size() > first_contact_candidate.back())
              {
                particle_i.push_back(particles.local_indices[i]);
                particle_i_id.push_back(particles.ids[i]);
                periodic_offset.push_back(offset);
                first_contact_candidate.push_back(particle_j.size());
              }
          };

          if (contact_type == ContactType::local_particle_particle &&
              main_cell.is_mobile)
            store_close_particles(i + 1, main_cell.end);

          for (const auto &neighbor : neighbor_cells)
            {
              // The neighbors are grouped by periodic offset
              if (neighbor.periodic_offset != offset)
                {
                  store_particle_i();
                  offset   = neighbor.periodic_offset;
                  location = particles.locations[i] - offset;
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

          store_particle_i();
        }
    }

  contact_status.assign(particle_j.size(), ContactStatus::not_interacting);
  tangential_displacement.assign(particle_j.size(), Tensor<1, 3>());
  if (!previous.rolling_resistance_spring_torque.empty())
    rolling_resistance_spring_torque.assign(particle_j.size(), Tensor<1, 3>());

  if (keep_history)
    recover_history<contact_type>(previous);
}

template <int dim>
template <ContactType contact_type>
void
ParticleParticleContactList<dim>::recover_history(
  const ParticleParticleContactList<dim> &previous)
{
  // First position in the list of each particle i. Its other positions, which
  // have different periodic offsets, follow the first one.
  ankerl::unordered_dense::map<types::particle_index, unsigned int> position;
  position.reserve(particle_i.size());
  for (unsigned int entry = 0; entry < particle_i.size(); ++entry)
    position.emplace(particle_i_id[entry], entry);

  // Squared distance between the particles of a contact candidate of
  // particle_i[entry]
  auto distance_square = [&](const unsigned int entry,
                             const unsigned int contact_candidate) {
    const Particles::PropertyPool<dim> &storage = *particle_storage;
    return (storage.get_location(particle_i[entry]) - periodic_offset[entry])
      .distance_square(storage.get_location(particle_j[contact_candidate]));
  };

  // Find the contact candidate of two particles, from their ids. All the
  // periodic offsets are considered, since a particle may have crossed a
  // periodic boundary. In a small domain, a particle can be paired with several
  // images of another one: the closest one is the one in contact.
  auto find_contact_candidate = [&](const types::particle_index id_i,
                                    const types::particle_index id_j) {
    unsigned int closest_contact_candidate = numbers::invalid_unsigned_int;
    unsigned int closest_entry             = numbers::invalid_unsigned_int;

    if (const auto it = position.find(id_i); it != position.end())
      for (unsigned int entry = it->second;
           entry < particle_i.size() && particle_i_id[entry] == id_i;
           ++entry)
        for (unsigned int contact_candidate = first_contact_candidate[entry];
             contact_candidate < first_contact_candidate[entry + 1];
             ++contact_candidate)
          if (particle_j_id[contact_candidate] == id_j)
            {
              if (closest_contact_candidate == numbers::invalid_unsigned_int ||
                  distance_square(entry, contact_candidate) <
                    distance_square(closest_entry, closest_contact_candidate))
                {
                  closest_contact_candidate = contact_candidate;
                  closest_entry             = entry;
                }
              break;
            }
    return closest_contact_candidate;
  };

  for (unsigned int entry = 0; entry < previous.particle_i.size(); ++entry)
    for (unsigned int previous_contact_candidate =
           previous.first_contact_candidate[entry];
         previous_contact_candidate <
         previous.first_contact_candidate[entry + 1];
         ++previous_contact_candidate)
      {
        if (previous.contact_status[previous_contact_candidate] ==
            ContactStatus::not_interacting)
          continue;

        const types::particle_index id_i = previous.particle_i_id[entry];
        const types::particle_index id_j =
          previous.particle_j_id[previous_contact_candidate];

        double       sign              = 1.;
        unsigned int contact_candidate = find_contact_candidate(id_i, id_j);

        // Particles i and j may be swapped in the new list. For the
        // local-ghost candidates, particle i is always the local particle.
        if (contact_type == ContactType::local_particle_particle &&
            contact_candidate == numbers::invalid_unsigned_int)
          {
            sign              = -1.;
            contact_candidate = find_contact_candidate(id_j, id_i);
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
ParticleParticleContactList<2>::rebuild<ContactType::local_particle_particle>(
  const ParticlesByCell<2> &,
  const DEM::dem_data_structures<2>::cells_neighbor_list &,
  const double,
  const bool);
template void
ParticleParticleContactList<2>::rebuild<ContactType::ghost_particle_particle>(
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
ParticleParticleContactList<3>::rebuild<ContactType::local_particle_particle>(
  const ParticlesByCell<3> &,
  const DEM::dem_data_structures<3>::cells_neighbor_list &,
  const double,
  const bool);
template void
ParticleParticleContactList<3>::rebuild<ContactType::ghost_particle_particle>(
  const ParticlesByCell<3> &,
  const DEM::dem_data_structures<3>::cells_neighbor_list &,
  const double,
  const bool);
