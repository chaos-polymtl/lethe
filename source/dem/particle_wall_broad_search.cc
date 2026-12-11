// SPDX-FileCopyrightText: Copyright (c) 2020-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <dem/particle_wall_broad_search.h>

#include <vector>

using namespace dealii;

template <int dim>
void
find_triangle_background_cell_candidates(
  const typename DEM::dem_data_structures<
    dim>::solid_surfaces_triangles_to_their_background_cells::value_type
    &mapped_background_cells,
  const typename DEM::dem_data_structures<dim>::cells_total_neighbor_list
    &cells_total_neighbor_list,
  typename DEM::dem_data_structures<dim>::triangle_background_cell_candidates
    &triangles_background_cells_candidates)
{
  // We clear and resize to the total number of mapped triangle of this solid
  // surface.
  triangles_background_cells_candidates.clear();
  triangles_background_cells_candidates.reserve(mapped_background_cells.size());

  // A candidate background cell is a cell that either mapped or that is the
  // neighboring to a map cell. Since mapped cells are neighboring cells one to
  // the other, we do not want to store the same background cell many times,
  // thus we use one std::set per triangle.
  // Note: Idk if the ankerl set is really required...
  ankerl::unordered_dense::set<types::global_cell_index>
    paired_background_cells;

  // We loop on each std::pair. A pair consist of a triangle and its mapped
  // background cell
  for (const auto &[triangle, this_mapped_cells] : mapped_background_cells)
    {
      // Clearing the set for the new triangle.
      paired_background_cells.clear();

      // Pair of the triangle. Its vector of background cells is filled below.
      triangles_background_cells_candidates.emplace_back(
        triangle,
        std::vector<typename Triangulation<dim>::active_cell_iterator>());

      // Reference to the vector that will store the candidate background cell.
      auto &triangle_background_cells =
        triangles_background_cells_candidates.back().second;

      // Loop on the mapped background cells of this triangle
      // The second loop is on the neighbors of the same background cell.
      // The first neighbor of a cell is the cell itself.
      for (const auto &background_cell : this_mapped_cells)
        for (const auto &neighbor_cell : cells_total_neighbor_list.at(
               background_cell->global_active_cell_index()))
          {
            // Try to add the neighboring cell to the set. If it is already
            // in the set (two background cells mapped to the triangle share
            // this neighbor), insert() does nothing and returns false in
            // .second, so we do nothing either. Otherwise, the cell is a new
            // candidate of the triangle and we store it.
            const bool cell_is_new_candidate =
              paired_background_cells
                .insert(neighbor_cell->global_active_cell_index())
                .second;
            if (cell_is_new_candidate)
              triangle_background_cells.push_back(neighbor_cell);
          }
    }
}

template <int dim>
void
find_particle_wall_contact_pairs(
  const std::map<int, boundary_cells_info_struct<dim>>
                                        &boundary_cells_information,
  const Particles::ParticleHandler<dim> &particle_handler,
  typename DEM::dem_data_structures<dim>::particle_wall_candidates
    &particle_wall_contact_candidates)
{
  // Clearing particle_wall_contact_candidates (output of this function)
  particle_wall_contact_candidates.clear();

  // Iterating over the boundary_cells_information, which is the output of
  // the find_boundary_cells_information find_boundary_cells_information class.
  // This map contains all the required information of the system boundary
  // cells and faces. In this loop we find the particles located in each of
  // these boundary cells
  for (auto boundary_cells_information_iterator =
         boundary_cells_information.begin();
       boundary_cells_information_iterator != boundary_cells_information.end();
       ++boundary_cells_information_iterator)
    {
      auto boundary_cells_content = boundary_cells_information_iterator->second;
      auto cell                   = boundary_cells_content.cell;

      // Finding particles located in the corresponding cell
      // (boundary_cells_content.cell)
      typename Particles::ParticleHandler<dim>::particle_iterator_range
        particles_in_cell = particle_handler.particles_in_cell(cell);

      // If the main cell is not empty
      if (!particles_in_cell.empty())
        {
          for (typename Particles::ParticleHandler<dim>::
                 particle_iterator_range::iterator particle_in_cell_iterator =
                   particles_in_cell.begin();
               particle_in_cell_iterator != particles_in_cell.end();
               ++particle_in_cell_iterator)
            {
              // Store particles candidate to wall with boundary cell info
              store_candidates(particle_in_cell_iterator,
                               boundary_cells_content,
                               particle_wall_contact_candidates);
            }
        }
    }
}

template <int dim>
void
find_particle_floating_wall_contact_pairs(
  const std::unordered_map<
    types::global_dof_index,
    std::set<typename Triangulation<dim>::active_cell_iterator>>
                                        &boundary_cells_for_floating_walls,
  const Particles::ParticleHandler<dim> &particle_handler,
  const Parameters::Lagrangian::FloatingWalls<dim> &floating_wall_properties,
  const double                                      simulation_time,
  typename DEM::dem_data_structures<dim>::particle_floating_wall_candidates
    &particle_floating_wall_candidates)
{
  // Clearing particle_floating_wall_candidates(output of this function)
  particle_floating_wall_candidates.clear();

  // Iterating over the boundary_cells_for_floating_walls, which is the output
  // of the find_boundary_cells_for_floating_walls function in
  // find_boundary_cells_information class. This unordered_map contains all the
  // boundary cells of floating walls. In this loop
  // we find the particles located in boundary cells of floating
  // walls
  for (auto fw_boundary_cells_information_iterator =
         boundary_cells_for_floating_walls.begin();
       fw_boundary_cells_information_iterator !=
       boundary_cells_for_floating_walls.end();
       ++fw_boundary_cells_information_iterator)
    {
      auto floating_wall_id = fw_boundary_cells_information_iterator->first;

      // Checking simulation time for temporary floating walls
      if (simulation_time >=
            floating_wall_properties.time_start[floating_wall_id] &&
          simulation_time <=
            floating_wall_properties.time_end[floating_wall_id])
        {
          auto boundary_cells_content =
            fw_boundary_cells_information_iterator->second;

          for (auto cell = boundary_cells_content.begin();
               cell != boundary_cells_content.end();
               ++cell)
            {
              // Finding particles located in the corresponding cell
              typename Particles::ParticleHandler<dim>::particle_iterator_range
                particles_in_cell = particle_handler.particles_in_cell(*cell);

              const bool particles_exist_in_main_cell =
                !particles_in_cell.empty();

              // If the main cell is not empty
              if (particles_exist_in_main_cell)
                {
                  for (typename Particles::ParticleHandler<
                         dim>::particle_iterator_range::iterator
                         particle_in_cell_iterator = particles_in_cell.begin();
                       particle_in_cell_iterator != particles_in_cell.end();
                       ++particle_in_cell_iterator)
                    {
                      store_candidates<dim>(particle_in_cell_iterator,
                                            floating_wall_id,
                                            particle_floating_wall_candidates);
                    }
                }
            }
        }
    }
}

template <int dim>
void
particle_solid_surfaces_contact_search(
  const typename DEM::dem_data_structures<
    dim>::background_cell_candidates_for_each_triangles_of_each_solid_surface &
    filtered_background_cell_candidates_for_each_triangles_of_each_solid_surface,
  const Particles::ParticleHandler<dim> &particle_handler,
  typename DEM::dem_data_structures<
    dim>::background_cell_candidates_for_each_triangles_of_each_solid_surface
    &triangle_background_cell_candidates)
{
  // One vector of candidates per solid surface. The candidates of different
  // solid surfaces are never mixed, so two triangles of different solid
  // surfaces can share the same cell index.
  triangle_background_cell_candidates.resize(
    filtered_background_cell_candidates_for_each_triangles_of_each_solid_surface
      .size());

  for (
    unsigned int solid_index = 0;
    solid_index <
    filtered_background_cell_candidates_for_each_triangles_of_each_solid_surface
      .size();
    ++solid_index)
    {
      const auto &triangle_background_cell_pairs =
        filtered_background_cell_candidates_for_each_triangles_of_each_solid_surface
          [solid_index];
      auto &solid_triangle_background_cell_candidates =
        triangle_background_cell_candidates[solid_index];

      // One pair per triangle, in the same order as the pairs found after the
      // mapping. The pairs are kept from one broad search to the next, so the
      // vectors of background cells are only cleared and keep their memory.
      solid_triangle_background_cell_candidates.resize(
        triangle_background_cell_pairs.size());

      for (unsigned int pair_index = 0;
           pair_index < triangle_background_cell_pairs.size();
           ++pair_index)
        {
          const auto &[triangle, background_cells] =
            triangle_background_cell_pairs[pair_index];
          auto &[candidate_triangle, candidate_background_cells] =
            solid_triangle_background_cell_candidates[pair_index];

          candidate_triangle = triangle;
          candidate_background_cells.clear();

          // Keep the background cells that hold at least one particle. An
          // empty background cell holds no candidate. The particles are sorted
          // into the background cells only before the broad search, so this
          // cell stays empty until the next broad search.
          for (const auto &background_cell : background_cells)
            {
              if (particle_handler.particles_in_cell(background_cell).empty())
                continue;

              candidate_background_cells.push_back(background_cell);
            }
        }
    }
}

template <int dim, typename PropertiesIndex>
void
find_particle_wall_contact_pairs(
  const std::map<int, boundary_cells_info_struct<dim>>
                                        &boundary_cells_information,
  const Particles::ParticleHandler<dim> &particle_handler,
  typename DEM::dem_data_structures<dim>::particle_wall_candidates
    &particle_wall_contact_candidates,
  const AdaptiveSparseContacts<dim, PropertiesIndex> &sparse_contacts_object)
{
  // Clearing particle_wall_contact_candidates (output of this function)
  particle_wall_contact_candidates.clear();

  // Iterating over the boundary_cells_information, which is the output of
  // the find_boundary_cells_information find_boundary_cells_information class.
  // This map contains all the required information of the system boundary
  // cells and faces. In this loop we find the particles located in each of
  // these boundary cells
  for (auto boundary_cells_information_iterator =
         boundary_cells_information.begin();
       boundary_cells_information_iterator != boundary_cells_information.end();
       ++boundary_cells_information_iterator)
    {
      auto boundary_cells_content = boundary_cells_information_iterator->second;
      auto cell                   = boundary_cells_content.cell;

      // If main cell has status other than mobile, skip to next cell
      // No needs to check if the main cell has any particle after this
      // step since mobile cells have particles
      unsigned int main_cell_mobility_status =
        sparse_contacts_object.check_cell_mobility(cell);
      if (main_cell_mobility_status !=
          AdaptiveSparseContacts<dim, PropertiesIndex>::mobile)
        continue;

      // Finding particles located in the corresponding cell
      typename Particles::ParticleHandler<dim>::particle_iterator_range
        particles_in_cell = particle_handler.particles_in_cell(cell);

      for (typename Particles::ParticleHandler<
             dim>::particle_iterator_range::iterator particle_in_cell_iterator =
             particles_in_cell.begin();
           particle_in_cell_iterator != particles_in_cell.end();
           ++particle_in_cell_iterator)
        {
          // Store particles candidate to wall with boundary cell info
          store_candidates(particle_in_cell_iterator,
                           boundary_cells_content,
                           particle_wall_contact_candidates);
        }
    }
}

template <int dim, typename PropertiesIndex>
void
find_particle_floating_wall_contact_pairs(
  const std::unordered_map<
    types::global_dof_index,
    std::set<typename Triangulation<dim>::active_cell_iterator>>
                                        &boundary_cells_for_floating_walls,
  const Particles::ParticleHandler<dim> &particle_handler,
  const Parameters::Lagrangian::FloatingWalls<dim> &floating_wall_properties,
  const double                                      simulation_time,
  typename DEM::dem_data_structures<dim>::particle_floating_wall_candidates
    &particle_floating_wall_candidates,
  const AdaptiveSparseContacts<dim, PropertiesIndex> &sparse_contacts_object)
{
  // Clearing particle_floating_wall_candidates(output of this function)
  particle_floating_wall_candidates.clear();

  // Iterating over the boundary_cells_for_floating_walls, which is the output
  // of the find_boundary_cells_for_floating_walls function in
  // find_boundary_cells_information class. This unordered_map contains all the
  // boundary cells of floating walls. In this loop
  // we find the particles located in boundary cells of floating
  // walls
  for (auto fw_boundary_cells_information_iterator =
         boundary_cells_for_floating_walls.begin();
       fw_boundary_cells_information_iterator !=
       boundary_cells_for_floating_walls.end();
       ++fw_boundary_cells_information_iterator)
    {
      auto floating_wall_id = fw_boundary_cells_information_iterator->first;

      // Checking simulation time for temporary floating walls
      if (simulation_time >=
            floating_wall_properties.time_start[floating_wall_id] &&
          simulation_time <=
            floating_wall_properties.time_end[floating_wall_id])
        {
          auto boundary_cells_content =
            fw_boundary_cells_information_iterator->second;

          for (auto cell = boundary_cells_content.begin();
               cell != boundary_cells_content.end();
               ++cell)
            {
              // If main cell has status other than mobile, skip to next cell
              // No needs to check if the main cell has any particle after this
              // step since mobile cells have particles
              unsigned int main_cell_mobility_status =
                sparse_contacts_object.check_cell_mobility(*cell);
              if (main_cell_mobility_status !=
                  AdaptiveSparseContacts<dim, PropertiesIndex>::mobile)
                continue;

              // Finding particles located in the corresponding cell
              typename Particles::ParticleHandler<dim>::particle_iterator_range
                particles_in_cell = particle_handler.particles_in_cell(*cell);

              for (typename Particles::ParticleHandler<
                     dim>::particle_iterator_range::iterator
                     particle_in_cell_iterator = particles_in_cell.begin();
                   particle_in_cell_iterator != particles_in_cell.end();
                   ++particle_in_cell_iterator)
                {
                  store_candidates<dim>(particle_in_cell_iterator,
                                        floating_wall_id,
                                        particle_floating_wall_candidates);
                }
            }
        }
    }
}

template <int dim, typename PropertiesIndex>
void
particle_solid_surfaces_contact_search(
  const typename DEM::dem_data_structures<
    dim>::background_cell_candidates_for_each_triangles_of_each_solid_surface &
    filtered_background_cell_candidates_for_each_triangles_of_each_solid_surface,
  const Particles::ParticleHandler<dim> &particle_handler,
  typename DEM::dem_data_structures<
    dim>::background_cell_candidates_for_each_triangles_of_each_solid_surface
    &triangle_background_cell_candidates,
  const AdaptiveSparseContacts<dim, PropertiesIndex> &sparse_contacts_object)
{
  // One vector of candidates per solid surface, as in the overload without
  // adaptive sparse contacts
  triangle_background_cell_candidates.resize(
    filtered_background_cell_candidates_for_each_triangles_of_each_solid_surface
      .size());

  for (
    unsigned int solid_index = 0;
    solid_index <
    filtered_background_cell_candidates_for_each_triangles_of_each_solid_surface
      .size();
    ++solid_index)
    {
      const auto &triangle_background_cell_pairs =
        filtered_background_cell_candidates_for_each_triangles_of_each_solid_surface
          [solid_index];
      auto &solid_triangle_background_cell_candidates =
        triangle_background_cell_candidates[solid_index];

      // One pair per triangle, as in the overload without adaptive sparse
      // contacts
      solid_triangle_background_cell_candidates.resize(
        triangle_background_cell_pairs.size());

      for (unsigned int pair_index = 0;
           pair_index < triangle_background_cell_pairs.size();
           ++pair_index)
        {
          const auto &[triangle, background_cells] =
            triangle_background_cell_pairs[pair_index];
          auto &[candidate_triangle, candidate_background_cells] =
            solid_triangle_background_cell_candidates[pair_index];

          candidate_triangle = triangle;
          candidate_background_cells.clear();

          // Keep the background cells that are mobile and hold at least one
          // particle
          for (const auto &background_cell : background_cells)
            {
              // The particles of a background cell that is not mobile are not
              // candidates
              if (sparse_contacts_object.check_cell_mobility(background_cell) !=
                  AdaptiveSparseContacts<dim, PropertiesIndex>::mobile)
                continue;

              // An empty background cell holds no candidate
              if (particle_handler.particles_in_cell(background_cell).empty())
                continue;

              candidate_background_cells.push_back(background_cell);
            }
        }
    }
}

template <int dim>
void
store_candidates(
  const typename Particles::ParticleHandler<
    dim>::particle_iterator_range::iterator &particle_iterator,
  const DEM::global_face_id                 &floating_wall_id,
  typename DEM::dem_data_structures<dim>::particle_floating_wall_candidates
    &contact_pair_candidates)
{
  // Find the contact candidate container of the particle
  const types::particle_index particle_id = particle_iterator->get_id();
  auto candidates_container_it = contact_pair_candidates.find(particle_id);

  // Reserve arbitrary vector capacity and store if the particle does not have
  // contact candidate yet
  if (candidates_container_it == contact_pair_candidates.end())
    {
      auto pair_it_bool = contact_pair_candidates.emplace(
        particle_id,
        std::unordered_map<DEM::global_face_id,
                           Particles::ParticleIterator<dim>>());

      candidates_container_it = pair_it_bool.first;
    }

  // Store particle ids from the selected particle iterator
  candidates_container_it->second.emplace(floating_wall_id, particle_iterator);
}


// Explicit Instantiation
template void
find_particle_wall_contact_pairs<2>(
  const std::map<int, boundary_cells_info_struct<2>>
                                      &boundary_cells_information,
  const Particles::ParticleHandler<2> &particle_handler,
  DEM::dem_data_structures<2>::particle_wall_candidates
    &particle_wall_contact_candidates);

template void
find_particle_wall_contact_pairs<3>(
  const std::map<int, boundary_cells_info_struct<3>>
                                      &boundary_cells_information,
  const Particles::ParticleHandler<3> &particle_handler,
  DEM::dem_data_structures<3>::particle_wall_candidates
    &particle_wall_contact_candidates);

template void
find_particle_wall_contact_pairs<2, DEM::DEMProperties::PropertiesIndex>(
  const std::map<int, boundary_cells_info_struct<2>>
                                      &boundary_cells_information,
  const Particles::ParticleHandler<2> &particle_handler,
  DEM::dem_data_structures<2>::particle_wall_candidates
    &particle_wall_contact_candidates,
  const AdaptiveSparseContacts<2, DEM::DEMProperties::PropertiesIndex>
    &sparse_contacts_object);

template void
find_particle_wall_contact_pairs<3, DEM::DEMProperties::PropertiesIndex>(
  const std::map<int, boundary_cells_info_struct<3>>
                                      &boundary_cells_information,
  const Particles::ParticleHandler<3> &particle_handler,
  DEM::dem_data_structures<3>::particle_wall_candidates
    &particle_wall_contact_candidates,
  const AdaptiveSparseContacts<3, DEM::DEMProperties::PropertiesIndex>
    &sparse_contacts_object);

template void
find_particle_wall_contact_pairs<2, DEM::CFDDEMProperties::PropertiesIndex>(
  const std::map<int, boundary_cells_info_struct<2>>
                                      &boundary_cells_information,
  const Particles::ParticleHandler<2> &particle_handler,
  DEM::dem_data_structures<2>::particle_wall_candidates
    &particle_wall_contact_candidates,
  const AdaptiveSparseContacts<2, DEM::CFDDEMProperties::PropertiesIndex>
    &sparse_contacts_object);

template void
find_particle_wall_contact_pairs<3, DEM::CFDDEMProperties::PropertiesIndex>(
  const std::map<int, boundary_cells_info_struct<3>>
                                      &boundary_cells_information,
  const Particles::ParticleHandler<3> &particle_handler,
  DEM::dem_data_structures<3>::particle_wall_candidates
    &particle_wall_contact_candidates,
  const AdaptiveSparseContacts<3, DEM::CFDDEMProperties::PropertiesIndex>
    &sparse_contacts_object);

template void
find_particle_wall_contact_pairs<2, DEM::DEMMPProperties::PropertiesIndex>(
  const std::map<int, boundary_cells_info_struct<2>>
                                      &boundary_cells_information,
  const Particles::ParticleHandler<2> &particle_handler,
  DEM::dem_data_structures<2>::particle_wall_candidates
    &particle_wall_contact_candidates,
  const AdaptiveSparseContacts<2, DEM::DEMMPProperties::PropertiesIndex>
    &sparse_contacts_object);

template void
find_particle_wall_contact_pairs<2, DEM::CFDDEMMPProperties::PropertiesIndex>(
  const std::map<int, boundary_cells_info_struct<2>>
                                      &boundary_cells_information,
  const Particles::ParticleHandler<2> &particle_handler,
  DEM::dem_data_structures<2>::particle_wall_candidates
    &particle_wall_contact_candidates,
  const AdaptiveSparseContacts<2, DEM::CFDDEMMPProperties::PropertiesIndex>
    &sparse_contacts_object);

template void
find_particle_wall_contact_pairs<3, DEM::DEMMPProperties::PropertiesIndex>(
  const std::map<int, boundary_cells_info_struct<3>>
                                      &boundary_cells_information,
  const Particles::ParticleHandler<3> &particle_handler,
  DEM::dem_data_structures<3>::particle_wall_candidates
    &particle_wall_contact_candidates,
  const AdaptiveSparseContacts<3, DEM::DEMMPProperties::PropertiesIndex>
    &sparse_contacts_object);

template void
find_particle_wall_contact_pairs<3, DEM::CFDDEMMPProperties::PropertiesIndex>(
  const std::map<int, boundary_cells_info_struct<3>>
                                      &boundary_cells_information,
  const Particles::ParticleHandler<3> &particle_handler,
  DEM::dem_data_structures<3>::particle_wall_candidates
    &particle_wall_contact_candidates,
  const AdaptiveSparseContacts<3, DEM::CFDDEMMPProperties::PropertiesIndex>
    &sparse_contacts_object);

template void
find_particle_floating_wall_contact_pairs<2>(
  const std::unordered_map<
    types::global_dof_index,
    std::set<typename Triangulation<2>::active_cell_iterator>>
                                      &boundary_cells_for_floating_walls,
  const Particles::ParticleHandler<2> &particle_handler,
  const Parameters::Lagrangian::FloatingWalls<2> &floating_wall_properties,
  const double                                    simulation_time,
  DEM::dem_data_structures<2>::particle_floating_wall_candidates
    &particle_floating_wall_candidates);

template void
find_particle_floating_wall_contact_pairs<3>(
  const std::unordered_map<
    types::global_dof_index,
    std::set<typename Triangulation<3>::active_cell_iterator>>
                                      &boundary_cells_for_floating_walls,
  const Particles::ParticleHandler<3> &particle_handler,
  const Parameters::Lagrangian::FloatingWalls<3> &floating_wall_properties,
  const double                                    simulation_time,
  DEM::dem_data_structures<3>::particle_floating_wall_candidates
    &particle_floating_wall_candidates);

template void
find_particle_floating_wall_contact_pairs<2,
                                          DEM::DEMProperties::PropertiesIndex>(
  const std::unordered_map<
    types::global_dof_index,
    std::set<typename Triangulation<2>::active_cell_iterator>>
                                      &boundary_cells_for_floating_walls,
  const Particles::ParticleHandler<2> &particle_handler,
  const Parameters::Lagrangian::FloatingWalls<2> &floating_wall_properties,
  const double                                    simulation_time,
  DEM::dem_data_structures<2>::particle_floating_wall_candidates
    &particle_floating_wall_candidates,
  const AdaptiveSparseContacts<2, DEM::DEMProperties::PropertiesIndex>
    &sparse_contacts_object);

template void
find_particle_floating_wall_contact_pairs<3,
                                          DEM::DEMProperties::PropertiesIndex>(
  const std::unordered_map<
    types::global_dof_index,
    std::set<typename Triangulation<3>::active_cell_iterator>>
                                      &boundary_cells_for_floating_walls,
  const Particles::ParticleHandler<3> &particle_handler,
  const Parameters::Lagrangian::FloatingWalls<3> &floating_wall_properties,
  const double                                    simulation_time,
  DEM::dem_data_structures<3>::particle_floating_wall_candidates
    &particle_floating_wall_candidates,
  const AdaptiveSparseContacts<3, DEM::DEMProperties::PropertiesIndex>
    &sparse_contacts_object);

template void
find_particle_floating_wall_contact_pairs<
  2,
  DEM::CFDDEMProperties::PropertiesIndex>(
  const std::unordered_map<
    types::global_dof_index,
    std::set<typename Triangulation<2>::active_cell_iterator>>
                                      &boundary_cells_for_floating_walls,
  const Particles::ParticleHandler<2> &particle_handler,
  const Parameters::Lagrangian::FloatingWalls<2> &floating_wall_properties,
  const double                                    simulation_time,
  DEM::dem_data_structures<2>::particle_floating_wall_candidates
    &particle_floating_wall_candidates,
  const AdaptiveSparseContacts<2, DEM::CFDDEMProperties::PropertiesIndex>
    &sparse_contacts_object);

template void
find_particle_floating_wall_contact_pairs<
  3,
  DEM::CFDDEMProperties::PropertiesIndex>(
  const std::unordered_map<
    types::global_dof_index,
    std::set<typename Triangulation<3>::active_cell_iterator>>
                                      &boundary_cells_for_floating_walls,
  const Particles::ParticleHandler<3> &particle_handler,
  const Parameters::Lagrangian::FloatingWalls<3> &floating_wall_properties,
  const double                                    simulation_time,
  DEM::dem_data_structures<3>::particle_floating_wall_candidates
    &particle_floating_wall_candidates,
  const AdaptiveSparseContacts<3, DEM::CFDDEMProperties::PropertiesIndex>
    &sparse_contacts_object);

template void
find_particle_floating_wall_contact_pairs<
  2,
  DEM::DEMMPProperties::PropertiesIndex>(
  const std::unordered_map<
    types::global_dof_index,
    std::set<typename Triangulation<2>::active_cell_iterator>>
                                      &boundary_cells_for_floating_walls,
  const Particles::ParticleHandler<2> &particle_handler,
  const Parameters::Lagrangian::FloatingWalls<2> &floating_wall_properties,
  const double                                    simulation_time,
  DEM::dem_data_structures<2>::particle_floating_wall_candidates
    &particle_floating_wall_candidates,
  const AdaptiveSparseContacts<2, DEM::DEMMPProperties::PropertiesIndex>
    &sparse_contacts_object);

template void
find_particle_floating_wall_contact_pairs<
  2,
  DEM::CFDDEMMPProperties::PropertiesIndex>(
  const std::unordered_map<
    types::global_dof_index,
    std::set<typename Triangulation<2>::active_cell_iterator>>
                                      &boundary_cells_for_floating_walls,
  const Particles::ParticleHandler<2> &particle_handler,
  const Parameters::Lagrangian::FloatingWalls<2> &floating_wall_properties,
  const double                                    simulation_time,
  DEM::dem_data_structures<2>::particle_floating_wall_candidates
    &particle_floating_wall_candidates,
  const AdaptiveSparseContacts<2, DEM::CFDDEMMPProperties::PropertiesIndex>
    &sparse_contacts_object);

template void
find_particle_floating_wall_contact_pairs<
  3,
  DEM::DEMMPProperties::PropertiesIndex>(
  const std::unordered_map<
    types::global_dof_index,
    std::set<typename Triangulation<3>::active_cell_iterator>>
                                      &boundary_cells_for_floating_walls,
  const Particles::ParticleHandler<3> &particle_handler,
  const Parameters::Lagrangian::FloatingWalls<3> &floating_wall_properties,
  const double                                    simulation_time,
  DEM::dem_data_structures<3>::particle_floating_wall_candidates
    &particle_floating_wall_candidates,
  const AdaptiveSparseContacts<3, DEM::DEMMPProperties::PropertiesIndex>
    &sparse_contacts_object);

template void
find_particle_floating_wall_contact_pairs<
  3,
  DEM::CFDDEMMPProperties::PropertiesIndex>(
  const std::unordered_map<
    types::global_dof_index,
    std::set<typename Triangulation<3>::active_cell_iterator>>
                                      &boundary_cells_for_floating_walls,
  const Particles::ParticleHandler<3> &particle_handler,
  const Parameters::Lagrangian::FloatingWalls<3> &floating_wall_properties,
  const double                                    simulation_time,
  DEM::dem_data_structures<3>::particle_floating_wall_candidates
    &particle_floating_wall_candidates,
  const AdaptiveSparseContacts<3, DEM::CFDDEMMPProperties::PropertiesIndex>
    &sparse_contacts_object);

template void
particle_solid_surfaces_contact_search<2>(
  const DEM::dem_data_structures<
    2>::background_cell_candidates_for_each_triangles_of_each_solid_surface &
    filtered_background_cell_candidates_for_each_triangles_of_each_solid_surface,
  const Particles::ParticleHandler<2> &particle_handler,
  DEM::dem_data_structures<
    2>::background_cell_candidates_for_each_triangles_of_each_solid_surface
    &triangle_background_cell_candidates);

template void
particle_solid_surfaces_contact_search<3>(
  const DEM::dem_data_structures<
    3>::background_cell_candidates_for_each_triangles_of_each_solid_surface &
    filtered_background_cell_candidates_for_each_triangles_of_each_solid_surface,
  const Particles::ParticleHandler<3> &particle_handler,
  DEM::dem_data_structures<
    3>::background_cell_candidates_for_each_triangles_of_each_solid_surface
    &triangle_background_cell_candidates);

template void
particle_solid_surfaces_contact_search<2, DEM::DEMProperties::PropertiesIndex>(
  const DEM::dem_data_structures<
    2>::background_cell_candidates_for_each_triangles_of_each_solid_surface &
    filtered_background_cell_candidates_for_each_triangles_of_each_solid_surface,
  const Particles::ParticleHandler<2> &particle_handler,
  DEM::dem_data_structures<
    2>::background_cell_candidates_for_each_triangles_of_each_solid_surface
    &triangle_background_cell_candidates,
  const AdaptiveSparseContacts<2, DEM::DEMProperties::PropertiesIndex>
    &sparse_contacts_object);

template void
particle_solid_surfaces_contact_search<3, DEM::DEMProperties::PropertiesIndex>(
  const DEM::dem_data_structures<
    3>::background_cell_candidates_for_each_triangles_of_each_solid_surface &
    filtered_background_cell_candidates_for_each_triangles_of_each_solid_surface,
  const Particles::ParticleHandler<3> &particle_handler,
  DEM::dem_data_structures<
    3>::background_cell_candidates_for_each_triangles_of_each_solid_surface
    &triangle_background_cell_candidates,
  const AdaptiveSparseContacts<3, DEM::DEMProperties::PropertiesIndex>
    &sparse_contacts_object);

template void
particle_solid_surfaces_contact_search<2,
                                       DEM::CFDDEMProperties::PropertiesIndex>(
  const DEM::dem_data_structures<
    2>::background_cell_candidates_for_each_triangles_of_each_solid_surface &
    filtered_background_cell_candidates_for_each_triangles_of_each_solid_surface,
  const Particles::ParticleHandler<2> &particle_handler,
  DEM::dem_data_structures<
    2>::background_cell_candidates_for_each_triangles_of_each_solid_surface
    &triangle_background_cell_candidates,
  const AdaptiveSparseContacts<2, DEM::CFDDEMProperties::PropertiesIndex>
    &sparse_contacts_object);

template void
particle_solid_surfaces_contact_search<3,
                                       DEM::CFDDEMProperties::PropertiesIndex>(
  const DEM::dem_data_structures<
    3>::background_cell_candidates_for_each_triangles_of_each_solid_surface &
    filtered_background_cell_candidates_for_each_triangles_of_each_solid_surface,
  const Particles::ParticleHandler<3> &particle_handler,
  DEM::dem_data_structures<
    3>::background_cell_candidates_for_each_triangles_of_each_solid_surface
    &triangle_background_cell_candidates,
  const AdaptiveSparseContacts<3, DEM::CFDDEMProperties::PropertiesIndex>
    &sparse_contacts_object);

template void
particle_solid_surfaces_contact_search<2,
                                       DEM::DEMMPProperties::PropertiesIndex>(
  const DEM::dem_data_structures<
    2>::background_cell_candidates_for_each_triangles_of_each_solid_surface &
    filtered_background_cell_candidates_for_each_triangles_of_each_solid_surface,
  const Particles::ParticleHandler<2> &particle_handler,
  DEM::dem_data_structures<
    2>::background_cell_candidates_for_each_triangles_of_each_solid_surface
    &triangle_background_cell_candidates,
  const AdaptiveSparseContacts<2, DEM::DEMMPProperties::PropertiesIndex>
    &sparse_contacts_object);

template void
particle_solid_surfaces_contact_search<
  2,
  DEM::CFDDEMMPProperties::PropertiesIndex>(
  const DEM::dem_data_structures<
    2>::background_cell_candidates_for_each_triangles_of_each_solid_surface &
    filtered_background_cell_candidates_for_each_triangles_of_each_solid_surface,
  const Particles::ParticleHandler<2> &particle_handler,
  DEM::dem_data_structures<
    2>::background_cell_candidates_for_each_triangles_of_each_solid_surface
    &triangle_background_cell_candidates,
  const AdaptiveSparseContacts<2, DEM::CFDDEMMPProperties::PropertiesIndex>
    &sparse_contacts_object);

template void
particle_solid_surfaces_contact_search<3,
                                       DEM::DEMMPProperties::PropertiesIndex>(
  const DEM::dem_data_structures<
    3>::background_cell_candidates_for_each_triangles_of_each_solid_surface &
    filtered_background_cell_candidates_for_each_triangles_of_each_solid_surface,
  const Particles::ParticleHandler<3> &particle_handler,
  DEM::dem_data_structures<
    3>::background_cell_candidates_for_each_triangles_of_each_solid_surface
    &triangle_background_cell_candidates,
  const AdaptiveSparseContacts<3, DEM::DEMMPProperties::PropertiesIndex>
    &sparse_contacts_object);

template void
particle_solid_surfaces_contact_search<
  3,
  DEM::CFDDEMMPProperties::PropertiesIndex>(
  const DEM::dem_data_structures<
    3>::background_cell_candidates_for_each_triangles_of_each_solid_surface &
    filtered_background_cell_candidates_for_each_triangles_of_each_solid_surface,
  const Particles::ParticleHandler<3> &particle_handler,
  DEM::dem_data_structures<
    3>::background_cell_candidates_for_each_triangles_of_each_solid_surface
    &triangle_background_cell_candidates,
  const AdaptiveSparseContacts<3, DEM::CFDDEMMPProperties::PropertiesIndex>
    &sparse_contacts_object);

template void
find_triangle_background_cell_candidates<2>(
  const DEM::dem_data_structures<
    2>::solid_surfaces_triangles_to_their_background_cells::value_type
    &mapped_triangles,
  const DEM::dem_data_structures<2>::cells_total_neighbor_list
    &cells_total_neighbor_list,
  DEM::dem_data_structures<2>::triangle_background_cell_candidates
    &triangle_background_cell_pairs);

template void
find_triangle_background_cell_candidates<3>(
  const DEM::dem_data_structures<
    3>::solid_surfaces_triangles_to_their_background_cells::value_type
    &mapped_triangles,
  const DEM::dem_data_structures<3>::cells_total_neighbor_list
    &cells_total_neighbor_list,
  DEM::dem_data_structures<3>::triangle_background_cell_candidates
    &triangle_background_cell_pairs);
