// SPDX-FileCopyrightText: Copyright (c) 2020-2022, 2024, 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/dem_properties.h>
#include <core/lethe_grid_tools.h>
#include <core/tensors_and_points_dimension_manipulation.h>

#include <dem/contact_info.h>
#include <dem/particle_wall_fine_search.h>

#include <deal.II/particles/particle_handler.h>

#include <utility>
#include <vector>

using namespace dealii;
using namespace DEM;

template <int dim>
void
particle_wall_fine_search(
  const typename dem_data_structures<dim>::particle_wall_candidates
    &particle_wall_contact_pair_candidates,
  typename dem_data_structures<dim>::particle_wall_in_contact
    &particle_wall_pairs_in_contact)
{
  // Iterating over contact candidates from broad search and adding the pairs to
  // the particle_wall_pairs_in_contact
  for (auto const &[particle_id, particle_pair_candidates] :
       particle_wall_contact_pair_candidates)
    {
      if (!particle_pair_candidates.empty())
        {
          for (auto const &[face_id, particle_pair_candidate_content] :
               particle_pair_candidates)
            {
              auto particle = std::get<0>(particle_pair_candidate_content);

              // Normal vector of the boundary and a point on the boudary are
              // defined as local parameters
              auto normal_vector = std::get<1>(particle_pair_candidate_content);
              Point<dim> point_on_boundary =
                std::get<2>(particle_pair_candidate_content);

              Tensor<1, 3> normal_vector_3d;
              if constexpr (dim == 3)
                normal_vector_3d = normal_vector;

              if constexpr (dim == 2)
                normal_vector_3d = tensor_nd_to_3d(normal_vector);

              Point<3> point_on_boundary_3d;
              if constexpr (dim == 3)
                point_on_boundary_3d = point_on_boundary;

              if constexpr (dim == 2)
                point_on_boundary_3d = point_nd_to_3d(point_on_boundary);

              particle_wall_pairs_in_contact[particle_id].emplace(
                face_id,
                particle_wall_contact_info<dim>{
                  particle,
                  normal_vector_3d,
                  point_on_boundary_3d,
                  std::get<3>(particle_pair_candidate_content),
                  Tensor<1, 3>(),
                  Tensor<1, 3>()});
              // std::get<3> contains the boundary id
            }
        }
    }
}

template <int dim>
void
particle_floating_wall_fine_search(
  const typename dem_data_structures<dim>::particle_floating_wall_candidates
    &particle_floating_wall_candidates,
  const Parameters::Lagrangian::FloatingWalls<dim> &floating_wall_properties,
  const double                                      simulation_time,
  typename dem_data_structures<dim>::particle_wall_in_contact
    &particle_floating_wall_pairs_in_contact)
{
  // Reading floating wall properties
  std::vector<Point<dim>> point_on_wall =
    floating_wall_properties.points_on_walls;
  std::vector<Tensor<1, dim>> wall_normal_vector =
    floating_wall_properties.floating_walls_normal_vectors;

  // Iterating over contact candidates from broad search and adding the pairs to
  // the particle_floating_wall_pairs_in_contact
  for (auto const &[particle_id, particle_pair_candidates] :
       particle_floating_wall_candidates)
    {
      if (!particle_pair_candidates.empty())
        {
          for (auto particle_pair_candidate_iterator =
                 particle_pair_candidates.begin();
               particle_pair_candidate_iterator !=
               particle_pair_candidates.end();
               ++particle_pair_candidate_iterator)
            {
              // Getting the floating wall id once to improve efficiency
              auto floating_wall_id = particle_pair_candidate_iterator->first;

              // Checking simulation time for temporary floating walls
              if (simulation_time >=
                    floating_wall_properties.time_start[floating_wall_id] &&
                  simulation_time <=
                    floating_wall_properties.time_end[floating_wall_id])
                {
                  // Reading particle, normal vector and point on wall once to
                  // improve efficiency
                  auto particle = particle_pair_candidate_iterator->second;
                  Tensor<1, dim> normal_vector =
                    wall_normal_vector[floating_wall_id];
                  Point<dim> point_on_floating_wall =
                    point_on_wall[floating_wall_id];

                  Point<3> point_on_floating_wall_3d;
                  if constexpr (dim == 3)
                    point_on_floating_wall_3d = point_on_floating_wall;

                  if constexpr (dim == 2)
                    point_on_floating_wall_3d =
                      point_nd_to_3d(point_on_floating_wall);

                  // Check to see on which side of the wall the particle is
                  // located:

                  // Finding connecting vector from defined point on the
                  // boundary wall to the particle location
                  Tensor<1, dim> connecting_vector =
                    particle->get_location() - point_on_floating_wall;
                  int inner_product_sign =
                    boost::math::sign(connecting_vector * normal_vector);

                  // If the cell is located on the opposite side of the defined
                  // normal vector, the normal vector of the cell should be
                  // reversed
                  if (inner_product_sign < 0)
                    {
                      normal_vector = -1 * normal_vector;
                    }

                  Tensor<1, 3> normal_vector_3d;
                  if constexpr (dim == 3)
                    normal_vector_3d = normal_vector;

                  if constexpr (dim == 2)
                    normal_vector_3d = tensor_nd_to_3d(normal_vector);

                  // The boundary ID of floating walls is set to 100, it should
                  // be modified after adding motion of floating walls
                  particle_floating_wall_pairs_in_contact[particle_id].emplace(
                    floating_wall_id,
                    particle_wall_contact_info<dim>{particle,
                                                    normal_vector_3d,
                                                    point_on_floating_wall_3d,
                                                    100,
                                                    Tensor<1, 3>(),
                                                    Tensor<1, 3>()});
                }
            }
        }
    }
}

template <int dim, typename PropertiesIndex>
void
particle_solid_surface_fine_search(
  const typename dem_data_structures<dim>::triangles_to_their_background_cells
                                        &triangle_background_cell_candidates,
  const Particles::ParticleHandler<dim> &particle_handler,
  const double                           distance_threshold,
  typename dem_data_structures<
    dim>::triangle_to_particles_potentially_in_contact
    &triangle_particles_potentially_in_contact_map)
{
  // The map found by the previous fine search holds the contact history
  // between the triangles and the particles. That same map is moved into
  // previous_triangle_particle_potentially_in_contact_map, and
  // triangle_particles_potentially_in_contact_map is filled again from the
  // candidates of the broad search. A contact candidate found again gets back
  // its contact history. The previous contact candidates of a triangle are
  // freed once its new ones are stored.
  typename dem_data_structures<
    dim>::triangle_to_particles_potentially_in_contact
    previous_triangle_particle_potentially_in_contact_map =
      std::exchange(triangle_particles_potentially_in_contact_map, {});

  // Vertices of the current triangle. It is declared outside of the loop to
  // reuse its memory.
  std::vector<Point<dim>> triangle_vertices(3);

  // Loop on the triangles and their background cell candidates
  for (const auto &[triangle_cell, candidate_background_cells] :
       triangle_background_cell_candidates)
    {
      // If the triangle does not have a background cell candidate, we go to the
      // next triangle.
      if (candidate_background_cells.empty())
        continue;

      // previous_triangle_particle_potentially_in_contact_map and
      // triangle_particles_potentially_in_contact_map are maps keyed by
      // triangle.
      // We try to find the triangle_cell in the previous map. If find
      // returns end(), triangle_cell is not in the previous map, thus no
      // contact info needs to get pass to the new map.
      //
      // find will return end() when the previous fine search found no particle
      // potentially in contact with this triangle. This will happen when no
      // particle in the background cells candidates of this triangle is
      // close enough to the triangle itself.
      const auto previous_triangle_map_iterator =
        previous_triangle_particle_potentially_in_contact_map.find(
          triangle_cell);

      // True if the triangle iterator was inside the previous map.
      const bool triangle_has_previous_contact_candidates =
        previous_triangle_map_iterator !=
        previous_triangle_particle_potentially_in_contact_map.end();

      // Contact candidates of the triangle found by this fine search. It is
      // nullptr until the first particle of the triangle is kept.
      // The map of the triangle is created only then, so that a triangle
      // without any contact candidate has no entry in
      // triangle_particles_potentially_in_contact_map.
      ankerl::unordered_dense::map<types::particle_index,
                                   particle_wall_contact_info<dim>>
        *current_triangle_contact_candidates_map = nullptr;

      // Data of the triangle used to compute its distance to the particles. It
      // is computed once and reused for every particle in the background cell
      // candidates.
      for (unsigned int vertex = 0; vertex < 3; ++vertex)
        triangle_vertices[vertex] = triangle_cell->vertex(vertex);
      const auto triangle_data =
        LetheGridTools::prepare_triangle_projection_data(triangle_vertices);

      // Loop on the background cell candidates
      for (const auto &candidate_cell : candidate_background_cells)
        {
          // Loop on the particles of this background cell candidate, which are
          // the particles that are potentially in contact with the triangle.
          const auto particles_in_cell =
            particle_handler.particles_in_cell(candidate_cell);

          // This background cell holds at least one particle: the broad search
          // kept only the non-empty background cells, and the particles have
          // not been sorted into the cells again since.
          for (auto particle = particles_in_cell.begin();
               particle != particles_in_cell.end();
               ++particle)
            {
              // Discard the particle if its gap with the triangle is larger
              // than the threshold, that is, if its center is farther from the
              // triangle than the radius of the particle plus the threshold
              const Point<dim> particle_location = particle->get_location();
              const double     largest_distance =
                0.5 * particle->get_properties()[PropertiesIndex::dp] +
                distance_threshold;

              // Most candidates are far from the plane of the triangle, which
              // is closer to them than the triangle itself. The projection
              // returns right away, with is_close_to_plane set to false, if the
              // particle is farther than largest_distance from the plane.
              // Otherwise, it gives the point of the triangle closest to the
              // particle.
              const auto [is_close_to_plane,
                          projection_point,
                          normal_vector,
                          contact_indicator] =
                LetheGridTools::find_particle_triangle_projection(
                  triangle_data, particle_location, largest_distance);

              if (!is_close_to_plane)
                continue;

              if (point_nd_to_3d(particle_location)
                    .distance(projection_point) >= largest_distance)
                continue;

              // If this is its first kept particle, the current triangle map
              // will be a nullptr, thus we need to create the map.
              if (current_triangle_contact_candidates_map == nullptr)
                current_triangle_contact_candidates_map =
                  &triangle_particles_potentially_in_contact_map[triangle_cell];

              // Get this particle id
              const types::particle_index particle_id = particle->get_id();

              // If this triangle was present in the previous map, we need to
              // keep the previous contact info.
              if (triangle_has_previous_contact_candidates)
                {
                  // Iterator to the contact info stored in the previous
                  // container
                  const auto previous_contact_info_iterator =
                    previous_triangle_map_iterator->second.find(particle_id);

                  // previous_contact_info_iterator could be .end() if the
                  // triangle did not have this particle as a contact candidate
                  // in the previous fine search. Otherwise, we need to keep the
                  // contact info in the next container.
                  if (previous_contact_info_iterator !=
                      previous_triangle_map_iterator->second.end())
                    {
                      particle_wall_contact_info<dim> &contact_info =
                        current_triangle_contact_candidates_map
                          ->emplace(particle_id,
                                    previous_contact_info_iterator->second)
                          .first->second;

                      contact_info.particle = particle;

                      continue;
                    }
                }

              // New contact candidate, without contact history
              current_triangle_contact_candidates_map->emplace(
                particle_id,
                particle_wall_contact_info<dim>{particle,
                                                Tensor<1, 3>(),
                                                Point<3>(),
                                                0,
                                                Tensor<1, 3>(),
                                                Tensor<1, 3>()});
            }
        }

      // The previous contact candidates of the triangle are no longer needed.
      // Freeing them now keeps the previous and the new contact candidates
      // from both being stored in full. Assigning an empty map releases the
      // memory; clear() keeps it.
      if (triangle_has_previous_contact_candidates)
        previous_triangle_map_iterator->second =
          ankerl::unordered_dense::map<types::particle_index,
                                       particle_wall_contact_info<dim>>();
    }
}

template void
particle_wall_fine_search<2>(
  const typename dem_data_structures<2>::particle_wall_candidates
    &particle_wall_contact_pair_candidates,
  typename dem_data_structures<2>::particle_wall_in_contact
    &particle_wall_pairs_in_contact);

template void
particle_wall_fine_search<3>(
  const typename dem_data_structures<3>::particle_wall_candidates
    &particle_wall_contact_pair_candidates,
  typename dem_data_structures<3>::particle_wall_in_contact
    &particle_wall_pairs_in_contact);

template void
particle_floating_wall_fine_search<2>(
  const typename dem_data_structures<2>::particle_floating_wall_candidates
    &particle_floating_wall_candidates,
  const Parameters::Lagrangian::FloatingWalls<2> &floating_wall_properties,
  const double                                    simulation_time,
  typename dem_data_structures<2>::particle_wall_in_contact
    &particle_floating_wall_pairs_in_contact);

template void
particle_floating_wall_fine_search<3>(
  const typename dem_data_structures<3>::particle_floating_wall_candidates
    &particle_floating_wall_candidates,
  const Parameters::Lagrangian::FloatingWalls<3> &floating_wall_properties,
  const double                                    simulation_time,
  typename dem_data_structures<3>::particle_wall_in_contact
    &particle_floating_wall_pairs_in_contact);

template void
particle_solid_surface_fine_search<2, DEM::DEMProperties::PropertiesIndex>(
  const dem_data_structures<2>::triangles_to_their_background_cells
                                      &triangle_background_cell_candidates,
  const Particles::ParticleHandler<2> &particle_handler,
  const double                         distance_threshold,
  dem_data_structures<2>::triangle_to_particles_potentially_in_contact
    &triangle_particles_potentially_in_contact_map);

template void
particle_solid_surface_fine_search<2, DEM::CFDDEMProperties::PropertiesIndex>(
  const dem_data_structures<2>::triangles_to_their_background_cells
                                      &triangle_background_cell_candidates,
  const Particles::ParticleHandler<2> &particle_handler,
  const double                         distance_threshold,
  dem_data_structures<2>::triangle_to_particles_potentially_in_contact
    &triangle_particles_potentially_in_contact_map);

template void
particle_solid_surface_fine_search<2, DEM::DEMMPProperties::PropertiesIndex>(
  const dem_data_structures<2>::triangles_to_their_background_cells
                                      &triangle_background_cell_candidates,
  const Particles::ParticleHandler<2> &particle_handler,
  const double                         distance_threshold,
  dem_data_structures<2>::triangle_to_particles_potentially_in_contact
    &triangle_particles_potentially_in_contact_map);

template void
particle_solid_surface_fine_search<2, DEM::CFDDEMMPProperties::PropertiesIndex>(
  const dem_data_structures<2>::triangles_to_their_background_cells
                                      &triangle_background_cell_candidates,
  const Particles::ParticleHandler<2> &particle_handler,
  const double                         distance_threshold,
  dem_data_structures<2>::triangle_to_particles_potentially_in_contact
    &triangle_particles_potentially_in_contact_map);

template void
particle_solid_surface_fine_search<3, DEM::DEMProperties::PropertiesIndex>(
  const dem_data_structures<3>::triangles_to_their_background_cells
                                      &triangle_background_cell_candidates,
  const Particles::ParticleHandler<3> &particle_handler,
  const double                         distance_threshold,
  dem_data_structures<3>::triangle_to_particles_potentially_in_contact
    &triangle_particles_potentially_in_contact_map);

template void
particle_solid_surface_fine_search<3, DEM::CFDDEMProperties::PropertiesIndex>(
  const dem_data_structures<3>::triangles_to_their_background_cells
                                      &triangle_background_cell_candidates,
  const Particles::ParticleHandler<3> &particle_handler,
  const double                         distance_threshold,
  dem_data_structures<3>::triangle_to_particles_potentially_in_contact
    &triangle_particles_potentially_in_contact_map);

template void
particle_solid_surface_fine_search<3, DEM::DEMMPProperties::PropertiesIndex>(
  const dem_data_structures<3>::triangles_to_their_background_cells
                                      &triangle_background_cell_candidates,
  const Particles::ParticleHandler<3> &particle_handler,
  const double                         distance_threshold,
  dem_data_structures<3>::triangle_to_particles_potentially_in_contact
    &triangle_particles_potentially_in_contact_map);

template void
particle_solid_surface_fine_search<3, DEM::CFDDEMMPProperties::PropertiesIndex>(
  const dem_data_structures<3>::triangles_to_their_background_cells
                                      &triangle_background_cell_candidates,
  const Particles::ParticleHandler<3> &particle_handler,
  const double                         distance_threshold,
  dem_data_structures<3>::triangle_to_particles_potentially_in_contact
    &triangle_particles_potentially_in_contact_map);
