// SPDX-FileCopyrightText: Copyright (c) 2020-2022, 2024, 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/tensors_and_points_dimension_manipulation.h>

#include <dem/contact_info.h>
#include <dem/particle_wall_fine_search.h>

#include <deal.II/particles/particle_handler.h>

#include <boost/math/special_functions/sign.hpp>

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

template <int dim>
void
particle_solid_surface_fine_search(
  const typename dem_data_structures<dim>::triangle_background_cell_candidates
                                        &triangle_background_cell_candidates,
  const Particles::ParticleHandler<dim> &particle_handler,
  typename dem_data_structures<
    dim>::particle_triangle_cell_from_mesh_potentially_in_contact
    &particle_triangle_pairs)
{
  // The pairs found by the previous fine search hold the contact history of
  // the pairs that are in contact. They are moved out of
  // particle_triangle_pairs, which is then filled again from the candidates of
  // the broad search. A pair found again gets back its contact information.
  // The previous pairs of a triangle are freed once its new pairs are built.
  auto previous_particle_triangle_pairs = std::move(particle_triangle_pairs);

  particle_triangle_pairs.clear();

  // Loop on the triangles and their candidate background cells
  for (const auto &[triangle_cell, candidate_background_cells] :
       triangle_background_cell_candidates)
    {
      // If the triangle does not have candidate, we go to the next triangle.
      if (candidate_background_cells.empty())
        continue;

      // previous_particle_triangle_pairs and particle_triangle_pairs are maps
      // keyed by triangle. A triangle is looked up in them once, here, and not
      // for every particle. The two pointers below keep the result of these
      // lookups: they point to the <particle id, particle-wall info> map of the
      // triangle in each container.

      // Pairs of the triangle found by the previous fine search. It is nullptr
      // if the previous fine search found no pair for this triangle: all its
      // pairs are then new pairs, without contact history.
      const auto previous_triangle =
        previous_particle_triangle_pairs.find(triangle_cell);
      const ankerl::unordered_dense::map<types::particle_index,
                                         particle_wall_contact_info<dim>>
        *const previous_triangle_pairs =
          previous_triangle == previous_particle_triangle_pairs.end() ?
            nullptr :
            &previous_triangle->second;

      // Pairs of the triangle found by this fine search. It is nullptr until
      // the first particle of the triangle is reached. The map of the triangle
      // is created only then, so that a triangle whose background cells hold
      // no particle has no entry in particle_triangle_pairs.
      ankerl::unordered_dense::map<types::particle_index,
                                   particle_wall_contact_info<dim>>
        *current_triangle_pairs = nullptr;

      // Loop on the candidate cells
      for (const auto &candidate_cell : candidate_background_cells)
        {
          // Loop on the particles of that candidate background cell, which are
          // the candidates particles of the triangle
          const auto particles_in_cell =
            particle_handler.particles_in_cell(candidate_cell);

          // Loop on those particles
          for (auto particle = particles_in_cell.begin();
               particle != particles_in_cell.end();
               ++particle)
            {
              // If current_triangle_pairs is still a nullptr, this means that
              // the map associated with this triangle is not created yet. Thus,
              // we create the map.
              if (current_triangle_pairs == nullptr)
                current_triangle_pairs =
                  &particle_triangle_pairs[triangle_cell];

              const types::particle_index particle_id = particle->get_id();

              // A pair found by the previous fine search keeps its contact
              // information. Its particle iterator is updated, since the
              // particles may have been sorted into the background cells again
              // since then. If previous_triangle_pairs is nullptr, the
              // triangle had no pair at the previous fine search, so the pair
              // is new.
              if (previous_triangle_pairs != nullptr)
                {
                  const auto previous_pair =
                    previous_triangle_pairs->find(particle_id);
                  if (previous_pair != previous_triangle_pairs->end())
                    {
                      particle_wall_contact_info<dim> &contact_info =
                        current_triangle_pairs
                          ->emplace(particle_id, previous_pair->second)
                          .first->second;
                      contact_info.particle = particle;
                      continue;
                    }
                }

              // New pair, without contact history
              current_triangle_pairs->emplace(
                particle_id,
                particle_wall_contact_info<dim>{particle,
                                                Tensor<1, 3>(),
                                                Point<3>(),
                                                0,
                                                Tensor<1, 3>(),
                                                Tensor<1, 3>()});
            }
        }

      // The previous pairs of the triangle are no longer needed. Freeing them
      // now keeps the previous and the new pairs from both being stored in
      // full. Assigning an empty map releases the memory; clear() keeps it.
      if (previous_triangle != previous_particle_triangle_pairs.end())
        previous_triangle->second =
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
particle_solid_surface_fine_search<2>(
  const dem_data_structures<2>::triangle_background_cell_candidates
                                      &triangle_background_cell_candidates,
  const Particles::ParticleHandler<2> &particle_handler,
  dem_data_structures<
    2>::particle_triangle_cell_from_mesh_potentially_in_contact
    &particle_triangle_pairs);

template void
particle_solid_surface_fine_search<3>(
  const dem_data_structures<3>::triangle_background_cell_candidates
                                      &triangle_background_cell_candidates,
  const Particles::ParticleHandler<3> &particle_handler,
  dem_data_structures<
    3>::particle_triangle_cell_from_mesh_potentially_in_contact
    &particle_triangle_pairs);
