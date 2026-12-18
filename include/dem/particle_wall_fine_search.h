// SPDX-FileCopyrightText: Copyright (c) 2020, 2022, 2024-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_particle_wall_fine_search_h
#define lethe_particle_wall_fine_search_h

#include <dem/data_containers.h>
#include <dem/dem_solver_parameters.h>

#include <deal.II/particles/particle_handler.h>

/**
 * @brief Iterate over the contact candidates from particle-wall broad search
 * (particle_wall_contact_pair_candidates) to add new contact pairs to the
 * particle_wall_pairs_in_contact container.
 *
 * @param particle_wall_contact_pair_candidates The output of particle-wall broad search
 * which shows contact pair candidates
 * @param particle_wall_pairs_in_contact An unordered_map of maps which stores
 * all the particle-wall pairs which are physically in contact, and the
 * contact information in a struct. Note that the size of this unordered map
 * is equal to the number of particles
 */
template <int dim>
void
particle_wall_fine_search(
  const typename DEM::dem_data_structures<dim>::particle_wall_candidates
    &particle_wall_contact_pair_candidates,
  typename DEM::dem_data_structures<dim>::particle_wall_in_contact
    &particle_wall_pairs_in_contact);

/**
 * @brief Iterate over the contact candidates from particle-floating wall broad
 * search (particle_floating_wall_candidates) to add new contact pairs to the
 * particle_floating_wall_pairs_in_contact container.
 *
 * @param particle_floating_wall_contact_candidates The output of particle-floating wall
 * broad search which shows contact pair candidates
 * @param floating_wall_properties Properties of floating walls defined in the
 * parameter handler
 * @param simulation_time Simulation time
 * @param particle_floating_wall_in_contact An unordered_map of maps which stores
 * all the particle-floating wall pairs which are in contact, and
 * the contact information in a struct. Note that the size of this unordered
 * map is equal to the number of particles
 */
template <int dim>
void
particle_floating_wall_fine_search(
  const typename DEM::dem_data_structures<
    dim>::particle_floating_wall_candidates
    &particle_floating_wall_contact_candidates,
  const Parameters::Lagrangian::FloatingWalls<dim> &floating_wall_properties,
  const double                                      simulation_time,
  typename DEM::dem_data_structures<dim>::particle_wall_in_contact
    &particle_floating_wall_in_contact);

/**
 * @brief Find the contact candidates of the triangles of a solid surface and
 * store them in triangle_particles_potentially_in_contact_map. A contact
 * candidate of a triangle is a particle that is potentially in contact with
 * it.
 *
 * The contact candidates of a triangle are the particles that are owned by the
 * background cell candidates of that same triangle and that are not too far
 * from the triangle. Those background cell candidates are given by the broad
 * search. Every contact candidate is stored inside a map specific to the
 * triangle.
 *
 * Once the triangle, or its contact candidates, have move too much, the
 * contact candidates need to be updated. We do this for many reason :
 *  - We do not want to check the overlap with particles that are now far from
 *  the triangle.
 *  - It is possible that a new particle should be considered as a contact
 *  candidate and we do not want to miss a contact.
 *
 * When we update the contact candidates of a triangle, it is possible that
 * some of its current contact candidates are actually in contact with that
 * same triangle. Thus, we need to transfer the contact information
 * (tangential displacement and rolling resistance spring torque, etc.) to the
 * new contact candidate list.
 *
 * @tparam dim An integer that denotes the number of spatial dimensions.
 * @tparam PropertiesIndex Index of the properties used within the
 * ParticleHandler.
 *
 * @param[in] triangle_background_cell_candidates The (triangle, [background
 * cell]) pairs of the solid surface found by the broad search, one per
 * triangle. The particles of the background cells of a pair are the
 * candidates of the triangle of the pair.
 * @param[in] particle_handler Particle handler that gives the particles located
 * in each background cell.
 * @param[in] distance_threshold Largest gap (center_distance >= radius +
 * distance_threshold) between a particle and a triangle for which the particle
 * is kept as a contact candidate of the triangle. It must be larger than the
 * largest gap at which a force is computed, plus the largest distance the
 * particle and the solid surface can travel toward each other before the next
 * fine search.
 * @param[in,out] triangle_particles_potentially_in_contact_map The contact
 * candidates of each triangle of the solid surface and their contact
 * information. The contact candidates of the previous fine search are replaced
 * by those found by this one.
 */
template <int dim, typename PropertiesIndex>
void
particle_solid_surface_fine_search(
  const typename DEM::dem_data_structures<dim>::
    triangles_to_their_background_cells &triangle_background_cell_candidates,
  const Particles::ParticleHandler<dim> &particle_handler,
  const double                           distance_threshold,
  typename DEM::dem_data_structures<
    dim>::triangle_to_particles_potentially_in_contact
    &triangle_particles_potentially_in_contact_map);

#endif
