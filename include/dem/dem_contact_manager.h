// SPDX-FileCopyrightText: Copyright (c) 2022-2027 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_dem_contact_manager_h
#define lethe_dem_contact_manager_h


#include <dem/adaptive_sparse_contacts.h>
#include <dem/data_containers.h>
#include <dem/find_boundary_cells_information.h>
#include <dem/particle_particle_contact_list.h>
#include <dem/particle_wall_broad_search.h>

#include <array>

using namespace DEM;

/**
 * @brief Manage the numerous of contact detection search operations in the DEM.
 *
 * This class mostly calls proper functions in regards the type of contacts for
 * the contact detection and updates of data containers.
 *
 * @tparam dim An integer that denotes the number of spatial dimensions.
 * @tparam PropertiesIndex Index of the properties used within the
 * ParticleHandler.
 */
template <int dim, typename PropertiesIndex>
class DEMContactManager
{
public:
  /**
   * @brief Execute functions to find the lists of cell neighbors of the active
   * cells in the triangulation.
   *
   * For contacts of particles, the neighbor search excludes the repetitions of
   * neighbors: B is neighbor of A but A will not be neighbor of B. For contacts
   * of particles with floating meshes, the neighbor search includes all
   * neighbors. These floating mesh contacts searches need all the particles
   * located in all the neighbor cells of the main cell to detect
   * collisions with the floating mesh.
   *
   * @param[in] triangulation The triangulation to access the information of the
   * cells.
   * @param[in] periodic_offset_per_direction Signed periodic offset of the
   * domain along each direction, or 0 if a direction is not periodic.
   */
  void
  execute_cell_neighbors_search(
    const parallel::distributed::Triangulation<dim> &triangulation,
    const std::array<double, dim> &periodic_offset_per_direction);

  /**
   * @brief Execute functions to clear and update the neighbor lists of all the
   * active cells in the triangulation.
   *
   * @param[in] triangulation The triangulation to access the information of the
   * cells.
   * @param[in] periodic_offset_per_direction Signed periodic offset of the
   * domain along each direction, or 0 if a direction is not periodic.
   */
  void
  update_cell_neighbors(
    const parallel::distributed::Triangulation<dim> &triangulation,
    const std::array<double, dim> &periodic_offset_per_direction)
  {
    cells_local_neighbor_list.clear();
    cells_ghost_neighbor_list.clear();
    total_neighbor_list.clear();

    // The background cell candidates of the triangles were found using the
    // previous neighboring list, thus it needs to be rebuild. We clear it here,
    // it will get rebuild after the mapping for the background cells on the
    // triangles.
    filtered_background_cell_candidates_for_each_triangles_of_each_solid_surface
      .clear();

    execute_cell_neighbors_search(triangulation, periodic_offset_per_direction);
  }

  /**
   * @brief Removes the background cell candidates that do not any particle.
   * Does this for every solid surface.
   *
   * @param[in] mapped_background_cells_onto_triangles Vector of vector of
   * pairs. Each outer vector is related to each solid surface. The inner
   * vectors hold the pairs of triangle - locally owned background cells that
   * are mapped to each other. A triangle is mapped to a background cell if the
   * distance between the triangle and the background cell center is smaller
   * than the background cell diameter.
   */
  void
  filter_background_cell_candidates_for_each_solid_surface(
    const typename dem_data_structures<
      dim>::solid_surfaces_triangles_to_their_background_cells
      &mapped_background_cells_onto_triangles);

  /**
   * @brief Execute functions to update the particle-wall and particle-floating
   * wall contact containers with the new contact pairs.
   *
   * Call proper functions to remove contact repetitions and to add new contact
   * pairs to the contact containers when particles are exchanged between
   * processors. The particle-particle contacts are not concerned, since
   * execute_particle_particle_contact_search() rebuilds their lists.
   */
  void
  update_contacts();

  /**
   * @brief Execute functions to update the particle iterators in the
   * particle-wall, particle-floating wall, particle-line and particle-point
   * contact containers.
   *
   * This is essential since sort_particles_into_subdomains_and_cells() and
   * exchange_ghost_particles() functions change the particle iterators
   * everytime they are called.
   *
   * @param[in] particle_handler Storage of particles and their accessor
   * functions.
   */
  void
  update_local_particles_in_cells(
    const Particles::ParticleHandler<dim> &particle_handler);

  /**
   * @brief Find the particle-particle contact candidates, periodic ones
   * included.
   *
   * The local-local and local-ghost contact lists are rebuilt with all the
   * pairs of particles of neighbor cells that are closer than the neighborhood
   * threshold. The history of the contacts of the previous lists is kept,
   * except when the tangential displacements must be cleared, e.g. after a load
   * balancing. With adaptive sparse contacts, the contacts are not searched
   * between two cells that are not mobile.
   *
   * @param[in] triangulation The triangulation to access the information of the
   * cells.
   * @param[in] particle_handler Storage of particles and their accessor
   * functions. The particles must be sorted in cells and the ghost particles
   * exchanged.
   * @param[in] sparse_contacts_object Allow to check the mobility status of
   * cells. It is only used if the adaptive sparse contacts are enabled.
   * @param[in] neighborhood_threshold_squared Square of the largest distance
   * between the centers of two particles of the lists.
   */
  void
  execute_particle_particle_contact_search(
    const Triangulation<dim>                           &triangulation,
    const Particles::ParticleHandler<dim>              &particle_handler,
    const AdaptiveSparseContacts<dim, PropertiesIndex> &sparse_contacts_object,
    const double neighborhood_threshold_squared);

  /**
   * @brief Execute the particle-wall broad searches with adaptive sparse
   * contacts.
   *
   * Calls proper functions to find the candidates of particle-wall contact
   * pairs and the particle-floating wall or particle-floating mesh if required.
   * These contact pairs will be used in the fine search step to investigate if
   * they are in contact.
   * It checks if the adaptive sparse contacts is enabled and use proper
   * functions.
   *
   * @param[in] particle_handler Storage of particles and their accessor
   * functions.
   * @param[in] boundary_cell_object Information of the boundary cells and
   * faces.
   * @param[in] floating_walls Properties of the floating walls.
   * @param[in] simulation_time Current simulation time.
   * @param[in] sparse_particle_contact_object Allow to check the mobility
   * status of cells.
   */
  void
  execute_particle_wall_broad_search(
    const Particles::ParticleHandler<dim>            &particle_handler,
    BoundaryCellsInformation<dim>                    &boundary_cell_object,
    const Parameters::Lagrangian::FloatingWalls<dim> &floating_walls,
    const double                                      simulation_time,
    const AdaptiveSparseContacts<dim, PropertiesIndex>
      &sparse_particle_contact_object);

  /**
   * @brief Execute the particle-wall fine searches.
   *
   * Executes functions that update the particle-wall contacts pairs containers
   * and compute the contact information of the collision particle-wall.
   *
   * @param[in] floating_walls Properties of the floating walls.
   * @param[in] simulation_time Current simulation time.
   * @param[in] neighborhood_threshold Threshold value of contact detection.
   */
  void
  execute_particle_wall_fine_search(
    const Parameters::Lagrangian::FloatingWalls<dim> &floating_walls,
    const double                                      simulation_time,
    const double                                      neighborhood_threshold);

  /**
   * @brief Execute the fine search between the particle and a specific solid
   * surface.
   *
   * @param[in] particle_handler Storage of particles and their accessor
   * functions.
   * @param[in] solid_index Index of the solid surface.
   * @param[in] max_distance_threshold Largest distance between a particle and
   * a triangle for which the particle is kept as a contact candidate of the
   * triangle.
   */
  void
  execute_particle_solid_surface_fine_search(
    const Particles::ParticleHandler<dim> &particle_handler,
    const unsigned int                     solid_index,
    const double                           max_distance_threshold);

  /**
   * @brief Return the particle-floating mesh contact container.
   */
  inline typename dem_data_structures<
    dim>::triangles_to_their_particles_potentially_in_contact &
  get_triangles_to_their_particles_potentially_in_contact()
  {
    return triangles_to_their_particles_potentially_in_contact;
  }

  /**
   * @brief Return the particle-floating wall contact container.
   */
  inline typename dem_data_structures<dim>::particle_wall_in_contact &
  get_particle_floating_wall_in_contact()
  {
    return particle_floating_wall_in_contact;
  }

  /**
   * @brief Return the particle-wall contact container.
   */
  inline typename dem_data_structures<dim>::particle_wall_in_contact &
  get_particle_wall_in_contact()
  {
    return particle_wall_in_contact;
  }

  /**
   * @brief Return the particle-line contact container.
   */
  inline typename dem_data_structures<dim>::particle_line_candidates &
  get_particle_lines_in_contact()
  {
    return particle_lines_in_contact;
  }

  /**
   * @brief Return the particle-point contact container.
   */
  inline typename dem_data_structures<dim>::particle_point_candidates &
  get_particle_points_in_contact()
  {
    return particle_points_in_contact;
  }

  /**
   * @brief Return the list of all the local-local particle-particle contact
   * candidates.
   */
  inline ParticleParticleContactList<dim> &
  get_local_adjacent_particles()
  {
    return local_adjacent_particles;
  }

  /**
   * @brief Return the list of all the local-ghost particle-particle contact
   * candidates.
   *
   * In this list, particle i is always the local particle and particle j
   * the ghost particle.
   */
  inline ParticleParticleContactList<dim> &
  get_ghost_adjacent_particles()
  {
    return ghost_adjacent_particles;
  }

private:
  // Copy of the locations and indices of the local and ghost particles,
  // grouped by cell.
  // It is rebuilt at each contact search to find the particle-particle pairs.
  ParticlesByCell<dim> particles_by_cell;

  // Container with the iterators to all local and ghost particles
  typename dem_data_structures<dim>::particle_index_iterator_map
    particle_container;

  // Local neighbor cells of each local cell, without the periodic ones, used
  // for the solid surfaces
  typename dem_data_structures<dim>::cells_total_neighbor_list
    total_neighbor_list;

  // Local and ghost neighbor cells of each local cell, periodic ones included,
  // used for the particle-particle contact search
  typename dem_data_structures<dim>::cells_neighbor_list
    cells_local_neighbor_list;
  typename dem_data_structures<dim>::cells_neighbor_list
    cells_ghost_neighbor_list;

  // A vector of candidate background cells for every triangle of every solid
  // surface.
  typename dem_data_structures<
    dim>::solid_surfaces_triangles_to_their_background_cells
    background_cell_candidates_for_each_triangles_of_each_solid_surface;

  // A vector of candidate background cells for every triangle of every solid
  // surface. The only difference with the previous container is that the
  // background cells that do not owned a particle are removed from the
  // container.
  typename dem_data_structures<
    dim>::solid_surfaces_triangles_to_their_background_cells
    filtered_background_cell_candidates_for_each_triangles_of_each_solid_surface;

  typename dem_data_structures<dim>::particle_floating_wall_candidates
    particle_floating_wall_candidates;
  typename dem_data_structures<dim>::particle_point_candidates
    particle_point_candidates;
  typename dem_data_structures<dim>::particle_line_candidates
    particle_line_candidates;
  typename dem_data_structures<dim>::particle_wall_candidates
    particle_wall_candidates;

  // Stores the particles, and their contact info, that are potentially in
  // contact with a triangle from a solid surface.
  typename dem_data_structures<
    dim>::triangles_to_their_particles_potentially_in_contact
    triangles_to_their_particles_potentially_in_contact;

  typename dem_data_structures<dim>::particle_wall_in_contact
    particle_floating_wall_in_contact;
  typename dem_data_structures<dim>::particle_wall_in_contact
    particle_wall_in_contact;
  typename dem_data_structures<dim>::particle_line_candidates
    particle_lines_in_contact;
  typename dem_data_structures<dim>::particle_point_candidates
    particle_points_in_contact;

  // Lists of the local-local and local-ghost particle-particle contact
  // candidates, periodic ones included, for the contact force calculation
  ParticleParticleContactList<dim> local_adjacent_particles;
  ParticleParticleContactList<dim> ghost_adjacent_particles;
};

#endif
