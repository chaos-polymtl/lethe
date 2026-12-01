// SPDX-FileCopyrightText: Copyright (c) 2022-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_dem_contact_manager_h
#define lethe_dem_contact_manager_h


#include <dem/adaptive_sparse_contacts.h>
#include <dem/data_containers.h>
#include <dem/find_boundary_cells_information.h>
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
   * @param[in] periodic_boundaries_cells_information Information of periodic
   * cells used if periodic boundaries are enabled (next parameter).
   */
  void
  execute_cell_neighbors_search(
    const parallel::distributed::Triangulation<dim> &triangulation,
    const typename DEM::dem_data_structures<dim>::periodic_boundaries_cells_info
      &periodic_boundaries_cells_information);

  /**
   * @brief Execute functions to clear and update the neighbor lists of all the
   * active cells in the triangulation.
   *
   * @param[in] triangulation The triangulation to access the information of the
   * cells.
   * @param[in] periodic_boundaries_cells_information Information of periodic
   * cells used if periodic boundaries are enabled (next parameter).
   */
  void
  update_cell_neighbors(
    const parallel::distributed::Triangulation<dim> &triangulation,
    const typename DEM::dem_data_structures<dim>::periodic_boundaries_cells_info
      &periodic_boundaries_cells_information)
  {
    cells_local_neighbor_list.clear();
    cells_ghost_neighbor_list.clear();
    cells_local_periodic_neighbor_list.clear();
    cells_ghost_periodic_neighbor_list.clear();
    cells_ghost_local_periodic_neighbor_list.clear();
    total_neighbor_list.clear();

    // The (triangle, [background cell]) pairs were found with the previous
    // neighbor lists. They are found again when the solid surfaces are mapped
    // again.
    solid_surfaces_triangle_background_cell_pairs.clear();

    execute_cell_neighbors_search(triangulation,
                                  periodic_boundaries_cells_information);
  }

  /**
   * @brief Find the (triangle, [background cell]) pairs of each solid
   * surface. The particles located in the background cells of a pair are the
   * contact candidates of the triangle of the pair.
   *
   * The background cells of a triangle are the background cells to which the
   * triangle is mapped and their neighbors (see
   * find_triangle_background_cell_pairs()). This function is called after each
   * mapping of the solid surfaces, once the neighbor lists of the background
   * cells are up to date.
   *
   * @param[in] solid_surfaces_mesh_info Vector of vector of pairs. Each outer
   * vector is related to each solid surface. The inner vectors hold the pairs
   * of triangle - locally owned background cells that are mapped to each
   * other. A triangle is mapped to a background cell if the distance between
   * the triangle and the background cell center is smaller than the
   * background cell diameter.
   */
  void
  update_solid_surfaces_triangle_background_cell_pairs(
    const typename dem_data_structures<dim>::solid_surfaces_mesh_information
      &solid_surfaces_mesh_info);

  /**
   * @brief Execute functions to update the contact data containers with the new
   * contact pairs.
   *
   * Call proper functions to remove contact repetitions and to add new contact
   * pairs to the contact containers when particles are exchanged between
   * processors after the fine search.
   * Contact pairs are local particle-particle, ghost particle-particle,
   * particle-wall and particle-floating wall contacts. The particle-triangle
   * pairs of the solid surfaces are updated by
   * execute_particle_solid_surface_fine_search() instead.
   */
  void
  update_contacts();

  /**
   * @brief Execute functions to update the particle iterators in local-local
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
   * @brief Execute the particle-particle broad searches with adaptive sparse
   * contacts.
   *
   * Calls proper functions to find the candidates of local and ghost
   * particle-particle contact pairs and the periodic particle-particle contacts
   * if required. These contact pairs will be used in the fine search step to
   * investigate if they are in contact.
   * It checks if the adaptive sparse contacts is enabled and use proper
   * functions.
   *
   * @param[in,out] particle_handler Storage of particles and their accessor
   * functions.
   * @param[in] sparse_particle_contact_object Allow to check the mobility
   * status of cells.
   */
  void
  execute_particle_particle_broad_search(
    dealii::Particles::ParticleHandler<dim> &particle_handler,
    const AdaptiveSparseContacts<dim, PropertiesIndex>
      &sparse_particle_contact_object);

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
   * @brief Execute the particle-particles fine searches.
   *
   * Executes functions that update the particle contacts pairs containers and
   * compute the contact information of the collision pairs.
   *
   * @param[in] neighborhood_threshold Threshold value of contact detection.
   */
  void
  execute_particle_particle_fine_search(const double neighborhood_threshold);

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
   * @brief Execute the fine search of the particle-triangle pairs of a solid
   * surface.
   *
   * Every particle of the background cells given by the last broad search for
   * each triangle of the solid surface makes a pair with the triangle (see
   * particle_solid_surface_fine_search()). The pairs found by the previous fine
   * search are replaced, and a pair found again keeps its contact history.
   *
   * @param[in] particle_handler Storage of particles and their accessor
   * functions.
   * @param[in] solid_index Index of the solid surface.
   */
  void
  execute_particle_solid_surface_fine_search(
    const Particles::ParticleHandler<dim> &particle_handler,
    const unsigned int                     solid_index);

  /**
   * @brief Set the signed periodic offset for every direction.
   *
   * @param[in] offset_per_direction Signed periodic offsets of the domain along
   * every direction, used for determining periodic contacts.
   */
  void
  set_periodic_offset_per_direction(
    const std::array<double, dim> &offset_per_direction);

  /**
   * @brief Return the particle-floating mesh contact container.
   */
  inline typename dem_data_structures<
    dim>::particle_floating_mesh_potentially_in_contact &
  get_particle_floating_mesh_potentially_in_contact()
  {
    return particle_solid_surface_potentially_in_contact;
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
   * @brief Return the local-local particle contact container.
   */
  inline typename dem_data_structures<dim>::adjacent_particle_pairs &
  get_local_adjacent_particles()
  {
    return local_adjacent_particles;
  }

  /**
   * @brief Return the local-ghost particle contact container.
   */
  inline typename dem_data_structures<dim>::adjacent_particle_pairs &
  get_ghost_adjacent_particles()
  {
    return ghost_adjacent_particles;
  }

  /**
   * @brief Return the local-local periodic particle contact container.
   */
  inline typename dem_data_structures<dim>::periodic_adjacent_particle_pairs &
  get_local_local_periodic_adjacent_particles()
  {
    return local_local_periodic_adjacent_particles;
  }

  /**
   * @brief Return the local-ghost periodic particle contact container.
   */
  inline typename dem_data_structures<dim>::periodic_adjacent_particle_pairs &
  get_local_ghost_periodic_adjacent_particles()
  {
    return local_ghost_periodic_adjacent_particles;
  }

  /**
   * @brief Return the ghost-local periodic particle contact container.
   */
  inline typename dem_data_structures<dim>::periodic_adjacent_particle_pairs &
  get_ghost_local_periodic_adjacent_particles()
  {
    return ghost_local_periodic_adjacent_particles;
  }

  /**
   * @brief Return the local particle-particle contact candidates.
   */
  inline typename dem_data_structures<dim>::particle_particle_candidates &
  get_local_contact_pair_candidates()
  {
    return local_contact_pair_candidates;
  }

  /**
   * @brief Return the ghost particle-particle contact candidates.
   */
  inline typename dem_data_structures<dim>::particle_particle_candidates &
  get_ghost_contact_pair_candidates()
  {
    return ghost_contact_pair_candidates;
  }

private:
  // Container with the iterators to all local and ghost particles
  typename dem_data_structures<dim>::particle_index_iterator_map
    particle_container;

  // Container that shows the local/ghost neighbor cells of all local cells in
  // the triangulation
  typename dem_data_structures<dim>::cells_total_neighbor_list
    total_neighbor_list;
  typename dem_data_structures<dim>::cells_neighbor_list
    cells_local_neighbor_list;
  typename dem_data_structures<dim>::cells_neighbor_list
    cells_ghost_neighbor_list;
  typename dem_data_structures<dim>::cells_neighbor_list
    cells_local_periodic_neighbor_list;
  typename dem_data_structures<dim>::cells_neighbor_list
    cells_ghost_periodic_neighbor_list;
  typename dem_data_structures<dim>::cells_neighbor_list
    cells_ghost_local_periodic_neighbor_list;

  // Container with all collision candidate particles within adjacent cells
  typename dem_data_structures<dim>::particle_particle_candidates
    local_contact_pair_candidates;
  typename dem_data_structures<dim>::particle_particle_candidates
    ghost_contact_pair_candidates;
  typename dem_data_structures<dim>::particle_particle_candidates
    ghost_local_contact_pair_candidates;
  typename dem_data_structures<dim>::particle_particle_candidates
    local_contact_pair_periodic_candidates;
  typename dem_data_structures<dim>::particle_particle_candidates
    ghost_contact_pair_periodic_candidates;
  typename dem_data_structures<dim>::particle_particle_candidates
    ghost_local_contact_pair_periodic_candidates;

  typename dem_data_structures<
    dim>::solid_surfaces_triangle_background_cell_candidates
    solid_surfaces_triangle_background_cell_candidates;

  // For each solid surface, its (triangle, [background cell]) pairs, one per
  // triangle. They are found after each mapping of the solid surfaces. The
  // broad search keeps the background cells that can hold contact candidates
  // in solid_surfaces_triangle_background_cell_candidates.
  typename dem_data_structures<
    dim>::solid_surfaces_triangle_background_cell_candidates
    solid_surfaces_triangle_background_cell_pairs;

  typename dem_data_structures<dim>::particle_floating_wall_candidates
    particle_floating_wall_candidates;
  typename dem_data_structures<dim>::particle_point_candidates
    particle_point_candidates;
  typename dem_data_structures<dim>::particle_line_candidates
    particle_line_candidates;
  typename dem_data_structures<dim>::particle_wall_candidates
    particle_wall_candidates;

  // Container with all the contact information of the object in contact
  // with a particle
  typename dem_data_structures<
    dim>::particle_floating_mesh_potentially_in_contact
    particle_solid_surface_potentially_in_contact;
  typename dem_data_structures<dim>::particle_wall_in_contact
    particle_floating_wall_in_contact;
  typename dem_data_structures<dim>::particle_wall_in_contact
    particle_wall_in_contact;
  typename dem_data_structures<dim>::particle_line_candidates
    particle_lines_in_contact;
  typename dem_data_structures<dim>::particle_point_candidates
    particle_points_in_contact;


  // Container with all the contact information of adjacent
  // local/ghost-local for pairwise contact force calculation
  typename dem_data_structures<dim>::adjacent_particle_pairs
    local_adjacent_particles;
  typename dem_data_structures<dim>::adjacent_particle_pairs
    ghost_adjacent_particles;
  typename dem_data_structures<dim>::periodic_adjacent_particle_pairs
    local_local_periodic_adjacent_particles;
  typename dem_data_structures<dim>::periodic_adjacent_particle_pairs
    local_ghost_periodic_adjacent_particles;
  typename dem_data_structures<dim>::periodic_adjacent_particle_pairs
    ghost_local_periodic_adjacent_particles;

  // Containers with other information
  typename DEM::dem_data_structures<dim>::cell_vector periodic_cells_container;

private:
  /**
   * @brief Signed periodic offset of the domain along every direction, used by
   * the particle-particle fine search to find the nearest periodic image of a
   * particle.
   *
   * Component d is 0 if direction d is not periodic.
   */
  std::array<double, dim> periodic_offset_per_direction{};
};

#endif
