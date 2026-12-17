// SPDX-FileCopyrightText: Copyright (c) 2022-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_serial_solid_h
#define lethe_serial_solid_h

#include <core/pvd_handler.h>
#include <core/simulation_control.h>
#include <core/solid_objects_parameters.h>
#include <core/tensors_and_points_dimension_manipulation.h>
#include <core/utilities.h>

#include <deal.II/base/function.h>

#include <deal.II/dofs/dof_handler.h>

#include <deal.II/fe/mapping_fe.h>

#include <deal.II/numerics/rtree.h>

#include <deal.II/particles/particle_handler.h>

#include <unordered_map>

using namespace dealii;

/**
 * @brief R-tree of the locally owned cells of a background triangulation, used
 * to find the background cells to which the cells of a solid object are mapped.
 *
 * Each locally owned background cell is represented by the cube centered on
 * its center whose half-width is its diameter. The tree depends only on the
 * background triangulation, so it is shared by all the solid objects and needs
 * to be rebuilt only when the background triangulation changes (repartition,
 * refinement or motion of the grid).
 *
 * @tparam spacedim Spatial dimension of the background triangulation.
 */
template <int spacedim>
class BackgroundCellsSearchTree
{
public:
  /**
   * @brief Pair of the cube of a background cell and the index of the cell in
   * the containers of this class.
   */
  using CubeAndIndex = std::pair<BoundingBox<spacedim>, unsigned int>;

  /**
   * @brief Build the R-tree of the cubes of the locally owned cells of the
   * background triangulation and store their cell iterator, center and
   * diameter.
   *
   * @param[in] background_tr Background triangulation.
   */
  void
  build(const parallel::TriangulationBase<spacedim> &background_tr);

  /**
   * @brief Return the locally owned background cells.
   *
   * @return The locally owned background cells, indexed as in the R-tree.
   */
  const std::vector<typename Triangulation<spacedim>::active_cell_iterator> &
  get_cells() const
  {
    return cells;
  }

  /**
   * @brief Return the centers of the locally owned background cells.
   *
   * @return The centers of the locally owned background cells, indexed as in
   * the R-tree.
   */
  const std::vector<Point<spacedim>> &
  get_cell_centers() const
  {
    return cell_centers;
  }

  /**
   * @brief Return the diameters of the locally owned background cells.
   *
   * @return The diameters of the locally owned background cells, indexed as in
   * the R-tree.
   */
  const std::vector<double> &
  get_cell_diameters() const
  {
    return cell_diameters;
  }

  /**
   * @brief Return the R-tree of the cubes of the locally owned background
   * cells.
   *
   * @return The R-tree of the cubes and of their index in the containers.
   */
  const RTree<CubeAndIndex> &
  get_cube_tree() const
  {
    return cube_tree;
  }

private:
  /// Locally owned background cells.
  std::vector<typename Triangulation<spacedim>::active_cell_iterator> cells;

  /// Centers of the locally owned background cells.
  std::vector<Point<spacedim>> cell_centers;

  /// Diameters of the locally owned background cells.
  std::vector<double> cell_diameters;

  /// R-tree of the cubes of the locally owned background cells.
  RTree<CubeAndIndex> cube_tree;
};

/**
 * A class that generates an object to manage a serial triangulation that
 * represents a solid object. This class can represent solid objects for which
 * the dimension do not match the spatial dimension. For example, a 2D surface
 * defined in 3D or a line defined in 2D.
 *
 * @tparam dim An integer that denotes the dimensionality of the geometry
 * @tparam spacedim An integer that denotes the dimension of the space occupied
 * by the embedded solid
 *
 */

template <int dim, int spacedim = dim>
class SerialSolid
{
public:
  SerialSolid(
    std::shared_ptr<Parameters::RigidSolidObject<dim, spacedim>> &param,
    unsigned int                                                  id);

  /**
   * @brief Map the cells of the solid object to the locally owned background
   * cells stored in an R-tree.
   *
   * A solid cell is mapped to a background cell if the distance between the
   * center of the background cell and the solid cell is smaller than the
   * diameter of the background cell. The R-tree selects the background cells
   * for which this distance is computed.
   *
   * @param[in] background_cells_search_tree R-tree of the locally owned cells
   * of the background triangulation, built on its current state.
   *
   * @return One (solid cell, [background cell]) entry for each solid cell
   * (triangle) mapped to at least one background cell, in the order of the
   * active solid cells. The background cells of a solid cell are each stored
   * once, in the order in which the R-tree of @p background_cells_search_tree
   * returns them.
   */
  std::vector<std::pair<
    typename Triangulation<dim, spacedim>::active_cell_iterator,
    std::vector<typename Triangulation<spacedim>::active_cell_iterator>>>
  map_background_cells_to_triangles(
    const BackgroundCellsSearchTree<spacedim> &background_cells_search_tree);

  /**
   * @brief Manages solid triangulation setup.
   */
  void
  initial_setup();

  /**
   * @brief Generates a solid triangulation from a dealii or gmsh mesh.
   *
   * @param restart Boolean variable that indicates if the simulation is being restarted
   */
  void
  setup_triangulation(const bool restart);

  /**
   * @brief Set-ups the displacement vector to store the motion of the triangulation.
   */
  void
  setup_dof_handler();

  /**
   * @brief Builds the neighboring cells information for each cell of the solid
   * object.
   *
   * These containers store for each of these cells which neighboring cells are
   * sharing a vertex or an edge (two vertex). Also stores which of these
   * neighboring cells are coplanar or non-coplanar.
   */
  void
  setup_containers();

  /**
   * @brief Returns the shared pointer to the solid object triangulation.
   *
   * @return shared_ptr of the solid triangulation
   */
  std::shared_ptr<Triangulation<dim, spacedim>>
  get_triangulation();

  /**
   * @brief Returns the dof_handler associated with the displacement of the solid object.
   *
   * @return the reference to the displacement dof handler
   */
  DoFHandler<dim, spacedim> &
  get_dof_handler();

  /**
   * @brief Returns the displacement vector of all the vertices of the solid object.
   *
   * @return the reference to the displacement vector
   */
  Vector<double> &
  get_displacement_vector();

  /**
   * @brief Calculates the max displacement of the solid object.
   *
   * The max displacement is defined as the L^\infty norm of the displacement
   * components. This is a measure of the maximal displacement in any direction.
   *
   * @return The reference to the vector of the displacement since the mapping
   */
  double
  get_max_displacement_since_mapped() const;

  /**
   * @brief For a solid object, return the maximum distance between all of its
   * vertex their position at the last call of
   * reset_fine_search_displacement_monitoring(), which is called at the
   * end of each particle-solid surfaces fine search.

  * @return The largest Euclidean norm of the displacement of a vertex since
   * the last reset, as computed by the last call to move_solid_triangulation().
   */
  inline double
  get_vertex_max_displacement_since_fine_search() const
  {
    return vertex_max_displacement_since_fine_search;
  }

  /**
   * @brief Restart the monitoring of get_vertex_max_displacement_since_fine_search()
   * from the current position of the vertices of the solid object.
   */
  inline void
  reset_fine_search_displacement_monitoring()
  {
    displacement_since_fine_search            = 0;
    vertex_max_displacement_since_fine_search = 0;
  }

  /**
   * @brief Returns translational velocity of the center of mass of the solid object.
   *
   * @return The translational velocity of the solid object
   */
  inline Tensor<1, 3>
  get_translational_velocity() const
  {
    return tensor_nd_to_3d(this->current_translational_velocity);
  }

  /**
   * @brief Returns the angular velocity of the center of mass of the solid object.
   *
   * @return The angular velocity of the solid object
   */
  inline Tensor<1, 3>
  get_angular_velocity() const
  {
    return this->current_angular_velocity;
  }

  /**
   * @brief Returns the center of rotation of the center of mass of the solid object.
   *
   * @return The center of rotation of the solid object
   */
  inline Point<3>
  get_center_of_rotation() const
  {
    if constexpr (spacedim == 3)
      return this->center_of_rotation;

    else
      return point_nd_to_3d(this->center_of_rotation);
  }

  /**
   * @brief Returns the temperature of the solid object.
   *
   * @return The temperature of the solid object
   */
  inline double
  get_temperature() const
  {
    return this->current_solid_temperature;
  }

  /**
   * @brief Returns the thermal boundary type of the solid object.
   *
   * @return The thermal boundary type of the solid object
   */
  inline Parameters::SolidObjectThermalBoundaryType
  get_thermal_boundary_type() const
  {
    return this->thermal_boundary_type;
  }

  /**
   * @brief Returns the solid id of the solid object.
   *
   * This ID is an unsigned integer which is given to the solid object at
   * compile time and is mostly used when writing files.
   *
   * @return id of the solid
   */
  inline unsigned int
  get_solid_id() const
  {
    return id;
  }

  using triangulation_cell_neighbors_map = std::unordered_map<
    typename Triangulation<dim, spacedim>::active_cell_iterator,
    std::vector<typename Triangulation<dim, spacedim>::active_cell_iterator>,
    cut_cell_hash<spacedim>>;

  /**
   * @brief Returns the neighboring cells maps of the solid object triangulation.
   *
   * These maps store for each cell of the solid object which neighboring cells
   * are sharing a vertex or an edge (two vertex). 1. edge-sharing and 2.
   * vertex-sharing.
   *
   * @return A tuple of references to the edge-sharing and vertex-sharing
   * neighboring cells maps.
   */
  inline std::tuple<const triangulation_cell_neighbors_map &,
                    const triangulation_cell_neighbors_map &>
  get_neighbors_maps() const
  {
    return std::tie(es_neighbors, vs_neighbors);
  }

  /**
   * @brief Update the temperature of the solid object, which is a function of time.
   *
   * @param initial_time The initial time (time t) of the timestep. This is used to
   * set the time of the temperature function.
   */
  void
  update_solid_temperature(const double initial_time);

  /**
   * @brief Moves the vertices of the solid triangulation.
   *
   * This function uses explicitEuler scheme time integrator to displace the
   * vertices of the solid triangulation and stores the displacement in an array
   * in order to allow correct checkpointing of the triangulation.
   *
   * @param time_step The time_step value for this iteration
   * @param initial_time The initial time (time t) of the timestep. This is used to
   * set the time of the velocity function.
   */
  void
  move_solid_triangulation(double time_step, double initial_time);

  /**
   * @brief Write the output file of the solid object triangulation.
   *
   * @param simulation_control The simulation control object
   */
  void
  write_output_results(
    const std::shared_ptr<SimulationControl> &simulation_control);

  /**
   * @brief read solid base triangulation checkpoint and replaces the
   * triangulation at the location where it was when it was checkpointed.
   *
   * @param prefix_name The prefix of the checkpoint of the simulation
   *
   */
  void
  read_checkpoint(const std::string &prefix_name);

  /**
   * @brief write solid base triangulation checkpoint.
   *
   * @param prefix_name The prefix of the checkpoint of the simulation
   */
  void
  write_checkpoint(const std::string &prefix_name);


private:
  /**
   * @brief Moves the dofs of the solid_triangulation by using the displacement vector.
   *
   * This is only used to move the solid triangulation at the correct location
   * when the simulation is restarted.
   */
  void
  displace_solid_triangulation();

  /**
   * @brief Reset displacements since intersection for contact detection.
   */
  void
  reset_displacement_monitoring()
  {
    displacement_since_mapped = 0;
  }

  /**
   * @brief Moves the vertices of the solid triangulation using the displacement
   * vector.
   *
   * This is mostly used when restarting simulations which contain a serial
   * solid in order to replace it at the position it was when the simulation
   * finished.
   */
  void
  move_solid_triangulation_with_displacement();

  /**
   * @brief Rotates the grid by a given angle around an axis.
   *
   * @param angle The angle (in rad) with which the solid is rotated
   * @param axis The axis over which the solid is rotated.
   *
   */
  void
  rotate_grid(const double                                angle,
              [[maybe_unused]] const Tensor<1, spacedim> &axis);

  /**
   * @brief Translate the grid. In spacedim=2, the third component is ignored.
   *
   * @param translate The vector with which the solid is translated.
   */
  void
  translate_grid(const Tensor<1, spacedim> &translate);

  // Member variables

  // MPI
  MPI_Comm           mpi_communicator;
  const unsigned int n_mpi_processes;
  const unsigned int this_mpi_process;

  // Parameters
  std::shared_ptr<Parameters::RigidSolidObject<dim, spacedim>> &param;

  // Identifier of the solid
  unsigned int id;

  // Triangulation and DOFs management
  std::shared_ptr<Triangulation<dim, spacedim>> solid_tria;
  std::shared_ptr<FiniteElement<dim, spacedim>> fe;
  std::shared_ptr<Mapping<dim, spacedim>>       solid_mapping;
  DoFHandler<dim, spacedim>                     displacement_dh;
  std::shared_ptr<FESystem<dim, spacedim>>      displacement_fe;
  Vector<double>                                displacement;
  Vector<double>                                displacement_since_mapped;

  // Displacement of each vertex since the last call to
  // reset_fine_search_displacement_monitoring(), indexed like displacement
  Vector<double> displacement_since_fine_search;

  // Largest Euclidean norm of the displacement of a vertex in
  // displacement_since_fine_search, updated by move_solid_triangulation()
  double vertex_max_displacement_since_fine_search;

  // Output management
  PVDHandler pvdhandler;
  const bool output_bool;

  // Elements used to store the velocity of the solid object
  std::shared_ptr<Function<spacedim>>        translational_velocity;
  std::shared_ptr<Function<spacedim>>        angular_velocity;
  Point<spacedim>                            center_of_rotation;
  Tensor<1, spacedim>                        current_translational_velocity;
  Tensor<1, 3>                               current_angular_velocity;
  std::shared_ptr<Function<spacedim>>        solid_temperature;
  Parameters::SolidObjectThermalBoundaryType thermal_boundary_type;
  double                                     current_solid_temperature;

  // Neighboring cells maps
  // ES : edge-sharing
  // VS : vertex-sharing
  triangulation_cell_neighbors_map es_neighbors, vs_neighbors;
};

#endif
