// SPDX-FileCopyrightText: Copyright (c) 2022-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/lethe_grid_tools.h>
#include <core/solutions_output.h>
#include <core/utilities.h>

#include <deal.II/base/bounding_box.h>
#include <deal.II/base/point.h>
#include <deal.II/base/utilities.h>

#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_simplex_p.h>
#include <deal.II/fe/fe_system.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_in.h>
#include <deal.II/grid/grid_tools.h>

#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/rtree.h>

#include <algorithm>
#include <cmath>
#include <fstream>

template <int dim, int spacedim>
SerialSolid<dim, spacedim>::SerialSolid(
  std::shared_ptr<Parameters::RigidSolidObject<dim, spacedim>> &param,
  const unsigned int                                            id)
  : mpi_communicator(MPI_COMM_WORLD)
  , n_mpi_processes(Utilities::MPI::n_mpi_processes(mpi_communicator))
  , this_mpi_process(Utilities::MPI::this_mpi_process(mpi_communicator))
  , param(param)
  , id(id)
  , vertex_max_displacement_since_fine_search(0)
  , output_bool(param->output_bool)
  , translational_velocity(param->translational_velocity)
  , angular_velocity(param->angular_velocity)
  , center_of_rotation(param->center_of_rotation)
  , solid_temperature(param->solid_temperature)
  , thermal_boundary_type(param->thermal_boundary_type)
{
  if (param->solid_mesh.simplex)
    {
      // for simplex meshes
      fe            = std::make_shared<FE_SimplexP<dim, spacedim>>(1);
      solid_mapping = std::make_shared<MappingFE<dim, spacedim>>(*fe);
      solid_tria    = std::make_shared<Triangulation<dim, spacedim>>();

      displacement_fe =
        std::make_shared<FESystem<dim, spacedim>>(FE_SimplexP<dim, spacedim>(1),
                                                  spacedim);
    }
  else
    {
      // Usual case, for quad/hex meshes
      fe            = std::make_shared<FE_Q<dim, spacedim>>(1);
      solid_mapping = std::make_shared<MappingQGeneric<dim, spacedim>>(1);
      solid_tria    = std::make_shared<Triangulation<dim, spacedim>>(
        typename Triangulation<dim, spacedim>::MeshSmoothing(
          Triangulation<dim, spacedim>::smoothing_on_refinement |
          Triangulation<dim, spacedim>::smoothing_on_coarsening));

      displacement_fe =
        std::make_shared<FESystem<dim, spacedim>>(FE_Q<dim, spacedim>(1),
                                                  spacedim);
    }

  // Dof handler associated with mesh displacement
  displacement_dh.clear();
  displacement_dh.reinit(*this->solid_tria);

  // Load triangulation
  initial_setup();

  if constexpr (dim == 2)
    {
      // Set-up containers
      if (param->solid_mesh.simplex)
        setup_containers();
    }
}

template <int spacedim>
void
BackgroundCellsSearchTree<spacedim>::build(
  const parallel::TriangulationBase<spacedim> &background_tr)
{
  // A solid cell is mapped to a locally owned background cell if the distance
  // between the center of the background cell and the solid cell is smaller
  // than the diameter of the background cell. The point of the solid cell
  // closest to the center then lies in the bounding box of the solid cell and
  // in the cube centered on the center whose half-width is the diameter. An
  // R-tree of these cubes thus gives every background cell that a solid cell
  // can be mapped to, and the distance is only computed for them. The cubes
  // are enlarged by a small fraction of the diameter so that round-off errors
  // cannot discard a mapped pair.
  constexpr double cube_enlargement_relative_tolerance =
    1e-8; // Not sure if this is required.

  // Bounding box for each cell
  std::vector<CubeAndIndex> cubes;

  // Number of locally own cells
  const unsigned int n_locally_owned_cells =
    background_tr.n_locally_owned_active_cells();

  // Clear and reserve the containers
  cells.clear();
  cell_centers.clear();
  cell_diameters.clear();
  cells.reserve(n_locally_owned_cells);
  cell_centers.reserve(n_locally_owned_cells);
  cell_diameters.reserve(n_locally_owned_cells);
  cubes.reserve(n_locally_owned_cells);

  // Loop on the active background cell
  for (const auto &background_cell : background_tr.active_cell_iterators())
    {
      if (!background_cell->is_locally_owned())
        continue;

      // Center of the background cell and its diameter
      const Point<spacedim> center   = background_cell->center();
      const double          diameter = background_cell->diameter();

      // The cube is centered at the background cell center and its width
      // is twice the cell diameter (slightly enlarged). The cell diameter is
      // define a the maximum distance between all of its vertex.
      BoundingBox<spacedim> cube(center);
      cube.extend(diameter * (1. + cube_enlargement_relative_tolerance));

      // Store the cubes with all the cubes.
      cubes.emplace_back(cube, static_cast<unsigned int>(cells.size()));

      // Store the locally owned background cell, its center and its
      // diameter.
      cells.emplace_back(background_cell);
      cell_centers.emplace_back(center);
      cell_diameters.emplace_back(diameter);
    }

  // Pack the cubes into an R-tree
  cube_tree = pack_rtree(cubes);
}



template <int dim, int spacedim>
std::vector<std::pair<
  typename Triangulation<dim, spacedim>::active_cell_iterator,
  std::vector<typename Triangulation<spacedim>::active_cell_iterator>>>
SerialSolid<dim, spacedim>::map_background_cells_to_triangles(
  const BackgroundCellsSearchTree<spacedim> &background_cells_search_tree)
{
  // Each pair contained in this vector stores the mapped background cells for
  // a given triangle (solid cell).
  std::vector<std::pair<
    typename Triangulation<dim, spacedim>::active_cell_iterator,
    std::vector<typename Triangulation<spacedim>::active_cell_iterator>>>
    mapped_solid;

  if constexpr (dim == 2)
    {
      // Locally owned background cells, their center and their diameter,
      // indexed as in the R-tree of their cubes
      const auto &local_background_cells =
        background_cells_search_tree.get_cells();
      const auto &local_background_cell_centers =
        background_cells_search_tree.get_cell_centers();
      const auto &local_background_cell_diameters =
        background_cells_search_tree.get_cell_diameters();
      const auto &cube_tree = background_cells_search_tree.get_cube_tree();

      // The distance is computed with the first three vertices of the triangle
      std::vector<Point<spacedim>> triangles(solid_tria->begin()->n_vertices());

      // Vector that will contain all the cubes that intersect this triangle.
      std::vector<typename BackgroundCellsSearchTree<spacedim>::CubeAndIndex>
        intersected_cubes;

      // Vector that will contain the background cells that will be mapped to
      // this triangle. It is declared outside of the loop to reuse its memory.
      std::vector<typename Triangulation<spacedim>::active_cell_iterator>
        mapped_background_cells;

      // Loop on the triangles of the solid-surface, in the order of their
      // active cell index
      for (const auto &this_triangle : solid_tria->active_cell_iterators())
        {
          // Loop on the vertex of this_triangle and store their location
          for (unsigned int v = 0; v < this_triangle->n_vertices(); ++v)
            triangles[v] = this_triangle->vertex(v);

          intersected_cubes.clear();
          // Find the cubes (associated to each background cell) that intersect
          // the bounding box of the triangle. Stores the intersected cubes in
          // intersected_cubes.
          cube_tree.query(boost::geometry::index::intersects(
                            this_triangle->bounding_box()),
                          std::back_inserter(intersected_cubes));

          // For each intersected_cubes, we check the distance of its center,
          // which is also the center of the linked background cell, to the
          // triangle. If this distance is smaller than the diameter of linked
          // the background cell, we map that same background cell to the
          // triangle.
          mapped_background_cells.clear();

          // Loop on the cubes
          for (const auto &intersected_cube : intersected_cubes)
            {
              // Get the index of the cell associated with the cube.
              const unsigned int local_index = intersected_cube.second;

              // Distance between the triangle and the cube/cell center.
              const double distance =
                LetheGridTools::find_point_triangle_distance(
                  triangles, local_background_cell_centers[local_index]);

              // If the distance between the background cell center and the
              // triangle is smaller than the diameter of the cell,
              // the background cell is mapped to the triangle.
              if (distance < local_background_cell_diameters[local_index])
                mapped_background_cells.emplace_back(
                  local_background_cells[local_index]);
            }

          // Only the triangles with at least one mapped background cell (that
          // is locally owned) are stored
          if (!mapped_background_cells.empty())
            mapped_solid.emplace_back(this_triangle, mapped_background_cells);
        }
    }
  else if constexpr (dim == 3)
    {
      throw std::runtime_error(
        "Solid volumes are not yet implemented in Lethe. Please, remove the whole \"solid volumes\" subsection from your parameter file.");
    }

  reset_displacement_monitoring();

  return mapped_solid;
}



template <int dim, int spacedim>
void
SerialSolid<dim, spacedim>::initial_setup()
{
  // initial_setup is called if the simulation is not a restarted one
  // Set-up of solid triangulation
  setup_triangulation(false);
  setup_dof_handler();
}



template <int dim, int spacedim>
void
SerialSolid<dim, spacedim>::setup_triangulation(const bool restart)
{
  if (param->solid_mesh.type == Parameters::Mesh<dim, spacedim>::Type::gmsh)
    {
      check_file_exists(param->solid_mesh.file_name,
                        "gmsh mesh file of the solid object, given by "
                        "'subsection mesh' - 'set file name'");

      // Grid creation
      GridIn<dim, spacedim> grid_in;
      // Attach triangulation
      grid_in.attach_triangulation(*solid_tria);
      // Read input gmsh file
      std::ifstream input_file(param->solid_mesh.file_name);

      grid_in.read_msh(input_file);
    }
  else if (param->solid_mesh.type ==
           Parameters::Mesh<dim, spacedim>::Type::dealii)
    {
      if (param->solid_mesh.simplex)
        {
          Triangulation<dim, spacedim> temporary_quad_triangulation;
          GridGenerator::generate_from_name_and_arguments(
            temporary_quad_triangulation,
            param->solid_mesh.grid_type,
            param->solid_mesh.grid_arguments);

          // initial refinement
          const int initial_refinement = param->solid_mesh.initial_refinement;
          temporary_quad_triangulation.refine_global(initial_refinement);
          // flatten the triangulation
          Triangulation<dim, spacedim> flat_temp_quad_triangulation;
          GridGenerator::flatten_triangulation(temporary_quad_triangulation,
                                               flat_temp_quad_triangulation);

          GridGenerator::convert_hypercube_to_simplex_mesh(
            flat_temp_quad_triangulation, *solid_tria);
        }
      else
        { // deal.ii creates grid and attaches the solid triangulation
          GridGenerator::generate_from_name_and_arguments(
            *solid_tria,
            param->solid_mesh.grid_type,
            param->solid_mesh.grid_arguments);
        }
    }
  else
    throw std::runtime_error(

      "Unsupported mesh type - solid mesh will not be created");

  // Rotate the triangulation
  rotate_grid(param->solid_mesh.rotation_angle,
              param->solid_mesh.rotation_axis);

  // Translate the triangulation
  translate_grid(param->solid_mesh.translation);

  // Refine the solid triangulation to its initial size
  // NB: solid_tria should not be refined if loaded from a restart file
  // afterward
  if (!restart)
    {
      if (param->solid_mesh.simplex)
        {
          // Simplex triangulation refinement isn't possible yet
        }
      else
        {
          solid_tria->refine_global(param->solid_mesh.initial_refinement);
        }
    }
}


template <int dim, int spacedim>
DoFHandler<dim, spacedim> &
SerialSolid<dim, spacedim>::get_dof_handler()
{
  return displacement_dh;
}


template <int dim, int spacedim>
Vector<double> &
SerialSolid<dim, spacedim>::get_displacement_vector()
{
  return displacement;
}

template <int dim, int spacedim>
double
SerialSolid<dim, spacedim>::get_max_displacement_since_mapped() const
{
  return displacement_since_mapped.linfty_norm();
}

template <int dim, int spacedim>
double
SerialSolid<dim, spacedim>::get_vertex_max_displacement_since_fine_search() const
{
  return vertex_max_displacement_since_fine_search;
}

template <int dim, int spacedim>
std::shared_ptr<Triangulation<dim, spacedim>>
SerialSolid<dim, spacedim>::get_triangulation()
{
  return solid_tria;
}

template <int dim, int spacedim>
void
SerialSolid<dim, spacedim>::rotate_grid(
  const double                                angle,
  [[maybe_unused]] const Tensor<1, spacedim> &axis)
{
  if constexpr (spacedim == 2)
    GridTools::rotate(angle, *solid_tria);
  else
    GridTools::rotate(axis, angle, *solid_tria);
}

template <int dim, int spacedim>
void
SerialSolid<dim, spacedim>::translate_grid(
  const Tensor<1, spacedim> &translation)
{
  GridTools::shift(translation, *solid_tria);
}

template <int dim, int spacedim>
void
SerialSolid<dim, spacedim>::update_solid_temperature(const double initial_time)
{
  if (thermal_boundary_type ==
      Parameters::SolidObjectThermalBoundaryType::adiabatic)
    return;

  solid_temperature->set_time(initial_time);
  current_solid_temperature = solid_temperature->value(Point<spacedim>());
}

template <int dim, int spacedim>
void
SerialSolid<dim, spacedim>::move_solid_triangulation(const double time_step,
                                                     const double initial_time)
{
  // First we calculate the displacement that the solid triangulation
  // will feel during this iteration.
  // Then, we apply this displacement to the triangulation
  const unsigned int      dofs_per_cell = displacement_fe->dofs_per_cell;
  const std::vector<bool> locally_owned_vertices =
    GridTools::get_locally_owned_vertices(*this->solid_tria);
  std::vector<bool> vertex_moved(this->solid_tria->n_vertices(), false);
  std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);

  translational_velocity->set_time(initial_time);
  angular_velocity->set_time(initial_time);

  for (int comp_i = 0; comp_i < spacedim; ++comp_i)
    {
      current_translational_velocity[comp_i] =
        translational_velocity->value(center_of_rotation, comp_i);
      current_angular_velocity[comp_i] =
        angular_velocity->value(center_of_rotation, comp_i);
    }

  // Recomputed below from the displacement of every vertex moved in this call
  vertex_max_displacement_since_fine_search = 0.;

  for (const auto &cell : displacement_dh.active_cell_iterators())
    {
      if (cell->is_locally_owned())
        {
          for (unsigned int vertex = 0;
               vertex < cell->reference_cell().n_vertices();
               ++vertex)
            {
              const auto       dof_index = cell->vertex_dof_index(vertex, 0);
              Point<spacedim> &vertex_position  = cell->vertex(vertex);
              const unsigned   global_vertex_no = cell->vertex_index(vertex);
              if (vertex_moved[global_vertex_no] ||
                  !locally_owned_vertices[global_vertex_no])
                continue;

              Tensor<1, spacedim> distance_vector =
                vertex_position - center_of_rotation;

              Tensor<1, spacedim> local_velocity =
                current_translational_velocity;
              if constexpr (spacedim == 2)
                {
                  local_velocity[0] +=
                    -distance_vector[1] * current_angular_velocity[2];
                  local_velocity[1] +=
                    distance_vector[0] * current_angular_velocity[2];
                }
              if constexpr (spacedim == 3)
                {
                  local_velocity +=
                    cross_product_3d(current_angular_velocity, distance_vector);
                }

              auto vertex_displacement = time_step * local_velocity;

              vertex_position += vertex_displacement;

              double displacement_since_fine_search_norm_square = 0.;
              for (int d = 0; d < spacedim; ++d)
                {
                  displacement[dof_index + d] =
                    displacement[dof_index + d] + vertex_displacement[d];
                  displacement_since_mapped[dof_index + d] +=
                    vertex_displacement[d];
                  displacement_since_fine_search[dof_index + d] +=
                    vertex_displacement[d];
                  displacement_since_fine_search_norm_square +=
                    Utilities::fixed_power<2>(
                      displacement_since_fine_search[dof_index + d]);
                }

              // Distance between the vertex and its position at the last fine
              // search
              vertex_max_displacement_since_fine_search =
                std::max(vertex_max_displacement_since_fine_search,
                         std::sqrt(displacement_since_fine_search_norm_square));

              vertex_moved[global_vertex_no] = true;
            }
        }
    }

  center_of_rotation += current_translational_velocity * time_step;
}


template <int dim, int spacedim>
void
SerialSolid<dim, spacedim>::displace_solid_triangulation()
{
  const unsigned int     dofs_per_cell = displacement_fe->dofs_per_cell;
  std::set<unsigned int> dof_vertex_displaced;
  std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);

  for (const auto &cell : displacement_dh.active_cell_iterators())
    {
      if (cell->is_locally_owned())
        {
          for (unsigned int vertex = 0;
               vertex < cell->reference_cell().n_vertices();
               ++vertex)
            {
              if (!dof_vertex_displaced.contains(cell->vertex_index(vertex)))
                {
                  const auto dof_index = cell->vertex_dof_index(vertex, 0);
                  Point<spacedim> &vertex_position = cell->vertex(vertex);

                  for (int d = 0; d < spacedim; ++d)
                    {
                      vertex_position[d] =
                        vertex_position[d] + displacement[dof_index + d];
                    }

                  dof_vertex_displaced.insert(cell->vertex_index(vertex));
                }
            }
        }
    }
}

template <int dim, int spacedim>
void
SerialSolid<dim, spacedim>::move_solid_triangulation_with_displacement()
{
  const unsigned int dofs_per_cell = displacement_fe->dofs_per_cell;

  // Set of vertices which were displaced already. A set is used
  // for efficiency when searching over it.
  std::set<unsigned int>               dof_vertex_displaced;
  std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);

  // Loop over all cells
  for (const auto &cell : displacement_dh.active_cell_iterators())
    {
      for (unsigned int vertex = 0;
           vertex < cell->reference_cell().n_vertices();
           ++vertex)
        {
          if (!dof_vertex_displaced.contains(cell->vertex_index(vertex)))
            {
              const auto       dof_index = cell->vertex_dof_index(vertex, 0);
              Point<spacedim> &vertex_position = cell->vertex(vertex);

              for (int d = 0; d < spacedim; ++d)
                {
                  vertex_position[d] += displacement[dof_index + d];
                }

              dof_vertex_displaced.insert(cell->vertex_index(vertex));
            }
        }
    }
}


template <int dim, int spacedim>
void
SerialSolid<dim, spacedim>::write_output_results(
  const std::shared_ptr<SimulationControl> &simulation_control)
{
  if (!output_bool)
    return;

  DataOut<dim, spacedim> data_out;
  data_out.attach_dof_handler(displacement_dh);

  {
    std::vector<std::string> displacement_names(spacedim, "displacement");
    std::vector<DataComponentInterpretation::DataComponentInterpretation>
      data_component_interpretation(
        spacedim, DataComponentInterpretation::component_is_part_of_vector);

    data_out.add_data_vector(displacement,
                             displacement_names,
                             DataOut<dim, spacedim>::type_dof_data,
                             data_component_interpretation);
  }

  {
    std::vector<std::string> displacement_names(spacedim,
                                                "displacement_since_mapped");
    std::vector<DataComponentInterpretation::DataComponentInterpretation>
      data_component_interpretation(
        spacedim, DataComponentInterpretation::component_is_part_of_vector);

    data_out.add_data_vector(displacement_since_mapped,
                             displacement_names,
                             DataOut<dim, spacedim>::type_dof_data,
                             data_component_interpretation);
  }

  data_out.build_patches();

  const std::string folder        = simulation_control->get_output_path();
  const std::string solution_name = [&] {
    if constexpr (dim == 1)
      {
        return simulation_control->get_output_name() + ".solid_line." +
               Utilities::int_to_string(id, 2);
      }
    if constexpr (dim == 2)
      {
        return simulation_control->get_output_name() + ".solid_surface." +
               Utilities::int_to_string(id, 2);
      }
    if constexpr (dim == 3)
      {
        return simulation_control->get_output_name() + ".solid_volume." +
               Utilities::int_to_string(id, 2);
      }
  }();
  const unsigned int iter        = simulation_control->get_iteration_number();
  const double       time        = simulation_control->get_current_time();
  const unsigned int group_files = simulation_control->get_group_files();

  write_vtu_and_pvd<dim, spacedim>(pvdhandler,
                                   data_out,
                                   folder,
                                   solution_name,
                                   time,
                                   iter,
                                   group_files,
                                   this->mpi_communicator);
}

template <int dim, int spacedim>
void
SerialSolid<dim, spacedim>::write_checkpoint(const std::string &prefix)
{
  // Checkpoint the DOF Handler
  {
    std::string file_name =
      prefix + ".solid_object." + Utilities::int_to_string(id, 2) + ".dof";
    std::ofstream                 ofs(file_name);
    boost::archive::text_oarchive oa(ofs);
    displacement_dh.save(oa, 0);
  }
  // Checkpoint the displacement vector which we will use to shift the
  // triangulation
  {
    std::string file_name = prefix + ".solid_object." +
                            Utilities::int_to_string(id, 2) + ".displacement";
    std::ofstream                 ofs(file_name);
    boost::archive::text_oarchive oa(ofs);
    displacement.save(oa, 0);
  }

  // Write pvd handler
  pvdhandler.save(prefix + ".solid_object." + Utilities::int_to_string(id, 2));
}

template <int dim, int spacedim>
void
SerialSolid<dim, spacedim>::read_checkpoint(const std::string &prefix)
{
  // Import dof handler
  {
    // displacement_dh.distribute_dofs(fe);
    std::string file_name =
      prefix + ".solid_object." + Utilities::int_to_string(id, 2) + ".dof";
    check_file_exists(file_name,
                      "checkpoint file of the degrees of freedom of the solid "
                      "object, given by 'subsection restart' - 'set filename'");
    std::ifstream                 ifs(file_name);
    boost::archive::text_iarchive ia(ifs);
    displacement_dh.load(ia, 0);
  }
  // Import nodal counts
  {
    std::string file_name = prefix + ".solid_object." +
                            Utilities::int_to_string(id, 2) + ".displacement";
    check_file_exists(file_name,
                      "checkpoint file of the displacement of the solid "
                      "object, given by 'subsection restart' - 'set filename'");
    std::ifstream                 ifs(file_name);
    boost::archive::text_iarchive ia(ifs);
    displacement.load(ia, 0);
  }

  // Re-read pvd handler from output files
  pvdhandler.read(prefix + ".solid_object." + Utilities::int_to_string(id, 2));

  // Reset triangulation position using displacement vector
  move_solid_triangulation_with_displacement();
}


template <int dim, int spacedim>
void
SerialSolid<dim, spacedim>::setup_dof_handler()
{
  displacement_dh.distribute_dofs(*this->displacement_fe);
  displacement.reinit(displacement_dh.n_locally_owned_dofs());
  displacement_since_mapped.reinit(displacement_dh.n_locally_owned_dofs());
  displacement_since_fine_search.reinit(displacement_dh.n_locally_owned_dofs());

  displacement              = 0;
  displacement_since_mapped = 0;
  reset_fine_search_displacement_monitoring();
}

template <int dim, int spacedim>
void
SerialSolid<dim, spacedim>::setup_containers()
{
  // Map : Vertices ID --> Cell iterator vector
  std::map<
    unsigned int,
    std::set<typename Triangulation<dim, spacedim>::active_cell_iterator>>
    vertices_cell_map;
  LetheGridTools::vertices_cell_mapping(*solid_tria, vertices_cell_map);

  // Loop on every cell
  for (const auto &main_cell : solid_tria->active_cell_iterators())
    {
      // Initializing the containers associated with the main cell
      std::vector<typename Triangulation<dim, spacedim>::active_cell_iterator>
        es_main_cell, vs_main_cell;

      // Number of vertices of the main cell
      const unsigned int n_vertices_main_cell = main_cell->n_vertices();

      // Store the vertices index of the main cell in a vector
      std::vector<unsigned int> main_cell_vertex_indices;
      main_cell_vertex_indices.reserve(n_vertices_main_cell);
      for (unsigned int v = 0; v < n_vertices_main_cell; ++v)
        main_cell_vertex_indices.push_back(main_cell->vertex_index(v));

      // Find the cell iterators around the main cell. This includes the main
      // cell itself.
      auto neighboring_cells =
        LetheGridTools::find_cells_around_cell<dim, spacedim>(vertices_cell_map,
                                                              main_cell);

      // Loop on the neighboring cells of the main cell
      for (const auto &neigh_cell : neighboring_cells)
        {
          // Skip the first iterator since it is the main cell itself
          if (neigh_cell == main_cell)
            continue;

          // Number of sharing vertices between main cell and neighboring
          // cell. We know it is high either 1 or 2.
          unsigned int n_sharing_vertices = 0;

          // Loop on the vertices of that of the neighboring cell.
          const unsigned int n_vertices_neigh_cell = neigh_cell->n_vertices();

          for (unsigned int v = 0; v < n_vertices_neigh_cell; ++v)
            {
              unsigned int neigh_cell_vertex_index =
                neigh_cell->vertex_index(v);
              if (std::ranges::find(main_cell_vertex_indices,
                                    neigh_cell_vertex_index) !=
                  main_cell_vertex_indices.end())
                n_sharing_vertices++;
            }
          // Sharing 1 vertex
          if (n_sharing_vertices == 1)
            vs_main_cell.push_back(neigh_cell);
          else // Sharing 2 vertex
            es_main_cell.push_back(neigh_cell);
        }
      es_neighbors.insert(std::make_pair(main_cell, es_main_cell));
      vs_neighbors.insert(std::make_pair(main_cell, vs_main_cell));
    }
}
// Pre-compile the 2D, 3D and the 2D in 3D versions with the types that can
// occur
template class BackgroundCellsSearchTree<2>;
template class BackgroundCellsSearchTree<3>;

template class SerialSolid<1, 2>;
template class SerialSolid<2, 3>;
template class SerialSolid<2>;
template class SerialSolid<3>;
