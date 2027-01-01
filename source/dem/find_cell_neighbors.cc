// SPDX-FileCopyrightText: Copyright (c) 2020-2027 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <dem/find_cell_neighbors.h>

#include <deal.II/grid/grid_tools.h>

#include <algorithm>
#include <cmath>
#include <map>

using namespace DEM;

template <int dim, bool reciprocal>
void
find_cell_neighbors(
  const parallel::distributed::Triangulation<dim> &triangulation,
  const std::array<double, dim> &periodic_offset_per_direction,
  typename dem_data_structures<dim>::cells_neighbor_list
    &cells_local_neighbor_list,
  typename dem_data_structures<dim>::cells_neighbor_list
    &cells_ghost_neighbor_list)
{
  using NeighborCell = typename dem_data_structures<dim>::NeighborCell;

  // The output vectors of the function are cells_local_neighbor_list and
  // cells_ghost_neighbor_list. The first contains all the local neighbors cells
  // of all local cells; while the second contains all the ghost cells of all
  // local cells. They are two vectors with size of the number of active cells.
  // The first elements of all vectors are the main cells
  std::vector<NeighborCell> local_neighbor_vector;
  std::vector<NeighborCell> ghost_neighbor_vector;

  // This set is used to avoid repetition of adjacent cells. For instance if
  // cell B is recognized as the neighbor of cell A, cell A will not be added to
  // the neighbor list of cell B again.
  typename dem_data_structures<dim>::cell_set total_cell_list;

  // For each cell, the cell vertices are found and used to find adjacent cells.
  // The reason is to find the cells located on the corners of the main cell.
  const auto v_to_c = GridTools::vertex_to_cell_map(triangulation);

  // Groups of vertices that coincide through the periodic boundaries, and group
  // of each of these vertices
  std::map<unsigned int, std::vector<unsigned int>> coinciding_vertex_groups;
  std::map<unsigned int, unsigned int> vertex_to_coinciding_vertex_group;
  if (std::ranges::any_of(periodic_offset_per_direction,
                          [](const double offset) { return offset != 0.; }))
    GridTools::collect_coinciding_vertices(triangulation,
                                           coinciding_vertex_groups,
                                           vertex_to_coinciding_vertex_group);
  const std::vector<Point<dim>> &vertices = triangulation.get_vertices();

  // Add a cell to one of the lists of neighbors of the main cell, if it is not
  // already there with the same offset
  auto add_neighbor =
    [&](const typename Triangulation<dim>::active_cell_iterator &neighbor,
        const Tensor<1, dim>                                    &offset) {
      // If the neighbor is a local cell, it is skipped if it has already been a
      // main cell
      const bool is_ghost = neighbor->is_ghost();
      if (!is_ghost &&
          (!neighbor->is_locally_owned() || total_cell_list.contains(neighbor)))
        return;

      auto &neighbor_vector =
        is_ghost ? ghost_neighbor_vector : local_neighbor_vector;
      if (std::ranges::none_of(neighbor_vector, [&](const NeighborCell &other) {
            return other.cell == neighbor && other.periodic_offset == offset;
          }))
        neighbor_vector.push_back({neighbor, offset});
    };

  // Group the neighbors by offset, those which are not periodic first
  auto compare_offsets = [](const NeighborCell &one, const NeighborCell &two) {
    const bool one_is_periodic = one.periodic_offset != Tensor<1, dim>();
    const bool two_is_periodic = two.periodic_offset != Tensor<1, dim>();
    if (one_is_periodic != two_is_periodic)
      return two_is_periodic;
    for (int d = 0; d < dim; ++d)
      if (one.periodic_offset[d] != two.periodic_offset[d])
        return one.periodic_offset[d] < two.periodic_offset[d];
    return false;
  };

  // Looping over the cells owned by the processor
  for (const auto &cell : triangulation.active_cell_iterators())
    {
      if (!cell->is_locally_owned())
        continue;

      // The first element of each vector is the cell itself.
      local_neighbor_vector.assign(1, {cell, Tensor<1, dim>()});
      ghost_neighbor_vector.assign(1, {cell, Tensor<1, dim>()});

      if constexpr (!reciprocal)
        total_cell_list.insert(cell);

      for (const unsigned int vertex : cell->vertex_indices())
        {
          const unsigned int vertex_index = cell->vertex_index(vertex);
          for (const auto &neighbor : v_to_c[vertex_index])
            add_neighbor(neighbor, Tensor<1, dim>());

          // The periodic neighbors are the cells around the vertices that
          // coincide with this one
          const auto group =
            vertex_to_coinciding_vertex_group.find(vertex_index);
          if (group == vertex_to_coinciding_vertex_group.end())
            continue;

          for (const unsigned int coinciding_vertex :
               coinciding_vertex_groups.at(group->second))
            {
              if (coinciding_vertex == vertex_index)
                continue;

              // The translation between the two vertices is a whole number of
              // periods in each direction. It is rounded, so that all the cells
              // have exactly the same offsets.
              const Tensor<1, dim> translation =
                vertices[vertex_index] - vertices[coinciding_vertex];
              Tensor<1, dim> offset;
              for (int d = 0; d < dim; ++d)
                if (periodic_offset_per_direction[d] != 0.)
                  offset[d] = std::round(translation[d] /
                                         periodic_offset_per_direction[d]) *
                              periodic_offset_per_direction[d];
              Assert((translation - offset).norm() < 1e-3 * cell->diameter(),
                     ExcMessage("The translation between two periodic vertices "
                                "is not a multiple of the periodic offsets."));

              for (const auto &neighbor : v_to_c[coinciding_vertex])
                add_neighbor(neighbor, offset);
            }
        }

      // The main cell remains the first element of each vector, as the contact
      // search expects: its offset is zero and the sort is stable
      std::stable_sort(local_neighbor_vector.begin(),
                       local_neighbor_vector.end(),
                       compare_offsets);
      std::stable_sort(ghost_neighbor_vector.begin(),
                       ghost_neighbor_vector.end(),
                       compare_offsets);

      cells_local_neighbor_list.push_back(local_neighbor_vector);
      if (ghost_neighbor_vector.size() > 1)
        cells_ghost_neighbor_list.push_back(ghost_neighbor_vector);
    }
}

// This function finds the full neighbor list (with repetition) of all the
// active cells in the triangulation. Because particle-floating mesh
// contacts need all the particles located in ALL the neighbor cells of
// the main cell to search for possible collisions with the floating mesh.
template <int dim>
void
find_full_cell_neighbors(
  const parallel::distributed::Triangulation<dim> &triangulation,
  typename dem_data_structures<dim>::cells_total_neighbor_list
    &cells_total_neighbor_list)
{
  auto v_to_c = GridTools::vertex_to_cell_map(triangulation);

  // Looping over cells
  for (const auto &cell : triangulation.active_cell_iterators())
    {
      // If the cell is owned by the processor
      if (cell->is_locally_owned())
        {
          std::vector<typename Triangulation<dim>::active_cell_iterator>
            full_neighbor_vector(0);

          full_neighbor_vector.push_back(cell);

          for (unsigned int vertex = 0; vertex < cell->n_vertices(); ++vertex)
            {
              for (const auto &neighbor : v_to_c[cell->vertex_index(vertex)])
                {
                  if (neighbor->is_locally_owned())
                    {
                      auto search_iterator =
                        std::find(full_neighbor_vector.begin(),
                                  full_neighbor_vector.end(),
                                  neighbor);

                      if (search_iterator == full_neighbor_vector.end())
                        {
                          full_neighbor_vector.push_back(neighbor);
                        }
                    }
                }
            }

          cells_total_neighbor_list.insert(
            {cell->global_active_cell_index(), full_neighbor_vector});
        }
    }
}

template void
find_cell_neighbors<2, false>(
  const parallel::distributed::Triangulation<2> &triangulation,
  const std::array<double, 2>                   &periodic_offset_per_direction,
  dem_data_structures<2>::cells_neighbor_list   &cells_local_neighbor_list,
  dem_data_structures<2>::cells_neighbor_list   &cells_ghost_neighbor_list);

template void
find_cell_neighbors<3, false>(
  const parallel::distributed::Triangulation<3> &triangulation,
  const std::array<double, 3>                   &periodic_offset_per_direction,
  dem_data_structures<3>::cells_neighbor_list   &cells_local_neighbor_list,
  dem_data_structures<3>::cells_neighbor_list   &cells_ghost_neighbor_list);

template void
find_cell_neighbors<2, true>(
  const parallel::distributed::Triangulation<2> &triangulation,
  const std::array<double, 2>                   &periodic_offset_per_direction,
  dem_data_structures<2>::cells_neighbor_list   &cells_local_neighbor_list,
  dem_data_structures<2>::cells_neighbor_list   &cells_ghost_neighbor_list);

template void
find_cell_neighbors<3, true>(
  const parallel::distributed::Triangulation<3> &triangulation,
  const std::array<double, 3>                   &periodic_offset_per_direction,
  dem_data_structures<3>::cells_neighbor_list   &cells_local_neighbor_list,
  dem_data_structures<3>::cells_neighbor_list   &cells_ghost_neighbor_list);

template void
find_full_cell_neighbors<2>(
  const parallel::distributed::Triangulation<2>     &triangulation,
  dem_data_structures<2>::cells_total_neighbor_list &cells_total_neighbor_list);

template void
find_full_cell_neighbors<3>(
  const parallel::distributed::Triangulation<3>     &triangulation,
  dem_data_structures<3>::cells_total_neighbor_list &cells_total_neighbor_list);
