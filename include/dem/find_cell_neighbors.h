// SPDX-FileCopyrightText: Copyright (c) 2020-2027 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_find_cell_neighbors_h
#define lethe_find_cell_neighbors_h

#include <dem/data_containers.h>

#include <deal.II/distributed/tria.h>

#include <array>

using namespace dealii;

/**
 * @brief Finds the neighbor list (without repetition) of all the active
 * cells in the triangulation, periodic neighbors included.
 *
 * It uses the vertices of the cells to find the neighbors of each cell, i.e.
 * the cells that share at least one vertex with it. A neighbor is found once
 * per shared vertex (e.g. 4 times for a face neighbor in 3D), but it is added
 * only once to the list of the cell. Unless reciprocal is true, a local cell
 * that was already a main cell is not added as a neighbor either, since the
 * pair is already in its own list. 2 types of container are used for cell
 * neighbors : local-local cells and local-ghost cells. In both of them, the
 * main cell is always a local cell.
 *
 * The periodic neighbors of a cell are the cells that share at least one
 * vertex with it through a periodic boundary, i.e. one of their vertices is
 * the periodic image of one of its vertices. The periodic offset of a neighbor
 * is the translation that brings it next to the cell. In a small domain, a
 * cell can be a neighbor more than once, with different offsets. The
 * neighbors which are not periodic come first, followed by the periodic ones,
 * grouped by offset.
 *
 * @tparam dim An integer that denotes the dimension of the space in which
 * the problem is solved.
 * @tparam reciprocal A boolean that denotes if the cells_local_neighbor_list of
 * cell i and j contains cell j and i, respectively.
 *
 * @param[in] triangulation Triangulation to access the information of the cells
 * @param[in] periodic_offset_per_direction Array whose component d is the
 * signed periodic offset of the domain along direction d, or 0 if this
 * direction is not periodic. The periodic neighbors are not searched if it is
 * zero.
 * @param[out] cells_local_neighbor_list A vector (with size of the local cell
 * number) of vectors (local adjacent cells of each local cell). First element
 * of each set shows the main cell itself
 * @param[out] cells_ghost_neighbor_list A vector (with size of the number of
 * local cells with ghost neighbors) of vectors (ghost adjacent cells of each
 * local cell). First element of each set shows the main cell itself
 */
template <int dim, bool reciprocal = false>
void
find_cell_neighbors(
  const parallel::distributed::Triangulation<dim> &triangulation,
  const std::array<double, dim> &periodic_offset_per_direction,
  typename DEM::dem_data_structures<dim>::cells_neighbor_list
    &cells_local_neighbor_list,
  typename DEM::dem_data_structures<dim>::cells_neighbor_list
    &cells_ghost_neighbor_list);

/**
 * @brief Finds the full neighbor list (with repetition) of all the active
 * cells in the triangulation.
 *
 * This function is used in particle-floating mesh contacts, as in this
 * situation, we need to define all the particles located in the neighbor cells
 * of the background cell (cut by the floating mesh) as contact candidates
 *
 * @param triangulation Triangulation to access the information of the cells
 * @param cells_total_neighbor_list An unordered_map (with size of the local
 * cell number) of vectors (all adjacent cells of each local cell)
 */
template <int dim>
void
find_full_cell_neighbors(
  const parallel::distributed::Triangulation<dim> &triangulation,
  typename DEM::dem_data_structures<dim>::cells_total_neighbor_list
    &cells_total_neighbor_list);

#endif
