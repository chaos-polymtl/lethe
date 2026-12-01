// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief Test the (triangle, [background cell]) pairs of a solid surface, and
 * the broad search that keeps the background cells that hold a particle.
 *
 * A square of 8 triangles is mapped in a background mesh of 4 x 4 x 4 cells.
 * find_triangle_background_cell_pairs() must give one pair per triangle, in
 * the order of the active cell indices. The pair of a triangle must hold each
 * background cell that is mapped to the triangle or that neighbors a cell
 * mapped to the triangle, once. The test compares the pairs with this set,
 * computed directly from the mapping and the neighbor list of each cell.
 * Particles are then placed in a few cells. The test checks that the broad
 * search keeps, for each triangle, exactly the background cells that hold a
 * particle.
 */

// Deal.II
#include <deal.II/base/point.h>
#include <deal.II/base/tensor.h>

#include <deal.II/distributed/tria.h>

#include <deal.II/fe/mapping_q.h>

#include <deal.II/grid/grid_generator.h>

#include <deal.II/particles/particle.h>
#include <deal.II/particles/particle_handler.h>

// Lethe
#include <core/dem_properties.h>
#include <core/parameters.h>
#include <core/serial_solid.h>
#include <core/solid_objects_parameters.h>

#include <dem/data_containers.h>
#include <dem/find_cell_neighbors.h>
#include <dem/particle_wall_broad_search.h>

// Tests (with common definitions)
#include <../tests/tests.h>

#include <cstddef>
#include <map>
#include <memory>
#include <set>
#include <utility>
#include <vector>

using namespace dealii;

/**
 * @brief Check that the pairs hold exactly the expected background cells of
 * each triangle, each once, and that there is one pair per triangle, in the
 * order of the active cell indices.
 *
 * @param[in] pairs The (triangle, [background cell]) pairs to check.
 * @param[in] expected_pairs The expected (triangle active cell index,
 * background cell global active cell index) pairs.
 */
void
check_pairs(const typename DEM::dem_data_structures<
              3>::triangle_background_cell_candidates &pairs,
            const std::set<std::pair<unsigned int, types::global_cell_index>>
              &expected_pairs)
{
  std::set<std::pair<unsigned int, types::global_cell_index>> found_pairs;
  std::size_t n_background_cells             = 0;
  bool        one_pair_per_triangle_in_order = true;
  for (unsigned int pair_index = 0; pair_index < pairs.size(); ++pair_index)
    {
      const auto &[triangle, background_cells] = pairs[pair_index];
      for (const auto &background_cell : background_cells)
        found_pairs.insert({triangle->active_cell_index(),
                            background_cell->global_active_cell_index()});
      n_background_cells += background_cells.size();

      // The active cell index increases strictly from one pair to the next if
      // each triangle has one pair, in the order of the active cell indices
      if (pair_index > 0)
        one_pair_per_triangle_in_order =
          one_pair_per_triangle_in_order &&
          pairs[pair_index - 1].first->active_cell_index() <
            triangle->active_cell_index();
    }

  deallog << "Triangles: " << pairs.size()
          << ", background cells of the triangles: " << n_background_cells
          << ", expected: " << expected_pairs.size() << std::endl;
  deallog << "Each expected background cell stored once for its triangle: "
          << (found_pairs == expected_pairs &&
                  found_pairs.size() == n_background_cells ?
                "yes" :
                "no")
          << std::endl;
  deallog << "One pair per triangle, in the order of the active cell indices: "
          << (one_pair_per_triangle_in_order ? "yes" : "no") << std::endl;
}

/**
 * @brief Print the background cells paired with each triangle.
 *
 * @param[in] pairs The (triangle active cell index, background cell global
 * active cell index) pairs.
 */
void
print_cells_of_triangles(
  const std::set<std::pair<unsigned int, types::global_cell_index>> &pairs)
{
  std::map<unsigned int, std::vector<types::global_cell_index>>
    cells_of_triangle;
  for (const auto &[triangle_index, cell_index] : pairs)
    cells_of_triangle[triangle_index].push_back(cell_index);
  for (const auto &[triangle_index, cells] : cells_of_triangle)
    {
      deallog << "Triangle " << triangle_index << ", background cells:";
      for (const auto cell_index : cells)
        deallog << " " << cell_index;
      deallog << std::endl;
    }
}

void
test()
{
  // Background mesh of 4 x 4 x 4 cells
  parallel::distributed::Triangulation<3> background_triangulation(
    MPI_COMM_WORLD);
  GridGenerator::hyper_cube(background_triangulation, -1., 1.);
  background_triangulation.refine_global(2);

  // Solid surface: a horizontal square of 8 triangles near a corner of the
  // background mesh, so that some background cells are far from it
  auto solid_parameters =
    std::make_shared<Parameters::RigidSolidObject<2, 3>>();
  solid_parameters->solid_mesh.type      = Parameters::Mesh<2, 3>::Type::dealii;
  solid_parameters->solid_mesh.grid_type = "hyper_rectangle";
  solid_parameters->solid_mesh.grid_arguments = "0.3, 0.3 : 0.9, 0.9 : false";
  solid_parameters->solid_mesh.initial_refinement = 0;
  solid_parameters->solid_mesh.simplex            = true;
  solid_parameters->solid_mesh.translation        = Tensor<1, 3>({0., 0., 0.9});
  solid_parameters->solid_mesh.rotation_axis      = Tensor<1, 3>({1., 0., 0.});
  solid_parameters->solid_mesh.rotation_angle     = 0.;
  SerialSolid<2, 3> solid(solid_parameters, 0);

  // Map the triangles in the background mesh, and find the neighbors of the
  // background cells
  BackgroundCellsSearchTree<3> background_cells_search_tree;
  background_cells_search_tree.build(background_triangulation);
  const auto mapped_triangles =
    solid.map_solid_in_background_triangulation(background_cells_search_tree);

  typename DEM::dem_data_structures<3>::cells_total_neighbor_list
    cells_total_neighbor_list;
  find_full_cell_neighbors<3>(background_triangulation,
                              cells_total_neighbor_list);

  typename DEM::dem_data_structures<3>::triangle_background_cell_candidates
    triangle_background_cell_pairs;
  find_triangle_background_cell_pairs<3>(mapped_triangles,
                                         cells_total_neighbor_list,
                                         triangle_background_cell_pairs);

  // Expected pairs: a background cell is paired with the triangles mapped to
  // the cell or to one of its neighbors. The neighbor list of a cell starts
  // with the cell itself.
  std::map<types::global_cell_index, std::set<unsigned int>>
    mapped_triangles_of_cell;
  for (const auto &[triangle, background_cells] : mapped_triangles)
    for (const auto &background_cell : background_cells)
      mapped_triangles_of_cell[background_cell->global_active_cell_index()]
        .insert(triangle->active_cell_index());

  std::set<std::pair<unsigned int, types::global_cell_index>> expected_pairs;
  for (const auto &[cell_index, neighbors] : cells_total_neighbor_list)
    for (const auto &neighbor : neighbors)
      {
        const auto triangles_of_neighbor =
          mapped_triangles_of_cell.find(neighbor->global_active_cell_index());
        if (triangles_of_neighbor != mapped_triangles_of_cell.end())
          for (const unsigned int triangle_index :
               triangles_of_neighbor->second)
            expected_pairs.insert({triangle_index, cell_index});
      }

  deallog << "All pairs" << std::endl;
  check_pairs(triangle_background_cell_pairs, expected_pairs);
  print_cells_of_triangles(expected_pairs);

  // Place one particle at the center of every third background cell, so that
  // some cells near the solid surface, paired with different triangles, hold
  // a particle and the others do not
  MappingQ<3>                   mapping(1);
  Particles::ParticleHandler<3> particle_handler(
    background_triangulation,
    mapping,
    DEM::DEMProperties::PropertiesIndex::n_properties);
  std::set<types::global_cell_index> cells_with_particles;
  unsigned int                       particle_id = 0;
  for (const auto &cell : background_triangulation.active_cell_iterators())
    if (cell->active_cell_index() % 3 == 0)
      {
        particle_handler.insert_particle(
          Particles::Particle<3>(cell->center(),
                                 Point<3>(0.5, 0.5, 0.5),
                                 particle_id++),
          cell);
        cells_with_particles.insert(cell->global_active_cell_index());
      }

  const typename DEM::dem_data_structures<
    3>::solid_surfaces_triangle_background_cell_candidates
    solid_surfaces_triangle_background_cell_pairs = {
      triangle_background_cell_pairs};
  typename DEM::dem_data_structures<
    3>::solid_surfaces_triangle_background_cell_candidates
    triangle_background_cell_candidates;
  particle_solid_surfaces_contact_search<3>(
    solid_surfaces_triangle_background_cell_pairs,
    particle_handler,
    triangle_background_cell_candidates);

  // Expected candidates: the pairs whose background cell holds a particle
  std::set<std::pair<unsigned int, types::global_cell_index>>
    expected_candidates;
  for (const auto &[triangle_index, cell_index] : expected_pairs)
    if (cells_with_particles.count(cell_index) > 0)
      expected_candidates.insert({triangle_index, cell_index});

  deallog << "Broad search" << std::endl;
  check_pairs(triangle_background_cell_candidates[0], expected_candidates);
  print_cells_of_triangles(expected_candidates);
}

int
main(int argc, char **argv)
{
  try
    {
      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);

      initlog();
      test();
    }
  catch (std::exception &exc)
    {
      std::cerr << std::endl
                << std::endl
                << "----------------------------------------------------"
                << std::endl;
      std::cerr << "Exception on processing: " << std::endl
                << exc.what() << std::endl
                << "Aborting!" << std::endl
                << "----------------------------------------------------"
                << std::endl;
      return 1;
    }
  catch (...)
    {
      std::cerr << std::endl
                << std::endl
                << "----------------------------------------------------"
                << std::endl;
      std::cerr << "Unknown exception!" << std::endl
                << "Aborting!" << std::endl
                << "----------------------------------------------------"
                << std::endl;
      return 1;
    }
  return 0;
}
