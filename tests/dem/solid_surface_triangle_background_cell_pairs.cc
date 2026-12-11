// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief Test which background cells become candidates to a triangle.
 *
 * The background mesh is a row of 10 cells of size 1 along x: cell i is
 * [i, i+1] x [0, 1] x [0, 1], its center is (i + 0.5, 0.5, 0.5), and the
 * output prints it as i.
 *
 * The solid surface is a rhombus in the plane z = 0.5, from x = 1.5 to
 * x = 5.5. It is made of two triangles that share the edge from
 * (3.5, 0.25, 0.5) to (3.5, 0.75, 0.5):
 * - triangle 0, on the left, with its third vertex at (1.5, 0.5, 0.5);
 * - triangle 1, on the right, with its third vertex at (5.5, 0.5, 0.5).
 * The centers of the background cells are on the line y = 0.5, z = 0.5, which
 * crosses the rhombus. The center of a cell is thus at a whole distance from
 * each triangle: 0 if the line crosses the triangle in the cell, then
 * 1, 2, 3, etc., for the next cells.
 *
 * 1. Mapping. map_solid_in_background_triangulation() maps a triangle to the
 *    background cells whose center is closer to the triangle than the cell
 *    diameter. Here, diameter = sqrt(3) = 1.73, thus the cell this their
 *    distance equal to 0 or 1. It only maps the triangles of a SerialSolid, so
 *    the test gives the mapping it would compute: cells 0 to 4 for triangle 0,
 *    and cells 2 to 6 for triangle 1.
 * 2. Background cell candidates. find_triangle_background_cell_candidates()
 *    must add the neighboring cells of the mapped cells.
 *    Each cell once: cells 0 to 5 for triangle 0, and cells 1 to 7 for
 * triangle 1.
 * 3. Broad search. Four particles are placed:
 *    - at (0.5, 0.5, 0.5), in cell 0, left of the surface;
 *    - at (3.5, 0.5, 0.8), in cell 3, 0.3 above the center of the surface;
 *    - at (7.5, 0.5, 0.5), in cell 7, right of the surface;
 *    - at (9.5, 0.5, 0.5), in cell 9, far from the surface.
 *    particle_solid_surfaces_contact_search() must keep the background cell
 *    candidates that hold a particle: cells 0 and 3 for triangle 0, cells 3
 *    and 7 for triangle 1, and cell 9 for neither.
 */

// Deal.II
#include <deal.II/base/point.h>

#include <deal.II/distributed/tria.h>

#include <deal.II/fe/mapping_q.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/tria.h>
#include <deal.II/grid/tria_description.h>

#include <deal.II/particles/particle.h>
#include <deal.II/particles/particle_handler.h>

// Lethe
#include <core/dem_properties.h>

#include <dem/data_containers.h>
#include <dem/find_cell_neighbors.h>
#include <dem/particle_wall_broad_search.h>

// Tests (with common definitions)
#include <../tests/tests.h>

#include <algorithm>
#include <iterator>
#include <vector>

using namespace dealii;

/**
 * @brief Print the background cells of each (triangle, [background cell])
 * pair, sorted. Background cell i is [i, i+1] x [0, 1] x [0, 1].
 *
 * @param[in] pairs The (triangle, [background cell]) pairs to print.
 */
void
print_pairs(const typename DEM::dem_data_structures<
            3>::triangle_background_cell_candidates &pairs)
{
  for (const auto &[triangle, background_cells] : pairs)
    {
      // The center of cell i is at x = i + 0.5
      std::vector<int> cell_indices;
      cell_indices.reserve(background_cells.size());
      for (const auto &background_cell : background_cells)
        cell_indices.push_back(static_cast<int>(background_cell->center()[0]));
      std::ranges::sort(cell_indices);

      deallog << "Triangle " << triangle->active_cell_index() << ":";
      if (cell_indices.empty())
        deallog << " none";
      for (const int cell_index : cell_indices)
        deallog << " " << cell_index;
      deallog << std::endl;
    }
}

void
test()
{
  // Background mesh: a row of 10 cells of size 1 along x
  parallel::distributed::Triangulation<3> background_triangulation(
    MPI_COMM_WORLD);
  GridGenerator::subdivided_hyper_rectangle(background_triangulation,
                                            {10, 1, 1},
                                            Point<3>(0., 0., 0.),
                                            Point<3>(10., 1., 1.));

  // Background cells first_cell to last_cell
  const auto background_cells = [&](const unsigned int first_cell,
                                    const unsigned int last_cell) {
    std::vector<typename Triangulation<3>::active_cell_iterator> cells;
    cells.reserve(last_cell - first_cell + 1);
    for (unsigned int i = first_cell; i <= last_cell; ++i)
      cells.push_back(
        GridTools::find_active_cell_around_point(background_triangulation,
                                                 Point<3>(i + 0.5, 0.5, 0.5)));
    return cells;
  };

  // Solid surface: a rhombus in the plane z = 0.5, made of a left and a right
  // triangle that share the edge x = 3.5
  Triangulation<2, 3>      solid_triangulation;
  std::vector<CellData<2>> triangles(2, CellData<2>(3));
  triangles[0].vertices = {0, 1, 2};
  triangles[1].vertices = {3, 2, 1};
  solid_triangulation.create_triangulation({Point<3>(1.5, 0.5, 0.5),
                                            Point<3>(3.5, 0.25, 0.5),
                                            Point<3>(3.5, 0.75, 0.5),
                                            Point<3>(5.5, 0.5, 0.5)},
                                           triangles,
                                           SubCellData());
  const auto left_triangle  = solid_triangulation.begin_active();
  const auto right_triangle = std::next(left_triangle);

  // 1. Mapping that map_solid_in_background_triangulation() would compute:
  // the cells whose center is at distance 0 or 1 from the triangle
  const typename DEM::dem_data_structures<
    3>::solid_surfaces_triangles_to_their_background_cells::value_type
    mapped_triangles = {{left_triangle, background_cells(0, 4)},
                        {right_triangle, background_cells(2, 6)}};

  deallog << "Background cells mapped to each triangle (given by the test)"
          << std::endl;
  print_pairs(mapped_triangles);

  // 2. Candidates of each triangle: the mapped cells and their neighbors
  typename DEM::dem_data_structures<3>::cells_total_neighbor_list
    cells_total_neighbor_list;
  find_full_cell_neighbors<3>(background_triangulation,
                              cells_total_neighbor_list);

  typename DEM::dem_data_structures<3>::triangle_background_cell_candidates
    triangle_background_cell_candidates;
  find_triangle_background_cell_candidates<3>(
    mapped_triangles,
    cells_total_neighbor_list,
    triangle_background_cell_candidates);

  deallog << "Candidate background cells of each triangle" << std::endl;
  print_pairs(triangle_background_cell_candidates);

  // 3. Broad search, with particles in cells 0, 3, 7 and 9
  MappingQ<3>                   mapping(1);
  Particles::ParticleHandler<3> particle_handler(
    background_triangulation,
    mapping,
    DEM::DEMProperties::PropertiesIndex::n_properties);
  const std::vector<Point<3>> particle_locations = {Point<3>(0.5, 0.5, 0.5),
                                                    Point<3>(3.5, 0.5, 0.8),
                                                    Point<3>(7.5, 0.5, 0.5),
                                                    Point<3>(9.5, 0.5, 0.5)};
  for (unsigned int particle_id = 0; particle_id < particle_locations.size();
       ++particle_id)
    {
      const Point<3> &location = particle_locations[particle_id];
      const auto      cell =
        GridTools::find_active_cell_around_point(background_triangulation,
                                                 location);
      particle_handler.insert_particle(
        Particles::Particle<3>(location,
                               mapping.transform_real_to_unit_cell(cell,
                                                                   location),
                               particle_id),
        cell);
    }

  const typename DEM::dem_data_structures<
    3>::background_cell_candidates_for_each_triangles_of_each_solid_surface
    background_cell_candidates_for_each_triangles_of_each_solid_surface = {
      triangle_background_cell_candidates};
  typename DEM::dem_data_structures<
    3>::background_cell_candidates_for_each_triangles_of_each_solid_surface
    kept_triangle_background_cell_candidates;
  particle_solid_surfaces_contact_search<3>(
    background_cell_candidates_for_each_triangles_of_each_solid_surface,
    particle_handler,
    kept_triangle_background_cell_candidates);

  deallog << "Candidate background cells kept by the broad search, with "
             "particles in cells 0, 3, 7 and 9"
          << std::endl;
  print_pairs(kept_triangle_background_cell_candidates[0]);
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
