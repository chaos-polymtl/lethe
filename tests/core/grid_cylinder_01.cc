// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief Tests the generation of the Lethe cylinder grid.
 *
 * The grid is only implemented in 3D, so only dim = spacedim = 3 is tested. All
 * four cylinder types (classic, balanced, squared and regularized) are
 * exercised with the same geometric arguments. For each configuration, the
 * number of active cells, the number of vertices, the mesh volume and the
 * number of faces carrying each boundary id are reported.
 */

// Deal.II
#include <deal.II/fe/mapping_q.h>

#include <deal.II/grid/grid_out.h>
#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/tria.h>

// Lethe
#include <core/grid_cylinder.h>

// Tests (with common definitions)
#include <../tests/tests.h>

#include <fstream>
#include <map>

void
test(const std::string &grid_type, const std::string &grid_arguments)
{
  deallog << "==================================================" << std::endl;
  deallog << "Grid type     : " << grid_type << std::endl;
  deallog << "Grid arguments: \"" << grid_arguments << "\"" << std::endl;

  Triangulation<3, 3> triangulation;
  GridCylinder<3, 3>  grid(grid_type, grid_arguments);
  grid.make_grid(triangulation);
  // Refine once to have a good volume approximation. The regularized
  // grid is already pre-refined internally, so we skip the extra
  // refinement in that case.
  if (grid_type != "cylinder_regularized")
    triangulation.refine_global(1);

  deallog << "Number of active cells : " << triangulation.n_active_cells()
          << std::endl;
  deallog << "Number of vertices     : " << triangulation.n_vertices()
          << std::endl;
  // Use a Q2 mapping so that the cylinder volume is integrated
  // consistently with the curved CylindricalManifold attached to the
  // mesh; a linear mapping would underestimate the volume of the
  // cylindrical boundary cells.
  const MappingQ<3> mapping(2);
  deallog << "Mesh volume            : "
          << GridTools::volume(triangulation, mapping) << std::endl;

  // Count the number of faces per boundary id
  std::map<types::boundary_id, unsigned int> boundary_face_count;
  for (const auto &cell : triangulation.active_cell_iterators())
    for (unsigned int f = 0; f < GeometryInfo<3>::faces_per_cell; ++f)
      if (cell->face(f)->at_boundary())
        boundary_face_count[cell->face(f)->boundary_id()]++;

  for (const auto &[id, count] : boundary_face_count)
    deallog << "Boundary id " << static_cast<int>(id)
            << " face count : " << count << std::endl;

  // Write in VTK format to a separate file so that it can
  // be opened in ParaView as a visual double-check.
  GridOut           go;
  const std::string vtk_filename = "grid_" + grid_type + ".vtk";
  std::ofstream     vtk_out(vtk_filename);
  go.write_vtk(triangulation, vtk_out);
}

int
main()
{
  try
    {
      initlog();

      // Common cylinder arguments: "subdivisions : radius : half_height"
      const std::string grid_arguments = "4:0.5:1.0";

      test("cylinder_classic", grid_arguments);
      test("cylinder_balanced", grid_arguments);
      test("cylinder_squared", grid_arguments);
      test("cylinder_regularized", grid_arguments);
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
