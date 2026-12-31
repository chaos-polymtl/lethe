// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief Test the merge of the two parts of the Rushton mixer, which are Lethe
 * grids, into the triangulation of a mortar simulation.
 *
 * The merged mesh is refined once, so that the radius of the interface is only
 * constant if the manifold of the rotor is still attached to it after the
 * merge. Without baffles, the boundary ids of the stator have a gap, but those
 * of the rotor must be shifted by the same value.
 */

// Deal.II includes
#include <deal.II/base/mpi.h>

#include <deal.II/distributed/tria.h>

#include <deal.II/fe/mapping_q.h>

// Lethe
#include <core/grids.h>
#include <core/mortar_coupling_manager.h>
#include <core/parameters.h>
#include <core/periodic_boundary.h>

// Tests (with common definitions)
#include <../tests/tests.h>

#include <iostream>
#include <memory>
#include <string>
#include <tuple>
#include <vector>

/**
 * @brief Merge the two parts of a mixer and report the cells, the boundary ids
 * and the dimensions of the interface.
 *
 * @param[in] grid_arguments The grid arguments of both parts.
 */
void
test(const std::string &grid_arguments)
{
  constexpr unsigned int dim = 3;
  const MPI_Comm         mpi_communicator(MPI_COMM_WORLD);

  // Stator mesh parameters
  Parameters::Mesh<dim> mesh_parameters;
  mesh_parameters.type               = Parameters::Mesh<dim>::Type::lethe;
  mesh_parameters.grid_type          = "rushton_stator";
  mesh_parameters.grid_arguments     = grid_arguments;
  mesh_parameters.initial_refinement = 1;

  // Rotor mesh parameters
  Parameters::Mortar<dim> mortar_parameters;
  mortar_parameters.enable = true;
  mortar_parameters.rotor_mesh =
    std::make_shared<Parameters::Mesh<dim>>(mesh_parameters);
  mortar_parameters.rotor_mesh->grid_type = "rushton_rotor";
  mortar_parameters.stator_boundary_id    = 0;
  mortar_parameters.rotor_boundary_id     = 10; // after shifting
  mortar_parameters.radius_tolerance      = 1e-8;

  // The manifolds come from the grids, and there is no periodic boundary
  Parameters::Manifolds                manifolds_parameters;
  const Parameters::PeriodicBoundaries periodic_boundaries;

  parallel::distributed::Triangulation<dim> triangulation(mpi_communicator);
  read_mesh_and_manifolds_for_stator_and_rotor(triangulation,
                                               mesh_parameters,
                                               manifolds_parameters,
                                               false,
                                               periodic_boundaries,
                                               mortar_parameters);

  // Count the cells of each half and the faces of each boundary
  std::vector<unsigned int> n_cells(2, 0);
  std::vector<unsigned int> n_boundary_faces(11, 0);
  for (const auto &cell : triangulation.active_cell_iterators())
    if (cell->is_locally_owned())
      {
        n_cells.at(cell->material_id())++;
        for (const auto &face : cell->face_iterators())
          if (face->at_boundary())
            n_boundary_faces.at(face->boundary_id())++;
      }
  Utilities::MPI::sum(n_cells, mpi_communicator, n_cells);
  Utilities::MPI::sum(n_boundary_faces, mpi_communicator, n_boundary_faces);

  // The second function throws if the radius of the interface is not constant
  const std::vector<unsigned int> n_subdivisions =
    compute_number_interface_cells(triangulation, mortar_parameters);
  const std::vector<double> interface_dimensions =
    std::get<0>(compute_interface_dimensions_circular(triangulation,
                                                      MappingQ<dim>(1),
                                                      mortar_parameters));

  if (Utilities::MPI::this_mpi_process(mpi_communicator) == 0)
    {
      deallog << "Grid arguments: \"" << grid_arguments << "\"" << std::endl;
      deallog << "Number of stator cells : " << n_cells[0] << std::endl;
      deallog << "Number of rotor cells : " << n_cells[1] << std::endl;
      for (unsigned int id = 0; id < n_boundary_faces.size(); ++id)
        deallog << "Boundary id " << id
                << " face count : " << n_boundary_faces[id] << std::endl;
      deallog << "Circumferential subdivisions : " << n_subdivisions[0]
              << std::endl;
      deallog << "Axial subdivisions : " << n_subdivisions[1] << std::endl;
      deallog << "Interface radius : " << interface_dimensions[0] << std::endl;
      deallog << "Interface height : " << interface_dimensions[1] << std::endl;
    }
}

int
main(int argc, char *argv[])
{
  try
    {
      initlog();
      Utilities::MPI::MPI_InitFinalize mpi_init(argc, argv, 1);
      test("number of angular cells = 12");
      test("number of angular cells = 12 : number of baffles = 0");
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
