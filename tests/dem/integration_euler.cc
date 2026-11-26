// SPDX-FileCopyrightText: Copyright (c) 2020-2022, 2025 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief This test checks the performance of the explicit Euler integrator
 * class.
 */

// Deal.II includes
#include <deal.II/fe/mapping_q.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/tria.h>

#include <deal.II/particles/particle.h>
#include <deal.II/particles/particle_handler.h>
#include <deal.II/particles/particle_iterator.h>

// Lethe
#include <core/dem_properties.h>
#include <core/parameters_lagrangian.h>

#include <dem/dem_solver_parameters.h>
#include <dem/explicit_euler_integrator.h>

// Tests (with common definitions)
#include <../tests/tests.h>

using namespace dealii;

template <int dim, typename PropertiesIndex>
void
test()
{
  // Creating the mesh and refinement
  parallel::distributed::Triangulation<dim> tr(MPI_COMM_WORLD);
  int                                       hyper_cube_length = 1;
  GridGenerator::hyper_cube(tr,
                            -1 * hyper_cube_length,
                            hyper_cube_length,
                            true);
  int refinement_number = 2;
  tr.refine_global(refinement_number);
  MappingQ<dim> mapping(1);

  // Defining general simulation parameters
  // Gravitational acceleration = 0, 0, -9.81 m/s2
  Tensor<1, dim> g{{0, 0, -9.81}};

  // Time step
  constexpr double dt = 0.00001;

  // Defining particle handler
  Particles::ParticleHandler<dim> particle_handler(
    tr, mapping, PropertiesIndex::n_properties);

  // Inserting one particle at x = 0 , y = 0 and z = 0 m
  Point<3> position1 = {0, 0, 0};
  int      id        = 0;

  DEMSolverParameters<dim> dem_parameters;
  // Lagrangian physical properties
  Parameters::Lagrangian::LagrangianPhysicalProperties &lpp =
    dem_parameters.lagrangian_physical_properties;
  lpp.particle_type_number = 1;
  lpp.density_particle.push_back(2500);

  Particles::Particle<dim> particle1(position1, position1, id);

  typename Triangulation<dim>::active_cell_iterator particle_cell =
    GridTools::find_active_cell_around_point(tr, particle1.get_location());

  // Inserting one particle and defining its properties
  Particles::ParticleIterator<dim> pit =
    particle_handler.insert_particle(particle1, particle_cell);

  pit->get_properties()[DEM::DEMProperties::PropertiesIndex::type] = 1;
  pit->get_properties()[DEM::DEMProperties::PropertiesIndex::dp]   = 0.005;
  // Velocity
  pit->get_properties()[DEM::DEMProperties::PropertiesIndex::v_x] = 0;
  pit->get_properties()[DEM::DEMProperties::PropertiesIndex::v_y] = 0;
  pit->get_properties()[DEM::DEMProperties::PropertiesIndex::v_z] = 0;
  // Angular velocity
  pit->get_properties()[DEM::DEMProperties::PropertiesIndex::omega_x] = 0;
  pit->get_properties()[DEM::DEMProperties::PropertiesIndex::omega_y] = 0;
  pit->get_properties()[DEM::DEMProperties::PropertiesIndex::omega_z] = 0;
  // Mass
  pit->get_properties()[DEM::DEMProperties::PropertiesIndex::mass] = 1;

  std::vector<Tensor<1, 3>> torque;
  std::vector<Tensor<1, 3>> force;
  std::vector<double>       MOI;
  torque.push_back(Tensor<1, dim>({0, 0, 0}));
  force.push_back(Tensor<1, dim>({0, 0, 0}));
  MOI.push_back(1);

  // Calling explicit Euler integrator
  ExplicitEulerIntegrator<dim, DEM::DEMProperties::PropertiesIndex>
    integrator_object;
  integrator_object.integrate(particle_handler, g, dt, torque, force, MOI);

  // Output
  for (auto particle_iterator = particle_handler.begin();
       particle_iterator != particle_handler.end();
       ++particle_iterator)
    {
      deallog << "The new position of the particle in z direction after " << dt
              << " seconds is: " << particle_iterator->get_location()[2]
              << std::endl;
    }
}

int
main(int argc, char **argv)
{
  try
    {
      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);

      initlog();
      test<3, DEM::DEMProperties::PropertiesIndex>();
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
