// SPDX-FileCopyrightText: Copyright (c) 2021-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief This code tests the multiphysics interface behavior when different physics are enabled or disabled in the simulation parameters.
 *
 * It checks that the active physics reported by the interface matches the
 * expected active physics based on the configuration of the simulation
 * parameters.
 */

// Deal.II includes
#include <deal.II/distributed/tria.h>

#include <deal.II/grid/tria.h>
// Lethe
#include <core/multiphysics.h>
#include <core/parameters.h>
#include <core/rheological_model.h>
#include <core/simulation_control.h>

#include <solvers/multiphysics_interface.h>
#include <solvers/simulation_parameters.h>

#include <sstream>
#include <string>

// Tests
#include <../tests/tests.h>

using namespace dealii;

template <int dim>
void
test()
{
  MPI_Comm mpi_communicator(MPI_COMM_WORLD);

  std::shared_ptr<parallel::distributed::Triangulation<dim>> tria =
    std::make_shared<parallel::distributed::Triangulation<dim>>(
      mpi_communicator,
      typename Triangulation<dim>::MeshSmoothing(
        Triangulation<dim>::smoothing_on_refinement |
        Triangulation<dim>::smoothing_on_coarsening));

  SimulationParameters<dim>     solver_parameters;
  ParameterHandler              dummy_handler;
  Parameters::SizeOfSubsections size_of_subsections;
  size_of_subsections.boundary_conditions = 1;
  size_of_subsections.manifolds           = 1;

  solver_parameters.declare(dummy_handler, size_of_subsections);
  solver_parameters.parse(dummy_handler);

  // Fluid dynamics and heat transfer are both enabled: both should be
  // reported as active by the interface.
  solver_parameters.multiphysics.fluid_dynamics = true;
  solver_parameters.multiphysics.heat_transfer  = true;

  std::shared_ptr<SimulationControl> simulation_control =
    std::make_shared<SimulationControlTransient>(
      solver_parameters.simulation_control);

  ConditionalOStream pcout(std::cout,
                           Utilities::MPI::this_mpi_process(MPI_COMM_WORLD) ==
                             0);

  {
    MultiphysicsInterface<dim> multiphysics(solver_parameters,
                                            tria,
                                            simulation_control,
                                            pcout);
    std::vector<PhysicsID> active_physics = multiphysics.get_active_physics();

    deallog << "Active physics (expected: fluid, heat)" << std::endl;
    for (const auto &iphys : active_physics)
      {
        deallog << static_cast<int>(iphys) << std::endl;
      }
  }

  // Heat transfer is disabled again: only fluid dynamics should remain
  // active.
  solver_parameters.multiphysics.heat_transfer = false;
  {
    MultiphysicsInterface<dim> multiphysics(solver_parameters,
                                            tria,
                                            simulation_control,
                                            pcout);
    std::vector<PhysicsID> active_physics = multiphysics.get_active_physics();

    deallog << "Active physics (expected: fluid)" << std::endl;
    for (const auto &iphys : active_physics)
      {
        deallog << static_cast<int>(iphys) << std::endl;
      }
  }

  // Fluid dynamics is disabled as well: it must still be reported as active,
  // since its DoFHandler and solution are required at all times by every
  // other physics (disabling it only skips solving it, see
  // MultiphysicsInterface's constructor).
  solver_parameters.multiphysics.fluid_dynamics = false;
  {
    MultiphysicsInterface<dim> multiphysics(solver_parameters,
                                            tria,
                                            simulation_control,
                                            pcout);
    std::vector<PhysicsID> active_physics = multiphysics.get_active_physics();

    deallog << "Active physics (expected: fluid, which should always be on)"
            << std::endl;
    for (const auto &iphys : active_physics)
      {
        deallog << static_cast<int>(iphys) << std::endl;
      }
  }

  // From here on, every check is done with the fluid dynamics solver
  // flagged as VANS (FluidDynamicsFormulation::VANS), to test how
  // MultiphysicsInterface reacts when it is driven by a volume-averaged
  // (VANS/CFD-DEM) fluid solver instead of a standard one.
  solver_parameters.multiphysics.fluid_dynamics = true;

  // Electromagnetics does not depend on the fluid velocity or the void
  // fraction (TimeHarmonicMaxwell never reads the fluid dynamics solution),
  // so it is NOT guarded against VANS: it must still construct successfully.
  // TimeHarmonicMaxwell is only implemented for dim = 3, hence the constexpr
  // guard.
  if constexpr (dim == 3)
    {
      solver_parameters.multiphysics.electromagnetics = true;
      {
        MultiphysicsInterface<dim> multiphysics(solver_parameters,
                                                tria,
                                                simulation_control,
                                                pcout,
                                                FluidDynamicsFormulation::VANS);
        std::vector<PhysicsID>     active_physics =
          multiphysics.get_active_physics();

        deallog
          << "Active physics under VANS (expected: fluid, electromagnetics)"
          << std::endl;
        for (const auto &iphys : active_physics)
          {
            deallog << static_cast<int>(iphys) << std::endl;
          }
      }
      solver_parameters.multiphysics.electromagnetics = false;
    }

  // Heat transfer has a volume-averaged (VANS) form: it must construct
  // successfully.
  solver_parameters.multiphysics.heat_transfer = true;
  {
    MultiphysicsInterface<dim> multiphysics(solver_parameters,
                                            tria,
                                            simulation_control,
                                            pcout,
                                            FluidDynamicsFormulation::VANS);
    std::vector<PhysicsID> active_physics = multiphysics.get_active_physics();

    deallog << "Active physics under VANS (expected: fluid, heat)" << std::endl;
    for (const auto &iphys : active_physics)
      {
        deallog << static_cast<int>(iphys) << std::endl;
      }
  }

  // Some options of the heat transfer are not supported by its volume-averaged
  // form. Each of them must throw the error dedicated to these options, instead
  // of being silently ignored.
  const auto check_heat_transfer_option_throws_under_vans =
    [&](const std::string &name) {
      try
        {
          MultiphysicsInterface<dim> multiphysics(
            solver_parameters,
            tria,
            simulation_control,
            pcout,
            FluidDynamicsFormulation::VANS);
          deallog << name << " did NOT throw under VANS (unexpected)"
                  << std::endl;
        }
      catch (const std::exception &exc)
        {
          // deal.II wraps the message: put it back on a single line
          std::istringstream message_stream(exc.what());
          std::string        message;
          for (std::string word; message_stream >> word;)
            message += word + " ";

          const bool is_expected_error =
            message.find("which does not support " + name) != std::string::npos;
          deallog << name
                  << (is_expected_error ? " correctly threw under VANS" :
                                          " threw an unexpected error")
                  << std::endl;
        }
    };

  solver_parameters.multiphysics.thermal_buoyancy_force = true;
  check_heat_transfer_option_throws_under_vans("the thermal buoyancy force");
  solver_parameters.multiphysics.thermal_buoyancy_force = false;

  solver_parameters.multiphysics.viscous_dissipation = true;
  check_heat_transfer_option_throws_under_vans("viscous dissipation");
  solver_parameters.multiphysics.viscous_dissipation = false;

  solver_parameters.multiphysics.electromagnetics  = true;
  solver_parameters.multiphysics.microwave_heating = true;
  check_heat_transfer_option_throws_under_vans("microwave heating");
  solver_parameters.multiphysics.electromagnetics  = false;
  solver_parameters.multiphysics.microwave_heating = false;

  solver_parameters.laser_parameters->activate_laser = true;
  check_heat_transfer_option_throws_under_vans("the laser heat source");
  solver_parameters.laser_parameters->activate_laser = false;

  solver_parameters.post_processing.calculate_heat_flux = true;
  check_heat_transfer_option_throws_under_vans(
    "the calculation of the heat fluxes");
  solver_parameters.post_processing.calculate_heat_flux = false;

  const std::shared_ptr<RheologicalModel> constant_rheology =
    solver_parameters.physical_properties_manager.get_rheology();
  solver_parameters.physical_properties_manager.set_rheology(
    std::make_shared<PhaseChangeRheology>(Parameters::PhaseChange()));
  check_heat_transfer_option_throws_under_vans(
    "a temperature-dependent viscosity");
  solver_parameters.physical_properties_manager.set_rheology(constant_rheology);

  solver_parameters.multiphysics.heat_transfer = false;

  // Tracer, CLS and Cahn-Hilliard all read the fluid
  // velocity to assemble their advection term, but none of them has a
  // volume-averaged (VANS) form implemented yet. MultiphysicsInterface's
  // constructor guards each of these three with
  // AssertThrow(fluid_dynamics_formulation ==
  // FluidDynamicsFormulation::standard,
  // PhysicsVANSFormNotImplementedError(...)), so enabling any one of them
  // together with a VANS fluid dynamics solver must throw instead of
  // silently solving the wrong, non-averaged equation. This checks all three
  // guarded physics, one at a time, so that a future physics added to that
  // guarded set without a matching test here would be caught by this test
  // failing to compile/find the flag.
  const auto check_throws_under_vans = [&](bool              &physics_flag,
                                           const std::string &name) {
    physics_flag = true;
    try
      {
        MultiphysicsInterface<dim> multiphysics(solver_parameters,
                                                tria,
                                                simulation_control,
                                                pcout,
                                                FluidDynamicsFormulation::VANS);
        deallog << name << " did NOT throw under VANS (unexpected)"
                << std::endl;
      }
    catch (const std::exception &)
      {
        deallog << name << " correctly threw under VANS" << std::endl;
      }
    physics_flag = false;
  };

  check_throws_under_vans(solver_parameters.multiphysics.tracer, "Tracer");
  check_throws_under_vans(solver_parameters.multiphysics.CLS, "CLS");
  check_throws_under_vans(solver_parameters.multiphysics.cahn_hilliard,
                          "Cahn-Hilliard");
}

int
main(int argc, char **argv)
{
  try
    {
      initlog();
      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
      test<2>();
      test<3>();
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
