// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief This code tests that the combinations of physics for which the
 * Navier-Stokes solvers have no assembler are rejected instead of being solved
 * with missing terms.
 *
 * Each rejected combination is accompanied by the closest combination that must
 * remain accepted.
 */

// Deal.II includes
#include <deal.II/base/mpi.h>
#include <deal.II/base/parameter_handler.h>

// Lethe
#include <core/parameters.h>

#include <solvers/simulation_parameters.h>

#include <functional>
#include <string>
#include <vector>

// Tests
#include <../tests/tests.h>

using namespace dealii;

/**
 * @brief Set a parameter located in nested subsections.
 *
 * @param[in,out] prm Parameter handler in which the parameter is set.
 *
 * @param[in] path Names of the nested subsections, from the outermost to the
 * innermost.
 *
 * @param[in] name Name of the parameter.
 *
 * @param[in] value Value of the parameter.
 */
void
set_parameter(ParameterHandler               &prm,
              const std::vector<std::string> &path,
              const std::string              &name,
              const std::string              &value)
{
  for (const std::string &subsection : path)
    prm.enter_subsection(subsection);
  prm.set(name, value);
  for (unsigned int i = 0; i < path.size(); ++i)
    prm.leave_subsection();
}

/**
 * @brief Parse a default set of simulation parameters in which only a few
 * parameters are changed and report whether it is accepted.
 *
 * @tparam dim Number of spatial dimensions.
 *
 * @param[in] description Description of the combination, written in the output.
 *
 * @param[in] set_parameters Function that changes the parameters.
 *
 * @param[in] expected_message Word of the error message expected when the
 * combination is rejected, to make sure that it is rejected for the right
 * reason. deal.II wraps the lines of the messages, so only a word without
 * spaces can be searched.
 */
template <int dim>
void
check(const std::string                             &description,
      const std::function<void(ParameterHandler &)> &set_parameters,
      const std::string &expected_message = "none expected")
{
  // A fresh set of parameters is built for each check so that no state is
  // carried over from a previous parse.
  SimulationParameters<dim>     simulation_parameters;
  ParameterHandler              prm;
  Parameters::SizeOfSubsections size_of_subsections;
  size_of_subsections.boundary_conditions = 1;
  size_of_subsections.manifolds           = 1;

  simulation_parameters.declare(prm, size_of_subsections);
  set_parameters(prm);

  deallog << description << " -> ";
  try
    {
      simulation_parameters.parse(prm);
      deallog << "accepted" << std::endl;
    }
  catch (const std::exception &exc)
    {
      const bool is_expected =
        std::string(exc.what()).find(expected_message) != std::string::npos;
      deallog << (is_expected ? "rejected" :
                                "rejected for an unexpected reason")
              << std::endl;
    }
}

template <int dim>
void
test()
{
  deallog << "dim = " << dim << std::endl;

  const std::vector<std::string> fluid = {"physical properties", "fluid 0"};
  const std::vector<std::string> multiphysics = {"multiphysics"};

  const auto non_newtonian = [&](ParameterHandler &prm) {
    set_parameter(prm, fluid, "rheological model", "carreau");
  };
  const auto variable_density = [&](ParameterHandler &prm) {
    set_parameter(prm, fluid, "density model", "isothermal_ideal_gas");
  };
  const auto single_rotating_frame = [&](ParameterHandler &prm) {
    set_parameter(prm, {"velocity source"}, "rotating frame type", "srf");
  };
  const auto cls = [&](ParameterHandler &prm) {
    set_parameter(prm, {"physical properties"}, "number of fluids", "2");
    set_parameter(prm, multiphysics, "cls", "true");
  };
  const auto cahn_hilliard = [&](ParameterHandler &prm) {
    set_parameter(prm, {"physical properties"}, "number of fluids", "2");
    set_parameter(prm,
                  {"physical properties"},
                  "number of material interactions",
                  "1");
    set_parameter(prm, multiphysics, "cahn hilliard", "true");
  };

  // Combinations that no Navier-Stokes assembler supports
  check<dim>("Non-Newtonian fluid", non_newtonian);
  check<dim>("Variable density", variable_density);
  check<dim>(
    "Non-Newtonian fluid with a variable density",
    [&](ParameterHandler &prm) {
      non_newtonian(prm);
      variable_density(prm);
    },
    "non-Newtonian");
  check<dim>("Single rotating frame", single_rotating_frame);
  check<dim>("CLS", cls);
  check<dim>(
    "CLS in a single rotating frame",
    [&](ParameterHandler &prm) {
      cls(prm);
      single_rotating_frame(prm);
    },
    "srf");
  check<dim>("Cahn-Hilliard", cahn_hilliard);
  check<dim>(
    "Cahn-Hilliard in a single rotating frame",
    [&](ParameterHandler &prm) {
      cahn_hilliard(prm);
      single_rotating_frame(prm);
    },
    "srf");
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
