// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/parameters.h>
#include <core/parameters_cfd_dem.h>
#include <core/utilities.h>

#include <fem-dem/anderson_jackson_filter.h>
#include <fem-dem/cfd_dem_simulation_parameters.h>
#include <fem-dem/fluid_dynamics_sharp.h>

#include <deal.II/base/conditional_ostream.h>
#include <deal.II/base/exceptions.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/parameter_handler.h>
#include <deal.II/base/timer.h>

#include <cstdlib>
#include <exception>
#include <iostream>
#include <string>

using namespace dealii;

/**
 * @brief Anderson-Jackson filter of a snapshot of FluidDynamicsSharp.
 *
 * @tparam dim Number of spatial dimensions.
 */
template <int dim>
class FluidDynamicsSharpFilter : public FluidDynamicsSharp<dim>
{
public:
  /**
   * @brief Constructor.
   *
   * @param[in] simulation_parameters Parameters of the simulation.
   *
   * @param[in] filter_parameters Parameters of the filter.
   */
  FluidDynamicsSharpFilter(
    CFDDEMSimulationParameters<dim>         &simulation_parameters,
    const Parameters::AndersonJacksonFilter &filter_parameters)
    : FluidDynamicsSharp<dim>(simulation_parameters)
    , filter_parameters(filter_parameters)
  {}

  /**
   * @brief Restore the snapshot, filter it and write the filtered fields,
   * without advancing the simulation in time.
   */
  void
  solve() override
  {
    this->initialize_simulation();

    // The filter uses the velocity of the walls at the time of the snapshot.
    this->update_boundary_conditions();

    AndersonJacksonFilter<dim> filter(
      filter_parameters,
      *this->dof_handler,
      *this->get_mapping(),
      this->simulation_parameters.boundary_conditions);
    {
      TimerOutput::Scope timer(this->computing_timer,
                               "Anderson-Jackson filter");
      filter.apply(*this->present_solution, this->get_particle_shapes());
    }
    filter.write_output(*this->simulation_control);

    if (this->simulation_parameters.timer.type != Parameters::Timer::Type::none)
      {
        this->pcout << std::defaultfloat;
        this->computing_timer.print_summary();
      }
  }

private:
  /// Parameters of the filter.
  const Parameters::AndersonJacksonFilter filter_parameters;
};

/**
 * @brief Read the parameters and filter the snapshot.
 *
 * @tparam dim Number of spatial dimensions.
 *
 * @param[in] file_name Name of the parameter file.
 *
 * @param[in] pcout Output stream of the first process.
 */
template <int dim>
void
run(const std::string &file_name, const ConditionalOStream &pcout)
{
  ParameterHandler                  prm;
  CFDDEMSimulationParameters<dim>   simulation_parameters;
  Parameters::AndersonJacksonFilter filter_parameters;
  simulation_parameters.declare(prm,
                                Parameters::get_size_of_subsections(file_name));
  Parameters::AndersonJacksonFilter::declare_parameters(prm);
  prm.parse_input(file_name);
  simulation_parameters.parse(prm);
  filter_parameters.parse_parameters(prm);

  if (Utilities::MPI::this_mpi_process(MPI_COMM_WORLD) == 0)
    {
      print_comment_to_output_file(pcout, prm);
      print_parameters_to_output_file(pcout, prm, file_name);
    }

  FluidDynamicsSharpFilter<dim> problem(simulation_parameters,
                                        filter_parameters);
  problem.solve();
}

int
main(int argc, char *argv[])
{
  try
    {
      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);

      ConditionalOStream pcout(
        std::cout, (Utilities::MPI::this_mpi_process(MPI_COMM_WORLD) == 0));

      auto [options, args] = parse_args(argc, argv);

      // Print version information
      if (options["-V"])
        {
          pcout << "Running: " << concatenate_strings(argc, argv) << std::endl;

          if (Utilities::MPI::this_mpi_process(MPI_COMM_WORLD) == 0)
            print_version_info(pcout);

          return EXIT_SUCCESS;
        }

      if (args.empty())
        {
          pcout << "Usage: " << argv[0] << " input_file" << std::endl;
          return EXIT_FAILURE;
        }

      const std::string  file_name(args[0]);
      const unsigned int dim = get_dimension(file_name);

      if (dim == 2)
        run<2>(file_name, pcout);
      else if (dim == 3)
        run<3>(file_name, pcout);
      else
        return EXIT_FAILURE;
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
