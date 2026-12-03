// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief This code tests the time averages weighted by the void fraction of
 * AverageVelocitiesWithVoidFraction on a single Q1-Q1 cell with a Q1 void
 * fraction and Trilinos vectors.
 *
 * The void fraction only depends on time and the velocity is affine in space.
 * The time step varies and the averaging starts after a few time steps.
 * The test checks that:
 *   1. the averages match a two-pass reference computed from their
 *      definition, after the first averaged time step, where the covariances
 *      vanish, and at the end of the simulation:
 *        <eps>      = sum_k dt_k eps_k / T,
 *        <eps u>    = sum_k dt_k eps_k u_k / T,
 *        <eps'u'>   = sum_k dt_k (eps_k - <eps>) (u_k - <u>) / T,
 *        <eps'eps'> = sum_k dt_k (eps_k - <eps>)^2 / T,
 *      with T = sum_k dt_k;
 *   2. <eps u> = <eps><u> + <eps'u'> holds, with <u> given by
 *      AverageVelocities;
 *   3. with a void fraction of 1, <eps u> is the average velocity of
 *      AverageVelocities, <eps> is 1 and the covariances vanish.
 */

#include <../tests/fem-dem/average_velocities_with_void_fraction_test_utilities.h>

/**
 * @brief Return the time steps of the simulation, which starts at t = 0.
 *
 * @return The time steps, which vary to check the weights of the averages.
 */
std::vector<double>
get_time_steps()
{
  return {0.1, 0.05, 0.2, 0.1, 0.15, 0.05, 0.1, 0.25};
}

/// Time at which the averaging starts.
constexpr double initial_time_for_average = 0.2;

/// Tolerance on the time at which the averaging starts, as in
/// AverageVelocities.
constexpr double initial_time_tolerance = 1e-6;

/**
 * @brief Check the averages against the two-pass reference and the
 * decomposition <eps u> = <eps><u> + <eps'u'>.
 */
void
check_averages_and_decomposition()
{
  AveragingProblem<3, GlobalVectorType> problem(
    FESystem<3>(FE_Q<3>(1), 3, FE_Q<3>(1), 1), 1, 0, true);
  problem.post_processing.initial_time_for_average_velocities =
    initial_time_for_average;
  problem.setup_dofs(false);

  const std::vector<TimeSample> samples = make_samples(0., get_time_steps());
  std::vector<TimeSample>       averaged_samples;
  for (const TimeSample &sample : samples)
    {
      problem.advance(sample);
      if (sample.time < initial_time_for_average - initial_time_tolerance)
        continue;

      averaged_samples.push_back(sample);
      if (averaged_samples.size() == 1)
        problem.check(averaged_samples, "First averaged time step");
    }
  problem.check(averaged_samples, "End of the simulation");

  // Decomposition at every velocity degree of freedom. The void fraction is
  // uniform, so <eps> is the same in every pressure slot.
  const GlobalVectorType &average_void_fraction_velocities =
    problem.averages.get_average_void_fraction_velocities();
  const GlobalVectorType &covariances =
    problem.averages.get_void_fraction_velocity_covariances();
  const GlobalVectorType &average_velocities =
    *problem.averages.get_average_velocities();

  const FiniteElement<3>              &fe = *problem.fluid_fe;
  std::vector<types::global_dof_index> dof_indices(fe.n_dofs_per_cell());
  QuantityError decomposition{"<eps u> - <eps><u> - <eps'u'>"};
  for (const auto &cell : problem.dof_handler.active_cell_iterators())
    {
      cell->get_dof_indices(dof_indices);

      double average_void_fraction = 0.;
      for (unsigned int i = 0; i < fe.n_dofs_per_cell(); ++i)
        if (fe.system_to_component_index(i).first == 3)
          average_void_fraction =
            average_void_fraction_velocities(dof_indices[i]);

      for (unsigned int i = 0; i < fe.n_dofs_per_cell(); ++i)
        if (fe.system_to_component_index(i).first < 3)
          {
            const types::global_dof_index dof = dof_indices[i];
            decomposition.add(average_void_fraction * average_velocities(dof) +
                                covariances(dof),
                              average_void_fraction_velocities(dof));
          }
    }
  deallog << "Decomposition" << std::endl;
  decomposition.print(problem.mpi_communicator);
  deallog << std::endl;
}

/**
 * @brief Check that, with a void fraction of 1, the averages weighted by the
 * void fraction reduce to those of AverageVelocities.
 */
void
check_unit_void_fraction()
{
  AveragingProblem<3, GlobalVectorType> problem(
    FESystem<3>(FE_Q<3>(1), 3, FE_Q<3>(1), 1), 1, 0, true);
  problem.setup_dofs(false);

  for (const TimeSample &sample : make_samples(0., get_time_steps()))
    {
      problem.velocity_field.set_time(sample.time);
      VectorTools::interpolate(problem.mapping,
                               problem.dof_handler,
                               problem.velocity_field,
                               problem.solution);
      problem.void_fraction_locally_owned = 1.;
      problem.set_void_fraction_from_locally_owned();
      problem.averages.calculate_average_velocities(problem.solution,
                                                    problem.post_processing,
                                                    sample.time,
                                                    sample.time_step);
    }

  const GlobalVectorType &average_void_fraction_velocities =
    problem.averages.get_average_void_fraction_velocities();
  const GlobalVectorType &covariances =
    problem.averages.get_void_fraction_velocity_covariances();
  const GlobalVectorType &average_velocities =
    *problem.averages.get_average_velocities();

  QuantityError velocity_error{"<eps u> - <u>"};
  QuantityError void_fraction_error{"<eps> - 1"};
  QuantityError covariance_error{"<eps'u'>"};
  QuantityError variance_error{"<eps'eps'>"};

  const FiniteElement<3>              &fe = *problem.fluid_fe;
  std::vector<types::global_dof_index> dof_indices(fe.n_dofs_per_cell());
  for (const auto &cell : problem.dof_handler.active_cell_iterators())
    {
      cell->get_dof_indices(dof_indices);
      for (unsigned int i = 0; i < fe.n_dofs_per_cell(); ++i)
        {
          const types::global_dof_index dof = dof_indices[i];
          if (fe.system_to_component_index(i).first < 3)
            {
              velocity_error.add(average_void_fraction_velocities(dof),
                                 average_velocities(dof));
              covariance_error.add(covariances(dof), 0.);
            }
          else
            {
              void_fraction_error.add(average_void_fraction_velocities(dof),
                                      1.);
              variance_error.add(covariances(dof), 0.);
            }
        }
    }

  deallog << "Void fraction of 1" << std::endl;
  velocity_error.print(problem.mpi_communicator);
  void_fraction_error.print(problem.mpi_communicator);
  covariance_error.print(problem.mpi_communicator);
  variance_error.print(problem.mpi_communicator);
  deallog << std::endl;
}

int
main(int argc, char **argv)
{
  try
    {
      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
      initlog();

      check_averages_and_decomposition();
      check_unit_void_fraction();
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
