// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief This code tests that the time averages weighted by the void fraction
 * of AverageVelocitiesWithVoidFraction survive a mesh adaptation, with the
 * vector types of the matrix-based and matrix-free solvers.
 *
 * For every configuration, the test accumulates the averages over a few time
 * steps, refines the mesh uniformly through prepare_for_mesh_adaptation() and
 * post_mesh_adaptation(), as the solvers do, and carries out one more time
 * step. The averages are compared with the reference at every degree of
 * freedom before the refinement, right after it and after the last time step.
 *
 * The void fraction only depends on time and the velocity is affine in space,
 * so that every accumulated sum is affine in space and is transferred exactly
 * to the refined mesh: the errors after the refinement must vanish. A transfer
 * that misses one of the sums would make the corresponding errors after the
 * refinement large.
 */

#include <../tests/fem-dem/average_velocities_with_void_fraction_test_utilities.h>

/**
 * @brief Carry out the test for one configuration.
 *
 * @param[in] fluid_fe Finite element of the velocity and pressure.
 *
 * @param[in] label Description of the configuration.
 */
template <int dim, typename VectorType>
void
check(const FiniteElement<dim> &fluid_fe, const std::string &label)
{
  AveragingProblem<dim, VectorType> problem(fluid_fe, 1, 1, true);
  problem.setup_dofs(true);

  const std::vector<TimeSample> samples =
    make_samples(0., {0.1, 0.05, 0.2, 0.1, 0.15});
  const std::vector<TimeSample> samples_before_refinement(samples.begin(),
                                                          samples.end() - 1);

  for (const TimeSample &sample : samples_before_refinement)
    problem.advance(sample);
  problem.check(samples_before_refinement, label + ", before the refinement");

  problem.averages.prepare_for_mesh_adaptation();
  problem.triangulation.refine_global(1);
  problem.setup_dofs(true);
  problem.averages.post_mesh_adaptation();
  problem.check(samples_before_refinement, label + ", after the refinement");

  problem.advance(samples.back());
  problem.check(samples, label + ", one time step after the refinement");
}

int
main(int argc, char *argv[])
{
  try
    {
      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
      mpi_initlog();

      using LDVector = LinearAlgebra::distributed::Vector<double>;

      check<3, GlobalVectorType>(FESystem<3>(FE_Q<3>(1), 3, FE_Q<3>(1), 1),
                                 "3D Q1-Q1, global vector");
      check<2, GlobalVectorType>(FESystem<2>(FE_Q<2>(2), 2, FE_Q<2>(1), 1),
                                 "2D Q2-Q1, global vector");
      check<3, LDVector>(FESystem<3>(FE_Q<3>(1), 4),
                         "3D Q1-Q1, deal.II vector");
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
