// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief This code tests that the time averages weighted by the void fraction
 * of AverageVelocitiesWithVoidFraction are restored by a restart, with the
 * vector types of the matrix-based and matrix-free solvers.
 *
 * For every vector type, the test:
 *   1. accumulates the averages over a few time steps and writes a
 *      checkpoint, through save() and the serialization of the vectors it
 *      returns, as the solvers do;
 *   2. restarts on a new triangulation, DoFHandlers and averaging object,
 *      through read(), the deserialization of the vectors it returns and
 *      sanitize_after_restart(), and compares the restored averages with the
 *      reference of the time steps accumulated before the checkpoint;
 *   3. carries out one more time step and compares the averages with the
 *      reference of all the time steps;
 *   4. restarts again and resets the averages with
 *      zero_average_after_restart(), so that the averages of the following
 *      time steps only include these time steps;
 *   5. verifies that read() throws when the checkpoint does not contain the
 *      time averages weighted by the void fraction.
 *
 * For deal.II vectors, the sums are deserialized in the ghosted vectors, so a
 * restart that does not restore the locally owned sums from them would
 * accumulate from zero after the restart, which step 3 detects. For Trilinos
 * vectors, the sums are deserialized in the locally owned vectors, since
 * SolutionTransfer::deserialize() writes into its target vectors and a
 * Trilinos vector with ghost entries is read-only: with several processes, a
 * debug build asserts if a ghosted vector is given to the deserialization.
 */

#include <../tests/fem-dem/average_velocities_with_void_fraction_test_utilities.h>

#include <deal.II/numerics/solution_transfer.h>

/// Number of global refinements of the mesh.
constexpr unsigned int n_refinements = 2;

/**
 * @brief Write the averages and the triangulation in a checkpoint.
 *
 * @param[in] problem Problem whose averages are written.
 *
 * @param[in] prefix Prefix of the checkpoint files.
 */
template <int dim, typename VectorType>
void
write_checkpoint(AveragingProblem<dim, VectorType> &problem,
                 const std::string                 &prefix)
{
  const std::vector<const VectorType *> sum_vectors =
    problem.averages.save(prefix);
  SolutionTransfer<dim, VectorType> solution_transfer(problem.dof_handler);
  solution_transfer.prepare_for_serialization(sum_vectors);
  problem.triangulation.save(prefix + ".triangulation");
}

/**
 * @brief Read the triangulation and the averages from a checkpoint, as the
 * solvers do, without sanitizing the averages.
 *
 * @param[in,out] problem Problem whose triangulation is still the coarse mesh.
 *
 * @param[in] prefix Prefix of the checkpoint files.
 */
template <int dim, typename VectorType>
void
read_checkpoint(AveragingProblem<dim, VectorType> &problem,
                const std::string                 &prefix)
{
  problem.triangulation.load(prefix + ".triangulation");
  problem.setup_dofs(false);

  std::vector<VectorType *>         sum_vectors = problem.averages.read(prefix);
  SolutionTransfer<dim, VectorType> solution_transfer(problem.dof_handler);
  solution_transfer.deserialize(sum_vectors);
}

/**
 * @brief Carry out the five steps of the test for one vector type.
 *
 * @param[in] fluid_fe Finite element of the velocity and pressure.
 *
 * @param[in] label Description of the configuration.
 */
template <int dim, typename VectorType>
void
check(const FiniteElement<dim> &fluid_fe, const std::string &label)
{
  const std::string prefix = "restart_" + std::to_string(dim) + "d";

  const std::vector<TimeSample> samples =
    make_samples(0., {0.1, 0.05, 0.2, 0.1, 0.15});
  const std::vector<TimeSample> samples_before_checkpoint(samples.begin(),
                                                          samples.end() - 1);

  // 1. Accumulate and write the checkpoint
  {
    AveragingProblem<dim, VectorType> problem(fluid_fe,
                                              1,
                                              n_refinements,
                                              false);
    problem.setup_dofs(true);
    for (const TimeSample &sample : samples_before_checkpoint)
      problem.advance(sample);
    write_checkpoint(problem, prefix);
  }

  // 2. and 3. Restart, then carry out one more time step
  {
    AveragingProblem<dim, VectorType> problem(fluid_fe, 1, 0, false);
    read_checkpoint(problem, prefix);
    problem.averages.sanitize_after_restart(
      samples_before_checkpoint.back().time);
    problem.check(samples_before_checkpoint, label + ", after the restart");

    problem.advance(samples.back());
    problem.check(samples, label + ", one time step after the restart");
  }

  // 4. Restart and reset the averages
  {
    AveragingProblem<dim, VectorType> problem(fluid_fe, 1, 0, false);
    read_checkpoint(problem, prefix);
    problem.averages.zero_average_after_restart();
    problem.averages.sanitize_after_restart(
      samples_before_checkpoint.back().time);

    const std::vector<TimeSample> samples_after_reset =
      make_samples(samples_before_checkpoint.back().time, {0.1, 0.2});
    for (const TimeSample &sample : samples_after_reset)
      problem.advance(sample);
    problem.check(samples_after_reset,
                  label + ", two time steps after the reset");
  }

  // 5. Restart from a checkpoint without the time averages weighted by the void
  // fraction. Every process throws, since every process checks the file.
  {
    AveragingProblem<dim, VectorType> problem(fluid_fe, 1, 0, false);
    problem.setup_dofs(false);
    try
      {
        problem.averages.read("checkpoint_without_void_fraction_averages");
        deallog << label << ", missing checkpoint: no exception" << std::endl;
      }
    catch (const std::exception &)
      {
        deallog << label << ", missing checkpoint: exception thrown"
                << std::endl;
      }
    deallog << std::endl;
  }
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
      check<2, LDVector>(FESystem<2>(FE_Q<2>(2), 3),
                         "2D Q2-Q2, deal.II vector");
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
