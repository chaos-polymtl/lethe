// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief This code tests the time averages weighted by the void fraction of
 * AverageVelocitiesWithVoidFraction at every degree of freedom, when the void
 * fraction and the fluid use different finite elements and degree of freedom
 * numberings, with the vector types of the matrix-based and matrix-free
 * solvers.
 *
 * The void fraction and the velocity are affine in space with time-dependent
 * coefficients, so that the void fraction is represented exactly by its
 * finite element and that its interpolation at the velocity support points is
 * exact. The reference averages are computed independently at the support
 * point of every locally owned degree of freedom, from their definition. The
 * maximal relative error of every averaged quantity is printed for every
 * configuration.
 */

#include <../tests/fem-dem/average_velocities_with_void_fraction_test_utilities.h>

/**
 * @brief Accumulate the averages over a few time steps for one configuration
 * and compare them with the reference.
 *
 * @param[in] fluid_fe Finite element of the velocity and pressure.
 *
 * @param[in] void_fraction_degree Degree of the FE_Q void fraction.
 *
 * @param[in] renumber_with_cuthill_mckee If true, the fluid degrees of
 * freedom are renumbered with the Cuthill-McKee algorithm.
 *
 * @param[in] label Description of the configuration.
 */
template <int dim, typename VectorType>
void
check(const FiniteElement<dim> &fluid_fe,
      const unsigned int        void_fraction_degree,
      const bool                renumber_with_cuthill_mckee,
      const std::string        &label)
{
  AveragingProblem<dim, VectorType> problem(fluid_fe,
                                            void_fraction_degree,
                                            1,
                                            false);
  problem.setup_dofs(renumber_with_cuthill_mckee);

  const std::vector<TimeSample> samples =
    make_samples(0., {0.1, 0.1, 0.05, 0.2, 0.1, 0.15});
  for (const TimeSample &sample : samples)
    problem.advance(sample);

  problem.check(samples, label);
}

int
main(int argc, char *argv[])
{
  try
    {
      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
      mpi_initlog();

      using LDVector = LinearAlgebra::distributed::Vector<double>;

      // Matrix-based solver: FESystem(fe_u, dim, fe_p, 1)
      check<3, GlobalVectorType>(FESystem<3>(FE_Q<3>(1), 3, FE_Q<3>(1), 1),
                                 1,
                                 true,
                                 "3D Q1-Q1, void fraction Q1, Cuthill-McKee, "
                                 "global vector");
      check<3, GlobalVectorType>(FESystem<3>(FE_Q<3>(2), 3, FE_Q<3>(1), 1),
                                 1,
                                 true,
                                 "3D Q2-Q1, void fraction Q1, Cuthill-McKee, "
                                 "global vector");
      check<3, GlobalVectorType>(FESystem<3>(FE_Q<3>(1), 3, FE_Q<3>(1), 1),
                                 2,
                                 true,
                                 "3D Q1-Q1, void fraction Q2, Cuthill-McKee, "
                                 "global vector");
      check<3, GlobalVectorType>(FESystem<3>(FE_Q<3>(2), 3, FE_Q<3>(2), 1),
                                 1,
                                 false,
                                 "3D Q2-Q2, void fraction Q1, no renumbering, "
                                 "global vector");
      check<2, GlobalVectorType>(FESystem<2>(FE_Q<2>(2), 2, FE_Q<2>(1), 1),
                                 1,
                                 true,
                                 "2D Q2-Q1, void fraction Q1, Cuthill-McKee, "
                                 "global vector");

      // Matrix-free solver: FESystem(FE_Q(k), dim + 1)
      check<3, LDVector>(FESystem<3>(FE_Q<3>(1), 4),
                         1,
                         true,
                         "3D Q1-Q1, void fraction Q1, Cuthill-McKee, "
                         "deal.II vector");
      check<3, LDVector>(FESystem<3>(FE_Q<3>(2), 4),
                         1,
                         true,
                         "3D Q2-Q2, void fraction Q1, Cuthill-McKee, "
                         "deal.II vector");
      check<2, LDVector>(FESystem<2>(FE_Q<2>(1), 3),
                         2,
                         true,
                         "2D Q1-Q1, void fraction Q2, Cuthill-McKee, "
                         "deal.II vector");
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
