// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief Test the structure of the Navier-Stokes mortar coupling matrix.
 *
 * The matrix which contains only the mortar terms must have a symmetric
 * velocity-velocity block (symmetric interior penalty method), and its
 * velocity-pressure block must be the opposite of the transpose of its
 * pressure-velocity block. This is not the case if the test functions are not
 * associated with the same degrees of freedom as the trial functions.
 */

#include <deal.II/distributed/tria.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_q_bubbles.h>
#include <deal.II/fe/fe_q_iso_q1.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/mapping_q.h>
#include <deal.II/fe/mapping_q_cache.h>

#include <deal.II/lac/full_matrix.h>

#include <deal.II/physics/transformations.h>

// clang-format off
#include <../tests/tests.h>
#include "./tests.h"
// clang-format on

using namespace dealii;

/**
 * @brief Assemble the mortar coupling matrix and check its structure.
 *
 * @tparam dim Number of spatial dimensions.
 *
 * @param[in] fe Finite element, with dim velocity components and a pressure.
 * @param[in] degree Degree of the mapping.
 * @param[in] rotation_angle Rotation angle of the rotor, in radians.
 */
template <int dim>
void
test(const FESystem<dim> &fe,
     const unsigned int   degree,
     const double         rotation_angle)
{
  const double       radius               = 0.5;
  const double       outer_radius         = 1.0;
  const unsigned int n_global_refinements = 1;
  const unsigned int rotor_boundary_id    = 0;
  const unsigned int stator_boundary_id   = 5;

  // The rotor is rotated through the mapping, as in the solvers
  parallel::distributed::Triangulation<dim> tria(MPI_COMM_WORLD);
  hyper_cube_with_cylindrical_hole(radius, outer_radius, 0.0, tria);
  tria.refine_global(n_global_refinements);

  MappingQCache<dim> mapping(degree);
  mapping.initialize(
    MappingQ<dim>(degree),
    tria,
    [&](const auto &cell, const auto &point) {
      if (cell->center().norm() > radius)
        return point;

      return static_cast<Point<dim>>(
        Physics::Transformations::Rotations::rotation_matrix_2d(
          rotation_angle) *
        point);
    },
    false);

  DoFHandler<dim> dof_handler(tria);
  dof_handler.distribute_dofs(fe);

  AffineConstraints<double> constraints;
  constraints.reinit(dof_handler.locally_owned_dofs(),
                     DoFTools::extract_locally_relevant_dofs(dof_handler));
  constraints.close();

  const auto mortar_manager = std::make_shared<MortarManagerCircle<dim>>(
    std::vector<unsigned int>{4 * Utilities::pow(2, n_global_refinements + 1),
                              1},
    std::vector<double>{radius, 1.0},
    construct_quadrature(QGauss<dim>(degree + 1)),
    rotation_angle);

  const std::shared_ptr<CouplingEvaluationBase<dim, double>> evaluator =
    std::make_shared<NavierStokesCouplingEvaluationSIPG<dim, double>>(
      mapping, dof_handler, /*kinematic_viscosity = */ 1.0);

  const CouplingOperator<dim, double> coupling_operator(mapping,
                                                        dof_handler,
                                                        constraints,
                                                        evaluator,
                                                        mortar_manager,
                                                        rotor_boundary_id,
                                                        stator_boundary_id,
                                                        /*sip_factor = */ 1.0);

  // Assemble the matrix with the mortar terms only
  DynamicSparsityPattern dsp(dof_handler.n_dofs());
  DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints, true);
  coupling_operator.add_sparsity_pattern_entries(dsp);

  TrilinosWrappers::SparseMatrix system_matrix;
  system_matrix.reinit(dof_handler.locally_owned_dofs(),
                       dof_handler.locally_owned_dofs(),
                       dsp,
                       MPI_COMM_WORLD);
  coupling_operator.add_system_matrix_entries(system_matrix);
  system_matrix.compress(VectorOperation::add);

  // Compare each entry with its transpose
  FullMatrix<double> matrix(dof_handler.n_dofs());
  for (const auto &entry : system_matrix)
    matrix(entry.row(), entry.column()) = entry.value();

  const IndexSet pressure_dofs =
    DoFTools::extract_dofs(dof_handler,
                           fe.component_mask(FEValuesExtractors::Scalar(dim)));

  double velocity_block_error = 0.0;
  double pressure_block_error = 0.0;
  for (unsigned int i = 0; i < matrix.m(); ++i)
    for (unsigned int j = 0; j < matrix.n(); ++j)
      {
        const bool is_pressure_i = pressure_dofs.is_element(i);
        const bool is_pressure_j = pressure_dofs.is_element(j);

        if (!is_pressure_i && !is_pressure_j)
          velocity_block_error =
            std::max(velocity_block_error,
                     std::abs(matrix(i, j) - matrix(j, i)));
        else
          pressure_block_error =
            std::max(pressure_block_error,
                     std::abs(matrix(i, j) + matrix(j, i)));
      }

  const double tolerance = 1e-12 * matrix.linfty_norm();

  deallog << fe.get_name() << ", rotation angle = " << rotation_angle
          << std::endl;
  deallog << "  velocity block is symmetric: "
          << (velocity_block_error < tolerance ? "yes" : "no") << std::endl;
  deallog << "  pressure blocks are skew-symmetric: "
          << (pressure_block_error < tolerance ? "yes" : "no") << std::endl;
}

int
main(int argc, char **argv)
{
  try
    {
      initlog();
      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);

      // Aligned and non-aligned rotor and stator meshes
      for (const double rotation_angle : {0.0, 0.1})
        {
          // Finite elements of the matrix-based solver
          test<2>(FESystem<2>(FE_Q<2>(1), 2, FE_Q<2>(1), 1), 1, rotation_angle);
          test<2>(FESystem<2>(FE_Q_Bubbles<2>(1), 2, FE_Q<2>(1), 1),
                  1,
                  rotation_angle);
          test<2>(FESystem<2>(FE_Q<2>(2), 2, FE_Q<2>(1), 1), 2, rotation_angle);

          // Finite elements of the matrix-free solver
          test<2>(FESystem<2>(FE_Q<2>(1), 3), 1, rotation_angle);
          test<2>(FESystem<2>(FE_Q<2>(2), 3), 2, rotation_angle);

          // Element of the coarsest multigrid level with the parameter
          // mg coarse grid use fe q iso q1
          test<2>(FESystem<2>(FE_Q_iso_Q1<2>(2), 3), 2, rotation_angle);
        }
    }
  catch (const std::exception &exc)
    {
      std::cerr << exc.what() << std::endl;
      return 1;
    }
}
