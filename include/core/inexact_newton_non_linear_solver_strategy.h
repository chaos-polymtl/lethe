// SPDX-FileCopyrightText: Copyright (c) 2021-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_inexact_newton_non_linear_solver_strategy_h
#define lethe_inexact_newton_non_linear_solver_strategy_h

#include <core/physics_solver_strategy.h>

#include <iomanip>

/**
 * @brief Non-linear solver for non-linear systems of equations which uses an inexact
 * Newton method with \f$\alpha\f$ relaxation to ensure that the residual is
 * monotonically decreasing.
 *
 * It allows to reuse the matrix and avoid its reassembly for every Newton step.
 *
 */
template <typename VectorType>
class InexactNewtonNonLinearSolverStrategy
  : public PhysicsSolverStrategy<VectorType>
{
public:
  /**
   * @brief Constructor.
   *
   * @param[in] physics_solver A pointer to the physics solver to which the
   * non-linear solver is attached.
   *
   * @param[in] param Non-linear solver parameters as specified in the
   * simulation parameter file.
   *
   */
  InexactNewtonNonLinearSolverStrategy(
    PhysicsSolver<VectorType>         *physics_solver,
    const Parameters::NonLinearSolver &param);


  /**
   * @brief Solve the non-linear system of equations.
   *
   */
  void
  solve() override;

private:
  bool matrix_requires_assembly;
};

template <typename VectorType>
InexactNewtonNonLinearSolverStrategy<VectorType>::
  InexactNewtonNonLinearSolverStrategy(
    PhysicsSolver<VectorType>         *physics_solver,
    const Parameters::NonLinearSolver &params)
  : PhysicsSolverStrategy<VectorType>(physics_solver, params)
  , matrix_requires_assembly(true)
{}

template <typename VectorType>
void
InexactNewtonNonLinearSolverStrategy<VectorType>::solve()
{
  double global_res;
  double current_res;
  double last_res;
  this->outer_iteration = 0;
  last_res              = 1e6;
  current_res           = 1e6;
  global_res            = 1e6;

  // current_res and global_res are different as one is defined based on the l2
  // norm of the residual vector (current_res) and the other (global_res) is
  // defined by the physical solver and may differ from the l2_norm of the
  // residual vector. Only the global_res is compared to the tolerance in order
  // to evaluate if the nonlinear system is solved. Only current_res is used for
  // the alpha scheme as this scheme only monitors the convergence of the
  // non-linear system of equation (the matrix problem).

  PhysicsSolver<VectorType> *solver = this->physics_solver;

  const double rescale_metric = solver->get_residual_rescale_metric();

  auto &evaluation_point = solver->get_evaluation_point();
  auto &present_solution = solver->get_present_solution();

  if (!this->params.reuse_matrix)
    matrix_requires_assembly = true;

  while ((global_res > this->params.tolerance) &&
         this->outer_iteration < this->params.max_iterations)
    {
      evaluation_point = present_solution;

      if (matrix_requires_assembly)
        {
          solver->assemble_system_matrix();
          solver->setup_preconditioner();
        }

      const bool assemble_rhs_this_iteration =
        this->params.force_rhs_calculation || this->outer_iteration == 0;
      if (assemble_rhs_this_iteration)
        solver->assemble_system_rhs();

      if (this->outer_iteration == 0)
        {
          auto &system_rhs = solver->get_system_rhs();
          current_res      = system_rhs.l2_norm() / rescale_metric;
          last_res         = current_res;
        }

      if (this->params.verbosity != Parameters::Verbosity::quiet)
        {
          solver->pcout << "Newton iteration: " << this->outer_iteration
                        << "  - Residual:  " << current_res << std::endl;
        }

      if (this->skip_linear_solve_if_fresh_rhs_is_already_converged(
            assemble_rhs_this_iteration,
            rescale_metric,
            current_res,
            last_res,
            global_res))
        continue;

      solver->solve_linear_system();
      double last_alpha_res = current_res;

      // The line search tries alpha = 1, 1/2, 1/4 and 1/8. An integer counter
      // drives the loop, so the number of trials does not rely on a
      // floating-point comparison.
      constexpr unsigned int n_alpha_iterations = 4;
      double                 alpha              = 1.0;
      for (unsigned int alpha_iter = 0; alpha_iter < n_alpha_iterations;
           ++alpha_iter)
        {
          auto &local_evaluation_point = solver->get_local_evaluation_point();
          auto &newton_update          = solver->get_newton_update();
          local_evaluation_point       = present_solution;
          local_evaluation_point.add(alpha, newton_update);
          solver->apply_constraints();
          evaluation_point = local_evaluation_point;
          solver->assemble_system_rhs();

          auto &system_rhs = solver->get_system_rhs();
          current_res      = system_rhs.l2_norm() / rescale_metric;

          if (this->params.verbosity != Parameters::Verbosity::quiet)
            {
              solver->pcout << "\talpha = " << std::defaultfloat << std::setw(6)
                            << alpha << std::setw(6) << std::scientific
                            << "\tres = " << std::setw(6) << current_res;

              solver->output_newton_update_norms();
            }

          // If it's not the first iteration of alpha check if the residual is
          // smaller then the last alpha iteration. If it's not smaller we fall
          // back to the last alpha iteration, which is generally the first one.
          if (alpha_iter != 0 and current_res > last_alpha_res)
            {
              alpha                  = 2 * alpha;
              local_evaluation_point = present_solution;
              local_evaluation_point.add(alpha, newton_update);
              solver->apply_constraints();
              evaluation_point = local_evaluation_point;
              solver->assemble_system_rhs();

              if (this->params.verbosity != Parameters::Verbosity::quiet)
                {
                  solver->pcout << "\t\talpha value was kept at alpha = "
                                << std::defaultfloat << alpha
                                << " since alpha = " << alpha / 2
                                << std::scientific << " increased the residual"
                                << std::endl;
                }
              current_res = last_alpha_res;
              break;
            }
          if (current_res < this->params.step_tolerance * last_res ||
              last_res < this->params.tolerance)
            {
              // If the current residual has decreased  by less than
              // the last residual * matrix_tolerance or more than one alpha
              // iteration was required, the jacobian approximation has become
              // insufficiently performant and, consequently, it is preferable
              // to renew the jacobian matrix
              if (current_res > this->params.matrix_tolerance * last_res ||
                  alpha_iter > 0)
                matrix_requires_assembly = true;
              else
                matrix_requires_assembly = false;

              break;
            }
          last_alpha_res = current_res;
          alpha *= 0.5;
        }

      global_res       = solver->get_current_residual() / rescale_metric;
      present_solution = evaluation_point;
      last_res         = current_res;
      ++this->outer_iteration;
    }

  // If the non-linear solver has not converged abort simulation if
  // abort_at_convergence_failure=true
  if ((global_res > this->params.tolerance) &&
      this->outer_iteration >= this->params.max_iterations &&
      this->params.abort_at_convergence_failure)
    {
      throw(std::runtime_error(
        "Stopping simulation because the non-linear solver has failed to converge"));
    }
}

#endif
