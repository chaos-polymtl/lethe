// SPDX-FileCopyrightText: Copyright (c) 2024-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_cls_pde_based_interface_reinitialization_h
#define lethe_cls_pde_based_interface_reinitialization_h

#include <core/pvd_handler.h>

#include <solvers/cls_scratch_data.h>
#include <solvers/cls_subequations_interface.h>
#include <solvers/physics_subequations_solver.h>
#include <solvers/simulation_parameters.h>

#include <deal.II/base/work_stream.h>

#include <deal.II/distributed/tria_base.h>

#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_simplex_p.h>
#include <deal.II/fe/mapping_fe.h>
#include <deal.II/fe/mapping_q.h>

#include <deal.II/grid/grid_tools.h>

#include <deal.II/lac/trilinos_sparse_matrix.h>
#include <deal.II/lac/trilinos_vector.h>

#include <utility>

/**
 * @brief CLS PDE-based reinitialization solver.
 *
 * @tparam dim Number of dimensions of the problem.
 */
template <int dim>
class CLSPDEBasedInterfaceReinitialization
  : public PhysicsNonlinearSubequationsSolver<dim, GlobalVectorType>
{
public:
  /**
   * @brief Constructor of the CLS PDE-based interface reinitialization.
   *
   * @param[in] p_simulation_parameters Simulation parameters.
   *
   * @param[in] p_pcout Parallel cout used to print the information.
   *
   * @param[in] p_triangulation Distributed mesh information.
   *
   * @param[in] p_simulation_control SimulationControl object.
   *
   * @param[in, out] p_subequations_interface Subequations interface object used
   * to get information from other subequations and store information from the
   * current one.
   */
  CLSPDEBasedInterfaceReinitialization(
    const SimulationParameters<dim> &p_simulation_parameters,
    const ConditionalOStream        &p_pcout,
    std::shared_ptr<parallel::DistributedTriangulationBase<dim>>
                                              p_triangulation,
    const std::shared_ptr<SimulationControl> &p_simulation_control,
    CLSSubequationsInterface<dim>            &p_subequations_interface)
    : PhysicsNonlinearSubequationsSolver<dim, GlobalVectorType>(
        p_simulation_parameters.cls_subequations_non_linear_solvers.at(
          CLSSubequationsID::pde_based_interface_reinitialization),
        p_pcout)
    , subequation_id(CLSSubequationsID::pde_based_interface_reinitialization)
    , subequations_interface(p_subequations_interface)
    , simulation_parameters(p_simulation_parameters)
    , simulation_control(p_simulation_control)
    , triangulation(std::move(p_triangulation))
    , dof_handler(std::make_shared<DoFHandler<dim>>(*this->triangulation))
    , subequation_verbosity(p_simulation_parameters.multiphysics.cls_parameters
                              .reinitialization_method.verbosity)
  {
    this->pcout << std::setprecision(simulation_control->get_log_precision())
                << std::scientific;

    if (this->simulation_parameters.mesh.simplex)
      {
        // For simplex meshes
        this->fe = std::make_shared<FE_SimplexP<dim>>(
          this->simulation_parameters.fem_parameters.CLS_degree);
        this->mapping = std::make_shared<MappingFE<dim>>(*this->fe);
        this->cell_quadrature =
          std::make_shared<QGaussSimplex<dim>>(this->fe->degree + 1);
      }
    else
      {
        // Usual case, for quad/hex meshes
        this->fe = std::make_shared<FE_Q<dim>>(
          this->simulation_parameters.fem_parameters.CLS_degree);
        this->mapping = std::make_shared<MappingQ<dim>>(this->fe->degree);
        this->cell_quadrature =
          std::make_shared<QGauss<dim>>(this->fe->degree + 1);
      }

    // Ensure that the shared pointer is properly allocated
    this->present_solution = std::make_shared<GlobalVectorType>();
  }

  /**
   * @brief Default destructor.
   */
  ~CLSPDEBasedInterfaceReinitialization() = default;

  /**
   * @brief Set up the DofHandler and the degree of freedom associated with
   * the subequation.
   */
  void
  setup_dofs() override;

  /**
   * @brief Solve interface PDE-based reinitialization process until one of the
   * stop criteria is met.
   */
  void
  solve() override;

  /**
   * @brief Getter method to access the private attribute evaluation_point for
   * the subequation currently solved.
   *
   * @return The vector in which the evaluation is performed.
   */
  GlobalVectorType &
  get_evaluation_point() override
  {
    return this->evaluation_point;
  }

  /**
   * @brief Getter method to access the private attribute
   * local_evaluation_point for the subequation currently solved.
   *
   * @return The local evaluation point. Ghosts cells are not considered in
   * this evaluation.
   */
  GlobalVectorType &
  get_local_evaluation_point() override
  {
    return this->local_evaluation_point;
  }

  /**
   * @brief Getter method to access the private attribute
   * newton_update for the subequation currently solved.
   *
   * @return The direction used to perform the newton iteration.
   */
  GlobalVectorType &
  get_newton_update() override
  {
    return this->newton_update;
  }

  /**
   * @brief Getter method to access the private attribute
   * present_solution for the subequation currently solved.
   *
   * @return Vector containing all the values of the solution.
   */
  GlobalVectorType &
  get_present_solution() override
  {
    return *this->present_solution;
  }

  /**
   * @brief Getter method to access the private attribute
   * system_rhs for the subequation currently solved.
   *
   * @return Right-hand side vector.
   */
  GlobalVectorType &
  get_system_rhs() override
  {
    return this->system_rhs;
  }

  /**
   * @brief Getter method to access the private attribute
   * nonzero_constraints for the subequation currently solved.
   *
   * @return Container of nonzero constraints that arise from several sources such
   * as boundary conditions and hanging nodes in the mesh. See the deal.II
   * documentation on constraints on degrees of freedom for more information.
   */
  AffineConstraints<double> &
  get_nonzero_constraints() override
  {
    return this->nonzero_constraints;
  }


  /**
   * @brief Output the \f$L_2\f$ and \f$L_\infty\f$ norms of the correction vector.
   */
  void
  output_newton_update_norms() override
  {
    this->pcout << "\t  ||dphi_reinit||_L2 = " << std::setw(6)
                << this->newton_update.l2_norm() << std::setw(6)
                << "\t  ||dphi_reinit||_Linfty = "
                << this->newton_update.linfty_norm() << std::endl;
  }

  /**
   * @brief Return the metric for residual rescaling.
   *
   * By default, should return 1. If the rescale_residual_by_volume is set to
   * true, the method returns the square root of the global volume of the
   * triangulation.
   *
   * @return Rescale metric.
   */
  double
  get_residual_rescale_metric() const override
  {
    return simulation_parameters.linear_solver.at(PhysicsID::CLS)
               .rescale_residual_by_volume ?
             std::sqrt(
               GridTools::volume(*this->triangulation, *this->mapping)) :
             1.;
  }

private:
  /**
   * @brief Write parallel VTU files of quantities of interest for
   * the PDE-based interface reinitialization process.
   *
   * @param[in] step Integer indicating the reinitialization step number.
   *
   * @note Only the reinitialization steps of the last global time step
   * (simulation time step) ran are outputted.
   */
  void
  write_output_results(const unsigned int step);

  /**
   * @brief Computes mesh-dependant diffusivity coefficient value.
   *
   * @param[in] min_cell_size Smallest cell's measure.
   *
   * @return Constant diffusivity coefficient value for a given mesh.
   */
  inline double
  compute_diffusivity(const double min_cell_size) const
  {
    const double multiplier =
      this->simulation_parameters.multiphysics.cls_parameters
        .reinitialization_method.pde_based_interface_reinitialization
        .diffusivity_multiplier;
    const double power =
      this->simulation_parameters.multiphysics.cls_parameters
        .reinitialization_method.pde_based_interface_reinitialization
        .diffusivity_power;
    return multiplier * std::pow(min_cell_size, power);
  }

  /**
   * @brief Computes PDE-based reinitialization time step value with
   * user-imposed CFL and minimum cell size.
   *
   * @return PDE-based reinitialization time step.
   */
  inline double
  compute_time_step()
  {
    // Get artificial time-step factor
    const double dtau_factor =
      this->simulation_parameters.multiphysics.cls_parameters
        .reinitialization_method.pde_based_interface_reinitialization
        .dtau_factor;

    // Get the minimum cell size
    const double h_min =
      identify_minimum_cell_size(*this->mapping,
                                 *this->dof_handler,
                                 *this->cell_quadrature,
                                 this->triangulation->get_mpi_communicator());

    // Compute diffusivity
    const double diffusivity_inv = 1.0 / compute_diffusivity(h_min);

    // Compute artificial time step
    const double dtau = h_min * h_min * diffusivity_inv * dtau_factor;

    // Use the smallest of the computed artificial time step and the simulation
    // time step for the reinitialization scheme
    return std::min(dtau, this->simulation_control->get_time_step());
  }

  /**
   * @brief Define the zero constraints used to solve the problem.
   */
  void
  define_zero_constraints();

  /**
   * @brief Define the non zero constraints used to solve the problem.
   */
  void
  define_non_zero_constraints();

  /**
   * @brief Sets-up the initial conditions associated with the subequation.
   */
  void
  set_initial_conditions();

  /**
   * @brief Assemble the matrix.
   */
  void
  assemble_system_matrix() override;

  /**
   * @brief Assemble the right-hand side (rhs).
   */
  void
  assemble_system_rhs() override;

  /**
   * @brief Solve the linear system.
   */
  void
  solve_linear_system() override;

  /**
   * @brief Indicate if the PDE-based reinitialization should continue, i.e. if
   * none of its two stop criteria is met.
   *
   * The stop criteria are the steady-state criterion and the maximum number of
   * reinitialization steps.
   *
   * @param[in] step_number PDE-based interface reinitialization step number.
   *
   * @return Boolean indicating if the PDE-based reinitialization should
   * continue
   */
  inline bool
  continue_iterating(const unsigned int step_number)
  {
    if (step_number == 1) // Initial condition
      {
        return (step_number <
                this->simulation_parameters.multiphysics.cls_parameters
                    .reinitialization_method
                    .pde_based_interface_reinitialization.max_steps_number +
                  1);
      }
    else
      {
        // Get the stop criterion of the artificial time-stepping scheme
        double steady_state_criterion =
          this->simulation_parameters.multiphysics.cls_parameters
            .reinitialization_method.pde_based_interface_reinitialization
            .steady_state_criterion;

        // Evaluate the solution difference between the 2 last solutions
        auto solution_diff = local_evaluation_point;
        solution_diff -= previous_local_evaluation_point;

        // Evaluate the current steady-state criterion value
        double stop_criterion =
          solution_diff.l2_norm() /
          (previous_local_evaluation_point.l2_norm() + 1e-14);

        if (this->subequation_verbosity == Parameters::Verbosity::extra_verbose)
          {
            this->pcout
              << "PDE-based reinitialization solution norm difference = "
              << solution_diff.l2_norm() << std::endl;
            this->pcout
              << "PDE-based reinitialization steady-state criterion value = "
              << stop_criterion << std::endl;
            this->pcout
              << "PDE-based reinitialization fixed steady-state criterion = "
              << steady_state_criterion << std::endl;
          }

        return ((stop_criterion > steady_state_criterion) &&
                (step_number <
                 this->simulation_parameters.multiphysics.cls_parameters
                     .reinitialization_method
                     .pde_based_interface_reinitialization.max_steps_number +
                   1));
      }
  }

  /**
   * @brief Check if the phase gradient and curvature L2 projections have been
   * solved.
   */
  void
  check_dependencies_validity();

  const CLSSubequationsID        subequation_id;
  CLSSubequationsInterface<dim> &subequations_interface;

  // Parameters
  const SimulationParameters<dim> &simulation_parameters;

  // Simulation control object for simulation iteration number
  std::shared_ptr<SimulationControl> simulation_control;

  // Handler to output PDE-based reinitialization steps
  PVDHandler pvdhandler;

  // Time-stepping with BDF1
  double              current_time_step;
  std::vector<double> time_step_vector = {0.0};

  // Core elements
  std::shared_ptr<parallel::DistributedTriangulationBase<dim>> triangulation;
  std::shared_ptr<DoFHandler<dim>>                             dof_handler;
  std::shared_ptr<FiniteElement<dim>>                          fe;

  // Mapping and Quadrature
  std::shared_ptr<Mapping<dim>>    mapping;
  std::shared_ptr<Quadrature<dim>> cell_quadrature;

  // Solution storage
  IndexSet                          locally_owned_dofs;
  IndexSet                          locally_relevant_dofs;
  GlobalVectorType                  evaluation_point;
  GlobalVectorType                  local_evaluation_point;
  GlobalVectorType                  previous_local_evaluation_point;
  GlobalVectorType                  newton_update;
  std::shared_ptr<GlobalVectorType> present_solution;
  GlobalVectorType                  previous_solution; // Only used with bdf1
  GlobalVectorType                  system_rhs;
  AffineConstraints<double>         zero_constraints;
  AffineConstraints<double>         nonzero_constraints;
  TrilinosWrappers::SparseMatrix    system_matrix;

  // Verbosity
  const Parameters::Verbosity subequation_verbosity;
};

#endif
