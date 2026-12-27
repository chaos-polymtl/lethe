// SPDX-FileCopyrightText: Copyright (c) 2023-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_fluid_dynamics_matrix_free_operators_h
#define lethe_fluid_dynamics_matrix_free_operators_h

#include <core/fluid_dynamics_boundary_conditions.h>
#include <core/mortar_coupling_manager.h>
#include <core/parameters.h>
#include <core/simulation_control.h>

#include <solvers/simulation_parameters.h>

#include <deal.II/base/timer.h>

#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/trilinos_sparse_matrix.h>
#include <deal.II/lac/vector.h>

#include <deal.II/matrix_free/fe_evaluation.h>
#include <deal.II/matrix_free/matrix_free.h>
#include <deal.II/matrix_free/operators.h>
#include <deal.II/matrix_free/tools.h>

#include <vector>

using namespace dealii;

/**
 * @brief Data structure to store time-stepping data in the matrix-free operator.
 *
 * This is a very small structure that is used to simplify the operator process
 * instead of relying on function calls to the SimulationControl object. It
 * should not be used outside of the operator.
 *
 */
struct TimeSteppingData
{
  // Diagonal coefficient for sdirk methods
  double a_ii = 0.0;
  // Time step
  double dt = 0.0;
  // Coefficients used in the bdf methods
  const Vector<double> *bdf_coefficients = nullptr;

  // Boolean indicating that the method is an SDIRK method
  bool is_sdirk = false;

  /// Boolean indicating that the method is a BDF method
  bool is_bdf = false;

  /// Boolean indicating if the method is transient
  bool is_transient = false;
};


/**
 * @brief Evaluate the value of a function at a batch of points to obtain a vectorized array of numbers.
 *
 * @tparam dim An integer that denotes the number of spatial dimensions.
 * @tparam Number Abstract type for number across the class (i.e., double).
 * @param function Function to evaluate.
 * @param p_vectorized Batch of points to evaluate function at.
 * @param component Component of the function to evaluate.
 * @return VectorizedArray<Number> Batch of evaluated values.
 */
template <int dim, typename Number>
VectorizedArray<Number>
evaluate_function(const Function<dim>                       &function,
                  const Point<dim, VectorizedArray<Number>> &p_vectorized,
                  const unsigned int                         component = 0)
{
  VectorizedArray<Number> result;
  for (unsigned int v = 0; v < VectorizedArray<Number>::size(); ++v)
    {
      Point<dim> p;
      for (int d = 0; d < dim; ++d)
        p[d] = p_vectorized[d][v];
      result[v] = function.value(p, component);
    }
  return result;
}

/**
 * @brief Evaluate the gradient of a function at a batch of points to obtain a tensor of vectorized arrays.
 *
 * @tparam dim An integer that denotes the number of spatial dimensions.
 * @tparam Number Abstract type for number across the class (i.e., double).
 * @param function Function to evaluate.
 * @param p_vectorized Batch of points to evaluate function at.
 * @return Tensor<1, components, VectorizedArray<Number>> Batch of evaluated gradients.
 */
template <int dim, typename Number>
Tensor<1, dim, VectorizedArray<Number>>
evaluate_function_gradient(
  const Function<dim>                       &function,
  const Point<dim, VectorizedArray<Number>> &p_vectorized)
{
  Tensor<1, dim, VectorizedArray<Number>> result;
  for (unsigned int v = 0; v < VectorizedArray<Number>::size(); ++v)
    {
      Point<dim> p;
      for (int d = 0; d < dim; ++d)
        p[d] = p_vectorized[d][v];

      Tensor<1, dim> gradient = function.gradient(p);
      for (int d = 0; d < dim; ++d)
        result[d][v] = gradient[d];
    }
  return result;
}

/**
 * @brief Evaluate the value of a function at a batch of points to obtain a tensor of vectorized arrays.
 *
 * @tparam dim An integer that denotes the number of spatial dimensions.
 * @tparam Number Abstract type for number across the class (i.e., double).
 * @tparam components Number of solution components.
 * @param function Function to evaluate.
 * @param p_vectorized Batch of points to evaluate function at.
 * @return Tensor<1, components, VectorizedArray<Number>> Batch of evaluated values.
 */
template <int dim, typename Number, int components>
Tensor<1, components, VectorizedArray<Number>>
evaluate_function(const Function<dim>                       &function,
                  const Point<dim, VectorizedArray<Number>> &p_vectorized)
{
  Tensor<1, components, VectorizedArray<Number>> result;
  for (unsigned int v = 0; v < VectorizedArray<Number>::size(); ++v)
    {
      Point<dim> p;
      for (int d = 0; d < dim; ++d)
        p[d] = p_vectorized[d][v];
      for (int d = 0; d < components; ++d)
        result[d][v] = function.value(p, d);
    }
  return result;
}

/**
 * @brief Check if a boundary condition type requires face assembly in the
 * matrix-free operator.
 *
 * @param boundary_type Type of the boundary condition.
 * @return true if the boundary condition requires face assembly.
 */
inline bool
boundary_condition_requires_face_assembly(
  BoundaryConditions::FluidDynamicsBoundaryType boundary_type)
{
  if (boundary_type ==
        BoundaryConditions::FluidDynamicsBoundaryType::function_weak ||
      boundary_type == BoundaryConditions::FluidDynamicsBoundaryType::outlet ||
      boundary_type ==
        BoundaryConditions::FluidDynamicsBoundaryType::pressure ||
      boundary_type ==
        BoundaryConditions::FluidDynamicsBoundaryType::neumann_traction)
    return true;
  else
    return false;
}

/**
 * @brief A class that serves as base for all the matrix-free
 * Navier-Stokes operators.
 *
 * @tparam dim An integer that denotes the number of spatial dimensions.
 * @tparam number Abstract type for number across the class (i.e., double).
 */
template <int dim, typename number>
class NavierStokesOperatorBase : public EnableObserverPointer
{
public:
  using FECellIntegrator = FEEvaluation<dim, -1, 0, dim + 1, number>;
  using FEFaceIntegrator = FEFaceEvaluation<dim, -1, 0, dim + 1, number>;
  using VectorType       = LinearAlgebra::distributed::Vector<number>;
  using value_type       = number;
  using size_type        = VectorizedArray<number>;
  using StabilizationType =
    Parameters::Stabilization::NavierStokesStabilization;

  /**
   * @brief Default constructor.
   */
  NavierStokesOperatorBase();

  /**
   * @brief Constructor that points to the reinit function.
   *
   * @param[in] mapping  Describes the transformations from unit to real cell.
   * @param[in] dof_handler Describes the layout of DoFs and the type of FE.
   * @param[in] constraints Object with constraints according to DoFs.
   * @param[in] quadrature Required for local operations on cells.
   * @param[in] forcing_function Function specified in parameter file as source
   * term.
   * @param[in] velocity_sources Velocity source parameters, which contain the
   * single rotating frame.
   * @param[in] properties_manager The physical properties manager (see
   physical_properties_manager.h)
   * @param[in] stabilization_parameters Stabilization parameters specified in
   * the parameter file (stabilization type and velocity subscale model).
   * @param[in] mg_level Level of the operator in case of MG methods.
   * @param[in] simulation_control Required to get the time stepping method.
   * @param[in] physical_properties_manager Required to have the updated values
   * of physical properties in case of ramp or viscous initial conditions.
   * @param[in] boundary_conditions Contains information regarding all boundary
   * conditions. Required to weakly impose boundary conditions.
   * @param[in] enable_hessians_jacobian Flag to turn hessian terms from
   * jacobian on or off.
   * @param[in] enable_hessians_residual Flag to turn hessian terms from
   * residual on or off.
   * @param[in] enable_mortar Flag to turn mortar parameters on or off.

   */
  NavierStokesOperatorBase(
    const Mapping<dim>                   &mapping,
    const DoFHandler<dim>                &dof_handler,
    const AffineConstraints<number>      &constraints,
    const Quadrature<dim>                &quadrature,
    const std::shared_ptr<Function<dim>> &forcing_function,
    const Parameters::VelocitySource     &velocity_sources,
    const std::shared_ptr<PhysicalPropertiesManager>
                                             &physical_properties_manager,
    const Parameters::Stabilization          &stabilization_parameters,
    const unsigned int                        mg_level,
    const std::shared_ptr<SimulationControl> &simulation_control,
    const BoundaryConditions::FluidDynamicsBoundaryConditions<dim>
               &boundary_conditions,
    const bool &enable_hessians_jacobian,
    const bool &enable_hessians_residual,
    const bool &enable_mortar);

  /**
   * @brief Initialize the main matrix free object that contains all data and is
   * needed to perform loops over cells, and initialize relevant member
   * variables such as parameters and element size.
   *
   * Calculate edge constraints in case the local smoothing multigrid is used.
   *
   * @param[in] mapping Describes the transformations from unit to real cell.
   * @param[in] dof_handler Describes the layout of DoFs and the type of FE.
   * @param[in] constraints Object with constraints according to DoFs.
   * @param[in] quadrature Required for local operations on cells.
   * @param[in] forcing_function Function specified in parameter file as source
   * term.
   * @param[in] velocity_sources Velocity source parameters, which contain the
   * single rotating frame.
   * @param[in] properties_manager The physical properties manager (see
   * physical_properties_manager.h)
   * @param[in] stabilization_parameters Stabilization parameters specified in
   * the parameter file (stabilization type and velocity subscale model).
   * @param[in] mg_level Level of the operator in case of MG methods.
   * @param[in] simulation_control Required to get the time stepping method.
   * @param[in] boundary_conditions Contains information regarding all
   * boundary conditions. Required to weakly impose boundary conditions.
   * @param[in] enable_hessians_jacobian Flag to turn hessian terms from
   * jacobian on or off.
   * @param[in] enable_hessians_residual Flag to turn hessian terms from
   * residual on or off.
   * @param[in] enable_mortar Flag to turn mortar parameters on or off.
   */
  void
  reinit(const Mapping<dim>                   &mapping,
         const DoFHandler<dim>                &dof_handler,
         const AffineConstraints<number>      &constraints,
         const Quadrature<dim>                &quadrature,
         const std::shared_ptr<Function<dim>> &forcing_function,
         const Parameters::VelocitySource     &velocity_sources,
         const std::shared_ptr<PhysicalPropertiesManager>
                                                  &physical_properties_manager,
         const Parameters::Stabilization          &stabilization_parameters,
         const unsigned int                        mg_level,
         const std::shared_ptr<SimulationControl> &simulation_control,
         const BoundaryConditions::FluidDynamicsBoundaryConditions<dim>
                    &boundary_conditions,
         const bool &enable_hessians_jacobian,
         const bool &enable_hessians_residual,
         const bool &enable_mortar);

  /**
   * @brief Compute the element size h of the cells required to calculate
   * stabilization parameters.
   */
  void
  compute_element_size();

  /**
   * @brief Compute a per-cell-batch mask that suppresses contributions from
   * solid cells (material_id > 0).
   *
   * Each lane of @p solid_cell_mask is set to 1.0 for fluid cells and 0.0 for
   * solid cells, mirroring the matrix-based behavior where solid cells are
   * skipped during assembly.
   */
  void
  compute_solid_cell_mask();

  /**
   * @brief Precompute forcing term at the quadrature points.
   *
   * This is called when the operator is initialized and must be called again
   * whenever the time of the forcing function changes, since the forcing
   * function is otherwise only evaluated at the time at which the operator was
   * initialized.
   */
  virtual void
  compute_forcing_term();


  /**
   * @brief Precompute thermal buoyancy term for heat-transfer coupling.
   *
   * @param[in] temperature_solution Present solution of the temperature
   * as given by the multiphysics interface.
   * @param[in] temperature_dof_handler DoF Handler used for the heat transfer.
   */
  void
  compute_thermal_buoyancy_term(const VectorType      &temperature_solution,
                                const DoFHandler<dim> &temperature_dof_handler);

  /**
   * @brief Get the total number of DoFs.
   *
   * @return Total number of degrees of freedom.
   */
  types::global_dof_index
  m() const;

  /**
   * @brief Access a particular element in the matrix. Only required
   * for compilation and it is not used.
   *
   * @param int
   * @param int
   * @return number
   */
  number
  el(unsigned int, unsigned int) const;

  /**
   * @brief Clear the matrix-free object.
   */
  void
  clear();

  /**
   * @brief Initialize a given vector by delegating it to the MatrixFree
   * function in charge of this task.
   *
   * @param[in,out] vec Vector to be initialized.
   */
  void
  initialize_dof_vector(VectorType &vec) const;

  /**
   * @brief Get the vector partitioner object required for local smoothing
   *  multigrid preconditioner.
   *
   * @return Pointer to vector partitioner.
   */
  const std::shared_ptr<const Utilities::MPI::Partitioner> &
  get_vector_partitioner() const;

  /**
   * @brief Perform an operator evaluation dst = A*src, where A is the Jacobian,
   * by looping with the help of the MatrixFree object over all cells and
   * evaluating the effect of cell integrals.
   *
   * With \f$(\mathbf{u}, p)\f$ the linearization point, src contains the
   * increment \f$(\delta \mathbf{u}, \delta p)\f$ and dst the Jacobian at
   * \f$(\mathbf{u}, p)\f$ applied to this increment. The boundary face
   * integrals and the mortar coupling terms are added if they are enabled, and
   * the constrained DoFs are copied from src to dst.
   *
   * The linearization point is not an argument of this function: the terms of
   * the Jacobian that depend on it are read from the tables filled by
   * evaluate_non_linear_term_and_calculate_tau(), which must be called every
   * time the linearization point changes.
   *
   * @param[in,out] dst Destination vector holding the result.
   * @param[in] src Input source vector.
   */
  void
  vmult(VectorType &dst, const VectorType &src) const;

  /**
   * @brief Perform the transposed operator evaluation.
   *
   * @param[in,out] dst Destination vector holding the result.
   * @param[in] src Input source vector.
   */
  void
  Tvmult(VectorType &dst, const VectorType &src) const;

  /**
   * @brief Vmult operator for an interface. Required only if local smoothing
   * multigrid is used and for meshes with hanging nodes.
   *
   * @param[in,out] dst Destination vector holding the result.
   * @param[in] src Input source vector.
   */
  void
  vmult_interface_down(VectorType &dst, VectorType const &src) const;

  /**
   * @brief Vmult operator for an interface. Required only if local smoothing
   * multigrid is used and for meshes with hanging nodes.
   *
   * @param[in,out] dst Destination vector holding the result.
   * @param[in] src Input source vector.
   */
  void
  vmult_interface_up(VectorType &dst, VectorType const &src) const;

  /**
   * @brief Return sparsity pattern used to set up the sparse matrix by
   * get_system_matrix().
   *
   * @return Sparsity pattern.
   */
  const DynamicSparsityPattern &
  get_sparsity_pattern() const;

  /**
   * @brief Calculate matrix if needed, e.g., by coarse-grid solver when a multigrid
   * algorithm is used.
   *
   * @return Trilinos sparse matrix.
   */
  const TrilinosWrappers::SparseMatrix &
  get_system_matrix() const;

  /**
   * @brief Get the system matrix free object.
   *
   * @return Matrix free object.
   */
  const MatrixFree<dim, number> &
  get_system_matrix_free() const;

  /**
   * @brief Get the element size object.
   *
   * @return Aligned vector with the size of all elements.
   */
  const AlignedVector<VectorizedArray<number>> &
  get_element_size() const;

  /**
   * @brief Compute the diagonal of the operator using an optimized MatrixFree
   * function. Needed for preconditioners.
   *
   * @param[in,out] diagonal The vector where the computed diagonal is stored.
   */
  void
  compute_inverse_diagonal(VectorType &diagonal) const;

  /**
   * @brief Store the values of the prescribed Neumann traction boundary condition to use it
   * \f$
   * (\boldsymbol{\sigma} \cdot \mathbf{n},\, \mathbf{v}) =
   * (\mathrm{traction\_fn},\, \mathbf{v})\f$
   * in the residual assembly and Jacobian assembly of the matrix-free operator.
   */
  void
  evaluate_prescribed_neumann_traction();

  /**
   * @brief Store relevant values of the vector of the last newton step to use it
   * in the Jacobian and pre-calculate the stabilization parameter tau.
   *
   * The vector of the last newton step is the linearization point
   * \f$(\mathbf{u}, p)\f$ of the Jacobian. The derived operators that set
   * use_linearization_data also calculate here, with
   * compute_linearization_data(), all the terms of the Jacobian that only
   * depend on it. Since these terms contain the source terms and the time
   * derivatives, this function must be called after they are updated.
   *
   * @param[in] newton_step Vector of the last newton step.
   */
  virtual void
  evaluate_non_linear_term_and_calculate_tau(const VectorType &newton_step);

  /**
   * @brief Store the values of the vector containing the time derivatives of
   * previous solutions to use them in the Jacobian and residual cell integrals.
   *
   * @param[in] time_derivative_previous_solutions Vector with the time
   * derivative of previous solutions.
   */
  void
  evaluate_time_derivative_previous_solutions(
    const VectorType &time_derivative_previous_solutions);

  /**
   * @brief Allocate, filled with zeros, the history and the memory of the
   * dynamic RBVMS fine-scale velocity at the quadrature points of the cells.
   * One history entry is allocated per previous solution of the
   * time-stepping method. Nothing is allocated if the velocity subscale is
   * not dynamic or if the method has no previous solution (steady
   * simulations, where the memory would always be zero). This function must
   * only be called on the operator of the system, after reinit(): the
   * operators of the multigrid levels neglect the memory, which only affects
   * the preconditioner.
   *
   * @param[in] time_stepping_method Time-stepping method of the simulation,
   * which sets the number of previous fine-scale velocities to store.
   */
  void
  initialize_fine_scale_velocity_history(
    const Parameters::SimulationControl::TimeSteppingMethod
      time_stepping_method);

  /**
   * @brief Compute the memory of the dynamic RBVMS fine-scale velocity,
   * m' = sum_{j>=1} beta_j u'_{n+1-j}, from the stored history of u' and the
   * BDF coefficients beta_j of the current time step. The fine-scale velocity
   * of the time step is then u' = -tau_t (r_M + m'). This mirrors the time
   * derivative of the previous solutions of the coarse-scale velocity and must
   * be called at the beginning of every BDF time step, after the time step
   * has been set. Since linearization_data contains this memory, it must be
   * called before evaluate_non_linear_term_and_calculate_tau(). It does nothing
   * if the history has not been allocated by
   * initialize_fine_scale_velocity_history().
   */
  void
  evaluate_fine_scale_velocity_memory();

  /**
   * @brief Compute the dynamic RBVMS fine-scale velocity
   * u'_{n+1} = -tau_t (r_M + m') at the converged solution of the time step
   * and store it in the history of u', shifting the older values. The strong
   * momentum residual r_M is rebuilt from @p solution with the forcing,
   * buoyancy and time-derivative data of the time step, which must therefore
   * not have been updated for the next time step yet. It does nothing if the
   * history has not been allocated by initialize_fine_scale_velocity_history().
   *
   * @param[in] solution Converged solution of the time step, with up-to-date
   * ghost values.
   */
  void
  update_fine_scale_velocity_history(const VectorType &solution);

  /**
   * @brief Return the number of values of the history of the dynamic RBVMS
   * fine-scale velocity per cell, that is the number of history entries times
   * the number of quadrature points times dim. It is zero if the history has
   * not been allocated by initialize_fine_scale_velocity_history(), and it is
   * the same on every process.
   *
   * @return Number of values of the fine-scale velocity history per cell.
   */
  unsigned int
  n_fine_scale_velocity_history_values_per_cell() const;

  /**
   * @brief Copy the history of the dynamic RBVMS fine-scale velocity to
   * cell-wise data, for instance to write it to a checkpoint or to transfer it
   * across mesh adaptation. Entry cell->active_cell_index() holds the values
   * of a locally owned cell, ordered by history entry, quadrature point and
   * velocity component. The entries of the other cells are empty.
   *
   * @return Cell-wise data of size Triangulation::n_active_cells(), with
   * n_fine_scale_velocity_history_values_per_cell() values per locally owned
   * cell.
   */
  std::vector<std::vector<double>>
  get_fine_scale_velocity_history_cell_data() const;

  /**
   * @brief Set the history of the dynamic RBVMS fine-scale velocity from the
   * cell-wise data of get_fine_scale_velocity_history_cell_data(), for
   * instance when a simulation is restarted from a checkpoint. The history
   * must have been allocated by initialize_fine_scale_velocity_history() for
   * the same number of values per cell.
   *
   * @param[in] cell_data Cell-wise data of size
   * Triangulation::n_active_cells(), with
   * n_fine_scale_velocity_history_values_per_cell() values per locally owned
   * cell.
   */
  void
  set_fine_scale_velocity_history_from_cell_data(
    const std::vector<std::vector<double>> &cell_data);

  /**
   * @brief Store the values of the vector containing the ALE velocity to use
   * them in the Jacobian and residual cell integrals.
   *
   * This function is called when the mortar feature is enabled.
   *
   * @param[in] mapping Describes the transformations from unit to real cell.
   * @param[in] center_of_rotation Center of rotation of the rotor domain.
   * @param[in] rotation_axis_direction Direction of the rotation axis.
   * @param[in] rotor_angular_velocity  Angular velocity of the rotor domain.
   */
  void
  evaluate_velocity_ale(const Mapping<dim> &mapping,
                        const Point<dim>    center_of_rotation,
                        const unsigned int  rotation_axis_direction,
                        const std::shared_ptr<Functions::ParsedFunction<dim>>
                          &rotor_angular_velocity);

  /**
   * @brief Store the values of the source term calculated if dynamic control
   * is enabled in the appropriate structure.
   *
   * @param[in] beta_force Source term calculated by the dynamic flow control.
   */
  void
  update_beta_force(const Tensor<1, dim> &beta_force);

  /**
   * @brief Evaluate right hand side using the matrix-free operator.
   *
   * @param[in,out] dst Destination vector holding the result.
   * @param[in] src Input vector for which the residual is evaluated.
   */
  void
  evaluate_residual(VectorType &dst, const VectorType &src);

  /**
   * @brief Mortar coupling manager, operator, and evaluator used in the matrix-free
   * solver.
   *
   * The matrix-based solver uses the shared pointers created in the NS base.
   * Because we have a different system_operator here, we need to create new
   * pointers.
   */
  std::shared_ptr<MortarManagerBase<dim>>        mortar_manager_mf;
  std::shared_ptr<CouplingOperator<dim, double>> mortar_coupling_operator_mf;
  std::shared_ptr<NavierStokesCouplingEvaluationSIPG<dim, double>>
    mortar_coupling_evaluator_mf;

protected:
  /**
   * @brief Interface to function that performs a cell integral in a cell batch
   * without gathering and scattering the values.
   *
   * Should be overriden by derived classes.
   *
   * @param[in] integrator FEEvaluation object that allows to evaluate functions
   * at quadrature points and perform cell integrations.
   */
  virtual void
  do_cell_integral_local(FECellIntegrator &integrator) const = 0;

  /**
   * @brief Loop over all cell batches within certain range and perform a cell
   * integral with access to global vectors, i.e., gathering and scattering
   * values.
   *
   * @param[in] matrix_free Object that contains all data.
   * @param[in,out] dst Global vector where the final result is added.
   * @param[in] src Input vector with all values in all cells.
   * @param[in] range Range of the cell batch.
   */
  void
  do_cell_integral_range(
    const MatrixFree<dim, number>               &matrix_free,
    VectorType                                  &dst,
    const VectorType                            &src,
    const std::pair<unsigned int, unsigned int> &range) const;

  /**
   * @brief Carry out the integration of boundary face integrals.
   *
   * @tparam assemble_residual Flag to assemble the residual or the Jacobian.
   *
   * @param[in] integrator FEFaceEvaluation object that allows to evaluate
   * functions at quadrature points and perform face integrations.
   */
  template <bool assemble_residual>
  void
  do_boundary_face_integral_local(FEFaceIntegrator &integrator) const;

  /**
   * @brief Loop over all boundary face batches within certain range and perform a face
   * integral with access to global vectors, i.e., gathering and scattering
   * values.
   *
   * This is used to weakly impose Dirichlet boundary conditions or outlet
   * boundary conditions.
   *
   * @tparam assemble_residual Flag to assemble the residual or the Jacobian.
   *
   * @param[in] matrix_free Object that contains all data.
   * @param[in,out] dst Global vector where the final result is added.
   * @param[in] src Input vector with all values in all cells.
   * @param[in] range Range of the face batch.
   */
  template <bool assemble_residual>
  void
  do_boundary_face_integral_range(
    const MatrixFree<dim, number>               &matrix_free,
    VectorType                                  &dst,
    const VectorType                            &src,
    const std::pair<unsigned int, unsigned int> &range) const;

  /**
   * @brief Loop over all internal face batches within certain range and perform a face
   * integral with access to global vectors, i.e., gathering and scattering
   * values.
   *
   * This is only required for compilation and not needed for our CG
   * implementation.
   *
   * @param[in] matrix_free Object that contains all data.
   * @param[in,out] dst Global vector where the final result is added.
   * @param[in] src Input vector with all values in all cells.
   * @param[in] range Range of the face batch.
   */
  void
  do_internal_face_integral_range(
    const MatrixFree<dim, number>               &matrix_free,
    VectorType                                  &dst,
    const VectorType                            &src,
    const std::pair<unsigned int, unsigned int> &range) const;

  /**
   * @brief Interface to function in charge of computing the residual using a cell
   * integral in a cell batch with gathering and scattering values.
   *
   * Should be overriden by derived classes.
   *
   * @param[in] matrix_free Object that contains all data.
   * @param[in,out] dst Global vector where the final result is added.
   * @param[in] src Input vector with all values in all cells.
   * @param[in] range Range of the cell batch.
   */
  virtual void
  local_evaluate_residual(
    const MatrixFree<dim, number>               &matrix_free,
    VectorType                                  &dst,
    const VectorType                            &src,
    const std::pair<unsigned int, unsigned int> &range) const = 0;

  /**
   * @brief Initialize time stepping data such as the time step size and BDF
   * coefficients.
   *
   * @return TimeSteppingData structure containing all of the information for time-stepping

   */
  TimeSteppingData
  initialize_time_stepping_data() const;

  /**
   * @brief Gather the time-stepping data and the kinematic viscosity used by
   * the cell and face kernels into kernel_time_stepping_data and
   * kernel_kinematic_viscosity. These values do not change during one
   * application of the operator, so they are gathered once at the start of
   * every function that applies the operator instead of once per cell batch.
   */
  void
  update_kernel_data() const;

  /**
   * @brief Compute the terms of the Jacobian that only depend on the
   * linearization point and store them in linearization_data, on a cell batch.
   *
   * Must be overridden by the derived operators that set
   * use_linearization_data.
   *
   * @param[in] integrator FEEvaluation object with the values, the gradients
   * and, if enabled in the Jacobian, the hessians of the linearization point.
   */
  virtual void
  compute_linearization_data(const FECellIntegrator & /*integrator*/)
  {
    AssertThrow(false, ExcNotImplemented());
  }


private:
  /**
   * @brief Get the refinement edges. Only needed if the local smoothing
   * multigrid approach is used.
   *
   * @param[in] matrix_free Object that contains all data.
   *
   * @return Set containing the indices of the refinement edges.
   */
  static IndexSet
  get_refinement_edges(const MatrixFree<dim, number> &matrix_free);

protected:
  /**
   * @brief Object storing all the relevant data needed for the matrix free
   * implementation.
   *
   */
  MatrixFree<dim, number> matrix_free;

  /**
   * @brief Object that stores constraints for the matrix free implementation.
   *
   */
  AffineConstraints<number> constraints;

  /**
   * @brief Sparsity pattern used when the matrix of certain level is computed
   * and stored.
   */
  mutable DynamicSparsityPattern dsp;

  /**
   * @brief Sparse trilinos matrix used when the matrix of certain level is computed
   * and stored.
   *
   */
  mutable TrilinosWrappers::SparseMatrix system_matrix;

  /**
   * @brief Aligned vector to store the element size of all the elements.
   *
   */
  AlignedVector<VectorizedArray<number>> element_size;

  /**
   * @brief Per-cell-batch mask used to suppress contributions from solid
   * cells (material_id > 0) inside the cell integrals.
   *
   * Each lane is 1.0 for fluid cells and 0.0 for solid cells. Mirrors the
   * matrix-based behavior where solid cells are skipped during assembly. Only
   * filled when
   * @p has_solids is true.
   *
   */
  AlignedVector<VectorizedArray<number>> solid_cell_mask;

  /**
   * @brief Flag indicating whether the simulation contains any solid region
   * (material_id > 0).
   *
   * When false, the solid-cell masking is skipped entirely so the no-solid case
   * has zero overhead in the inner loop.
   *
   */
  bool has_solids = false;

  /**
   * @brief Time-stepping data used by the cell kernels, gathered by
   * update_kernel_data() at the start of each operator application.
   *
   */
  mutable TimeSteppingData kernel_time_stepping_data;

  /**
   * @brief Kinematic viscosity used by the cell and face kernels, gathered by
   * update_kernel_data() at the start of each operator application.
   *
   */
  mutable double kernel_kinematic_viscosity = 0.0;

  /**
   * @brief Flag set by the derived operators that read the full hessian of the
   * linearization point (nonlinear_previous_hessian), such as the VANS
   * operator. When false, this table is neither allocated nor filled.
   *
   */
  bool store_previous_hessian = false;

  /**
   * @brief Flag set by the derived operators whose Jacobian reads the
   * linearization point from linearization_data. When true, this table is
   * filled by compute_linearization_data(), and the tables with the values, the
   * gradients and the hessians of the linearization point are neither allocated
   * nor filled.
   *
   * The only term of the linearization point that these operators read from
   * another table is the LSIC stabilization parameter
   * (stabilization_parameter_lsic), used with the GLS and RBVMS
   * stabilizations.
   *
   */
  bool use_linearization_data = false;

  /**
   * @brief Table with the terms of the Newtonian Jacobian that only depend on
   * the linearization point, at each quadrature point. They are gathered so
   * that the vmult goes through a single array. They are calculated by
   * compute_linearization_data() and read by do_cell_integral_local().
   *
   * With \f$(\mathbf{u}, p)\f$ the linearization point and
   * \f$\mathbf{u}_\mathrm{adv}\f$ the advective velocity, the entries at a
   * quadrature point are, for i,k < dim:
   * - [i][k]: \f$\partial_k u_i\f$, the velocity gradient;
   * - [i][dim]: \f$\tau R_i\f$, the stabilization parameter times the strong
   *   residual of the momentum equation;
   * - [dim][k]: \f$u_{\mathrm{adv},k}\f$, the advective velocity;
   * - [dim][dim]: \f$\tau\f$, the stabilization parameter;
   *
   * with
   * \f[
   * \mathbf{R} = \partial_t \mathbf{u}
   * + (\mathbf{u}_\mathrm{adv} \cdot \nabla) \mathbf{u}
   * + \nabla p - \nu \nabla^2 \mathbf{u} - \mathbf{f}.
   * \f]
   *
   * With the RBVMS stabilization, \f$\tau R_i = -u'_i\f$, with
   * \f$\mathbf{u}'\f$ the fine-scale velocity. With the dynamic velocity
   * subscale, the entry [i][dim] of the operator of the system also contains
   * the memory \f$\mathbf{m}'\f$ of the fine-scale velocity
   * (fine_scale_velocity_memory): it is
   * \f$\tau (R_i + m'_i) = -u'_i\f$.
   *
   */
  Table<2, Tensor<2, dim + 1, VectorizedArray<number>>> linearization_data;

  /**
   * @brief Flag indicating whether linearization_data accounts for the current
   * source terms, time derivatives and memory of the fine-scale velocity. Every
   * function that changes one of them sets it to false, and
   * evaluate_non_linear_term_and_calculate_tau(), which must hence be called
   * last, sets it to true.
   *
   */
  bool linearization_data_is_current = false;

  /**
   * @brief Finite element degree for the operator.
   *
   */
  unsigned int fe_degree;

  /**
   * @brief Force function or source function for the Navier-Stokes equations.
   *
   */
  std::shared_ptr<Function<dim>> forcing_function;

  /**
   * @brief Additional source term in the case of dynamic flow control.
   *
   */
  Tensor<1, dim, VectorizedArray<number>> beta_force;

  /**
   * @brief Type of rotating frame. With srf, the Coriolis and centrifugal
   * accelerations are added to the momentum equation.
   *
   */
  Parameters::VelocitySource::RotatingFrameType rotating_frame_type =
    Parameters::VelocitySource::RotatingFrameType::none;

  /**
   * @brief Angular velocity \f$\boldsymbol{\omega}\f$ of the rotating frame.
   * Only its z component is used in 2D.
   *
   */
  Tensor<1, 3> angular_velocity;

  /**
   * @brief Stabilization type needed to add or remove terms from operator.
   *
   */
  StabilizationType stabilization;

  /**
   * @brief Model of the RBVMS fine-scale velocity (quasi-static or dynamic).
   *
   */
  Parameters::Stabilization::VelocitySubscale velocity_subscale =
    Parameters::Stabilization::VelocitySubscale::quasi_static;

  /**
   * @brief Object storing the information regarding the time stepping method.
   *
   */
  std::shared_ptr<SimulationControl> simulation_control;

  /**
   * @brief Object pointing to the physical properties manager of the matrix free class.
   *
   */
  std::shared_ptr<PhysicalPropertiesManager> properties_manager;

  /**
   * @brief Boundary conditions object to impose the correct boundary conditions.
   *
   * This object is only used to impose boundary conditions that appear in the
   * weak form as face terms (Weak Dirichlet boundary conditions and,
   * eventually, outlets). However, the entire boundary_conditions object is
   * stored instead of trying to isolate which parameters are used since many of
   * them are used in the initialization of the boundary conditions.
   *
   */
  BoundaryConditions::FluidDynamicsBoundaryConditions<dim> boundary_conditions;

  /**
   * @brief Flag to turn hessian terms from jacobian on or off.
   *
   */
  bool enable_hessians_jacobian;

  /**
   * @brief Flag to turn hessian terms from residual on or off.
   *
   */
  bool enable_hessians_residual;

  /**
   * @brief Table with precomputed forcing term values.
   *
   */
  Table<2, Tensor<1, dim, VectorizedArray<number>>> forcing_terms;


  /**
   * @brief Table with precomputed thermal buoyancy term values.
   *
   */
  Table<2, Tensor<1, dim, VectorizedArray<number>>> thermal_buoyancy_term;

  /**
   * @brief Flag to turn the calculation of face terms on or off.
   * This is used for weakly imposed Dirichlet boundary conditions or outlets.
   *
   */
  bool enable_face_terms;

  /**
   * @brief Table with correct alignment for vectorization to store the values
   * of the previous newton step.
   *
   */
  Table<2, Tensor<1, dim + 1, VectorizedArray<number>>>
    nonlinear_previous_values;

  /**
   * @brief Table with correct alignment for vectorization to store the gradients
   * of the previous newton step.
   *
   */
  Table<2, Tensor<1, dim + 1, Tensor<1, dim, VectorizedArray<number>>>>
    nonlinear_previous_gradient;

  /**
   * @brief Table with correct alignment for vectorization to store the hessian
   * diagonal of the previous newton step.
   *
   */
  Table<2, Tensor<1, dim + 1, Tensor<1, dim, VectorizedArray<number>>>>
    nonlinear_previous_hessian_diagonal;

  /**
   * @brief Table with correct alignment for vectorization to store the hessian
   *  of the previous newton step.
   *
   */
  Table<2, Tensor<1, dim + 1, Tensor<2, dim, VectorizedArray<number>>>>
    nonlinear_previous_hessian;

  /**
   * @brief Table with correct alignment for vectorization to store the time derivatives
   * of previous solutions.
   *
   */
  Table<2, Tensor<1, dim + 1, VectorizedArray<number>>>
    time_derivatives_previous_solutions;

  /**
   * @brief Table with correct alignment for vectorization to store the memory
   * m' = sum_{j>=1} beta_j u'_{n+1-j} of the dynamic RBVMS fine-scale velocity.
   * It is only allocated by initialize_fine_scale_velocity_history() (operator
   * of the system, dynamic velocity subscale, transient simulation), and is
   * empty otherwise.
   *
   */
  Table<2, Tensor<1, dim, VectorizedArray<number>>> fine_scale_velocity_memory;

  /**
   * @brief Tables with correct alignment for vectorization to store the
   * history of the dynamic RBVMS fine-scale velocity: entry j holds u'_{n-j},
   * that is the fine-scale velocity of the last converged time step and of the
   * ones before it. There is one entry per previous solution of the
   * time-stepping method (three for BDF3). They are only allocated by
   * initialize_fine_scale_velocity_history(), and the vector is empty
   * otherwise.
   *
   */
  std::vector<Table<2, Tensor<1, dim, VectorizedArray<number>>>>
    fine_scale_velocity_history;

  /**
   * @brief Table with correct alignment for vectorization to store the values
   * of the velocity at faces.
   *
   */
  Table<2, Tensor<1, dim + 1, VectorizedArray<number>>>
    face_nonlinear_previous_values;

  /**
   * @brief Table with correct alignment for vectorization to store the values
   * of the target velocity of a weakly imposed Dirichlet boundary condition.
   *
   */
  Table<2, Tensor<1, dim, VectorizedArray<number>>> face_target_velocity;

  /**
   * @brief Table with correct alignment for vectorization to store the values
   * of the target pressure of a pressure boundary condition.
   *
   */
  Table<2, VectorizedArray<number>> face_target_pressure;

  /**
   * @brief Table with correct alignment for vectorization to store the values
   * of the prescribed Neumann traction boundary condition values.
   *
   * \f$
   * (\boldsymbol{\sigma} \cdot \mathbf{n},\, \mathbf{v}) =
   * (\mathrm{traction\_fn},\, \mathbf{v})\f$.
   * assembled \f$(\mathbf{v},\mathrm{traction\_fn})\f$ on boundary faces where
   * Neumann traction is prescribed. Our test function v involves both velocity
   * and pressure components. Hence, the prescribed_neumann_traction has
   * \f$\dim\f$ components corresponding to velocity and 1 component
   * corresponding to pressure (which is dummy), totalling \f$\dim+1\f$
   * components.
   */
  Table<2, Tensor<1, dim + 1, VectorizedArray<number>>>
    prescribed_neumann_traction;

  /**
   * @brief Table with correct alignment for vectorization to store the values
   * of the stabilization parameter tau.
   *
   */
  Table<2, VectorizedArray<number>> stabilization_parameter;

  /**
   * @brief Table with correct alignment for vectorization to store the values
   * of the stabilization parameter tau lsic.
   *
   */
  Table<2, VectorizedArray<number>> stabilization_parameter_lsic;


  /**
   * @brief Table with correct alignment for vectorization to store the values
   * of the kinematic viscosity.
   *
   */
  Table<2, VectorizedArray<number>> kinematic_viscosity_vector;

  /**
   * @brief Table with correct alignment for vectorization to store the values
   * of the gradient of the kinematic viscosity w.r.t shear rate.
   *
   */
  Table<2, VectorizedArray<number>> grad_kinematic_viscosity_shear_rate;

  /**
   * @brief Table with correct alignment for vectorization to store the values
   * of the kinematic viscosity gradient.
   *
   */
  Table<2, Tensor<1, dim + 1, VectorizedArray<number>>>
    kinematic_viscosity_gradient;

  /**
   * @brief Table with correct alignment for vectorization to store the values
   * of the shear_rate.
   *
   */
  Table<2, Tensor<1, dim + 1, Tensor<1, dim, VectorizedArray<number>>>>
    previous_shear_rate;

  /**
   * @brief Table with correct alignment for vectorization to store the values
   * of the shear_rate_magnitude.
   *
   */
  Table<2, VectorizedArray<number>> previous_shear_rate_magnitude;

  /**
   * @brief Table with correct alignment for vectorization to store the values
   * of the face penalization term effective_beta_face.
   *
   */
  Table<1, VectorizedArray<number>> effective_beta_face;

  /**
   * @brief Flag to turn the computation of mortar coupling terms on or off.
   */
  bool enable_mortar;

  /**
   * @brief Table with correct alignment for vectorization to store the values
   * of the velocity within the advective term.
   *
   * If ALE is enabled, this term is given by u - u_ALE. Otherwise, it returns
   * the regular velocity tensor.
   *
   */
  Table<2, Tensor<1, dim + 1, VectorizedArray<number>>>
    nonlinear_previous_advective_values;

  /**
   * @brief Table with correct alignment for vectorization to store the values
   * of the ALE velocity used in mortar coupling terms.
   *
   */
  Table<2, Tensor<1, dim + 1, VectorizedArray<number>>> velocity_ale;

  /**
   * @brief Vector with the constrained indices used for the local smoothing approach.
   *
   */
  std::vector<unsigned int> constrained_indices;

  /**
   * @brief Vector with the constrained values used for the local smoothing approach.
   *
   */
  mutable std::vector<std::pair<number, number>> constrained_values;

  /**
   * @brief Vector with the constrained edge indices for the local smoothing approach.
   *
   */
  std::vector<unsigned int> edge_constrained_indices;

  /**
   * @brief Variable to identify whether there are edge constrained indices for the
   * local smoothing approach.
   *
   */
  bool has_edge_constrained_indices = false;

  /**
   * @brief Vector with edge constrained values used for the local smoothing approach.
   *
   */
  mutable std::vector<number> edge_constrained_values;


  /**
   * @brief Vector used to mark edge constrained cells in order to verify constrained indices
   * for the local smoothing approach.
   *
   */
  std::vector<bool> edge_constrained_cell;

  /**
   * @brief DoF mask object needed for the sparsity pattern and computation of the system
   * matrix of the coarse level in case FE_Q_iso_Q1 elements are used.
   *
   */
  Table<2, bool> bool_dof_mask;

  /**
   * @brief Conditional OStream for parallel output.
   *
   */
  ConditionalOStream pcout;


public:
  /**
   * @brief Timer for internal operator calls.
   *
   */
  mutable TimerOutput timer;
};

/**
 * @brief Implements the matrix-free operator to solve steady/transient Navier-Stokes equations
 * using stabilization.
 *
 * @tparam dim An integer that denotes the number of spatial dimensions.
 * @tparam number Abstract type for number across the class (i.e., double).
 */
template <int dim, typename number>
class NavierStokesStabilizedOperator
  : public NavierStokesOperatorBase<dim, number>
{
public:
  using FECellIntegrator = FEEvaluation<dim, -1, 0, dim + 1, number>;
  using FEFaceIntegrator = FEFaceEvaluation<dim, -1, 0, dim + 1, number>;
  using VectorType       = LinearAlgebra::distributed::Vector<number>;

  NavierStokesStabilizedOperator();

protected:
  /**
   * @brief Compute the terms of the Newtonian Jacobian that only depend on the
   * linearization point and store them in linearization_data, on a cell batch.
   *
   * The SUPG term of the residual is
   * \f$(\tau \mathbf{R}, (\mathbf{u}_\mathrm{adv} \cdot \nabla)
   * \mathbf{v})\f$, with \f$\mathbf{R}\f$ the strong residual of the momentum
   * equation, given in the description of linearization_data. Its linearization
   * for an increment \f$(\delta \mathbf{u}, \delta p)\f$, with \f$\tau\f$
   * constant, is
   * \f[
   * (\tau \, \delta \mathbf{R},
   * (\mathbf{u}_\mathrm{adv} \cdot \nabla) \mathbf{v})
   * + (\tau \mathbf{R}, (\delta \mathbf{u} \cdot \nabla) \mathbf{v}),
   * \f]
   * with
   * \f[
   * \delta \mathbf{R} = \partial_t \delta \mathbf{u}
   * + (\mathbf{u}_\mathrm{adv} \cdot \nabla) \delta \mathbf{u}
   * + (\delta \mathbf{u} \cdot \nabla) \mathbf{u}
   * + \nabla \delta p - \nu \nabla^2 \delta \mathbf{u}.
   * \f]
   * The first term depends on the increment and is computed at every
   * application of the Jacobian. In the second one, \f$\tau \mathbf{R}\f$ only
   * depends on the linearization point: it is computed here, once per
   * linearization.
   *
   * With the RBVMS stabilization, the terms of the residual are written with
   * the fine-scale velocity \f$\mathbf{u}' = -\tau (\mathbf{R} +
   * \mathbf{m}')\f$, with \f$\mathbf{m}'\f$ its memory, which is zero for the
   * quasi-static velocity subscale. Its increment \f$\delta \mathbf{u}' =
   * -\tau \, \delta \mathbf{R}\f$ is computed at every application of the
   * Jacobian, and \f$-\mathbf{u}'\f$ is computed here.
   *
   * @param[in] integrator FEEvaluation object with the values, the gradients
   * and, if enabled in the Jacobian, the hessians of the linearization point.
   */
  void
  compute_linearization_data(const FECellIntegrator &integrator) override;

  /**
   * @brief Perform cell integral on a cell batch without gathering and scattering
   * the values, and according to the Jacobian of the discretized
   * steady/transient Navier-Stokes equations with stabilization.
   *
   * For an increment \f$(\delta \mathbf{u}, \delta p)\f$ and the test functions
   * \f$(\mathbf{v}, q)\f$, the Jacobian is
   * \f[
   * (q, \nabla \cdot \delta \mathbf{u})
   * + (\mathbf{v}, \partial_t \delta \mathbf{u}
   * + (\mathbf{u}_\mathrm{adv} \cdot \nabla) \delta \mathbf{u}
   * + (\delta \mathbf{u} \cdot \nabla) \mathbf{u})
   * - (\nabla \cdot \mathbf{v}, \delta p)
   * + \nu (\nabla \mathbf{v}, \nabla \delta \mathbf{u}),
   * \f]
   * plus the PSPG term and the two SUPG terms
   * \f[
   * (\nabla q, \tau \, \delta \mathbf{R})
   * + ((\mathbf{u}_\mathrm{adv} \cdot \nabla) \mathbf{v},
   * \tau \, \delta \mathbf{R})
   * + ((\delta \mathbf{u} \cdot \nabla) \mathbf{v}, \tau \mathbf{R}),
   * \f]
   * plus, with the GLS stabilization, the GLS and LSIC terms
   * \f[
   * - (\nu \nabla^2 \mathbf{v}, \tau \, \delta \mathbf{R})
   * + (\nabla \cdot \mathbf{v}, \tau' \, \nabla \cdot \delta \mathbf{u}).
   * \f]
   * With the RBVMS stabilization, \f$\tau \, \delta \mathbf{R}\f$ and
   * \f$\tau \mathbf{R}\f$ are \f$-\delta \mathbf{u}'\f$ and
   * \f$-\mathbf{u}'\f$, with \f$\mathbf{u}'\f$ the fine-scale velocity, and
   * the Jacobian also contains the LSIC term and the linearization of the
   * cross-stress and Reynolds-stress terms
   * \f[
   * - (\nabla \mathbf{v}, \delta \mathbf{u} \otimes \mathbf{u}'
   * + \mathbf{u} \otimes \delta \mathbf{u}')
   * - (\nabla \mathbf{v}, \delta \mathbf{u}' \otimes \mathbf{u}'
   * + \mathbf{u}' \otimes \delta \mathbf{u}').
   * \f]
   * \f$\mathbf{R}\f$ and \f$\delta \mathbf{R}\f$ are given in the descriptions
   * of linearization_data and compute_linearization_data(). The terms \f$\nabla
   * \mathbf{u}\f$, \f$\mathbf{u}_\mathrm{adv}\f$, \f$\tau\f$ and \f$\tau
   * \mathbf{R}\f$ are not calculated here, but read from linearization_data.
   *
   * @param[in] integrator FEEvaluation object that allows to evaluate functions
   * at quadrature points and perform cell integrations.
   */
  void
  do_cell_integral_local(FECellIntegrator &integrator) const override;

  /**
   * @brief Perform cell integral on a cell batch with gathering and scattering
   * the values, and according to the residual of the discretized
   * steady/transient Navier-Stokes equations with stabilization.
   *
   * @param[in] matrix_free Object that contains all data.
   * @param[in,out] dst Global vector where the final result is added.
   * @param[in] src Input vector with all values in all cells.
   * @param[in] range Range of the cell batch.
   */
  void
  local_evaluate_residual(
    const MatrixFree<dim, number>               &matrix_free,
    VectorType                                  &dst,
    const VectorType                            &src,
    const std::pair<unsigned int, unsigned int> &range) const override;
};

/**
 * @brief Implements the matrix-free operator to solve steady/transient non-Newtonian Navier-Stokes equations using stabilization.
 *
 * @tparam dim An integer that denotes the number of spatial dimensions.
 * @tparam number Abstract type for number across the class (i.e., double).
 */
template <int dim, typename number>
class NavierStokesNonNewtonianStabilizedOperator
  : public NavierStokesOperatorBase<dim, number>
{
public:
  using FECellIntegrator = FEEvaluation<dim, -1, 0, dim + 1, number>;
  using FEFaceIntegrator = FEFaceEvaluation<dim, -1, 0, dim + 1, number>;
  using VectorType       = LinearAlgebra::distributed::Vector<number>;

  NavierStokesNonNewtonianStabilizedOperator();

protected:
  /**
   * @brief Perform cell integral on a cell batch without gathering and scattering
   * the values, and according to the Jacobian of the discretized
   * steady/transient Navier-Stokes equations with stabilization.
   *
   * @param[in] integrator FEEvaluation object that allows to evaluate functions
   * at quadrature points and perform cell integrations.
   */
  void
  do_cell_integral_local(FECellIntegrator &integrator) const override;

  /**
   * @brief Perform cell integral on a cell batch with gathering and scattering
   * the values, and according to the residual of the discretized
   * steady/transient Navier-Stokes equations with stabilization.
   *
   * @param[in] matrix_free Object that contains all data.
   * @param[in,out] dst Global vector where the final result is added.
   * @param[in] src Input vector with all values in all cells.
   * @param[in] range Range of the cell batch.
   */
  void
  local_evaluate_residual(
    const MatrixFree<dim, number>               &matrix_free,
    VectorType                                  &dst,
    const VectorType                            &src,
    const std::pair<unsigned int, unsigned int> &range) const override;
};

#endif
