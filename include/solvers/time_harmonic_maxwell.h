// SPDX-FileCopyrightText: Copyright (c) 2025-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_time_harmonic_maxwell_h
#define lethe_time_harmonic_maxwell_h

#include <core/output_struct.h>
#include <core/parameters.h>
#include <core/simulation_control.h>
#include <core/vector.h>

#include <solvers/auxiliary_physics.h>
#include <solvers/copy_data.h>
#include <solvers/multiphysics_interface.h>
#include <solvers/simulation_parameters.h>
#include <solvers/time_harmonic_maxwell_assemblers.h>
#include <solvers/time_harmonic_maxwell_scratch_data.h>

#include <deal.II/base/convergence_table.h>
#include <deal.II/base/numbers.h>
#include <deal.II/base/tensor.h>
#include <deal.II/base/timer.h>

#include <deal.II/distributed/tria_base.h>

#include <deal.II/fe/fe_dgq.h>
#include <deal.II/fe/fe_nedelec.h>
#include <deal.II/fe/fe_values.h>

#include <deal.II/grid/grid_tools.h>

#include <deal.II/lac/solver_control.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/trilinos_precondition.h>
#include <deal.II/lac/trilinos_sparse_matrix.h>
#include <deal.II/lac/trilinos_vector.h>

#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/error_estimator.h>
#include <deal.II/numerics/solution_transfer.h>

#include <memory>


/**
 * @class TimeHarmonicMaxwell Auxiliary physics solver for the time harmonic
 * form of the Maxwell equations.
 * This class implements an auxiliary physics solver for the ultraweak
 * formulation of the time-harmonic Maxwell equations using the Discontinuous
 * Petrov-Galerkin (DPG) method. The solver is designed to work in
 * three-dimensional spaces and requires the 3 sets of Finite Element spaces
 * that define the DPG method: the interior trial space that is discontinuous
 * between elements, the skeleton trace space that lives on the faces of the
 * mesh elements and connects the interior solutions of adjacent elements, and
 * the test space that is enriched compared to the trial space and is also
 * discontinuous between elements.
 **/

using VectorType = GlobalVectorType;

DeclException1(
  TimeHarmonicMaxwellBoundaryConditionMissing,
  types::boundary_id,
  << "The boundary id: " << arg1
  << " is defined in the triangulation, but not as a boundary condition for the TimeHarmonicMaxwell physics. Lethe does not assign a default boundary condition to boundary ids. Every boundary id defined within the triangulation must have a corresponding boundary condition defined in the input file.");

DeclException1(
  TimeHarmonicMaxwellDimensionNotSupported,
  int,
  << "The time-harmonic Maxwell solver does not support dimension: " << arg1
  << ". Currently, only 3D problems are supported as the 2D version of curls and cross products have completely different definitions than their 3D counterparts.");

template <int dim>
class TimeHarmonicMaxwell : public AuxiliaryPhysics<dim, VectorType>
{
public:
  /**
   * @brief Constructor.
   *
   * @param multiphysics_interface Interface to the auxiliary physics that will be
   * solved on top of a computational fluid dynamic simulation.
   * @param p_simulation_parameters Contains the simulation parameter file
   * information.
   * @param p_triangulation Contains the mesh information. In a
   * parallel::DistributedTriangulationBase<dim> not every detail may be known
   * on each processor. The mesh is distributed between the processors.
   * @param p_simulation_control Object responsible for the control of
   * steady-state and transient simulations. Contains all the information
   * related to time stepping and the stopping criteria.
   *
   */
  TimeHarmonicMaxwell(
    MultiphysicsInterface<dim>      *multiphysics_interface,
    const SimulationParameters<dim> &p_simulation_parameters,
    const std::shared_ptr<parallel::DistributedTriangulationBase<dim>>
                                      &p_triangulation,
    std::shared_ptr<SimulationControl> p_simulation_control);

  /**
   * @brief TimeHarmonicMaxwell - Base destructor. At the present
   * moment this is an interface with nothing.
   */
  virtual ~TimeHarmonicMaxwell() = default;

  /**
   * @brief Gather and return vector of output structs that are particular to some applications.
   *
   * @return Vector of OutputStructs that will be used to write the output results as VTU files.
   */
  virtual std::vector<OutputStruct<dim, VectorType>>
  gather_output_hook() override;

  /**
   * @brief Calculates the L2 error of the solution.
   *
   * It returns a vector of doubles containing the L2 errors of the real and
   * imaginary parts of the electric and magnetic fields in the order [E_real,
   * E_imag, H_real, H_imag].
   */
  std::vector<double>
  calculate_L2_error();

  /**
   * @brief Carry out the operations required to finish a simulation correctly.
   */
  virtual void
  finish_simulation() override;

  /**
   * @brief Carry out the operations required to rearrange the values of the
   * previous solution at the end of a time step.
   */
  virtual void
  percolate_time_vectors() override;

  /**
   * @brief Carry out modifications on the auxiliary physics solution.
   *
   * To be defined for some physics only (eg. free surface, see cls.h).
   */
  virtual void
  modify_solution() override;

  /**
   * @brief Updates non zero constraints if the boundary is time-dependent.
   */
  virtual void
  update_boundary_conditions() override;

  /**
   * @brief Postprocess the auxiliary physics results.
   *
   * Post-processing this case implies the calculation of all derived quantities
   * using the solution vector of the physics. It does not concern the output of
   * the solution using the DataOutObject, which is accomplished through the
   * attach_solution_to_output function
   */
  virtual void
  postprocess(bool first_iteration) override;

  /**
   * @brief Output the per iteration wallclock times.
   */
  void
  output_per_iteration_timer() override;

  /**
   * @brief pre_mesh_adaption Prepares the auxiliary physics variables for a
   * mesh refinement/coarsening.
   */
  virtual void
  pre_mesh_adaptation() override;

  /**
   * @brief post_mesh_adaption Interpolates the auxiliary physics variables to the new mesh.
   */
  virtual void
  post_mesh_adaptation() override;

  /**
   * @brief Prepares auxiliary physics to write checkpoint.
   *
   * @param[in] checkpoint_slot_label Label of the checkpoint slot.
   */
  virtual void
  write_checkpoint(const std::string &checkpoint_slot_label) override;

  /**
   * @brief Set solution vector of Auxiliary Physics using checkpoint.
   *
   * @param[in] checkpoint_slot_label Label of the checkpoint slot.
   */
  virtual void
  read_checkpoint(const std::string &checkpoint_slot_label) override;

  /**
   * @brief Returns a vector of references to TableHandler objects that needs to
   * be serialized/deserialized for a given TimeHarmonicMaxwell solver.
   *
   * @return Structure containing the TableHandler objects and their corresponding file names.
   */
  virtual std::vector<OutputStructTableHandler>
  gather_tables() override;

  /**
   * @brief Compute the error estimator selected in the parameters for adaptive mesh refinement.
   *
   * @param[in] ivar The current element of the map
   * simulation_parameters.mesh_adaptation.variables
   *
   * @param[in,out] estimated_error_per_cell The deal.II vector of
   * estimated_error_per_cell
   */
  void
  compute_error_estimate(
    const std::pair<const Variable, Parameters::MultipleAdaptationParameters>
                          &ivar,
    dealii::Vector<float> &estimated_error_per_cell) override;

  /**
   * @brief Compute the Kelly error estimator on the electromagnetic variable for mesh refinement.
   *
   * See :
   * https://www.dealii.org/current/doxygen/deal.II/classKellyErrorEstimator.html
   * for more information on the Kelly error estimator.
   *
   * @param[in,out] estimated_error_per_cell The deal.II vector of
   * estimated_error_per_cell
   * @param[in] component_mask The component mask corresponding to the
   * electromagnetic variable
   */
  void
  compute_kelly(dealii::Vector<float> &estimated_error_per_cell,
                const ComponentMask   &component_mask);

  /**
   * @brief Compute the DPG error estimator based on the energy norm residual used to refine mesh of the TimeHarmonicMaxwell physics.
   *
   * @param[in] ivar The current element of the map
   * simulation_parameters.mesh_adaptation.variables
   *
   * @param[in,out] estimated_error_per_cell The deal.II vector of
   * estimated_error_per_cell
   */
  virtual void
  compute_dpg_error(dealii::Vector<float> &estimated_error_per_cell);

  /**
   * @brief Sets up the DofHandler and the degree of freedom associated with the physics.
   */
  virtual void
  setup_dofs() override;

  /**
   * @brief Sets up the initial conditions associated with the physics.
   *
   * Generally, most physics only support imposing nodal values, but some
   * physics additionally support the use of L2 projection or steady-state
   * solutions.
   */
  virtual void
  set_initial_conditions() override;

  /**
   * @brief Sets up preconditioner of the system matrix.
   */
  void
  setup_preconditioner() override;

  /**
   * @brief Define the constraints for the TimeHarmonicMaxwell solver.
   *
   * This is equivalent to the define_non_zero_constraints method in other
   * physics solvers, but here there is no need to separate zero and non-zero
   * constraints.
   */
  void
  define_constraints();

  /**
   * @brief Solve the linear system using the CG solver.
   *
   * The CG solver is initialized with the solution from the previous linear
   * system solve, stored in the `initial_guess_iterative_solver` vector. The
   * initial guess is set to zero for the first solve of a simulation, after
   * restarting from a checkpoint, and after mesh adaptation.
   *
   * The `present_solution_skeleton` vector cannot be used directly as an
   * initial guess because it is rescaled according to the user-defined
   * parameters. Consequently, its rescaled values generally provide a poor
   * initial guess for the CG solver. Storing the initial guess separately
   * avoids the need to perform an inverse scaling of
   * `present_solution_skeleton`. It also ensures that the interior and skeleton
   * solutions remain synchronized in the same scaling. The
   * `initial_guess_iterative_solver` vector is updated after each linear system
   * solve.
   */
  void
  solve_linear_system() override;

  /**
   * @brief Getter method to access the private attribute dof_handler for the
   * physics currently solved.
   *
   * NB : The dof_handler that is returned by this function is the one for the
   * interior trial space of the DPG system. It is where the interior solution
   * lives and therefore is the one we are interested in. The other two
   * DoFHandlers of the class are used for computation to obtain the interior of
   * the cell solution.
   */
  virtual const DoFHandler<dim> &
  get_dof_handler() override
  {
    return *dof_handler_trial_interior;
  }

  /**
   * @brief Getter method to access the private attribute evaluation_point for
   * the currently solved physics.
   *
   * @return The vector at which the evaluation is performed.
   */
  GlobalVectorType &
  get_evaluation_point() override
  {
    AssertThrow(
      false,
      ExcMessage(
        "The TimeHarmonicMaxwell solver is linear, this method should not be called."));
  }

  /**
   * @brief Getter method to access the private attribute
   * local_evaluation_point for the physic currently solved.
   *
   * @return The local evaluation point. Ghosts cells are not considered in
   * this evaluation.
   */
  GlobalVectorType &
  get_local_evaluation_point() override
  {
    AssertThrow(
      false,
      ExcMessage(
        "The TimeHarmonicMaxwell solver is linear, this method should not be called."));
  }

  /**
   * @brief Getter method to access the private attribute
   * newton_update for the currently solved physics.
   *
   * @return The direction used to perform the newton iteration.
   */
  GlobalVectorType &
  get_newton_update() override
  {
    AssertThrow(
      false,
      ExcMessage(
        "The TimeHarmonicMaxwell solver is linear, this method should not be called."));
  }

  /**
   * @brief Getter method to access the private attribute
   * present_solution for the currently solved physics.
   *
   * NB : present_solution is now passed to the multiphysics interface at the
   * end of the setup_dofs method. In the case of TimeHarmonicMaxwell, it
   * corresponds to the solution in the interior trial space.
   *
   * @return A vector containing all the values of the solution.
   */
  GlobalVectorType &
  get_present_solution() override
  {
    return *present_solution;
  }


  /**
   * @brief Getter method to access the private attribute
   * present_solution_skeleton for the currently solved physics.
   *
   * NB : present_solution_skeleton is only defined for the currently solved
   * physics and is not passed to the multiphysics interface at the end of the
   * setup_dofs method.
   *
   * @return A vector containing all the values of the solution.
   */
  GlobalVectorType &
  get_present_solution_skeleton()
  {
    return *present_solution_skeleton;
  }


  /**
   * @brief Getter method to access the private attribute
   * system_rhs for the currently solved physics.
   *
   * @return Reference to the right hand side vector.
   */
  GlobalVectorType &
  get_system_rhs() override
  {
    return system_rhs;
  }

  /**
   * @brief Getter method to access the private attribute
   * nonzero_constraints for the currently solved physics.
   *
   * @return The nonzero constraints that arise from several sources such
   * as boundary conditions and hanging nodes in the mesh. See the deal.II
   * documentation on constraints on degrees of freedom for more information.
   */
  AffineConstraints<double> &
  get_nonzero_constraints() override
  {
    return nonzero_constraints;
  }

  /**
   * @brief Output the L2 and Linfty norms of the correction vector.
   */
  void
  output_newton_update_norms() override
  {
    AssertThrow(
      false,
      ExcMessage(
        "The TimeHarmonicMaxwell solver is linear, this method should not be called."));
  }

  /**
   * @brief Return the metric for residual rescaling.
   *
   * By default, should return 1. If the rescale_residual_by_volume is set to
   * true, the method returns the global volume of the triangulation.
   *
   * @return Rescale metric.
   */
  double
  get_residual_rescale_metric() const override
  {
    return simulation_parameters.linear_solver.at(PhysicsID::electromagnetics)
               .rescale_residual_by_volume ?
             std::sqrt(
               GridTools::volume(*this->triangulation, *this->mapping)) :
             1.;
  }

  /**
   * @brief Manage if the auxiliary physics should be solved at the current iteration. By default, auxiliary physics are solved at every iteration.
   */
  bool
  should_solve_auxiliary_physics() override;

  /**
   * @brief Updates the containers that store the properties from which the material properties of the time-harmonic Maxwell equations can depend on.
   */
  void
  update_material_properties_dependencies();

private:
  /**
   * @brief Calculate the maximum relative change of the effective
   * electromagnetic properties since the last time the time-harmonic Maxwell
   * equations were solved. The effective electric permittivity and magnetic
   * permeability are evaluated at the quadrature points of the locally owned
   * cells, once with the temperature and void fraction fields of the last solve
   * and once with the current ones. The relative change of a property is the
   * magnitude of the difference of the two values divided by the magnitude of
   * the value of the last solve. Used by the threshold time coupling strategy.
   *
   * @return Square of the maximum relative change, over all the quadrature
   * points, both properties and all the processes.
   */
  double
  calculate_maximum_squared_relative_property_change();

  /**
   * @brief Verify consistency of the input parameters for boundary
   * conditions to ensure that for every boundary id within the
   * triangulation, a boundary condition has been specified in the input file.
   */
  void
  verify_consistency_of_boundary_conditions()
  {
    // Sanity check all of the boundary conditions of the triangulation to
    // ensure that they have a type.
    std::vector<types::boundary_id> boundary_ids_in_triangulation =
      this->triangulation->get_boundary_ids();
    for (auto const &boundary_id_in_tria : boundary_ids_in_triangulation)
      {
        AssertThrow(
          simulation_parameters
              .boundary_conditions_time_harmonic_electromagnetics.type.find(
                boundary_id_in_tria) !=
            simulation_parameters
              .boundary_conditions_time_harmonic_electromagnetics.type.end(),
          TimeHarmonicMaxwellBoundaryConditionMissing(boundary_id_in_tria));
      }
  }

  /**
   *  @brief Assemble the matrix associated with the solver.
   */
  void
  assemble_system_matrix() override;

  /**
   * @brief Assemble the rhs associated with the solver.
   */
  void
  assemble_system_rhs() override;

  /**
   * @brief Reconstruct the interior solution from the skeleton solution after solving
   * the linear system on the skeleton only.
   *
   * The local DPG system of each cell is assembled again to compute the
   * interior solution
   * \f$u_h = M_1^{-1} (G^{-1} B)^\dagger (l - \hat{B}\hat{u}_h)\f$ and the
   * DPG residual
   * \f$\Psi = G^{-1}(l - B u_h - \hat{B}\hat{u}_h)\f$ when the DPG error
   * estimate on the cell and is not stored anywhere else.
   */
  void
  reconstruct_interior_solution();

  /**
   * @brief Set up the cell and face assemblers of the DPG system according to
   * the simulation parameters.
   */
  void
  setup_assemblers();

  /**
   * @brief Assemble the uncondensed local DPG system (\f$G\f$, \f$B\f$,
   * \f$\hat{B}\f$ and \f$l\f$) of a cell with the cell and face assemblers,
   * and compute the condensation operators that are common to the assembly
   * and to the interior reconstruction: the Cholesky factorizations of the
   * Gram matrix \f$G\f$ and of \f$M_1 = B^\dagger G^{-1}B\f$, and the matrix
   * \f$G^{-1}B\f$.
   *
   * @param[in] cell The cell of the interior trial space DoFHandler.
   *
   * @param[in,out] scratch_data Scratch data reinitialized on the cell and on
   * each of its faces.
   *
   * @param[out] copy_data Copy data in which the local system and the
   * condensation operators are stored.
   */
  void
  assemble_local_dpg_system(
    const typename DoFHandler<dim>::active_cell_iterator &cell,
    TimeHarmonicMaxwellScratchData<dim>                  &scratch_data,
    DPGCopyData                                          &copy_data);

  /**
   * @brief Assemble the local DPG system of a cell using the function
   * `assemble_local_dpg_system` and condense it on the
   * skeleton unknowns.
   *
   * The condensed matrix is \f$M_3 - M_2^\dagger M_1^{-1} M_2\f$ and the
   * condensed right-hand side is \f$(M_5 - M_2^\dagger M_1^{-1} M_4) l\f$. The
   * operators \f$M_2 = B^\dagger G^{-1}\hat{B}\f$ and
   * \f$M_4 l = B^\dagger G^{-1} l\f$ are computed here since only the
   * condensed system needs them.
   *
   * @param[in] cell The cell of the interior trial space DoFHandler.
   *
   * @param[in,out] scratch_data (see assemble_local_dpg_system)
   *
   * @param[out] copy_data Copy data in which the condensed skeleton system is
   * stored.
   */
  void
  assemble_local_system_matrix(
    const typename DoFHandler<dim>::active_cell_iterator &cell,
    TimeHarmonicMaxwellScratchData<dim>                  &scratch_data,
    DPGCopyData                                          &copy_data);

  /**
   * @brief Distribute the condensed skeleton system of a cell in the global
   * system matrix and right-hand side.
   *
   * @param[in] copy_data Copy data containing the condensed skeleton system.
   */
  void
  copy_local_matrix_to_global_matrix(const DPGCopyData &copy_data);

  /**
   * @brief WorkStream worker of the interior reconstruction.
   *
   * It assembles the local DPG system of a cell with
   * `assemble_local_dpg_system()` and uses the skeleton solution of the cell
   * \f$\hat{u}_h\f$ to compute:
   * - the interior solution of the cell
   *   \f$u_h = M_1^{-1} (G^{-1} B)^\dagger (l - \hat{B}\hat{u}_h)\f$, which is
   *   equal to \f$M_1^{-1} (M_4 l - M_2 \hat{u}_h)\f$ since \f$G\f$ is
   *   symmetric, but does not require the matrix \f$M_2\f$;
   * - if the DPG error estimator is activated, the error representation
   *   function of the cell, which is the Riesz representation of the residual
   *   in the test space (it solves \f$G \Psi = R\f$),
   *   \f$\Psi = G^{-1}(l - B u_h - \hat{B}\hat{u}_h)\f$, and the squared
   *   energy norm of the residual
   *   \f$\|R\|^2_V = R^\dagger G^{-1} R = (l - B u_h -
   *   \hat{B}\hat{u}_h)^\dagger \Psi\f$.
   *
   * @param[in] cell The cell of the interior trial space DoFHandler.
   *
   * @param[in,out] scratch_data (see assemble_local_dpg_system)
   *
   * @param[out] copy_data Copy data in which the interior solution, the
   * squared norm of the DPG residual and the dof indices of the cell are
   * stored.
   */
  void
  reconstruct_local_interior_solution(
    const typename DoFHandler<dim>::active_cell_iterator &cell,
    TimeHarmonicMaxwellScratchData<dim>                  &scratch_data,
    DPGCopyData                                          &copy_data);

  /**
   * @brief WorkStream copier of the interior reconstruction.
   *
   * It adds the interior solution of a cell, computed by
   * `reconstruct_local_interior_solution`, in the global vector
   * `locally_owned_solution_interior`. This is done with the dof indices of the
   * cell stored in the copy data, which is equivalent to
   * cell->distribute_local_to_global(local_vector, global_vector), since the
   * copier does not have access to the cell. If the DPG error estimator is
   * activated, it also stores the error indicator of the cell in
   * `local_estimated_error_per_cell` and adds its squared norm to
   * `squared_residual_L2_norm`.
   *
   * @param[in] copy_data Copy data containing the interior solution, the
   * squared norm of the DPG residual and the dof indices of the cell.
   */
  void
  copy_local_interior_solution_to_global(const DPGCopyData &copy_data);

  /**
   * @brief This helper function helps to compute the memory consumption of different
   * objects on each rank and print it out.
   *
   * It is useful to debug memory issues and understand the memory distribution
   * across ranks.
   *
   * @param pcout The output stream to print the memory consumption information.
   * @param str The name of the object for which the memory consumption is being printed. This is used for clarity in the output.
   * @param n_rank The total number of ranks in the MPI communicator.
   * @param memory_object The object containing the memory information to be printed.
   */
  void inline print_memory_consumption(const dealii::ConditionalOStream &pcout,
                                       const std::string                &str,
                                       const unsigned int                n_rank,
                                       const std::vector<double> &memory_object)
  {
    announce_string(pcout, "Memory consumption of " + str + " (GB) :");
    for (unsigned int i = 0; i < n_rank; ++i)
      {
        pcout << "   Rank " << i << " : " << memory_object[i] << std::endl;
      }
  }

  /**
   * @brief Print memory usage diagnostics after the THM setup.
   * @note The sparsity pattern is passed in because it is a local variable in
   * setup_dofs and is not stored as a class member.
   */
  void
  print_THM_setup_memory(
    const TrilinosWrappers::SparsityPattern &sparsity_pattern);

  /**
   * @brief Compute the electromagnetic scaling factor used to non-dimensionalize the time-harmonic Maxwell system from the type of scaling required from the user.
   *
   * This is factor will be based on the electric field and obtained :
   * - directly from parameters (if ElectromagneticScalingType::electric_field);
   * - by converting the magnetic field also obtained from parameters (if
   * ElectromagneticScalingType::magnetic_field);
   * - or by taking the maximum of all the electric field intensity across all
   * inlets in the problem, calculated from each inlet's input power (if
   * ElectromagneticScalingType::power). The scaling factor will be stored in
   * the class attribute electromagnetic_scaling.
   *
   * @param[in] physical_properties_manager The object that manages the physical
   * properties of the problem and provides them at any given position of the
   * domain.
   */
  void
  compute_electromagnetic_scaling(
    const PhysicalPropertiesManager &physical_properties_manager);

  /**
   * @brief Scale the solution components by the electromagnetic scaling factor to recover the physical values of the solution after solving the non-dimensionalized system.
   *
   * This function is called at the end of the solve_linear_system method after
   * reconstructing the interior solution from the skeleton solution.
   * @param[in] dof_handler The degree of freedom handler for the mesh
   * associated with the solution.
   * @param[in,out] solution The solution vector to be scaled.
   */
  void
  scale_solution_components(const DoFHandler<dim> &dof_handler,
                            GlobalVectorType      &solution);

  /**
   * @brief Compute the electromagnetic powers (net power through each
   * boundary, incident, outgoing and cross powers on the Robin boundaries, and
   * power absorbed in each material).
   */
  void
  compute_power_balance();

  /**
   * @brief Add the electromagnetic powers to the electromagnetic power table
   * and write this table in the electromagnetic power output file.
   *
   * @param[in] boundary_powers Power through each boundary id.
   *
   * @param[in] absorbed_powers Power absorbed in each material.
   */
  void
  write_electromagnetic_power_table(
    const std::map<types::boundary_id, BoundaryPowerType> &boundary_powers,
    const std::vector<double>                             &absorbed_powers);

  /**
   * @brief Print in the terminal a summary of the powers through the
   * boundaries, of the powers absorbed in the materials and of the power
   * balance.
   *
   * @param[in] boundary_powers Power through each boundary id.
   *
   * @param[in] absorbed_powers Power absorbed in each material.
   */
  void
  print_electromagnetic_power_summary(
    const std::map<types::boundary_id, BoundaryPowerType> &boundary_powers,
    const std::vector<double> &absorbed_powers) const;

  /**
   * Pointer to the multiphysics interface that manages the coupling
   * between the different physics solvers.
   */
  MultiphysicsInterface<dim> *multiphysics;

  /**
   * Store information related to the computing time such as CPU times or
   * wall time.
   */
  TimerOutput computing_timer;

  /**
   * Contain the simulation parameter file information.
   */
  const SimulationParameters<dim> &simulation_parameters;


  /**
   * Collection of cells that cover the domain on which one wants to
   * solve a partial differential equation.
   */
  std::shared_ptr<parallel::DistributedTriangulationBase<dim>> triangulation;

  /**
   * Responsible for the control of steady-state and transient
   * simulations. Contains all the information related to time stepping and the
   * stopping criteria. See simulation_control abstract class for more
   * information.
   */
  std::shared_ptr<SimulationControl> simulation_control;

  /**
   * Given a triangulation and a description of a finite element, this
   * class enumerates degrees of freedom on all vertices, edges, faces, and
   * cells of the triangulation of the trial space for the interior dofs. NB:
   * Since it is based on DG elements, there are no dofs on vertices, edges or
   * faces.
   */
  std::shared_ptr<DoFHandler<dim>> dof_handler_trial_interior;

  /**
   * Given a triangulation and a description of a finite element, this
   * class enumerates degrees of freedom on all vertices, edges, faces, and
   * cells of the triangulation of the trial space for the skeleton dofs. NB:
   * This DoFHandler is based on global FE spaces with frozen interior dofs, so
   * the dofs effectively live only on faces, edges and vertices.
   */
  std::shared_ptr<DoFHandler<dim>> dof_handler_trial_skeleton;

  /**
   * Given a triangulation and a description of a finite element, this
   * class enumerates degrees of freedom on all vertices, edges, faces, and
   * cells of the triangulation of the test space dofs. NB: in DPG, the
   * test space is not split into interior and skeleton dofs in opposition to
   * the trial space and therefore manages vertices, edges, faces and cells
   * dofs.
   */
  std::shared_ptr<DoFHandler<dim>> dof_handler_test;

  /**
   * The base class for finite elements. This class will manage everything
   * related to the shape functions of the trial interior space.
   */
  std::shared_ptr<FiniteElement<dim>> fe_trial_interior;

  /**
   * The base class for finite elements. This class will manage everything
   * related to the shape functions of the trial skeleton space.
   */
  std::shared_ptr<FiniteElement<dim>> fe_trial_skeleton;

  /**
   * The base class for finite elements. This class will manage everything
   * related to the shape functions of the test space.
   */
  std::shared_ptr<FiniteElement<dim>> fe_test;

  /**
   * Preconditioner for the linear solver. At the present moment, this is an
   * identity preconditioner.
   */
  std::shared_ptr<TrilinosWrappers::PreconditionIdentity> preconditioner;

  /**
   * Cell assemblers of the local DPG system.
   */
  std::vector<std::shared_ptr<TimeHarmonicMaxwellAssemblerBase<dim>>>
    assemblers;

  /**
   * Face assemblers of the local DPG system.
   */
  std::vector<std::shared_ptr<TimeHarmonicMaxwellFaceAssemblerBase<dim>>>
    face_assemblers;

  /**
   * Store some convergence data, such as residuals of the cg-method,
   * or some evaluated <i>L<sup>2</sup></i>-errors of discrete solutions.
   * Evaluate convergence rates or orders.
   */
  ConvergenceTable error_table;

  /**
   * Store the electromagnetic powers computed after each solve of the
   * time-harmonic Maxwell equations.
   */
  TableHandler electromagnetic_power_table;

  /**
   * Transformation which maps point in the reference cell to
   * points in the actual grid cell.
   */
  std::shared_ptr<Mapping<dim>> mapping;

  /**
   * Approximate an integral over a cell by evaluating the integrand at specific
   * points and summing the point values with specific weights.
   */
  std::shared_ptr<Quadrature<dim>> cell_quadrature;

  /**
   * Approximate an integral over a cell's face by evaluating the integrand at
   * specific points and summing the point values with specific weights.
   */
  std::shared_ptr<Quadrature<dim - 1>> face_quadrature;

  /**
   * IndexSet of the owned degrees of freedom for the interior trial space.
   */
  IndexSet locally_owned_dofs_trial_interior;

  /**
   * IndexSet of the relevant degrees of freedom for the interior trial space.
   */
  IndexSet locally_relevant_dofs_trial_interior;

  /**
   * IndexSet of the owned degrees of freedom for the skeleton trial space.
   */
  IndexSet locally_owned_dofs_trial_skeleton;

  /**
   * IndexSet of the relevant degrees of freedom for the skeleton trial space.
   */
  IndexSet locally_relevant_dofs_trial_skeleton;

  /**
   * The system matrix.
   */
  TrilinosWrappers::SparseMatrix system_matrix;

  /**
   * A vector containing all the values of the solution in the interior trial
   * space.
   */
  std::shared_ptr<GlobalVectorType> present_solution;

  /**
   * A vector containing all the values of the solution on the skeleton for the
   * trial space.
   */
  std::shared_ptr<GlobalVectorType> present_solution_skeleton;

  /**
   * A vector containing the values of the dpg error estimator for each cell of
   * the triangulation. This is used for mesh adaptation based on the DPG error
   * estimator.
   */
  Vector<float> local_estimated_error_per_cell;

  /**
   * Non-ghosted vector in which the interior solution is assembled cell by
   * cell during the reconstruction. It is needed because `present_solution` is
   * a ghosted vector, which can only be read. It is a class member so the
   * WorkStream copier can access it, but it is only allocated during
   * reconstruct_interior_solution() to avoid keeping it in memory between the
   * solves.
   */
  GlobalVectorType locally_owned_solution_interior;

  /**
   * Squared L2 norm of the DPG residual, accumulated over the locally owned
   * cells during the reconstruction when the dpg error estimator is activated.
   */
  double squared_residual_L2_norm;

  /**
   * The right hand side vector.
   */
  GlobalVectorType system_rhs;

  /**
   * A vector containing the initial guess `x_0` for the iterative solver when
   * solving for \f$ Ax = b \f$.
   */
  GlobalVectorType initial_guess_iterative_solver;

  /**
   * Store the nonzero constraints that arise from several sources such
   * as boundary conditions and hanging nodes in the mesh. See the deal.II
   * documentation on constraints on degrees of freedom for more information.
   * The zero constraints are not used in this solver as it solve a linear
   * system.
   */
  AffineConstraints<double> nonzero_constraints;

  /**
   * SolutionTransfer<dim, GlobalVectorType>> is
   * used to implement the transfer of a discrete FE function
   * (e.g. a solution vector) from one mesh to another. This Deal.ii class is
   * used for mesh_refinement and simulation restarts. This transfer the
   * interior solution.
   */
  std::shared_ptr<SolutionTransfer<dim, GlobalVectorType>> solution_transfer;

  /**
   * Extractor for the real part of the electric field vector.
   */
  const FEValuesExtractors::Vector extractor_E_real;

  /**
   * Extractor for the imaginary part of the electric field vector.
   */
  const FEValuesExtractors::Vector extractor_E_imag;

  /**
   * Extractor for the real part of the magnetic field vector.
   */
  const FEValuesExtractors::Vector extractor_H_real;

  /**
   * Extractor for the imaginary part of the magnetic field vector.
   */
  const FEValuesExtractors::Vector extractor_H_imag;

  /**
   * The time-harmonic Maxwell DPG system of equation is solved in dimensionless
   * form. However, to be able to recover the physical solution, the physical
   * amplitude of the electromagnetic fields needs to be calculated from the
   * input power provided and the associated scaling factor is the maximum of
   * those field amplitudes across all the inlets in the problem. This way, the
   * electromagnetic fields remain with an amplitude of order 1 (for the inlet
   * with the highest input power) or less (for the other inlets) in the
   * dimensionless system.
   *
   */
  double electromagnetic_scaling;

  /**
   * Electric amplitudes of all the waveguide ports relative to the maximum
   * amplitude of all the ports. The electric amplitude of a port is
   * \f$ \sqrt{P_\mathrm{input} Z_0/P_\mathrm{port}} \f$ and is always computed
   * in dimensional units, where \f$P_\mathrm{input}\f$ is the input power
   * provided by the user for a given waveguide port and \f$P_\mathrm{port}\f$
   * is the power computed from integrating the Poynting vector of the
   * electromagnetic fields at the inlet associated with the waveguide port
   * condition.
   */
  std::vector<double> waveguide_ports_relative_amplitudes;


  /**
   * A boolean variable that indicates whether the time-harmonic Maxwell solver
   * needs to define temperature-dependent variables and store the temperature
   * solution from the last solve.
   */
  bool needs_temperature;

  /**
   * A boolean variable that indicates whether the time-harmonic Maxwell solver
   * needs to evaluate the void fraction field, i.e., if the electromagnetic
   * properties of at least one effective medium depend on the void fraction.
   */
  bool needs_void_fraction;

  /**
   * A boolean variable that indicates whether the time-harmonic Maxwell solver
   * needs to compute the value of the DPG error estimator.
   */
  bool needs_dpg_error_estimator;

  /**
   * A vector containing all the values of the temperature solution when the
   * last solve of the time-harmonic Maxwell system was performed. This is used
   * to determine the physical properties of the materials in the domain when
   * they are temperature-dependent.
   */
  GlobalVectorType temperature_last_solved_solution;


  /**
   * SolutionTransfer<dim, GlobalVectorType>> is
   * used to implement the transfer of a discrete FE function
   * (e.g. a solution vector) from one mesh to another. This Deal.ii class is
   * used for mesh_refinement and simulation restarts. The temperature field
   * last solved needs its own solution transfer since it does not have the same
   * dof handler than the time-harmonic Maxwell physics.
   */
  std::shared_ptr<SolutionTransfer<dim, GlobalVectorType>>
    temperature_last_solved_solution_transfer;

  /**
   * A vector containing all the values of the void fraction when the last
   * solve of the time-harmonic Maxwell system was performed. This is used to
   * determine the effective electromagnetic properties of the last solve when
   * they depend on the void fraction.
   */
  GlobalVectorType void_fraction_last_solved_solution;

  /**
   * Solution transfer of the void fraction of the last solve, used for
   * simulation restarts. The void fraction needs its own solution transfer
   * since it does not have the same dof handler as the time-harmonic Maxwell
   * physics.
   */
  std::shared_ptr<SolutionTransfer<dim, GlobalVectorType>>
    void_fraction_last_solved_solution_transfer;


  /**
   * Physics that provides the temperature used by the electromagnetic
   * properties: the heat transfer solution when the heat equation is solved,
   * otherwise the projected particle temperature of CFD-DEM. It is initialized
   * to an invalid value and keeps it if the temperature physics is not used in
   * the simulation.
   */
  PhysicsID temperature_physics_id =
    static_cast<PhysicsID>(numbers::invalid_unsigned_int);
};



#endif
