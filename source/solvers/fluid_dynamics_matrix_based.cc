// SPDX-FileCopyrightText: Copyright (c) 2019-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/checkpoint_control.h>
#include <core/grids.h>
#include <core/multiphysics.h>
#include <core/time_integration_utilities.h>
#include <core/utilities.h>

#include <solvers/fluid_dynamics_matrix_based.h>
#include <solvers/isothermal_compressible_navier_stokes_assembler.h>
#include <solvers/isothermal_compressible_navier_stokes_cls_assembler.h>
#include <solvers/navier_stokes_cahn_hilliard_assemblers.h>
#include <solvers/navier_stokes_cls_assemblers.h>

#include <deal.II/base/exceptions.h>
#include <deal.II/base/work_stream.h>

#include <deal.II/dofs/dof_renumbering.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/grid/grid_tools.h>

#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/solver_bicgstab.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/solver_control.h>
#include <deal.II/lac/solver_gmres.h>
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_ilu.h>

#include <deal.II/numerics/vector_tools.h>

#include <cmath>
#include <exception>


// Constructor for class FluidDynamicsMatrixBased
template <int dim>
FluidDynamicsMatrixBased<dim>::FluidDynamicsMatrixBased(
  SimulationParameters<dim>     &p_nsparam,
  const FluidDynamicsFormulation fluid_dynamics_formulation)
  : NavierStokesBase<dim, GlobalVectorType, IndexSet>(
      p_nsparam,
      fluid_dynamics_formulation)
{
  initial_preconditioner_fill_level =
    ((this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
        .preconditioner == Parameters::LinearSolver::PreconditionerType::amg) ?
       this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
         .amg_precond_ilu_fill :
       this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
         .ilu_precond_fill);

  // The dynamic RBVMS velocity subscale stores the history of the fine-scale
  // velocity at the quadrature points of the cells. This history is advanced
  // with BDF schemes only. It is written to the checkpoint files and
  // transferred when the mesh is adapted, which requires the tensor-product
  // quadrature of hypercube cells. For steady simulations, the dynamic and
  // quasi-static subscales coincide.
  if (this->simulation_parameters.stabilization.velocity_subscale ==
      Parameters::Stabilization::VelocitySubscale::dynamic)
    {
      using Method = Parameters::SimulationControl::TimeSteppingMethod;
      const Method method =
        this->simulation_parameters.simulation_control.method;

      AssertThrow(
        !this->simulation_parameters.stabilization.use_default_stabilization &&
          this->simulation_parameters.stabilization.stabilization ==
            Parameters::Stabilization::NavierStokesStabilization::rbvms,
        ExcMessage(
          "The dynamic velocity subscale is only available with the rbvms stabilization. Set 'use default stabilization = false' and 'stabilization = rbvms' in the stabilization subsection."));
      AssertThrow(
        fluid_dynamics_formulation == FluidDynamicsFormulation::standard,
        ExcMessage(
          "The dynamic velocity subscale is not available for the volume-averaged Navier-Stokes equations."));
      AssertThrow(
        method == Method::steady || method == Method::steady_bdf ||
          method == Method::bdf1 || method == Method::bdf2 ||
          method == Method::bdf3,
        ExcMessage(
          "The dynamic velocity subscale is only available with the steady and BDF time-stepping methods."));
      AssertThrow(
        !this->simulation_parameters.mesh.simplex,
        ExcMessage(
          "The dynamic velocity subscale is not available for simplex meshes."));
    }

  this->fine_scale_velocity_history =
    std::make_shared<FineScaleVelocityHistory<dim>>();
}

template <int dim>
FluidDynamicsMatrixBased<dim>::~FluidDynamicsMatrixBased()
{
  this->dof_handler->clear();
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::setup_dofs_fd()
{
  TimerOutput::Scope t(this->computing_timer, "Setup DOFs");

  // Clear the preconditioner before the matrix they are associated with is
  // cleared
  amg_preconditioner.reset();
  ilu_preconditioner.reset();
  current_preconditioner_fill_level = initial_preconditioner_fill_level;


  // Now reset system matrix
  system_matrix.clear();

  this->dof_handler->distribute_dofs(*this->fe);
  DoFRenumbering::Cuthill_McKee(*this->dof_handler);

  this->locally_owned_dofs = this->dof_handler->locally_owned_dofs();
  this->locally_relevant_dofs =
    DoFTools::extract_locally_relevant_dofs(*this->dof_handler);

  // If enabled, rotate rotor mapping
  this->rotate_rotor_mapping(false);

  // Non Zero constraints
  this->define_non_zero_constraints();

  // Zero constraints
  this->define_zero_constraints();

  // If enabled, fix pressure constant
  this->define_pressure_constraints();

  // If enabled, create mortar operators
  this->reinit_mortar_operators();

  // Operations on the following vectors (addition, multiplication, etc.) can
  // only be done if these are reinitialized WITHOUT locally_relevant_dofs (i.e.
  // without ghost DoFs). This is why most of them are reinitialized both with
  // and without locally_relevant_dofs.
  this->present_solution->reinit(this->locally_owned_dofs,
                                 this->locally_relevant_dofs,
                                 this->mpi_communicator);
  this->local_evaluation_point.reinit(this->locally_owned_dofs,
                                      this->mpi_communicator);
  this->evaluation_point.reinit(this->locally_owned_dofs,
                                this->locally_relevant_dofs,
                                this->mpi_communicator);

  // Initialize vector of previous solutions
  for (auto &solution : *this->previous_solutions)
    {
      solution.reinit(this->locally_owned_dofs,
                      this->locally_relevant_dofs,
                      this->mpi_communicator);
    }

  if (this->simulation_control->is_sdirk())
    {
      // Reinitialize vectors used for the SDIRK methods
      this->sdirk_vectors.sum_bi_ki.reinit(this->locally_owned_dofs,
                                           this->locally_relevant_dofs,
                                           this->mpi_communicator);
      this->sdirk_vectors.local_sum_bi_ki.reinit(this->locally_owned_dofs,
                                                 this->mpi_communicator);
      this->sdirk_vectors.sum_over_previous_stages.reinit(
        this->locally_owned_dofs,
        this->locally_relevant_dofs,
        this->mpi_communicator);
      this->sdirk_vectors.local_sum_over_previous_stages.reinit(
        this->locally_owned_dofs, this->mpi_communicator);
      this->sdirk_vectors.locally_owned_for_calculation.reinit(
        this->locally_owned_dofs, this->mpi_communicator);

      for (auto &solution : this->sdirk_vectors.previous_k_j_solutions)
        {
          solution.reinit(this->locally_owned_dofs,
                          this->locally_relevant_dofs,
                          this->mpi_communicator);
        }
    }

  this->newton_update.reinit(this->locally_owned_dofs, this->mpi_communicator);
  this->system_rhs.reinit(this->locally_owned_dofs, this->mpi_communicator);


  auto                  &nonzero_constraints = this->get_nonzero_constraints();
  DynamicSparsityPattern dsp(this->locally_relevant_dofs);
  DoFTools::make_sparsity_pattern(*this->dof_handler,
                                  dsp,
                                  nonzero_constraints,
                                  false);

  // Add sparsity pattern entries
  if (this->simulation_parameters.mortar_parameters.enable)
    this->mortar_coupling_operator->add_sparsity_pattern_entries(dsp);

  SparsityTools::distribute_sparsity_pattern(
    dsp,
    this->dof_handler->locally_owned_dofs(),
    this->mpi_communicator,
    this->locally_relevant_dofs);

  system_matrix.reinit(this->locally_owned_dofs,
                       this->locally_owned_dofs,
                       dsp,
                       this->mpi_communicator);

  if (this->simulation_parameters.post_processing
        .calculate_average_velocities ||
      this->simulation_parameters.initial_condition->type ==
        Parameters::FluidDynamicsInitialConditionType::average_velocity_profile)
    {
      this->average_velocities->initialize_vectors(this->locally_owned_dofs,
                                                   this->locally_relevant_dofs,
                                                   this->mpi_communicator);
    }

  double global_volume =
    GridTools::volume(*this->triangulation, *this->get_mapping());

  this->pcout << "   Number of active cells:       "
              << this->triangulation->n_global_active_cells() << std::endl
              << "   Number of degrees of freedom: "
              << this->dof_handler->n_dofs() << std::endl;
  this->pcout << "   Volume of triangulation:      " << global_volume
              << std::endl;


  // Provide the fluid dynamics dof_handler and present solution to the
  // multiphysics interface
  this->multiphysics->set_dof_handler(PhysicsID::fluid_dynamics,
                                      this->dof_handler);
  this->multiphysics->set_mapping(PhysicsID::fluid_dynamics, this->mapping);
  this->multiphysics->set_solution(PhysicsID::fluid_dynamics,
                                   this->present_solution);
  this->multiphysics->set_previous_solutions(PhysicsID::fluid_dynamics,
                                             this->previous_solutions);

  // History of the fine-scale velocity of the dynamic RBVMS velocity subscale,
  // which starts from zero. Only a transient simulation with the dynamic
  // subscale needs it. In a steady simulation, the memory would always be
  // zero.
  const bool is_dynamic_subscale =
    this->simulation_parameters.stabilization.velocity_subscale ==
    Parameters::Stabilization::VelocitySubscale::dynamic;
  this->fine_scale_velocity_history->reinit(
    *this->triangulation,
    is_dynamic_subscale ?
      number_of_previous_solutions(
        this->simulation_parameters.simulation_control.method) :
      0,
    this->cell_quadrature->size());
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::update_mortar_configuration()
{
  if (!this->simulation_parameters.mortar_parameters.enable)
    return;

  TimerOutput::Scope t(this->computing_timer, "Update mortar configuration");

  // We need to update the mortar operator/evaluator, as well as the sparsity
  // pattern, at every iteration. Since this is already done within
  // setup_dofs(), which is called in refine_mesh(), here we make sure that,
  // when there is no mesh refinement, the mortar information is still updated
  if (this->simulation_control->is_at_start() ||
      !this->simulation_control->is_refinement_step(
        this->simulation_parameters.mesh_adaptation) ||
      this->simulation_parameters.mesh_adaptation.type ==
        Parameters::MeshAdaptation::Type::none)
    {
      // Clear the preconditioner before the matrix they are associated with is
      // cleared
      amg_preconditioner.reset();
      ilu_preconditioner.reset();
      current_preconditioner_fill_level = initial_preconditioner_fill_level;

      // Now reset system matrix
      system_matrix.clear();

      // Rotate mapping
      this->rotate_rotor_mapping(false);

      // Non Zero constraints
      this->define_non_zero_constraints();

      // Zero constraints
      this->define_zero_constraints();

      // If enabled, fix pressure constant
      this->define_pressure_constraints();

      // Create mortar manager, operator, and evaluator
      this->reinit_mortar_operators();

      // Create dynamic sparsity pattern
      DynamicSparsityPattern dsp(this->locally_relevant_dofs);
      DoFTools::make_sparsity_pattern(*this->dof_handler,
                                      dsp,
                                      this->get_nonzero_constraints(),
                                      false);

      // Add mortar sparsity pattern entries
      this->mortar_coupling_operator->add_sparsity_pattern_entries(dsp);

      SparsityTools::distribute_sparsity_pattern(
        dsp,
        this->dof_handler->locally_owned_dofs(),
        this->mpi_communicator,
        this->locally_relevant_dofs);

      system_matrix.reinit(this->locally_owned_dofs,
                           this->locally_owned_dofs,
                           dsp,
                           this->mpi_communicator);
    }
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::update_multiphysics_time_average_solution()
{
  if (this->simulation_parameters.post_processing
        .calculate_average_velocities ||
      this->simulation_parameters.initial_condition->type ==
        Parameters::FluidDynamicsInitialConditionType::average_velocity_profile)
    {
      this->multiphysics->set_time_average_solution(
        PhysicsID::fluid_dynamics,
        this->average_velocities->get_average_velocities());
    }
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::define_dynamic_zero_constraints()
{
  if (!this->simulation_parameters.constrain_solid_domain.enable)
    return;

  this->dynamic_zero_constraints.clear();
  this->dynamic_zero_constraints.reinit(this->locally_owned_dofs,
                                        this->locally_relevant_dofs);

  DoFTools::make_hanging_node_constraints(*this->dof_handler,
                                          this->dynamic_zero_constraints);

  const DoFHandler<dim> &dof_handler_ht =
    this->multiphysics->get_dof_handler(PhysicsID::heat_transfer);

  if (!this->simulation_parameters.multiphysics.CLS)
    this->constrain_stasis_with_temperature(&dof_handler_ht);
  else
    {
      const DoFHandler<dim> &dof_handler_cls =
        this->multiphysics->get_dof_handler(PhysicsID::CLS);
      this->constrain_stasis_with_temperature_cls(&dof_handler_cls,
                                                  &dof_handler_ht);
    }

  this->dynamic_zero_constraints.merge(
    this->zero_constraints,
    AffineConstraints<double>::MergeConflictBehavior::right_object_wins);

  this->dynamic_zero_constraints.close();

  // Clear sets for next time step
  for (StasisConstraintWithTemperature &stasis_constraint_struct :
       this->stasis_constraint_structs)
    {
      stasis_constraint_struct.dofs_are_in_solid.clear();
      stasis_constraint_struct.dofs_are_connected_to_fluid.clear();
    }
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::define_pressure_constraints()
{
  if (!this->simulation_parameters.boundary_conditions.fix_pressure_constant)
    return;

  // Create auxiliary constraints object to store pressure constraint, since at
  // this point both zero_constraints and nonzero_constraints objects have been
  // closed
  AffineConstraints<double> constraints_extended;
  constraints_extended.reinit(this->dof_handler->locally_owned_dofs(),
                              this->locally_relevant_dofs);

  types::global_dof_index min_index = numbers::invalid_unsigned_int;

  std::vector<types::global_dof_index> dof_indices;

  // Loop over the cells to identify the min index
  for (const auto &cell : this->dof_handler->active_cell_iterators())
    {
      if (cell->is_locally_owned())
        {
          const auto &fe = cell->get_fe();

          dof_indices.resize(fe.n_dofs_per_cell());
          cell->get_dof_indices(dof_indices);

          for (unsigned int i = 0; i < dof_indices.size(); ++i)
            if (fe.system_to_component_index(i).first == dim)
              min_index = std::min(min_index, dof_indices[i]);
        }
    }

  // Necessary to find the min across all cores.
  min_index =
    Utilities::MPI::min(min_index, this->dof_handler->get_mpi_communicator());

  if (this->locally_relevant_dofs.is_element(min_index))
    constraints_extended.add_line(min_index);

  // Merge auxiliary constraints object with existent constraints
  this->nonzero_constraints.merge(
    constraints_extended,
    AffineConstraints<double>::MergeConflictBehavior::no_conflicts_allowed,
    true);
  this->zero_constraints.merge(
    constraints_extended,
    AffineConstraints<double>::MergeConflictBehavior::no_conflicts_allowed,
    true);
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::setup_assemblers()
{
  // The SDIRK time integration is only implemented for the single-phase
  // Navier-Stokes equations with a constant density.
  if (this->simulation_control->is_sdirk())
    {
      AssertThrow(!this->simulation_parameters.multiphysics.CLS &&
                    !this->simulation_parameters.multiphysics.cahn_hilliard,
                  ExcMessage("SDIRK time-stepping methods are not supported "
                             "for multiphase flows (CLS or Cahn-Hilliard). "
                             "Use a BDF method instead."));
      AssertThrow(this->simulation_parameters.physical_properties_manager
                    .density_is_constant(),
                  ExcMessage("SDIRK time-stepping methods are not supported "
                             "for flows with a variable density. Use a BDF "
                             "method instead."));
    }

  // The multiphase (CLS and Cahn-Hilliard) core assemblers below implement
  // their own stabilization and would otherwise silently replace the RBVMS
  // stabilization.
  AssertThrow(
    this->simulation_parameters.stabilization.use_default_stabilization ||
      this->simulation_parameters.stabilization.stabilization !=
        Parameters::Stabilization::NavierStokesStabilization::rbvms ||
      (!this->simulation_parameters.multiphysics.CLS &&
       !this->simulation_parameters.multiphysics.cahn_hilliard),
    ExcMessage("The rbvms stabilization is not supported for multiphase flows "
               "with the conservative level set (CLS) or the Cahn-Hilliard "
               "equations. Use the pspg_supg or gls stabilization, or set "
               "'use default stabilization = true' in the stabilization "
               "subsection."));

  this->assemblers.clear();

  if (this->check_existance_of_bc(
        BoundaryConditions::FluidDynamicsBoundaryType::function_weak))
    {
      this->assemblers.emplace_back(
        std::make_shared<WeakDirichletBoundaryCondition<dim>>(
          this->simulation_control,
          this->simulation_parameters.boundary_conditions));
    }
  if (this->check_existance_of_bc(
        BoundaryConditions::FluidDynamicsBoundaryType::partial_slip))
    {
      this->assemblers.emplace_back(
        std::make_shared<PartialSlipDirichletBoundaryCondition<dim>>(
          this->simulation_control,
          this->simulation_parameters.boundary_conditions));
    }
  if (this->check_existance_of_bc(
        BoundaryConditions::FluidDynamicsBoundaryType::outlet))
    {
      this->assemblers.emplace_back(
        std::make_shared<OutletBoundaryCondition<dim>>(
          this->simulation_control,
          this->simulation_parameters.boundary_conditions));
    }
  if (this->check_existance_of_bc(
        BoundaryConditions::FluidDynamicsBoundaryType::pressure))
    {
      this->assemblers.emplace_back(
        std::make_shared<PressureBoundaryCondition<dim>>(
          this->simulation_control,
          this->simulation_parameters.boundary_conditions));
    }

  if (this->check_existance_of_bc(
        BoundaryConditions::FluidDynamicsBoundaryType::neumann_traction))
    {
      this->assemblers.emplace_back(
        std::make_shared<NeumannTractionBoundaryCondition<dim>>(
          this->simulation_control,
          this->simulation_parameters.boundary_conditions));
    }


  // Thermal buoyancy force
  if (this->simulation_parameters.multiphysics.thermal_buoyancy_force)
    {
      if (this->simulation_parameters.multiphysics.CLS)
        {
          // CLS formulation includes density explicitly in the momentum
          // equation
          this->assemblers.emplace_back(
            std::make_shared<ThermalBuoyancyAssemblyCLS<dim>>(
              this->simulation_control,
              this->simulation_parameters.physical_properties_manager
                .get_reference_temperature()));
        }
      else
        {
          this->assemblers.emplace_back(
            std::make_shared<ThermalBuoyancyAssembly<dim>>(
              this->simulation_control,
              this->simulation_parameters.physical_properties_manager
                .get_reference_temperature()));
        }
    }

  if (this->simulation_parameters.multiphysics.cahn_hilliard)
    {
      // Time-stepping schemes
      if (time_stepping_is_bdf(this->simulation_control->get_assembly_method()))
        {
          this->assemblers.emplace_back(
            std::make_shared<GLSNavierStokesCahnHilliardAssemblerBDF<dim>>(
              this->simulation_control));
        }

      AssertThrow(
        this->simulation_parameters.velocity_sources.permeability_model ==
          Parameters::VelocitySource::PermeabilityModel::none,
        PhaseChangePermeabilityModelDoesNotSupportCHN());

      this->assemblers.emplace_back(
        std::make_shared<GLSNavierStokesCahnHilliardAssemblerCore<dim>>(
          this->simulation_control, this->simulation_parameters));
    }

  if (this->simulation_parameters.multiphysics.CLS)
    {
      // Time-stepping schemes
      if (time_stepping_is_bdf(
            this->simulation_control->get_assembly_method()) &&
          this->simulation_parameters.physical_properties_manager
            .density_is_constant())
        {
          this->assemblers.emplace_back(
            std::make_shared<GLSNavierStokesCLSAssemblerBDF<dim>>(
              this->simulation_control));
        }
      else if (time_stepping_is_bdf(
                 this->simulation_control->get_assembly_method()))
        {
          this->assemblers.emplace_back(
            std::make_shared<
              GLSIsothermalCompressibleNavierStokesCLSAssemblerBDF<dim>>(
              this->simulation_control));
        }

      // Surface tension force (STF)
      if (this->simulation_parameters.multiphysics.cls_parameters
            .surface_tension_force.enable)
        {
          if (this->simulation_parameters.multiphysics.cls_parameters
                .surface_tension_force.enable_marangoni_effect)
            this->assemblers.emplace_back(
              std::make_shared<GLSNavierStokesCLSAssemblerMarangoni<dim>>(
                this->simulation_control,
                this->simulation_parameters.multiphysics.cls_parameters
                  .surface_tension_force));
          else
            {
              this->assemblers.emplace_back(
                std::make_shared<GLSNavierStokesCLSAssemblerSTF<dim>>(
                  this->simulation_control, this->simulation_parameters));
            }
        }

      // Recoil pressure
      if (this->simulation_parameters.evaporation.enable_recoil_pressure)
        {
          this->assemblers.emplace_back(
            std::make_shared<NavierStokesCLSAssemblerEvaporation<dim>>(
              this->simulation_control,
              this->simulation_parameters.evaporation));
        }

      // Darcy force for phase change simulations
      if (this->simulation_parameters.velocity_sources.permeability_model ==
          Parameters::VelocitySource::PermeabilityModel::darcy_phase_change)
        {
          AssertThrow(this->simulation_parameters.multiphysics.heat_transfer,
                      PhaseChangePermeabilityModelRequiresTemperature());
          this->assemblers.emplace_back(
            std::make_shared<PhaseChangeDarcyCLSAssembler<dim>>(
              this->simulation_parameters.physical_properties_manager
                .get_phase_change_parameters_vector(),
              this->simulation_parameters.velocity_sources
                .enable_darcy_multiply_by_density));
        }
      // Carman-Kozeny force for phase change simulations
      else if (this->simulation_parameters.velocity_sources
                 .permeability_model ==
               Parameters::VelocitySource::PermeabilityModel::
                 carman_kozeny_phase_change)
        {
          AssertThrow(this->simulation_parameters.multiphysics.heat_transfer,
                      PhaseChangePermeabilityModelRequiresTemperature());
          this->assemblers.emplace_back(
            std::make_shared<PhaseChangeCarmanKozenyCLSAssembler<dim>>(
              this->simulation_parameters.velocity_sources
                .fluid_with_phase_change,
              this->simulation_parameters.velocity_sources
                .carman_kozeny_permeability_area,
              this->simulation_parameters.velocity_sources
                .carman_kozeny_tolerance,
              this->simulation_parameters.physical_properties_manager
                .get_phase_change_parameters_vector()));
        }

      if (this->simulation_parameters.physical_properties_manager
            .is_non_newtonian())
        {
          // Core assembler with Non newtonian viscosity
          this->assemblers.emplace_back(
            std::make_shared<GLSNavierStokesCLSAssemblerNonNewtonianCore<dim>>(
              this->simulation_control, this->simulation_parameters));
        }
      else if (!this->simulation_parameters.physical_properties_manager
                  .density_is_constant())
        {
          this->assemblers.emplace_back(
            std::make_shared<
              GLSIsothermalCompressibleNavierStokesCLSAssemblerCore<dim>>(
              this->simulation_control, this->simulation_parameters));
        }
      else
        {
          // Core assembler
          this->assemblers.emplace_back(
            std::make_shared<GLSNavierStokesCLSAssemblerCore<dim>>(
              this->simulation_control, this->simulation_parameters));
        }
    }

  if (!this->simulation_parameters.multiphysics.CLS &&
      !this->simulation_parameters.multiphysics.cahn_hilliard)
    {
      // Time-stepping schemes
      if (time_stepping_is_bdf(this->simulation_control->get_assembly_method()))
        {
          if (!this->simulation_parameters.physical_properties_manager
                 .density_is_constant())
            {
              this->assemblers.emplace_back(
                std::make_shared<
                  GLSIsothermalCompressibleNavierStokesAssemblerBDF<dim>>(
                  this->simulation_control));
            }
          else
            {
              this->assemblers.emplace_back(
                std::make_shared<GLSNavierStokesAssemblerBDF<dim>>(
                  this->simulation_control));
            }
        }

      // sdirk methods
      if (this->simulation_control->is_sdirk())
        {
          this->assemblers.emplace_back(
            std::make_shared<GLSNavierStokesAssemblerSDIRK<dim>>(
              this->simulation_control));
        }

      // Rotating frame sources term
      if (this->simulation_parameters.velocity_sources.rotating_frame_type ==
          Parameters::VelocitySource::RotatingFrameType::srf)
        {
          this->assemblers.emplace_back(
            std::make_shared<GLSNavierStokesAssemblerSRF<dim>>(
              this->simulation_parameters.velocity_sources));
        }

      // Darcy force for phase change simulations in single phase
      if (this->simulation_parameters.velocity_sources.permeability_model ==
          Parameters::VelocitySource::PermeabilityModel::darcy_phase_change)
        {
          AssertThrow(this->simulation_parameters.multiphysics.heat_transfer,
                      PhaseChangePermeabilityModelRequiresTemperature());
          AssertThrow(
            !this->simulation_parameters.velocity_sources
               .enable_darcy_multiply_by_density,
            SingleFluidPhaseChangeDarcyModelDoesNotSupportDensityMultiplication());

          this->assemblers.emplace_back(
            std::make_shared<PhaseChangeDarcyAssembly<dim>>(
              this->simulation_parameters.physical_properties_manager
                .get_physical_properties_parameters()
                .fluids[0]
                .phase_change_parameters));
        }
      // Carman-Kozeny force for phase change simulations in single phase
      else if (this->simulation_parameters.velocity_sources
                 .permeability_model ==
               Parameters::VelocitySource::PermeabilityModel::
                 carman_kozeny_phase_change)
        {
          AssertThrow(this->simulation_parameters.multiphysics.heat_transfer,
                      PhaseChangePermeabilityModelRequiresTemperature());
          this->assemblers.emplace_back(
            std::make_shared<PhaseChangeCarmanKozenyAssembler<dim>>(
              this->simulation_parameters.velocity_sources
                .carman_kozeny_permeability_area[0],
              this->simulation_parameters.velocity_sources
                .carman_kozeny_tolerance[0],
              this->simulation_parameters.physical_properties_manager
                .get_physical_properties_parameters()
                .fluids[0]
                .phase_change_parameters.T_liquidus,

              this->simulation_parameters.physical_properties_manager
                .get_physical_properties_parameters()
                .fluids[0]
                .phase_change_parameters.T_solidus));
        }

      // The RBVMS stabilization is only implemented for Newtonian flows. Check
      // it here since the non-Newtonian core below would otherwise silently
      // replace it.
      AssertThrow(
        this->simulation_parameters.stabilization.use_default_stabilization ||
          this->simulation_parameters.stabilization.stabilization !=
            Parameters::Stabilization::NavierStokesStabilization::rbvms ||
          !this->simulation_parameters.physical_properties_manager
             .is_non_newtonian(),
        ExcMessage(
          "The RBVMS stabilization is only supported for Newtonian flows."));

      if (this->simulation_parameters.physical_properties_manager
            .is_non_newtonian())
        {
          // Core assembler with Non newtonian viscosity
          this->assemblers.emplace_back(
            std::make_shared<GLSNavierStokesAssemblerNonNewtonianCore<dim>>(
              this->simulation_control));
        }
      else
        {
          // Core default assembler
          if ((this->simulation_parameters.stabilization
                 .use_default_stabilization == true) ||
              this->simulation_parameters.stabilization.stabilization ==
                Parameters::Stabilization::NavierStokesStabilization::pspg_supg)
            {
              if (!this->simulation_parameters.physical_properties_manager
                     .density_is_constant())
                {
                  this->assemblers.emplace_back(
                    std::make_shared<
                      GLSIsothermalCompressibleNavierStokesAssemblerCore<dim>>(
                      this->simulation_control));
                }
              else
                {
                  this->assemblers.emplace_back(
                    std::make_shared<PSPGSUPGNavierStokesAssemblerCore<dim>>(
                      this->simulation_control));
                }
            }
          else if (this->simulation_parameters.stabilization.stabilization ==
                   Parameters::Stabilization::NavierStokesStabilization::gls)
            {
              if (!this->simulation_parameters.physical_properties_manager
                     .density_is_constant())
                {
                  this->assemblers.emplace_back(
                    std::make_shared<
                      GLSIsothermalCompressibleNavierStokesAssemblerCore<dim>>(
                      this->simulation_control));
                }
              else
                {
                  this->assemblers.emplace_back(
                    std::make_shared<GLSNavierStokesAssemblerCore<dim>>(
                      this->simulation_control));
                }
            }
          else if (this->simulation_parameters.stabilization.stabilization ==
                   Parameters::Stabilization::NavierStokesStabilization::rbvms)
            {
              // The RBVMS stabilization is currently only implemented for
              // constant-density (incompressible) Newtonian flows, mirroring
              // the matrix-free implementation.
              AssertThrow(
                this->simulation_parameters.physical_properties_manager
                  .density_is_constant(),
                ExcMessage(
                  "The RBVMS stabilization is only supported for "
                  "constant-density (incompressible) Newtonian flows."));
              this->assemblers.emplace_back(
                std::make_shared<RBVMSNavierStokesAssemblerCore<dim>>(
                  this->simulation_control,
                  this->simulation_parameters.stabilization.velocity_subscale,
                  this->fine_scale_velocity_history));
            }
          else
            throw std::runtime_error(
              "Using the GLS solver with a stabilization other than the pspg_supg, gls or "
              "rbvms stabilization will lead to an unstable solver that is unable to converge");
        }
    }
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::assemble_system_matrix()
{
  TimerOutput::Scope t(this->computing_timer, "Assemble matrix");

  this->system_matrix = 0;
  setup_assemblers();

  auto scratch_data = NavierStokesScratchData<dim>(
    this->simulation_control,
    this->simulation_parameters.physical_properties_manager,
    *this->fe,
    *this->cell_quadrature,
    *this->get_mapping(),
    *this->face_quadrature);

  if (this->simulation_parameters.multiphysics.CLS)
    {
      const DoFHandler<dim> &dof_handler_cls =
        this->multiphysics->get_dof_handler(PhysicsID::CLS);
      scratch_data.enable_cls(
        dof_handler_cls.get_fe(),
        *this->cell_quadrature,
        *this->get_mapping(),
        this->simulation_parameters.multiphysics.cls_parameters.phase_filter);

      if (this->simulation_parameters.multiphysics.cls_parameters
            .surface_tension_force.enable)
        {
          const DoFHandler<dim>
            &projected_phase_indicator_gradient_dof_handler =
              this->multiphysics
                ->get_projected_phase_indicator_gradient_dof_handler();
          const DoFHandler<dim> &curvature_dof_handler =
            this->multiphysics->get_curvature_dof_handler();
          scratch_data.enable_projected_phase_indicator_gradient(
            projected_phase_indicator_gradient_dof_handler.get_fe(),
            *this->cell_quadrature,
            *this->get_mapping());
          scratch_data.enable_curvature(curvature_dof_handler.get_fe(),
                                        *this->cell_quadrature,
                                        *this->get_mapping());
        }
    }
  else if (this->simulation_parameters.multiphysics.cahn_hilliard)
    {
      const DoFHandler<dim> &dof_handler_cahn_hilliard =
        this->multiphysics->get_dof_handler(PhysicsID::cahn_hilliard);
      scratch_data.enable_cahn_hilliard(
        dof_handler_cahn_hilliard.get_fe(),
        *this->cell_quadrature,
        *this->get_mapping(),
        this->simulation_parameters.multiphysics.cahn_hilliard_parameters);
    }

  if (this->simulation_parameters.multiphysics.heat_transfer)
    {
      const DoFHandler<dim> &dof_handler_ht =
        this->multiphysics->get_dof_handler(PhysicsID::heat_transfer);
      scratch_data.enable_heat_transfer(dof_handler_ht.get_fe(),
                                        *this->cell_quadrature,
                                        *this->get_mapping());
    }

  if (this->simulation_parameters.mortar_parameters.enable)
    scratch_data.enable_mortar();

  WorkStream::run(
    this->dof_handler->begin_active(),
    this->dof_handler->end(),
    *this,
    &FluidDynamicsMatrixBased::assemble_local_system_matrix,
    &FluidDynamicsMatrixBased::copy_local_matrix_to_global_matrix,
    scratch_data,
    StabilizedMethodsTensorCopyData<dim>(this->fe->n_dofs_per_cell(),
                                         this->cell_quadrature->size()));

  // Add mortar entries
  if (this->simulation_parameters.mortar_parameters.enable)
    {
      this->computing_timer.enter_subsection("Assemble matrix (mortar)");
      this->mortar_coupling_operator->add_system_matrix_entries(
        this->system_matrix);
      this->computing_timer.leave_subsection("Assemble matrix (mortar)");
    }

  system_matrix.compress(VectorOperation::add);
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::assemble_local_system_matrix(
  const typename DoFHandler<dim>::active_cell_iterator &cell,
  NavierStokesScratchData<dim>                         &scratch_data,
  StabilizedMethodsTensorCopyData<dim>                 &copy_data)
{
  copy_data.cell_is_local = cell->is_locally_owned();
  if (!cell->is_locally_owned())
    return;

  scratch_data.reinit(
    cell,
    this->evaluation_point,
    *this->previous_solutions,
    this->sdirk_vectors.sum_over_previous_stages,
    this->forcing_function,
    this->flow_control.get_beta(),
    this->simulation_parameters.stabilization.pressure_scaling_factor);

  if (this->simulation_parameters.multiphysics.CLS)
    {
      const DoFHandler<dim> &dof_handler_cls =
        this->multiphysics->get_dof_handler(PhysicsID::CLS);
      typename DoFHandler<dim>::active_cell_iterator phase_cell(
        &(*(this->triangulation)),
        cell->level(),
        cell->index(),
        &dof_handler_cls);

      scratch_data.reinit_cls(
        phase_cell,
        this->multiphysics->get_solution(PhysicsID::CLS),
        this->multiphysics->get_filtered_solution(PhysicsID::CLS),
        this->multiphysics->get_previous_solutions(PhysicsID::CLS));

      if (this->simulation_parameters.multiphysics.cls_parameters
            .surface_tension_force.enable)
        {
          const DoFHandler<dim>
            &projected_phase_indicator_gradient_dof_handler =
              this->multiphysics
                ->get_projected_phase_indicator_gradient_dof_handler();

          typename DoFHandler<dim>::active_cell_iterator
            projected_phase_indicator_gradient_cell(
              &(*(this->triangulation)),
              cell->level(),
              cell->index(),
              &projected_phase_indicator_gradient_dof_handler);

          scratch_data.reinit_projected_phase_indicator_gradient(
            projected_phase_indicator_gradient_cell,
            this->multiphysics
              ->get_projected_phase_indicator_gradient_solution());



          const DoFHandler<dim> &curvature_dof_handler =
            this->multiphysics->get_curvature_dof_handler();
          typename DoFHandler<dim>::active_cell_iterator curvature_cell(
            &(*(this->triangulation)),
            cell->level(),
            cell->index(),
            &curvature_dof_handler);
          scratch_data.reinit_curvature(
            curvature_cell, this->multiphysics->get_curvature_solution());
        }
    }
  else if (this->simulation_parameters.multiphysics.cahn_hilliard)
    {
      const DoFHandler<dim> &dof_handler_cahn_hilliard =
        this->multiphysics->get_dof_handler(PhysicsID::cahn_hilliard);
      typename DoFHandler<dim>::active_cell_iterator phase_cell(
        &(*(this->triangulation)),
        cell->level(),
        cell->index(),
        &dof_handler_cahn_hilliard);

      scratch_data.reinit_cahn_hilliard(
        phase_cell,
        this->multiphysics->get_solution(PhysicsID::cahn_hilliard),
        this->multiphysics->get_filtered_solution(PhysicsID::cahn_hilliard));
    }

  if (this->simulation_parameters.multiphysics.heat_transfer)
    {
      const DoFHandler<dim> &dof_handler_ht =
        this->multiphysics->get_dof_handler(PhysicsID::heat_transfer);

      typename DoFHandler<dim>::active_cell_iterator temperature_cell(
        &(*(this->triangulation)),
        cell->level(),
        cell->index(),
        &dof_handler_ht);

      scratch_data.reinit_heat_transfer(
        temperature_cell,
        this->multiphysics->get_solution(PhysicsID::heat_transfer),
        this->multiphysics->get_previous_solutions(PhysicsID::heat_transfer));
    }

  if (this->simulation_parameters.ale.enabled())
    scratch_data.reinit_ale(this->simulation_parameters.ale);

  if (this->simulation_parameters.mortar_parameters.enable)
    scratch_data.reinit_mortar(cell,
                               this->simulation_parameters.mortar_parameters);

  scratch_data.calculate_physical_properties();

  copy_data.reset();

  if (this->simulation_parameters.physical_properties_manager
          .get_number_of_solids() < 1 ||
      cell->material_id() == 0)
    {
      for (auto &assembler : this->assemblers)
        {
          assembler->assemble_matrix(scratch_data, copy_data);
        }
    }

  cell->get_dof_indices(copy_data.local_dof_indices);
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::copy_local_matrix_to_global_matrix(
  const StabilizedMethodsTensorCopyData<dim> &copy_data)
{
  if (!copy_data.cell_is_local)
    return;

  const AffineConstraints<double> &zero_constraints_used =
    (!this->simulation_parameters.constrain_solid_domain.enable) ?
      this->zero_constraints :
      this->dynamic_zero_constraints;
  zero_constraints_used.distribute_local_to_global(copy_data.local_matrix,
                                                   copy_data.local_dof_indices,
                                                   this->system_matrix);
}


template <int dim>
NavierStokesScratchData<dim>
FluidDynamicsMatrixBased<dim>::create_rhs_scratch_data()
{
  auto scratch_data = NavierStokesScratchData<dim>(
    this->simulation_control,
    this->simulation_parameters.physical_properties_manager,
    *this->fe,
    *this->cell_quadrature,
    *this->get_mapping(),
    *this->face_quadrature);

  if (this->simulation_parameters.multiphysics.CLS)
    {
      const DoFHandler<dim> &dof_handler_cls =
        this->multiphysics->get_dof_handler(PhysicsID::CLS);
      scratch_data.enable_cls(
        dof_handler_cls.get_fe(),
        *this->cell_quadrature,
        *this->get_mapping(),
        this->simulation_parameters.multiphysics.cls_parameters.phase_filter);

      if (this->simulation_parameters.multiphysics.cls_parameters
            .surface_tension_force.enable)
        {
          const DoFHandler<dim>
            &projected_phase_indicator_gradient_dof_handler =
              this->multiphysics
                ->get_projected_phase_indicator_gradient_dof_handler();
          const DoFHandler<dim> &curvature_dof_handler =
            this->multiphysics->get_curvature_dof_handler();

          scratch_data.enable_projected_phase_indicator_gradient(
            projected_phase_indicator_gradient_dof_handler.get_fe(),
            *this->cell_quadrature,
            *this->get_mapping());
          scratch_data.enable_curvature(curvature_dof_handler.get_fe(),
                                        *this->cell_quadrature,
                                        *this->get_mapping());
        }
    }

  else if (this->simulation_parameters.multiphysics.cahn_hilliard)
    {
      const DoFHandler<dim> &dof_handler_cahn_hilliard =
        this->multiphysics->get_dof_handler(PhysicsID::cahn_hilliard);
      scratch_data.enable_cahn_hilliard(
        dof_handler_cahn_hilliard.get_fe(),
        *this->cell_quadrature,
        *this->get_mapping(),
        this->simulation_parameters.multiphysics.cahn_hilliard_parameters);
    }

  if (this->simulation_parameters.multiphysics.heat_transfer)
    {
      const DoFHandler<dim> &dof_handler_ht =
        this->multiphysics->get_dof_handler(PhysicsID::heat_transfer);
      scratch_data.enable_heat_transfer(dof_handler_ht.get_fe(),
                                        *this->cell_quadrature,
                                        *this->get_mapping());
    }

  if (this->simulation_parameters.mortar_parameters.enable)
    scratch_data.enable_mortar();

  return scratch_data;
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::update_fine_scale_velocity_history()
{
  // The fine-scale velocity is calculated at the converged solution.
  this->evaluation_point = *this->present_solution;

  setup_assemblers();

  auto scratch_data = this->create_rhs_scratch_data();
  StabilizedMethodsTensorCopyData<dim> copy_data(this->fe->n_dofs_per_cell(),
                                                 this->cell_quadrature->size());

  // The RBVMS assembler stores the fine-scale velocity while the local
  // right-hand sides are assembled. They are not added to the right-hand side
  // of the system.
  this->fine_scale_velocity_history->set_recording(true);
  for (const auto &cell : this->dof_handler->active_cell_iterators())
    if (cell->is_locally_owned())
      this->assemble_local_system_rhs(cell, scratch_data, copy_data);
  this->fine_scale_velocity_history->set_recording(false);

  this->fine_scale_velocity_history->advance();
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::percolate_time_vectors_fd()
{
  // The fine-scale velocity of the dynamic RBVMS subscale is calculated from
  // the converged solution before the time vectors are percolated, while the
  // previous solutions still describe the time step that just converged. The
  // initial condition is also percolated, before any time step is solved
  // (iteration 0). Its fine-scale velocity is zero, which is what the history
  // already holds, so the history is left untouched in that case.
  if (this->fine_scale_velocity_history->n_values_per_cell() > 0 &&
      time_stepping_is_bdf(this->simulation_control->get_assembly_method()) &&
      this->simulation_control->get_iteration_number() > 0)
    this->update_fine_scale_velocity_history();

  NavierStokesBase<dim, GlobalVectorType, IndexSet>::
    percolate_time_vectors_fd();
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::write_checkpoint()
{
  NavierStokesBase<dim, GlobalVectorType, IndexSet>::write_checkpoint();

  // The triangulation has been saved with the history of the fine-scale
  // velocity attached to its cells, so the cell-wise copy is released.
  this->fine_scale_velocity_transfer.reset();
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::attach_cell_data_to_checkpoint(
  const std::string &checkpoint_file_prefix)
{
  // The object must stay alive until the triangulation is saved, so it is a
  // member released by write_checkpoint().
  this->fine_scale_velocity_transfer =
    std::make_unique<FineScaleVelocityTransfer<dim>>(
      *this->triangulation,
      this->mpi_communicator,
      this->number_quadrature_points);
  this->fine_scale_velocity_transfer->attach_to_checkpoint(
    checkpoint_file_prefix,
    this->fine_scale_velocity_history->n_values_per_cell(),
    this->fine_scale_velocity_history->get_cell_data());
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::read_cell_data_from_checkpoint(
  const std::string &checkpoint_file_prefix)
{
  FineScaleVelocityTransfer<dim> transfer(*this->triangulation,
                                          this->mpi_communicator,
                                          this->number_quadrature_points);
  const auto                     cell_data = transfer.read_from_checkpoint(
    checkpoint_file_prefix,
    this->fine_scale_velocity_history->n_values_per_cell(),
    this->pcout);

  // The data is empty if the checkpoint holds no history or if the simulation
  // does not use it.
  if (!cell_data.empty())
    this->fine_scale_velocity_history->set_cell_data(cell_data);
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::prepare_cell_data_for_mesh_adaptation()
{
  if (this->fine_scale_velocity_history->n_values_per_cell() == 0)
    return;

  // The object must stay alive until the history is transferred to the
  // adapted mesh, so it is a member released by
  // transfer_cell_data_after_mesh_adaptation().
  this->fine_scale_velocity_transfer =
    std::make_unique<FineScaleVelocityTransfer<dim>>(
      *this->triangulation,
      this->mpi_communicator,
      this->number_quadrature_points);
  this->fine_scale_velocity_transfer->prepare_for_coarsening_and_refinement(
    this->fine_scale_velocity_history->get_cell_data());
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::transfer_cell_data_after_mesh_adaptation()
{
  if (this->fine_scale_velocity_transfer == nullptr)
    return;

  // The history has been allocated again, and set to zero, when the degrees
  // of freedom were set up on the adapted mesh.
  this->fine_scale_velocity_history->set_cell_data(
    this->fine_scale_velocity_transfer
      ->unpack_after_coarsening_and_refinement());
  this->fine_scale_velocity_transfer.reset();
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::assemble_system_rhs()
{
  TimerOutput::Scope t(this->computing_timer, "Assemble RHS");

  this->system_rhs = 0;
  setup_assemblers();

  auto scratch_data = this->create_rhs_scratch_data();

  WorkStream::run(
    this->dof_handler->begin_active(),
    this->dof_handler->end(),
    *this,
    &FluidDynamicsMatrixBased::assemble_local_system_rhs,
    &FluidDynamicsMatrixBased::copy_local_rhs_to_global_rhs,
    scratch_data,
    StabilizedMethodsTensorCopyData<dim>(this->fe->n_dofs_per_cell(),
                                         this->cell_quadrature->size()));

  // Add mortar entries
  if (this->simulation_parameters.mortar_parameters.enable)
    {
      this->computing_timer.enter_subsection("Assemble RHS (mortar)");
      // Change sign of RHS to be compatible with mortar coupling terms
      // vmult_add computes the positive contribution of the mortar coupling
      // terms, but the RHS takes the opposite of the residual, hence the sign
      // change
      this->system_rhs.compress(VectorOperation::add);
      this->system_rhs *= -1.0;
      this->mortar_coupling_operator->vmult_add(this->system_rhs,
                                                this->evaluation_point);
      // Return RHS to original sign
      this->system_rhs *= -1.0;

      this->computing_timer.leave_subsection("Assemble RHS (mortar)");
    }

  this->system_rhs.compress(VectorOperation::add);

  if (this->simulation_control->is_first_assembly())
    this->simulation_control->provide_residual(this->system_rhs.l2_norm());
}


template <int dim>
void
FluidDynamicsMatrixBased<dim>::assemble_local_system_rhs(
  const typename DoFHandler<dim>::active_cell_iterator &cell,
  NavierStokesScratchData<dim>                         &scratch_data,
  StabilizedMethodsTensorCopyData<dim>                 &copy_data)
{
  copy_data.cell_is_local = cell->is_locally_owned();
  if (!cell->is_locally_owned())
    return;

  scratch_data.reinit(
    cell,
    this->evaluation_point,
    *this->previous_solutions,
    this->sdirk_vectors.sum_over_previous_stages,
    this->forcing_function,
    this->flow_control.get_beta(),
    this->simulation_parameters.stabilization.pressure_scaling_factor);

  if (this->simulation_parameters.multiphysics.CLS)
    {
      const DoFHandler<dim> &dof_handler_cls =
        this->multiphysics->get_dof_handler(PhysicsID::CLS);
      typename DoFHandler<dim>::active_cell_iterator phase_cell(
        &(*(this->triangulation)),
        cell->level(),
        cell->index(),
        &dof_handler_cls);

      scratch_data.reinit_cls(
        phase_cell,
        this->multiphysics->get_solution(PhysicsID::CLS),
        this->multiphysics->get_filtered_solution(PhysicsID::CLS),
        this->multiphysics->get_previous_solutions(PhysicsID::CLS));

      if (this->simulation_parameters.multiphysics.cls_parameters
            .surface_tension_force.enable)
        {
          const DoFHandler<dim>
            &projected_phase_indicator_gradient_dof_handler =
              this->multiphysics
                ->get_projected_phase_indicator_gradient_dof_handler();
          typename DoFHandler<dim>::active_cell_iterator
            projected_phase_indicator_gradient_cell(
              &(*(this->triangulation)),
              cell->level(),
              cell->index(),
              &projected_phase_indicator_gradient_dof_handler);
          scratch_data.reinit_projected_phase_indicator_gradient(
            projected_phase_indicator_gradient_cell,
            this->multiphysics
              ->get_projected_phase_indicator_gradient_solution());

          const DoFHandler<dim> &curvature_dof_handler =
            this->multiphysics->get_curvature_dof_handler();
          typename DoFHandler<dim>::active_cell_iterator curvature_cell(
            &(*(this->triangulation)),
            cell->level(),
            cell->index(),
            &curvature_dof_handler);
          scratch_data.reinit_curvature(
            curvature_cell, this->multiphysics->get_curvature_solution());
        }
    }
  else if (this->simulation_parameters.multiphysics.cahn_hilliard)
    {
      const DoFHandler<dim> &dof_handler_cahn_hilliard =
        this->multiphysics->get_dof_handler(PhysicsID::cahn_hilliard);
      typename DoFHandler<dim>::active_cell_iterator phase_cell(
        &(*(this->triangulation)),
        cell->level(),
        cell->index(),
        &dof_handler_cahn_hilliard);

      scratch_data.reinit_cahn_hilliard(
        phase_cell,
        this->multiphysics->get_solution(PhysicsID::cahn_hilliard),
        this->multiphysics->get_filtered_solution(PhysicsID::cahn_hilliard));
    }

  if (this->simulation_parameters.multiphysics.heat_transfer)
    {
      const DoFHandler<dim> &dof_handler_ht =
        this->multiphysics->get_dof_handler(PhysicsID::heat_transfer);

      typename DoFHandler<dim>::active_cell_iterator temperature_cell(
        &(*(this->triangulation)),
        cell->level(),
        cell->index(),
        &dof_handler_ht);

      scratch_data.reinit_heat_transfer(
        temperature_cell,
        this->multiphysics->get_solution(PhysicsID::heat_transfer),
        this->multiphysics->get_previous_solutions(PhysicsID::heat_transfer));
    }

  if (this->simulation_parameters.ale.enabled())
    scratch_data.reinit_ale(this->simulation_parameters.ale);

  if (this->simulation_parameters.mortar_parameters.enable)
    scratch_data.reinit_mortar(cell,
                               this->simulation_parameters.mortar_parameters);

  scratch_data.calculate_physical_properties();

  copy_data.reset();

  if (this->simulation_parameters.physical_properties_manager
          .get_number_of_solids() < 1 ||
      cell->material_id() == 0)
    {
      for (auto &assembler : this->assemblers)
        {
          assembler->assemble_rhs(scratch_data, copy_data);
        }
    }


  cell->get_dof_indices(copy_data.local_dof_indices);
}



template <int dim>
void
FluidDynamicsMatrixBased<dim>::copy_local_rhs_to_global_rhs(
  const StabilizedMethodsTensorCopyData<dim> &copy_data)
{
  if (!copy_data.cell_is_local)
    return;

  const AffineConstraints<double> &zero_constraints_used =
    (!this->simulation_parameters.constrain_solid_domain.enable) ?
      this->zero_constraints :
      this->dynamic_zero_constraints;
  zero_constraints_used.distribute_local_to_global(copy_data.local_rhs,
                                                   copy_data.local_dof_indices,
                                                   this->system_rhs);
}

/**
 * Set the initial condition using a L2 or a viscous solver
 **/
template <int dim>
void
FluidDynamicsMatrixBased<dim>::set_initial_condition_fd(
  Parameters::FluidDynamicsInitialConditionType initial_condition_type,
  bool                                          restart)
{
  if (restart)
    {
      this->pcout << "************************" << std::endl;
      this->pcout << "---> Simulation Restart " << std::endl;
      this->pcout << "************************" << std::endl;
      this->checkpoint_controller.read(
        this->simulation_parameters.simulation_control.output_folder +
          this->simulation_parameters.restart_parameters.filename,
        this->mpi_communicator);
      this->read_checkpoint();
    }
  else if (initial_condition_type ==
           Parameters::FluidDynamicsInitialConditionType::L2projection)
    {
      assemble_L2_projection();
      solve_L2_system(1e-15, 1e-15);

      *this->present_solution = this->newton_update;
      this->finish_time_step();
    }
  else if (initial_condition_type ==
           Parameters::FluidDynamicsInitialConditionType::nodal)
    {
      this->set_nodal_values();
      this->finish_time_step();
    }
  else if (initial_condition_type ==
           Parameters::FluidDynamicsInitialConditionType::viscous)
    {
      this->set_nodal_values();
      std::shared_ptr<RheologicalModel> original_viscosity_model =
        this->simulation_parameters.physical_properties_manager.get_rheology();

      // Temporarily set the rheology to be newtonian with predefined viscosity
      std::shared_ptr<Newtonian> temporary_rheology =
        std::make_shared<Newtonian>(
          this->simulation_parameters.initial_condition->kinematic_viscosity);

      this->simulation_parameters.physical_properties_manager.set_rheology(
        temporary_rheology);

      // Temporarily solve a steady problem. The assembly method is restored
      // afterwards, otherwise the time-stepping scheme of the simulation would
      // remain steady for the rest of the simulation.
      const auto original_assembly_method =
        this->simulation_control->get_assembly_method();

      this->simulation_control->set_assembly_method(
        Parameters::SimulationControl::TimeSteppingMethod::steady);
      PhysicsSolver<GlobalVectorType>::solve_governing_system();
      this->finish_time_step();

      // Reset the assembly method to the one of the simulation
      this->simulation_control->set_assembly_method(original_assembly_method);

      this->simulation_parameters.physical_properties_manager.set_rheology(
        original_viscosity_model);
    }
  else if (initial_condition_type ==
           Parameters::FluidDynamicsInitialConditionType::ramp)
    {
      this->pcout << "*********************************" << std::endl;
      this->pcout << " Initial condition using ramp " << std::endl;
      this->pcout << "*********************************" << std::endl;

      Timer timer(this->mpi_communicator);

      this->set_nodal_values();

      // The ramp solves a sequence of steady problems. The assembly method is
      // stored here and restored at the end of the ramp, otherwise the
      // time-stepping scheme of the simulation would remain steady for the rest
      // of the simulation.
      const auto original_assembly_method =
        this->simulation_control->get_assembly_method();

      // Create a pointer to the current viscosity model
      std::shared_ptr<RheologicalModel> viscosity_model =
        this->simulation_parameters.physical_properties_manager.get_rheology();

      // Gather n and viscosity final paramerters
      const double n_end         = viscosity_model->get_n();
      const double viscosity_end = viscosity_model->get_kinematic_viscosity();

      // n ramp parameters
      double n =
        this->simulation_parameters.initial_condition->ramp.ramp_n.n_init;
      const int n_iter_n =
        this->simulation_parameters.initial_condition->ramp.ramp_n.n_iter;
      const double alpha_n =
        this->simulation_parameters.initial_condition->ramp.ramp_n.alpha;

      // Kinematic viscosity ramp parameters
      const int n_iter_viscosity =
        this->simulation_parameters.initial_condition->ramp.ramp_viscosity
          .n_iter;
      double kinematic_viscosity =
        n_iter_viscosity > 0 ?
          this->simulation_parameters.initial_condition->ramp.ramp_viscosity
            .kinematic_viscosity_init :
          viscosity_end;
      const double alpha_viscosity =
        this->simulation_parameters.initial_condition->ramp.ramp_viscosity
          .alpha;

      viscosity_model->set_kinematic_viscosity(kinematic_viscosity);

      // Ramp on n
      for (int i = 0; i < n_iter_n; ++i)
        {
          this->pcout << "********* Solution for n = " + std::to_string(n) +
                           " and viscosity = " +
                           std::to_string(kinematic_viscosity) + " *********"
                      << std::endl;

          viscosity_model->set_n(n);

          this->simulation_control->set_assembly_method(
            Parameters::SimulationControl::TimeSteppingMethod::steady);
          PhysicsSolver<GlobalVectorType>::solve_governing_system();
          this->finish_time_step();

          n += alpha_n * (n_end - n);
        }

      // Reset n to simulation parameters
      viscosity_model->set_n(n_end);

      // Ramp on kinematic viscosity
      for (int i = 0; i < n_iter_viscosity; ++i)
        {
          this->pcout << "********* Solution for n = " + std::to_string(n_end) +
                           " and viscosity = " +
                           std::to_string(kinematic_viscosity) + " *********"
                      << std::endl;

          viscosity_model->set_kinematic_viscosity(kinematic_viscosity);

          this->simulation_control->set_assembly_method(
            Parameters::SimulationControl::TimeSteppingMethod::steady);
          PhysicsSolver<GlobalVectorType>::solve_governing_system();
          this->finish_time_step();

          kinematic_viscosity +=
            alpha_viscosity * (viscosity_end - kinematic_viscosity);
        }

      // Reset kinematic viscosity to simulation parameters
      viscosity_model->set_kinematic_viscosity(viscosity_end);

      // Reset the assembly method to the one of the simulation
      this->simulation_control->set_assembly_method(original_assembly_method);

      timer.stop();

      if (this->simulation_parameters.timer.type !=
          Parameters::Timer::Type::none)
        {
          this->pcout << "*********************************" << std::endl;
          this->pcout << " Time spent in ramp: " << timer.wall_time() << "s"
                      << std::endl;
          this->pcout << "*********************************" << std::endl;
        }
    }
  else if (initial_condition_type ==
           Parameters::FluidDynamicsInitialConditionType::
             average_velocity_profile)
    {
      announce_string(this->pcout,
                      "Initial condition using average velocity profile");

      std::string checkpoint_file_name =
        this->simulation_parameters.initial_condition->average_velocity_folder +
        this->simulation_parameters.initial_condition
          ->average_velocity_file_name;

      // Load the checkpoint controller of that simulation, which gives the id
      // of its last checkpoint
      const unsigned int checkpoint_id = CheckpointControl::read_checkpoint_id(
        checkpoint_file_name,
        "checkpoint file of the checkpoint controller, given by "
        "'subsection initial conditions' - 'subsection average "
        "velocity profile' - 'set checkpoint file name'",
        this->mpi_communicator);
      checkpoint_file_name += "_" + Utilities::int_to_string(checkpoint_id);

      // The average velocity profile needs to come from the results of a
      // simulation. The checkpoint/restart mechanism is used to obtain all the
      // simulations information necessary to restart the simulation. The same
      // mesh needs to be used, but new physics can be added to the simulation.
      this->set_solution_from_checkpoint(checkpoint_file_name);

      auto simulation_control_info =
        this->simulation_control->get_checkpointed_simulation_control_info(
          checkpoint_file_name);

      // Calculate the the average velocities
      this->average_velocities->calculate_average_velocities(
        this->local_evaluation_point,
        this->simulation_parameters.post_processing,
        simulation_control_info[0],  // Checkpointed end time
        simulation_control_info[1]); // Checkpointed time step

      this->local_evaluation_point =
        *this->average_velocities->get_average_velocities();
      *this->present_solution = this->local_evaluation_point;
    }
  else
    {
      throw std::runtime_error("GLSNS - Initial condition could not be set");
    }
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::assemble_L2_projection()
{
  system_matrix    = 0;
  this->system_rhs = 0;
  FEValues<dim>               fe_values(*this->get_mapping(),
                          *this->fe,
                          *this->cell_quadrature,
                          update_values | update_quadrature_points |
                            update_JxW_values);
  const unsigned int          dofs_per_cell = this->fe->dofs_per_cell;
  const unsigned int          n_q_points    = this->cell_quadrature->size();
  FullMatrix<double>          local_matrix(dofs_per_cell, dofs_per_cell);
  Vector<double>              local_rhs(dofs_per_cell);
  std::vector<Vector<double>> initial_velocity(n_q_points,
                                               Vector<double>(dim + 1));
  std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);
  const FEValuesExtractors::Vector     velocities(0);
  const FEValuesExtractors::Scalar     pressure(dim);

  Tensor<1, dim> rhs_initial_velocity_pressure;
  double         rhs_initial_pressure;

  std::vector<Tensor<1, dim>> phi_u(dofs_per_cell);
  std::vector<double>         phi_p(dofs_per_cell);

  for (const auto &cell : this->dof_handler->active_cell_iterators())
    {
      if (cell->is_locally_owned())
        {
          fe_values.reinit(cell);
          local_matrix = 0;
          local_rhs    = 0;
          this->simulation_parameters.initial_condition->uvwp.vector_value_list(
            fe_values.get_quadrature_points(), initial_velocity);
          for (unsigned int q = 0; q < n_q_points; ++q)
            {
              for (unsigned int k = 0; k < dofs_per_cell; ++k)
                {
                  phi_p[k] = fe_values[pressure].value(k, q);
                  phi_u[k] = fe_values[velocities].value(k, q);
                }

              // Establish the rhs tensor operator
              for (int i = 0; i < dim; ++i)
                {
                  const unsigned int component_i =
                    this->fe->system_to_component_index(i).first;
                  rhs_initial_velocity_pressure[i] =
                    initial_velocity[q](component_i);
                }
              rhs_initial_pressure = initial_velocity[q](dim);

              for (unsigned int i = 0; i < dofs_per_cell; ++i)
                {
                  // Matrix assembly
                  for (unsigned int j = 0; j < dofs_per_cell; ++j)
                    {
                      local_matrix(i, j) +=
                        (phi_u[j] * phi_u[i]) * fe_values.JxW(q);
                      local_matrix(i, j) +=
                        (phi_p[j] * phi_p[i]) * fe_values.JxW(q);
                    }
                  local_rhs(i) += (phi_u[i] * rhs_initial_velocity_pressure +
                                   phi_p[i] * rhs_initial_pressure) *
                                  fe_values.JxW(q);
                }
            }

          cell->get_dof_indices(local_dof_indices);
          this->nonzero_constraints.distribute_local_to_global(
            local_matrix,
            local_rhs,
            local_dof_indices,
            system_matrix,
            this->system_rhs);
        }
    }
  system_matrix.compress(VectorOperation::add);
  this->system_rhs.compress(VectorOperation::add);
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::solve_linear_system()
{
  const double absolute_residual =
    this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
      .minimum_residual;
  const double relative_residual =
    this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
      .relative_residual;

  if (this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
        .solver == Parameters::LinearSolver::SolverType::gmres)
    solve_system_GMRES(absolute_residual, relative_residual);
  else if (this->simulation_parameters.linear_solver
             .at(PhysicsID::fluid_dynamics)
             .solver == Parameters::LinearSolver::SolverType::bicgstab)
    solve_system_BiCGStab(absolute_residual, relative_residual);
  else if (this->simulation_parameters.linear_solver
             .at(PhysicsID::fluid_dynamics)
             .solver == Parameters::LinearSolver::SolverType::direct)
    solve_system_direct(absolute_residual, relative_residual);
  else
    AssertThrow(
      this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
            .solver == Parameters::LinearSolver::SolverType::gmres ||
        this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
            .solver == Parameters::LinearSolver::SolverType::bicgstab ||
        this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
            .solver == Parameters::LinearSolver::SolverType::direct,
      ExcMessage(
        "This linear solver is not supported. Only <gmres>, <bicgstab> and <direct> linear solvers are supported."));

  this->rescale_pressure_dofs_in_newton_update();
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::setup_preconditioner()
{
  if (this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
        .preconditioner == Parameters::LinearSolver::PreconditionerType::ilu)
    setup_ILU();
  else if (this->simulation_parameters.linear_solver
             .at(PhysicsID::fluid_dynamics)
             .preconditioner ==
           Parameters::LinearSolver::PreconditionerType::amg)
    setup_AMG();
  else
    AssertThrow(
      this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
            .preconditioner ==
          Parameters::LinearSolver::PreconditionerType::ilu ||
        this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
            .preconditioner ==
          Parameters::LinearSolver::PreconditionerType::amg,
      ExcMessage(
        "This linear solver does not support this preconditioner. Only <ilu> and <amg> preconditioners are supported."));
}


template <int dim>
void
FluidDynamicsMatrixBased<dim>::setup_ILU()
{
  TimerOutput::Scope t(this->computing_timer, "Setup ILU");

  const double ilu_atol =
    this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
      .ilu_precond_atol;
  const double ilu_rtol =
    this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
      .ilu_precond_rtol;
  TrilinosWrappers::PreconditionILU::AdditionalData preconditionerOptions(
    current_preconditioner_fill_level, ilu_atol, ilu_rtol, 0);

  ilu_preconditioner = std::make_shared<TrilinosWrappers::PreconditionILU>();

  ilu_preconditioner->initialize(system_matrix, preconditionerOptions);
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::setup_AMG()
{
  TimerOutput::Scope t(this->computing_timer, "Setup AMG");

  // Constant modes for velocity
  std::vector<std::vector<bool>> constant_modes;

  // Constant modes include pressure since everything is in the same matrix
  ComponentMask components(dim + 1, true);
  constant_modes =
    DoFTools::extract_constant_modes(*this->dof_handler, components);

  const bool elliptic              = false;
  bool       higher_order_elements = false;
  if (this->velocity_fem_degree > 1)
    higher_order_elements = true;
  const unsigned int n_cycles =
    this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
      .amg_n_cycles;
  const bool w_cycle =
    this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
      .amg_w_cycles;
  const double aggregation_threshold =
    this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
      .amg_aggregation_threshold;
  const unsigned int smoother_sweeps =
    this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
      .amg_smoother_sweeps;
  const unsigned int smoother_overlap =
    this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
      .amg_smoother_overlap;
  const bool                                        output_details = false;
  const char                                       *smoother_type  = "ILU";
  const char                                       *coarse_type    = "ILU";
  TrilinosWrappers::PreconditionAMG::AdditionalData preconditionerOptions(
    elliptic,
    higher_order_elements,
    n_cycles,
    w_cycle,
    aggregation_threshold,
    constant_modes,
    smoother_sweeps,
    smoother_overlap,
    output_details,
    smoother_type,
    coarse_type);

  Teuchos::ParameterList              parameter_ml;
  std::unique_ptr<Epetra_MultiVector> distributed_constant_modes;
  preconditionerOptions.set_parameters(parameter_ml,
                                       distributed_constant_modes,
                                       system_matrix);
  const double ilu_fill = current_preconditioner_fill_level;
  const double ilu_atol =
    this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
      .amg_precond_ilu_atol;
  const double ilu_rtol =
    this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
      .amg_precond_ilu_rtol;
  parameter_ml.set("smoother: ifpack level-of-fill", ilu_fill);
  parameter_ml.set("smoother: ifpack absolute threshold", ilu_atol);
  parameter_ml.set("smoother: ifpack relative threshold", ilu_rtol);

  parameter_ml.set("coarse: ifpack level-of-fill", ilu_fill);
  parameter_ml.set("coarse: ifpack absolute threshold", ilu_atol);
  parameter_ml.set("coarse: ifpack relative threshold", ilu_rtol);
  amg_preconditioner = std::make_shared<TrilinosWrappers::PreconditionAMG>();
  amg_preconditioner->initialize(system_matrix, parameter_ml);
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::solve_system_GMRES(
  const double absolute_residual,
  const double relative_residual)
{
  const unsigned int max_iter = 3;
  unsigned int       iter     = 0;
  bool               success  = false;

  auto &system_rhs = this->system_rhs;

  const AffineConstraints<double> &zero_constraints_used =
    (!this->simulation_parameters.constrain_solid_domain.enable) ?
      this->zero_constraints :
      this->dynamic_zero_constraints;

  const double rescale_metric   = this->get_residual_rescale_metric();
  const double current_residual = this->system_rhs.l2_norm() / rescale_metric;
  const double linear_solver_tolerance =
    std::max(relative_residual * current_residual, absolute_residual);
  if (this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
        .verbosity != Parameters::Verbosity::quiet)
    {
      this->pcout << "  -Tolerance of iterative solver is : "
                  << linear_solver_tolerance << std::endl;
    }
  const double non_rescaled_linear_solver_tolerance =
    linear_solver_tolerance * rescale_metric;
  GlobalVectorType completely_distributed_solution(this->locally_owned_dofs,
                                                   this->mpi_communicator);

  SolverControl solver_control(this->simulation_parameters.linear_solver
                                 .at(PhysicsID::fluid_dynamics)
                                 .max_iterations,
                               non_rescaled_linear_solver_tolerance,
                               true,
                               true);
  bool          extra_verbose = false;
  if (this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
        .verbosity == Parameters::Verbosity::extra_verbose)
    extra_verbose = true;

  TrilinosWrappers::SolverGMRES::AdditionalData solver_parameters(
    extra_verbose,
    this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
      .max_krylov_vectors);

  AssertThrow(
    this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
          .preconditioner ==
        Parameters::LinearSolver::PreconditionerType::ilu ||
      this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
          .preconditioner == Parameters::LinearSolver::PreconditionerType::amg,
    ExcMessage(
      "This linear solver does not support this preconditioner. Only <ilu> and <amg> preconditioners are supported."));

  // The solver starts from the initial fill level for the ILU(n) or the ILU
  // smoother provided in the parameter file. If for any reason the linear
  // solver crashes, it will restart with a fill level increased by 1. This
  // restart happens up to a maximum of 3 times, after which it will let the
  // solver crash. If a change happened on the fill level, it will go back
  // to its original value at the end of the restart process.
  while (success == false and iter < max_iter)
    {
      try
        {
          if (!ilu_preconditioner && !amg_preconditioner)
            setup_preconditioner();

          TrilinosWrappers::SolverGMRES solver(solver_control,
                                               solver_parameters);

          {
            TimerOutput::Scope t(this->computing_timer, "Solve linear system");

            if (this->simulation_parameters.linear_solver
                  .at(PhysicsID::fluid_dynamics)
                  .preconditioner ==
                Parameters::LinearSolver::PreconditionerType::ilu)
              solver.solve(system_matrix,
                           completely_distributed_solution,
                           system_rhs,
                           *ilu_preconditioner);
            else if (this->simulation_parameters.linear_solver
                       .at(PhysicsID::fluid_dynamics)
                       .preconditioner ==
                     Parameters::LinearSolver::PreconditionerType::amg)
              solver.solve(system_matrix,
                           completely_distributed_solution,
                           system_rhs,
                           *amg_preconditioner);

            if (this->simulation_parameters.linear_solver
                  .at(PhysicsID::fluid_dynamics)
                  .verbosity != Parameters::Verbosity::quiet)
              {
                this->pcout
                  << "  -Iterative solver took : " << solver_control.last_step()
                  << " steps to reach a residual norm of "
                  << solver_control.last_value() / rescale_metric << std::endl;
              }
          }

          this->computing_timer.enter_subsection(
            "Distribute constraints after linear solver");

          zero_constraints_used.distribute(completely_distributed_solution);

          this->computing_timer.leave_subsection(
            "Distribute constraints after linear solver");

          auto &newton_update = this->newton_update;
          newton_update       = completely_distributed_solution;
          success             = true;
        }
      catch (const std::exception &e)
        {
          const bool last_attempt = (iter == max_iter - 1);

          if (last_attempt && !this->simulation_parameters.linear_solver
                                 .at(PhysicsID::fluid_dynamics)
                                 .force_linear_solver_continuation)
            {
              this->pcout << " GMRES solver failed after " << max_iter
                          << " attempts." << std::endl;
              if (const auto *nc =
                    dynamic_cast<const SolverControl::NoConvergence *>(&e))
                this->pcout << " Last attempt stopped at iteration "
                            << nc->last_step << " with a residual of "
                            << nc->last_residual / rescale_metric
                            << " (tolerance " << linear_solver_tolerance << ")."
                            << std::endl;
              throw;
            }

          current_preconditioner_fill_level += 1;
          this->pcout
            << " GMRES solver failed! Trying with a higher preconditioner fill level. New fill = "
            << current_preconditioner_fill_level << std::endl;
          setup_preconditioner();

          if (iter == max_iter - 1)
            {
              if (!this->simulation_parameters.linear_solver
                     .at(PhysicsID::fluid_dynamics)
                     .force_linear_solver_continuation)
                throw;

              else
                {
                  this->pcout
                    << " GMRES solver failed! Continuing the Newton step as requested by the <force linear solver continuation> parameter."
                    << std::endl;

                  // A failed linear solve may leave the Newton update with
                  // non-finite entries (e.g. a preconditioner or operator
                  // breakdown). Continuing with such a Newton update would
                  // propagate NaNs/Infs through the whole Newton iteration. To
                  // stay defensive, we reset the Newton update to zero in that
                  // case so that this Newton step makes no progress instead of
                  // poisoning the solution. The l2_norm() call is collective
                  // and triggers the MPI reduction required for a global check
                  // across all processes.
                  if (!std::isfinite(this->newton_update.l2_norm()))
                    {
                      this->pcout
                        << " The Newton update contains non-finite values; resetting it to zero."
                        << std::endl;
                      this->newton_update = 0.0;
                    }
                }
            }
        }
      iter += 1;
    }
  current_preconditioner_fill_level = initial_preconditioner_fill_level;
}


template <int dim>
void
FluidDynamicsMatrixBased<dim>::solve_L2_system(const double absolute_residual,
                                               const double relative_residual)
{
  const unsigned int max_iter = 3;
  unsigned int       iter     = 0;
  bool               success  = false;

  const AffineConstraints<double> &nonzero_constraints =
    this->nonzero_constraints;
  const double rescale_metric   = this->get_residual_rescale_metric();
  const double current_residual = this->system_rhs.l2_norm() / rescale_metric;
  const double linear_solver_tolerance =
    std::max(relative_residual * current_residual, absolute_residual);
  if (this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
        .verbosity != Parameters::Verbosity::quiet)
    {
      this->pcout << "  -Tolerance of iterative solver is : "
                  << linear_solver_tolerance << std::endl;
    }
  const double non_rescaled_linear_solver_tolerance =
    linear_solver_tolerance * rescale_metric;

  GlobalVectorType completely_distributed_solution(this->locally_owned_dofs,
                                                   this->mpi_communicator);

  SolverControl solver_control(this->simulation_parameters.linear_solver
                                 .at(PhysicsID::fluid_dynamics)
                                 .max_iterations,
                               non_rescaled_linear_solver_tolerance,
                               true,
                               true);
  bool          extra_verbose = false;
  if (this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
        .verbosity == Parameters::Verbosity::extra_verbose)
    extra_verbose = true;

  TrilinosWrappers::SolverGMRES::AdditionalData solver_parameters(
    extra_verbose,
    this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
      .max_krylov_vectors);

  AssertThrow(
    this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
          .preconditioner ==
        Parameters::LinearSolver::PreconditionerType::ilu ||
      this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
          .preconditioner == Parameters::LinearSolver::PreconditionerType::amg,
    ExcMessage(
      "This linear solver does not support this preconditioner. Only <ilu> and <amg> preconditioners are supported."));

  // The solver starts from the initial fill level for the ILU(n) or the ILU
  // smoother provided in the parameter file. If for any reason the linear
  // solver crashes, it will restart with a fill level increased by 1. This
  // restart happens up to a maximum of 3 times, after which it will let the
  // solver crash. If a change happened on the fill level, it will go back
  // to its original value at the end of the restart process.
  while (success == false and iter < max_iter)
    {
      try
        {
          if (!ilu_preconditioner && !amg_preconditioner)
            setup_preconditioner();

          TrilinosWrappers::SolverGMRES solver(solver_control,
                                               solver_parameters);

          {
            TimerOutput::Scope t(this->computing_timer, "Solve linear system");

            if (this->simulation_parameters.linear_solver
                  .at(PhysicsID::fluid_dynamics)
                  .preconditioner ==
                Parameters::LinearSolver::PreconditionerType::ilu)
              solver.solve(system_matrix,
                           completely_distributed_solution,
                           this->system_rhs,
                           *ilu_preconditioner);
            else if (this->simulation_parameters.linear_solver
                       .at(PhysicsID::fluid_dynamics)
                       .preconditioner ==
                     Parameters::LinearSolver::PreconditionerType::amg)
              solver.solve(system_matrix,
                           completely_distributed_solution,
                           this->system_rhs,
                           *amg_preconditioner);

            if (this->simulation_parameters.linear_solver
                  .at(PhysicsID::fluid_dynamics)
                  .verbosity != Parameters::Verbosity::quiet)
              {
                this->pcout
                  << "  -Iterative solver took : " << solver_control.last_step()
                  << " steps to reach a residual norm of "
                  << solver_control.last_value() / rescale_metric << std::endl;
              }
          }

          this->computing_timer.enter_subsection(
            "Distribute constraints after linear solver");

          nonzero_constraints.distribute(completely_distributed_solution);

          this->computing_timer.leave_subsection(
            "Distribute constraints after linear solver");

          auto &newton_update = this->newton_update;
          newton_update       = completely_distributed_solution;
          success             = true;
        }
      catch (const std::exception &e)
        {
          const bool last_attempt = (iter == max_iter - 1);

          if (last_attempt && !this->simulation_parameters.linear_solver
                                 .at(PhysicsID::fluid_dynamics)
                                 .force_linear_solver_continuation)
            {
              this->pcout
                << " GMRES solver failed while solving the L2 projection problem after "
                << max_iter << " attempts." << std::endl;
              if (const auto *nc =
                    dynamic_cast<const SolverControl::NoConvergence *>(&e))
                this->pcout << " Last attempt stopped at iteration "
                            << nc->last_step << " with a residual of "
                            << nc->last_residual / rescale_metric
                            << " (tolerance " << linear_solver_tolerance << ")."
                            << std::endl;
              throw;
            }

          current_preconditioner_fill_level += 1;
          this->pcout
            << " GMRES solver failed while solving the L2 projection problem! Trying with a higher preconditioner fill level. New fill = "
            << current_preconditioner_fill_level << std::endl;
          setup_preconditioner();
        }
      iter += 1;
    }
  current_preconditioner_fill_level = initial_preconditioner_fill_level;
}

// The solver starts from the initial fill level provided in the parameter file.
// If for any reason the linear solver crashes, it will restart with a fill
// level increased by 1. This restart happens up to a maximum of 3 times, after
// which it will let the solver crash. If a change happened on the fill level,
// it will go back to its original value at the end of the restart process.
template <int dim>
void
FluidDynamicsMatrixBased<dim>::solve_system_BiCGStab(
  const double absolute_residual,
  const double relative_residual)
{
  TimerOutput::Scope t(this->computing_timer, "solve");
  const unsigned int max_iter = 3;
  unsigned int       iter     = 0;
  bool               success  = false;


  auto &system_rhs = this->system_rhs;

  const AffineConstraints<double> &zero_constraints_used =
    (!this->simulation_parameters.constrain_solid_domain.enable) ?
      this->zero_constraints :
      this->dynamic_zero_constraints;

  const double rescale_metric   = this->get_residual_rescale_metric();
  const double current_residual = this->system_rhs.l2_norm() / rescale_metric;
  const double linear_solver_tolerance =
    std::max(relative_residual * current_residual, absolute_residual);
  if (this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
        .verbosity != Parameters::Verbosity::quiet)
    {
      this->pcout << "  -Tolerance of iterative solver is : "
                  << linear_solver_tolerance << std::endl;
    }
  const double non_rescaled_linear_solver_tolerance =
    linear_solver_tolerance * rescale_metric;
  GlobalVectorType completely_distributed_solution(this->locally_owned_dofs,
                                                   this->mpi_communicator);

  bool extra_verbose = false;
  if (this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
        .verbosity == Parameters::Verbosity::extra_verbose)
    extra_verbose = true;
  TrilinosWrappers::SolverBicgstab::AdditionalData solver_parameters(
    extra_verbose);

  SolverControl solver_control(this->simulation_parameters.linear_solver
                                 .at(PhysicsID::fluid_dynamics)
                                 .max_iterations,
                               non_rescaled_linear_solver_tolerance,
                               true,
                               true);
  TrilinosWrappers::SolverBicgstab solver(solver_control, solver_parameters);

  AssertThrow(
    this->simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
        .preconditioner == Parameters::LinearSolver::PreconditionerType::ilu,
    ExcMessage(
      "This linear solver does not support this preconditioner. Only <ilu> preconditioner is supported."));

  while (success == false and iter < max_iter)
    {
      try
        {
          if (!ilu_preconditioner)
            setup_preconditioner();

          {
            TimerOutput::Scope t(this->computing_timer, "Solve linear system");

            if (this->simulation_parameters.linear_solver
                  .at(PhysicsID::fluid_dynamics)
                  .preconditioner ==
                Parameters::LinearSolver::PreconditionerType::ilu)
              solver.solve(system_matrix,
                           completely_distributed_solution,
                           system_rhs,
                           *ilu_preconditioner);

            if (this->simulation_parameters.linear_solver
                  .at(PhysicsID::fluid_dynamics)
                  .verbosity != Parameters::Verbosity::quiet)
              {
                this->pcout
                  << "  -Iterative solver took : " << solver_control.last_step()
                  << " steps to reach a residual norm of "
                  << solver_control.last_value() / rescale_metric << std::endl;
              }
            zero_constraints_used.distribute(completely_distributed_solution);
            this->newton_update = completely_distributed_solution;
          }
          success = true;
        }
      catch (const std::exception &e)
        {
          const bool last_attempt = (iter == max_iter - 1);

          if (last_attempt && !this->simulation_parameters.linear_solver
                                 .at(PhysicsID::fluid_dynamics)
                                 .force_linear_solver_continuation)
            {
              this->pcout << " BiCGStab solver failed after " << max_iter
                          << " attempts." << std::endl;
              if (const auto *nc =
                    dynamic_cast<const SolverControl::NoConvergence *>(&e))
                {
                  this->pcout << " Last attempt stopped at iteration "
                              << nc->last_step << " with a residual of "
                              << nc->last_residual / rescale_metric
                              << " (tolerance " << linear_solver_tolerance
                              << ")." << std::endl;

                  if (!std::isfinite(nc->last_residual))
                    this->pcout
                      << " The residual is not finite, which indicates a breakdown of the BiCGStab iteration or of the preconditioner."
                      << std::endl;
                  else if (nc->last_step < solver_control.max_steps())
                    this->pcout
                      << " The iteration budget was not exhausted, which points to a BiCGStab breakdown rather than slow convergence."
                      << std::endl;
                }
              throw;
            }
          current_preconditioner_fill_level += 1;
          this->pcout
            << " BiCGStab solver failed! Trying with a higher preconditioner fill level. New fill = "
            << current_preconditioner_fill_level << std::endl;
          setup_preconditioner();
        }
      iter += 1;
    }
  current_preconditioner_fill_level = initial_preconditioner_fill_level;
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::solve_system_direct(
  const double absolute_residual,
  const double relative_residual)
{
  auto &system_rhs = this->system_rhs;

  const AffineConstraints<double> &zero_constraints_used =
    (!this->simulation_parameters.constrain_solid_domain.enable) ?
      this->zero_constraints :
      this->dynamic_zero_constraints;

  const double rescale_metric   = this->get_residual_rescale_metric();
  const double current_residual = this->system_rhs.l2_norm() / rescale_metric;
  const double linear_solver_tolerance =
    std::max(relative_residual * current_residual, absolute_residual);
  const double non_rescaled_linear_solver_tolerance =
    linear_solver_tolerance * rescale_metric;

  GlobalVectorType completely_distributed_solution(this->locally_owned_dofs,
                                                   this->mpi_communicator);

  SolverControl solver_control(this->simulation_parameters.linear_solver
                                 .at(PhysicsID::fluid_dynamics)
                                 .max_iterations,
                               non_rescaled_linear_solver_tolerance,
                               true,
                               true);
  TrilinosWrappers::SolverDirect solver(solver_control);

  solver.initialize(system_matrix);
  solver.solve(completely_distributed_solution, system_rhs);
  zero_constraints_used.distribute(completely_distributed_solution);
  auto &newton_update = this->newton_update;
  newton_update       = completely_distributed_solution;
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::multi_stage_preresolution(
  unsigned int                                      stage,
  Parameters::SimulationControl::TimeSteppingMethod method)
{
  // Copy the reference to some of the vectors to enhance readability below
  auto &previous_k_j_solutions   = this->sdirk_vectors.previous_k_j_solutions;
  auto &sum_over_previous_stages = this->sdirk_vectors.sum_over_previous_stages;
  auto &local_sum_over_previous_stages =
    this->sdirk_vectors.local_sum_over_previous_stages;
  auto &locally_owned_for_calculation =
    this->sdirk_vectors.locally_owned_for_calculation;

  // If a SDIRK method is selected, we need to solve as many
  // nonlinear systems as the number of stages.

  // At each stage, the value of the (a_ij), (b_i) and (c_i)
  // coefficients are differents

  SDIRKTable     table = sdirk_table(method);
  SDIRKStageData stage_data(table, stage + 1);
  const double   a_ii = stage_data.a_ij[stage];

  // At each stage, we need to recompute sum(a_{ij} * k_j)
  // = sum_over_previous_stages
  local_sum_over_previous_stages = 0;

  if (stage > 0)
    {
      // At the first stage, the sum_over_previous_stages is set to
      // 0. But for the next stages, we need to update this
      // sum_over_previous_stages
      for (unsigned int p = 0; p < stage; ++p)
        {
          locally_owned_for_calculation = previous_k_j_solutions[p];
          local_sum_over_previous_stages.add(stage_data.a_ij[p] / a_ii,
                                             locally_owned_for_calculation);
        }
    }

  sum_over_previous_stages = local_sum_over_previous_stages;
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::multi_stage_postresolution(
  unsigned int                                      stage,
  Parameters::SimulationControl::TimeSteppingMethod method,
  double                                            time_step)
{
  auto &present_solution       = *this->present_solution;
  auto &previous_solutions     = *this->previous_solutions;
  auto &local_evaluation_point = this->local_evaluation_point;

  auto &local_sum_over_previous_stages =
    this->sdirk_vectors.local_sum_over_previous_stages;

  auto &locally_owned_for_calculation =
    this->sdirk_vectors.locally_owned_for_calculation;

  auto &previous_k_j_solutions = this->sdirk_vectors.previous_k_j_solutions;

  auto &sum_bi_ki       = this->sdirk_vectors.sum_bi_ki;
  auto &local_sum_bi_ki = this->sdirk_vectors.local_sum_bi_ki;

  SDIRKTable     table = sdirk_table(method);
  SDIRKStageData stage_data(table, stage + 1);
  const double   a_ii = stage_data.a_ij[stage];

  // Once we have solved the nonlinear system for the velocity, we
  // want to store the value of the coefficient k_i for the final
  // sum b_i*k_i with k_i = (u*_{i} - u_{n})/(time_step*a_ii) -
  // sum_over_previous_stages
  locally_owned_for_calculation = previous_solutions[0];
  local_evaluation_point        = present_solution;
  local_evaluation_point.add(-1.0, locally_owned_for_calculation);
  local_evaluation_point *= 1.0 / (time_step * a_ii);
  local_evaluation_point.add(-1.0, local_sum_over_previous_stages);

  // We store the value of the present_k_i_solution in the
  // previous_k_j_solutions vector.
  previous_k_j_solutions[stage] = local_evaluation_point;

  // We update the sum of b_i*k_i
  const double b_i = stage_data.b_i;
  local_sum_bi_ki.add(b_i, local_evaluation_point);
  sum_bi_ki = local_sum_bi_ki;
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::update_multi_stage_solution(double time_step)
{
  auto &present_solution       = *this->present_solution;
  auto &previous_solutions     = *this->previous_solutions;
  auto &local_evaluation_point = this->local_evaluation_point;

  // The following variables are used for the SDIRK method
  // u_{n+1} = u_n + sum(b_i * k_i)
  auto &sum_bi_ki       = this->sdirk_vectors.sum_bi_ki;
  auto &local_sum_bi_ki = this->sdirk_vectors.local_sum_bi_ki;

  // At each time iteration, we update the value of present_solution
  local_sum_bi_ki        = sum_bi_ki;
  local_evaluation_point = previous_solutions[0];
  local_evaluation_point.add(time_step, local_sum_bi_ki);
  present_solution = local_evaluation_point;
}

template <int dim>
void
FluidDynamicsMatrixBased<dim>::solve()
{
  this->computing_timer.enter_subsection("Read mesh and manifolds");

  if (this->simulation_parameters.mortar_parameters.enable)
    {
      // Mortar load balancing
      this->connect_mortar_weight_signals();

      read_mesh_and_manifolds_for_stator_and_rotor(
        *this->triangulation,
        this->simulation_parameters.mesh,
        this->simulation_parameters.manifolds_parameters,
        this->simulation_parameters.restart_parameters.restart,
        this->simulation_parameters.boundary_conditions.periodic_boundaries,
        this->simulation_parameters.mortar_parameters);
      // Create and initialize mapping cache
      this->mapping_cache =
        std::make_shared<MappingQCache<dim>>(this->velocity_fem_degree);
      this->rotate_rotor_mapping(true);
    }
  else
    read_mesh_and_manifolds(
      *this->triangulation,
      this->simulation_parameters.mesh,
      this->simulation_parameters.manifolds_parameters,
      this->simulation_parameters.restart_parameters.restart,
      this->simulation_parameters.boundary_conditions.periodic_boundaries);

  this->computing_timer.leave_subsection("Read mesh and manifolds");

  this->setup_dofs();
  this->enable_dynamic_zero_constraints_fd();
  this->box_refine_mesh(this->simulation_parameters.restart_parameters.restart);
  this->set_initial_condition(
    this->simulation_parameters.initial_condition->type,
    this->simulation_parameters.restart_parameters.restart);
  this->update_multiphysics_time_average_solution();

  while (this->simulation_control->integrate())
    {
      // We allow the physics to update their forcing and boundary conditions
      // according to their own parameters
      this->update_forcing_and_boundary_conditions();
      this->multiphysics->update_boundary_conditions();

      this->simulation_control->print_progression(this->pcout);
      this->dynamic_flow_control();
      this->update_mortar_configuration();

      if (!this->simulation_control->is_at_start())
        NavierStokesBase<dim, GlobalVectorType, IndexSet>::refine_mesh();

      this->define_dynamic_zero_constraints();
      this->iterate();
      this->postprocess(false);
      this->finish_time_step();
    }


  this->finish_simulation();
}


// Pre-compile the 2D and 3D Navier-Stokes solver to ensure that the library is
// valid before we actually compile the solver This greatly helps with debugging
template class FluidDynamicsMatrixBased<2>;
template class FluidDynamicsMatrixBased<3>;
