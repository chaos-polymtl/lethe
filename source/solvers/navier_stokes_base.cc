// SPDX-FileCopyrightText: Copyright (c) 2019-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/bdf.h>
#include <core/grids.h>
#include <core/lethe_grid_tools.h>
#include <core/mesh_controller.h>
#include <core/mortar_coupling_manager.h>
#include <core/sdirk_stage_data.h>
#include <core/solutions_output.h>
#include <core/utilities.h>

#include <solvers/flow_control.h>
#include <solvers/navier_stokes_base.h>
#include <solvers/postprocessing_cfd.h>
#include <solvers/postprocessing_velocities.h>
#include <solvers/postprocessors.h>
#include <solvers/solid_constraints.h>
#include <solvers/stabilization.h>

#include <deal.II/distributed/fully_distributed_tria.h>
#include <deal.II/distributed/grid_refinement.h>

#include <deal.II/dofs/dof_renumbering.h>

#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_q_bubbles.h>
#include <deal.II/fe/fe_simplex_p.h>
#include <deal.II/fe/fe_values.h>

#include <deal.II/grid/tria_iterator.h>

#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/data_out_faces.h>
#include <deal.II/numerics/data_out_resample.h>
#include <deal.II/numerics/error_estimator.h>
#include <deal.II/numerics/matrix_tools.h>
#include <deal.II/numerics/solution_transfer.h>
#include <deal.II/numerics/vector_tools.h>

#include <deal.II/opencascade/manifold_lib.h>
#include <deal.II/opencascade/utilities.h>

#include <sys/stat.h>

#include <string>

/*
 * Constructor for the Navier-Stokes base class
 */
template <int dim, typename VectorType, typename DofsType>
NavierStokesBase<dim, VectorType, DofsType>::NavierStokesBase(
  SimulationParameters<dim>     &p_nsparam,
  const FluidDynamicsFormulation fluid_dynamics_formulation)
  : PhysicsSolver<VectorType>(
      p_nsparam.physics_solving_strategy.at(PhysicsID::fluid_dynamics))
  , mpi_communicator(MPI_COMM_WORLD)
  , n_mpi_processes(Utilities::MPI::n_mpi_processes(mpi_communicator))
  , this_mpi_process(Utilities::MPI::this_mpi_process(mpi_communicator))
  , dof_handler()
  , computing_timer(this->mpi_communicator,
                    this->pcout,
                    TimerOutput::never,
                    TimerOutput::wall_times)
  , simulation_parameters(p_nsparam)
  , flow_control(simulation_parameters.flow_control)
  , checkpoint_controller(simulation_parameters.restart_parameters)
  , velocity_fem_degree(p_nsparam.fem_parameters.velocity_degree)
  , pressure_fem_degree(p_nsparam.fem_parameters.pressure_degree)
  , number_quadrature_points(p_nsparam.fem_parameters.velocity_degree + 1)
  , mesh_controller(p_nsparam.mesh_adaptation.maximum_number_elements)
{
  if (simulation_parameters.mesh.simplex)
    {
      // for simplex meshes
      const FE_SimplexP<dim> velocity_fe(
        p_nsparam.fem_parameters.velocity_degree);
      const FE_SimplexP<dim> pressure_fe(
        p_nsparam.fem_parameters.pressure_degree);
      fe = std::make_shared<FESystem<dim>>(velocity_fe, dim, pressure_fe, 1);

      AssertThrow(
        !p_nsparam.fem_parameters.enable_bubble_function_velocity ||
          !p_nsparam.fem_parameters.enable_bubble_function_pressure,
        ExcMessage(
          "Bubble enrichment functions are not compatible with simplex meshes."));

      mapping = std::make_shared<MappingFE<dim>>(velocity_fe);
      cell_quadrature =
        std::make_shared<QGaussSimplex<dim>>(number_quadrature_points);
      face_quadrature =
        std::make_shared<QGaussSimplex<dim - 1>>(number_quadrature_points);
      triangulation =
        std::make_shared<parallel::fullydistributed::Triangulation<dim>>(
          this->mpi_communicator);
      dof_handler = std::make_shared<DoFHandler<dim>>(*this->triangulation);
    }
  else
    {
      // Usual case, for quad/hex meshes
      std::shared_ptr<FiniteElement<dim>> fe_u;
      std::shared_ptr<FiniteElement<dim>> fe_p;

      if (p_nsparam.fem_parameters.enable_bubble_function_velocity)
        fe_u = std::make_shared<FE_Q_Bubbles<dim>>(
          p_nsparam.fem_parameters.velocity_degree);
      else
        fe_u =
          std::make_shared<FE_Q<dim>>(p_nsparam.fem_parameters.velocity_degree);

      if (p_nsparam.fem_parameters.enable_bubble_function_pressure)
        fe_p = std::make_shared<FE_Q_Bubbles<dim>>(
          p_nsparam.fem_parameters.pressure_degree);
      else
        fe_p =
          std::make_shared<FE_Q<dim>>(p_nsparam.fem_parameters.pressure_degree);

      fe              = std::make_shared<FESystem<dim>>(*fe_u, dim, *fe_p, 1);
      mapping         = std::make_shared<MappingQ<dim>>(velocity_fem_degree);
      cell_quadrature = std::make_shared<QGauss<dim>>(number_quadrature_points);
      face_quadrature =
        std::make_shared<QGauss<dim - 1>>(number_quadrature_points);
      triangulation =
        std::make_shared<parallel::distributed::Triangulation<dim>>(
          this->mpi_communicator,
          Triangulation<dim>::limit_level_difference_at_vertices,
          (p_nsparam.linear_solver.at(fluid_dynamics).preconditioner ==
           Parameters::LinearSolver::PreconditionerType::lsmg) ?
            parallel::distributed::Triangulation<
              dim>::construct_multigrid_hierarchy :
            parallel::distributed::Triangulation<dim>::default_setting);
      dof_handler = std::make_shared<DoFHandler<dim>>(*this->triangulation);
    }

  this->pcout.set_condition(
    Utilities::MPI::this_mpi_process(this->mpi_communicator) == 0);

  // Initialize solution shared_ptr
  present_solution = std::make_shared<VectorType>();

  // Check if the output directory exists
  std::string output_dir_name =
    simulation_parameters.simulation_control.output_folder;
  struct stat buffer;

  // If output directory does not exist, create it
  if (Utilities::MPI::this_mpi_process(this->mpi_communicator) == 0)
    {
      if (stat(output_dir_name.c_str(), &buffer) != 0)
        {
          create_output_folder(output_dir_name);
        }
    }

  if (simulation_parameters.simulation_control.method ==
      Parameters::SimulationControl::TimeSteppingMethod::steady)
    simulation_control = std::make_shared<SimulationControlSteady>(
      simulation_parameters.simulation_control);
  else if (simulation_parameters.simulation_control.method ==
           Parameters::SimulationControl::TimeSteppingMethod::steady_bdf)
    {
      simulation_control = std::make_shared<SimulationControlAdjointSteady>(
        simulation_parameters.simulation_control);
    }
  else
    {
      simulation_control = std::make_shared<SimulationControlTransient>(
        simulation_parameters.simulation_control);
    }

  // Provide the simulation control object to the physical property manager
  simulation_parameters.physical_properties_manager.provide_simulation_control(
    simulation_control);

  multiphysics =
    std::make_shared<MultiphysicsInterface<dim>>(simulation_parameters,
                                                 triangulation,
                                                 simulation_control,
                                                 this->pcout,
                                                 fluid_dynamics_formulation);

  // If mortar is enabled, we need to change one default parameter of the
  // function that computes normal vectors. In this case, we cannot use the
  // manifold to compute them, since it leads to issues at the mortar interface.
  // Hence we use the mapping instead.
  this->use_manifold_for_normal = true;
  if (this->simulation_parameters.mortar_parameters.enable)
    this->use_manifold_for_normal = false;

  // The rotor position of the mortar method is only updated once per time
  // step, whereas the stages of an SDIRK method require it at the stage times.
  AssertThrow(!(this->simulation_parameters.mortar_parameters.enable &&
                this->simulation_control->is_sdirk()),
              ExcMessage("SDIRK time-stepping methods are not supported with "
                         "the mortar method. Use a BDF method instead."));

  if (this->simulation_control->is_sdirk())
    {
      // Pre-allocate memory for the previous k_j solutions using the number of
      // stages of the method
      sdirk_vectors.previous_k_j_solutions.resize(
        SimulationControl::get_number_of_stages(
          this->simulation_control->get_assembly_method()));
    }
  // Pre-allocate memory for the previous solutions using the information
  // of the BDF schemes
  previous_solutions = std::make_shared<std::vector<VectorType>>(
    maximum_number_of_previous_solutions());

  // Get the exact solution from the parser
  exact_solution = &simulation_parameters.analytical_solution->uvwp;

  // If there is a forcing function, get it from the parser
  forcing_function = simulation_parameters.source_term.navier_stokes_source;

  if (this->simulation_parameters.post_processing
        .calculate_average_velocities ||
      this->simulation_parameters.initial_condition->type ==
        Parameters::FluidDynamicsInitialConditionType::average_velocity_profile)
    average_velocities =
      std::make_shared<AverageVelocities<dim, VectorType, DofsType>>(
        *dof_handler);

  this->pcout << "Running on "
              << Utilities::MPI::n_mpi_processes(this->mpi_communicator)
              << " MPI rank(s)..." << std::endl;

  this->pcout << std::setprecision(
                   simulation_parameters.simulation_control.log_precision)
              << std::scientific;
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::dynamic_flow_control()
{
  if (simulation_parameters.flow_control.enable_flow_control &&
      simulation_parameters.simulation_control.method !=
        Parameters::SimulationControl::TimeSteppingMethod::steady)
    {
      // Calculate the average velocity
      double average_velocity = calculate_average_velocity(
        *this->dof_handler,
        *this->present_solution,
        simulation_parameters.flow_control.boundary_flow_id,
        *this->face_quadrature,
        *this->get_mapping());

      this->flow_control.calculate_beta(
        average_velocity,
        simulation_control->get_time_step(),
        simulation_control->get_iteration_number());

      // Showing results
      if (simulation_parameters.flow_control.verbosity ==
            Parameters::Verbosity::verbose &&
          simulation_control->get_iteration_number() > 0 &&
          this->this_mpi_process == 0)
        {
          announce_string(this->pcout, "Flow control summary");
          this->pcout << "Space-average velocity: " << average_velocity
                      << std::endl;
          this->pcout
            << "Beta force:  "
            << flow_control
                 .get_beta()[simulation_parameters.flow_control.flow_direction]
            << std::endl;
        }
    }
}

template <int dim, typename VectorType, typename DofsType>
bool
NavierStokesBase<dim, VectorType, DofsType>::check_existance_of_bc(
  BoundaryConditions::FluidDynamicsBoundaryType bc)
{
  bool bc_exist = false;
  // Loop over the boundary to check if they need assembler on their face.
  for (auto const &[id, type] :
       this->simulation_parameters.boundary_conditions.type)
    {
      if (type == bc)
        bc_exist = true;
    }
  return bc_exist;
}


// This is a primitive first implementation that could be greatly improved by
// doing a single pass instead of N boundary passes
template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::postprocessing_forces(
  const VectorType &evaluation_point)
{
  TimerOutput::Scope t(this->computing_timer, "Calculate forces");

  this->forces_on_boundaries =
    calculate_forces(*this->dof_handler,
                     evaluation_point,
                     simulation_parameters.physical_properties_manager,
                     simulation_parameters.boundary_conditions,
                     *this->face_quadrature,
                     *this->get_mapping());

  if (simulation_parameters.forces_parameters.verbosity ==
        Parameters::Verbosity::verbose &&
      this->this_mpi_process == 0)
    {
      std::cout << std::endl;
      std::string independent_column_names = "Boundary ID";

      std::vector<std::string> dependent_column_names;
      dependent_column_names.emplace_back("f_x");
      dependent_column_names.emplace_back("f_y");
      if (dim == 3)
        dependent_column_names.emplace_back("f_z");
      dependent_column_names.emplace_back("f_xv");
      dependent_column_names.emplace_back("f_yv");
      if (dim == 3)
        dependent_column_names.emplace_back("f_zv");
      dependent_column_names.emplace_back("f_xp");
      dependent_column_names.emplace_back("f_yp");
      if (dim == 3)
        dependent_column_names.emplace_back("f_zp");

      std::vector<unsigned int> boundary_ids =
        extract_keys_from_map(simulation_parameters.boundary_conditions.type);

      std::vector<Tensor<1, dim>> total_forces =
        extract_values_from_map(this->forces_on_boundaries[0]);

      std::vector<Tensor<1, dim>> viscous_forces =
        extract_values_from_map(this->forces_on_boundaries[1]);

      std::vector<Tensor<1, dim>> pressure_forces =
        extract_values_from_map(this->forces_on_boundaries[2]);

      std::vector<std::vector<Tensor<1, dim>>> all_forces{total_forces,
                                                          viscous_forces,
                                                          pressure_forces};

      TableHandler table = make_table_scalars_tensors(
        boundary_ids,
        independent_column_names,
        all_forces,
        dependent_column_names,
        this->simulation_parameters.simulation_control.log_precision,
        true);

      std::cout << "+------------------------------------------+" << std::endl;
      std::cout << "|  Force summary                           |" << std::endl;
      std::cout << "+------------------------------------------+" << std::endl;
      table.write_text(std::cout);
    }

  for (auto const &[id, type] : simulation_parameters.boundary_conditions.type)
    {
      if (simulation_control->is_steady())
        {
          this->forces_tables[id].add_value(
            "cells", this->triangulation->n_global_active_cells());
        }
      else
        {
          this->forces_tables[id].add_value(
            "time", simulation_control->get_current_time());
          this->forces_tables[id].set_precision(
            "time", simulation_parameters.forces_parameters.output_precision);
        }

      this->forces_tables[id].add_value("f_x",
                                        this->forces_on_boundaries[0][id][0]);
      this->forces_tables[id].add_value("f_y",
                                        this->forces_on_boundaries[0][id][1]);
      if (dim == 3)
        this->forces_tables[id].add_value("f_z",
                                          this->forces_on_boundaries[0][id][2]);
      else
        this->forces_tables[id].add_value("f_z", 0.);

      this->forces_tables[id].add_value("f_xv",
                                        this->forces_on_boundaries[1][id][0]);
      this->forces_tables[id].add_value("f_yv",
                                        this->forces_on_boundaries[1][id][1]);
      if (dim == 3)
        this->forces_tables[id].add_value("f_zv",
                                          this->forces_on_boundaries[1][id][2]);
      else
        this->forces_tables[id].add_value("f_zv", 0.);

      this->forces_tables[id].add_value("f_xp",
                                        this->forces_on_boundaries[2][id][0]);
      this->forces_tables[id].add_value("f_yp",
                                        this->forces_on_boundaries[2][id][1]);
      if (dim == 3)
        this->forces_tables[id].add_value("f_zp",
                                          this->forces_on_boundaries[2][id][2]);
      else
        this->forces_tables[id].add_value("f_zp", 0.);

      // Precision
      this->forces_tables[id].set_precision(
        "f_x", simulation_parameters.forces_parameters.output_precision);
      this->forces_tables[id].set_precision(
        "f_y", simulation_parameters.forces_parameters.output_precision);
      this->forces_tables[id].set_precision(
        "f_z", simulation_parameters.forces_parameters.output_precision);

      this->forces_tables[id].set_precision(
        "f_xv", simulation_parameters.forces_parameters.output_precision);
      this->forces_tables[id].set_precision(
        "f_yv", simulation_parameters.forces_parameters.output_precision);
      this->forces_tables[id].set_precision(
        "f_zv", simulation_parameters.forces_parameters.output_precision);

      this->forces_tables[id].set_precision(
        "f_xp", simulation_parameters.forces_parameters.output_precision);
      this->forces_tables[id].set_precision(
        "f_yp", simulation_parameters.forces_parameters.output_precision);
      this->forces_tables[id].set_precision(
        "f_zp", simulation_parameters.forces_parameters.output_precision);
    }
}


template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::postprocessing_torques(
  const VectorType &evaluation_point)
{
  TimerOutput::Scope t(this->computing_timer, "Calculate torques");

  std::map<types::boundary_id, Tensor<1, 3>> torques_on_boundaries =
    calculate_torques(*this->dof_handler,
                      evaluation_point,
                      simulation_parameters.physical_properties_manager,
                      simulation_parameters.boundary_conditions,
                      *this->face_quadrature,
                      *this->get_mapping());

  if (simulation_parameters.forces_parameters.verbosity ==
        Parameters::Verbosity::verbose &&
      this->this_mpi_process == 0)
    {
      this->pcout << std::endl;
      std::string independent_column_names = "Boundary ID";

      std::vector<std::string> dependent_column_names;
      dependent_column_names.emplace_back("T_x");
      dependent_column_names.emplace_back("T_y");
      dependent_column_names.emplace_back("T_z");

      std::vector<unsigned int> boundary_ids =
        extract_keys_from_map(simulation_parameters.boundary_conditions.type);
      std::vector<Tensor<1, 3>> torques =
        extract_values_from_map(torques_on_boundaries);

      TableHandler table = make_table_scalars_tensors(
        boundary_ids,
        independent_column_names,
        torques,
        dependent_column_names,
        this->simulation_parameters.simulation_control.log_precision,
        true);

      std::cout << "+------------------------------------------+" << std::endl;
      std::cout << "|  Torque summary                          |" << std::endl;
      std::cout << "+------------------------------------------+" << std::endl;
      table.write_text(std::cout);
    }

  for (auto const &[boundary_id, type] :
       simulation_parameters.boundary_conditions.type)
    {
      if (simulation_control->is_steady())
        {
          this->torques_tables[boundary_id].add_value(
            "cells", this->triangulation->n_global_active_cells());
        }
      else
        {
          this->torques_tables[boundary_id].add_value(
            "time", simulation_control->get_current_time());
          this->torques_tables[boundary_id].set_precision(
            "time", simulation_parameters.forces_parameters.output_precision);
        }
      this->torques_tables[boundary_id].add_value(
        "T_x", torques_on_boundaries[boundary_id][0]);
      this->torques_tables[boundary_id].add_value(
        "T_y", torques_on_boundaries[boundary_id][1]);
      this->torques_tables[boundary_id].add_value(
        "T_z", torques_on_boundaries[boundary_id][2]);

      // Precision
      this->torques_tables[boundary_id].set_precision(
        "T_x", simulation_parameters.forces_parameters.output_precision);
      this->torques_tables[boundary_id].set_precision(
        "T_y", simulation_parameters.forces_parameters.output_precision);
      this->torques_tables[boundary_id].set_precision(
        "T_z", simulation_parameters.forces_parameters.output_precision);
    }
}


template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::finish_simulation_fd()
{
  if (simulation_parameters.forces_parameters.calculate_force)
    this->write_output_forces();

  if (simulation_parameters.forces_parameters.calculate_torque)
    this->write_output_torques();

  if (simulation_parameters.analytical_solution->calculate_error())
    {
      if (simulation_parameters.simulation_control.method ==
          Parameters::SimulationControl::TimeSteppingMethod::steady)
        {
          error_table.set_scientific("error_pressure", true);
          error_table.omit_column_from_convergence_rate_evaluation("cells");
          error_table.evaluate_all_convergence_rates(
            ConvergenceTable::reduction_rate_log2);
        }
      error_table.set_scientific("error_velocity", true);

      if (this->this_mpi_process == 0)
        {
          std::string filename =
            simulation_parameters.simulation_control.output_folder +
            simulation_parameters.analytical_solution->get_filename() + ".dat";
          std::ofstream output(filename.c_str());
          error_table.write_text(output);
          std::vector<std::string> sub_columns;
          if (simulation_parameters.simulation_control.method ==
              Parameters::SimulationControl::TimeSteppingMethod::steady)
            {
              sub_columns.emplace_back("cells");
              sub_columns.emplace_back("error_velocity");
              sub_columns.emplace_back("error_pressure");
              error_table.set_precision(
                "error_pressure", simulation_control->get_log_precision());
              error_table.set_column_order(sub_columns);
            }
          error_table.set_precision("error_velocity",
                                    simulation_control->get_log_precision());

          error_table.write_text(std::cout);
        }
    }

  if (this->simulation_parameters.timer.type == Parameters::Timer::Type::end)
    {
      announce_string(this->pcout, "Fluid Dynamics");
      this->pcout << std::defaultfloat;
      this->computing_timer.print_summary();
      this->pcout << std::scientific;
    }
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::percolate_time_vectors_fd()
{
  for (unsigned int i = previous_solutions->size() - 1; i > 0; --i)
    {
      (*previous_solutions)[i] = (*previous_solutions)[i - 1];
    }
  (*previous_solutions)[0] = *this->present_solution;
}


template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::finish_time_step()
{
  if (simulation_parameters.simulation_control.method !=
      Parameters::SimulationControl::TimeSteppingMethod::steady)
    {
      TimerOutput::Scope t(this->computing_timer,
                           "Calculate CFL and percolate time vectors");

      percolate_time_vectors_fd();
      const double CFL = calculate_CFL(*this->dof_handler,
                                       *this->present_solution,
                                       simulation_control->get_time_step(),
                                       *this->cell_quadrature,
                                       *this->get_mapping());
      this->simulation_control->set_CFL(CFL);
    }
  if (simulation_control->get_iteration_number() != 0 &&
      this->checkpoint_controller.is_checkpoint_time_step(
        *simulation_control,
        simulation_control->is_at_end(),
        this->mpi_communicator))
    {
      this->write_checkpoint();
      this->checkpoint_controller.write(
        this->simulation_parameters.simulation_control.output_folder +
          this->simulation_parameters.restart_parameters.filename,
        this->mpi_communicator);
    }

  if (this->simulation_parameters.timer.type ==
      Parameters::Timer::Type::iteration)
    {
      announce_string(this->pcout, "Fluid Dynamics");
      this->pcout << std::defaultfloat;
      this->computing_timer.print_summary();
      this->pcout << std::scientific;
      this->computing_timer.reset();

      multiphysics->output_per_iteration_timer();
    }
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::multi_stage_preresolution(
  unsigned int,
  Parameters::SimulationControl::TimeSteppingMethod)
{}


template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::multi_stage_postresolution(
  unsigned int,
  Parameters::SimulationControl::TimeSteppingMethod,
  double)
{}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::update_multi_stage_solution(double)
{}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::
  set_specified_fluid_dynamics_solution()
{
  if (this->simulation_parameters.initial_condition->type ==
      Parameters::FluidDynamicsInitialConditionType::average_velocity_profile)
    {
      // We get the solution via the average solution
      this->local_evaluation_point =
        *this->average_velocities->get_average_velocities();
      *this->present_solution = this->local_evaluation_point;
    }
  else
    {
      // We get the solution via an initial condition
      this->simulation_parameters.initial_condition->uvwp.set_time(
        this->simulation_control->get_current_time());
      set_initial_condition_fd(
        this->simulation_parameters.initial_condition->type);
    }
}

// Do an iteration with the NavierStokes Solver
// Handles the fact that we may or may not be at a first
// iteration with the solver and sets the initial condition
template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::iterate()
{
  // Solve and percolate the auxiliary physics that should be treated
  // BEFORE the fluid dynamics
  multiphysics->solve(false, simulation_parameters.simulation_control.method);
  multiphysics->percolate_time_vectors(false);

  if (simulation_parameters.multiphysics.fluid_dynamics)
    {
      const auto method    = this->simulation_control->get_assembly_method();
      const auto time_step = this->simulation_control->get_time_step();
      const unsigned int n_stages =
        SimulationControl::get_number_of_stages(method);

      // For a multi-stage method, the Butcher tableau provides the time of
      // each stage, and the sum of b_i * k_i is reset at each time step.
      const SDIRKTable table =
        (n_stages > 1) ? sdirk_table(method) : SDIRKTable();
      if (n_stages > 1)
        this->sdirk_vectors.local_sum_bi_ki = 0;

      for (unsigned int stage = 0; stage < n_stages; ++stage)
        {
          if (simulation_parameters.physics_solving_strategy
                  .at(PhysicsID::fluid_dynamics)
                  .verbosity != Parameters::Verbosity::quiet ||
              simulation_parameters.linear_solver.at(PhysicsID::fluid_dynamics)
                  .verbosity != Parameters::Verbosity::quiet)
            announce_string(this->pcout, "Fluid Dynamics");

          if (n_stages > 1)
            {
              // The forcing and the boundary conditions of a stage are
              // evaluated at the time of the stage t_n + c_i * dt.
              this->simulation_control->set_stage_time(table.c[stage]);
              this->update_forcing_and_boundary_conditions();

              // For SDIRK, some variables need to be updated before solving the
              // non-linear system.
              multi_stage_preresolution(stage, method);
            }

          PhysicsSolver<VectorType>::solve_governing_system();

          if (n_stages > 1)
            {
              // For SDIRK, some variables need to be updated after solving the
              // non-linear system.
              multi_stage_postresolution(stage, method, time_step);
            }
        }

      if (n_stages > 1)
        {
          // For SDIRK, the solution is not directly computed with the
          // non-linear solver. Once we looped over all the stages, we restore
          // the time to t_{n+1}, update the present_solution vector and
          // re-impose the forcing and boundary conditions at t_{n+1}.
          this->simulation_control->end_stages();
          update_multi_stage_solution(time_step);
          this->update_forcing_and_boundary_conditions();
        }

      // If the physics need to be solved after the physics, the matrix free
      // solver requires to update the value here. This is due to the
      // different type of vectors.
      if (this->multiphysics->get_active_physics().size() > 1)
        {
          this->update_solutions_for_multiphysics();
        }
    }
  else
    {
      // Fluid dynamics is not to be solved, but rather specified. Update
      // condition and move on.
      this->set_specified_fluid_dynamics_solution();
    }

  // Solve and percolate the auxiliary physics that should be treated
  // AFTER the fluid dynamics
  multiphysics->solve(true, simulation_parameters.simulation_control.method);
  // Dear future Bruno, percolating auxiliary physics before fluid
  // dynamics is necessary because of the checkpointing mechanism. You
  // spent an evening debugging this, trust me.
  multiphysics->percolate_time_vectors(true);
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::
  update_forcing_and_boundary_conditions()
{
  if (this->forcing_function)
    this->forcing_function->set_time(
      this->simulation_control->get_current_time());

  this->update_boundary_conditions();
}


template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::
  enable_dynamic_zero_constraints_fd()
{
  if (!this->simulation_parameters.constrain_solid_domain.enable)
    return;

  // Initialize StasisConstraintWithTemperature structs for each constraint
  for (unsigned int c_id = 0;
       c_id <
       this->simulation_parameters.constrain_solid_domain.number_of_constraints;
       c_id++)
    {
      StasisConstraintWithTemperature stasis_constraint_struct(
        this->simulation_parameters.constrain_solid_domain.fluid_ids[c_id],
        this->simulation_parameters.constrain_solid_domain
          .temperature_min_values[c_id],
        this->simulation_parameters.constrain_solid_domain
          .temperature_max_values[c_id],
        this->simulation_parameters.constrain_solid_domain
          .filtered_phase_indicator_tolerance[c_id]);
      this->stasis_constraint_structs.emplace_back(stasis_constraint_struct);
    }

  // For temperature-dependent constraints
  const DoFHandler<dim> &dof_handler_ht =
    this->multiphysics->get_dof_handler(PhysicsID::heat_transfer);

  this->fe_values_temperature =
    std::make_shared<FEValues<dim>>(*this->get_mapping(),
                                    dof_handler_ht.get_fe(),
                                    *this->cell_quadrature,
                                    update_values);

  // For CLS simulations
  if (this->simulation_parameters.multiphysics.CLS)
    {
      const DoFHandler<dim> &dof_handler_cls =
        this->multiphysics->get_dof_handler(PhysicsID::heat_transfer);

      this->fe_values_cls =
        std::make_shared<FEValues<dim>>(*this->get_mapping(),
                                        dof_handler_cls.get_fe(),
                                        *this->cell_quadrature,
                                        update_values);
    }
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::refine_mesh()
{
  if (this->simulation_control->is_refinement_step(
        this->simulation_parameters.mesh_adaptation))
    {
      if (this->simulation_parameters.mesh_adaptation.type ==
          Parameters::MeshAdaptation::Type::adaptive)
        refine_mesh_adaptive();

      else if (this->simulation_parameters.mesh_adaptation.type ==
               Parameters::MeshAdaptation::Type::uniform)
        refine_mesh_uniform();
    }
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::box_refine_mesh(const bool restart)
{
  if (restart)
    {
      return;
    }

  for (unsigned int i_box = 0;
       i_box < this->simulation_parameters.mesh_box_refinement
                 ->number_of_refinement_boxes;
       ++i_box)
    {
      // Read the mesh that defines the box. Any mesh type supported by Lethe
      // can be used, including the built-in 'lethe' grids.
      Triangulation<dim> box_to_refine;
      build_refinement_box_triangulation(
        (*this->simulation_parameters.mesh_box_refinement
            ->refinement_boxes_meshes)[i_box],
        box_to_refine);

      // Refine the number of time needed
      for (unsigned int i = 0;
           i < this->simulation_parameters.mesh_box_refinement
                 ->box_additional_refinements[i_box];
           ++i)
        {
          if (dynamic_cast<parallel::distributed::Triangulation<dim> *>(
                this->triangulation.get()) == nullptr)
            return;

          auto &tria =
            *dynamic_cast<parallel::distributed::Triangulation<dim> *>(
              this->triangulation.get());

          // Time monitoring
          TimerOutput::Scope t(this->computing_timer, "Box refine");
          this->pcout << "Initial refinement in box " << i_box << " - Step  "
                      << i + 1 << " of "
                      << this->simulation_parameters.mesh_box_refinement
                           ->box_additional_refinements[i_box]
                      << std::endl;


          auto &present_solution = *this->present_solution;

          // Find all the cells of the principal mesh that are partially
          // contained inside the box mesh and set them up for refinement.
          LetheGridTools::flag_cells_in_refinement_box(*this->dof_handler,
                                                       box_to_refine);

          tria.prepare_coarsening_and_refinement();

          // Solution transfer objects for all the solutions
          SolutionTransfer<dim, VectorType> solution_transfer(
            *this->dof_handler, true);
          std::vector<SolutionTransfer<dim, VectorType>>
            previous_solutions_transfer;
          // Important to reserve to prevent pointer dangling
          previous_solutions_transfer.reserve(previous_solutions->size());
          for (unsigned int p = 0; p < previous_solutions->size(); ++p)
            {
              previous_solutions_transfer.emplace_back(
                SolutionTransfer<dim, VectorType>(*this->dof_handler, true));
              if constexpr (std::is_same_v<
                              VectorType,
                              LinearAlgebra::distributed::Vector<double>>)
                (*previous_solutions)[p].update_ghost_values();
              previous_solutions_transfer[p]
                .prepare_for_coarsening_and_refinement(
                  (*previous_solutions)[p]);
            }

          if constexpr (std::is_same_v<
                          VectorType,
                          LinearAlgebra::distributed::Vector<double>>)
            present_solution.update_ghost_values();
          solution_transfer.prepare_for_coarsening_and_refinement(
            present_solution);

          multiphysics->prepare_for_mesh_adaptation();
          if (this->average_velocities_are_enabled())
            average_velocities->prepare_for_mesh_adaptation();

          tria.execute_coarsening_and_refinement();
          this->setup_dofs();

          // Set up the vectors for the transfer
          VectorType tmp = init_temporary_vector();

          // Interpolate the solution at time and previous time
          solution_transfer.interpolate(tmp);

          // Distribute constraints
          auto &nonzero_constraints = this->nonzero_constraints;
          nonzero_constraints.distribute(tmp);

          // Fix on the new mesh
          present_solution = tmp;

          for (unsigned int i = 0; i < previous_solutions->size(); ++i)
            {
              VectorType tmp_previous_solution = init_temporary_vector();
              previous_solutions_transfer[i].interpolate(tmp_previous_solution);
              nonzero_constraints.distribute(tmp_previous_solution);
              (*previous_solutions)[i] = tmp_previous_solution;
            }

          multiphysics->post_mesh_adaptation();
          if (this->average_velocities_are_enabled())
            average_velocities->post_mesh_adaptation();
        }
    }
}


template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::refine_mesh_adaptive()
{
  if (dynamic_cast<parallel::distributed::Triangulation<dim> *>(
        this->triangulation.get()) == nullptr)
    return;

  auto &tria = *dynamic_cast<parallel::distributed::Triangulation<dim> *>(
    this->triangulation.get());

  // If mortar is enabled, connect mortar cell weight signals for load balancing
  this->connect_mortar_weight_signals();

  // Time monitoring
  TimerOutput::Scope t(this->computing_timer, "Refine");

  Vector<float> estimated_error_per_cell(tria.n_active_cells());
  const FEValuesExtractors::Vector velocity(0);
  const FEValuesExtractors::Scalar pressure(dim);
  auto                            &present_solution = *this->present_solution;
  VectorType                       locally_relevant_solution;
  locally_relevant_solution.reinit(this->locally_owned_dofs,
                                   this->locally_relevant_dofs,
                                   this->mpi_communicator);
  locally_relevant_solution = *this->present_solution;
  locally_relevant_solution.update_ghost_values();

  // Global flags
  // Their dimension is consistent with the dimension returned by
  // save_refine_flags(), in order to be able to use load_refine_flags()
  std::vector<bool> global_refine_flags(dim * tria.n_active_cells(), false);
  std::vector<bool> global_coarsen_flags(dim * tria.n_active_cells(), false);

  bool         first_variable(true);
  const double coarsening_factor = mesh_controller.calculate_coarsening_factor(
    this->triangulation->n_global_active_cells());

  unsigned int maximal_number_of_elements =
    this->simulation_parameters.mesh_adaptation.maximum_number_elements;
  // Override the maximal number of elements if the controller is used. The
  // controller will find a coarsening_factor that respects the user-defined
  // maximal_number_of_elements.
  if (this->simulation_parameters.mesh_adaptation.mesh_controller_is_enabled)
    maximal_number_of_elements = INT_MAX;

  for (const std::pair<const Variable, Parameters::MultipleAdaptationParameters>
         &ivar : this->simulation_parameters.mesh_adaptation.variables)
    {
      Parameters::MultipleAdaptationParameters::ErrorEstimator
             error_indicator_type   = ivar.second.error_estimator;
      double ivar_coarsening_factor = ivar.second.coarsening_fraction;
      if (this->simulation_parameters.mesh_adaptation
            .mesh_controller_is_enabled)
        ivar_coarsening_factor = coarsening_factor;

      if (ivar.first == Variable::pressure)
        {
          AssertThrow(
            error_indicator_type ==
              Parameters::MultipleAdaptationParameters::ErrorEstimator::kelly,
            ExcMessage(
              "For the pressure variable, only the Kelly error estimator is "
              "available."));

          KellyErrorEstimator<dim>::estimate(
            *this->get_mapping(),
            *this->dof_handler,
            *this->face_quadrature,
            typename std::map<types::boundary_id,
                              const Function<dim, double> *>(),
            locally_relevant_solution,
            estimated_error_per_cell,
            this->fe->component_mask(pressure));
        }
      else if (ivar.first == Variable::velocity)
        {
          using ErrorEstimator =
            Parameters::MultipleAdaptationParameters::ErrorEstimator;
          if (error_indicator_type == ErrorEstimator::kelly)
            KellyErrorEstimator<dim>::estimate(
              *this->get_mapping(),
              *this->dof_handler,
              *this->face_quadrature,
              typename std::map<types::boundary_id,
                                const Function<dim, double> *>(),
              locally_relevant_solution,
              estimated_error_per_cell,
              this->fe->component_mask(velocity));
          else if (error_indicator_type == ErrorEstimator::residual ||
                   error_indicator_type == ErrorEstimator::vms)
            estimate_velocity_error_from_residual(error_indicator_type,
                                                  locally_relevant_solution,
                                                  estimated_error_per_cell);
          else
            AssertThrow(false,
                        ExcMessage(
                          "For the velocity variable, only the kelly, "
                          "residual and vms error estimators are available."));
        }
      else
        {
          // refine_mesh on an auxiliary physic parameter
          multiphysics->compute_error_estimate(ivar, estimated_error_per_cell);
        }

      if (this->simulation_parameters.mesh_adaptation.fractionType ==
          Parameters::MeshAdaptation::FractionType::number)
        parallel::distributed::GridRefinement::refine_and_coarsen_fixed_number(
          tria,
          estimated_error_per_cell,
          ivar.second.refinement_fraction,
          ivar_coarsening_factor,
          maximal_number_of_elements);

      else if (this->simulation_parameters.mesh_adaptation.fractionType ==
               Parameters::MeshAdaptation::FractionType::fraction)
        parallel::distributed::GridRefinement::
          refine_and_coarsen_fixed_fraction(tria,
                                            estimated_error_per_cell,
                                            ivar.second.refinement_fraction,
                                            ivar_coarsening_factor);

      // Remove the flags if the cell is at the boundary and is set as do not
      // touch in the parameter file
      if (this->simulation_parameters.mesh_adaptation
            .is_boundary_refinement_fixed)
        for (const auto &cell : tria.active_cell_iterators())
          if (cell->is_locally_owned())
            {
              if (cell->at_boundary())
                for (const auto &face : cell->face_iterators())
                  {
                    if (std::find(this->simulation_parameters.mesh_adaptation
                                    .boundaries_to_fix.begin(),
                                  this->simulation_parameters.mesh_adaptation
                                    .boundaries_to_fix.end(),
                                  face->boundary_id()) !=
                        this->simulation_parameters.mesh_adaptation
                          .boundaries_to_fix.end())
                      {
                        cell->clear_refine_flag();
                        cell->clear_coarsen_flag();
                      }
                  }
            }

      std::vector<bool> current_refine_flags;
      std::vector<bool> current_coarsen_flags;

      tria.save_refine_flags(current_refine_flags);
      tria.save_coarsen_flags(current_coarsen_flags);

      // Fill global flags
      if (first_variable)
        {
          // special case of the first refinement variable
          global_refine_flags  = current_refine_flags;
          global_coarsen_flags = current_coarsen_flags;

          first_variable = false;
        }
      else
        {
          // for subsequent refinement variables
          for (std::vector<bool>::size_type i = 0;
               i != global_refine_flags.size();
               ++i)
            {
              // refine if at least refinement flag on one variable
              global_refine_flags[i] =
                global_refine_flags[i] || current_refine_flags[i];
            }

          // for subsequent coarsen variables
          for (std::vector<bool>::size_type i = 0;
               i != global_coarsen_flags.size();
               ++i)
            {
              // coarsen if refinement flag on all variables
              global_coarsen_flags[i] =
                global_coarsen_flags[i] && current_coarsen_flags[i];
            }
        }

      // Clear flags in the triangulation
      for (const auto &cell : tria.active_cell_iterators())
        {
          cell->clear_coarsen_flag();
          cell->clear_refine_flag();
        }
    }

  // Load global flags
  tria.load_refine_flags(global_refine_flags);
  tria.load_coarsen_flags(global_coarsen_flags);

  if (tria.n_levels() >
      this->simulation_parameters.mesh_adaptation.maximum_refinement_level)
    for (typename Triangulation<dim>::active_cell_iterator cell =
           tria.begin_active(this->simulation_parameters.mesh_adaptation
                               .maximum_refinement_level);
         cell != tria.end();
         ++cell)
      cell->clear_refine_flag();
  for (typename Triangulation<dim>::active_cell_iterator cell =
         tria.begin_active(this->simulation_parameters.mesh_adaptation
                             .minimum_refinement_level);
       cell !=
       tria.end_active(
         this->simulation_parameters.mesh_adaptation.minimum_refinement_level);
       ++cell)
    cell->clear_coarsen_flag();

  tria.prepare_coarsening_and_refinement();

  // Solution transfer objects for all the solutions
  SolutionTransfer<dim, VectorType> solution_transfer(*this->dof_handler, true);
  std::vector<SolutionTransfer<dim, VectorType>> previous_solutions_transfer;
  // Important to reserve to prevent pointer dangling
  previous_solutions_transfer.reserve(previous_solutions->size());
  for (unsigned int i = 0; i < previous_solutions->size(); ++i)
    {
      previous_solutions_transfer.emplace_back(
        SolutionTransfer<dim, VectorType>(*this->dof_handler, true));
      if constexpr (std::is_same_v<VectorType,
                                   LinearAlgebra::distributed::Vector<double>>)
        (*previous_solutions)[i].update_ghost_values();
      previous_solutions_transfer[i].prepare_for_coarsening_and_refinement(
        (*previous_solutions)[i]);
    }

  if constexpr (std::is_same_v<VectorType,
                               LinearAlgebra::distributed::Vector<double>>)
    present_solution.update_ghost_values();
  solution_transfer.prepare_for_coarsening_and_refinement(present_solution);

  multiphysics->prepare_for_mesh_adaptation();
  if (this->average_velocities_are_enabled())
    average_velocities->prepare_for_mesh_adaptation();

  tria.execute_coarsening_and_refinement();

  // If mortar is enabled, update mapping cache with refined triangulation
  if (this->simulation_parameters.mortar_parameters.enable)
    this->mapping_cache->initialize(*this->mapping, tria);

  setup_dofs();

  // Transfer solution
  transfer_solution(solution_transfer, previous_solutions_transfer);
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::
  estimate_velocity_error_from_residual(
    const Parameters::MultipleAdaptationParameters::ErrorEstimator
                      error_estimator,
    const VectorType &locally_relevant_solution,
    Vector<float>    &estimated_error_per_cell)
{
  using ErrorEstimator =
    Parameters::MultipleAdaptationParameters::ErrorEstimator;
  using TimeSteppingMethod = Parameters::SimulationControl::TimeSteppingMethod;

  // The residual below only holds the steady Navier-Stokes terms of a single
  // Newtonian fluid of constant density.
  const auto &properties_manager =
    this->simulation_parameters.physical_properties_manager;
  const auto &multiphysics_parameters =
    this->simulation_parameters.multiphysics;
  const auto &velocity_sources = this->simulation_parameters.velocity_sources;
  const TimeSteppingMethod time_stepping_method =
    this->simulation_parameters.simulation_control.method;
  const bool residual_is_supported =
    (time_stepping_method == TimeSteppingMethod::steady ||
     time_stepping_method == TimeSteppingMethod::steady_bdf) &&
    properties_manager.get_number_of_fluids() == 1 &&
    !properties_manager.is_non_newtonian() &&
    properties_manager.density_is_constant() && !multiphysics_parameters.CLS &&
    !multiphysics_parameters.cahn_hilliard &&
    !multiphysics_parameters.thermal_buoyancy_force &&
    velocity_sources.rotating_frame_type ==
      Parameters::VelocitySource::RotatingFrameType::none &&
    velocity_sources.permeability_model ==
      Parameters::VelocitySource::PermeabilityModel::none &&
    !this->simulation_parameters.flow_control.enable_flow_control;
  AssertThrow(
    residual_is_supported,
    ExcMessage(
      "The residual and vms error estimators of the velocity require a steady "
      "or steady_bdf simulation of a single Newtonian fluid of constant "
      "density, without CLS, Cahn-Hilliard, thermal buoyancy, velocity "
      "source or flow control. Use the kelly error estimator otherwise."));

  const double kinematic_viscosity =
    properties_manager.get_kinematic_viscosity_scale();
  const FEValuesExtractors::Vector velocity(0);
  const FEValuesExtractors::Scalar pressure(dim);

  // Face term of the residual estimator: jumps of the normal derivative of the
  // velocity. The pressure is continuous, so it has no jump.
  if (error_estimator == ErrorEstimator::residual)
    KellyErrorEstimator<dim>::estimate(
      *this->get_mapping(),
      *this->dof_handler,
      *this->face_quadrature,
      typename std::map<types::boundary_id, const Function<dim, double> *>(),
      locally_relevant_solution,
      estimated_error_per_cell,
      this->fe->component_mask(velocity),
      nullptr,
      numbers::invalid_unsigned_int,
      numbers::invalid_subdomain_id,
      numbers::invalid_material_id,
      KellyErrorEstimator<dim>::Strategy::face_diameter_over_twice_max_degree);
  else
    estimated_error_per_cell = 0.;

  FEValues<dim>      fe_values(*this->get_mapping(),
                          *this->fe,
                          *this->cell_quadrature,
                          update_values | update_gradients | update_hessians |
                            update_quadrature_points | update_JxW_values);
  const unsigned int n_q_points = this->cell_quadrature->size();

  std::vector<Tensor<1, dim>> velocity_values(n_q_points);
  std::vector<Tensor<2, dim>> velocity_gradients(n_q_points);
  std::vector<Tensor<1, dim>> velocity_laplacians(n_q_points);
  std::vector<double>         velocity_divergences(n_q_points);
  std::vector<Tensor<1, dim>> pressure_gradients(n_q_points);
  std::vector<Vector<double>> source_values(n_q_points,
                                            Vector<double>(dim + 1));

  for (const auto &cell : this->dof_handler->active_cell_iterators())
    {
      if (!cell->is_locally_owned())
        continue;

      fe_values.reinit(cell);
      fe_values[velocity].get_function_values(locally_relevant_solution,
                                              velocity_values);
      fe_values[velocity].get_function_gradients(locally_relevant_solution,
                                                 velocity_gradients);
      fe_values[velocity].get_function_laplacians(locally_relevant_solution,
                                                  velocity_laplacians);
      fe_values[velocity].get_function_divergences(locally_relevant_solution,
                                                   velocity_divergences);
      fe_values[pressure].get_function_gradients(locally_relevant_solution,
                                                 pressure_gradients);
      // The matrix-free solver has no forcing function when the source term is
      // disabled: the source values then stay zero.
      if (this->forcing_function)
        this->forcing_function->vector_value_list(
          fe_values.get_quadrature_points(), source_values);

      const double h = compute_cell_diameter<dim>(compute_cell_measure_with_JxW(
                                                    fe_values.get_JxW_values()),
                                                  this->velocity_fem_degree);

      double momentum_residual_norm_square   = 0.;
      double continuity_residual_norm_square = 0.;
      for (unsigned int q = 0; q < n_q_points; ++q)
        {
          Tensor<1, dim> force;
          for (unsigned int d = 0; d < dim; ++d)
            force[d] = source_values[q](d);
          const double mass_source = source_values[q](dim);

          const Tensor<1, dim> momentum_residual =
            velocity_gradients[q] * velocity_values[q] + pressure_gradients[q] -
            kinematic_viscosity * velocity_laplacians[q] - force +
            mass_source * velocity_values[q];
          const double continuity_residual =
            velocity_divergences[q] - mass_source;

          // The VMS subgrid-scale velocity is -tau R_M. The steady tau is
          // used, since the transient one tends to the time step.
          const double momentum_weight =
            error_estimator == ErrorEstimator::vms ?
              Utilities::fixed_power<2>(calculate_navier_stokes_gls_tau_steady(
                velocity_values[q].norm(), kinematic_viscosity, h)) :
              1.;

          momentum_residual_norm_square += momentum_weight *
                                           momentum_residual.norm_square() *
                                           fe_values.JxW(q);
          continuity_residual_norm_square +=
            Utilities::fixed_power<2>(continuity_residual) * fe_values.JxW(q);
        }

      const unsigned int cell_index = cell->active_cell_index();
      if (error_estimator == ErrorEstimator::residual)
        {
          const double face_estimate_square = Utilities::fixed_power<2>(
            kinematic_viscosity * estimated_error_per_cell[cell_index]);
          estimated_error_per_cell[cell_index] = std::sqrt(
            (h * h * momentum_residual_norm_square + face_estimate_square) /
              kinematic_viscosity +
            kinematic_viscosity * continuity_residual_norm_square);
        }
      else
        estimated_error_per_cell[cell_index] =
          std::sqrt(momentum_residual_norm_square);
    }
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::refine_mesh_uniform()
{
  if (this->triangulation->n_global_levels() >
      this->simulation_parameters.mesh_adaptation.maximum_refinement_level)
    return;
  AssertThrow(this->triangulation->all_reference_cells_are_hyper_cube(),
              ExcMessage("Uniform refinement is not supported for "
                         "simplex meshes."));
  TimerOutput::Scope t(this->computing_timer, "Refine");

  // If mortar is enabled, connect mortar cell weight signals for load balancing
  this->connect_mortar_weight_signals();

  // Solution transfer objects for all the solutions
  SolutionTransfer<dim, VectorType> solution_transfer(*this->dof_handler, true);
  SolutionTransfer<dim, VectorType> solution_transfer_m2(*this->dof_handler,
                                                         true);
  SolutionTransfer<dim, VectorType> solution_transfer_m3(*this->dof_handler,
                                                         true);

  if constexpr (std::is_same_v<VectorType,
                               LinearAlgebra::distributed::Vector<double>>)
    present_solution->update_ghost_values();

  solution_transfer.prepare_for_coarsening_and_refinement(
    *this->present_solution);

  std::vector<SolutionTransfer<dim, VectorType>> previous_solutions_transfer;
  // Important to reserve to prevent pointer dangling
  previous_solutions_transfer.reserve(previous_solutions->size());

  for (unsigned int i = 0; i < previous_solutions->size(); ++i)
    {
      previous_solutions_transfer.emplace_back(
        SolutionTransfer<dim, VectorType>(*this->dof_handler, true));

      if constexpr (std::is_same_v<VectorType,
                                   LinearAlgebra::distributed::Vector<double>>)
        (*previous_solutions)[i].update_ghost_values();

      previous_solutions_transfer[i].prepare_for_coarsening_and_refinement(
        (*previous_solutions)[i]);
    }

  multiphysics->prepare_for_mesh_adaptation();
  if (this->average_velocities_are_enabled())
    average_velocities->prepare_for_mesh_adaptation();

  // Refine
  this->triangulation->refine_global(1);

  // If mortar is enabled, update mapping cache with refined triangulation
  if (this->simulation_parameters.mortar_parameters.enable)
    this->mapping_cache->initialize(*this->mapping, *this->triangulation);

  setup_dofs();

  // Transfer solution
  transfer_solution(solution_transfer, previous_solutions_transfer);
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::transfer_solution(
  SolutionTransfer<dim, VectorType>              &solution_transfer,
  std::vector<SolutionTransfer<dim, VectorType>> &previous_solutions_transfer)
{
  // Set up the vectors for the transfer
  VectorType tmp = init_temporary_vector();

  // Interpolate the solution at time and previous time
  solution_transfer.interpolate(tmp);

  // Distribute constraints
  auto &nonzero_constraints = this->nonzero_constraints;
  nonzero_constraints.distribute(tmp);

  // Fix on the new mesh
  *present_solution = tmp;

  // Set up the vectors for the transfer
  for (unsigned int i = 0; i < previous_solutions->size(); ++i)
    {
      VectorType tmp_previous_solution = init_temporary_vector();
      previous_solutions_transfer[i].interpolate(tmp_previous_solution);
      nonzero_constraints.distribute(tmp_previous_solution);
      (*previous_solutions)[i] = tmp_previous_solution;
    }

  multiphysics->post_mesh_adaptation();
  if (this->average_velocities_are_enabled())
    average_velocities->post_mesh_adaptation();

  // Only needed if other physics apart from fluid dynamics are enabled.
  if (this->multiphysics->get_active_physics().size() > 1)
    this->update_multiphysics_time_average_solution();
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::postprocess_fd(bool firstIter)
{
  this->multiphysics->prepare_for_postprocessing();

  auto &present_solution = *this->present_solution;

  // Enstrophy
  if (this->simulation_parameters.post_processing.calculate_enstrophy)
    {
      TimerOutput::Scope t(this->computing_timer, "Calculate enstrophy");

      double enstrophy = calculate_enstrophy(*this->dof_handler,
                                             present_solution,
                                             *this->cell_quadrature,
                                             *this->get_mapping());

      this->enstrophy_table.add_value("time",
                                      simulation_control->get_current_time());
      this->enstrophy_table.add_value("enstrophy", enstrophy);

      // Display Enstrophy to screen if verbosity is enabled
      if (this->simulation_parameters.post_processing.verbosity ==
          Parameters::Verbosity::verbose)
        {
          this->pcout << "Enstrophy: " << enstrophy << std::endl;
        }

      // Output Enstrophy to a text file from processor 0
      if (simulation_control->get_iteration_number() %
              this->simulation_parameters.post_processing.output_frequency ==
            0 &&
          this->this_mpi_process == 0)
        {
          std::string filename =
            simulation_parameters.simulation_control.output_folder +
            simulation_parameters.post_processing.enstrophy_output_name +
            ".dat";
          std::ofstream output(filename.c_str());
          enstrophy_table.set_precision("time", 12);
          enstrophy_table.set_precision("enstrophy", 12);
          this->enstrophy_table.write_text(output);
        }
    }

  // Pressure power
  if (this->simulation_parameters.post_processing.calculate_pressure_power)
    {
      TimerOutput::Scope t(this->computing_timer, "Calculate pressure power");

      const double pressure_power =
        calculate_pressure_power(*this->dof_handler,
                                 present_solution,
                                 *this->cell_quadrature,
                                 *this->get_mapping());

      this->pressure_power_table.add_value(
        "time", simulation_control->get_current_time());
      this->pressure_power_table.add_value("pressure_power", pressure_power);

      // Display pressure power to screen if verbosity is enabled
      if (this->simulation_parameters.post_processing.verbosity ==
          Parameters::Verbosity::verbose)
        {
          this->pcout << "Pressure power: " << pressure_power << std::endl;
        }

      // Output pressure power to a text file from processor 0
      if (simulation_control->get_iteration_number() %
              this->simulation_parameters.post_processing.output_frequency ==
            0 &&
          this->this_mpi_process == 0)
        {
          std::string filename =
            simulation_parameters.simulation_control.output_folder +
            simulation_parameters.post_processing.pressure_power_output_name +
            ".dat";
          std::ofstream output(filename.c_str());
          pressure_power_table.set_precision("time", 12);
          pressure_power_table.set_precision("pressure_power", 12);
          this->pressure_power_table.write_text(output);
        }
    }


  // Viscous dissipation
  if (this->simulation_parameters.post_processing.calculate_viscous_dissipation)
    {
      TimerOutput::Scope t(this->computing_timer,
                           "Calculate viscous dissipation");

      const double viscous_dissipation = calculate_viscous_dissipation(
        *this->dof_handler,
        present_solution,
        *this->cell_quadrature,
        *this->get_mapping(),
        simulation_parameters.physical_properties_manager);

      this->viscous_dissipation_table.add_value(
        "time", simulation_control->get_current_time());
      this->viscous_dissipation_table.add_value("viscous_dissipation",
                                                viscous_dissipation);

      // Display pressure power to screen if verbosity is enabled
      if (this->simulation_parameters.post_processing.verbosity ==
          Parameters::Verbosity::verbose)
        {
          this->pcout << "Viscous dissipation: " << viscous_dissipation
                      << std::endl;
        }

      // Output pressure power to a text file from processor 0
      if (simulation_control->get_iteration_number() %
              this->simulation_parameters.post_processing.output_frequency ==
            0 &&
          this->this_mpi_process == 0)
        {
          std::string filename =
            simulation_parameters.simulation_control.output_folder +
            simulation_parameters.post_processing
              .viscous_dissipation_output_name +
            ".dat";
          std::ofstream output(filename.c_str());
          viscous_dissipation_table.set_precision("time", 12);
          viscous_dissipation_table.set_precision("viscous_dissipation", 12);
          this->viscous_dissipation_table.write_text(output);
        }
    }

  // The average velocities and reynolds stresses are calculated when the
  // time reaches the initial time. (time >= initial time) with 1e-6 as
  // tolerance.
  if (this->simulation_parameters.post_processing.calculate_average_velocities)
    {
      TimerOutput::Scope t(this->computing_timer,
                           "Calculate average velocities");
      this->average_velocities->calculate_average_velocities(
        this->local_evaluation_point,
        simulation_parameters.post_processing,
        simulation_control->get_current_time(),
        simulation_control->get_time_step());
    }

  if (this->simulation_parameters.post_processing.calculate_kinetic_energy)
    {
      TimerOutput::Scope t(this->computing_timer, "Calculate kinetic energy");

      double kE = calculate_kinetic_energy(*this->dof_handler,
                                           present_solution,
                                           *this->cell_quadrature,
                                           *this->get_mapping());
      this->kinetic_energy_table.add_value(
        "time", simulation_control->get_current_time());
      this->kinetic_energy_table.add_value("kinetic-energy", kE);
      if (this->simulation_parameters.post_processing.verbosity ==
          Parameters::Verbosity::verbose)
        {
          this->pcout << "Kinetic energy: " << kE << std::endl;
        }

      // Output Kinetic Energy to a text file from processor 0
      if ((simulation_control->get_iteration_number() %
             this->simulation_parameters.post_processing.output_frequency ==
           0) &&
          this->this_mpi_process == 0)
        {
          std::string filename =
            simulation_parameters.simulation_control.output_folder +
            simulation_parameters.post_processing.kinetic_energy_output_name +
            ".dat";
          std::ofstream output(filename.c_str());
          kinetic_energy_table.set_precision("time", 12);
          kinetic_energy_table.set_precision("kinetic-energy", 12);
          this->kinetic_energy_table.write_text(output);
        }
    }

  // Calculate apparent viscosity
  if (this->simulation_parameters.post_processing.calculate_apparent_viscosity)
    {
      TimerOutput::Scope t(this->computing_timer,
                           "Calculate apparent viscosity");

      double apparent_viscosity = calculate_apparent_viscosity(
        *this->dof_handler,
        *this->present_solution,
        *this->cell_quadrature,
        *this->get_mapping(),
        this->simulation_parameters.physical_properties_manager);

      this->apparent_viscosity_table.add_value(
        "time", simulation_control->get_current_time());
      this->apparent_viscosity_table.add_value("apparent_viscosity",
                                               apparent_viscosity);
      if (this->simulation_parameters.post_processing.verbosity ==
          Parameters::Verbosity::verbose)
        {
          this->pcout << "Apparent viscosity: " << apparent_viscosity
                      << " m^2/s" << std::endl;
        }

      // Output apparent viscosity to a text file from processor 0
      if (simulation_control->get_iteration_number() %
              this->simulation_parameters.post_processing.output_frequency ==
            0 &&
          this->this_mpi_process == 0)
        {
          std::string filename =
            simulation_parameters.simulation_control.output_folder +
            simulation_parameters.post_processing
              .apparent_viscosity_output_name +
            ".dat";
          std::ofstream output(filename.c_str());
          apparent_viscosity_table.set_precision("time", 12);
          apparent_viscosity_table.set_precision("apparent_viscosity", 12);
          this->apparent_viscosity_table.write_text(output);
        }
    }

  // Calculate pressure drop between two boundaries
  if (this->simulation_parameters.post_processing.calculate_pressure_drop)
    {
      TimerOutput::Scope t(this->computing_timer, "Calculate pressure drop");

      double pressure_drop, total_pressure_drop;
      std::tie(pressure_drop, total_pressure_drop) = calculate_pressure_drop(
        *this->dof_handler,
        *this->get_mapping(),
        this->evaluation_point,
        *this->cell_quadrature,
        *this->face_quadrature,
        this->simulation_parameters.post_processing.inlet_boundary_id,
        this->simulation_parameters.post_processing.outlet_boundary_id);
      this->pressure_drop_table.add_value(
        "time", simulation_control->get_current_time());
      this->pressure_drop_table.add_value("pressure-drop", pressure_drop);
      this->pressure_drop_table.add_value("total-pressure-drop",
                                          total_pressure_drop);
      if (this->simulation_parameters.post_processing.verbosity ==
          Parameters::Verbosity::verbose)
        {
          this->pcout << "Pressure drop: "
                      << this->simulation_parameters.physical_properties_manager
                             .get_density_scale() *
                           pressure_drop
                      << " Pa" << std::endl;
          this->pcout << "Total pressure drop: "
                      << this->simulation_parameters.physical_properties_manager
                             .get_density_scale() *
                           total_pressure_drop
                      << " Pa" << std::endl;
        }

      // Output pressure drop to a text file from processor 0
      if ((simulation_control->get_iteration_number() %
             this->simulation_parameters.post_processing.output_frequency ==
           0) &&
          this->this_mpi_process == 0)
        {
          std::string filename =
            simulation_parameters.simulation_control.output_folder +
            simulation_parameters.post_processing.pressure_drop_output_name +
            ".dat";
          std::ofstream output(filename.c_str());
          pressure_drop_table.set_precision("time", 12);
          pressure_drop_table.set_precision("pressure-drop", 12);
          pressure_drop_table.set_precision("total-pressure-drop", 12);
          this->pressure_drop_table.write_text(output);
        }
    }

  // Calculate flow rate at every boundary
  if (this->simulation_parameters.post_processing.calculate_flow_rate)
    {
      TimerOutput::Scope t(this->computing_timer, "Calculate flow rate");

      this->flow_rate_table.add_value("time",
                                      simulation_control->get_current_time());
      this->flow_rate_table.set_scientific("time", true);

      if (this->simulation_parameters.post_processing.verbosity ==
          Parameters::Verbosity::verbose)
        {
          announce_string(this->pcout, "Flow rates");
        }

      for (auto const &[boundary_id, type] :
           simulation_parameters.boundary_conditions.type)
        {
          std::pair<double, double> boundary_flow_rate =
            calculate_flow_rate(*this->dof_handler,
                                *this->present_solution,
                                boundary_id,
                                *this->face_quadrature,
                                *this->get_mapping());

          this->flow_rate_table.add_value(
            "flow-rate-" + Utilities::int_to_string(boundary_id, 2),
            boundary_flow_rate.first);
          this->flow_rate_table.set_scientific(
            "flow-rate-" + Utilities::int_to_string(boundary_id, 2), true);
          if (this->simulation_parameters.post_processing.verbosity ==
              Parameters::Verbosity::verbose)
            {
              this->pcout << "Flow rate at boundary " +
                               std::to_string(boundary_id) + ": "
                          << boundary_flow_rate.first << " m^3/s" << std::endl;
            }
        }

      // Output flow rate to a text file from processor 0
      if ((simulation_control->get_iteration_number() %
             this->simulation_parameters.post_processing.output_frequency ==
           0) &&
          this->this_mpi_process == 0)
        {
          std::string filename =
            simulation_parameters.simulation_control.output_folder +
            simulation_parameters.post_processing.flow_rate_output_name +
            ".dat";
          std::ofstream output(filename.c_str());
          flow_rate_table.set_precision("time", 12);
          for (auto const &[boundary_id, type] :
               simulation_parameters.boundary_conditions.type)
            flow_rate_table.set_precision(
              "flow-rate-" + Utilities::int_to_string(boundary_id, 2), 12);
          this->flow_rate_table.write_text(output);
        }
    }

  if (!firstIter)
    {
      // Calculate forces on the boundary conditions
      if (this->simulation_parameters.forces_parameters.calculate_force)
        {
          if (simulation_control->get_iteration_number() %
                this->simulation_parameters.forces_parameters
                  .calculation_frequency ==
              0)
            this->postprocessing_forces(present_solution);
          if (simulation_control->get_iteration_number() %
                this->simulation_parameters.forces_parameters
                  .output_frequency ==
              0)
            this->write_output_forces();
        }

      // Calculate torques on the boundary conditions
      if (this->simulation_parameters.forces_parameters.calculate_torque)
        {
          if (simulation_control->get_iteration_number() %
                this->simulation_parameters.forces_parameters
                  .calculation_frequency ==
              0)
            this->postprocessing_torques(present_solution);
          if (simulation_control->get_iteration_number() %
                this->simulation_parameters.forces_parameters
                  .output_frequency ==
              0)
            this->write_output_torques();
        }

      // Calculate error with respect to analytical solution
      if (this->simulation_parameters.analytical_solution->calculate_error())
        {
          // For the timer here, we manually enter and leave the subsection to
          // ensure that the timer is not monitoring time when we will output
          // the time later on.
          computing_timer.enter_subsection(
            "Calculate error w.r.t. analytical solution");

          // Update the time of the exact solution to the actual time
          this->exact_solution->set_time(
            simulation_control->get_current_time());

          present_solution.update_ghost_values();

          const std::pair<double, double> errors =
            calculate_L2_error(*dof_handler,
                               present_solution,
                               exact_solution,
                               *this->cell_quadrature,
                               *this->get_mapping());
          const double error_velocity = errors.first;
          const double error_pressure = errors.second;

          // Manually close the subsection so we can use the timer output
          computing_timer.leave_subsection(
            "Calculate error w.r.t. analytical solution");

          if (simulation_parameters.simulation_control.method ==
              Parameters::SimulationControl::TimeSteppingMethod::steady)
            {
              this->error_table.add_value(
                "cells", this->triangulation->n_global_active_cells());
              this->error_table.add_value("error_velocity", error_velocity);
              this->error_table.add_value("error_pressure", error_pressure);
              auto summary = computing_timer.get_summary_data(
                computing_timer.total_wall_time);
              double total_time = 0;
              for (auto it = summary.begin(); it != summary.end(); ++it)
                {
                  total_time += summary[it->first];
                }

              this->error_table.add_value("total_time", total_time);
            }
          else
            {
              this->error_table.add_value(
                "time", simulation_control->get_current_time());
              this->error_table.add_value("error_velocity", error_velocity);

              if (this->simulation_parameters.timer.write_time_in_error_table)
                {
                  auto summary = computing_timer.get_summary_data(
                    computing_timer.total_wall_time);
                  double total_time = 0;
                  for (auto it = summary.begin(); it != summary.end(); ++it)
                    {
                      total_time += summary[it->first];
                    }
                  this->error_table.add_value("total_time", total_time);
                }

              // Calculate error on pressure for CLS or Cahn-Hilliard
              // simulations
              if (this->simulation_parameters.multiphysics.CLS ||
                  this->simulation_parameters.multiphysics.cahn_hilliard)
                this->error_table.add_value("error_pressure", error_pressure);
            }
          if (this->simulation_parameters.analytical_solution->verbosity ==
              Parameters::Verbosity::verbose)
            {
              this->pcout << "L2 error velocity: " << error_velocity
                          << std::endl;
              if (this->simulation_parameters.multiphysics.cahn_hilliard)
                {
                  this->pcout << "L2 error pressure: " << error_pressure
                              << std::endl;
                }
            }
        }
    }

  // Postprocess probes
  if (this->simulation_parameters.post_processing.probing_points
        .probing_points_per_variable.contains(Variable::velocity))
    this->multiphysics->postprocess_probes(*mapping,
                                           *dof_handler,
                                           present_solution,
                                           Variable::velocity,
                                           this->pcout);
  if (this->simulation_parameters.post_processing.probing_points
        .probing_points_per_variable.contains(Variable::pressure))
    this->multiphysics->postprocess_probes(*mapping,
                                           *dof_handler,
                                           present_solution,
                                           Variable::pressure,
                                           this->pcout);
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::set_nodal_values()
{
  const FEValuesExtractors::Vector velocities(0);
  const FEValuesExtractors::Scalar pressure(dim);
  VectorTools::interpolate(*this->get_mapping(),
                           *this->dof_handler,
                           this->simulation_parameters.initial_condition->uvwp,
                           this->newton_update,
                           this->fe->component_mask(velocities));
  VectorTools::interpolate(*this->get_mapping(),
                           *this->dof_handler,
                           this->simulation_parameters.initial_condition->uvwp,
                           this->newton_update,
                           this->fe->component_mask(pressure));
  this->nonzero_constraints.distribute(this->newton_update);
  *this->present_solution = this->newton_update;
  if (this->simulation_parameters.simulation_control.bdf_startup_method ==
      Parameters::SimulationControl::BDFStartupMethods::initial_solution)
    {
      for (unsigned int i = 1; i < this->previous_solutions->size(); ++i)
        {
          double previous_solution_time =
            -this->simulation_parameters.simulation_control.dt * i;
          this->simulation_parameters.initial_condition->uvwp.set_time(
            previous_solution_time);
          const FEValuesExtractors::Vector velocities(0);
          const FEValuesExtractors::Scalar pressure(dim);
          VectorTools::interpolate(
            *this->get_mapping(),
            *this->dof_handler,
            this->simulation_parameters.initial_condition->uvwp,
            this->newton_update,
            this->fe->component_mask(velocities));
          VectorTools::interpolate(
            *this->get_mapping(),
            *this->dof_handler,
            this->simulation_parameters.initial_condition->uvwp,
            this->newton_update,
            this->fe->component_mask(pressure));
          (*this->previous_solutions)[i - 1] = this->newton_update;
        }
    }
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::define_non_zero_constraints()
{
  double time = this->simulation_control->get_current_time();
  FEValuesExtractors::Vector velocities(0);
  FEValuesExtractors::Scalar pressure(dim);

  // Non-zero constraints
  auto &nonzero_constraints = this->get_nonzero_constraints();
  nonzero_constraints.clear();

  if constexpr (std::is_same_v<VectorType, GlobalBlockVectorType>)
    {
      std::vector<unsigned int> block_component(dim + 1, 0);
      block_component[dim] = 1;
      DoFRenumbering::component_wise(*this->dof_handler, block_component);
      std::vector<types::global_dof_index> dofs_per_block =
        DoFTools::count_dofs_per_fe_block(*this->dof_handler, block_component);

      unsigned int dof_u = dofs_per_block[0];
      unsigned int dof_p = dofs_per_block[1];

      IndexSet locally_relevant_dofs_acquisition;
      locally_relevant_dofs_acquisition =
        DoFTools::extract_locally_relevant_dofs(*this->dof_handler);
      this->locally_relevant_dofs.resize(2);
      this->locally_relevant_dofs[0] =
        locally_relevant_dofs_acquisition.get_view(0, dof_u);
      this->locally_relevant_dofs[1] =
        locally_relevant_dofs_acquisition.get_view(dof_u, dof_u + dof_p);
      nonzero_constraints.reinit(this->dof_handler->locally_owned_dofs(),
                                 locally_relevant_dofs_acquisition);
    }
  else
    {
      nonzero_constraints.reinit(this->dof_handler->locally_owned_dofs(),
                                 this->locally_relevant_dofs);
    }

  DoFTools::make_hanging_node_constraints(*this->dof_handler,
                                          nonzero_constraints);
  for (auto const &[id, type] :
       this->simulation_parameters.boundary_conditions.type)
    {
      if (type == BoundaryConditions::FluidDynamicsBoundaryType::noslip)
        {
          VectorTools::interpolate_boundary_values(
            *this->get_mapping(),
            *this->dof_handler,
            id,
            dealii::Functions::ZeroFunction<dim>(dim + 1),
            nonzero_constraints,
            this->fe->component_mask(velocities));
        }
      else if (type == BoundaryConditions::FluidDynamicsBoundaryType::slip)
        {
          std::set<types::boundary_id> no_normal_flux_boundaries;
          no_normal_flux_boundaries.insert(id);
          VectorTools::compute_no_normal_flux_constraints(
            *this->dof_handler,
            0,
            no_normal_flux_boundaries,
            nonzero_constraints,
            *this->get_mapping(),
            this->use_manifold_for_normal);
        }
      else if (type == BoundaryConditions::FluidDynamicsBoundaryType::function)
        {
          this->simulation_parameters.boundary_conditions
            .navier_stokes_functions.at(id)
            ->u.set_time(time);
          this->simulation_parameters.boundary_conditions
            .navier_stokes_functions.at(id)
            ->v.set_time(time);
          this->simulation_parameters.boundary_conditions
            .navier_stokes_functions.at(id)
            ->w.set_time(time);
          VectorTools::interpolate_boundary_values(
            *this->get_mapping(),
            *this->dof_handler,
            id,
            FluidDynamicsVelocityFunctionDefined<dim>(
              &this->simulation_parameters.boundary_conditions
                 .navier_stokes_functions.at(id)
                 ->u,
              &this->simulation_parameters.boundary_conditions
                 .navier_stokes_functions.at(id)
                 ->v,
              &this->simulation_parameters.boundary_conditions
                 .navier_stokes_functions.at(id)
                 ->w),
            nonzero_constraints,
            this->fe->component_mask(velocities));
        }
      else if (type == BoundaryConditions::FluidDynamicsBoundaryType::periodic)
        {
          const auto &periodic_boundary =
            this->simulation_parameters.boundary_conditions.periodic_boundaries
              .at(id);
          DoFTools::make_periodicity_constraints(*this->dof_handler,
                                                 id,
                                                 periodic_boundary.neighbor_id,
                                                 periodic_boundary.direction,
                                                 nonzero_constraints);
        }
    }

  this->make_solid_domain(*this->dof_handler, true, this->nonzero_constraints);

  nonzero_constraints.close();
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::define_zero_constraints()
{
  FEValuesExtractors::Vector velocities(0);
  FEValuesExtractors::Scalar pressure(dim);
  this->zero_constraints.clear();

  if constexpr (std::is_same_v<VectorType, GlobalBlockVectorType>)
    {
      std::vector<unsigned int> block_component(dim + 1, 0);
      block_component[dim] = 1;
      DoFRenumbering::component_wise(*this->dof_handler, block_component);
      std::vector<types::global_dof_index> dofs_per_block =
        DoFTools::count_dofs_per_fe_block(*this->dof_handler, block_component);

      unsigned int dof_u = dofs_per_block[0];
      unsigned int dof_p = dofs_per_block[1];

      IndexSet locally_relevant_dofs_acquisition;
      locally_relevant_dofs_acquisition =
        DoFTools::extract_locally_relevant_dofs(*this->dof_handler);
      this->locally_relevant_dofs.resize(2);
      this->locally_relevant_dofs[0] =
        locally_relevant_dofs_acquisition.get_view(0, dof_u);
      this->locally_relevant_dofs[1] =
        locally_relevant_dofs_acquisition.get_view(dof_u, dof_u + dof_p);
      this->zero_constraints.reinit(this->dof_handler->locally_owned_dofs(),
                                    locally_relevant_dofs_acquisition);
    }
  else
    {
      this->locally_relevant_dofs =
        DoFTools::extract_locally_relevant_dofs(*this->dof_handler);
      this->zero_constraints.reinit(this->dof_handler->locally_owned_dofs(),
                                    this->locally_relevant_dofs);
    }

  DoFTools::make_hanging_node_constraints(*this->dof_handler,
                                          this->zero_constraints);

  for (auto const &[id, type] :
       this->simulation_parameters.boundary_conditions.type)
    {
      if (type == BoundaryConditions::FluidDynamicsBoundaryType::noslip ||
          type == BoundaryConditions::FluidDynamicsBoundaryType::function)
        {
          VectorTools::interpolate_boundary_values(
            *this->get_mapping(),
            *this->dof_handler,
            id,
            dealii::Functions::ZeroFunction<dim>(dim + 1),
            this->zero_constraints,
            this->fe->component_mask(velocities));
        }
      else if (type == BoundaryConditions::FluidDynamicsBoundaryType::slip)
        {
          std::set<types::boundary_id> no_normal_flux_boundaries;
          no_normal_flux_boundaries.insert(id);
          VectorTools::compute_no_normal_flux_constraints(
            *this->dof_handler,
            0,
            no_normal_flux_boundaries,
            this->zero_constraints,
            *this->get_mapping(),
            this->use_manifold_for_normal);
        }
      else if (type == BoundaryConditions::FluidDynamicsBoundaryType::periodic)
        {
          const auto &periodic_boundary =
            this->simulation_parameters.boundary_conditions.periodic_boundaries
              .at(id);
          DoFTools::make_periodicity_constraints(*this->dof_handler,
                                                 id,
                                                 periodic_boundary.neighbor_id,
                                                 periodic_boundary.direction,
                                                 this->zero_constraints);
        }
      else if (type == BoundaryConditions::FluidDynamicsBoundaryType::pressure)
        {
          /*The pressure boundary condition is implemented in the matrix-based
           * assemblers*/
        }
      else if (type ==
               BoundaryConditions::FluidDynamicsBoundaryType::function_weak)
        {
          /*The function weak boundary condition is implemented in the
           * matrix-based assemblers and the matrix-free operators*/
        }
      else if (type ==
               BoundaryConditions::FluidDynamicsBoundaryType::partial_slip)
        {
          /*The partial slip boundary condition is implemented in the
           * matrix-based assemblers*/
        }
      else if (type == BoundaryConditions::FluidDynamicsBoundaryType::outlet)
        {
          /*The directional do-nothing boundary condition is implemented
           * in the matrix-based assemblers and the matrix-free operators*/
        }
      else if (type ==
               BoundaryConditions::FluidDynamicsBoundaryType::neumann_traction)
        {
          /*The Neumann traction boundary condition is implemented
           * in the  matrix-based assemblers and the matrix-free operators*/
        }
      else if (type == BoundaryConditions::FluidDynamicsBoundaryType::none)
        {
          /*Default boundary condition*/
        }
      /// TODO ADD ASSERTION for the default case here.
    }

  this->make_solid_domain(*this->dof_handler, false, this->zero_constraints);

  this->zero_constraints.close();
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::reinit_mortar_operators()
{
  if (!this->simulation_parameters.mortar_parameters.enable)
    return;

  TimerOutput::Scope t(this->computing_timer, "Reinit mortar operators");

  // Create mortar manager
  if (this->simulation_parameters.mortar_parameters.interface_type ==
      Parameters::Mortar<dim>::InterfaceType::circular)
    this->mortar_manager = std::make_shared<MortarManagerCircle<dim>>(
      *this->cell_quadrature,
      *this->get_mapping(),
      *this->dof_handler,
      this->simulation_parameters.mortar_parameters);
  else if (this->simulation_parameters.mortar_parameters.interface_type ==
           Parameters::Mortar<dim>::InterfaceType::linear)
    this->mortar_manager = std::make_shared<MortarManagerLinear<dim>>(
      *this->cell_quadrature,
      *this->get_mapping(),
      *this->dof_handler,
      this->simulation_parameters.mortar_parameters);
  else
    AssertThrow(false, ExcMessage("Invalid mortar interface type."));


  // Create mortar coupling evaluator
  this->mortar_coupling_evaluator =
    std::make_shared<NavierStokesCouplingEvaluationSIPG<dim, double>>(
      *this->get_mapping(),
      *this->dof_handler,
      this->simulation_parameters.physical_properties_manager
        .get_kinematic_viscosity_scale());

  this->mortar_coupling_operator =
    std::make_shared<CouplingOperator<dim, double>>(
      *this->get_mapping(),
      *this->dof_handler,
      this->zero_constraints,
      this->mortar_coupling_evaluator,
      this->mortar_manager,
      this->simulation_parameters.mortar_parameters.rotor_boundary_id,
      this->simulation_parameters.mortar_parameters.stator_boundary_id,
      this->simulation_parameters.mortar_parameters.sip_factor);
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::rotate_rotor_mapping(
  const bool is_first)
{
  if (!this->simulation_parameters.mortar_parameters.enable)
    return;

  if ((simulation_parameters.mortar_parameters.verbosity ==
         Parameters::Verbosity::verbose ||
       simulation_parameters.mortar_parameters.verbosity ==
         Parameters::Verbosity::extra_verbose) &&
      !is_first)
    {
      announce_string(this->pcout, "Mortar Interface");
      if (simulation_parameters.mortar_parameters.verbosity ==
          Parameters::Verbosity::extra_verbose)
        mortar_workload_imbalance(*this->triangulation,
                                  this->simulation_parameters.mortar_parameters,
                                  this->pcout);
    }
  TimerOutput::Scope t(this->computing_timer, "Rotate rotor mapping");

  // Get updated rotation angle (radians)
  simulation_parameters.mortar_parameters.rotor_rotation_angle->set_time(
    this->simulation_control->get_current_time());
  const double rotation_angle =
    simulation_parameters.mortar_parameters.rotor_rotation_angle->value(
      Point<dim>());

  // Get updated angular velocity (radians/time)
  simulation_parameters.mortar_parameters.rotor_angular_velocity->set_time(
    this->simulation_control->get_current_time());
  const double angular_velocity =
    simulation_parameters.mortar_parameters.rotor_angular_velocity->value(
      Point<dim>());

  if ((simulation_parameters.mortar_parameters.verbosity ==
         Parameters::Verbosity::verbose ||
       simulation_parameters.mortar_parameters.verbosity ==
         Parameters::Verbosity::extra_verbose) &&
      !is_first)
    {
      this->pcout << "Rotor grid angle:    " << rotation_angle << " rad \n"
                  << "Rotor grid velocity: " << angular_velocity
                  << " rad/time \n"
                  << std::endl;
    }

  // Rotate mapping only in the case of a circular mortar interface
  if (this->simulation_parameters.mortar_parameters.interface_type ==
      Parameters::Mortar<dim>::InterfaceType::circular)
    LetheGridTools::rotate_mapping(
      *this->dof_handler,
      *this->mapping_cache,
      *this->mapping,
      rotation_angle,
      this->simulation_parameters.mortar_parameters.center_of_rotation,
      this->simulation_parameters.mortar_parameters.rotation_axis_direction);
  else if (this->simulation_parameters.mortar_parameters.interface_type ==
           Parameters::Mortar<dim>::InterfaceType::linear)
    this->mapping_cache->initialize(*this->mapping,
                                    this->dof_handler->get_triangulation());
  else
    AssertThrow(false, ExcMessage("Invalid mortar interface type."));
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::update_boundary_conditions()
{
  if (!this->simulation_parameters.boundary_conditions.time_dependent)
    return;

  // We can never assume in the code anywhere that the local_evaluation_point is
  // at the right value its value must always be reinitialized from the present
  // solution. This may appear trivial, but this is extremely important when we
  // are checkpointing. Trust me future Bruno.
  this->local_evaluation_point = *this->present_solution;

  double time = this->simulation_control->get_current_time();

  for (auto const &[id, type] :
       this->simulation_parameters.boundary_conditions.type)
    {
      // Only set the time if it actually makes sense to set the time.
      if (type == BoundaryConditions::FluidDynamicsBoundaryType::function ||
          type ==
            BoundaryConditions::FluidDynamicsBoundaryType::function_weak ||
          type == BoundaryConditions::FluidDynamicsBoundaryType::pressure ||
          type == BoundaryConditions::FluidDynamicsBoundaryType::partial_slip ||
          type ==
            BoundaryConditions::FluidDynamicsBoundaryType::neumann_traction)
        {
          this->simulation_parameters.boundary_conditions
            .navier_stokes_functions.at(id)
            ->u.set_time(time);
          this->simulation_parameters.boundary_conditions
            .navier_stokes_functions.at(id)
            ->v.set_time(time);
          this->simulation_parameters.boundary_conditions
            .navier_stokes_functions.at(id)
            ->w.set_time(time);
          this->simulation_parameters.boundary_conditions
            .navier_stokes_functions.at(id)
            ->p.set_time(time);
          this->simulation_parameters.boundary_conditions
            .navier_stokes_functions.at(id)
            ->traction_fn.set_time(time);
        }
    }
  this->define_non_zero_constraints();
  // Distribute constraints
  auto &nonzero_constraints = this->nonzero_constraints;
  nonzero_constraints.distribute(this->local_evaluation_point);
  *this->present_solution = this->local_evaluation_point;
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::read_checkpoint()
{
  TimerOutput::Scope timer(this->computing_timer, "Read checkpoint");
  const std::string  prefix = this->get_checkpoint_prefix();
  this->simulation_control->read(prefix);
  this->pvdhandler.read(prefix);

  if (this->simulation_control->get_output_boundaries())
    {
      const std::string prefix_boundary =
        this->get_checkpoint_prefix() + ".boundary";

      this->pvdhandler_boundary.read(prefix_boundary);
    }

  this->set_solution_from_checkpoint(prefix);

  if (simulation_parameters.flow_control.enable_flow_control)
    {
      this->flow_control.read(prefix);
    }

  multiphysics->read_checkpoint(this->get_checkpoint_slot_label());

  // Deserialize all post-processing tables that are currently used
  std::vector<OutputStructTableHandler> table_output_structs =
    this->gather_tables();
  deserialize_tables_vector(table_output_structs,
                            this->get_checkpoint_slot_label(),
                            this->mpi_communicator);
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::set_solution_from_checkpoint(
  const std::string &checkpoint_file_prefix)
{
  const std::string filename = checkpoint_file_prefix + ".triangulation";
  check_file_exists(filename,
                    "checkpoint file of the triangulation, given by "
                    "'subsection restart' - 'set filename'");

  try
    {
      if (auto tria = dynamic_cast<parallel::distributed::Triangulation<dim> *>(
            this->triangulation.get()))
        {
          tria->load(filename.c_str());
        }
    }
  catch (...)
    {
      AssertThrow(false,
                  ExcMessage("Cannot open snapshot mesh file or read the "
                             "triangulation stored there."));
    }


  setup_dofs();
  enable_dynamic_zero_constraints_fd();

  // SolutionTransfer::deserialize writes into the target vectors. For Trilinos
  // vectors this is forbidden on ghosted vectors (debug-mode assertion), so we
  // build purely locally-owned temporaries and copy the result into the
  // ghosted solution vectors below. For deal.II's parallel distributed vector
  // SolutionTransfer expects the targets to have their ghosts set up, so in
  // that case we keep the ghosted construction. In both cases, the ghost values
  // of the solution vectors are updated after the copy.
  std::vector<VectorType *> x_system(1 + previous_solutions->size());

  auto make_distributed = [this]() {
    if constexpr (std::is_same_v<VectorType,
                                 LinearAlgebra::distributed::Vector<double>>)
      return VectorType(this->locally_owned_dofs,
                        this->locally_relevant_dofs,
                        this->mpi_communicator);
    else
      return VectorType(this->locally_owned_dofs, this->mpi_communicator);
  };

  VectorType distributed_system = make_distributed();
  x_system[0]                   = &(distributed_system);

  std::vector<VectorType> distributed_previous_solutions;
  distributed_previous_solutions.reserve(previous_solutions->size());
  for (unsigned int i = 0; i < previous_solutions->size(); ++i)
    {
      distributed_previous_solutions.emplace_back(make_distributed());
      x_system[i + 1] = &distributed_previous_solutions[i];
    }
  SolutionTransfer<dim, VectorType> system_trans_vectors(*this->dof_handler);

  if (this->average_velocities_are_enabled())
    {
      std::vector<VectorType *> sum_vectors =
        this->average_velocities->read(checkpoint_file_prefix);

      x_system.insert(x_system.end(), sum_vectors.begin(), sum_vectors.end());
    }

  system_trans_vectors.deserialize(x_system);
  *this->present_solution = distributed_system;
  for (unsigned int i = 0; i < previous_solutions->size(); ++i)
    {
      (*previous_solutions)[i] = distributed_previous_solutions[i];
    }

  // The deserialized vectors have no ghost values, so the copies above zero the
  // ghost entries of deal.II vectors. Update them, since the solution is read
  // before the first solve (e.g. by the dynamic flow control).
  this->present_solution->update_ghost_values();
  for (auto &previous_solution : *previous_solutions)
    previous_solution.update_ghost_values();

  this->restore_average_velocities_after_checkpoint();
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::
  restore_average_velocities_after_checkpoint()
{
  if (!this->average_velocities_are_enabled())
    return;

  // Reset the average velocity profile if the initial time to average the
  // velocities has not been reached. Disabled if the initial condition is an
  // average velocity profile.
  if (simulation_parameters.post_processing.calculate_average_velocities &
      (this->simulation_parameters.initial_condition->type !=
       Parameters::FluidDynamicsInitialConditionType::average_velocity_profile))
    {
      if ((this->simulation_parameters.post_processing
             .initial_time_for_average_velocities +
           1e-6 * simulation_control->get_time_step()) >
          this->simulation_control->get_current_time())
        {
          this->pcout
            << "Warning: The checkpointed time-averaged velocity has been reinitialized because the initial averaging time has not yet been reached."
            << std::endl;
          this->average_velocities->zero_average_after_restart();
        }
    }

  this->average_velocities->sanitize_after_restart(
    this->simulation_control->get_current_time());
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::make_solid_domain(
  const DoFHandler<dim>     &dof_handler,
  const bool                 non_zero_constraints,
  AffineConstraints<double> &constraints)
{
  // If there are no solid regions, there is no work to be done and we can
  // return.
  if (simulation_parameters.physical_properties_manager
        .get_number_of_solids() == 0)
    return;

  // Otherwise we call the generic function to set the solid domain.
  establish_solid_domain(dof_handler,
                         locally_owned_dofs,
                         non_zero_constraints,
                         constraints);
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::constrain_stasis_with_temperature(
  const DoFHandler<dim> *dof_handler_ht)
{
  const unsigned int                   dofs_per_cell = this->fe->dofs_per_cell;
  std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);

  // Get struct containing temperature range information and flag
  // containers for DOFs.
  StasisConstraintWithTemperature &stasis_constraint_struct =
    this->stasis_constraint_structs[0];

  // Get domain restriction with plane information
  bool restrain_domain_with_plane =
    this->simulation_parameters.constrain_solid_domain
      .enable_domain_restriction_with_plane;
  Point<dim> plane_point(
    this->simulation_parameters.constrain_solid_domain.restriction_plane_point);
  Tensor<1, dim> plane_normal_vector(
    this->simulation_parameters.constrain_solid_domain
      .restriction_plane_normal_vector);

  // Get temperature solution
  const auto temperature_solution =
    this->multiphysics->get_solution(PhysicsID::heat_transfer);
  std::vector<double> local_temperature_values(this->cell_quadrature->size());

  for (const auto &cell : dof_handler->active_cell_iterators())
    {
      if (cell->is_locally_owned() || cell->is_ghost())
        {
          cell->get_dof_indices(local_dof_indices);

          // If a restriction plane is defined, check if the cell is in the
          // valid domain.
          if (!restrain_domain_with_plane ||
              cell_in_constraining_domain(cell,
                                          plane_point,
                                          plane_normal_vector))
            {
              get_cell_temperature_values(cell,
                                          dof_handler_ht,
                                          temperature_solution,
                                          local_temperature_values);
              identify_cell_and_constrain_velocity(local_dof_indices,
                                                   local_temperature_values,
                                                   stasis_constraint_struct);
            }
        }
    }
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::
  constrain_stasis_with_temperature_cls(const DoFHandler<dim> *dof_handler_cls,
                                        const DoFHandler<dim> *dof_handler_ht)
{
  const unsigned int                   dofs_per_cell = this->fe->dofs_per_cell;
  std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);

  // Get domain restriction with plane information
  bool restrain_domain_with_plane =
    this->simulation_parameters.constrain_solid_domain
      .enable_domain_restriction_with_plane;
  Point<dim> plane_point(
    this->simulation_parameters.constrain_solid_domain.restriction_plane_point);
  Tensor<1, dim> plane_normal_vector(
    this->simulation_parameters.constrain_solid_domain
      .restriction_plane_normal_vector);

  // Get filtered phase indicator solution
  const auto filtered_phase_indicator_solution =
    this->multiphysics->get_filtered_solution(PhysicsID::CLS);
  std::vector<double> local_filtered_phase_indicator_values(
    this->cell_quadrature->size());

  // Get temperature solution
  const auto temperature_solution =
    this->multiphysics->get_solution(PhysicsID::heat_transfer);
  std::vector<double> local_temperature_values(this->cell_quadrature->size());

  // Loop over structs containing fluid id, temperature and phase indicator
  // range information, and flag containers for DOFs.
  for (StasisConstraintWithTemperature &stasis_constraint_struct :
       this->stasis_constraint_structs)
    {
      for (const auto &cell : dof_handler->active_cell_iterators())
        {
          if (cell->is_locally_owned() || cell->is_ghost())
            {
              cell->get_dof_indices(local_dof_indices);

              // If a restriction plane is defined, check if the cell is in the
              // valid domain.
              if (!restrain_domain_with_plane ||
                  cell_in_constraining_domain(cell,
                                              plane_point,
                                              plane_normal_vector))
                {
                  bool cell_is_in_right_fluid = true;
                  get_cell_filtered_phase_indicator_values(
                    cell,
                    dof_handler_cls,
                    filtered_phase_indicator_solution,
                    local_filtered_phase_indicator_values);

                  // Check if cell is only in the fluid of interest. As soon as
                  // one filtered phase indicator value is outside the tolerated
                  // range, the cell is perceived as being in the wrong fluid.
                  for (const double &filtered_phase_indicator :
                       local_filtered_phase_indicator_values)
                    {
                      if (abs(stasis_constraint_struct.fluid_id -
                              filtered_phase_indicator) >=
                          stasis_constraint_struct
                            .filtered_phase_indicator_tolerance)
                        {
                          cell_is_in_right_fluid = false;
                          break;
                        }
                    }

                  // If the cell is not in the right fluid, no solid constraint
                  // will be applied on the cell's DOFs; we skip to the next
                  // cell.
                  if (!cell_is_in_right_fluid)
                    continue;

                  get_cell_temperature_values(cell,
                                              dof_handler_ht,
                                              temperature_solution,
                                              local_temperature_values);
                  identify_cell_and_constrain_velocity(
                    local_dof_indices,
                    local_temperature_values,
                    stasis_constraint_struct);
                }
            }
        }
    }
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::
  identify_cell_and_constrain_velocity(
    const std::vector<types::global_dof_index> &local_dof_indices,
    const std::vector<double>                  &local_temperature_values,
    StasisConstraintWithTemperature            &stasis_constraint_struct)
{
  for (const double &temperature : local_temperature_values)
    {
      // Skip cells with at least 1 DOF that is outbound the temperature limits.
      if (temperature < stasis_constraint_struct.min_solid_temperature ||
          temperature > stasis_constraint_struct.max_solid_temperature)
        return;
    }
  constrain_solid_cell_velocity_dofs(*this->fe,
                                     local_dof_indices,
                                     false,
                                     this->dynamic_zero_constraints);
}

template <int dim, typename VectorType, typename DofsType>
std::vector<OutputStruct<dim, VectorType>>
NavierStokesBase<dim, VectorType, DofsType>::gather_output_hook()
{
  return std::vector<OutputStruct<dim, VectorType>>();
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::gather_output_results(
  const VectorType                           &solution,
  std::vector<OutputStruct<dim, VectorType>> &solution_output_structs)
{
  // Add the interpretation of the solution. The dim first components are the
  // velocity vectors and the following one is the pressure.
  std::vector<std::string> solution_names(dim, "velocity");
  solution_names.emplace_back("pressure");
  std::vector<DataComponentInterpretation::DataComponentInterpretation>
    data_component_interpretation(
      dim, DataComponentInterpretation::component_is_part_of_vector);
  data_component_interpretation.emplace_back(
    DataComponentInterpretation::component_is_scalar);

  OutputStructSolution<dim, VectorType> solution_fd_struct(
    *this->dof_handler,
    solution,
    solution_names,
    data_component_interpretation);

  // Add the interpretation of the solution to the output structs
  // using in_place_type to save memory allocation and avoid unnecessary copies
  solution_output_structs.emplace_back(
    std::in_place_type<OutputStructSolution<dim, VectorType>>,
    *this->dof_handler,
    solution,
    solution_names,
    data_component_interpretation);

  if (this->simulation_parameters.post_processing
        .calculate_average_velocities ||
      this->simulation_parameters.initial_condition->type ==
        Parameters::FluidDynamicsInitialConditionType::average_velocity_profile)
    this->average_velocities->add_output_structs(solution_output_structs);

  // Create the post-processors to have derived information about the velocity
  // They are generated outside the if condition for smoothing to ensure
  // that the objects still exist when the write output of DataOut is called
  // Regular discontinuous postprocessors
  // They are created as shared pointers to outlive the function
  if (this->simulation_parameters.post_processing.output_q_criterion)
    {
      std::shared_ptr<QCriterionPostprocessor<dim>> qcriterion =
        std::make_shared<QCriterionPostprocessor<dim>>();
      solution_output_structs.emplace_back(
        std::in_place_type<OutputStructPostprocessor<dim, VectorType>>,
        *this->dof_handler,
        solution,
        qcriterion);
    }

  std::shared_ptr<DivergencePostprocessor<dim>> divergence =
    std::make_shared<DivergencePostprocessor<dim>>();
  solution_output_structs.emplace_back(
    std::in_place_type<OutputStructPostprocessor<dim, VectorType>>,
    *this->dof_handler,
    solution,
    divergence);

  if (this->simulation_parameters.post_processing.output_velocity_gradient)
    {
      std::shared_ptr<GradientPostprocessor<dim>> gradient =
        std::make_shared<GradientPostprocessor<dim>>();
      solution_output_structs.emplace_back(
        std::in_place_type<OutputStructPostprocessor<dim, VectorType>>,
        *this->dof_handler,
        solution,
        gradient);
    }

  if (this->simulation_parameters.post_processing.output_vorticity)
    {
      std::shared_ptr<VorticityPostprocessor<dim>> vorticity =
        std::make_shared<VorticityPostprocessor<dim>>();
      solution_output_structs.emplace_back(
        std::in_place_type<OutputStructPostprocessor<dim, VectorType>>,
        *this->dof_handler,
        solution,
        vorticity);
    }

  // Get physical properties models
  std::vector<std::shared_ptr<DensityModel>> density_models =
    this->simulation_parameters.physical_properties_manager
      .get_density_vector();
  std::vector<std::shared_ptr<RheologicalModel>> rheological_models =
    this->simulation_parameters.physical_properties_manager
      .get_rheology_vector();

  const unsigned int n_fluids =
    this->simulation_parameters.physical_properties_manager
      .get_number_of_fluids();

  std::vector<std::shared_ptr<DensityPostprocessor<dim>>>
    density_postprocessors;
  density_postprocessors.reserve(n_fluids);
  std::vector<std::shared_ptr<KinematicViscosityPostprocessor<dim>>>
    kinematic_viscosity_postprocessors;
  kinematic_viscosity_postprocessors.reserve(n_fluids);
  std::vector<std::shared_ptr<DynamicViscosityPostprocessor<dim>>>
    dynamic_viscosity_postprocessors;
  dynamic_viscosity_postprocessors.reserve(n_fluids);

  for (unsigned int f_id = 0; f_id < n_fluids; ++f_id)
    {
      density_postprocessors.emplace_back(
        std::make_shared<DensityPostprocessor<dim>>(density_models[f_id],
                                                    f_id));
      kinematic_viscosity_postprocessors.emplace_back(
        std::make_shared<KinematicViscosityPostprocessor<dim>>(
          rheological_models[f_id], f_id));
      dynamic_viscosity_postprocessors.emplace_back(
        std::make_shared<DynamicViscosityPostprocessor<dim>>(
          rheological_models[f_id],
          density_models[f_id]->get_density_ref(),
          f_id));

      // Only output when density is not constant or if it is a multiphase
      // flow
      if (!density_models[f_id]->is_constant_density_model() ||
          this->simulation_parameters.multiphysics.CLS ||
          this->simulation_parameters.multiphysics.cahn_hilliard)
        solution_output_structs.emplace_back(
          std::in_place_type<OutputStructPostprocessor<dim, VectorType>>,
          *this->dof_handler,
          solution,
          density_postprocessors[f_id]);

      // Only output the kinematic viscosity for non-newtonian rheology
      if (rheological_models[f_id]->is_non_newtonian_rheological_model())
        {
          solution_output_structs.emplace_back(
            std::in_place_type<OutputStructPostprocessor<dim, VectorType>>,
            *this->dof_handler,
            solution,
            kinematic_viscosity_postprocessors[f_id]);

          // Only output the dynamic viscosity for multiphase flows
          if (this->simulation_parameters.multiphysics.CLS ||
              this->simulation_parameters.multiphysics.cahn_hilliard)
            solution_output_structs.emplace_back(
              std::in_place_type<OutputStructPostprocessor<dim, VectorType>>,
              *this->dof_handler,
              solution,
              kinematic_viscosity_postprocessors[f_id]);
        }
    }

  if (this->simulation_parameters.physical_properties_manager
        .is_non_newtonian())
    {
      auto shear_rate_processor =
        std::make_shared<ShearRatePostprocessor<dim>>();
      solution_output_structs.emplace_back(
        std::in_place_type<OutputStructPostprocessor<dim, VectorType>>,
        *this->dof_handler,
        solution,
        shear_rate_processor);
    }

  SRFPostprocessor<dim> srf(simulation_parameters.velocity_sources.omega_x,
                            simulation_parameters.velocity_sources.omega_y,
                            simulation_parameters.velocity_sources.omega_z);

  if (simulation_parameters.velocity_sources.rotating_frame_type ==
      Parameters::VelocitySource::RotatingFrameType::srf)
    solution_output_structs.emplace_back(
      std::in_place_type<OutputStructPostprocessor<dim, VectorType>>,
      *this->dof_handler,
      solution,
      std::make_shared<SRFPostprocessor<dim>>(srf));

  // Add subdomain id output
  Vector<float> subdomain(this->triangulation->n_active_cells());
  for (unsigned int i = 0; i < subdomain.size(); ++i)
    subdomain(i) = this->triangulation->locally_owned_subdomain();

  solution_output_structs.emplace_back(
    std::in_place_type<OutputStructCellVector>, subdomain, "subdomain");

  // Add fields specific to other physics
  std::vector<OutputStruct<dim, VectorType>> additional_output_structs =
    this->gather_output_hook();

  for (const auto &output_struct : additional_output_structs)
    solution_output_structs.emplace_back(output_struct);
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::write_output_results(
  const VectorType &solution)
{
  TimerOutput::Scope t(this->computing_timer, "Output results");

  const std::string  folder        = simulation_control->get_output_path();
  const std::string  solution_name = simulation_control->get_output_name();
  const unsigned int iter          = simulation_control->get_iteration_number();
  const double       time          = simulation_control->get_current_time();
  const unsigned int subdivision = simulation_control->get_number_subdivision();
  const unsigned int group_files = simulation_control->get_group_files();

  // Vector containing structs with vtu output information
  std::vector<OutputStruct<dim, VectorType>> solution_output_structs;

  // Gather all results in vector container
  gather_output_results(*this->present_solution, solution_output_structs);

  // Create data output object
  DataOut<dim> data_out;

  // Additional flag to enable the output of high-order elements
  DataOutBase::VtkFlags flags;
  if (this->velocity_fem_degree > 1)
    flags.write_higher_order_cells = true;
  data_out.set_flags(flags);

  // Attach DoF handler to data output object
  data_out.attach_dof_handler(*this->dof_handler);

  // Fill data out object with solutions in structs
  for (const auto &solution_output_struct : solution_output_structs)
    {
      if (auto solution_struct =
            std::get_if<OutputStructSolution<dim, VectorType>>(
              &solution_output_struct))
        {
          data_out.add_data_vector(
            solution_struct->dof_handler,
            solution_struct->solution,
            solution_struct->solution_names,
            solution_struct->data_component_interpretation);
        }
      else if (auto vector_struct =
                 std::get_if<OutputStructCellVector>(&solution_output_struct))
        {
          data_out.add_data_vector(vector_struct->solution,
                                   vector_struct->solution_name);
        }
      else if (auto postprocessor_struct =
                 std::get_if<OutputStructPostprocessor<dim, VectorType>>(
                   &solution_output_struct))
        {
          data_out.add_data_vector(postprocessor_struct->dof_handler,
                                   postprocessor_struct->solution,
                                   *postprocessor_struct->data_postprocessor);
        }
    }

  // Add multiphysics output
  std::vector<OutputStruct<dim, GlobalVectorType>> multiphysics_output_structs =
    multiphysics->gather_output_hook_global_vector();

  for (const auto &output_struct : multiphysics_output_structs)
    if (auto solution_struct =
          std::get_if<OutputStructSolution<dim, GlobalVectorType>>(
            &output_struct))
      {
        data_out.add_data_vector(
          solution_struct->dof_handler,
          solution_struct->solution,
          solution_struct->solution_names,
          solution_struct->data_component_interpretation);
      }
    else if (auto vector_struct =
               std::get_if<OutputStructCellVector>(&output_struct))
      {
        data_out.add_data_vector(vector_struct->solution,
                                 vector_struct->solution_name);
      }
    else if (auto postprocessor_struct =
               std::get_if<OutputStructPostprocessor<dim, GlobalVectorType>>(
                 &output_struct))
      {
        data_out.add_data_vector(postprocessor_struct->dof_handler,
                                 postprocessor_struct->solution,
                                 *postprocessor_struct->data_postprocessor);
      }

  // Add multiphysics block vector solution
  std::vector<OutputStruct<dim, GlobalBlockVectorType>>
    multiphysics_output_structs_block =
      multiphysics->gather_output_hook_global_block_vector();
  for (const auto &output_struct : multiphysics_output_structs_block)
    if (auto solution_struct =
          std::get_if<OutputStructSolution<dim, GlobalBlockVectorType>>(
            &output_struct))
      {
        data_out.add_data_vector(
          solution_struct->dof_handler,
          solution_struct->solution,
          solution_struct->solution_names,
          solution_struct->data_component_interpretation);
      }
    else if (auto vector_struct =
               std::get_if<OutputStructCellVector>(&output_struct))
      {
        data_out.add_data_vector(vector_struct->solution,
                                 vector_struct->solution_name);
      }
    else if (auto postprocessor_struct = std::get_if<
               OutputStructPostprocessor<dim, GlobalBlockVectorType>>(
               &output_struct))
      {
        data_out.add_data_vector(postprocessor_struct->dof_handler,
                                 postprocessor_struct->solution,
                                 *postprocessor_struct->data_postprocessor);
      }


  // Build the patches and write the output
  data_out.build_patches(*this->get_mapping(),
                         subdivision,
                         DataOut<dim>::curved_inner_cells);

  write_vtu_and_pvd<dim>(this->pvdhandler,
                         data_out,
                         folder,
                         solution_name,
                         time,
                         iter,
                         group_files,
                         this->mpi_communicator);

  if (simulation_control->get_output_boundaries() &&
      (simulation_control->get_iteration_number() == 0 ||
       simulation_parameters.mortar_parameters.enable))
    {
      DataOutFaces<dim> data_out_faces;

      // Add the additional flag to enable high-order cells output when the
      // velocity interpolation degree is larger than 1
      DataOutBase::VtkFlags flags;
      if (this->velocity_fem_degree > 1)
        flags.write_higher_order_cells = true;
      data_out_faces.set_flags(flags);

      BoundaryPostprocessor<dim> boundary_id;
      data_out_faces.attach_dof_handler(*this->dof_handler);
      data_out_faces.add_data_vector(solution, boundary_id);
      data_out_faces.build_patches(*this->get_mapping(), subdivision);

      write_boundaries_vtu_and_pvd<dim>(this->pvdhandler_boundary,
                                        data_out_faces,
                                        folder,
                                        time,
                                        iter,
                                        group_files,
                                        this->mpi_communicator);
    }
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::write_output_forces()
{
  TimerOutput::Scope t(this->computing_timer, "Output forces");
  if (this->this_mpi_process == 0)
    {
      for (auto const &[boundary_id, type] :
           simulation_parameters.boundary_conditions.type)
        {
          std::string filename =
            simulation_parameters.simulation_control.output_folder +
            simulation_parameters.forces_parameters.force_output_name + "." +
            Utilities::int_to_string(boundary_id, 2) + ".dat";
          std::ofstream output(filename.c_str());

          forces_tables[boundary_id].write_text(output);
        }
    }
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::write_output_torques()
{
  TimerOutput::Scope t(this->computing_timer, "Output torques");
  if (this->this_mpi_process == 0)
    {
      for (auto const &[boundary_id, type] :
           simulation_parameters.boundary_conditions.type)
        {
          std::string filename =
            simulation_parameters.simulation_control.output_folder +
            simulation_parameters.forces_parameters.torque_output_name + "." +
            Utilities::int_to_string(boundary_id, 2) + ".dat";
          std::ofstream output(filename.c_str());

          this->torques_tables[boundary_id].write_text(output);
        }
    }
}

template <int dim, typename VectorType, typename DofsType>
std::vector<OutputStructTableHandler>
NavierStokesBase<dim, VectorType, DofsType>::gather_tables()
{
  std::vector<OutputStructTableHandler> table_output_structs;
  const Parameters::PostProcessing<dim> post_processing =
    this->simulation_parameters.post_processing;
  std::string prefix =
    this->simulation_parameters.simulation_control.output_folder;

  if (post_processing.calculate_enstrophy)
    table_output_structs.emplace_back(this->enstrophy_table,
                                      prefix +
                                        post_processing.enstrophy_output_name);
  if (post_processing.calculate_kinetic_energy)
    table_output_structs.emplace_back(
      this->kinetic_energy_table,
      prefix + post_processing.kinetic_energy_output_name);
  if (post_processing.calculate_pressure_power)
    table_output_structs.emplace_back(
      this->pressure_power_table,
      prefix + post_processing.pressure_power_output_name);
  if (post_processing.calculate_viscous_dissipation)
    table_output_structs.emplace_back(
      this->viscous_dissipation_table,
      prefix + post_processing.viscous_dissipation_output_name);
  if (post_processing.calculate_apparent_viscosity)
    table_output_structs.emplace_back(
      this->apparent_viscosity_table,
      prefix + post_processing.apparent_viscosity_output_name);
  if (post_processing.calculate_flow_rate)
    table_output_structs.emplace_back(this->flow_rate_table,
                                      prefix +
                                        post_processing.flow_rate_output_name);
  if (post_processing.calculate_pressure_drop)
    table_output_structs.emplace_back(
      this->pressure_drop_table,
      prefix + post_processing.pressure_drop_output_name);
  if (this->simulation_parameters.forces_parameters.calculate_force)
    for (auto const &[boundary_id, type] :
         this->simulation_parameters.boundary_conditions.type)
      {
        table_output_structs.emplace_back(
          this->forces_tables[boundary_id],
          prefix +
            this->simulation_parameters.forces_parameters.force_output_name +
            "_" + Utilities::int_to_string(boundary_id, 2));
      }
  if (this->simulation_parameters.forces_parameters.calculate_torque)
    for (auto const &[boundary_id, type] :
         this->simulation_parameters.boundary_conditions.type)
      {
        table_output_structs.emplace_back(
          this->torques_tables[boundary_id],
          prefix +
            this->simulation_parameters.forces_parameters.torque_output_name +
            "_" + Utilities::int_to_string(boundary_id, 2));
      }
  if (this->simulation_parameters.analytical_solution->calculate_error())
    table_output_structs.emplace_back(
      this->error_table,
      prefix + this->simulation_parameters.analytical_solution->get_filename() +
        "_FD");

  return table_output_structs;
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::write_checkpoint()
{
  TimerOutput::Scope timer(this->computing_timer, "Write checkpoint");
  const std::string  prefix = this->get_checkpoint_prefix();
  if (Utilities::MPI::this_mpi_process(this->mpi_communicator) == 0)
    {
      simulation_control->save(prefix);
      this->pvdhandler.save(prefix);

      if (simulation_parameters.flow_control.enable_flow_control)
        this->flow_control.save(prefix);

      if (this->simulation_control->get_output_boundaries())
        {
          const std::string prefix_boundary =
            this->get_checkpoint_prefix() + ".boundary";

          this->pvdhandler_boundary.save(prefix_boundary);
        }
    }

  std::vector<const VectorType *> sol_set_transfer;
  sol_set_transfer.emplace_back(&(*this->present_solution));
  for (unsigned int i = 0; i < previous_solutions->size(); ++i)
    {
      sol_set_transfer.emplace_back(&(*previous_solutions)[i]);
    }

  if (this->average_velocities_are_enabled())
    {
      std::vector<const VectorType *> av_set_transfer =
        this->average_velocities->save(prefix);

      // Insert average velocities vectors into the set transfer vector
      sol_set_transfer.insert(sol_set_transfer.end(),
                              av_set_transfer.begin(),
                              av_set_transfer.end());
    }

  SolutionTransfer<dim, VectorType> system_trans_vectors(*this->dof_handler);
  system_trans_vectors.prepare_for_serialization(sol_set_transfer);

  multiphysics->write_checkpoint(this->get_checkpoint_slot_label());

  if (auto tria = dynamic_cast<parallel::distributed::Triangulation<dim> *>(
        this->triangulation.get()))
    {
      tria->save(prefix + ".triangulation");
    }

  // Serialize all post-processing tables that are currently used
  const std::vector<OutputStructTableHandler> &table_output_structs =
    this->gather_tables();
  serialize_tables_vector(table_output_structs,
                          this->get_checkpoint_slot_label(),
                          this->mpi_communicator);
}

template <int dim, typename VectorType, typename DofsType>
std::string
NavierStokesBase<dim, VectorType, DofsType>::get_checkpoint_prefix() const
{
  return this->simulation_parameters.simulation_control.output_folder +
         this->simulation_parameters.restart_parameters.filename +
         this->get_checkpoint_slot_label();
}

template <int dim, typename VectorType, typename DofsType>
std::string
NavierStokesBase<dim, VectorType, DofsType>::get_checkpoint_slot_label() const
{
  return "_" + Utilities::int_to_string(
                 this->checkpoint_controller.get_next_checkpoint_id());
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::
  rescale_pressure_dofs_in_newton_update()
{
  const double pressure_scaling_factor =
    simulation_parameters.stabilization.pressure_scaling_factor;

  // We skip the function if the factor has a value of 1
  if (abs(pressure_scaling_factor - 1) < 1e-8)
    return;

  TimerOutput::Scope t(this->computing_timer, "Rescale pressure");

  const unsigned int                   dofs_per_cell = this->fe->dofs_per_cell;
  std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);
  // Map used to keep track of which DOFs have been looped over
  std::unordered_set<unsigned int> rescaled_dofs_set;
  rescaled_dofs_set.clear();
  for (const auto &cell : dof_handler->active_cell_iterators())
    {
      if (cell->is_locally_owned() || cell->is_ghost())
        {
          cell->get_dof_indices(local_dof_indices);
          for (unsigned int j = 0; j < local_dof_indices.size(); ++j)
            {
              const unsigned int global_id = local_dof_indices[j];
              // We check if we have already checked this DOF
              auto iterator = rescaled_dofs_set.find(global_id);
              if (iterator == rescaled_dofs_set.end())
                {
                  const int component_index =
                    this->fe->system_to_component_index(j).first;
                  if (this->dof_handler->locally_owned_dofs().is_element(
                        global_id) &&
                      component_index == dim)
                    {
                      this->newton_update(global_id) =
                        this->newton_update(global_id) *
                        pressure_scaling_factor;
                    }
                  rescaled_dofs_set.insert(global_id);
                }
            }
        }
    }
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::output_newton_update_norms()
{
  TimerOutput::Scope t(this->computing_timer,
                       "Calculate and output norms after Newton its");

  if constexpr (std::is_same_v<VectorType, GlobalVectorType> ||
                std::is_same_v<VectorType,
                               LinearAlgebra::distributed::Vector<double>>)
    {
      FEValuesExtractors::Vector velocities(0);
      FEValuesExtractors::Scalar pressure(dim);

      ComponentMask velocity_mask = fe->component_mask(velocities);
      ComponentMask pressure_mask = fe->component_mask(pressure);

      const std::vector<IndexSet> index_set_velocity =
        DoFTools::locally_owned_dofs_per_component(*dof_handler, velocity_mask);
      const std::vector<IndexSet> index_set_pressure =
        DoFTools::locally_owned_dofs_per_component(*dof_handler, pressure_mask);

      double local_sum = 0.0;
      double local_max = std::numeric_limits<double>::lowest();

      for (int d = 0; d < dim; ++d)
        {
          for (const auto &j : index_set_velocity[d])
            {
              double dof_newton_update = newton_update[j];
              local_sum += dof_newton_update * dof_newton_update;
              local_max = std::max(local_max, std::abs(dof_newton_update));
            }
        }

      double global_velocity_l2_norm =
        std::sqrt(Utilities::MPI::sum(local_sum, this->mpi_communicator));
      double global_velocity_linfty_norm =
        Utilities::MPI::max(local_max, this->mpi_communicator);

      local_sum = 0.0;
      local_max = std::numeric_limits<double>::lowest();

      for (const auto &j : index_set_pressure[dim])
        {
          double dof_newton_update = newton_update[j];
          local_sum += dof_newton_update * dof_newton_update;
          local_max = std::max(local_max, std::abs(dof_newton_update));
        }

      double global_pressure_l2_norm =
        std::sqrt(Utilities::MPI::sum(local_sum, this->mpi_communicator));
      double global_pressure_linfty_norm =
        Utilities::MPI::max(local_max, this->mpi_communicator);

      this->pcout << "\n\t  ||du||_L2 = " << std::setw(6)
                  << global_velocity_l2_norm << std::setw(6)
                  << "\t  ||du||_Linfty = " << global_velocity_linfty_norm
                  << std::endl;
      this->pcout << "\t  ||dp||_L2 = " << std::setw(6)
                  << global_pressure_l2_norm << std::setw(6)
                  << "\t  ||dp||_Linfty = " << global_pressure_linfty_norm
                  << std::endl;
    }
  if constexpr (std::is_same_v<VectorType, GlobalBlockVectorType>)
    {
      this->pcout << "\t  ||du||_L2 = " << std::setw(6)
                  << newton_update.block(0).l2_norm() << std::setw(6)
                  << "\t  ||du||_Linfty = "
                  << newton_update.block(0).linfty_norm() << std::endl;
      this->pcout << "\t  ||dp||_L2 = " << std::setw(6)
                  << newton_update.block(1).l2_norm() << std::setw(6)
                  << "\t  ||dp||_Linfty = "
                  << newton_update.block(1).linfty_norm() << std::endl;
    }
}

template <int dim, typename VectorType, typename DofsType>
inline VectorType
NavierStokesBase<dim, VectorType, DofsType>::init_temporary_vector()
{
  VectorType tmp;

  if constexpr (std::is_same_v<VectorType, GlobalVectorType> ||
                std::is_same_v<VectorType, GlobalBlockVectorType>)
    tmp.reinit(locally_owned_dofs, this->mpi_communicator);

  else if constexpr (std::is_same_v<VectorType,
                                    LinearAlgebra::distributed::Vector<double>>)
    tmp.reinit(locally_owned_dofs,
               locally_relevant_dofs,
               this->mpi_communicator);

  return tmp;
}

template <int dim, typename VectorType, typename DofsType>
void
NavierStokesBase<dim, VectorType, DofsType>::connect_mortar_weight_signals()
{
  if (!this->simulation_parameters.mortar_parameters.enable)
    return;

  if (dynamic_cast<parallel::distributed::Triangulation<dim> *>(
        this->triangulation.get()) == nullptr)
    return;

  auto &tria = *dynamic_cast<parallel::distributed::Triangulation<dim> *>(
    this->triangulation.get());

  tria.signals.weight.connect(
    [this](const typename parallel::distributed::Triangulation<
             dim>::cell_iterator &cell,
           const CellStatus /*status*/) -> unsigned int {
      // Default cell weight used for all cells
      const unsigned int base_weight = 1000;

      // Check if this cell touches a mortar boundary
      const unsigned int rotor_bid =
        simulation_parameters.mortar_parameters.rotor_boundary_id;
      const unsigned int stator_bid =
        simulation_parameters.mortar_parameters.stator_boundary_id;

      if (cell->is_locally_owned())
        {
          for (const auto face_no : cell->face_indices())
            {
              const auto face = cell->face(face_no);
              if (face->at_boundary() && (face->boundary_id() == rotor_bid ||
                                          face->boundary_id() == stator_bid))
                {
                  // Return higher weight for mortar cells
                  return simulation_parameters.mortar_parameters.cell_weight;
                }
            }
        }

      return base_weight;
    });
}

// Pre-compile the 2D and 3D version with the types that can occur
template class NavierStokesBase<2, GlobalVectorType, IndexSet>;
template class NavierStokesBase<3, GlobalVectorType, IndexSet>;
template class NavierStokesBase<2,
                                GlobalBlockVectorType,
                                std::vector<IndexSet>>;
template class NavierStokesBase<3,
                                GlobalBlockVectorType,
                                std::vector<IndexSet>>;

#ifndef LETHE_USE_LDV
template class NavierStokesBase<2,
                                LinearAlgebra::distributed::Vector<double>,
                                IndexSet>;
template class NavierStokesBase<3,
                                LinearAlgebra::distributed::Vector<double>,
                                IndexSet>;
#endif
