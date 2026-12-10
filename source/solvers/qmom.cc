// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/bdf.h>
#include <core/dimensionality.h>
#include <core/parameters.h>
#include <core/parameters_multiphysics.h>
#include <core/qmom_boundary_conditions.h>
#include <core/utilities.h>
#include <core/vector.h>

#include <solvers/copy_data.h>
#include <solvers/qmom.h>
#include <solvers/qmom_scratch_data.h>

#include <deal.II/base/exceptions.h>
#include <deal.II/base/function.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/numbers.h>
#include <deal.II/base/point.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/tensor.h>
#include <deal.II/base/utilities.h>

#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/component_mask.h>
#include <deal.II/fe/fe_dgq.h>
#include <deal.II/fe/fe_simplex_p.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/fe_values_extractors.h>
#include <deal.II/fe/mapping_fe.h>
#include <deal.II/fe/mapping_q.h>

#include <deal.II/grid/grid_tools.h>

#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/solver_control.h>
#include <deal.II/lac/sparsity_tools.h>
#include <deal.II/lac/trilinos_precondition.h>
#include <deal.II/lac/trilinos_solver.h>

#include <deal.II/meshworker/mesh_loop.h>

#include <deal.II/numerics/data_component_interpretation.h>
#include <deal.II/numerics/vector_tools.h>

#ifdef LETHE_WITH_QMOMKIT
#  include <qmomkit/moment_set.hpp>
#  include <qmomkit/moment_source.hpp>
#  include <qmomkit/node_advection.hpp>
#  include <qmomkit/phase_space_evolution.hpp>
#  include <qmomkit/qmom.hpp>
#endif

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

template <int dim>
QMOM<dim>::QMOM(
  MultiphysicsInterface<dim>      *multiphysics_interface,
  const SimulationParameters<dim> &p_simulation_parameters,
  const std::shared_ptr<parallel::DistributedTriangulationBase<dim>>
                                           &p_triangulation,
  const std::shared_ptr<SimulationControl> &p_simulation_control)
  : AuxiliaryPhysics<dim, GlobalVectorType>()
  , n_scalars(
      p_simulation_parameters.multiphysics.qmom_parameters.number_of_scalars)
  , n_moments(
      p_simulation_parameters.multiphysics.qmom_parameters.number_of_moments)
  , n_components(n_scalars + n_moments)
  , has_phase_space_mechanism(
      p_simulation_parameters.multiphysics.qmom_parameters.enable_growth ||
      p_simulation_parameters.multiphysics.qmom_parameters.enable_nucleation ||
      p_simulation_parameters.multiphysics.qmom_parameters.enable_coalescence)
  , multiphysics(multiphysics_interface)
  , computing_timer(p_triangulation->get_mpi_communicator(),
                    this->pcout,
                    TimerOutput::never,
                    TimerOutput::wall_times)
  , simulation_parameters(p_simulation_parameters)
  , triangulation(p_triangulation)
  , simulation_control(p_simulation_control)
  , dof_handler(std::make_shared<DoFHandler<dim>>(*triangulation))
{
  const Parameters::QMOM &qmom_parameters =
    simulation_parameters.multiphysics.qmom_parameters;

  // Relative tolerance used to compare parameter values
  constexpr double parameter_relative_tolerance = 1e-12;
  const auto       values_are_equal             = [](const double first_value,
                                   const double second_value) {
    return std::abs(first_value - second_value) <=
           parameter_relative_tolerance *
             std::max({1., std::abs(first_value), std::abs(second_value)});
  };

  // The QMOM phase properties and operating conditions are given in SI units
  // and are not rescaled by the dimensionality subsection
  const Parameters::Dimensionality &dimensionality =
    simulation_parameters.dimensionality;
  const bool dimensionality_is_si =
    values_are_equal(dimensionality.length, 1.) &&
    values_are_equal(dimensionality.mass, 1.) &&
    values_are_equal(dimensionality.time, 1.) &&
    values_are_equal(dimensionality.temperature, 1.);
  AssertThrow(dimensionality_is_si,
              QMOMDimensionalityError(
                "length = " + std::to_string(dimensionality.length) +
                ", mass = " + std::to_string(dimensionality.mass) +
                ", time = " + std::to_string(dimensionality.time) +
                " and temperature = " +
                std::to_string(dimensionality.temperature)));

  // The transport uses the fluid velocity without mesh velocity correction
  AssertThrow(!simulation_parameters.ale.enabled(),
              ExcMessage("The QMOM physics does not support the arbitrary "
                         "Lagrangian-Eulerian (ALE) formulation yet."));

  // The aqueous and organic phases form a single fluid, whose QMOM properties
  // are used by the phase-space evolution
  AssertThrow(
    simulation_parameters.physical_properties_manager.get_number_of_fluids() ==
      1,
    QMOMInvalidNumberOfFluids(simulation_parameters.physical_properties_manager
                                .get_number_of_fluids()));

  // The steady state of the Lie splitting depends on the time step, and the
  // phase-space evolution needs a physical time step
  using TimeSteppingMethod = Parameters::SimulationControl::TimeSteppingMethod;
  const TimeSteppingMethod method =
    simulation_parameters.simulation_control.method;
  AssertThrow(method == TimeSteppingMethod::bdf1 ||
                method == TimeSteppingMethod::bdf2 ||
                method == TimeSteppingMethod::bdf3,
              ExcMessage("The QMOM physics only supports the bdf1, bdf2 and "
                         "bdf3 time-stepping methods, but \"method\" is " +
                         enum_to_string(method) +
                         " in the simulation control subsection. Set it to "
                         "bdf1, bdf2 or bdf3."));
  // With the Lie splitting, the previous solutions of the BDF scheme include
  // the changes of the previous phase-space steps. A BDF scheme of order 2 or
  // 3 extrapolates them, so that the transport repeats part of these changes,
  // even without velocity. The Lie splitting is first-order accurate, so the
  // bdf1 scheme loses no accuracy.
  AssertThrow(!this->has_phase_space_mechanism ||
                method == TimeSteppingMethod::bdf1,
              ExcMessage("The growth, nucleation and coalescence of the QMOM "
                         "physics only support the bdf1 time-stepping method, "
                         "but \"method\" is " +
                         enum_to_string(method) +
                         " in the simulation control subsection. Set it to "
                         "bdf1."));
  AssertThrow(qmom_parameters.splitting_scheme ==
                Parameters::QMOMSplittingScheme::lie,
              ExcMessage("The strang splitting scheme of the QMOM physics is "
                         "not implemented yet. Set \"splitting scheme\" to lie "
                         "in the QMOM subsection."));

  // Growth, nucleation and coalescence of the particles in phase space
  this->phase_space_source_terms =
    std::make_unique<QMOMSourceTerms>(qmom_parameters);

  // Transport matrices: the advection matrix, shared by all the moments, then
  // the advection-diffusion matrix of each scalar
  system_matrices.resize(1 + n_scalars);
  ilu_preconditioners.resize(1 + n_scalars);
  amg_preconditioners.resize(1 + n_scalars);

  this->pcout << std::setprecision(simulation_control->get_log_precision())
              << std::scientific;

  // Names of the components, used for the output and the error table
  this->component_names = qmom_parameters.scalar_names;
  for (unsigned int i_moment = 0; i_moment < this->n_moments; ++i_moment)
    this->component_names.emplace_back("moment_" + std::to_string(i_moment));

  // All the components share the same scalar discontinuous element
  const unsigned int qmom_degree =
    simulation_parameters.fem_parameters.qmom_degree;
  if (simulation_parameters.mesh.simplex)
    {
      // Simplex meshes (triangles and tetrahedra)
      fe              = std::make_unique<FE_SimplexDGP<dim>>(qmom_degree);
      mapping         = std::make_shared<MappingFE<dim>>(FE_SimplexP<dim>(1));
      cell_quadrature = std::make_unique<QGaussSimplex<dim>>(qmom_degree + 1);
      face_quadrature =
        std::make_unique<QGaussSimplex<dim - 1>>(qmom_degree + 1);
    }
  else
    {
      // Quadrilateral and hexahedral meshes. A degree of 0 still requires a
      // linear mapping.
      fe      = std::make_unique<FE_DGQ<dim>>(qmom_degree);
      mapping = std::make_shared<MappingQ<dim>>(std::max(1U, qmom_degree));
      cell_quadrature = std::make_unique<QGauss<dim>>(qmom_degree + 1);
      face_quadrature = std::make_unique<QGauss<dim - 1>>(qmom_degree + 1);
    }

  // Functions of all the components. The scalars are given by one expression
  // each, while the moments are computed from the particle size distribution,
  // which always gives n_moments moments: the constructors therefore only
  // verify the number of expressions given for the scalars.
  initial_conditions = std::make_shared<QMOMFieldFunction<dim>>(
    simulation_parameters.initial_condition->qmom,
    this->n_scalars,
    this->n_moments,
    "initial conditions");
  for (const auto &[boundary_id, functions] :
       simulation_parameters.qmom_boundary_conditions.dirichlet)
    dirichlet_functions[boundary_id] = std::make_shared<QMOMFieldFunction<dim>>(
      functions,
      this->n_scalars,
      this->n_moments,
      "Dirichlet boundary condition of boundary id " +
        std::to_string(boundary_id));
  source_term = std::make_shared<QMOMFieldFunction<dim>>(
    simulation_parameters.source_term.qmom_source,
    this->n_scalars,
    this->n_moments,
    "source term");
  analytical_solution = std::make_shared<QMOMFieldFunction<dim>>(
    simulation_parameters.analytical_solution->qmom,
    this->n_scalars,
    this->n_moments,
    "analytical solution");

  present_solutions.resize(this->n_components);
  previous_solutions.assign(this->n_components,
                            std::vector<GlobalVectorType>(
                              maximum_number_of_previous_solutions()));
  system_rhs.resize(this->n_components);

  // Solution transfer, for mesh adaptation and restarts
  solution_transfer =
    std::make_shared<SolutionTransfer<dim, GlobalVectorType>>(*dof_handler);
}

template <int dim>
std::vector<OutputStruct<dim, GlobalVectorType>>
QMOM<dim>::gather_output_hook()
{
  std::vector<OutputStruct<dim, GlobalVectorType>> solution_output_structs;
  solution_output_structs.reserve(this->n_components);

  // Each component is stored in its own vector, which is output as a scalar
  // named after the component
  for (unsigned int component = 0; component < this->n_components; ++component)
    solution_output_structs.emplace_back(
      std::in_place_type<OutputStructSolution<dim, GlobalVectorType>>,
      *dof_handler,
      present_solutions[component],
      std::vector<std::string>{this->component_names[component]},
      std::vector<DataComponentInterpretation::DataComponentInterpretation>{
        DataComponentInterpretation::component_is_scalar});

  return solution_output_structs;
}

template <int dim>
void
QMOM<dim>::finish_simulation()
{
  const unsigned int this_mpi_process =
    Utilities::MPI::this_mpi_process(triangulation->get_mpi_communicator());

  if (this_mpi_process == 0 &&
      simulation_parameters.analytical_solution->calculate_error() &&
      simulation_parameters.analytical_solution->verbosity ==
        Parameters::Verbosity::verbose)
    {
      for (const std::string &component_name : this->component_names)
        {
          error_table.set_scientific("relative_error_" + component_name, true);
          error_table.set_precision("relative_error_" + component_name,
                                    simulation_control->get_log_precision());
        }
      error_table.write_text(std::cout);
    }

  if (simulation_parameters.timer.type == Parameters::Timer::Type::end)
    {
      announce_string(this->pcout, "QMOM");
      this->pcout << std::defaultfloat;
      computing_timer.print_summary();
      this->pcout << std::scientific;
    }
}

template <int dim>
void
QMOM<dim>::percolate_time_vectors()
{
  for (unsigned int component = 0; component < this->n_components; ++component)
    {
      std::vector<GlobalVectorType> &component_previous_solutions =
        previous_solutions[component];
      for (unsigned int i_previous_solution =
             component_previous_solutions.size() - 1;
           i_previous_solution > 0;
           --i_previous_solution)
        component_previous_solutions[i_previous_solution] =
          component_previous_solutions[i_previous_solution - 1];
      component_previous_solutions[0] = present_solutions[component];
    }
}

template <int dim>
void
QMOM<dim>::postprocess(bool first_iteration)
{
  if (simulation_parameters.analytical_solution->calculate_error() &&
      !first_iteration)
    {
      TimerOutput::Scope t(computing_timer, "Calculate L2 errors");

      const std::vector<double> errors = calculate_L2_errors();

      error_table.add_value("time", simulation_control->get_current_time());
      for (unsigned int component = 0; component < this->n_components;
           ++component)
        {
          error_table.add_value("relative_error_" +
                                  this->component_names[component],
                                errors[component]);
          error_table.set_scientific("relative_error_" +
                                       this->component_names[component],
                                     true);
        }

      if (Utilities::MPI::this_mpi_process(
            triangulation->get_mpi_communicator()) == 0)
        {
          const std::string filename =
            simulation_parameters.simulation_control.output_folder +
            simulation_parameters.analytical_solution->get_filename() +
            "_qmom.dat";
          std::ofstream output(filename.c_str());
          error_table.write_text(output);
        }

      if (simulation_parameters.analytical_solution->verbosity ==
          Parameters::Verbosity::verbose)
        for (unsigned int component = 0; component < this->n_components;
             ++component)
          this->pcout << "Relative L2 error "
                      << this->component_names[component] << ": "
                      << errors[component] << std::endl;
    }

  if (simulation_parameters.post_processing.calculate_qmom_statistics)
    {
      calculate_statistics();

      if (simulation_control->get_iteration_number() %
              simulation_parameters.post_processing.output_frequency ==
            0 &&
          Utilities::MPI::this_mpi_process(
            triangulation->get_mpi_communicator()) == 0)
        {
          const std::string filename =
            simulation_parameters.simulation_control.output_folder +
            simulation_parameters.post_processing.qmom_statistics_name + ".dat";
          std::ofstream output(filename.c_str());
          statistics_table.write_text(output);
        }
    }

  // Calculate the flow rates of the components through every boundary
  if (simulation_parameters.post_processing.calculate_qmom_flow_rate)
    {
      TimerOutput::Scope t(computing_timer, "Calculate QMOM flow rate");

      if (simulation_parameters.post_processing.verbosity ==
          Parameters::Verbosity::verbose)
        announce_string(this->pcout, "QMOM flow rates");

      const std::map<types::boundary_id, std::vector<double>> qmom_flow_rates =
        multiphysics->fluid_dynamics_is_block() ?
          postprocess_qmom_flow_rate(
            multiphysics->get_block_solution(PhysicsID::fluid_dynamics)) :
          postprocess_qmom_flow_rate(
            multiphysics->get_solution(PhysicsID::fluid_dynamics));
      write_qmom_flow_rates(qmom_flow_rates);
    }
}

template <int dim>
void
QMOM<dim>::output_per_iteration_timer()
{
  announce_string(this->pcout, "QMOM");
  this->pcout << std::defaultfloat;
  computing_timer.print_summary();
  this->pcout << std::scientific;
  computing_timer.reset();
}

template <int dim>
template <typename VectorType>
std::map<types::boundary_id, std::vector<double>>
QMOM<dim>::postprocess_qmom_flow_rate(
  const VectorType &current_solution_fd) const
{
  const unsigned int n_q_points_face = face_quadrature->size();

  // Values of the components on the boundary faces, inside the domain
  FEFaceValues<dim>   fe_face_values_qmom(*mapping,
                                        *fe,
                                        *face_quadrature,
                                        update_values | update_JxW_values |
                                          update_normal_vectors |
                                          update_quadrature_points);
  std::vector<double> component_values(n_q_points_face);

  // Values of the components imposed by the Dirichlet boundary conditions
  std::vector<Vector<double>> dirichlet_values(n_q_points_face,
                                               Vector<double>(n_components));

  // Velocity on the boundary faces
  const DoFHandler<dim> &dof_handler_fd =
    multiphysics->get_dof_handler(PhysicsID::fluid_dynamics);
  const FEValuesExtractors::Vector velocities(0);
  FEFaceValues<dim>                fe_face_values_fd(*mapping,
                                      dof_handler_fd.get_fe(),
                                      *face_quadrature,
                                      update_values);
  std::vector<Tensor<1, dim>>      velocity_values(n_q_points_face);

  // Volumetric flux through the face at each quadrature point: (u . n) JxW
  std::vector<double> volumetric_fluxes(n_q_points_face);

  // Every rank holds the flow rates of every boundary, so that they are all
  // summed by every rank. The last entry is the volumetric flow rate.
  std::map<types::boundary_id, std::vector<double>> qmom_flow_rates;
  for (const auto &[boundary_id, boundary_type] :
       simulation_parameters.qmom_boundary_conditions.type)
    qmom_flow_rates[boundary_id] = std::vector<double>(n_components + 1, 0.);

  for (const auto &cell : dof_handler->active_cell_iterators())
    {
      if (!cell->is_locally_owned() || !cell->at_boundary())
        continue;

      for (const auto face : cell->face_indices())
        {
          if (!cell->face(face)->at_boundary())
            continue;

          const types::boundary_id boundary_id =
            cell->face(face)->boundary_id();
          const BoundaryConditions::QMOMBoundaryType boundary_type =
            simulation_parameters.qmom_boundary_conditions.type.at(boundary_id);
          std::vector<double> &boundary_flow_rates =
            qmom_flow_rates.at(boundary_id);

          // Fluid dynamics cell of the same triangulation
          const typename DoFHandler<dim>::active_cell_iterator cell_fd(
            &(*triangulation), cell->level(), cell->index(), &dof_handler_fd);

          fe_face_values_fd.reinit(cell_fd, face);
          fe_face_values_fd[velocities].get_function_values(current_solution_fd,
                                                            velocity_values);
          fe_face_values_qmom.reinit(cell, face);

          for (unsigned int q = 0; q < n_q_points_face; ++q)
            {
              // Outward normal: the outflow is positive
              volumetric_fluxes[q] = velocity_values[q] *
                                     fe_face_values_qmom.normal_vector(q) *
                                     fe_face_values_qmom.JxW(q);
              boundary_flow_rates[n_components] += volumetric_fluxes[q];
            }

          // The flow rates of the components are the upwind fluxes of the
          // assembly: no flux crosses a boundary of type noflux
          if (boundary_type == BoundaryConditions::QMOMBoundaryType::noflux)
            continue;

          // Where the flow enters through a Dirichlet boundary, the imposed
          // values enter the domain. Nothing enters through an outlet.
          const bool is_dirichlet =
            boundary_type == BoundaryConditions::QMOMBoundaryType::dirichlet;
          if (is_dirichlet)
            {
              const QMOMFieldFunction<dim> &dirichlet_function =
                *dirichlet_functions.at(boundary_id);
              for (unsigned int q = 0; q < n_q_points_face; ++q)
                if (volumetric_fluxes[q] < 0.)
                  dirichlet_function.vector_value(
                    fe_face_values_qmom.quadrature_point(q),
                    dirichlet_values[q]);
            }

          for (unsigned int component = 0; component < n_components;
               ++component)
            {
              fe_face_values_qmom.get_function_values(
                present_solutions[component], component_values);
              for (unsigned int q = 0; q < n_q_points_face; ++q)
                {
                  // Where the flow leaves the domain, the values inside the
                  // domain leave it
                  if (volumetric_fluxes[q] > 0.)
                    boundary_flow_rates[component] +=
                      component_values[q] * volumetric_fluxes[q];
                  else if (is_dirichlet && volumetric_fluxes[q] < 0.)
                    boundary_flow_rates[component] +=
                      dirichlet_values[q][component] * volumetric_fluxes[q];
                }
            }
        }
    }

  const MPI_Comm mpi_communicator = triangulation->get_mpi_communicator();
  for (auto &[boundary_id, boundary_flow_rates] : qmom_flow_rates)
    Utilities::MPI::sum(boundary_flow_rates,
                        mpi_communicator,
                        boundary_flow_rates);

  return qmom_flow_rates;
}

template <int dim>
void
QMOM<dim>::write_qmom_flow_rates(
  const std::map<types::boundary_id, std::vector<double>> &qmom_flow_rates)
{
  const auto column_name = [](const std::string       &quantity,
                              const types::boundary_id boundary_id) {
    return quantity + "-" + Utilities::int_to_string(boundary_id, 2);
  };

  // Fill the table
  qmom_flow_rate_table.add_value("time",
                                 simulation_control->get_current_time());
  qmom_flow_rate_table.set_precision("time", 12);
  for (const auto &[boundary_id, boundary_flow_rates] : qmom_flow_rates)
    {
      const std::string volumetric_column =
        column_name("flow-rate", boundary_id);
      qmom_flow_rate_table.add_value(volumetric_column,
                                     boundary_flow_rates[n_components]);
      qmom_flow_rate_table.set_scientific(volumetric_column, true);

      for (unsigned int component = 0; component < n_components; ++component)
        {
          const std::string component_column =
            column_name(component_names[component] + "-flow-rate", boundary_id);
          qmom_flow_rate_table.add_value(component_column,
                                         boundary_flow_rates[component]);
          qmom_flow_rate_table.set_scientific(component_column, true);
        }
    }

  // Console output
  if (simulation_parameters.post_processing.verbosity ==
      Parameters::Verbosity::verbose)
    for (const auto &[boundary_id, boundary_flow_rates] : qmom_flow_rates)
      {
        this->pcout << "Boundary " << boundary_id << std::endl;
        this->pcout << "\t volumetric flow rate: "
                    << boundary_flow_rates[n_components] << std::endl;
        for (unsigned int component = 0; component < n_components; ++component)
          this->pcout << "\t " << component_names[component]
                      << " flow rate: " << boundary_flow_rates[component]
                      << std::endl;
      }

  // Write the table at the output frequency
  if ((simulation_control->get_iteration_number() %
         simulation_parameters.post_processing.output_frequency ==
       0) &&
      Utilities::MPI::this_mpi_process(triangulation->get_mpi_communicator()) ==
        0)
    {
      const std::string filename =
        simulation_parameters.simulation_control.output_folder +
        simulation_parameters.post_processing.qmom_flow_rate_output_name +
        ".dat";
      std::ofstream output(filename.c_str());
      qmom_flow_rate_table.write_text(output);
    }
}

template <int dim>
void
QMOM<dim>::pre_mesh_adaptation()
{
  // The present and previous solutions of all the components are transferred
  // together: present solution of component 0, previous solutions of
  // component 0, present solution of component 1, etc.
  std::vector<const GlobalVectorType *> sol_set_transfer;
  for (unsigned int component = 0; component < this->n_components; ++component)
    {
      sol_set_transfer.emplace_back(&present_solutions[component]);
      for (const GlobalVectorType &previous_solution :
           previous_solutions[component])
        sol_set_transfer.emplace_back(&previous_solution);
    }
  solution_transfer->prepare_for_coarsening_and_refinement(sol_set_transfer);
}

template <int dim>
void
QMOM<dim>::post_mesh_adaptation()
{
  const MPI_Comm mpi_communicator = triangulation->get_mpi_communicator();

  // Set up the vectors for the transfer, in the order of pre_mesh_adaptation()
  std::vector<GlobalVectorType> distributed_solutions(
    this->n_components * (1 + maximum_number_of_previous_solutions()),
    GlobalVectorType(locally_owned_dofs, mpi_communicator));
  std::vector<GlobalVectorType *> output_vectors;
  output_vectors.reserve(distributed_solutions.size());
  for (GlobalVectorType &distributed_solution : distributed_solutions)
    output_vectors.emplace_back(&distributed_solution);

  // Interpolate the present and previous solutions
  solution_transfer->interpolate(output_vectors);

  // Fix on the new mesh
  unsigned int i_vector = 0;
  for (unsigned int component = 0; component < this->n_components; ++component)
    {
      present_solutions[component] = distributed_solutions[i_vector++];
      for (GlobalVectorType &previous_solution : previous_solutions[component])
        previous_solution = distributed_solutions[i_vector++];
    }
}

template <int dim>
void
QMOM<dim>::compute_error_estimate(
  [[maybe_unused]] const std::pair<const Variable,
                                   Parameters::MultipleAdaptationParameters>
                                         &ivar,
  [[maybe_unused]] dealii::Vector<float> &estimated_error_per_cell)
{
  AssertThrow(false,
              ExcMessage("Mesh adaptation based on QMOM variables is not "
                         "implemented yet. Remove the QMOM variables from the "
                         "mesh adaptation subsection."));
}

template <int dim>
void
QMOM<dim>::write_checkpoint(const std::string &checkpoint_slot_label)
{
  // Same order as in pre_mesh_adaptation()
  std::vector<const GlobalVectorType *> sol_set_transfer;
  for (unsigned int component = 0; component < this->n_components; ++component)
    {
      sol_set_transfer.emplace_back(&present_solutions[component]);
      for (const GlobalVectorType &previous_solution :
           previous_solutions[component])
        sol_set_transfer.emplace_back(&previous_solution);
    }

  solution_transfer =
    std::make_shared<SolutionTransfer<dim, GlobalVectorType>>(*dof_handler);
  solution_transfer->prepare_for_serialization(sol_set_transfer);

  // Serialize the post-processing tables
  serialize_tables_vector(gather_tables(),
                          checkpoint_slot_label,
                          triangulation->get_mpi_communicator());
}

template <int dim>
void
QMOM<dim>::read_checkpoint(const std::string &checkpoint_slot_label)
{
  const MPI_Comm mpi_communicator = triangulation->get_mpi_communicator();
  this->pcout << "Reading QMOM checkpoint" << std::endl;

  // Set up the vectors for the deserialization, in the order of
  // write_checkpoint()
  std::vector<GlobalVectorType> distributed_solutions(
    this->n_components * (1 + maximum_number_of_previous_solutions()),
    GlobalVectorType(locally_owned_dofs, mpi_communicator));
  std::vector<GlobalVectorType *> input_vectors;
  input_vectors.reserve(distributed_solutions.size());
  for (GlobalVectorType &distributed_solution : distributed_solutions)
    input_vectors.emplace_back(&distributed_solution);

  solution_transfer->deserialize(input_vectors);

  unsigned int i_vector = 0;
  for (unsigned int component = 0; component < this->n_components; ++component)
    {
      present_solutions[component] = distributed_solutions[i_vector++];
      for (GlobalVectorType &previous_solution : previous_solutions[component])
        previous_solution = distributed_solutions[i_vector++];
    }

  // Deserialize the post-processing tables
  std::vector<OutputStructTableHandler> table_output_structs = gather_tables();
  deserialize_tables_vector(table_output_structs,
                            checkpoint_slot_label,
                            mpi_communicator);
}

template <int dim>
std::vector<OutputStructTableHandler>
QMOM<dim>::gather_tables()
{
  std::vector<OutputStructTableHandler> table_output_structs;

  if (simulation_parameters.post_processing.calculate_qmom_flow_rate)
    table_output_structs.emplace_back(
      qmom_flow_rate_table,
      simulation_parameters.simulation_control.output_folder +
        simulation_parameters.post_processing.qmom_flow_rate_output_name);

  return table_output_structs;
}

template <int dim>
void
QMOM<dim>::define_constraints()
{
  // The discontinuous Galerkin discretization has no hanging-node constraints
  // and imposes the boundary conditions weakly
  constraints.clear();
  constraints.reinit(locally_owned_dofs, locally_relevant_dofs);
  constraints.close();
}

template <int dim>
void
QMOM<dim>::setup_dofs()
{
  dof_handler->distribute_dofs(*fe);

  const MPI_Comm mpi_communicator = triangulation->get_mpi_communicator();

  locally_owned_dofs    = dof_handler->locally_owned_dofs();
  locally_relevant_dofs = DoFTools::extract_locally_relevant_dofs(*dof_handler);

  for (unsigned int component = 0; component < this->n_components; ++component)
    {
      present_solutions[component].reinit(locally_owned_dofs,
                                          locally_relevant_dofs,
                                          mpi_communicator);
      for (GlobalVectorType &previous_solution : previous_solutions[component])
        previous_solution.reinit(locally_owned_dofs,
                                 locally_relevant_dofs,
                                 mpi_communicator);
      system_rhs[component].reinit(locally_owned_dofs, mpi_communicator);
    }

  define_constraints();

  // Sparse matrix initialization. The upwind fluxes couple the degrees of
  // freedom of neighboring cells, hence the flux sparsity pattern.
  DynamicSparsityPattern dsp(locally_relevant_dofs);
  DoFTools::make_flux_sparsity_pattern(*dof_handler,
                                       dsp,
                                       constraints,
                                       /*keep_constrained_dofs = */ true);
  SparsityTools::distribute_sparsity_pattern(dsp,
                                             locally_owned_dofs,
                                             mpi_communicator,
                                             locally_relevant_dofs);
  // The diffusion couples the same degrees of freedom as the upwind fluxes,
  // so all the matrices share the flux sparsity pattern
  for (TrilinosWrappers::SparseMatrix &system_matrix : system_matrices)
    system_matrix.reinit(locally_owned_dofs,
                         locally_owned_dofs,
                         dsp,
                         mpi_communicator);
  if (n_scalars > 0)
    diffusion_matrix.reinit(locally_owned_dofs,
                            locally_owned_dofs,
                            dsp,
                            mpi_communicator);
  diffusion_matrix_is_assembled = false;

  this->pcout << "   Number of QMOM degrees of freedom: "
              << this->n_components * dof_handler->n_dofs() << " ("
              << this->n_components << " components of "
              << dof_handler->n_dofs() << ")" << std::endl;

  // Provide the QMOM dof_handler and mapping to the multiphysics interface.
  // The solution vectors, one per component, are not provided.
  multiphysics->set_dof_handler(PhysicsID::qmom, dof_handler);
  multiphysics->set_mapping(PhysicsID::qmom, mapping);
}

template <int dim>
void
QMOM<dim>::set_initial_conditions()
{
  initial_conditions->set_time(simulation_control->get_current_time());

  GlobalVectorType interpolated_solution(locally_owned_dofs,
                                         triangulation->get_mpi_communicator());
  for (unsigned int component = 0; component < this->n_components; ++component)
    {
      // Each component is stored in its own vector, with the scalar element:
      // the component of the initial conditions is interpolated as a scalar
      // function
      const ScalarFunctionFromFunctionObject<dim> component_initial_condition(
        [&](const Point<dim> &p) {
          return initial_conditions->value(p, component);
        });
      VectorTools::interpolate(*mapping,
                               *dof_handler,
                               component_initial_condition,
                               interpolated_solution);
      constraints.distribute(interpolated_solution);
      present_solutions[component] = interpolated_solution;
    }

  percolate_time_vectors();
}

template <int dim>
void
QMOM<dim>::update_boundary_conditions()
{
  if (!simulation_parameters.qmom_boundary_conditions.time_dependent)
    return;

  const double time = simulation_control->get_current_time();
  for (const auto &[boundary_id, function] : dirichlet_functions)
    function->set_time(time);
}

template <int dim>
void
QMOM<dim>::reinit_velocity_with_adequate_solution(
  const typename DoFHandler<dim>::active_cell_iterator &velocity_cell,
  QMOMScratchData<dim>                                 &scratch_data)
{
  if (multiphysics->fluid_dynamics_is_block())
    scratch_data.reinit_velocity(velocity_cell,
                                 multiphysics->get_block_solution(
                                   PhysicsID::fluid_dynamics));
  else
    scratch_data.reinit_velocity(
      velocity_cell, multiphysics->get_solution(PhysicsID::fluid_dynamics));
}

template <int dim>
void
QMOM<dim>::reinit_face_velocity_with_adequate_solution(
  const typename DoFHandler<dim>::active_cell_iterator &velocity_cell,
  const unsigned int                                    face_no,
  const unsigned int                                    sub_face_no,
  QMOMScratchData<dim>                                 &scratch_data)
{
  if (multiphysics->fluid_dynamics_is_block())
    scratch_data.reinit_face_velocity(velocity_cell,
                                      face_no,
                                      sub_face_no,
                                      multiphysics->get_block_solution(
                                        PhysicsID::fluid_dynamics));
  else
    scratch_data.reinit_face_velocity(velocity_cell,
                                      face_no,
                                      sub_face_no,
                                      multiphysics->get_solution(
                                        PhysicsID::fluid_dynamics));
}

template <int dim>
void
QMOM<dim>::assemble_system_matrix()
{
  TimerOutput::Scope t(computing_timer, "Assemble matrix");

  // The advection matrix is assembled first. The matrices of the scalars are
  // built from it at the end.
  TrilinosWrappers::SparseMatrix &advection_matrix = system_matrices[0];
  advection_matrix                                 = 0.;

  const DoFHandler<dim> &dof_handler_fluid =
    multiphysics->get_dof_handler(PhysicsID::fluid_dynamics);

  // Get the cell of the fluid dynamics that corresponds to a QMOM cell
  const auto get_velocity_cell =
    [&](const typename DoFHandler<dim>::active_cell_iterator &cell) {
      return typename DoFHandler<dim>::active_cell_iterator(&(*triangulation),
                                                            cell->level(),
                                                            cell->index(),
                                                            &dof_handler_fluid);
    };

  // Coefficient of the present solution in the BDF time derivative, which
  // includes the inverse of the time step
  const double bdf_coefficient_present =
    simulation_control->get_bdf_coefficients()[0];

  QMOMScratchData<dim> scratch_data(*fe,
                                    *cell_quadrature,
                                    *face_quadrature,
                                    *mapping,
                                    dof_handler_fluid.get_fe(),
                                    this->n_components);
  QMOMCopyData         copy_data(fe->n_dofs_per_cell(), this->n_components);

  const auto cell_worker =
    [&](const typename DoFHandler<dim>::active_cell_iterator &cell,
        QMOMScratchData<dim>                                 &scratch_data,
        QMOMCopyData                                         &copy_data) {
      // The copy data is reset for every cell, including ghost cells, whose
      // faces are assembled when they are finer than an owned neighbor
      copy_data.local_matrix = 0.;
      copy_data.face_data.clear();
      copy_data.cell_is_local = cell->is_locally_owned();
      if (!copy_data.cell_is_local)
        return;

      cell->get_dof_indices(copy_data.local_dof_indices);
      scratch_data.reinit(cell);
      reinit_velocity_with_adequate_solution(get_velocity_cell(cell),
                                             scratch_data);

      for (unsigned int q = 0; q < scratch_data.n_q_points; ++q)
        {
          const Tensor<1, dim> &velocity = scratch_data.velocity_values[q];
          const double          JxW      = scratch_data.JxW[q];

          for (unsigned int i = 0; i < scratch_data.n_dofs; ++i)
            {
              const double          phi_i      = scratch_data.phi[q][i];
              const Tensor<1, dim> &grad_phi_i = scratch_data.grad_phi[q][i];

              for (unsigned int j = 0; j < scratch_data.n_dofs; ++j)
                {
                  const double phi_j = scratch_data.phi[q][j];

                  // Time derivative with the BDF scheme:
                  // \phi_i * \alpha_0 * \phi_j
                  copy_data.local_matrix(i, j) +=
                    phi_i * bdf_coefficient_present * phi_j * JxW;

                  // Advection in conservative form, integrated by parts:
                  // - (u . \nabla \phi_i) * \phi_j
                  copy_data.local_matrix(i, j) -=
                    velocity * grad_phi_i * phi_j * JxW;
                }
            }
        }
    };

  const auto boundary_worker =
    [&](const typename DoFHandler<dim>::active_cell_iterator &cell,
        const unsigned int                                    face_no,
        QMOMScratchData<dim>                                 &scratch_data,
        QMOMCopyData                                         &copy_data) {
      // Only the outlet and Dirichlet boundaries contribute to the matrix: no
      // flux crosses a boundary of type noflux
      if (simulation_parameters.qmom_boundary_conditions.type.at(
            cell->face(face_no)->boundary_id()) ==
          BoundaryConditions::QMOMBoundaryType::noflux)
        return;

      scratch_data.reinit_boundary_face(cell, face_no);
      reinit_face_velocity_with_adequate_solution(get_velocity_cell(cell),
                                                  face_no,
                                                  numbers::invalid_unsigned_int,
                                                  scratch_data);

      const FEFaceValuesBase<dim> &fe_face =
        scratch_data.fe_interface_values.get_fe_face_values(0);

      for (unsigned int q = 0; q < scratch_data.n_face_q_points; ++q)
        {
          const double velocity_dot_n =
            scratch_data.face_velocity_values[q] * fe_face.normal_vector(q);

          // The advection term is only applied to the outflow part of the
          // boundary. The inflow through the Dirichlet boundaries is known and
          // assembled in the right-hand side.
          if (velocity_dot_n <= 0.)
            continue;

          const double advection_factor = velocity_dot_n * fe_face.JxW(q);

          for (unsigned int i = 0; i < scratch_data.n_dofs; ++i)
            {
              const double phi_i = fe_face.shape_value(i, q);
              for (unsigned int j = 0; j < scratch_data.n_dofs; ++j)
                {
                  // Outflow of the interior values:
                  // \phi_i * \phi_j * (u . n)
                  copy_data.local_matrix(i, j) +=
                    phi_i * fe_face.shape_value(j, q) * advection_factor;
                }
            }
        }
    };

  const auto face_worker =
    [&](const typename DoFHandler<dim>::active_cell_iterator &cell,
        const unsigned int                                    face_no,
        const unsigned int                                    sub_face_no,
        const typename DoFHandler<dim>::active_cell_iterator &neighbor_cell,
        const unsigned int                                    neighbor_face_no,
        const unsigned int    neighbor_sub_face_no,
        QMOMScratchData<dim> &scratch_data,
        QMOMCopyData         &copy_data) {
      scratch_data.reinit_internal_face(cell,
                                        face_no,
                                        sub_face_no,
                                        neighbor_cell,
                                        neighbor_face_no,
                                        neighbor_sub_face_no);
      reinit_face_velocity_with_adequate_solution(get_velocity_cell(cell),
                                                  face_no,
                                                  sub_face_no,
                                                  scratch_data);

      const unsigned int n_interface_dofs = scratch_data.n_interface_dofs;

      // Pad copy_data memory for the internal faces elementary matrices
      QMOMCopyData::FaceData &copy_data_face =
        copy_data.face_data.emplace_back();
      copy_data_face.joint_dof_indices =
        scratch_data.fe_interface_values.get_interface_dof_indices();
      copy_data_face.face_matrix.reinit(n_interface_dofs, n_interface_dofs);

      const std::vector<double> &JxW =
        scratch_data.fe_interface_values.get_JxW_values();
      const std::vector<Tensor<1, dim>> &normals =
        scratch_data.fe_interface_values.get_normal_vectors();

      for (unsigned int q = 0; q < scratch_data.n_face_q_points; ++q)
        {
          // The normal points from the "here" cell to the "there" cell
          const double velocity_dot_n =
            scratch_data.face_velocity_values[q] * normals[q];

          // Shape functions of the upwind cell
          const auto &phi_upwind = (velocity_dot_n > 0.) ?
                                     scratch_data.face_phi_here[q] :
                                     scratch_data.face_phi_there[q];
          const auto &jump_phi   = scratch_data.face_jump_phi[q];

          const double advection_factor = velocity_dot_n * JxW[q];

          for (unsigned int i = 0; i < n_interface_dofs; ++i)
            {
              const double jump_phi_i = jump_phi[i];
              for (unsigned int j = 0; j < n_interface_dofs; ++j)
                {
                  // Advection term with upwinding:
                  // [\phi_i] * \phi_j^{upwind} * (u . n)
                  copy_data_face.face_matrix(i, j) +=
                    jump_phi_i * phi_upwind[j] * advection_factor;
                }
            }
        }
    };

  const auto copier = [&](const QMOMCopyData &copy_data) {
    copy_local_to_global_matrix(copy_data, advection_matrix);
  };

  MeshWorker::mesh_loop(dof_handler->begin_active(),
                        dof_handler->end(),
                        cell_worker,
                        copier,
                        scratch_data,
                        copy_data,
                        MeshWorker::assemble_own_cells |
                          MeshWorker::assemble_ghost_cells |
                          MeshWorker::assemble_boundary_faces |
                          MeshWorker::assemble_own_interior_faces_once |
                          MeshWorker::assemble_ghost_faces_both,
                        boundary_worker,
                        face_worker);

  advection_matrix.compress(VectorOperation::add);

  // Matrix of each scalar: advection matrix plus the diffusion matrix scaled
  // by the diffusivity of the scalar. The diffusion matrix does not depend on
  // the velocity or on the time step.
  if (n_scalars > 0 && !diffusion_matrix_is_assembled)
    assemble_diffusion_matrix();
  const std::vector<double> &scalar_diffusivities =
    simulation_parameters.multiphysics.qmom_parameters.scalar_diffusivities;
  for (unsigned int i_scalar = 0; i_scalar < n_scalars; ++i_scalar)
    {
      TrilinosWrappers::SparseMatrix &scalar_matrix =
        system_matrices[1 + i_scalar];
      scalar_matrix.copy_from(advection_matrix);
      scalar_matrix.add(scalar_diffusivities[i_scalar], diffusion_matrix);
    }
}

template <int dim>
void
QMOM<dim>::assemble_diffusion_matrix()
{
  diffusion_matrix = 0.;

  QMOMScratchData<dim> scratch_data(
    *fe,
    *cell_quadrature,
    *face_quadrature,
    *mapping,
    multiphysics->get_dof_handler(PhysicsID::fluid_dynamics).get_fe(),
    n_components);
  QMOMCopyData copy_data(fe->n_dofs_per_cell(), n_components);

  const auto cell_worker =
    [&](const typename DoFHandler<dim>::active_cell_iterator &cell,
        QMOMScratchData<dim>                                 &scratch_data,
        QMOMCopyData                                         &copy_data) {
      // The copy data is reset for every cell, including ghost cells, whose
      // faces are assembled when they are finer than an owned neighbor
      copy_data.local_matrix = 0.;
      copy_data.face_data.clear();
      copy_data.cell_is_local = cell->is_locally_owned();
      if (!copy_data.cell_is_local)
        return;

      cell->get_dof_indices(copy_data.local_dof_indices);
      scratch_data.reinit(cell);

      for (unsigned int q = 0; q < scratch_data.n_q_points; ++q)
        {
          const double JxW = scratch_data.JxW[q];
          for (unsigned int i = 0; i < scratch_data.n_dofs; ++i)
            {
              const Tensor<1, dim> &grad_phi_i = scratch_data.grad_phi[q][i];
              for (unsigned int j = 0; j < scratch_data.n_dofs; ++j)
                {
                  // Diffusion integrated by parts: \nabla \phi_i . \nabla
                  // \phi_j
                  copy_data.local_matrix(i, j) +=
                    grad_phi_i * scratch_data.grad_phi[q][j] * JxW;
                }
            }
        }
    };

  const auto boundary_worker =
    [&](const typename DoFHandler<dim>::active_cell_iterator &cell,
        const unsigned int                                    face_no,
        QMOMScratchData<dim>                                 &scratch_data,
        QMOMCopyData                                         &copy_data) {
      // The Dirichlet values are imposed weakly by the Nitsche method on the
      // whole Dirichlet boundary. No diffusive flux crosses the outlet and
      // noflux boundaries.
      if (simulation_parameters.qmom_boundary_conditions.type.at(
            cell->face(face_no)->boundary_id()) !=
          BoundaryConditions::QMOMBoundaryType::dirichlet)
        return;

      scratch_data.reinit_boundary_face(cell, face_no);

      const FEFaceValuesBase<dim> &fe_face =
        scratch_data.fe_interface_values.get_fe_face_values(0);
      const double penalty_factor = scratch_data.penalty_factor;

      for (unsigned int q = 0; q < scratch_data.n_face_q_points; ++q)
        {
          const Tensor<1, dim> &normal = fe_face.normal_vector(q);
          const double          JxW    = fe_face.JxW(q);

          for (unsigned int i = 0; i < scratch_data.n_dofs; ++i)
            {
              const double phi_i            = fe_face.shape_value(i, q);
              const double grad_phi_i_dot_n = fe_face.shape_grad(i, q) * normal;
              for (unsigned int j = 0; j < scratch_data.n_dofs; ++j)
                {
                  const double phi_j = fe_face.shape_value(j, q);
                  const double grad_phi_j_dot_n =
                    fe_face.shape_grad(j, q) * normal;

                  // Nitsche method:
                  // - \phi_i (\nabla \phi_j . n) - \phi_j (\nabla \phi_i . n)
                  // + penalty_factor * \phi_i \phi_j
                  copy_data.local_matrix(i, j) +=
                    (-phi_i * grad_phi_j_dot_n - phi_j * grad_phi_i_dot_n +
                     penalty_factor * phi_i * phi_j) *
                    JxW;
                }
            }
        }
    };

  const auto face_worker =
    [&](const typename DoFHandler<dim>::active_cell_iterator &cell,
        const unsigned int                                    face_no,
        const unsigned int                                    sub_face_no,
        const typename DoFHandler<dim>::active_cell_iterator &neighbor_cell,
        const unsigned int                                    neighbor_face_no,
        const unsigned int    neighbor_sub_face_no,
        QMOMScratchData<dim> &scratch_data,
        QMOMCopyData         &copy_data) {
      scratch_data.reinit_internal_face(cell,
                                        face_no,
                                        sub_face_no,
                                        neighbor_cell,
                                        neighbor_face_no,
                                        neighbor_sub_face_no);

      const unsigned int n_interface_dofs = scratch_data.n_interface_dofs;

      QMOMCopyData::FaceData &copy_data_face =
        copy_data.face_data.emplace_back();
      copy_data_face.joint_dof_indices =
        scratch_data.fe_interface_values.get_interface_dof_indices();
      copy_data_face.face_matrix.reinit(n_interface_dofs, n_interface_dofs);

      const std::vector<double> &JxW =
        scratch_data.fe_interface_values.get_JxW_values();
      const double penalty_factor = scratch_data.penalty_factor;

      for (unsigned int q = 0; q < scratch_data.n_face_q_points; ++q)
        {
          const auto &jump_phi = scratch_data.face_jump_phi[q];
          const auto &average_grad_phi_dot_n =
            scratch_data.face_average_grad_phi_dot_n[q];

          for (unsigned int i = 0; i < n_interface_dofs; ++i)
            {
              for (unsigned int j = 0; j < n_interface_dofs; ++j)
                {
                  // Symmetric interior penalty method (Larson and Bengzon,
                  // chap. 14):
                  // - {\nabla \phi_j . n} [\phi_i]
                  // - {\nabla \phi_i . n} [\phi_j]
                  // + penalty_factor * [\phi_i] [\phi_j]
                  copy_data_face.face_matrix(i, j) +=
                    (-average_grad_phi_dot_n[j] * jump_phi[i] -
                     average_grad_phi_dot_n[i] * jump_phi[j] +
                     penalty_factor * jump_phi[i] * jump_phi[j]) *
                    JxW[q];
                }
            }
        }
    };

  const auto copier = [&](const QMOMCopyData &copy_data) {
    copy_local_to_global_matrix(copy_data, diffusion_matrix);
  };

  // Same cells and faces as the advection matrix
  MeshWorker::mesh_loop(dof_handler->begin_active(),
                        dof_handler->end(),
                        cell_worker,
                        copier,
                        scratch_data,
                        copy_data,
                        MeshWorker::assemble_own_cells |
                          MeshWorker::assemble_ghost_cells |
                          MeshWorker::assemble_boundary_faces |
                          MeshWorker::assemble_own_interior_faces_once |
                          MeshWorker::assemble_ghost_faces_both,
                        boundary_worker,
                        face_worker);

  diffusion_matrix.compress(VectorOperation::add);
  diffusion_matrix_is_assembled = true;
}

template <int dim>
void
QMOM<dim>::copy_local_to_global_matrix(
  const QMOMCopyData             &copy_data,
  TrilinosWrappers::SparseMatrix &matrix) const
{
  if (copy_data.cell_is_local)
    constraints.distribute_local_to_global(copy_data.local_matrix,
                                           copy_data.local_dof_indices,
                                           matrix);

  // A face between a locally owned and a ghost cell is assembled by the two
  // processes that own its cells. Each process only adds the rows that it
  // owns, so that every row receives the flux of each of its faces exactly
  // once. The rows of the full matrix are contiguous.
  for (const QMOMCopyData::FaceData &copy_data_face : copy_data.face_data)
    {
      const unsigned int n_interface_dofs =
        copy_data_face.joint_dof_indices.size();
      for (unsigned int i = 0; i < n_interface_dofs; ++i)
        {
          const types::global_dof_index row =
            copy_data_face.joint_dof_indices[i];
          if (locally_owned_dofs.is_element(row))
            matrix.add(row,
                       n_interface_dofs,
                       copy_data_face.joint_dof_indices.data(),
                       &copy_data_face.face_matrix(i, 0));
        }
    }
}

template <int dim>
void
QMOM<dim>::assemble_system_rhs()
{
  TimerOutput::Scope t(computing_timer, "Assemble RHS");

  for (GlobalVectorType &component_rhs : system_rhs)
    component_rhs = 0.;

  // Update the source term time
  source_term->set_time(simulation_control->get_current_time());

  const DoFHandler<dim> &dof_handler_fluid =
    multiphysics->get_dof_handler(PhysicsID::fluid_dynamics);

  // Get the cell of the fluid dynamics that corresponds to a QMOM cell
  const auto get_velocity_cell =
    [&](const typename DoFHandler<dim>::active_cell_iterator &cell) {
      return typename DoFHandler<dim>::active_cell_iterator(&(*triangulation),
                                                            cell->level(),
                                                            cell->index(),
                                                            &dof_handler_fluid);
    };

  // Number of previous solutions of the BDF time derivative
  const unsigned int n_previous_solutions =
    number_of_previous_solutions(simulation_control->get_assembly_method());
  const Vector<double> &bdf_coefficients =
    simulation_control->get_bdf_coefficients();

  QMOMScratchData<dim> scratch_data(*fe,
                                    *cell_quadrature,
                                    *face_quadrature,
                                    *mapping,
                                    dof_handler_fluid.get_fe(),
                                    this->n_components);
  QMOMCopyData         copy_data(fe->n_dofs_per_cell(), this->n_components);

  const std::vector<double> &scalar_diffusivities =
    simulation_parameters.multiphysics.qmom_parameters.scalar_diffusivities;

  const auto cell_worker =
    [&](const typename DoFHandler<dim>::active_cell_iterator &cell,
        QMOMScratchData<dim>                                 &scratch_data,
        QMOMCopyData                                         &copy_data) {
      for (Vector<double> &component_rhs : copy_data.local_rhs)
        component_rhs = 0.;
      copy_data.cell_is_local = cell->is_locally_owned();
      if (!copy_data.cell_is_local)
        return;

      cell->get_dof_indices(copy_data.local_dof_indices);
      scratch_data.reinit(cell);
      scratch_data.reinit_previous_solutions(previous_solutions);
      scratch_data.reinit_source(*source_term);

      for (unsigned int q = 0; q < scratch_data.n_q_points; ++q)
        {
          const double JxW = scratch_data.JxW[q];

          for (unsigned int component = 0; component < this->n_components;
               ++component)
            {
              // Previous solutions of the BDF scheme:
              // sum_{p >= 1} \alpha_p * \zeta_c^{n+1-p}
              double previous_terms = 0.;
              for (unsigned int p = 0; p < n_previous_solutions; ++p)
                previous_terms += bdf_coefficients[p + 1] *
                                  scratch_data.previous_values[component][p][q];

              const double source = scratch_data.source_values[q][component];

              Vector<double> &local_rhs = copy_data.local_rhs[component];
              for (unsigned int i = 0; i < scratch_data.n_dofs; ++i)
                {
                  const double phi_i = scratch_data.phi[q][i];

                  // Time derivative with the BDF scheme, previous solutions:
                  // - \phi_i * sum_{p >= 1} \alpha_p * \zeta_c^{n+1-p}
                  local_rhs(i) -= phi_i * previous_terms * JxW;

                  // Source term: \phi_i * S_{\zeta_c}
                  local_rhs(i) += phi_i * source * JxW;
                }
            }
        }
    };

  const auto boundary_worker =
    [&](const typename DoFHandler<dim>::active_cell_iterator &cell,
        const unsigned int                                    face_no,
        QMOMScratchData<dim>                                 &scratch_data,
        QMOMCopyData                                         &copy_data) {
      // Only the Dirichlet boundaries contribute to the right-hand side: the
      // inflow of all the components and the Nitsche terms of the scalars
      const types::boundary_id boundary_id = cell->face(face_no)->boundary_id();
      if (simulation_parameters.qmom_boundary_conditions.type.at(boundary_id) !=
          BoundaryConditions::QMOMBoundaryType::dirichlet)
        return;

      scratch_data.reinit_boundary_face(cell, face_no);
      reinit_face_velocity_with_adequate_solution(get_velocity_cell(cell),
                                                  face_no,
                                                  numbers::invalid_unsigned_int,
                                                  scratch_data);

      const FEFaceValuesBase<dim> &fe_face =
        scratch_data.fe_interface_values.get_fe_face_values(0);
      const QMOMFieldFunction<dim> &dirichlet_function =
        *dirichlet_functions.at(boundary_id);
      Vector<double> dirichlet_values(this->n_components);

      for (unsigned int q = 0; q < scratch_data.n_face_q_points; ++q)
        {
          const Tensor<1, dim> &normal = fe_face.normal_vector(q);
          const double          velocity_dot_n =
            scratch_data.face_velocity_values[q] * normal;

          // The Dirichlet values only enter the domain through the inflow part
          // of the boundary, while the outflow is assembled in the matrix. The
          // Nitsche terms of the diffusion of the scalars apply to the whole
          // boundary.
          const bool is_inflow = velocity_dot_n < 0.;

          // All the components are evaluated at once, since the moments are
          // computed together from the particle size distribution
          dirichlet_function.vector_value(fe_face.quadrature_point(q),
                                          dirichlet_values);

          const double JxW = fe_face.JxW(q);

          for (unsigned int i = 0; i < scratch_data.n_dofs; ++i)
            {
              const double phi_i = fe_face.shape_value(i, q);

              if (is_inflow)
                for (unsigned int component = 0; component < this->n_components;
                     ++component)
                  {
                    // Inflow of the Dirichlet values:
                    // - \phi_i * \zeta_{c,D} * (u . n)
                    copy_data.local_rhs[component](i) -=
                      phi_i * dirichlet_values[component] * velocity_dot_n *
                      JxW;
                  }

              const double nitsche_factor =
                (scratch_data.penalty_factor * phi_i -
                 fe_face.shape_grad(i, q) * normal) *
                JxW;
              for (unsigned int i_scalar = 0; i_scalar < this->n_scalars;
                   ++i_scalar)
                {
                  // Nitsche terms of the Dirichlet values of the scalars:
                  // \mathcal{D}_{\psi_c} * (penalty_factor * \phi_i
                  // - \nabla \phi_i . n) * \zeta_{c,D}
                  copy_data.local_rhs[i_scalar](i) +=
                    scalar_diffusivities[i_scalar] *
                    dirichlet_values[i_scalar] * nitsche_factor;
                }
            }
        }
    };

  const auto copier = [&](const QMOMCopyData &copy_data) {
    if (!copy_data.cell_is_local)
      return;

    for (unsigned int component = 0; component < this->n_components;
         ++component)
      constraints.distribute_local_to_global(copy_data.local_rhs[component],
                                             copy_data.local_dof_indices,
                                             system_rhs[component]);
  };

  // The right-hand side has no interior face terms: the upwind and SIPG fluxes
  // between cells only involve the unknown solution, and are assembled in the
  // matrix
  MeshWorker::mesh_loop(dof_handler->begin_active(),
                        dof_handler->end(),
                        cell_worker,
                        copier,
                        scratch_data,
                        copy_data,
                        MeshWorker::assemble_own_cells |
                          MeshWorker::assemble_boundary_faces,
                        boundary_worker);

  for (GlobalVectorType &component_rhs : system_rhs)
    component_rhs.compress(VectorOperation::add);
}

template <int dim>
void
QMOM<dim>::setup_preconditioner()
{
  const auto preconditioner_type =
    simulation_parameters.linear_solver.at(PhysicsID::qmom).preconditioner;

  if (preconditioner_type == Parameters::LinearSolver::PreconditionerType::ilu)
    setup_ilu();
  else if (preconditioner_type ==
           Parameters::LinearSolver::PreconditionerType::amg)
    setup_amg();
  else
    AssertThrow(false,
                ExcMessage("This linear solver does not support this "
                           "preconditioner. Only <ilu> and <amg> "
                           "preconditioners are supported."));
}

template <int dim>
void
QMOM<dim>::setup_ilu()
{
  TimerOutput::Scope t(computing_timer, "Setup ILU");

  const Parameters::LinearSolver &linear_solver_parameters =
    simulation_parameters.linear_solver.at(PhysicsID::qmom);
  const TrilinosWrappers::PreconditionILU::AdditionalData
    preconditioner_options(linear_solver_parameters.ilu_precond_fill,
                           linear_solver_parameters.ilu_precond_atol,
                           linear_solver_parameters.ilu_precond_rtol,
                           0);

  for (unsigned int i_matrix = 0; i_matrix < system_matrices.size(); ++i_matrix)
    {
      ilu_preconditioners[i_matrix] =
        std::make_unique<TrilinosWrappers::PreconditionILU>();
      ilu_preconditioners[i_matrix]->initialize(system_matrices[i_matrix],
                                                preconditioner_options);
    }
}

template <int dim>
void
QMOM<dim>::setup_amg()
{
  TimerOutput::Scope t(computing_timer, "Setup AMG");

  const Parameters::LinearSolver &linear_solver_parameters =
    simulation_parameters.linear_solver.at(PhysicsID::qmom);

  // Constant modes of the scalar element shared by all the components
  const ComponentMask            components(1, true);
  std::vector<std::vector<bool>> constant_modes =
    DoFTools::extract_constant_modes(*dof_handler, components);

  // The transport operators are non-symmetric since the components are
  // advected by the fluid velocity
  const bool  elliptic              = false;
  const bool  higher_order_elements = fe->degree > 1;
  const bool  output_details        = false;
  const char *smoother_type         = "ILU";
  const char *coarse_type           = "ILU";
  TrilinosWrappers::PreconditionAMG::AdditionalData preconditioner_options(
    elliptic,
    higher_order_elements,
    linear_solver_parameters.amg_n_cycles,
    linear_solver_parameters.amg_w_cycles,
    linear_solver_parameters.amg_aggregation_threshold,
    constant_modes,
    linear_solver_parameters.amg_smoother_sweeps,
    linear_solver_parameters.amg_smoother_overlap,
    output_details,
    smoother_type,
    coarse_type);

  Teuchos::ParameterList              parameter_ml;
  std::unique_ptr<Epetra_MultiVector> distributed_constant_modes;
  preconditioner_options.set_parameters(parameter_ml,
                                        distributed_constant_modes,
                                        system_matrices[0]);
  const double ilu_fill = linear_solver_parameters.amg_precond_ilu_fill;
  const double ilu_atol = linear_solver_parameters.amg_precond_ilu_atol;
  const double ilu_rtol = linear_solver_parameters.amg_precond_ilu_rtol;
  parameter_ml.set("smoother: ifpack level-of-fill", ilu_fill);
  parameter_ml.set("smoother: ifpack absolute threshold", ilu_atol);
  parameter_ml.set("smoother: ifpack relative threshold", ilu_rtol);

  parameter_ml.set("coarse: ifpack level-of-fill", ilu_fill);
  parameter_ml.set("coarse: ifpack absolute threshold", ilu_atol);
  parameter_ml.set("coarse: ifpack relative threshold", ilu_rtol);

  // The matrices share their sparsity pattern, hence the parameters built
  // from the advection matrix
  for (unsigned int i_matrix = 0; i_matrix < system_matrices.size(); ++i_matrix)
    {
      amg_preconditioners[i_matrix] =
        std::make_unique<TrilinosWrappers::PreconditionAMG>();
      amg_preconditioners[i_matrix]->initialize(system_matrices[i_matrix],
                                                parameter_ml);
    }
}

template <int dim>
void
QMOM<dim>::solve_linear_system()
{
  switch (simulation_parameters.multiphysics.qmom_parameters.splitting_scheme)
    {
      case Parameters::QMOMSplittingScheme::lie:
        // Transport of the scalars and then of the moments, which are
        // independent
        this->advance_scalars_physical_space();
        this->advance_moments_physical_space();
        // Phase-space evolution which ends with the update of the scalars
        // coupled to the particles
        if (this->has_phase_space_mechanism)
          this->advance_phase_space(simulation_control->get_time_step());
        break;
      case Parameters::QMOMSplittingScheme::strang:
        AssertThrow(false,
                    ExcMessage("The strang splitting scheme of the QMOM "
                               "physics is not implemented yet."));
        break;
    }
}

template <int dim>
void
QMOM<dim>::advance_moments_physical_space()
{
  TimerOutput::Scope t(computing_timer, "Solve moments transport");

  // The metric is computed once, since it requires a loop over the mesh
  const double rescale_metric = this->get_residual_rescale_metric();

  // The moments are the components n_scalars to n_components - 1
  for (unsigned int i_moment = 0; i_moment < this->n_moments; ++i_moment)
    this->solve_component_transport(this->n_scalars + i_moment, rescale_metric);
}

template <int dim>
void
QMOM<dim>::advance_scalars_physical_space()
{
  if (this->n_scalars == 0)
    return;

  TimerOutput::Scope t(computing_timer, "Solve scalars transport");

  // Each scalar has its own advection-diffusion matrix and preconditioner.
  // Their source is the source term of the "QMOM" subsection of the source term
  // subsection: the exchange of mass with the particles is applied by the
  // phase-space evolution.
  const double rescale_metric = this->get_residual_rescale_metric();
  for (unsigned int i_scalar = 0; i_scalar < this->n_scalars; ++i_scalar)
    this->solve_component_transport(i_scalar, rescale_metric);
}

template <int dim>
void
QMOM<dim>::solve_component_transport(const unsigned int component,
                                     const double       rescale_metric)
{
  AssertIndexRange(component, this->n_components);

  const Parameters::LinearSolver &linear_solver_parameters =
    simulation_parameters.linear_solver.at(PhysicsID::qmom);
  const bool verbose =
    linear_solver_parameters.verbosity != Parameters::Verbosity::quiet;

  // Transport matrix of the component: advection for the moments, and
  // advection-diffusion for the scalars
  const unsigned int i_matrix = component < n_scalars ? 1 + component : 0;
  const TrilinosWrappers::SparseMatrix &system_matrix =
    system_matrices[i_matrix];

  // present_solutions are ghosted, hence read-only: the solution is updated
  // in a locally owned copy
  GlobalVectorType locally_owned_present_solution(
    locally_owned_dofs, triangulation->get_mpi_communicator());
  GlobalVectorType residual(locally_owned_dofs,
                            triangulation->get_mpi_communicator());
  GlobalVectorType completely_distributed_solution(
    locally_owned_dofs, triangulation->get_mpi_communicator());

  // The system is solved for the correction of the present solution
  locally_owned_present_solution = present_solutions[component];
  const double current_residual =
    system_matrix.residual(residual,
                           locally_owned_present_solution,
                           system_rhs[component]) /
    rescale_metric;
  const double linear_solver_tolerance =
    std::max(linear_solver_parameters.relative_residual * current_residual,
             linear_solver_parameters.minimum_residual);
  if (verbose)
    this->pcout << "  -Tolerance of iterative solver of "
                << this->component_names[component]
                << " is : " << linear_solver_tolerance << std::endl;

  SolverControl solver_control(linear_solver_parameters.max_iterations,
                               linear_solver_tolerance * rescale_metric,
                               true,
                               true);
  const TrilinosWrappers::SolverGMRES::AdditionalData solver_parameters(
    false, linear_solver_parameters.max_krylov_vectors);
  TrilinosWrappers::SolverGMRES solver(solver_control, solver_parameters);

  completely_distributed_solution = 0.;
  if (linear_solver_parameters.preconditioner ==
      Parameters::LinearSolver::PreconditionerType::ilu)
    solver.solve(system_matrix,
                 completely_distributed_solution,
                 residual,
                 *ilu_preconditioners[i_matrix]);
  else if (linear_solver_parameters.preconditioner ==
           Parameters::LinearSolver::PreconditionerType::amg)
    solver.solve(system_matrix,
                 completely_distributed_solution,
                 residual,
                 *amg_preconditioners[i_matrix]);
  else
    AssertThrow(false,
                ExcMessage("This linear solver does not support this "
                           "preconditioner. Only <ilu> and <amg> "
                           "preconditioners are supported."));

  if (verbose)
    this->pcout << "  -Iterative solver of " << this->component_names[component]
                << " took : " << solver_control.last_step()
                << " steps to reach a residual norm of "
                << solver_control.last_value() / rescale_metric << std::endl;

  locally_owned_present_solution += completely_distributed_solution;
  constraints.distribute(locally_owned_present_solution);
  present_solutions[component] = locally_owned_present_solution;
}

template <int dim>
void
QMOM<dim>::advance_phase_space([[maybe_unused]] const double time_step)
{
#ifdef LETHE_WITH_QMOMKIT
  TimerOutput::Scope t(computing_timer, "Phase-space evolution");

  const Parameters::QMOM &qmom_parameters =
    simulation_parameters.multiphysics.qmom_parameters;

  // The phase-space step starts where the physical-space transport started,
  // at the beginning of the time step
  const double phase_space_start_time =
    simulation_control->get_current_time() - time_step;

  // Callbacks of QMOMKit, built once by the source terms: the growth moves
  // the nodes of the phase-space quadrature, the coalescence changes the
  // moments through this quadrature, and the nucleation adds particles. A
  // disabled mechanism contributes zero.
  const qmomkit::PhaseSpaceVelocity &phase_space_velocity =
    this->phase_space_source_terms->get_phase_space_velocity();
  const qmomkit::QmomMomentSource &moment_source =
    this->phase_space_source_terms->get_moment_source();
  const qmomkit::QmomMomentBoundaryContribution &boundary_contribution =
    this->phase_space_source_terms->get_boundary_contribution();

  // Node count and inversion options shared by all the degrees of freedom.
  // The moments of the case are not used: each degree of freedom builds its
  // own state from its moments.
  qmomkit::QmomCase qmom_case;
  qmom_case.node_count = qmom_parameters.number_of_nodes;
  qmom_case.qmom_options.adaptive =
    qmom_parameters.phase_evolution.enable_adaptive_node_count;

  // Tolerances of the adaptive Runge-Kutta integration of the trajectories
  // of the nodes
  qmomkit::QmomPhaseSpaceEvolutionOptions evolution_options;
  evolution_options.node_options.adaptive_options.relative_tolerance =
    qmom_parameters.phase_evolution.relative_tolerance;
  evolution_options.node_options.adaptive_options.absolute_tolerance =
    qmom_parameters.phase_evolution.absolute_tolerance;

  // The moments are read from the ghosted present solutions and written into
  // locally owned (non-ghosted) vectors, which are copied back at the end
  std::vector<GlobalVectorType> evolved_moments(this->n_moments);
  for (GlobalVectorType &evolved_moment : evolved_moments)
    evolved_moment.reinit(locally_owned_dofs,
                          triangulation->get_mpi_communicator());

  // The scalars only change if the particles exchange mass with them (e.g.
  // the free lipids consumed by the lipid nanoparticles)
  const bool scalars_are_coupled =
    this->phase_space_source_terms->scalars_are_coupled();
  std::vector<GlobalVectorType> evolved_scalars(
    scalars_are_coupled ? this->n_scalars : 0);
  for (GlobalVectorType &evolved_scalar : evolved_scalars)
    evolved_scalar.reinit(locally_owned_dofs,
                          triangulation->get_mpi_communicator());

  // The discontinuous elements are nodal and no degree of freedom is shared
  // between cells, so the moments of each degree of freedom are the moments
  // at its support point and are evolved independently of the others
  std::vector<double> local_scalars(this->n_scalars);
  std::vector<double> local_evolved_scalars(this->n_scalars);
  std::vector<double> local_moments(this->n_moments);
  std::vector<double> local_evolved_moments(this->n_moments);
  std::vector<double> nucleation_moment_rates(this->n_moments);
  // Number of locally owned degrees of freedom whose rates are computed from
  // clipped values of the scalars
  types::global_dof_index n_clipped_dofs = 0;
  // Error message of the failure of this rank, empty if none
  std::string failure_message;
  // Moments of a degree of freedom, printed in the error message
  const auto moments_to_string = [](const std::vector<double> &moments) {
    std::string moments_string;
    for (const double moment : moments)
      moments_string +=
        (moments_string.empty() ? "" : ", ") + Utilities::to_string(moment);
    return "(" + moments_string + ")";
  };
  for (const types::global_dof_index dof : locally_owned_dofs)
    {
      // The models of the mechanisms may depend on the scalars at this degree
      // of freedom (e.g. through the supersaturation of a process). The
      // scalars are not evolved during the phase-space step: they keep their
      // values at the end of the transport in physical space, and are only
      // updated with the change of the moments at the end of the step.
      for (unsigned int i_scalar = 0; i_scalar < this->n_scalars; ++i_scalar)
        local_scalars[i_scalar] = present_solutions[i_scalar][dof];
      this->phase_space_source_terms->set_local_scalars(local_scalars);
      if (this->phase_space_source_terms->local_scalars_are_clipped())
        ++n_clipped_dofs;

      for (unsigned int i_moment = 0; i_moment < this->n_moments; ++i_moment)
        local_moments[i_moment] =
          present_solutions[this->n_scalars + i_moment][dof];

      // The moments are left unchanged unless they are evolved below
      local_evolved_moments = local_moments;

      const qmomkit::QmomStateCandidate candidate =
        qmom_case.state_candidate(qmomkit::MomentSet(local_moments),
                                  evolution_options.realizability_policy);

      // Without particles, only the nucleation changes the moments. Its rate
      // is integrated with the midpoint rule, exact for the constant model.
      if (candidate.status == qmomkit::StateCandidateStatus::empty)
        {
          if (this->phase_space_source_terms->nucleation_is_enabled())
            {
              this->phase_space_source_terms->compute_nucleation_moment_rates(
                phase_space_start_time + 0.5 * time_step,
                nucleation_moment_rates);
              for (unsigned int i_moment = 0; i_moment < this->n_moments;
                   ++i_moment)
                local_evolved_moments[i_moment] +=
                  time_step * nucleation_moment_rates[i_moment];
            }
        }
      else
        {
          // The moments cannot be inverted into a phase-space quadrature
          if (!candidate.ok())
            {
              failure_message =
                "The QMOM phase-space evolution failed in QMOMKit, which "
                "cannot invert the moments " +
                moments_to_string(local_moments) +
                " of a degree of freedom into a phase-space quadrature. If the "
                "moments are "
                "not realizable, refine the mesh or reduce the time step to "
                "limit the oscillations of the transport in physical space, or "
                "set \"enable adaptive node count\" to true in the \"phase "
                "evolution\" subsection of the QMOM subsection.\nQMOMKit "
                "message (" +
                enum_to_string(candidate.status) + "): " + candidate.message;
              break;
            }

          const qmomkit::QmomPhaseSpaceEvolutionResult result =
            qmomkit::advance_qmom_phase_space(*candidate.state,
                                              phase_space_start_time,
                                              time_step,
                                              phase_space_velocity,
                                              moment_source,
                                              boundary_contribution,
                                              evolution_options);

          // The evolved phase-space quadrature cannot be rebuilt into moments
          if (!result.ok())
            {
              failure_message =
                "The QMOM phase-space evolution failed in QMOMKit, which "
                "cannot evolve the moments " +
                moments_to_string(local_moments) +
                " of a degree of freedom.\nQMOMKit message (" +
                enum_to_string(result.status) + "): " + result.message;
              break;
            }

          local_evolved_moments = result.state.moment_values();
        }

      // The vectors are only inserted into: switching to addition is a
      // collective operation
      for (unsigned int i_moment = 0; i_moment < this->n_moments; ++i_moment)
        evolved_moments[i_moment][dof] = local_evolved_moments[i_moment];

      if (scalars_are_coupled)
        {
          local_evolved_scalars = local_scalars;
          this->phase_space_source_terms->update_local_scalars(
            local_moments, local_evolved_moments, local_evolved_scalars);
          if (this->phase_space_source_terms->local_scalars_are_negative())
            {
              failure_message =
                "The QMOM phase-space evolution failed: the degree of freedom "
                "with the moments " +
                moments_to_string(local_moments) +
                " drove a scalar coupled to the particles to a negative "
                "value, since the mechanisms use the scalars at the start of "
                "the phase-space step. Reduce the time step.";
              break;
            }
          for (unsigned int i_scalar = 0; i_scalar < this->n_scalars;
               ++i_scalar)
            evolved_scalars[i_scalar][dof] = local_evolved_scalars[i_scalar];
        }
    }

  // A rank that throws alone would leave the others waiting in the next
  // collective call, so all the ranks throw the message of the first rank
  // that failed
  const MPI_Comm mpi_communicator = triangulation->get_mpi_communicator();
  if (Utilities::MPI::logical_or(!failure_message.empty(), mpi_communicator))
    {
      const std::vector<std::string> failure_messages =
        Utilities::MPI::all_gather(mpi_communicator, failure_message);
      const auto first_failure_message =
        std::find_if(failure_messages.begin(),
                     failure_messages.end(),
                     [](const std::string &message) {
                       return !message.empty();
                     });
      AssertThrow(false, ExcMessage(*first_failure_message));
    }

  // The clipping does not change the scalars, but shows that their transport
  // overshoots their physical bounds. A single warning is printed per time
  // step.
  const types::global_dof_index n_clipped_dofs_total =
    Utilities::MPI::sum(n_clipped_dofs, mpi_communicator);
  if (n_clipped_dofs_total > 0)
    {
      // Percentage of the DoFs of a scalar field, which every component shares,
      // formatted apart so that the format of pcout is unchanged
      std::ostringstream clipped_percentage;
      clipped_percentage << std::fixed << std::setprecision(2)
                         << 100. * static_cast<double>(n_clipped_dofs_total) /
                              static_cast<double>(dof_handler->n_dofs());
      this->pcout
        << "Warning: the QMOM scalars of " << n_clipped_dofs_total
        << " degrees of freedom (" << clipped_percentage.str()
        << "% of the QMOM scalar DoF) are outside their physical bounds. The "
           "rates of the phase-space evolution are computed with "
           "values clipped to these bounds, but the scalars are not "
           "changed. Refine the mesh or reduce the time step to limit "
           "the oscillations of the transport."
        << std::endl;
    }

  for (unsigned int i_moment = 0; i_moment < this->n_moments; ++i_moment)
    {
      evolved_moments[i_moment].compress(VectorOperation::insert);
      present_solutions[this->n_scalars + i_moment] = evolved_moments[i_moment];
    }
  for (unsigned int i_scalar = 0; i_scalar < evolved_scalars.size(); ++i_scalar)
    {
      evolved_scalars[i_scalar].compress(VectorOperation::insert);
      present_solutions[i_scalar] = evolved_scalars[i_scalar];
    }
#else
  // The constructor of the multiphysics interface already stops the
  // simulation in this case
  AssertThrow(false, QMOMWithoutQMOMKitError());
#endif
}

template <int dim>
std::vector<double>
QMOM<dim>::calculate_L2_errors()
{
  analytical_solution->set_time(simulation_control->get_current_time());

  FEValues<dim>                    fe_values(*mapping,
                          *fe,
                          *cell_quadrature,
                          update_values | update_quadrature_points |
                            update_JxW_values);
  const unsigned int               n_q_points = cell_quadrature->size();
  std::vector<std::vector<double>> values(this->n_components,
                                          std::vector<double>(n_q_points));
  Vector<double>                   exact_values(this->n_components);
  std::vector<double>              squared_errors(this->n_components, 0.);
  std::vector<double>              squared_exact_norms(this->n_components, 0.);

  for (const auto &cell : dof_handler->active_cell_iterators())
    {
      if (!cell->is_locally_owned())
        continue;

      fe_values.reinit(cell);
      for (unsigned int component = 0; component < this->n_components;
           ++component)
        fe_values.get_function_values(present_solutions[component],
                                      values[component]);

      for (unsigned int q = 0; q < n_q_points; ++q)
        {
          analytical_solution->vector_value(fe_values.quadrature_point(q),
                                            exact_values);
          for (unsigned int component = 0; component < this->n_components;
               ++component)
            {
              squared_errors[component] +=
                Utilities::fixed_power<2>(values[component][q] -
                                          exact_values[component]) *
                fe_values.JxW(q);
              squared_exact_norms[component] +=
                Utilities::fixed_power<2>(exact_values[component]) *
                fe_values.JxW(q);
            }
        }
    }

  std::vector<double> global_squared_errors(this->n_components);
  std::vector<double> global_squared_exact_norms(this->n_components);
  Utilities::MPI::sum(squared_errors,
                      triangulation->get_mpi_communicator(),
                      global_squared_errors);
  Utilities::MPI::sum(squared_exact_norms,
                      triangulation->get_mpi_communicator(),
                      global_squared_exact_norms);

  // The moments differ by orders of magnitude: each error is relative to the
  // norm of its analytical solution, unless that solution vanishes
  std::vector<double> errors(this->n_components);
  for (unsigned int component = 0; component < this->n_components; ++component)
    errors[component] = global_squared_exact_norms[component] > 0. ?
                          std::sqrt(global_squared_errors[component] /
                                    global_squared_exact_norms[component]) :
                          std::sqrt(global_squared_errors[component]);
  return errors;
}

template <int dim>
void
QMOM<dim>::calculate_statistics()
{
  TimerOutput::Scope t(computing_timer, "Calculate statistics");

  const MPI_Comm mpi_communicator = triangulation->get_mpi_communicator();

  FEValues<dim>       fe_values(*mapping,
                          *fe,
                          *cell_quadrature,
                          update_values | update_JxW_values);
  const unsigned int  n_q_points = cell_quadrature->size();
  std::vector<double> values(n_q_points);

  std::vector<double> local_minima(n_components,
                                   std::numeric_limits<double>::max());
  std::vector<double> local_maxima(n_components,
                                   std::numeric_limits<double>::lowest());
  std::vector<double> local_integrals(n_components, 0.);

  for (const auto &cell : dof_handler->active_cell_iterators())
    {
      if (!cell->is_locally_owned())
        continue;

      fe_values.reinit(cell);
      for (unsigned int component = 0; component < n_components; ++component)
        {
          fe_values.get_function_values(present_solutions[component], values);
          for (unsigned int q = 0; q < n_q_points; ++q)
            {
              local_minima[component] =
                std::min(local_minima[component], values[q]);
              local_maxima[component] =
                std::max(local_maxima[component], values[q]);
              local_integrals[component] += values[q] * fe_values.JxW(q);
            }
        }
    }

  std::vector<double> minima(n_components);
  std::vector<double> maxima(n_components);
  std::vector<double> integrals(n_components);
  Utilities::MPI::min(local_minima, mpi_communicator, minima);
  Utilities::MPI::max(local_maxima, mpi_communicator, maxima);
  Utilities::MPI::sum(local_integrals, mpi_communicator, integrals);

  const double        volume = GridTools::volume(*triangulation, *mapping);
  std::vector<double> averages(n_components);
  for (unsigned int component = 0; component < n_components; ++component)
    averages[component] = integrals[component] / volume;

  // The variance is integrated in a second pass, around the average, to
  // avoid the cancellation of the difference between the average of the
  // squares and the square of the average
  std::vector<double> local_variance_integrals(n_components, 0.);
  for (const auto &cell : dof_handler->active_cell_iterators())
    {
      if (!cell->is_locally_owned())
        continue;

      fe_values.reinit(cell);
      for (unsigned int component = 0; component < n_components; ++component)
        {
          fe_values.get_function_values(present_solutions[component], values);
          for (unsigned int q = 0; q < n_q_points; ++q)
            local_variance_integrals[component] +=
              Utilities::fixed_power<2>(values[q] - averages[component]) *
              fe_values.JxW(q);
        }
    }

  std::vector<double> variance_integrals(n_components);
  Utilities::MPI::sum(local_variance_integrals,
                      mpi_communicator,
                      variance_integrals);

  const bool is_verbose = simulation_parameters.post_processing.verbosity ==
                          Parameters::Verbosity::verbose;
  if (is_verbose)
    this->pcout << "QMOM statistics:" << std::endl;

  // Number of significant digits of the statistics file
  constexpr unsigned int table_precision = 12;

  statistics_table.add_value("time", simulation_control->get_current_time());
  statistics_table.set_scientific("time", true);
  statistics_table.set_precision("time", table_precision);

  for (unsigned int component = 0; component < n_components; ++component)
    {
      const double standard_deviation =
        std::sqrt(variance_integrals[component] / volume);
      const std::string &name = component_names[component];

      if (is_verbose)
        this->pcout << "  " << name << ": min = " << minima[component]
                    << ", max = " << maxima[component]
                    << ", average = " << averages[component]
                    << ", std-dev = " << standard_deviation << std::endl;

      const std::vector<std::pair<std::string, double>> statistics = {
        {name + "_min", minima[component]},
        {name + "_max", maxima[component]},
        {name + "_average", averages[component]},
        {name + "_std-dev", standard_deviation}};
      for (const auto &[column, value] : statistics)
        {
          statistics_table.add_value(column, value);
          statistics_table.set_scientific(column, true);
          statistics_table.set_precision(column, table_precision);
        }
    }
}

template <int dim>
double
QMOM<dim>::get_residual_rescale_metric() const
{
  return simulation_parameters.linear_solver.at(PhysicsID::qmom)
             .rescale_residual_by_volume ?
           std::sqrt(GridTools::volume(*triangulation, *mapping)) :
           1.;
}

template class QMOM<2>;
template class QMOM<3>;
