// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/bdf.h>
#include <core/continuum_solid_dynamics_boundary_conditions.h>
#include <core/utilities.h>

#include <solvers/continuum_solid_dynamics.h>

#include <deal.II/base/exceptions.h>
#include <deal.II/base/function.h>
#include <deal.II/base/quadrature_lib.h>

#include <deal.II/dofs/dof_renumbering.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/component_mask.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/mapping_q.h>

#include <deal.II/grid/grid_tools.h>

#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/sparsity_tools.h>

#include <deal.II/numerics/data_component_interpretation.h>
#include <deal.II/numerics/vector_tools.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <set>
#include <string>
#include <utility>

template <int dim>
ContinuumSolidDynamics<dim>::ContinuumSolidDynamics(
  MultiphysicsInterface<dim>      *multiphysics_interface,
  const SimulationParameters<dim> &p_simulation_parameters,
  const std::shared_ptr<parallel::DistributedTriangulationBase<dim>>
                                           &p_triangulation,
  const std::shared_ptr<SimulationControl> &p_simulation_control)
  : AuxiliaryPhysics<dim, GlobalVectorType>(
      p_simulation_parameters.physics_solving_strategy.at(
        PhysicsID::continuum_solid_dynamics))
  , multiphysics(multiphysics_interface)
  , computing_timer(p_triangulation->get_mpi_communicator(),
                    this->pcout,
                    TimerOutput::never,
                    TimerOutput::wall_times)
  , simulation_parameters(p_simulation_parameters)
  , triangulation(p_triangulation)
  , simulation_control(p_simulation_control)
  , dof_handler(std::make_shared<DoFHandler<dim>>(*triangulation))
  , solid_velocity_extractor(0)
  , solid_volume_fraction_extractor(dim)
{
  AssertThrow(!simulation_parameters.mesh.simplex,
              ExcMessage("The solid phase physics does not support simplex "
                         "meshes yet."));

  this->pcout << std::setprecision(simulation_control->get_log_precision())
              << std::scientific;

  const unsigned int velocity_degree =
    simulation_parameters.fem_parameters.solid_velocity_degree;
  const unsigned int volume_fraction_degree =
    simulation_parameters.fem_parameters.solid_volume_fraction_degree;

  // Solid velocity (dim components) followed by the solid volume fraction
  fe = std::make_shared<FESystem<dim>>(FE_Q<dim>(velocity_degree),
                                       dim,
                                       FE_Q<dim>(volume_fraction_degree),
                                       1);
  // fe->degree is the highest degree of the two fields
  mapping         = std::make_shared<MappingQ<dim>>(fe->degree);
  cell_quadrature = std::make_shared<QGauss<dim>>(fe->degree + 1);
  face_quadrature = std::make_shared<QGauss<dim - 1>>(fe->degree + 1);

  present_solution = std::make_shared<GlobalVectorType>();
  solution_transfer =
    std::make_shared<SolutionTransfer<dim, GlobalVectorType>>(*dof_handler);

  previous_solutions = std::make_shared<std::vector<GlobalVectorType>>(
    maximum_number_of_previous_solutions());
  previous_solutions_transfer.reserve(previous_solutions->size());
  for (unsigned int i = 0; i < previous_solutions->size(); ++i)
    previous_solutions_transfer.emplace_back(
      SolutionTransfer<dim, GlobalVectorType>(*dof_handler));
}

template <int dim>
std::vector<OutputStruct<dim, GlobalVectorType>>
ContinuumSolidDynamics<dim>::gather_output_hook()
{
  std::vector<OutputStruct<dim, GlobalVectorType>> solution_output_structs;

  std::vector<std::string> solution_names(dim, "solid_velocity");
  solution_names.emplace_back("solid_volume_fraction");

  std::vector<DataComponentInterpretation::DataComponentInterpretation>
    component_interpretation(
      dim, DataComponentInterpretation::component_is_part_of_vector);
  component_interpretation.push_back(
    DataComponentInterpretation::component_is_scalar);

  solution_output_structs.emplace_back(
    std::in_place_type<OutputStructSolution<dim, GlobalVectorType>>,
    *dof_handler,
    *present_solution,
    solution_names,
    component_interpretation);
  return solution_output_structs;
}

template <int dim>
void
ContinuumSolidDynamics<dim>::finish_simulation()
{
  if (simulation_parameters.timer.type == Parameters::Timer::Type::end)
    {
      announce_string(this->pcout, "Continuum Solid Dynamics");
      this->pcout << std::defaultfloat;
      computing_timer.print_summary();
      this->pcout << std::scientific;
    }
}

template <int dim>
void
ContinuumSolidDynamics<dim>::percolate_time_vectors()
{
  for (unsigned int i = previous_solutions->size() - 1; i > 0; --i)
    (*previous_solutions)[i] = (*previous_solutions)[i - 1];
  (*previous_solutions)[0] = *present_solution;
}

template <int dim>
void
ContinuumSolidDynamics<dim>::postprocess([[maybe_unused]] bool first_iteration)
{}

template <int dim>
void
ContinuumSolidDynamics<dim>::output_per_iteration_timer()
{
  announce_string(this->pcout, "Continuum Solid Dynamics");
  this->pcout << std::defaultfloat;
  computing_timer.print_summary();
  this->pcout << std::scientific;
  computing_timer.reset();
}

template <int dim>
void
ContinuumSolidDynamics<dim>::pre_mesh_adaptation()
{
  solution_transfer->prepare_for_coarsening_and_refinement(*present_solution);
  for (unsigned int i = 0; i < previous_solutions->size(); ++i)
    previous_solutions_transfer[i].prepare_for_coarsening_and_refinement(
      (*previous_solutions)[i]);
}

template <int dim>
void
ContinuumSolidDynamics<dim>::post_mesh_adaptation()
{
  const auto mpi_communicator = triangulation->get_mpi_communicator();

  GlobalVectorType tmp(locally_owned_dofs, mpi_communicator);
  solution_transfer->interpolate(tmp);
  nonzero_constraints.distribute(tmp);
  *present_solution = tmp;

  for (unsigned int i = 0; i < previous_solutions->size(); ++i)
    {
      GlobalVectorType tmp_previous_solution(locally_owned_dofs,
                                             mpi_communicator);
      previous_solutions_transfer[i].interpolate(tmp_previous_solution);
      nonzero_constraints.distribute(tmp_previous_solution);
      (*previous_solutions)[i] = tmp_previous_solution;
    }
}

template <int dim>
void
ContinuumSolidDynamics<dim>::compute_error_estimate(
  [[maybe_unused]] const std::pair<const Variable,
                                   Parameters::MultipleAdaptationParameters>
                                         &ivar,
  [[maybe_unused]] dealii::Vector<float> &estimated_error_per_cell)
{
  AssertThrow(false,
              ExcMessage("Mesh adaptation based on solid phase variables is "
                         "not implemented yet."));
}

template <int dim>
void
ContinuumSolidDynamics<dim>::write_checkpoint(
  const std::string & /*checkpoint_slot_label*/)
{
  std::vector<const GlobalVectorType *> sol_set_transfer;

  solution_transfer =
    std::make_shared<SolutionTransfer<dim, GlobalVectorType>>(*dof_handler);

  sol_set_transfer.emplace_back(&(*present_solution));
  for (const auto &previous_solution : *previous_solutions)
    sol_set_transfer.emplace_back(&previous_solution);

  solution_transfer->prepare_for_serialization(sol_set_transfer);
}

template <int dim>
void
ContinuumSolidDynamics<dim>::read_checkpoint(
  const std::string & /*checkpoint_slot_label*/)
{
  const auto mpi_communicator = triangulation->get_mpi_communicator();
  this->pcout << "Reading solid phase checkpoint" << std::endl;

  std::vector<GlobalVectorType *> input_vectors(1 + previous_solutions->size());
  GlobalVectorType distributed_system(locally_owned_dofs, mpi_communicator);
  input_vectors[0] = &distributed_system;

  std::vector<GlobalVectorType> distributed_previous_solutions;
  distributed_previous_solutions.reserve(previous_solutions->size());
  for (unsigned int i = 0; i < previous_solutions->size(); ++i)
    {
      distributed_previous_solutions.emplace_back(
        GlobalVectorType(locally_owned_dofs, mpi_communicator));
      input_vectors[i + 1] = &distributed_previous_solutions[i];
    }

  solution_transfer->deserialize(input_vectors);

  *present_solution = distributed_system;
  for (unsigned int i = 0; i < previous_solutions->size(); ++i)
    (*previous_solutions)[i] = distributed_previous_solutions[i];
}

template <int dim>
std::vector<OutputStructTableHandler>
ContinuumSolidDynamics<dim>::gather_tables()
{
  return std::vector<OutputStructTableHandler>();
}

template <int dim>
void
ContinuumSolidDynamics<dim>::build_constraints(
  AffineConstraints<double> &constraints,
  const bool                 homogeneous)
{
  const auto &boundary_conditions =
    simulation_parameters.continuum_solid_dynamics_boundary_conditions;
  const double        time = simulation_control->get_current_time();
  const ComponentMask velocity_mask =
    fe->component_mask(solid_velocity_extractor);

  constraints.clear();
  constraints.reinit(locally_owned_dofs, locally_relevant_dofs);
  DoFTools::make_hanging_node_constraints(*dof_handler, constraints);

  for (const auto &[id, type] : boundary_conditions.type)
    {
      if (type ==
          BoundaryConditions::ContinuumSolidDynamicsBoundaryType::noslip)
        {
          // Zero solid velocity, the solid volume fraction is free
          VectorTools::interpolate_boundary_values(*mapping,
                                                   *dof_handler,
                                                   id,
                                                   Functions::ZeroFunction<dim>(
                                                     dim + 1),
                                                   constraints,
                                                   velocity_mask);
        }
      else if (type ==
               BoundaryConditions::ContinuumSolidDynamicsBoundaryType::slip)
        {
          // Zero normal solid velocity, the solid volume fraction is free
          const std::set<types::boundary_id> slip_boundaries = {id};
          VectorTools::compute_no_normal_flux_constraints(
            *dof_handler, 0, slip_boundaries, constraints, *mapping);
        }
      else if (type ==
               BoundaryConditions::ContinuumSolidDynamicsBoundaryType::function)
        {
          // Imposed solid velocity and solid volume fraction
          if (homogeneous)
            {
              VectorTools::interpolate_boundary_values(
                *mapping,
                *dof_handler,
                id,
                Functions::ZeroFunction<dim>(dim + 1),
                constraints);
            }
          else
            {
              boundary_conditions.function.at(id)->set_time(time);
              VectorTools::interpolate_boundary_values(
                *mapping,
                *dof_handler,
                id,
                *boundary_conditions.function.at(id),
                constraints);
            }
        }
      else if (type ==
               BoundaryConditions::ContinuumSolidDynamicsBoundaryType::periodic)
        {
          const auto &periodic_boundary =
            boundary_conditions.periodic_boundaries.at(id);
          DoFTools::make_periodicity_constraints(*dof_handler,
                                                 id,
                                                 periodic_boundary.neighbor_id,
                                                 periodic_boundary.direction,
                                                 constraints);
        }
    }
  constraints.close();
}

template <int dim>
void
ContinuumSolidDynamics<dim>::define_constraints()
{
  build_constraints(nonzero_constraints, false);
  build_constraints(zero_constraints, true);
}

template <int dim>
void
ContinuumSolidDynamics<dim>::update_boundary_conditions()
{
  if (!simulation_parameters.continuum_solid_dynamics_boundary_conditions
         .time_dependent)
    return;

  build_constraints(nonzero_constraints, false);
}

template <int dim>
void
ContinuumSolidDynamics<dim>::setup_dofs()
{
  dof_handler->distribute_dofs(*fe);
  DoFRenumbering::Cuthill_McKee(*dof_handler);

  const auto mpi_communicator = triangulation->get_mpi_communicator();

  locally_owned_dofs    = dof_handler->locally_owned_dofs();
  locally_relevant_dofs = DoFTools::extract_locally_relevant_dofs(*dof_handler);

  present_solution->reinit(locally_owned_dofs,
                           locally_relevant_dofs,
                           mpi_communicator);
  for (auto &solution : *previous_solutions)
    solution.reinit(locally_owned_dofs,
                    locally_relevant_dofs,
                    mpi_communicator);

  evaluation_point.reinit(locally_owned_dofs,
                          locally_relevant_dofs,
                          mpi_communicator);
  system_rhs.reinit(locally_owned_dofs, mpi_communicator);
  newton_update.reinit(locally_owned_dofs, mpi_communicator);
  local_evaluation_point.reinit(locally_owned_dofs, mpi_communicator);

  define_constraints();

  DynamicSparsityPattern dsp(locally_relevant_dofs);
  DoFTools::make_sparsity_pattern(*dof_handler,
                                  dsp,
                                  nonzero_constraints,
                                  /*keep_constrained_dofs = */ true);
  SparsityTools::distribute_sparsity_pattern(dsp,
                                             locally_owned_dofs,
                                             mpi_communicator,
                                             locally_relevant_dofs);
  system_matrix.reinit(locally_owned_dofs,
                       locally_owned_dofs,
                       dsp,
                       mpi_communicator);

  this->pcout << "   Number of solid phase degrees of freedom: "
              << dof_handler->n_dofs() << std::endl;

  // Share the solid phase fields with the other physics (e.g. VANS)
  multiphysics->set_dof_handler(PhysicsID::continuum_solid_dynamics,
                                dof_handler);
  multiphysics->set_mapping(PhysicsID::continuum_solid_dynamics, mapping);
  multiphysics->set_solution(PhysicsID::continuum_solid_dynamics,
                             present_solution);
  multiphysics->set_previous_solutions(PhysicsID::continuum_solid_dynamics,
                                       previous_solutions);
}

template <int dim>
void
ContinuumSolidDynamics<dim>::set_initial_conditions()
{
  VectorTools::interpolate(
    *mapping,
    *dof_handler,
    simulation_parameters.initial_condition->continuum_solid_dynamics,
    newton_update);
  nonzero_constraints.distribute(newton_update);
  *present_solution = newton_update;
  percolate_time_vectors();
}

template <int dim>
void
ContinuumSolidDynamics<dim>::solve_linear_system()
{
  AssertThrow(false,
              ExcMessage("The solid phase linear solver is not implemented "
                         "yet."));
}

template <int dim>
void
ContinuumSolidDynamics<dim>::assemble_system_matrix()
{
  AssertThrow(false,
              ExcMessage("The solid phase system matrix assembly is not "
                         "implemented yet."));
}

template <int dim>
void
ContinuumSolidDynamics<dim>::assemble_system_rhs()
{
  AssertThrow(false,
              ExcMessage("The solid phase right-hand side assembly is not "
                         "implemented yet."));
}

template <int dim>
void
ContinuumSolidDynamics<dim>::output_newton_update_norms()
{
  this->pcout << "\t  ||dx||_L2 = " << std::setw(6) << newton_update.l2_norm()
              << std::setw(6)
              << "\t  ||dx||_Linfty = " << newton_update.linfty_norm()
              << std::endl;
}

template <int dim>
double
ContinuumSolidDynamics<dim>::get_residual_rescale_metric() const
{
  return simulation_parameters.linear_solver
             .at(PhysicsID::continuum_solid_dynamics)
             .rescale_residual_by_volume ?
           std::sqrt(GridTools::volume(*triangulation, *mapping)) :
           1.;
}

template class ContinuumSolidDynamics<2>;
template class ContinuumSolidDynamics<3>;
