// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <fem-dem/average_velocities_with_void_fraction.h>

#include <deal.II/base/index_set.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/point.h>

#include <deal.II/fe/fe.h>

#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/vector.h>
#include <deal.II/lac/vector_operation.h>

#include <deal.II/numerics/data_component_interpretation.h>

#include <array>
#include <type_traits>
#include <variant>

template <int dim, typename VectorType, typename DofsType>
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  AverageVelocitiesWithVoidFraction(
    DoFHandler<dim>        &dof_handler,
    const DoFHandler<dim>  &void_fraction_dof_handler,
    const GlobalVectorType &void_fraction)
  : AverageVelocities<dim, VectorType, DofsType>(dof_handler)
  , void_fraction_dof_handler(void_fraction_dof_handler)
  , void_fraction(void_fraction)
  , average_void_fraction(dof_handler)
  , average_void_fraction_velocities(dof_handler)
  , void_fraction_velocity_covariances(dof_handler)
{
  AssertThrow(&dof_handler.get_triangulation() ==
                &void_fraction_dof_handler.get_triangulation(),
              ExcMessage("The time averages weighted by the void fraction "
                         "require the void fraction and the fluid to be "
                         "defined on the same triangulation."));
}

template <int dim, typename VectorType, typename DofsType>
void
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  calculate_average_velocities(
    const VectorType                      &local_evaluation_point,
    const Parameters::PostProcessing<dim> &post_processing,
    const double                          &current_time,
    const double                          &time_step)
{
  // Average velocities, pressure and Reynolds stresses. After this call, the
  // averaging time and the average velocities <u>_n include the current
  // time step.
  AverageVelocities<dim, VectorType, DofsType>::calculate_average_velocities(
    local_evaluation_point, post_processing, current_time, time_step);

  if (!this->has_started_averaging)
    return;

  interpolate_void_fraction_at_support_points();

  // <eps>_{n-1} is required by the Welford update of the covariances.
  previous_average_void_fraction = average_void_fraction.average;

  calculate_void_fraction_samples(local_evaluation_point);
  average_void_fraction.accumulate_sample(this->total_time_for_average);
  average_void_fraction_velocities.accumulate_sample(
    this->total_time_for_average);

  calculate_void_fraction_fluctuation_samples(local_evaluation_point);
  void_fraction_velocity_covariances.accumulate_sample(
    this->total_time_for_average);
}

template <int dim, typename VectorType, typename DofsType>
void
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  update_average_velocities()
{
  AverageVelocities<dim, VectorType, DofsType>::update_average_velocities();

  // Same tolerance as AverageVelocities: before the averaging starts, the
  // averaging time is zero and the averages are left unchanged.
  constexpr double minimal_time_for_average = 1e-16;
  if (this->total_time_for_average > minimal_time_for_average)
    {
      average_void_fraction.update_average(this->total_time_for_average);
      average_void_fraction_velocities.update_average(
        this->total_time_for_average);
      void_fraction_velocity_covariances.update_average(
        this->total_time_for_average);
    }
}

template <int dim, typename VectorType, typename DofsType>
void
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  initialize_vectors(const DofsType &locally_owned_dofs,
                     const DofsType &locally_relevant_dofs,
                     const MPI_Comm &mpi_communicator)
{
  // The average void fraction and the variance of the void fraction are
  // stored in the pressure slot, at the pressure degrees of freedom that share
  // their support point with a velocity support point. A pressure support point
  // without a velocity support point would keep a value of zero, e.g. at the
  // middle of the edges with Q3-Q2 elements, whose support points are the
  // Gauss-Lobatto points.
  const FiniteElement<dim> &fe = this->dof_handler.get_fe();
  const FiniteElement<dim> &velocity_fe =
    fe.base_element(fe.component_to_base_index(0).first);
  const FiniteElement<dim> &pressure_fe =
    fe.base_element(fe.component_to_base_index(dim).first);

  // Same tolerance as AverageVelocities to identify two unit support points.
  constexpr double support_point_tolerance = 1e-12;
  for (const Point<dim> &pressure_point : pressure_fe.get_unit_support_points())
    {
      bool is_velocity_support_point = false;
      for (const Point<dim> &velocity_point :
           velocity_fe.get_unit_support_points())
        if (pressure_point.distance(velocity_point) < support_point_tolerance)
          is_velocity_support_point = true;

      AssertThrow(is_velocity_support_point,
                  ExcMessage(
                    "The time averages weighted by the void fraction are not "
                    "supported with a velocity of degree " +
                    std::to_string(velocity_fe.degree) +
                    " and a pressure of degree " +
                    std::to_string(pressure_fe.degree) +
                    ", since a pressure support point is not a velocity "
                    "support point. Use equal-order elements or a pressure of "
                    "degree 1, or disable 'calculate average velocities'."));
    }

  AverageVelocities<dim, VectorType, DofsType>::initialize_vectors(
    locally_owned_dofs, locally_relevant_dofs, mpi_communicator);

  void_fraction_at_support_points.reinit(locally_owned_dofs, mpi_communicator);
  previous_average_void_fraction.reinit(locally_owned_dofs, mpi_communicator);

  average_void_fraction.reinit(locally_owned_dofs,
                               locally_relevant_dofs,
                               mpi_communicator);
  average_void_fraction_velocities.reinit(locally_owned_dofs,
                                          locally_relevant_dofs,
                                          mpi_communicator);
  void_fraction_velocity_covariances.reinit(locally_owned_dofs,
                                            locally_relevant_dofs,
                                            mpi_communicator);
}

template <int dim, typename VectorType, typename DofsType>
void
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  prepare_for_mesh_adaptation()
{
  AverageVelocities<dim, VectorType, DofsType>::prepare_for_mesh_adaptation();

  average_void_fraction.prepare_for_mesh_adaptation();
  average_void_fraction_velocities.prepare_for_mesh_adaptation();
  void_fraction_velocity_covariances.prepare_for_mesh_adaptation();
}

template <int dim, typename VectorType, typename DofsType>
void
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  post_mesh_adaptation()
{
  // The sums are transferred before calling the base class, which reevaluates
  // all the averages through update_average_velocities().
  average_void_fraction.post_mesh_adaptation();
  average_void_fraction_velocities.post_mesh_adaptation();
  void_fraction_velocity_covariances.post_mesh_adaptation();

  AverageVelocities<dim, VectorType, DofsType>::post_mesh_adaptation();
}

template <int dim, typename VectorType, typename DofsType>
std::vector<const VectorType *>
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::save(
  const std::string &prefix)
{
  std::vector<const VectorType *> sum_vectors =
    AverageVelocities<dim, VectorType, DofsType>::save(prefix);

  sum_vectors.push_back(&average_void_fraction.get_sum_for_checkpoint());
  sum_vectors.push_back(
    &average_void_fraction_velocities.get_sum_for_checkpoint());
  sum_vectors.push_back(
    &void_fraction_velocity_covariances.get_sum_for_checkpoint());

  return sum_vectors;
}

template <int dim, typename VectorType, typename DofsType>
std::vector<VectorType *>
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::read(
  const std::string &prefix)
{
  std::vector<VectorType *> sum_vectors =
    AverageVelocities<dim, VectorType, DofsType>::read(prefix);

  sum_vectors.push_back(&average_void_fraction.get_sum_for_deserialization());
  sum_vectors.push_back(
    &average_void_fraction_velocities.get_sum_for_deserialization());
  sum_vectors.push_back(
    &void_fraction_velocity_covariances.get_sum_for_deserialization());

  return sum_vectors;
}

template <int dim, typename VectorType, typename DofsType>
void
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  sanitize_after_restart(const double current_time)
{
  // The sums are restored before calling the base class, which reevaluates
  // all the averages through update_average_velocities().
  average_void_fraction.restore_sum_after_restart();
  average_void_fraction_velocities.restore_sum_after_restart();
  void_fraction_velocity_covariances.restore_sum_after_restart();

  AverageVelocities<dim, VectorType, DofsType>::sanitize_after_restart(
    current_time);
}

template <int dim, typename VectorType, typename DofsType>
void
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  zero_average_after_restart()
{
  AverageVelocities<dim, VectorType, DofsType>::zero_average_after_restart();

  // The average void fraction is also reset, so that the first sample after
  // the reset gives a zero covariance, as it does at the start of the
  // averaging.
  average_void_fraction.zero();
  average_void_fraction_velocities.zero();
  void_fraction_velocity_covariances.zero();
}

template <int dim, typename VectorType, typename DofsType>
const VectorType &
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  get_average_void_fraction_velocities()
{
  return average_void_fraction_velocities.get_average_with_ghost_values();
}

template <int dim, typename VectorType, typename DofsType>
const VectorType &
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  get_void_fraction_velocity_covariances()
{
  return void_fraction_velocity_covariances.get_average_with_ghost_values();
}

template <int dim, typename VectorType, typename DofsType>
void
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  add_output_structs(std::vector<OutputStruct<dim, VectorType>> &output_structs)
{
  AverageVelocities<dim, VectorType, DofsType>::add_output_structs(
    output_structs);

  // The dim first components are vectors and the last one, in the pressure
  // slot, is a scalar.
  std::vector<DataComponentInterpretation::DataComponentInterpretation>
    data_component_interpretation(
      dim, DataComponentInterpretation::component_is_part_of_vector);
  data_component_interpretation.emplace_back(
    DataComponentInterpretation::component_is_scalar);

  std::vector<std::string> average_names(dim, "average_void_fraction_velocity");
  average_names.emplace_back("average_void_fraction");
  output_structs.emplace_back(
    std::in_place_type<OutputStructSolution<dim, VectorType>>,
    this->dof_handler,
    get_average_void_fraction_velocities(),
    average_names,
    data_component_interpretation);

  std::vector<std::string> covariance_names(
    dim, "void_fraction_velocity_covariance");
  covariance_names.emplace_back("void_fraction_variance");
  output_structs.emplace_back(
    std::in_place_type<OutputStructSolution<dim, VectorType>>,
    this->dof_handler,
    get_void_fraction_velocity_covariances(),
    covariance_names,
    data_component_interpretation);
}

template <int dim, typename VectorType, typename DofsType>
void
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  interpolate_void_fraction_at_support_points()
{
  const FiniteElement<dim> &fe = this->dof_handler.get_fe();
  const FiniteElement<dim> &velocity_fe =
    fe.base_element(fe.component_to_base_index(0).first);
  const FiniteElement<dim> &void_fraction_fe =
    void_fraction_dof_handler.get_fe();
  AssertThrow(void_fraction_fe.n_components() == 1,
              ExcMessage("The void fraction must be a scalar field."));
  AssertThrow(void_fraction_fe.is_primitive(), ExcNotImplemented());

  // Values of the void fraction shape functions at the velocity support points
  // of the reference cell. Since both DoFHandlers share the triangulation, the
  // void fraction at a velocity support point is the sum of these values
  // multiplied by the void fraction degrees of freedom of the cell.
  const std::vector<Point<dim>> &velocity_unit_support_points =
    velocity_fe.get_unit_support_points();
  const unsigned int n_velocity_nodes     = velocity_fe.n_dofs_per_cell();
  const unsigned int n_void_fraction_dofs = void_fraction_fe.n_dofs_per_cell();
  FullMatrix<double> void_fraction_shape_values(n_velocity_nodes,
                                                n_void_fraction_dofs);
  for (unsigned int i = 0; i < n_velocity_nodes; ++i)
    for (unsigned int j = 0; j < n_void_fraction_dofs; ++j)
      void_fraction_shape_values(i, j) =
        void_fraction_fe.shape_value(j, velocity_unit_support_points[i]);

  const IndexSet &locally_owned_dofs = this->dof_handler.locally_owned_dofs();
  std::vector<types::global_dof_index> dof_indices(fe.n_dofs_per_cell());
  Vector<double> local_void_fraction(n_void_fraction_dofs);

  for (const auto &cell : this->dof_handler.active_cell_iterators())
    {
      if (!cell->is_locally_owned())
        continue;

      cell->get_dof_indices(dof_indices);
      const auto void_fraction_cell =
        cell->as_dof_handler_iterator(void_fraction_dof_handler);
      void_fraction_cell->get_dof_values(void_fraction, local_void_fraction);

      // Every cell that shares a velocity support point gives it the same
      // value, since the void fraction is continuous.
      for (unsigned int i = 0; i < fe.n_dofs_per_cell(); ++i)
        {
          const auto [component, velocity_node] =
            fe.system_to_component_index(i);
          if (component >= dim ||
              !locally_owned_dofs.is_element(dof_indices[i]))
            continue;

          double void_fraction_value = 0.;
          for (unsigned int j = 0; j < n_void_fraction_dofs; ++j)
            void_fraction_value +=
              void_fraction_shape_values(velocity_node, j) *
              local_void_fraction[j];
          void_fraction_at_support_points(dof_indices[i]) = void_fraction_value;
        }
    }

  void_fraction_at_support_points.compress(VectorOperation::insert);
}

// The samples are computed at every locally owned velocity support point, as
// the Reynolds stresses in AverageVelocities::calculate_reynolds_stresses().
// The global indices of the degrees of freedom are also the global indices of
// the vectors.
template <int dim, typename VectorType, typename DofsType>
void
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  calculate_void_fraction_samples(const VectorType &local_evaluation_point)
{
  const double time_step = this->dt;

  for (const auto &support_point : this->locally_owned_support_points)
    {
      const std::array<types::global_dof_index, dim> &velocity_dofs =
        support_point.velocity;
      const double void_fraction_value =
        void_fraction_at_support_points(velocity_dofs[0]);

      for (int d = 0; d < dim; ++d)
        {
          // eps*dt
          average_void_fraction.sample_dt(velocity_dofs[d]) =
            void_fraction_value * time_step;

          // eps*u*dt, eps*v*dt and eps*w*dt
          average_void_fraction_velocities.sample_dt(velocity_dofs[d]) =
            void_fraction_value * local_evaluation_point(velocity_dofs[d]) *
            time_step;
        }

      // eps*dt in the pressure slot
      if (support_point.pressure != numbers::invalid_dof_index)
        average_void_fraction_velocities.sample_dt(support_point.pressure) =
          void_fraction_value * time_step;
    }

  average_void_fraction.sample_dt.compress(VectorOperation::insert);
  average_void_fraction_velocities.sample_dt.compress(VectorOperation::insert);
}

template <int dim, typename VectorType, typename DofsType>
void
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  calculate_void_fraction_fluctuation_samples(
    const VectorType &local_evaluation_point)
{
  const double time_step = this->dt;

  for (const auto &support_point : this->locally_owned_support_points)
    {
      const std::array<types::global_dof_index, dim> &velocity_dofs =
        support_point.velocity;
      const double void_fraction_value =
        void_fraction_at_support_points(velocity_dofs[0]);

      // eps - <eps>_{n-1} and eps - <eps>_n
      const double fluctuation_from_previous_average =
        void_fraction_value - previous_average_void_fraction(velocity_dofs[0]);
      const double fluctuation_from_current_average =
        void_fraction_value - average_void_fraction.average(velocity_dofs[0]);

      // (eps - <eps>_{n-1})(u - <u>_n)*dt for the u, v and w slots
      for (int d = 0; d < dim; ++d)
        void_fraction_velocity_covariances.sample_dt(velocity_dofs[d]) =
          fluctuation_from_previous_average *
          (local_evaluation_point(velocity_dofs[d]) -
           this->average_velocities(velocity_dofs[d])) *
          time_step;

      // (eps - <eps>_{n-1})(eps - <eps>_n)*dt in the pressure slot
      if (support_point.pressure != numbers::invalid_dof_index)
        void_fraction_velocity_covariances.sample_dt(support_point.pressure) =
          fluctuation_from_previous_average * fluctuation_from_current_average *
          time_step;
    }

  void_fraction_velocity_covariances.sample_dt.compress(
    VectorOperation::insert);
}

template <int dim, typename VectorType, typename DofsType>
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  TimeAveragedField::TimeAveragedField(const DoFHandler<dim> &dof_handler)
  : solution_transfer(dof_handler, true)
{}

template <int dim, typename VectorType, typename DofsType>
void
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  TimeAveragedField::reinit(const DofsType &locally_owned_dofs,
                            const DofsType &locally_relevant_dofs,
                            const MPI_Comm &mpi_communicator)
{
  sample_dt.reinit(locally_owned_dofs, mpi_communicator);
  sum_sample_dt.reinit(locally_owned_dofs, mpi_communicator);
  average.reinit(locally_owned_dofs, mpi_communicator);
  sum_sample_dt_with_ghost_cells.reinit(locally_owned_dofs,
                                        locally_relevant_dofs,
                                        mpi_communicator);
  ghosted_copy.reinit(locally_owned_dofs,
                      locally_relevant_dofs,
                      mpi_communicator);
}

template <int dim, typename VectorType, typename DofsType>
void
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  TimeAveragedField::accumulate_sample(const double total_time_for_average)
{
  AssertThrow(total_time_for_average > 0.,
              ExcMessage("The time over which the fields are averaged must "
                         "be positive once the averaging has started."));
  sum_sample_dt += sample_dt;
  update_average(total_time_for_average);
}

template <int dim, typename VectorType, typename DofsType>
void
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  TimeAveragedField::update_average(const double total_time_for_average)
{
  average.equ(1. / total_time_for_average, sum_sample_dt);
}

template <int dim, typename VectorType, typename DofsType>
void
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  TimeAveragedField::prepare_for_mesh_adaptation()
{
  ghosted_copy = sum_sample_dt;
  solution_transfer.prepare_for_coarsening_and_refinement(ghosted_copy);
}

template <int dim, typename VectorType, typename DofsType>
void
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  TimeAveragedField::post_mesh_adaptation()
{
  if constexpr (std::is_same_v<VectorType,
                               LinearAlgebra::distributed::Vector<double>>)
    {
      // When the vectors are deal.II vectors, the solution transfer expects a
      // vector with ghost entries
      solution_transfer.interpolate(sum_sample_dt_with_ghost_cells);
      sum_sample_dt = sum_sample_dt_with_ghost_cells;
    }
  else
    {
      // When the vectors are Trilinos vectors, the solution transfer expects a
      // locally owned vector
      solution_transfer.interpolate(sum_sample_dt);
      sum_sample_dt_with_ghost_cells = sum_sample_dt;
    }
}

template <int dim, typename VectorType, typename DofsType>
const VectorType &
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  TimeAveragedField::get_sum_for_checkpoint()
{
  sum_sample_dt_with_ghost_cells = sum_sample_dt;
  return sum_sample_dt_with_ghost_cells;
}

template <int dim, typename VectorType, typename DofsType>
VectorType &
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  TimeAveragedField::get_sum_for_deserialization()
{
  if constexpr (std::is_same_v<VectorType,
                               LinearAlgebra::distributed::Vector<double>>)
    return sum_sample_dt_with_ghost_cells;
  else
    return sum_sample_dt;
}

template <int dim, typename VectorType, typename DofsType>
void
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  TimeAveragedField::restore_sum_after_restart()
{
  if constexpr (std::is_same_v<VectorType,
                               LinearAlgebra::distributed::Vector<double>>)
    {
      sum_sample_dt = sum_sample_dt_with_ghost_cells;
      // The compress() that ends the deserialization zeroes the ghost values.
      sum_sample_dt_with_ghost_cells.update_ghost_values();
    }
  else
    sum_sample_dt_with_ghost_cells = sum_sample_dt;
}

template <int dim, typename VectorType, typename DofsType>
void
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  TimeAveragedField::zero()
{
  sum_sample_dt                  = 0.;
  sum_sample_dt_with_ghost_cells = 0.;
  average                        = 0.;
}

template <int dim, typename VectorType, typename DofsType>
const VectorType &
AverageVelocitiesWithVoidFraction<dim, VectorType, DofsType>::
  TimeAveragedField::get_average_with_ghost_values()
{
  ghosted_copy = average;
  return ghosted_copy;
}

template class AverageVelocitiesWithVoidFraction<2, GlobalVectorType, IndexSet>;

template class AverageVelocitiesWithVoidFraction<3, GlobalVectorType, IndexSet>;

#ifndef LETHE_USE_LDV
template class AverageVelocitiesWithVoidFraction<
  2,
  LinearAlgebra::distributed::Vector<double>,
  IndexSet>;

template class AverageVelocitiesWithVoidFraction<
  3,
  LinearAlgebra::distributed::Vector<double>,
  IndexSet>;
#endif
