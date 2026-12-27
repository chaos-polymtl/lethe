// SPDX-FileCopyrightText: Copyright (c) 2023-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/lethe_grid_tools.h>
#include <core/sdirk_stage_data.h>
#include <core/time_integration_utilities.h>

#include <solvers/fluid_dynamics_matrix_free_operators.h>
#include <solvers/stabilization.h>

#include <deal.II/base/mpi.h>

#include <deal.II/grid/grid_generator.h>

#include <deal.II/lac/sparsity_tools.h>

#include <deal.II/multigrid/mg_tools.h>

#include <algorithm>
#include <string>

/**
 * @brief Creates and fills a table that works as bool dof mask object
 * needed for the sparsity pattern and computation of the system matrix
 * of the coarse level in case FE_Q_iso_Q1 elements are used.
 *
 * @tparam dim An integer that denotes the number of spatial dimensions.
 * @tparam spacedim Space dimension.
 * @param[in] fe Type of finite element used.
 * @param[in] quadrature Quadrature being used.
 * @return  Table<2, bool> Boolean mask with pairs of dof indices.
 */
template <int dim, int spacedim>
const Table<2, bool>
create_bool_dof_mask(const FiniteElement<dim, spacedim> &fe,
                     const Quadrature<dim>              &quadrature)
{
  const auto compute_scalar_bool_dof_mask = [&quadrature](const auto &fe) {
    Table<2, bool>           bool_dof_mask(fe.dofs_per_cell, fe.dofs_per_cell);
    MappingQ1<dim, spacedim> mapping;
    FEValues<dim>            fe_values(mapping, fe, quadrature, update_values);

    Triangulation<dim, spacedim> tria;
    GridGenerator::hyper_cube(tria);

    fe_values.reinit(tria.begin());
    for (unsigned int i = 0; i < fe.dofs_per_cell; ++i)
      for (unsigned int j = 0; j < fe.dofs_per_cell; ++j)
        {
          double sum = 0;
          for (unsigned int q = 0; q < quadrature.size(); ++q)
            sum += fe_values.shape_value(i, q) * fe_values.shape_value(j, q);
          if (sum != 0)
            bool_dof_mask(i, j) = true;
        }

    return bool_dof_mask;
  };

  Table<2, bool> bool_dof_mask(fe.dofs_per_cell, fe.dofs_per_cell);

  if (fe.n_components() == 1)
    {
      bool_dof_mask = compute_scalar_bool_dof_mask(fe);
    }
  else
    {
      const auto scalar_bool_dof_mask =
        compute_scalar_bool_dof_mask(fe.base_element(0));

      for (unsigned int i = 0; i < fe.n_dofs_per_cell(); ++i)
        for (unsigned int j = 0; j < fe.n_dofs_per_cell(); ++j)
          if (scalar_bool_dof_mask[fe.system_to_component_index(i).second]
                                  [fe.system_to_component_index(j).second])
            bool_dof_mask[i][j] = true;
    }


  return bool_dof_mask;
}

/**
 * @brief Cross product of the angular velocity of the rotating frame with a
 * vector. In 2D, the angular velocity is along z.
 *
 * @tparam dim An integer that denotes the number of spatial dimensions.
 * @tparam n_components Number of components of @p vector, of which only the
 * first @p dim are used.
 * @tparam Number Abstract type for number across the class (i.e., double).
 *
 * @param[in] angular_velocity Angular velocity of the rotating frame.
 * @param[in] vector Vector multiplied by the angular velocity.
 *
 * @return \f$\boldsymbol{\omega} \times \mathbf{v}\f$.
 */
template <int dim, int n_components, typename Number>
inline Tensor<1, dim, VectorizedArray<Number>>
angular_velocity_cross_product(
  const Tensor<1, 3>                                     &angular_velocity,
  const Tensor<1, n_components, VectorizedArray<Number>> &vector)
{
  static_assert(n_components >= dim,
                "The vector must have at least dim components.");

  Tensor<1, dim, VectorizedArray<Number>> result;
  if constexpr (dim == 2)
    {
      result[0] = -angular_velocity[2] * vector[1];
      result[1] = angular_velocity[2] * vector[0];
    }
  else
    {
      result[0] =
        angular_velocity[1] * vector[2] - angular_velocity[2] * vector[1];
      result[1] =
        angular_velocity[2] * vector[0] - angular_velocity[0] * vector[2];
      result[2] =
        angular_velocity[0] * vector[1] - angular_velocity[1] * vector[0];
    }
  return result;
}

/**
 * @brief Coriolis and centrifugal accelerations of the single rotating frame,
 * \f$2\boldsymbol{\omega} \times \mathbf{u} + \boldsymbol{\omega} \times
 * (\boldsymbol{\omega} \times \mathbf{r})\f$, with the rotation axis passing
 * through the origin.
 *
 * @tparam dim An integer that denotes the number of spatial dimensions.
 * @tparam n_components Number of components of @p velocity, of which only the
 * first @p dim are used.
 * @tparam Number Abstract type for number across the class (i.e., double).
 *
 * @param[in] angular_velocity Angular velocity of the rotating frame.
 * @param[in] velocity Velocity in the rotating frame.
 * @param[in] position Position of the quadrature points.
 *
 * @return Sum of the Coriolis and centrifugal accelerations.
 */
template <int dim, int n_components, typename Number>
inline Tensor<1, dim, VectorizedArray<Number>>
rotating_frame_acceleration(
  const Tensor<1, 3>                                     &angular_velocity,
  const Tensor<1, n_components, VectorizedArray<Number>> &velocity,
  const Point<dim, VectorizedArray<Number>>              &position)
{
  return 2. * angular_velocity_cross_product<dim>(angular_velocity, velocity) +
         angular_velocity_cross_product<dim>(
           angular_velocity,
           angular_velocity_cross_product<dim>(angular_velocity, position));
}



template <int dim, typename number>
NavierStokesOperatorBase<dim, number>::NavierStokesOperatorBase()
  : pcout(std::cout, Utilities::MPI::this_mpi_process(MPI_COMM_WORLD) == 0)
  , timer(this->pcout, TimerOutput::never, TimerOutput::wall_times)
{}

template <int dim, typename number>
NavierStokesOperatorBase<dim, number>::NavierStokesOperatorBase(
  const Mapping<dim>                               &mapping,
  const DoFHandler<dim>                            &dof_handler,
  const AffineConstraints<number>                  &constraints,
  const Quadrature<dim>                            &quadrature,
  const std::shared_ptr<Function<dim>>             &forcing_function,
  const Parameters::VelocitySource                 &velocity_sources,
  const std::shared_ptr<PhysicalPropertiesManager> &physical_properties_manager,
  const Parameters::Stabilization                  &stabilization_parameters,
  const unsigned int                                mg_level,
  const std::shared_ptr<SimulationControl>         &simulation_control,
  const BoundaryConditions::FluidDynamicsBoundaryConditions<dim>
             &boundary_conditions,
  const bool &enable_hessians_jacobian,
  const bool &enable_hessians_residual,
  const bool &enable_mortar)
  : pcout(std::cout, Utilities::MPI::this_mpi_process(MPI_COMM_WORLD) == 0)
  , timer(this->pcout, TimerOutput::never, TimerOutput::wall_times)
{
  this->reinit(mapping,
               dof_handler,
               constraints,
               quadrature,
               forcing_function,
               velocity_sources,
               physical_properties_manager,
               stabilization_parameters,
               mg_level,
               simulation_control,
               boundary_conditions,
               enable_hessians_jacobian,
               enable_hessians_residual,
               enable_mortar);
}

template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::reinit(
  const Mapping<dim>                               &mapping,
  const DoFHandler<dim>                            &dof_handler,
  const AffineConstraints<number>                  &constraints,
  const Quadrature<dim>                            &quadrature,
  const std::shared_ptr<Function<dim>>             &forcing_function,
  const Parameters::VelocitySource                 &velocity_sources,
  const std::shared_ptr<PhysicalPropertiesManager> &physical_properties_manager,
  const Parameters::Stabilization                  &stabilization_parameters,
  const unsigned int                                mg_level,
  const std::shared_ptr<SimulationControl>         &simulation_control,
  const BoundaryConditions::FluidDynamicsBoundaryConditions<dim>
             &boundary_conditions,
  const bool &enable_hessians_jacobian,
  const bool &enable_hessians_residual,
  const bool &enable_mortar)
{
  this->enable_face_terms = false;

  this->boundary_conditions = boundary_conditions;

  this->enable_mortar = enable_mortar;

  this->system_matrix.clear();
  this->constraints.copy_from(constraints);

  typename MatrixFree<dim, number>::AdditionalData additional_data;
  additional_data.mapping_update_flags =
    (update_values | update_gradients | update_JxW_values);

  // The second derivatives of the mapping are only computed and stored when
  // the hessians of the solution are evaluated: by the Jacobian and the
  // residual when enabled, and by the non-Newtonian operator, which reads the
  // hessians of the linearization point to compute the gradient of the shear
  // rate.
  if (enable_hessians_jacobian || enable_hessians_residual ||
      (physical_properties_manager &&
       physical_properties_manager->is_non_newtonian()))
    additional_data.mapping_update_flags |= update_hessians;

  this->rotating_frame_type = velocity_sources.rotating_frame_type;
  this->angular_velocity[0] = velocity_sources.omega_x;
  this->angular_velocity[1] = velocity_sources.omega_y;
  this->angular_velocity[2] = velocity_sources.omega_z;

  const bool is_srf = this->rotating_frame_type ==
                      Parameters::VelocitySource::RotatingFrameType::srf;

  // The quadrature points of the cells are only used to evaluate the forcing
  // function, the ALE velocity of the mortar method and the centrifugal
  // acceleration.
  if (forcing_function || enable_mortar || is_srf)
    additional_data.mapping_update_flags |= update_quadrature_points;

  additional_data.mg_level = mg_level;

  // Loop over all boundary conditions to establish if one of them has face
  // terms, if yes, enable them and add appropriate flags in the matrix-free
  // additional data. The flags are accumulated, so that the boundary
  // conditions which need gradients keep them when they are combined with
  // boundary conditions which do not.
  for (auto const &[id, type] : boundary_conditions.type)
    {
      if (type == BoundaryConditions::FluidDynamicsBoundaryType::function_weak)
        {
          this->enable_face_terms = true;
          additional_data.mapping_update_flags_boundary_faces |=
            update_values | update_gradients | update_quadrature_points |
            update_JxW_values | update_normal_vectors;
        }
      else if (type == BoundaryConditions::FluidDynamicsBoundaryType::outlet ||
               type ==
                 BoundaryConditions::FluidDynamicsBoundaryType::pressure ||
               type == BoundaryConditions::FluidDynamicsBoundaryType::
                         neumann_traction)
        {
          this->enable_face_terms = true;
          additional_data.mapping_update_flags_boundary_faces |=
            update_values | update_quadrature_points | update_JxW_values |
            update_normal_vectors;
        }
    }

  matrix_free.reinit(
    mapping, dof_handler, this->constraints, quadrature, additional_data);

  this->fe_degree = dof_handler.get_fe().degree;

  this->forcing_function = forcing_function;

  this->properties_manager = physical_properties_manager;

  const StabilizationType stabilization =
    stabilization_parameters.stabilization;

  if (stabilization ==
        Parameters::Stabilization::NavierStokesStabilization::pspg_supg ||
      stabilization ==
        Parameters::Stabilization::NavierStokesStabilization::gls ||
      stabilization ==
        Parameters::Stabilization::NavierStokesStabilization::rbvms)
    {
      this->stabilization = stabilization;
    }
  else
    throw std::runtime_error(
      "Only SUPG/PSPG, GLS and RBVMS stabilization is supported at the "
      "moment.");

  // The RBVMS stabilization parameters use the constant kinematic viscosity,
  // hence it is only implemented for Newtonian flows.
  AssertThrow(
    stabilization !=
        Parameters::Stabilization::NavierStokesStabilization::rbvms ||
      !(this->properties_manager &&
        this->properties_manager->is_non_newtonian()),
    ExcMessage(
      "The RBVMS stabilization is only supported for Newtonian flows."));

  // The dynamic velocity subscale is a model of the RBVMS fine-scale velocity.
  this->velocity_subscale = stabilization_parameters.velocity_subscale;
  AssertThrow(
    this->velocity_subscale !=
        Parameters::Stabilization::VelocitySubscale::dynamic ||
      stabilization ==
        Parameters::Stabilization::NavierStokesStabilization::rbvms,
    ExcMessage("The dynamic velocity subscale is only available with the rbvms "
               "stabilization."));

  // The history and memory of the dynamic fine-scale velocity are attached to
  // the cells of the matrix-free object, so they are discarded here. Only the
  // operator of the system allocates them again, through
  // initialize_fine_scale_velocity_history(). On the multigrid levels, the
  // tables stay empty and the memory is neglected, which only affects the
  // preconditioner.
  this->fine_scale_velocity_history.clear();
  this->fine_scale_velocity_memory.reinit(0, 0);

  this->simulation_control = simulation_control;

  this->enable_hessians_jacobian = enable_hessians_jacobian;

  this->enable_hessians_residual = enable_hessians_residual;

  this->compute_element_size();

  this->has_solids = (this->properties_manager &&
                      this->properties_manager->get_number_of_solids() > 0);
  if (this->has_solids)
    this->compute_solid_cell_mask();
  else
    this->solid_cell_mask.clear();

  this->compute_forcing_term();

  bool_dof_mask = create_bool_dof_mask(dof_handler.get_fe(), quadrature);

  constrained_indices.clear();
  for (auto i : this->matrix_free.get_constrained_dofs())
    constrained_indices.push_back(i);
  constrained_values.resize(constrained_indices.size());

  if (this->matrix_free.get_mg_level() != numbers::invalid_unsigned_int)
    {
      std::vector<types::global_dof_index> interface_indices;
      IndexSet                             refinement_edge_indices;
      refinement_edge_indices = get_refinement_edges(this->matrix_free);

      interface_indices = refinement_edge_indices.get_index_vector();

      edge_constrained_indices.clear();
      edge_constrained_indices.reserve(interface_indices.size());
      edge_constrained_values.resize(interface_indices.size());
      const IndexSet &locally_owned =
        this->matrix_free.get_dof_handler().locally_owned_mg_dofs(
          this->matrix_free.get_mg_level());

      for (const auto i : interface_indices)
        if (locally_owned.is_element(i))
          edge_constrained_indices.push_back(locally_owned.index_within_set(i));

      this->has_edge_constrained_indices =
        Utilities::MPI::max(edge_constrained_indices.size(),
                            dof_handler.get_mpi_communicator()) > 0;

      if (this->has_edge_constrained_indices)
        {
          edge_constrained_cell.resize(matrix_free.n_cell_batches(), false);

          VectorType temp;
          matrix_free.initialize_dof_vector(temp);

          for (const auto i : edge_constrained_indices)
            temp.local_element(i) = 1.0;

          temp.update_ghost_values();

          FECellIntegrator integrator(matrix_free);

          for (unsigned int cell = 0; cell < matrix_free.n_cell_batches();
               ++cell)
            {
              integrator.reinit(cell);
              integrator.read_dof_values(temp);

              for (unsigned int i = 0; i < integrator.dofs_per_cell; ++i)
                if ((integrator.begin_dof_values()[i] ==
                     VectorizedArray<number>()) == false)
                  {
                    edge_constrained_cell[cell] = true;
                    break;
                  }
            }
        }
    }
}

template <int dim, typename number>
TimeSteppingData
NavierStokesOperatorBase<dim, number>::initialize_time_stepping_data() const
{
  TimeSteppingData data;

  if (time_stepping_is_bdf(this->simulation_control->get_assembly_method()))
    {
      const auto time_steps_vector =
        this->simulation_control->get_time_steps_vector();
      data.dt               = time_steps_vector[0];
      data.bdf_coefficients = &this->simulation_control->get_bdf_coefficients();
      data.is_bdf           = true;
      data.is_sdirk         = false;
      data.is_transient     = true;
      return data;
    }

  else if (time_stepping_is_sdirk(
             this->simulation_control->get_assembly_method()))
    {
      const SDIRKTable table =
        sdirk_table(this->simulation_control->get_assembly_method());
      const SDIRKStageData stage_data(table, 1);
      data.a_ii = stage_data.a_ij[0];

      const auto time_steps_vector =
        this->simulation_control->get_time_steps_vector();
      data.dt           = time_steps_vector[0];
      data.is_sdirk     = true;
      data.is_bdf       = false;
      data.is_transient = true;
      return data;
    }
  else
    {
      // Otherwise, this is not a transient simulation
      data.is_transient = false;
      return data;
    }
}

template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::update_kernel_data() const
{
  this->kernel_time_stepping_data = this->initialize_time_stepping_data();
  this->kernel_kinematic_viscosity =
    this->properties_manager->get_rheology()->get_kinematic_viscosity();
}

template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::compute_solid_cell_mask()
{
  const unsigned int n_cells =
    matrix_free.n_cell_batches() + matrix_free.n_ghost_cell_batches();
  solid_cell_mask.resize(n_cells);

  for (unsigned int cell = 0; cell < n_cells; ++cell)
    {
      // Inactive lanes never contribute to dst, but we set them to 0.0 for
      // safety in case future code reads the mask before submission.
      VectorizedArray<number> mask(0.0);

      for (unsigned int lane = 0;
           lane < matrix_free.n_active_entries_per_cell_batch(cell);
           ++lane)
        {
          mask[lane] =
            (matrix_free.get_cell_iterator(cell, lane)->material_id() == 0) ?
              1.0 :
              0.0;
        }

      solid_cell_mask[cell] = mask;
    }
}

template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::compute_element_size()
{
  const unsigned int n_cells =
    matrix_free.n_cell_batches() + matrix_free.n_ghost_cell_batches();
  element_size.resize(n_cells);

  for (unsigned int cell = 0; cell < n_cells; ++cell)
    {
      for (auto lane = 0u;
           lane < matrix_free.n_active_entries_per_cell_batch(cell);
           lane++)
        {
          const double h_k =
            matrix_free.get_cell_iterator(cell, lane)->measure();

          element_size[cell][lane] = compute_cell_diameter<dim>(h_k, fe_degree);
        }
    }
}

template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::compute_forcing_term()
{
  this->linearization_data_is_current = false;

  if (this->forcing_function)
    {
      const unsigned int n_cells =
        matrix_free.n_cell_batches() + matrix_free.n_ghost_cell_batches();

      FECellIntegrator integrator(matrix_free);

      forcing_terms.reinit(n_cells, integrator.n_q_points);

      for (unsigned int cell = 0; cell < n_cells; ++cell)
        {
          integrator.reinit(cell);
          for (const auto q : integrator.quadrature_point_indices())
            {
              const Point<dim, VectorizedArray<number>> point_batch =
                integrator.quadrature_point(q);
              forcing_terms(cell, q) =
                evaluate_function<dim, number, dim>(*(this->forcing_function),
                                                    point_batch);
            }
        }
    }
}

template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::compute_thermal_buoyancy_term(
  const VectorType      &temperature_solution,
  const DoFHandler<dim> &temperature_dof_handler)
{
  this->linearization_data_is_current = false;

  const auto thermal_expansion_model =
    this->properties_manager->get_thermal_expansion();

  const double reference_temperature =
    this->properties_manager->get_reference_temperature();

  const unsigned int n_cells =
    matrix_free.n_cell_batches() + matrix_free.n_ghost_cell_batches();

  FEValues<dim> fe_values(*(this->matrix_free.get_mapping_info().mapping),
                          temperature_dof_handler.get_fe(),
                          this->matrix_free.get_quadrature(),
                          update_values);

  thermal_buoyancy_term.reinit(n_cells, fe_values.n_quadrature_points);

  std::vector<number> cell_temperature_solution(fe_values.n_quadrature_points);
  std::vector<double> thermal_expansion(fe_values.n_quadrature_points);

  for (unsigned int cell = 0; cell < n_cells; ++cell)
    {
      for (auto lane = 0u;
           lane < matrix_free.n_active_entries_per_cell_batch(cell);
           lane++)
        {
          fe_values.reinit(
            matrix_free.get_cell_iterator(cell, lane)
              ->as_dof_handler_iterator(temperature_dof_handler));

          fe_values.get_function_values(temperature_solution,
                                        cell_temperature_solution);

          thermal_expansion_model->vector_value({}, thermal_expansion);

          for (const auto q : fe_values.quadrature_point_indices())
            {
              // The following term is precomputed: (1 - β (T -Tref))
              const auto scaling =
                1 - thermal_expansion[q] *
                      (cell_temperature_solution[q] - reference_temperature);

              // Store in table the total buoyancy term given as:
              // (1 - β (T -Tref))g where the g has already been precomputed
              // in compute_forcing_term() function.
              for (int c = 0; c < dim; ++c)
                thermal_buoyancy_term[cell][q][c][lane] =
                  forcing_terms[cell][q][c][lane] * scaling;
            }
        }
    }
}


template <int dim, typename number>
types::global_dof_index
NavierStokesOperatorBase<dim, number>::m() const
{
  if (this->matrix_free.get_mg_level() != numbers::invalid_unsigned_int)
    return this->matrix_free.get_dof_handler().n_dofs(
      this->matrix_free.get_mg_level());
  else
    return this->matrix_free.get_dof_handler().n_dofs();
}

template <int dim, typename number>
number
NavierStokesOperatorBase<dim, number>::el(unsigned int, unsigned int) const
{
  Assert(false, ExcNotImplemented());
  return 0;
}

template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::clear()
{
  matrix_free.clear();
}

template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::initialize_dof_vector(
  VectorType &vec) const
{
  matrix_free.initialize_dof_vector(vec);
}

template <int dim, typename number>
const std::shared_ptr<const Utilities::MPI::Partitioner> &
NavierStokesOperatorBase<dim, number>::get_vector_partitioner() const
{
  return matrix_free.get_vector_partitioner();
}

template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::vmult(VectorType       &dst,
                                             const VectorType &src) const
{
  this->timer.enter_subsection("operator::vmult");

  // Gather the time stepping data and the kinematic viscosity, which are the
  // same for all the cells and faces of this application of the operator
  this->update_kernel_data();

  // save values for edge constrained dofs and set them to 0 in src vector
  for (unsigned int i = 0; i < edge_constrained_indices.size(); ++i)
    {
      edge_constrained_values[i] =
        src.local_element(edge_constrained_indices[i]);

      const_cast<LinearAlgebra::distributed::Vector<number> &>(src)
        .local_element(edge_constrained_indices[i]) = 0.;
    }

  // If mortar is enabled, we need to make the ghost values available so that
  // they can be accessed by the mortar operator
  if (this->enable_mortar)
    src.update_ghost_values();

  // Apply the Jacobian to src, which contains the increment (δu,δp). The cell
  // integrals are calculated by do_cell_integral_local() on each cell batch
  // and, if enabled, the boundary face integrals by
  // do_boundary_face_integral_local(). The linearization point (u,p) is not an
  // argument: the terms that depend on it are read from the tables previously
  // filled by evaluate_non_linear_term_and_calculate_tau(). dst is set to zero
  // by the loop.
  if (this->enable_face_terms)
    this->matrix_free.loop(
      &NavierStokesOperatorBase::do_cell_integral_range,
      &NavierStokesOperatorBase::do_internal_face_integral_range,
      &NavierStokesOperatorBase::do_boundary_face_integral_range<false>,
      this,
      dst,
      src,
      true);
  else
    this->matrix_free.cell_loop(
      &NavierStokesOperatorBase::do_cell_integral_range, this, dst, src, true);

  // If enabled, add mortar entries
  if (this->enable_mortar)
    {
      this->timer.enter_subsection("operator::vmult_mortar");
      this->mortar_coupling_operator_mf->vmult_add(dst, src);
      dst.compress(VectorOperation::add);
      src.zero_out_ghost_values();
      this->timer.leave_subsection("operator::vmult_mortar");
    }

  // copy constrained dofs from src to dst (corresponding to diagonal
  // entries with value 1.0)
  for (const auto &constrained_index : constrained_indices)
    dst.local_element(constrained_index) = src.local_element(constrained_index);

  // restoring edge constrained dofs in src and copy the values to dst
  // (corresponding to diagonal entries with value 1.0)
  for (unsigned int i = 0; i < edge_constrained_indices.size(); ++i)
    {
      const_cast<LinearAlgebra::distributed::Vector<number> &>(src)
        .local_element(edge_constrained_indices[i]) =
        edge_constrained_values[i];
      dst.local_element(edge_constrained_indices[i]) =
        edge_constrained_values[i];
    }

  this->timer.leave_subsection("operator::vmult");
}

template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::Tvmult(VectorType       &dst,
                                              const VectorType &src) const
{
  this->vmult(dst, src);
}

template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::vmult_interface_down(
  VectorType       &dst,
  VectorType const &src) const
{
  this->update_kernel_data();

  if (this->enable_face_terms)
    this->matrix_free.loop(
      &NavierStokesOperatorBase::do_cell_integral_range,
      &NavierStokesOperatorBase::do_internal_face_integral_range,
      &NavierStokesOperatorBase::do_boundary_face_integral_range<false>,
      this,
      dst,
      src,
      true);
  else
    this->matrix_free.cell_loop(
      &NavierStokesOperatorBase::do_cell_integral_range, this, dst, src, true);

  // set constrained dofs as the sum of current dst value and src value
  for (const auto i : constrained_indices)
    dst.local_element(i) = src.local_element(i);
}



template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::vmult_interface_up(
  VectorType       &dst,
  VectorType const &src) const
{
  this->timer.enter_subsection("operator::vmult_interface_up");

  this->update_kernel_data();

  if (has_edge_constrained_indices == false)
    {
      dst = number(0.);

      this->timer.leave_subsection("operator::vmult_interface_up");
      return;
    }

  dst = 0.0;

  // make a copy of src vector and set everything to 0 except edge
  // constrained dofs
  VectorType src_cpy;
  src_cpy.reinit(src, /*omit_zeroing_entries=*/false);

  for (const auto i : edge_constrained_indices)
    src_cpy.local_element(i) = src.local_element(i);

  // do loop with copy of src
  if (this->enable_face_terms)
    this->matrix_free.loop(
      &NavierStokesOperatorBase::do_cell_integral_range,
      &NavierStokesOperatorBase::do_internal_face_integral_range,
      &NavierStokesOperatorBase::do_boundary_face_integral_range<false>,
      this,
      dst,
      src_cpy,
      true);
  else
    this->matrix_free.cell_loop(
      &NavierStokesOperatorBase::do_cell_integral_range,
      this,
      dst,
      src_cpy,
      false);

  this->timer.leave_subsection("operator::vmult_interface_up");
}



template <int dim, typename number>
const DynamicSparsityPattern &
NavierStokesOperatorBase<dim, number>::get_sparsity_pattern() const
{
  return dsp;
}



template <int dim, typename number>
const TrilinosWrappers::SparseMatrix &
NavierStokesOperatorBase<dim, number>::get_system_matrix() const
{
  this->timer.enter_subsection("operator::get_system_matrix");

  this->update_kernel_data();

  if (system_matrix.m() == 0 && system_matrix.n() == 0)
    {
      const auto &dof_handler = this->matrix_free.get_dof_handler();

      const unsigned int mg_level = this->matrix_free.get_mg_level();

      IndexSet locally_relevant_dofs;
      IndexSet locally_owned_dofs;

      if (mg_level != numbers::invalid_unsigned_int)
        {
          locally_relevant_dofs =
            DoFTools::extract_locally_relevant_level_dofs(dof_handler,
                                                          mg_level);
          locally_owned_dofs = dof_handler.locally_owned_mg_dofs(mg_level);
        }
      else
        {
          locally_owned_dofs = dof_handler.locally_owned_dofs();
          locally_relevant_dofs =
            DoFTools::extract_locally_relevant_dofs(dof_handler);
        }

      this->dsp.reinit(locally_relevant_dofs.size(),
                       locally_relevant_dofs.size(),
                       locally_relevant_dofs);

      if (mg_level != numbers::invalid_unsigned_int)
        {
          // the following code does the same as
          // MGTools::make_sparsity_pattern() but also
          // considers bool_dof_mask for FE_Q_iso_Q1
          std::vector<types::global_dof_index> dofs_on_this_cell;

          for (const auto &cell : dof_handler.cell_iterators_on_level(mg_level))
            if (cell->is_locally_owned_on_level())
              {
                const unsigned int dofs_per_cell =
                  dof_handler.get_fe().n_dofs_per_cell();
                dofs_on_this_cell.resize(dofs_per_cell);
                cell->get_mg_dof_indices(dofs_on_this_cell);

                constraints.add_entries_local_to_global(dofs_on_this_cell,
                                                        dsp,
                                                        false,
                                                        bool_dof_mask);
              }
        }
      else
        {
          // the following code does the same as
          // DoFTools::make_sparsity_pattern() but also
          // considers bool_dof_mask for FE_Q_iso_Q1
          std::vector<types::global_dof_index> dofs_on_this_cell;

          for (const auto &cell : dof_handler.active_cell_iterators())
            if (cell->is_locally_owned())
              {
                const unsigned int dofs_per_cell =
                  cell->get_fe().n_dofs_per_cell();
                dofs_on_this_cell.resize(dofs_per_cell);
                cell->get_dof_indices(dofs_on_this_cell);

                constraints.add_entries_local_to_global(dofs_on_this_cell,
                                                        dsp,
                                                        false,
                                                        bool_dof_mask);
              }
        }

      // If mortar is enabled, add sparsity pattern entries
      if (this->enable_mortar)
        this->mortar_coupling_operator_mf->add_sparsity_pattern_entries(dsp);

      SparsityTools::distribute_sparsity_pattern(
        dsp,
        locally_owned_dofs,
        dof_handler.get_triangulation().get_mpi_communicator(),
        locally_relevant_dofs);

      system_matrix.reinit(
        locally_owned_dofs,
        locally_owned_dofs,
        dsp,
        dof_handler.get_triangulation().get_mpi_communicator());
    }

  system_matrix = 0.0;

  // the following code does the same as
  // MatrixFreeTools::compute_matrix() but with
  // minor corrections for FE_Q_iso_Q1

  const auto &lexicographic_numbering =
    matrix_free.get_shape_info().lexicographic_numbering;

  unsigned int cell   = numbers::invalid_unsigned_int;
  unsigned int face   = numbers::invalid_unsigned_int;
  unsigned int column = numbers::invalid_unsigned_int;

  std::function<void(FEFaceIntegrator &)> boundary_function;

  if (enable_face_terms)
    {
      boundary_function = [&](auto &integrator) {
        if (face != integrator.get_current_cell_index())
          {
            face   = integrator.get_current_cell_index();
            column = 0;
          }

        this->do_boundary_face_integral_local<false>(integrator);

        // remove spurious entries for FE_Q_iso_Q1
        for (unsigned int i = 0; i < lexicographic_numbering.size(); ++i)
          {
            if (!bool_dof_mask[lexicographic_numbering[i]]
                              [lexicographic_numbering[column]])
              integrator.begin_dof_values()[i] = 0.0;
          }


        column++;
      };
    }

  MatrixFreeTools::
    compute_matrix<dim, -1, 0, dim + 1, number, VectorizedArray<number>>(
      matrix_free,
      constraints,
      system_matrix,
      [&](auto &integrator) {
        if (cell != integrator.get_current_cell_index())
          {
            cell   = integrator.get_current_cell_index();
            column = 0;
          }

        do_cell_integral_local(integrator);

        // remove spurious entries for FE_Q_iso_Q1
        for (unsigned int i = 0; i < lexicographic_numbering.size(); ++i)
          if (!bool_dof_mask[lexicographic_numbering[i]]
                            [lexicographic_numbering[column]])
            integrator.begin_dof_values()[i] = 0.0;

        column++;
      },
      {},
      boundary_function);

  // If mortar is enabled, add system matrix entries
  if (this->enable_mortar)
    {
      this->timer.enter_subsection("operator::get_system_matrix_mortar");
      this->mortar_coupling_operator_mf->add_system_matrix_entries(
        system_matrix);
      system_matrix.compress(VectorOperation::add);
      this->timer.leave_subsection("operator::get_system_matrix_mortar");
    }

  // make sure that diagonal entries related to constrained dofs
  // have a value of 1.0 (note this is consistent to vmult() and
  // compute_inverse_diagonal())
  for (const auto &local_row : constrained_indices)
    {
      const auto global_row =
        get_vector_partitioner()->local_to_global(local_row);
      system_matrix.set(global_row, global_row, 1.0);
    }

  for (const auto &local_row : edge_constrained_indices)
    {
      const auto global_row =
        get_vector_partitioner()->local_to_global(local_row);
      system_matrix.set(global_row, global_row, 1.0);
    }

  system_matrix.compress(VectorOperation::insert);

  this->timer.leave_subsection("operator::get_system_matrix");

  return this->system_matrix;
}

template <int dim, typename number>
const MatrixFree<dim, number> &
NavierStokesOperatorBase<dim, number>::get_system_matrix_free() const
{
  return this->matrix_free;
}

template <int dim, typename number>
const AlignedVector<VectorizedArray<number>> &
NavierStokesOperatorBase<dim, number>::get_element_size() const
{
  return this->element_size;
}

template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::evaluate_prescribed_neumann_traction()
{
  if (enable_face_terms)
    {
      // Change the timer subsection name.
      this->timer.enter_subsection(
        "operator::evaluate_prescribed_neumann_traction");
      const unsigned int n_inner_faces = matrix_free.n_inner_face_batches();
      const unsigned int n_boundary_faces =
        matrix_free.n_boundary_face_batches();

      FEFaceIntegrator face_integrator(matrix_free, true, 0);

      prescribed_neumann_traction.reinit(n_boundary_faces,
                                         face_integrator.n_q_points);

      for (unsigned int face = n_inner_faces;
           face < n_inner_faces + n_boundary_faces;
           ++face)
        {
          face_integrator.reinit(face);

          for (const auto q : face_integrator.quadrature_point_indices())
            {
              if (this->boundary_conditions.type.at(
                    face_integrator.boundary_id()) ==
                  BoundaryConditions::FluidDynamicsBoundaryType::
                    neumann_traction)
                {
                  Point<dim, VectorizedArray<number>> point_batch =
                    face_integrator.quadrature_point(q);

                  /*
                  Neumann traction is of type Tensor<1, dim+1,
                  VectorizedArray<number>> where the first dim components
                  correspond to the traction vector and the last component
                  corresponds to the pressure value at the boundary. The dummy
                  pressure component is needed to properly assemble the traction
                  term as FEFaceIntegrator uses MatrixFree which in turn is
                  based on the DoFHandler which in turn is based on the FE
                  system that has dim velocity components and 1 pressure
                  component.
                  */

                  prescribed_neumann_traction(face - n_inner_faces, q) =
                    evaluate_function<dim, number, dim + 1>(
                      this->boundary_conditions.navier_stokes_functions
                        .at(face_integrator.boundary_id())
                        ->traction_fn,
                      point_batch);
                }
            }
        }
      this->timer.leave_subsection(
        "operator::evaluate_prescribed_neumann_traction");
    }
}

template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::
  evaluate_non_linear_term_and_calculate_tau(const VectorType &newton_step)
{
  this->timer.enter_subsection("operator::evaluate_non_linear_term");

  this->update_kernel_data();

  const unsigned int n_cells          = matrix_free.n_cell_batches();
  const unsigned int n_inner_faces    = matrix_free.n_inner_face_batches();
  const unsigned int n_boundary_faces = matrix_free.n_boundary_face_batches();

  const double kinematic_viscosity =
    this->properties_manager->get_rheology()->get_kinematic_viscosity();

  FECellIntegrator integrator(matrix_free);
  FEFaceIntegrator face_integrator(matrix_free, true, 0);


  // 1. Precompute values on cells:

  const bool is_non_newtonian = this->properties_manager->is_non_newtonian();
  const bool is_gls           = this->stabilization ==
                      Parameters::Stabilization::NavierStokesStabilization::gls;
  const bool is_rbvms =
    this->stabilization ==
    Parameters::Stabilization::NavierStokesStabilization::rbvms;
  const bool store_linearization_point = !this->use_linearization_data;
  const bool store_hessian_diagonal =
    this->enable_hessians_jacobian && store_linearization_point;
  const bool store_hessian =
    this->enable_hessians_jacobian && this->store_previous_hessian;

  // Set appropriate size for tables. Only the tables read by the operator are
  // allocated and filled: they are rewritten at every Newton iteration on
  // every multigrid level, and an unused table costs both memory and memory
  // bandwidth. Operators that use linearization_data read the linearization
  // point, including the advective velocity, from this table only. For the
  // other ones, without mortar, the advective velocity is the velocity of the
  // linearization point, which is read from nonlinear_previous_values.
  const auto reinit_if = [&](auto &table, const bool is_used) {
    if (is_used)
      table.reinit(n_cells, integrator.n_q_points);
    else
      table.clear();
  };

  reinit_if(linearization_data, this->use_linearization_data);
  reinit_if(nonlinear_previous_values, store_linearization_point);
  reinit_if(nonlinear_previous_gradient, store_linearization_point);
  stabilization_parameter.reinit(n_cells, integrator.n_q_points);
  reinit_if(nonlinear_previous_hessian_diagonal, store_hessian_diagonal);
  reinit_if(nonlinear_previous_hessian, store_hessian);
  reinit_if(stabilization_parameter_lsic, is_gls || is_rbvms);
  reinit_if(kinematic_viscosity_vector, is_non_newtonian);
  reinit_if(grad_kinematic_viscosity_shear_rate, is_non_newtonian);
  reinit_if(kinematic_viscosity_gradient, is_non_newtonian);
  reinit_if(previous_shear_rate, is_non_newtonian);
  reinit_if(previous_shear_rate_magnitude, is_non_newtonian);
  reinit_if(nonlinear_previous_advective_values,
            this->enable_mortar && store_linearization_point);

  // Define 1/dt if the simulation is transient
  double sdt = 0.0;

  const bool transient =
    time_stepping_is_bdf(simulation_control->get_assembly_method()) ||
    time_stepping_is_sdirk(simulation_control->get_assembly_method());

  if (transient)
    {
      const auto time_steps_vector =
        this->simulation_control->get_time_steps_vector();
      const double dt = time_steps_vector[0];
      sdt             = 1. / dt;
    }

  // RBVMS-only quantities (Bazilevs et al. 2007). The transient term of tau_M
  // (eq. 64) is 4/dt^2 = 4*sdt^2 (0 for steady). The inverse Jacobian is
  // scaled by 2k (see calculate_rbvms_reference_scaling) and the
  // inverse-estimate constant C_I (see paper text after eq. 70) is
  // rbvms_inverse_estimate_constant.
  const double four_over_dt_squared = 4. * sdt * sdt;
  const double rbvms_reference_scaling =
    calculate_rbvms_reference_scaling(this->fe_degree);

  // Dynamic RBVMS velocity subscale. The steady parameter tau_s is
  // calculate_rbvms_tau without the 4/dt^2 term, the continuity parameter
  // tau_C is built from tau_s, and the momentum parameter is
  // tau_t = (alpha + 1/tau_s)^(-1), where alpha is the coefficient of the
  // current fine-scale velocity in its time derivative (beta_0 for BDF, 0 for
  // steady problems).
  const bool is_dynamic_subscale =
    is_rbvms && this->velocity_subscale ==
                  Parameters::Stabilization::VelocitySubscale::dynamic;
  const double rbvms_transient_term =
    is_dynamic_subscale ? 0. : four_over_dt_squared;
  const double fine_scale_alpha =
    (is_dynamic_subscale &&
     time_stepping_is_bdf(simulation_control->get_assembly_method())) ?
      this->simulation_control->get_bdf_coefficients()[0] :
      0.;

  for (unsigned int cell = 0; cell < n_cells; ++cell)
    {
      integrator.reinit(cell);
      integrator.read_dof_values_plain(newton_step);

      if (this->enable_hessians_jacobian)
        integrator.evaluate(EvaluationFlags::values |
                            EvaluationFlags::gradients |
                            EvaluationFlags::hessians);
      else
        integrator.evaluate(EvaluationFlags::values |
                            EvaluationFlags::gradients);

      // Get previously calculated element size needed for tau
      const auto h = integrator.read_cell_data(this->element_size);

      for (const auto q : integrator.quadrature_point_indices())
        {
          if (store_linearization_point)
            {
              nonlinear_previous_values(cell, q)   = integrator.get_value(q);
              nonlinear_previous_gradient(cell, q) = integrator.get_gradient(q);
            }

          // If mortar is enabled, subtract u_ALE from the advective velocity
          auto advective_value = integrator.get_value(q);
          if (this->enable_mortar)
            {
              advective_value -= this->velocity_ale(cell, q);
              if (store_linearization_point)
                nonlinear_previous_advective_values(cell, q) = advective_value;
            }

          if (store_hessian_diagonal)
            nonlinear_previous_hessian_diagonal(cell, q) =
              integrator.get_hessian_diagonal(q);
          if (store_hessian)
            nonlinear_previous_hessian(cell, q) = integrator.get_hessian(q);

          if (is_rbvms)
            {
              // RBVMS: tau_M and tau_C are the metric-based values of Bazilevs
              // et al. 2007 (eqs. 64-65). The metric tensor G (eq. 66) and
              // vector g (eq. 69) are built from the element inverse Jacobian,
              // so tau accounts for the stretch and shear of the cell. RBVMS is
              // Newtonian-only, so kinematic_viscosity is the constant nu.
              // inverse_jacobian(q) returns J^{-T} (see compute_metric_tensor).
              Tensor<2, dim, VectorizedArray<number>> metric_tensor;
              Tensor<1, dim, VectorizedArray<number>> metric_vector;
              compute_metric_tensor(integrator.inverse_jacobian(q),
                                    rbvms_reference_scaling,
                                    metric_tensor,
                                    metric_vector);

              // Extract the advective velocity components; the tensor also
              // carries the pressure slot (component dim).
              Tensor<1, dim, VectorizedArray<number>> velocity;
              for (int d = 0; d < dim; ++d)
                velocity[d] = advective_value[d];

              VectorizedArray<number> tau_momentum;
              VectorizedArray<number> tau_continuity;
              calculate_rbvms_tau<dim, VectorizedArray<number>>(
                metric_tensor,
                metric_vector,
                velocity,
                VectorizedArray<number>(kinematic_viscosity),
                VectorizedArray<number>(rbvms_transient_term),
                rbvms_inverse_estimate_constant,
                tau_momentum,
                tau_continuity);

              stabilization_parameter(cell, q) =
                is_dynamic_subscale ?
                  calculate_rbvms_dynamic_tau(tau_momentum, fine_scale_alpha) :
                  tau_momentum;
              stabilization_parameter_lsic(cell, q) = tau_continuity;
            }
          else
            {
              // Calculate tau
              VectorizedArray<number> u_mag_squared = 1e-12;
              for (int k = 0; k < dim; ++k)
                u_mag_squared += Utilities::fixed_power<2>(advective_value[k]);

              stabilization_parameter(cell, q) =
                1. / std::sqrt(Utilities::fixed_power<2>(sdt) +
                               4. * u_mag_squared / h / h +
                               9. * Utilities::fixed_power<2>(
                                      4. * kinematic_viscosity / (h * h)));

              if (is_gls)
                stabilization_parameter_lsic(cell, q) =
                  std::sqrt(u_mag_squared) * h * 0.5;
            }
        }

      // Compute the terms of the Jacobian that only depend on the linearization
      // point and store them in linearization_data: ∇u, u_adv, τ and
      // τ((u_adv·∇)u - ν∆u + ∇p - f + ∂t u). This is done after the loop above,
      // which calculates τ.
      if (this->use_linearization_data)
        this->compute_linearization_data(integrator);

      // Compute kinematic viscosity-related entries for non-Newtonian fluids
      // according to the rheological model
      if (is_non_newtonian)
        {
          typename FECellIntegrator::gradient_type shear_rate;
          typename FECellIntegrator::value_type    grad_shear_rate = {};
          VectorizedArray<number>                  shear_rate_magnitude;

          for (const auto q : integrator.quadrature_point_indices())
            {
              typename FECellIntegrator::gradient_type gradient =
                integrator.get_gradient(q);

              typename FECellIntegrator::hessian_type hessian =
                integrator.get_hessian(q);

              // Calculate shear rate
              for (int i = 0; i < dim; ++i)
                {
                  for (int j = 0; j < dim; ++j)
                    {
                      shear_rate[i][j] = gradient[i][j] + gradient[j][i];
                    }
                }

              // Store shear rate in the previous_shear_rate
              this->previous_shear_rate[cell][q] = shear_rate;

              // Calculate shear rate magnitude
              shear_rate_magnitude = shear_rate * shear_rate;

              shear_rate_magnitude = std::max(sqrt(0.5 * shear_rate_magnitude),
                                              VectorizedArray<number>(1e-12));

              // Store shear rate magnitude in the previous_shear_rate
              this->previous_shear_rate_magnitude[cell][q] =
                shear_rate_magnitude;

              // Compute gradient of shear rate
              // ∂d gamma_dot = 1/(2*gamma_dot)*(∂iuj + ∂jui) * ∂d(∂iuj +
              // ∂jui)
              for (int d = 0; d < dim; ++d)
                {
                  grad_shear_rate[d] = 0.;
                  for (int i = 0; i < dim; ++i)
                    {
                      for (int k = 0; k < dim; ++k)
                        {
                          grad_shear_rate[d] +=
                            VectorizedArray<number>(0.5) *
                            (gradient[i][k] + gradient[k][i]) *
                            (hessian[i][d][k] + hessian[k][d][i]) /
                            shear_rate_magnitude;
                        }
                    }
                }

              // Store the shear rate magnitude in the appropriate data
              // structure needed for the set field vector function

              VectorizedArray<number> viscosity;
              VectorizedArray<number> grad_viscosity_shear_rate;

              for (unsigned int v = 0; v < VectorizedArray<number>::size(); ++v)
                {
                  // Get information from physical properties class
                  std::map<field, double> fields;
                  fields[field::shear_rate] = shear_rate_magnitude[v];

                  viscosity[v] =
                    this->properties_manager->get_rheology()->value(fields);

                  grad_viscosity_shear_rate[v] =
                    this->properties_manager->get_rheology()->jacobian(
                      fields, field::shear_rate);
                }

              grad_kinematic_viscosity_shear_rate(cell, q) =
                grad_viscosity_shear_rate;

              kinematic_viscosity_gradient(cell, q) =
                grad_shear_rate * grad_viscosity_shear_rate;

              kinematic_viscosity_vector(cell, q) = viscosity;

              // Recalculate stabilization parameter using kinematic
              // viscosity vector
              VectorizedArray<number> u_mag_squared = 1e-12;
              for (int k = 0; k < dim; ++k)
                u_mag_squared +=
                  Utilities::fixed_power<2>(integrator.get_value(q)[k]);

              stabilization_parameter(cell, q) =
                1. /
                std::sqrt(
                  Utilities::fixed_power<2>(sdt) + 4. * u_mag_squared / h / h +
                  9. * Utilities::fixed_power<2>(4. * viscosity / (h * h)));
            }
        }
    }

  this->linearization_data_is_current = true;

  // 2. Precompute values on faces if required

  if (enable_face_terms)
    {
      effective_beta_face.reinit(n_boundary_faces);
      face_target_velocity.reinit(n_boundary_faces, face_integrator.n_q_points);
      face_target_pressure.reinit(n_boundary_faces, face_integrator.n_q_points);

      face_nonlinear_previous_values.reinit(n_boundary_faces,
                                            face_integrator.n_q_points);

      // Boundary faces are padded after the internal faces
      // Consequently, we need to offset the indices to avoid storing too
      // much information regarding the boundary faces (e.g. too large
      // vectors)
      for (unsigned int face = n_inner_faces;
           face < n_inner_faces + n_boundary_faces;
           ++face)
        {
          face_integrator.reinit(face);

          // Check if the boundary condition is a weak Dirichlet boundary
          // condition or an outlet boundary condition, otherwise, no terms
          // need to be precomputed for faces
          if (boundary_condition_requires_face_assembly(
                this->boundary_conditions.type.at(
                  face_integrator.boundary_id())) == false)
            continue;

          // We need to read the values for the outlet boundary condition
          if (this->boundary_conditions.type.at(
                face_integrator.boundary_id()) ==
              BoundaryConditions::FluidDynamicsBoundaryType::outlet)
            {
              face_integrator.read_dof_values_plain(newton_step);
              face_integrator.evaluate(
                EvaluationFlags::EvaluationFlags::values);
            }

          for (const auto q : face_integrator.quadrature_point_indices())
            {
              if (this->boundary_conditions.type.at(
                    face_integrator.boundary_id()) ==
                  BoundaryConditions::FluidDynamicsBoundaryType::function_weak)
                {
                  Point<dim, VectorizedArray<number>> point_batch =
                    face_integrator.quadrature_point(q);

                  Tensor<1, dim, VectorizedArray<number>> target_velocity_value;

                  target_velocity_value[0] = evaluate_function<dim, number>(
                    boundary_conditions.navier_stokes_functions
                      .at(face_integrator.boundary_id())
                      ->u,
                    point_batch);

                  target_velocity_value[1] = evaluate_function<dim, number>(
                    boundary_conditions.navier_stokes_functions
                      .at(face_integrator.boundary_id())
                      ->v,
                    point_batch);

                  if constexpr (dim == 3)
                    target_velocity_value[2] = evaluate_function<dim, number>(
                      boundary_conditions.navier_stokes_functions
                        .at(face_integrator.boundary_id())
                        ->w,
                      point_batch);

                  face_target_velocity(face - n_inner_faces, q) =
                    target_velocity_value;
                }
              else if (this->boundary_conditions.type.at(
                         face_integrator.boundary_id()) ==
                       BoundaryConditions::FluidDynamicsBoundaryType::outlet)
                {
                  face_nonlinear_previous_values[face - n_inner_faces][q] =
                    face_integrator.get_value(q);
                }

              else if (this->boundary_conditions.type.at(
                         face_integrator.boundary_id()) ==
                       BoundaryConditions::FluidDynamicsBoundaryType::pressure)
                {
                  // Gather the quadrature points
                  Point<dim, VectorizedArray<number>> point_batch =
                    face_integrator.quadrature_point(q);

                  // Evaluate the face target pressure
                  face_target_pressure(face - n_inner_faces, q) =
                    evaluate_function<dim, number>(
                      boundary_conditions.navier_stokes_functions
                        .at(face_integrator.boundary_id())
                        ->p,
                      point_batch);
                }
            }

          // Calculate the element size and use it to calculate the penalty
          // parameter with the beta factor given in the parameter file
          VectorizedArray<number> cell_size = 1.0;

          const auto [cell_it, _] = matrix_free.get_face_iterator(face, 0);

          cell_size = compute_cell_diameter<dim>(cell_it->measure(), fe_degree);

          const double beta =
            this->boundary_conditions.beta.at(face_integrator.boundary_id());

          effective_beta_face(face - n_inner_faces) =
            beta / std::pow(cell_size, static_cast<number>(fe_degree + 1));
        }
    }

  this->timer.leave_subsection("operator::evaluate_non_linear_term");
}

template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::
  evaluate_time_derivative_previous_solutions(
    const VectorType &time_derivative_previous_solutions)
{
  this->linearization_data_is_current = false;

  this->timer.enter_subsection(
    "operator::evaluate_time_derivative_previous_solutions");

  const unsigned int n_cells = matrix_free.n_cell_batches();
  FECellIntegrator   integrator(matrix_free);

  time_derivatives_previous_solutions.reinit(n_cells, integrator.n_q_points);

  for (unsigned int cell = 0; cell < n_cells; ++cell)
    {
      integrator.reinit(cell);
      integrator.read_dof_values_plain(time_derivative_previous_solutions);
      integrator.evaluate(EvaluationFlags::values);
      for (const auto q : integrator.quadrature_point_indices())
        time_derivatives_previous_solutions(cell, q) += integrator.get_value(q);
    }

  this->timer.leave_subsection(
    "operator::evaluate_time_derivative_previous_solutions");
}

template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::initialize_fine_scale_velocity_history(
  const Parameters::SimulationControl::TimeSteppingMethod time_stepping_method)
{
  this->fine_scale_velocity_history.clear();
  this->fine_scale_velocity_memory.reinit(0, 0);

  // Only a transient simulation with the dynamic velocity subscale needs the
  // history. In a steady simulation, the memory would always be zero.
  const unsigned int n_previous =
    number_of_previous_solutions(time_stepping_method);
  if (this->velocity_subscale !=
        Parameters::Stabilization::VelocitySubscale::dynamic ||
      n_previous == 0)
    return;

  // The fine-scale velocity starts from zero, which is the default value of
  // the table entries.
  const FECellIntegrator integrator(this->matrix_free);
  const unsigned int     n_cells = this->matrix_free.n_cell_batches();
  this->fine_scale_velocity_history.resize(n_previous);
  for (auto &history : this->fine_scale_velocity_history)
    history.reinit(n_cells, integrator.n_q_points);
  this->fine_scale_velocity_memory.reinit(n_cells, integrator.n_q_points);
}

template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::evaluate_fine_scale_velocity_memory()
{
  // The memory only exists if initialize_fine_scale_velocity_history()
  // allocated it. The number of history entries does not depend on the
  // locally owned cells, so every rank takes the same branch.
  if (fine_scale_velocity_history.empty())
    return;

  this->linearization_data_is_current = false;

  this->timer.enter_subsection("operator::evaluate_fine_scale_velocity_memory");

  const auto method = simulation_control->get_assembly_method();
  AssertThrow(time_stepping_is_bdf(method),
              ExcMessage("The dynamic velocity subscale is only implemented "
                         "for BDF time-stepping schemes."));

  // m' = sum_{j>=1} beta_j u'_{n+1-j}, with fine_scale_velocity_history[p]
  // holding u'_{n-p}, mirroring calculate_time_derivative_previous_solutions.
  const Vector<double> &bdf_coefs  = simulation_control->get_bdf_coefficients();
  const unsigned int    n_previous = number_of_previous_solutions(method);
  AssertThrow(n_previous <= fine_scale_velocity_history.size(),
              ExcMessage(
                "The time-stepping method uses " + std::to_string(n_previous) +
                " previous solutions, but the history of the dynamic RBVMS "
                "fine-scale velocity only stores " +
                std::to_string(fine_scale_velocity_history.size()) +
                ". Call initialize_fine_scale_velocity_history() with the "
                "time-stepping method of the simulation."));

  const unsigned int n_cells    = fine_scale_velocity_memory.size(0);
  const unsigned int n_q_points = fine_scale_velocity_memory.size(1);

  for (unsigned int cell = 0; cell < n_cells; ++cell)
    for (unsigned int q = 0; q < n_q_points; ++q)
      {
        Tensor<1, dim, VectorizedArray<number>> memory;
        for (unsigned int p = 0; p < n_previous; ++p)
          memory += VectorizedArray<number>(bdf_coefs[p + 1]) *
                    fine_scale_velocity_history[p](cell, q);
        fine_scale_velocity_memory(cell, q) = memory;
      }

  this->timer.leave_subsection("operator::evaluate_fine_scale_velocity_memory");
}

template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::update_fine_scale_velocity_history(
  const VectorType &solution)
{
  // The history only exists if initialize_fine_scale_velocity_history()
  // allocated it.
  if (fine_scale_velocity_history.empty())
    return;

  this->timer.enter_subsection("operator::update_fine_scale_velocity_history");

  const auto method = simulation_control->get_assembly_method();
  AssertThrow(time_stepping_is_bdf(method),
              ExcMessage("The dynamic velocity subscale is only implemented "
                         "for BDF time-stepping schemes."));
  // The time derivatives of the previous solutions are part of the strong
  // residual, so they must have been evaluated for this time step. The size of
  // their table depends on the locally owned cells, so the check is reduced
  // over the ranks to fail on all of them at once.
  const bool time_derivatives_are_missing =
    this->time_derivatives_previous_solutions.size(0) !=
    this->matrix_free.n_cell_batches();
  AssertThrow(!Utilities::MPI::logical_or(time_derivatives_are_missing,
                                          solution.get_mpi_communicator()),
              ExcMessage("The history of the dynamic RBVMS fine-scale velocity "
                         "was updated before the time derivatives of the "
                         "previous solutions were evaluated. Call "
                         "evaluate_time_derivative_previous_solutions() at "
                         "the beginning of every BDF time step."));

  const double beta_0 = simulation_control->get_bdf_coefficients()[0];

  const double kinematic_viscosity =
    this->properties_manager->get_rheology()->get_kinematic_viscosity();

  // Same reference scaling as in evaluate_non_linear_term_and_calculate_tau.
  const double rbvms_reference_scaling =
    calculate_rbvms_reference_scaling(this->fe_degree);

  // Shift the history by one entry (e.g. [2] <- [1] <- [0] for BDF3), so that
  // entry 0 can receive the fine-scale velocity of the time step that just
  // converged. The oldest entry is overwritten below.
  std::rotate(fine_scale_velocity_history.begin(),
              fine_scale_velocity_history.end() - 1,
              fine_scale_velocity_history.end());
  auto &new_fine_scale_velocity = fine_scale_velocity_history[0];

  // Evaluate the converged solution with the same flags as the residual, so
  // that u' is computed from the same strong residual as in the last residual
  // evaluation of the time step.
  const EvaluationFlags::EvaluationFlags evaluation_flags =
    this->enable_hessians_residual ?
      (EvaluationFlags::values | EvaluationFlags::gradients |
       EvaluationFlags::hessians) :
      (EvaluationFlags::values | EvaluationFlags::gradients);

  FECellIntegrator   integrator(matrix_free);
  const unsigned int n_cells = matrix_free.n_cell_batches();

  for (unsigned int cell = 0; cell < n_cells; ++cell)
    {
      integrator.reinit(cell);
      integrator.read_dof_values_plain(solution);
      integrator.evaluate(evaluation_flags);

      for (const auto q : integrator.quadrature_point_indices())
        {
          // Source term, as in the residual cell integral.
          Tensor<1, dim, VectorizedArray<number>> source_value;
          if (!this->thermal_buoyancy_term.empty())
            source_value = this->thermal_buoyancy_term(cell, q);
          else if (this->forcing_function)
            source_value = this->forcing_terms(cell, q);
          source_value += this->beta_force;

          const auto value    = integrator.get_value(q);
          const auto gradient = integrator.get_gradient(q);
          typename FECellIntegrator::gradient_type hessian_diagonal;
          if (this->enable_hessians_residual)
            hessian_diagonal = integrator.get_hessian_diagonal(q);

          // Coriolis and centrifugal accelerations moved to the source term, as
          // in the residual cell integral.
          if (this->rotating_frame_type ==
              Parameters::VelocitySource::RotatingFrameType::srf)
            source_value -=
              rotating_frame_acceleration(this->angular_velocity,
                                          value,
                                          integrator.quadrature_point(q));

          // Advecting velocity at the converged solution.
          Tensor<1, dim, VectorizedArray<number>> advective_velocity;
          for (int d = 0; d < dim; ++d)
            advective_velocity[d] = value[d];
          if (this->enable_mortar)
            for (int d = 0; d < dim; ++d)
              advective_velocity[d] -= this->velocity_ale(cell, q)[d];

          const auto &previous_time_derivatives =
            this->time_derivatives_previous_solutions(cell, q);

          // Strong momentum residual r_M (eq. 62) at the converged solution.
          Tensor<1, dim, VectorizedArray<number>> r_m;
          for (int i = 0; i < dim; ++i)
            {
              r_m[i] = gradient[dim][i] - source_value[i];
              for (int l = 0; l < dim; ++l)
                r_m[i] += gradient[i][l] * advective_velocity[l];
              if (this->enable_hessians_residual)
                for (int l = 0; l < dim; ++l)
                  r_m[i] += -kinematic_viscosity * hessian_diagonal[i][l];
              r_m[i] += beta_0 * value[i] + previous_time_derivatives[i];
            }

          // Stabilization parameter tau_t at the converged solution.
          Tensor<2, dim, VectorizedArray<number>> metric_tensor;
          Tensor<1, dim, VectorizedArray<number>> metric_vector;
          compute_metric_tensor(integrator.inverse_jacobian(q),
                                rbvms_reference_scaling,
                                metric_tensor,
                                metric_vector);
          VectorizedArray<number> tau_static;
          VectorizedArray<number> tau_continuity;
          calculate_rbvms_tau<dim, VectorizedArray<number>>(
            metric_tensor,
            metric_vector,
            advective_velocity,
            VectorizedArray<number>(kinematic_viscosity),
            VectorizedArray<number>(0.),
            rbvms_inverse_estimate_constant,
            tau_static,
            tau_continuity);
          const VectorizedArray<number> tau =
            calculate_rbvms_dynamic_tau(tau_static, beta_0);

          // u'_{n+1} = -tau_t (r_M + m')
          new_fine_scale_velocity(cell, q) =
            -tau * (r_m + fine_scale_velocity_memory(cell, q));
        }
    }

  this->timer.leave_subsection("operator::update_fine_scale_velocity_history");
}

template <int dim, typename number>
unsigned int
NavierStokesOperatorBase<dim, number>::
  n_fine_scale_velocity_history_values_per_cell() const
{
  if (this->fine_scale_velocity_history.empty())
    return 0;

  // The number of quadrature points is taken from the integrator, since the
  // tables are empty on a process that owns no cell.
  const FECellIntegrator integrator(this->matrix_free);
  return static_cast<unsigned int>(this->fine_scale_velocity_history.size()) *
         integrator.n_q_points * dim;
}

template <int dim, typename number>
std::vector<std::vector<double>>
NavierStokesOperatorBase<dim,
                         number>::get_fine_scale_velocity_history_cell_data()
  const
{
  const unsigned int n_values = n_fine_scale_velocity_history_values_per_cell();
  const unsigned int n_active_cells =
    this->matrix_free.get_dof_handler().get_triangulation().n_active_cells();
  std::vector<std::vector<double>> cell_data(n_active_cells);
  if (n_values == 0)
    return cell_data;

  const FECellIntegrator integrator(this->matrix_free);
  const unsigned int     n_q_points = integrator.n_q_points;

  for (unsigned int cell = 0; cell < this->matrix_free.n_cell_batches(); ++cell)
    for (unsigned int lane = 0;
         lane < this->matrix_free.n_active_entries_per_cell_batch(cell);
         ++lane)
      {
        const unsigned int active_cell_index =
          this->matrix_free.get_cell_iterator(cell, lane)->active_cell_index();

        // Values ordered by history entry, quadrature point and component.
        std::vector<double> &values = cell_data[active_cell_index];
        values.reserve(n_values);
        for (const auto &history : this->fine_scale_velocity_history)
          for (unsigned int q = 0; q < n_q_points; ++q)
            for (int d = 0; d < dim; ++d)
              values.emplace_back(
                static_cast<double>(history(cell, q)[d][lane]));
      }

  return cell_data;
}

template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::
  set_fine_scale_velocity_history_from_cell_data(
    const std::vector<std::vector<double>> &cell_data)
{
  const unsigned int n_values = n_fine_scale_velocity_history_values_per_cell();
  const unsigned int n_active_cells =
    this->matrix_free.get_dof_handler().get_triangulation().n_active_cells();
  AssertThrow(cell_data.size() == n_active_cells,
              ExcMessage(
                "The cell-wise data of the history of the dynamic RBVMS "
                "fine-scale velocity holds " +
                std::to_string(cell_data.size()) +
                " cells, but the triangulation has " +
                std::to_string(n_active_cells) + " active cells."));

  const FECellIntegrator integrator(this->matrix_free);
  const unsigned int     n_q_points = integrator.n_q_points;

  for (unsigned int cell = 0; cell < this->matrix_free.n_cell_batches(); ++cell)
    for (unsigned int lane = 0;
         lane < this->matrix_free.n_active_entries_per_cell_batch(cell);
         ++lane)
      {
        const unsigned int active_cell_index =
          this->matrix_free.get_cell_iterator(cell, lane)->active_cell_index();

        // Values ordered by history entry, quadrature point and component, as
        // in get_fine_scale_velocity_history_cell_data().
        const std::vector<double> &values = cell_data[active_cell_index];
        AssertDimension(values.size(), n_values);
        unsigned int value = 0;
        for (auto &history : this->fine_scale_velocity_history)
          for (unsigned int q = 0; q < n_q_points; ++q)
            for (int d = 0; d < dim; ++d)
              history(cell, q)[d][lane] = static_cast<number>(values[value++]);
      }
}

template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::evaluate_velocity_ale(
  const Mapping<dim> &mapping,
  const Point<dim>    center_of_rotation,
  const unsigned int  rotation_axis_direction,
  const std::shared_ptr<Functions::ParsedFunction<dim>> &rotor_angular_velocity)
{
  this->linearization_data_is_current = false;

  this->timer.enter_subsection("operator::evaluate_velocity_ale");

  const unsigned int n_cells =
    matrix_free.n_cell_batches() + matrix_free.n_ghost_cell_batches();

  FECellIntegrator integrator(matrix_free);
  matrix_free.update_mapping(mapping);

  // 1. Precompute values on cells:

  // Set appropriate size for tables
  velocity_ale.reinit(n_cells, integrator.n_q_points);

  // Get updated rotor angular velocity
  rotor_angular_velocity->set_time(
    this->simulation_control->get_current_time());
  const double rotor_angular_velocity_value =
    rotor_angular_velocity->value(Point<dim>());

  for (unsigned int cell = 0; cell < n_cells; ++cell)
    {
      integrator.reinit(cell);
      for (auto lane = 0u;
           lane < matrix_free.n_active_entries_per_cell_batch(cell);
           lane++)
        {
          // Apply prescribed rotor angular velocity only at rotor cells
          // (material_id = 1)
          double omega = 0.0;
          if (matrix_free.get_cell_iterator(cell, lane)->material_id() == 1)
            omega = rotor_angular_velocity_value;

          // The mortar implementation is not defined for more than two
          // materials. Throw when running debug mode as a security measure to
          // prevent this case
          Assert(
            matrix_free.get_cell_iterator(cell, lane)->material_id() < 2,
            ExcMessage(
              "The material id in a cell was identified as equal or greater than 2, however the mortar implementation is not defined for more than two materials."));

          // Compute linear velocity at quadrature points
          for (const auto q : integrator.quadrature_point_indices())
            {
              // Store point coordinates in tensor format
              Tensor<1, dim> p;
              for (int i = 0; i < dim; i++)
                p[i] = integrator.quadrature_point(q)[i][lane] -
                       center_of_rotation[i];

              // Compute terms of u_ale
              const auto product = LetheGridTools::angular_to_linear_velocity(
                omega, p, rotation_axis_direction);

              for (int i = 0; i < dim; i++)
                this->velocity_ale[cell][q][i][lane] = product[i];
            }
        }
    }

  this->timer.leave_subsection("operator::evaluate_velocity_ale");
}

template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::update_beta_force(
  const Tensor<1, dim> &beta_force)
{
  this->linearization_data_is_current = false;

  for (unsigned int v = 0; v < VectorizedArray<number>::size(); ++v)
    {
      for (int d = 0; d < dim; ++d)
        this->beta_force[d][v] = beta_force[d];
    }
}

template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::evaluate_residual(VectorType       &dst,
                                                         const VectorType &src)
{
  this->timer.enter_subsection("operator::evaluate_residual");

  this->update_kernel_data();

  if (enable_face_terms)
    this->matrix_free.loop(
      &NavierStokesOperatorBase::local_evaluate_residual,
      &NavierStokesOperatorBase::do_internal_face_integral_range,
      &NavierStokesOperatorBase::do_boundary_face_integral_range<true>,
      this,
      dst,
      src,
      true);
  else
    this->matrix_free.cell_loop(
      &NavierStokesOperatorBase::local_evaluate_residual, this, dst, src, true);

  this->timer.leave_subsection("operator::evaluate_residual");
}

template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::compute_inverse_diagonal(
  VectorType &diagonal) const
{
  this->timer.enter_subsection("operator::compute_inverse_diagonal");

  this->update_kernel_data();

  std::function<void(FEFaceIntegrator &)> boundary_function;

  if ((enable_face_terms))
    boundary_function = [&](auto &integrator) {
      this->do_boundary_face_integral_local<false>(integrator);
    };

  matrix_free.initialize_dof_vector(diagonal);
  MatrixFreeTools::
    compute_diagonal<dim, -1, 0, dim + 1, number, VectorizedArray<number>>(
      matrix_free,
      diagonal,
      [&](auto &integrator) { this->do_cell_integral_local(integrator); },
      {},
      boundary_function);

  // If mortar is enabled, add diagonal entries
  if (this->enable_mortar)
    {
      this->timer.enter_subsection("operator::compute_inverse_diagonal_mortar");
      this->mortar_coupling_operator_mf->add_diagonal_entries(diagonal);
      this->timer.leave_subsection("operator::compute_inverse_diagonal_mortar");
    }

  for (const auto &i : edge_constrained_indices)
    diagonal.local_element(i) = 0.0;

  for (auto &i : diagonal)
    i = (std::abs(i) > 1.0e-10) ? (1.0 / i) : 1.0;

  this->timer.leave_subsection("operator::compute_inverse_diagonal");
}

template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::do_cell_integral_range(
  const MatrixFree<dim, number>               &matrix_free,
  VectorType                                  &dst,
  const VectorType                            &src,
  const std::pair<unsigned int, unsigned int> &range) const
{
  FECellIntegrator integrator(matrix_free, range);

  for (unsigned int cell = range.first; cell < range.second; ++cell)
    {
      integrator.reinit(cell);

      // Gather the DoF values of the increment (δu,δp) on the cell batch
      integrator.read_dof_values(src);

      // Apply the Jacobian to the increment on the cell batch
      do_cell_integral_local(integrator);

      // Add the result to the global vector
      integrator.distribute_local_to_global(dst);
    }
}

template <int dim, typename number>
void
NavierStokesOperatorBase<dim, number>::do_internal_face_integral_range(
  const MatrixFree<dim, number>               &matrix_free,
  VectorType                                  &dst,
  const VectorType                            &src,
  const std::pair<unsigned int, unsigned int> &range) const
{
  (void)matrix_free;
  (void)dst;
  (void)src;
  (void)range;

  // nothing to do
}

template <int dim, typename number>
template <bool assemble_residual>
void
NavierStokesOperatorBase<dim, number>::do_boundary_face_integral_range(
  const MatrixFree<dim, number>               &matrix_free,
  VectorType                                  &dst,
  const VectorType                            &src,
  const std::pair<unsigned int, unsigned int> &range) const
{
  FEFaceIntegrator phi(matrix_free, true, 0);

  for (auto cell = range.first; cell < range.second; ++cell)
    {
      phi.reinit(cell);

      if (assemble_residual)
        phi.read_dof_values_plain(src);
      else
        phi.read_dof_values(src);

      do_boundary_face_integral_local<assemble_residual>(phi);

      phi.distribute_local_to_global(dst);
    }
}


// Assembles face terms of boundary conditions for both the Jacobian matrix
// and the residual. There are two types implemented:
// 1. Weak Dirichlet boundary conditions using Nitsche's symmetric
// penalty method. It adds the following term:
// (v,β·(u-u_target)) - ν(v,∇δu·n) - ν(∇v·n,(u-u_target))
// 2. Outlet boundary conditions using the directional do-nothing method.
// It adds the following term: -(v,β(u·n)_·u) where (u·n)_=min(0,u·n)
// 3. Neumann traction boundary conditions adding the term
// \f$(\mathrm{traction\_fn},\, \mathbf{v})\f$ on the RHS.
template <int dim, typename number>
template <bool assemble_residual>
void
NavierStokesOperatorBase<dim, number>::do_boundary_face_integral_local(
  FEFaceIntegrator &integrator) const
{
  if (!enable_face_terms)
    return;

  // If the boundary condition is not in our list of boundary
  // conditions or the boundary condition that is set in the list is
  // not a boundary condition that requires face asssembly (for example
  // pressure, weak dirichlet, outlet or neumann traction), there is nothing
  // to do, so we set the values to zero and return
  if (boundary_condition_requires_face_assembly(
        this->boundary_conditions.type.at(integrator.boundary_id())) == false)
    {
      const VectorizedArray<number> zero = 0.0;

      for (unsigned int i = 0; i < integrator.dofs_per_cell; ++i)
        integrator.begin_dof_values()[i] = zero;
      return;
    }

  const auto         face       = integrator.get_current_cell_index();
  const unsigned int face_index = face - matrix_free.n_inner_face_batches();

  const double kinematic_viscosity = this->kernel_kinematic_viscosity;

  const auto penalty_parameter = this->effective_beta_face[face_index];

  if (this->boundary_conditions.type.at(integrator.boundary_id()) ==
      BoundaryConditions::FluidDynamicsBoundaryType::function_weak)
    {
      integrator.evaluate(EvaluationFlags::EvaluationFlags::values |
                          EvaluationFlags::EvaluationFlags::gradients);

      for (const auto q : integrator.quadrature_point_indices())
        {
          typename FEFaceIntegrator::value_type    value_result    = {};
          typename FEFaceIntegrator::gradient_type gradient_result = {};

          const auto normal_vector = integrator.normal_vector(q);

          auto       value    = integrator.get_value(q);
          const auto gradient = integrator.get_gradient(q);


          // If we are assembling the residual, subtract the target velocity
          // from the velocity value.
          if constexpr (assemble_residual)
            for (int d = 0; d < dim; ++d)
              value[d] -= this->face_target_velocity[face_index][q][d];

          for (int d = 0; d < dim; ++d)
            {
              // Assemble (v,beta (u-u_target)) for the main penalization
              value_result[d] += penalty_parameter * value[d];

              // Assemble ν(v,∇δu·n)
              for (int i = 0; i < dim; ++i)
                value_result[d] -=
                  kinematic_viscosity * gradient[d][i] * normal_vector[i];
              // Assemble ν(∇v·n,(u-u_target))
              for (int i = 0; i < dim; ++i)
                gradient_result[d][i] -=
                  kinematic_viscosity * value[d] * normal_vector[i];
            }
          integrator.submit_value(value_result, q);
          integrator.submit_gradient(gradient_result, q);
        }

      integrator.integrate(EvaluationFlags::EvaluationFlags::values |
                           EvaluationFlags::EvaluationFlags::gradients);
    }
  // This part assembles the prescribed Neumann traction boundary condition  (σ
  // . n , v)  = (traction_fn, v) only on the RHS (residual) since it does not
  // depend on the solution
  else if (this->boundary_conditions.type.at(integrator.boundary_id()) ==
           BoundaryConditions::FluidDynamicsBoundaryType::neumann_traction)
    {
      integrator.evaluate(EvaluationFlags::values);
      {
        for (const auto q : integrator.quadrature_point_indices())
          {
            typename FEFaceIntegrator::value_type value_result = {};
            for (int d = 0; d < dim; ++d)
              {
                // Because we have enabled submission of the value for the
                // faces, a value must be provided even when the operator is
                // assembled. When the RHS is being assembled, we provide the
                // value of the traction, and when the operator is assembled, we
                // provide a zero value.
                if constexpr (assemble_residual)
                  // The matrix free solver assembles the residual and not - the
                  // residual, so a minus sign here is necessary.
                  value_result[d] =
                    -this->prescribed_neumann_traction(face_index, q)[d];
                else
                  value_result[d] = 0;
              }
            integrator.submit_value(value_result, q);
          }

        integrator.integrate(EvaluationFlags::EvaluationFlags::values);
      }
    }

  else if (this->boundary_conditions.type.at(integrator.boundary_id()) ==
           BoundaryConditions::FluidDynamicsBoundaryType::outlet)
    {
      integrator.evaluate(EvaluationFlags::values);

      for (const auto q : integrator.quadrature_point_indices())
        {
          typename FEFaceIntegrator::value_type value_result = {};

          const auto normal_vector = integrator.normal_vector(q);

          auto value = integrator.get_value(q);

          Tensor<1, dim, VectorizedArray<number>> velocity;
          if constexpr (assemble_residual)
            {
              for (int d = 0; d < dim; ++d)
                velocity[d] = value[d];
            }
          else
            {
              // Only use the previous velocity values for the Jacobian. Like
              // the other face tables, this table only holds the boundary
              // faces, which come after the inner faces.
              for (int d = 0; d < dim; ++d)
                velocity[d] = face_nonlinear_previous_values[face_index][q][d];
            }

          // (u·n)_=min(0,u·n)
          VectorizedArray<number> normal_outflux = velocity * normal_vector;

          normal_outflux =
            std::min(VectorizedArray<number>(0.0), normal_outflux);

          // -(v,β(u·n)_·u)
          for (int d = 0; d < dim; ++d)
            value_result[d] -= penalty_parameter * normal_outflux * value[d];

          integrator.submit_value(value_result, q);
        }

      integrator.integrate(EvaluationFlags::EvaluationFlags::values);
    }

  else if (this->boundary_conditions.type.at(integrator.boundary_id()) ==
           BoundaryConditions::FluidDynamicsBoundaryType::pressure)
    {
      integrator.evaluate(EvaluationFlags::EvaluationFlags::values);

      for (const auto q : integrator.quadrature_point_indices())
        {
          typename FEFaceIntegrator::value_type value_result = {};

          const auto normal_vector = integrator.normal_vector(q);

          for (int d = 0; d < dim; ++d)
            {
              // We are assembling the residual, so we need to impose the
              // target pressure as the normal traction -p n. The matrix free
              // solver assembles the residual and not - the residual, so we
              // assemble (v, p n).
              if constexpr (assemble_residual)
                value_result[d] =
                  this->face_target_pressure[face_index][q] * normal_vector[d];
              // The prescribed traction does not depend on the solution, so
              // it does not contribute to the Jacobian. A zero value is
              // still submitted so that the integrator returns zero.
              else
                value_result[d] = 0;
            }
          integrator.submit_value(value_result, q);
        }

      integrator.integrate(EvaluationFlags::EvaluationFlags::values);
    }
}


template <int dim, typename number>
IndexSet
NavierStokesOperatorBase<dim, number>::get_refinement_edges(
  const MatrixFree<dim, number> &matrix_free)
{
  const unsigned int level = matrix_free.get_mg_level();

  std::vector<IndexSet> refinement_edge_indices;
  refinement_edge_indices.clear();
  const unsigned int nlevels =
    matrix_free.get_dof_handler().get_triangulation().n_global_levels();
  refinement_edge_indices.resize(nlevels);
  for (unsigned int l = 0; l < nlevels; l++)
    refinement_edge_indices[l] =
      IndexSet(matrix_free.get_dof_handler().n_dofs(l));

  MGTools::extract_inner_interface_dofs(matrix_free.get_dof_handler(),
                                        refinement_edge_indices);
  return refinement_edge_indices[level];
}

template class NavierStokesOperatorBase<2, double>;
template class NavierStokesOperatorBase<3, double>;
template class NavierStokesOperatorBase<2, float>;
template class NavierStokesOperatorBase<3, float>;

template <int dim, typename number>
NavierStokesStabilizedOperator<dim, number>::NavierStokesStabilizedOperator()
{
  this->use_linearization_data = true;
}

/**
 * This function calculates the terms of the Jacobian that only depend on the
 * linearization point (u,p), and not on the increment (δu,δp), and stores them
 * in linearization_data. With i,k < dim, the entries calculated at each
 * quadrature point are:
 *
 * - linearization_data[i][k] = ∇u (derivative of the component i of u along k),
 *   which appears in (δu·∇)u;
 * - linearization_data[i][dim] = τ((u_adv·∇)u - ν∆u + ∇p - f + ∂t u), which is
 *   τ times the component i of the strong residual of the linearization point,
 *   and multiplies (δu·∇)v in the SUPG Jacobian Part 2;
 * - linearization_data[dim][k] = u_adv, which appears in (u_adv·∇)δu and in
 *   (u_adv·∇)v;
 * - linearization_data[dim][dim] = τ, which multiplies the PSPG, SUPG and GLS
 *   Jacobians.
 *
 * With the RBVMS stabilization, linearization_data[i][dim] = -u', with u' the
 * fine-scale velocity. It includes the memory m' of the dynamic velocity
 * subscale: u' = -τ((u_adv·∇)u - ν∆u + ∇p - f + ∂t u + m').
 *
 * They are the same for all the applications of the Jacobian until the next
 * linearization. This is why they are calculated here, once per linearization,
 * and only read in do_cell_integral_local(). See this function for the complete
 * Jacobian and for the definitions of u_adv and f.
 */
template <int dim, typename number>
void
NavierStokesStabilizedOperator<dim, number>::compute_linearization_data(
  const FECellIntegrator &integrator)
{
  const unsigned int cell = integrator.get_current_cell_index();

  // Time stepping data information structure, gathered by update_kernel_data().
  const TimeSteppingData &time_stepping_data = this->kernel_time_stepping_data;
  const bool              transient          = time_stepping_data.is_transient;

  // Coefficient multiplying the present solution in the discrete time
  // derivative: the first BDF coefficient or 1/(dt a_ii) for SDIRK methods.
  double time_derivative_coefficient = 0.;
  if (time_stepping_data.is_bdf)
    time_derivative_coefficient = (*time_stepping_data.bdf_coefficients)[0];
  else if (time_stepping_data.is_sdirk)
    time_derivative_coefficient =
      1.0 / (time_stepping_data.dt * time_stepping_data.a_ii);

  const double kinematic_viscosity = this->kernel_kinematic_viscosity;

  // The memory of the dynamic RBVMS fine-scale velocity is only stored by the
  // operator of the system of a transient simulation with the dynamic
  // velocity subscale. On the multigrid levels, it is neglected, which only
  // affects the preconditioner.
  const bool has_fine_scale_memory = !this->fine_scale_velocity_memory.empty();

  for (const auto q : integrator.quadrature_point_indices())
    {
      // Gather the values and gradients of the linearization point (u,p)
      const auto value    = integrator.get_value(q);
      const auto gradient = integrator.get_gradient(q);

      // Get stabilization parameter τ, previously calculated by
      // evaluate_non_linear_term_and_calculate_tau()
      const auto tau = this->stabilization_parameter(cell, q);

      // Gather the diagonal of the hessians of the linearization point, used to
      // calculate ∆u. It is zero when the hessians are disabled.
      typename FECellIntegrator::gradient_type hessian_diagonal;
      if (this->enable_hessians_jacobian)
        hessian_diagonal = integrator.get_hessian_diagonal(q);

      // Compute the source term f at the linearization point

      // Evaluate source term function if enabled
      Tensor<1, dim, VectorizedArray<number>> source_value;
      if (!this->thermal_buoyancy_term.empty())
        source_value = this->thermal_buoyancy_term(cell, q);
      else if (this->forcing_function)
        source_value = this->forcing_terms(cell, q);

      // Add to source term the dynamic flow control force (zero if not
      // enabled)
      source_value += this->beta_force;

      // Coriolis and centrifugal accelerations at the linearization point,
      // moved to the source term
      if (this->rotating_frame_type ==
          Parameters::VelocitySource::RotatingFrameType::srf)
        source_value -=
          rotating_frame_acceleration(this->angular_velocity,
                                      value,
                                      integrator.quadrature_point(q));

      // Table entry of this quadrature point, filled below
      auto &linearization_data = this->linearization_data(cell, q);

      // Compute the advective velocity u_adv and store it in
      // linearization_data[dim][k]:
      // u_adv = u - u_ALE with mortar, u_adv = u otherwise
      for (int k = 0; k < dim; ++k)
        linearization_data[dim][k] =
          this->enable_mortar ? value[k] - this->velocity_ale(cell, q)[k] :
                                value[k];

      // Store τ in linearization_data[dim][dim]
      linearization_data[dim][dim] = tau;

      // Compute the strong residual of the linearization point, multiply it by
      // τ and store it, one component of the momentum equation at a time
      for (int i = 0; i < dim; ++i)
        {
          // Will contain the strong residual of the linearization point:
          // (u_adv·∇)u - ν∆u + ∇p - f + ∂t u
          // It is initialized with ∇p - f
          VectorizedArray<number> strong_residual =
            gradient[dim][i] - source_value[i];
          for (int k = 0; k < dim; ++k)
            {
              // Store ∇u in linearization_data[i][k]
              linearization_data[i][k] = gradient[i][k];

              // Add (u_adv·∇)u - ν∆u to the strong residual, where u_adv is
              // linearization_data[dim][k], calculated above
              strong_residual += gradient[i][k] * linearization_data[dim][k] -
                                 kinematic_viscosity * hessian_diagonal[i][k];
            }

          // Add ∂t u to the strong residual
          if (transient)
            strong_residual +=
              time_derivative_coefficient * value[i] +
              this->time_derivatives_previous_solutions(cell, q)[i];

          // Add the memory m' of the dynamic RBVMS fine-scale velocity, so that
          // linearization_data[i][dim] contains -u' = τ(r_M + m')
          if (has_fine_scale_memory)
            strong_residual += this->fine_scale_velocity_memory(cell, q)[i];

          // Compute τ((u_adv·∇)u - ν∆u + ∇p - f + ∂t u) and store it in
          // linearization_data[i][dim]
          linearization_data[i][dim] = tau * strong_residual;
        }
    }
}

/**
 * The expressions calculated in this cell integral are:
 * (q,∇·δu) + (v,∂t δu) + (v,(u_adv·∇)δu) + (v,(δu·∇)u) - (∇·v,δp) +
 * ν(∇v,∇δu) (Weak form Jacobian), plus three additional terms in the case of
 * SUPG-PSPG stabilization:
 * \+ (∂t δu +(u_adv·∇)δu + (δu·∇)u + ∇δp - ν∆δu)τ·∇q (PSPG Jacobian)
 * \+ (∂t δu +(u_adv·∇)δu + (δu·∇)u + ∇δp - ν∆δu)τu_adv·∇v (SUPG Jacobian Part
 * 1)
 * \+ (∂t u +(u_adv·∇)u + ∇p - ν∆u - f )τδu·∇v (SUPG Jacobian Part 2),
 * plus two additional terms in the case of full gls stabilization:
 * \+ (∂t δu +(u_adv·∇)δu + (δu·∇)u + ∇δp - ν∆δu)τ(−ν∆v) (GLS Jacobian)
 * \+ (∇·δu)τ'(∇·v) (LSIC Jacobian).
 * In the case of RBVMS stabilization (Bazilevs et al. 2007, eq. 72), all the
 * stabilization terms are written in terms of the fine-scale velocity
 * u' = -τ_M r_M, with the metric-based τ_M frozen at the linearization point so
 * that δu' = -τ_M δr_M. The PSPG and SUPG Jacobians become -(∇q, δu') and
 * -((u_adv·∇)v, δu') - ((δu·∇)v, u'), the LSIC term is added with the
 * metric-based τ_C, and the linearizations of the cross-stress term
 * -(∇v, u ⊗ u') and of the Reynolds-stress term -(∇v, u' ⊗ u') are added.
 * The advective velocity u_adv is the same as the velocity u unless an ALE
 * simulation is performed. In this case, u_adv = u - u_ALE.
 * With a single rotating frame, f contains -(2ω×u + ω×(ω×r)) and 2ω×δu is
 * added wherever (δu·∇)u appears.
 *
 * The terms that only depend on the linearization point (u,p) are not
 * calculated here. They are read from linearization_data, in which they are
 * previously stored at the function compute_linearization_data(). For i,k<dim:
 *
 * - linearization_data[i][k] = ∇u, used in (δu·∇)u, hence in the weak form and
 *   in the PSPG, SUPG Part 1 and GLS Jacobians;
 * - linearization_data[i][dim] = τ(∂t u +(u_adv·∇)u + ∇p - ν∆u - f), used in
 *   the SUPG Jacobian Part 2;
 * - linearization_data[dim][k] = u_adv, used in (u_adv·∇)δu, hence in the same
 *   terms as ∇u, and in (u_adv·∇)v in the SUPG Jacobian Part 1;
 * - linearization_data[dim][dim] = τ, used in the PSPG, SUPG Part 1 and GLS
 *   Jacobians.
 *
 * With the RBVMS stabilization, linearization_data[i][dim] = -u', used in the
 * SUPG Part 2, cross-stress and Reynolds-stress Jacobians.
 *
 * The only other quantity of the linearization point is τ', used in the LSIC
 * Jacobian and read from stabilization_parameter_lsic. All the terms that
 * contain the increment (δu,δp) are calculated here, at every application of
 * the Jacobian.
 */
template <int dim, typename number>
void
NavierStokesStabilizedOperator<dim, number>::do_cell_integral_local(
  FECellIntegrator &integrator) const
{
  // Evaluate the increment (δu,δp) at the quadrature points
  if (this->enable_hessians_jacobian)
    integrator.evaluate(EvaluationFlags::values | EvaluationFlags::gradients |
                        EvaluationFlags::hessians);
  else
    integrator.evaluate(EvaluationFlags::values | EvaluationFlags::gradients);

  // linearization_data contains the source terms and the time derivatives,
  // hence it must be recalculated after each of their updates
  Assert(
    this->linearization_data_is_current,
    ExcMessage(
      "evaluate_non_linear_term_and_calculate_tau() must be called after the source terms and the time derivatives are updated."));

  const unsigned int cell = integrator.get_current_cell_index();

  // Solid-cell mask (1.0 for fluid lanes, 0.0 for solid lanes). Suppresses
  // contributions from solid cells, mirroring the matrix-based behavior
  // where solid cells are skipped during assembly.
  VectorizedArray<number> cell_mask(1.0);
  if (this->has_solids)
    {
      AssertIndexRange(cell, this->solid_cell_mask.size());
      cell_mask = this->solid_cell_mask[cell];
    }

  // Time stepping data information structure, gathered once per operator
  // application by update_kernel_data().
  const TimeSteppingData &time_stepping_data = this->kernel_time_stepping_data;

  const bool transient = time_stepping_data.is_transient;

  // Coefficient multiplying the present solution in the discrete time
  // derivative: the first BDF coefficient or 1/(dt a_ii) for SDIRK methods.
  double time_derivative_coefficient = 0.;
  if (time_stepping_data.is_bdf)
    time_derivative_coefficient = (*time_stepping_data.bdf_coefficients)[0];
  else if (time_stepping_data.is_sdirk)
    time_derivative_coefficient =
      1.0 / (time_stepping_data.dt * time_stepping_data.a_ii);

  const double kinematic_viscosity = this->kernel_kinematic_viscosity;

  const bool is_gls = this->stabilization ==
                      Parameters::Stabilization::NavierStokesStabilization::gls;

  const bool is_srf = this->rotating_frame_type ==
                      Parameters::VelocitySource::RotatingFrameType::srf;

  // The hessians of the trial function are evaluated whenever they are
  // enabled, since the laplacian of the velocity appears in the PSPG and SUPG
  // terms. The hessians of the test functions only appear in the GLS term,
  // which is the only term that fills hessian_result.
  const bool integrate_hessians = this->enable_hessians_jacobian && is_gls;

  const bool is_rbvms =
    this->stabilization ==
    Parameters::Stabilization::NavierStokesStabilization::rbvms;

  for (const auto q : integrator.quadrature_point_indices())
    {
      // Gather the value/gradient of the increment (δu,δp)
      typename FECellIntegrator::value_type    value = integrator.get_value(q);
      typename FECellIntegrator::gradient_type gradient =
        integrator.get_gradient(q);
      typename FECellIntegrator::gradient_type hessian_diagonal;

      if (this->enable_hessians_jacobian)
        hessian_diagonal = integrator.get_hessian_diagonal(q);

      // Result value/gradient we will use
      typename FECellIntegrator::value_type    value_result;
      typename FECellIntegrator::gradient_type gradient_result;
      typename FECellIntegrator::hessian_type  hessian_result;

      // Gather the terms that only depend on the linearization point (u,p),
      // calculated by compute_linearization_data(). For i,k < dim, they are:
      //
      // linearization_data[i][k]     = ∇u
      // linearization_data[i][dim]   = τ((u_adv·∇)u - ν∆u + ∇p - f + ∂t u)
      //                                (-u' with RBVMS)
      // linearization_data[dim][k]   = u_adv
      // linearization_data[dim][dim] = τ
      const auto &linearization_data = this->linearization_data(cell, q);

      // Advective velocity u_adv, in the components k < dim. The last component
      // is τ and is not used through this variable.
      const auto previous_advective_values = linearization_data[dim];

      // Stabilization parameter τ
      const auto tau = linearization_data[dim][dim];

      // The SUPG, PSPG and GLS terms share the strong form of the momentum
      // equation, which is computed once per quadrature point. The laplacian
      // term is zero when the hessians are disabled.

      // Will contain the strong residual linearized around the previous Newton
      // iterate and applied to the increment (δu, δp):
      // (u_adv·∇)δu + (δu·∇)u - ν∆δu + ∇δp + ∂t δu
      // (+ 2ω×δu with a single rotating frame)
      Tensor<1, dim, VectorizedArray<number>> linearized_strong_residual;

      // Weak form Jacobian
      for (int i = 0; i < dim; ++i)
        {
          // Will contain (u_adv·∇)δu + (δu·∇)u
          VectorizedArray<number> linearized_advection = 0.;
          // Will contain ∆δu
          VectorizedArray<number> laplacian = 0.;
          for (int k = 0; k < dim; ++k)
            {
              // (u_adv·∇)δu + (δu·∇)u, with:
              // u_adv = previous_advective_values = linearization_data[dim][k]
              // ∇u    = linearization_data[i][k]
              linearized_advection +=
                gradient[i][k] * previous_advective_values[k] +
                linearization_data[i][k] * value[k];
              // ∆δu
              laplacian += hessian_diagonal[i][k];
            }

          // (u_adv·∇)δu + (δu·∇)u - ν∆δu + ∇δp, where linearized_advection
          // contains (u_adv·∇)δu + (δu·∇)u
          linearized_strong_residual[i] = linearized_advection -
                                          kinematic_viscosity * laplacian +
                                          gradient[dim][i];

          // +(v,(u_adv·∇)δu + (δu·∇)u), where linearized_advection contains
          // (u_adv·∇)δu + (δu·∇)u
          value_result[i] = linearized_advection;

          if (transient)
            {
              // +(v,∂t δu)
              value_result[i] += time_derivative_coefficient * value[i];
              // +∂t δu
              linearized_strong_residual[i] +=
                time_derivative_coefficient * value[i];
            }

          // ν(∇v,∇δu)
          gradient_result[i] = kinematic_viscosity * gradient[i];
          // -(∇·v,δp)
          gradient_result[i][i] += -value[dim];
          // +(q,∇·δu)
          value_result[dim] += gradient[i][i];
        }

      if (is_srf)
        {
          // Linearization of the Coriolis acceleration. It is added to:
          // the weak form, +(v,2ω×δu)
          // the linearized strong residual, +2ω×δu, hence to the PSPG, SUPG
          // Part 1 and GLS Jacobians below.
          // The accelerations at the linearization point are not needed here:
          // they are in the term f of linearization_data[i][dim].
          const auto coriolis =
            2. *
            angular_velocity_cross_product<dim>(this->angular_velocity, value);
          for (int i = 0; i < dim; ++i)
            {
              value_result[i] += coriolis[i];
              linearized_strong_residual[i] += coriolis[i];
            }
        }

      // RBVMS fine-scale velocity at the linearization point, u'_lin, and its
      // increment δu' (only used for RBVMS).
      Tensor<1, dim, VectorizedArray<number>> fine_scale_velocity;
      Tensor<1, dim, VectorizedArray<number>> delta_fine_scale_velocity;

      if (is_rbvms)
        {
          // RBVMS (Bazilevs et al. 2007, eq. 72), linearized with the
          // stabilization parameter frozen at the linearization point. The
          // fine-scale velocity u' = -τ r_M is then affine in the strong
          // momentum residual r_M (eq. 62), so δu' = -τ δr_M, where δr_M is
          // linearized_strong_residual.
          // u'_lin only depends on the linearization point: it is not
          // calculated here, but read from linearization_data[i][dim], which
          // contains -u'_lin, including the memory m' of the dynamic subscale.
          for (int i = 0; i < dim; ++i)
            fine_scale_velocity[i] = -linearization_data[i][dim];
          delta_fine_scale_velocity = -tau * linearized_strong_residual;

          // PSPG Jacobian -(∇q, δu')
          gradient_result[dim] = -delta_fine_scale_velocity;

          // SUPG Jacobian
          for (int i = 0; i < dim; ++i)
            for (int k = 0; k < dim; ++k)
              {
                // Part 1
                // -((u_adv·∇)v, δu')
                // Part 2
                // -((δu·∇)v, u'_lin)
                gradient_result[i][k] -=
                  delta_fine_scale_velocity[i] * previous_advective_values[k] +
                  fine_scale_velocity[i] * value[k];
              }
        }
      else
        {
          // PSPG Jacobian
          // ((u_adv·∇)δu + (δu·∇)u - ν∆δu + ∇δp + ∂t δu)·τ∇q, where
          // linearized_strong_residual contains the term in parentheses
          gradient_result[dim] = tau * linearized_strong_residual;

          // SUPG Jacobian
          for (int i = 0; i < dim; ++i)
            {
              // τ((u_adv·∇)δu + (δu·∇)u - ν∆δu + ∇δp + ∂t δu)
              // It depends on the increment: it is calculated here, at every
              // application of the Jacobian
              const VectorizedArray<number> tau_linearized_strong_residual =
                tau * linearized_strong_residual[i];
              // τ((u_adv·∇)u - ν∆u + ∇p - f + ∂t u)
              // It only depends on the linearization point: it is not
              // calculated here, but read from linearization_data[i][dim],
              // which includes τ
              const VectorizedArray<number> tau_previous_strong_residual =
                linearization_data[i][dim];
              for (int k = 0; k < dim; ++k)
                {
                  // Part 1
                  // +((u_adv·∇)δu + (δu·∇)u - ν∆δu + ∇δp + ∂t δu)τ(u_adv·∇)v,
                  // where u_adv is previous_advective_values[k]
                  // Part 2
                  // +((u_adv·∇)u - ν∆u + ∇p - f + ∂t u)τ(δu·∇)v,
                  // where δu is value[k]
                  gradient_result[i][k] +=
                    tau_linearized_strong_residual *
                      previous_advective_values[k] +
                    tau_previous_strong_residual * value[k];
                }
            }
        }

      // GLS Jacobian
      // +((u_adv·∇)δu + (δu·∇)u - ν∆δu + ∇δp + ∂t δu)τ(−ν∆v), where
      // linearized_strong_residual contains the first term in parentheses
      if (is_gls && this->enable_hessians_jacobian)
        for (int i = 0; i < dim; ++i)
          {
            const VectorizedArray<number> gls_term =
              tau * -kinematic_viscosity * linearized_strong_residual[i];
            for (int k = 0; k < dim; ++k)
              hessian_result[i][k][k] = gls_term;
          }

      // LSIC / grad-div Jacobian (∇·δu)τ_C(∇·v), present for GLS and RBVMS
      // (Bazilevs et al. 2007, eq. 72).
      if (is_gls || is_rbvms)
        {
          // Get LSIC stabilization parameter τ'. It is not stored in
          // linearization_data, since it is only needed with GLS and RBVMS.
          const auto tau_lsic = this->stabilization_parameter_lsic[cell][q];

          VectorizedArray<number> divergence = 0.;
          for (int k = 0; k < dim; ++k)
            divergence += gradient[k][k];
          for (int i = 0; i < dim; ++i)
            gradient_result[i][i] += tau_lsic * divergence;
        }

      // RBVMS cross-stress and Reynolds-stress Jacobian (Bazilevs et al. 2007,
      // eq. 72): linearization of -(∇v, u ⊗ u') - (∇v, u' ⊗ u') with the
      // fine-scale velocity u'_lin and its increment δu' computed above with
      // the SUPG/PSPG Jacobian.
      if (is_rbvms)
        {
          // Physical velocity at the linearization point and trial increment.
          // Only the SUPG weight uses the velocity relative to the mesh. With
          // mortar, linearization_data contains u_adv = u - u_ALE, so u_ALE is
          // added back.
          Tensor<1, dim, VectorizedArray<number>> velocity;
          Tensor<1, dim, VectorizedArray<number>> delta_velocity;
          for (int d = 0; d < dim; ++d)
            {
              velocity[d]       = previous_advective_values[d];
              delta_velocity[d] = value[d];
            }
          if (this->enable_mortar)
            for (int d = 0; d < dim; ++d)
              velocity[d] += this->velocity_ale(cell, q)[d];

          const auto fine_scale = rbvms_fine_scale_terms_linearization<dim>(
            velocity,
            delta_velocity,
            fine_scale_velocity,
            delta_fine_scale_velocity);
          for (int i = 0; i < dim; ++i)
            for (int j = 0; j < dim; ++j)
              gradient_result[i][j] += fine_scale[i][j];
        }

      if (this->has_solids)
        {
          gradient_result = gradient_result * cell_mask;
          value_result    = value_result * cell_mask;
          if (integrate_hessians)
            hessian_result = hessian_result * cell_mask;
        }

      integrator.submit_gradient(gradient_result, q);
      integrator.submit_value(value_result, q);

      if (integrate_hessians)
        integrator.submit_hessian(hessian_result, q);
    }

  if (integrate_hessians)
    integrator.integrate(EvaluationFlags::values | EvaluationFlags::gradients |
                         EvaluationFlags::hessians);
  else
    integrator.integrate(EvaluationFlags::values | EvaluationFlags::gradients);
}

/**
 * The expressions calculated in this cell integral are:
 * (q, ∇·u) + (v,∂t u) + (v,(u_adv·∇)u) - (∇·v,p) + ν(∇v,∇u) - (v,f) (Weak
 * form), plus two additional terms in the case of SUPG-PSPG stabilization:
 * \+ (∂t u +(u_adv·∇)u + ∇p - ν∆u - f)τ∇·q (PSPG term)
 * \+ (∂t u +(u_adv·∇)u + ∇p - ν∆u - f)τu_adv·∇v (SUPG term),
 * plus two additional terms in the case of full gls stabilization:
 * \+ (∂t u +(u_adv·∇)u + ∇p - ν∆u - f)τ(−ν∆v) (GLS term)
 * \+ (∇·u)τ'(∇·v) (LSIC term).
 * In the case of RBVMS stabilization (Bazilevs et al. 2007, eq. 72), all the
 * stabilization terms are written in terms of the fine-scale velocity
 * u' = -τ_M r_M, with the metric-based τ_M and r_M the strong momentum residual
 * (eq. 62). The PSPG and SUPG terms become -(∇q, u') and -((u_adv·∇)v, u'),
 * the LSIC term is added with the metric-based τ_C, and two further fine-scale
 * terms are added: the cross-stress term -(∇v, u ⊗ u') and the
 * Reynolds-stress term -(∇v, u' ⊗ u').
 * The advective velocity u_adv is the same as the velocity u unless an ALE
 * simulation is performed. In this case, u_adv = u - u_ALE, and u_ALE is
 * previously subtracted from u_adv at the function
 * compute_linearization_data().
 * With a single rotating frame, f contains -(2ω×u + ω×(ω×r)).
 */
template <int dim, typename number>
void
NavierStokesStabilizedOperator<dim, number>::local_evaluate_residual(
  const MatrixFree<dim, number>               &matrix_free,
  VectorType                                  &dst,
  const VectorType                            &src,
  const std::pair<unsigned int, unsigned int> &range) const
{
  FECellIntegrator integrator(matrix_free);

  const double kinematic_viscosity = this->kernel_kinematic_viscosity;

  const bool is_gls = this->stabilization ==
                      Parameters::Stabilization::NavierStokesStabilization::gls;

  const bool is_srf = this->rotating_frame_type ==
                      Parameters::VelocitySource::RotatingFrameType::srf;

  // The hessians of the solution are evaluated whenever they are enabled,
  // since the laplacian of the velocity appears in the PSPG and SUPG terms. The
  // hessians of the test functions only appear in the GLS term, which is the
  // only term that fills hessian_result.
  const bool integrate_hessians = this->enable_hessians_residual && is_gls;

  // Time stepping data information structure, gathered once per operator
  // application by update_kernel_data().
  const TimeSteppingData &time_stepping_data = this->kernel_time_stepping_data;
  const bool              transient          = time_stepping_data.is_transient;

  // Coefficient multiplying the present solution in the discrete time
  // derivative: the first BDF coefficient or 1/(dt a_ii) for SDIRK methods.
  double time_derivative_coefficient = 0.;
  if (time_stepping_data.is_bdf)
    time_derivative_coefficient = (*time_stepping_data.bdf_coefficients)[0];
  else if (time_stepping_data.is_sdirk)
    time_derivative_coefficient =
      1.0 / (time_stepping_data.dt * time_stepping_data.a_ii);

  const bool is_rbvms =
    this->stabilization ==
    Parameters::Stabilization::NavierStokesStabilization::rbvms;

  // The memory of the dynamic RBVMS fine-scale velocity is only stored by the
  // operator of the system of a transient simulation with the dynamic
  // velocity subscale.
  const bool has_fine_scale_memory = !this->fine_scale_velocity_memory.empty();

  for (unsigned int cell = range.first; cell < range.second; ++cell)
    {
      integrator.reinit(cell);
      integrator.read_dof_values_plain(src);

      if (this->enable_hessians_residual)
        integrator.evaluate(EvaluationFlags::values |
                            EvaluationFlags::gradients |
                            EvaluationFlags::hessians);
      else
        integrator.evaluate(EvaluationFlags::values |
                            EvaluationFlags::gradients);

      // Solid-cell mask (1.0 for fluid lanes, 0.0 for solid lanes).
      VectorizedArray<number> cell_mask(1.0);
      if (this->has_solids)
        {
          AssertIndexRange(cell, this->solid_cell_mask.size());
          cell_mask = this->solid_cell_mask[cell];
        }


      for (const auto q : integrator.quadrature_point_indices())
        {
          Tensor<1, dim, VectorizedArray<number>> source_value;

          // Evaluate source term function if enabled
          if (!this->thermal_buoyancy_term.empty())
            source_value = this->thermal_buoyancy_term(cell, q);
          else if (this->forcing_function)
            source_value = this->forcing_terms(cell, q);

          // Add to source term the dynamic flow control force (zero if not
          // enabled)
          source_value += this->beta_force;

          // Gather the original value/gradient
          typename FECellIntegrator::value_type value = integrator.get_value(q);
          typename FECellIntegrator::gradient_type gradient =
            integrator.get_gradient(q);
          typename FECellIntegrator::gradient_type hessian_diagonal;

          // Advective velocity u_adv, stored in linearization_data[dim][k] with
          // k < dim. This is the only term of linearization_data used in the
          // residual: the strong residual is calculated below from src.
          const auto advective_value = this->linearization_data(cell, q)[dim];

          // Coriolis and centrifugal accelerations moved to the source term
          if (is_srf)
            source_value -=
              rotating_frame_acceleration(this->angular_velocity,
                                          value,
                                          integrator.quadrature_point(q));

          if (this->enable_hessians_residual)
            hessian_diagonal = integrator.get_hessian_diagonal(q);

          // Time derivatives of previous solutions
          Tensor<1, dim + 1, VectorizedArray<number>> previous_time_derivatives;
          if (transient)
            previous_time_derivatives =
              this->time_derivatives_previous_solutions(cell, q);

          // Get stabilization parameter
          const auto tau = this->stabilization_parameter[cell][q];

          // Result value/gradient we will use
          typename FECellIntegrator::value_type    value_result;
          typename FECellIntegrator::gradient_type gradient_result;
          typename FECellIntegrator::hessian_type  hessian_result;

          // The SUPG, PSPG and GLS terms share the strong residual of the
          // momentum equation, which is computed once per quadrature point.
          // The laplacian term is zero when the hessians are disabled.

          // Will contain the strong residual of the momentum equation:
          // (u_adv·∇)u - ν∆u + ∇p - f + ∂t u
          Tensor<1, dim, VectorizedArray<number>> strong_residual;

          // Weak form
          for (int i = 0; i < dim; ++i)
            {
              // Will contain (u_adv·∇)u
              VectorizedArray<number> advection = 0.;
              // Will contain ∆u
              VectorizedArray<number> laplacian = 0.;
              for (int k = 0; k < dim; ++k)
                {
                  // (u_adv·∇)u
                  advection += gradient[i][k] * advective_value[k];
                  // ∆u
                  laplacian += hessian_diagonal[i][k];
                }

              // +(v,(u_adv·∇)u - f)
              value_result[i] = advection - source_value[i];

              // (u_adv·∇)u - ν∆u + ∇p - f
              strong_residual[i] = advection - kinematic_viscosity * laplacian +
                                   gradient[dim][i] - source_value[i];

              if (transient)
                {
                  // Will contain ∂t u
                  const VectorizedArray<number> time_derivative =
                    time_derivative_coefficient * value[i] +
                    previous_time_derivatives[i];
                  // +(v,∂t u)
                  value_result[i] += time_derivative;
                  // +∂t u
                  strong_residual[i] += time_derivative;
                }

              // ν(∇v,∇u)
              gradient_result[i] = kinematic_viscosity * gradient[i];
              // -(∇·v,p)
              gradient_result[i][i] += -value[dim];
              // +(q,∇·u)
              value_result[dim] += gradient[i][i];
            }

          // RBVMS fine-scale velocity u' (only used for RBVMS).
          Tensor<1, dim, VectorizedArray<number>> fine_scale_velocity;

          if (is_rbvms)
            {
              // RBVMS (Bazilevs et al. 2007, eq. 72). The strong momentum
              // residual r_M (eq. 62) is strong_residual; the advecting
              // velocity is the frozen advective_value, as in the Galerkin
              // convective term. All the RBVMS terms are written in terms of
              // the fine-scale velocity. Quasi-static: u' = -τ r_M. Dynamic:
              // u' = -τ_t (r_M + m'), where the memory m' gathers the previous
              // fine-scale velocities (only stored by the operator of the
              // system).
              if (has_fine_scale_memory)
                fine_scale_velocity =
                  -tau *
                  (strong_residual + this->fine_scale_velocity_memory(cell, q));
              else
                fine_scale_velocity = -tau * strong_residual;

              // PSPG term -(∇q, u')
              gradient_result[dim] = -fine_scale_velocity;

              // SUPG term -((u_adv·∇)v, u')
              for (int i = 0; i < dim; ++i)
                for (int k = 0; k < dim; ++k)
                  gradient_result[i][k] -=
                    fine_scale_velocity[i] * advective_value[k];
            }
          else
            {
              // PSPG term
              // ((u_adv·∇)u - ν∆u + ∇p - f + ∂t u)·τ∇q
              gradient_result[dim] = tau * strong_residual;

              // SUPG term
              // ((u_adv·∇)u - ν∆u + ∇p - f + ∂t u)τ(u_adv·∇)v
              for (int i = 0; i < dim; ++i)
                {
                  const VectorizedArray<number> tau_strong_residual =
                    tau * strong_residual[i];
                  for (int k = 0; k < dim; ++k)
                    gradient_result[i][k] +=
                      tau_strong_residual * advective_value[k];
                }
            }

          // GLS term
          // ((u_adv·∇)u - ν∆u + ∇p - f + ∂t u)τ(−ν∆v)
          if (is_gls && this->enable_hessians_residual)
            for (int i = 0; i < dim; ++i)
              {
                const VectorizedArray<number> gls_term =
                  tau * -kinematic_viscosity * strong_residual[i];
                for (int k = 0; k < dim; ++k)
                  hessian_result[i][k][k] = gls_term;
              }

          // LSIC / grad-div term (∇·u)τ_C(∇·v), present for GLS and for RBVMS
          // (Bazilevs et al. 2007, eq. 72, continuity term with r_C = ∇·u).
          if (is_gls || is_rbvms)
            {
              const auto tau_lsic = this->stabilization_parameter_lsic[cell][q];

              VectorizedArray<number> divergence = 0.;
              for (int k = 0; k < dim; ++k)
                divergence += gradient[k][k];
              for (int i = 0; i < dim; ++i)
                gradient_result[i][i] += tau_lsic * divergence;
            }

          // RBVMS cross-stress and Reynolds-stress terms (Bazilevs et al. 2007,
          // eq. 72), -(∇v, u ⊗ u') - (∇v, u' ⊗ u'). These fine-scale terms
          // are what distinguish RBVMS from SUPG/PSPG. The fine-scale velocity
          // u' was computed above with the SUPG/PSPG terms.
          if (is_rbvms)
            {
              // The cross-stress uses physical velocity, including for ALE.
              // Only the SUPG weight uses the velocity relative to the mesh.
              Tensor<1, dim, VectorizedArray<number>> velocity;
              for (int d = 0; d < dim; ++d)
                velocity[d] = value[d];

              const auto fine_scale =
                rbvms_fine_scale_terms<dim>(velocity, fine_scale_velocity);
              for (int i = 0; i < dim; ++i)
                for (int j = 0; j < dim; ++j)
                  gradient_result[i][j] += fine_scale[i][j];
            }

          if (this->has_solids)
            {
              gradient_result = gradient_result * cell_mask;
              value_result    = value_result * cell_mask;
              if (integrate_hessians)
                hessian_result = hessian_result * cell_mask;
            }

          integrator.submit_gradient(gradient_result, q);
          integrator.submit_value(value_result, q);
          if (integrate_hessians)
            integrator.submit_hessian(hessian_result, q);
        }

      if (integrate_hessians)
        integrator.integrate_scatter(EvaluationFlags::values |
                                       EvaluationFlags::gradients |
                                       EvaluationFlags::hessians,
                                     dst);
      else
        integrator.integrate_scatter(EvaluationFlags::values |
                                       EvaluationFlags::gradients,
                                     dst);
    }
}

template class NavierStokesStabilizedOperator<2, double>;
template class NavierStokesStabilizedOperator<3, double>;
template class NavierStokesStabilizedOperator<2, float>;
template class NavierStokesStabilizedOperator<3, float>;


template <int dim, typename number>
NavierStokesNonNewtonianStabilizedOperator<dim, number>::
  NavierStokesNonNewtonianStabilizedOperator() = default;

/**
 * The expressions calculated in this cell integral are:
 * (q,∇δu) + (v,∂t δu) + (v,(u_adv·∇)δu) + (v,(δu·∇)u) - (∇·v,δp) + ν(∇v,(∇δu +
 * ∇δuT)) + (∇v, 0.5/γ_dot (∂ν/∂γ_dot)(∇u + ∇uT)(∇δu + ∇δuT)(∇u + ∇uT)) (Weak
 * form Jacobian), plus three additional terms in the case of SUPG-PSPG
 * stabilization:
 * \+ (∂t δu +(u_adv·∇)δu + (δu·∇)u + ∇δp - ν∆δu - (∇ν)(∇δu + ∇δuT))τ·∇q (PSPG
 * Jacobian)
 * \+ (∂t δu +(u_adv·∇)δu + (δu·∇)u + ∇δp - ν∆δu - (∇ν)(∇δu + ∇δuT))τu_adv·∇v
 * (SUPG Jacobian Part 1)
 * \+ (∂t u +(u_adv·∇)u + ∇p - ν∆u - (∇ν)((∇u + ∇uT) - f )τδu_adv·∇v (SUPG
 * Jacobian Part 2).
 * The advective velocity u_adv is the same as the velocity u unless an ALE
 * simulation is performed. In this case, u_adv = u - u_ALE, and u_ALE is
 * previously subtracted from u_adv at the function
 * evaluate_non_linear_term_and_calculate_tau().
 * With a single rotating frame, f contains -(2ω×u + ω×(ω×r)) and 2ω×δu is
 * added wherever (δu·∇)u appears.
 */
template <int dim, typename number>
void
NavierStokesNonNewtonianStabilizedOperator<dim, number>::do_cell_integral_local(
  FECellIntegrator &integrator) const
{
  if (this->enable_hessians_jacobian)
    integrator.evaluate(EvaluationFlags::values | EvaluationFlags::gradients |
                        EvaluationFlags::hessians);
  else
    integrator.evaluate(EvaluationFlags::values | EvaluationFlags::gradients);

  const unsigned int cell = integrator.get_current_cell_index();

  // Solid-cell mask (1.0 for fluid lanes, 0.0 for solid lanes).
  VectorizedArray<number> cell_mask(1.0);
  if (this->has_solids)
    {
      AssertIndexRange(cell, this->solid_cell_mask.size());
      cell_mask = this->solid_cell_mask[cell];
    }

  // Time stepping data information structure, gathered once per operator
  // application by update_kernel_data().
  const TimeSteppingData &time_stepping_data = this->kernel_time_stepping_data;

  const double          a_ii             = time_stepping_data.a_ii;
  const double          dt               = time_stepping_data.dt;
  const bool            is_bdf           = time_stepping_data.is_bdf;
  const bool            is_sdirk         = time_stepping_data.is_sdirk;
  const bool            transient        = time_stepping_data.is_transient;
  const Vector<double> *bdf_coefficients = time_stepping_data.bdf_coefficients;

  // Without mortar, the advective velocity is the velocity of the
  // linearization point.
  const auto &advective_values = this->enable_mortar ?
                                   this->nonlinear_previous_advective_values :
                                   this->nonlinear_previous_values;

  const bool is_srf = this->rotating_frame_type ==
                      Parameters::VelocitySource::RotatingFrameType::srf;

  for (const auto q : integrator.quadrature_point_indices())
    {
      Tensor<1, dim, VectorizedArray<number>> source_value;

      // Evaluate source term function if enabled
      if (this->forcing_function)
        source_value = this->forcing_terms(cell, q);

      // Add to source term the dynamic flow control force (zero if not
      // enabled)
      source_value += this->beta_force;

      // Gather the original value/gradient
      typename FECellIntegrator::value_type    value = integrator.get_value(q);
      typename FECellIntegrator::gradient_type gradient =
        integrator.get_gradient(q);
      typename FECellIntegrator::gradient_type hessian_diagonal;

      if (this->enable_hessians_jacobian)
        hessian_diagonal = integrator.get_hessian_diagonal(q);

      // Result value/gradient we will use. The non-Newtonian Jacobian has no
      // term with the hessians of the test functions, so no hessian is
      // submitted.
      typename FECellIntegrator::value_type    value_result;
      typename FECellIntegrator::gradient_type gradient_result;

      // Gather previous values of the velocity and the pressure
      auto previous_values   = this->nonlinear_previous_values(cell, q);
      auto previous_gradient = this->nonlinear_previous_gradient(cell, q);
      typename FECellIntegrator::gradient_type previous_hessian_diagonal;
      if (this->enable_hessians_jacobian)
        previous_hessian_diagonal =
          this->nonlinear_previous_hessian_diagonal(cell, q);
      auto previous_advective_values = advective_values(cell, q);

      // Coriolis and centrifugal accelerations at the linearization point,
      // moved to the source term
      if (is_srf)
        source_value -=
          rotating_frame_acceleration(this->angular_velocity,
                                      previous_values,
                                      integrator.quadrature_point(q));

      Tensor<1, dim + 1, VectorizedArray<number>> previous_time_derivatives;
      if (transient)
        previous_time_derivatives =
          this->time_derivatives_previous_solutions(cell, q);

      // Gather previous values of the shear_rate and shear_rate_magnitude
      auto previous_shear_rate = this->previous_shear_rate(cell, q);
      auto previous_shear_rate_magnitude =
        this->previous_shear_rate_magnitude(cell, q);

      previous_shear_rate_magnitude =
        std::max(previous_shear_rate_magnitude, VectorizedArray<number>(1e-3));

      // Get kinematic viscosity from rheology model
      const auto kinematic_viscosity =
        this->kinematic_viscosity_vector[cell][q];
      const auto kinematic_viscosity_gradient =
        this->kinematic_viscosity_gradient[cell][q];
      const auto grad_kinematic_viscosity_shear_rate =
        this->grad_kinematic_viscosity_shear_rate[cell][q];

      // Get stabilization parameter
      const auto tau = this->stabilization_parameter[cell][q];

      // Calculate shear rate per component
      typename FECellIntegrator::gradient_type shear_rate;
      for (int i = 0; i < dim; ++i)
        {
          for (int j = 0; j < dim; ++j)
            {
              shear_rate[i][j] = gradient[i][j] + gradient[j][i];
            }
        }

      // Precompute double contraction between shear rate and previous shear
      // rate
      VectorizedArray<number> shear_rate_previous_product =
        VectorizedArray<number>(0.);

      for (int i = 0; i < dim; ++i)
        {
          for (int k = 0; k < dim; ++k)
            {
              shear_rate_previous_product +=
                shear_rate[i][k] * previous_shear_rate[k][i];
            }
        }

      // Weak form Jacobian
      value_result[dim] = VectorizedArray<number>(0.);
      for (int i = 0; i < dim; ++i)
        {
          // -(∇·v,δp)
          gradient_result[i][i] = -value[dim];
          // +(q,∇·δu)
          value_result[dim] += gradient[i][i];
          // ν(∇v,(∇δu + ∇δuT))
          gradient_result[i] += kinematic_viscosity * shear_rate[i];
          for (int k = 0; k < dim; ++k)
            {
              // (∇v, 0.5/γ_dot (∂ν/∂γ_dot)(∇u + ∇uT)(∇δu + ∇δuT)(∇u + ∇uT))
              gradient_result[i][k] += 0.5 / previous_shear_rate_magnitude *
                                       grad_kinematic_viscosity_shear_rate *
                                       shear_rate_previous_product *
                                       previous_shear_rate[i][k];
              // +(v,(u_adv·∇)δu + (δu·∇)u)
              value_result[i] += gradient[i][k] * previous_advective_values[k] +
                                 previous_gradient[i][k] * value[k];
            }
          // +(v,∂t δu)
          if (is_bdf)
            value_result[i] += (*bdf_coefficients)[0] * value[i];
          if (is_sdirk)
            {
              value_result[i] += (1.0 / (dt * a_ii)) * value[i];
            }
        }

      // PSPG Jacobian
      for (int i = 0; i < dim; ++i)
        {
          for (int k = 0; k < dim; ++k)
            {
              // (-ν∆δu - (∇ν)(∇δu + ∇δuT) + (u_adv·∇)δu + (δu·∇)u)·τ∇q
              gradient_result[dim][i] +=
                tau * (-kinematic_viscosity * hessian_diagonal[i][k] -
                       kinematic_viscosity_gradient[k] * shear_rate[k][i] +
                       gradient[i][k] * previous_advective_values[k] +
                       previous_gradient[i][k] * value[k]);
            }
          // +(∂t δu)·τ∇q
          if (is_bdf)
            gradient_result[dim][i] += tau * (*bdf_coefficients)[0] * value[i];
          if (is_sdirk)
            gradient_result[dim][i] += tau * (1.0 / (dt * a_ii)) * value[i];
        }
      // (∇δp)τ·∇q
      gradient_result[dim] += tau * gradient[dim];

      // SUPG Jacobian
      for (int i = 0; i < dim; ++i)
        {
          for (int k = 0; k < dim; ++k)
            {
              // Part 1
              for (int l = 0; l < dim; ++l)
                {
                  // +((u_adv·∇)δu + (δu·∇)u - ν∆δu  - (∇ν)(∇δu +
                  // ∇δuT))τ(u_adv·∇)v
                  gradient_result[i][k] +=
                    tau * previous_advective_values[k] *
                    (gradient[i][l] * previous_advective_values[l] +
                     previous_gradient[i][l] * value[l] -
                     kinematic_viscosity * hessian_diagonal[i][l] -
                     kinematic_viscosity_gradient[i] * shear_rate[i][l]);
                }
              // +(∇δp)τ(u_adv·∇)v
              gradient_result[i][k] +=
                tau * previous_advective_values[k] * (gradient[dim][i]);

              // +(∂t δu)τ(u_adv·∇)v
              if (is_bdf)
                gradient_result[i][k] += tau * previous_advective_values[k] *
                                         ((*bdf_coefficients)[0] * value[i]);

              if (is_sdirk)
                gradient_result[i][k] += tau * previous_advective_values[k] *
                                         ((1.0 / (dt * a_ii)) * value[i]);


              // Part 2
              for (int l = 0; l < dim; ++l)
                {
                  // +((u_adv·∇)u - ν∆u - (∇ν)((∇u + ∇uT))τ(δu·∇)v
                  gradient_result[i][k] +=
                    tau * value[k] *
                    (previous_gradient[i][l] * previous_advective_values[l] -
                     kinematic_viscosity * previous_hessian_diagonal[i][l] -
                     kinematic_viscosity_gradient[i] *
                       previous_shear_rate[i][l]);
                }
              // +(∇p - f)τ(δu·∇)v
              gradient_result[i][k] +=
                tau * value[k] * (previous_gradient[dim][i] - source_value[i]);

              // +(∂t u)τ(δu·∇)v
              if (is_bdf)
                gradient_result[i][k] +=
                  tau * value[k] *
                  ((*bdf_coefficients)[0] * previous_values[i] +
                   previous_time_derivatives[i]);
              if (is_sdirk)
                gradient_result[i][k] +=
                  tau * value[k] *
                  ((1.0 / (dt * a_ii)) * previous_values[i] +
                   previous_time_derivatives[i]);
            }
        }

      if (is_srf)
        {
          // +(v,2ω×δu), +(2ω×δu)·τ∇q and +(2ω×δu)τ(u_adv·∇)v
          const auto coriolis =
            2. *
            angular_velocity_cross_product<dim>(this->angular_velocity, value);
          for (int i = 0; i < dim; ++i)
            {
              value_result[i] += coriolis[i];
              gradient_result[dim][i] += tau * coriolis[i];
              for (int k = 0; k < dim; ++k)
                gradient_result[i][k] +=
                  tau * coriolis[i] * previous_advective_values[k];
            }
        }

      if (this->has_solids)
        {
          gradient_result = gradient_result * cell_mask;
          value_result    = value_result * cell_mask;
        }

      integrator.submit_gradient(gradient_result, q);
      integrator.submit_value(value_result, q);
    }

  integrator.integrate(EvaluationFlags::values | EvaluationFlags::gradients);
}

/**
 * The expressions calculated in this cell integral are:
 * (q, ∇·u) + (v,∂t u) + (v,(u_adv·∇)u) - (∇·v,p) + ν(∇v,(∇u + ∇uT)) - (v,f)
 * (Weak form), plus two additional terms in the case of SUPG-PSPG
 * stabilization:
 * \+ (∂t u +(u_adv·∇)u + ∇p -ν∆u - (∇ν)((∇u + ∇uT) - f)τ∇·q (PSPG term)
 * \+ (∂t u +(u_adv·∇)u + ∇p -ν∆u - (∇ν)((∇u + ∇uT) - f)τu_adv·∇v (SUPG term).
 * The advective velocity u_adv is the same as the velocity u unless an ALE
 * simulation is performed. In this case, u_adv = u - u_ALE, and u_ALE is
 * previously subtracted from u_adv at the function
 * evaluate_non_linear_term_and_calculate_tau().
 * With a single rotating frame, f contains -(2ω×u + ω×(ω×r)).
 */
template <int dim, typename number>
void
NavierStokesNonNewtonianStabilizedOperator<dim, number>::
  local_evaluate_residual(
    const MatrixFree<dim, number>               &matrix_free,
    VectorType                                  &dst,
    const VectorType                            &src,
    const std::pair<unsigned int, unsigned int> &range) const
{
  FECellIntegrator integrator(matrix_free);

  // Without mortar, the advective velocity is the velocity of the
  // linearization point.
  const auto &advective_values = this->enable_mortar ?
                                   this->nonlinear_previous_advective_values :
                                   this->nonlinear_previous_values;

  const bool is_srf = this->rotating_frame_type ==
                      Parameters::VelocitySource::RotatingFrameType::srf;

  for (unsigned int cell = range.first; cell < range.second; ++cell)
    {
      integrator.reinit(cell);
      integrator.read_dof_values_plain(src);

      if (this->enable_hessians_residual)
        integrator.evaluate(EvaluationFlags::values |
                            EvaluationFlags::gradients |
                            EvaluationFlags::hessians);
      else
        integrator.evaluate(EvaluationFlags::values |
                            EvaluationFlags::gradients);

      // Solid-cell mask (1.0 for fluid lanes, 0.0 for solid lanes).
      VectorizedArray<number> cell_mask(1.0);
      if (this->has_solids)
        {
          AssertIndexRange(cell, this->solid_cell_mask.size());
          cell_mask = this->solid_cell_mask[cell];
        }

      // Time stepping data information structure, gathered once per operator
      // application by update_kernel_data().
      const TimeSteppingData &time_stepping_data =
        this->kernel_time_stepping_data;

      const double          a_ii      = time_stepping_data.a_ii;
      const double          dt        = time_stepping_data.dt;
      const bool            is_bdf    = time_stepping_data.is_bdf;
      const bool            is_sdirk  = time_stepping_data.is_sdirk;
      const bool            transient = time_stepping_data.is_transient;
      const Vector<double> *bdf_coefficients =
        time_stepping_data.bdf_coefficients;

      for (const auto q : integrator.quadrature_point_indices())
        {
          Tensor<1, dim, VectorizedArray<number>> source_value;

          // Evaluate source term function if enabled
          if (this->forcing_function)
            source_value = this->forcing_terms(cell, q);

          // Add to source term the dynamic flow control force (zero if not
          // enabled)
          source_value += this->beta_force;

          // Gather the original value/gradient
          typename FECellIntegrator::value_type value = integrator.get_value(q);
          typename FECellIntegrator::gradient_type gradient =
            integrator.get_gradient(q);
          typename FECellIntegrator::gradient_type hessian_diagonal;
          const auto advective_value = advective_values(cell, q);

          // Coriolis and centrifugal accelerations moved to the source term
          if (is_srf)
            source_value -=
              rotating_frame_acceleration(this->angular_velocity,
                                          value,
                                          integrator.quadrature_point(q));

          if (this->enable_hessians_residual)
            hessian_diagonal = integrator.get_hessian_diagonal(q);

          // Time derivatives of previous solutions
          Tensor<1, dim + 1, VectorizedArray<number>> previous_time_derivatives;
          if (transient)
            previous_time_derivatives =
              this->time_derivatives_previous_solutions(cell, q);

          // Get stabilization parameter
          const auto tau = this->stabilization_parameter[cell][q];

          // Get kinematic viscosity from rheology model
          const auto kinematic_viscosity =
            this->kinematic_viscosity_vector[cell][q];

          // Get kinematic viscosity gradient
          const auto kinematic_viscosity_gradient =
            this->kinematic_viscosity_gradient[cell][q];

          // Result value/gradient we will use. The non-Newtonian residual has
          // no term with the hessians of the test functions, so no hessian is
          // submitted.
          typename FECellIntegrator::value_type    value_result;
          typename FECellIntegrator::gradient_type gradient_result;

          // Additional values/gradients needed
          typename FECellIntegrator::gradient_type shear_rate;

          // Calculate shear rate per component
          for (int i = 0; i < dim; ++i)
            {
              for (int j = 0; j < dim; ++j)
                {
                  shear_rate[i][j] = gradient[i][j] + gradient[j][i];
                }
            }

          // Weak form
          for (int i = 0; i < dim; ++i)
            {
              // ν(∇v,(∇u + ∇uT))
              gradient_result[i] = kinematic_viscosity * shear_rate[i];
              // -(∇·v,p)
              gradient_result[i][i] += -value[dim];
              // +(v,-f)
              value_result[i] = -source_value[i];

              // +(v,∂t u)
              if (is_bdf)
                value_result[i] += (*bdf_coefficients)[0] * value[i] +
                                   previous_time_derivatives[i];
              if (is_sdirk)
                value_result[i] +=
                  (1.0 / (dt * a_ii)) * value[i] + previous_time_derivatives[i];


              // +(q,∇·u)
              value_result[dim] += gradient[i][i];

              for (int k = 0; k < dim; ++k)
                {
                  // +(v,(u_adv·∇)u)
                  value_result[i] += gradient[i][k] * advective_value[k];
                }
            }

          // PSPG term
          for (int i = 0; i < dim; ++i)
            {
              for (int k = 0; k < dim; ++k)
                {
                  // (-ν∆u - (∇ν)((∇u + ∇uT)) + (u_adv·∇)u)·τ∇q
                  gradient_result[dim][i] +=
                    tau * (-kinematic_viscosity * hessian_diagonal[i][k] -
                           kinematic_viscosity_gradient[k] * shear_rate[k][i] +
                           gradient[i][k] * advective_value[k]);
                }
              // +(-f)·τ∇q
              gradient_result[dim][i] += tau * (-source_value[i]);

              // +(∂t u)·τ∇q
              if (is_bdf)
                gradient_result[dim][i] +=
                  tau * ((*bdf_coefficients)[0] * value[i] +
                         previous_time_derivatives[i]);
              if (is_sdirk)
                gradient_result[dim][i] +=
                  tau * ((1.0 / (dt * a_ii)) * value[i] +
                         previous_time_derivatives[i]);
            }
          // +(∇p)·τ∇q
          gradient_result[dim] += tau * gradient[dim];

          // SUPG term
          for (int i = 0; i < dim; ++i)
            {
              for (int k = 0; k < dim; ++k)
                {
                  for (int l = 0; l < dim; ++l)
                    {
                      // (-ν∆u - (∇ν)((∇u + ∇uT)))τ(u_adv·∇)v
                      gradient_result[i][k] +=
                        tau * advective_value[k] *
                        (-kinematic_viscosity * hessian_diagonal[i][l] -
                         kinematic_viscosity_gradient[l] * shear_rate[l][i]);

                      // + ((u_adv·∇)u)τ(u_adv·∇)v
                      gradient_result[i][k] += tau * advective_value[k] *
                                               gradient[i][l] *
                                               advective_value[l];
                    }
                  // + (∇p - f)τ(u_adv·∇)v
                  gradient_result[i][k] += tau * advective_value[k] *
                                           (gradient[dim][i] - source_value[i]);

                  // + (∂t u)τ(u_adv·∇)v
                  if (is_bdf || is_sdirk)
                    gradient_result[i][k] +=
                      tau * advective_value[k] *
                      ((*bdf_coefficients)[0] * value[i] +
                       previous_time_derivatives[i]);
                }
            }

          if (this->has_solids)
            {
              gradient_result = gradient_result * cell_mask;
              value_result    = value_result * cell_mask;
            }

          integrator.submit_gradient(gradient_result, q);
          integrator.submit_value(value_result, q);
        }

      integrator.integrate_scatter(EvaluationFlags::values |
                                     EvaluationFlags::gradients,
                                   dst);
    }
}

template class NavierStokesNonNewtonianStabilizedOperator<2, double>;
template class NavierStokesNonNewtonianStabilizedOperator<3, double>;
template class NavierStokesNonNewtonianStabilizedOperator<2, float>;
template class NavierStokesNonNewtonianStabilizedOperator<3, float>;
