// SPDX-FileCopyrightText: Copyright (c) 2025-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/time_integration_utilities.h>

#include <fem-dem/fluid_dynamics_vans_matrix_free_operators.h>

template <int dim, typename number>
void
VANSOperator<dim, number>::evaluate_non_linear_term_and_calculate_tau(
  const VectorType &newton_step)
{
  // Assert that a correct stabilization method is used
  // Currently the VANS solver only supports pspg_supg
  AssertThrow(this->stabilization ==
                Parameters::Stabilization::NavierStokesStabilization::pspg_supg,
              ExcMessage(
                "PSPG-SUPG stabilization is the only stabilization method"
                " currently supported by the VANS matrix-free solver"));

  NavierStokesOperatorBase<dim, number>::
    evaluate_non_linear_term_and_calculate_tau(newton_step);

  // Evaluate the grad-div stabilization constant
  const unsigned int n_cells = this->matrix_free.n_cell_batches();
  FECellIntegrator   integrator(this->matrix_free);

  grad_div_gamma.reinit(n_cells, integrator.n_q_points);

  const double kinematic_viscosity =
    this->properties_manager->get_rheology()->get_kinematic_viscosity();

  for (unsigned int cell = 0; cell < n_cells; ++cell)
    {
      integrator.reinit(cell);
      integrator.read_dof_values_plain(newton_step);

      // Integrator must update the values since the velocity
      // magnitude is used to calculate the grad-div stabilization constant.
      integrator.evaluate(EvaluationFlags::values);
      for (const auto q : integrator.quadrature_point_indices())
        {
          // Get the velocity magnitude to calculate the grad_div constant
          VectorizedArray<number> u_mag_squared = 0;
          for (int k = 0; k < dim; ++k)
            u_mag_squared +=
              Utilities::fixed_power<2>(integrator.get_value(q)[k]);
          VectorizedArray<number> u = std::sqrt(u_mag_squared);
          grad_div_gamma(cell, q) =
            kinematic_viscosity + cfd_dem_parameters.cstar * u;
        }
    }
}

template <int dim, typename number>
void
VANSOperator<dim, number>::compute_forcing_term()
{
  NavierStokesOperatorBase<dim, number>::compute_forcing_term();

  if (!this->forcing_function)
    return;

  const unsigned int n_cells = this->matrix_free.n_cell_batches() +
                               this->matrix_free.n_ghost_cell_batches();

  FECellIntegrator integrator(this->matrix_free);

  mass_source_terms.reinit(n_cells, integrator.n_q_points);

  for (unsigned int cell = 0; cell < n_cells; ++cell)
    {
      integrator.reinit(cell);
      for (const auto q : integrator.quadrature_point_indices())
        {
          // The mass source term is the last component of the forcing function
          mass_source_terms(cell, q) =
            evaluate_function<dim, number>(*(this->forcing_function),
                                           integrator.quadrature_point(q),
                                           dim);
        }
    }
}

template <int dim, typename number>
void
VANSOperator<dim, number>::compute_void_fraction(
  const DoFHandler<dim>                            &void_fraction_dof_handler,
  const LinearAlgebra::distributed::Vector<double> &void_fraction_solution,
  const LinearAlgebra::distributed::Vector<double>
    &time_derivative_void_fraction_solution)
{
  this->timer.enter_subsection("operator::compute_void_fraction");

  const unsigned int n_cells = this->matrix_free.n_cell_batches();
  FECellIntegrator   integrator(this->matrix_free);


  void_fraction.reinit(n_cells, integrator.n_q_points);
  void_fraction_gradient.reinit(n_cells, integrator.n_q_points);
  time_derivative_void_fraction.reinit(n_cells, integrator.n_q_points);


  FEValues<dim> fe_values(*(this->matrix_free.get_mapping_info().mapping),
                          void_fraction_dof_handler.get_fe(),
                          this->matrix_free.get_quadrature(),
                          update_values | update_gradients);

  std::vector<double> cell_void_fraction(fe_values.n_quadrature_points);
  std::vector<double> cell_time_derivative_void_fraction(
    fe_values.n_quadrature_points);

  std::vector<Tensor<1, dim>> cell_void_fraction_gradient(
    fe_values.n_quadrature_points);

  // When the operator is built on a multigrid level (LSMG), the cell iterator
  // returned by the MatrixFree is a level iterator (inactive on coarser
  // levels). In that case we must construct a level DoF cell iterator on the
  // auxiliary DoFHandler manually; as_dof_handler_iterator() only works for
  // active cells. We also cannot use FEValues::get_function_values(global_vec)
  // because its size check compares against dh.n_dofs() rather than
  // dh.n_dofs(level); we go through get_function_values_from_local_dof_values
  // instead, fed by the level cell's mg dof values.
  const unsigned int mg_level    = this->matrix_free.get_mg_level();
  const bool         on_mg_level = mg_level != numbers::invalid_unsigned_int;

  const unsigned int dofs_per_cell =
    void_fraction_dof_handler.get_fe().n_dofs_per_cell();
  Vector<double> local_void_fraction(dofs_per_cell);
  Vector<double> local_time_derivative_void_fraction(dofs_per_cell);
  std::vector<types::global_dof_index> level_dof_indices(dofs_per_cell);

  for (unsigned int cell = 0; cell < n_cells; ++cell)
    {
      for (auto lane = 0u;
           lane < this->matrix_free.n_active_entries_per_cell_batch(cell);
           lane++)
        {
          const auto tria_cell =
            this->matrix_free.get_cell_iterator(cell, lane);

          // Branch that is taken when LSMG preconditioner is used
          if (on_mg_level)
            {
              typename DoFHandler<dim>::level_cell_iterator dof_cell(
                &tria_cell->get_triangulation(),
                tria_cell->level(),
                tria_cell->index(),
                &void_fraction_dof_handler);
              fe_values.reinit(dof_cell);

              // get_dof_values() asserts is_active() in deal.II 9.8 and above
              // so we gather level dof values manually via the mg indices.
              dof_cell->get_mg_dof_indices(level_dof_indices);
              for (unsigned int i = 0; i < dofs_per_cell; ++i)
                {
                  const auto idx         = level_dof_indices[i];
                  local_void_fraction[i] = void_fraction_solution[idx];
                  local_time_derivative_void_fraction[i] =
                    time_derivative_void_fraction_solution[idx];
                }

              // Evaluate at quadrature points from the local mg dof values
              // (FEValuesBase::get_function_values_from_local_dof_values is
              // not available, so we do it via shape functions directly).
              for (const auto q : fe_values.quadrature_point_indices())
                {
                  cell_void_fraction[q]                 = 0.;
                  cell_time_derivative_void_fraction[q] = 0.;
                  cell_void_fraction_gradient[q]        = 0.;
                  for (unsigned int i = 0; i < dofs_per_cell; ++i)
                    {
                      const double phi  = fe_values.shape_value(i, q);
                      const auto   gphi = fe_values.shape_grad(i, q);
                      cell_void_fraction[q] += local_void_fraction[i] * phi;
                      cell_time_derivative_void_fraction[q] +=
                        local_time_derivative_void_fraction[i] * phi;
                      cell_void_fraction_gradient[q] +=
                        local_void_fraction[i] * gphi;
                    }
                }
            } // on_mg_level
          // Branch that is used when GCMG preconditioner is used
          else
            {
              fe_values.reinit(
                tria_cell->as_dof_handler_iterator(void_fraction_dof_handler));

              fe_values.get_function_values(void_fraction_solution,
                                            cell_void_fraction);
              fe_values.get_function_values(
                time_derivative_void_fraction_solution,
                cell_time_derivative_void_fraction);
              fe_values.get_function_gradients(void_fraction_solution,
                                               cell_void_fraction_gradient);
            }

          for (const auto q : fe_values.quadrature_point_indices())
            {
              for (int c = 0; c < dim; ++c)
                void_fraction_gradient[cell][q][c][lane] =
                  cell_void_fraction_gradient[q][c];

              void_fraction[cell][q][lane] = cell_void_fraction[q];
              time_derivative_void_fraction[cell][q][lane] =
                cell_time_derivative_void_fraction[q];
            }
        }
    }

  this->timer.leave_subsection("operator::compute_void_fraction");
}

template <int dim, typename number>
void
VANSOperator<dim, number>::compute_particle_fluid_interaction(
  const DoFHandler<dim>                            &fp_force_dof_handler,
  const LinearAlgebra::distributed::Vector<double> &fp_force_solution,
  const DoFHandler<dim>                            &fp_drag_dof_handler,
  const LinearAlgebra::distributed::Vector<double> &fp_drag_solution,
  const DoFHandler<dim> &particle_velocity_dof_handler,
  const LinearAlgebra::distributed::Vector<double> &particle_velocity_solution,
  const DoFHandler<dim> &momentum_transfer_coefficient_dof_handler,
  const LinearAlgebra::distributed::Vector<double>
    &momentum_transfer_coefficient_solution)
{
  this->timer.enter_subsection("operator::compute_particle_fluid_forces");


  // If the coupling is explicit, we do not need to gather the momentum transfer
  // and the particle velocity. Consequently, these FEValues will never be
  // reinit and used.
  const bool is_explicit = cfd_dem_parameters.drag_coupling ==
                           Parameters::DragCoupling::fully_explicit;

  // If the coupling is implicit, we do not need to gather the drag force since
  // the drag is calculated from the momentum_transfer term. Consequently, this
  // FEValues will never be reinit and used.
  const bool is_implicit = cfd_dem_parameters.drag_coupling !=
                           Parameters::DragCoupling::fully_explicit;

  // The calculation of the volumetric source term arising from the force
  // requires the density of the fluid at the particle location. Right now the
  // model only supports the usage of a constant density. Consequently, we can
  // gather the reference density as a constant density.
  AssertThrow(
    this->properties_manager->density_is_constant(),
    ExcMessage(
      "The matrix-free VANS operator does not support variable density. Simulation will abort"));
  const double inv_density =
    1. / this->properties_manager->get_density()->get_density_ref();
  // Ensure that the inverse density is well-defined before moving on to
  // gathering the terms.
  AssertIsFinite(inv_density);

  const unsigned int n_cells = this->matrix_free.n_cell_batches();
  FECellIntegrator   integrator(this->matrix_free);

  particle_fluid_force.reinit(n_cells, integrator.n_q_points);
  particle_fluid_drag.reinit(n_cells, integrator.n_q_points);
  particle_velocity.reinit(n_cells, integrator.n_q_points);
  momentum_transfer_coefficient.reinit(n_cells, integrator.n_q_points);


  // We create one FE_values per field that we wish to interpolate. This comes
  // with a significant overhead, but that's life.
  FEValues<dim> fe_values_force(*(this->matrix_free.get_mapping_info().mapping),
                                fp_force_dof_handler.get_fe(),
                                this->matrix_free.get_quadrature(),
                                update_values);

  FEValues<dim> fe_values_drag(*(this->matrix_free.get_mapping_info().mapping),
                               fp_drag_dof_handler.get_fe(),
                               this->matrix_free.get_quadrature(),
                               update_values);

  FEValues<dim> fe_values_particle_velocity(
    *(this->matrix_free.get_mapping_info().mapping),
    particle_velocity_dof_handler.get_fe(),
    this->matrix_free.get_quadrature(),
    update_values);

  FEValues<dim> fe_values_momentum_transfer_coefficient(
    *(this->matrix_free.get_mapping_info().mapping),
    momentum_transfer_coefficient_dof_handler.get_fe(),
    this->matrix_free.get_quadrature(),
    update_values);

  // Data structures for the information we will gather from the FEValues.
  // These will be stored within tables stored within the operator.
  std::vector<Tensor<1, dim>> cell_fp_force(
    fe_values_force.n_quadrature_points);
  std::vector<Tensor<1, dim>> cell_fp_drag(fe_values_drag.n_quadrature_points);
  std::vector<Tensor<1, dim>> cell_particle_velocity(
    fe_values_particle_velocity.n_quadrature_points);
  std::vector<double> cell_momentum_transfer_coefficient(
    fe_values_force.n_quadrature_points, 0.);

  // Extractor for the velocity
  constexpr FEValuesExtractors::Vector vector_index(0);

  // When the operator is built on a multigrid level (LSMG), the cell iterator
  // returned by the MatrixFree is a level iterator (inactive on coarser
  // levels). In that case we must construct level DoF cell iterators on the
  // auxiliary DoFHandlers manually, and gather dof values via the level cell
  // iterator (which respects level_dof_access=true); FEValues' global
  // get_function_values would otherwise fail its size check against
  // dh.n_dofs() rather than dh.n_dofs(level).
  const unsigned int mg_level    = this->matrix_free.get_mg_level();
  const bool         on_mg_level = mg_level != numbers::invalid_unsigned_int;

  // Data structures for the information we will gather for the lsmg.
  Vector<double> local_fp_force(
    fp_force_dof_handler.get_fe().n_dofs_per_cell());
  Vector<double> local_fp_drag(fp_drag_dof_handler.get_fe().n_dofs_per_cell());
  Vector<double> local_particle_velocity(
    particle_velocity_dof_handler.get_fe().n_dofs_per_cell());
  Vector<double> local_momentum_transfer_coefficient(
    momentum_transfer_coefficient_dof_handler.get_fe().n_dofs_per_cell());

  for (unsigned int cell = 0; cell < n_cells; ++cell)
    {
      for (auto lane = 0u;
           lane < this->matrix_free.n_active_entries_per_cell_batch(cell);
           lane++)
        {
          const auto tria_cell =
            this->matrix_free.get_cell_iterator(cell, lane);

          // Branch that is used in the case of the LSMG preconditioner
          if (on_mg_level)
            {
              // Helper that gathers level dof values via mg indices
              // and evaluates a vector-valued field at the
              // quadrature points. We also avoid the FEValuesViews
              // '_from_local_dof_values' overload because it is not
              // instantiated for our Vector<double> input type.
              const auto gather_and_eval_vector =
                [&](FEValues<dim>                                    &fev,
                    const DoFHandler<dim>                            &dh,
                    const LinearAlgebra::distributed::Vector<double> &vec,
                    Vector<double>                                   &local,
                    std::vector<Tensor<1, dim>>                      &output) {
                  typename DoFHandler<dim>::level_cell_iterator dof_cell(
                    &tria_cell->get_triangulation(),
                    tria_cell->level(),
                    tria_cell->index(),
                    &dh);
                  fev.reinit(dof_cell);

                  const unsigned int dpc = dh.get_fe().n_dofs_per_cell();
                  std::vector<types::global_dof_index> indices(dpc);
                  dof_cell->get_mg_dof_indices(indices);
                  for (unsigned int i = 0; i < dpc; ++i)
                    local[i] = vec[indices[i]];

                  for (const auto q : fev.quadrature_point_indices())
                    {
                      Tensor<1, dim> v;
                      for (unsigned int i = 0; i < dpc; ++i)
                        v += local[i] * fev[vector_index].value(i, q);
                      output[q] = v;
                    }
                };

              gather_and_eval_vector(fe_values_force,
                                     fp_force_dof_handler,
                                     fp_force_solution,
                                     local_fp_force,
                                     cell_fp_force);

              if (is_explicit)
                {
                  gather_and_eval_vector(fe_values_drag,
                                         fp_drag_dof_handler,
                                         fp_drag_solution,
                                         local_fp_drag,
                                         cell_fp_drag);
                }

              if (is_implicit)
                {
                  gather_and_eval_vector(fe_values_particle_velocity,
                                         particle_velocity_dof_handler,
                                         particle_velocity_solution,
                                         local_particle_velocity,
                                         cell_particle_velocity);

                  // Momentum transfer coefficient (scalar, single-component
                  // FESystem): same gather pattern, but evaluate a scalar.
                  typename DoFHandler<dim>::level_cell_iterator dof_cell_mtc(
                    &tria_cell->get_triangulation(),
                    tria_cell->level(),
                    tria_cell->index(),
                    &momentum_transfer_coefficient_dof_handler);
                  fe_values_momentum_transfer_coefficient.reinit(dof_cell_mtc);

                  const unsigned int mtc_dofs_per_cell =
                    momentum_transfer_coefficient_dof_handler.get_fe()
                      .n_dofs_per_cell();
                  std::vector<types::global_dof_index> mtc_indices(
                    mtc_dofs_per_cell);
                  dof_cell_mtc->get_mg_dof_indices(mtc_indices);
                  for (unsigned int i = 0; i < mtc_dofs_per_cell; ++i)
                    local_momentum_transfer_coefficient[i] =
                      momentum_transfer_coefficient_solution[mtc_indices[i]];

                  for (const auto q : fe_values_momentum_transfer_coefficient
                                        .quadrature_point_indices())
                    {
                      cell_momentum_transfer_coefficient[q] = 0.;
                      for (unsigned int i = 0; i < mtc_dofs_per_cell; ++i)
                        cell_momentum_transfer_coefficient[q] +=
                          local_momentum_transfer_coefficient[i] *
                          fe_values_momentum_transfer_coefficient.shape_value(
                            i, q);
                    }
                }
            } // on_mg_level
          // Branch that is used for GCMG preconditioner
          else
            {
              // Reinit the particle-fluid force
              fe_values_force.reinit(
                tria_cell->as_dof_handler_iterator(fp_force_dof_handler));

              fe_values_force[vector_index].get_function_values(
                fp_force_solution, cell_fp_force);

              // Drag only needs to be re-init and collected if the drag model
              // is explicit
              if (is_explicit)
                {
                  fe_values_drag.reinit(
                    tria_cell->as_dof_handler_iterator(fp_drag_dof_handler));

                  fe_values_drag[vector_index].get_function_values(
                    fp_drag_solution, cell_fp_drag);
                }

              if (is_implicit)
                {
                  // Reinit the particle velocity
                  fe_values_particle_velocity.reinit(
                    tria_cell->as_dof_handler_iterator(
                      particle_velocity_dof_handler));

                  fe_values_particle_velocity[vector_index].get_function_values(
                    particle_velocity_solution, cell_particle_velocity);

                  // Reinit the momentum transfer coefficient
                  fe_values_momentum_transfer_coefficient.reinit(
                    tria_cell->as_dof_handler_iterator(
                      momentum_transfer_coefficient_dof_handler));

                  fe_values_momentum_transfer_coefficient.get_function_values(
                    momentum_transfer_coefficient_solution,
                    cell_momentum_transfer_coefficient);
                }
            }

          for (const auto q : fe_values_force.quadrature_point_indices())
            {
              for (int c = 0; c < dim; ++c)
                {
                  // The force applied on the fluid from the particle is (-) the
                  // force applied on the particles by the fluid following
                  // Newton's third law. They are also divided by the density of
                  // the fluid phase.
                  particle_fluid_force[cell][q][c][lane] =
                    -cell_fp_force[q][c] * inv_density;
                  particle_fluid_drag[cell][q][c][lane] =
                    -cell_fp_drag[q][c] * inv_density;

                  // The particle velocity is not divided by the fluid density.
                  particle_velocity[cell][q][c][lane] =
                    cell_particle_velocity[q][c];
                }
              // The momentum transfer coefficient does not need to be divided
              // by the density since it is by construction divided by density.
              // This is something to keep in mind later on if we allow for
              // a variable density.
              momentum_transfer_coefficient[cell][q][lane] =
                cell_momentum_transfer_coefficient[q];
            }
        }
    }

  this->timer.leave_subsection("operator::compute_particle_fluid_forces");
}

/**
 * Calculates the Jacobian of the VANS equations (model A). Here, we note f_pf
 * the forces from the particles to the fluid (including the drag β(u_p-u)),
 * f the body force (forcing function and dynamic flow control force), m the
 * mass source term (last component of the forcing function) and
 * (∇u)_ik = ∂u_i/∂x_k. The viscous terms are the weak form of
 * -εν∇·(∇u+∇u^T), that is ν(∇v,ε(∇u+∇u^T)) + ν(v,(∇u+∇u^T)·∇ε).
 * The expressions calculated in this cell integral are:
 * (Continuity equation)
 * (q,ε∇·δu) + (q,δu·∇ε) +
 * (VANS equations)
 * \+ (v, ε ∂t δu)  -> Time derivative
 * \+ (v, ε (u·∇)δu) + (v, ε (δu·∇)u) -> Advection
 * \- (∇·v, ε δp) - (v,δp∇ε) -> Pressure
 * \+ (v, βδu) -> Drag force (positive since the drag in f_pf is β(u_p-u))
 * \+ (v, m δu) -> Momentum of the mass source m
 * \+ ν(∇v,ε∇δu) + ν(∇v,ε∇δu^T) + ν(v,∇δu·∇ε) + ν(v,∇δu^T·∇ε) -> Viscous
 * plus three additional terms in the case of SUPG-PSPG stabilization:
 * \+ (ε∂t δu + ε(u·∇)δu + ε(δu·∇)u + ε∇δp - εν∆δu - νɛ∇(∇·δu) + βδu + mδu)
 * τ∇q (PSPG Jacobian)
 * \+ (ε∂t δu + ε(u·∇)δu + ε(δu·∇)u + ε∇δp - εν∆δu - νɛ∇(∇·δu) + βδu + mδu)
 * τ(u·∇)v (SUPG Jacobian P.1)
 * \+ (ε∂t u + ε(u·∇)u + ε∇p - εν∆u - νɛ∇(∇·u) - εf - f_pf + mu)τ(δu·∇)v
 * (SUPG Jacobian P.2),
 * and in the case of additional grad-div stabilization:
 * \+ (∇·v,γ(ɛ∇·δu+δu·∇ɛ)) (grad-div term)
 * The derivatives of τ and γ with respect to u are neglected.
 */
template <int dim, typename number>
void
VANSOperator<dim, number>::do_cell_integral_local(
  FECellIntegrator &integrator) const
{
  if (this->enable_hessians_jacobian)
    integrator.evaluate(EvaluationFlags::values | EvaluationFlags::gradients |
                        EvaluationFlags::hessians);
  else
    integrator.evaluate(EvaluationFlags::values | EvaluationFlags::gradients);

  this->do_quadrature_point_operations(integrator);

  integrator.integrate(EvaluationFlags::values | EvaluationFlags::gradients);
}

template <int dim, typename number>
void
VANSOperator<dim, number>::do_quadrature_point_operations(
  FECellIntegrator &integrator) const
{
  const unsigned int cell = integrator.get_current_cell_index();

  // Solid-cell mask (1.0 for fluid lanes, 0.0 for solid lanes).
  VectorizedArray<number> cell_mask(1.0);
  if (this->has_solids)
    {
      AssertIndexRange(cell, this->solid_cell_mask.size());
      cell_mask = this->solid_cell_mask[cell];
    }

  // To identify whether the problem is transient or steady
  bool transient =
    (time_stepping_is_bdf(this->simulation_control->get_assembly_method())) ?
      true :
      false;

  const double kinematic_viscosity =
    this->properties_manager->get_rheology()->get_kinematic_viscosity();

  // Vector for BDF coefficients
  const Vector<double> *bdf_coefs;
  if (transient)
    bdf_coefs = &this->simulation_control->get_bdf_coefficients();

  // Coefficient multiplying the present solution in the BDF time derivative
  const double time_derivative_coefficient = transient ? (*bdf_coefs)[0] : 0.;

  for (const auto q : integrator.quadrature_point_indices())
    {
      // Gather void fraction value and gradient
      auto vf_value    = this->void_fraction(cell, q);
      auto vf_gradient = this->void_fraction_gradient(cell, q);

      Tensor<1, dim, VectorizedArray<number>> source_value;

      // Gather particle-fluid force, will be zero if they have not been
      // been projected or if there are no particles in the simulation.
      auto pf_force_value = this->particle_fluid_force(cell, q);
      auto pf_drag_value  = this->particle_fluid_drag(cell, q);
      auto p_velocity     = this->particle_velocity(cell, q);
      auto beta_momentum_transfer =
        this->momentum_transfer_coefficient(cell, q);

      // Add to source term the particle-fluid force and the  explicit drag
      // force
      source_value = pf_force_value + pf_drag_value;

      // Evaluate source term function if enabled
      VectorizedArray<number> mass_source = 0.;
      if (this->forcing_function)
        {
          source_value += vf_value * this->forcing_terms(cell, q);
          mass_source = this->mass_source_terms(cell, q);
        }

      // Add to source term the dynamic flow control force (zero if not
      // enabled)
      source_value += vf_value * this->beta_force;

      // Gather the original value/gradient
      typename FECellIntegrator::value_type    value = integrator.get_value(q);
      typename FECellIntegrator::gradient_type gradient =
        integrator.get_gradient(q);
      typename FECellIntegrator::gradient_type hessian_diagonal;
      typename FECellIntegrator::hessian_type  hessian;

      // The strong form of the residual requires both the laplacian
      // and the gradient of the divergence of the velocity field. The
      // hessians are only evaluated if they are enabled in the Jacobian. This
      // flag differs from the residual one on the multigrid levels.
      if (this->enable_hessians_jacobian)
        {
          hessian_diagonal = integrator.get_hessian_diagonal(q);
          hessian          = integrator.get_hessian(q);
        }

      // Result value/gradient we will use. The VANS Jacobian (PSPG/SUPG and
      // grad-div) has no term with the hessians of the test functions, so no
      // hessian is submitted.
      typename FECellIntegrator::value_type    value_result;
      typename FECellIntegrator::gradient_type gradient_result;

      // Gather previous values of the velocity and the pressure. The hessian
      // tables of the linearization point are only filled when the hessians
      // are enabled in the Jacobian.
      auto previous_values   = this->nonlinear_previous_values(cell, q);
      auto previous_gradient = this->nonlinear_previous_gradient(cell, q);
      typename FECellIntegrator::gradient_type previous_hessian_diagonal;
      typename FECellIntegrator::hessian_type  previous_hessian;
      if (this->enable_hessians_jacobian)
        {
          previous_hessian_diagonal =
            this->nonlinear_previous_hessian_diagonal(cell, q);
          previous_hessian = this->nonlinear_previous_hessian(cell, q);
        }

      // Add the drag force with the momentum coupling
      for (int d = 0; d < dim; ++d)
        source_value[d] +=
          beta_momentum_transfer * (p_velocity[d] - previous_values[d]);

      Tensor<1, dim + 1, VectorizedArray<number>> previous_time_derivatives;
      if (transient)
        previous_time_derivatives =
          this->time_derivatives_previous_solutions(cell, q);

      // Get stabilization parameter
      const auto tau = this->stabilization_parameter[cell][q];

      // The PSPG and SUPG terms share two strong forms of the momentum
      // equation, which are computed once per quadrature point. The viscous
      // terms are zero when the hessians are disabled.

      // Will contain the strong residual linearized around the previous Newton
      // iterate and applied to the increment (δu, δp):
      // ɛ∂t δu + ɛ(u·∇)δu + ɛ(δu·∇)u + ɛ∇δp - νɛ∆δu - νɛ∇(∇·δu) + βδu + mδu
      Tensor<1, dim, VectorizedArray<number>> linearized_strong_residual;
      // Will contain the strong residual of the previous Newton iterate:
      // ɛ∂t u + ɛ(u·∇)u + ɛ∇p - νɛ∆u - νɛ∇(∇·u) - ɛf - f_pf + mu
      Tensor<1, dim, VectorizedArray<number>> previous_strong_residual;

      // Weak form Jacobian
      value_result[dim] = 0;
      for (int i = 0; i < dim; ++i)
        {
          // Will contain (u·∇)δu + (δu·∇)u
          VectorizedArray<number> linearized_advection = 0.;
          // Will contain (u·∇)u
          VectorizedArray<number> previous_advection = 0.;
          // Will contain ∆δu + ∇(∇·δu)
          VectorizedArray<number> viscous_term = 0.;
          // Will contain ∆u + ∇(∇·u)
          VectorizedArray<number> previous_viscous_term = 0.;
          for (int k = 0; k < dim; ++k)
            {
              // (u·∇)δu + (δu·∇)u
              linearized_advection += gradient[i][k] * previous_values[k] +
                                      previous_gradient[i][k] * value[k];
              // (u·∇)u
              previous_advection +=
                previous_gradient[i][k] * previous_values[k];
              // ∆δu + ∇(∇·δu)
              viscous_term += hessian_diagonal[i][k] + hessian[k][k][i];
              // ∆u + ∇(∇·u)
              previous_viscous_term +=
                previous_hessian_diagonal[i][k] + previous_hessian[k][k][i];
            }

          // ɛ(u·∇)δu + ɛ(δu·∇)u - νɛ∆δu - νɛ∇(∇·δu) + ɛ∇δp + βδu + mδu
          linearized_strong_residual[i] =
            vf_value * (linearized_advection -
                        kinematic_viscosity * viscous_term + gradient[dim][i]) +
            (beta_momentum_transfer + mass_source) * value[i];
          // ɛ(u·∇)u - νɛ∆u - νɛ∇(∇·u) + ɛ∇p - ɛf - f_pf + mu
          previous_strong_residual[i] =
            vf_value * (previous_advection -
                        kinematic_viscosity * previous_viscous_term +
                        previous_gradient[dim][i]) -
            source_value[i] + mass_source * previous_values[i];

          // The first two calculations are assignments (=) instead of sums
          // (+=) since they are the first contributions to the results.
          // ν(∇v,ɛ∇δu)
          gradient_result[i] = kinematic_viscosity * vf_value * gradient[i];
          // -(v,δp∇ɛ)
          value_result[i] = -vf_gradient[i] * value[dim];
          // -(∇·v,ɛδp)
          gradient_result[i][i] += -vf_value * value[dim];
          // +(q,ɛ∇·δu)
          value_result[dim] += vf_value * gradient[i][i];
          // +(q,∇ɛ·δu)
          value_result[dim] += vf_gradient[i] * value[i];
          // +(v, βδu) + (v, mδu)
          value_result[i] += (beta_momentum_transfer + mass_source) * value[i];
          // +(v,ɛ(u·∇)δu + ɛ(δu·∇)u)
          value_result[i] += vf_value * linearized_advection;

          for (int k = 0; k < dim; ++k)
            {
              // ν(∇v,ɛ∇δu^T)
              gradient_result[i][k] +=
                kinematic_viscosity * vf_value * gradient[k][i];
              // ν(v,∇δu^T·∇ɛ) + ν(v,∇δu·∇ɛ)
              value_result[i] += kinematic_viscosity * vf_gradient[k] *
                                 (gradient[k][i] + gradient[i][k]);
            }

          if (transient)
            {
              // Will contain ɛ∂t δu
              const VectorizedArray<number> time_derivative =
                vf_value * time_derivative_coefficient * value[i];
              // +(v,ɛ ∂t δu)
              value_result[i] += time_derivative;
              // +ɛ∂t δu
              linearized_strong_residual[i] += time_derivative;
              // +ɛ∂t u
              previous_strong_residual[i] +=
                vf_value * (time_derivative_coefficient * previous_values[i] +
                            previous_time_derivatives[i]);
            }
        }

      // PSPG Jacobian
      // (ɛ∂t δu + ɛ(u·∇)δu + ɛ(δu·∇)u + ɛ∇δp - νɛ∆δu - νɛ∇(∇·δu) + βδu +
      // mδu)τ∇q
      gradient_result[dim] = tau * linearized_strong_residual;

      // Grad-div stabilization Jacobian
      // (∇·v,γ(ɛ∇·δu+δu·∇ɛ))
      if (cfd_dem_parameters.grad_div == true)
        {
          // Will contain the linearized continuity equation: ɛ∇·δu + δu·∇ɛ
          VectorizedArray<number> continuity = 0.;
          // ɛ∇·δu + δu·∇ɛ
          for (int k = 0; k < dim; ++k)
            continuity += vf_value * gradient[k][k] + value[k] * vf_gradient[k];

          // Will contain γ(ɛ∇·δu + δu·∇ɛ)
          const VectorizedArray<number> grad_div_term =
            grad_div_gamma(cell, q) * continuity;
          // +(∇·v,γ(ɛ∇·δu + δu·∇ɛ))
          for (int i = 0; i < dim; ++i)
            gradient_result[i][i] += grad_div_term;
        }

      // SUPG Jacobian
      for (int i = 0; i < dim; ++i)
        {
          const VectorizedArray<number> tau_linearized_strong_residual =
            tau * linearized_strong_residual[i];
          const VectorizedArray<number> tau_previous_strong_residual =
            tau * previous_strong_residual[i];
          for (int k = 0; k < dim; ++k)
            {
              // Part 1
              // +(ɛ∂t δu + ɛ(u·∇)δu + ɛ(δu·∇)u + ɛ∇δp - νɛ∆δu - νɛ∇(∇·δu) + βδu
              // + mδu)τ(u·∇)v
              // Part 2
              // +(ɛ∂t u + ɛ(u·∇)u + ɛ∇p - νɛ∆u - νɛ∇(∇·u) - ɛf - f_pf +
              // mu)τ(δu·∇)v
              gradient_result[i][k] +=
                tau_linearized_strong_residual * previous_values[k] +
                tau_previous_strong_residual * value[k];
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
}

/**
 * Calculates the residual of the VANS equations (model A), with the same
 * notation as the Jacobian above. The expressions calculated in this cell
 * integral are:
 * (q, ∂tɛ) + (q, ɛ ∇·u) + (q, u·∇ɛ) - (q, m) (Continuity equation)
 * \+(v,ɛ∂t u) + (v,ɛ(u·∇)u) + (v, mu) - (∇·v,ɛp) - (v,p∇ɛ)
 * \+ ν(∇v,ɛ∇u) + ν(∇v,ɛ∇u^T) + ν(v,∇u·∇ɛ) + ν(v,∇u^T·∇ɛ)
 * \- (v, f_pf) - (v,ɛf) (Weak form of VANS),
 * plus two additional terms in the case of SUPG-PSPG stabilization:
 * \+ (ɛ∂t u + ɛ(u·∇)u + mu + ɛ∇p - νɛ∆u - νɛ∇(∇·u) - f_pf - ɛf)τ∇q
 * (PSPG term)
 * \+ (ɛ∂t u + ɛ(u·∇)u + mu + ɛ∇p - νɛ∆u - νɛ∇(∇·u) - f_pf - ɛf)τ(u·∇)v
 * (SUPG term),
 * and in the case of additional grad-div stabilization:
 * \+ (∇·v,γ(∂tɛ+ɛ∇·u+u·∇ɛ-m)) (grad-div term)
 */
template <int dim, typename number>
void
VANSOperator<dim, number>::local_evaluate_residual(
  const MatrixFree<dim, number>               &matrix_free,
  VectorType                                  &dst,
  const VectorType                            &src,
  const std::pair<unsigned int, unsigned int> &range) const
{
  FECellIntegrator integrator(matrix_free);

  const double kinematic_viscosity =
    this->properties_manager->get_rheology()->get_kinematic_viscosity();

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
          Assert(cell < this->solid_cell_mask.size(),
                 ExcDimensionMismatch(cell, this->solid_cell_mask.size()));
          cell_mask = this->solid_cell_mask[cell];
        }

      // To identify whether the problem is transient or steady
      bool transient = (time_stepping_is_bdf(
                         this->simulation_control->get_assembly_method())) ?
                         true :
                         false;

      // Vector for BDF coefficients
      const Vector<double> *bdf_coefs;
      if (transient)
        bdf_coefs = &this->simulation_control->get_bdf_coefficients();

      // Coefficient multiplying the present solution in the BDF time
      // derivative
      const double time_derivative_coefficient =
        transient ? (*bdf_coefs)[0] : 0.;

      for (const auto q : integrator.quadrature_point_indices())
        {
          // Gather particle-fluid force and drag force, will be zero if they
          // have not been gathered.
          auto pf_force_value = this->particle_fluid_force(cell, q);
          auto pf_drag_value  = this->particle_fluid_drag(cell, q);
          auto p_velocity     = this->particle_velocity(cell, q);
          auto beta_momentum_transfer =
            this->momentum_transfer_coefficient(cell, q);

          // Add the particle-fluid force and the explicit drag
          Tensor<1, dim, VectorizedArray<number>> source_value =
            pf_force_value + pf_drag_value;

          // Gather void fraction value and gradient
          auto vf_value    = this->void_fraction(cell, q);
          auto vf_gradient = this->void_fraction_gradient(cell, q);
          auto vf_time_derivative =
            this->time_derivative_void_fraction(cell, q);

          // Evaluate source term function if enabled
          VectorizedArray<number> mass_source = 0.;
          if (this->forcing_function)
            {
              source_value += this->forcing_terms(cell, q) * vf_value;
              mass_source = this->mass_source_terms(cell, q);
            }

          // Add to source term the dynamic flow control force (zero if
          // not enabled)
          source_value += this->beta_force * vf_value;

          // Gather the original value/gradient
          typename FECellIntegrator::value_type value = integrator.get_value(q);
          typename FECellIntegrator::gradient_type gradient =
            integrator.get_gradient(q);
          typename FECellIntegrator::gradient_type hessian_diagonal;
          typename FECellIntegrator::hessian_type  hessian;

          // Add the implicit drag force with the momentum coupling
          for (int d = 0; d < dim; ++d)
            source_value[d] +=
              beta_momentum_transfer * (p_velocity[d] - value[d]);

          // The strong form of the residual requires both the laplacian
          // and the gradient of the divergence of the velocity field.
          if (this->enable_hessians_residual)
            {
              hessian_diagonal = integrator.get_hessian_diagonal(q);
              hessian          = integrator.get_hessian(q);
            }

          // Time derivatives of previous solutions
          Tensor<1, dim + 1, VectorizedArray<number>> previous_time_derivatives;
          if (transient)
            previous_time_derivatives =
              this->time_derivatives_previous_solutions(cell, q);

          // Get stabilization parameter
          const auto tau = this->stabilization_parameter[cell][q];

          // Result value/gradient we will use. The VANS residual (PSPG/SUPG
          // and grad-div) has no term with the hessians of the test functions,
          // so no hessian is submitted.
          typename FECellIntegrator::value_type    value_result;
          typename FECellIntegrator::gradient_type gradient_result;

          // +(q,∂t ɛ)
          value_result[dim] = vf_time_derivative;

          // -(q,m)
          value_result[dim] -= mass_source;

          // The PSPG and SUPG terms share the strong residual of the momentum
          // equation, which is computed once per quadrature point. The viscous
          // terms are zero when the hessians are disabled.

          // Will contain the strong residual of the momentum equation:
          // ɛ∂t u + ɛ(u·∇)u + mu + ɛ∇p - νɛ∆u - νɛ∇(∇·u) - f_pf - ɛf
          Tensor<1, dim, VectorizedArray<number>> strong_residual;

          // Weak form
          for (int i = 0; i < dim; ++i)
            {
              // Will contain (u·∇)u
              VectorizedArray<number> advection = 0.;
              // Will contain ∆u + ∇(∇·u)
              VectorizedArray<number> viscous_term = 0.;
              for (int k = 0; k < dim; ++k)
                {
                  // (u·∇)u
                  advection += gradient[i][k] * value[k];
                  // ∆u + ∇(∇·u)
                  viscous_term += hessian_diagonal[i][k] + hessian[k][k][i];
                }

              // ɛ(u·∇)u - νɛ∆u - νɛ∇(∇·u) + ɛ∇p - f_pf - ɛf + mu
              strong_residual[i] =
                vf_value * (advection - kinematic_viscosity * viscous_term +
                            gradient[dim][i]) -
                source_value[i] + mass_source * value[i];

              // ν(∇v,ɛ∇u)
              gradient_result[i] = kinematic_viscosity * vf_value * gradient[i];

              // -(∇·v,ɛp)
              gradient_result[i][i] += -vf_value * value[dim];

              // -(v,f_pf + ɛf)
              value_result[i] = -source_value[i];

              // -(v,p∇ɛ)
              value_result[i] += -vf_gradient[i] * value[dim];

              // +(v,mu)
              value_result[i] += mass_source * value[i];

              // +(v,ɛ(u·∇)u)
              value_result[i] += vf_value * advection;

              if (transient)
                {
                  // Will contain ɛ∂t u
                  const VectorizedArray<number> time_derivative =
                    vf_value * (time_derivative_coefficient * value[i] +
                                previous_time_derivatives[i]);
                  // +(v,ɛ∂t u)
                  value_result[i] += time_derivative;
                  // +ɛ∂t u
                  strong_residual[i] += time_derivative;
                }

              // +(q,ɛ∇·u)
              value_result[dim] += vf_value * gradient[i][i];
              // +(q,∇ɛ·u)
              value_result[dim] += value[i] * vf_gradient[i];

              for (int k = 0; k < dim; ++k)
                {
                  // ν(v,∇u·∇ɛ) + ν(v,∇u^T·∇ɛ)
                  value_result[i] += kinematic_viscosity * vf_gradient[k] *
                                     (gradient[i][k] + gradient[k][i]);

                  // ν(∇v,ɛ∇u^T)
                  gradient_result[i][k] +=
                    kinematic_viscosity * vf_value * gradient[k][i];
                }
            }

          // PSPG term
          // (ɛ∂t u + ɛ(u·∇)u + mu + ɛ∇p - νɛ∆u - νɛ∇(∇·u) - f_pf - ɛf)·τ∇q
          gradient_result[dim] = tau * strong_residual;

          // Grad-div stabilization
          // (∇·v,γ(∂tɛ+ɛ∇·u+u·∇ɛ-m))
          if (cfd_dem_parameters.grad_div == true)
            {
              // Will contain the strong form of the continuity equation:
              // ∂tɛ + ɛ∇·u + u·∇ɛ - m
              // ∂tɛ - m
              auto continuity_residual = vf_time_derivative - mass_source;
              // +ɛ∇·u + u·∇ɛ
              for (int k = 0; k < dim; ++k)
                continuity_residual +=
                  vf_value * gradient[k][k] + value[k] * vf_gradient[k];

              // +(∇·v,γ(∂tɛ + ɛ∇·u + u·∇ɛ - m))
              for (int i = 0; i < dim; ++i)
                gradient_result[i][i] +=
                  grad_div_gamma(cell, q) * continuity_residual;
            }

          // SUPG term
          // (ɛ∂t u + ɛ(u·∇)u + mu + ɛ∇p - νɛ∆u - νɛ∇(∇·u) - f_pf -
          // ɛf)τ(u·∇)v
          for (int i = 0; i < dim; ++i)
            {
              const VectorizedArray<number> tau_strong_residual =
                tau * strong_residual[i];
              for (int k = 0; k < dim; ++k)
                gradient_result[i][k] += tau_strong_residual * value[k];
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

template class VANSOperator<2, double>;
template class VANSOperator<3, double>;
template class VANSOperator<2, float>;
template class VANSOperator<3, float>;
