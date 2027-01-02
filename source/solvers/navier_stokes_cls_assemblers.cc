// SPDX-FileCopyrightText: Copyright (c) 2021-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/bdf.h>

#include <solvers/navier_stokes_cls_assemblers.h>
#include <solvers/stabilization.h>

#include <utility>

template <int dim>
void
GLSNavierStokesCLSAssemblerCore<dim>::assemble_matrix(
  const NavierStokesScratchData<dim>   &scratch_data,
  StabilizedMethodsTensorCopyData<dim> &copy_data)
{
  const std::vector<double> &viscosity_for_stabilization_vector =
    scratch_data.dynamic_viscosity_for_stabilization;

  // Loop and quadrature information
  const auto        &JxW_vec    = scratch_data.JxW;
  const unsigned int n_q_points = scratch_data.n_q_points;
  const unsigned int n_dofs     = scratch_data.n_dofs;
  const double       h          = scratch_data.cell_size;

  // Copy data elements
  auto &strong_residual_vec = copy_data.strong_residual;
  auto &strong_jacobian_vec = copy_data.strong_jacobian;
  auto &local_matrix        = copy_data.local_matrix;

  // Time steps and inverse time steps which is used for stabilization constant
  std::vector<double> time_steps_vector =
    this->simulation_control->get_time_steps_vector();
  const double dt  = time_steps_vector[0];
  const double sdt = 1. / dt;

  Assert(scratch_data.properties_manager.density_is_constant(),
         RequiresConstantDensity(
           "GLSNavierStokesCLSAssemblerCore<dim>::assemble_matrix"));

  // Loop over the quadrature points
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      // Gather into local variables the relevant fields
      const Tensor<1, dim> velocity = scratch_data.velocity_values[q];
      const Tensor<2, dim> velocity_gradient =
        scratch_data.velocity_gradients[q];
      const Tensor<1, dim> velocity_laplacian =
        scratch_data.velocity_laplacians[q];
      const Tensor<3, dim> &velocity_hessian =
        scratch_data.velocity_hessians[q];

      // From hessian, calculate grad (div (u)) term needed for CLS problems
      Tensor<1, dim> grad_div_velocity;
      for (int d = 0; d < dim; ++d)
        {
          for (int k = 0; k < dim; ++k)
            {
              // hessian[c][i][j] is the (i,j)th component of the matrix of
              // second derivatives of the cth vector component of the vector
              // field at quadrature point q of the current cell
              grad_div_velocity[d] += velocity_hessian[k][d][k];
            }
        }

      const Tensor<1, dim> pressure_gradient =
        scratch_data.pressure_gradients[q];

      // Forcing term
      Tensor<1, dim> force = scratch_data.force[q];

      // Calculation of the magnitude of the velocity for the
      // stabilization parameter
      const double u_mag = std::max(velocity.norm(), 1e-12);

      // Store JxW in local variable for faster access;
      const double JxW = JxW_vec[q];

      // Calculation of the equivalent properties at the quadrature point
      double       density_eq           = scratch_data.density[q];
      const double dynamic_viscosity_eq = scratch_data.dynamic_viscosity[q];

      // Calculation of the GLS stabilization parameter. The
      // stabilization parameter used is different if the simulation
      // is steady or unsteady. In the unsteady case it includes the
      // value of the time step
      const double tau =
        this->simulation_control->get_assembly_method() ==
            Parameters::SimulationControl::TimeSteppingMethod::steady ?
          calculate_navier_stokes_gls_tau_steady(
            u_mag, viscosity_for_stabilization_vector[q] / density_eq, h) :
          calculate_navier_stokes_gls_tau_transient(
            u_mag, viscosity_for_stabilization_vector[q] / density_eq, h, sdt);

      // Calculate the strong residual for GLS stabilization.
      // According to the mathematical formulation, the viscosity jump term
      // (-dynamic_viscosity_jump * (shear_rate * filtered_phase_gradient))
      // should be included. However, it is ill-posed for phase change cases
      // where the solid is represented by a highly viscous fluid. Hence, we
      // don't consider this term in the current formulation.
      auto strong_residual = density_eq * velocity_gradient * velocity +
                             pressure_gradient -
                             dynamic_viscosity_eq * velocity_laplacian -
                             dynamic_viscosity_eq * grad_div_velocity -
                             density_eq * force + strong_residual_vec[q];
      /*- dynamic_viscosity_jump * (shear_rate * filtered_phase_gradient);*/


      std::vector<Tensor<1, dim>> grad_phi_u_j_x_velocity(n_dofs);
      std::vector<Tensor<1, dim>> velocity_gradient_x_phi_u_j(n_dofs);

      // Pressure scaling factor
      const double pressure_scaling_factor =
        scratch_data.pressure_scaling_factor;

      // We loop over the column first to prevent recalculation
      // of the strong jacobian in the inner loop
      for (unsigned int j = 0; j < n_dofs; ++j)
        {
          const auto &phi_u_j           = scratch_data.phi_u[q][j];
          const auto &grad_phi_u_j      = scratch_data.grad_phi_u[q][j];
          const auto &laplacian_phi_u_j = scratch_data.laplacian_phi_u[q][j];

          const auto &grad_phi_p_j =
            scratch_data.grad_phi_p[q][j] * pressure_scaling_factor;

          strong_jacobian_vec[q][j] +=
            (density_eq * velocity_gradient * phi_u_j +
             density_eq * grad_phi_u_j * velocity + grad_phi_p_j -
             dynamic_viscosity_eq * laplacian_phi_u_j);

          // Store these temporary products in auxiliary variables for speed
          grad_phi_u_j_x_velocity[j]     = grad_phi_u_j * velocity;
          velocity_gradient_x_phi_u_j[j] = velocity_gradient * phi_u_j;
        }

      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const int component_i = scratch_data.components[i];

          const auto &phi_u_i      = scratch_data.phi_u[q][i];
          const auto &grad_phi_u_i = scratch_data.grad_phi_u[q][i];
          const auto &div_phi_u_i  = scratch_data.div_phi_u[q][i];
          const auto &phi_p_i      = scratch_data.phi_p[q][i];
          const auto &grad_phi_p_i = scratch_data.grad_phi_p[q][i];

          // Store these temporary products in auxiliary variables for speed
          const auto grad_phi_u_i_x_velocity = grad_phi_u_i * velocity;
          const auto strong_residual_x_grad_phi_u_i =
            strong_residual * grad_phi_u_i;

          for (unsigned int j = 0; j < n_dofs; ++j)
            {
              const int component_j = scratch_data.components[j];

              const auto &phi_u_j = scratch_data.phi_u[q][j];

              const auto &phi_p_j =
                scratch_data.phi_p[q][j] * pressure_scaling_factor;

              const auto &strong_jac = strong_jacobian_vec[q][j];

              double local_matrix_ij =
                component_j == dim ? -div_phi_u_i * phi_p_j : 0;

              if (component_i == dim)
                {
                  const auto &div_phi_u_j = scratch_data.div_phi_u[q][j];

                  local_matrix_ij += phi_p_i * div_phi_u_j;

                  local_matrix_ij +=
                    tau / density_eq * (strong_jac * grad_phi_p_i);
                }

              if (component_i < dim && component_j < dim)
                {
                  const auto &grad_phi_u_j = scratch_data.grad_phi_u[q][j];

                  // The gradient of a shape function only has one non-zero row,
                  // the row of its component.
                  local_matrix_ij +=
                    dynamic_viscosity_eq *
                      (grad_phi_u_j[component_j][component_i] *
                       grad_phi_u_i[component_i][component_j]) +
                    density_eq * velocity_gradient_x_phi_u_j[j] * phi_u_i +
                    density_eq * grad_phi_u_j_x_velocity[j] * phi_u_i;

                  if (component_i == component_j)
                    {
                      local_matrix_ij +=
                        dynamic_viscosity_eq *
                        (grad_phi_u_j[component_j] * grad_phi_u_i[component_i]);
                    }
                }

              if (component_i < dim)
                {
                  // Jacobian is currently incomplete
                  if (SUPG)
                    {
                      local_matrix_ij +=
                        tau * (strong_jac * grad_phi_u_i_x_velocity +
                               strong_residual_x_grad_phi_u_i * phi_u_j);
                    }
                }
              local_matrix_ij *= JxW;
              local_matrix(i, j) += local_matrix_ij;
            }
        }
    }
}


template <int dim>
void
GLSNavierStokesCLSAssemblerCore<dim>::assemble_rhs(
  const NavierStokesScratchData<dim>   &scratch_data,
  StabilizedMethodsTensorCopyData<dim> &copy_data)
{
  const std::vector<double> &viscosity_for_stabilization_vector =
    scratch_data.dynamic_viscosity_for_stabilization;
  // Loop and quadrature information
  const auto        &JxW_vec    = scratch_data.JxW;
  const unsigned int n_q_points = scratch_data.n_q_points;
  const unsigned int n_dofs     = scratch_data.n_dofs;
  const double       h          = scratch_data.cell_size;

  // Copy data elements
  auto &strong_residual_vec = copy_data.strong_residual;
  auto &local_rhs           = copy_data.local_rhs;

  // Time steps and inverse time steps which is used for stabilization constant
  std::vector<double> time_steps_vector =
    this->simulation_control->get_time_steps_vector();
  const double dt  = time_steps_vector[0];
  const double sdt = 1. / dt;

  Assert(scratch_data.properties_manager.density_is_constant(),
         RequiresConstantDensity(
           "GLSNavierStokesCLSAssemblerCore<dim>::assemble_rhs"));

  // Loop over the quadrature points
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      // Velocity
      const Tensor<1, dim> velocity    = scratch_data.velocity_values[q];
      const double velocity_divergence = scratch_data.velocity_divergences[q];
      const Tensor<2, dim> velocity_gradient =
        scratch_data.velocity_gradients[q];
      const Tensor<1, dim> velocity_laplacian =
        scratch_data.velocity_laplacians[q];


      const Tensor<3, dim> &velocity_hessian =
        scratch_data.velocity_hessians[q];
      // From hessian, calculate grad (div (u)) term needed for CLS problems
      Tensor<1, dim> grad_div_velocity;
      for (int d = 0; d < dim; ++d)
        {
          for (int k = 0; k < dim; ++k)
            {
              // hessian[c][i][j] is the (i,j)th component of the matrix of
              // second derivatives of the cth vector component of the vector
              // field at quadrature point q of the current cell
              grad_div_velocity[d] += velocity_hessian[k][d][k];
            }
        }

      // Calculate shear rate
      const Tensor<2, dim> shear_rate =
        velocity_gradient + transpose(velocity_gradient);

      // Pressure
      const double         pressure = scratch_data.pressure_values[q];
      const Tensor<1, dim> pressure_gradient =
        scratch_data.pressure_gradients[q];

      // Forcing term
      Tensor<1, dim> force = scratch_data.force[q];

      // Calculation of the magnitude of the
      // velocity for the stabilization parameter
      const double u_mag = std::max(velocity.norm(), 1e-12);

      // Store JxW in local variable for faster access;
      const double JxW = JxW_vec[q];

      // Calculation of the equivalent properties at the quadrature point
      double       density_eq           = scratch_data.density[q];
      const double dynamic_viscosity_eq = scratch_data.dynamic_viscosity[q];

      // Calculation of the GLS stabilization parameter. The
      // stabilization parameter used is different if the simulation
      // is steady or unsteady. In the unsteady case it includes the
      // value of the time step
      const double tau =
        this->simulation_control->get_assembly_method() ==
            Parameters::SimulationControl::TimeSteppingMethod::steady ?
          calculate_navier_stokes_gls_tau_steady(
            u_mag, viscosity_for_stabilization_vector[q] / density_eq, h) :
          calculate_navier_stokes_gls_tau_transient(
            u_mag, viscosity_for_stabilization_vector[q] / density_eq, h, sdt);


      // Calculate the strong residual for GLS stabilization.
      // According to the mathematical formulation, the viscosity jump term
      // (-dynamic_viscosity_jump * (shear_rate * filtered_phase_gradient))
      // should be included. However, it is ill-posed for phase change cases
      // where the solid is represented by a highly viscous fluid. Hence, we
      // don't consider this term in the current formulation.
      auto strong_residual = density_eq * velocity_gradient * velocity +
                             pressure_gradient -
                             dynamic_viscosity_eq * velocity_laplacian -
                             dynamic_viscosity_eq * grad_div_velocity -
                             density_eq * force + strong_residual_vec[q];
      /*- dynamic_viscosity_jump * (shear_rate * filtered_phase_gradient);*/

      // Assembly of the right-hand side
      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const int component_i = scratch_data.components[i];

          const auto phi_u_i      = scratch_data.phi_u[q][i];
          const auto grad_phi_u_i = scratch_data.grad_phi_u[q][i];
          const auto phi_p_i      = scratch_data.phi_p[q][i];
          const auto grad_phi_p_i = scratch_data.grad_phi_p[q][i];
          const auto div_phi_u_i  = scratch_data.div_phi_u[q][i];


          // Navier-Stokes Residual
          // Momentum
          local_rhs(i) +=
            (-dynamic_viscosity_eq * scalar_product(shear_rate, grad_phi_u_i) -
             density_eq * velocity_gradient * velocity * phi_u_i +
             pressure * div_phi_u_i + density_eq * force * phi_u_i) *
            JxW;

          if (component_i == dim)
            {
              // Continuity
              local_rhs(i) += -(velocity_divergence * phi_p_i) * JxW;

              // PSPG GLS term
              local_rhs(i) +=
                -tau / density_eq * (strong_residual * grad_phi_p_i) * JxW;
            }
          // SUPG GLS term
          if (SUPG)
            {
              local_rhs(i) +=
                -tau * (strong_residual * (grad_phi_u_i * velocity)) * JxW;
            }
        }
    }
}

template class GLSNavierStokesCLSAssemblerCore<2>;
template class GLSNavierStokesCLSAssemblerCore<3>;


template <int dim>
void
GLSNavierStokesCLSAssemblerBDF<dim>::assemble_matrix(
  const NavierStokesScratchData<dim>   &scratch_data,
  StabilizedMethodsTensorCopyData<dim> &copy_data)
{
  // Loop and quadrature information
  const auto        &JxW        = scratch_data.JxW;
  const unsigned int n_q_points = scratch_data.n_q_points;
  const unsigned int n_dofs     = scratch_data.n_dofs;

  // Copy data elements
  auto &strong_residual = copy_data.strong_residual;
  auto &strong_jacobian = copy_data.strong_jacobian;
  auto &local_matrix    = copy_data.local_matrix;

  // Time stepping information
  const auto method = this->simulation_control->get_assembly_method();
  // Vector for the BDF coefficients
  const Vector<double> &bdf_coefs =
    this->simulation_control->get_bdf_coefficients();
  std::vector<Tensor<1, dim>> velocity(1 +
                                       number_of_previous_solutions(method));

  // Loop over the quadrature points
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      velocity[0] = scratch_data.velocity_values[q];
      for (unsigned int p = 0; p < number_of_previous_solutions(method); ++p)
        velocity[p + 1] = scratch_data.previous_velocity_values[p][q];

      const double density = scratch_data.density[q];

      for (unsigned int p = 0; p < number_of_previous_solutions(method) + 1;
           ++p)
        {
          strong_residual[q] += density * bdf_coefs[p] * velocity[p];
        }

      for (unsigned int j = 0; j < n_dofs; ++j)
        {
          strong_jacobian[q][j] +=
            density * bdf_coefs[0] * scratch_data.phi_u[q][j];
        }


      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const unsigned int component_i = scratch_data.components[i];

          // The time derivative only acts on the velocity
          if (std::cmp_equal(component_i, dim))
            continue;

          const double mass_i = scratch_data.phi_u[q][i][component_i] *
                                density * bdf_coefs[0] * JxW[q];

          for (unsigned int j = 0; j < n_dofs; ++j)
            {
              if (scratch_data.components[j] == component_i)
                local_matrix(i, j) +=
                  scratch_data.phi_u[q][j][component_i] * mass_i;
            }
        }
    }
}

template <int dim>
void
GLSNavierStokesCLSAssemblerBDF<dim>::assemble_rhs(
  const NavierStokesScratchData<dim>   &scratch_data,
  StabilizedMethodsTensorCopyData<dim> &copy_data)
{
  // Loop and quadrature information
  const auto        &JxW        = scratch_data.JxW;
  const unsigned int n_q_points = scratch_data.n_q_points;
  const unsigned int n_dofs     = scratch_data.n_dofs;

  // Copy data elements
  auto &strong_residual = copy_data.strong_residual;
  auto &local_rhs       = copy_data.local_rhs;

  // Time stepping information
  const auto method = this->simulation_control->get_assembly_method();
  // Vector for the BDF coefficients
  const Vector<double> &bdf_coefs =
    this->simulation_control->get_bdf_coefficients();
  std::vector<Tensor<1, dim>> velocity(1 +
                                       number_of_previous_solutions(method));

  // Loop over the quadrature points
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      velocity[0] = scratch_data.velocity_values[q];
      for (unsigned int p = 0; p < number_of_previous_solutions(method); ++p)
        velocity[p + 1] = scratch_data.previous_velocity_values[p][q];

      const double density = scratch_data.density[q];

      for (unsigned int p = 0; p < number_of_previous_solutions(method) + 1;
           ++p)
        {
          strong_residual[q] += (density * bdf_coefs[p] * velocity[p]);
        }


      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const auto phi_u_i     = scratch_data.phi_u[q][i];
          double     local_rhs_i = 0;
          for (unsigned int p = 0; p < number_of_previous_solutions(method) + 1;
               ++p)
            {
              local_rhs_i -= density * bdf_coefs[p] * (velocity[p] * phi_u_i);
            }
          local_rhs(i) += local_rhs_i * JxW[q];
        }
    }
}

template class GLSNavierStokesCLSAssemblerBDF<2>;
template class GLSNavierStokesCLSAssemblerBDF<3>;


template <int dim>
void
PhaseChangeDarcyCLSAssembler<dim>::assemble_matrix(
  const NavierStokesScratchData<dim>   &scratch_data,
  StabilizedMethodsTensorCopyData<dim> &copy_data)
{
  // Loop and quadrature information
  const auto        &JxW_vec        = scratch_data.JxW;
  const unsigned int n_q_points     = scratch_data.n_q_points;
  const unsigned int n_dofs         = scratch_data.n_dofs;
  const auto        &velocities     = scratch_data.velocity_values;
  const auto        &temperatures   = scratch_data.temperature_values;
  const auto        &densities_0    = scratch_data.density_0;
  const auto        &densities_1    = scratch_data.density_1;
  const auto        &filtered_phase = scratch_data.filtered_phase_values;

  auto &local_matrix    = copy_data.local_matrix;
  auto &strong_residual = copy_data.strong_residual;
  auto &strong_jacobian = copy_data.strong_jacobian;

  const unsigned int  number_of_fluids = phase_change_parameters_vector.size();
  std::vector<double> liquid_fractions(number_of_fluids);
  std::vector<double> darcy_penalties(number_of_fluids);
  // Loop over the quadrature points
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      // Store JxW in local variable for faster access;
      const double JxW = JxW_vec[q];
      // Current temperature and density values
      double current_temperature = temperatures[q];
      double current_density_0   = densities_0[q];
      double current_density_1   = densities_1[q];
      // Loop to calculate the liquid fraction and Darcy permeability of each
      // fluid. Calculated Darcy permeability coefficients depend on the
      // temperature and material (fluid) properties. A min(max) approach is
      // used to calculate the liquid fractions avoiding if conditions.
      for (unsigned int p = 0; p < number_of_fluids; p++)
        {
          liquid_fractions[p] =
            std::min(1.,
                     std::max((current_temperature -
                               phase_change_parameters_vector[p].T_solidus) /
                                (phase_change_parameters_vector[p].T_liquidus -
                                 phase_change_parameters_vector[p].T_solidus),
                              0.));
          darcy_penalties[p] =
            phase_change_parameters_vector[p].penalty_l * liquid_fractions[p] +
            (1. - liquid_fractions[p]) *
              phase_change_parameters_vector[p].penalty_s;
        }

      // For a CLS two-fluid system, the global Darcy permeability coefficient
      // takes into account the phase change parameters in both fluids.
      // If enabled,we also multiply by density.
      const double darcy_penalty =
        (enable_darcy_multiply_by_density) ?
          ((1 - filtered_phase[q]) * darcy_penalties[0] * current_density_0) +
            (filtered_phase[q] * darcy_penalties[1] * current_density_1) :
          ((1 - filtered_phase[q]) * darcy_penalties[0]) +
            (filtered_phase[q] * darcy_penalties[1]);

      strong_residual[q] += darcy_penalty * velocities[q];

      for (unsigned int j = 0; j < n_dofs; ++j)
        {
          strong_jacobian[q][j] += darcy_penalty * scratch_data.phi_u[q][j];
        }

      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const auto &phi_u_i = scratch_data.phi_u[q][i];
          for (unsigned int j = 0; j < n_dofs; ++j)
            {
              const auto &phi_u_j = scratch_data.phi_u[q][j];
              local_matrix(i, j) += darcy_penalty * phi_u_i * phi_u_j * JxW;
            }
        }
    }
}

template <int dim>
void
PhaseChangeDarcyCLSAssembler<dim>::assemble_rhs(
  const NavierStokesScratchData<dim>   &scratch_data,
  StabilizedMethodsTensorCopyData<dim> &copy_data)
{
  // Loop and quadrature information
  const auto        &JxW_vec        = scratch_data.JxW;
  const unsigned int n_q_points     = scratch_data.n_q_points;
  const unsigned int n_dofs         = scratch_data.n_dofs;
  const auto        &velocities     = scratch_data.velocity_values;
  const auto        &temperatures   = scratch_data.temperature_values;
  const auto        &densities_0    = scratch_data.density_0;
  const auto        &densities_1    = scratch_data.density_1;
  const auto        &filtered_phase = scratch_data.filtered_phase_values;

  auto &local_rhs       = copy_data.local_rhs;
  auto &strong_residual = copy_data.strong_residual;

  const unsigned int  number_of_fluids = phase_change_parameters_vector.size();
  std::vector<double> liquid_fractions(number_of_fluids);
  std::vector<double> darcy_penalties(number_of_fluids);

  // Loop over the quadrature points
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      // Store JxW in local variable for faster access;
      const double JxW = JxW_vec[q];
      // Current temperature and density values
      double current_temperature = temperatures[q];
      double current_density_0   = densities_0[q];
      double current_density_1   = densities_1[q];

      // Loop to calculate the liquid fraction and Darcy permeability of each
      // fluid. Calculated Darcy penalty coefficients depend on the
      // temperature and material (fluid) properties. A min(max) approach is
      // used to calculate the liquid fractions avoiding if conditions.
      for (unsigned int p = 0; p < number_of_fluids; p++)
        {
          liquid_fractions[p] =
            std::min(1.,
                     std::max((current_temperature -
                               phase_change_parameters_vector[p].T_solidus) /
                                (phase_change_parameters_vector[p].T_liquidus -
                                 phase_change_parameters_vector[p].T_solidus),
                              0.));
          darcy_penalties[p] =
            phase_change_parameters_vector[p].penalty_l * liquid_fractions[p] +
            (1. - liquid_fractions[p]) *
              phase_change_parameters_vector[p].penalty_s;
        }

      // For a CLS two-fluid system, the global Darcy permeability coefficient
      // takes into account the phase change parameters in both fluids.
      // If enabled,we also multiply by density.
      const double darcy_penalty =
        (enable_darcy_multiply_by_density) ?
          ((1 - filtered_phase[q]) * darcy_penalties[0] * current_density_0) +
            (filtered_phase[q] * darcy_penalties[1] * current_density_1) :
          ((1 - filtered_phase[q]) * darcy_penalties[0]) +
            (filtered_phase[q] * darcy_penalties[1]);

      strong_residual[q] += darcy_penalty * velocities[q];

      // Assembly of the right-hand side
      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const auto phi_u_i = scratch_data.phi_u[q][i];

          // Laplacian on the velocity terms
          local_rhs(i) -= darcy_penalty * velocities[q] * phi_u_i * JxW;
        }
    }
}

template class PhaseChangeDarcyCLSAssembler<2>;
template class PhaseChangeDarcyCLSAssembler<3>;


template <int dim>
void
PhaseChangeCarmanKozenyCLSAssembler<dim>::assemble_matrix(
  const NavierStokesScratchData<dim>   &scratch_data,
  StabilizedMethodsTensorCopyData<dim> &copy_data)
{
  // Loop and quadrature information
  const auto        &JxW_vec             = scratch_data.JxW;
  const unsigned int n_q_points          = scratch_data.n_q_points;
  const unsigned int n_dofs              = scratch_data.n_dofs;
  const auto        &velocities          = scratch_data.velocity_values;
  const auto        &temperatures        = scratch_data.temperature_values;
  const auto &dynamic_viscosity_values_0 = scratch_data.dynamic_viscosity_0;
  const auto &dynamic_viscosity_values_1 = scratch_data.dynamic_viscosity_1;
  const auto &filtered_phase             = scratch_data.filtered_phase_values;

  auto &local_matrix    = copy_data.local_matrix;
  auto &strong_residual = copy_data.strong_residual;
  auto &strong_jacobian = copy_data.strong_jacobian;

  const unsigned int  number_of_fluids = phase_change_parameters_vector.size();
  std::vector<double> liquid_fraction_factors(number_of_fluids);

  // Loop over the quadrature points
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      // Store JxW in local variable for faster access;
      const double JxW = JxW_vec[q];

      // Current temperature and dynamic viscosity values
      double temperature         = temperatures[q];
      double dynamic_viscosity_0 = dynamic_viscosity_values_0[q];
      double dynamic_viscosity_1 = dynamic_viscosity_values_1[q];

      // Compute the liquid fraction and compute penalty term
      for (unsigned int p = 0; p < number_of_fluids; p++)
        {
          // Skip to next fluid if there is no phase change
          if (!fluid_has_phase_change[p])
            {
              liquid_fraction_factors[p] = 0;
              continue;
            }

          // Compute the liquid fraction
          double liquid_fraction =
            (std::min(1.,
                      std::max((temperature -
                                phase_change_parameters_vector[p].T_solidus) /
                                 (phase_change_parameters_vector[p].T_liquidus -
                                  phase_change_parameters_vector[p].T_solidus),
                               0.)));

          // Pre-compute the denominator inverse
          double denominator_inv =
            1 / (Utilities::fixed_power<3>(liquid_fraction) +
                 carman_kozeny_tolerance[p]);

          // Compute liquid fraction factor (1-alpha_{i_l})^2 * (alpha_{i,l}^3 +
          // tol)^{-1}
          liquid_fraction_factors[p] =
            Utilities::fixed_power<2>(1 - liquid_fraction) * denominator_inv;
        }

      // For a CLS two-fluid system, the global Carman-Kozeny penalty term
      // takes into account the phase change parameters in both fluids.
      const double carman_kozeny_penalty =
        (carman_kozeny_permeability_area_inv[0] * (1 - filtered_phase[q]) *
         liquid_fraction_factors[0] * dynamic_viscosity_0) +
        (carman_kozeny_permeability_area_inv[1] * filtered_phase[q] *
         liquid_fraction_factors[1] * dynamic_viscosity_1);

      strong_residual[q] += carman_kozeny_penalty * velocities[q];

      for (unsigned int j = 0; j < n_dofs; ++j)
        {
          strong_jacobian[q][j] +=
            carman_kozeny_penalty * scratch_data.phi_u[q][j];
        }

      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const auto &phi_u_i = scratch_data.phi_u[q][i];
          for (unsigned int j = 0; j < n_dofs; ++j)
            {
              const auto &phi_u_j = scratch_data.phi_u[q][j];
              local_matrix(i, j) +=
                carman_kozeny_penalty * phi_u_i * phi_u_j * JxW;
            }
        }
    }
}

template <int dim>
void
PhaseChangeCarmanKozenyCLSAssembler<dim>::assemble_rhs(
  const NavierStokesScratchData<dim>   &scratch_data,
  StabilizedMethodsTensorCopyData<dim> &copy_data)
{
  // Loop and quadrature information
  const auto        &JxW_vec             = scratch_data.JxW;
  const unsigned int n_q_points          = scratch_data.n_q_points;
  const unsigned int n_dofs              = scratch_data.n_dofs;
  const auto        &velocities          = scratch_data.velocity_values;
  const auto        &temperatures        = scratch_data.temperature_values;
  const auto &dynamic_viscosity_values_0 = scratch_data.dynamic_viscosity_0;
  const auto &dynamic_viscosity_values_1 = scratch_data.dynamic_viscosity_1;
  const auto &filtered_phase             = scratch_data.filtered_phase_values;

  auto &local_rhs       = copy_data.local_rhs;
  auto &strong_residual = copy_data.strong_residual;

  const unsigned int  number_of_fluids = phase_change_parameters_vector.size();
  std::vector<double> liquid_fraction_factors(number_of_fluids);

  // Loop over the quadrature points
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      // Store JxW in local variable for faster access;
      const double JxW = JxW_vec[q];

      // Current temperature and dynamic viscosity values
      double temperature         = temperatures[q];
      double dynamic_viscosity_0 = dynamic_viscosity_values_0[q];
      double dynamic_viscosity_1 = dynamic_viscosity_values_1[q];

      // Compute the liquid fraction and compute penalty term
      for (unsigned int p = 0; p < number_of_fluids; p++)
        {
          // Skip to next fluid if there is no phase change
          if (!fluid_has_phase_change[p])
            {
              liquid_fraction_factors[p] = 0;
              continue;
            }

          // Compute the liquid fraction
          double liquid_fraction =
            (std::min(1.,
                      std::max((temperature -
                                phase_change_parameters_vector[p].T_solidus) /
                                 (phase_change_parameters_vector[p].T_liquidus -
                                  phase_change_parameters_vector[p].T_solidus),
                               0.)));

          // Pre-compute the denominator inverse
          double denominator_inv =
            1 / (Utilities::fixed_power<3>(liquid_fraction) +
                 carman_kozeny_tolerance[p]);

          // Compute liquid fraction factor (1-alpha_{i_l})^2 * (alpha_{i,l}^3 +
          // tol)^{-1}
          liquid_fraction_factors[p] =
            Utilities::fixed_power<2>(1 - liquid_fraction) * denominator_inv;
        }

      // For a CLS two-fluid system, the global Carman-Kozeny penalty term
      // takes into account the phase change parameters in both fluids.
      const double carman_kozeny_penalty =
        (carman_kozeny_permeability_area_inv[0] * (1 - filtered_phase[q]) *
         liquid_fraction_factors[0] * dynamic_viscosity_0) +
        (carman_kozeny_permeability_area_inv[1] * filtered_phase[q] *
         liquid_fraction_factors[1] * dynamic_viscosity_1);

      strong_residual[q] += carman_kozeny_penalty * velocities[q];

      // Assembly of the right-hand side
      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const auto phi_u_i = scratch_data.phi_u[q][i];

          // Laplacian on the velocity terms
          local_rhs(i) -= carman_kozeny_penalty * velocities[q] * phi_u_i * JxW;
        }
    }
}

template class PhaseChangeCarmanKozenyCLSAssembler<2>;
template class PhaseChangeCarmanKozenyCLSAssembler<3>;


template <int dim>
void
GLSNavierStokesCLSAssemblerSTF<dim>::assemble_matrix(
  const NavierStokesScratchData<dim>   &scratch_data,
  StabilizedMethodsTensorCopyData<dim> &copy_data)
{
  // The surface tension force does not depend on the velocity or the pressure,
  // so it has no contribution to the Jacobian. However, it must still be added
  // to the strong residual since the SUPG term of the Jacobian depends on it.
  const unsigned int n_q_points = scratch_data.n_q_points;

  auto &strong_residual = copy_data.strong_residual;

  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      const Tensor<1, dim> &phase_gradient_value_q =
        scratch_data.phase_gradient_values[q];

      const Tensor<1, dim> normalized_phase_indicator_gradient =
        phase_gradient_value_q / (phase_gradient_value_q.norm() + 1e-15);

      const Tensor<1, dim> surface_tension_force =
        -scratch_data.surface_tension[q] * scratch_data.curvature_values[q] *
        normalized_phase_indicator_gradient *
        scratch_data.filtered_phase_gradient_values[q].norm();

      strong_residual[q] += surface_tension_force;
    }
}

template <int dim>
void
GLSNavierStokesCLSAssemblerSTF<dim>::assemble_rhs(
  const NavierStokesScratchData<dim>   &scratch_data,
  StabilizedMethodsTensorCopyData<dim> &copy_data)
{
  // Loop and quadrature information
  const auto        &JxW        = scratch_data.JxW;
  const unsigned int n_q_points = scratch_data.n_q_points;
  const unsigned int n_dofs     = scratch_data.n_dofs;

  // Copy data elements
  auto &strong_residual = copy_data.strong_residual;
  auto &local_rhs       = copy_data.local_rhs;

  // Loop over the quadrature points
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      // Surface tension coefficient
      const double surface_tension_coef = scratch_data.surface_tension[q];

      // Gather curvature value
      const double &curvature_value = scratch_data.curvature_values[q];

      // Gather phase indicator gradient
      const Tensor<1, dim> &phase_gradient_value_q =
        scratch_data.phase_gradient_values[q];

      // Gather filtered phase indicator gradient
      const Tensor<1, dim> &filtered_phase_gradient_value_q =
        scratch_data.filtered_phase_gradient_values[q];

      const double phase_gradient_norm = phase_gradient_value_q.norm();

      const double filtered_phase_gradient_norm =
        filtered_phase_gradient_value_q.norm();

      const Tensor<1, dim> normalized_phase_indicator_gradient =
        phase_gradient_value_q / (phase_gradient_norm + 1e-15);

      const double JxW_value = JxW[q];

      const Tensor<1, dim> surface_tension_force =
        -surface_tension_coef * curvature_value *
        normalized_phase_indicator_gradient * filtered_phase_gradient_norm;

      strong_residual[q] += surface_tension_force;

      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const auto phi_u_i     = scratch_data.phi_u[q][i];
          double     local_rhs_i = 0;

          local_rhs_i -= surface_tension_force * phi_u_i;
          local_rhs(i) += local_rhs_i * JxW_value;
        }
    }
}

template class GLSNavierStokesCLSAssemblerSTF<2>;
template class GLSNavierStokesCLSAssemblerSTF<3>;


template <int dim>
void
GLSNavierStokesCLSAssemblerMarangoni<dim>::assemble_matrix(
  const NavierStokesScratchData<dim>   &scratch_data,
  StabilizedMethodsTensorCopyData<dim> &copy_data)
{
  // The surface tension and Marangoni forces do not depend on the velocity or
  // the pressure, so they have no contribution to the Jacobian. However, they
  // must still be added to the strong residual since the SUPG term of the
  // Jacobian depends on it.
  const unsigned int n_q_points = scratch_data.n_q_points;

  auto &strong_residual = copy_data.strong_residual;

  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      const Tensor<1, dim> &phase_gradient_value_q =
        scratch_data.phase_gradient_values[q];

      const double filtered_phase_gradient_norm =
        scratch_data.filtered_phase_gradient_values[q].norm();

      const Tensor<1, dim> normalized_phase_indicator_gradient =
        phase_gradient_value_q / (phase_gradient_value_q.norm() + 1e-15);

      const Tensor<1, dim> &temperature_gradient =
        scratch_data.temperature_gradients[q];

      const Tensor<1, dim> surface_tension_force =
        -scratch_data.surface_tension[q] * scratch_data.curvature_values[q] *
        normalized_phase_indicator_gradient * filtered_phase_gradient_norm;

      const Tensor<1, dim> marangoni_effect =
        -scratch_data.surface_tension_gradient[q] *
        (temperature_gradient -
         normalized_phase_indicator_gradient *
           (normalized_phase_indicator_gradient * temperature_gradient)) *
        filtered_phase_gradient_norm;

      strong_residual[q] += marangoni_effect + surface_tension_force;
    }
}

template <int dim>
void
GLSNavierStokesCLSAssemblerMarangoni<dim>::assemble_rhs(
  const NavierStokesScratchData<dim>   &scratch_data,
  StabilizedMethodsTensorCopyData<dim> &copy_data)
{
  // Densities of phases
  Assert(scratch_data.properties_manager.density_is_constant(),
         RequiresConstantDensity(
           "GLSNavierStokesCLSAssemblerMarangoni<dim>::assemble_rhs"));

  // Loop and quadrature information
  const auto        &JxW        = scratch_data.JxW;
  const unsigned int n_q_points = scratch_data.n_q_points;
  const unsigned int n_dofs     = scratch_data.n_dofs;

  // Copy data elements
  auto &strong_residual = copy_data.strong_residual;
  auto &local_rhs       = copy_data.local_rhs;

  // Loop over the quadrature points
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      // Surface tension
      const double surface_tension = scratch_data.surface_tension[q];
      // Surface tension gradient with respect to the temperature
      const double surface_tension_gradient =
        scratch_data.surface_tension_gradient[q];

      const double &curvature_value = scratch_data.curvature_values[q];

      // Gather phase indicator gradient
      const Tensor<1, dim> &phase_gradient_value_q =
        scratch_data.phase_gradient_values[q];

      // Gather filtered phase indicator gradient
      const Tensor<1, dim> &filtered_phase_gradient_value_q =
        scratch_data.filtered_phase_gradient_values[q];

      const double phase_gradient_norm = phase_gradient_value_q.norm();

      const double filtered_phase_gradient_norm =
        filtered_phase_gradient_value_q.norm();

      const Tensor<1, dim> normalized_phase_indicator_gradient =
        phase_gradient_value_q / (phase_gradient_norm + 1e-15);

      // Gather temperature gradient
      const Tensor<1, dim> temperature_gradient =
        scratch_data.temperature_gradients[q];

      const double JxW_value = JxW[q];


      const Tensor<1, dim> surface_tension_force =
        -surface_tension * curvature_value *
        normalized_phase_indicator_gradient * filtered_phase_gradient_norm;

      const Tensor<1, dim> marangoni_effect =
        -surface_tension_gradient *
        (temperature_gradient -
         normalized_phase_indicator_gradient *
           (normalized_phase_indicator_gradient * temperature_gradient)) *
        filtered_phase_gradient_norm;

      strong_residual[q] += marangoni_effect + surface_tension_force;

      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const auto phi_u_i     = scratch_data.phi_u[q][i];
          double     local_rhs_i = 0;

          local_rhs_i -= (marangoni_effect + surface_tension_force) * phi_u_i;
          local_rhs(i) += local_rhs_i * JxW_value;
        }
    }
}

template class GLSNavierStokesCLSAssemblerMarangoni<2>;
template class GLSNavierStokesCLSAssemblerMarangoni<3>;


template <int dim>
void
NavierStokesCLSAssemblerEvaporation<dim>::assemble_matrix(
  const NavierStokesScratchData<dim>   &scratch_data,
  StabilizedMethodsTensorCopyData<dim> &copy_data)
{
  // The recoil pressure force does not depend on the velocity or the pressure,
  // so it has no contribution to the Jacobian. However, it must still be added
  // to the strong residual since the SUPG term of the Jacobian depends on it.
  const unsigned int n_q_points = scratch_data.n_q_points;

  auto &strong_residual = copy_data.strong_residual;

  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      // Only temporary, should change if the evaporation also depends on the
      // species concentration
      std::map<field, double> field_value;
      if (this->evaporation_model->depends_on(field::temperature))
        {
          field_value[field::temperature] = scratch_data.temperature_values[q];
        }

      const double recoil_pressure =
        this->evaporation_model->momentum_flux(field_value);

      const Tensor<1, dim> &phase_gradient_value_q =
        scratch_data.phase_gradient_values[q];

      const Tensor<1, dim> normalized_phase_indicator_gradient =
        phase_gradient_value_q / (phase_gradient_value_q.norm() + 1e-15);

      const Tensor<1, dim> recoil_pressure_force =
        recoil_pressure * normalized_phase_indicator_gradient *
        scratch_data.filtered_phase_gradient_values[q].norm();

      strong_residual[q] -= recoil_pressure_force;
    }
}

template <int dim>
void
NavierStokesCLSAssemblerEvaporation<dim>::assemble_rhs(
  const NavierStokesScratchData<dim>   &scratch_data,
  StabilizedMethodsTensorCopyData<dim> &copy_data)
{
  // Loop and quadrature information
  const auto        &JxW        = scratch_data.JxW;
  const unsigned int n_q_points = scratch_data.n_q_points;
  const unsigned int n_dofs     = scratch_data.n_dofs;

  // Copy data elements
  auto &strong_residual = copy_data.strong_residual;
  auto &local_rhs       = copy_data.local_rhs;

  // Loop over the quadrature points
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      // Only temporary, should change if the evaporation also depends on the
      // species concentration
      std::map<field, double> field_value;
      if (this->evaporation_model->depends_on(field::temperature))
        {
          field_value[field::temperature] = scratch_data.temperature_values[q];
        }

      // Recoil pressure
      const double recoil_pressure =
        this->evaporation_model->momentum_flux(field_value);

      // Gather phase indicator gradient
      const Tensor<1, dim> &phase_gradient_value_q =
        scratch_data.phase_gradient_values[q];

      const Tensor<1, dim> &filtered_phase_gradient_value_q =
        scratch_data.filtered_phase_gradient_values[q];

      const double phase_gradient_norm = phase_gradient_value_q.norm();

      const double filtered_phase_gradient_norm =
        filtered_phase_gradient_value_q.norm();

      const Tensor<1, dim> normalized_phase_indicator_gradient =
        phase_gradient_value_q / (phase_gradient_norm + 1e-15);


      const double JxW_value = JxW[q];

      const Tensor<1, dim> recoil_pressure_force =
        recoil_pressure * normalized_phase_indicator_gradient *
        filtered_phase_gradient_norm;

      strong_residual[q] -= recoil_pressure_force;

      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const auto phi_u_i     = scratch_data.phi_u[q][i];
          double     local_rhs_i = 0;

          local_rhs_i += recoil_pressure_force * phi_u_i;
          local_rhs(i) += local_rhs_i * JxW_value;
        }
    }
}

template class NavierStokesCLSAssemblerEvaporation<2>;
template class NavierStokesCLSAssemblerEvaporation<3>;


template <int dim>
void
GLSNavierStokesCLSAssemblerNonNewtonianCore<dim>::assemble_matrix(
  const NavierStokesScratchData<dim>   &scratch_data,
  StabilizedMethodsTensorCopyData<dim> &copy_data)
{
  const std::vector<double> &viscosity_for_stabilization_vector =
    scratch_data.dynamic_viscosity_for_stabilization;

  // Loop and quadrature information
  const auto        &JxW_vec    = scratch_data.JxW;
  const unsigned int n_q_points = scratch_data.n_q_points;
  const unsigned int n_dofs     = scratch_data.n_dofs;
  const double       h          = scratch_data.cell_size;

  // Copy data elements
  auto &strong_residual_vec = copy_data.strong_residual;
  auto &strong_jacobian_vec = copy_data.strong_jacobian;
  auto &local_matrix        = copy_data.local_matrix;

  // Time steps and inverse time steps which is used for stabilization constant
  std::vector<double> time_steps_vector =
    this->simulation_control->get_time_steps_vector();
  const double dt  = time_steps_vector[0];
  const double sdt = 1. / dt;

  Assert(
    scratch_data.properties_manager.density_is_constant(),
    RequiresConstantDensity(
      "GLSNavierStokesCLSAssemblerNonNewtonianCore<dim>::assemble_matrix"));

  // Loop over the quadrature points
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      // Gather into local variables the relevant fields
      const Tensor<1, dim> &velocity = scratch_data.velocity_values[q];
      const Tensor<2, dim> &velocity_gradient =
        scratch_data.velocity_gradients[q];
      const Tensor<1, dim> &velocity_laplacian =
        scratch_data.velocity_laplacians[q];
      const Tensor<3, dim> &velocity_hessian =
        scratch_data.velocity_hessians[q];
      const Tensor<1, dim> &pressure_gradient =
        scratch_data.pressure_gradients[q];

      // Calculate shear rate (at each q)
      const Tensor<2, dim> shear_rate =
        velocity_gradient + transpose(velocity_gradient);

      // Calculate the shear rate magnitude
      double shear_rate_magnitude = calculate_shear_rate_magnitude(shear_rate);
      // Set the shear rate magnitude to 1e-12 if it is too close to zero,
      // since the viscosity gradient is undefined for shear_rate_magnitude = 0
      shear_rate_magnitude =
        shear_rate_magnitude > 1e-12 ? shear_rate_magnitude : 1e-12;

      // Calculate kinematic viscosity gradient
      const Tensor<1, dim> kinematic_viscosity_gradient =
        this->get_kinematic_viscosity_gradient(
          velocity_gradient,
          velocity_hessian,
          shear_rate_magnitude,
          scratch_data.grad_kinematic_viscosity_shear_rate[q]);

      // Forcing term
      Tensor<1, dim> force = scratch_data.force[q];

      // Calculation of the magnitude of the velocity for the
      // stabilization parameter
      const double u_mag = std::max(velocity.norm(), 1e-12);

      // Store JxW in local variable for faster access;
      const double JxW = JxW_vec[q];

      // Calculation of the equivalent properties at the quadrature point
      double       density_eq           = scratch_data.density[q];
      const double dynamic_viscosity_eq = scratch_data.dynamic_viscosity[q];
      const Tensor<1, dim> dynamic_viscosity_gradient =
        density_eq * kinematic_viscosity_gradient;

      // Calculation of the GLS stabilization parameter. The
      // stabilization parameter used is different if the simulation
      // is steady or unsteady. In the unsteady case it includes the
      // value of the time step
      const double tau =
        this->simulation_control->get_assembly_method() ==
            Parameters::SimulationControl::TimeSteppingMethod::steady ?
          calculate_navier_stokes_gls_tau_steady(
            u_mag, viscosity_for_stabilization_vector[q] / density_eq, h) :
          calculate_navier_stokes_gls_tau_transient(
            u_mag, viscosity_for_stabilization_vector[q] / density_eq, h, sdt);


      // Calculate the strong residual for GLS stabilization.
      // According to the mathematical formulation, the viscosity jump term
      // (-dynamic_viscosity_jump * (shear_rate * filtered_phase_gradient))
      // should be included. However, it is ill-posed for phase change cases
      // where the solid is represented by a highly viscous fluid. Hence, we
      // don't consider this term in the current formulation.
      auto strong_residual = density_eq * velocity_gradient * velocity +
                             pressure_gradient -
                             shear_rate * dynamic_viscosity_gradient -
                             dynamic_viscosity_eq * velocity_laplacian -
                             density_eq * force + strong_residual_vec[q];
      /*- dynamic_viscosity_jump * (shear_rate * filtered_phase_gradient);*/

      std::vector<Tensor<1, dim>> grad_phi_u_j_x_velocity(n_dofs);
      std::vector<Tensor<1, dim>> velocity_gradient_x_phi_u_j(n_dofs);

      // Pressure scaling factor
      const double pressure_scaling_factor =
        scratch_data.pressure_scaling_factor;

      // We loop over the column first to prevent recalculation
      // of the strong jacobian in the inner loop
      for (unsigned int j = 0; j < n_dofs; ++j)
        {
          const auto &phi_u_j           = scratch_data.phi_u[q][j];
          const auto &grad_phi_u_j      = scratch_data.grad_phi_u[q][j];
          const auto &laplacian_phi_u_j = scratch_data.laplacian_phi_u[q][j];

          const auto &grad_phi_p_j =
            scratch_data.grad_phi_p[q][j] * pressure_scaling_factor;

          const auto &grad_phi_u_j_non_newtonian =
            grad_phi_u_j + transpose(grad_phi_u_j);

          strong_jacobian_vec[q][j] +=
            density_eq * velocity_gradient * phi_u_j +
            density_eq * grad_phi_u_j * velocity + grad_phi_p_j -
            dynamic_viscosity_eq * laplacian_phi_u_j -
            grad_phi_u_j_non_newtonian * dynamic_viscosity_gradient;

          // Store these temporary products in auxiliary variables for speed
          grad_phi_u_j_x_velocity[j]     = grad_phi_u_j * velocity;
          velocity_gradient_x_phi_u_j[j] = velocity_gradient * phi_u_j;
        }

      shear_rate_magnitude =
        shear_rate_magnitude > 1e-3 ? shear_rate_magnitude : 1e-3;

      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const auto &phi_u_i      = scratch_data.phi_u[q][i];
          const auto &grad_phi_u_i = scratch_data.grad_phi_u[q][i];
          const auto &div_phi_u_i  = scratch_data.div_phi_u[q][i];
          const auto &phi_p_i      = scratch_data.phi_p[q][i];
          const auto &grad_phi_p_i = scratch_data.grad_phi_p[q][i];

          // Store these temporary products in auxiliary variables for speed
          const auto grad_phi_u_i_x_velocity = grad_phi_u_i * velocity;
          const auto strong_residual_x_grad_phi_u_i =
            strong_residual * grad_phi_u_i;

          for (unsigned int j = 0; j < n_dofs; ++j)
            {
              const auto &phi_u_j      = scratch_data.phi_u[q][j];
              const auto &grad_phi_u_j = scratch_data.grad_phi_u[q][j];
              const auto &div_phi_u_j  = scratch_data.div_phi_u[q][j];

              const auto &grad_phi_u_j_non_newtonian =
                grad_phi_u_j + transpose(grad_phi_u_j);

              const auto &phi_p_j =
                scratch_data.phi_p[q][j] * pressure_scaling_factor;

              const auto &strong_jac = strong_jacobian_vec[q][j];

              double local_matrix_ij =
                dynamic_viscosity_eq *
                  scalar_product(grad_phi_u_j_non_newtonian, grad_phi_u_i) +
                0.5 * density_eq *
                  scratch_data.grad_kinematic_viscosity_shear_rate[q] /
                  shear_rate_magnitude *
                  scalar_product(grad_phi_u_j_non_newtonian, shear_rate) *
                  scalar_product(shear_rate, grad_phi_u_i) +
                density_eq * velocity_gradient_x_phi_u_j[j] * phi_u_i +
                density_eq * grad_phi_u_j_x_velocity[j] * phi_u_i -
                div_phi_u_i * phi_p_j;

              // Continuity
              local_matrix_ij += phi_p_i * div_phi_u_j;

              // PSPG GLS term
              local_matrix_ij += tau / density_eq * (strong_jac * grad_phi_p_i);

              // The jacobian matrix for the SUPG formulation
              // currently does not include the jacobian of the stabilization
              // parameter tau. Our experience has shown that does not alter the
              // number of newton iteration for convergence, but greatly
              // simplifies assembly.
              if (SUPG)
                {
                  local_matrix_ij +=
                    tau * (strong_jac * grad_phi_u_i_x_velocity +
                           strong_residual_x_grad_phi_u_i * phi_u_j);
                }
              local_matrix_ij *= JxW;
              local_matrix(i, j) += local_matrix_ij;
            }
        }
    }
}

template <int dim>
void
GLSNavierStokesCLSAssemblerNonNewtonianCore<dim>::assemble_rhs(
  const NavierStokesScratchData<dim>   &scratch_data,
  StabilizedMethodsTensorCopyData<dim> &copy_data)
{
  const std::vector<double> &viscosity_for_stabilization_vector =
    scratch_data.dynamic_viscosity_for_stabilization;

  // Loop and quadrature information
  const auto        &JxW_vec    = scratch_data.JxW;
  const unsigned int n_q_points = scratch_data.n_q_points;
  const unsigned int n_dofs     = scratch_data.n_dofs;
  const double       h          = scratch_data.cell_size;

  // Copy data elements
  auto &strong_residual_vec = copy_data.strong_residual;
  auto &local_rhs           = copy_data.local_rhs;

  // Time steps and inverse time steps which is used for stabilization constant
  std::vector<double> time_steps_vector =
    this->simulation_control->get_time_steps_vector();
  const double dt  = time_steps_vector[0];
  const double sdt = 1. / dt;

  Assert(scratch_data.properties_manager.density_is_constant(),
         RequiresConstantDensity(
           "GLSNavierStokesCLSAssemblerNonNewtonianCore<dim>::assemble_rhs"));

  // Loop over the quadrature points
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      // Velocity
      const Tensor<1, dim> &velocity   = scratch_data.velocity_values[q];
      const double velocity_divergence = scratch_data.velocity_divergences[q];
      const Tensor<2, dim> &velocity_gradient =
        scratch_data.velocity_gradients[q];
      const Tensor<1, dim> &velocity_laplacian =
        scratch_data.velocity_laplacians[q];
      const Tensor<3, dim> &velocity_hessian =
        scratch_data.velocity_hessians[q];

      // Calculate shear rate (at each q)
      const Tensor<2, dim> shear_rate =
        velocity_gradient + transpose(velocity_gradient);

      // Calculate the shear rate magnitude
      double shear_rate_magnitude = calculate_shear_rate_magnitude(shear_rate);

      shear_rate_magnitude =
        shear_rate_magnitude > 1e-12 ? shear_rate_magnitude : 1e-12;

      // Calculate kinematic viscosity gradient
      const Tensor<1, dim> kinematic_viscosity_gradient =
        this->get_kinematic_viscosity_gradient(
          velocity_gradient,
          velocity_hessian,
          shear_rate_magnitude,
          scratch_data.grad_kinematic_viscosity_shear_rate[q]);

      // Pressure
      const double         pressure = scratch_data.pressure_values[q];
      const Tensor<1, dim> pressure_gradient =
        scratch_data.pressure_gradients[q];

      // Forcing term
      Tensor<1, dim> force = scratch_data.force[q];

      // Calculation of the magnitude of the
      // velocity for the stabilization parameter
      const double u_mag = std::max(velocity.norm(), 1e-12);

      // Store JxW in local variable for faster access;
      const double JxW = JxW_vec[q];

      // Calculation of the equivalent properties at the quadrature point
      double       density_eq           = scratch_data.density[q];
      const double dynamic_viscosity_eq = scratch_data.dynamic_viscosity[q];
      const Tensor<1, dim> dynamic_viscosity_gradient =
        density_eq * kinematic_viscosity_gradient;

      // Calculation of the GLS stabilization parameter. The
      // stabilization parameter used is different if the simulation
      // is steady or unsteady. In the unsteady case it includes the
      // value of the time step
      const double tau =
        this->simulation_control->get_assembly_method() ==
            Parameters::SimulationControl::TimeSteppingMethod::steady ?
          calculate_navier_stokes_gls_tau_steady(
            u_mag, viscosity_for_stabilization_vector[q] / density_eq, h) :
          calculate_navier_stokes_gls_tau_transient(
            u_mag, viscosity_for_stabilization_vector[q] / density_eq, h, sdt);

      // Calculate the strong residual for GLS stabilization.
      // According to the mathematical formulation, the viscosity jump term
      // (-dynamic_viscosity_jump * (shear_rate * filtered_phase_gradient))
      // should be included. However, it is ill-posed for phase change cases
      // where the solid is represented by a highly viscous fluid. Hence, we
      // don't consider this term in the current formulation.
      auto strong_residual = density_eq * velocity_gradient * velocity +
                             pressure_gradient -
                             shear_rate * dynamic_viscosity_gradient -
                             dynamic_viscosity_eq * velocity_laplacian -
                             density_eq * force + strong_residual_vec[q];
      /*- dynamic_viscosity_jump * (shear_rate * filtered_phase_gradient);*/

      // Assembly of the right-hand side
      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const auto &phi_u_i      = scratch_data.phi_u[q][i];
          const auto &grad_phi_u_i = scratch_data.grad_phi_u[q][i];
          const auto &phi_p_i      = scratch_data.phi_p[q][i];
          const auto &grad_phi_p_i = scratch_data.grad_phi_p[q][i];
          const auto &div_phi_u_i  = scratch_data.div_phi_u[q][i];

          // Navier-Stokes Residual
          local_rhs(i) +=
            (
              // Momentum
              -dynamic_viscosity_eq * scalar_product(shear_rate, grad_phi_u_i) -
              density_eq * velocity_gradient * velocity * phi_u_i +
              pressure * div_phi_u_i + density_eq * force * phi_u_i) *
            JxW;

          // Continuity
          local_rhs(i) += -(velocity_divergence * phi_p_i) * JxW;

          // PSPG GLS term
          local_rhs(i) +=
            -tau / density_eq * (strong_residual * grad_phi_p_i) * JxW;

          // SUPG GLS term
          if (SUPG)
            {
              local_rhs(i) +=
                -tau * (strong_residual * (grad_phi_u_i * velocity)) * JxW;
            }
        }
    }
}

template class GLSNavierStokesCLSAssemblerNonNewtonianCore<2>;
template class GLSNavierStokesCLSAssemblerNonNewtonianCore<3>;

template <int dim>
void
ThermalBuoyancyAssemblyCLS<dim>::assemble_matrix(
  const NavierStokesScratchData<dim>   &scratch_data,
  StabilizedMethodsTensorCopyData<dim> &copy_data)
{
  // The buoyancy force does not depend on the velocity or the pressure, so it
  // has no contribution to the Jacobian. However, it must still be added to the
  // strong residual since the SUPG term of the Jacobian depends on it.
  const unsigned int n_q_points = scratch_data.n_q_points;

  auto &strong_residual = copy_data.strong_residual;

  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      strong_residual[q] +=
        scratch_data.force[q] * scratch_data.density_thermal_expansion[q] *
        (scratch_data.temperature_values[q] - reference_temperature);
    }
}

template <int dim>
void
ThermalBuoyancyAssemblyCLS<dim>::assemble_rhs(
  const NavierStokesScratchData<dim>   &scratch_data,
  StabilizedMethodsTensorCopyData<dim> &copy_data)
{
  // Loop and quadrature information
  const auto        &JxW_vec    = scratch_data.JxW;
  const unsigned int n_q_points = scratch_data.n_q_points;
  const unsigned int n_dofs     = scratch_data.n_dofs;

  auto &local_rhs       = copy_data.local_rhs;
  auto &strong_residual = copy_data.strong_residual;

  // Loop over the quadrature points
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      // Forcing term (gravity)
      const Tensor<1, dim> &force = scratch_data.force[q];

      const double density_thermal_expansion_eq =
        scratch_data.density_thermal_expansion[q];

      // Store JxW in local variable for faster access;
      const double JxW = JxW_vec[q];

      // Current temperature values
      double current_temperature = scratch_data.temperature_values[q];

      strong_residual[q] += force * density_thermal_expansion_eq *
                            (current_temperature - reference_temperature);

      // Assembly of the right-hand side
      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const auto phi_u_i = scratch_data.phi_u[q][i];

          local_rhs(i) -= force * density_thermal_expansion_eq *
                          (current_temperature - reference_temperature) *
                          phi_u_i * JxW;
        }
    }
}

template class ThermalBuoyancyAssemblyCLS<2>;
template class ThermalBuoyancyAssemblyCLS<3>;
