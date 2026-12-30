// SPDX-FileCopyrightText: Copyright (c) 2021-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/bdf.h>
#include <core/lethe_grid_tools.h>
#include <core/time_integration_utilities.h>

#include <solvers/copy_data.h>
#include <solvers/heat_transfer_assemblers.h>

DeclException1(
  EmissivityError,
  double,
  << "Emissivity : " << arg1
  << " cannot be larger than 1.0 (black body) or smaller than 0.0");

template <int dim>
void
HeatTransferAssemblerCore<dim>::assemble_matrix(
  const HeatTransferScratchData<dim> &scratch_data,
  StabilizedMethodsCopyData          &copy_data)
{
  // Gather physical properties in case of mono fluids simulations (to be
  // modified by cell in case of multiple fluids simulations)
  const std::vector<double> &density       = scratch_data.density;
  const std::vector<double> &specific_heat = scratch_data.specific_heat;
  const std::vector<double> &thermal_conductivity =
    scratch_data.thermal_conductivity;

  // Loop and quadrature information
  const auto        &JxW_vec    = scratch_data.JxW;
  const unsigned int n_q_points = scratch_data.n_q_points;
  const double       h          = scratch_data.cell_size;
  const unsigned int n_dofs     = scratch_data.n_dofs;

  // Vector for the BDF coefficients
  // The coefficients are stored in the following fashion :
  // 0 - n+1
  // 1 - n
  // 2 - n-1
  // 3 - n-2
  std::vector<double> time_steps_vector =
    this->simulation_control->get_time_steps_vector();

  // Time steps and inverse time steps which is used for numerous calculations
  const double dt  = time_steps_vector[0];
  const double sdt = 1. / dt;

  // Copy data elements
  auto &strong_jacobian_vec = copy_data.strong_jacobian;
  auto &local_matrix        = copy_data.local_matrix;

  // assembling local matrix and right hand side
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      const double rho_cp = density[q] * specific_heat[q];
      const double alpha  = thermal_conductivity[q] / (rho_cp + DBL_MIN);

      // Properties weighted by the void fraction, for the volume-averaged heat
      // equation of the VANS solvers. The void fraction is 1 otherwise.
      const double void_fraction   = scratch_data.void_fraction_values[q];
      const double weighted_rho_cp = void_fraction * rho_cp;
      const double weighted_conductivity =
        void_fraction * thermal_conductivity[q];
      const Tensor<1, dim> conductivity_gradient =
        thermal_conductivity[q] * scratch_data.void_fraction_gradient_values[q];

      const auto method = this->simulation_control->get_assembly_method();

      // Store JxW in local variable for faster access
      const double JxW = JxW_vec[q];

      const auto velocity = scratch_data.velocity_values[q];

      // Calculation of the magnitude of the velocity for the stabilization
      // parameter
      const double u_mag = std::max(velocity.norm(), 1e-12);

      // Calculation of the SUPG stabilization parameter. The
      // stabilization parameter used is different if the simulation is
      // steady or unsteady. In the unsteady case it includes the value
      // of the time step
      const double tau =
        is_steady(method) ?
          1. / std::sqrt(std::pow(2. * u_mag / h, 2) +
                         9 * std::pow(4 * alpha / (h * h), 2)) :
          1. / std::sqrt(std::pow(sdt, 2) + std::pow(2. * u_mag / h, 2) +
                         9 * std::pow(4 * alpha / (h * h), 2));

      for (unsigned int j = 0; j < n_dofs; ++j)
        {
          strong_jacobian_vec[q][j] +=
            weighted_rho_cp * velocity * scratch_data.grad_phi_T[q][j] -
            weighted_conductivity * scratch_data.laplacian_phi_T[q][j] -
            conductivity_gradient * scratch_data.grad_phi_T[q][j];
        }

      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const auto phi_T_i      = scratch_data.phi_T[q][i];
          const auto grad_phi_T_i = scratch_data.grad_phi_T[q][i];

          for (unsigned int j = 0; j < n_dofs; ++j)
            {
              const Tensor<1, dim> grad_phi_T_j = scratch_data.grad_phi_T[q][j];

              // Weak form for : - k * laplacian T + rho * cp *
              //                  u * gradT - f -
              //                  tau:grad(u) =0
              // Hypothesis : incompressible newtonian fluid
              // so tau:grad(u) =
              // mu*(grad(u)+transpose(grad(u)).transpose(grad(u))
              local_matrix(i, j) +=
                (weighted_conductivity * grad_phi_T_i * grad_phi_T_j +
                 weighted_rho_cp * phi_T_i * velocity * grad_phi_T_j) *
                JxW;

              // Addition to the cell matrix for SUPG stabilization
              local_matrix(i, j) += tau * strong_jacobian_vec[q][j] *
                                    (grad_phi_T_i * velocity) * JxW;
            }
        }

    } // end loop on quadrature points
}

template <int dim>
void
HeatTransferAssemblerCore<dim>::assemble_rhs(
  const HeatTransferScratchData<dim> &scratch_data,
  StabilizedMethodsCopyData          &copy_data)
{
  const auto         method = this->simulation_control->get_assembly_method();
  const unsigned int n_q_points = scratch_data.n_q_points;
  const double       h          = scratch_data.cell_size;
  const unsigned int n_dofs     = scratch_data.n_dofs;

  const std::vector<double> &density       = scratch_data.density;
  const std::vector<double> &specific_heat = scratch_data.specific_heat;
  const std::vector<double> &thermal_conductivity =
    scratch_data.thermal_conductivity;

  // Time steps and inverse time steps which is used for stabilization
  // constant
  std::vector<double> time_steps_vector =
    this->simulation_control->get_time_steps_vector();
  const double dt  = time_steps_vector[0];
  const double sdt = 1. / dt;

  // Copy data elements
  auto &strong_residual_vec = copy_data.strong_residual;
  auto &local_rhs           = copy_data.local_rhs;

  // assembling right hand side
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      const Tensor<1, dim> temperature_gradient =
        scratch_data.temperature_gradients[q];
      const double temperature_laplacian =
        scratch_data.present_temperature_laplacians[q];

      // Gather physical properties in case of mono fluids simulations (to be
      // modified by cell in case of multiple fluids simulations)
      double rho_cp = density[q] * specific_heat[q];
      double alpha  = thermal_conductivity[q] / (rho_cp + DBL_MIN);

      // Properties weighted by the void fraction, for the volume-averaged heat
      // equation of the VANS solvers. The void fraction is 1 otherwise.
      const double void_fraction   = scratch_data.void_fraction_values[q];
      const double weighted_rho_cp = void_fraction * rho_cp;
      const double weighted_conductivity =
        void_fraction * thermal_conductivity[q];
      const Tensor<1, dim> conductivity_gradient =
        thermal_conductivity[q] * scratch_data.void_fraction_gradient_values[q];
      const double weighted_source = void_fraction * scratch_data.source[q];

      // Store JxW in local variable for faster access
      const double JxW = scratch_data.fe_values_T.JxW(q);

      const auto velocity = scratch_data.velocity_values[q];

      // Calculation of the magnitude of the velocity for the
      // stabilization parameter
      const double u_mag = std::max(velocity.norm(), 1e-12);

      // Calculation of the SUPG stabilization parameter. The
      // stabilization parameter used is different if the simulation is
      // steady or unsteady. In the unsteady case it includes the value
      // of the time step
      const double tau =
        is_steady(method) ?
          1. / std::sqrt(std::pow(2. * u_mag / h, 2) +
                         9 * std::pow(4 * alpha / (h * h), 2)) :
          1. / std::sqrt(std::pow(sdt, 2) + std::pow(2. * u_mag / h, 2) +
                         9 * std::pow(4 * alpha / (h * h), 2));

      // Calculate the strong residual for GLS stabilization
      strong_residual_vec[q] +=
        weighted_rho_cp * velocity * temperature_gradient -
        weighted_conductivity * temperature_laplacian -
        conductivity_gradient * temperature_gradient - weighted_source;

      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const auto phi_T_i      = scratch_data.phi_T[q][i];
          const auto grad_phi_T_i = scratch_data.grad_phi_T[q][i];

          // rhs for : - k * laplacian T + rho * cp * u * grad T - f
          // -grad(u)*grad(u) = 0
          local_rhs(i) -=
            (weighted_conductivity * grad_phi_T_i * temperature_gradient +
             weighted_rho_cp * phi_T_i * velocity * temperature_gradient -
             weighted_source * phi_T_i) *
            JxW;

          // Apply SUPG
          local_rhs(i) -=
            tau * (strong_residual_vec[q] * (grad_phi_T_i * velocity)) * JxW;
        }

    } // end loop on quadrature points
}

template class HeatTransferAssemblerCore<2>;
template class HeatTransferAssemblerCore<3>;

template <int dim>
void
HeatTransferAssemblerBDF<dim>::assemble_matrix(
  const HeatTransferScratchData<dim> &scratch_data,
  StabilizedMethodsCopyData          &copy_data)
{
  // Loop and quadrature information
  const auto        &JxW        = scratch_data.JxW;
  const unsigned int n_q_points = scratch_data.n_q_points;
  const unsigned int n_dofs     = scratch_data.n_dofs;

  const std::vector<double> &density       = scratch_data.density;
  const std::vector<double> &specific_heat = scratch_data.specific_heat;
  const std::vector<double> &present_enthalpy_values =
    scratch_data.present_enthalpy_values;
  const std::vector<std::vector<double>> &previous_enthalpy_values =
    scratch_data.previous_enthalpy_values;

  // Copy data elements
  auto &strong_residual = copy_data.strong_residual;
  auto &strong_jacobian = copy_data.strong_jacobian;
  auto &local_matrix    = copy_data.local_matrix;

  const double h = scratch_data.cell_size;

  // Vector for the BDF coefficients
  const Vector<double> &bdf_coefs =
    this->simulation_control->get_bdf_coefficients();

  // Loop over the quadrature points
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      // The density is weighted by the void fraction, which is 1 unless the
      // heat equation is volume-averaged (VANS solvers)
      const double rho    = scratch_data.void_fraction_values[q] * density[q];
      const double rho_cp = rho * specific_heat[q];

      // The time term is assembled in enthalpy form: rho * sum_p b_p H(T_p)
      double enthalpy_time_derivative =
        bdf_coefs[0] * present_enthalpy_values[q];
      for (unsigned int p = 1; p < bdf_coefs.size(); ++p)
        enthalpy_time_derivative +=
          bdf_coefs[p] * previous_enthalpy_values[p - 1][q];
      strong_residual[q] += rho * enthalpy_time_derivative;

      for (unsigned int j = 0; j < n_dofs; ++j)
        {
          strong_jacobian[q][j] +=
            rho * scratch_data.enthalpy_derivative_with_temperature[q] *
            bdf_coefs[0] * scratch_data.phi_T[q][j];
        }

      const double tau_ggls =
        std::pow(h, scratch_data.fe_values_T.get_fe().degree + 1) / 6. /
        (rho_cp + DBL_MIN);

      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const double phi_T_i      = scratch_data.phi_T[q][i];
          const auto   grad_phi_T_i = scratch_data.grad_phi_T[q][i];

          for (unsigned int j = 0; j < n_dofs; ++j)
            {
              const double phi_T_j      = scratch_data.phi_T[q][j];
              const auto   grad_phi_T_j = scratch_data.grad_phi_T[q][j];

              local_matrix(i, j) +=
                rho * scratch_data.enthalpy_derivative_with_temperature[q] *
                phi_T_j * phi_T_i * bdf_coefs[0] * JxW[q];

              if (GGLS)
                {
                  local_matrix(i, j) += rho_cp * rho_cp * tau_ggls *
                                        (grad_phi_T_i * grad_phi_T_j) *
                                        bdf_coefs[0] * JxW[q];
                }
            }
        }
    } // end loop on quadrature points
}

template <int dim>
void
HeatTransferAssemblerBDF<dim>::assemble_rhs(
  const HeatTransferScratchData<dim> &scratch_data,
  StabilizedMethodsCopyData          &copy_data)
{
  // Gather physical properties in case of mono fluids simulations (to be
  // modified by cell in case of multiple fluids simulations)
  const std::vector<double> &density       = scratch_data.density;
  const std::vector<double> &specific_heat = scratch_data.specific_heat;
  const std::vector<double> &present_enthalpy_values =
    scratch_data.present_enthalpy_values;
  const std::vector<std::vector<double>> &previous_enthalpy_values =
    scratch_data.previous_enthalpy_values;

  // Loop and quadrature information
  const auto        &JxW        = scratch_data.JxW;
  const unsigned int n_q_points = scratch_data.n_q_points;
  const unsigned int n_dofs     = scratch_data.n_dofs;
  const double       h          = scratch_data.cell_size;

  // Copy data elements
  auto &strong_residual = copy_data.strong_residual;
  auto &local_rhs       = copy_data.local_rhs;

  // Time stepping information
  const auto method = this->simulation_control->get_assembly_method();
  // Vector for the BDF coefficients
  const Vector<double> &bdf_coefs =
    this->simulation_control->get_bdf_coefficients();
  std::vector<Tensor<1, dim>> temperature_gradient(
    1 + number_of_previous_solutions(method));

  // Loop over the quadrature points
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      // The density is weighted by the void fraction, which is 1 unless the
      // heat equation is volume-averaged (VANS solvers)
      const double rho    = scratch_data.void_fraction_values[q] * density[q];
      const double rho_cp = rho * specific_heat[q];

      const double tau_ggls =
        std::pow(h, scratch_data.fe_values_T.get_fe().degree + 1) / 6. /
        (rho_cp + DBL_MIN);

      temperature_gradient[0] = scratch_data.temperature_gradients[q];

      for (unsigned int p = 0; p < number_of_previous_solutions(method); ++p)
        {
          temperature_gradient[p + 1] =
            scratch_data.previous_temperature_gradients[p][q];
        }

      // The time term is assembled in enthalpy form: rho * sum_p b_p H(T_p)
      double enthalpy_time_derivative =
        bdf_coefs[0] * present_enthalpy_values[q];
      for (unsigned int p = 1; p < bdf_coefs.size(); ++p)
        enthalpy_time_derivative +=
          bdf_coefs[p] * previous_enthalpy_values[p - 1][q];
      const double rho_enthalpy_time_derivative =
        rho * enthalpy_time_derivative;
      strong_residual[q] += rho_enthalpy_time_derivative;

      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const double phi_T_i      = scratch_data.phi_T[q][i];
          const auto   grad_phi_T_i = scratch_data.grad_phi_T[q][i];
          double       local_rhs_i  = -rho_enthalpy_time_derivative * phi_T_i;
          for (unsigned int p = 0; p < number_of_previous_solutions(method) + 1;
               ++p)
            {
              if (GGLS)
                {
                  // ?? why rho_cp * rho_cp
                  local_rhs_i -= rho_cp * rho_cp * tau_ggls * grad_phi_T_i *
                                 bdf_coefs[p] * temperature_gradient[p];
                }
            }
          local_rhs(i) += local_rhs_i * JxW[q];
        }
    } // end loop on quadrature points
}

template class HeatTransferAssemblerBDF<2>;
template class HeatTransferAssemblerBDF<3>;

template <int dim>
void
HeatTransferAssemblerRobinBC<dim>::assemble_matrix(
  const HeatTransferScratchData<dim> &scratch_data,
  StabilizedMethodsCopyData          &copy_data)
{
  if (!scratch_data.is_boundary_cell)
    return;

  auto        &local_matrix = copy_data.local_matrix;
  const double Stefan_Boltzmann_constant =
    this->boundary_conditions_ht.Stefan_Boltzmann_constant;

  for (unsigned int f = 0; f < scratch_data.n_faces; ++f)
    {
      if (!scratch_data.is_boundary_face[f])
        continue;

      if (this->boundary_conditions_ht.type.at(
            scratch_data.boundary_face_id[f]) ==
          BoundaryConditions::HeatTransferBoundaryType::convection_radiation)
        {
          // Robin boundary condition, loop on faces (Newton's cooling law +
          // Stefan-Boltzmann law) implementation similar to deal.ii step-7
          Function<dim> &h_function = *(this->boundary_conditions_ht.h.at(
            scratch_data.boundary_face_id[f]));
          Function<dim> &emissivity_function =
            *(this->boundary_conditions_ht.emissivity.at(
              scratch_data.boundary_face_id[f]));
          for (unsigned int q = 0; q < scratch_data.n_faces_q_points; ++q)
            {
              const double T_face = scratch_data.temperature_face_value[f][q];
              const double JxW    = scratch_data.face_JxW[f][q];
              const Point<dim> &face_quadrature_point =
                scratch_data.face_quadrature_points[f][q];
              const double h = h_function.value(face_quadrature_point);
              const double emissivity =
                emissivity_function.value(face_quadrature_point);
              AssertThrow(emissivity <= 1.0 && emissivity >= 0.0,
                          EmissivityError(emissivity));
              for (unsigned int i = 0; i < scratch_data.n_dofs; ++i)
                {
                  const double phi_face_T_i = scratch_data.phi_face_T[f][q][i];

                  for (unsigned int j = 0; j < scratch_data.n_dofs; ++j)
                    {
                      const double phi_face_T_j =
                        scratch_data.phi_face_T[f][q][j];
                      local_matrix(i, j) +=
                        (h + 4.0 * Stefan_Boltzmann_constant * emissivity *
                               T_face * T_face * T_face) *
                        phi_face_T_i * phi_face_T_j * JxW;
                    }
                }
            }
        }
    }
}

template <int dim>
void
HeatTransferAssemblerRobinBC<dim>::assemble_rhs(
  const HeatTransferScratchData<dim> &scratch_data,
  StabilizedMethodsCopyData          &copy_data)
{
  if (!scratch_data.is_boundary_cell)
    return;

  auto        &local_rhs = copy_data.local_rhs;
  const double Stefan_Boltzmann_constant =
    this->boundary_conditions_ht.Stefan_Boltzmann_constant;

  // Robin boundary condition, loop on faces (Newton's cooling law +
  // Stefan-Boltzmann law) Convection-radiation-flux BC is a combination of
  // convection and radiation. If the Stefan-Boltzmann constant (with default
  // value = 0) is set to 0, only the convection component is considered,
  // whereas if the convection coefficient, h (with default value = 0), is set
  // to 0, only the radiation component is considered. Otherwise, both the
  // convection and radiation are significant on the boundary implementation
  // similar to deal.ii step-7
  for (unsigned int f = 0; f < scratch_data.n_faces; ++f)
    {
      if (!scratch_data.is_boundary_face[f])
        continue;

      if (this->boundary_conditions_ht.type.at(
            scratch_data.boundary_face_id[f]) ==
          BoundaryConditions::HeatTransferBoundaryType::convection_radiation)
        {
          Function<dim> &h_function = *(this->boundary_conditions_ht.h.at(
            scratch_data.boundary_face_id[f]));
          Function<dim> &T_inf_function =
            *(this->boundary_conditions_ht.Tinf.at(
              scratch_data.boundary_face_id[f]));
          Function<dim> &emissivity_function =
            *(this->boundary_conditions_ht.emissivity.at(
              scratch_data.boundary_face_id[f]));
          Function<dim> &heat_flux_bc_function =
            *(this->boundary_conditions_ht.heat_flux_bc.at(
              scratch_data.boundary_face_id[f]));
          for (unsigned int q = 0; q < scratch_data.n_faces_q_points; ++q)
            {
              const double T_face = scratch_data.temperature_face_value[f][q];
              const double JxW    = scratch_data.face_JxW[f][q];
              const Point<dim> &face_quadrature_point =
                scratch_data.face_quadrature_points[f][q];
              const double h     = h_function.value(face_quadrature_point);
              const double T_inf = T_inf_function.value(face_quadrature_point);
              const double emissivity =
                emissivity_function.value(face_quadrature_point);
              AssertThrow(emissivity <= 1.0 && emissivity >= 0.0,
                          EmissivityError(emissivity));
              const double heat_flux_bc =
                heat_flux_bc_function.value(face_quadrature_point);
              for (unsigned int i = 0; i < scratch_data.n_dofs; ++i)
                {
                  const double phi_face_T_i = scratch_data.phi_face_T[f][q][i];
                  local_rhs(i) -= phi_face_T_i *
                                  (h * (T_face - T_inf) +
                                   Stefan_Boltzmann_constant * emissivity *
                                     (T_face * T_face * T_face * T_face -
                                      T_inf * T_inf * T_inf * T_inf) +
                                   heat_flux_bc) *
                                  JxW;
                }
            }
        }
    }
}

template class HeatTransferAssemblerRobinBC<2>;
template class HeatTransferAssemblerRobinBC<3>;

template <int dim>
void
HeatTransferAssemblerViscousDissipation<dim>::assemble_matrix(
  const HeatTransferScratchData<dim> & /*scratch_data*/,
  StabilizedMethodsCopyData &
  /*copy_data*/)
{}

template <int dim>
void
HeatTransferAssemblerViscousDissipation<dim>::assemble_rhs(
  const HeatTransferScratchData<dim> &scratch_data,
  StabilizedMethodsCopyData          &copy_data)
{
  const unsigned int n_q_points = scratch_data.n_q_points;
  const unsigned int n_dofs     = scratch_data.n_dofs;

  const std::vector<double> &dynamic_viscosity_vector =
    scratch_data.dynamic_viscosity;

  // Time steps and inverse time steps which is used for stabilization
  // constant
  std::vector<double> time_steps_vector =
    this->simulation_control->get_time_steps_vector();

  // Copy data elements
  auto &strong_residual_vec = copy_data.strong_residual;
  auto &local_rhs           = copy_data.local_rhs;

  // assembling right hand side
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      // Gather physical properties in case of mono fluids simulations (to be
      // modified by cell in case of multiple fluids simulations)
      const double dynamic_viscosity = dynamic_viscosity_vector[q];

      // Store JxW in local variable for faster access
      const double JxW = scratch_data.fe_values_T.JxW(q);

      const auto velocity_gradient_fd =
        scratch_data.velocity_gradient_values[q];

      const double viscous_heating =
        dynamic_viscosity *
        scalar_product(velocity_gradient_fd + transpose(velocity_gradient_fd),
                       transpose(velocity_gradient_fd));

      // Calculate the strong residual for GLS stabilization
      strong_residual_vec[q] -= viscous_heating;

      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const auto phi_T_i = scratch_data.phi_T[q][i];

          local_rhs(i) += viscous_heating * phi_T_i * JxW;
        }
    }
}

template class HeatTransferAssemblerViscousDissipation<2>;
template class HeatTransferAssemblerViscousDissipation<3>;

template <int dim>
void
HeatTransferAssemblerViscousDissipationCLS<dim>::assemble_matrix(
  const HeatTransferScratchData<dim> & /*scratch_data*/,
  StabilizedMethodsCopyData &
  /*copy_data*/)
{}

template <int dim>
void
HeatTransferAssemblerViscousDissipationCLS<dim>::assemble_rhs(
  const HeatTransferScratchData<dim> &scratch_data,
  StabilizedMethodsCopyData          &copy_data)
{
  const unsigned int n_q_points = scratch_data.n_q_points;
  const unsigned int n_dofs     = scratch_data.n_dofs;

  const std::vector<double> &dynamic_viscosity_vector =
    scratch_data.dynamic_viscosity;

  double viscous_dissipation_coefficient(0.);

  // Time steps and inverse time steps which is used for stabilization
  // constant
  std::vector<double> time_steps_vector =
    this->simulation_control->get_time_steps_vector();

  // Copy data elements
  auto &strong_residual_vec = copy_data.strong_residual;
  auto &local_rhs           = copy_data.local_rhs;

  // assembling right hand side
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      // Gather physical properties in case of mono fluids simulations (to be
      // modified by cell in case of multiple fluids simulations)
      const double dynamic_viscosity = dynamic_viscosity_vector[q];

      // Store JxW in local variable for faster access
      const double JxW = scratch_data.fe_values_T.JxW(q);

      const auto velocity_gradient_fd =
        scratch_data.velocity_gradient_values[q];

      // Manage viscous dissipation application on specified fluid
      const double filtered_phase_value_q =
        scratch_data.filtered_phase_values[q];
      if (this->viscous_dissipative_fluid ==
          Parameters::FluidIndicator::fluid_1)
        {
          // if phase = 0, no viscous dissipation
          // if phase = 1, maximum viscous dissipation
          viscous_dissipation_coefficient = filtered_phase_value_q;
        }
      else if (this->viscous_dissipative_fluid ==
               Parameters::FluidIndicator::fluid_0)
        {
          // if phase = 1, no viscous dissipation
          // if phase = 0, maximum viscous dissipation
          viscous_dissipation_coefficient = 1. - filtered_phase_value_q;
        }
      else if (this->viscous_dissipative_fluid ==
               Parameters::FluidIndicator::both)
        {
          // maximum viscous dissipation everywhere
          viscous_dissipation_coefficient = 1.;
        }
      else
        {
          throw(
            std::runtime_error("Invalid viscous dissipative fluid. "
                               "Options are 'fluid_0', 'fluid_1' or 'both'."));
        }

      const double viscous_heating =
        viscous_dissipation_coefficient * dynamic_viscosity *
        scalar_product(velocity_gradient_fd + transpose(velocity_gradient_fd),
                       transpose(velocity_gradient_fd));

      // Calculate the strong residual for GLS stabilization
      strong_residual_vec[q] -= viscous_heating;

      // assemble the rhs
      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const auto phi_T_i = scratch_data.phi_T[q][i];

          local_rhs(i) += viscous_heating * phi_T_i * JxW;
        }
    }
}

template class HeatTransferAssemblerViscousDissipationCLS<2>;
template class HeatTransferAssemblerViscousDissipationCLS<3>;

template <int dim>
void
HeatTransferAssemblerDCDDstabilization<dim>::assemble_matrix(
  const HeatTransferScratchData<dim> &scratch_data,
  StabilizedMethodsCopyData          &copy_data)
{
  // Gather physical properties in case of mono fluids simulations (to be
  // modified by cell in case of multiple fluids simulations)
  const std::vector<double> &density       = scratch_data.density;
  const std::vector<double> &specific_heat = scratch_data.specific_heat;

  // Loop and quadrature information
  const auto        &JxW_vec    = scratch_data.JxW;
  const unsigned int n_q_points = scratch_data.n_q_points;
  const double       h          = scratch_data.cell_size;
  const unsigned int n_dofs     = scratch_data.n_dofs;

  // Copy data elements
  auto &local_matrix = copy_data.local_matrix;

  // assembling local matrix and right hand side
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      // The void fraction is 1 unless the heat equation is volume-averaged
      // (VANS solvers)
      const double rho_cp =
        scratch_data.void_fraction_values[q] * density[q] * specific_heat[q];

      const auto method = this->simulation_control->get_assembly_method();

      // Store JxW in local variable for faster access
      const double JxW = JxW_vec[q];

      const auto velocity = scratch_data.velocity_values[q];

      // Calculation of the magnitude of the velocity for the stabilization
      // parameter
      const double u_mag = std::max(velocity.norm(), 1e-12);

      // Temperature gradient information for DCDD stabilization
      Tensor<1, dim> dcdd_temperature_gradient =
        is_steady(method) ? scratch_data.temperature_gradients[q] :
                            scratch_data.previous_temperature_gradients[0][q];

      // Implementation of a Discontinuity-Capturing Directional Dissipation
      // (DCDD) shock capturing scheme. For more information see Tezduyar,
      // T. E. (2003). Computation of moving boundaries and interfaces and
      // stabilization parameters. International Journal for Numerical
      // Methods in Fluids, 43(5), 555-575. Our implementation is based on
      // equations (70) and (79), which are adapted for the heat transfer
      // solver.

      // In Tezduyar 2003, this is denoted r in equation (67). The velocity is
      // replaced by the temperature.
      Tensor<1, dim> temperature_gradient_unit_vector =
        dcdd_temperature_gradient / (dcdd_temperature_gradient.norm() + 1e-12);

      // In Tezduyar 2003, this is denoted s in equation (67)
      Tensor<1, dim> velocity_unit_vector =
        velocity / (velocity.norm() + 1e-12);

      // Directionality tensor describing [rr - (r⋅s)^2*ss]
      Tensor<2, dim> dir_tensor =
        outer_product(temperature_gradient_unit_vector,
                      temperature_gradient_unit_vector) -
        (Utilities::fixed_power<2>(scalar_product(
           temperature_gradient_unit_vector, velocity_unit_vector)) *
         outer_product(velocity_unit_vector, velocity_unit_vector));

      // Calculate the artificial viscosity of the shock capture as in equation
      // (79) of Tezduyar 2003
      const double nu_dcdd = 0.5 * h * h * u_mag *
                             dcdd_temperature_gradient.norm() /
                             scratch_data.global_delta_T_ref;

      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          // The directionality tensor is symmetric
          const Tensor<1, dim> dcdd_grad_phi_T_i =
            rho_cp * nu_dcdd * JxW *
            (dir_tensor * scratch_data.grad_phi_T[q][i]);

          for (unsigned int j = 0; j < n_dofs; ++j)
            {
              // DCDD shock capturing
              local_matrix(i, j) +=
                dcdd_grad_phi_T_i * scratch_data.grad_phi_T[q][j];
            }
        }

    } // end loop on quadrature points
}

template <int dim>
void
HeatTransferAssemblerDCDDstabilization<dim>::assemble_rhs(
  const HeatTransferScratchData<dim> &scratch_data,
  StabilizedMethodsCopyData          &copy_data)
{
  const auto         method = this->simulation_control->get_assembly_method();
  const unsigned int n_q_points = scratch_data.n_q_points;
  const double       h          = scratch_data.cell_size;
  const unsigned int n_dofs     = scratch_data.n_dofs;

  const std::vector<double> &density       = scratch_data.density;
  const std::vector<double> &specific_heat = scratch_data.specific_heat;

  // Copy data elements
  auto &local_rhs = copy_data.local_rhs;

  // assembling right hand side
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      const Tensor<1, dim> temperature_gradient =
        scratch_data.temperature_gradients[q];

      // Gather physical properties in case of mono fluids simulations (to be
      // modified by cell in case of multiple fluids simulations)
      // The void fraction is 1 unless the heat equation is volume-averaged
      // (VANS solvers)
      const double rho_cp =
        scratch_data.void_fraction_values[q] * density[q] * specific_heat[q];

      // Store JxW in local variable for faster access
      const double JxW = scratch_data.fe_values_T.JxW(q);

      const auto velocity = scratch_data.velocity_values[q];

      // Calculation of the magnitude of the velocity for the
      // stabilization parameter
      const double u_mag = std::max(velocity.norm(), 1e-12);

      // Temperature gradient information for DCDD stabilization
      Tensor<1, dim> dcdd_temperature_gradient =
        is_steady(method) ? scratch_data.temperature_gradients[q] :
                            scratch_data.previous_temperature_gradients[0][q];

      // Implementation of a Discontinuity-Capturing Directional Dissipation
      // (DCDD) shock capturing scheme. For more information see Tezduyar,
      // T. E. (2003). Computation of moving boundaries and interfaces and
      // stabilization parameters. International Journal for Numerical
      // Methods in Fluids, 43(5), 555-575. Our implementation is based on
      // equations (70) and (79), which are adapted for the heat transfer
      // solver.

      // In Tezduyar 2003, this is denoted r in equation (67)
      Tensor<1, dim> temperature_gradient_unit_vector =
        dcdd_temperature_gradient / (dcdd_temperature_gradient.norm() + 1e-12);

      // In Tezduyar 2003, this is denoted s in equation (67)
      Tensor<1, dim> velocity_unit_vector =
        velocity / (velocity.norm() + 1e-12);

      // Directionality tensor [rr - (r⋅s)^2*ss]
      Tensor<2, dim> dir_tensor =
        outer_product(temperature_gradient_unit_vector,
                      temperature_gradient_unit_vector) -
        (Utilities::fixed_power<2>(scalar_product(
           temperature_gradient_unit_vector, velocity_unit_vector)) *
         outer_product(velocity_unit_vector, velocity_unit_vector));

      // Calculate the artificial viscosity of the shock capture as in equation
      // (79) of Tezduyar 2003
      const double nu_dcdd = 0.5 * h * h * u_mag *
                             dcdd_temperature_gradient.norm() /
                             scratch_data.global_delta_T_ref;

      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const auto grad_phi_T_i = scratch_data.grad_phi_T[q][i];

          // DCDD shock capturing
          local_rhs(i) -=
            rho_cp * nu_dcdd *
            (scalar_product(grad_phi_T_i, dir_tensor * temperature_gradient)) *
            JxW;
        }

    } // end loop on quadrature points
}

template class HeatTransferAssemblerDCDDstabilization<2>;
template class HeatTransferAssemblerDCDDstabilization<3>;

template <int dim>
void
HeatTransferAssemblerLaserExponentialDecay<dim>::assemble_matrix(
  const HeatTransferScratchData<dim> & /*scratch_data*/,
  StabilizedMethodsCopyData & /*copy_data*/)
{}

template <int dim>
void
HeatTransferAssemblerLaserExponentialDecay<dim>::assemble_rhs(
  const HeatTransferScratchData<dim> &scratch_data,
  StabilizedMethodsCopyData          &copy_data)
{
  // Laser parameters
  const double concentration_factor = laser_parameters->concentration_factor;
  const double laser_power          = laser_parameters->laser_power;
  const double absorptivity         = laser_parameters->laser_absorptivity;
  const double penetration_depth    = laser_parameters->penetration_depth;
  const double laser_start_time     = laser_parameters->start_time;
  const double laser_end_time       = laser_parameters->end_time;
  const double beam_radius          = laser_parameters->beam_radius;
  const bool   beam_direction       = laser_parameters->beam_direction;
  const double current_time = this->simulation_control->get_current_time();

  if (current_time >= laser_start_time && current_time <= laser_end_time)
    {
      // Get laser path
      Function<dim> &laser_scan_path = *(laser_parameters->laser_scan_path);
      laser_scan_path.set_time(current_time);

      // For the laser heat source calculations, we need the radial distance, r,
      // (in a dim-1 dimensional plane perpendicular to the laser beam
      // direction) between the laser focal point and the quadrature points, as
      // well as the axial distance, z, (in a laser emission direction) between
      // the laser focal point and the quadrature points, separately. Hence, we
      // get the laser location (laser_location) as a Point<dim>, in which the
      // first and second components show the position of the laser focal point
      // in a plane perpendicular to the emission direction, and the (dim-1)th
      // component denotes the position of the laser focal point in the
      // direction of emission. Then we use dim-1 auxiliary variables
      // (Point<dim-1> laser_location_on_surface) to store the position of the
      // laser focal point in the perpendicular plane to the emission direction,
      // and double laser_location_in_depth to store the position of the laser
      // focal point in the direction of emission.

      // Get laser location
      Point<dim> laser_location;
      laser_location[0] = laser_scan_path.value(
        laser_location, laser_parameters->perpendicular_plane_coordinate_one);
      if constexpr (dim == 3)
        {
          laser_location[1] = laser_scan_path.value(
            laser_location,
            laser_parameters->perpendicular_plane_coordinate_two);
        }

      // Get laser location in depth (direction of emission).
      double laser_location_in_depth = 0.0;
      laser_location[dim - 1] =
        laser_scan_path.value(laser_location,
                              laser_parameters->beam_orientation_coordinate);
      laser_location_in_depth = laser_location[dim - 1];

      // Get laser location on the operation surface
      Point<dim - 1> laser_location_on_surface;
      for (int d = 0; d < dim - 1; d++)
        laser_location_on_surface[d] = laser_location[d];

      const unsigned int n_q_points = scratch_data.n_q_points;
      const unsigned int n_dofs     = scratch_data.n_dofs;

      // Copy data elements
      auto &strong_residual = copy_data.strong_residual;
      auto &local_rhs       = copy_data.local_rhs;

      // assembling right hand side
      for (unsigned int q = 0; q < n_q_points; ++q)
        {
          // Get quadrature point location on surface to calculate its distance
          // from the laser focal point in a perpendicular plane to the
          // direction of emission
          Point<dim - 1> quadrature_point_on_surface;
          quadrature_point_on_surface[0] =
            scratch_data.quadrature_points
              [q][laser_parameters->perpendicular_plane_coordinate_one];
          if constexpr (dim == 3)
            {
              quadrature_point_on_surface[1] =
                scratch_data.quadrature_points
                  [q][laser_parameters->perpendicular_plane_coordinate_two];
            }

          // Get quadrature point depth to calculate its distance from the laser
          // focal point in the direction of emission. Note that in
          // two-dimensional simulations, this variable is always equal to zero
          const double quadrature_point_depth =
            scratch_data.quadrature_points[q][laser_parameters
                                                ->beam_orientation_coordinate];

          // if the laser beam is in negative direction and
          // quadrature_point_depth is smaller than the laser_location_in_depth,
          // or the laser beam is in positive direction and
          // quadrature_point_depth is larger than laser_location_in_depth we
          // need to apply the laser on the quadrature point, otherwise it is
          // zero
          double laser_quadrature_point_distance_in_depth = 0.0;
          if ((beam_direction == 0 &&
               quadrature_point_depth <= laser_location_in_depth) |
              (beam_direction == 1 &&
               quadrature_point_depth >= laser_location_in_depth))
            laser_quadrature_point_distance_in_depth =
              std::abs(quadrature_point_depth - laser_location_in_depth);

          // Store JxW in local variable for faster access
          const double JxW = scratch_data.fe_values_T.JxW(q);

          // Calculate the strong residual for GLS stabilization
          const double laser_heat_source =
            (concentration_factor * absorptivity * laser_power /
             (M_PI * beam_radius * beam_radius * penetration_depth)) *
            exp(-1.0 * concentration_factor *
                std::pow(laser_location_on_surface.distance(
                           quadrature_point_on_surface),
                         2.0) /
                (beam_radius * beam_radius)) *
            exp(-1.0 * laser_quadrature_point_distance_in_depth /
                penetration_depth);
          strong_residual[q] -= laser_heat_source;

          for (unsigned int i = 0; i < n_dofs; ++i)
            {
              const auto phi_T_i = scratch_data.phi_T[q][i];

              // rhs for : eta * alpha * P / (pi * R^2 * mu) * exp(-eta * r^2 /
              // R^2) * exp(-|z| / mu) where eta, alpha, P, R, mu, r and z
              // denote concentration factor, absorptivity, laser power, beam
              // radius, penetration depth, radial distance from the laser focal
              // point, and axial distance from the laser focal point,
              // respectively.
              local_rhs(i) += laser_heat_source * phi_T_i * JxW;
            }
        } // end loop on quadrature points
    }
}

template class HeatTransferAssemblerLaserExponentialDecay<2>;
template class HeatTransferAssemblerLaserExponentialDecay<3>;

template <int dim>
void
HeatTransferAssemblerLaserGaussianHeatFluxCLSInterface<dim>::assemble_matrix(
  const HeatTransferScratchData<dim> & /*scratch_data*/,
  StabilizedMethodsCopyData & /*copy_data*/)
{}

template <int dim>
void
HeatTransferAssemblerLaserGaussianHeatFluxCLSInterface<dim>::assemble_rhs(
  const HeatTransferScratchData<dim> &scratch_data,
  StabilizedMethodsCopyData          &copy_data)
{
  // Laser parameters
  const double concentration_factor = laser_parameters->concentration_factor;
  const double laser_power          = laser_parameters->laser_power;
  const double absorptivity         = laser_parameters->laser_absorptivity;
  const double laser_start_time     = laser_parameters->start_time;
  const double laser_end_time       = laser_parameters->end_time;
  const double beam_radius          = laser_parameters->beam_radius;
  const double current_time = this->simulation_control->get_current_time();

  if (current_time >= laser_start_time && current_time <= laser_end_time)
    {
      // Get laser path
      Function<dim> &laser_scan_path = *(laser_parameters->laser_scan_path);
      laser_scan_path.set_time(current_time);

      // For the laser heat source calculations, we need the radial distance, r,
      // (in a dim-1 dimensional plane perpendicular to the laser beam
      // direction) between the laser focal point and the quadrature points.
      // Here, the focal point is any given point on the laser's axis.
      // Hence, we get the laser location (laser_location) as a Point<dim>, in
      // which the first and second components show the position of the laser
      // focal point in a plane perpendicular to the emission direction.
      // Then we use dim-1 auxiliary variables (Point<dim-1>
      // laser_location_on_surface) to store the position of the laser focal
      // point in the perpendicular plane to the emission direction.

      // Get laser location
      Point<dim> laser_location;
      for (int d = 0; d < dim; ++d)
        {
          laser_location[d] = laser_scan_path.value(laser_location, d);
        }

      // Get laser location on the operation surface
      Point<dim - 1> laser_location_on_surface;
      for (int d = 0; d < dim - 1; d++)
        laser_location_on_surface[d] = laser_location[d];

      const unsigned int n_q_points = scratch_data.n_q_points;
      const unsigned int n_dofs     = scratch_data.n_dofs;

      // Copy data elements
      auto &strong_residual = copy_data.strong_residual;
      auto &local_rhs       = copy_data.local_rhs;

      // assembling right hand side
      for (unsigned int q = 0; q < n_q_points; ++q)
        {
          // Store JxW in local variable for faster access
          const double JxW = scratch_data.fe_values_T.JxW(q);

          const double filtered_phase_gradient_value_q_norm =
            scratch_data.filtered_phase_gradient_values[q].norm();

          const double r = LetheGridTools::find_point_line_distance(
            laser_location,
            laser_parameters->beam_axis,
            scratch_data.quadrature_points[q]);

          // Calculate the strong residual for GLS stabilization
          const double incidence_angle_factor =
            (laser_parameters->enable_angle_of_incidence_dependence) ?
              scratch_data.phase_gradient_values[q] *
                laser_parameters->beam_axis /
                (scratch_data.phase_gradient_values[q].norm() *
                   laser_parameters->beam_axis.norm() +
                 1e-16) :
              1.0;

          double laser_heat_source =
            incidence_angle_factor * absorptivity * laser_power *
            exp(-1.0 * concentration_factor * std::pow(r, 2.0) /
                (beam_radius * beam_radius));

          if constexpr (dim == 2)
            {
              laser_heat_source *=
                2 * sqrt(concentration_factor) /
                (sqrt(std::pow(M_PI, 3)) * beam_radius * beam_radius);
            }
          if constexpr (dim == 3)
            {
              laser_heat_source *=
                concentration_factor / (M_PI * beam_radius * beam_radius);
            }

          strong_residual[q] -=
            filtered_phase_gradient_value_q_norm * laser_heat_source;

          for (unsigned int i = 0; i < n_dofs; ++i)
            {
              const auto phi_T_i = scratch_data.phi_T[q][i];

              // rhs for: eta * alpha * P / (pi * R^2) * exp(-eta * r^2 /
              // R^2) * \grad_phi_norm where eta, alpha, P, R, and r denote the
              // concentration factor, absorptivity, laser power, beam radius,
              // radial distance from the laser focal point, and filtered phase
              // fraction gradient L2 norm, respectively.
              local_rhs(i) += filtered_phase_gradient_value_q_norm *
                              laser_heat_source * phi_T_i * JxW;
            }
        } // end loop on quadrature points
    }
}

template class HeatTransferAssemblerLaserGaussianHeatFluxCLSInterface<2>;
template class HeatTransferAssemblerLaserGaussianHeatFluxCLSInterface<3>;

template <int dim>
void
HeatTransferAssemblerLaserExponentialDecayCLS<dim>::assemble_matrix(
  const HeatTransferScratchData<dim> & /*scratch_data*/,
  StabilizedMethodsCopyData & /*copy_data*/)
{}

template <int dim>
void
HeatTransferAssemblerLaserExponentialDecayCLS<dim>::assemble_rhs(
  const HeatTransferScratchData<dim> &scratch_data,
  StabilizedMethodsCopyData          &copy_data)
{
  // Laser parameters
  const double concentration_factor = laser_parameters->concentration_factor;
  const double laser_power          = laser_parameters->laser_power;
  const double absorptivity         = laser_parameters->laser_absorptivity;
  const double penetration_depth    = laser_parameters->penetration_depth;
  const double laser_start_time     = laser_parameters->start_time;
  const double laser_end_time       = laser_parameters->end_time;
  const double beam_radius          = laser_parameters->beam_radius;
  const bool   beam_direction       = laser_parameters->beam_direction;
  const double current_time = this->simulation_control->get_current_time();

  if (current_time >= laser_start_time && current_time <= laser_end_time)
    {
      // Get laser path
      Function<dim> &laser_scan_path = *(laser_parameters->laser_scan_path);
      laser_scan_path.set_time(current_time);

      // For the laser heat source calculations, we need the radial distance, r,
      // (in a dim-1 dimensional plane perpendicular to the laser beam
      // direction) between the laser focal point and the quadrature points, as
      // well as the axial distance, z, (in a laser emission direction) between
      // the laser focal point and the quadrature points, separately. Hence, we
      // get the laser location (laser_location) as a Point<dim>, in which the
      // first and second components show the position of the laser focal point
      // in a plane perpendicular to the emission direction, and the (dim-1)th
      // component denotes the position of the laser focal point in the
      // direction of emission. Then we use dim-1 auxiliary variables
      // (Point<dim-1> laser_location_on_surface) to store the position of the
      // laser focal point in the perpendicular plane to the emission direction,
      // and double laser_location_in_depth to store the position of the laser
      // focal point in the direction of emission.

      // Get laser location
      Point<dim> laser_location;
      laser_location[0] = laser_scan_path.value(
        laser_location, laser_parameters->perpendicular_plane_coordinate_one);
      if constexpr (dim == 3)
        {
          laser_location[1] = laser_scan_path.value(
            laser_location,
            laser_parameters->perpendicular_plane_coordinate_two);
        }

      // Get laser location in depth (direction of emission).
      double laser_location_in_depth = 0.0;
      laser_location[dim - 1] =
        laser_scan_path.value(laser_location,
                              laser_parameters->beam_orientation_coordinate);
      laser_location_in_depth = laser_location[dim - 1];

      // Get laser location on the operation surface
      Point<dim - 1> laser_location_on_surface;
      for (int d = 0; d < dim - 1; d++)
        laser_location_on_surface[d] = laser_location[d];

      const unsigned int n_q_points = scratch_data.n_q_points;
      const unsigned int n_dofs     = scratch_data.n_dofs;

      // Copy data elements
      auto &strong_residual = copy_data.strong_residual;
      auto &local_rhs       = copy_data.local_rhs;

      // assembling right hand side
      for (unsigned int q = 0; q < n_q_points; ++q)
        {
          // Get quadrature point location on surface to calculate its distance
          // from the laser focal point in a perpendicular plane to the
          // direction of emission
          Point<dim - 1> quadrature_point_on_surface;
          quadrature_point_on_surface[0] =
            scratch_data.quadrature_points
              [q][laser_parameters->perpendicular_plane_coordinate_one];
          if constexpr (dim == 3)
            {
              quadrature_point_on_surface[1] =
                scratch_data.quadrature_points
                  [q][laser_parameters->perpendicular_plane_coordinate_two];
            }

          // Get quadrature point depth to calculate its distance from the laser
          // focal point in the direction of emission. Note that in
          // two-dimensional simulations, this variable is always equal to zero
          const double quadrature_point_depth =
            scratch_data.quadrature_points[q][laser_parameters
                                                ->beam_orientation_coordinate];

          // if the laser beam is in negative direction and
          // quadrature_point_depth is smaller than the laser_location_in_depth,
          // or the laser beam is in positive direction and
          // quadrature_point_depth is larger than laser_location_in_depth we
          // need to apply the laser on the quadrature point, otherwise it is
          // zero
          double laser_quadrature_point_distance_in_depth = 0.0;
          if ((beam_direction == 0 &&
               quadrature_point_depth <= laser_location_in_depth) |
              (beam_direction == 1 &&
               quadrature_point_depth >= laser_location_in_depth))
            laser_quadrature_point_distance_in_depth =
              std::abs(quadrature_point_depth - laser_location_in_depth);

          // Store JxW in local variable for faster access
          const double JxW = scratch_data.fe_values_T.JxW(q);

          const double filtered_phase_value_q =
            scratch_data.filtered_phase_values[q];

          // Calculate the strong residual for GLS stabilization
          const double laser_heat_source =
            (concentration_factor * absorptivity * laser_power /
             (M_PI * beam_radius * beam_radius * penetration_depth)) *
            exp(-1.0 * concentration_factor *
                std::pow(laser_location_on_surface.distance(
                           quadrature_point_on_surface),
                         2.0) /
                (beam_radius * beam_radius)) *
            exp(-1.0 * laser_quadrature_point_distance_in_depth /
                penetration_depth);
          strong_residual[q] -= filtered_phase_value_q * laser_heat_source;

          for (unsigned int i = 0; i < n_dofs; ++i)
            {
              const auto phi_T_i = scratch_data.phi_T[q][i];

              // rhs for : phase * eta * alpha * P / (pi * R^2 * mu) *
              // exp(-eta * r^2 / R^2) * exp(-|z| / mu) where phase, eta, alpha,
              // P, R, mu, r and z denote the phase (from the CLS) concentration
              // factor, absorptivity, laser power, beam radius, penetration
              // depth, radial distance from the laser focal point, and axial
              // distance from the laser focal point, respectively. The phase
              // is used here so that the laser source is only applied in the
              // metal (when phase is non-null).

              local_rhs(i) +=
                filtered_phase_value_q * laser_heat_source * phi_T_i * JxW;
            }
        } // end loop on quadrature points
    }
}

template class HeatTransferAssemblerLaserExponentialDecayCLS<2>;
template class HeatTransferAssemblerLaserExponentialDecayCLS<3>;

template <int dim>
void
HeatTransferAssemblerLaserUniformHeatFluxCLSInterface<dim>::assemble_matrix(
  const HeatTransferScratchData<dim> & /*scratch_data*/,
  StabilizedMethodsCopyData & /*copy_data*/)
{}

template <int dim>
void
HeatTransferAssemblerLaserUniformHeatFluxCLSInterface<dim>::assemble_rhs(
  const HeatTransferScratchData<dim> &scratch_data,
  StabilizedMethodsCopyData          &copy_data)
{
  // Laser parameters
  const double laser_power      = laser_parameters->laser_power;
  const double absorptivity     = laser_parameters->laser_absorptivity;
  const double laser_start_time = laser_parameters->start_time;
  const double laser_end_time   = laser_parameters->end_time;
  const double beam_radius      = laser_parameters->beam_radius;
  const double current_time     = this->simulation_control->get_current_time();

  if (current_time >= laser_start_time && current_time <= laser_end_time)
    {
      // Get laser path
      Function<dim> &laser_scan_path = *(laser_parameters->laser_scan_path);
      laser_scan_path.set_time(current_time);

      // For the laser heat source calculations, we need the radial distance, r,
      // (in a dim-1 dimensional plane perpendicular to the laser beam
      // direction) between the laser focal point and the quadrature points.
      // Here, the focal point is any given point on the laser's axis.
      // Hence, we get the laser location (laser_location) as a Point<dim>, in
      // which the first and second components show the position of the laser
      // focal point in a plane perpendicular to the emission direction.
      // Then we use dim-1 auxiliary variables (Point<dim-1>
      // laser_location_on_surface) to store the position of the laser focal
      // point in the perpendicular plane to the emission direction.

      // Get laser location
      Point<dim> laser_location;
      laser_location[0] = laser_scan_path.value(
        laser_location, laser_parameters->perpendicular_plane_coordinate_one);
      if constexpr (dim == 3)
        {
          laser_location[1] = laser_scan_path.value(
            laser_location,
            laser_parameters->perpendicular_plane_coordinate_two);
        }

      // Get laser location on the operation surface
      Point<dim - 1> laser_location_on_surface;
      for (int d = 0; d < dim - 1; d++)
        laser_location_on_surface[d] = laser_location[d];

      const unsigned int n_q_points = scratch_data.n_q_points;
      const unsigned int n_dofs     = scratch_data.n_dofs;

      // Copy data elements
      auto &strong_residual = copy_data.strong_residual;
      auto &local_rhs       = copy_data.local_rhs;

      // assembling right-hand side
      for (unsigned int q = 0; q < n_q_points; ++q)
        {
          // Get quadrature point location on surface to calculate its distance
          // from the laser focal point in a perpendicular plane to the
          // direction of emission
          Point<dim - 1> quadrature_point_on_surface;
          quadrature_point_on_surface[0] =
            scratch_data.quadrature_points
              [q][laser_parameters->perpendicular_plane_coordinate_one];
          if constexpr (dim == 3)
            {
              quadrature_point_on_surface[1] =
                scratch_data.quadrature_points
                  [q][laser_parameters->perpendicular_plane_coordinate_two];
            }

          // Store JxW in local variable for faster access
          const double JxW = scratch_data.fe_values_T.JxW(q);

          const double filtered_phase_gradient_value_q_norm =
            scratch_data.filtered_phase_gradient_values[q].norm();

          // Calculate the strong residual for GLS stabilization

          double laser_heat_source = 0.0;

          const double incidence_angle_factor =
            (laser_parameters->enable_angle_of_incidence_dependence) ?
              scratch_data.phase_gradient_values[q] *
                laser_parameters->beam_axis /
                (scratch_data.phase_gradient_values[q].norm() *
                   laser_parameters->beam_axis.norm() +
                 1e-16) :
              1.0;

          if (laser_location_on_surface.distance(quadrature_point_on_surface) <
              beam_radius)
            {
              laser_heat_source = incidence_angle_factor * absorptivity *
                                  laser_power /
                                  (M_PI * beam_radius * beam_radius);
            }
          strong_residual[q] -=
            filtered_phase_gradient_value_q_norm * laser_heat_source;

          for (unsigned int i = 0; i < n_dofs; ++i)
            {
              const auto phi_T_i = scratch_data.phi_T[q][i];

              local_rhs(i) += filtered_phase_gradient_value_q_norm *
                              laser_heat_source * phi_T_i * JxW;
            }
        } // end loop on quadrature points
    }
}

template class HeatTransferAssemblerLaserUniformHeatFluxCLSInterface<2>;
template class HeatTransferAssemblerLaserUniformHeatFluxCLSInterface<3>;

template <int dim>
void
HeatTransferAssemblerFreeSurfaceRadiationCLS<dim>::assemble_matrix(
  const HeatTransferScratchData<dim> &scratch_data,
  StabilizedMethodsCopyData          &copy_data)
{
  // Loop and quadrature information
  const unsigned int n_q_points = scratch_data.n_q_points;
  const unsigned int n_dofs     = scratch_data.n_dofs;

  // Copy data elements
  auto &strong_jacobian_vec = copy_data.strong_jacobian;
  auto &local_matrix        = copy_data.local_matrix;

  const double Stefan_Boltzmann_constant =
    laser_parameters->radiation.Stefan_Boltzmann_constant;

  const double emissivity = laser_parameters->radiation.emissivity;

  // assembling local matrix and right hand side
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      const double temperature = scratch_data.present_temperature_values[q];

      const Tensor<1, dim> filtered_phase_gradient_q =
        scratch_data.filtered_phase_gradient_values[q];
      // Store JxW in local variable for faster access
      const double JxW = scratch_data.fe_values_T.JxW(q);

      // Update the strong Jacobian with the radiation sink contribution
      for (unsigned int j = 0; j < n_dofs; ++j)
        strong_jacobian_vec[q][j] +=
          filtered_phase_gradient_q.norm() *
          (4.0 * Stefan_Boltzmann_constant * emissivity * temperature *
           temperature * temperature) *
          scratch_data.phi_T[q][j];

      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const auto phi_T_i = scratch_data.phi_T[q][i];

          for (unsigned int j = 0; j < n_dofs; ++j)
            {
              const auto phi_T_j = scratch_data.phi_T[q][j];

              // Matrix coefficients for the linearised radiation sink term at
              // the free surface (air/metal interface): |grad phi'| * 4 *
              // sigma * epsilon * T^3, where |grad phi'| is the filtered
              // phase gradient norm (which indicates an interface between the
              // metal and air if non-null), sigma is the Stefan Boltzmann
              // constant, epsilon is the emissivity of the free surface and T
              // is the current temperature.
              local_matrix(i, j) +=
                filtered_phase_gradient_q.norm() *
                (4.0 * Stefan_Boltzmann_constant * emissivity * temperature *
                 temperature * temperature) *
                phi_T_i * phi_T_j * JxW;
            }
        }
    } // end loop on quadrature points
}

template <int dim>
void
HeatTransferAssemblerFreeSurfaceRadiationCLS<dim>::assemble_rhs(
  const HeatTransferScratchData<dim> &scratch_data,
  StabilizedMethodsCopyData          &copy_data)
{
  // Loop and quadrature information
  const unsigned int n_q_points = scratch_data.n_q_points;
  const unsigned int n_dofs     = scratch_data.n_dofs;

  // Copy data elements
  auto &strong_residual_vec = copy_data.strong_residual;
  auto &local_rhs           = copy_data.local_rhs;

  const double Stefan_Boltzmann_constant =
    laser_parameters->radiation.Stefan_Boltzmann_constant;

  const double emissivity = laser_parameters->radiation.emissivity;
  const double T_inf      = laser_parameters->radiation.Tinf;

  // assembling local matrix and right hand side
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      const double temperature = scratch_data.present_temperature_values[q];

      const Tensor<1, dim> filtered_phase_gradient_q =
        scratch_data.filtered_phase_gradient_values[q];
      // Store JxW in local variable for faster access
      const double JxW = scratch_data.fe_values_T.JxW(q);

      const double radiation_sink =
        filtered_phase_gradient_q.norm() * Stefan_Boltzmann_constant *
        emissivity *
        (temperature * temperature * temperature * temperature -
         T_inf * T_inf * T_inf * T_inf);

      // Calculate the strong residual for GLS stabilization
      strong_residual_vec[q] += radiation_sink;

      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const auto phi_T_i = scratch_data.phi_T[q][i];

          // Rhs for the linearised radiation sink term at the melt pool free
          // surface: |grad alpha|* sigma * epsilon * (T^3 - T_inf^3),
          // where |grad alpha| is the phase gradient norm (which indicates an
          // interface between the metal and air if non-null), sigma is the
          // Stefan Boltzmann constant, epsilon is the emissivity of the free
          // surface, T is the current temperature and T_inf is the reference
          // (environment) temperature.
          local_rhs(i) -= radiation_sink * phi_T_i * JxW;
        }

    } // end loop on quadrature points
}

template class HeatTransferAssemblerFreeSurfaceRadiationCLS<2>;
template class HeatTransferAssemblerFreeSurfaceRadiationCLS<3>;

template <int dim>
void
HeatTransferAssemblerCLSEvaporation<dim>::assemble_matrix(
  const HeatTransferScratchData<dim> &scratch_data,
  StabilizedMethodsCopyData          &copy_data)
{
  // Loop and quadrature informations
  const unsigned int n_q_points = scratch_data.n_q_points;
  const unsigned int n_dofs     = scratch_data.n_dofs;

  // Copy data elements
  auto &strong_jacobian_vec = copy_data.strong_jacobian;
  auto &local_matrix        = copy_data.local_matrix;

  // assembling local matrix and right hand side
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      const double temperature = scratch_data.present_temperature_values[q];

      std::map<field, double> field_value;
      field_value[field::temperature] = temperature;

      const double evaporative_heat_flux_jacobian =
        this->evaporation_model->heat_flux_jacobian(field_value,
                                                    field::temperature);

      const Tensor<1, dim> filtered_phase_gradient_q =
        scratch_data.filtered_phase_gradient_values[q];

      // Store JxW in local variable for faster access
      const double JxW = scratch_data.fe_values_T.JxW(q);

      // Update the strong Jacobian with the evaporation sink contribution
      for (unsigned int j = 0; j < n_dofs; ++j)
        strong_jacobian_vec[q][j] += filtered_phase_gradient_q.norm() *
                                     evaporative_heat_flux_jacobian *
                                     scratch_data.phi_T[q][j];

      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const auto phi_T_i = scratch_data.phi_T[q][i];

          for (unsigned int j = 0; j < n_dofs; ++j)
            {
              const auto phi_T_j = scratch_data.phi_T[q][j];

              local_matrix(i, j) += filtered_phase_gradient_q.norm() *
                                    evaporative_heat_flux_jacobian * phi_T_i *
                                    phi_T_j * JxW;
            }
        }
    } // end loop on quadrature points
}

template <int dim>
void
HeatTransferAssemblerCLSEvaporation<dim>::assemble_rhs(
  const HeatTransferScratchData<dim> &scratch_data,
  StabilizedMethodsCopyData          &copy_data)
{
  // Loop and quadrature informations
  const unsigned int n_q_points = scratch_data.n_q_points;
  const unsigned int n_dofs     = scratch_data.n_dofs;

  // Copy data elements
  auto &strong_residual_vec = copy_data.strong_residual;
  auto &local_rhs           = copy_data.local_rhs;

  // assembling local matrix and right hand side
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      const double temperature = scratch_data.present_temperature_values[q];

      std::map<field, double> field_value;
      field_value[field::temperature] = temperature;

      const double evaporative_heat_flux =
        this->evaporation_model->heat_flux(field_value);

      const Tensor<1, dim> filtered_phase_gradient_q =
        scratch_data.filtered_phase_gradient_values[q];
      // Store JxW in local variable for faster access
      const double JxW = scratch_data.fe_values_T.JxW(q);

      const double evaporation_sink =
        filtered_phase_gradient_q.norm() * evaporative_heat_flux;

      // Calculate the strong residual for GLS stabilization
      strong_residual_vec[q] += evaporation_sink;

      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          const auto phi_T_i = scratch_data.phi_T[q][i];

          local_rhs(i) -= evaporation_sink * phi_T_i * JxW;
        }
    } // end loop on quadrature points
}

template class HeatTransferAssemblerCLSEvaporation<2>;
template class HeatTransferAssemblerCLSEvaporation<3>;

template <int dim>
void
HeatTransferAssemblerMicrowaveHeatingTimeHarmonicMaxwell<dim>::assemble_matrix(
  const HeatTransferScratchData<dim> & /*scratch_data*/,
  StabilizedMethodsCopyData &
  /*copy_data*/)
{}

template <int dim>
void
HeatTransferAssemblerMicrowaveHeatingTimeHarmonicMaxwell<dim>::assemble_rhs(
  const HeatTransferScratchData<dim> &scratch_data,
  StabilizedMethodsCopyData          &copy_data)
{
  // Loop and quadrature informations
  const unsigned int n_q_points = scratch_data.n_q_points;
  const unsigned int n_dofs     = scratch_data.n_dofs;

  // Copy data elements
  auto &strong_residual_vec = copy_data.strong_residual;
  auto &local_rhs           = copy_data.local_rhs;

  // Right hand side
  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      const double electric_conductivity =
        scratch_data.electric_conductivity[q];
      const double electric_permittivity_imag =
        scratch_data.electric_permittivity_imag[q];
      const double magnetic_permeability_imag =
        scratch_data.magnetic_permeability_imag[q];

      // |E|^2 = |E_real|^2 + |E_imag|^2
      const double electric_field_squared_amplitude =
        scratch_data.electric_field_real_values[q].norm_square() +
        scratch_data.electric_field_imag_values[q].norm_square();

      // |H|^2 = |H_real|^2 + |H_imag|^2
      const double magnetic_field_squared_amplitude =
        scratch_data.magnetic_field_real_values[q].norm_square() +
        scratch_data.magnetic_field_imag_values[q].norm_square();

      // Joule heating: 0.5 * sigma * |E|^2, the factor omega*epsilon_0 is
      // included to recover the electric conductivity in its dimensional form,
      // i.e., sigma = omega * epsilon_0 * sigma_r.
      const double joule_heating = 0.5 * angular_frequency *
                                   vacuum_permittivity * electric_conductivity *
                                   electric_field_squared_amplitude;

      // Dielectric loss heating: 0.5 * omega * epsilon_0 * epsilon_r'' * |E|^2
      const double dielectric_loss_heating =
        0.5 * angular_frequency * vacuum_permittivity *
        electric_permittivity_imag * electric_field_squared_amplitude;

      // Magnetic loss heating: 0.5 * omega * mu_0 * mu_r'' * |H|^2
      const double magnetic_loss_heating =
        0.5 * angular_frequency * vacuum_permeability *
        magnetic_permeability_imag * magnetic_field_squared_amplitude;

      const double microwave_heating =
        joule_heating + dielectric_loss_heating + magnetic_loss_heating;

      // Calculate the strong residual for GLS stabilization
      strong_residual_vec[q] -= microwave_heating;

      const double JxW = scratch_data.JxW[q];

      for (unsigned int i = 0; i < n_dofs; ++i)
        {
          local_rhs(i) += microwave_heating * scratch_data.phi_T[q][i] * JxW;
        }
    } // end loop on quadrature points
}

template class HeatTransferAssemblerMicrowaveHeatingTimeHarmonicMaxwell<2>;
template class HeatTransferAssemblerMicrowaveHeatingTimeHarmonicMaxwell<3>;
