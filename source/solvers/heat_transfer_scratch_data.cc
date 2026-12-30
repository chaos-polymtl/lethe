// SPDX-FileCopyrightText: Copyright (c) 2021-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/ale.h>
#include <core/bdf.h>
#include <core/utilities.h>

#include <solvers/heat_transfer_scratch_data.h>
#include <solvers/physical_properties_manager.h>

template <int dim>
HeatTransferScratchData<dim>::HeatTransferScratchData(
  const PhysicalPropertiesManager &properties_manager,
  const FiniteElement<dim>        &fe_ht,
  const Quadrature<dim>           &quadrature,
  const Mapping<dim>              &mapping,
  const FiniteElement<dim>        &fe_fd,
  const Quadrature<dim - 1>       &face_quadrature,
  const double                     delta_T_ref)
  : properties_manager(properties_manager)
  , fe_values_T(mapping,
                fe_ht,
                quadrature,
                update_values | update_quadrature_points | update_JxW_values |
                  update_gradients | update_hessians)
  , global_delta_T_ref(delta_T_ref)
  , velocities(0)
  , pressure(dim)
  , fe_values_fd(mapping, fe_fd, quadrature, update_values | update_gradients)
  , fe_face_values_ht(mapping,
                      fe_ht,
                      face_quadrature,
                      update_values | update_quadrature_points |
                        update_JxW_values)
{
  // Check if value is positive.
  AssertThrow(delta_T_ref > 0,
              ExcMessage("Reference temperature is invalid (< 0)."));

  gather_cls                   = false;
  gather_time_harmonic_maxwell = false;
  gather_void_fraction         = false;

  allocate();
}

template <int dim>
HeatTransferScratchData<dim>::HeatTransferScratchData(
  const HeatTransferScratchData<dim> &sd)
  : properties_manager(sd.properties_manager)
  , fe_values_T(sd.fe_values_T.get_mapping(),
                sd.fe_values_T.get_fe(),
                sd.fe_values_T.get_quadrature(),
                update_values | update_quadrature_points | update_JxW_values |
                  update_gradients | update_hessians)
  , global_delta_T_ref(sd.global_delta_T_ref)
  , velocities(0)
  , pressure(dim)
  , fe_values_fd(sd.fe_values_fd.get_mapping(),
                 sd.fe_values_fd.get_fe(),
                 sd.fe_values_fd.get_quadrature(),
                 update_values | update_gradients)
  , fe_face_values_ht(sd.fe_face_values_ht.get_mapping(),
                      sd.fe_face_values_ht.get_fe(),
                      sd.fe_face_values_ht.get_quadrature(),
                      update_values | update_quadrature_points |
                        update_JxW_values)
{
  // Check if value is positive.
  AssertThrow(sd.global_delta_T_ref > 0,
              ExcMessage("Reference temperature is invalid (< 0)."));

  gather_cls                   = sd.gather_cls;
  gather_time_harmonic_maxwell = sd.gather_time_harmonic_maxwell;
  gather_void_fraction         = sd.gather_void_fraction;
  allocate();
  if (gather_cls)
    enable_cls(sd.fe_values_cls->get_fe(),
               sd.fe_values_cls->get_quadrature(),
               sd.fe_values_cls->get_mapping(),
               sd.filter);

  if (gather_time_harmonic_maxwell)
    enable_time_harmonic_maxwell(
      sd.fe_values_time_harmonic_maxwell->get_fe(),
      sd.fe_values_time_harmonic_maxwell->get_quadrature(),
      sd.fe_values_time_harmonic_maxwell->get_mapping());

  if (gather_void_fraction)
    enable_void_fraction(sd.fe_values_void_fraction->get_fe(),
                         sd.fe_values_void_fraction->get_quadrature(),
                         sd.fe_values_void_fraction->get_mapping());
}

template <int dim>
void
HeatTransferScratchData<dim>::allocate()
{
  // Initialize size of arrays
  this->n_q_points = fe_values_T.get_quadrature().size();
  this->n_dofs     = fe_values_T.get_fe().n_dofs_per_cell();

  // Initialize arrays related to quadrature
  this->JxW.reinit(n_q_points);

  // Forcing term array
  this->source = std::vector<double>(n_q_points);

  // Initialize arrays related to velocity and pressure
  // Velocity
  this->velocity_values          = std::vector<Tensor<1, dim>>(n_q_points);
  this->velocity_gradient_values = std::vector<Tensor<2, dim>>(n_q_points);
  this->shear_rate_values        = std::vector<double>(n_q_points);
  // Pressure
  this->pressure_values = std::vector<double>(n_q_points);

  // Initialize arrays related to temperature
  this->present_temperature_values = std::vector<double>(n_q_points);
  this->temperature_gradients      = std::vector<Tensor<1, dim>>(n_q_points);
  this->present_temperature_laplacians = std::vector<double>(n_q_points);

  // The void fraction is 1 everywhere, unless it is gathered from the VANS
  // solvers
  this->void_fraction_values          = std::vector<double>(n_q_points, 1.);
  this->void_fraction_gradient_values = std::vector<Tensor<1, dim>>(n_q_points);

  // Initial arrays for physical properties
  this->specific_heat                        = std::vector<double>(n_q_points);
  this->present_enthalpy_values              = std::vector<double>(n_q_points);
  this->enthalpy_derivative_with_temperature = std::vector<double>(n_q_points);
  this->thermal_conductivity                 = std::vector<double>(n_q_points);
  this->density                              = std::vector<double>(n_q_points);
  this->dynamic_viscosity                    = std::vector<double>(n_q_points);
  this->previous_enthalpy_values =
    std::vector<std::vector<double>>(maximum_number_of_previous_solutions(),
                                     std::vector<double>(n_q_points));

  // Velocity for BDF schemes
  this->previous_temperature_values =
    std::vector<std::vector<double>>(maximum_number_of_previous_solutions(),
                                     std::vector<double>(n_q_points));
  this->previous_temperature_gradients =
    std::vector<std::vector<Tensor<1, dim>>>(
      maximum_number_of_previous_solutions(),
      std::vector<Tensor<1, dim>>(n_q_points));

  // Initialize arrays related to shape functions
  // Velocity shape functions
  this->phi_T.reinit(TableIndices<2>(n_q_points, n_dofs));
  this->grad_phi_T.reinit(TableIndices<2>(n_q_points, n_dofs));
  this->hess_phi_T.reinit(TableIndices<2>(n_q_points, n_dofs));
  this->laplacian_phi_T.reinit(TableIndices<2>(n_q_points, n_dofs));

  // Physical properties
  fields.insert(
    std::pair<field, std::vector<double>>(field::temperature, n_q_points));
  fields.insert(
    std::pair<field, std::vector<double>>(field::temperature_p1, n_q_points));
  fields.insert(
    std::pair<field, std::vector<double>>(field::shear_rate, n_q_points));
  fields.insert(
    std::pair<field, std::vector<double>>(field::pressure, n_q_points));
}

template <int dim>
template <typename VectorType>
void
HeatTransferScratchData<dim>::reinit(
  const typename DoFHandler<dim>::active_cell_iterator &cell,
  const VectorType                                     &current_solution,
  const std::vector<GlobalVectorType>                  &previous_solutions,
  Function<dim>                                        *source_function)
{
  material_id = cell->material_id();
  this->fe_values_T.reinit(cell);

  quadrature_points = this->fe_values_T.get_quadrature_points();
  auto &fe_T        = this->fe_values_T.get_fe();

  source_function->value_list(quadrature_points, source);

  // Compute cell diameter
  double cell_measure =
    compute_cell_measure_with_JxW(this->fe_values_T.get_JxW_values());
  this->cell_size = compute_cell_diameter<dim>(cell_measure, fe_T.degree);

  // Gather temperature (values, gradient and laplacian)
  this->fe_values_T.get_function_values(current_solution,
                                        this->present_temperature_values);
  this->fe_values_T.get_function_gradients(current_solution,
                                           this->temperature_gradients);
  this->fe_values_T.get_function_laplacians(
    current_solution, this->present_temperature_laplacians);

  // Gather previous temperature values
  for (unsigned int p = 0; p < previous_solutions.size(); ++p)
    {
      this->fe_values_T.get_function_values(previous_solutions[p],
                                            previous_temperature_values[p]);

      this->fe_values_T.get_function_gradients(
        previous_solutions[p], previous_temperature_gradients[p]);
    }

  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      this->JxW[q] = this->fe_values_T.JxW(q);

      for (unsigned int k = 0; k < n_dofs; ++k)
        {
          // Shape function
          this->phi_T[q][k]           = this->fe_values_T.shape_value(k, q);
          this->grad_phi_T[q][k]      = this->fe_values_T.shape_grad(k, q);
          this->hess_phi_T[q][k]      = this->fe_values_T.shape_hessian(k, q);
          this->laplacian_phi_T[q][k] = trace(this->hess_phi_T[q][k]);
        }
    }

  // Arrays related to faces must be re-initialized for each cell, since they
  // might depend on reference cell
  // Only carry out this initialization if the cell is a boundary cell,
  // otherwise these are wasted calculations
  this->is_boundary_cell = cell->at_boundary();
  if (cell->at_boundary())
    {
      n_faces          = cell->n_faces();
      is_boundary_face = std::vector<bool>(n_faces, false);
      n_faces_q_points = fe_face_values_ht.get_quadrature().size();
      boundary_face_id = std::vector<unsigned int>(n_faces);

      face_JxW.reinit(TableIndices<2>(n_faces, n_faces_q_points));
      face_quadrature_points.reinit(TableIndices<2>(n_faces, n_faces_q_points));

      this->phi_face_T.reinit(
        TableIndices<3>(n_faces, n_faces_q_points, n_dofs));

      this->temperature_face_value =
        std::vector<std::vector<double>>(n_faces,
                                         std::vector<double>(n_faces_q_points));

      for (const auto face : cell->face_indices())
        {
          this->is_boundary_face[face] = cell->face(face)->at_boundary();
          if (this->is_boundary_face[face])
            {
              fe_face_values_ht.reinit(cell, face);
              boundary_face_id[face] = cell->face(face)->boundary_id();
              this->fe_face_values_ht.get_function_values(
                current_solution, this->temperature_face_value[face]);

              for (unsigned int q = 0; q < n_faces_q_points; ++q)
                {
                  face_JxW[face][q] = fe_face_values_ht.JxW(q);
                  face_quadrature_points[face][q] =
                    fe_face_values_ht.quadrature_point(q);
                  for (const unsigned int k : fe_face_values_ht.dof_indices())
                    {
                      this->phi_face_T[face][q][k] =
                        this->fe_face_values_ht.shape_value(k, q);
                    }
                }
            }
        }
    }
}

template <int dim>
template <typename VectorType>
void
HeatTransferScratchData<dim>::reinit_fluid_dynamics(
  const typename DoFHandler<dim>::active_cell_iterator &cell,
  const VectorType                                     &current_solution,
  const Parameters::ALE<dim>                           &ale)
{
  this->fe_values_fd.reinit(cell);

  this->fe_values_fd[velocities].get_function_values(current_solution,
                                                     velocity_values);
  if (!this->properties_manager.density_is_constant())
    this->fe_values_fd[pressure].get_function_values(current_solution,
                                                     pressure_values);

  if (!ale.enabled())
    return;

  // ALE enabled, so extract the ALE velocity and subtract it from the
  // velocity obtained from the fluid dynamics
  Tensor<1, dim>                                  velocity_ale;
  std::shared_ptr<Functions::ParsedFunction<dim>> velocity_ale_function =
    ale.velocity;
  Vector<double> velocity_ale_vector(dim);

  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      velocity_ale_function->vector_value(quadrature_points[q],
                                          velocity_ale_vector);
      for (int d = 0; d < dim; ++d)
        velocity_ale[d] = velocity_ale_vector[d];

      velocity_values[q] -= velocity_ale;
    }
}

template <int dim>
void
HeatTransferScratchData<dim>::enable_cls(
  const FiniteElement<dim>          &fe,
  const Quadrature<dim>             &quadrature,
  const Mapping<dim>                &mapping,
  const Parameters::CLS_PhaseFilter &phase_filter_parameters)
{
  gather_cls    = true;
  fe_values_cls = std::make_shared<FEValues<dim>>(
    mapping, fe, quadrature, update_values | update_gradients);

  // Allocate CLS values
  filtered_phase_values = std::vector<double>(this->n_q_points);
  filtered_phase_gradient_values =
    std::vector<Tensor<1, dim>>(this->n_q_points);

  phase_gradient_values = std::vector<Tensor<1, dim>>(this->n_q_points);

  // Allocate physical properties
  specific_heat_0           = std::vector<double>(n_q_points);
  density_0                 = std::vector<double>(n_q_points);
  thermal_conductivity_0    = std::vector<double>(n_q_points);
  dynamic_viscosity_0       = std::vector<double>(n_q_points);
  present_enthalpy_values_0 = std::vector<double>(n_q_points);
  previous_enthalpy_values_0 =
    std::vector<std::vector<double>>(maximum_number_of_previous_solutions(),
                                     std::vector<double>(n_q_points));
  enthalpy_derivative_with_temperature_0 = std::vector<double>(n_q_points);

  specific_heat_1           = std::vector<double>(n_q_points);
  density_1                 = std::vector<double>(n_q_points);
  thermal_conductivity_1    = std::vector<double>(n_q_points);
  dynamic_viscosity_1       = std::vector<double>(n_q_points);
  present_enthalpy_values_1 = std::vector<double>(n_q_points);
  previous_enthalpy_values_1 =
    std::vector<std::vector<double>>(maximum_number_of_previous_solutions(),
                                     std::vector<double>(n_q_points));
  enthalpy_derivative_with_temperature_1 = std::vector<double>(n_q_points);

  // Create filter
  filter = ConservativeLevelSetFilterBase::model_cast(phase_filter_parameters);
}

template <int dim>
void
HeatTransferScratchData<dim>::enable_cls(
  const FiniteElement<dim>                              &fe,
  const Quadrature<dim>                                 &quadrature,
  const Mapping<dim>                                    &mapping,
  const std::shared_ptr<ConservativeLevelSetFilterBase> &filter)
{
  gather_cls    = true;
  fe_values_cls = std::make_shared<FEValues<dim>>(
    mapping, fe, quadrature, update_values | update_gradients);

  // Allocate CLS values
  filtered_phase_values = std::vector<double>(this->n_q_points);
  filtered_phase_gradient_values =
    std::vector<Tensor<1, dim>>(this->n_q_points);

  phase_gradient_values = std::vector<Tensor<1, dim>>(this->n_q_points);

  // Allocate physical properties
  specific_heat_0           = std::vector<double>(n_q_points);
  density_0                 = std::vector<double>(n_q_points);
  thermal_conductivity_0    = std::vector<double>(n_q_points);
  dynamic_viscosity_0       = std::vector<double>(n_q_points);
  present_enthalpy_values_0 = std::vector<double>(n_q_points);
  previous_enthalpy_values_0 =
    std::vector<std::vector<double>>(maximum_number_of_previous_solutions(),
                                     std::vector<double>(n_q_points));
  enthalpy_derivative_with_temperature_0 = std::vector<double>(n_q_points);

  specific_heat_1           = std::vector<double>(n_q_points);
  density_1                 = std::vector<double>(n_q_points);
  thermal_conductivity_1    = std::vector<double>(n_q_points);
  dynamic_viscosity_1       = std::vector<double>(n_q_points);
  present_enthalpy_values_1 = std::vector<double>(n_q_points);
  previous_enthalpy_values_1 =
    std::vector<std::vector<double>>(maximum_number_of_previous_solutions(),
                                     std::vector<double>(n_q_points));
  enthalpy_derivative_with_temperature_1 = std::vector<double>(n_q_points);

  // Create filter
  this->filter = filter;
}

template <int dim>
template <typename VectorType>
void
HeatTransferScratchData<dim>::reinit_cls(
  const typename DoFHandler<dim>::active_cell_iterator &cell,
  const VectorType                                     &current_solution,
  const VectorType &current_filtered_solution)
{
  this->fe_values_cls->reinit(cell);
  // Gather phase indicator (values, gradient)
  this->fe_values_cls->get_function_values(current_filtered_solution,
                                           this->filtered_phase_values);
  this->fe_values_cls->get_function_gradients(
    current_filtered_solution, this->filtered_phase_gradient_values);

  this->fe_values_cls->get_function_gradients(current_solution,
                                              this->phase_gradient_values);
}

template <int dim>
void
HeatTransferScratchData<dim>::enable_time_harmonic_maxwell(
  const FiniteElement<dim> &fe,
  const Quadrature<dim>    &quadrature,
  const Mapping<dim>       &mapping)
{
  gather_time_harmonic_maxwell = true;
  fe_values_time_harmonic_maxwell =
    std::make_shared<FEValues<dim>>(mapping, fe, quadrature, update_values);

  // Allocate time-harmonic Maxwell values
  this->electric_field_real_values =
    std::vector<Tensor<1, dim>>(this->n_q_points);
  this->electric_field_imag_values =
    std::vector<Tensor<1, dim>>(this->n_q_points);
  this->magnetic_field_real_values =
    std::vector<Tensor<1, dim>>(this->n_q_points);
  this->magnetic_field_imag_values =
    std::vector<Tensor<1, dim>>(this->n_q_points);

  // Allocate physical properties
  this->electric_conductivity      = std::vector<double>(this->n_q_points);
  this->magnetic_permeability_imag = std::vector<double>(this->n_q_points);
  this->electric_permittivity_imag = std::vector<double>(this->n_q_points);

  // Define extractors for the time-harmonic Maxwell fields
  this->extractor_E_real = FEValuesExtractors::Vector(0);
  this->extractor_E_imag = FEValuesExtractors::Vector(dim);
  this->extractor_H_real = FEValuesExtractors::Vector(2 * dim);
  this->extractor_H_imag = FEValuesExtractors::Vector(3 * dim);
}

template <int dim>
template <typename VectorType>
void
HeatTransferScratchData<dim>::reinit_time_harmonic_maxwell(
  const typename DoFHandler<dim>::active_cell_iterator &cell,
  const VectorType                                     &current_solution)
{
  this->fe_values_time_harmonic_maxwell->reinit(cell);
  (*this->fe_values_time_harmonic_maxwell)[this->extractor_E_real]
    .get_function_values(current_solution, this->electric_field_real_values);
  (*this->fe_values_time_harmonic_maxwell)[this->extractor_E_imag]
    .get_function_values(current_solution, this->electric_field_imag_values);
  (*this->fe_values_time_harmonic_maxwell)[this->extractor_H_real]
    .get_function_values(current_solution, this->magnetic_field_real_values);
  (*this->fe_values_time_harmonic_maxwell)[this->extractor_H_imag]
    .get_function_values(current_solution, this->magnetic_field_imag_values);
}

template <int dim>
void
HeatTransferScratchData<dim>::calculate_physical_properties()
{
  // Enthalpy at the present and previous temperatures and its derivative with
  // respect to the temperature, used by the time term of BDF schemes
  const auto calculate_enthalpy =
    [&](SpecificHeatModel                &specific_heat_model,
        std::vector<double>              &present_enthalpy,
        std::vector<std::vector<double>> &previous_enthalpy,
        std::vector<double>              &derivative_with_temperature) {
      specific_heat_model.vector_enthalpy(present_temperature_values,
                                          present_enthalpy);
      for (unsigned int p = 0; p < previous_temperature_values.size(); ++p)
        specific_heat_model.vector_enthalpy(previous_temperature_values[p],
                                            previous_enthalpy[p]);
      specific_heat_model.vector_enthalpy_derivative_with_temperature(
        present_temperature_values, derivative_with_temperature);
    };

  set_field_vector(field::temperature,
                   this->present_temperature_values,
                   this->fields);

  if (properties_manager.field_is_required(field::temperature_p1))
    set_field_vector(field::temperature_p1,
                     this->previous_temperature_values[0],
                     this->fields);

  if (properties_manager.field_is_required(field::shear_rate))
    {
      for (unsigned int q = 0; q < n_q_points; ++q)
        {
          // Calculate shear rate (at each q)
          const Tensor<2, dim> shear_rate_tensor =
            velocity_gradient_values[q] +
            transpose(velocity_gradient_values[q]);

          // Calculate the shear rate magnitude
          shear_rate_values[q] =
            calculate_shear_rate_magnitude(shear_rate_tensor);
        }

      set_field_vector(field::shear_rate, shear_rate_values, this->fields);
    }

  if (properties_manager.field_is_required(field::pressure))
    {
      set_field_vector(field::pressure, this->pressure_values, this->fields);
    }

  if (material_id < 1 || properties_manager.get_number_of_solids() < 1)
    {
      switch (properties_manager.get_number_of_fluids())
        {
          case 1:
            {
              const auto density_model = properties_manager.get_density();
              const auto specific_heat_model =
                properties_manager.get_specific_heat();
              const auto thermal_conductivity_model =
                properties_manager.get_thermal_conductivity();
              const auto rheology_model = properties_manager.get_rheology();

              density_model->vector_value(fields, density);
              specific_heat_model->vector_value(fields, specific_heat);
              calculate_enthalpy(*specific_heat_model,
                                 present_enthalpy_values,
                                 previous_enthalpy_values,
                                 enthalpy_derivative_with_temperature);
              thermal_conductivity_model->vector_value(fields,
                                                       thermal_conductivity);
              rheology_model->get_dynamic_viscosity_vector(
                density_model->get_density_ref(), fields, dynamic_viscosity);

              if (gather_time_harmonic_maxwell)
                {
                  const auto electric_conductivity_model =
                    properties_manager.get_electric_conductivity();
                  const auto magnetic_permeability_model =
                    properties_manager.get_magnetic_permeability_imag();
                  const auto electric_permittivity_model =
                    properties_manager.get_electric_permittivity_imag();

                  electric_conductivity_model->vector_value(
                    fields, electric_conductivity);
                  magnetic_permeability_model->vector_value(
                    fields, magnetic_permeability_imag);
                  electric_permittivity_model->vector_value(
                    fields, electric_permittivity_imag);
                }

              break;
            }
          case 2:
            {
              const auto density_models =
                properties_manager.get_density_vector();
              const auto specific_heat_models =
                properties_manager.get_specific_heat_vector();
              const auto thermal_conductivity_models =
                properties_manager.get_thermal_conductivity_vector();
              const auto rheology_models =
                properties_manager.get_rheology_vector();

              density_models[0]->vector_value(fields, density_0);
              specific_heat_models[0]->vector_value(fields, specific_heat_0);
              thermal_conductivity_models[0]->vector_value(
                fields, thermal_conductivity_0);
              rheology_models[0]->get_dynamic_viscosity_vector(
                density_models[0]->get_density_ref(),
                fields,
                dynamic_viscosity_0);
              calculate_enthalpy(*specific_heat_models[0],
                                 present_enthalpy_values_0,
                                 previous_enthalpy_values_0,
                                 enthalpy_derivative_with_temperature_0);

              density_models[1]->vector_value(fields, density_1);
              specific_heat_models[1]->vector_value(fields, specific_heat_1);
              thermal_conductivity_models[1]->vector_value(
                fields, thermal_conductivity_1);
              rheology_models[1]->get_dynamic_viscosity_vector(
                density_models[1]->get_density_ref(),
                fields,
                dynamic_viscosity_1);
              calculate_enthalpy(*specific_heat_models[1],
                                 present_enthalpy_values_1,
                                 previous_enthalpy_values_1,
                                 enthalpy_derivative_with_temperature_1);

              // Blend the physical properties using the CLS field
              for (unsigned int q = 0; q < this->n_q_points; ++q)
                {
                  auto filtered_phase_value = this->filtered_phase_values[q];

                  density[q] = calculate_point_property(filtered_phase_value,
                                                        this->density_0[q],
                                                        this->density_1[q]);

                  specific_heat[q] =
                    calculate_point_property(filtered_phase_value,
                                             this->specific_heat_0[q],
                                             this->specific_heat_1[q]);

                  thermal_conductivity[q] =
                    calculate_point_property(filtered_phase_value,
                                             this->thermal_conductivity_0[q],
                                             this->thermal_conductivity_1[q]);

                  dynamic_viscosity[q] =
                    calculate_point_property(filtered_phase_value,
                                             this->dynamic_viscosity_0[q],
                                             this->dynamic_viscosity_1[q]);

                  present_enthalpy_values[q] = calculate_point_property(
                    filtered_phase_value,
                    this->present_enthalpy_values_0[q],
                    this->present_enthalpy_values_1[q]);
                  for (unsigned int p = 0; p < previous_enthalpy_values.size();
                       ++p)
                    previous_enthalpy_values[p][q] = calculate_point_property(
                      filtered_phase_value,
                      this->previous_enthalpy_values_0[p][q],
                      this->previous_enthalpy_values_1[p][q]);
                  enthalpy_derivative_with_temperature[q] =
                    calculate_point_property(
                      filtered_phase_value,
                      this->enthalpy_derivative_with_temperature_0[q],
                      this->enthalpy_derivative_with_temperature_1[q]);
                }
            }
            break;
          default:
            throw std::runtime_error("Unsupported number of fluids (>2)");
        }
    }
  else
    {
      const auto density_model = properties_manager.get_density(0, material_id);
      const auto specific_heat_model =
        properties_manager.get_specific_heat(0, material_id);
      const auto thermal_conductivity_model =
        properties_manager.get_thermal_conductivity(0, material_id);
      const auto rheology_model =
        properties_manager.get_rheology(0, material_id);

      density_model->vector_value(fields, density);
      specific_heat_model->vector_value(fields, specific_heat);
      calculate_enthalpy(*specific_heat_model,
                         present_enthalpy_values,
                         previous_enthalpy_values,
                         enthalpy_derivative_with_temperature);
      thermal_conductivity_model->vector_value(fields, thermal_conductivity);
      rheology_model->get_dynamic_viscosity_vector(
        density_model->get_density_ref(), fields, dynamic_viscosity);

      if (gather_time_harmonic_maxwell)
        {
          const auto electric_conductivity_model =
            properties_manager.get_electric_conductivity(0, material_id);
          const auto magnetic_permeability_model =
            properties_manager.get_magnetic_permeability_imag(0, material_id);
          const auto electric_permittivity_model =
            properties_manager.get_electric_permittivity_imag(0, material_id);

          electric_conductivity_model->vector_value(fields,
                                                    electric_conductivity);
          magnetic_permeability_model->vector_value(fields,
                                                    magnetic_permeability_imag);
          electric_permittivity_model->vector_value(fields,
                                                    electric_permittivity_imag);
        }
    }
}

template <int dim>
void
HeatTransferScratchData<dim>::enable_void_fraction(
  const FiniteElement<dim> &fe,
  const Quadrature<dim>    &quadrature,
  const Mapping<dim>       &mapping)
{
  gather_void_fraction    = true;
  fe_values_void_fraction = std::make_shared<FEValues<dim>>(
    mapping, fe, quadrature, update_values | update_gradients);
}

template <int dim>
template <typename VectorType>
void
HeatTransferScratchData<dim>::reinit_void_fraction(
  const typename DoFHandler<dim>::active_cell_iterator &cell,
  const VectorType                                     &current_solution)
{
  fe_values_void_fraction->reinit(cell);
  fe_values_void_fraction->get_function_values(current_solution,
                                               void_fraction_values);
  fe_values_void_fraction->get_function_gradients(
    current_solution, void_fraction_gradient_values);
}

template class HeatTransferScratchData<2>;
template class HeatTransferScratchData<3>;

template void
HeatTransferScratchData<2>::reinit<GlobalVectorType>(
  const typename DoFHandler<2>::active_cell_iterator &cell,
  const GlobalVectorType                             &current_solution,
  const std::vector<GlobalVectorType>                &previous_solutions,
  Function<2>                                        *source_function);

template void
HeatTransferScratchData<2>::reinit_fluid_dynamics<GlobalVectorType>(
  const typename DoFHandler<2>::active_cell_iterator &cell,
  const GlobalVectorType                             &current_solution,
  const Parameters::ALE<2>                           &ale);

template void
HeatTransferScratchData<2>::reinit_fluid_dynamics<GlobalBlockVectorType>(
  const typename DoFHandler<2>::active_cell_iterator &cell,
  const GlobalBlockVectorType                        &current_solution,
  const Parameters::ALE<2>                           &ale);

template void
HeatTransferScratchData<2>::reinit_cls<GlobalVectorType>(
  const typename DoFHandler<2>::active_cell_iterator &cell,
  const GlobalVectorType                             &current_solution,
  const GlobalVectorType &current_filtered_solution);

template void
HeatTransferScratchData<2>::reinit_time_harmonic_maxwell<GlobalVectorType>(
  const typename DoFHandler<2>::active_cell_iterator &cell,
  const GlobalVectorType                             &current_solution);

template void
HeatTransferScratchData<2>::reinit_void_fraction<GlobalVectorType>(
  const typename DoFHandler<2>::active_cell_iterator &cell,
  const GlobalVectorType                             &current_solution);

template void
HeatTransferScratchData<3>::reinit<GlobalVectorType>(
  const typename DoFHandler<3>::active_cell_iterator &cell,
  const GlobalVectorType                             &current_solution,
  const std::vector<GlobalVectorType>                &previous_solutions,
  Function<3>                                        *source_function);

template void
HeatTransferScratchData<3>::reinit_fluid_dynamics<GlobalVectorType>(
  const typename DoFHandler<3>::active_cell_iterator &cell,
  const GlobalVectorType                             &current_solution,
  const Parameters::ALE<3>                           &ale);

template void
HeatTransferScratchData<3>::reinit_fluid_dynamics<GlobalBlockVectorType>(
  const typename DoFHandler<3>::active_cell_iterator &cell,
  const GlobalBlockVectorType                        &current_solution,
  const Parameters::ALE<3>                           &ale);

template void
HeatTransferScratchData<3>::reinit_cls<GlobalVectorType>(
  const typename DoFHandler<3>::active_cell_iterator &cell,
  const GlobalVectorType                             &current_solution,
  const GlobalVectorType &current_filtered_solution);

template void
HeatTransferScratchData<3>::reinit_time_harmonic_maxwell<GlobalVectorType>(
  const typename DoFHandler<3>::active_cell_iterator &cell,
  const GlobalVectorType                             &current_solution);

template void
HeatTransferScratchData<3>::reinit_void_fraction<GlobalVectorType>(
  const typename DoFHandler<3>::active_cell_iterator &cell,
  const GlobalVectorType                             &current_solution);
