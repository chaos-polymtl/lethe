// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/tensors_and_points_dimension_manipulation.h>

#include <solvers/time_harmonic_maxwell.h>
#include <solvers/time_harmonic_maxwell_scratch_data.h>

#include <deal.II/base/exceptions.h>

#include <algorithm>
#include <string>

void
compute_effective_electromagnetic_properties(
  const PhysicalPropertiesManager            &physical_properties_manager,
  const std::map<field, std::vector<double>> &field_values_vectors,
  const unsigned int                          material_id,
  std::vector<std::complex<double>>          &effective_electric_permittivities,
  std::vector<std::complex<double>>          &effective_magnetic_permeabilities)
{
  const unsigned int n_q_points =
    field_values_vectors.at(field::temperature).size();

  // Create temporary vectors to store the real and imaginary parts of the
  // electromagnetic properties
  std::vector<double> permittivity_real(n_q_points);
  std::vector<double> permittivity_imag(n_q_points);
  std::vector<double> conductivity(n_q_points);
  std::vector<double> permeability_real(n_q_points);
  std::vector<double> permeability_imag(n_q_points);

  // We use the fluid_id = 0 because the time-harmonic Maxwell solver only
  // supports a single fluid. The material_id is used to identify the different
  // materials in the input file and assign them their corresponding properties.
  if (physical_properties_manager.is_effective_medium(0, material_id))
    {
      // The material is a mixture of the fluid and of a dispersed phase. The
      // time-harmonic Maxwell solver supports a single fluid (id 0) and a
      // single dispersed phase (id 0).
      const unsigned int material_interaction_id =
        physical_properties_manager.get_material_interaction_id(
          material_interactions_type::fluid_dispersed_phase, 0, 0);

      physical_properties_manager
        .get_effective_electric_permittivity_real(material_interaction_id)
        ->vector_value(field_values_vectors, permittivity_real);
      physical_properties_manager
        .get_effective_electric_permittivity_imag(material_interaction_id)
        ->vector_value(field_values_vectors, permittivity_imag);
      physical_properties_manager
        .get_effective_magnetic_permeability_real(material_interaction_id)
        ->vector_value(field_values_vectors, permeability_real);
      physical_properties_manager
        .get_effective_magnetic_permeability_imag(material_interaction_id)
        ->vector_value(field_values_vectors, permeability_imag);
    }
  else
    {
      // The mixing law is applied to the complete complex permittivity
      // eps' + i(eps'' + sigma) of each phase, so the conductivity of both
      // phases is already included in the imaginary part of the effective
      // permittivity. The conductivity vector is therefore left at zero.
      physical_properties_manager
        .get_electric_permittivity_real(0, material_id)
        ->vector_value(field_values_vectors, permittivity_real);
      physical_properties_manager
        .get_electric_permittivity_imag(0, material_id)
        ->vector_value(field_values_vectors, permittivity_imag);
      physical_properties_manager.get_electric_conductivity(0, material_id)
        ->vector_value(field_values_vectors, conductivity);
      physical_properties_manager
        .get_magnetic_permeability_real(0, material_id)
        ->vector_value(field_values_vectors, permeability_real);
      physical_properties_manager
        .get_magnetic_permeability_imag(0, material_id)
        ->vector_value(field_values_vectors, permeability_imag);
    }

  // We resize the effective electromagnetic property vectors to match the
  // number of points because this function can be called with a different
  // number of points (e.g. cell and face quadratures)
  effective_electric_permittivities.resize(n_q_points);
  effective_magnetic_permeabilities.resize(n_q_points);

  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      effective_electric_permittivities[q] = {permittivity_real[q],
                                              permittivity_imag[q] +
                                                conductivity[q]};
      effective_magnetic_permeabilities[q] = {permeability_real[q],
                                              permeability_imag[q]};
    }
}

bool
electromagnetic_properties_depend_on(
  const PhysicalPropertiesManager &physical_properties_manager,
  const unsigned int               material_id,
  const field                      field_id)
{
  if (physical_properties_manager.is_effective_medium(0, material_id))
    {
      // The time-harmonic Maxwell solver supports a single fluid (id 0) and a
      // single dispersed phase (id 0). The dependencies of the effective
      // permittivity models include those of the conductivity models of the
      // phases used by the mixing law.
      const unsigned int material_interaction_id =
        physical_properties_manager.get_material_interaction_id(
          material_interactions_type::fluid_dispersed_phase, 0, 0);

      return physical_properties_manager
               .get_effective_electric_permittivity_real(
                 material_interaction_id)
               ->depends_on(field_id) ||
             physical_properties_manager
               .get_effective_electric_permittivity_imag(
                 material_interaction_id)
               ->depends_on(field_id) ||
             physical_properties_manager
               .get_effective_magnetic_permeability_real(
                 material_interaction_id)
               ->depends_on(field_id) ||
             physical_properties_manager
               .get_effective_magnetic_permeability_imag(
                 material_interaction_id)
               ->depends_on(field_id);
    }

  return physical_properties_manager.get_electric_conductivity(0, material_id)
           ->depends_on(field_id) ||
         physical_properties_manager
           .get_electric_permittivity_real(0, material_id)
           ->depends_on(field_id) ||
         physical_properties_manager
           .get_electric_permittivity_imag(0, material_id)
           ->depends_on(field_id) ||
         physical_properties_manager
           .get_magnetic_permeability_real(0, material_id)
           ->depends_on(field_id) ||
         physical_properties_manager
           .get_magnetic_permeability_imag(0, material_id)
           ->depends_on(field_id);
}

template <int dim>
TimeHarmonicMaxwellScratchData<dim>::TimeHarmonicMaxwellScratchData(
  const PhysicalPropertiesManager &properties_manager,
  const double                     omega,
  const FiniteElement<dim>        &fe_trial_interior,
  const FiniteElement<dim>        &fe_trial_skeleton,
  const FiniteElement<dim>        &fe_test,
  const Quadrature<dim>           &cell_quadrature,
  const Quadrature<dim - 1>       &face_quadrature,
  const Mapping<dim>              &mapping)
  : properties_manager(properties_manager)
  , omega(omega)
  , fe_values_trial_interior(mapping,
                             fe_trial_interior,
                             cell_quadrature,
                             update_values | update_quadrature_points |
                               update_JxW_values)
  , fe_values_test(mapping,
                   fe_test,
                   cell_quadrature,
                   update_values | update_gradients)
  , fe_face_values_trial_skeleton(mapping,
                                  fe_trial_skeleton,
                                  face_quadrature,
                                  update_values | update_quadrature_points |
                                    update_normal_vectors | update_JxW_values)
  , fe_face_values_test(mapping, fe_test, face_quadrature, update_values)
{
  gather_temperature   = false;
  gather_void_fraction = false;
  allocate();
}

template <int dim>
TimeHarmonicMaxwellScratchData<dim>::TimeHarmonicMaxwellScratchData(
  const TimeHarmonicMaxwellScratchData<dim> &sd)
  : properties_manager(sd.properties_manager)
  , omega(sd.omega)
  , fe_values_trial_interior(sd.fe_values_trial_interior.get_mapping(),
                             sd.fe_values_trial_interior.get_fe(),
                             sd.fe_values_trial_interior.get_quadrature(),
                             update_values | update_quadrature_points |
                               update_JxW_values)
  , fe_values_test(sd.fe_values_test.get_mapping(),
                   sd.fe_values_test.get_fe(),
                   sd.fe_values_test.get_quadrature(),
                   update_values | update_gradients)
  , fe_face_values_trial_skeleton(
      sd.fe_face_values_trial_skeleton.get_mapping(),
      sd.fe_face_values_trial_skeleton.get_fe(),
      sd.fe_face_values_trial_skeleton.get_quadrature(),
      update_values | update_quadrature_points | update_normal_vectors |
        update_JxW_values)
  , fe_face_values_test(sd.fe_face_values_test.get_mapping(),
                        sd.fe_face_values_test.get_fe(),
                        sd.fe_face_values_test.get_quadrature(),
                        update_values)
{
  gather_temperature   = sd.gather_temperature;
  gather_void_fraction = sd.gather_void_fraction;

  allocate();

  if (sd.gather_temperature)
    enable_temperature(sd.fe_values_temperature->get_fe(),
                       sd.fe_values_temperature->get_quadrature(),
                       sd.fe_face_values_temperature->get_quadrature(),
                       sd.fe_values_temperature->get_mapping());

  if (sd.gather_void_fraction)
    enable_void_fraction(sd.fe_values_void_fraction->get_fe(),
                         sd.fe_values_void_fraction->get_quadrature(),
                         sd.fe_face_values_void_fraction->get_quadrature(),
                         sd.fe_values_void_fraction->get_mapping());
}

template <int dim>
void
TimeHarmonicMaxwellScratchData<dim>::allocate()
{
  const FiniteElement<dim> &fe_test = this->fe_values_test.get_fe();
  const FiniteElement<dim> &fe_trial_interior =
    this->fe_values_trial_interior.get_fe();
  const FiniteElement<dim> &fe_trial_skeleton =
    this->fe_face_values_trial_skeleton.get_fe();

  // Initialize the sizes
  this->n_q_points      = this->fe_values_test.get_quadrature().size();
  this->n_face_q_points = this->fe_face_values_test.get_quadrature().size();

  // Build the local dof index array relationship [field][base_function] of each
  // base function for each field of each space.
  build_local_dof_index_map(fe_test, this->test_local_dof_index_map);
  build_local_dof_index_map(fe_trial_interior,
                            this->trial_interior_local_dof_index_map);
  build_local_dof_index_map(fe_trial_skeleton,
                            this->trial_skeleton_local_dof_index_map);

  this->n_base_functions_test = this->test_local_dof_index_map[E_real].size();
  this->n_base_functions_trial_interior =
    this->trial_interior_local_dof_index_map[E_real].size();
  this->n_base_functions_trial_skeleton =
    this->trial_skeleton_local_dof_index_map[E_real].size();

  // Use the local dof index maps to identify which base functions have a
  // tangential trace on the face.
  identify_tangential_base_functions(fe_test,
                                     this->test_local_dof_index_map,
                                     this->test_tangential_base_functions);
  identify_tangential_base_functions(
    fe_trial_skeleton,
    this->trial_skeleton_local_dof_index_map,
    this->trial_skeleton_tangential_base_functions);

  // Cell quadrature
  this->quadrature_points = std::vector<Point<dim>>(n_q_points);

  // Imposed electric and magnetic current densities at the cell quadrature
  // points
  this->current_density_function_values =
    std::vector<Vector<double>>(n_q_points, Vector<double>(2 * dim));
  this->current_density_values =
    std::vector<Tensor<1, dim, std::complex<double>>>(n_q_points);
  this->magnetic_current_density_function_values =
    std::vector<Vector<double>>(n_q_points, Vector<double>(2 * dim));
  this->magnetic_current_density_values =
    std::vector<Tensor<1, dim, std::complex<double>>>(n_q_points);

  // Temperature, void fraction and effective properties at the cell quadrature
  // points. The temperature and the void fraction are the only fields on which
  // the electromagnetic properties can depend.
  this->temperature_values   = std::vector<double>(n_q_points, 0.);
  this->void_fraction_values = std::vector<double>(n_q_points, 1.);
  this->fields.clear();
  this->fields.insert(
    std::pair<field, std::vector<double>>(field::temperature, n_q_points));
  this->fields.insert(
    std::pair<field, std::vector<double>>(field::void_fraction, n_q_points));
  this->effective_electric_permittivities =
    std::vector<std::complex<double>>(n_q_points);
  this->effective_magnetic_permeabilities =
    std::vector<std::complex<double>>(n_q_points);

  // Coefficients of the cell terms of the DPG system
  this->JxW                 = std::vector<double>(n_q_points);
  this->JxW_FF_container    = std::vector<double>(n_q_points);
  this->JxW_II_container    = std::vector<double>(n_q_points);
  this->iweps_JxW_container = std::vector<std::complex<double>>(n_q_points);
  this->iwmu_JxW_container  = std::vector<std::complex<double>>(n_q_points);

  // Test and interior trial functions at the cell quadrature points
  this->phi_test.reinit(n_base_functions_test, n_q_points);
  this->curl_phi_test.reinit(n_base_functions_test, n_q_points);
  this->phi_trial_interior.reinit(n_base_functions_trial_interior, n_q_points);

  // Face quadrature
  this->face_no                = 0;
  this->face_at_boundary       = false;
  this->face_boundary_id       = numbers::invalid_boundary_id;
  this->face_JxW               = std::vector<double>(n_face_q_points);
  this->face_quadrature_points = std::vector<Point<dim>>(n_face_q_points);
  this->face_normals           = std::vector<Tensor<1, dim>>(n_face_q_points);

  // Temperature, void fraction and effective properties at the face quadrature
  // points
  this->face_temperature_values   = std::vector<double>(n_face_q_points, 0.);
  this->face_void_fraction_values = std::vector<double>(n_face_q_points, 1.);
  this->face_fields.clear();
  this->face_fields.insert(
    std::pair<field, std::vector<double>>(field::temperature, n_face_q_points));
  this->face_fields.insert(
    std::pair<field, std::vector<double>>(field::void_fraction,
                                          n_face_q_points));
  this->face_effective_electric_permittivities =
    std::vector<std::complex<double>>(n_face_q_points);
  this->face_effective_magnetic_permeabilities =
    std::vector<std::complex<double>>(n_face_q_points);

  // Test and skeleton trial base functions at the face quadrature points
  this->phi_test_face.reinit(n_base_functions_test, n_face_q_points);
  this->n_cross_phi_test_face.reinit(n_base_functions_test, n_face_q_points);
  this->tangential_phi_trial_skeleton.reinit(n_base_functions_trial_skeleton,
                                             n_face_q_points);
  this->n_cross_tangential_phi_trial_skeleton.reinit(
    n_base_functions_trial_skeleton, n_face_q_points);
}

template <int dim>
void
TimeHarmonicMaxwellScratchData<dim>::build_local_dof_index_map(
  const FiniteElement<dim> &fe,
  std::array<std::vector<unsigned int>, n_electromagnetic_fields>
    &local_dof_index_map) const
{
  // Since the four fields use the same base element, each field has a quarter
  // of the shape functions of the finite element system. This division only
  // implies unsigned integer division and is always exact because the finite
  // element system is built by repeating the same base element.
  const unsigned int n_base_functions =
    fe.n_dofs_per_cell() / n_electromagnetic_fields;

  // Extractor of each field, indexed by the ElectromagneticFieldComponents
  // enumeration
  const std::array<FEValuesExtractors::Vector, n_electromagnetic_fields>
    field_extractors = {
      {extractor_E_real, extractor_E_imag, extractor_H_real, extractor_H_imag}};

  // Initialize the local dof index map with invalid values. The map is a 2D
  // array indexed by [field][base_function] that stores the local dof index of
  // each base function for each field.
  for (auto &field_local_dof_indices : local_dof_index_map)
    field_local_dof_indices.assign(n_base_functions,
                                   numbers::invalid_unsigned_int);

  // Loop over the dofs of the finite element system to identify its field and
  // shape function. The local dof index of each shape function is stored in the
  // local dof index map at the position corresponding to its field and base
  // function.
  for (unsigned int k = 0; k < fe.n_dofs_per_cell(); ++k)
    {
      // Field of the shape function. Each shape function must belong to
      // exactly one field.
      unsigned int field_index    = numbers::invalid_unsigned_int;
      unsigned int n_owner_fields = 0;
      for (unsigned int candidate_field = 0;
           candidate_field < n_electromagnetic_fields;
           ++candidate_field)
        if (fe.shape_function_belongs_to(k, field_extractors[candidate_field]))
          {
            field_index = candidate_field;
            ++n_owner_fields;
          }
      Assert(n_owner_fields == 1,
             ExcMessage("The shape function " + std::to_string(k) +
                        " of the finite element " + fe.get_name() +
                        " does not belong to exactly one of the E_real, "
                        "E_imag, H_real and H_imag fields."));

      // Base function of the shape function k. The function
      // system_to_base_index identifies k by three indices:
      //  - the base element it belongs to (one per field);
      //  - the component of the field it represents. FE_DGQ^dim builds a
      //    vector field from the scalar FE_DGQ, which represents one component
      //    (x, y or z) of the field. FE_Nedelec is a vector element that
      //    represents the three components at once, so this index is always 0;
      //  - its index within the base element.
      // The base function combines the field component and the index within
      // the base element to number the shape functions of one field from 0 to
      // n_base_functions - 1. Since the four base elements are identical, a
      // base function is the same function in the four fields.
      const auto        &base_index            = fe.system_to_base_index(k);
      const unsigned int base_element          = base_index.first.first;
      const unsigned int field_component       = base_index.first.second;
      const unsigned int index_in_base_element = base_index.second;
      const unsigned int n_dofs_base_element =
        fe.base_element(base_element).n_dofs_per_cell();
      const unsigned int base_function =
        field_component * n_dofs_base_element + index_in_base_element;

      // Each base function must appear exactly once in each field. Since the
      // finite element has 4 * n_base_functions shape functions, checking that
      // no entry is written twice also guarantees that all the entries of
      // local_dof_index_map are filled.
      AssertThrow(base_function < n_base_functions &&
                    local_dof_index_map[field_index][base_function] ==
                      numbers::invalid_unsigned_int,
                  ExcMessage(
                    "The four fields of the finite element " + fe.get_name() +
                    " do not use the same base element. The time-harmonic "
                    "Maxwell solver requires the E_real, E_imag, H_real and "
                    "H_imag fields to be discretized with the same finite "
                    "element."));

      local_dof_index_map[field_index][base_function] = k;
    }
}

template <int dim>
void
TimeHarmonicMaxwellScratchData<dim>::identify_tangential_base_functions(
  const FiniteElement<dim> &fe,
  const std::array<std::vector<unsigned int>, n_electromagnetic_fields>
                                         &local_dof_index_map,
  std::vector<std::vector<unsigned int>> &tangential_base_functions) const
{
  // Base function of each local dof, i.e. the inverse of the local dof index
  // map
  std::vector<unsigned int> base_function_of_dof(fe.n_dofs_per_cell(),
                                                 numbers::invalid_unsigned_int);
  for (const auto &field_local_dof_indices : local_dof_index_map)
    for (unsigned int i = 0; i < field_local_dof_indices.size(); ++i)
      base_function_of_dof[field_local_dof_indices[i]] = i;

  const unsigned int n_faces = fe.reference_cell().n_faces();
  tangential_base_functions.assign(n_faces, std::vector<unsigned int>());

  for (unsigned int face = 0; face < n_faces; ++face)
    {
      // The base functions whose degrees of freedom are located on the face
      // are the only ones whose tangential trace does not vanish on it. These
      // degrees of freedom belong to the four fields, so each base function
      // appears four times. The duplicates are removed after sorting the list.
      tangential_base_functions[face].reserve(fe.n_dofs_per_face(face));
      for (unsigned int i = 0; i < fe.n_dofs_per_face(face); ++i)
        tangential_base_functions[face].emplace_back(
          base_function_of_dof[fe.face_to_cell_index(i, face)]);

      std::ranges::sort(tangential_base_functions[face]);
      const auto duplicates =
        std::ranges::unique(tangential_base_functions[face]);
      tangential_base_functions[face].erase(duplicates.begin(),
                                            duplicates.end());
    }
}

template <int dim>
void
TimeHarmonicMaxwellScratchData<dim>::enable_temperature(
  const FiniteElement<dim>  &fe_temperature,
  const Quadrature<dim>     &cell_quadrature,
  const Quadrature<dim - 1> &face_quadrature,
  const Mapping<dim>        &mapping)
{
  this->gather_temperature = true;
  this->fe_values_temperature =
    std::make_shared<FEValues<dim>>(mapping,
                                    fe_temperature,
                                    cell_quadrature,
                                    update_values | update_quadrature_points);
  this->fe_face_values_temperature =
    std::make_shared<FEFaceValues<dim>>(mapping,
                                        fe_temperature,
                                        face_quadrature,
                                        update_values |
                                          update_quadrature_points);
}

template <int dim>
void
TimeHarmonicMaxwellScratchData<dim>::enable_void_fraction(
  const FiniteElement<dim>  &fe_void_fraction,
  const Quadrature<dim>     &cell_quadrature,
  const Quadrature<dim - 1> &face_quadrature,
  const Mapping<dim>        &mapping)
{
  this->gather_void_fraction = true;
  this->fe_values_void_fraction =
    std::make_shared<FEValues<dim>>(mapping,
                                    fe_void_fraction,
                                    cell_quadrature,
                                    update_values | update_quadrature_points);
  this->fe_face_values_void_fraction =
    std::make_shared<FEFaceValues<dim>>(mapping,
                                        fe_void_fraction,
                                        face_quadrature,
                                        update_values |
                                          update_quadrature_points);
}

template <int dim>
void
TimeHarmonicMaxwellScratchData<dim>::reinit(
  [[maybe_unused]] const typename DoFHandler<dim>::active_cell_iterator &cell,
  [[maybe_unused]] const typename DoFHandler<dim>::active_cell_iterator &cell_test,
  [[maybe_unused]] const Function<dim> &current_density_function,
  [[maybe_unused]] const Function<dim> &magnetic_current_density_function)
{
  // The curl of the test functions and the cross products are only defined in
  // 3D. The dimension is checked at compile time so the 3D operations are not
  // compiled when dim = 2.
  if constexpr (dim != 3)
    {
      AssertThrow(false, TimeHarmonicMaxwellDimensionNotSupported(dim));
    }
  else
    {
      this->material_id = cell->material_id();

      // We check if the physical properties depend on the temperature and
      // void fraction fields. If so, the solver will evaluate them at the
      // quadrature points using reinit_temperature and reinit_void_fraction.
      this->cell_material_needs_temperature =
        electromagnetic_properties_depend_on(properties_manager,
                                             material_id,
                                             field::temperature);
      this->cell_material_needs_void_fraction =
        electromagnetic_properties_depend_on(properties_manager,
                                             material_id,
                                             field::void_fraction);

      this->fe_values_trial_interior.reinit(cell);
      this->fe_values_test.reinit(cell_test);

      this->quadrature_points =
        this->fe_values_trial_interior.get_quadrature_points();

      // Imposed electric and magnetic current densities. The first dim
      // components of each function are the real part of the phasor and the
      // last dim components are its imaginary part.
      current_density_function.vector_value_list(
        this->quadrature_points, this->current_density_function_values);
      magnetic_current_density_function.vector_value_list(
        this->quadrature_points,
        this->magnetic_current_density_function_values);

      for (unsigned int q = 0; q < n_q_points; ++q)
        this->JxW[q] = this->fe_values_trial_interior.JxW(q);

      // Base functions of the test space and their curl. Since the four
      // fields share the same base functions, they are evaluated with the
      // E_real shape functions only.
      for (unsigned int i = 0; i < n_base_functions_test; ++i)
        {
          const unsigned int k = this->test_local_dof_index_map[E_real][i];
          for (unsigned int q = 0; q < n_q_points; ++q)
          this->JxW[q] = this->fe_values_trial_interior.JxW(q);

          for (unsigned int d = 0; d < dim; ++d)
            {
              this->current_density_values[q][d] = {
                this->current_density_function_values[q][d],
                this->current_density_function_values[q][d + dim]};
              this->magnetic_current_density_values[q][d] = {
                this->magnetic_current_density_function_values[q][d],
                this->magnetic_current_density_function_values[q][d + dim]};
            }

          // Electric test functions F
          for (const unsigned int k : this->test_dofs_electric)
            {
              phi_test[i][q] = fe_values_test[extractor_E_real].value(k, q);
              curl_phi_test[i][q] = fe_values_test[extractor_E_real].curl(k, q);
            }
        }

      // Base functions of the interior trial space, evaluated in the same
      // way
      for (unsigned int j = 0; j < n_base_functions_trial_interior; ++j)
        {
          const unsigned int k =
            this->trial_interior_local_dof_index_map[E_real][j];
          for (unsigned int q = 0; q < n_q_points; ++q)
            phi_trial_interior[j][q] =
              fe_values_trial_interior[extractor_E_real].value(k, q);
        }
    }
}

template <int dim>
void
TimeHarmonicMaxwellScratchData<dim>::reinit_face(
  [[maybe_unused]] const typename DoFHandler<dim>::active_cell_iterator
    &cell_skeleton,
  [[maybe_unused]] const typename DoFHandler<dim>::active_cell_iterator
                                     &cell_test,
  [[maybe_unused]] const unsigned int face_no)
{
  if constexpr (dim != 3)
    {
      AssertThrow(false, TimeHarmonicMaxwellDimensionNotSupported(dim));
    }
  else
    {
      const auto face        = cell_skeleton->face(face_no);
      this->face_no          = face_no;
      this->face_at_boundary = face->at_boundary();
      this->face_boundary_id = this->face_at_boundary ?
                                 face->boundary_id() :
                                 numbers::invalid_boundary_id;
      std::ranges::fill(this->face_temperature_values, 0.);
      std::ranges::fill(this->face_void_fraction_values, 1.);

      this->fe_face_values_test.reinit(cell_test, face_no);
      this->fe_face_values_trial_skeleton.reinit(cell_skeleton, face_no);

      for (unsigned int q = 0; q < n_face_q_points; ++q)
        {
          this->face_JxW[q] = this->fe_face_values_trial_skeleton.JxW(q);
          this->face_quadrature_points[q] =
            this->fe_face_values_trial_skeleton.quadrature_point(q);
          this->face_normals[q] =
            this->fe_face_values_trial_skeleton.normal_vector(q);
        }

      // Base functions of the test space associated with the face, evaluated
      // with the E_real shape functions since the four fields share the same
      // base functions.
      for (const unsigned int i : this->test_tangential_base_functions[face_no])
        {
          const unsigned int k = this->test_local_dof_index_map[E_real][i];
          for (unsigned int q = 0; q < n_face_q_points; ++q)
            {
              phi_test_face[i][q] =
                fe_face_values_test[extractor_E_real].value(k, q);
              n_cross_phi_test_face[i][q] =
                cross_product_3d(face_normals[q], phi_test_face[i][q]);
            }
        }

      // Base functions of the skeleton trial space associated with the face.
      // To be in H^-1/2(curl), the fields need to have the tangential trace
      // mapping (n x (E x n)) which extracts the tangential component of the
      // field at the face.
      for (const unsigned int j :
           this->trial_skeleton_tangential_base_functions[face_no])
        {
          const unsigned int k =
            this->trial_skeleton_local_dof_index_map[E_real][j];
          for (unsigned int q = 0; q < n_face_q_points; ++q)
            {
              tangential_phi_trial_skeleton[j][q] = tangential_component(
                fe_face_values_trial_skeleton[extractor_E_real].value(k, q),
                face_normals[q]);
              n_cross_tangential_phi_trial_skeleton[j][q] =
                cross_product_3d(face_normals[q],
                                 tangential_phi_trial_skeleton[j][q]);
            }
        }
    }
}

template <int dim>
void
TimeHarmonicMaxwellScratchData<dim>::calculate_physical_properties()
{
  set_field_vector(field::temperature, this->temperature_values, this->fields);
  set_field_vector(field::void_fraction,
                   this->void_fraction_values,
                   this->fields);
  compute_effective_electromagnetic_properties(
    this->properties_manager,
    this->fields,
    this->material_id,
    this->effective_electric_permittivities,
    this->effective_magnetic_permeabilities);
}

template <int dim>
void
TimeHarmonicMaxwellScratchData<dim>::calculate_cell_coefficients()
{
  static constexpr std::complex<double> imag{0., 1.};

  for (unsigned int q = 0; q < n_q_points; ++q)
    {
      const std::complex<double> iweps =
        imag * omega * this->effective_electric_permittivities[q];
      const std::complex<double> iwmu =
        imag * omega * this->effective_magnetic_permeabilities[q];

      this->JxW_FF_container[q]    = (1. + std::norm(iweps)) * this->JxW[q];
      this->JxW_II_container[q]    = (1. + std::norm(iwmu)) * this->JxW[q];
      this->iweps_JxW_container[q] = iweps * this->JxW[q];
      this->iwmu_JxW_container[q]  = iwmu * this->JxW[q];
    }
}

template <int dim>
void
TimeHarmonicMaxwellScratchData<dim>::calculate_face_physical_properties()
{
  set_field_vector(field::temperature,
                   this->face_temperature_values,
                   this->face_fields);
  set_field_vector(field::void_fraction,
                   this->face_void_fraction_values,
                   this->face_fields);
  compute_effective_electromagnetic_properties(
    this->properties_manager,
    this->face_fields,
    this->material_id,
    this->face_effective_electric_permittivities,
    this->face_effective_magnetic_permeabilities);
}

template <int dim>
template <typename VectorType>
void
TimeHarmonicMaxwellScratchData<dim>::reinit_temperature(
  const typename DoFHandler<dim>::active_cell_iterator &cell_temperature,
  const VectorType                                     &temperature_solution)
{
  fe_values_temperature->reinit(cell_temperature);
  fe_values_temperature->get_function_values(temperature_solution,
                                             this->temperature_values);
}

template <int dim>
template <typename VectorType>
void
TimeHarmonicMaxwellScratchData<dim>::reinit_face_temperature(
  const typename DoFHandler<dim>::active_cell_iterator &cell_temperature,
  const unsigned int                                    face_no,
  const VectorType                                     &temperature_solution)
{
  fe_face_values_temperature->reinit(cell_temperature, face_no);
  fe_face_values_temperature->get_function_values(
    temperature_solution, this->face_temperature_values);
}

template <int dim>
template <typename VectorType>
void
TimeHarmonicMaxwellScratchData<dim>::reinit_void_fraction(
  const typename DoFHandler<dim>::active_cell_iterator &cell_void_fraction,
  const VectorType                                     &void_fraction_solution)
{
  fe_values_void_fraction->reinit(cell_void_fraction);
  fe_values_void_fraction->get_function_values(void_fraction_solution,
                                               this->void_fraction_values);
}

template <int dim>
template <typename VectorType>
void
TimeHarmonicMaxwellScratchData<dim>::reinit_face_void_fraction(
  const typename DoFHandler<dim>::active_cell_iterator &cell_void_fraction,
  const unsigned int                                    face_no,
  const VectorType                                     &void_fraction_solution)
{
  fe_face_values_void_fraction->reinit(cell_void_fraction, face_no);
  fe_face_values_void_fraction->get_function_values(
    void_fraction_solution, this->face_void_fraction_values);
}

template class TimeHarmonicMaxwellScratchData<2>;
template class TimeHarmonicMaxwellScratchData<3>;

template void
TimeHarmonicMaxwellScratchData<2>::reinit_temperature<GlobalVectorType>(
  const DoFHandler<2>::active_cell_iterator &,
  const GlobalVectorType &);

template void
TimeHarmonicMaxwellScratchData<3>::reinit_temperature<GlobalVectorType>(
  const DoFHandler<3>::active_cell_iterator &,
  const GlobalVectorType &);

template void
TimeHarmonicMaxwellScratchData<2>::reinit_face_temperature<GlobalVectorType>(
  const DoFHandler<2>::active_cell_iterator &,
  const unsigned int,
  const GlobalVectorType &);

template void
TimeHarmonicMaxwellScratchData<3>::reinit_face_temperature<GlobalVectorType>(
  const DoFHandler<3>::active_cell_iterator &,
  const unsigned int,
  const GlobalVectorType &);

template void
TimeHarmonicMaxwellScratchData<2>::reinit_void_fraction<GlobalVectorType>(
  const DoFHandler<2>::active_cell_iterator &,
  const GlobalVectorType &);

template void
TimeHarmonicMaxwellScratchData<3>::reinit_void_fraction<GlobalVectorType>(
  const DoFHandler<3>::active_cell_iterator &,
  const GlobalVectorType &);

template void
TimeHarmonicMaxwellScratchData<2>::reinit_face_void_fraction<GlobalVectorType>(
  const DoFHandler<2>::active_cell_iterator &,
  const unsigned int,
  const GlobalVectorType &);

template void
TimeHarmonicMaxwellScratchData<3>::reinit_face_void_fraction<GlobalVectorType>(
  const DoFHandler<3>::active_cell_iterator &,
  const unsigned int,
  const GlobalVectorType &);
