// SPDX-FileCopyrightText: Copyright (c) 2025-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/multiphysics.h>

#include <solvers/time_harmonic_maxwell.h>

#include <deal.II/base/work_stream.h>

#include <deal.II/dofs/dof_renumbering.h>

#include <deal.II/fe/fe_system.h>

#include <deal.II/lac/lapack_support.h>
#include <deal.II/lac/sparsity_tools.h>
#include <deal.II/lac/trilinos_solver.h>

#include <deal.II/numerics/vector_tools.h>

#include <fstream>
#include <iomanip>
#include <sstream>

template <int dim>
TimeHarmonicMaxwell<dim>::TimeHarmonicMaxwell(
  MultiphysicsInterface<dim>      *multiphysics_interface,
  const SimulationParameters<dim> &p_simulation_parameters,
  const std::shared_ptr<parallel::DistributedTriangulationBase<dim>>
                                    &p_triangulation,
  std::shared_ptr<SimulationControl> p_simulation_control)
  : AuxiliaryPhysics<dim, GlobalVectorType>()
  , multiphysics(multiphysics_interface)
  , computing_timer(p_triangulation->get_mpi_communicator(),
                    this->pcout,
                    TimerOutput::never,
                    TimerOutput::wall_times)
  , simulation_parameters(p_simulation_parameters)
  , triangulation(p_triangulation)
  , simulation_control(std::move(p_simulation_control))
  , dof_handler_trial_interior(
      std::make_shared<DoFHandler<dim>>(*triangulation))
  , dof_handler_trial_skeleton(
      std::make_shared<DoFHandler<dim>>(*triangulation))
  , dof_handler_test(std::make_shared<DoFHandler<dim>>(*triangulation))
  , extractor_E_real(0)
  , extractor_E_imag(dim)
  , extractor_H_real(2 * dim)
  , extractor_H_imag(3 * dim)
{
  this->pcout << std::setprecision(simulation_control->get_log_precision())
              << std::scientific;

  if (simulation_parameters.mesh.simplex)
    {
      // for simplex meshes
      AssertThrow(
        false,
        ExcMessage(
          "TimeHarmonicMaxwell solver not yet implemented for simplex meshes."));
    }
  else
    {
      AssertThrow(dim == 3, TimeHarmonicMaxwellDimensionNotSupported(dim));

      AssertThrow(
        simulation_parameters.fem_parameters.electromagnetics_trial_degree <
          simulation_parameters.fem_parameters.electromagnetics_test_degree,
        ExcMessage(
          "The DPG method requires the test space to be of higher order than the trial space."));

      // Usual case, for quad/hex meshes
      fe_trial_interior = std::make_shared<FESystem<dim>>(
        FE_DGQ<dim>(
          simulation_parameters.fem_parameters.electromagnetics_trial_degree) ^
          dim,
        FE_DGQ<dim>(
          simulation_parameters.fem_parameters.electromagnetics_trial_degree) ^
          dim,
        FE_DGQ<dim>(
          simulation_parameters.fem_parameters.electromagnetics_trial_degree) ^
          dim,
        FE_DGQ<dim>(
          simulation_parameters.fem_parameters.electromagnetics_trial_degree) ^
          dim);
      fe_trial_skeleton = std::make_shared<FESystem<dim>>(
        FE_Nedelec<dim>(
          simulation_parameters.fem_parameters.electromagnetics_trial_degree),
        FE_Nedelec<dim>(
          simulation_parameters.fem_parameters.electromagnetics_trial_degree),
        FE_Nedelec<dim>(
          simulation_parameters.fem_parameters.electromagnetics_trial_degree),
        FE_Nedelec<dim>(
          simulation_parameters.fem_parameters.electromagnetics_trial_degree));
      fe_test = std::make_shared<FESystem<dim>>(
        FE_Nedelec<dim>(
          simulation_parameters.fem_parameters.electromagnetics_test_degree),
        FE_Nedelec<dim>(
          simulation_parameters.fem_parameters.electromagnetics_test_degree),
        FE_Nedelec<dim>(
          simulation_parameters.fem_parameters.electromagnetics_test_degree),
        FE_Nedelec<dim>(
          simulation_parameters.fem_parameters.electromagnetics_test_degree));
      // When using DG p=0, we still need a mapping of degree 1 to compute the
      // quadrature points in the cells, so we use the maximum of the trial
      // degree and 1 for the mapping.
      mapping = std::make_shared<MappingQ<dim>>(
        std::max(fe_trial_interior->degree, 1U));
      cell_quadrature = std::make_shared<QGauss<dim>>(fe_test->degree + 1);
      face_quadrature = std::make_shared<QGauss<dim - 1>>(fe_test->degree + 1);
    }

  // Initialize solutions shared_ptr
  present_solution          = std::make_shared<GlobalVectorType>();
  present_solution_skeleton = std::make_shared<GlobalVectorType>();

  // Allocate solution transfer
  solution_transfer = std::make_shared<SolutionTransfer<dim, GlobalVectorType>>(
    *dof_handler_trial_interior);

  // We may need the temperature field for the physical properties. If so,
  // we create the corresponding FEValues object to evaluate the temperature at
  // the quadrature points and its container to store the values.
  const PhysicalPropertiesManager &physical_properties_manager =
    simulation_parameters.physical_properties_manager;
  unsigned int number_of_material_ids =
    physical_properties_manager.get_number_of_fluids() +
    physical_properties_manager.get_number_of_solids() - 1;

  // The DPG error estimator is only needed when it is the error estimator of
  // the electromagnetic fields.
  const auto &adaptation_variables =
    this->simulation_parameters.mesh_adaptation.variables;
  const auto electromagnetic_adaptation =
    adaptation_variables.find(Variable::electromagnetic_fields);
  needs_dpg_error_estimator =
    (electromagnetic_adaptation != adaptation_variables.end()) &&
    (electromagnetic_adaptation->second.error_estimator ==
     Parameters::MultipleAdaptationParameters::ErrorEstimator::dpg);

  needs_temperature   = false;
  needs_void_fraction = false;
  for (unsigned int material_id = 0; material_id <= number_of_material_ids;
       ++material_id)
    {
      needs_temperature =
        needs_temperature ||
        electromagnetic_properties_depend_on(physical_properties_manager,
                                             material_id,
                                             field::temperature);
      needs_void_fraction =
        needs_void_fraction ||
        electromagnetic_properties_depend_on(physical_properties_manager,
                                             material_id,
                                             field::void_fraction);
    }

  if (needs_temperature)
    {
      // If the temperature is needed, we determine which physics provides it:
      // the heat transfer solution when the heat equation is solved, otherwise
      // the projected particle temperature of CFD-DEM. The latter is only
      // available with the volume-averaged Navier-Stokes (VANS) formulation of
      // the fluid dynamics, which is the only formulation that provides the
      // void fraction.
      temperature_physics_id = multiphysics->get_fluid_dynamics_formulation() ==
                                   FluidDynamicsFormulation::VANS ?
                                 PhysicsID::particle_temperature :
                                 PhysicsID::heat_transfer;

      // If the heat transfer physics is not active, we throw an exception. The
      // projected particle temperature is not an active physics. Its
      // availability is checked at first use by get_dof_handler() and
      // get_solution().
      if (temperature_physics_id == PhysicsID::heat_transfer)
        {
          const std::vector<PhysicsID> active_physics_ids =
            multiphysics->get_active_physics();

          AssertThrow(
            std::ranges::find(active_physics_ids, PhysicsID::heat_transfer) !=
              active_physics_ids.end(),
            ExcMessage(
              "User-defined temperature-dependent electromagnetic properties requested without heat transfer physics. Enable heat transfer in the multiphysics subsection."));
        }
    }

  if (needs_void_fraction)
    {
      // The void fraction is only available with the volume-averaged
      // Navier-Stokes (VANS) formulation of the fluid dynamics. It is never an
      // active physics, so it cannot be checked in the list of active physics.
      // Instead, we check the formulation of the fluid dynamics solver.
      AssertThrow(
        multiphysics->get_fluid_dynamics_formulation() ==
          FluidDynamicsFormulation::VANS,
        ExcMessage(
          "Void fraction-dependent electromagnetic properties (fluid-dispersed phase interaction) require the volume-averaged Navier-Stokes (VANS) formulation, which provides the void fraction."));
    }
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::print_THM_setup_memory(
  const TrilinosWrappers::SparsityPattern &sparsity_pattern)
{
  auto       mpi_communicator = triangulation->get_mpi_communicator();
  const auto this_mpi_process =
    Utilities::MPI::this_mpi_process(mpi_communicator);
  constexpr double bytes_to_gb = 1.0 / (1024.0 * 1024.0 * 1024.0);

  // Fetch memory consumption information on each process
  const auto present_solution_memory =
    this->present_solution->memory_consumption() * bytes_to_gb;
  const auto present_solution_skeleton_memory =
    this->present_solution_skeleton->memory_consumption() * bytes_to_gb;
  const auto system_rhs_memory =
    this->system_rhs.memory_consumption() * bytes_to_gb;
  // The TrilinosWrappers::SparsityPattern class does not implement
  // memory_consumption(), so we use a proxy: the number of nonzero entries
  // stored on this process times the size of the local column indices, which
  // Epetra stores as int.
  const auto sparsity_pattern_memory =
    static_cast<double>(
      sparsity_pattern.trilinos_sparsity_pattern().NumMyNonzeros()) *
    sizeof(int) * bytes_to_gb;
  const auto system_matrix_memory =
    this->system_matrix.memory_consumption() * bytes_to_gb;
  const auto dof_handler_trial_interior_memory =
    this->dof_handler_trial_interior->memory_consumption() * bytes_to_gb;
  const auto dof_handler_trial_skeleton_memory =
    this->dof_handler_trial_skeleton->memory_consumption() * bytes_to_gb;
  const auto dof_handler_test_memory =
    this->dof_handler_test->memory_consumption() * bytes_to_gb;

  // Gather memory consumption information from all ranks to rank 0
  const auto present_solution_memory_by_rank =
    Utilities::MPI::gather(mpi_communicator, present_solution_memory, 0);
  const auto present_solution_skeleton_memory_by_rank =
    Utilities::MPI::gather(mpi_communicator,
                           present_solution_skeleton_memory,
                           0);
  const auto system_rhs_memory_by_rank =
    Utilities::MPI::gather(mpi_communicator, system_rhs_memory, 0);
  const auto sparsity_pattern_memory_by_rank =
    Utilities::MPI::gather(mpi_communicator, sparsity_pattern_memory, 0);
  const auto system_matrix_memory_by_rank =
    Utilities::MPI::gather(mpi_communicator, system_matrix_memory, 0);
  const auto dof_handler_trial_interior_memory_by_rank =
    Utilities::MPI::gather(mpi_communicator,
                           dof_handler_trial_interior_memory,
                           0);
  const auto dof_handler_trial_skeleton_memory_by_rank =
    Utilities::MPI::gather(mpi_communicator,
                           dof_handler_trial_skeleton_memory,
                           0);
  const auto dof_handler_test_memory_by_rank =
    Utilities::MPI::gather(mpi_communicator, dof_handler_test_memory, 0);

  // Sum memory consumption across all ranks to get total memory usage
  const auto present_solution_memory_total =
    Utilities::MPI::sum(present_solution_memory, mpi_communicator);
  const auto present_solution_skeleton_memory_total =
    Utilities::MPI::sum(present_solution_skeleton_memory, mpi_communicator);
  const auto system_rhs_memory_total =
    Utilities::MPI::sum(system_rhs_memory, mpi_communicator);
  const auto sparsity_pattern_memory_total =
    Utilities::MPI::sum(sparsity_pattern_memory, mpi_communicator);
  const auto system_matrix_memory_total =
    Utilities::MPI::sum(system_matrix_memory, mpi_communicator);
  const auto dof_handler_trial_interior_memory_total =
    Utilities::MPI::sum(dof_handler_trial_interior_memory, mpi_communicator);
  const auto dof_handler_trial_skeleton_memory_total =
    Utilities::MPI::sum(dof_handler_trial_skeleton_memory, mpi_communicator);
  const auto dof_handler_test_memory_total =
    Utilities::MPI::sum(dof_handler_test_memory, mpi_communicator);

  // Print memory consumption information on rank 0
  if (this_mpi_process == 0)
    {
      const auto total_memory =
        present_solution_memory_total + present_solution_skeleton_memory_total +
        system_rhs_memory_total + sparsity_pattern_memory_total +
        system_matrix_memory_total + dof_handler_trial_interior_memory_total +
        dof_handler_trial_skeleton_memory_total + dof_handler_test_memory_total;

      announce_string(this->pcout,
                      "Time-Harmonic Maxwell Memory Diagnostics",
                      65,
                      '=');

      // When debugging memory issues if rank is needed turn this parameter
      // to true to have the memory consumption of each rank printed,
      // otherwise only the total memory consumption across all ranks will
      // be printed.
      bool print_memory_by_rank = true;
      if (print_memory_by_rank)
        {
          this->pcout << "  *** By rank memory *** " << std::endl;

          print_memory_consumption(this->pcout,
                                   "present_solution",
                                   present_solution_memory_by_rank.size(),
                                   present_solution_memory_by_rank);
          print_memory_consumption(
            this->pcout,
            "present_solution_skeleton",
            present_solution_skeleton_memory_by_rank.size(),
            present_solution_skeleton_memory_by_rank);
          print_memory_consumption(this->pcout,
                                   "system_rhs",
                                   system_rhs_memory_by_rank.size(),
                                   system_rhs_memory_by_rank);

          print_memory_consumption(this->pcout,
                                   "sparsity_pattern",
                                   sparsity_pattern_memory_by_rank.size(),
                                   sparsity_pattern_memory_by_rank);
          print_memory_consumption(this->pcout,
                                   "system_matrix",
                                   system_matrix_memory_by_rank.size(),
                                   system_matrix_memory_by_rank);
          print_memory_consumption(
            this->pcout,
            "dof_handler_trial_interior",
            dof_handler_trial_interior_memory_by_rank.size(),
            dof_handler_trial_interior_memory_by_rank);
          print_memory_consumption(
            this->pcout,
            "dof_handler_trial_skeleton",
            dof_handler_trial_skeleton_memory_by_rank.size(),
            dof_handler_trial_skeleton_memory_by_rank);
          print_memory_consumption(this->pcout,
                                   "dof_handler_test",
                                   dof_handler_test_memory_by_rank.size(),
                                   dof_handler_test_memory_by_rank);

          this->pcout
            << "=================================================================="
            << std::endl;
        }

      this->pcout << "  *** Total memory consumption (GB) *** " << std::endl;
      this->pcout << "  present_solution : " << present_solution_memory_total
                  << std::endl;
      this->pcout << "  present_solution_skeleton : "
                  << present_solution_skeleton_memory_total << std::endl;
      this->pcout << "  system_rhs : " << system_rhs_memory_total << std::endl;
      this->pcout << "  sparsity_pattern : " << sparsity_pattern_memory_total
                  << std::endl;
      this->pcout << "  system_matrix : " << system_matrix_memory_total
                  << std::endl;
      this->pcout << "  dof_handler_trial_interior : "
                  << dof_handler_trial_interior_memory_total << std::endl;
      this->pcout << "  dof_handler_trial_skeleton : "
                  << dof_handler_trial_skeleton_memory_total << std::endl;
      this->pcout << "  dof_handler_test : " << dof_handler_test_memory_total
                  << std::endl;
      this->pcout << "  Total DPG solver memory consumption : " << total_memory
                  << std::endl;
      this->pcout
        << " =================================================================="
        << std::endl;
    }
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::compute_electromagnetic_scaling(
  const PhysicalPropertiesManager &physical_properties_manager)
{
  // Define reusable variables for the computation of the scaling factor.
  auto        mpi_communicator = this->triangulation->get_mpi_communicator();
  const auto &electromagnetic_parameters =
    this->simulation_parameters.multiphysics.time_harmonic_maxwell_parameters;
  constexpr double void_impedance =
    4 * numbers::PI *
    29.9792458; // Void impedance in Ohms, the unit conversion of this value is
                // done when computing the scaling factor. The factor 29.9792458
                // is the speed of light in cm/ns and is used to make it
                // convenient when multiplying by the void permeability to
                // obtain the void impedance in the desired units (e.g., Ohms).

  // Initialize the amplitude. The default value is put to zero.
  // If there are no waveguide inlets, the maximum of amplitude will be taken
  // between 0 and a strictly positive value ensuring that the strictly positive
  // value remains.
  double max_port_electric_amplitude = 0.0;

  // If there are waveguide inlets we need to compute their scaling from the
  // input power provided by the user.
  if (electromagnetic_parameters.number_of_waveguide_inlets > 0)
    {
      const auto &waveguide_powers = electromagnetic_parameters.waveguide_power;

      // The following vector will store the modal power for each waveguide
      // inlet boundary condition computed from integrating the Poynting vector
      // of the incident wave over the inlet face.
      std::vector<double> waveguide_modal_powers(
        electromagnetic_parameters.number_of_waveguide_inlets, 0.);

      // The following vector will store the waveguide port electric field
      // amplitudes. Those are obtain by computing the square root of the ratio
      // between the input power provided by the user and the modal power
      // computed from integrating the Poynting vector of the incident wave over
      // the inlet face.
      std::vector<double> waveguide_ports_electric_amplitudes(
        electromagnetic_parameters.number_of_waveguide_inlets, 0.);

      // We need to define a FEFaceValues object to perform the integral of the
      // Poynting vector on faces
      FEFaceValues<dim>  fe_face_values_trial_skeleton(*this->mapping,
                                                      *this->fe_trial_skeleton,
                                                      *this->face_quadrature,
                                                      update_quadrature_points |
                                                        update_normal_vectors |
                                                        update_JxW_values);
      const unsigned int n_face_q_points =
        fe_face_values_trial_skeleton.n_quadrature_points;
      BoundaryConditions::TimeHarmonicMaxwellBoundaryType bc_type;

      // Containers for electromagnetic quantities at the quadrature points
      Tensor<1, dim, std::complex<double>> E_inc;
      Tensor<1, dim, std::complex<double>> H_inc;
      std::vector<std::complex<double>>    effective_electric_permittivities(
        n_face_q_points);
      std::vector<std::complex<double>> effective_magnetic_permeabilities(
        n_face_q_points);
      unsigned int material_id;
      bool         cell_material_needs_temperature   = false;
      bool         cell_material_needs_void_fraction = false;

      // The temperature field is only needed when at least one electromagnetic
      // property depends on temperature.

      std::unique_ptr<FEFaceValues<dim>> fe_face_values_temperature;
      const DoFHandler<dim>             *dof_handler_temperature = nullptr;
      const GlobalVectorType            *temperature_solution    = nullptr;
      std::vector<double> temperature_face_values(n_face_q_points);
      std::map<field, std::vector<double>> field_values_vector;

      if (needs_temperature)
        {
          dof_handler_temperature =
            &this->multiphysics->get_dof_handler(temperature_physics_id);
          fe_face_values_temperature = std::make_unique<FEFaceValues<dim>>(
            *this->mapping,
            dof_handler_temperature->get_fe(),
            *this->face_quadrature,
            update_values | update_quadrature_points);
          temperature_solution =
            &this->multiphysics->get_solution(temperature_physics_id);
        }

      // Likewise, the void fraction field is only needed when at least one
      // electromagnetic property depends on the void fraction.
      std::unique_ptr<FEFaceValues<dim>> fe_face_values_void_fraction;
      const DoFHandler<dim>             *dof_handler_void_fraction = nullptr;
      const GlobalVectorType            *void_fraction_solution    = nullptr;
      std::vector<double> void_fraction_face_values(n_face_q_points, 1.);

      if (needs_void_fraction)
        {
          dof_handler_void_fraction =
            &this->multiphysics->get_dof_handler(PhysicsID::void_fraction);
          fe_face_values_void_fraction = std::make_unique<FEFaceValues<dim>>(
            *this->mapping,
            dof_handler_void_fraction->get_fe(),
            *this->face_quadrature,
            update_values | update_quadrature_points);
          void_fraction_solution =
            &this->multiphysics->get_solution(PhysicsID::void_fraction);
        }


      // Here we perform the Poynting vector integration over the waveguide
      // inlet faces.
      for (const auto &cell : triangulation->active_cell_iterators())
        {
          if (cell->is_locally_owned())
            {
              material_id = cell->material_id();

              // We check if the physical properties depend on the temperature
              // and void fraction fields. If so, we will need to evaluate them
              // at the quadrature points.
              cell_material_needs_temperature =
                electromagnetic_properties_depend_on(
                  physical_properties_manager, material_id, field::temperature);
              cell_material_needs_void_fraction =
                electromagnetic_properties_depend_on(
                  physical_properties_manager,
                  material_id,
                  field::void_fraction);

              for (const auto &face : cell->face_iterators())
                {
                  if (!(face->at_boundary()))
                    continue;

                  fe_face_values_trial_skeleton.reinit(cell, face);

                  if (cell_material_needs_temperature)
                    {
                      const typename DoFHandler<dim>::active_cell_iterator
                        cell_temperature = cell->as_dof_handler_iterator(
                          *dof_handler_temperature);
                      fe_face_values_temperature->reinit(cell_temperature,
                                                         face);
                      fe_face_values_temperature->get_function_values(
                        *temperature_solution, temperature_face_values);
                    }
                  else
                    {
                      std::ranges::fill(temperature_face_values, 0.);
                    }

                  if (cell_material_needs_void_fraction)
                    {
                      const typename DoFHandler<dim>::active_cell_iterator
                        cell_void_fraction = cell->as_dof_handler_iterator(
                          *dof_handler_void_fraction);
                      fe_face_values_void_fraction->reinit(cell_void_fraction,
                                                           face);
                      fe_face_values_void_fraction->get_function_values(
                        *void_fraction_solution, void_fraction_face_values);
                    }
                  else
                    {
                      std::ranges::fill(void_fraction_face_values, 1.);
                    }

                  bc_type =
                    this->simulation_parameters
                      .boundary_conditions_time_harmonic_electromagnetics.type
                      .at(face->boundary_id());

                  // We only compute the modal power if its a port boundary
                  if (!(bc_type ==
                        BoundaryConditions::TimeHarmonicMaxwellBoundaryType::
                          waveguide_port))
                    continue;

                  // Get the index of the waveguide port boundary
                  // condition to apply the correct mode parameters
                  const unsigned int waveguide_port_index =
                    get_waveguide_port_index(electromagnetic_parameters,
                                             face->boundary_id());

                  // We update the material properties for the current face
                  // quadrature points.
                  field_values_vector[field::temperature] =
                    temperature_face_values;
                  field_values_vector[field::void_fraction] =
                    void_fraction_face_values;

                  compute_effective_electromagnetic_properties(
                    physical_properties_manager,
                    field_values_vector,
                    material_id,
                    effective_electric_permittivities,
                    effective_magnetic_permeabilities);

                  // Loop over all face quadrature points
                  for (unsigned int q_point = 0; q_point < n_face_q_points;
                       ++q_point)
                    {
                      // Initialize reusable variables
                      const auto &position =
                        fe_face_values_trial_skeleton.quadrature_point(q_point);
                      const auto &normal =
                        fe_face_values_trial_skeleton.normal_vector(q_point);
                      const double JxW_face =
                        fe_face_values_trial_skeleton.JxW(q_point);

                      std::tie(E_inc, H_inc) =
                        compute_waveguide_port_incident_fields(
                          electromagnetic_parameters,
                          position,
                          normal,
                          effective_electric_permittivities[q_point],
                          effective_magnetic_permeabilities[q_point],
                          waveguide_port_index);

                      // The Poynting vector is given by S = 0.5 * Re(E
                      // x H*), where H* is the complex conjugate of H.
                      // The normal points outward from the domain, so
                      // the power entering the domain is given by the
                      // negative of the flux of the Poynting vector
                      // through the face (that's why we have a negative
                      // sign in front of the integral). The cross product
                      // is written explicitly in 3D, so it is only compiled
                      // for dim = 3 (the waveguide port fields are not
                      // defined in 2D).
                      if constexpr (dim == 3)
                        {
                          waveguide_modal_powers[waveguide_port_index] -=
                            0.5 *
                            std::real(
                              normal[0] * (E_inc[1] * std::conj(H_inc[2]) -
                                           E_inc[2] * std::conj(H_inc[1])) +
                              normal[1] * (E_inc[2] * std::conj(H_inc[0]) -
                                           E_inc[0] * std::conj(H_inc[2])) +
                              normal[2] * (E_inc[0] * std::conj(H_inc[1]) -
                                           E_inc[1] * std::conj(H_inc[0]))) *
                            JxW_face;
                        }
                      else
                        {
                          AssertThrow(false,
                                      TimeHarmonicMaxwellDimensionNotSupported(
                                        dim));
                        }
                    }
                }
            }
        }

      // Now we need to aggregate from all the MPI processes to get the global
      // modal power for each waveguide inlet
      for (unsigned int inlets = 0;
           inlets < electromagnetic_parameters.number_of_waveguide_inlets;
           ++inlets)
        {
          // The power amplitude comes from the non-dimensionalization of power:
          // P = 0.5 * int(ExH*)= E_0 * H_0 * P_modal. So we can isolate the
          // electric field amplitude E_0. We don't need to multiply by the
          // dimensionality because we assume user input in W and impedance in
          // Ohms so the resulting units of this integral will always be
          // Volt/length unit (of the mesh).
          waveguide_ports_electric_amplitudes[inlets] =
            std::sqrt(waveguide_powers[inlets] * void_impedance /
                      Utilities::MPI::sum(waveguide_modal_powers[inlets],
                                          mpi_communicator));
        }

      max_port_electric_amplitude =
        *std::ranges::max_element(waveguide_ports_electric_amplitudes);

      // The excitation of each waveguide port is scaled by its amplitude
      // relative to the maximum amplitude of all the ports, so that the
      // strongest port is excited with the unit-amplitude mode. These factors
      // are constant across the quadrature points, so they are computed once
      // here for the Robin boundary condition and the power balance.
      this->waveguide_ports_relative_amplitudes =
        waveguide_ports_electric_amplitudes;
      for (double &amplitude : this->waveguide_ports_relative_amplitudes)
        amplitude /= max_port_electric_amplitude;
    }

  // Now we need to define the electromagnetic scaling factor according to the
  // type chosen by the user.
  if (electromagnetic_parameters.electromagnetic_scaling_type ==
      Parameters::ElectromagneticScalingType::electric_field)
    {
      // We assume that the electric field amplitude provided by the user is MKS
      // (V/m).
      this->electromagnetic_scaling =
        electromagnetic_parameters.electric_field_amplitude;
    }
  else if (electromagnetic_parameters.electromagnetic_scaling_type ==
           Parameters::ElectromagneticScalingType::magnetic_field)
    {
      // We assume that the magnetic field amplitude provided by the user is in
      // MKS (A/m). We convert it to the electric field for convenience to not
      // carry multiple conversion factors when applying the scaling to the
      // solution.
      this->electromagnetic_scaling =
        void_impedance * electromagnetic_parameters.magnetic_field_amplitude;
    }
  else if (electromagnetic_parameters.electromagnetic_scaling_type ==
           Parameters::ElectromagneticScalingType::power)
    { // From the Poynting vector integration and assumptions made in the
      // computation of the waveguide port excitation, the unit here are in V/L,
      // with L being the length unit of the mesh. Therefore, we need to divide
      // by the length unit to get the correct scaling factor in V/m.
      this->electromagnetic_scaling =
        max_port_electric_amplitude /
        this->simulation_parameters.dimensionality.length;
    }
  else if (electromagnetic_parameters.electromagnetic_scaling_type ==
           Parameters::ElectromagneticScalingType::none)
    {
      // The solution is not rescaled. If there are waveguide inlets, their
      // relative powers are already accounted for in the excitation, which is
      // scaled by the amplitude of each inlet relative to the maximum amplitude
      // of all the inlets (see TimeHarmonicMaxwellAssemblerRobinBC). The
      // strongest inlet is therefore excited with the unit-amplitude mode.
      this->electromagnetic_scaling = 1.0;
    }
  else
    {
      AssertThrow(false, ExcMessage("Unknown electromagnetic scaling type."));
    }
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::scale_solution_components(
  const DoFHandler<dim> &dof_handler,
  GlobalVectorType      &solution)
{
  const auto &fe = dof_handler.get_fe();

  if (this->simulation_parameters.multiphysics.time_harmonic_maxwell_parameters
        .electromagnetic_scaling_type ==
      Parameters::ElectromagneticScalingType::none)
    return;

  constexpr double void_impedance = 4 * numbers::PI * 29.9792458;
  // Here, everything is in MKS units, so we need to convert it to the user
  // desired units.
  const double electric_scale =
    this->electromagnetic_scaling *
    this->simulation_parameters.dimensionality.electric_amplitude_scaling;
  const double magnetic_scale =
    this->electromagnetic_scaling / void_impedance *
    this->simulation_parameters.dimensionality.magnetic_amplitude_scaling;

  const IndexSet   &locally_owned_dofs = solution.locally_owned_elements();
  std::vector<bool> dof_scaled(locally_owned_dofs.n_elements(), false);
  std::vector<types::global_dof_index> local_dof_indices(fe.n_dofs_per_cell());

  // We loop over all the cells and apply the correct scaling to the electric
  // and magnetic field components of the solution. We need to do so because the
  // solution is stored as a single vector but contains different physical
  // fields (electric and magnetic) that need to be scaled differently and the
  // system_to_base_index function which allows us to identify which
  // component of the solution corresponds to which dof is based on the local
  // dof index and not the global one. Therefore, we need to loop over all the
  // cells and their local dofs to apply the correct scaling to each component
  // of the solution.
  for (const auto &cell : dof_handler.active_cell_iterators())
    {
      if (cell->is_locally_owned())
        {
          // Get the global dof indices for the current cell
          cell->get_dof_indices(local_dof_indices);

          // Loop over the local dofs of the cell
          for (unsigned int local_dof = 0; local_dof < local_dof_indices.size();
               ++local_dof)
            {
              // Get the global dof index corresponding to the local dof index
              const types::global_dof_index global_dof =
                local_dof_indices[local_dof];

              // Check if the global dof index is locally owned. If not, we skip
              // it since we only want to scale the locally owned part of the
              // solution vector.
              if (!locally_owned_dofs.is_element(global_dof))
                continue;

              const unsigned int locally_owned_position =
                locally_owned_dofs.index_within_set(global_dof);

              // Since we loop over all the cells, we will encounter each dof
              // multiple times (once for each cell it belongs to). We only want
              // to apply the scaling once for each dof, so we keep track of
              // which dofs have already been scaled using the dof_scaled
              // vector. If a dof has already been scaled, we skip it.
              if (dof_scaled[locally_owned_position])
                continue;

              dof_scaled[locally_owned_position] = true;

              // Get the base element of the current dof. Remember that the
              // convention for the FE system we are using is [E_real, E_imag,
              // H_real, H_imag].
              const unsigned int base_element =
                fe.system_to_base_index(local_dof).first.first;

              if (base_element == 0 || base_element == 1)
                solution[global_dof] *= electric_scale;
              else if (base_element == 2 || base_element == 3)
                solution[global_dof] *= magnetic_scale;
            }
        }
    }
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::compute_power_balance()
{
  TimerOutput::Scope t(this->computing_timer,
                       "Calculate electromagnetic power");

  const auto &electromagnetic_parameters =
    this->simulation_parameters.multiphysics.time_harmonic_maxwell_parameters;
  const auto &boundary_conditions =
    this->simulation_parameters
      .boundary_conditions_time_harmonic_electromagnetics;
  const PhysicalPropertiesManager &physical_properties_manager =
    this->simulation_parameters.physical_properties_manager;
  auto mpi_communicator = this->triangulation->get_mpi_communicator();

  constexpr double           void_impedance = 4 * numbers::PI * 29.9792458;
  const std::complex<double> imag(0., 1.);
  const double               omega =
    2.0 * numbers::PI * electromagnetic_parameters.electromagnetic_frequency;

  // Powers through each boundary id. All the entries are initialized on every
  // process for the MPI sums.
  std::map<types::boundary_id, BoundaryPowerType> boundary_powers;
  for (const auto &[boundary_id, type] : boundary_conditions.type)
    boundary_powers[boundary_id] = BoundaryPowerType();

  // Power absorbed in each material. The material id is 0 for the fluid and i
  // for the i-th solid.
  std::vector<double> absorbed_powers(
    physical_properties_manager.get_number_of_solids() + 1, 0.);

  // The interior solution is used for the power absorbed in the cells and
  // the skeleton solution (the traces) for the power through the boundaries
  FEValues<dim>      fe_values_trial_interior(*this->mapping,
                                         *this->fe_trial_interior,
                                         *this->cell_quadrature,
                                         update_values | update_JxW_values);
  FEFaceValues<dim>  fe_face_values_trial_skeleton(*this->mapping,
                                                  *this->fe_trial_skeleton,
                                                  *this->face_quadrature,
                                                  update_values |
                                                    update_quadrature_points |
                                                    update_normal_vectors |
                                                    update_JxW_values);
  const unsigned int n_q_points = fe_values_trial_interior.n_quadrature_points;
  const unsigned int n_face_q_points =
    fe_face_values_trial_skeleton.n_quadrature_points;

  // Containers for electromagnetic quantities at the quadrature points
  std::vector<Tensor<1, dim>>       E_real_values(n_q_points);
  std::vector<Tensor<1, dim>>       E_imag_values(n_q_points);
  std::vector<Tensor<1, dim>>       H_real_values(n_q_points);
  std::vector<Tensor<1, dim>>       H_imag_values(n_q_points);
  std::vector<Tensor<1, dim>>       E_hat_real_values(n_face_q_points);
  std::vector<Tensor<1, dim>>       E_hat_imag_values(n_face_q_points);
  std::vector<Tensor<1, dim>>       H_hat_real_values(n_face_q_points);
  std::vector<Tensor<1, dim>>       H_hat_imag_values(n_face_q_points);
  std::vector<std::complex<double>> effective_electric_permittivities(
    n_q_points);
  std::vector<std::complex<double>> effective_magnetic_permeabilities(
    n_q_points);
  std::vector<std::complex<double>> face_effective_electric_permittivities(
    n_face_q_points);
  std::vector<std::complex<double>> face_effective_magnetic_permeabilities(
    n_face_q_points);

  // The temperature field is only needed when at least one electromagnetic
  // property depends on temperature.
  std::unique_ptr<FEValues<dim>>       fe_values_temperature;
  std::unique_ptr<FEFaceValues<dim>>   fe_face_values_temperature;
  const DoFHandler<dim>               *dof_handler_temperature = nullptr;
  const GlobalVectorType              *temperature_solution    = nullptr;
  std::map<field, std::vector<double>> field_values;

  if (needs_temperature)
    {
      dof_handler_temperature =
        &this->multiphysics->get_dof_handler(temperature_physics_id);
      fe_values_temperature =
        std::make_unique<FEValues<dim>>(*this->mapping,
                                        dof_handler_temperature->get_fe(),
                                        *this->cell_quadrature,
                                        update_values);
      fe_face_values_temperature =
        std::make_unique<FEFaceValues<dim>>(*this->mapping,
                                            dof_handler_temperature->get_fe(),
                                            *this->face_quadrature,
                                            update_values);
      temperature_solution =
        &this->multiphysics->get_solution(temperature_physics_id);
    }

  // Likewise, the void fraction field is only needed when at least one
  // electromagnetic property depends on the void fraction (effective medium of
  // the unresolved CFD-DEM simulations).
  std::unique_ptr<FEValues<dim>>     fe_values_void_fraction;
  std::unique_ptr<FEFaceValues<dim>> fe_face_values_void_fraction;
  const DoFHandler<dim>             *dof_handler_void_fraction = nullptr;
  const GlobalVectorType            *void_fraction_solution    = nullptr;

  if (needs_void_fraction)
    {
      dof_handler_void_fraction =
        &this->multiphysics->get_dof_handler(PhysicsID::void_fraction);
      fe_values_void_fraction =
        std::make_unique<FEValues<dim>>(*this->mapping,
                                        dof_handler_void_fraction->get_fe(),
                                        *this->cell_quadrature,
                                        update_values);
      fe_face_values_void_fraction =
        std::make_unique<FEFaceValues<dim>>(*this->mapping,
                                            dof_handler_void_fraction->get_fe(),
                                            *this->face_quadrature,
                                            update_values);
      void_fraction_solution =
        &this->multiphysics->get_solution(PhysicsID::void_fraction);
    }

  for (const auto &cell : this->triangulation->active_cell_iterators())
    {
      if (!cell->is_locally_owned())
        continue;

      const unsigned int material_id = cell->material_id();

      // We check if the physical properties depend on the temperature and void
      // fraction fields. If so, we will need to evaluate them at the
      // quadrature points.
      const bool cell_material_needs_temperature =
        electromagnetic_properties_depend_on(physical_properties_manager,
                                             material_id,
                                             field::temperature);
      const bool cell_material_needs_void_fraction =
        electromagnetic_properties_depend_on(physical_properties_manager,
                                             material_id,
                                             field::void_fraction);

      // Absorbed power density 0.5 * omega * (Im(eps) |E|^2 + Im(mu) |H|^2),
      // the power per unit volume, which is the electromagnetic heat source of
      // the heat transfer physics (the conductivity is included in Im(eps)).
      // It is integrated over the cell and added to the power absorbed in the
      // material of the cell.
      AssertIndexRange(material_id, absorbed_powers.size());
      fe_values_trial_interior.reinit(
        cell->as_dof_handler_iterator(*this->dof_handler_trial_interior));
      fe_values_trial_interior[this->extractor_E_real].get_function_values(
        *this->present_solution, E_real_values);
      fe_values_trial_interior[this->extractor_E_imag].get_function_values(
        *this->present_solution, E_imag_values);
      fe_values_trial_interior[this->extractor_H_real].get_function_values(
        *this->present_solution, H_real_values);
      fe_values_trial_interior[this->extractor_H_imag].get_function_values(
        *this->present_solution, H_imag_values);

      // Effective electromagnetic properties at the quadrature points of the
      // cell. The temperature and the void fraction are only evaluated if the
      // properties of the material of the cell depend on them, and are set to
      // zero and one otherwise.
      std::vector<double> &temperature_values =
        field_values[field::temperature];
      temperature_values.resize(n_q_points);
      if (cell_material_needs_temperature)
        {
          fe_values_temperature->reinit(
            cell->as_dof_handler_iterator(*dof_handler_temperature));
          fe_values_temperature->get_function_values(*temperature_solution,
                                                     temperature_values);
        }
      else
        {
          std::ranges::fill(temperature_values, 0.);
        }

      std::vector<double> &void_fraction_values =
        field_values[field::void_fraction];
      void_fraction_values.resize(n_q_points);
      if (cell_material_needs_void_fraction)
        {
          fe_values_void_fraction->reinit(
            cell->as_dof_handler_iterator(*dof_handler_void_fraction));
          fe_values_void_fraction->get_function_values(*void_fraction_solution,
                                                       void_fraction_values);
        }
      else
        {
          std::ranges::fill(void_fraction_values, 1.);
        }

      compute_effective_electromagnetic_properties(
        physical_properties_manager,
        field_values,
        material_id,
        effective_electric_permittivities,
        effective_magnetic_permeabilities);

      for (unsigned int q = 0; q < n_q_points; ++q)
        {
          const double E_squared_amplitude =
            E_real_values[q].norm_square() + E_imag_values[q].norm_square();
          const double H_squared_amplitude =
            H_real_values[q].norm_square() + H_imag_values[q].norm_square();

          absorbed_powers[material_id] +=
            0.5 * omega *
            (effective_electric_permittivities[q].imag() * E_squared_amplitude +
             effective_magnetic_permeabilities[q].imag() *
               H_squared_amplitude) *
            fe_values_trial_interior.JxW(q);
        }

      if (!cell->at_boundary())
        continue;

      // Powers through the boundary faces of the cell
      const auto skeleton_cell =
        cell->as_dof_handler_iterator(*this->dof_handler_trial_skeleton);

      for (const auto face_no : cell->face_indices())
        {
          if (!cell->face(face_no)->at_boundary())
            continue;

          const types::boundary_id boundary_id =
            cell->face(face_no)->boundary_id();
          const bool robin_face =
            is_robin_boundary_type(boundary_conditions.type.at(boundary_id));

          fe_face_values_trial_skeleton.reinit(skeleton_cell, face_no);
          fe_face_values_trial_skeleton[this->extractor_E_real]
            .get_function_values(*this->present_solution_skeleton,
                                 E_hat_real_values);
          fe_face_values_trial_skeleton[this->extractor_E_imag]
            .get_function_values(*this->present_solution_skeleton,
                                 E_hat_imag_values);

          // On Robin faces, the magnetic trace is not an unknown and is
          // recovered from the Robin boundary condition, which requires the
          // material properties. On the other faces, it is the skeleton
          // solution.
          if (robin_face)
            {
              // Effective electromagnetic properties at the quadrature points
              // of the face, with the same treatment of the temperature and
              // void fraction as for the cell
              std::vector<double> &face_temperature_values =
                field_values[field::temperature];
              face_temperature_values.resize(n_face_q_points);
              if (cell_material_needs_temperature)
                {
                  fe_face_values_temperature->reinit(
                    cell->as_dof_handler_iterator(*dof_handler_temperature),
                    face_no);
                  fe_face_values_temperature->get_function_values(
                    *temperature_solution, face_temperature_values);
                }
              else
                {
                  std::ranges::fill(face_temperature_values, 0.);
                }

              std::vector<double> &face_void_fraction_values =
                field_values[field::void_fraction];
              face_void_fraction_values.resize(n_face_q_points);
              if (cell_material_needs_void_fraction)
                {
                  fe_face_values_void_fraction->reinit(
                    cell->as_dof_handler_iterator(*dof_handler_void_fraction),
                    face_no);
                  fe_face_values_void_fraction->get_function_values(
                    *void_fraction_solution, face_void_fraction_values);
                }
              else
                {
                  std::ranges::fill(face_void_fraction_values, 1.);
                }

              compute_effective_electromagnetic_properties(
                physical_properties_manager,
                field_values,
                material_id,
                face_effective_electric_permittivities,
                face_effective_magnetic_permeabilities);
            }
          else
            {
              fe_face_values_trial_skeleton[this->extractor_H_real]
                .get_function_values(*this->present_solution_skeleton,
                                     H_hat_real_values);
              fe_face_values_trial_skeleton[this->extractor_H_imag]
                .get_function_values(*this->present_solution_skeleton,
                                     H_hat_imag_values);
            }

          for (unsigned int q = 0; q < n_face_q_points; ++q)
            {
              const auto &normal =
                fe_face_values_trial_skeleton.normal_vector(q);
              const double JxW = fe_face_values_trial_skeleton.JxW(q);

              // Tangential trace of the electric field
              const Tensor<1, dim, std::complex<double>> E_hat =
                tangential_component(E_hat_real_values[q] +
                                       imag * E_hat_imag_values[q],
                                     normal);

              BoundaryPowerType densities;
              if (robin_face)
                {
                  // Robin boundary condition: n x H + Y E_T = g. Only the
                  // tangential component of the excitation g is kept, since
                  // n x H is tangential.
                  const auto [excitation, surface_admittance] =
                    compute_robin_boundary_data(
                      electromagnetic_parameters,
                      boundary_conditions,
                      this->waveguide_ports_relative_amplitudes,
                      boundary_id,
                      fe_face_values_trial_skeleton.quadrature_point(q),
                      normal,
                      face_effective_electric_permittivities[q],
                      face_effective_magnetic_permeabilities[q]);
                  densities = compute_robin_power_densities(
                    E_hat,
                    tangential_component(excitation, normal),
                    surface_admittance);
                }
              else
                {
                  // The power density entering the domain is the negative of
                  // the normal component of the Poynting vector
                  // 0.5 * Re(E x H*) at the face, since the normal points
                  // outward from the domain. Using
                  // (E x H*) . n = -E . (n x H*), it is 0.5 * Re(E . (n x H*)).
                  const Tensor<1, dim, std::complex<double>> n_cross_conj_H =
                    cross_product_3d(normal,
                                     H_hat_real_values[q] -
                                       imag * H_hat_imag_values[q]);
                  densities.net = 0.5 * std::real(E_hat * n_cross_conj_H);
                }

              // Integrate the power densities over the face to obtain the
              // powers through the boundary
              boundary_powers[boundary_id].net += densities.net * JxW;
              boundary_powers[boundary_id].incident += densities.incident * JxW;
              boundary_powers[boundary_id].outgoing += densities.outgoing * JxW;
              boundary_powers[boundary_id].cross += densities.cross * JxW;
            }
        }
    }

  // Conversion to physical units. After scaling, E = s E* (V/m) and
  // H = s / Z_0 H* (A/m), with s the electromagnetic scaling, and the surface
  // element is dA = L^2 dA*, with L the length unit of the mesh. Therefore,
  // P = (s L)^2 / Z_0 P* (W). By the Poynting theorem, the absorbed power
  // has the same conversion factor. Without scaling, the non-dimensional power
  // is reported.
  const bool solution_is_scaled =
    electromagnetic_parameters.electromagnetic_scaling_type !=
    Parameters::ElectromagneticScalingType::none;
  const double power_scaling =
    solution_is_scaled ? Utilities::fixed_power<2>(
                           this->electromagnetic_scaling *
                           this->simulation_parameters.dimensionality.length) /
                           void_impedance :
                         1.;

  // Each process has integrated over its locally owned cells, so the powers
  // are summed over the processes before being converted
  for (auto &[boundary_id, powers] : boundary_powers)
    {
      powers.net =
        power_scaling * Utilities::MPI::sum(powers.net, mpi_communicator);
      powers.incident =
        power_scaling * Utilities::MPI::sum(powers.incident, mpi_communicator);
      powers.outgoing =
        power_scaling * Utilities::MPI::sum(powers.outgoing, mpi_communicator);
      powers.cross =
        power_scaling * Utilities::MPI::sum(powers.cross, mpi_communicator);
    }
  Utilities::MPI::sum(absorbed_powers, mpi_communicator, absorbed_powers);
  for (double &power : absorbed_powers)
    power *= power_scaling;

  write_electromagnetic_power_table(boundary_powers, absorbed_powers);

  if (this->simulation_parameters.post_processing.verbosity ==
      Parameters::Verbosity::verbose)
    print_electromagnetic_power_summary(boundary_powers, absorbed_powers);
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::write_electromagnetic_power_table(
  const std::map<types::boundary_id, BoundaryPowerType> &boundary_powers,
  const std::vector<double>                             &absorbed_powers)
{
  const auto &boundary_conditions =
    this->simulation_parameters
      .boundary_conditions_time_harmonic_electromagnetics;
  const unsigned int precision = this->simulation_control->get_log_precision();

  if (this->simulation_control->is_steady())
    {
      this->electromagnetic_power_table.add_value(
        "cells", this->triangulation->n_global_active_cells());
    }
  else
    {
      this->electromagnetic_power_table.add_value(
        "time", this->simulation_control->get_current_time());
      this->electromagnetic_power_table.set_precision("time", precision);
    }

  // Name and value of the power columns of the table. The incident, outgoing
  // and cross powers are only defined on the Robin boundaries. On the other
  // boundaries, the net power is added. The net power through the PEC and PMC
  // boundaries must vanish and is kept as a sanity check.
  std::vector<std::pair<std::string, double>> power_columns;
  for (const auto &[boundary_id, type] : boundary_conditions.type)
    {
      const BoundaryPowerType &powers = boundary_powers.at(boundary_id);
      const std::string        id     = std::to_string(boundary_id);
      if (is_robin_boundary_type(type))
        {
          power_columns.emplace_back("incident_power_bc_" + id,
                                     powers.incident);
          power_columns.emplace_back("outgoing_power_bc_" + id,
                                     powers.outgoing);
          power_columns.emplace_back("cross_power_bc_" + id, powers.cross);
        }
      else
        {
          power_columns.emplace_back("net_power_bc_" + id, powers.net);
        }
    }
  for (unsigned int material_id = 0; material_id < absorbed_powers.size();
       ++material_id)
    power_columns.emplace_back("absorbed_power_material_" +
                                 std::to_string(material_id),
                               absorbed_powers[material_id]);

  for (const auto &[column, power] : power_columns)
    {
      this->electromagnetic_power_table.add_value(column, power);
      this->electromagnetic_power_table.set_scientific(column, true);
      this->electromagnetic_power_table.set_precision(column, precision);
    }

  if (Utilities::MPI::this_mpi_process(
        this->triangulation->get_mpi_communicator()) == 0)
    {
      const std::string filename =
        this->simulation_parameters.simulation_control.output_folder +
        this->simulation_parameters.post_processing
          .electromagnetic_power_output_name +
        ".dat";
      std::ofstream output(filename.c_str());
      this->electromagnetic_power_table.write_text(output);
    }
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::print_electromagnetic_power_summary(
  const std::map<types::boundary_id, BoundaryPowerType> &boundary_powers,
  const std::vector<double>                             &absorbed_powers) const
{
  const auto &boundary_conditions =
    this->simulation_parameters
      .boundary_conditions_time_harmonic_electromagnetics;
  const bool solution_is_scaled =
    this->simulation_parameters.multiphysics.time_harmonic_maxwell_parameters
      .electromagnetic_scaling_type !=
    Parameters::ElectromagneticScalingType::none;
  const unsigned int precision = this->simulation_control->get_log_precision();

  // Power balance. On the Robin boundaries with an incident power (the excited
  // boundaries), the outgoing power is the reflected power. On the other Robin
  // boundaries, it is the transmitted power. The power entering the domain,
  // i.e. the sum over the boundaries with a net inflow, is the reference power
  // when there is no incident power.
  double incident_power    = 0.;
  double reflected_power   = 0.;
  double transmitted_power = 0.;
  double cross_power       = 0.;
  double imposed_power     = 0.;
  double total_net_power   = 0.;
  double entering_power    = 0.;
  for (const auto &[boundary_id, type] : boundary_conditions.type)
    {
      const BoundaryPowerType &powers = boundary_powers.at(boundary_id);
      total_net_power += powers.net;
      entering_power += std::max(powers.net, 0.);
      if (is_robin_boundary_type(type))
        {
          incident_power += powers.incident;
          cross_power += powers.cross;
          if (powers.incident > 0.)
            reflected_power += powers.outgoing;
          else
            transmitted_power += powers.outgoing;
        }
      else
        {
          imposed_power += powers.net;
        }
    }
  double absorbed_power = 0.;
  for (const double power : absorbed_powers)
    absorbed_power += power;

  // Reference power of the percentages of the summary. It is the incident
  // power, i.e. the power injected by the excitation of the Robin boundaries
  // (e.g., a waveguide port). Without incident power, the excitation is imposed
  // by a non-Robin boundary condition (e.g., electric_field), so there is no
  // incident wave and the reference is the power entering the domain, i.e. the
  // sum of the net powers of the boundaries through which the power flows in.
  // If this power is also zero, the percentages are not defined and are
  // printed as "-". The name of the reference power is written in the summary.
  const bool   reference_is_incident = incident_power > 0.;
  const double reference_power =
    reference_is_incident ? incident_power : entering_power;
  const std::string reference_name =
    reference_is_incident ? "incident" : "entering";

  // The summary is written with fixed column widths. The powers are written in
  // scientific notation with the log precision. The percentages are written in
  // fixed notation with three decimals, which is enough for a power balance and
  // makes them insensitive to round-off errors. The percentages are not
  // defined, and "-" is written, if the reference power is not positive.
  const unsigned int     power_width          = precision + 10;
  constexpr unsigned int percentage_precision = 3;

  std::ostringstream summary;
  summary << "+------------------------------------------+\n"
          << "|  Electromagnetic power summary           |\n"
          << "+------------------------------------------+\n"
          << (solution_is_scaled ? "Powers in W" : "Non-dimensional powers")
          << ", positive net powers enter the domain.\n\n";

  // All the boundaries are listed, including the PEC and PMC boundaries, whose
  // net power must vanish, as a sanity check. The incident, outgoing and cross
  // powers are only defined on the Robin boundaries.
  summary << "Boundaries:\n"
          << std::left << std::setw(10) << "boundary" << std::setw(20) << "type"
          << std::right << std::setw(power_width) << "incident"
          << std::setw(power_width) << "outgoing" << std::setw(power_width)
          << "cross" << std::setw(power_width) << "net entering" << '\n';
  for (const auto &[boundary_id, type] : boundary_conditions.type)
    {
      const BoundaryPowerType &powers = boundary_powers.at(boundary_id);
      summary << std::left << std::setw(10) << boundary_id << std::setw(20)
              << enum_to_string(type) << std::right << std::scientific
              << std::setprecision(precision);
      if (is_robin_boundary_type(type))
        summary << std::setw(power_width) << powers.incident
                << std::setw(power_width) << powers.outgoing
                << std::setw(power_width) << powers.cross;
      else
        summary << std::setw(power_width) << "-" << std::setw(power_width)
                << "-" << std::setw(power_width) << "-";
      summary << std::setw(power_width) << powers.net << '\n';
    }

  summary << "\nMaterials:\n"
          << std::left << std::setw(10) << "material" << std::right
          << std::setw(power_width) << "absorbed" << std::setw(power_width)
          << "% of " + reference_name << '\n';
  for (unsigned int material_id = 0; material_id < absorbed_powers.size();
       ++material_id)
    {
      summary << std::left << std::setw(10) << material_id << std::right
              << std::scientific << std::setprecision(precision)
              << std::setw(power_width) << absorbed_powers[material_id];
      if (reference_power > 0.)
        summary << std::fixed << std::setprecision(percentage_precision)
                << std::setw(power_width)
                << 100. * absorbed_powers[material_id] / reference_power
                << " %";
      else
        summary << std::setw(power_width) << "-";
      summary << '\n';
    }

  // Label and value of the lines of the power balance
  const std::vector<std::pair<std::string, double>> balance_lines = {
    {"incident", incident_power},
    {"reflected (outgoing, excited Robin boundaries)", reflected_power},
    {"transmitted (outgoing, other Robin boundaries)", transmitted_power},
    {"cross power (lossy Robin boundaries)", cross_power},
    {"imposed (non-Robin boundaries)", imposed_power},
    {"absorbed", absorbed_power},
    {"imbalance", total_net_power - absorbed_power}};

  summary << "\nBalance (percentages of the " << reference_name << " power):\n";
  for (const auto &[label, power] : balance_lines)
    {
      summary << "  " << std::left << std::setw(48) << label << std::right
              << std::scientific << std::setprecision(precision)
              << std::setw(power_width) << power << "  ";
      if (reference_power > 0.)
        summary << std::fixed << std::setprecision(percentage_precision)
                << 100. * power / reference_power << " %";
      else
        summary << "-";
      summary << '\n';
    }
  summary << std::endl;

  this->pcout << summary.str();
}

template <int dim>
std::vector<OutputStruct<dim, GlobalVectorType>>
TimeHarmonicMaxwell<dim>::gather_output_hook()
{
  std::vector<OutputStruct<dim, GlobalVectorType>> solution_output_structs;

  // Interior output setup
  std::vector<std::string> solution_interior_names(dim, "E_real");
  for (int i = 0; i < dim; ++i)
    {
      solution_interior_names.emplace_back("E_imag");
    }
  for (int i = 0; i < dim; ++i)
    {
      solution_interior_names.emplace_back("H_real");
    }
  for (int i = 0; i < dim; ++i)
    {
      solution_interior_names.emplace_back("H_imag");
    }

  std::vector<DataComponentInterpretation::DataComponentInterpretation>
    solution_interior_data_component_interpretation(
      4 * dim, DataComponentInterpretation::component_is_part_of_vector);

  solution_output_structs.emplace_back(
    std::in_place_type<OutputStructSolution<dim, GlobalVectorType>>,
    *this->dof_handler_trial_interior,
    *this->present_solution,
    solution_interior_names,
    solution_interior_data_component_interpretation);

  // We also want to output the DPG estimator as a separate field for
  // visualization and postprocessing purposes when computed.
  if (needs_dpg_error_estimator)
    {
      solution_output_structs.emplace_back(
        std::in_place_type<OutputStructCellVector>,
        this->local_estimated_error_per_cell,
        std::string("dpg_error_norm"));
    }

  // Skeleton output setup
  // TODO:  it will need its own writer probably because we need to use
  // DataOutFaces object, add the skeleton output to all physics when required?

  return solution_output_structs;
}

template <int dim>
std::vector<double>
TimeHarmonicMaxwell<dim>::calculate_L2_error()
{
  auto mpi_communicator = this->triangulation->get_mpi_communicator();

  // Interior L2 error
  FEValues<dim> fe_values_trial_interior(*this->mapping,
                                         *this->fe_trial_interior,
                                         *this->cell_quadrature,
                                         update_values |
                                           update_quadrature_points |
                                           update_JxW_values);

  const unsigned int n_q_points = this->cell_quadrature->size();

  // The exact solution will be defined by the user but will need to be on all
  // possible fields of the ultraweak formulation so we need 4*dim components.
  std::vector<Vector<double>> exact_solution_values(n_q_points,
                                                    Vector<double>(4 * dim));
  auto                       &exact_solution_function =
    simulation_parameters.analytical_solution->electromagnetics;

  // When looping on each cell we will extract the different field
  // solution obtained numerically. The containers used to store the
  // interpolated solution at the quadrature points are declared below.
  std::vector<Tensor<1, dim>> local_E_values_real(n_q_points);
  std::vector<Tensor<1, dim>> local_E_values_imag(n_q_points);
  std::vector<Tensor<1, dim>> local_H_values_real(n_q_points);
  std::vector<Tensor<1, dim>> local_H_values_imag(n_q_points);

  // We create variables that will store all the integration results we are
  // interested in.
  double L2_error_E_real = 0;
  double L2_error_E_imag = 0;
  double L2_error_H_real = 0;
  double L2_error_H_imag = 0;

  for (const auto &cell : dof_handler_trial_interior->active_cell_iterators())
    {
      if (cell->is_locally_owned())
        {
          fe_values_trial_interior.reinit(cell);

          // Get the simulated solution at quadrature points
          fe_values_trial_interior[extractor_E_real].get_function_values(
            *present_solution, local_E_values_real);
          fe_values_trial_interior[extractor_E_imag].get_function_values(
            *present_solution, local_E_values_imag);
          fe_values_trial_interior[extractor_H_real].get_function_values(
            *present_solution, local_H_values_real);
          fe_values_trial_interior[extractor_H_imag].get_function_values(
            *present_solution, local_H_values_imag);

          // Get the exact solution at quadrature points
          exact_solution_function.vector_value_list(
            fe_values_trial_interior.get_quadrature_points(),
            exact_solution_values);

          // Loop on quadrature points to compute the L2 error contributions
          for (unsigned int q = 0; q < n_q_points; ++q)
            {
              const double JxW = fe_values_trial_interior.JxW(q);

              // Loop on dimensions to compute the squared error
              for (int d = 0; d < dim; ++d)
                {
                  // E real part
                  L2_error_E_real +=
                    Utilities::fixed_power<2>(local_E_values_real[q][d] -
                                              exact_solution_values[q][d]) *
                    JxW;

                  // E imag part
                  L2_error_E_imag += Utilities::fixed_power<2>(
                                       local_E_values_imag[q][d] -
                                       exact_solution_values[q][d + dim]) *
                                     JxW;

                  // H real part
                  L2_error_H_real += Utilities::fixed_power<2>(
                                       local_H_values_real[q][d] -
                                       exact_solution_values[q][d + 2 * dim]) *
                                     JxW;

                  // H imag part
                  L2_error_H_imag += Utilities::fixed_power<2>(
                                       local_H_values_imag[q][d] -
                                       exact_solution_values[q][d + 3 * dim]) *
                                     JxW;
                }
            }
        }
    }
  // Skeleton L2 error
  // TODO

  L2_error_E_real = Utilities::MPI::sum(L2_error_E_real, mpi_communicator);
  L2_error_E_imag = Utilities::MPI::sum(L2_error_E_imag, mpi_communicator);
  L2_error_H_real = Utilities::MPI::sum(L2_error_H_real, mpi_communicator);
  L2_error_H_imag = Utilities::MPI::sum(L2_error_H_imag, mpi_communicator);

  return {std::sqrt(L2_error_E_real),
          std::sqrt(L2_error_E_imag),
          std::sqrt(L2_error_H_real),
          std::sqrt(L2_error_H_imag)};
}


template <int dim>
void
TimeHarmonicMaxwell<dim>::finish_simulation()
{
  auto         mpi_communicator = this->triangulation->get_mpi_communicator();
  unsigned int this_mpi_process(
    Utilities::MPI::this_mpi_process(mpi_communicator));

  if (this_mpi_process == 0 &&
      simulation_parameters.analytical_solution->verbosity !=
        Parameters::Verbosity::quiet)
    {
      ConvergenceTable &error_table = this->error_table;

      error_table.omit_column_from_convergence_rate_evaluation("cells");

      error_table.evaluate_all_convergence_rates(
        ConvergenceTable::reduction_rate_log2);

      error_table.set_scientific("error_E_real", true);
      error_table.set_scientific("error_E_imag", true);
      error_table.set_scientific("error_H_real", true);
      error_table.set_scientific("error_H_imag", true);
      error_table.set_precision("error_E_real",
                                this->simulation_control->get_log_precision());
      error_table.set_precision("error_E_imag",
                                this->simulation_control->get_log_precision());
      error_table.set_precision("error_H_real",
                                this->simulation_control->get_log_precision());
      error_table.set_precision("error_H_imag",
                                this->simulation_control->get_log_precision());
      error_table.write_text(std::cout);
    }

  if (this->simulation_parameters.timer.type == Parameters::Timer::Type::end)
    {
      announce_string(this->pcout, "Time Harmonic Electromagnetics");
      this->pcout << std::defaultfloat;
      this->computing_timer.print_summary();
      this->pcout << std::scientific;
    }
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::update_material_properties_dependencies()
{
  if (needs_temperature)
    {
      this->temperature_last_solved_solution =
        this->multiphysics->get_solution(temperature_physics_id);
    }
  if (needs_void_fraction)
    {
      this->void_fraction_last_solved_solution =
        this->multiphysics->get_solution(PhysicsID::void_fraction);
    }
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::percolate_time_vectors()
{
  // No time-dependent vectors to percolate in time-harmonic Maxwell
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::modify_solution()
{
  // No modification of the solution is required at the moment
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::update_boundary_conditions()
{
  if (!this->simulation_parameters
         .boundary_conditions_time_harmonic_electromagnetics.time_dependent)
    return;

  AssertThrow(
    false,
    ExcMessage(
      "Time-dependent boundary conditions not yet implemented for TimeHarmonicMaxwell."));
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::postprocess(bool first_iteration)
{
  if (simulation_parameters.analytical_solution->calculate_error() == true &&
      !first_iteration)
    {
      std::vector<double> errors       = calculate_L2_error();
      double              E_real_error = errors[0];
      double              E_imag_error = errors[1];
      double              H_real_error = errors[2];
      double              H_imag_error = errors[3];

      this->error_table.add_value("cells",
                                  this->triangulation->n_global_active_cells());
      this->error_table.add_value("error_E_real", E_real_error);
      this->error_table.add_value("error_E_imag", E_imag_error);
      this->error_table.add_value("error_H_real", H_real_error);
      this->error_table.add_value("error_H_imag", H_imag_error);

      this->error_table.set_scientific("error_E_real", true);
      this->error_table.set_scientific("error_E_imag", true);
      this->error_table.set_scientific("error_H_real", true);
      this->error_table.set_scientific("error_H_imag", true);

      if (Utilities::MPI::this_mpi_process(
            triangulation->get_mpi_communicator()) == 0)
        {
          const std::string filename =
            simulation_parameters.simulation_control.output_folder +
            simulation_parameters.analytical_solution->get_filename() +
            "_time_harmonic_maxwell.dat";
          std::ofstream output(filename.c_str());
          this->error_table.write_text(output);
        }

      if (simulation_parameters.analytical_solution->verbosity !=
          Parameters::Verbosity::quiet)
        {
          this->pcout << "L2 error E real: " << E_real_error << std::endl;
          this->pcout << "L2 error E imag: " << E_imag_error << std::endl;
          this->pcout << "L2 error H real: " << H_real_error << std::endl;
          this->pcout << "L2 error H imag: " << H_imag_error << std::endl;
        }
    }
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::output_per_iteration_timer()
{
  announce_string(this->pcout, "Time Harmonic Electromagnetics");
  this->pcout << std::defaultfloat;
  this->computing_timer.print_summary();
  this->pcout << std::scientific;
  this->computing_timer.reset();
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::pre_mesh_adaptation()
{
  this->solution_transfer->prepare_for_coarsening_and_refinement(
    *this->present_solution);
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::post_mesh_adaptation()
{
  auto mpi_communicator = this->triangulation->get_mpi_communicator();

  // Set up the vectors for the transfer
  GlobalVectorType tmp(this->locally_owned_dofs_trial_interior,
                       mpi_communicator);

  // Interpolate the solution at time and previous time
  this->solution_transfer->interpolate(tmp);

  // Distribute constraints does not need to be call for the DPG method transfer
  // as they live on the skeleton only, but we transfer the interior solution
  // only for multiphysics purposes.

  // Fix on the new mesh
  *this->present_solution = tmp;
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::write_checkpoint(
  const std::string &checkpoint_slot_label)
{
  auto mpi_communicator = this->triangulation->get_mpi_communicator();

  // Checkpoint interior
  std::vector<const GlobalVectorType *> sol_set_transfer;
  solution_transfer = std::make_shared<SolutionTransfer<dim, GlobalVectorType>>(
    *dof_handler_trial_interior);

  sol_set_transfer.emplace_back(&(*present_solution));

  solution_transfer->prepare_for_serialization(sol_set_transfer);

  // When temperature-dependent electromagnetic properties are used by the
  // simulation, we need to checkpoint the last temperature solution vector
  if (needs_temperature)
    {
      std::vector<const GlobalVectorType *> temperature_sol_set_transfer;

      temperature_last_solved_solution_transfer =
        std::make_shared<SolutionTransfer<dim, GlobalVectorType>>(
          this->multiphysics->get_dof_handler(temperature_physics_id));

      temperature_sol_set_transfer.emplace_back(
        &temperature_last_solved_solution);

      temperature_last_solved_solution_transfer->prepare_for_serialization(
        temperature_sol_set_transfer);
    }

  // When void fraction-dependent electromagnetic properties are used by the
  // simulation, we need to checkpoint the last void fraction solution vector.
  // It is read back after the temperature, in the same order.
  if (needs_void_fraction)
    {
      std::vector<const GlobalVectorType *> void_fraction_sol_set_transfer;

      void_fraction_last_solved_solution_transfer =
        std::make_shared<SolutionTransfer<dim, GlobalVectorType>>(
          this->multiphysics->get_dof_handler(PhysicsID::void_fraction));

      void_fraction_sol_set_transfer.emplace_back(
        &void_fraction_last_solved_solution);

      void_fraction_last_solved_solution_transfer->prepare_for_serialization(
        void_fraction_sol_set_transfer);
    }

  // Serialize all post-processing tables that are currently used with the
  // TimeHarmonicMaxwell solver
  const std::vector<OutputStructTableHandler> &table_output_structs =
    this->gather_tables();
  serialize_tables_vector(table_output_structs,
                          checkpoint_slot_label,
                          mpi_communicator);
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::read_checkpoint(
  const std::string &checkpoint_slot_label)
{
  auto mpi_communicator = triangulation->get_mpi_communicator();
  this->pcout << "Reading time-harmonic Maxwell checkpoint" << std::endl;

  // Time-harmonic Maxwell solution interior
  std::vector<GlobalVectorType *> input_vectors(1);
  GlobalVectorType distributed_system(locally_owned_dofs_trial_interior,
                                      mpi_communicator);
  input_vectors[0] = &distributed_system;

  solution_transfer = std::make_shared<SolutionTransfer<dim, GlobalVectorType>>(
    *dof_handler_trial_interior);
  solution_transfer->deserialize(input_vectors);

  *present_solution = distributed_system;

  // Temperature solution
  if (needs_temperature)
    {
      const auto &temperature_dof_handler =
        this->multiphysics->get_dof_handler(temperature_physics_id);

      const IndexSet locally_relevant_temperature_dofs =
        DoFTools::extract_locally_relevant_dofs(temperature_dof_handler);
      temperature_last_solved_solution.reinit(
        temperature_dof_handler.locally_owned_dofs(),
        locally_relevant_temperature_dofs,
        mpi_communicator);

      GlobalVectorType distributed_temperature_last_solved(
        temperature_dof_handler.locally_owned_dofs(), mpi_communicator);

      temperature_last_solved_solution_transfer =
        std::make_shared<SolutionTransfer<dim, GlobalVectorType>>(
          temperature_dof_handler);

      std::vector<GlobalVectorType *> temperature_input_vectors(1);

      temperature_input_vectors[0] = &distributed_temperature_last_solved;

      temperature_last_solved_solution_transfer->deserialize(
        temperature_input_vectors);

      temperature_last_solved_solution = distributed_temperature_last_solved;
    }

  // Void fraction solution
  if (needs_void_fraction)
    {
      const auto &void_fraction_dof_handler =
        this->multiphysics->get_dof_handler(PhysicsID::void_fraction);

      const IndexSet locally_relevant_void_fraction_dofs =
        DoFTools::extract_locally_relevant_dofs(void_fraction_dof_handler);
      void_fraction_last_solved_solution.reinit(
        void_fraction_dof_handler.locally_owned_dofs(),
        locally_relevant_void_fraction_dofs,
        mpi_communicator);

      GlobalVectorType distributed_void_fraction_last_solved(
        void_fraction_dof_handler.locally_owned_dofs(), mpi_communicator);

      void_fraction_last_solved_solution_transfer =
        std::make_shared<SolutionTransfer<dim, GlobalVectorType>>(
          void_fraction_dof_handler);

      std::vector<GlobalVectorType *> void_fraction_input_vectors(1);

      void_fraction_input_vectors[0] = &distributed_void_fraction_last_solved;

      void_fraction_last_solved_solution_transfer->deserialize(
        void_fraction_input_vectors);

      void_fraction_last_solved_solution =
        distributed_void_fraction_last_solved;
    }

  // Deserialize all post-processing tables that are currently used with the
  // TimeHarmonicMaxwell solver
  std::vector<OutputStructTableHandler> table_output_structs =
    this->gather_tables();
  deserialize_tables_vector(table_output_structs,
                            checkpoint_slot_label,
                            mpi_communicator);
}

template <int dim>
std::vector<OutputStructTableHandler>
TimeHarmonicMaxwell<dim>::gather_tables()
{
  std::vector<OutputStructTableHandler> table_output_structs;

  std::string prefix =
    this->simulation_parameters.simulation_control.output_folder;

  if (this->simulation_parameters.analytical_solution->calculate_error())
    table_output_structs.emplace_back(
      this->error_table,
      prefix + this->simulation_parameters.analytical_solution->get_filename() +
        "_THM");

  if (this->simulation_parameters.post_processing
        .calculate_electromagnetic_power)
    table_output_structs.emplace_back(
      this->electromagnetic_power_table,
      prefix + this->simulation_parameters.post_processing
                 .electromagnetic_power_output_name);

  return table_output_structs;
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::compute_error_estimate(
  const std::pair<const Variable, Parameters::MultipleAdaptationParameters>
                        &ivar,
  dealii::Vector<float> &estimated_error_per_cell)
{
  if (ivar.first == Variable::electric_field)
    {
      AssertThrow(
        ivar.second.error_estimator ==
          Parameters::MultipleAdaptationParameters::ErrorEstimator::kelly,
        ExcMessage(
          "Only the Kelly error estimator is currently implemented for the "
          "<electric field> field."));

      ComponentMask electric_field_mask =
        this->fe_trial_interior->component_mask(extractor_E_real) |
        this->fe_trial_interior->component_mask(extractor_E_imag);
      compute_kelly(estimated_error_per_cell, electric_field_mask);
    }
  else if (ivar.first == Variable::magnetic_field)
    {
      AssertThrow(
        ivar.second.error_estimator ==
          Parameters::MultipleAdaptationParameters::ErrorEstimator::kelly,
        ExcMessage(
          "Only the Kelly error estimator is currently implemented for the "
          "<magnetic field> field."));

      ComponentMask magnetic_field_mask =
        this->fe_trial_interior->component_mask(extractor_H_real) |
        this->fe_trial_interior->component_mask(extractor_H_imag);
      compute_kelly(estimated_error_per_cell, magnetic_field_mask);
    }
  else if (ivar.first == Variable::electromagnetic_fields)
    {
      if (ivar.second.error_estimator ==
          Parameters::MultipleAdaptationParameters::ErrorEstimator::kelly)
        {
          ComponentMask electromagnetics_mask =
            this->fe_trial_interior->component_mask(extractor_E_real) |
            this->fe_trial_interior->component_mask(extractor_E_imag) |
            this->fe_trial_interior->component_mask(extractor_H_real) |
            this->fe_trial_interior->component_mask(extractor_H_imag);
          compute_kelly(estimated_error_per_cell, electromagnetics_mask);
        }

      else if (ivar.second.error_estimator ==
               Parameters::MultipleAdaptationParameters::ErrorEstimator::dpg)
        {
          compute_dpg_error(estimated_error_per_cell);
        }
      else
        {
          AssertThrow(
            false,
            ExcMessage(
              "Unknown error estimator type for variable <electromagnetic fields>."));
        }
    }
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::compute_kelly(
  dealii::Vector<float> &estimated_error_per_cell,
  const ComponentMask   &component_mask)
{
  KellyErrorEstimator<dim>::estimate(
    *this->mapping,
    *this->dof_handler_trial_interior,
    *this->face_quadrature,
    typename std::map<types::boundary_id, const Function<dim, double> *>(),
    *this->present_solution,
    estimated_error_per_cell,
    component_mask);
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::compute_dpg_error(
  dealii::Vector<float> &estimated_error_per_cell)
{
  // For efficiency, the DPG error estimator is computed in the same loop as the
  // reconstruction of the interior solution, so we do not implement it here as
  // a separate loop. If it is activated, the estimated error per cell is
  // computed and stored in the member variable `local_estimated_error_per_cell`
  // during the reconstruction and then used for marking the cells for
  // refinement here.
  auto mpi_communicator = this->triangulation->get_mpi_communicator();

  // Here we add a flag to be sure if the local_estimated_error_per_cell has
  // been computed before calling this function. If not, all entry of the
  // local_estimated_error_per_cell vector will still be 0.
  bool dpg_error_computed = false;

  for (const auto &cell :
       this->dof_handler_trial_interior->active_cell_iterators())
    {
      if (cell->is_locally_owned())
        {
          if (this->local_estimated_error_per_cell[cell->active_cell_index()] !=
              0)
            dpg_error_computed = true;

          const unsigned int cell_index = cell->active_cell_index();
          estimated_error_per_cell[cell_index] =
            this->local_estimated_error_per_cell[cell_index];
        }
    }

  // Reduce the flag across all MPI ranks so that processes that don't own
  // any cells don't falsely triggers the assertion.
  const bool is_global_dpg_error_computed =
    Utilities::MPI::max(static_cast<unsigned int>(dpg_error_computed),
                        mpi_communicator) != 0;

  AssertThrow(
    is_global_dpg_error_computed,
    ExcMessage(
      "The DPG error estimator has not been computed before calling compute_dpg_error. Please make sure that the system assembly has been performed and the local_estimated_error_per_cell vector has been filled with the DPG error estimates for each cell before calling this function."));
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::setup_dofs()
{
  verify_consistency_of_boundary_conditions();

  auto mpi_communicator = triangulation->get_mpi_communicator();

  // Setup each dof handlers. Only the skeleton dofs, which form the global
  // system, are renumbered. The interior dofs only couple within a cell and
  // the test dofs are only used locally on each cell, so renumbering them
  // brings nothing.
  this->dof_handler_trial_interior->distribute_dofs(*this->fe_trial_interior);
  this->dof_handler_trial_skeleton->distribute_dofs(*this->fe_trial_skeleton);
  DoFRenumbering::Cuthill_McKee(*this->dof_handler_trial_skeleton);
  this->dof_handler_test->distribute_dofs(*this->fe_test);

  // Get the locally owned dofs
  this->locally_owned_dofs_trial_interior =
    this->dof_handler_trial_interior->locally_owned_dofs();
  this->locally_owned_dofs_trial_skeleton =
    this->dof_handler_trial_skeleton->locally_owned_dofs();

  // Get the locally relevant dofs
  this->locally_relevant_dofs_trial_interior =
    DoFTools::extract_locally_relevant_dofs(*this->dof_handler_trial_interior);
  this->locally_relevant_dofs_trial_skeleton =
    DoFTools::extract_locally_relevant_dofs(*this->dof_handler_trial_skeleton);

  // Initialize the solution vectors
  this->present_solution->reinit(this->locally_owned_dofs_trial_interior,
                                 this->locally_relevant_dofs_trial_interior,
                                 mpi_communicator);
  this->present_solution_skeleton->reinit(
    this->locally_owned_dofs_trial_skeleton,
    this->locally_relevant_dofs_trial_skeleton,
    mpi_communicator);

  // We reinitialize the local estimated error per cell vector to store the
  // DPG error estimator for each cell if necessary.
  if (needs_dpg_error_estimator)
    {
      this->local_estimated_error_per_cell.reinit(
        triangulation->n_active_cells());
    }
  // We reinitialize the system rhs with the skeleton dofs because we have
  // performed a static condensation of the interior dofs using the Schur
  // complement.
  this->system_rhs.reinit(this->locally_owned_dofs_trial_skeleton,
                          mpi_communicator);

  // We reinitialize the initial guess vector
  this->initial_guess_iterative_solver.reinit(
    this->locally_owned_dofs_trial_skeleton, mpi_communicator);

  // Define constraints
  define_constraints();

  // Sparse matrices initialization
  // In DPG, the sparse matrix and the dynamic sparsity pattern are very
  // expensive so we recast the dynamic sparsity pattern to a
  // sparsity pattern before initializing the system matrix to save memory
  // because the dynamic sparsity pattern is more expensive in terms of
  // memory consumption than the static sparsity pattern.
  TrilinosWrappers::SparsityPattern
    sparsity_pattern; // This needs to be defined outside the following block
                      // because it is used in extra_verbose to report the
                      // memory consumption of the sparsity pattern.

  {
    DynamicSparsityPattern dsp(this->locally_relevant_dofs_trial_skeleton);
    DoFTools::make_sparsity_pattern(*this->dof_handler_trial_skeleton,
                                    dsp,
                                    this->nonzero_constraints,
                                    /*keep_constrained_dofs = */ false);
    SparsityTools::distribute_sparsity_pattern(
      dsp,
      this->locally_owned_dofs_trial_skeleton,
      mpi_communicator,
      this->locally_relevant_dofs_trial_skeleton);

    sparsity_pattern.reinit(this->locally_owned_dofs_trial_skeleton,
                            this->locally_owned_dofs_trial_skeleton,
                            dsp,
                            mpi_communicator);
    sparsity_pattern.compress();
  }

  this->system_matrix.reinit(sparsity_pattern);

  if (this->simulation_parameters.linear_solver.at(PhysicsID::electromagnetics)
        .verbosity == Parameters::Verbosity::extra_verbose)
    {
      print_THM_setup_memory(sparsity_pattern);
    }
  this->pcout << "  DPG system for Time-Harmonic Maxwell Equations:"
              << std::endl;
  this->pcout
    << "   Number of skeleton degrees of freedom for Time-Harmonic Maxwell: "
    << this->dof_handler_trial_skeleton->n_dofs() << std::endl;
  this->pcout
    << "   Number of interior degrees of freedom for Time-Harmonic Maxwell: "
    << this->dof_handler_trial_interior->n_dofs() << std::endl;

  // Update the multiphysics interface with the TimeHarmonicMaxwell dof_handler,
  // mapping, and solution. Note that we provide the interior dof_handler and
  // interior solution as it is the one useful for the other physics (we do not
  // provide the skeleton dof_handler and skeleton solution).
  multiphysics->set_dof_handler(PhysicsID::electromagnetics,
                                this->dof_handler_trial_interior);
  multiphysics->set_mapping(PhysicsID::electromagnetics, this->mapping);
  multiphysics->set_solution(PhysicsID::electromagnetics,
                             this->present_solution);
}


template <int dim>
void
TimeHarmonicMaxwell<dim>::set_initial_conditions()
{
  // This tmp vector is used instead of the newton update vector as they don't
  // exist for this solver.
  GlobalVectorType tmp(this->locally_owned_dofs_trial_interior,
                       this->triangulation->get_mpi_communicator());

  VectorTools::interpolate(
    *this->mapping,
    *this->dof_handler_trial_interior,
    simulation_parameters.initial_condition->electromagnetics,
    tmp,
    fe_trial_interior->component_mask(extractor_E_real));

  VectorTools::interpolate(
    *this->mapping,
    *this->dof_handler_trial_interior,
    simulation_parameters.initial_condition->electromagnetics,
    tmp,
    fe_trial_interior->component_mask(extractor_E_imag));

  VectorTools::interpolate(
    *this->mapping,
    *this->dof_handler_trial_interior,
    simulation_parameters.initial_condition->electromagnetics,
    tmp,
    fe_trial_interior->component_mask(extractor_H_real));

  VectorTools::interpolate(
    *this->mapping,
    *this->dof_handler_trial_interior,
    simulation_parameters.initial_condition->electromagnetics,
    tmp,
    fe_trial_interior->component_mask(extractor_H_imag));

  // Note that we don't apply the constraints as the initial condition only
  // gives values on the interior dofs and not on the skeleton dofs.

  // No percolation of time vectors is needed as this is always a steady-state
  // solver.

  *this->present_solution = tmp;
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::setup_preconditioner()
{
  preconditioner = std::make_shared<TrilinosWrappers::PreconditionIdentity>();
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::define_constraints()
{
  // Clear previous constraints
  this->nonzero_constraints.clear();
  this->nonzero_constraints.reinit(this->locally_owned_dofs_trial_skeleton,
                                   this->locally_relevant_dofs_trial_skeleton);

  DoFTools::make_hanging_node_constraints(*this->dof_handler_trial_skeleton,
                                          this->nonzero_constraints);

  // Loop over all defined boundary conditions
  for (const auto &[id, type] :
       this->simulation_parameters
         .boundary_conditions_time_harmonic_electromagnetics.type)
    {
      if (type == BoundaryConditions::TimeHarmonicMaxwellBoundaryType::pec)
        {
          // Perfect electric conductor (PEC) boundary condition
          // Real
          VectorTools::project_boundary_values_curl_conforming_l2(
            *this->dof_handler_trial_skeleton,
            0,
            Functions::ZeroFunction<dim>(4 * dim),
            id,
            this->nonzero_constraints);

          // Imaginary
          VectorTools::project_boundary_values_curl_conforming_l2(
            *this->dof_handler_trial_skeleton,
            dim,
            Functions::ZeroFunction<dim>(4 * dim),
            id,
            this->nonzero_constraints);
        }
      if (type == BoundaryConditions::TimeHarmonicMaxwellBoundaryType::pmc)
        {
          // Perfect magnetic conductor (PMC) boundary condition
          // Real
          VectorTools::project_boundary_values_curl_conforming_l2(
            *this->dof_handler_trial_skeleton,
            2 * dim,
            Functions::ZeroFunction<dim>(4 * dim),
            id,
            this->nonzero_constraints);

          // Imaginary
          VectorTools::project_boundary_values_curl_conforming_l2(
            *this->dof_handler_trial_skeleton,
            3 * dim,
            Functions::ZeroFunction<dim>(4 * dim),
            id,
            this->nonzero_constraints);
        }
      if (type ==
          BoundaryConditions::TimeHarmonicMaxwellBoundaryType::electric_field)
        {
          // Imposed electric field boundary condition

          // Real
          VectorTools::project_boundary_values_curl_conforming_l2(
            *this->dof_handler_trial_skeleton,
            0,
            TimeHarmonicMaxwellElectricFieldDefined<dim>(
              &this->simulation_parameters
                 .boundary_conditions_time_harmonic_electromagnetics
                 .imposed_electromagnetic_fields.at(id)
                 ->e_x_real,
              &this->simulation_parameters
                 .boundary_conditions_time_harmonic_electromagnetics
                 .imposed_electromagnetic_fields.at(id)
                 ->e_y_real,
              &this->simulation_parameters
                 .boundary_conditions_time_harmonic_electromagnetics
                 .imposed_electromagnetic_fields.at(id)
                 ->e_z_real,
              &this->simulation_parameters
                 .boundary_conditions_time_harmonic_electromagnetics
                 .imposed_electromagnetic_fields.at(id)
                 ->e_x_imag,
              &this->simulation_parameters
                 .boundary_conditions_time_harmonic_electromagnetics
                 .imposed_electromagnetic_fields.at(id)
                 ->e_y_imag,
              &this->simulation_parameters
                 .boundary_conditions_time_harmonic_electromagnetics
                 .imposed_electromagnetic_fields.at(id)
                 ->e_z_imag),
            id,
            this->nonzero_constraints);

          // Imaginary
          VectorTools::project_boundary_values_curl_conforming_l2(
            *this->dof_handler_trial_skeleton,
            dim,
            TimeHarmonicMaxwellElectricFieldDefined<dim>(
              &this->simulation_parameters
                 .boundary_conditions_time_harmonic_electromagnetics
                 .imposed_electromagnetic_fields.at(id)
                 ->e_x_real,
              &this->simulation_parameters
                 .boundary_conditions_time_harmonic_electromagnetics
                 .imposed_electromagnetic_fields.at(id)
                 ->e_y_real,
              &this->simulation_parameters
                 .boundary_conditions_time_harmonic_electromagnetics
                 .imposed_electromagnetic_fields.at(id)
                 ->e_z_real,
              &this->simulation_parameters
                 .boundary_conditions_time_harmonic_electromagnetics
                 .imposed_electromagnetic_fields.at(id)
                 ->e_x_imag,
              &this->simulation_parameters
                 .boundary_conditions_time_harmonic_electromagnetics
                 .imposed_electromagnetic_fields.at(id)
                 ->e_y_imag,
              &this->simulation_parameters
                 .boundary_conditions_time_harmonic_electromagnetics
                 .imposed_electromagnetic_fields.at(id)
                 ->e_z_imag),
            id,
            this->nonzero_constraints);
        }

      if (type ==
          BoundaryConditions::TimeHarmonicMaxwellBoundaryType::magnetic_field)
        {
          // Imposed magnetic field boundary condition

          // Real
          VectorTools::project_boundary_values_curl_conforming_l2(
            *this->dof_handler_trial_skeleton,
            2 * dim,
            TimeHarmonicMaxwellMagneticFieldDefined<dim>(
              &this->simulation_parameters
                 .boundary_conditions_time_harmonic_electromagnetics
                 .imposed_electromagnetic_fields.at(id)
                 ->h_x_real,
              &this->simulation_parameters
                 .boundary_conditions_time_harmonic_electromagnetics
                 .imposed_electromagnetic_fields.at(id)
                 ->h_y_real,
              &this->simulation_parameters
                 .boundary_conditions_time_harmonic_electromagnetics
                 .imposed_electromagnetic_fields.at(id)
                 ->h_z_real,
              &this->simulation_parameters
                 .boundary_conditions_time_harmonic_electromagnetics
                 .imposed_electromagnetic_fields.at(id)
                 ->h_x_imag,
              &this->simulation_parameters
                 .boundary_conditions_time_harmonic_electromagnetics
                 .imposed_electromagnetic_fields.at(id)
                 ->h_y_imag,
              &this->simulation_parameters
                 .boundary_conditions_time_harmonic_electromagnetics
                 .imposed_electromagnetic_fields.at(id)
                 ->h_z_imag),
            id,
            this->nonzero_constraints);

          // Imaginary
          VectorTools::project_boundary_values_curl_conforming_l2(
            *this->dof_handler_trial_skeleton,
            3 * dim,
            TimeHarmonicMaxwellMagneticFieldDefined<dim>(
              &this->simulation_parameters
                 .boundary_conditions_time_harmonic_electromagnetics
                 .imposed_electromagnetic_fields.at(id)
                 ->h_x_real,
              &this->simulation_parameters
                 .boundary_conditions_time_harmonic_electromagnetics
                 .imposed_electromagnetic_fields.at(id)
                 ->h_y_real,
              &this->simulation_parameters
                 .boundary_conditions_time_harmonic_electromagnetics
                 .imposed_electromagnetic_fields.at(id)
                 ->h_z_real,
              &this->simulation_parameters
                 .boundary_conditions_time_harmonic_electromagnetics
                 .imposed_electromagnetic_fields.at(id)
                 ->h_x_imag,
              &this->simulation_parameters
                 .boundary_conditions_time_harmonic_electromagnetics
                 .imposed_electromagnetic_fields.at(id)
                 ->h_y_imag,
              &this->simulation_parameters
                 .boundary_conditions_time_harmonic_electromagnetics
                 .imposed_electromagnetic_fields.at(id)
                 ->h_z_imag),
            id,
            this->nonzero_constraints);
        }
    }

  // The DPG method requires the use of skeleton elements and shape functions.
  // Because we want to use high-order Nedelec elements for the face, but dealii
  // does not support a FE_FaceNedelec, we hack our way around this by using
  // full cell elements, but freezing the interior dofs using the function
  // constrain_dof_to_zero. To do so, we create a container for all dof indices
  // and a container for the face dof indices and we loop on all the faces of
  // each cell to find which dofs are on the face and flag them. The remaining
  // dofs are then constrained to zero.
  //
  // On the faces where a Robin boundary condition is applied, the magnetic
  // trace is replaced by the Robin boundary condition and is therefore not
  // tested. A magnetic trace dof that lies only on Robin faces is seen by no
  // test function, so it would form a nullspace of the condensed system. This
  // is the case of the dofs attached to the interior of a Robin face, and of
  // the dofs on an edge shared only by Robin faces (e.g. an edge of the domain
  // between two Robin boundaries). We constrain these dofs to zero as well to
  // remove them from the matrix. The magnetic dofs that also lie on a face
  // where the magnetic trace is tested (an interior face or a non-Robin
  // boundary face) are kept.

  const FiniteElement<dim>            &fe_skeleton = *this->fe_trial_skeleton;
  std::vector<types::global_dof_index> cell_dof_indices(
    fe_skeleton.n_dofs_per_cell());
  std::vector<types::global_dof_index> face_dof_indices(
    fe_skeleton.n_dofs_per_face());
  std::vector<bool> is_dof_on_face(fe_skeleton.n_dofs_per_cell(), false);

  // Type of the boundary condition of each boundary id, used to find the Robin
  // faces
  const auto &boundary_types =
    this->simulation_parameters
      .boundary_conditions_time_harmonic_electromagnetics.type;

  // Count, for each skeleton dof, the faces containing it where the magnetic
  // trace is tested (the non-Robin faces). The faces containing a dof can
  // belong to cells owned by different processes, so the faces of the locally
  // owned cells are counted on each process and the counts are summed over
  // the processes. All the dofs of these faces are counted, but the counts are
  // only used for the magnetic dofs.
  LinearAlgebra::distributed::Vector<double> n_tested_faces(
    this->locally_owned_dofs_trial_skeleton,
    this->locally_relevant_dofs_trial_skeleton,
    this->triangulation->get_mpi_communicator());
  for (const auto &cell :
       this->dof_handler_trial_skeleton->active_cell_iterators())
    {
      if (!cell->is_locally_owned())
        continue;

      for (const auto &face : cell->face_iterators())
        {
          if (face->at_boundary() &&
              is_robin_boundary_type(boundary_types.at(face->boundary_id())))
            continue;

          face->get_dof_indices(face_dof_indices);
          for (const auto &face_dof : face_dof_indices)
            n_tested_faces[face_dof] += 1.;
        }
    }
  n_tested_faces.compress(VectorOperation::add);
  n_tested_faces.update_ghost_values();

  // Loop on all skeleton dofs and set the interior constraints to zero
  for (const auto &cell :
       this->dof_handler_trial_skeleton->active_cell_iterators())
    {
      if (cell->is_locally_owned())
        {
          // Get all dof indices on the cell
          cell->get_dof_indices(cell_dof_indices);

          // Loop on all the faces of the cell
          for (const auto &face : cell->face_iterators())
            {
              face->get_dof_indices(face_dof_indices);

              const bool robin_face =
                face->at_boundary() &&
                is_robin_boundary_type(boundary_types.at(face->boundary_id()));

              // Loop on all dofs on the face
              for (const auto &face_dof : face_dof_indices)
                {
                  // Find the first iterator in the cell dof indices that
                  // matches the face dof (find where the face dof is in the
                  // cell dof indices)
                  const auto it = std::ranges::find(cell_dof_indices, face_dof);

                  // If the dof is on the face (find returns the second
                  // iterator if no match is found), set the corresponding
                  // flag to true
                  if (it != cell_dof_indices.end())
                    {
                      const unsigned int local_dof_index =
                        std::distance(cell_dof_indices.begin(), it);
                      is_dof_on_face[local_dof_index] = true;

                      if (!robin_face)
                        continue;

                      // Remember that the convention for the FE system we
                      // are using is [E_real, E_imag, H_real, H_imag]. The
                      // block index is used since the Nedelec shape
                      // functions are not primitive.
                      const bool is_magnetic_dof =
                        fe_skeleton.system_to_block_index(local_dof_index)
                          .first >= 2;

                      if (is_magnetic_dof && n_tested_faces[face_dof] == 0. &&
                          !this->nonzero_constraints.is_constrained(face_dof))
                        this->nonzero_constraints.constrain_dof_to_zero(
                          face_dof);
                    }
                }
            }

          // Loop on all dofs on the cell and constrain the interior ones to
          // zero
          for (unsigned int index = 0; index < cell_dof_indices.size(); ++index)
            {
              // If the dof is not on a face, then it is an interior dof
              if (!is_dof_on_face[index])
                {
                  this->nonzero_constraints.constrain_dof_to_zero(
                    cell_dof_indices[index]);
                }
            }
        }
    }
  this->nonzero_constraints.make_consistent_in_parallel(
    this->locally_owned_dofs_trial_skeleton,
    this->locally_relevant_dofs_trial_skeleton,
    this->triangulation->get_mpi_communicator());
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::solve_linear_system()
{
  TimerOutput::Scope t(this->computing_timer, "Solve linear system");

  AssertThrow(
    simulation_parameters.linear_solver.at(PhysicsID::electromagnetics)
        .preconditioner == Parameters::LinearSolver::PreconditionerType::none,
    ExcMessage(
      "The time harmonic electromagnetism physics does not support a preconditioner. Please set: subsection linear solver -> subsection electromagnetics -> set preconditioner = none."));

  // Define the linear solver tolerance
  const double absolute_residual =
    simulation_parameters.linear_solver.at(PhysicsID::electromagnetics)
      .minimum_residual;
  const double relative_residual =
    simulation_parameters.linear_solver.at(PhysicsID::electromagnetics)
      .relative_residual;

  const double rescale_metric    = this->get_residual_rescale_metric();
  const double rescaled_residual = this->system_rhs.l2_norm() / rescale_metric;
  const double linear_solver_tolerance =
    std::max(relative_residual * rescaled_residual, absolute_residual);

  if (this->simulation_parameters.linear_solver.at(PhysicsID::electromagnetics)
        .verbosity != Parameters::Verbosity::quiet)
    {
      this->pcout << "  -Tolerance of iterative solver is : "
                  << linear_solver_tolerance << std::endl;
    }

  // Set up the solver control
  SolverControl solver_control(this->dof_handler_trial_skeleton->n_dofs(),
                               linear_solver_tolerance);

  // Solve
  TrilinosWrappers::SolverCG solver(solver_control);

  solver.solve(this->system_matrix,
               this->initial_guess_iterative_solver,
               this->system_rhs,
               *this->preconditioner);

  if (simulation_parameters.linear_solver.at(PhysicsID::electromagnetics)
        .verbosity != Parameters::Verbosity::quiet)
    {
      this->pcout << "  -CG iterative solver took : "
                  << solver_control.last_step()
                  << " steps to reach a residual norm of "
                  << solver_control.last_value() / rescale_metric << std::endl;
    }

  // Update the solution vector for the skeleton. We keep the solution in the
  // initial_guess_iterative_solver vector as it is used for the next iteration
  // of the solver and the present_solution_skeleton vector is used for
  // everything else (output, multiphysics coupling, etc.). The major difference
  // is that the present_solution_skeleton vector may be renormalized which
  // would break the iterative solver if it was used for the next iteration.
  nonzero_constraints.distribute(this->initial_guess_iterative_solver);
  *this->present_solution_skeleton = this->initial_guess_iterative_solver;

  // Reconstruct the interior solution from the skeleton solution
  reconstruct_interior_solution();

  // The power balance is computed from the non-dimensional solution, before
  // it is scaled, since the excitation of the Robin boundary conditions is
  // non-dimensional.
  if (this->simulation_parameters.post_processing
        .calculate_electromagnetic_power)
    compute_power_balance();

  // We need to apply the scaling to the interior solution as it is the one
  // used for the multiphysics coupling and output.
  scale_solution_components(*this->dof_handler_trial_interior,
                            *this->present_solution);

  // We also apply the scaling to the skeleton solution for
  // consistency, even if it is not used for the multiphysics coupling nor
  // outputted at the moment.
  scale_solution_components(*this->dof_handler_trial_skeleton,
                            *this->present_solution_skeleton);

  update_material_properties_dependencies();
}

template <int dim>
bool
TimeHarmonicMaxwell<dim>::should_solve_auxiliary_physics()
{
  const Parameters::TimeHarmonicMaxwell<dim> &thm_parameters =
    this->simulation_parameters.multiphysics.time_harmonic_maxwell_parameters;
  // For steady simulations, each outer iteration (e.g., mesh adaptation
  // cycles) should solve electromagnetics regardless of time-coupling settings.
  if (this->simulation_control->get_assembly_method() ==
      Parameters::SimulationControl::TimeSteppingMethod::steady)
    {
      return true;
    }

  // Always solve at the first step of the simulation (simulation start as 0
  // when the set up is performed, and then it is incremented before solving the
  // physics for the first time, so we want this function to return true in both
  // cases.
  if (this->simulation_control->get_iteration_number() <= 1)
    {
      return true;
    }
  else
    {
      switch (thm_parameters.time_coupling_strategy)
        {
          case Parameters::TimeHarmonicMaxwellCouplingStrategy::none:
            return false;


          case Parameters::TimeHarmonicMaxwellCouplingStrategy::iteration:
            // Solve only if we are at a multiple of the specified iteration
            // frequency. We subtract 1 since the step number starts at 1.
            if ((this->simulation_control->get_iteration_number() - 1) %
                  thm_parameters.coupling_iteration ==
                0)
              return true;
            else
              return false;
          case Parameters::TimeHarmonicMaxwellCouplingStrategy::time:
            {
              // Solve only if the current time has passed a multiple of
              // the specified time frequency since the last time the
              // electromagnetics were solved. This is done by comparing the
              // floor of the current time divided by the time coupling
              // parameter to the floor of the previous time divided by the time
              // coupling parameter. If they are different, it means we have
              // passed a multiple of the time coupling parameter and we should
              // solve the electromagnetics.
              const int difference_in_time_steps = static_cast<int>(
                std::floor(this->simulation_control->get_current_time() /
                           thm_parameters.coupling_time) -
                std::floor(this->simulation_control->get_previous_time() /
                           thm_parameters.coupling_time));
              if (difference_in_time_steps == 1)
                return true;
              else if (difference_in_time_steps > 1)
                {
                  AssertThrow(
                    false,
                    ExcMessage(
                      "The time coupling strategy for the time-harmonic Maxwell solver is set to 'time' with a coupling time of " +
                      std::to_string(thm_parameters.coupling_time) +
                      ", but the simulation time has advanced by " +
                      std::to_string(
                        this->simulation_control->get_current_time() -
                        this->simulation_control->get_previous_time()) +
                      " since the last time the electromagnetics were solved. Please either reduce the simulation time step or increase the coupling time to avoid missing coupling points."));
                  return true;
                }
              else
                return false;
            }
          case Parameters::TimeHarmonicMaxwellCouplingStrategy::threshold:
            {
              // Solve if the effective electromagnetic properties have changed
              // by more than the specified threshold since the last time the
              // electromagnetics were solved.
              const double max_squared_relative_change =
                calculate_maximum_squared_relative_property_change();

              if (simulation_parameters.linear_solver
                    .at(PhysicsID::electromagnetics)
                    .verbosity != Parameters::Verbosity::quiet)
                {
                  this->pcout
                    << "  - The maximum relative change in the electromagnetics physical properties since the last time the time-harmonic Maxwell equations were solved is "
                    << std::sqrt(max_squared_relative_change) << std::endl;
                }

              // Return the threshold comparison result. We take the square
              // of the coupling_threshold to get the actual relative change,
              // because max_squared_relative_change is already square and it is
              // more efficient to elevate to the power 2 rather than computing
              // a square root.
              if (max_squared_relative_change >
                  Utilities::fixed_power<2>(thm_parameters.coupling_threshold))
                {
                  return true;
                }
              else
                {
                  return false;
                }
            }


          default:
            AssertThrow(false, ExcMessage("Unknown time coupling strategy."));
            return false;
        }
    }
}

template <int dim>
double
TimeHarmonicMaxwell<dim>::calculate_maximum_squared_relative_property_change()
{
  // Constant electromagnetic properties never change
  if (!needs_temperature && !needs_void_fraction)
    return 0.;

  auto mpi_communicator = triangulation->get_mpi_communicator();
  const PhysicalPropertiesManager &physical_properties_manager =
    this->simulation_parameters.physical_properties_manager;

  // The temperature and the void fraction are only evaluated if at least one
  // electromagnetic property depends on them. Both are evaluated at the
  // quadrature points of a Gauss rule with the degree of the field of highest
  // degree plus one.
  const DoFHandler<dim>  *dof_handler_temperature        = nullptr;
  const GlobalVectorType *temperature_current_solution   = nullptr;
  const DoFHandler<dim>  *dof_handler_void_fraction      = nullptr;
  const GlobalVectorType *void_fraction_current_solution = nullptr;
  unsigned int            highest_field_degree           = 0;

  if (needs_temperature)
    {
      dof_handler_temperature =
        &this->multiphysics->get_dof_handler(temperature_physics_id);
      temperature_current_solution =
        &this->multiphysics->get_solution(temperature_physics_id);
      highest_field_degree = std::max(highest_field_degree,
                                      dof_handler_temperature->get_fe().degree);
    }
  if (needs_void_fraction)
    {
      dof_handler_void_fraction =
        &this->multiphysics->get_dof_handler(PhysicsID::void_fraction);
      void_fraction_current_solution =
        &this->multiphysics->get_solution(PhysicsID::void_fraction);
      highest_field_degree =
        std::max(highest_field_degree,
                 dof_handler_void_fraction->get_fe().degree);
    }

  const QGauss<dim>  field_quadrature(highest_field_degree + 1);
  const unsigned int n_q_points = field_quadrature.size();

  std::unique_ptr<FEValues<dim>> fe_values_temperature;
  if (needs_temperature)
    fe_values_temperature =
      std::make_unique<FEValues<dim>>(*this->mapping,
                                      dof_handler_temperature->get_fe(),
                                      field_quadrature,
                                      update_values);

  std::unique_ptr<FEValues<dim>> fe_values_void_fraction;
  if (needs_void_fraction)
    fe_values_void_fraction =
      std::make_unique<FEValues<dim>>(*this->mapping,
                                      dof_handler_void_fraction->get_fe(),
                                      field_quadrature,
                                      update_values);

  // Fields of the last solve and current fields at the quadrature points. The
  // models of a material never read the fields that its properties do not
  // depend on, so these fields are neither evaluated nor reset from one cell to
  // the next. They are only initialized to zero (temperature) and one (void
  // fraction), as in the assembly.
  std::map<field, std::vector<double>> field_values_last_solved;
  std::map<field, std::vector<double>> field_values_current;
  std::vector<double>                 &temperature_last_solved_values =
    field_values_last_solved[field::temperature];
  std::vector<double> &temperature_current_values =
    field_values_current[field::temperature];
  std::vector<double> &void_fraction_last_solved_values =
    field_values_last_solved[field::void_fraction];
  std::vector<double> &void_fraction_current_values =
    field_values_current[field::void_fraction];
  temperature_last_solved_values.resize(n_q_points, 0.);
  temperature_current_values.resize(n_q_points, 0.);
  void_fraction_last_solved_values.resize(n_q_points, 1.);
  void_fraction_current_values.resize(n_q_points, 1.);

  std::vector<std::complex<double>>
    effective_electric_permittivities_last_solved;
  std::vector<std::complex<double>>
    effective_magnetic_permeabilities_last_solved;
  std::vector<std::complex<double>> effective_electric_permittivities_current;
  std::vector<std::complex<double>> effective_magnetic_permeabilities_current;

  double max_squared_relative_change = 0.;

  // The dependencies of the material of a cell are only evaluated again when
  // the material differs from the one of the previous cell
  unsigned int previous_material_id            = numbers::invalid_unsigned_int;
  bool         cell_material_needs_temperature = false;
  bool         cell_material_needs_void_fraction = false;

  for (const auto &cell : this->triangulation->active_cell_iterators())
    {
      if (!cell->is_locally_owned())
        continue;

      const unsigned int material_id = cell->material_id();
      if (material_id != previous_material_id)
        {
          cell_material_needs_temperature =
            needs_temperature &&
            electromagnetic_properties_depend_on(physical_properties_manager,
                                                 material_id,
                                                 field::temperature);
          cell_material_needs_void_fraction =
            needs_void_fraction &&
            electromagnetic_properties_depend_on(physical_properties_manager,
                                                 material_id,
                                                 field::void_fraction);
          previous_material_id = material_id;
        }

      // The properties of a material that depends neither on the temperature
      // nor on the void fraction do not change
      if (!cell_material_needs_temperature &&
          !cell_material_needs_void_fraction)
        continue;

      if (cell_material_needs_temperature)
        {
          fe_values_temperature->reinit(
            cell->as_dof_handler_iterator(*dof_handler_temperature));
          fe_values_temperature->get_function_values(
            this->temperature_last_solved_solution,
            temperature_last_solved_values);
          fe_values_temperature->get_function_values(
            *temperature_current_solution, temperature_current_values);
        }

      if (cell_material_needs_void_fraction)
        {
          fe_values_void_fraction->reinit(
            cell->as_dof_handler_iterator(*dof_handler_void_fraction));
          fe_values_void_fraction->get_function_values(
            this->void_fraction_last_solved_solution,
            void_fraction_last_solved_values);
          fe_values_void_fraction->get_function_values(
            *void_fraction_current_solution, void_fraction_current_values);
        }

      compute_effective_electromagnetic_properties(
        physical_properties_manager,
        field_values_last_solved,
        material_id,
        effective_electric_permittivities_last_solved,
        effective_magnetic_permeabilities_last_solved);

      compute_effective_electromagnetic_properties(
        physical_properties_manager,
        field_values_current,
        material_id,
        effective_electric_permittivities_current,
        effective_magnetic_permeabilities_current);

      for (unsigned int q = 0; q < n_q_points; ++q)
        {
          // Squared magnitude of the property difference normalized by the
          // squared magnitude of the property of the last solve. The square
          // root is only taken once, by the caller.
          const double squared_relative_change_electric_permittivity =
            std::norm(effective_electric_permittivities_current[q] -
                      effective_electric_permittivities_last_solved[q]) /
            std::norm(effective_electric_permittivities_last_solved[q]);
          const double squared_relative_change_magnetic_permeability =
            std::norm(effective_magnetic_permeabilities_current[q] -
                      effective_magnetic_permeabilities_last_solved[q]) /
            std::norm(effective_magnetic_permeabilities_last_solved[q]);
          max_squared_relative_change =
            std::max({squared_relative_change_electric_permittivity,
                      squared_relative_change_magnetic_permeability,
                      max_squared_relative_change});
        }
    }

  return Utilities::MPI::max(max_squared_relative_change, mpi_communicator);
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::setup_assemblers()
{
  this->assemblers.clear();
  this->face_assemblers.clear();

  const Parameters::TimeHarmonicMaxwell<dim> &time_harmonic_maxwell_parameters =
    this->simulation_parameters.multiphysics.time_harmonic_maxwell_parameters;
  const BoundaryConditions::TimeHarmonicMaxwellBoundaryConditions<dim> &
    boundary_conditions = this->simulation_parameters
                            .boundary_conditions_time_harmonic_electromagnetics;

  // Cell terms: Gram matrix, interior bilinear form and imposed current
  // density.
  this->assemblers.emplace_back(
    std::make_shared<TimeHarmonicMaxwellAssemblerCore<dim>>(
      time_harmonic_maxwell_parameters));

  // Skeleton terms: skeleton bilinear form.
  this->face_assemblers.emplace_back(
    std::make_shared<TimeHarmonicMaxwellAssemblerSkeleton<dim>>(
      boundary_conditions));

  // Robin boundary conditions. The waveguide port amplitudes must have been
  // computed by `compute_electromagnetic_scaling` before this call. It is done
  // in `assemble_system_matrix` before the assemblers are set up.
  bool has_robin_boundary = false;
  for (const auto &bc : boundary_conditions.type)
    // bc is a pair of boundary id and boundary type
    if (is_robin_boundary_type(bc.second))
      has_robin_boundary = true;
  if (has_robin_boundary)
    this->face_assemblers.emplace_back(
      std::make_shared<TimeHarmonicMaxwellAssemblerRobinBC<dim>>(
        time_harmonic_maxwell_parameters,
        boundary_conditions,
        this->waveguide_ports_relative_amplitudes));
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::assemble_system_matrix()
{
  // We always need to compute the scaling for the electromagnetic fields even
  // if the user does not want to apply it to the solution because it is used to
  // normalize the waveguide inlets relative input power
  compute_electromagnetic_scaling(
    this->simulation_parameters.physical_properties_manager);

  TimerOutput::Scope t(this->computing_timer, "Assemble matrix and RHS");

  // The time-harmonic Maxwell system is assembled again every time it is
  // solved (i.e., at each coupling step), so the global system needs to be
  // reset before the assembly, even when the setup_dofs() is not called again.
  this->system_matrix = 0;
  this->system_rhs    = 0;

  // Update the time of the imposed electric and magnetic current densities.
  // The same time is used afterwards by the reconstruction of the interior
  // solution, which also assembles the local DPG systems.
  this->simulation_parameters.source_term
    .electromagnetics_electric_current_density->set_time(
      this->simulation_control->get_current_time());
  this->simulation_parameters.source_term
    .electromagnetics_magnetic_current_density->set_time(
      this->simulation_control->get_current_time());

  setup_assemblers();

  // Angular frequency of the electromagnetic fields, used by the scratch data
  // to compute the coefficients of the cell terms
  const double omega =
    2.0 * numbers::PI *
    this->simulation_parameters.multiphysics.time_harmonic_maxwell_parameters
      .electromagnetic_frequency;

  auto scratch_data = TimeHarmonicMaxwellScratchData<dim>(
    this->simulation_parameters.physical_properties_manager,
    omega,
    *this->fe_trial_interior,
    *this->fe_trial_skeleton,
    *this->fe_test,
    *this->cell_quadrature,
    *this->face_quadrature,
    *this->mapping);

  // We may need the temperature field for the physical properties.
  if (needs_temperature)
    {
      const DoFHandler<dim> &dof_handler_ht =
        this->multiphysics->get_dof_handler(temperature_physics_id);
      scratch_data.enable_temperature(dof_handler_ht.get_fe(),
                                      *this->cell_quadrature,
                                      *this->face_quadrature,
                                      *this->mapping);
    }

  // We may also need the void fraction field for the physical properties of
  // an effective medium. The mapping of the time-harmonic Maxwell solver is
  // used so the void fraction is evaluated at the same quadrature points.
  if (needs_void_fraction)
    {
      const DoFHandler<dim> &dof_handler_void_fraction =
        this->multiphysics->get_dof_handler(PhysicsID::void_fraction);
      scratch_data.enable_void_fraction(dof_handler_void_fraction.get_fe(),
                                        *this->cell_quadrature,
                                        *this->face_quadrature,
                                        *this->mapping);
    }
  // As it is standard, we loop over the cells of the triangulation. We use
  // the DoFHandler associated with the interior trial space for this loop.
  WorkStream::run(this->dof_handler_trial_interior->begin_active(),
                  this->dof_handler_trial_interior->end(),
                  *this,
                  &TimeHarmonicMaxwell::assemble_local_system_matrix,
                  &TimeHarmonicMaxwell::copy_local_matrix_to_global_matrix,
                  scratch_data,
                  DPGCopyData(this->fe_test->n_dofs_per_cell(),
                              this->fe_trial_interior->n_dofs_per_cell(),
                              this->fe_trial_skeleton->n_dofs_per_cell()));

  // After the loop over the cells, we finalize the assembly by compressing
  // the vectors because of the MPI parallelization.
  this->system_matrix.compress(VectorOperation::add);
  this->system_rhs.compress(VectorOperation::add);
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::assemble_local_dpg_system(
  const typename DoFHandler<dim>::active_cell_iterator &cell,
  TimeHarmonicMaxwellScratchData<dim>                  &scratch_data,
  DPGCopyData                                          &copy_data)
{
  // We get the same cell for the test and skeleton trial spaces to make sure
  // that all the FEValues objects are reinitialized on the same physical cell.
  const typename DoFHandler<dim>::active_cell_iterator cell_test =
    cell->as_dof_handler_iterator(*this->dof_handler_test);
  const typename DoFHandler<dim>::active_cell_iterator cell_skeleton =
    cell->as_dof_handler_iterator(*this->dof_handler_trial_skeleton);

  scratch_data.reinit(cell,
                      cell_test,
                      *this->simulation_parameters.source_term
                         .electromagnetics_electric_current_density,
                      *this->simulation_parameters.source_term
                         .electromagnetics_magnetic_current_density);

  // The temperature field is only evaluated at the quadrature points if the
  // physical properties of the cell material depend on it.
  typename DoFHandler<dim>::active_cell_iterator cell_temperature;
  const GlobalVectorType                        *temperature_solution = nullptr;
  if (scratch_data.cell_material_needs_temperature)
    {
      cell_temperature = cell->as_dof_handler_iterator(
        this->multiphysics->get_dof_handler(temperature_physics_id));
      temperature_solution =
        &this->multiphysics->get_solution(temperature_physics_id);
      scratch_data.reinit_temperature(cell_temperature, *temperature_solution);
    }

  // Likewise, the void fraction field is only evaluated at the quadrature
  // points if the physical properties of the cell material depend on it.
  typename DoFHandler<dim>::active_cell_iterator cell_void_fraction;
  const GlobalVectorType *void_fraction_solution = nullptr;
  if (scratch_data.cell_material_needs_void_fraction)
    {
      cell_void_fraction = cell->as_dof_handler_iterator(
        this->multiphysics->get_dof_handler(PhysicsID::void_fraction));
      void_fraction_solution =
        &this->multiphysics->get_solution(PhysicsID::void_fraction);
      scratch_data.reinit_void_fraction(cell_void_fraction,
                                        *void_fraction_solution);
    }
  scratch_data.calculate_physical_properties();
  scratch_data.calculate_cell_coefficients();

  // We reset the local matrices and vector where we are aggregating the
  // information of the current cell.
  copy_data.reset();

  // Cell contributions to the local DPG system
  for (auto &assembler : this->assemblers)
    {
      assembler->assemble_matrix(scratch_data, copy_data);
      assembler->assemble_rhs(scratch_data, copy_data);
    }

  // Skeleton contributions to the local DPG system. All the faces of the cell
  // belong to the skeleton.
  for (const unsigned int face_no : cell->face_indices())
    {
      scratch_data.reinit_face(cell_skeleton, cell_test, face_no);

      // The physical properties on the faces are only used by the Robin
      // boundary condition, so they are only computed on the boundary faces.
      if (scratch_data.face_at_boundary)
        {
          if (scratch_data.cell_material_needs_temperature)
            scratch_data.reinit_face_temperature(cell_temperature,
                                                 face_no,
                                                 *temperature_solution);
          if (scratch_data.cell_material_needs_void_fraction)
            scratch_data.reinit_face_void_fraction(cell_void_fraction,
                                                   face_no,
                                                   *void_fraction_solution);
          scratch_data.calculate_face_physical_properties();
        }

      for (auto &assembler : this->face_assemblers)
        {
          assembler->assemble_matrix(scratch_data, copy_data);
          assembler->assemble_rhs(scratch_data, copy_data);
        }
    }

  // After having assembled all the matrices and vectors, we compute the
  // condensation operators that are required both for the assembly of the
  // skeleton system and for the reconstruction of the interior solution.

  // The Gram matrix $G$ is symmetric positive definite, so we compute its
  // Cholesky factorization. Its inverse is never formed: it is only applied
  // through solves with the Cholesky factors, which overwrite their argument.
  // The symmetric property has to be set on every cell, because WorkStream
  // copies the copy data and the copy constructor of LAPACKFullMatrix resets
  // the property to general.
  copy_data.G_matrix.set_property(LAPACKSupport::symmetric);
  copy_data.G_matrix.compute_cholesky_factorization();

  // We compute $G^{-1} B$ by solving with a copy of $B$.
  copy_data.G_inverse_B = copy_data.B_matrix;
  copy_data.G_matrix.solve(copy_data.G_inverse_B);

  // Then we compute $M_1 = B^\dagger G^{-1} B$.
  copy_data.B_matrix.Tmmult(copy_data.M1_matrix, copy_data.G_inverse_B);

  // Finally, $M_1$ is also symmetric positive definite, so we compute its
  // Cholesky factorization in the same way.
  copy_data.M1_matrix.set_property(LAPACKSupport::symmetric);
  copy_data.M1_matrix.compute_cholesky_factorization();
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::assemble_local_system_matrix(
  const typename DoFHandler<dim>::active_cell_iterator &cell,
  TimeHarmonicMaxwellScratchData<dim>                  &scratch_data,
  DPGCopyData                                          &copy_data)
{
  copy_data.cell_is_local = cell->is_locally_owned();
  if (!cell->is_locally_owned())
    return;

  assemble_local_dpg_system(cell, scratch_data, copy_data);

  // Since $G$ is symmetric, we compute $M_2 = B^\dagger G^{-1} \hat{B} =
  // (G^{-1} B)^\dagger \hat{B}$ and the vector $M_4 l = B^\dagger G^{-1} l =
  // (G^{-1} B)^\dagger l$.
  copy_data.G_inverse_B.Tmmult(copy_data.M2_matrix, copy_data.B_hat_matrix);
  copy_data.G_inverse_B.Tvmult(copy_data.M4_l, copy_data.l_vector);

  // The matrix $G^{-1} \hat{B}$ is used to construct the matrix $M_3 =
  // \hat{B}^\dagger G^{-1} \hat{B}$ and, since $G$ is symmetric, the vector
  // $M_5 l = \hat{B}^\dagger G^{-1} l = (G^{-1} \hat{B})^\dagger l$.
  copy_data.G_inverse_B_hat = copy_data.B_hat_matrix;
  copy_data.G_matrix.solve(copy_data.G_inverse_B_hat);
  copy_data.B_hat_matrix.Tmmult(copy_data.M3_matrix, copy_data.G_inverse_B_hat);
  copy_data.G_inverse_B_hat.Tvmult(copy_data.M5_l, copy_data.l_vector);

  // We compute the matrix $M_1^{-1} M_2$
  copy_data.M1_inverse_M2 = copy_data.M2_matrix;
  copy_data.M1_matrix.solve(copy_data.M1_inverse_M2);

  // Now, we have to compute the local matrix and the local RHS for the
  // condensed system.

  // The cell matrix is obtained with the formula
  // $M_3 - M_2^\dagger (M_1^{-1} M_2)$.
  copy_data.M2_matrix.Tmmult(copy_data.tmp_matrix_M2M1M2,
                             copy_data.M1_inverse_M2);
  copy_data.M3_matrix.add(-1.0, copy_data.tmp_matrix_M2M1M2);

  // This line is used to convert the LAPACK matrix to a full matrix so we can
  // perform the distribution to the global system.
  copy_data.local_matrix = copy_data.M3_matrix;

  // Then we compute the cell RHS using $M_5 l - M_2^\dagger M_1^{-1} M_4 l$.
  // Since $M_1$ is symmetric, $M_2^\dagger M_1^{-1} M_4 l =
  // (M_1^{-1} M_2)^\dagger M_4 l$.
  copy_data.M1_inverse_M2.Tvmult(copy_data.local_rhs, copy_data.M4_l);
  // The sadd function computes local_rhs = -1 * local_rhs + 1 * M5_l.
  copy_data.local_rhs.sadd(-1.0, 1.0, copy_data.M5_l);

  // Get the local dof indices for the skeleton trial space to be able to
  // distribute the local matrix and RHS to the global system. Cannot use
  // cell->get_dof_indices() because the skeleton trial space is not the same as
  // the interior trial space so we need to use the as_dof_handler_iterator()
  // function to change the cell iterator to the skeleton trial space and then
  // get the dof indices from that.
  cell->as_dof_handler_iterator(*this->dof_handler_trial_skeleton)
    ->get_dof_indices(copy_data.local_dof_indices);
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::copy_local_matrix_to_global_matrix(
  const DPGCopyData &copy_data)
{
  if (!copy_data.cell_is_local)
    return;

  this->nonzero_constraints.distribute_local_to_global(
    copy_data.local_matrix,
    copy_data.local_rhs,
    copy_data.local_dof_indices,
    this->system_matrix,
    this->system_rhs);
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::assemble_system_rhs()
{
  // Because of the static condensation, the condensed right-hand side
  // requires the full local DPG system. It is therefore assembled with the
  // matrix in assemble_system_matrix().
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::reconstruct_local_interior_solution(
  const typename DoFHandler<dim>::active_cell_iterator &cell,
  TimeHarmonicMaxwellScratchData<dim>                  &scratch_data,
  DPGCopyData                                          &copy_data)
{
  copy_data.cell_is_local = cell->is_locally_owned();
  if (!cell->is_locally_owned())
    return;

  assemble_local_dpg_system(cell, scratch_data, copy_data);

  // Now, we already have the solution on the skeleton and only need to
  // compute $u_h = M_1^{-1} (M_4 l - M_2 \hat{u}_h)$ on each cell. Since $G$
  // is symmetric, $M_4 l - M_2 \hat{u}_h = (G^{-1} B)^\dagger (l -
  // \hat{B}\hat{u}_h)$, so the interior right-hand side is obtained with two
  // matrix-vector products and the matrix $M_2$ is never computed. When $u_h$
  // is obtained, we can compute at the same time the error indicator
  // $\Psi = G^{-1}(l - B u_h - \hat{B}\hat{u}_h)$ if the dpg error estimator
  // is activated.

  // We first get the skeleton solution vector for this cell.
  cell->as_dof_handler_iterator(*this->dof_handler_trial_skeleton)
    ->get_dof_values(*this->present_solution_skeleton,
                     copy_data.local_skeleton_solution);

  // Then we compute $l - \hat{B}\hat{u}_h$, which is stored in l_vector, and
  // the interior right-hand side $(G^{-1} B)^\dagger (l - \hat{B}\hat{u}_h)$.
  // The interior unknowns are obtained with a single solve with the Cholesky
  // factorization of $M_1$. The solve overwrites its argument, so it is done on
  // a copy of the right-hand side.
  copy_data.B_hat_matrix.vmult(copy_data.tmp_vector_reconstruction,
                               copy_data.local_skeleton_solution);
  copy_data.l_vector -= copy_data.tmp_vector_reconstruction;
  copy_data.G_inverse_B.Tvmult(copy_data.local_interior_rhs,
                               copy_data.l_vector);
  copy_data.local_interior_solution = copy_data.local_interior_rhs;
  copy_data.M1_matrix.solve(copy_data.local_interior_solution);

  // We can also compute the error indicator on this cell if the dpg error
  // estimator is activated. The residual R = l - B u_h - \hat{B}\hat{u}_h is
  // obtained by subtracting B u_h from l_vector, which already contains
  // l - \hat{B}\hat{u}_h. Its Riesz representation Psi = G^{-1} R is stored in
  // local_residual, and the squared energy norm of the residual is
  // ||R||^2_V = R^T G^-1 R = R^T Psi.
  if (needs_dpg_error_estimator)
    {
      copy_data.B_matrix.vmult(copy_data.tmp_vector_reconstruction,
                               copy_data.local_interior_solution);
      copy_data.l_vector -= copy_data.tmp_vector_reconstruction;
      // G_matrix holds the Cholesky factorization of G, so Psi is obtained by
      // solving with a copy of R, since the solve overwrites its argument.
      copy_data.local_residual = copy_data.l_vector;
      copy_data.G_matrix.solve(copy_data.local_residual);

      copy_data.local_residual_norm_squared =
        copy_data.l_vector * copy_data.local_residual;

      // Update the active cell index to know which cell the error indicator is
      // for.
      copy_data.active_cell_index = cell->active_cell_index();
    }

  cell->get_dof_indices(copy_data.local_dof_indices_trial_interior);
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::copy_local_interior_solution_to_global(
  const DPGCopyData &copy_data)
{
  if (!copy_data.cell_is_local)
    return;

  // We map the cell interior solution to the global interior solution. Adding
  // the values at the dof indices of the cell is what
  // cell->distribute_local_to_global(local_vector, global_vector) does, which
  // cannot be used here since the copier does not have access to the cell.
  // Since the interior trial space is discontinuous, each dof belongs to a
  // single cell and adding the value is equivalent to setting it.
  this->locally_owned_solution_interior.add(
    copy_data.local_dof_indices_trial_interior,
    copy_data.local_interior_solution);

  // Store the error indicator of the cell if the dpg error estimator is
  // activated
  if (needs_dpg_error_estimator)
    {
      this->local_estimated_error_per_cell(copy_data.active_cell_index) =
        std::sqrt(copy_data.local_residual_norm_squared);
      this->squared_residual_L2_norm += copy_data.local_residual_norm_squared;
    }
}

template <int dim>
void
TimeHarmonicMaxwell<dim>::reconstruct_interior_solution()
{
  MPI_Comm mpi_communicator = this->triangulation->get_mpi_communicator();

  // The interior solution is assembled cell by cell. However,
  // present_solution is a ghosted vector (it also stores the locally relevant
  // dofs owned by the other processes, which are needed by the other physics
  // and the output) and a ghosted vector can only be read. Therefore, the
  // contributions of the locally owned cells are first added to the following
  // vector, which only stores the locally owned dofs. After the loop on the
  // cells, compress(VectorOperation::add) finalizes it, and the assignment to
  // the ghosted vector updates its ghost values. This vector is only needed
  // during the reconstruction, so it is allocated here and released at the end
  // of the function to avoid keeping it in memory between the solves.
  this->locally_owned_solution_interior.reinit(
    this->locally_owned_dofs_trial_interior, mpi_communicator);

  // Squared L2 norm of the residual for the dpg error indicator, accumulated
  // over the locally owned cells
  this->squared_residual_L2_norm = 0.0;

  // Angular frequency of the electromagnetic fields, used by the scratch data
  // to compute the coefficients of the cell terms
  const double omega =
    2.0 * numbers::PI *
    this->simulation_parameters.multiphysics.time_harmonic_maxwell_parameters
      .electromagnetic_frequency;

  auto scratch_data = TimeHarmonicMaxwellScratchData<dim>(
    this->simulation_parameters.physical_properties_manager,
    omega,
    *this->fe_trial_interior,
    *this->fe_trial_skeleton,
    *this->fe_test,
    *this->cell_quadrature,
    *this->face_quadrature,
    *this->mapping);

  if (needs_temperature)
    {
      const DoFHandler<dim> &dof_handler_ht =
        this->multiphysics->get_dof_handler(temperature_physics_id);
      scratch_data.enable_temperature(dof_handler_ht.get_fe(),
                                      *this->cell_quadrature,
                                      *this->face_quadrature,
                                      *this->mapping);
    }

  if (needs_void_fraction)
    {
      const DoFHandler<dim> &dof_handler_void_fraction =
        this->multiphysics->get_dof_handler(PhysicsID::void_fraction);
      scratch_data.enable_void_fraction(dof_handler_void_fraction.get_fe(),
                                        *this->cell_quadrature,
                                        *this->face_quadrature,
                                        *this->mapping);
    }

  WorkStream::run(this->dof_handler_trial_interior->begin_active(),
                  this->dof_handler_trial_interior->end(),
                  *this,
                  &TimeHarmonicMaxwell::reconstruct_local_interior_solution,
                  &TimeHarmonicMaxwell::copy_local_interior_solution_to_global,
                  scratch_data,
                  DPGCopyData(this->fe_test->n_dofs_per_cell(),
                              this->fe_trial_interior->n_dofs_per_cell(),
                              this->fe_trial_skeleton->n_dofs_per_cell()));

  // After the loop over the cells, we finalize the assembly by compressing
  // the vector because of the MPI parallelization.
  this->locally_owned_solution_interior.compress(VectorOperation::add);

  *this->present_solution = this->locally_owned_solution_interior;

  // The non-ghosted vector is not needed anymore, so we release its memory by
  // swapping it with an empty vector, which is deallocated at the end of the
  // scope. This is used instead of clear(), which is not available for all the
  // types of GlobalVectorType.
  {
    GlobalVectorType empty_vector;
    this->locally_owned_solution_interior.swap(empty_vector);
  }

  // We also output the global error indicator if the dpg error estimator is
  // activated and in verbose mode
  if (needs_dpg_error_estimator &&
      (this->simulation_parameters.linear_solver.at(PhysicsID::electromagnetics)
         .verbosity != Parameters::Verbosity::quiet))
    {
      this->pcout << "   Time-Harmonic Maxwell DPG residual: "
                  << std::sqrt(
                       Utilities::MPI::sum(this->squared_residual_L2_norm,
                                           mpi_communicator))
                  << std::endl;
    }
}


template class TimeHarmonicMaxwell<2>;
template class TimeHarmonicMaxwell<3>;
