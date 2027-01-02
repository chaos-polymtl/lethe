// SPDX-FileCopyrightText: Copyright (c) 2025-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/grids.h>
#include <core/solutions_output.h>
#include <core/sub_simulation_control.h>
#include <core/time_integration_utilities.h>
#include <core/utilities.h>

#include <solvers/postprocessing_cfd.h>

#include <dem/dem_post_processing.h>
#include <dem/explicit_euler_integrator.h>
#include <dem/find_contact_detection_step.h>
#include <dem/lagrangian_post_processing.h>
#include <dem/multiphysics_integrator.h>
#include <dem/particle_handler_conversion.h>
#include <dem/particle_heat_transfer.h>
#include <dem/set_insertion_method.h>
#include <dem/set_particle_particle_contact_force_model.h>
#include <dem/set_particle_wall_contact_force_model.h>
#include <dem/utilities.h>
#include <dem/velocity_verlet_integrator.h>
#include <fem-dem/cfd_dem_coupling_matrix_free.h>
#include <fem-dem/fluid_dynamics_vans_matrix_free_operators.h>
#include <fem-dem/postprocessing_cfd_dem.h>

#include <boost/archive/text_iarchive.hpp>
#include <boost/archive/text_oarchive.hpp>

#include <filesystem>
#include <fstream>
#include <ranges>

// Constructor for the class CFD-DEM class
template <int dim, typename PropertiesIndex>
CFDDEMMatrixFree<dim, PropertiesIndex>::CFDDEMMatrixFree(
  CFDDEMSimulationParameters<dim> &param)
  : FluidDynamicsVANSMatrixFree<dim, PropertiesIndex>(param)
{}

template <int dim, typename PropertiesIndex>
void
CFDDEMMatrixFree<dim, PropertiesIndex>::setup_distribution_type()
{
  maximum_particle_diameter = 0;
  setup_distributions(dem_parameters.lagrangian_physical_properties,
                      size_distribution_object_container,
                      maximum_particle_diameter,
                      Utilities::MPI::this_mpi_process(this->mpi_communicator),
                      this->pcout);

  neighborhood_threshold_squared =
    std::pow(dem_parameters.model_parameters.neighborhood_threshold *
               maximum_particle_diameter,
             2);
}

template <int dim, typename PropertiesIndex>
void
CFDDEMMatrixFree<dim, PropertiesIndex>::dem_setup_parameters()
{
  dem_action_manager = DEMActionManager::get_action_manager();

  // Initialize DEM Parameters
  dem_parameters.lagrangian_physical_properties =
    this->cfd_dem_simulation_parameters.dem_parameters
      .lagrangian_physical_properties;
  g = dem_parameters.lagrangian_physical_properties.g;
  dem_parameters.boundary_conditions =
    this->cfd_dem_simulation_parameters.dem_parameters.boundary_conditions;
  dem_parameters.insertion_info =
    this->cfd_dem_simulation_parameters.dem_parameters.insertion_info;
  dem_parameters.floating_walls =
    this->cfd_dem_simulation_parameters.dem_parameters.floating_walls;
  dem_parameters.model_parameters =
    this->cfd_dem_simulation_parameters.dem_parameters.model_parameters;
  dem_parameters.simulation_control =
    this->cfd_dem_simulation_parameters.dem_parameters.simulation_control;
  dem_parameters.post_processing =
    this->cfd_dem_simulation_parameters.dem_parameters.post_processing;
  dem_parameters.mesh = this->cfd_dem_simulation_parameters.dem_parameters.mesh;
  dem_parameters.restart =
    this->cfd_dem_simulation_parameters.dem_parameters.restart;
  size_distribution_object_container.resize(
    dem_parameters.lagrangian_physical_properties.particle_type_number);

  const auto parallel_triangulation =
    dynamic_cast<parallel::distributed::Triangulation<dim> *>(
      &*this->triangulation);

  // Setup load balancing parameters
  load_balancing.set_parameters(dem_parameters.model_parameters);
  load_balancing.copy_references(this->simulation_control,
                                 *parallel_triangulation,
                                 this->particle_handler,
                                 sparse_contacts_object);

  // Attach the correct functions to the signals inside the triangulation
  load_balancing.connect_weight_signals();

  if (dem_parameters.model_parameters.sparse_particle_contacts)
    {
      dem_action_manager->set_sparse_contacts_enabled();
      sparse_contacts_object.set_parameters(
        dem_parameters.model_parameters.granular_temperature_threshold,
        dem_parameters.model_parameters.solid_fraction_threshold,
        dem_parameters.model_parameters.advect_particles);
    }

  setup_distribution_type();

  // Calculate the Rayleigh critical time step ratio
  rayleigh_time_step = DBL_MAX;

  for (unsigned int i = 0;
       i < dem_parameters.lagrangian_physical_properties.particle_type_number;
       ++i)
    {
      const double youngs_modulus =
        dem_parameters.lagrangian_physical_properties
          .youngs_modulus_particle[i];
      const double poisson_ratio =
        dem_parameters.lagrangian_physical_properties.poisson_ratio_particle[i];
      const double density =
        dem_parameters.lagrangian_physical_properties.density_particle[i];
      const double shear_modulus =
        youngs_modulus / (2.0 * (1.0 + poisson_ratio));
      const double min_diameter =
        size_distribution_object_container.at(i)->find_min_diameter();

      rayleigh_time_step =
        std::min(M_PI_2 * min_diameter * sqrt(density / shear_modulus) /
                   (0.1631 * poisson_ratio + 0.8766),
                 rayleigh_time_step);
    }

  // Create a first instance of the DEM sub simulation control
  dem_simulation_control = std::make_shared<SubSimulationControlDEM>(
    this->cfd_dem_simulation_parameters.cfd_dem.dem_iteration_control,
    this->simulation_control->get_time_step(),
    this->cfd_dem_simulation_parameters.cfd_dem.coupling_frequency,
    rayleigh_time_step,
    this->cfd_dem_simulation_parameters.cfd_dem.fraction_of_rayleigh_time);
  report_rayleigh_time_ratio();

  // Check if there are periodic boundaries
  if (!dem_parameters.boundary_conditions.periodic_boundaries.empty())
    {
      dem_action_manager->set_periodic_boundaries_enabled();

      periodic_boundaries_object.set_periodic_boundaries_information(
        dem_parameters.boundary_conditions.periodic_boundaries);
    }

  insertion_object =
    set_insertion_type<dim, PropertiesIndex>(size_distribution_object_container,
                                             *parallel_triangulation,
                                             dem_parameters,
                                             maximum_particle_diameter);

  // Initialize the total contact list counter
  integrator_object = set_integrator_type();
  particle_particle_contact_force_object =
    set_particle_particle_contact_force_model<dim, PropertiesIndex>(
      this->cfd_dem_simulation_parameters.dem_parameters);

  // Initialize the contact search counter
  contact_search_total_number = 0;
}

template <int dim, typename PropertiesIndex>
std::shared_ptr<Integrator<dim, PropertiesIndex>>
CFDDEMMatrixFree<dim, PropertiesIndex>::set_integrator_type()
{
  using namespace Parameters::Lagrangian;
  typename ModelParameters<dim>::IntegrationMethod integration_method =
    dem_parameters.model_parameters.integration_method;

  switch (integration_method)
    {
      case ModelParameters<dim>::IntegrationMethod::velocity_verlet:
        return std::make_shared<
          VelocityVerletIntegrator<dim, PropertiesIndex>>();
      case ModelParameters<dim>::IntegrationMethod::explicit_euler:
        return std::make_shared<
          ExplicitEulerIntegrator<dim, PropertiesIndex>>();
      default:
        throw(std::runtime_error("Invalid integration method."));
    }
}

template <int dim, typename PropertiesIndex>
void
CFDDEMMatrixFree<dim, PropertiesIndex>::initialize_dem_parameters()
{
  this->pcout << "Initializing DEM parameters" << std::endl;

  const auto parallel_triangulation =
    dynamic_cast<parallel::distributed::Triangulation<dim> *>(
      &*this->triangulation);

  // Set up the local and ghost cells (if ASC enabled)
  sparse_contacts_object.update_local_and_ghost_cell_set(
    *this->particle_projector.dof_handler);

  particle_wall_contact_force_object =
    set_particle_wall_contact_force_model<dim, PropertiesIndex>(
      this->cfd_dem_simulation_parameters.dem_parameters);

  // Set the temperature of the walls of the grid for the first DEM iteration.
  if constexpr (DEM::has_thermal_properties<PropertiesIndex>)
    set_wall_temperature_time(
      this->cfd_dem_simulation_parameters.dem_parameters.boundary_conditions,
      this->simulation_control->get_current_time());

  // Finding the smallest contact search frequency criterion between (smallest
  // cell size - largest particle radius) and (security factor * (blob diameter
  // - 1) *  the largest particle radius). This value is used in
  // find_contact_detection_frequency function
  smallest_contact_search_criterion =
    std::min((GridTools::minimal_cell_diameter(*this->triangulation) -
              maximum_particle_diameter * 0.5),
             (dem_parameters.model_parameters.dynamic_contact_search_factor *
              (dem_parameters.model_parameters.neighborhood_threshold - 1) *
              maximum_particle_diameter * 0.5));

  // Remap periodic cells (if PBC enabled)
  periodic_boundaries_object.map_periodic_cells(
    *parallel_triangulation, periodic_boundaries_cells_information);

  // Set the periodic offset per direction to the contact manager for
  // periodic contact detection (if PBC enabled)
  contact_manager.set_periodic_offset_per_direction(
    periodic_boundaries_object.get_periodic_offset_per_direction());

  // Set the periodic offsets of the periodic boundary pairs for other classes
  for (const auto &pb_id :
       periodic_boundaries_object.get_periodic_boundaries() | std::views::keys)
    {
      particle_particle_contact_force_object->set_periodic_offset(
        periodic_boundaries_object.get_periodic_offset_distance(pb_id), pb_id);
    }


  // Find cell neighbors
  contact_manager.execute_cell_neighbors_search(
    *parallel_triangulation, periodic_boundaries_cells_information);

  // Find boundary cells with faces
  boundary_cell_object.build(*parallel_triangulation,
                             dem_parameters.floating_walls,
                             dem_parameters.boundary_conditions.open_boundaries,
                             this->cfd_dem_simulation_parameters.cfd_parameters
                               .mesh.check_for_diamond_cells,
                             this->cfd_dem_simulation_parameters.cfd_parameters
                               .mesh.expand_particle_wall_contact_search,
                             this->pcout);

  sort_particles_into_subdomains_and_cells();

  // Remap periodic nodes after setup of dofs (If ASC and PBC)
  if (dem_action_manager->check_periodic_boundaries_enabled() &&
      dem_action_manager->check_sparse_contacts_enabled())
    {
      sparse_contacts_object.map_periodic_nodes(
        this->particle_projector.void_fraction_constraints);
    }



  this->pcout << "Finished initializing DEM parameters" << std::endl
              << "DEM time step is "
              << this->dem_simulation_control->get_time_step() << " s"
              << std::endl;
}

template <int dim, typename PropertiesIndex>
void
CFDDEMMatrixFree<dim, PropertiesIndex>::read_dem()
{
  this->pcout << "Reading DEM checkpoint" << std::endl;

  std::string prefix =
    this->cfd_dem_simulation_parameters.void_fraction->dem_file_name;

  // Load checkpoint controller
  std::string checkpoint_controller_object_filename =
    prefix + ".checkpoint_controller";
  check_file_exists(checkpoint_controller_object_filename,
                    "checkpoint file of the checkpoint controller, given by "
                    "'subsection void fraction' - 'set dem file name'");
  std::ifstream iss_checkpoint_controller_obj(
    checkpoint_controller_object_filename);
  boost::archive::text_iarchive ia_checkpoint_controller_obj(
    iss_checkpoint_controller_obj, boost::archive::no_header);

  unsigned int checkpoint_id;
  ia_checkpoint_controller_obj >> checkpoint_id;

  // New prefix for the remaining files
  prefix = prefix + "_" + Utilities::int_to_string(checkpoint_id);

  // Gather particle serialization information
  std::string particle_filename = prefix + ".particles";
  check_file_exists(particle_filename,
                    "checkpoint file of the particles, given by "
                    "'subsection void fraction' - 'set dem file name'");
  std::ifstream input(particle_filename.c_str());

  std::string buffer;
  std::getline(input, buffer);
  std::istringstream            iss(buffer);
  boost::archive::text_iarchive ia(iss, boost::archive::no_header);

  // Create a temporary particle_handler with the DEM properties of the
  // simulation this one is restarted from
  using DEMPropertiesIndex =
    DEM::matching_dem_properties_index<PropertiesIndex>;

  Particles::ParticleHandler<dim> temporary_particle_handler(
    *this->triangulation,
    this->particle_mapping,
    DEMPropertiesIndex::n_properties);

  ia >> temporary_particle_handler;

  const std::string filename = prefix + ".triangulation";
  check_file_exists(filename,
                    "checkpoint file of the triangulation, given by "
                    "'subsection void fraction' - 'set dem file name'");

  if (auto parallel_triangulation =
        dynamic_cast<parallel::distributed::Triangulation<dim> *>(
          &*this->triangulation))
    {
      try
        {
          parallel_triangulation->load(filename.c_str());

          // Deserialize particles have the triangulation has been read
          temporary_particle_handler.deserialize();
        }
      catch (...)
        {
          AssertThrow(false,
                      ExcMessage("Cannot open snapshot mesh file or read the"
                                 "triangulation stored there."));
        }

      // Fill the existing particle handler using the temporary one
      // This is done during the dynamic cast for the convert_particle_handler
      // function which requires a parallel::distributed::triangulation
      convert_particle_handler<dim, DEMPropertiesIndex, PropertiesIndex>(
        *parallel_triangulation,
        temporary_particle_handler,
        this->particle_handler);
    }
  else
    {
      throw std::runtime_error(
        "VANS equations currently do not support triangulations other than parallel::distributed");
    }

  this->pcout << "Finished reading DEM checkpoint" << std::endl
              << this->particle_handler.n_global_particles()
              << " particles are in the simulation" << std::endl;

  write_dem_output_results();
}

template <int dim, typename PropertiesIndex>
std::vector<OutputStructTableHandler>
CFDDEMMatrixFree<dim, PropertiesIndex>::gather_tables()
{
  std::vector<OutputStructTableHandler> table_output_structs;

  const Parameters::PostProcessing<dim> post_processing =
    this->simulation_parameters.post_processing;
  std::string prefix =
    this->simulation_parameters.simulation_control.output_folder;
  if (post_processing.calculate_phase_volumes)
    table_output_structs.emplace_back(
      this->table_phase_volumes,
      prefix + post_processing.phase_volumes_output_name);
  if (post_processing.calculate_particle_energy_balance)
    table_output_structs.emplace_back(
      this->table_particle_energy_balance,
      prefix + post_processing.particle_energy_balance_output_name);
  return table_output_structs;
}

template <int dim, typename PropertiesIndex>
void
CFDDEMMatrixFree<dim, PropertiesIndex>::write_checkpoint()
{
  using VectorType = LinearAlgebra::distributed::Vector<double>;

  TimerOutput::Scope timer(this->computing_timer, "Write checkpoint");

  const std::string prefix           = this->get_checkpoint_prefix();
  const std::string prefix_particles = prefix + "_particles";
  const std::string prefix_grid      = prefix + "_lagrangian_postprocessing";

  // Register the particles for serialization (all ranks)
  this->particle_handler.prepare_for_serialization();

  // This only needs to be done by rank 0.
  if (Utilities::MPI::this_mpi_process(this->mpi_communicator) == 0)
    {
      this->simulation_control->save(prefix);
      this->pvdhandler.save(prefix);
      particles_pvdhandler.save(prefix_particles);

      if (this->dem_parameters.post_processing
            .lagrangian_post_processing_enabled)
        grid_pvdhandler.save(prefix_grid);

      if (this->simulation_parameters.flow_control.enable_flow_control)
        this->flow_control.save(prefix);

      // Serialize the global particle counters
      std::ostringstream            oss_particle_handler;
      boost::archive::text_oarchive oa_particle_handler(
        oss_particle_handler, boost::archive::no_header);
      oa_particle_handler << this->particle_handler;

      // Write additional particle information for deserialization
      std::string   particle_filename = prefix + ".particles";
      std::ofstream output(particle_filename.c_str());
      output << oss_particle_handler.str() << std::endl;

      // Prepare the insertion object for checkpointing
      std::string   insertion_object_filename = prefix + ".insertion_object";
      std::ofstream oss_insertion_obj(insertion_object_filename);
      boost::archive::text_oarchive oa_insertion_obj(oss_insertion_obj,
                                                     boost::archive::no_header);
      insertion_object->serialize(oa_insertion_obj);
    }

  std::vector<const VectorType *> sol_set_transfer;
  sol_set_transfer.push_back(&(*this->present_solution));
  for (unsigned int i = 0; i < this->previous_solutions->size(); ++i)
    {
      sol_set_transfer.push_back(&(*this->previous_solutions)[i]);
    }

  if (this->average_velocities_are_enabled())
    {
      std::vector<const VectorType *> av_set_transfer =
        this->average_velocities->save(prefix);

      // Insert average velocities vectors into the set transfer vector
      sol_set_transfer.insert(sol_set_transfer.end(),
                              av_set_transfer.begin(),
                              av_set_transfer.end());
    }

  // Prepare for Serialization
  SolutionTransfer<dim, VectorType> system_trans_vectors(*this->dof_handler);
  system_trans_vectors.prepare_for_serialization(sol_set_transfer);

  // Void Fraction
  std::vector<const VectorType *> vf_set_transfer;
  vf_set_transfer.push_back(&this->particle_projector.void_fraction_solution);
  for (unsigned int i = 0;
       i < this->particle_projector.void_fraction_previous_solution.size();
       ++i)
    {
      vf_set_transfer.push_back(
        &this->particle_projector.void_fraction_previous_solution[i]);
    }

  this->multiphysics->write_checkpoint(this->get_checkpoint_slot_label());

  // Prepare for Serialization
  SolutionTransfer<dim, VectorType> vf_system_trans_vectors(
    *this->particle_projector.dof_handler);
  vf_system_trans_vectors.prepare_for_serialization(vf_set_transfer);

  if (auto parallel_triangulation =
        dynamic_cast<parallel::distributed::Triangulation<dim> *>(
          &*this->triangulation))
    {
      parallel_triangulation->save(prefix + ".triangulation");
    }
  // Serialize all post-processing tables that are currently used
  // Serialize the post-processing tables that are additional in this solver
  const std::vector<OutputStructTableHandler> &table_output_structs_add =
    this->gather_tables();
  serialize_tables_vector(table_output_structs_add,
                          this->get_checkpoint_slot_label(),
                          this->mpi_communicator);
  // Serialize the default post-processing tables that are members of
  // NavierStokesBase
  const std::vector<OutputStructTableHandler> &table_output_structs =
    NavierStokesBase<dim, VectorType, IndexSet>::gather_tables();
  serialize_tables_vector(table_output_structs,
                          this->get_checkpoint_slot_label(),
                          this->mpi_communicator);
}

template <int dim, typename PropertiesIndex>
void
CFDDEMMatrixFree<dim, PropertiesIndex>::read_checkpoint()
{
  TimerOutput::Scope timer(this->computing_timer, "Read checkpoint");
  using VectorType         = LinearAlgebra::distributed::Vector<double>;
  const std::string prefix = this->get_checkpoint_prefix();
  const std::string prefix_particles = prefix + "_particles";
  const std::string prefix_grid      = prefix + "_lagrangian_postprocessing";

  this->simulation_control->read(prefix);
  this->pvdhandler.read(prefix);
  particles_pvdhandler.read(prefix_particles);

  if (this->dem_parameters.post_processing.lagrangian_post_processing_enabled)
    {
      grid_pvdhandler.read(prefix_grid);
    }

  // Gather particle serialization information
  std::string particle_filename = prefix + ".particles";
  check_file_exists(particle_filename,
                    "checkpoint file of the particles, given by "
                    "'subsection restart' - 'set filename'");
  std::ifstream input(particle_filename.c_str());

  std::string buffer;
  std::getline(input, buffer);
  std::istringstream            iss(buffer);
  boost::archive::text_iarchive ia(iss, boost::archive::no_header);

  ia >> this->particle_handler;

  // Load the insertion object. Checkpoints written before the insertion object
  // was checkpointed in CFD-DEM simulations do not contain this file. In that
  // case, the insertion object keeps the state it was initialized with.
  std::string insertion_object_filename = prefix + ".insertion_object";
  if (std::filesystem::exists(insertion_object_filename))
    {
      std::ifstream iss_insertion_obj(insertion_object_filename);
      boost::archive::text_iarchive ia_insertion_obj(iss_insertion_obj,
                                                     boost::archive::no_header);
      insertion_object->deserialize(ia_insertion_obj);
    }

  const std::string filename = prefix + ".triangulation";
  check_file_exists(filename,
                    "checkpoint file of the triangulation, given by "
                    "'subsection restart' - 'set filename'");

  try
    {
      if (auto parallel_triangulation =
            dynamic_cast<parallel::distributed::Triangulation<dim> *>(
              this->triangulation.get()))
        parallel_triangulation->load(filename.c_str());
    }
  catch (...)
    {
      AssertThrow(false,
                  ExcMessage("Cannot open snapshot mesh file or read the "
                             "triangulation stored there."));
    }

  this->setup_dofs();

  // TODO BB
  // Remap periodic nodes after setup of dofs
  if (dem_action_manager->check_periodic_boundaries_enabled() &&
      dem_action_manager->check_sparse_contacts_enabled())
    {
      sparse_contacts_object.map_periodic_nodes(
        this->particle_projector.void_fraction_constraints);
    }

  // Velocity Vectors
  std::vector<VectorType *> x_system(1 + this->previous_solutions->size());

  VectorType distributed_system(this->locally_owned_dofs,
                                this->locally_relevant_dofs,
                                this->mpi_communicator);

  x_system[0] = &(distributed_system);

  std::vector<VectorType> distributed_previous_solutions;

  distributed_previous_solutions.reserve(this->previous_solutions->size());

  for (unsigned int i = 0; i < this->previous_solutions->size(); ++i)
    {
      distributed_previous_solutions.emplace_back(
        VectorType(this->locally_owned_dofs,
                   this->locally_relevant_dofs,
                   this->mpi_communicator));
      x_system[i + 1] = &distributed_previous_solutions[i];
    }

  SolutionTransfer<dim, VectorType> system_trans_vectors(*this->dof_handler);

  if (this->average_velocities_are_enabled())
    {
      std::vector<VectorType *> sum_vectors =
        this->average_velocities->read(prefix);

      x_system.insert(x_system.end(), sum_vectors.begin(), sum_vectors.end());
    }

  system_trans_vectors.deserialize(x_system);

  *this->present_solution = distributed_system;
  for (unsigned int i = 0; i < this->previous_solutions->size(); ++i)
    {
      (*this->previous_solutions)[i] = distributed_previous_solutions[i];
    }

  this->restore_average_velocities_after_checkpoint();

  // The deserialized vectors only carry valid locally owned entries; their
  // ghost values are stale. The particle-fluid force/drag projection evaluates
  // the fluid solution at particle locations on the first restarted step
  // (before any Newton solve refreshes the ghosts) and therefore reads these
  // ghost values directly. Refresh them here so that the restarted step matches
  // a continuous run, where present_solution and previous_solutions are always
  // left ghosted after a solve.
  this->present_solution->update_ghost_values();
  for (unsigned int i = 0; i < this->previous_solutions->size(); ++i)
    (*this->previous_solutions)[i].update_ghost_values();

  // deal.II matches the deserialized vectors to the serialized ones by order,
  // so they are read in the order write_checkpoint() prepares them.
  this->multiphysics->read_checkpoint(this->get_checkpoint_slot_label());

  // Void Fraction Vectors
  std::vector<VectorType *> vf_system(
    1 + this->particle_projector.previous_void_fraction->size());

  VectorType vf_distributed_system(
    this->particle_projector.locally_owned_dofs,
    this->particle_projector.locally_relevant_dofs,
    this->mpi_communicator);

  vf_system[0] = &(vf_distributed_system);

  std::vector<VectorType> vf_distributed_previous_solutions;

  vf_distributed_previous_solutions.reserve(
    this->particle_projector.previous_void_fraction->size());

  for (unsigned int i = 0;
       i < this->particle_projector.previous_void_fraction->size();
       ++i)
    {
      vf_distributed_previous_solutions.emplace_back(
        VectorType(this->particle_projector.locally_owned_dofs,
                   this->particle_projector.locally_relevant_dofs,
                   this->mpi_communicator));
      vf_system[i + 1] = &vf_distributed_previous_solutions[i];
    }

  SolutionTransfer<dim, VectorType> vf_system_trans_vectors(
    *this->particle_projector.dof_handler);

  vf_system_trans_vectors.deserialize(vf_system);

  this->particle_projector.void_fraction_solution = vf_distributed_system;

#ifndef LETHE_USE_LDV
  // We also wish the Trilinos solution to be updated.
  convert_vector_dealii_to_trilinos(
    this->particle_projector.void_fraction_locally_owned,
    this->particle_projector.void_fraction_solution);

  *this->particle_projector.void_fraction_locally_relevant =
    this->particle_projector.void_fraction_locally_owned;
#endif

  for (unsigned int i = 0;
       i < this->particle_projector.previous_void_fraction->size();
       ++i)
    {
      this->particle_projector.void_fraction_previous_solution[i] =
        vf_distributed_previous_solutions[i];

#ifndef LETHE_USE_LDV
      // We also wish the Trilinos solution to be updated.
      convert_vector_dealii_to_trilinos(
        this->particle_projector.void_fraction_locally_owned,
        this->particle_projector.void_fraction_previous_solution[i]);
      this->particle_projector.previous_void_fraction->at(i) =
        this->particle_projector.void_fraction_locally_owned;
#endif
    }

  // As for the fluid solution vectors above, the deserialized void fraction
  // vectors only carry valid locally owned entries; their ghost values are
  // stale. This is not felt on the restarted step itself, since the void
  // fraction time derivative is assembled with add(), which only touches
  // locally owned entries. It is felt at the *end* of the step: percolation
  // copies void_fraction_previous_solution[0] into [1], propagating the stale
  // ghosts, and the next write_checkpoint packs the vectors with
  // SolutionTransfer, which reads ghost values to serialize the dofs of
  // locally owned cells that sit on a subdomain boundary. The checkpoint would
  // then store wrong void fractions on those dofs. Since the BDF time
  // derivative of the void fraction is a small difference of large terms
  // (the coefficients scale as 1/dt and cancel for a constant field), such
  // errors do not stay small: they inject a spurious source in the continuity
  // equation that grows with the number of subdomain boundaries and compounds
  // over successive restarts. Refresh the ghosts here to keep the invariant
  // that these vectors are always ghosted outside of a solve.
  this->particle_projector.void_fraction_solution.update_ghost_values();
  for (unsigned int i = 0;
       i < this->particle_projector.void_fraction_previous_solution.size();
       ++i)
    this->particle_projector.void_fraction_previous_solution[i]
      .update_ghost_values();

  if (this->simulation_parameters.flow_control.enable_flow_control)
    {
      this->flow_control.read(prefix);
    }

  // Deserialize particles have the triangulation has been read
  this->particle_handler.deserialize();

  // Deserialize all post-processing tables that are currently used
  // Deserialize the post-processing tables that are particular to this solver
  std::vector<OutputStructTableHandler> table_output_structs_add =
    this->gather_tables();
  deserialize_tables_vector(table_output_structs_add,
                            this->get_checkpoint_slot_label(),
                            this->mpi_communicator);

  // Deserialize the default post-processing tables that are members of
  // NavierStokesBase
  std::vector<OutputStructTableHandler> table_output_structs =
    NavierStokesBase<dim, VectorType, IndexSet>::gather_tables();
  deserialize_tables_vector(table_output_structs,
                            this->get_checkpoint_slot_label(),
                            this->mpi_communicator);

  // Force a resort of the particles and exchange the ghost particles
  // to ensure the cache to update the ghost particles is correctly
  // built.
  this->particle_handler.sort_particles_into_subdomains_and_cells();
  this->particle_handler.exchange_ghost_particles(true);
}

template <int dim, typename PropertiesIndex>
void
CFDDEMMatrixFree<dim, PropertiesIndex>::check_contact_detection_method(
  unsigned int counter)
{
  // Use namespace and alias to make the code more readable
  using namespace Parameters::Lagrangian;
  Parameters::Lagrangian::ModelParameters<dim> &model_parameters =
    dem_parameters.model_parameters;

  switch (model_parameters.contact_detection_method)
    {
      case ModelParameters<dim>::ContactDetectionMethod::constant:
        {
          if ((counter % model_parameters.contact_detection_frequency) == 0)
            dem_action_manager->contact_detection_step();
          break;
        }
      case ModelParameters<dim>::ContactDetectionMethod::dynamic:
        {
          const double dem_time_step = dem_simulation_control->get_time_step();

          find_particle_contact_detection_step<dim, PropertiesIndex>(
            this->particle_handler,
            dem_time_step,
            smallest_contact_search_criterion,
            this->mpi_communicator,
            displacement);
          break;
        }
      default:
        break;
    }
}



template <int dim, typename PropertiesIndex>
void
CFDDEMMatrixFree<dim, PropertiesIndex>::load_balance()
{
  load_balancing.check_load_balance_iteration();

  // If not a load balance iteration, exit the function
  if (!dem_action_manager->check_load_balance())
    return;

  using VectorType = LinearAlgebra::distributed::Vector<double>;

  // First prepare the solution of the VANS equations for the transfer
  std::vector<const VectorType *> sol_set_transfer;
  sol_set_transfer.push_back(&(*this->present_solution));
  this->present_solution->update_ghost_values();
  for (unsigned int i = 0; i < this->previous_solutions->size(); ++i)
    {
      (*this->previous_solutions)[i].update_ghost_values();
      sol_set_transfer.push_back(&(*this->previous_solutions)[i]);
    }

  // Prepare for Serialization
  SolutionTransfer<dim, VectorType> system_trans_vectors(*this->dof_handler);
  system_trans_vectors.prepare_for_coarsening_and_refinement(sol_set_transfer);

  // The time-averaged velocity accumulators live on the fluid dof handler and
  // must be transferred to the new partition as well. Otherwise the setup_dofs
  // below resets them to zero while the total averaging time keeps spanning
  // the whole averaging window, which makes the average velocity and the
  // Reynolds stresses decay towards zero at every load balance.
  if (this->average_velocities_are_enabled())
    this->average_velocities->prepare_for_mesh_adaptation();

  // Now do the same process for the void fraction
  // Void Fraction
  std::vector<const VectorType *> vf_set_transfer;
  vf_set_transfer.push_back(&this->particle_projector.void_fraction_solution);
  this->particle_projector.void_fraction_solution.update_ghost_values();

  for (unsigned int i = 0;
       i < this->particle_projector.void_fraction_previous_solution.size();
       ++i)
    {
      this->particle_projector.void_fraction_previous_solution[i]
        .update_ghost_values();
      vf_set_transfer.push_back(
        &this->particle_projector.void_fraction_previous_solution[i]);
    }

  // Prepare for Serialization
  SolutionTransfer<dim, VectorType> vf_system_trans_vectors(
    *this->particle_projector.dof_handler);
  vf_system_trans_vectors.prepare_for_coarsening_and_refinement(
    vf_set_transfer);

  // Let's now prepare the particle handler for the load balancing
  // Prepare particle handle for serialization
  this->particle_handler.prepare_for_coarsening_and_refinement();

  this->pcout << "-->Repartitioning triangulation" << std::endl;

  const auto parallel_triangulation =
    dynamic_cast<parallel::distributed::Triangulation<dim> *>(
      &*this->triangulation);

  parallel_triangulation->repartition();

  // If PBC are enabled remap periodic cells
  periodic_boundaries_object.map_periodic_cells(
    *parallel_triangulation, periodic_boundaries_cells_information);

  // Update cell neighbors
  contact_manager.update_cell_neighbors(*parallel_triangulation,
                                        periodic_boundaries_cells_information);

  boundary_cell_object.build(*parallel_triangulation,
                             dem_parameters.floating_walls,
                             dem_parameters.boundary_conditions.open_boundaries,
                             this->cfd_dem_simulation_parameters.cfd_parameters
                               .mesh.check_for_diamond_cells,
                             this->cfd_dem_simulation_parameters.cfd_parameters
                               .mesh.expand_particle_wall_contact_search,
                             this->pcout);

  const auto average_minimum_maximum_cells =
    Utilities::MPI::min_max_avg(parallel_triangulation->n_active_cells(),
                                this->mpi_communicator);

  const auto average_minimum_maximum_particles = Utilities::MPI::min_max_avg(
    this->particle_handler.n_locally_owned_particles(), this->mpi_communicator);

  this->pcout << "Load balance finished" << std::endl;
  this->pcout
    << "Average, minimum and maximum number of particles on the processors are "
    << average_minimum_maximum_particles.avg << " , "
    << average_minimum_maximum_particles.min << " and "
    << average_minimum_maximum_particles.max << std::endl;
  this->pcout
    << "Minimum and maximum number of cells owned by the processors are "
    << average_minimum_maximum_cells.min << " and "
    << average_minimum_maximum_cells.max << std::endl;

  this->pcout << "Setup DOFs" << std::endl;
  this->setup_dofs();

  // Remap periodic nodes after setup of dofs
  if (dem_action_manager->check_periodic_boundaries_enabled() &&
      dem_action_manager->check_sparse_contacts_enabled())
    {
      sparse_contacts_object.map_periodic_nodes(
        this->particle_projector.void_fraction_constraints);
    }

  // Velocity Vectors
  std::vector<VectorType *> x_system(1 + this->previous_solutions->size());

  VectorType distributed_system(this->locally_owned_dofs,
                                this->locally_relevant_dofs,
                                this->mpi_communicator);


  x_system[0] = &(distributed_system);

  std::vector<VectorType> distributed_previous_solutions;

  distributed_previous_solutions.reserve(this->previous_solutions->size());

  for (unsigned int i = 0; i < this->previous_solutions->size(); ++i)
    {
      distributed_previous_solutions.emplace_back(
        VectorType(this->locally_owned_dofs,
                   this->locally_relevant_dofs,
                   this->mpi_communicator));
      x_system[i + 1] = &distributed_previous_solutions[i];
    }

  system_trans_vectors.interpolate(x_system);

  distributed_system.update_ghost_values();
  *this->present_solution = distributed_system;

  for (unsigned int i = 0; i < this->previous_solutions->size(); ++i)
    {
      distributed_previous_solutions[i].update_ghost_values();
      (*this->previous_solutions)[i] = distributed_previous_solutions[i];
    }

  // Restore the time-averaged velocity accumulators on the new partition. This
  // also reevaluates the average velocity and the Reynolds stresses from the
  // transferred sums.
  if (this->average_velocities_are_enabled())
    this->average_velocities->post_mesh_adaptation();

  x_system.clear();

  // Void Fraction Vectors
  std::vector<VectorType *> vf_system(
    1 + this->particle_projector.previous_void_fraction->size());

  VectorType vf_distributed_system(
    this->particle_projector.locally_owned_dofs,
    this->particle_projector.locally_relevant_dofs,
    this->mpi_communicator);

  vf_system[0] = &(vf_distributed_system);

  std::vector<VectorType> vf_distributed_previous_solutions;

  vf_distributed_previous_solutions.reserve(
    this->particle_projector.previous_void_fraction->size());

  for (unsigned int i = 0;
       i < this->particle_projector.previous_void_fraction->size();
       ++i)
    {
      vf_distributed_previous_solutions.emplace_back(
        VectorType(this->particle_projector.locally_owned_dofs,
                   this->particle_projector.locally_relevant_dofs,
                   this->mpi_communicator));
      vf_system[i + 1] = &vf_distributed_previous_solutions[i];
    }

  vf_system_trans_vectors.interpolate(vf_system);

  // Refresh the ghost values of the freshly interpolated void fraction vectors,
  // exactly as is done for the fluid vectors above. interpolate() only fills
  // locally owned entries, leaving stale ghosts. If these are not refreshed,
  // the stale ghosts are later propagated by percolate_void_fraction (which
  // copies whole vectors) and, when a checkpoint is written on a load balance
  // step, packed into the checkpoint by prepare_for_serialization (which reads
  // ghost values to serialize the dofs of locally owned cells sitting on a
  // subdomain boundary). This would store wrong void fractions on those dofs
  // and, since the BDF void fraction time derivative amplifies them by ~1/dt,
  // cause an abnormally high residual on the restarted step.
  vf_distributed_system.update_ghost_values();

  // Store the interpolated void fraction before converting it to a Trilinos
  // vector, otherwise the conversion below would pick up the stale (post
  // setup_dofs, zeroed) content of void_fraction_solution instead of the
  // freshly interpolated field.
  this->particle_projector.void_fraction_solution = vf_distributed_system;

#ifndef LETHE_USE_LDV
  // We also wish the Trilinos solution to be updated.
  convert_vector_dealii_to_trilinos(
    this->particle_projector.void_fraction_locally_owned,
    this->particle_projector.void_fraction_solution);

  *this->particle_projector.void_fraction_locally_relevant =
    this->particle_projector.void_fraction_locally_owned;
#endif

  for (unsigned int i = 0;
       i < this->particle_projector.previous_void_fraction->size();
       ++i)
    {
      // Refresh the ghost values before storing, for the same reason as the
      // void_fraction_solution above: interpolate() leaves stale ghosts, which
      // would otherwise be propagated by percolation and serialized into the
      // checkpoint on a load balance step.
      vf_distributed_previous_solutions[i].update_ghost_values();

      this->particle_projector.void_fraction_previous_solution[i] =
        vf_distributed_previous_solutions[i];

#ifndef LETHE_USE_LDV
      // We also wish the Trilinos solution to be updated.
      convert_vector_dealii_to_trilinos(
        this->particle_projector.void_fraction_locally_owned,
        this->particle_projector.void_fraction_previous_solution[i]);
      this->particle_projector.previous_void_fraction->at(i) =
        this->particle_projector.void_fraction_locally_owned;
#endif
    }

  vf_system.clear();

  // Unpack particle handler after load balancing step
  this->particle_handler.unpack_after_coarsening_and_refinement();
}

template <int dim, typename PropertiesIndex>
void
CFDDEMMatrixFree<dim, PropertiesIndex>::add_fluid_particle_interaction()
{
  /// Reference to torque vector from contact outcomes
  std::vector<Tensor<1, 3>> &torque = contact_outcome.torque;

  /// Reference to force vector from contact outcomes
  std::vector<Tensor<1, 3>> &force = contact_outcome.force;

  for (auto particle = this->particle_handler.begin();
       particle != this->particle_handler.end();
       ++particle)
    {
      auto particle_properties = particle->get_properties();

      types::particle_index particle_id = particle->get_local_index();

      force[particle_id][0] +=
        particle_properties[PropertiesIndex::fem_force_two_way_coupling_x] +
        particle_properties[PropertiesIndex::fem_force_one_way_coupling_x] +
        particle_properties[PropertiesIndex::fem_drag_x];
      force[particle_id][1] +=
        particle_properties[PropertiesIndex::fem_force_two_way_coupling_y] +
        particle_properties[PropertiesIndex::fem_force_one_way_coupling_y] +
        particle_properties[PropertiesIndex::fem_drag_y];
      force[particle_id][2] +=
        particle_properties[PropertiesIndex::fem_force_two_way_coupling_z] +
        particle_properties[PropertiesIndex::fem_force_one_way_coupling_z] +
        particle_properties[PropertiesIndex::fem_drag_z];
      torque[particle_id][0] +=
        particle_properties[PropertiesIndex::fem_torque_x];
      torque[particle_id][1] +=
        particle_properties[PropertiesIndex::fem_torque_y];
      torque[particle_id][2] +=
        particle_properties[PropertiesIndex::fem_torque_z];
    }
}

template <int dim, typename PropertiesIndex>
void
CFDDEMMatrixFree<dim, PropertiesIndex>::insert_particles()
{
  // If the insertion frequency is set to 0, then no particles are going
  // to be inserted in the CFD-DEM simulation and the function returns
  if (dem_parameters.insertion_info.insertion_frequency == 0)
    return;

  const auto parallel_triangulation =
    dynamic_cast<parallel::distributed::Triangulation<dim> *>(
      &*this->triangulation);
  if ((this->simulation_control->get_iteration_number() %
       dem_parameters.insertion_info.insertion_frequency) == 1 ||
      this->simulation_control->get_iteration_number() == 1)
    {
      insertion_object->insert(this->particle_handler,
                               *parallel_triangulation,
                               dem_parameters);

      dem_action_manager->particle_insertion_step();

      // Sort particles after insertion
      sort_particles_into_subdomains_and_cells();
    }
}

template <int dim, typename PropertiesIndex>
void
CFDDEMMatrixFree<dim, PropertiesIndex>::particle_wall_contact_force()
{
  const double dem_time_step = this->dem_simulation_control->get_time_step();

  // Particle-wall contact force
  particle_wall_contact_force_object->calculate_particle_wall_contact(
    contact_manager.get_particle_wall_in_contact(),
    dem_time_step,
    contact_outcome);

  // Particle-floating wall contact force
  if (dem_parameters.floating_walls.floating_walls_number > 0)
    {
      particle_wall_contact_force_object->calculate_particle_wall_contact(
        contact_manager.get_particle_floating_wall_in_contact(),
        dem_time_step,
        contact_outcome);
    }

  particle_point_line_contact_force_object
    .calculate_particle_point_contact_force(
      &contact_manager.get_particle_points_in_contact(),
      dem_parameters.lagrangian_physical_properties,
      contact_outcome.force);

  if constexpr (dim == 3)
    {
      particle_point_line_contact_force_object
        .calculate_particle_line_contact_force(
          &contact_manager.get_particle_lines_in_contact(),
          dem_parameters.lagrangian_physical_properties,
          contact_outcome.force);
    }
}

template <int dim, typename PropertiesIndex>
void
CFDDEMMatrixFree<dim, PropertiesIndex>::write_dem_output_results()
{
  const std::string folder = dem_parameters.simulation_control.output_folder;
  const std::string particles_solution_name =
    dem_parameters.simulation_control.output_name + "_particles";
  const unsigned int iter = this->simulation_control->get_iteration_number();
  const double       time = this->simulation_control->get_current_time();
  const unsigned int group_files =
    dem_parameters.simulation_control.group_files;

  // Write particles
  Visualization<dim, PropertiesIndex> particle_data_out;
  particle_data_out.build_patches(this->particle_handler,
                                  properties_class.get_properties_name());

  write_vtu_and_pvd<0, dim>(particles_pvdhandler,
                            particle_data_out,
                            folder,
                            particles_solution_name,
                            time,
                            iter,
                            group_files,
                            this->mpi_communicator);
}


template <int dim, typename PropertiesIndex>
void
CFDDEMMatrixFree<dim, PropertiesIndex>::report_particle_statistics()
{
  const auto this_mpi_process =
    Utilities::MPI::this_mpi_process(this->mpi_communicator);
  // Update statistics on contact list
  double number_of_list_built_since_last_log =
    static_cast<double>(contact_search_total_number) - contact_list.total;
  contact_list.max =
    std::max(number_of_list_built_since_last_log, contact_list.max);
  contact_list.min =
    std::min(number_of_list_built_since_last_log, contact_list.min);
  contact_list.total   = static_cast<double>(contact_search_total_number);
  contact_list.average = contact_list.total /
                         (this->simulation_control->get_iteration_number()) *
                         this->simulation_control->get_log_frequency();

  // Calculate statistics on the particles
  statistics translational_kinetic_energy = calculate_granular_statistics<
    dim,
    PropertiesIndex,
    DEM::dem_statistic_variable::translational_kinetic_energy>(
    this->particle_handler, this->mpi_communicator);
  statistics rotational_kinetic_energy = calculate_granular_statistics<
    dim,
    PropertiesIndex,
    DEM::dem_statistic_variable::rotational_kinetic_energy>(
    this->particle_handler, this->mpi_communicator);
  statistics velocity =
    calculate_granular_statistics<dim,
                                  PropertiesIndex,
                                  DEM::dem_statistic_variable::velocity>(
      this->particle_handler, this->mpi_communicator);
  statistics omega =
    calculate_granular_statistics<dim,
                                  PropertiesIndex,
                                  DEM::dem_statistic_variable::omega>(
      this->particle_handler, this->mpi_communicator);

  if (this_mpi_process == 0)
    {
      TableHandler report;

      std::vector<std::string> column_names{
        "Variable", "Min", "Max", "Average", "Total"};

      for (const std::string &column_name : column_names)
        report.declare_column(column_name);

      add_statistics_to_table_handler("Contact list generation",
                                      contact_list,
                                      report);
      add_statistics_to_table_handler("Velocity magnitude", velocity, report);
      add_statistics_to_table_handler("Angular velocity magnitude",
                                      omega,
                                      report);
      add_statistics_to_table_handler("Translational kinetic energy",
                                      translational_kinetic_energy,
                                      report);
      add_statistics_to_table_handler("Rotational kinetic energy",
                                      rotational_kinetic_energy,
                                      report);

      // Only for Min, Max, Average and Total columns
      for (unsigned int i = 1; i < column_names.size(); ++i)
        {
          report.set_scientific(column_names[i], true);
          report.set_precision(column_names[i],
                               this->simulation_control->get_log_precision());
        }

      announce_string(this->pcout, "Particle statistics");
      report.write_text(std::cout, dealii::TableHandler::org_mode_table);
    }

  if (dem_parameters.post_processing.lagrangian_post_processing_enabled &&
      this->simulation_control->is_output_iteration())
    {
      const auto parallel_triangulation =
        dynamic_cast<parallel::distributed::Triangulation<dim> *>(
          &*this->triangulation);

      write_post_processing_results<dim>(
        *parallel_triangulation,
        grid_pvdhandler,
        *this->dof_handler,
        this->particle_handler,
        dem_parameters,
        this->simulation_control->get_current_time(),
        this->simulation_control->get_iteration_number(),
        this->mpi_communicator,
        sparse_contacts_object);
    }
}

template <int dim, typename PropertiesIndex>
void
CFDDEMMatrixFree<dim, PropertiesIndex>::postprocess_fd(bool first_iteration)
{
  this->FluidDynamicsMatrixFree<dim>::postprocess_fd(first_iteration);

  // Visualization
  if (this->simulation_control->is_output_iteration())
    {
      write_dem_output_results();
    }
  if (!first_iteration)
    {
      this->pcout
        << "---------------------------------------------------------------"
        << std::endl;
    }
}

template <int dim, typename PropertiesIndex>
void
CFDDEMMatrixFree<dim, PropertiesIndex>::postprocess_cfd_dem()
{
  // Calculate total volume of fluid and solid
  if (this->simulation_parameters.post_processing.calculate_phase_volumes)
    {
      TimerOutput::Scope t(this->computing_timer, "total_volume_calculation");
      double             total_volume_fluid, total_volume_particles;
      std::tie(total_volume_fluid, total_volume_particles) =
        calculate_fluid_and_particle_volumes(
          *this->particle_projector.dof_handler,
          *this->particle_projector.void_fraction_locally_relevant,
          *this->cell_quadrature,
          *this->mapping);
      this->table_phase_volumes.add_value(
        "time", this->simulation_control->get_current_time());
      this->table_phase_volumes.add_value("total-volume-fluid",
                                          total_volume_fluid);
      this->table_phase_volumes.add_value("total-volume-particles",
                                          total_volume_particles);
      if (this->simulation_parameters.post_processing.verbosity ==
          Parameters::Verbosity::verbose)
        {
          this->pcout << "Total volume of fluid: "
                      << this->simulation_parameters.physical_properties_manager
                             .get_density_scale() *
                           total_volume_fluid
                      << " m^3" << std::endl;
          this->pcout << "Total volume of particles: "
                      << this->simulation_parameters.physical_properties_manager
                             .get_density_scale() *
                           total_volume_particles
                      << " m^3" << std::endl;
        }

      // Output pressure drop to a text file from processor 0
      if ((this->simulation_control->get_iteration_number() %
             this->simulation_parameters.post_processing.output_frequency ==
           0) &&
          this->this_mpi_process == 0)
        {
          std::string filename =
            this->simulation_parameters.simulation_control.output_folder +
            this->simulation_parameters.post_processing
              .phase_volumes_output_name +
            ".dat";
          std::ofstream output(filename.c_str());
          table_phase_volumes.set_precision("time", 12);
          table_phase_volumes.set_precision("total-volume-fluid", 12);
          table_phase_volumes.set_precision("total-volume-particles", 12);
          this->table_phase_volumes.write_text(output);
        }
    }
}

template <int dim, typename PropertiesIndex>
void
CFDDEMMatrixFree<dim, PropertiesIndex>::postprocess_particle_energy_balance(
  const ParticleElectromagneticPowers &electromagnetic_powers,
  const double                         particle_thermal_energy_before_dem)
{
  // Only thermal particles carry a temperature and a heat source term
  if constexpr (DEM::has_thermal_properties<PropertiesIndex>)
    {
      TimerOutput::Scope t(this->computing_timer,
                           "Particle energy balance calculation");

      const double particle_thermal_energy_after_dem =
        DEM::calculate_granular_statistics<
          dim,
          PropertiesIndex,
          DEM::dem_statistic_variable::thermal_energy>(this->particle_handler,
                                                       this->mpi_communicator)
          .total;
      const double particle_heat_sources =
        DEM::calculate_granular_statistics<
          dim,
          PropertiesIndex,
          DEM::dem_statistic_variable::heat_source>(this->particle_handler,
                                                    this->mpi_communicator)
          .total;

      // The heat sources are constant during the DEM iterations and the heat
      // exchanged between particles cancels in pairs, so the rate of change of
      // the thermal energy of the particles equals the sum of their heat
      // sources, up to the heat exchanged with the walls and the particles
      // that left the domain.
      const double particle_thermal_energy_rate =
        (particle_thermal_energy_after_dem -
         particle_thermal_energy_before_dem) /
        this->simulation_control->get_time_step();

      const bool electromagnetics =
        this->simulation_parameters.multiphysics.electromagnetics;

      this->table_particle_energy_balance.add_value(
        "time", this->simulation_control->get_current_time());
      if (electromagnetics)
        {
          this->table_particle_energy_balance.add_value(
            "electromagnetic-dissipated-power",
            electromagnetic_powers.dissipated_power);
          this->table_particle_energy_balance.add_value(
            "electromagnetic-power-lost",
            electromagnetic_powers.dissipated_power_lost);
          this->table_particle_energy_balance.add_value(
            "electromagnetic-power-given-to-particles",
            electromagnetic_powers.power_given_to_particles);
        }
      this->table_particle_energy_balance.add_value("particle-heat-sources",
                                                    particle_heat_sources);
      this->table_particle_energy_balance.add_value(
        "particle-thermal-energy-rate", particle_thermal_energy_rate);

      const bool is_first_process =
        Utilities::MPI::this_mpi_process(this->mpi_communicator) == 0;

      // Print the balance of the current time step, one quantity per row
      if (this->simulation_parameters.post_processing.verbosity ==
          Parameters::Verbosity::verbose)
        {
          announce_string(this->pcout, "Particle energy balance");
          if (is_first_process)
            {
              TableHandler balance_report;
              if (electromagnetics)
                {
                  balance_report.add_value(
                    "Quantity",
                    std::string(
                      "Electromagnetic power dissipated in the mixture"));
                  balance_report.add_value(
                    "Value", electromagnetic_powers.dissipated_power);
                  balance_report.add_value(
                    "Quantity", std::string("Electromagnetic power lost"));
                  balance_report.add_value(
                    "Value", electromagnetic_powers.dissipated_power_lost);
                  balance_report.add_value(
                    "Quantity",
                    std::string(
                      "Electromagnetic power given to the particles"));
                  balance_report.add_value(
                    "Value", electromagnetic_powers.power_given_to_particles);
                }
              balance_report.add_value(
                "Quantity", std::string("Sum of the particle heat sources"));
              balance_report.add_value("Value", particle_heat_sources);
              balance_report.add_value(
                "Quantity",
                std::string("Rate of change of the particle thermal energy"));
              balance_report.add_value("Value", particle_thermal_energy_rate);

              balance_report.set_scientific("Value", true);
              balance_report.set_precision(
                "Value", this->simulation_control->get_log_precision());
              balance_report.write_text(std::cout,
                                        TableHandler::org_mode_table);
            }
        }

      // Write the whole table at the post-processing output frequency
      if ((this->simulation_control->get_iteration_number() %
             this->simulation_parameters.post_processing.output_frequency ==
           0) &&
          is_first_process)
        {
          const std::string filename =
            this->simulation_parameters.simulation_control.output_folder +
            this->simulation_parameters.post_processing
              .particle_energy_balance_output_name +
            ".dat";
          std::ofstream output(filename.c_str());

          // Columns of powers, written in scientific notation
          std::vector<std::string> power_columns;
          if (electromagnetics)
            {
              power_columns.emplace_back("electromagnetic-dissipated-power");
              power_columns.emplace_back("electromagnetic-power-lost");
              power_columns.emplace_back(
                "electromagnetic-power-given-to-particles");
            }
          power_columns.emplace_back("particle-heat-sources");
          power_columns.emplace_back("particle-thermal-energy-rate");

          this->table_particle_energy_balance.set_precision("time", 12);
          for (const std::string &column : power_columns)
            {
              this->table_particle_energy_balance.set_scientific(column, true);
              this->table_particle_energy_balance.set_precision(column, 12);
            }

          this->table_particle_energy_balance.write_text(output);
        }
    }
  else
    {
      AssertThrow(false,
                  ExcMessage("The energy balance of the particles requires "
                             "thermal particles (solver type = dem_mp)."));
    }
}


template <int dim, typename PropertiesIndex>
void
CFDDEMMatrixFree<dim, PropertiesIndex>::dynamic_flow_control()
{
  if (this->simulation_parameters.flow_control.enable_flow_control &&
      this->simulation_parameters.simulation_control.method !=
        Parameters::SimulationControl::TimeSteppingMethod::steady)
    {
      // Calculate the average velocity according to the void fraction
      unsigned int flow_direction =
        this->simulation_parameters.flow_control.flow_direction;
      double average_velocity = calculate_average_velocity(
        *this->dof_handler,
        *this->particle_projector.dof_handler,
        *this->present_solution,
        this->particle_projector.void_fraction_solution,
        flow_direction,
        *this->cell_quadrature,
        *this->mapping);

      // Calculate the beta force for fluid
      this->flow_control.calculate_beta(
        average_velocity,
        this->simulation_control->get_time_step(),
        this->simulation_control->get_iteration_number());

      Tensor<1, 3> beta_particle;
      if (this->simulation_parameters.flow_control.enable_beta_particle)
        {
          // Calculate the beta for particles and add it to force tensor g
          AssertThrow(
            dem_parameters.lagrangian_physical_properties
                .particle_type_number == 1,
            ExcMessage(std::string(
              "Beta force calculation for particles is not implemented for multiple particle types.")));

          double fluid_density =
            this->simulation_parameters.physical_properties_manager
              .get_density_scale();
          double particle_density =
            dem_parameters.lagrangian_physical_properties.density_particle[0];
          beta_particle =
            this->flow_control.get_beta_particles(fluid_density,
                                                  particle_density);
          g = dem_parameters.lagrangian_physical_properties.g + beta_particle;
        }

      // Showing results
      if (this->simulation_parameters.flow_control.verbosity ==
            Parameters::Verbosity::verbose &&
          this->simulation_control->get_iteration_number() > 0 &&
          this->this_mpi_process == 0)
        {
          announce_string(this->pcout, "Flow control summary");
          this->pcout << "Fluid space-average velocity: " << average_velocity
                      << std::endl;
          this->pcout << "Fluid beta force: "
                      << this->flow_control.get_beta()[flow_direction]
                      << std::endl;
          this->pcout << "Particle beta force: "
                      << beta_particle[flow_direction] << std::endl;
        }
    }
}


template <int dim, typename PropertiesIndex>
inline void
CFDDEMMatrixFree<dim,
                 PropertiesIndex>::sort_particles_into_subdomains_and_cells()
{
  this->particle_handler.sort_particles_into_subdomains_and_cells();

  // Exchange ghost particles
  this->particle_handler.exchange_ghost_particles(true);

  // Resize the displacement, force and torque containers only if the particles
  // have changed subdomains
  if (dem_action_manager->check_resize_containers())
    {
      unsigned int number_of_particles =
        this->particle_handler.get_max_local_particle_index();
      // Resize displacement container
      displacement.resize(number_of_particles);
      // Resize outcome containers
      contact_outcome.resize_interaction_containers(number_of_particles);
      MOI.resize(number_of_particles);

      // Updating moment of inertia container
      for (auto &particle : this->particle_handler)
        {
          auto particle_properties = particle.get_properties();
          MOI[particle.get_local_index()] =
            0.1 * particle_properties[PropertiesIndex::mass] *
            particle_properties[PropertiesIndex::dp] *
            particle_properties[PropertiesIndex::dp];
        }
    }

  // Always reset the displacement values since we are doing a search detection
  std::ranges::fill(displacement, 0.);
}

template <int dim, typename PropertiesIndex>
void
CFDDEMMatrixFree<dim, PropertiesIndex>::dem_iterator()
{
  const unsigned int counter = this->dem_simulation_control->get_iteration();
  const double dem_time_step = this->dem_simulation_control->get_time_step();

  // dem_contact_build carries out the particle-particle and particle-wall
  // broad and fine searches, sort_particles_into_subdomains_and_cells, and
  // exchange_ghost
  dem_contact_build();

  // Particle-particle contact force
  particle_particle_contact_force_object->calculate_particle_particle_contact(
    contact_manager.get_local_adjacent_particles(),
    contact_manager.get_ghost_adjacent_particles(),
    contact_manager.get_local_local_periodic_adjacent_particles(),
    contact_manager.get_local_ghost_periodic_adjacent_particles(),
    contact_manager.get_ghost_local_periodic_adjacent_particles(),
    dem_time_step,
    contact_outcome);

  // Particles-walls contact force:
  particle_wall_contact_force();

  // Integration of the temperature of the particles for the multiphysic DEM.
  if constexpr (DEM::has_thermal_properties<PropertiesIndex>)
    {
      integrate_temperature<dim, PropertiesIndex>(
        this->particle_handler,
        dem_time_step,
        contact_outcome.heat_transfer_rate);

      // Update the temperature of the walls of the grid for the next DEM
      // iteration. The counter first iteration starts at 1 so the time is given
      // by the previous time (of the cfd) plus the counter times the DEM time
      // step.
      set_wall_temperature_time(
        this->cfd_dem_simulation_parameters.dem_parameters.boundary_conditions,
        this->simulation_control->get_previous_time() +
          counter * dem_time_step);
    }

  // Add fluid-particle interaction force to the force container
  add_fluid_particle_interaction();

  // The cell average velocities and accelerations are updated
  // from the fully computed forces at step 0, but we do not use the
  // mobility status to disabled contacts at this step. The reason
  // is that the current mobility status are computed for the last
  // DEM time step (from the last CFD time step) are the force of
  // the fluid may have significantly changed the particulate
  // agitation.
  // Update the cell average velocities and accelerations
  sparse_contacts_object.update_average_velocities_acceleration(
    this->particle_handler, g, contact_outcome.force, dem_time_step);

  // Integration correction step (after force calculation).
  // Since the velocities are synchronized with the positions at the end of
  // every CFD time step (see synchronize_particle_velocities), the first DEM
  // sub-iteration of every CFD time step is an opening step, which lets the
  // scheme restart its staggering if it has one.
  if (this->dem_simulation_control->is_first_iteration())
    {
      integrator_object->integrate_start(this->particle_handler,
                                         g,
                                         dem_time_step,
                                         contact_outcome.torque,
                                         contact_outcome.force,
                                         MOI);
    }
  else
    {
      const auto parallel_triangulation =
        dynamic_cast<parallel::distributed::Triangulation<dim> *>(
          &*this->triangulation);
      integrator_object->integrate(this->particle_handler,
                                   g,
                                   dem_time_step,
                                   contact_outcome.torque,
                                   contact_outcome.force,
                                   MOI,
                                   *parallel_triangulation,
                                   sparse_contacts_object);
    }

  auto dem_current_time =
    (this->simulation_control->get_current_time()) + (dem_time_step * counter);

  // Log the contact statistics if the parameter is enabled
  if (dem_parameters.post_processing.particle_wall_collision_statistics)
    {
      log_collision_data<dim, PropertiesIndex>(
        dem_parameters,
        contact_manager.get_particle_wall_in_contact(),
        dem_current_time,
        ongoing_collision_log,
        collision_event_log);
    }

  dem_action_manager->reset_triggers();
}

template <int dim, typename PropertiesIndex>
void
CFDDEMMatrixFree<dim, PropertiesIndex>::synchronize_particle_velocities()
{
  const double dem_time_step = this->dem_simulation_control->get_time_step();

  // The particles have reached their final position for this CFD time step, but
  // their velocities are still lagging by half a DEM time step. The forces are
  // re-evaluated at this final position so that the closing half velocity step
  // can be applied. No contact search is carried out: the contact lists built
  // at the last DEM sub-iteration are exactly as valid here as they are for any
  // sub-iteration that does not trigger a search, and only the ghost particles
  // need to be updated.
  this->particle_handler.update_ghost_particles();

  // Particle-particle contact force
  particle_particle_contact_force_object->calculate_particle_particle_contact(
    contact_manager.get_local_adjacent_particles(),
    contact_manager.get_ghost_adjacent_particles(),
    contact_manager.get_local_local_periodic_adjacent_particles(),
    contact_manager.get_local_ghost_periodic_adjacent_particles(),
    contact_manager.get_ghost_local_periodic_adjacent_particles(),
    dem_time_step,
    contact_outcome);

  // Particles-walls contact force
  particle_wall_contact_force();

  // The heat transfer rate accumulated by the contact force objects is
  // discarded. The temperature is not integrated by the closing half step,
  // since it is not staggered and has already been advanced to the final time
  // by the last DEM sub-iteration. Leaving the container filled would leak
  // this heat transfer rate into the temperature integration of the next CFD
  // time step, which would then be counted twice.
  if constexpr (DEM::has_thermal_properties<PropertiesIndex>)
    std::ranges::fill(contact_outcome.heat_transfer_rate, 0.);

  // Add fluid-particle interaction force to the force container
  add_fluid_particle_interaction();

  const auto parallel_triangulation =
    dynamic_cast<parallel::distributed::Triangulation<dim> *>(
      &*this->triangulation);
  integrator_object->integrate_end(this->particle_handler,
                                   g,
                                   dem_time_step,
                                   contact_outcome.torque,
                                   contact_outcome.force,
                                   MOI,
                                   *parallel_triangulation,
                                   sparse_contacts_object);

  dem_action_manager->reset_triggers();
}

template <int dim, typename PropertiesIndex>
void
CFDDEMMatrixFree<dim, PropertiesIndex>::dem_contact_build()
{
  const unsigned int counter = this->dem_simulation_control->get_iteration();
  // If this is not the last DEM iteration before the next CFD iteration, check
  // if a contact detection step is necessary
  if (!this->dem_simulation_control->is_last_iteration())
    check_contact_detection_method(counter);

  // Otherwise, force a contact search at the last DEM iteration before a CFD
  // iteration to ensure that the particles are adequately located before
  // calculating the coupling between particle and fluid.
  else
    dem_action_manager->last_dem_of_cfddem_iteration_step();

  // Sort particles in cells
  if (dem_action_manager->check_contact_search())
    {
      this->pcout << "DEM contact search at dem step " << counter << std::endl;
      contact_search_counter++;

      // Execute periodic boundaries (if PBC enabled)
      periodic_boundaries_object.execute_particles_displacement(
        this->particle_handler, periodic_boundaries_cells_information);

      // Sort particles into subdomains and cells and reset the vectors that
      // the local particle if is their index
      sort_particles_into_subdomains_and_cells();

      // Identify the mobility status of particles (if ASC enabled)
      sparse_contacts_object.identify_mobility_status(
        *this->particle_projector.dof_handler,
        this->particle_handler,
        (*this->triangulation).n_active_cells(),
        this->mpi_communicator);

      // Execute broad search by filling containers of particle-particle
      // contact pair candidates and containers of particle-wall
      // contact pair candidates
      contact_manager.execute_particle_particle_broad_search(
        this->particle_handler, sparse_contacts_object);

      contact_manager.execute_particle_wall_broad_search(
        this->particle_handler,
        boundary_cell_object,
        dem_parameters.floating_walls,
        this->simulation_control->get_current_time(),
        sparse_contacts_object);

      // Update contacts, remove replicates and add new contact pairs
      // to the contact containers when particles are exchanged between
      // processors
      contact_manager.update_contacts();

      // Updates the iterators to particles in local-local contact
      // containers
      contact_manager.update_local_particles_in_cells(this->particle_handler);

      // Execute fine search by updating particle-particle contact
      // containers regards the neighborhood threshold
      contact_manager.execute_particle_particle_fine_search(
        neighborhood_threshold_squared);

      // Execute fine search by updating particle-wall contact containers
      // regards the neighborhood threshold
      contact_manager.execute_particle_wall_fine_search(
        dem_parameters.floating_walls,
        this->simulation_control->get_current_time(),
        neighborhood_threshold_squared);
    }
  else
    {
      this->particle_handler.update_ghost_particles();
    }
}

template <int dim, typename PropertiesIndex>
void
CFDDEMMatrixFree<dim, PropertiesIndex>::solve()
{
  this->computing_timer.enter_subsection("Read mesh, manifolds and particles");

  read_mesh_and_manifolds(
    *this->triangulation,
    this->cfd_dem_simulation_parameters.cfd_parameters.mesh,
    this->cfd_dem_simulation_parameters.cfd_parameters.manifolds_parameters,
    this->cfd_dem_simulation_parameters.cfd_parameters.restart_parameters
        .restart ||
      this->cfd_dem_simulation_parameters.void_fraction->read_dem,
    this->cfd_dem_simulation_parameters.cfd_parameters.boundary_conditions
      .periodic_boundaries);

  dem_setup_parameters();

  // Reading DEM start file information
  if (this->cfd_dem_simulation_parameters.void_fraction->read_dem == true &&
      !this->cfd_dem_simulation_parameters.cfd_parameters.restart_parameters
         .restart)
    read_dem();

  this->computing_timer.leave_subsection("Read mesh, manifolds and particles");

  this->setup_dofs();

  this->set_initial_condition(
    this->cfd_dem_simulation_parameters.cfd_parameters.initial_condition->type,
    this->cfd_dem_simulation_parameters.cfd_parameters.restart_parameters
      .restart);

  report_cell_size_to_particle_diameter_ratio(*this->triangulation,
                                              maximum_particle_diameter,
                                              this->pcout,
                                              this->mpi_communicator);

  if (this->cfd_dem_simulation_parameters.void_fraction->output_qcm)
    {
      this->particle_projector.write_qcm_quadrature_points(
        this->cfd_dem_simulation_parameters.cfd_parameters.simulation_control
          .output_folder,
        "qcm_quadrature_points",
        this->cfd_dem_simulation_parameters.cfd_parameters.simulation_control
          .group_files);
    }

  // Only needed if other physics apart from fluid dynamics are enabled.
  if (this->multiphysics->get_active_physics().size() > 1)
    this->update_multiphysics_time_average_solution();

  if (this->cfd_dem_simulation_parameters.cfd_parameters.restart_parameters
        .restart)
    dem_action_manager->restart_simulation();

  // Initialize the DEM parameters and generate the ghost particles
  initialize_dem_parameters();

  // Calculate first instance of void fraction and of the projected particle
  // temperature once particles are set up
  if (!dem_action_manager->check_restart_simulation())
    {
      this->particle_projector.initialize_void_fraction(
        this->simulation_control->get_current_time());
      this->particle_projector.calculate_particle_temperature_projection();
    }

  // Output the solution after initializing the void fraction
  if (!this->cfd_dem_simulation_parameters.cfd_parameters.restart_parameters
         .restart)
    {
      this->postprocess_fd(true);
      this->multiphysics->postprocess(true);
      if (this->simulation_control->is_output_iteration())
        this->write_output_results(*this->present_solution);
    }

  while (this->simulation_control->integrate())
    {
      this->simulation_control->print_progression(this->pcout);

      // We allow the physics to update their boundary conditions
      // according to their own parameters
      this->update_boundary_conditions();
      this->multiphysics->update_boundary_conditions();

      // Insert particle if needed
      insert_particles();

      this->dynamic_flow_control();

      if (!this->simulation_control->is_at_start())
        {
          this->refine_mesh();
        }

      // We calculate the void fraction and the particle-fluid interaction using
      // the particle projector.
      this->particle_projector.calculate_void_fraction(
        this->simulation_control->get_current_time());

      // Project the particle temperature onto the fluid mesh (thermal CFD-DEM
      // simulations only), so that the other physics see the particle
      // temperature of the current time step
      this->particle_projector.calculate_particle_temperature_projection();

      if (time_stepping_is_bdf(this->simulation_control->get_assembly_method()))
        {
          this->computing_timer.enter_subsection("Calculate time derivatives");

          this->calculate_time_derivative_previous_solutions();
          this->time_derivative_previous_solutions.update_ghost_values();
          this->system_operator->evaluate_time_derivative_previous_solutions(
            this->time_derivative_previous_solutions);
          this->evaluate_time_derivative_void_fraction();
          this->computing_timer.leave_subsection("Calculate time derivatives");

          this->computing_timer.enter_subsection("Calculate flow controller");
          if (this->simulation_parameters.flow_control.enable_flow_control)
            this->system_operator->update_beta_force(
              this->flow_control.get_beta());
          this->computing_timer.leave_subsection("Calculate flow controller");
        }


      this->computing_timer.enter_subsection(
        "Calculate particle-fluid forces projection");
      this->particle_projector.calculate_particle_fluid_forces_projection(
        this->cfd_dem_simulation_parameters.cfd_dem,
        *this->dof_handler,
        *this->present_solution,
        *this->previous_solutions,
        this->cfd_dem_simulation_parameters.dem_parameters
          .lagrangian_physical_properties.g,
        NavierStokesScratchData<dim>(
          this->simulation_control,
          this->simulation_parameters.physical_properties_manager,
          *this->fe,
          *this->cell_quadrature,
          *this->mapping,
          *this->face_quadrature));
      this->computing_timer.leave_subsection(
        "Calculate particle-fluid forces projection");


      // The base matrix-free operator is not aware of the various VANS
      // coupling terms. We must do a cast here to ensure that the operator is
      // of the right type.
      if (auto mf_operator = dynamic_cast<VANSOperator<dim, double> *>(
            this->system_operator.get()))
        {
          this->computing_timer.enter_subsection(
            "Prepare MF operator for VANS");

          mf_operator->compute_void_fraction(
            *this->particle_projector.dof_handler,
            this->particle_projector.void_fraction_solution,
            this->time_derivative_void_fraction);

          mf_operator->compute_particle_fluid_interaction(
            *this->particle_projector.fluid_force_on_particles_two_way_coupling
               .dof_handler,
            this->particle_projector.fluid_force_on_particles_two_way_coupling
              .particle_field_solution,
            *this->particle_projector.fluid_drag_on_particles.dof_handler,
            this->particle_projector.fluid_drag_on_particles
              .particle_field_solution,
            *this->particle_projector.particle_velocity.dof_handler,
            this->particle_projector.particle_velocity.particle_field_solution,
            *this->particle_projector.momentum_transfer_coefficient.dof_handler,
            this->particle_projector.momentum_transfer_coefficient
              .particle_field_solution);

          this->computing_timer.leave_subsection(
            "Prepare MF operator for VANS");
        }

      this->iterate();

      // Electromagnetic powers of the heat source of the particles, for the
      // energy balance of the particles calculated after the DEM iterations.
      // They stay zero when the electromagnetics are not solved.
      [[maybe_unused]] ParticleElectromagneticPowers
        particle_electromagnetic_powers;

      // Heat sources of the particles (thermal CFD-DEM simulations only). They
      // are calculated once per CFD time step and added to the heat source
      // term of the particles, which is reset first. The power dissipated by
      // the electromagnetic fields is given to the particles at every time
      // step, even when the electromagnetic fields were not solved again, since
      // the particles have moved and heated.
      if constexpr (DEM::has_thermal_properties<PropertiesIndex>)
        {
          for (auto &particle : this->particle_handler)
            particle.get_properties()[PropertiesIndex::heat_source_term] = 0.;

          if (this->simulation_parameters.multiphysics.electromagnetics)
            {
              TimerOutput::Scope t(
                this->computing_timer,
                "Calculate particle electromagnetic heat source");

              const Parameters::Dimensionality &dimensionality =
                this->simulation_parameters.dimensionality;

              particle_electromagnetic_powers =
                this->particle_projector
                  .calculate_particle_electromagnetic_heat_source(
                    this->multiphysics->get_dof_handler(
                      PhysicsID::electromagnetics),
                    this->multiphysics->get_solution(
                      PhysicsID::electromagnetics),
                    this->simulation_parameters.physical_properties_manager,
                    dimensionality.electromagnetic_angular_frequency(
                      this->simulation_parameters.multiphysics
                        .time_harmonic_maxwell_parameters
                        .electromagnetic_frequency),
                    dimensionality.vacuum_permittivity(),
                    dimensionality.vacuum_permeability());
            }
        }

      // Thermal energy of the particles before the DEM iterations, for the
      // energy balance calculated after them. The variable needs to be declared
      // here to be in scope for the energy balance calculation after the DEM
      // iterations.
      [[maybe_unused]] double particle_thermal_energy_before_dem = 0.;
      if constexpr (DEM::has_thermal_properties<PropertiesIndex>)
        {
          if (this->simulation_parameters.post_processing
                .calculate_particle_energy_balance)
            particle_thermal_energy_before_dem =
              DEM::calculate_granular_statistics<
                dim,
                PropertiesIndex,
                DEM::dem_statistic_variable::thermal_energy>(
                this->particle_handler, this->mpi_communicator)
                .total;
        }

      // DEM iterations
      {
        announce_string(this->pcout, "DEM");
        TimerOutput::Scope t(this->computing_timer, "DEM_Iterator");

        // Make alias reference to improve readability
        const auto &cfd_dem_prm = this->cfd_dem_simulation_parameters.cfd_dem;

        // Create a simulation control object for the dem iterations
        dem_simulation_control = std::make_shared<SubSimulationControlDEM>(
          cfd_dem_prm.dem_iteration_control,
          this->simulation_control->get_time_step(),
          cfd_dem_prm.coupling_frequency,
          rayleigh_time_step,
          cfd_dem_prm.fraction_of_rayleigh_time);

        // First DEM iteration of the CFD iteration
        dem_action_manager->first_dem_of_cfddem_iteration_step();

        // Load balancing if needed
        load_balance();

        // Update DEM time step when the simulation uses adaptive time-stepping
        if (this->simulation_control->is_adaptive_time_stepping())
          report_rayleigh_time_ratio();

        contact_search_counter = 0;
        while (dem_simulation_control->iterate())
          {
            // dem_iterator carries out the particle-particle and
            // particle_wall force calculations, integration and
            // update_ghost
            dem_iterator();
          }

        // Closing step of the integration scheme. It brings the velocities of
        // the particles to the end of the CFD time step, at which their
        // positions already are.
        synchronize_particle_velocities();

        this->pcout << "Finished " << dem_simulation_control->get_iteration()
                    << " DEM iterations" << std::endl;
      }

      contact_search_total_number += contact_search_counter;

      // Energy balance of the particles over the DEM iterations
      if constexpr (DEM::has_thermal_properties<PropertiesIndex>)
        {
          if (this->simulation_parameters.post_processing
                .calculate_particle_energy_balance)
            this->postprocess_particle_energy_balance(
              particle_electromagnetic_powers,
              particle_thermal_energy_before_dem);
        }

      this->postprocess(false);
      this->postprocess_cfd_dem();
      this->finish_time_step_fd();

      if (this->cfd_dem_simulation_parameters.cfd_dem.particle_statistics)
        report_particle_statistics();
    }

  // Write particle-wall collision statistics file if enabled
  // if (dem_parameters.post_processing.particle_wall_collision_statistics)
  // write_collision_stats(dem_parameters,
  //                        collision_event_log,
  //                        this->mpi_communicator);
  if (this->simulation_parameters.timer.type == Parameters::Timer::Type::end)
    this->print_mg_setup_times();

  this->finish_simulation();
}

// Pre-compile the 2D and 3D CFD-DEM matrix-free solver
template class CFDDEMMatrixFree<2, DEM::CFDDEMProperties::PropertiesIndex>;
template class CFDDEMMatrixFree<3, DEM::CFDDEMProperties::PropertiesIndex>;
template class CFDDEMMatrixFree<2, DEM::CFDDEMMPProperties::PropertiesIndex>;
template class CFDDEMMatrixFree<3, DEM::CFDDEMMPProperties::PropertiesIndex>;
