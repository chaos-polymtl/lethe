// SPDX-FileCopyrightText: Copyright (c) 2021-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/lethe_grid_tools.h>
#include <core/pvd_handler.h>
#include <core/solutions_output.h>
#include <core/vector.h>

#include <solvers/time_harmonic_maxwell_scratch_data.h>

#include <fem-dem/particle_projector.h>
#include <fem-dem/quadrature_points_data_out.h>
#include <fem-dem/vans_assemblers.h>

#include <deal.II/base/timer.h>

#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_values.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_tools.h>

#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/sparsity_tools.h>
#include <deal.II/lac/trilinos_solver.h>

#include <deal.II/numerics/vector_tools.h>

#include <type_traits>

using namespace dealii;

template <int dim, int n_components, int component_start>
void
ParticleFieldQCM<dim, n_components, component_start>::setup_dofs()
{
  // Get a constant copy of the communicator since it is used extensively to
  // establish the void fraction vectors
  const MPI_Comm mpi_communicator = dof_handler->get_mpi_communicator();

  dof_handler->distribute_dofs(*fe);
  if (multigrid_level_dofs_required)
    dof_handler->distribute_mg_dofs();
  locally_owned_dofs = dof_handler->locally_owned_dofs();

  locally_relevant_dofs = DoFTools::extract_locally_relevant_dofs(*dof_handler);

  // deal.II vector that will also hold the solution
  this->particle_field_solution.reinit(dof_handler->locally_owned_dofs(),
                                       DoFTools::extract_locally_active_dofs(
                                         *dof_handler),
                                       mpi_communicator);

  // Force the vector to zero after the reinit.
  particle_field_solution = 0;

  particle_field_constraints.clear();
  particle_field_constraints.reinit(locally_owned_dofs, locally_relevant_dofs);
  DoFTools::make_hanging_node_constraints(*dof_handler,
                                          particle_field_constraints);

  particle_field_constraints.close();

  // The particle field matrix sparsity pattern is always a block diagonal
  // matrix meaning that the components of the particle fields are never coupled
  // with one another. We can enforce this directly inside the sparsity pattern.
  // This makes it significantly cheaper to solve the linear systems associated
  // with the projection.
  Table<2, DoFTools::Coupling> coupling_table(n_components, n_components);
  for (int i = 0; i < n_components; ++i)
    for (int j = 0; j < n_components; ++j)
      {
        if (i != j)
          coupling_table[i][j] = DoFTools::Coupling::none;
        else
          coupling_table[i][j] = DoFTools::Coupling::always;
      }

  DynamicSparsityPattern dsp(locally_relevant_dofs);
  DoFTools::make_sparsity_pattern(
    *dof_handler, coupling_table, dsp, particle_field_constraints, false);

  SparsityTools::distribute_sparsity_pattern(dsp,
                                             locally_owned_dofs,
                                             mpi_communicator,
                                             locally_relevant_dofs);

  system_matrix.reinit(locally_owned_dofs,
                       locally_owned_dofs,
                       dsp,
                       mpi_communicator);


  system_rhs.reinit(locally_owned_dofs,
                    locally_relevant_dofs,
                    mpi_communicator);

  // Since we have reset the entire matrix, it now requires assembly;
  matrix_requires_assembly = true;
}

template <int dim, typename PropertiesIndex>
void
ParticleProjector<dim, PropertiesIndex>::setup_dofs()
{
  // First we setup the dofs related to the void fraction

  // Get a constant copy of the communicator since it is used extensively to
  // establish the void fraction vectors
  const MPI_Comm mpi_communicator = dof_handler->get_mpi_communicator();

  dof_handler->distribute_dofs(*fe);
  if (multigrid_level_dofs_required)
    dof_handler->distribute_mg_dofs();
  locally_owned_dofs = dof_handler->locally_owned_dofs();

  locally_relevant_dofs = DoFTools::extract_locally_relevant_dofs(*dof_handler);

  void_fraction_constraints.clear();
  void_fraction_constraints.reinit(locally_owned_dofs, locally_relevant_dofs);
  DoFTools::make_hanging_node_constraints(*dof_handler,
                                          void_fraction_constraints);

  void_fraction_constraints.close();

  this->void_fraction_locally_relevant->reinit(locally_owned_dofs,
                                               locally_relevant_dofs,
                                               mpi_communicator);

  this->previous_void_fraction->resize(maximum_number_of_previous_solutions());

  // Initialize vector of previous solutions for the void fraction
  for (auto &solution : *this->previous_void_fraction)
    {
      solution.reinit(this->locally_owned_dofs,
                      this->locally_relevant_dofs,
                      this->triangulation->get_mpi_communicator());
    }

  void_fraction_locally_owned.reinit(
    locally_owned_dofs, this->triangulation->get_mpi_communicator());

  // deal.II vector that will also hold the solution
  this->void_fraction_solution.reinit(
    dof_handler->locally_owned_dofs(),
    DoFTools::extract_locally_active_dofs(*dof_handler),
    this->triangulation->get_mpi_communicator());

  this->void_fraction_previous_solution.resize(
    maximum_number_of_previous_solutions());
  // Initialize vector of previous solutions for the void fraction
  for (auto &solution : this->void_fraction_previous_solution)
    {
      solution.reinit(dof_handler->locally_owned_dofs(),
                      DoFTools::extract_locally_active_dofs(*dof_handler),
                      this->triangulation->get_mpi_communicator());
    }

  DynamicSparsityPattern dsp(locally_relevant_dofs);
  DoFTools::make_sparsity_pattern(*dof_handler,
                                  dsp,
                                  void_fraction_constraints,
                                  false);

  SparsityTools::distribute_sparsity_pattern(
    dsp,
    locally_owned_dofs,
    this->triangulation->get_mpi_communicator(),
    locally_relevant_dofs);

  system_matrix_void_fraction.reinit(
    locally_owned_dofs,
    locally_owned_dofs,
    dsp,
    this->triangulation->get_mpi_communicator());


  system_rhs_void_fraction.reinit(locally_owned_dofs,
                                  this->triangulation->get_mpi_communicator());


  // Vertices to cell mapping
  LetheGridTools::vertices_cell_mapping(*this->dof_handler, vertices_to_cell);

  // TODO BB both these fields are always set-up even if they are not used. This
  // is ok since this will just take a little bit of extra memory. If this
  // becomes an issue, we can enable/disable their allocation with an additional
  // bool parameter inside the CFD-DEM parameters.
  fluid_force_on_particles_two_way_coupling.setup_dofs();
  fluid_drag_on_particles.setup_dofs();
  particle_velocity.setup_dofs();
  momentum_transfer_coefficient.setup_dofs();

  // Only allocate the particle temperature field in thermal CFD-DEM
  // simulations (solver type = dem_mp)
  if constexpr (DEM::has_thermal_properties<PropertiesIndex>)
    {
      particle_temperature.setup_dofs();

      // The particle temperature is provided to the multiphysics interface,
      // so we need to ensure the solution vector is reinitialized with the
      // correct locally relevant dofs.
      particle_temperature_locally_relevant->reinit(
        particle_temperature.locally_owned_dofs,
        particle_temperature.locally_relevant_dofs,
        mpi_communicator);
    }
}


template <int dim, typename PropertiesIndex>
void
ParticleProjector<dim, PropertiesIndex>::setup_constraints(
  const BoundaryConditions::FluidDynamicsBoundaryConditions<dim>
    &boundary_conditions)
{
  has_periodic_boundaries = false;
  // Define constraints for periodic boundary conditions
  void_fraction_constraints.clear();
  void_fraction_constraints.reinit(dof_handler->locally_owned_dofs(),
                                   locally_relevant_dofs);
  DoFTools::make_hanging_node_constraints(*dof_handler,
                                          void_fraction_constraints);


  for (auto const &[id, type] : boundary_conditions.type)
    {
      if (type == BoundaryConditions::FluidDynamicsBoundaryType::periodic)
        {
          const auto &periodic_boundary =
            boundary_conditions.periodic_boundaries.at(id);
          cfd_periodic_directions[id] = periodic_boundary.direction;
          DoFTools::make_periodicity_constraints(
            *this->dof_handler,
            id,
            periodic_boundary.neighbor_id,
            periodic_boundary.direction,
            this->void_fraction_constraints);

          has_periodic_boundaries = true;

          // Get periodic offset if void fraction method is qcm or spm
          if (this->void_fraction_parameters->mode ==
                Parameters::VoidFractionMode::qcm ||
              this->void_fraction_parameters->mode ==
                Parameters::VoidFractionMode::spm)
            {
              cfd_periodic_offsets[id] = this->get_periodic_offset_distance(id);
            }
        }
    }
  void_fraction_constraints.close();

  AssertThrow(
    has_periodic_boundaries == false ||
      (void_fraction_parameters->project_particle_velocity == false &&
       !DEM::has_thermal_properties<PropertiesIndex>),
    ExcMessage(
      "The projection of the particle velocity, and the projection of the particle temperature done in thermal CFD-DEM simulations (solver type = dem_mp), are currently not supported for periodic boundary conditions"));


  // Reinit system matrix
  DynamicSparsityPattern dsp(locally_relevant_dofs);
  DoFTools::make_sparsity_pattern(*dof_handler,
                                  dsp,
                                  void_fraction_constraints,
                                  false);

  SparsityTools::distribute_sparsity_pattern(
    dsp,
    locally_owned_dofs,
    this->triangulation->get_mpi_communicator(),
    locally_relevant_dofs);

  system_matrix_void_fraction.reinit(
    locally_owned_dofs,
    locally_owned_dofs,
    dsp,
    this->triangulation->get_mpi_communicator());

  if (has_periodic_boundaries)
    LetheGridTools::vertices_cell_mapping_with_periodic_boundaries(
      *this->dof_handler, this->vertices_to_periodic_cell);
}


template <int dim, typename PropertiesIndex>
void
ParticleProjector<dim, PropertiesIndex>::calculate_void_fraction(
  const double time)
{
  announce_string(this->pcout, "Void Fraction");

  if (void_fraction_parameters->mode == Parameters::VoidFractionMode::function)
    {
      calculate_void_fraction_function(time);
      // If its a function, no need to solve a linear system of equations so
      // return.
      return;
    }
  // The void fraction is established using a particle handler.
  // A right-hand side and a linear system of equation are assembled and then
  // solved. The resulting solution yields the nodal values of the void
  // fraction.
  if (void_fraction_parameters->mode == Parameters::VoidFractionMode::pcm)
    {
      calculate_void_fraction_particle_centered_method();
    }
  else if (void_fraction_parameters->mode == Parameters::VoidFractionMode::qcm)
    {
      calculate_void_fraction_quadrature_centered_method();
      particle_have_been_projected = true;
    }
  else if (void_fraction_parameters->mode == Parameters::VoidFractionMode::spm)
    {
      calculate_void_fraction_satellite_point_method();
    }

  solve_linear_system_and_update_solution();

  if (void_fraction_parameters->project_particle_velocity)
    {
      calculate_field_projection(particle_velocity);
    }
}

template <int dim, typename PropertiesIndex>
void
ParticleProjector<dim,
                  PropertiesIndex>::calculate_particle_temperature_projection()
{
  // Only the particles of thermal CFD-DEM simulations (solver type = dem_mp)
  // carry a temperature
  if constexpr (DEM::has_thermal_properties<PropertiesIndex>)
    {
      calculate_field_projection(particle_temperature);

// Transfer the particle temperature solution to the multiphysics interface
// vector. This is needed since the multiphysics interface uses a different
// vector type than the one used in the particle projector depending on the
// build configuration.
#ifndef LETHE_USE_LDV
      GlobalVectorType temporary_solution_vector(
        particle_temperature.locally_owned_dofs,
        particle_temperature.dof_handler->get_mpi_communicator());

      convert_vector_dealii_to_trilinos(
        temporary_solution_vector,
        particle_temperature.particle_field_solution);

      *particle_temperature_locally_relevant = temporary_solution_vector;
#else
      particle_temperature_locally_relevant->copy_locally_owned_data_from(
        particle_temperature.particle_field_solution);
      particle_temperature_locally_relevant->update_ghost_values();
#endif
    }
}


template <int dim, typename PropertiesIndex>
void
ParticleProjector<dim, PropertiesIndex>::calculate_void_fraction_function(
  const double time)
{
  // The current time of the function is set for time-dependant functions
  void_fraction_parameters->void_fraction.set_time(time);

  // The function is directly interpolated at the nodes.
  // This is not an L2 projection, but a direct evaluation.
  // This may lead to some issues on coarses meshes if a high-order
  // interpolation (>FE_Q(1)) is used.
  VectorTools::interpolate(*mapping,
                           *this->dof_handler,
                           void_fraction_parameters->void_fraction,
                           void_fraction_locally_owned);

  // Propagate ghost values
  *this->void_fraction_locally_relevant = void_fraction_locally_owned;

#ifndef LETHE_USE_LDV
  // Perform copy between two vector types to ensure there is a deal.II vector
  convert_vector_trilinos_to_dealii(this->void_fraction_solution,
                                    *this->void_fraction_locally_relevant);
  void_fraction_solution.update_ghost_values();
#else
  void_fraction_solution = *this->void_fraction_locally_relevant;
#endif
}

template <int dim, typename PropertiesIndex>
void
ParticleProjector<dim, PropertiesIndex>::
  calculate_void_fraction_particle_centered_method()
{
  FEValues<dim> fe_values_void_fraction(*mapping,
                                        *fe,
                                        *quadrature,
                                        update_values | update_JxW_values |
                                          update_gradients);

  const unsigned int dofs_per_cell = fe->dofs_per_cell;
  const unsigned int n_q_points    = quadrature->size();
  FullMatrix<double> local_matrix_void_fraction(dofs_per_cell, dofs_per_cell);
  Vector<double>     local_rhs_void_fraction(dofs_per_cell);
  std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);
  std::vector<double>                  phi_vf(dofs_per_cell);
  std::vector<Tensor<1, dim>>          grad_phi_vf(dofs_per_cell);

  system_rhs_void_fraction    = 0;
  system_matrix_void_fraction = 0;

  for (const auto &cell : this->dof_handler->active_cell_iterators())
    {
      if (cell->is_locally_owned())
        {
          fe_values_void_fraction.reinit(cell);

          local_matrix_void_fraction = 0;
          local_rhs_void_fraction    = 0;

          double solid_volume_in_cell = 0;

          // Loop over particles in cell
          // Begin and end iterator for particles in cell
          const auto pic = particle_handler->particles_in_cell(cell);
          for (auto &particle : pic)
            {
              auto particle_properties = particle.get_properties();
              if constexpr (dim == 2)
                {
                  solid_volume_in_cell +=
                    M_PI * 0.25 *
                    Utilities::fixed_power<2>(
                      particle_properties[PropertiesIndex::dp]);
                }
              if constexpr (dim == 3)
                {
                  solid_volume_in_cell +=
                    M_PI * 1. / 6. *
                    Utilities::fixed_power<3>(
                      particle_properties[PropertiesIndex::dp]);
                }
            }
          double cell_volume = cell->measure();

          // Calculate cell void fraction
          double cell_void_fraction =
            (cell_volume - solid_volume_in_cell) / cell_volume;

          for (unsigned int q = 0; q < n_q_points; ++q)
            {
              const double JxW = fe_values_void_fraction.JxW(q);

              for (unsigned int k = 0; k < dofs_per_cell; ++k)
                {
                  phi_vf[k]      = fe_values_void_fraction.shape_value(k, q);
                  grad_phi_vf[k] = fe_values_void_fraction.shape_grad(k, q);
                }
              for (unsigned int i = 0; i < dofs_per_cell; ++i)
                {
                  // Assemble L2 projection
                  // Matrix assembly
                  for (unsigned int j = 0; j < dofs_per_cell; ++j)
                    {
                      local_matrix_void_fraction(i, j) +=
                        (phi_vf[j] * phi_vf[i] + this->l2_smoothing_factor *
                                                   grad_phi_vf[j] *
                                                   grad_phi_vf[i]) *
                        JxW;
                    }
                  local_rhs_void_fraction(i) +=
                    phi_vf[i] * cell_void_fraction * JxW;
                }
            }
          cell->get_dof_indices(local_dof_indices);
          void_fraction_constraints.distribute_local_to_global(
            local_matrix_void_fraction,
            local_rhs_void_fraction,
            local_dof_indices,
            system_matrix_void_fraction,
            system_rhs_void_fraction);
        }
    }
  system_matrix_void_fraction.compress(VectorOperation::add);
  system_rhs_void_fraction.compress(VectorOperation::add);
}

template <int dim, typename PropertiesIndex>
void
ParticleProjector<dim, PropertiesIndex>::
  calculate_void_fraction_satellite_point_method()
{
  FEValues<dim> fe_values_void_fraction(*mapping,
                                        *fe,
                                        *quadrature,
                                        update_values | update_JxW_values |
                                          update_gradients);

  const unsigned int dofs_per_cell = fe->dofs_per_cell;
  const unsigned int n_q_points    = quadrature->size();
  FullMatrix<double> local_matrix_void_fraction(dofs_per_cell, dofs_per_cell);
  Vector<double>     local_rhs_void_fraction(dofs_per_cell);
  std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);
  std::vector<double>                  phi_vf(dofs_per_cell);
  std::vector<Tensor<1, dim>>          grad_phi_vf(dofs_per_cell);

  system_rhs_void_fraction    = 0;
  system_matrix_void_fraction = 0;

  // Creation of reference sphere and components required for mapping into
  // individual particles. This calculation is done once and cached
  // since it requires creating a triangulation and quadrature points which
  // would prohibitively expensive to do for each individual particle.
  //-------------------------------------------------------------------------
  QGauss<dim>        quadrature_particle(1);
  Triangulation<dim> particle_triangulation;
  Point<dim>         center;

  // Reference particle with radius 1
  GridGenerator::hyper_ball(particle_triangulation, center, 1);
  particle_triangulation.refine_global(
    void_fraction_parameters->particle_refinement_factor);

  DoFHandler<dim> dof_handler_particle(particle_triangulation);

  FEValues<dim> fe_values_particle(*mapping,
                                   *fe,
                                   quadrature_particle,
                                   update_JxW_values |
                                     update_quadrature_points);

  dof_handler_particle.distribute_dofs(*fe);

  std::vector<Point<dim>> reference_quadrature_location(
    quadrature_particle.size() *
    particle_triangulation.n_global_active_cells());

  std::vector<double> reference_quadrature_weights(
    quadrature_particle.size() *
    particle_triangulation.n_global_active_cells());

  std::vector<Point<dim>> quadrature_particle_location(
    quadrature_particle.size() *
    particle_triangulation.n_global_active_cells());

  std::vector<double> quadrature_particle_weights(
    quadrature_particle.size() *
    particle_triangulation.n_global_active_cells());

  unsigned int n = 0;
  for (const auto &particle_cell : dof_handler_particle.active_cell_iterators())
    {
      fe_values_particle.reinit(particle_cell);
      for (unsigned int q = 0; q < quadrature_particle.size(); ++q)
        {
          reference_quadrature_weights[n] =
            (M_PI * Utilities::fixed_power<dim>(2.0) / (2.0 * dim)) /
            reference_quadrature_weights.size();
          reference_quadrature_location[n] =
            fe_values_particle.quadrature_point(q);
          n++;
        }
    }
  //-------------------------------------------------------------------------
  // At this stage, everything related to the reference particle has been
  // correctly pre-calculated and stored. Now we assemble the system using
  // the satellite point method to calculate the void fraction adequately.

  for (const auto &cell : this->dof_handler->active_cell_iterators())
    {
      if (cell->is_locally_owned())
        {
          fe_values_void_fraction.reinit(cell);

          local_matrix_void_fraction = 0;
          local_rhs_void_fraction    = 0;

          double solid_volume_in_cell = 0;

          // Active neighbors include the current cell as well
          auto active_neighbors =
            LetheGridTools::find_cells_around_cell<dim>(vertices_to_cell, cell);

          for (unsigned int m = 0; m < active_neighbors.size(); m++)
            {
              // Loop over particles in cell
              // Begin and end iterator for particles in cell
              const auto pic =
                particle_handler->particles_in_cell(active_neighbors[m]);
              for (auto &particle : pic)
                {
                  auto particle_properties = particle.get_properties();
                  auto particle_location   = particle.get_location();

                  // Translation factor used to translate the reference sphere
                  // location and size to those of the particles. Usually, we
                  // take it as the radius of every individual particle. This
                  // makes our method valid for different particle
                  // distribution.
                  double translational_factor =
                    particle_properties[PropertiesIndex::dp] * 0.5;

                  // Resize and translate the reference sphere
                  // to the particle size and position according the volume
                  // ratio between sphere and particle.
                  for (unsigned int l = 0;
                       l < reference_quadrature_location.size();
                       ++l)
                    {
                      // For example, in 3D V_particle/V_sphere =
                      // r_particle³/r_sphere³ and since r_sphere is always 1,
                      // then V_particle/V_sphere = r_particle³. Therefore,
                      // V_particle = r_particle³ * V_sphere.
                      quadrature_particle_weights[l] =
                        Utilities::fixed_power<dim>(translational_factor) *
                        reference_quadrature_weights[l];

                      // Here, we translate the position of the reference
                      // sphere into the position of the particle, but for
                      // this we have to shrink or expand the size of the
                      // reference sphere to be equal to the size of the
                      // particle as the location of the quadrature points is
                      // affected by the size by multiplying with the
                      // particle's radius. We then translate by taking the
                      // translational vector between the reference sphere
                      // center and the particle's center. This translates
                      // directly into the translational vector being the
                      // particle's position as the reference sphere is always
                      // located at (0,0) in 2D or (0,0,0) in 3D.
                      quadrature_particle_location[l] =
                        (translational_factor *
                         reference_quadrature_location[l]) +
                        particle_location;

                      if (cell->point_inside(quadrature_particle_location[l]))
                        solid_volume_in_cell += quadrature_particle_weights[l];
                    }
                }
            }

          // Same steps for the periodic neighbors with particle location
          // correction
          auto active_periodic_neighbors =
            LetheGridTools::find_cells_around_cell<dim>(
              vertices_to_periodic_cell, cell);

          for (unsigned int m = 0; m < active_periodic_neighbors.size(); m++)
            {
              const auto pic = particle_handler->particles_in_cell(
                active_periodic_neighbors[m]);
              for (auto &particle : pic)
                {
                  auto particle_properties = particle.get_properties();

                  unsigned int   neighbor_dir    = 0;
                  Tensor<1, dim> neighbor_offset = Tensor<1, dim>();
                  for (const auto &[bid, d] : cfd_periodic_directions)
                    {
                      if (std::abs(active_periodic_neighbors[m]->center()[d] -
                                   cell->center()[d]) > cell->diameter())
                        {
                          neighbor_dir    = d;
                          neighbor_offset = cfd_periodic_offsets.at(bid);
                          break;
                        }
                    }

                  const Point<dim> particle_location =
                    (active_periodic_neighbors[m]->center()[neighbor_dir] >
                     cell->center()[neighbor_dir]) ?
                      particle.get_location() - neighbor_offset :
                      particle.get_location() + neighbor_offset;

                  double translational_factor =
                    particle_properties[PropertiesIndex::dp] * 0.5;

                  for (unsigned int l = 0;
                       l < reference_quadrature_location.size();
                       ++l)
                    {
                      quadrature_particle_weights[l] =
                        Utilities::fixed_power<dim>(translational_factor) *
                        reference_quadrature_weights[l];

                      quadrature_particle_location[l] =
                        (translational_factor *
                         reference_quadrature_location[l]) +
                        particle_location;

                      if (cell->point_inside(quadrature_particle_location[l]))
                        solid_volume_in_cell += quadrature_particle_weights[l];
                    }
                }
            }

          double cell_volume = cell->measure();

          // Calculate cell void fraction
          double cell_void_fraction =
            (cell_volume - solid_volume_in_cell) / cell_volume;

          for (unsigned int q = 0; q < n_q_points; ++q)
            {
              for (unsigned int k = 0; k < dofs_per_cell; ++k)
                {
                  phi_vf[k]      = fe_values_void_fraction.shape_value(k, q);
                  grad_phi_vf[k] = fe_values_void_fraction.shape_grad(k, q);
                }
              for (unsigned int i = 0; i < dofs_per_cell; ++i)
                {
                  // Matrix assembly
                  for (unsigned int j = 0; j < dofs_per_cell; ++j)
                    {
                      local_matrix_void_fraction(i, j) +=
                        (phi_vf[j] * phi_vf[i]) *
                          fe_values_void_fraction.JxW(q) +
                        (this->l2_smoothing_factor * grad_phi_vf[j] *
                         grad_phi_vf[i] * fe_values_void_fraction.JxW(q));
                    }
                  local_rhs_void_fraction(i) += phi_vf[i] * cell_void_fraction *
                                                fe_values_void_fraction.JxW(q);
                }
            }
          cell->get_dof_indices(local_dof_indices);
          void_fraction_constraints.distribute_local_to_global(
            local_matrix_void_fraction,
            local_rhs_void_fraction,
            local_dof_indices,
            system_matrix_void_fraction,
            system_rhs_void_fraction);
        }
    }

  system_matrix_void_fraction.compress(VectorOperation::add);
  system_rhs_void_fraction.compress(VectorOperation::add);
}

template <int dim, typename PropertiesIndex>
void
ParticleProjector<dim, PropertiesIndex>::
  calculate_void_fraction_quadrature_centered_method()
{
  switch (void_fraction_parameters->qcm_filter_type)
    {
      case Parameters::QCMFilterType::spherical:
        calculate_void_fraction_qcm_impl<
          Parameters::QCMFilterType::spherical>();
        break;
      case Parameters::QCMFilterType::gaussian:
        calculate_void_fraction_qcm_impl<Parameters::QCMFilterType::gaussian>();
        break;
      case Parameters::QCMFilterType::wendland_c2:
        calculate_void_fraction_qcm_impl<
          Parameters::QCMFilterType::wendland_c2>();
        break;
      default:
        AssertThrow(false,
                    ExcMessage("Unhandled QCMFilterType in QCM dispatcher."));
    }
}

template <int dim, typename PropertiesIndex>
template <Parameters::QCMFilterType filter_type>
void
ParticleProjector<dim, PropertiesIndex>::calculate_void_fraction_qcm_impl()
{
  FEValues<dim> fe_values_void_fraction(*mapping,
                                        *fe,
                                        *quadrature,
                                        update_values |
                                          update_quadrature_points |
                                          update_JxW_values | update_gradients);

  const unsigned int                   dofs_per_cell = this->fe->dofs_per_cell;
  std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);
  const unsigned int                   n_q_points = quadrature->size();
  FullMatrix<double>  local_matrix_void_fraction(dofs_per_cell, dofs_per_cell);
  Vector<double>      local_rhs_void_fraction(dofs_per_cell);
  std::vector<double> phi_vf(dofs_per_cell);
  std::vector<Tensor<1, dim>> grad_phi_vf(dofs_per_cell);

  // QCM filter characteristic length. For the spherical filter this is the
  // averaging-sphere radius; for the gaussian filter it is the standard
  // deviation sigma; for the wendland_c2 filter it is the support radius H.
  // The same parameter (qcm_smoothing_length) supplies it in all cases.
  double filter_length = 0.0;
  double solid_fraction_in_kernel;
  double quadrature_void_fraction;
  double qcm_smoothing_length = void_fraction_parameters->qcm_smoothing_length;

  // If the filter length is user-defined via qcm_smoothing_length, it is
  // calculated from it once; otherwise, it must be recomputed from each cell
  // measure while looping over the cells.
  bool calculate_filter_length_from_cell = true;
  if (qcm_smoothing_length > 1e-16)
    {
      filter_length                     = 0.5 * qcm_smoothing_length;
      calculate_filter_length_from_cell = false;
    }

  system_rhs_void_fraction    = 0;
  system_matrix_void_fraction = 0;

  // Clear all contributions of particles from the previous time step
  for (const auto &cell : dof_handler->active_cell_iterators())
    {
      if (cell->is_locally_owned())
        {
          const auto pic = particle_handler->particles_in_cell(cell);

          for (auto &particle : pic)
            {
              auto particle_properties = particle.get_properties();

              particle_properties[PropertiesIndex::volumetric_contribution] = 0;
            }
        }
    }

  // Determine the new volumetric contributions of the particles necessary
  // for void fraction calculation
  for (const auto &cell : dof_handler->active_cell_iterators())
    {
      if (cell->is_locally_owned())
        {
          fe_values_void_fraction.reinit(cell);

          // Active neighbors include the current cell as well
          auto active_neighbors =
            LetheGridTools::find_cells_around_cell<dim>(vertices_to_cell, cell);

          auto active_periodic_neighbors =
            LetheGridTools::find_cells_around_cell<dim>(
              vertices_to_periodic_cell, cell);

          // Arrays of real locations and of JxW values for the quadrature
          // points
          std::vector<std::vector<Point<dim>>>
            neighbor_quadrature_point_location(
              active_neighbors.size(), std::vector<Point<dim>>(n_q_points));
          std::vector<std::vector<double>> neighbor_JxW(
            active_neighbors.size(), std::vector<double>(n_q_points));

          for (unsigned int m = 0; m < active_neighbors.size(); m++)
            {
              fe_values_void_fraction.reinit(active_neighbors[m]);

              neighbor_quadrature_point_location[m] =
                fe_values_void_fraction.get_quadrature_points();
              neighbor_JxW[m] = fe_values_void_fraction.get_JxW_values();
            }

          // Arrays of real locations and of JxW values for the periodic
          // neighbor quadrature points
          std::vector<std::vector<Point<dim>>>
            periodic_neighbor_quadrature_point_location(
              active_periodic_neighbors.size(),
              std::vector<Point<dim>>(n_q_points));
          std::vector<std::vector<double>> periodic_neighbor_JxW(
            active_periodic_neighbors.size(), std::vector<double>(n_q_points));

          for (unsigned int m = 0; m < active_periodic_neighbors.size(); m++)
            {
              fe_values_void_fraction.reinit(active_periodic_neighbors[m]);

              periodic_neighbor_quadrature_point_location[m] =
                fe_values_void_fraction.get_quadrature_points();
              periodic_neighbor_JxW[m] =
                fe_values_void_fraction.get_JxW_values();
            }

          // Loop over the particles in the current cell
          const auto pic = particle_handler->particles_in_cell(cell);
          for (auto &particle : pic)
            {
              auto         particle_properties = particle.get_properties();
              const double r_particle =
                0.5 * particle_properties[PropertiesIndex::dp];

              // Loop over neighboring cells to determine if the current
              // particle intersects the filter kernels centered at their
              // quadrature points.
              //***********************************************************************
              for (unsigned int m = 0; m < active_neighbors.size(); m++)
                {
                  // Define the length of the reference kernel to be used as
                  // the averaging volume for the QCM. If the reference kernel
                  // length was given by the user the value is already
                  // defined since it is not dependent on any measure of the
                  // active cell
                  if (calculate_filter_length_from_cell)
                    {
                      filter_length = calculate_filter_length_from_cell_measure(
                        active_neighbors[m]->measure());
                    }

                  // Loop over quadrature points
                  for (unsigned int k = 0; k < n_q_points; ++k)
                    {
                      // Distance between particle and quadrature point
                      double neighbor_distance =
                        particle.get_location().distance(
                          neighbor_quadrature_point_location[m][k]);

                      // Add the filter kernel contribution to the particle's
                      // volumetric contribution, weighted by the volume the
                      // quadrature point represents (JxW). The share of the
                      // particle given to each quadrature point is then
                      // proportional to that volume, which keeps the void
                      // fraction of a uniform particle distribution uniform
                      // when the quadrature weights are unequal.
                      particle_properties
                        [PropertiesIndex::volumetric_contribution] +=
                        neighbor_JxW[m][k] *
                        evaluate_filter<filter_type>(r_particle,
                                                     filter_length,
                                                     neighbor_distance);
                    }
                }

              // Loop over periodic neighboring cells to determine if the
              // current particle intersects the filter kernels centered
              // at their quadrature points.
              //***********************************************************************
              for (unsigned int m = 0; m < active_periodic_neighbors.size();
                   m++)
                {
                  if (calculate_filter_length_from_cell)
                    {
                      filter_length = calculate_filter_length_from_cell_measure(
                        active_periodic_neighbors[m]->measure());
                    }

                  // Loop over quadrature points
                  for (unsigned int k = 0; k < n_q_points; ++k)
                    {
                      // Adjust the location of the particle in the cell to
                      // account for the periodicity. If the position of the
                      // periodic cell is greater than the position of the
                      // current cell, the particle location needs a positive
                      // correction, and vice versa
                      unsigned int   neighbor_dir    = 0;
                      Tensor<1, dim> neighbor_offset = Tensor<1, dim>();
                      for (const auto &[bid, d] : cfd_periodic_directions)
                        {
                          if (std::abs(
                                active_periodic_neighbors[m]->center()[d] -
                                cell->center()[d]) > cell->diameter())
                            {
                              neighbor_dir    = d;
                              neighbor_offset = cfd_periodic_offsets.at(bid);
                              break;
                            }
                        }

                      const Point<dim> particle_location =
                        (active_periodic_neighbors[m]->center()[neighbor_dir] >
                         cell->center()[neighbor_dir]) ?
                          particle.get_location() + neighbor_offset :
                          particle.get_location() - neighbor_offset;


                      // Distance between particle and quadrature point
                      double periodic_neighbor_distance =
                        particle_location.distance(
                          periodic_neighbor_quadrature_point_location[m][k]);

                      // Add the filter kernel contribution to the particle's
                      // volumetric contribution, weighted by the volume the
                      // quadrature point represents (JxW).
                      particle_properties
                        [PropertiesIndex::volumetric_contribution] +=
                        periodic_neighbor_JxW[m][k] *
                        evaluate_filter<filter_type>(
                          r_particle,
                          filter_length,
                          periodic_neighbor_distance);
                    }
                }
            }
        }
    }

  particle_handler->update_ghost_particles();

  // After the particles' contributions have been determined, calculate and
  // normalize the void fraction
  for (const auto &cell : dof_handler->active_cell_iterators())
    {
      if (cell->is_locally_owned())
        {
          fe_values_void_fraction.reinit(cell);

          local_matrix_void_fraction = 0;
          local_rhs_void_fraction    = 0;

          // Define the QCM filter characteristic length for this cell.
          if (calculate_filter_length_from_cell)
            {
              filter_length =
                calculate_filter_length_from_cell_measure(cell->measure());
            }

          // Array of real locations for the quadrature points
          std::vector<Point<dim>> quadrature_point_location;

          quadrature_point_location =
            fe_values_void_fraction.get_quadrature_points();

          // Active neighbors include the current cell as well
          auto active_neighbors =
            LetheGridTools::find_cells_around_cell<dim>(vertices_to_cell, cell);

          // Periodic neighbors of the current cell
          auto active_periodic_neighbors =
            LetheGridTools::find_cells_around_cell<dim>(
              vertices_to_periodic_cell, cell);

          for (unsigned int q = 0; q < n_q_points; ++q)
            {
              solid_fraction_in_kernel = 0;
              quadrature_void_fraction = 0;

              for (unsigned int m = 0; m < active_neighbors.size(); m++)
                {
                  // Loop over particles in neighboring cell
                  // Begin and end iterator for particles in neighboring cell
                  const auto pic =
                    particle_handler->particles_in_cell(active_neighbors[m]);
                  for (auto &particle : pic)
                    {
                      auto particle_properties = particle.get_properties();
                      const double r_particle =
                        particle_properties[PropertiesIndex::dp] * 0.5;

                      // A particle whose kernel reaches no quadrature point of
                      // its stencil has a zero volumetric contribution: its
                      // filter value is zero at every quadrature point and it
                      // does not contribute to the void fraction. Skip it to
                      // avoid a division by zero.
                      if (particle_properties
                            [PropertiesIndex::volumetric_contribution] == 0.)
                        continue;

                      // Calculate the ratio between the particle volume and the
                      // JxW-weighted sum of its filter values over all kernels
                      const double particle_volume_ratio =
                        (M_PI * Utilities::fixed_power<dim>(r_particle * 2.0) /
                         (2 * dim)) /
                        particle_properties
                          [PropertiesIndex::volumetric_contribution];

                      // Distance between particle and quadrature point
                      // centers
                      const double distance = particle.get_location().distance(
                        quadrature_point_location[q]);

                      // Calculate the normalized particle contribution
                      solid_fraction_in_kernel +=
                        particle_volume_ratio *
                        evaluate_filter<filter_type>(r_particle,
                                                     filter_length,
                                                     distance);
                    }
                }

              // Execute same operations for periodic neighbors, if the
              // simulation has no periodic boundaries, the container is
              // empty. Also, those operations cannot be done in the previous
              // loop because the particles on the periodic side need a
              // correction with an offset for the distance with the
              // quadrature point
              for (unsigned int m = 0; m < active_periodic_neighbors.size();
                   m++)
                {
                  // Loop over particles in periodic neighbor cell
                  const auto pic = particle_handler->particles_in_cell(
                    active_periodic_neighbors[m]);
                  for (auto &particle : pic)
                    {
                      auto particle_properties = particle.get_properties();
                      const double r_particle =
                        particle_properties[PropertiesIndex::dp] * 0.5;

                      // Adjust the location of the particle in the cell to
                      // account for the periodicity. If the position of the
                      // periodic cell is greater than the position of the
                      // current cell, the particle location needs a negative
                      // correction, and vice versa. Since the particle is in
                      // the periodic cell, this correction is the inverse of
                      // the correction for the volumetric contribution
                      unsigned int   neighbor_dir    = 0;
                      Tensor<1, dim> neighbor_offset = Tensor<1, dim>();
                      for (const auto &[bid, d] : cfd_periodic_directions)
                        {
                          if (std::abs(
                                active_periodic_neighbors[m]->center()[d] -
                                cell->center()[d]) > cell->diameter())
                            {
                              neighbor_dir    = d;
                              neighbor_offset = cfd_periodic_offsets.at(bid);
                              break;
                            }
                        }

                      const Point<dim> particle_location =
                        (active_periodic_neighbors[m]->center()[neighbor_dir] >
                         cell->center()[neighbor_dir]) ?
                          particle.get_location() - neighbor_offset :
                          particle.get_location() + neighbor_offset;


                      // Distance between particle and quadrature point
                      // centers
                      const double distance = particle_location.distance(
                        quadrature_point_location[q]);

                      // A particle whose kernel reaches no quadrature point of
                      // its stencil has a zero volumetric contribution: its
                      // filter value is zero at every quadrature point and it
                      // does not contribute to the void fraction. Skip it to
                      // avoid a division by zero.
                      if (particle_properties
                            [PropertiesIndex::volumetric_contribution] == 0.)
                        continue;

                      // Calculate the ratio between the particle volume and the
                      // JxW-weighted sum of its filter values over all kernels
                      const double particle_volume_ratio =
                        (M_PI * Utilities::fixed_power<dim>(r_particle * 2.0) /
                         (2 * dim)) /
                        particle_properties
                          [PropertiesIndex::volumetric_contribution];

                      // Calculate the normalized particle contribution
                      solid_fraction_in_kernel +=
                        particle_volume_ratio *
                        evaluate_filter<filter_type>(r_particle,
                                                     filter_length,
                                                     distance);
                    }
                }

              // Since the volumetric contribution of each particle is weighted
              // by JxW, the sum over the particles is already the solid
              // fraction at the quadrature point. The void fraction remains
              // conservative: the sum over all quadrature points of
              // JxW * (1 - void fraction) is equal to the total particle
              // volume.
              quadrature_void_fraction = 1. - solid_fraction_in_kernel;

              for (unsigned int k = 0; k < dofs_per_cell; ++k)
                {
                  phi_vf[k]      = fe_values_void_fraction.shape_value(k, q);
                  grad_phi_vf[k] = fe_values_void_fraction.shape_grad(k, q);
                }

              for (unsigned int i = 0; i < dofs_per_cell; ++i)
                {
                  // Assemble L2 projection
                  // Matrix assembly
                  for (unsigned int j = 0; j < dofs_per_cell; ++j)
                    {
                      local_matrix_void_fraction(i, j) +=
                        ((phi_vf[j] * phi_vf[i]) +
                         (this->l2_smoothing_factor * grad_phi_vf[j] *
                          grad_phi_vf[i])) *
                        fe_values_void_fraction.JxW(q);
                    }

                  local_rhs_void_fraction(i) += phi_vf[i] *
                                                quadrature_void_fraction *
                                                fe_values_void_fraction.JxW(q);
                }
            }

          cell->get_dof_indices(local_dof_indices);
          void_fraction_constraints.distribute_local_to_global(
            local_matrix_void_fraction,
            local_rhs_void_fraction,
            local_dof_indices,
            system_matrix_void_fraction,
            system_rhs_void_fraction);
        }
    }

  system_matrix_void_fraction.compress(VectorOperation::add);
  system_rhs_void_fraction.compress(VectorOperation::add);
}

// first: the template of the class
template <int dim, typename PropertiesIndex>
// second: the template of the method
template <int n_components, int property_start_index>
void
ParticleProjector<dim, PropertiesIndex>::calculate_field_projection(
  ParticleFieldQCM<dim, n_components, property_start_index> &field_qcm)
{
  switch (void_fraction_parameters->qcm_filter_type)
    {
      case Parameters::QCMFilterType::spherical:
        calculate_field_projection_impl<Parameters::QCMFilterType::spherical>(
          field_qcm);
        break;
      case Parameters::QCMFilterType::gaussian:
        calculate_field_projection_impl<Parameters::QCMFilterType::gaussian>(
          field_qcm);
        break;
      case Parameters::QCMFilterType::wendland_c2:
        calculate_field_projection_impl<Parameters::QCMFilterType::wendland_c2>(
          field_qcm);
        break;
      default:
        AssertThrow(
          false,
          ExcMessage(
            "Unhandled QCMFilterType in calculate_field_projection dispatcher."));
    }
}

// first: the template of the class
template <int dim, typename PropertiesIndex>
// second: the template of the method
template <Parameters::QCMFilterType filter_type,
          int                       n_components,
          int                       property_start_index>
void
ParticleProjector<dim, PropertiesIndex>::calculate_field_projection_impl(
  ParticleFieldQCM<dim, n_components, property_start_index> &field_qcm)
{
  AssertThrow(n_components == 1 || n_components == dim,
              ExcMessage(
                "QCM projection of a field only supports 1 or dim components"));

  AssertThrow(
    has_periodic_boundaries == false,
    ExcMessage(
      "The QCM projection of a particle field is not currently supported "
      "with periodic boundary conditions. The periodic constraints are not "
      "applied to the particle field constraints."));

  FEValues<dim> fe_values_field(*mapping,
                                *field_qcm.fe,
                                *quadrature,
                                update_values | update_quadrature_points |
                                  update_JxW_values | update_gradients);

  // Field extractor if dim components are used
  FEValuesExtractors::Vector vector_extractor;
  vector_extractor.first_vector_component = 0;

  const unsigned int dofs_per_cell = field_qcm.fe->dofs_per_cell;
  std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);
  const unsigned int                   n_q_points = quadrature->size();
  FullMatrix<double> local_matrix(dofs_per_cell, dofs_per_cell);
  Vector<double>     local_rhs(dofs_per_cell);


  // Declare the vectors for the shape function differently depending on the
  // number of components. We currently assume either 1 or dim components.
  std::conditional_t<n_components == 1,
                     std::vector<double>,
                     std::vector<Tensor<1, dim>>>
    phi_vf(dofs_per_cell);
  std::conditional_t<n_components == 1,
                     std::vector<Tensor<1, dim>>,
                     std::vector<Tensor<2, dim>>>
    grad_phi_vf(dofs_per_cell);

  // QCM filter characteristic length (averaging-sphere radius for spherical,
  // sigma for gaussian, support radius H for wendland_c2).
  double filter_length = 0.0;
  double total_volume_of_particles_in_sphere;
  std::conditional_t<n_components == 1, double, Tensor<1, dim>>
         particle_field_in_sphere;
  double qcm_smoothing_length = void_fraction_parameters->qcm_smoothing_length;

  bool calculate_filter_length_from_cell = true;
  if (qcm_smoothing_length > 1e-16)
    {
      filter_length                     = 0.5 * qcm_smoothing_length;
      calculate_filter_length_from_cell = false;
    }

  // Set the system rhs to zero, but also zero out the ghost values so that
  // we can also write to the ghost values.
  field_qcm.system_rhs = 0;

  // The matrix is reset to zero only if it requires assembly.
  if (field_qcm.matrix_requires_assembly)
    field_qcm.system_matrix = 0;

  for (const auto &cell : field_qcm.dof_handler->active_cell_iterators())
    {
      if (cell->is_locally_owned())
        {
          fe_values_field.reinit(cell);

          local_matrix = 0;
          local_rhs    = 0;

          // Array of real locations for the quadrature points
          std::vector<Point<dim>> quadrature_point_location;

          quadrature_point_location = fe_values_field.get_quadrature_points();

          // Active neighbors include the current cell as well
          auto active_neighbors =
            LetheGridTools::find_cells_around_cell<dim>(vertices_to_cell, cell);

          // Periodic neighbors of the current cell
          auto active_periodic_neighbors =
            LetheGridTools::find_cells_around_cell<dim>(
              vertices_to_periodic_cell, cell);

          // Define the QCM filter characteristic length for this cell.
          if (calculate_filter_length_from_cell)
            {
              filter_length =
                calculate_filter_length_from_cell_measure(cell->measure());
            }

          for (unsigned int q = 0; q < n_q_points; ++q)
            {
              total_volume_of_particles_in_sphere = 0;
              particle_field_in_sphere            = 0;

              for (unsigned int m = 0; m < active_neighbors.size(); m++)
                {
                  // Loop over particles in neighbor cell
                  // Begin and end iterator for particles in neighbor cell
                  const auto pic =
                    particle_handler->particles_in_cell(active_neighbors[m]);
                  for (auto &particle : pic)
                    {
                      double distance            = 0;
                      auto   particle_properties = particle.get_properties();
                      const double r_particle =
                        particle_properties[PropertiesIndex::dp] * 0.5;

                      // Distance between particle and quadrature point
                      // centers
                      distance = particle.get_location().distance(
                        quadrature_point_location[q]);

                      const double particle_volume_in_sphere =
                        evaluate_filter<filter_type>(r_particle,
                                                     filter_length,
                                                     distance);

                      total_volume_of_particles_in_sphere +=
                        particle_volume_in_sphere;

                      // With a conservative projection, skip a particle whose
                      // kernel reaches no quadrature point of its stencil (zero
                      // volumetric contribution) to avoid a division by zero.
                      // Its filter value is then zero here as well.
                      if (field_qcm.conservative_projection &&
                          particle_properties
                              [PropertiesIndex::volumetric_contribution] == 0.)
                        continue;

                      // If the projection is to be conservative, then the
                      // volumetric distribution is equal to the volume of the
                      // sphere times the JxW of the quadrature point, divided
                      // by the volumetric contribution of the particle (the
                      // JxW-weighted sum of the same product over all
                      // spheres). Each quadrature point then receives a share
                      // proportional to the volume it represents, and the
                      // shares of a particle sum to one. Otherwise, the
                      // contribution is just the volume of the sphere which
                      // will be later divided by the total volume of particles
                      // in the QCM sphere.

                      const double volumetric_contribution =
                        field_qcm.conservative_projection ?
                          particle_volume_in_sphere * fe_values_field.JxW(q) /
                            (particle_properties
                               [PropertiesIndex::volumetric_contribution]) :
                          particle_volume_in_sphere;

                      if constexpr (n_components == 1)
                        particle_field_in_sphere +=
                          volumetric_contribution *
                          particle_properties[property_start_index];
                      else
                        {
                          for (int d = 0; d < n_components; ++d)
                            {
                              particle_field_in_sphere[d] +=
                                volumetric_contribution *
                                particle_properties[property_start_index + d];
                            }
                        }
                    }
                }

              // Execute same operations for periodic neighbors, if the
              // simulation has no periodic boundaries, the container is
              // empty. Also, those operations cannot be done in the previous
              // loop because the particles on the periodic side need a
              // correction with an offset for the distance with the
              // quadrature point
              for (unsigned int m = 0; m < active_periodic_neighbors.size();
                   m++)
                {
                  // Loop over particles in periodic neighbor cell
                  const auto pic = particle_handler->particles_in_cell(
                    active_periodic_neighbors[m]);
                  for (auto &particle : pic)
                    {
                      double distance            = 0;
                      auto   particle_properties = particle.get_properties();
                      const double r_particle =
                        particle_properties[PropertiesIndex::dp] * 0.5;

                      // Adjust the location of the particle in the cell to
                      // account for the periodicity. If the position of the
                      // periodic cell if greater than the position of the
                      // current cell, the particle location needs a negative
                      // correction, and vice versa. Since the particle is in
                      // the periodic cell, this correction is the inverse of
                      // the correction for the volumetric contribution
                      unsigned int   neighbor_dir    = 0;
                      Tensor<1, dim> neighbor_offset = Tensor<1, dim>();
                      for (const auto &[bid, d] : cfd_periodic_directions)
                        {
                          if (std::abs(
                                active_periodic_neighbors[m]->center()[d] -
                                cell->center()[d]) > cell->diameter())
                            {
                              neighbor_dir    = d;
                              neighbor_offset = cfd_periodic_offsets.at(bid);
                              break;
                            }
                        }

                      const Point<dim> particle_location =
                        (active_periodic_neighbors[m]->center()[neighbor_dir] >
                         cell->center()[neighbor_dir]) ?
                          particle.get_location() - neighbor_offset :
                          particle.get_location() + neighbor_offset;


                      // Distance between particle and quadrature point
                      // centers
                      distance = particle_location.distance(
                        quadrature_point_location[q]);

                      const double particle_volume_in_sphere =
                        evaluate_filter<filter_type>(r_particle,
                                                     filter_length,
                                                     distance);

                      total_volume_of_particles_in_sphere +=
                        particle_volume_in_sphere;

                      // With a conservative projection, skip a particle whose
                      // kernel reaches no quadrature point of its stencil (zero
                      // volumetric contribution) to avoid a division by zero.
                      // Its filter value is then zero here as well.
                      if (field_qcm.conservative_projection &&
                          particle_properties
                              [PropertiesIndex::volumetric_contribution] == 0.)
                        continue;

                      // If the projection is to be conservative, then the
                      // volumetric contribution is equal to the volume of the
                      // particle in the sphere times the JxW of the quadrature
                      // point, divided by the JxW-weighted sum of the volumes
                      // of the particle in all spheres in the domain.
                      // Otherwise, the contribution is just the volume of the
                      // particle in the sphere which will be later divided by
                      // the total volume of particles in the QCM sphere.

                      const double volumetric_contribution =
                        field_qcm.conservative_projection ?
                          particle_volume_in_sphere * fe_values_field.JxW(q) /
                            (particle_properties
                               [PropertiesIndex::volumetric_contribution]) :
                          particle_volume_in_sphere;


                      if constexpr (n_components == 1)
                        particle_field_in_sphere +=
                          volumetric_contribution *
                          particle_properties[property_start_index];
                      else
                        {
                          for (int d = 0; d < n_components; ++d)
                            {
                              particle_field_in_sphere[d] +=
                                volumetric_contribution *
                                particle_properties[property_start_index + d];
                            }
                        }
                    }
                }

              for (unsigned int k = 0; k < dofs_per_cell; ++k)
                {
                  if constexpr (n_components == dim)
                    {
                      phi_vf[k] = fe_values_field[vector_extractor].value(k, q);
                      grad_phi_vf[k] =
                        fe_values_field[vector_extractor].gradient(k, q);
                    }
                  if constexpr (n_components == 1)
                    {
                      phi_vf[k]      = fe_values_field.shape_value(k, q);
                      grad_phi_vf[k] = fe_values_field.shape_grad(k, q);
                    }
                }

              // Normalize the field
              // If the field to project is a field in which we want a
              // continuous representation, then the normalisation is
              // 1/total_volume_particle_in_sphere.

              // If no particle kernel reaches this quadrature point, the
              // field is left at zero to avoid a division by zero.
              if (field_qcm.conservative_projection == false &&
                  total_volume_of_particles_in_sphere > 0.)
                particle_field_in_sphere = particle_field_in_sphere /
                                           total_volume_of_particles_in_sphere;
              // Assemble L2 projection with smoothing coefficient.
              for (unsigned int i = 0; i < dofs_per_cell; ++i)
                {
                  // We assemble the matrix only when the assembly is required
                  // This if statement is annoying, but since that bool is not
                  // changing within the function call, the cost should be
                  // minimal.
                  if (field_qcm.matrix_requires_assembly == true)
                    {
                      // We extract the component i and j to only calculate the
                      // matrix when i and j are equal. This is an optimization
                      // that is only necessary when we have more than 1
                      // component, but the cost is marginal when there is only
                      // one component so might as well live with it.
                      const unsigned int component_i =
                        field_qcm.fe->system_to_component_index(i).first;
                      // Matrix assembly
                      for (unsigned int j = 0; j < dofs_per_cell; ++j)
                        {
                          const unsigned int component_j =
                            field_qcm.fe->system_to_component_index(j).first;
                          if (component_i == component_j)
                            {
                              // If there are particles, assemble a smoothed L2
                              // projection
                              if (field_qcm.neumann_boundaries == false ||
                                  total_volume_of_particles_in_sphere > 0)
                                {
                                  local_matrix(i, j) +=
                                    (phi_vf[j] * phi_vf[i]) *
                                    fe_values_field.JxW(q);
                                }
                              local_matrix(i, j) +=
                                ((this->l2_smoothing_factor *
                                  scalar_product(grad_phi_vf[j],
                                                 grad_phi_vf[i]))) *
                                fe_values_field.JxW(q);
                            }
                        }
                    }

                  if (total_volume_of_particles_in_sphere > 0)
                    {
                      // If the contribution is to be distributed,
                      // the volume integral over the domain of the field should
                      // give back the sum of the field over all particles.
                      // Consequently, the Jacobian of the transformation
                      // does not appear on the RHS in that case to ensure
                      // that the integral of the field over the domain
                      // gives the field to be conserved.
                      if (field_qcm.conservative_projection)
                        local_rhs(i) += phi_vf[i] * particle_field_in_sphere;

                      // Else, the field is not a field for which we wish to
                      // conserve the total quantity, but a field for which we
                      // need a smooth representation (e.g. the particle
                      // velocity). Consequently, we need the jacobian on the
                      // RHS.
                      else
                        local_rhs(i) += phi_vf[i] * particle_field_in_sphere *
                                        fe_values_field.JxW(q);
                    }
                }
            }

          cell->get_dof_indices(local_dof_indices);
          field_qcm.particle_field_constraints.distribute_local_to_global(
            local_matrix,
            local_rhs,
            local_dof_indices,
            field_qcm.system_matrix,
            field_qcm.system_rhs);
        }
    }

  field_qcm.system_matrix.compress(VectorOperation::add);
  field_qcm.system_rhs.compress(VectorOperation::add);



  // Calculate rescale metric in case rescale is active.
  const double rescale_metric =
    linear_solver_parameters.rescale_residual_by_volume ?
      std::sqrt(GridTools::volume(*triangulation)) :
      1.0;

  // Solve the L2 projection system
  const double non_rescaled_linear_solver_tolerance =
    linear_solver_parameters.minimum_residual;
  const double linear_solver_tolerance =
    non_rescaled_linear_solver_tolerance / rescale_metric;

  if (linear_solver_parameters.verbosity != Parameters::Verbosity::quiet)
    {
      this->pcout << "  -Tolerance of iterative solver is : "
                  << linear_solver_tolerance << std::endl;
    }

  // We use the verbosity setting of the void fraction for all projected fields
  const bool print_linear_solver_log(linear_solver_parameters.verbosity !=
                                     Parameters::Verbosity::quiet);

  SolverControl solver_control(linear_solver_parameters.max_iterations,
                               non_rescaled_linear_solver_tolerance,
                               print_linear_solver_log,
                               print_linear_solver_log);

  SolverCG<LinearAlgebra::distributed::Vector<double>> solver(solver_control);

  //**********************************************
  // Trillinos Wrapper ILU Preconditioner
  //*********************************************
  const unsigned int ilu_fill = linear_solver_parameters.ilu_precond_fill;
  const double       ilu_atol = linear_solver_parameters.ilu_precond_atol;
  const double       ilu_rtol = linear_solver_parameters.ilu_precond_rtol;

  TrilinosWrappers::PreconditionILU::AdditionalData preconditionerOptions(
    ilu_fill, ilu_atol, ilu_rtol, 0);

  // If the matrix has just been assembled, we need to recreate the
  // preconditioner and initialize it.
  if (field_qcm.matrix_requires_assembly)
    {
      field_qcm.ilu_preconditioner =
        std::make_shared<TrilinosWrappers::PreconditionILU>();

      field_qcm.ilu_preconditioner->initialize(field_qcm.system_matrix,
                                               preconditionerOptions);
    }

  // Force the field solution to start from 0. There is no indication
  // that the previous solution is a good starting point and this can
  // actually create problems when restarting the code with a checkpoint
  // since the checkpointing mechanism can become non-deterministic.
  // Future Bruno, trust me on this. You were heavily bothered by this
  // for three months and it made you doubt your sanity.
  field_qcm.particle_field_solution = 0.;

  solver.solve(field_qcm.system_matrix,
               field_qcm.particle_field_solution,
               field_qcm.system_rhs,
               *field_qcm.ilu_preconditioner);

  // Distribute the constraints to the solution vector. This is necessary
  // because of the hanging nodes that can be present in the mesh and would not
  // have a correct value only from  distributing the values of the local
  // solution to the global solution vector.
  field_qcm.particle_field_constraints.distribute(
    field_qcm.particle_field_solution);

  // Now that the solution has been solved for, update the ghost values.
  field_qcm.particle_field_solution.update_ghost_values();

  if (linear_solver_parameters.verbosity != Parameters::Verbosity::quiet)
    {
      this->pcout << "  -Iterative solver took : "
                  << solver_control.last_step() / rescale_metric << " steps "
                  << std::endl;
    }

  // If the field does not have Neumann boundary condition, then the matrix
  // remains unchanged. We thus mark that it does not require assembly and
  // we will keep reusing this matrix as long as it is possible.
  if (field_qcm.neumann_boundaries == false)
    field_qcm.matrix_requires_assembly = false;
}



template <int dim, typename PropertiesIndex>
ParticleElectromagneticPowers
ParticleProjector<dim, PropertiesIndex>::
  calculate_particle_electromagnetic_heat_source(
    const DoFHandler<dim>           &electromagnetics_dof_handler,
    const GlobalVectorType          &electromagnetics_solution,
    const PhysicalPropertiesManager &physical_properties_manager,
    const double                     angular_frequency,
    const double                     vacuum_permittivity,
    const double                     vacuum_permeability)
{
  // The filter type is only known at run time, but the filter is evaluated in
  // the innermost loop. The implementation is therefore templated on the filter
  // type, so that the filter is selected once here and not at each evaluation.
  switch (void_fraction_parameters->qcm_filter_type)
    {
      case Parameters::QCMFilterType::spherical:
        return calculate_particle_electromagnetic_heat_source_impl<
          Parameters::QCMFilterType::spherical>(electromagnetics_dof_handler,
                                                electromagnetics_solution,
                                                physical_properties_manager,
                                                angular_frequency,
                                                vacuum_permittivity,
                                                vacuum_permeability);
      case Parameters::QCMFilterType::gaussian:
        return calculate_particle_electromagnetic_heat_source_impl<
          Parameters::QCMFilterType::gaussian>(electromagnetics_dof_handler,
                                               electromagnetics_solution,
                                               physical_properties_manager,
                                               angular_frequency,
                                               vacuum_permittivity,
                                               vacuum_permeability);
      case Parameters::QCMFilterType::wendland_c2:
        return calculate_particle_electromagnetic_heat_source_impl<
          Parameters::QCMFilterType::wendland_c2>(electromagnetics_dof_handler,
                                                  electromagnetics_solution,
                                                  physical_properties_manager,
                                                  angular_frequency,
                                                  vacuum_permittivity,
                                                  vacuum_permeability);
      default:
        AssertThrow(
          false,
          ExcMessage(
            "Unhandled QCMFilterType in calculate_particle_electromagnetic_heat_source dispatcher."));
        return ParticleElectromagneticPowers();
    }
}



template <int dim, typename PropertiesIndex>
template <Parameters::QCMFilterType filter_type>
ParticleElectromagneticPowers
ParticleProjector<dim, PropertiesIndex>::
  calculate_particle_electromagnetic_heat_source_impl(
    const DoFHandler<dim>           &electromagnetics_dof_handler,
    const GlobalVectorType          &electromagnetics_solution,
    const PhysicalPropertiesManager &physical_properties_manager,
    const double                     angular_frequency,
    const double                     vacuum_permittivity,
    const double                     vacuum_permeability)
{
  // Only the particles of thermal CFD-DEM simulations (solver type = dem_mp)
  // carry a temperature and a heat source term.
  if constexpr (DEM::has_thermal_properties<PropertiesIndex>)
    {
      // As for the QCM projection of the particle fields, the neighboring
      // cells across periodic boundaries are not handled.
      AssertThrow(
        has_periodic_boundaries == false,
        ExcMessage(
          "The electromagnetic heat source of the particles is not currently "
          "supported with periodic boundary conditions."));

      // The power dissipated by the electromagnetic fields around each QCM
      // quadrature point x_q is shared between the particles whose filter
      // covers x_q. Particle j receives the fraction w_jq / D_q, where its
      // weight w_jq = (Im eps_j e_q + Im mu_j h_q) phi_jq is proportional to
      // the power per unit volume its material would dissipate in the fields at
      // x_q (e_q = eps_0 |E|^2, h_q = mu_0 |H|^2, the electromagnetic energy
      // densities), times its contribution phi_jq to the solid fraction at x_q,
      // and D_q = sum_j w_jq. phi_jq is the term summed by the QCM void
      // fraction, 1 - eps_q = sum_j phi_jq. It equals V_jq / J_q, where V_jq is
      // the volume of particle j attributed to x_q and J_q = JxW(q). Since J_q
      // is the same for all the particles at x_q, weighting by phi_jq or by
      // V_jq gives the same fraction w_jq / D_q. Since the material properties
      // of a particle do not depend on x_q, its share is calculated in a second
      // pass from the electric and magnetic powers per unit weight
      // R^E_q = e_q P_q / D_q and R^H_q = h_q P_q / D_q. This first pass
      // calculates R^E_q and R^H_q on the locally owned cells.
      const unsigned int n_q_points = quadrature->size();

      // The mapping and the quadrature of the QCM are used for all fields, so
      // that the points are those at which the volumetric contributions of the
      // particles were calculated.
      FEValues<dim> fe_values_electromagnetics(
        *mapping,
        electromagnetics_dof_handler.get_fe(),
        *quadrature,
        update_values | update_quadrature_points | update_JxW_values);
      FEValues<dim> fe_values_void_fraction(*mapping,
                                            *fe,
                                            *quadrature,
                                            update_values);
      FEValues<dim> fe_values_particle_temperature(*mapping,
                                                   *particle_temperature.fe,
                                                   *quadrature,
                                                   update_values);

      // The interior electromagnetic solution stores the real and imaginary
      // parts of the electric field, then those of the magnetic field.
      const FEValuesExtractors::Vector electric_field_real(0);
      const FEValuesExtractors::Vector electric_field_imag(dim);
      const FEValuesExtractors::Vector magnetic_field_real(2 * dim);
      const FEValuesExtractors::Vector magnetic_field_imag(3 * dim);
      std::vector<Tensor<1, dim>>      electric_field_real_values(n_q_points);
      std::vector<Tensor<1, dim>>      electric_field_imag_values(n_q_points);
      std::vector<Tensor<1, dim>>      magnetic_field_real_values(n_q_points);
      std::vector<Tensor<1, dim>>      magnetic_field_imag_values(n_q_points);

      // Fields on which the effective electromagnetic properties depend. As in
      // the time-harmonic Maxwell solver, the projected particle temperature is
      // the temperature of both phases of the mixture.
      std::map<field, std::vector<double>> field_values;
      std::vector<double>                 &temperature_values =
        field_values[field::temperature];
      temperature_values.resize(n_q_points);
      std::vector<double> &void_fraction_values =
        field_values[field::void_fraction];
      void_fraction_values.resize(n_q_points);
      std::vector<std::complex<double>> effective_electric_permittivities(
        n_q_points);
      std::vector<std::complex<double>> effective_magnetic_permeabilities(
        n_q_points);

      // Electromagnetic properties of the material of the particles, evaluated
      // at the temperature of each particle. The material interaction is the
      // fluid-dispersed phase interaction of the single fluid and the single
      // dispersed phase, as in the time-harmonic Maxwell solver, so its phase 2
      // is the material of the particles. As in the effective medium model, the
      // imaginary part of the relative permittivity includes the conductivity
      // (eps'' + sigma_r).
      const unsigned int material_interaction_id =
        physical_properties_manager.get_material_interaction_id(
          material_interactions_type::fluid_dispersed_phase, 0, 0);
      const std::shared_ptr<EffectiveMediumModel> permittivity_model =
        physical_properties_manager.get_effective_electric_permittivity_imag(
          material_interaction_id);
      const std::shared_ptr<EffectiveMediumModel> permeability_model =
        physical_properties_manager.get_effective_magnetic_permeability_imag(
          material_interaction_id);
      std::map<field, double> particle_field_values;
      double                 &particle_temperature_value =
        particle_field_values[field::temperature];

      // Electric (R^E_q) and magnetic (R^H_q) powers per unit weight at the
      // quadrature points. They are zero where no particle covers the
      // quadrature point. They are stored in distributed vectors with one
      // entry per quadrature point of the locally owned cells, and ghost
      // entries for the quadrature points of the ghost cells, so that the
      // values calculated by the owner of a cell can be sent to the processes
      // on which the cell is a ghost cell. The entries of a cell start at its
      // global active cell index times the number of quadrature points.
      const types::global_dof_index n_global_points =
        triangulation->n_global_active_cells() * n_q_points;
      IndexSet locally_owned_points(n_global_points);
      IndexSet ghost_points(n_global_points);
      for (const auto &cell : triangulation->active_cell_iterators())
        {
          const types::global_dof_index first_point_index =
            cell->global_active_cell_index() * n_q_points;
          if (cell->is_locally_owned())
            locally_owned_points.add_range(first_point_index,
                                           first_point_index + n_q_points);
          else if (cell->is_ghost())
            ghost_points.add_range(first_point_index,
                                   first_point_index + n_q_points);
        }
      locally_owned_points.compress();
      ghost_points.compress();

      LinearAlgebra::distributed::Vector<double> electric_power_per_weight(
        locally_owned_points,
        ghost_points,
        triangulation->get_mpi_communicator());
      LinearAlgebra::distributed::Vector<double> magnetic_power_per_weight(
        electric_power_per_weight);

      // QCM filter characteristic length. As in the calculation of the
      // volumetric contributions of the particles, it is set by the smoothing
      // length if it is given, and otherwise by the measure of the cell of the
      // quadrature point.
      double filter_length                     = 0.;
      bool   calculate_filter_length_from_cell = true;
      if (void_fraction_parameters->qcm_smoothing_length > 1e-16)
        {
          filter_length = 0.5 * void_fraction_parameters->qcm_smoothing_length;
          calculate_filter_length_from_cell = false;
        }

      // Power dissipated in the locally owned cells, and the part of it
      // dissipated at quadrature points covered by no particle. The latter
      // cannot be given to any particle and is lost.
      double dissipated_power      = 0.;
      double dissipated_power_lost = 0.;

      for (const auto &cell : dof_handler->active_cell_iterators())
        {
          if (!cell->is_locally_owned())
            continue;

          fe_values_electromagnetics.reinit(
            cell->as_dof_handler_iterator(electromagnetics_dof_handler));
          fe_values_electromagnetics[electric_field_real].get_function_values(
            electromagnetics_solution, electric_field_real_values);
          fe_values_electromagnetics[electric_field_imag].get_function_values(
            electromagnetics_solution, electric_field_imag_values);
          fe_values_electromagnetics[magnetic_field_real].get_function_values(
            electromagnetics_solution, magnetic_field_real_values);
          fe_values_electromagnetics[magnetic_field_imag].get_function_values(
            electromagnetics_solution, magnetic_field_imag_values);

          fe_values_void_fraction.reinit(cell);
          fe_values_void_fraction.get_function_values(
            *void_fraction_locally_relevant, void_fraction_values);

          fe_values_particle_temperature.reinit(
            cell->as_dof_handler_iterator(*particle_temperature.dof_handler));
          fe_values_particle_temperature.get_function_values(
            *particle_temperature_locally_relevant, temperature_values);

          // Same effective properties as in the time-harmonic Maxwell solver
          compute_effective_electromagnetic_properties(
            physical_properties_manager,
            field_values,
            cell->material_id(),
            effective_electric_permittivities,
            effective_magnetic_permeabilities);

          // Active neighbors include the current cell as well
          const auto active_neighbors =
            LetheGridTools::find_cells_around_cell<dim>(vertices_to_cell, cell);

          if (calculate_filter_length_from_cell)
            filter_length =
              calculate_filter_length_from_cell_measure(cell->measure());

          for (unsigned int q = 0; q < n_q_points; ++q)
            {
              const Point<dim> &quadrature_point =
                fe_values_electromagnetics.quadrature_point(q);

              // e_q and h_q
              const double electric_energy_density =
                vacuum_permittivity *
                (electric_field_real_values[q].norm_square() +
                 electric_field_imag_values[q].norm_square());
              const double magnetic_energy_density =
                vacuum_permeability *
                (magnetic_field_real_values[q].norm_square() +
                 magnetic_field_imag_values[q].norm_square());

              // P_q, the dissipated power at the quadrature point
              // (point_dissipated_power)
              const double point_dissipated_power =
                0.5 * angular_frequency *
                (effective_electric_permittivities[q].imag() *
                   electric_energy_density +
                 effective_magnetic_permeabilities[q].imag() *
                   magnetic_energy_density) *
                fe_values_electromagnetics.JxW(q);
              dissipated_power += point_dissipated_power;

              // D_q, the sum of the weights of the particles, locally owned or
              // ghost, whose filter covers the quadrature point
              double total_weight = 0.;
              for (const auto &neighbor : active_neighbors)
                {
                  const auto pic =
                    particle_handler->particles_in_cell(neighbor);
                  for (const auto &particle : pic)
                    {
                      const auto particle_properties =
                        particle.get_properties();
                      const double r_particle =
                        particle_properties[PropertiesIndex::dp] * 0.5;

                      const double filter_value = evaluate_filter<filter_type>(
                        r_particle,
                        filter_length,
                        particle.get_location().distance(quadrature_point));
                      if (filter_value == 0.)
                        continue;

                      // phi_jq: the contribution of the particle to the solid
                      // fraction at x_q, calculated as in the QCM void
                      // fraction (solid_fraction_in_kernel)
                      const double solid_fraction_contribution =
                        (M_PI * Utilities::fixed_power<dim>(r_particle * 2.0) /
                         (2 * dim)) /
                        particle_properties
                          [PropertiesIndex::volumetric_contribution] *
                        filter_value;

                      particle_temperature_value =
                        particle_properties[PropertiesIndex::T];
                      const double particle_permittivity_imag =
                        permittivity_model->phase_2_value(particle_field_values)
                          .imag();
                      const double particle_permeability_imag =
                        permeability_model->phase_2_value(particle_field_values)
                          .imag();

                      total_weight +=
                        (particle_permittivity_imag * electric_energy_density +
                         particle_permeability_imag * magnetic_energy_density) *
                        solid_fraction_contribution;
                    }
                }

              const types::global_dof_index point_index =
                cell->global_active_cell_index() * n_q_points + q;
              if (total_weight > 0.)
                {
                  electric_power_per_weight[point_index] =
                    electric_energy_density * point_dissipated_power /
                    total_weight;
                  magnetic_power_per_weight[point_index] =
                    magnetic_energy_density * point_dissipated_power /
                    total_weight;
                }
              else
                dissipated_power_lost += point_dissipated_power;
            }
        }

      // The particles of a locally owned cell receive power from the
      // quadrature points of its neighboring cells, some of which are ghost
      // cells. The powers per unit weight of a cell can only be calculated by
      // its owner, since the particles around a ghost cell are not all known
      // locally. They are therefore sent to the ghost entries of the processes
      // on which the cell is a ghost cell. These are collective calls, so every
      // process must reach them, even without particles.
      electric_power_per_weight.update_ghost_values();
      magnetic_power_per_weight.update_ghost_values();

      // Second pass: each locally owned particle i receives its share of the
      // dissipated power,
      // Q_i = Im eps_i sum_q phi_iq R^E_q + Im mu_i sum_q phi_iq R^H_q,
      // where the sums run over the quadrature points of the cells around the
      // cell of the particle. These are the quadrature points whose D_q
      // includes the particle, since a cell is around another one if and only
      // if the latter is around the former. The filter length, the solid
      // fraction contribution phi_iq and the imaginary parts of the
      // permittivity and permeability of the particle are calculated exactly
      // as in the first pass, so that
      // the powers given to the particles sum to the power dissipated at the
      // quadrature points covered by particles. Ghost particles are not
      // written, since each process integrates the temperature of its own
      // particles.
      double power_given_to_particles = 0.;

      FEValues<dim> fe_values_quadrature_points(*mapping,
                                                *fe,
                                                *quadrature,
                                                update_quadrature_points);

      for (const auto &cell : dof_handler->active_cell_iterators())
        {
          if (!cell->is_locally_owned() ||
              particle_handler->n_particles_in_cell(cell) == 0)
            continue;

          // Active neighbors include the current cell as well
          const auto active_neighbors =
            LetheGridTools::find_cells_around_cell<dim>(vertices_to_cell, cell);

          // Locations of the quadrature points of the neighboring cells
          std::vector<std::vector<Point<dim>>> neighbor_quadrature_points(
            active_neighbors.size());
          for (unsigned int m = 0; m < active_neighbors.size(); ++m)
            {
              fe_values_quadrature_points.reinit(active_neighbors[m]);
              neighbor_quadrature_points[m] =
                fe_values_quadrature_points.get_quadrature_points();
            }

          const auto pic = particle_handler->particles_in_cell(cell);
          for (auto &particle : pic)
            {
              auto         particle_properties = particle.get_properties();
              const double r_particle =
                particle_properties[PropertiesIndex::dp] * 0.5;

              particle_temperature_value =
                particle_properties[PropertiesIndex::T];
              const double particle_permittivity_imag =
                permittivity_model->phase_2_value(particle_field_values).imag();
              const double particle_permeability_imag =
                permeability_model->phase_2_value(particle_field_values).imag();

              // sum_q phi_iq R^E_q and sum_q phi_iq R^H_q, the electric and
              // magnetic powers given to the particle per unit imaginary part
              // of its relative permittivity and permeability
              double electric_power_per_permittivity_imag = 0.;
              double magnetic_power_per_permeability_imag = 0.;
              for (unsigned int m = 0; m < active_neighbors.size(); ++m)
                {
                  // As in the first pass, the filter length is set by the
                  // cell of the quadrature point
                  if (calculate_filter_length_from_cell)
                    filter_length = calculate_filter_length_from_cell_measure(
                      active_neighbors[m]->measure());

                  const types::global_dof_index first_point_index =
                    active_neighbors[m]->global_active_cell_index() *
                    n_q_points;

                  for (unsigned int q = 0; q < n_q_points; ++q)
                    {
                      const double filter_value = evaluate_filter<filter_type>(
                        r_particle,
                        filter_length,
                        particle.get_location().distance(
                          neighbor_quadrature_points[m][q]));
                      if (filter_value == 0.)
                        continue;

                      // phi_iq, with the same expression as in the first pass
                      const double solid_fraction_contribution =
                        (M_PI * Utilities::fixed_power<dim>(r_particle * 2.0) /
                         (2 * dim)) /
                        particle_properties
                          [PropertiesIndex::volumetric_contribution] *
                        filter_value;

                      electric_power_per_permittivity_imag +=
                        solid_fraction_contribution *
                        electric_power_per_weight(first_point_index + q);
                      magnetic_power_per_permeability_imag +=
                        solid_fraction_contribution *
                        magnetic_power_per_weight(first_point_index + q);
                    }
                }

              // Q_i, added to the heat sources of the particle, which are
              // reset at the beginning of each CFD time step
              const double particle_heat_source =
                particle_permittivity_imag *
                  electric_power_per_permittivity_imag +
                particle_permeability_imag *
                  magnetic_power_per_permeability_imag;
              particle_properties[PropertiesIndex::heat_source_term] +=
                particle_heat_source;
              power_given_to_particles += particle_heat_source;
            }
        }

      // Powers summed over all the processes. The power given to the particles
      // equals the dissipated power minus the lost power, up to round-off.
      const MPI_Comm mpi_communicator = triangulation->get_mpi_communicator();
      ParticleElectromagneticPowers electromagnetic_powers;
      electromagnetic_powers.dissipated_power =
        Utilities::MPI::sum(dissipated_power, mpi_communicator);
      electromagnetic_powers.dissipated_power_lost =
        Utilities::MPI::sum(dissipated_power_lost, mpi_communicator);
      electromagnetic_powers.power_given_to_particles =
        Utilities::MPI::sum(power_given_to_particles, mpi_communicator);

      return electromagnetic_powers;
    }
  else
    {
      AssertThrow(
        false,
        ExcMessage(
          "The electromagnetic heat source of the particles requires thermal "
          "particles (solver type = dem_mp)."));
      return ParticleElectromagneticPowers();
    }
}



template <int dim, typename PropertiesIndex>
template <typename VectorType>
void
ParticleProjector<dim, PropertiesIndex>::
  calculate_particle_fluid_forces_projection(
    const Parameters::CFDDEM      &cfd_dem_parameters,
    DoFHandler<dim>               &fluid_dof_handler,
    const VectorType              &present_velocity_pressure_solution,
    const std::vector<VectorType> &previous_velocity_pressure_solution,
    const Tensor<1, 3>            &gravity,
    NavierStokesScratchData<dim>   scratch_data)
{
  // If the mode to calculate the void fraction is function, then the VANS
  // solver is running with a user defined function so there are no
  // particle-fluid force yet the simulation is a valid simulation.
  if (void_fraction_parameters->mode == Parameters::VoidFractionMode::function)
    {
      zero_out_and_ghost_auxiliary_fields();
      return;
    }

  // If the mode is either SPM or PCM, then information required for the
  // projection is not available. Consequently, we should throw and not
  // continue.
  AssertThrow(
    void_fraction_parameters->mode == Parameters::VoidFractionMode::qcm,
    ExcMessage(
      "The projection of the particle-fluid force onto the mesh requires that the QCM method be used for the calculation of the void fraction."));


  // We aim to project the particle-fluid forces. To maximize code reuse, we
  // currently reuse the particle-fluid force model architecture. The
  // projection follows the following steps:
  // 1. We set up the particle-fluid assemblers that we wish to use
  // 2. We loop over the cells:
  //    A. Reinit the scratch data for the fluid solution
  //    B. Using the assembler, gather the particle-fluid forces onto the
  //    particles themselve in the fem_force field. TODO - The drag force will
  //    need to be seperated into another particle-fluid force if we wish this
  //    to work for implicit drag formulation.
  // At the end of this step, all of the particle forces will have been
  // summed/gather onto the particles


  // 1. We setup the particle-fluid assemblers that we use.

  // Assemblers for the particle_fluid interactions
  std::vector<std::shared_ptr<ParticleFluidAssemblerBase<dim, PropertiesIndex>>>
    particle_fluid_assemblers;

  if (cfd_dem_parameters.drag_force == true)
    {
      // Particle_Fluid Interactions Assembler
      if (cfd_dem_parameters.drag_model == Parameters::DragModel::difelice)
        {
          // DiFelice Model drag Assembler
          particle_fluid_assemblers.push_back(
            std::make_shared<VANSAssemblerDiFelice<dim, PropertiesIndex>>(
              cfd_dem_parameters));
        }

      if (cfd_dem_parameters.drag_model == Parameters::DragModel::rong)
        {
          // Rong Model drag Assembler
          particle_fluid_assemblers.push_back(
            std::make_shared<VANSAssemblerRong<dim, PropertiesIndex>>(
              cfd_dem_parameters));
        }

      if (cfd_dem_parameters.drag_model == Parameters::DragModel::dallavalle)
        {
          // Dallavalle Model drag Assembler
          particle_fluid_assemblers.push_back(
            std::make_shared<VANSAssemblerDallavalle<dim, PropertiesIndex>>(
              cfd_dem_parameters));
        }

      if (cfd_dem_parameters.drag_model == Parameters::DragModel::kochhill)
        {
          // Koch and Hill Model drag Assembler
          particle_fluid_assemblers.push_back(
            std::make_shared<VANSAssemblerKochHill<dim, PropertiesIndex>>(
              cfd_dem_parameters));
        }
      if (cfd_dem_parameters.drag_model == Parameters::DragModel::beetstra)
        {
          // Beetstra drag model assembler
          particle_fluid_assemblers.push_back(
            std::make_shared<VANSAssemblerBeetstra<dim, PropertiesIndex>>(
              cfd_dem_parameters));
        }
      if (cfd_dem_parameters.drag_model == Parameters::DragModel::gidaspow)
        {
          // Gidaspow Model drag Assembler
          particle_fluid_assemblers.push_back(
            std::make_shared<VANSAssemblerGidaspow<dim, PropertiesIndex>>(
              cfd_dem_parameters));
        }
    }

  if (cfd_dem_parameters.buoyancy_force == true)
    // Buoyancy Force Assembler
    particle_fluid_assemblers.push_back(
      std::make_shared<VANSAssemblerBuoyancy<dim, PropertiesIndex>>(gravity));

  if (cfd_dem_parameters.saffman_lift_force == true)
    // Saffman Mei Lift Force Assembler
    particle_fluid_assemblers.push_back(
      std::make_shared<VANSAssemblerSaffmanMei<dim, PropertiesIndex>>());

  if (cfd_dem_parameters.magnus_lift_force == true)
    // Magnus Lift Force Assembler
    particle_fluid_assemblers.push_back(
      std::make_shared<VANSAssemblerMagnus<dim, PropertiesIndex>>());

  if (cfd_dem_parameters.rotational_viscous_torque == true)
    // Viscous Torque Assembler
    particle_fluid_assemblers.push_back(
      std::make_shared<VANSAssemblerViscousTorque<dim, PropertiesIndex>>());

  if (cfd_dem_parameters.vortical_viscous_torque == true)
    // Vortical Torque Assembler
    particle_fluid_assemblers.push_back(
      std::make_shared<VANSAssemblerVorticalTorque<dim, PropertiesIndex>>());


  if (cfd_dem_parameters.pressure_force == true)
    // Pressure Force
    particle_fluid_assemblers.push_back(
      std::make_shared<VANSAssemblerPressureForce<dim, PropertiesIndex>>(
        cfd_dem_parameters));

  if (cfd_dem_parameters.shear_force == true)
    // Shear Force
    particle_fluid_assemblers.push_back(
      std::make_shared<VANSAssemblerShearForce<dim, PropertiesIndex>>(
        cfd_dem_parameters));


  scratch_data.enable_void_fraction(*fe, *quadrature, *mapping);

  scratch_data.enable_particle_fluid_interactions(
    particle_handler->n_global_max_particles_per_cell(), true);

  for (const auto &cell : fluid_dof_handler.active_cell_iterators())
    {
      if (cell->is_locally_owned())
        {
          // A. We reinit the scratch data at the particle location for the
          // void fraction and the velocity. This is what we will require to
          // calculate the particle-fluid forces.
          typename DoFHandler<dim>::active_cell_iterator void_fraction_cell(
            &(this->dof_handler->get_triangulation()),
            cell->level(),
            cell->index(),
            &(*this->dof_handler));

          scratch_data.reinit_void_fraction(
            void_fraction_cell,
            *this->void_fraction_locally_relevant,
            *this->previous_void_fraction);


          // Physics properties must be calculated before the particle-fluid
          // interaction is calculated.
          scratch_data.calculate_physical_properties();

          // We need to check if the function is called with deal.II vectors
          // or not. If it is called with deal.II vectors, then the vector
          // type of the void fraction will not match the vector type of the
          // velocity. In that case, we need to use the deal.II vector version
          // of the void fraction to ensure consistency.
          if constexpr (std::is_same_v<
                          VectorType,
                          LinearAlgebra::distributed::Vector<double>>)
            {
              scratch_data
                .template reinit_particle_fluid_interactions<PropertiesIndex>(
                  cell,
                  void_fraction_cell,
                  present_velocity_pressure_solution,
                  previous_velocity_pressure_solution[0],
                  void_fraction_solution,
                  *particle_handler,
                  cfd_dem_parameters.drag_coupling);
            }
          else
            {
              // In this case the global vector type is not a deal.II vector.
              scratch_data
                .template reinit_particle_fluid_interactions<PropertiesIndex>(
                  cell,
                  void_fraction_cell,
                  present_velocity_pressure_solution,
                  previous_velocity_pressure_solution[0],
                  *this->void_fraction_locally_relevant,
                  *particle_handler,
                  cfd_dem_parameters.drag_coupling);
            }


          // B. We loop over the particle-fluid assembler and calculate the
          // total particle-fluid coupling force.
          for (auto &pf_assembler : particle_fluid_assemblers)
            {
              pf_assembler->calculate_particle_fluid_interactions(scratch_data);
            }
        }
    }

  // Ghost particles need to be updated to take into account the new drag
  // force
  particle_handler->update_ghost_particles();

  // We project both the fluid force (without drag) and the drag force.
  // We do not announce the string since the projection can be called
  // multiple times if this is a non-linear problem and the coupling is
  // implicit.
  calculate_field_projection(fluid_force_on_particles_two_way_coupling);
  calculate_field_projection(fluid_drag_on_particles);
  calculate_field_projection(particle_velocity);
  calculate_field_projection(momentum_transfer_coefficient);
}

template void
ParticleProjector<2, DEM::CFDDEMProperties::PropertiesIndex>::
  calculate_particle_fluid_forces_projection(
    const Parameters::CFDDEM            &cfd_dem_parameters,
    DoFHandler<2>                       &dof_handler,
    const GlobalVectorType              &fluid_solution,
    const std::vector<GlobalVectorType> &fluid_previous_solutions,
    const Tensor<1, 3>                  &gravity,
    NavierStokesScratchData<2>           scratch_data);

template void
ParticleProjector<2, DEM::CFDDEMMPProperties::PropertiesIndex>::
  calculate_particle_fluid_forces_projection(
    const Parameters::CFDDEM            &cfd_dem_parameters,
    DoFHandler<2>                       &dof_handler,
    const GlobalVectorType              &fluid_solution,
    const std::vector<GlobalVectorType> &fluid_previous_solutions,
    const Tensor<1, 3>                  &gravity,
    NavierStokesScratchData<2>           scratch_data);

template void
ParticleProjector<3, DEM::CFDDEMProperties::PropertiesIndex>::
  calculate_particle_fluid_forces_projection(
    const Parameters::CFDDEM            &cfd_dem_parameters,
    DoFHandler<3>                       &dof_handler,
    const GlobalVectorType              &fluid_solution,
    const std::vector<GlobalVectorType> &fluid_previous_solutions,
    const Tensor<1, 3>                  &gravity,
    NavierStokesScratchData<3>           scratch_data);

template void
ParticleProjector<3, DEM::CFDDEMMPProperties::PropertiesIndex>::
  calculate_particle_fluid_forces_projection(
    const Parameters::CFDDEM            &cfd_dem_parameters,
    DoFHandler<3>                       &dof_handler,
    const GlobalVectorType              &fluid_solution,
    const std::vector<GlobalVectorType> &fluid_previous_solutions,
    const Tensor<1, 3>                  &gravity,
    NavierStokesScratchData<3>           scratch_data);

#ifndef LETHE_USE_LDV
template void
ParticleProjector<2, DEM::CFDDEMProperties::PropertiesIndex>::
  calculate_particle_fluid_forces_projection(
    const Parameters::CFDDEM                         &cfd_dem_parameters,
    DoFHandler<2>                                    &dof_handler,
    const LinearAlgebra::distributed::Vector<double> &fluid_solution,
    const std::vector<LinearAlgebra::distributed::Vector<double>>
                              &fluid_previous_solutions,
    const Tensor<1, 3>        &gravity,
    NavierStokesScratchData<2> scratch_data);

template void
ParticleProjector<2, DEM::CFDDEMMPProperties::PropertiesIndex>::
  calculate_particle_fluid_forces_projection(
    const Parameters::CFDDEM                         &cfd_dem_parameters,
    DoFHandler<2>                                    &dof_handler,
    const LinearAlgebra::distributed::Vector<double> &fluid_solution,
    const std::vector<LinearAlgebra::distributed::Vector<double>>
                              &fluid_previous_solutions,
    const Tensor<1, 3>        &gravity,
    NavierStokesScratchData<2> scratch_data);

template void
ParticleProjector<3, DEM::CFDDEMProperties::PropertiesIndex>::
  calculate_particle_fluid_forces_projection(
    const Parameters::CFDDEM                         &cfd_dem_parameters,
    DoFHandler<3>                                    &dof_handler,
    const LinearAlgebra::distributed::Vector<double> &fluid_solution,
    const std::vector<LinearAlgebra::distributed::Vector<double>>
                              &fluid_previous_solutions,
    const Tensor<1, 3>        &gravity,
    NavierStokesScratchData<3> scratch_data);

template void
ParticleProjector<3, DEM::CFDDEMMPProperties::PropertiesIndex>::
  calculate_particle_fluid_forces_projection(
    const Parameters::CFDDEM                         &cfd_dem_parameters,
    DoFHandler<3>                                    &dof_handler,
    const LinearAlgebra::distributed::Vector<double> &fluid_solution,
    const std::vector<LinearAlgebra::distributed::Vector<double>>
                              &fluid_previous_solutions,
    const Tensor<1, 3>        &gravity,
    NavierStokesScratchData<3> scratch_data);
#endif

template <int dim, typename PropertiesIndex>
void
ParticleProjector<dim,
                  PropertiesIndex>::solve_linear_system_and_update_solution()
{
  // Calculate rescale metric as the square root of the volume of the mesh in
  // case rescale is active.
  const double rescale_metric =
    linear_solver_parameters.rescale_residual_by_volume ?
      std::sqrt(GridTools::volume(*triangulation)) :
      1.0;

  // Get the solver's minimum tolerance set in the prm
  const double minimum_absolute_residual =
    linear_solver_parameters.minimum_residual;
  // Get the relative residual set in the prm
  const double relative_residual = linear_solver_parameters.relative_residual;
  // Get the current residual of the system and scale it by the rescale metric
  // if required
  const double current_residual =
    system_rhs_void_fraction.l2_norm() / rescale_metric;
  // Calculate the scaled absolute tolerance of the linear solver
  const double linear_solver_tolerance =
    std::max(minimum_absolute_residual, relative_residual * current_residual);

  if (linear_solver_parameters.verbosity != Parameters::Verbosity::quiet)
    {
      this->pcout << "  -Tolerance of iterative solver is : "
                  << linear_solver_tolerance << std::endl;
    }

  const double non_rescaled_linear_solver_tolerance =
    linear_solver_tolerance * rescale_metric;

  const IndexSet locally_owned_dofs = dof_handler->locally_owned_dofs();

  GlobalVectorType completely_distributed_solution(
    locally_owned_dofs, this->triangulation->get_mpi_communicator());

  // We use the verbosity setting of the void fraction for all projected fields
  const bool print_linear_solver_log(linear_solver_parameters.verbosity !=
                                     Parameters::Verbosity::quiet);

  SolverControl solver_control(linear_solver_parameters.max_iterations,
                               non_rescaled_linear_solver_tolerance,
                               print_linear_solver_log,
                               print_linear_solver_log);

  TrilinosWrappers::SolverCG solver(solver_control);

  //**********************************************
  // Trillinos Wrapper ILU Preconditioner
  //*********************************************
  const unsigned int ilu_fill = linear_solver_parameters.ilu_precond_fill;
  const double       ilu_atol = linear_solver_parameters.ilu_precond_atol;
  const double       ilu_rtol = linear_solver_parameters.ilu_precond_rtol;

  TrilinosWrappers::PreconditionILU::AdditionalData preconditionerOptions(
    ilu_fill, ilu_atol, ilu_rtol, 0);

  ilu_preconditioner = std::make_shared<TrilinosWrappers::PreconditionILU>();

  ilu_preconditioner->initialize(system_matrix_void_fraction,
                                 preconditionerOptions);

  solver.solve(system_matrix_void_fraction,
               completely_distributed_solution,
               system_rhs_void_fraction,
               *ilu_preconditioner);

  if (linear_solver_parameters.verbosity != Parameters::Verbosity::quiet)
    {
      this->pcout << "  -Iterative solver took : " << solver_control.last_step()
                  << " steps to reach a residual norm of "
                  << solver_control.last_value() / rescale_metric << std::endl;
    }

  void_fraction_constraints.distribute(completely_distributed_solution);
  *this->void_fraction_locally_relevant = completely_distributed_solution;

#ifndef LETHE_USE_LDV
  // Perform copy between two vector types to ensure there is a deal.II vector
  convert_vector_trilinos_to_dealii(this->void_fraction_solution,
                                    *this->void_fraction_locally_relevant);
  void_fraction_solution.update_ghost_values();
#else
  void_fraction_solution = *this->void_fraction_locally_relevant;
  void_fraction_solution.update_ghost_values();
#endif
}

template <int dim, typename PropertiesIndex>
void
ParticleProjector<dim, PropertiesIndex>::write_qcm_quadrature_points(
  const std::string &folder,
  const std::string &prefix,
  const unsigned int group_files)
{
  QuadraturePointsDataOut<dim> qp_out;

  const double qcm_smoothing_length =
    void_fraction_parameters->qcm_smoothing_length;
  qp_out.build_patches(
    *dof_handler, *mapping, *quadrature, [&](const auto &cell) {
      // Same filter length as in the QCM void fraction calculation
      return (qcm_smoothing_length > 1e-16) ?
               0.5 * qcm_smoothing_length :
               calculate_filter_length_from_cell_measure(cell->measure());
    });

  PVDHandler pvd_handler;
  write_vtu_and_pvd(pvd_handler,
                    qp_out,
                    folder,
                    prefix,
                    /*time*/ 0.,
                    /*iter*/ 0,
                    group_files,
                    triangulation->get_mpi_communicator());
}
// Pre-compile the 2D and 3D ParticleProjector solver to ensure that the
// library is valid before we actually compile the solver This greatly
// helps with debugging
template class ParticleProjector<2, DEM::CFDDEMProperties::PropertiesIndex>;
template class ParticleProjector<3, DEM::CFDDEMProperties::PropertiesIndex>;
template class ParticleProjector<2, DEM::CFDDEMMPProperties::PropertiesIndex>;
template class ParticleProjector<3, DEM::CFDDEMMPProperties::PropertiesIndex>;
