// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief Test that the QCM does not divide by zero when the kernel of a
 * particle reaches no quadrature point.
 *
 * The unit cube is refined twice (cell size 0.25) and the QCM uses two Gauss
 * points per direction and a Wendland C2 kernel of support radius 0.1. The
 * nearest quadrature point to a particle located at the center of a cell is at
 * a distance of 0.125, so the kernel of this particle reaches no quadrature
 * point and its volumetric contribution is zero. A second particle, close to a
 * quadrature point, is covered by the kernel. Far from this second particle,
 * the quadrature points are reached by no kernel either.
 *
 * Without the guards against these zero denominators, the void fraction and the
 * (non-conservative) projection of the particle temperature are NaN. With them,
 * the uncovered particle is ignored, the total particle volume is the volume of
 * the covered particle, and both fields are finite.
 */

// Deal.II includes
#include <deal.II/base/bounding_box.h>
#include <deal.II/base/conditional_ostream.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/utilities.h>

#include <deal.II/distributed/tria.h>

#include <deal.II/dofs/dof_handler.h>

#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_q1.h>

#include <deal.II/grid/filtered_iterator.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_tools.h>

#include <deal.II/lac/la_parallel_vector.h>

#include <deal.II/particles/particle_handler.h>

// Lethe
#include <core/dem_properties.h>
#include <core/parameters.h>
#include <core/parameters_cfd_dem.h>
#include <core/vector.h>

#include <fem-dem/particle_projector.h>

#include <cmath>
#include <exception>
#include <memory>
#include <vector>

// Tests
#include <../tests/tests.h>
#include <../tests/tests_utilities.h>

using namespace dealii;

/**
 * @brief Check that every locally owned entry of a vector is finite.
 *
 * @tparam VectorType Type of the vector.
 *
 * @param[in] vector Vector to check.
 *
 * @return True if no locally owned entry of @p vector is NaN or infinite.
 */
template <typename VectorType>
bool
is_finite(const VectorType &vector)
{
  for (const auto &value : vector)
    if (!std::isfinite(value))
      return false;
  return true;
}

void
test()
{
  using PropertiesIndex = DEM::CFDDEMMPProperties::PropertiesIndex;

  // Unit cube refined twice: cells of size 0.25
  parallel::distributed::Triangulation<3> domain_triangulation(MPI_COMM_WORLD);
  GridGenerator::hyper_cube(domain_triangulation, 0., 1., false);
  domain_triangulation.refine_global(2);

  // Two particles: the first at the center of the cell [0.25, 0.5]^3, out of
  // reach of every quadrature point, and the second at a distance of about
  // 0.08 from the quadrature point (0.5528, 0.5528, 0.5528).
  const MappingQ1<3>            mapping;
  Particles::ParticleHandler<3> particle_handler;
  particle_handler.initialize(domain_triangulation,
                              mapping,
                              DEM::CFDDEMMPProperties::n_properties);

  const std::vector<Point<3>> particle_locations = {
    Point<3>(0.375, 0.375, 0.375), Point<3>(0.6, 0.6, 0.6)};
  const double particle_diameter    = 0.02;
  const double particle_temperature = 300.;

  std::vector<std::vector<double>> properties(
    particle_locations.size(),
    std::vector<double>(DEM::CFDDEMMPProperties::n_properties, 0.));
  for (auto &particle_properties : properties)
    {
      particle_properties[PropertiesIndex::dp] = particle_diameter;
      particle_properties[PropertiesIndex::T]  = particle_temperature;
    }

  const auto my_bounding_box = GridTools::compute_mesh_predicate_bounding_box(
    domain_triangulation, IteratorFilters::LocallyOwnedCell());
  const auto global_bounding_boxes =
    Utilities::MPI::all_gather(MPI_COMM_WORLD, my_bounding_box);
  particle_handler.insert_global_particles(particle_locations,
                                           global_bounding_boxes,
                                           properties);
  particle_handler.exchange_ghost_particles(true);

  deallog << "Number of particles inserted: "
          << particle_handler.n_global_particles() << std::endl;

  // QCM with two Gauss points per direction and a Wendland C2 kernel of
  // support radius H = 0.1. The projection of the particle temperature
  // requires an l2 smoothing length > 0.
  std::shared_ptr<Parameters::VoidFractionParameters<3>>
    void_fraction_parameters = make_default_void_fraction_parameters();
  void_fraction_parameters->n_quadrature_points = 2;
  void_fraction_parameters->qcm_filter_type =
    Parameters::QCMFilterType::wendland_c2;
  void_fraction_parameters->qcm_smoothing_length = 0.2;
  void_fraction_parameters->l2_smoothing_length  = 0.1;

  Parameters::LinearSolver linear_solver_parameters =
    make_default_linear_solver();
  linear_solver_parameters.minimum_residual = 1e-12;
  linear_solver_parameters.verbosity        = Parameters::Verbosity::quiet;

  ConditionalOStream pcout(deallog.get_file_stream(), true);

  BoundaryConditions::FluidDynamicsBoundaryConditions<3> boundary_conditions;

  ParticleProjector<3, PropertiesIndex> particle_projector(
    &domain_triangulation,
    void_fraction_parameters,
    linear_solver_parameters,
    &particle_handler,
    1,
    false,
    pcout);

  particle_projector.setup_dofs();
  particle_projector.setup_constraints(boundary_conditions);

  particle_projector.calculate_void_fraction(0.);

  // Volumetric contributions of the two particles
  for (const auto &particle : particle_handler)
    {
      const double volumetric_contribution =
        particle.get_properties()[PropertiesIndex::volumetric_contribution];
      // The uncovered particle is the one in the cell [0.25, 0.5]^3
      if (particle.get_location()[0] < 0.5)
        deallog << "Volumetric contribution of the uncovered particle: "
                << volumetric_contribution << std::endl;
      else
        deallog << "Volumetric contribution of the covered particle is "
                << "positive: "
                << (volumetric_contribution > 0. ? "true" : "false")
                << std::endl;
    }

  deallog << "Void fraction is finite: "
          << (is_finite(particle_projector.void_fraction_solution) ? "true" :
                                                                     "false")
          << std::endl;

  // Integral of the solid fraction, compared to the volume of the covered
  // particle only
  FEValues<3>         fe_values_void_fraction(*particle_projector.mapping,
                                      *particle_projector.fe,
                                      *particle_projector.quadrature,
                                      update_values | update_JxW_values);
  std::vector<double> void_fraction_values(
    fe_values_void_fraction.n_quadrature_points);
  double total_particle_volume = 0.;
  for (const auto &cell :
       particle_projector.dof_handler->active_cell_iterators())
    {
      if (!cell->is_locally_owned())
        continue;

      fe_values_void_fraction.reinit(cell);
      fe_values_void_fraction.get_function_values(
        particle_projector.void_fraction_solution, void_fraction_values);
      for (unsigned int q = 0; q < fe_values_void_fraction.n_quadrature_points;
           ++q)
        total_particle_volume +=
          fe_values_void_fraction.JxW(q) * (1. - void_fraction_values[q]);
    }
  const double covered_particle_volume =
    numbers::PI * Utilities::fixed_power<3>(particle_diameter) / 6.;
  deallog << "Total particle volume / volume of the covered particle: "
          << Utilities::MPI::sum(total_particle_volume, MPI_COMM_WORLD) /
               covered_particle_volume
          << std::endl;

  // Non-conservative projection of the particle temperature
  particle_projector.calculate_particle_temperature_projection();
  deallog << "Projected temperature is finite: "
          << (is_finite(
                *particle_projector.particle_temperature_locally_relevant) ?
                "true" :
                "false")
          << std::endl;
}

int
main(int argc, char *argv[])
{
  try
    {
      initlog();

      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);

      test();
    }
  catch (std::exception &exc)
    {
      std::cerr << std::endl
                << std::endl
                << "----------------------------------------------------"
                << std::endl;
      std::cerr << "Exception on processing: " << std::endl
                << exc.what() << std::endl
                << "Aborting!" << std::endl
                << "----------------------------------------------------"
                << std::endl;
      return 1;
    }
  catch (...)
    {
      std::cerr << std::endl
                << std::endl
                << "----------------------------------------------------"
                << std::endl;
      std::cerr << "Unknown exception!" << std::endl
                << "Aborting!" << std::endl
                << "----------------------------------------------------"
                << std::endl;
      return 1;
    }

  return 0;
}
