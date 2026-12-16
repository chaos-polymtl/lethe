// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief Test that the QCM void fraction and the conservative QCM force
 * projection of a uniform lattice of particles are uniform for quadrature rules
 * with unequal weights.
 *
 * Each particle distributes its volume (or its force) among the filters
 * centered at the neighboring quadrature points. The share of a quadrature
 * point must be proportional to the volume that point represents (its JxW).
 * When the share only depended on the filter, a quadrature rule with unequal
 * weights (Gauss with 3 points or more per direction, Gauss-Lobatto) gave a
 * field that oscillated with the period of the cells even for a uniform
 * particle distribution: the void fraction was low at the quadrature points
 * near the cell vertices and high at the ones near the cell centers. The total
 * solid volume and force were still conserved.
 *
 * The test fills a cube of side 0.75 with a lattice of particles (solid
 * fraction of 0.3) and prints the minimum and maximum, at the quadrature points
 * of the interior cells, of the projected void fraction and of the projected
 * force density divided by its uniform value. The interior cells are far enough
 * from the walls not to see the truncation of the filters there. It also prints
 * the solid volume and the force obtained by integrating the projected fields,
 * divided by those of the particles.
 */

// Deal.II includes
#include <deal.II/base/bounding_box.h>
#include <deal.II/base/conditional_ostream.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/quadrature_lib.h>

#include <deal.II/distributed/tria.h>

#include <deal.II/dofs/dof_handler.h>

#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_q1.h>

#include <deal.II/grid/filtered_iterator.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_tools.h>

#include <deal.II/particles/generators.h>
#include <deal.II/particles/particle_handler.h>

// Lethe
#include <core/dem_properties.h>

#include <fem-dem/particle_projector.h>

// Tests
#include <../tests/tests.h>
#include <../tests/tests_utilities.h>

#include <utility>

using namespace dealii;


// Fill an empty particle handler that is ready for CFD-DEM simulation with a
// lattice of particles, one at the center of each cell of a subdivided and
// refined cube
template <int dim>
void
generate_particle_grid(const double              domain_size,
                       const unsigned int        n_subdivisions,
                       const unsigned int        n_refinements,
                       const Triangulation<dim> &background_triangulation,
                       Particles::ParticleHandler<dim> &particle_handler)
{
  parallel::distributed::Triangulation<dim> particle_triangulation(
    MPI_COMM_WORLD);

  GridGenerator::subdivided_hyper_cube(particle_triangulation,
                                       n_subdivisions,
                                       0.,
                                       domain_size);
  particle_triangulation.refine_global(n_refinements);

  const auto my_bounding_box = GridTools::compute_mesh_predicate_bounding_box(
    background_triangulation, IteratorFilters::LocallyOwnedCell());
  const auto global_bounding_boxes =
    Utilities::MPI::all_gather(MPI_COMM_WORLD, my_bounding_box);

  std::vector<std::vector<double>> properties(
    particle_triangulation.n_locally_owned_active_cells(),
    std::vector<double>(DEM::CFDDEMProperties::n_properties, 0.));

  const MappingQ1<dim> mapping;

  Particles::Generators::quadrature_points(particle_triangulation,
                                           QMidpoint<dim>(),
                                           global_bounding_boxes,
                                           particle_handler,
                                           mapping,
                                           properties);

  deallog << "Number of particles inserted: "
          << particle_handler.n_global_particles() << std::endl;
}

// Return true if all the vertices of the cell lie in [lower, upper]^dim
template <int dim, typename CellIteratorType>
bool
cell_is_in_box(const CellIteratorType &cell,
               const double            lower,
               const double            upper)
{
  constexpr double tolerance = 1e-12;
  for (const unsigned int v : cell->vertex_indices())
    for (unsigned int d = 0; std::cmp_less(d, dim); ++d)
      if (cell->vertex(v)[d] < lower - tolerance ||
          cell->vertex(v)[d] > upper + tolerance)
        return false;
  return true;
}

// Write a value with a fixed number of decimals
std::string
to_fixed(const double value, const unsigned int n_decimals)
{
  std::ostringstream stream;
  stream << std::fixed << std::setprecision(n_decimals) << value;
  return stream.str();
}

void
test_uniform_lattice(
  const unsigned int                           fe_degree,
  const Parameters::VoidFractionQuadratureRule quadrature_rule,
  const std::string                           &label)
{
  deallog << label << std::endl;

  // Cube of side 0.75 split into 3^3 coarse cells, refined once into 6^3 cells
  // of size h = 0.125
  constexpr double domain_size   = 0.75;
  constexpr double domain_volume = domain_size * domain_size * domain_size;
  constexpr unsigned int n_subdivisions = 3;
  constexpr unsigned int n_refinements  = 1;
  // Lattice of 24^3 particles (the 3^3 coarse cells refined 3 times), 4 per
  // cell in each direction
  constexpr unsigned int n_particle_refinements = 3;
  constexpr double       target_solid_fraction  = 0.3;
  // Filter radius of 0.1, smaller than the cell size as QCM requires
  constexpr double qcm_smoothing_length = 0.2;
  // The interior cells lie in [0.25, 0.5]^3: their quadrature points are at
  // least 0.25 from the walls, more than twice the reach of a filter (filter
  // radius + particle radius = 0.113)
  constexpr double interior_lower = 0.25;
  constexpr double interior_upper = 0.5;

  parallel::distributed::Triangulation<3> triangulation(MPI_COMM_WORLD);
  GridGenerator::subdivided_hyper_cube(triangulation,
                                       n_subdivisions,
                                       0.,
                                       domain_size);
  triangulation.refine_global(n_refinements);

  const MappingQ1<3>            mapping;
  Particles::ParticleHandler<3> particle_handler;
  particle_handler.initialize(triangulation,
                              mapping,
                              DEM::CFDDEMProperties::n_properties);

  generate_particle_grid(domain_size,
                         n_subdivisions,
                         n_particle_refinements,
                         triangulation,
                         particle_handler);

  // The particles fill the domain, so the particle volume is the solid volume
  // divided by the number of particles. Every particle carries the same force,
  // so the uniform force density is the total force divided by the domain
  // volume.
  const unsigned int n_particles = particle_handler.n_global_particles();
  const double       particle_volume =
    target_solid_fraction * domain_volume / n_particles;
  const double       dp = std::cbrt(6. * particle_volume / numbers::PI);
  const Tensor<1, 3> total_force({1., 2., 3.});

  for (auto &particle : particle_handler)
    {
      auto particle_properties = particle.get_properties();
      particle_properties[DEM::CFDDEMProperties::dp] = dp;
      for (unsigned int d = 0; d < 3; ++d)
        particle_properties
          [DEM::CFDDEMProperties::fem_force_two_way_coupling_x + d] =
            total_force[d] / n_particles;
    }

  // Exchange ghost particles after particle_triangulation has gone out of scope
  // so that its destructor does not overlap with MPI operations from the ghost
  // exchange.
  particle_handler.exchange_ghost_particles(true);

  // Default parameters, with the quadrature rule of the case and its default
  // number of points for the degree
  std::shared_ptr<Parameters::VoidFractionParameters<3>>
    void_fraction_parameters = make_default_void_fraction_parameters();
  void_fraction_parameters->qcm_smoothing_length = qcm_smoothing_length;
  void_fraction_parameters->quadrature_rule      = quadrature_rule;
  void_fraction_parameters->n_quadrature_points  = 0;

  Parameters::LinearSolver linear_solver_parameters =
    make_default_linear_solver();
  linear_solver_parameters.verbosity         = Parameters::Verbosity::quiet;
  linear_solver_parameters.minimum_residual  = 1e-13;
  linear_solver_parameters.relative_residual = 1e-10;
  linear_solver_parameters.max_iterations    = 1000;

  // The log of the projector is not part of the test
  ConditionalOStream pcout(std::cout, false);

  BoundaryConditions::FluidDynamicsBoundaryConditions<3> boundary_conditions;

  ParticleProjector<3, DEM::CFDDEMProperties::PropertiesIndex>
    particle_projector(&triangulation,
                       void_fraction_parameters,
                       linear_solver_parameters,
                       &particle_handler,
                       fe_degree,
                       false,
                       pcout);

  particle_projector.setup_dofs();
  particle_projector.setup_constraints(boundary_conditions);

  particle_projector.calculate_void_fraction(0.);
  particle_projector.calculate_field_projection(
    particle_projector.fluid_force_on_particles_two_way_coupling);

  // Void fraction at the quadrature points of the projection
  FEValues<3>         fe_values_void_fraction(*particle_projector.mapping,
                                      *particle_projector.fe,
                                      *particle_projector.quadrature,
                                      update_values | update_JxW_values);
  std::vector<double> void_fraction_values(
    fe_values_void_fraction.n_quadrature_points);

  double solid_volume      = 0.;
  double min_void_fraction = std::numeric_limits<double>::max();
  double max_void_fraction = std::numeric_limits<double>::lowest();
  for (const auto &cell :
       particle_projector.dof_handler->active_cell_iterators())
    {
      if (!cell->is_locally_owned())
        continue;

      fe_values_void_fraction.reinit(cell);
      fe_values_void_fraction.get_function_values(
        particle_projector.void_fraction_solution, void_fraction_values);
      const bool interior =
        cell_is_in_box<3>(cell, interior_lower, interior_upper);

      for (unsigned int q = 0; q < fe_values_void_fraction.n_quadrature_points;
           ++q)
        {
          solid_volume +=
            fe_values_void_fraction.JxW(q) * (1. - void_fraction_values[q]);
          if (interior)
            {
              min_void_fraction =
                std::min(min_void_fraction, void_fraction_values[q]);
              max_void_fraction =
                std::max(max_void_fraction, void_fraction_values[q]);
            }
        }
    }
  solid_volume      = Utilities::MPI::sum(solid_volume, MPI_COMM_WORLD);
  min_void_fraction = Utilities::MPI::min(min_void_fraction, MPI_COMM_WORLD);
  max_void_fraction = Utilities::MPI::max(max_void_fraction, MPI_COMM_WORLD);

  // Force density at the quadrature points of the projection, divided by its
  // uniform value component by component
  const auto &force_projection =
    particle_projector.fluid_force_on_particles_two_way_coupling;
  FEValues<3>                      fe_values_force(*particle_projector.mapping,
                              *force_projection.fe,
                              *particle_projector.quadrature,
                              update_values | update_JxW_values);
  const FEValuesExtractors::Vector force_extractor(0);
  std::vector<Tensor<1, 3>> force_values(fe_values_force.n_quadrature_points);

  Tensor<1, 3> projected_force;
  double       min_force_ratio = std::numeric_limits<double>::max();
  double       max_force_ratio = std::numeric_limits<double>::lowest();
  for (const auto &cell : force_projection.dof_handler->active_cell_iterators())
    {
      if (!cell->is_locally_owned())
        continue;

      fe_values_force.reinit(cell);
      fe_values_force[force_extractor].get_function_values(
        force_projection.particle_field_solution, force_values);
      const bool interior =
        cell_is_in_box<3>(cell, interior_lower, interior_upper);

      for (unsigned int q = 0; q < fe_values_force.n_quadrature_points; ++q)
        {
          projected_force += fe_values_force.JxW(q) * force_values[q];
          if (interior)
            for (unsigned int d = 0; d < 3; ++d)
              {
                const double ratio =
                  force_values[q][d] * domain_volume / total_force[d];
                min_force_ratio = std::min(min_force_ratio, ratio);
                max_force_ratio = std::max(max_force_ratio, ratio);
              }
        }
    }
  projected_force = Utilities::MPI::sum(projected_force, MPI_COMM_WORLD);
  min_force_ratio = Utilities::MPI::min(min_force_ratio, MPI_COMM_WORLD);
  max_force_ratio = Utilities::MPI::max(max_force_ratio, MPI_COMM_WORLD);

  deallog << "Interior void fraction: min " << to_fixed(min_void_fraction, 3)
          << " max " << to_fixed(max_void_fraction, 3) << " (uniform value "
          << to_fixed(1. - target_solid_fraction, 3) << ")" << std::endl;
  deallog << "Solid volume of the projection / of the particles: "
          << to_fixed(solid_volume / (n_particles * particle_volume), 6)
          << std::endl;
  deallog << "Interior force density / uniform value: min "
          << to_fixed(min_force_ratio, 3) << " max "
          << to_fixed(max_force_ratio, 3) << std::endl;
  deallog << "Force of the projection / of the particles:";
  for (unsigned int d = 0; d < 3; ++d)
    deallog << " " << to_fixed(projected_force[d] / total_force[d], 6);
  deallog << std::endl;
}

int
main(int argc, char *argv[])
{
  try
    {
      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
      mpi_initlog();

      test_uniform_lattice(1,
                           Parameters::VoidFractionQuadratureRule::gauss,
                           "FE_Q(1), QGauss(2)");
      test_uniform_lattice(2,
                           Parameters::VoidFractionQuadratureRule::gauss,
                           "FE_Q(2), QGauss(3)");
      test_uniform_lattice(3,
                           Parameters::VoidFractionQuadratureRule::gauss,
                           "FE_Q(3), QGauss(4)");
      test_uniform_lattice(
        2,
        Parameters::VoidFractionQuadratureRule::gauss_lobatto,
        "FE_Q(2), QGaussLobatto(4)");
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
