// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief Tests the Anderson-Jackson filter near the boundaries and on hanging
 * nodes.
 *
 * The flow is a Couette flow u = (y, 0) of uniform pressure in the unit square
 * (cube), between a fixed wall at y = 0 and a wall moving at the velocity
 * (1, 0) at y = 1. The other sides are outlets. The cells below y = 0.25 are
 * refined, which creates hanging nodes at y = 0.25.
 *
 * The kernel mass is 1/2 on the walls and 1/4 at the corner between a wall and
 * an outlet. Depending on the parameters, the fluid volume fraction is equal to
 * this mass, to one if the volume fractions are normalized, or it includes the
 * part of the kernel beyond the walls. The latter leads to one on the walls and
 * to 1/4 + 1/2 * 3/4 = 5/8 at the corner, where half of the exterior of the
 * domain is attributed to the wall. This fluid moves at the velocity of the
 * wall, which halves the deviation of the filtered velocity from the exact one
 * on the walls. At y = 0.625, the kernel does not reach the boundaries and the
 * filtered velocity is exact. The filtered pressure must be uniform at all the
 * nodes, including the hanging nodes.
 *
 * The output does not depend on the number of processes.
 */

// Deal.II includes
#include <deal.II/base/function.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/mpi_remote_point_evaluation.h>
#include <deal.II/base/parameter_handler.h>
#include <deal.II/base/parsed_function.h>
#include <deal.II/base/point.h>

#include <deal.II/numerics/vector_tools_evaluate.h>

// Lethe
#include <core/fluid_dynamics_boundary_conditions.h>
#include <core/parameters_cfd_dem.h>

#include <fem-dem/anderson_jackson_filter.h>

#include <memory>
#include <string>
#include <vector>

// Tests (with common definitions)
#include <../tests/fem-dem/anderson_jackson_filter_test_utilities.h>

#include <../tests/tests.h>

/**
 * @brief Set the expression of a parsed function.
 */
template <int dim>
void
set_expression(Functions::ParsedFunction<dim> &function,
               const std::string              &expression)
{
  ParameterHandler prm;
  Functions::ParsedFunction<dim>::declare_parameters(prm, 1, expression);
  function.parse_parameters(prm);
}

template <int dim>
void
test()
{
  using BoundaryConditions::FluidDynamicsBoundaryType;

  using Filter = AndersonJacksonFilter<dim>;

  constexpr double                       pressure = 2.;
  const FunctionFromFunctionObjects<dim> couette_flow(
    [&](const Point<dim> &point, const unsigned int component) {
      if (component == 0)
        return point[1];
      return component == Filter::pressure_component ? pressure : 0.;
    },
    dim + 1);
  FluidProblem<dim> problem(1, 1, couette_flow, false, 0.25);

  auto &boundary_conditions = problem.boundary_conditions;
  for (int id = 0; id < 2 * dim; ++id)
    boundary_conditions.type[id] = FluidDynamicsBoundaryType::outlet;
  boundary_conditions.type[2] = FluidDynamicsBoundaryType::noslip;
  boundary_conditions.type[3] = FluidDynamicsBoundaryType::function;
  const auto wall_functions =
    std::make_shared<BoundaryConditions::NavierStokesBoundaryFunctions<dim>>();
  set_expression(wall_functions->u, "1");
  set_expression(wall_functions->v, "0");
  set_expression(wall_functions->w, "0");
  boundary_conditions.navier_stokes_functions[3] = wall_functions;

  // Points on the walls, away from the boundaries, and at the corner
  std::vector<Point<dim>> points(4);
  for (Point<dim> &point : points)
    for (int d = 0; d < dim; ++d)
      point[d] = 0.5;
  points[0][1] = 0.;
  points[1][1] = 0.625;
  points[2][1] = 1.;
  points[3][0] = 0.;
  points[3][1] = 1.;

  for (const bool extend_velocity_beyond_walls : {false, true})
    for (const bool normalize_at_domain_boundaries : {false, true})
      {
        Filter filter(
          {.filter_width                   = 0.1,
           .normalize_at_domain_boundaries = normalize_at_domain_boundaries,
           .extend_velocity_beyond_walls   = extend_velocity_beyond_walls},
          problem.dof_handler,
          problem.mapping,
          boundary_conditions);
        filter.apply(problem.solution, {});

        Utilities::MPI::RemotePointEvaluation<dim> point_evaluation;
        const auto                                 filtered_values =
          VectorTools::point_values<Filter::n_components>(
            problem.mapping,
            filter.get_dof_handler(),
            filter.get_filtered_fields(),
            points,
            point_evaluation);

        deallog << dim << "D, "
                << (extend_velocity_beyond_walls ? "extended" : "truncated")
                << " at the walls, "
                << (normalize_at_domain_boundaries ? "normalized" :
                                                     "not normalized")
                << std::endl;
        for (unsigned int i = 0; i < points.size(); ++i)
          deallog << "  At (" << points[i] << "): u = " << filtered_values[i][0]
                  << ", kernel mass = "
                  << filtered_values[i][Filter::kernel_mass_component]
                  << ", fluid volume fraction = "
                  << filtered_values[i][Filter::fluid_volume_fraction_component]
                  << std::endl;
        deallog << "  Pressure recovered: "
                << (maximum_error(filter,
                                  {{Filter::pressure_component, pressure}}) <
                        1e-12 ?
                      "yes" :
                      "no")
                << std::endl;
      }
}

int
main(int argc, char *argv[])
{
  try
    {
      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
      mpi_initlog();
      deallog << std::setprecision(7);

      test<2>();
      test<3>();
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
