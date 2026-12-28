// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief Tests the Anderson-Jackson filter on a uniform flow around a solid in
 * a periodic domain.
 *
 * The solid volume fractions are compared with closed forms:
 * - with a spherical kernel that encloses the solid, the solid volume fraction
 *   at the center of the solid is the ratio of their volumes. It is checked for
 *   a sphere and for a rotated box, with a coarse and a fine quadrature of the
 *   cut cells;
 * - away from the center of a sphere, it is the volume of the intersection of
 *   two balls;
 * - with a gaussian kernel, it is the mass of the kernel in the sphere.
 *
 * The integral of the solid volume fraction must be equal to the volume of the
 * solid, and the filtered velocity and pressure must be the uniform ones. In
 * the last case, the solid is larger than the kernel, and the averages are
 * undefined and set to zero at the filter centers that see no fluid.
 *
 * The output does not depend on the number of processes.
 */

// Deal.II includes
#include <deal.II/base/function.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/mpi_remote_point_evaluation.h>
#include <deal.II/base/point.h>
#include <deal.II/base/tensor.h>
#include <deal.II/base/utilities.h>

#include <deal.II/numerics/vector_tools_evaluate.h>

// Lethe
#include <core/parameters_cfd_dem.h>
#include <core/shape.h>
#include <core/utilities.h>

#include <fem-dem/anderson_jackson_filter.h>

#include <cmath>
#include <map>
#include <memory>
#include <numbers>
#include <string>
#include <vector>

// Tests (with common definitions)
#include <../tests/fem-dem/anderson_jackson_filter_test_utilities.h>

#include <../tests/tests.h>

using std::numbers::pi;

/**
 * @brief Return the volume of a ball.
 */
template <int dim>
double
ball_volume(const double radius)
{
  return (dim == 2 ? pi : 4. / 3. * pi) * Utilities::fixed_power<dim>(radius);
}

/**
 * @brief Return the volume of the intersection of two balls of radii r and R
 * whose centers are at a distance d.
 */
template <int dim>
double
intersection_volume(const double r, const double R, const double d)
{
  if constexpr (dim == 2)
    return r * r * std::acos((d * d + r * r - R * R) / (2. * d * r)) +
           R * R * std::acos((d * d + R * R - r * r) / (2. * d * R)) -
           0.5 *
             std::sqrt((-d + r + R) * (d + r - R) * (d - r + R) * (d + r + R));
  else
    return pi * (r + R - d) * (r + R - d) *
           (d * d + 2. * d * (r + R) - 3. * (R - r) * (R - r)) / (12. * d);
}

/**
 * @brief Return the mass of a gaussian of unit standard deviation in the ball
 * of radius c centered on it.
 */
template <int dim>
double
gaussian_mass(const double c)
{
  if constexpr (dim == 2)
    return 1. - std::exp(-0.5 * c * c);
  else
    return std::erf(c / std::numbers::sqrt2) -
           std::sqrt(2. / pi) * c * std::exp(-0.5 * c * c);
}

/**
 * @brief Filter a uniform flow around a solid centered in the domain.
 *
 * @param[in] label Description of the solid.
 *
 * @param[in] solid Solid.
 *
 * @param[in] solid_volume Exact volume of the solid.
 *
 * @param[in] filter_parameters Parameters of the filter.
 *
 * @param[in] exact_solid_volume_fractions Exact solid volume fractions, keyed
 * by the distance to the center of the domain in direction x.
 */
template <int dim>
void
test(const std::string                       &label,
     const std::shared_ptr<Shape<dim>>       &solid,
     const double                             solid_volume,
     const Parameters::AndersonJacksonFilter &filter_parameters,
     const std::map<double, double>          &exact_solid_volume_fractions)
{
  const std::vector<double> uniform_values(dim + 1, 2.);
  const FluidProblem<dim>   problem(dim == 2 ? 2 : 1,
                                  1,
                                  Functions::ConstantFunction<dim>(
                                    uniform_values),
                                  true);

  using Filter = AndersonJacksonFilter<dim>;
  Filter filter(filter_parameters,
                problem.dof_handler,
                problem.mapping,
                problem.boundary_conditions);
  filter.apply(problem.solution, {solid});

  const auto &statistics = filter.get_statistics();
  deallog << dim << "D, " << label << ", "
          << enum_to_string(filter_parameters.kernel_type)
          << " kernel, cut cell subdivisions "
          << filter_parameters.cut_cell_subdivisions << std::endl;
  deallog << "  Fluid, solid and cut cells:        " << statistics.n_fluid_cells
          << " " << statistics.n_solid_cells << " " << statistics.n_cut_cells
          << std::endl;
  deallog << "  Volume of the solid (exact):       " << statistics.solid_volume
          << " (" << solid_volume << ")" << std::endl;
  deallog << "  Integral of the solid fraction:    "
          << statistics.solid_volume_fraction_integral << std::endl;

  std::vector<Point<dim>> points;
  for (const auto &[distance, fraction] : exact_solid_volume_fractions)
    {
      Point<dim> point;
      for (int d = 0; d < dim; ++d)
        point[d] = 0.5;
      point[0] += distance;
      points.push_back(point);
    }
  Utilities::MPI::RemotePointEvaluation<dim> point_evaluation;
  const auto filtered_values = VectorTools::point_values<Filter::n_components>(
    problem.mapping,
    filter.get_dof_handler(),
    filter.get_filtered_fields(),
    points,
    point_evaluation);
  unsigned int i = 0;
  for (const auto &[distance, fraction] : exact_solid_volume_fractions)
    deallog << "  Solid fraction at " << distance << " (exact): "
            << filtered_values[i++][Filter::solid_volume_fraction_component]
            << " (" << fraction << ")" << std::endl;

  deallog << "  Undefined averages:                "
          << statistics.n_undefined_averages << std::endl;
  if (statistics.n_undefined_averages == 0)
    {
      std::map<unsigned int, double> expected_values;
      for (int c = 0; c < dim + 1; ++c)
        expected_values[c] = uniform_values[c];
      deallog << "  Velocity and pressure recovered:   "
              << (maximum_error(filter, expected_values) < 1e-12 ? "yes" : "no")
              << std::endl;
    }
  else
    deallog << "  Velocity, pressure and valid at the center: "
            << filtered_values[0][0] << " "
            << filtered_values[0][Filter::pressure_component] << " "
            << filtered_values[0][Filter::valid_component] << std::endl;
}

/**
 * @brief Filter the flow around the different solids.
 */
template <int dim>
void
test_solids()
{
  using Parameters::FilterKernelType;

  Point<dim> center;
  for (int d = 0; d < dim; ++d)
    center[d] = 0.5;

  // Spherical kernel that encloses the solid
  constexpr double radius        = 0.2;
  constexpr double kernel_radius = 0.35;
  constexpr double distance      = 0.25;
  const auto       sphere =
    std::make_shared<Sphere<dim>>(radius, center, Tensor<1, 3>());
  Tensor<1, dim> half_lengths;
  half_lengths[0] = 0.25;
  half_lengths[1] = 0.15;
  if constexpr (dim == 3)
    half_lengths[2] = 0.1;
  const auto box =
    std::make_shared<HyperRectangle<dim>>(half_lengths,
                                          center,
                                          Tensor<1, 3>({0.2, 0.4, 0.6}));
  double box_volume = 1.;
  for (int d = 0; d < dim; ++d)
    box_volume *= 2. * half_lengths[d];

  for (const unsigned int cut_cell_subdivisions : {1, 4})
    {
      const Parameters::AndersonJacksonFilter filter_parameters = {
        .kernel_type           = FilterKernelType::spherical,
        .filter_width          = kernel_radius,
        .cut_cell_subdivisions = cut_cell_subdivisions};
      test<dim>("sphere",
                sphere,
                ball_volume<dim>(radius),
                filter_parameters,
                {{0.,
                  ball_volume<dim>(radius) / ball_volume<dim>(kernel_radius)},
                 {distance,
                  intersection_volume<dim>(radius, kernel_radius, distance) /
                    ball_volume<dim>(kernel_radius)}});
      test<dim>("rotated box",
                box,
                box_volume,
                filter_parameters,
                {{0., box_volume / ball_volume<dim>(kernel_radius)}});
    }

  // Gaussian kernel
  constexpr double standard_deviation = 0.1;
  constexpr double cutoff             = 3.5;
  test<dim>("sphere",
            sphere,
            ball_volume<dim>(radius),
            {.kernel_type     = FilterKernelType::gaussian,
             .filter_width    = standard_deviation,
             .gaussian_cutoff = cutoff},
            {{0.,
              gaussian_mass<dim>(radius / standard_deviation) /
                gaussian_mass<dim>(cutoff)}});
}

int
main(int argc, char *argv[])
{
  try
    {
      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
      mpi_initlog();
      deallog << std::setprecision(7);

      test_solids<2>();
      test_solids<3>();

      // Sphere larger than the kernel
      constexpr double large_radius = 0.4;
      test<2>("large sphere",
              std::make_shared<Sphere<2>>(large_radius,
                                          Point<2>(0.5, 0.5),
                                          Tensor<1, 3>()),
              ball_volume<2>(large_radius),
              {.kernel_type  = Parameters::FilterKernelType::spherical,
               .filter_width = 0.1},
              {{0., 1.}});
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
