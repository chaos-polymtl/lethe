// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief Tests the Anderson-Jackson filter on a uniform flow without solids in
 * a periodic domain.
 *
 * The filtered velocity and pressure must be the uniform ones, and the fluid
 * volume fraction must be one. The filter centers of a uniform mesh of Q1
 * elements all see the same arrangement of quadrature points, so their kernel
 * mass must also be identical: it is not if a contribution is missed or counted
 * twice across the subdomains or the periodic boundaries. This mass must tend
 * to one when the number of quadrature points increases, which verifies the
 * normalization of the kernels. One of the kernels has a support larger than
 * the domain, which covers several of its periodic images, and one of the
 * meshes has periodic boundaries that are not planes.
 *
 * The output does not depend on the number of processes.
 */

// Deal.II includes
#include <deal.II/base/function.h>
#include <deal.II/base/mpi.h>

// Lethe
#include <core/parameters_cfd_dem.h>
#include <core/utilities.h>

#include <fem-dem/anderson_jackson_filter.h>

#include <map>
#include <numeric>
#include <vector>

// Tests (with common definitions)
#include <../tests/fem-dem/anderson_jackson_filter_test_utilities.h>

#include <../tests/tests.h>

template <int dim>
void
test(const unsigned int                       n_refinements,
     const unsigned int                       degree,
     const Parameters::AndersonJacksonFilter &filter_parameters,
     const double                             distortion = 0.)
{
  // Uniform velocity and pressure
  std::vector<double> uniform_values(dim + 1);
  std::iota(uniform_values.begin(), uniform_values.end(), 1.);
  const FluidProblem<dim> problem(n_refinements,
                                  degree,
                                  Functions::ConstantFunction<dim>(
                                    uniform_values),
                                  true,
                                  0.,
                                  distortion);

  using Filter = AndersonJacksonFilter<dim>;
  Filter filter(filter_parameters,
                problem.dof_handler,
                problem.mapping,
                problem.boundary_conditions);
  filter.apply(problem.solution, {});

  std::map<unsigned int, double> expected_values = {
    {Filter::fluid_volume_fraction_component, 1.},
    {Filter::solid_volume_fraction_component, 0.},
    {Filter::valid_component, 1.}};
  for (int c = 0; c < dim + 1; ++c)
    expected_values[c] = uniform_values[c];

  const auto &statistics = filter.get_statistics();
  deallog << dim << "D, degree " << degree << ", "
          << enum_to_string(filter_parameters.kernel_type) << " kernel, width "
          << filter_parameters.filter_width << ", quadrature points "
          << filter_parameters.quadrature_points << ", distortion "
          << distortion << std::endl;
  deallog << "  Kernel mass (min, max):   " << statistics.minimum_kernel_mass
          << " " << statistics.maximum_kernel_mass << std::endl;
  deallog << "  Uniform fields recovered: "
          << (maximum_error(filter, expected_values) < 1e-12 ? "yes" : "no")
          << std::endl;
}

int
main(int argc, char *argv[])
{
  try
    {
      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
      mpi_initlog();
      deallog << std::setprecision(7);

      using Parameters::FilterKernelType;
      for (const unsigned int quadrature_points : {0, 6})
        {
          test<2>(2,
                  1,
                  {.kernel_type       = FilterKernelType::gaussian,
                   .filter_width      = 0.1,
                   .quadrature_points = quadrature_points});
          test<2>(2,
                  1,
                  {.kernel_type       = FilterKernelType::spherical,
                   .filter_width      = 0.3,
                   .quadrature_points = quadrature_points});
          test<2>(2,
                  1,
                  {.kernel_type       = FilterKernelType::wendland_c2,
                   .filter_width      = 0.3,
                   .quadrature_points = quadrature_points});
          test<3>(1,
                  1,
                  {.kernel_type       = FilterKernelType::gaussian,
                   .filter_width      = 0.1,
                   .gaussian_cutoff   = 3.5,
                   .quadrature_points = quadrature_points});
          test<3>(1,
                  1,
                  {.kernel_type       = FilterKernelType::spherical,
                   .filter_width      = 0.3,
                   .quadrature_points = quadrature_points});
          test<3>(1,
                  1,
                  {.kernel_type       = FilterKernelType::wendland_c2,
                   .filter_width      = 0.3,
                   .quadrature_points = quadrature_points});
        }

      // Q2 elements, whose nodes are not all equivalent
      test<2>(1,
              2,
              {.kernel_type = FilterKernelType::gaussian, .filter_width = 0.1});

      // Support of radius 1.2, larger than the period
      test<2>(2,
              1,
              {.kernel_type = FilterKernelType::gaussian, .filter_width = 0.4});

      // Periodic boundaries that are not planes
      test<2>(2,
              1,
              {.kernel_type = FilterKernelType::gaussian, .filter_width = 0.1},
              0.1);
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
