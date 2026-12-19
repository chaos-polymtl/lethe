// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief Test the normalization and the support of the point-particle QCM
 * filter kernels.
 *
 * The integral over R^dim of the Gaussian and of the Wendland C2 kernels must
 * be equal to the particle volume, in 2D and in 3D. The integral is computed
 * radially, with the shell measure 2 pi d in 2D and 4 pi d^2 in 3D. The
 * Wendland C2 kernel must vanish at and beyond its support radius H, and tend
 * continuously to zero as the distance tends to H.
 */

// Deal.II includes
#include <deal.II/base/mpi.h>
#include <deal.II/base/quadrature_lib.h>

// Lethe
#include <fem-dem/particle_projector.h>

// Tests
#include <../tests/tests.h>

using namespace dealii;

/**
 * @brief Integrate a radial kernel over R^dim with a 1D quadrature rule.
 *
 * @tparam dim Number of spatial dimensions.
 * @tparam KernelType Callable returning the kernel value at a distance.
 *
 * @param[in] kernel Kernel, as a function of the distance to its center.
 * @param[in] quadrature Quadrature rule on the unit interval.
 * @param[in] upper_bound Distance up to which the kernel is integrated.
 *
 * @return The integral of the kernel.
 */
template <int dim, typename KernelType>
double
integrate_radial_kernel(const KernelType    &kernel,
                        const Quadrature<1> &quadrature,
                        const double         upper_bound)
{
  double integral = 0.;
  for (unsigned int q = 0; q < quadrature.size(); ++q)
    {
      const double distance      = upper_bound * quadrature.point(q)[0];
      const double shell_measure = (dim == 3) ?
                                     4. * numbers::PI * distance * distance :
                                     2. * numbers::PI * distance;
      integral +=
        kernel(distance) * shell_measure * quadrature.weight(q) * upper_bound;
    }
  return integral;
}

template <int dim>
void
test_filter_kernels()
{
  const double r_particle    = 0.1;
  const double filter_length = 0.5;
  const double v_particle =
    (dim == 3) ? 4. / 3. * numbers::PI * Utilities::fixed_power<3>(r_particle) :
                 numbers::PI * Utilities::fixed_power<2>(r_particle);

  // Gaussian kernel: the integrand is negligible beyond 12 sigma.
  const auto gaussian = [&](const double distance) {
    return gaussian_filter_kernel<dim>(r_particle, filter_length, distance);
  };
  const double gaussian_integral =
    integrate_radial_kernel<dim>(gaussian,
                                 QIterated<1>(QGauss<1>(10), 50),
                                 12. * filter_length);
  deallog << "dim = " << dim << ", gaussian: integral / particle volume = "
          << gaussian_integral / v_particle << std::endl;

  // Wendland C2 kernel: the integrand is a polynomial of degree at most 11 on
  // [0, H], which a 10-point Gauss rule integrates exactly.
  const auto wendland = [&](const double distance) {
    return wendland_c2_filter_kernel<dim>(r_particle, filter_length, distance);
  };
  const double wendland_integral =
    integrate_radial_kernel<dim>(wendland, QGauss<1>(10), filter_length);
  deallog << "dim = " << dim << ", wendland_c2: integral / particle volume = "
          << wendland_integral / v_particle << std::endl;

  // Compact support of the Wendland C2 kernel.
  const bool vanishes_beyond_support =
    wendland(filter_length) == 0. && wendland(1.5 * filter_length) == 0.;
  const bool vanishes_continuously =
    wendland(0.999 * filter_length) / wendland(0.) < 1e-10;
  deallog << "dim = " << dim
          << ", wendland_c2: zero at and beyond the support radius: "
          << (vanishes_beyond_support ? "true" : "false") << std::endl;
  deallog << "dim = " << dim
          << ", wendland_c2: continuous at the support radius: "
          << (vanishes_continuously ? "true" : "false") << std::endl;
}

int
main(int argc, char *argv[])
{
  try
    {
      initlog();

      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);

      test_filter_kernels<2>();
      test_filter_kernels<3>();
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
