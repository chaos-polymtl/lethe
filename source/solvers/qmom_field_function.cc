// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <solvers/qmom_field_function.h>

#include <deal.II/base/exceptions.h>

#include <string>
#include <vector>

#ifdef LETHE_WITH_QMOMKIT
#  include <qmomkit/distributions.hpp>
#endif

DeclException3(QMOMScalarExpressionsCountError,
               std::string,
               unsigned int,
               unsigned int,
               << "The scalars function of the QMOM " << arg1 << " has " << arg2
               << " expressions, but the QMOM physics transports " << arg3
               << " scalars (the \"number of scalars\" of the QMOM subsection)."
               << std::endl
               << "Give either one expression per scalar, separated by "
               << "semicolons, or a single expression for all the scalars.");

DeclException1(QMOMNegativeNumberDensityError,
               double,
               << "The number density of the particle size distribution of "
               << "the QMOM physics must be positive or zero, but it is "
               << arg1 << " particles/m^3.");

DeclException1(QMOMKitMomentsError,
               std::string,
               << "QMOMKit could not compute the moments of the particle size "
               << "distribution of the QMOM physics: " << arg1 << std::endl
               << "Check the parameters of the distribution.");

template <int dim>
QMOMFieldFunction<dim>::QMOMFieldFunction(
  const Parameters::QMOMFunctions<dim> &functions,
  const unsigned int                    n_scalars,
  const unsigned int                    n_moments,
  const std::string                    &description)
  : Function<dim>(n_scalars + n_moments)
  , functions(functions)
  , n_scalars(n_scalars)
  , n_moments(n_moments)
{
  // A function has at least one component: without scalars, the scalars
  // function is ignored. A single expression is used for all the scalars.
  AssertThrow(n_scalars == 0 || functions.scalars->n_components == n_scalars ||
                functions.scalars->n_components == 1,
              QMOMScalarExpressionsCountError(description,
                                              functions.scalars->n_components,
                                              n_scalars));

#ifndef LETHE_WITH_QMOMKIT
  // The moments of a particle size distribution are computed by QMOMKit
  AssertThrow(functions.distribution_type ==
                Parameters::QMOMDistributionType::none,
              QMOMWithoutQMOMKitError());
#endif
}

template <int dim>
double
QMOMFieldFunction<dim>::value(const Point<dim>  &p,
                              const unsigned int component) const
{
  AssertIndexRange(component, this->n_components);

  // Components 0 to n_scalars - 1 are the scalars, and component
  // n_scalars + k is the moment M_k
  if (component < this->n_scalars)
    return compute_scalar(p, component);

  return compute_moments(p)[component - this->n_scalars];
}

template <int dim>
void
QMOMFieldFunction<dim>::vector_value(const Point<dim> &p,
                                     Vector<double>   &values) const
{
  AssertDimension(values.size(), this->n_components);

  for (unsigned int i_scalar = 0; i_scalar < this->n_scalars; ++i_scalar)
    values[i_scalar] = compute_scalar(p, i_scalar);

  const std::vector<double> moments = compute_moments(p);
  for (unsigned int i_moment = 0; i_moment < this->n_moments; ++i_moment)
    values[this->n_scalars + i_moment] = moments[i_moment];
}

template <int dim>
void
QMOMFieldFunction<dim>::scalar_values(const Point<dim> &p,
                                      Vector<double>   &values) const
{
  AssertDimension(values.size(), this->n_scalars);

  for (unsigned int i_scalar = 0; i_scalar < this->n_scalars; ++i_scalar)
    values[i_scalar] = compute_scalar(p, i_scalar);
}

template <int dim>
void
QMOMFieldFunction<dim>::moment_values(const Point<dim> &p,
                                      Vector<double>   &values) const
{
  AssertDimension(values.size(), this->n_moments);

  const std::vector<double> moments = compute_moments(p);
  for (unsigned int i_moment = 0; i_moment < this->n_moments; ++i_moment)
    values[i_moment] = moments[i_moment];
}

template <int dim>
void
QMOMFieldFunction<dim>::set_time(const double new_time)
{
  Function<dim>::set_time(new_time);
  this->functions.set_time(new_time);
}

template <int dim>
double
QMOMFieldFunction<dim>::compute_scalar(const Point<dim>  &p,
                                       const unsigned int i_scalar) const
{
  AssertIndexRange(i_scalar, this->n_scalars);
  return this->functions.scalars->value(
    p, this->functions.scalars->n_components == 1 ? 0 : i_scalar);
}

template <int dim>
std::vector<double>
QMOMFieldFunction<dim>::compute_moments(
  [[maybe_unused]] const Point<dim> &p) const
{
  using DistributionType = Parameters::QMOMDistributionType;

  std::vector<double> moments(this->n_moments, 0.);
  if (this->functions.distribution_type == DistributionType::none)
    return moments;

#ifdef LETHE_WITH_QMOMKIT
  // Number density followed by the parameters of the distribution
  Vector<double> distribution_values(
    this->functions.distribution->n_components);
  this->functions.distribution->vector_value(p, distribution_values);
  const double number_density = distribution_values[0];

  AssertThrow(number_density >= 0.,
              QMOMNegativeNumberDensityError(number_density));

  // Without particles, all the moments are zero whatever the distribution
  if (number_density <= 0.)
    return moments;

  qmomkit::DistributionSpecification distribution;
  switch (this->functions.distribution_type)
    {
      case DistributionType::normal:
        distribution =
          qmomkit::NormalDistribution{.mean = distribution_values[1],
                                      .standard_deviation =
                                        distribution_values[2]};
        break;
      case DistributionType::lognormal:
        distribution =
          qmomkit::LogNormalDistribution{.normal_mean = distribution_values[1],
                                         .normal_standard_deviation =
                                           distribution_values[2]};
        break;
      case DistributionType::gamma:
        distribution =
          qmomkit::GammaDistribution{.shape = distribution_values[1],
                                     .scale = distribution_values[2]};
        break;
      case DistributionType::weibull:
        distribution =
          qmomkit::WeibullDistribution{.shape = distribution_values[1],
                                       .scale = distribution_values[2]};
        break;
      case DistributionType::beta:
        distribution =
          qmomkit::BetaDistribution{.alpha = distribution_values[1],
                                    .beta  = distribution_values[2]};
        break;
      case DistributionType::chi:
        distribution = qmomkit::ChiDistribution{.degrees_of_freedom =
                                                  distribution_values[1]};
        break;
      case DistributionType::chi_squared:
        distribution = qmomkit::ChiSquaredDistribution{
          .degrees_of_freedom = distribution_values[1]};
        break;
      case DistributionType::none:
        Assert(false, ExcInternalError());
        break;
    }

  const qmomkit::RawMomentResult result =
    qmomkit::compute_raw_moments(distribution,
                                 this->n_moments - 1,
                                 number_density);
  AssertThrow(result.ok(), QMOMKitMomentsError(result.message));

  for (unsigned int i_moment = 0; i_moment < this->n_moments; ++i_moment)
    moments[i_moment] = result.moments[i_moment];
#endif

  return moments;
}

template class QMOMFieldFunction<2>;
template class QMOMFieldFunction<3>;
