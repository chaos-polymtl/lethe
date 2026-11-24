// SPDX-FileCopyrightText: Copyright (c) 2023-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_distributions_h
#define lethe_distributions_h

#include <core/parameters_lagrangian.h>

#include <random>

class Distribution
{
protected:
  const Parameters::Lagrangian::DistributionWeightingType weighting_type;

  Distribution(const Parameters::Lagrangian::DistributionWeightingType
                 &distribution_weighting_type);

  /**
   * @brief Minimal cutoff diameters values.
   */
  double dia_min_cutoff;

  /**
   * @brief Maximum cutoff diameters values.
   */
  double dia_max_cutoff;

public:
  /**
   * @brief Default destructor.
   */
  virtual ~Distribution() = default;

  /**
   * @brief Carries out the size sampling of particles. This is the base class of
   * NormalDistribution, UniformDistribution and CustomDistribution classes.
   *
   * @param[in] number_of_particles Number of particles inserted at a given
   * insertion time step.
   */
  virtual std::vector<double>
  particle_size_sampling(const unsigned int &number_of_particles) = 0;

  /**
   * @brief Return the minimum diameter for a certain distribution.
   *
   * @return The minimum diameter of a certain distribution.
   */
  virtual double
  find_min_diameter() = 0;

  /**
   * @brief Return the maximum diameter for a certain distribution.
   *
   * @return The maximum diameter of a certain distribution.
   */
  virtual double
  find_max_diameter() = 0;

  /**
   * @brief Print the declaration string relative to the particle size
   * distribution used.
   *
   * @param particle_type Particle type of the distribution
   * @param pcout Parallel conditional output stream used to print the
   * information
   */
  virtual void
  print_psd_declaration_string(const unsigned int        particle_type,
                               const ConditionalOStream &pcout) = 0;
};

class NormalDistribution : public Distribution
{
public:
  /**
   * @brief The constructor stores the parameters necessary to define the normal
   * distribution.
   *
   * @param[in] d_average Average diameters for a certain normal distribution.
   * @param[in] d_standard_deviation Standard deviation of the diameter for a
   * certain normal distribution.
   * @param[in] prn_seed Pseudo-random number seed for the diameter generation.
   * @param[in] min_cutoff Minimum cutoff diameter.
   * @param[in] max_cutoff Maximum cutoff diameter.
   * @param[in] distribution_weighting_type Weighting type of the distribution.
   */
  NormalDistribution(const double       &d_average,
                     const double       &d_standard_deviation,
                     const unsigned int &prn_seed,
                     double              min_cutoff,
                     double              max_cutoff,
                     const Parameters::Lagrangian::DistributionWeightingType
                       &distribution_weighting_type);

  /**
   * @brief Carries out the size sampling of each particle inserted at an
   * insertion time step for the normal distribution.
   *
   * @param[in] number_of_particles Number of particles inserted at a given
   * insertion time step.
   */
  virtual std::vector<double>
  particle_size_sampling(const unsigned int &number_of_particles) override;

  /**
   * @brief Find the minimum diameter a normal distribution.
   *
   * @return The minimum diameter of a normal distribution.
   */
  double
  find_min_diameter() override;

  /**
   * @brief Find the maximum diameter of the normal distribution.
   *
   * @return The maximum diameter of the normal distribution.
   */
  double
  find_max_diameter() override;

  /**
   * @brief Print the declaration string relative to the particle size
   * distribution used.
   *
   * @param particle_type Particle type of the distribution
   * @param pcout Parallel conditional output stream used to print the
   * information
   */
  void
  print_psd_declaration_string(const unsigned int        particle_type,
                               const ConditionalOStream &pcout) override;

private:
  /**
   * @brief Average diameter of the normal distribution.
   */
  double diameter_average;

  /**
   * @brief Standard deviation of the normal distribution.
   */
  double standard_deviation;

  /**
   * @brief Random number generator for the diameter selection.
   */
  std::mt19937 gen;
};


class LogNormalDistribution : public Distribution
{
public:
  /**
   * @brief The constructor stores the parameters necessary to define the normal
   * distribution.
   *
   * @param[in] d_average Average diameters for a certain normal distribution.
   * @param[in] d_standard_deviation Standard deviation of the diameter for a
   * certain normal distribution.
   * @param[in] prn_seed Pseudo-random number seed for the diameter generation.
   * @param[in] min_cutoff Minimum cutoff diameter.
   * @param[in] max_cutoff Maximum cutoff diameter.
   * @param[in] distribution_weighting_type Weighting type of the distribution.
   */
  LogNormalDistribution(const double       &d_average,
                        const double       &d_standard_deviation,
                        const unsigned int &prn_seed,
                        double              min_cutoff,
                        double              max_cutoff,
                        const Parameters::Lagrangian::DistributionWeightingType
                          &distribution_weighting_type);

  /**
   * @brief Carries out the size sampling of each particle inserted at an
   * insertion time step for the normal distribution.
   *
   * @param[in] number_of_particles Number of particles inserted at a given
   * insertion time step.
   */
  virtual std::vector<double>
  particle_size_sampling(const unsigned int &number_of_particles) override;

  /**
   * @brief Find the minimum diameter a normal distribution.
   *
   * @return The minimum diameter of a normal distribution.
   */
  double
  find_min_diameter() override;

  /**
   * @brief Find the maximum diameter of the normal distribution.
   *
   * @return The maximum diameter of the normal distribution.
   */
  double
  find_max_diameter() override;

  /**
   * @brief Print the declaration string relative to the particle size
   * distribution used.
   *
   * @param particle_type Particle type of the distribution
   * @param pcout Parallel conditional output stream used to print the
   * information
   */
  void
  print_psd_declaration_string(const unsigned int        particle_type,
                               const ConditionalOStream &pcout) override;

private:
  /**
   * @brief Standard deviation of the normal distribution.
   */
  const double sigma_ln;

  /**
   * @brief Average diameter of the normal distribution.
   */
  double mu_ln;

  /**
   * @brief Random number generator for the diameter selection.
   */
  std::mt19937 gen;
};

class UniformDistribution : public Distribution
{
public:
  /**
   * @brief The constructor stores the parameters necessary to define the uniform
   * distribution.
   *
   * @param d_values Diameter values for each particle type.
   */
  UniformDistribution(const double &d_values);

  /**
   * @brief Carries out the size sampling of every particle inserted at an
   * insertion time step for the uniform distribution.
   *
   * @param[in] number_of_particles Number of particles inserted at a given
   * insertion time step.
   */
  virtual std::vector<double>
  particle_size_sampling(const unsigned int &number_of_particles) override;

  /**
   * @brief Find the minimum diameter of the uniform distribution.
   *
   * @return The diameter of the distribution.
   */
  double
  find_min_diameter() override;

  /**
   * @brief Find the maximum diameter of the uniform distribution.
   *
   * @return The diameter of the distribution.
   */
  double
  find_max_diameter() override;


  /**
   * @brief Print the declaration string relative to the particle size
   * distribution used.
   *
   * @param particle_type Particle type of the distribution
   * @param pcout Parallel conditional output stream used to print the
   * information
   */
  void
  print_psd_declaration_string(const unsigned int        particle_type,
                               const ConditionalOStream &pcout) override;

private:
  /**
   * @brief The diameter value of the distribution.
   */
  const double diameter_value;
};

class CustomDistribution : public Distribution
{
public:
  /**
   * @brief The constructor stores the parameters necessary to define the histogram
   * distribution.
   *
   * @param[in] d_list Vector of diameter values.
   * @param[in] d_probabilities Vector of probability values based on the volume
   * fraction with respect to each diameter value.
   * @param[in] prn_seed Pseudo-random number seed for the diameter generation.
   * @param[in] min_cutoff Minimum cutoff diameter.
   * @param[in] max_cutoff Maximum cutoff diameter.
   * @param[in] distribution_weighting_type Weighting type of the distribution.
   * @param[in] function_type_in Defines whether the input probability values
   * correspond to the PDF or the CDF.
   * @param[in] interpolate Indicates whether the diameter sampled values are
   * linearly interpolated between input diameter and probability values.
   */
  CustomDistribution(
    const std::vector<double> &d_list,
    const std::vector<double> &d_probabilities,
    const unsigned int        &prn_seed,
    const double               min_cutoff,
    const double               max_cutoff,
    const Parameters::Lagrangian::DistributionWeightingType
      &distribution_weighting_type,
    const Parameters::Lagrangian::ProbabilityFunctionType &function_type_in,
    const bool                                             interpolate);

  /**
   * @brief Carries out the size sampling of each particle inserted at an
   * insertion time step for the histogram distribution.
   *
   * @param[in] number_of_particles Number of particles inserted at a given
   * insertion time step.
   */
  virtual std::vector<double>
  particle_size_sampling(const unsigned int &number_of_particles) override;

  /**
   * @brief Find the minimum diameter of the custom distribution.
   *
   * @return The minimum diameter of the distribution.
   */
  double
  find_min_diameter() override;

  /**
   * @brief Find the maximum diameter of the custom distribution.
   *
   * @return The minimum diameter of the distribution.
   */
  double
  find_max_diameter() override;

  /**
   * @brief Print the declaration string relative to the particle size
   * distribution used.
   *
   * @param particle_type Particle type of the distribution
   * @param pcout Parallel conditional output stream used to print the
   * information
   */
  void
  print_psd_declaration_string(const unsigned int        particle_type,
                               const ConditionalOStream &pcout) override;

private:
  /**
   * Vector containing all the diameter values.
   */
  const std::vector<double> diameter_values;

  /**
   * @brief Vector containing cumulative probabilities associated with the
   * diameter_values vector.
   *
   * The stored values are based on the number-based CDF.
   */
  std::vector<double> number_based_cdf;

  /**
   * @brief Indicates whether the diameter values are interpolated between the
   * input values during sampling.
   */
  const bool interpolate_diameter_values;

  /**
   * @brief Random number generator for the diameter selection.
   */
  std::mt19937 gen;

  /**
   * @brief Defines if the custom distribution is a probability density function
   * (PDF) or a cumulative density function (CDF).
   */
  const Parameters::Lagrangian::ProbabilityFunctionType function_type;

  // Normalized volume-based PDF values at each diameter node.
  // Only populated when weighting_type == volume_based &&
  // interpolate_diameter_values.
  std::vector<double> fv;

  // Normalization constant for the volume-based interpolated CDF
  // (sum of all per-segment integrals of fv(d)/d³).
  // Only populated when weighting_type == volume_based &&
  // interpolate_diameter_values.
  double total_integral;
};

/**
 * @brief Set up the distributions for each particle type at the start of a
 * simulation.
 */
using namespace Parameters::Lagrangian;
inline void
setup_distributions(const LagrangianPhysicalProperties &lpp,
                    std::vector<std::shared_ptr<Distribution>>
                                      &size_distribution_object_container,
                    double            &maximum_particle_diameter,
                    const unsigned int mpi_process_id,
                    const ConditionalOStream &pcout)
{
  for (unsigned int particle_type = 0; particle_type < lpp.particle_type_number;
       particle_type++)
    {
      switch (lpp.distribution_type.at(particle_type))
        {
          case SizeDistributionType::uniform:
            size_distribution_object_container[particle_type] =
              std::make_shared<UniformDistribution>(
                lpp.particle_average_diameter.at(particle_type));
            break;
          case SizeDistributionType::normal:
            size_distribution_object_container[particle_type] =
              std::make_shared<NormalDistribution>(
                lpp.particle_average_diameter.at(particle_type),
                lpp.particle_size_std.at(particle_type),
                lpp.seed_for_distributions[particle_type] + mpi_process_id,
                lpp.diameter_min_cutoff.at(particle_type),
                lpp.diameter_max_cutoff.at(particle_type),
                lpp.distribution_weighting_type.at(particle_type));
            break;
          case SizeDistributionType::lognormal:
            size_distribution_object_container[particle_type] =
              std::make_shared<LogNormalDistribution>(
                lpp.particle_average_diameter.at(particle_type),
                lpp.particle_size_std.at(particle_type),
                lpp.seed_for_distributions[particle_type] + mpi_process_id,
                lpp.diameter_min_cutoff.at(particle_type),
                lpp.diameter_max_cutoff.at(particle_type),
                lpp.distribution_weighting_type.at(particle_type));
            break;
          case SizeDistributionType::custom:
            size_distribution_object_container[particle_type] =
              std::make_shared<CustomDistribution>(
                lpp.particle_custom_diameter.at(particle_type),
                lpp.particle_custom_probability.at(particle_type),
                lpp.seed_for_distributions[particle_type] + mpi_process_id,
                lpp.diameter_min_cutoff.at(particle_type),
                lpp.diameter_max_cutoff.at(particle_type),
                lpp.distribution_weighting_type.at(particle_type),
                lpp.custom_probability_function_type.at(particle_type),
                lpp.custom_distribution_interpolation.at(particle_type));
            break;
        }
      size_distribution_object_container[particle_type]
        ->print_psd_declaration_string(particle_type, pcout);

      maximum_particle_diameter = std::max(
        maximum_particle_diameter,
        size_distribution_object_container[particle_type]->find_max_diameter());
    }
}

#endif
