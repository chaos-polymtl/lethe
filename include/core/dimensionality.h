// SPDX-FileCopyrightText: Copyright (c) 2022-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_dimensionality_h
#define lethe_dimensionality_h

#include <deal.II/base/numbers.h>
#include <deal.II/base/parameter_handler.h>

using namespace dealii;

namespace Parameters
{
  /**
   * @brief Class used to rescale physical properties for cases where the main dimensions
   * of the problems (Length, Mass, Time and Temperature) are not expressed in
   * SI, but are expressed in another set of units.
   *
   * For example, this can be used to carry out a simulation where the mesh is
   * expressed in millimeters instead of meters. This class is currently only
   * used to rescale the physical properties in the FEM-based physics (e.g. all
   * of those that are solvers). Support for DEM, CFD-DEM and rescaling of
   * boundary conditions is planned in the midterm.
   */
  class Dimensionality
  {
  public:
    /**
     * @brief Default constructor that assumes that the units used in the simulation
     * are consistent.
     */
    Dimensionality()
      : length(1)
      , mass(1)
      , time(1)
      , temperature(1)
      , electric_current(1)
    {
      define_all_scales();
    }

    /**
     * @brief Define all the sub-scales that are relevant to simulations.
     *
     * This is used to define scaling laws for kinematic viscosity or other
     * quantities which appear multiple times in the simulation. This prevents
     * the recalculation of these scales (and thus, human errors).
     */
    void
    define_all_scales();

    /**
     * @brief Declare the fundamental dimensions of the parameter file.
     *
     * @param[in,out] prm The parameter handler object
     */
    static void
    declare_parameters(ParameterHandler &prm);

    /**
     * @brief Parses the fundamental dimensions from the parameter file.
     *
     * @param[in] prm The parameter handler object
     */
    void
    parse_parameters(ParameterHandler &prm);

    /**
     * @brief
     * Vacuum permittivity in the units of the simulation. The time-harmonic
     * Maxwell solver is dimensionless; this dimensional value is used when
     * its solution is coupled with another physics.
     *
     * @return Vacuum permittivity.
     */
    double
    vacuum_permittivity() const
    {
      return 8.854187817e-12 * vacuum_permittivity_scaling;
    }

    /**
     * @brief
     * Vacuum permeability in the units of the simulation. The time-harmonic
     * Maxwell solver is dimensionless; this dimensional value is used when
     * its solution is coupled with another physics.
     *
     * @return Vacuum permeability.
     */
    double
    vacuum_permeability() const
    {
      return 4. * numbers::PI * 1e-7 * vacuum_permeability_scaling;
    }

    /**
     * @brief
     * Angular frequency, in the units of the simulation, of the
     * electromagnetic fields whose frequency is given in the parameter file.
     * The time-harmonic Maxwell solver is dimensionless; this dimensional
     * value is used when its solution is coupled with another physics.
     *
     * @param[in] frequency Frequency of the electromagnetic fields given in
     * the parameter file.
     *
     * @return Angular frequency of the electromagnetic fields.
     */
    double
    electromagnetic_angular_frequency(const double frequency) const
    {
      return 2. * numbers::PI *
             (frequency / electromagnetic_frequency_scaling * time);
    }

    /*
     * Fundamental dimensions. These are the dimensions that are read from the
     * parameter file
     */
    double length;
    double mass;
    double time;
    double temperature;
    double electric_current;

    /*
     * Scaling laws. These are constants that are used to rescale quantities
     * arising frequently. Some of these quantities are not trivial to calculate
     * (e.g. thermal conductivity). Thus, it is better to pre-calculate these
     * scalings and to reuse them instead of calculating them on the fly
     * everywhere.
     */
    double density_scaling;
    double specific_gas_constant_scaling;
    double viscosity_scaling;
    double specific_heat_scaling;
    double thermal_conductivity_scaling;
    double enthalpy_scaling;
    double diffusivity_scaling;
    double thermal_expansion_scaling;
    double surface_tension_scaling;
    double surface_tension_gradient_scaling;
    double cahn_hilliard_mobility_scaling;
    double cahn_hilliard_epsilon_scaling;
    double electromagnetic_frequency_scaling;
    double electric_amplitude_scaling;
    double magnetic_amplitude_scaling;
    double vacuum_permittivity_scaling;
    double vacuum_permeability_scaling;
  };
} // namespace Parameters

#endif
