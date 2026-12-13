// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief Tests the enthalpy form of the BDF time term of the specific heat
 * models.
 *
 * The phase change specific heat model returns the secant
 * (H(T) - H(T_p1)) / (T - T_p1), which lies between the smallest and the
 * largest local specific heat (cp_s, cp_l or the mushy-zone value) for any
 * temperature history. The time
 * term is the BDF derivative of the enthalpy, sum_p b_p H(T_p). This test
 * checks:
 * - the secant on the two BDF2 histories for which the former
 *   BDF2(H) / BDF2(T) specific heat was negative or singular;
 * - that the secant stays within the range of the local specific heat for
 * random temperature histories;
 * - the fallback to the one-sided secant over [min(T, T_p1), min(T, T_p1) +
 *   1e-6] when |T - T_p1| < 1e-6, including T = T_p1 = T_solidus;
 * - that the enthalpy time derivative equals sum_p b_p H(T_p) for BDF1, BDF2
 *   and BDF3, with constant and variable time steps;
 * - that the derivative of the enthalpy dH/dT, used by the Jacobian of the
 *   time term, equals the right derivative of H(T), including at the solidus
 *   and at the liquidus;
 * - that the constant specific heat model returns cp sum_p b_p T_p and
 *   dH/dT = cp.
 */

// Lethe
#include <core/bdf.h>
#include <core/parameters.h>
#include <core/simulation_control.h>
#include <core/specific_heat_model.h>

// Tests (with common definitions)
#include <../tests/tests.h>

#include <algorithm>
#include <cmath>
#include <random>

/**
 * @brief Build a transient simulation control using the given BDF scheme.
 *
 * @param[in] method Time-stepping method.
 *
 * @return Simulation control on which integrate() has been called once.
 */
std::shared_ptr<SimulationControl>
make_simulation_control(
  const Parameters::SimulationControl::TimeSteppingMethod method)
{
  Parameters::SimulationControl simulation_control_parameters;
  simulation_control_parameters.dt                            = 1.;
  simulation_control_parameters.time_step_adaptation_required = false;
  simulation_control_parameters.adapt_with_cfl                = false;
  simulation_control_parameters.maxCFL                        = 99;
  simulation_control_parameters.method                        = method;
  simulation_control_parameters.end_control =
    Parameters::SimulationControl::EndControl::time;
  simulation_control_parameters.time_end                             = 999;
  simulation_control_parameters.number_mesh_adaptation               = 9;
  simulation_control_parameters.output_name                          = "test";
  simulation_control_parameters.subdivision                          = 7;
  simulation_control_parameters.output_folder                        = "canard";
  simulation_control_parameters.output_iteration_frequency           = 8;
  simulation_control_parameters.output_time_interval                 = {0,
                                                                        1.7976931348623157e3};
  simulation_control_parameters.adapt_with_capillary_time_step_ratio = false;

  std::shared_ptr<SimulationControl> simulation_control =
    std::make_shared<SimulationControlTransient>(simulation_control_parameters);
  simulation_control->integrate();
  return simulation_control;
}

/**
 * @brief Return the secant specific heat of the model for one history.
 *
 * @param[in,out] model Phase change specific heat model.
 *
 * @param[in] temperature Temperature at the current time.
 *
 * @param[in] temperature_p1 Temperature at the previous time.
 *
 * @return Specific heat returned by the model.
 */
double
secant_specific_heat(PhaseChangeSpecificHeat &model,
                     const double             temperature,
                     const double             temperature_p1)
{
  std::map<field, double> field_values;
  field_values[field::temperature]    = temperature;
  field_values[field::temperature_p1] = temperature_p1;
  return model.value(field_values);
}

/**
 * @brief Compare the enthalpy time derivative of the model with
 * sum_p b_p H(T_p) for a single point and print the result.
 *
 * @param[in,out] model Phase change specific heat model.
 *
 * @param[in] temperatures Temperature history, from the current time to the
 * oldest time.
 *
 * @param[in] bdf_coefs BDF coefficients.
 */
void
check_enthalpy_time_derivative(PhaseChangeSpecificHeat   &model,
                               const std::vector<double> &temperatures,
                               const Vector<double>      &bdf_coefs)
{
  const std::vector<double>        present_temperature = {temperatures[0]};
  std::vector<std::vector<double>> previous_temperatures(
    maximum_number_of_previous_solutions(), std::vector<double>(1, 0.));
  for (unsigned int p = 1; p < temperatures.size(); ++p)
    previous_temperatures[p - 1][0] = temperatures[p];

  std::vector<double> enthalpy_time_derivative(1);
  model.vector_enthalpy_time_derivative(present_temperature,
                                        previous_temperatures,
                                        bdf_coefs,
                                        enthalpy_time_derivative);

  double expected        = 0.;
  double bdf_temperature = 0.;
  for (unsigned int p = 0; p < bdf_coefs.size(); ++p)
    {
      expected += bdf_coefs[p] * model.enthalpy(temperatures[p]);
      bdf_temperature += bdf_coefs[p] * temperatures[p];
    }

  deallog << "  BDF" << bdf_coefs.size() - 1
          << " : sum b_p T_p = " << bdf_temperature
          << " , D_H = " << enthalpy_time_derivative[0]
          << " , sum b_p H(T_p) = " << expected << " , match = "
          << (std::abs(enthalpy_time_derivative[0] - expected) <=
                  1e-12 * std::max(1., std::abs(expected)) ?
                "true" :
                "false")
          << std::endl;
}

void
test()
{
  using Method = Parameters::SimulationControl::TimeSteppingMethod;

  // Parameters of the histories in which the former BDF2 specific heat was
  // negative or singular.
  Parameters::PhaseChange narrow_mushy_zone;
  narrow_mushy_zone.cp_l            = 1;
  narrow_mushy_zone.cp_s            = 1;
  narrow_mushy_zone.latent_enthalpy = 1;
  narrow_mushy_zone.T_solidus       = 0;
  narrow_mushy_zone.T_liquidus      = 0.01;

  // Parameters with different solid and liquid specific heats.
  Parameters::PhaseChange different_phases;
  different_phases.cp_l            = 3;
  different_phases.cp_s            = 1;
  different_phases.latent_enthalpy = 100;
  different_phases.T_solidus       = 1;
  different_phases.T_liquidus      = 2;

  std::shared_ptr<SimulationControl> simulation_control =
    make_simulation_control(Method::bdf2);

  // BDF2 coefficients for a unit constant time step: 1.5, -2, 0.5
  const Vector<double> bdf2_coefs =
    calculate_bdf_coefficients(Method::bdf2, {1., 1., 1.});

  deallog << "Former negative or singular BDF2 histories" << std::endl;
  {
    PhaseChangeSpecificHeat model(narrow_mushy_zone);
    model.provide_simulation_control(simulation_control);

    // BDF2(T) = -0.00585 and BDF2(H) = 0.00915: the former c_p was -1.56
    const std::vector<double> history_negative = {0.0001, -0.002, -0.02};
    // BDF2(T) = 0: the former c_p was 2e7 and the time term vanished
    const std::vector<double> history_singular = {0.002 / 1.5, -0.004, -0.02};

    for (const auto &history : {history_negative, history_singular})
      {
        deallog << " T = " << history[0] << " , T_p1 = " << history[1]
                << " , T_p2 = " << history[2] << " , secant Cp = "
                << secant_specific_heat(model, history[0], history[1])
                << std::endl;
        check_enthalpy_time_derivative(model, history, bdf2_coefs);
      }
  }

  deallog << "Bounds of the secant for random histories" << std::endl;
  for (const auto &parameters : {narrow_mushy_zone, different_phases})
    {
      PhaseChangeSpecificHeat model(parameters);
      model.provide_simulation_control(simulation_control);

      const double mushy_specific_heat =
        0.5 * (parameters.cp_s + parameters.cp_l) +
        parameters.latent_enthalpy /
          (parameters.T_liquidus - parameters.T_solidus);
      const double minimum_specific_heat =
        std::min({parameters.cp_s, parameters.cp_l, mushy_specific_heat});
      const double maximum_specific_heat =
        std::max({parameters.cp_s, parameters.cp_l, mushy_specific_heat});

      // Draw temperatures in an interval that contains the mushy zone and
      // extends on both sides of it. The mapping of the integers of the
      // generator to the interval is written explicitly, since the result of
      // std::uniform_real_distribution depends on the standard library.
      const double mushy_zone_width =
        parameters.T_liquidus - parameters.T_solidus;
      const double lower_temperature =
        parameters.T_solidus - 2. * mushy_zone_width;
      const double upper_temperature =
        parameters.T_liquidus + 2. * mushy_zone_width;
      std::mt19937 generator(42);
      const auto   draw_temperature = [&]() {
        return lower_temperature + (upper_temperature - lower_temperature) *
                                     static_cast<double>(generator()) /
                                     4294967296.;
      };

      const unsigned int n_histories     = 10000;
      unsigned int       n_out_of_bounds = 0;
      const double       bound_tolerance = 1e-12 * maximum_specific_heat;
      for (unsigned int k = 0; k < n_histories; ++k)
        {
          const double temperature    = draw_temperature();
          const double temperature_p1 = draw_temperature();
          const double specific_heat =
            secant_specific_heat(model, temperature, temperature_p1);
          if (specific_heat < minimum_specific_heat - bound_tolerance ||
              specific_heat > maximum_specific_heat + bound_tolerance)
            ++n_out_of_bounds;
        }
      deallog << " cp_s = " << parameters.cp_s
              << " , cp_l = " << parameters.cp_l
              << " , mushy Cp = " << mushy_specific_heat << " : "
              << n_out_of_bounds << " of " << n_histories << " secants out of ["
              << minimum_specific_heat << ", " << maximum_specific_heat << "]"
              << std::endl;
    }

  deallog << "Fallback when |T - T_p1| < 1e-6" << std::endl;
  {
    PhaseChangeSpecificHeat model(different_phases);
    model.provide_simulation_control(simulation_control);
    const double temperature_difference =
      PhaseChangeSpecificHeat::minimum_secant_temperature_difference;
    // Solid, mushy zone, liquid, and both temperatures at the solidus
    for (const std::vector<double> &history :
         {std::vector<double>{0.5 + 1e-7, 0.5},
          std::vector<double>{1.5 - 1e-7, 1.5},
          std::vector<double>{2.5 + 1e-7, 2.5},
          std::vector<double>{1., 1.}})
      {
        const double lower_temperature = std::min(history[0], history[1]);
        const double one_sided_secant =
          (model.enthalpy(lower_temperature + temperature_difference) -
           model.enthalpy(lower_temperature)) /
          temperature_difference;
        deallog << " T = " << history[0] << " , T_p1 = " << history[1]
                << " , secant Cp = "
                << secant_specific_heat(model, history[0], history[1])
                << " , one-sided secant = " << one_sided_secant << std::endl;
      }
  }

  deallog << "Enthalpy time derivative" << std::endl;
  {
    PhaseChangeSpecificHeat model(different_phases);
    model.provide_simulation_control(simulation_control);
    // History crossing the solidus and the liquidus
    const std::vector<double> history = {2.2, 1.6, 1.1, 0.7};
    for (const std::vector<double> &time_steps :
         {std::vector<double>{1., 1., 1.}, std::vector<double>{0.1, 0.2, 0.3}})
      {
        deallog << " Time steps " << time_steps[0] << " " << time_steps[1]
                << " " << time_steps[2] << std::endl;
        for (const Method method : {Method::bdf1, Method::bdf2, Method::bdf3})
          check_enthalpy_time_derivative(
            model, history, calculate_bdf_coefficients(method, time_steps));
      }
  }

  deallog << "Derivative of the enthalpy" << std::endl;
  {
    PhaseChangeSpecificHeat model(different_phases);
    model.provide_simulation_control(simulation_control);
    // Solid, solidus, mushy zone, liquidus and liquid
    const std::vector<double> temperature = {0.5, 1., 1.5, 2., 2.5};
    std::vector<double>       enthalpy_derivative(temperature.size());
    model.vector_enthalpy_temperature_derivative(temperature,
                                                 enthalpy_derivative);
    // H(T) is piecewise linear, so a one-sided difference over an interval
    // within a single piece gives its right derivative up to round-off
    const double temperature_increment = 1e-3;
    for (unsigned int i = 0; i < temperature.size(); ++i)
      {
        const double right_derivative =
          (model.enthalpy(temperature[i] + temperature_increment) -
           model.enthalpy(temperature[i])) /
          temperature_increment;
        deallog << " T = " << temperature[i]
                << " , dH/dT = " << enthalpy_derivative[i]
                << " , right derivative of H = " << right_derivative
                << " , match = "
                << (std::abs(enthalpy_derivative[i] - right_derivative) <=
                        1e-8 * right_derivative ?
                      "true" :
                      "false")
                << std::endl;
      }
  }

  deallog << "Constant specific heat" << std::endl;
  {
    const double         specific_heat = 5.;
    ConstantSpecificHeat model(specific_heat);
    const Vector<double> bdf3_coefs =
      calculate_bdf_coefficients(Method::bdf3, {0.1, 0.2, 0.3});

    const std::vector<double>        present_temperature   = {2.2, -1.};
    std::vector<std::vector<double>> previous_temperatures = {{1.6, -0.5},
                                                              {1.1, 0.},
                                                              {0.7, 0.25}};
    std::vector<double>              enthalpy_time_derivative(2);
    model.vector_enthalpy_time_derivative(present_temperature,
                                          previous_temperatures,
                                          bdf3_coefs,
                                          enthalpy_time_derivative);
    for (unsigned int i = 0; i < present_temperature.size(); ++i)
      {
        double expected = bdf3_coefs[0] * present_temperature[i];
        for (unsigned int p = 1; p < bdf3_coefs.size(); ++p)
          expected += bdf3_coefs[p] * previous_temperatures[p - 1][i];
        expected *= specific_heat;
        deallog << " D_H = " << enthalpy_time_derivative[i]
                << " , Cp sum b_p T_p = " << expected << " , match = "
                << (std::abs(enthalpy_time_derivative[i] - expected) <=
                        1e-12 * std::max(1., std::abs(expected)) ?
                      "true" :
                      "false")
                << std::endl;
      }

    std::vector<double> enthalpy_derivative(present_temperature.size());
    model.vector_enthalpy_temperature_derivative(present_temperature,
                                                 enthalpy_derivative);
    for (const double derivative : enthalpy_derivative)
      deallog << " dH/dT = " << derivative << std::endl;
  }

  deallog << "OK" << std::endl;
}

int
main()
{
  try
    {
      initlog();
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
