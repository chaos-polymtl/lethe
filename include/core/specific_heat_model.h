// SPDX-FileCopyrightText: Copyright (c) 2021-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_specific_heat_model_h
#define lethe_specific_heat_model_h

#include <core/parameters.h>
#include <core/phase_change.h>
#include <core/physical_property_model.h>

#include <deal.II/lac/vector.h>

#include <magic_enum.hpp>

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

using namespace dealii;

/**
 * @brief Abstract class for calculating the specific heat of materials on
 * quadrature points using the temperature of the fluid.
 */
class SpecificHeatModel : public PhysicalPropertyModel
{
public:
  /**
   * @brief Instantiates and returns a pointer to a SpecificHeatModel object
   * by casting it to the proper child class.
   *
   * @param[in] material_properties Property parameters of a material (fluid or
   * solid).
   *
   * @return Casted SpecificHeatModel object.
   */
  static std::shared_ptr<SpecificHeatModel>
  model_cast(const Parameters::Material &material_properties);

  /**
   * @brief Compute the BDF approximation of the time derivative of the
   * enthalpy at each point.
   *
   * The time term of the energy equation is assembled in enthalpy form as
   * \f$\rho \sum_{p} b_p H(T_p)\f$, where \f$b_p\f$ are the BDF coefficients,
   * \f$T_0\f$ is the temperature at the current time and \f$T_p\f$ the
   * temperature \f$p\f$ time steps earlier. This function returns
   * \f$\sum_{p} b_p H(T_p)\f$, without the density. Writing the time term
   * with the enthalpy, rather than as a specific heat multiplied by the BDF
   * derivative of the temperature, keeps it consistent for BDF schemes with
   * negative coefficients, in which the BDF derivatives of the temperature and
   * of the enthalpy can have opposite signs (Blais and Ilinca, Computers &
   * Fluids 172, 2018).
   *
   * @param[in] present_temperature Temperature at the current time at each
   * point.
   *
   * @param[in] previous_temperatures Temperatures at the previous times at
   * each point. previous_temperatures[p-1] holds the temperatures \f$p\f$ time
   * steps earlier. It must hold at least bdf_coefs.size()-1 vectors.
   *
   * @param[in] bdf_coefs BDF coefficients \f$b_p\f$. Their number sets the
   * order of the scheme.
   *
   * @param[out] enthalpy_time_derivative Value of \f$\sum_{p} b_p H(T_p)\f$
   * at each point.
   */
  virtual void
  vector_enthalpy_time_derivative(
    const std::vector<double>              &present_temperature,
    const std::vector<std::vector<double>> &previous_temperatures,
    const Vector<double>                   &bdf_coefs,
    std::vector<double>                    &enthalpy_time_derivative) = 0;

  /**
   * @brief Compute the derivative of the enthalpy with respect to the
   * temperature, \f$dH/dT\f$, at each point.
   *
   * @param[in] temperature Temperature at each point.
   *
   * @param[out] enthalpy_derivative Value of \f$dH/dT\f$ at each point.
   */
  virtual void
  vector_enthalpy_temperature_derivative(
    const std::vector<double> &temperature,
    std::vector<double>       &enthalpy_derivative) = 0;
};


/**
 * @brief Constant specific heat model.
 */
class ConstantSpecificHeat : public SpecificHeatModel
{
public:
  /**
   * @brief Constructor of the constant specific heat model.
   *
   * @param[in] p_specific_heat Constant specific heat value.
   */
  ConstantSpecificHeat(const double p_specific_heat)
    : specific_heat(p_specific_heat)
  {}

  /**
   * @brief Compute specific heat value.
   *
   * @param[in] field_values Value of the various field on which the specific
   * heat may depend. The map stores a single value per field.
   *
   * @note Here, the @p field_values parameter is ignored since the specific
   * heat remains constant.
   *
   * @return Specific heat value.
   */
  double
  value(const std::map<field, double> &field_values) override
  {
    (void)field_values;
    return specific_heat;
  };

  /**
   * @brief vector_value Compute specific heat values.
   *
   * @param[in] field_vectors Vectors of the fields on which the specific heat
   * may depend. The map stores a vector of values per field.
   *
   * @param[out] property_vector Vector of computed specific heat values.
   *
   * @note Here, the @p field_vectors parameter is ignored since the specific
   * heat remains constant.
   */
  void
  vector_value(const std::map<field, std::vector<double>> &field_vectors,
               std::vector<double> &property_vector) override
  {
    (void)field_vectors;
    std::ranges::fill(property_vector, specific_heat);
  }

  /**
   * @brief Compute the jacobian (the partial derivative) of the specific heat
   * with respect to a specified field.
   *
   * @param[in] field_values Values of the various fields on which the specific
   * heat may depend. The map stores a single value per field.
   *
   * @param[in] id Indicator of the field with respect to which the jacobian
   * should be computed.
   *
   * @note Here, the @p field_values and @p id parameters are ignored since the
   * specific heat remains constant.
   *
   * @return Value of the derivative of the specific heat with respect to the
   * specified field. Since the specific heat remains constant, this function
   * returns zero.
   */
  double
  jacobian(const std::map<field, double> &field_values, field id) override
  {
    (void)field_values;
    (void)id;
    return 0;
  };

  /**
   * @brief Computes the derivative of the specific heat with respect to
   * specified fields.
   *
   * @param[in] field_vectors Vector of values of the fields used to evaluate
   * the specific heat. The map stores a vector of values per field.
   *
   * @param[in] id Identifier of the field with respect to which a derivative
   * should be computed.
   *
   * @param[out] jacobian Vector of computed derivative values of the specific
   * heat
   * with respect to the field of the specified @p id. In this case, it returns
   * a vector of zeros since the specific heat remains constant.
   *
   * @note Here, the @p field_vectors and @p id parameters are ignored since the
   * specific heat remains constant.
   *
   */
  void
  vector_jacobian(const std::map<field, std::vector<double>> &field_vectors,
                  const field                                 id,
                  std::vector<double> &jacobian_vector) override
  {
    (void)field_vectors;
    (void)id;
    std::ranges::fill(jacobian_vector, 0);
  };

  /**
   * @brief Compute the BDF approximation of the time derivative of the
   * enthalpy, \f$c_\mathrm{p} \sum_{p} b_p T_p\f$, at each point.
   *
   * @param[in] present_temperature Temperature at the current time at each
   * point.
   *
   * @param[in] previous_temperatures Temperatures at the previous times at
   * each point. previous_temperatures[p-1] holds the temperatures \f$p\f$ time
   * steps earlier.
   *
   * @param[in] bdf_coefs BDF coefficients \f$b_p\f$.
   *
   * @param[out] enthalpy_time_derivative Value of
   * \f$c_\mathrm{p} \sum_{p} b_p T_p\f$ at each point.
   */
  void
  vector_enthalpy_time_derivative(
    const std::vector<double>              &present_temperature,
    const std::vector<std::vector<double>> &previous_temperatures,
    const Vector<double>                   &bdf_coefs,
    std::vector<double>                    &enthalpy_time_derivative) override
  {
    const unsigned int n_values = present_temperature.size();
    AssertDimension(enthalpy_time_derivative.size(), n_values);
    Assert(bdf_coefs.size() <= previous_temperatures.size() + 1,
           ExcMessage("Not enough previous temperatures for the BDF scheme."));

    for (unsigned int i = 0; i < n_values; ++i)
      {
        double bdf_temperature = bdf_coefs[0] * present_temperature[i];
        for (unsigned int p = 1; p < bdf_coefs.size(); ++p)
          bdf_temperature += bdf_coefs[p] * previous_temperatures[p - 1][i];
        enthalpy_time_derivative[i] = specific_heat * bdf_temperature;
      }
  }

  /**
   * @brief Compute \f$dH/dT = c_\mathrm{p}\f$ at each point.
   *
   * @param[in] temperature Temperature at each point.
   *
   * @param[out] enthalpy_derivative Value of \f$dH/dT\f$ at each point.
   */
  void
  vector_enthalpy_temperature_derivative(
    const std::vector<double> &temperature,
    std::vector<double>       &enthalpy_derivative) override
  {
    AssertDimension(enthalpy_derivative.size(), temperature.size());
    std::ranges::fill(enthalpy_derivative, specific_heat);
  }

private:
  const double specific_heat;
};


/**
 * @brief Phase change specific heat model.
 *
 * The phase change specific heat \f$(c^{*}_\mathrm{p})\f$ model takes into
 * account the phase change of a material by considering the latent heat into
 * the specific heat over a phase change temperature interval determined by
 * \f$\left[T_\mathrm{s},T_\mathrm{l}\right]\f$ where \f$T_\mathrm{s}\f$ is the
 * solidus temperature and \f$T_\mathrm{l}\f$ is the liquidus temperature.
 *
 * The specific heat is evaluated as:
 * \f$ c^{*}_\mathrm{p}(T)  =
 *    \begin{cases}
 *      C_\mathrm{p,s} & \text{if} \; T<T_\mathrm{s}\\
 *      \frac{C_\mathrm{p,s}+C_\mathrm{p,l}}{2}+\frac{h_\mathrm{l}}
 *        {T_\mathrm{l}-T_\mathrm{s}} & \text{if} \;
 * T\in[T_\mathrm{s},T_\mathrm{l}]\\ C_\mathrm{p,l} & \text{if} \;
 * T>T_\mathrm{l} \end{cases} \f$
 *
 * where \f$C_\mathrm{p,s}\f$ and \f$C_\mathrm{p,l}\f$ are the solid and liquid
 * specific heat, respectively, and \f$h_\mathrm{l}\f$ is the latent enthalpy
 * (enthalpy related to the phase change).
 *
 * The time term of the energy equation is assembled in enthalpy form, as
 * \f$\rho \sum_{p} b_p H(T_p)\f$ (see vector_enthalpy_time_derivative()). The
 * specific heat returned by value() and vector_value(), which is used in the
 * other terms (convection, stabilization and Jacobian), is the secant of the
 * enthalpy between the current and the previous time:
 * \f$ c_\mathrm{p} = \frac{H(T)-H(T^n)}{T-T^n} \f$. It is the mean of
 * \f$c^{*}_\mathrm{p}\f$ over \f$[T^n, T]\f$ and therefore always lies between
 * the smallest and the largest value of \f$c^{*}_\mathrm{p}\f$, whatever the
 * BDF scheme. When \f$|T-T^n|\f$ is smaller than
 * \f$\delta T\f$ = minimum_secant_temperature_difference, the secant is taken
 * over \f$[T_\mathrm{min}, T_\mathrm{min}+\delta T]\f$ with
 * \f$T_\mathrm{min}=\min(T,T^n)\f$. See Blais and Ilinca, Computers & Fluids
 * 172 (2018).
 */
class PhaseChangeSpecificHeat : public SpecificHeatModel
{
public:
  /**
   * @brief Constructor of the phase change specific heat model.
   *
   * @param[in] p_phase_change_parameters Set of parameters of the phase change
   * model.
   */
  PhaseChangeSpecificHeat(
    const Parameters::PhaseChange p_phase_change_parameters)
    : param(p_phase_change_parameters)
  {
    this->model_depends_on[field::temperature]    = true;
    this->model_depends_on[field::temperature_p1] = true;
  }

  /**
   * @brief Compute the secant specific heat of the phase change material.
   *
   * @param[in] field_values Values of the various fields on which the property
   * may depend. In this case, the specific heat depends on the temperature at
   * the current and at the previous time. The map stores a single value per
   * field.
   *
   * @return Value of the specific heat computed with the @p field_values.
   */
  double
  value(const std::map<field, double> &field_values) override
  {
    Assert(field_values.find(field::temperature) != field_values.end(),
           PhysicialPropertyModelFieldUndefined("PhaseChangeSpecificHeat",
                                                "temperature"));
    Assert(field_values.find(field::temperature_p1) != field_values.end(),
           PhysicialPropertyModelFieldUndefined("PhaseChangeSpecificHeat",
                                                "temperature_p1"));
    check_time_stepping_method();

    return secant_specific_heat(field_values.at(field::temperature),
                                field_values.at(field::temperature_p1));
  }

  /**
   * @brief Compute a vector of secant specific heat values of the phase change
   * material.
   *
   * @param[in] field_vectors Vectors of the fields on which the specific heat
   * may depend. In this case, the specific heat depends on the temperature at
   * the current and at the previous time. The map stores a vector of values
   * per field.
   *
   * @param[out] property_vector Vectors of computed specific heat values.
   */
  void
  vector_value(const std::map<field, std::vector<double>> &field_vectors,
               std::vector<double> &property_vector) override
  {
    Assert(field_vectors.find(field::temperature) != field_vectors.end(),
           PhysicialPropertyModelFieldUndefined("PhaseChangeSpecificHeat",
                                                "temperature"));
    Assert(field_vectors.find(field::temperature_p1) != field_vectors.end(),
           PhysicialPropertyModelFieldUndefined("PhaseChangeSpecificHeat",
                                                "temperature_p1"));
    const std::vector<double> &temperature_vec =
      field_vectors.at(field::temperature);
    const std::vector<double> &p1_temperature_vec =
      field_vectors.at(field::temperature_p1);

    const unsigned int n_values = temperature_vec.size();

    Assert(n_values == p1_temperature_vec.size(),
           SizeOfFields(n_values, p1_temperature_vec.size()));
    Assert(n_values == property_vector.size(),
           SizeOfFields(n_values, property_vector.size()));

    check_time_stepping_method();

    for (unsigned int i = 0; i < n_values; ++i)
      property_vector[i] =
        secant_specific_heat(temperature_vec[i], p1_temperature_vec[i]);
  }

  /**
   * @brief Compute the BDF approximation of the time derivative of the
   * enthalpy, \f$\sum_{p} b_p H(T_p)\f$, at each point.
   *
   * @param[in] present_temperature Temperature at the current time at each
   * point.
   *
   * @param[in] previous_temperatures Temperatures at the previous times at
   * each point. previous_temperatures[p-1] holds the temperatures \f$p\f$ time
   * steps earlier.
   *
   * @param[in] bdf_coefs BDF coefficients \f$b_p\f$.
   *
   * @param[out] enthalpy_time_derivative Value of \f$\sum_{p} b_p H(T_p)\f$ at
   * each point.
   */
  void
  vector_enthalpy_time_derivative(
    const std::vector<double>              &present_temperature,
    const std::vector<std::vector<double>> &previous_temperatures,
    const Vector<double>                   &bdf_coefs,
    std::vector<double>                    &enthalpy_time_derivative) override
  {
    const unsigned int n_values = present_temperature.size();
    AssertDimension(enthalpy_time_derivative.size(), n_values);
    Assert(bdf_coefs.size() <= previous_temperatures.size() + 1,
           ExcMessage("Not enough previous temperatures for the BDF scheme."));

    for (unsigned int i = 0; i < n_values; ++i)
      {
        double bdf_enthalpy = bdf_coefs[0] * enthalpy(present_temperature[i]);
        for (unsigned int p = 1; p < bdf_coefs.size(); ++p)
          bdf_enthalpy +=
            bdf_coefs[p] * enthalpy(previous_temperatures[p - 1][i]);
        enthalpy_time_derivative[i] = bdf_enthalpy;
      }
  }

  /**
   * @brief Compute the derivative of the enthalpy with respect to the
   * temperature at each point, consistently with enthalpy().
   *
   * @param[in] temperature Temperature at each point.
   *
   * @param[out] enthalpy_derivative Value of \f$dH/dT\f$ at each point.
   */
  void
  vector_enthalpy_temperature_derivative(
    const std::vector<double> &temperature,
    std::vector<double>       &enthalpy_derivative) override
  {
    AssertDimension(enthalpy_derivative.size(), temperature.size());
    const double mushy_zone_specific_heat =
      0.5 * (param.cp_l + param.cp_s) +
      param.latent_enthalpy / (param.T_liquidus - param.T_solidus);
    for (unsigned int i = 0; i < temperature.size(); ++i)
      {
        if (temperature[i] >= param.T_liquidus)
          enthalpy_derivative[i] = param.cp_l;
        else if (temperature[i] >= param.T_solidus)
          enthalpy_derivative[i] = mushy_zone_specific_heat;
        else
          enthalpy_derivative[i] = param.cp_s;
      }
  }

  /**
   * @brief Compute the jacobian (the partial derivative) of the specific heat
   * with respect to a specified field.
   *
   * @param[in] field_values Values of the various fields on which the specific
   * heat may depend. The map stores a single value per field.
   *
   * @param[in] id Indicator of the field with respect to which the jacobian
   * should be computed.
   *
   * @return Value of the derivative of the specific heat with respect to the
   * specified field.
   */
  double
  jacobian(const std::map<field, double> &field_values, field id) override
  {
    if (id == field::temperature)
      {
        Assert(field_values.find(field::temperature) != field_values.end(),
               PhysicialPropertyModelFieldUndefined(
                 "EvaporationModelTemperature", "temperature"));
        return numerical_jacobian(field_values, field::temperature);
      }
    else
      return 0;
  };

  /**
   * @brief Compute the derivative of the specific heat with respect to a field
   * for an isothermal ideal gas.
   *
   * @param[in] field_vectors Vector of values of the fields used to evaluate
   * the specific heat. The map stores a vector of values per field.
   *
   * @param[in] id Identifier of the field with respect to which a derivative
   * should be computed.
   *
   * @param[out] jacobian Vector of computed derivative values of the specific
   * heat with respect to the field of the specified @p id.
   */
  void
  vector_jacobian(const std::map<field, std::vector<double>> &field_vectors,
                  const field                                 id,
                  std::vector<double> &jacobian_vector) override
  {
    Assert(field_vectors.find(field::temperature) != field_vectors.end(),
           PhysicialPropertyModelFieldUndefined("EvaporationModelTemperature",
                                                "temperature"));
    vector_numerical_jacobian(field_vectors, id, jacobian_vector);
  };

  /**
   * @brief Compute the enthalpy of a phase change material for a temperature
   * \f$T\f$.
   *
   * The enthalpy \f$(H)\f$ is defined:
   *
   * - In pure liquid \f$(T>T_\mathrm{l})\f$ as:\n
   * \f$H(T) = c_\mathrm{p,s} T_\mathrm{s} + 0.5(c_\mathrm{p,s}+c_\mathrm{p,l})
   * (T_\mathrm{l}-T_\mathrm{s}) + h_\mathrm{l} + c_\mathrm{p,l}
   * (T-T_\mathrm{l})\f$\n\n
   *
   * - In liquid-solid mixture \f$(T_\mathrm{s} \leq T \leq T_\mathrm{l})\f$
   * as:\n
   *\f$H(T) = c_\mathrm{p,s} T_\mathrm{s} + 0.5(c_\mathrm{p,s}+c_\mathrm{p,l})
   * (T_\mathrm{l}-T_\mathrm{s}) + \alpha_\mathrm{l} h_\mathrm{l}\f$\n
   * where \f$\alpha_\mathrm{l} = \frac{T-T_\mathrm{s}}{T_\mathrm{l}-
   * T_\mathrm{s}}\f$ is the liquid fraction.\n\n
   *
   * - In pure solid \f$(T<T_\mathrm{s})\f$ as:\n
   * \f$H(T) = c_\mathrm{p,s} T\f$
   *
   * @param[in] T temperature at which the enthalpy is computed.
   *
   * @return Value of the enthalpy evaluated at \f$T\f$.
   */

  inline double
  enthalpy(const double T)
  {
    if (T > param.T_liquidus)
      return (param.cp_s * param.T_solidus +
              0.5 * (param.cp_l + param.cp_s) *
                (param.T_liquidus - param.T_solidus) +
              param.latent_enthalpy + (T - param.T_liquidus) * param.cp_l);
    else if (T > param.T_solidus)
      {
        liquid_fraction = calculate_liquid_fraction(T, param);
        return (param.cp_s * param.T_solidus +
                0.5 * (param.cp_l + param.cp_s) * (T - param.T_solidus) +
                param.latent_enthalpy * liquid_fraction);
      }
    else
      return param.cp_s * T;
  }

  /// Temperature difference between the current and the previous time below
  /// which the secant specific heat is taken over an interval of this width
  /// starting at the lower of the two temperatures.
  static constexpr double minimum_secant_temperature_difference = 1e-6;

private:
  /**
   * @brief Compute the secant specific heat between two temperatures.
   *
   * @param[in] temperature Temperature at the current time.
   *
   * @param[in] temperature_p1 Temperature at the previous time.
   *
   * @return \f$\frac{H(T)-H(T^n)}{T-T^n}\f$ if \f$|T-T^n|\geq\delta T\f$, and
   * \f$\frac{H(T_\mathrm{min}+\delta T)-H(T_\mathrm{min})}{\delta T}\f$ with
   * \f$T_\mathrm{min}=\min(T,T^n)\f$ otherwise, where \f$\delta T\f$ is
   * minimum_secant_temperature_difference.
   */
  inline double
  secant_specific_heat(const double temperature, const double temperature_p1)
  {
    const double temperature_difference = temperature - temperature_p1;
    if (std::abs(temperature_difference) <
        minimum_secant_temperature_difference)
      {
        // One-sided secant starting at the lower temperature, which is the
        // specific heat that the former clipping of the temperatures gave
        const double lower_temperature = std::min(temperature, temperature_p1);
        return (enthalpy(lower_temperature +
                         minimum_secant_temperature_difference) -
                enthalpy(lower_temperature)) /
               minimum_secant_temperature_difference;
      }
    return (enthalpy(temperature) - enthalpy(temperature_p1)) /
           temperature_difference;
  }

  /**
   * @brief Throw if the time-stepping method is not supported by the model.
   */
  void
  check_time_stepping_method()
  {
    const auto method = get_simulation_control()->get_assembly_method();
    AssertThrow(
      method == Parameters::SimulationControl::TimeSteppingMethod::bdf1 ||
        method == Parameters::SimulationControl::TimeSteppingMethod::bdf2,
      ExcMessage(
        "The phase_change specific heat model supports only the bdf1 and "
        "bdf2 time-stepping methods, but the time-stepping method is " +
        std::string(magic_enum::enum_name(method)) +
        ". Set the method of the simulation control subsection to bdf1 or "
        "bdf2."));
  }

  const Parameters::PhaseChange param;
  double                        liquid_fraction;
};

#endif
