// SPDX-FileCopyrightText: Copyright (c) 2021-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/parameters_multiphysics.h>
#include <core/utilities.h>

#include <deal.II/base/exceptions.h>
#include <deal.II/base/parameter_handler.h>
#include <deal.II/base/parsed_function.h>
#include <deal.II/base/utilities.h>

#include <algorithm>
#include <cctype>
#include <memory>
#include <string>
#include <vector>

DeclException1(
  SharpeningThresholdError,
  double,
  << "Sharpening threshold : " << arg1 << " is smaller than 0 or larger than 1."
  << std::endl
  << "Projection-based interface sharpening model requires a sharpening threshold between 0 and 1.");

DeclException1(
  SharpeningThresholdErrorMaxDeviation,
  double,
  << "Sharpening threshold max deviation : " << arg1
  << " is smaller than 0 or larger than 0.5." << std::endl
  << "Adaptive projection-based interface sharpening requires a maximum deviation of the"
  << " sharpening threshold between 0.0 and 0.5. See documentation for further details");

DeclException1(
  ReinitializationMethodFrequencyError,
  int,
  << "Reinitialization method frequency : " << arg1
  << " is equal or smaller than 0." << std::endl
  << "Interface reinitialization method requires an frequency larger than 0.");

DeclException2(
  QMOMScalarNamesCountError,
  std::size_t,
  unsigned int,
  << "The \"scalar names\" of the QMOM subsection has " << arg1
  << " names, but the \"number of scalars\" is " << arg2 << "." << std::endl
  << "Give one name per scalar, or no name to use scalar_0, scalar_1, ...");

DeclException2(
  QMOMScalarDiffusivitiesCountError,
  std::size_t,
  unsigned int,
  << "The \"scalar diffusivities\" of the QMOM subsection has " << arg1
  << " values, but the number of scalars is " << arg2 << "." << std::endl
  << "Give one diffusivity per scalar, or none if the scalars do not "
  << "diffuse.");

DeclException1(
  QMOMScalarNameError,
  std::string,
  << "The scalar name \"" << arg1 << "\" of the QMOM subsection is invalid."
  << std::endl
  << "Scalar names may only contain letters, digits and underscores.");

DeclException1(
  QMOMOddNumberOfMomentsError,
  unsigned int,
  << "The \"number of moments\" of the QMOM subsection is " << arg1
  << ", but it must be even: a phase-space quadrature of N nodes is built "
  << "from 2N moments.");

DeclException2(QMOMProcessConflictError,
               std::string,
               std::string,
               << "The \"" << arg1
               << "\" of the QMOM subsection contradicts the \"" << arg2
               << "\" process, which imposes it." << std::endl
               << "Remove \"" << arg1
               << "\" from the parameter file, or set the "
               << "process to generic.");

DeclException3(
  QMOMDistributionExpressionsCountError,
  std::string,
  unsigned int,
  unsigned int,
  << "The \"" << arg1
  << "\" particle size distribution of the QMOM physics expects " << arg2
  << " expressions, but " << arg3 << " are given." << std::endl
  << "Give the number density, in particles per m^3, followed by the "
  << "parameters of the distribution.");

namespace Parameters
{
  namespace
  {
    /// Deprecated strings of the "transformation type" parameter
    const DeprecatedEnumNames<Parameters::RedistanciationTransformationType>
      deprecated_transformation_type_names = {
        {"piecewise polynomial",
         Parameters::RedistanciationTransformationType::piecewise_polynomial}};

    /// Deprecated strings of the interface reinitialization method "type"
    /// parameter
    const DeprecatedEnumNames<Parameters::ReinitializationMethodType>
      deprecated_reinitialization_method_type_names = {
        {"projection-based interface sharpening",
         Parameters::ReinitializationMethodType::projection_based_sharpening},
        {"pde-based interface reinitialization",
         Parameters::ReinitializationMethodType::pde_based},
        {"geometric interface reinitialization",
         Parameters::ReinitializationMethodType::geometric}};

    /// Deprecated strings of the "electromagnetic scaling type" parameter
    const DeprecatedEnumNames<Parameters::ElectromagneticScalingType>
      deprecated_electromagnetic_scaling_type_names = {
        {"electric field",
         Parameters::ElectromagneticScalingType::electric_field},
        {"magnetic field",
         Parameters::ElectromagneticScalingType::magnetic_field}};

    /**
     * @brief Check whether a QMOM scalar name is valid. The names are used as
     * field names in the output files, so they may only contain letters,
     * digits and underscores.
     *
     * @param[in] scalar_name Name of the scalar.
     *
     * @return Whether the name is non-empty and only contains letters, digits
     * and underscores.
     */
    bool
    is_valid_scalar_name(const std::string &scalar_name)
    {
      const auto is_valid_character = [](const char character) {
        return std::isalnum(static_cast<unsigned char>(character)) != 0 ||
               character == '_';
      };
      return !scalar_name.empty() &&
             std::ranges::all_of(scalar_name, is_valid_character);
    }
  } // namespace
} // namespace Parameters

template <int dim>
void
Parameters::Multiphysics<dim>::declare_parameters(ParameterHandler &prm) const
{
  prm.enter_subsection("multiphysics");
  {
    prm.declare_entry("fluid dynamics",
                      Patterns::Tools::Convert<bool>::to_string(fluid_dynamics),
                      Patterns::Bool(),
                      "Fluid flow calculation <true|false>");

    prm.declare_entry("heat transfer",
                      Patterns::Tools::Convert<bool>::to_string(heat_transfer),
                      Patterns::Bool(),
                      "Thermic calculation <true|false>");

    prm.declare_entry("tracer",
                      Patterns::Tools::Convert<bool>::to_string(tracer),
                      Patterns::Bool(),
                      "Passive tracer calculation <true|false>");

    prm.declare_entry("cls",
                      Patterns::Tools::Convert<bool>::to_string(CLS),
                      Patterns::Bool(),
                      "CLS calculation <true|false>");

    prm.declare_entry("cahn hilliard",
                      Patterns::Tools::Convert<bool>::to_string(cahn_hilliard),
                      Patterns::Bool(),
                      "Cahn-Hilliard calculation <true|false>");

    prm.declare_entry(
      "electromagnetics",
      Patterns::Tools::Convert<bool>::to_string(electromagnetics),
      Patterns::Bool(),
      "Time harmonic electromagnetics calculation <true|false>");

    prm.declare_entry("continuum solid dynamics",
                      Patterns::Tools::Convert<bool>::to_string(
                        continuum_solid_dynamics),
                      Patterns::Bool(),
                      "Euler-Euler solid phase calculation <true|false>");

    prm.declare_entry(
      "qmom",
      Patterns::Tools::Convert<bool>::to_string(qmom),
      Patterns::Bool(),
      "Quadrature method of moments calculation (requires QMOMKit) "
      "<true|false>");

    // subparameters for heat_transfer
    prm.declare_entry("viscous dissipation",
                      Patterns::Tools::Convert<bool>::to_string(
                        viscous_dissipation),
                      Patterns::Bool(),
                      "Viscous dissipation in heat equation <true|false>");

    prm.declare_entry("thermal buoyancy force",
                      Patterns::Tools::Convert<bool>::to_string(
                        thermal_buoyancy_force),
                      Patterns::Bool(),
                      "Thermal buoyancy force calculation <true|false>");
    prm.declare_entry("microwave heating",
                      Patterns::Tools::Convert<bool>::to_string(
                        microwave_heating),
                      Patterns::Bool(),
                      "Microwave heating calculation <true|false>");
  }
  prm.leave_subsection();

  cls_parameters.declare_parameters(prm);
  cahn_hilliard_parameters.declare_parameters(prm);
  time_harmonic_maxwell_parameters.declare_parameters(prm);
  qmom_parameters.declare_parameters(prm);
}

template <int dim>
void
Parameters::Multiphysics<dim>::parse_parameters(
  ParameterHandler     &prm,
  const Dimensionality &dimensions)
{
  prm.enter_subsection("multiphysics");
  {
    fluid_dynamics           = prm.get_bool("fluid dynamics");
    heat_transfer            = prm.get_bool("heat transfer");
    tracer                   = prm.get_bool("tracer");
    CLS                      = prm.get_bool("cls");
    cahn_hilliard            = prm.get_bool("cahn hilliard");
    electromagnetics         = prm.get_bool("electromagnetics");
    continuum_solid_dynamics = prm.get_bool("continuum solid dynamics");
    qmom                     = prm.get_bool("qmom");

    // subparameters for heat_transfer
    viscous_dissipation    = prm.get_bool("viscous dissipation");
    thermal_buoyancy_force = prm.get_bool("thermal buoyancy force");
    microwave_heating      = prm.get_bool("microwave heating");
  }
  prm.leave_subsection();
  cls_parameters.parse_parameters(prm);
  cahn_hilliard_parameters.parse_parameters(prm, dimensions);
  time_harmonic_maxwell_parameters.parse_parameters(prm, dimensions);
  qmom_parameters.parse_parameters(prm);
}

void
Parameters::CLS::declare_parameters(ParameterHandler &prm) const
{
  prm.enter_subsection("CLS");
  {
    reinitialization_method.declare_parameters(prm);
    surface_tension_force.declare_parameters(prm);
    phase_filter.declare_parameters(prm);

    declare_enum_entry(prm,
                       "viscous dissipative fluid",
                       viscous_dissipative_fluid,
                       "Fluid to which the viscous dissipation is applied "
                       "in the heat equation.",
                       deprecated_fluid_indicator_names());

    prm.declare_entry(
      "diffusivity",
      Patterns::Tools::Convert<double>::to_string(diffusivity),
      Patterns::Double(),
      "Diffusivity (diffusion coefficient in L^2/s) in the phase indicator transport equation. "
      "Default value is 0 to have pure advection.");

    prm.declare_entry(
      "compressible",
      Patterns::Tools::Convert<bool>::to_string(compressible),
      Patterns::Bool(),
      "Enable phase compressibility in the CLS equation. This leads to the inclusion of the phase * div(u) term in the CLS equation. "
      "It should be set to false when the phases are incompressible");
  }
  prm.leave_subsection();
}

void
Parameters::CLS::parse_parameters(ParameterHandler &prm)
{
  prm.enter_subsection("CLS");
  {
    reinitialization_method.parse_parameters(prm);
    surface_tension_force.parse_parameters(prm);
    phase_filter.parse_parameters(prm);

    // Viscous dissipative fluid
    viscous_dissipative_fluid =
      string_to_enum<FluidIndicator>(prm.get("viscous dissipative fluid"),
                                     deprecated_fluid_indicator_names(),
                                     "viscous dissipative fluid");

    diffusivity = prm.get_double("diffusivity");

    compressible = prm.get_bool("compressible");
  }
  prm.leave_subsection();
}

void
Parameters::CLS_ReinitializationMethod::declare_parameters(
  ParameterHandler &prm) const
{
  prm.enter_subsection("interface reinitialization method");
  {
    declare_enum_entry(prm,
                       "type",
                       reinitialization_method_type,
                       "CLS interface reinitialization method.",
                       deprecated_reinitialization_method_type_names);

    prm.declare_entry(
      "frequency",
      Patterns::Tools::Convert<int>::to_string(frequency),
      Patterns::Integer(0),
      "Reinitialization frequency (number of time steps) at which the "
      "interface reinitialization process will be applied to the CLS "
      "phase indicator field.");
    declare_enum_entry(
      prm,
      "verbosity",
      verbosity,
      "States whether the output from the interface reinitialization method "
      "should be printed.",
      deprecated_verbosity_names());

    sharpening.declare_parameters(prm);
    pde_based_interface_reinitialization.declare_parameters(prm);
    geometric_interface_reinitialization.declare_parameters(prm);
  }
  prm.leave_subsection();
}

void
Parameters::CLS_ReinitializationMethod::parse_parameters(ParameterHandler &prm)
{
  prm.enter_subsection("interface reinitialization method");
  {
    this->reinitialization_method_type =
      string_to_enum<Parameters::ReinitializationMethodType>(
        prm.get("type"), deprecated_reinitialization_method_type_names, "type");
    if (this->reinitialization_method_type ==
        Parameters::ReinitializationMethodType::projection_based_sharpening)
      sharpening.enable = true;
    else if (this->reinitialization_method_type ==
             Parameters::ReinitializationMethodType::pde_based)
      pde_based_interface_reinitialization.enable = true;
    else if (this->reinitialization_method_type ==
             Parameters::ReinitializationMethodType::geometric)
      geometric_interface_reinitialization.enable = true;

    this->frequency = prm.get_integer("frequency");
    Assert(this->frequency > 0,
           ReinitializationMethodFrequencyError(this->frequency));

    this->verbosity = string_to_enum<Verbosity>(prm.get("verbosity"),
                                                deprecated_verbosity_names(),
                                                "verbosity");

    this->sharpening.parse_parameters(prm);
    this->pde_based_interface_reinitialization.parse_parameters(prm);
    this->geometric_interface_reinitialization.parse_parameters(prm);
  }
  prm.leave_subsection();
}

void
Parameters::CLS_InterfaceSharpening::declare_parameters(ParameterHandler &prm)
{
  const CLS_InterfaceSharpening defaults;
  prm.enter_subsection("projection-based interface sharpening");
  {
    declare_enum_entry(
      prm,
      "type",
      defaults.type,
      "CLS interface sharpening type, "
      "if constant the sharpening threshold is the same throughout the simulation, "
      "if adaptive the sharpening threshold is determined by binary search, "
      "to ensure mass conservation of the monitored phase.");

    // Parameters for constant sharpening
    prm.declare_entry(
      "threshold",
      Patterns::Tools::Convert<double>::to_string(defaults.threshold),
      Patterns::Double(),
      "Interface sharpening threshold that represents the phase indicator at which "
      "the interphase is considered located");

    // Parameters for adaptive sharpening
    prm.declare_entry(
      "threshold max deviation",
      Patterns::Tools::Convert<double>::to_string(
        defaults.threshold_max_deviation),
      Patterns::Double(),
      "Maximum deviation (from the base value of 0.5) considered in the search "
      "algorithm to ensure mass conservation. "
      "A threshold max deviation of 0.20 results in a search interval from 0.30 to 0.70");

    prm.declare_entry(
      "max iterations",
      Patterns::Tools::Convert<int>::to_string(defaults.max_iterations),
      Patterns::Integer(),
      "Maximum number of iteration in the bissection algorithm that ensures mass conservation");

    prm.declare_entry(
      "monitoring",
      Patterns::Tools::Convert<bool>::to_string(defaults.monitoring),
      Patterns::Bool(),
      "Enable conservation monitoring in multiphase fluid simulations <true|false>");

    prm.declare_entry(
      "tolerance",
      Patterns::Tools::Convert<double>::to_string(defaults.tolerance),
      Patterns::Double(),
      "Tolerance on the mass conservation of the monitored fluid, used with adaptive sharpening");

    declare_enum_entry(
      prm,
      "monitored fluid",
      defaults.monitored_fluid,
      "Fluid for which conservation is monitored, used with adaptive sharpening.",
      deprecated_fluid_indicator_names(),
      single_fluid_indicators());

    // This parameter must be larger than 1 for interface sharpening. Choosing
    // values less than 1 leads to interface smoothing instead of sharpening.
    prm.declare_entry(
      "interface sharpness",
      Patterns::Tools::Convert<double>::to_string(defaults.interface_sharpness),
      Patterns::Double(),
      "Sharpness of the moving interface (parameter alpha in the interface sharpening model)");
  }
  prm.leave_subsection();
}

void
Parameters::CLS_InterfaceSharpening::parse_parameters(ParameterHandler &prm)
{
  prm.enter_subsection("projection-based interface sharpening");
  {
    interface_sharpness = prm.get_double("interface sharpness");

    // Sharpening type
    type = string_to_enum<Parameters::SharpeningType>(prm.get("type"));

    // Parameters for constant sharpening
    threshold = prm.get_double("threshold");

    // Parameters for adaptive sharpening
    threshold_max_deviation = prm.get_double("threshold max deviation");
    max_iterations          = prm.get_integer("max iterations");
    monitoring              = prm.get_bool("monitoring");
    tolerance               = prm.get_double("tolerance");

    // Monitored fluid
    monitored_fluid =
      string_to_enum<FluidIndicator>(prm.get("monitored fluid"),
                                     deprecated_fluid_indicator_names(),
                                     "monitored fluid");

    // Error definitions
    Assert(threshold > 0.0 && threshold < 1.0,
           SharpeningThresholdError(threshold));

    Assert(threshold_max_deviation > 0.0 && threshold_max_deviation < 0.5,
           SharpeningThresholdErrorMaxDeviation(threshold_max_deviation));
  }
  prm.leave_subsection();
}

void
Parameters::CLS_SurfaceTensionForce::declare_parameters(ParameterHandler &prm)
{
  const CLS_SurfaceTensionForce defaults;
  prm.enter_subsection("surface tension force");
  {
    prm.declare_entry("enable",
                      Patterns::Tools::Convert<bool>::to_string(
                        defaults.enable),
                      Patterns::Bool(),
                      "Enable surface tension force calculation <true|false>");

    prm.declare_entry("output auxiliary fields",
                      Patterns::Tools::Convert<bool>::to_string(
                        defaults.output_cls_auxiliary_fields),
                      Patterns::Bool(),
                      "Output the phase indicator gradient and curvature");

    prm.declare_entry(
      "phase indicator gradient diffusion factor",
      Patterns::Tools::Convert<double>::to_string(
        defaults.phase_indicator_gradient_diffusion_factor),
      Patterns::Double(),
      "Factor applied to the filter for phase indicator gradient calculations to damp high-frequency errors");

    prm.declare_entry(
      "curvature diffusion factor",
      Patterns::Tools::Convert<double>::to_string(
        defaults.curvature_diffusion_factor),
      Patterns::Double(),
      "Factor applied to the filter for curvature calculations to damp high-frequency errors");

    declare_enum_entry(
      prm,
      "verbosity",
      defaults.verbosity,
      "State whether the output from the surface tension force calculations should be printed.",
      deprecated_verbosity_names(),
      quiet_or_verbose());


    prm.declare_entry("enable marangoni effect",
                      Patterns::Tools::Convert<bool>::to_string(
                        defaults.enable_marangoni_effect),
                      Patterns::Bool(),
                      "Enable marangoni effect calculation <true|false>");
  }
  prm.leave_subsection();
}

void
Parameters::CLS_SurfaceTensionForce::parse_parameters(ParameterHandler &prm)
{
  prm.enter_subsection("surface tension force");
  {
    enable = prm.get_bool("enable");
    phase_indicator_gradient_diffusion_factor =
      prm.get_double("phase indicator gradient diffusion factor");
    curvature_diffusion_factor = prm.get_double("curvature diffusion factor");

    output_cls_auxiliary_fields = prm.get_bool("output auxiliary fields");

    verbosity = string_to_enum<Verbosity>(prm.get("verbosity"),
                                          deprecated_verbosity_names(),
                                          "verbosity");

    enable_marangoni_effect = prm.get_bool("enable marangoni effect");
  }
  prm.leave_subsection();
}

void
Parameters::CLS_PhaseFilter::declare_parameters(ParameterHandler &prm)
{
  const CLS_PhaseFilter defaults;
  prm.enter_subsection("phase filtration");
  {
    declare_enum_entry(
      prm,
      "type",
      defaults.type,
      "CLS phase indicator filtration type, "
      "if <none> is selected, the phase won't be filtered; "
      "if <tanh> is selected, the filtered phase will be a result of the "
      "following function: \\alpha_f = 0.5 \\tanh(\\beta(\\alpha-0.5)) + 0.5; "
      "where \\beta is a parameter influencing the interface thickness that "
      "must be defined.",
      {},
      {Parameters::FilterType::none, Parameters::FilterType::tanh});
    prm.declare_entry(
      "beta",
      Patterns::Tools::Convert<double>::to_string(defaults.beta),
      Patterns::Double(),
      "This parameter appears in the tanh filter function. It influence "
      "the thickness and the shape of the interface. For higher values of "
      "beta, a thinner and 'sharper/pixelated' interface will be seen.");
    declare_enum_entry(prm,
                       "verbosity",
                       defaults.verbosity,
                       "States whether the filtered data should be printed.",
                       deprecated_verbosity_names(),
                       quiet_or_verbose());
  }
  prm.leave_subsection();
}

void
Parameters::CLS_PhaseFilter::parse_parameters(ParameterHandler &prm)
{
  prm.enter_subsection("phase filtration");
  {
    // filter type
    type = string_to_enum<Parameters::FilterType>(prm.get("type"));

    // beta
    beta = prm.get_double("beta");

    // Verbosity
    verbosity = string_to_enum<Verbosity>(prm.get("verbosity"),
                                          deprecated_verbosity_names(),
                                          "verbosity");
  }
  prm.leave_subsection();
}

void
Parameters::CLS_PDEBasedInterfaceReinitialization::declare_parameters(
  dealii::ParameterHandler &prm)
{
  const CLS_PDEBasedInterfaceReinitialization defaults;
  prm.enter_subsection("PDE-based interface reinitialization");
  {
    prm.declare_entry(
      "output reinitialization steps",
      Patterns::Tools::Convert<bool>::to_string(
        defaults.output_reinitialization_steps),
      Patterns::Bool(),
      "Enables pvtu format outputs of the PDE-based interface reinitialization "
      "steps <true|false>");
    prm.declare_entry(
      "diffusivity multiplier",
      Patterns::Tools::Convert<double>::to_string(
        defaults.diffusivity_multiplier),
      Patterns::Double(),
      "Factor that multiplies the mesh-size in the mesh-dependant diffusion "
      "coefficient of the PDE-based interface reinitialization.");
    prm.declare_entry(
      "diffusivity power",
      Patterns::Tools::Convert<double>::to_string(defaults.diffusivity_power),
      Patterns::Double(),
      "Power value applied to the mesh-size in the mesh-dependant diffusion "
      "coefficient of the PDE-based interface reinitialization.");
    prm.declare_entry("steady-state criterion",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.steady_state_criterion),
                      Patterns::Double(),
                      "Tolerance for the artificial time-stepping scheme.");
    prm.declare_entry("max steps number",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.max_steps_number),
                      Patterns::Integer(),
                      "Maximum number of reinitialization steps.");
    prm.declare_entry(
      "artificial time-step factor",
      Patterns::Tools::Convert<double>::to_string(defaults.dtau_factor),
      Patterns::Double(),
      "Factor multiplying the artificial time step in the PDE-based "
      "interface reinitialization.");
  }
  prm.leave_subsection();
}

void
Parameters::CLS_PDEBasedInterfaceReinitialization::parse_parameters(
  dealii::ParameterHandler &prm)
{
  prm.enter_subsection("PDE-based interface reinitialization");
  {
    this->output_reinitialization_steps =
      prm.get_bool("output reinitialization steps");
    this->diffusivity_multiplier = prm.get_double("diffusivity multiplier");
    this->diffusivity_power      = prm.get_double("diffusivity power");
    this->dtau_factor = prm.get_double("artificial time-step factor");
    this->steady_state_criterion = prm.get_double("steady-state criterion");
    this->max_steps_number       = prm.get_integer("max steps number");
  }
  prm.leave_subsection();
}

void
Parameters::CLS_GeometricInterfaceReinitialization::declare_parameters(
  dealii::ParameterHandler &prm)
{
  const CLS_GeometricInterfaceReinitialization defaults;
  prm.enter_subsection("geometric interface reinitialization");
  {
    prm.declare_entry(
      "output signed distance",
      Patterns::Tools::Convert<bool>::to_string(
        defaults.output_signed_distance),
      Patterns::Bool(),
      "Enables pvtu format outputs of the geometric interface reinitialization "
      "steps <true|false>");
    prm.declare_entry("max reinitialization distance",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.max_reinitialization_distance),
                      Patterns::Double(),
                      "Maximum reinitialization distance value");
    declare_enum_entry(
      prm,
      "transformation type",
      defaults.transformation_type,
      "Transformation function used to get the phase indicator from the signed "
      "distance.",
      deprecated_transformation_type_names);
    prm.declare_entry("tanh thickness",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.tanh_thickness),
                      Patterns::Double(),
                      "Interface thickness for the tanh transformation");
  }
  prm.leave_subsection();
}

void
Parameters::CLS_GeometricInterfaceReinitialization::parse_parameters(
  dealii::ParameterHandler &prm)
{
  prm.enter_subsection("geometric interface reinitialization");
  {
    this->output_signed_distance = prm.get_bool("output signed distance");
    this->max_reinitialization_distance =
      prm.get_double("max reinitialization distance");
    this->transformation_type =
      string_to_enum<Parameters::RedistanciationTransformationType>(
        prm.get("transformation type"),
        deprecated_transformation_type_names,
        "transformation type");
    this->tanh_thickness = prm.get_double("tanh thickness");
  }
  prm.leave_subsection();
}

void
Parameters::CahnHilliard_PhaseFilter::declare_parameters(ParameterHandler &prm)
{
  const CahnHilliard_PhaseFilter defaults;
  prm.enter_subsection("phase filtration");
  {
    declare_enum_entry(
      prm,
      "type",
      defaults.type,
      "CahnHilliard phase filtration type, "
      "if <none> is selected, the phase won't be filtered; "
      "if <clip> is selected, the phase order values above 1 (respectively below -1) will be brought back to 1 (respectively -1); "
      "if <tanh> is selected, the filtered phase will be a result of the "
      "following function: \\alpha_f = \\tanh(\\beta\\alpha); "
      "where beta is a parameter influencing the interface thickness that "
      "must be defined.");
    prm.declare_entry(
      "beta",
      Patterns::Tools::Convert<double>::to_string(defaults.beta),
      Patterns::Double(),
      "This parameter appears in the tanh filter function. It influence "
      "the thickness and the shape of the interface. For higher values of "
      "beta, a thinner and 'sharper/pixelated' interface will be seen.");
    declare_enum_entry(prm,
                       "verbosity",
                       defaults.verbosity,
                       "States whether the filtered data should be printed.",
                       deprecated_verbosity_names(),
                       quiet_or_verbose());
  }
  prm.leave_subsection();
}

void
Parameters::CahnHilliard_PhaseFilter::parse_parameters(ParameterHandler &prm)
{
  prm.enter_subsection("phase filtration");
  {
    // filter type
    type = string_to_enum<Parameters::FilterType>(prm.get("type"));

    // beta
    beta = prm.get_double("beta");

    // Verbosity
    verbosity = string_to_enum<Verbosity>(prm.get("verbosity"),
                                          deprecated_verbosity_names(),
                                          "verbosity");
  }
  prm.leave_subsection();
}

void
Parameters::CahnHilliard::declare_parameters(ParameterHandler &prm) const
{
  prm.enter_subsection("cahn hilliard");
  {
    cahn_hilliard_phase_filter.declare_parameters(prm);

    prm.declare_entry(
      "potential smoothing coefficient",
      Patterns::Tools::Convert<double>::to_string(
        potential_smoothing_coefficient),
      Patterns::Double(),
      "Smoothing coefficient for the chemical potential in the Cahn-Hilliard equations.");

    prm.enter_subsection("epsilon");
    {
      declare_enum_entry(
        prm,
        "method",
        epsilon_set_method,
        "Epsilon is either set to two times the characteristic length (automatic) of the element or user defined on all the domain (manual).");

      prm.declare_entry(
        "value",
        Patterns::Tools::Convert<double>::to_string(epsilon),
        Patterns::Double(),
        "Parameter linked to the interface thickness. Should always be bigger than the characteristic size of the smallest element");

      declare_enum_entry(
        prm,
        "verbosity",
        epsilon_verbosity,
        "Display the value of epsilon for each time iteration if set to verbose.");
    }
    prm.leave_subsection();
  }
  prm.leave_subsection();
}

void
Parameters::CahnHilliard::parse_parameters(ParameterHandler     &prm,
                                           const Dimensionality &dimensions)
{
  prm.enter_subsection("cahn hilliard");
  {
    cahn_hilliard_phase_filter.parse_parameters(prm);

    CahnHilliard::potential_smoothing_coefficient =
      prm.get_double("potential smoothing coefficient");

    prm.enter_subsection("epsilon");
    {
      CahnHilliard::epsilon_set_method =
        string_to_enum<Parameters::EpsilonSetMethod>(prm.get("method"));

      CahnHilliard::epsilon_verbosity =
        string_to_enum<Parameters::EpsilonVerbosity>(prm.get("verbosity"));

      epsilon = prm.get_double("value");
      epsilon *= dimensions.cahn_hilliard_epsilon_scaling;
    }
    prm.leave_subsection();
  }
  prm.leave_subsection();
}

void
Parameters::QMOMPhaseEvolution::declare_parameters(ParameterHandler &prm) const
{
  const QMOMPhaseEvolution defaults;
  prm.enter_subsection("phase evolution");
  {
    prm.declare_entry(
      "enable adaptive node count",
      Patterns::Tools::Convert<bool>::to_string(
        defaults.enable_adaptive_node_count),
      Patterns::Bool(),
      "Enable adaptive node count of the phase-space quadrature "
      "<true|false>");

    prm.declare_entry("minimum weight ratio",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.minimum_weight_ratio),
                      Patterns::Double(0., 1.),
                      "Minimum ratio of the smallest to the largest weight of "
                      "the phase-space quadrature, below which the adaptive "
                      "node count reduces the number of nodes");

    prm.declare_entry("relative tolerance",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.relative_tolerance),
                      Patterns::Double(0.),
                      "Relative tolerance of the adaptive Runge-Kutta "
                      "integration of the trajectories of the quadrature "
                      "nodes in phase space");

    prm.declare_entry("absolute tolerance",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.absolute_tolerance),
                      Patterns::Double(0.),
                      "Absolute tolerance, in the unit of the positions of the "
                      "quadrature nodes, of the adaptive Runge-Kutta "
                      "integration of their trajectories in phase space");
  }
  prm.leave_subsection();
}

void
Parameters::QMOMPhaseEvolution::parse_parameters(ParameterHandler &prm)
{
  prm.enter_subsection("phase evolution");
  {
    enable_adaptive_node_count = prm.get_bool("enable adaptive node count");
    minimum_weight_ratio       = prm.get_double("minimum weight ratio");
    relative_tolerance         = prm.get_double("relative tolerance");
    absolute_tolerance         = prm.get_double("absolute tolerance");
    AssertThrow(relative_tolerance > 0. && absolute_tolerance > 0.,
                ExcMessage("The \"relative tolerance\" (" +
                           Utilities::to_string(relative_tolerance) +
                           ") and the \"absolute tolerance\" (" +
                           Utilities::to_string(absolute_tolerance) +
                           ") of the \"phase evolution\" subsection of the "
                           "QMOM subsection must be strictly positive."));
  }
  prm.leave_subsection();
}

void
Parameters::QMOMGrowth::declare_parameters(ParameterHandler &prm) const
{
  const QMOMGrowth defaults;
  prm.enter_subsection("growth");
  {
    declare_enum_entry(prm,
                       "model",
                       defaults.model,
                       "Model of the growth rate G of the particle size xi: "
                       "constant (G = a), linear (G = a xi) or function (G "
                       "given by an expression of xi and t)");

    prm.declare_entry("growth coefficient",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.growth_coefficient),
                      Patterns::Double(),
                      "Coefficient a of the constant (in m/s) and linear (in "
                      "1/s) growth models");

    prm.declare_entry("Function expression",
                      defaults.function_expression,
                      Patterns::Anything(),
                      "Growth rate G, in m/s, of the function model, as an "
                      "expression of the particle size xi, in m, and of the "
                      "time t, in s");
  }
  prm.leave_subsection();
}

void
Parameters::QMOMGrowth::parse_parameters(ParameterHandler &prm)
{
  prm.enter_subsection("growth");
  {
    model               = string_to_enum<QMOMGrowthModel>(prm.get("model"));
    growth_coefficient  = prm.get_double("growth coefficient");
    function_expression = prm.get("Function expression");
  }
  prm.leave_subsection();
}

void
Parameters::QMOMNucleation::declare_parameters(ParameterHandler &prm) const
{
  const QMOMNucleation defaults;
  prm.enter_subsection("nucleation");
  {
    declare_enum_entry(prm,
                       "model",
                       defaults.model,
                       "Model of the nucleation rate J: constant (J = a) or "
                       "function (J given by an expression of t)");

    prm.declare_entry("nucleation coefficient",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.nucleation_coefficient),
                      Patterns::Double(0.),
                      "Coefficient a, in 1/(m^3 s), of the constant "
                      "nucleation model");

    prm.declare_entry("Function expression",
                      defaults.function_expression,
                      Patterns::Anything(),
                      "Nucleation rate J, in 1/(m^3 s), of the function model, "
                      "as an expression of the time t, in s");

    prm.declare_entry("nuclei mean size",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.nuclei_mean_size),
                      Patterns::Double(0.),
                      "Mean size, in m, of the log-normal distribution of the "
                      "sizes of the nuclei");

    prm.declare_entry("nuclei standard deviation",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.nuclei_standard_deviation),
                      Patterns::Double(0.),
                      "Standard deviation, in m, of the log-normal "
                      "distribution of the sizes of the nuclei");
  }
  prm.leave_subsection();
}

void
Parameters::QMOMNucleation::parse_parameters(ParameterHandler &prm)
{
  prm.enter_subsection("nucleation");
  {
    model = string_to_enum<QMOMNucleationModel>(prm.get("model"));
    nucleation_coefficient    = prm.get_double("nucleation coefficient");
    function_expression       = prm.get("Function expression");
    nuclei_mean_size          = prm.get_double("nuclei mean size");
    nuclei_standard_deviation = prm.get_double("nuclei standard deviation");
    // A zero standard deviation would create nuclei of a single size, whose
    // moments can only be inverted into a single node of the phase-space
    // quadrature
    AssertThrow(nuclei_mean_size > 0. && nuclei_standard_deviation > 0.,
                ExcMessage("The \"nuclei mean size\" (" +
                           Utilities::to_string(nuclei_mean_size) +
                           ") and the \"nuclei standard deviation\" (" +
                           Utilities::to_string(nuclei_standard_deviation) +
                           ") of the \"nucleation\" subsection of the QMOM "
                           "subsection must be strictly positive."));
  }
  prm.leave_subsection();
}

void
Parameters::QMOMCoalescence::declare_parameters(ParameterHandler &prm) const
{
  const QMOMCoalescence defaults;
  prm.enter_subsection("coalescence");
  {
    declare_enum_entry(prm,
                       "model",
                       defaults.model,
                       "Model of the coalescence kernel beta: constant (beta = "
                       "a) or function (beta given by an expression of xi_1, "
                       "xi_2 and t)");

    prm.declare_entry("coalescence coefficient",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.coalescence_coefficient),
                      Patterns::Double(0.),
                      "Coefficient a, in m^3/s, of the constant coalescence "
                      "model");

    prm.declare_entry("Function expression",
                      defaults.function_expression,
                      Patterns::Anything(),
                      "Coalescence kernel beta, in m^3/s, of the function "
                      "model, as an expression of the sizes xi_1 and xi_2, in "
                      "m, of the two particles and of the time t, in s");
  }
  prm.leave_subsection();
}

void
Parameters::QMOMCoalescence::parse_parameters(ParameterHandler &prm)
{
  prm.enter_subsection("coalescence");
  {
    model = string_to_enum<QMOMCoalescenceModel>(prm.get("model"));
    coalescence_coefficient = prm.get_double("coalescence coefficient");
    function_expression     = prm.get("Function expression");
  }
  prm.leave_subsection();
}

void
Parameters::QMOM::declare_parameters(ParameterHandler &prm) const
{
  const QMOM defaults;
  prm.enter_subsection("QMOM");
  {
    declare_enum_entry(prm,
                       "process",
                       defaults.process,
                       "Process simulated. A process other than generic "
                       "imposes the scalars and the number of moments.");

    prm.declare_entry("number of scalars",
                      Patterns::Tools::Convert<unsigned int>::to_string(
                        defaults.number_of_scalars),
                      Patterns::Integer(0),
                      "Number of scalars transported together with the "
                      "moments");

    prm.declare_entry("scalar names",
                      "",
                      Patterns::List(Patterns::Anything()),
                      "Comma-separated names of the scalars, used for the "
                      "output. If empty, the scalars are named scalar_0, "
                      "scalar_1, ...");

    prm.declare_entry("scalar diffusivities",
                      "",
                      Patterns::List(Patterns::Double(0.)),
                      "Comma-separated diffusivities of the scalars, in "
                      "m^2/s. If empty, the scalars do not diffuse.");

    prm.declare_entry("number of moments",
                      Patterns::Tools::Convert<unsigned int>::to_string(
                        defaults.number_of_moments),
                      Patterns::Integer(2),
                      "Number of transported moments, which must be even. "
                      "The phase-space quadrature has half as many nodes.");

    declare_enum_entry(prm,
                       "splitting scheme",
                       defaults.splitting_scheme,
                       "Operator splitting scheme between the physical-space "
                       "transport and the phase-space evolution");

    prm.declare_entry("enable nucleation",
                      Patterns::Tools::Convert<bool>::to_string(
                        defaults.enable_nucleation),
                      Patterns::Bool(),
                      "Include the nucleation source <true|false>");

    prm.declare_entry("enable coalescence",
                      Patterns::Tools::Convert<bool>::to_string(
                        defaults.enable_coalescence),
                      Patterns::Bool(),
                      "Include the coalescence source <true|false>");

    prm.declare_entry("enable growth",
                      Patterns::Tools::Convert<bool>::to_string(
                        defaults.enable_growth),
                      Patterns::Bool(),
                      "Include the growth source <true|false>");

    growth.declare_parameters(prm);
    nucleation.declare_parameters(prm);
    coalescence.declare_parameters(prm);
    phase_evolution.declare_parameters(prm);
    lipid_nanoparticle_production.declare_parameters(prm);
    physical_constants.declare_parameters(prm);
  }
  prm.leave_subsection();
}

void
Parameters::QMOM::parse_parameters(ParameterHandler &prm)
{
  prm.enter_subsection("QMOM");
  {
    process           = string_to_enum<QMOMProcess>(prm.get("process"));
    number_of_scalars = prm.get_integer("number of scalars");
    number_of_moments = prm.get_integer("number of moments");
    scalar_names      = Utilities::split_string_list(prm.get("scalar names"));
    scalar_diffusivities = Utilities::string_to_double(
      Utilities::split_string_list(prm.get("scalar diffusivities")));

    // A process other than generic imposes its scalars and its number of
    // moments. The entries of the parameter file are ignored, but must not
    // contradict the process.
    std::vector<std::string> process_scalar_names;
    unsigned int             process_number_of_moments = number_of_moments;
    switch (process)
      {
        case QMOMProcess::generic:
          break;
        case QMOMProcess::lipid_nanoparticle_production:
          // The scalars are named and ordered after the enumerators
          for (const std::string_view name :
               magic_enum::enum_names<QMOMLipidNanoparticleScalar>())
            process_scalar_names.emplace_back(name);
          process_number_of_moments = 8; // 4-node phase-space quadrature
          break;
      }
    if (process != QMOMProcess::generic)
      {
        const QMOM defaults;
        AssertThrow(number_of_scalars == defaults.number_of_scalars ||
                      number_of_scalars == process_scalar_names.size(),
                    QMOMProcessConflictError("number of scalars",
                                             enum_to_string(process)));
        AssertThrow(scalar_names.empty() ||
                      scalar_names == process_scalar_names,
                    QMOMProcessConflictError("scalar names",
                                             enum_to_string(process)));
        AssertThrow(number_of_moments == defaults.number_of_moments ||
                      number_of_moments == process_number_of_moments,
                    QMOMProcessConflictError("number of moments",
                                             enum_to_string(process)));
        number_of_scalars = process_scalar_names.size();
        scalar_names      = process_scalar_names;
        number_of_moments = process_number_of_moments;
      }
    AssertThrow(number_of_moments % 2 == 0,
                QMOMOddNumberOfMomentsError(number_of_moments));
    number_of_nodes = number_of_moments / 2;

    if (scalar_names.empty())
      for (unsigned int i_scalar = 0; i_scalar < number_of_scalars; ++i_scalar)
        scalar_names.emplace_back("scalar_" + std::to_string(i_scalar));
    AssertThrow(scalar_names.size() == number_of_scalars,
                QMOMScalarNamesCountError(scalar_names.size(),
                                          number_of_scalars));
    for (const std::string &scalar_name : scalar_names)
      AssertThrow(is_valid_scalar_name(scalar_name),
                  QMOMScalarNameError(scalar_name));

    // Without diffusivities, no scalar diffuses
    if (scalar_diffusivities.empty())
      scalar_diffusivities.assign(number_of_scalars, 0.);
    AssertThrow(scalar_diffusivities.size() == number_of_scalars,
                QMOMScalarDiffusivitiesCountError(scalar_diffusivities.size(),
                                                  number_of_scalars));

    splitting_scheme = string_to_enum<Parameters::QMOMSplittingScheme>(
      prm.get("splitting scheme"));

    enable_nucleation  = prm.get_bool("enable nucleation");
    enable_coalescence = prm.get_bool("enable coalescence");
    enable_growth      = prm.get_bool("enable growth");

    growth.parse_parameters(prm);
    nucleation.parse_parameters(prm);
    coalescence.parse_parameters(prm);
    phase_evolution.parse_parameters(prm);
    lipid_nanoparticle_production.parse_parameters(prm);
    physical_constants.parse_parameters(prm);
  }
  prm.leave_subsection();
}

void
Parameters::QMOMLipidNanoparticleProduction::declare_parameters(
  ParameterHandler &prm) const
{
  const QMOMLipidNanoparticleProduction defaults;
  prm.enter_subsection("lipid nanoparticle production");
  {
    prm.declare_entry("operating temperature",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.operating_temperature),
                      Patterns::Double(0.),
                      "Operating temperature [K]");

    prm.declare_entry("ion concentration mixture",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.ion_concentration_mixture),
                      Patterns::Double(0.),
                      "Ion concentration in the mixture [mol/m^3]");

    prm.declare_entry("density aqueous",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.density_aqueous),
                      Patterns::Double(0.),
                      "Density of the aqueous phase [kg/m^3]");

    prm.declare_entry("molar mass aqueous",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.molar_mass_aqueous),
                      Patterns::Double(0.),
                      "Molar mass of the aqueous phase [kg/mol]");

    prm.declare_entry(
      "mole fraction solubility aqueous",
      Patterns::Tools::Convert<double>::to_string(
        defaults.mole_fraction_solubility_aqueous),
      Patterns::Double(0., 1.),
      "Mole fraction solubility of the lipid in the pure aqueous phase [-]");

    prm.declare_entry("permittivity aqueous",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.permittivity_aqueous),
                      Patterns::Double(0.),
                      "Relative permittivity of the aqueous phase [-]");

    prm.declare_entry("density organic",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.density_organic),
                      Patterns::Double(0.),
                      "Density of the organic phase [kg/m^3]");

    prm.declare_entry("molar mass organic",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.molar_mass_organic),
                      Patterns::Double(0.),
                      "Molar mass of the organic phase [kg/mol]");

    prm.declare_entry(
      "mole fraction solubility organic",
      Patterns::Tools::Convert<double>::to_string(
        defaults.mole_fraction_solubility_organic),
      Patterns::Double(0., 1.),
      "Mole fraction solubility of the lipid in the pure organic phase [-]");

    prm.declare_entry("permittivity organic",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.permittivity_organic),
                      Patterns::Double(0.),
                      "Relative permittivity of the organic phase [-]");

    prm.declare_entry(
      "viscosity mixture",
      Patterns::Tools::Convert<double>::to_string(defaults.viscosity_mixture),
      Patterns::Double(0.),
      "Dynamic viscosity of the aqueous and organic mixture [Pa s]");

    prm.declare_entry(
      "shape factor",
      Patterns::Tools::Convert<double>::to_string(defaults.shape_factor),
      Patterns::Double(0.),
      "Volume shape factor of the particles, pi/6 for spheres [-]");

    prm.declare_entry("lipid molecular volume",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.lipid_molecular_volume),
                      Patterns::Double(0.),
                      "Molecular volume of the lipid [m^3]");

    prm.declare_entry("lipid molar mass",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.lipid_molar_mass),
                      Patterns::Double(0.),
                      "Molar mass of the lipid [kg/mol]");

    prm.declare_entry("lipid density",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.lipid_density),
                      Patterns::Double(0.),
                      "Density of the lipid in the particles [kg/m^3]");

    prm.declare_entry(
      "nucleation factor",
      Patterns::Tools::Convert<double>::to_string(defaults.nucleation_factor),
      Patterns::Double(0.),
      "Pre-exponential factor of the nucleation rate [1/(m^3 s)]");

    prm.declare_entry(
      "surface tension",
      Patterns::Tools::Convert<double>::to_string(defaults.surface_tension),
      Patterns::Double(0.),
      "Surface tension (interfacial energy) of the particles [N/m]");

    prm.declare_entry("nuclei standard deviation",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.nuclei_standard_deviation),
                      Patterns::Double(0.),
                      "Standard deviation of the size of the nuclei [m]");

    prm.declare_entry("growth factor",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.growth_factor),
                      Patterns::Double(0.),
                      "Kinetic coefficient of the growth rate [m^3/(kg s)]");

    declare_enum_entry(prm,
                       "growth limitation",
                       defaults.growth_limitation,
                       "Processes that limit the growth rate: the integration "
                       "of the lipids at the surface of the particles, alone "
                       "or in series with the diffusion of the free lipids to "
                       "the particles");

    prm.declare_entry("lipid diffusivity",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.lipid_diffusivity),
                      Patterns::Double(0.),
                      "Diffusivity of the free lipids in the mixture, used "
                      "when their diffusion limits the growth [m^2/s]");

    prm.declare_entry("peg factor",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.peg_factor),
                      Patterns::Double(0., 1.),
                      "Steric hindrance factor of the PEG lipids, the maximum "
                      "attachment efficiency of the coalescence [-]");

    prm.declare_entry("surface potential",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.surface_potential),
                      Patterns::Double(),
                      "Surface potential of the particles [V]");

    prm.declare_entry("hamaker constant",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.hamaker_constant),
                      Patterns::Double(0.),
                      "Hamaker constant of the particles in the mixture [J]");
  }
  prm.leave_subsection();
}

void
Parameters::QMOMLipidNanoparticleProduction::parse_parameters(
  ParameterHandler &prm)
{
  prm.enter_subsection("lipid nanoparticle production");
  {
    operating_temperature     = prm.get_double("operating temperature");
    ion_concentration_mixture = prm.get_double("ion concentration mixture");
    density_aqueous           = prm.get_double("density aqueous");
    molar_mass_aqueous        = prm.get_double("molar mass aqueous");
    mole_fraction_solubility_aqueous =
      prm.get_double("mole fraction solubility aqueous");
    permittivity_aqueous = prm.get_double("permittivity aqueous");
    density_organic      = prm.get_double("density organic");
    molar_mass_organic   = prm.get_double("molar mass organic");
    mole_fraction_solubility_organic =
      prm.get_double("mole fraction solubility organic");
    permittivity_organic      = prm.get_double("permittivity organic");
    viscosity_mixture         = prm.get_double("viscosity mixture");
    shape_factor              = prm.get_double("shape factor");
    lipid_molecular_volume    = prm.get_double("lipid molecular volume");
    lipid_molar_mass          = prm.get_double("lipid molar mass");
    lipid_density             = prm.get_double("lipid density");
    nucleation_factor         = prm.get_double("nucleation factor");
    surface_tension           = prm.get_double("surface tension");
    nuclei_standard_deviation = prm.get_double("nuclei standard deviation");
    growth_factor             = prm.get_double("growth factor");
    growth_limitation =
      string_to_enum<Parameters::QMOMLipidNanoparticleGrowthLimitation>(
        prm.get("growth limitation"));
    lipid_diffusivity = prm.get_double("lipid diffusivity");
    AssertThrow(
      growth_limitation != Parameters::QMOMLipidNanoparticleGrowthLimitation::
                             surface_integration_and_diffusion ||
        lipid_diffusivity > 0.,
      ExcMessage(
        "The \"lipid diffusivity\" of the \"lipid nanoparticle production\" "
        "subsection is " +
        Utilities::to_string(lipid_diffusivity) +
        ", but it must be strictly positive when the \"growth limitation\" "
        "is surface_integration_and_diffusion."));
    peg_factor        = prm.get_double("peg factor");
    surface_potential = prm.get_double("surface potential");
    hamaker_constant  = prm.get_double("hamaker constant");
  }
  prm.leave_subsection();
}

void
Parameters::QMOMPhysicalConstants::declare_parameters(
  ParameterHandler &prm) const
{
  const QMOMPhysicalConstants defaults;
  prm.enter_subsection("physical constants");
  {
    prm.declare_entry("boltzmann constant",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.boltzmann_constant),
                      Patterns::Double(0.),
                      "Boltzmann constant [J/K]");

    prm.declare_entry("avogadro number",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.avogadro_number),
                      Patterns::Double(0.),
                      "Avogadro number [1/mol]");

    prm.declare_entry("elementary charge",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.elementary_charge),
                      Patterns::Double(0.),
                      "Elementary charge [C]");

    prm.declare_entry("permittivity vacuum",
                      Patterns::Tools::Convert<double>::to_string(
                        defaults.permittivity_vacuum),
                      Patterns::Double(0.),
                      "Vacuum permittivity [F/m]");
  }
  prm.leave_subsection();
}

void
Parameters::QMOMPhysicalConstants::parse_parameters(ParameterHandler &prm)
{
  prm.enter_subsection("physical constants");
  {
    boltzmann_constant  = prm.get_double("boltzmann constant");
    avogadro_number     = prm.get_double("avogadro number");
    elementary_charge   = prm.get_double("elementary charge");
    permittivity_vacuum = prm.get_double("permittivity vacuum");
  }
  prm.leave_subsection();
}

unsigned int
Parameters::get_number_of_distribution_parameters(
  const QMOMDistributionType distribution_type)
{
  switch (distribution_type)
    {
      case QMOMDistributionType::none:
        return 0;
      case QMOMDistributionType::normal:
      case QMOMDistributionType::lognormal:
      case QMOMDistributionType::gamma:
      case QMOMDistributionType::weibull:
      case QMOMDistributionType::beta:
        return 2;
      case QMOMDistributionType::chi:
      case QMOMDistributionType::chi_squared:
        return 1;
    }
  AssertThrow(false, ExcInternalError());
  return 0;
}

template <int dim>
void
Parameters::QMOMFunctions<dim>::declare_parameters(ParameterHandler &prm)
{
  prm.enter_subsection("scalars");
  {
    // The number of scalars is not known yet: a single expression is declared
    // by default, which is used for all the scalars and ignored without
    // scalars
    Functions::ParsedFunction<dim>::declare_parameters(prm);
  }
  prm.leave_subsection();

  prm.enter_subsection("particle distribution");
  {
    declare_enum_entry(prm,
                       "type",
                       QMOMDistributionType::none,
                       "Family of the particle size distribution from which "
                       "the moments are computed.");
    Functions::ParsedFunction<dim>::declare_parameters(prm);
  }
  prm.leave_subsection();
}

template <int dim>
void
Parameters::QMOMFunctions<dim>::parse_parameters(ParameterHandler &prm)
{
  // The expressions are split as in FunctionParser, so that the number of
  // components of each function matches the number of expressions
  const auto count_expressions = [&prm]() {
    return static_cast<unsigned int>(
      Utilities::split_string_list(prm.get("Function expression"), ';').size());
  };

  prm.enter_subsection("scalars");
  {
    scalars =
      std::make_shared<Functions::ParsedFunction<dim>>(count_expressions());
    scalars->parse_parameters(prm);
  }
  prm.leave_subsection();

  prm.enter_subsection("particle distribution");
  {
    distribution_type = string_to_enum<QMOMDistributionType>(prm.get("type"));
    const unsigned int n_expressions = count_expressions();
    if (distribution_type != QMOMDistributionType::none)
      {
        const unsigned int n_expected_expressions =
          1 + get_number_of_distribution_parameters(distribution_type);
        AssertThrow(n_expressions == n_expected_expressions,
                    QMOMDistributionExpressionsCountError(
                      prm.get("type"), n_expected_expressions, n_expressions));
      }
    distribution =
      std::make_shared<Functions::ParsedFunction<dim>>(n_expressions);
    distribution->parse_parameters(prm);
  }
  prm.leave_subsection();
}

template <int dim>
void
Parameters::QMOMFunctions<dim>::set_time(const double time)
{
  scalars->set_time(time);
  distribution->set_time(time);
}

template <int dim>
void
Parameters::TimeHarmonicMaxwell<dim>::declare_parameters(
  ParameterHandler &prm) const
{
  prm.enter_subsection("time harmonic maxwell");
  {
    prm.enter_subsection("time coupling strategy");
    {
      declare_enum_entry(prm,
                         "type",
                         time_coupling_strategy,
                         "The type of time coupling strategy to use.");

      prm.declare_entry(
        "coupling iteration",
        Patterns::Tools::Convert<unsigned int>::to_string(coupling_iteration),
        Patterns::Integer(1),
        "Coupling parameter for the time coupling strategy based on "
        "iteration, this parameter represents the number of time iterations "
        "between two consecutive resolutions of the electromagnetic fields.");

      prm.declare_entry(
        "coupling time",
        Patterns::Tools::Convert<double>::to_string(coupling_time),
        Patterns::Double(DBL_MIN),
        "Coupling parameter for the time coupling strategy based on time. "
        "This parameter represents the real time interval between two "
        "consecutive resolutions of the electromagnetic fields.");

      prm.declare_entry(
        "coupling threshold",
        Patterns::Tools::Convert<double>::to_string(coupling_threshold),
        Patterns::Double(0),
        "Coupling parameter for the time coupling strategy based on a "
        "threshold. This parameter represents the change in the "
        "electromagnetic properties of the medium (i.e., permittivity, "
        "permeability or conductivity) that triggers the recomputation of "
        "the electromagnetic fields.)");
    }
    prm.leave_subsection();


    prm.declare_entry(
      "electromagnetic frequency",
      Patterns::Tools::Convert<double>::to_string(electromagnetic_frequency),
      Patterns::Double(0),
      "Frequency of the time harmonic electromagnetic wave excitation (in Hz).");

    declare_enum_entry(
      prm,
      "electromagnetic scaling type",
      electromagnetic_scaling_type,
      "The type of electromagnetic scaling to apply to the solution of the time-harmonic Maxwell solver after solving the linear system. This is relevant when the user wants to recover the physical solution in dimensional units instead of the dimensionless solution used for better conditioning of the linear system.",
      deprecated_electromagnetic_scaling_type_names);

    prm.declare_entry(
      "electric field amplitude",
      Patterns::Tools::Convert<double>::to_string(electric_field_amplitude),
      Patterns::Double(0),
      "The amplitude of the electric field used for the normalization of the solution in [V/m].");

    prm.declare_entry(
      "magnetic field amplitude",
      Patterns::Tools::Convert<double>::to_string(magnetic_field_amplitude),
      Patterns::Double(0),
      "The amplitude of the magnetic field used for the normalization of the solution in [A/m].");

    prm.declare_entry("number of waveguide inlets",
                      Patterns::Tools::Convert<unsigned int>::to_string(
                        number_of_waveguide_inlets),
                      Patterns::Integer(0),
                      "Number of waveguide inlets in the simulation.");

    // Declare a fixed maximum number of waveguide inlets.
    // Only the ones specified by "number of waveguide inlets" will be
    // parsed. This is necessary because declare_parameters runs before the
    // file is read, so we can't know the actual number of inlets at
    // declaration time.
    constexpr unsigned int max_waveguide_inlets = 10;

    for (unsigned int inlet = 0; inlet < max_waveguide_inlets; ++inlet)
      {
        prm.enter_subsection("waveguide inlet " + std::to_string(inlet));
        {
          prm.declare_entry(
            "port boundary id",
            "0",
            Patterns::Integer(0),
            "The boundary id where the waveguide inlet is applied.");

          prm.declare_entry(
            "waveguide power",
            "1",
            Patterns::Double(0),
            "The power of the waveguide mode excitation in Watts. This is used to compute the amplitude of the electromagnetic wave at the inlet in dimensional units.");

          prm.enter_subsection("waveguide mode");
          {
            declare_enum_entry(
              prm,
              "mode type",
              Parameters::WaveguideMode::TE,
              "The waveguide mode excitation for a rectangular waveguide can be either Transverse Electric (TE) or Transverse Magnetic (TM).");

            prm.declare_entry(
              "mode order m",
              "1",
              Patterns::Integer(0),
              "The mode order m in the first transverse direction of the rectangular waveguide.");

            prm.declare_entry(
              "mode order n",
              "0",
              Patterns::Integer(0),
              "The mode order n in the second transverse direction of the rectangular waveguide.");
          }
          prm.leave_subsection();

          const unsigned int num_corners = Utilities::fixed_power<2>(dim - 1);
          for (unsigned int corner = 0; corner < num_corners; ++corner)
            {
              if constexpr (dim == 2)
                {
                  prm.declare_entry("corner " + std::to_string(corner),
                                    "0, 0",
                                    Patterns::List(Patterns::Double(), 2, 2),
                                    "Coordinates of corner " +
                                      std::to_string(corner));
                }
              else if constexpr (dim == 3)
                {
                  prm.declare_entry("corner " + std::to_string(corner),
                                    "0, 0, 0",
                                    Patterns::List(Patterns::Double(), 3, 3),
                                    "Coordinates of corner " +
                                      std::to_string(corner));
                }
            }
        }
        prm.leave_subsection();
      }
  }
  prm.leave_subsection();
}

template <int dim>
void
Parameters::TimeHarmonicMaxwell<dim>::parse_parameters(
  ParameterHandler     &prm,
  const Dimensionality &dimensions)
{
  prm.enter_subsection("time harmonic maxwell");
  {
    prm.enter_subsection("time coupling strategy");
    {
      time_coupling_strategy =
        string_to_enum<Parameters::TimeHarmonicMaxwellCouplingStrategy>(
          prm.get("type"));

      TimeHarmonicMaxwell::coupling_iteration =
        prm.get_integer("coupling iteration");
      TimeHarmonicMaxwell::coupling_time = prm.get_double("coupling time");
      TimeHarmonicMaxwell::coupling_threshold =
        prm.get_double("coupling threshold");
    }
    prm.leave_subsection();

    TimeHarmonicMaxwell::electromagnetic_frequency =
      prm.get_double("electromagnetic frequency") *
      dimensions.electromagnetic_frequency_scaling;

    TimeHarmonicMaxwell::electromagnetic_scaling_type =
      string_to_enum<Parameters::ElectromagneticScalingType>(
        prm.get("electromagnetic scaling type"),
        deprecated_electromagnetic_scaling_type_names,
        "electromagnetic scaling type");

    // The user always provides the electric and magnetic field amplitudes
    // in dimensional units (V/m and A/m respectively). The scaling factors
    // will be applied in the time_harmonic_maxwell class.
    TimeHarmonicMaxwell::electric_field_amplitude =
      prm.get_double("electric field amplitude");

    TimeHarmonicMaxwell::magnetic_field_amplitude =
      prm.get_double("magnetic field amplitude");

    TimeHarmonicMaxwell::number_of_waveguide_inlets =
      prm.get_integer("number of waveguide inlets");

    // Ensure that the number of waveguide inlets is smaller than the
    // maximum declared in declare_parameters.
    AssertThrow(
      TimeHarmonicMaxwell::number_of_waveguide_inlets <= 10,
      ExcMessage(
        "The number of waveguide inlets specified exceeds "
        "the maximum allowed. Please increase the value "
        "of max_waveguide_inlets in the code declare_parameters section of the TimeHarmonicMaxwell class."));

    // Resize vectors to hold the correct number of inlets
    TimeHarmonicMaxwell::waveguide_mode.resize(number_of_waveguide_inlets);
    TimeHarmonicMaxwell::mode_order_m.resize(number_of_waveguide_inlets);
    TimeHarmonicMaxwell::mode_order_n.resize(number_of_waveguide_inlets);
    TimeHarmonicMaxwell::waveguide_boundary_ids.resize(
      number_of_waveguide_inlets);
    TimeHarmonicMaxwell::waveguide_power.resize(number_of_waveguide_inlets);

    for (unsigned int inlet = 0; inlet < number_of_waveguide_inlets; ++inlet)
      {
        prm.enter_subsection("waveguide inlet " + std::to_string(inlet));
        {
          TimeHarmonicMaxwell::waveguide_boundary_ids[inlet] =
            prm.get_integer("port boundary id");

          TimeHarmonicMaxwell::waveguide_power[inlet] =
            prm.get_double("waveguide power");

          // Check that the waveguide power is not zero which would imply no
          // excitation at the inlet.
          AssertThrow(
            TimeHarmonicMaxwell::waveguide_power[inlet] > 0,
            ExcMessage(
              "The waveguide power for the inlet " + std::to_string(inlet) +
              " is zero. Please check the waveguide power parameter in the input prm file for this inlet. If you really want to have no excitation but an open boundary condition at this inlet, you should change the boundary condition type to the impedance boundary condition with zero excitation and the desired admittance."));

          prm.enter_subsection("waveguide mode");
          {
            TimeHarmonicMaxwell::waveguide_mode[inlet] =
              string_to_enum<Parameters::WaveguideMode>(prm.get("mode type"));

            TimeHarmonicMaxwell::mode_order_m[inlet] =
              prm.get_integer("mode order m");

            TimeHarmonicMaxwell::mode_order_n[inlet] =
              prm.get_integer("mode order n");

            // Check that the choice of mode orders is valid
            if (TimeHarmonicMaxwell::mode_order_m[inlet] == 0 &&
                TimeHarmonicMaxwell::mode_order_n[inlet] == 0)
              {
                throw(std::runtime_error(
                  "Invalid waveguide mode orders m and n. "
                  "At least one of the two mode orders must be non-zero."));
              }
          }
          prm.leave_subsection();

          const unsigned int num_corners = Utilities::fixed_power<2>(dim - 1);
          std::array<Tensor<1, dim>, num_corners> tmp_corners;

          for (unsigned int corner = 0; corner < num_corners; ++corner)
            {
              const std::string corner_name =
                "corner " + std::to_string(corner);
              const Tensor<1, dim> corner_value =
                value_string_to_tensor<dim>(prm.get(corner_name));

              tmp_corners[corner] = corner_value;
            }

          // In 3D, verify that the provided corners define a coplanar
          // quadrilateral. This is not useful in 2D as any 2 points are
          // always collinear.
          if constexpr (dim == 3)
            {
              const Tensor<1, dim> vec1 =
                tmp_corners[1] -
                tmp_corners[0]; // Vector from corner 1 to corner 2
              const Tensor<1, dim> vec2 =
                tmp_corners[2] -
                tmp_corners[0]; // Vector from corner 1 to corner 3
              const Tensor<1, dim> vec3 =
                tmp_corners[3] -
                tmp_corners[0]; // Vector from corner 1 to corner 4

              // The triple scalar product (determinant) scales as the
              // volume of the parallelepiped defined by the three vectors.
              // So we make the it dimensionless by a characteristic volume
              // (product of the norms of the three vectors). This way we
              // can set a tolerance that is independent of the actual size
              // of the waveguide.
              const double determinant =
                scalar_product(vec3, cross_product_3d(vec1, vec2)) /
                (vec1.norm() * vec2.norm() * vec3.norm());

              const double tolerance = 1e-10;

              AssertThrow(std::abs(determinant) < tolerance,
                          ExcMessage(
                            "The provided corners for waveguide inlet " +
                            std::to_string(inlet) +
                            " do not define a coplanar quadrilateral. "
                            "Please check the corner coordinates."));
            }

          TimeHarmonicMaxwell::waveguide_corners.push_back(tmp_corners);
        }
        prm.leave_subsection();
      }

    // Check that there is at least one waveguide inlet if the user use the
    // `power` electromagnetic scaling type.
    AssertThrow(
      !((TimeHarmonicMaxwell::electromagnetic_scaling_type ==
         Parameters::ElectromagneticScalingType::power) &&
        TimeHarmonicMaxwell::number_of_waveguide_inlets == 0),
      ExcMessage(
        "The power-based electromagnetic scaling type requires at least one waveguide inlet to be defined. Please check the number of waveguide inlets specified in the input prm file."));
  }
  prm.leave_subsection();
}

template struct Parameters::TimeHarmonicMaxwell<2>;
template struct Parameters::TimeHarmonicMaxwell<3>;
template struct Parameters::Multiphysics<2>;
template struct Parameters::Multiphysics<3>;
template struct Parameters::QMOMFunctions<2>;
template struct Parameters::QMOMFunctions<3>;
