// SPDX-FileCopyrightText: Copyright (c) 2021-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include "solvers/time_harmonic_maxwell.h"
#include <solvers/cahn_hilliard.h>
#include <solvers/cls.h>
#include <solvers/continuum_solid_dynamics.h>
#include <solvers/heat_transfer.h>
#include <solvers/multiphysics_interface.h>
#include <solvers/qmom.h>
#include <solvers/qmom_field_function.h>
#include <solvers/tracer.h>

#include <deal.II/base/exceptions.h>

#include <string>

#define _unused(x) ((void)(x))

DeclException1(
  ThermalBuoyancyWithoutFluidDynamicsError,
  bool,
  << std::boolalpha << "Thermal buoyancy force is activated (" << arg1
  << "), while fluid dynamics is not activated (false)." << std::endl
  << "Thermal buoyancy force cannot be activated without activating fluid dynamics.");

DeclException1(
  ThermalBuoyancyWithoutHeatTransferError,
  bool,
  << std::boolalpha << "Thermal buoyancy force is activated (" << arg1
  << "), while heat transfer is not activated (false)." << std::endl
  << "Thermal buoyancy force cannot be activated without activating heat transfer.");

DeclException1(
  MicrowaveHeatingWithoutElectromagneticsError,
  bool,
  << std::boolalpha << "Microwave heating is activated (" << arg1
  << "), while electromagnetics is not activated (false)." << std::endl
  << "Microwave heating cannot be activated without activating electromagnetics.");

DeclException1(
  MarangoniWithoutFluidDynamicsError,
  bool,
  << std::boolalpha << "Marangoni effect is activated (" << arg1
  << "), while fluid dynamics is not activated (false)." << std::endl
  << "Marangoni effect cannot be activated without activating fluid dynamics.");

DeclException1(
  MarangoniWithoutHeatTransferError,
  bool,
  << std::boolalpha << "Marangoni effect is activated (" << arg1
  << "), while heat transfer is not activated (false)." << std::endl
  << "Marangoni effect cannot be activated without activating heat transfer.");

DeclException1(
  MarangoniWithoutSurfaceTensionForceError,
  bool,
  << std::boolalpha << "Marangoni effect is activated (" << arg1
  << "), while surface tension force is not activated (false)." << std::endl
  << "Marangoni effect cannot be activated without activating surface tension force.");

DeclException1(
  SurfaceTensionForceWithoutCLSError,
  bool,
  << std::boolalpha << "Surface tension force is activated (" << arg1
  << "), while CLS is not activated (false)." << std::endl
  << "Surface tension force cannot be activated without activating CLS.");

DeclException1(
  MarangoniWithoutCLSError,
  bool,
  << std::boolalpha << "Marangoni effect is activated (" << arg1
  << "), while CLS is not activated (false)." << std::endl
  << "Marangoni effect cannot be activated without activating CLS.");

DeclException1(
  InterfaceSharpeningWithoutCLSError,
  bool,
  << std::boolalpha << "Interface sharpening is activated (" << arg1
  << "), while CLS is not activated (false)." << std::endl
  << "Interface sharpening cannot be activated without activating CLS.");

DeclExceptionMsg(CahnHilliardWithHeatTransferError,
                 "Cahn-Hilliard and heat transfer are both activated. "
                 "This combination is not currently supported.");

DeclExceptionMsg(CahnHilliardWithThermalBuoyancyForceError,
                 "Cahn-Hilliard and thermal buoyancy force are both activated. "
                 "This combination is not currently supported.");

DeclException1(
  PhysicsVANSFormNotImplementedError,
  std::string,
  << "The \"" << arg1
  << "\" auxiliary physics is enabled together with the VANS "
     "(volume-averaged Navier-Stokes) fluid dynamics solver, but a "
     "volume-averaged form of this physics is not yet implemented "
     "in Lethe. Disable this physics in the multiphysics subsection, "
     "or use a solver of the standard Navier-Stokes equations "
     "(e.g. lethe-fluid).");

DeclException2(
  HeatTransferOptionNotSupportedWithVANSError,
  std::string,
  std::string,
  << "Heat transfer is enabled with a VANS (volume-averaged Navier-Stokes) "
     "fluid dynamics solver, which does not support "
  << arg1 << ": " << arg2 << std::endl
  << "Disable this option, or use a solver of the standard Navier-Stokes "
     "equations (e.g. lethe-fluid).");

template <int dim>
MultiphysicsInterface<dim>::MultiphysicsInterface(
  const SimulationParameters<dim> &nsparam,
  const std::shared_ptr<parallel::DistributedTriangulationBase<dim>>
                                    &p_triangulation,
  std::shared_ptr<SimulationControl> p_simulation_control,
  ConditionalOStream                &p_pcout,
  const FluidDynamicsFormulation     p_fluid_dynamics_formulation)
  : multiphysics_parameters(nsparam.multiphysics)
  , pcout(p_pcout)
  , fluid_dynamics_formulation(p_fluid_dynamics_formulation)
  , probe_postprocessor(p_simulation_control,
                        nsparam.post_processing.probing_points,
                        nsparam.post_processing.output_frequency,
                        nsparam.post_processing.verbosity)
{
  inspect_multiphysics_models_dependencies(nsparam);

  // Fluid dynamics is always considered active
  // since its DofHandler is required at all time by
  // the other physics. Consequently, disabling it only
  // prevents solving it, but not allocating it.
  {
    active_physics.push_back(PhysicsID::fluid_dynamics);
  }
  if (multiphysics_parameters.heat_transfer)
    {
      verbosity[PhysicsID::heat_transfer] =
        (nsparam.physics_solving_strategy.at(PhysicsID::heat_transfer)
             .verbosity != Parameters::Verbosity::quiet ||
         nsparam.linear_solver.at(PhysicsID::heat_transfer).verbosity !=
           Parameters::Verbosity::quiet) ?
          Parameters::Verbosity::verbose :
          Parameters::Verbosity::quiet;
      active_physics.push_back(PhysicsID::heat_transfer);
      physics[PhysicsID::heat_transfer] = std::make_shared<HeatTransfer<dim>>(
        this, nsparam, p_triangulation, p_simulation_control);
    }
  if (multiphysics_parameters.tracer)
    {
      AssertThrow(fluid_dynamics_formulation ==
                    FluidDynamicsFormulation::standard,
                  PhysicsVANSFormNotImplementedError("Tracer"));
      verbosity[PhysicsID::tracer] =
        (nsparam.physics_solving_strategy.at(PhysicsID::tracer).verbosity !=
           Parameters::Verbosity::quiet ||
         nsparam.linear_solver.at(PhysicsID::tracer).verbosity !=
           Parameters::Verbosity::quiet) ?
          Parameters::Verbosity::verbose :
          Parameters::Verbosity::quiet;
      active_physics.push_back(PhysicsID::tracer);
      physics[PhysicsID::tracer] = std::make_shared<Tracer<dim>>(
        this, nsparam, p_triangulation, p_simulation_control);
    }
  if (multiphysics_parameters.CLS)
    {
      AssertThrow(fluid_dynamics_formulation ==
                    FluidDynamicsFormulation::standard,
                  PhysicsVANSFormNotImplementedError("CLS"));
      verbosity[PhysicsID::CLS] =
        (nsparam.physics_solving_strategy.at(PhysicsID::CLS).verbosity !=
           Parameters::Verbosity::quiet ||
         nsparam.linear_solver.at(PhysicsID::CLS).verbosity !=
           Parameters::Verbosity::quiet) ?
          Parameters::Verbosity::verbose :
          Parameters::Verbosity::quiet;
      active_physics.push_back(PhysicsID::CLS);
      physics[PhysicsID::CLS] = std::make_shared<ConservativeLevelSet<dim>>(
        this, nsparam, p_triangulation, p_simulation_control);
    }

  if (multiphysics_parameters.cahn_hilliard)
    {
      AssertThrow(fluid_dynamics_formulation ==
                    FluidDynamicsFormulation::standard,
                  PhysicsVANSFormNotImplementedError("Cahn-Hilliard"));
      verbosity[PhysicsID::cahn_hilliard] =
        (nsparam.physics_solving_strategy.at(PhysicsID::cahn_hilliard)
             .verbosity != Parameters::Verbosity::quiet ||
         nsparam.linear_solver.at(PhysicsID::cahn_hilliard).verbosity !=
           Parameters::Verbosity::quiet) ?
          Parameters::Verbosity::verbose :
          Parameters::Verbosity::quiet;
      active_physics.push_back(PhysicsID::cahn_hilliard);
      physics[PhysicsID::cahn_hilliard] = std::make_shared<CahnHilliard<dim>>(
        this, nsparam, p_triangulation, p_simulation_control);
    }

  if (multiphysics_parameters.electromagnetics)
    {
      // The volume-averaged form of the time-harmonic Maxwell equations is the
      // same as the standard form, but uses the volume-averaged material
      // properties.
      verbosity[PhysicsID::electromagnetics] =
        (nsparam.linear_solver.at(PhysicsID::electromagnetics).verbosity !=
         Parameters::Verbosity::quiet) ?
          Parameters::Verbosity::verbose :
          Parameters::Verbosity::quiet;

      active_physics.push_back(PhysicsID::electromagnetics);
      physics[PhysicsID::electromagnetics] =
        std::make_shared<TimeHarmonicMaxwell<dim>>(this,
                                                   nsparam,
                                                   p_triangulation,
                                                   p_simulation_control);
    }


  if (multiphysics_parameters.continuum_solid_dynamics)
    {
      // The solid phase exists in the volume-averaged formulation
      AssertThrow(fluid_dynamics_formulation == FluidDynamicsFormulation::VANS,
                  ContinuumSolidDynamicsWithoutVANSError());
      verbosity[PhysicsID::continuum_solid_dynamics] =
        (nsparam.physics_solving_strategy
             .at(PhysicsID::continuum_solid_dynamics)
             .verbosity != Parameters::Verbosity::quiet ||
         nsparam.linear_solver.at(PhysicsID::continuum_solid_dynamics)
             .verbosity != Parameters::Verbosity::quiet) ?
          Parameters::Verbosity::verbose :
          Parameters::Verbosity::quiet;
      active_physics.push_back(PhysicsID::continuum_solid_dynamics);
      physics[PhysicsID::continuum_solid_dynamics] =
        std::make_shared<ContinuumSolidDynamics<dim>>(this,
                                                      nsparam,
                                                      p_triangulation,
                                                      p_simulation_control);
    }

  if (multiphysics_parameters.qmom)
    {
      // The moments of the particle size distributions are computed by
      // QMOMKit
#ifndef LETHE_WITH_QMOMKIT
      AssertThrow(false, QMOMWithoutQMOMKitError());
#endif
      AssertThrow(fluid_dynamics_formulation ==
                    FluidDynamicsFormulation::standard,
                  PhysicsVANSFormNotImplementedError("QMOM"));
      verbosity[PhysicsID::qmom] =
        (nsparam.linear_solver.at(PhysicsID::qmom).verbosity !=
         Parameters::Verbosity::quiet) ?
          Parameters::Verbosity::verbose :
          Parameters::Verbosity::quiet;
      active_physics.push_back(PhysicsID::qmom);
      physics[PhysicsID::qmom] = std::make_shared<QMOM<dim>>(
        this, nsparam, p_triangulation, p_simulation_control);
    }
}

template <int dim>
const GlobalVectorType &
MultiphysicsInterface<dim>::get_projected_phase_indicator_gradient_solution()
{
  // Throw error if CLS is not enabled
  AssertThrow((std::ranges::find(active_physics, PhysicsID::CLS) !=
               active_physics.end()),
              ExcInternalError());
  // Throw error if surface tension force is not enabled
  AssertThrow(
    (multiphysics_parameters.cls_parameters.surface_tension_force.enable),
    ExcInternalError());

  return dynamic_cast<ConservativeLevelSet<dim> &>(*physics[PhysicsID::CLS])
    .get_projected_phase_indicator_gradient_solution();
}

template <int dim>
const GlobalVectorType &
MultiphysicsInterface<dim>::get_curvature_solution()
{
  // Throw error if CLS is not enabled
  AssertThrow((std::ranges::find(active_physics, PhysicsID::CLS) !=
               active_physics.end()),
              ExcInternalError());
  // Throw error if surface tension force is not enabled
  AssertThrow(
    (multiphysics_parameters.cls_parameters.surface_tension_force.enable),
    ExcInternalError());

  return dynamic_cast<ConservativeLevelSet<dim> &>(*physics[PhysicsID::CLS])
    .get_curvature_solution();
}

template <int dim>
const DoFHandler<dim> &
MultiphysicsInterface<dim>::get_curvature_dof_handler()
{
  // Throw error if CLS is not enabled
  AssertThrow((std::ranges::find(active_physics, PhysicsID::CLS) !=
               active_physics.end()),
              ExcInternalError());
  // Throw error if surface tension force is not enabled
  AssertThrow(
    (multiphysics_parameters.cls_parameters.surface_tension_force.enable),
    ExcInternalError());

  return dynamic_cast<ConservativeLevelSet<dim> &>(*physics[PhysicsID::CLS])
    .get_curvature_dof_handler();
}

template <int dim>
const DoFHandler<dim> &
MultiphysicsInterface<dim>::get_projected_phase_indicator_gradient_dof_handler()
{
  // Throw error if CLS is not enabled
  AssertThrow((std::ranges::find(active_physics, PhysicsID::CLS) !=
               active_physics.end()),
              ExcInternalError());
  // Throw error if surface tension force is not enabled
  AssertThrow(
    (multiphysics_parameters.cls_parameters.surface_tension_force.enable),
    ExcInternalError());

  return dynamic_cast<ConservativeLevelSet<dim> &>(*physics[PhysicsID::CLS])
    .get_projected_phase_indicator_gradient_dof_handler();
}

template <int dim>
std::shared_ptr<Shape<dim>>
MultiphysicsInterface<dim>::get_immersed_solid_shape()
{
  // This shared pointer is also used to check if an immersed boundary solid
  // method is being used, depending on whether the pointer is assigned.
  return immersed_solid_shape;
}

template <int dim>
void
MultiphysicsInterface<dim>::set_immersed_solid_shape(
  const std::shared_ptr<Shape<dim>> &shape)
{
  immersed_solid_shape = shape;
}

template <int dim>
void
MultiphysicsInterface<dim>::inspect_multiphysics_models_dependencies(
  const SimulationParameters<dim> &nsparam)
{
  bool thermal_buoyancy_force_enabled =
    nsparam.multiphysics.thermal_buoyancy_force;
  bool heat_transfer_enabled     = nsparam.multiphysics.heat_transfer;
  bool microwave_heating_enabled = nsparam.multiphysics.microwave_heating;
  bool marangoni_effect_enabled =
    nsparam.multiphysics.cls_parameters.surface_tension_force
      .enable_marangoni_effect;
  bool surface_tension_force_enabled =
    nsparam.multiphysics.cls_parameters.surface_tension_force.enable;
  bool fluid_dynamics_enabled = nsparam.multiphysics.fluid_dynamics;
  bool interface_sharpening_enabled =
    nsparam.multiphysics.cls_parameters.reinitialization_method.sharpening
      .enable;
  bool CLS_enabled              = nsparam.multiphysics.CLS;
  bool cahn_hilliard_enabled    = nsparam.multiphysics.cahn_hilliard;
  bool electromagnetics_enabled = nsparam.multiphysics.electromagnetics;

  // To avoid getting unused parameter warning
  _unused(thermal_buoyancy_force_enabled && heat_transfer_enabled &&
          marangoni_effect_enabled && surface_tension_force_enabled &&
          fluid_dynamics_enabled && interface_sharpening_enabled &&
          CLS_enabled && cahn_hilliard_enabled && electromagnetics_enabled);

  // Dependence of thermal buoyancy force on fluid dynamics
  AssertThrow(!(thermal_buoyancy_force_enabled == true &&
                fluid_dynamics_enabled == false),
              ThermalBuoyancyWithoutFluidDynamicsError(
                thermal_buoyancy_force_enabled));

  // Dependence of thermal buoyancy force on heat transfer
  AssertThrow(
    !(thermal_buoyancy_force_enabled == true && heat_transfer_enabled == false),
    ThermalBuoyancyWithoutHeatTransferError(thermal_buoyancy_force_enabled));

  // Dependence of Marangoni effect on fluid dynamics
  AssertThrow(!(marangoni_effect_enabled == true &&
                fluid_dynamics_enabled == false),
              MarangoniWithoutFluidDynamicsError(marangoni_effect_enabled));

  // Dependence of Marangoni effect on heat transfer
  AssertThrow(!(marangoni_effect_enabled == true &&
                heat_transfer_enabled == false),
              MarangoniWithoutHeatTransferError(marangoni_effect_enabled));

  // Dependence of Marangoni effect on surface tension force
  AssertThrow(!(marangoni_effect_enabled == true &&
                surface_tension_force_enabled == false),
              MarangoniWithoutSurfaceTensionForceError(
                marangoni_effect_enabled));

  // Dependence of surface tension force on CLS
  AssertThrow(!(surface_tension_force_enabled == true && CLS_enabled == false),
              SurfaceTensionForceWithoutCLSError(
                surface_tension_force_enabled));

  // Dependence of Marangoni effect on CLS
  AssertThrow(!(marangoni_effect_enabled == true && CLS_enabled == false),
              MarangoniWithoutCLSError(marangoni_effect_enabled));

  // Dependence of interface sharpening on CLS
  AssertThrow(!(interface_sharpening_enabled == true && CLS_enabled == false),
              InterfaceSharpeningWithoutCLSError(interface_sharpening_enabled));

  // Cahn-Hilliard does not support heat transfer
  AssertThrow(!(cahn_hilliard_enabled == true && heat_transfer_enabled == true),
              CahnHilliardWithHeatTransferError());

  // Cahn-Hilliard does not support thermal buoyancy force
  AssertThrow(!(cahn_hilliard_enabled == true &&
                thermal_buoyancy_force_enabled == true),
              CahnHilliardWithThermalBuoyancyForceError());

  // Dependence of Microwave heating in heat transfer on electromagnetics
  AssertThrow(
    !(microwave_heating_enabled == true &&
      (electromagnetics_enabled == false || heat_transfer_enabled == false)),
    MicrowaveHeatingWithoutElectromagneticsError(microwave_heating_enabled));

  // Options of the heat transfer that are not supported by its volume-averaged
  // form
  if (heat_transfer_enabled &&
      fluid_dynamics_formulation == FluidDynamicsFormulation::VANS)
    {
      AssertThrow(!thermal_buoyancy_force_enabled,
                  HeatTransferOptionNotSupportedWithVANSError(
                    "the thermal buoyancy force",
                    "the volume-averaged momentum equation does not include "
                    "this force."));
      AssertThrow(!nsparam.multiphysics.viscous_dissipation,
                  HeatTransferOptionNotSupportedWithVANSError(
                    "viscous dissipation",
                    "this source term is not implemented for the "
                    "volume-averaged heat equation."));
      AssertThrow(!microwave_heating_enabled,
                  HeatTransferOptionNotSupportedWithVANSError(
                    "microwave heating",
                    "the power is dissipated in the mixture of fluid and "
                    "particles, and not only in the fluid."));
      AssertThrow(!nsparam.laser_parameters->activate_laser,
                  HeatTransferOptionNotSupportedWithVANSError(
                    "the laser heat source",
                    "the absorption of the laser by the particles is not "
                    "modeled."));
      AssertThrow(!nsparam.post_processing.calculate_heat_flux,
                  HeatTransferOptionNotSupportedWithVANSError(
                    "the calculation of the heat fluxes",
                    "the heat fluxes and the thermal energy are not weighted "
                    "by the void fraction."));
      AssertThrow(!nsparam.physical_properties_manager.get_rheology()
                     ->depends_on(field::temperature),
                  HeatTransferOptionNotSupportedWithVANSError(
                    "a temperature-dependent viscosity",
                    "the temperature is not available in the volume-averaged "
                    "momentum equation."));
    }
}

template <int dim>
bool
MultiphysicsInterface<dim>::is_field_available(const PhysicsID physics_id) const
{
  // Check if the physics_id is in active_physics
  if (std::ranges::find(active_physics, physics_id) != active_physics.end())
    return true;

  // Special case for the fields projected by the particle projector of the
  // VANS solvers. They are not active physics, but are available as fields in
  // the multiphysics interface when the fluid dynamics formulation is VANS and
  // the VANS solver enabled them with enable_projected_particle_fields().
  if (this->fluid_dynamics_formulation == FluidDynamicsFormulation::VANS)
    {
      if (physics_id == PhysicsID::void_fraction)
        return particle_void_fraction_field_enabled;
      if (physics_id == PhysicsID::particle_temperature)
        return particle_temperature_field_enabled;
    }

  return false;
}

template void
MultiphysicsInterface<2>::postprocess_probes(
  const Mapping<2>         &mapping,
  const DoFHandler<2>      &dof_handler,
  const GlobalVectorType   &present_solution,
  const Variable            variable,
  const ConditionalOStream &pcout);
template void
MultiphysicsInterface<3>::postprocess_probes(
  const Mapping<3>         &mapping,
  const DoFHandler<3>      &dof_handler,
  const GlobalVectorType   &present_solution,
  const Variable            variable,
  const ConditionalOStream &pcout);
template void
MultiphysicsInterface<2>::postprocess_probes(
  const Mapping<2>            &mapping,
  const DoFHandler<2>         &dof_handler,
  const GlobalBlockVectorType &present_solution,
  const Variable               variable,
  const ConditionalOStream    &pcout);
template void
MultiphysicsInterface<3>::postprocess_probes(
  const Mapping<3>            &mapping,
  const DoFHandler<3>         &dof_handler,
  const GlobalBlockVectorType &present_solution,
  const Variable               variable,
  const ConditionalOStream    &pcout);

#ifndef LETHE_USE_LDV
template void
MultiphysicsInterface<2>::postprocess_probes(
  const Mapping<2>                                 &mapping,
  const DoFHandler<2>                              &dof_handler,
  const LinearAlgebra::distributed::Vector<double> &present_solution,
  const Variable                                    variable,
  const ConditionalOStream                         &pcout);
template void
MultiphysicsInterface<3>::postprocess_probes(
  const Mapping<3>                                 &mapping,
  const DoFHandler<3>                              &dof_handler,
  const LinearAlgebra::distributed::Vector<double> &present_solution,
  const Variable                                    variable,
  const ConditionalOStream                         &pcout);
#endif

template class MultiphysicsInterface<2>;
template class MultiphysicsInterface<3>;
