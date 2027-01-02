// SPDX-FileCopyrightText: Copyright (c) 2021-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_cfd_dem_simulation_parameters_h
#define lethe_cfd_dem_simulation_parameters_h

#include <core/parameters.h>
#include <core/parameters_cfd_dem.h>

#include <solvers/simulation_parameters.h>

#include <dem/dem_solver_parameters.h>


template <int dim>
class CFDDEMSimulationParameters
{
public:
  SimulationParameters<dim> cfd_parameters;
  DEMSolverParameters<dim>  dem_parameters;

  std::shared_ptr<Parameters::VoidFractionParameters<dim>> void_fraction;
  Parameters::CFDDEM                                       cfd_dem;

  void
  declare(ParameterHandler             &prm,
          Parameters::SizeOfSubsections size_of_subsections)
  {
    cfd_parameters.declare(prm, size_of_subsections);
    dem_parameters.declare(prm, size_of_subsections);

    void_fraction = std::make_shared<Parameters::VoidFractionParameters<dim>>();
    void_fraction->declare_parameters(prm);
    Parameters::CFDDEM::declare_parameters(prm);
  }

  void
  parse(ParameterHandler &prm)
  {
    cfd_parameters.parse(prm);
    dem_parameters.parse(prm);

    void_fraction->parse_parameters(prm);
    cfd_dem.parse_parameters(prm);

    // With thermal particles (solver type = dem_mp), the power dissipated by
    // the electromagnetic fields is given to the particles as a heat source.
    // The fluid must be lossless, since the energy equation of the fluid is not
    // solved and all the dissipated power is given to the particles. The
    // solution of the time-harmonic Maxwell solver must not be dimensionless,
    // for the heat source to be a power. The void fraction must be calculated
    // with the QCM, since the heat source uses the volumetric contributions of
    // the particles that it calculates.
    if (cfd_parameters.multiphysics.electromagnetics &&
        dem_parameters.model_parameters.solver_type == DEM::SolverType::dem_mp)
      {
        AssertThrow(
          void_fraction->mode == Parameters::VoidFractionMode::qcm,
          ExcMessage(
            "The electromagnetic heat source of the particles requires the quadrature-centered method for the void fraction. Set the mode to qcm in the void fraction subsection."));

        AssertThrow(
          cfd_parameters.multiphysics.time_harmonic_maxwell_parameters
              .electromagnetic_scaling_type !=
            Parameters::ElectromagneticScalingType::none,
          ExcMessage(
            "Time-harmonic Maxwell solution scaling is none, but the electromagnetic heat source of the particles requires a non-dimensionless solution."));

        // Loss models of the fluid (fluid 0, material 0): the imaginary part of
        // the electric permittivity, the electric conductivity and the
        // imaginary part of the magnetic permeability. A model that depends on
        // the temperature cannot be checked once for all temperatures, so only
        // constant models equal to zero are accepted. The field values are not
        // used by a constant model.
        const PhysicalPropertiesManager &physical_properties_manager =
          cfd_parameters.physical_properties_manager;
        const std::vector<std::shared_ptr<PhysicalPropertyModel>>
          fluid_loss_models = {
            physical_properties_manager.get_electric_permittivity_imag(0, 0),
            physical_properties_manager.get_electric_conductivity(0, 0),
            physical_properties_manager.get_magnetic_permeability_imag(0, 0)};
        const std::map<field, double> no_field_values;
        for (const auto &fluid_loss_model : fluid_loss_models)
          AssertThrow(
            !fluid_loss_model->depends_on(field::temperature) &&
              fluid_loss_model->value(no_field_values) == 0.,
            ExcMessage(
              "The electromagnetic heat source of the particles requires a lossless fluid, since the energy equation of the fluid is not solved. Use constant models equal to zero for the imaginary part of the electric permittivity, the electric conductivity and the imaginary part of the magnetic permeability of the fluid."));
      }
  }
};

#endif
