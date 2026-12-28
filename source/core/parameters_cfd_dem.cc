// SPDX-FileCopyrightText: Copyright (c) 2020-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/parameters_cfd_dem.h>
#include <core/utilities.h>

#include <deal.II/base/exceptions.h>

namespace Parameters
{
  template <int dim>
  void
  VoidFractionParameters<dim>::declare_parameters(ParameterHandler &prm)
  {
    prm.enter_subsection("void fraction");
    declare_enum_entry(
      prm,
      "mode",
      mode,
      "Choose the method for the calculation of the void fraction.");

    prm.enter_subsection("function");
    void_fraction.declare_parameters(prm);
    prm.leave_subsection();

    prm.declare_entry("read dem",
                      Patterns::Tools::Convert<bool>::to_string(read_dem),
                      Patterns::Bool(),
                      "Define particles using a DEM simulation results file.");

    prm.declare_entry("dem file name",
                      dem_file_name,
                      Patterns::FileName(),
                      "File output dem prefix");

    prm.declare_entry("l2 smoothing length",
                      Patterns::Tools::Convert<double>::to_string(
                        l2_smoothing_length),
                      Patterns::Double(),
                      "The smoothing length for void fraction L2 projection");

    prm.declare_entry(
      "particle refinement factor",
      Patterns::Tools::Convert<unsigned int>::to_string(
        particle_refinement_factor),
      Patterns::Double(),
      "The refinement factor used to calculate the number of pseudo-particles in the satellite point method");

    prm.declare_entry(
      "qcm smoothing length",
      Patterns::Tools::Convert<double>::to_string(qcm_smoothing_length),
      Patterns::Double(),
      "The smoothing length of the QCM filter. Half of this value is the averaging-sphere radius with the spherical filter, the standard deviation sigma with the gaussian filter and the support radius H with the wendland_c2 filter.");

    prm.declare_entry(
      "qcm sphere equal cell volume",
      Patterns::Tools::Convert<bool>::to_string(qcm_sphere_equal_cell_volume),
      Patterns::Bool(),
      "Specify whether the virtual sphere has the same volume as the mesh element");

    declare_enum_entry(
      prm,
      "qcm filter type",
      qcm_filter_type,
      "Filter kernel used by the QCM to project particle contributions. With 'spherical' (default), half of 'qcm smoothing length' is the averaging-sphere radius. With 'gaussian', half of 'qcm smoothing length' is the standard deviation sigma of the Gaussian; sigma should be small compared to the QCM neighbor-cell stencil reach to avoid silent truncation bias. With 'wendland_c2', half of 'qcm smoothing length' is the support radius H of the compactly supported Wendland C2 kernel; H should not exceed the QCM neighbor-cell stencil reach.");

    declare_enum_entry(
      prm,
      "quadrature rule",
      quadrature_rule,
      "Choose which quadrature rule to follow when distributing quadrature points for the QCM void fraction scheme.");

    prm.declare_entry(
      "n quadrature points",
      Patterns::Tools::Convert<unsigned int>::to_string(n_quadrature_points),
      Patterns::Integer(),
      "Number of quadrature points per cell used in the QCM void fraction scheme");

    prm.declare_entry(
      "project particle velocity",
      Patterns::Tools::Convert<bool>::to_string(project_particle_velocity),
      Patterns::Bool(),
      "Specify whether the particle velocity is projected using QCM");

    prm.declare_entry(
      "output qcm",
      Patterns::Tools::Convert<bool>::to_string(output_qcm),
      Patterns::Bool(),
      "Output QCM quadrature points and QCM filter characteristics");

    prm.leave_subsection();
  }

  template <int dim>
  void
  VoidFractionParameters<dim>::parse_parameters(ParameterHandler &prm)
  {
    prm.enter_subsection("void fraction");
    mode = string_to_enum<Parameters::VoidFractionMode>(prm.get("mode"));
    prm.enter_subsection("function");
    void_fraction.parse_parameters(prm);
    prm.leave_subsection();

    read_dem                   = prm.get_bool("read dem");
    dem_file_name              = prm.get("dem file name");
    l2_smoothing_length        = prm.get_double("l2 smoothing length");
    particle_refinement_factor = prm.get_integer("particle refinement factor");
    qcm_smoothing_length       = prm.get_double("qcm smoothing length");
    qcm_sphere_equal_cell_volume = prm.get_bool("qcm sphere equal cell volume");

    qcm_filter_type =
      string_to_enum<Parameters::QCMFilterType>(prm.get("qcm filter type"));

    quadrature_rule = string_to_enum<Parameters::VoidFractionQuadratureRule>(
      prm.get("quadrature rule"));

    n_quadrature_points = prm.get_integer("n quadrature points");

    project_particle_velocity = prm.get_bool("project particle velocity");

    output_qcm = prm.get_bool("output qcm");

    AssertThrow(
      !output_qcm || (mode == VoidFractionMode::qcm),
      ExcMessage(
        "The output of QCM quadrature points is only available when the void fraction mode is set to 'qcm'."));

    prm.leave_subsection();
  }

  void
  CFDDEM::declare_parameters(ParameterHandler &prm)
  {
    const CFDDEM defaults;
    prm.enter_subsection("cfd-dem");
    prm.declare_entry("grad div",
                      Patterns::Tools::Convert<bool>::to_string(
                        defaults.grad_div),
                      Patterns::Bool(),
                      "Choose whether or not to apply grad_div stabilization");
    prm.declare_entry("void fraction time derivative",
                      Patterns::Tools::Convert<bool>::to_string(
                        defaults.void_fraction_time_derivative),
                      Patterns::Bool(),
                      "Choose whether or not to implement d(epsilon)/dt ");
    prm.declare_entry(
      "interpolated void fraction",
      Patterns::Tools::Convert<bool>::to_string(
        defaults.interpolated_void_fraction),
      Patterns::Bool(),
      "Choose whether the void fraction is the one of the cell or the one interpolated at the particle position.");
    prm.declare_entry("drag force",
                      Patterns::Tools::Convert<bool>::to_string(
                        defaults.drag_force),
                      Patterns::Bool(),
                      "Choose whether or not to apply drag force");
    prm.declare_entry("buoyancy force",
                      Patterns::Tools::Convert<bool>::to_string(
                        defaults.buoyancy_force),
                      Patterns::Bool(),
                      "Choose whether or not to apply buoyancy force");
    prm.declare_entry("shear force",
                      Patterns::Tools::Convert<bool>::to_string(
                        defaults.shear_force),
                      Patterns::Bool(),
                      "Choose whether or not to apply shear force");
    prm.declare_entry("pressure force",
                      Patterns::Tools::Convert<bool>::to_string(
                        defaults.pressure_force),
                      Patterns::Bool(),
                      "Choose whether or not to apply pressure force");
    prm.declare_entry("saffman lift force",
                      Patterns::Tools::Convert<bool>::to_string(
                        defaults.saffman_lift_force),
                      Patterns::Bool(),
                      "Choose whether or not to apply Saffman-Mei lift force");
    prm.declare_entry("magnus lift force",
                      Patterns::Tools::Convert<bool>::to_string(
                        defaults.magnus_lift_force),
                      Patterns::Bool(),
                      "Choose whether or not to apply Magnus lift force");
    prm.declare_entry(
      "rotational viscous torque",
      Patterns::Tools::Convert<bool>::to_string(
        defaults.rotational_viscous_torque),
      Patterns::Bool(),
      "Choose whether or not to apply rotational viscous torque on particles");
    prm.declare_entry(
      "vortical viscous torque",
      Patterns::Tools::Convert<bool>::to_string(
        defaults.vortical_viscous_torque),
      Patterns::Bool(),
      "Choose whether or not to apply vortical viscous torque on particles");
    declare_enum_entry(
      prm,
      "drag model",
      defaults.drag_model,
      "The drag model used to determine the drag coefficient.");
    declare_enum_entry(
      prm,
      "dem iteration control",
      defaults.dem_iteration_control,
      "The strategy used to control the DEM iterations in CFD-DEM simulations.");
    prm.declare_entry("coupling frequency",
                      Patterns::Tools::Convert<unsigned int>::to_string(
                        defaults.coupling_frequency),
                      Patterns::Integer(1),
                      "dem-cfd coupling frequency");
    prm.declare_entry(
      "fraction rayleigh time",
      Patterns::Tools::Convert<double>::to_string(
        defaults.fraction_of_rayleigh_time),
      Patterns::Double(0., 1.),
      "Fraction of Rayleigh time used to control the DEM iterations.");
    declare_enum_entry(prm,
                       "vans model",
                       defaults.vans_model,
                       "The volume averaged Navier Stokes model to be solved.");
    prm.declare_entry(
      "grad-div length scale",
      Patterns::Tools::Convert<double>::to_string(defaults.cstar),
      Patterns::Double(),
      "Constant cs for the calculation of the grad-div stabilization (gamma = kinematic_viscosity + cs * velocity)");
    prm.declare_entry(
      "implicit stabilization",
      Patterns::Tools::Convert<bool>::to_string(
        defaults.implicit_stabilization),
      Patterns::Bool(),
      "Choose whether or not to use implicit or explicit stabilization");

    prm.declare_entry(
      "particle statistics",
      Patterns::Tools::Convert<bool>::to_string(defaults.particle_statistics),
      Patterns::Bool(),
      "Outputs statistics about the particles such as their total kinetic energy, angular momentum, etc.");

    declare_enum_entry(
      prm,
      "drag coupling",
      defaults.drag_coupling,
      "Formulation for the drag force. The default value is semi_implicit, which represents the legacy coupling method.");

    prm.declare_entry(
      "project particle forces",
      Patterns::Tools::Convert<bool>::to_string(
        defaults.project_particle_forces),
      Patterns::Bool(),
      "In the VANS solver, specify whether the two-way coupling forces, including the drag, are calculated by projecting the forces acting on the particles onto the fluid grid using the QCM filter.");

    prm.leave_subsection();
  }

  void
  CFDDEM::parse_parameters(ParameterHandler &prm)
  {
    prm.enter_subsection("cfd-dem");
    grad_div = prm.get_bool("grad div");
    void_fraction_time_derivative =
      prm.get_bool("void fraction time derivative");
    interpolated_void_fraction = prm.get_bool("interpolated void fraction");
    drag_force                 = prm.get_bool("drag force");
    buoyancy_force             = prm.get_bool("buoyancy force");
    shear_force                = prm.get_bool("shear force");
    pressure_force             = prm.get_bool("pressure force");
    saffman_lift_force         = prm.get_bool("saffman lift force");
    magnus_lift_force          = prm.get_bool("magnus lift force");
    rotational_viscous_torque  = prm.get_bool("rotational viscous torque");
    vortical_viscous_torque    = prm.get_bool("vortical viscous torque");
    coupling_frequency         = prm.get_integer("coupling frequency");
    fraction_of_rayleigh_time  = prm.get_double("fraction rayleigh time");
    cstar                      = prm.get_double("grad-div length scale");
    implicit_stabilization     = prm.get_bool("implicit stabilization");
    particle_statistics        = prm.get_bool("particle statistics");
    project_particle_forces    = prm.get_bool("project particle forces");

    dem_iteration_control =
      string_to_enum<SubSimulationControlDEM::DEMSubIterationLogic>(
        prm.get("dem iteration control"));

    drag_model = string_to_enum<Parameters::DragModel>(prm.get("drag model"));

    drag_coupling =
      string_to_enum<Parameters::DragCoupling>(prm.get("drag coupling"));

    vans_model = string_to_enum<Parameters::VANSModel>(prm.get("vans model"));
    prm.leave_subsection();
  }

  void
  AndersonJacksonFilter::declare_parameters(ParameterHandler &prm)
  {
    const AndersonJacksonFilter defaults;
    prm.enter_subsection("anderson jackson filter");
    declare_enum_entry(prm,
                       "kernel type",
                       defaults.kernel_type,
                       "Kernel of the filter.");
    prm.declare_entry(
      "filter width",
      Patterns::Tools::Convert<double>::to_string(defaults.filter_width),
      Patterns::Double(0.),
      "Standard deviation of the gaussian kernel or support radius of the other kernels.");
    prm.declare_entry(
      "gaussian cutoff",
      Patterns::Tools::Convert<double>::to_string(defaults.gaussian_cutoff),
      Patterns::Double(0.),
      "Truncation radius of the gaussian kernel, in number of standard deviations.");
    prm.declare_entry(
      "quadrature points",
      Patterns::Tools::Convert<unsigned int>::to_string(
        defaults.quadrature_points),
      Patterns::Integer(0),
      "Number of Gauss quadrature points per direction in a cell. If it is 0, the degree of the velocity plus one is used.");
    prm.declare_entry(
      "cut cell subdivisions",
      Patterns::Tools::Convert<unsigned int>::to_string(
        defaults.cut_cell_subdivisions),
      Patterns::Integer(1),
      "Number of subdivisions per direction of the quadrature of the cells cut by a solid.");
    prm.declare_entry(
      "normalize at domain boundaries",
      Patterns::Tools::Convert<bool>::to_string(
        defaults.normalize_at_domain_boundaries),
      Patterns::Bool(),
      "Divide the volume fractions by their sum where the kernel reaches a non-periodic boundary. They are always divided by it elsewhere.");
    prm.declare_entry(
      "extend velocity beyond walls",
      Patterns::Tools::Convert<bool>::to_string(
        defaults.extend_velocity_beyond_walls),
      Patterns::Bool(),
      "Fill the part of the kernel beyond the walls (noslip, function and function_weak boundary conditions) with fluid moving at the velocity of the walls. If false, this part of the kernel is ignored.");
    declare_enum_entry(prm,
                       "verbosity",
                       defaults.verbosity,
                       "Print the statistics of the filter.",
                       {Verbosity::quiet, Verbosity::verbose});
    prm.leave_subsection();
  }

  void
  AndersonJacksonFilter::parse_parameters(ParameterHandler &prm)
  {
    prm.enter_subsection("anderson jackson filter");
    kernel_type     = string_to_enum<FilterKernelType>(prm.get("kernel type"));
    filter_width    = prm.get_double("filter width");
    gaussian_cutoff = prm.get_double("gaussian cutoff");
    quadrature_points     = prm.get_integer("quadrature points");
    cut_cell_subdivisions = prm.get_integer("cut cell subdivisions");
    normalize_at_domain_boundaries =
      prm.get_bool("normalize at domain boundaries");
    extend_velocity_beyond_walls = prm.get_bool("extend velocity beyond walls");
    verbosity = string_to_enum<Verbosity>(prm.get("verbosity"));
    prm.leave_subsection();

    AssertThrow(filter_width > 0.,
                ExcMessage("The 'filter width' of the Anderson-Jackson filter "
                           "is 0. It must be strictly positive."));
    AssertThrow(kernel_type != FilterKernelType::gaussian ||
                  gaussian_cutoff > 0.,
                ExcMessage("The 'gaussian cutoff' of the Anderson-Jackson "
                           "filter is 0. It must be strictly positive."));
  }
} // namespace Parameters
// Pre-compile the 2D and 3D
template class Parameters::VoidFractionParameters<2>;
template class Parameters::VoidFractionParameters<3>;
