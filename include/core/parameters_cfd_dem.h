// SPDX-FileCopyrightText: Copyright (c) 2020-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_parameters_cfd_dem_h
#define lethe_parameters_cfd_dem_h

#include <core/parameters.h>
#include <core/sub_simulation_control.h>

#include <deal.II/base/parameter_handler.h>
#include <deal.II/base/parsed_function.h>

#include <cstdint>
#include <string>

using namespace dealii;

/**
 * @file parameters_cfd_dem.h
 * @brief Parameter structures for CFD-DEM coupled simulations.
 *
 * This file defines the parameter classes and enumerations used to configure
 * CFD-DEM coupled simulations in Lethe, including void fraction computation
 * methods, drag models, drag coupling strategies, VANS model selection, and
 * the main CFDDEM parameter structure.
 */
namespace Parameters
{
  /**
   * @brief Method used to compute the void fraction field.
   */
  enum class VoidFractionMode
  {
    /// Void fraction prescribed by an analytical function.
    function,
    /// Particle centered method.
    pcm,
    /// Quadrature centered method.
    qcm,
    /// Satellite point method (divided approach).
    spm
  };

  /**
   * @brief Filter kernel used by the Quadrature-Centered Method (QCM) to project
   * particle contributions onto the mesh.
   *
   * The characteristic length \f$ \ell \f$ of the filter is half of
   * VoidFractionParameters::qcm_smoothing_length or, if no smoothing length
   * is given, is calculated from the cell measure (see
   * VoidFractionParameters::qcm_sphere_equal_cell_volume). Its meaning
   * depends on the filter:
   * - spherical: \f$ \ell \f$ is the averaging-sphere radius \f$ R \f$.
   * - gaussian: \f$ \ell \f$ is the standard deviation \f$ \sigma \f$. The
   *   Gaussian has non-compact support and is truncated by the QCM
   *   neighbor-cell stencil.
   * - wendland_c2: \f$ \ell \f$ is the support radius \f$ H \f$ beyond which
   *   the kernel vanishes.
   */
  enum class QCMFilterType
  {
    /// Spherical indicator (heaviside) filter (default, original QCM).
    spherical,
    /// Gaussian filter parametrised by a standard deviation sigma.
    gaussian,
    /// Wendland C2 filter with a compact support of radius H.
    wendland_c2
  };

  /**
   * @brief Quadrature rule used for void fraction integration.
   */
  enum class VoidFractionQuadratureRule
  {
    /// Gauss quadrature rule (default).
    gauss,
    /// Gauss-Lobatto quadrature rule.
    gauss_lobatto
  };

  /**
   * @brief Drag force model for particle-fluid interaction in CFD-DEM.
   */
  enum class DragModel
  {
    /// Di Felice
    difelice,
    /// Rong
    rong,
    /// Dallavalle - Valid only for dilute flows
    dallavalle,
    /// Koch-Hill
    kochhill,
    /// Beetstra
    beetstra,
    /// Gidaspow
    gidaspow
  };


  /**
   * @enum DragCoupling
   * @brief Defines the numerical coupling strategy used for drag force computation between fluid and particles.
   *
   * This enumeration specifies how the drag interaction term is treated in time
   * integration schemes for coupled CFD-DEM or multiphase simulations. The
   * choice of coupling affects both stability and computational cost. The
   * fully_implicit and fully_explicit schemes are named this way since explicit
   * is a reserved keyword in C++. Thus, we use fully_implicit and
   * fully_explicit to ensure a coherent terminology.
   *
   * - **fully_implicit**:
   *   The drag force is evaluated using the current (implicit) fluid
   *   velocities and previous (explicit) particle velocity. The resulting
   *   drag is applied to both the particles and the fluid.
   *   Provides maximum stability, but requires more Newton iterations.
   *
   * - **semi_implicit**:
   *   The drag force on the particles is computed using the previous velocities
   *   of both the particles and the fluid. When transferring momentum to the
   *   fluid, the previous fluid velocity is used to evaluate the momentum
   *   transfer coefficient, while the current fluid velocity is used to
   *   calculate relative velocity between the particle and the fluid. This
   *   provides extensive stability, but for larger time step may lead to a
   *   slight violation of Newton's third law since the drag applied on the
   *   fluid is not strictly equal to the drag applied to the particles.
   *
   * - **fully_explicit**:
   *   The drag is evaluated entirely using known quantities from the previous
   *   time step. The outcome conditionally stable and may require very small
   *   coupling time step when the density of the fluid is much lower than the
   *   density of the particles
   *
   */
  enum class DragCoupling
  {
    /// Fully implicit drag coupling
    fully_implicit,
    /// Semi-implicit drag coupling
    semi_implicit,
    /// Explicit drag coupling
    fully_explicit
  };


  /**
   * @brief Volume-Averaged Navier-Stokes (VANS) model formulation.
   */
  enum class VANSModel
  {
    /// Model A: volume-averaged continuity and momentum equations.
    modelA,
    /// Model B: alternative VANS formulation.
    modelB
  };


  /**
   * @brief Parameters controlling the void fraction computation in CFD-DEM
   * simulations.
   *
   * This class stores the method, quadrature settings, and auxiliary parameters
   * used to compute the void fraction field from the particle distribution.
   *
   * @tparam dim Number of spatial dimensions.
   */
  template <int dim>
  class VoidFractionParameters
  {
  public:
    VoidFractionParameters()
      : void_fraction(1)
    {}

    /**
     * @brief Default destructor.
     */
    virtual ~VoidFractionParameters() = default;

    /**
     * @brief Declare the parameters in the parameter handler.
     *
     * @param[in,out] prm The parameter handler object.
     */
    virtual void
    declare_parameters(ParameterHandler &prm);

    /**
     * @brief Parse the parameters from the parameter handler.
     *
     * @param[in] prm The parameter handler object.
     */
    virtual void
    parse_parameters(ParameterHandler &prm);

  public:
    /// Void fraction computation method.
    VoidFractionMode mode = VoidFractionMode::function;

    /// Analytical void fraction function (used when mode is function).
    Functions::ParsedFunction<dim> void_fraction;

    /// Read particle data from a DEM simulation checkpoint.
    bool read_dem = false;

    /// File name of the DEM simulation checkpoint.
    std::string dem_file_name = "dem";

    /// Smoothing length for L2 projection of the void fraction.
    double l2_smoothing_length = 0.001;

    /// Refinement factor applied to the particle radius for void fraction.
    unsigned int particle_refinement_factor = 0;

    /// Smoothing length used in the quadrature centered method. Half of this
    /// value is the averaging-sphere radius for the spherical filter, the
    /// standard deviation sigma for the gaussian filter and the support radius
    /// H for the wendland_c2 filter.
    double qcm_smoothing_length = 0;

    /// Use a sphere volume equal to the cell volume in QCM.
    bool qcm_sphere_equal_cell_volume = false;

    /// Filter kernel used by the QCM to project particle contributions onto the
    /// mesh. The characteristic length of the filter is taken from
    /// qcm_smoothing_length (and qcm_sphere_equal_cell_volume when no length
    /// is set). For spherical, the length is the averaging-sphere radius. For
    /// gaussian, the length is the standard deviation sigma. For wendland_c2,
    /// the length is the support radius H.
    QCMFilterType qcm_filter_type = QCMFilterType::spherical;

    /// Quadrature rule used for void fraction integration.
    VoidFractionQuadratureRule quadrature_rule =
      VoidFractionQuadratureRule::gauss;

    /// Number of quadrature points per cell used for void fraction integration.
    unsigned int n_quadrature_points = 0;

    /// Project particle velocity onto the fluid mesh.
    bool project_particle_velocity = false;

    /// Output QCM quadrature points and filter characteristics.
    bool output_qcm = false;
  };

  /**
   * @brief Parameters for the CFD-DEM coupled solver.
   *
   * This structure stores the coupling parameters, force model selections,
   * and stabilization options used in CFD-DEM simulations.
   */
  struct CFDDEM
  {
    /// Enable grad-div stabilization.
    bool grad_div = true;

    /// Drag model used for particle-fluid interaction.
    DragModel drag_model = DragModel::difelice;

    /// Numerical coupling strategy for drag force computation.
    DragCoupling drag_coupling = DragCoupling::semi_implicit;

    /// Volume-Averaged Navier-Stokes model formulation.
    VANSModel vans_model = VANSModel::modelA;

    /// Method used to control the DEM sub iterations.
    SubSimulationControlDEM::DEMSubIterationLogic dem_iteration_control =
      SubSimulationControlDEM::DEMSubIterationLogic::fixed_number_of_iterations;

    /// Frequency of DEM-CFD coupling (in DEM time steps).
    unsigned int coupling_frequency = 100;

    /// Fraction of rayleigh time. This is used for when the
    /// DEMSubIterationLogic uses the Rayleigh time.
    double fraction_of_rayleigh_time = 0.1;

    /// Enable drag force on particles.
    bool drag_force = true;

    /// Enable buoyancy force on particles.
    bool buoyancy_force = true;

    /// Enable shear force on particles.
    bool shear_force = true;

    /// Enable pressure gradient force on particles.
    bool pressure_force = true;

    /// Enable Saffman lift force on particles.
    bool saffman_lift_force = false;

    /// Enable Magnus lift force on particles.
    bool magnus_lift_force = false;

    /// Enable rotational viscous torque on particles.
    bool rotational_viscous_torque = false;

    /// Enable vortical viscous torque on particles.
    bool vortical_viscous_torque = false;

    /// Include the void fraction time derivative in the equations.
    bool void_fraction_time_derivative = true;

    /// Use interpolated void fraction instead of cell-averaged values.
    bool interpolated_void_fraction = true;

    /// Stabilization constant for the void fraction equation.
    double cstar = 1;

    /// Enable implicit stabilization of the void fraction.
    bool implicit_stabilization = true;

    /// Enable output of particle statistics.
    bool particle_statistics = true;

    /// Project particle forces onto the fluid mesh.
    bool project_particle_forces = false;

    /**
     * @brief Declare the parameters in the parameter handler.
     *
     * @param[in,out] prm The parameter handler object.
     */
    static void
    declare_parameters(ParameterHandler &prm);

    /**
     * @brief Parse the parameters from the parameter handler.
     *
     * @param[in] prm The parameter handler object.
     */
    void
    parse_parameters(ParameterHandler &prm);
  };

  /**
   * @brief Kernel of the Anderson-Jackson filter.
   */
  enum class FilterKernelType : std::uint8_t
  {
    /// Gaussian kernel truncated at a finite radius and renormalized to unit
    /// mass.
    gaussian,
    /// Top-hat kernel, i.e. the normalized indicator function of a ball.
    top_hat,
    /// Wendland C2 kernel, which vanishes smoothly at its support radius.
    wendland
  };

  /**
   * @brief Parameters of the Anderson-Jackson filter used to compute
   * phase-averaged fields from a resolved CFD-DEM simulation.
   *
   * For a filter centered at \f$\mathbf{x}\f$, the fluid volume fraction is
   * \f$\epsilon_f(\mathbf{x}) = \int_\Omega I_f(\mathbf{y})
   * g(|\mathbf{x}-\mathbf{y}|) \mathrm{d}V_{\mathbf{y}}\f$ and the
   * phase-averaged fluid velocity is \f$\bar{\mathbf{u}}_f(\mathbf{x}) =
   * \int_\Omega I_f \mathbf{u} g \mathrm{d}V / \epsilon_f(\mathbf{x})\f$, where
   * \f$I_f\f$ is the fluid indicator and \f$g\f$ is a kernel of unit mass.
   */
  struct AndersonJacksonFilter
  {
    /// Kernel of the filter.
    FilterKernelType kernel_type = FilterKernelType::gaussian;

    /// Width of the filter. This is the standard deviation of the Gaussian
    /// kernel or the support radius of the top-hat and Wendland kernels.
    double filter_width = 1.;

    /// Truncation radius of the Gaussian kernel, expressed in number of
    /// standard deviations.
    double gaussian_cutoff = 3.;

    /// Polynomial degree of the FE_Q space on which the filtered fields are
    /// computed. A value of 0 uses the velocity degree of the fluid.
    unsigned int output_degree = 0;

    /// Number of Gauss quadrature points per direction used to integrate the
    /// source cells. A value of 0 uses the velocity degree plus one.
    unsigned int n_quadrature_points = 0;

    /// Number of subdivisions per direction of the quadrature used on the
    /// cells cut by an immersed solid.
    unsigned int cut_cell_subdivisions = 4;

    /// Filter the pressure in addition to the velocity.
    bool filter_pressure = true;

    /// Fluid volume fraction, relative to the kernel mass, below which the
    /// phase-averaged fields are not defined.
    double minimum_fluid_fraction = 1e-12;

    /// Divide the fluid and solid volume fractions by the kernel mass where
    /// the kernel is truncated by a domain boundary, which renormalizes the
    /// kernel. Away from the boundaries, where the kernel mass is exactly
    /// one, the volume fractions are always divided by its discrete value.
    bool normalize_at_domain_boundaries = false;

    /// Fill the part of the kernel outside of the domain, beyond the walls
    /// where the velocity is imposed, with fluid moving at the velocity of the
    /// wall. This fluid is counted in the fluid volume fraction and in the
    /// phase-averaged velocity.
    bool extend_velocity_beyond_walls = true;

    /// Folder in which the filtered fields are written.
    std::string output_folder = "./filter_output/";

    /// Prefix of the files in which the filtered fields are written.
    std::string output_name = "filtered";

    /// Verbosity of the filter diagnostics.
    Verbosity verbosity = Verbosity::quiet;

    /**
     * @brief Declare the parameters in the parameter handler.
     *
     * @param[in,out] prm The parameter handler.
     */
    static void
    declare_parameters(ParameterHandler &prm);

    /**
     * @brief Parse the parameters from the parameter handler.
     *
     * @param[in,out] prm The parameter handler.
     */
    void
    parse_parameters(ParameterHandler &prm);
  };
} // namespace Parameters
#endif
