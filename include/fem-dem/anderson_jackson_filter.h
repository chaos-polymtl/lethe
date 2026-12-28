// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_anderson_jackson_filter_h
#define lethe_anderson_jackson_filter_h

#include <core/fluid_dynamics_boundary_conditions.h>
#include <core/parameters_cfd_dem.h>
#include <core/shape.h>
#include <core/simulation_control.h>
#include <core/vector.h>

#include <deal.II/base/conditional_ostream.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/point.h>
#include <deal.II/base/tensor.h>
#include <deal.II/base/types.h>

#include <deal.II/dofs/dof_handler.h>

#include <deal.II/fe/mapping.h>

#include <deal.II/lac/affine_constraints.h>

#include <deal.II/numerics/rtree.h>

#include <array>
#include <limits>
#include <memory>
#include <utility>
#include <vector>

/**
 * @brief Anderson-Jackson filter of a flow resolved around immersed solids.
 *
 * The filter computes the phase averages of Anderson and Jackson (1967) at the
 * nodes of the velocity, which are the centers of the filter:
 * \f[
 *   M(\mathbf{x}) = \int_\Omega g \, \mathrm{d}V, \quad
 *   E(\mathbf{x}) = \int_\Omega I_f \, g \, \mathrm{d}V, \quad
 *   \bar{\mathbf{u}}_f(\mathbf{x}) = \frac{1}{E} \int_\Omega I_f \, \mathbf{u}
 *   \, g \, \mathrm{d}V, \quad
 *   \bar{p}_f(\mathbf{x}) = \frac{1}{E} \int_\Omega I_f \, p \, g \,
 *   \mathrm{d}V,
 * \f]
 * where \f$g(|\mathbf{x}-\mathbf{y}|)\f$ is a kernel of unit mass and compact
 * support, \f$I_f(\mathbf{y})\f$ is the indicator of the fluid and
 * \f$M\f$ is the mass of the kernel in the domain. The fluid and solid volume
 * fractions are \f$E\f$ and \f$M-E\f$ away from the boundaries of the domain
 * (see compute_filtered_fields()).
 *
 * Every process integrates its own cells once and adds the contribution of
 * their quadrature points to the filter centers within the support of the
 * kernel. To this end, the filter centers are sent to the processes that own
 * cells within their reach, which return partial integrals.
 *
 * @tparam dim Number of spatial dimensions.
 */
template <int dim>
class AndersonJacksonFilter
{
public:
  /// Component of the pressure in the filtered fields. The components of the
  /// velocity come first.
  static constexpr unsigned int pressure_component = dim;

  /// Component of the fluid volume fraction in the filtered fields.
  static constexpr unsigned int fluid_volume_fraction_component = dim + 1;

  /// Component of the kernel mass in the filtered fields.
  static constexpr unsigned int kernel_mass_component = dim + 2;

  /// Component of the solid volume fraction in the filtered fields.
  static constexpr unsigned int solid_volume_fraction_component = dim + 3;

  /// Component equal to 1 where the filtered velocity and pressure are defined
  /// and to 0 where they are not.
  static constexpr unsigned int valid_component = dim + 4;

  /// Number of components of the filtered fields.
  static constexpr unsigned int n_components = dim + 5;

  /**
   * @brief Statistics used to verify the result of the filter. They are reduced
   * over all the processes.
   */
  struct Statistics
  {
    /// Number of cells that lie in the fluid.
    dealii::types::global_cell_index n_fluid_cells = 0;

    /// Number of cells that lie in a solid.
    dealii::types::global_cell_index n_solid_cells = 0;

    /// Number of cells that may be cut by a solid.
    dealii::types::global_cell_index n_cut_cells = 0;

    /// Number of filter centers where the filtered velocity and pressure are
    /// not defined.
    dealii::types::global_dof_index n_undefined_averages = 0;

    /// Minimum kernel mass.
    double minimum_kernel_mass = std::numeric_limits<double>::max();

    /// Maximum kernel mass.
    double maximum_kernel_mass = std::numeric_limits<double>::lowest();

    /// Minimum fluid volume fraction.
    double minimum_fluid_volume_fraction = std::numeric_limits<double>::max();

    /// Maximum fluid volume fraction.
    double maximum_fluid_volume_fraction =
      std::numeric_limits<double>::lowest();

    /// Volume of the solids integrated with the quadrature of the filter.
    double solid_volume = 0.;

    /// Integral of the solid volume fraction. In a periodic domain, it is equal
    /// to the volume of the solids up to the discretization error.
    double solid_volume_fraction_integral = 0.;
  };

  /**
   * @brief Constructor.
   *
   * @param[in] filter_parameters Parameters of the filter.
   *
   * @param[in] fluid_dof_handler DoFHandler of the velocity and pressure. It
   * must outlive the filter.
   *
   * @param[in] mapping Mapping of the mesh. It must outlive the filter.
   *
   * @param[in] boundary_conditions Boundary conditions of the fluid. They must
   * outlive the filter.
   */
  AndersonJacksonFilter(
    const Parameters::AndersonJacksonFilter &filter_parameters,
    const dealii::DoFHandler<dim>           &fluid_dof_handler,
    const dealii::Mapping<dim>              &mapping,
    const BoundaryConditions::FluidDynamicsBoundaryConditions<dim>
      &boundary_conditions);

  /**
   * @brief Filter a solution.
   *
   * The velocity functions of the boundary conditions are evaluated at their
   * current time.
   *
   * @param[in] fluid_solution Velocity and pressure, with their ghost values.
   *
   * @param[in] solids Shapes of the immersed solids.
   */
  void
  apply(const GlobalVectorType                         &fluid_solution,
        const std::vector<std::shared_ptr<Shape<dim>>> &solids);

  /**
   * @brief Write the filtered fields next to the output of the simulation, with
   * the suffix "_filtered".
   *
   * @param[in] simulation_control Simulation control, which provides the
   * folder, the name, the format, the time and the iteration of the output.
   */
  void
  write_output(const SimulationControl &simulation_control) const;

  /**
   * @brief Return the DoFHandler of the filtered fields.
   *
   * @return DoFHandler of the filtered fields.
   */
  const dealii::DoFHandler<dim> &
  get_dof_handler() const
  {
    return dof_handler;
  }

  /**
   * @brief Return the filtered fields, with their ghost values.
   *
   * @return Filtered fields.
   */
  const GlobalVectorType &
  get_filtered_fields() const
  {
    return filtered_fields;
  }

  /**
   * @brief Return the statistics of the last application of the filter.
   *
   * @return Statistics of the filter.
   */
  const Statistics &
  get_statistics() const
  {
    return statistics;
  }

private:
  /// Integrals of the kernel times the velocity, the pressure, an indicator and
  /// one, in the order of the first components of the filtered fields.
  using Moments = dealii::Tensor<1, dim + 3>;

  /// Moments of a filter center over the cells, where the indicator is the one
  /// of the fluid, and over the non-periodic boundaries, where the indicator
  /// and the velocity are the ones of the walls.
  using CenterMoments = std::array<Moments, 2>;

  /// Degrees of freedom of the components of a filter center.
  using CenterDoFs = std::array<dealii::types::global_dof_index, n_components>;

  /// R-tree of filter centers with a pointer to their moments.
  using CenterTree =
    dealii::RTree<std::pair<dealii::Point<dim>, CenterMoments *>>;

  /**
   * @brief Batch of neighboring quadrature points, whose contributions are
   * added together to the filter centers.
   */
  struct SourceBatch
  {
    /// Location of the points.
    std::vector<dealii::Point<dim>> points;

    /// Weights of the points in the moments.
    std::vector<Moments> weights;
  };

  /**
   * @brief Compute the moments of the filter centers owned by this process.
   *
   * @param[in] fluid_solution Velocity and pressure, with their ghost values.
   *
   * @param[in] solids Shapes of the immersed solids.
   *
   * @param[in] centers Filter centers owned by this process.
   *
   * @return Moments of the filter centers.
   */
  std::vector<CenterMoments>
  compute_moments(const GlobalVectorType &fluid_solution,
                  const std::vector<std::shared_ptr<Shape<dim>>> &solids,
                  const std::vector<dealii::Point<dim>>          &centers);

  /**
   * @brief Add the contribution of the locally owned cells and of their
   * boundary faces to the moments of the filter centers.
   *
   * The cells cut by a solid are integrated with an iterated Gauss quadrature,
   * at the points of which the indicator of the fluid is evaluated.
   *
   * @tparam kernel_type Kernel of the filter.
   *
   * @param[in] fluid_solution Velocity and pressure, with their ghost values.
   *
   * @param[in] solids Shapes of the immersed solids.
   *
   * @param[in] center_tree Filter centers within reach of the cells.
   */
  template <Parameters::FilterKernelType kernel_type>
  void
  integrate_sources(const GlobalVectorType &fluid_solution,
                    const std::vector<std::shared_ptr<Shape<dim>>> &solids,
                    const CenterTree &center_tree);

  /**
   * @brief Add the contribution of a batch of points to the moments of the
   * filter centers and empty the batch.
   *
   * @tparam KernelType Type of the kernel.
   *
   * @param[in] kernel Kernel of the filter.
   *
   * @param[in] center_tree Filter centers within reach of the cells.
   *
   * @param[in] region Index of the moments of the filter centers: 0 for the
   * points of the cells and 1 for those of the boundaries.
   *
   * @param[in,out] batch Batch of points.
   */
  template <typename KernelType>
  void
  integrate_batch(const KernelType  &kernel,
                  const CenterTree  &center_tree,
                  const unsigned int region,
                  SourceBatch       &batch) const;

  /**
   * @brief Compute the filtered fields and their statistics from the moments.
   *
   * With \f$W\f$ and \f$W_w\f$ the integrals of the kernel over the
   * non-periodic boundaries and over the walls, the volume of fluid added
   * beyond the walls is \f$E_w = \max(0, 1-M) \, W_w / W\f$. The volume
   * fractions \f$E + E_w\f$ and \f$M - E\f$ are divided by their sum:
   * - where the kernel does not reach a non-periodic boundary (\f$W=0\f$) or
   *   where their sum exceeds one, since the sum then only differs from one by
   *   the quadrature error of the kernel;
   * - everywhere, if the parameters request it.
   *
   * @param[in] moments Moments of the filter centers.
   *
   * @param[in] center_dofs Degrees of freedom of the filter centers.
   *
   * @param[in] constraints Constraints of the hanging nodes, which are not
   * filter centers.
   */
  void
  compute_filtered_fields(const std::vector<CenterMoments>        &moments,
                          const std::vector<CenterDoFs>           &center_dofs,
                          const dealii::AffineConstraints<double> &constraints);

  /**
   * @brief Print the statistics of the filter.
   */
  void
  print_statistics() const;

  /// Parameters of the filter.
  const Parameters::AndersonJacksonFilter filter_parameters;

  /// Radius beyond which the kernel is zero.
  const double support_radius;

  /// DoFHandler of the velocity and pressure.
  const dealii::DoFHandler<dim> &fluid_dof_handler;

  /// Mapping of the mesh.
  const dealii::Mapping<dim> &mapping;

  /// Boundary conditions of the fluid.
  const BoundaryConditions::FluidDynamicsBoundaryConditions<dim>
    &boundary_conditions;

  /// MPI communicator of the mesh.
  const MPI_Comm mpi_communicator;

  /// Output stream of the first process.
  const dealii::ConditionalOStream pcout;

  /// DoFHandler of the filtered fields.
  dealii::DoFHandler<dim> dof_handler;

  /// Filtered fields, with their ghost values.
  GlobalVectorType filtered_fields;

  /// Statistics of the last application of the filter.
  Statistics statistics;
};

#endif
