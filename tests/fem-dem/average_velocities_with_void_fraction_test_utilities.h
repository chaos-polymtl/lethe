// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_average_velocities_with_void_fraction_test_utilities_h
#define lethe_average_velocities_with_void_fraction_test_utilities_h

/**
 * @brief Utilities shared by the tests of AverageVelocitiesWithVoidFraction:
 * analytical void fraction and velocity fields, an independent two-pass
 * reference of the time averages at a point, and a small problem that owns
 * the triangulation, the fluid and void fraction DoFHandlers, the solution
 * vectors and the averaging object.
 */

// Deal.II includes
#include <deal.II/base/function.h>
#include <deal.II/base/index_set.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/point.h>
#include <deal.II/base/quadrature.h>
#include <deal.II/base/types.h>
#include <deal.II/base/utilities.h>

#include <deal.II/distributed/tria.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_renumbering.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_q.h>

#include <deal.II/grid/grid_generator.h>

#include <deal.II/lac/la_parallel_vector.h>

#include <deal.II/numerics/vector_tools_interpolate.h>

// Lethe
#include <core/parameters.h>
#include <core/vector.h>

#include <fem-dem/average_velocities_with_void_fraction.h>

// Tests
#include <../tests/tests.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

/// Relative errors below this tolerance are printed as zero.
constexpr double error_tolerance = 1e-12;

/// True if @p VectorType is the deal.II distributed vector.
template <typename VectorType>
constexpr bool is_dealii_vector =
  std::is_same_v<VectorType, LinearAlgebra::distributed::Vector<double>>;

/**
 * @brief Initialize a vector into which VectorTools::interpolate() writes.
 *
 * VectorTools::interpolate() adds to every degree of freedom of the locally
 * owned cells, including those owned by other processes, before it calls
 * compress(VectorOperation::add). A Trilinos vector with ghost entries is
 * read-only, so the Trilinos vector is initialized without them: it buffers
 * the writes to the degrees of freedom of other processes until compress().
 * A deal.II vector must instead hold the locally relevant degrees of freedom
 * as ghost entries, as the vectors of the matrix-free solvers do.
 *
 * @tparam VectorType Type of the vector.
 *
 * @param[out] vector Vector to initialize.
 *
 * @param[in] locally_owned_dofs Locally owned degrees of freedom.
 *
 * @param[in] locally_relevant_dofs Locally relevant degrees of freedom.
 *
 * @param[in] mpi_communicator MPI communicator of the vector.
 */
template <typename VectorType>
void
reinit_interpolation_target(VectorType     &vector,
                            const IndexSet &locally_owned_dofs,
                            const IndexSet &locally_relevant_dofs,
                            const MPI_Comm  mpi_communicator)
{
  if constexpr (is_dealii_vector<VectorType>)
    vector.reinit(locally_owned_dofs, locally_relevant_dofs, mpi_communicator);
  else
    vector.reinit(locally_owned_dofs, mpi_communicator);
}

/// Width of the column of the names of the averaged quantities.
constexpr std::size_t name_column_width = 32;

/**
 * @brief Time of one sample of the averaging and time step with which it is
 * weighted.
 */
struct TimeSample
{
  double time;
  double time_step;
};

/**
 * @brief Build the samples of a simulation that starts at @p start_time and
 * carries out one time step for every entry of @p time_steps, the time of a
 * sample being the time at the end of its time step, as in Lethe.
 *
 * @param[in] start_time Time at the beginning of the first time step.
 *
 * @param[in] time_steps Time steps of the simulation.
 *
 * @return The samples.
 */
inline std::vector<TimeSample>
make_samples(const double start_time, const std::vector<double> &time_steps)
{
  std::vector<TimeSample> samples;
  samples.reserve(time_steps.size());
  double time = start_time;
  for (const double time_step : time_steps)
    {
      time += time_step;
      samples.push_back({.time = time, .time_step = time_step});
    }
  return samples;
}

/**
 * @brief Void fraction that is affine in space with time-dependent
 * coefficients, so that it is represented exactly by FE_Q elements on a
 * Cartesian mesh and that its covariance with the velocity varies in space.
 */
template <int dim>
class VoidFractionField : public Function<dim>
{
public:
  /**
   * @brief Constructor.
   *
   * @param[in] is_uniform_in_space If true, the void fraction only depends on
   * time.
   */
  VoidFractionField(const bool is_uniform_in_space)
    : Function<dim>(1)
    , is_uniform_in_space(is_uniform_in_space)
  {}

  /**
   * @brief Value of the void fraction at the current time.
   *
   * @param[in] p Point at which the void fraction is evaluated.
   *
   * @param[in] component Unused, the void fraction is a scalar.
   *
   * @return Value of the void fraction.
   */
  double
  value(const Point<dim> &p, const unsigned int /*component*/) const override
  {
    const double time          = this->get_time();
    double       void_fraction = 0.5 + 0.1 * std::sin(3. * time);
    if (!is_uniform_in_space)
      {
        void_fraction += 0.05 * std::cos(2. * time) * p[0] + 0.03 * time * p[1];
        if constexpr (dim == 3)
          void_fraction += 0.02 * std::sin(time) * p[2];
      }
    return void_fraction;
  }

private:
  const bool is_uniform_in_space;
};

/**
 * @brief Velocity and pressure fields that are affine in space with
 * time-dependent coefficients. The components differ from each other and
 * from one point to another, so a mix-up of two components or of two support
 * points changes the averaged quantities.
 */
template <int dim>
class VelocityPressureField : public Function<dim>
{
public:
  VelocityPressureField()
    : Function<dim>(dim + 1)
  {}

  /**
   * @brief Value of one component of the fields at the current time.
   *
   * @param[in] p Point at which the fields are evaluated.
   *
   * @param[in] component Component of the fields (velocity components first,
   * pressure last).
   *
   * @return Value of the component.
   */
  double
  value(const Point<dim> &p, const unsigned int component) const override
  {
    const double time = this->get_time();
    if (std::cmp_equal(component, dim))
      return p[0] - p[1] + time;

    const double c = static_cast<double>(component);
    return (1. + c) * (1. + time + time * time) +
           (p[0] - 2. * p[1] + (c + 1.) * p[dim - 1]) * std::cos(5. * time);
  }
};

/**
 * @brief Reference time averages weighted by the void fraction at one point.
 */
template <int dim>
struct ReferenceAverages
{
  /// <eps>
  double void_fraction;

  /// <eps u>, <eps v> and <eps w>
  std::array<double, dim> void_fraction_velocity;

  /// <eps'u'>, <eps'v'> and <eps'w'>
  std::array<double, dim> covariance;

  /// <eps'eps'>
  double variance;

  /// <u>, <v> and <w>
  std::array<double, dim> velocity;
};

/**
 * @brief Compute the time averages at one point directly from their
 * definition, with two passes over the samples: the averages first, then the
 * covariances of the fluctuations around them. This is independent of the
 * Welford update used by AverageVelocitiesWithVoidFraction.
 *
 * @param[in] p Point at which the averages are computed.
 *
 * @param[in] samples Samples of the averaging.
 *
 * @param[in] void_fraction_field Analytical void fraction.
 *
 * @param[in] velocity_field Analytical velocity and pressure.
 *
 * @return Time averages at @p p.
 */
template <int dim>
ReferenceAverages<dim>
compute_reference_averages(const Point<dim>              &p,
                           const std::vector<TimeSample> &samples,
                           Function<dim>                 &void_fraction_field,
                           Function<dim>                 &velocity_field)
{
  const unsigned int                   n_samples = samples.size();
  std::vector<double>                  void_fraction(n_samples);
  std::vector<std::array<double, dim>> velocity(n_samples);
  double                               total_time = 0.;

  for (unsigned int k = 0; k < n_samples; ++k)
    {
      void_fraction_field.set_time(samples[k].time);
      velocity_field.set_time(samples[k].time);
      void_fraction[k] = void_fraction_field.value(p);
      for (int d = 0; d < dim; ++d)
        velocity[k][d] = velocity_field.value(p, d);
      total_time += samples[k].time_step;
    }

  ReferenceAverages<dim> reference{};
  for (unsigned int k = 0; k < n_samples; ++k)
    {
      const double weight = samples[k].time_step / total_time;
      reference.void_fraction += weight * void_fraction[k];
      for (int d = 0; d < dim; ++d)
        {
          reference.velocity[d] += weight * velocity[k][d];
          reference.void_fraction_velocity[d] +=
            weight * void_fraction[k] * velocity[k][d];
        }
    }

  for (unsigned int k = 0; k < n_samples; ++k)
    {
      const double weight = samples[k].time_step / total_time;
      const double void_fraction_fluctuation =
        void_fraction[k] - reference.void_fraction;
      reference.variance +=
        weight * void_fraction_fluctuation * void_fraction_fluctuation;
      for (int d = 0; d < dim; ++d)
        reference.covariance[d] += weight * void_fraction_fluctuation *
                                   (velocity[k][d] - reference.velocity[d]);
    }

  return reference;
}

/**
 * @brief Maximal error of one averaged quantity over the locally owned
 * degrees of freedom.
 */
struct QuantityError
{
  /**
   * @brief Constructor.
   *
   * @param[in] name Name of the averaged quantity, printed with its error.
   */
  explicit QuantityError(const std::string &name)
    : name(name)
  {}

  std::string name;
  double      max_error     = 0.;
  double      max_reference = 0.;

  /**
   * @brief Account for one degree of freedom.
   *
   * @param[in] computed Computed value.
   *
   * @param[in] reference Reference value.
   */
  void
  add(const double computed, const double reference)
  {
    max_error     = std::max(max_error, std::abs(computed - reference));
    max_reference = std::max(max_reference, std::abs(reference));
  }

  /**
   * @brief Print the maximal relative error over all the processes, or the
   * absolute error if the reference vanishes everywhere.
   *
   * @param[in] mpi_communicator Communicator of the processes.
   */
  void
  print(const MPI_Comm &mpi_communicator) const
  {
    const double global_max_error =
      Utilities::MPI::max(max_error, mpi_communicator);
    const double global_max_reference =
      Utilities::MPI::max(max_reference, mpi_communicator);
    const double      relative_error = (global_max_reference > 0.) ?
                                         global_max_error / global_max_reference :
                                         global_max_error;
    const std::string padding(std::max(name_column_width, name.size() + 1) -
                                name.size(),
                              ' ');
    deallog << "  " << name << padding << "max relative error: "
            << ((relative_error < error_tolerance) ? 0. : relative_error)
            << std::endl;
  }
};

/**
 * @brief Triangulation, fluid and void fraction DoFHandlers, solution vectors
 * and AverageVelocitiesWithVoidFraction object of one test configuration.
 *
 * @tparam dim Dimension of the problem.
 *
 * @tparam VectorType Vector type of the fluid solution.
 */
template <int dim, typename VectorType>
class AveragingProblem
{
public:
  /**
   * @brief Constructor. Builds the unit hypercube, refined @p n_refinements
   * times. The degrees of freedom are distributed by setup_dofs().
   *
   * @param[in] fluid_fe Finite element of the velocity and pressure.
   *
   * @param[in] void_fraction_degree Degree of the FE_Q void fraction.
   *
   * @param[in] n_refinements Number of global refinements of the mesh.
   *
   * @param[in] is_void_fraction_uniform_in_space If true, the void fraction
   * only depends on time.
   */
  AveragingProblem(const FiniteElement<dim> &fluid_fe,
                   const unsigned int        void_fraction_degree,
                   const unsigned int        n_refinements,
                   const bool                is_void_fraction_uniform_in_space)
    : mpi_communicator(MPI_COMM_WORLD)
    , triangulation(mpi_communicator)
    , fluid_fe(fluid_fe.clone())
    , void_fraction_fe(void_fraction_degree)
    , mapping(1)
    , dof_handler(triangulation)
    , void_fraction_dof_handler(triangulation)
    , void_fraction_field(is_void_fraction_uniform_in_space)
    , averages(dof_handler, void_fraction_dof_handler, void_fraction)
  {
    GridGenerator::hyper_cube(triangulation, 0., 1.);
    triangulation.refine_global(n_refinements);

    post_processing.calculate_average_velocities        = true;
    post_processing.initial_time_for_average_velocities = 0.;
  }

  /**
   * @brief Distribute and renumber the degrees of freedom and initialize all
   * the vectors, including those of the averaging object.
   *
   * @param[in] renumber_with_cuthill_mckee If true, the fluid degrees of
   * freedom are renumbered with the Cuthill-McKee algorithm.
   */
  void
  setup_dofs(const bool renumber_with_cuthill_mckee)
  {
    dof_handler.distribute_dofs(*fluid_fe);
    if (renumber_with_cuthill_mckee)
      DoFRenumbering::Cuthill_McKee(dof_handler);
    void_fraction_dof_handler.distribute_dofs(void_fraction_fe);

    locally_owned_dofs = dof_handler.locally_owned_dofs();
    const IndexSet locally_relevant_dofs =
      DoFTools::extract_locally_relevant_dofs(dof_handler);
    reinit_interpolation_target(solution,
                                locally_owned_dofs,
                                locally_relevant_dofs,
                                mpi_communicator);

    const IndexSet &void_fraction_locally_owned_dofs =
      void_fraction_dof_handler.locally_owned_dofs();
    const IndexSet void_fraction_locally_relevant_dofs =
      DoFTools::extract_locally_relevant_dofs(void_fraction_dof_handler);
    reinit_interpolation_target(void_fraction_locally_owned,
                                void_fraction_locally_owned_dofs,
                                void_fraction_locally_relevant_dofs,
                                mpi_communicator);
    void_fraction.reinit(void_fraction_locally_owned_dofs,
                         void_fraction_locally_relevant_dofs,
                         mpi_communicator);

    averages.initialize_vectors(locally_owned_dofs,
                                locally_relevant_dofs,
                                mpi_communicator);
  }

  /**
   * @brief Interpolate the analytical fields at the time of @p sample and
   * accumulate them in the averages.
   *
   * @param[in] sample Time and time step of the sample.
   */
  void
  advance(const TimeSample &sample)
  {
    velocity_field.set_time(sample.time);
    void_fraction_field.set_time(sample.time);
    // The previous call left the deal.II vector ghosted, hence read-only:
    // compress() in VectorTools::interpolate() would fail on it.
    if constexpr (is_dealii_vector<VectorType>)
      solution.zero_out_ghost_values();
    VectorTools::interpolate(mapping, dof_handler, velocity_field, solution);
    if constexpr (is_dealii_vector<VectorType>)
      solution.update_ghost_values();
    VectorTools::interpolate(mapping,
                             void_fraction_dof_handler,
                             void_fraction_field,
                             void_fraction_locally_owned);
    set_void_fraction_from_locally_owned();

    averages.calculate_average_velocities(solution,
                                          post_processing,
                                          sample.time,
                                          sample.time_step);
  }

  /**
   * @brief Copy the locally owned void fraction into the ghosted void
   * fraction read by the averaging object and update its ghost values.
   */
  void
  set_void_fraction_from_locally_owned()
  {
    void_fraction = void_fraction_locally_owned;
    void_fraction.update_ghost_values();
  }

  /**
   * @brief Compare the averages at every locally owned degree of freedom with
   * the reference computed at its support point, and print the maximal
   * relative error of every averaged quantity.
   *
   * @param[in] samples Samples accumulated in the averages.
   *
   * @param[in] label Description of the configuration.
   */
  void
  check(const std::vector<TimeSample> &samples, const std::string &label)
  {
    const VectorType &average_void_fraction_velocities =
      averages.get_average_void_fraction_velocities();
    const VectorType &covariances =
      averages.get_void_fraction_velocity_covariances();

    // The velocity slots first, then the pressure slot, for both vectors
    const std::vector<std::string> component_names =
      (dim == 2) ? std::vector<std::string>{"u", "v"} :
                   std::vector<std::string>{"u", "v", "w"};
    std::vector<QuantityError> errors;
    errors.reserve(2 * (dim + 1));
    for (int d = 0; d < dim; ++d)
      errors.emplace_back("<eps " + component_names[d] + ">");
    errors.emplace_back("<eps>");
    for (int d = 0; d < dim; ++d)
      errors.emplace_back("<eps'" + component_names[d] + "'>");
    errors.emplace_back("<eps'eps'>");
    const unsigned int covariance_index = dim + 1;

    // The degrees of freedom shared by several cells are compared more than
    // once, with the same result.
    FEValues<dim>                        fe_values(mapping,
                            *fluid_fe,
                            Quadrature<dim>(
                              fluid_fe->get_unit_support_points()),
                            update_quadrature_points);
    std::vector<types::global_dof_index> dof_indices(
      fluid_fe->n_dofs_per_cell());

    for (const auto &cell : dof_handler.active_cell_iterators())
      {
        if (!cell->is_locally_owned())
          continue;

        fe_values.reinit(cell);
        cell->get_dof_indices(dof_indices);

        for (unsigned int i = 0; i < fluid_fe->n_dofs_per_cell(); ++i)
          {
            const types::global_dof_index dof = dof_indices[i];
            if (!locally_owned_dofs.is_element(dof))
              continue;

            const unsigned int component =
              fluid_fe->system_to_component_index(i).first;
            const ReferenceAverages<dim> reference =
              compute_reference_averages(fe_values.quadrature_point(i),
                                         samples,
                                         void_fraction_field,
                                         velocity_field);

            if (std::cmp_less(component, dim))
              {
                errors[component].add(
                  average_void_fraction_velocities(dof),
                  reference.void_fraction_velocity[component]);
                errors[covariance_index + component].add(
                  covariances(dof), reference.covariance[component]);
              }
            else
              {
                errors[dim].add(average_void_fraction_velocities(dof),
                                reference.void_fraction);
                errors[covariance_index + dim].add(covariances(dof),
                                                   reference.variance);
              }
          }
      }

    deallog << label << std::endl;
    for (const QuantityError &error : errors)
      error.print(mpi_communicator);
    deallog << std::endl;
  }

  /// Communicator of the processes.
  const MPI_Comm mpi_communicator;

  /// Distributed triangulation of the unit hypercube.
  parallel::distributed::Triangulation<dim> triangulation;

  /// Finite element of the velocity and pressure.
  const std::unique_ptr<FiniteElement<dim>> fluid_fe;

  /// Finite element of the void fraction.
  const FE_Q<dim> void_fraction_fe;

  /// Mapping used for the interpolation and the support points.
  const MappingQ<dim> mapping;

  /// DoFHandler of the velocity and pressure.
  DoFHandler<dim> dof_handler;

  /// DoFHandler of the void fraction.
  DoFHandler<dim> void_fraction_dof_handler;

  /// Locally owned degrees of freedom of the fluid.
  IndexSet locally_owned_dofs;

  /// Velocity and pressure, with ghost entries only for a deal.II vector.
  VectorType solution;

  /// Void fraction, target of the interpolation, with ghost entries only for
  /// a deal.II vector.
  GlobalVectorType void_fraction_locally_owned;

  /// Void fraction with ghost values, read by the averaging object.
  GlobalVectorType void_fraction;

  /// Analytical void fraction.
  VoidFractionField<dim> void_fraction_field;

  /// Analytical velocity and pressure.
  VelocityPressureField<dim> velocity_field;

  /// Post-processing parameters that enable the averaging from t = 0.
  Parameters::PostProcessing<dim> post_processing;

  /// Time averages under test.
  AverageVelocitiesWithVoidFraction<dim, VectorType, IndexSet> averages;
};

#endif
