// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief This code tests that the time-averaged velocities and Reynolds
 * stresses of AverageVelocities are restored by a restart, with the vector
 * types of the matrix-based and matrix-free solvers, on any number of
 * processes.
 *
 * For every vector type, the test:
 *   1. accumulates the averages over a few time steps and writes a checkpoint,
 *      through save() and the serialization of the vectors it returns, as the
 *      solvers do;
 *   2. restarts on a new triangulation, DoFHandler and averaging object,
 *      through read(), the deserialization of the vectors it returns and
 *      sanitize_after_restart(), and compares the restored averages with those
 *      of the averaging that wrote the checkpoint;
 *   3. carries out two more time steps with both averagings and compares them
 *      again.
 *
 * The averages are compared at every locally owned degree of freedom. The two
 * DoFHandlers are numbered differently (Cuthill-McKee before the checkpoint,
 * no renumbering after the restart), so the degrees of freedom are matched
 * through the cells, which are identical since the triangulation is restored
 * from the checkpoint.
 *
 * This reproduces a bug of the restart of the matrix-based solvers on more than
 * one process: read() returned the sums with ghost entries, into which
 * SolutionTransfer::deserialize() writes, but a Trilinos vector with ghost
 * entries is read-only, so a debug build aborted during the deserialization.
 */

// Deal.II includes
#include <deal.II/base/function.h>
#include <deal.II/base/index_set.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/point.h>
#include <deal.II/base/types.h>
#include <deal.II/base/utilities.h>

#include <deal.II/distributed/tria.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_renumbering.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/mapping_q.h>

#include <deal.II/grid/grid_generator.h>

#include <deal.II/lac/la_parallel_vector.h>

#include <deal.II/numerics/solution_transfer.h>
#include <deal.II/numerics/vector_tools_interpolate.h>

// Lethe
#include <core/parameters.h>
#include <core/vector.h>

#include <solvers/postprocessing_velocities.h>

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

/// Relative differences below this tolerance are printed as zero.
constexpr double difference_tolerance = 1e-12;

/// Number of averaged fields compared: the average velocities and pressure,
/// the Reynolds normal stresses and the Reynolds shear stresses.
constexpr unsigned int n_averaged_fields = 3;

/// Width of the column of the names of the averaged fields.
constexpr std::size_t name_column_width = 34;

/// True if @p VectorType is the deal.II distributed vector.
template <typename VectorType>
constexpr bool is_dealii_vector =
  std::is_same_v<VectorType, LinearAlgebra::distributed::Vector<double>>;

/**
 * @brief Velocity and pressure fields that are affine in space with
 * time-dependent coefficients. The components differ from each other and from
 * one point to another, so the averaged fields and the Reynolds stresses vary
 * from one degree of freedom to another.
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
 * @brief Triangulation, DoFHandler, solution vector and AverageVelocities
 * object of one averaging.
 *
 * @tparam dim Dimension of the problem.
 *
 * @tparam VectorType Vector type of the solution.
 */
template <int dim, typename VectorType>
class AveragingProblem
{
public:
  /**
   * @brief Constructor. Builds the unit hypercube, refined @p n_refinements
   * times. The degrees of freedom are distributed by setup_dofs().
   *
   * @param[in] fe Finite element of the velocity and pressure.
   *
   * @param[in] n_refinements Number of global refinements of the mesh.
   */
  AveragingProblem(const FiniteElement<dim> &fe,
                   const unsigned int        n_refinements)
    : mpi_communicator(MPI_COMM_WORLD)
    , triangulation(mpi_communicator)
    , fe(fe.clone())
    , mapping(1)
    , dof_handler(triangulation)
    , average_velocities(dof_handler)
  {
    GridGenerator::hyper_cube(triangulation, 0., 1.);
    triangulation.refine_global(n_refinements);

    post_processing.calculate_average_velocities        = true;
    post_processing.initial_time_for_average_velocities = 0.;
  }

  /**
   * @brief Distribute and renumber the degrees of freedom and initialize the
   * solution and the vectors of the averaging object.
   *
   * @param[in] renumber_with_cuthill_mckee If true, the degrees of freedom are
   * renumbered with the Cuthill-McKee algorithm.
   */
  void
  setup_dofs(const bool renumber_with_cuthill_mckee)
  {
    dof_handler.distribute_dofs(*fe);
    if (renumber_with_cuthill_mckee)
      DoFRenumbering::Cuthill_McKee(dof_handler);

    locally_owned_dofs = dof_handler.locally_owned_dofs();
    const IndexSet locally_relevant_dofs =
      DoFTools::extract_locally_relevant_dofs(dof_handler);

    // VectorTools::interpolate() adds to every degree of freedom of the locally
    // owned cells, so a deal.II vector must hold the locally relevant degrees
    // of freedom as ghost entries, whereas a Trilinos vector with ghost entries
    // is read-only.
    if constexpr (is_dealii_vector<VectorType>)
      solution.reinit(locally_owned_dofs,
                      locally_relevant_dofs,
                      mpi_communicator);
    else
      solution.reinit(locally_owned_dofs, mpi_communicator);

    average_velocities.initialize_vectors(locally_owned_dofs,
                                          locally_relevant_dofs,
                                          mpi_communicator);
  }

  /**
   * @brief Interpolate the analytical fields at @p time and accumulate them in
   * the averages.
   *
   * @param[in] time Time at the end of the time step.
   *
   * @param[in] time_step Time step.
   */
  void
  advance(const double time, const double time_step)
  {
    velocity_field.set_time(time);
    // The previous call left the deal.II vector ghosted, hence read-only:
    // compress() in VectorTools::interpolate() would fail on it.
    if constexpr (is_dealii_vector<VectorType>)
      solution.zero_out_ghost_values();
    VectorTools::interpolate(mapping, dof_handler, velocity_field, solution);
    if constexpr (is_dealii_vector<VectorType>)
      solution.update_ghost_values();

    average_velocities.calculate_average_velocities(solution,
                                                    post_processing,
                                                    time,
                                                    time_step);
  }

  /**
   * @brief Write the averages and the triangulation in a checkpoint, as the
   * solvers do.
   *
   * @param[in] prefix Prefix of the checkpoint files.
   */
  void
  write_checkpoint(const std::string &prefix)
  {
    const std::vector<const VectorType *> sum_vectors =
      average_velocities.save(prefix);
    SolutionTransfer<dim, VectorType> solution_transfer(dof_handler);
    solution_transfer.prepare_for_serialization(sum_vectors);
    triangulation.save(prefix + ".triangulation");
  }

  /**
   * @brief Read the triangulation and the averages from a checkpoint, as the
   * solvers do. The triangulation must still be the coarse mesh.
   *
   * @param[in] prefix Prefix of the checkpoint files.
   *
   * @param[in] time Time at which the checkpoint was written.
   */
  void
  read_checkpoint(const std::string &prefix, const double time)
  {
    triangulation.load(prefix + ".triangulation");
    setup_dofs(false);

    std::vector<VectorType *> sum_vectors = average_velocities.read(prefix);
    SolutionTransfer<dim, VectorType> solution_transfer(dof_handler);
    solution_transfer.deserialize(sum_vectors);
    average_velocities.sanitize_after_restart(time);
  }

  /**
   * @brief Give the averaged fields with ghost values, in the order of
   * n_averaged_fields.
   *
   * @return Pointers to the averaged fields.
   */
  std::array<const VectorType *, n_averaged_fields>
  get_averaged_fields()
  {
    return {{average_velocities.get_average_velocities().get(),
             &average_velocities.get_reynolds_normal_stresses(),
             &average_velocities.get_reynolds_shear_stresses()}};
  }

  /// Communicator of the processes.
  const MPI_Comm mpi_communicator;

  /// Distributed triangulation of the unit hypercube.
  parallel::distributed::Triangulation<dim> triangulation;

  /// Finite element of the velocity and pressure.
  const std::unique_ptr<FiniteElement<dim>> fe;

  /// Mapping used for the interpolation.
  const MappingQ<dim> mapping;

  /// DoFHandler of the velocity and pressure.
  DoFHandler<dim> dof_handler;

  /// Locally owned degrees of freedom.
  IndexSet locally_owned_dofs;

  /// Velocity and pressure.
  VectorType solution;

  /// Analytical velocity and pressure.
  VelocityPressureField<dim> velocity_field;

  /// Post-processing parameters that enable the averaging from t = 0.
  Parameters::PostProcessing<dim> post_processing;

  /// Time averages under test.
  AverageVelocities<dim, VectorType, IndexSet> average_velocities;
};

/**
 * @brief Compare the averaged fields of @p restarted with those of
 * @p uninterrupted at every locally owned degree of freedom, and print the
 * maximal relative difference of every field.
 *
 * @param[in] restarted Averaging restarted from the checkpoint.
 *
 * @param[in] uninterrupted Averaging that wrote the checkpoint.
 *
 * @param[in] label Description of the configuration.
 */
template <int dim, typename VectorType>
void
compare(AveragingProblem<dim, VectorType> &restarted,
        AveragingProblem<dim, VectorType> &uninterrupted,
        const std::string                 &label)
{
  const std::array<std::string, n_averaged_fields> names = {
    {"average velocities and pressure",
     "Reynolds normal stresses",
     "Reynolds shear stresses"}};
  const std::array<const VectorType *, n_averaged_fields> restarted_fields =
    restarted.get_averaged_fields();
  const std::array<const VectorType *, n_averaged_fields> uninterrupted_fields =
    uninterrupted.get_averaged_fields();

  std::array<double, n_averaged_fields> max_difference{};
  std::array<double, n_averaged_fields> max_value{};

  const unsigned int n_dofs_per_cell = restarted.fe->n_dofs_per_cell();
  std::vector<types::global_dof_index> restarted_dof_indices(n_dofs_per_cell);
  std::vector<types::global_dof_index> uninterrupted_dof_indices(
    n_dofs_per_cell);

  // Both triangulations are the one of the checkpoint, so their active cells
  // are traversed in the same order.
  auto uninterrupted_cell = uninterrupted.dof_handler.begin_active();
  for (const auto &restarted_cell :
       restarted.dof_handler.active_cell_iterators())
    {
      Assert(restarted_cell->id() == uninterrupted_cell->id(),
             ExcInternalError());

      if (restarted_cell->is_locally_owned())
        {
          restarted_cell->get_dof_indices(restarted_dof_indices);
          uninterrupted_cell->get_dof_indices(uninterrupted_dof_indices);

          for (unsigned int i = 0; i < n_dofs_per_cell; ++i)
            {
              if (!restarted.locally_owned_dofs.is_element(
                    restarted_dof_indices[i]))
                continue;
              Assert(uninterrupted.locally_owned_dofs.is_element(
                       uninterrupted_dof_indices[i]),
                     ExcInternalError());

              for (unsigned int f = 0; f < n_averaged_fields; ++f)
                {
                  const double reference =
                    (*uninterrupted_fields[f])(uninterrupted_dof_indices[i]);
                  const double restored =
                    (*restarted_fields[f])(restarted_dof_indices[i]);
                  max_difference[f] =
                    std::max(max_difference[f], std::abs(restored - reference));
                  max_value[f] = std::max(max_value[f], std::abs(reference));
                }
            }
        }
      ++uninterrupted_cell;
    }

  deallog << label << std::endl;
  for (unsigned int f = 0; f < n_averaged_fields; ++f)
    {
      const double global_max_difference =
        Utilities::MPI::max(max_difference[f], restarted.mpi_communicator);
      const double global_max_value =
        Utilities::MPI::max(max_value[f], restarted.mpi_communicator);
      AssertThrow(global_max_value > 0.,
                  ExcMessage("The averaged field '" + names[f] +
                             "' vanishes, so the comparison is meaningless."));

      const double relative_difference =
        global_max_difference / global_max_value;
      const std::string padding(name_column_width - names[f].size(), ' ');
      deallog << "  " << names[f] << padding << "max relative difference: "
              << ((relative_difference < difference_tolerance) ?
                    0. :
                    relative_difference)
              << std::endl;
    }
  deallog << std::endl;
}

/**
 * @brief Carry out the three steps of the test for one vector type.
 *
 * @param[in] fe Finite element of the velocity and pressure.
 *
 * @param[in] n_refinements Number of global refinements of the mesh.
 *
 * @param[in] prefix Prefix of the checkpoint files.
 *
 * @param[in] label Description of the configuration.
 */
template <int dim, typename VectorType>
void
check(const FiniteElement<dim> &fe,
      const unsigned int        n_refinements,
      const std::string        &prefix,
      const std::string        &label)
{
  const std::vector<double> time_steps_before_checkpoint = {0.1,
                                                            0.05,
                                                            0.2,
                                                            0.1};
  const std::vector<double> time_steps_after_checkpoint  = {0.15, 0.1};

  // 1. Accumulate and write the checkpoint
  AveragingProblem<dim, VectorType> uninterrupted(fe, n_refinements);
  uninterrupted.setup_dofs(true);
  double time = 0.;
  for (const double time_step : time_steps_before_checkpoint)
    {
      time += time_step;
      uninterrupted.advance(time, time_step);
    }
  uninterrupted.write_checkpoint(prefix);

  // 2. Restart and compare
  AveragingProblem<dim, VectorType> restarted(fe, 0);
  restarted.read_checkpoint(prefix, time);
  compare(restarted, uninterrupted, label + ", after the restart");

  // 3. Carry out two more time steps with both averagings and compare
  for (const double time_step : time_steps_after_checkpoint)
    {
      time += time_step;
      uninterrupted.advance(time, time_step);
      restarted.advance(time, time_step);
    }
  compare(restarted, uninterrupted, label + ", two time steps after restart");
}

int
main(int argc, char *argv[])
{
  try
    {
      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
      mpi_initlog();

      using LDVector = LinearAlgebra::distributed::Vector<double>;

      // Matrix-based solver: FESystem(fe_u, dim, fe_p, 1)
      check<3, GlobalVectorType>(FESystem<3>(FE_Q<3>(1), 3, FE_Q<3>(1), 1),
                                 2,
                                 "restart_global_vector",
                                 "3D Q1-Q1, global vector");
      // Matrix-free solver: FESystem(FE_Q(k), dim + 1)
      check<2, LDVector>(FESystem<2>(FE_Q<2>(2), 3),
                         3,
                         "restart_dealii_vector",
                         "2D Q2-Q2, deal.II vector");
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
