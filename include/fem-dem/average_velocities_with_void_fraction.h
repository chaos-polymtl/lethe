// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_average_velocities_with_void_fraction_h
#define lethe_average_velocities_with_void_fraction_h

#include <core/output_struct.h>
#include <core/parameters.h>
#include <core/vector.h>

#include <solvers/postprocessing_velocities.h>

#include <deal.II/dofs/dof_handler.h>

#include <deal.II/numerics/solution_transfer.h>

#include <string>
#include <vector>

/**
 * @brief Calculates, on top of the time-averaged fields of AverageVelocities,
 * the time averages weighted by the void fraction \f$\varepsilon\f$ of the
 * volume-averaged Navier-Stokes (VANS) equations: the average void fraction
 * \f$\langle \varepsilon \rangle\f$, the average of the product of the void
 * fraction and the velocity \f$\langle \varepsilon \mathbf{u} \rangle\f$,
 * the covariance of the void fraction and the velocity \f$\langle
 * \varepsilon' \mathbf{u}' \rangle\f$ and the variance of the void fraction
 * \f$\langle \varepsilon' \varepsilon' \rangle\f$.
 *
 * The void fraction, which is defined on its own DoFHandler, is interpolated at
 * the velocity support points of the fluid DoFHandler at every time step. All
 * the fields are then computed at these support points and stored in vectors
 * with the layout of the fluid solution, like the Reynolds stresses, so that
 * they are checkpointed and transferred during mesh adaptation with the other
 * averaged fields of the fluid:
 * - \f$(\langle \varepsilon u \rangle, \langle \varepsilon v \rangle,
 *   \langle \varepsilon w \rangle, \langle \varepsilon \rangle)\f$ in the
 *   velocity and pressure slots of the average void fraction velocities;
 * - \f$(\langle \varepsilon' u' \rangle, \langle \varepsilon' v' \rangle,
 *   \langle \varepsilon' w' \rangle, \langle \varepsilon' \varepsilon'
 *   \rangle)\f$ in the velocity and pressure slots of the void fraction
 *   velocity covariances.
 *
 * As for the turbulent kinetic energy, the scalar fields of the pressure slot
 * are only stored at the pressure degrees of freedom that share their support
 * point with a velocity support point.
 *
 * The covariances are accumulated with the weighted Welford update, using the
 * time step \f$\Delta t_n\f$ as weight:
 * \f[
 * \langle \varepsilon' u' \rangle_n = \frac{1}{T_n} \sum_{k=1}^{n} \Delta t_k
 * (\varepsilon_k - \langle \varepsilon \rangle_{k-1})
 * (u_k - \langle u \rangle_k),
 * \f]
 * where \f$\langle \cdot \rangle_k\f$ is the average that includes the sample
 * \f$k\f$ and \f$T_n\f$ is the total time over which the averaging is carried
 * out. This is exactly the time-weighted covariance of the samples, also with a
 * variable time step, so that \f$\langle \varepsilon u \rangle = \langle
 * \varepsilon \rangle \langle u \rangle + \langle \varepsilon' u' \rangle\f$.
 * Since the update only multiplies fluctuations, it also avoids computing the
 * covariance as \f$\langle \varepsilon u \rangle - \langle \varepsilon \rangle
 * \langle u \rangle\f$, a difference of two close values which is more
 * sensitive to floating-point arithmetic.
 *
 * @tparam dim An integer that denotes the dimension of the space in which
 * the flow is solved.
 *
 * @tparam VectorType The vector type of the fluid solution (Trilinos or deal.II
 * vectors).
 *
 * @tparam DofsType The type of storage of indices which differs according to
 * vector.
 */
template <int dim, typename VectorType, typename DofsType>
class AverageVelocitiesWithVoidFraction
  : public AverageVelocities<dim, VectorType, DofsType>
{
public:
  /**
   * @brief Constructor.
   *
   * @param[in] dof_handler DoFHandler of the velocity and pressure fields. It
   * must outlive the object.
   *
   * @param[in] void_fraction_dof_handler DoFHandler of the void fraction, on
   * the same triangulation as @p dof_handler. It must outlive the object.
   *
   * @param[in] void_fraction Void fraction with ghost values, which is read at
   * every call to calculate_average_velocities(). It must outlive the object.
   */
  AverageVelocitiesWithVoidFraction(
    DoFHandler<dim>        &dof_handler,
    const DoFHandler<dim>  &void_fraction_dof_handler,
    const GlobalVectorType &void_fraction);

  /**
   * @brief Calculate the time-averaged velocities, pressure and Reynolds
   * stresses of AverageVelocities, then the time averages weighted by the void
   * fraction, using the current void fraction.
   *
   * @param[in] local_evaluation_point The solution vector with no ghost cells.
   *
   * @param[in] post_processing The postprocessing parameters that define the
   * initial time of the averaging.
   *
   * @param[in] current_time The current time in the simulation.
   *
   * @param[in] time_step The current time step.
   */
  void
  calculate_average_velocities(
    const VectorType                      &local_evaluation_point,
    const Parameters::PostProcessing<dim> &post_processing,
    const double                          &current_time,
    const double                          &time_step) override;

  /**
   * @brief Reevaluate all the time-averaged fields from the accumulated sums.
   */
  void
  update_average_velocities() override;

  /**
   * @brief Initialize the vectors of AverageVelocities and those of the time
   * averages weighted by the void fraction. This must be called after the
   * degrees of freedom of the fluid DoFHandler have been distributed and
   * renumbered.
   *
   * @param[in] locally_owned_dofs The owned dofs.
   *
   * @param[in] locally_relevant_dofs The locally relevant dofs.
   *
   * @param[in] mpi_communicator The communicator information.
   */
  void
  initialize_vectors(const DofsType &locally_owned_dofs,
                     const DofsType &locally_relevant_dofs,
                     const MPI_Comm &mpi_communicator) override;

  /**
   * @brief Prepare all the accumulated sums for dynamic mesh adaptation.
   */
  void
  prepare_for_mesh_adaptation() override;

  /**
   * @brief Reestablish all the accumulated sums and the time-averaged fields
   * after dynamic mesh adaptation.
   */
  void
  post_mesh_adaptation() override;

  /**
   * @brief Save checkpoints to continue the averaging after a restart. The
   * sums of the time averages weighted by the void fraction are appended after
   * those of AverageVelocities.
   *
   * @param[in] prefix Name for checkpointing files.
   *
   * @return Vectors of the accumulated sums to serialize.
   */
  std::vector<const VectorType *>
  save(const std::string &prefix) override;

  /**
   * @brief Read checkpoints to continue the averaging after a restart.
   *
   * @param[in] prefix Name for checkpoint files.
   *
   * @return Vectors of the accumulated sums to deserialize, in the order in
   * which save() returns them.
   */
  std::vector<VectorType *>
  read(const std::string &prefix) override;

  /**
   * @brief Copy the deserialized sums into the other vectors of the sums and
   * reevaluate all the time-averaged fields. See
   * AverageVelocities::sanitize_after_restart().
   *
   * @param[in] current_time The time at which the simulation is restarted.
   */
  void
  sanitize_after_restart(const double current_time) override;

  /**
   * @brief Reinitialize all the accumulated sums and time-averaged fields to
   * 0, so that the averaging starts again. See
   * AverageVelocities::zero_average_after_restart().
   */
  void
  zero_average_after_restart() override;

  /**
   * @brief Give the time averages of the void fraction times the velocity,
   * and the time-averaged void fraction, with ghost values.
   *
   * @return Vector with \f$(\langle \varepsilon u \rangle, \langle \varepsilon
   * v \rangle, \langle \varepsilon w \rangle, \langle \varepsilon
   * \rangle)\f$.
   */
  const VectorType &
  get_average_void_fraction_velocities();

  /**
   * @brief Give the time-averaged covariances of the void fraction and the
   * velocity, and the variance of the void fraction, with ghost values.
   *
   * @return Vector with \f$(\langle \varepsilon' u' \rangle, \langle
   * \varepsilon' v' \rangle, \langle \varepsilon' w' \rangle, \langle
   * \varepsilon' \varepsilon' \rangle)\f$.
   */
  const VectorType &
  get_void_fraction_velocity_covariances();

  /**
   * @brief Add the time-averaged fields of AverageVelocities and the time
   * averages weighted by the void fraction to the fields written in the output
   * files.
   *
   * @param[in,out] output_structs Fields written in the output files.
   */
  void
  add_output_structs(
    std::vector<OutputStruct<dim, VectorType>> &output_structs) override;

private:
  /**
   * @brief Field averaged in time from samples accumulated at every time
   * step, with the vectors and the solution transfer needed to checkpoint it
   * and to transfer it during mesh adaptation.
   */
  struct TimeAveragedField
  {
    /**
     * @brief Constructor.
     *
     * @param[in] dof_handler DoFHandler of the velocity and pressure fields.
     */
    TimeAveragedField(const DoFHandler<dim> &dof_handler);

    /**
     * @brief Initialize all the vectors with the layout of the fluid solution.
     *
     * @param[in] locally_owned_dofs The owned dofs.
     *
     * @param[in] locally_relevant_dofs The locally relevant dofs.
     *
     * @param[in] mpi_communicator The communicator information.
     */
    void
    reinit(const DofsType &locally_owned_dofs,
           const DofsType &locally_relevant_dofs,
           const MPI_Comm &mpi_communicator);

    /**
     * @brief Add the sample of the current time step to the sum and update the
     * average.
     *
     * @param[in] total_time_for_average Total time over which the averaging
     * has been carried out, the current time step included.
     */
    void
    accumulate_sample(const double total_time_for_average);

    /**
     * @brief Reevaluate the average from the sum.
     *
     * @param[in] total_time_for_average Total time over which the averaging
     * has been carried out.
     */
    void
    update_average(const double total_time_for_average);

    /**
     * @brief Prepare the sum for mesh adaptation.
     */
    void
    prepare_for_mesh_adaptation();

    /**
     * @brief Reestablish the sum after mesh adaptation.
     */
    void
    post_mesh_adaptation();

    /**
     * @brief Copy sum_sample_dt into sum_sample_dt_with_ghost_cells, which is
     * the one written in checkpoints.
     *
     * @return sum_sample_dt_with_ghost_cells.
     */
    const VectorType &
    get_sum_for_checkpoint();

    /**
     * @brief Give the vector into which the sum is read from a checkpoint.
     * SolutionTransfer::deserialize() writes into it, so it is
     * sum_sample_dt_with_ghost_cells for deal.II vectors and sum_sample_dt for
     * Trilinos vectors, a Trilinos vector with ghost entries being read-only.
     *
     * @return The vector into which the sum is deserialized.
     */
    VectorType &
    get_sum_for_deserialization();

    /**
     * @brief Copy the vector given by get_sum_for_deserialization() into the
     * other one, so that sum_sample_dt and sum_sample_dt_with_ghost_cells
     * match, and update the ghost values of sum_sample_dt_with_ghost_cells.
     */
    void
    restore_sum_after_restart();

    /**
     * @brief Reinitialize the sum and the average to 0.
     */
    void
    zero();

    /**
     * @brief Give the average with ghost values.
     *
     * @return The ghosted average.
     */
    const VectorType &
    get_average_with_ghost_values();

    /**
     * @brief Sample of the current time step, multiplied by the time step.
     */
    VectorType sample_dt;

    /**
     * @brief Sum of the samples multiplied by the time step.
     */
    VectorType sum_sample_dt;

    /**
     * @brief Average of the samples over the averaging time.
     */
    VectorType average;

    /**
     * @brief Ghosted copy of sum_sample_dt, written in checkpoints, and output
     * of the solution transfer for deal.II vectors.
     */
    VectorType sum_sample_dt_with_ghost_cells;

    /**
     * @brief Ghosted vector returned by get_average_with_ghost_values(). As in
     * AverageVelocities, it also holds a ghosted copy of sum_sample_dt while
     * the mesh is adapted, since it is not used for anything else then.
     */
    VectorType ghosted_copy;

    /**
     * @brief Object used to transfer the sum during mesh adaptation.
     */
    SolutionTransfer<dim, VectorType> solution_transfer;
  };

  /**
   * @brief Interpolate the void fraction at the velocity degrees of freedom
   * of the fluid DoFHandler, from the void fraction DoFHandler. The void
   * fraction shape functions are evaluated at the velocity support points of
   * the reference cell, which supports a void fraction degree that differs
   * from the velocity degree.
   */
  void
  interpolate_void_fraction_at_support_points();

  /**
   * @brief Calculate the samples of the first-order averages of the current
   * time step, \f$\varepsilon \Delta t\f$ and \f$(\varepsilon \mathbf{u}
   * \Delta t, \varepsilon \Delta t)\f$.
   *
   * @param[in] local_evaluation_point The solution vector with no ghost cells.
   */
  void
  calculate_void_fraction_samples(const VectorType &local_evaluation_point);

  /**
   * @brief Calculate the samples of the covariances of the current time step
   * with the weighted Welford update, \f$\Delta t (\varepsilon - \langle
   * \varepsilon \rangle_{n-1})(\mathbf{u} - \langle \mathbf{u} \rangle_n)\f$
   * and \f$\Delta t (\varepsilon - \langle \varepsilon \rangle_{n-1})
   * (\varepsilon - \langle \varepsilon \rangle_n)\f$. It requires the averages
   * of the velocity and of the void fraction that include the current time
   * step.
   *
   * @param[in] local_evaluation_point The solution vector with no ghost cells.
   */
  void
  calculate_void_fraction_fluctuation_samples(
    const VectorType &local_evaluation_point);

  /**
   * @brief DoFHandler of the void fraction.
   */
  const DoFHandler<dim> &void_fraction_dof_handler;

  /**
   * @brief Void fraction with ghost values, on the void fraction DoFHandler.
   */
  const GlobalVectorType &void_fraction;

  /**
   * @brief Void fraction of the current time step, interpolated at the
   * velocity degrees of freedom of the fluid DoFHandler.
   */
  VectorType void_fraction_at_support_points;

  /**
   * @brief Average void fraction of the previous time step,
   * \f$\langle \varepsilon \rangle_{n-1}\f$, at the velocity degrees of
   * freedom.
   */
  VectorType previous_average_void_fraction;

  /**
   * @brief Average void fraction \f$\langle \varepsilon \rangle\f$, at the
   * velocity degrees of freedom. It is kept on its own, since the
   * covariances need it at every velocity support point, including those
   * without a pressure degree of freedom.
   */
  TimeAveragedField average_void_fraction;

  /**
   * @brief \f$(\langle \varepsilon u \rangle, \langle \varepsilon v \rangle,
   * \langle \varepsilon w \rangle, \langle \varepsilon \rangle)\f$.
   */
  TimeAveragedField average_void_fraction_velocities;

  /**
   * @brief \f$(\langle \varepsilon' u' \rangle, \langle \varepsilon' v'
   * \rangle, \langle \varepsilon' w' \rangle, \langle \varepsilon'
   * \varepsilon' \rangle)\f$.
   */
  TimeAveragedField void_fraction_velocity_covariances;
};

#endif
