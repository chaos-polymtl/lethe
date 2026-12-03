// SPDX-FileCopyrightText: Copyright (c) 2020-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_postprocessing_velocities_h
#define lethe_postprocessing_velocities_h

#include <core/output_struct.h>
#include <core/parameters.h>

#include <deal.II/base/types.h>

#include <deal.II/dofs/dof_handler.h>

#include <deal.II/numerics/solution_transfer.h>

#include <array>
#include <memory>
#include <string>
#include <vector>

using namespace dealii;

/**
 * @brief Calculates the time-averaged velocities and pressure and the
 * independent components of the Reynolds stress tensor.
 *
 * The averages are \f$(\langle u \rangle, \langle v \rangle, \langle w \rangle,
 * \langle p \rangle)\f$ and the Reynolds stresses are \f$(\langle u'u' \rangle,
 * \langle v'v' \rangle, \langle w'w' \rangle, \langle u'v' \rangle, \langle
 * v'w' \rangle, \langle w'u' \rangle)\f$.
 *
 * The Reynolds stresses are computed at every velocity support point from the
 * degrees of freedom of the velocity components at that point. They are stored
 * in vectors with the layout of the solution: the normal stresses in the
 * velocity slots and the turbulent kinetic energy in the pressure slot of the
 * normal stress vector, and \f$\langle u'v' \rangle\f$, \f$\langle v'w'
 * \rangle\f$ and \f$\langle w'u' \rangle\f$ in the u, v and w slots of the
 * shear stress vector. The turbulent kinetic energy is only stored at the
 * pressure degrees of freedom that share their support point with a velocity
 * support point.
 *
 * @tparam dim An integer that denotes the dimension of the space in which
 * the flow is solved.
 *
 * @tparam VectorType The vector type used for the solvers (Trilinos (normal or block)
 * or deal.II vectors).
 *
 * @tparam DofsType The type of storage of indices which differs according to vector.
 *
 */
template <int dim, typename VectorType, typename DofsType>
class AverageVelocities
{
public:
  /**
   * @brief Constructor that initializes the solution transfer objects of the
   * velocity and the Reynolds stresses, and the averaging variables.
   *
   * @param[in] dof_handler Used to initialize the solution transfer objects
   * and to pair the degrees of freedom of the velocity components that share a
   * support point. It must outlive the object.
   *
   */
  AverageVelocities(DoFHandler<dim> &dof_handler);

  /**
   * @brief Destructor. It is virtual since the class can be derived to
   * average additional fields (e.g. AverageVelocitiesWithVoidFraction).
   */
  virtual ~AverageVelocities() = default;

  /**
   * @brief Calculate time-averaged velocities and pressure using vector with no ghost
   * cells.
   *
   * @param[in] local_evaluation_point The solution vector with no ghost cells.
   *
   * @param[in] post_processing The postprocessing parameters to definie initial
   * time of averaging.
   *
   * @param[in] current_time The current time in the simulation.
   *
   * @param[in] time_step The current time step.
   *
   */
  virtual void
  calculate_average_velocities(
    const VectorType                      &local_evaluation_point,
    const Parameters::PostProcessing<dim> &post_processing,
    const double                          &current_time,
    const double                          &time_step);

  /**
   * @brief Reevaluate the time-averaged fields from the accumulated sums and
   * the total time over which the averaging has been carried out. This is used
   * after a restart or a mesh adaptation, when the sums have been restored but
   * no new contribution has been accumulated.
   */
  virtual void
  update_average_velocities();

  /**
   * @brief Calculate the normal and shear time-averaged Reynolds stresses.
   *
   * The normal stresses are \f$(\langle u'u' \rangle, \langle v'v' \rangle,
   * \langle w'w' \rangle)\f$ and the shear stresses are \f$(\langle u'v'
   * \rangle, \langle v'w' \rangle, \langle w'u' \rangle)\f$.
   *
   * @param[in] local_evaluation_point The solution vector with no ghost cells.
   */
  void
  calculate_reynolds_stresses(const VectorType &local_evaluation_point);

  /**
   * @brief Give the average of solutions with ghost cells.
   *
   * @return Shared pointer to the vector of average solutions.
   *
   */
  std::shared_ptr<VectorType>
  get_average_velocities()
  {
    *get_av = average_velocities;
    return get_av;
  }

  /**
   * @brief Give the time-averaged Reynolds normal stresses with ghost cells.
   *
   * @return Vector with average normal Reynolds stresses.
   *
   */
  const VectorType &
  get_reynolds_normal_stresses()
  {
    return get_rns = reynolds_normal_stresses;
  }

  /**
   * @brief Give the time-averaged Reynolds shear stresses with ghost cells.
   *
   * @return Vector with average shear Reynolds stresses.
   *
   */
  const VectorType &
  get_reynolds_shear_stresses()
  {
    return get_rss = reynolds_shear_stresses;
  }

  /**
   * @brief Add the time-averaged velocities and pressure and the Reynolds
   * stresses to the fields written in the output files. A derived class that
   * averages additional fields overrides it to also add them.
   *
   * @param[in,out] output_structs Fields written in the output files.
   */
  virtual void
  add_output_structs(
    std::vector<OutputStruct<dim, VectorType>> &output_structs);

  /**
   * @brief Initialize all the important vectors for the average velocities and
   * reynolds stresses calculation.
   *
   * This includes the vector for the checkpoints. Also gather the degrees of
   * freedom of the locally owned velocity support points used to calculate the
   * Reynolds stresses. This must be called after the degrees of freedom of the
   * DoFHandler given to the constructor have been distributed and renumbered.
   *
   * @param[in] locally_owned_dofs The owned dofs.
   *
   * @param[in] locally_relevant_dofs The locally relevant dofs.
   *
   * @param[in] mpi_communicator The communicator information.
   *
   */
  virtual void
  initialize_vectors(const DofsType &locally_owned_dofs,
                     const DofsType &locally_relevant_dofs,
                     const MPI_Comm &mpi_communicator);

  /**
   * @brief Prepare average velocity object for dynamic mesh adaptation.
   */
  virtual void
  prepare_for_mesh_adaptation();

  /**
   * @brief Reestablish solution vectors after dynamic mesh adaptation.
   */
  virtual void
  post_mesh_adaptation();

  /**
   * @brief Save checkpoints to continuing averaging after restart.
   *
   * @param[in] prefix Name for checkpointing files.
   *
   * @return Vector with average values.
   */
  virtual std::vector<const VectorType *>
  save(const std::string &prefix);

  /**
   * @brief Read checkpoints to continue averaging after restart.
   *
   * SolutionTransfer::deserialize() writes into the returned vectors, which
   * therefore depend on the vector type: a deal.II vector must hold the
   * locally relevant degrees of freedom including ghost entries, whereas a
   * Trilinos vector with ghost entries is read-only. The ghosted sums are
   * returned for deal.II vectors and the locally owned sums for Trilinos
   * vectors, as in post_mesh_adaptation().
   *
   * @param[in] prefix Name for checkpoint files.
   *
   * @return Vectors of the accumulated sums to deserialize.
   */
  virtual std::vector<VectorType *>
  read(const std::string &prefix);


  /**
   * @brief Sanitize the average velocity object after a checkpoint has been
   * read.
   *
   * The sums are deserialized in the ghosted vectors for deal.II vectors and in
   * the locally owned vectors for Trilinos vectors (see read()), so they are
   * copied into the other vectors, since the calculation routines use the
   * locally owned vectors and the checkpointing and the mesh adaptation use the
   * ghosted ones. The ghost values of the ghosted sums are updated.
   *
   * The total time over which the averaging has been carried out is not stored
   * in the checkpoint file, but it is entirely determined by the time at which
   * the averaging started, which is stored, and by the time at which the
   * simulation is restarted. Restoring it here allows the averaged fields to be
   * reevaluated from the checkpointed sums without accumulating an additional
   * contribution, which would otherwise be needed to give the averaged fields a
   * meaningful value right after a restart.
   *
   * @param[in] current_time The time at which the simulation is restarted.
   */
  virtual void
  sanitize_after_restart(const double current_time);

  /**
   * @brief Reinitialize the values of sum_velocities_dt_with_ghost_cells vector to 0 and the has_started_averaging flag to false.
   *
   * If the initial time for average velocities parameter is greater than the
   * simulation time, the checkpointed time average velocities are ignored after
   * a restart. This allows users to restart a simulation with a different
   * averaging start time.
   */
  virtual void
  zero_average_after_restart();

  // The members are protected so that a derived class that averages additional
  // fields (e.g. AverageVelocitiesWithVoidFraction) can reuse the support
  // points and the state of the averaging (time step, averaging time, average
  // velocities).
protected:
  /**
   * @brief Global indices of the degrees of freedom located at one velocity
   * support point.
   */
  struct SupportPointDoFs
  {
    /**
     * @brief Degrees of freedom of the dim velocity components.
     */
    std::array<types::global_dof_index, dim> velocity;

    /**
     * @brief Degree of freedom of the pressure at the same support point, or
     * numbers::invalid_dof_index if there is none.
     *
     * This is the case e.g. at the velocity support points of a Q2-Q1 element
     * that are not vertices.
     */
    types::global_dof_index pressure;
  };

  /**
   * @brief Gather the degrees of freedom of every locally owned velocity
   * support point, with the pressure degree of freedom at the same point.
   *
   * The velocity components of a support point are paired through the finite
   * element, since the global numbering of the degrees of freedom does not
   * group them when a mesh object carries more than one degree of freedom per
   * component (velocity degree of 3 or more, unequal velocity and pressure
   * degrees, bubble enrichment). The pressure degree of freedom is the one with
   * the same unit support point.
   */
  void
  gather_locally_owned_support_points();

  /**
   * @brief Inverse for total time for averaging.
   *
   */
  double inv_range_time;

  /**
   * @brief Store the first time step in case it varies.
   *
   */
  double dt_0;

  /**
   * @brief Vector to store the velocity multiplied by time step.
   *
   */
  VectorType velocity_dt;

  /**
   * @brief Vector to store the sum of all the velocities multiplied by time step.
   *
   */
  VectorType sum_velocity_dt;

  /**
   * @brief Vector to store average velocities.
   *
   */
  VectorType average_velocities;

  /**
   * @brief Shared pointer to the getter vector for the average velocities.
   *
   */
  std::shared_ptr<VectorType> get_av;

  /**
   * @brief Vector to store the velocities multiplied by the time step to
   * calculate the normal stresses.
   *
   */
  VectorType reynolds_normal_stress_dt;

  /**
   * @brief Vector to store sum of the velocities multiplied by the time step to
   * calculate the normal stresses.
   *
   */
  VectorType sum_reynolds_normal_stress_dt;

  /**
   * @brief Vector with average Reynolds normal stresses.
   *
   */
  VectorType reynolds_normal_stresses;

  /**
   * @brief Getter vector for the average Reynolds normal stresses.
   *
   */
  VectorType get_rns;

  /**
   * @brief Vector to store the velocities multiplied by the time step to
   * calculate the shear stresses.
   *
   */
  VectorType reynolds_shear_stress_dt;

  /**
   * @brief Vector to store the sum the velocities multiplied by the time step to
   * calculate the shear stresses.
   *
   */
  VectorType sum_reynolds_shear_stress_dt;

  /**
   * @brief Vector with average average Reynolds shear stresses.
   *
   */
  VectorType reynolds_shear_stresses;

  /**
   * @brief Getter vector for the average Reynolds shear stresses.
   *
   */
  VectorType get_rss;

  /**
   * @brief Ghosted vector to store the sum of all the velocities multiplied by time step.
   *
   */
  VectorType sum_velocity_dt_with_ghost_cells;

  /**
   * @brief Ghosted vector to store sum of the velocities multiplied by the time step to
   * calculate the normal stresses.
   *
   */
  VectorType sum_rns_dt_with_ghost_cells;

  /**
   * @brief Ghosted vector to store the sum the velocities multiplied by the time step to
   * calculate the shear stresses.
   *
   */
  VectorType sum_rss_dt_with_ghost_cells;

  /**
   * @brief Object used to transfer the average velocities in case of mesh adaptation.
   *
   */
  SolutionTransfer<dim, VectorType> solution_transfer_sum_velocity_dt;

  /**
   * @brief Object used to transfer the average Reynolds normal stresses in case of
   * mesh adaptation.
   *
   */
  SolutionTransfer<dim, VectorType>
    solution_transfer_sum_reynolds_normal_stress_dt;

  /**
   * @brief Object used to transfer the average Reynolds shear stresses in case of
   * mesh adaptation.
   *
   */
  SolutionTransfer<dim, VectorType>
    solution_transfer_sum_reynolds_shear_stress_dt;

  /**
   * @brief Time step.
   *
   */
  double dt;

  /**
   * @brief Initial time of the simulation.
   *
   */
  double real_initial_time;

  /**
   * @brief Total period of time for averaging.
   *
   */
  double total_time_for_average;

  /**
   * @brief Track whether we are within the averaging time period.
   *
   */
  bool has_started_averaging;

  /**
   * @brief DoFHandler of the velocity and pressure fields.
   *
   */
  const DoFHandler<dim> &dof_handler;

  /**
   * @brief Degrees of freedom of the locally owned velocity support points.
   *
   */
  std::vector<SupportPointDoFs> locally_owned_support_points;
};

#endif
