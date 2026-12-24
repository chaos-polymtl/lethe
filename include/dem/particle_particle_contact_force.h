// SPDX-FileCopyrightText: Copyright (c) 2020-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_particle_particle_contact_force_h
#define lethe_particle_particle_contact_force_h

#include <deal.II/base/config.h>

#include <core/auxiliary_math_functions.h>

#include <dem/contact_info.h>
#include <dem/contact_type.h>
#include <dem/data_containers.h>
#include <dem/dem_solver_parameters.h>
#include <dem/particle_heat_transfer.h>
#include <dem/particle_interaction_outcomes.h>
#include <dem/particle_particle_contact_list.h>
#include <dem/rolling_resistance_torque_models.h>

#include <boost/range/adaptor/map.hpp>

#include <algorithm>
#include <cmath>
#include <unordered_map>
#include <vector>

using namespace dealii;

/**
 * @brief Base class for the particle-particle contact force models.
 *
 * This class does not implement any of the models but ensures that an interface
 * without template specialization is available. All the actual implementations
 * of the models are carried out in the ParticleParticleContactForce class,
 * which is templated by the contact model type.
 * @tparam dim An integer that denotes the number of spatial dimensions.
 * @tparam PropertiesIndex Index of the properties used within the
 * ParticleHandler.
 */
template <int dim, typename PropertiesIndex>
class ParticleParticleContactForceBase
{
public:
  /**
   * @brief Calculate the contact outcomes using the contact pair information
   * obtained in the fine search and physical properties of particles.
   *
   * @param local_adjacent_particles Container of the contact pair candidates
   * information for calculation of the local particle-particle contact forces.
   * @param ghost_adjacent_particles Container of the contact pair candidates
   * information for calculation of the local-ghost particle-particle contact
   * forces.
   * @param local_local_periodic_adjacent_particles Container of the contact
   * pair candidates information for calculation of the local periodic
   * particle-particle contact forces.
   * @param local_ghost_periodic_adjacent_particles Container of the contact
   * pair candidates information for calculation of the local-ghost periodic
   * particle-particle contact forces.
   * @param ghost_local_periodic_adjacent_particles Container of the contact
   * pair candidates information for calculation of the ghost-local periodic
   * particle-particle contact forces.
   * @param dt DEM time step.
   * @param contact_outcome Interaction outcomes.
   */
  virtual void
  calculate_particle_particle_contact(
    ParticleParticleContactList<dim> &local_adjacent_particles,
    ParticleParticleContactList<dim> &ghost_adjacent_particles,
    typename DEM::dem_data_structures<dim>::periodic_adjacent_particle_pairs
      &local_local_periodic_adjacent_particles,
    typename DEM::dem_data_structures<dim>::periodic_adjacent_particle_pairs
      &local_ghost_periodic_adjacent_particles,
    typename DEM::dem_data_structures<dim>::periodic_adjacent_particle_pairs
                &ghost_local_periodic_adjacent_particles,
    const double dt,
    ParticleInteractionOutcomes<PropertiesIndex> &contact_outcome) = 0;

  /**
   * @brief Set the distance between a principal periodic boundary pb0 (with
   * mesh ID boundary_id) and its associated periodic boundary pb1 in the
   * periodic_offsets map.
   *
   * @param[in] offset Distance between the pair of periodic boundaries.
   * @param[in] boundary_id Mesh ID of the principal periodic boundary of the
   * pair.
   */
  inline void
  set_periodic_offset(const Tensor<1, dim>    &offset,
                      const types::boundary_id boundary_id)
  {
    this->periodic_offsets[boundary_id] = offset;
  }

  /**
   * @brief Return the number of contacts that occurred in the
   * present pseudo-time step when using the packed insertion method.
   *
   * @return The number of contacts that occurred in the present pseudo-time
   * step.
   */
  unsigned int inline get_number_of_contacts() const
  {
    return n_contacts;
  }

  /**
   * @brief Reset the counter of number of contacts for the next pseudo-time step.
   */
  void
  reset_number_of_contacts()
  {
    n_contacts = 0;
  }

protected:
  // Counter for the number of contacts
  unsigned int n_contacts = 0;

  /**
   * @brief Map storing offset distance between periodic boundaries, keyed by
   * the boundary ID (pb0).
   *
   * It is calculated from the first pair of cells on periodic boundaries, so
   * all pairs of cells on a given peridodic boundary are assumed to have the
   * same offset.
   */
  std::unordered_map<types::boundary_id, Tensor<1, dim>> periodic_offsets;
};

/**
 * @brief Execute calculation of particle-particle contact forces including
 * linear, non-linear contact models, and non-linear with cohesive forces.
 *
 * Instead of using an inheritance hierarchy to distinguish between
 * the contact model, the class is templated with the type of force model
 * and rolling friction model. Consequently, the code for each
 * combination of force model is generated at compile time.
 *
 * @tparam dim The dimension of the problem.
 * @tparam contact_model The particle-particle contact force model.
 * @tparam rolling_friction_model The rolling resistance model.
 */
template <
  int dim,
  typename PropertiesIndex,
  Parameters::Lagrangian::ParticleParticleContactForceModel contact_model,
  Parameters::Lagrangian::RollingResistanceMethod rolling_friction_model>
class ParticleParticleContactForce
  : public ParticleParticleContactForceBase<dim, PropertiesIndex>
{
public:
  ParticleParticleContactForce(const DEMSolverParameters<dim> &dem_parameters);

  virtual ~ParticleParticleContactForce() = default;

  /**
   * @brief Calculate the contact outcomes using the contact pair information
   * obtained in the fine search and physical properties of particles.
   *
   * @param local_adjacent_particles Container of the contact pair candidates
   * information for calculation of the local particle-particle contact forces.
   * @param ghost_adjacent_particles Container of the contact pair candidates
   * information for calculation of the local-ghost particle-particle contact
   * forces.
   * @param local_local_periodic_adjacent_particles Container of the contact
   * pair candidates information for calculation of the local periodic
   * particle-particle contact forces.
   * @param local_ghost_periodic_adjacent_particles Container of the contact
   * pair candidates information for calculation of the local-ghost periodic
   * particle-particle contact forces.
   * @param ghost_local_periodic_adjacent_particles Container of the contact
   * pair candidates information for calculation of the ghost-local periodic
   * particle-particle contact forces.
   * @param dt DEM time step.
   * @param[out] contact_outcome Interaction outcomes.
   */
  virtual void
  calculate_particle_particle_contact(
    ParticleParticleContactList<dim> &local_adjacent_particles,
    ParticleParticleContactList<dim> &ghost_adjacent_particles,
    typename DEM::dem_data_structures<dim>::periodic_adjacent_particle_pairs
      &local_local_periodic_adjacent_particles,
    typename DEM::dem_data_structures<dim>::periodic_adjacent_particle_pairs
      &local_ghost_periodic_adjacent_particles,
    typename DEM::dem_data_structures<dim>::periodic_adjacent_particle_pairs
                &ghost_local_periodic_adjacent_particles,
    const double dt,
    ParticleInteractionOutcomes<PropertiesIndex> &contact_outcome) override;

protected:
  /**
   * @brief Update the contact pair information for all contact force
   * calculations.
   *
   * @param[out] contact_info Contact information of a particle pair in
   * the neighborhood.
   * @param[out] tangential_relative_velocity Tangential relative velocity.
   * @param[out] normal_relative_velocity_value Normal relative contact
   * velocity.
   * @param[out] normal_unit_vector Normal vector of the contact.
   * @param[in] particle_one_properties Properties of particle one in contact.
   * @param[in] particle_two_properties Properties of particle two in contact.
   * @param[in] contact_vector Vector from the center of particle one to the
   * center of particle two.
   * @param[in] distance Distance between the centers of the particles, i.e.,
   * the norm of @p contact_vector.
   * @param[in] dt DEM time step.
   */
  DEAL_II_ALWAYS_INLINE inline void
  update_contact_information(
    particle_particle_contact_info &contact_info,
    Tensor<1, 3>                   &tangential_relative_velocity,
    double                         &normal_relative_velocity_value,
    Tensor<1, 3>                   &normal_unit_vector,
    const ArrayView<const double>  &particle_one_properties,
    const ArrayView<const double>  &particle_two_properties,
    const Tensor<1, 3>             &contact_vector,
    const double                    distance,
    const double                    dt)
  {
    // Calculation of the normal unit contact vector
    normal_unit_vector = contact_vector / distance;

    // Defining velocities and angular velocities of particles one and
    // two as vectors
    Tensor<1, 3> particle_one_omega, particle_two_omega;

    // Defining relative contact velocity
    Tensor<1, 3> contact_relative_velocity;

    // Assigning velocities and angular velocities of particles
    contact_relative_velocity[0] =
      particle_one_properties[PropertiesIndex::v_x] -
      particle_two_properties[PropertiesIndex::v_x];
    contact_relative_velocity[1] =
      particle_one_properties[PropertiesIndex::v_y] -
      particle_two_properties[PropertiesIndex::v_y];
    contact_relative_velocity[2] =
      particle_one_properties[PropertiesIndex::v_z] -
      particle_two_properties[PropertiesIndex::v_z];

    particle_one_omega[0] = particle_one_properties[PropertiesIndex::omega_x];
    particle_one_omega[1] = particle_one_properties[PropertiesIndex::omega_y];
    particle_one_omega[2] = particle_one_properties[PropertiesIndex::omega_z];

    particle_two_omega[0] = particle_two_properties[PropertiesIndex::omega_x];
    particle_two_omega[1] = particle_two_properties[PropertiesIndex::omega_y];
    particle_two_omega[2] = particle_two_properties[PropertiesIndex::omega_z];

    // Calculation of contact relative velocity
    // v_ij = (v_i - v_j) + (R_i*omega_i + R_j*omega_j) × n_ij
    contact_relative_velocity += (cross_product_3d(
      0.5 * (particle_one_properties[PropertiesIndex::dp] * particle_one_omega +
             particle_two_properties[PropertiesIndex::dp] * particle_two_omega),
      normal_unit_vector));

    // Calculation of normal relative velocity. Note that in the
    // following line the product acts as the inner product since both
    // sides are vectors, while in the second line the product is
    // scalar and vector product
    normal_relative_velocity_value =
      contact_relative_velocity * normal_unit_vector;

    // Calculation of tangential relative velocity
    // v_rt = v_ij - (v_ij⋅n_ij)*n_ij
    tangential_relative_velocity =
      contact_relative_velocity -
      (normal_relative_velocity_value * normal_unit_vector);

    // Calculation of new tangential_displacement, since this value is
    // history-dependent, it needs the value at a previous time step. This
    // variable is the main reason that we have iteration over two different
    // vectors: tangential_displacement of the particles which were already in
    // contact needs to be modified using its history, while the
    // tangential_displacements of new particles are equal to zero
    // delta_t_new = delta_t_old + v_rt*dt
    contact_info.tangential_displacement += tangential_relative_velocity * dt;
    contact_info.tangential_displacement -=
      (contact_info.tangential_displacement * normal_unit_vector) *
      normal_unit_vector;
  }

  /**
   * @brief Get the location of the particle.
   *
   * @param[in] particle The particle from which to get the location.
   *
   * @return The location of the particle.
   */
  DEAL_II_ALWAYS_INLINE inline Point<3>
  get_location(const Particles::ParticleIterator<dim> &particle) &
  {
    if constexpr (dim == 3)
      return particle->get_location();

    if constexpr (dim == 2)
      return point_nd_to_3d(particle->get_location());
  }

  /**
   * @brief Get the location of a particle from its local index.
   *
   * @param[in] particle_storage Storage of the locations and properties of the
   * particles.
   * @param[in] local_index Local index of the particle.
   *
   * @return The location of the particle.
   */
  DEAL_II_ALWAYS_INLINE static inline Point<3>
  get_location(const Particles::PropertyPool<dim> &particle_storage,
               const types::particle_index         local_index)
  {
    if constexpr (dim == 3)
      return particle_storage.get_location(local_index);

    if constexpr (dim == 2)
      return point_nd_to_3d(particle_storage.get_location(local_index));
  }

  /**
   * @brief Get the shifted location of a particle on a periodic boundary.
   *
   * @param[in] particle The particle to get the location from.
   * @param[in] periodic_offset The periodic offset with which to shift the
   * location.
   *
   * @return The offset periodic location of the particle.
   */
  DEAL_II_ALWAYS_INLINE inline Point<3>
  get_periodic_location(const Particles::ParticleIterator<dim> &particle,
                        const Tensor<1, dim> &periodic_offset) &
  {
    if constexpr (dim == 3)
      return (particle->get_location() + periodic_offset);

    if constexpr (dim == 2)
      return point_nd_to_3d(particle->get_location() + periodic_offset);
  }

  /**
   * @brief Calculate the particle-particle contact force and torque
   * according to the contact model.
   *
   * @param[in,out] contact_info A container that contains the required
   * information for calculation of the contact force for a particle pair in
   * contact.
   * @param[in] tangential_relative_velocity Tangential relative velocity.
   * @param[in] normal_relative_velocity_value Normal relative contact velocity.
   * @param[in] normal_unit_vector Normal unit vector between particles in
   * interaction.
   * @param[in] normal_overlap Contact normal overlap.
   * @param[in] dt DEM time step.
   * @param[in] particle_one_properties Properties of particle one in contact.
   * @param[in] particle_two_properties Properties of particle two in contact.
   * @param[out] normal_force Contact normal force.
   * @param[out] tangential_force Contact tangential force.
   * @param[out] particle_one_tangential_torque Contact tangential torque on
   * particle one.
   * @param[out] particle_two_tangential_torque Contact tangential torque on
   * particle two.
   * @param[out] rolling_resistance_torque Contact rolling resistance torque.
   */
  DEAL_II_ALWAYS_INLINE inline void
  calculate_contact(particle_particle_contact_info &contact_info,
                    const Tensor<1, 3> &tangential_relative_velocity,
                    const double        normal_relative_velocity_value,
                    const Tensor<1, 3> &normal_unit_vector,
                    const double        normal_overlap,
                    const double        dt,
                    const ArrayView<const double> &particle_one_properties,
                    const ArrayView<const double> &particle_two_properties,
                    Tensor<1, 3>                  &normal_force,
                    Tensor<1, 3>                  &tangential_force,
                    Tensor<1, 3> &particle_one_tangential_torque,
                    Tensor<1, 3> &particle_two_tangential_torque,
                    Tensor<1, 3> &rolling_resistance_torque)
  {
    using namespace Parameters::Lagrangian;

    if constexpr (contact_model == ParticleParticleContactForceModel::linear)
      {
        calculate_linear_contact(contact_info,
                                 tangential_relative_velocity,
                                 normal_relative_velocity_value,
                                 normal_unit_vector,
                                 normal_overlap,
                                 dt,
                                 particle_one_properties,
                                 particle_two_properties,
                                 normal_force,
                                 tangential_force,
                                 particle_one_tangential_torque,
                                 particle_two_tangential_torque,
                                 rolling_resistance_torque);
      }

    if constexpr (contact_model == ParticleParticleContactForceModel::hertz)
      {
        this->calculate_hertz_contact(contact_info,
                                      tangential_relative_velocity,
                                      normal_relative_velocity_value,
                                      normal_unit_vector,
                                      normal_overlap,
                                      dt,
                                      particle_one_properties,
                                      particle_two_properties,
                                      normal_force,
                                      tangential_force,
                                      particle_one_tangential_torque,
                                      particle_two_tangential_torque,
                                      rolling_resistance_torque);
      }

    if constexpr (contact_model ==
                  ParticleParticleContactForceModel::hertz_mindlin_limit_force)
      {
        calculate_hertz_mindlin_limit_force_contact(
          contact_info,
          tangential_relative_velocity,
          normal_relative_velocity_value,
          normal_unit_vector,
          normal_overlap,
          dt,
          particle_one_properties,
          particle_two_properties,
          normal_force,
          tangential_force,
          particle_one_tangential_torque,
          particle_two_tangential_torque,
          rolling_resistance_torque);
      }

    if constexpr (contact_model == ParticleParticleContactForceModel::
                                     hertz_mindlin_limit_overlap)
      {
        calculate_hertz_mindlin_limit_overlap_contact(
          contact_info,
          tangential_relative_velocity,
          normal_relative_velocity_value,
          normal_unit_vector,
          normal_overlap,
          dt,
          particle_one_properties,
          particle_two_properties,
          normal_force,
          tangential_force,
          particle_one_tangential_torque,
          particle_two_tangential_torque,
          rolling_resistance_torque);
      }


    if constexpr (contact_model == ParticleParticleContactForceModel::hertz_JKR)
      {
        this->calculate_hertz_JKR_contact(contact_info,
                                          tangential_relative_velocity,
                                          normal_relative_velocity_value,
                                          normal_unit_vector,
                                          normal_overlap,
                                          dt,
                                          particle_one_properties,
                                          particle_two_properties,
                                          normal_force,
                                          tangential_force,
                                          particle_one_tangential_torque,
                                          particle_two_tangential_torque,
                                          rolling_resistance_torque);
      }

    if constexpr (contact_model == ParticleParticleContactForceModel::DMT)
      {
        this->calculate_DMT_contact(contact_info,
                                    tangential_relative_velocity,
                                    normal_relative_velocity_value,
                                    normal_unit_vector,
                                    normal_overlap,
                                    dt,
                                    particle_one_properties,
                                    particle_two_properties,
                                    normal_force,
                                    tangential_force,
                                    particle_one_tangential_torque,
                                    particle_two_tangential_torque,
                                    rolling_resistance_torque);
      }

    if constexpr (contact_model == ParticleParticleContactForceModel::shift)
      {
        // The shift model returns a displacement instead of a force. It goes
        // through the normal force so that it is accumulated on the particles
        // like a force.
        calculate_shift_displacement(normal_unit_vector,
                                     normal_overlap,
                                     particle_one_properties,
                                     particle_two_properties,
                                     normal_force);
      }
  }

  /**
   * @brief Calculate the minimum overlap at which particle-particle forces are
   * computed.
   *
   * @return minimum overlap for the force calculation.
   */
  inline double
  get_force_calculation_threshold_distance()
  {
    if constexpr (contact_model == Parameters::Lagrangian::
                                     ParticleParticleContactForceModel::DMT)
      {
        // We are looking for the maximum Hamaker constant and minimum surface
        // energy to compute the biggest distance at which force will be
        // computed. In other words, we are maximising the delta_0.
        // This way, force_calculation_threshold_distance can be set
        // to const variable, which should make the code faster.
        const double max_effective_hamaker_constant =
          *(std::ranges::max_element(this->effective_hamaker_constant));
        const double min_effective_surface_energy =
          *(std::ranges::min_element(this->effective_surface_energy));

        // Return the critical delta_0. We put a minus sign in front since a
        // positive overlap means that particles are in contact.
        return -std::sqrt(
          max_effective_hamaker_constant /
          (12. * M_PI * min_effective_surface_energy * dmt_cut_off_threshold));
      }
    return 0.;
  }

private:
  /**
   * @brief Apply the calculated force and torque on the local-local
   * particle pair in contact.
   *
   * @param[in] normal_force Contact normal force.
   * @param[in] tangential_force Contact tangential force.
   * @param[in] particle_one_tangential_torque Contact tangential torque on
   * particle one.
   * @param[in] particle_two_tangential_torque Contact tangential torque on
   * particle two.
   * @param[in] rolling_resistance_torque Contact rolling resistance torque.
   * @param[in,out] particle_one_torque
   * @param[in,out] particle_two_torque
   * @param[in,out] particle_one_force Force acting on particle one
   * @param[in,out] particle_two_force Force acting on particle two
   */
  DEAL_II_ALWAYS_INLINE inline void
  apply_force_and_torque_on_local_particles(
    const Tensor<1, 3> &normal_force,
    const Tensor<1, 3> &tangential_force,
    const Tensor<1, 3> &particle_one_tangential_torque,
    const Tensor<1, 3> &particle_two_tangential_torque,
    const Tensor<1, 3> &rolling_resistance_torque,
    Tensor<1, 3>       &particle_one_torque,
    Tensor<1, 3>       &particle_two_torque,
    Tensor<1, 3>       &particle_one_force,
    Tensor<1, 3>       &particle_two_force)
  {
    // Calculation of total force
    Tensor<1, 3> total_force = normal_force + tangential_force;

    // Updating the force and torque of particles in the particle handler
    particle_one_force -= total_force;
    particle_two_force += total_force;
    particle_one_torque +=
      -particle_one_tangential_torque + rolling_resistance_torque;
    particle_two_torque +=
      -particle_two_tangential_torque - rolling_resistance_torque;
  }

  /**
   * @brief Apply the calculated force and torque on the local-ghost particle
   * pair in contact. The contact force is only applied on the local particles.
   *
   * @param[in] normal_force Contact normal force.
   * @param[in] tangential_force Contact tangential force.
   * @param[in] particle_one_tangential_torque Contact tangential torque.
   * @param[in] rolling_resistance_torque Contact rolling resistance torque.
   * @param[in,out] particle_one_torque Torque acting on particle one (local).
   * @param[in,out] particle_one_force Force acting on particle one (local).
   */
  DEAL_II_ALWAYS_INLINE inline void
  apply_force_and_torque_on_single_local_particle(
    const Tensor<1, 3> &normal_force,
    const Tensor<1, 3> &tangential_force,
    const Tensor<1, 3> &particle_one_tangential_torque,
    const Tensor<1, 3> &rolling_resistance_torque,
    Tensor<1, 3>       &particle_one_torque,
    Tensor<1, 3>       &particle_one_force)
  {
    // Updating the force and torque acting on particles in the particle handler
    particle_one_force -= normal_force + tangential_force;
    particle_one_torque +=
      -particle_one_tangential_torque + rolling_resistance_torque;
  }

  /**
   * @brief Calculate the effective mass and the effective radius of the particle
   * pair.
   *
   * @param[in] particle_one_properties Properties of particle one in contact.
   * @param[in] particle_two_properties Properties of particle two in contact.
   */
  DEAL_II_ALWAYS_INLINE inline std::tuple<double, double>
  find_effective_radius_and_mass(
    const ArrayView<const double> &particle_one_properties,
    const ArrayView<const double> &particle_two_properties)
  {
    // Calculate the effective radius
    const double diameter_one = particle_one_properties[PropertiesIndex::dp];
    const double diameter_two = particle_two_properties[PropertiesIndex::dp];
    double       effective_radius =
      (diameter_one * diameter_two) / (2 * (diameter_one + diameter_two));

    // Calculate the effective mass
    const double mass_one = particle_one_properties[PropertiesIndex::mass];
    const double mass_two = particle_two_properties[PropertiesIndex::mass];
    double       effective_mass = (mass_one * mass_two) / (mass_one + mass_two);

    return std::make_tuple(effective_radius, effective_mass);
  }

  /**
   * @brief Calculate the rolling resistance torque acting on the particles
   * according to the rolling resistance model.
   *
   * @param[in] effective_radius Effective radius of the particle pair.
   * @param[in] particle_one_properties Properties of particle one in contact.
   * @param[in] particle_two_properties Properties of particle two in contact.
   * @param[in] rolling_friction_coeff Effective rolling friction coefficient.
   * @param[in] rolling_viscous_damping_coeff Effective rolling viscous damping
   * coefficient
   * @param[in] dt DEM time step.
   * @param[in] normal_spring_constant normal contact stiffness constant.
   * @param[in] normal_force_norm Norm of the normal force.
   * @param[in] normal_unit_vector Normal unit vector between particles in
   * contact.
   * @param[in,out] cumulative_rolling_resistance_spring_torque Cumulative
   * spring rolling resistance torque applied between particle one and two.
   *
   */
  DEAL_II_ALWAYS_INLINE inline Tensor<1, 3>
  calculate_rolling_resistance_torque(
    [[maybe_unused]] const double                   effective_radius,
    [[maybe_unused]] const ArrayView<const double> &particle_one_properties,
    [[maybe_unused]] const ArrayView<const double> &particle_two_properties,
    [[maybe_unused]] const double                   rolling_friction_coeff,
    [[maybe_unused]] const double        rolling_viscous_damping_coeff,
    [[maybe_unused]] const double        dt,
    [[maybe_unused]] const double        normal_spring_constant,
    [[maybe_unused]] const double        normal_force_norm,
    [[maybe_unused]] const Tensor<1, 3> &normal_unit_vector,
    Tensor<1, 3> &cumulative_rolling_resistance_spring_torque)
  {
    using namespace Parameters::Lagrangian;

    if constexpr (rolling_friction_model == none)
      {
        return no_rolling_resistance_torque();
      }

    if constexpr (rolling_friction_model == constant)
      {
        return constant_rolling_resistance_torque<PropertiesIndex>(
          effective_radius,
          particle_one_properties,
          particle_two_properties,
          rolling_friction_coeff,
          normal_force_norm);
      }

    if constexpr (rolling_friction_model == viscous)
      {
        return viscous_rolling_resistance_torque<PropertiesIndex>(
          effective_radius,
          particle_one_properties,
          particle_two_properties,
          rolling_friction_coeff,
          normal_force_norm,
          normal_unit_vector);
      }
    if constexpr (rolling_friction_model == epsd)
      {
        return epsd_rolling_resistance_torque<dim, PropertiesIndex>(
          effective_radius,
          particle_one_properties,
          particle_two_properties,
          rolling_friction_coeff,
          rolling_viscous_damping_coeff,
          f_coefficient_epsd,
          normal_force_norm,
          dt,
          normal_spring_constant,
          normal_unit_vector,
          cumulative_rolling_resistance_spring_torque);
      }
  }

  /**
   * @brief Calculate the particle-particle linear contact force and torque
   * based on the updated values in contact_info.
   *
   * @param[in,out] contact_info A container that contains the required
   * information for calculation of the contact force for a particle pair in
   * contact.
   * @param[in] tangential_relative_velocity Tangential relative velocity.
   * @param[in] normal_relative_velocity_value Normal relative contact velocity.
   * @param[in] normal_unit_vector Normal unit vector between particles in
   * interaction.
   * @param[in] normal_overlap Contact normal overlap.
   * @param[in] dt DEM time step.
   * @param[in] particle_one_properties Properties of particle one in contact.
   * @param[in] particle_two_properties Properties of particle two in contact.
   * @param[out] normal_force Contact normal force.
   * @param[out] tangential_force Contact tangential force.
   * @param[out] particle_one_tangential_torque Contact tangential torque on
   * particle one.
   * @param[out] particle_two_tangential_torque Contact tangential torque on
   * particle two.
   * @param[out] rolling_resistance_torque Contact rolling resistance torque.
   */
  DEAL_II_ALWAYS_INLINE inline void
  calculate_linear_contact(
    particle_particle_contact_info &contact_info,
    const Tensor<1, 3>             &tangential_relative_velocity,
    const double                    normal_relative_velocity_value,
    const Tensor<1, 3>             &normal_unit_vector,
    const double                    normal_overlap,
    const double                    dt,
    const ArrayView<const double>  &particle_one_properties,
    const ArrayView<const double>  &particle_two_properties,
    Tensor<1, 3>                   &normal_force,
    Tensor<1, 3>                   &tangential_force,
    Tensor<1, 3>                   &particle_one_tangential_torque,
    Tensor<1, 3>                   &particle_two_tangential_torque,
    Tensor<1, 3>                   &rolling_resistance_torque)
  {
    // Calculation of effective radius and mass
    auto [effective_radius, effective_mass] =
      find_effective_radius_and_mass(particle_one_properties,
                                     particle_two_properties);

    // Get the reference of the effective properties according to the particle
    // types in vectors for easy-to-read equations.
    const unsigned int particle_one_type =
      static_cast<unsigned int>(particle_one_properties[PropertiesIndex::type]);
    const unsigned int particle_two_type =
      static_cast<unsigned int>(particle_two_properties[PropertiesIndex::type]);
    const unsigned int pair_index =
      vec_particle_type_index(particle_one_type, particle_two_type);

    const double youngs_modulus = this->effective_youngs_modulus[pair_index];
    const double beta           = this->model_parameter_beta[pair_index];
    const double rolling_viscous_damping_coeff =
      this->effective_rolling_viscous_damping_coefficient[pair_index];
    const double friction_coeff =
      this->effective_coefficient_of_friction[pair_index];
    const double rolling_friction_coeff =
      this->effective_coefficient_of_rolling_friction[pair_index];

    // Get particle diameter references
    const double &diameter_one = particle_one_properties[PropertiesIndex::dp];
    const double &diameter_two = particle_two_properties[PropertiesIndex::dp];

    // Characteristic velocity is set at 1.0 so that the normal and tangential
    // spring constant remain constant throughout a simulation.
    constexpr double characteristic_velocity = 1.0;

    // Calculate the normal spring constant using the following formula:
    // kn = 16/15 * sqrt(Re) * Ye * (15/16 * (me * vc^2 / (sqrt(R) * Ye))^0.2
    double normal_spring_constant =
      1.0667 * sqrt(effective_radius) * youngs_modulus *
      pow((0.9375 * effective_mass * characteristic_velocity *
           characteristic_velocity / (sqrt(effective_radius) * youngs_modulus)),
          0.2);

    // Calculate the tangential spring constant
    // REF: R. Garg, J. Galvin-Carney, T. Li, and S. Pannala, “Documentation of
    // open-source MFIX–DEM software for gas-solids flows”, Tingwen Li Dr., p.
    // 10, Sep. 2012.
    double tangential_spring_constant = normal_spring_constant * 0.4;

    // Calculate the normal damping constants
    // -2 * beta * sqrt(m * kn)
    double normal_damping_constant =
      -2 * beta * sqrt(effective_mass * normal_spring_constant);

    // Calculate the tangential damping constant
    double tangential_damping_constant =
      normal_damping_constant * 0.6324555320336759; // sqrt(0.4)

    // Calculation of the normal force
    const double normal_force_value =
      normal_spring_constant * normal_overlap +
      normal_damping_constant * normal_relative_velocity_value;
    normal_force = normal_force_value * normal_unit_vector;

    // Calculation of tangential force. Since we need damping tangential force
    // in the gross sliding again, we define it as a separate variable
    Tensor<1, 3> damping_tangential_force =
      tangential_damping_constant * tangential_relative_velocity;

    tangential_force =
      (tangential_spring_constant * contact_info.tangential_displacement) +
      damping_tangential_force;

    double coulomb_threshold = friction_coeff * normal_force_value;

    // Check for gross sliding. The check is done on the squared norm of the
    // tangential force, so that its norm is only computed when gross sliding
    // occurs. A negative threshold is always exceeded.
    const double tangential_force_norm_square = tangential_force.norm_square();
    if (coulomb_threshold < 0. ||
        tangential_force_norm_square > coulomb_threshold * coulomb_threshold)
      {
        const double tangential_force_norm =
          std::sqrt(tangential_force_norm_square);

        // Gross sliding occurs. The tangential displacement is recalculated
        // from the tangential force limited to Coulomb's criterion.
        const Tensor<1, 3> limited_tangential_force =
          coulomb_threshold *
          (tangential_force / (tangential_force_norm + DBL_MIN));

        // Calculate the tangential displacement from the limited tangential
        // force minus the spring tangential force divided by the spring
        // constant.
        contact_info.tangential_displacement =
          (limited_tangential_force - damping_tangential_force) /
          (tangential_spring_constant + DBL_MIN);

        // Recalculate the tangential force using the new tangential
        // displacement.
        tangential_force =
          (tangential_spring_constant * contact_info.tangential_displacement) +
          damping_tangential_force;
      }

    // Calculation of caused by tangential force (tangential_torque)
    const Tensor<1, 3> normal_cross_tangential_force =
      cross_product_3d(normal_unit_vector, tangential_force);
    particle_one_tangential_torque =
      (0.5 * diameter_one) * normal_cross_tangential_force;
    particle_two_tangential_torque =
      (0.5 * diameter_two) * normal_cross_tangential_force;

    // Rolling resistance torque
    rolling_resistance_torque = calculate_rolling_resistance_torque(
      effective_radius,
      particle_one_properties,
      particle_two_properties,
      rolling_viscous_damping_coeff,
      rolling_friction_coeff,
      dt,
      normal_spring_constant,
      std::abs(normal_force_value),
      normal_unit_vector,
      contact_info.rolling_resistance_spring_torque);
  }

  /**
   * @brief Calculate the particle-particle non-linear contact force and torque
   * based on the updated values in contact_info, with the Hertz-Mindlin
   * contact model and a limited tangential overlap.
   *
   * If gross sliding occurs, the tangential displacement is recalculated from
   * the limited tangential to the Coulomb's criterion.
   *
   * @param[in,out] contact_info A container that contains the required
   * information for calculation of the contact force for a particle pair in
   * contact.
   * @param[in] tangential_relative_velocity Tangential relative velocity.
   * @param[in] normal_relative_velocity_value Normal relative contact velocity.
   * @param[in] normal_unit_vector Normal unit vector between particles in
   * interaction.
   * @param[in] normal_overlap Contact normal overlap.
   * @param[in] dt DEM time step.
   * @param[in] particle_one_properties Properties of particle one in contact.
   * @param[in] particle_two_properties Properties of particle two in contact.
   * @param[out] normal_force Contact normal force.
   * @param[out] tangential_force Contact tangential force.
   * @param[out] particle_one_tangential_torque Contact tangential torque on
   * particle one.
   * @param[out] particle_two_tangential_torque Contact tangential torque on
   * particle two.
   * @param[out] rolling_resistance_torque Contact rolling resistance torque.
   */
  DEAL_II_ALWAYS_INLINE inline void
  calculate_hertz_mindlin_limit_overlap_contact(
    particle_particle_contact_info &contact_info,
    const Tensor<1, 3>             &tangential_relative_velocity,
    const double                    normal_relative_velocity_value,
    const Tensor<1, 3>             &normal_unit_vector,
    const double                    normal_overlap,
    const double                    dt,
    const ArrayView<const double>  &particle_one_properties,
    const ArrayView<const double>  &particle_two_properties,
    Tensor<1, 3>                   &normal_force,
    Tensor<1, 3>                   &tangential_force,
    Tensor<1, 3>                   &particle_one_tangential_torque,
    Tensor<1, 3>                   &particle_two_tangential_torque,
    Tensor<1, 3>                   &rolling_resistance_torque)
  {
    // Calculation of effective radius and mass
    auto [effective_radius, effective_mass] =
      find_effective_radius_and_mass(particle_one_properties,
                                     particle_two_properties);

    const unsigned int particle_one_type =
      static_cast<unsigned int>(particle_one_properties[PropertiesIndex::type]);
    const unsigned int particle_two_type =
      static_cast<unsigned int>(particle_two_properties[PropertiesIndex::type]);
    const unsigned int pair_index =
      vec_particle_type_index(particle_one_type, particle_two_type);

    const double youngs_modulus = this->effective_youngs_modulus[pair_index];
    const double shear_modulus  = this->effective_shear_modulus[pair_index];
    const double beta           = this->model_parameter_beta[pair_index];
    const double friction_coeff =
      this->effective_coefficient_of_friction[pair_index];
    const double rolling_viscous_damping_coeff =
      this->effective_rolling_viscous_damping_coefficient[pair_index];
    const double rolling_friction_coeff =
      this->effective_coefficient_of_rolling_friction[pair_index];

    // Get particle diameter references;
    const double &diameter_one = particle_one_properties[PropertiesIndex::dp];
    const double &diameter_two = particle_two_properties[PropertiesIndex::dp];

    // Calculate intermediate model parameters
    const double radius_times_overlap_sqrt =
      sqrt(effective_radius * normal_overlap);
    const double model_parameter_sn =
      2.0 * youngs_modulus * radius_times_overlap_sqrt;

    // Calculation of normal and tangential spring and dashpot constants
    // using particle properties

    // Calculate the normal spring constant using the following formula:
    // kn = 4/3 * Ye * sqrt(Re * delta_n)
    // TODO this is 0.66667
    double normal_spring_constant = 0.66665 * model_parameter_sn;

    // Calculate the normal damping constants from the following equation:
    // eta_n = -2 * sqrt(5/6) * beta * sqrt(Sn * me)
    double normal_damping_constant =
      -1.8257 * beta * sqrt(model_parameter_sn * effective_mass);

    // Calculate the tangential spring constant
    // kt = 8 * Ge * sqrt(Re * delta_n)
    double tangential_spring_constant =
      8.0 * shear_modulus * radius_times_overlap_sqrt;

    // Calculate the tangential damping constant from the ratio with the normal
    // damping constant, but the equation is:
    // eta_t = -2 * sqrt(5/6) * beta * sqrt(St * me)
    double tangential_damping_constant =
      normal_damping_constant *
      this->tangential_to_normal_damping_ratio[pair_index];

    // Calculation of normal force
    const double normal_force_value =
      normal_spring_constant * normal_overlap +
      normal_damping_constant * normal_relative_velocity_value;
    normal_force = normal_force_value * normal_unit_vector;

    // Calculation of tangential force. Since we need damping tangential force
    // in the gross sliding again, we define it as a separate variable
    Tensor<1, 3> damping_tangential_force =
      tangential_damping_constant * tangential_relative_velocity;
    tangential_force =
      (tangential_spring_constant * contact_info.tangential_displacement) +
      damping_tangential_force;

    double coulomb_threshold = friction_coeff * normal_force_value;

    // Check for gross sliding. The check is done on the squared norm of the
    // tangential force, so that its norm is only computed when gross sliding
    // occurs. A negative threshold is always exceeded.
    const double tangential_force_norm_square = tangential_force.norm_square();
    if (coulomb_threshold < 0. ||
        tangential_force_norm_square > coulomb_threshold * coulomb_threshold)
      {
        const double tangential_force_norm =
          std::sqrt(tangential_force_norm_square);

        // Gross sliding occurs. The tangential displacement is recalculated
        // from the tangential force limited to Coulomb's criterion
        const Tensor<1, 3> limited_tangential_force =
          coulomb_threshold *
          (tangential_force / (tangential_force_norm + DBL_MIN));

        // Calculate the tangential displacement from the limited tangential
        // force minus the spring tangential force divided by the spring
        // constant.
        contact_info.tangential_displacement =
          (limited_tangential_force - damping_tangential_force) /
          (tangential_spring_constant + DBL_MIN);

        // Recalculate the tangential force using the new tangential
        // displacement.
        tangential_force =
          (tangential_spring_constant * contact_info.tangential_displacement) +
          damping_tangential_force;
      }

    // Calculation of torque caused by tangential force (tangential_torque)
    const Tensor<1, 3> normal_cross_tangential_force =
      cross_product_3d(normal_unit_vector, tangential_force);
    particle_one_tangential_torque =
      (0.5 * diameter_one) * normal_cross_tangential_force;
    particle_two_tangential_torque =
      (0.5 * diameter_two) * normal_cross_tangential_force;

    // Rolling resistance torque
    rolling_resistance_torque = calculate_rolling_resistance_torque(
      effective_radius,
      particle_one_properties,
      particle_two_properties,
      rolling_friction_coeff,
      rolling_viscous_damping_coeff,
      dt,
      normal_spring_constant,
      std::abs(normal_force_value),
      normal_unit_vector,
      contact_info.rolling_resistance_spring_torque);
  }

  /**
   * @brief Calculate the particle-particle non-linear contact force and torque
   * based on the updated values in contact_info, with the Hertz-Mindlin
   * contact model and a limited tangential force.
   *
   * If gross sliding occurs, the tangential displacement and tangential force
   * are limited to Coulomb's criterion.
   *
   * @param[in,out] contact_info A container that contains the required
   * information for calculation of the contact force for a particle pair in
   * contact.
   * @param[in] tangential_relative_velocity Tangential relative velocity.
   * @param[in] normal_relative_velocity_value Normal relative contact velocity.
   * @param[in] normal_unit_vector Contact normal unit vector.
   * @param[in] normal_overlap Contact normal overlap.
   * @param[in] dt DEM time step.
   * @param[in] particle_one_properties Properties of particle one in contact.
   * @param[in] particle_two_properties Properties of particle two in contact.
   * @param[out] normal_force Contact normal force.
   * @param[out] tangential_force Contact tangential force.
   * @param[out] particle_one_tangential_torque Contact tangential torque on
   * particle one.
   * @param[out] particle_two_tangential_torque Contact tangential torque on
   * particle two.
   * @param[out] rolling_resistance_torque Contact rolling resistance torque.
   */
  DEAL_II_ALWAYS_INLINE inline void
  calculate_hertz_mindlin_limit_force_contact(
    particle_particle_contact_info &contact_info,
    const Tensor<1, 3>             &tangential_relative_velocity,
    const double                    normal_relative_velocity_value,
    const Tensor<1, 3>             &normal_unit_vector,
    const double                    normal_overlap,
    const double                    dt,
    const ArrayView<const double>  &particle_one_properties,
    const ArrayView<const double>  &particle_two_properties,
    Tensor<1, 3>                   &normal_force,
    Tensor<1, 3>                   &tangential_force,
    Tensor<1, 3>                   &particle_one_tangential_torque,
    Tensor<1, 3>                   &particle_two_tangential_torque,
    Tensor<1, 3>                   &rolling_resistance_torque)
  {
    // Calculation of effective radius and mass
    auto [effective_radius, effective_mass] =
      find_effective_radius_and_mass(particle_one_properties,
                                     particle_two_properties);

    const unsigned int particle_one_type =
      static_cast<unsigned int>(particle_one_properties[PropertiesIndex::type]);
    const unsigned int particle_two_type =
      static_cast<unsigned int>(particle_two_properties[PropertiesIndex::type]);
    const unsigned int pair_index =
      vec_particle_type_index(particle_one_type, particle_two_type);

    const double youngs_modulus = this->effective_youngs_modulus[pair_index];
    const double shear_modulus  = this->effective_shear_modulus[pair_index];
    const double beta           = this->model_parameter_beta[pair_index];
    const double friction_coeff =
      this->effective_coefficient_of_friction[pair_index];
    const double rolling_viscous_damping_coeff =
      this->effective_rolling_viscous_damping_coefficient[pair_index];
    const double rolling_friction_coeff =
      this->effective_coefficient_of_rolling_friction[pair_index];

    // Get particle diameter references;
    const double &diameter_one = particle_one_properties[PropertiesIndex::dp];
    const double &diameter_two = particle_two_properties[PropertiesIndex::dp];

    // Calculate intermediate model parameters
    const double radius_times_overlap_sqrt =
      sqrt(effective_radius * normal_overlap);
    const double model_parameter_sn =
      2.0 * youngs_modulus * radius_times_overlap_sqrt;

    // Calculate the normal spring constant using the following formula:
    // kn = 4/3 * Ye * sqrt(Re * delta_n)
    // TODO this is 0.66667
    double normal_spring_constant = 0.66665 * model_parameter_sn;

    // Calculate the normal damping constants from the following equation:
    // eta_n = -2 * sqrt(5/6) * beta * sqrt(Sn * me)
    double normal_damping_constant =
      -1.8257 * beta * sqrt(model_parameter_sn * effective_mass);

    // Calculate the tangential spring constant
    // kt = 8 * Ge * sqrt(Re * delta_n)
    double tangential_spring_constant =
      8.0 * shear_modulus * radius_times_overlap_sqrt;

    // Calculate the tangential damping constant from the ratio with the normal
    // damping constant, but the equation is:
    // eta_t = -2 * sqrt(5/6) * beta * sqrt(St * me)
    double tangential_damping_constant =
      normal_damping_constant *
      this->tangential_to_normal_damping_ratio[pair_index];

    // Calculation of normal force using spring and dashpot normal forces
    const double normal_force_value =
      normal_spring_constant * normal_overlap +
      normal_damping_constant * normal_relative_velocity_value;
    normal_force = normal_force_value * normal_unit_vector;

    // Calculation of tangential force. Since we need damping tangential force
    // in the gross sliding again, we define it as a separate variable
    Tensor<1, 3> damping_tangential_force =
      tangential_damping_constant * tangential_relative_velocity;
    tangential_force =
      (tangential_spring_constant * contact_info.tangential_displacement) +
      damping_tangential_force;

    double coulomb_threshold = friction_coeff * normal_force_value;

    // Check for gross sliding. The check is done on the squared norm of the
    // tangential force, so that its norm is only computed when gross sliding
    // occurs. A negative threshold is always exceeded.
    const double tangential_force_norm_square = tangential_force.norm_square();
    if (coulomb_threshold < 0. ||
        tangential_force_norm_square > coulomb_threshold * coulomb_threshold)
      {
        const double tangential_force_norm =
          std::sqrt(tangential_force_norm_square);

        // Gross sliding occurs. The tangential displacement and tangential
        // force are limited to Coulomb's criterion
        tangential_force =
          coulomb_threshold *
          (tangential_force / (tangential_force_norm + DBL_MIN));
      }

    // Calculation of torque caused by tangential force (tangential_torque)
    const Tensor<1, 3> normal_cross_tangential_force =
      cross_product_3d(normal_unit_vector, tangential_force);
    particle_one_tangential_torque =
      (0.5 * diameter_one) * normal_cross_tangential_force;
    particle_two_tangential_torque =
      (0.5 * diameter_two) * normal_cross_tangential_force;

    // Rolling resistance torque
    rolling_resistance_torque = calculate_rolling_resistance_torque(
      effective_radius,
      particle_one_properties,
      particle_two_properties,
      rolling_friction_coeff,
      rolling_viscous_damping_coeff,
      dt,
      normal_spring_constant,
      std::abs(normal_force_value),
      normal_unit_vector,
      contact_info.rolling_resistance_spring_torque);
  }

  /**
   * @brief Calculate the particle-particle non-linear contact force and torque
   * based on the updated values in contact_info, with the Hertz contact model.
   *
   * It is the same as the Hertz-Mindlin with limit of the tangential force
   * without the tangential damping force.
   *
   * @param[in,out] contact_info A container that contains the required
   * information for calculation of the contact force for a particle pair in
   * contact.
   * @param[in] normal_relative_velocity_value Normal relative contact velocity.
   * @param[in] normal_unit_vector Contact normal unit vector.
   * @param[in] normal_overlap Contact normal overlap.
   * @param[in] dt DEM time step.
   * @param[in] particle_one_properties Properties of particle one in contact.
   * @param[in] particle_two_properties Properties of particle two in contact.
   * @param[out] normal_force Contact normal force.
   * @param[out] tangential_force Contact tangential force.
   * @param[out] particle_one_tangential_torque Contact tangential torque on
   * particle one.
   * @param[out] particle_two_tangential_torque Contact tangential torque on
   * particle two.
   * @param[out] rolling_resistance_torque Contact rolling resistance torque.
   */
  DEAL_II_ALWAYS_INLINE inline void
  calculate_hertz_contact(
    particle_particle_contact_info &contact_info,
    const Tensor<1, 3> & /*tangential_relative_velocity*/,
    const double                   normal_relative_velocity_value,
    const Tensor<1, 3>            &normal_unit_vector,
    const double                   normal_overlap,
    const double                   dt,
    const ArrayView<const double> &particle_one_properties,
    const ArrayView<const double> &particle_two_properties,
    Tensor<1, 3>                  &normal_force,
    Tensor<1, 3>                  &tangential_force,
    Tensor<1, 3>                  &particle_one_tangential_torque,
    Tensor<1, 3>                  &particle_two_tangential_torque,
    Tensor<1, 3>                  &rolling_resistance_torque)
  {
    // Calculation of effective radius and mass
    auto [effective_radius, effective_mass] =
      find_effective_radius_and_mass(particle_one_properties,
                                     particle_two_properties);

    const unsigned int particle_one_type =
      static_cast<unsigned int>(particle_one_properties[PropertiesIndex::type]);
    const unsigned int particle_two_type =
      static_cast<unsigned int>(particle_two_properties[PropertiesIndex::type]);
    const unsigned int pair_index =
      vec_particle_type_index(particle_one_type, particle_two_type);

    const double youngs_modulus = this->effective_youngs_modulus[pair_index];
    const double shear_modulus  = this->effective_shear_modulus[pair_index];
    const double beta           = this->model_parameter_beta[pair_index];
    const double friction_coeff =
      this->effective_coefficient_of_friction[pair_index];
    const double rolling_viscous_damping_coeff =
      this->effective_rolling_viscous_damping_coefficient[pair_index];
    const double rolling_friction_coeff =
      this->effective_coefficient_of_rolling_friction[pair_index];

    // Get particle diameter references;
    const double &diameter_one = particle_one_properties[PropertiesIndex::dp];
    const double &diameter_two = particle_two_properties[PropertiesIndex::dp];

    // Calculate intermediate model parameters
    const double radius_times_overlap_sqrt =
      sqrt(effective_radius * normal_overlap);
    const double model_parameter_sn =
      2.0 * youngs_modulus * radius_times_overlap_sqrt;

    // Calculate the normal spring constant using the following formula:
    // kn = 4/3 * Ye * sqrt(Re * delta_n)
    // TODO this is 0.666667
    double normal_spring_constant = 0.66665 * model_parameter_sn;

    // Calculate the normal damping constants from the following equation:
    // eta_n = -2 * sqrt(5/6) * beta * sqrt(Sn * me)
    double normal_damping_constant =
      -1.8257 * beta * sqrt(model_parameter_sn * effective_mass);

    // Calculate the tangential spring constant
    // kt = 8 * Ge * sqrt(Re * delta_n)
    double tangential_spring_constant =
      8.0 * shear_modulus * radius_times_overlap_sqrt;

    // Calculation of normal force using spring and dashpot normal constants.
    const double normal_force_value =
      normal_spring_constant * normal_overlap +
      normal_damping_constant * normal_relative_velocity_value;
    normal_force = normal_force_value * normal_unit_vector;

    // Calculation of tangential force using the spring tangential constant.
    tangential_force =
      tangential_spring_constant * contact_info.tangential_displacement;

    double coulomb_threshold = friction_coeff * normal_force_value;

    // Check for gross sliding. The check is done on the squared norm of the
    // tangential force, so that its norm is only computed when gross sliding
    // occurs. A negative threshold is always exceeded.
    const double tangential_force_norm_square = tangential_force.norm_square();
    if (coulomb_threshold < 0. ||
        tangential_force_norm_square > coulomb_threshold * coulomb_threshold)
      {
        const double tangential_force_norm =
          std::sqrt(tangential_force_norm_square);

        // Gross sliding occurs. The tangential displacement and tangential
        // force are limited to Coulomb's criterion
        tangential_force =
          coulomb_threshold *
          (tangential_force / (tangential_force_norm + DBL_MIN));
      }

    // Calculation of torque caused by tangential force (tangential_torque)
    const Tensor<1, 3> normal_cross_tangential_force =
      cross_product_3d(normal_unit_vector, tangential_force);
    particle_one_tangential_torque =
      (0.5 * diameter_one) * normal_cross_tangential_force;
    particle_two_tangential_torque =
      (0.5 * diameter_two) * normal_cross_tangential_force;

    // Rolling resistance torque
    rolling_resistance_torque = calculate_rolling_resistance_torque(
      effective_radius,
      particle_one_properties,
      particle_two_properties,
      rolling_friction_coeff,
      rolling_viscous_damping_coeff,
      dt,
      normal_spring_constant,
      std::abs(normal_force_value),
      normal_unit_vector,
      contact_info.rolling_resistance_spring_torque);
  }
  /**
   * @brief Calculate the particle-particle contact and cohesive forces and
   * contact torque based on the updated values in contact_info, with the JKR
   * cohesive force model.
   *
   * @param[in,out] contact_info A container that contains the required
   * information for calculation of the contact force for a particle pair in
   * contact.
   * @param[in] tangential_relative_velocity Tangential relative velocity.
   * @param[in] normal_relative_velocity_value Normal relative contact velocity.
   * @param[in] normal_unit_vector Contact normal unit vector.
   * @param[in] normal_overlap Contact normal overlap.
   * @param[in] dt DEM time step.
   * @param[in] particle_one_properties Properties of particle one in contact.
   * @param[in] particle_two_properties Properties of particle two in contact.
   * @param[out] normal_force Contact normal force.
   * @param[out] tangential_force Contact tangential force.
   * @param[out] particle_one_tangential_torque Contact tangential torque on
   * particle one.
   * @param[out] particle_two_tangential_torque Contact tangential torque on
   * particle two.
   * @param[out] rolling_resistance_torque Contact rolling resistance torque.
   */
  DEAL_II_ALWAYS_INLINE inline void
  calculate_hertz_JKR_contact(
    particle_particle_contact_info &contact_info,
    const Tensor<1, 3>             &tangential_relative_velocity,
    const double                    normal_relative_velocity_value,
    const Tensor<1, 3>             &normal_unit_vector,
    const double                    normal_overlap,
    const double                    dt,
    const ArrayView<const double>  &particle_one_properties,
    const ArrayView<const double>  &particle_two_properties,
    Tensor<1, 3>                   &normal_force,
    Tensor<1, 3>                   &tangential_force,
    Tensor<1, 3>                   &particle_one_tangential_torque,
    Tensor<1, 3>                   &particle_two_tangential_torque,
    Tensor<1, 3>                   &rolling_resistance_torque)
  {
    // Calculation of effective radius and mass
    auto [effective_radius, effective_mass] =
      find_effective_radius_and_mass(particle_one_properties,
                                     particle_two_properties);

    const unsigned int particle_one_type =
      static_cast<unsigned int>(particle_one_properties[PropertiesIndex::type]);
    const unsigned int particle_two_type =
      static_cast<unsigned int>(particle_two_properties[PropertiesIndex::type]);
    const unsigned int pair_index =
      vec_particle_type_index(particle_one_type, particle_two_type);

    const double youngs_modulus = this->effective_youngs_modulus[pair_index];
    const double shear_modulus  = this->effective_shear_modulus[pair_index];
    const double beta           = this->model_parameter_beta[pair_index];
    const double friction_coeff =
      this->effective_coefficient_of_friction[pair_index];
    const double rolling_viscous_damping_coeff =
      this->effective_rolling_viscous_damping_coefficient[pair_index];
    const double rolling_friction_coeff =
      this->effective_coefficient_of_rolling_friction[pair_index];
    const double surface_energy = this->effective_surface_energy[pair_index];

    // Get particle diameter references;
    const double &diameter_one = particle_one_properties[PropertiesIndex::dp];
    const double &diameter_two = particle_two_properties[PropertiesIndex::dp];

    // Calculate intermediate model parameters
    const double radius_times_overlap_sqrt =
      sqrt(effective_radius * normal_overlap);
    const double model_parameter_sn =
      2.0 * youngs_modulus * radius_times_overlap_sqrt;

    // Calculation of the contact path radius using the Ferrari analytical
    // solution.
    const double c0 =
      Utilities::fixed_power<2>(effective_radius * normal_overlap);
    const double c1 = -2. * Utilities::fixed_power<2>(effective_radius) * M_PI *
                      surface_energy / youngs_modulus;

    const double c2 = -2. * normal_overlap * effective_radius;
    const double P  = -Utilities::fixed_power<2>(c2) / 12. - c0;
    const double Q  = -Utilities::fixed_power<3>(c2) / 108. + c0 * c2 / 3. -
                     Utilities::fixed_power<2>(c1) * 0.125;
    const double root1 =
      0.25 * Utilities::fixed_power<2>(Q) + Utilities::fixed_power<3>(P) / 27.;
    const double U      = std::cbrt(-0.5 * Q + std::sqrt(root1));
    const double s      = -c2 * (5. / 6.) + U - P / (3. * U);
    const double w      = std::sqrt(std::max(1e-16, c2 + 2. * s));
    const double lambda = 0.5 * c1 / w;
    const double root2  = std::max(1e-16, w * w - 4. * (c2 + s + lambda));
    const double a      = 0.5 * (w + std::sqrt(root2));

    // Calculation of the normal damping constant.
    const double normal_damping_constant =
      -1.8257 * beta * sqrt(model_parameter_sn * effective_mass);

    // Calculation of the tangential spring constant
    const double tangential_spring_constant =
      8.0 * radius_times_overlap_sqrt * shear_modulus;
    // Calculation of the tangential damping constant
    const double tangential_damping_constant =
      normal_damping_constant *
      this->tangential_to_normal_damping_ratio[pair_index];

    // Calculation of the normal force coefficient (F_n_JKR) # Eq 20
    const double normal_force_coefficient =
      4. * Utilities::fixed_power<3>(a) / (3. * effective_radius) *
        youngs_modulus -
      std::sqrt(8. * M_PI * surface_energy * youngs_modulus *
                Utilities::fixed_power<3>(a));

    // Calculation of the final normal force vector
    const double normal_force_value =
      normal_force_coefficient +
      normal_damping_constant * normal_relative_velocity_value;
    normal_force = normal_force_value * normal_unit_vector;

    tangential_force =
      tangential_spring_constant * contact_info.tangential_displacement +
      tangential_damping_constant * tangential_relative_velocity;

    // JKR theory says that the coulomb threshold must be modified with the
    // pull-out force.
    const double two_pull_off_force =
      3. * M_PI * surface_energy * effective_radius;

    const double modified_coulomb_threshold =
      (normal_force_coefficient + two_pull_off_force) * friction_coeff;

    // Check for gross sliding on the squared norm of the tangential force, as
    // in the other models.
    const double tangential_force_norm_square = tangential_force.norm_square();
    if (modified_coulomb_threshold < 0. ||
        tangential_force_norm_square >
          modified_coulomb_threshold * modified_coulomb_threshold)
      {
        const double tangential_force_norm =
          std::sqrt(tangential_force_norm_square);

        // Gross sliding occurs. The tangential displacement and tangential
        // force are limited to Coulomb's criterion
        tangential_force =
          modified_coulomb_threshold *
          (tangential_force / (tangential_force_norm + DBL_MIN));
      }

    // Calculation of torque caused by tangential force (tangential_torque)
    const Tensor<1, 3> normal_cross_tangential_force =
      cross_product_3d(normal_unit_vector, tangential_force);
    particle_one_tangential_torque =
      (0.5 * diameter_one) * normal_cross_tangential_force;
    particle_two_tangential_torque =
      (0.5 * diameter_two) * normal_cross_tangential_force;

    // We need to compute the normal spring constant in case if we use the EPSD
    // rolling resistance model.
    double normal_spring_constant = 0.66665 * model_parameter_sn;

    // Rolling resistance torque
    rolling_resistance_torque = calculate_rolling_resistance_torque(
      effective_radius,
      particle_one_properties,
      particle_two_properties,
      rolling_friction_coeff,
      rolling_viscous_damping_coeff,
      dt,
      normal_spring_constant,
      std::abs(normal_force_value),
      normal_unit_vector,
      contact_info.rolling_resistance_spring_torque);
  }
  /**
   * @brief Calculate the particle-particle contact and cohesive forces and
   * contact torque based on the updated values in contact_info, with the DMT
   * cohesive force model.
   *
   * @param[in,out] contact_info A container that contains the required
   * information for calculation of the contact force for a particle pair in
   * contact.
   * @param[in] tangential_relative_velocity Tangential relative velocity.
   * @param[in] normal_relative_velocity_value Normal relative contact velocity.
   * @param[in] normal_unit_vector Contact normal unit vector.
   * @param[in] normal_overlap Contact normal overlap.
   * @param[in] dt DEM time step.
   * @param[in] particle_one_properties Properties of particle one in contact.
   * @param[in] particle_two_properties Properties of particle two in contact.
   * @param[out] normal_force Contact normal force.
   * @param[out] tangential_force Contact tangential force.
   * @param[out] particle_one_tangential_torque Contact tangential torque on
   * particle one.
   * @param[out] particle_two_tangential_torque Contact tangential torque on
   * particle two.
   * @param[out] rolling_resistance_torque Contact rolling resistance torque.
   */
  DEAL_II_ALWAYS_INLINE inline void
  calculate_DMT_contact(particle_particle_contact_info &contact_info,
                        const Tensor<1, 3> &tangential_relative_velocity,
                        const double        normal_relative_velocity_value,
                        const Tensor<1, 3> &normal_unit_vector,
                        const double        normal_overlap,
                        const double        dt,
                        const ArrayView<const double> &particle_one_properties,
                        const ArrayView<const double> &particle_two_properties,
                        Tensor<1, 3>                  &normal_force,
                        Tensor<1, 3>                  &tangential_force,
                        Tensor<1, 3> &particle_one_tangential_torque,
                        Tensor<1, 3> &particle_two_tangential_torque,
                        Tensor<1, 3> &rolling_resistance_torque)
  {
    constexpr double M_2PI = 2. * M_PI;

    // Calculation of effective radius and mass
    auto [effective_radius, effective_mass] =
      find_effective_radius_and_mass(particle_one_properties,
                                     particle_two_properties);

    const unsigned int particle_one_type =
      static_cast<unsigned int>(particle_one_properties[PropertiesIndex::type]);
    const unsigned int particle_two_type =
      static_cast<unsigned int>(particle_two_properties[PropertiesIndex::type]);
    const unsigned int pair_index =
      vec_particle_type_index(particle_one_type, particle_two_type);

    const double surface_energy = this->effective_surface_energy[pair_index];
    const double hamaker_constant =
      this->effective_hamaker_constant[pair_index];

    const double F_po = M_2PI * effective_radius * surface_energy;

    const double delta_0 =
      -std::sqrt(hamaker_constant * effective_radius / (6. * F_po));

    // Cohesive force. This will need to be added to the
    // first vector inside the tuple.
    double cohesive_term;

    // Contact between particles + constant cohesive force.
    if (normal_overlap > 0.)
      {
        cohesive_term = -F_po;

        calculate_hertz_mindlin_limit_overlap_contact(
          contact_info,
          tangential_relative_velocity,
          normal_relative_velocity_value,
          normal_unit_vector,
          normal_overlap,
          dt,
          particle_one_properties,
          particle_two_properties,
          normal_force,
          tangential_force,
          particle_one_tangential_torque,
          particle_two_tangential_torque,
          rolling_resistance_torque);
      }
    // No contact, but still in the constant zone for the cohesive force.
    else if (normal_overlap > delta_0)
      {
        cohesive_term = -F_po;
        contact_info.tangential_displacement.clear();
        contact_info.rolling_resistance_spring_torque.clear();
      }
    // No contact. Particles are far from each other. The cohesive force is not
    // constant. It needs to be computed.
    else
      {
        cohesive_term = -hamaker_constant * effective_radius /
                        (6. * Utilities::fixed_power<2>(normal_overlap));
        contact_info.tangential_displacement.clear();
        contact_info.rolling_resistance_spring_torque.clear();
      }
    normal_force += cohesive_term * normal_unit_vector;
  }

  /**
   * @brief Calculate the displacement that separates two overlapping particles.
   *
   * This "contact force" model is used by the packed insertion method. The
   * displacement is along the contact normal. Its norm is the normal overlap
   * multiplied by the packed particle-particle overlap factor, plus the mean
   * diameter of the two particles multiplied by the packed clearance ratio.
   *
   * @param[in] normal_unit_vector Normal unit contact vector from particle one
   * to particle two.
   * @param[in] normal_overlap Contact normal overlap.
   * @param[in] particle_one_properties Properties of particle one in contact.
   * @param[in] particle_two_properties Properties of particle two in contact.
   * @param[out] normal_displacement Displacement of particle two along the
   * contact normal. Particle one is displaced by its opposite.
   */
  DEAL_II_ALWAYS_INLINE inline void
  calculate_shift_displacement(
    const Tensor<1, 3>            &normal_unit_vector,
    const double                   normal_overlap,
    const ArrayView<const double> &particle_one_properties,
    const ArrayView<const double> &particle_two_properties,
    Tensor<1, 3>                  &normal_displacement)
  {
    const double mean_diameter =
      0.5 * (particle_one_properties[PropertiesIndex::dp] +
             particle_two_properties[PropertiesIndex::dp]);

    normal_displacement =
      (packed_particle_particle_overlap_factor * normal_overlap +
       packed_clearance_ratio * mean_diameter) *
      normal_unit_vector;

    ++this->n_contacts;
  }

  /**
   * @brief Return the index to access the property vectors for a given
   * combination of particle types.
   *
   * @param[in] i First particle type index.
   * @param[in] j Second particle type index.
   * @return index associated with the combinations of particle types.
   */
  DEAL_II_ALWAYS_INLINE inline unsigned int
  vec_particle_type_index(const unsigned int i, const unsigned int j) const
  {
    return i * n_particle_types + j;
  }

  /**
   * @brief Set every container needed to carry the particle-particle force
   * calculation.
   *
   * @param[in] dem_parameters DEM parameters declared in the .prm file.
   */
  void
  set_effective_properties(const DEMSolverParameters<dim> &dem_parameters)
  {
    auto properties = dem_parameters.lagrangian_physical_properties;

    n_particle_types = properties.particle_type_number;
    effective_youngs_modulus.resize(n_particle_types * n_particle_types);
    effective_shear_modulus.resize(n_particle_types * n_particle_types);
    effective_coefficient_of_restitution.resize(n_particle_types *
                                                n_particle_types);
    effective_coefficient_of_friction.resize(n_particle_types *
                                             n_particle_types);
    effective_rolling_viscous_damping_coefficient.resize(n_particle_types *
                                                         n_particle_types);
    effective_coefficient_of_rolling_friction.resize(n_particle_types *
                                                     n_particle_types);
    model_parameter_beta.resize(n_particle_types * n_particle_types);
    tangential_to_normal_damping_ratio.resize(n_particle_types *
                                              n_particle_types);
    effective_surface_energy.resize(n_particle_types * n_particle_types);
    effective_hamaker_constant.resize(n_particle_types * n_particle_types);

    for (unsigned int i = 0; i < n_particle_types; ++i)
      {
        const double youngs_modulus_i =
          properties.youngs_modulus_particle.at(i);
        const double poisson_ratio_i = properties.poisson_ratio_particle.at(i);
        const double restitution_coefficient_i =
          properties.restitution_coefficient_particle.at(i);
        const double friction_coefficient_i =
          properties.friction_coefficient_particle.at(i);
        const double rolling_viscous_damping_coefficient_i =
          properties.rolling_viscous_damping_coefficient_particle.at(i);
        const double rolling_friction_coefficient_i =
          properties.rolling_friction_coefficient_particle.at(i);
        const double surface_energy_i =
          properties.surface_energy_particle.at(i);
        const double hamaker_constant_i =
          properties.hamaker_constant_particle.at(i);

        for (unsigned int j = 0; j < n_particle_types; ++j)
          {
            const unsigned int k = i * n_particle_types + j;

            const double youngs_modulus_j =
              properties.youngs_modulus_particle.at(j);
            const double poisson_ratio_j =
              properties.poisson_ratio_particle.at(j);
            const double restitution_coefficient_j =
              properties.restitution_coefficient_particle.at(j);
            const double friction_coefficient_j =
              properties.friction_coefficient_particle.at(j);
            const double rolling_viscous_damping_coefficient_j =
              properties.rolling_viscous_damping_coefficient_particle.at(j);
            const double rolling_friction_coefficient_j =
              properties.rolling_friction_coefficient_particle.at(j);
            const double surface_energy_j =
              properties.surface_energy_particle.at(j);
            const double hamaker_constant_j =
              properties.hamaker_constant_particle.at(j);

            this->effective_youngs_modulus[k] =
              (youngs_modulus_i * youngs_modulus_j) /
              ((youngs_modulus_j * (1.0 - poisson_ratio_i * poisson_ratio_i)) +
               (youngs_modulus_i * (1.0 - poisson_ratio_j * poisson_ratio_j)) +
               DBL_MIN);

            this->effective_shear_modulus[k] =
              (youngs_modulus_i * youngs_modulus_j) /
              (2.0 * ((youngs_modulus_j * (2.0 - poisson_ratio_i) *
                       (1.0 + poisson_ratio_i)) +
                      (youngs_modulus_i * (2.0 - poisson_ratio_j) *
                       (1.0 + poisson_ratio_j))) +
               DBL_MIN);

            this->effective_coefficient_of_restitution[k] =
              harmonic_mean(restitution_coefficient_i,
                            restitution_coefficient_j);

            this->effective_coefficient_of_friction[k] =
              harmonic_mean(friction_coefficient_i, friction_coefficient_j);

            this->effective_rolling_viscous_damping_coefficient[k] =
              harmonic_mean(rolling_viscous_damping_coefficient_i,
                            rolling_viscous_damping_coefficient_j);

            this->effective_coefficient_of_rolling_friction[k] =
              harmonic_mean(rolling_friction_coefficient_i,
                            rolling_friction_coefficient_j);

            this->effective_surface_energy[k] =
              surface_energy_i + surface_energy_j -
              std::pow(std::sqrt(surface_energy_i) -
                         std::sqrt(surface_energy_j),
                       2);

            this->effective_hamaker_constant[k] =
              0.5 * (hamaker_constant_i + hamaker_constant_j);

            double restitution_coefficient_particle_log =
              std::log(this->effective_coefficient_of_restitution[k]);

            this->model_parameter_beta[k] =
              restitution_coefficient_particle_log /
              sqrt(restitution_coefficient_particle_log *
                     restitution_coefficient_particle_log +
                   9.8696);

            // Ratio of the tangential to the normal damping constants of the
            // Hertz-Mindlin models, sqrt(St / Sn) with St = 8 Ge sqrt(Re dn)
            // and Sn = 2 Ye sqrt(Re dn). It does not depend on the overlap.
            this->tangential_to_normal_damping_ratio[k] =
              sqrt(4. * this->effective_shear_modulus[k] /
                   this->effective_youngs_modulus[k]);
          }
      }
  }

  /**
   * @brief Set every container needed to carry the heat transfer rate
   * calculation.
   *
   * @param[in] dem_parameters DEM parameters declared in the .prm
   * file.
   */
  void
  set_multiphysic_properties(const DEMSolverParameters<dim> &dem_parameters)
  {
    auto properties = dem_parameters.lagrangian_physical_properties;

    n_particle_types = properties.particle_type_number;
    effective_real_youngs_modulus.resize(n_particle_types * n_particle_types);
    equivalent_surface_roughness.resize(n_particle_types * n_particle_types);
    equivalent_surface_slope.resize(n_particle_types * n_particle_types);
    effective_microhardness.resize(n_particle_types * n_particle_types);
    thermal_conductivity_particle.resize(n_particle_types);
    gas_parameter_m.resize(n_particle_types * n_particle_types);
    this->thermal_conductivity_gas = properties.thermal_conductivity_gas;

    for (unsigned int i = 0; i < n_particle_types; ++i)
      {
        const double real_youngs_modulus_i =
          properties.real_youngs_modulus_particle.at(i);
        const double poisson_ratio_i = properties.poisson_ratio_particle.at(i);
        const double surface_roughness_i =
          properties.surface_roughness_particle.at(i);
        const double surface_slope_i = properties.surface_slope_particle.at(i);
        const double microhardness_i = properties.microhardness_particle.at(i);
        const double thermal_accommodation_i =
          properties.thermal_accommodation_particle.at(i);


        this->thermal_conductivity_particle[i] =
          properties.thermal_conductivity_particle.at(i);

        for (unsigned int j = 0; j < n_particle_types; ++j)
          {
            const unsigned int k = i * n_particle_types + j;

            const double real_youngs_modulus_j =
              properties.real_youngs_modulus_particle.at(j);
            const double poisson_ratio_j =
              properties.poisson_ratio_particle.at(j);
            const double surface_roughness_j =
              properties.surface_roughness_particle.at(j);
            const double surface_slope_j =
              properties.surface_slope_particle.at(j);
            const double microhardness_j =
              properties.microhardness_particle.at(j);
            const double thermal_accommodation_j =
              properties.thermal_accommodation_particle.at(j);

            this->effective_real_youngs_modulus[k] =
              (real_youngs_modulus_i * real_youngs_modulus_j) /
              ((real_youngs_modulus_j *
                (1.0 - poisson_ratio_i * poisson_ratio_i)) +
               (real_youngs_modulus_i *
                (1.0 - poisson_ratio_j * poisson_ratio_j)) +
               DBL_MIN);
            this->equivalent_surface_roughness[k] =
              sqrt(surface_roughness_i * surface_roughness_i +
                   surface_roughness_j * surface_roughness_j);
            this->equivalent_surface_slope[k] =
              sqrt(surface_slope_i * surface_slope_i +
                   surface_slope_j * surface_slope_j);
            this->effective_microhardness[k] =
              harmonic_mean(microhardness_i, microhardness_j);
            this->gas_parameter_m[k] =
              ((2. - thermal_accommodation_i) / thermal_accommodation_i +
               (2. - thermal_accommodation_j) / thermal_accommodation_j) *
              (2. * properties.specific_heats_ratio_gas) /
              (1. + properties.specific_heats_ratio_gas) *
              properties.molecular_mean_free_path_gas /
              (properties.dynamic_viscosity_gas * properties.specific_heat_gas /
               properties.thermal_conductivity_gas);
          }
      }
  }

  /**
   * @brief Calculate the force, the torque and the heat transfer rate of a pair
   * of particles in contact, and apply them on its local particles.
   *
   * @tparam contact_type The type of contact.
   *
   * @param[in] particle_one_id Local index of particle one.
   * @param[in] particle_two_id Local index of particle two.
   * @param[in] particle_one_properties Properties of particle one.
   * @param[in] particle_two_properties Properties of particle two.
   * @param[in] contact_vector Vector from the center of particle one to the
   * center of particle two.
   * @param[in] distance_square Square of the distance between the centers of
   * the particles.
   * @param[in] sum_of_radii Sum of the radii of the particles.
   * @param[in] dt DEM time step.
   * @param[in,out] contact_info History of the contact.
   * @param[in,out] particle_one_force Force on particle one.
   * @param[in,out] particle_one_torque Torque on particle one.
   * @param[in,out] contact_outcome Interaction outcomes.
   */
  template <ContactType contact_type>
  DEAL_II_ALWAYS_INLINE inline void
  execute_pair_calculation(
    [[maybe_unused]] const types::particle_index particle_one_id,
    [[maybe_unused]] const types::particle_index particle_two_id,
    const ArrayView<const double>               &particle_one_properties,
    const ArrayView<const double>               &particle_two_properties,
    const Tensor<1, 3>                          &contact_vector,
    const double                                 distance_square,
    const double                                 sum_of_radii,
    const double                                 dt,
    particle_particle_contact_info              &contact_info,
    [[maybe_unused]] Tensor<1, 3>               &particle_one_force,
    [[maybe_unused]] Tensor<1, 3>               &particle_one_torque,
    [[maybe_unused]] ParticleInteractionOutcomes<PropertiesIndex>
      &contact_outcome)
  {
    // Define local variables which will be used within the contact
    // calculation
    Tensor<1, 3> normal_unit_vector;
    Tensor<1, 3> normal_force;
    Tensor<1, 3> tangential_force;
    Tensor<1, 3> particle_one_tangential_torque;
    Tensor<1, 3> particle_two_tangential_torque;
    Tensor<1, 3> rolling_resistance_torque;
    double       normal_relative_velocity_value;
    Tensor<1, 3> tangential_relative_velocity;

    // Calculation of the distance between the centers of the particles
    // and of the normal overlap
    const double distance       = std::sqrt(distance_square);
    const double normal_overlap = sum_of_radii - distance;

    // Update of contact information and calculation of contact force
    // are the same for all local-local and local-ghost contact.
    // However, they are based on particle two for ghost-local periodic
    // contact, where particle one is the ghost particle, so the order
    // of particles given to the function is reversed.
    if constexpr (contact_type == ContactType::local_particle_particle ||
                  contact_type == ContactType::ghost_particle_particle ||
                  contact_type ==
                    ContactType::local_periodic_particle_particle ||
                  contact_type == ContactType::ghost_periodic_particle_particle)
      {
        // Update all the information
        this->update_contact_information(contact_info,
                                         tangential_relative_velocity,
                                         normal_relative_velocity_value,
                                         normal_unit_vector,
                                         particle_one_properties,
                                         particle_two_properties,
                                         contact_vector,
                                         distance,
                                         dt);

        // Calculation of the contact force
        this->calculate_contact(contact_info,
                                tangential_relative_velocity,
                                normal_relative_velocity_value,
                                normal_unit_vector,
                                normal_overlap,
                                dt,
                                particle_one_properties,
                                particle_two_properties,
                                normal_force,
                                tangential_force,
                                particle_one_tangential_torque,
                                particle_two_tangential_torque,
                                rolling_resistance_torque);
      }

    if constexpr (contact_type ==
                  ContactType::ghost_local_periodic_particle_particle)
      {
        // In ghost_local periodic contacts, particle one and two are
        // swapped when calling the update_contact_information and the
        // calculate_contact. This is because the first particle
        // received by these functions
        // should always be a local particle. In this case, since this
        // is a ghost_local container, particle_two is the local
        // particle and particle_one is a ghost particle.
        //  Update all the information
        this->update_contact_information(contact_info,
                                         tangential_relative_velocity,
                                         normal_relative_velocity_value,
                                         normal_unit_vector,
                                         particle_two_properties,
                                         particle_one_properties,
                                         -contact_vector,
                                         distance,
                                         dt);

        // Calculation of the contact force
        this->calculate_contact(contact_info,
                                tangential_relative_velocity,
                                normal_relative_velocity_value,
                                normal_unit_vector,
                                normal_overlap,
                                dt,
                                particle_two_properties,
                                particle_one_properties,
                                normal_force,
                                tangential_force,
                                particle_two_tangential_torque,
                                particle_one_tangential_torque,
                                rolling_resistance_torque);
      }

    // Apply the calculated forces and torques on both particles
    // of the pair for local-local contacts
    if constexpr (contact_type == ContactType::local_particle_particle ||
                  contact_type == ContactType::local_periodic_particle_particle)
      {
        Tensor<1, 3> &particle_two_torque =
          contact_outcome.torque[particle_two_id];
        Tensor<1, 3> &particle_two_force =
          contact_outcome.force[particle_two_id];

        this->apply_force_and_torque_on_local_particles(
          normal_force,
          tangential_force,
          particle_one_tangential_torque,
          particle_two_tangential_torque,
          rolling_resistance_torque,
          particle_one_torque,
          particle_two_torque,
          particle_one_force,
          particle_two_force);
      }

    // Apply the calculated forces and torques only on the local
    // particle of the pair for local-ghost contacts
    if constexpr (contact_type ==
                    ContactType::ghost_periodic_particle_particle ||
                  contact_type == ContactType::ghost_particle_particle)
      {
        this->apply_force_and_torque_on_single_local_particle(
          normal_force,
          tangential_force,
          particle_one_tangential_torque,
          rolling_resistance_torque,
          particle_one_torque,
          particle_one_force);
      }

    // Apply the calculated forces and torques only on the local
    // particle of the pair for ghost-local contacts
    if constexpr (contact_type ==
                  ContactType::ghost_local_periodic_particle_particle)
      {
        Tensor<1, 3> &particle_two_torque =
          contact_outcome.torque[particle_two_id];
        Tensor<1, 3> &particle_two_force =
          contact_outcome.force[particle_two_id];

        this->apply_force_and_torque_on_single_local_particle(
          normal_force,
          tangential_force,
          particle_two_tangential_torque,
          rolling_resistance_torque,
          particle_two_torque,
          particle_two_force);
      }

    if constexpr (DEM::has_thermal_properties<PropertiesIndex>)
      {
        if (normal_overlap > 0)
          {
            const unsigned int particle_one_type = static_cast<unsigned int>(
              particle_one_properties[PropertiesIndex::type]);
            const unsigned int particle_two_type = static_cast<unsigned int>(
              particle_two_properties[PropertiesIndex::type]);
            const unsigned int pair_index =
              vec_particle_type_index(particle_one_type, particle_two_type);
            const double temperature_one =
              particle_one_properties[PropertiesIndex::T];
            const double temperature_two =
              particle_two_properties[PropertiesIndex::T];
            double &particle_one_heat_transfer_rate =
              contact_outcome.heat_transfer_rate[particle_one_id];
            double &particle_two_heat_transfer_rate =
              contact_outcome.heat_transfer_rate[particle_two_id];

            double thermal_conductance;
            calculate_contact_thermal_conductance<contact_type>(
              0.5 * particle_one_properties[PropertiesIndex::dp],
              0.5 * particle_two_properties[PropertiesIndex::dp],
              this->effective_youngs_modulus[pair_index],
              this->effective_real_youngs_modulus[pair_index],
              this->equivalent_surface_roughness[pair_index],
              this->equivalent_surface_slope[pair_index],
              this->effective_microhardness[pair_index],
              this->thermal_conductivity_particle[particle_one_type],
              this->thermal_conductivity_particle[particle_two_type],
              this->thermal_conductivity_gas,
              this->gas_parameter_m[pair_index],
              normal_overlap,
              normal_force.norm(),
              thermal_conductance);

            // Apply the heat transfer to both particles
            // of the pair for local-local contacts
            if constexpr (contact_type ==
                            ContactType::local_particle_particle ||
                          contact_type ==
                            ContactType::local_periodic_particle_particle)
              {
                apply_heat_transfer_on_local_particles(
                  temperature_one,
                  temperature_two,
                  thermal_conductance,
                  particle_one_heat_transfer_rate,
                  particle_two_heat_transfer_rate);
              }

            // Apply the heat transfer only to the local
            // particle of the pair for local-ghost contacts
            if constexpr (contact_type ==
                            ContactType::ghost_periodic_particle_particle ||
                          contact_type == ContactType::ghost_particle_particle)
              {
                apply_heat_transfer_on_single_local_particle(
                  temperature_one,
                  temperature_two,
                  thermal_conductance,
                  particle_one_heat_transfer_rate);
              }

            // Apply the heat transfer only to the local
            // particle of the pair for ghost-local contacts
            if constexpr (contact_type ==
                          ContactType::ghost_local_periodic_particle_particle)
              {
                apply_heat_transfer_on_single_local_particle(
                  temperature_two,
                  temperature_one,
                  thermal_conductance,
                  particle_two_heat_transfer_rate);
              }
          }
      }
  }

  /**
   * @brief Execute the contact calculation step for the periodic
   * particle-particle contacts according to the contact type.
   *
   * @param[in] adjacent_particles_list Container of the adjacent particles of a
   * particle.
   * @param[in] dt DEM time step.
   * @param[in] force_calculation_threshold_distance Minimum overlap at which
   * the contact force is computed.
   * @param[out] contact_outcome Interaction outcomes.
   */
  template <ContactType contact_type, typename ContactInfoContainer>
  inline void
  execute_contact_calculation(
    ContactInfoContainer &adjacent_particles_list,
    const double          dt,
    const double          force_calculation_threshold_distance,
    ParticleInteractionOutcomes<PropertiesIndex> &contact_outcome)
  {
    // No contact calculation if no adjacent particles
    if (adjacent_particles_list.second_particles.empty())
      return;

    // Gather information about particle 1 and set it up. The iterator to
    // particle 1 is shared by all its contacts and stored once in the adjacency
    // value.
    auto particle_one            = adjacent_particles_list.particle_one;
    auto particle_one_properties = particle_one->get_properties();

    types::particle_index particle_one_id = particle_one->get_local_index();
    Tensor<1, 3> &particle_one_torque = contact_outcome.torque[particle_one_id];
    Tensor<1, 3> &particle_one_force  = contact_outcome.force[particle_one_id];

    // Fix particle one location for 2d and 3d
    Point<3> particle_one_location = get_location(particle_one);

    for (auto &&contact_info :
         adjacent_particles_list.second_particles | boost::adaptors::map_values)
      {
        // Getting information (location and properties) of particle 2 in
        // contact with particle 1
        auto particle_two            = contact_info.particle_two;
        auto particle_two_properties = particle_two->get_properties();

        // Get particle 2 periodic location.
        const Point<3> particle_two_location =
          get_periodic_location(particle_two, contact_info.periodic_offset);

        // Calculation of the contact vector from particle one to particle two
        // and of the squared distance between their centers
        const Tensor<1, 3> contact_vector =
          particle_two_location - particle_one_location;
        const double distance_square = contact_vector.norm_square();
        const double sum_of_radii =
          0.5 * (particle_one_properties[PropertiesIndex::dp] +
                 particle_two_properties[PropertiesIndex::dp]);

        // The pair is in contact if its normal overlap, the sum of the radii
        // minus the distance, exceeds the threshold distance. Since this
        // threshold is not positive, the check is done on the squared
        // distance, and the distance is only computed for the pairs in
        // contact.
        const double maximum_contact_distance =
          sum_of_radii - force_calculation_threshold_distance;

        if (distance_square <
            maximum_contact_distance * maximum_contact_distance)
          {
            execute_pair_calculation<contact_type>(
              particle_one_id,
              particle_two->get_local_index(),
              particle_one_properties,
              particle_two_properties,
              contact_vector,
              distance_square,
              sum_of_radii,
              dt,
              contact_info,
              particle_one_force,
              particle_one_torque,
              contact_outcome);
          }
        else
          {
            // If the adjacent pair is not in contact anymore, only the
            // tangential displacement and the rolling resistance spring torque
            // are set to zero. Most of these pairs were not in contact at the
            // previous time step either, so they are only written if they are
            // not already zero.
            if (contact_info.tangential_displacement != Tensor<1, 3>() ||
                contact_info.rolling_resistance_spring_torque != Tensor<1, 3>())
              {
                contact_info.tangential_displacement.clear();
                contact_info.rolling_resistance_spring_torque.clear();
              }
          }
      }
  }

  /**
   * @brief Execute the contact calculation step for the local-local or
   * local-ghost particle-particle contacts.
   *
   * @tparam contact_type The type of contact.
   *
   * @param[in,out] contacts List of the contacts.
   * @param[in] dt DEM time step.
   * @param[in] force_calculation_threshold_distance Minimum overlap at which
   * the contact force is computed.
   * @param[in,out] contact_outcome Interaction outcomes.
   */
  template <ContactType contact_type>
  inline void
  execute_contact_list_calculation(
    ParticleParticleContactList<dim> &contacts,
    const double                      dt,
    const double                      force_calculation_threshold_distance,
    ParticleInteractionOutcomes<PropertiesIndex> &contact_outcome)
  {
    // No contact calculation if there are no pairs
    if (contacts.particle_two.empty())
      return;

    // Only the EPSD rolling resistance model has a history
    constexpr bool has_rolling_history =
      rolling_friction_model ==
      Parameters::Lagrangian::RollingResistanceMethod::epsd;
    if constexpr (has_rolling_history)
      contacts.rolling_resistance_spring_torque.resize(
        contacts.particle_two.size());

    auto &particle_storage = *contacts.particle_storage;

    for (unsigned int i = 0; i < contacts.particle_one.size(); ++i)
      {
        // Gather information about particle 1, which is shared by all its
        // contacts
        const types::particle_index particle_one_id = contacts.particle_one[i];
        const ArrayView<const double> particle_one_properties =
          particle_storage.get_properties(particle_one_id);
        const Point<3> particle_one_location =
          get_location(particle_storage, particle_one_id);
        Tensor<1, 3> particle_one_force =
          contact_outcome.force[particle_one_id];
        Tensor<1, 3> particle_one_torque =
          contact_outcome.torque[particle_one_id];

        for (unsigned int contact = contacts.first_contact[i];
             contact < contacts.first_contact[i + 1];
             ++contact)
          {
            const types::particle_index particle_two_id =
              contacts.particle_two[contact];
            const ArrayView<const double> particle_two_properties =
              particle_storage.get_properties(particle_two_id);

            // Calculation of the contact vector from particle one to particle
            // two and of the squared distance between their centers
            const Tensor<1, 3> contact_vector =
              get_location(particle_storage, particle_two_id) -
              particle_one_location;
            const double distance_square = contact_vector.norm_square();
            const double sum_of_radii =
              0.5 * (particle_one_properties[PropertiesIndex::dp] +
                     particle_two_properties[PropertiesIndex::dp]);

            // As in execute_contact_calculation, the check is done on the
            // squared distance
            const double maximum_contact_distance =
              sum_of_radii - force_calculation_threshold_distance;

            if (distance_square <
                maximum_contact_distance * maximum_contact_distance)
              {
                particle_particle_contact_info contact_info;
                contact_info.tangential_displacement =
                  contacts.tangential_displacement[contact];
                if constexpr (has_rolling_history)
                  contact_info.rolling_resistance_spring_torque =
                    contacts.rolling_resistance_spring_torque[contact];

                execute_pair_calculation<contact_type>(particle_one_id,
                                                       particle_two_id,
                                                       particle_one_properties,
                                                       particle_two_properties,
                                                       contact_vector,
                                                       distance_square,
                                                       sum_of_radii,
                                                       dt,
                                                       contact_info,
                                                       particle_one_force,
                                                       particle_one_torque,
                                                       contact_outcome);

                contacts.contact_status[contact] = ContactStatus::in_contact;
                contacts.tangential_displacement[contact] =
                  contact_info.tangential_displacement;
                if constexpr (has_rolling_history)
                  contacts.rolling_resistance_spring_torque[contact] =
                    contact_info.rolling_resistance_spring_torque;
              }
            else if (contacts.contact_status[contact] ==
                     ContactStatus::in_contact)
              {
                // Forget the history of the contacts that just ended
                contacts.contact_status[contact] = ContactStatus::separated;
                contacts.tangential_displacement[contact].clear();
                if constexpr (has_rolling_history)
                  contacts.rolling_resistance_spring_torque[contact].clear();
              }
          }

        contact_outcome.force[particle_one_id]  = particle_one_force;
        contact_outcome.torque[particle_one_id] = particle_one_torque;
      }
  }

  // Members of the class
  // Contact model parameter. It is calculated in the constructor for
  // different combinations of particle types. For different combinations, a
  // map of map is used to store this variable
  unsigned int        n_particle_types;
  std::vector<double> effective_youngs_modulus;
  std::vector<double> effective_real_youngs_modulus;
  std::vector<double> effective_shear_modulus;
  std::vector<double> effective_coefficient_of_restitution;
  std::vector<double> effective_coefficient_of_friction;
  std::vector<double> effective_rolling_viscous_damping_coefficient;
  std::vector<double> effective_coefficient_of_rolling_friction;
  std::vector<double> effective_surface_energy;
  std::vector<double> effective_hamaker_constant;
  std::vector<double> model_parameter_beta;
  std::vector<double> tangential_to_normal_damping_ratio;
  const double        dmt_cut_off_threshold;
  const double        f_coefficient_epsd;
  const double        packed_particle_particle_overlap_factor;
  const double        packed_clearance_ratio;
  std::vector<double> equivalent_surface_roughness;
  std::vector<double> equivalent_surface_slope;
  std::vector<double> effective_microhardness;
  std::vector<double> thermal_conductivity_particle;
  std::vector<double> gas_parameter_m;
  double              thermal_conductivity_gas;
};

#endif
