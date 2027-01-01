// SPDX-FileCopyrightText: Copyright (c) 2026-2027 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_particle_particle_contact_list_h
#define lethe_particle_particle_contact_list_h

#include <dem/adaptive_sparse_contacts.h>
#include <dem/contact_type.h>
#include <dem/data_containers.h>

#include <deal.II/base/point.h>
#include <deal.II/base/tensor.h>

#include <deal.II/grid/tria.h>

#include <deal.II/particles/particle_handler.h>

#include <vector>

using namespace dealii;

/**
 * @brief Copy of the locations and indices of the local and ghost particles,
 * grouped by cell.
 *
 * It is made at each contact search and gives the search a direct access to the
 * particles of a cell, without going through the particle iterators.
 *
 * @tparam dim An integer that denotes the number of spatial dimensions.
 */
template <int dim>
struct ParticlesByCell
{
  /**
   * @brief Range of the particles of a cell in the vectors locations,
   * local_indices and ids, with the bounding box of these particles and the
   * mobility status of the cell.
   */
  struct CellParticleRange
  {
    /// Position of the first particle of the cell in the vectors locations,
    /// local_indices and ids
    unsigned int begin = 0;

    /// Position after the last particle of the cell in the same vectors. It is
    /// equal to begin if the cell has no particles
    unsigned int end = 0;

    /// Corners of the smallest box, aligned with the axes, that contains the
    /// centers of all the particles of the cell. The search uses it to skip
    /// the neighbor cells whose particles are all too far
    Point<dim> lower_corner;
    Point<dim> upper_corner;

    /// Whether the cell is mobile for the adaptive sparse contacts. Contacts
    /// between two non-mobile cells are not considered. Always true without
    /// adaptive sparse contacts
    bool is_mobile = true;

    /// Whether the cell is skipped as a main cell, because it is inactive or
    /// advected for the adaptive sparse contacts. Its particles can still be
    /// neighbors of another cell. Always false without adaptive sparse
    /// contacts
    bool is_skipped = false;
  };

  /**
   * @brief Copy the locations and indices of the particles, grouped by cell.
   *
   * @tparam PropertiesIndex Index of the properties used within the
   * ParticleHandler.
   *
   * @param[in] triangulation Triangulation in which the particles are located.
   * @param[in] particle_handler Storage of the particles.
   * @param[in] sparse_contacts_object Mobility status of the cells. It is a
   * null pointer if all the cells are considered mobile: without adaptive
   * sparse contacts, or when the mobility status is not known, i.e., at the
   * first search and, in CFD-DEM, at the first DEM step of each CFD time step.
   */
  template <typename PropertiesIndex>
  void
  gather_particles_within_cells(
    const Triangulation<dim>                           &triangulation,
    const Particles::ParticleHandler<dim>              &particle_handler,
    const AdaptiveSparseContacts<dim, PropertiesIndex> *sparse_contacts_object);

  /// Range of the particles of each cell. The vector has one element per active
  /// cell known by the process (locally owned, ghost and artificial), at the
  /// position cell->active_cell_index(). The range of a cell without particles,
  /// such as an artificial cell, is empty
  std::vector<CellParticleRange> cells;

  /// Location, local index and id of the particles, cell by cell
  std::vector<Point<dim>>            locations;
  std::vector<types::particle_index> local_indices;
  std::vector<types::particle_index> ids;

  /// Property pool of the particle handler, in which the local indices give
  /// the location and properties of the particles
  Particles::PropertyPool<dim> *particle_storage = nullptr;
};

/**
 * @brief Status of a contact candidate at the last calculation of the forces.
 *
 * There is one per contact candidate, so it is stored on one byte. It is not a
 * plain unsigned char, because the compiler must assume that writing one can
 * change any other variable, which slows down the loop over the contacts.
 */
enum class ContactStatus : unsigned char
{
  /// The particles were too far from each other to interact, or the contact
  /// candidate is new. The history of the pair is zero
  not_interacting = 0,
  /// The particles interacted: they overlapped or, with the DMT model, were
  /// close enough for a non-contact force. The history of the pair is zero
  /// without overlap
  interacting = 1
};

/**
 * @brief List of the contact candidates, i.e., the pairs of particles that are
 * potentially in contact until the next contact search.
 *
 * Whether the particles of a contact candidate interact is only known when the
 * forces are calculated, which sets its ContactStatus.
 *
 * The contact candidates of a particle (particle i) are stored one after the
 * other. The contact candidates of particle_i[entry] are at the positions
 * first_contact_candidate[entry] to first_contact_candidate[entry + 1] - 1 of
 * the vectors that have one element per contact candidate, such as particle_j.
 *
 * For instance, if particle 4 is paired with particles 5, 8 and 12, particle 7
 * with particle 9, and particle 9 with particles 10 and 11:
 * @code
 * particle_i              = {4,        7, 9     }
 * first_contact_candidate = {0,        3, 4,    6}
 * particle_j              = {5, 8, 12, 9, 10, 11}
 * @endcode
 *
 * The contact candidates across periodic boundaries are in the same list. For
 * them, particle j is close to the image of particle i located at
 * \f$\mathbf{x}_i - \mathbf{T}\f$, where \f$\mathbf{T}\f$ is the periodic
 * offset. This offset is stored once for all the contact candidates of
 * particle_i[entry], and is zero for those that are not periodic. A particle
 * with contact candidates on both sides of the domain is therefore several
 * times in particle_i, once for each offset, and these entries follow each
 * other.
 *
 * The particles are identified by their local index, which gives a direct
 * access to their location, properties, force and torque. The history of the
 * contacts is stored in separate vectors. Thus, a contact candidate whose
 * particles do not interact only needs the index of particle j and its status
 * at each time step.
 *
 * The local indices change when the particles are sorted into subdomains and
 * cells. The list must be rebuilt before it is used again.
 *
 * @tparam dim An integer that denotes the number of spatial dimensions.
 */
template <int dim>
struct ParticleParticleContactList
{
  /**
   * @brief Rebuild the list with the contact candidates, which are the pairs of
   * particles closer than the neighborhood threshold, and keep the history of
   * the persisting contacts.
   *
   * If a particle i becomes a particle j, or the opposite, the history of
   * their contact changes sign, since the tangential displacement and the
   * rolling resistance spring torque are those of particle i relative to
   * particle j. The history does not depend on the periodic offset, thus it
   * is also kept when a particle of the pair crosses a periodic boundary.
   *
   * @tparam contact_type Type of the contact candidates, either
   * local_particle_particle or ghost_particle_particle. In the latter case,
   * particle i is always the local particle and there is no pair within a cell.
   *
   * @param[in] particles Particles of each cell.
   * @param[in] cells_neighbor_list Vector of vectors, whose first element is a
   * cell and the following ones are its neighbors, grouped by periodic offset.
   * @param[in] neighborhood_threshold_squared Square of the largest distance
   * between the centers of two particles of a pair.
   * @param[in] keep_history Whether the history of the contacts is kept.
   */
  template <ContactType contact_type>
  void
  rebuild(const ParticlesByCell<dim> &particles,
          const typename DEM::dem_data_structures<dim>::cells_neighbor_list
                      &cells_neighbor_list,
          const double neighborhood_threshold_squared,
          const bool   keep_history);

  /**
   * @brief Add a contact candidate, which is not periodic and whose particles
   * interact, at the end of the list.
   *
   * It builds a list from contacts that are already known, such as those of the
   * sharp-immersed boundary particles, without a call to rebuild(). The contact
   * candidates of a particle i must be added one after the other, and
   * particle_storage must be set by the caller.
   *
   * @param[in] index_i Local index of particle i.
   * @param[in] id_i Id of particle i.
   * @param[in] index_j Local index of particle j.
   * @param[in] id_j Id of particle j.
   * @param[in] displacement Tangential displacement of the contact.
   */
  void
  add_contact_candidate(const types::particle_index index_i,
                        const types::particle_index id_i,
                        const types::particle_index index_j,
                        const types::particle_index id_j,
                        const Tensor<1, 3>         &displacement);

  /// Local index of the particles i, i.e., their position in the property
  /// pool, which is valid until the particles are sorted again
  std::vector<types::particle_index> particle_i;

  /// Global id of the particles i, which does not change when the particles
  /// are sorted or change subdomain. It is used to match the contact
  /// candidates of two successive lists
  std::vector<types::particle_index> particle_i_id;

  /// Position of the first contact candidate of each particle i. The last
  /// element is the number of contact candidates
  std::vector<unsigned int> first_contact_candidate = {0};

  /// Periodic offset of the contact candidates of each particle i, to
  /// subtract from its location
  std::vector<Tensor<1, dim>> periodic_offset;

  /// Local index of the particle j of each contact candidate, i.e., its
  /// position in the property pool, which is valid until the particles are
  /// sorted again
  std::vector<types::particle_index> particle_j;

  /// Global id of the particle j of each contact candidate, which does not
  /// change when the particles are sorted or change subdomain. It is used to
  /// match the contact candidates of two successive lists
  std::vector<types::particle_index> particle_j_id;

  /// Status of the contact candidates at the last calculation of the forces.
  /// The history of those that do not interact is zero
  std::vector<ContactStatus> contact_status;

  /// History of the contacts. The rolling resistance spring torque is only
  /// allocated, by the calculation of the forces, for the rolling resistance
  /// models which need it
  std::vector<Tensor<1, 3>> tangential_displacement;
  std::vector<Tensor<1, 3>> rolling_resistance_spring_torque;

  /// Property pool of the particle handler, in which the local indices give
  /// the location and properties of the particles
  Particles::PropertyPool<dim> *particle_storage = nullptr;

private:
  /**
   * @brief Copy the history of the contacts of the previous list that are still
   * contact candidates in this list.
   *
   * @tparam contact_type Type of the contact candidates, either
   * local_particle_particle or ghost_particle_particle.
   *
   * @param[in] previous Previous list.
   */
  template <ContactType contact_type>
  void
  recover_history(const ParticleParticleContactList<dim> &previous);
};

#endif
