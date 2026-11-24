// SPDX-FileCopyrightText: Copyright (c) 2022-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_contact_info_h
#define lethe_contact_info_h

#include <deal.II/base/point.h>
#include <deal.II/base/tensor.h>

#include <deal.II/particles/particle_iterator.h>

using namespace dealii;

/**
 * @brief Handle the information related to the calculation of the
 * particle-particle contact force.
 *
 * Notably it is responsible for storing information that has to be preserved
 * over multiple iterations of a contact, namely everything related to
 * tangential displacements.
 *
 * The iterator to "particle one" is not stored here. Since all the contacts of
 * a given particle one share the same iterator, it is stored only once in the
 * enclosing adjacency container (see data_containers.h) instead of being
 * duplicated in every contact.
 */
template <int dim>
struct particle_particle_contact_info
{
  Particles::ParticleIterator<dim> particle_two;
  Tensor<1, 3>                     tangential_displacement;
  Tensor<1, 3>                     rolling_resistance_spring_torque;
};

/**
 * @brief Derived struct of the base struct particle_particle_contact_info for
 * periodic particle-particle contacts.
 *
 * Adds a translation vector that brings particle_two into contact with
 * particle_one.
 *
 * periodic_offset is also reused by particle_particle_fine_search as a
 * cache of the nearest periodic image found on a previous call: for a
 * persisting contact this translation is re-validated against the pair's
 * current positions rather than recomputed from scratch on every call, since
 * it practically never changes between fine search calls.
 */
template <int dim>
struct periodic_particle_particle_contact_info
  : particle_particle_contact_info<dim>
{
  Tensor<1, dim> periodic_offset;
};

/**
 * @brief Handle the information related to the calculation of the
 * particle-wall contact forces.
 */
template <int dim>
struct particle_wall_contact_info
{
  Particles::ParticleIterator<dim> particle;
  Tensor<1, 3>                     normal_vector;
  Point<3>                         point_on_boundary;
  types::boundary_id               boundary_id;
  Tensor<1, 3>                     tangential_displacement;
  Tensor<1, 3>                     rolling_resistance_spring_torque;
};

/**
 * @brief Handle information related to the calculation of the particle-line
 * contact forces.
 */
template <int dim>
struct particle_line_contact_info
{
  Particles::ParticleIterator<dim> particle;
  Point<3>                         point_one;
  Point<3>                         point_two;
};

/**
 * @brief Handle information related to the calculation of the particle-point
 * contact forces.
 */
template <int dim>
struct particle_point_contact_info
{
  Particles::ParticleIterator<dim> particle;
  Point<3>                         point;
};

/**
 * @brief Handle information related to the cell-line matching.
 */
template <int dim>
struct cell_line_info
{
  typename Triangulation<dim>::active_cell_iterator cell;
  Point<3>                                          point_one;
  Point<3>                                          point_two;
};

/**
 * @brief Handle information related to the cell-point matching.
 */
template <int dim>
struct cell_point_info
{
  typename Triangulation<dim>::active_cell_iterator cell;
  Point<3>                                          point;
};

#endif
