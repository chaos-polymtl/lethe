// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief Test the normal force of the particle-particle contact of the sharp
 * immersed boundary DEM. Two particles at rest overlap by a known amount
 * delta. Without velocity, the contact force must be the Hertz force of the
 * full overlap, 4/3 E* sqrt(R*) delta^(3/2), along the line joining the
 * particles and pushing them apart.
 *
 * Sphere-sphere: two spheres of different radii, whose line of centers is not
 * aligned with an axis.
 *
 * Sphere-box: a sphere overlaps a face of a box. The force on the sphere must
 * not depend on the order of the two particles, since the distance routine of
 * the sphere is used in both cases and the normal it returns is flipped when
 * the sphere is the second particle.
 *
 * Ellipsoid-ellipsoid: ellipsoids with equal radii are spheres, but use the
 * generic search of the distance and the generic curvature radius. The search
 * must also find a contact far from the origin after the bounding boxes of the
 * particles did not touch at the previous evaluation.
 *
 * Contact radius: by default, it is the curvature radius of the surface. A
 * thickened particle must behave as the particle of the thickened size.
 */

// Deal.II includes
#include <deal.II/base/mpi.h>
#include <deal.II/base/point.h>
#include <deal.II/base/tensor.h>

// Lethe
#include <core/ib_particle.h>
#include <core/parameters.h>
#include <core/tensors_and_points_dimension_manipulation.h>

#include <fem-dem/ib_particles_dem.h>

// Tests
#include <../tests/fem-dem/ib_particles_dem_test_utilities.h>

#include <../tests/tests.h>

#include <cmath>
#include <memory>
#include <vector>

using namespace dealii;

constexpr double dt_dem         = 1e-5;
constexpr double normal_overlap = 1e-3;

// The DEM uses the constant 0.66665 in place of 2/3 in the normal spring
// constant, which differs from the Hertz force by 2.5e-5 in relative terms.
constexpr double hertz_tolerance = 1e-4;

// The generic curvature radius is computed with finite differences.
constexpr double curvature_tolerance = 2e-3;

/**
 * @brief Compute the particle-particle contact force on each particle.
 *
 * @param[in] parameters Parameters of the IB particles.
 * @param[in] particles Particles, at rest.
 *
 * @return The contact force on each particle.
 */
template <int dim>
std::vector<Tensor<1, 3>>
particle_particle_contact_force(
  const std::shared_ptr<Parameters::IBParticles<dim>> &parameters,
  const std::vector<IBParticle<dim>>                  &particles)
{
  IBParticlesDEM<dim> ib_dem;
  ib_dem.initialize(parameters, nullptr, nullptr, MPI_COMM_WORLD, particles);
  ib_dem.update_contact_candidates();

  std::vector<Tensor<1, 3>> force(particles.size());
  std::vector<Tensor<1, 3>> torque(particles.size());
  ib_dem.calculate_pp_contact_force(dt_dem, force, torque);
  return force;
}

/**
 * @brief Hertz normal force between two particles made of the same material,
 * for the overlap normal_overlap.
 *
 * @param[in] particle_one One of the particles, which gives the material.
 * @param[in] radius_one Contact radius of the first particle.
 * @param[in] radius_two Contact radius of the second particle.
 *
 * @return The magnitude of the force.
 */
template <int dim>
double
hertz_force(const IBParticle<dim> &particle_one,
            const double           radius_one,
            const double           radius_two)
{
  const double effective_youngs_modulus =
    particle_one.youngs_modulus /
    (2. * (1. - particle_one.poisson_ratio * particle_one.poisson_ratio));
  const double effective_radius =
    radius_one * radius_two / (radius_one + radius_two);
  return 4. / 3. * effective_youngs_modulus * std::sqrt(effective_radius) *
         std::pow(normal_overlap, 1.5);
}

/**
 * @brief Build a box at rest whose motion is integrated, with the material of
 * the spheres of make_ib_sphere.
 *
 * @param[in] id Identifier of the particle.
 * @param[in] position Position of the center of the box.
 *
 * @return The box, whose half lengths are 0.2, 0.3 and 0.25.
 */
template <int dim>
IBParticle<dim>
make_ib_box(const unsigned int id, const Point<dim> &position)
{
  IBParticle<dim>     particle = make_ib_sphere<dim>(id, 0.1, position);
  std::vector<double> half_lengths{0.2, 0.3, 0.25};
  half_lengths.resize(dim);
  particle.initialize_shape("hyper_rectangle", half_lengths);
  particle.radius = particle.shape->effective_radius;
  particle.set_position(position);
  particle.set_orientation(particle.orientation);
  particle.initialize_previous_solution();
  return particle;
}

template <int dim>
void
test()
{
  const double tolerance = 1e-12;
  auto         parameters =
    make_ib_particles_parameters<dim>((dim == 2) ? "0; 0" : "0; 0; 0");
  // Use the radius of the particles in the Hertz model rather than the
  // curvature of their surface at the contact point.
  parameters->approximate_radius_for_contact = true;

  deallog << "Dimension " << dim << std::endl;

  // Sphere-sphere contact. The distance between the centers is
  // radius_one + radius_two - normal_overlap.
  {
    const double radius_one = 0.1;
    const double radius_two = 0.25;

    // Unit vector from the first sphere to the second one.
    const Tensor<1, dim> direction    = get_pair_direction<dim>();
    const Point<dim>     position_one = get_pair_origin<dim>();
    const Point<dim>     position_two =
      position_one + (radius_one + radius_two - normal_overlap) * direction;

    const std::vector<IBParticle<dim>> particles{
      make_ib_sphere<dim>(0, radius_one, position_one),
      make_ib_sphere<dim>(1, radius_two, position_two)};
    const auto force =
      particle_particle_contact_force<dim>(parameters, particles);

    const Tensor<1, 3> expected_force =
      -hertz_force(particles[0], radius_one, radius_two) *
      tensor_nd_to_3d(direction);

    log_check(
      "Sphere-sphere contact force is the Hertz force of the full overlap",
      (force[0] - expected_force).norm() <
        hertz_tolerance * expected_force.norm());
    log_check("Sphere-sphere contact forces are opposite",
              (force[0] + force[1]).norm() < tolerance * expected_force.norm());
  }

  // Sphere-box contact. The box is centered at the origin and the sphere
  // overlaps its face x = 0.2.
  {
    const double radius = 0.1;
    Point<dim>   sphere_position;
    sphere_position[0] = 0.2 + radius - normal_overlap;

    const auto force_sphere_first = particle_particle_contact_force<dim>(
      parameters,
      {make_ib_sphere<dim>(0, radius, sphere_position),
       make_ib_box<dim>(1, Point<dim>())});
    const std::vector<IBParticle<dim>> box_first{
      make_ib_box<dim>(0, Point<dim>()),
      make_ib_sphere<dim>(1, radius, sphere_position)};
    const auto force_box_first =
      particle_particle_contact_force<dim>(parameters, box_first);

    // The sphere is pushed away from the box, along x.
    Tensor<1, 3> expected_force;
    expected_force[0] =
      hertz_force(box_first[1], box_first[1].radius, box_first[0].radius);

    log_check("Sphere-box contact force is the Hertz force of the full overlap",
              (force_sphere_first[0] - expected_force).norm() <
                hertz_tolerance * expected_force.norm());
    log_check(
      "Sphere-box contact force does not depend on the order of the particles",
      (force_sphere_first[0] - force_box_first[1]).norm() <
          tolerance * expected_force.norm() &&
        (force_sphere_first[1] - force_box_first[0]).norm() <
          tolerance * expected_force.norm());
  }

  // The default contact radius is the curvature radius of the surface.
  const auto default_parameters =
    make_ib_particles_parameters<dim>((dim == 2) ? "0; 0" : "0; 0; 0");
  const Point<dim>     origin    = get_pair_origin<dim>();
  const Tensor<1, dim> direction = get_pair_direction<dim>();
  const Tensor<1, 3>   normal    = tensor_nd_to_3d(direction);

  // Check that the force on the first of two particles is the Hertz force.
  const auto is_hertz_force =
    [&](const std::shared_ptr<Parameters::IBParticles<dim>> &used_parameters,
        const std::vector<IBParticle<dim>>                  &particles,
        const double                                         radius_one,
        const double                                         radius_two,
        const double                                         relative_error) {
      const auto force =
        particle_particle_contact_force<dim>(used_parameters, particles);
      const Tensor<1, 3> expected =
        -hertz_force(particles[0], radius_one, radius_two) * normal;
      return (force[0] - expected).norm() < relative_error * expected.norm();
    };

  // Default contact radius of spheres and of a flat face, whose curvature
  // radius is capped at 100 times the effective radius.
  {
    const double radius_one = 0.1;
    const double radius_two = 0.25;
    log_check("Default contact radius of a sphere is its radius",
              is_hertz_force(default_parameters,
                             {make_ib_sphere<dim>(0, radius_one, origin),
                              make_ib_sphere<dim>(1,
                                                  radius_two,
                                                  origin +
                                                    (radius_one + radius_two -
                                                     normal_overlap) *
                                                      direction)},
                             radius_one,
                             radius_two,
                             hertz_tolerance));

    Point<dim> sphere_position;
    sphere_position[0] = 0.2 + radius_one - normal_overlap;
    const std::vector<IBParticle<dim>> particles{
      make_ib_sphere<dim>(0, radius_one, sphere_position),
      make_ib_box<dim>(1, Point<dim>())};
    const auto force =
      particle_particle_contact_force<dim>(default_parameters, particles);
    Tensor<1, 3> expected;
    expected[0] =
      hertz_force(particles[0], radius_one, 100. * particles[1].radius);
    log_check("Default contact radius of a flat face is capped",
              (force[0] - expected).norm() < hertz_tolerance * expected.norm());
  }

  // Ellipsoids with equal radii.
  {
    const double radius_one = 0.1;
    const double radius_two = 0.25;

    const std::vector<IBParticle<dim>> equal_pair{
      make_ib_ellipsoid<dim>(0, radius_one, origin),
      make_ib_ellipsoid<dim>(1,
                             radius_one,
                             origin +
                               (2. * radius_one - normal_overlap) * direction)};
    const std::vector<IBParticle<dim>> unequal_pair{
      make_ib_ellipsoid<dim>(0, radius_one, origin),
      make_ib_ellipsoid<dim>(
        1,
        radius_two,
        origin + (radius_one + radius_two - normal_overlap) * direction)};

    log_check("Ellipsoid-ellipsoid contact force is the Hertz force",
              is_hertz_force(parameters,
                             equal_pair,
                             equal_pair[0].radius,
                             equal_pair[1].radius,
                             hertz_tolerance));
    log_check(
      "Default contact radius of equal round ellipsoids is their radius",
      is_hertz_force(default_parameters,
                     equal_pair,
                     radius_one,
                     radius_one,
                     curvature_tolerance));
    log_check(
      "Default contact radius of different round ellipsoids is their radius",
      is_hertz_force(default_parameters,
                     unequal_pair,
                     radius_one,
                     radius_two,
                     curvature_tolerance));
  }

  // Layer thickening.
  {
    const double radius_one = 0.1;
    const double radius_two = 0.25;

    bool is_right = true;
    for (const double layer_thickening : {0.01, -0.01})
      {
        std::vector<IBParticle<dim>> particles{
          make_ib_sphere<dim>(0, radius_one - layer_thickening, origin),
          make_ib_sphere<dim>(
            1,
            radius_two - layer_thickening,
            origin + (radius_one + radius_two - normal_overlap) * direction)};
        for (auto &particle : particles)
          particle.set_layer_thickening(layer_thickening);
        for (const auto &used_parameters : {parameters, default_parameters})
          is_right = is_hertz_force(used_parameters,
                                    particles,
                                    radius_one,
                                    radius_two,
                                    hertz_tolerance) &&
                     is_right;
      }
    log_check("Thickened spheres behave as spheres of the thickened radius",
              is_right);

    // The thickening is large enough for the spheres circumscribed to the
    // bounding boxes not to touch without it.
    const double layer_thickening = 0.06;
    log_check(
      "Thickened ellipsoids behave as ellipsoids of the thickened radius",
      is_hertz_force(
        default_parameters,
        {make_ib_ellipsoid<dim>(
           0, radius_one - layer_thickening, origin, layer_thickening),
         make_ib_ellipsoid<dim>(1,
                                radius_one - layer_thickening,
                                origin + (2. * radius_one - normal_overlap) *
                                           direction,
                                layer_thickening)},
        radius_one,
        radius_one,
        curvature_tolerance));
  }

  // No force without overlap.
  {
    const double     radius = 0.1;
    const Point<dim> position_two =
      origin + (2. * radius + normal_overlap) * direction;
    const auto sphere_force = particle_particle_contact_force<dim>(
      parameters,
      {make_ib_sphere<dim>(0, radius, origin),
       make_ib_sphere<dim>(1, radius, position_two)});
    const auto ellipsoid_force = particle_particle_contact_force<dim>(
      parameters,
      {make_ib_ellipsoid<dim>(0, radius, origin),
       make_ib_ellipsoid<dim>(1, radius, position_two)});
    log_check("No force without overlap",
              sphere_force[0].norm() + sphere_force[1].norm() +
                  ellipsoid_force[0].norm() + ellipsoid_force[1].norm() <
                tolerance);
  }

  // Far from the origin, the bounding boxes do not touch at the first
  // evaluation, then the particles overlap.
  {
    const double radius = 1.;
    Point<dim>   center;
    for (int d = 0; d < dim; ++d)
      center[d] = 100.;
    const std::vector<IBParticle<dim>> particles{
      make_ib_ellipsoid<dim>(0, radius, center),
      make_ib_ellipsoid<dim>(1, radius, center + 3.6 * radius * direction)};

    IBParticlesDEM<dim> ib_dem;
    ib_dem.initialize(parameters, nullptr, nullptr, MPI_COMM_WORLD, particles);
    ib_dem.update_contact_candidates();

    std::vector<Tensor<1, 3>> force(particles.size());
    std::vector<Tensor<1, 3>> torque(particles.size());
    ib_dem.calculate_pp_contact_force(dt_dem, force, torque);

    ib_dem.dem_particles[1].set_position(
      center + (2. * radius - normal_overlap) * direction);
    ib_dem.calculate_pp_contact_force(dt_dem, force, torque);

    const Tensor<1, 3> expected =
      -hertz_force(particles[0], particles[0].radius, particles[1].radius) *
      normal;
    log_check("Contact is found far from the origin after a miss",
              (force[0] - expected).norm() < hertz_tolerance * expected.norm());
  }
}

int
main(int argc, char *argv[])
{
  try
    {
      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
      initlog();
      test<2>();
      test<3>();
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
