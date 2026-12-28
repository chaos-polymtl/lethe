// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_anderson_jackson_filter_test_utilities_h
#define lethe_anderson_jackson_filter_test_utilities_h

/**
 * @brief Utilities shared by the tests of the Anderson-Jackson filter: a
 * velocity and pressure field to filter and the error of the filtered fields.
 */

// Deal.II includes
#include <deal.II/base/function.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/numbers.h>
#include <deal.II/base/point.h>
#include <deal.II/base/types.h>

#include <deal.II/distributed/tria.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values_extractors.h>
#include <deal.II/fe/mapping_q.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_tools.h>

#include <deal.II/numerics/vector_tools_interpolate.h>

// Lethe
#include <core/fluid_dynamics_boundary_conditions.h>
#include <core/grids.h>
#include <core/vector.h>

#include <fem-dem/anderson_jackson_filter.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <utility>

using namespace dealii;

/**
 * @brief Velocity and pressure on a mesh of the unit square (cube).
 *
 * @tparam dim Number of spatial dimensions.
 */
template <int dim>
struct FluidProblem
{
  /**
   * @brief Constructor.
   *
   * @param[in] n_refinements Number of global refinements of a mesh of 4 cells
   * per direction.
   *
   * @param[in] degree Degree of the velocity, of the pressure and of the
   * mapping.
   *
   * @param[in] field Velocity and pressure.
   *
   * @param[in] is_periodic Make the domain periodic in every direction.
   *
   * @param[in] refined_height Height y below which the cells are refined once
   * more.
   *
   * @param[in] distortion Amplitude of a sinusoidal displacement of the mesh
   * along x, which tilts the faces of the periodic boundaries.
   */
  FluidProblem(const unsigned int   n_refinements,
               const unsigned int   degree,
               const Function<dim> &field,
               const bool           is_periodic,
               const double         refined_height = 0.,
               const double         distortion     = 0.)
    : triangulation(MPI_COMM_WORLD)
    , dof_handler(triangulation)
    , mapping(degree)
  {
    GridGenerator::subdivided_hyper_cube(triangulation, 4, 0., 1., true);
    GridTools::transform(
      [distortion](Point<dim> point) {
        point[0] += distortion * std::sin(2. * numbers::PI * point[1]);
        return point;
      },
      triangulation);
    if (is_periodic)
      for (unsigned int d = 0; std::cmp_less(d, dim); ++d)
        boundary_conditions.periodic_boundaries[2 * d] = {2 * d + 1, d};
    setup_periodic_boundary_conditions(triangulation,
                                       boundary_conditions.periodic_boundaries);
    triangulation.refine_global(n_refinements);
    for (const auto &cell : triangulation.active_cell_iterators())
      if (cell->is_locally_owned() && cell->center()[1] < refined_height)
        cell->set_refine_flag();
    triangulation.execute_coarsening_and_refinement();

    dof_handler.distribute_dofs(
      FESystem<dim>(FE_Q<dim>(degree), dim, FE_Q<dim>(degree), 1));
    solution.reinit(dof_handler.locally_owned_dofs(),
                    DoFTools::extract_locally_relevant_dofs(dof_handler),
                    MPI_COMM_WORLD);

    // The interpolation writes to all the degrees of freedom of the locally
    // owned cells. A deal.II vector must hold them as ghost entries, whereas a
    // Trilinos vector with ghost entries is read-only.
#ifdef LETHE_USE_LDV
    GlobalVectorType interpolated_solution(solution);
#else
    GlobalVectorType interpolated_solution(dof_handler.locally_owned_dofs(),
                                           MPI_COMM_WORLD);
#endif
    VectorTools::interpolate(mapping,
                             dof_handler,
                             field,
                             interpolated_solution);
    solution = interpolated_solution;
    solution.update_ghost_values();
  }

  /// Triangulation of the unit square (cube).
  parallel::distributed::Triangulation<dim> triangulation;

  /// DoFHandler of the velocity and pressure.
  DoFHandler<dim> dof_handler;

  /// Mapping of the triangulation.
  const MappingQ<dim> mapping;

  /// Boundary conditions, which are either periodic or set by the test.
  BoundaryConditions::FluidDynamicsBoundaryConditions<dim> boundary_conditions;

  /// Velocity and pressure, with their ghost values.
  GlobalVectorType solution;
};

/**
 * @brief Return the maximum difference between filtered fields and uniform
 * values, over all the nodes of the mesh.
 *
 * @tparam dim Number of spatial dimensions.
 *
 * @param[in] filter Filter that was applied.
 *
 * @param[in] uniform_values Expected values, keyed by component of the filtered
 * fields.
 *
 * @return Maximum difference.
 */
template <int dim>
double
maximum_error(const AndersonJacksonFilter<dim>     &filter,
              const std::map<unsigned int, double> &uniform_values)
{
  const DoFHandler<dim> &dof_handler = filter.get_dof_handler();
  double                 error       = 0.;
  for (const auto &[component, uniform_value] : uniform_values)
    for (const types::global_dof_index dof :
         DoFTools::extract_dofs(dof_handler,
                                dof_handler.get_fe().component_mask(
                                  FEValuesExtractors::Scalar(component))))
      error =
        std::max(error,
                 std::abs(filter.get_filtered_fields()(dof) - uniform_value));
  return Utilities::MPI::max(error, MPI_COMM_WORLD);
}

#endif
