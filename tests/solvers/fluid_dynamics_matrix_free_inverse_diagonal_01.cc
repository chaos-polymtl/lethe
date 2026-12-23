// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @brief This code tests the inverse diagonal of the matrix-free Navier-Stokes
 * Jacobian, which is used by the multigrid smoothers. The diagonal is computed
 * with sum factorization on the cells without constraints and with the generic
 * algorithm of deal.II on the others.
 *
 * It is compared with the diagonal extracted from the operator itself, by
 * applying it to every unit vector. The meshes are deformed, locally refined
 * and periodic in the x direction, with a Dirichlet condition on one wall, so
 * that both algorithms are used. The second mesh is a single cell wide in the
 * periodic direction: the same DoF then appears twice in a cell.
 */

// Deal.II includes
#include <deal.II/base/function.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/parameter_handler.h>
#include <deal.II/base/quadrature_lib.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/mapping_q.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/tria.h>

#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/la_parallel_vector.h>

#include <deal.II/numerics/vector_tools.h>

// Lethe
#include <core/fluid_dynamics_boundary_conditions.h>
#include <core/parameters.h>
#include <core/simulation_control.h>

#include <solvers/fluid_dynamics_matrix_free_operators.h>
#include <solvers/physical_properties_manager.h>

// Tests
#include <../tests/tests.h>

// Standard library
#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <utility>

/// Polynomial degree of the velocity and of the pressure.
constexpr unsigned int fe_degree = 2;

/// Tolerance on the relative difference between two diagonal entries. They only
/// differ by round-off.
constexpr double relative_tolerance = 1e-9;

/**
 * @brief Velocity and pressure of the linearization point.
 *
 * @tparam dim Number of spatial dimensions.
 */
template <int dim>
class LinearizationPoint : public Function<dim>
{
public:
  LinearizationPoint()
    : Function<dim>(dim + 1)
  {}

  /**
   * @brief Evaluate one component at a point.
   *
   * @param[in] p Point at which the function is evaluated.
   * @param[in] component Velocity component, or dim for the pressure.
   *
   * @return Value of the component.
   */
  double
  value(const Point<dim> &p, const unsigned int component) const override
  {
    const double x = p[0];
    const double y = p[1];

    if (component == 0)
      return -(1. + y);
    if (component == 1)
      return 0.5 + x;
    if (dim == 3 && component == 2)
      return -(0.5 + y);
    return 0.;
  }
};

/**
 * @brief Compare the inverse diagonal of an operator with the one extracted
 * from its application to the unit vectors.
 *
 * @tparam dim Number of spatial dimensions.
 *
 * @param[in] name Name of the case, printed in the output.
 * @param[in] n_cells_x Number of coarse cells in the periodic direction.
 * @param[in] stabilization Stabilization of the operator.
 */
template <int dim>
void
test(const std::string                                         &name,
     const unsigned int                                         n_cells_x,
     const Parameters::Stabilization::NavierStokesStabilization stabilization)
{
  // Colorized box, periodic in x, with one refined coarse cell and a smooth
  // deformation that vanishes on the boundary
  Triangulation<dim>        triangulation;
  std::vector<unsigned int> repetitions(dim, 2);
  repetitions[0] = n_cells_x;
  Point<dim> upper_corner;
  for (unsigned int d = 0; std::cmp_less(d, dim); ++d)
    upper_corner[d] = 0.5 * repetitions[d];
  GridGenerator::subdivided_hyper_rectangle(
    triangulation, repetitions, Point<dim>(), upper_corner, true);

  std::vector<
    GridTools::PeriodicFacePair<typename Triangulation<dim>::cell_iterator>>
    periodic_faces;
  GridTools::collect_periodic_faces(triangulation, 0, 1, 0, periodic_faces);
  triangulation.add_periodicity(periodic_faces);

  triangulation.begin_active()->set_refine_flag();
  triangulation.execute_coarsening_and_refinement();

  GridTools::transform(
    [&](const Point<dim> &p) {
      double bump = 0.1;
      for (unsigned int d = 0; std::cmp_less(d, dim); ++d)
        bump *= std::sin(numbers::PI * p[d] / upper_corner[d]);
      Point<dim> deformed = p;
      for (unsigned int d = 0; std::cmp_less(d, dim); ++d)
        deformed[d] += bump / (d + 1.);
      return deformed;
    },
    triangulation);

  DoFHandler<dim> dof_handler(triangulation);
  dof_handler.distribute_dofs(FESystem<dim>(FE_Q<dim>(fe_degree), dim + 1));

  const MappingQ<dim> mapping(1);

  AffineConstraints<double> constraints;
  DoFTools::make_hanging_node_constraints(dof_handler, constraints);
  DoFTools::make_periodicity_constraints(dof_handler, 0, 1, 0, constraints);
  ComponentMask velocity_mask(dim + 1, true);
  velocity_mask.set(dim, false);
  VectorTools::interpolate_boundary_values(mapping,
                                           dof_handler,
                                           2,
                                           Functions::ZeroFunction<dim>(dim +
                                                                        1),
                                           constraints,
                                           velocity_mask);
  constraints.close();

  ParameterHandler prm;
  Parameters::SimulationControl::declare_parameters(prm);
  Parameters::SimulationControl simulation_control_parameters;
  simulation_control_parameters.parse_parameters(prm);
  simulation_control_parameters.method =
    Parameters::SimulationControl::TimeSteppingMethod::steady;
  const std::shared_ptr<SimulationControl> simulation_control =
    std::make_shared<SimulationControlSteady>(simulation_control_parameters);

  Parameters::PhysicalProperties physical_properties;
  physical_properties.fluids.resize(1);
  physical_properties.number_of_fluids = 1;
  physical_properties.fluids[0].rheological_model =
    Parameters::Material::RheologicalModel::newtonian;
  physical_properties.fluids[0].kinematic_viscosity = 0.1;
  physical_properties.fluids[0].density_model =
    Parameters::Material::DensityModel::constant;
  physical_properties.number_of_solids                = 0;
  physical_properties.number_of_material_interactions = 0;
  const auto properties_manager = std::make_shared<PhysicalPropertiesManager>();
  properties_manager->initialize(physical_properties);

  BoundaryConditions::FluidDynamicsBoundaryConditions<dim> boundary_conditions;
  for (types::boundary_id id = 0; std::cmp_less(id, 2 * dim); ++id)
    {
      boundary_conditions.type[id] =
        BoundaryConditions::FluidDynamicsBoundaryType::none;
      boundary_conditions.beta[id] = 0.;
    }
  boundary_conditions.number_of_boundary_conditions = 2 * dim;
  boundary_conditions.fix_pressure_constant         = false;

  NavierStokesStabilizedOperator<dim, double> jacobian;
  jacobian.reinit(mapping,
                  dof_handler,
                  constraints,
                  QGauss<dim>(fe_degree + 1),
                  std::shared_ptr<Function<dim>>(),
                  Parameters::VelocitySource(),
                  properties_manager,
                  stabilization,
                  numbers::invalid_unsigned_int,
                  simulation_control,
                  boundary_conditions,
                  false,
                  false,
                  false);

  LinearAlgebra::distributed::Vector<double> linearization_point;
  jacobian.initialize_dof_vector(linearization_point);
  VectorTools::interpolate(mapping,
                           dof_handler,
                           LinearizationPoint<dim>(),
                           linearization_point);
  constraints.distribute(linearization_point);
  linearization_point.update_ghost_values();
  jacobian.evaluate_non_linear_term_and_calculate_tau(linearization_point);

  LinearAlgebra::distributed::Vector<double> inverse_diagonal;
  jacobian.compute_inverse_diagonal(inverse_diagonal);

  LinearAlgebra::distributed::Vector<double> unit_vector;
  LinearAlgebra::distributed::Vector<double> column;
  jacobian.initialize_dof_vector(unit_vector);
  jacobian.initialize_dof_vector(column);

  double maximum_difference = 0.;
  for (types::global_dof_index i = 0; i < dof_handler.n_dofs(); ++i)
    {
      unit_vector    = 0.;
      unit_vector(i) = 1.;
      jacobian.vmult(column, unit_vector);
      maximum_difference =
        std::max(maximum_difference,
                 std::abs(inverse_diagonal(i) * column(i) - 1.));
    }

  deallog << dim << "D " << name << ": "
          << (maximum_difference < relative_tolerance ? "true" : "false")
          << std::endl;
}

/**
 * @brief Test the stabilizations and the meshes.
 *
 * @tparam dim Number of spatial dimensions.
 */
template <int dim>
void
test_all()
{
  using Stabilization = Parameters::Stabilization::NavierStokesStabilization;

  test<dim>("SUPG/PSPG", 4, Stabilization::pspg_supg);
  test<dim>("GLS", 4, Stabilization::gls);
  test<dim>("SUPG/PSPG, one periodic cell", 1, Stabilization::pspg_supg);
}

int
main(int argc, char *argv[])
{
  try
    {
      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
      initlog();
      deallog << "The inverse diagonal matches the operator" << std::endl;
      test_all<2>();
      test_all<3>();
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
