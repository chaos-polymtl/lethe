// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_cahn_hilliard_boundary_conditions_h
#define lethe_cahn_hilliard_boundary_conditions_h

#include <core/boundary_conditions.h>

#include <deal.II/base/function.h>
#include <deal.II/base/parameter_handler.h>
#include <deal.II/base/parsed_function.h>

#include <map>
#include <memory>
#include <vector>

using namespace dealii;

namespace BoundaryConditions
{
  /// Boundary condition types of the Cahn-Hilliard equations. periodic_neighbor
  /// is not a user choice: it is assigned to the boundary matching a periodic
  /// boundary.
  enum class CahnHilliardBoundaryType
  {
    none,
    noflux,
    dirichlet,
    angle_of_contact,
    free_angle,
    periodic,
    periodic_neighbor
  };

  /// Models of the angle of contact boundary condition of the Cahn-Hilliard
  /// equations. Both impose \f$\nabla \phi \cdot \mathbf{n} = -\cos(\theta)
  /// g\f$ and differ by the norm of the gradient of the phase order \f$g\f$:
  /// geometric uses \f$g = |\nabla \phi|\f$ and wall_energy uses its value for
  /// an interface at equilibrium,
  /// \f$g = (1 - \phi^2) / (\sqrt{2} \varepsilon)\f$.
  enum class CahnHilliardAngleModel
  {
    geometric,
    wall_energy
  };

  /// Boundary condition types of the Cahn-Hilliard equations which can be
  /// selected in the parameter file
  inline const std::vector<CahnHilliardBoundaryType>
    cahn_hilliard_boundary_types = {CahnHilliardBoundaryType::none,
                                    CahnHilliardBoundaryType::noflux,
                                    CahnHilliardBoundaryType::dirichlet,
                                    CahnHilliardBoundaryType::angle_of_contact,
                                    CahnHilliardBoundaryType::free_angle,
                                    CahnHilliardBoundaryType::periodic};

  /**
   * @brief This class manages the functions associated with function-type boundary conditions
   * of the Cahn-Hilliard equations.
   */
  template <int dim>
  class CahnHilliardBoundaryFunctions
  {
  public:
    // Cahn-Hilliard variables
    Functions::ParsedFunction<dim> phi;
    Functions::ParsedFunction<dim> eta;
  };

  /**
   * @brief Manage the boundary conditions for the Cahn-Hilliard solver.
   *
   * It introduces the boundary functions and declares the boundary conditions
   * coherently.
   */
  template <int dim>
  class CahnHilliardBoundaryConditions
    : public BoundaryConditions<CahnHilliardBoundaryType>
  {
  public:
    std::map<types::boundary_id, double>                 angle_of_contact;
    std::map<types::boundary_id, CahnHilliardAngleModel> angle_model;
    std::map<types::boundary_id, double>                 phase_dirichlet_value;
    std::map<types::boundary_id,
             std::shared_ptr<CahnHilliardBoundaryFunctions<dim>>>
      bcFunctions;

    /**
     * @brief Declare the default parameters for one Cahn-Hilliard boundary condition.
     *
     * @param[in, out] prm The parameter handler object.
     * @param[in] default_boundary_id The default mesh boundary id.
     */
    void
    declare_default_entry(ParameterHandler  &prm,
                          types::boundary_id default_boundary_id);

    /**
     * @brief Declare the Cahn-Hilliard boundary condition parameters.
     *
     * @param[in, out] prm The parameter handler object.
     * @param[in] number_of_boundary_conditions The number of boundary
     * conditions to declare.
     */
    void
    declare_parameters(ParameterHandler &prm,
                       unsigned int      number_of_boundary_conditions);

    /**
     * @brief Parse the information for one Cahn-Hilliard boundary condition.
     *
     * @param[in] prm The parameter handler object.
     */
    void
    parse_boundary(ParameterHandler &prm);

    /**
     * @brief Parse the Cahn-Hilliard boundary condition parameters.
     *
     * @param[in] prm The parameter handler object.
     */
    void
    parse_parameters(ParameterHandler &prm);
  };
} // namespace BoundaryConditions


/**
 * @brief Class that implements a boundary conditions for the Cahn-Hilliard equation
 * where the phase and chemical potential are defined using individual
 * functions.
 */
template <int dim>
class CahnHilliardFunctionDefined : public Function<dim>
{
private:
  Functions::ParsedFunction<dim> *phi;

public:
  /**
   * @brief Initialize the Cahn-Hilliard boundary function with its phase field.
   *
   * @param[in] p_phi The parsed function defining the phase field.
   */
  CahnHilliardFunctionDefined(Functions::ParsedFunction<dim> *p_phi)
    : Function<dim>(2)
    , phi(p_phi)
  {}

  /**
   * @brief Calculates the value of a Function-type for the Cahn-Hilliard equations.
   *
   * @param[in] p A point (generally a gauss point)
   * @param[in] component The vector component of the boundary condition (0-x,
   * 1-y and 2-z)
   */
  double
  value(const Point<dim> &p, unsigned int component) const override;
};

#endif
