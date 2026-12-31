// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_grid_rushton_mixer_h
#define lethe_grid_rushton_mixer_h

#include <deal.II/grid/tria.h>

#include <string>

/**
 * @brief Dimensions of a stirred tank agitated by a Rushton turbine.
 *
 * The tank axis is the z axis, the floor lies at \f$z = 0\f$ and the free
 * surface at \f$z = H\f$.
 */
struct RushtonGeometry
{
  /// Where the lower end of the shaft lies.
  enum class ShaftEnd
  {
    /// The shaft stops at the bottom of the blades.
    impeller,
    /// The shaft goes through the impeller down to the floor.
    floor
  };

  /**
   * @brief Read the dimensions from the grid arguments and check them.
   *
   * The arguments are `name = value` pairs separated by colons, in any order,
   * for example `impeller diameter = 0.5 : number of baffles = 3`. An argument
   * that is not given keeps the proportions of the standard Rushton
   * configuration, relative to the dimensions that are given:
   *
   * | Name                     | Default                                    |
   * |--------------------------|--------------------------------------------|
   * | tank diameter            | \f$T = 1\f$                                |
   * | liquid height            | \f$H = T\f$                                |
   * | impeller diameter        | \f$D = T/3\f$                              |
   * | impeller clearance       | \f$C = T/3\f$, up to the middle of the disc|
   * | number of blades         | 6                                          |
   * | blade length             | \f$D/4\f$                                  |
   * | blade height             | \f$D/5\f$                                  |
   * | blade thickness          | \f$0.03D\f$                                |
   * | disc diameter            | \f$3D/4\f$                                 |
   * | disc thickness           | \f$0.03D\f$                                |
   * | shaft diameter           | \f$0.3D\f$                                 |
   * | shaft end                | impeller (or floor)                        |
   * | number of baffles        | 4 (0 for an unbaffled tank)                |
   * | baffle width             | \f$T/10\f$                                 |
   * | baffle thickness         | \f$T/100\f$                                |
   * | interface diameter       | halfway from the blades to the baffles     |
   * | number of angular cells  | smallest suitable number, at least 20      |
   *
   * @param[in] grid_arguments The grid arguments. An empty string gives the
   * standard configuration.
   */
  explicit RushtonGeometry(const std::string &grid_arguments);

  double       tank_diameter;
  double       liquid_height;
  double       impeller_diameter;
  double       impeller_clearance;
  unsigned int number_of_blades;
  double       blade_length;
  double       blade_height;
  double       blade_thickness;
  double       disc_diameter;
  double       disc_thickness;
  double       shaft_diameter;
  ShaftEnd     shaft_end;
  unsigned int number_of_baffles;
  double       baffle_width;
  double       baffle_thickness;
  double       interface_diameter;
  unsigned int number_of_angular_cells;

  /// @name Radii and heights derived from the dimensions
  /// @{
  double
  tank_radius() const
  {
    return 0.5 * tank_diameter;
  }
  double
  baffle_root_radius() const
  {
    return tank_radius() - baffle_width;
  }
  double
  interface_radius() const
  {
    return 0.5 * interface_diameter;
  }
  double
  blade_tip_radius() const
  {
    return 0.5 * impeller_diameter;
  }
  double
  blade_root_radius() const
  {
    return blade_tip_radius() - blade_length;
  }
  double
  disc_radius() const
  {
    return 0.5 * disc_diameter;
  }
  double
  shaft_radius() const
  {
    return 0.5 * shaft_diameter;
  }
  double
  blade_bottom() const
  {
    return impeller_clearance - 0.5 * blade_height;
  }
  double
  blade_top() const
  {
    return impeller_clearance + 0.5 * blade_height;
  }
  /// @}

private:
  /**
   * @brief Throw if the dimensions do not describe a mixer that can be meshed.
   */
  void
  check() const;
};

/**
 * @brief Generate the rotor or the stator of a stirred tank agitated by a
 * Rushton turbine, for the mortar method.
 *
 * The two parts are separated by a cylindrical mortar interface around the
 * impeller. They must be generated from the same grid arguments, so that the
 * faces of both sides of the interface have the same angles and heights.
 *
 * Each part is a structured grid in \f$(r, \theta, z)\f$ from which the cells
 * of the disc, blades and baffles are left out. To keep the coarsest mesh
 * small while following the actual dimensions, the grid lines are moved:
 * - the angular lines are uniform at the interface, as the mortar method
 *   requires, and gradually meet the sides of the blades and baffles, which
 *   are plates of constant thickness;
 * - the thin layer of cells around the disc widens outside the disc;
 * - the cells grow axially away from the impeller, and the radial lines spread
 *   evenly there.
 *
 * Below a shaft that stops at the impeller, the axis is meshed with a block of
 * hexahedra without a singular line. This block has a flat manifold, as do the
 * sides of the blades and baffles. All the other cells have a cylindrical
 * manifold.
 *
 * The boundary ids before the merge of the two parts are:
 * - rotor: 0 shaft, 1 disc, 2 blades, 3 floor, 4 free surface, 5 interface;
 * - stator: 0 interface, 1 tank wall, 2 baffles, 3 floor, 4 free surface.
 *
 * The merge shifts the ids of the rotor by five.
 *
 * @tparam dim The dimension of the mesh, must be 3.
 * @tparam spacedim The dimension of the space, must be 3.
 */
template <int dim, int spacedim>
class GridRushtonMixer
{
public:
  /**
   * @brief Select the part to generate and read the dimensions of the mixer.
   *
   * @param[in] grid_type Either `rushton_rotor` or `rushton_stator`.
   * @param[in] grid_arguments The dimensions, see RushtonGeometry.
   */
  GridRushtonMixer(const std::string &grid_type,
                   const std::string &grid_arguments);

  /**
   * @brief Generate the mesh, with its boundary ids and manifolds.
   *
   * @param[out] triangulation The triangulation to fill.
   */
  void
  make_grid(dealii::Triangulation<dim, spacedim> &triangulation);

private:
  /// Whether the rotor or the stator is generated
  const bool generate_rotor;

  /// Dimensions of the mixer
  const RushtonGeometry geometry;
};

#endif
