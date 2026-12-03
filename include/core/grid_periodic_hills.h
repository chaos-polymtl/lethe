// SPDX-FileCopyrightText: Copyright (c) 2020-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_per_hills_grid_h
#define lethe_per_hills_grid_h

#include <deal.II/base/auto_derivative_function.h>
#include <deal.II/base/utilities.h>

#include <deal.II/grid/manifold_lib.h>
#include <deal.II/grid/tria.h>

#include <deal.II/lac/vector.h>

#include <sstream>

using namespace dealii;

/**
 * @brief Class that creates the periodic hills geometry by transforming a
 * hyper_rectangle with the hill_geometry function.
 *
 * It also attaches a manifold to the geometry.
 */

template <int dim, int spacedim>
class GridPeriodicHills
{
public:
  /**
   * @brief Constructor for the PeriodicHillsGrid.
   *
   * @param grid_arguments. A string with 5 parameters
   *  spacing_y : allows to control the shifting of horizontal line [0 - 1]
   *  alpha : allows to elongate while keeping the same flat region [0.5 - 3]
   *  repetitions_x : number of separation of cells in x before refinement
   *  repetitions_y : number of separation of cells in y before refinement
   *  repetitions_z : number of separation of cells in z before refinement
   */
  GridPeriodicHills(const std::string &grid_arguments);

  /**
   * @brief The hill_geometry function calculates all the domain of the geometry with 6
   * polynomials depending the x position.
   *
   * (See Hill Geometry Definition file :
   * https://turbmodels.larc.nasa.gov/Other_LES_Data/2dhill_periodic.html)
   * This code has nondimensionalized geometry, but the coefficients provided
   * need a hill height of 28.
   * This function also does a gradual shifting of the horizontal lines
   * prior to have smaller element on the bottom of the geometry where results
   * are more important.
   *
   * @param p A point in space which will be adapted to the periodic hill geometry
   *
   * @param param Non-linear solver parameters
   *
   */
  Point<spacedim> static hill_geometry(const Point<spacedim> &p,
                                       double                 spacing_y,
                                       double                 alpha);

  /**
   * @brief Generate a hyper_rectangle of the size of the domain and transform
   * it to the hill geometry.
   *
   * It also attaches to all the cells a FunctionManifold built from
   * PeriodicHillsPushForward and PeriodicHillsPullBack.
   *
   * @param triangulation. The triangulation object on which the grid is generated
   */
  void
  make_grid(Triangulation<dim, spacedim> &triangulation);

private:
  std::string grid_arguments;
  double      spacing_y;
  int         repetitions_x;
  int         repetitions_y;
  int         repetitions_z;
  double      alpha;
};

/**
 * @brief Push-forward function of the periodic hills manifold, which maps a
 * point of the hyper_rectangle to the hill geometry.
 *
 * Its gradient is computed by AutoDerivativeFunction (the formula is currently
 * Euler and can be changed, see the AutoDerivativeFunction documentation).
 */
template <int dim, int spacedim>
class PeriodicHillsPushForward : public AutoDerivativeFunction<spacedim>
{
public:
  PeriodicHillsPushForward(double spacing_y, double alpha)
    : AutoDerivativeFunction<spacedim>(1e-6, spacedim)
    , spacing_y(spacing_y)
    , alpha(alpha)
  {}
  /**
   * @brief Map a point of the hyper_rectangle to the corresponding point of the
   * hill geometry with the hill_geometry function.
   *
   * @param p. A point in space
   *
   * @param values. The vector of values which will be calculated at the position p.
   */
  virtual void
  vector_value(const Point<spacedim> &p, Vector<double> &values) const override;

  /**
   * @brief Return one component of the point of the hill geometry corresponding
   * to a point of the hyper_rectangle.
   *
   * This implementation is needed to use the gradient function inherited from
   * AutoDerivativeFunction.
   *
   * @param op. An original point in space
   *
   * @param component. The component of the point (x=0, y=1, z=2)
   */
  virtual double
  value(const Point<spacedim> &p, const unsigned int component) const override;

private:
  double spacing_y;
  double alpha;
};


template <int dim, int spacedim>
class PeriodicHillsPullBack : public AutoDerivativeFunction<spacedim>
{
public:
  PeriodicHillsPullBack(double spacing_y, double alpha)
    : AutoDerivativeFunction<spacedim>(1e-6, spacedim)
    , spacing_y(spacing_y)
    , alpha(alpha)
  {}

  /**
   * \brief Map a point of the hill geometry back to the corresponding point of
   * the hyper_rectangle.
   *
   * This inverse of the hill_geometry transformation is mandatory to use
   * FunctionManifold. First, it finds the minimum value of y at the x position
   * of the point.
   *
   * \param np. A point in space.
   *
   * @param values. The vector of values which will be calculated at the position p.
   */
  virtual void
  vector_value(const Point<spacedim> &np,
               Vector<double>        &values) const override;

  /**
   * @brief Return one component of the point of the hyper_rectangle
   * corresponding to a point of the hill geometry.
   *
   * This implementation is needed to use the gradient function inherited from
   * AutoDerivativeFunction.
   *
   * @param p. An original point in space
   *
   * @param component. The component of the point (x=0, y=1, z=2)
   *
   */
  virtual double
  value(const Point<spacedim> &np, const unsigned int component) const override;

private:
  double spacing_y;
  double alpha;
};



#endif
