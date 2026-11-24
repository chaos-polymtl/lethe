// SPDX-FileCopyrightText: Copyright (c) 2020-2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#ifndef lethe_manifolds_h
#define lethe_manifolds_h

#include <core/utilities.h>

#include <deal.II/base/parameter_handler.h>

#include <deal.II/distributed/tria_base.h>

#include <deal.II/numerics/data_postprocessor.h>

using namespace dealii;

namespace Parameters
{
  /**
   * @brief Manifolds - This class manages attaching manifolds to
   * faces when a manual attachment is required (for example if the mesh
   * is coming from a GMSH file)
   */
  class Manifolds
  {
  public:
    enum class ManifoldType
    {
      none,
      spherical,
      cylindrical,
      iges,
      step
    };

    // IDs of boundaries to which the manifold will be applied. Each manifold
    // will be stored with its corresponding boundary ID
    std::vector<unsigned int> ids;

    // List of boundary type for each number
    std::vector<ManifoldType> types;

    // Vector containing strings describing the user inserted geometrical
    // characteristics of the manifolds
    std::vector<std::string> manifold_point;
    std::vector<std::string> manifold_direction;

    // File names for cad manifolds
    std::vector<std::string> cad_files;

    // Scale factors applied to the cad manifolds when they are read
    std::vector<double> cad_scale_factors;

    // Number of manifolds subsections. Each manifold description (i.e., type
    // and geometric characteristics) can be associated to more than one
    // boundary ID. Hence, the total number of individual manifolds should be
    // accessed through the size of the manifold description vectors (e.g.,
    // `ids`).
    unsigned int number_of_manifolds_subsections = 0;

    void
    parse_boundary(const ParameterHandler &prm);

    /**
     * @brief Declare the default parameters for one manifold subsection.
     *
     * @param[in,out] prm Parameter handler object.
     * @param[in] i_bc Index of the manifold subsection.
     */
    static void
    declareDefaultEntry(ParameterHandler &prm, unsigned int i_bc);

    /**
     * @brief Declare the manifold parameters.
     *
     * @param[in,out] prm Parameter handler object.
     * @param[in] subsection_max_size Maximum number of manifold subsections to
     * declare.
     */
    void
    declare_parameters(ParameterHandler &prm, unsigned int subsection_max_size);

    /**
     * @brief Parse the manifold parameters.
     *
     * @param[in] prm Parameter handler object.
     */
    void
    parse_parameters(ParameterHandler &prm);
  };
} // namespace Parameters

/**
 * @brief BoundaryPostprocessor Post-processor class used to attach the boundary
 * id to the faces when outputting the surfaces within the domain.
 */
template <int dim>
class BoundaryPostprocessor : public DataPostprocessorScalar<dim>
{
public:
  BoundaryPostprocessor()
    : DataPostprocessorScalar<dim>("boundary_id", update_quadrature_points)
  {}
  virtual void
  evaluate_vector_field(
    const DataPostprocessorInputs::Vector<dim> &input_data,
    std::vector<Vector<double>> &computed_quantities) const override
  {
    auto current_cell = input_data.template get_cell<dim>();

    for (unsigned int p = 0; p < input_data.evaluation_points.size(); ++p)
      {
        unsigned int boundary_id  = 0;
        double       min_distance = DBL_MAX;

        for (const auto face : current_cell->face_indices())
          {
            if (current_cell->face(face)->at_boundary())
              {
                for (const auto vertex :
                     current_cell->face(face)->vertex_indices())
                  {
                    double distance = input_data.evaluation_points[p].distance(
                      current_cell->face(face)->vertex(vertex));
                    if (distance < min_distance)
                      {
                        min_distance = distance;

                        boundary_id = current_cell->face(face)->boundary_id();
                      }
                  }
              }
          }
        computed_quantities[p][0] = boundary_id;
      }
  };

  virtual void
  evaluate_scalar_field(
    const DataPostprocessorInputs::Scalar<dim> &input_data,
    std::vector<Vector<double>> &computed_quantities) const override
  {
    auto current_cell = input_data.template get_cell<dim>();

    for (unsigned int p = 0; p < input_data.evaluation_points.size(); ++p)
      {
        unsigned int boundary_id  = 0;
        double       min_distance = DBL_MAX;

        for (const auto face : current_cell->face_indices())
          {
            if (current_cell->face(face)->at_boundary())
              {
                for (const auto vertex :
                     current_cell->face(face)->vertex_indices())
                  {
                    double distance = input_data.evaluation_points[p].distance(
                      current_cell->face(face)->vertex(vertex));
                    if (distance < min_distance)
                      {
                        min_distance = distance;

                        boundary_id = current_cell->face(face)->boundary_id();
                      }
                  }
              }
          }
        computed_quantities[p][0] = boundary_id;
      }
  }
};


/**
 * @brief Attaches manifold to boundaries of the triangulation
 *
 * @param triangulation The triangulation to manifolds are attached
 *
 * @param manifolds The information about the type of manifolds attached to the faces
 */
template <int dim, int spacedim = dim>
void
attach_manifolds_to_triangulation(
  parallel::DistributedTriangulationBase<dim, spacedim> &triangulation,
  const Parameters::Manifolds                            manifolds);

/**
 * @brief Attaches CAD manifolds using IGES or STEP files to boundaries of the
 * triangulation.
 *
 * This function attaches a CAD manifold to the faces of a triangulation. Note
 * that this only works in 3D.
 *
 * @param triangulation The triangulation to manifolds are attached
 *
 * @param cad_name Filename of the cad file
 *
 * @param manifold_id Identifier of the manifold
 *
 * @param cad_type Type of the CAD file (ManifoldType::iges or
 * ManifoldType::step)
 *
 * @param cad_scale_factor Scale factor applied to the CAD geometry once read.
 * OpenCASCADE reads CAD files in millimeters, hence 1e-3 yields meters.
 */
void
attach_cad_to_manifold(parallel::DistributedTriangulationBase<2> &triangulation,
                       const std::string                         &cad_name,
                       const unsigned int                         manifold_id,
                       const Parameters::Manifolds::ManifoldType  cad_type,
                       const double cad_scale_factor);

void
attach_cad_to_manifold(
  parallel::DistributedTriangulationBase<2, 3> &triangulation,
  const std::string                            &cad_name,
  const unsigned int                            manifold_id,
  const Parameters::Manifolds::ManifoldType     cad_type,
  const double                                  cad_scale_factor);

void
attach_cad_to_manifold(parallel::DistributedTriangulationBase<3> &triangulation,
                       const std::string                         &cad_name,
                       const unsigned int                         manifold_id,
                       const Parameters::Manifolds::ManifoldType  cad_type,
                       const double cad_scale_factor);



#endif
