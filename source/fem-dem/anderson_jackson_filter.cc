// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/pvd_handler.h>
#include <core/solutions_output.h>
#include <core/utilities.h>

#include <solvers/postprocessors.h>

#include <fem-dem/anderson_jackson_filter.h>

#include <deal.II/base/bounding_box.h>
#include <deal.II/base/exceptions.h>
#include <deal.II/base/index_set.h>
#include <deal.II/base/quadrature.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/utilities.h>

#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/fe_values_extractors.h>

#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/tria.h>

#include <deal.II/numerics/data_component_interpretation.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/vector_tools_mean_value.h>

#include <boost/geometry/algorithms/convert.hpp>
#include <boost/geometry/index/adaptors/query.hpp>
#include <boost/geometry/index/predicates.hpp>
#include <boost/iterator/function_output_iterator.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numbers>
#include <set>
#include <string>

using namespace dealii;
namespace bgi = boost::geometry::index;

namespace
{
  /// Number of points above which a batch is integrated.
  constexpr unsigned int maximum_batch_size = 1024;

  /// Maximum distance between the first points of the cells of a batch,
  /// relative to the support radius. The wider the batch, the more filter
  /// centers are out of reach of some of its points.
  constexpr double maximum_batch_extent = 0.1;

  /// Relative margin added to the size of a cell. The bounding box given by the
  /// mapping can slightly underestimate the extent of a curved cell.
  constexpr double cell_size_margin = 0.01;

  /// Volume of fluid in the kernel, relative to the kernel mass, below which
  /// the filtered velocity and pressure are not defined.
  constexpr double minimum_fluid_fraction = 1e-12;

  /**
   * @brief Radial kernel of unit mass.
   *
   * @tparam dim Number of spatial dimensions.
   *
   * @tparam kernel_type Type of the kernel.
   */
  template <int dim, Parameters::FilterKernelType kernel_type>
  class FilterKernel
  {
  public:
    /**
     * @brief Constructor.
     *
     * @param[in] width Standard deviation of the gaussian kernel or support
     * radius of the other kernels.
     *
     * @param[in] support_radius Radius beyond which the kernel is zero.
     */
    FilterKernel(const double width, const double support_radius)
      : inverse_squared_width(1. / (width * width))
      , normalization(1. / (Utilities::fixed_power<dim>(width) *
                            mass_of_unit_width(support_radius / width)))
    {}

    /**
     * @brief Evaluate the kernel at a point of its support.
     *
     * @param[in] squared_distance Squared distance to the center of the kernel.
     *
     * @return Value of the kernel.
     */
    double
    value(const double squared_distance) const
    {
      if constexpr (kernel_type == Parameters::FilterKernelType::gaussian)
        return normalization *
               std::exp(-0.5 * squared_distance * inverse_squared_width);
      else if constexpr (kernel_type ==
                         Parameters::FilterKernelType::wendland_c2)
        {
          const double q = std::sqrt(squared_distance * inverse_squared_width);
          return normalization * Utilities::fixed_power<4>(1. - q) *
                 (1. + 4. * q);
        }
      else
        return normalization;
    }

  private:
    /**
     * @brief Integrate the kernel of unit width, before its normalization.
     *
     * @param[in] cutoff Support radius of the kernel divided by its width.
     *
     * @return Mass of the kernel over its support.
     */
    static double
    mass_of_unit_width([[maybe_unused]] const double cutoff)
    {
      using std::numbers::pi;
      if constexpr (kernel_type == Parameters::FilterKernelType::gaussian)
        {
          const double tail = std::exp(-0.5 * cutoff * cutoff);
          if constexpr (dim == 2)
            return 2. * pi * (1. - tail);
          else
            return std::pow(2. * pi, 1.5) *
                   (std::erf(cutoff / std::numbers::sqrt2) -
                    std::sqrt(2. / pi) * cutoff * tail);
        }
      else if constexpr (kernel_type ==
                         Parameters::FilterKernelType::wendland_c2)
        return (dim == 2) ? pi / 7. : 2. * pi / 21.;
      else
        return (dim == 2) ? pi : 4. * pi / 3.;
    }

    /// Inverse of the squared width of the kernel.
    const double inverse_squared_width;

    /// Factor that gives a unit mass to the kernel.
    const double normalization;
  };

  /**
   * @brief Find the period of the domain in each periodic direction.
   *
   * It is the distance between two matching faces of the coarse mesh, which
   * every process knows.
   *
   * @tparam dim Number of spatial dimensions.
   *
   * @param[in] triangulation Triangulation.
   *
   * @param[in] periodic_boundaries Pairs of periodic boundaries.
   *
   * @return Periods, keyed by direction.
   */
  template <int dim>
  std::map<unsigned int, double>
  find_periods(const Triangulation<dim>             &triangulation,
               const Parameters::PeriodicBoundaries &periodic_boundaries)
  {
    std::map<unsigned int, double> periods;
    for (const auto &[id, periodic_boundary] : periodic_boundaries)
      {
        const unsigned int direction = periodic_boundary.direction;
        std::vector<GridTools::PeriodicFacePair<
          typename Triangulation<dim>::cell_iterator>>
          face_pairs;
        GridTools::collect_periodic_faces(triangulation,
                                          id,
                                          periodic_boundary.neighbor_id,
                                          direction,
                                          face_pairs);

        // As in the solver, boundaries that are not in the mesh are ignored.
        if (face_pairs.empty())
          continue;

        const auto &pair = face_pairs.front();
        periods[direction] =
          std::abs(pair.cell[1]->face(pair.face_idx[1])->center()[direction] -
                   pair.cell[0]->face(pair.face_idx[0])->center()[direction]);
      }
    return periods;
  }

  /**
   * @brief Return a filter center and its periodic images that are within reach
   * of the domain.
   *
   * If the support radius exceeds the period, a filter center has several
   * images per direction, which periodizes the kernel.
   *
   * @tparam dim Number of spatial dimensions.
   *
   * @param[in] center Filter center.
   *
   * @param[in] periods Periods of the domain, keyed by direction.
   *
   * @param[in] reach Box that contains the points within the support radius of
   * the domain.
   *
   * @return Filter center and its images.
   */
  template <int dim>
  std::vector<Point<dim>>
  compute_periodic_images(const Point<dim>                     &center,
                          const std::map<unsigned int, double> &periods,
                          const BoundingBox<dim>               &reach)
  {
    std::vector<Point<dim>> images = {center};
    for (const auto &[direction, period] : periods)
      {
        const int first_image = static_cast<int>(std::ceil(
          (reach.lower_bound(direction) - center[direction]) / period));
        const int last_image  = static_cast<int>(std::floor(
          (reach.upper_bound(direction) - center[direction]) / period));

        // The images along the previous directions are translated too, to reach
        // the edges and the corners of the domain.
        std::vector<Point<dim>> translated_images;
        for (const Point<dim> &image : images)
          for (int k = first_image; k <= last_image; ++k)
            {
              translated_images.push_back(image);
              translated_images.back()[direction] += k * period;
            }
        images = translated_images;
      }
    return images;
  }
} // namespace

template <int dim>
AndersonJacksonFilter<dim>::AndersonJacksonFilter(
  const Parameters::AndersonJacksonFilter &filter_parameters,
  const DoFHandler<dim>                   &fluid_dof_handler,
  const Mapping<dim>                      &mapping,
  const BoundaryConditions::FluidDynamicsBoundaryConditions<dim>
    &boundary_conditions)
  : filter_parameters(filter_parameters)
  , support_radius(
      filter_parameters.kernel_type == Parameters::FilterKernelType::gaussian ?
        filter_parameters.gaussian_cutoff * filter_parameters.filter_width :
        filter_parameters.filter_width)
  , fluid_dof_handler(fluid_dof_handler)
  , mapping(mapping)
  , boundary_conditions(boundary_conditions)
  , mpi_communicator(fluid_dof_handler.get_mpi_communicator())
  , pcout(std::cout, Utilities::MPI::this_mpi_process(mpi_communicator) == 0)
{}

template <int dim>
void
AndersonJacksonFilter<dim>::apply(
  const GlobalVectorType                         &fluid_solution,
  const std::vector<std::shared_ptr<Shape<dim>>> &solids)
{
  const Triangulation<dim> &triangulation =
    fluid_dof_handler.get_triangulation();
  AssertThrow(triangulation.all_reference_cells_are_hyper_cube(),
              ExcMessage("The Anderson-Jackson filter only supports "
                         "quadrilateral and hexahedral meshes."));
  for (const auto &solid : solids)
    AssertThrow(solid->additional_info_on_shape != "iges",
                ExcMessage("The Anderson-Jackson filter does not support the "
                           "shapes defined by IGES files, which have no inside "
                           "and outside. Use another type of shape."));

  // The filtered fields have the degree of the velocity.
  const FESystem<dim> fe(
    FE_Q<dim>(fluid_dof_handler.get_fe().base_element(0).degree), n_components);
  dof_handler.reinit(triangulation);
  dof_handler.distribute_dofs(fe);
  const IndexSet &locally_owned_dofs = dof_handler.locally_owned_dofs();
  AffineConstraints<double> constraints(
    locally_owned_dofs, DoFTools::extract_locally_relevant_dofs(dof_handler));
  DoFTools::make_hanging_node_constraints(dof_handler, constraints);
  constraints.close();

  // The filter centers are the locally owned nodes, except the hanging nodes,
  // whose values are interpolated.
  const FiniteElement<dim>            &fe_node = fe.base_element(0);
  FEValues<dim>                        fe_values(mapping,
                          fe,
                          Quadrature<dim>(fe_node.get_unit_support_points()),
                          update_quadrature_points);
  std::vector<types::global_dof_index> cell_dofs(fe.n_dofs_per_cell());
  std::vector<bool>       is_visited(locally_owned_dofs.n_elements(), false);
  std::vector<Point<dim>> centers;
  std::vector<CenterDoFs> center_dofs;
  for (const auto &cell : dof_handler.active_cell_iterators())
    {
      if (!cell->is_locally_owned())
        continue;

      fe_values.reinit(cell);
      cell->get_dof_indices(cell_dofs);
      for (unsigned int node = 0; node < fe_node.n_dofs_per_cell(); ++node)
        {
          CenterDoFs dofs;
          for (unsigned int c = 0; c < n_components; ++c)
            dofs[c] = cell_dofs[fe.component_to_system_index(c, node)];

          if (!locally_owned_dofs.is_element(dofs[0]) ||
              constraints.is_constrained(dofs[0]))
            continue;

          const auto index = locally_owned_dofs.index_within_set(dofs[0]);
          if (!is_visited[index])
            {
              is_visited[index] = true;
              centers.push_back(fe_values.quadrature_point(node));
              center_dofs.push_back(dofs);
            }
        }
    }

  statistics = Statistics();
  compute_filtered_fields(compute_moments(fluid_solution, solids, centers),
                          center_dofs,
                          constraints);
  if (filter_parameters.verbosity != Parameters::Verbosity::quiet)
    print_statistics();
}

template <int dim>
std::vector<typename AndersonJacksonFilter<dim>::CenterMoments>
AndersonJacksonFilter<dim>::compute_moments(
  const GlobalVectorType                         &fluid_solution,
  const std::vector<std::shared_ptr<Shape<dim>>> &solids,
  const std::vector<Point<dim>>                  &centers)
{
  // Every process describes its cells with a few boxes, known by all.
  std::vector<BoundingBox<dim>> cell_boxes;
  for (const auto &cell : fluid_dof_handler.active_cell_iterators())
    if (cell->is_locally_owned())
      {
        const BoundingBox<dim> box = mapping.get_bounding_box(cell);
        const auto &[lower, upper] = box.get_boundary_points();
        cell_boxes.push_back(
          box.create_extended(cell_size_margin * lower.distance(upper)));
      }
  std::vector<BoundingBox<dim>> subdomain_boxes;
  if (!cell_boxes.empty())
    subdomain_boxes = extract_rtree_level(pack_rtree(cell_boxes), 1);
  const auto process_tree =
    GridTools::build_global_description_tree(subdomain_boxes, mpi_communicator);

  // Every filter center and its periodic images are sent to the processes that
  // own cells within the support radius, which can include this process.
  const auto       periods = find_periods(fluid_dof_handler.get_triangulation(),
                                    boundary_conditions.periodic_boundaries);
  BoundingBox<dim> domain_box;
  boost::geometry::convert(process_tree.bounds(), domain_box);
  const BoundingBox<dim> reach = domain_box.create_extended(support_radius);
  std::map<unsigned int, std::vector<Point<dim>>>   sent_centers;
  std::map<unsigned int, std::vector<unsigned int>> sent_center_indices;
  for (unsigned int i = 0; i < centers.size(); ++i)
    for (const Point<dim> &image :
         compute_periodic_images(centers[i], periods, reach))
      {
        const BoundingBox<dim> search_box =
          BoundingBox<dim>(image).create_extended(support_radius);
        std::set<unsigned int> processes;
        for (const auto &[box, process] :
             process_tree | bgi::adaptors::queried(bgi::intersects(search_box)))
          if (box.signed_distance(image) < support_radius)
            processes.insert(process);

        for (const unsigned int process : processes)
          {
            sent_centers[process].push_back(image);
            sent_center_indices[process].push_back(i);
          }
      }

  // The moments returned for the centers are the largest messages, and the size
  // of an MPI message is an int.
  std::size_t message_size = 0;
  for (const auto &[process, process_centers] : sent_centers)
    if (process != Utilities::MPI::this_mpi_process(mpi_communicator))
      message_size =
        std::max(message_size, process_centers.size() * sizeof(CenterMoments));
  message_size = Utilities::MPI::max(message_size, mpi_communicator);
  AssertThrow(message_size < std::numeric_limits<int>::max(),
              ExcMessage("The Anderson-Jackson filter must exchange a message "
                         "of " +
                         std::to_string(message_size) +
                         " bytes, above the limit of 2 GB of MPI. Use more "
                         "processes or a smaller filter width."));

  // Moments of the received centers, in the order in which they were received.
  std::map<unsigned int, std::vector<CenterMoments>> partial_moments;
  CenterTree                                         center_tree;
  {
    std::vector<std::pair<Point<dim>, CenterMoments *>> leaves;
    for (const auto &[process, process_centers] :
         Utilities::MPI::some_to_some(mpi_communicator, sent_centers))
      {
        std::vector<CenterMoments> &process_moments = partial_moments[process];
        process_moments.resize(process_centers.size());
        for (unsigned int i = 0; i < process_centers.size(); ++i)
          leaves.emplace_back(process_centers[i], &process_moments[i]);
      }
    center_tree = pack_rtree(leaves);
  }

  switch (filter_parameters.kernel_type)
    {
      case Parameters::FilterKernelType::gaussian:
        integrate_sources<Parameters::FilterKernelType::gaussian>(
          fluid_solution, solids, center_tree);
        break;
      case Parameters::FilterKernelType::spherical:
        integrate_sources<Parameters::FilterKernelType::spherical>(
          fluid_solution, solids, center_tree);
        break;
      case Parameters::FilterKernelType::wendland_c2:
        integrate_sources<Parameters::FilterKernelType::wendland_c2>(
          fluid_solution, solids, center_tree);
        break;
      default:
        AssertThrow(false,
                    ExcMessage("Unhandled FilterKernelType in the "
                               "Anderson-Jackson filter."));
    }

  // The partial moments are returned in the order in which the centers were
  // sent.
  std::vector<CenterMoments> moments(centers.size());
  for (const auto &[process, process_moments] :
       Utilities::MPI::some_to_some(mpi_communicator, partial_moments))
    {
      const std::vector<unsigned int> &indices =
        sent_center_indices.at(process);
      AssertDimension(process_moments.size(), indices.size());
      for (unsigned int i = 0; i < indices.size(); ++i)
        for (unsigned int region = 0; region < 2; ++region)
          moments[indices[i]][region] += process_moments[i][region];
    }
  return moments;
}

template <int dim>
template <Parameters::FilterKernelType kernel_type>
void
AndersonJacksonFilter<dim>::integrate_sources(
  const GlobalVectorType                         &fluid_solution,
  const std::vector<std::shared_ptr<Shape<dim>>> &solids,
  const CenterTree                               &center_tree)
{
  using BoundaryConditions::FluidDynamicsBoundaryType;

  const FilterKernel<dim, kernel_type> kernel(filter_parameters.filter_width,
                                              support_radius);

  const FiniteElement<dim> &fluid_fe = fluid_dof_handler.get_fe();
  const unsigned int n_points_1d = (filter_parameters.quadrature_points > 0) ?
                                     filter_parameters.quadrature_points :
                                     fluid_fe.base_element(0).degree + 1;
  const UpdateFlags  update_flags =
    update_values | update_quadrature_points | update_JxW_values;
  FEValues<dim> uncut_fe_values(mapping,
                                fluid_fe,
                                QGauss<dim>(n_points_1d),
                                update_flags);
  FEValues<dim> cut_fe_values(
    mapping,
    fluid_fe,
    QIterated<dim>(QGauss<1>(n_points_1d),
                   filter_parameters.cut_cell_subdivisions),
    update_flags);
  FEFaceValues<dim> face_fe_values(mapping,
                                   fluid_fe,
                                   QGauss<dim - 1>(n_points_1d),
                                   update_quadrature_points |
                                     update_JxW_values);

  // Velocity, pressure and indicator at the points of a cell or of a face.
  std::vector<Tensor<1, dim>> velocity_values;
  std::vector<double>         pressure_values;
  std::vector<bool>           indicator_values;

  std::array<SourceBatch, 2> batches;
  const auto add_to_batch = [&](const FEValuesBase<dim> &fe_values,
                                const unsigned int       region) {
    SourceBatch      &batch       = batches[region];
    const Point<dim> &first_point = fe_values.quadrature_point(0);
    if (batch.points.size() >= maximum_batch_size ||
        (!batch.points.empty() && batch.points.front().distance(first_point) >
                                    maximum_batch_extent * support_radius))
      integrate_batch(kernel, center_tree, region, batch);

    for (const unsigned int q : fe_values.quadrature_point_indices())
      {
        const double JxW = fe_values.JxW(q);
        Moments      weight;
        weight[kernel_mass_component] = JxW;
        if (indicator_values[q])
          {
            for (int d = 0; d < dim; ++d)
              weight[d] = velocity_values[q][d] * JxW;
            weight[pressure_component]              = pressure_values[q] * JxW;
            weight[fluid_volume_fraction_component] = JxW;
          }
        batch.points.push_back(fe_values.quadrature_point(q));
        batch.weights.push_back(weight);
      }
  };

  std::vector<const Shape<dim> *> cutting_solids;
  for (const auto &cell : fluid_dof_handler.active_cell_iterators())
    {
      if (!cell->is_locally_owned())
        continue;

      // The signed distance to a solid varies by at most the distance between
      // two points. If it is larger than the radius of the ball that encloses
      // the cell, the cell is either outside or inside of the solid.
      const BoundingBox<dim> cell_box = mapping.get_bounding_box(cell);
      const auto &[lower, upper]      = cell_box.get_boundary_points();
      const double cell_radius =
        0.5 * (1. + cell_size_margin) * lower.distance(upper);
      bool is_solid = false;
      cutting_solids.clear();
      for (const auto &solid : solids)
        {
          const double distance = solid->value(cell_box.center());
          if (distance < -cell_radius)
            is_solid = true;
          else if (distance <= cell_radius)
            cutting_solids.push_back(solid.get());
        }
      const bool is_cut = !is_solid && !cutting_solids.empty();
      if (is_solid)
        ++statistics.n_solid_cells;
      else if (is_cut)
        ++statistics.n_cut_cells;
      else
        ++statistics.n_fluid_cells;

      FEValues<dim> &fe_values = is_cut ? cut_fe_values : uncut_fe_values;
      fe_values.reinit(cell);
      const unsigned int n_q_points = fe_values.n_quadrature_points;
      velocity_values.resize(n_q_points);
      pressure_values.resize(n_q_points);
      fe_values[FEValuesExtractors::Vector(0)].get_function_values(
        fluid_solution, velocity_values);
      fe_values[FEValuesExtractors::Scalar(dim)].get_function_values(
        fluid_solution, pressure_values);

      indicator_values.assign(n_q_points, !is_solid);
      if (is_cut)
        for (const Shape<dim> *solid : cutting_solids)
          for (unsigned int q = 0; q < n_q_points; ++q)
            if (solid->value(fe_values.quadrature_point(q)) <= 0.)
              indicator_values[q] = false;
      for (unsigned int q = 0; q < n_q_points; ++q)
        if (!indicator_values[q])
          statistics.solid_volume += fe_values.JxW(q);

      add_to_batch(fe_values, 0);

      // The faces of the periodic boundaries do not truncate the kernel.
      for (const unsigned int f : cell->face_indices())
        {
          if (!cell->at_boundary(f) || cell->has_periodic_neighbor(f))
            continue;

          face_fe_values.reinit(cell, f);
          const unsigned int n_face_q_points =
            face_fe_values.n_quadrature_points;

          // The walls are the boundaries where the velocity is imposed.
          const types::boundary_id id   = cell->face(f)->boundary_id();
          const auto               type = boundary_conditions.type.at(id);
          const bool               has_velocity_function =
            type == FluidDynamicsBoundaryType::function ||
            type == FluidDynamicsBoundaryType::function_weak;
          const bool is_wall =
            has_velocity_function || type == FluidDynamicsBoundaryType::noslip;

          indicator_values.assign(
            n_face_q_points,
            is_wall && filter_parameters.extend_velocity_beyond_walls);
          velocity_values.assign(n_face_q_points, Tensor<1, dim>());
          pressure_values.assign(n_face_q_points, 0.);
          if (has_velocity_function)
            {
              auto &functions =
                *boundary_conditions.navier_stokes_functions.at(id);
              const FluidDynamicsVelocityFunctionDefined<dim> wall_velocity(
                &functions.u, &functions.v, &functions.w);
              for (unsigned int q = 0; q < n_face_q_points; ++q)
                for (int d = 0; d < dim; ++d)
                  velocity_values[q][d] =
                    wall_velocity.value(face_fe_values.quadrature_point(q), d);
            }

          add_to_batch(face_fe_values, 1);
        }
    }

  for (unsigned int region = 0; region < 2; ++region)
    integrate_batch(kernel, center_tree, region, batches[region]);
}

template <int dim>
template <typename KernelType>
void
AndersonJacksonFilter<dim>::integrate_batch(const KernelType  &kernel,
                                            const CenterTree  &center_tree,
                                            const unsigned int region,
                                            SourceBatch       &batch) const
{
  if (batch.points.empty())
    return;

  const BoundingBox<dim> batch_box(batch.points);
  const double squared_support_radius = support_radius * support_radius;
  const auto   add_to_center =
    [&](const std::pair<Point<dim>, CenterMoments *> &center) {
      // The filter centers near the corners of the search box are out of reach
      // of the whole batch.
      const auto &[location, center_moments] = center;
      if (batch_box.signed_distance(location) >= support_radius)
        return;

      Moments moments;
      for (unsigned int q = 0; q < batch.points.size(); ++q)
        {
          const double squared_distance =
            location.distance_square(batch.points[q]);
          if (squared_distance < squared_support_radius)
            moments += kernel.value(squared_distance) * batch.weights[q];
        }
      (*center_moments)[region] += moments;
    };
  center_tree.query(bgi::intersects(batch_box.create_extended(support_radius)),
                    boost::make_function_output_iterator(add_to_center));

  batch.points.clear();
  batch.weights.clear();
}

template <int dim>
void
AndersonJacksonFilter<dim>::compute_filtered_fields(
  const std::vector<CenterMoments> &moments,
  const std::vector<CenterDoFs>    &center_dofs,
  const AffineConstraints<double>  &constraints)
{
  const IndexSet  &locally_owned_dofs = dof_handler.locally_owned_dofs();
  GlobalVectorType owned_fields(locally_owned_dofs, mpi_communicator);
  for (unsigned int i = 0; i < moments.size(); ++i)
    {
      const auto &[cell_moments, boundary_moments] = moments[i];
      const double kernel_mass  = cell_moments[kernel_mass_component];
      const double fluid_volume = cell_moments[fluid_volume_fraction_component];
      const double boundary_weight = boundary_moments[kernel_mass_component];

      // The part of the kernel beyond the boundaries is attributed to each of
      // them in proportion to the integral of the kernel over it. The part
      // beyond the walls is filled with fluid at the velocity of the walls, so
      // that the product of the fluid volume fraction and of the velocity
      // remains the flux of fluid seen by the kernel.
      Moments extended_moments = cell_moments;
      if (boundary_weight > 0.)
        extended_moments +=
          std::max(0., 1. - kernel_mass) / boundary_weight * boundary_moments;
      const double extended_fluid_volume =
        extended_moments[fluid_volume_fraction_component];

      const double solid_volume  = kernel_mass - fluid_volume;
      const double total_volume  = extended_fluid_volume + solid_volume;
      double       normalization = 1.;
      if (total_volume > 0. &&
          (boundary_weight <= 0. || total_volume > 1. ||
           filter_parameters.normalize_at_domain_boundaries))
        normalization = total_volume;

      const double fluid_volume_fraction =
        extended_fluid_volume / normalization;
      std::array<double, n_components> values{};
      if (fluid_volume > minimum_fluid_fraction * kernel_mass)
        {
          for (int d = 0; d < dim; ++d)
            values[d] = extended_moments[d] / extended_fluid_volume;
          values[pressure_component] =
            cell_moments[pressure_component] / fluid_volume;
          values[valid_component] = 1.;
        }
      else
        ++statistics.n_undefined_averages;
      values[fluid_volume_fraction_component] = fluid_volume_fraction;
      values[kernel_mass_component]           = kernel_mass;
      values[solid_volume_fraction_component] = solid_volume / normalization;
      for (unsigned int c = 0; c < n_components; ++c)
        owned_fields(center_dofs[i][c]) = values[c];

      statistics.minimum_kernel_mass =
        std::min(statistics.minimum_kernel_mass, kernel_mass);
      statistics.maximum_kernel_mass =
        std::max(statistics.maximum_kernel_mass, kernel_mass);
      statistics.minimum_fluid_volume_fraction =
        std::min(statistics.minimum_fluid_volume_fraction,
                 fluid_volume_fraction);
      statistics.maximum_fluid_volume_fraction =
        std::max(statistics.maximum_fluid_volume_fraction,
                 fluid_volume_fraction);
    }
  owned_fields.compress(VectorOperation::insert);
  constraints.distribute(owned_fields);
  filtered_fields.reinit(locally_owned_dofs,
                         DoFTools::extract_locally_relevant_dofs(dof_handler),
                         mpi_communicator);
  filtered_fields = owned_fields;

  statistics.n_fluid_cells =
    Utilities::MPI::sum(statistics.n_fluid_cells, mpi_communicator);
  statistics.n_solid_cells =
    Utilities::MPI::sum(statistics.n_solid_cells, mpi_communicator);
  statistics.n_cut_cells =
    Utilities::MPI::sum(statistics.n_cut_cells, mpi_communicator);
  statistics.n_undefined_averages =
    Utilities::MPI::sum(statistics.n_undefined_averages, mpi_communicator);
  statistics.minimum_kernel_mass =
    Utilities::MPI::min(statistics.minimum_kernel_mass, mpi_communicator);
  statistics.maximum_kernel_mass =
    Utilities::MPI::max(statistics.maximum_kernel_mass, mpi_communicator);
  statistics.minimum_fluid_volume_fraction =
    Utilities::MPI::min(statistics.minimum_fluid_volume_fraction,
                        mpi_communicator);
  statistics.maximum_fluid_volume_fraction =
    Utilities::MPI::max(statistics.maximum_fluid_volume_fraction,
                        mpi_communicator);
  statistics.solid_volume =
    Utilities::MPI::sum(statistics.solid_volume, mpi_communicator);
  statistics.solid_volume_fraction_integral =
    GridTools::volume(dof_handler.get_triangulation(), mapping) *
    VectorTools::compute_mean_value(mapping,
                                    dof_handler,
                                    QGauss<dim>(dof_handler.get_fe().degree +
                                                1),
                                    filtered_fields,
                                    solid_volume_fraction_component);
}

template <int dim>
void
AndersonJacksonFilter<dim>::print_statistics() const
{
  announce_string(pcout, "Anderson-Jackson filter");
  pcout << std::scientific << std::setprecision(6);
  pcout << "   Number of fluid, solid and cut cells:  "
        << statistics.n_fluid_cells << " " << statistics.n_solid_cells << " "
        << statistics.n_cut_cells << std::endl;
  pcout << "   Kernel mass (min, max):                "
        << statistics.minimum_kernel_mass << " "
        << statistics.maximum_kernel_mass << std::endl;
  pcout << "   Fluid volume fraction (min, max):      "
        << statistics.minimum_fluid_volume_fraction << " "
        << statistics.maximum_fluid_volume_fraction << std::endl;
  pcout << "   Number of undefined phase averages:    "
        << statistics.n_undefined_averages << std::endl;
  pcout << "   Volume of the solids:                  "
        << statistics.solid_volume << std::endl;
  pcout << "   Integral of the solid volume fraction: "
        << statistics.solid_volume_fraction_integral << std::endl;
}

template <int dim>
void
AndersonJacksonFilter<dim>::write_output(
  const SimulationControl &simulation_control) const
{
  std::vector<std::string> names(dim, "filtered_velocity");
  names.insert(names.end(),
               {"filtered_pressure",
                "fluid_volume_fraction",
                "kernel_mass",
                "solid_volume_fraction",
                "valid"});
  std::vector<DataComponentInterpretation::DataComponentInterpretation>
    interpretation(n_components,
                   DataComponentInterpretation::component_is_scalar);
  std::fill_n(interpretation.begin(),
              dim,
              DataComponentInterpretation::component_is_part_of_vector);

  // The postprocessor is declared before the DataOut object that refers to it.
  const GradientPostprocessor<dim> velocity_gradient;
  DataOut<dim>                     data_out;
  DataOutBase::VtkFlags            flags;
  flags.write_higher_order_cells = dof_handler.get_fe().degree > 1;
  data_out.set_flags(flags);
  data_out.attach_dof_handler(dof_handler);
  data_out.add_data_vector(filtered_fields,
                           names,
                           DataOut<dim>::type_dof_data,
                           interpretation);
  data_out.add_data_vector(filtered_fields, velocity_gradient);
  data_out.build_patches(mapping,
                         simulation_control.get_number_subdivision(),
                         DataOut<dim>::curved_inner_cells);

  PVDHandler pvd_handler;
  write_vtu_and_pvd<dim>(pvd_handler,
                         data_out,
                         simulation_control.get_output_path(),
                         simulation_control.get_output_name() + "_filtered",
                         simulation_control.get_current_time(),
                         simulation_control.get_iteration_number(),
                         simulation_control.get_group_files(),
                         mpi_communicator);
}

template class AndersonJacksonFilter<2>;
template class AndersonJacksonFilter<3>;
