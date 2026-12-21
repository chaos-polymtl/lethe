// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

#include <core/vector.h>

#include <solvers/postprocessing_probes.h>

#include <ranges>

template <int dim>
PostprocessingProbes<dim>::PostprocessingProbes(
  std::shared_ptr<SimulationControl> &simulation_control,
  const Parameters::PostProcessing<dim>::ProbingPoints
                              &probing_points_parameters,
  const unsigned int           output_frequency,
  const Parameters::Verbosity &verbosity)
  : simulation_control(simulation_control)
  , probing_points_parameters(probing_points_parameters)
  , output_frequency(output_frequency)
  , output_folder(simulation_control->get_output_path())
  , verbosity(verbosity)
  , probe_tables(Utilities::MPI::this_mpi_process(MPI_COMM_WORLD) == 0 ?
                   probing_points_parameters.number_of_probing_points :
                   0)
{
  // Initialize time column for all tables
  for (auto &current_table : probe_tables)
    {
      current_table.declare_column("time");
      current_table.set_precision("time", table_precision);
      current_table.set_scientific("time", true);
    }

  // Get all variable with probes
  auto keys_range =
    std::views::keys(probing_points_parameters.probing_points_per_variable);

  // Loop over all variables with probes to declare table columns and format
  // them. Also, add remote point evaluator to map.
  for (auto variable_it = keys_range.begin(); variable_it != keys_range.end();
       ++variable_it)
    {
      if (!probe_tables.empty())
        prepare_probe_tables(*variable_it);
      remote_point_evaluators.try_emplace(*variable_it);
    }
};

template <int dim>
template <typename VectorType>
void
PostprocessingProbes<dim>::postprocess_probes(
  const Mapping<dim>       &mapping,
  const DoFHandler<dim>    &dof_handler,
  const VectorType         &present_solution,
  const Variable            variable,
  const ConditionalOStream &pcout,
  std::vector<double>      &evaluated_scalar_values)
{
  const auto &probing_points_of_the_variable =
    probing_points_parameters.probing_points_per_variable.at(variable);

  // Some scalar field solutions are not contiguous with the solution vector.
  // We identify here the correct component of the solution vector.
  const unsigned int first_selected_component =
    (variable == Variable::pressure)                         ? dim :
    (variable == Variable::chemical_potential_cahn_hilliard) ? 1 :
                                                               0;
  evaluate_values_at_points(mapping,
                            dof_handler,
                            present_solution,
                            probing_points_of_the_variable.points,
                            remote_point_evaluators.at(variable),
                            evaluated_scalar_values,
                            first_selected_component);

  // Point evaluation is collective, but only rank zero writes the history.
  if (probe_tables.empty())
    return;

  // Get variable strings
  const std::string variable_name = get_variable_string(variable);
  const std::string column_name =
    get_variable_string_with_underscores(variable);

  const double current_time = simulation_control->get_current_time();

  if (verbosity == Parameters::Verbosity::verbose)
    announce_string(pcout, variable_name + " probes");

  // For each probing point fill the correct table
  for (unsigned int i = 0; i < probing_points_of_the_variable.ids.size(); ++i)
    {
      // Get ID of the probe
      const unsigned int &id = probing_points_of_the_variable.ids[i];

      const std::string &table_name =
        probing_points_parameters.probing_points_output_names[id];
      const double &evaluated_value = evaluated_scalar_values[i];

      // Console output
      if (verbosity == Parameters::Verbosity::verbose)
        {
          pcout << "At probe " << id << " ("
                << Patterns::Tools::Convert<Point<dim>>::to_string(
                     probing_points_of_the_variable.points[i])
                << ") - " << table_name << std::endl;
          pcout << " Evaluated " << variable_name
                << " value: " << evaluated_value << std::endl;
        }

      // Access the table associated with the probe
      TableHandler &current_table = probe_tables[id];

      // Add entries to table
      if (!check_if_table_contains_current_time(id))
        current_table.add_value("time", current_time);
      current_table.add_value(column_name, evaluated_value);
    }
}

template void
PostprocessingProbes<2>::postprocess_probes(
  const Mapping<2>         &mapping,
  const DoFHandler<2>      &dof_handler,
  const GlobalVectorType   &present_solution,
  const Variable            variable,
  const ConditionalOStream &pcout,
  std::vector<double>      &evaluated_scalar_values);

template void
PostprocessingProbes<3>::postprocess_probes(
  const Mapping<3>         &mapping,
  const DoFHandler<3>      &dof_handler,
  const GlobalVectorType   &present_solution,
  const Variable            variable,
  const ConditionalOStream &pcout,
  std::vector<double>      &evaluated_scalar_values);

template void
PostprocessingProbes<2>::postprocess_probes(
  const Mapping<2>            &mapping,
  const DoFHandler<2>         &dof_handler,
  const GlobalBlockVectorType &present_solution,
  const Variable               variable,
  const ConditionalOStream    &pcout,
  std::vector<double>         &evaluated_scalar_values);

template void
PostprocessingProbes<3>::postprocess_probes(
  const Mapping<3>            &mapping,
  const DoFHandler<3>         &dof_handler,
  const GlobalBlockVectorType &present_solution,
  const Variable               variable,
  const ConditionalOStream    &pcout,
  std::vector<double>         &evaluated_scalar_values);

#ifndef LETHE_USE_LDV
template void
PostprocessingProbes<2>::postprocess_probes(
  const Mapping<2>                                 &mapping,
  const DoFHandler<2>                              &dof_handler,
  const LinearAlgebra::distributed::Vector<double> &present_solution,
  const Variable                                    variable,
  const ConditionalOStream                         &pcout,
  std::vector<double>                              &evaluated_scalar_values);

template void
PostprocessingProbes<3>::postprocess_probes(
  const Mapping<3>                                 &mapping,
  const DoFHandler<3>                              &dof_handler,
  const LinearAlgebra::distributed::Vector<double> &present_solution,
  const Variable                                    variable,
  const ConditionalOStream                         &pcout,
  std::vector<double>                              &evaluated_scalar_values);
#endif

template <int dim>
template <typename VectorType>
void
PostprocessingProbes<dim>::postprocess_probes(
  const Mapping<dim>                  &mapping,
  const DoFHandler<dim>               &dof_handler,
  const VectorType                    &present_solution,
  const Variable                       variable,
  const ConditionalOStream            &pcout,
  std::vector<Tensor<1, dim, double>> &evaluated_vector_values)
{
  AssertThrow(variable == Variable::velocity,
              ExcMessage(
                "Only implemented for velocity for now. Implementations for "
                "TimeHarmonicMaxwell variables will be done later."));

  const auto &probing_points_of_the_variable =
    probing_points_parameters.probing_points_per_variable.at(variable);

  const unsigned int first_selected_component = 0;

  evaluate_values_at_points<dim>(mapping,
                                 dof_handler,
                                 present_solution,
                                 probing_points_of_the_variable.points,
                                 remote_point_evaluators.at(variable),
                                 evaluated_vector_values,
                                 first_selected_component);

  // Point evaluation is collective, but only rank zero writes the history.
  if (probe_tables.empty())
    return;

  // Get variable strings
  const std::string variable_name = get_variable_string(variable);
  const std::string column_name_prefix =
    get_variable_string_with_underscores(variable);

  const double current_time = simulation_control->get_current_time();

  if (verbosity == Parameters::Verbosity::verbose)
    announce_string(pcout, variable_name + " probes");

  // For each probing point fill the correct table
  for (unsigned int i = 0; i < probing_points_of_the_variable.ids.size(); ++i)
    {
      // Get ID of the probe
      const unsigned int &id = probing_points_of_the_variable.ids[i];

      const std::string &table_name =
        probing_points_parameters.probing_points_output_names[id];
      const Tensor<1, dim, double> &evaluated_value =
        evaluated_vector_values[i];

      // Console output
      if (verbosity == Parameters::Verbosity::verbose)
        {
          pcout << "At probe " << id << " ("
                << Patterns::Tools::Convert<Point<dim>>::to_string(
                     probing_points_of_the_variable.points[i])
                << ") - " << table_name << std::endl;
          pcout << " Evaluated " << variable_name << " vector: "
                << Patterns::Tools::Convert<Tensor<1, dim, double>>::to_string(
                     evaluated_value)
                << std::endl;
        }

      // Access the table associated with the probe
      TableHandler &current_table = probe_tables[id];

      // Add entries to table
      if (!check_if_table_contains_current_time(id))
        current_table.add_value("time", current_time);
      current_table.add_value(column_name_prefix + "_x", evaluated_value[0]);
      current_table.add_value(column_name_prefix + "_y", evaluated_value[1]);
      if constexpr (dim == 3)
        current_table.add_value(column_name_prefix + "_z", evaluated_value[2]);
    }
}

template void
PostprocessingProbes<2>::postprocess_probes(
  const Mapping<2>                  &mapping,
  const DoFHandler<2>               &dof_handler,
  const GlobalVectorType            &present_solution,
  const Variable                     variable,
  const ConditionalOStream          &pcout,
  std::vector<Tensor<1, 2, double>> &evaluated_vector_values);

template void
PostprocessingProbes<3>::postprocess_probes(
  const Mapping<3>                  &mapping,
  const DoFHandler<3>               &dof_handler,
  const GlobalVectorType            &present_solution,
  const Variable                     variable,
  const ConditionalOStream          &pcout,
  std::vector<Tensor<1, 3, double>> &evaluated_vector_values);

template void
PostprocessingProbes<2>::postprocess_probes(
  const Mapping<2>                  &mapping,
  const DoFHandler<2>               &dof_handler,
  const GlobalBlockVectorType       &present_solution,
  const Variable                     variable,
  const ConditionalOStream          &pcout,
  std::vector<Tensor<1, 2, double>> &evaluated_vector_values);

template void
PostprocessingProbes<3>::postprocess_probes(
  const Mapping<3>                  &mapping,
  const DoFHandler<3>               &dof_handler,
  const GlobalBlockVectorType       &present_solution,
  const Variable                     variable,
  const ConditionalOStream          &pcout,
  std::vector<Tensor<1, 3, double>> &evaluated_vector_values);

#ifndef LETHE_USE_LDV
template void
PostprocessingProbes<2>::postprocess_probes(
  const Mapping<2>                                 &mapping,
  const DoFHandler<2>                              &dof_handler,
  const LinearAlgebra::distributed::Vector<double> &present_solution,
  const Variable                                    variable,
  const ConditionalOStream                         &pcout,
  std::vector<Tensor<1, 2, double>>                &evaluated_vector_values);

template void
PostprocessingProbes<3>::postprocess_probes(
  const Mapping<3>                                 &mapping,
  const DoFHandler<3>                              &dof_handler,
  const LinearAlgebra::distributed::Vector<double> &present_solution,
  const Variable                                    variable,
  const ConditionalOStream                         &pcout,
  std::vector<Tensor<1, 3, double>>                &evaluated_vector_values);
#endif

template <int dim>
std::vector<OutputStructTableHandler>
PostprocessingProbes<dim>::gather_tables()
{
  std::vector<OutputStructTableHandler> table_output_structs;

  std::string prefix = output_folder;

  for (unsigned int i = 0; i < probe_tables.size(); ++i)
    {
      const auto &filename =
        "probe_" + Utilities::int_to_string(i, 2) + "_" +
        probing_points_parameters.probing_points_output_names[i];

      table_output_structs.emplace_back(probe_tables[i], prefix + filename);
    }

  return table_output_structs;
}

template class PostprocessingProbes<2>;
template class PostprocessingProbes<3>;
