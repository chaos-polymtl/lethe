# SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

# This script automates the validation process for the Jurin's law example
# in Lethe.

# Load the validation functions
. ../../../contrib/validation/validation_functions.sh

# Store filenames of all plots in a variable (space-seperated)
plots="height_differences.pdf"

# Store filenames of all data files in a variable (space-seperated)
data="solution-height-difference-geometric-50.dat solution-height-difference-wall_energy-50.dat"

# Default path
output_root="./"
# Default number of cores
n_proc=16

# Parse command-line arguments
parse_command_line "$@"

folder="$output_root/jurins-law-2d"

recreate_folder "$folder"

# Remove the outputs of a previous run, so that they are not reported again
# if this run fails. This must be done before the simulation, which writes
# some of these files.
rm -f $plots $data
rm -f outputs/geometric/50/jurins-law-2d* outputs/wall_energy/50/jurins-law-2d*

# Run the simulation with each model of the angle of contact
for case in jurins-law-2d-geometric jurins-law-2d; do
  action="mpirun -np $n_proc lethe-fluid $case.prm"
  { time $action ; } &> "$folder/log-$case"
done

# Process the simulations
python3 ./jurins_law_multiple_folders.py outputs/ --validate

# Copy the information to the log folder
cp $plots $folder
cp $data $folder

# Add the plots to the report
add_to_report "$folder" $plots
