# SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

# This script automates the validation process for the sloshing in a rectangular
# tank example in Lethe. Only the case at Re = 200 is launched. The gravity wave
# oscillates for many periods, so the results are sensitive to the time
# integration and to the coupling between the CLS and the Navier-Stokes solvers,
# and it is much faster than the case at Re = 2000.

# Load the validation functions
. ../../../contrib/validation/validation_functions.sh

# Store filenames of all plots in a variable (space-seperated)
plots="sloshing-amplitude-Re200.pdf"

# Store filenames of all data files in a variable (space-seperated)
data="solution-amplitude-Re200.dat"

# Default path
output_root="./"
# Default number of cores
n_proc=16

# Parse command-line arguments
parse_command_line "$@"

folder="$output_root/sloshing-in-rectangular-tank"
case_folder="sloshing_0200"
prm_file="sloshing-in-rectangular-tank_Re0200.prm"

recreate_folder "$folder"

# Remove the outputs of a previous run, so that they are not reported again
# if this run fails. This must be done before the simulation, which writes
# some of these files.
rm -f $plots $data
rm -rf $case_folder/output_Re200

# The output path of the parameter file is relative to the folder of the case
{ time (cd $case_folder && mpirun -np $n_proc lethe-fluid $prm_file) ; } &> "$folder/log"

# Process the simulation
python3 ./sloshing_postprocessing.py ./$case_folder $prm_file --validate

# Copy the information to the log folder
cp $plots $folder
cp $data $folder

# Add the plots to the report
add_to_report "$folder" $plots
