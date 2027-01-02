# SPDX-FileCopyrightText: Copyright (c) 2027 The Lethe Authors
# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

# This script automates the validation process for the Taylor-Aris dispersion
# example in Lethe. The CG and DG formulations of the tracer are compared with
# the exact variance on three meshes.

# Load the validation functions
. ../../../contrib/validation/validation_functions.sh

# Store filenames of all plots in a variable (space-seperated)
plots="taylor-aris-dispersion-variance.pdf taylor-aris-dispersion-profiles.pdf"

# Store filenames of all data files in a variable (space-seperated)
data="solution-variance.dat solution-error.dat"

# Default path
output_root="./"
# Default number of cores
n_proc=4

# Parse command-line arguments
parse_command_line "$@"

folder="$output_root/taylor-aris-dispersion"

recreate_folder "$folder"

# Remove the outputs of a previous run, so that they are not reported again
# if this run fails. This must be done before the simulations, which write
# some of these files.
rm -f $plots $data
rm -rf output-cg-r? output-dg-r?

# Launch the CG and DG simulations on the three meshes
./run-mesh-refinement.sh $n_proc
for case in output-cg-r? output-dg-r?; do
  cp $case/log "$folder/log-$case"
done

# Process the simulations
python3 ./taylor-aris-dispersion-postprocessing.py --validate

# Copy the information to the log folder
cp $plots $folder
cp $data $folder

# Add the plots to the report
add_to_report "$folder" $plots
