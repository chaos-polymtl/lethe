#!/bin/bash
# SPDX-FileCopyrightText: Copyright (c) 2027 The Lethe Authors
# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

# Launches the CG and DG simulations of the Taylor-Aris dispersion on three
# meshes (initial refinement of 2, 3 and 4). The parameter file, the log and the
# results of each simulation are in the folder output-<cg|dg>-r<refinement>.
#
# Usage: ./run-mesh-refinement.sh [number of cores]

n_proc=${1:-1}

for refinement in 2 3 4; do
  for formulation in cg dg; do
    folder=output-$formulation-r$refinement
    mkdir -p $folder
    sed -e "s/initial refinement = 3/initial refinement = $refinement/" \
        -e "s/output-$formulation-r3/$folder/" \
        taylor-aris-dispersion-$formulation.prm > $folder/taylor-aris-dispersion.prm

    echo "Running $formulation at refinement $refinement"
    { time mpirun -np $n_proc lethe-fluid-matrix-free $folder/taylor-aris-dispersion.prm ; } &> $folder/log
  done
done
