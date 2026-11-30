# SPDX-FileCopyrightText: Copyright (c) 2025-2026 The Lethe Authors
# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

"""
Postprocessing code for 2D-sudden-expansion-flow example
Computes velocity distributions at different cross sections and
compares it with literature results and analytical solution (Poiseuille)
"""

import numpy as np
import matplotlib.pyplot as plt
import pyvista as pv
import sys
import xml.etree.ElementTree as ET
import argparse
from matplotlib.backends.backend_pdf import PdfPages

########################################
########################################

# NOTE: This file must be in the "2d-sudden-expansion-flow" directory to work properly

# Parse Reynolds number
parser = argparse.ArgumentParser(description='Arguments to compute the velocity distribution at outlet')
parser.add_argument("-Re", "--Reynolds", type=int, help="Reynolds number (only 70 and 610 supported)", required=True)
parser.add_argument("--validate", action="store_true", help="Launches the script in validation mode. This will log the content of the graph and prevent the display of figures", default=False)

args, leftovers = parser.parse_known_args()
Re = args.Reynolds

if (Re != 70 and Re != 610):
    sys.exit("This Reynolds number is not supported. Only Re = 70 and Re = 610.")

#Define folder path according to Re
folder = "./Reynolds" + str(Re) +'/'

# Variables
L_out = 1.0                     # Outlet length
L_in = 0.08                     # Inlet length
h = 0.01                        # constriction diameter
H = h/2                         # step height, used by Durst et al. to
                                # normalize the positions

# Plotting text size
plt.rc('axes', labelsize=14)
plt.rc('axes', titlesize=14)
plt.rc('xtick', labelsize=14)
plt.rc('ytick', labelsize=14)
plt.rc('legend', fontsize=14)

# Load reference data
if (Re == 70):
    # Durst et al, Re=70, numerical
    ref_Re70_data = [f"./Reynolds70/Reference-Data/Durst-Re70-{x}mm.txt"
                     for x in [10, 35, 50, 140]]
    ref_Re70 = [np.loadtxt(file, delimiter=",", skiprows=1) for file in ref_Re70_data]
    # Durst et al, Re=70, experimental
    refexp_Re70_data = [f"./Reynolds70/Reference-Data/Durst-Re70exp-{x}mm.txt"
                    for x in [10, 35, 50, 140]]
    refexp_Re70 = [np.loadtxt(file, delimiter=",", skiprows=1) for file in refexp_Re70_data]

if (Re == 610):
    # Durst et al, Re=610, numerical
    ref_Re610_data = [f"./Reynolds610/Reference-Data/Durst-Re610-{x}mm.txt"
                    for x in [10, 35, 50, 140, 200, 290, 440, 600]]
    ref_Re610 = [np.loadtxt(file, delimiter=",", skiprows=1) for file in ref_Re610_data]
    # Durst et al, Re=610, experimental
    refexp_Re610_data = [f"./Reynolds610/Reference-Data/Durst-Re610exp-{x}mm.txt"
                    for x in [10, 35, 50, 140, 200, 290, 440, 600]]
    refexp_Re610 = [np.loadtxt(file, delimiter=",", skiprows=1) for file in refexp_Re610_data]

# Data extraction
# The last data set listed in the .pvd file is the last output of the
# simulation. Output files left over from earlier runs are not listed in it.
pvd = ET.parse(folder + 'sudden-expansion-flow-output.pvd')
file = folder + pvd.getroot().findall('.//DataSet')[-1].get('file')

# Durst et al. define the Reynolds number with the upstream channel height
# and the maximum upstream velocity. The inlet profile is thus a fully
# developed Poiseuille flow of maximum velocity 1 and mean velocity 2/3, and
# the mean velocity of the fully developed flow in the twice wider outlet
# channel is 1/3.
u_moy_in = 2/3          # Inflow mean velocity
u_moy_out = 1/3         # Outflow mean velocity

# Exact solution
k_out = -3/2*u_moy_out/h**2
y_out_an = np.linspace(-h, h, 1001)
u_out_an = k_out*(y_out_an**2-h**2)

# Velocity profiles along the domain
# The cross sections of Durst et al. are positioned at x/H from the expansion.
# The reference files are named after 10*x/H (e.g. 35mm for x/H = 3.5), and
# 10mm for x/H = -1.
if (Re == 70):
    a = np.array([[L_in-H,        0,    0],
                  [L_in+3.6*H,    0,    0],
                  [L_in+5*H,      0,    0],
                  [L_in+14*H,     0,    0]])
    b = np.array([[L_in-H,        2*h,  0],
                  [L_in+3.6*H,    2*h,  0],
                  [L_in+5*H,      2*h,  0],
                  [L_in+14*H,     2*h,  0]])
elif (Re == 610):
    a = np.array([[L_in-H,        0,    0],
                  [L_in+3.5*H,    0,    0],
                  [L_in+5*H,      0,    0],
                  [L_in+14*H,     0,    0],
                  [L_in+20*H,     0,    0],
                  [L_in+29*H,     0,    0],
                  [L_in+44*H,     0,    0],
                  [L_in+60*H,     0,    0]])    
    b = np.array([[L_in-H,        2*h,  0],
                  [L_in+3.5*H,    2*h,  0],
                  [L_in+5*H,      2*h,  0],
                  [L_in+14*H,     2*h,  0],
                  [L_in+20*H,     2*h,  0],
                  [L_in+29*H,     2*h,  0],
                  [L_in+44*H,     2*h,  0],
                  [L_in+60*H,     2*h,  0]])

data = pv.read(file)
data .set_active_vectors("velocity")

# In validation mode, all the figures are saved in a single PDF file
if (args.validate):
    pdf_pages = PdfPages(f'sudden-expansion-Re{Re}.pdf')

def save_figure(png_name):
    if (not args.validate):
        plt.savefig(png_name, bbox_inches='tight')
    else:
        pdf_pages.savefig(bbox_inches='tight')
        plt.close()

# Sample the velocity profiles at every cross section
profiles = []
for row in range(a.shape[0]):
    data_cross_section = data.sample_over_line(a[int(row),:], b[int(row),:], resolution=1000)
    profiles.append((np.array(data_cross_section["Distance"]),
                     np.array(data_cross_section["velocity"][:,0])))

# The velocity is normalized by the maximum velocity upstream of the
# expansion, as in Durst et al.
u_max = np.max(profiles[0][1])

# At Re = 610, the wall to which the jet attaches is set by the perturbation
# of the initial condition, so the solution can be the mirror image of the one
# of Durst et al. The profiles are mirrored with respect to the axis of the
# channel when this brings them closer to the numerical results of Durst et
# al., so that the comparison does not depend on that wall.
if (Re == 610):
    error_direct = 0
    error_mirrored = 0
    for row, (y, u) in enumerate(profiles):
        y_ref = ref_Re610[row][:,0]
        u_ref = ref_Re610[row][:,1]
        error_direct += np.sum((np.interp(y_ref, y, u/u_max) - u_ref)**2)
        error_mirrored += np.sum((np.interp(y_ref, y, u[::-1]/u_max) - u_ref)**2)
    if (error_mirrored < error_direct):
        print("The jet attaches to the other wall, the velocity profiles are mirrored")
        profiles = [(y, u[::-1]) for (y, u) in profiles]

for row in range(a.shape[0]):
    plt.figure()
    # Data
    y, u = profiles[row]

    if(Re == 70):
        # Graph
        plt.plot(y, u/u_max, label="Lethe", linewidth=2.0, color='c')
        # Plot reference solutions
        plt.plot(ref_Re70[int(row)][:,0], ref_Re70[int(row)][:,1], label="Durst (1993) num.", 
                 marker='s', markerfacecolor='none', linestyle='', linewidth=2.0, color='k')
        plt.plot(refexp_Re70[int(row)][:,0], refexp_Re70[int(row)][:,1], label="Durst (1993) exp.", 
                 marker='o', markerfacecolor='none', linestyle='', linewidth=2.0, color='r')

        plt.xticks(rotation=90)
        plt.xlabel("y [m]")
        plt.ylabel(r'$u/u_{max}$ [-]')
        plt.legend()
        plt.title(f'Re = 70, x/H = {(a[row,0]-L_in)/H:g}')
        plt.axis([0,2*h,0,1])
        save_figure(f'Reynolds70-{row}.png')
    elif(Re == 610):
        # Graph
        plt.plot(y, u/u_max, label="Lethe", linewidth=2.0, color='c')
        # Plot reference solutions
        plt.plot(ref_Re610[int(row)][:,0], ref_Re610[int(row)][:,1], label="Durst (1993) num.", 
                 marker='s', markerfacecolor='none', linestyle='', linewidth=2.0, color='k')
        plt.plot(refexp_Re610[int(row)][:,0], refexp_Re610[int(row)][:,1], label="Durst (1993) exp.", 
                 marker='o', markerfacecolor='none', linestyle='', linewidth=2.0, color='r')
        plt.xticks(rotation=90)
        plt.xlabel("y [m]")
        plt.ylabel(r'$u/u_{max}$ [-]')
        plt.legend()
        plt.title(f'Re = 610, x/H = {(a[row,0]-L_in)/H:g}')
        plt.axis([0,2*h,-0.25,1])
        save_figure(f'Reynolds610-{row}.png')

# Velocity profile at outlet
# Comparison with Poiseuille analytical solution
a_outlet = np.array([L_out, 0,  0])
b_outlet = np.array([L_out, 2*h, 0])
plt.figure()

# Data
data_cross_section = data.sample_over_line(a_outlet, b_outlet, resolution=1000)
y_outlet = data_cross_section["Distance"]
u_outlet = data_cross_section["velocity"][:,0]
# Graph
plt.plot(y_outlet, u_outlet, label="Lethe", linewidth=2.0, color='c')
# Plot reference solution
plt.plot(y_out_an+h, u_out_an, label="Analytical Poiseuille Flow", linestyle='--',
         linewidth=2.0, color='k')
# Graph setup
plt.xticks(rotation=90)
plt.xlabel("y [m]")
plt.ylabel(r'$u$ [m/s]')
plt.legend()
plt.axis([0,2*h,0,1])


# Save plot
if (Re == 70):
    save_figure('Reynolds70-poiseuille.png')
elif (Re == 610):
    save_figure('Reynolds610-poiseuille.png')

if (args.validate):
    pdf_pages.close()

    # Store the plotted profiles so that they can be compared between
    # validation runs
    np.savetxt(f'solution-Re{Re}-profiles.dat',
               np.vstack([np.column_stack((np.full_like(y, a[row,0]), y, u/u_max))
                          for row, (y, u) in enumerate(profiles)]),
               header="x y u/u_max")
    np.savetxt(f'solution-Re{Re}-outlet.dat',
               np.column_stack((y_outlet, u_outlet,
                                np.interp(y_outlet, y_out_an+h, u_out_an))),
               header="y u u_poiseuille")
