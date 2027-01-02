****************************
Unresolved CFD-DEM
****************************

This section includes examples related to multiphase fluid-solid flows. We organize the examples from the single phase flow in porous media (packed bed example) to multiphase flows (solid-gas, solid-liquid fluidized beds, and pneumatic conveying). The packed bed example uses the ``lethe-fluid-vans`` solver which solves the Volume Average Navier Stokes (VANS) equations. The fluidized bed, the spouted bed, the Boycott effect, and the pneumatic conveying examples use the ``lethe-fluid-particles`` solver which solves the VANS equations for the fluid phase coupled with the DEM equations for the solid phase.

.. toctree::
    :hidden:
    :maxdepth: 1
    :glob:

    single-particle-sedimentation/single-particle-sedimentation
    cylindrical-packed-bed/cylindrical-packed-bed
    gas-solid-fluidized-cylinder-bed/gas-solid-fluidized-cylinder-bed
    pseudo-2d-gas-solid-fluidized-bed/pseudo-2d-gas-solid-fluidized-bed
    gas-solid-spouted-rectangular-bed/gas-solid-spouted-rectangular-bed
    liquid-solid-fluidized-bed/liquid-solid-fluidized-bed
    boycott-effect/boycott-effect
    gas-solid-spouted-cylinder-bed/gas-solid-spouted-cylinder-bed
    dense-pneumatic-conveying/dense-pneumatic-conveying

.. example-gallery:: unresolved-cfd-dem
