set(TEST_TARGET lethe-fluid-sharp-filter)

string(TOLOWER ${CMAKE_BUILD_TYPE} _build_type)

# The restart test filters the checkpoint written by the check_point test of
# lethe-fluid-sharp.
foreach(_file IN ITEMS
    check_point.checkpoint_controller
    check_point_0.ib_particles
    check_point_0.ib_particles.pvdhandler
    check_point_0.pvdhandler
    check_point_0.simulationcontrol
    check_point_0.triangulation
    check_point_0.triangulation.info
    check_point_0.triangulation_fixed.data
    ib_force.00_0.checkpoint)
  file(COPY ../lethe-fluid-sharp/check_point_files/${_file} DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/check_point_restart.${_build_type}/mpirun=1/")
endforeach()

deal_ii_pickup_tests()
