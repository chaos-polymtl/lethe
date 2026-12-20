cmake_minimum_required(VERSION 3.8...3.21)
if(CMAKE_VERSION VERSION_LESS 3.12) # To support the version range
  cmake_policy(VERSION ${CMAKE_MAJOR_VERSION}.${CMAKE_MINOR_VERSION})
endif()

# TARGET_SUPPORTS_SHARED_LIBS is set by PROJECT, but we have to call
# FIND_PACKAGE before that, and deal.II's configuration calls
# ADD_LIBRARY with the SHARED keyword, so setting
# TARGET_SUPPORTS_SHARED_LIBS beforehand may be necessary in some
# environments.
set_property(GLOBAL PROPERTY TARGET_SUPPORTS_SHARED_LIBS TRUE)

# Assume that deal.II_DIR won't be provided on the command line in favor
# of DEAL_II_DIR and can thus be used to detect whether CMake was
# already run.
if(DEFINED deal.II_DIR)
  set(_had_deal_ii TRUE)
endif()
find_package(deal.II 9.7.0 QUIET REQUIRED
  HINTS "${deal.II_DIR}" "${DEAL_II_DIR}" "$ENV{DEAL_II_DIR}")
deal_ii_initialize_cached_variables()

deal_ii_query_git_information(LETHE)

CONFIGURE_FILE(
  ${CMAKE_CURRENT_SOURCE_DIR}/include/core/revision.h.in
  ${CMAKE_CURRENT_BINARY_DIR}/include/core/revision.h
)

# Development version leading to v1.4.0 (CMake only accepts numeric versions).
project(lethe VERSION 1.4.0 LANGUAGES CXX)

# Check for deal.II features after the PROJECT call — but still as close
# as possible to the FIND_PACKAGE call — so that the messages appear
# after the CXX compiler–related messages, which is where FIND_PACKAGE
# is usually invoked (i.e., after PROJECT).
if(NOT _had_deal_ii)
  set(_missing_deal_ii_features)
  foreach(_feat IN ITEMS
      # MPI is required for p4est and Trilinos, but leave it here as
      # additional documentation.
      DEAL_II_WITH_MAGIC_ENUM
      DEAL_II_WITH_MPI
      DEAL_II_WITH_P4EST
      DEAL_II_WITH_TRILINOS)
    message(STATUS "Checking required ${_feat}: " ${${_feat}})
    if(NOT DEFINED ${_feat} OR NOT ${${_feat}})
      list(APPEND _missing_deal_ii_features ${_feat})
    endif()
  endforeach()

  # magic_enum is also required, but it is checked separately below.
  message(STATUS "Checking required DEAL_II_WITH_MAGIC_ENUM: "
    ${DEAL_II_WITH_MAGIC_ENUM})

  foreach(_feat IN ITEMS
      DEAL_II_WITH_METIS
      DEAL_II_WITH_OPENCASCADE
      DEAL_II_WITH_SUNDIALS)
    message(STATUS "Checking optional ${_feat}: " ${${_feat}})
  endforeach()

  list(LENGTH _missing_deal_ii_features _num_missing_deal_ii_features)
  if(_num_missing_deal_ii_features GREATER 0)
    message(FATAL_ERROR
      "Lethe requires the following features that deal.II was compiled without: "
      "${_missing_deal_ii_features}")
  endif()

  unset(_num_missing_deal_ii_features)
  unset(_missing_deal_ii_features)
endif()
unset(_had_deal_ii)

# Since September 2026, Lethe requires deal.II to be compiled with magic_enum.
# This check is done at every configuration, not only the first one, so that
# re-running CMake after the error below does not silently skip it.
if(NOT DEFINED DEAL_II_WITH_MAGIC_ENUM OR NOT DEAL_II_WITH_MAGIC_ENUM)
  message(FATAL_ERROR
    "\n"
    "deal.II was compiled without magic_enum (DEAL_II_WITH_MAGIC_ENUM=OFF).\n"
    "Since September 2026, Lethe requires deal.II to be compiled with "
    "magic_enum support.\n"
    "deal.II 9.8 and newer ship a bundled copy of magic_enum and enable it by "
    "default: the simplest fix is to upgrade deal.II to version 9.8 or newer "
    "(without setting -DDEAL_II_WITH_MAGIC_ENUM=OFF).\n"
    "With deal.II 9.7, install magic_enum (header-only), e.g. "
    "\"sudo apt install libmagicenum-dev\" on Ubuntu/Debian, "
    "\"brew install magic_enum\" on macOS, or download it from "
    "https://github.com/Neargye/magic_enum, then reconfigure and reinstall "
    "deal.II with -DDEAL_II_WITH_MAGIC_ENUM=ON (add "
    "-DMAGIC_ENUM_DIR=/path/to/magic_enum if it is not installed in a "
    "standard location).\n"
    "The deal.II Ubuntu packages and the dealii/dealii Docker images already "
    "include magic_enum.\n")
endif()

if(CMAKE_PROJECT_NAME STREQUAL PROJECT_NAME)
  set(CMAKE_CXX_STANDARD 20 CACHE STRING "The C++ standard to use")
  set(CMAKE_CXX_STANDARD_REQUIRED ON)
  set(CMAKE_CXX_EXTENSIONS OFF)

  add_compile_options(
    -Wall -Wextra -Wpedantic # Actually already in DEAL_II_CXX_FLAGS
    -Wunused-variable -Wdisabled-optimization -std=c++20)
    

  if(CMAKE_VERSION VERSION_LESS 3.24)
    option(CMAKE_COMPILE_WARNING_AS_ERROR "Treat warnings on compile as errors")
    if(CMAKE_COMPILE_WARNING_AS_ERROR)
      add_compile_options(-Werror)
    endif()
  endif()
  if(CMAKE_COMPILE_WARNING_AS_ERROR)
    add_compile_options(-pedantic-errors) # Probably not added by CMake
  endif()

  # Tests may break when enabled.
  option(ENABLE_NATIVE_OPTIMIZATION "Enable native optimization (-march=native)")
  if(ENABLE_NATIVE_OPTIMIZATION)
    add_compile_options(-march=native)
  endif()

  # Every application and every unit test is a separate executable that
  # carries the debug information of the Lethe libraries, which makes the
  # default GNU linker (ld.bfd) the slowest step of an incremental build.
  # deal.II selects mold or lld when it is configured, but only if one of
  # them was installed at that time. If deal.II did not select a linker and
  # the user did not request one, look for mold, then lld, here.
  option(LETHE_USE_FAST_LINKER
    "Link with mold or lld when one of them is available" ON)
  if(LETHE_USE_FAST_LINKER
      AND NOT CMAKE_VERSION VERSION_LESS 3.14 # CMAKE_REQUIRED_LINK_OPTIONS
      AND NOT CMAKE_LINKER_TYPE
      AND NOT "${DEAL_II_LINKER_FLAGS} ${CMAKE_EXE_LINKER_FLAGS}" MATCHES "-fuse-ld=")
    include(CheckCXXSourceCompiles)
    foreach(_linker IN ITEMS mold lld)
      string(TOUPPER ${_linker} _linker_upper)
      # A failed check is not kept in the cache, so that a linker installed
      # after the first configuration is found by the next one.
      if(NOT LETHE_HAVE_LINKER_${_linker_upper})
        unset(LETHE_HAVE_LINKER_${_linker_upper} CACHE)
      endif()
      # The check has to link an executable: the compiler accepts
      # -fuse-ld=<linker> even when that linker is not installed.
      set(CMAKE_REQUIRED_LINK_OPTIONS "-fuse-ld=${_linker}")
      check_cxx_source_compiles("int main() { return 0; }"
        LETHE_HAVE_LINKER_${_linker_upper})
      unset(CMAKE_REQUIRED_LINK_OPTIONS)
      if(LETHE_HAVE_LINKER_${_linker_upper})
        message(STATUS "Linking Lethe with ${_linker}")
        add_link_options("-fuse-ld=${_linker}")
        break()
      endif()
    endforeach()
    unset(_linker_upper)
  endif()

  option(BUILD_PROTOTYPES "Build the prototype applications")
  mark_as_advanced(BUILD_PROTOTYPES)

  option(LETHE_USE_LDV "Use dealii::LinearAlgebra::distributed::Vector")
  mark_as_advanced(LETHE_USE_LDV)
  if(LETHE_USE_LDV)
    add_compile_definitions(LETHE_USE_LDV)
  endif()

  option(LETHE_GMG_USE_FLOAT "Use single precision for the geometric multigrid preconditioner")
  mark_as_advanced(LETHE_GMG_USE_FLOAT)
  if(LETHE_GMG_USE_FLOAT)
    add_compile_definitions(LETHE_GMG_USE_FLOAT)
  endif()

  # QMOMKit (https://github.com/polycfd/QMOMKit) is an optional dependency of
  # the solvers library. It is found here, before the libraries are added,
  # so that its imported target is visible in every subdirectory.
  option(LETHE_WITH_QMOMKIT "Link the solvers library with QMOMKit")
  if(LETHE_WITH_QMOMKIT)
    find_package(QMOMKit 1.0 CONFIG REQUIRED
      HINTS "${QMOMKIT_DIR}" "$ENV{QMOMKIT_DIR}")
    message(STATUS "Linking Lethe with QMOMKit ${QMOMKit_VERSION}: ${QMOMKit_DIR}")
    add_compile_definitions(LETHE_WITH_QMOMKIT)
  endif()

  include(GNUInstallDirs)
  set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)
  list(FIND CMAKE_PLATFORM_IMPLICIT_LINK_DIRECTORIES
    "${CMAKE_INSTALL_FULL_LIBDIR}" _libdir_index)
  if(_libdir_index LESS 0)
    set(CMAKE_INSTALL_RPATH "${CMAKE_INSTALL_FULL_LIBDIR}")
  endif()

  option(BUILD_TESTING "Build the tests" ON)
  if(BUILD_TESTING)
    enable_testing()

    if(DEFINED TXR_EXECUTABLE)
      set(_had_txr_executable TRUE)
    endif()
    find_program(TXR_EXECUTABLE NAMES txr
      DOC "Path to the TXR executable.")
    mark_as_advanced(TXR_EXECUTABLE)
    # Print the status information only if TXR_EXECUTABLE was neither
    # provided on the command line nor found in the cache.
    # Ideally, users would be informed whenever TXR_EXECUTABLE changes
    # (which is what happens with PERL_EXECUTABLE), but there is no way
    # to access a variable's cached value if it is also provided on the
    # command line (except by defining additional variables).
    if(NOT _had_txr_executable)
      if(TXR_EXECUTABLE)
        message(STATUS "Found TXR: ${TXR_EXECUTABLE}")
      else()
        message(STATUS "Could not find TXR: omitting target \"update-golden\"")
      endif()
    endif()
    unset(_had_txr_executable)
  endif()
endif()


add_subdirectory(source)
target_include_directories(lethe-core PUBLIC ${CMAKE_CURRENT_BINARY_DIR}/include)

add_subdirectory(applications)

if(CMAKE_PROJECT_NAME STREQUAL PROJECT_NAME)
  if(BUILD_PROTOTYPES)
    add_subdirectory(prototypes)
  endif()

  if(BUILD_TESTING)
    set(DEAL_II_WITH_DEALII ON)
    set(DEAL_II_DEALII_VERSION ${DEAL_II_VERSION})
    # Tests named foo.with_qmomkit=on.output only run when Lethe is linked
    # with QMOMKit
    set(DEAL_II_WITH_QMOMKIT ${LETHE_WITH_QMOMKIT})
    set(DEAL_II_QMOMKIT_VERSION ${QMOMKit_VERSION})
    add_subdirectory(applications_tests)
    add_subdirectory(tests)

    if(TXR_EXECUTABLE)
      add_custom_target(update-golden
        COMMAND "${TXR_EXECUTABLE}"
                "${CMAKE_SOURCE_DIR}/contrib/utilities/update-golden.tl"
                "${CMAKE_BINARY_DIR}" "${CMAKE_SOURCE_DIR}")
    endif()
  endif()
endif()

ADD_SUBDIRECTORY(doc/doxygen)
