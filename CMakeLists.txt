# Build the run_fibers executable against an installed LAMMPS C library.
# Configure out of source with: cmake -B build -G Xcode
# Override the installation prefix with -DLAMMPS_DIR=/path/to/install.
cmake_minimum_required(VERSION 3.20)
project(lammpsecm CXX)

# Require C++17 for filesystem support and the simulation sources.
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Locate headers and a compatible serial/shared LAMMPS library.
find_path(LAMMPS_INCLUDE_DIR lammps/library.h
    PATHS ${LAMMPS_DIR}/include /opt/homebrew/include /usr/local/include)
find_library(LAMMPS_LIBRARY
    NAMES lammps lammps_serial
    PATHS ${LAMMPS_DIR}/lib /opt/homebrew/lib /usr/local/lib)

# Stop configuration if the required engine installation is incomplete.
if(NOT LAMMPS_INCLUDE_DIR OR NOT LAMMPS_LIBRARY)
  message(FATAL_ERROR "LAMMPS library or headers not found. Pass -DLAMMPS_DIR=/path/to/lammps-install")
endif()

message(STATUS "LAMMPS headers: ${LAMMPS_INCLUDE_DIR}")
message(STATUS "LAMMPS library: ${LAMMPS_LIBRARY}")

# Build the driver and its geometry/crosslink implementation.
add_executable(run_fibers
    run_simulation.cpp ecm.cpp crosslinks.cpp adhesions.cpp lammps_engine.cpp lammps_bond_deletion.cpp
    tst-cpm-pde/src/parameters/parameter.cpp tst-cpm-pde/src/parameters/parameter_file.cpp
    ecm.hpp crosslinks.hpp lammps_engine.hpp lammps_bond_deletion.hpp ecm_types.hpp Vec3.hpp)

# Build and run explicitly with the lammps_delete_tests target and CTest.
enable_testing()
add_executable(lammps_delete_tests EXCLUDE_FROM_ALL
    lammps_delete_tests/test_bond_deletion.cpp lammps_bond_deletion.cpp)
target_include_directories(lammps_delete_tests PRIVATE ${CMAKE_SOURCE_DIR} ${LAMMPS_INCLUDE_DIR})
target_link_libraries(lammps_delete_tests PRIVATE ${LAMMPS_LIBRARY})
add_test(NAME lammps_delete_tests COMMAND lammps_delete_tests)

# Apply include/link settings and use the source directory for Xcode runs.
foreach(target run_fibers)
  target_include_directories(${target} PRIVATE ${LAMMPS_INCLUDE_DIR})
  target_link_libraries(${target} PRIVATE ${LAMMPS_LIBRARY})
  set_target_properties(${target} PROPERTIES
      XCODE_SCHEME_WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}")
endforeach()
