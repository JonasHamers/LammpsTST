# Build the ECM simulation driver against an installed LAMMPS library.
#
# Usage:
#     cmake -B build -G Xcode
#     cmake --build build --config Release
#     cmake -B build -G Xcode -DLAMMPS_DIR=/path/to/lammps-install
#
# Requires CMake 3.20+, a C++17 compiler, and LAMMPS headers and library.
# Keep generated build files in build/; the plotting script runs separately.
cmake_minimum_required(VERSION 3.20)
project(lammpsecm CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Search the supplied install prefix and standard macOS Homebrew locations.
find_path(LAMMPS_INCLUDE_DIR lammps/library.h
    PATHS ${LAMMPS_DIR}/include /opt/homebrew/include /usr/local/include)
find_library(LAMMPS_LIBRARY
    NAMES lammps lammps_serial
    PATHS ${LAMMPS_DIR}/lib /opt/homebrew/lib /usr/local/lib)

if(NOT LAMMPS_INCLUDE_DIR OR NOT LAMMPS_LIBRARY)
  message(FATAL_ERROR "LAMMPS library or headers not found. Pass -DLAMMPS_DIR=/path/to/lammps-install")
endif()

message(STATUS "LAMMPS headers: ${LAMMPS_INCLUDE_DIR}")
message(STATUS "LAMMPS library: ${LAMMPS_LIBRARY}")

# Compile the driver and network implementation into a single executable.
add_executable(run_fibers
    run_simulation.cpp ecm.cpp crosslink.cpp
    ecm.hpp crosslink.hpp Vec3.hpp)

foreach(target run_fibers)
  target_include_directories(${target} PRIVATE ${LAMMPS_INCLUDE_DIR})
  target_link_libraries(${target} PRIVATE ${LAMMPS_LIBRARY})
  # Resolve params.txt and simulation outputs from the source directory in Xcode.
  set_target_properties(${target} PROPERTIES
      XCODE_SCHEME_WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}")
endforeach()
