cmake_minimum_required(VERSION 3.20)
project(lammpsecm CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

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

add_executable(create_fibers
    initial_conditions.cpp ecm.cpp
    initial_conditions.hpp ecm.hpp Vec3.hpp)
add_executable(run_fibers
    run_simulation.cpp ecm.cpp
    ecm.hpp Vec3.hpp)

foreach(target create_fibers run_fibers)
  target_include_directories(${target} PRIVATE ${LAMMPS_INCLUDE_DIR})
  target_link_libraries(${target} PRIVATE ${LAMMPS_LIBRARY})
  set_target_properties(${target} PROPERTIES
      XCODE_SCHEME_WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}")
endforeach()
