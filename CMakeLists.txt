cmake_minimum_required(VERSION 3.16)
project(bead_spring_fibers CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_library(LAMMPS_LIBRARY NAMES lammps)
if(NOT LAMMPS_LIBRARY)
  message(FATAL_ERROR "LAMMPS library not found. Build LAMMPS as a shared/static library (make mode=shared) and set LAMMPS_LIBRARY or CMAKE_LIBRARY_PATH.")
endif()

find_package(MPI QUIET)

add_executable(fibers fibers_bead_spring.cpp)
target_link_libraries(fibers PRIVATE ${LAMMPS_LIBRARY})
if(MPI_CXX_FOUND)
  target_link_libraries(fibers PRIVATE MPI::MPI_CXX)
endif()
