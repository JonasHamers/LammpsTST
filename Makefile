CXX      ?= g++
CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra
LAMMPS_DIR ?= /usr/local

INCLUDES = -I$(LAMMPS_DIR)/include
LIBS     = -L$(LAMMPS_DIR)/lib -llammps -Wl,-rpath,$(LAMMPS_DIR)/lib

all: create_fibers run_fibers

create_fibers: initial_conditions.cpp initial_conditions.hpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) initial_conditions.cpp $(LIBS) -o $@

run_fibers: run_simulation.cpp initial_conditions.hpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) run_simulation.cpp $(LIBS) -o $@

clean:
	rm -f create_fibers run_fibers

.PHONY: all clean
