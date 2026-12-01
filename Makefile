CXX      ?= g++
CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra
LAMMPS_DIR ?= $(firstword $(wildcard /opt/homebrew /usr/local))

INCLUDES = -I$(LAMMPS_DIR)/include

LAMMPS_LIB ?= $(firstword $(wildcard \
    $(LAMMPS_DIR)/lib/liblammps.dylib \
    $(LAMMPS_DIR)/lib/liblammps_serial.dylib \
    $(LAMMPS_DIR)/lib/liblammps.so \
    $(LAMMPS_DIR)/lib/liblammps.a))
ifeq ($(LAMMPS_LIB),)
  LAMMPS_LIB = -llammps
endif

LIBS = -L$(LAMMPS_DIR)/lib $(LAMMPS_LIB) -Wl,-rpath,$(LAMMPS_DIR)/lib

lammpsecm: create_fibers run_fibers

create_fibers: initial_conditions.cpp initial_conditions.hpp ecm.cpp ecm.hpp Vec3.hpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) initial_conditions.cpp ecm.cpp $(LIBS) -o $@

run_fibers: run_simulation.cpp ecm.cpp ecm.hpp Vec3.hpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) run_simulation.cpp ecm.cpp $(LIBS) -o $@

clean:
	rm -f create_fibers run_fibers

.PHONY: lammpsecm clean
