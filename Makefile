# Build the ECM simulation driver against an installed LAMMPS library.
#
# Usage:
#     make lammpsecm
#     make lammpsecm LAMMPS_DIR=/path/to/lammps-install
#     make clean
#
# Requires a C++17 compiler and LAMMPS headers and library. Override LAMMPS_LIB
# with the library path when automatic detection does not match the installation.
CXX      ?= g++
CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra
LAMMPS_DIR ?= $(firstword $(wildcard /opt/homebrew /usr/local))

INCLUDES = -I$(LAMMPS_DIR)/include

# Prefer a detected library file; fall back to the linker's -llammps lookup.
LAMMPS_LIB ?= $(firstword $(wildcard \
    $(LAMMPS_DIR)/lib/liblammps.dylib \
    $(LAMMPS_DIR)/lib/liblammps_serial.dylib \
    $(LAMMPS_DIR)/lib/liblammps.so \
    $(LAMMPS_DIR)/lib/liblammps.a))
ifeq ($(LAMMPS_LIB),)
  LAMMPS_LIB = -llammps
endif

# Embed the library search path so shared LAMMPS installs can be found at runtime.
LIBS = -L$(LAMMPS_DIR)/lib $(LAMMPS_LIB) -Wl,-rpath,$(LAMMPS_DIR)/lib

lammpsecm: run_fibers

# Rebuild the executable when any project source or header changes.
run_fibers: run_simulation.cpp ecm.cpp crosslink.cpp ecm.hpp crosslink.hpp Vec3.hpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) run_simulation.cpp ecm.cpp crosslink.cpp $(LIBS) -o $@

# Remove current and legacy executables; retain generated simulation data.
clean:
	rm -f create_fibers run_fibers

.PHONY: lammpsecm clean
