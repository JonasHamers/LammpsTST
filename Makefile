# Build the standalone ECM driver with: make lammpsecm
# Override CXX, CXXFLAGS, LAMMPS_DIR, or LAMMPS_LIB for another installation.
# Select the compiler, language standard, warnings, and installation prefix.
CXX      ?= g++
CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra
LAMMPS_DIR ?= $(firstword $(wildcard /opt/homebrew /usr/local))

INCLUDES = -I$(LAMMPS_DIR)/include

# Detect common library names; use linker lookup when no file is detected.
LAMMPS_LIB ?= $(firstword $(wildcard \
    $(LAMMPS_DIR)/lib/liblammps.dylib \
    $(LAMMPS_DIR)/lib/liblammps_serial.dylib \
    $(LAMMPS_DIR)/lib/liblammps.so \
    $(LAMMPS_DIR)/lib/liblammps.a))
ifeq ($(LAMMPS_LIB),)
  LAMMPS_LIB = -llammps
endif

# Embed the installation library path for shared-library loading at runtime.
LIBS = -L$(LAMMPS_DIR)/lib $(LAMMPS_LIB) -Wl,-rpath,$(LAMMPS_DIR)/lib

# Expose the convenience build target.
lammpsecm: run_fibers

PARAMETER_DIR = tst-cpm-pde/src/parameters
FIBER_SOURCES = run_simulation.cpp ecm.cpp crosslinks.cpp adhesions.cpp lammps_engine.cpp lammps_bond_deletion.cpp \
    $(PARAMETER_DIR)/parameter.cpp $(PARAMETER_DIR)/parameter_file.cpp
FIBER_HEADERS = ecm.hpp crosslinks.hpp adhesions.hpp lammps_engine.hpp lammps_bond_deletion.hpp ecm_types.hpp Vec3.hpp \
    $(wildcard $(PARAMETER_DIR)/*.hpp) $(PARAMETER_DIR)/parameter.tpp

run_fibers: $(FIBER_SOURCES) $(FIBER_HEADERS)
	$(CXX) $(CXXFLAGS) $(INCLUDES) $(FIBER_SOURCES) $(LIBS) -o $@

# Explicitly run the focused integration tests; not part of a normal build.
test-lammps-delete: lammps_delete_tests/test_bond_deletion
	./lammps_delete_tests/test_bond_deletion

lammps_delete_tests/test_bond_deletion: lammps_delete_tests/test_bond_deletion.cpp lammps_bond_deletion.cpp lammps_bond_deletion.hpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) -I. lammps_delete_tests/test_bond_deletion.cpp lammps_bond_deletion.cpp $(LIBS) -o $@

# Remove current/legacy executables while retaining simulation outputs.
clean:
	rm -f create_fibers run_fibers lammps_delete_tests/test_bond_deletion

.PHONY: lammpsecm clean test-lammps-delete
