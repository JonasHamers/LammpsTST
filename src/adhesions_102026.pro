TARGET = adhesions_102026
MAINFILE = "models/adhesions_102026.cpp"
include(Tissue_Simulation_Toolkit.pri)

# Compile the LAMMPS ECM only into this model.
ECM_DIR = $$PWD/ecm
include(ecm/lammps.pri)

DEFINES += TST_WITH_LAMMPS_ECM

INCLUDEPATH += $$ECM_DIR

SOURCES += $$ECM_DIR/ecm.cpp \
           $$ECM_DIR/crosslinks.cpp \
           $$ECM_DIR/crosslink_types.cpp \
           $$ECM_DIR/initial_crosslinks.cpp \
           $$ECM_DIR/adhesions.cpp \
           $$ECM_DIR/lammps_engine.cpp \
           $$ECM_DIR/lammps_bond_deletion.cpp
