TARGET = adhesions_102026
MAINFILE = "models/adhesions_102026.cpp"
include(Tissue_Simulation_Toolkit.pri)

# Compile the LAMMPS ECM only into this model.
ECM_DIR = $$clean_path($$PWD/../..)
LAMMPS_DIR = /opt/homebrew

DEFINES += TST_WITH_LAMMPS_ECM

INCLUDEPATH += $$ECM_DIR \
               $$LAMMPS_DIR/include

SOURCES += $$ECM_DIR/ecm.cpp \
           $$ECM_DIR/crosslinks.cpp \
           $$ECM_DIR/adhesions.cpp \
           $$ECM_DIR/lammps_engine.cpp \
           $$ECM_DIR/lammps_bond_deletion.cpp

LIBS += -L$$LAMMPS_DIR/lib -llammps_serial
QMAKE_LFLAGS += -Wl,-rpath,$$LAMMPS_DIR/lib
