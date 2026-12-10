TARGET = adhesions_102026
MAINFILE = "models/adhesions_102026.cpp"
include(Tissue_Simulation_Toolkit.pri)

# Compile the LAMMPS ECM only into this model.
ECM_DIR = $$clean_path($$PWD/../..)
# Set LAMMPS_DIR and optionally LAMMPS_LIBDIR / LAMMPS_LIBRARY for custom installs.
LAMMPS_DIR = $$(LAMMPS_DIR)
LAMMPS_LIBDIR = $$(LAMMPS_LIBDIR)
LAMMPS_LIBRARY = $$(LAMMPS_LIBRARY)
!isEmpty(LAMMPS_DIR) {
    isEmpty(LAMMPS_LIBDIR): LAMMPS_LIBDIR = $$LAMMPS_DIR/lib
    isEmpty(LAMMPS_LIBRARY): LAMMPS_LIBRARY = lammps_serial
    INCLUDEPATH += $$LAMMPS_DIR/include
    LIBS += -L$$LAMMPS_LIBDIR -l$$LAMMPS_LIBRARY
    QMAKE_LFLAGS += -Wl,-rpath,$$LAMMPS_LIBDIR
} else:system(pkg-config --exists liblammps_serial) {
    CONFIG += link_pkgconfig
    PKGCONFIG += liblammps_serial
} else:system(pkg-config --exists liblammps) {
    CONFIG += link_pkgconfig
    PKGCONFIG += liblammps
} else {
    error("LAMMPS not found: install a serial LAMMPS pkg-config file or set LAMMPS_DIR, LAMMPS_LIBDIR and LAMMPS_LIBRARY")
}

DEFINES += TST_WITH_LAMMPS_ECM

INCLUDEPATH += $$ECM_DIR

SOURCES += $$ECM_DIR/ecm.cpp \
           $$ECM_DIR/crosslinks.cpp \
           $$ECM_DIR/adhesions.cpp \
           $$ECM_DIR/lammps_engine.cpp \
           $$ECM_DIR/lammps_bond_deletion.cpp

