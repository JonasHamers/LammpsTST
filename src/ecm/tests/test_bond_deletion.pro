TEMPLATE = app
TARGET = test_bond_deletion
CONFIG += console c++17
CONFIG -= app_bundle
QT -= core gui

DESTDIR = ../bin
OBJECTS_DIR = ../build_files/$$TARGET

include(../lammps.pri)
INCLUDEPATH += $$PWD/..
SOURCES += $$PWD/test_bond_deletion.cpp \
           $$PWD/../lammps_bond_deletion.cpp
