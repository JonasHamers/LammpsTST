/// Store Cartesian coordinates shared by network generation and crosslink sampling.
///
/// Values use the same distance units as the LAMMPS data file. This aggregate
/// provides storage only; it performs no vector arithmetic or validation.
#pragma once

/// Cartesian position or box dimensions in simulation distance units.
struct Vec3 {
    double x;
    double y;
    double z;
};
