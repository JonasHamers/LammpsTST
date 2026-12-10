/** @file ecm_types.hpp
 * @brief Shared parameter records and borrowed network views; no simulation engine ownership.
 */
#ifndef ECM_TYPES_HPP
#define ECM_TYPES_HPP
#include <array>
#include <string>
#include <vector>
#include "Vec3.hpp"
#include "crosslinks.hpp"

/**
 * @brief Geometry and mechanics shared by every fiber of one indexed type.
 * @note Read from seven required fiberN_* settings; angles are specified in degrees.
 */
struct FiberTypeParameters {
    int count;  ///< Number of fibers of this type.
    double length;  ///< Initial straight contour length.
    int beads_per_fiber;  ///< Number of beads in each fiber; at least two.
    double stretching_stiffness;  ///< Physical two-bead spring stiffness.
    double stretching_rest_length;  ///< Equilibrium length, independent of initial geometric spacing.
    double bending_stiffness;  ///< Physical three-bead angular stiffness.
    double bending_rest_angle;  ///< Equilibrium bending angle in degrees, in (0, 180].
};

/**
 * @brief Input settings and derived geometry in LAMMPS LJ simulation units.
 * @note sizez == 1 selects two-dimensional geometry.
 * @note Crosslink pair rows and shared settings are supplied by the parameter file.
 */
struct ECMParameters {

    std::vector<FiberTypeParameters> fiber_type_parameters;  ///< Contiguous fiber1_, fiber2_, ... definitions.
    int fiber_count;  ///< Derived total number of fibers across all types.
    double edge_extension;  ///< Ceiling of the largest type's contour length.

    int sizex;  ///< Interior x length.
    int sizey;  ///< Interior y length.
    int sizez;  ///< Interior z length; 1 selects a planar network.
    int sizex_extended;  ///< Interior x length plus two boundary strips.
    int sizey_extended;  ///< Interior y length plus two boundary strips.
    int sizez_extended;  ///< Extended z length, or 1 for planar geometry.

    std::vector<CrosslinkParameters> crosslink_parameters;  ///< Authoritative enabled material-pair settings.
    int crosslink_max_per_bead;  ///< Total endpoint cap across all pairs.
    double crosslink_formation_rate_constant;  ///< Required PDE crosslink formation-rate coefficient from the parameter file.
    double md_timestep = 0.001;  ///< Brownian integration timestep.
    double md_thermal_energy = 0.01;  ///< Brownian thermal energy; kB equals 1 in LJ units.
    double md_drag_coefficient = 10.0;  ///< Isotropic translational drag coefficient.
    bool boundary_fix_all = true;  ///< Freeze all exterior strips; overrides the individual top/bottom flags.
    bool boundary_fix_bottom = false;  ///< Freeze beads below the interior when boundary_fix_all is false.
    bool boundary_fix_top = false;  ///< Freeze beads above the interior when boundary_fix_all is false.

    double mass;  ///< Particle mass written to the data file; initialized to 1.
    unsigned seed;  ///< Seed for geometry, initial sampling, PDE sampling, and Brownian motion.
    std::string data_file;  ///< Initial LAMMPS data-file path, overwritten during construction.
};

/**
 * @brief Read-only references to the network owned by ECM; this view copies no bead arrays.
 * @note Valid while the owning ECM exists; do not retain element references across topology updates.
 */
struct ECMNetworkView {
    const std::vector<int> &bead_lammps_ids;  ///< Stable engine IDs indexed by C++ bead index.
    const std::vector<Vec3> &initial_bead_positions;  ///< Reference geometry, not current positions.
    const std::vector<int> &bead_fiber_indices;  ///< Individual fiber index of each bead.
    const std::vector<int> &fiber_type_indices;  ///< Material index of each individual fiber.
    const std::vector<unsigned char> &bead_is_frozen;  ///< Boundary mobility flags.
    const std::vector<std::array<int, 2>> &fiber_stretching_pairs;  ///< Fiber stretching endpoints.
    const std::vector<std::array<int, 3>> &fiber_bending_triplets;  ///< Fiber bending endpoints.
    const std::vector<Crosslink> &crosslinks;  ///< Successfully inserted crosslinks.
    const std::vector<CrosslinkType> &crosslink_types;  ///< Pair/bin registry without physical copies.
    const Vec3 &box;  ///< Extended box lengths.

    /**
     * @brief Resolve one bead's material using the two membership mappings.
     * @param bead_index Zero-based C++ bead index.
     * @return Zero-based material parameter index.
     */
    int bead_fiber_type(int bead_index) const {
        return fiber_type_indices.at(bead_fiber_indices.at(bead_index));
    }
};
#endif
