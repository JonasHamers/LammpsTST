/** @file ecm_types.hpp
 * @brief Shared parameter records and borrowed network views; no simulation engine ownership.
 */
#ifndef ECM_TYPES_HPP
#define ECM_TYPES_HPP
#include <array>
#include <string>
#include <vector>
#include "Vec3.hpp"
#include "crosslink_types.hpp"

/** @brief Geometry and counts derived from the shared simulation parameters. */
struct ECMGeometry {
    int fiber_count = 0;
    Vec3 active_lower{};
    Vec3 active_upper{};
    Vec3 box_lower{};
    Vec3 box_upper{};
    std::array<int, 3> grid_origin{};  ///< Physical coordinate of extended grid index zero.
    int sizex_extended = 0;
    int sizey_extended = 0;
    int sizez_extended = 0;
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
    const ECMGeometry &geometry;  ///< Extended grid and fiber count.

    /**
     * @brief Resolve one bead's material using the two membership mappings.
     * @param bead_index Zero-based C++ bead index.
     * @return Zero-based material parameter index.
     */
    int BeadFiberType(int bead_index) const {
        return fiber_type_indices.at(bead_fiber_indices.at(bead_index));
    }
};
#endif
