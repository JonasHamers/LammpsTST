/** @file adhesions.hpp
 * @brief Selection of adhesion beads from live ECM positions.
 */
#ifndef ADHESIONS_HPP
#define ADHESIONS_HPP

#include <cstddef>
#include <functional>
#include <random>
#include <vector>

class LammpsEngine;

/** @brief Find and randomly select eligible adhesion beads. */
class AdhesionModel {
public:
    /**
     * @brief Initialize the random number generator for adhesion bead selection.
     * @param seed Seed for the selection random number generator.
     */
    explicit AdhesionModel(unsigned seed) : rng_(seed) {}
    
    /**
     * @brief Find unfrozen beads in the adhesion zone that are not already adhesions.
     * @param engine LAMMPS engine used to read live bead positions.
     * @param bead_lammps_ids Stable one-based LAMMPS IDs indexed by C++ bead index.
     * @param bead_is_frozen Whether each bead is frozen, indexed by C++ bead index.
     * @param bead_is_adhesion Whether each bead is already an adhesion, indexed by C++ bead index.
     * @param in_adhesion_zone Callback that returns true for integer CPM pixel coordinates (x, y) in the adhesion zone.
     * @return Zero-based C++ bead indices of all eligible beads.
     * @pre Both flag arrays have one entry per element of bead_lammps_ids in the same order.
     * @throws std::runtime_error If a bead's planar coordinates cannot be converted to pixel indices.
     * @note CPM pixel lookup uses the floor of each bead's x and y coordinates.
     */
    std::vector<std::size_t> FindCandidates(
        const LammpsEngine &engine,
        const std::vector<int> &bead_lammps_ids,
        const std::vector<unsigned char> &bead_is_frozen,
        const std::vector<unsigned char> &bead_is_adhesion,
        const std::function<bool(int, int)> &in_adhesion_zone) const;

    /**
     * @brief Randomly select up to the requested number of eligible adhesion beads.
     * @param engine LAMMPS engine used to read live bead positions.
     * @param bead_lammps_ids Stable one-based LAMMPS IDs indexed by C++ bead index.
     * @param bead_is_frozen Whether each bead is frozen, indexed by C++ bead index.
     * @param bead_is_adhesion Whether each bead is already an adhesion, indexed by C++ bead index.
     * @param in_adhesion_zone Callback that returns true for integer CPM pixel coordinates (x, y) in the adhesion zone.
     * @param requested Maximum number of beads to select.
     * @return Zero-based C++ bead indices in shuffled order.
     * @pre Both flag arrays have one entry per element of bead_lammps_ids in the same order.
     * @throws std::runtime_error If a bead's planar coordinates cannot be converted to pixel indices.
     * @note CPM pixel lookup uses the floor of each bead's x and y coordinates.
     */
    std::vector<std::size_t> SelectCandidates(
        const LammpsEngine &engine,
        const std::vector<int> &bead_lammps_ids,
        const std::vector<unsigned char> &bead_is_frozen,
        const std::vector<unsigned char> &bead_is_adhesion,
        const std::function<bool(int, int)> &in_adhesion_zone,
        std::size_t requested);
    
private:
    std::mt19937 rng_;  ///< Random number generator for adhesion bead selection.
};
#endif
