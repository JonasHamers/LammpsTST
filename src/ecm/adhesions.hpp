#ifndef ADHESIONS_HPP
#define ADHESIONS_HPP

#include <cstddef>
#include <functional>
#include <random>
#include <vector>

class LammpsEngine;

class AdhesionModel {
public:
    explicit AdhesionModel(unsigned seed) : rng_(seed) {}
    
    std::vector<std::size_t> find_candidates(
        const LammpsEngine &engine,
        const std::vector<int> &bead_lammps_ids,
        const std::vector<unsigned char> &bead_is_frozen,
        const std::vector<unsigned char> &bead_is_adhesion,
        const std::function<bool(int, int)> &in_adhesion_zone) const;

    std::vector<std::size_t> select_candidates(
        const LammpsEngine &engine,
        const std::vector<int> &bead_lammps_ids,
        const std::vector<unsigned char> &bead_is_frozen,
        const std::vector<unsigned char> &bead_is_adhesion,
        const std::function<bool(int, int)> &in_adhesion_zone,
        std::size_t requested);
    
private:
    
    std::mt19937 rng_;
};
#endif
