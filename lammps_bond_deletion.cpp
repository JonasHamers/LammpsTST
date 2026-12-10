/** Exact batched bond deletion for the serial LAMMPS library interface. */
#include "lammps_bond_deletion.hpp"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <map>
#include <stdexcept>
#include <tuple>
#include <vector>
#include <lammps/library.h>

namespace {
using Key = std::tuple<std::int64_t, std::int64_t, int>;

Key bond_key(std::int64_t a, std::int64_t b, int type) {
    return {std::min(a, b), std::max(a, b), type};
}

// delete_bonds with remove also removes inactive higher-order interactions.
bool contains_inactive(void *lmp, const char *count_name, const char *type_name, int nlocal) {
    const auto *counts = static_cast<const int *>(lammps_extract_atom(lmp, count_name));
    const auto *types = static_cast<int **>(lammps_extract_atom(lmp, type_name));
    if (!counts || !types) return false;
    for (int i = 0; i < nlocal; ++i)
        for (int j = 0; j < counts[i]; ++j)
            if (types[i][j] <= 0) return true;
    return false;
}

template <typename Tag>
bool mark_and_remove(void *lmp, const std::vector<LammpsBondToDelete> &bonds,
                     const std::function<void(const std::string &)> &command,
                     int nlocal, int newton, std::string &fallback_reason) {
    const auto *tags = static_cast<const Tag *>(lammps_extract_atom(lmp, "id"));
    const auto *counts = static_cast<const int *>(lammps_extract_atom(lmp, "num_bond"));
    auto **types = static_cast<int **>(lammps_extract_atom(lmp, "bond_type"));
    auto **partners = static_cast<Tag **>(lammps_extract_atom(lmp, "bond_atom"));
    if (!tags || !counts || !types || !partners) {
        fallback_reason = "LAMMPS did not expose the required atom or bond arrays";
        return false;
    }

    std::map<Key, int> selected;
    for (const auto &bond : bonds) {
        if (bond.atom_a <= 0 || bond.atom_b <= 0 || bond.atom_a == bond.atom_b || bond.type <= 0)
            throw std::invalid_argument("Invalid bond in deletion list");
        if (!selected.emplace(bond_key(bond.atom_a, bond.atom_b, bond.type), 0).second)
            throw std::invalid_argument("Duplicate bond in deletion list");
    }

    std::vector<int *> matches;
    for (int i = 0; i < nlocal; ++i) {
        for (int j = 0; j < counts[i]; ++j) {
            int &type = types[i][j];
            if (type <= 0)
                throw std::runtime_error("Bulk bond deletion cannot run with inactive bonds");
            const auto found = selected.find(bond_key(tags[i], partners[i][j], type));
            if (found != selected.end()) {
                ++found->second;
                matches.push_back(&type);
            }
        }
    }
    const int copies = newton ? 1 : 2;
    for (const auto &entry : selected)
        if (entry.second != copies)
            throw std::runtime_error("Selected bond is missing or duplicated in LAMMPS");

    if (contains_inactive(lmp, "num_angle", "angle_type", nlocal) ||
        contains_inactive(lmp, "num_dihedral", "dihedral_type", nlocal) ||
        contains_inactive(lmp, "num_improper", "improper_type", nlocal))
        throw std::runtime_error("Bulk bond deletion cannot run with inactive angles, dihedrals or impropers");

    // LAMMPS uses a negative bond type for an inactive bond. Its own cleanup
    // removes these records, updates counts and rebuilds special neighbors once.
    for (int *type : matches) *type = -*type;
    try {
        command("delete_bonds all stats remove special");
    } catch (const std::exception &error) {
        // Cleanup may have partially changed topology; do not retry or continue MD.
        throw std::runtime_error(std::string("LAMMPS bulk bond cleanup failed; simulation topology may be inconsistent: ") + error.what());
    }
    return true;
}
} // namespace

bool delete_lammps_bonds_bulk(
    void *lmp, const std::vector<LammpsBondToDelete> &bonds,
    const std::function<void(const std::string &)> &command,
    std::string &fallback_reason) {
    fallback_reason.clear();
    if (bonds.empty()) return true;
    const int nlocal = lammps_extract_setting(lmp, "nlocal");
    const int newton = lammps_extract_setting(lmp, "newton_bond");
    if (nlocal < 0 || static_cast<double>(nlocal) != lammps_get_natoms(lmp) ||
        lammps_extract_setting(lmp, "world_size") != 1) {
        fallback_reason = "the fast path requires a serial LAMMPS instance with all atoms local";
        return false;
    }
    if (lammps_extract_setting(lmp, "kokkos_active") != 0) {
        fallback_reason = "Kokkos is active or its status is unavailable";
        return false;
    }
    if (newton != 0 && newton != 1) {
        fallback_reason = "the LAMMPS Newton bond setting is unavailable";
        return false;
    }
    if (lammps_extract_atom_datatype(lmp, "num_bond") != LAMMPS_INT ||
        lammps_extract_atom_datatype(lmp, "bond_type") != LAMMPS_INT_2D) {
        fallback_reason = "LAMMPS bond counts or types have an unsupported array layout";
        return false;
    }

    // Cleanup also removes inactive higher-order interactions, so those arrays
    // must be inspectable whenever the corresponding interaction types exist.
    struct TopologyArrays { const char *setting; const char *count; const char *type; };
    for (const auto &entry : {TopologyArrays{"nangletypes", "num_angle", "angle_type"},
                              TopologyArrays{"ndihedraltypes", "num_dihedral", "dihedral_type"},
                              TopologyArrays{"nimpropertypes", "num_improper", "improper_type"}}) {
        const int ntypes = lammps_extract_setting(lmp, entry.setting);
        if (ntypes < 0 ||
            (ntypes > 0 &&
             (lammps_extract_atom_datatype(lmp, entry.count) != LAMMPS_INT ||
              lammps_extract_atom_datatype(lmp, entry.type) != LAMMPS_INT_2D ||
              !lammps_extract_atom(lmp, entry.count) || !lammps_extract_atom(lmp, entry.type)))) {
            fallback_reason = std::string("cannot inspect higher-order topology: ") + entry.type;
            return false;
        }
    }

    const int id_type = lammps_extract_atom_datatype(lmp, "id");
    const int partner_type = lammps_extract_atom_datatype(lmp, "bond_atom");
    if (id_type == LAMMPS_INT && partner_type == LAMMPS_INT_2D)
        return mark_and_remove<int>(lmp, bonds, command, nlocal, newton, fallback_reason);
    if (id_type == LAMMPS_INT64 && partner_type == LAMMPS_INT64_2D)
        return mark_and_remove<std::int64_t>(lmp, bonds, command, nlocal, newton, fallback_reason);
    fallback_reason = "LAMMPS atom IDs and bond partner IDs have unsupported or mismatched types";
    return false;
}
