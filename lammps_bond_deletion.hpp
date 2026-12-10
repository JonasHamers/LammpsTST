/** Bulk deletion of exact bond pairs for the serial LAMMPS adapter. */
#ifndef LAMMPS_BOND_DELETION_HPP
#define LAMMPS_BOND_DELETION_HPP

#include <functional>
#include <string>
#include <vector>

struct LammpsBondToDelete {
    int atom_a;
    int atom_b;
    int type;
};

// Returns false only when the LAMMPS layout is unsupported, before any mutation.
// Throws on invalid topology or a failed cleanup; never retry after a cleanup failure.
bool delete_lammps_bonds_bulk(
    void *lmp, const std::vector<LammpsBondToDelete> &bonds,
    const std::function<void(const std::string &)> &command,
    std::string &fallback_reason);

#endif
