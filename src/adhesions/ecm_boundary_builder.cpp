#ifdef TST_WITH_LAMMPS_ECM

#include "ecm_boundary_builder.hpp"
#include "ecm.hpp"
#include "crosslink_types.hpp"

#include <unordered_set>
#include <cmath>

std::vector<std::size_t> ECMBoundaryBuilder::find_required_beads(
    const ECM &ecm) const {

    std::unordered_set<std::size_t> required;

    // Include every adhesion, even if it has no connected springs.
    for (std::size_t i = 0; i < ecm.bead_is_adhesion.size(); ++i) {
        if (ecm.bead_is_adhesion[i])
            required.insert(i);
    }

    // Include both ends of each fiber bond touching an adhesion.
    for (const auto &bond : ecm.fiber_stretching_pairs) {
        if (ecm.bead_is_adhesion.at(bond[0]) ||
            ecm.bead_is_adhesion.at(bond[1])) {
            required.insert(bond[0]);
            required.insert(bond[1]);
        }
    }

    // Include both ends of each crosslink touching an adhesion.
    for (const auto &crosslink : ecm.crosslinks) {
        if (ecm.bead_is_adhesion.at(crosslink.bead_a) ||
            ecm.bead_is_adhesion.at(crosslink.bead_b)) {
            required.insert(crosslink.bead_a);
            required.insert(crosslink.bead_b);
        }
    }

    // Include all three beads of each angle touching an adhesion.
    for (const auto &angle : ecm.fiber_bending_triplets) {
        if (ecm.bead_is_adhesion.at(angle[0]) ||
            ecm.bead_is_adhesion.at(angle[1]) ||
            ecm.bead_is_adhesion.at(angle[2])) {
            required.insert(angle[0]);
            required.insert(angle[1]);
            required.insert(angle[2]);
        }
    }

    return std::vector<std::size_t>(required.begin(), required.end());
}

ECMBoundaryState ECMBoundaryBuilder::build(const ECM &ecm) const {
    ECMBoundaryState boundary;

    const auto required = find_required_beads(ecm);
    boundary.particles.reserve(required.size());

    ecm.VisitSelectedBeadPositions(
        required,
        [&](std::size_t bead_index, const double *position) {
            const int id = ecm.bead_lammps_ids.at(bead_index);

            ParticleType type = ParticleType::free;
            if (ecm.bead_is_adhesion.at(bead_index))
                type = ParticleType::adhesion;
            else if (ecm.bead_is_frozen.at(bead_index))
                type = ParticleType::boundary;

            Particle particle(id, ParPos(position[0], position[1]), type);
            particle.size = 0;
            boundary.particles.emplace(id, particle);
        });
    
    // Add fiber bonds that touch at least one adhesion.
    for (std::size_t i = 0; i < ecm.fiber_stretching_pairs.size(); ++i) {
        const auto &bond = ecm.fiber_stretching_pairs[i];
        const int first = bond[0];
        const int second = bond[1];

        if (!ecm.bead_is_adhesion.at(first) &&
            !ecm.bead_is_adhesion.at(second))
            continue;

        const int material = ecm.BeadFiberType(first);
        const auto &parameters = ecm.par.ecm.fiber_type_parameters.at(material);

        boundary.bond_types.emplace(
            material,
            BondType(parameters.stretching_rest_length,
                     parameters.stretching_stiffness));

        boundary.bonds.emplace(
            static_cast<BondId>(i),
            Bond(ecm.bead_lammps_ids.at(first),
                 ecm.bead_lammps_ids.at(second),
                 material));
    }
    
    // Add crosslinks that touch at least one adhesion.
    for (std::size_t i = 0; i < ecm.crosslinks.size(); ++i) {
        const auto &crosslink = ecm.crosslinks[i];
        const int first = crosslink.bead_a;
        const int second = crosslink.bead_b;

        if (!ecm.bead_is_adhesion.at(first) &&
            !ecm.bead_is_adhesion.at(second))
            continue;

        const auto &type = ecm.crosslink_types.at(crosslink.crosslink_type_index);
        const auto &parameters = ecm.par.ecm.crosslink_parameters.at(type.parameter_index);

        const int bond_type_id =
            static_cast<int>(ecm.par.ecm.fiber_type_parameters.size()) +
            crosslink.crosslink_type_index;

        boundary.bond_types.emplace(
            bond_type_id,
            BondType(CrosslinkRestLength(parameters, type.rest_length_bin),
                     parameters.stiffness));

        const BondId bond_id =
            static_cast<BondId>(ecm.fiber_stretching_pairs.size() + i);

        boundary.bonds.emplace(
            bond_id,
            Bond(ecm.bead_lammps_ids.at(first),
                 ecm.bead_lammps_ids.at(second),
                 bond_type_id));
    }
    
    // Add fiber angles that touch at least one adhesion.
    for (std::size_t i = 0; i < ecm.fiber_bending_triplets.size(); ++i) {
        const auto &angle = ecm.fiber_bending_triplets[i];

        if (!ecm.bead_is_adhesion.at(angle[0]) &&
            !ecm.bead_is_adhesion.at(angle[1]) &&
            !ecm.bead_is_adhesion.at(angle[2]))
            continue;

        const int material = ecm.BeadFiberType(angle[0]);
        const auto &parameters = ecm.par.ecm.fiber_type_parameters.at(material);

        // ECM input stores degrees; the CPM angle calculation uses radians.
        const double rest_angle =
            parameters.bending_rest_angle * std::acos(-1.0) / 180.0;

        boundary.angle_cst_types.emplace(
            material,
            AngleCstType(rest_angle, parameters.bending_stiffness));

        boundary.angle_csts.emplace(
            static_cast<AngleCstId>(i),
            AngleCst(ecm.bead_lammps_ids.at(angle[0]),
                     ecm.bead_lammps_ids.at(angle[1]),
                     ecm.bead_lammps_ids.at(angle[2]),
                     material));
    }

    return boundary;
}

#endif
