#include "initial_conditions.hpp"

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>

#include <lammps/library.h>

namespace {

bool write_data_file(const ECM &ecm)
{
    std::ofstream out(ecm.params.data_file);
    if (!out)
        return false;

    out << std::setprecision(15);

    out << "LAMMPS data file: " << ecm.params.n_fibers << " fibers of "
        << ecm.params.n_beads_per_fiber << " beads\n\n";
    out << ecm.bead_positions.size() << " atoms\n";
    out << ecm.straight_bonds.size() << " bonds\n";
    out << ecm.angular_bonds.size() << " angles\n\n";
    out << "2 atom types\n";
    out << "1 bond types\n";
    out << "1 angle types\n\n";
    out << "0.0 " << ecm.box.x << " xlo xhi\n";
    out << "0.0 " << ecm.box.y << " ylo yhi\n";
    out << "0.0 " << ecm.box.z << " zlo zhi\n\n";

    out << "Masses\n\n";
    out << "1 " << ecm.params.mass << "\n";
    out << "2 " << ecm.params.mass << "\n\n";

    out << "Atoms # molecular\n\n";
    for (std::size_t i = 0; i < ecm.bead_positions.size(); ++i) {
        const Vec3 &p = ecm.bead_positions[i];
        out << ecm.bead_ids[i] << " " << (ecm.fiber_of_bead[i] + 1) << " " << ecm.bead_type[i]
            << " " << p.x << " " << p.y << " " << p.z << "\n";
    }

    out << "\nBonds\n\n";
    for (std::size_t i = 0; i < ecm.straight_bonds.size(); ++i)
        out << (i + 1) << " 1 " << ecm.straight_bonds[i][0] << " " << ecm.straight_bonds[i][1] << "\n";

    out << "\nAngles\n\n";
    for (std::size_t i = 0; i < ecm.angular_bonds.size(); ++i)
        out << (i + 1) << " 1 " << ecm.angular_bonds[i][0] << " " << ecm.angular_bonds[i][1]
            << " " << ecm.angular_bonds[i][2] << "\n";

    return static_cast<bool>(out);
}

bool run_lammps_command(void *lmp, const std::string &cmd)
{
    lammps_command(lmp, cmd.c_str());
    if (!lammps_has_error(lmp))
        return true;

    char buffer[512];
    lammps_get_last_error_message(lmp, buffer, sizeof(buffer));
    std::fprintf(stderr, "LAMMPS error after '%s': %s\n", cmd.c_str(), buffer);
    return false;
}

}  // namespace

bool create_initial_conditions(const ECM &ecm)
{
    if (!write_data_file(ecm)) {
        std::fprintf(stderr, "error: cannot write %s\n", ecm.params.data_file.c_str());
        return false;
    }

    const long frozen = std::count(ecm.bead_type.begin(), ecm.bead_type.end(), 1);

    void *lmp = lammps_open_no_mpi(0, nullptr, nullptr);
    if (!lmp) {
        std::fprintf(stderr, "error: cannot initialize LAMMPS\n");
        return false;
    }

    const bool is_2d = ecm.params.sizez == 1.0;

    bool ok = true;
    ok = ok && run_lammps_command(lmp, "units lj");
    ok = ok && run_lammps_command(lmp, "atom_style molecular");
    ok = ok && run_lammps_command(lmp, "atom_modify map yes");
    if (is_2d)
        ok = ok && run_lammps_command(lmp, "dimension 2");
    ok = ok && run_lammps_command(lmp, is_2d ? "boundary f f p" : "boundary f f f");
    ok = ok && run_lammps_command(lmp, "read_data " + ecm.params.data_file);

    if (ok) {
        std::printf("initial conditions verified: %g beads in %s (%ld frozen boundary beads)\n",
                    lammps_get_natoms(lmp), ecm.params.data_file.c_str(), frozen);
    }

    lammps_close(lmp);
    return ok;
}

int main(int argc, char **argv)
{
    const char *params_path = argc > 1 ? argv[1] : "params.txt";

    try {
        ECM ecm(params_path);
        return create_initial_conditions(ecm) ? 0 : 1;
    } catch (const std::exception &e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
}
