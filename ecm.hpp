// ecm.hpp
#ifndef ECM_HPP
#define ECM_HPP

#include <array>
#include <stdexcept>
#include <string>
#include <vector>
#include "Vec3.hpp"
#include "crosslink.hpp"

struct ECMParameters {
    int n_fibers;
    int n_beads_per_fiber;
    double bead_spacing;
    double fiber_length;
    double edge_extension;
    int sizex;
    int sizey;
    int sizez;
    int sizex_extended;
    int sizey_extended;
    int sizez_extended;
    double crosslink_density;
    int max_crosslinks_bead;
    double max_crosslink_r;
    double crosslink_quant_step;
    double crosslink_bin_size;
    double mass;
    unsigned seed;
    std::string data_file;
};

struct BondType {
    std::string name;
    double k_spring;
    double rest_length;
};

class ECM {
public:
    ECMParameters params;
    explicit ECM(const std::string &params_file)
    {
        load_ecm_parameters(params_file);
        build_ecm();
        create_initial_crosslinks();
        if (!setup_lammps_from_data_file())
            throw std::runtime_error("LAMMPS setup failed");
    }
    ~ECM();

    ECM(const ECM &) = delete;
    ECM &operator=(const ECM &) = delete;

    void *lammps() { return lmp; }

    std::vector<int> bead_ids;
    std::vector<Vec3> bead_positions;
    std::vector<int> fiber_of_bead;
    std::vector<int> bead_type;
    std::vector<std::array<int, 2>> straight_bonds;
    std::vector<Crosslink> crosslinks;
    std::vector<std::array<int, 3>> angular_bonds;
    std::vector<BondType> bond_types;
    Vec3 box;

private:
    void load_ecm_parameters(const std::string &path);
    bool bead_is_in_edge(const Vec3 &pos);
    void build_ecm();
    void create_initial_crosslinks();
    bool write_initial_data_file();
    bool setup_lammps_from_data_file();
    bool run_lammps_command(const std::string &cmd);

    void *lmp = nullptr;
};

#endif
