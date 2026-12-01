// ecm.hpp
#ifndef ECM_HPP
#define ECM_HPP

#include <string>
#include <vector>
#include "Vec3.hpp"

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
    double mass;
    unsigned seed;
    std::string data_file;
}

class ECM {
public:
    const ECMParameters params;
    explicit ECM(const std::string &params_file) : params(load_ecm_parameters(params_file)) {
            build_ecm();
    }
    
    std::vector<Vec3> bead_positions;
    std::vector<int> fiber_of_bead;
    std::vector<int> bead_type;
    std::vector<std::array<int, 2>> straight_bonds;
    std::vector<std::array<int, 3>> angular_bonds;
    Vec3 box = {params.sizex_extended, params.sizey_extended, params.sizez_extended};
    
private:
    ECMParameters load_ecm_parameters(const std::string &path);
    
    bool bead_is_in_edge(const Vec3 &pos);
    void build_ecm();
}
