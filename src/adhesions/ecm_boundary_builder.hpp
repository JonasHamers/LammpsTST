#pragma once

#include "ecm_boundary_state.hpp"

#include <cstddef>
#include <vector>

class ECM;

class ECMBoundaryBuilder {
public:
    ECMBoundaryState build(const ECM &ecm) const;
    
private:
    std::vector<std::size_t> find_required_beads(const ECM &ecm) const;
};
