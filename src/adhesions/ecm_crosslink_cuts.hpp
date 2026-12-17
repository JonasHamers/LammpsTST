#pragma once

#include <vector>
#include "ecm_boundary_state.hpp"

// Particle ID to its position in the ECM.
struct ECMCrosslinkCuts {
    std::vector<ParId> ids_1;
    std::vector<ParId> ids_2;
};
