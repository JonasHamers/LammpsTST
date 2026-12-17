#pragma once

#include "vec2.hpp"
#include "ecm_boundary_state.hpp"
//#include "cell_ecm_interactions.hpp"
#include <vector>
//#include <unordered_map>

// Particle ID to its position in the ECM.
struct ECMCrosslinkPosition {
    ParId id_1;
    ParPos pos_1;
    ParId id_2;
    ParPos pos_2;
    double r0;
};

struct ECMCrosslinkPositions {
    std::vector<ECMCrosslinkPosition> positions;
    
    //void update_particle_locations(CellECMInteractions const &interactions);
};
