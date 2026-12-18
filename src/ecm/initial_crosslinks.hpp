/** @file initial_crosslinks.hpp
 * @brief Initial crosslink selection from reference geometry.
 */
#ifndef INITIAL_CROSSLINKS_HPP
#define INITIAL_CROSSLINKS_HPP

#include "crosslink_types.hpp"

struct ECMNetworkView;
struct SimulationParameters;

/**
 * @brief Select the initial density target for each enabled material pair.
 * @param par Simulation settings containing the density targets, shared degree cap, and seed.
 * @param network Initial bead positions and material membership with registered crosslink types.
 * @return Initial crosslinks in weighted selection order.
 * @throws std::runtime_error If the weighted selection cannot meet all targets.
 * @note Same-fiber and already fiber-bonded pairs are eligible. The initial random stream
 *       starts from the configured seed for each call and is independent of remodeling.
 */
std::vector<Crosslink> SelectInitialCrosslinks(
    const SimulationParameters &par, const ECMNetworkView &network);

#endif
