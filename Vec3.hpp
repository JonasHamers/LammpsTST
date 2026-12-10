/** @file Vec3.hpp
 * @brief Cartesian storage shared by geometry and crosslink sampling.
 */
#pragma once

/**
 * @brief Three Cartesian coordinates or box lengths in simulation distance units.
 */
struct Vec3 {
    double x;  ///< X coordinate or extent.
    double y;  ///< Y coordinate or extent.
    double z;  ///< Z coordinate or extent.
};
