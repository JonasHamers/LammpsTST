/** @file crosslink_types.hpp
 * @brief Crosslink records, material-pair lookup, and rest-length quantization.
 */
#ifndef CROSSLINK_TYPES_HPP
#define CROSSLINK_TYPES_HPP

#include <vector>

struct CrosslinkParameters;

/** @brief Registry entry referring to parameters, without copying physical coefficients. */
struct CrosslinkType {
    int parameter_index;  ///< Index in par.ecm.crosslink_parameters.
    int rest_length_bin;  ///< Zero-based bin; nominal length is (bin + 1) times the spacing.
};

/** @brief One crosslink; endpoints index C++ bead records, independently of LAMMPS storage. */
struct Crosslink {
    int bead_a;  ///< Zero-based first bead index.
    int bead_b;  ///< Zero-based second bead index.
    int crosslink_type_index;  ///< Zero-based index in the shared CrosslinkType registry.
};

/**
 * @brief Count the positive quantized lengths not exceeding a pair cutoff.
 * @param parameters Validated material-pair settings.
 * @return Number of available bins; throws for an unsupported table size or precision.
 */
int CrosslinkBinCount(const CrosslinkParameters &parameters);

/**
 * @brief Calculate an equilibrium length from its authoritative spacing.
 * @param parameters Validated material-pair settings.
 * @param bin Zero-based valid rest-length bin.
 * @return Equilibrium length rounded to nine decimal places.
 */
double CrosslinkRestLength(const CrosslinkParameters &parameters, int bin);

/**
 * @brief Find an enabled unordered material pair.
 * @param parameters Material-pair table.
 * @param material_a First zero-based fiber type.
 * @param material_b Second zero-based fiber type.
 * @return Table index, or -1 when the pair is disabled.
 */
int FindCrosslinkParameters(const std::vector<CrosslinkParameters> &parameters, int material_a, int material_b);

/**
 * @brief Select the closest available quantized length for a material pair.
 * @param parameters Authoritative pair settings.
 * @param types Shared registry, ordered by pair and increasing rest-length bin.
 * @param parameter_index Enabled pair's table index.
 * @param distance Separation at formation.
 * @return Registry index; midpoint ties choose the larger rest length.
 */
int QuantizedCrosslinkType(const std::vector<CrosslinkParameters> &parameters,
                            const std::vector<CrosslinkType> &types,
                            int parameter_index, double distance);

#endif
