// Material-pair lookup and rest-length binning shared by setup and remodeling.
#include "crosslink_types.hpp"
#include "../parameters/simulation_parameters.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

int CrosslinkBinCount(const CrosslinkParameters &parameters) {
    // Tolerance retains a mathematically integral ratio despite binary rounding.
    const double ratio = parameters.max_distance / parameters.rest_length_step;
    const double count = std::floor(ratio + 1e-12);
    if (!std::isfinite(count) || count < 1 || count > std::numeric_limits<int>::max() ||
        CrosslinkRestLength(parameters, 0) <= 0)
        throw std::invalid_argument("Unsupported crosslink rest-length table size or precision");
    return static_cast<int>(count);
}

double CrosslinkRestLength(const CrosslinkParameters &parameters, int bin) {
    return std::round((bin + 1.0) * parameters.rest_length_step * 1e9) / 1e9;
}

int FindCrosslinkParameters(const std::vector<CrosslinkParameters> &parameters, int material_a, int material_b) {
    if (material_a > material_b) std::swap(material_a, material_b);
    for (std::size_t i = 0; i < parameters.size(); ++i)
        if (parameters[i].material_a == material_a && parameters[i].material_b == material_b)
            return static_cast<int>(i);
    return -1;
}

int QuantizedCrosslinkType(const std::vector<CrosslinkParameters> &parameters,
                            const std::vector<CrosslinkType> &types,
                            int parameter_index, double distance) {
    const auto &p = parameters.at(parameter_index);
    const int count = CrosslinkBinCount(p);
    const double rounded = std::round(distance / p.rest_length_step);
    const int bin = static_cast<int>(std::clamp(rounded, 1.0, static_cast<double>(count))) - 1;
    // The registry holds references only; no stiffness or rest-length copies are required.
    for (std::size_t i = 0; i < types.size(); ++i)
        if (types[i].parameter_index == parameter_index && types[i].rest_length_bin == bin)
            return static_cast<int>(i);
    throw std::runtime_error("Missing material-pair crosslink type");
}
