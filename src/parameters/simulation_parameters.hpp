#ifndef TST_SIMULATION_PARAMETERS_HPP
#define TST_SIMULATION_PARAMETERS_HPP

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "parameters.hpp"

#define TST_DECLARE_PARAMETER(GROUP, TYPE, NAME, DEFAULT, DESCRIPTION) \
    TYPE NAME = DEFAULT;

// The CPM adds a minimum one-site wall separately from the midfield strip.
inline int midfield_border_width(int extent, double midfield) {
    return (extent - static_cast<int>(extent / midfield)) / 2;
}

struct DomainParameters {
    DOMAIN_PARAMETERS(TST_DECLARE_PARAMETER)
};

struct RunParameters {
    RUN_PARAMETERS(TST_DECLARE_PARAMETER)
};

struct CPMParameters {
    CPM_PARAMETERS(TST_DECLARE_PARAMETER)
};

struct PDEParameters {
    PDE_PARAMETERS(TST_DECLARE_PARAMETER)
};

struct AdhesionParameters {
    ADHESION_PARAMETERS(TST_DECLARE_PARAMETER)
};

#define TST_DECLARE_INDEXED_FIELD(TYPE, NAME, DESCRIPTION) TYPE NAME;

struct FiberTypeParameters {
    ECM_FIBER_FIELDS(TST_DECLARE_INDEXED_FIELD)
};

struct CrosslinkParameters {
    int material_a;  ///< Zero-based first fiber type; material_a <= material_b.
    int material_b;  ///< Zero-based second fiber type.
    ECM_CROSSLINK_PAIR_FIELDS(TST_DECLARE_INDEXED_FIELD)
};

#undef TST_DECLARE_INDEXED_FIELD

// Configuration from the parameter file. ECM derives its geometry from these inputs.
struct ECMInputParameters {
    static constexpr double bead_mass = 1.0;

    ECM_PARAMETERS(TST_DECLARE_PARAMETER)
    std::vector<FiberTypeParameters> fiber_type_parameters;
    std::vector<CrosslinkParameters> crosslink_parameters;
};

#undef TST_DECLARE_PARAMETER

struct SimulationParameters {
    DomainParameters domain;
    RunParameters run;
    CPMParameters cpm;
    PDEParameters pde;
    AdhesionParameters adhesions;
    ECMInputParameters ecm;

#define TST_PARAMETER_FIELD(GROUP, NAME) GROUP.NAME
#define TST_CHECK_CONSTRAINT(EXPRESSION, MESSAGE) \
    if (!(EXPRESSION)) throw std::invalid_argument(MESSAGE);

    void Validate() const {
        FOR_EACH_SIMULATION_CONSTRAINT(TST_CHECK_CONSTRAINT, TST_PARAMETER_FIELD)
    }

    // Call once the reader has loaded an inline ECM configuration.
    void ValidateECM() const {
        DOMAIN_CONSTRAINTS(TST_CHECK_CONSTRAINT, TST_PARAMETER_FIELD)
        ECM_CONSTRAINTS(TST_CHECK_CONSTRAINT, TST_PARAMETER_FIELD)
    }

#undef TST_CHECK_CONSTRAINT
#undef TST_PARAMETER_FIELD
};

#endif // TST_SIMULATION_PARAMETERS_HPP
