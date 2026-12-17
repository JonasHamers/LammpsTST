#include "parameter.hpp"
#include "parameter_file.hpp"

#include <algorithm>
#include <charconv>
#include <filesystem>
#include <iomanip>
#include <iterator>
#include <map>
#include <set>
#include <string_view>
#include <utility>
#include <vector>

Parameter par;

namespace {

constexpr std::string_view crosslink_pair_prefix = "crosslink_pair_";

int read_material_id(std::string_view text, const std::string &key) {
    if (text.empty() || text.front() == '0')
        throw std::invalid_argument("Expected a positive material ID in " + key);

    int id = 0;
    const auto end = text.data() + text.size();
    const auto result = std::from_chars(text.data(), end, id);
    if (result.ec != std::errc{} || result.ptr != end || id <= 0)
        throw std::invalid_argument("Expected a positive material ID in " + key);
    return id;
}

template <typename T>
T read_required(const ParameterFile &file, const std::string &key) {
    if (!file.has(key))
        throw std::invalid_argument("Missing required ECM parameter: " + key);
    return file.get<T>(key);
}

ECMInputParameters read_ecm_parameters(const ParameterFile &file) {
    ECMInputParameters ecm;
    bool has_inline_ecm = false;
#define READ_ECM_SCALAR(GROUP, TYPE, NAME, DEFAULT, DESCRIPTION) \
    if (file.has(#NAME)) { \
        ecm.NAME = file.get<TYPE>(#NAME); \
        has_inline_ecm = true; \
    }
    ECM_SCALAR_PARAMETERS(READ_ECM_SCALAR)
#undef READ_ECM_SCALAR

    std::set<int> material_ids;
    std::map<std::pair<int, int>, CrosslinkParameters> pairs;
    for (const auto &entry : file.entries()) {
        const auto &key = entry.first;
        if (key.rfind("fiber", 0) == 0) {
            const auto separator = key.find('_', 5);
            if (separator == std::string::npos)
                throw std::invalid_argument("Expected fiberN_<field>: " + key);
            material_ids.insert(read_material_id(std::string_view(key).substr(5, separator - 5), key));
            const auto field = std::string_view(key).substr(separator + 1);
#define ECM_FIBER_NAME(TYPE, NAME, DESCRIPTION) #NAME,
            constexpr std::string_view fields[] = {ECM_FIBER_FIELDS(ECM_FIBER_NAME)};
#undef ECM_FIBER_NAME
            if (std::find(std::begin(fields), std::end(fields), field) == std::end(fields))
                throw std::invalid_argument("Unknown fiber parameter: " + key);
        } else if (key.rfind(crosslink_pair_prefix, 0) == 0) {
            const auto ids = std::string_view(key).substr(crosslink_pair_prefix.size());
            const auto separator = ids.find('_');
            if (separator == std::string_view::npos)
                throw std::invalid_argument("Expected crosslink_pair_A_B: " + key);
            const int a = read_material_id(ids.substr(0, separator), key) - 1;
            const int b = read_material_id(ids.substr(separator + 1), key) - 1;
            const auto values = file.get<std::vector<double>>(key);
#define ECM_PAIR_COUNT(TYPE, NAME, DESCRIPTION) +1
            constexpr std::size_t pair_field_count = 0 ECM_CROSSLINK_PAIR_FIELDS(ECM_PAIR_COUNT);
#undef ECM_PAIR_COUNT
            if (values.size() != pair_field_count)
                throw std::invalid_argument("Expected four comma-separated values for " + key);
            CrosslinkParameters pair{};
            pair.material_a = std::min(a, b);
            pair.material_b = std::max(a, b);
            std::size_t index = 0;
#define READ_ECM_PAIR_FIELD(TYPE, NAME, DESCRIPTION) pair.NAME = values[index++];
            ECM_CROSSLINK_PAIR_FIELDS(READ_ECM_PAIR_FIELD)
#undef READ_ECM_PAIR_FIELD
            if (!pairs.emplace(std::make_pair(pair.material_a, pair.material_b), pair).second)
                throw std::invalid_argument("Duplicate unordered crosslink material pair: " + key);
        }
    }

    if (!has_inline_ecm && material_ids.empty() && pairs.empty())
        return ecm;
    if (material_ids.empty())
        throw std::invalid_argument("Define at least one complete fiber1_* type");

    for (const char *key : {"crosslink_max_per_bead", "crosslink_formation_rate_constant",
                            "seed", "data_file"}) {
        if (!file.has(key))
            throw std::invalid_argument(std::string("Missing required ECM parameter: ") + key);
    }

    for (int id : material_ids) {
        if (static_cast<std::size_t>(id) != ecm.fiber_type_parameters.size() + 1)
            throw std::invalid_argument("Fiber type indices must be contiguous from fiber1");
        const auto prefix = "fiber" + std::to_string(id) + "_";
        FiberTypeParameters fiber{};
#define READ_ECM_FIBER_FIELD(TYPE, NAME, DESCRIPTION) \
        fiber.NAME = read_required<TYPE>(file, prefix + #NAME);
        ECM_FIBER_FIELDS(READ_ECM_FIBER_FIELD)
#undef READ_ECM_FIBER_FIELD
        ecm.fiber_type_parameters.push_back(fiber);
    }
    for (const auto &entry : pairs) {
        if (static_cast<std::size_t>(entry.second.material_b) >= ecm.fiber_type_parameters.size())
            throw std::invalid_argument("Crosslink material pair references an undefined fiber type");
        ecm.crosslink_parameters.push_back(entry.second);
    }
    return ecm;
}

} // namespace

void Parameter::Read(std::string const &filename) {
    const ParameterFile file(filename);
    Parameter updated;
    const auto parent = std::filesystem::path(filename).parent_path();
    updated.parameter_directory = parent.empty() ? "." : parent.string();

#define READ_PARAMETER(GROUP, TYPE, NAME, DEFAULT, DESCRIPTION) \
    if (file.has(#NAME)) { \
        updated.GROUP.NAME = file.get<TYPE>(#NAME); \
    }

    DOMAIN_PARAMETERS(READ_PARAMETER)
    RUN_PARAMETERS(READ_PARAMETER)
    CPM_PARAMETERS(READ_PARAMETER)
    PDE_PARAMETERS(READ_PARAMETER)
    ADHESION_PARAMETERS(READ_PARAMETER)

#undef READ_PARAMETER

    updated.ecm = read_ecm_parameters(file);
    updated.Validate();
    if (!updated.ecm.fiber_type_parameters.empty())
        updated.ValidateECM();

    *this = std::move(updated);
}

void Parameter::Write(std::ostream &stream) const {
#define WRITE_PARAMETER(GROUP, TYPE, NAME, DEFAULT, DESCRIPTION) \
    WritePar(stream, #NAME, GROUP.NAME);

    WriteComment(stream, "Cellular Potts Model - Grid");
    DOMAIN_PARAMETERS(WRITE_PARAMETER)

    WriteComment(stream, "General settings");
    RUN_PARAMETERS(WRITE_PARAMETER)

    WriteComment(stream, "Cellular Potts Model - Dynamics");
    CPM_PARAMETERS(WRITE_PARAMETER)

    WriteComment(stream, "Chemotaxis - reaction-diffusion");
    PDE_PARAMETERS(WRITE_PARAMETER)

    WriteComment(stream, "Adhesions");
    ADHESION_PARAMETERS(WRITE_PARAMETER)

    if (!ecm.fiber_type_parameters.empty()) {
        WriteComment(stream, "LAMMPS ECM");
        ECM_SCALAR_PARAMETERS(WRITE_PARAMETER)

        for (std::size_t i = 0; i < ecm.fiber_type_parameters.size(); ++i) {
            const auto prefix = "fiber" + std::to_string(i + 1) + "_";
            const auto &fiber = ecm.fiber_type_parameters[i];
#define WRITE_FIBER_FIELD(TYPE, NAME, DESCRIPTION) WritePar(stream, prefix + #NAME, fiber.NAME);
            ECM_FIBER_FIELDS(WRITE_FIBER_FIELD)
#undef WRITE_FIBER_FIELD
        }

        const auto precision = stream.precision(17);
        for (const auto &pair : ecm.crosslink_parameters) {
            const auto key = std::string(crosslink_pair_prefix) + std::to_string(pair.material_a + 1) +
                "_" + std::to_string(pair.material_b + 1);
#define ECM_PAIR_VALUE(TYPE, NAME, DESCRIPTION) pair.NAME,
            WritePar(stream, key, std::vector<double>{ECM_CROSSLINK_PAIR_FIELDS(ECM_PAIR_VALUE)});
#undef ECM_PAIR_VALUE
        }
        stream.precision(precision);
    }

#undef WRITE_PARAMETER

    stream.flush();
}

void Parameter::WriteComment(std::ostream &stream,
                             std::string const &text) const {
  stream << "\n";
  stream << "# " << text << "\n";
}

template <>
void Parameter::WritePar<>(std::ostream &stream, std::string const &name,
                           bool const &value) const {
  std::ios::fmtflags state(stream.flags());
  stream.setf(std::ios::boolalpha);
  stream << name << " = " << value << "\n";
  stream.flags(state);
}

template <>
void Parameter::WritePar<>(std::ostream &stream, std::string const &name, double const &value) const {
    
    std::ios::fmtflags state(stream.flags());
    stream.precision(17);
    stream << name << " = " << value << "\n";
    stream.flags(state);
}

template <>
void Parameter::WritePar(std::ostream &stream, std::string const &name, std::vector<double> const &value) const {
    
    stream << name << " = ";
    
    if (value.size() > 0u) {
        stream << value[0];
    }

    for (std::size_t i = 1u; i < value.size(); ++i) {
        stream << ", " << value[i];

    }
    stream << "\n";
}

std::string Parameter::ResolveInputPath(std::string const &path) const {

  std::filesystem::path input_path(path);

  if (input_path.is_absolute())
    return input_path.string();

  return (std::filesystem::path(parameter_directory) / input_path).string();
}

