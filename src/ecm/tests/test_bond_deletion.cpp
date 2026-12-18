#include "lammps_bond_deletion.hpp"
#include <lammps/library.h>

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

using Bond = std::tuple<int, int, int>;

struct Fixture {
    void *lmp = nullptr;
    explicit Fixture(bool newton) {
        const char *args[] = {"test", "-screen", "none", "-log", "none"};
        lmp = lammps_open_no_mpi(5, const_cast<char **>(args), nullptr);
        if (!lmp) throw std::runtime_error("Cannot open LAMMPS");
        ExecuteCommand("units lj");
        ExecuteCommand("atom_style molecular");
        ExecuteCommand("atom_modify map yes");
        ExecuteCommand(newton ? "newton on" : "newton off");
        ExecuteCommand("boundary f f f");
        ExecuteCommand("region box block 0 20 0 20 0 20");
        ExecuteCommand("create_box 1 box bond/types 3 extra/bond/per/atom 8 extra/special/per/atom 64");
        ExecuteCommand("mass 1 1");
        for (int i = 0; i < 6; ++i)
            ExecuteCommand("create_atoms 1 single " + std::to_string(3 + 2 * i) + " 5 5");
        ExecuteCommand("pair_style zero 15.0");
        ExecuteCommand("pair_coeff * *");
        ExecuteCommand("bond_style harmonic");
        ExecuteCommand("bond_coeff * 1.0 1.0");
        ExecuteCommand("run 0");
        ExecuteCommand("create_bonds single/bond 1 1 2 special no");
        ExecuteCommand("create_bonds single/bond 2 1 3 special no");
        ExecuteCommand("create_bonds single/bond 2 3 4 special no");
        ExecuteCommand("create_bonds single/bond 2 1 4 special no");
        ExecuteCommand("create_bonds single/bond 3 5 6 special yes");
    }
    ~Fixture() { if (lmp) lammps_close(lmp); }
    void ExecuteCommand(const std::string &text) {
        lammps_command(lmp, text.c_str());
        if (lammps_has_error(lmp)) {
            char message[512] = {};
            lammps_get_last_error_message(lmp, message, sizeof(message));
            throw std::runtime_error(text + ": " + message);
        }
    }
    bool Remove(const std::vector<LammpsBondToDelete> &bonds) {
        std::string fallback_reason;
        return DeleteLammpsBondsBulk(lmp, bonds, [this](const std::string &s) { ExecuteCommand(s); }, fallback_reason);
    }
    std::set<Bond> Topology() {
        const auto *raw_count = lammps_extract_global(lmp, "nbonds");
        if (!raw_count) throw std::runtime_error("No LAMMPS bond count");
        const auto n = lammps_extract_setting(lmp, "bigint") == 8
            ? *static_cast<const std::int64_t *>(raw_count)
            : *static_cast<const int *>(raw_count);
        std::set<Bond> result;
        if (lammps_extract_setting(lmp, "tagint") == 8) {
            std::vector<std::int64_t> data(3 * n);
            lammps_gather_bonds(lmp, data.data());
            for (std::int64_t i = 0; i < n; ++i)
                result.emplace(data[3*i], std::min(data[3*i+1], data[3*i+2]), std::max(data[3*i+1], data[3*i+2]));
        } else {
            std::vector<int> data(3 * n);
            lammps_gather_bonds(lmp, data.data());
            for (std::int64_t i = 0; i < n; ++i)
                result.emplace(data[3*i], std::min(data[3*i+1], data[3*i+2]), std::max(data[3*i+1], data[3*i+2]));
        }
        if (result.size() != static_cast<std::size_t>(n)) throw std::runtime_error("Duplicate or missing bonds");
        return result;
    }
};

void Require(bool condition, const char *message) {
    if (!condition) throw std::runtime_error(message);
}

template <typename F> void RequireThrow(F f) {
    try { f(); } catch (const std::exception &) { return; }
    throw std::runtime_error("Expected rejection");
}

void RunTest(bool newton) {
    Fixture f(newton);
    const auto original = f.Topology();
    Require(original.size() == 5, "Incorrect initial topology");
    RequireThrow([&] { f.Remove({{1, 3, 2}, {3, 1, 2}}); });
    Require(f.Topology() == original, "Duplicate request changed topology");
    RequireThrow([&] { f.Remove({{1, 3, 2}, {2, 6, 2}}); });
    Require(f.Topology() == original, "Missing request changed topology");

    Require(f.Remove({{1, 3, 2}, {3, 4, 2}}), "Bulk path unavailable");
    const std::set<Bond> remaining{{1, 1, 2}, {2, 1, 4}, {3, 5, 6}};
    Require(f.Topology() == remaining, "Wrong bonds removed");
    f.ExecuteCommand("run 0");
    f.ExecuteCommand("create_bonds single/bond 2 1 3 special yes");
    auto recreated = remaining;
    recreated.emplace(2, 1, 3);
    Require(f.Topology() == recreated, "Could not recreate deleted bond");
    f.ExecuteCommand("run 0");

    f.ExecuteCommand("group disabled id 5 6");
    f.ExecuteCommand("delete_bonds disabled bond 3");
    RequireThrow([&] { f.Remove({{1, 3, 2}}); });
    f.ExecuteCommand("delete_bonds disabled bond 3 undo");
    Require(f.Topology() == recreated, "Inactive-bond rejection changed topology");
}

int main() {
    try {
        // An unopened topology cannot support the fast path and must explain why.
        const char *args[] = {"test", "-screen", "none", "-log", "none"};
        void *empty = lammps_open_no_mpi(5, const_cast<char **>(args), nullptr);
        if (!empty) throw std::runtime_error("Cannot open LAMMPS for fallback test");
        std::string reason;
        const bool fast = DeleteLammpsBondsBulk(empty, {{1, 2, 1}},
            [](const std::string &) { throw std::runtime_error("Unexpected cleanup"); }, reason);
        lammps_close(empty);
        Require(!fast && !reason.empty(), "Unsupported layout must report a fallback reason");
        RunTest(true);
        RunTest(false);
        std::cout << "LAMMPS deletion tests passed (newton on and off)\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "LAMMPS deletion test failed: " << error.what() << '\n';
        return 1;
    }
}
