/// Define the generated fiber network and its owned LAMMPS instance.
///
/// Construct ECM from a key/value parameter file to generate geometry and
/// topology, write the initial data file, and load it into LAMMPS. Simulation
/// force coefficients and relaxation are configured by run_simulation.cpp.
#ifndef ECM_HPP
#define ECM_HPP

#include <array>
#include <stdexcept>
#include <string>
#include <vector>

#include "Vec3.hpp"
#include "crosslink.hpp"

/// Input parameters and derived geometry used to construct the fiber network.
struct ECMParameters {
    // Fiber geometry; spacing and edge extension are derived from fiber_length.
    int n_fibers;
    int n_beads_per_fiber;
    double bead_spacing;
    double fiber_length;
    double edge_extension;

    // Interior dimensions and the surrounding region containing frozen beads.
    // sizez == 1 selects a planar network.
    int sizex;
    int sizey;
    int sizez;
    int sizex_extended;
    int sizey_extended;
    int sizez_extended;

    // Crosslink sampling density, per-bead limit, and rest-length quantization.
    double crosslink_density;  ///< Requested crosslink count divided by bead count.
    int max_crosslinks_bead;
    double max_crosslink_r;
    double crosslink_quant_step;
    double crosslink_bin_size;  ///< Parsed for compatibility; sampling does not use bins.

    // Particle mass, reproducible random seed, and initial LAMMPS output path.
    double mass;
    unsigned seed;
    std::string data_file;
};

/// Harmonic bond parameters, with rest_length in simulation distance units.
struct BondType {
    std::string name;
    double k_spring;  ///< Physical spring constant; LAMMPS harmonic K is half this value.
    double rest_length;
};

/// Builds the initial network and owns the LAMMPS instance that loads it.
class ECM {
public:
    ECMParameters params;  ///< Loaded settings and derived geometry for this network.
    
    /// Load parameters, generate topology, and initialize LAMMPS; throw on failure.
    ///
    /// params_file uses key = value entries with optional # comments. Construction
    /// overwrites params.data_file. Supply valid geometry and sampling settings;
    /// parameter loading does not check every required field or numeric range.
    /// load_ecm_parameters should later be replaced by the TST parameters method
    explicit ECM(const std::string &params_file) {
        load_ecm_parameters(params_file);
        build_ecm();
        create_initial_crosslinks();
        
        if (!setup_lammps_from_data_file())
            throw std::runtime_error("LAMMPS setup failed");
    }
    
    /// Close the owned LAMMPS instance.
    ~ECM();
    
    // The LAMMPS handle has a single owner and cannot be copied.
    ECM(const ECM &) = delete;
    ECM &operator=(const ECM &) = delete;
    
    /// Return the borrowed LAMMPS handle; its lifetime is tied to this ECM.
    void *lammps() {
        return lmp;
    }
    
    /// Execute a LAMMPS command and translate reported errors into exceptions.
    void run_lammps_command(const std::string &cmd);
    
    /// Create new crosslinks from a 2D concentration field indexed as [x][y].
    void create_PDE_crosslinks(const std::vector<std::vector<double>> &concentrations);
    
    /// Create new crosslinks from a 3D concentration field indexed as [x][y][z].
    void create_PDE_crosslinks(const std::vector<std::vector<std::vector<double>>> &concentrations);
    
    /// Cut crosslinks from a 2D concentration field indexed as [x][y]
    void delete_PDE_crosslinks(const std::vector<std::vector<double>> &concentrations);
    
    /// Cut crosslinks from a 2D concentration field indexed as [x][y]
    void delete_PDE_crosslinks(const std::vector<std::vector<std::vector<double>>>);
    
    // Small functions to return ecm information from other classes.
    // Should make members like bead_ids, positions, fibers and
    // types private or protected
    /// Get the position of a bead using bead_id
    inline Vec3 get_pos(int &id) {return bead_positions[id];}
    /// Get the type of a bead using bead_id
    inline int get_type(int &id) {return bead_type[id];}

    // Parallel arrays share bead indices. Bead IDs are zero-based;
    // fiber indices are zero-based.
    // Bead type 1 is frozen at the boundary; type 2 is mobile.
    std::vector<int> bead_ids;
    std::vector<Vec3> bead_positions;
    std::vector<int> fiber_of_bead;
    std::vector<int> bead_type;

    // Bond and angle endpoints store zero-based bead IDs, matching vector indices.
    std::vector<std::array<int, 2>> straight_bonds;
    std::vector<Crosslink> crosslinks;
    std::vector<std::array<int, 3>> angular_bonds;
    std::vector<BondType> bond_types;
    
    Vec3 box;  ///< Extended box lengths; planar output instead uses z bounds [-0.5, 0.5].

private:
    /// Read key/value settings and derive box dimensions, spacing, and bond types.
    void load_ecm_parameters(const std::string &path);

    /// Test whether a position lies outside the mobile interior of the box.
    bool bead_is_in_edge(const Vec3 &pos);

    /// Generate straight fibers and their consecutive bonds and bending angles.
    void build_ecm();

    /// Sample crosslinks and append their quantized rest-length bond types.
    void create_initial_crosslinks();

    /// Write molecular topology and box bounds; return false on output failure.
    bool write_initial_data_file();

    /// Write the initial state and load it into a newly owned LAMMPS instance.
    bool setup_lammps_from_data_file();
    
    /// Create a single crosslink.
    void create_crosslink(std::array<int, 2> &crosslink);

    /// Create a list of crosslinks.
    void create_crosslinks(std::vector<std::array<int, 2>> &crosslinks);
    
    /// Delete a single crosslink.
    void delete_crosslink(std::array<int, 2> &crosslink);

    /// Delete a list of crosslinks.
    void delete_crosslinks(std::vector<std::array<int, 2>> &crosslinks);

    void *lmp = nullptr;  ///< Owned LAMMPS handle, closed on destruction.
};

#endif
