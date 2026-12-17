/** \file Parameter definitions
 *
 * Each *_PARAMETERS(X) list passes (group, type, name, default, description).
 * Use FOR_EACH_SIMULATION_PARAMETER(X) to visit every parameter.
 *
 * Each *_CONSTRAINTS(X, FIELD) list passes (expression, message) to X.
 * FIELD(group, name) resolves a member in the caller's configuration.
 * SIMULATION_CONSTRAINTS contains checks that span multiple groups.
 */

#ifndef TST_PARAMETER_LISTS_HPP
#define TST_PARAMETER_LISTS_HPP

#define DOMAIN_PARAMETERS(X) \
    X(domain, int, sizex, 200, "Horizontal size of the grid") \
    X(domain, int, sizey, 200, "Vertical size of the grid") \
    X(domain, int, sizez, 1, "Depth of the grid") \
    X(domain, bool, periodic_boundaries, false, \
      "Whether to use periodic boundaries for the CPM grid") \
    X(domain, double, midfield, 1.0, "Divisor for the width and height available to CPM cells")

#define RUN_PARAMETERS(X) \
    X(run, bool, graphics, true, "Whether to enable graphics") \
    X(run, bool, store, true, "Whether to store output to disk") \
    X(run, int, storage_stride, 10, "Interval at which to store/show plots") \
    X(run, std::string, datadir, "data_film", "Directory to store plots in") \
    X(run, std::string, colortable, "default.ctb", \
      "Colortable to use for plotting") \
    X(run, bool, pause_on_start, false, \
      "Whether to start the simulation in the paused state. Not used by most" \
      " models.") \
    X(run, bool, load_mcds, false, "Whether to load an MCDS file to start from") \
    X(run, std::string, mcds_input, "false", "Path to MCDS file to load") \
    X(run, std::string, mcds_output, "outstate.xml", \
      "MCDS output filename or path") \
    X(run, int, mcds_anneal_steps, 0, \
      "Number of annealing steps to perform when saving MCDS") \
    X(run, int, mcds_denoise_steps, 0, \
      "Number of denoising steps to perform when saving MCDS") \
    X(run, int, mcs, 10000, "Number of Monte Carlo Steps to run") \
    X(run, int, relaxation, 0, \
      "Timestep from which to enable reaction-diffusion") \
    X(run, std::vector<double>, cont_color, {7.0}, "Contour colour for each PDE layer; 0 disables contours") \
    X(run, std::vector<double>, grad_color, {1.0}, "Nonzero values selects a PDE layer for gradient display") \
    X(run, std::string, combined_output_dir, "", "Directory for combined snapshots; empty disables output") \
    X(run, int, ecm_settling_steps, 1000, "Number of Brownian steps before ECM minimization") \
    X(run, int, ecm_steps_per_mcs, 100, "Number of ECM Brownian steps per CPM Monte Carlo step") \
    X(run, double, ecm_remodeling_duration, 1.0, "Duration used for each LOX and MMP crosslink update")

#define CPM_PARAMETERS(X) \
    X(cpm, int, rseed, -1, "Random seed for the simulation") \
    X(cpm, int, n_init_cells, 100, "Number of cells to generate") \
    X(cpm, double, subfield, 1.0, "Fraction of the grid to create them in") \
    X(cpm, int, size_init_cells, 10, \
      "Approximate initial size of the cells, in pixels") \
    X(cpm, int, divisions, 0, \
      "Number of times to divide each cell after creating them") \
    X(cpm, std::string, initial_configuration_file, "None", \
      "json file may be provided to import a cpm configuration") \
    X(cpm, double, T, 50.0, \
      "Thermodynamic temperature of the CPM. Higher values increase the" \
      " probability that a copy attempt is taken.") \
    X(cpm, double, lambda, 50.0, "Energy parameter for copy or flip attempt") \
    X(cpm, double, lambda2, 5.0, "Energy parameter for copy or flip attempt") \
    X(cpm, double, lambda_spread, 50.0, \
      "Energy parameter for copy or flip attempt") \
    X(cpm, int, target_area, 100, "Target area for all cells") \
    X(cpm, int, non_intergrin_binding_area, 100, "The Ah term in A/(A+A_h)") \
    X(cpm, int, target_perimeter, 0, "Target perimeter length for all cells") \
    X(cpm, int, conn_diss, 2000, "Energy required to split a cell in two") \
    X(cpm, std::string, Jtable, "J.dat", \
      "Path to file with J values, which describe the energy required" \
      " for cells of different types to be adjacent") \
    X(cpm, int, border_energy, 100, "J value for being adjacent to the border") \
    X(cpm, int, neighbours, 2, \
      "Size of neighbourhood to take into account when computing adjacency" \
      " energy. 0: no neighbours, 1: 4 orthogonal neighbours (von Neumann)," \
      "  2: 8 direct neighbours (Moore), 3: 5x5 block minus the corners.") \
    X(cpm, bool, connectivity_check_durand, false, \
      "If true, enable the connectivity check" \
      "Algorithm from Durand, M., & Guesnet, E. (2016)") \
    X(cpm, int, ref_adhesive_area, 100, \
      "Reference adhesive area for a cell (UNUSED/REMOVED?)") \
    X(cpm, double, threshold, 0.0, \
      "Adhesion fraction threshold above which the model is fully functional") \
    X(cpm, double, start_level, 1.0, \
      "Base effect strength if the adhesive area is zero") \
    X(cpm, int, area_constraint_type, 0, \
      "If set to 0, enables area and perimeter constraints in Actin model") \
    X(cpm, bool, cluster_connectivity, false, \
      "Whether to preserve cluster connectivity in the Actin model") \
    X(cpm, bool, extended_neighbour_border, false, \
      "Modifies adjacency neighbourhood for Actin model") \
    X(cpm, double, lambda_Act, 0.0, "Energy per Actin concentration") \
    X(cpm, double, max_Act, 0.0, "Maximum Actin concentration") \
    X(cpm, int, lambda_perimeter, 0, \
      "Energy parameter for perimeter length term") \
    X(cpm, double, lambda_matrix, 0.0, \
      "Energy required to retract a lattice site that contains an adhesion") \
    X(cpm, double, spontaneous_p, 0.001, \
      "Something to do with adhesion generation?") \
    X(cpm, double, decay_p, 0.02, "Something to do with adhesion destruction?") \
    X(cpm, double, eden_p, 0.25, "Something to do with adhesion generation?") \
    X(cpm, int, chemotaxis, 1000, \
      "Multiplication factor from difference in effective concentration to DH") \
    X(cpm, double, saturation, 0.0, \
      "Concentration saturation value. The maximum effective concentration is" \
      " 1/saturation. Set to 0 to disable saturating.") \
    X(cpm, bool, vecadherinknockout, false, \
      "Enable VE-cadherin knockout, which enables chemotaxis on a copy attempt" \
      " from one cell into another") \
    X(cpm, bool, extensiononly, false, \
      "Make only chemotactic extensions contribute to energy change" \
      " (CompuCell's method)") \
    X(cpm, int, number_of_ISV, 1, "Number of ISVs") \
    X(cpm, int, somite_somite_distance, 1, "Distance between two somites") \
    X(cpm, int, somite_distance_from_boundary, 1, \
      "Distance of somite from boundary") \
    X(cpm, double, lambda_somite, 1.0, "Lambda somite") \
    X(cpm, int, somite_height, 100, "The height of a single somite") \
    X(cpm, int, number_of_somites, 2, "Number of somites") \
    X(cpm, int, somite_antitaxis, 100, "DeltaH penalty for somite") \
    X(cpm, int, distance_from_bottom_not_to_update, 0, \
      "The number of lattice sites from the bottom of the simulation not updated") \
    X(cpm, std::vector<double>, single_cell_origin, \
      std::vector<double>({100.0, 100.0}), \
      "Coordinates when single cell is used") \
    X(cpm, int, pillar_gapwidth, 0, \
      "Size of the most narrow gap in a hexagonal pillar array.") \
    X(cpm, int, pillar_radius, 0, \
      "Radius of circular pillars.") \
    X(cpm, std::string, polarity_kernel, "constant", "Which kernel to use for computation of directionality vector") \
    X(cpm, double, polarity_kernel_exp_rate, 1.0, "If polarity_kernel is exp, then this is the exponent") \
    X(cpm, std::string, division_algo, "area", \
      "How division is computed, can be either 'area' or 'time' or 'no division'") \
    X(cpm, int, division_area, 800, "Minimal area required for division") \
    X(cpm, double, division_rate_tipcell, 0.01, "Divsion rate of a tipcell") \
    X(cpm, double, division_rate_stalkcell, 0.01, "Divsion rate of a stalkcell") \
    X(cpm, int, division_rate_erlang_k, 4, "Division rate k variable") \
    X(cpm, double, division_rate_erlang_lambda, 1.0, \
      "Division rate lambda variable") \
    X(cpm, int, cell_polarity_history, 10, \
      "Number of MCS that is used for polarity computation.") \
    X(cpm, bool, gradient, false, "Obsolete, unused") \
    X(cpm, int, target_length, 60, "Target cell length for all cells, unused") \
    X(cpm, int, J_pol, 0, "Unused") \
    X(cpm, bool, isv_init, true, "If true, make nascent ISV otherwise dispearse cells randomly")

#define PDE_PARAMETERS(X) \
    X(pde, bool, useopencl, false, "Whether to use OpenCL for PDE calculations") \
    X(pde, std::string, opencl_core_path, "../src/reaction_diffusion/pdecore.cl", \
      "Path to the OpenCL compute kernel source") \
    X(pde, int, opencl_pref_platform, 0, \
      "Preferred OpenCL platform, in case more than one is available") \
    X(pde, bool, usecuda, false, "Whether to use CUDA for PDE calculations") \
    X(pde, int, number_of_cores, 1, \
      "Number of cores used in CUDA kernels, check for your device!") \
    X(pde, int, threads_per_core, 1, \
      "Number of threads used per core in CUDA kernels, check for your device!") \
    X(pde, double, dx, 2.0e-6, "Reaction-diffusion grid spacing") \
    X(pde, double, dt, 2.0, "Reaction-diffusion timestep") \
    X(pde, double, ddt, 1.0, "Reaction-step, must divide dt/2 exactly") \
    X(pde, int, pde_its, 15, "Number of PDE timesteps per CPM MCS") \
    X(pde, int, n_chem, 1, \
      "Number of chemicals in the reaction-diffusion (PDE) model") \
    X(pde, std::vector<double>, diff_coeff, {1e-13}, \
      "List of diffusion coefficients, one for each chemical") \
    X(pde, std::vector<double>, decay_rate, {1.8e-4}, \
      "List of decay rates, one for each chemical") \
    X(pde, std::vector<double>, secr_rate, {1.8e-4}, \
      "List of secretion rates, one for each chemical") \
    X(pde, std::vector<double>, chem_type, {0.0}, "Chemical type represented by each PDE layer") \
    X(pde, std::vector<double>, init_conc, {0.0}, "Initial concentration for each PDE layer")

#define ADHESION_PARAMETERS(X) \
    X(adhesions, bool, adhesions_enabled, false, \
      "Whether to use the adhesion simulation") \
    X(adhesions, double, adhesion_zone_radius, 10.0, \
      "Radius of the adhesion creation zone\n" \
      "\n" \
      "Adhesions are created in the adhesion creation zone, which contains all\n" \
      "pixels that are in a cell and within a certain radius from the edge of\n" \
      "the cell. This parameter specifies that radius.\n") \
    X(adhesions, int, num_initial_adhesions, 50, \
      "Number of adhesions to initially create.") \
    X(adhesions, std::string, adhesion_extension_mechanism, "sticky", \
      "How to move adhesions at the source pixel of a copy attempt\n" \
      "\n" \
      "lazy: Leave them where they are\n" \
      "sticky: Move them to the target pixel\n" \
      "mixed: Randomly either leave them where they are, or move them to the\n" \
      "        target pixel\n" \
      "random: Move them in a random direction within the cell\n") \
    X(adhesions, std::string, adhesion_displacement_selection, "uniform", \
      "How to select an adhesion displacement\n" \
      "\n" \
      "uniform: Pick one at random from the available possibilities\n" \
      "gradient: Pick the one with the lowest DH\n" \
      "\n" \
      "Formerly called nbhd_selection\n") \
    X(adhesions, int, adhesion_annihilation_penalty, 0, \
      "Work required to annihilate an adhesion (in DH units)") \
    X(adhesions, int, adhesions_per_pixel_overflow, 0, \
      "Number of adhesions per pixel above which a crowding penalty is applied") \
    X(adhesions, int, adhesions_per_pixel_overflow_penalty, 600, \
      "Per-adhesion penalty (in DH units) in case of crowding") \
    X(adhesions, int, relaxation_time, 0, "Time before adhesion model takes effect") \
    X(adhesions, bool, adhesion_yielding, true, \
      "Whether the cell removes adhesions based on their size." \
      "If false, the cell tries to move the adhesion around. " \
      "If true, the cell can remove the adhesion for which some work is " \
      "required.") \
    X(adhesions, int, adhesion_yielding_lambda, 0, \
      "The scale for the amount of work required for an adhesion to yield.") \
    X(adhesions, int, adhesion_yielding_Nh, 1, "Saturation parameter") \
    X(adhesions, int, adhesion_integrin_N0, 50, \
      "The number of bound integrin for a nascent adhesions") \
    X(adhesions, double, adhesion_contraction_force, 0.001, \
      "A constant with which adhesions are pulled inwards") \
    X(adhesions, double, adhesion_maximum_contractile_percentage, 0.9, " ") \
    X(adhesions, double, ns_Nt, 1000, "max number of integrins in a FA") \
    X(adhesions, double, ns_phi_s, 5.0, "cut off where integrin slip bonds start playing a role") \
    X(adhesions, double, ns_phi_c, 5.0, "from where catch integrin start playing a role") \
    X(adhesions, double, ns_d0, 1.0, "degradation parameter") \
    X(adhesions, double, ns_gamma, 1.0, "binding parameter") \
    X(adhesions, double, ns_f_star, 1, "force scale") \
    X(adhesions, double, ns_dt, 0.001, "FE timestep") \
    X(adhesions, double, ns_T, 0.01, "How long the NS equation is integrated") \
    X(adhesions, double, d_FA, 0.0, "Base degradation inhibited by Actin") \
    X(adhesions, double, FA_creation_threashold, 0., "Minimal fraction of max_Act needed to create adhesion.") \
    X(adhesions, bool, vegf_bias, false, "") \
    X(adhesions, bool, polarity_bias, false, "") \
    X(adhesions, double, myosin_intergration_time, 1.0, "time that the myosin equation is integrated.") \
    X(adhesions, double, myosin_intergration_timestep, 0.001, "DeltaT used in FE myosin calculation") \
    X(adhesions, double, myosin_creation_rate, 0.001, "Rate with which myosin is created") \
    X(adhesions, double, myosin_decay_rate, 1, "Rate with which myosin is lost by actin") \
    X(adhesions, bool, only_tipcell_adh, false, "Only create adhesions in the tipcell") \
    X(adhesions, int, adhesion_storage_stride, 0, "Unused")

// Keys marked required must be present in the input when inline ECM is enabled.
#define ECM_SCALAR_PARAMETERS(X) \
    X(ecm, int, crosslink_max_per_bead, 0, "Required maximum number of crosslinks attached to a bead") \
    X(ecm, double, crosslink_formation_rate_constant, 0.0, "Required PDE crosslink formation-rate coefficient") \
    X(ecm, double, md_timestep, 0.001, "Brownian integration timestep") \
    X(ecm, double, md_thermal_energy, 0.01, "Brownian thermal energy in LAMMPS LJ units") \
    X(ecm, double, md_drag_coefficient, 10.0, "Isotropic translational drag coefficient") \
    X(ecm, int, boundary_fix_all, 1, "Freeze all exterior strips (0 or 1); overrides the individual top and bottom flags") \
    X(ecm, int, boundary_fix_top, 0, "Freeze beads above the interior (0 or 1)") \
    X(ecm, int, boundary_fix_bottom, 0, "Freeze beads below the interior (0 or 1)") \
    X(ecm, unsigned int, seed, 0, "Required seed for ECM geometry, stochastic processes, and Brownian motion") \
    X(ecm, std::string, data_file, "", "Required path to the initial LAMMPS data file")

// For each fiberN_<field>, N identifies the material and X receives
// the field's type, suffix, and description. Every material needs all seven.
#define ECM_FIBER_FIELDS(X) \
    X(int, count, "Required number of fibers of this material") \
    X(double, length, "Required initial contour length of a fiber of this material") \
    X(int, beads_per_fiber, "Required number of beads in a fiber of this material") \
    X(double, stretching_stiffness, "Required stretching stiffness for this material") \
    X(double, stretching_rest_length, "Required stretching rest length for this material") \
    X(double, bending_stiffness, "Required bending stiffness for this material") \
    X(double, bending_rest_angle, "Required bending rest angle in degrees for this material")

// For each crosslink_pair_A_B, A and B identify the materials. The four
// fields below are the required values, in the order they appear in the file.
#define ECM_CROSSLINK_PAIR_FIELDS(X) \
    X(double, initial_density, "Initial crosslink density for the material pair") \
    X(double, stiffness, "Crosslink spring stiffness for the material pair") \
    X(double, max_distance, "Maximum distance for crosslink formation") \
    X(double, rest_length_step, "Spacing between quantized crosslink rest lengths")

#define ECM_PARAMETERS(X) ECM_SCALAR_PARAMETERS(X)

#define FOR_EACH_SIMULATION_PARAMETER(X) \
    DOMAIN_PARAMETERS(X) \
    RUN_PARAMETERS(X) \
    CPM_PARAMETERS(X) \
    PDE_PARAMETERS(X) \
    ADHESION_PARAMETERS(X) \
    ECM_PARAMETERS(X)

#define DOMAIN_CONSTRAINTS(X, FIELD) \
    X(std::isfinite(FIELD(domain, midfield)) && FIELD(domain, midfield) >= 1.0, \
      "midfield must be finite and at least 1")

#define RUN_CONSTRAINTS(X, FIELD) \
    X(FIELD(run, ecm_settling_steps) >= 0, "ECM settling steps cannot be negative") \
    X(FIELD(run, ecm_steps_per_mcs) > 0, "ECM steps per Monte Carlo step must be positive") \
    X(FIELD(run, ecm_remodeling_duration) >= 0.0, "ECM remodeling duration cannot be negative")

#define CPM_CONSTRAINTS(X, FIELD) \
    X(FIELD(cpm, single_cell_origin).size() == 2, \
      "Single cell origin should have two components") \
    X(FIELD(cpm, polarity_kernel) == "constant" || FIELD(cpm, polarity_kernel) == "exp", "Can be either constant or exp") \
    X(FIELD(cpm, division_algo) == "time" || FIELD(cpm, division_algo) == "area" || \
      FIELD(cpm, division_algo) == "no division", \
      "Can be either 'area' or 'time' or 'no division'")

#define PDE_CONSTRAINTS(X, FIELD) \
    X(FIELD(pde, diff_coeff).size() == FIELD(pde, n_chem), \
      "Number of diff_coeff values does not match n_chem") \
    X(FIELD(pde, decay_rate).size() == FIELD(pde, n_chem), \
      "Number of decay_rate values does not match n_chem") \
    X(FIELD(pde, secr_rate).size() == FIELD(pde, n_chem), \
      "Number of secr_rate values does not match n_chem") \
    X(FIELD(pde, chem_type).size() == FIELD(pde, n_chem), "Number of chem_type values does not match n_chem") \
    X(FIELD(pde, init_conc).size() == FIELD(pde, n_chem), "Number of init_conc values does not match n_chem")

#define ADHESION_CONSTRAINTS(X, FIELD)

// Apply only when an ECM is configured.
#define ECM_SCALAR_CONSTRAINTS(X, FIELD) \
    X(FIELD(ecm, crosslink_max_per_bead) >= 0 && \
      std::isfinite(FIELD(ecm, crosslink_formation_rate_constant)) && FIELD(ecm, crosslink_formation_rate_constant) >= 0 && \
      std::isfinite(FIELD(ecm, md_timestep)) && FIELD(ecm, md_timestep) > 0 && \
      std::isfinite(FIELD(ecm, md_thermal_energy)) && FIELD(ecm, md_thermal_energy) >= 0 && \
      std::isfinite(FIELD(ecm, md_drag_coefficient)) && FIELD(ecm, md_drag_coefficient) > 0, \
      "Invalid crosslink cap/rate or Brownian settings")

#define ECM_DOMAIN_CONSTRAINTS(X, FIELD) \
    X(FIELD(domain, sizex) > 0 && FIELD(domain, sizey) > 0 && FIELD(domain, sizez) > 0 && \
      !FIELD(ecm, data_file).empty(), "Domain sizes and data_file must be nonempty and positive")

#define ECM_CONSTRAINTS(X, FIELD) \
    ECM_SCALAR_CONSTRAINTS(X, FIELD) \
    ECM_DOMAIN_CONSTRAINTS(X, FIELD)

#define SIMULATION_CONSTRAINTS(X, FIELD) \
    X(FIELD(run, cont_color).size() == FIELD(pde, n_chem), "Number of cont_color values does not match n_chem") \
    X(FIELD(run, grad_color).size() == FIELD(pde, n_chem), "Number of grad_color values does not match n_chem") \
    X(FIELD(domain, midfield) <= FIELD(cpm, subfield), "The subfield area is larger than the midfield area, please correct.")

#define FOR_EACH_SIMULATION_CONSTRAINT(X, FIELD) \
    DOMAIN_CONSTRAINTS(X, FIELD) \
    RUN_CONSTRAINTS(X, FIELD) \
    CPM_CONSTRAINTS(X, FIELD) \
    PDE_CONSTRAINTS(X, FIELD) \
    ADHESION_CONSTRAINTS(X, FIELD) \
    SIMULATION_CONSTRAINTS(X, FIELD)

#endif // TST_PARAMETER_LISTS_HPP

// The flat parameter consumers expand this block on repeated inclusion.
#if defined(SECTION) && defined(PARAMETER) && defined(CONSTRAINT)
#define TST_FLAT_PARAMETER(GROUP, TYPE, NAME, DEFAULT, DESCRIPTION) \
    PARAMETER(TYPE, NAME, DEFAULT, DESCRIPTION)
#define TST_FLAT_CONSTRAINT(EXPR, MESSAGE) CONSTRAINT(EXPR, MESSAGE)
#define TST_FLAT_FIELD(GROUP, NAME) NAME

SECTION("Cellular Potts Model - Grid")
DOMAIN_PARAMETERS(TST_FLAT_PARAMETER)

SECTION("General settings")
RUN_PARAMETERS(TST_FLAT_PARAMETER)

SECTION("Cellular Potts Model - Dynamics")
CPM_PARAMETERS(TST_FLAT_PARAMETER)

SECTION("Chemotaxis - reaction-diffusion")
PDE_PARAMETERS(TST_FLAT_PARAMETER)

SECTION("Adhesions")
ADHESION_PARAMETERS(TST_FLAT_PARAMETER)

FOR_EACH_SIMULATION_CONSTRAINT(TST_FLAT_CONSTRAINT, TST_FLAT_FIELD)

#undef TST_FLAT_FIELD
#undef TST_FLAT_CONSTRAINT
#undef TST_FLAT_PARAMETER
#endif
