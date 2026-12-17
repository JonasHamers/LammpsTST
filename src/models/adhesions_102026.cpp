/*

Copyright 1996-2006 Roeland Merks
Copyright 2023 Netherlands eScience Center
Copyright 2006-2026 Tissue Simulation Toolkit contributors

This file is part of Tissue Simulation Toolkit.

Tissue Simulation Toolkit is free software; you can redistribute
it and/or modify it under the terms of the GNU General Public
License as published by the Free Software Foundation; either
version 2 of the License, or (at your option) any later version.

Tissue Simulation Toolkit is distributed in the hope that it will
be useful, but WITHOUT ANY WARRANTY; without even the implied
warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with Tissue Simulation Toolkit; if not, write to the Free
Software Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA
02110-1301 USA

*/

// Standard library headers for input-output operations, 
// memory management, and mathematical functions
#include <iostream>
#include <chrono>
#include <iomanip>
#include <sstream>
#include <fstream>
#include <cstdlib>
#include <cstdint>
#include <algorithm>
#include <math.h>
#include <memory>
#include <stdio.h>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

// Platform-specific header for memory allocation functions
#ifndef __APPLE__
#include <malloc.h>
#endif

// Tissue Simulation Toolkit components
#include "cell.hpp"              // cellular potts: cell-related definitions and operations
#include "dish.hpp"              // cellular potts: manages the simulation environment

#include "adhesion_creation.hpp" // adhesions:
// #include "cpm_ecm/io.hpp"        // cpm_ecm:
#include "ecm_particle_positions.hpp" // Contains the ECMParticlePositions struct
#include "ecm_crosslink_positions.hpp" // Contains the ECMCrosslinkPositions struct
#include "ecm_pde.hpp"           // Contains the ECMParticlePDEValues struct
#include "ecm_crosslink_cuts.hpp" // Contains the ECMCrosslinkCuts struct

#include "graph.hpp"             // graphics: graphics-related functions and definitions
#include "parameter.hpp"         // parameter: manages simulation parameters
#include "plotter.hpp"           // plotter: handles plotting and visualization of the simulation

#include "info.hpp"              // util: handles simulation information and user interactions
#include "profiler.hpp"          // util: profiler functions for performance measurement
#include "random.hpp"            // util: random number generation functions

// Muscle 3 components


// Chemicals
const int MMP = 0;
const int LOX = 1;

// Layers
int L_MMP = -1;
int L_LOX = -1;

// Plotting
int L_plotgrad = -1;
int L_plotcont = -1;


using namespace std;

extern Parameter par;

/* Implements the function to initialize the simulation state
   INIT is defined as a macro in dish.hpp 
   the code will be added to the Dish::Init method
   dish.hpp declares the pointer CPM to an instance of the 
   CellularPotts class, which is itself defined in ca.hpp.
*/
INIT {
    try {
    	// Define initial distribution of cells
      	CPM -> GrowInCells(par.cpm.n_init_cells, par.cpm.size_init_cells, par.cpm.subfield);
		CPM -> ConstructInitCells(*this);

		// Start with only one big cell and divide it a few times
		// to generate a clump of cells.
		// The behavior can be changed in the parameter file using
		// parameters n_init_cells, size_init_cells, and divisions.
		for (int i = 0; i < par.cpm.divisions; i++) {
    		CPM -> DivideCells();
      	}
      
        // Assign layer indices to specific layer variables
        for (int l=0; l<PDEfield->Layers(); l++) {
            switch ((int)par.pde.chem_type[l]) {
                case MMP: L_MMP=l; break;
                case LOX: L_LOX=l; break;
            }
        }
        
        // Assign layer indices to plot variables
        for (int l=0; l<PDEfield->Layers(); l++) {
            if (par.run.cont_color[l]) L_plotcont = l;
            if (par.run.grad_color[l]) L_plotgrad = l;
        }

		// The edgelist keeps track of pairs of lattice points  
		// that are eligible to change the CPM configuration.
		CPM -> InitialiseEdgeList();
        
        // Initialize the ECM
        InitializeECM();
        
        if (par.adhesions.adhesions_enabled) {
            CreateInitialAdhesions();
        }

    } catch (const char *error) {
    	cerr << "Caught exception\n";
    	std::cerr << error << "\n";
    	exit(1);
    }
}

// Baseline: advance the original PDE and CPM without ECM interactions.
TIMESTEP {
    using Clock = std::chrono::steady_clock;
    static const auto simulation_start = Clock::now();
    static auto interval_start = simulation_start;
    static double ecm_seconds = 0.0, pde_seconds = 0.0;
    static double cpm_seconds = 0.0, remodeling_seconds = 0.0;
    static int i = 0;
    static auto dish = std::make_unique<Dish>();
    static Info info(*dish, *this);
    static Plotter plotter(dish.get(), this);

    auto part_start = Clock::now();
    dish->AdvanceECM();
    ecm_seconds += std::chrono::duration<double>(Clock::now() - part_start).count();

    part_start = Clock::now();
    if (i >= par.run.relaxation) {
        if (i == par.run.relaxation) {
            dish->PDEfield->InitialisePDE(dish->CPM);
            dish->PDEfield->InitialiseDiffusionCoefficients(dish->CPM);
        } else {
            for (int r = 0; r < par.pde.pde_its; ++r)
                dish->PDEfield->ReactionDiffusion(dish->CPM);
        }
    }
    pde_seconds += std::chrono::duration<double>(Clock::now() - part_start).count();
    
    if (par.adhesions.adhesions_enabled) {
        dish->RefreshECMBoundary();
    }
    
    part_start = Clock::now();
    dish->CPM->AmoebaeMove(dish->PDEfield);
    dish->CPM->ValidateExtensionHistory();
    cpm_seconds += std::chrono::duration<double>(Clock::now() - part_start).count();
    
    if (par.adhesions.adhesions_enabled) {
        dish->CreateAdhesionsFromExtensions();

        const auto interactions = dish->CPM->GetCellECMInteractions();
        dish->ApplyAdhesionChanges(interactions);
        dish->CPM->ResetCellECMInteractions();
    }

    part_start = Clock::now();
    if (i >= par.run.relaxation) {
        dish->UpdateECMCrosslinks(L_MMP, L_LOX);
    }
    remodeling_seconds += std::chrono::duration<double>(Clock::now() - part_start).count();
    
    if (par.run.graphics && !(i % par.run.storage_stride)) {
        plotter.Plot();
        info.Menu();
    }
    ++i;
    if (!par.run.combined_output_dir.empty() && i > par.run.relaxation &&
        (i % par.run.storage_stride == 0 || i == par.run.mcs)) {
        dish->WriteCombinedSnapshot(i, L_MMP, L_LOX);
        std::cout << "FRAME_READY " << i << std::endl;
    }
    if (i % 100 == 0 || i == par.run.mcs) {
        const auto now = Clock::now();
        std::ostringstream progress;
        progress << std::fixed << std::setprecision(2)
                  << "PROGRESS MCS " << i << "/" << par.run.mcs
                  << " | elapsed " << std::chrono::duration<double>(now - simulation_start).count() << " s"
                  << " | interval " << std::chrono::duration<double>(now - interval_start).count() << " s"
                  << " | ECM " << ecm_seconds << " s"
                  << " | PDE " << pde_seconds << " s"
                  << " | CPM " << cpm_seconds << " s"
                  << " | crosslinks " << remodeling_seconds << " s";
        std::cout << progress.str() << std::endl;
        interval_start = now;
        ecm_seconds = pde_seconds = cpm_seconds = remodeling_seconds = 0.0;
    }
    if (i == par.run.mcs) {
        std::cout << "Completed " << i << " CPM steps" << std::endl;
        for (int l = 0; l < dish->PDEfield->Layers(); ++l) {
            double sum = 0.0;
            for (int x = 0; x < par.domain.sizex; ++x)
                for (int y = 0; y < par.domain.sizey; ++y)
                    sum += dish->PDEfield->get_PDEvars(l, x, y);
            std::cout << "PDE layer " << l << " total = " << sum << std::endl;
        }
    }
}

void PDE::InitialisePDE(CellularPotts *cpm) {
    for (int x = 0; x < sizex; x++) {
        for (int y = 0; y < sizey; y++) {
            for (int l=0; l<Layers(); l++) {
                setValue(l,x,y,par.pde.init_conc[l]);
                //PDEvars[l][x][y] = par.init_conc[l]; // Old method
            }
            //PDEvars[0][x][y] = 0; // Old method for a single layer
        }
    }
    PROFILE_PRINT
}

void PDE::DerivativesPDE(CellularPotts *cpm, PDEFIELD_TYPE *derivs, int x, int y) {
    // inside cells
    if (cpm->Sigma(x, y)>0) {
        for (int l=0; l < par.pde.n_chem; l++) {
            derivs[l] = par.pde.secr_rate[l];
        }
        //derivs[0] = par.secr_rate[0]; // Old code for 1 layer
    } else { // outside cells
        for (int l=0; l < par.pde.n_chem; l++) {
            derivs[l] = -par.pde.decay_rate[l] * PDEvars[l][x][y];
        }
        //derivs[0] = -par.decay_rate[0] * PDEvars[0][x][y]; // Old code for 1 layer
    }
    PROFILE_PRINT
}

void PDE::Secrete(CellularPotts *cpm) {
    const double dt = par.pde.dt;
    for (int x = 0; x < sizex; x++) {
        for (int y = 0; y < sizey; y++) {
            // inside cells
            if (cpm->Sigma(x, y)>0) {
                for (int l=0; l < par.pde.n_chem; l++) {
                    PDEvars[l][x][y] = alt_PDEvars[l][x][y] + par.pde.secr_rate[l] * dt;
                }
                //PDEvars[0][x][y] = alt_PDEvars[0][x][y] + par.secr_rate[0] * dt;
            } else {
                // outside cells
                for (int l=0; l < par.pde.n_chem; l++) {
                    PDEvars[l][x][y] = alt_PDEvars[l][x][y] - par.pde.decay_rate[l] * dt * alt_PDEvars[l][x][y];
                }
                //PDEvars[0][x][y] = alt_PDEvars[0][x][y] - par.decay_rate[0] * dt * alt_PDEvars[0][x][y];
            }
        }
    }
    PROFILE_PRINT
}

int PDE::MapColour(double val) {
  return (((int)((val / ((val) + 1.)) * 100)) % 100) + 155;
}

void Plotter::Plot() {
    graphics->BeginScene();
    graphics->ClearImage();

    if (L_plotgrad > -1) {
        SetPDEDensityLayer(L_plotgrad);
        plotPDEDensity();
    }
    if (L_plotcont > -1) {
        SetPDEContourLayer(L_plotcont);
        plotPDEContourLines();
    }
    
    //plotPDEDensity();
    plotCPMCellTypes();
    plotCPMLines();
    //plotPDEContourLines();

    graphics->EndScene();
}

int main(int argc, char *argv[]) {
    if (argc != 2) {
        std::cerr << "Usage: " << argv[0] << " parameter-file\n";
        return 1;
    }
    try {
        par.Read(argv[1]);
        if (par.pde.useopencl || par.pde.usecuda || par.run.load_mcds || par.pde.n_chem == 0)
            throw std::invalid_argument("Combined simulation requires PDE layers, CPU mode, and generated cells");
        if (!par.run.combined_output_dir.empty() && par.run.storage_stride <= 0)
            throw std::invalid_argument("Combined snapshots require a positive storage_stride");
        Seed(par.cpm.rseed);
        start_graphics(argc, argv);
    } catch (const char *error) {
        std::cerr << error << std::endl;
        return 1;
    } catch (const std::exception &error) {
        std::cerr << error.what() << std::endl;
        return 1;
    }
    return 0;
}
