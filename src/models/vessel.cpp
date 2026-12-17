/*

Copyright 1996-2006 Roeland Merks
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
#include <stdio.h>
#ifndef __APPLE__
#include <malloc.h>
#endif
#include "cell.hpp"
#include "dish.hpp"
#include "graph.hpp"
#include "info.hpp"
#include "parameter.hpp"
#include "plotter.hpp"
#include "profiler.hpp"
#include "random.hpp"
#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <math.h>
#include <thread>

using namespace std;

INIT {
  try {
    // Define initial distribution of cells
    CPM->GrowInCells(par.cpm.n_init_cells, par.cpm.size_init_cells, par.cpm.subfield);
    CPM->ConstructInitCells(*this);

    // If we have only one big cell and divide it a few times
    // we start with a nice initial clump of cells.
    //
    // The behavior can be changed in the parameter file.
    for (int i = 0; i < par.cpm.divisions; i++) {
      CPM->DivideCells();
    }

    CPM->InitialiseEdgeList();

  } catch (const char *error) {
    cerr << "Caught exception\n";
    std::cerr << error << "\n";
    exit(1);
  }
}

TIMESTEP {
  try {
    static int i = 0;
    static Dish *dish = new Dish();
    static Info *info = new Info(*dish, *this);
    static Plotter plotter = Plotter(dish, this);
    if (i >= par.run.relaxation) {
      if (par.pde.useopencl) {
        #ifdef CL_PDE
        PROFILE(opencl_diff,
                dish->PDEfield->SecreteAndDiffuseCL(dish->CPM, par.pde.pde_its);)
        #else
        std::cerr << "OpenCL is not installed!\n";
        #endif
      } else if (i == par.run.relaxation) {
        dish->PDEfield->InitialisePDE(dish->CPM);
        dish->PDEfield->InitialiseDiffusionCoefficients(dish->CPM);
#ifdef CUDA_ENABLED
        if (par.pde.usecuda)
          dish->PDEfield->InitialiseCuda();
#endif
      } else {
        for (int r = 0; r < par.pde.pde_its; r++) {
          if (!par.pde.usecuda) {
            dish->PDEfield->ReactionDiffusion(dish->CPM);
            // dish->PDEfield->Secrete(dish->CPM);
            // dish->PDEfield->Diffuse(1);
          }
#ifdef CUDA_ENABLED
          if (par.pde.usecuda)
            dish->PDEfield->cuPDEsteps(dish->CPM, par.pde.pde_its);
#endif
        }
      }
    }
    PROFILE(amoebamove, dish->CPM->AmoebaeMove(dish->PDEfield);)

    if (par.run.graphics && !(i % par.run.storage_stride)) {
      PROFILE(all_plots, plotter.Plot();)
      char title[400];
      snprintf(title, 399, "CellularPotts: %.2f hr",
               dish->PDEfield->TheTime() / 3600);
      info->Menu();
    }
    if (par.run.store && !(i % par.run.storage_stride)) {
          char fname[200], fname_mcds[200];
          snprintf(fname, 199, "%s/extend%05d.png", par.run.datadir.c_str(), i);
          PROFILE(all_plots, plotter.Plot();)
          Write(fname);
    }
    i++;
  } catch (const char *error) {
    cerr << "Caught exception\n";
    std::cerr << error << "\n";
    exit(1);
  }
  PROFILE_PRINT
}

void PDE::InitialisePDE(CellularPotts *cpm) {
  for (int x = 0; x < sizex; x++) {
    for (int y = 0; y < sizey; y++) {
      PDEvars[0][x][y] = 0;
    }
  }
  PROFILE_PRINT
}

// void PDE::InitialiseDiffusionCoefficients(CellularPotts *cpm) {
//   for (int x = 0; x < sizex; x++) {
//     for (int y = 0; y < sizey; y++) {
//       for (int l = 0; l < par.n_chem; l++) {
//         DiffCoeffs[l][x][y] = par.diff_coeff[l];
//       }
//     }
//   }
//   PROFILE_PRINT
// }
void PDE::DerivativesPDE(CellularPotts *cpm, PDEFIELD_TYPE *derivs, int x,
                         int y) {
  // inside cells
  if (cpm->Sigma(x, y)) {
    derivs[0] = par.pde.secr_rate[0];
  } else {
    // outside cells
    derivs[0] = -par.pde.decay_rate[0] * PDEvars[0][x][y];
  }
  PROFILE_PRINT
}

void PDE::Secrete(CellularPotts *cpm) {
  const double dt = par.pde.dt;
  for (int x = 0; x < sizex; x++) {
    for (int y = 0; y < sizey; y++) {
      // inside cells
      if (cpm->Sigma(x, y)) {
        PDEvars[0][x][y] = alt_PDEvars[0][x][y] + par.pde.secr_rate[0] * dt;
      } else {
        // outside cells
        PDEvars[0][x][y] = alt_PDEvars[0][x][y] -
                           par.pde.decay_rate[0] * dt * alt_PDEvars[0][x][y];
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

  plotPDEDensity();
  plotCPMCellTypes();
  plotCPMLines();
  plotPDEContourLines();

  graphics->EndScene();
}

int main(int argc, char *argv[]) {
  extern Parameter par;
  try {
    par.Read(argv[1]);
    Seed(par.cpm.rseed);
    start_graphics(argc, argv);
  } catch (const char *error) {
    std::cerr << error << std::endl;
    return 1;
  }
  return 0;
}
