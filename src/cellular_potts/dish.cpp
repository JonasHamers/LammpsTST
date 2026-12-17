/*

Copyright 1996-2006 Roeland Merks, Paulien Hogeweg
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
#include "dish.hpp"
#include "crash.hpp"
#include "info.hpp"
#include "inputoutput.hpp"
#include "parameter.hpp"
#include "pde.hpp"
#include "sticky.hpp"
#include <algorithm>
#include <errno.h>
#include <fstream>
#include <iostream>
#include <list>
#include <math.h>
#include <string.h>
#include <vector>
#include <filesystem>
#include <stdexcept>

#ifdef TST_WITH_LAMMPS_ECM
#include "ecm.hpp"
#include "ecm_boundary_builder.hpp"
#include "adhesion_creation.hpp"
#include <unordered_set>
#endif

#include "../lib/json/json.hpp"
using json = nlohmann::json_abi_v3_11_2::json;

#define EXTERNAL_OFF

extern Parameter par;

using namespace std;

Dish::Dish() {
  ConstructorBody();

  if (par.run.load_mcds) {
    ImportMultiCellDS(par.run.mcds_input);
  } else {
    // Initial cell distribution is defined by user in INIT {} block
    CPM = new CellularPotts(&cell, par.domain.sizex, par.domain.sizey, par.domain.midfield);
    io = new IO(*this);

      if (par.pde.n_chem) {
          int sizex = par.domain.sizex;
          int sizey = par.domain.sizey;
          PDEfield = new PDE(par.pde.n_chem, sizex, sizey);
      }
      
    Init();
    // if (par.target_area > 0) {
    //   for (std::vector<Cell>::iterator c = cell.begin(); c != cell.end(); c++) {
    //     c->SetTargetArea(par.target_area);
    //   }
    // }
  }
  // if (par.target_area > 0)
  //   for (std::vector<Cell>::iterator c = cell.begin(); c != cell.end(); c++) {
  //     c->SetTargetArea(par.target_area);
  //     c->SetTargetPerimeter(par.target_perimeter);
  //   }

  // if (par.ref_adhesive_area > 0)
  //   for (std::vector<Cell>::iterator c = cell.begin(); c != cell.end(); c++) {
  //     c->SetReferenceAdhesiveArea(par.ref_adhesive_area);
  //   }
}

Dish::~Dish() {
    cell.clear();
    delete CPM;
    delete io;
}

void Dish::Plot(Graphics *g) {
    if (sizechange) {
        sizechange = false;
        g->Resize(par.domain.sizex * 2, par.domain.sizey * 2);
    }
    
    if (CPM) CPM->Plot(g);
}

void Dish::ConstructorBody() {
  Cell::maxsigma = 0;

  // Allocate the first "cell": this is the medium (tau=0)
  cell.push_back(Cell(*this, 0));

  // indicate that the first cell is the medium
  cell.front().sigma = 0;
  cell.front().tau = 0;

  CPM = 0;
  PDEfield = 0;
}

bool Dish::CellIsolated(const Cell &c, int **neighbours) const {
  int i;
  for (i = 0; i < (int)cell.size(); i++) {
    if (neighbours[c.sigma][i] == EMPTY)
      break;
    else if (neighbours[c.sigma][i] > 0)
      return false;
  }
  return true;
}

// Based on code by Paulien Hogeweg.
void Dish::CellGrowthAndDivision(void) {
  vector<bool> which_cells(cell.size());

  static int mem_area = 0;

  // if called for the first time: calculate mem_area
  if (!mem_area) {
    mem_area = TargetArea() / CountCells();
  }
  int cell_division = 0;

  vector<Cell>::iterator c;
  for ((c = cell.begin(), c++); c != cell.end(); c++) {

    if ((c->Area() - c->TargetArea()) > c->GrowthThreshold()) {
      c->IncrementTargetArea();
    }

    if ((c->Area() > 2 * mem_area)) {
      which_cells[c->Sigma()] = true;
      cell_division++;
    }
  }
  // Divide scheduled cells
  if (cell_division) {
    CPM->DivideCells(which_cells);
  }
}

int Dish::CountCells(void) const {
  int amount = 0;
  vector<Cell>::const_iterator i;
  for ((i = cell.begin(), i++); i != cell.end(); i++) {
    if (i->AliveP()) {
      amount++;
    } else {
      cerr << "Dead cell\n";
    }
  }
  return amount;
}

int Dish::Area(void) const {
  int total_area = 0;
  vector<Cell>::const_iterator i;
  for ((i = cell.begin(), i++); i != cell.end(); ++i) {
    total_area += i->Area();
  }
  return total_area;
}

int Dish::TargetArea(void) const {
  int total_area = 0;
  vector<Cell>::const_iterator i;
  for ((i = cell.begin(), i++); i != cell.end(); ++i) {
    if (i->AliveP())
      total_area += i->TargetArea();
  }
  return total_area;
}

void Dish::SetCellOwner(Cell &which_cell) { which_cell.owner = this; }

void Dish::ClearGrads(void) {
  vector<Cell>::iterator i;
  for ((i = cell.begin(), i++); i != cell.end(); i++) {
    i->ClearGrad();
  }
}


int Dish::Time(void) const { return CPM->Time(); }

void Dish::MeasureChemConcentrations(void) {
  // clear chemical concentrations
  for (vector<Cell>::iterator c = cell.begin(); c != cell.end(); c++) {
    for (int ch = 0; ch < par.pde.n_chem; ch++)
      c->chem[ch] = 0.;
  }

  // calculate current ones
  for (int ch = 0; ch < par.pde.n_chem; ch++) {
    for (int i = 0; i < SizeX() * SizeY(); i++) {
      int cn = CPM->Sigma(0, i);
      if (cn >= 0)
        cell[cn].chem[ch] += PDEfield->get_PDEvars(ch, 0, i);
    }
  }

  for (vector<Cell>::iterator c = cell.begin(); c != cell.end(); c++) {
    for (int ch = 0; ch < par.pde.n_chem; ch++)
      c->chem[ch] /= (double)c->Area();
  }
}

double round(double v, int n) {
  double ten_pow_n = pow(10, n);
  v *= ten_pow_n;
  return round(v) / ten_pow_n;
}

void Dish::MCDS_import_cell(MCDS_io *mcds, int cell_id) {
}

void Dish::ImportMultiCellDS(std::string const &fname) {
  MCDS_io mcds(par.ResolveInputPath(fname));
  mcds.process_cellshapes();
  mcds.lattice_from_vector();
  par.domain.sizex = mcds.get_size_x();
  par.domain.sizey = mcds.get_size_y();
  delete CPM;
  CPM = new CellularPotts(&cell, par.domain.sizex, par.domain.sizey);
  if (par.pde.n_chem)
    PDEfield = new PDE(par.pde.n_chem, par.domain.sizex, par.domain.sizey);
  int **sigma = CPM->getSigma();
  int **lattice = mcds.get_lattice();
  std::copy(*lattice, (*lattice) + (par.domain.sizex * par.domain.sizey), *sigma);
  for (auto iocell : *mcds.get_cells()) {
    MCDS_import_cell(&mcds, iocell.second.mcds_obj->ID());
  }
  CPM->MeasureCellSizes();
  sizechange = true;
}

void Dish::MCDS_export_cell(MCDS_io *mcds, Cell *cell) {
}

void Dish::ExportMultiCellDS(std::string const &fname) {    
    std::filesystem::path output_path(fname);

     // Write a bare filename to datadir, but respect an explicitly
     // specified relative or absolute path.
     if (!output_path.has_parent_path())
       output_path = std::filesystem::path(par.run.datadir) / output_path;
    
  int **sigma = CPM->get_annealed_sigma(par.run.mcds_anneal_steps);
  MCDS_io mcds;
    
    
  for (vector<Cell>::iterator c = cell.begin() + 1; c != cell.end(); c++) {
    MCDS_export_cell(&mcds, &(*c));
  }
  mcds.set_lattice(sigma, par.domain.sizex, par.domain.sizey);
  mcds.set_unit_mult(par.pde.dx);
  mcds.set_unit_name("micron");
  mcds.denoise(par.run.mcds_denoise_steps);
  mcds.vector_from_lattice();
  mcds.finalize_cellshapes();
  mcds.add_metadata(par.ResolveInputPath("tst_metadata.xml"));
  mcds.add_time();
    mcds.write(output_path.string());

      std::cout << "Done exporting to " << output_path << std::endl;
}

int Dish::SizeX(void) { return CPM->SizeX(); }
int Dish::SizeY(void) { return CPM->SizeY(); }

#ifdef TST_WITH_LAMMPS_ECM
void Dish::InitializeECM() {
    if (par.ecm.fiber_type_parameters.empty()) {
        return;
    }
    
    if (ecm_) {
        throw std::logic_error("The ECM has already been initialized.");
    }
    
    if (par.domain.sizez != 1) {
        throw std::invalid_argument("The combined CPM and ECM simulation requires sizez = 1");
    }

    auto ecm = std::make_unique<ECM>(par);
    
    ecm->prepare_simulation(true, par.run.ecm_settling_steps);
    ecm->reset_timestep();
    ecm_ = std::move(ecm);
}

void Dish::WriteCombinedSnapshot(int step, int mmp_layer, int lox_layer) {
    if (par.run.combined_output_dir.empty()) return;
    if (!ecm_ || !PDEfield || mmp_layer < 0 || lox_layer < 0 ||
        mmp_layer >= PDEfield->Layers() || lox_layer >= PDEfield->Layers())
        throw std::runtime_error("Combined snapshots require an ECM and MMP/LOX fields");
    const std::filesystem::path dir(par.run.combined_output_dir);
    std::filesystem::create_directories(dir);
    const std::string stem = "step_" + std::to_string(step);
    ecm_->write_snapshot((dir / (stem + ".data")).string());
    std::ofstream adhesions(dir / (stem + ".adh"));
    adhesions.exceptions(std::ios::failbit | std::ios::badbit);
    for (std::size_t i = 0; i < ecm_->bead_is_adhesion.size(); ++i)
        if (ecm_->bead_is_adhesion[i]) adhesions << ecm_->bead_lammps_ids[i] << '\n';
    std::ofstream cells(dir / (stem + ".cpm"));
    std::ofstream mmp(dir / (stem + ".mmp"));
    std::ofstream lox(dir / (stem + ".lox"));
    cells.exceptions(std::ios::failbit | std::ios::badbit);
    mmp.exceptions(std::ios::failbit | std::ios::badbit);
    lox.exceptions(std::ios::failbit | std::ios::badbit);
    mmp.precision(17); lox.precision(17);
    for (int x = 0; x < par.domain.sizex; ++x) {
        for (int y = 0; y < par.domain.sizey; ++y) {
            cells << CPM->Sigma(x, y) << ' ';
            mmp << PDEfield->get_PDEvars(mmp_layer, x, y) << ' ';
            lox << PDEfield->get_PDEvars(lox_layer, x, y) << ' ';
        }
        cells << '\n'; mmp << '\n'; lox << '\n';
    }
}

void Dish::AdvanceECM() {
    if (ecm_) {
        ecm_->run_steps(par.run.ecm_steps_per_mcs);
    }
}

void Dish::UpdateECMCrosslinks(int mmp_layer, int lox_layer) {
    if (!ecm_) {
        return;
    }
    
    if (!PDEfield ||
        mmp_layer < 0 || mmp_layer >= PDEfield->Layers() ||
        lox_layer < 0 || lox_layer >= PDEfield->Layers()) {
        throw std::invalid_argument("Valid MMP and LOX PDE layers are required");
    }
    
    const auto sample_layer = [this](int layer, int x, int y) {
        if (x < 0 || x >= par.domain.sizex || y < 0 || y >= par.domain.sizey) {
            return 0.0;
        }
        return static_cast<double>(PDEfield->get_PDEvars(layer, x, y));
    };
    
    const ConcentrationSampler2D mmp = [&](int x, int y) {
        return sample_layer(mmp_layer, x, y);
    };

    const ConcentrationSampler2D lox = [&](int x, int y) {
        return sample_layer(lox_layer, x, y);
    };

    const double duration = par.run.ecm_remodeling_duration;

    // Select both changes before modifying the network.
    const auto to_create = ecm_->select_PDE_crosslinks_to_create(lox, duration);
    const auto to_delete = ecm_->select_PDE_crosslinks_to_delete(mmp, duration);

    ecm_->delete_crosslinks(to_delete);
    ecm_->create_crosslinks(to_create);
}

void Dish::RefreshECMBoundary() {
    if (!ecm_)
        throw std::logic_error("Cannot refresh the boundary without an ECM");

    ECMBoundaryBuilder builder;
    CPM->SetECMBoundaryState(builder.build(*ecm_));
}

void Dish::ApplyAdhesionChanges(const CellECMInteractions &interactions) {
    if (!ecm_)
        throw std::logic_error("Cannot apply adhesion changes without an ECM");

    const auto &moves = interactions.move_adhesion_particles;
    if (moves.par_id.size() != moves.new_pos.size())
        throw std::invalid_argument("Adhesion move IDs and positions do not match");

    std::vector<std::size_t> moved_indices;
    std::vector<Vec3> new_positions;
    moved_indices.reserve(moves.par_id.size());
    new_positions.reserve(moves.new_pos.size());
    for (std::size_t i = 0; i < moves.par_id.size(); ++i) {
        moved_indices.push_back(ecm_->bead_index_from_id(moves.par_id[i]));
        new_positions.push_back(Vec3{moves.new_pos[i].x, moves.new_pos[i].y, 0.0});
    }

    std::vector<std::size_t> released_indices;
    released_indices.reserve(interactions.remove_adhesion_particles.par_id.size());
    for (int id : interactions.remove_adhesion_particles.par_id)
        released_indices.push_back(ecm_->bead_index_from_id(id));

    ecm_->move_adhesions(moved_indices, new_positions);
    ecm_->release_adhesions(released_indices);
}

void Dish::CreateAdhesionsFromExtensions() {
    if (!ecm_)
        throw std::logic_error("Cannot create adhesions without an ECM");

    const auto pixels = CPM->history.get_positions();
    if (pixels.empty())
        return;

    const std::unordered_set<PixelPos> zone(pixels.begin(), pixels.end());
    const auto in_zone = [&zone](int x, int y) {
        return zone.count(PixelPos(x, y)) != 0;
    };

    ecm_->create_adhesions(in_zone, pixels.size());
    CPM->history.clear();
}

void Dish::CreateInitialAdhesions() {
    if (!ecm_)
        throw std::logic_error("Cannot create adhesions without an ECM");

    if (par.adhesions.num_initial_adhesions < 0)
        throw std::invalid_argument("num_initial_adhesions must be nonnegative");

    const auto pixels = adhesion_zone(*CPM);
    const std::unordered_set<PixelPos> zone(pixels.begin(), pixels.end());

    const auto in_zone = [&zone](int x, int y) {
        return zone.count(PixelPos(x, y)) != 0;
    };

    const std::size_t created =
        ecm_->create_adhesions(in_zone, par.adhesions.num_initial_adhesions);

    std::cout << "Created " << created << " of "
              << par.adhesions.num_initial_adhesions
              << " requested initial adhesions" << std::endl;
}

#endif
