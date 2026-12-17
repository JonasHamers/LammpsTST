/** @file run_simulation.cpp
 * @brief Command-line driver for minimization and the Brownian Gaussian-field test.
 */
#include <algorithm>
#include <cmath>
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

#include "ecm.hpp"
#include "tst-cpm-pde/src/parameters/parameter.hpp"

extern Parameter par;

/**
 * @brief Construct, settle, minimize, and optionally evolve a Gaussian-coupled ECM.
 * @param argc Number of command-line arguments.
 * @param argv Program name, optional parameter path, then optional --pde-test cycles output_dir.
 * @return 0 on success; 1 after reporting an exception.
 * @note The run settings define the settling and production steps.
 * @note Output paths can be overwritten by the C++ driver; the Python runner requires a new directory.
 */
int main(int argc, char **argv) {
    // Start the driver wall clock before parameter parsing and network construction.
    const auto runStart = std::chrono::steady_clock::now();
    const char *params_path = argc > 1 ? argv[1] : "tst-cpm-pde/data/LammpsTST.par";

    try {
        // Parse the optional experiment arguments before opening LAMMPS.
        const bool pdeTest = argc > 2 && std::string(argv[2]) == "--pde-test";
        if ((argc > 2 && !pdeTest) || (pdeTest && argc != 5))
            throw std::invalid_argument("usage: run_fibers [settings.par [--pde-test cycles output_dir]]");
        int cycles = 0;
        std::string outputDir;
        if (pdeTest) {
            std::size_t consumed = 0;
            cycles = std::stoi(argv[3], &consumed);
            if (consumed != std::string(argv[3]).size() || cycles <= 0 || cycles > 1000000)
                throw std::invalid_argument("cycles must be an integer from 1 to 1000000");
            outputDir = argv[4];
            if (outputDir.find_first_of("\"\r\n") != std::string::npos)
                throw std::invalid_argument("output directory cannot contain quotes or newlines");
            std::filesystem::create_directories(outputDir);
        }
        // Construct initial geometry/topology and identify the engine's particle groups.
        par.Read(params_path);
        const int stepsPerCycle = par.run.ecm_steps_per_mcs;
        if (pdeTest && cycles > std::numeric_limits<int>::max() / stepsPerCycle)
            throw std::invalid_argument("Total production steps exceed the supported range");
        ECM ecm(par);
        const auto &geometry = ecm.geometry();
        const bool is_2d = par.domain.sizez == 1.0;

        // The experiment chooses the workflow; ECM configures and coordinates its engine.
        ecm.prepare_simulation(pdeTest, par.run.ecm_settling_steps);

        if (pdeTest) {
            // Reset production time while retaining the Brownian random stream.
            ecm.reset_timestep();

            // Gaussian centers are field-array coordinates measured from the box's lower bound.
            // LOX and MMP peak on opposite sides of the box. 
            const double centerX = 0.5 * geometry.sizex_extended;
            const double centerY = 0.5 * geometry.sizey_extended;
            const double centerZ = 0.5 * geometry.sizez_extended;
            const double loxCenterX = centerX - geometry.sizex_extended / 8.0;
            const double mmpCenterX = centerX + geometry.sizex_extended / 8.0;
            const double sigma = (is_2d
                ? std::min(geometry.sizex_extended, geometry.sizey_extended)
                : std::min({geometry.sizex_extended, geometry.sizey_extended,
                            geometry.sizez_extended})) / 10.0;

            // Reuse one field buffer: creation and deletion consume it sequentially.
            std::vector<std::vector<double>> field;
            std::vector<std::vector<std::vector<double>>> field3d;
            if (is_2d) {
                field.assign(geometry.sizex_extended,
                             std::vector<double>(geometry.sizey_extended));
            } else {
                field3d.assign(geometry.sizex_extended,
                    std::vector<std::vector<double>>(geometry.sizey_extended,
                        std::vector<double>(geometry.sizez_extended)));
            }
            const auto axisFactors = [sigma](int size, double center) {
                std::vector<double> factors(size);
                for (int i = 0; i < size; ++i) {
                    const double offset = (i + 0.5 - center) / sigma;
                    factors[i] = std::exp(-0.5 * offset * offset);
                }
                return factors;
            };
            const auto loxX = axisFactors(geometry.sizex_extended, loxCenterX);
            const auto mmpX = axisFactors(geometry.sizex_extended, mmpCenterX);
            const auto gaussianY = axisFactors(geometry.sizey_extended, centerY);
            const auto gaussianZ = is_2d ? std::vector<double>{}
                : axisFactors(geometry.sizez_extended, centerZ);

            const auto fillField = [&](const std::vector<double> &gaussianX, double peak) {
                if (is_2d) {
                    for (std::size_t x = 0; x < field.size(); ++x)
                        for (std::size_t y = 0; y < field[x].size(); ++y)
                            field[x][y] = peak * gaussianX[x] * gaussianY[y];
                } else {
                    for (std::size_t x = 0; x < field3d.size(); ++x)
                        for (std::size_t y = 0; y < field3d[x].size(); ++y) {
                            const double xy = peak * gaussianX[x] * gaussianY[y];
                            for (std::size_t z = 0; z < field3d[x][y].size(); ++z)
                                field3d[x][y][z] = xy * gaussianZ[z];
                        }
                }
            };
            // Open per-cycle bond counts and prepare monotonic wall-clock measurements.
            std::ofstream counts(outputDir + "/crosslinks.csv");
            counts.exceptions(std::ios::failbit | std::ios::badbit);
            counts << "step,new_crosslinks,deleted_crosslinks,total_crosslinks\n";
            using Clock = std::chrono::steady_clock;
            /**
             * @brief Measure elapsed wall-clock time from a steady-clock timestamp.
             * @param start Earlier timestamp from the same clock.
             * @return Elapsed seconds as a double.
             */
            const auto elapsedSeconds = [](Clock::time_point start) {
                return std::chrono::duration<double>(Clock::now() - start).count();
            };
            const int extension = static_cast<int>(geometry.edge_extension);
            const ConcentrationSampler2D sample_2d = [&](int x, int y) {
                return field.at(x + extension).at(y + extension);
            };

            // Run each production block before updating the Gaussian and crosslinks.
            for (int cycle = 1; cycle <= cycles; ++cycle) {
                const int step = cycle * stepsPerCycle;
                const auto mdStart = Clock::now();
                ecm.run_steps(stepsPerCycle);
                std::cout << std::fixed << std::setprecision(6)
                          << "TIMING cycle " << cycle << ", step " << step
                          << ": MD " << stepsPerCycle << " steps = "
                          << elapsedSeconds(mdStart) << " s; driver elapsed = "
                          << elapsedSeconds(runStart) << " s" << std::endl;
                // Both decisions use the same pre-update network and live positions.
                const double peak = static_cast<double>(cycle) / cycles;
                const double duration = par.run.ecm_remodeling_duration;
                const std::string stem = outputDir + "/step_" + std::to_string(step);

                // Keep the existing LOX filenames for the renderer and save MMP separately.
                const auto saveField = [&](const std::string &suffix, double xCenter) {
                    if (is_2d) {
                        std::ofstream values(stem + suffix + ".field");
                        values.exceptions(std::ios::failbit | std::ios::badbit);
                        values << std::setprecision(17);
                        for (const auto &column : field) {
                            for (double value : column) values << value << ' ';
                            values << '\n';
                        }
                    } else {
                        std::ofstream values(stem + suffix + ".gaussian");
                        values.exceptions(std::ios::failbit | std::ios::badbit);
                        values << std::setprecision(17)
                               << "# 3D Gaussian sampled at (x+0.5, y+0.5, z+0.5)\n"
                               << "shape = " << geometry.sizex_extended << " "
                               << geometry.sizey_extended << " " << geometry.sizez_extended << "\n"
                               << "center = " << xCenter << " " << centerY << " " << centerZ << "\n"
                               << "sigma = " << sigma << "\n"
                               << "peak = " << peak << "\n";
                    }
                };

                fillField(loxX, peak);
                saveField("", loxCenterX);
                const auto creationStart = Clock::now();
                const auto toCreate = is_2d
                    ? ecm.select_PDE_crosslinks_to_create(sample_2d, duration)
                    : ecm.select_PDE_crosslinks_to_create(field3d, duration);
                std::cout << "TIMING cycle " << cycle << ", step " << step
                          << ": select creation = " << elapsedSeconds(creationStart)
                          << " s; driver elapsed = " << elapsedSeconds(runStart)
                          << " s" << std::endl;

                fillField(mmpX, peak);
                saveField(".mmp", mmpCenterX);
                const auto deletionStart = Clock::now();
                const auto toDelete = is_2d
                    ? ecm.select_PDE_crosslinks_to_delete(sample_2d, duration)
                    : ecm.select_PDE_crosslinks_to_delete(field3d, duration);
                std::cout << "TIMING cycle " << cycle << ", step " << step
                          << ": select deletion = " << elapsedSeconds(deletionStart)
                          << " s; driver elapsed = " << elapsedSeconds(runStart)
                          << " s" << std::endl;

                // Both selections are complete before either update changes topology.
                const auto updateStart = Clock::now();
                ecm.delete_crosslinks(toDelete);
                ecm.create_crosslinks(toCreate);
                std::cout << "TIMING cycle " << cycle << ", step " << step
                          << ": apply crosslink updates = " << elapsedSeconds(updateStart)
                          << " s; driver elapsed = " << elapsedSeconds(runStart)
                          << " s" << std::endl;

                ecm.write_snapshot(stem + ".data");
                // Flush counts and the frame-ready marker so the plotter can react immediately.
                counts << step << ',' << toCreate.size() << ','
                       << toDelete.size() << ',' << ecm.crosslinks.size() << '\n';
                counts.flush();
                std::cout << "PDE_FRAME " << step << (is_2d ? "" : " 3") << std::endl;
            }
            // Report driver elapsed time, which can overlap Python rendering.
            std::cout << "TIMING driver total (including initialization and snapshot output) = "
                      << elapsedSeconds(runStart) << " s" << std::endl;
        }

        std::printf("done: %g beads\n", ecm.bead_count());

        return 0;

    // Convert initialization, engine, and output failures to a nonzero exit status.
    } catch (const std::exception &e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
}
