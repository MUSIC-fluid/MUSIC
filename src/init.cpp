// Copyright 2011 @ Bjoern Schenke, Sangyong Jeon, and Charles Gale
#include "init.h"

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

#include "util.h"

#ifndef _OPENMP
#define omp_get_thread_num() 0
#define omp_get_num_threads() 1
#else
#include <omp.h>
#endif

using std::ifstream;
using std::vector;
using Util::hbarc;

Init::Init(
    const EOS &eosIn, InitData &DATA_in,
    std::shared_ptr<HydroSourceBase> hydro_source_ptr_in)
    : DATA(DATA_in), eos(eosIn) {
    hydro_source_terms_ptr = hydro_source_ptr_in;
}

void Init::InitArena(
    Fields &arenaFieldsPrev, Fields &arenaFieldsCurr, Fields &arenaFieldsNext) {
    print_num_of_threads();
    music_message.info("initArena");
    if (DATA.Initial_profile == 0) {
        music_message << "Using Initial_profile=" << DATA.Initial_profile;
        music_message << ", nx=" << DATA.nx << ", ny=" << DATA.ny;
        music_message << ", dx=" << DATA.delta_x << " fm, dy=" << DATA.delta_y
                      << " fm.";
        music_message.flush("info");
    } else if (DATA.Initial_profile == 1) {
        music_message << "Using Initial_profile=" << DATA.Initial_profile;
        DATA.nx = 2;
        DATA.ny = 2;
        DATA.neta = 695;
        DATA.delta_x = 0.1;
        DATA.delta_y = 0.1;
        DATA.delta_eta = 0.02;
        DATA.eta_size = DATA.delta_eta * (DATA.neta - 1);
        DATA.eta_min = -DATA.eta_size / 2.;
        music_message << ", nx=" << DATA.nx << ", ny=" << DATA.ny;
        music_message << ", dx=" << DATA.delta_x << " fm, dy=" << DATA.delta_y
                      << " fm. ";
        music_message << "neta=" << DATA.neta << ", deta=" << DATA.delta_eta;
        music_message.flush("info");
    } else if (DATA.Initial_profile == 8) {
        music_message.info(DATA.initName);
        ifstream profile(DATA.initName.c_str());
        if (!profile.is_open()) {
            music_message << "Initial profile: " << DATA.initName
                          << " not found.";
            music_message.flush("error");
            exit(1);
        }
        std::string dummy;
        int nx, ny, neta;
        double deta, dx, dy, dummy2;
        // read the first line with general info
        profile >> dummy >> dummy >> dummy2 >> dummy >> neta >> dummy >> nx
            >> dummy >> ny >> dummy >> deta >> dummy >> dx >> dummy >> dy;
        profile.close();
        music_message << "Using Initial_profile=" << DATA.Initial_profile
                      << ". Overwriting transverse lattice dimensions:";
        DATA.nx = nx;
        DATA.ny = ny;
        DATA.delta_x = dx;
        DATA.delta_y = dy;

        music_message << "neta=" << neta << ", nx=" << nx << ", ny=" << ny;
        music_message << "deta=" << DATA.delta_eta << ", dx=" << DATA.delta_x
                      << " fm, dy=" << DATA.delta_y << " fm.";
        music_message.flush("info");
    } else if (
        DATA.Initial_profile == 9 || DATA.Initial_profile == 91
        || DATA.Initial_profile == 92 || DATA.Initial_profile == 93
        || DATA.Initial_profile == 94 || DATA.Initial_profile == 95) {
        music_message.info(DATA.initName);
        ifstream profile(DATA.initName.c_str());
        if (!profile.is_open()) {
            music_message << "Initial profile: " << DATA.initName
                          << " not found.";
            music_message.flush("error");
            exit(1);
        }
        std::string dummy;
        int nx, ny, neta;
        double deta, dx, dy, dummy2;
        // read the first line with general info
        profile >> dummy >> dummy >> dummy2 >> dummy >> neta >> dummy >> nx
            >> dummy >> ny >> dummy >> deta >> dummy >> dx >> dummy >> dy;
        profile.close();
        music_message << "Using Initial_profile=" << DATA.Initial_profile
                      << ". Overwriting lattice dimensions:";
        DATA.nx = nx;
        DATA.ny = ny;
        DATA.delta_x = dx;
        DATA.delta_y = dy;

        music_message << "neta=" << DATA.neta << ", nx=" << DATA.nx
                      << ", ny=" << DATA.ny;
        music_message << "deta=" << DATA.delta_eta << ", dx=" << DATA.delta_x
                      << " fm, dy=" << DATA.delta_y << " fm.";
        music_message.flush("info");
        if (DATA.resetDtau
            && DATA.delta_tau / DATA.delta_x > DATA.dtaudxRatio) {
            DATA.delta_tau = DATA.delta_x * DATA.dtaudxRatio;
            music_message << "Resetting Delta_Tau = " << DATA.delta_tau
                          << "acording to the CFL condition.";
            music_message.flush("info");
        }
    } else if (DATA.Initial_profile == 11 || DATA.Initial_profile == 111) {
        double tau_overlap = 2. * 7. / (sinh(DATA.beam_rapidity));
        DATA.tau0 = std::max(DATA.tau0, tau_overlap);
        music_message << "tau0 = " << DATA.tau0 << " fm/c.";
        music_message.flush("info");
        if (DATA.reRunCount > 0) {
            DATA.nx += 2 * DATA.reRunPaddingCells();
            DATA.ny += 2 * DATA.reRunPaddingCells();
            // keep dx, dy fixed and the grid centred at x = y = 0
            DATA.x_size = DATA.delta_x * (DATA.nx - 1);
            DATA.y_size = DATA.delta_y * (DATA.ny - 1);
            music_message << "reRunCount = " << DATA.reRunCount
                          << ", nx=" << DATA.nx << ", ny=" << DATA.ny
                          << ", x_size=" << DATA.x_size
                          << " fm, y_size=" << DATA.y_size << " fm";
            music_message.flush("info");
        }
    } else if (DATA.Initial_profile == 112 || DATA.Initial_profile == 113) {
        double tau_overlap = 2. * 7. / (sinh(DATA.beam_rapidity));
        DATA.tau0 = std::max(DATA.tau0, tau_overlap) - DATA.delta_tau;
        music_message << "tau0 = " << DATA.tau0 << " fm/c.";
        music_message.flush("info");
        if (DATA.reRunCount > 0) {
            // the source keeps TA, TB on the original grid and is zero
            // outside it, so only the hydro grid is enlarged
            DATA.nx += 2 * DATA.reRunPaddingCells();
            DATA.ny += 2 * DATA.reRunPaddingCells();
            // keep dx, dy fixed and the grid centred at x = y = 0
            DATA.x_size = DATA.delta_x * (DATA.nx - 1);
            DATA.y_size = DATA.delta_y * (DATA.ny - 1);
            music_message << "reRunCount = " << DATA.reRunCount
                          << ", nx=" << DATA.nx << ", ny=" << DATA.ny
                          << ", x_size=" << DATA.x_size
                          << " fm, y_size=" << DATA.y_size << " fm";
            music_message.flush("info");
        }
    } else if (DATA.Initial_profile == 17) {
        music_message.info(
            "Initialize hydro with source terms from pre-equilibrium model");
    } else if (DATA.Initial_profile == 13 || DATA.Initial_profile == 131) {
        const auto source = hydro_source_terms_ptr.lock();
        const double firstSource = source->get_source_tau_min();
        if (firstSource <= 0.)
            throw std::runtime_error(
                "String deposition must start at positive proper time");
        DATA.tau0 = std::max(
            0.1, 0.02 * std::floor((firstSource - DATA.delta_tau) / 0.02));
        // The first RK stage has no preceding corrector to deposit its
        // other half. Start early enough that its source bin is empty.
        if (DATA.tau0 + DATA.delta_tau / 2. >= firstSource) {
            DATA.tau0 = firstSource / 2.;
            DATA.delta_tau = std::min(DATA.delta_tau, DATA.tau0);
        }
        if (DATA.dynamicGridDetermination && DATA.resetDtau
            && !DATA.boost_invariant) {
            DATA.delta_tau = std::min(
                DATA.delta_tau, DATA.tau0 * DATA.delta_eta * DATA.dtaudxRatio);
        }
        const double lastSource = source->get_source_tau_max();
        const double duration =
            std::max(DATA.tau_size, lastSource - DATA.tau0 + DATA.delta_tau);
        const double steps = std::ceil(duration / DATA.delta_tau);
        if (steps >= std::numeric_limits<int>::max() || !std::isfinite(steps))
            throw std::runtime_error(
                "String deposition requires too many hydro time steps");
        DATA.nt = static_cast<int>(steps);
        DATA.tau_size = duration;
        music_message << "String evolution: tau0 = " << DATA.tau0
                      << " fm/c, dtau = " << DATA.delta_tau
                      << " fm/c, time steps = " << DATA.nt;
        music_message.flush("info");
    } else if (DATA.Initial_profile == 132) {
        // the event-averaged string source, deposited at tau_s in the RK
        // stages of two steps: the evolution starts one step before tau_s
        const double tauSource =
            hydro_source_terms_ptr.lock()->get_source_tau_min();
        if (DATA.resetDtau) {
            // the CFL condition on the file's grid, in eta at tau0:
            // dtau <= (tau_s - dtau) deta dtaudxRatio
            const double etaRatio = DATA.delta_eta * DATA.dtaudxRatio;
            DATA.delta_tau = std::min(
                DATA.delta_tau, std::min(
                                    std::min(
                                        DATA.delta_x * DATA.dtaudxRatio,
                                        DATA.delta_y * DATA.dtaudxRatio),
                                    tauSource * etaRatio / (1. + etaRatio)));
        }
        DATA.delta_tau = std::min(DATA.delta_tau, 0.5 * tauSource);
        DATA.tau0 = tauSource - DATA.delta_tau;
        DATA.nt = static_cast<int>(DATA.tau_size / DATA.delta_tau + 0.5);
        music_message << "Event-averaged source at tau = " << tauSource
                      << " fm/c: tau0 = " << DATA.tau0
                      << " fm/c, dtau = " << DATA.delta_tau
                      << " fm/c, time steps = " << DATA.nt;
        music_message.flush("info");
    } else if (DATA.Initial_profile == 30) {
        DATA.tau0 = hydro_source_terms_ptr.lock()->get_source_tau_min();
    } else if (DATA.Initial_profile == 42) {
        // initial condition from the JETSCAPE framework
        music_message << "Using Initial_profile=" << DATA.Initial_profile
                      << ". Overwriting lattice dimensions:";
        music_message.flush("info");

        const int nx = static_cast<int>(
            sqrt(jetscape_initial_energy_density.size() / DATA.neta));
        const int ny = nx;
        DATA.nx = nx;
        DATA.ny = ny;
        DATA.x_size = DATA.delta_x * nx;
        DATA.y_size = DATA.delta_y * ny;

        music_message << "neta = " << DATA.neta << ", nx = " << nx
                      << ", ny = " << ny;
        music_message.flush("info");
        music_message << "deta=" << DATA.delta_eta << ", dx=" << DATA.delta_x
                      << " fm, dy=" << DATA.delta_y << " fm.";
        music_message.flush("info");
        music_message << "x_size = " << DATA.x_size
                      << " fm, y_size = " << DATA.y_size
                      << " fm, eta_size = " << DATA.eta_size;
        music_message.flush("info");
    } else if (DATA.Initial_profile == 101) {
        music_message << "Using Initial_profile = " << DATA.Initial_profile;
        music_message.flush("info");
        music_message << "nx = " << DATA.nx << ", ny = " << DATA.ny
                      << ", neta = " << DATA.neta;
        music_message.flush("info");
        music_message << "dx = " << DATA.delta_x << " fm, dy = " << DATA.delta_y
                      << " fm, deta = " << DATA.delta_eta;
        music_message.flush("info");
    }

    // initialize arena
    arenaFieldsPrev.resizeFields(DATA.nx, DATA.ny, DATA.neta);
    arenaFieldsCurr.resizeFields(DATA.nx, DATA.ny, DATA.neta);
    arenaFieldsNext.resizeFields(DATA.nx, DATA.ny, DATA.neta);
    music_message.info("Grid allocated.");

    InitTJb(arenaFieldsPrev, arenaFieldsCurr);

    if (DATA.output_initial_density_profiles) {
        output_initial_density_profiles(arenaFieldsCurr);
    }
} /* InitArena */

void Init::print_num_of_threads() {
#pragma omp parallel for
    for (int i = 0; i < 2; i++) {
        if (i == 0) {
            music_message << "OpenMP: using " << omp_get_num_threads()
                          << " threads.";
            music_message.flush("info");
        }
    }
}

//! This is a shell function to initial hydrodynamic fields
void Init::InitTJb(Fields &arenaFieldsPrev, Fields &arenaFieldsCurr) {
    if (DATA.Initial_profile == 0) {
        // Gubser flow test
        music_message.info(" Perform Gubser flow test ... ");
        music_message.info(" ----- information on initial distribution -----");

#pragma omp parallel for
        for (int ieta = 0; ieta < arenaFieldsCurr.nEta(); ieta++) {
            initial_Gubser_XY(ieta, arenaFieldsPrev, arenaFieldsCurr);
        }

        if (DATA.turn_on_QS) {
            if (DATA.use_rhoQS_to_rhoB_ratios) {
                music_message << "Electric charge and strangeness densities "
                              << "initialized with"
                              << "rhoQ = " << DATA.ratio_q << " rhoB"
                              << " rhoS = " << DATA.ratio_s << " rhoB";
                music_message.flush("info");
                for (int ieta = 0; ieta < arenaFieldsCurr.nEta(); ieta++) {
                    initial_QS_with_rhob_ratios_XY(
                        ieta, arenaFieldsPrev, arenaFieldsCurr);
                }
            } else {
                music_message << "Initialize electric charge and strangeness "
                              << "densities to zero";
                music_message.flush("info");
                for (int ieta = 0; ieta < arenaFieldsCurr.nEta(); ieta++) {
                    initial_QS_with_zero_XY(
                        ieta, arenaFieldsPrev, arenaFieldsCurr);
                }
            }
        }
    } else if (DATA.Initial_profile == 1) {
        // code test in 1+1 D vs Monnai's results
        music_message.info(" Perform 1+1D test vs Monnai's results... ");
        initial_1p1D_eta(arenaFieldsPrev, arenaFieldsCurr);
    } else if (DATA.Initial_profile == 8) {
        // read in the profile from file
        // - IPGlasma initial conditions with initial flow
        music_message.info(" ----- information on initial distribution -----");
        music_message << "file name used: " << DATA.initName;
        music_message.flush("info");

#pragma omp parallel for
        for (int ieta = 0; ieta < arenaFieldsCurr.nEta(); ieta++) {
            initial_IPGlasma_XY(ieta, arenaFieldsPrev, arenaFieldsCurr);
        }
    } else if (
        DATA.Initial_profile == 9 || DATA.Initial_profile == 91
        || DATA.Initial_profile == 92 || DATA.Initial_profile == 93
        || DATA.Initial_profile == 94) {
        // read in the profile from file

#pragma omp parallel for
        for (int ieta = 0; ieta < arenaFieldsCurr.nEta(); ieta++) {
            initial_IPGlasma_XY_with_pi(ieta, arenaFieldsPrev, arenaFieldsCurr);
        }
    } else if (DATA.Initial_profile == 95) {
        initial3D_IPGlasma_XY_with_pi(arenaFieldsPrev, arenaFieldsCurr);
    } else if (DATA.Initial_profile == 11 || DATA.Initial_profile == 111) {
        // read in the transverse profile from file with finite rho_B
        // the initial entropy and net baryon density profile are
        // constructed by nuclear thickness function TA and TB.
        // Along the longitudinal direction an asymmetric contribution from
        // target and projectile thickness function is allowed
        music_message.info(" ----- information on initial distribution -----");
        music_message << "file name used: " << DATA.initName_TA << " and "
                      << DATA.initName_TB;
        music_message.flush("info");

        initial_MCGlb_with_rhob(arenaFieldsPrev, arenaFieldsCurr);
    } else if (DATA.Initial_profile == 112 || DATA.Initial_profile == 113) {
        music_message.info("Initialize hydro with source terms from TA and TB");
#pragma omp parallel for
        for (int ieta = 0; ieta < arenaFieldsCurr.nEta(); ieta++) {
            initial_with_zero_XY(ieta, arenaFieldsPrev, arenaFieldsCurr);
        }
    } else if (DATA.Initial_profile == 17) {
        music_message.info(
            "Initialize hydro with source terms from pre-equilibrium model");
#pragma omp parallel for
        for (int ieta = 0; ieta < arenaFieldsCurr.nEta(); ieta++) {
            initial_with_zero_XY(ieta, arenaFieldsPrev, arenaFieldsCurr);
        }
    } else if (
        DATA.Initial_profile == 13 || DATA.Initial_profile == 131
        || DATA.Initial_profile == 132) {
        music_message.info("Initialize hydro with source terms");
#pragma omp parallel for
        for (int ieta = 0; ieta < arenaFieldsCurr.nEta(); ieta++) {
            initial_with_zero_XY(ieta, arenaFieldsPrev, arenaFieldsCurr);
        }
    } else if (DATA.Initial_profile == 30) {
#pragma omp parallel for
        for (int ieta = 0; ieta < arenaFieldsCurr.nEta(); ieta++) {
            initial_AMPT_XY(ieta, arenaFieldsPrev, arenaFieldsCurr);
        }
    } else if (DATA.Initial_profile == 42) {
        // initialize hydro with vectors from JETSCAPE
        music_message.info(" ----- information on initial distribution -----");
        music_message << "initialized with a JETSCAPE initial condition.";
        music_message.flush("info");
#pragma omp parallel for
        for (int ieta = 0; ieta < arenaFieldsCurr.nEta(); ieta++) {
            initial_with_jetscape(ieta, arenaFieldsPrev, arenaFieldsCurr);
        }
        clean_up_jetscape_arrays();
    } else if (DATA.Initial_profile == 101) {
        music_message.info(" ----- information on initial distribution -----");
        music_message << "file name used: " << DATA.initName;
        music_message.flush("info");
        initial_UMN_with_rhob(arenaFieldsPrev, arenaFieldsCurr);
    }

    // *** This should be modified for each initial conditions case.

    if (!DATA.viscosity_flag) {
        // for ideal hydrodynamic simualtions set all viscous tensor to zero
        music_message << "Running ideal hydrodynamic simulations ...";
        music_message.flush("info");
        music_message << "Setting the initial viscous tensor to zero.";
        music_message.flush("info");
        const int grid_neta = arenaFieldsCurr.nEta();
        const int grid_nx = arenaFieldsCurr.nX();
        const int grid_ny = arenaFieldsCurr.nY();
#pragma omp parallel for collapse(3)
        for (int ieta = 0; ieta < grid_neta; ieta++) {
            for (int ix = 0; ix < grid_nx; ix++) {
                for (int iy = 0; iy < grid_ny; iy++) {
                    int idx = arenaFieldsPrev.getFieldIdx(ix, iy, ieta);
                    arenaFieldsPrev.piBulk_[idx] = 0.;
                    arenaFieldsCurr.piBulk_[idx] = 0.;
                    for (int j = 0; j < 14; j++) {
                        arenaFieldsPrev.Wmunu_[j][idx] = 0;
                        arenaFieldsCurr.Wmunu_[j][idx] = 0;
                    }
                }
            }
        }
    }
    music_message.info("initial distribution done.");
}

void Init::initial_Gubser_XY(
    int ieta, Fields &arenaFieldsPrev, Fields &arenaFieldsCurr) {
    std::string input_filename;
    std::string input_filename_prev;
    if (DATA.turn_on_shear) {
        input_filename = "tests/Gubser_flow/Initial_Profile.dat";
    } else {
        input_filename = "tests/Gubser_flow/y=0_tau=1.00_ideal.dat";
        input_filename_prev = "tests/Gubser_flow/y=0_tau=0.98_ideal.dat";
    }

    ifstream profile(input_filename.c_str());
    if (!profile.good()) {
        music_message << "Init::InitTJb: "
                      << "Can not open the initial file: " << input_filename;
        music_message.flush("error");
        exit(1);
    }
    ifstream profile_prev;
    if (!DATA.turn_on_shear) {
        profile_prev.open(input_filename_prev.c_str());
        if (!profile_prev.good()) {
            music_message << "Init::InitTJb: "
                          << "Can not open the initial file: "
                          << input_filename_prev;
            music_message.flush("error");
            exit(1);
        }
    }

    const int nx = arenaFieldsCurr.nX();
    const int ny = arenaFieldsCurr.nY();
    const int nPoints = nx * ny;
    std::vector<double> temp_profile_ed(nPoints, 0);
    std::vector<double> temp_profile_ux(nPoints, 0);
    std::vector<double> temp_profile_uy(nPoints, 0);
    std::vector<double> temp_profile_ed_prev(nPoints, 0);
    std::vector<double> temp_profile_rhob(nPoints, 0);
    std::vector<double> temp_profile_rhob_prev(nPoints, 0);
    std::vector<double> temp_profile_ux_prev(nPoints, 0);
    std::vector<double> temp_profile_uy_prev(nPoints, 0);
    std::vector<double> temp_profile_pixx(nPoints, 0);
    std::vector<double> temp_profile_piyy(nPoints, 0);
    std::vector<double> temp_profile_pixy(nPoints, 0);
    std::vector<double> temp_profile_pi00(nPoints, 0);
    std::vector<double> temp_profile_pi0x(nPoints, 0);
    std::vector<double> temp_profile_pi0y(nPoints, 0);
    std::vector<double> temp_profile_pi33(nPoints, 0);

    double dummy;
    for (int ix = 0; ix < nx; ix++) {
        for (int iy = 0; iy < ny; iy++) {
            int idx = ix * ny + iy;
            if (DATA.turn_on_shear) {
                profile >> dummy >> dummy >> temp_profile_ed[idx]
                    >> temp_profile_ux[idx] >> temp_profile_uy[idx];
                profile >> temp_profile_pixx[idx] >> temp_profile_piyy[idx]
                    >> temp_profile_pixy[idx] >> temp_profile_pi00[idx]
                    >> temp_profile_pi0x[idx] >> temp_profile_pi0y[idx]
                    >> temp_profile_pi33[idx];
            } else {
                profile >> dummy >> dummy >> temp_profile_ed[idx]
                    >> temp_profile_rhob[idx] >> temp_profile_ux[idx]
                    >> temp_profile_uy[idx];
                profile_prev >> dummy >> dummy >> temp_profile_ed_prev[idx]
                    >> temp_profile_rhob_prev[idx] >> temp_profile_ux_prev[idx]
                    >> temp_profile_uy_prev[idx];
            }
        }
    }
    profile.close();
    if (!DATA.turn_on_shear) {
        profile_prev.close();
    }

    for (int ix = 0; ix < nx; ix++) {
        for (int iy = 0; iy < ny; iy++) {
            int idx_loc = ix * ny + iy;
            double rhob = 0.0;
            if (!DATA.turn_on_shear && DATA.turn_on_rhob) {
                rhob = temp_profile_rhob[idx_loc];
            }
            double epsilon = temp_profile_ed[idx_loc];

            int idx = arenaFieldsCurr.getFieldIdx(ix, iy, ieta);
            arenaFieldsPrev.e_[idx] = epsilon;
            arenaFieldsCurr.e_[idx] = epsilon;
            arenaFieldsPrev.rhob_[idx] = rhob;
            arenaFieldsCurr.rhob_[idx] = rhob;

            double utau_local = sqrt(
                1. + temp_profile_ux[idx_loc] * temp_profile_ux[idx_loc]
                + temp_profile_uy[idx_loc] * temp_profile_uy[idx_loc]);
            arenaFieldsCurr.u_[0][idx] = utau_local;
            arenaFieldsCurr.u_[1][idx] = temp_profile_ux[idx_loc];
            arenaFieldsCurr.u_[2][idx] = temp_profile_uy[idx_loc];
            arenaFieldsCurr.u_[3][idx] = 0.;
            for (int i = 0; i < 4; i++) {
                arenaFieldsPrev.u_[i][idx] = arenaFieldsCurr.u_[i][idx];
            }

            if (!DATA.turn_on_shear) {
                double utau_prev = sqrt(
                    1.
                    + temp_profile_ux_prev[idx_loc]
                          * temp_profile_ux_prev[idx_loc]
                    + temp_profile_uy_prev[idx_loc]
                          * temp_profile_uy_prev[idx_loc]);
                arenaFieldsPrev.u_[0][idx] = utau_prev;
                arenaFieldsPrev.u_[1][idx] = temp_profile_ux_prev[idx_loc];
                arenaFieldsPrev.u_[2][idx] = temp_profile_uy_prev[idx_loc];
                arenaFieldsPrev.u_[3][idx] = 0.;
            }

            if (DATA.turn_on_shear) {
                arenaFieldsCurr.Wmunu_[0][idx] = temp_profile_pi00[idx_loc];
                arenaFieldsCurr.Wmunu_[1][idx] = temp_profile_pi0x[idx_loc];
                arenaFieldsCurr.Wmunu_[2][idx] = temp_profile_pi0y[idx_loc];
                arenaFieldsCurr.Wmunu_[3][idx] = 0.;
                arenaFieldsCurr.Wmunu_[4][idx] = temp_profile_pixx[idx_loc];
                arenaFieldsCurr.Wmunu_[5][idx] = temp_profile_pixy[idx_loc];
                arenaFieldsCurr.Wmunu_[6][idx] = 0.;
                arenaFieldsCurr.Wmunu_[7][idx] = temp_profile_piyy[idx_loc];
                arenaFieldsCurr.Wmunu_[8][idx] = 0.;
                arenaFieldsCurr.Wmunu_[9][idx] = temp_profile_pi33[idx_loc];
            }
            for (int i = 0; i < 10; i++) {
                arenaFieldsPrev.Wmunu_[i][idx] = arenaFieldsCurr.Wmunu_[i][idx];
            }
        }
    }
}

void Init::initial_1p1D_eta(Fields &arenaFieldsPrev, Fields &arenaFieldsCurr) {
    std::string input_ed_filename;
    std::string input_rhob_filename;
    input_ed_filename = "tests/test_1+1D_with_Akihiko/e_baryon_init.dat";
    input_rhob_filename = "tests/test_1+1D_with_Akihiko/rhoB_baryon_init.dat";

    ifstream profile_ed(input_ed_filename.c_str());
    if (!profile_ed.good()) {
        music_message << "Init::InitTJb: "
                      << "Can not open the initial file: " << input_ed_filename;
        music_message.flush("error");
        exit(1);
    }
    ifstream profile_rhob;
    profile_rhob.open(input_rhob_filename.c_str());
    if (!profile_rhob.good()) {
        music_message << "Init::InitTJb: "
                      << "Can not open the initial file: "
                      << input_rhob_filename;
        music_message.flush("error");
        exit(1);
    }

    const int neta = arenaFieldsCurr.nEta();
    std::vector<double> temp_profile_ed(neta);
    std::vector<double> temp_profile_rhob(neta);

    double dummy;
    for (int ieta = 0; ieta < neta; ieta++) {
        profile_ed >> dummy >> temp_profile_ed[ieta];
        profile_rhob >> dummy >> temp_profile_rhob[ieta];
    }
    profile_ed.close();
    profile_rhob.close();

    const int nx = arenaFieldsCurr.nX();
    const int ny = arenaFieldsCurr.nY();
    for (int ieta = 0; ieta < neta; ieta++) {
        double rhob = temp_profile_rhob[ieta];
        double epsilon = temp_profile_ed[ieta] / hbarc;  // fm^-4
        for (int ix = 0; ix < nx; ix++) {
            for (int iy = 0; iy < ny; iy++) {
                int idx = arenaFieldsCurr.getFieldIdx(ix, iy, ieta);
                arenaFieldsCurr.e_[idx] = epsilon;
                arenaFieldsCurr.rhob_[idx] = rhob;
            }
        }
    }
    arenaFieldsPrev.e_.copyFrom(arenaFieldsCurr.e_);
    arenaFieldsPrev.rhob_.copyFrom(arenaFieldsCurr.rhob_);
}

void Init::initial_IPGlasma_XY(
    int ieta, Fields &arenaFieldsPrev, Fields &arenaFieldsCurr) {
    ifstream profile(DATA.initName.c_str());

    std::string dummy;
    // read the information line
    std::getline(profile, dummy);

    const int nx = arenaFieldsCurr.nX();
    const int ny = arenaFieldsCurr.nY();
    std::vector<double> temp_profile_ed(nx * ny);
    std::vector<double> temp_profile_utau(nx * ny);
    std::vector<double> temp_profile_ux(nx * ny);
    std::vector<double> temp_profile_uy(nx * ny);

    // read the one slice
    double density, dummy1, dummy2, dummy3;
    double ux, uy, utau;
    for (int ix = 0; ix < nx; ix++) {
        for (int iy = 0; iy < ny; iy++) {
            int idx = ix * ny + iy;
            profile >> dummy1 >> dummy2 >> dummy3 >> density >> utau >> ux >> uy
                >> dummy >> dummy >> dummy >> dummy;
            temp_profile_ed[idx] = density;
            temp_profile_ux[idx] = ux;
            temp_profile_uy[idx] = uy;
            temp_profile_utau[idx] = sqrt(1. + ux * ux + uy * uy);
            if (ix == 0 && iy == 0) {
                DATA.x_size = -dummy2 * 2;
                DATA.y_size = -dummy3 * 2;
                if (omp_get_thread_num() == 0) {
                    music_message << "eta_size=" << DATA.eta_size
                                  << ", x_size=" << DATA.x_size
                                  << ", y_size=" << DATA.y_size;
                    music_message.flush("info");
                }
            }
        }
    }
    profile.close();

    double eta = DATA.etaAt(ieta);
    double eta_envelop_ed =
        eta_profile_plateau(eta, DATA.eta_flat / 2.0, DATA.eta_fall_off);
    const bool entropy_flag = DATA.initializeEntropy;
    for (int ix = 0; ix < nx; ix++) {
        for (int iy = 0; iy < ny; iy++) {
            int idx_loc = ix * ny + iy;
            int idx = arenaFieldsCurr.getFieldIdx(ix, iy, ieta);

            double rhob = 0.0;
            double epsilon = 0.0;
            if (!entropy_flag) {
                epsilon =
                    (temp_profile_ed[idx_loc] * eta_envelop_ed * DATA.sFactor
                     / hbarc);  // 1/fm^4
            } else {
                double local_sd =
                    (temp_profile_ed[idx_loc] * DATA.sFactor * eta_envelop_ed);
                epsilon = eos.get_s2e(local_sd, rhob);
            }
            epsilon = std::max(Util::small_eps, epsilon);

            arenaFieldsCurr.e_[idx] = epsilon;
            arenaFieldsCurr.rhob_[idx] = rhob;
            arenaFieldsPrev.e_[idx] = epsilon;
            arenaFieldsPrev.rhob_[idx] = rhob;

            arenaFieldsCurr.u_[0][idx] = temp_profile_utau[idx_loc];
            arenaFieldsCurr.u_[1][idx] = temp_profile_ux[idx_loc];
            arenaFieldsCurr.u_[2][idx] = temp_profile_uy[idx_loc];
            arenaFieldsCurr.u_[3][idx] = 0.;
            for (int i = 0; i < 4; i++) {
                arenaFieldsPrev.u_[i][idx] = arenaFieldsCurr.u_[i][idx];
            }
        }
    }
}

void Init::initial_IPGlasma_XY_with_pi(
    int ieta, Fields &arenaFieldsPrev, Fields &arenaFieldsCurr) {
    // Initial_profile == 9 : full T^\mu\nu
    // Initial_profile == 91: e and u^\mu
    // Initial_profile == 92: e only
    // Initial_profile == 93: e, u^\mu, and pi^\mu\nu, no bulk Pi
    // Initial_profile == 94: e, u^\mu, pi^\mu\nu and read a bulk_PI
    double tau0 = DATA.tau0;
    ifstream profile(DATA.initName.c_str());

    std::string dummy;
    // read the information line
    std::getline(profile, dummy);

    const int nx = arenaFieldsCurr.nX();
    const int ny = arenaFieldsCurr.nY();
    std::vector<double> temp_profile_ed(nx * ny, 0.0);
    std::vector<double> temp_profile_utau(nx * ny, 0.0);
    std::vector<double> temp_profile_ux(nx * ny, 0.0);
    std::vector<double> temp_profile_uy(nx * ny, 0.0);
    std::vector<double> temp_profile_ueta(nx * ny, 0.0);
    std::vector<double> temp_profile_pitautau(nx * ny, 0.0);
    std::vector<double> temp_profile_pitaux(nx * ny, 0.0);
    std::vector<double> temp_profile_pitauy(nx * ny, 0.0);
    std::vector<double> temp_profile_pitaueta(nx * ny, 0.0);
    std::vector<double> temp_profile_pixx(nx * ny, 0.0);
    std::vector<double> temp_profile_pixy(nx * ny, 0.0);
    std::vector<double> temp_profile_pixeta(nx * ny, 0.0);
    std::vector<double> temp_profile_piyy(nx * ny, 0.0);
    std::vector<double> temp_profile_piyeta(nx * ny, 0.0);
    std::vector<double> temp_profile_pietaeta(nx * ny, 0.0);
    std::vector<double> temp_profile_PI_bulk(nx * ny, 0.0);

    // read the one slice
    double density, dummy1, dummy2, dummy3;
    double ux, uy, utau, ueta;
    double pitautau, pitaux, pitauy, pitaueta;
    double pixx, pixy, pixeta, piyy, piyeta, pietaeta;
    double PI_bulk;
    for (int ix = 0; ix < nx; ix++) {
        for (int iy = 0; iy < ny; iy++) {
            int idx = iy + ix * ny;
            std::getline(profile, dummy);
            std::stringstream ss(dummy);
            ss >> dummy1 >> dummy2 >> dummy3 >> density >> utau >> ux >> uy
                >> ueta >> pitautau >> pitaux >> pitauy >> pitaueta >> pixx
                >> pixy >> pixeta >> piyy >> piyeta >> pietaeta >> PI_bulk;
            ueta = ueta * tau0;
            temp_profile_ed[idx] = density * DATA.sFactor / hbarc;  // 1/fm^4
            temp_profile_ux[idx] = ux;
            temp_profile_uy[idx] = uy;
            temp_profile_ueta[idx] = ueta;
            temp_profile_utau[idx] = sqrt(1. + ux * ux + uy * uy + ueta * ueta);
            // no hbarc factor for the viscous components
            // they are already in 1/fm^4 from the IP-Glasma output
            double visFactor = DATA.sFactor * DATA.preEqVisFactor;
            if (DATA.FlagResumTransportCoeff) {
                visFactor = DATA.sFactor;
            }
            temp_profile_pixx[idx] = pixx * visFactor;
            temp_profile_pixy[idx] = pixy * visFactor;
            temp_profile_pixeta[idx] = pixeta * tau0 * visFactor;
            temp_profile_piyy[idx] = piyy * visFactor;
            temp_profile_piyeta[idx] = piyeta * tau0 * visFactor;
            temp_profile_PI_bulk[idx] = PI_bulk * visFactor / hbarc;  // 1/fm^4

            utau = temp_profile_utau[idx];
            temp_profile_pietaeta[idx] =
                ((2.
                      * (ux * uy * temp_profile_pixy[idx]
                         + ux * ueta * temp_profile_pixeta[idx]
                         + uy * ueta * temp_profile_piyeta[idx])
                  - (utau * utau - ux * ux) * temp_profile_pixx[idx]
                  - (utau * utau - uy * uy) * temp_profile_piyy[idx])
                 / std::max(utau * utau - ueta * ueta, 0.5));
            // utau^2 - ueta^2 = 1 + ux^2 + uy^2 >= 1; the floor 0.5 only
            // catches a cancellation to ~0 (utau ~ 1/sqrt(eps))
            temp_profile_pitaux[idx] =
                (1. / utau
                 * (temp_profile_pixx[idx] * ux + temp_profile_pixy[idx] * uy
                    + temp_profile_pixeta[idx] * ueta));
            temp_profile_pitauy[idx] =
                (1. / utau
                 * (temp_profile_pixy[idx] * ux + temp_profile_piyy[idx] * uy
                    + temp_profile_piyeta[idx] * ueta));
            temp_profile_pitaueta[idx] =
                (1. / utau
                 * (temp_profile_pixeta[idx] * ux
                    + temp_profile_piyeta[idx] * uy
                    + temp_profile_pietaeta[idx] * ueta));
            temp_profile_pitautau[idx] =
                (1. / utau
                 * (temp_profile_pitaux[idx] * ux
                    + temp_profile_pitauy[idx] * uy
                    + temp_profile_pitaueta[idx] * ueta));
            if (ix == 0 && iy == 0) {
                DATA.x_size = -dummy2 * 2;
                DATA.y_size = -dummy3 * 2;
                if (omp_get_thread_num() == 0) {
                    music_message << "eta_size=" << DATA.eta_size
                                  << ", x_size=" << DATA.x_size
                                  << ", y_size=" << DATA.y_size;
                    music_message.flush("info");
                }
            }
        }
    }
    profile.close();

    double eta = DATA.etaAt(ieta);
    double eta_envelop_ed =
        eta_profile_plateau(eta, DATA.eta_flat / 2.0, DATA.eta_fall_off);
    for (int ix = 0; ix < nx; ix++) {
        for (int iy = 0; iy < ny; iy++) {
            int idx = iy + ix * ny;
            const double rhob = 0.0;
            double epsilon = std::max(
                Util::small_eps, temp_profile_ed[idx] * eta_envelop_ed);

            int Fidx = arenaFieldsCurr.getFieldIdx(ix, iy, ieta);
            arenaFieldsCurr.e_[Fidx] = epsilon;
            arenaFieldsCurr.rhob_[Fidx] = rhob;
            arenaFieldsPrev.e_[Fidx] = epsilon;
            arenaFieldsPrev.rhob_[Fidx] = rhob;

            if (DATA.Initial_profile == 92) {
                arenaFieldsCurr.u_[0][Fidx] = 1.;
                arenaFieldsCurr.u_[1][Fidx] = 0.;
                arenaFieldsCurr.u_[2][Fidx] = 0.;
                arenaFieldsCurr.u_[3][Fidx] = 0.;
            } else {
                arenaFieldsCurr.u_[0][Fidx] = temp_profile_utau[idx];
                arenaFieldsCurr.u_[1][Fidx] = temp_profile_ux[idx];
                arenaFieldsCurr.u_[2][Fidx] = temp_profile_uy[idx];
                arenaFieldsCurr.u_[3][Fidx] = temp_profile_ueta[idx];
            }

            if (DATA.Initial_profile == 9 || DATA.Initial_profile == 93
                || DATA.Initial_profile == 94) {
                arenaFieldsCurr.Wmunu_[0][Fidx] = temp_profile_pitautau[idx];
                arenaFieldsCurr.Wmunu_[1][Fidx] = temp_profile_pitaux[idx];
                arenaFieldsCurr.Wmunu_[2][Fidx] = temp_profile_pitauy[idx];
                arenaFieldsCurr.Wmunu_[3][Fidx] = temp_profile_pitaueta[idx];
                arenaFieldsCurr.Wmunu_[4][Fidx] = temp_profile_pixx[idx];
                arenaFieldsCurr.Wmunu_[5][Fidx] = temp_profile_pixy[idx];
                arenaFieldsCurr.Wmunu_[6][Fidx] = temp_profile_pixeta[idx];
                arenaFieldsCurr.Wmunu_[7][Fidx] = temp_profile_piyy[idx];
                arenaFieldsCurr.Wmunu_[8][Fidx] = temp_profile_piyeta[idx];
                arenaFieldsCurr.Wmunu_[9][Fidx] = temp_profile_pietaeta[idx];

                if (DATA.Initial_profile == 9) {
                    double pressure = eos.get_pressure(epsilon, rhob);
                    if (DATA.turn_on_bulk_chem) {
                        arenaFieldsCurr.piBulk_[Fidx] = 0;
                        arenaFieldsCurr.piBulkChem_[Fidx] =
                            (epsilon / 3. - pressure) * DATA.preEqVisFactor;
                    } else {
                        arenaFieldsCurr.piBulk_[Fidx] =
                            (epsilon / 3. - pressure) * DATA.preEqVisFactor;
                        arenaFieldsCurr.piBulkChem_[Fidx] = 0;
                    }
                } else if (DATA.Initial_profile == 94) {
                    arenaFieldsCurr.piBulk_[Fidx] =
                        temp_profile_PI_bulk[idx];  // 1/fm^4
                }
            }

            if (DATA.FlagResumTransportCoeff) {
                auto grid_c = arenaFieldsCurr.getCell(Fidx);
                regulationResummedTransCoeff(grid_c);
                for (int idx_1d = 0; idx_1d < 10; idx_1d++) {
                    arenaFieldsCurr.Wmunu_[idx_1d][Fidx] = grid_c.Wmunu[idx_1d];
                }
                arenaFieldsCurr.piBulk_[Fidx] = grid_c.pi_b;
                arenaFieldsCurr.piBulkChem_[Fidx] = grid_c.pi_b_chem;
            }
            for (int i = 0; i < 4; i++) {
                arenaFieldsPrev.u_[i][Fidx] = arenaFieldsCurr.u_[i][Fidx];
            }

            for (int i = 0; i < 10; i++) {
                arenaFieldsPrev.Wmunu_[i][Fidx] =
                    (arenaFieldsCurr.Wmunu_[i][Fidx]);
            }
            arenaFieldsPrev.piBulk_[Fidx] = arenaFieldsCurr.piBulk_[Fidx];
            arenaFieldsPrev.piBulkChem_[Fidx] =
                arenaFieldsCurr.piBulkChem_[Fidx];
        }
    }
}

void Init::initial3D_IPGlasma_XY_with_pi(
    Fields &arenaFieldsPrev, Fields &arenaFieldsCurr) {
    // Initial_profile == 95 for 3D profiles: e, u^\mu, pi^\mu\nu and read a
    // bulk_PI
    double tau0 = DATA.tau0;
    ifstream profile(DATA.initName.c_str());

    std::string dummy;
    // read the information line
    std::getline(profile, dummy);

    const int nx = arenaFieldsCurr.nX();
    const int ny = arenaFieldsCurr.nY();
    const int neta = arenaFieldsCurr.nEta();
    std::vector<double> temp_profile_ed(nx * ny * neta, 0.0);
    std::vector<double> temp_profile_utau(nx * ny * neta, 0.0);
    std::vector<double> temp_profile_ux(nx * ny * neta, 0.0);
    std::vector<double> temp_profile_uy(nx * ny * neta, 0.0);
    std::vector<double> temp_profile_ueta(nx * ny * neta, 0.0);
    std::vector<double> temp_profile_pitautau(nx * ny * neta, 0.0);
    std::vector<double> temp_profile_pitaux(nx * ny * neta, 0.0);
    std::vector<double> temp_profile_pitauy(nx * ny * neta, 0.0);
    std::vector<double> temp_profile_pitaueta(nx * ny * neta, 0.0);
    std::vector<double> temp_profile_pixx(nx * ny * neta, 0.0);
    std::vector<double> temp_profile_pixy(nx * ny * neta, 0.0);
    std::vector<double> temp_profile_pixeta(nx * ny * neta, 0.0);
    std::vector<double> temp_profile_piyy(nx * ny * neta, 0.0);
    std::vector<double> temp_profile_piyeta(nx * ny * neta, 0.0);
    std::vector<double> temp_profile_pietaeta(nx * ny * neta, 0.0);
    std::vector<double> temp_profile_PI_bulk(nx * ny * neta, 0.0);

    // read the one slice
    double density, dummy1, dummy2, dummy3;
    double ux, uy, utau, ueta;
    double pitautau, pitaux, pitauy, pitaueta;
    double pixx, pixy, pixeta, piyy, piyeta, pietaeta;
    double PI_bulk;
    for (int ieta = 0; ieta < neta; ieta++) {
        for (int ix = 0; ix < nx; ix++) {
            for (int iy = 0; iy < ny; iy++) {
                int idx = iy + ix * ny + ieta * ny * nx;
                std::getline(profile, dummy);
                std::stringstream ss(dummy);
                ss >> dummy1 >> dummy2 >> dummy3 >> density >> utau >> ux >> uy
                    >> ueta >> pitautau >> pitaux >> pitauy >> pitaueta >> pixx
                    >> pixy >> pixeta >> piyy >> piyeta >> pietaeta >> PI_bulk;
                ueta = ueta * tau0;
                temp_profile_ed[idx] =
                    density * DATA.sFactor / hbarc;  // 1/fm^4
                temp_profile_ux[idx] = ux;
                temp_profile_uy[idx] = uy;
                temp_profile_ueta[idx] = ueta;
                temp_profile_utau[idx] =
                    sqrt(1. + ux * ux + uy * uy + ueta * ueta);
                // no hbarc factor for the viscous components
                // they are already in 1/fm^4 from the IP-Glasma output
                double visFactor = DATA.sFactor * DATA.preEqVisFactor;
                if (DATA.FlagResumTransportCoeff) {
                    visFactor = DATA.sFactor;
                }
                temp_profile_pixx[idx] = pixx * visFactor;
                temp_profile_pixy[idx] = pixy * visFactor;
                temp_profile_pixeta[idx] = pixeta * tau0 * visFactor;
                temp_profile_piyy[idx] = piyy * visFactor;
                temp_profile_piyeta[idx] = piyeta * tau0 * visFactor;
                temp_profile_PI_bulk[idx] =
                    PI_bulk * visFactor / hbarc;  // 1/fm^4

                utau = temp_profile_utau[idx];
                temp_profile_pietaeta[idx] =
                    ((2.
                          * (ux * uy * temp_profile_pixy[idx]
                             + ux * ueta * temp_profile_pixeta[idx]
                             + uy * ueta * temp_profile_piyeta[idx])
                      - (utau * utau - ux * ux) * temp_profile_pixx[idx]
                      - (utau * utau - uy * uy) * temp_profile_piyy[idx])
                     / std::max(utau * utau - ueta * ueta, 0.5));
                // utau^2 - ueta^2 = 1 + ux^2 + uy^2 >= 1; the floor 0.5 only
                // catches a cancellation to ~0 (utau ~ 1/sqrt(eps))
                temp_profile_pitaux[idx] =
                    (1. / utau
                     * (temp_profile_pixx[idx] * ux
                        + temp_profile_pixy[idx] * uy
                        + temp_profile_pixeta[idx] * ueta));
                temp_profile_pitauy[idx] =
                    (1. / utau
                     * (temp_profile_pixy[idx] * ux
                        + temp_profile_piyy[idx] * uy
                        + temp_profile_piyeta[idx] * ueta));
                temp_profile_pitaueta[idx] =
                    (1. / utau
                     * (temp_profile_pixeta[idx] * ux
                        + temp_profile_piyeta[idx] * uy
                        + temp_profile_pietaeta[idx] * ueta));
                temp_profile_pitautau[idx] =
                    (1. / utau
                     * (temp_profile_pitaux[idx] * ux
                        + temp_profile_pitauy[idx] * uy
                        + temp_profile_pitaueta[idx] * ueta));
            }
        }
    }
    profile.close();

    for (int ieta = 0; ieta < neta; ieta++) {
        for (int ix = 0; ix < nx; ix++) {
            for (int iy = 0; iy < ny; iy++) {
                int idx = iy + ix * ny + ieta * ny * nx;
                const double rhob = 0.0;
                double epsilon =
                    std::max(Util::small_eps, temp_profile_ed[idx]);

                int Fidx = arenaFieldsCurr.getFieldIdx(ix, iy, ieta);
                arenaFieldsCurr.e_[Fidx] = epsilon;
                arenaFieldsCurr.rhob_[Fidx] = rhob;
                arenaFieldsPrev.e_[Fidx] = epsilon;
                arenaFieldsPrev.rhob_[Fidx] = rhob;

                arenaFieldsCurr.u_[0][Fidx] = temp_profile_utau[idx];
                arenaFieldsCurr.u_[1][Fidx] = temp_profile_ux[idx];
                arenaFieldsCurr.u_[2][Fidx] = temp_profile_uy[idx];
                arenaFieldsCurr.u_[3][Fidx] = temp_profile_ueta[idx];

                arenaFieldsCurr.Wmunu_[0][Fidx] = temp_profile_pitautau[idx];
                arenaFieldsCurr.Wmunu_[1][Fidx] = temp_profile_pitaux[idx];
                arenaFieldsCurr.Wmunu_[2][Fidx] = temp_profile_pitauy[idx];
                arenaFieldsCurr.Wmunu_[3][Fidx] = temp_profile_pitaueta[idx];
                arenaFieldsCurr.Wmunu_[4][Fidx] = temp_profile_pixx[idx];
                arenaFieldsCurr.Wmunu_[5][Fidx] = temp_profile_pixy[idx];
                arenaFieldsCurr.Wmunu_[6][Fidx] = temp_profile_pixeta[idx];
                arenaFieldsCurr.Wmunu_[7][Fidx] = temp_profile_piyy[idx];
                arenaFieldsCurr.Wmunu_[8][Fidx] = temp_profile_piyeta[idx];
                arenaFieldsCurr.Wmunu_[9][Fidx] = temp_profile_pietaeta[idx];

                arenaFieldsCurr.piBulk_[Fidx] =
                    temp_profile_PI_bulk[idx];  // 1/fm^4

                if (DATA.FlagResumTransportCoeff) {
                    auto grid_c = arenaFieldsCurr.getCell(Fidx);
                    regulationResummedTransCoeff(grid_c);
                    for (int idx_1d = 0; idx_1d < 10; idx_1d++) {
                        arenaFieldsCurr.Wmunu_[idx_1d][Fidx] =
                            grid_c.Wmunu[idx_1d];
                        arenaFieldsCurr.piBulk_[Fidx] = grid_c.pi_b;
                    }
                }

                for (int i = 0; i < 4; i++) {
                    arenaFieldsPrev.u_[i][Fidx] = arenaFieldsCurr.u_[i][Fidx];
                }

                for (int i = 0; i < 10; i++) {
                    arenaFieldsPrev.Wmunu_[i][Fidx] =
                        (arenaFieldsCurr.Wmunu_[i][Fidx]);
                }
                arenaFieldsPrev.piBulk_[Fidx] = arenaFieldsCurr.piBulk_[Fidx];
            }
        }
    }
}

void Init::regulationResummedTransCoeff(Cell_small &grid_pt) {
    double e_local = grid_pt.epsilon;
    double rhob = grid_pt.rhob;
    double p_local = eos.get_pressure(e_local, rhob);

    double pi_00 = grid_pt.Wmunu[0];
    double pi_01 = grid_pt.Wmunu[1];
    double pi_02 = grid_pt.Wmunu[2];
    double pi_03 = grid_pt.Wmunu[3];
    double pi_11 = grid_pt.Wmunu[4];
    double pi_12 = grid_pt.Wmunu[5];
    double pi_13 = grid_pt.Wmunu[6];
    double pi_22 = grid_pt.Wmunu[7];
    double pi_23 = grid_pt.Wmunu[8];
    double pi_33 = grid_pt.Wmunu[9];

    double pisize =
        (pi_00 * pi_00 + pi_11 * pi_11 + pi_22 * pi_22 + pi_33 * pi_33
         - 2. * (pi_01 * pi_01 + pi_02 * pi_02 + pi_03 * pi_03)
         + 2. * (pi_12 * pi_12 + pi_13 * pi_13 + pi_23 * pi_23));
    double pi_local = grid_pt.pi_b;

    // e + P >= 0; the max keeps the guard positive for any input
    double Rshear = sqrt(pisize) / (std::max(e_local + p_local, 0.) + 1e-16);
    double Rbulk =
        std::abs(pi_local) / (std::max(e_local + p_local, 0.) + 1e-16);
    double r_combined = 1.5 * (Rshear + Rbulk) + 1e-16;
    double renorm = std::min(1., DATA.preEqVisFactor / r_combined);
    for (int mu = 0; mu < 10; mu++) {
        grid_pt.Wmunu[mu] = renorm * grid_pt.Wmunu[mu];
    }
    grid_pt.pi_b = renorm * grid_pt.pi_b;
}

void Init::initial_MCGlb_with_rhob(
    Fields &arenaFieldsPrev, Fields &arenaFieldsCurr) {
    // first load in the transverse profile
    ifstream profile_TA(DATA.initName_TA.c_str());
    ifstream profile_TB(DATA.initName_TB.c_str());
    if (!profile_TA.is_open() || !profile_TB.is_open()) {
        music_message << "Init::initial_MCGlb_with_rhob: can not open "
                      << (profile_TA.is_open() ? DATA.initName_TB
                                               : DATA.initName_TA);
        music_message.flush("error");
        exit(1);
    }

    const int nx = arenaFieldsCurr.nX() - 2 * DATA.reRunPaddingCells();
    const int ny = arenaFieldsCurr.nY() - 2 * DATA.reRunPaddingCells();
    const int neta = arenaFieldsCurr.nEta();

    // the padding cells added on a re-run get the same floor as the
    // rest of the grid instead of e = 0 exactly (which gives T = 0)
    arenaFieldsCurr.e_.fill(Util::small_eps);
    arenaFieldsCurr.rhob_.fill(0.);

    std::vector<double> temp_profile_TA(nx * ny);
    std::vector<double> temp_profile_TB(nx * ny);

    double N_B = 0.0;
    for (int i = 0; i < nx; i++) {
        for (int j = 0; j < ny; j++) {
            int idx = i * ny + j;
            profile_TA >> temp_profile_TA[idx];
            profile_TB >> temp_profile_TB[idx];
            N_B += temp_profile_TA[idx] + temp_profile_TB[idx];
        }
    }
    if (!profile_TA || !profile_TB) {
        music_message << "Init::initial_MCGlb_with_rhob: TA/TB files have "
                      << "fewer than nx*ny = " << nx * ny << " values";
        music_message.flush("error");
        exit(1);
    }
    profile_TA.close();
    profile_TB.close();
    N_B *= DATA.delta_x * DATA.delta_y;
    double total_energy = DATA.ecm / 2. * N_B;
    music_message << "sqrt{s} = " << DATA.ecm << " GeV, "
                  << "beam rapidity = " << DATA.beam_rapidity << ", "
                  << "total energy = " << total_energy << " GeV, "
                  << "N_B = " << N_B;
    music_message.flush("info");

    double T_tau_t = 0.0;
#pragma omp parallel for reduction(+ : T_tau_t)
    for (int ieta = 0; ieta < neta; ieta++) {
        double eta = DATA.etaAt(ieta);
        if (DATA.boost_invariant) {
            eta = 0.0;
        }
        double eta_rhob_left = eta_rhob_left_factor(eta);
        double eta_rhob_right = eta_rhob_right_factor(eta);

        for (int ix = 0; ix < nx; ix++) {
            for (int iy = 0; iy < ny; iy++) {
                int idx = ix * ny + iy;
                double rhob = 0.0;
                double epsilon = 0.0;
                if (DATA.turn_on_rhob) {
                    rhob =
                        (temp_profile_TA[idx] * eta_rhob_right
                         + temp_profile_TB[idx] * eta_rhob_left);
                } else {
                    rhob = 0.0;
                }

                if (DATA.Initial_profile == 11) {
                    const double eta_0 = DATA.eta_flat / 2.;
                    const double sigma_eta = DATA.eta_fall_off;
                    const double E_norm =
                        energy_eta_profile_normalisation(0.0, eta_0, sigma_eta);
                    const double Pz_norm =
                        Pz_eta_profile_normalisation(eta_0, sigma_eta);
                    const double norm_even =
                        (1. / (DATA.tau0 * E_norm) * Util::m_N
                         * cosh(DATA.beam_rapidity));
                    const double norm_odd =
                        (DATA.beam_rapidity / (DATA.tau0 * Pz_norm) * Util::m_N
                         * sinh(DATA.beam_rapidity));
                    double eta_envelop =
                        eta_profile_plateau(eta, eta_0, sigma_eta);
                    epsilon =
                        ((((temp_profile_TA[idx] + temp_profile_TB[idx])
                               * norm_even
                           + (temp_profile_TA[idx] - temp_profile_TB[idx])
                                 * norm_odd * eta / DATA.beam_rapidity)
                          * eta_envelop)
                         / Util::hbarc);
                } else if (DATA.Initial_profile == 111) {
                    double y_CM = atanh(
                        (temp_profile_TA[idx] - temp_profile_TB[idx])
                        / (temp_profile_TA[idx] + temp_profile_TB[idx]
                           + Util::small_eps)
                        * tanh(DATA.beam_rapidity));
                    // local energy density [1/fm]
                    double E_lrf =
                        ((temp_profile_TA[idx] + temp_profile_TB[idx])
                         * Util::m_N * cosh(DATA.beam_rapidity) / Util::hbarc);
                    double eta0 = std::min(
                        DATA.eta_flat / 2.0,
                        std::abs(DATA.beam_rapidity - y_CM));
                    double eta_envelop = eta_profile_plateau(
                        eta - y_CM, eta0, DATA.eta_fall_off);
                    double E_norm =
                        (DATA.tau0
                         * energy_eta_profile_normalisation(
                             y_CM, eta0, DATA.eta_fall_off));
                    epsilon = E_lrf * eta_envelop / E_norm;
                }
                epsilon = std::max(Util::small_eps, epsilon);

                int idx_f = arenaFieldsCurr.getFieldIdx(
                    ix + DATA.reRunPaddingCells(),
                    iy + DATA.reRunPaddingCells(), ieta);
                arenaFieldsCurr.e_[idx_f] = epsilon;
                arenaFieldsCurr.rhob_[idx_f] = rhob;

                T_tau_t += epsilon * cosh(eta);
            }
        }
    }
    T_tau_t *=
        DATA.tau0 * DATA.delta_eta * DATA.delta_x * DATA.delta_y * Util::hbarc;
    double norm = total_energy / T_tau_t;
    music_message << "energy norm = " << norm;
    music_message.flush("info");

    arenaFieldsPrev.e_.copyFrom(arenaFieldsCurr.e_);
    arenaFieldsPrev.rhob_.copyFrom(arenaFieldsCurr.rhob_);
}

void Init::initial_with_zero_XY(
    int ieta, Fields &arenaFieldsPrev, Fields &arenaFieldsCurr) {
    const int nx = arenaFieldsCurr.nX();
    const int ny = arenaFieldsCurr.nY();
    for (int ix = 0; ix < nx; ix++) {
        for (int iy = 0; iy < ny; iy++) {
            double rhob = 0.0;
            double rhoq = 0.0;
            double rhos = 0.0;
            double epsilon = 1e-12;
            int idx = arenaFieldsCurr.getFieldIdx(ix, iy, ieta);
            arenaFieldsCurr.e_[idx] = epsilon;
            arenaFieldsCurr.rhob_[idx] = rhob;
            arenaFieldsPrev.e_[idx] = epsilon;
            arenaFieldsPrev.rhob_[idx] = rhob;

            arenaFieldsCurr.rhoq_[idx] = rhoq;
            arenaFieldsPrev.rhoq_[idx] = rhoq;

            arenaFieldsCurr.rhos_[idx] = rhos;
            arenaFieldsPrev.rhos_[idx] = rhos;
        }
    }
}

void Init::initial_QS_with_zero_XY(
    int ieta, Fields &arenaFieldsPrev, Fields &arenaFieldsCurr) {
    double rhoq = 0.0;
    double rhos = 0.0;
    const int nx = arenaFieldsCurr.nX();
    const int ny = arenaFieldsCurr.nY();
    for (int ix = 0; ix < nx; ix++) {
        for (int iy = 0; iy < ny; iy++) {
            int idx = arenaFieldsCurr.getFieldIdx(ix, iy, ieta);
            arenaFieldsCurr.rhoq_[idx] = rhoq;
            arenaFieldsPrev.rhoq_[idx] = rhoq;
            arenaFieldsCurr.rhos_[idx] = rhos;
            arenaFieldsPrev.rhos_[idx] = rhos;
        }
    }
}

void Init::initial_QS_with_rhob_ratios_XY(
    int ieta, Fields &arenaFieldsPrev, Fields &arenaFieldsCurr) {
    double ratio_rhoq_to_rhob = DATA.ratio_q;
    double ratio_rhos_to_rhob = DATA.ratio_s;
    double rhob_prev, rhob_curr;
    const int nx = arenaFieldsCurr.nX();
    const int ny = arenaFieldsCurr.nY();
    for (int ix = 0; ix < nx; ix++) {
        for (int iy = 0; iy < ny; iy++) {
            int idx = arenaFieldsCurr.getFieldIdx(ix, iy, ieta);
            rhob_curr = arenaFieldsCurr.rhob_[idx];
            arenaFieldsCurr.rhoq_[idx] = ratio_rhoq_to_rhob * rhob_curr;
            arenaFieldsCurr.rhos_[idx] = ratio_rhos_to_rhob * rhob_curr;

            rhob_prev = arenaFieldsPrev.rhob_[idx];
            arenaFieldsPrev.rhoq_[idx] = ratio_rhoq_to_rhob * rhob_prev;
            arenaFieldsPrev.rhos_[idx] = ratio_rhos_to_rhob * rhob_prev;
        }
    }
}

void Init::initial_UMN_with_rhob(
    Fields &arenaFieldsPrev, Fields &arenaFieldsCurr) {
    // first load in the transverse profile
    ifstream profile(DATA.initName.c_str());

    if (!profile) {
        music_message << "Can not open file: " << DATA.initName;
        music_message.flush("error");
        exit(1);
    }
    std::string dummy_s;
    std::getline(profile, dummy_s);

    const int nx = arenaFieldsCurr.nX();
    const int ny = arenaFieldsCurr.nY();
    const int neta = arenaFieldsCurr.nEta();

    double dummy;
    double ed_local, rhob_local;
    for (int ieta = 0; ieta < neta; ieta++) {
        for (int ix = 0; ix < nx; ix++) {
            for (int iy = 0; iy < ny; iy++) {
                profile >> dummy >> dummy >> dummy >> rhob_local >> ed_local;
                double rhob = rhob_local;
                double epsilon = ed_local * DATA.sFactor / hbarc;  // 1/fm^4

                epsilon = std::max(Util::small_eps, epsilon);

                int idx = arenaFieldsCurr.getFieldIdx(ix, iy, ieta);
                arenaFieldsCurr.e_[idx] = epsilon;
                arenaFieldsCurr.rhob_[idx] = rhob;
            }
        }
    }
    arenaFieldsPrev.e_.copyFrom(arenaFieldsCurr.e_);
    arenaFieldsPrev.rhob_.copyFrom(arenaFieldsCurr.rhob_);

    profile.close();
}

void Init::initial_AMPT_XY(
    int ieta, Fields &arenaFieldsPrev, Fields &arenaFieldsCurr) {
    double u[4] = {1.0, 0.0, 0.0, 0.0};
    EnergyFlowVec j_mu = {0.0, 0.0, 0.0, 0.0};

    double eta = DATA.etaAt(ieta);
    double tau0 = DATA.tau0;
    const int nx = arenaFieldsCurr.nX();
    const int ny = arenaFieldsCurr.nY();
    for (int ix = 0; ix < nx; ix++) {
        double x_local = DATA.xAt(ix);
        for (int iy = 0; iy < ny; iy++) {
            double y_local = DATA.yAt(iy);
            double rhob = 0.0;
            double epsilon = 0.0;
            if (DATA.turn_on_rhob) {
                rhob = hydro_source_terms_ptr.lock()
                           ->get_hydro_rhob_source_before_tau(
                               tau0, x_local, y_local, eta);
            } else {
                rhob = 0.0;
            }

            hydro_source_terms_ptr.lock()->get_hydro_energy_source_before_tau(
                tau0, x_local, y_local, eta, j_mu);

            epsilon = j_mu[0];  // 1/fm^4

            epsilon = std::max(Util::small_eps, epsilon);

            int idx = arenaFieldsCurr.getFieldIdx(ix, iy, ieta);
            arenaFieldsCurr.e_[idx] = epsilon;
            arenaFieldsCurr.rhob_[idx] = rhob;
            arenaFieldsPrev.e_[idx] = epsilon;
            arenaFieldsPrev.rhob_[idx] = rhob;
            for (int jj = 0; jj < 4; jj++) {
                arenaFieldsCurr.u_[jj][idx] = u[jj];
                arenaFieldsPrev.u_[jj][idx] = u[jj];
            }
        }
    }
}

void Init::get_jetscape_preequilibrium_vectors(
    vector<double> e_in, vector<double> P_in, vector<double> u_tau_in,
    vector<double> u_x_in, vector<double> u_y_in, vector<double> u_eta_in,
    vector<double> pi_00_in, vector<double> pi_01_in, vector<double> pi_02_in,
    vector<double> pi_03_in, vector<double> pi_11_in, vector<double> pi_12_in,
    vector<double> pi_13_in, vector<double> pi_22_in, vector<double> pi_23_in,
    vector<double> pi_33_in, vector<double> Bulk_pi_in) {
    jetscape_initial_energy_density = e_in;
    jetscape_initial_pressure = P_in;
    jetscape_initial_u_tau = u_tau_in;
    jetscape_initial_u_x = u_x_in;
    jetscape_initial_u_y = u_y_in;
    jetscape_initial_u_eta = u_eta_in;
    jetscape_initial_pi_00 = pi_00_in;
    jetscape_initial_pi_01 = pi_01_in;
    jetscape_initial_pi_02 = pi_02_in;
    jetscape_initial_pi_03 = pi_03_in;
    jetscape_initial_pi_11 = pi_11_in;
    jetscape_initial_pi_12 = pi_12_in;
    jetscape_initial_pi_13 = pi_13_in;
    jetscape_initial_pi_22 = pi_22_in;
    jetscape_initial_pi_23 = pi_23_in;
    jetscape_initial_pi_33 = pi_33_in;
    jetscape_initial_bulk_pi = Bulk_pi_in;
}

void Init::initial_with_jetscape(
    int ieta, Fields &arenaFieldsPrev, Fields &arenaFieldsCurr) {
    const int nx = arenaFieldsCurr.nX();
    const int ny = arenaFieldsCurr.nY();
    const int neta = arenaFieldsCurr.nEta();

    for (int ix = 0; ix < nx; ix++) {
        for (int iy = 0; iy < ny; iy++) {
            const double rhob = 0.0;
            double epsilon = 0.0;
            const int idx = (ny * neta) * ix + neta * iy + ieta;
            epsilon =
                (jetscape_initial_energy_density[idx] * DATA.sFactor
                 / hbarc);  // 1/fm^4
            epsilon = std::max(Util::small_eps, epsilon);

            double pressure = eos.get_pressure(epsilon, rhob);

            int Fidx = arenaFieldsCurr.getFieldIdx(ix, iy, ieta);
            arenaFieldsCurr.e_[Fidx] = epsilon;
            arenaFieldsCurr.rhob_[Fidx] = rhob;
            arenaFieldsCurr.u_[0][Fidx] = jetscape_initial_u_tau[idx];
            arenaFieldsCurr.u_[1][Fidx] = jetscape_initial_u_x[idx];
            arenaFieldsCurr.u_[2][Fidx] = jetscape_initial_u_y[idx];
            arenaFieldsCurr.u_[3][Fidx] =
                DATA.tau0 * jetscape_initial_u_eta[idx];
            arenaFieldsCurr.piBulk_[Fidx] =
                (DATA.sFactor / hbarc
                     * (jetscape_initial_pressure[idx]
                        + jetscape_initial_bulk_pi[idx])
                 - pressure);

            arenaFieldsCurr.Wmunu_[0][Fidx] =
                DATA.sFactor * jetscape_initial_pi_00[idx] / hbarc;
            arenaFieldsCurr.Wmunu_[1][Fidx] =
                DATA.sFactor * jetscape_initial_pi_01[idx] / hbarc;
            arenaFieldsCurr.Wmunu_[2][Fidx] =
                DATA.sFactor * jetscape_initial_pi_02[idx] / hbarc;
            arenaFieldsCurr.Wmunu_[3][Fidx] =
                DATA.sFactor * jetscape_initial_pi_03[idx] / hbarc * DATA.tau0;
            arenaFieldsCurr.Wmunu_[4][Fidx] =
                DATA.sFactor * jetscape_initial_pi_11[idx] / hbarc;
            arenaFieldsCurr.Wmunu_[5][Fidx] =
                DATA.sFactor * jetscape_initial_pi_12[idx] / hbarc;
            arenaFieldsCurr.Wmunu_[6][Fidx] =
                DATA.sFactor * jetscape_initial_pi_13[idx] / hbarc * DATA.tau0;
            arenaFieldsCurr.Wmunu_[7][Fidx] =
                DATA.sFactor * jetscape_initial_pi_22[idx] / hbarc;
            arenaFieldsCurr.Wmunu_[8][Fidx] =
                DATA.sFactor * jetscape_initial_pi_23[idx] / hbarc * DATA.tau0;
            arenaFieldsCurr.Wmunu_[9][Fidx] = DATA.sFactor
                                              * jetscape_initial_pi_33[idx]
                                              / hbarc * DATA.tau0 * DATA.tau0;

            arenaFieldsPrev.e_[Fidx] = arenaFieldsCurr.e_[Fidx];
            arenaFieldsPrev.rhob_[Fidx] = arenaFieldsCurr.rhob_[Fidx];
            for (int i = 0; i < 4; i++) {
                arenaFieldsPrev.u_[i][Fidx] = arenaFieldsCurr.u_[i][Fidx];
            }
            for (int i = 0; i < 10; i++) {
                arenaFieldsPrev.Wmunu_[i][Fidx] =
                    (arenaFieldsCurr.Wmunu_[i][Fidx]);
            }
            arenaFieldsPrev.piBulk_[Fidx] = arenaFieldsCurr.piBulk_[Fidx];
        }
    }
}

void Init::clean_up_jetscape_arrays() {
    // clean up
    jetscape_initial_energy_density.clear();
    jetscape_initial_pressure.clear();
    jetscape_initial_u_tau.clear();
    jetscape_initial_u_x.clear();
    jetscape_initial_u_y.clear();
    jetscape_initial_u_eta.clear();
    jetscape_initial_pi_00.clear();
    jetscape_initial_pi_01.clear();
    jetscape_initial_pi_02.clear();
    jetscape_initial_pi_03.clear();
    jetscape_initial_pi_11.clear();
    jetscape_initial_pi_12.clear();
    jetscape_initial_pi_13.clear();
    jetscape_initial_pi_22.clear();
    jetscape_initial_pi_23.clear();
    jetscape_initial_pi_33.clear();
    jetscape_initial_bulk_pi.clear();
}

double Init::eta_profile_plateau(
    const double eta, const double eta_0, const double sigma_eta) const {
    // this function return the eta envelope profile for energy density
    // Hirano's plateau + Gaussian fall-off
    double res;
    double exparg1 = (std::abs(eta) - eta_0) / sigma_eta;
    double exparg = exparg1 * exparg1 / 2.0;
    res = exp(-exparg * Util::theta(exparg1));
    return res;
}

double Init::energy_eta_profile_normalisation(
    const double y_CM, const double eta_0, const double sigma_eta) const {
    // this function returns the normalization of the eta envelope profile
    // for energy density
    //  \int deta eta_profile_plateau(eta - y_CM, eta_0, sigma_eta)*cosh(eta)
    double f1 =
        (exp(eta_0) * erfc(-sqrt(0.5) * sigma_eta)
         + exp(-eta_0) * erfc(sqrt(0.5) * sigma_eta));
    double f2 = sqrt(M_PI / 2.) * sigma_eta * exp(sigma_eta * sigma_eta / 2.);
    double f3 = sinh(eta_0 + y_CM) - sinh(-eta_0 + y_CM);
    double norm = cosh(y_CM) * f2 * f1 + f3;
    return (norm);
}

double Init::Pz_eta_profile_normalisation(
    const double eta_0, const double sigma_eta) const {
    // this function returns the normalization of the eta envelope profile
    // for longitudinal momentum
    //  \int deta eta_profile_plateau(eta, eta_0, sigma_eta)*eta*sinh(eta)
    const double sigma_sq = sigma_eta * sigma_eta;
    double f1 =
        (exp(eta_0) * (eta_0 + sigma_sq) * erfc(-sqrt(0.5) * sigma_eta)
         - exp(-eta_0) * (eta_0 - sigma_sq) * erfc(sqrt(0.5) * sigma_eta));
    double f2 = sqrt(M_PI / 2.) * sigma_eta * exp(sigma_sq / 2.) / 2.;
    double f3 = sigma_sq * sinh(eta_0);
    double f4 = 2. * eta_0 * cosh(eta_0) - 2. * sinh(eta_0);
    double norm = 2. * (f2 * f1 + f3) + f4;
    return (norm);
}

double Init::eta_profile_left_factor(const double eta) const {
    // this function return the eta envelope for projectile
    double res =
        eta_profile_plateau(eta, DATA.eta_flat / 2.0, DATA.eta_fall_off);
    if (std::abs(eta) < DATA.beam_rapidity) {
        res = (1. - eta / DATA.beam_rapidity) * res;
    } else {
        res = 0.0;
    }
    return (res);
}

double Init::eta_profile_right_factor(const double eta) const {
    // this function return the eta envelope for target
    double res =
        eta_profile_plateau(eta, DATA.eta_flat / 2.0, DATA.eta_fall_off);
    if (std::abs(eta) < DATA.beam_rapidity) {
        res = (1. + eta / DATA.beam_rapidity) * res;
    } else {
        res = 0.0;
    }
    return (res);
}

double Init::eta_rhob_profile_normalisation(const double eta) const {
    // this function return the eta envelope profile for net baryon density
    double res = 0.0;
    int profile_flag = DATA.initial_eta_rhob_profile;
    double eta_0 = DATA.eta_rhob_0;
    double tau0 = DATA.tau0;
    if (profile_flag == 1) {
        const double eta_width = DATA.eta_rhob_width;
        const double norm = 1. / (2. * sqrt(2 * M_PI) * eta_width * tau0);
        const double exparg1 = (eta - eta_0) / eta_width;
        const double exparg2 = (eta + eta_0) / eta_width;
        res = norm
              * (exp(-exparg1 * exparg1 / 2.0) + exp(-exparg2 * exparg2 / 2.0));
    } else if (profile_flag == 2) {
        double eta_abs = fabs(eta);
        double delta_eta_1 = DATA.eta_rhob_width_1;
        double delta_eta_2 = DATA.eta_rhob_width_2;
        double A = DATA.eta_rhob_plateau_height;
        double exparg1 = (eta_abs - eta_0) / delta_eta_1;
        double exparg2 = (eta_abs - eta_0) / delta_eta_2;
        double theta;
        double norm =
            1.
            / (tau0
               * (sqrt(2. * M_PI) * delta_eta_1
                  + (1. - A) * sqrt(2. * M_PI) * delta_eta_2 + 2. * A * eta_0));
        if (eta_abs > eta_0)
            theta = 1.0;
        else
            theta = 0.0;
        res =
            norm
            * (theta * exp(-exparg1 * exparg1 / 2.)
               + (1. - theta) * (A + (1. - A) * exp(-exparg2 * exparg2 / 2.)));
    }
    return res;
}

double Init::eta_rhob_left_factor(const double eta) const {
    double eta_0 = -std::abs(DATA.eta_rhob_0);
    double tau0 = DATA.tau0;
    double delta_eta_1 = DATA.eta_rhob_width_1;
    double delta_eta_2 = DATA.eta_rhob_width_2;
    double norm = 2. / (sqrt(M_PI) * tau0 * (delta_eta_1 + delta_eta_2));
    double exp_arg = 0.0;
    if (eta < eta_0) {
        exp_arg = (eta - eta_0) / delta_eta_1;
    } else {
        exp_arg = (eta - eta_0) / delta_eta_2;
    }
    double res = norm * exp(-exp_arg * exp_arg);
    return (res);
}

double Init::eta_rhob_right_factor(const double eta) const {
    double eta_0 = std::abs(DATA.eta_rhob_0);
    double tau0 = DATA.tau0;
    double delta_eta_1 = DATA.eta_rhob_width_1;
    double delta_eta_2 = DATA.eta_rhob_width_2;
    double norm = 2. / (sqrt(M_PI) * tau0 * (delta_eta_1 + delta_eta_2));
    double exp_arg = 0.0;
    if (eta < eta_0) {
        exp_arg = (eta - eta_0) / delta_eta_2;
    } else {
        exp_arg = (eta - eta_0) / delta_eta_1;
    }
    double res = norm * exp(-exp_arg * exp_arg);
    return (res);
}

void Init::output_initial_density_profiles(Fields &arena) {
    // this function outputs the 3d initial energy density profile
    // and net baryon density profile (if turn_on_rhob == 1)
    // for checking purpose
    music_message.info("output initial density profiles into a file... ");
    std::ofstream of("check_initial_density_profiles.dat");
    of << "# x(fm)  y(fm)  eta  ed(GeV/fm^3)";
    if (DATA.turn_on_rhob) {
        of << "  rhob(1/fm^3)";
    }
    if (DATA.turn_on_QS) {
        of << " rhoq(1/fm^3)";
        of << " rhos(1/fm^3)";
    }
    of << std::endl;
    for (int ieta = 0; ieta < arena.nEta(); ieta++) {
        double eta_local = DATA.etaAt(ieta);
        for (int ix = 0; ix < arena.nX(); ix++) {
            double x_local = DATA.xAt(ix);
            for (int iy = 0; iy < arena.nY(); iy++) {
                double y_local = DATA.yAt(iy);
                int fieldIdx = arena.getFieldIdx(ix, iy, ieta);
                of << std::scientific << std::setw(18) << std::setprecision(8)
                   << x_local << "   " << y_local << "   " << eta_local << "   "
                   << arena.e_[fieldIdx] * hbarc;
                if (DATA.turn_on_rhob) {
                    of << "   " << arena.rhob_[fieldIdx];
                }
                if (DATA.turn_on_QS) {
                    of << "   " << arena.rhoq_[fieldIdx];
                    of << "   " << arena.rhos_[fieldIdx];
                }
                of << std::endl;
            }
        }
    }
    music_message.info("done!");
}
