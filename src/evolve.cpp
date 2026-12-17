// Copyright 2012 Bjoern Schenke, Sangyong Jeon, and Charles Gale

#ifdef _OPENMP
#include <omp.h>
#endif

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <memory>
#include <sstream>
#include <string>

#include "cornelius.h"
#include "emoji.h"
#include "evolve.h"
#include "u_derivative.h"
#include "util.h"

#ifdef MUSIC_WITH_PHOTON_EMISSION
#include "em_emission.h"
#endif

#ifndef _OPENMP
#define omp_get_thread_num() 0
#define omp_get_max_threads() 1
#endif

using Util::hbarc;

namespace {
//! the Cornelius search's test whether the surface e = epsFO crosses the
//! cube with the corners Idx000 ... Idx011 (x, y, eta offsets) between
//! the slices arena_freezeout and arena_current: unless every corner of
//! arena_current and the opposite corner of arena_freezeout are on the
//! same side (from Bjoern)
inline bool freezeoutCubeCrosses(
    const Fields &arena_current, const Fields &arena_freezeout, int Idx000,
    int Idx100, int Idx110, int Idx010, int Idx001, int Idx101, int Idx111,
    int Idx011, double epsFO) {
    const auto sameSide = [&](int iCurr, int iFreeze) {
        return (
            (arena_current.e_[iCurr] - epsFO)
                * (arena_freezeout.e_[iFreeze] - epsFO)
            > 0.);
    };
    return (
        !(sameSide(Idx111, Idx000) && sameSide(Idx100, Idx011)
          && sameSide(Idx010, Idx101) && sameSide(Idx001, Idx110)
          && sameSide(Idx110, Idx001) && sameSide(Idx101, Idx010)
          && sameSide(Idx011, Idx100) && sameSide(Idx000, Idx111)));
}
}  // namespace

Evolve::Evolve(
    const EOS &eosIn, InitData &DATA_in,
    std::shared_ptr<HydroSourceBase> hydro_source_ptr_in)
    : eos(eosIn),
      DATA(DATA_in),
      grid_info(DATA_in, eosIn),
      advance(eosIn, DATA_in, hydro_source_ptr_in) {
    rk_order = DATA_in.rk_order;
    if (DATA.freezeOutMethod == 4) {
        initialize_freezeout_surface_info();
    }
    hydro_source_terms_ptr = hydro_source_ptr_in;
    if (DATA.gpu_backend != 0) {
        const Reconst &rec = advance.getReconst();
        deviceHydro_.reset(new DeviceHydro(
            DATA, eos, rec.get_abs_err(), rec.get_rel_err(), rec.get_max_iter(),
            rec.get_v_critical(),
            (advance.hasHydroSource() ? hydro_source_terms_ptr : nullptr)));
    }
}

// master control function for hydrodynamic evolution
int Evolve::EvolveIt(
    Fields &arenaFieldsPrev, Fields &arenaFieldsCurr, Fields &arenaFieldsNext,
    HydroinfoMUSIC *hydro_info_ptr, EMEmission *emission) {
    // first pass some control parameters
    const bool freezeout_flag = DATA.doFreezeOut;
    const bool freezeout_lowtemp_flag = DATA.doFreezeOut_lowtemp;

    if (DATA.store_hydro_info_in_memory) {
        hydro_info_ptr->set_grid_infomatioin(DATA);
    }

    FO_nBvsEta_.resize(arenaFieldsCurr.nEta(), 0);
    FO_nQvsEta_.resize(arenaFieldsCurr.nEta(), 0);
    FO_nSvsEta_.resize(arenaFieldsCurr.nEta(), 0);

    // main loop starts ...
    int itmax = DATA.nt;
    double tau0 = DATA.tau0;
    double tauMax = DATA.tau0 + (DATA.nt + 0.5) * DATA.delta_tau;

    int iFreezeStart = 0;
    double source_tau_max = 0.0;
    if (hydro_source_terms_ptr) {
        source_tau_max = hydro_source_terms_ptr->get_source_tau_max();
        if (freezeout_lowtemp_flag) {
            double freezeOutTauStart =
                (hydro_source_terms_ptr->get_source_tauStart_max());
            freezeOutTauStart =
                std::min(DATA.freezeOutTauStartMax, freezeOutTauStart);
            iFreezeStart =
                (static_cast<int>((freezeOutTauStart - tau0) / DATA.delta_tau)
                 + 2);
        }
    }

    // beastMode >= 2 changes delta_tau during the evolution, so the
    // freeze-out start is tracked in tau, not in time-step index
    const double tauFreezeStart = tau0 + iFreezeStart * DATA.delta_tau;
    music_message << "Freeze-out surface starts at " << tauFreezeStart
                  << " fm/c.";
    music_message.flush("info");
    bool freezeStarted = false;
    int itFreezeStart = -1;     // time step at which freeze-out started
    double tauLastFreeze = 0.;  // tau of the stored freeze-out slice

    Fields *fpPrev = &arenaFieldsPrev;
    Fields *fpCurr = &arenaFieldsCurr;
    Fields *fpNext = &arenaFieldsNext;

    // the device keeps the state between the steps; the host Fields are
    // filled only where they are read (DeviceHydro::syncHost, ...)
    const bool onDevice =
        (deviceHydro_ && deviceHydro_->active() && rk_order == 2);
    // the Cornelius finder reads the stored previous slice only for the
    // vorticity: otherwise it is not stored (on the device path fpPrev is
    // not even synced on the freeze-out steps)
    const bool storeFreezeoutPrev =
        (DATA.output_vorticity && !DATA.boost_invariant);
    // facTau = 1 with a fixed delta_tau (beastMode < 2) on the host: every
    // step after the start is a freeze-out check, so the slice of the last
    // check is fpPrev, which nothing changes after it was fpCurr. The checks
    // read it there instead of a copy, which saves one Fields of memory
    const bool freezeoutSliceIsPrev =
        (!onDevice && DATA.facTau == 1 && DATA.beastMode < 2
         && !storeFreezeoutPrev);
    // the slices that are not stored stay at one cell (never read)
    const auto storedSize = [&](bool stored, int n) {
        return (stored ? n : 1);
    };
    Fields freezeoutFieldPrev(
        storedSize(storeFreezeoutPrev, arenaFieldsCurr.nX()),
        storedSize(storeFreezeoutPrev, arenaFieldsCurr.nY()),
        storedSize(storeFreezeoutPrev, arenaFieldsCurr.nEta()));
    Fields freezeoutFieldCurr(
        storedSize(!freezeoutSliceIsPrev, arenaFieldsCurr.nX()),
        storedSize(!freezeoutSliceIsPrev, arenaFieldsCurr.nY()),
        storedSize(!freezeoutSliceIsPrev, arenaFieldsCurr.nEta()));

    int it = 0;
    double eps_max_cur = -1.;
    int it_source_max =
        static_cast<int>((source_tau_max - tau0) / DATA.delta_tau + 0.5) + 1;
    const double max_allowed_e_increase_factor = 5.;
    double tau = tau0;
    int NtauBlock = 192;
    // Scheduled coarsening is capped relative to the initial spacings.
    const double dtauInitial = DATA.delta_tau;
    const double dxInitial = DATA.delta_x;
    const double dyInitial = DATA.delta_y;
    // the ghost cells of all fields follow from their interiors. AdvanceIt
    // updates them for every slice it writes, and the others are copies
    // or older slices, so they only need an update after the initial state
    // and after the fields are remapped (beastMode)
    bool ghostsStale = true;
    // beastMode 0 reads the conservation rows every step: each step
    // computes those of its new slice on the device right after it
    if (onDevice) deviceHydro_->conservationAhead(DATA.beastMode == 0);
    // (not while the next step runs: only the returns to re-run hydro
    // leave the loop then, and nothing reads the Fields after them)
    const auto syncAll = [&]() {
        if (onDevice && !deviceHydro_->stepPending())
            deviceHydro_->syncHost(*fpCurr, *fpPrev);
    };
    std::vector<double> deviceRows;
    // the freeze-out checks of a device run (3+1D, without the vorticity,
    // which reads more than the corners of the cubes): the host receives
    // e of the checked slice and every field only at the corners of the
    // cubes the surface crosses, for it and for the previous checked slice,
    // which the device keeps. The checked slices take turns in foCurr (the
    // last one) and foNext (the one being checked): nothing is copied
    // between them. foCurrComplete: the host holds all of *foCurr (after a
    // full sync or a regrid), else only e and the cells of its own check
    const bool gatherFreezeout =
        (onDevice && freezeout_flag && !DATA.boost_invariant
         && !storeFreezeoutPrev && deviceHydro_->canKeepSlice());
    Fields freezeoutFieldNext(
        gatherFreezeout ? arenaFieldsCurr.nX() : 1,
        gatherFreezeout ? arenaFieldsCurr.nY() : 1,
        gatherFreezeout ? arenaFieldsCurr.nEta() : 1);
    Fields *foCurr = &freezeoutFieldCurr;
    Fields *foNext = &freezeoutFieldNext;
    bool foCurrComplete = true;
    std::vector<int> freezeoutCells;
    while (tau < tauMax) {
        const std::vector<Fields *> allFields = {
            fpPrev, fpCurr, fpNext, &freezeoutFieldPrev, foCurr};
        // the fields a regrid remaps; the others are only resized. fpNext:
        // the next step writes all of it before reading it (resizeFields
        // leaves a fluid at rest with W = Pi = 0, which the ideal update
        // keeps), and the device uploads only fpCurr and fpPrev.
        // freezeoutFieldPrev: never read (and kept at one cell) unless it
        // is stored. foCurr: not used when freezeoutSliceIsPrev (no regrid
        // then). foNext: the next check fills what it reads
        std::vector<Fields *> remapFields = {fpPrev, fpCurr};
        if (!freezeoutSliceIsPrev) remapFields.push_back(foCurr);
        if (storeFreezeoutPrev) remapFields.push_back(&freezeoutFieldPrev);
        std::vector<Fields *> resizeOnly = {fpNext};
        if (gatherFreezeout) resizeOnly.push_back(foNext);
        const auto regrid = [&](double padding, bool coarsen,
                                const TransverseSides &sides) {
            // the remap reads every field of the last checked slice: the
            // device has kept it
            if (freezeStarted && !foCurrComplete) {
                deviceHydro_->gatherKept(*foCurr, nullptr);
                foCurrComplete = true;
            }
#ifdef MUSIC_WITH_PHOTON_EMISSION
            if (emission) emission->flushFrame();
#endif
            regridTransverse(remapFields, padding, coarsen, sides);
            for (Fields *f : resizeOnly) {
                if (f->nX() != DATA.nx || f->nY() != DATA.ny)
                    f->resizeFields(DATA.nx, DATA.ny, f->nEta());
            }
        };
        // Strings are normalized on the initial grid and RK bins.
        // The IP-Glasma source is tabulated on that grid. Finish depositing
        // either source before changing the mesh or time step.
        const bool gridSourceActive =
            (DATA.Initial_profile == 13 || DATA.Initial_profile == 131
             || DATA.Initial_profile == 132 || DATA.Initial_profile == 17)
            && tau <= source_tau_max + DATA.delta_tau / 2.;
        // the dynamic coarsening is checked every coarsenCheckEvery steps,
        // the fixed schedule every NtauBlock steps
        const bool dynamicCoarsen =
            (DATA.beastMode == 3 && DATA.beastModeCoarsenTolerance > 0.);
        const int coarsenCheckEvery = 24;
        if (!gridSourceActive && DATA.beastMode > 1 && it > 0
            && (it % NtauBlock == 0
                || (dynamicCoarsen && it % coarsenCheckEvery == 0))) {
            const double maxFactor = DATA.beastModeMaxCoarsenFactor;
            const bool canDoubleDtau =
                (2. * DATA.delta_tau <= maxFactor * dtauInitial * (1. + 1e-9));
            const bool canCoarsen =
                (2. * DATA.delta_x <= maxFactor * dxInitial * (1. + 1e-9)
                 && 2. * DATA.delta_y <= maxFactor * dyInitial * (1. + 1e-9));
            const double minTransverseSpacing =
                std::min(DATA.delta_x, DATA.delta_y);
            bool doubleDtau = false;
            bool coarsenGrid = false;
            if (dynamicCoarsen) {
                if (canCoarsen) {
                    // the device reduces the indicator itself, so the
                    // host Fields need no full sync (unless they are
                    // current anyway)
                    const bool checkOnDevice =
                        (onDevice && !deviceHydro_->stepPending()
                         && !deviceHydro_->hostCurrent());
                    if (!checkOnDevice) syncAll();
                    const CoarseningError err =
                        coarseningError(*fpCurr, checkOnDevice);
                    coarsenGrid =
                        (err.nCells > 0
                         && err.eMean < DATA.beastModeCoarsenTolerance);
                    // the indicator of a check that keeps the grid, only
                    // above the default echo_level (9): a coarsening logs
                    // the new grid below
                    if (!coarsenGrid && DATA.echo_level > 9) {
                        music_message << "BeastMode: tau = " << tau
                                      << " fm/c, don't coarsen yet: e mean = "
                                      << err.eMean << ", max = " << err.eMax
                                      << ", u mean = " << err.uMean
                                      << ", max = " << err.uMax
                                      << ", cells = " << err.nCells;
                        music_message.flush("info");
                    }
                }
                // the time step follows the grid when it can; otherwise it
                // doubles on the CFL margin alone
                doubleDtau =
                    canDoubleDtau
                    && (coarsenGrid
                        || (it % NtauBlock == 0
                            && minTransverseSpacing / (2. * DATA.delta_tau)
                                   > 5));
            } else if (it % NtauBlock == 0) {
                if (minTransverseSpacing / (2. * DATA.delta_tau) > 5) {
                    doubleDtau = canDoubleDtau;
                } else if (DATA.beastMode == 3 && DATA.delta_tau < 0.05) {
                    // maximum delta_tau < 0.1 fm/c
                    doubleDtau = canDoubleDtau;
                    coarsenGrid = doubleDtau && canCoarsen;
                }
            }
            if (doubleDtau || coarsenGrid) {
                // the host changes the fields below
                syncAll();
                if (doubleDtau) {
#ifdef MUSIC_WITH_PHOTON_EMISSION
                    if (emission) emission->flushFrame();
#endif
                    DATA.delta_tau = 2. * DATA.delta_tau;
                    NtauBlock =
                        std::max(192, static_cast<int>(3.84 / DATA.delta_tau));
                    DATA.facTau =
                        std::max(1, static_cast<int>(DATA.facTau / 2.));
                    DATA.output_evolution_every_N_timesteps = (std::max(
                        1, static_cast<int>(
                               DATA.output_evolution_every_N_timesteps / 2)));
                }
                // the EM emission strides follow the coarser time step and
                // grid, so that a frame keeps the time and transverse
                // extent it had (exactly for even strides, else the
                // nearest finer one). The frame in progress is flushed
                // first (above for dtau, in regrid for the grid).
                const auto halveStride = [](int &stride) {
                    stride = std::max(1, stride / 2);
                };
                if (doubleDtau) {
                    halveStride(DATA.emission_every_N_timesteps);
                }
                if (coarsenGrid) {
                    // an axis with one cell keeps its spacing
                    if (DATA.nx > 1) halveStride(DATA.emission_every_N_x);
                    if (DATA.ny > 1) halveStride(DATA.emission_every_N_y);
                    grid_info.noteRegrid(*fpCurr, tau);
                    regrid(0., true, {});
                }
                ghostsStale = true;
                // the previous slices are one old time step behind; shift
                // them to tau - delta_tau_new so that backward time
                // derivatives (curr - prev)/delta_tau stay consistent
                if (doubleDtau) {
                    extrapolatePrevForNewDtau(*fpCurr, *fpPrev, 2.);
                    if (freezeStarted && storeFreezeoutPrev) {
                        extrapolatePrevForNewDtau(
                            *foCurr, freezeoutFieldPrev, 2.);
                    }
                }
                music_message
                    << "BeastMode: changed delta_tau = " << DATA.delta_tau
                    << " fm/c";
                if (coarsenGrid) {
                    music_message << ", dx = " << DATA.delta_x
                                  << " fm, dy = " << DATA.delta_y
                                  << " fm, nx = " << DATA.nx
                                  << ", ny = " << DATA.ny
                                  << ", x_size = " << DATA.x_size
                                  << " fm, y_size = " << DATA.y_size << " fm";
                }
                if (emission) {
                    music_message << ", EM emission every "
                                  << DATA.emission_every_N_timesteps
                                  << " steps, " << DATA.emission_every_N_x
                                  << " x " << DATA.emission_every_N_y
                                  << " cells";
                }
                music_message.flush("info");
            }
        }
        // enlarge the transverse grid whenever the fluid above the
        // freeze-out energy density approaches the grid edge
        const TransverseSides sides =
            (!gridSourceActive && DATA.beastMode == 3 && DATA.gridPadding > 0.)
                ? fluidNearGridEdge(*fpCurr)
                : TransverseSides {};
        if (std::any_of(
                sides.begin(), sides.end(), [](bool side) { return side; })) {
            syncAll();
            grid_info.noteRegrid(*fpCurr, tau);
            regrid(DATA.gridPadding, false, sides);
            ghostsStale = true;
            music_message << "BeastMode: enlarged the grid at tau = " << tau
                          << " fm/c on";
            const char *sideNames[] = {" x-", " x+", " y-", " y+"};
            for (size_t side = 0; side < sides.size(); side++) {
                if (sides[side]) music_message << sideNames[side];
            }
            music_message << ", nx = " << DATA.nx << ", ny = " << DATA.ny
                          << ", x_min = " << DATA.xMin()
                          << " fm, x_max = " << DATA.xMax()
                          << " fm, y_min = " << DATA.yMin()
                          << " fm, y_max = " << DATA.yMax()
                          << " fm, dx = " << DATA.delta_x
                          << " fm, dy = " << DATA.delta_y << " fm";
            music_message.flush("info");
        }
        // the freeze-out and output stencils read past the grid edge
        if (ghostsStale) {
            for (Fields *field : allFields) field->updateGhosts();
            ghostsStale = false;
        }
        // the pressure of fpCurr, for the diagnostics and the first RK stage
        // (the device evaluates its own; check_conservation_law then calls
        // the EoS)
        const std::vector<double> *pressureCurr =
            (onDevice ? nullptr : &advance.preparePressure(*fpCurr));
        // the maxima of fpCurr, when check_conservation_law found them
        GridMaxima gridMaxima;

        int facTau = DATA.facTau;
        int Nskip_timestep = DATA.output_evolution_every_N_timesteps;
        double dt = DATA.delta_tau;

        if (hydro_source_terms_ptr) {
            hydro_source_terms_ptr->prepare_list_for_current_tau_frame(tau);
        }
        // store initial conditions
        const bool isFreezeStartStep =
            (!freezeStarted && tau > tauFreezeStart - 0.5 * dt);
        // a freeze-out step that reads all of fpCurr and nothing of fpPrev:
        // fpCurr is filled after beginStep, while the step runs
        bool syncCurrDuringStep = false;
        if (onDevice && !deviceHydro_->hostCurrent()) {
            // the steps whose output or freeze-out reads all of fpCurr
            // (and fpPrev)
            const int itSince =
                (isFreezeStartStep ? 0
                 : freezeStarted   ? it - itFreezeStart
                                   : -1);
            const bool outputStep =
                (it % Nskip_timestep == 0
                 && ((DATA.outputEvolutionData >= 1
                      && DATA.outputEvolutionData <= 4)
                     || DATA.outputEvolutionData == 7
                     || DATA.store_hydro_info_in_memory
                     || DATA.output_outofequilibriumsize));
            const bool freezeStep =
                (freezeout_flag
                 && ((freezeout_lowtemp_flag && isFreezeStartStep)
                     || (itSince > 0
                         && tau - tauLastFreeze > (facTau - 0.5) * dt)));
            const auto atTau = [&](std::initializer_list<double> taus) {
                for (double t : taus)
                    if (std::abs(tau - t) < 1e-8) return (true);
                return (false);
            };
            bool checkStep = false;
            if (DATA.beastMode == 0) {
                checkStep =
                    ((DATA.Initial_profile == 0
                      && atTau({1.0, 1.2, 1.5, 2.0, 3.0}))
                     || (DATA.Initial_profile == 1
                         && atTau({1.0, 2.0, 5.0, 10.0, 20.0}))
                     || (!DATA.boost_invariant && DATA.output_vorticity)
                     || DATA.output_OAM_density_Evolution == 2
                     || (DATA.output_OAM_density_Evolution == 1
                         && it == it_source_max)
                     || DATA.output_hydro_debug_info);
            }
            const bool fullStep =
                (isFreezeStartStep || outputStep || checkStep || itSince == 0
                 || itSince == 10 || itSince == 30 || itSince == 50);
            if (fullStep) {
                syncAll();
            } else if (freezeStep) {
                // the Cornelius search reads fpPrev (and stores it for the
                // next search) only for the vorticity; without it the
                // stored previous slice is never read
                if (DATA.output_vorticity && !DATA.boost_invariant) {
                    syncAll();
                } else if (!gatherFreezeout) {
                    syncCurrDuringStep = true;
                }
            }
#ifdef MUSIC_WITH_PHOTON_EMISSION
            if (emission && emission->needsFrame()
                && !deviceHydro_->hostCurrent()) {
                syncCurrDuringStep = true;
            }
#endif
        }
        if (isFreezeStartStep) {
            freezeStarted = true;
            itFreezeStart = it;
            tauLastFreeze = tau;
            if (storeFreezeoutPrev)
                store_previous_step_for_freezeout(*fpPrev, freezeoutFieldPrev);
            if (!freezeoutSliceIsPrev)
                store_previous_step_for_freezeout(*fpCurr, *foCurr);
            foCurrComplete = true;
            // the fields the device does not hold (W and Pi of an ideal
            // run) stay those of fpCurr in both checked slices
            if (gatherFreezeout)
                store_previous_step_for_freezeout(*fpCurr, *foNext);
        }
        const int itSinceFreezeStart = freezeStarted ? it - itFreezeStart : -1;

        // on the device: everything the host reads of this step comes from
        // the device here; then the next step starts on the device and
        // runs while the host does the output, the diagnostics and the
        // freeze-out on its copies (AdvanceRK waits for it)
        bool haveDeviceRows = false;
        // the cells of the outflow faces of fpCurr and fpPrev, from the
        // device (check_conservation_law)
        const std::vector<double> *outflowCurr = nullptr;
        const std::vector<double> *outflowPrev = nullptr;
        if (onDevice) {
            // the reads of fpCurr (tau_n) come after beginStep, while the
            // step runs: the step writes the other slices. Those of fpPrev
            // come before, since its second stage overwrites tau_{n-1}
            const bool diagnostics =
                (!deviceHydro_->hostCurrent() && DATA.beastMode == 0);
            if (diagnostics) {
                // the conservation sums and the grid maxima (computed
                // right after the last step), and the outflow faces of
                // fpPrev (kept from the last step)
                deviceHydro_->conservationRows(tau, deviceRows);
                haveDeviceRows = true;
                if (!DATA.boost_invariant) {
                    outflowPrev = &deviceHydro_->outflowFaces(*fpPrev, 1);
                }
            }
            deviceHydro_->beginStep(tau, fpPrev, fpCurr);
            if (syncCurrDuringStep)
                deviceHydro_->syncCurrentDuringStep(*fpCurr);
            if (diagnostics) {
                // output_momentum_anisotropy_vs_tau and the phase-diagram
                // trajectories read eta windows of fpCurr (all of it was
                // copied on a freeze-out step)
                if (!syncCurrDuringStep) {
                    deviceHydro_->syncEtaWindow(*fpCurr, -0.5, 0.5);
                    if (DATA.Initial_profile == 13
                        || DATA.Initial_profile == 131
                        || DATA.Initial_profile == 132)
                        deviceHydro_->syncEtaWindow(*fpCurr, -0.5, 5.0);
                }
                if (!DATA.boost_invariant) {
                    outflowCurr = &deviceHydro_->outflowFaces(*fpCurr, 0);
                }
            }
        }

        // if (DATA.Initial_profile == 13) {
        //     if (tau >= source_tau_max + dt && tau < source_tau_max + 2*dt) {
        //         grid_info.output_energy_density_and_rhob_disitrubtion(
        //                     *fpCurr,
        //                     "energy_density_and_rhob_from_source_terms.dat");
        //     }
        // }

#ifdef MUSIC_WITH_PHOTON_EMISSION
        if (emission) emission->addStep(*fpCurr, eos, grid_info, tau, dt);
#endif
        int evoFileStatus = 0;
        if (it % Nskip_timestep == 0) {
            if (DATA.outputEvolutionData == 1) {
                grid_info.OutputEvolutionDataXYEta(*fpCurr, tau);
            } else if (DATA.outputEvolutionData == 2) {
                evoFileStatus =
                    grid_info.OutputEvolutionDataXYEta_chun(*fpCurr, tau);
            } else if (DATA.outputEvolutionData == 3) {
                grid_info.OutputEvolutionDataXYEta_photon(*fpCurr, tau);
            } else if (DATA.outputEvolutionData == 4) {
                grid_info.OutputEvolutionDataXYEta_vorticity(
                    *fpCurr, *fpPrev, tau);
            } else if (DATA.outputEvolutionData == 7) {
                grid_info.OutputEvolutionDataXYEta_MLtraining(*fpCurr, tau);
            }
            if (DATA.store_hydro_info_in_memory) {
                grid_info.OutputEvolutionDataXYEta_memory(
                    *fpCurr, tau, *hydro_info_ptr);
            }

            // if (DATA.output_movie_flag) {
            //     grid_info.output_evolution_for_movie(*fpCurr, tau);
            // }
            if (DATA.output_outofequilibriumsize) {
                grid_info.OutputEvolution_Knudsen_Reynoldsnumbers(*fpCurr, tau);
            }
        }
        if (evoFileStatus == -1) {
            syncAll();
            DATA.reRunHydro = true;
            return (-1);
        }

        if (itSinceFreezeStart == 0 || itSinceFreezeStart == 10
            || itSinceFreezeStart == 30 || itSinceFreezeStart == 50) {
            grid_info.output_momentum_anisotropy_vs_etas(
                itSinceFreezeStart, tau, *fpCurr);
        }

        if (DATA.beastMode == 0) {
            if (DATA.Initial_profile == 0) {
                if (fabs(tau - 1.0) < 1e-8 || fabs(tau - 1.2) < 1e-8
                    || fabs(tau - 1.5) < 1e-8 || fabs(tau - 2.0) < 1e-8
                    || fabs(tau - 3.0) < 1e-8) {
                    grid_info.Gubser_flow_check_file(*fpCurr, tau);
                }
            } else if (DATA.Initial_profile == 1) {
                if (fabs(tau - 1.0) < 1e-8 || fabs(tau - 2.0) < 1e-8
                    || fabs(tau - 5.0) < 1e-8 || fabs(tau - 10.0) < 1e-8
                    || fabs(tau - 20.0) < 1e-8) {
                    grid_info.output_1p1D_check_file(*fpCurr, tau);
                }
            }

            grid_info.output_momentum_anisotropy_vs_tau(
                tau, -0.5, 0.5, *fpCurr);

            if (DATA.Initial_profile == 13 || DATA.Initial_profile == 131
                || DATA.Initial_profile == 132) {
                grid_info.output_average_phase_diagram_trajectory(
                    tau, -0.5, 0.5, *fpCurr);
                grid_info.output_average_phase_diagram_trajectory(
                    tau, 0.5, 2.0, *fpCurr);
                grid_info.output_average_phase_diagram_trajectory(
                    tau, 2.0, 3.0, *fpCurr);
                grid_info.output_average_phase_diagram_trajectory(
                    tau, 3.0, 4.0, *fpCurr);
                grid_info.output_average_phase_diagram_trajectory(
                    tau, 4.0, 5.0, *fpCurr);
            }
            // check energy conservation
            if (!DATA.boost_invariant) {
                if (haveDeviceRows) {
                    // the sums and the cells of the outflow faces from the
                    // device (with the full sync of an output step, from
                    // the Fields)
                    grid_info.check_conservation_law(
                        *fpCurr, *fpPrev, tau, nullptr, &gridMaxima,
                        &deviceRows, outflowCurr, outflowPrev);
                } else {
                    grid_info.check_conservation_law(
                        *fpCurr, *fpPrev, tau, pressureCurr, &gridMaxima);
                }
            } else if (haveDeviceRows) {
                // the grid maxima from the device
                gridMaxima.valid = true;
                for (size_t r = 0; r + 12 <= deviceRows.size(); r += 12) {
                    gridMaxima.e = std::max(gridMaxima.e, deviceRows[r + 7]);
                    gridMaxima.rhob =
                        std::max(gridMaxima.rhob, deviceRows[r + 8]);
                    gridMaxima.rhoq =
                        std::max(gridMaxima.rhoq, deviceRows[r + 9]);
                    gridMaxima.rhos =
                        std::max(gridMaxima.rhos, deviceRows[r + 10]);
                    gridMaxima.T = std::max(gridMaxima.T, deviceRows[r + 11]);
                }
            }
            if (!DATA.boost_invariant) {
                if (DATA.output_vorticity) {
                    if (std::abs(tau - 1.0) < 1e-8 || std::abs(tau - 2.0) < 1e-8
                        || std::abs(tau - 5.0) < 1e-8
                        || std::abs(tau - 10.0) < 1e-8) {
                        grid_info.output_vorticity_distribution(
                            *fpCurr, *fpPrev, tau, -0.5, 0.5);
                    }
                    grid_info.compute_angular_momentum(
                        *fpCurr, *fpPrev, tau, -0.5, 0.5);
                    grid_info.output_vorticity_time_evolution(
                        *fpCurr, *fpPrev, tau, -0.5, 0.5);
                    grid_info.compute_angular_momentum(
                        *fpCurr, *fpPrev, tau, -1.0, 1.0);
                    grid_info.output_vorticity_time_evolution(
                        *fpCurr, *fpPrev, tau, -1.0, 1.0);
                    grid_info.compute_angular_momentum(
                        *fpCurr, *fpPrev, tau,
                        DATA.etaMin() - DATA.delta_eta / 2.,
                        DATA.etaMax() + DATA.delta_eta / 2.);
                    grid_info.output_vorticity_time_evolution(
                        *fpCurr, *fpPrev, tau,
                        DATA.etaMin() - DATA.delta_eta / 2.,
                        DATA.etaMax() + DATA.delta_eta / 2.);
                }
            }

            if (DATA.output_OAM_density_Evolution == 2
                || (DATA.output_OAM_density_Evolution == 1
                    && it == it_source_max)) {
                grid_info.compute_Lmunu(*fpCurr, *fpPrev, tau);
            }

            double emax_loc = 0.;
            double Tmax_curr = 0.;
            double nB_max_curr = 0.;
            grid_info.get_maximum_energy_density(
                *fpCurr, emax_loc, nB_max_curr, Tmax_curr, &gridMaxima);
            if (tau > source_tau_max + dt && itSinceFreezeStart > 0) {
                if (eps_max_cur < 0.) {
                    eps_max_cur = emax_loc;
                } else {
                    if (emax_loc
                        > max_allowed_e_increase_factor * eps_max_cur) {
                        music_message
                            << "The maximum energy density increased by "
                            << "more than facotor of "
                            << max_allowed_e_increase_factor << "! ";
                        music_message << "This should not happen!";
                        music_message.flush("error");
                        exit(1);
                    } else {
                        eps_max_cur = std::min(emax_loc, eps_max_cur);
                    }
                }
            }

            if (DATA.output_hydro_debug_info) {
                grid_info.monitor_a_fluid_cell(
                    *fpCurr, *fpPrev, 100, 100, 0, tau);
            }
        }

        // determine freeze-out surface
        int frozen = 0;
        if (freezeout_flag) {
            if (freezeout_lowtemp_flag && isFreezeStartStep) {
                frozen = FreezeOut_equal_tau_Surface(tau, *fpCurr);
            }
            // avoid freeze-out at the first time step
            // Freeze-out is done every facTau*dt in tau. The interval is
            // measured from the stored slice, so it stays correct when
            // beastMode changes delta_tau and facTau mid-interval.
            if (itSinceFreezeStart > 0
                && tau - tauLastFreeze > (facTau - 0.5) * dt) {
                freezeoutDTau_ = tau - tauLastFreeze;
                tauLastFreeze = tau;
                if (gatherFreezeout) {
                    // the checked slice: all of fpCurr if the host holds
                    // it, else e and the cells the search reads, while the
                    // step runs
                    const bool nextComplete = deviceHydro_->hostCurrent();
                    if (nextComplete) {
                        store_previous_step_for_freezeout(*fpCurr, *foNext);
                    } else {
                        deviceHydro_->energyDuringStep(*foNext);
                    }
                    if (!nextComplete || !foCurrComplete) {
                        freezeoutSurfaceCells(*foNext, *foCurr, freezeoutCells);
                        if (!nextComplete)
                            deviceHydro_->gatherDuringStep(
                                *foNext, freezeoutCells);
                        if (!foCurrComplete)
                            deviceHydro_->gatherKept(*foCurr, &freezeoutCells);
                    }
                    frozen = FindFreezeOutSurface_Cornelius(
                        tau, *fpPrev, *foNext, freezeoutFieldPrev, *foCurr);
                    // the next check reads this slice from the device
                    if (!nextComplete) deviceHydro_->keepDuringStep();
                    std::swap(foCurr, foNext);
                    foCurrComplete = nextComplete;
                } else {
                    // the slice of the last check
                    Fields &lastChecked =
                        (freezeoutSliceIsPrev ? *fpPrev : *foCurr);
                    if (!DATA.boost_invariant) {
                        frozen = FindFreezeOutSurface_Cornelius(
                            tau, *fpPrev, *fpCurr, freezeoutFieldPrev,
                            lastChecked);
                    } else {
                        frozen = FindFreezeOutSurface_boostinvariant_Cornelius(
                            tau, *fpCurr, lastChecked);
                    }
                    if (storeFreezeoutPrev)
                        store_previous_step_for_freezeout(
                            *fpPrev, freezeoutFieldPrev);
                    if (!freezeoutSliceIsPrev)
                        store_previous_step_for_freezeout(*fpCurr, *foCurr);
                }
            }
            if (DATA.reRunHydro) {
                syncAll();
                return (-1);
            }
        }

        /* execute rk steps */
        // all the evolution are at here !!!
        // fpCurr has not changed since preparePressure
        AdvanceRK(tau, fpPrev, fpCurr, fpNext);

        // below echo_level 5 only every 10th step
        if (DATA.echo_level >= 5 || it % 10 == 0) {
            music_message << "Done time step " << it << "/" << itmax
                          << " tau = " << tau << " fm/c";
            music_message.flush("info");
        }
        if (frozen == 1 && tau > source_tau_max) {
            syncAll();
            // the run also waits for the cells above an energy cut: the
            // evolution output cut, and the EM emission cut
            const bool evolutionCut =
                DATA.outputEvolutionData > 1 && DATA.outputEvolutionData < 5;
            const bool emissionCut =
                DATA.turn_on_EM_emission && DATA.emission_emin > 0.;
            double eCut = 0.;  // GeV/fm^3
            if (evolutionCut) eCut = DATA.output_evolution_e_cut;
            if (emissionCut) eCut = std::max(eCut, DATA.emission_emin);
            if (evolutionCut || emissionCut) {
                double emax_loc = 0.;
                double Tmax_curr = 0.;
                double nB_max_curr = 0.;
                grid_info.get_maximum_energy_density(
                    *fpCurr, emax_loc, nB_max_curr, Tmax_curr);
                if (emax_loc < eCut) {
                    music_message << "All cells frozen out and e < " << eCut
                                  << " GeV/fm^3. Exiting.";
                    music_message.flush("info");
                    break;
                }
            } else {
                music_message.info("All cells frozen out. Exiting.");
                break;
            }
        }
        tau += dt;
        it++;
    }
    // the caller reads the final state
    syncAll();
    if (!DATA.boost_invariant) {
        std::ofstream FOinfo;
        FOinfo.open("FO_nBvseta.dat");
        for (unsigned int ieta = 0; ieta < FO_nBvsEta_.size(); ieta++) {
            double eta = DATA.etaAt(ieta);
            FOinfo << std::scientific << std::setprecision(5) << eta << "  "
                   << FO_nBvsEta_[ieta] / DATA.delta_eta << "  "
                   << FO_nQvsEta_[ieta] / DATA.delta_eta << "  "
                   << FO_nSvsEta_[ieta] / DATA.delta_eta << std::endl;
        }
        FOinfo.close();
    }
    if (tau < tauMax) {
        music_message.info("Finished.");
    } else {
        music_message.warning("Maximum allowed time reached.");
        if (freezeout_flag) return -1;
    }
    return 1;
}

void Evolve::store_previous_step_for_freezeout(
    Fields &arenaCurr, Fields &arenaFreeze) {
    arenaFreeze = arenaCurr;
}

void Evolve::regridTransverse(
    const std::vector<Fields *> &fieldList, double gridPadding, bool coarsen,
    const TransverseSides &sides) {
    if (fieldList.empty()) return;
    if (deviceHydro_) deviceHydro_->invalidate();
    const int nxOld = fieldList[0]->nX();
    const int nyOld = fieldList[0]->nY();

    const auto regridAxis = [&](int nOld, bool padLow, bool padHigh, int &n,
                                double &dx, double &size, double &origin,
                                int &fac, double oldMin) {
        if (coarsen && nOld > 1) {
            n = (nOld + 1) / 2;
            origin = oldMin + (nOld % 2 == 0 ? 0.5 * dx : 0.);
            dx *= 2.;
            size = dx * (n - 1);
            fac = std::max(1, fac / 2);
            RemapStencils stencils(n);
            for (int j = 0; j < n; j++) {
                if (nOld % 2 == 0) {
                    // Even grids coarsen to the midpoints of cell pairs.
                    stencils[j] = {{2 * j, 0.5}, {2 * j + 1, 0.5}};
                } else {
                    // Odd grids keep every other center. Each old cell
                    // contributes a total weight of 1/2 at the new spacing.
                    if (j > 0) stencils[j].push_back({2 * j - 1, 0.25});
                    stencils[j].push_back({2 * j, 0.5});
                    if (j + 1 < n) stencils[j].push_back({2 * j + 1, 0.25});
                }
            }
            return stencils;
        }
        RemapStencils stencils(nOld);
        if (coarsen || nOld == 1 || gridPadding <= 0.
            || (!padLow && !padHigh)) {
            for (int i = 0; i < nOld; i++) stencils[i].push_back({i, 1.});
            return stencils;
        }

        // Extend each flagged center bound by the requested padding, rounded
        // down to whole old cells with a minimum of one. Resample at fixed n.
        const double oldDx = dx;
        const double pad =
            std::max(1., std::floor(gridPadding / oldDx)) * oldDx;
        const double low = padLow ? pad : 0.;
        const double high = padHigh ? pad : 0.;
        origin = oldMin - low;
        size = (nOld - 1) * oldDx + low + high;
        dx = size / (nOld - 1);
        fac = std::max(1, static_cast<int>(std::lround(fac * oldDx / dx)));

        // Edges are relative to the first old cell face. Average the old
        // piecewise-constant densities over each new cell. The new domain
        // covers the old one; portions outside it contribute vacuum.
        const double firstFace = -low + 0.5 * (oldDx - dx);
        int first = 0;
        for (int i = 0; i < nOld; i++) {
            const double left = firstFace + i * dx;
            const double right = firstFace + (i + 1) * dx;
            while (first < nOld && (first + 1) * oldDx <= left) first++;
            for (int j = first; j < nOld && j * oldDx < right; j++) {
                const double overlap = std::min(right, (j + 1) * oldDx)
                                       - std::max(left, j * oldDx);
                if (overlap > 0.) stencils[i].push_back({j, overlap / dx});
            }
        }
        return stencils;
    };
    const auto stencilX = regridAxis(
        nxOld, sides[0], sides[1], DATA.nx, DATA.delta_x, DATA.x_size,
        DATA.x_min, DATA.fac_x, DATA.xMin());
    const auto stencilY = regridAxis(
        nyOld, sides[2], sides[3], DATA.ny, DATA.delta_y, DATA.y_size,
        DATA.y_min, DATA.fac_y, DATA.yMin());
    for (Fields *field : fieldList) remapTransverse(*field, stencilX, stencilY);
}

void Evolve::remapTransverse(
    Fields &arenaCurr, const RemapStencils &stencilX,
    const RemapStencils &stencilY) {
    // Filter T^{tau mu} (ideal + W + Pi) and J^tau with weights normalized
    // by the new transverse area. Reconstruct the primitives and project the
    // dissipative fields onto the reconstructed velocity.
    const Fields arenaCopy(arenaCurr);
    if (arenaCurr.nX() != DATA.nx || arenaCurr.nY() != DATA.ny)
        arenaCurr.resizeFields(DATA.nx, DATA.ny, arenaCurr.nEta());

    // W^{mu nu} index for (mu, nu) in tau, x, y, eta; q^mu is W[10 + mu]
    const int widx[4][4] = {
        {0, 1, 2, 3}, {1, 4, 5, 6}, {2, 5, 7, 8}, {3, 6, 8, 9}};
    const double gDiag[4] = {-1., 1., 1., 1.};
    // projects pi^{mu nu} and q^mu of Win onto the frame of u:
    // pi -> Delta^{mu nu}_{alpha beta} pi^{alpha beta}, q -> Delta^mu_a q^a
    auto projectDissipative = [&](const FlowVec &uu, const double *Win,
                                  double *Wout) {
        double Delta[4][4];  // Delta^mu_alpha = delta^mu_alpha + u^mu u_alpha
        for (int m = 0; m < 4; m++) {
            for (int a = 0; a < 4; a++) {
                Delta[m][a] = (m == a ? 1. : 0.) + uu[m] * uu[a] * gDiag[a];
            }
        }
        double A[4][4];
        for (int m = 0; m < 4; m++) {
            for (int n = m; n < 4; n++) {
                double sum = 0.;
                for (int a = 0; a < 4; a++) {
                    for (int b = 0; b < 4; b++) {
                        sum += Delta[m][a] * Delta[n][b] * Win[widx[a][b]];
                    }
                }
                A[m][n] = sum;
                A[n][m] = sum;
            }
        }
        double trace = 0.;
        for (int a = 0; a < 4; a++) trace += gDiag[a] * A[a][a];
        for (int m = 0; m < 4; m++) {
            for (int n = m; n < 4; n++) {
                const double DeltaUp = (m == n ? gDiag[m] : 0.) + uu[m] * uu[n];
                Wout[widx[m][n]] = A[m][n] - trace / 3. * DeltaUp;
            }
        }
        for (int m = 0; m < 4; m++) {
            double sum = 0.;
            for (int a = 0; a < 4; a++) sum += Delta[m][a] * Win[10 + a];
            Wout[10 + m] = sum;
        }
    };
    int nIdealRemap = 0;  // coarse cells remapped with the ideal part only

    // each new cell reads arenaCopy and writes only itself. Each thread has
    // its own Reconst: its warnings go to the thread's own message stream
    const int nEtaRemap = arenaCurr.nEta();
    const int nYRemap = arenaCurr.nY();
#pragma omp parallel reduction(+ : nIdealRemap)
    {
        Reconst reconstHelper(eos, DATA.echo_level, DATA.beastMode);
#pragma omp for collapse(2) schedule(dynamic, 4)
        for (int ieta = 0; ieta < nEtaRemap; ieta++) {
            for (int iy = 0; iy < nYRemap; iy++) {
                const auto &sy = stencilY[iy];
                for (int ix = 0; ix < arenaCurr.nX(); ix++) {
                    const auto &sx = stencilX[ix];
                    // Densities are filtered with the stencil weights.
                    // The velocity guess averages the contributing cells.
                    double e = 0., rhob = 0., rhoq = 0., rhos = 0., piB = 0.,
                           piBChem = 0., wSum = 0.;
                    double u[4] = {0., 0., 0., 0.};
                    double W[14] = {0.};
                    double Ttot[4] = {0., 0., 0., 0.};    // total T^{tau mu}
                    double Jtot = 0.;                     // total J^tau
                    double JQtot = 0., JStot = 0.;        // J_Q^tau, J_S^tau
                    double Tideal[4] = {0., 0., 0., 0.};  // ideal T^{tau mu}
                    double Jideal = 0.;                   // n_B u^tau
                    double u0MaxOld = 1.;  // fastest cell under the stencil
                    // weighted |W^{tau mu} + Pi (g^{tau mu} + u^tau u^mu)|
                    double Vabs[4] = {0., 0., 0., 0.};
                    for (const auto &x : sx) {
                        for (const auto &y : sy) {
                            const double w = x.weight * y.weight;
                            const int idxOld =
                                arenaCopy.getFieldIdx(x.index, y.index, ieta);
                            {
                                const double eOld = arenaCopy.e_[idxOld];
                                const double nOld = arenaCopy.rhob_[idxOld];
                                const double nQOld = arenaCopy.rhoq_[idxOld];
                                const double nSOld = arenaCopy.rhos_[idxOld];
                                const double POld =
                                    eos.get_pressure(eOld, nOld, nQOld, nSOld);
                                const double PiOld =
                                    arenaCopy.piBulk_[idxOld]
                                    + arenaCopy.piBulkChem_[idxOld];
                                const double u0Old = arenaCopy.u_[0][idxOld];
                                for (int m = 0; m < 4; m++) {
                                    const double g = (m == 0 ? -1. : 0.);
                                    const double uu =
                                        u0Old * arenaCopy.u_[m][idxOld];
                                    Ttot[m] += w
                                               * ((eOld + POld) * uu + POld * g
                                                  + arenaCopy.Wmunu_[m][idxOld]
                                                  + PiOld * (g + uu));
                                }
                                for (int m = 0; m < 4; m++) {
                                    const double g = (m == 0 ? -1. : 0.);
                                    Vabs[m] +=
                                        w
                                        * std::abs(
                                            arenaCopy.Wmunu_[m][idxOld]
                                            + PiOld
                                                  * (g
                                                     + u0Old
                                                           * arenaCopy
                                                                 .u_[m]
                                                                    [idxOld]));
                                    Tideal[m] +=
                                        w
                                        * ((eOld + POld) * u0Old
                                               * arenaCopy.u_[m][idxOld]
                                           + POld * g);
                                }
                                Jtot += w
                                        * (nOld * u0Old
                                           + arenaCopy.Wmunu_[10][idxOld]);
                                Jideal += w * nOld * u0Old;
                                u0MaxOld = std::max(u0MaxOld, u0Old);
                                JQtot += w * nQOld * u0Old;
                                JStot += w * nSOld * u0Old;
                            }
                            e += w * arenaCopy.e_[idxOld];
                            rhob += w * arenaCopy.rhob_[idxOld];
                            rhoq += w * arenaCopy.rhoq_[idxOld];
                            rhos += w * arenaCopy.rhos_[idxOld];
                            piB += w * arenaCopy.piBulk_[idxOld];
                            piBChem += w * arenaCopy.piBulkChem_[idxOld];
                            for (int nu = 1; nu < 4; nu++) {
                                u[nu] += w * arenaCopy.u_[nu][idxOld];
                            }
                            wSum += w;
                            for (int nu = 0; nu < 14; nu++) {
                                W[nu] += w * arenaCopy.Wmunu_[nu][idxOld];
                            }
                        }
                    }
                    const int idxNew = arenaCurr.getFieldIdx(ix, iy, ieta);
                    arenaCurr.e_[idxNew] = (wSum > 0. ? e : Util::small_eps);
                    arenaCurr.rhob_[idxNew] = rhob;
                    arenaCurr.rhoq_[idxNew] = rhoq;
                    arenaCurr.rhos_[idxNew] = rhos;
                    for (int nu = 1; nu < 4; nu++) {
                        arenaCurr.u_[nu][idxNew] =
                            (wSum > 0. ? u[nu] / wSum : 0.);
                    }
                    arenaCurr.u_[0][idxNew] = sqrt(
                        1. + arenaCurr.u_[1][idxNew] * arenaCurr.u_[1][idxNew]
                        + arenaCurr.u_[2][idxNew] * arenaCurr.u_[2][idxNew]
                        + arenaCurr.u_[3][idxNew] * arenaCurr.u_[3][idxNew]);
                    for (int nu = 0; nu < 14; nu++) {
                        arenaCurr.Wmunu_[nu][idxNew] = W[nu];
                    }
                    // a plain copy (weight 1) needs no remap
                    if (wSum > 0.
                        && (sx.size() * sy.size() > 1
                            || std::abs(wSum - 1.) > 1e-14)) {
                        // conservative remap: subtract the dissipative part of
                        // the averaged T^{tau mu}, J^tau at the coarse-cell u
                        // and reconstruct e, n_B, u from the ideal remainder;
                        // iterate since the projected W depends on u
                        const double PiTot = piB + piBChem;
                        ReconstCell cell;
                        cell.e = arenaCurr.e_[idxNew];
                        cell.rhob = arenaCurr.rhob_[idxNew];
                        cell.rhoq = arenaCurr.rhoq_[idxNew];
                        cell.rhos = arenaCurr.rhos_[idxNew];
                        for (int m = 0; m < 4; m++) {
                            cell.u[m] = arenaCurr.u_[m][idxNew];
                        }
                        const ReconstCell guess = cell;
                        double Wp[14];
                        for (int iter = 0; iter < 20; iter++) {
                            projectDissipative(cell.u, W, Wp);
                            TJbVec q;
                            for (int m = 0; m < 4; m++) {
                                const double g = (m == 0 ? -1. : 0.);
                                q[m] = Ttot[m] - Wp[m]
                                       - PiTot * (g + cell.u[0] * cell.u[m]);
                            }
                            q[4] = Jtot - Wp[10];
                            q[5] = JQtot;
                            q[6] = JStot;
                            const ReconstCell next =
                                reconstHelper.ReconstIt_shell(1., q, cell);
                            double du = 0.;
                            for (int m = 0; m < 4; m++) {
                                du = std::max(
                                    du, std::abs(next.u[m] - cell.u[m]));
                            }
                            cell = next;
                            if (du < 1e-12) break;
                        }
                        // at the dilute edge of the fluid, where near-empty
                        // cells move with u^tau ~ 20 and the dissipative part
                        // is comparable to the ideal part, the W projected onto
                        // a fast u can have huge tau-mu components, and
                        // subtracting them from the averaged T^{tau mu} creates
                        // energy: the solve returned e = 1.2 and |pi| = 270 at
                        // u^tau = 19 from parents with e <= 0.08, |W| <= 0.015
                        // and u^tau <= 17.8, which seeded an instability
                        // (beastMode 3). Where the remapped dissipative part
                        // exceeds what the parents carried, or the cell is
                        // faster than its parents and the average of their
                        // ideal parts, conserve the ideal part only (always
                        // well posed) and project the averaged W onto its u.
                        auto idealAverage = [&]() {
                            TJbVec qIdeal;
                            for (int m = 0; m < 4; m++) qIdeal[m] = Tideal[m];
                            qIdeal[4] = Jideal;
                            qIdeal[5] = JQtot;
                            qIdeal[6] = JStot;
                            return reconstHelper.ReconstIt_shell(
                                1., qIdeal, guess);
                        };
                        projectDissipative(cell.u, W, Wp);
                        bool physical = std::isfinite(cell.e) && cell.e > 0.
                                        && std::isfinite(cell.u[0]);
                        // the largest component: a projection onto a slightly
                        // different u legitimately mixes the components
                        double VpMax = 0., VabsMax = 0.;
                        for (int m = 0; m < 4; m++) {
                            const double g = (m == 0 ? -1. : 0.);
                            VpMax = std::max(
                                VpMax,
                                std::abs(
                                    Wp[m]
                                    + PiTot * (g + cell.u[0] * cell.u[m])));
                            VabsMax = std::max(VabsMax, Vabs[m]);
                        }
                        physical =
                            physical && VpMax <= 2. * VabsMax + 1e-12 * Ttot[0];
                        if (physical) {
                            const ReconstCell cellIdeal = idealAverage();
                            if (cell.u[0] > std::max(u0MaxOld, cellIdeal.u[0])
                                                * (1. + 1e-6)) {
                                physical = false;
                                cell = cellIdeal;
                            }
                        } else {
                            cell = idealAverage();
                        }
                        if (!physical) nIdealRemap++;
                        projectDissipative(cell.u, W, Wp);
                        arenaCurr.e_[idxNew] = cell.e;
                        arenaCurr.rhob_[idxNew] = cell.rhob;
                        arenaCurr.rhoq_[idxNew] = cell.rhoq;
                        arenaCurr.rhos_[idxNew] = cell.rhos;
                        for (int m = 0; m < 4; m++) {
                            arenaCurr.u_[m][idxNew] = cell.u[m];
                        }
                        for (int nu = 0; nu < 14; nu++) {
                            arenaCurr.Wmunu_[nu][idxNew] = Wp[nu];
                        }
                    }
                    arenaCurr.piBulk_[idxNew] = piB;
                    arenaCurr.piBulkChem_[idxNew] = piBChem;
                }
            }
        }
    }
    if (nIdealRemap > 0 && DATA.echo_level > 1) {
        music_message << "regrid: " << nIdealRemap
                      << " cells remapped conserving the ideal part only";
        music_message.flush("info");
    }
}

Evolve::TransverseSides Evolve::fluidNearGridEdge(const Fields &arena) {
    if (epsFO_list.empty()) return {};
    const double eThreshold =
        (*std::min_element(epsFO_list.begin(), epsFO_list.end())) / hbarc;
    const int nx = arena.nX();
    const int ny = arena.nY();
    // the freeze-out finder fails within 2*fac cells of the edge;
    // warn earlier, at least half of the padding size away from the edge
    const int bandX = std::min(
        nx / 2,
        std::max(
            2 * DATA.fac_x + 2, static_cast<int>(std::ceil(
                                    0.5 * DATA.gridPadding / DATA.delta_x))));
    const int bandY = std::min(
        ny / 2,
        std::max(
            2 * DATA.fac_y + 2, static_cast<int>(std::ceil(
                                    0.5 * DATA.gridPadding / DATA.delta_y))));
    // Reduce the four bands on the device without copying the slice.
    if (deviceHydro_ && deviceHydro_->active()
        && !deviceHydro_->hostCurrent()) {
        const auto maxima = deviceHydro_->edgeMaxE(arena, bandX, bandY);
        return {
            maxima[0] > eThreshold, maxima[1] > eThreshold,
            maxima[2] > eThreshold, maxima[3] > eThreshold};
    }
    const auto anyHot = [&](int x0, int x1, int y0, int y1) {
        for (int ieta = 0; ieta < arena.nEta(); ieta++) {
            for (int iy = y0; iy < y1; iy++) {
                for (int ix = x0; ix < x1; ix++) {
                    if (arena.e_[arena.getFieldIdx(ix, iy, ieta)] > eThreshold)
                        return true;
                }
            }
        }
        return false;
    };
    return {
        anyHot(0, bandX, 0, ny), anyHot(nx - bandX, nx, 0, ny),
        anyHot(0, nx, 0, bandY), anyHot(0, nx, ny - bandY, ny)};
}

Evolve::CoarseningError Evolve::coarseningError(Fields &arena, bool onDevice) {
    CoarseningError err;
    if (epsFO_list.empty()) return err;
    const double eThreshold =
        (*std::min_element(epsFO_list.begin(), epsFO_list.end())) / hbarc;
    if (onDevice) {
        double sums[6];
        deviceHydro_->coarseningSums(eThreshold, sums);
        err.eMax = sums[3];
        err.uMax = sums[4];
        err.nCells = static_cast<long>(sums[5] + 0.5);
        if (sums[0] > 0.) {
            err.eMean = sums[1] / sums[0];
            err.uMean = sums[2] / sums[0];
        }
        return err;
    }
    const int nx = arena.nX();
    const int ny = arena.nY();
    const bool inX = nx > 4, inY = ny > 4;
    double wSum = 0., eSum = 0., uSum = 0.;
    for (int ieta = 0; ieta < arena.nEta(); ieta++) {
        for (int iy = 0; iy < ny; iy++) {
            for (int ix = 0; ix < nx; ix++) {
                const int i = arena.getFieldIdx(ix, iy, ieta);
                const double e = arena.e_[i];
                if (e <= eThreshold) continue;
                double de = 0., du = 0.;
                const auto second = [&](int j0, int j1) {
                    de = std::max(
                        de, std::abs(arena.e_[j0] - 2. * e + arena.e_[j1]) / e);
                    for (int m = 1; m < 3; m++)
                        du = std::max(
                            du, std::abs(
                                    arena.u_[m][j0] - 2. * arena.u_[m][i]
                                    + arena.u_[m][j1]));
                };
                if (inX && ix >= 2 && ix < nx - 2)
                    second(
                        arena.getFieldIdx(ix - 2, iy, ieta),
                        arena.getFieldIdx(ix + 2, iy, ieta));
                if (inY && iy >= 2 && iy < ny - 2)
                    second(
                        arena.getFieldIdx(ix, iy - 2, ieta),
                        arena.getFieldIdx(ix, iy + 2, ieta));
                wSum += e;
                eSum += e * de;
                uSum += e * du;
                err.eMax = std::max(err.eMax, de);
                err.uMax = std::max(err.uMax, du);
                err.nCells++;
            }
        }
    }
    if (wSum > 0.) {
        err.eMean = eSum / wSum;
        err.uMean = uSum / wSum;
    }
    return err;
}

void Evolve::extrapolatePrevForNewDtau(
    Fields &arenaCurr, Fields &arenaPrev, double dtauRatio) {
    if (deviceHydro_) deviceHydro_->invalidate();
    // arenaPrev is at tau - dtau_old. Linearly extrapolate it to
    // tau - dtauRatio*dtau_old, so that (curr - prev)/dtau_new gives the
    // same backward time derivative as before the change of delta_tau.
    // every cell, ghost cells included: the ghosts stay copies of the
    // edge cells
    const int nCells = arenaCurr.nStorage();
    auto extrap = [dtauRatio](double curr, double prev) {
        return curr + dtauRatio * (prev - curr);
    };
    for (int i = 0; i < nCells; i++) {
        arenaPrev.e_[i] =
            std::max(Util::small_eps, extrap(arenaCurr.e_[i], arenaPrev.e_[i]));
        arenaPrev.rhob_[i] = extrap(arenaCurr.rhob_[i], arenaPrev.rhob_[i]);
        arenaPrev.rhoq_[i] = extrap(arenaCurr.rhoq_[i], arenaPrev.rhoq_[i]);
        arenaPrev.rhos_[i] = extrap(arenaCurr.rhos_[i], arenaPrev.rhos_[i]);
        arenaPrev.piBulk_[i] =
            extrap(arenaCurr.piBulk_[i], arenaPrev.piBulk_[i]);
        arenaPrev.piBulkChem_[i] =
            extrap(arenaCurr.piBulkChem_[i], arenaPrev.piBulkChem_[i]);
        for (int nu = 1; nu < 4; nu++) {
            arenaPrev.u_[nu][i] =
                extrap(arenaCurr.u_[nu][i], arenaPrev.u_[nu][i]);
        }
        arenaPrev.u_[0][i] = sqrt(
            1. + arenaPrev.u_[1][i] * arenaPrev.u_[1][i]
            + arenaPrev.u_[2][i] * arenaPrev.u_[2][i]
            + arenaPrev.u_[3][i] * arenaPrev.u_[3][i]);
        for (int nu = 0; nu < 14; nu++) {
            arenaPrev.Wmunu_[nu][i] =
                extrap(arenaCurr.Wmunu_[nu][i], arenaPrev.Wmunu_[nu][i]);
        }
    }
}

void Evolve::AdvanceRK(
    double tau, Fields *&fpPrev, Fields *&fpCurr, Fields *&fpNext) {
    // control function for Runge-Kutta evolution in tau
    if (deviceHydro_ && deviceHydro_->active() && rk_order == 2) {
        deviceHydro_->advanceStep(tau, fpPrev, fpCurr, fpNext);
        return;
    }
    // loop over Runge-Kutta steps
    for (int rk_flag = 0; rk_flag < rk_order; rk_flag++) {
        // fpCurr is up to date: from the ghost update of EvolveIt or as
        // the slice the previous AdvanceIt wrote
        // and its pressure from preparePressure in the first stage
        advance.AdvanceIt(
            tau, *fpPrev, *fpCurr, *fpNext, rk_flag, true, rk_flag == 0);
        if (rk_flag == 0) {
            Fields *temp2 = fpPrev;
            fpPrev = fpCurr;
            fpCurr = fpNext;
            fpNext = temp2;
        } else {
            Fields *temp = fpCurr;
            fpCurr = fpNext;
            fpNext = temp;
        }
    } /* loop over rk_flag */
}

void Evolve::reserveCornelius(int nThreads) {
    while (static_cast<int>(corneliusPerThread_.size()) < nThreads) {
        corneliusPerThread_.emplace_back(new Cornelius());
    }
}

// Cornelius freeze out  (C. Shen, 11/2014)
int Evolve::FindFreezeOutSurface_Cornelius(
    double tau, Fields &arena_prev, Fields &arena_current,
    Fields &arena_freezeout_prev, Fields &arena_freezeout) {
    const int neta = arena_current.nEta();
    const int fac_eta = 1;
    int intersections = 0;
    bool unresolvedHotCells = false;
    reserveCornelius(omp_get_max_threads());
    for (unsigned int i_freezesurf = 0; i_freezesurf < epsFO_list.size();
         i_freezesurf++) {
        const double epsFO = epsFO_list[i_freezesurf] / hbarc;  // 1/fm^4

        bool hitGridBoundary = false;
        // crossings of this threshold; the retry check must not see the
        // crossings of the other thresholds
        int surfaceIntersections = 0;
#pragma omp parallel for reduction(+ : surfaceIntersections) \
    reduction(|| : hitGridBoundary)
        for (int ieta = 0; ieta < (neta - fac_eta); ieta += fac_eta) {
            int thread_id = omp_get_thread_num();
            int nCells = FindFreezeOutSurface_Cornelius_XY(
                tau, ieta, arena_prev, arena_current, arena_freezeout_prev,
                arena_freezeout, thread_id, epsFO);
            if (nCells < 0) {
                hitGridBoundary = true;
            } else {
                surfaceIntersections += nCells;
            }
        }
        intersections += surfaceIntersections;
        if (!hitGridBoundary && surfaceIntersections == 0
            && hotCellsRemain(arena_current, epsFO)) {
            if (hotCellsAtGridEdge(arena_current, epsFO)) {
                // the hot region has no boundary inside the grid
                music_message << "No freeze-out surface at tau = " << tau
                              << " fm/c, but cells at the grid edge are "
                              << "above e_FO = " << epsFO * hbarc
                              << " GeV/fm^3. The grid is too small!";
                music_message.flush("error");
                hitGridBoundary = true;
            } else {
                // interior hot cells missed by the sampling stride: a
                // larger grid does not help; keep evolving until they cool
                unresolvedHotCells = true;
                music_message << "No freeze-out surface at tau = " << tau
                              << " fm/c, but interior cells are above e_FO = "
                              << epsFO * hbarc << " GeV/fm^3 (missed by "
                              << "the freeze-out sampling stride). "
                              << "Continuing the evolution.";
                music_message.flush("warning");
            }
        }
        if (hitGridBoundary) {
            DATA.reRunHydro = true;
        }
        if (DATA.reRunHydro) {
            return (0);
        }
    }

    // 1 signals that the whole fireball is frozen out
    if (unresolvedHotCells) intersections++;
    return (intersections + 1);
}

void Evolve::freezeoutSurfaceCells(
    const Fields &arena_current, const Fields &arena_freezeout,
    std::vector<int> &cells) const {
    // the loops of FindFreezeOutSurface_Cornelius(_XY)
    const int nx = arena_current.nX();
    const int ny = arena_current.nY();
    const int neta = arena_current.nEta();
    const int fac_x = DATA.fac_x;
    const int fac_y = DATA.fac_y;
    const int fac_eta = 1;
    std::vector<char> used(static_cast<size_t>(nx) * ny * neta, 0);
    for (unsigned int i_freezesurf = 0; i_freezesurf < epsFO_list.size();
         i_freezesurf++) {
        const double epsFO = epsFO_list[i_freezesurf] / hbarc;
        // a cell belongs to cubes of one or two eta slices: those of
        // the same parity never share one
        for (int parity = 0; parity < 2; parity++) {
#pragma omp parallel for schedule(dynamic, 1)
            for (int ieta = parity; ieta < (neta - fac_eta); ieta += 2) {
                for (int ix = 0; ix < nx - fac_x; ix += fac_x) {
                    for (int iy = 0; iy < ny - fac_y; iy += fac_y) {
                        const int Idx000 =
                            arena_current.getFieldIdx(ix, iy, ieta);
                        const int Idx100 =
                            arena_current.getFieldIdx(ix + fac_x, iy, ieta);
                        const int Idx110 = arena_current.getFieldIdx(
                            ix + fac_x, iy + fac_y, ieta);
                        const int Idx010 =
                            arena_current.getFieldIdx(ix, iy + fac_y, ieta);
                        const int Idx001 =
                            arena_current.getFieldIdx(ix, iy, ieta + fac_eta);
                        const int Idx101 = arena_current.getFieldIdx(
                            ix + fac_x, iy, ieta + fac_eta);
                        const int Idx111 = arena_current.getFieldIdx(
                            ix + fac_x, iy + fac_y, ieta + fac_eta);
                        const int Idx011 = arena_current.getFieldIdx(
                            ix, iy + fac_y, ieta + fac_eta);
                        if (!freezeoutCubeCrosses(
                                arena_current, arena_freezeout, Idx000, Idx100,
                                Idx110, Idx010, Idx001, Idx101, Idx111, Idx011,
                                epsFO))
                            continue;
                        for (int ii = 0; ii < 2; ii++)
                            for (int jj = 0; jj < 2; jj++)
                                for (int kk = 0; kk < 2; kk++)
                                    used
                                        [ix + ii * fac_x
                                         + nx
                                               * (iy + jj * fac_y
                                                  + ny
                                                        * (ieta
                                                           + kk * fac_eta))] =
                                            1;
                    }
                }
            }
        }
    }
    cells.clear();
    for (size_t i = 0; i < used.size(); i++)
        if (used[i]) cells.push_back(static_cast<int>(i));
}

bool Evolve::hotCellsRemain(const Fields &arena, const double epsFO) const {
    // true if any cell is above the freeze-out energy density
    for (int ieta = 0; ieta < arena.nEta(); ieta++) {
        for (int iy = 0; iy < arena.nY(); iy++) {
            for (int ix = 0; ix < arena.nX(); ix++) {
                if (arena.e_[arena.getFieldIdx(ix, iy, ieta)] > epsFO) {
                    return true;
                }
            }
        }
    }
    return false;
}

bool Evolve::hotCellsAtGridEdge(const Fields &arena, const double epsFO) const {
    // true if any cell above the freeze-out energy density lies in the
    // transverse band where the Cornelius finders cannot place a surface
    // (cf. "Freeze-out cell at the boundary"). The finders start cubes at
    // multiples of fac and flag the cube at index 0, which spans [0, fac],
    // and every cube starting at index >= n - 2 fac; cells past the last
    // sampled corner are never sampled at all. The band is therefore
    // ix <= fac and ix >= the first multiple of fac that is >= n - 2 fac
    // (likewise for iy), i.e. every cell of a flagged cube, corners
    // included. The corners cannot be left out: the finders' intersection
    // test only compares each corner at the current time with the opposite
    // corner at the freeze-out time, so "no surface found" does not mean
    // that all corners at the current time are on the same side of e_FO.
    const int nx = arena.nX();
    const int ny = arena.nY();
    auto firstFlaggedCube = [](int n, int fac) {
        const int lowest = n - 2 * fac;
        if (lowest <= 0) return (0);
        return (((lowest + fac - 1) / fac) * fac);
    };
    const int lowX = std::min(nx, DATA.fac_x + 1);
    const int lowY = std::min(ny, DATA.fac_y + 1);
    const int highStartX = std::max(lowX, firstFlaggedCube(nx, DATA.fac_x));
    const int highStartY = std::max(lowY, firstFlaggedCube(ny, DATA.fac_y));
    for (int ieta = 0; ieta < arena.nEta(); ieta++) {
        for (int iy = 0; iy < ny; iy++) {
            const bool yEdge = (iy < lowY || iy >= highStartY);
            for (int ix = 0; ix < nx; ix++) {
                if (!yEdge && ix >= lowX && ix < highStartX) {
                    ix = highStartX - 1;  // skip the interior
                    continue;
                }
                if (arena.e_[arena.getFieldIdx(ix, iy, ieta)] > epsFO) {
                    return true;
                }
            }
        }
    }
    return false;
}

int Evolve::FindFreezeOutSurface_Cornelius_XY(
    double tau, int ieta, Fields &arena_prev, Fields &arena_current,
    Fields &arena_freezeout_prev, Fields &arena_freezeout, int thread_id,
    double epsFO) {
    const bool surface_in_binary = DATA.freeze_surface_in_binary;
    const int nx = arena_current.nX();
    const int ny = arena_current.nY();

    std::stringstream strs_name;
    strs_name << "surface_eps_" << std::setprecision(4) << epsFO * hbarc << "_"
              << thread_id << ".dat";
    std::ofstream s_file;
    std::ios_base::openmode modes;

    modes = std::ios::out | std::ios::app;
    if (surface_in_binary) {
        modes = modes | std::ios::binary;
    }

    s_file.open(strs_name.str().c_str(), modes);

    const int dim = 4;
    int intersections = 0;

    int fac_x = DATA.fac_x;
    int fac_y = DATA.fac_y;
    int fac_eta = 1;

    // tau distance between arena_freezeout and arena_current
    const double DTAU = freezeoutDTau_;
    const double DX = fac_x * DATA.delta_x;
    const double DY = fac_y * DATA.delta_y;
    const double DETA = fac_eta * DATA.delta_eta;

    U_derivative u_derivative_helper(DATA, eos);

    // initialize this thread's Cornelius
    double lattice_spacing[4] = {DTAU, DX, DY, DETA};
    Cornelius *cornelius_ptr = corneliusPerThread_[thread_id].get();
    cornelius_ptr->init(dim, epsFO, lattice_spacing);

    // initialize the hyper-cube for Cornelius
    Cell_small ****fluid_cube = new Cell_small ***[2];
    Cell_aux ****fluid_aux_cube = new Cell_aux ***[2];
    double ****cube = new double ***[2];
    for (int i = 0; i < 2; i++) {
        fluid_cube[i] = new Cell_small **[2];
        fluid_aux_cube[i] = new Cell_aux **[2];
        cube[i] = new double **[2];
        for (int j = 0; j < 2; j++) {
            fluid_cube[i][j] = new Cell_small *[2];
            fluid_aux_cube[i][j] = new Cell_aux *[2];
            cube[i][j] = new double *[2];
            for (int k = 0; k < 2; k++) {
                fluid_cube[i][j][k] = new Cell_small[2];
                fluid_aux_cube[i][j][k] = new Cell_aux[2];
                cube[i][j][k] = new double[2];
                for (int l = 0; l < 2; l++) {
                    cube[i][j][k][l] = 0.0;
                }
            }
        }
    }

    double x_fraction[2][4];
    double eta = DATA.etaAt(ieta);
    // set when a freeze-out cell touches the grid edge; this function runs
    // inside an OpenMP loop, so it must not write the shared DATA itself
    bool hitGridBoundary = false;
    for (int ix = 0; ix < nx - fac_x && !hitGridBoundary; ix += fac_x) {
        double x = DATA.xAt(ix);
        for (int iy = 0; iy < ny - fac_y; iy += fac_y) {
            double y = DATA.yAt(iy);
            int Idx000 = arena_current.getFieldIdx(ix, iy, ieta);
            int Idx100 = arena_current.getFieldIdx(ix + fac_x, iy, ieta);
            int Idx110 =
                arena_current.getFieldIdx(ix + fac_x, iy + fac_y, ieta);
            int Idx010 = arena_current.getFieldIdx(ix, iy + fac_y, ieta);
            int Idx001 = arena_current.getFieldIdx(ix, iy, ieta + fac_eta);
            int Idx101 =
                arena_current.getFieldIdx(ix + fac_x, iy, ieta + fac_eta);
            int Idx111 = arena_current.getFieldIdx(
                ix + fac_x, iy + fac_y, ieta + fac_eta);
            int Idx011 =
                arena_current.getFieldIdx(ix, iy + fac_y, ieta + fac_eta);

            // judge intersection (from Bjoern)
            if (!freezeoutCubeCrosses(
                    arena_current, arena_freezeout, Idx000, Idx100, Idx110,
                    Idx010, Idx001, Idx101, Idx111, Idx011, epsFO))
                continue;

            if (ix == 0 || ix >= nx - 2 * fac_x || iy == 0
                || iy >= ny - 2 * fac_y) {
                music_message << "Freeze-out cell at the boundary! "
                              << "The grid is too small! ix = " << ix
                              << " iy = " << iy;
                music_message.flush("error");
                hitGridBoundary = true;
                break;
            }

            // if intersect, prepare for the hyper-cube
            intersections++;

            cube[0][0][0][0] = arena_freezeout.e_[Idx000];
            cube[0][0][1][0] = arena_freezeout.e_[Idx010];
            cube[0][1][0][0] = arena_freezeout.e_[Idx100];
            cube[0][1][1][0] = arena_freezeout.e_[Idx110];
            cube[1][0][0][0] = arena_current.e_[Idx000];
            cube[1][0][1][0] = arena_current.e_[Idx010];
            cube[1][1][0][0] = arena_current.e_[Idx100];
            cube[1][1][1][0] = arena_current.e_[Idx110];
            cube[0][0][0][1] = arena_freezeout.e_[Idx001];
            cube[0][0][1][1] = arena_freezeout.e_[Idx011];
            cube[0][1][0][1] = arena_freezeout.e_[Idx101];
            cube[0][1][1][1] = arena_freezeout.e_[Idx111];
            cube[1][0][0][1] = arena_current.e_[Idx001];
            cube[1][0][1][1] = arena_current.e_[Idx011];
            cube[1][1][0][1] = arena_current.e_[Idx101];
            cube[1][1][1][1] = arena_current.e_[Idx111];

            // Now, the magic will happen in the Cornelius ...
            cornelius_ptr->find_surface_4d(cube);

            // get positions of the freeze-out surface
            // and interpolating results
            for (int isurf = 0; isurf < cornelius_ptr->get_Nelements();
                 isurf++) {
                // surface normal vector d^3 \sigma_\mu
                double FULLSU[4];
                for (int ii = 0; ii < 4; ii++)
                    FULLSU[ii] = cornelius_ptr->get_normal_elem(isurf, ii);

                // check the size of the surface normal vector
                if (std::abs(FULLSU[0]) > (DX * DY * DETA + 0.01)) {
                    music_message << "problem: volume in tau direction "
                                  << std::abs(FULLSU[0])
                                  << "  > DX*DY*DETA = " << DX * DY * DETA;
                    music_message.flush("warning");
                }
                if (std::abs(FULLSU[1]) > (DTAU * DY * DETA + 0.01)) {
                    music_message << "problem: volume in x direction "
                                  << std::abs(FULLSU[1])
                                  << "  > DTAU*DY*DETA = " << DTAU * DY * DETA;
                    music_message.flush("warning");
                }
                if (std::abs(FULLSU[2]) > (DX * DTAU * DETA + 0.01)) {
                    music_message << "problem: volume in y direction "
                                  << std::abs(FULLSU[2])
                                  << "  > DX*DTAU*DETA = " << DX * DTAU * DETA;
                    music_message.flush("warning");
                }
                if (std::abs(FULLSU[3]) > (DX * DY * DTAU + 0.01)) {
                    music_message << "problem: volume in eta direction "
                                  << std::abs(FULLSU[3])
                                  << "  > DX*DY*DTAU = " << DX * DY * DTAU;
                    music_message.flush("warning");
                }

                // position of the freeze-out fluid cell
                for (int ii = 0; ii < 4; ii++) {
                    x_fraction[1][ii] =
                        cornelius_ptr->get_centroid_elem(isurf, ii);
                    x_fraction[0][ii] = lattice_spacing[ii] - x_fraction[1][ii];
                }
                const double tau_center = tau - DTAU + x_fraction[1][0];
                const double x_center = x + x_fraction[1][1];
                const double y_center = y + x_fraction[1][2];
                const double eta_center = eta + x_fraction[1][3];

                // perform 4-d linear interpolation for all fluid quantities
                for (int ii = 0; ii < 2; ii++)
                    for (int jj = 0; jj < 2; jj++)
                        for (int kk = 0; kk < 2; kk++) {
                            int fieldIdx = arena_current.getFieldIdx(
                                ix + ii * fac_x, iy + jj * fac_y,
                                ieta + kk * fac_eta);
                            fluid_cube[0][ii][jj][kk] =
                                (arena_freezeout.getCell(fieldIdx));
                            fluid_cube[1][ii][jj][kk] =
                                arena_current.getCell(fieldIdx);

                            if (!DATA.output_vorticity) continue;

                            // compute the vorticity tensors
                            Cell_aux aux_tmp;
                            double eta_local = eta + kk * DETA;
                            u_derivative_helper.compute_vorticity_shell(
                                tau, arena_prev, arena_current,
                                ieta + kk * fac_eta, ix + ii * fac_x,
                                iy + jj * fac_y, fieldIdx, eta_local,
                                aux_tmp.omega_kSP, aux_tmp.omega_k,
                                aux_tmp.omega_th, aux_tmp.omega_T,
                                aux_tmp.sigma_th, aux_tmp.DbetaMu);
                            fluid_aux_cube[1][ii][jj][kk] = aux_tmp;
                            u_derivative_helper.compute_vorticity_shell(
                                tau - DTAU, arena_freezeout_prev,
                                arena_freezeout, ieta + kk * fac_eta,
                                ix + ii * fac_x, iy + jj * fac_y, fieldIdx,
                                eta_local, aux_tmp.omega_kSP, aux_tmp.omega_k,
                                aux_tmp.omega_th, aux_tmp.omega_T,
                                aux_tmp.sigma_th, aux_tmp.DbetaMu);
                            fluid_aux_cube[0][ii][jj][kk] = aux_tmp;
                        }
                auto fluid_center = four_dimension_linear_interpolation(
                    lattice_spacing, x_fraction, fluid_cube);
                Cell_aux fluid_aux_center;
                if (DATA.output_vorticity) {
                    fluid_aux_center = four_dimension_linear_interpolation(
                        lattice_spacing, x_fraction, fluid_aux_cube);
                }

                // reconstruct q^\tau from the transverality criteria
                FlowVec u_flow = fluid_center.u;
                double q_mu[4] = {
                    fluid_center.Wmunu[10], fluid_center.Wmunu[11],
                    fluid_center.Wmunu[12], fluid_center.Wmunu[13]};
                double q_regulated[4] = {0.0, 0.0, 0.0, 0.0};
                regulate_qmu(u_flow, q_mu, q_regulated);
                fluid_center.Wmunu[10] = q_regulated[0];
                fluid_center.Wmunu[11] = q_regulated[1];
                fluid_center.Wmunu[12] = q_regulated[2];
                fluid_center.Wmunu[13] = q_regulated[3];

                // regulate Wmunu according to transversality and traceless
                double Wmunu_input[4][4];
                double Wmunu_regulated[4][4];
                Wmunu_input[0][0] = fluid_center.Wmunu[0];
                Wmunu_input[0][1] = Wmunu_input[1][0] = fluid_center.Wmunu[1];
                Wmunu_input[0][2] = Wmunu_input[2][0] = fluid_center.Wmunu[2];
                Wmunu_input[0][3] = Wmunu_input[3][0] = fluid_center.Wmunu[3];
                Wmunu_input[1][1] = fluid_center.Wmunu[4];
                Wmunu_input[1][2] = Wmunu_input[2][1] = fluid_center.Wmunu[5];
                Wmunu_input[1][3] = Wmunu_input[3][1] = fluid_center.Wmunu[6];
                Wmunu_input[2][2] = fluid_center.Wmunu[7];
                Wmunu_input[2][3] = Wmunu_input[3][2] = fluid_center.Wmunu[8];
                Wmunu_input[3][3] = fluid_center.Wmunu[9];
                regulate_Wmunu(u_flow, Wmunu_input, Wmunu_regulated);
                fluid_center.Wmunu[0] = Wmunu_regulated[0][0];
                fluid_center.Wmunu[1] = Wmunu_regulated[0][1];
                fluid_center.Wmunu[2] = Wmunu_regulated[0][2];
                fluid_center.Wmunu[3] = Wmunu_regulated[0][3];
                fluid_center.Wmunu[4] = Wmunu_regulated[1][1];
                fluid_center.Wmunu[5] = Wmunu_regulated[1][2];
                fluid_center.Wmunu[6] = Wmunu_regulated[1][3];
                fluid_center.Wmunu[7] = Wmunu_regulated[2][2];
                fluid_center.Wmunu[8] = Wmunu_regulated[2][3];
                fluid_center.Wmunu[9] = Wmunu_regulated[3][3];

                // 4-dimension interpolation done
                const double TFO = eos.get_temperature(
                    epsFO, fluid_center.rhob, fluid_center.rhoq,
                    fluid_center.rhos);
                if (TFO < 0) {
                    music_message << "TFO=" << TFO << "<0. ERROR. exiting.";
                    music_message.flush("error");
                    exit(1);
                }
                // T > 0 for e_FO > 0; the floor keeps the divisions below
                // finite
                const double TFOdiv = std::max(TFO, Util::tiny_normal);
                const double muB = eos.get_muB(
                    epsFO, fluid_center.rhob, fluid_center.rhoq,
                    fluid_center.rhos);
                const double muS = eos.get_muS(
                    epsFO, fluid_center.rhob, fluid_center.rhoq,
                    fluid_center.rhos);
                const double muQ = eos.get_muQ(
                    epsFO, fluid_center.rhob, fluid_center.rhoq,
                    fluid_center.rhos);

                const double pressure = eos.get_pressure(
                    epsFO, fluid_center.rhob, fluid_center.rhoq,
                    fluid_center.rhos);
                const double eps_plus_p_over_T_FO = (epsFO + pressure) / TFOdiv;

                // finally output results !!!!
                if (surface_in_binary) {
                    const int FOsize = 36 + DATA.output_vorticity * (24 + 14);
                    std::vector<float> FOarray(FOsize, 0.0);
                    FOarray[0] = static_cast<float>(tau_center);
                    FOarray[1] = static_cast<float>(x_center);
                    FOarray[2] = static_cast<float>(y_center);
                    FOarray[3] = static_cast<float>(eta_center);
                    for (int ii = 0; ii < 4; ii++)
                        FOarray[4 + ii] = static_cast<float>(FULLSU[ii]);
                    for (int ii = 0; ii < 4; ii++)
                        FOarray[8 + ii] =
                            static_cast<float>(fluid_center.u[ii]);
                    FOarray[12] = static_cast<float>(epsFO);
                    FOarray[13] = static_cast<float>(TFO);
                    FOarray[14] = static_cast<float>(muB);
                    FOarray[15] = static_cast<float>(muS);
                    FOarray[16] = static_cast<float>(muQ);
                    FOarray[17] = static_cast<float>(eps_plus_p_over_T_FO);
                    for (int ii = 0; ii < 10; ii++)
                        FOarray[18 + ii] =
                            static_cast<float>(fluid_center.Wmunu[ii]);
                    FOarray[28] = fluid_center.pi_b;
                    FOarray[29] = fluid_center.rhob;

                    FOarray[30] = fluid_center.rhoq;
                    FOarray[31] = fluid_center.rhos;

                    for (int ii = 0; ii < 4; ii++)
                        FOarray[32 + ii] =
                            static_cast<float>(fluid_center.Wmunu[10 + ii]);

                    if (DATA.output_vorticity) {
                        for (int ii = 0; ii < 6; ii++) {
                            // no minus sign because its definition is
                            // opposite to the kinetic vorticity
                            FOarray[36 + ii] =
                                fluid_aux_center.omega_kSP[ii] / TFOdiv;
                            // the extra minus sign is from metric
                            // output quantities for g = (1, -1, -1, -1)
                            FOarray[42 + ii] =
                                -fluid_aux_center.omega_k[ii] / TFOdiv;
                            FOarray[48 + ii] = -fluid_aux_center.omega_th[ii];
                            FOarray[54 + ii] =
                                (-fluid_aux_center.omega_T[ii] / TFOdiv
                                 / TFOdiv);
                        }
                        // the extra minus sign is from metric
                        // output quantities for g = (1, -1, -1, -1)
                        for (int ii = 0; ii < 10; ii++)
                            FOarray[60 + ii] = -fluid_aux_center.sigma_th[ii];
                        for (int ii = 0; ii < 4; ii++)
                            FOarray[70 + ii] = -fluid_aux_center.DbetaMu[ii];
                    }
                    for (int i = 0; i < FOsize; i++)
                        s_file.write((char *)&(FOarray[i]), sizeof(float));
                } else {
                    s_file << std::scientific << std::setprecision(10)
                           << tau_center << " " << x_center << " " << y_center
                           << " " << eta_center << " " << FULLSU[0] << " "
                           << FULLSU[1] << " " << FULLSU[2] << " " << FULLSU[3]
                           << " " << fluid_center.u[0] << " "
                           << fluid_center.u[1] << " " << fluid_center.u[2]
                           << " " << fluid_center.u[3] << " " << epsFO << " "
                           << TFO << " " << muB << " " << muS << " " << muQ
                           << " " << eps_plus_p_over_T_FO << " ";
                    for (int ii = 0; ii < 10; ii++)
                        s_file << std::scientific << std::setprecision(10)
                               << fluid_center.Wmunu[ii] << " ";
                    if (DATA.turn_on_bulk) s_file << fluid_center.pi_b << " ";
                    if (DATA.turn_on_rhob) s_file << fluid_center.rhob << " ";
                    if (DATA.turn_on_diff)
                        for (int ii = 10; ii < 14; ii++)
                            s_file << std::scientific << std::setprecision(10)
                                   << fluid_center.Wmunu[ii] << " ";
                    s_file << std::endl;
                }
                double u_dot_dsigma =
                    tau_center
                    * (FULLSU[0] * fluid_center.u[0]
                       + FULLSU[1] * fluid_center.u[1]
                       + FULLSU[2] * fluid_center.u[2]
                       + FULLSU[3] * fluid_center.u[3] / tau_center);
                if (u_dot_dsigma > 0.) {
                    // only count the time-like contribution
                    FO_nBvsEta_[ieta] += u_dot_dsigma * fluid_center.rhob;
                    FO_nQvsEta_[ieta] += u_dot_dsigma * fluid_center.rhoq;
                    FO_nSvsEta_[ieta] += u_dot_dsigma * fluid_center.rhos;
                }
            }
        }
    }
    s_file.close();

    // clean up
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2; j++) {
            for (int k = 0; k < 2; k++) {
                delete[] cube[i][j][k];
                delete[] fluid_cube[i][j][k];
                delete[] fluid_aux_cube[i][j][k];
            }
            delete[] cube[i][j];
            delete[] fluid_cube[i][j];
            delete[] fluid_aux_cube[i][j];
        }
        delete[] cube[i];
        delete[] fluid_cube[i];
        delete[] fluid_aux_cube[i];
    }
    delete[] cube;
    delete[] fluid_cube;
    delete[] fluid_aux_cube;
    if (hitGridBoundary) return (-1);
    return (intersections);
}

// Cornelius freeze out (C. Shen, 11/2014)
int Evolve::FreezeOut_equal_tau_Surface(double tau, Fields &arena_current) {
    // this function freeze-out fluid cells between epsFO and epsFO_low
    // on an equal time hyper-surface at the first time step
    // this function will be trigged if freezeout_lowtemp_flag is set
    const int neta = arena_current.nEta();
    const int fac_eta = 1;

    for (unsigned int i_freezesurf = 0; i_freezesurf < epsFO_list.size();
         i_freezesurf++) {
        double epsFO = epsFO_list[i_freezesurf] / hbarc;
        if (!DATA.boost_invariant) {
#pragma omp parallel for
            for (int ieta = 0; ieta < neta - fac_eta; ieta += fac_eta) {
                int thread_id = omp_get_thread_num();
                FreezeOut_equal_tau_Surface_XY(
                    tau, ieta, arena_current, thread_id, epsFO);
            }
        } else {
            FreezeOut_equal_tau_Surface_XY(tau, 0, arena_current, 0, epsFO);
        }
    }
    return (0);
}

double Evolve::equalTauSurfaceElement(const InitData &DATA) {
    // d^3 sigma is per unit rapidity in a boost-invariant run, as in
    // FindFreezeOutSurface_boostinvariant_Cornelius (delta_eta is a
    // placeholder there: read_in_parameters sets it to 0.1)
    const double DETA = (DATA.boost_invariant ? 1.0 : DATA.delta_eta);
    return (DATA.fac_x * DATA.delta_x * DATA.fac_y * DATA.delta_y * DETA);
}

void Evolve::FreezeOut_equal_tau_Surface_XY(
    double tau, int ieta, Fields &arena_current, int thread_id, double epsFO) {
    const bool surface_in_binary = DATA.freeze_surface_in_binary;
    const double epsFO_low = DATA.epsFO_low / hbarc;  // 1/fm^4

    const int nx = arena_current.nX();
    const int ny = arena_current.nY();

    std::stringstream strs_name;
    if (!DATA.boost_invariant) {
        strs_name << "surface_eps_" << std::setprecision(4) << epsFO * hbarc
                  << "_" << thread_id << ".dat";
    } else {
        strs_name << "surface_eps_" << std::setprecision(4) << epsFO * hbarc
                  << ".dat";
    }
    std::ofstream s_file;
    std::ios_base::openmode modes;

    modes = std::ios::out | std::ios::app;
    if (surface_in_binary) {
        modes = modes | std::ios::binary;
    }

    s_file.open(strs_name.str().c_str(), modes);

    const int fac_x = DATA.fac_x;
    const int fac_y = DATA.fac_y;

    // surface normal vector d^3 \sigma_\mu
    const double FULLSU[] = {equalTauSurfaceElement(DATA), 0.0, 0.0, 0.0};

    double eta = DATA.etaAt(ieta);
    for (int ix = 0; ix < nx - fac_x; ix += fac_x) {
        double x = DATA.xAt(ix);
        for (int iy = 0; iy < ny - fac_y; iy += fac_y) {
            double y = DATA.yAt(iy);

            int fieldIdx = arena_current.getFieldIdx(ix, iy, ieta);

            // judge intersection
            if (arena_current.e_[fieldIdx] > epsFO) continue;
            if (arena_current.e_[fieldIdx] < epsFO_low) continue;

            // get positions of the freeze-out surface
            const double tau_center = tau;
            const double x_center = x;
            const double y_center = y;
            const double eta_center = eta;

            // flow velocity
            const double ux_center = arena_current.u_[1][fieldIdx];
            const double uy_center = arena_current.u_[2][fieldIdx];
            const double ueta_center =
                arena_current.u_[3][fieldIdx];  // u^eta/tau
            // reconstruct u^tau from u^i
            const double utau_center = sqrt(
                1. + ux_center * ux_center + uy_center * uy_center
                + ueta_center * ueta_center);

            // densities
            const double rhob_center = arena_current.rhob_[fieldIdx];
            const double rhoq_center = arena_current.rhoq_[fieldIdx];
            const double rhos_center = arena_current.rhos_[fieldIdx];

            // baryon diffusion current
            double qtau_center = arena_current.Wmunu_[10][fieldIdx];
            double qx_center = arena_current.Wmunu_[11][fieldIdx];
            double qy_center = arena_current.Wmunu_[12][fieldIdx];
            double qeta_center = arena_current.Wmunu_[13][fieldIdx];

            // reconstruct q^\tau from the transverality criteria
            FlowVec u_flow = {utau_center, ux_center, uy_center, ueta_center};
            double q_mu[4] = {qtau_center, qx_center, qy_center, qeta_center};
            double q_regulated[4] = {0.0, 0.0, 0.0, 0.0};
            regulate_qmu(u_flow, q_mu, q_regulated);
            qtau_center = q_regulated[0];
            qx_center = q_regulated[1];
            qy_center = q_regulated[2];
            qeta_center = q_regulated[3];

            // bulk viscous pressure pi_b
            const double pi_b_center = arena_current.piBulk_[fieldIdx];

            // shear viscous tensor
            double Wtautau_center = arena_current.Wmunu_[0][fieldIdx];
            double Wtaux_center = arena_current.Wmunu_[1][fieldIdx];
            double Wtauy_center = arena_current.Wmunu_[2][fieldIdx];
            double Wtaueta_center = arena_current.Wmunu_[3][fieldIdx];
            double Wxx_center = arena_current.Wmunu_[4][fieldIdx];
            double Wxy_center = arena_current.Wmunu_[5][fieldIdx];
            double Wxeta_center = arena_current.Wmunu_[6][fieldIdx];
            double Wyy_center = arena_current.Wmunu_[7][fieldIdx];
            double Wyeta_center = arena_current.Wmunu_[8][fieldIdx];
            double Wetaeta_center = arena_current.Wmunu_[9][fieldIdx];
            // regulate Wmunu according to transversality and traceless
            double Wmunu_input[4][4];
            double Wmunu_regulated[4][4];
            Wmunu_input[0][0] = Wtautau_center;
            Wmunu_input[0][1] = Wmunu_input[1][0] = Wtaux_center;
            Wmunu_input[0][2] = Wmunu_input[2][0] = Wtauy_center;
            Wmunu_input[0][3] = Wmunu_input[3][0] = Wtaueta_center;
            Wmunu_input[1][1] = Wxx_center;
            Wmunu_input[1][2] = Wmunu_input[2][1] = Wxy_center;
            Wmunu_input[1][3] = Wmunu_input[3][1] = Wxeta_center;
            Wmunu_input[2][2] = Wyy_center;
            Wmunu_input[2][3] = Wmunu_input[3][2] = Wyeta_center;
            Wmunu_input[3][3] = Wetaeta_center;
            regulate_Wmunu(u_flow, Wmunu_input, Wmunu_regulated);
            Wtautau_center = Wmunu_regulated[0][0];
            Wtaux_center = Wmunu_regulated[0][1];
            Wtauy_center = Wmunu_regulated[0][2];
            Wtaueta_center = Wmunu_regulated[0][3];
            Wxx_center = Wmunu_regulated[1][1];
            Wxy_center = Wmunu_regulated[1][2];
            Wxeta_center = Wmunu_regulated[1][3];
            Wyy_center = Wmunu_regulated[2][2];
            Wyeta_center = Wmunu_regulated[2][3];
            Wetaeta_center = Wmunu_regulated[3][3];

            Cell_aux fluid_aux_center;

            // get other thermodynamical quantities
            double e_local = arena_current.e_[fieldIdx];
            double T_local = eos.get_temperature(
                e_local, rhob_center, rhoq_center, rhos_center);
            if (T_local < 0) {
                music_message << "Evolve::FreezeOut_equal_tau_Surface: "
                              << "T_local = " << T_local
                              << " <0. ERROR. exiting.";
                music_message.flush("error");
                exit(1);
            }
            // T = 0 in empty cells: the floor keeps the divisions finite
            const double T_div = std::max(T_local, Util::tiny_normal);
            double muB_local =
                eos.get_muB(e_local, rhob_center, rhoq_center, rhos_center);
            double muS_local =
                eos.get_muS(e_local, rhob_center, rhoq_center, rhos_center);
            double muQ_local =
                eos.get_muQ(e_local, rhob_center, rhoq_center, rhos_center);

            double pressure = eos.get_pressure(
                e_local, rhob_center, rhoq_center, rhos_center);
            double eps_plus_p_over_T = (e_local + pressure) / T_div;

            // finally output results
            if (surface_in_binary) {
                const int FOsize = 36 + DATA.output_vorticity * (24 + 14);
                std::vector<float> FOarray(FOsize, 0);
                FOarray[0] = static_cast<float>(tau_center);
                FOarray[1] = static_cast<float>(x_center);
                FOarray[2] = static_cast<float>(y_center);
                FOarray[3] = static_cast<float>(eta_center);
                FOarray[4] = static_cast<float>(FULLSU[0]);
                FOarray[5] = static_cast<float>(FULLSU[1]);
                FOarray[6] = static_cast<float>(FULLSU[2]);
                FOarray[7] = static_cast<float>(FULLSU[3]);
                FOarray[8] = static_cast<float>(utau_center);
                FOarray[9] = static_cast<float>(ux_center);
                FOarray[10] = static_cast<float>(uy_center);
                FOarray[11] = static_cast<float>(ueta_center);
                FOarray[12] = static_cast<float>(e_local);
                FOarray[13] = static_cast<float>(T_local);
                FOarray[14] = static_cast<float>(muB_local);
                FOarray[15] = static_cast<float>(muS_local);
                FOarray[16] = static_cast<float>(muQ_local);
                FOarray[17] = static_cast<float>(eps_plus_p_over_T);
                FOarray[18] = static_cast<float>(Wtautau_center);
                FOarray[19] = static_cast<float>(Wtaux_center);
                FOarray[20] = static_cast<float>(Wtauy_center);
                FOarray[21] = static_cast<float>(Wtaueta_center);
                FOarray[22] = static_cast<float>(Wxx_center);
                FOarray[23] = static_cast<float>(Wxy_center);
                FOarray[24] = static_cast<float>(Wxeta_center);
                FOarray[25] = static_cast<float>(Wyy_center);
                FOarray[26] = static_cast<float>(Wyeta_center);
                FOarray[27] = static_cast<float>(Wetaeta_center);
                FOarray[28] = static_cast<float>(pi_b_center);
                FOarray[29] = static_cast<float>(rhob_center);
                FOarray[30] = static_cast<float>(rhoq_center);
                FOarray[31] = static_cast<float>(rhos_center);
                FOarray[32] = static_cast<float>(qtau_center);
                FOarray[33] = static_cast<float>(qx_center);
                FOarray[34] = static_cast<float>(qy_center);
                FOarray[35] = static_cast<float>(qeta_center);
                if (DATA.output_vorticity) {
                    for (int ii = 0; ii < 6; ii++) {
                        // no minus sign because its definition is opposite to
                        // the kinetic vorticity
                        FOarray[36 + ii] =
                            fluid_aux_center.omega_kSP[ii] / T_div;
                        // the extra minus sign is from metric
                        // output quantities for g = (1, -1, -1, -1)
                        FOarray[42 + ii] =
                            -fluid_aux_center.omega_k[ii] / T_div;
                        FOarray[48 + ii] = -fluid_aux_center.omega_th[ii];
                        FOarray[54 + ii] =
                            (-fluid_aux_center.omega_T[ii] / T_div / T_div);
                    }
                    // the extra minus sign is from metric
                    // output quantities for g = (1, -1, -1, -1)
                    for (int ii = 0; ii < 10; ii++)
                        FOarray[60 + ii] = -fluid_aux_center.sigma_th[ii];
                    for (int ii = 0; ii < 4; ii++)
                        FOarray[70 + ii] = -fluid_aux_center.DbetaMu[ii];
                }
                for (int i = 0; i < FOsize; i++) {
                    s_file.write((char *)&(FOarray[i]), sizeof(float));
                }
            } else {
                // Not adapted to rhoq and rhos at pos 30 and 31.
                s_file << std::scientific << std::setprecision(10) << tau_center
                       << " " << x_center << " " << y_center << " "
                       << eta_center << " " << FULLSU[0] << " " << FULLSU[1]
                       << " " << FULLSU[2] << " " << FULLSU[3] << " "
                       << utau_center << " " << ux_center << " " << uy_center
                       << " " << ueta_center << " " << e_local << " " << T_local
                       << " " << muB_local << " " << muS_local << " "
                       << muQ_local << " " << eps_plus_p_over_T << " "
                       << Wtautau_center << " " << Wtaux_center << " "
                       << Wtauy_center << " " << Wtaueta_center << " "
                       << Wxx_center << " " << Wxy_center << " " << Wxeta_center
                       << " " << Wyy_center << " " << Wyeta_center << " "
                       << Wetaeta_center << " ";
                if (DATA.turn_on_bulk) s_file << pi_b_center << " ";
                if (DATA.turn_on_rhob) s_file << rhob_center << " ";
                if (DATA.turn_on_diff)
                    s_file << qtau_center << " " << qx_center << " "
                           << qy_center << " " << qeta_center << " ";
                s_file << std::endl;
            }
            FO_nBvsEta_[ieta] += FULLSU[0] * rhob_center;
            FO_nQvsEta_[ieta] += FULLSU[0] * rhoq_center;
            FO_nSvsEta_[ieta] += FULLSU[0] * rhos_center;
        }
    }
    s_file.close();
}

int Evolve::FindFreezeOutSurface_boostinvariant_Cornelius(
    double tau, Fields &arena_current, Fields &arena_freezeout) {
    const bool surface_in_binary = DATA.freeze_surface_in_binary;

    // find boost-invariant hyper-surfaces
    int n_freeze_surf = epsFO_list.size();
    int *all_frozen = new int[n_freeze_surf];
    for (int i_freezesurf = 0; i_freezesurf < n_freeze_surf; i_freezesurf++) {
        double epsFO = epsFO_list[i_freezesurf] / hbarc;

        std::stringstream strs_name;
        strs_name << "surface_eps_" << std::setprecision(4) << epsFO * hbarc
                  << ".dat";

        std::ofstream s_file;
        std::ios_base::openmode modes;

        modes = std::ios::out | std::ios::app;
        if (surface_in_binary) {
            modes = modes | std::ios::binary;
        }

        s_file.open(strs_name.str().c_str(), modes);

        const int nx = arena_current.nX();
        const int ny = arena_current.nY();
        double FULLSU[4];  // d^3 \sigma_\mu

        int intersect;
        int intersections = 0;

        int fac_x = DATA.fac_x;
        int fac_y = DATA.fac_y;

        const double DX = fac_x * DATA.delta_x;
        const double DY = fac_y * DATA.delta_y;
        const double DETA = 1.0;
        // tau distance between arena_freezeout and arena_current
        const double DTAU = freezeoutDTau_;

        double lattice_spacing[3] = {DTAU, DX, DY};
        double x_fraction[2][3];

        // initialize Cornelius (this search is serial)
        const int dim = 3;
        reserveCornelius(1);
        Cornelius *cornelius_ptr = corneliusPerThread_[0].get();
        cornelius_ptr->init(dim, epsFO, lattice_spacing);

        // initialize the hyper-cube for Cornelius
        Cell_small ***fluid_cube = new Cell_small **[2];
        double ***cube = new double **[2];
        for (int i = 0; i < 2; i++) {
            fluid_cube[i] = new Cell_small *[2];
            cube[i] = new double *[2];
            for (int j = 0; j < 2; j++) {
                fluid_cube[i][j] = new Cell_small[2];
                cube[i][j] = new double[2];
                for (int k = 0; k < 2; k++) cube[i][j][k] = 0.0;
            }
        }

        bool hitGridBoundary = false;
        for (int ix = 0; ix < nx - fac_x && !hitGridBoundary; ix += fac_x) {
            double x = DATA.xAt(ix);
            for (int iy = 0; iy < ny - fac_y; iy += fac_y) {
                double y = DATA.yAt(iy);

                int Idx00 = arena_current.getFieldIdx(ix, iy, 0);
                int Idx10 = arena_current.getFieldIdx(ix + fac_x, iy, 0);
                int Idx11 =
                    arena_current.getFieldIdx(ix + fac_x, iy + fac_y, 0);
                int Idx01 = arena_current.getFieldIdx(ix, iy + fac_y, 0);

                // judge intersection (from Bjoern)
                intersect = 1;
                if ((arena_current.e_[Idx11] - epsFO)
                        * (arena_freezeout.e_[Idx00] - epsFO)
                    > 0.)
                    if ((arena_current.e_[Idx10] - epsFO)
                            * (arena_freezeout.e_[Idx01] - epsFO)
                        > 0.)
                        if ((arena_current.e_[Idx01] - epsFO)
                                * (arena_freezeout.e_[Idx10] - epsFO)
                            > 0.)
                            if ((arena_current.e_[Idx00] - epsFO)
                                    * (arena_freezeout.e_[Idx11] - epsFO)
                                > 0.)
                                intersect = 0;
                if (intersect == 0) continue;

                if (ix == 0 || ix >= nx - 2 * fac_x || iy == 0
                    || iy >= ny - 2 * fac_y) {
                    music_message << "Freeze-out cell at the boundary! "
                                  << "The grid is too small! ix = " << ix
                                  << " iy = " << iy;
                    music_message.flush("error");
                    hitGridBoundary = true;
                    break;
                }

                // if intersect, prepare for the hyper-cube
                intersections++;
                cube[0][0][0] = arena_freezeout.e_[Idx00];
                cube[0][0][1] = arena_freezeout.e_[Idx01];
                cube[0][1][0] = arena_freezeout.e_[Idx10];
                cube[0][1][1] = arena_freezeout.e_[Idx11];
                cube[1][0][0] = arena_current.e_[Idx00];
                cube[1][0][1] = arena_current.e_[Idx01];
                cube[1][1][0] = arena_current.e_[Idx10];
                cube[1][1][1] = arena_current.e_[Idx11];

                // Now, the magic will happen in the Cornelius ...
                cornelius_ptr->find_surface_3d(cube);

                // get positions of the freeze-out surface
                // and interpolating results
                for (int isurf = 0; isurf < cornelius_ptr->get_Nelements();
                     isurf++) {
                    // surface normal vector d^3 \sigma_\mu
                    for (int ii = 0; ii < dim; ii++)
                        FULLSU[ii] = cornelius_ptr->get_normal_elem(isurf, ii);

                    FULLSU[3] = 0.0;  // rapidity direction is set to 0

                    // check the size of the surface normal vector
                    if (fabs(FULLSU[0]) > (DX * DY * DETA + 0.01)) {
                        music_message << "problem: volume in tau direction "
                                      << fabs(FULLSU[0])
                                      << "  > DX*DY*DETA = " << DX * DY * DETA;
                        music_message.flush("warning");
                    }
                    if (fabs(FULLSU[1]) > (DTAU * DY * DETA + 0.01)) {
                        music_message
                            << "problem: volume in x direction "
                            << fabs(FULLSU[1])
                            << "  > DTAU*DY*DETA = " << DTAU * DY * DETA;
                        music_message.flush("warning");
                    }
                    if (fabs(FULLSU[2]) > (DX * DTAU * DETA + 0.01)) {
                        music_message
                            << "problem: volume in y direction "
                            << fabs(FULLSU[2])
                            << "  > DX*DTAU*DETA = " << DX * DTAU * DETA;
                        music_message.flush("warning");
                    }

                    // position of the freeze-out fluid cell
                    for (int ii = 0; ii < dim; ii++) {
                        x_fraction[1][ii] =
                            (cornelius_ptr->get_centroid_elem(isurf, ii));
                        x_fraction[0][ii] =
                            (lattice_spacing[ii] - x_fraction[1][ii]);
                    }
                    const double tau_center = tau - DTAU + x_fraction[1][0];
                    const double x_center = x + x_fraction[1][1];
                    const double y_center = y + x_fraction[1][2];
                    const double eta_center = 0.0;

                    // perform 3-d linear interpolation for all fluid quantities
                    fluid_cube[0][0][0] = arena_freezeout.getCell(ix, iy, 0);
                    fluid_cube[0][0][1] =
                        arena_freezeout.getCell(ix, iy + fac_y, 0);
                    fluid_cube[0][1][0] =
                        arena_freezeout.getCell(ix + fac_x, iy, 0);
                    fluid_cube[0][1][1] =
                        arena_freezeout.getCell(ix + fac_x, iy + fac_y, 0);
                    fluid_cube[1][0][0] = arena_current.getCell(ix, iy, 0);
                    fluid_cube[1][0][1] =
                        arena_current.getCell(ix, iy + fac_y, 0);
                    fluid_cube[1][1][0] =
                        arena_current.getCell(ix + fac_x, iy, 0);
                    fluid_cube[1][1][1] =
                        arena_current.getCell(ix + fac_x, iy + fac_y, 0);
                    auto fluid_center = three_dimension_linear_interpolation(
                        lattice_spacing, x_fraction, fluid_cube);

                    // reconstruct q^\tau from the transverality criteria
                    FlowVec u_flow = fluid_center.u;
                    double q_mu[4] = {
                        fluid_center.Wmunu[10], fluid_center.Wmunu[11],
                        fluid_center.Wmunu[12], fluid_center.Wmunu[13]};
                    double q_regulated[4] = {0.0, 0.0, 0.0, 0.0};
                    regulate_qmu(u_flow, q_mu, q_regulated);
                    fluid_center.Wmunu[10] = q_regulated[0];
                    fluid_center.Wmunu[11] = q_regulated[1];
                    fluid_center.Wmunu[12] = q_regulated[2];
                    fluid_center.Wmunu[13] = q_regulated[3];

                    // regulate Wmunu according to transversality and traceless
                    double Wmunu_input[4][4];
                    double Wmunu_regulated[4][4];
                    Wmunu_input[0][0] = fluid_center.Wmunu[0];
                    Wmunu_input[0][1] = Wmunu_input[1][0] =
                        fluid_center.Wmunu[1];
                    Wmunu_input[0][2] = Wmunu_input[2][0] =
                        fluid_center.Wmunu[2];
                    Wmunu_input[0][3] = Wmunu_input[3][0] =
                        fluid_center.Wmunu[3];
                    Wmunu_input[1][1] = fluid_center.Wmunu[4];
                    Wmunu_input[1][2] = Wmunu_input[2][1] =
                        fluid_center.Wmunu[5];
                    Wmunu_input[1][3] = Wmunu_input[3][1] =
                        fluid_center.Wmunu[6];
                    Wmunu_input[2][2] = fluid_center.Wmunu[7];
                    Wmunu_input[2][3] = Wmunu_input[3][2] =
                        fluid_center.Wmunu[8];
                    Wmunu_input[3][3] = fluid_center.Wmunu[9];
                    regulate_Wmunu(u_flow, Wmunu_input, Wmunu_regulated);
                    fluid_center.Wmunu[0] = Wmunu_regulated[0][0];
                    fluid_center.Wmunu[1] = Wmunu_regulated[0][1];
                    fluid_center.Wmunu[2] = Wmunu_regulated[0][2];
                    fluid_center.Wmunu[3] = Wmunu_regulated[0][3];
                    fluid_center.Wmunu[4] = Wmunu_regulated[1][1];
                    fluid_center.Wmunu[5] = Wmunu_regulated[1][2];
                    fluid_center.Wmunu[6] = Wmunu_regulated[1][3];
                    fluid_center.Wmunu[7] = Wmunu_regulated[2][2];
                    fluid_center.Wmunu[8] = Wmunu_regulated[2][3];
                    fluid_center.Wmunu[9] = Wmunu_regulated[3][3];

                    // 3-dimension interpolation done
                    double TFO = eos.get_temperature(
                        epsFO, fluid_center.rhob, fluid_center.rhoq,
                        fluid_center.rhos);
                    double muB = eos.get_muB(
                        epsFO, fluid_center.rhob, fluid_center.rhoq,
                        fluid_center.rhos);
                    double muS = eos.get_muS(
                        epsFO, fluid_center.rhob, fluid_center.rhoq,
                        fluid_center.rhos);
                    double muQ = eos.get_muQ(
                        epsFO, fluid_center.rhob, fluid_center.rhoq,
                        fluid_center.rhos);
                    if (TFO < 0) {
                        music_message << "TFO=" << TFO << "<0. ERROR. exiting.";
                        music_message.flush("error");
                        exit(1);
                    }
                    // T > 0 for e_FO > 0; the floor keeps the divisions below
                    // finite
                    const double TFOdiv = std::max(TFO, Util::tiny_normal);

                    double pressure = eos.get_pressure(
                        epsFO, fluid_center.rhob, fluid_center.rhoq,
                        fluid_center.rhos);
                    double eps_plus_p_over_T_FO = (epsFO + pressure) / TFOdiv;

                    // finally output results !!!!
                    if (surface_in_binary) {
                        float array[36];
                        array[0] = static_cast<float>(tau_center);
                        array[1] = static_cast<float>(x_center);
                        array[2] = static_cast<float>(y_center);
                        array[3] = static_cast<float>(eta_center);
                        for (int ii = 0; ii < 4; ii++)
                            array[4 + ii] = static_cast<float>(FULLSU[ii]);
                        for (int ii = 0; ii < 4; ii++)
                            array[8 + ii] =
                                static_cast<float>(fluid_center.u[ii]);
                        array[12] = static_cast<float>(epsFO);
                        array[13] = static_cast<float>(TFO);
                        array[14] = static_cast<float>(muB);
                        array[15] = static_cast<float>(muS);
                        array[16] = static_cast<float>(muQ);
                        array[17] = static_cast<float>(eps_plus_p_over_T_FO);
                        for (int ii = 0; ii < 10; ii++)
                            array[18 + ii] =
                                static_cast<float>(fluid_center.Wmunu[ii]);
                        array[28] = fluid_center.pi_b;
                        array[29] = fluid_center.rhob;
                        array[30] = fluid_center.rhoq;
                        array[31] = fluid_center.rhos;
                        for (int ii = 0; ii < 4; ii++)
                            array[32 + ii] =
                                static_cast<float>(fluid_center.Wmunu[10 + ii]);
                        for (int i = 0; i < 36; i++)
                            s_file.write((char *)&(array[i]), sizeof(float));
                    } else {
                        // Not adapted to rhoq and rhos at pos 30 and 31.
                        s_file << std::scientific << std::setprecision(10)
                               << tau_center << " " << x_center << " "
                               << y_center << " " << eta_center << " "
                               << FULLSU[0] << " " << FULLSU[1] << " "
                               << FULLSU[2] << " " << FULLSU[3] << " "
                               << fluid_center.u[0] << " " << fluid_center.u[1]
                               << " " << fluid_center.u[2] << " "
                               << fluid_center.u[3] << " " << epsFO << " "
                               << TFO << " " << muB << " " << muS << " " << muQ
                               << " " << eps_plus_p_over_T_FO << " ";
                        for (int ii = 0; ii < 10; ii++)
                            s_file << std::scientific << std::setprecision(10)
                                   << fluid_center.Wmunu[ii] << " ";
                        if (DATA.turn_on_bulk)
                            s_file << fluid_center.pi_b << " ";
                        if (DATA.turn_on_rhob)
                            s_file << fluid_center.rhob << " ";
                        if (DATA.turn_on_diff)
                            for (int ii = 10; ii < 14; ii++)
                                s_file << std::scientific
                                       << std::setprecision(10)
                                       << fluid_center.Wmunu[ii] << " ";
                        s_file << std::endl;
                    }
                }
            }
        }

        s_file.close();

        // clean up
        for (int i = 0; i < 2; i++) {
            for (int j = 0; j < 2; j++) {
                delete[] cube[i][j];
                delete[] fluid_cube[i][j];
            }
            delete[] cube[i];
            delete[] fluid_cube[i];
        }
        delete[] cube;
        delete[] fluid_cube;

        bool unresolvedHotCells = false;
        if (!hitGridBoundary && intersections == 0
            && hotCellsRemain(arena_current, epsFO)) {
            if (hotCellsAtGridEdge(arena_current, epsFO)) {
                // the hot region has no boundary inside the grid
                music_message << "No freeze-out surface at tau = " << tau
                              << " fm/c, but cells at the grid edge are "
                              << "above e_FO = " << epsFO * hbarc
                              << " GeV/fm^3. The grid is too small!";
                music_message.flush("error");
                hitGridBoundary = true;
            } else {
                // interior hot cells missed by the sampling stride; do not
                // declare this surface frozen, keep evolving
                unresolvedHotCells = true;
                music_message << "No freeze-out surface at tau = " << tau
                              << " fm/c, but interior cells are above e_FO = "
                              << epsFO * hbarc << " GeV/fm^3 (missed by "
                              << "the freeze-out sampling stride). "
                              << "Continuing the evolution.";
                music_message.flush("warning");
            }
        }
        if (hitGridBoundary) {
            // like the 3D finder: the caller stops and main re-runs on a
            // larger grid where the initial profile allows it
            DATA.reRunHydro = true;
            delete[] all_frozen;
            return (0);
        }

        // judge whether the entire fireball is freeze-out
        all_frozen[i_freezesurf] = 0;
        if (intersections == 0 && !unresolvedHotCells) {
            all_frozen[i_freezesurf] = 1;
        }
    }

    int all_frozen_flag = 1;
    for (int ii = 0; ii < n_freeze_surf; ii++) {
        all_frozen_flag *= all_frozen[ii];
    }
    if (all_frozen_flag == 1) {
        music_message.info("All cells frozen out. Exiting.");
    }

    delete[] all_frozen;
    return (all_frozen_flag);
}

void Evolve::regulate_qmu(
    const FlowVec u, const double q[], double q_regulated[]) const {
    double u_dot_q = -u[0] * q[0] + u[1] * q[1] + u[2] * q[2] + u[3] * q[3];
    for (int i = 0; i < 4; i++) {
        q_regulated[i] = q[i] + u[i] * u_dot_q;
    }
}

void Evolve::regulate_Wmunu(
    const FlowVec u, const double Wmunu[4][4],
    double Wmunu_regulated[4][4]) const {
    const double gmunu[4][4] = {
        {-1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}};
    double u_dot_pi[4];
    double u_mu[4];
    for (int i = 0; i < 4; i++) {
        u_dot_pi[i] =
            (-u[0] * Wmunu[0][i] + u[1] * Wmunu[1][i] + u[2] * Wmunu[2][i]
             + u[3] * Wmunu[3][i]);
        u_mu[i] = gmunu[i][i] * u[i];
    }
    double tr_pi = -Wmunu[0][0] + Wmunu[1][1] + Wmunu[2][2] + Wmunu[3][3];
    double u_dot_pi_dot_u = 0.0;
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            u_dot_pi_dot_u += u_mu[i] * Wmunu[i][j] * u_mu[j];
        }
    }
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            Wmunu_regulated[i][j] =
                (Wmunu[i][j] + u[i] * u_dot_pi[j] + u[j] * u_dot_pi[i]
                 + u[i] * u[j] * u_dot_pi_dot_u
                 - 1. / 3. * (gmunu[i][j] + u[i] * u[j])
                       * (tr_pi + u_dot_pi_dot_u));
        }
    }
}

void Evolve::initialize_freezeout_surface_info() {
    if (!DATA.useEpsFO) {
        const double e_freeze = eos.get_T2e(DATA.TFO, 0.0) * Util::hbarc;
        epsFO_list.push_back(e_freeze);
        music_message << "Freeze out at a constant temperature T = " << DATA.TFO
                      << " GeV, e_fo = " << e_freeze << " GeV/fm^3";
        music_message.flush("info");
        return;
    }
    const int freeze_eps_flag = DATA.freeze_eps_flag;
    if (freeze_eps_flag == 0) {
        // constant spacing the energy density
        int n_freeze_surf = DATA.N_freeze_out;
        double freeze_max_ed = DATA.eps_freeze_max;
        double freeze_min_ed = DATA.eps_freeze_min;
        double d_epsFO =
            ((freeze_max_ed - freeze_min_ed)
             / (n_freeze_surf - 1 + Util::small_eps));
        for (int isurf = 0; isurf < n_freeze_surf; isurf++) {
            double temp_epsFO = freeze_min_ed + isurf * d_epsFO;
            epsFO_list.push_back(temp_epsFO);
        }
    } else if (freeze_eps_flag == 1) {
        // read in from a file
        std::string eps_freeze_list_filename = DATA.freeze_list_filename;
        music_message << "read in freeze out surface information from "
                      << eps_freeze_list_filename;
        music_message.flush("info");
        std::ifstream freeze_list_file(eps_freeze_list_filename.c_str());
        if (!freeze_list_file) {
            music_message << "Evolve::initialize_freezeout_surface_info: "
                          << "can not open freeze-out list file: "
                          << eps_freeze_list_filename;
            music_message.flush("error");
            exit(1);
        }
        std::string dummy;
        double temp_epsFO, dummyd;
        getline(freeze_list_file, dummy);  // get rid of the comment
        // keep every complete line, including a last line without a
        // trailing newline (checking eof() after reading dropped it)
        while (freeze_list_file >> temp_epsFO >> dummyd >> dummyd >> dummyd
               >> dummyd >> dummyd >> dummyd) {
            epsFO_list.push_back(temp_epsFO);
        }
        freeze_list_file.close();
        if (epsFO_list.empty()) {
            music_message << "Evolve::initialize_freezeout_surface_info: "
                          << "no freeze-out energy density found in "
                          << eps_freeze_list_filename;
            music_message.flush("error");
            exit(1);
        }
    } else {
        music_message << "Evolve::initialize_freezeout_surface_info: "
                      << "unrecoginze freeze_eps_flag = " << freeze_eps_flag;
        music_message.flush("error");
        exit(1);
    }
    // the list read from file can have a different length than N_freeze_out
    music_message << "In total, " << epsFO_list.size()
                  << " freeze-out surface will be generated ...";
    music_message.flush("info");
    for (unsigned int isurf = 0; isurf < epsFO_list.size(); isurf++) {
        music_message << "eps_freezeout = " << epsFO_list[isurf]
                      << " GeV/fm^3.";
        music_message.flush("info");
    }
}

Cell_small Evolve::three_dimension_linear_interpolation(
    double *lattice_spacing, double fraction[2][3], Cell_small ***cube) {
    double denorm = 1.0;
    for (int i = 0; i < 3; i++) {
        denorm *= lattice_spacing[i];
    }

    Cell_small results;
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2; j++) {
            for (int k = 0; k < 2; k++) {
                results = results
                          + (cube[i][j][k] * fraction[i][0] * fraction[j][1]
                             * fraction[k][2]);
            }
        }
    }
    results = results * (1. / denorm);
    return (results);
}

Cell_small Evolve::four_dimension_linear_interpolation(
    double *lattice_spacing, double fraction[2][4], Cell_small ****cube) {
    double denorm = 1.0;
    Cell_small results;
    for (int i = 0; i < 4; i++) {
        denorm *= lattice_spacing[i];
    }
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2; j++) {
            for (int k = 0; k < 2; k++) {
                for (int l = 0; l < 2; l++) {
                    results =
                        results
                        + (cube[i][j][k][l] * fraction[i][0] * fraction[j][1]
                           * fraction[k][2] * fraction[l][3]);
                }
            }
        }
    }
    results = results * (1. / denorm);
    return (results);
}

Cell_aux Evolve::three_dimension_linear_interpolation(
    double *lattice_spacing, double fraction[2][3], Cell_aux ***cube) {
    double denorm = 1.0;
    for (int i = 0; i < 3; i++) {
        denorm *= lattice_spacing[i];
    }

    Cell_aux results;
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2; j++) {
            for (int k = 0; k < 2; k++) {
                results = results
                          + (cube[i][j][k] * fraction[i][0] * fraction[j][1]
                             * fraction[k][2]);
            }
        }
    }
    results = results * (1. / denorm);
    return (results);
}

Cell_aux Evolve::four_dimension_linear_interpolation(
    double *lattice_spacing, double fraction[2][4], Cell_aux ****cube) {
    double denorm = 1.0;
    Cell_aux results;
    for (int i = 0; i < 4; i++) {
        denorm *= lattice_spacing[i];
    }
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2; j++) {
            for (int k = 0; k < 2; k++) {
                for (int l = 0; l < 2; l++) {
                    results =
                        results
                        + (cube[i][j][k][l] * fraction[i][0] * fraction[j][1]
                           * fraction[k][2] * fraction[l][3]);
                }
            }
        }
    }
    results = results * (1. / denorm);
    return (results);
}
