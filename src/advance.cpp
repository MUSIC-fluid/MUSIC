// Copyright 2011 @ Bjoern Schenke, Sangyong Jeon, and Charles Gale

#ifdef _OPENMP
#include <omp.h>
#endif

#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>
#include <memory>

#include "advance.h"
#include "cell.h"
#include "data.h"
#include "eos.h"
#include "evolve.h"
#include "reconst.h"
#include "util.h"

using Util::hbarc;
using Util::map_1d_idx_to_2d;
using Util::map_2d_idx_to_1d;

Advance::Advance(
    const EOS &eosIn, const InitData &DATA_in,
    std::shared_ptr<HydroSourceBase> hydro_source_ptr_in)
    : DATA(DATA_in),
      eos(eosIn),
      diss_helper(eosIn, DATA_in),
      minmod(DATA_in),
      reconst_helper(eos, DATA_in.echo_level, DATA_in.beastMode),
      transport_coeffs_(DATA_in) {
    hydro_source_terms_ptr = hydro_source_ptr_in;
    flag_add_hydro_source = false;
    if (hydro_source_terms_ptr) {
        if (DATA.Initial_profile == 42) {
            if (hydro_source_terms_ptr->get_number_of_sources() > 0) {
                flag_add_hydro_source = true;
            }
        } else {
            flag_add_hydro_source = true;
        }
    }
}

Advance::~Advance() {
    if (nCellUpdates_ == 0 || DATA.vacuumSkipEnergy <= 0.) return;
    music_message << "vacuum skip (e < " << DATA.vacuumSkipEnergy
                  << " GeV/fm^3): " << nCellsFrozen_ << " of " << nCellUpdates_
                  << " cell updates ("
                  << 100. * nCellsFrozen_ / std::max(1LL, nCellUpdates_)
                  << "%) and " << nFacesSkipped_ << " of " << nFaces_
                  << " faces ("
                  << 100. * nFacesSkipped_ / std::max(1LL, nFaces_)
                  << "%) skipped";
    music_message.flush("info");
}

//! the viscous update of a frozen cell: tau W^{mu nu}, tau Pi and
//! tau Pi_chem are kept in the first stage (W* tau_{n+1} = W_n tau_n), and
//! the second stage keeps the predictor, W_{n+1} = W*. Then the RK average
//! of the backward differences of tau V telescopes as in
//! stage2ViscousFixedPoint (V_{n+1} = V*), also when the cell was not
//! frozen in the first stage
void Advance::frozenViscousUpdate(
    const double tau, const int rk_flag, const Fields &arenaFieldsPrev,
    const Fields &arenaFieldsCurr, Fields &arenaFieldsNext,
    const int fieldIdx) const {
    const double tauNext = tau + DATA.delta_tau;
    const double s = tau / tauNext;
    auto update = [&](const FieldComponent &prev, const FieldComponent &curr,
                      FieldComponent &next) {
        next[fieldIdx] = (rk_flag == 0 ? s * curr[fieldIdx] : curr[fieldIdx]);
    };
    for (int k = 0; k < 14; k++)
        update(
            arenaFieldsPrev.Wmunu_[k], arenaFieldsCurr.Wmunu_[k],
            arenaFieldsNext.Wmunu_[k]);
    update(
        arenaFieldsPrev.piBulk_, arenaFieldsCurr.piBulk_,
        arenaFieldsNext.piBulk_);
    update(
        arenaFieldsPrev.piBulkChem_, arenaFieldsCurr.piBulkChem_,
        arenaFieldsNext.piBulkChem_);
}

//! the regulators of FirstRKStepW for a frozen cell, after the first stage
//! (the second keeps the predictor). Without them a cell that stays frozen
//! keeps tau W and tau Pi while its e drops. Once Pi exceeds e + P, the
//! backward difference of tau Pi u^tau u^mu in the T^{tau mu} update is
//! unstable: u^tau grows without bound at e far below the threshold, and
//! the cell turns into hot matter when it is reconstructed with a large
//! T^{tau tau}. A cell that is updated normally has W and Pi reduced to
//! almost nothing at these e, so a frozen cell gets the same
void Advance::regulateFrozenCell(
    Fields &arenaFieldsNext, const int fieldIdx, const int ieta, const int ix,
    const int iy) {
    if (DATA.Initial_profile == 0 || DATA.Initial_profile == 1) return;
    Cell_small cell = arenaFieldsNext.getCell(fieldIdx);
    QuestRevert(cell, ieta, ix, iy);
    if (DATA.turn_on_diff) QuestRevert_qmu(cell, ieta, ix, iy);
    if (DATA.FlagResumTransportCoeff) QuestRevertResummedTransCoeff(cell);
    for (int k = 0; k < 14; k++)
        arenaFieldsNext.Wmunu_[k][fieldIdx] = cell.Wmunu[k];
    arenaFieldsNext.piBulk_[fieldIdx] = cell.pi_b;
    arenaFieldsNext.piBulkChem_[fieldIdx] = cell.pi_b_chem;
}

long long Advance::markVacuum(const Fields &arena, const double tau_rk) {
    const int ncells = arena.nStorage();
    const int nx = arena.nX();
    const int ny = arena.nY();
    const int neta = arena.nEta();
    const double eVacuum = DATA.vacuumSkipEnergy / Util::hbarc;  // 1/fm^4
    vacuum_.resize(ncells);
    frozen_.assign(ncells, 0);
#pragma omp parallel for schedule(static)
    for (int idx = 0; idx < ncells; idx++) {
        vacuum_[idx] = (arena.e_[idx] < eVacuum ? 1 : 0);
    }
    if (sourceCacheValid_) {
        // a source near the cell: it is vacuum only if the energy deposited
        // in this step, |J^tau| dtau (qi_source = tau J), keeps it below the
        // threshold. A frozen cell still gets its source in FirstRKStepT,
        // so what it receives is conserved; it is only not transported
        // until the cell rises above the threshold. The ghost cells keep
        // the test on e: a face or stencil that reads one also reads the
        // edge cell it copies, with the source test
        const double dtau = DATA.delta_tau;
#pragma omp parallel for collapse(3) schedule(static)
        for (int ieta = 0; ieta < neta; ieta++)
            for (int iy = 0; iy < ny; iy++)
                for (int ix = 0; ix < nx; ix++) {
                    const int idx = arena.getFieldIdx(ix, iy, ieta);
                    const double q0 =
                        sourceCache_[ix + nx * (iy + ny * ieta)][0];
                    vacuum_[idx] =
                        (arena.e_[idx] + std::abs(q0) / tau_rk * dtau < eVacuum
                             ? 1
                             : 0);
                }
    }
    // the faces of a cell read the cells up to two away along each axis
    // (their KT stencils), the derivatives one away
    const int sx = (nx > 1), sy = (ny > 1), seta = (neta > 1);
    long long nFrozen = 0;
#pragma omp parallel for collapse(3) schedule(static) reduction(+ : nFrozen)
    for (int ieta = 0; ieta < neta; ieta++)
        for (int iy = 0; iy < ny; iy++)
            for (int ix = 0; ix < nx; ix++) {
                const int idx = arena.getFieldIdx(ix, iy, ieta);
                // a cell at the grid edge has a boundary face, which is
                // always computed (computeFaceFluxes)
                const bool atEdge =
                    ((sx && (ix == 0 || ix == nx - 1))
                     || (sy && (iy == 0 || iy == ny - 1))
                     || (seta && (ieta == 0 || ieta == neta - 1)));
                bool all = (!atEdge && vacuum_[idx] == 1);
                for (int k = 1; k <= 2 && all; k++) {
                    all =
                        (vacuum_[arena.getFieldIdxHalo(ix + k * sx, iy, ieta)]
                         && vacuum_[arena.getFieldIdxHalo(
                             ix - k * sx, iy, ieta)]
                         && vacuum_[arena.getFieldIdxHalo(
                             ix, iy + k * sy, ieta)]
                         && vacuum_[arena.getFieldIdxHalo(
                             ix, iy - k * sy, ieta)]
                         && vacuum_[arena.getFieldIdxHalo(
                             ix, iy, ieta + k * seta)]
                         && vacuum_[arena.getFieldIdxHalo(
                             ix, iy, ieta - k * seta)]);
                }
                if (all) {
                    frozen_[idx] = 1;
                    nFrozen++;
                }
            }
    // mu_B / T is read at the cells that are not frozen and at their
    // neighbours (U_derivative::MakeDSpatial). A frozen cell is not at the
    // grid edge, so its neighbours are cells of the grid; the ghost cells
    // are always filled
    needMuBOverT_.assign(ncells, 1);
#pragma omp parallel for collapse(3) schedule(static)
    for (int ieta = 0; ieta < neta; ieta++)
        for (int iy = 0; iy < ny; iy++)
            for (int ix = 0; ix < nx; ix++) {
                const int idx = arena.getFieldIdx(ix, iy, ieta);
                needMuBOverT_[idx] =
                    !(frozen_[idx]
                      && frozen_[arena.getFieldIdx(ix + sx, iy, ieta)]
                      && frozen_[arena.getFieldIdx(ix - sx, iy, ieta)]
                      && frozen_[arena.getFieldIdx(ix, iy + sy, ieta)]
                      && frozen_[arena.getFieldIdx(ix, iy - sy, ieta)]
                      && frozen_[arena.getFieldIdx(ix, iy, ieta + seta)]
                      && frozen_[arena.getFieldIdx(ix, iy, ieta - seta)]);
            }
    return (nFrozen);
}

//! this function evolves one Runge-Kutta step in tau
void Advance::AdvanceIt(
    const double tau, Fields &arenaFieldsPrev, Fields &arenaFieldsCurr,
    Fields &arenaFieldsNext, const int rk_flag, const bool currGhostsValid,
    const bool currPressureValid) {
    const int grid_neta = arenaFieldsCurr.nEta();
    const int grid_nx = arenaFieldsCurr.nX();
    const int grid_ny = arenaFieldsCurr.nY();

    if (!currGhostsValid) arenaFieldsCurr.updateGhosts();
    // in the second stage arenaFieldsPrev is the current slice of the first
    // stage, unchanged since: keep its pressure
    const std::vector<double> *pressurePrev = nullptr;
    bool pressureValid = currPressureValid;
    if (rk_flag == 1 && pressureCurrOwner_ == &arenaFieldsPrev) {
        std::swap(pressurePrev_, pressureCurr_);
        pressurePrev = &pressurePrev_;
        pressureValid = false;
    }
    if (!pressureValid) computePressure(arenaFieldsCurr, pressureCurr_);
    // vacuumSkipEnergy. While a source can still deposit energy, the
    // sources of the stage are evaluated first (sourceCache_, also read by
    // FirstRKStepT), and the cells they heat are not vacuum (markVacuum)
    const double tauStage = tau + rk_flag * DATA.delta_tau;
    const bool skipVacuum = (DATA.vacuumSkipEnergy > 0.);
    const bool sourceStage =
        (flag_add_hydro_source
         && tauStage
                <= hydro_source_terms_ptr->get_source_tau_end() + DATA.delta_tau
         && hydro_source_terms_ptr->is_active_at(tauStage));
    sourceCacheValid_ = false;
    if (skipVacuum && sourceStage) {
        computeSourceCache(tauStage, arenaFieldsCurr);
    } else if (!sourceCache_.empty()) {
        std::vector<TJbVec>().swap(sourceCache_);  // the sources are over
    }
    if (skipVacuum) {
        nCellsFrozen_ += markVacuum(arenaFieldsCurr, tauStage);
        nCellUpdates_ += static_cast<long long>(grid_nx) * grid_ny * grid_neta;
    }
    // the first stage's slice is kept for the second stage only
    pressureCurrOwner_ = (rk_flag == 0 ? &arenaFieldsCurr : nullptr);
    // mu_B / T for the derivatives of the baryon diffusion; in the second
    // stage arenaFieldsPrev is the first stage's arenaFieldsCurr, unchanged
    // since
    const bool withMuBOverT = DATA.turn_on_diff;
    // With vacuum skipping only the cells that are read are filled,
    // and the frozen cells change between the stages: no reuse then
    const std::vector<unsigned char> *needMuBOverT =
        (skipVacuum ? &needMuBOverT_ : nullptr);
    if (withMuBOverT) {
        if (rk_flag == 1 && muBOverTCurrOwner_ == &arenaFieldsPrev) {
            std::swap(muBOverTPrev_, muBOverTCurr_);
        } else {
            computeMuBOverT(arenaFieldsPrev, muBOverTPrev_, needMuBOverT);
        }
        computeMuBOverT(arenaFieldsCurr, muBOverTCurr_, needMuBOverT);
        muBOverTCurrOwner_ =
            (rk_flag == 0 && !skipVacuum ? &arenaFieldsCurr : nullptr);
    }
    // the cells are updated in slabs of eta planes: the face fluxes and
    // the W divergences of a slab are computed just before its cells, so
    // their buffers hold one slab instead of the grid. Each face is still
    // computed once (the eta faces between two slabs are carried over),
    // so the results do not depend on the slab size
    const int slabPlanes = std::max(
        1, std::min(grid_neta, kSlabCells / std::max(1, grid_nx * grid_ny)));
    for (int eta0 = 0; eta0 < grid_neta; eta0 += slabPlanes) {
        const int eta1 = std::min(grid_neta, eta0 + slabPlanes);
        computeFaceFluxes(
            tau + rk_flag * DATA.delta_tau, arenaFieldsCurr, pressureCurr_,
            faceFluxes_, skipVacuum ? &vacuum_ : nullptr, eta0, eta1);
        // the W flux divergence (viscous runs) and d_m (tau W^{m alpha}), in
        // one pass over the faces
        diss_helper.computeWDivergences(
            tau + rk_flag * DATA.delta_tau, arenaFieldsCurr, arenaFieldsPrev,
            DATA.viscosity_flag, wFluxDiv_, wSource_, eta0, eta1);
        slabEta0_ = eta0;
        arenaFieldsCurr.slabRange(eta0, eta1, slabLo_, slabSize_);

#pragma omp parallel for collapse(3) schedule(dynamic, 64)
        for (int ieta = eta0; ieta < eta1; ieta++)
            for (int iy = 0; iy < grid_ny; iy++)
                for (int ix = 0; ix < grid_nx; ix++) {
                    int fieldIdx = arenaFieldsCurr.getFieldIdx(ix, iy, ieta);
                    // the cell and its stencil are vacuum: its six faces have
                    // zero flux, so FirstRKStepT keeps tau T^{tau mu} (one
                    // reconstruction), and the viscous update is replaced by
                    // the one that keeps tau W and tau Pi
                    const bool frozenCell = (skipVacuum && frozen_[fieldIdx]);

                    double eta_s_local = DATA.etaAt(ieta);
                    double x_local = DATA.xAt(ix);
                    double y_local = DATA.yAt(iy);

                    TJbVec qiFinal = {0.};
                    FirstRKStepT(
                        tau, x_local, y_local, eta_s_local, ix, iy, ieta,
                        rk_flag, fieldIdx, arenaFieldsCurr, arenaFieldsNext,
                        arenaFieldsPrev, pressureCurr_, qiFinal, pressurePrev);

                    if (frozenCell) {
                        if (DATA.viscosity_flag) {
                            frozenViscousUpdate(
                                tau, rk_flag, arenaFieldsPrev, arenaFieldsCurr,
                                arenaFieldsNext, fieldIdx);
                            if (rk_flag == 0)
                                regulateFrozenCell(
                                    arenaFieldsNext, fieldIdx, ieta, ix, iy);
                        }
                        continue;
                    }

                    if (DATA.viscosity_flag) {
                        // arenaFieldsCurr is at tau_rk: tau_n in the first RK
                        // stage, tau_{n+1} (the predictor) in the second. The
                        // derivatives need its tau (u^tau / tau in theta, the
                        // Christoffel terms, tau delta_eta)
                        const double tau_rk = tau + rk_flag * DATA.delta_tau;
                        U_derivative u_derivative_helper(DATA, eos);
                        // the pressure of arenaFieldsCurr is in pressureCurr_;
                        // D^tau(mu_B/T) only enters the baryon diffusion
                        u_derivative_helper.MakedU(
                            tau_rk, arenaFieldsPrev, arenaFieldsCurr, fieldIdx,
                            ix, iy, ieta, &pressureCurr_, DATA.turn_on_diff,
                            withMuBOverT ? &muBOverTCurr_ : nullptr,
                            withMuBOverT ? &muBOverTPrev_ : nullptr);
                        double theta_local =
                            u_derivative_helper.calculate_expansion_rate(
                                tau_rk, arenaFieldsCurr, fieldIdx);
                        DumuVec a_local;
                        u_derivative_helper.calculate_Du_supmu(
                            tau_rk, arenaFieldsCurr, fieldIdx, a_local);

                        VelocityShearVec sigma_local;
                        u_derivative_helper.calculate_velocity_shear_tensor(
                            tau_rk, arenaFieldsCurr, fieldIdx, theta_local,
                            a_local, sigma_local);

                        VorticityVec omega_local;
                        u_derivative_helper
                            .calculate_kinetic_vorticity_with_spatial_projector(
                                tau_rk, arenaFieldsCurr, fieldIdx, a_local,
                                omega_local);

                        DmuMuBoverTVec baryon_diffusion_vector;
                        u_derivative_helper.get_DmuMuBoverTVec(
                            baryon_diffusion_vector);

                        // the spatial part of the W update depends only on
                        // arenaFieldsCurr, theta and Du: compute it once, also
                        // for the iterations of the stage-2 fixed point
                        std::array<double, 10> w_rhs = {0.};
                        diss_helper.Make_uWRHS(
                            tau_rk, arenaFieldsCurr, fieldIdx, wFluxDiv_,
                            slabSize_, fieldIdx - slabLo_, w_rhs, theta_local,
                            a_local);

                        // the W sources are evaluated at the stage's own state
                        // (arenaFieldsCurr), which the stage-2 fixed point does
                        // not change: look its thermal variables up once
                        ThermalVec thermalVec;
                        eos.getThermalVariables(
                            arenaFieldsCurr.e_[fieldIdx],
                            arenaFieldsCurr.rhob_[fieldIdx],
                            arenaFieldsCurr.rhoq_[fieldIdx],
                            arenaFieldsCurr.rhos_[fieldIdx], thermalVec);

                        const Cell_small cellCurr =
                            arenaFieldsCurr.getCell(fieldIdx);

                        FirstRKStepW(
                            tau, arenaFieldsPrev, cellCurr, arenaFieldsNext,
                            rk_flag, theta_local, a_local, sigma_local,
                            omega_local, baryon_diffusion_vector, w_rhs,
                            thermalVec, ieta, ix, iy, fieldIdx);

                        if (rk_flag == 1) {
                            stage2ViscousFixedPoint(
                                tau, arenaFieldsPrev, arenaFieldsCurr, cellCurr,
                                arenaFieldsNext, qiFinal, theta_local, a_local,
                                sigma_local, omega_local,
                                baryon_diffusion_vector, w_rhs, thermalVec,
                                ieta, ix, iy, fieldIdx);
                        }
                    }
                }
    }  // the slabs
    arenaFieldsNext.updateGhosts();
}

// The viscous part V of T^{tau alpha} (and q^tau of J^tau) enters through
// the backward difference (tau_rk + dtau) V_rk - tau_rk V_prev in
// Diss::MakeWSource. The first RK stage subtracts tau_{n+1} V_n - tau_n
// V_{n-1}, the second tau_{n+2} V* - tau_{n+1} V_n with the predictor V*,
// so the RK average telescopes only if V* = V_{n+1}; the remainder
// 1/2 tau_{n+2} (V_{n+1} - V*) drifts E, P and N_B wherever V changes
// quickly (Pi right after string deposition: 0.5% of E). The term involves
// only this cell, so V* is replaced by V_{n+1} with a local fixed point:
// shift the stage-2 result by s, reconstruct, and update W again (the
// fluxes and gradients do not depend on it), until
// s = 1/2 tau_{n+2} (V_{n+1}(s) - V*). The average then telescopes to the
// 1/2 (tau_{n+2} V_{n+1} + tau_{n+1} V_n) that
// Cell_info::check_conservation_law adds.
// The updates start as full steps, which converge in one or two steps in
// almost all cells. Where the miss grows (stiff baryon diffusion, cells
// with Pi ~ -(e + P)) the step is halved, and a cell that does not
// converge keeps the visited shift with the smallest miss (at worst s = 0,
// the predictor). A fixed number of full steps diverged in such cells, and
// a fixed under-relaxation did not converge right after string deposition;
// both made viscous string events blow up.
void Advance::stage2ViscousFixedPoint(
    const double tau, Fields &arenaFieldsPrev, Fields &arenaFieldsCurr,
    const Cell_small &cellCurrFull, Fields &arenaFieldsNext,
    const TJbVec &qiFinal, const double theta_local, const DumuVec &a_local,
    const VelocityShearVec &sigma_local, const VorticityVec &omega_local,
    const DmuMuBoverTVec &baryon_diffusion_vector,
    const std::array<double, 10> &w_rhs, const ThermalVec &thermalVec,
    const int ieta, const int ix, const int iy, const int fieldIdx) {
    const double tau_next = tau + DATA.delta_tau;
    const double tau_np2 = tau + 2. * DATA.delta_tau;
    const auto guess = arenaFieldsCurr.getCellIdeal(fieldIdx);
    // > 0, so that the scaled misses below never divide by 0
    const double scaleT = std::max(std::abs(qiFinal[0]), Util::tiny_normal);
    const double scaleJ = std::abs(qiFinal[4]) + 1e-12 * scaleT;

    auto applyShift = [&](const TJbVec &shift) {
        TJbVec qi = qiFinal;
        for (int alpha = 0; alpha < 5; alpha++) qi[alpha] -= shift[alpha];
        reconstructAndStore(
            tau_next, qi, guess, arenaFieldsNext, fieldIdx,
            pressureCurr_[fieldIdx]);
        FirstRKStepW(
            tau, arenaFieldsPrev, cellCurrFull, arenaFieldsNext, 1, theta_local,
            a_local, sigma_local, omega_local, baryon_diffusion_vector, w_rhs,
            thermalVec, ieta, ix, iy, fieldIdx);
    };

    TJbVec shift = {0.};  // the state in arenaFieldsNext has this shift
    TJbVec best = shift;
    double bestMiss = std::numeric_limits<double>::max();
    double prevMiss = std::numeric_limits<double>::max();
    double lastMiss = 0.;
    double relaxation = 1.;
    // Anderson mixing of depth 1 (a secant step on the shift) once two
    // residuals are known; plain relaxed iteration after a miss grows
    bool accelerate = true;
    bool havePrev = false;
    TJbVec prevShift = {0.};
    TJbVec prevResidual = {0.};
    for (int iter = 0; iter <= stage2MaxIterations_; iter++) {
        TJbVec target = {0.};
        double miss = 0.;
        bool converged = true;
        for (int alpha = 0; alpha < 5; alpha++) {
            target[alpha] =
                0.5 * tau_np2
                * (viscousTimeComponent(arenaFieldsNext, fieldIdx, alpha)
                   - viscousTimeComponent(arenaFieldsCurr, fieldIdx, alpha));
            const double scale = (alpha < 4 ? scaleT : scaleJ);
            const double d = std::abs(target[alpha] - shift[alpha]);
            miss += d / scale;
            if (d > stage2Tolerance_ * scale) converged = false;
        }
        lastMiss = miss;
        // also at iter 0: the state of FirstRKStepT/W is then consistent
        if (converged) return;
        if (miss < bestMiss) {
            bestMiss = miss;
            best = shift;
        }
        if (iter == stage2MaxIterations_) break;
        if (iter > 0 && miss > prevMiss) {
            relaxation *= 0.5;
            accelerate = false;
        }
        prevMiss = miss;
        TJbVec residual = {0.};
        for (int alpha = 0; alpha < 5; alpha++) {
            residual[alpha] = target[alpha] - shift[alpha];
        }
        TJbVec next = shift;
        bool mixed = false;
        if (accelerate && havePrev) {
            // gamma minimises |r_k - gamma (r_k - r_{k-1})| in the scaled
            // norm of the convergence test
            double num = 0.;
            double den = 0.;
            for (int alpha = 0; alpha < 5; alpha++) {
                const double w = 1. / (alpha < 4 ? scaleT : scaleJ);
                const double dr = (residual[alpha] - prevResidual[alpha]) * w;
                num += dr * residual[alpha] * w;
                den += dr * dr;
            }
            if (den > 0.) {
                const double gamma = num / den;
                for (int alpha = 0; alpha < 5; alpha++) {
                    next[alpha] =
                        shift[alpha] + residual[alpha]
                        - gamma
                              * ((shift[alpha] - prevShift[alpha])
                                 + (residual[alpha] - prevResidual[alpha]));
                }
                mixed = true;
            }
        }
        if (!mixed) {
            for (int alpha = 0; alpha < 5; alpha++) {
                next[alpha] = shift[alpha] + relaxation * residual[alpha];
            }
        }
        prevShift = shift;
        prevResidual = residual;
        havePrev = true;
        shift = next;
        applyShift(shift);
    }
    if (lastMiss > bestMiss) applyShift(best);
}

double Advance::viscousTimeComponent(
    const Fields &arena, const int fieldIdx, const int alpha) const {
    if (alpha == 4) return arena.Wmunu_[10][fieldIdx];  // q^tau
    double v = arena.Wmunu_[alpha][fieldIdx];           // W^{alpha tau}
    if (DATA.turn_on_bulk || DATA.turn_on_bulk_chem) {
        const double g = (alpha == 0 ? -1. : 0.);
        const double Pi = arena.piBulk_[fieldIdx] + arena.piBulkChem_[fieldIdx];
        v += Pi * (g + arena.u_[alpha][fieldIdx] * arena.u_[0][fieldIdx]);
    }
    return v;
}

void Advance::reconstructAndStore(
    const double tau_next, const TJbVec &qi, const ReconstCell &guess,
    Fields &arenaFieldsNext, const int fieldIdx, const double pressureGuess) {
    auto grid_rk_t = reconst_helper.ReconstIt_shell(
        tau_next, qi, guess, nullptr, pressureGuess);
    arenaFieldsNext.e_[fieldIdx] = grid_rk_t.e;
    arenaFieldsNext.rhob_[fieldIdx] = grid_rk_t.rhob;
    arenaFieldsNext.rhoq_[fieldIdx] = grid_rk_t.rhoq;
    arenaFieldsNext.rhos_[fieldIdx] = grid_rk_t.rhos;
    for (int ii = 0; ii < 4; ii++) {
        arenaFieldsNext.u_[ii][fieldIdx] = grid_rk_t.u[ii];
    }
}

void Advance::computeMuBOverT(
    const Fields &arena, std::vector<double> &alpha,
    const std::vector<unsigned char> *need) const {
    const int ncells = arena.nStorage();
    alpha.resize(ncells);
    // dynamic: the EoS cost differs between cells (the ideal gas solves
    // mu_B / T iteratively, slowest in the dilute cells)
#pragma omp parallel for schedule(dynamic, 512)
    for (int idx = 0; idx < ncells; idx++) {
        if (need != nullptr && (*need)[idx] == 0) continue;
        const double e = arena.e_[idx];
        const double rhob = arena.rhob_[idx];
        const double rhoq = arena.rhoq_[idx];
        const double rhos = arena.rhos_[idx];
        alpha[idx] =
            (eos.get_muB(e, rhob, rhoq, rhos)
             / std::max(
                 eos.get_temperature(e, rhob, rhoq, rhos), Util::small_eps));
    }
}

void Advance::computePressure(
    const Fields &arena, std::vector<double> &pressure) const {
    // every cell, ghost cells included, so that the stencils can read the
    // pressure past the grid edge
    const int ncells = arena.nStorage();
    pressure.resize(ncells);
    // dynamic: the EoS cost differs between cells (see computeMuBOverT)
#pragma omp parallel for schedule(dynamic, 512)
    for (int idx = 0; idx < ncells; idx++) {
        pressure[idx] = eos.get_pressure(
            arena.e_[idx], arena.rhob_[idx], arena.rhoq_[idx],
            arena.rhos_[idx]);
    }
}

/* %%%%%%%%%%%%%%%%%%%%%% First steps begins here %%%%%%%%%%%%%%%%%% */
TJbVec Advance::cellSource(
    const double tau_rk, const double x_local, const double y_local,
    const double eta_s_local, const Fields &arenaFieldsCurr,
    const int fieldIdx) {
    TJbVec qi_source = {0.0};
    EnergyFlowVec j_mu = {0};
    FlowVec u_local;
    for (int ii = 0; ii < 4; ii++)
        u_local[ii] = arenaFieldsCurr.u_[ii][fieldIdx];

    hydro_source_terms_ptr->get_hydro_energy_source(
        tau_rk, x_local, y_local, eta_s_local, u_local, j_mu);
    for (int ii = 0; ii < 4; ii++) {
        qi_source[ii] = tau_rk * j_mu[ii];
        if (isnan(qi_source[ii])) {
            music_message << "qi_source is nan. i = " << ii;
            music_message.flush("error");
            exit(1);
        }
    }

    if (DATA.turn_on_rhob) {
        qi_source[4] =
            (tau_rk
             * hydro_source_terms_ptr->get_hydro_rhob_source(
                 tau_rk, x_local, y_local, eta_s_local, u_local));
    }

    if (DATA.turn_on_QS) {
        qi_source[5] =
            (tau_rk
             * hydro_source_terms_ptr->get_hydro_rhoQ_source(
                 tau_rk, x_local, y_local, eta_s_local, u_local));
    }
    return (qi_source);
}

void Advance::computeSourceCache(const double tau_rk, const Fields &arena) {
    const int nx = arena.nX(), ny = arena.nY(), neta = arena.nEta();
    sourceCache_.resize(static_cast<size_t>(nx) * ny * neta);
#pragma omp parallel for collapse(3) schedule(dynamic, 64)
    for (int ieta = 0; ieta < neta; ieta++)
        for (int iy = 0; iy < ny; iy++)
            for (int ix = 0; ix < nx; ix++) {
                const double eta_s_local = DATA.etaAt(ieta);
                const double x_local = DATA.xAt(ix);
                const double y_local = DATA.yAt(iy);
                sourceCache_[ix + nx * (iy + ny * ieta)] = cellSource(
                    tau_rk, x_local, y_local, eta_s_local, arena,
                    arena.getFieldIdx(ix, iy, ieta));
            }
    sourceCacheValid_ = true;
}

void Advance::FirstRKStepT(
    const double tau, const double x_local, const double y_local,
    const double eta_s_local, const int ix, const int iy, const int ieta,
    const int rk_flag, const int fieldIdx, Fields &arenaFieldsCurr,
    Fields &arenaFieldsNext, Fields &arenaFieldsPrev,
    const std::vector<double> &pressureCurr, TJbVec &qiFinal,
    const std::vector<double> *pressurePrevIn) {
    // this advances the ideal part
    double tau_rk = tau + rk_flag * (DATA.delta_tau);

    auto cellPrev = arenaFieldsPrev.getCellIdeal(fieldIdx);
    auto cellCurr = arenaFieldsCurr.getCellIdeal(fieldIdx);

    // Solve partial_a T^{a mu} = -partial_a W^{a mu}
    // Update T^{mu nu}
    // MakeDelatQI gets
    //   qi = q0 if rk_flag = 0 or
    //   qi = q0 + k1 if rk_flag = 1
    // rhs[alpha] is what MakeDeltaQI outputs.
    // It is the spatial derivative part of partial_a T^{a mu}
    // (including geometric terms)
    TJbVec qi = {0};

    const double pressure = pressureCurr[fieldIdx];

    for (int alpha = 0; alpha < 7; alpha++) {
        qi[alpha] = get_TJb(cellCurr, alpha, 0, pressure) * tau_rk;
    }

    MakeDeltaQI(faceFluxes_, ix, iy, ieta - slabEta0_, qi);

    TJbVec qi_source = {0.0};

    if (sourceCacheValid_) {
        const int nx = arenaFieldsCurr.nX(), ny = arenaFieldsCurr.nY();
        qi_source = sourceCache_[ix + nx * (iy + ny * ieta)];
    } else if (flag_add_hydro_source) {
        qi_source = cellSource(
            tau_rk, x_local, y_local, eta_s_local, arenaFieldsCurr, fieldIdx);
    }

    // now MakeWSource returns partial_a W^{a mu}
    // (including geometric terms)

    TJbVec dwmn = {0.0};

    diss_helper.MakeWSourceFromDivergence(
        wSource_, slabSize_, fieldIdx - slabLo_, dwmn);

    // only the second RK stage uses the previous slice
    double pressurePrev = 0.;
    if (rk_flag == 1) {
        pressurePrev =
            (pressurePrevIn != nullptr ? (*pressurePrevIn)[fieldIdx]
                                       : eos.get_pressure(
                                             cellPrev.e, cellPrev.rhob,
                                             cellPrev.rhoq, cellPrev.rhos));
    }
    for (int alpha = 0; alpha < 7; alpha++) {
        /* dwmn is the only one with the minus sign */
        qi[alpha] -= dwmn[alpha] * (DATA.delta_tau);

        // add energy momentum and net baryon density source terms
        qi[alpha] += qi_source[alpha] * DATA.delta_tau;

        // set baryon density back to zero if viscous correction made it
        // non-zero remove/modify if rho_b!=0
        // - this is only to remove the viscous correction that
        // can make rho_b negative which we do not want.
        // if (!DATA.turn_on_rhob) {
        //    if (alpha == 4 && std::abs(qi[alpha]) > 1e-12)
        //        qi[alpha] = 0.;
        //}

        /* if rk_flag > 0, we now have q0 + k1 + k2.
         * So add q0 and multiply by 1/2 */
        qi[alpha] += rk_flag * get_TJb(cellPrev, alpha, 0, pressurePrev) * tau;
        qi[alpha] *= 1. / (1. + rk_flag);
    }

    qiFinal = qi;
    // cellCurr is the guess, with its pressure
    reconstructAndStore(
        tau + DATA.delta_tau, qi, cellCurr, arenaFieldsNext, fieldIdx,
        pressure);
}

void Advance::FirstRKStepW(
    const double tau, Fields &arenaFieldsPrev, const Cell_small &grid_c,
    Fields &arenaFieldsNext, const int rk_flag, const double theta_local,
    const DumuVec &a_local, const VelocityShearVec &sigma_local,
    const VorticityVec &omega_local,
    const DmuMuBoverTVec &baryon_diffusion_vector,
    const std::array<double, 10> &w_rhs, const ThermalVec &thermalVec,
    const int ieta, const int ix, const int iy, const int fieldIdx) {
    // grid_c: the cell of arenaFieldsCurr, copied once by the caller
    auto grid_f = arenaFieldsNext.getCellWithoutW(fieldIdx);

    const double tau_now = tau + rk_flag * DATA.delta_tau;

    // Solve partial_a (u^a W^{mu nu}) = 0
    // Update W^{mu nu}
    // mu = 4 is the baryon current qmu

    // calculate delta uWmunu
    // need to use u[0][mu], remember rk_flag = 0 here
    // with the KT flux
    // solve partial_tau (u^0 W^{kl}) = -partial_i (u^i W^{kl}
    /* Advance uWmunu */

    // w_rhs: spatial gradients for all viscous quantities (Diss::Make_uWRHS
    // at tau_now, computed by the caller)

    // the sources are evaluated at the stage's own state (the predictor in
    // the second RK stage), like theta, sigma and Du; the transport
    // coefficients of tau_n there made the scheme first order in dtau.
    // thermalVec: the thermal variables of grid_c, from the caller

    double tempf;
    double u0Prev = arenaFieldsPrev.u_[0][fieldIdx];
    if (DATA.turn_on_shear) {
        std::array<double, 5> sourceTerms = {0.};
        diss_helper.Make_uWSource(
            tau_now, grid_c, theta_local, a_local, sigma_local, omega_local,
            thermalVec, sourceTerms);
        for (int idx_1d = 4; idx_1d < 9; idx_1d++) {
            double WmunuPrev = arenaFieldsPrev.Wmunu_[idx_1d][fieldIdx];
            tempf =
                ((1. - rk_flag) * (grid_c.Wmunu[idx_1d] * grid_c.u[0])
                 + rk_flag * (WmunuPrev * u0Prev));
            tempf += sourceTerms[idx_1d - 4] * (DATA.delta_tau);
            tempf += w_rhs[idx_1d - 4];
            tempf += rk_flag * ((grid_c.Wmunu[idx_1d]) * (grid_c.u[0]));
            tempf *= 1. / (1. + rk_flag);
            grid_f.Wmunu[idx_1d] = tempf / (grid_f.u[0]);
        }
    } else {
        for (int idx_1d = 4; idx_1d < 9; idx_1d++) {
            grid_f.Wmunu[idx_1d] = 0.0;
        }
    }

    if (DATA.turn_on_bulk) {
        double piBulkPrev = arenaFieldsPrev.piBulk_[fieldIdx];
        tempf =
            ((1. - rk_flag) * (grid_c.pi_b * grid_c.u[0])
             + rk_flag * piBulkPrev * u0Prev);
        double temps = diss_helper.Make_uPiSource(
            tau_now, grid_c, theta_local, sigma_local, thermalVec);
        tempf += temps * (DATA.delta_tau);
        tempf += w_rhs[5];
        tempf += rk_flag * ((grid_c.pi_b) * (grid_c.u[0]));
        tempf *= 1. / (1. + rk_flag);
        grid_f.pi_b = tempf / (grid_f.u[0]);
    } else {
        grid_f.pi_b = 0.0;
        grid_f.pi_b_chem = 0.0;
    }

    // ---------------------------------------------------------------------
    // NEW: chemical-equilibration bulk pressure evolution (pi_b_chem)
    // ---------------------------------------------------------------------
    if (DATA.turn_on_bulk_chem) {
        double piBulkChemPrev_local = arenaFieldsPrev.piBulkChem_[fieldIdx];

        tempf =
            ((1. - rk_flag) * (grid_c.pi_b_chem * grid_c.u[0])
             + rk_flag * piBulkChemPrev_local * u0Prev);

        double temps_chem = diss_helper.Make_uPiChemSource(
            tau_now, grid_c, theta_local, sigma_local, thermalVec);

        tempf += temps_chem * (DATA.delta_tau);
        tempf += w_rhs[6];
        tempf += rk_flag * ((grid_c.pi_b_chem) * (grid_c.u[0]));
        tempf *= 1. / (1. + rk_flag);

        grid_f.pi_b_chem = tempf / (grid_f.u[0]);
    }
    // ---------------------------------------------------------------------

    // CShen: add source term for baryon diffusion
    if (DATA.turn_on_diff) {
        std::array<double, 3> sourceTerms = {0.};
        diss_helper.Make_uqSource(
            tau_now, grid_c, theta_local, a_local, sigma_local, omega_local,
            baryon_diffusion_vector, thermalVec, sourceTerms);
        for (int idx_1d = 11; idx_1d < 14; idx_1d++) {
            double WmunuPrev = arenaFieldsPrev.Wmunu_[idx_1d][fieldIdx];
            tempf =
                ((1. - rk_flag) * (grid_c.Wmunu[idx_1d] * grid_c.u[0])
                 + rk_flag * WmunuPrev * u0Prev);
            tempf += sourceTerms[idx_1d - 11] * (DATA.delta_tau);
            tempf += w_rhs[idx_1d - 4];
            tempf += rk_flag * (grid_c.Wmunu[idx_1d] * grid_c.u[0]);
            tempf *= 1. / (1. + rk_flag);

            grid_f.Wmunu[idx_1d] = tempf / (grid_f.u[0]);
        }
    } else {
        for (int idx_1d = 10; idx_1d < 14; idx_1d++) {
            grid_f.Wmunu[idx_1d] = 0.0;
        }
    }

    // re-make Wmunu[3][3] so that Wmunu[mu][nu] is traceless
    double u0sq = grid_f.u[0] * grid_f.u[0];
    grid_f.Wmunu[9] =
        ((2.
              * (grid_f.u[1] * grid_f.u[2] * grid_f.Wmunu[5]
                 + grid_f.u[1] * grid_f.u[3] * grid_f.Wmunu[6]
                 + grid_f.u[2] * grid_f.u[3] * grid_f.Wmunu[8])
          - (u0sq - grid_f.u[1] * grid_f.u[1]) * grid_f.Wmunu[4]
          - (u0sq - grid_f.u[2] * grid_f.u[2]) * grid_f.Wmunu[7])
         / std::max(u0sq - grid_f.u[3] * grid_f.u[3], 0.5));
    // u0^2 - u3^2 = 1 + u1^2 + u2^2 >= 1; rounding takes it below 1
    // (to 0 only for u0 ~ 1/sqrt(eps)), so a floor of 0.5 changes no
    // result short of that

    // make Wmunu[i][0] using the transversality
    for (int mu = 1; mu < 4; mu++) {
        tempf = 0.0;
        for (int nu = 1; nu < 4; nu++) {
            int idx_1d = map_2d_idx_to_1d(mu, nu);
            tempf += grid_f.Wmunu[idx_1d] * grid_f.u[nu];
        }
        grid_f.Wmunu[mu] = tempf / (grid_f.u[0]);
    }

    // make Wmunu[0][0]
    tempf = 0.0;
    for (int nu = 1; nu < 4; nu++) tempf += grid_f.Wmunu[nu] * grid_f.u[nu];
    grid_f.Wmunu[0] = tempf / (grid_f.u[0]);

    // make qmu[0] using transversality
    tempf = 0.0;
    for (int idx_1d = 11; idx_1d < 14; idx_1d++) {
        tempf += grid_f.Wmunu[idx_1d] * grid_f.u[idx_1d - 10];
    }
    grid_f.Wmunu[10] = DATA.turn_on_diff * tempf / (grid_f.u[0]);

    // If the energy density of the fluid element is smaller than 0.01GeV
    // reduce Wmunu using the QuestRevert algorithm
    if (DATA.Initial_profile != 0 && DATA.Initial_profile != 1) {
        QuestRevert(grid_f, ieta, ix, iy);
        if (DATA.turn_on_diff) {
            QuestRevert_qmu(grid_f, ieta, ix, iy);
        }
        if (DATA.FlagResumTransportCoeff) {
            QuestRevertResummedTransCoeff(grid_f);
        }
        if (DATA.FlagCausalityMethod) {
            solveEigenvaluesWmunu(grid_f);
            nCausalityConstraints(grid_f);
        }
    }
    for (int idx_1d = 0; idx_1d < 14; idx_1d++) {
        arenaFieldsNext.Wmunu_[idx_1d][fieldIdx] = grid_f.Wmunu[idx_1d];
    }
    arenaFieldsNext.piBulk_[fieldIdx] = grid_f.pi_b;
    arenaFieldsNext.piBulkChem_[fieldIdx] = grid_f.pi_b_chem;
}

void Advance::QuestRevertResummedTransCoeff(Cell_small &grid_pt) {
    double e_local = grid_pt.epsilon;
    double rhob = grid_pt.rhob;
    double p_local =
        eos.get_pressure(e_local, rhob, grid_pt.rhoq, grid_pt.rhos);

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
    double renorm = std::min(1., (1. - 1e-6) / r_combined);
    for (int mu = 0; mu < 10; mu++) {
        grid_pt.Wmunu[mu] = renorm * grid_pt.Wmunu[mu];
    }
    grid_pt.pi_b = renorm * grid_pt.pi_b;
}

//! this function reduce the size of shear stress tensor and bulk pressure
//! in the dilute region to stablize numerical simulations
void Advance::QuestRevert(
    Cell_small &grid_pt, const int ieta, const int ix, const int iy) {
    double eps_scale = 0.1;  // 1/fm^4
    double e_local = grid_pt.epsilon;
    double rhob = grid_pt.rhob;
    double rhoq = grid_pt.rhoq;
    double rhos = grid_pt.rhos;

    // regulation factor in the default MUSIC
    // double factor = 300.*tanh(grid_pt.epsilon/eps_scale);
    double xi = 0.05;
    double factor = 10. * DATA.quest_revert_strength
                    * (1. / (exp(-(e_local - eps_scale) / xi) + 1.)
                       - 1. / (exp(eps_scale / xi) + 1.));
    double factor_bulk = factor;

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
    double bulksize = 3. * pi_local * pi_local;

    double p_local = eos.get_pressure(e_local, rhob, rhoq, rhos);
    // eq_size and factor are >= 0 and vanish only at e = 0 (or a strength
    // of 0); the floors then give rho = inf instead of 0 / 0 or x / 0
    double eq_size =
        std::max(e_local * e_local + 3. * p_local * p_local, Util::tiny_normal);
    factor = std::max(factor, Util::tiny_normal);
    factor_bulk = factor;

    // In default MUSIC
    double rho_shear = sqrt(pisize / eq_size) / factor;
    double rho_bulk = sqrt(bulksize / eq_size) / factor_bulk;

    // Reducing the shear stress tensor
    double rho_shear_max = 0.1;
    if (std::isnan(rho_shear)) {
        for (int mu = 0; mu < 10; mu++) {
            grid_pt.Wmunu[mu] = 0.0;
        }
    } else if (rho_shear > rho_shear_max) {
        if (e_local > eps_scale && DATA.echo_level > 5) {
            music_message << "ieta = " << ieta << ", ix = " << ix
                          << ", iy = " << iy
                          << ", energy density = " << e_local * hbarc
                          << " GeV/fm^3, shear |pi/(epsilon+3*P)| = "
                          << rho_shear;
            music_message.flush("warning");
        }
        for (int mu = 0; mu < 10; mu++) {
            grid_pt.Wmunu[mu] = (rho_shear_max / rho_shear) * grid_pt.Wmunu[mu];
        }
    }

    // Reducing bulk viscous pressure
    double rho_bulk_max = 0.1;
    if (rho_bulk > rho_bulk_max) {
        if (e_local > eps_scale && DATA.echo_level > 5) {
            music_message << "ieta = " << ieta << ", ix = " << ix
                          << ", iy = " << iy
                          << ", energy density = " << e_local * hbarc
                          << " GeV/fm^3, bulk |Pi/(epsilon+3*P)| = "
                          << rho_bulk;
            music_message.flush("warning");
        }
        grid_pt.pi_b = (rho_bulk_max / rho_bulk) * grid_pt.pi_b;
    }

    // Reducing bulk_chem
    double rho_bulkChem =
        (sqrt(3. * grid_pt.pi_b_chem * grid_pt.pi_b_chem / eq_size)
         / factor_bulk);
    double rho_bulkChem_max = 0.1;
    if (rho_bulkChem > rho_bulkChem_max) {
        if (e_local > eps_scale && DATA.echo_level > 5) {
            music_message << "ieta = " << ieta << ", ix = " << ix
                          << ", iy = " << iy
                          << ", energy density = " << e_local * hbarc
                          << " GeV/fm^3, bulk_chem |Pi/(epsilon+3*P)| = "
                          << rho_bulkChem;
            music_message.flush("warning");
        }
        grid_pt.pi_b_chem =
            (rho_bulkChem_max / rho_bulkChem) * grid_pt.pi_b_chem;
    }
}

//! this function reduce the size of net baryon diffusion current
//! in the dilute region to stablize numerical simulations
void Advance::QuestRevert_qmu(
    Cell_small &grid_pt, const int ieta, const int ix, const int iy) {
    double eps_scale = 0.1;  // in 1/fm^4

    double xi = 0.05;
    double factor = 10. * DATA.quest_revert_strength
                    * (1. / (exp(-(grid_pt.epsilon - eps_scale) / xi) + 1.)
                       - 1. / (exp(eps_scale / xi) + 1.));

    double q_mu_local[4];
    for (int i = 0; i < 4; i++) {
        // copy the value from the grid
        q_mu_local[i] = grid_pt.Wmunu[10 + i];
    }

    // calculate the size of q^\mu
    double q_size = 0.0;
    for (int i = 0; i < 4; i++) {
        double gfac = (i == 0 ? -1.0 : 1.0);
        q_size += gfac * q_mu_local[i] * q_mu_local[i];
    }

    // first check the positivity of q^mu q_mu
    // (in the conversion of gmn = diag(-+++))
    if (q_size < 0.0) {
        music_message << "Advance::QuestRevert_qmu: q^mu q_mu = " << q_size
                      << " < 0!";
        music_message.flush("warning");
        music_message << "Reset it to zero!!!!";
        music_message.flush("warning");
        for (int i = 0; i < 4; i++) {
            int idx_1d = map_2d_idx_to_1d(4, i);
            grid_pt.Wmunu[idx_1d] = 0.0;
        }
    }

    // reduce the size of q^mu according to rhoB
    double e_local = grid_pt.epsilon;
    double rhob_local = grid_pt.rhob;
    // n_B = 0 or a factor of 0: rho_q = inf (q is removed) instead of x / 0
    double rho_q =
        sqrt(q_size / std::max(rhob_local * rhob_local, Util::tiny_normal))
        / std::max(factor, Util::tiny_normal);
    double rho_q_max = 0.1;
    if (rho_q > rho_q_max) {
        if (e_local > eps_scale && DATA.echo_level > 5) {
            music_message << "ieta = " << ieta << ", ix = " << ix
                          << ", iy = " << iy
                          << ", energy density = " << e_local * hbarc
                          << "GeV/fm^3"
                          << ", rhob = " << rhob_local << "1/fm^3"
                          << "-- diffusion |q/rhob| = " << rho_q;
            music_message.flush("warning");
        }
        for (int i = 0; i < 4; i++) {
            grid_pt.Wmunu[10 + i] = (rho_q_max / rho_q) * q_mu_local[i];
        }
    }
}

//! KT flux through every face of arena in the three directions
//! (see FaceFluxes). Each face is computed once, from the two cells on
//! either side and their outer neighbours (clamped at the grid edges).
void Advance::computeFaceFluxes(
    const double tau, const Fields &arena, const std::vector<double> &pressure,
    FaceFluxes &fluxes, const std::vector<unsigned char> *vacuum, int eta0,
    int eta1) {
    const int nx = arena.nX();
    const int ny = arena.nY();
    const int neta = arena.nEta();
    if (eta1 < 0) eta1 = neta;
    // a slab after the first starts with the eta faces at eta0 that the
    // previous slab computed last
    const bool carry = (eta0 > 0);
    if (carry) {
        fluxes.shiftEtaFaces(eta1 - eta0);
    } else {
        fluxes.resize(nx, ny, eta1 - eta0);
    }
    long long nSkipped = 0, nAll = 0;
    for (int direction = 1; direction <= 3; direction++) {
        const int nfx = nx + (direction == 1);
        const int nfy = ny + (direction == 2);
        const int nfeta = neta + (direction == 3);
        const int dx = (direction == 1);
        const int dy = (direction == 2);
        const int deta = (direction == 3);
        // the faces of the slab along eta
        const int fetaBegin = eta0 + (deta && carry);
        const int fetaEnd = eta1 + deta;
        nAll += static_cast<long long>(nfx) * nfy * (fetaEnd - fetaBegin);
#pragma omp parallel for collapse(3) schedule(dynamic, 64) \
    reduction(+ : nSkipped)
        for (int feta = fetaBegin; feta < fetaEnd; feta++)
            for (int fy = 0; fy < nfy; fy++)
                for (int fx = 0; fx < nfx; fx++) {
                    TJbVec flux;
                    // the four cells of the KT stencil (computeFaceFlux);
                    // the boundary faces are always computed: the
                    // outflow of Cell_info::check_conservation_law
                    // evaluates them itself
                    const int f = (dx ? fx : (dy ? fy : feta));
                    const int nf = (dx ? nfx : (dy ? nfy : nfeta));
                    if (vacuum != nullptr && f > 0 && f < nf - 1
                        && (*vacuum)[arena.getFieldIdxHalo(
                            fx - 2 * dx, fy - 2 * dy, feta - 2 * deta)]
                        && (*vacuum)[arena.getFieldIdxHalo(
                            fx - dx, fy - dy, feta - deta)]
                        && (*vacuum)[arena.getFieldIdxHalo(fx, fy, feta)]
                        && (*vacuum)[arena.getFieldIdxHalo(
                            fx + dx, fy + dy, feta + deta)]) {
                        flux.fill(0.);
                        nSkipped++;
                    } else {
                        computeFaceFlux(
                            tau, arena, pressure, direction, fx, fy, feta,
                            flux);
                    }
                    const int faceIdx =
                        fluxes.getFaceIdx(direction, fx, fy, feta - eta0);
                    for (int alpha = 0; alpha < 7; alpha++) {
                        fluxes.flux(direction, alpha, faceIdx) = flux[alpha];
                    }
                }
    }
    if (vacuum != nullptr) {
        nFaces_ += nAll;
        nFacesSkipped_ += nSkipped;
    }
}

//! KT flux through the face (fx, fy, feta) normal to direction: the face
//! between the cells with coordinate f - 1 (L) and f (R) along direction
void Advance::computeFaceFlux(
    const double tau, const Fields &arena, const std::vector<double> &pressure,
    const int direction, const int fx, const int fy, const int feta,
    TJbVec &flux) {
    const double tau_fac[4] = {0.0, tau, tau, 1.0};
    const int dx = (direction == 1);
    const int dy = (direction == 2);
    const int deta = (direction == 3);
    const int ILL =
        arena.getFieldIdxHalo(fx - 2 * dx, fy - 2 * dy, feta - 2 * deta);
    const int IL = arena.getFieldIdxHalo(fx - dx, fy - dy, feta - deta);
    const int IR = arena.getFieldIdxHalo(fx, fy, feta);
    const int IRR = arena.getFieldIdxHalo(fx + dx, fy + dy, feta + deta);
    const auto cLL = arena.getCellIdeal(ILL);
    const auto cL = arena.getCellIdeal(IL);
    const auto cR = arena.getCellIdeal(IR);
    const auto cRR = arena.getCellIdeal(IRR);

    if (DATA.face_reconstruction == 1) {
        computeFaceFluxPrimitive(tau, direction, cLL, cL, cR, cRR, flux);
        return;
    }

    // the half-way states on the left and right side of the face
    TJbVec qL = {0.};
    TJbVec qR = {0.};
    for (int alpha = 0; alpha < 7; alpha++) {
        const double gLL = tau * get_TJb(cLL, alpha, 0, pressure[ILL]);
        const double gL = tau * get_TJb(cL, alpha, 0, pressure[IL]);
        const double gR = tau * get_TJb(cR, alpha, 0, pressure[IR]);
        const double gRR = tau * get_TJb(cRR, alpha, 0, pressure[IRR]);
        const double fL = 0.5 * minmod.minmod_dx(gR, gL, gLL);
        const double fR = -0.5 * minmod.minmod_dx(gRR, gR, gL);
        qL[alpha] = gL + fL;
        qR[alpha] = gR + fR;
    }

    // reconstruct e, rhob, and u[4] for the half-way states. Each uses the
    // cell on its own side of the face as the guess (and fallback)
    // and returns the EoS at its solution, which MaxSpeed reuses
    ReconstEos eosL, eosR;
    auto gridL =
        reconst_helper.ReconstIt_shell(tau, qL, cL, &eosL, pressure[IL]);
    auto gridR =
        reconst_helper.ReconstIt_shell(tau, qR, cR, &eosR, pressure[IR]);

    double pressureL, pressureR;  // of the half-way states
    double aL, aR;
    if (eosL.valid) {
        aL = MaxSpeed(tau, direction, gridL, eosL);
        pressureL = eosL.p;
    } else {
        aL = MaxSpeed(tau, direction, gridL, pressureL);
    }
    if (eosR.valid) {
        aR = MaxSpeed(tau, direction, gridR, eosR);
        pressureR = eosR.p;
    } else {
        aR = MaxSpeed(tau, direction, gridR, pressureR);
    }
    const double a = std::max(aL, aR);
    for (int alpha = 0; alpha < 7; alpha++) {
        const double FL =
            (tau_fac[direction] * get_TJb(gridL, alpha, direction, pressureL));
        const double FR =
            (tau_fac[direction] * get_TJb(gridR, alpha, direction, pressureR));
        // KT: H_{j+1/2} = (f(u^+_{j+1/2}) + f(u^-_{j+1/2}))/2
        //                  - a_{j+1/2}(u_{j+1/2}^+ - u^-_{j+1/2})/2
        flux[alpha] = 0.5 * ((FL + FR) - a * (qR[alpha] - qL[alpha]));
    }
}

//! face_reconstruction = 1: the half-way states are limited in the
//! primitive variables e, n_B, n_Q, n_S and u^x, u^y, u^eta (with u^tau
//! from the normalisation, so any limited u^i is a valid velocity), and
//! tau T^{tau mu}, tau J^tau follow from them. minmod keeps each face value
//! between the neighbouring cells (theta <= 2), so e stays positive.
//! The flux is the same KT flux as with face_reconstruction = 0.
void Advance::computeFaceFluxPrimitive(
    const double tau, const int direction, const ReconstCell &cLL,
    const ReconstCell &cL, const ReconstCell &cR, const ReconstCell &cRR,
    TJbVec &flux) {
    const double tau_fac[4] = {0.0, tau, tau, 1.0};
    ReconstCell gridL, gridR;
    auto limit = [&](const double xLL, const double xL, const double xR,
                     const double xRR, double &faceL, double &faceR) {
        faceL = xL + 0.5 * minmod.minmod_dx(xR, xL, xLL);
        faceR = xR - 0.5 * minmod.minmod_dx(xRR, xR, xL);
    };
    limit(cLL.e, cL.e, cR.e, cRR.e, gridL.e, gridR.e);
    limit(cLL.rhob, cL.rhob, cR.rhob, cRR.rhob, gridL.rhob, gridR.rhob);
    limit(cLL.rhoq, cL.rhoq, cR.rhoq, cRR.rhoq, gridL.rhoq, gridR.rhoq);
    limit(cLL.rhos, cL.rhos, cR.rhos, cRR.rhos, gridL.rhos, gridR.rhos);
    double u2L = 0.;
    double u2R = 0.;
    for (int i = 1; i < 4; i++) {
        limit(cLL.u[i], cL.u[i], cR.u[i], cRR.u[i], gridL.u[i], gridR.u[i]);
        u2L += gridL.u[i] * gridL.u[i];
        u2R += gridR.u[i] * gridR.u[i];
    }
    gridL.u[0] = std::sqrt(1. + u2L);
    gridR.u[0] = std::sqrt(1. + u2R);

    ReconstEos eosL, eosR;
    eos.get_pressure_with_gradients_and_cs2(
        gridL.e, gridL.rhob, gridL.rhoq, gridL.rhos, eosL.p, eosL.dpde,
        eosL.dpdrhob, eosL.dpdrhoq, eosL.dpdrhos, eosL.cs2);
    eos.get_pressure_with_gradients_and_cs2(
        gridR.e, gridR.rhob, gridR.rhoq, gridR.rhos, eosR.p, eosR.dpde,
        eosR.dpdrhob, eosR.dpdrhoq, eosR.dpdrhos, eosR.cs2);
    eosL.valid = true;
    eosR.valid = true;

    const double aL = MaxSpeed(tau, direction, gridL, eosL);
    const double aR = MaxSpeed(tau, direction, gridR, eosR);
    const double a = std::max(aL, aR);
    for (int alpha = 0; alpha < 7; alpha++) {
        const double qL = tau * get_TJb(gridL, alpha, 0, eosL.p);
        const double qR = tau * get_TJb(gridR, alpha, 0, eosR.p);
        const double FL =
            (tau_fac[direction] * get_TJb(gridL, alpha, direction, eosL.p));
        const double FR =
            (tau_fac[direction] * get_TJb(gridR, alpha, direction, eosR.p));
        flux[alpha] = 0.5 * ((FL + FR) - a * (qR - qL));
    }
}

//! This function computes the rhs array. It computes the spatial
//! derivatives of T^\mu\nu using the KT algorithm, from the face fluxes
//! of computeFaceFluxes
void Advance::MakeDeltaQI(
    const FaceFluxes &fluxes, const int ix, const int iy, const int ieta,
    TJbVec &qi) {
    const double delta[4] = {0.0, DATA.delta_x, DATA.delta_y, DATA.delta_eta};

    TJbVec rhs = {0.};
    EnergyFlowVec T_eta_m = {0.};
    EnergyFlowVec T_eta_p = {0.};
    for (int direction = 1; direction <= 3; direction++) {
        const int dx = (direction == 1);
        const int dy = (direction == 2);
        const int deta = (direction == 3);
        const int Imh = fluxes.getFaceIdx(direction, ix, iy, ieta);
        const int Iph =
            fluxes.getFaceIdx(direction, ix + dx, iy + dy, ieta + deta);
        for (int alpha = 0; alpha < 7; alpha++) {
            const double Fiph = fluxes.flux(direction, alpha, Iph);
            const double Fimh = fluxes.flux(direction, alpha, Imh);
            if (direction == 3 && (alpha == 0 || alpha == 3)) {
                T_eta_m[alpha] = Fimh;
                T_eta_p[alpha] = Fiph;
            } else {
                double DFmmp = (Fimh - Fiph) / delta[direction];
                rhs[alpha] += DFmmp * (DATA.delta_tau);
            }
        }
    }

    // add longitudinal flux with discretized geometric terms
    double cosh_deta =
        cosh(delta[3] / 2.) / std::max(delta[3], Util::small_eps);
    double sinh_deta =
        sinh(delta[3] / 2.) / std::max(delta[3], Util::small_eps);
    sinh_deta = std::max(0.5, sinh_deta);
    if (DATA.boost_invariant) {
        // if the simulation is boost-invariant,
        // we directly use the limiting value at \Delta eta = 0
        // Longitudinal derivatives should be 0, we set cosh_eta = 0 here
        cosh_deta = 0.0;
        sinh_deta = 0.5;
    }
    rhs[0] +=
        (((T_eta_m[0] - T_eta_p[0]) * cosh_deta
          - (T_eta_m[3] + T_eta_p[3]) * sinh_deta)
         * DATA.delta_tau);
    rhs[3] +=
        (((T_eta_m[3] - T_eta_p[3]) * cosh_deta
          - (T_eta_m[0] + T_eta_p[0]) * sinh_deta)
         * DATA.delta_tau);

    // geometric terms
    // rhs[0] -= get_TJb(arena_current(ix, iy, ieta), 3, 3)*DATA.delta_tau;
    // rhs[3] -= get_TJb(arena_current(ix, iy, ieta), 3, 0)*DATA.delta_tau;

    for (int i = 0; i < 7; i++) {
        qi[i] += rhs[i];
    }
}

// determine the maximum signal propagation speed at the given direction
double Advance::MaxSpeed(
    const double tau, const int direc, const ReconstCell &grid_p,
    double &pressure) {
    ReconstEos eosState;
    eos.get_pressure_with_gradients_and_cs2(
        grid_p.e, grid_p.rhob, grid_p.rhoq, grid_p.rhos, eosState.p,
        eosState.dpde, eosState.dpdrhob, eosState.dpdrhoq, eosState.dpdrhos,
        eosState.cs2);
    eosState.valid = true;
    pressure = eosState.p;
    return (MaxSpeed(tau, direc, grid_p, eosState));
}

double Advance::MaxSpeed(
    const double tau, const int direc, const ReconstCell &grid_p,
    const ReconstEos &eosState) {
    double g[] = {1., 1., 1. / tau};

    double utau = grid_p.u[0];
    double utau2 = utau * utau;
    double ux = std::abs(grid_p.u[direc]);
    double ut2mux2 = utau2 - ux * ux;

    double eps = grid_p.e;
    double rhob = grid_p.rhob;
    double rhoq = grid_p.rhoq;
    double rhos = grid_p.rhos;

    const double pressure = eosState.p;
    const double dpde = eosState.dpde;
    const double dpdrhob = eosState.dpdrhob;
    const double dpdrhoq = eosState.dpdrhoq;
    const double dpdrhos = eosState.dpdrhos;
    const double vs2 = eosState.cs2;
    double num_temp_sqrt = (ut2mux2 - (ut2mux2 - 1.) * vs2) * vs2;
    double num;
    if (num_temp_sqrt >= 0) {
        num = utau * ux * (1. - vs2) + sqrt(num_temp_sqrt);
    } else {
        // double dpde = eos.get_dpde(eps, rhob);
        double h = pressure + eps;
        if (dpde < 0.001) {
            num =
                (sqrt(-(h * dpde * h * (dpde * (-1.0 + ut2mux2) - ut2mux2)))
                 - h * (-1.0 + dpde) * utau * ux);
        } else {
            fprintf(stderr, "WARNING: in MaxSpeed. \n");
            fprintf(
                stderr, "Expression under sqrt in num=%lf. \n", num_temp_sqrt);
            fprintf(stderr, "at value e=%lf. \n", eps);
            fprintf(stderr, "at value p=%lf. \n", pressure);
            fprintf(stderr, "at value h=%lf. \n", h);
            fprintf(stderr, "at value rhob=%lf. \n", rhob);
            fprintf(stderr, "at value rhoq=%lf. \n", rhoq);
            fprintf(stderr, "at value rhos=%lf. \n", rhos);
            fprintf(stderr, "at value utau=%lf. \n", utau);
            fprintf(stderr, "at value uk=%lf. \n", ux);
            fprintf(stderr, "at value vs^2=%lf. \n", vs2);
            fprintf(stderr, "at value dpde=%lf. \n", dpde);
            fprintf(stderr, "at value dpdrhob=%lf. \n", dpdrhob);
            fprintf(stderr, "at value dpdrhoq=%lf. \n", dpdrhoq);
            fprintf(stderr, "at value dpdrhos=%lf. \n", dpdrhos);
            fprintf(stderr, "MaxSpeed: exiting.\n");
            exit(1);
        }
    }
    double den = utau2 * (1. - vs2) + vs2;
    double f = num / std::max(den, Util::small_eps);
    // check for problems
    if (f < 0.0) {
        fprintf(stderr, "SpeedMax = %e\n is negative.\n", f);
        fprintf(stderr, "Can't happen.\n");
        exit(1);
    } else if (f < ux / utau) {
        if (num != 0.0) {
            if (fabs(f - ux / utau) < 0.0001) {
                f = ux / utau;
            } else {
                fprintf(stderr, "SpeedMax-v = %lf\n", f - ux / utau);
                fprintf(
                    stderr, "SpeedMax = %e\n is smaller than v = %e.\n", f,
                    ux / utau);
                fprintf(stderr, "Can't happen.\n");
                exit(1);
            }
        }
    } else if (f > 1.0) {
        fprintf(stderr, "SpeedMax = %e\n is bigger than 1.\n", f);
        fprintf(stderr, "Can't happen.\n");
        fprintf(stderr, "SpeedMax = num/den, num = %e, den = %e \n", num, den);
        fprintf(stderr, "cs2 = %e \n", vs2);
        fprintf(stderr, "at value e=%e, rhob = %e \n", eps, rhob);
        fprintf(stderr, "utau = %e, ux = %e \n", utau, ux);
        f = 1.;
        exit(1);
    }
    f *= g[direc - 1];
    return f;
}

double Advance::get_TJb(
    const ReconstCell &grid_p, const int mu, const int nu,
    const double pressure) {
    // assert(mu < 5); assert(mu > -1);
    // assert(nu < 4); assert(nu > -1);

    const double u_nu = grid_p.u[nu];

    if (mu == 4) {
        return (grid_p.rhob) * u_nu;
    } else if (mu == 5) {
        return (grid_p.rhoq) * u_nu;
    } else if (mu == 6) {
        return (grid_p.rhos) * u_nu;
    }

    double e = grid_p.e;
    double gfac = 0.0;
    double u_mu = 0.0;
    if (mu == nu) {
        u_mu = u_nu;
        gfac = 1.0;
        if (mu == 0) {
            gfac = -1.0;
        }
    } else {
        u_mu = grid_p.u[mu];
    }
    const double T_munu = (e + pressure) * u_mu * u_nu + pressure * gfac;
    return (T_munu);
}

//! Lambdas = (min, -min - max, max) of the real eigenvalues of
//! A = W^mu_nu. A u = 0 (transversality), so the eigenvalues are 0 and the
//! three roots of the cubic with the power sums tr A, tr A^2, tr A^3; they
//! are real, because on the space orthogonal to u, A is the spatial W of the
//! local rest frame, a symmetric matrix. The roots come from the
//! trigonometric form of the cubic. Written operation by operation like
//! the device twin, ViscSolver::wEigenvalues in device/device_visc.h.
void Advance::solveEigenvaluesWmunu(Cell_small &grid_pt) {
    double A[4][4];
    A[0][0] = -grid_pt.Wmunu[0];
    A[0][1] = grid_pt.Wmunu[1];
    A[0][2] = grid_pt.Wmunu[2];
    A[0][3] = grid_pt.Wmunu[3];

    A[1][0] = -grid_pt.Wmunu[1];
    A[1][1] = grid_pt.Wmunu[4];
    A[1][2] = grid_pt.Wmunu[5];
    A[1][3] = grid_pt.Wmunu[6];

    A[2][0] = -grid_pt.Wmunu[2];
    A[2][1] = grid_pt.Wmunu[5];
    A[2][2] = grid_pt.Wmunu[7];
    A[2][3] = grid_pt.Wmunu[8];

    A[3][0] = -grid_pt.Wmunu[3];
    A[3][1] = grid_pt.Wmunu[6];
    A[3][2] = grid_pt.Wmunu[8];
    A[3][3] = grid_pt.Wmunu[9];

    double t1 = 0., t2 = 0., t3 = 0.;
    for (int i = 0; i < 4; i++) {
        t1 += A[i][i];
        for (int j = 0; j < 4; j++) {
            t2 += A[i][j] * A[j][i];
            double a2 = 0.;
            for (int k = 0; k < 4; k++) a2 += A[i][k] * A[k][j];
            t3 += a2 * A[j][i];
        }
    }
    // roots m + y_k: sum y = 0, sum y^2 = 6 q, prod y = 2 r
    const double m = t1 / 3.;
    const double q = (t2 - 3. * m * m) / 6.;
    const double sumY3 = t3 - 3. * m * t2 + 6. * m * m * m;
    const double r = sumY3 / 6.;
    double roots[3] = {m, m, m};
    if (q > 0.) {
        const double sq = sqrt(q);
        // q * sq underflows to 0 only for (numerically) equal roots
        const double qsq = q * sq;
        const double c = (qsq > 0. ? std::max(-1., std::min(1., r / qsq)) : 0.);
        const double phi = acos(c) / 3.;
        const double twoPiOver3 = 2.0943951023931954923;
        roots[0] = m + 2. * sq * cos(phi);
        roots[1] = m + 2. * sq * cos(phi + twoPiOver3);
        roots[2] = m + 2. * sq * cos(phi + 2. * twoPiOver3);
    }
    // the fourth eigenvalue is 0
    double lmin = 0., lmax = 0.;
    for (int k = 0; k < 3; k++) {
        lmin = std::min(lmin, roots[k]);
        lmax = std::max(lmax, roots[k]);
    }
    grid_pt.Lambdas[0] = lmin;
    grid_pt.Lambdas[1] = -lmin - lmax;
    grid_pt.Lambdas[2] = lmax;
}

void Advance::nCausalityConstraints(Cell_small &grid_pt) {
    // check causality first, if violated, calculate alpha
    // and store them in an array. (alpha = 1 otherwise),
    // pick the min alpha between 0 and 1
    double eps = grid_pt.epsilon;
    double rhob = grid_pt.rhob;
    double cs2 = eos.get_cs2(eps, rhob, grid_pt.rhoq, grid_pt.rhos);
    double P = eos.get_pressure(eps, rhob, grid_pt.rhoq, grid_pt.rhos);
    const double enthalpy = std::max(eps + P, Util::tiny_normal);
    double transportPart_n13 =
        2. * 1. / transport_coeffs_.get_shear_relax_time_factor();
    double viscousPart1_n13 = transport_coeffs_.get_lambda_pibulkPi_coeff();
    double viscousPart2_n13 = -1. / 2. * transport_coeffs_.get_tau_pipi_coeff();
    double transportPart_n56 =
        cs2 + 4. / 3. * 1. / transport_coeffs_.get_shear_relax_time_factor()
        + 1. / transport_coeffs_.get_bulk_relax_time_factor() * (1. / 3. - cs2)
              * (1. / 3. - cs2);
    double viscousPart1_n56 =
        2. / 3. * transport_coeffs_.get_lambda_pibulkPi_coeff()
        + transport_coeffs_.get_delta_bulkPibulkPi_coeff() + cs2;
    double viscousPart2_n56 =
        transport_coeffs_.get_delta_pipi_coeff()
        + 1. / 3. * transport_coeffs_.get_tau_pipi_coeff()
        + transport_coeffs_.get_lambda_bulkPipi_coeff() * (1. / 3. - cs2) + cs2;

    double n1 = transportPart_n13 + viscousPart1_n13 * grid_pt.pi_b / enthalpy
                + viscousPart2_n13 * std::abs(grid_pt.Lambdas[0]) / enthalpy;
    double n3 = transportPart_n13 + viscousPart1_n13 * grid_pt.pi_b / enthalpy
                + viscousPart2_n13 * grid_pt.Lambdas[2] / enthalpy;
    double n5 = transportPart_n56 + viscousPart1_n56 * grid_pt.pi_b / enthalpy
                + viscousPart2_n56 * grid_pt.Lambdas[0] / enthalpy;
    double n6 = (1. - transportPart_n56)
                + (1. - viscousPart1_n56) * grid_pt.pi_b / enthalpy
                + (1. - viscousPart2_n56) * grid_pt.Lambdas[2] / enthalpy;

    double minAlp = 1;
    double alp = 1.;
    if (n1 < 0) {
        alp = -transportPart_n13 / (n1 - transportPart_n13);
        minAlp = std::max(0., std::min(minAlp, alp));
    }

    if (n3 < 0) {
        alp = -transportPart_n13 / (n3 - transportPart_n13);
        minAlp = std::max(0., std::min(minAlp, alp));
    }

    if (n5 < 0) {
        alp = -transportPart_n56 / (n5 - transportPart_n56);
        minAlp = std::max(0., std::min(minAlp, alp));
    }

    if (n6 < 0) {
        // n6 - (1 - t) < 0 for 1 - t >= 0; for 1 - t < 0 no alpha in [0, 1]
        // satisfies the constraint
        const double den6 = n6 - (1. - transportPart_n56);
        alp = (den6 < 0. ? -(1. - transportPart_n56) / den6 : 0.);
        minAlp = std::max(0., std::min(minAlp, alp));
    }

    for (double &pi : grid_pt.Wmunu) {
        pi = pi * minAlp;
    }
    grid_pt.pi_b = grid_pt.pi_b * minAlp;
}
