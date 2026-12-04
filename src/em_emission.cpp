#include "em_emission.h"

#include <gauss_quadrature.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

#include "eos.h"
#include "fields.h"
#include "grid_info.h"
#include "util.h"

EMEmission::EMEmission(const InitData &data) : data_(data) {
    if (data_.emission_every_N_timesteps < 1 || data_.emission_every_N_x < 1
        || data_.emission_every_N_y < 1 || data_.emission_every_N_eta < 1) {
        throw std::invalid_argument("EM emission strides must be positive.");
    }

    auto parameters = std::make_shared<ParameterReader>();
    parameters->readFromFile(data_.emission_parameter_file);
    parameters->setVal("hydro_flag", static_cast<int>(HydroReadMode::Music));
    includeViscosity_ = parameters->getVal("HydroinfoVisflag", 1) == 1.;
    tauMin_ = parameters->getVal("tau_start");
    tauMax_ = parameters->getVal("tau_end");
    if (!std::isfinite(tauMin_) || !std::isfinite(tauMax_) || tauMin_ < 0.
        || tauMax_ < tauMin_) {
        throw std::invalid_argument("Invalid EM emission proper-time window.");
    }

    if (data_.boost_invariant) {
        const double count = parameters->getVal("neta");
        const double etaMin = parameters->getVal("eta_i");
        const double etaMax = parameters->getVal("eta_f");
        if (!std::isfinite(etaMin) || !std::isfinite(etaMax) || etaMin >= etaMax
            || count < 1. || count > std::numeric_limits<int>::max()
            || std::floor(count) != count) {
            throw std::invalid_argument("Invalid EM emission eta quadrature.");
        }
        const int nEta = static_cast<int>(count);
        eta_.resize(nEta);
        etaWeight_.resize(nEta);
        gauss_quadrature(
            nEta, 1, 0., 0., etaMin, etaMax, eta_.data(), etaWeight_.data());
        // The standalone boost-invariant integrator mirrors a positive range.
        if (etaMin >= 0.) {
            for (int i = 0; i < nEta; ++i) {
                eta_.push_back(-eta_[i]);
                etaWeight_.push_back(etaWeight_[i]);
            }
        }
    }

    struct stat resultsInfo;
    if ((mkdir("results", 0777) != 0 && errno != EEXIST)
        || stat("results", &resultsInfo) != 0 || !S_ISDIR(resultsInfo.st_mode)
        || access("results", W_OK | X_OK) != 0) {
        throw std::runtime_error("Cannot write EM observables in results/.");
    }
    emission_.reset(new PhotonEmission(parameters));
}

bool EMEmission::inTimeWindow(double tau) const {
    // Use the same sampled-time cut as the standalone MUSIC integrator.
    constexpr double timeTolerance = 1e-6;  // fm/c
    return tau >= tauMin_ - timeTolerance && tau <= tauMax_ + timeTolerance;
}

bool EMEmission::needsFrame(double tau) const {
    return steps_ == 0 && inTimeWindow(tau);
}

void EMEmission::addStep(
    const Fields &fields, const EOS &eos, Cell_info &grid, double tau,
    double dt) {
    if (!inTimeWindow(tau)) {
        flushFrame();
        return;
    }
    if (steps_ == 0) {
        frameTau_ = tau;
        sampleFrame(fields, eos, grid);
    }
    // Sum the fine-step quadrature weights, including the Milne Jacobian.
    timeVolume_ += tau * dt;
    if (++steps_ == data_.emission_every_N_timesteps) flushFrame();
}

void EMEmission::sampleFrame(
    const Fields &fields, const EOS &eos, Cell_info &grid) {
    const int strideEta =
        data_.boost_invariant ? 1 : data_.emission_every_N_eta;
    const double area = data_.delta_x * data_.delta_y;
    ThermalVec thermal;
    for (int ie = 0; ie < fields.nEta();) {
        const int ne = std::min(strideEta, fields.nEta() - ie);
        const double eta =
            data_.boost_invariant ? 0. : data_.etaAt(ie + (ne - 1) / 2);
        const double dEta = data_.boost_invariant ? 1. : ne * data_.delta_eta;
        const double coshEta = std::cosh(eta);
        const double sinhEta = std::sinh(eta);
        for (int iy = 0; iy < fields.nY();) {
            const int ny = std::min(data_.emission_every_N_y, fields.nY() - iy);
            for (int ix = 0; ix < fields.nX();) {
                const int nx =
                    std::min(data_.emission_every_N_x, fields.nX() - ix);
                const int sx = ix + (nx - 1) / 2;
                const int idx = fields.getFieldIdx(
                    sx, iy + (ny - 1) / 2, ie + (ne - 1) / 2);
                ix += nx;

                const double e = fields.e_[idx];  // fm^-4
                if (e <= 0.) continue;
                eos.getThermalVariables(
                    e, fields.rhob_[idx], fields.rhoq_[idx], fields.rhos_[idx],
                    thermal);

                fluidCell_3D_new cell;
                cell.temperature = thermal[6] * Util::hbarc;  // GeV
                if (!emission_->acceptsMusicTemperature(cell.temperature))
                    continue;
                if (data_.turn_on_rhob) cell.muB = thermal[7] * Util::hbarc;

                const double enthalpy = e + thermal[2];  // fm^-4
                const double norm = std::max(enthalpy, Util::tiny_normal);
                cell.enthalpy = enthalpy * Util::hbarc;  // GeV/fm^3
                cell.cs2 = thermal[5];
                cell.ux = fields.u_[1][idx];
                cell.uy = fields.u_[2][idx];
                // MUSIC stores tau*u^eta. Convert to the Cartesian u^z.
                cell.uz =
                    fields.u_[3][idx] * coshEta + fields.u_[0][idx] * sinhEta;

                if (includeViscosity_ && data_.turn_on_shear) {
                    ShearVisVecLRF pi;
                    grid.get_LRF_shear_stress_tensor(fields, idx, eta, pi);
                    cell.pi11 = pi[0] / norm;
                    cell.pi12 = pi[1] / norm;
                    cell.pi13 = pi[2] / norm;
                    cell.pi22 = pi[3] / norm;
                    cell.pi23 = pi[4] / norm;
                }
                if (includeViscosity_ && data_.turn_on_bulk)
                    cell.bulkPi = fields.piBulk_[idx] / norm;

                samples_.push_back(
                    {cell, data_.xAt(sx), area * nx * ny * dEta});
            }
            iy += ny;
        }
        ie += ne;
    }
}

void EMEmission::flushFrame() {
    for (const auto &sample : samples_) {
        const double volume = timeVolume_ * sample.spatialVolume;  // fm^4
        if (data_.boost_invariant) {
            for (std::size_t i = 0; i < eta_.size(); ++i) {
                emission_->addMusicCell(
                    sample.cell, frameTau_, sample.x, volume * etaWeight_[i],
                    eta_[i]);
            }
        } else {
            emission_->addMusicCell(sample.cell, frameTau_, sample.x, volume);
        }
    }
    samples_.clear();
    steps_ = 0;
    timeVolume_ = 0.;
}

void EMEmission::finish() {
    flushFrame();
    emission_->outputPhotonSpvn();
    std::cout << "Wrote thermal photon and dilepton observables to results/."
              << std::endl;
}
