#include "em_emission.h"

#ifdef _OPENMP
#include <omp.h>
#else
#define omp_get_max_threads() 1
#endif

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

#ifndef MUSIC_PHOTON_DATA_DIR
#define MUSIC_PHOTON_DATA_DIR "."
#endif

namespace {

bool isFile(const std::string &path) {
    struct stat info;
    return stat(path.c_str(), &info) == 0 && S_ISREG(info.st_mode);
}

bool isDirectory(const std::string &path) {
    struct stat info;
    return stat(path.c_str(), &info) == 0 && S_ISDIR(info.st_mode);
}

}  // namespace

EMEmission::EMEmission(const InitData &data) : data_(data) {
    if (data_.emission_every_N_timesteps < 1 || data_.emission_every_N_x < 1
        || data_.emission_every_N_y < 1 || data_.emission_every_N_eta < 1) {
        throw std::invalid_argument("EM emission strides must be positive.");
    }

    // Use the photon parameter file and the rate tables in the run directory
    // if they are there, otherwise the copies in the photon package that
    // CMake downloaded. A relative parameter file is looked up in both.
    const std::string dataDir = MUSIC_PHOTON_DATA_DIR;
    std::string parameterFile = data_.emission_parameter_file;
    if (!isFile(parameterFile) && !parameterFile.empty()
        && parameterFile[0] != '/' && isFile(dataDir + "/" + parameterFile)) {
        parameterFile = dataDir + "/" + parameterFile;
    }
    if (!isFile(parameterFile)) {
        throw std::invalid_argument(
            "Cannot find the EM emission parameter file "
            + data_.emission_parameter_file + " in the run directory or in "
            + dataDir + ".");
    }
    std::string ratePath = "ph_rates/";
    if (!isDirectory(ratePath)) ratePath = dataDir + "/ph_rates/";
    if (!isDirectory(ratePath)) {
        throw std::invalid_argument(
            "Cannot find the EM emission rate tables ph_rates/ in the run "
            "directory or in "
            + dataDir + ".");
    }
    music_message << "Photon parameters: " << parameterFile
                  << ", rate tables: " << ratePath;
    music_message.flush("info");

    auto parameters = std::make_shared<ParameterReader>();
    parameters->readFromFile(parameterFile);
    parameters->setRatePath(ratePath);
    parameters->setVal("hydro_flag", static_cast<int>(HydroReadMode::Music));
    // The photon package uses these bounds for its differential output bins.
    // The stream itself accepts every hydro slice through the end of evolution.
    parameters->setVal("tau_start", data_.tau0);
    parameters->setVal(
        "tau_end", data_.tau0 + (data_.nt + 0.5) * data_.delta_tau);
    parameters->setVal("T_sw_low", data_.EM_Rate_T_sw);
    parameters->setVal("T_sw_high", data_.EM_Rate_T_sw_high);
    parameters->setVal("HydroinfoVisflag", data_.EM_include_viscosity);
    parameters->setVal("turn_on_muB", data_.EM_turn_on_muB);
    parameters->setVal("enable_polyakov_suppression", 0);
    parameters->setVal("turn_off_transverse_flow", 0);
    parameters->setVal("photon_q_i", data_.EM_photon_q_i);
    parameters->setVal("photon_q_f", data_.EM_photon_q_f);
    parameters->setVal("photon_y_i", data_.EM_photon_y_i);
    parameters->setVal("photon_y_f", data_.EM_photon_y_f);
    parameters->setVal("delta_y_max", data_.EM_delta_y_max);
    parameters->setVal("dilepton_mass_i", data_.EM_dilepton_mass_i);
    parameters->setVal("dilepton_mass_f", data_.EM_dilepton_mass_f);
    parameters->setVal("dilepton_y_i", data_.EM_dilepton_y_i);
    parameters->setVal("dilepton_y_f", data_.EM_dilepton_y_f);
    parameters->setVal("dileptonType", data_.EM_dileptonType);
    parameters->setVal("np", data_.EM_np);
    parameters->setVal("nphi", data_.EM_nphi);
    parameters->setVal("nrapidity", data_.EM_nrapidity);
    parameters->setVal("nMInv", data_.EM_nMInv);
    parameters->setVal("norder", data_.EM_vnOrder);
    parameters->setVal("alpha_s", data_.EMRate_alphaS);
    parameters->setVal("turn_on_dilepton", data_.EM_turn_on_dilepton);
    parameters->setVal("dilepton_rate_order", data_.EM_dilepton_rate_order);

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
    // The package keeps one accumulator per thread, sized here: cells may be
    // added from at most this many threads.
    threads_ = omp_get_max_threads();
    emission_.reset(new PhotonEmission(parameters));
}

bool EMEmission::needsFrame() const { return steps_ == 0; }

void EMEmission::addStep(
    const Fields &fields, const EOS &eos, Cell_info &grid, double tau,
    double dt) {
    if (needsFrame()) {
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
    const double eMin = data_.emission_emin / Util::hbarc;  // fm^-4
    ThermalVec thermal;
    frameCells_ = 0;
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
                ++frameCells_;

                const double e = fields.e_[idx];  // fm^-4
                if (e <= eMin) continue;
                eos.getThermalVariables(
                    e, fields.rhob_[idx], fields.rhoq_[idx], fields.rhos_[idx],
                    thermal);

                fluidCell_3D_new cell;
                cell.temperature = thermal[6] * Util::hbarc;  // GeV
                if (!emission_->acceptsMusicTemperature(cell.temperature))
                    continue;
                if (data_.EM_turn_on_muB && data_.turn_on_rhob)
                    cell.muB = thermal[7] * Util::hbarc;

                const double enthalpy = e + thermal[2];  // fm^-4
                const double norm = std::max(enthalpy, Util::tiny_normal);
                cell.enthalpy = enthalpy * Util::hbarc;  // GeV/fm^3
                cell.cs2 = thermal[5];
                cell.ux = fields.u_[1][idx];
                cell.uy = fields.u_[2][idx];
                // MUSIC stores tau*u^eta. Convert to the Cartesian u^z.
                cell.uz =
                    fields.u_[3][idx] * coshEta + fields.u_[0][idx] * sinhEta;

                // The photon package takes the shear stress in the cell's
                // Cartesian frame, so no boost to the rest frame is needed.
                std::array<double, 10> pi = {};
                if (data_.EM_include_viscosity && data_.turn_on_shear) {
                    grid.get_Cartesian_shear_stress_tensor(
                        fields, idx, eta, pi);
                    for (auto &component : pi) component /= norm;
                }
                if (data_.EM_include_viscosity && data_.turn_on_bulk)
                    cell.bulkPi = fields.piBulk_[idx] / norm;

                samples_.push_back(
                    {cell, pi, data_.xAt(sx), area * nx * ny * dEta});
            }
            iy += ny;
        }
        ie += ne;
    }
}

void EMEmission::flushFrame() {
    if (steps_ > 0) {
        const std::size_t nEta = data_.boost_invariant ? eta_.size() : 1;
        music_message << "tau = " << frameTau_ << " fm: " << samples_.size()
                      << " of " << frameCells_
                      << " sampled cells sent to photon emission";
        if (data_.boost_invariant) {
            music_message << " (x " << nEta
                          << " eta points = " << samples_.size() * nEta << ")";
        }
        music_message << ", " << steps_ << " time steps";
        music_message.flush("info");
    }
    // Each thread adds its cells to its own accumulator in the package. The
    // static schedule gives every thread the same cells in every run, so the
    // results are reproducible for a fixed number of threads.
    const long nSamples = static_cast<long>(samples_.size());
#pragma omp parallel for schedule(static) num_threads(threads_)
    for (long i = 0; i < nSamples; ++i) {
        const Sample &sample = samples_[i];
        const double volume = timeVolume_ * sample.spatialVolume;  // fm^4
        if (data_.boost_invariant) {
            for (std::size_t k = 0; k < eta_.size(); ++k) {
                emission_->addMusicCell(
                    sample.cell, sample.pi, frameTau_, sample.x,
                    volume * etaWeight_[k], eta_[k]);
            }
        } else {
            emission_->addMusicCell(
                sample.cell, sample.pi, frameTau_, sample.x, volume);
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
