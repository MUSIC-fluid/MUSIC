// Copyright 2026 Chun Shen
#include "hydro_source_event_averaged.h"

#include <cmath>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "util.h"

HydroSourceEventAveraged::HydroSourceEventAveraged(InitData &DATA_in)
    : DATA(DATA_in) {
    music_message.set_tag("📊 HydroSourceEventAveraged");
    readFile(DATA.initName);
    setHydroGrid();
    // all of the source is deposited at tau_s; Init starts the evolution
    // one time step before it
    const double tauSource = DATA.tau0;
    if (!(tauSource > 0.))
        throw std::runtime_error(
            "Initial_profile 132 needs Initial_time_tau_0 > 0");
    set_source_tau_min(tauSource);
    set_source_tau_max(tauSource);
    set_source_tauStart_max(tauSource);

    double E, Pz, NB, NQ;
    get_totals(E, Pz, NB, NQ);
    music_message << "read the average of " << nev_ << " events from "
                  << DATA.initName << ": E = " << E << " GeV, Pz = " << Pz
                  << " GeV, N_B = " << NB << ", N_Q = " << NQ
                  << " in the grid, deposited at tau = " << tauSource
                  << " fm/c";
    music_message.flush("info");
}

void HydroSourceEventAveraged::readFile(const std::string &filename) {
    std::ifstream file(filename.c_str(), std::ios::in | std::ios::binary);
    if (!file)
        throw std::runtime_error(
            "Initial_profile 132: cannot open " + filename);
    float header[kHeaderSize];
    if (!file.read(reinterpret_cast<char *>(header), sizeof(header)))
        throw std::runtime_error(
            "Initial_profile 132: " + filename + " has no header");
    if (static_cast<int>(header[0]) != kFormatVersion
        || static_cast<int>(header[1]) != kNColumns)
        throw std::runtime_error(
            "Initial_profile 132: " + filename
            + " is not an event-averaged source file of version "
            + std::to_string(kFormatVersion) + " with "
            + std::to_string(kNColumns) + " columns");
    neta_ = static_cast<int>(header[2]);
    nx_ = static_cast<int>(header[3]);
    ny_ = static_cast<int>(header[4]);
    etaMin_ = header[5];
    deta_ = header[6];
    xMin_ = header[7];
    dx_ = header[8];
    yMin_ = header[9];
    dy_ = header[10];
    nev_ = static_cast<int>(header[11]);
    if (neta_ < 2 || nx_ < 2 || ny_ < 2 || !(deta_ > 0.) || !(dx_ > 0.)
        || !(dy_ > 0.) || !std::isfinite(etaMin_) || !std::isfinite(xMin_)
        || !std::isfinite(yMin_))
        throw std::runtime_error(
            "Initial_profile 132: invalid grid in the header of " + filename);

    const long ncell = static_cast<long>(neta_) * nx_ * ny_;
    for (auto &field : fields_) field.resize(ncell);
    std::vector<float> row(kNColumns);
    for (long c = 0; c < ncell; c++) {
        if (!file.read(
                reinterpret_cast<char *>(row.data()),
                kNColumns * sizeof(float)))
            throw std::runtime_error(
                "Initial_profile 132: " + filename + " ends after "
                + std::to_string(c) + " of " + std::to_string(ncell)
                + " cells");
        // the coordinates of the row must be those of the header's grid
        const int ieta = static_cast<int>(c / (static_cast<long>(nx_) * ny_));
        const int ix = static_cast<int>((c / ny_) % nx_);
        const int iy = static_cast<int>(c % ny_);
        const double tolerance = 1e-4;
        if (std::abs(row[0] - (etaMin_ + ieta * deta_)) > tolerance * deta_
            || std::abs(row[1] - (xMin_ + ix * dx_)) > tolerance * dx_
            || std::abs(row[2] - (yMin_ + iy * dy_)) > tolerance * dy_)
            throw std::runtime_error(
                "Initial_profile 132: the coordinates of cell "
                + std::to_string(c) + " in " + filename
                + " are not on the header's grid");
        for (int f = 0; f < kNFields; f++) {
            if (!std::isfinite(row[3 + f]))
                throw std::runtime_error(
                    "Initial_profile 132: non-finite source in " + filename);
            fields_[f][c] = row[3 + f];
        }
    }
    char extra;
    if (file.read(&extra, 1))
        throw std::runtime_error(
            "Initial_profile 132: " + filename
            + " is longer than its header says");
}

void HydroSourceEventAveraged::setHydroGrid() {
    if (DATA.boost_invariant)
        throw std::runtime_error(
            "Initial_profile 132 is a 3+1D source: set boost_invariant 0");
    const double xSize = dx_ * (nx_ - 1);
    const double ySize = dy_ * (ny_ - 1);
    const double etaSize = deta_ * (neta_ - 1);
    if (DATA.nx != nx_ || DATA.ny != ny_ || DATA.neta != neta_
        || std::abs(DATA.x_size - xSize) > 1e-6 * xSize
        || std::abs(DATA.y_size - ySize) > 1e-6 * ySize
        || std::abs(DATA.eta_size - etaSize) > 1e-6 * etaSize) {
        music_message << "the hydro grid is the grid of " << DATA.initName
                      << ", not the one of the input file";
        music_message.flush("warning");
    }
    DATA.nx = nx_;
    DATA.ny = ny_;
    DATA.neta = neta_;
    DATA.delta_x = dx_;
    DATA.delta_y = dy_;
    DATA.delta_eta = deta_;
    DATA.x_size = xSize;
    DATA.y_size = ySize;
    DATA.eta_size = etaSize;
    DATA.x_min = xMin_;
    DATA.y_min = yMin_;
    DATA.eta_min = etaMin_;
    music_message << "Grid info: nx = " << DATA.nx << ", ny = " << DATA.ny
                  << ", neta = " << DATA.neta << ", dx = " << DATA.delta_x
                  << " fm, dy = " << DATA.delta_y
                  << " fm, deta = " << DATA.delta_eta
                  << ", x_min = " << DATA.xMin()
                  << " fm, y_min = " << DATA.yMin()
                  << " fm, eta_min = " << DATA.etaMin();
    music_message.flush("info");
}

void HydroSourceEventAveraged::get_totals(
    double &E, double &Pz, double &NB, double &NQ) const {
    E = 0.;
    Pz = 0.;
    NB = 0.;
    NQ = 0.;
    const long nSlice = static_cast<long>(nx_) * ny_;
    for (int ieta = 0; ieta < neta_; ieta++) {
        const double eta = etaMin_ + ieta * deta_;
        const double ch = std::cosh(eta);
        const double sh = std::sinh(eta);
        for (long c = ieta * nSlice; c < (ieta + 1) * nSlice; c++) {
            const double st = fields_[kStau][c];
            const double se = fields_[kSeta][c];
            E += st * ch + se * sh;
            Pz += st * sh + se * ch;
            NB += fields_[kSB][c];
            NQ += fields_[kSQ][c];
        }
    }
    const double volume = dx_ * dy_ * deta_;
    E *= volume;
    Pz *= volume;
    NB *= volume;
    NQ *= volume;
}

bool HydroSourceEventAveraged::is_active_at(double tau) const {
    return (std::abs(tau - get_source_tau_min()) <= 0.5 * DATA.delta_tau);
}

long HydroSourceEventAveraged::cellIndex(
    const double x, const double y, const double eta_s) const {
    const double fx = (x - xMin_) / dx_;
    const double fy = (y - yMin_) / dy_;
    const double feta = (eta_s - etaMin_) / deta_;
    const long ix = std::lround(fx);
    const long iy = std::lround(fy);
    const long ieta = std::lround(feta);
    // only the cells of the file's grid (a regridded hydro grid has others)
    const double tolerance = 1e-6;
    if (ix < 0 || ix >= nx_ || iy < 0 || iy >= ny_ || ieta < 0 || ieta >= neta_
        || std::abs(fx - ix) > tolerance || std::abs(fy - iy) > tolerance
        || std::abs(feta - ieta) > tolerance)
        return (-1);
    return ((ieta * nx_ + ix) * ny_ + iy);
}

void HydroSourceEventAveraged::get_hydro_energy_source(
    const double tau, const double x, const double y, const double eta_s,
    const FlowVec &u_mu, EnergyFlowVec &j_mu) const {
    j_mu = {0.};
    if (!is_active_at(tau)) return;
    const long c = cellIndex(x, y, eta_s);
    if (c < 0) return;
    const double prefactor = 1. / (Util::hbarc * tau * DATA.delta_tau);
    j_mu[0] = fields_[kStau][c] * prefactor;  // 1/fm^5
    j_mu[1] = fields_[kSx][c] * prefactor;
    j_mu[2] = fields_[kSy][c] * prefactor;
    j_mu[3] = fields_[kSeta][c] * prefactor;
}

double HydroSourceEventAveraged::get_hydro_rhob_source(
    const double tau, const double x, const double y, const double eta_s,
    const FlowVec &u_mu) const {
    if (!is_active_at(tau)) return (0.);
    const long c = cellIndex(x, y, eta_s);
    if (c < 0) return (0.);
    return (fields_[kSB][c] / (tau * DATA.delta_tau));
}

double HydroSourceEventAveraged::get_hydro_rhoQ_source(
    const double tau, const double x, const double y, const double eta_s,
    const FlowVec &u_mu) const {
    if (DATA.use_rhoQS_to_rhoB_ratios)
        return (DATA.ratio_q * get_hydro_rhob_source(tau, x, y, eta_s, u_mu));
    if (!is_active_at(tau)) return (0.);
    const long c = cellIndex(x, y, eta_s);
    if (c < 0) return (0.);
    return (fields_[kSQ][c] / (tau * DATA.delta_tau));
}
