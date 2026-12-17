// Copyright 2026 Chun Shen
#ifndef SRC_HYDRO_SOURCE_EVENT_AVERAGED_H_
#define SRC_HYDRO_SOURCE_EVENT_AVERAGED_H_

#include <string>
#include <vector>

#include "data.h"
#include "hydro_source_base.h"

//! The event-averaged string source of 3dMCGlauber (Initial_profile 132).
//!
//! 3dMCGlauber (event_averaged_source = 1) averages the string source terms
//! of many events, computed as HydroSourceStrings computes them, and
//! integrated over the deposition time:
//!
//!   s^mu(x, y, eta_s) = int dtau tau J^mu,
//!
//! with J^eta multiplied by tau (j_mu[3]), in GeV/fm^2, and s_B, s_Q in
//! 1/fm^2. This source deposits all of it in one time step, at
//! tau_s = Initial_time_tau_0, as profile 131 deposits each string at its
//! tau_form. The hydro grid is the grid of the file.
//!
//! File (float32, native byte order): a header of 16 values {version (1),
//! ncol (9), neta, nx, ny, eta_min, deta, x_min, dx, y_min, dy, nev, <E>,
//! <Pz>, <Npart>, 0}, then neta * nx * ny rows (eta_s slowest, y fastest) of
//! eta_s, x [fm], y [fm], s^tau, s^x, s^y, s^eta [GeV/fm^2], s_B, s_Q
//! [1/fm^2].
class HydroSourceEventAveraged : public HydroSourceBase {
  public:
    static const int kHeaderSize = 16;
    static const int kNColumns = 9;
    static const int kFormatVersion = 1;

    //! Read DATA.initName and set the hydro grid of DATA to the file's grid
    explicit HydroSourceEventAveraged(InitData &DATA_in);

    //! true in the stage at tau_s, |tau - tau_s| <= delta_tau / 2
    bool is_active_at(double tau) const override;

    //! J^mu = s^mu / (hbarc tau dtau) [1/fm^5] at a cell of the file's grid
    //! in the stage at tau_s, 0 otherwise. Each of the two RK stages at
    //! tau_s (of two successive steps) adds half of tau dtau J^mu to
    //! tau T^{tau mu}, so the deposit is s^mu / hbarc.
    void get_hydro_energy_source(
        const double tau, const double x, const double y, const double eta_s,
        const FlowVec &u_mu, EnergyFlowVec &j_mu) const override;

    //! s_B / (tau dtau), as get_hydro_energy_source
    double get_hydro_rhob_source(
        const double tau, const double x, const double y, const double eta_s,
        const FlowVec &u_mu) const override;

    //! s_Q / (tau dtau), or ratio_q times the n_B source with
    //! use_rhoQS_to_rhoB_ratios
    double get_hydro_rhoQ_source(
        const double tau, const double x, const double y, const double eta_s,
        const FlowVec &u_mu) const override;

    int get_number_of_events() const { return (nev_); }

    //! the totals of the file inside its grid: E, Pz [GeV], N_B, N_Q
    void get_totals(double &E, double &Pz, double &NB, double &NQ) const;

  private:
    enum Field { kStau = 0, kSx, kSy, kSeta, kSB, kSQ, kNFields };

    InitData &DATA;
    int nx_ = 0, ny_ = 0, neta_ = 0, nev_ = 0;
    double etaMin_ = 0., xMin_ = 0., yMin_ = 0.;
    double deta_ = 0., dx_ = 0., dy_ = 0.;
    std::vector<float> fields_[kNFields];

    void readFile(const std::string &filename);
    void setHydroGrid();
    //! the index of the file's cell at (x, y, eta_s), -1 if there is none
    long cellIndex(const double x, const double y, const double eta_s) const;
};

#endif  // SRC_HYDRO_SOURCE_EVENT_AVERAGED_H_
