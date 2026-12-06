// Copyright 2019 Chun Shen

#ifndef SRC_HYDRO_SOURCE_STRINGS_H_
#define SRC_HYDRO_SOURCE_STRINGS_H_

#include <memory>
#include <vector>

#include "hydro_source_base.h"
const double MASS_PARTON = 0.312000006;
const double MASS_PARTON_TOLERANCE = 1e-6;

//! This data structure contains a QCD string object
struct QCD_string {
    double norm = 0.;    // normalization for the string energy
    double string_tilt;  // strings transverse tilt
    double rapidity_shift = 0.;
    double E_remnant_norm_L = 0., E_remnant_norm_R = 0.;
    double remnant_shift_L = 0., remnant_shift_R = 0.;
    double B_norm_L = 0., B_norm_R = 0.;
    // the rest mass of the baryon charges (string_baryon_rest_mass)
    double E_baryon_norm_L = 0., E_baryon_norm_R = 0.;
    double baryon_shift_L = 0., baryon_shift_R = 0.;
    double Q_norm_L = 0., Q_norm_R = 0.;
    // the rest mass of the electric charges (string_charge_rest_mass)
    double E_charge_norm_L = 0., E_charge_norm_R = 0.;
    double charge_shift_L = 0., charge_shift_R = 0.;
    double m_over_sigma;  // m/sigma [fm] sigma is the string tension

    double mass;
    double tau_form;
    double sigma_x, sigma_eta;
    double tau_start, eta_s_start;
    double tau_0, eta_s_0;
    double x_perp, y_perp;  // transverse position of the string
    double x_pl, y_pl, x_pr, y_pr;
    double tau_end_left, tau_end_right;
    double eta_s_left, eta_s_right;
    double y_l, y_r;  // rapidity of the two ends of the string
    double remnant_l, remnant_r;
    double y_l_i, y_r_i;
    double tau_baryon_left, tau_baryon_right;
    double eta_s_baryon_left, eta_s_baryon_right;
    double y_l_baryon, y_r_baryon;
    double baryon_frac_l, baryon_frac_r;
    // transverse positions of the baryon charges: the ends (x_pl, ...), or
    // with string_baryon_rest_mass > 0 the string at their eta_s
    double x_bl, y_bl, x_br, y_br;
    double tau_Qe_left, tau_Qe_right;
    double Qe_left, Qe_right;
    double eta_s_Qe_left, eta_s_Qe_right;
    // momentum rapidities of the electric charges: the string files give
    // only eta_s_Qe, which 3dMCGlauber maps from y linearly between the
    // string ends; this is the inverse of that map
    double y_l_Qe, y_r_Qe;
    // transverse positions of the electric charges: the ends (x_pl, ...),
    // or with string_charge_rest_mass > 0 the string at their eta_s
    double x_ql, y_ql, x_qr, y_qr;
};

class HydroSourceStrings : public HydroSourceBase {
  private:
    InitData &DATA;
    int string_dump_mode;
    double string_quench_factor;
    double parton_quench_factor;
    double preEqFlowFactor_;
    void compute_norm_for_strings(
        double event_energy, double event_pz, double minSigmaEta);
    std::vector<std::shared_ptr<QCD_string>> QCD_strings_list;
    std::vector<std::shared_ptr<QCD_string>> QCD_strings_list_current_tau;
    std::vector<std::shared_ptr<QCD_string>>
        QCD_strings_remnant_list_current_tau;
    std::vector<std::shared_ptr<QCD_string>>
        QCD_strings_baryon_list_current_tau;
    std::vector<std::shared_ptr<QCD_string>>
        QCD_strings_electric_list_current_tau;

  public:
    static constexpr double smearingCutoff = 8.;
    HydroSourceStrings() = delete;
    HydroSourceStrings(InitData &DATA_in);
    ~HydroSourceStrings();

    //! This function reads in the spatal information of the strings
    //! and partons which are produced from the MC-Glauber-LEXUS model
    void read_in_QCD_strings_and_partons();

    double getStringEndTau(
        const double tau0, const double tau_form, const double eta_s_0,
        const double eta_s) const;

    //! this function returns the energy source term J^\mu at a given point
    //! (tau, x, y, eta_s)
    void get_hydro_energy_source(
        const double tau, const double x, const double y, const double eta_s,
        const FlowVec &u_mu, EnergyFlowVec &j_mu) const;

    //! this function returns the net baryon density source term rho
    //! at a given point (tau, x, y, eta_s)
    double get_hydro_rhob_source(
        const double tau, const double x, const double y, const double eta_s,
        const FlowVec &u_mu) const;
    double get_hydro_rhoQ_source(
        const double tau, const double x, const double y, const double eta_s,
        const FlowVec &u_mu) const;

    void prepare_list_for_current_tau_frame(const double tau_local);
    double getStringTransverseCoord(
        const double xl, const double xr, const double etaFrac,
        const double string_tilt) const;

    // read-only access for the strings source on the device
    // (DeviceHydro::packStrings): the strings and the lists of the current
    // tau frame, each in the order of the full list
    using StringList = std::vector<std::shared_ptr<QCD_string>>;
    const StringList &get_strings() const { return (QCD_strings_list); }
    const StringList &get_energy_list() const {
        return (QCD_strings_list_current_tau);
    }
    const StringList &get_remnant_list() const {
        return (QCD_strings_remnant_list_current_tau);
    }
    const StringList &get_baryon_list() const {
        return (QCD_strings_baryon_list_current_tau);
    }
    const StringList &get_electric_list() const {
        return (QCD_strings_electric_list_current_tau);
    }
    double get_preEqFlowFactor() const { return (preEqFlowFactor_); }
    double get_parton_quench_factor() const { return (parton_quench_factor); }
};

#endif  // SRC_HYDRO_SOURCE_STRINGS_H_
