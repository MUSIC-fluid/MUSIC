#include "read_in_parameters.h"

#include <algorithm>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <vector>

#include "util.h"

using namespace std;
using Util::getParameter;

namespace ReadInParameters {

pretty_ostream music_message("📋 ReadInParameters");

//! an on/off parameter: 0 or 1, anything else is an error
bool getFlag(
    const std::string &input_file, const std::string &name, int defaultValue) {
    const int value = getParameter(input_file, name, defaultValue);
    if (value != 0 && value != 1) {
        music_message << name << " = " << value << " must be 0 or 1";
        music_message.flush("error");
        exit(1);
    }
    return (value == 1);
}

InitData read_in_parameters(std::string input_file) {
    Util::clearParameterLookups();
    // value-initialized: the parameters that are not read (e.g. T_freeze
    // when freezing out at a constant energy density) are 0, not garbage
    InitData parameter_list = InitData();

    // without an input file: write one with every parameter at its default
    if (!Util::IsFile(input_file)) {
        const std::string default_file =
            input_file.empty() ? "input.default" : input_file;
        if (input_file.empty()) {
            music_message.warning("No input file name specified.");
        } else {
            music_message << "The input file " << input_file << " is absent.";
            music_message.flush("warning");
        }
        // read an empty input, so that every parameter takes its default
        {
            std::ofstream empty_input(default_file.c_str());
            empty_input << "EndOfData" << std::endl;
        }
        const InitData defaults = read_in_parameters(default_file);
        writeDefaultInputFile(defaults, default_file);
        music_message << "Wrote the default parameters to " << default_file;
        music_message.flush("info");
        exit(1);
    }

    // echo_level controls the mount of
    // warning message output during the evolution
    parameter_list.echo_level = getParameter(input_file, "echo_level", 9);

    parameter_list.beastMode = getParameter(input_file, "beastMode", 0);

    // mode:
    // 1: Does everything. Evolution. Computation of thermal spectra.
    //    Resonance decays. Observables.
    // 2: Evolution only.
    // 3: Compute all thermal spectra only.
    // 4: Resonance decays only.
    // 13: Compute observables from previously-computed thermal spectra
    // 14: Compute observables from post-decay spectra
    parameter_list.mode = getParameter(input_file, "mode", 2);

    // Initial_profile:
    parameter_list.Initial_profile =
        (getParameter(input_file, "Initial_profile", 1));

    // dynamicGridDetermination
    // (looked up for every profile, so that it is listed with the others)
    const int tempdynamicGridDetermination =
        getParameter(input_file, "dynamicGridDetermination", 1);
    parameter_list.dynamicGridDetermination =
        ((parameter_list.Initial_profile == 13
          || parameter_list.Initial_profile == 131)
         && tempdynamicGridDetermination != 0);

    // boost-invariant
    int temp_boost_invariant = getParameter(input_file, "boost_invariant", 1);
    if (temp_boost_invariant == 0) {
        parameter_list.boost_invariant = false;
    } else {
        parameter_list.boost_invariant = true;
    }

    parameter_list.string_tilt_update =
        getFlag(input_file, "string_tilt_update", 0);

    parameter_list.output_initial_density_profiles =
        getFlag(input_file, "output_initial_density_profiles", 0);

    //////////////////////////////////////////////////////////////////////////
    // parameters for 3D-Glauber initial condition
    //////////////////////////////////////////////////////////////////////////
    parameter_list.string_dump_mode =
        (getParameter(input_file, "string_dump_mode", 1));

    parameter_list.stringSourceSigmaX =
        (getParameter(input_file, "string_source_sigma_x", 0.5));

    parameter_list.stringSourceSigmaEta =
        (getParameter(input_file, "string_source_sigma_eta", 0.5));

    // string sources later than this proper time (fm/c) are deposited at
    // this time
    parameter_list.stringSourceTauMax =
        (getParameter(input_file, "string_source_tau_max", 10.0));

    // rest mass (GeV) per unit baryon charge of a string (0: off). A
    // baryon charge is put at its string's transverse position at its
    // eta_s, and takes up to |B| m cosh(y_B) of its string's energy: the
    // remnant at its end, then the string, then the other remnant
    parameter_list.stringBaryonRestMass =
        (getParameter(input_file, "string_baryon_rest_mass", 0.0));

    // rest mass (GeV) per unit electric charge of a string (0: off). As for
    // the baryons, after them: a charge is put on its string at its eta_s
    // and takes up to |Q| m cosh(y_Q) of what is left of its string's
    // energy. m_pi = 0.1396 is the physical minimum
    parameter_list.stringChargeRestMass =
        (getParameter(input_file, "string_charge_rest_mass", 0.0));

    parameter_list.stringTransverseShiftFrac =
        (getParameter(input_file, "stringTransverseShiftFrac", 0.0));

    parameter_list.preEqFlowFactor =
        (getParameter(input_file, "stringPreEqFlowFactor", 0.0));

    parameter_list.string_quench_factor =
        (getParameter(input_file, "string_quench_factor", 0.0));

    parameter_list.parton_quench_factor =
        (getParameter(input_file, "parton_quench_factor", 1.0));

    parameter_list.gridPadding = getParameter(input_file, "gridPadding", 3.0);
    parameter_list.beastModeCoarsenTolerance =
        getParameter(input_file, "beastModeCoarsenTolerance", 0.01);
    parameter_list.beastModeMaxCoarsenFactor =
        getParameter(input_file, "beastModeMaxCoarsenFactor", 4);
    // vacuumSkipEnergy: negative (not given) picks the default of the
    // beastMode, below (after beastMode may have been reset)
    parameter_list.vacuumSkipEnergy =
        getParameter(input_file, "vacuumSkipEnergy", -1.);

    //////////////////////////////////////////////////////////////////////////
    // parameters for parameteric initial conditions
    //////////////////////////////////////////////////////////////////////////
    // Initial_Distribution_input_filename
    parameter_list.initName = Util::getStringParameter(
        input_file, "Initial_Distribution_input_filename",
        "initial/initial_ed.dat");

    // Initial_Distribution_Filename for TA
    parameter_list.initName_TA = Util::getStringParameter(
        input_file, "Initial_TA_Distribution_Filename",
        "initial/initial_TA.dat");
    // Initial_Distribution_Filename for TB
    parameter_list.initName_TB = Util::getStringParameter(
        input_file, "Initial_TB_Distribution_Filename",
        "initial/initial_TB.dat");
    // Initial_Distribution_Filename for participant list
    parameter_list.initName_participants = Util::getStringParameter(
        input_file, "Initial_participantList_Filename",
        "initial/participantList.dat");

    parameter_list.nucleonWidth =
        (getParameter(input_file, "nucleon_width", 0.5));
    // compute beam rapidity according to the collision energy
    parameter_list.ecm = getParameter(input_file, "ecm", 200.);
    double y_beam = acosh(parameter_list.ecm / (2. * Util::m_N));
    parameter_list.beam_rapidity = y_beam;

    // Eta_plateau_size:
    // width of the flat region symmetrical around eta=0
    parameter_list.eta_flat = getParameter(input_file, "Eta_plateau_size", 20.);
    // Eta_fall_off:
    // width of half-Gaussian on each side of a central pleateau in eta
    parameter_list.eta_fall_off = getParameter(input_file, "Eta_fall_off", 0.4);
    // yL_frac: the fraction of Y_CM in the longitudinal velocity
    parameter_list.yL_frac = getParameter(input_file, "yL_frac", 0.0);
    parameter_list.eta_m = getParameter(input_file, "eta_m", 5.0);
    parameter_list.tilted_fraction =
        getParameter(input_file, "tilted_fraction", 0);

    // eta envelope function parameter for rhob
    parameter_list.initial_eta_rhob_profile =
        (getParameter(input_file, "initial_eta_rhob_profile", 1));
    parameter_list.eta_rhob_0 = getParameter(input_file, "eta_rhob_0", 3.0);
    parameter_list.eta_rhob_width =
        (getParameter(input_file, "eta_rhob_width", 1.0));
    parameter_list.eta_rhob_plateau_height =
        (getParameter(input_file, "eta_rhob_plateau_height", 0.5));
    parameter_list.eta_rhob_width_1 =
        (getParameter(input_file, "eta_rhob_width_1", 1.0));
    parameter_list.eta_rhob_width_2 =
        (getParameter(input_file, "eta_rhob_width_2", 1.0));
    parameter_list.eta_rhob_asym =
        (getParameter(input_file, "eta_rhob_asym", 1.0));
    parameter_list.omega_rhob = getParameter(input_file, "omega_rhob", 0.0);

    // initialize_with_entropy: 0: with energy density, 1: with entropy density
    parameter_list.initializeEntropy =
        getFlag(input_file, "initialize_with_entropy", 0);

    //////////////////////////////////////////////////////////////////////////
    // Parameters for IP-Glasma initial conditions
    //////////////////////////////////////////////////////////////////////////
    // s_factor: for use with IP-Glasma initial conditions
    parameter_list.sFactor = getParameter(input_file, "s_factor", 1.0);

    // preEqVisFactor: for use with IP-Glasma initial conditions
    parameter_list.preEqVisFactor =
        (getParameter(input_file, "preEqVisFactor", 1.0));

    //////////////////////////////////////////////////////////////////////////
    // Parameters for AMPT initial conditions
    //////////////////////////////////////////////////////////////////////////
    // Initial_Distribution_AMPT_filename for AMPT
    parameter_list.initName_AMPT = Util::getStringParameter(
        input_file, "Initial_Distribution_AMPT_filename",
        "initial/initial_AMPT.dat");

    //////////////////////////////////////////////////////////////////////////
    // Hydro Parameters
    //////////////////////////////////////////////////////////////////////////
    // Grid_size_in_*
    const auto gridPoints = [&](const char *name, int axis, int defaultCount) {
        const string value = Util::StringFind4(input_file, name);
        if (value == "empty") return defaultCount;
        int count = defaultCount;
        istringstream(value) >> count;
        parameter_list.inputGridPoints[axis] = count;
        return count;
    };
    parameter_list.nx = gridPoints("Grid_size_in_x", 0, 10);
    parameter_list.ny = gridPoints("Grid_size_in_y", 1, 10);
    parameter_list.neta = gridPoints("Grid_size_in_eta", 2, 1);

    // grid_size_in_fm:
    // total length of box in x,y direction in fm (minus delta_*)
    parameter_list.x_size = getParameter(input_file, "X_grid_size_in_fm", 25.);
    parameter_list.y_size = getParameter(input_file, "Y_grid_size_in_fm", 25.);
    parameter_list.eta_size = getParameter(input_file, "Eta_grid_size", 8.);
    const double default_eta_min = -parameter_list.eta_size / 2.;
    const double default_eta_max = parameter_list.eta_size / 2.;
    const double eta_min =
        getParameter(input_file, "Eta_grid_min", default_eta_min);
    const double eta_max =
        getParameter(input_file, "Eta_grid_max", default_eta_max);
    if (eta_min != default_eta_min || eta_max != default_eta_max) {
        parameter_list.eta_min = eta_min;
        parameter_list.eta_size = eta_max - eta_min;
    }

    parameter_list.delta_x =
        parameter_list.x_size / static_cast<double>(parameter_list.nx - 1);
    parameter_list.delta_y =
        parameter_list.y_size / static_cast<double>(parameter_list.ny - 1);
    if (parameter_list.neta > 1) {
        parameter_list.delta_eta =
            (parameter_list.eta_size
             / static_cast<double>(parameter_list.neta - 1));
    } else {
        parameter_list.delta_eta = 0.1;
    }
    music_message << "DeltaX = " << parameter_list.delta_x << " fm";
    music_message.flush("info");
    music_message << "DeltaY = " << parameter_list.delta_y << " fm";
    music_message.flush("info");
    music_message << "DeltaETA = " << parameter_list.delta_eta;
    music_message.flush("info");

    // Initial_time_tau_0:  in fm
    parameter_list.tau0 = getParameter(input_file, "Initial_time_tau_0", 1.0);

    // Delta_Tau: time step to use in [fm].
    parameter_list.delta_tau = getParameter(input_file, "Delta_Tau", 0.02);
    parameter_list.dtaudxRatio = getParameter(input_file, "dtaudxRatio", 0.1);
    music_message << "dtaudxRatio = " << parameter_list.dtaudxRatio;
    music_message.flush("info");
    music_message << "DeltaTau = " << parameter_list.delta_tau << " fm";
    music_message.flush("info");

    // Total_evolution_time_tau
    // total evolution time in [fm]. in case of freeze_out_method = 2,3,4
    // evolution will halt earlier if all cells are frozen out.
    parameter_list.tau_size =
        (getParameter(input_file, "Total_evolution_time_tau", 50.));
    parameter_list.nt = static_cast<int>(
        parameter_list.tau_size / (parameter_list.delta_tau) + 0.5);
    music_message << "Number of time steps required = "
                  << parameter_list.nt;
    music_message.flush("info");

    // switch for baryon current propagation
    parameter_list.turn_on_rhob =
        getFlag(input_file, "Include_Rhob_Yes_1_No_0", 0);

    // switch for electric charge and strangeness current propagation
    parameter_list.turn_on_QS = getFlag(input_file, "Include_QS_Yes_1_No_0", 0);
    if (parameter_list.turn_on_QS) {
        parameter_list.alpha_max = 7;
    } else if (parameter_list.turn_on_rhob) {
        parameter_list.alpha_max = 5;
    } else {
        parameter_list.alpha_max = 4;
    }

    // rho_Q = 0.4 rho_B for the 3D-Glauber string sources

    // rho_Q and rho_S as fixed ratios to rho_B for the Gubser initial
    // conditions
    parameter_list.use_rhoQS_to_rhoB_ratios =
        (getFlag(input_file, "use_rhoQS_to_rhoB_ratios", 0)
         || getFlag(input_file, "use_BQ_ratios", 0));
    // (looked up in any case, so that they are listed with the others)
    const double ratio_q = getParameter(input_file, "ratio_q", 0.4);
    const double ratio_s = getParameter(input_file, "ratio_s", 0.);
    parameter_list.ratio_q = 0.4;
    parameter_list.ratio_s = 0.;
    if (parameter_list.use_rhoQS_to_rhoB_ratios) {
        parameter_list.ratio_q = ratio_q;
        parameter_list.ratio_s = ratio_s;
    }

    // Runge_Kutta_order:  must be 1 or 2
    parameter_list.rk_order = getParameter(input_file, "Runge_Kutta_order", 2);
    // Minmod_Theta: theta parameter in the min-mod like limiter
    parameter_list.minmod_theta = getParameter(input_file, "Minmod_Theta", 1.8);
    // face_reconstruction: what the KT face fluxes limit with minmod
    // 0: tau T^{tau mu} and tau J^tau, solved for (e, n, u) at each face
    // 1: the primitive variables e, n_B, n_Q, n_S and u^x, u^y, u^eta
    //    (no root solve at the faces, ~1.5x faster)
    // default: 1 with beastMode > 0, 0 otherwise
    parameter_list.face_reconstruction = getParameter(
        input_file, "face_reconstruction",
        (parameter_list.beastMode > 0 ? 1 : 0));

    // gpu_backend: the ideal hydro update on a device (src/device)
    // 0: off, 1: the device kernels on the CPU, 2: Metal, 3: CUDA
    parameter_list.gpu_backend = getParameter(input_file, "gpu_backend", 0);
    // gpu_float: 1 runs the device in float (Metal: always)
    parameter_list.gpu_float = getFlag(input_file, "gpu_float", 0);
    // gpu_store_q: 1 carries tau T^{tau mu} on the device (default: in float)
    parameter_list.gpu_store_q = getParameter(input_file, "gpu_store_q", -1);

    // EOS_to_use:
    // 0: ideal gas
    // 1: EOS-Q from azhydro
    // 2: lattice EOS from Huovinen and Petreczky
    // 3: lattice EOS from Huovinen and Petreczky
    //    with partial chemical equilibrium (PCE) at 150 MeV
    //    (see https://wiki.bnl.gov/TECHQM/index.php/QCD_Equation_of_State)
    // 4: PCE EOS with chemical freeze out at 155 MeV
    // 5: PCE EOS at 160 MeV
    // 6: PCE EOS at 165 MeV
    // 7: lattice EOS with CE match with UrQMD
    // 9: hotQCD (UrQMD); 91: hotQCD (SMASH)
    // 10: finite muB EOS from A. Monnai (up to mu_B^4)
    // 11: finite muB EOS from Pasi
    // 12: NEoS-B
    // 13: NEoS-BS
    // 14: NEoS-BQS
    // 17: BEST-EOS
    // 18: UH-EOS
    // 20: NEoS-4D
    parameter_list.whichEOS = getParameter(input_file, "EOS_to_use", 9);

    // Viscosity_Flag_Yes_1_No_0:   set to 0 for ideal hydro
    parameter_list.viscosity_flag =
        getFlag(input_file, "Viscosity_Flag_Yes_1_No_0", 1);
    // Include_Shear_Visc_Yes_1_No_0
    parameter_list.turn_on_shear =
        getFlag(input_file, "Include_Shear_Visc_Yes_1_No_0", 0);
    // Include_Bulk_Visc_Yes_1_No_0
    parameter_list.turn_on_bulk =
        getFlag(input_file, "Include_Bulk_Visc_Yes_1_No_0", 0);
    // Include secord order terms
    parameter_list.include_second_order_terms =
        getFlag(input_file, "Include_second_order_terms", 0);
    int tempturn_on_vorticity_terms =
        (getParameter(input_file, "Include_vorticity_terms", 0));
    if (tempturn_on_vorticity_terms == 0) {
        parameter_list.include_vorticity_terms = false;
    } else {
        parameter_list.include_vorticity_terms = true;
    }
    parameter_list.turn_on_diff =
        getFlag(input_file, "turn_on_baryon_diffusion", 0);

    // the strength for the viscous regulation
    parameter_list.quest_revert_strength =
        (getParameter(input_file, "quest_revert_strength", 10.));

    // partial_tau u^i in dilute cells from the ideal equations of motion
    // (1, default) or everywhere from a backward time difference (0)
    parameter_list.Du_from_ideal_EoM =
        getFlag(input_file, "Du_from_ideal_EoM", 1);
    parameter_list.Du_from_ideal_EoM_e_dilute =
        (getParameter(input_file, "Du_from_ideal_EoM_e_dilute", 0.003));

    // Switch to use Resummed transport coefficients
    if (getParameter(input_file, "FlagResumTransportCoeff", 0) == 1) {
        parameter_list.FlagResumTransportCoeff = true;
    } else {
        parameter_list.FlagResumTransportCoeff = false;
    }
    parameter_list.turn_on_bulk_chem =
        getFlag(input_file, "turn_on_bulk_chem", 0);
    parameter_list.resumTransCoeffAlpha =
        (getParameter(input_file, "resumTransCoeffAlpha", 1.5));
    parameter_list.FlagCausalityMethod =
        getFlag(input_file, "FlagResetCausality", 0);

    // Shear_to_S_ratio:  constant eta/s
    parameter_list.shear_to_s =
        (getParameter(input_file, "Shear_to_S_ratio", 0.08));
    // Relaxation time factors
    parameter_list.shear_relax_time_factor =
        (getParameter(input_file, "shear_relax_time_factor", 5.0));

    parameter_list.T_dependent_shear_to_s =
        (getParameter(input_file, "T_dependent_Shear_to_S_ratio", 0));
    // If "T_dependent_Shear_to_S_ratio==2",
    // (eta/s)(T) = eta_over_s_min + eta_over_s_slope*(T −
    // Tc)*(T/Tc)^{eta_over_s_curv} with T_c=0.154 GeV
    parameter_list.shear_2_min =
        (getParameter(input_file, "shear_viscosity_2_min", 0.08));
    parameter_list.shear_2_slope =
        (getParameter(input_file, "shear_viscosity_2_slope", 1.0));
    parameter_list.shear_2_curv =
        (getParameter(input_file, "shear_viscosity_2_curv", 0.0));

    // If "T_dependent_Shear_to_S_ratio==3",
    parameter_list.shear_3_T_kink_in_GeV = (getParameter(
        input_file, "shear_viscosity_3_eta_over_s_T_kink_in_GeV", 0.16));
    parameter_list.shear_3_low_T_slope_in_GeV = (getParameter(
        input_file, "shear_viscosity_3_eta_over_s_low_T_slope_in_GeV", 0.0));
    parameter_list.shear_3_high_T_slope_in_GeV = (getParameter(
        input_file, "shear_viscosity_3_eta_over_s_high_T_slope_in_GeV", 0.0));
    parameter_list.shear_3_at_kink = (getParameter(
        input_file, "shear_viscosity_3_eta_over_s_at_kink", 0.08));

    parameter_list.muB_dependent_shear_to_s =
        (getParameter(input_file, "muB_dependent_Shear_to_S_ratio", 0));
    parameter_list.shear_muBf0p4 =
        (getParameter(input_file, "shear_muBf0p4", 1.));
    parameter_list.shear_muBf0p2 = (getParameter(
        input_file, "shear_muBf0p2", (1. + parameter_list.shear_muBf0p4) / 2.));
    parameter_list.shear_muBDep_alpha =
        (getParameter(input_file, "shear_muBDep_alpha", 1.));
    parameter_list.shear_muBDep_slope =
        (getParameter(input_file, "shear_muBDep_slope", 1.0));
    parameter_list.shear_muBDep_scale =
        (getParameter(input_file, "shear_muBDep_scale", 0.6));

    // type of bulk relaxation time parameterization
    parameter_list.bulk_relaxation_type =
        (getParameter(input_file, "Bulk_relaxation_time_type", 0));
    parameter_list.bulk_relax_time_factor =
        (getParameter(input_file, "bulk_relax_time_factor", 1. / 14.55));

    parameter_list.T_dependent_bulk_to_s =
        (getParameter(input_file, "T_dependent_Bulk_to_S_ratio", 1));
    parameter_list.T_dependent_bulk_to_s = (getParameter(
        input_file, "T_dependent_zeta_over_s",
        parameter_list.T_dependent_bulk_to_s));
    // "T_dependent_Bulk_to_S_ratio=2",
    // bulk viscosity is parametrized as with "A", "G" and "Tc" as
    // "A*(1/(1+((T-Tc)/G)^2)"
    parameter_list.bulk_2_normalisation =
        (getParameter(input_file, "bulk_viscosity_2_normalisation", 0.33));
    parameter_list.bulk_2_width_in_GeV =
        (getParameter(input_file, "bulk_viscosity_2_width_in_GeV", 0.08));
    parameter_list.bulk_2_peak_in_GeV =
        (getParameter(input_file, "bulk_viscosity_2_peak_in_GeV", 0.18));

    // "T_dependent_Bulk_to_S_ratio==3",
    parameter_list.bulk_3_max =
        (getParameter(input_file, "bulk_viscosity_3_zeta_over_s_max", 0.1));
    parameter_list.bulk_3_width_in_GeV = (getParameter(
        input_file, "bulk_viscosity_3_zeta_over_s_width_in_GeV", 0.05));
    parameter_list.bulk_3_T_peak_in_GeV = (getParameter(
        input_file, "bulk_viscosity_3_zeta_over_s_T_peak_in_GeV", 0.18));
    parameter_list.bulk_3_lambda_asymm = (getParameter(
        input_file, "bulk_viscosity_3_zeta_over_s_lambda_asymm", 0.0));

    // "T_dependent_Bulk_to_S_ratio==10",
    parameter_list.bulk_10_max =
        (getParameter(input_file, "bulk_viscosity_10_max", 0.0));
    parameter_list.bulk_10_max_muB0p4 = (getParameter(
        input_file, "bulk_viscosity_10_max_muB0p4",
        parameter_list.bulk_10_max));
    parameter_list.bulk_10_max_muB0p2 = (getParameter(
        input_file, "bulk_viscosity_10_max_muB0p2",
        (parameter_list.bulk_10_max + parameter_list.bulk_10_max_muB0p4) / 2.));
    parameter_list.bulk_10_width_high =
        (getParameter(input_file, "bulk_viscosity_10_width_high", 0.1));  // GeV
    parameter_list.bulk_10_width_low = (getParameter(
        input_file, "bulk_viscosity_10_width_low", 0.015));  // GeV
    parameter_list.bulk_10_Tpeak =
        (getParameter(input_file, "bulk_viscosity_10_T_peak", 0.17));  // GeV
    parameter_list.bulk_10_Tpeak_muBcurv =
        (getParameter(input_file, "bulk_viscosity_10_T_peak_muBcurv", 0.0));

    // net baryon diffusion: kappa coefficient
    parameter_list.kappa_coefficient =
        (getParameter(input_file, "kappa_coefficient", 0.0));

    // chemical reaction rate for bulk viscosity from chemical non-equilibrium
    parameter_list.chem_rate_C = getParameter(input_file, "chem_rate_C", 1.0);

    parameter_list.store_hydro_info_in_memory =
        getFlag(input_file, "store_hydro_info_in_memory", 0);
    parameter_list.turn_on_EM_emission =
        getFlag(input_file, "turn_on_EM_emission", 0);
    parameter_list.emission_parameter_file = Util::getStringParameter(
        input_file, "emission_parameter_file", "photonParameters.input");
    parameter_list.emission_every_N_timesteps =
        getParameter(input_file, "emission_every_N_timesteps", 1);
    parameter_list.emission_every_N_x =
        getParameter(input_file, "emission_every_N_x", 1);
    parameter_list.emission_every_N_y =
        getParameter(input_file, "emission_every_N_y", 1);
    parameter_list.emission_every_N_eta =
        getParameter(input_file, "emission_every_N_eta", 1);
    parameter_list.emission_emin =
        getParameter(input_file, "emission_emin", parameter_list.emission_emin);
    parameter_list.EM_Rate_T_sw =
        getParameter(input_file, "EM_Rate_T_sw", parameter_list.EM_Rate_T_sw);
    parameter_list.EM_Rate_T_sw_high =
        getParameter(input_file, "EM_Rate_T_sw_high", 0.0);
    if (parameter_list.EM_Rate_T_sw_high == 0.)
        parameter_list.EM_Rate_T_sw_high = parameter_list.EM_Rate_T_sw;
    parameter_list.EM_include_viscosity = getFlag(
        input_file, "EM_include_viscosity",
        parameter_list.EM_include_viscosity);
    parameter_list.EM_turn_on_muB =
        getFlag(input_file, "EM_turn_on_muB", parameter_list.EM_turn_on_muB);
    parameter_list.EM_photon_q_i =
        getParameter(input_file, "EM_photon_q_i", parameter_list.EM_photon_q_i);
    parameter_list.EM_photon_q_f =
        getParameter(input_file, "EM_photon_q_f", parameter_list.EM_photon_q_f);
    parameter_list.EM_photon_y_i =
        getParameter(input_file, "EM_photon_y_i", parameter_list.EM_photon_y_i);
    parameter_list.EM_photon_y_f =
        getParameter(input_file, "EM_photon_y_f", parameter_list.EM_photon_y_f);
    parameter_list.EM_delta_y_max = getParameter(
        input_file, "EM_delta_y_max", parameter_list.EM_delta_y_max);
    parameter_list.EM_dilepton_mass_i = getParameter(
        input_file, "EM_dilepton_mass_i", parameter_list.EM_dilepton_mass_i);
    parameter_list.EM_dilepton_mass_f = getParameter(
        input_file, "EM_dilepton_mass_f", parameter_list.EM_dilepton_mass_f);
    parameter_list.EM_dilepton_y_i = getParameter(
        input_file, "EM_dilepton_y_i", parameter_list.EM_dilepton_y_i);
    parameter_list.EM_dilepton_y_f = getParameter(
        input_file, "EM_dilepton_y_f", parameter_list.EM_dilepton_y_f);
    parameter_list.EM_dileptonType = getParameter(
        input_file, "EM_dileptonType", parameter_list.EM_dileptonType);
    parameter_list.EM_np =
        getParameter(input_file, "EM_np", parameter_list.EM_np);
    parameter_list.EM_nphi =
        getParameter(input_file, "EM_nphi", parameter_list.EM_nphi);
    parameter_list.EM_nrapidity =
        getParameter(input_file, "EM_nrapidity", parameter_list.EM_nrapidity);
    parameter_list.EM_nMInv =
        getParameter(input_file, "EM_nMInv", parameter_list.EM_nMInv);
    parameter_list.EM_vnOrder =
        getParameter(input_file, "EM_vnOrder", parameter_list.EM_vnOrder);
    parameter_list.EMRate_alphaS =
        getParameter(input_file, "EMRate_alphaS", parameter_list.EMRate_alphaS);
    parameter_list.EM_turn_on_dilepton = getFlag(
        input_file, "EM_turn_on_dilepton", parameter_list.EM_turn_on_dilepton);
    parameter_list.EM_dilepton_rate_order = getParameter(
        input_file, "EM_dilepton_rate_order",
        parameter_list.EM_dilepton_rate_order);
    // output_evolution_data:
    // 2: output bulk information in binary format
    parameter_list.outputEvolutionData =
        (getParameter(input_file, "output_evolution_data", 0));
    // beastMode >= 2 changes delta_tau (and for beastMode 3 also the
    // transverse grid) during the evolution, while the evolution file
    // header and the in-memory hydro grid are only set once at tau0
    if (parameter_list.beastMode >= 2
        && (parameter_list.outputEvolutionData != 0
            || parameter_list.store_hydro_info_in_memory)) {
        music_message << "output_evolution_data and "
                      << "store_hydro_info_in_memory are incompatible with "
                      << "beastMode=" << parameter_list.beastMode
                      << ", resetting beastMode=1";
        music_message.flush("info");
        parameter_list.beastMode = 1;
    }
    // default vacuumSkipEnergy (GeV/fm^3) by beastMode, see
    // doc/vacuum_skip.md: 1e-8 keeps the conservation laws at the level of
    // the run without skipping, 1e-6 conserves E to ~2e-6, 1e-4 to ~1e-4
    // in viscous hydro (exact in ideal hydro)
    if (parameter_list.vacuumSkipEnergy < 0.) {
        if (parameter_list.beastMode == 0) {
            parameter_list.vacuumSkipEnergy = 1e-8;
        } else if (parameter_list.beastMode == 1) {
            parameter_list.vacuumSkipEnergy = 1e-6;
        } else {
            parameter_list.vacuumSkipEnergy = 1e-4;
        }
    }

    // only works for output_evolution_data == 1
    parameter_list.outputBinaryEvolution =
        getFlag(input_file, "outputBinaryEvolution", 0);
    parameter_list.output_hydro_params_header =
        (getParameter(input_file, "output_hydro_params_header", 0));

    parameter_list.output_movie_flag =
        getFlag(input_file, "output_movie_flag", 0);
    parameter_list.output_outofequilibriumsize =
        getFlag(input_file, "output_outofequilibriumsize", 0);
    parameter_list.output_vorticity =
        getFlag(input_file, "output_vorticity", 0);
    parameter_list.output_OAM_density_Evolution =
        (getParameter(input_file, "output_OAM_density_Evolution", 0));
    parameter_list.output_hydro_debug_info =
        getFlag(input_file, "output_hydro_debug_info", 0);

    // The evolution is outputted every
    // "output_evolution_every_N_timesteps" timesteps
    parameter_list.output_evolution_every_N_timesteps =
        (getParameter(input_file, "output_evolution_every_N_timesteps", 1));
    parameter_list.output_evolution_every_N_x =
        (getParameter(input_file, "output_evolution_every_N_x", 1));
    parameter_list.output_evolution_every_N_y =
        (parameter_list.output_evolution_every_N_x);
    parameter_list.output_evolution_every_N_eta =
        (getParameter(input_file, "output_evolution_every_N_eta", 1));
    parameter_list.output_evolution_T_cut =
        (getParameter(input_file, "output_evolution_T_cut", 0.105));
    parameter_list.output_evolution_e_cut =
        (getParameter(input_file, "output_evolution_e_cut", 0.15));  // GeV/fm^3
    if (getParameter(input_file, "output_evolution_ideal_only", 0) == 0) {
        parameter_list.output_evolution_ideal_only = false;
    } else {
        parameter_list.output_evolution_ideal_only = true;
    }

    //////////////////////////////////////////////////////////////////////////
    // Freeze-out surface parameters
    //////////////////////////////////////////////////////////////////////////
    // Do_FreezeOut_Yes_1_No_0
    // set to 0 to bypass freeze out surface finder
    parameter_list.doFreezeOut =
        getFlag(input_file, "Do_FreezeOut_Yes_1_No_0", 1);
    parameter_list.doFreezeOut_lowtemp =
        getFlag(input_file, "Do_FreezeOut_lowtemp", 1);
    // freeze_out_method:
    // 2: Schenke's more complex method
    // 4: Cornelius
    parameter_list.freezeOutMethod =
        (getParameter(input_file, "freeze_out_method", 4));

    // use_eps_for_freeze_out:
    // 0: freeze out at constant temperature T_freeze
    // 1: freeze out at constant energy density epsilon_freeze
    // if set in input input_file, overide above defaults
    parameter_list.useEpsFO = getFlag(input_file, "use_eps_for_freeze_out", 1);
    parameter_list.freeze_eps_flag =
        (getParameter(input_file, "freeze_eps_flag", 0));

    // T_freeze: freeze out temperature
    // only used with use_eps_for_freeze_out = 0
    // (both sets are looked up, so that they are listed with the others)
    const double TFO = getParameter(input_file, "T_freeze", 0.12);
    // epsilon_freeze: freeze-out energy density in GeV/fm^3
    // only used with use_eps_for_freeze_out = 1
    // allow multiple parameter names for backward compitibility
    double epsilonFreeze =
        (getParameter(input_file, "epsilon_freeze", 0.18));  // GeV/fm^3
    epsilonFreeze = (getParameter(
        input_file, "eps_freeze_max",
        epsilonFreeze));  // GeV/fm^3
    epsilonFreeze = (getParameter(
        input_file, "eps_switch",
        epsilonFreeze));  // GeV/fm^3
    // ensure "eps_switch" is the last to be assigned to epsilonFreeze
    const int N_freeze_out = getParameter(input_file, "N_freeze_out", 1);
    if (!parameter_list.useEpsFO) {
        parameter_list.TFO = TFO;
        // only one freeze-out is allowed
        parameter_list.N_freeze_out = 1;
        epsilonFreeze = 0.;
    } else {
        parameter_list.N_freeze_out = N_freeze_out;
    }
    parameter_list.epsFO_low =
        getParameter(input_file, "epsFO_low", 0.05);  // GeV/fm^3
    const double eps_freeze_min =
        getParameter(input_file, "eps_freeze_min", 0.18);
    if (parameter_list.N_freeze_out > 1) {
        parameter_list.eps_freeze_max =
            (getParameter(input_file, "eps_freeze_max", 0.18));
        parameter_list.eps_freeze_min = eps_freeze_min;
    } else {
        parameter_list.eps_freeze_min = epsilonFreeze;
        parameter_list.eps_freeze_max = epsilonFreeze;
    }

    //! Maximum starting time for freeze-out surface
    parameter_list.freezeOutTauStartMax =
        (getParameter(input_file, "freeze_out_tau_start_max", 2.));

    parameter_list.freeze_list_filename = Util::getStringParameter(
        input_file, "freeze_list_filename", "eps_freeze_list_s95p_v1.dat");

    int temp_freeze_surface_binary =
        (getParameter(input_file, "freeze_surface_in_binary", 1));
    if (temp_freeze_surface_binary == 0) {
        parameter_list.freeze_surface_in_binary = false;
    } else {
        parameter_list.freeze_surface_in_binary = true;
    }

    // average_surface_over_this_many_time_steps:
    // Only save every N timesteps for finding freeze out surface
    parameter_list.facTau = (getParameter(
        input_file, "average_surface_over_this_many_time_steps", 1));
    parameter_list.fac_x = getParameter(input_file, "freeze_Ncell_x_step", 1);
    parameter_list.fac_y = parameter_list.fac_x;
    parameter_list.fac_eta =
        (getParameter(input_file, "freeze_Ncell_eta_step", 1));

    //////////////////////////////////////////////////////////////////////////
    // Cooper-Frye (mode 3)
    //////////////////////////////////////////////////////////////////////////
    // particle_spectrum_to_compute:
    // 0: Do all up to number_of_particles_to_include
    // any natural number: Do the particle with this (internal) ID
    parameter_list.particleSpectrumNumber =
        (getParameter(input_file, "particle_spectrum_to_compute", 0));

    // number_of_particles_to_include:
    // This determines up to which particle in the list spectra
    // should be computed (mode=3) or resonances should be included (mode=4)
    // current maximum = 319
    parameter_list.NumberOfParticlesToInclude =
        (getParameter(input_file, "number_of_particles_to_include", 2));

    // for calculation of spectra:
    // max_pseudorapidity:
    // spectra calculated from zero to this pseudorapidity in +eta and -eta
    parameter_list.max_pseudorapidity =
        (getParameter(input_file, "max_pseudorapidity", 5.0));
    parameter_list.pseudo_steps = getParameter(input_file, "pseudo_steps", 51);

    // steps in azimuthal angle in calculation of spectra
    parameter_list.phi_steps = getParameter(input_file, "phi_steps", 48);

    // spectra calculated from min_pt to max_pt transverse momentum in GeV
    parameter_list.min_pt = getParameter(input_file, "min_pt", 0.0);
    parameter_list.max_pt = getParameter(input_file, "max_pt", 3.0);
    // steps in transverse momentum in calculation of spectra
    parameter_list.pt_steps = getParameter(input_file, "pt_steps", 30);

    // pseudofreeze
    // Calculate spectra at fixed,
    // equally-spaced grid in pseudorapidity, pt, and phi
    parameter_list.pseudofreeze = getFlag(input_file, "pseudofreeze", 1);

    // Include_deltaf:
    // Looks like 0 sets delta_f=0, 1 uses standard quadratic ansatz,
    // and 2 is supposed to use p^(2-alpha)
    parameter_list.include_deltaf =
        (getParameter(input_file, "Include_deltaf", 1));
    parameter_list.include_deltaf_bulk =
        getFlag(input_file, "Include_deltaf_bulk", 0);
    parameter_list.include_deltaf_qmu =
        getFlag(input_file, "Include_deltaf_qmu", 0);
    parameter_list.deltaf_14moments =
        getFlag(input_file, "deltaf_14moments", 0);

    //////////////////////////////////////////////////////////////////////////
    // spectra vn analysis for mode 13 and 14
    //////////////////////////////////////////////////////////////////////////
    parameter_list.dNdy_y_min = getParameter(input_file, "dNdy_y_min", -0.5);
    parameter_list.dNdy_y_max = getParameter(input_file, "dNdy_y_max", 0.5);
    parameter_list.dNdy_eta_min =
        (getParameter(input_file, "dNdy_eta_min", -2.0));
    parameter_list.dNdy_eta_max =
        (getParameter(input_file, "dNdy_eta_max", 2.0));
    parameter_list.dNdy_nrap = getParameter(input_file, "dNdy_nrap", 30);

    parameter_list.dNdyptdpt_y_min =
        (getParameter(input_file, "dNdyptdpt_y_min", -0.5));
    parameter_list.dNdyptdpt_y_max =
        (getParameter(input_file, "dNdyptdpt_y_max", 0.5));
    parameter_list.dNdyptdpt_eta_min =
        (getParameter(input_file, "dNdyptdpt_eta_min", -0.5));
    parameter_list.dNdyptdpt_eta_max =
        (getParameter(input_file, "dNdyptdpt_eta_max", 0.5));

    music_message.info("Done read_in_parameters.");
    check_parameters(parameter_list, input_file);

    return parameter_list;
}

void set_parameter(
    InitData &parameter_list, std::string parameter_name, double value) {
    Util::recordParameterOverride(parameter_name, value);
    if (parameter_name == "MUSIC_mode")
        parameter_list.mode = static_cast<int>(value);

    if (parameter_name == "Initial_time_tau_0") parameter_list.tau0 = value;

    if (parameter_name == "output_evolution_data")
        parameter_list.outputEvolutionData = static_cast<int>(value);

    if (parameter_name == "output_movie_flag")
        parameter_list.output_movie_flag = (value != 0.);

    if (parameter_name == "store_hydro_info_in_memory")
        parameter_list.store_hydro_info_in_memory = (value != 0.);

    if (parameter_name == "Viscosity_Flag_Yes_1_No_0")
        parameter_list.viscosity_flag = (value != 0.);

    if (parameter_name == "Include_Shear_Visc_Yes_1_No_0")
        parameter_list.turn_on_shear = (value != 0.);

    if (parameter_name == "Shear_to_S_ratio") parameter_list.shear_to_s = value;

    if (parameter_name == "T_freeze") parameter_list.TFO = value;

    if (parameter_name == "Include_Bulk_Visc_Yes_1_No_0")
        parameter_list.turn_on_bulk = (value != 0.);

    if (parameter_name == "Include_second_order_terms")
        parameter_list.include_second_order_terms = (value != 0.);

    if (parameter_name == "T_dependent_Shear_to_S_ratio")
        parameter_list.T_dependent_shear_to_s = static_cast<int>(value);

    if (parameter_name == "shear_viscosity_2_min")
        parameter_list.shear_2_min = value;
    if (parameter_name == "shear_viscosity_slope")
        parameter_list.shear_2_slope = value;
    if (parameter_name == "shear_viscosity_curv")
        parameter_list.shear_2_curv = value;

    if (parameter_name == "shear_viscosity_3_T_kink_in_GeV")
        parameter_list.shear_3_T_kink_in_GeV = value;
    if (parameter_name == "shear_viscosity_3_low_T_slope_in_GeV")
        parameter_list.shear_3_low_T_slope_in_GeV = value;
    if (parameter_name == "shear_viscosity_3_high_T_slope_in_GeV")
        parameter_list.shear_3_high_T_slope_in_GeV = value;
    if (parameter_name == "shear_viscosity_3_at_kink")
        parameter_list.shear_3_at_kink = value;

    if (parameter_name == "T_dependent_Bulk_to_S_ratio")
        parameter_list.T_dependent_bulk_to_s = static_cast<int>(value);

    if (parameter_name == "bulk_viscosity_2_normalisation")
        parameter_list.bulk_2_normalisation = value;
    if (parameter_name == "bulk_viscosity_2_peak_in_GeV")
        parameter_list.bulk_2_peak_in_GeV = value;
    if (parameter_name == "bulk_viscosity_2_width_in_GeV")
        parameter_list.bulk_2_width_in_GeV = value;

    if (parameter_name == "bulk_viscosity_3_max")
        parameter_list.bulk_3_max = value;
    if (parameter_name == "bulk_viscosity_3_width_in_GeV")
        parameter_list.bulk_3_width_in_GeV = value;
    if (parameter_name == "bulk_viscosity_3_T_peak_in_GeV")
        parameter_list.bulk_3_T_peak_in_GeV = value;
    if (parameter_name == "bulk_viscosity_3_lambda_asymm")
        parameter_list.bulk_3_lambda_asymm = value;
}

//! the input parameters that the code divides by: stop with an error
//! instead of dividing by 0 (or by a width of the wrong sign). Each check
//! applies only to the initial profiles that use the parameter.
void check_parameter_denominators(const InitData &p) {
    auto require = [](const bool ok, const std::string &what) {
        if (!ok) {
            music_message << what;
            music_message.flush("error");
            exit(1);
        }
    };
    const int prof = p.Initial_profile;
    // the cell sizes x_size / (nx - 1), y_size / (ny - 1) and
    // eta_size / (neta - 1) divide the gradients
    require(p.nx >= 2 && p.ny >= 2,
            "Grid_size_in_x and Grid_size_in_y must be >= 2");
    require(p.x_size > 0. && p.y_size > 0.,
            "X_grid_size_in_fm and Y_grid_size_in_fm must be > 0");
    require(
        p.boost_invariant
            || (std::isfinite(p.etaMin()) && std::isfinite(p.eta_size)
                && p.eta_size > 0.),
        "Eta_grid_max must exceed Eta_grid_min for a (3+1)-d run");
    require(p.delta_tau > 0., "Delta_Tau must be > 0");
    require(p.dtaudxRatio > 0., "dtaudxRatio must be > 0");
    // these profiles set tau0 from their sources
    if (prof != 13 && prof != 131 && prof != 30)
        require(p.tau0 > 0., "Initial_time_tau_0 must be > 0");

    const bool lightCone =
        (prof == 11 || prof == 111 || prof == 112 || prof == 113);
    const bool glasma3D =
        (!p.boost_invariant
         && (prof == 9 || (prof >= 91 && prof <= 95)));
    if (lightCone) {
        // y_beam = acosh(ecm / (2 m_N)) divides tau_overlap and the
        // eta envelopes
        require(p.beam_rapidity > 0., "ecm must be > 2 m_N");
        if (p.turn_on_rhob)
            require(p.eta_rhob_width_1 > 0. && p.eta_rhob_width_2 > 0.,
                    "eta_rhob_width_1 and eta_rhob_width_2 must be > 0");
    }
    if (lightCone || glasma3D)
        require(p.eta_fall_off > 0., "Eta_fall_off must be > 0");
    if (prof == 112 || prof == 113) {
        require(p.nucleonWidth > 0., "nucleon_width must be > 0");
        if (p.tilted_fraction > 0.)
            require(p.eta_m > 0., "eta_m must be > 0 for tilted_fraction > 0");
    }
    if (prof == 13 || prof == 131)
        require(p.stringSourceSigmaX > 0. && p.stringSourceSigmaEta > 0.,
                "string_source_sigma_x and string_source_sigma_eta must be > 0");
    if (prof == 13 || prof == 131)
        require(p.stringSourceTauMax > 0., "string_source_tau_max must be > 0");
    if (prof == 13 || prof == 131)
        require(
            p.stringBaryonRestMass >= 0.,
            "string_baryon_rest_mass must be >= 0");
    if (prof == 13 || prof == 131)
        require(
            p.stringChargeRestMass >= 0.,
            "string_charge_rest_mass must be >= 0");
}

void check_parameters(InitData &parameter_list, std::string input_file) {
    music_message.info("Checking input parameter list ... ");

    if (parameter_list.Initial_profile < 0) {
        music_message << "Initial profile" << parameter_list.Initial_profile
                      << "not defined";
        music_message.flush("error");
        exit(1);
    }

    if (!parameter_list.useEpsFO) {
        if (parameter_list.TFO < 0.0 || parameter_list.TFO > 0.2) {
            music_message << "T_freeze = " << parameter_list.TFO
                          << " is not physical!";
            music_message.flush("error");
            exit(1);
        }
    } else {
        if (parameter_list.eps_freeze_min <= 0.
            || parameter_list.eps_freeze_max <= 0.) {
            music_message.error(
                "Freeze out energy density must be greater than zero");
            exit(1);
        }
    }

    if (!parameter_list.useEpsFO && parameter_list.turn_on_rhob) {
        music_message << "freeze-out surface set by temperature is not "
                      << "support yet. reset use_eps_for_freeze_out to 1.";
        music_message.flush("warning");
        parameter_list.useEpsFO = true;
    }

    if ((parameter_list.whichEOS > 20 && parameter_list.whichEOS != 91
         && parameter_list.whichEOS != 42)
        || parameter_list.whichEOS < 0) {
        music_message << "EOS_to_use unspecified or invalid option: "
                      << parameter_list.whichEOS;
        music_message.flush("error");
        exit(1);
    }

    if (parameter_list.whichEOS > 1 && parameter_list.whichEOS < 7
        && parameter_list.NumberOfParticlesToInclude > 320) {
        music_message << "Invalid option for number_of_particles_to_include:"
                      << parameter_list.NumberOfParticlesToInclude;
        music_message.flush("error");
        exit(1);
    }

    if (parameter_list.freezeOutMethod != 4) {
        music_message << "Invalid option for freeze_out_method: "
                      << parameter_list.freezeOutMethod;
        music_message.flush("error");
        exit(1);
    }

    if (parameter_list.facTau <= 0) {
        music_message << "average_surface_over_this_many_time_steps <= 0: "
                      << parameter_list.facTau;
        exit(1);
    }

    double freeze_dtau = parameter_list.facTau * parameter_list.delta_tau;
    if (freeze_dtau > 1.) {
        music_message << "freeze-out time setp is too large! "
                      << "freeze_dtau = " << freeze_dtau
                      << ", hydro_dtau = " << parameter_list.delta_tau
                      << ", average_surface_over_this_many_time_steps = "
                      << parameter_list.facTau;
        music_message.flush("warning");
    }

    if (parameter_list.fac_x <= 0) {
        music_message << "freeze out every x step <= 0: "
                      << parameter_list.fac_x;
        music_message.flush("error");
        exit(1);
    }

    if (parameter_list.fac_eta <= 0) {
        music_message << "freeze out every eta step <= 0: "
                      << parameter_list.fac_eta;
        music_message.flush("error");
        exit(1);
    }

    if (parameter_list.nx != parameter_list.ny) {
        music_message << "Grid size in x is not equal to grid size in y!";
        music_message.flush("warning");
    }

    // the string sources with a dynamic grid and the event-averaged source
    // (132, the grid of its file) set the grid themselves
    if (parameter_list.neta < 2 && !parameter_list.boost_invariant
        && !parameter_list.dynamicGridDetermination
        && parameter_list.Initial_profile != 132) {
        music_message << "Grid size in eta = " << parameter_list.neta
                      << "is too small for a (3+1)-d run! "
                      << "Please increase Grid_size_in_eta to be "
                      << "larger than 2 at least!";
        music_message.flush("error");
        exit(1);
    }

    if (parameter_list.boost_invariant && parameter_list.neta > 1) {
        music_message << "Grid size in eta is set to " << parameter_list.neta
                      << " for a (2+1)-d simulation! "
                      << "This is redundant! Reset neta to 1! ";
        music_message.flush("warning");
        parameter_list.neta = 1;
    }

    if (parameter_list.boost_invariant) {
        music_message << "For a (2+1)-d simulation, "
                      << "reset deta = 0.1 and eta_size = 0.0";
        music_message.flush("info");
        parameter_list.delta_eta = 0.1;
        parameter_list.eta_size = 0.0;
        parameter_list.eta_min = std::numeric_limits<double>::quiet_NaN();
    }

    check_parameter_denominators(parameter_list);

    // reset_dtau_use_CFL_condition: read it unconditionally, because the
    // initial-condition and source code also check it after changing dx
    bool reset_dtau_use_CFL_condition = true;
    {
        const int temp_CFL_condition =
            getParameter(input_file, "reset_dtau_use_CFL_condition", 1);
        if (temp_CFL_condition == 0) reset_dtau_use_CFL_condition = false;
    }
    parameter_list.resetDtau = reset_dtau_use_CFL_condition;

    if (parameter_list.delta_tau / parameter_list.delta_x
        > parameter_list.dtaudxRatio) {
        music_message << "Warning: Delta_Tau = " << parameter_list.delta_tau
                      << " maybe too large! ";
        music_message.flush("warning");

        if (reset_dtau_use_CFL_condition) {
            music_message.info("reset dtau using CFL condition.");
            double dtau_CFL = std::min(
                parameter_list.delta_x * parameter_list.dtaudxRatio,
                parameter_list.delta_y * parameter_list.dtaudxRatio);
            if (!parameter_list.boost_invariant) {
                dtau_CFL = (std::min(
                    dtau_CFL, parameter_list.tau0 * parameter_list.delta_eta
                                  * parameter_list.dtaudxRatio));
            }
            parameter_list.delta_tau = dtau_CFL;
            parameter_list.nt = static_cast<int>(
                parameter_list.tau_size / (parameter_list.delta_tau) + 0.5);
            music_message << "Time step size = "
                          << parameter_list.delta_tau;
            music_message.flush("info");
            music_message << "Number of time steps required = "
                          << parameter_list.nt;
            music_message.flush("info");
        }
    }

    if (parameter_list.min_pt > parameter_list.max_pt) {
        music_message << "min_pt = " << parameter_list.min_pt << " > "
                      << "max_pt = " << parameter_list.max_pt;
        music_message.flush("error");
        exit(1);
    }

    if (parameter_list.phi_steps < 20) {
        music_message << "phi_steps = " << parameter_list.phi_steps
                      << " is too small for computing vn, "
                      << "please increase to at least 40!";
        music_message.flush("error");
        exit(1);
    }

    if (parameter_list.rk_order > 2 || parameter_list.rk_order < 0) {
        music_message << "Invalid option for Runge_Kutta_order: "
                      << parameter_list.rk_order;
        music_message.flush("error");
        exit(1);
    }
    if (parameter_list.rk_order != 2) {
        music_message << "Runge-Kutta order = " << parameter_list.rk_order;
        music_message.flush("info");
    }

    if (parameter_list.face_reconstruction != 0
        && parameter_list.face_reconstruction != 1) {
        music_message << "face_reconstruction = "
                      << parameter_list.face_reconstruction
                      << " is not supported, it must be 0 or 1";
        music_message.flush("error");
        exit(1);
    }
    if (parameter_list.minmod_theta < 1. || parameter_list.minmod_theta > 2.) {
        music_message << "minmod = " << parameter_list.minmod_theta
                      << " is out of allowed range [1., 2]";
        music_message.flush("error");
        exit(1);
    }

    if (!parameter_list.turn_on_shear && parameter_list.shear_to_s > 0) {
        music_message << "non-zero eta/s = " << parameter_list.shear_to_s
                      << " is set with "
                      << "Include_Shear_Visc = " << parameter_list.turn_on_shear
                      << ". Please check you want to run ideal hydro!";
        music_message.flush("warning");
    }

    if (!parameter_list.turn_on_shear && parameter_list.include_deltaf == 1) {
        music_message << "hydro with zero shear viscosity does not need "
                      << "shear delta f in Cooper-Frye! ";
        music_message << "input Include_deltaf = "
                      << parameter_list.include_deltaf
                      << ". Now rewrite it to 0!";
        music_message.flush("warning");
        parameter_list.include_deltaf = 0;
    }

    if (!parameter_list.turn_on_bulk && parameter_list.include_deltaf_bulk) {
        music_message << "hydro with zero bulk viscosity does not need "
                      << "bulk delta f in Cooper-Frye!";
        music_message << "input Include_deltaf_bulk = "
                      << parameter_list.include_deltaf_bulk
                      << ". Now rewrite it to 0!";
        music_message.flush("warning");
        parameter_list.include_deltaf_bulk = false;
    }

    if (parameter_list.turn_on_EM_emission) {
#ifndef MUSIC_WITH_PHOTON_EMISSION
        music_message.error(
            "turn_on_EM_emission requires -Dphoton_emission=ON.");
        exit(1);
#endif
        if (parameter_list.mode != 1 && parameter_list.mode != 2) {
            music_message.error(
                "turn_on_EM_emission requires hydro mode 1 or 2.");
            exit(1);
        }
        if (parameter_list.emission_every_N_timesteps < 1
            || parameter_list.emission_every_N_x < 1
            || parameter_list.emission_every_N_y < 1
            || parameter_list.emission_every_N_eta < 1) {
            music_message.error("EM emission strides must be positive.");
            exit(1);
        }
        if (!(parameter_list.emission_emin >= 0.)) {
            music_message.error("emission_emin must be non-negative.");
            exit(1);
        }
        const double low = parameter_list.EM_Rate_T_sw;
        const double high = parameter_list.EM_Rate_T_sw_high;
        if (!(0.140 <= low && low <= high && high <= 0.180)) {
            music_message.error(
                "Require 0.140 <= EM_Rate_T_sw <= EM_Rate_T_sw_high <= 0.180 "
                "GeV.");
            exit(1);
        }
        if (parameter_list.EM_np < 1 || parameter_list.EM_nphi < 1
            || parameter_list.EM_nrapidity < 1 || parameter_list.EM_nMInv < 1
            || parameter_list.EM_vnOrder < 1) {
            music_message.error("EM momentum grid sizes must be positive.");
            exit(1);
        }
        if (parameter_list.EM_nphi < 2 * parameter_list.EM_vnOrder - 1) {
            music_message.error(
                "EM_nphi must be at least 2*EM_vnOrder - 1 to resolve the "
                "requested harmonics.");
            exit(1);
        }
        if (!(parameter_list.EMRate_alphaS > 0.)
            || !std::isfinite(parameter_list.EMRate_alphaS)) {
            music_message.error("EMRate_alphaS must be positive.");
            exit(1);
        }
        if (parameter_list.EM_dilepton_rate_order != 0
            && parameter_list.EM_dilepton_rate_order != 1) {
            music_message.error(
                "EM_dilepton_rate_order must be 0 (LO) or 1 (NLO).");
            exit(1);
        }
        const auto orderedRange = [](double low, double high) {
            return std::isfinite(low) && std::isfinite(high) && low <= high;
        };
        if (parameter_list.EM_photon_q_i < 0.
            || parameter_list.EM_photon_q_i == parameter_list.EM_photon_q_f
            || !orderedRange(
                parameter_list.EM_photon_q_i, parameter_list.EM_photon_q_f)
            || !orderedRange(
                parameter_list.EM_photon_y_i, parameter_list.EM_photon_y_f)
            || parameter_list.EM_dilepton_mass_i < 0.
            || !orderedRange(
                parameter_list.EM_dilepton_mass_i,
                parameter_list.EM_dilepton_mass_f)
            || !orderedRange(
                parameter_list.EM_dilepton_y_i,
                parameter_list.EM_dilepton_y_f)) {
            music_message.error(
                "Invalid EM momentum or invariant-mass acceptance.");
            exit(1);
        }
        if (!std::isfinite(parameter_list.EM_delta_y_max)) {
            music_message.error("EM_delta_y_max must be finite.");
            exit(1);
        }
        if (parameter_list.EM_dileptonType != 0
            && parameter_list.EM_dileptonType != 1) {
            music_message.error(
                "EM_dileptonType must be 0 (electron) or 1 (muon).");
            exit(1);
        }
    }

    if (parameter_list.output_evolution_every_N_timesteps <= 0) {
        music_message.error("output_evolution_every_N_timesteps < 0!");
        exit(1);
    }

    if (parameter_list.output_evolution_every_N_x <= 0) {
        music_message.error("output_evolution_every_N_x < 0!");
        exit(1);
    }

    if (parameter_list.output_evolution_every_N_y <= 0) {
        music_message.error("output_evolution_every_N_y < 0!");
        exit(1);
    }

    if (parameter_list.output_evolution_every_N_eta <= 0) {
        music_message.error("output_evolution_every_N_eta < 0!");
        exit(1);
    }

    if (parameter_list.dNdy_y_min > parameter_list.dNdy_y_max) {
        music_message << "dNdy_y_min = " << parameter_list.dNdy_y_min << " < "
                      << "dNdy_y_max = " << parameter_list.dNdy_y_max << "!";
        music_message.flush("error");
        exit(1);
    }

    if (parameter_list.output_OAM_density_Evolution < 0
        || parameter_list.output_OAM_density_Evolution > 2) {
        music_message << "output_OAM_density_Evolution must be 0, 1, or 2";
        music_message.flush("error");
        exit(1);
    }

    if (parameter_list.string_tilt_update
        && parameter_list.stringTransverseShiftFrac > 0.0) {
        music_message << "while string_tilt_update is turned on, "
                         "StringTransverseShiftFrac cannot be  > 0 ";
        music_message.flush("error");
        exit(1);
    }

    if (parameter_list.dNdy_eta_min > parameter_list.dNdy_eta_max) {
        music_message << "dNdy_eta_min = " << parameter_list.dNdy_eta_min
                      << " < "
                      << "dNdy_eta_max = " << parameter_list.dNdy_eta_max
                      << "!";
        music_message.flush("error");
        exit(1);
    }

    if (parameter_list.dNdyptdpt_y_min > parameter_list.dNdyptdpt_y_max) {
        music_message << "dNdyptdpt_y_min = " << parameter_list.dNdyptdpt_y_min
                      << " < "
                      << "dNdyptdpt_y_max = " << parameter_list.dNdyptdpt_y_max
                      << "!";
        music_message.flush("error");
        exit(1);
    }

    if (parameter_list.dNdyptdpt_eta_min > parameter_list.dNdyptdpt_eta_max) {
        music_message << "dNdyptdpt_eta_min = "
                      << parameter_list.dNdyptdpt_eta_min << " < "
                      << "dNdyptdpt_eta_max = "
                      << parameter_list.dNdyptdpt_eta_max << "!";
        music_message.flush("error");
        exit(1);
    }

    music_message << "Finished checking input parameter list. "
                  << "Everything looks reasonable so far " << emoji::success()
                  << emoji::thumbup() << emoji::beer() << emoji::beer()
                  << emoji::beerclinking() << emoji::beerclinking();
    music_message.flush("info");
}

std::string parameterFileName() { return ("music_parameters.dat"); }

//! the entries of the input file before EndOfData (lower case)
static std::vector<std::string> inputFileEntries(
    const std::string &input_file) {
    std::vector<std::string> names;
    std::ifstream input(input_file.c_str());
    std::string line;
    while (std::getline(input, line)) {
        std::stringstream entry(line.substr(0, line.find('#')));
        std::string name;
        if (!(entry >> name)) continue;
        name = Util::convert_to_lowercase(name);
        if (name == "endofdata") break;
        names.push_back(name);
    }
    return (names);
}

void writeDefaultInputFile(const InitData &DATA, const std::string &filename) {
    std::ofstream out(filename.c_str());
    if (!out) {
        music_message << "can not write the default input file " << filename;
        music_message.flush("error");
        exit(1);
    }
    out << "# MUSIC input parameters with their default values";
#ifdef GIT_COMMIT_HASH
    out << " (commit " << GIT_COMMIT_HASH << ")";
#endif
    out << "\n# Descriptions: utilities/music_parameters_dict.py\n";
    // the grid counts are commented out: a count given in the input also
    // caps the grid that the string sources size (Initial_profile 13, 131)
    const char *gridNames[3] = {
        "grid_size_in_x", "grid_size_in_y", "grid_size_in_eta"};
    const int gridCounts[3] = {DATA.nx, DATA.ny, DATA.neta};
    for (const auto &l : Util::parameterLookups()) {
        const std::string name = Util::convert_to_lowercase(l.name);
        int axis = -1;
        for (int i = 0; i < 3; i++)
            if (name == gridNames[i]) axis = i;
        if (axis >= 0) {
            out << "# " << l.name << " " << gridCounts[axis]
                << "  # default; when given, it caps the string-source grid\n";
        } else if (
            l.source == Util::ParameterLookup::kDefault && l.defaultKnown) {
            out << l.name << " " << l.value << "\n";
        } else {
            out << "# " << l.name << " (no default)\n";
        }
    }
    out << "EndOfData\n";
}

void writeParameterFile(
    const InitData &DATA, const std::string &input_file,
    const std::string &filename) {
    std::ofstream out(filename.c_str());
    if (!out) {
        music_message << "can not write the parameter file " << filename;
        music_message.flush("warning");
        return;
    }
    out << "# MUSIC parameters of this run";
#ifdef GIT_COMMIT_HASH
    out << " (built from commit " << GIT_COMMIT_HASH << ")";
#endif
    out << "\n# input file: " << input_file << "\n#\n"
        << "# [input] every parameter MUSIC looked up, in the order read, "
           "with\n"
        << "# the defaults filled in: this part is an input file for the same\n"
        << "# run. The values set later through set_parameter are marked.\n";
    std::vector<std::string> used;
    for (const auto &l : Util::parameterLookups()) {
        used.push_back(Util::convert_to_lowercase(l.name));
        if (l.source == Util::ParameterLookup::kInput) {
            out << l.name << " " << l.value << "\n";
        } else if (l.source == Util::ParameterLookup::kSetParameter) {
            out << l.name << " " << l.value << "  # set_parameter\n";
        } else if (!l.defaultKnown) {
            out << "# " << l.name << ": not in the input, see [run]\n";
        } else if (l.ambiguousDefault) {
            out << "# " << l.name << " " << l.value
                << "  # default, which depends on other parameters\n";
        } else {
            out << l.name << " " << l.value << "  # default\n";
        }
    }
    out << "EndOfData\n#\n"
        << "# [unused] entries of the input file that MUSIC does not read\n";
    for (const auto &name : inputFileEntries(input_file)) {
        if (std::find(used.begin(), used.end(), name) == used.end())
            out << "# " << name << "\n";
    }
    out << "#\n# [run] the values the run uses, after the defaults, the "
           "checks\n"
        << "# and the set-up of the initial state (InitData). beastMode >= 2\n"
        << "# changes delta_tau (and 3 the transverse grid) during the run.\n";
    const auto field = [&out](const char *name, const std::string &value) {
        out << name << " " << value << "\n";
    };
    field("echo_level", std::to_string(DATA.echo_level));
    field("reRunHydro", std::to_string(DATA.reRunHydro));
    field("reRunCount", std::to_string(DATA.reRunCount));
    field("beastMode", std::to_string(DATA.beastMode));
    field(
        "dynamicGridDetermination",
        std::to_string(DATA.dynamicGridDetermination));
    field("mode", std::to_string(DATA.mode));
    field("initName", DATA.initName);
    field("string_tilt_update", std::to_string(DATA.string_tilt_update));
    field("initName_TA", DATA.initName_TA);
    field("initName_TB", DATA.initName_TB);
    field("initName_participants", DATA.initName_participants);
    field("nucleonWidth", Util::shortestDouble(DATA.nucleonWidth));
    field("initName_AMPT", DATA.initName_AMPT);
    field("gridPadding", Util::shortestDouble(DATA.gridPadding));
    field(
        "beastModeCoarsenTolerance",
        Util::shortestDouble(DATA.beastModeCoarsenTolerance));
    field(
        "beastModeMaxCoarsenFactor",
        std::to_string(DATA.beastModeMaxCoarsenFactor));
    field("vacuumSkipEnergy", Util::shortestDouble(DATA.vacuumSkipEnergy));
    field("seed", std::to_string(DATA.seed));
    field("ecm", Util::shortestDouble(DATA.ecm));
    field("beam_rapidity", Util::shortestDouble(DATA.beam_rapidity));
    field(
        "initial_eta_rhob_profile",
        std::to_string(DATA.initial_eta_rhob_profile));
    field("eta_fall_off", Util::shortestDouble(DATA.eta_fall_off));
    field("eta_flat", Util::shortestDouble(DATA.eta_flat));
    field("eta_m", Util::shortestDouble(DATA.eta_m));
    field("tilted_fraction", Util::shortestDouble(DATA.tilted_fraction));
    field("eta_rhob_0", Util::shortestDouble(DATA.eta_rhob_0));
    field("eta_rhob_width", Util::shortestDouble(DATA.eta_rhob_width));
    field(
        "eta_rhob_plateau_height",
        Util::shortestDouble(DATA.eta_rhob_plateau_height));
    field("eta_rhob_width_1", Util::shortestDouble(DATA.eta_rhob_width_1));
    field("eta_rhob_width_2", Util::shortestDouble(DATA.eta_rhob_width_2));
    field("eta_rhob_asym", Util::shortestDouble(DATA.eta_rhob_asym));
    field("yL_frac", Util::shortestDouble(DATA.yL_frac));
    field("omega_rhob", Util::shortestDouble(DATA.omega_rhob));
    field("Initial_profile", std::to_string(DATA.Initial_profile));
    field("initializeEntropy", std::to_string(DATA.initializeEntropy));
    field("string_dump_mode", std::to_string(DATA.string_dump_mode));
    field(
        "string_quench_factor",
        Util::shortestDouble(DATA.string_quench_factor));
    field(
        "parton_quench_factor",
        Util::shortestDouble(DATA.parton_quench_factor));
    field("stringSourceSigmaX", Util::shortestDouble(DATA.stringSourceSigmaX));
    field(
        "stringSourceSigmaEta",
        Util::shortestDouble(DATA.stringSourceSigmaEta));
    field("stringSourceTauMax", Util::shortestDouble(DATA.stringSourceTauMax));
    field(
        "stringBaryonRestMass",
        Util::shortestDouble(DATA.stringBaryonRestMass));
    field(
        "stringChargeRestMass",
        Util::shortestDouble(DATA.stringChargeRestMass));
    field(
        "stringTransverseShiftFrac",
        Util::shortestDouble(DATA.stringTransverseShiftFrac));
    field("preEqFlowFactor", Util::shortestDouble(DATA.preEqFlowFactor));
    field("nx", std::to_string(DATA.nx));
    field("ny", std::to_string(DATA.ny));
    field("neta", std::to_string(DATA.neta));
    field("nt", std::to_string(DATA.nt));
    out << "inputGridPoints " << DATA.inputGridPoints[0] << " "
        << DATA.inputGridPoints[1] << " " << DATA.inputGridPoints[2] << "\n";
    field("x_size", Util::shortestDouble(DATA.x_size));
    field("x_min", Util::shortestDouble(DATA.xMin()));
    field("y_size", Util::shortestDouble(DATA.y_size));
    field("y_min", Util::shortestDouble(DATA.yMin()));
    field("eta_size", Util::shortestDouble(DATA.eta_size));
    field("eta_min", Util::shortestDouble(DATA.eta_min));
    field("tau_size", Util::shortestDouble(DATA.tau_size));
    field("tau0", Util::shortestDouble(DATA.tau0));
    field("delta_x", Util::shortestDouble(DATA.delta_x));
    field("delta_y", Util::shortestDouble(DATA.delta_y));
    field("delta_eta", Util::shortestDouble(DATA.delta_eta));
    field("delta_tau", Util::shortestDouble(DATA.delta_tau));
    field("dtaudxRatio", Util::shortestDouble(DATA.dtaudxRatio));
    field("resetDtau", std::to_string(DATA.resetDtau));
    field("rk_order", std::to_string(DATA.rk_order));
    field("minmod_theta", Util::shortestDouble(DATA.minmod_theta));
    field("face_reconstruction", std::to_string(DATA.face_reconstruction));
    field("gpu_backend", std::to_string(DATA.gpu_backend));
    field("gpu_float", std::to_string(DATA.gpu_float));
    field("gpu_store_q", std::to_string(DATA.gpu_store_q));
    field("sFactor", Util::shortestDouble(DATA.sFactor));
    field("preEqVisFactor", Util::shortestDouble(DATA.preEqVisFactor));
    field("whichEOS", std::to_string(DATA.whichEOS));
    field("boost_invariant", std::to_string(DATA.boost_invariant));
    field(
        "output_initial_density_profiles",
        std::to_string(DATA.output_initial_density_profiles));
    field("facTau", std::to_string(DATA.facTau));
    field("fac_x", std::to_string(DATA.fac_x));
    field("fac_y", std::to_string(DATA.fac_y));
    field("fac_eta", std::to_string(DATA.fac_eta));
    field("alpha_max", std::to_string(DATA.alpha_max));
    field("turn_on_rhob", std::to_string(DATA.turn_on_rhob));
    field("turn_on_QS", std::to_string(DATA.turn_on_QS));
    field(
        "use_rhoQS_to_rhoB_ratios",
        std::to_string(DATA.use_rhoQS_to_rhoB_ratios));
    field("ratio_q", Util::shortestDouble(DATA.ratio_q));
    field("ratio_s", Util::shortestDouble(DATA.ratio_s));
    field("viscosity_flag", std::to_string(DATA.viscosity_flag));
    field("turn_on_shear", std::to_string(DATA.turn_on_shear));
    field("turn_on_bulk", std::to_string(DATA.turn_on_bulk));
    field("turn_on_bulk_chem", std::to_string(DATA.turn_on_bulk_chem));
    field("turn_on_diff", std::to_string(DATA.turn_on_diff));
    field("shear_to_s", Util::shortestDouble(DATA.shear_to_s));
    field(
        "quest_revert_strength",
        Util::shortestDouble(DATA.quest_revert_strength));
    field("Du_from_ideal_EoM", std::to_string(DATA.Du_from_ideal_EoM));
    field(
        "Du_from_ideal_EoM_e_dilute",
        Util::shortestDouble(DATA.Du_from_ideal_EoM_e_dilute));
    field(
        "FlagResumTransportCoeff",
        std::to_string(DATA.FlagResumTransportCoeff));
    field(
        "resumTransCoeffAlpha",
        Util::shortestDouble(DATA.resumTransCoeffAlpha));
    field("FlagCausalityMethod", std::to_string(DATA.FlagCausalityMethod));
    field(
        "T_dependent_shear_to_s", std::to_string(DATA.T_dependent_shear_to_s));
    field(
        "muB_dependent_shear_to_s",
        std::to_string(DATA.muB_dependent_shear_to_s));
    field("shear_muBf0p2", Util::shortestDouble(DATA.shear_muBf0p2));
    field("shear_muBf0p4", Util::shortestDouble(DATA.shear_muBf0p4));
    field("shear_muBDep_alpha", Util::shortestDouble(DATA.shear_muBDep_alpha));
    field("shear_muBDep_slope", Util::shortestDouble(DATA.shear_muBDep_slope));
    field("shear_muBDep_scale", Util::shortestDouble(DATA.shear_muBDep_scale));
    field("shear_2_min", Util::shortestDouble(DATA.shear_2_min));
    field("shear_2_slope", Util::shortestDouble(DATA.shear_2_slope));
    field("shear_2_curv", Util::shortestDouble(DATA.shear_2_curv));
    field(
        "shear_3_T_kink_in_GeV",
        Util::shortestDouble(DATA.shear_3_T_kink_in_GeV));
    field(
        "shear_3_low_T_slope_in_GeV",
        Util::shortestDouble(DATA.shear_3_low_T_slope_in_GeV));
    field(
        "shear_3_high_T_slope_in_GeV",
        Util::shortestDouble(DATA.shear_3_high_T_slope_in_GeV));
    field("shear_3_at_kink", Util::shortestDouble(DATA.shear_3_at_kink));
    field("T_dependent_bulk_to_s", std::to_string(DATA.T_dependent_bulk_to_s));
    field(
        "bulk_2_normalisation",
        Util::shortestDouble(DATA.bulk_2_normalisation));
    field(
        "bulk_2_width_in_GeV", Util::shortestDouble(DATA.bulk_2_width_in_GeV));
    field("bulk_2_peak_in_GeV", Util::shortestDouble(DATA.bulk_2_peak_in_GeV));
    field("bulk_3_max", Util::shortestDouble(DATA.bulk_3_max));
    field(
        "bulk_3_width_in_GeV", Util::shortestDouble(DATA.bulk_3_width_in_GeV));
    field(
        "bulk_3_T_peak_in_GeV",
        Util::shortestDouble(DATA.bulk_3_T_peak_in_GeV));
    field(
        "bulk_3_lambda_asymm", Util::shortestDouble(DATA.bulk_3_lambda_asymm));
    field("bulk_10_max", Util::shortestDouble(DATA.bulk_10_max));
    field("bulk_10_max_muB0p2", Util::shortestDouble(DATA.bulk_10_max_muB0p2));
    field("bulk_10_max_muB0p4", Util::shortestDouble(DATA.bulk_10_max_muB0p4));
    field("bulk_10_width_high", Util::shortestDouble(DATA.bulk_10_width_high));
    field("bulk_10_width_low", Util::shortestDouble(DATA.bulk_10_width_low));
    field("bulk_10_Tpeak", Util::shortestDouble(DATA.bulk_10_Tpeak));
    field(
        "bulk_10_Tpeak_muBcurv",
        Util::shortestDouble(DATA.bulk_10_Tpeak_muBcurv));
    field(
        "shear_relax_time_factor",
        Util::shortestDouble(DATA.shear_relax_time_factor));
    field(
        "bulk_relax_time_factor",
        Util::shortestDouble(DATA.bulk_relax_time_factor));
    field("bulk_relaxation_type", std::to_string(DATA.bulk_relaxation_type));
    field(
        "include_second_order_terms",
        std::to_string(DATA.include_second_order_terms));
    field(
        "include_vorticity_terms",
        std::to_string(DATA.include_vorticity_terms));
    field("output_vorticity", std::to_string(DATA.output_vorticity));
    field("kappa_coefficient", Util::shortestDouble(DATA.kappa_coefficient));
    field("chem_rate_C", Util::shortestDouble(DATA.chem_rate_C));
    field("outputEvolutionData", std::to_string(DATA.outputEvolutionData));
    field(
        "store_hydro_info_in_memory",
        std::to_string(DATA.store_hydro_info_in_memory));
    field("turn_on_EM_emission", std::to_string(DATA.turn_on_EM_emission));
    field("emission_parameter_file", DATA.emission_parameter_file);
    field(
        "emission_every_N_timesteps",
        std::to_string(DATA.emission_every_N_timesteps));
    field("emission_every_N_x", std::to_string(DATA.emission_every_N_x));
    field("emission_every_N_y", std::to_string(DATA.emission_every_N_y));
    field("emission_every_N_eta", std::to_string(DATA.emission_every_N_eta));
    field("emission_emin", Util::shortestDouble(DATA.emission_emin));
    field("EM_Rate_T_sw", Util::shortestDouble(DATA.EM_Rate_T_sw));
    field("EM_Rate_T_sw_high", Util::shortestDouble(DATA.EM_Rate_T_sw_high));
    field("EM_include_viscosity", std::to_string(DATA.EM_include_viscosity));
    field("EM_turn_on_muB", std::to_string(DATA.EM_turn_on_muB));
    field("EM_photon_q_i", Util::shortestDouble(DATA.EM_photon_q_i));
    field("EM_photon_q_f", Util::shortestDouble(DATA.EM_photon_q_f));
    field("EM_photon_y_i", Util::shortestDouble(DATA.EM_photon_y_i));
    field("EM_photon_y_f", Util::shortestDouble(DATA.EM_photon_y_f));
    field("EM_delta_y_max", Util::shortestDouble(DATA.EM_delta_y_max));
    field("EM_dilepton_mass_i", Util::shortestDouble(DATA.EM_dilepton_mass_i));
    field("EM_dilepton_mass_f", Util::shortestDouble(DATA.EM_dilepton_mass_f));
    field("EM_dilepton_y_i", Util::shortestDouble(DATA.EM_dilepton_y_i));
    field("EM_dilepton_y_f", Util::shortestDouble(DATA.EM_dilepton_y_f));
    field("EM_dileptonType", std::to_string(DATA.EM_dileptonType));
    field("EM_np", std::to_string(DATA.EM_np));
    field("EM_nphi", std::to_string(DATA.EM_nphi));
    field("EM_nrapidity", std::to_string(DATA.EM_nrapidity));
    field("EM_nMInv", std::to_string(DATA.EM_nMInv));
    field("EM_vnOrder", std::to_string(DATA.EM_vnOrder));
    field("EMRate_alphaS", Util::shortestDouble(DATA.EMRate_alphaS));
    field("EM_turn_on_dilepton", std::to_string(DATA.EM_turn_on_dilepton));
    field(
        "EM_dilepton_rate_order", std::to_string(DATA.EM_dilepton_rate_order));
    field("output_movie_flag", std::to_string(DATA.output_movie_flag));
    field(
        "output_outofequilibriumsize",
        std::to_string(DATA.output_outofequilibriumsize));
    field("outputBinaryEvolution", std::to_string(DATA.outputBinaryEvolution));
    field(
        "output_hydro_debug_info",
        std::to_string(DATA.output_hydro_debug_info));
    field(
        "output_evolution_every_N_timesteps",
        std::to_string(DATA.output_evolution_every_N_timesteps));
    field(
        "output_evolution_every_N_x",
        std::to_string(DATA.output_evolution_every_N_x));
    field(
        "output_evolution_every_N_y",
        std::to_string(DATA.output_evolution_every_N_y));
    field(
        "output_evolution_every_N_eta",
        std::to_string(DATA.output_evolution_every_N_eta));
    field(
        "output_OAM_density_Evolution",
        std::to_string(DATA.output_OAM_density_Evolution));
    field(
        "output_hydro_params_header",
        std::to_string(DATA.output_hydro_params_header));
    field(
        "output_evolution_T_cut",
        Util::shortestDouble(DATA.output_evolution_T_cut));
    field(
        "output_evolution_e_cut",
        Util::shortestDouble(DATA.output_evolution_e_cut));
    field(
        "output_evolution_ideal_only",
        std::to_string(DATA.output_evolution_ideal_only));
    field("doFreezeOut", std::to_string(DATA.doFreezeOut));
    field("doFreezeOut_lowtemp", std::to_string(DATA.doFreezeOut_lowtemp));
    field(
        "freezeOutTauStartMax",
        Util::shortestDouble(DATA.freezeOutTauStartMax));
    field("freezeOutMethod", std::to_string(DATA.freezeOutMethod));
    field("TFO", Util::shortestDouble(DATA.TFO));
    field("useEpsFO", std::to_string(DATA.useEpsFO));
    field("epsFO_low", Util::shortestDouble(DATA.epsFO_low));
    field("N_freeze_out", std::to_string(DATA.N_freeze_out));
    field("eps_freeze_min", Util::shortestDouble(DATA.eps_freeze_min));
    field("eps_freeze_max", Util::shortestDouble(DATA.eps_freeze_max));
    field("freeze_eps_flag", std::to_string(DATA.freeze_eps_flag));
    field("freeze_list_filename", DATA.freeze_list_filename);
    field(
        "freeze_surface_in_binary",
        std::to_string(DATA.freeze_surface_in_binary));
    field("pseudofreeze", std::to_string(DATA.pseudofreeze));
    field("max_pseudorapidity", Util::shortestDouble(DATA.max_pseudorapidity));
    field("pseudo_steps", std::to_string(DATA.pseudo_steps));
    field("phi_steps", std::to_string(DATA.phi_steps));
    field("min_pt", Util::shortestDouble(DATA.min_pt));
    field("max_pt", Util::shortestDouble(DATA.max_pt));
    field("pt_steps", std::to_string(DATA.pt_steps));
    field(
        "NumberOfParticlesToInclude",
        std::to_string(DATA.NumberOfParticlesToInclude));
    field(
        "particleSpectrumNumber", std::to_string(DATA.particleSpectrumNumber));
    field("include_deltaf", std::to_string(DATA.include_deltaf));
    field("include_deltaf_qmu", std::to_string(DATA.include_deltaf_qmu));
    field("include_deltaf_bulk", std::to_string(DATA.include_deltaf_bulk));
    field("deltaf_14moments", std::to_string(DATA.deltaf_14moments));
    field("dNdy_y_min", Util::shortestDouble(DATA.dNdy_y_min));
    field("dNdy_y_max", Util::shortestDouble(DATA.dNdy_y_max));
    field("dNdy_eta_min", Util::shortestDouble(DATA.dNdy_eta_min));
    field("dNdy_eta_max", Util::shortestDouble(DATA.dNdy_eta_max));
    field("dNdy_nrap", std::to_string(DATA.dNdy_nrap));
    field("dNdyptdpt_y_min", Util::shortestDouble(DATA.dNdyptdpt_y_min));
    field("dNdyptdpt_y_max", Util::shortestDouble(DATA.dNdyptdpt_y_max));
    field("dNdyptdpt_eta_min", Util::shortestDouble(DATA.dNdyptdpt_eta_min));
    field("dNdyptdpt_eta_max", Util::shortestDouble(DATA.dNdyptdpt_eta_max));
}

}  // namespace ReadInParameters
