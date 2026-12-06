// Copyright 2011 @ Bjoern Schenke, Sangyong Jeon, and Charles Gale
#ifndef SRC_DATA_H_
#define SRC_DATA_H_

#define SMALL (1.0e-16)

#include <stdio.h>
#include <stdlib.h>

#include <array>
#include <cmath>
#include <limits>
#include <string>

//! This is a data structure contains all the parameters for simulation
typedef struct init_data {
    std::array<std::array<double, 4>, 4> gmunu = {
        {{-1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}}};

    int echo_level;

    bool reRunHydro = false;
    int reRunCount = 0;

    int beastMode;
    bool dynamicGridDetermination;

    int mode;  //!< 1: do everything;
               //!< 2: do hydro evolution only;
               //!< 3: do calculation of thermal spectra only;
               //!< 4: do resonance decays only

    std::string initName;     //!< filename for initial condition T^{\mu\nu}
    bool string_tilt_update;  //! 0 => default StringTransverseShift
                              //! 1 => strings are tilited

    // parameters for Initial_profile == 11 || 111
    std::string initName_TA;  //!< filename for nuclear thickness function TA
    std::string initName_TB;  //!< filename for nuclear thickness function TB
    std::string initName_participants;  //!< filename for participant nucleons
    double nucleonWidth;

    // parameters for Initial_profile == 30
    std::string initName_AMPT;  //!< initial state filename from AMPT

    double gridPadding;  //!< grid padding size from user (default: 3 fm)
    //! beastMode 3: coarsen dx and dy when the relative curvature of e at
    //! twice the spacing is below this (energy-weighted mean over the cells
    //! above freeze-out); <= 0 keeps the fixed delta_tau < 0.05 schedule
    double beastModeCoarsenTolerance;
    //! Limit on scheduled coarsening of delta_tau, delta_x and delta_y,
    //! relative to the initial spacings (a power of 2).
    int beastModeMaxCoarsenFactor;
    //! vacuumSkipEnergy (GeV/fm^3, 0: off; default 1e-8 for beastMode 0,
    //! 1e-6 for beastMode 1, 1e-4 for beastMode >= 2): cells below it are
    //! vacuum. A
    //! face whose four stencil cells are vacuum gets zero flux, and a cell
    //! whose stencil (two cells along each axis) is all vacuum skips the
    //! face reconstructions and the viscous update: its T^{tau mu} gets the
    //! zero-flux update and W, Pi are only diluted by tau (Advance::AdvanceIt).
    //! Not while sources still deposit energy. See doc/vacuum_skip.md
    double vacuumSkipEnergy;
    //! extra grid cells added on each side when re-running hydro
    //! (Initial_profile 11/111/112/113; in number of cells, not fm)
    int reRunPaddingCells() const { return (10 * reRunCount); }

    //! random seed
    int seed;
    double ecm;  //!< collision energy [GeV]
    double beam_rapidity;

    int initial_eta_rhob_profile;
    // envelope function parameter for energy density in eta_s direction
    double eta_fall_off;
    double eta_flat;
    double eta_m;  // this is the extra parameter added for the envelope for the
                   // new energy density
    double tilted_fraction;  // this is the parameter that determines the
                             // fraction of shifted energy density
    // envelope function parameter for rhoB in eta_s direction
    double eta_rhob_0;               //!< peak position
    double eta_rhob_width;           //!< Gaussian width for profile == 1
    double eta_rhob_plateau_height;  //!< central plateau height profile == 2
    double eta_rhob_width_1;  //!< outside tail Gaussian width profile == 2
    double eta_rhob_width_2;  //!< inside Gaussian width profile == 2
    double eta_rhob_asym;
    double yL_frac;

    double omega_rhob;  // fraction between tilted and shifted baryon density
                        // profile

    int Initial_profile;     //! type of initial condition
    bool initializeEntropy;  //! flag to initial entropy or energy density

    int string_dump_mode;
    double string_quench_factor;
    double parton_quench_factor;
    double stringSourceSigmaX;
    double stringSourceSigmaEta;
    //! string sources later than this proper time (fm/c) are deposited
    //! at this time
    double stringSourceTauMax;
    //! rest mass (GeV) per unit baryon charge of a string: the baryon is put
    //! on its string and takes this rest mass (times cosh y_B) from its
    //! string's energy (0: off)
    double stringBaryonRestMass;
    //! rest mass (GeV) per unit electric charge of a string: the charge is
    //! put on its string and takes this rest mass (times cosh y_Q) from
    //! what its baryons leave of its string's energy (0: off)
    double stringChargeRestMass;
    double stringTransverseShiftFrac;
    double preEqFlowFactor;

    int nx;
    int ny;
    int neta;
    int nt;
    std::array<int, 3> inputGridPoints {};  // explicit x, y and eta counts

    double x_size;    //!< span between the outermost x cell centers [fm]
    double y_size;    //!< span between the outermost y cell centers [fm]
    double eta_size;  //!< span between the outermost eta cell centers
    // An unset origin uses the legacy symmetric bounds.
    double x_min = std::numeric_limits<double>::quiet_NaN();
    double y_min = std::numeric_limits<double>::quiet_NaN();
    double xMin() const { return std::isnan(x_min) ? -x_size / 2. : x_min; }
    double yMin() const { return std::isnan(y_min) ? -y_size / 2. : y_min; }
    double xMax() const { return xMin() + x_size; }
    double yMax() const { return yMin() + y_size; }
    double xAt(int ix) const { return xMin() + ix * delta_x; }
    double yAt(int iy) const { return yMin() + iy * delta_y; }
    double eta_min = std::numeric_limits<double>::quiet_NaN();
    double etaMin() const {
        return (std::isnan(eta_min) ? -eta_size / 2. : eta_min);
    }
    double etaMax() const { return etaMin() + (neta - 1) * delta_eta; }
    double etaAt(int ieta) const { return etaMin() + ieta * delta_eta; }
    double tau_size;  //!< tau_0 < tau < tau0+tau_size
    double tau0;

    double delta_x;
    double delta_y;
    double delta_eta;
    double delta_tau;
    double dtaudxRatio;

    bool resetDtau;

    int rk_order;
    double minmod_theta;

    //! what the KT face fluxes limit: 0 tau T^{tau mu} and tau J^tau,
    //! inverted back to (e, n, u) at each face side; 1 the primitive
    //! variables e, n_B, n_Q, n_S, u^x, u^y, u^eta, so the faces need no
    //! root solve. The default is 1 with beastMode > 0 and 0 otherwise.
    int face_reconstruction = 0;

    //! hydro on a device (src/device/device_hydro.h): 0 off, 1 the device
    //! kernels on the CPU, 2 Metal, 3 CUDA
    int gpu_backend = 0;
    //! 1: the device works in float (always so with Metal)
    bool gpu_float = false;
    //! 1: the device carries tau T^{tau mu}; -1 (default): 1 in float
    int gpu_store_q = -1;

    double sFactor;  //!< overall normalization on energy density profile

    //! A scale factor for initial shear and bulk viscous pressure
    double preEqVisFactor;

    int whichEOS;  //!< type of EoS
    //! flag for boost invariant simulations
    bool boost_invariant;

    //! flag to output initial density profile
    bool output_initial_density_profiles;

    //! skip step for freeze out surface finder
    int facTau;
    //! skip step for freeze out surface finder
    int fac_x;
    //! skip step for freeze out surface finder
    int fac_y;
    //! skip step for freeze out surface finder
    int fac_eta;

    int alpha_max;      //!< dimension of TJb
    bool turn_on_rhob;  //!< flag to include baryon current

    bool turn_on_QS;  //!< flag to include electric charge and strangeness
                      //!< currents
    //! rhoQ = ratio_q rhoB and rhoS = ratio_s rhoB in the Gubser flow
    //! initial state, and rhoQ = ratio_q rhoB for the string sources (input
    //! use_rhoQS_to_rhoB_ratios or use_BQ_ratios)
    bool use_rhoQS_to_rhoB_ratios;
    double ratio_q;  //!< ratio rhoq/rhob for electric charge initial conditions
                     //!< for Gubser Flow.
    double ratio_s;  //!< ratio rhos/rhob for strangeness initial conditions
                     //!< for Gubser Flow.

    //! flag to include viscosity in the simulation; when it is off,
    //! applyViscosityFlag clears turn_on_shear, turn_on_bulk,
    //! turn_on_bulk_chem and turn_on_diff at the start of the run
    bool viscosity_flag;
    bool turn_on_shear;      //!< flag to include shear viscosity
    bool turn_on_bulk;       //!< flag to include bulk viscosity
    bool turn_on_bulk_chem;  //!< flag to include bulk viscosity from chemical
                             //!< non-equilibrium
    bool turn_on_diff;       //!< flag to include net baryon diffusion
    double shear_to_s;       //!< value of specific shear viscosity

    double quest_revert_strength;
    //! 1: in dilute cells partial_tau u^i in sigma^{mu nu}, theta and Du^mu
    //! comes from the ideal equations of motion instead of a backward time
    //! difference
    bool Du_from_ideal_EoM;
    //! [GeV/fm^3] (default 0.003) the ideal equations of motion are used below
    //! this energy density and blended into the backward difference up to 5
    //! times it. Below ~0.001 a lumpy event is unstable with the smoothness
    //! guard at 4.
    double Du_from_ideal_EoM_e_dilute;
    bool FlagResumTransportCoeff;
    double resumTransCoeffAlpha;
    bool FlagCausalityMethod;

    //! flag to include temperature dependent eta/s(T)
    int T_dependent_shear_to_s;
    int muB_dependent_shear_to_s;

    double shear_muBf0p2;  //!< for piece-wise parameterization eta/s(muB)
    double shear_muBf0p4;  //!< for piece-wise parameterization eta/s(muB)

    double shear_muBDep_alpha;
    double shear_muBDep_slope;
    double shear_muBDep_scale;

    //! flag to control the temperature dependence of eta/s(T) if
    //! "T_dependent_shear_to_s==2"
    double shear_2_min;
    double shear_2_slope;
    double shear_2_curv;

    //! flag to control the temperature dependence of eta/s(T) if
    //! "T_dependent_shear_to_s==3"
    double shear_3_T_kink_in_GeV;
    double shear_3_low_T_slope_in_GeV;
    double shear_3_high_T_slope_in_GeV;
    double shear_3_at_kink;

    //! flag to include temperature dependent zeta/s(T)
    int T_dependent_bulk_to_s;

    //! flag to control the temperature dependence of zeta/s(T) if
    //! "T_dependent_bulk_to_s==2"
    double bulk_2_normalisation;
    double bulk_2_width_in_GeV;
    double bulk_2_peak_in_GeV;

    //! flag to control the temperature dependence of zeta/s(T) if
    //! "T_dependent_bulk_to_s==3"
    double bulk_3_max;
    double bulk_3_width_in_GeV;
    double bulk_3_T_peak_in_GeV;
    double bulk_3_lambda_asymm;

    //! flag to control the temperature dependence of zeta/s(T) if
    //! "T_dependent_bulk_to_s==10"
    double bulk_10_max;
    double bulk_10_max_muB0p2;
    double bulk_10_max_muB0p4;
    double bulk_10_width_high;     // GeV
    double bulk_10_width_low;      // GeV
    double bulk_10_Tpeak;          // GeV
    double bulk_10_Tpeak_muBcurv;  // GeV

    //! multiplicative factors for the relaxation times
    double shear_relax_time_factor;
    double bulk_relax_time_factor;

    //! Type of bulk relaxation time
    int bulk_relaxation_type;

    //! flag to include second order non-linear coupling terms
    bool include_second_order_terms;

    //! flag to include vorticity coupling terms in shear and diffusion
    bool include_vorticity_terms;

    //! flag to output vorticity evolution
    bool output_vorticity;

    //! coefficient related to the net baryon diff.
    double kappa_coefficient;

    //! chemical reaction rate constant for bulk viscosity from chemical
    //! non-equilibrium
    double chem_rate_C;

    //! decide whether to output the evolution data (1) or not (0)
    int outputEvolutionData;

    //! flag to store hydro evolution in memory for jetscape
    bool store_hydro_info_in_memory;

    bool turn_on_EM_emission = false;
    std::string emission_parameter_file = "photonParameters.input";
    int emission_every_N_timesteps = 1;
    int emission_every_N_x = 1;
    int emission_every_N_y = 1;
    int emission_every_N_eta = 1;
    // only cells with e > emission_emin emit; with turn_on_EM_emission the
    // run continues until every cell is below it (GeV/fm^3, 0: no cut)
    double emission_emin = 0.;
    double EM_Rate_T_sw = 0.180;       // GeV
    double EM_Rate_T_sw_high = 0.180;  // defaults to EM_Rate_T_sw
    bool EM_include_viscosity = true;
    bool EM_turn_on_muB = true;
    double EM_photon_q_i = 0.2;  // GeV
    double EM_photon_q_f = 4.0;
    double EM_photon_y_i = 0.;
    double EM_photon_y_f = 0.;
    // a cell emits only at momentum rapidities within EM_delta_y_max of its
    // longitudinal flow rapidity (<= 0: no cut)
    double EM_delta_y_max = 3.;
    double EM_dilepton_mass_i = 1.0;  // GeV
    double EM_dilepton_mass_f = 3.0;
    double EM_dilepton_y_i = 0.;
    double EM_dilepton_y_f = 1.0;
    int EM_dileptonType = 0;  // electron (0), muon (1)
    int EM_np = 12;
    int EM_nphi = 24;
    int EM_nrapidity = 1;
    int EM_nMInv = 11;
    int EM_vnOrder = 5;          // Fourier orders n = 0..EM_vnOrder-1
    double EMRate_alphaS = 0.2;  // QGP photon and dilepton rates
    bool EM_turn_on_dilepton = true;
    int EM_dilepton_rate_order = 1;  // QGP dilepton rate: LO (0), NLO (1)

    //! decide whether to output files for movie
    bool output_movie_flag;

    //! decide whether to output files for R_pi and R_Pi
    bool output_outofequilibriumsize;

    //! decide whether to output "evolution_xyeta.dat" and
    //! "evolution_Wmunu_over_shear_xyeta.dat" in binary format (1)
    //! or in text format (0)
    bool outputBinaryEvolution;

    bool output_hydro_debug_info;
    int output_evolution_every_N_timesteps;
    int output_evolution_every_N_x;
    int output_evolution_every_N_y;
    int output_evolution_every_N_eta;
    int output_OAM_density_Evolution;  //! output OAM area density evolution =>
                                       //! 0 to turn off,   1 for initial time
                                       //! step only , 2 for all time steps
    bool output_hydro_params_header;
    double output_evolution_T_cut;
    double output_evolution_e_cut;
    bool output_evolution_ideal_only;

    bool doFreezeOut;  //!< flag to output freeze-out surface

    //! flag to include low temperature cell at the initial time
    bool doFreezeOut_lowtemp;

    //! Maximum starting time for freeze-out surface
    double freezeOutTauStartMax;

    int freezeOutMethod;  //!< freeze-out method

    double TFO;  //!< freeze-out temperature. Used if useEpsFO=0

    bool useEpsFO;  //!< if 1, use energy density value
                    //!<       to define freeze out condition
                    //!< if 0 use temperature in TFO

    double epsFO_low;  //!< the lowest freeze-out energy density for the cold
                       //!< corona in GeV/fm^3
    int N_freeze_out;
    //! the freeze-out energy densities in GeV/fm^3, from eps_freeze_min to
    //! eps_freeze_max; both are eps_switch (or epsilon_freeze) for
    //! N_freeze_out = 1
    double eps_freeze_min;
    double eps_freeze_max;
    int freeze_eps_flag;
    std::string freeze_list_filename;
    bool freeze_surface_in_binary;

    // for calculation of spectra
    bool pseudofreeze;  //! flag to compute spectra in pseudorapdity
    double max_pseudorapidity;
    int pseudo_steps;
    int phi_steps;
    double min_pt;
    double max_pt;
    int pt_steps;

    //! # of resonances to include. maximum=319 (all up to 2 GeV)
    int NumberOfParticlesToInclude;

    //! number of particle for which the spectrum is to be computed.
    //! 0: all particles
    int particleSpectrumNumber;

    int include_deltaf;        //!< flag to include shear delta f
    bool include_deltaf_qmu;   //!< flag to include diffusion delta f
    bool include_deltaf_bulk;  //!< flag to include bulk delta f
    bool deltaf_14moments;     //!< use delta f from 14 moment approxmation

    // parameters for mode 13 and mode 14
    //! rapidity range for dN/dy as a function of y
    double dNdy_y_min;
    //! rapidity range for dN/dy as a function of y
    double dNdy_y_max;
    //! pseudo-rapidity range for dN/dy as a function of y
    double dNdy_eta_min;
    //! pseudo-rapidity range for dN/dy as a function of y
    double dNdy_eta_max;
    int dNdy_nrap;

    // the integrated rapidity range for dN/dypTdpT
    double dNdyptdpt_y_min;
    double dNdyptdpt_y_max;
    double dNdyptdpt_eta_min;
    double dNdyptdpt_eta_max;

    //! ideal hydro (viscosity_flag off) has no viscous components
    void applyViscosityFlag() {
        if (viscosity_flag) return;
        turn_on_shear = false;
        turn_on_bulk = false;
        turn_on_bulk_chem = false;
        turn_on_diff = false;
    }
} InitData;

#endif  // SRC_DATA_H_
