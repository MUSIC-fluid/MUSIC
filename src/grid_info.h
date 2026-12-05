// Copyright 2012 Bjoern Schenke, Sangyong Jeon, and Charles Gale
// Copyright 2014-2016 Chun Shen
#ifndef SRC_GRID_INFO_H_
#define SRC_GRID_INFO_H_

#include <string>

#include "HydroinfoMUSIC.h"
#include "cell.h"
#include "data.h"
#include "data_struct.h"
#include "eos.h"
#include "fields.h"
#include "pretty_ostream.h"
#include "u_derivative.h"

//! the maxima of e, n_B, n_Q, n_S and T over the grid (e, T in 1/fm^4 and
//! 1/fm); valid = false until a sweep filled them
struct GridMaxima {
    bool valid = false;
    double e = 0.0;
    double rhob = 0.0;
    double rhoq = -10.0;
    double rhos = -10.0;
    double T = 0.0;
};

class Cell_info {
  private:
    const InitData &DATA;
    const EOS &eos;
    U_derivative u_derivative_helper;
    pretty_ostream music_message {std::string("📊 Cell_info")};

    int deltaf_qmu_coeff_table_length_T;
    int deltaf_qmu_coeff_table_length_mu;
    double delta_qmu_coeff_table_T0;
    double delta_qmu_coeff_table_mu0;
    double delta_qmu_coeff_table_dT;
    double delta_qmu_coeff_table_dmu;
    double **deltaf_qmu_coeff_tb;
    int deltaf_coeff_table_14mom_length_T;
    int deltaf_coeff_table_14mom_length_mu;
    double delta_coeff_table_14mom_T0;
    double delta_coeff_table_14mom_mu0;
    double delta_coeff_table_14mom_dT;
    double delta_coeff_table_14mom_dmu;
    double **deltaf_coeff_tb_14mom_DPi;
    double **deltaf_coeff_tb_14mom_BPi;
    double **deltaf_coeff_tb_14mom_BPitilde;
    double **deltaf_coeff_tb_14mom_BV;
    double **deltaf_coeff_tb_14mom_DV;
    double **deltaf_coeff_tb_14mom_Bpi_shear;

    TJbVec outflow_flux;
    //! the loop of boundary_outflow_rate over the faces; values(j, ix, iy,
    //! ieta) gives the kOutflowVals values of the cell of face j
    template <typename Values>
    void outflowRate(
        int nx, int ny, int neta, const double tau, TJbVec &rate,
        const Values &values) const;
    // the outflow rate and tau of the previous conservation record: the
    // trapezoidal rule must span the elapsed tau, which differs from
    // delta_tau in the step where beastMode changes delta_tau
    TJbVec outflowRateLast_;
    double outflowTauLast_ = -1.;
    // the outflow rate at tau before beastMode remapped the grid: the fluid
    // left through the old grid faces until then
    TJbVec outflowRateBeforeRegrid_;
    double regridTau_ = -1.;

  public:
    Cell_info(const InitData &DATA_in, const EOS &eos_ptr_in);
    ~Cell_info();

    //! This function outputs a header files for JF and Gojko's EM programs
    void Output_hydro_information_header();

    //! This function outputs hydro evolution file in binary format
    void OutputEvolutionDataXYEta(Fields &arena, double tau);

    //! This function outputs hydro evolution file in binary format
    int OutputEvolutionDataXYEta_chun(Fields &arena, double tau);

    //! This function outputs hydro evolution file in binary format
    void OutputEvolutionDataXYEta_MLtraining(Fields &arena, double tau);

    //! This function outputs hydro evolution file in binary format for photon
    //! production
    void OutputEvolutionDataXYEta_photon(Fields &arena, double tau);

    //! This function outputs hydro evolution file in binary format
    void OutputEvolutionDataXYEta_vorticity(
        Fields &arena_curr, Fields &arena_prev, double tau);

    void load_deltaf_qmu_coeff_table(std::string filename);
    void load_deltaf_qmu_coeff_table_14mom(std::string filename);
    double get_deltaf_qmu_coeff(double T, double muB);
    double get_deltaf_coeff_14moments(double T, double muB, double type);

    //! This function computes the inverse Reynolds number for a given fluid
    //! cell at (ix, iy, ieta)
    void calculate_inverse_Reynolds_numbers(
        Fields &arena, const int Idx, const double P_local, double &R_pi,
        double &R_Pi) const;

    void OutputEvolution_Knudsen_Reynoldsnumbers(
        Fields &arena, const double tau) const;

    //! This function outputs files to check with Gubser flow solution
    void Gubser_flow_check_file(Fields &arena, const double tau);

    //! This function outputs files to cross check with 1+1D simulation
    void output_1p1D_check_file(Fields &arena, const double tau);

    //! This function prints to the screen the maximum local energy density,
    //! the maximum temperature in the current grid
    //! known (optional): the maxima of arena, from check_conservation_law
    void get_maximum_energy_density(
        Fields &arena, double &e_max, double &nB_max, double &Tmax,
        const GridMaxima *known = nullptr);

    //! This function outputs energy density and n_b for making movies
    void output_evolution_for_movie(Fields &arena, const double tau);

    //! This function outputs average T and mu_B as a function of proper tau
    //! within a given space-time rapidity range
    void output_average_phase_diagram_trajectory(
        const double tau, const double eta_min, const double eta_max,
        Fields &arena);

    //! This function outputs the vorticity tensor at a given tau
    void output_vorticity_distribution(
        Fields &arena_curr, Fields &arena_prev, const double tau,
        const double eta_min, const double eta_max);

    //! This function outputs the time evolution of the vorticity tensor
    void output_vorticity_time_evolution(
        Fields &arena_curr, Fields &arena_prev, const double tau,
        const double eta_min, const double eta_max);

    //! This function dumps the energy density and net baryon density
    void output_energy_density_and_rhob_disitrubtion(
        Fields &arena, std::string filename);

    //! This function writes OAM area densities Lmunu at a given proper time
    void compute_Lmunu(Fields &arena, Fields &arena_prev, const double tau);
    // ***
    //! This function dumps the energy density and the net densities
    void output_energy_density_and_netdens_disitrubtion(
        Fields &arena, std::string filename);
    // ***

    //! This function computes global angular momentum at a give proper time
    void compute_angular_momentum(
        Fields &arena, Fields &arena_prev, const double tau,
        const double eta_min, const double eta_max);

    //! This function checks the total energy and total net baryon number
    //! at a give proper time
    //! pressure (optional): the pressure of every cell of arena; maxima
    //! (optional): filled with the maxima of arena in the same sweep.
    //! The sums run over the (eta, x) rows in a fixed order, so the result
    //! does not depend on the number of threads.
    //! deviceRows (optional): the sums and maxima of every (eta, x) row
    //! from the device (DeviceHydro::conservationRows, 12 per row:
    //! N_B, N_Q, N_S, T^{tau t,x,y,z}, then the maxima of e, n_B, n_Q, n_S,
    //! T), in place of the sweep over arena; arena and arena_prev then only
    //! need their outermost cells (boundary_outflow_rate).
    //! outflowCurr, outflowPrev (optional): the cells of the outflow faces
    //! of arena and arena_prev (DeviceHydro::outflowFaces), in place of
    //! those outermost cells
    void check_conservation_law(
        Fields &arena, Fields &arena_prev, const double tau,
        const std::vector<double> *pressure = nullptr,
        GridMaxima *maxima = nullptr,
        const std::vector<double> *deviceRows = nullptr,
        const std::vector<double> *outflowCurr = nullptr,
        const std::vector<double> *outflowPrev = nullptr);

    //! rate at which E, Px, Py, Pz [GeV] and N_B leave the grid faces
    void boundary_outflow_rate(
        Fields &arena, const double tau, TJbVec &rate) const;
    //! the same from the values of the cells at the faces
    //! (kOutflowVals per face, in the order of outflowFace), as
    //! DeviceHydro::outflowFaces gathers them
    void boundary_outflow_rate(
        const std::vector<double> &faces, int nx, int ny, int neta,
        const double tau, TJbVec &rate) const;
    //! the values boundary_outflow_rate reads of a cell: e, rhob, rhoq,
    //! rhos, Pi, Pi_chem, u^0 ... u^3, W^0 ... W^13
    static constexpr int kOutflowVals = 24;
    //! the faces of the outflow: face j is the face normal to mu (1 = x,
    //! 2 = y, 3 = eta) on side 0 (-) or 1 (+) of the cell (ix, iy, ieta)
    static void outflowFace(
        int j, int nx, int ny, int neta, int &ix, int &iy, int &ieta, int &mu,
        int &side);
    static int outflowFaceCount(int nx, int ny, int neta);

    //! records the outflow rate of arena at tau before the grid is remapped
    //! (once per tau), for check_conservation_law
    void noteRegrid(Fields &arena, const double tau);

    //! This function outputs the evolution of hydrodynamic variables at a
    //! give fluid cell
    void monitor_a_fluid_cell(
        Fields &arena_curr, Fields &arena_prev, const int ix, const int iy,
        const int ieta, const double tau);

    //! This function outputs system's momentum anisotropy as a function of tau
    void output_momentum_anisotropy_vs_tau(
        const double tau, const double eta_min, const double eta_max,
        Fields &arena) const;

    //! This function outputs system's eccentricity and momentum anisotropy
    //! as functions of eta_s
    void output_momentum_anisotropy_vs_etas(
        const int itau, const double tau, Fields &arena) const;

    //! This function outputs hydro evolution file into memory for JETSCAPE
    void OutputEvolutionDataXYEta_memory(
        Fields &arena, const double tau, HydroinfoMUSIC &hydro_info_ptr);

    //! This function computes the pi^{\mu\nu} in the local rest frame
    //! and in the Cartisian coordinates
    void get_LRF_shear_stress_tensor(
        const Fields &cell, const int Idx, const double eta_s,
        ShearVisVecLRF &res);

    //! This function computes pi^{\mu\nu} in the Cartesian coordinates of
    //! the cell at space-time rapidity eta_s, as tt, tx, ty, tz, xx, xy, xz,
    //! yy, yz, zz
    void get_Cartesian_shear_stress_tensor(
        const Fields &arena, const int Idx, const double eta_s,
        std::array<double, 10> &res) const;
};

#endif  // SRC_GRID_INFO_H_
