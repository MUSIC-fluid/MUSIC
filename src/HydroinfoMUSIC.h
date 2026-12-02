// Copyright Chun Shen @ 2018

#ifndef SRC_HYDROINFOMUSIC_H_
#define SRC_HYDROINFOMUSIC_H_

#include <string>
#include <vector>

#include "data.h"
#include "data_struct.h"
#include "pretty_ostream.h"

class HydroinfoMUSIC {
  private:
    double hydroTau0;      // tau_0 in the hydro data files
    double hydroTauMax;    // tau_max in the hydro data files
    double hydroDtau;      // step dtau in fm/c in the hydro data files
    double hydroXmin;      // first stored x in fm
    double hydroYmin;      // first stored y in fm
    double hydroXmax;      // maximum x in fm in the hydro data files
                           // [-xmax, +xmax] for both x and y
    double hydroYmax;      // maximum y in fm in the hydro data files
                           // [-ymax, +ymax] for both x and y
    double hydro_eta_min, hydro_eta_max;  // stored rapidity range
                                          // [-zmax, +zmax] for 3D hydro
    double hydroDx;        // step dx in fm in the hydro data files
    double hydroDy;        // step dy in fm in the hydro data files
    double hydroDeta;      // step dz in fm in the hydro data files in
                           // the z-direction for 3D hydro

    int use_tau_eta_coordinate;
    bool boost_invariant;

    int itaumax, ixmax, iymax, ietamax;

    std::vector<fluidCell_ideal> lattice_ideal;
    pretty_ostream music_message{std::string("💾 HydroinfoMUSIC")};

  public:
    HydroinfoMUSIC();   // constructor
    ~HydroinfoMUSIC();  // destructor

    void clean_hydro_event();
    double get_hydro_tau_max() const { return (hydroTauMax); }
    double get_hydro_tau0() const { return (hydroTau0); }
    double get_hydro_dtau() const { return (hydroDtau); }
    double get_hydro_dx() const { return (hydroDx); }
    double get_hydro_dy() const { return (hydroDy); }
    double get_hydro_deta() const { return (hydroDeta); }
    double get_hydro_eta_min() const { return hydro_eta_min; }
    double get_hydro_eta_max() const { return (hydro_eta_max); }
    double get_hydro_x_max() const { return (hydroXmax); }
    double get_hydro_y_max() const { return (hydroYmax); }
    int get_ntau() const { return (itaumax); }
    int get_nx() const { return (ixmax); }
    int get_ny() const { return (iymax); }
    int get_neta() const { return (ietamax); }
    bool is_boost_invariant() const { return (boost_invariant); }

    void getHydroValues(
        const double x, const double y, const double z, const double t,
        fluidCell *info);
    void set_grid_infomatioin(const InitData &DATA);
    void print_grid_information();
    void dump_ideal_info_to_memory(
        double tau, float eta, float epsilon, float pressure, float entropy,
        float T, float ux, float uy, float ueta);
    //! appends a frame of nCells cells at tau, the same as nCells calls of
    //! dump_ideal_info_to_memory, and returns its first cell; the caller
    //! fills every cell with set_ideal_cell, in the order of those calls.
    //! The pointer is valid until the next frame is appended.
    fluidCell_ideal *begin_frame(double tau, int nCells);
    //! the cell that dump_ideal_info_to_memory stores for these values
    static void set_ideal_cell(
        fluidCell_ideal &cell, float eta, float epsilon, float pressure,
        float entropy, float T, float ux, float uy, float ueta);

    int get_number_of_fluid_cells() const { return (lattice_ideal.size()); }
    void get_fluid_cell_with_index(const int idx, fluidCell *info) const;
};

#endif  // SRC_HYDROINFO_MUSIC_H_
