// Copyright 2011 @ Bjoern Schenke, Sangyong Jeon, and Charles Gale
#ifndef SRC_RECONST_H_
#define SRC_RECONST_H_

#include <array>
#include <iostream>

#include "cell.h"
#include "data_struct.h"
#include "eos.h"
#include "pretty_ostream.h"
#include "util.h"

//! the EoS at a reconstructed state: P, its gradients and c_s^2, from
//! get_pressure_with_gradients_and_cs2. valid is false when the solve did
//! not give the state (reverted or regulated cell).
struct ReconstEos {
    bool valid = false;
    double p = 0.;
    double dpde = 0.;
    double dpdrhob = 0.;
    double dpdrhoq = 0.;
    double dpdrhos = 0.;
    double cs2 = 0.;
};

class Reconst {
  private:
    const EOS &eos;
    pretty_ostream music_message {std::string("🔧 Reconst")};

    const int max_iter;
    double rel_err;
    double abs_err;

    const double v_critical;
    // |T^{0i}|/T^{00} after capping a superluminal T^{0mu} (|M| >= T00)
    static constexpr double max_M_over_T00 = 0.999;
    const int echo_level;

  public:
    Reconst() = delete;
    Reconst(const EOS &eos, const int echo_level_in, int beastMode);

    //! eosOut (optional): filled with the EoS at the solution, which then
    //! comes from get_pressure_with_gradients_and_cs2 instead of
    //! get_pressure (one EoS call for the solution and its signal speed)
    //! pressureGuess (if > 0): an estimate of the pressure of the solution,
    //! e.g. that of grid_pt. The Newton iteration then starts from
    //! v = |M| / (T^{00} + pressureGuess), one fixed-point step from the
    //! solution, instead of from the velocity of grid_pt
    ReconstCell ReconstIt_shell(
        double tau, const TJbVec &tauq_vec, const ReconstCell &grid_pt,
        ReconstEos *eosOut = nullptr, const double pressureGuess = -1.);

    int get_max_iter() const { return (max_iter); }
    int get_echo_level() const { return (echo_level); }
    double get_abs_err() const { return (abs_err); }
    double get_rel_err() const { return (rel_err); }
    double get_v_critical() const { return (v_critical); }

    void revert_grid(
        ReconstCell &grid_current, const ReconstCell &grid_prev) const;

    int ReconstIt_velocity_Newton(
        ReconstCell &grid_p, double tau, const TJbVec &q,
        const ReconstCell &grid_pt, ReconstEos *eosOut = nullptr,
        const double pressureGuess = -1.);

    void reconst_velocity_fdf(
        const double v, const double T00, const double M, const double J0B,
        const double J0Q, const double J0S, double &fv, double &dfdv) const;

    void reconst_velocity_f(
        const double v, const double T00, const double M, const double J0B,
        const double J0Q, const double J0S, double &fv) const;

    void reconst_u0_f(
        const double u0, const double T00, const double K00, const double M,
        const double J0B, const double J0Q, const double J0S,
        double &fu0) const;

    void reconst_u0_fdf(
        const double u0, const double T00, const double K00, const double M,
        const double J0B, const double J0Q, const double J0S, double &fu0,
        double &dfdu0) const;

    int solve_velocity_Newton(
        const double v_guess, const double T00, const double M,
        const double J0B, const double J0Q, const double J0S,
        double &v_solution);

    int solve_v_Hybrid(
        const double v_guess, const double T00, const double M,
        const double J0B, const double J0Q, const double J0S,
        double &v_solution);

    //! secant iteration for v from v_guess (the velocity of the previous
    //! state), started with a finite-difference slope. Returns 0 without
    //! a solution if an iterate leaves [0, 1), f or the slope is not
    //! finite, or it has not converged after maxGuessIter_ steps; the
    //! caller then uses solve_v_Hybrid.
    int solve_v_from_guess(
        const double v_guess, const double T00, const double M,
        const double J0B, const double J0Q, const double J0S,
        double &v_solution) const;
    static constexpr int maxGuessIter_ = 8;
    //! c_s^2 of the first step of solve_v_from_guess: 0.2 needed the fewest
    //! evaluations of f (EoS 9 and 20, 3.6 and 4.3 per face, against 4.3
    //! and 5.0 with the finite-difference slope)
    static constexpr double kFirstStepCs2_ = 0.2;

    int solve_u0_Newton(
        const double u0_guess, const double T00, const double K00,
        const double M, const double J0B, const double J0Q, const double J0S,
        double &u0_solution);

    int solve_u0_Hybrid(
        const double u0_guess, const double T00, const double K00,
        const double M, const double J0B, const double J0Q, const double J0S,
        double &u0_solution);

    void regulate_grid(
        ReconstCell &grid_cell, double elocal, double J0B, double J0Q,
        double J0S) const;

    //! the secant denominator d + abs_err (d a difference of iterates),
    //! which vanishes at d = -abs_err: there (and where it is subnormal)
    //! it is -abs_err = d, the plain secant step. Equal to d + abs_err
    //! wherever that is normal, so every secant step that did not divide
    //! by 0 is unchanged; |result| >= tiny_normal and the numerator, a
    //! difference of f in (-1, 1), keep the slope finite. The device solver
    //! uses the same statement (device_ideal.h, Solver::secantDenominator)
    double secant_denominator(const double d) const {
        const double s = d + abs_err;
        return (std::abs(s) >= Util::tiny_normal ? s : -abs_err);
    }
};

#endif  // SRC_RECONST_H_
