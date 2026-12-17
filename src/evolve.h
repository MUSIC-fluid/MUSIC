// Copyright 2012 Bjoern Schenke, Sangyong Jeon, and Charles Gale
#ifndef SRC_EVOLVE_H_
#define SRC_EVOLVE_H_

#include <array>
#include <memory>
#include <vector>

#include "HydroinfoMUSIC.h"
#include "advance.h"
#include "cell.h"
#include "cornelius.h"
#include "data.h"
#include "device/device_hydro.h"
#include "eos.h"
#include "fields.h"
#include "grid_info.h"
#include "hydro_source_base.h"
#include "pretty_ostream.h"
#include "util.h"

class EMEmission;

// this is a control class for the hydrodynamic evolution
class Evolve {
  private:
    const EOS &eos;  // declare EOS object
    InitData &DATA;
    std::shared_ptr<HydroSourceBase> hydro_source_terms_ptr;

    Cell_info grid_info;
    Advance advance;
    // the ideal update on a device (gpu_backend > 0)
    std::unique_ptr<DeviceHydro> deviceHydro_;
    pretty_ostream music_message {std::string("⏳ Evolve")};

    // simulation information
    int rk_order;

    // information about freeze-out surface
    // (only used when freezeout_method == 4)
    std::vector<double> epsFO_list;

    std::vector<double> FO_nBvsEta_;
    std::vector<double> FO_nQvsEta_;
    std::vector<double> FO_nSvsEta_;

    // time distance between the two tau slices used by the Cornelius
    // freeze-out finder (set by EvolveIt before each call)
    double freezeoutDTau_ = 0.;

    //! one Cornelius per OpenMP thread, reused by every slice and check
    //! (constructing one allocates hundreds of small arrays; init only sets
    //! the threshold and the spacing)
    std::vector<std::unique_ptr<Cornelius>> corneliusPerThread_;
    //! makes sure there is a Cornelius for each of nThreads threads; call
    //! it outside parallel regions
    void reserveCornelius(int nThreads);

    struct RemapWeight {
        int index;
        double weight;
    };
    using RemapStencils = std::vector<std::vector<RemapWeight>>;
    void remapTransverse(
        Fields &arenaCurr, const RemapStencils &stencilX,
        const RemapStencils &stencilY);

  public:
    Evolve(
        const EOS &eos, InitData &DATA_in,
        std::shared_ptr<HydroSourceBase> hydro_source_ptr_in);
    int EvolveIt(
        Fields &arenaFieldsPrev, Fields &arenaFieldsCurr,
        Fields &arenaFieldsNext, HydroinfoMUSIC *hydro_info_ptr,
        EMEmission *emission = nullptr);

    //! AdvanceRK expects the pressure of fpCurr from this (EvolveIt calls
    //! it before every step)
    void preparePressure(const Fields &arenaCurr) {
        advance.preparePressure(arenaCurr);
    }
    void AdvanceRK(
        double tau, Fields *&fpPrev, Fields *&fpCurr, Fields *&fpNext);
    //! fills fpCurr and fpPrev of the last AdvanceRK from the device (with
    //! gpu_backend; EvolveIt does this where it reads the Fields)
    //! the device update (null without gpu_backend)
    DeviceHydro *deviceHydro() { return (deviceHydro_.get()); }
    void syncHost(Fields &curr, Fields &prev) {
        if (deviceHydro_ && deviceHydro_->active())
            deviceHydro_->syncHost(curr, prev);
    }

    int FreezeOut_equal_tau_Surface(double tau, Fields &arena_current);
    //! d^3 sigma_tau, without the factor tau, of a cell frozen out on an
    //! equal-tau surface: per unit rapidity in a boost-invariant run
    static double equalTauSurfaceElement(const InitData &DATA);
    void FreezeOut_equal_tau_Surface_XY(
        double tau, int ieta, Fields &arena_current, int thread_id,
        double epsFO);
    int FindFreezeOutSurface_Cornelius(
        double tau, Fields &arena_prev, Fields &arena_current,
        Fields &arena_freezeout_prev, Fields &arena_freezeout);

    int FindFreezeOutSurface_Cornelius_XY(
        double tau, int ieta, Fields &arena_prev, Fields &arena_current,
        Fields &arena_freezeout_prev, Fields &arena_freezeout, int thread_id,
        double epsFO);
    //! the corner cells (ix + nx (iy + ny ieta)) of every cube in which
    //! FindFreezeOutSurface_Cornelius would look for the surface between
    //! the slices arena_freezeout and arena_current (their e decides it):
    //! the cells whose other fields the search reads
    void freezeoutSurfaceCells(
        const Fields &arena_current, const Fields &arena_freezeout,
        std::vector<int> &cells) const;
    int FindFreezeOutSurface_boostinvariant_Cornelius(
        double tau, Fields &arena_current, Fields &arena_freezeout);

    // Order of the transverse faces: x-, x+, y-, y+.
    using TransverseSides = std::array<bool, 4>;
    void regridTransverse(
        const std::vector<Fields *> &fieldList, double gridPadding,
        bool coarsen, const TransverseSides &sides = {true, true, true, true});
    TransverseSides fluidNearGridEdge(const Fields &arena);
    //! the relative error of coarsening dx and dy by 2: the second
    //! differences at twice the spacing in the cells above freeze-out
    struct CoarseningError {
        double eMean = 0., eMax = 0.;  // |d2 e| / e: energy-weighted, max
        double uMean = 0., uMax = 0.;  // |d2 u^x|, |d2 u^y|
        long nCells = 0;
    };
    //! onDevice: the state is on the device (the host Fields are not
    //! filled), which reduces the indicator itself
    CoarseningError coarseningError(Fields &arena, bool onDevice);
    bool hotCellsRemain(const Fields &arena, const double epsFO) const;
    bool hotCellsAtGridEdge(const Fields &arena, const double epsFO) const;
    void extrapolatePrevForNewDtau(
        Fields &arenaCurr, Fields &arenaPrev, double dtauRatio);
    void store_previous_step_for_freezeout(
        Fields &arenaCurr, Fields &arenaFreeze);
    void regulate_qmu(
        const FlowVec u, const double q[], double q_regulated[]) const;
    void regulate_Wmunu(
        const FlowVec u, const double Wmunu[4][4],
        double Wmunu_regulated[4][4]) const;

    void initialize_freezeout_surface_info();
    //! freeze-out energy densities [GeV/fm^3] set by
    //! initialize_freezeout_surface_info()
    const std::vector<double> &getFreezeOutEnergyDensities() const {
        return (epsFO_list);
    }

    Cell_small four_dimension_linear_interpolation(
        double *lattice_spacing, double fraction[2][4], Cell_small ****cube);
    Cell_small three_dimension_linear_interpolation(
        double *lattice_spacing, double fraction[2][3], Cell_small ***cube);
    Cell_aux four_dimension_linear_interpolation(
        double *lattice_spacing, double fraction[2][4], Cell_aux ****cube);
    Cell_aux three_dimension_linear_interpolation(
        double *lattice_spacing, double fraction[2][3], Cell_aux ***cube);
};

#endif  // SRC_EVOLVE_H_
