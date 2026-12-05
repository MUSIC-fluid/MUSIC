#ifndef SRC_EM_EMISSION_H_
#define SRC_EM_EMISSION_H_

#include <PhotonEmission.h>

#include <array>
#include <memory>
#include <vector>

#include "data.h"
#include "pretty_ostream.h"

class Cell_info;
class EOS;
class Fields;

// Samples the MUSIC grid and accumulates thermal photon and dilepton emission
// online. Only the representative slice of the current time block is kept.
class EMEmission {
  public:
    explicit EMEmission(const InitData &data);

    bool needsFrame() const;
    void addStep(
        const Fields &fields, const EOS &eos, Cell_info &grid, double tau,
        double dt);
    void flushFrame();
    void finish();

  private:
    struct Sample {
        fluidCell_3D_new cell;
        std::array<double, 10> pi;  // Cartesian pi^{mu nu}/(e + P)
        double x;
        double spatialVolume;
    };

    const InitData &data_;
    std::unique_ptr<PhotonEmission> emission_;
    std::vector<double> eta_, etaWeight_;

    int steps_ = 0;
    double frameTau_ = 0.;
    double timeVolume_ = 0.;
    std::vector<Sample> samples_;
    int frameCells_ = 0;
    int threads_ = 1;  // most threads that may add cells to emission_  // grid
                       // cells looked at in the current frame

    pretty_ostream music_message {std::string("💡 EMEmission")};

    void sampleFrame(const Fields &fields, const EOS &eos, Cell_info &grid);
};

#endif  // SRC_EM_EMISSION_H_
