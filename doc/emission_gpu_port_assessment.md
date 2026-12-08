# Should the online photon/dilepton emission run on the GPU?

Date: 2026-12-08. Branch `gpu` at `6cfa020`, photon package pinned at
`d5800d5`. Apple M4 (4 performance cores), Apple Clang, Release build with
`-Dmetal=ON -Dphoton_emission=ON`, `OMP_NUM_THREADS=4`.

## Summary

* With dileptons on, the emission dominates a GPU run. In the
  boost-invariant IP-Glasma test event, emission takes about 97% of the
  run time on Metal (183.5 s of 189.9 s in a 2 fm/c window).
* About 96% of the emission time is the NLO QGP dilepton rate. Photons
  cost 4%, or about 1.2× the Metal hydro time.
* CPU-side fixes in the photon package give 2 to 4× on the dilepton
  kernel. That is not enough to make the emission small against GPU hydro.
* A GPU port is worth it for the dilepton kernel alone, behind a batched
  per-frame API in the photon package. Porting the photon channels is not
  worth it yet. Overlapping the host emission with device steps can save
  at most the hydro time, about 3% of the run, so it is not worth doing
  before a port.
* For 3D runs the case is weaker. This was not measured: see the
  scaling estimate below.

## Setup

* Event: `example_inputfiles/IPGlasma_2D`, the CI test event. The reader
  overrides the grid to 512 × 512 with dx = 0.066 fm. Δτ = 0.005 fm/c,
  hotQCD EoS, shear and bulk viscosity, freeze-out on.
* Emission: `emission_every_N_timesteps 10`, `emission_every_N_x 4`,
  `emission_every_N_y 4` (one sample per 0.27 fm and 0.05 fm/c).
  Package defaults: `EM_np 12`, `EM_nphi 24`, `EM_nMInv 11`,
  `EM_vnOrder 5`, NLO dileptons, 20 ηₛ nodes in the boost-invariant
  quadrature. About 2,150 of 16,384 sampled cells pass the temperature
  cut early on, which gives 43,000 `addMusicCell` calls per frame.
* Timing window: τ = 0.6 to 2.6 fm/c, i.e. 400 steps, 40 frames and
  1,839,200 calls.

## Measurements (2 fm/c window, wall time)

| Run | Wall time (s) | Emission share (s) |
| --- | ---: | ---: |
| Metal (`gpu_backend 2`), no emission | 6.34 | 0 |
| Metal, photons only (`EM_turn_on_dilepton 0`) | 13.90 | 7.56 |
| Metal, photons + NLO dileptons | 189.88 | 183.54 |
| CPU (`gpu_backend 0`), no emission | 55.87 | 0 |
| CPU, photons + NLO dileptons | 240.38 | 184.51 |

The emission time is the same with either hydro backend, because it runs
on the host and blocks the time loop in `EMEmission::flushFrame`.

Per call, at 4 threads: photons take 4.1 µs of wall time, and dileptons
take 96 µs (about 380 µs of thread time).

### Single-thread microbenchmark of `addMusicCell`

The driver links `libhydro_photonEmission.a` and evaluates one cell
repeatedly.

| Cell | Photons only | Photons + NLO dileptons |
| --- | ---: | ---: |
| T = 0.30 GeV (QGP) | 9.8 µs | 611 µs |
| T = 0.15 GeV (hadron gas) | 14.2 µs | (QGP only, so no dilepton work) |

One QGP dilepton call evaluates 4 dilepton rapidities (hard-coded
`nrapidity = 4` in `ThermalDilepton.cpp`) × 11 masses × 24 φ × 12 pT, which
is 12,672 rest-frame points, at about 48 ns per point. A `sample` profile
puts 67% of the time in `DileptonQGPNLO::interp`. That function does a
16-corner interpolation over the 11 × 7 × 42 × 39 table in (α_s, μ_B/T,
M/T, k/T), with four binary searches per point. `getRateFromTable`,
`approx_rho` and `exp` take most of the rest.

### Full-event extrapolation

A full run with a trivial momentum grid counted 11,929,140 calls in 180
frames, up to τ = 9.55 fm/c and 1,790 steps. Applying the per-call costs
from the window to that count:

| | Time |
| --- | ---: |
| Metal hydro, full event (measured) | 27.7 s |
| Photons, extrapolated | ≈ 49 s |
| NLO dileptons, extrapolated | ≈ 1,140 s |

This is an upper estimate. Late frames hold more hadron-gas cells, which
skip the dilepton work. Even so, the emission costs about 40 times the
Metal hydro.

## CPU-side headroom in the photon package

These were tested on a scratch copy of the package and are not committed.

* A flat contiguous table instead of `double****` makes no difference
  (611 → 613 µs). The interpolation is not limited by memory.
* Skipping corners with zero weight is exact for finite tables. α_s = 0.2
  is a grid node and μ_B = 0, so only 4 of the 16 corners remain. This
  takes a call from 611 to 358 µs (1.7×). The output was not compared
  bit for bit.
* Further steps:
  * Hoist the α_s and μ_B/T searches to once per run and once per cell.
  * Hoist the M/T search to once per mass.
  * Pre-slice the table at the run's α_s.

  Together these should reach about 3 to 4×. The dilepton cost would still
  be about 300 to 400 s per event against 28 s of Metal hydro.

These fixes belong upstream in any case. They also carry over to a
device kernel.

Update (same day). In the upstream repository (`../photonEmission_hydroInterface`)
the NLO lookup is now faster:

* the α_s, μ_B/T and M/T searches run once per run, cell and mass;
* zero-weight corners are skipped and the corner rows are precomputed;
* the k/T search starts from the previous point's node;
* the extrapolation branch is chosen per mass;
* the accumulation adds all azimuthal nodes of a bin at once.

These changes keep the rates and spectra bit-identical and are committed
as `5740f85` and `61b5e03`. `3f79b2b` then builds the Bose factor from
factorized exponentials; it is not bit-identical, but the differences are
at round-off level. MUSIC now pins `3f79b2b`.

A QGP dilepton call drops from 618 to 125 µs (4.9×), and the standalone
run from 78.8 to 19.3 s. The full-event dilepton estimate above falls from
about 1,140 s to about 230 s, which is still about 8× the Metal hydro.
See `docs/2026-12-08-nlo-dilepton-table-lookup.md` in that repository.

## What a port would buy

* **Proxy for the speedup.** The hydro is a similar workload: table
  lookups, `exp`, independent work per cell. For the hydro, Metal against
  4 CPU threads is 55.9 / 6.34 = 8.8×. Taking about 10× for the dilepton
  kernel gives roughly 1,140 s → 110 s on Metal, or about 35 to 40 s
  together with the algorithmic fixes above. An event would then take
  about 1.5 to 3 minutes instead of about 20. CUDA nodes usually have few
  host cores per GPU, so the gap there is likely larger. CUDA was not
  measured.
* **Photons on the device.** This would save at most about 49 s per event
  of the remaining run. The work would cover six channels (two QGP and
  four hadron-gas), analytic fits, 2D rate tables, and shear and bulk
  corrections, which makes it a large code surface for a small gain.

### The 3D case

In 3D each sampled cell gives one call instead of 20 ηₛ nodes. With the
same strides and the same hot fraction, the emission-to-hydro ratio drops
by about 20, to about 2× the Metal hydro. A port would then speed up a 3D
run by at most about 3× (Amdahl). It is still useful at fine strides, but
it is not decisive. This should be measured on a 3D event before any 3D
work is prioritised.

## Design notes for a dilepton port

1. **Batched frame API first, in the photon package.** Add something like
   `PhotonEmission::addMusicFrame(samples)` that takes the sample array
   `flushFrame` already builds. The CPU path benefits as well: the loops
   vectorize and the per-cell setup is hoisted. A device implementation
   can then sit behind the same API. A second copy of the rate physics
   inside MUSIC's `src/device/` would have to track the package by hand.
2. **Kernel.** Use one thread per (sample, rapidity, mass, pT, φ) point,
   or one threadgroup per sample. The inputs per sample are about 64 B
   (T, μ_B, u, volume, η shift), about 3 MB per frame, which is small next
   to the Fields copies the step already makes. The table is
   2 × 126k values, about 1 MB in float.
3. **Accumulation and precision.** The output is a small set of
   (M, pT, n) Fourier bins summed over about 10⁷ calls. On Metal (float
   only), reduce per threadgroup and add the partial sums on the host in
   double, in a fixed order, so the result is reproducible. The 3 × 10⁻⁵
   tolerance of the integration test should then hold. CUDA can
   accumulate in double.
4. **Overlap.** After a port, `flushFrame` can be enqueued asynchronously
   while the hydro continues. Before a port, overlap hides at most the
   hydro time.
5. **Inputs from the device.** Later, the frame sampling (the T and μ_B
   lookups from `device_eos.h`, Cartesian π^μν) could run on the device,
   which removes the host sync of the current slice for emission frames.
   This is a minor gain.

## Cheaper alternatives to weigh first

* Apply the CPU fixes above upstream: about 3× on dileptons with little
  risk.
* Use the dilepton grid as a physics choice. Its cost scales with
  4 rapidities × `EM_nMInv` × `EM_nphi` × `EM_np`. `EM_nMInv 11` with 24 φ
  points is generous if only pT-integrated or low-order vₙ observables are
  needed.
* Use coarser emission strides in the boost-invariant runs. The cost
  scales with the number of hot samples × 20 ηₛ nodes.

## Reproduction

* Inputs: the CI event, `bash example_inputfiles/IPGlasma_2D/input/download_testIPGevent.sh`,
  with `Total_evolution_time_tau 2.0`, `gpu_backend 0/2`,
  `turn_on_EM_emission 1` and the strides above.
* Full-event call count: the same input with
  `EM_np 1 EM_nphi 1 EM_vnOrder 1 EM_nMInv 1` and the default evolution
  time.
* The microbenchmark builds a `PhotonEmission` from
  `photonParameters.input` and calls `addMusicCell` N times on a fixed
  cell with ηₛ shifts in [−3, 3].
