# In-memory thermal electromagnetic emission

This investigation checks that MUSIC can supply the photon package with
fluid cells from the live evolution grid, and that the resulting photon
and dilepton spectra carry the correct quadrature weights when the grid
is sampled at lower resolution.

## Interface

The full-evolution parameter update was tested on `EMWrapper`
based on `69c0806`. The latest dependency update was tested on `gpu`
based on `6cfa020`. The external package and its rate tables are pinned to
`photonEmission_hydroInterface` commit
`3f79b2bfbb24f79924681be57515c155027bac2f`. The online path uses the
upstream streaming API, which shares the MUSIC 3D rate integrator and
spectrum output with the standalone executable.
[Photon package revision](https://github.com/chunshen1987/photonEmission_hydroInterface/commit/3f79b2bfbb24f79924681be57515c155027bac2f)

MUSIC obtains T, μB, p and cₛ² from its EoS. It passes T and μB in GeV,
e + p in GeV/fm³, and shear and bulk stresses divided by e + p. The shear
stress is passed as the ten Cartesian components of π^μν at the cell's ηₛ,
which the package uses directly, so it is not boosted to the fluid rest
frame and back. MUSIC rebuilds W^τμ and W^ηη from transversality and
tracelessness after every update, so the tensor is already transverse and
traceless. This uses the Cartesian `addMusicCell` overload added in
`2c35d3c`. The emission outputs changed by at most 4.5 × 10⁻¹⁰ of each
file's maximum. In 3D MUSIC
converts the stored rapidity velocity to Cartesian uᶻ using
uᶻ = `u^tau sinh(eta_s) + (tau u^eta) cosh(eta_s)`. The boost-invariant
path uses the ηₛ = 0 slice and evaluates each rapidity quadrature node
with momentum rapidity y − ηₛ. The package handles the QGP and hadronic
bulk input normalization.

Each 3D coarse sample carries the spatial block volume in Milne coordinates,
Nₓ Nᵧ Nη Δx Δy Δηₛ, times the sum of τⱼ Δτⱼ over the represented hydro
steps. The resulting four-volume is in fm⁴. The block sizes are clipped at
the grid edges. At the end of a run, at a timestep change, and before a
transverse remap, MUSIC flushes the pending block. The boost-invariant
path replaces the ηₛ block width by the configured Gauss–Legendre
weight. The sample is the nearest grid cell to the spatial center
with ties toward the lower index, evaluated at the first time in the block.
This is a quadrature approximation for nonlinear rates and the
temperature cut. The optional differential outputs use the representative
sample's τ and x coordinates.

With `turn_on_EM_emission 1`, MUSIC supplies the full proper-time interval
and the temperature switch and observable acceptance from its inputs.
The photon package continues to apply its temperature cuts. The defaults
use the MUSIC viscous stresses and baryon chemical potential. Polyakov-loop
suppression is off and transverse flow remains enabled.

With `beastMode` 2 and 3 the strides follow the grid, so that a frame keeps
its time and transverse extent. Each doubling of Δτ halves
`emission_every_N_timesteps`. Each coarsening of the transverse grid halves
`emission_every_N_x` and `emission_every_N_y`. Even strides keep the extent
exactly. Odd strides use integer division, with a minimum of 1, which gives
the nearest finer extent. The beastMode message after a change gives the new
strides. In a beastMode 3 run with strides 4/4/4, frames covered
4 × 0.02 = 0.08 fm/c and 12 × 17 samples both before and after the
coarsening to 2 × 0.04 fm/c. Enlarging the grid widens dx at a fixed
cell count and leaves the strides unchanged. The strides read from the input
are those in `music_parameters.dat`.

`emission_emin` (GeV/fm³) drops sampled cells with e ≤ `emission_emin`
before the temperature cuts. With a positive value and freeze-out on,
the run continues past the freeze-out of every cell. It ends at the first
freeze-out search that finds every cell below both the freeze-out energy
density and `emission_emin`. With `output_evolution_data` 2–4, the run
waits for the larger of `emission_emin` and `output_evolution_e_cut`.

## Reproduction

Use the bundled photon parameters and rates from the revision above.
The integration test generates a deterministic Gaussian IP-Glasma-format
fixture (MUSIC profile 9). Its peak scale is 11 GeV/fm³ with a
0.95 fm transverse width parameter and uˣ = 0.12. The synthetic
fixture uses the default nominal `ecm 200` GeV. The 3D run has
11 × 11 × 5 cells with spacings 1 fm, 1 fm, and 0.4 in ηₛ. It starts at
τ₀ = 0.6 fm/c, with Δτ = 0.02 fm/c and a duration of 0.08 fm/c. The 2D
test uses one hydrodynamic rapidity plane. Both use the hotQCD EoS
(`EOS_to_use 9`), shear viscosity with η/s = 0.12, bulk viscosity
setting `T_dependent_Bulk_to_S_ratio 1`, and `Do_FreezeOut_Yes_1_No_0 0`.
The hotQCD table was obtained with the default binary-table download
and has SHA-256
`140826a2b13112f8dc405b9a3d98cd7321c3463f225aac9b22b99d22a2acf63b`.
[HotQCD download script](../EOS/download_hotQCD.sh)

The reference covers all five hydro slices from 0.60 to 0.68 fm/c.
The streaming run is tested with a disjoint photon-file time window
and with the time keys omitted. The fixture uses a sharp switch at
0.165 GeV, with a separate check that blends up to 0.175 GeV and
disables viscous emission corrections. The package keeps its default
temperature cuts, with `T_dec` = 0.105 GeV, `T_cutlow` = 0.10 GeV,
and `T_cuthigh` = 0.80 GeV. The tests use four transverse momentum
nodes in [0.3, 2.6] GeV, twelve azimuthal nodes, and three photon
momentum rapidities in [−0.5, 0.5]. Dilepton acceptance uses three
muon-pair mass points in [0.5, 2.0] GeV and rapidity [−0.35, 0.65].
The 2D test uses ten spacetime rapidity nodes on [0, 3] and their reflections.
Each retained run directory contains the generated initial condition,
`music_parameters.dat` with `[input]` and `[run]`, the photon parameters,
and the spectra.

```bash
cmake -S . -B build/emission -DCMAKE_BUILD_TYPE=Release -Dphoton_emission=ON
cmake --build build/emission --parallel 2
cmake -S build/emission/photon_emission_upstream -B build/photon_pinned_reference -DCMAKE_BUILD_TYPE=Release
cmake --build build/photon_pinned_reference --parallel 2
cmake -S . -B build/unittest -Dunittest=ON
cmake --build build/unittest --parallel 2
test -s EOS/hotQCD/hrg_hotqcd_eos_binary.dat || bash EOS/download_hotQCD.sh
run_dir=$(mktemp -d /tmp/music-emission-tests.XXXXXX)
HYDROPROGRAMPATH="$PWD" python3 tests/integration/music_integration_tests.py \
    --music build/emission/src/MUSIChydro --threads 4 --workdir "$run_dir" \
    --photon-exe build/photon_pinned_reference/src/hydro_photonEmission.e \
    --photon-source build/emission/photon_emission_upstream \
    --memory-driver build/unittest/src/integration_hydro_memory.e \
    emission conservation_ideal bjorken_rk_order parameter_file memory_history
```

## Results

The earlier dependency pin was verified with a temporary checkout at
`57f7897` containing a deliberate compile error in its working copy of
`PhotonEmission.cpp`. CMake extracted the pinned source and inputs, and
the resulting snapshot matched the snapshot from the regular checkout.
CMake now downloads the GitHub archive of `9ee6fd5` instead and checks its
SHA-256 hash. Its source, parameters and rate tables are identical to
`git archive` of the same commit.

The test compares equilibrium and total photon spectra and harmonics
and the QGP dilepton spectra and harmonics. Since `719c532` the package
writes only the dilepton rate selected by `dilepton_rate_order` in the
photon parameter file (NLO by default). The test checks NLO in every case
and LO in one extra 3D run, and checks that the other rate is not written. The comparison scales
each output column by the maximum absolute reference value and uses
a floor of 10⁻⁸ for near-zero harmonics. Yield columns use their own
maxima. The tolerance of 3 × 10⁻⁵ allows for single-precision MUSIC
records and the seven significant digits of each text output.

The coarse case uses strides (3, 2, 3, 3) in (τ, x, y, ηₛ). It includes
partial blocks on every axis and samples up to 96 cells before
temperature cuts, compared with 3,025 at unit strides. Its reference
repeats each representative cell over all fine bins it represents.
The coarse case writes spectra without a hydro history file, and its
`global_conservation_laws.dat` values exactly match the unit-stride
host run.

| Case | Reference | Maximum scaled difference |
| --- | --- | ---: |
| 3D with unit strides | Standalone reader on all five hydro slices | 2.63 × 10⁻⁸ |
| 3D coarse | Standalone reader with expanded representative cells | 2.93 × 10⁻⁹ |
| Boost invariant | Standalone boost-invariant reader on matching hydro samples | 7.27 × 10⁻⁸ |
| 3D blend with viscous corrections disabled | Standalone reader with the same blend and viscosity flag | 8.08 × 10⁻¹⁰ |
| 3D with `emission_emin 2` | Standalone reader on the history written with `output_evolution_e_cut 2` | 8.72 × 10⁻¹⁰ |
| 3D coarse with `gpu_backend 1` | Coarse host run with `gpu_backend 0` | Identical at output precision |

A boost-invariant run with freeze-out at 1.5 GeV/fm³ and checks every five
steps stops after 36 steps with emission off. With `emission_emin 0.3`
it repeats the same steps and continues to step 91, where the maximum e is
0.272 GeV/fm³.

With the native streaming API at `6bb0c71`, these comparisons passed
again. All 620 spectrum and harmonic files from the five MUSIC runs
matched the previous `d712d98` build byte for byte.

The same integration test passed at `9ee6fd5`, with a maximum scaled
error of 7.27 × 10⁻⁸ against the standalone calculation. Compared with
`6bb0c71`, 602 of 620 MUSIC output files matched byte for byte. The
18 files that differed all contain LO dilepton observables. They passed
a relative tolerance of 3 × 10⁻⁶ for output rounding, with absolute
tolerances of 10⁻³⁵ for near-zero yields and 2 × 10⁻¹² for near-zero
harmonics. The dependency update brings in the upstream LO kernel and
HDF5 buffer optimizations. [Upstream validation](https://github.com/chunshen1987/photonEmission_hydroInterface/blob/9ee6fd5841d2f1e442988fe486546ab4b3f7d8ae/docs/2026-12-04-emission-performance-review.md)

The integration test passed at `719c532`, with a maximum scaled error
of 1.52 × 10⁻⁷ against the standalone calculation (3D coarse NLO
dileptons). The embedding patch applies unchanged. This revision adds
`turn_on_dilepton` and `dilepton_rate_order`, uses Gauss–Legendre nodes in
ln q and uniform azimuthal nodes, and requires `nphi ≥ 2 norder − 1`. MUSIC
overrides `np`, `nphi` and `norder` with `EM_np`, `EM_nphi` and
`EM_vnOrder` (formerly `EM_norder`). Their defaults now follow the
package: 12, 24 and 5 (harmonics up to v₄), instead of 20, 40 and 10. MUSIC also passes
`EMRate_alphaS` (default 0.2) as `alpha_s`, `EM_turn_on_dilepton`
(default 1) as `turn_on_dilepton`, and `EM_dilepton_rate_order`
(default 1, NLO) as `dilepton_rate_order`, overriding the photon parameter
file, and checks `EM_nphi ≥ 2 EM_vnOrder − 1` when it reads the input. The
integration test runs LO dileptons with α_s = 0.3 from the MUSIC input
against the standalone reference, and a run with dileptons off whose
photon spectra match the default run exactly.

Commit `8f6563a` adds `ParameterReader::setRatePath`. MUSIC uses
`parameters.dat` and `ph_rates/` from the run directory when present and
otherwise the downloaded copy in the build directory
(`MUSIC_PHOTON_DATA_DIR`). The integration test passed at `8f6563a`
with the same maximum scaled error, 1.52 × 10⁻⁷, and the embedding patch
no longer changes the rate path. Each flushed frame reports how many
sampled cells it sends to the package.

## Photon package `3f79b2b`: faster NLO dileptons

This pin brings in three upstream commits that speed up the NLO QGP
dilepton rate. With the default grids, that rate took about 96% of the
online emission time.

* **`5740f85`, `61b5e03`.** The table searches that depend only on α_s,
  the cell or the mass run once. Zero-weight interpolation corners are
  skipped. The k/T search starts from the previous point's node. The
  extrapolation branch is chosen per mass. The azimuthal accumulation
  adds a whole bin at once. The rates and spectra are bit-identical to
  `d5800d5`.
* **`3f79b2b`.** The Bose factor exp(−E/T) is built as a product of a
  (pair, mass, pT) factor and a (φ, pT) factor. This takes 816
  exponentials per cell instead of 12,672. NLO dilepton moments change
  by at most 9.3 × 10⁻¹⁶ of the bin yield. Photons and LO dileptons are
  unchanged.

One QGP cell with photons and NLO dileptons (T = 0.3 GeV, one thread)
takes 125 µs instead of 618 µs. The standalone integrator on a
boost-invariant IP-Glasma evolution file takes 19.3 s instead of 78.8 s.
[Upstream report](https://github.com/chunshen1987/photonEmission_hydroInterface/blob/3f79b2bfbb24f79924681be57515c155027bac2f/docs/2026-12-08-nlo-dilepton-table-lookup.md)

The GitHub archive has SHA-256
`96cc3d55b6bfdf59ec16fc0ab9c403206a19f599548d4221f08838f3f36430b8`, and two
downloads gave the same hash. The embedding patch applies unchanged. The
five integration cases of the reproduction above passed:

* `emission`, `conservation_ideal`, `bjorken_rk_order`, `parameter_file`
  and `memory_history`;
* the largest scaled error against the standalone reference is
  1.8 × 10⁻⁷, for the NLO dileptons of the boost-invariant run;
* the 1- and 4-thread runs agree to 4.6 × 10⁻¹⁸ of the maximum.

## Photon package `d5800d5`: conformal cells without a bulk correction

The QGP bulk input is Π/(e + P) divided by 15(1/3 − cₛ²), which is
singular for a conformal cell. The package used to stop the run when a
cell with nonzero Π had |1/3 − cₛ²| at or below the float epsilon. Since
`d5800d5` such a cell gets no QGP bulk viscous correction. The embedding
patch applies unchanged.

## Photon package `2dad007`: OpenMP, rapidity cut, renamed parameter file

This pin brings in the package's OpenMP cell loops (`b5d149e`), the
rapidity cut `delta_y_max` (`6861305`, default 3 since `02e4267`), the
rename of `parameters.dat` to `photonParameters.input` (`02e4267`) and
the HDF5 writer fix (`8eb4059`). `2dad007` reverts `bbe3447`, which
had the standalone 3D driver shift each cell by its `eta_s`. MUSIC's
`output_evolution_data=2` file already holds the Cartesian lab-frame
`u^z`, so the shift boosted every cell twice, and this test's 3D
comparisons failed by 60% in the photon yields.

- `EM_delta_y_max` (default 3) sets `delta_y_max`. The integration test
  uses 0.9, which removes pairs in both the 3D runs (|ηₛ| ≤ 0.8 against
  y ∈ [−0.5, 0.5]) and the boost-invariant ηₛ quadrature (|ηₛ| ≤ 3). The
  largest scaled error against the standalone reference is 1.8 × 10⁻⁷.
- `emission_parameter_file` defaults to `photonParameters.input`, and CMake
  extracts that file. A run directory with only an old `parameters.dat` needs
  `emission_parameter_file parameters.dat`.
- OpenMP. MUSIC's `CMAKE_CXX_FLAGS` carry its OpenMP flags into the photon
  sources, so the library is compiled with `-fopenmp` and its OpenMP calls
  resolve to the runtime MUSIC links. With Apple Clang, `MUSIChydro` and
  `libmusic.dylib` load one runtime, Homebrew's `libomp`. The package's own
  `use_openmp` option is not set in the embedded build, so it links no
  second runtime. The package keeps one accumulator per thread, sized by
  `omp_get_max_threads()` when it is constructed. `EMEmission` records that
  number and runs `flushFrame` as a static parallel loop over the samples
  with at most that many threads. All calls into the emission happen
  outside MUSIC's own parallel regions.
- Thread checks in the integration test: the boost-invariant run at 1 and
  4 threads differs by at most 4 × 10⁻¹⁸ of the maximum, and two 4-thread
  runs write identical spectra. On an Apple M4 (4 performance cores), a
  boost-invariant run with `EM_np 16`, `EM_nphi 32`, `EM_nrapidity 5` and
  no cut took 1.06 s on 1 thread, 0.49 s on 4 and 0.42 s on 8. The hydro
  alone took 0.04 s.

The embedding patch was also checked against the unmodified executable
at `9ee6fd5` in HDF5 mode. The fixture had a 3 × 3 transverse grid
at 0.25 fm spacing, three frames from 0.50 to 0.75 fm/c, and uniform
temperatures decreasing from 0.205 to 0.195 GeV. Emission was sampled
at 0.0625 fm/c, including points between the stored frames. With a
frame cap of three and viscosity requested, all 124 output files were
byte-identical for each stored-viscosity setting (0 and 1).

The release build used Apple Clang 21, GSL 2.8, and HDF5 2.1.1 on
Apple M4. The CPU device kernel run used double precision.
All five selected integration cases and all five unit-test executables
passed. A separate run with `differential_flag = 2` and a disjoint
photon-file time window produced nonzero position- and
proper-time-differential photon spectra.

### Earlier timestep-change check

The initial wrapper with a configurable time window also tested an adaptive
timestep change with `beastMode 2` and `Total_evolution_time_tau 3.9`.
The coarse run used a time stride of 4 over 4.42–4.48 fm/c, with single-frame
references at 4.42 and 4.44 fm/c and the same spatial strides. The timestep
changed from 0.02 to 0.04 fm/c at 4.44 fm/c. The coarse photon yield agreed
with the weighted reference to 4.69 × 10⁻⁸ of its peak yield. The Metal
build from that validation reported `Metal: no Metal device` at runtime.
CUDA, adaptive transverse remapping with emission, and production-event
speedups remain unverified.
