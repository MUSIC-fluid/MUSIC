# Asymmetric transverse grids and one-sided padding

Can MUSIC fit a dynamical string grid to the event and grow just the transverse
faces approached by the freeze-out surface? The baseline is revision
`3d6b5ebce3b2438ceb233eb3a629c8c0fb1cac79`. The results below use that revision
with the asymmetric-grid change.

This report describes the original padding implementation. The follow-up
keeps the mesh point counts fixed during growth.
[Fixed-count transverse resizing](fixed_count_transverse_resize.md).

With `dynamicGridDetermination=1`, profiles 13 and 131 use the minimum and
maximum x and y of the string sources, including the bounded tilted centerline,
plus the existing margins. The lower bounds describe the first cell centers in
fm. Source normalization and deposition use that origin on the host and the
device. With `beastMode=3`, the existing freeze-out band and lowest freeze-out
energy density are applied independently to x−, x+, y−, and y+. The trigger
converts `gridPadding` from fm to whole cells at the spacing of the fired axis,
with a minimum of one cell. A hot corner can trigger both adjacent faces.

The remap preserves the lab-frame positions of the old cell centers during
padding. On coarsening, odd axes retain every other center and even axes place
the new centers at pair midpoints. Both operations use the existing
conservative remap of $T^{\tau\mu}$ and $J^\tau_{B,Q,S}$ at fixed proper time. The common factor of
$\tau$ in the Milne cell volume is unchanged during the remap. Contributions
from an edge cell and its Gaussian-damped copies are normalized to that
cell's original contribution. The conservation diagnostic uses the outflow
rate through the old grid faces when closing the interval ending at a remap.

## Reproduction

Build and run from the repository root with the local HotQCD and NEoS tables
available for the unit suite.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 2
cmake -S . -B build_unittest -Dunittest=ON
cmake --build build_unittest --parallel 2
for test in bugfix reconst cell minmod grid; do
    OMP_NUM_THREADS=4 ./build_unittest/src/unittest_${test}.e || exit $?
done
python3 tests/integration/music_integration_tests.py \
    --music build/src/MUSIChydro --threads 4 \
    --memory-driver build_unittest/src/integration_hydro_memory.e \
    --workdir "$(mktemp -d)" \
    parameter_file conservation_ideal conservation_outflow freezeout_balance \
    beastmode3 ipglasma_paths bjorken_rk_order memory_history \
    gpu_backend_sources gpu_backend_freezeout
```

The local host builds used GCC 15.2, Release optimization, and four OpenMP
threads on an Intel Core i7-9750H. The accelerator-facing checks ran in double
and float on `gpu_backend=1`. The CUDA build used CUDA 13.5 and architecture 75.
CUDA and Metal runtime coverage was skipped because GPU hardware for those
backends was unavailable.

The live-resize diagnostic used the regular host build with one instrumented
translation unit. The retained scripts reproduce the initial conditions,
diagnostics and source translation from the repository root.

```bash
c++ -fopenmp -std=c++11 -DNDEBUG -O3 -DGSL -Isrc -Ibuild/generated \
    /tmp/music-transverse-evolve-diagnostics.cpp \
    build/src/CMakeFiles/MUSIChydro.dir/main.cpp.o -Lbuild/src \
    -Wl,-rpath,"$PWD/build/src" -lmusic -o /tmp/music-transverse-diagnostics
python3 /tmp/music-transverse-extra.py
python3 /tmp/music-transverse-translation.py
```

## Observations

- **One-face growth and freeze-out.** The deterministic boost-invariant
  Woods–Saxon fireball uses `Initial_profile=9`, analytic ideal-gas EoS 0,
  no viscous transport, and Cornelius at $e_\mathrm{FO}=0.3$ GeV/fm³.
  The x center is −0.38 fm, the energy density scale is 60 GeV/fm³, and
  $\tau_0=0.6$ fm/c. There is no collision system or sampled seed in this
  fixture. The initial grid is 45×65 with 0.19 fm spacing, a 0.019 fm/c
  timestep after input validation, and 2 fm requested padding. It added ten
  cells only to x−, changing x from [−4.18, 4.18] to [−6.08, 4.18] fm.
  Coarsening later produced 28×33 cells at 0.38 fm spacing and a 0.038 fm/c
  timestep. Against the 161×161 fixed-grid reference at the same initial
  resolution and face scheme, the entropy flux, energy flux and
  entropy-weighted transverse flow differed by 0.213%, 0.111%, and 0.157%.
  The freeze-out x centroid differed from the initial x center by
  $2.58\times10^{-5}$ fm.
  [Input and resolved parameters](../build/validation-tmp/final-runs/beastmode3/music_parameters.dat)
  · [Run log](../build/validation-tmp/final-runs/beastmode3/music_input.log).

- **Conservation during a live resize.** A deterministic 3D ideal-gas
  fireball (`Initial_profile=95`, 45×65×17 cells, 0.19 fm transverse spacing,
  $\Delta\eta=0.375$, $\Delta\tau=0.019$ fm/c) used an x center of
  −0.29 fm and initial $u^x=-0.5$. It had no applied sources or charges.
  Coarsening was disabled to isolate padding. The 0.3 GeV/fm³ threshold
  was used for the edge check, with surface output disabled. A temporary
  host executable called `check_conservation_law` immediately after remap
  and pressure preparation to record the outflow-corrected balance during
  `beastMode=3` evolution. At $\tau=1.436$ fm/c only x− grew. The
  successive-row changes in $E,P_x,P_y,P_z$, scaled by the initial energy
  of 2342.65 GeV, were $1.01\times10^{-8}$, $2.10\times10^{-9}$,
  $7.94\times10^{-11}$, and $1.00\times10^{-9}$. The maximum energy
  drift over the run was $2.74\times10^{-6}$. The one-face unit remap
  checks all seven conserved components with nonzero baryon, electric
  and strange charges. The regular host and CPU device backends both triggered
  x− growth at 1.436 fm/c and reported identical new bounds.
  The standard `conservation_outflow` run gave
  maximum relative drifts of $8.07\times10^{-6}$ in energy and
  $8.56\times10^{-6}$ in baryon number.
  [Diagnostic source](/tmp/music-transverse-evolve-diagnostics.cpp)
  · [Run generator](/tmp/music-transverse-extra.py)
  · [Resolved parameters](/tmp/music-transverse-extra/regrid_conservation/music_parameters.dat)
  · [Conservation rows](/tmp/music-transverse-extra/regrid_conservation/global_conservation_laws.dat).

- **Translated string sources and memory lookup.** Three copies of strings from
  `tests/test_source_terms/strings_event_0.dat`, sampled with seed 11, were
  shifted by (+12, −8) fm. This synthetic profile-13 event uses the 200 GeV
  default collision energy, 0.5 fm transverse and 0.5 rapidity smearing widths,
  a deposition cap at 0.45 fm/c, EoS 0, baryon transport, ideal evolution
  and freeze-out disabled.
  The run used 22×21×50 cells with `delta_x=0.491775 fm`,
  `delta_y=0.481376 fm`, `delta_eta=0.204928`,
  `tau0=0.42 fm/c` and `delta_tau=0.008607 fm/c`. The grid was wholly at
  positive x and negative y, with x bounds [6.9824, 17.3097] fm and y bounds
  [−11.9058, −2.2783] fm. At the end of deposition the diagnostic reported
  139.537711 GeV, −50.910043 GeV longitudinal momentum and 2.99999997 baryons
  against the source totals of 139.537707 GeV, −50.910039 GeV and 3 baryons.
  Compared with the unshifted event, energy, longitudinal momentum and the
  three charge columns matched to the output precision throughout evolution.
  At the final step both runs gave 138.7382 GeV and −50.1268 GeV longitudinal
  momentum, with equal drift from the deposition totals. Transverse momentum
  differences between the runs were at most $1.1\times10^{-12}$ GeV.
  In-memory temperatures matched the evolution file within
  $6.09\times10^{-8}$ GeV across 323,400 points.
  [Resolved parameters](/tmp/music-transverse-extra/shifted_strings_memory/music_parameters.dat)
  · [Translation check](/tmp/music-transverse-translation.py)
  · [Conservation rows](/tmp/music-transverse-extra/shifted_strings_memory/global_conservation_laws.dat).

The five unit executables and all ten selected integration cases passed.
The device grid-edge test matched all four band maxima exactly against the
synchronized host state in each precision. In the mirrored fireball, the host
and CPU device backends grew x+ only and agreed on the surface cell count and
measured fluxes. [Final integration log](../build/validation-tmp/final-integration.log).
