# Fixed-count transverse resizing at freeze-out

This investigation asks whether BeastMode can keep the transverse mesh
allocation fixed when the freeze-out surface approaches a boundary. The
baseline is `b8194cb`, which grew the mesh by adding cells to the flagged
faces. The change keeps both transverse point counts fixed during edge
growth. Only the spacing of a triggered axis increases and only the flagged
cell-center bounds move. The existing rounding of `gridPadding` to whole
old cells, with a minimum of one old cell per flagged side, sets the extension
in fm.

For each axis the remap integrates piecewise-constant old cell averages over
overlapping portions of each new cell. The weight is the overlap length
divided by the new cell width. In two dimensions the weights multiply.
This preserves the integral of the cell-averaged $T^{\tau\mu}$ and
$J^\tau_{B,Q,S}$ at fixed proper time, up to primitive reconstruction and
the existing dilute-cell regulators. The cell volume carries the same
Milne factor $\tau\,d\eta$ before and after the remap. The new extent outside
the old outer cell faces starts as vacuum. Existing reconstruction projects
the viscous fields onto the recovered flow and can fall back to conserving
the ideal part if it detects an unphysical projection.

The remap uses one temporary field slice at a time and reuses the existing
host and device buffers at fixed dimensions. The device uploads the
remapped fields and reads the new spacings for the next RK stage. Scheduled
BeastMode coarsening can still reduce the point counts. Standalone timestep
doubling uses the finer transverse spacing for its CFL margin. The
freeze-out stride is rounded to the closest integer that preserves its
physical sampling interval, with a minimum stride of one.

## Reproduction

Build and run from the repository root with the local EoS tables available
for the unit tests. The checks used Release builds with GCC 15.2 and four
OpenMP threads. CPU device runtime coverage uses `gpu_backend=1`.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 2
cmake -S . -B build_unittest -Dunittest=ON
cmake --build build_unittest --parallel 2
for test in bugfix reconst cell minmod grid; do
    OMP_NUM_THREADS=4 ./build_unittest/src/unittest_${test}.e || exit $?
done
python3 tests/integration/music_integration_tests.py \
    --music build/src/MUSIChydro --threads 4 --workdir "$(mktemp -d)" \
    beastmode3 conservation_ideal conservation_outflow freezeout_balance \
    bjorken_rk_order ipglasma_paths gpu_backend_freezeout
```

## Results

- The deterministic boost-invariant Woods–Saxon fireball has an x center of
  −0.38 fm, EoS 0, ideal transport and Cornelius at
  $e_{\mathrm{FO}}=0.3$ GeV/fm³. The test starts at $\tau_0=0.6$ fm/c
  with $\Delta\tau=0.02$ fm/c and `gridPadding=2` fm. There is no sampled
  collision system or seed. Its 45×65 grid grows x− from −4.18 to −6.08 fm.
  The x spacing rises from 0.19 to 0.233182 fm, and the y spacing remains
  0.19 fm. The baseline resize needed 55×65 points for the same extent.
  Against a 161×161 fixed-grid reference, entropy flux, energy flux and
  entropy-weighted transverse flow differed by 0.478%, 0.299% and 0.276%.
  The freeze-out x centroid differed from the initial center by
  $3.55\times10^{-4}$ fm.
  [Resolved parameters](../build/validation-tmp/fixed-count/smoke2/beastmode3/music_parameters.dat)
  [Integration log](../build/validation-tmp/fixed-count/smoke2.log).

- The 3D live-resize check reused the deterministic profile-95 fixture from
  the asymmetric-grid investigation. It starts at 0.6 fm/c with a
  45×65×17 grid, $\Delta\eta=0.375$, $\Delta\tau=0.019$ fm/c, a transverse
  center at x = −0.29 fm and $u^x=-0.5$. It uses the analytic ideal-gas
  EoS, with no sources, evolved charges or viscosity. The 0.3 GeV/fm³
  threshold drives the edge check. Surface output and scheduled coarsening
  are off. At 1.436 fm/c, both backends logged the same x− resize at
  unchanged point counts. The host diagnostic calls
  `check_conservation_law` after pressure preparation on each step so the
  balance includes boundary outflow. The changes across the resize step,
  divided by the initial energy, were $1.36\times10^{-8}$ in energy and
  $4.17\times10^{-9}$, $1.51\times10^{-10}$ and $8.54\times10^{-11}$ in the
  three Cartesian momentum components. The maximum relative energy drift
  was $2.74\times10^{-6}$.
  [Diagnostic source](../build/validation-tmp/fixed-count/evolve-diagnostics.cpp)
  [Initial profile](../build/validation-tmp/fixed-count/live-0/ic.dat)
  [Resolved parameters](../build/validation-tmp/fixed-count/live-0/music_parameters.dat)
  [Conservation rows](../build/validation-tmp/fixed-count/live-0/global_conservation_laws.dat)
  [CPU device log](../build/validation-tmp/fixed-count/live-1/music_input.log).

- The unit remap fixtures exercise one-face growth, growth on two axes,
  the overlap of adjacent cells, all three charge integrals, viscous
  reconstruction and scheduled coarsening after a resize. All five unit
  executables and seven selected integration cases passed. The host and
  CPU device backends matched on measured freeze-out fluxes and surface
  cell count in the adaptive fireball. CUDA and Metal hardware runtime
  coverage was unavailable.
  [Final integration log](../build/validation-tmp/fixed-count/final-integration.log).

- A refinement check halved the starting transverse spacings and timestep
  from 0.19 fm and 0.02 fm/c to 0.095 fm and 0.01 fm/c, with scheduled
  coarsening disabled. The adaptive grids had 45×65 and 89×129 points.
  Each run was compared with a wider fixed grid at the same initial
  spacing. The relative resize effects fell from $1.73\times10^{-3}$ to
  $4.05\times10^{-4}$ in energy flux, from $2.21\times10^{-3}$ to
  $4.93\times10^{-4}$ in entropy flux and from $7.50\times10^{-4}$ to
  $1.22\times10^{-4}$ in entropy-weighted transverse flow. The rounded
  padding was 1.90 fm on the coarse grid and 1.995 fm on the fine grid.
  [Refinement log](../build/validation-tmp/fixed-count/refinement.log)
  [Refinement inputs](../build/validation-tmp/fixed-count/refinement/).
