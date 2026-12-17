# Event-averaged string source from 3dMCGlauber (Initial_profile 132)

## Question

3dMCGlauber (branch `event-averaged-source`, `event_averaged_source = 1`) can
average the string source terms of many events in a centrality class. It
computes them as `HydroSourceStrings` does, and aligns every event to its
mid-rapidity participant plane Ψ₂. How should MUSIC read this file and start
hydrodynamics from it, depositing everything in one time step as profile 131
deposits each string at its τ_form?

## Revisions

- MUSIC: branch `event-averaged-source`, from `gpu` at 4c4bbda.
- 3dMCGlauber: branch `event-averaged-source`, from e3d9df4. The file
  format and the producer's checks are described in 3dMCGlauber's
  `doc/2026-12-17-event-averaged-source.md`.

## The file

The file is float32 in native byte order, with a header of 16 values:

```
version (1), ncol (9), neta, nx, ny, eta_min, deta, x_min, dx, y_min, dy,
nev, <E> [GeV], <Pz> [GeV], <Npart>, 0
```

It is followed by `neta*nx*ny` rows, with η_s slowest and y fastest:

```
eta_s, x [fm], y [fm], s^tau, s^x, s^y, s^eta [GeV/fm^2], s_B, s_Q [1/fm^2]
```

The columns are s^μ = ∫dτ τ J^μ, the string source integrated over its
deposition time. s^η is the integral of MUSIC's `j_mu[3]` (τJ^η). The
totals of the grid are:

- E = Σ (s^τ cosh η + s^η sinh η) dx dy dη
- P_z = Σ (s^τ sinh η + s^η cosh η) dx dy dη
- N_B = Σ s_B dx dy dη, and N_Q likewise.

## Implementation

`HydroSourceEventAveraged` (`src/hydro_source_event_averaged.{h,cpp}`):

- **Grid.** The constructor reads `Initial_Distribution_input_filename`. It
  checks the version, the column count, the length, that every row lies on
  the header's grid, and that every value is finite. It then sets the hydro
  grid to the file's grid (`nx, ny, neta, delta_*, *_size`, and
  `x_min, y_min, eta_min`), warning when the input file asked for a
  different one. The run must be 3+1D (`boost_invariant 0`).
  `check_parameters` no longer requires `Grid_size_in_eta ≥ 2` for 132.
- **Time.** All of the source is deposited at τ_s = `Initial_time_tau_0`.
  `is_active_at(τ)` is true for |τ − τ_s| ≤ Δτ/2, as `HydroSourceTmunu`
  does. With Heun RK2, both the second stage of the step from τ_s − Δτ and
  the first stage of the step from τ_s are evaluated at τ_s, and each adds
  ½ τ Δτ J^μ to τT^{τμ}. So `Init::InitArena` starts the evolution at
  τ₀ = τ_s − Δτ from an empty grid (the `initial_with_zero_XY` branch of 13
  and 131), and
  - J^μ = s^μ / (ħc τ Δτ) [1/fm⁵], so the deposit of τT^{τμ} is s^μ/ħc,
  - ρ_B = s_B / (τ Δτ), and ρ_Q = s_Q / (τ Δτ). With
    `use_rhoQS_to_rhoB_ratios`, ρ_Q is `ratio_q` times the ρ_B source, as
    for strings.

  With `resetDtau`, Δτ is first limited by the CFL condition on the file's
  grid. This is the same condition as `Init` uses for other profiles, but at
  τ₀ = τ_s − Δτ: Δτ ≤ τ_s r/(1 + r), with r = Δη·`dtaudxRatio`. Δτ ≤ τ_s/2
  in all cases, so τ₀ > 0.
- **Space.** The source is read at the nearest file cell, and only when
  (x, y, η) lies on one (tolerance 1e-6 cell). Elsewhere, for example after
  a regrid, it is zero. The source is not interpolated, because each cell
  holds the integral over its volume and must be deposited unchanged.
- **Registration.** 132 is added in:
  - `MUSIC::generate_hydro_source_terms`;
  - `Init::InitArena` and `InitTJb`;
  - `Evolve::EvolveIt`: `gridSourceActive`, so no coarsening or resize while
    the source is active, plus the η-window sync and the phase-diagram
    output of 13/131.
- **GPU backends.** The non-string sources are evaluated on the host
  (`computeSource`) when `is_active_at` is true, so 132 runs on every
  backend.

## Checks

Build: `cmake -S . -B <build> -DCMAKE_BUILD_TYPE=Release -Dmetal=ON`, on an
Apple M-series Mac with Apple clang. Unit tests: `-Dunittest=ON`, run from
the repository root.

1. **Unit tests** (`src/bugfix_unittest.cpp`):
   - `HydroSourceEventAveraged: grid, deposit and totals` covers the grid
     override, the active window (±0.49Δτ in, ±0.51Δτ out),
     J^μ = s^μ/(ħc τ Δτ) and the ρ_B and ρ_Q sources at one cell,
     `ratio_q`, zero off the grid and off the cells, and `get_totals`.
   - `HydroSourceEventAveraged: invalid files are refused` covers a missing
     file, 8 columns, a file too short or too long, a NaN, and
     `boost_invariant`.

   `unittest_bugfix.e`: 57 test cases and 1,142,655 assertions pass. This
   needed `EOS/hotQCD` from `EOS/download_hotQCD.sh`, which an existing EoS
   test reads; it is not committed. The other unit tests pass.
2. **Integration test** `averaged_source`
   (`tests/integration/music_integration_tests.py`):
   - Input: a synthetic file of three Gaussian blobs (41×41×49 cells), each
     with a longitudinal and radial flow and net P_z, B and Q. The input
     grid differs from the file's grid, which tests the override.
   - Run: ideal hydro, τ_s = 0.6 fm/c.
   - Results: E is 6e-12·E_file before τ_s and E_file/2 at τ_s (to 9e-8).
     From τ_s + Δτ on, E, P_x, P_y, P_z, N_B and N_Q equal the file
     totals within 1.4e-7 (relative to E_file, or to N_B and N_Q).

   ```
   python3 tests/integration/music_integration_tests.py --music <build>/src/MUSIChydro averaged_source
   ```
3. **GPU backends.** `gpu_backend_sources` gained the case "averaged source
   viscous". Its conservation history agrees with the CPU:
   - backend 1 (CPU via the device path): 0;
   - Metal float: 2.2e-7 in E, 6.3e-8 in N_B.

   The existing cases are unchanged.
4. **End to end.** Inputs:
   - 3dMCGlauber Au+Au at √s_NN = 200 GeV, 20–30% (`Nstrings`
     centrality, a 50,000-event minimum-bias table), 50 events, seed 777;
   - `averaged_source_x_size=24 averaged_source_nx=81
     averaged_source_eta_size=14 averaged_source_neta=57`, giving
     dx = 0.3 fm and Δη = 0.25;
   - the other parameters as in 3dMCGlauber's `input`.

   The file is run with MUSIC, using `example_inputfiles/3D_dynamical/
   music_input_mode_2` (NEOS4D, η/s = 0.08, B and Q on) and
   `Initial_profile 132`, τ_s = 0.6 fm/c, Δτ = 0.01 fm/c.

   | | file header | MUSIC at τ_s | MUSIC from τ_s + Δτ |
   |---|---|---|---|
   | E [GeV] | 16554 | 8277.0 | 16554.0 |
   | P_z [GeV] | −146 | −73.0 | −146.0 |
   | N_B | 165.54 | 82.77 | 165.540 |
   | N_Q | 65.66 | 32.83 | 65.660 |

   Later, N_B and N_Q stay constant to 3e-11. E and P_z drift by at most
   9e-6·E up to τ = 4.5 fm/c, through the viscous evolution and the grid
   edges, not through the source.

## Limits

- The file's grid is the hydro grid. It cannot be enlarged on a re-run
  (`reRunEnlargesGrid` only knows 13/131), and dynamic grid determination
  does not apply. Choose the producer's grid (`averaged_source_*_size`,
  `averaged_source_n*`) for hydro.
- The whole source enters at one τ_s, so the hydro starts with every string's
  energy at once, not over τ_form as in 13. τ_s is the user's choice.
- Strangeness has no source (3dMCGlauber has none).
- 3dMCGlauber writes the float32 file in native byte order, and the reader
  assumes the same order.
