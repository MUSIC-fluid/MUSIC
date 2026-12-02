# MUSIC4GPU compared with this codebase: optimizations worth adopting

2026-12-02. Compared against [jhputschke/MUSIC4GPU](https://github.com/jhputschke/MUSIC4GPU)
at `a31f166` (99 commits, CUDA + Metal, X-SCAPE oriented). Code
optimizations only; physics changes are out of scope.

## How the two ports differ

| | MUSIC4GPU | this codebase |
|---|---|---|
| precision | float on CUDA and Metal | double (backend 1, CUDA), float (Metal, CUDA `gpu_float 1`) |
| math mode | `--use_fast_math` (CUDA), fast math (Metal) | exact IEEE; exact fast division in the 4D EoS and the solver; relaxed math rejected (`gpu_benchmark_and_next_steps.md` §7) |
| KT faces | each face computed twice, by both cells (hence their `symmetric_flux_fallback` conservation fix) | each face computed once (`computeFaceFluxes`) |
| kernels vs host | separate port, agrees to ~1e-5 | kernels mirror the host statement by statement; backend 1 is bit-identical |
| state residency | resident across steps; per-step D2H copy-back still on (their "Phase C" deferred) | lazy host sync; conservation rows, grid-edge check, coarsening reduction on the device |
| sources | filled on the CPU, uploaded each substep | strings evaluated on the device |
| vacuum | `active_region_eps` (opt-in): 8×8×4 blocks return early, not bit-identical | `vacuumSkipEnergy`: per face / per cell, on by default |
| discrete-GPU memory | managed memory, later device buffers + pinned staging | device buffers + pinned staging |

We are ahead on residency, conservation and host/device agreement. The
items below are where MUSIC4GPU has something we lack.

## Candidates, in order of expected value

### 1. Cornelius without heap allocations, one instance per thread (bit-identical)

**Done:** see [music4gpu_items_1_3.md](music4gpu_items_1_3.md).

MUSIC4GPU `b972b04`. `cornelius.cpp` allocates and frees small arrays for
every line, polygon and polyhedron centroid/normal and every cube split;
`FindFreezeOutSurface_Cornelius_XY` builds a new `Cornelius` and new
`fluid_cube`/`cube` arrays for every η slice of every check. They replaced
these with fixed-size stack arrays (heap fallback beyond 576 tetrahedra)
and one `Cornelius` per OpenMP thread, re-`init`ed per slice: search
13.1 → 9.2 ms per check, surfaces bit-identical. Applies to CPU and GPU
runs alike. Ours has the same structure (`src/cornelius.cpp:68`,
`:168`, `:278`; `src/evolve.cpp:1369`).

### 2. The in-memory evolution store (`store_hydro_info_in_memory`)

**Done, except the device pack:** see [music4gpu_items_1_3.md](music4gpu_items_1_3.md).

MUSIC4GPU `d64e102`, `2a55f96`, `c211513`, `f8338cc`.
`Cell_info::OutputEvolutionDataXYEta_memory` (`src/grid_info.cpp:~390`)
is the same serial loop they started from: one `push_back` per cell
into an unreserved `lattice_ideal`, and three EoS calls per cell, where
`get_entropy` evaluates P and T again.

* **Parallel fill + reserve (bit-identical).** Fill each frame with
  `omp parallel for collapse(3)` into its slot (the flat index
  reproduces the push order), do the τ bookkeeping once per frame, and
  reserve the store from `nt / output_evolution_every_N_timesteps`.
  They measured 3.3× on 16 threads for this function.
* **Write frames in place, huge pages.** `begin_frame/commit_frame`
  writing straight into the store with no zeroing, and
  `madvise(MADV_HUGEPAGE)` on Linux: ~10 page faults per frame instead
  of ~5000.
* **Pack on the device.** A kernel computes `e, P, s, T, u` for the
  down-sampled grid and only that buffer crosses. For them it was not
  bit-identical (table EoS vs host formula), but our device EoS mirrors
  the host, so backend 1 should be bit-identical and Metal float within
  rounding. It removes a full-slice sync per output frame.
* **Release memory.** `clean_hydro_event` calls `clear()`, which keeps
  the capacity; use `shrink_to_fit` or swap with an empty vector.

### 3. Freeze-out checks: less data to the host (bit-identical)

**Done:** see [music4gpu_items_1_3.md](music4gpu_items_1_3.md).

MUSIC4GPU `2ea5a34` (A10, A11). We already overlap the copy of the
current slice with the next step (`gpu_benchmark_and_next_steps.md`
§8). They go further:

* **A10:** two buffers take the checked steps in turn, so the previous
  checked step is never copied into a "prev" buffer.
* **A11:** only e comes to the host. The cubes Cornelius will visit are
  found from e with Cornelius' own crossing test, and the other fields
  are gathered on the device for those corner cells only (from the
  current slice and a device copy of the previous checked step).
  Freeze-out host time per check fell 30–60%. They keep full copies for
  the boost-invariant search and vorticity output, and for any failed
  gather.

This is our `gpu_host_device_communication.md` §3.4 ("freeze-out
detection on the device"), and they have a working design for it.

### 4. CUDA kernel tuning (bit-identical)

Our CUDA backend launches 1D kernels with no tiling. From their
README_CUDA phases 2 and 3:

* `const __restrict__` / `__ldg` on the EoS tables and the stencil
  reads (the read-only cache tolerates the per-lane index divergence of
  table lookups; `__constant__` does not).
* Block size from `cudaOccupancyMaxPotentialBlockSize` per kernel.
* Shared-memory halo tile for the bandwidth-bound radius-1 stencil (their
  W-source kernel, our W-face/divergence step): −16% on that kernel.

None of these changes the arithmetic. They need a CUDA machine to
measure; the Metal threadgroup sizes were already tuned in phase 6.

### 5. Block-level early exit on the device (opt-in, not bit-identical)

MUSIC4GPU `d78b4f5` (Phase 8). On top of our per-face/per-cell skip,
whole blocks with no matter within a 3-cell halo return before reading
anything; their cells are copied into all three slices once when the
block turns inactive, so the pointer rotation leaves them alone. Flags
are rebuilt every 0.1 fm/c on the device, without a host sync. They
measured ×0.69–0.74 kernel time (Au+Au), ×0.47 (O+O).

For us the gain is smaller, because the vacuum skip already removes the
face solves and the viscous update of frozen cells. What a block exit
would add is skipping the remaining per-cell work (FirstRKStepT, the W
dilution, the loads). That changes the vacuum, so it would be an opt-in
mode, and it should be measured against the current skip before it is
built.

### 6. Solver stall break

**Measured, not adopted:** our float solves never stall; see [music4gpu_items_6_7.md](music4gpu_items_6_7.md).

MUSIC4GPU `48e8776`. Their float solvers stopped on an absolute step
below 1e-7, which is below the float ulp of u⁰ above ~1.7, so stuck
lanes ran all 60 iterations. They added a break when the iterate stops
changing (`v == v_old`): the reconstruction kernel took half the time.
We already raise the float tolerances to 1e-6 relative / 1e-8 absolute,
and measured a mean of 1.95 EoS calls per face solve with a tail to 25,
so the gain will be smaller. The break is cheap to try on Metal float.
In double it would apply to host and device together and keep backend 1
bit-identical, but it would change CPU results in the cases that now
reach `max_iter`.

### 7. Strings on the device: bin by transverse reach (bit-identical)

**Done:** see [music4gpu_items_6_7.md](music4gpu_items_6_7.md).

MUSIC4GPU `fa6ec5b`. Every cell walks every string of the current τ
(`kernelStringSource`), although only strings within 8 σ_x in x and y
can contribute. They bin the lists by the transverse box each string can
reach (one bin per grid cell, entries kept in list order) and walk only
the cell's bin: bit-identical, string evaluation 7.9 → 3.7 s/event. We
already have the other two of their string changes (per-string constants
on the host, and skipping zero η envelopes, `device_strings.h:228`), and
the kernel only runs when there are active strings
(`device_hydro.cpp:1634`).

### 8. Host threads while the GPU works (CPU time, not wall time)

* `OMP_WAIT_POLICY=passive` as the default in GPU runs (`setenv` with
  overwrite 0 in a constructor, plus `kmp_set_blocktime(0)` under
  libomp). On their 20-core Grace host, spinning workers burned 106
  core-seconds in a 6 s run. On the M4 we saw no wall-time effect; the
  point is the CPU time of jobs that share a node.
* CUDA: an opt-in `cudaDeviceScheduleBlockingSync` (their
  `MUSIC_CUDA_SYNC=block`): −29% CPU per event at unchanged throughput
  with 4 jobs on one GPU.

### 9. Smaller items

* **Diagnostics cadence:** `output_diagnostics_every_N_timesteps`
  gates the per-step summary diagnostics (anisotropy, conservation rows).
  Our benchmark doc lists "make the per-step diagnostics optional" as a
  to-do for small grids. If it gates `check_conservation_law`, the
  time-integrated outflow must still be accumulated every step.
* **A host-side scoped timer** (`bench_timer.h`, `MUSIC_PROFILE=1`) for
  every backend. Today only `MUSIC_METAL_PROFILE` exists.
* **Checkpoint/restart** (`MusicCheckpoint`, `1303079`): a run starts
  from another run's state. Useful for jet legs on a shared background;
  more of a workflow feature than a speed-up.
* **Event-level parallelism docs:** one event per GPU, CUDA MPS for
  several events per GPU, with measured throughput (README_CUDA).

## Not to adopt

* `--use_fast_math` / Metal fast math: rejected here for good reasons
  (rounding flips the solver's discrete decisions).
* Their warp-vote Newton exit, `__constant__` EoS tables, FP16: they
  measured and rejected these themselves.
* Dual-stream H2D prefetch of the state: we already keep the state on
  the device.
* `late_delta_tau`, the vacuum-at-rest reset, the non-finite W guard,
  `symmetric_flux_fallback`, `quest_revert_as_cpu`: these change physics
  or fix problems specific to their port (a double-computed face, float
  quantities that do not match the CPU).
* The serial-diagnostics fixes (`output_momentum_anisotropy_vs_tau`
  OpenMP, parallel η-slice freeze-out search): ours already has these.
