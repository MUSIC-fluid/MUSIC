# MUSIC4GPU items 1–3: Cornelius, the in-memory store, freeze-out data

2026-12-02, on top of `c95a313` (branch `temp`). These are items 1, 2 and 3
of [music4gpu_comparison.md](music4gpu_comparison.md), adapted to this
codebase. Every output is byte-identical to `c95a313`.

- **Machine:** Apple M4 (10 cores), 10 OpenMP threads, Metal, float.
- **Event:** lumpy TATB, 101 × 101 × 41 cells (20 fm, η ± 5), viscous,
  EoS 9, Δτ = 0.02 fm/c, e_fo = 0.26 GeV/fm³.
- **Measurements:** with temporary timers around the calls; they are not
  in the tree.

## Summary

| item | what changed | measured (same output) |
|---|---|---|
| 1 Cornelius | no heap allocation per element; one `Cornelius` per thread | search 1.42 → 1.00 s over 305 checks (−30%) |
| 2 in-memory store | frame filled in parallel, in place; capacity reserved; memory released | store 1.29–1.46 → 0.46–0.53 s (CPU, every 5 steps); 9.95 → 3.26 s and run 16.2 → 11.9 s (Metal, every step) |
| 3 freeze-out data | device runs: e of the checked slice plus the surface cells only; the device keeps the previous checked slice | host freeze-out work 4.3 → 2.1 s (Metal, a check every step). The M4 run is now GPU-bound, so wall time is unchanged; backend 1: 61.4 → 57.0 s |

## 1. Cornelius without allocations

`cornelius.cpp` is the same code MUSIC4GPU started from.

- **Temporaries on the stack:** the centroid and normal temporaries of
  lines, polygons and polyhedra, the cube and hypercube splits, and the
  `not_used` lists are now stack arrays.
- **Normals summed as they are computed:** `Polygon::calculate_normal` and
  `Polyhedron::calculate_normal` add each triangle or tetrahedron normal
  as it is computed. The additions happen in the same order as before, so
  the sum is bit-identical, and no array of normals is needed (MUSIC4GPU
  kept a fixed array of 576 with a heap fallback).
- **One instance per thread:** `Evolve` keeps one `Cornelius` per OpenMP
  thread (`corneliusPerThread_`) and re-`init`s it per slice. Before,
  every η slice of every check built a new one, with hundreds of small
  allocations. The boost-invariant search reuses slot 0.

## 2. The in-memory evolution store

`Cell_info::OutputEvolutionDataXYEta_memory` was a serial loop of
`push_back`s into an unreserved vector.

- **`HydroinfoMUSIC::begin_frame(tau, n)`:** does the τ bookkeeping of
  `dump_ideal_info_to_memory` once per frame and appends n cells.
- **Parallel fill:** the frame is filled with `omp parallel for
  collapse(3)`. Each cell goes to its own slot, in the order of the
  serial loop. `set_ideal_cell` holds the float conversions of
  `dump_ideal_info_to_memory`, which now uses it too.
- **Capacity reserved:** `set_grid_infomatioin` reserves room for
  `nt / output_evolution_every_N_timesteps + 2` frames. Pages that are
  never written are never touched.
- **Memory released:** `clean_hydro_event` frees the memory instead of
  `clear()`ing it.

The EoS getters have no mutable state, so the parallel calls are safe.

Measured with a scratch driver that runs `MUSIC`, stores every 5th (or
every) step and hashes the whole store:

| run | cells | store call, before → after | run_hydro, before → after |
|---|---|---|---|
| CPU, every 5 steps | 29.7M | 1.29–1.46 → 0.46–0.53 s | noise (66–74 s) |
| Metal, every 5 steps | 29.7M | 1.63 → 0.66 s | 10.0 → 9.2 s |
| Metal, every step | 146.8M | 9.95 → 3.26 s | 16.2 → 11.9 s |

The store hash is the same in every case.

**Not done:** packing the frames on the device. With every step stored,
the remaining 3.3 s plus the full sync of each output step are the next
target.

## 3. Freeze-out checks on device runs

### Before

On a device run, a freeze-out step had three host costs:

1. It copied the whole current slice to the host Fields while the next
   step ran (`syncCurrentDuringStep`): 31 components, float to double.
2. It searched.
3. It copied the slice again into `freezeoutFieldCurr` for the next
   check.

With a check every step on the M4, these took 1.54 s, 1.13 s and 1.40 s
of a 7.5 s run.

### Now

This applies to 3+1D runs without `output_vorticity`, on a backend that
can keep a slice. Boost-invariant and vorticity runs, and the CPU code,
are unchanged.

- **Alternating buffers:** the checked slices take turns in two host
  Fields, `foCurr` (the last checked slice) and `foNext`, so nothing is
  copied between them (MUSIC4GPU's A10).
- **Only e for the whole slice:** the host receives e of the checked slice
  (`DeviceHydro::energyDuringStep`, while the step runs). The search's own
  crossing test, now the shared helper `freezeoutCubeCrosses`, lists the
  corner cells of the cubes it will visit (`freezeoutSurfaceCells`).
  Only those cells get every field (MUSIC4GPU's A11):
  - from the running slice of τ_n (`gatherDuringStep`);
  - from the previous checked slice, which the device kept
    (`gatherKept`).
- **The device keeps the checked slice:** after the search,
  `keepDuringStep` copies the slice of τ_n on the device for the next
  check.
- **A full sync still has priority:** when the host holds the slice anyway
  (an output step), it is used directly.
- **Regrids:** before a beastMode 3 regrid, the last checked slice is
  restored on the host from the kept copy, so that it can be remapped.
  The next check then reads it from the host.

### Backend interface

`MusicDeviceApi::keepSlice` is appended to the struct. It is optional:
NULL means the old path.

- **Backend 1:** a vector copy.
- **Metal:** a blit into a shared buffer, queued behind the stages in
  flight. Reads of slot 3 wait for the blit, not for the step.
- **CUDA:** a device-to-device `cudaMemcpyAsync` on the default stream;
  `fetchCells(3)` gathers from it. It type-checks with the syntax-only
  build of the file header (with an `erfc` stub that the header's stubs
  lack, also at HEAD). **Not compiled with nvcc and not run.**

The device summary line counts these checks (`... freeze-out checks from e
and the surface cells`).

### Results

| run (Metal unless noted) | copies to host | freeze-out host time | GPU wait | wall |
|---|---|---|---|---|
| a check every step, before | 1.53 s | 1.40 s search + 1.40 s copy | 2.51 s | 7.6 s |
| a check every step, after | 0.42 s | 1.67 s (e, gather, search) | 4.43 s | 7.7 s |
| every 5 steps, before | 0.55 s | 0.36 s + copy | | 7.1 s |
| every 5 steps, after | 0.33 s | 0.35 s | | 7.1 s |
| backend 1, a check every step | | | | 61.4 → 57.0 s |

On the M4 the host work this removes was overlapping the GPU, which is now
the bottleneck. The gain shows where the host limits the run: backend 1
here, and presumably CUDA, where the full-slice copy goes over PCIe
(untested).

## Tests

- **Byte-identical to `c95a313`:** every `.dat` file, including the binary
  surface and `global_conservation_laws.dat`, in these runs:
  - CPU code;
  - backend 1;
  - Metal, with a check every step and every 5 steps;
  - beastMode 3 with an enlargement and a Δτ change;
  - beastMode 3 with two coarsenings during freeze-out, Metal and
    backend 1. A temporary print confirmed the restore before the
    regrid ran.
- **The in-memory store:** hashed and identical, CPU and Metal.
- **Unit tests:** all pass.
- **Integration suite:** 27 of 27 pass.
