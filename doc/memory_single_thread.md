# Memory use of a single-thread CPU run (OSG)

On OSG, MUSIC runs as single-core jobs, and the memory request is what
limits how many jobs a site will start. This report lists what takes the
memory in a CPU run (`gpu_backend 0`, `OMP_NUM_THREADS=1`) and the three
changes that remove about a third of it. They do not change any result:
the outputs are bit for bit the same.

## Where the memory goes

All the large arrays are per cell. A `Fields` slice holds 24 doubles per
stored cell, ghost cells included: e, the four charges/bulk scalars,
u^μ, and the 14 components of W^{μν}. With 2 ghost layers per side, a
120 × 120 × 107 grid has 124 × 124 × 111 = 1.71 M stored cells, so one
slice is 328 MB.

Before these changes, a 3+1D viscous run allocated, in doubles per stored cell:

| array | where | doubles/cell | when |
|---|---|---:|---|
| `arenaFieldsPrev/Curr/Next` | `music.h` | 72 | always |
| `freezeoutFieldPrev` | `Evolve::EvolveIt` | 24 | always (read only for the 3+1D vorticity output) |
| `freezeoutFieldCurr` (slice of the last freeze-out check) | `Evolve::EvolveIt` | 24 | always |
| `faceFluxes_` (KT fluxes, 7 currents × 3 directions) | `Advance` | 21 | always |
| `wFluxDiv_` | `Advance` | 10 | viscous |
| `wSource_` | `Advance` | 9 | always |
| `sourceCache_` | `Advance` | 7 (interior cells) | while sources deposit (vacuum skip on) |
| `pressureCurr_/Prev_` | `Advance` | 2 | always |
| `muBOverTCurr_/Prev_` | `Advance` | 2 | baryon diffusion |
| vacuum masks | `Advance` | 3 bytes | vacuum skip on |

That is about 170 doubles, or 1.36 kB, per cell. On top of it come the
EoS tables, a fixed cost per EoS:

| EoS | tables in memory |
|---|---:|
| 20 (NEOS 4D, `neos4D`, 6 float tables) | 441 MB |
| 14/17 (NEOS BQS) | ~14 MB |
| 9 (hotQCD), 10 (s95p), ... | < 4 MB |

The freeze-out surface is streamed to `surface_eps_*.dat`, and the
Cornelius workspaces are small, so neither adds anything sizeable.

Measured with `/usr/bin/time -l` (peak memory footprint) for the
`example_inputfiles/3D_dynamical` string event, 120 × 120 × 107 cells,
EoS 20, one thread, `average_surface_over_this_many_time_steps 20`, 98
steps: **2.77 GB**. The table predicts 0.44 GB of EoS plus
171 × 8 B × 1.71 M = 2.33 GB of fields.

## Changes

### 1. Store the previous freeze-out slice only when it is read

`freezeoutFieldPrev` was allocated at full size and zero-filled (so
resident) in every run. Only the 3+1D vorticity output reads it
(`storeFreezeoutPrev`). Otherwise it now stays at one cell, and the
beastMode 3 regrid no longer resizes it. **−24 doubles/cell.**

### 2. Read the slice of the last freeze-out check from `fpPrev`

The surface finder compares the current slice with the slice of the
last check, which `freezeoutFieldCurr` kept as a copy. With
`average_surface_over_this_many_time_steps 1` (the default), every step
after the freeze-out start is a check. If Δτ is also fixed (beastMode < 2:
no extrapolation of `fpPrev` and no regrid), that copy is equal to
`fpPrev`: the RK step only rotates the pointers and writes `fpNext`. The
host path (`freezeoutSliceIsPrev`) then reads `fpPrev`, and
`freezeoutFieldCurr` stays at one cell. **−24 doubles/cell** when it
applies. The device path is unchanged: there `fpPrev` is not synced on
the freeze-out steps.

### 3. Update the cells in slabs of η planes

`Advance::AdvanceIt` computed the face fluxes and the W divergences of
the whole grid, then updated the cells. It now loops over slabs of η
planes of about `kSlabCells` = 65536 cells (5 planes of 120 × 120), and
for each slab:

1. `computeFaceFluxes(…, eta0, eta1)` computes the faces of the slab's cells;
2. `Diss::computeWDivergences(…, eta0, eta1)` computes the W divergences of the slab;
3. the cell loop updates the slab.

The buffers hold one slab (`Fields::slabRange` maps a storage index to
the slab's buffer). The η faces at a slab boundary are needed by both
slabs. They are carried over, not recomputed: `FaceFluxes::shiftEtaFaces`
for the KT fluxes and `Diss::wEtaCarry_` for the W faces. So every face
is still computed once, by the same statements, and the results do not
depend on the slab size. The vacuum-skip face counts are unchanged too.
The cell update writes only `arenaFieldsNext` and reads
`arenaFieldsCurr`/`Prev`, so updating slab by slab is legal. A 2+1D grid
is a single slab, as before. **−40 doubles/cell** (faces 21, W flux 10,
W source 9), replaced by about 40 × 65536 doubles = 21 MB.

`unittest_bugfix` checks that slabs of 1–3 planes give the same face
fluxes and W divergences as the whole grid, bit for bit.

## Results

Fields after the changes, in doubles per stored cell (3+1D viscous):

| | before | after, facTau > 1 | after, facTau = 1 (beastMode < 2) |
|---|---:|---:|---:|
| hydro slices | 72 | 72 | 72 |
| freeze-out slices | 48 | 24 | 0 |
| face fluxes + W divergences | 40 | ~0 (one slab) | ~0 (one slab) |
| other | 4–11 | 4–11 | 4–11 |
| **total** | **~170** | **~105** | **~81** |

Measured peak memory footprint (`/usr/bin/time -l`, MB = 10^6 bytes), one
thread, Apple M4, Release build without Metal:

| run | before | after | change |
|---|---:|---:|---:|
| 3D_dynamical, 120 × 120 × 107, EoS 20, facTau 20 | 2767 MB | 1933 MB | −30% |
| 3D_dynamical, 60 × 60 × 107, EoS 20, facTau 1 | 1044 MB | 787 MB | −25% |
| 3D_dynamical, 40 × 40 × 107, EoS 20, facTau 1 | 715 MB | 602 MB | −16% |

Without the 441 MB of the EoS 20 tables, the field memory goes down by
36% (120 × 120, facTau 20) and 43% (60 × 60, facTau 1). The smaller the
grid, the larger the EoS share: with the small EoS tables (hotQCD,
NEOS BQS) the whole run shrinks by about as much as its fields.

Run time (same machine, runs alternating between the two builds):

| run | threads | before | after | change |
|---|---:|---:|---:|---:|
| 3D_dynamical, 60 × 60 × 107, EoS 20, facTau 1, 280 steps | 1 | 623 s | 609 s, 589 s | −2% to −5% |
| 3D_dynamical, 40 × 40 × 107, EoS 20, facTau 1 | 1 | 174.3 s, 174.6 s | 181.0 s, 178.0 s | +2% to +4% |
| 3D_dynamical, 40 × 40 × 107, EoS 20, facTau 1 | 4 | 49.1 s | 49.8 s | +1.4% |

A second baseline run of the 60 × 60 case took 1812 s, apparently on an
efficiency core (a background job), and is left out. The run time
changes by a few percent either way, about the run-to-run spread of
these builds: the slab loop costs one extra parallel region per slab,
and its buffers stay in cache.

## Checks

* All outputs (`*.dat` except `music_parameters.dat`) are byte-identical
  to the baseline (HEAD c33e081) in:
  * the integration suite: 2767 files, 26 passed, 2 skipped (emission,
    memory_history);
  * 20 extra runs that use the freeze-out paths: the inputs of
    `freezeout_balance`, `rerun_2d`, `rerun_source`, `vacuum_skip_on`
    and `gpu_freezeout_3D_viscous_fireball` with facTau 1, facTau 1 +
    beastMode 1, facTau 1 + `output_vorticity 1`, and facTau 2;
  * the 120 × 120 × 107 string run above (conservation file and surface).
* The `gpu_backend*` tests (backend 1 against the host code) pass.
* All unit tests pass, including the two new slab tests.

## Further options (not done)

* **Allocate only the `Fields` components a run uses.** Each slice
  carries all 24 components. A run without diffusion never uses
  `Wmunu_[10..13]`, a run without Q/S never uses `rhoq_`/`rhos_`, and a
  run without chemical bulk never uses `piBulkChem_`. Up to 8 of 24
  components could share one block of zeros per slice, which would save
  up to a third of the hydro slices (24 doubles/cell over three slices).
  It needs every write to those components to be checked (a shared zero
  block must stay zero), and the device upload, which assumes 24
  contiguous blocks, to follow.
* **Map the EoS 20 tables instead of reading them.** At 441 MB they are
  the largest single item in a small 3+1D run. With `mmap` of the binary
  files, the pages would be clean and shared between jobs on the same
  node. Whether that helps depends on how the site's batch system counts
  page-cache memory (HTCondor with cgroups usually counts it, but can
  reclaim it).
* **Free `sourceCache_` earlier.** It is released once the sources end.
  The peak of a string run usually falls while they are still active, so
  it does not lower the peak.
* Float storage of any field would change the results, so it is not
  considered here.
