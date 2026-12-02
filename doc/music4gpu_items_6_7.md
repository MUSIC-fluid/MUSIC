# MUSIC4GPU items 6–7: the solver stall break and binned strings

2026-12-02, on top of `571a769` (branch `temp`). These are items 6 and 7
of [music4gpu_comparison.md](music4gpu_comparison.md). Item 6 was measured
and not adopted. Item 7 is in, and its output is byte-identical to
`571a769`.

## 6. Solver stall break: not adopted

MUSIC4GPU stops its float root solves when the iterate stops changing,
because their absolute tolerance (1e-7) was below the float resolution of
u⁰ and stuck lanes ran to the iteration limit.

**Measurement.** I counted the device solver's iterations in float, with
temporary counters in `device_ideal.h`, running backend 1 with `gpu_float
1` (the float kernels on the CPU). The event was the lumpy TATB freeze-out
benchmark of [music4gpu_items_1_3.md](music4gpu_items_1_3.md): 101 × 101 ×
41, viscous, 305 steps.

| solve | calls | iterations | stalled (no change, not converged) | at maxIter |
|---|---|---|---|---|
| v from the guess (secant) | 1.17 × 10⁹ | | — | fails: 0 |
| v hybrid (fallback) | 3 | 9 | 0 | 0 |
| u⁰ hybrid | 6.25 × 10⁸ | 6.57 × 10⁸ (1.05 per call) | 0 | 0 |

**Result.** The solves never stall. Our float runs already raise the
tolerances to 1e-8 absolute and 1e-6 relative (`DeviceHydro`, since the
first GPU phase), above the float resolution. The u⁰ hybrid already stops
when a step does not move the root. A stall break would never fire, so
it is not added.

## 7. Strings on the device: a column index

Each cell of `kernelStringSource` walked every string of the current τ
frame in four loops: energy, remnants, baryon and charge. Only strings
within the skip distance (8 σ_x) of the cell in x and y can contribute.

**Index.** `DeviceHydro::buildStringColumns` appends a column index to the
packed strings (`device_strings.h`):
- The transverse grid is cut into square tiles of `kStrColCells` cells, a
  quarter of the smallest skip distance.
- Each tile lists the strings that can reach one of its cells, in record
  order.

**Kernel.** A cell walks its tile's list (`stringColumn`,
`stringColBegin/End`, `stringColAt`). The strings it no longer visits are
exactly those every loop skipped for that cell, and the visited ones keep
their order. The sums are therefore the same, bit for bit.

**Reach of a string**, per transverse direction:
- the energy source is at `stringTransverseCoord`, within ½ |tilt| |x_l −
  x_r| of the centre (the tilt > 0 cap only pulls it in);
- the remnant, baryon and charge sources are at the two ends;
- the reach adds the skip distance and one cell on each side for rounding;
- a string whose box is not finite is listed in every tile, as the old
  loop would have let its NaN through.

**Fallback.** In float the index is used only while the buffer stays
below 2²⁴ values, which float holds exactly. Otherwise `kStrColNX` = 0 and
every cell walks every string, as before.

The CPU code (`HydroSourceStrings`) is unchanged. The CUDA backend
type-checks with the change but was not compiled with nvcc or run.

### Results

**Event.** A synthetic strings event of 400 strings: copies of the three
strings in `tests/test_source_terms`, spread by 3 fm in x and y.
- grid 121 × 121 × 61 over 20 fm, σ_x = 0.4 fm, viscous with n_B,
  Δτ = 0.02 fm/c;
- strings deposit until τ ≈ 2 fm/c;
- `MUSIC_METAL_PROFILE` for the kernel times.

| run | string kernel, before → after | packing the strings (whole run) |
|---|---|---|
| Metal | 9.52 → 5.76 s (−40%) | 0.006 → 0.010 s |
| Metal, `stringTransverseShiftFrac 1.5` | 9.40 → 5.63 s (−40%) | 0.006 → 0.010 s |
| Metal, beastMode 3, 12 fm grid | 3.81 → 2.88 s (−24%) | 0.005 → 0.009 s |
| backend 1 (double), whole run | 213 → 172 s | |
| backend 1, tilt 1.5, whole run | 318 → 257 s | |

What remains is set by the strings' reach: with 8 σ_x on each side, a
cell in the dense centre is reached by most strings.

### Tests

**Byte-identical to `571a769`:** every `.dat` file except
`music_parameters.dat`, which records the build's commit. The runs:
- Metal and backend 1 (double);
- `stringTransverseShiftFrac 1.5`;
- `string_tilt_update 1`;
- beastMode 3 with Δτ changes;
- the 40-string event of the integration tests.

Two runs stop at MUSIC's e < 10⁵ GeV/fm³ sanity check, in both builds at
the same step: the synthetic event stacks hundreds of copies of three
strings. Their outputs match up to that point, more than 1 fm/c of
deposition.

**Unit tests:** all pass.

**Integration suite:** 27 of 27 pass, including `gpu_backend_sources`
(backend 1 against the CPU code, 0 difference).
