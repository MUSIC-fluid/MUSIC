# In-memory thermal electromagnetic emission

This investigation checks that MUSIC can supply the photon package with
fluid cells from the live evolution grid, and that the resulting photon
and dilepton spectra carry the correct quadrature weights when the grid
is sampled at lower resolution.

## Interface

The tested MUSIC base was `c263bda` on `EMWrapper`. The external package
and its rate tables are pinned to `photonEmission_hydroInterface`
commit `d712d9838475dc8cf1d6e2ed8ebc035d3c58408b`. The online path
reuses the package's MUSIC 3D rate integrator and spectrum output.
[Photon package revision](https://github.com/chunshen1987/photonEmission_hydroInterface/commit/d712d9838475dc8cf1d6e2ed8ebc035d3c58408b)

MUSIC obtains (T), (mu_B), (p) and (c_s^2) from its EoS.
It passes (T) and (mu_B) in GeV, (e+p) in GeV/fm³, and the shear
and bulk stresses divided by (e+p), following the MUSIC binary reader
convention. The five independent shear components are in the fluid
rest frame. For 3D, the flow data use Cartesian (u^x,u^y,u^z),
with (u^z = u^	au sinheta_s + (	au u^eta)cosheta_s).
The boost-invariant path uses the (eta_s=0) slice and evaluates
each rapidity quadrature node with momentum rapidity (y-eta_s).
The package handles the QGP and hadronic bulk input normalization.

Each 3D coarse sample carries (N_xN_yN_eta,Delta x,Delta y,
Deltaeta_s) times (sum_j 	au_jDelta	au_j), in fm⁴. The block
sizes are clipped at the grid edges. The time sum covers the eligible
hydro steps represented by that sample. At the end of a run, at a
timestep change, and before a transverse remap, MUSIC flushes the
pending block. The boost-invariant path replaces the (eta_s) block
width by the configured Gauss–Legendre weight. Within a coarse block
the rate is evaluated on the nearest grid cell to its spatial center
with ties toward the lower index, at the first eligible time. This is
a quadrature approximation for nonlinear rates and the temperature cut.
The optional time- and position-differential outputs use the
representative sample's (	au) and (x) coordinates.

## Reproduction

Use the bundled photon parameters and rates from the revision above.
The integration test generates a deterministic Gaussian IP-Glasma-format
fixture (MUSIC profile 9). Its peak scale is 11 GeV/fm³ with a
0.95 fm transverse width parameter and (u^x=0.12). The synthetic
fixture uses the default nominal `ecm 200` GeV. The 3D run has
(11 	imes 11 	imes 5) cells with spacings (1,mathrm{fm}),
(1,mathrm{fm}), (0.4), and starts at (	au_0=0.6) fm/(c)
with (Delta	au=0.02) fm/(c) and evolution duration 0.08 fm/(c).
The 2D test uses one hydrodynamic rapidity plane. Both use the hotQCD
EoS (`EOS_to_use 9`), shear viscosity with (eta/s=0.12), bulk
viscosity setting `T_dependent_Bulk_to_S_ratio 1`, and
`Do_FreezeOut_Yes_1_No_0 0`. The hotQCD table came from the
[default binary table download](../EOS/download_hotQCD.sh), with
SHA-256 `140826a2b13112f8dc405b9a3d98cd7321c3463f225aac9b22b99d22a2acf63b`.

The 3D emission time window is 0.61–0.68 fm/(c) and the 2D
window starts at 0.62 fm/(c) to align the standalone interpolation
grid with the hydro samples. The photon cuts are (T_mathrm{dec}=0.105)
GeV, (T_mathrm{cutlow}=0.10) GeV, (T_mathrm{cuthigh}=0.80) GeV
and (T_mathrm{sw}=0.180) GeV. The tests use 4 transverse momentum
nodes, 12 azimuthal nodes, 3 photon momentum rapidities in
([-0.5,0.5]), and 3 dilepton masses in ([1,3]) GeV.
The 2D test uses 10 spacetime rapidity nodes on ([0,3]) and their reflections.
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

The dependency pin was verified with a temporary checkout at
`57f7897` containing a deliberate compile error in its working copy of
`PhotonEmission.cpp`. CMake extracted the pinned source and inputs, and
the resulting snapshot matched the snapshot from the regular checkout.

The test compares the equilibrium and total photon spectra and harmonics
and the LO and NLO dilepton spectra and harmonics. The scale for each
output column is its maximum absolute reference value, with a floor of
(10^{-8}) for near-zero harmonic coefficients. The yield columns use
their own maxima. The tolerance of (3	imes10^{-5}) allows for
single-precision MUSIC records and the seven significant digits of
each text output.

| Case | Reference | Maximum scaled difference |
| --- | --- | ---: |
| 3D with unit strides | Standalone binary reader on the same hydro event | (1.28	imes10^{-9}) |
| 3D with strides ((3,2,3,3)) in ((	au,x,y,eta_s)) | Standalone reader with each representative repeated in all fine bins it represents | (4.12	imes10^{-8}) |
| Boost invariant | Standalone boost-invariant reader on the same sampling grid | (2.32	imes10^{-7}) |
| 3D coarse with `gpu_backend 1` | Coarse host run with `gpu_backend 0` | Identical at output precision |

The coarse case includes partial blocks on every axis and samples up to
96 cells before temperature cuts, compared with 2,420 at unit strides.
It produced its spectra without an evolution history file, and its
`global_conservation_laws.dat` values exactly matched the unit-stride
host run. As a separate timestep-change check, use the 3D coarse
input with `beastMode 2` and `Total_evolution_time_tau 3.9`. Run the
window 4.42–4.48 fm/(c) with a time stride of 4, then run two
unit-time-stride references with `tau_start = tau_end` at 4.42 and 4.44
fm/(c), keeping the same spatial strides. The hydro timestep changed
from 0.02 to 0.04 fm/(c) at 4.44 fm/(c). The coarse photon yield
agreed with the weighted sum of the two references to (4.69	imes10^{-8})
of the peak reference yield.

Release and unit-test builds used Apple Clang 21, GSL 2.8 and, for
emission, HDF5 2.1.1 on Apple M4. The device CPU kernel run used double
precision. All five selected integration cases and all five unit
executables passed. The Metal-enabled build succeeded, but the runtime
reported `Metal: no Metal device`. CUDA, adaptive transverse remapping
with emission, and production-event speedups remain unverified.
