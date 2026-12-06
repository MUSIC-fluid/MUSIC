# Baryon rest mass for the strings source

## Question

With 3dMCGlauber's `useQuarks=1` and `FSBaryonFluctStringBreaking=1`, a
string's baryon charge sits at its own `eta_s_baryon` and `y_baryon`. These
can be far from where the string deposits its energy. MUSIC then deposits
baryon number in cells with little or no energy. 3dMCGlauber commit `50405a1`
("Give baryon charges a rest mass in the energy profiles", see its
`doc/2026-12-05-baryon-rest-mass.md`) fixes this in its own energy profiles.
This change applies the same scheme to the MUSIC strings source
(`Initial_profile 13` and `131`).

## Scheme

`string_baryon_rest_mass` (GeV, default 0 = off) sets m, the rest mass per
unit baryon charge. When m > 0, each baryon charge of a string row (left and
right) does the following:

1. **On the string.** The baryon is placed at the string's transverse
   position at its eta_s:
   `getStringTransverseCoord(x_pl, x_pr, fraction(eta_s_baryon), string_tilt)`,
   and the same for y. This is the point where the string deposits its energy
   at that eta_s. The positions are stored in the new `QCD_string` fields
   `x_bl`, `y_bl`, `x_br`, `y_br`. These are read at read-in from the ends
   `x_pl` ... `y_pr`, so nothing changes when m = 0. The rhoB source uses
   them. The electric charges stay at the ends.
2. **Capped rest energy.** The baryon takes up to |B| m cosh(y_B) of its own
   row's energy, in this order:
   - the remnant at its end;
   - the string (`energy`, the string's energy loss);
   - the remnant at the other end.

   It never takes more than the row has, so nothing is borrowed from other
   rows. The rest energy is deposited as a fixed source, like a remnant:
   - a Gaussian at (x_b, y_b, eta_s_baryon) with momentum rapidity y_B;
   - at the baryon's deposition time `tau_baryon_*`;
   - with norm `E_baryon_norm_*` and shift `baryon_shift_*`.

   The remnants keep their rapidity, and their Pz is scaled with their
   energy. The string keeps its shape with a lower energy.

The event totals (`total_energy`, `net_Pz` from the header) and the existing
fit are unchanged. The fit gives the strings a common energy factor and
rapidity shift, and now targets the totals minus what the remnants and
baryons deposit. Its fallback, which also scales the remnants, uses the
deposited totals as well. The string tilt is still computed from the
string's full energy loss.

Source files:

- `src/hydro_source_strings.{h,cpp}`: `compute_norm_for_strings`,
  `prepare_list_for_current_tau_frame`, `get_hydro_energy_source`
  (a third loop over the baryon list) and `get_hydro_rhob_source`.
- The device mirror:
  - `src/device/device_strings.h`: new `StrRec` fields `kRBXl` ...
    `kRBRapR`, the same third loop in `stringEnergySource`, and
    `stringRhobSource`.
  - `src/device/device_hydro.cpp` (`packStrings`). Its reach box already
    covers points on the string's centre line.
- Parameter plumbing:
  - `src/data.h` and `src/read_in_parameters.cpp` (with a check that m >= 0
    and the `writeParameterFile` field).
  - `utilities/music_parameters_dict.py` lists none of the string-source
    parameters, so it was not changed.

## Validation

Revisions:

- baseline: MUSIC `cde110b` (branch `gpu`);
- change: this commit;
- strings: 3dMCGlauber `50405a1`.

Hardware and build: Apple M4, Apple clang 21, Release build with
`-Dmetal=ON`, plus a separate `-Dunittest=ON` build.

### Unit tests (`unittest_bugfix.e`)

All five executables pass:

- bugfix: 51 test cases
- reconst: 7
- cell: 3
- minmod: 2
- grid: 6

The following tests are new or extended:

- **"Asymmetric string grids conserve the integrated source totals"** now
  also runs with m = 0.938 GeV. Energy, Pz, baryon number and charge
  integrated over all sources match the header to 1e-9 for:
  - fractional remnants;
  - charge centres beyond the string ends;
  - a negative baryon fraction;
  - dynamic and fixed grids;
  - a tau cap.
- **"Baryon charges take their rest mass on their string"** (new) uses one
  string with no remnants and a baryon at eta_s = 0.5 with y_B = 0. It checks:
  - the stored position and the centroid of the deposited rhoB are at the
    string's tilted position;
  - energy and Pz are conserved;
  - the energy moments are (E − mN)/E times those with the parameter off,
    plus mN at the baryon position.
- **"Device kernels reproduce the strings source of Advance"** now also runs
  with m = 0.938 GeV, for ideal and viscous hydro:
  - backend 1 matches the host exactly;
  - the float device kernels agree to a relative L1 below 1e-5;
  - the rest mass changes the evolved state.

### Integration tests

```bash
python3 tests/integration/music_integration_tests.py --music build/src/MUSIChydro \
    vacuum_skip gpu_backend_sources rerun_source parameter_file
```

All four cases pass. In the strings viscous case:

- backend 1 has a maximum conservation difference of 0, the same as the host;
- Metal (backend 2) has a maximum conservation difference of 1.8e-5 of E_max.

### A 3dMCGlauber Au+Au event

The event is Au+Au at sqrt(s_NN) = 200 GeV, `strings_event_1.dat` of:

```bash
3dMCGlb.e 5 $GLB/input 11 Projectile=Au Target=Au roots=200 \
    FSBaryonFluctStringBreaking=1 batch_density_output=0
```

The rest are the `input` defaults (`useQuarks=1`). The event has:

- b = 8.53 fm, Npart = 122, Nstrings = 151;
- header total_energy = 12200 GeV, net_Pz = 400 GeV;
- 121 rows with baryon charge, net B = 122.

MUSIC input:

```
mode 2
Initial_profile 13
boost_invariant 0
Initial_time_tau_0 0.6
Total_evolution_time_tau 4.
Delta_Tau 0.02
Eta_grid_size 14.
Grid_size_in_eta 56
X_grid_size_in_fm 24.
Y_grid_size_in_fm 24.
Grid_size_in_x 72
Grid_size_in_y 72
dynamicGridDetermination 0
EOS_to_use 20
Viscosity_Flag_Yes_1_No_0 0
Include_Rhob_Yes_1_No_0 1
Include_QS_Yes_1_No_0 1
use_rhoQS_to_rhoB_ratios 0
string_source_sigma_x 0.5
string_source_sigma_eta 0.5
stringTransverseShiftFrac 1.0
string_source_tau_max 4.
Do_FreezeOut_Yes_1_No_0 0
```

Four runs (about 3 minutes each, two threads):

| run | binary | `string_baryon_rest_mass` | `gpu_backend` |
|---|---|---|---|
| base | `cde110b` | (absent) | 0 |
| off | this change | 0 | 0 |
| on | this change | 0.938 | 0 |
| ondev | this change | 0.938 | 1 |

Results:

- `global_conservation_laws.dat` of **off is byte-identical to base**, and
  that of **ondev is byte-identical to on**.
- Final values (tau = 4.5 fm/c), E, Pz in GeV:

  | run  | E         | Pz     | N_B       | N_Q     |
  |------|-----------|--------|-----------|---------|
  | base | 12199.958 | 400.117 | 121.99999823 | 47.99999615 |
  | on   | 12199.919 | 400.151 | 121.99999955 | 47.99999712 |

  Both match the header to 7e-6 (E) and 4e-4 (Pz), at the level of the
  baseline's outflow and time stepping.
- At tau = 4.5 fm/c, eps_max goes from 1.529 to 1.549 GeV/fm^3 and rhob_max
  from 0.332 to 0.345 fm^-3. The rest energy goes where the baryons are.

The size of the effect on the profiles is measured in the 3dMCGlauber report
(the same scheme). At mid-rapidity, dE/deta rises by 1–2%. With the
position move alone, the energy deficit at string-row baryons in Au+Au
200 GeV falls from 0.030 to 0.0008. With the capped rest mass after it, the
deficit is 0.

## Limitations

- Baryons on remnant rows (`x_l = x_r`) keep their positions. Their rest
  energy comes only from their own row. A row with too little energy gives
  only what it has, so a baryon can still carry less than m cosh(y_B).
- Electric charges stay at the string ends unless `string_charge_rest_mass`
  is on (see [string_charge_rest_mass.md](string_charge_rest_mass.md)).
- The rest energy is deposited at the baryon's own time `tau_baryon_*`, which
  can differ from when the string or remnant it came from deposits its energy.
  Energy is conserved, but locally it is moved in time.
- No observables after freeze-out were compared.
