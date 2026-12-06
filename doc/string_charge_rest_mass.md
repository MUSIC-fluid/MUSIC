# Electric charge rest mass for the strings source

## Question

With 3dMCGlauber's `useQuarks=1`, electric charge is deposited at its string
end (`x_pl`, `y_pl` or `x_pr`, `y_pr`), while the string deposits its energy at
the string's transverse position at that eta_s. Charge can then land in
cells with too little energy: the lightest charged hadron is the pion, so a
cell needs an invariant mass density of at least m_pi |n_Q|. 3dMCGlauber
commit `4331ffa` ("Give electric charges a rest mass in the energy
profiles", see its `doc/2026-12-06-electric-charge-rest-mass.md`) measures
this and fixes it in its own energy profiles. In Au+Au it is at most 0.2% of
|Q|. In p+p with `FSElectricQFluctStringBreaking=1` it is 17% of the charge
on strings, and moving the charge onto its string removes all of that. This
change applies the same scheme to the MUSIC strings source
(`Initial_profile 13` and `131`). It extends `string_baryon_rest_mass`
([string_baryon_rest_mass.md](string_baryon_rest_mass.md)) to the two charge
columns.

## Scheme

`string_charge_rest_mass` (GeV, default 0 = off) sets m_Q, the rest mass per
unit electric charge. m_pi = 0.1396 GeV is the physical minimum; 3dMCGlauber
recommends it. It does nothing with `use_rhoQS_to_rhoB_ratios 1`, because
then the charge source follows the baryon source. When m_Q > 0, each
electric charge of a string row (left and right) does the following:

1. **On the string.** The charge is placed at
   `getStringTransverseCoord(x_pl, x_pr, fraction(eta_s_Qe), string_tilt)`,
   and the same for y, as the baryons are. The positions are the new
   `QCD_string` fields `x_ql`, `y_ql`, `x_qr`, `y_qr`. They are set at
   read-in to the ends, so nothing changes when m_Q = 0. The rhoQ source uses
   them.
2. **Rapidity.** String files give only `eta_s_Qe`. 3dMCGlauber maps a
   charge's rapidity to eta_s linearly between the string ends
   (`QCDString::set_final_electric_charge_space_time_rapidities`). The new
   fields `y_l_Qe`, `y_r_Qe` invert that map with the row's (eta_s_left, y_l)
   and (eta_s_right, y_r), clamped to [y_l, y_r]. A charge at an end gets
   that end's y. 3dMCGlauber's `MakeDensity::electric_charge_rapidity` does
   the same.
3. **Capped rest energy, after the baryons.** The baryons of the row take
   their rest energy first (unchanged). Then each charge takes up to
   |Q| m_Q cosh(y_Q) of what is left of the row, in this order:
   - the remnant at its end;
   - the string;
   - the remnant at the other end.

   The rest energy is a fixed source like the baryon's:
   - a Gaussian at (x_q, y_q, eta_s_Qe) with momentum rapidity y_Q;
   - at the charge's deposition time `tau_Qe_*`;
   - with norm `E_charge_norm_*` and shift `charge_shift_*`.

The event totals and the fit are unchanged. The fit's targets are the totals
minus the fixed sources, and the charge sources are added to those.

Source files:

- `src/hydro_source_strings.{h,cpp}`:
  - the new fields and their read-in;
  - `compute_norm_for_strings`: one `placeAndTake` for baryons and charges.
    The baryon steps are the same operations in the same order as before;
  - `prepare_list_for_current_tau_frame`: the charge list also holds strings
    with an active `E_charge_norm_*`;
  - `get_hydro_energy_source`: a fourth loop, over the charge list;
  - `get_hydro_rhoQ_source`: uses `x_ql` ... `y_qr`.
- The device mirror:
  - `src/device/device_strings.h`: `StrRec` fields `kRQXl` ... `kRQRapR`, the
    same loop in `stringEnergySource`, and the positions in
    `stringRhoQSource`;
  - `src/device/device_hydro.cpp` (`packStrings`). Its reach box already
    covers points on the string's centre line.
- Parameters: `src/data.h`, and `src/read_in_parameters.cpp` with a check that
  m_Q >= 0 and the `writeParameterFile` field.
  `utilities/music_parameters_dict.py` lists no string-source parameters, so
  it was not changed.

## Validation

Revisions:

- baseline: MUSIC `8e7bfa0` (branch `gpu`);
- change: this commit;
- strings: 3dMCGlauber `4331ffa`.

Hardware and build: Apple M4, Apple clang 21, Release build with
`-Dmetal=ON` for the runs, plus a separate `-Dunittest=ON` build.

### Unit tests

All five executables pass:

- bugfix: 52 test cases
- reconst: 7
- cell: 3
- minmod: 2
- grid: 6

The following tests are new or extended in `unittest_bugfix.e`:

- **"Asymmetric string grids conserve the integrated source totals"** now
  also runs with both rest masses (0.938 and 0.5 GeV). Energy, Pz, baryon
  number and charge integrated over all sources still match the header to
  1e-9. One charge is beyond its string's end, so its rapidity is clamped to
  y_r.
- **"Electric charges take their rest mass on their string"** (new). It uses
  one symmetric string with no remnants and a charge Q = 1 at eta_s = 0
  (y_Q = 0), with the rhoQ source included. It checks:
  - the charge's position and the centroid of the deposited rhoQ are on the
    string;
  - E, Pz and Q are conserved;
  - the energy moments are (E − m_Q)/E times those with the parameter off,
    plus m_Q at the charge;
  - for a charge at eta_s = 1, y_Q = 0.75 from the inverse map, and its
    tilted position.
- **"Device kernels reproduce the strings source of Advance"** now also runs
  with m_Q = m_pi, ideal and viscous. Two changes to the test:
  - The fixture's first string gets a charge 0.4 at eta_s = −0.95 (deposited
    at tau = 0.84 fm/c, inside the steps the test runs). At −0.75 it would
    be deposited before them.
  - The strings are tilted (`stringTransverseShiftFrac` 0.7), so that points
    on a string differ from each other.

  Backend 1 matches the host exactly. Mutating the device charge loop's
  position (to the baryon's) or its rapidity fails the test. The mutation of
  the device rhoQ position is not caught here, because the test has no QS. The
  event below covers it.

  The float kernels' relative L1 against the host is 6e-7 without the charge
  source and 2e-5 with it. The 2e-5 sits in a few cells of the first eta_s
  slice, next to the charge. It is not the precision of the source:
  evaluating only the charge loop's time test, or only its arithmetic, in
  double brings it back to 6e-7. Also, with m_Q = 0.5 and the charge at
  −0.75 (not deposited in the window at all), it was 3.4e-5. The float
  evolution in those cells flips with the last bits of its input. The float
  tolerance of that run is 1e-4 (1e-5 for the others).

### Integration tests

```bash
python3 tests/integration/music_integration_tests.py --music build/src/MUSIChydro \
    vacuum_skip gpu_backend_sources rerun_source parameter_file
```

All four cases pass (parameter off). In the strings viscous case:

- backend 1 has a maximum conservation difference of 0;
- Metal has 1.8e-5 of E_max.

### A 3dMCGlauber Au+Au event

The event is Au+Au at sqrt(s_NN) = 200 GeV, event 6 of:

```bash
3dMCGlb.e 100 $GLB/input 11 Projectile=Au Target=Au roots=200 \
    batch_density_output=0 FSElectricQFluctStringBreaking=1
```

(at 3dMCGlauber `50405a1`; `4331ffa` changes only its energy profiles, not
the string files). The rest are the `input` defaults. The event has:

- b = 8.13 fm, Npart = 133, Nstrings = 169;
- header total_energy = 13300 GeV, net_Pz = −100 GeV;
- 302 rows, of which 11 string rows and 42 remnant rows carry charge;
- net Q = 53.

MUSIC input: as in [string_baryon_rest_mass.md](string_baryon_rest_mass.md)
(ideal, EoS 20, rhoB and QS on, `use_rhoQS_to_rhoB_ratios 0`,
`stringTransverseShiftFrac 1.0`, 72 x 72 x 56 cells, tau 0.6 to 4 fm/c),
with `Initial_Distribution_input_filename` set to the event. Six runs, two
threads each, about 3.5 minutes each:

| run | binary | `string_baryon_rest_mass` | `string_charge_rest_mass` | `gpu_backend` |
|---|---|---|---|---|
| base0 | `8e7bfa0` | (absent) | (absent) | 0 |
| off0 | this change | (absent) | (absent) | 0 |
| baseB | `8e7bfa0` | 0.938 | (absent) | 0 |
| offB | this change | 0.938 | (absent) | 0 |
| on | this change | 0.938 | 0.1396 | 0 |
| ondev | this change | 0.938 | 0.1396 | 1 |

Results:

- `global_conservation_laws.dat`:
  - off0 is byte-identical to base0;
  - offB is byte-identical to baseB;
  - ondev is byte-identical to on. With QS on, this covers the device rhoQ
    position.
- Final values (tau = 4.48 fm/c), E, Pz in GeV:

  | run   | E         | Pz      | N_B          | N_Q         |
  |-------|-----------|---------|--------------|-------------|
  | base0 | 13299.814 | −99.757 | 132.99999816 | 52.99999851 |
  | baseB | 13299.761 | −99.708 | 132.99999964 | 52.99999933 |
  | on    | 13299.759 | −99.707 | 132.99999832 | 52.99999922 |

  All match the header to 2e-5 (E) and 3e-3 (Pz), the baseline's level of
  outflow and time stepping.
- At the last output, eps_max goes from 1.4125 to 1.4091 GeV/fm^3 and
  rhoq_max from 0.2570 to 0.2567 fm^-3 (baseB to on). With m_pi the moved
  energy is small. The 3dMCGlauber report measures the effect on the profiles:
  at most 0.25% in mid-rapidity dE/deta.

## Limitations

- Charges on remnant rows (`x_l = x_r`) keep their positions. A remnant
  lighter than m_Q |Q| gives only what it has, so such a charge can still carry
  less than m_Q cosh(y_Q).
- The rest energy is deposited at the charge's own time `tau_Qe_*`. This can
  differ from when the string or remnant it came from deposits its energy.
  Energy is conserved, but locally it is moved in time.
- With `ISBaryonInStringJunction=0` in 3dMCGlauber, a quark carries both
  baryon number and charge at one point. Their rest masses then add.
- No observables after freeze-out were compared.
