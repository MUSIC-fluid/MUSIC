#!/usr/bin/env python3

import numpy as np


# Column sums for the bundled CI configuration at revision e1542f8,
# using the IPGlasma event and hotQCD table fetched by RunAutoTest.sh.
target_sums = {
    "eccentricities_evo": [
        64.8, 3.722409746, 1.2120667036, 7.0194025494, 8.3067164236,
        2.0335917911, 11.589587073, 1.4446888006, 4.5391931719,
        2.0349920533, 4.6554529667, 23.760717875, 2.5402724894,
        25.303203619, 14.41516991,
    ],
    "inverse_Reynolds_number": [64.8, 24.272490425, 2.9238256434,
                               86.00236428, 23.591850806],
    "momentum_anisotropy": [
        64.8, 2.359659758, 0.51072556818, 0.424266331349, 0.118299920825,
        0.391517548076, 0.118192164488, 8.8868456419, 3.9010497624,
        8.1036695567, 3.8462676093, 8.14762754, 3.8796610186,
        1.558294233, 1.19685667953, 1.4162378548, 1.21075022131,
        1.42441000159, 1.29411028651,
    ],
    "meanpT_estimators": [64.8, 206216.04645, 50991.755502,
                          4187.2623167, 801.80246767],
}

failed = False
for name, target in target_sums.items():
    filename = f"{name}_eta_-0.5_0.5.dat"
    data = np.loadtxt(filename)
    if data.shape != (81, len(target)) or not np.isfinite(data).all():
        raise SystemExit(f"{filename} has an unexpected shape or nonfinite values")

    sums = np.sum(np.abs(data), axis=0)
    for column, (expected, actual) in enumerate(zip(target, sums), start=1):
        diff = abs(actual - expected) / expected
        if diff > 1e-8:
            print(f"{filename}, column {column}: expected {expected:.12g}, "
                  f"got {actual:.12g} (relative difference {diff:.6e})")
            failed = True

raise SystemExit(int(failed))
