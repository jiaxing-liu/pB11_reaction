# Common 0.6 nG library baseline — 2026-10-31

This checkpoint runs the independent coupled thermal/fast-particle operator at
three public-control settings and four fuel choices.  It is a library-side
baseline for the M5/M6 campaign; it is not a BALDUR discharge or a full-window
device acceptance result.

The settings use the documented Greenwald convention with `a = 0.40 m`:

```text
nG = Ip(MA)/(pi*a(m)^2) * 1e20 m^-3
ne = 0.6*nG
```

`Ip` is 0.50, 0.75 and 1.00 MA.  The fuel mixtures are charge balanced at the
target electron density; a fully stripped carbon bath is 0.001 `ne`.  The
common initial electron temperature is 5 keV, the ion temperature is 20 keV
for DD, D-He3 and DT, and 100 keV for p-B11.  The operator uses its existing
closed local model, handoff enabled, angular order 8, Coulomb logarithm 15,
four first-order steps over 1 ms, and 200 energy cells.  No external source,
escape or host geometry is supplied.

Reproduce the twelve rows after configuring the library with the documented
dependency prefix:

```text
cmake -S . -B /tmp/pb11-common-0p6ng-build -DBUILD_TESTING=ON \
  -DPB11_BUILD_FORTRAN=OFF -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH=/path/to/Boost-prefix
cmake --build /tmp/pb11-common-0p6ng-build --target study_common_0p6ng -j4
/tmp/pb11-common-0p6ng-build/study_common_0p6ng 4 200 0.001
```

The accepted output is `common-0p6ng-scan-s4-n200-20261031.csv`; its receipt
records source and executable hashes, all twelve fuel/setting keys, the density
ratio check and the energy residual.  `common-0p6ng-single-step-n800-20261031.csv`
is a one-step, 800-cell reference.  A second accepted scan,
`common-0p6ng/scan-s16-n200.csv`, uses the same twelve cases with 16 steps.
The paired comparison is recorded in
`common-0p6ng/time-step-convergence.json`.  The separate attempted 16-step,
800-cell scan was stopped after direct pB source integration showed hour-scale
cost; its empty output and coordinator interruption remain preserved in the
paired migration evidence rather than treated as a result.

An independent energy-grid comparison is also accepted at four steps:
`common-0p6ng/scan-s4-n400.csv` versus the 200-cell baseline, with its checks in
`common-0p6ng/energy-grid-convergence.json`.

Both accepted 200-cell scans have exact printed `ne/(0.6 nG)` ratios and
energy residuals below `2.11e-16`.  Between four and sixteen accepted steps,
the largest relative changes are `8.43e-6` in final electron temperature,
`3.35e-6` in reaction events and deposited energy, and `1.40e-3` in final fast
particle energy; all remain below the 2% refinement target.  This is a local
operator time-step result.  The 200-to-400-cell comparison changes final fast
particle energy by at most `2.13e-4` and all thermal/reaction metrics by less
than `7.10e-7`.  These are local operator time-step and energy-grid results.
Spatial transport, geometry loss, full declared
device windows, restart/suffix behavior and BALDUR acceptance remain open gates.

`common-0p6ng/scan-events.png` is a log-scale event-count view generated
directly from the accepted CSV by `tools/plot_common_0p6ng.gp`.  The figure is a
summary of this local library baseline, not a device-performance comparison.
