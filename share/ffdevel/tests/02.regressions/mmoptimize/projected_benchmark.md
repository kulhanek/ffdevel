# Projected geometry regression and benchmark

From the checkout root with the usual FFDevel dependencies, gfortran, Python 3 and NumPy installed, run

```sh
make -j6
T=share/ffdevel/tests/02.regressions
A=tests/2026/13.amber-gbsa
python3 "$T/mmoptimize/constraints.py" . tests/2026
python3 "$T/genpoints/constraints.py" bin/genpoints tests/2026/20.genpoints
python3 "$T/ffoptimize/constraints.py" bin/ffoptimize "$A"
python3 "$T/ffhessian/planar.py" bin/ffhessian "$A"
gfortran -fopenmp -Isrc/lib/ffdevel "$T/siapoints/sia_geometry.f90" -Llib -lffdevel -Wl,-rpath,"$PWD/lib" -o /tmp/projsia
/tmp/projsia
python3 "$T/ffoptimize/ihess.py" . tests/2026
python3 "$T/siapoints/siapoints.py" bin/siapoints tests/2026/20.genpoints
python3 "$T/mmoptimize/projected_benchmark.py" . tests/2026
```

All commands passed in the development build on an AMD Ryzen 7 5800H
(gfortran, -O0, bounds and floating point checks, OpenMP). The benchmark
sets the OpenMP and OpenBLAS thread counts to one. Each time covers one
solver call including restoration, reports and a flush, excluding loading
and independent verification. Timings are illustrative and sensitive to
build flags, hardware and scheduling.

## Inputs and checks

All methods start from identical coordinates and targets for each case,
without solvent, with 20,000 MM evaluations available. The larger budget
lets PSD finish the acid cases. Both exact solvers use 1e-6 angstrom and
radian tolerances, a 1e-8 relative SVD cutoff, and RMS and maximum gradient
limits of 0.001 kcal/mol/angstrom. AL uses its native KKT stopping test.
The benchmark projects all final physical gradients with the same
tolerance-scaled Jacobian. Harmonic runs use the legacy L-BFGS settings.
Their target deviations can be substantial, so the resulting physical
energies describe different geometries.

* **acid** uses ch3cooh.xyz with B(1,5) = 1.55 angstrom, A(1,5,6) = 115 degrees and D(1,5,7,8) = -179 degrees.
* **duplicate** adds the reversed distance with the same target.
* **base** takes the first diphosphate points-base.pts geometry with targets 179, -180, -180 and 179 degrees.
* **singlepert** and **doublepert** add the sibling targets from the first corresponding perturbation records to that same base input.
* **double10** uses the doublepert atom lists with both sibling angles advanced 10 degrees from base.

The driver recomputes energy and every gradient component at returned
coordinates, checking agreement within 1e-10 for exact solvers, including
forced budget and restoration failures. It checks the KKT identity to
1e-8. Five further silent calls per method reuse the acid geometry and
reset coordinates. An independent ffoptimize test changes the bond target
and compares serial and two-thread fitting including SIA exclusions.
AL used 523 MM calls for that pair and PLBFGS used 85.

## Results

On the five cases solved by all methods, median MM evaluations and wall
times were 47 and 0.579 ms for harmonic, 263 and 5.929 ms for AL,
3,390 and 174.179 ms for PSD, and 55 and 4.763 ms for PLBFGS.
The reduction in MM work is larger than the elapsed time difference.
For example, PLBFGS used 191 SVDs on double10. On these five cases
PLBFGS and AL differed by at most 0.000093 kcal/mol and 0.000110
angstrom aligned RMSD, consistent with finding the same local branches.

Both projected methods stalled during initial restoration on doublepert
after 15 corrections and 103 merit backtracks. The one MM call refreshed
the original geometry. The reported failure energy belongs to that
geometry. AL converged on this case. The all-attempt medians below include
these short failures. The separate genpoints regression checks each
saved torsion and counts skipped failures. Sibling selection can vary.
In one run 46 projected points were saved with a maximum torsion error
of 9.43e-12 rad.

An additional acid trial with only the 115-degree angle led to O6 and H8
approaching coincidence and a large negative physical energy. PLBFGS
failed its line search. The standard isolated 120-degree angle and the
mixed 115-degree case converged. The test suite also checks a deliberately
high rank cutoff that forces a rank change and history reset.

## Measurements

Energy is physical kcal/mol. RMS and max are tangent gradient components
in kcal/mol/angstrom (RMS over 3N and maximum absolute value).
Dist and rad are maximum absolute bond and angular residuals, zero for
absent groups. Rank and cond refer to retained scaled singular values.
MM counts gradient calls. CV counts joint value/Jacobian evaluations.
SVD excludes workspace queries. For successful verbose AL runs these
counts follow from one CV call per MM evaluation plus validation and
final reporting, and two rank diagnostics. Legacy harmonic counts and
unavailable internal line search statistics are marked with a dash.

Rest counts accepted corrections including initial restoration. Back
counts rejected merit trials. Steps and rejects count accepted tangent
steps and rejected search trials. Skips and resets describe secant
history. RMSD uses a proper rigid alignment to AL in angstroms. The
last column compares the largest absolute multiplier difference with
the reported AL multipliers in native units, or for duplicate the
largest aligned normal force component difference in kcal/mol/angstrom.

```text
case method OK energy RMS max dist rad rank cond MM ms CV SVD rest initial back steps rejects skips resets | RMSD dLambda/force
  Five silent harmonic runs 235 MM 2.152 ms
acid harmonic 1 -112.46682624 7.38e-05 2.15e-04 2.93e-02 3.41e-02 3 1.519 47 0.579 - | -
  Five silent AL runs 1315 MM 14.293 ms
  AL KKT RMS/max 4.2657998E-04 8.4160716E-04
acid AL 1 -110.06241502 3.64e-04 8.52e-04 9.46e-07 3.15e-08 3 1.575 263 2.974 265 2 - | -
  Five silent PSD runs 30380 MM 706.865 ms
acid PSD 1 -110.06236896 4.47e-04 9.93e-04 2.66e-13 1.62e-12 3 1.574 6076 143.325 10860 10859 4783 3 0 4809 1266 0 0 | 4.86e-04 5.18e-03
  Five silent PLBFGS runs 220 MM 9.850 ms
acid PLBFGS 1 -110.06237045 2.32e-04 5.24e-04 0.00e+00 0.00e+00 3 1.575 44 2.043 112 111 67 3 0 40 3 0 0 | 8.34e-05 1.26e-03
duplicate harmonic 1 -112.09947406 3.64e-05 8.44e-05 1.83e-02 3.40e-02 3 1.484 45 0.579 - | -
  AL KKT RMS/max 3.6272180E-04 7.5926398E-04
duplicate AL 1 -110.06240095 3.39e-04 6.82e-04 5.94e-07 6.78e-08 3 1.542 207 2.426 209 2 - | -
duplicate PSD 1 -110.06236896 4.47e-04 9.93e-04 2.66e-13 1.62e-12 3 1.542 6076 174.179 10860 10859 4783 3 0 4809 1266 0 0 | 4.60e-04 1.75e-02
duplicate PLBFGS 1 -110.06237045 2.32e-04 5.24e-04 0.00e+00 0.00e+00 3 1.542 44 2.410 112 111 67 3 0 40 3 0 0 | 1.10e-04 4.54e-03
base harmonic 1 -76.74705355 2.34e-04 6.17e-04 0.00e+00 1.42e-03 4 2.505 5 0.265 - | -
  AL KKT RMS/max 2.6231790E-04 6.9375431E-04
base AL 1 -76.74311670 2.47e-04 6.94e-04 0.00e+00 8.27e-07 4 2.506 184 5.929 186 2 - | -
base PSD 1 -76.74311554 3.78e-04 9.95e-04 0.00e+00 4.91e-12 4 2.505 508 26.769 770 769 261 2 0 398 109 0 0 | 8.12e-05 2.13e-03
base PLBFGS 1 -76.74311593 1.80e-04 4.26e-04 0.00e+00 6.40e-12 4 2.506 55 4.763 104 103 48 2 0 43 11 0 0 | 2.80e-05 7.22e-04
singlepert harmonic 1 -58.35914601 3.60e-04 9.02e-04 0.00e+00 7.76e-02 5 3.464 107 3.509 - | -
  AL KKT RMS/max 3.8156385E-04 8.4528135E-04
singlepert AL 1 -45.04490846 2.71e-04 7.86e-04 0.00e+00 5.33e-07 5 3.383 480 16.549 482 2 - | -
singlepert PSD 1 -45.04481527 3.05e-04 9.97e-04 0.00e+00 3.38e-12 5 3.383 3390 240.524 5992 5991 2601 7 0 2683 706 0 0 | 1.19e-04 3.27e-03
singlepert PLBFGS 1 -45.04481575 3.15e-04 8.01e-04 0.00e+00 2.13e-12 5 3.383 94 13.316 216 215 121 7 0 84 9 0 0 | 2.61e-05 2.85e-03
double10 harmonic 1 -74.06749317 2.17e-04 5.88e-04 0.00e+00 2.41e-02 6 6.166 108 3.479 - | -
  AL KKT RMS/max 2.1323887E-04 6.0842268E-04
double10 AL 1 -72.22344584 1.83e-04 4.32e-04 0.00e+00 6.92e-07 6 6.258 438 15.299 440 2 - | -
double10 PSD 1 -72.22340900 4.09e-04 9.97e-04 0.00e+00 7.97e-12 6 6.258 2901 260.676 5324 5323 2422 4 0 2295 605 0 0 | 1.79e-04 3.74e-03
double10 PLBFGS 1 -72.22340977 6.54e-05 1.45e-04 0.00e+00 5.64e-12 6 6.258 90 14.550 192 191 101 4 0 80 9 0 0 | 2.42e-05 1.66e-03
doublepert harmonic 1 -42.85433210 2.45e-04 7.68e-04 0.00e+00 6.42e-02 6 7.189 117 3.800 - | -
  AL KKT RMS/max 2.3333064E-04 6.2385498E-04
doublepert AL 1 -30.47119661 1.87e-04 4.49e-04 0.00e+00 3.59e-07 6 7.455 404 15.125 406 2 - | -
doublepert PSD 0 -76.74705183 4.57e-04 1.33e-03 0.00e+00 6.54e-01 6 5.757 1 1.268 120 16 15 15 103 0 0 0 0 | -
doublepert PLBFGS 0 -76.74705183 4.57e-04 1.33e-03 0.00e+00 6.54e-01 6 5.757 1 1.210 120 16 15 15 103 0 0 0 0 | -
harmonic 6.0 median/worst MM 77.0 117.0 ms 2.029 3.8
AL 6.0 median/worst MM 333.5 480.0 ms 10.527 16.549
PSD 5.0 median/worst MM 3145.5 6076.0 ms 158.752 260.676
PLBFGS 5.0 median/worst MM 49.5 94.0 ms 3.586 14.55
```
