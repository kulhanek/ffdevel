# SIAReg implementation and verification

The user guide and control examples are in `man/ffoptimize.1`. Run the
analytical and diphosphate checks from a built checkout with the local
2026 fixtures.

```sh
python3 share/ffdevel/tests/02.regressions/ffoptimize/siareg.py . tests/2026/21.siapoints
python3 share/ffdevel/tests/02.regressions/ffoptimize/constraints.py bin/ffoptimize tests/2026/13.amber-gbsa
```

## Implementation

- `errors_control` and `errors_dat` register the optional linear penalty.
  The shared collector in `errors` supplies the exact normalized physical
  SIA factors, including the combined information coefficients w/s² for
  we2is2 and w/(2sR) for weis. It skips zero-RMS linear blocks.
  `sia_core` and `sia_dat` retain the set, geometry and component indices.
- `params/siareg.f90` scales columns by explicit realm scales, removes
  nuisance directions with a thin left SVD and calls the existing full
  right SVD. The complete numerical null space determines which independent
  sensitivities are zero. Ordinary numerical derivatives and trial scores
  read the same frozen prior. Physical SIA excludes the prior.
- `ffopt` collects the stage baseline at the initial physical evaluation
  and includes the prior before logging the total. Steepest descent,
  L-BFGS and NLopt each have one solver invocation. Shark uses one
  comparison batch across CMA-ES trials. The only installation boundary
  is stage entry. Summary candidates remain diagnostic through the common
  final solution, including mean selection. A subsequent stage starts
  with a fresh evaluation and solver state. FFEVAL uses its single point.
- Active root IDs are the available SIA columns. Selecting inactive roots
  with onlyffopt off is rejected. Scale keys such as scale_angle_a0 are
  local to each [siareg] section. A new configuration resets references.

## Verification

A clean CMake build succeeded. The analytical and integration checks in
`siareg.py` passed, as did energy, maxene, sets, constraints, constraints_openmp,
ihess and siapoints. The existing `nlopt.py` assertion on line 60 expects
zero for the default Nelder–Mead xtol_rel. Both the unmodified checkout
and the updated build report 1e-8. Solver defaults and that test are unchanged.

The table shows one deterministic run using 24 diphosphate observations,
eight amplitudes, centered energy, BOBYQA with 120 evaluations allowed,
and weight/scale_fac = 2/4 for each prior. The initial physical RMS was
1.6274 kcal/mol. These values illustrate the effect of this choice of
weight. They are not reference files or calibrated recommendations.

| Method | Final energy RMS (kcal/mol) | Weighted prior | Total |
|---|---:|---:|---:|
| None | 0.40426 | 0 | 0.16343 |
| L1 | 0.40641 | 0.09715 | 0.26232 |
| L2 | 0.41087 | 0.08596 | 0.25478 |
| ism-l1 | 1.32630 | 0 | 1.75900 |
| ism-l2 | 1.14210 | 0.20698 | 1.51130 |
| svd-l2 | 1.27680 | 0.06306 | 1.69320 |
| spectral-floor | 0.40443 | 0.01456 | 0.17812 |

All seven fits reduced their own objectives. The adaptive methods incurred
large physical errors at this weight. Compare physical residuals separately
and tune weights against held-out data before using them in production.
