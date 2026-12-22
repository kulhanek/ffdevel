# FFDevel: exact geometric constraints using the augmented Lagrangian method

## 1. Task and scope

Implement stage A of exact constrained Cartesian geometry optimisation in FFDevel using an augmented Lagrangian (AL) outer iteration and the existing L-BFGS inner minimiser. Work against the current checkout; this specification was prepared from commit `7a08433`. Follow the repository's `AGENTS.md`, Fortran formatting conventions, build system and regression-test layout.

The target applications are `mmoptimize`, `genpoints` (including sibling-torsion perturbations) and the repeated MM geometry optimisations during FF parametrisation. Support bond, angle and dihedral constraints already represented by the PTS `RST` block.

Requirements:

- Preserve the existing harmonic-restraint mode and make it the default.
- In the new mode, converge to a constrained stationary point of the **physical MM energy**, subject to numerical CV tolerances.
- Reuse the current Cartesian L-BFGS implementation. Do not implement a new projected optimiser, SQP/Newton solver, redundant-internal-coordinate optimiser or SHAKE integrator in this change.
- No changes to the PTS file format or the meaning of the target CV values.
- Keep restraint/AL contributions separate from all physical energy, gradient and Hessian fields.
- Keep all per-run optimiser state local and thread-safe (FF parametrisation optimises multiple geometries in parallel).
- Do not silently use the harmonic-restraint geometry sensitivity model for exact constrained geometries. See Section 9.

Do not attempt to implement later stages of constraint-aware Hessian/SIA or projected L-BFGS in this task.

## 2. Relevant existing code

Paths relative to `src/lib/ffdevel/` unless noted:

| File | Existing functionality / required action |
|---|---|
| `optimizers/geoopt.f90` | `ffdev_geoopt_run`, `opt_lbfgs`, `opt_steepest_descent`, defaults, convergence, reporting and statistics. Add an AL driver and reusable inner L-BFGS path. |
| `optimizers/geoopt_dat.f90` | Optimisation method constants, controls and statistics. Add AL control variables. |
| `optimizers/geoopt_control.f90` | Parse and print configuration, including when a section is absent. |
| `forcefield/restraints.f90` | `ffdev_restraints_cv_value`, `ffdev_restraints_get_values`, torsion residual wrapping and current harmonic restraint derivatives. Reuse coordinate evaluation, not the harmonic penalty routine in AL mode. |
| `forcefield/jacobian.f90` | `ffdev_jacobian_cv_column`, `ffdev_jacobian_cv_basis`, `ffdev_jacobian_inverse`. Reuse analytical CV derivatives and thin SVD infrastructure. |
| `forcefield/geometry_dat.f90` | `GEOMETRY`, `RESTRAINT`, `DIS_FC`, `ANG_FC`. Retain both existing constants unchanged. Add minimal metadata only if needed. |
| `forcefield/geometry.f90` | Geometry initialisation/copy/destruction and PTS output. Audit any new metadata lifecycle. |
| `forcefield/gradient.f90` | `ffdev_gradient_all` calculates physical MM gradient and clears restraint state. |
| `parameters/targetset.f90` | FF optimisation calls `ffdev_geoopt_run` in parallel. |
| `parameters/errors/sia_core.f90` | `ffdev_sia_geometry_response` currently differentiates the harmonic-restraint stationary point. Guard unsupported exact-constraint response. |
| `parameters/errors/geometry/sia.f90` | Geometry-response cache and failure reporting. |
| `src/bin/mmoptimize/mmoptimize.f90` | Standalone optimiser; verify failure reporting/output behaviour. |
| `src/bin/genpoints/genpoints.f90` | Base and perturbed points use the common optimiser and discard failed optimisations; preserve this behaviour. |

Inspect the actual L-BFGS reverse-communication implementation and its error/termination contract before modifying its driver. Keep any necessary changes local. Register new source files in CMake if needed.

## 3. Mathematical specification

Let $\mathbf{x}\in\mathbb{R}^{3N}$ be the Cartesian coordinates, $E(\mathbf{x})$ the physical MM energy and $q_\alpha^0$ the target value of CV $\alpha$.

The optimisation problem is

$$
\min_{\mathbf{x}} E(\mathbf{x}),\qquad c_\alpha(\mathbf{x})=0,\quad \alpha=1,\ldots,m.
\tag{1}
$$

For distances and angles use

$$
c_\alpha=q_\alpha(\mathbf{x})-q_\alpha^0.
\tag{2}
$$

For dihedrals use the shortest signed periodic difference in radians, consistent with the existing FFDevel convention:

$$
c_\alpha=\operatorname{wrap}_{[-\pi,\pi)}(q_\alpha(\mathbf{x})-q_\alpha^0).
\tag{3}
$$

The choice of endpoint at exactly $\pi$ must be deterministic and consistent with the existing wrapper; the derivative is undefined at the antipodal branch cut. Internally use Å for distances and radians for angles/dihedrals. Convert only for presentation.

Use the native FFDevel Jacobian orientation (one CV derivative per column):

$$
J_{i\alpha}=\frac{\partial q_\alpha}{\partial x_i},\qquad
\mathbf{J}\in\mathbb{R}^{3N\times m}.
\tag{4}
$$

The augmented Lagrangian is

$$
\boxed{\mathcal{L}(\mathbf{x};\boldsymbol{\lambda},\boldsymbol{\mu})
=E(\mathbf{x})+\sum_\alpha\left(\lambda_\alpha c_\alpha+
\tfrac12\mu_\alpha c_\alpha^2\right).}
\tag{5}
$$

Its exact Cartesian gradient, holding multipliers, penalty coefficients and targets fixed during each inner solve, is

$$
\boxed{\mathbf{g}_{\mathrm{AL}}=\mathbf{g}_{\mathrm{MM}}+
\mathbf{J}(\boldsymbol{\lambda}+\boldsymbol{\mu}\odot\mathbf{c}).}
\tag{6}
$$

The outer multiplier update is

$$
\boxed{\lambda_\alpha^{k+1}=\lambda_\alpha^k+\mu_\alpha^k c_\alpha(\mathbf{x}^{k+1}).}
\tag{7}
$$

Use a positive penalty coefficient per CV (initially one configurable coefficient for bonds and another for angles/dihedrals). Angles and distances have different units, so never compare their raw residuals when selecting penalty updates.

| CV | Units of residual | Units of multiplier | Units of penalty coefficient |
|---|---|---|---|
| bond | Å | kcal/mol/Å | kcal/mol/Å² |
| angle or dihedral | rad | kcal/mol/rad | kcal/mol/rad² |

The Lagrangian stationarity residual, after the update in Eq. (7), is

$$
\mathbf{r}_{\mathrm{KKT}}=\mathbf{g}_{\mathrm{MM}}+\mathbf{J}\boldsymbol{\lambda}^{k+1}.
\tag{8}
$$

At the same geometry Eq. (8) equals Eq. (6) evaluated using the old multiplier. Do **not** add the quadratic term again when checking the updated-multiplier stationarity residual.

For diagnostics one may also calculate the projected physical gradient using the orthonormal constrained-direction basis $\mathbf{U}$ already available from the Jacobian code:

$$
\mathbf{g}_{\perp}=\mathbf{g}_{\mathrm{MM}}-\mathbf{U}(\mathbf{U}^{\mathrm T}\mathbf{g}_{\mathrm{MM}}).
\tag{9}
$$

Neither the raw MM gradient nor the restraint energy must approach zero as a stopping condition. The raw MM gradient is generally nonzero at a constrained minimum.

## 4. Configuration and defaults

Extend the common `[minimize]` section rather than introducing a separate parser or command-specific switch. Suggested user interface (names are proposed, not existing):

```ini
[minimize]
method              l-bfgs
rstmode             constraints
steps               5000
maxrmsg             0.001
maxg                0.001
drvsteps            0

al_maxiter          30
al_disttol          1.0e-6
al_angtol           1.0e-6
al_mu_dist          100.0
al_mu_ang           100.0
al_mu_factor        5.0
al_mu_max_dist      1.0e6
al_mu_max_ang       1.0e6
al_contract         0.25
al_rcond            1.0e-8
```

- `rstmode = restraints` (default): unchanged existing functionality.
- `rstmode = constraints`: use AL when the geometry contains RST entries.
- No RST entries: use the existing ordinary optimiser without an AL outer loop, even if `rstmode=constraints`.
- Support `method=l-bfgs` for AL in stage A; reject unsupported combinations clearly when there are constraints. Existing steepest descent remains available in restraint/unconstrained mode.
- `steps` is the **total inner gradient-evaluation/iteration budget across all AL outer iterations**, not a fresh allowance for each outer iteration. Count actual MM gradient evaluations, including line-search trial evaluations; document any initial/final diagnostic evaluation in the accounting.
- `al_maxiter` bounds the number of outer solves.
- `al_disttol` in Å and `al_angtol` in radians; print the equivalent angular tolerance in degrees.
- Validate finite, positive tolerances and penalty coefficients; maxima at least their initial values; growth factor greater than one; contraction target strictly between zero and one; SVD relative cutoff strictly between zero and one.
- The suggested initial and maximum penalty coefficients are configurable engineering defaults, not established FF-specific optimal values.
- In AL mode, disable energy-change-only convergence (`minenergychange` must not bypass either feasibility or stationarity; report that it is ignored if enabled).
- For stage A, reject `drvsteps > 0` with actual constraints, with a diagnostic recommending `drvsteps=0`. The current driving routine changes targets at every inner evaluation, which is incompatible with a fixed AL inner objective. Do not change the existing driving behaviour in restraint mode. Target continuation between complete inner solves is a separate extension.
- Print the active mode and AL options in the same style as existing configuration. Do not print AL options unnecessarily in legacy mode.

## 5. Implementation architecture

### 5.1. CV evaluator

Implement a reusable routine (e.g. `ffdev_constraints_eval`) that accepts a geometry and returns, for every RST entry:

1. Actual CV value.
2. Residual $c_\alpha$.
3. Analytical Jacobian column using `ffdev_jacobian_cv_column`.
4. Status identifying invalid CVs/geometry.

Use existing `ffdev_restraints_cv_value`, `ffdev_geometry_get_dihedral_deviation` and Jacobian routines. Verify the sign and units using finite differences, especially for dihedrals in both directions across ±180°. Make sure `geo%rst(i)%value` contains the actual CV value for reporting, not a harmonic/AL energy contribution.

Check atom index validity, supported types, repeated/coincident atoms where undefined, zero bond length, nearly linear angles or ill-defined dihedral plane normals, nonfinite values and target range. Detect singular angles for which the analytic derivative is unreliable (including any clipping in the existing Jacobian routine); do not silently accept a zero/incorrect derivative. Return a meaningful per-geometry failure rather than terminating a whole parallel batch for an invalid trial geometry.

At exact or near antipodal dihedral residuals, the wrapped objective is nonsmooth. Do not pass an invalid derivative to L-BFGS: support a deterministic small, bounded initial displacement away from the cut using a valid torsion derivative if necessary, with finite/energy-safe checks, or fail explicitly with a diagnostic. When an inner line search crosses a residual branch cut or encounters an undefined CV, use a supported rejection/backtracking mechanism or terminate/restart safely from a valid iterate; never supply fabricated objective/gradient pairs or claim convergence. Normal wrap across the coordinate representation boundary ±180° near the target is **not** an antipodal residual and must work.

### 5.2. AL objective evaluator

Introduce a helper, e.g. `ffdev_geoopt_eval_al`:

```fortran
! Pseudocode: adapt argument declarations and array shapes to FFDevel.
call ffdev_gradient_all(top,geo)
call ffdev_constraints_eval(geo,c,jac,info)
! Return on invalid or nonfinite evaluation.
al_ene = sum(lambda*c + 0.5d0*mu*c*c)
al_grd = matmul(jac,lambda + mu*c)
totene = geo%total_ene + al_ene
totgrd = geo%grd + reshape(al_grd,shape(geo%grd))
```

- Keep `al_ene`, `al_grd`, `totene`, `totgrd` local. Never assign the augmented objective to `geo%total_ene` or the augmented gradient to `geo%grd`.
- Do not overload `geo%rst_energy` or `geo%rst_grd` as AL storage; ensure they remain zero/cleared in AL mode. The AL contribution can be negative and is not a physical restraint energy.
- Do not call `ffdev_restraints_get_penalty` from the AL evaluator.
- Do not build a dense Cartesian projector or Hessian per evaluation. Compute the CV gradient contribution as a matrix-vector product or accumulate sparse CV contributions. Allocate workspace once per run or inner driver, not repeatedly for every CV.

### 5.3. Inner L-BFGS minimisation

Refactor only the necessary portions of `opt_lbfgs` to allow a fixed-objective inner solve and structured status return. Alternatively, introduce a small dedicated inner driver using the existing LBFGS module if this better protects the legacy path; do not duplicate large unrelated reporting code.

- Use the existing L-BFGS configuration (number of corrections, etc.).
- Fix targets, multipliers and penalty coefficients during the entire inner solve, including every line-search evaluation.
- Start every outer iteration with fresh `LBFGSCTX`, `iflag=0`, and reset history/work arrays as required by the actual LBFGS implementation.
- Evaluate the same objective and its true gradient at every trial point. Never feed projected MM gradients into ordinary L-BFGS.
- Require the inner augmented gradient to satisfy both existing gradient tolerances before declaring a successful inner solve. Use a stricter internal tolerance if needed for reliable outer convergence, but do not require unrealistically tiny numerical thresholds.
- Differentiate an inner convergence, a driver error, exhausted budget and invalid trial. Inspect the existing reverse-communication `iflag` semantics: the original code treats `iflag<=0` as failure in final bookkeeping, even though zero can represent normal completion. Do not inherit this ambiguity in the AL driver; recheck gradient criteria for all nominal success exits.
- An energy stagnation or L-BFGS internal convergence indication alone is insufficient.
- Track accepted/valid coordinates; on failure leave a valid consistent geometry for diagnostics. Do not proceed to multiplier updates from unconverged or invalid inner solutions.

### 5.4. Outer iteration

Define the dimensionless scaled residual measure

$$
\eta_k=\max_\alpha\frac{|c_\alpha(\mathbf{x}^{k})|}{\varepsilon_\alpha},
\tag{10}
$$

where $\varepsilon_\alpha$ is the distance or angular tolerance.

A practical outer algorithm:

```text
validate controls, constraints and initial geometry
initialise lambda = 0 for every CV
initialise mu according to CV type
compute eta_initial at the starting geometry
remaining = NOptSteps
success = false

for k = 1 ... ALMaxIter:
    restart L-BFGS
    minimise L(x; lambda, mu) within remaining budget
    if inner solve failed:
        exit with explicit failure status

    evaluate residuals, physical gradient and Jacobian
    lambda_new = lambda + mu * c
    compute KKT residual using lambda_new
    eta = max(abs(c)/tol)

    if eta <= 1 AND KKT RMS <= MaxRMSG AND KKT max <= MaxG:
        lambda = lambda_new
        success = true
        exit

    lambda = lambda_new

    if eta > 1 AND eta > ALContract * eta_previous:
        increase mu for unsatisfied CV types by ALMuFactor,
            capped at their configured maxima

    eta_previous = eta
    if remaining budget exhausted:
        exit with failure

return final geometry, physical MM energy, residuals, multipliers, status
```

Use a clear policy for penalty growth: group distances and angular CVs separately and compare the maximum scaled violation within each group against its previous value. Increase a group's penalties only if its violation is above tolerance and failed the requested contraction; no increase is needed when all its constraints are satisfied. With penalty at cap, continuing multiplier updates may still converge; terminate if stagnation persists or budget/outer limit is exhausted. Never reset multipliers on a penalty increase.

Recompute residuals and stationarity after any coordinate restoration. Report failure if nonfinite multipliers or a numerical overflow occur. No penalty parameter or Lagrange multiplier may leak into a subsequent geometry optimisation, including repeated runs on the same GEOMETRY in `genpoints`.

## 6. Convergence, redundancy and diagnostics

Successful termination requires simultaneously

$$
|c_\alpha|\le\varepsilon_\alpha\quad \forall\alpha,
\tag{11}
$$

and

$$
\sqrt{\frac{\|\mathbf{r}_{\mathrm{KKT}}\|_2^2}{3N}}\le\mathrm{MaxRMSG},\qquad
\max_i |r_{\mathrm{KKT},i}|\le\mathrm{MaxG}.
\tag{12}
$$

Use the existing Cartesian RMS/max gradient convention if it differs; document and keep the reporting consistent with unconstrained optimisation. If a stricter inner criterion is needed, it must not loosen the final acceptance criteria. Initial geometries need not satisfy the constraints. The converged stationary point is a local constrained minimum candidate; this first stage does not prove second-order sufficiency.

For duplicate, overlapping or nearly dependent sibling torsions, calculate the effective rank and singular values of a thin CV Jacobian at the initial/final valid geometry (skip in silent batch mode if not needed for validation; report final rank when printing constraints). Scale columns by well-defined characteristic CV units or normalise each nonzero column for a dimensionless rank/conditioning diagnostic, and document the choice. Use the existing SVD infrastructure and configurable relative cutoff where possible. Do not drop residual constraints simply because their derivative directions are redundant. All original residuals must meet their individual tolerances. Multipliers may be nonunique in redundant cases; explicitly flag this and do not claim they are unique generalised derivatives. Consistent duplicates should be allowed; conflicting targets must fail rather than be silently removed. Obvious contradictory duplicate constraints may be detected before optimisation; do not claim to prove infeasibility from general nonconvergence.

Recommended outer-iteration output (use consistent FFDevel formatting):

```text
# OUTER EVALS          E_MM           E_AL        MAXDIST       MAXANG        RMSKKT        MAXKKT       MU_DIST        MU_ANG
```

EVALS is cumulative; E_AL is the full augmented objective with its multiplier convention explicitly labelled (prefer the just-minimised old-multiplier objective). MAXDIST is Å and MAXANG is degrees for display. RMSKKT and MAXKKT are kcal/mol/Å. Use sensible scientific formats for small residuals. Use an AL-specific heading rather than the old `Ecvs` column. Existing `fout`, trajectory output, sampling, and parallel safeguards should be respected; do not flood FF fitting logs.

Final summary:

```text
# CV TYPE        TARGET         ACTUAL      DEVIATION         LAMBDA
```

Report angular values in degrees and multipliers in native units (label units). Include convergence status and failure reason, number of outer iterations, MM gradient evaluations, maximum scaled constraint violation, RMS/max KKT residual, and constraint rank/conditioning if calculated. If no CV of a type exists print a dash or an explicit not-applicable status for that group.

## 7. Physical data and bookkeeping

- `geo%total_ene` always contains only physical potential energy, including the selected solvation model if applicable.
- `geo%grd` always contains its unprojected physical Cartesian gradient. Verify it by independently recalculating the physical gradient at the same final coordinates.
- Preserve the meaning of all physical Hessian fields and existing IHess code. No AL Hessian should be stored in MM Hessian data or used in Hessian matching.
- Keep `geo%rst_energy=0` and `geo%rst_grd` zero if allocated in AL mode. Reset stale state explicitly when changing optimiser modes.
- Do not mutate RST target values, topology parameters or global penalty coefficients.
- Preserve existing optimisation-attempt flag conventions: `trg_crd_optfailed` must reliably distinguish success from failure, including when the final evaluation consumes the last permitted step. Set any geometry metadata identifying a successful exact-constraint result only on success; reset it at start. Audit callers before modifying the meaning of `trg_crd_optimized`.
- Count one geometry optimisation (not one per AL outer iteration), one failure if ultimately failed, and every physical gradient evaluation using existing thread-safe counters.
- Ensure all gradient/energy fields correspond to the returned coordinates even after failure or rejected line-search trial. If a final refresh is necessary, reserve or account for that evaluation in the budget.
- Keep AL workspace local, not module-global or SAVE state. If storing a final multiplier vector in GEOMETRY for later use, use an allocatable field and audit copy/init/destroy; do not persist it in PTS for stage A. Otherwise report multipliers from local data.
- In `mmoptimize` clearly report failed constraint convergence and do not present its output as a successfully optimised structure. Follow the prevailing command exit/output conventions or document an explicit failure exit for the new mode.
- In `genpoints` keep skipping failed points; only accepted constrained solutions enter the point set. Ensure base points and all sibling-perturbation points follow the same mode. Verify exact target values survive PTS writing.
- Audit target-set failure handling: the new mode must not silently count failed constrained minimisations as converged data (especially energy penalties). Use the established failure policy, or fail clearly if an existing path cannot safely consume an unsuccessful constrained point. Do not discard failed data silently in a manner that artificially improves the FF objective.

## 8. Regression tests

Follow `AGENTS.md`: group tests under `share/ffdevel/tests/02.regressions/` by application, register them in the existing test mechanism, and use existing topology/PTS fixtures where possible. Include both routine-level and executable integration tests.

### 8.1. Mathematical tests

- Analytical CV Jacobian vs central finite differences for bond, angle and dihedral, including both sides of ±180° representation boundary; avoid the genuinely nonsmooth antipodal point in the differentiability test.
- AL energy/gradient finite-difference agreement for **nonzero signed multipliers**, several residuals, mixed CVs, and multiple CVs sharing atoms. Hold lambda/mu/targets fixed. Test zero residual with nonzero multiplier (gradient contribution must still be nonzero).
- Simple analytic benchmark: $E(x)=\tfrac12 k(x-a)^2$, constraint $x=b$. Expected exact solution and sign convention:

$$
x^*=b,\qquad \lambda^*=-k(b-a).
\tag{13}
$$

If the inner solves are exact and $\mu$ is constant, the constraint residual contracts according to

$$
c^{k+1}=\frac{k}{k+\mu}c^k
\tag{14}
$$

for successive solved outer iterates. Test the multiplier-update sign and convergence without an exploding penalty.

### 8.2. Molecular integration tests

| Test | Expected outcome |
|---|---|
| No RST entries | Same result as existing unconstrained L-BFGS; no AL loop. |
| Legacy harmonic restraints | Identical or numerically equivalent results with default and explicit restraint mode; driving still works. |
| One bond, angle, dihedral (separately) | Target tolerance and KKT convergence satisfied. |
| Mixed and multiple constraints | All CV targets simultaneously satisfied. |
| Displaced initial CV | Converges from a feasible molecular geometry that does not initially meet the target. |
| Dihedral near -180°/+180° | Correct wrapped residual and no spurious 360° discrepancy. |
| Antipodal start / undefined CV | Deterministic documented handling or a clear failure, never NaNs or false success. |
| Sibling torsion set | Use a representative diphosphate or equivalent shared-axis case; validate all residuals and ranks. |
| Consistent duplicate CV | Allowed, converged, diagnostic for nonunique multipliers. |
| Inconsistent duplicate CV | Failure with useful diagnostic, no false success. |
| Exhausted inner/outer budget | Correct flags, counters and final valid geometry. |
| Tiny energy change with violated constraints | Not accepted as convergence. |
| Constraint satisfied but stationarity fails | Not accepted as convergence. |
| Two runs with changed target on same geometry | Fresh multipliers and penalty state, no target leakage. |
| Serial vs parallel runs | Equivalent results within numerical tolerances; no state races. |
| Output | Physical energy/gradient unchanged by AL storage; correct units, CV signs, PTS targets and flags. |
| Configuration | Invalid controls, unsupported method and driving combinations rejected clearly. |

Compare exact-constraint energies and structures with very stiff harmonic restraints as an approximate cross-check (not as the ground truth); optionally compare against an independent equality-constrained solver on an identical MM potential. Do not require geometries to match if the two runs find different constrained local minima. Where useful, test the derivative of the relaxed energy with respect to a target by small symmetric target changes on the same minimum branch. Under the sign convention in Eq. (5),

$$
\frac{dE^*(q_\alpha^0)}{dq_\alpha^0}=-\lambda_\alpha
\tag{15}
$$

for independent constraints. Compare in the native target units and within a tolerance consistent with the optimiser convergence and finite-difference step.

Add a small efficiency comparison: number of gradient evaluations for the current harmonic-restraint method and AL with at least two reasonable initial penalty settings on the same base/perturbed point set. Report residuals and stationarity, not just runtime. Use available fixtures; do not fabricate measurements if a full build or fixture is unavailable.

## 9. SIA and downstream limitations

The current `ffdev_sia_geometry_response` computes the derivative of a minimiser of the **harmonically restrained** energy by adding `ffdev_restraints_get_hessian` to the MM Hessian. This is not valid for exactly constrained geometries. The AL inner objective Hessian is also not a substitute for the constrained response.

The eventual correct response equation, shown here only for context, is

$$
\begin{pmatrix}
\mathbf{H}_{\mathrm{MM}}+\sum_\alpha\lambda_\alpha\nabla^2q_\alpha & \mathbf{J}\\
\mathbf{J}^{\mathrm T}&\mathbf{0}
\end{pmatrix}
\begin{pmatrix} \partial\mathbf{x}/\partial p_i\\ \partial\boldsymbol{\lambda}/\partial p_i\end{pmatrix}
=-\begin{pmatrix}\partial\mathbf{g}_{\mathrm{MM}}/\partial p_i\\\mathbf{0}\end{pmatrix}
\tag{16}
$$

for fixed targets independent of FF parameters, after suitable treatment of rigid-body and redundant modes.

For stage A:

- Explicitly detect successful exact-constrained geometries with RSTs in geometry-response SIA and prevent use of the harmonic response. Prefer a per-geometry marker rather than relying solely on a mutable global optimiser setting.
- Exclude such geometry-response rows with a dedicated, informative diagnostic/status (not an existing undefined-restraint or negative-Hessian status), or disable the affected report clearly. Verify denominator, sample count and reporting for exclusions. Do not silently return zero response or advertise partial results as a complete geometry SIA.
- Leave unconstrained and harmonic-restraint SIA paths unchanged.
- Fixed-geometry sensitivity calculations, physical Hessian penalties, and CVpGrad need no new AL terms. Review whether they assume optimised physical gradients vanish. Do not redefine the underlying penalties in this stage. In particular CVpGrad may evaluate generalised forces using the physical gradients, while any zero-gradient penalty must distinguish constrained directions from tangential directions.
- Add a regression ensuring an AL geometry cannot inadvertently use the harmonic-restraint geometry-response calculation.

The implementation of Eq. (16) and projected L-BFGS are separate future tasks.

## 10. Completion criteria

Deliver actual code, configuration documentation and regression tests in the existing repository. Build and run the relevant regression tests, then report:

1. Files and routines modified.
2. Final configuration keywords, defaults and numerical units.
3. Test commands, passed/failed/skipped tests and numerical results.
4. Comparison of physical energies, maximum constraint violations, KKT gradients and evaluation counts for representative systems.
5. Remaining limitations (including target driving, branch-cut handling, constraint redundancy, and geometry-response SIA).

Do not change unrelated force-field fitting maths, optimisation defaults in legacy mode, PTS formats, or public interfaces unnecessarily. Do not claim exact constraint support based solely on a decrease in residuals or on normal exit of the inner L-BFGS solver. Acceptance requires simultaneous convergence of Eqs. (11) and (12).
