# FFDevel: projected Cartesian geometry optimisation with exact constraints

## 1. Task and scope

Implement stage B of exact constrained geometry optimisation: a feasible-iterate projected Cartesian optimiser using nonlinear constraint restoration and a tangent-space limited-memory BFGS update.

Stage A (augmented Lagrangian, AL) has given promising results and must remain available, unchanged in scientific behaviour. Stage B is an alternative designed to minimise the physical MM potential directly, with no artificial penalty stiffness or outer multiplier iterations. It is not guaranteed to be faster than AL: determine this from regression and performance tests.

Implement two related algorithms in this order:

1. Projected steepest descent (PSD), to validate the projection, nonlinear restoration and line search independently.
2. Projected L-BFGS (PLBFGS), using the same feasibility infrastructure and a dedicated two-loop recursion with transport of curvature information between tangent spaces.

Both algorithms shall be selectable and supported in the finished implementation. PSD is also the safeguarded fallback for a problematic PLBFGS direction or line search.

Support distance, angle and dihedral constraints in existing PTS RST blocks, including several sibling torsions sharing a central bond. Integrate with `mmoptimize`, `genpoints` (base/single/double perturbation workflows) and repeated geometry optimisations in FF parametrisation.

Follow repository AGENTS.md, coding style, CMake and test conventions. The public HEAD inspected for this specification was `7a08433`, which predates the user's working AL implementation. **First inspect the actual local checkout containing stage A.** Adapt names and configuration to the implemented AL interface instead of duplicating, reverting or assuming it matches the earlier proposal verbatim. Keep legacy harmonic restraint mode and all existing options backward-compatible. Do not implement constrained Newton/SQP, internal-coordinate optimisation, mass-weighted dynamics or constrained geometry-response SIA as part of this task.

## 2. Existing code and architecture

Paths relative to `src/lib/ffdevel/`, unless indicated otherwise:

| File | Reuse / action |
|---|---|
| `optimizers/geoopt.f90` | Common dispatcher, legacy SD/L-BFGS, AL integration, counters and reporting. Add projected dispatch without altering existing paths. |
| `optimizers/geoopt_control.f90`, `geoopt_dat.f90` | Parse, validate, print and initialise the new algorithm controls. |
| AL stage-A constraint module or evaluator | Reuse actual CV values, residuals, analytical Jacobian, topology/geometry validation, status handling and constraint metadata. Refactor common parts only as needed. |
| `forcefield/jacobian.f90` | Native CV derivative columns, orthonormal CV basis, thin SVD/pseudoinverse. Reuse or extend to expose the thin factors and rank. |
| `forcefield/restraints.f90` | CV value and periodic torsion deviation utilities; do not evaluate harmonic restraints in projected mode. |
| `forcefield/gradient.f90` | Evaluate physical MM energy and Cartesian gradient. |
| `forcefield/geometry_dat.f90`, `geometry.f90` | Reuse exact-constraint result metadata from AL; audit lifecycles and PTS output. |
| `parameters/targetset.f90` and error modules | Preserve parallel optimisation and failed-point policies; guard invalid geometry-response SIA as in AL. |
| `src/bin/mmoptimize/mmoptimize.f90`, `src/bin/genpoints/genpoints.f90` | Use existing common optimiser API; verify all paths and failure handling. |

Prefer a small constraint-linear-algebra/restoration module and a projected optimiser module, or extend the existing AL constraint module where appropriate. Separate shared constraint evaluation from optimiser-specific code. Use one common projected driver with a direction-generation switch. Register files in CMake. No new external dependencies beyond existing BLAS/LAPACK.

## 3. Mathematical specification

### 3.1. Equality constraints and Jacobian

Let $\mathbf{x}\in\mathbb{R}^{n}$, $n=3N$, and $E(\mathbf{x})$ be the physical MM energy (including configured solvent terms). Solve

$$
\min_{\mathbf{x}} E(\mathbf{x}),\qquad \mathbf{c}(\mathbf{x})=\mathbf{0}.
\tag{1}
$$

For distances and angles, use $c_\alpha=q_\alpha-q_\alpha^0$. For torsions, use the existing periodic signed deviation:

$$
c_\alpha=\operatorname{wrap}_{[-\pi,\pi)}(q_\alpha-q_\alpha^0).
\tag{2}
$$

Respect FFDevel's endpoint convention at the antipodal cut. All internal distances are in Å, angles and torsions in radians. A coordinate representation boundary at ±180 degrees is not a constraint singularity if the residual is near zero.

Use FFDevel's native **column** Jacobian convention:

$$
J_{i\alpha}=\frac{\partial q_\alpha}{\partial x_i},\qquad \mathbf{J}\in\mathbb{R}^{n\times m}.
\tag{3}
$$

A first-order feasible displacement obeys $\mathbf{J}^{\mathrm T}\Delta\mathbf{x}=\mathbf{0}$.

### 3.2. Scaling, thin SVD and rank

Distances and angles have different native units. Introduce a fixed positive scaling diagonal $\mathbf{D}$ with entries $1/\varepsilon_\alpha$, where $\varepsilon_\alpha$ is the corresponding distance or angular tolerance. Define

$$
\widehat{\mathbf{c}}=\mathbf{D}\mathbf{c},\qquad
\widehat{\mathbf{J}}=\mathbf{J}\mathbf{D}.
\tag{4}
$$

Use the same scaling in all restoration residuals, linear solves and associated rank diagnostics. An overall common rescaling of both arrays is permissible for numerical stability. Do not normalise residuals and Jacobian independently. Tolerances are fixed during a run.

Compute a thin SVD

$$
\widehat{\mathbf{J}}=\mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^{\mathrm T}.
\tag{5}
$$

Retain singular values larger than $\max(r_{\mathrm{cond}}\sigma_{\max},\epsilon_{\mathrm{mach}}\max(n,m)\sigma_{\max})$; call the retained factors $\mathbf{U}_r,\boldsymbol{\Sigma}_r,\mathbf{V}_r$. Handle zero rank explicitly. Use existing DGESDD infrastructure; avoid explicit normal equations, which square the condition number. The same retained subspace must be used for projection, restoration and multiplier diagnostics. Reuse the decomposition at the same geometry; recompute after any coordinate change. Do not silently use two different rank criteria for correction and projection.

### 3.3. Tangent-space gradient projection

The Euclidean Cartesian tangent projector is

$$
\mathbf{P}(\mathbf{x})=\mathbf{I}-\mathbf{U}_r\mathbf{U}_r^{\mathrm T}.
\tag{6}
$$

Compute its action on any vector without forming the dense matrix:

$$
\boxed{\mathbf{P}\mathbf{v}=\mathbf{v}-\mathbf{U}_r(\mathbf{U}_r^{\mathrm T}\mathbf{v}).}
\tag{7}
$$

With the physical gradient $\mathbf{g}=\nabla E$,

$$
\boxed{\mathbf{g}_T=\mathbf{P}\mathbf{g}.}
\tag{8}
$$

Retain Cartesian Euclidean (not mass-weighted) geometry optimisation, consistent with the legacy optimiser. Translational/rotational invariance of the physical potential and internal CVs should ordinarily eliminate rigid-body gradient components. Do not add a different alignment or rigid-body projection convention in this stage. If rigid drift is observed, report/test it before extending the method.

### 3.4. Projected search direction

For PSD, use

$$
\mathbf{p}_k=-\gamma_k\mathbf{g}_{T,k},
\tag{9}
$$

with a positive initial inverse-curvature scale. For PLBFGS, use a tangent-space inverse-Hessian approximation applied to $\mathbf{g}_{T,k}$ (Section 6). Project the resulting direction again to remove numerical leakage.

Require a finite, nonzero descent direction before starting a line search:

$$
d_k=\mathbf{g}_k^{\mathrm T}\mathbf{p}_k
=\mathbf{g}_{T,k}^{\mathrm T}\mathbf{p}_k<0.
\tag{10}
$$

In practice require sufficient descent, e.g. $d_k<-\delta_d\|\mathbf{g}_{T,k}\|\|\mathbf{p}_k\|$, with $\delta_d=10^{-8}$. If a PLBFGS direction fails this check, clear curvature history and use PSD. If PSD fails too and convergence has not been reached, return a failure. Never accept a zero step as convergence by itself.

## 4. Nonlinear constraint restoration

A finite tangent displacement usually violates nonlinear constraints. Restore feasibility after **every** trial step, not just after the complete minimisation.

For each tentative coordinate vector $\mathbf{z}$, linearise around that current vector. Solve the least-norm scaled correction

$$
\widehat{\mathbf{J}}(\mathbf{z})^{\mathrm T}\Delta\mathbf{x}_{\mathrm{cor}}
=-\widehat{\mathbf{c}}(\mathbf{z}).
\tag{11}
$$

In terms of retained SVD factors,

$$
\boxed{\Delta\mathbf{x}_{\mathrm{cor}}=
-\mathbf{U}_r\boldsymbol{\Sigma}_r^{-1}\mathbf{V}_r^{\mathrm T}
\widehat{\mathbf{c}}.}
\tag{12}
$$

For rank-deficient constraints, Eq. (12) is the minimum-norm least-squares correction in the scaled residual metric; it does not ensure every residual is satisfied in one correction.

### 4.1. Restoration algorithm

Implement a standalone routine, e.g. `ffdev_constraints_restore`, accepting trial Cartesian coordinates, fixed targets, work arrays and options. Return restored coordinates, Jacobian/SVD at those coordinates, actual residuals, iteration/evaluation counts and structured status. It must not call the force-field energy/gradient evaluator.

Use dimensionless feasibility measures

$$
\eta(\mathbf{x})=\|\widehat{\mathbf{c}}\|_\infty,\qquad
\Phi(\mathbf{x})=\tfrac12\|\widehat{\mathbf{c}}\|_2^2.
\tag{13}
$$

For restoration, use a tighter internal target $\eta\le\tau_{\mathrm{rest}}$ (initial default 0.1); the public constraint criterion remains $\eta\le1$. This gives a margin for round-off and keeps normal residuals small relative to tangent steps.

1. Evaluate residuals and Jacobian; validate geometry before unsafe derivative calls. If within restoration tolerance, return success without moving coordinates.
2. Compute SVD and the correction in Eq. (12).
3. Bound the maximum per-atom Cartesian correction norm (default 0.10 Å) by uniformly scaling the whole vector. Optional damping/backtracking must preserve the direction.
4. Starting at the capped correction, backtrack on the **residual merit function only**, requiring a finite, valid new geometry and sufficient decrease of $\Phi$. A sufficient-decrease test is
   $$ 
   \Phi(\mathbf{z}+\beta\Delta\mathbf{x}_{\mathrm{cor}})
   \le\Phi(\mathbf{z})+a_c\beta\widehat{\mathbf{c}}^{\mathrm T}
   \widehat{\mathbf{J}}^{\mathrm T}\Delta\mathbf{x}_{\mathrm{cor}},
   \qquad a_c=10^{-4}.
   \tag{14}
   $$
   Use the slope of the actual capped correction. Require negative slope and a real decrease unless the restoration target is already reached. Try decreasing positive $\beta$ (e.g. factor 0.5). Never evaluate the physical potential merely to decide a restoration step.
5. On accepted correction, recompute CVs and derivatives at the new point. Repeat until **all** CVs individually satisfy the restoration tolerance.
6. On stagnation, nonfinite values, invalid geometry, unachievable residual linearisation, iteration/backtracking limit or zero usable correction while infeasible, return explicit failure. Do not declare a constraint globally infeasible solely from local restoration failure.

A local least-norm correction may raise the physical MM energy; that is acceptable in the restoration phase. The subsequent outer line search evaluates the **restored** geometry using the physical energy.

### 4.2. Initial feasibility and large target changes

Restore the initial geometry before its first accepted energy/gradient evaluation. The initial raw PTS geometry need not satisfy the targets. If the proposed target changes are large, allow multiple bounded restoration iterations. Do not reject merely because the uncorrected residual is large.

If an angular residual is exactly antipodal, use a deterministic choice of wrapped branch for initial restoration, check the actual periodic merit reduction, and if necessary try the alternate sign once with a validated local CV derivative. Report failure if no feasible branch can be reached. Do not propagate an undefined derivative of the wrapped residual at the cut into gradient-based MM minimisation. Near-linear angles, zero lengths or degenerate torsions are invalid CV evaluations and must return useful status, not fabricated derivatives.

Do not change target values during any projected minimisation. If the actual AL stage supports target continuation, it may be reused only between complete solves with reset history; otherwise continue rejecting `drvsteps>0` for projected constraints in this stage. Existing harmonic driving remains unchanged.

### 4.3. Redundancy, rank and locality

- Consistent redundant constraints (including exact duplicates) are allowed. Never discard an original residual from the acceptance test just because its singular direction was truncated.
- Inconsistent duplicates should fail clearly; compare target values periodically for torsions.
- A changing retained rank near a singular geometry may invalidate assumptions of a smooth fixed-dimensional manifold. Record rank at every accepted point; reject trials with rank changes relative to the feasible base point and backtrack. If rank cannot be preserved, fail with diagnostics rather than silently dropping a genuine constraint. Initial restoration may change rank on its way to the first regular feasible point.
- Report rank, retained singular extrema, condition number, and residual violation. Note that conditioning refers to the tolerance-scaled Jacobian.
- During line searches, corrections must be local to the tentative step. Reject trials whose restored displacement exceeds a configurable per-atom cap, or whose net correction is too large relative to the tangent trial (suggested default $\|\mathbf{x}_{trial}-\mathbf{z}\|_2\le0.5\|\alpha\mathbf{p}\|_2$, with a tiny Cartesian round-off allowance). This helps avoid distant constraint branches. Initial restoration is exempt from this tangent-step-relative bound.
- Avoid spurious failure for tiny steps due to a fixed restoration floor: if needed tighten the per-trial restoration target below its ordinary value, bounded by floating-point accuracy, so that residual correction noise does not dominate the proposed step. If numerical precision prevents a valid decreasing step, return stagnation unless both final tolerances are met. Do not loosen public constraint tolerances.

## 5. Retraction-based line search (shared PSD and PLBFGS)

Define a restoration map $R_{\mathbf{x}}$ by restoring the trial point generated from a tangent displacement. Locally at a regular feasible point, this is a numerical retraction (identity at zero displacement, first-order identity along tangent directions). Do not claim exact closest-point projection.

$$
\mathbf{x}_{\mathrm{trial}}(\alpha)=R_{\mathbf{x}_k}(\alpha\mathbf{p}_k)
=\operatorname{restore}(\mathbf{x}_k+\alpha\mathbf{p}_k).
\tag{15}
$$

Perform backtracking Armijo line search on the physical MM energy:

$$
\boxed{E(\mathbf{x}_{\mathrm{trial}}(\alpha))
\le E(\mathbf{x}_k)+a_E\alpha d_k,\qquad a_E=10^{-4}.}
\tag{16}
$$

Use a dedicated line search; the existing ordinary reverse-communication L-BFGS line search assumes straight Cartesian steps and is not appropriate for retracted points. Do not pass an unmodified projected gradient to that optimiser. Do not require strong Wolfe conditions using the untransported direction: the derivative of the curved path is not generally $\mathbf{g}_{\mathrm{trial}}^{\mathrm T}\mathbf{p}_k$.

- Start with $\alpha=1$ for the scaled direction and cap it so the tangent proposal has maximum per-atom displacement no greater than the configured maximum (default 0.20 Å). The actual retracted displacement must satisfy the cap as well; otherwise backtrack.
- For PSD use a sensible positive inverse-curvature scale (default 0.01 Å²/(kcal/mol)); optionally reuse the previous successful step to improve progress, subject to all bounds. Avoid overly aggressive automatic step growth.
- **Every** backtracking trial starts from the same immutable accepted base coordinates; do not restore the next trial from the previous rejected geometry.
- First restore the trial to feasibility. If restoration fails, moves too far, changes rank or hits an invalid CV, decrease $\alpha$ without evaluating MM energy.
- If restored and valid, evaluate physical energy (and gradient using the current common evaluator, or a consistent energy-only path if available). Accept only the physical Armijo test and verified CV tolerance. Reject nonfinite or invalid MM evaluations. Preserve physically consistent accepted geometry/gradient state and reuse successful evaluated gradient at the next iteration.
- Backtrack by a configurable factor (default 0.5), with a maximum number of attempts and minimum actual displacement. If an L-BFGS search fails, clear memory and retry once with projected SD, using the same accepted base geometry. All attempted evaluations count against the budget. If that search fails, return failure/stagnation rather than relaxed feasibility or energy-only convergence.
- A round-off-limited zero energy change alone is not success; perform the complete convergence check. Avoid accepting identical coordinate vectors as steps.
- Save final accepted-state energy, gradient, CVs and relevant metadata independently from rejected trial buffers. Do not accidentally return an energy/gradient computed at a rejected geometry.

## 6. Tangent-space limited-memory BFGS

A naive Euclidean L-BFGS update using successive projected gradients in different tangent spaces can produce invalid curvature. Implement the following explicit **projection-transport L-BFGS approximation**, not ordinary unconstrained L-BFGS. This is a practical safeguarded manifold-aware method; no claim of the specific convergence theorems for isometric/locking transports is made.

### 6.1. Transport and new curvature pair

For an accepted step from $\mathbf{x}_k$ to $\mathbf{x}_{k+1}$, use the projection transport

$$
\mathcal{T}_{k\rightarrow k+1}(\mathbf{v})
=\mathbf{P}_{k+1}\mathbf{v}.
\tag{17}
$$

Transport the existing history into the new tangent space **before** computing the next direction. Use the same linear map for both members of every stored pair. Reassess curvature and finite norms after transport, discarding invalid pairs. Do not transport/update on any rejected trial.

For the new pair choose the accepted tangent proposal (not the raw, normally corrected chord) and projected gradient difference:

$$
\mathbf{s}_k=\mathbf{P}_{k+1}(\alpha_k\mathbf{p}_k),\qquad
\mathbf{y}_k=\mathbf{g}_{T,k+1}-\mathbf{P}_{k+1}\mathbf{g}_{T,k}.
\tag{18}
$$

This secant approximation incorporates the changing constraint normal force through the change in tangent gradients. Do not use the unprojected physical gradient difference or AL restraint gradient. Both vectors live in the new tangent space. Near a regular solution, projection transport is locally consistent; it can shorten vectors substantially for large moves.

Admit a curvature pair only if its quantities are finite, both norms are strictly above meaningful numerical floors, and

$$
\mathbf{s}_k^{\mathrm T}\mathbf{y}_k>
\delta_c\|\mathbf{s}_k\|\|\mathbf{y}_k\|,
\qquad \delta_c=10^{-8}.
\tag{19}
$$

The floor for $s$ should be related to coordinate precision, for $y$ to gradient precision; also reject an inverse curvature that would overflow. Keep up to the existing L-BFGS correction-count option (or reuse its actual name from the current checkout; default 50 if unchanged). Skip a bad individual pair; clear all history if transport is badly conditioned, rank changes, directions repeatedly fail or the optimiser is restarted. A transport that loses almost all of a pair's norm is a reason to discard that pair, not rescale it into an artificial giant vector. Report resets/skips in verbose diagnostics.

### 6.2. Two-loop recursion

Maintain local history columns $S,Y$ in the current tangent space, in chronological order. Recompute

$$
\rho_i=(\mathbf{s}_i^{\mathrm T}\mathbf{y}_i)^{-1}
\tag{20}
$$

after transport. Use a scalar positive initial inverse-Hessian approximation on tangent vectors:

$$
\gamma_k=\frac{\mathbf{s}_{last}^{\mathrm T}\mathbf{y}_{last}}
{\mathbf{y}_{last}^{\mathrm T}\mathbf{y}_{last}}.
\tag{21}
$$

Use the most recent valid pair; clamp gamma to positive finite bounds (e.g. 1e-6 to 10 Å²/(kcal/mol)), or use the PSD initial scale for empty memory. Suggested bounds are engineering defaults to benchmark.

Pseudocode (all vectors already tangent at the current base point):

```text
q = gT
for i = newest ... oldest:
    a(i) = rho(i) * dot(s(i), q)
    q = q - a(i) * y(i)
r = gamma * q
for i = oldest ... newest:
    b = rho(i) * dot(y(i), r)
    r = r + s(i) * (a(i) - b)
p = -project(r)
check finite sufficient descent
if invalid: clear history and p = -gamma_SD * gT
```

This costs O(n times history_length) memory and vector operations; no dense Cartesian Hessian or inverse. Implement as a small isolated routine, with labelled tests comparing the unconstrained projector identity case with ordinary limited-memory recursion. Store only valid pairs and use fresh storage every geometry run. The ordinary L-BFGS module remains untouched for AL and harmonic restraints unless an independent reusable vector-only kernel already exists.

## 7. Complete algorithm and convergence

```text
validate config, CV types, atom indices, targets, geometry
reset per-run status, memory, counters
if no restraints: dispatch existing ordinary optimiser

restore starting coordinates (no MM evaluations)
if initial restoration failed: report failure, no optimisation success
evaluate physical MM energy and gradient at feasible start
build tangent gradient at the same accepted geometry
loop:
    check ALL CV tolerances and projected gradient tolerances
    if converged: success; break
    if step/evaluation budgets exhausted: failure; break
    form PSD or projection-transport L-BFGS direction
    check descent and cap initial alpha
    retracted Armijo line search
    if failed and memory was used: clear and retry PSD once
    if failed: return last accepted feasible geometry with failure
    commit successful trial (energy, physical gradient, SVD, residuals)
    if PLBFGS: transport/revalidate memory, add acceptable secant pair
    update counters and print/sample accepted steps
end loop
populate physical data, common exact-constraint result status and diagnostics
```

At convergence, require simultaneously

$$
\boxed{\eta=\max_\alpha |c_\alpha|/\varepsilon_\alpha\le1}
\tag{22}
$$

and

$$
\boxed{\frac{\|\mathbf{g}_T\|_2}{\sqrt{3N}}\le\mathrm{MaxRMSG},\qquad
\max_i |g_{T,i}|\le\mathrm{MaxG}.}
\tag{23}
$$

Use the actual existing FFDevel gradient RMS/max conventions if they differ; both AL and projected benchmarks must use the same physical stationarity convention. The full physical MM gradient need not be zero. Do not require energy changes to vanish, nor allow `minenergychange` to skip gradient or feasibility tests. At the final allowed evaluation check convergence before deciding budget failure. These first-order conditions identify a constrained stationary point/local minimum candidate, not a proof of second-order sufficiency.

### 7.1. Lagrange multipliers

Use the same sign as stage A: $\mathcal{L}=E+\boldsymbol{\lambda}^{\mathrm T}\mathbf{c}$. Compute multipliers from the final physical gradient and thin SVD, without a multiplier iteration:

$$
\widehat{\boldsymbol{\lambda}}
=-\mathbf{V}_r\boldsymbol{\Sigma}_r^{-1}\mathbf{U}_r^{\mathrm T}\mathbf{g},
\qquad \boxed{\boldsymbol{\lambda}=\mathbf{D}\widehat{\boldsymbol{\lambda}}.}
\tag{24}
$$

The scaling conversion is essential. The KKT residual is

$$
\mathbf{g}+\mathbf{J}\boldsymbol{\lambda}=\mathbf{g}_T.
\tag{25}
$$

Verify Eq. (25) numerically. For independent CVs, $\lambda$ agrees with the AL limit for the same minimum and corresponds to minus the derivative of the relaxed energy with respect to the native target value. For redundant CVs the multipliers are nonunique; Eq. (24) selects the minimum norm in the scaled multiplier coordinates, not necessarily native units. Label this convention, compare invariant constraint forces $\mathbf{J}\boldsymbol{\lambda}$ rather than individual nonunique multipliers, and do not infer generalised forces for independent target perturbations that are not feasible.

## 8. Proposed configuration

First inspect the actual AL interface and preserve it. If the current code has only `rstmode=constraints` for AL, add an algorithm selector with default AL. If it already has a selector, extend that instead. The following is proposed syntax, not a requirement to rename established options:

```ini
[minimize]
method                 l-bfgs
rstmode                constraints
constraint_algorithm   projected
steps                  5000
maxrmsg                0.001
maxg                   0.001
drvsteps               0

proj_disttol           1.0e-6
proj_angtol            1.0e-6
proj_rcond             1.0e-8
proj_restore_tol       0.1
proj_restore_maxiter   50
proj_restore_maxls     20
proj_restore_maxstep   0.10
proj_restore_armijo    1.0e-4
proj_maxstep           0.20
proj_corr_ratio        0.5
proj_ls_maxiter        30
proj_ls_shrink         0.5
proj_armijo            1.0e-4
proj_sd_scale          0.01
proj_curvature_tol     1.0e-8
```

- In projected constraint mode, `method=l-bfgs` selects PLBFGS; `method=steepest-descent` selects PSD, using the actual method spelling from the code. No constraints uses ordinary corresponding method without restoration overhead.
- Preserve AL as the default algorithm for existing constraint-mode input. Preserve harmonic restraints as the default if that is the current stage-A behaviour. Add no automatic switch from projection to AL.
- Reuse common constraint tolerances/rank cutoff if AL already defines algorithm-independent keys. Do not expose conflicting aliases for the same physical quantity. For fair benchmarks set identical tolerances explicitly.
- `proj_angtol` is radians, `proj_disttol` Å. Restoration tolerance, Armijo constants, shrink and correction ratio are dimensionless. Displacement caps are per-atom Euclidean norm in Å, SD scale in Å²/(kcal/mol).
- Validate finite positive tolerances, displacement caps, scale, iteration bounds; shrink, relative SVD cutoff, correction ratio, restoration factor and Armijo constants strictly between zero and one (curvature tolerance also in this interval). Reuse L-BFGS history setting. Defaults are proposals for testing, not validated optimal values.
- Preserve `steps` as a total **physical MM gradient-evaluation budget**, consistent with AL stage A, including rejected line-search evaluations. Also bound accepted steps, restoration iterations/backtracks and line-search attempts, even if they do not consume MM gradient evaluations. Count energy-only evaluations separately if used, and ensure the definition of budget is consistent with the actual current AL implementation. Reserve or account for any final refresh. Never silently give each retry a fresh budget.
- Print active options and units. Do not clutter legacy output with unused projected options. Reject invalid control combinations early and preserve existing driving in harmonic-restraint mode.

## 9. Reporting, state management and SIA

The physical MM potential is the only minimised energy in this stage; there are no penalty coefficients or multiplier-controlled artificial terms. Never call harmonic or AL objective evaluators from projected optimisation.

Keep `geo%total_ene` physical, `geo%grd` its full unprojected physical gradient. Use local projected-gradient arrays. Keep `geo%rst_energy` and `geo%rst_grd` zero/cleared for exact constraints, also when a geometry was previously optimised using restraints. Do not store projected or Lagrangian Hessians as physical Hessians. Preserve RST targets, actual values, PTS format and full physical gradient for CVpGrad and other consumers.

Suggested verbose accepted-iteration table (adapt to AL/common reporting style):

```text
# STEP  EVALS          E_MM       RMSPROJ       MAXPROJ       MAXDIST        MAXANG  RANK  REST  LS       ALPHA  MEM
```

MAXDIST Å, MAXANG degrees (internal calculation radians), projected gradients kcal/mol/Å, REST correction iterations for the accepted trial, LS attempted trials since previous accepted step, MEM valid L-BFGS pair count. Include final summary of total CV/Jacobian/SVD evaluations, initial restoration work, rejected trials, physical energy/gradient evaluations, wall time if already supported, rank/singular values, curvature skips/restarts, final constraint residuals and multipliers with units and sign. Keep output silent in existing parallel-silent mode; apply sampling to accepted iterates. Trajectory structures must be feasible and correspond to accepted iterates, apart from an explicitly labelled initial input geometry if existing output requires it.

Reuse stage-A exact-constraint result metadata for both AL and projected solutions. Set success only after Eqs. (22)-(23) pass, including if initial feasible point already meets tolerances. Preserve established failure/attempt flags. Count one run and at most one final failure; all gradient evaluations including rejected trials counted with existing thread-safe counters. Use fresh local workspaces and memory each run; no saved mutable buffers, shared history or changes to global restraint constants. Ensure coordinates, total energy, actual CV values and gradients in returned geometry agree, even on failure. Where initial restoration fails, return a consistent valid original geometry or explicit unavailable-energy state, following existing failure conventions rather than reporting stale energies.

In `genpoints` only successful feasible structures enter the generated base or perturbation set. For target-set FF fitting, do not silently improve the penalty by including unconverged points as successful or discarding difficult reference points without the existing explicit failure policy. Validate caller behaviour.

Projected and AL optimisers solve the same exact-constrained problem, so **reuse the exact-constraint geometry-response SIA guard from stage A**. If the user's actual checkout already has a correct constrained SIA solver, verify it recognises both modes and uses physical Hessian plus constraint curvature, never an AL or harmonic artificial stiffness. Otherwise keep unsupported geometry-response rows explicitly excluded/reported; do not implement new SIA maths here. Fixed-geometry sensitivity, physical IHess and CVpGrad should remain physical. Do not redefine other penalty functions. A zero-gradient penalty must not interpret a nonzero normal MM gradient at a constrained minimum as optimiser failure.

## 10. Tests and benchmark

Add tests under `share/ffdevel/tests/02.regressions/` as specified by AGENTS.md; register with the actual existing regression mechanism. Prefer existing AL fixtures and add only necessary cases. Run legacy, AL, and projected tests.

### 10.1. Algebra and restoration tests

- Test analytical CV derivative versus central finite differences (all CV types and periodic boundary). Check normal directions for shared-atom CVs.
- On full-rank and redundant synthetic Jacobians, verify $P^2=P$, $P^T=P$, $U_r^T Pv\approx0$, and normal + tangent reconstruction. Check rank-truncated residual diagnostics rather than assert exact annihilation of deliberately truncated nonzero directions.
- Verify weighted SVD restoration against a known linear constraint solution (one step to feasibility without capping), including a mixed-unit example, consistent duplicates, contradictory residuals, and minimum-displacement result.
- Nonlinear test: unit circle with $c=x^2+y^2-1$ and $E=-x$. Start off-manifold, restore, then converge to the local minimum $(1,0)$ from a point not equal to the maximum $(-1,0)$. Check both algorithms and final nonzero normal force. For feasible nonstationary base points, tangential proposal residual is second order in step; restored residual reaches tolerance; finite-difference retracted directional derivative matches $g_T^T p$ as step shrinks above the numerical floor.
- Test orthogonal projection transport: known rotating tangent vectors, pair tangency, invalid pair rejection, two-loop result against reference dense BFGS on a small fixed tangent space with positive curvature; identity projection recovers ordinary two-loop recursion.
- Test rank-dependent multiplier conversion Eq. (24), KKT identity Eq. (25), and finite difference of relaxed-energy target derivative (independent CVs only).
- Test restoration and line-search failure recovery: rejected trial must not contaminate next trial base, stored curvature or physical fields.

### 10.2. Molecular integration tests

| Case | Expected behaviour |
|---|---|
| No RST, both methods | Identical/numerically equivalent to existing unconstrained path. |
| Default harmonic and explicit restraint mode | No changes to legacy optimisations or driving. |
| Existing AL inputs | Retain behaviour and convergence with omitted new keywords. |
| Single bond, angle, dihedral | All CV tolerances and projected gradient criteria satisfied. |
| Several mixed constraints | Simultaneous convergence; no residual omitted. |
| Large initial torsional deviation | Initial restoration succeeds when realistic; otherwise clear failure. |
| Torsion near ±180°, antipodal start | Periodic consistency; deterministic valid restoration or documented failure at antipode. |
| Diphosphate shared-axis sibling torsions | Test base and single/double perturbations with exact targets; record scaled-Jacobian rank and conditioning. |
| Consistent duplicates vs contradictory duplicate targets | Success for consistent, clear failure for contradictory. |
| Near-singular angle/dihedral, trial rank change | Robust rejection/restoration/failure, no false success or NaN. |
| Inner restoration nonconvergence | Backtracking from original accepted point, no falsely feasible result. |
| Bad curvature or nondescending direction | Discard/reset memory, valid PSD fallback. |
| Small energy change or very short rejected step | Does not bypass convergence criteria. |
| Final evaluation reaches convergence exactly at budget limit | Success with correct counters. |
| Exhausted physical/restoration/line-search budget | Failure and consistent final state. |
| Repeated calls on reused geometry with different targets | No leaked history, rank, targets or mode flags. |
| Serial and parallel FF optimisations | Consistent results within tolerance; no data races. |
| Exact-constraint geometry SIA | Reuses correct AL guard/response; never harmonic response. |
| Trajectory / output / PTS roundtrip | Accepted geometries feasible; target values, physical energies and gradients preserved. |

Verify monotonically nonincreasing physical energy **after initial restoration** along accepted iterates; do not require this in initial or intermediate restoration corrections. Test that all accepted iterates meet the tight restoration tolerance. Verify finite residuals and independently recompute final physical energies and gradients for both modes.

### 10.3. Comparative benchmark (important for deciding whether to adopt PLBFGS)

Run harmonic restraints, AL, PSD and PLBFGS from identical initial coordinates and target values on the same MM potential, including representative base and perturbed diphosphate systems if fixtures are available. Hold tolerance, FF parameters, solvent, hardware/thread settings, budget and starting geometry fixed across exact methods. Harmonic restraint tolerances may not match the exact target: report actual deviations and do not treat the harmonic energy at a different geometry as a ground-truth constrained optimum.

Suggested summary per geometry/algorithm:

```text
# ID METHOD  OK E_MM  RMSPROJ MAXPROJ MAXDIST MAXANG RANK ACCEPTED MM_EVALS CV_EVALS SVD_CALLS REST_ITERS REJECTS RESET TIME
```

For AL post-process the projected gradient using the same tolerance-scaled Jacobian and rank convention. Also report full KKT residual if available. Compare physical energies, geometry (aligned RMSD and important internal coordinates), multipliers for independent constraints, constraint force for redundant cases, success rate, median and worst cases of gradient-evaluation count and elapsed wall time. Benchmark repeated MM optimisations if representative fitting workflow is available. If different local minima are reached, identify the branches rather than claiming numerical agreement/failure from energy alone. Count all accepted/rejected work; projected methods may save MM evaluations but spend additional time on CV/SVD operations. Include initial restoration and final reporting overhead consistently. Reuse AL results as an independent validation reference, not as enforced truth for every geometry. Do not claim a speedup until measured; report missing fixtures/build limitations honestly.

## 11. Completion criteria

Deliver actual code and documentation in the FFDevel checkout, with test evidence. Report:

1. Actual touched files and common/reused AL routines.
2. Final configuration keywords and their units/defaults; backward compatibility.
3. Two usable projected modes with a shared restoration and retracted Armijo line search.
4. Explicit transported secant history and PSD fallback, no reused ordinary straight-line L-BFGS line search.
5. Regression commands and results, including failure statuses and final physical energy/gradient consistency.
6. Comparative benchmark, including costs of feasibility restoration and SVD.
7. Remaining limitations (large target changes, singular/near-dependent constraints, driving and SIA status).

Do not change the default optimisation algorithm to PLBFGS in this task. Leave the choice to the user after benchmark evidence. Do not implement a dense projector, arbitrary penalty terms or silently approximate constraint feasibility with restraint stiffness.

## 12. Methodological references

- Huang, W.; Absil, P.-A.; Gallivan, K. A. *A Riemannian BFGS Method Without Differentiated Retraction for Nonconvex Optimization Problems*. SIAM Journal on Optimization **28**, 470–495 (2018). https://doi.org/10.1137/17M1127582
- Absil, P.-A.; Mahony, R.; Sepulchre, R. *Optimization Algorithms on Matrix Manifolds*. Princeton University Press (2008).

These motivate tangent gradients, retractions, transport and cautious secant updates. The simple projection transport, backtracking and bounded restoration specified here are a practical FFDevel design, not an exact reproduction of either reference's algorithm or a guarantee of its convergence theorem.
