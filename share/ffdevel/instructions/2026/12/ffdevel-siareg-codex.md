# FFDevel: implement sensitivity-informed regularization ([siareg])

## 1. Objective

Implement a new optional regularization penalty `[siareg]` in `{FFERROR}`. It uses the sensitivity and identifiability analysis (SIA) of the physical training-data penalties to preferentially suppress force-field parameters, or linear combinations of parameters, that are poorly supported by the data.

Implement all four methods:

- `ism-l1`: adaptive parameter-wise L1 regularization.
- `ism-l2`: adaptive parameter-wise L2 regularization.
- `svd-l2`: adaptive L2 regularization in the right-singular-vector basis of the data sensitivity matrix.
- `spectral-floor`: selective quadratic regularization that raises insufficient local information eigenvalues towards an explicitly specified floor.

The implementation must coexist with the existing `[l1reg]` and `[l2reg]` penalties, and must not change existing calculations when disabled. It must support an initial-only SIA snapshot and updating the snapshot when SIA summaries are produced, subject to the objective-consistency rules below.

Follow AGENTS.md and the conventions of the current FFDevel source tree. Use readable Fortran/C++ code, document routines and functional blocks, keep modifications localized, and add documentation and regression tests. Inspect the current implementation rather than assuming particular module names or interfaces.

## 2. Input syntax

Proposed control-file example:

```text
{FFERROR}
[siareg]
enabled         on
summary         on
method          spectral-floor
source          combined
onlyffopt       on
realm           dih_v
reference       zero
update          initial
context         active
parameter_scale native
threshold       0.10
threshold_mode  relative
power           2.0
max_factor      1000.0
scale_fac       1.0
weight          1.0
```

All names below are proposed new syntax; adapt to the existing parser conventions while preserving semantics. Reuse existing realm selection and penalty configuration where possible.

| Key | Default | Meaning |
|---|---|---|
| `enabled` | off | Activate the new penalty. |
| `summary` | off | Print regularization diagnostics. This is separate from the SIA calculation and its printing. |
| `method` | spectral-floor | One of the four methods above. |
| `source` | combined | Use combined physical-penalty SIA, or a supported individual physical penalty such as `energy` or `cvpgrad`. |
| `onlyffopt` | on | Follow existing L1/L2 independent active-parameter selection semantics. See Section 4 for inactive parameters and ties. |
| `realm` | dih_v | Realm filter, using existing regularization syntax including any already supported all-realm selector. |
| `reference` | zero | `zero` or `initial`. The latter captures each parameter before the first optimization stage in which the configuration becomes active. |
| `update` | initial | `initial`: initialize once per FFOPT stage. `summary`: use SIA snapshots generated at existing SIA summary events, applying changes only at safe optimizer boundaries. |
| `context` | active | Account for all independently varied parameters, even outside the regularized realm. `selected`: use only the selected SIA columns. |
| `parameter_scale` | native | `native`: one internal unit per parameter. `realm`: user-provided positive characteristic scales by parameter realm. |
| `threshold_mode` | relative | `relative` or `absolute`, defining the ISM or singular-value threshold. |
| `threshold` | 0.10 | Positive threshold; relative thresholds are in (0,1]. |
| `power` | 2.0 | Positive inverse-sensitivity exponent for adaptive ISM/SVD methods. Not used for spectral-floor. |
| `max_factor` | 1000.0 | Finite maximum adaptive weight, at least 1. Not used for spectral-floor. |
| `scale_fac` | 1.0 | Standard positive FFDevel penalty scale. |
| `weight` | 1.0 | Standard nonnegative penalty weight. |

For `parameter_scale realm`, add a way to provide a scale per realm, using an existing parameter-scale facility if available or an optional new section, e.g.:

```text
[siareg_scales]
dih_v           1.0
bond_r0         0.02
angle_a0        5.0
angle_k         20.0
```

The example angular scale is supplied in degrees and converted into radians internally; force constants and all derived values use FFDevel internal units. Do not invent automatic scales from optimizer bounds or current parameter magnitudes. Require explicit positive characteristic scales for each realm in the SIA context when realm scaling is selected. Warn for mixed-realm native-unit SIA since the results can depend strongly on units. For the usual single-realm torsion-amplitude fit, native scaling is appropriate.

Validate options even if rarely used. Reject an unknown/unavailable source, incompatible parameter selection, invalid/nonfinite scalars, and unsupported combinations with useful diagnostics. Explicitly document irrelevant method-specific options. Do not silently substitute another method or source.

## 3. Mathematical conventions and source data

Use exactly the physical residual Jacobians and observation masks used by the existing SIA summary machinery. Do not differentiate the scalar objective itself. Do not reconstruct a matrix from text summaries, truncated singular vectors, printed VIFs, or formatted tables.

For physical penalty block \(b\), let its existing weighted, normalized residual Jacobian in native parameter units be

$$
J^{(b)}_{ki}=\sqrt{w_k/\Omega_b}\,\frac{\partial r_k}{\partial p_i}.
\tag{1}
$$

The formula is illustrative of the existing normalization: preserve all block-specific weights, reference handling (explicit, centered, group_centered), valid observations, projection conventions, and normalization factors exactly as implemented.

For `source combined`, reuse the current combined SIA convention. The combined Jacobian is conceptually

$$
J_{\mathrm{data}}=\begin{bmatrix}
\sqrt{a_1}J^{(1)}\\
\sqrt{a_2}J^{(2)}\\
\vdots
\end{bmatrix},
\qquad
A_{\mathrm{data}}=J_{\mathrm{data}}^T J_{\mathrm{data}}.
\tag{2}
$$

Recent FFDevel SIA reports identify these information coefficients as

$$
a_b=\begin{cases}
w_b/s_b^2,&\text{we2is2},\\
w_b/(2s_b R_b),&\text{weis},
\end{cases}
\tag{3}
$$

where \(R_b\) is the corresponding local RMS residual, \(w_b\) is the penalty weight and \(s_b\) its scale factor. Verify these against the current source, including the existing zero-RMS safeguards and conventions. Reuse the implementation rather than independently reproducing the weights. Freeze these weights in each SIA snapshot.

For an individual source, reuse its residual Jacobian and its corresponding combined-information coefficient (including weight and scale), equivalent to a combined SIA containing only that block. This makes the spectral-floor coefficient compatible with the objective contribution. Document that the single-block matrices in existing printed SIA reports may instead exclude overall penalty weights; their raw norms/singular values need not equal the weighted values used by SIAReg.

Never include L1, L2, SIAReg, or any other prior/regularization term in the data sensitivity matrix. Existing SIA flags determine the eligible physical blocks. If a requested source is not enabled for physical SIA, emit an actionable error. Reuse current combined SIA inclusion rules; do not silently add an unreported penalty.

When geometry optimization is enabled, use the same coordinates, accepted points, and fixed-coordinate derivative approximation as the current SIA. Do not claim that this automatically represents the full derivative through MM geometry relaxation or solvent response. Print the actual approximation used. Respect the current behavior of missing/failed points and diagnose changes in valid point identity or number across snapshots.

### 3.1 Dimensionless optimization coordinates

Define a reference \(p_i^{\rm ref}\), scale \(d_i>0\), and deviation

$$
z_i=\frac{p_i-p_i^{\rm ref}}{d_i},\qquad
D=\operatorname{diag}(d_i),\qquad
J_z=J_{\mathrm{data}}D.
\tag{4}
$$

All ISM and singular-vector calculations for the new penalty are performed in these coordinates. Do not normalize individual columns to unit norm: their magnitudes are essential measures of data support. Native mode has \(d_i=1\) in FFDevel internal units. Keep the existing printed, native-coordinate SIA unchanged; when scaling or context selection changes the SIAReg analysis, clearly distinguish its diagnostics.

The reference is independent of the SIA snapshot point. Refreshing the SIA basis must not re-center the prior. `reference zero` is appropriate for signed torsional Fourier amplitudes; it is generally unsuitable for equilibrium bond lengths, angles and many force constants. Warn about zero references for physical nonzero equilibrium parameters. `reference initial` captures the original configuration reference, not the most recent optimized value. Reinitializing SIA at subsequent stages must not overwrite those reference values for parameters already captured. For newly introduced eligible parameters, capture their reference before optimizing them. An explicit new SIAReg configuration resets its reference state; do not reset it merely when a summary is printed.

## 4. Parameter identity, context and realm selection

Reuse the existing independent parameter mapping and tie handling. The columns and reference values must be associated with stable global independent parameter IDs, not with a transient column order. Tied entries must not contribute duplicate columns or duplicate regularization terms. Print the relevant realm, type identifiers, Fourier periodicity, global ID and independent-parameter identifier.

Let \(S\) be the selected regularization parameters, \(N_S=|S|\), and \(U\) be the unselected independent parameters that can vary in the current optimization.

For `context selected`, use the selected columns:

$$
B=J_{z,S}.
\tag{5}
$$

For `context active`, account for compensations through unselected optimized parameters. Construct the sensitivity matrix for the selected parameters after projecting out the sensitivity spanned by nuisance parameters:

$$
B=(I-Q_UQ_U^T)J_{z,S},
\qquad
\operatorname{span}(Q_U)=\operatorname{col}(J_{z,U}).
\tag{6}
$$

Calculate \(Q_U\) using a numerically rank-revealing SVD or equivalent orthogonal decomposition. Never explicitly form the large projector \(I-Q_UQ_U^T\); apply it to the selected columns. Use the same numerical tolerance policy as existing SIA, with appropriate scaled-matrix norms and per-block projection noise safeguards. If \(U\) is empty, both contexts are identical. In exact arithmetic, this gives the same selected-parameter information as eliminating nuisance variables from the least-squares model; rank deficiency must be handled without a normal-equation inverse.

This option is especially important when an apparently supported Fourier amplitude (e.g. V1) can be compensated by active angle or other bonded parameters. Selecting only dihedral columns would conceal those correlations. Conversely, do not project out frozen parameters merely because they occur elsewhere in the force field.

The projection describes local identifiability against varying *unregularized* physical parameters, not the effect of priors on nuisance parameters. Label this limitation in the summary/docs.

Prefer using the same independent active set as the regular optimization SIA. With `onlyffopt off`, if the existing all-parameter SIA infrastructure can supply eligible inactive independent columns, explicitly include them as selected coordinates, while only actually varying, unselected columns are nuisance coordinates; any inactive selected parameters have constant deviations during the stage. Explain that directional regularization can couple active and fixed deviations. If the required columns are unavailable, fail clearly; never assign zero sensitivity to an unavailable column. Do not implement silent partial coverage. Treat the empty selected set as an explicit zero penalty with a diagnostic (no division by zero).

## 5. Parameter-wise methods: ism-l1 and ism-l2

For each column \(b_i\) of \(B\), compute its independent sensitivity magnitude (ISM):

$$
m_i=\|(I-Q_{-i}Q_{-i}^T)b_i\|_2,
\qquad
\operatorname{span}(Q_{-i})=\operatorname{col}(B_{-i}).
\tag{7}
$$

In full-rank cases, this equals

$$
m_i=\frac{\|b_i\|_2}{\sqrt{\mathrm{VIF}_i}}.
\tag{8}
$$

Reuse existing ISM/VIF machinery where its numerical treatment agrees with Eq. (7), including unidentifiable, rank-deficient directions and zero columns. Compute residual norms by a stable orthogonal method if necessary; never use the diagonal of a pseudoinverse as though it were an ordinary inverse when a parameter has a null-space component. In the numerical rank-deficient case, use the SIA null-space and rank policy to set numerically unsupported independent sensitivities to zero. Retain the full precision of ISM values; do not parse reported decimal values.

Set the ISM floor using

$$
t_m=\begin{cases}
\texttt{threshold}\,\max_i m_i,&\text{relative},\\
\texttt{threshold},&\text{absolute}.
\end{cases}
\tag{9}
$$

Use adaptive weights

$$
\alpha_i=\min\!\left(\alpha_{\max},
\max\!\left[1,\left(\frac{t_m}{m_i}\right)^\gamma\right]\right),
\tag{10}
$$

where \(\gamma=\texttt{power}\), \(\alpha_{\max}=\texttt{max_factor}\). Implement zero and near-zero handling without division by zero or overflow; if \(m_i\) is numerically zero set \(\alpha_i=\alpha_{\max}\). If all ISMs are zero, use \(\alpha_{\max}\) for all parameters, warn that no selected parameter has independent support, and recommend the spectral method if jointly supported combinations may exist. For positive \(m_i\) and \(t_m=0\), use 1. A logarithmic or pre-clamped evaluation is acceptable.

The raw penalties are

$$
P_{\rm ism-l1}=\frac{1}{N_S}\sum_{i\in S}\alpha_i|z_i|,
\tag{11}
$$

$$
P_{\rm ism-l2}=\frac{1}{N_S}\sum_{i\in S}\alpha_i z_i^2.
\tag{12}
$$

The baseline weight 1 deliberately gives ordinary L1/L2 behavior to well-supported parameters; only poorly supported parameters receive additional suppression. With all adaptive weights equal to 1, the native-scale, zero-reference methods must reduce to the corresponding existing normalized L1/L2 penalties for the same selected parameters.

Unlike the directional methods, these methods can suppress individual parameters even when a combination involving them is well supported. Explain this behavior in the user manual.

## 6. Directional methods

Obtain the complete singular spectrum and right-singular-vector basis of the selected matrix:

$$
B=U_B\Sigma V^T,\qquad
B^TB=V\operatorname{diag}(\sigma_j^2)V^T,
\qquad
c=V^Tz_S.
\tag{13}
$$

Use a robust SVD. In underdetermined cases, include all right-null directions, including implicit zero singular values not returned by a thin SVD. Retain all right singular vectors, not only weak modes printed in the summary. Use full-precision values and existing numerical rank policy. Avoid constructing \(B^TB\) for decomposition if it would unnecessarily square the condition number.

Define the singular-value threshold

$$
t_\sigma=\begin{cases}
\texttt{threshold}\,\max_j\sigma_j,&\text{relative},\\
\texttt{threshold},&\text{absolute}.
\end{cases}
\tag{14}
$$

### 6.1 svd-l2

Apply the same adaptive rule as Eq. (10), replacing \(m_i\) with \(\sigma_j\) and \(t_m\) with \(t_\sigma\).

$$
P_{\rm svd-l2}=\frac{1}{N_S}\sum_{j=1}^{N_S}\alpha_j c_j^2.
\tag{15}
$$

Null directions use the maximum adaptive weight; when all singular values are numerically zero, use maximum weight for all modes. With equal weights this is ordinary L2 in the scaled parameter space. Strongly identifiable modes still have baseline weight 1.

### 6.2 spectral-floor (recommended starting method)

Use a selective information increment

$$
\lambda_j=\max(0,t_\sigma^2-\sigma_j^2).
\tag{16}
$$

Treat numerical null singular values as zero. Use no baseline ridge for adequately supported modes. Define the raw penalty

$$
P_{\rm spectral-floor}=\sum_{j=1}^{N_S}\lambda_j c_j^2.
\tag{17}
$$

**Do not divide Eq. (17) by the number of selected parameters.** The coefficients are determined from the already normalized physical SIA information matrix, and must retain the information scale. Do not multiply by 1/2: in the current FFDevel combined-SIA convention, the frozen local squared-residual surrogate has quadratic coefficient \(A=B^TB\), not Hessian \(A\). Verify this convention against the actual code. With the convention \(\tfrac12\delta z^T H\delta z\), the corresponding Hessian is \(H=2A\). Document the distinction.

For every method, integrate the raw penalty using the standard FFDevel linear penalty scaling, equivalent to

$$
F_{\rm siareg}=gP_{\rm siareg},\qquad
g=\frac{\texttt{weight}}{\texttt{scale_fac}}.
\tag{18}
$$

Use the existing `weis`/linear contribution machinery. Do not square the raw penalty, take a root, or apply the objective weight twice. With Eq. (17), the actual local quadratic coefficients in the selected space are

$$
\widetilde\mu_j=\sigma_j^2+g\lambda_j.
\tag{19}
$$

For \(g=1\),

$$
\widetilde\mu_j=\max(\sigma_j^2,t_\sigma^2).
\tag{20}
$$

Thus with the default weight and scale, the selected frozen local information spectrum has a true floor. Other weight/scale ratios modify the amount of the information increment. For \(g=0\) there is no effect. Report the actual effective coefficients, not simply the target floor. Keep the physical data-only singular values/rank unchanged in the SIA reports: regularization does not create observed information or reduce data-only uncertainty.

If all singular values are zero and the floor is relative, the floor is zero. Warn that the method has no effect; recommend an absolute threshold or adaptive L2. Do not silently invent a data scale. For an absolute floor and a zero matrix, Eq. (17) is ordinary ridge with coefficient \(t_\sigma^2\).

The floor is exact only for the frozen weighted squared-residual/Gauss-Newton-like surrogate used by SIA, including any nuisance projection; not necessarily for the full nonlinear objective, exact Hessian, or a subsequent geometry-relaxed problem. In particular, Eq. (3) for weis uses a locally frozen RMS and omits the additional rank-one term in the exact RMS Hessian.

### 6.3 Efficient evaluation

Construct and cache diagonal adaptive weights for parameter-wise methods. For directional methods cache the basis and per-mode coefficients, or the equivalent symmetric positive semidefinite matrix when beneficial. Each ordinary objective evaluation must only read the current independent parameters, form deviations and evaluate the frozen penalty. There must be no new Jacobian calculation, SVD, geometry optimization, or summary file parsing in this evaluation.

If FFDevel provides analytic parameter gradients, implement the derivatives consistently: in scaled coordinates, L2 derivatives are \(2\alpha_i z_i/N_S\) or \(2V\operatorname{diag}(\alpha)V^Tz_S/N_S\); the spectral-floor analogue uses \(\lambda\) without \(N_S\). L1 uses the appropriate signed subgradient with a documented choice of zero at the kink. Apply the chain rule \(1/d_i\) and Eq. (18), respecting tied parameter mapping. If the existing optimizer uses numerical differentiation only, ensure finite-difference evaluations also see the same frozen snapshot.

## 7. SIA snapshot lifecycle and update policy

Refactor the existing SIA calculation/printing path, if necessary, into an in-memory data collection/analysis step and a report writer. Add a reusable snapshot/cache object containing at least:

- selected source and physical contributing block identities;
- active independent parameter IDs and SIA column mapping;
- snapshot parameter vector, reference point identity, and characteristic scales;
- geometry/evaluation identity and valid observation counts and masks by block;
- physical SIA matrices or sufficient full-precision information to construct Eqs. (2), (5) and (6);
- local block weights, rank tolerance and diagnostics;
- regularization basis, ISMs or singular values, weights, target floor, and selected parameter IDs;
- configuration and snapshot generation number, stage/run identifiers, and source summary event identity.

Avoid keeping large matrices longer than required. Both the writer and SIAReg must consume a consistent shared snapshot, not duplicate the expensive physical SIA calculation. The writer need not store every entry in a file. Where SIA is currently streamed or per-penalty, collect the required matrices before releasing them or reuse a numerically reliable equivalent factorization.

SIAReg calculation must not depend on textual printing being enabled. If enabled SIAReg needs a snapshot even when no summary is requested, compute the data-only SIA internally. Keep normal behavior unchanged if SIAReg is disabled. Preserve existing per-penalty SIA output flags and avoid unnecessary computation.

### 7.1 update initial (default)

1. Begin an FFOPT stage: finalize parameter activation, range mapping, penalty settings, data selection, and reference values.
2. At the actual initial stage geometry and parameters, perform the necessary physical evaluation without SIAReg, and obtain the same SIA result that the initial SIA summary uses (reuse an already available valid snapshot).
3. Build and freeze the SIAReg state; evaluate the complete objective at the initial parameters with the new penalty before invoking the optimizer.
4. Reuse the frozen state for all evaluations, runs, restarts, intermediate and final summaries in that stage. Later summaries are diagnostic only.
5. On entering another FFOPT stage, rebuild once for the new active set/configuration and training data; preserve prior reference values as specified in Section 3.1.

Use a common stage baseline before randomized CMA-ES starts so stochastic runs and their final objectives are compared with the same regularization. If an initial summary is generated separately for every randomized run, those later run-specific analyses must not implicitly reset the common stage snapshot in initial mode. Clearly label which initial event supplied the frozen snapshot.

### 7.2 update summary

Use the same SIA data at the same events at which FFDevel already generates SIA summaries (initial, intermediate, final, best, or other existing summary events). Do not add a separate periodic SIA schedule.

Distinguish producing a candidate snapshot from installing it into the objective. Updating SIAReg changes the objective function; it is not merely an output operation. A CMA-ES population, BOBYQA interpolation model/trust region, COBYLA model, gradient finite difference, convergence history or optimizer's stored best result cannot mix objective values obtained with different SIAReg generations.

Implement the following policy:

- Initial summary: initialize before the first optimizer evaluation exactly as for initial mode.
- Intermediate summary at a safe macro-iteration/restart boundary: create a new state from that SIA and activate it only with an explicit optimizer restart/reinitialization and fresh baseline evaluation. Do not change the penalty in the middle of an ongoing optimizer invocation.
- Intermediate summary inside an optimizer invocation: compute/cache a pending snapshot from that summary event, but continue using the old active snapshot until a safe boundary. If the current protocol has no safe boundary, preserve the current objective until it returns, then explicitly report whether/when the snapshot was activated. Do not present an uninstalled snapshot as the active state.
- Final/best summary: produce diagnostics from the latest SIA and record any pending snapshot; apply it only if another optimization epoch follows and the optimizer is initialized against the changed objective. Do not silently replace the penalty after the final objective has been accepted or reported as optimized.
- For independent stochastic trials used in one best-solution selection, use a common frozen objective for the comparable block of trials. Collect candidate updates from summaries if requested. Apply a chosen update at the next common optimization epoch, not to different trials within the same comparison batch. Define the candidate selection deterministically: use the last valid summary of the accepted/common baseline (e.g. the chosen best or representative solution), not the last arbitrary randomized trial. If the current driver cannot provide such a boundary, clearly report that the update is deferred and retain the stage snapshot. Do not alter the meaning of `bestsol mean`.

For a new generation, recompute the starting-point objective and clear obsolete optimizer histories, stored landscapes, stopping counters and best-score comparisons as necessary. If a stored set of candidates is still compared, reevaluate *all* of them with the same generation, using the same data/geometry evaluation policy. Never rank scores from different generations directly.

The simplest acceptable first implementation is to install updates only between existing optimizer invocations/comparable batches (without introducing arbitrary new optimizer restarts), storing selected summary candidates in memory. Document which events in each solver can actually activate a refresh. If a single continuous optimization must support mid-stage refreshes in the future, implement an outer restart loop explicitly rather than mutating the objective from a print routine.

With summary mode, if no otherwise configured summary event occurs after the mandatory initial calculation, the state stays frozen. This is expected.

### 7.3 State safety and invalidation

- Compute a snapshot for the same physical evaluation/mask used for its SIA report; do not inherit stale Jacobians or local RMS coefficients from another parameter vector.
- Snapshot initialization must not recursively invoke SIAReg before it exists. Separate physical evaluation from regularization evaluation or explicitly suppress only the uninitialized term on the preparation path.
- Do not use global mutable state shared unsafely by parallel evaluations. Install/cache snapshots at a serial synchronization point; evaluation is read-only.
- Invalidate on a changed parameter mapping, selected realm, active set, training dataset, source, scale definition, or relevant physical penalty settings. Rebuild before optimization using the new configuration. Never reuse stale dimensions or IDs.
- Distinguish intentional new snapshots from incomplete/failed SIA. If required observations/matrix data are unavailable, report the reason and fail initialization (or retain a prior compatible snapshot on a failed optional summary refresh, explicitly reporting that failure). Never silently turn off an enabled penalty. A legitimate rank-zero matrix is not the same as a failed calculation.
- If restart/checkpoint support preserves optimizer state, either serialize/restore the complete frozen SIAReg state and generation, or force a fresh optimizer initialization with a new compatible state. Do not mix an old optimizer history with a newly constructed objective.

## 8. Reporting and integration with existing SIA

Add the new penalty to the normal error summary and optimization logs, with both its raw and scaled/weighted contribution shown according to established FFDevel conventions. Include configuration values and whether the penalty is enabled, the active snapshot generation, origin (stage/run/event), and whether a newer candidate snapshot is pending or rejected.

For SIAReg summaries print:

- method, source, contributing penalty blocks, data weighting conventions, selected realm, context, number of active/selected/nuisance independent parameters, observation counts and excluded/failed points;
- reference mode, characteristic parameter scales and units, threshold mode, configured and effective thresholds, power/cap where relevant, weight and scale_fac;
- projected selected SIA rank, rank tolerance, and condition number before regularization;
- physical approximation used (e.g. fixed coordinates, omitted solvent derivatives), activation/defer reason, and warnings for rank-zero, inactive parameter selection or mixed units.

For ISM methods, print one row per selected independent parameter, following existing labels:

```text
ID Realm TI TJ TK TL PN  Reference Current Scale  L2Norm VIF ISM Alpha  RawContribution
```

Use scaled-coordinate norms and ISM calculated from B. If useful, show the incremental contribution beyond baseline (alpha - 1). The sum of row contributions must equal the raw penalty, including the normalization.

For SVD methods, print one row per mode:

```text
Mode Sigma RelSigma  DataSigma2  Alpha/Lambda  EffectiveIncrement  EffectiveSigma2  c  RawContribution
```

For svd-l2, the effective increment in the quadratic objective is \(g\alpha_j/N_S\); for spectral-floor it is \(g\lambda_j\). Show right-singular-vector components for weak/null modes using existing SIA conventions, with global parameter IDs and scaled-coordinate interpretation. Print each direction's contribution consistently, and warn if the spectrum or conditioning is dominated by native-unit differences.

For all four methods, add the effect to the existing separate regularization diagnostics along physical combined SIA modes (where supported). Use the same coordinate basis for step sizes and local increments or explicitly transform between native and scaled coordinates. For L1 away from a kink, symmetric local curvature can be zero despite a nonzero penalty. Do not mislabel L1 as additional Gaussian information. For diagonal/directional L2, any reported curvature must reflect actual weights, normalization, parameter scales, and selection. Leave physical SIA rank, VIF, correlations, ISM, singular values, and uncertainty estimates unchanged by the direct inclusion of the new prior. Optionally label a separate regularized curvature spectrum; never present it as experimental identifiability.

Explain that the regularizer can indirectly alter later SIA results by altering the optimized parameters or geometry; this is normal.

## 9. Implementation work sequence

1. Locate the penalty parser, penalty state and aggregator, existing L1/L2 implementation, independent parameter mapping, SIA residual Jacobian builders and combined analysis/output path, plus the outer FFOPT and stochastic run drivers. Confirm the current local information weighting conventions.
2. Add configuration, validation, defaults, help/example files and state structures for SIAReg. Keep disabled-state behavior backward compatible.
3. Expose data-only SIA results through a shared in-memory interface and keep existing summaries intact. Add the scaled-coordinate and optional nuisance-projection analysis.
4. Implement the four raw penalties as small testable routines. Add the standard weighted penalty contribution and derivative support where needed.
5. Implement stage initialization, fixed snapshot evaluation, summary event integration, pending updates, safe activation, invalidation, and comparison consistency. Never place objective mutation inside a report writer.
6. Extend the usual error and SIA summaries. Document methods, mathematical definitions and recommended configurations.
7. Add unit and integration/regression tests, run the available build/test suite, and report exact changes, test results, unsupported options and any remaining limitations.

## 10. Required tests and acceptance criteria

Use deterministic, analytically checkable small residual Jacobians in addition to an existing FFDevel real-data regression example.

| Test | Expected behavior |
|---|---|
| Disabled | Existing objective, parameter results and physical SIA are unchanged (within pre-existing numerical tolerances). |
| Orthogonal columns | ISM equals column norm; VIF = 1. |
| ISM adaptive weights | For B = diag(1, 0.01), relative threshold 0.1, power 2, cap 1000: alpha = (1, 100). Check L1 and L2 raw and weighted contributions. |
| Exact collinearity | For B = [1, 1], both independent sensitivities are zero. ISM methods cap both weights, whereas spectral-floor penalizes the difference mode only with a relative threshold below 1. Verify the supported sum mode is unchanged. |
| Zero column | Correct null detection, finite weights, no NaN/Inf in penalty. |
| Wide Jacobian | Complete right-null space retained; omitted thin-SVD null vectors must receive their proper weights. |
| Rank-zero matrix | ISM and svd-l2 use cap; spectral-floor relative warns and is zero; absolute floor is isotropic. |
| Near-null case | Stable behavior around rank tolerance and cap, no negative curvature, no overflow. |
| Nuisance compensation | For identical selected and unselected active sensitivity columns, projected B is zero, whereas selected-context B remains nonzero. Freezing the unselected parameter restores support in active context. |
| Spectral floor | For B = diag(2, 0.1), relative threshold 0.25: sigma^2 = (4, 0.01), lambda = (0, 0.24), and with g = 1 effective quadratic coefficients are (4, 0.25). With g = 0.5 they are (4, 0.13). |
| Degenerate singular values | Rotation/sign changes within equally weighted singular subspaces leave the objective invariant. |
| Ordinary L1/L2 limit | All alpha = 1 with native scales and zero reference reproduces existing L1/L2 for identical selection. |
| Parameter scales and units | Correct conversion for angle_a0 and other angle-valued scales; chain rule and invariance under consistent changes of units. |
| Standard weighting | Vary weight and scale_fac independently. Check Eq. (18), including zero weight; no hidden second scaling or extra factor of 1/2. |
| Reference | Both references behave as defined; summary refresh does not change initial references; nonzero reference changes deviations but not sensitivity. |
| Ties and selection | Tied parameters contribute once, stable ID remapping works, empty set is zero, missing required columns are explicitly diagnosed. |
| Data-only isolation | Enabling legacy L1/L2 or SIAReg at unchanged parameters/geometry does not alter physical SIA matrices, rank or ISM. |
| Initialization | Initial summary and active snapshot use the same physical evaluation and Jacobian. SIAReg works without text summaries. |
| Update initial | Count SIAReg preparations; one compatible snapshot per stage, not one per objective evaluation or randomized run; intermediate/final reports do not mutate it. |
| Update summary | Pending refresh is derived from the exact event SIA; no change during an optimizer invocation; safe activation triggers baseline reevaluation; final-only pending update does not alter accepted result. |
| CMA-ES | All population members and all stochastic candidates being ranked use the same state generation. Scores from different generations are not compared. |
| Failed geometry/SIA | Report observation masks and failures; no incomplete snapshot is installed and no recursive evaluation or silent disablement occurs. |
| Numerical derivative | Compare analytic derivative, where implemented, with finite differences at a fixed snapshot and away from L1 kinks. |
| Real regression | Fit a small phosphate/diphosphate torsion-amplitude dataset; compare baseline, L1/L2, all four SIAReg variants; verify finite results, weighted contributions, snapshot origin and physical SIA consistency. |

## 11. Suggested initial production tests

For a torsion-only optimization using the combined physical penalties:

```text
{FFERROR}
[siareg]
enabled         on
summary         on
method          spectral-floor
source          combined
onlyffopt       on
realm           dih_v
reference       zero
context         active
parameter_scale native
threshold_mode   relative
threshold        0.10
update          initial
scale_fac       1.0
weight          1.0
```

For a parameter-wise comparison:

```text
{FFERROR}
[siareg]
enabled         on
summary         on
method          ism-l1
source          combined
onlyffopt       on
realm           dih_v
reference       zero
context         active
parameter_scale native
threshold_mode   relative
threshold        0.10
power           2.0
max_factor      1000.0
update          initial
scale_fac       1.0
weight          0.02
```

Change method to `ism-l2` or `svd-l2` to test the corresponding quadratic variants. These values are illustrative starting points, not universally calibrated defaults. Sweep threshold (e.g. 0.01, 0.03, 0.1) and weight using held-out data or physically meaningful checks. In an adaptive ISM/SVD fit, the numerical penalty weight needed depends on parameter scaling and the baseline L1/L2 strength. The spectral-floor case has the special unit-weight interpretation in Eq. (20).

Initially disable existing L1/L2 to isolate SIAReg's effect; subsequently test whether ordinary regularization is useful in addition. When comparing runs with different adaptive snapshots or penalty configurations, report physical data penalties separately from the changed total objective.

For a joint phosphate fit, compare `context active` with `context selected`. A Fourier amplitude whose energy-only ISM is large in a torsion-only fit can have much smaller independent support when bond and angle parameters are also active. Verify that the new penalty senses this compensation and that a well-supported shared combination is not unnecessarily suppressed by the spectral-floor method.

## 12. Deliverables

- Working `[siareg]` implementation integrated into FFDevel.
- User documentation and example control blocks for the four methods and both update policies.
- Test code and regression cases as described above.
- A concise implementation report identifying the modified modules, source/weighting conventions confirmed, exact refresh boundaries for each optimizer, and the outcome of build/tests.

Do not claim that unsupported parameters become experimentally identifiable merely because their fitted values are stabilized. SIAReg is a data-informed prior that controls weakly supported degrees of freedom.
