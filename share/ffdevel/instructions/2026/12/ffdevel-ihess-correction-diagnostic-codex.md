# FFDevel: optional geometric correction diagnostics for ihess

## 1. Objective and scope

Implement an **optional, report-only diagnostic** of the gradient-dependent geometric correction to the internal-coordinate Hessian. This is intended to establish whether the correction materially affects the apparent QM/MM bond and angle stiffness mismatch, particularly for constrained diphosphate training structures.

Do not change the quantities used for parameter optimisation, the optimisation pipeline, the existing SIA residuals, or the default output. Do not introduce a corrected optimisation penalty in this task.

Reference implementation: FFDevel branch `1.0`, reviewed at revision `e6d473d` (28 December 2026). Work against the actual checked-out revision. Read repository `AGENTS.md` before editing, follow local style and physical-unit conventions, preserve existing interfaces and licence headers, and verify any renamed symbols or paths.

Relevant files and routines in the reviewed revision:

- `src/lib/ffdevel/parameters/errors/energy/ihess.f90`: `TypeEFTIHess`, control parsing, point summary and SIA.
- `src/lib/ffdevel/forcefield/hessian_utils.f90`: `ffdev_hessian_calc_trg_ihess`, `ffdev_hessian_calc_ihess`, `ffdev_hessian_project_parts`, bond and angle summaries.
- `src/lib/ffdevel/forcefield/jacobian.f90`: `ffdev_jacobian_calc_all`, `ffdev_jacobian_inverse`, `ffdev_jacobian_get_ihess`, `ffdev_jacobian_cv_column`, `ffdev_jacobian_cv_basis`.
- `src/lib/ffdevel/forcefield/hessian.f90`: analytical physical Cartesian Hessian and gradient.
- Existing `ihess` regressions under `share/ffdevel/tests/02.regressions/ffoptimize/`.

Before coding, trace the target gradient loader, validity flags, coordinate lifecycle, constraint metadata and summary scheduling in the current repository. Do not assume a zero-initialised gradient is a loaded QM gradient.

## 2. Mathematical formulation

Use FFDevel's existing Jacobian convention. For Cartesian coordinates **x** and the full list of redundant internal coordinates **q** (bonds, angles, proper dihedrals),

$$
J_{i\alpha}=\frac{\partial q_\alpha}{\partial x_i},
\qquad \mathbf J\in\mathbb R^{3N\times M},
\qquad \mathbf I=\mathbf J^+
\tag{1}
$$

where '+' denotes the Moore–Penrose pseudoinverse. Reuse the current SVD and its existing cutoff convention for the full topology Jacobian. Do not silently rescale coordinate columns or change the pseudoinverse used by the legacy penalty. This convention mixes lengths and angles in their native units; results are therefore convention-dependent for redundant coordinates.

The current uncorrected internal Hessian is

$$
\mathbf H^{(0)}_q=\mathbf I\mathbf H_x\mathbf I^T .
\tag{2}
$$

The Cartesian-to-internal-coordinate Hessian chain rule contains a gradient-dependent geometric term:

$$
\mathbf H_x=\mathbf J\mathbf H_q\mathbf J^T+\mathbf C,
\qquad
C_{ij}=\sum_{\alpha=1}^M g^{(q)}_\alpha
\frac{\partial^2 q_\alpha}{\partial x_i\partial x_j}.
\tag{3}
$$

For redundant coordinates, the representation of the internal gradient and Hessian is not unique. The following two correction modes use explicitly different conventions. Neither should be presented as a uniquely determined primitive-coordinate force constant.

### 2.1. Full-topology correction

Use the minimum-norm representation in the existing native-unit coordinate convention:

$$
\mathbf g_q=\mathbf I\mathbf g_x .
\tag{4}
$$

Construct the correction with Eq. (3), keeping the coefficients in Eq. (4) fixed at the base geometry. The corrected projected representation is

$$
\mathbf H_q^{(c)}=\mathbf I(\mathbf H_x-\mathbf C)\mathbf I^T.
\tag{5}
$$

The coordinate reconstruction residual is

$$
\mathbf r_g=\mathbf g_x-\mathbf J\mathbf g_q.
\tag{6}
$$

Report its absolute norm and relative norm. A significant residual means the selected internal coordinates do not represent the Cartesian gradient sufficiently well; report a warning and identify the result as approximate. Do not hide rank deficiencies.

### 2.2. Constraint-based correction

For the constraints active when the geometry was generated, use the actual constraint coordinates and atom ordering. For constraints c(x)=q_c(x)-q_c,target=0, construct their unnormalised Jacobian J_c using the same signed internal-coordinate definitions as the optimiser:

$$
(J_c)_{i\beta}=\frac{\partial c_\beta}{\partial x_i}.
\tag{7}
$$

With the Lagrangian convention L=E+lambda^T c, at a converged constrained stationary point,

$$
\mathbf g_x+\mathbf J_c\boldsymbol\lambda=\mathbf 0,
\qquad
\boldsymbol\lambda=-\mathbf J_c^+\mathbf g_x.
\tag{8}
$$

Compute the multipliers by SVD, including rank detection, rather than inverting normal equations. Use the original unnormalised CV columns; an orthonormal constraint basis alone cannot supply physically meaningful multipliers for Eq. (9). Do not use the instantaneous gradient of an artificial harmonic restraint as a substitute for the physical gradient.

Define the correction with the same subtraction convention as the full mode:

$$
\mathbf C_c=-\sum_{\beta=1}^{N_c}
\lambda_\beta\nabla_x^2c_\beta,
\qquad
\mathbf H_q^{(c)}=\mathbf I(\mathbf H_x-\mathbf C_c)\mathbf I^T.
\tag{9}
$$

Report the stationarity residual

$$
\mathbf r_c=\mathbf g_x+\mathbf J_c\boldsymbol\lambda,
\qquad
\eta_c=\frac{\|\mathbf r_c\|_2}{\|\mathbf g_x\|_2}.
\tag{10}
$$

For negligible gradient norms, report the absolute residual and mark the relative measure as not applicable (avoid division by zero). Use the same convention for Eq. (6).

The constraint-based mode is physically motivated at constrained stationary points. At a nonstationary structure, it removes only the part associated with the constraint-normal gradient, not the entire geometric correction. Mark this case clearly. For linearly dependent constraints use the minimum-norm multiplier convention, print numerical rank and warn that individual multipliers are not unique. Reject degenerate or undefined CVs rather than silently accepting a nonfinite result.

Never assume all RST records imply exact constraints: inspect the geometry optimisation mode and target provenance. If constraint metadata describes only intended scan coordinates and its actual use in the QM calculation is unknown, report that constraint provenance is unverified. For restrained rather than exactly constrained geometries, the residual and label must reflect the approximate nature of the interpretation. Strong harmonic restraints may give a small residual even at a finite displacement from their reference values.

The full and constraint corrections generally differ in a redundant internal-coordinate basis. Do not require them to agree. Equation (9) is a projection of the Lagrangian Hessian using the *existing* internal-coordinate inverse Jacobian, not the Hessian restricted to the tangent space of the constraint manifold. The latter is not requested.

### 2.3. Quantities to report

For a single projected diagonal element, define

$$
h_i^{(0)}=(\mathbf H_q^{(0)})_{ii},
\qquad
d_i=(\mathbf I\mathbf C\mathbf I^T)_{ii},
\qquad
h_i^{(c)}=h_i^{(0)}-d_i.
\tag{11}
$$

In constraint mode substitute C_c for C. Correction d_i is signed and may be positive or negative. Do not take its absolute value before subtraction.

Use separate base geometries, Cartesian Hessians, physical gradients and Jacobians for the QM and MM sides. For matched topology coordinates, define

$$
\begin{aligned}
\Delta_i^{(0)}&=h_{i,\rm MM}^{(0)}-h_{i,\rm QM}^{(0)},\\
\Delta_i^{(c)}&=h_{i,\rm MM}^{(c)}-h_{i,\rm QM}^{(c)},\\
\Delta d_i&=d_{i,\rm MM}-d_{i,\rm QM},\\
\Delta_i^{(c)}&=\Delta_i^{(0)}-\Delta d_i.
\end{aligned}
\tag{12}
$$

The last identity is a useful diagnostic consistency check. Differences between QM and MM geometries remain a separate physical source of curvature differences.

## 3. User interface and backward compatibility

Add an optional key in the existing ihess error-item control block:

```text
correction_diagnostic none
```

Allowed values:

| Value | Behaviour |
|---|---|
| none | Default; legacy behaviour and output |
| full | Report the full-topology gradient correction |
| constraints | Report the constraint-based correction |
| both | Report the two representations separately |

Use the current FFDevel input grammar and error-item parsing conventions; the line above is a proposed key/value, not a new block syntax. Reject unknown values with the normal control-file error mechanism. Store the mode per error item, not as a global switch. Print the selected mode in the control summary when requested, preserving existing default report formatting where possible.

Activate the calculation only when an ihess point summary is actually requested and printed, not on each objective evaluation. Respect the current selected target sets, geometry eligibility, realm (bond_k or angle_k), onlyffopt filtering and point-weight/output selection conventions. Do not remove fixed/torsion-constrained structures from existing penalty processing.

Do not overwrite `geo%trg_ihess_bonds`, `geo%trg_ihess_angles`, `geo%ihess_bonds`, `geo%ihess_angles`, the Cartesian Hessian or gradients. Use temporary diagnostic arrays or explicitly separated diagnostic fields. Do not change the existing error, weights, legacy decomposition, optimiser, SIA or geometry optimisation. No persistent input PTS format change is requested.

## 4. Data availability and geometry consistency

For each side independently:

- Verify coordinates, Cartesian Hessian and **physical Cartesian energy gradient** all correspond to the same geometry and Hamiltonian. Gradients are derivatives of energy, not forces; if the input stores forces, use the existing conversion/sign convention.
- Verify that the QM gradient was actually loaded. If absent, print `N/A (QM gradient not available)` for that side; a legitimate loaded zero gradient is different from an absent gradient.
- Confirm appropriate gradient allocation and validity for MM. The analytical Hessian driver computes a physical Cartesian gradient in the reviewed code. If a valid gradient is not available at summary time, calculate it using the existing physical gradient driver on a private scratch geometry at exactly the coordinates of the MM Hessian. Do not mutate the optimisation state or allow restraint forces into the physical gradient.
- If the origin of the Hessian or gradient indicates added artificial restraint contributions, do not mix it with an unrestrained counterpart. Remove such contributions only when the exact provenance and formula are available; otherwise mark the result unavailable.
- The constraint-based diagnostic requires active, matching CV definitions for each geometry. Use target coordinates for QM and model coordinates for MM when constructing respective CV columns, including periodic torsion conventions. If no verified constraint metadata is available on one side, report that side as unavailable or explicitly label an approximate analysis of the available scan CVs; do not silently substitute the full correction.
- If verified metadata confirms an unconstrained structure at a stationary point, the constraint correction is zero. At an unconstrained nonstationary geometry, report constraint-mode as not applicable.
- Handle rank deficiency, undefined/near-linear angles and torsions, missing Hessians, zero weights and empty topology selections safely. Do not silently replace unavailable values with zero.
- If one side is missing, still report available information on the other side. Corrected pairwise differences and their aggregate statistics require paired valid values.

## 5. Implementation strategy

### 5.1. Reusable lower-level helper

In the Jacobian/force-field utilities, introduce a small reusable routine for calculating signed diagonal elements of I C I^T. Suggested interface (adapt to repository conventions):

- base Cartesian coordinates;
- existing inverse Jacobian;
- coordinate selection (full topology or individual CV records);
- fixed coefficients (g_q in full mode, -lambda in constraint mode);
- indices of the requested internal Hessian diagonal entries;
- resulting correction diagonals and validity/status.

Reuse `ffdev_jacobian_calc_all`, `ffdev_jacobian_cv_column`, and `ffdev_jacobian_inverse`. Ensure all flattening/reshaping matches the existing Fortran atom-major Cartesian layout (three coordinate components per atom). Ensure the order of topology coordinates agrees with the existing raw Hessian projection.

Prefer an existing verified analytical second derivative of an internal coordinate where one exists. Do not confuse the Hessian of a force-field energy term with the Hessian of its coordinate; the energy Hessian includes both first-derivative and second-derivative contributions.

For an initial diagnostic, numerical differentiation of the existing analytical coordinate gradients is acceptable and simpler. The diagnostic should not require finite differences of energy or recomputation of QM Hessians.

### 5.2. Efficient numerical version: directional derivatives

For selected row i of I, let v_i = I^T e_i. Define

$$
\mathbf a(\mathbf x)=\mathbf J(\mathbf x)\mathbf g_q
\quad\text{or}\quad
\mathbf a(\mathbf x)=-\mathbf J_c(\mathbf x)\boldsymbol\lambda,
\tag{13}
$$

where all coefficients are calculated once at the base geometry and held fixed during differentiation.

Then

$$
d_i=\mathbf v_i^T\mathbf C\mathbf v_i
\simeq
\mathbf v_i^T
\frac{\mathbf a(\mathbf x+t\mathbf v_i)-
      \mathbf a(\mathbf x-t\mathbf v_i)}{2t}.
\tag{14}
$$

Scale t so the maximum absolute Cartesian displacement is a specified small value:

$$
t=\frac{h}{\max_j |v_{i,j}|}.
\tag{15}
$$

Handle zero/negligible rows without division by zero and report a zero projected correction only if the row is genuinely zero. Use h=1e-4 Å initially; expose it as a clearly documented positive internal constant or optional diagnostic step-size key if appropriate. Validate convergence using h/2 and 2h. If helpful, reuse FFDevel's existing five-point differentiation infrastructure; keep the two-point central formula as a reference and document the scheme actually used.

Do not recompute the pseudoinverse, internal gradients, Lagrange multipliers, force-field parameters, or optimise the geometry at displaced points. This differentiates the internal-coordinate Jacobian, not an already transformed Hessian or a gradient projection with geometry-dependent coefficients.

Use private coordinates for displaced structures. Evaluate periodic torsion derivatives using the existing signed analytical derivative, not wrapped angle differences. Detect undefined CVs at either displaced point. An alternative implementation can assemble the symmetric Cartesian C from numerical Jacobian derivatives and project it once; both implementations should agree within tolerance.

The directional implementation avoids holding a 3N x 3N x M array of second derivatives and only computes the required diagonals. It is not necessary to calculate the complete corrected internal Hessian.

### 5.3. Summary-level integration

Compute the diagnostics from the existing summary path (`ffdev_err_ihess_summary` and Hessian utilities). Leave `ffdev_jacobian_get_ihess` and its callers' default behaviour unchanged. Prefer using one common routine for QM and MM sides. Avoid duplicate expensive work when both bond and angle item summaries request identical diagnostics, but do not cache results without a reliable geometry/gradient/parameter validity key. Recomputing once per requested summary is acceptable.

Legacy Hii decomposition must remain uncorrected and explicitly labelled as such if shown alongside the corrected diagnostics. Do not attempt to decompose the geometric correction per energy term in this task; doing so would also require individual energy gradients. Do not introduce correction derivatives into SIA in this diagnostic-only task.

## 6. Output specification

Print a separate table after each relevant legacy ihess summary, for each selected correction mode. Include enough existing atom labels, indices and parameter/type identifiers to match rows with the regular table. Do not replace or reinterpret the original K(target)/K(model) columns.

Suggested layout (illustrative values only):

```text
Internal Hessian geometric correction (diagnostic only)
Realm: angle_k    Mode: full
Units: kcal/mol/rad^2
QM: |g|=... |g-J*gq|=... rel=... rank=... status=...
MM: |g|=... |g-J*gq|=... rel=... rank=... status=...
Finite difference Cartesian step: 1.0E-04 Angstrom

 Index  ...       H(QM)      C(QM)     Hc(QM)      H(MM)      C(MM)     Hc(MM)       Delta      DeltaC       CorrD
     1  ...      85.000      4.000     81.000      91.000      9.000     82.000       6.000       1.000       5.000
```

Definitions: C(QM/MM) is the projected diagonal correction d_i, Hc is H-C, Delta is the raw MM-QM difference, DeltaC is the corrected MM-QM difference, and CorrD is the MM-QM difference of the correction (Delta d). DeltaC = Delta - CorrD. Use signed numbers, consistent fixed-width formatting and explicit N/A for unavailable entries. Consider scientific notation for large/small values. Do not mix bond and angle stiffnesses in one RMS statistic.

For constraint mode print the number of CVs, rank, CV definitions, physical multipliers (units of kcal/mol/Å for bond constraints or kcal/mol/rad for angular constraints), constraint stationarity residual, and available provenance/status. Print tolerances and numerical step size. For the full mode print the full coordinate count/rank; relative residuals are dimensionless. Use a documented gradient-norm threshold for the zero-gradient case and a separate relative/absolute residual warning tolerance; these are diagnostics, not acceptance thresholds for optimisation.

For each realm/mode report the count of eligible observations, number of paired valid corrected observations, raw RMSE on those same observations, corrected RMSE and RMS correction difference. Use existing per-point weights, repeated for each selected coordinate, if aggregating across points. For paired-valid set V:

$$
\operatorname{RMSE}^{(s)}=
\sqrt{\frac{\sum_{i\in V} w_i(\Delta_i^{(s)})^2}
{\sum_{i\in V} w_i}},\qquad s\in\{0,c\}.
\tag{16}
$$

Compute RMS correction difference in the same manner with Delta d. Optionally add maximum absolute correction and correction difference, with coordinate identifiers. Do not include an unavailable corrected entry as a zero residual. If no valid observations exist, print N/A instead of 0. Keep existing uncorrected global penalty reporting untouched.

For weighted multi-point summaries, document that the raw RMSE for the paired-valid subset may differ from the original penalty if some gradients are missing. The diagnostic must not apply penalty-scale weights again or change original objective normalisation.

## 7. Physical units

Follow AGENTS.md: internal energy kcal/mol, distance Å, angle rad. Convert user-facing geometry angle values to degrees using existing conventions where applicable, but **do not** convert angular derivative quantities into degrees. Both raw and corrected diagonal Hessians, and the correction, have units kcal/mol/Å^2 for bonds and kcal/mol/rad^2 for angles. Cartesian gradient and Hessian have units kcal/mol/Å and kcal/mol/Å^2. The correction C in Cartesian space has the same units as H_x.

## 8. Required tests

Add tests using the repository regression framework. Test both independent numerical mathematics and integration behaviour. Do not use real training data as the only test.

1. **Default compatibility:** run existing ihess tests with no new key; compare penalties, raw summaries, geometry and SIA. No diagnostic calculations or new tables appear. Compare none vs enabled modes on the identical input and verify the optimisation objective, raw arrays and SIA are numerically identical (allow only explicitly documented pre-existing nondeterminism). Exercise both realms and onlyffopt.
2. **Stationary limit:** supply an actually loaded zero gradient at a well-defined structure, verify zero correction, equality of raw/corrected diagonals and safe handling of a zero residual denominator.
3. **Manufactured nonstationary PES:** choose a noncollinear three- or four-atom structure with a complete independent internal coordinate set (e.g. two bond lengths and an angle for three atoms), and a known energy function of these coordinates with nonzero internal gradient. Build a reference Cartesian Hessian independently (analytical chain rule or converged finite differences of the actual energy gradient). Verify Eq. (5) recovers the known Hessian in independent coordinates. For a redundant topology, instead compare with the projected reference in the same minimum-norm convention; do not demand recovery of an arbitrary redundant Hessian. Ensure case chosen has a nonzero correction and exercise both positive and negative signs.
4. **Constraint sign and reconstruction:** use a manufactured energy with a known constrained stationary point and nonzero constraint force, for example E=a*c(x)+0.5*k*q(x)^2 with q=0 at the base point and c=0. Use a nonlinear angle or torsion CV and select a projected direction for which its second derivative is nonzero. Verify lambda=-a in the independent one-CV case, correction sign in Eq. (9), near-zero constraint residual and expected corrected projection. Include a nonstationary example with a gradient component outside the constraint span; ensure a warning/status is printed.
5. **Direction formula:** independently construct C by numerical differences of coordinate gradients at Cartesian basis displacements (with fixed coefficients) and compare diagonal projection against Eq. (14). Test h, h/2 and 2h; set tolerances consistent with observed finite-difference convergence, e.g. relative 1e-5 and absolute 1e-6 in the appropriate projected units for well-conditioned fixtures. Check a torsion near the periodic branch cut.
6. **Geometry dependence:** use two deliberately different but similar QM/MM geometries; compare with independent per-geometry references and verify Eq. (12). Test rotation/translation invariance of the results when the geometry, gradient and Hessian are consistently transformed.
7. **Missing and invalid data:** missing QM gradient vs loaded zero; absent constraints; duplicate CVs; near-degenerate CV; incorrect coordinate/Hessian dimensions; ensure no fabricated zero, NaN, crash or unnoticed fallback. Verify constraint provenance/warnings and rank information.
8. **Weighting and filtering:** with multiple points and distinct weights, one unavailable QM gradient, and a mix of active/inactive FF types, verify the expected paired-observation counts and Eq. (16). Ensure enabling both modes produces two distinguishable diagnostics without changing the existing result.
9. **State preservation:** verify summary computations do not change coordinates, raw Cartesian Hessians/gradients, cached uncorrected Hessian values, energies, restraints, topology parameters or results of subsequent objective evaluations. Repeated diagnostics with unchanged input should be deterministic.
10. **Optional application test:** if existing diphosphate points with QM Hessians and matching QM gradients are available, report results for P–OS–P, O2–P–O2, and other bond/angle types across constrained and unconstrained structures. Do not retune FF parameters.

Use the current repository build and test commands; add new regression cases to the normal test registration. Include a short description of the numerical tolerances and why they are appropriate.

## 9. Acceptance criteria and deliverables

- Existing ihess computations, penalties, decomposition, SIA, default control files and regression outputs remain compatible.
- Optional diagnostic supports full and constraint-based corrections, with clearly distinguished models, without changing the objective.
- Independent QM/MM representations and physical gradients are used correctly; missing input and ill-defined/nonstationary constraints are reported.
- Output exposes signed corrections and both corrected and original residuals with consistent ordering, units and selection.
- Tests verify the sign, nonzero correction, stationary limit, numerical differentiation, weighting and state preservation.
- Add a concise user-manual entry documenting input options, output semantics, assumptions, and limitations; include a comment in the implementation explaining why it is diagnostics-only.
- Report files changed, test commands and results, any unavailable gradients or unsupported constraint metadata, and any implementation choices that differ from this specification.

Do not implement active corrected-Hessian fitting, corrected SIA, per-term correction decomposition, or tangent-space constrained vibrational analysis in this change. Those are separate future tasks after evaluating the observed diagnostic magnitudes.
