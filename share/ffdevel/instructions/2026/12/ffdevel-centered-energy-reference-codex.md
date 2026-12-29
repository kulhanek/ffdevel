# FFDevel: explicit and centered energy reference states

## 1. Objective

Extend the existing `[energy]` penalty with a selectable reference-energy strategy:

- `explicit` (strategy A): preserve the current explicit reference-system implementation.
- `centered` (strategy C): align the QM and MM energy surfaces using the analytically optimal weighted energy offset, separately for each target set.

The centered strategy must use the actual effective weights and eligible observations of the energy penalty. It must not introduce an additional optimizable parameter.

Add a per-set energy summary for both strategies. Ensure consistency between the objective function, individual summaries and sensitivity and identifiability analysis (SIA).

The specification is based on FFDevel commit `6e7791f` (simplified L1 and L2 regularisations). Inspect the current repository and adapt to any subsequent changes before implementing. Follow the repository's `AGENTS.md`, preserve existing conventions, and keep the changes focused.

## 2. User interface

Add the following keyword to the `[energy]` section:

```ini
[energy]
enabled     on
summary     on
scale       abs
reference   centered
mode        weis
weight      1.0
scale_fac   1.0
```

Allowed values:

| Value | Meaning |
| --- | --- |
| `explicit` | Existing reference-based energy penalty (default). |
| `centered` | Weighted ensemble alignment with one analytically computed offset per target set. |

Requirements:

- Default to `explicit` when the keyword is absent.
- Print the selected reference state in the control-file summary, including the default indication according to existing conventions.
- Reject unknown values with a diagnostic listing the supported values.
- Support `centered` only with `scale = abs`. Reject `centered` combined with `rel` or `log` (or their actual repository spellings) at input validation, even in summary-only use.
- Do not change the existing meaning of `scale`, `mode`, `weight`, `scale_fac`, `wmode`, `wreference`, `temperature`, `maxene`, `minfilter`, `minvalue`, `maxfilter`, `maxvalue`, `sets`, `onlyffopt` or SIA controls.
- `reference` controls alignment of QM and MM energies. `wreference` controls the energy origin used in calculating weights and cutoffs. The two options must remain independent.
- Do not add a selectable grouping scheme, unweighted centering option, low-energy reference ensemble, or optimizable offset in this implementation. Uniform centering is already obtained by using uniform effective weights.

## 3. Mathematical definition

Let the index $s$ identify a selected non-reference target set, and $k$ identify a geometry in the set. Let $I_s$ be the set of eligible energy observations with strictly positive effective weight.

Use the current stored MM and target energies, denoted by $E_{sk}^{\mathrm{MM}}(\mathbf p)$ and $E_{sk}^{\mathrm{QM}}$. These may already be expressed relative to explicit reference systems or a fixed target-energy origin.

Define the energy difference:

$$
d_{sk}(\mathbf p)=E_{sk}^{\mathrm{MM}}(\mathbf p)-E_{sk}^{\mathrm{QM}}.
\tag{1}
$$

The effective weight must be the value returned by the existing point-weight machinery, not a separately reconstructed weight. Define:

$$
\Omega_s=\sum_{k\in I_s}w_{sk},
\qquad
\Omega_E=\sum_s\Omega_s.
\tag{2}
$$

### 3.1 Explicit reference

Preserve the current residual for the absolute scale:

$$
r_{sk}^{\mathrm{explicit}}=d_{sk}.
\tag{3}
$$

The current target-set machinery already subtracts the appropriate explicit reference energies. Do not subtract these energies again. Preserve the existing relative and logarithmic scale implementations and their eligibility conditions.

### 3.2 Centered reference

For each set with $\Omega_s>0$, calculate the offset:

$$
\boxed{
c_s(\mathbf p)=\frac{\sum_{k\in I_s}w_{sk}d_{sk}(\mathbf p)}{\Omega_s}.
}
\tag{4}
$$

The residual is:

$$
\boxed{
r_{sk}^{\mathrm{centered}}(\mathbf p)=d_{sk}(\mathbf p)-c_s(\mathbf p).
}
\tag{5}
$$

The sign convention is MM minus QM, with the offset subtracted from the MM side.

Equivalently, the offset is the difference of the independently weighted QM and MM energy means:

$$
c_s=\overline E_s^{\mathrm{MM}}-\overline E_s^{\mathrm{QM}}.
\tag{6}
$$

This is the unique minimizer of the weighted squared error with respect to a constant energy offset when $\Omega_s>0$. It is also optimal for the corresponding RMSE.

Compute the offset anew for every evaluation (including after geometry reoptimization). Do not cache it across changing force-field parameters. Do not add it to the parameter vector, topology, parameter identities, bounds or regularization machinery.

### 3.3 Aggregation and scaling

For either reference strategy, preserve global pooling of point weights:

$$
R_{E,s}=\sqrt{\frac{\sum_{k\in I_s}w_{sk}r_{sk}^2}{\Omega_s}}.
\tag{7}
$$

$$
\boxed{
R_E=\sqrt{\frac{\sum_s\sum_{k\in I_s}w_{sk}r_{sk}^2}{\Omega_E}}.
}
\tag{8}
$$

Do not replace this with an arithmetic mean of per-set RMSEs or give each set an equal total weight.

Store the unscaled global RMSE in `RepValue`. Use the existing general error aggregation machinery unchanged. In particular:

$$
P_E=\begin{cases}
W_E R_E/s_E, & \texttt{weis},\\
W_E R_E^2/s_E^2, & \text{existing squared mode}.
\end{cases}
\tag{9}
$$

Here $W_E$ is `weight` and $s_E$ is `scale_fac`. Do not apply either quantity a second time within the energy-specific implementation.

## 4. Observation selection and reference compatibility

Use one common eligibility path for the penalty, summary and SIA:

1. Respect `is_set_selected` and skip sets marked `isref`.
2. In `explicit` mode, preserve the current requirement that `nrefs >= 1`.
3. In `centered` mode, permit sets without explicit references.
4. Use the existing `energy_observation` logic for loaded energies, geometry-optimization status, filters and scale-domain checks.
5. Obtain weights using `err_item%get_pts_weight(s,k)`. Zero-weight points are excluded from all sums, counts and sensitivity rows. Do not accept negative or nonfinite effective weights in the centered implementation.
6. Apply all eligibility decisions before computing the offset. Use exactly the same observations for the two calculation passes and the SIA mean.

If a centered target set already has explicit references, allow it. Any common additive reference subtraction cancels analytically during centering, provided the eligible observations and weights are unchanged. Existing explicit-reference sets can still serve other penalties; do not remove or redefine them globally.

Keep target energy filters and weight preparation operating on the existing stored target energies, not on centered energies. Consequently, changing an input energy origin may affect absolute cutoffs or weighting schemes: reference-shift invariance applies when weights and eligibility are held fixed. Advise using `wreference = set_min` and relative-to-minimum cutoffs where origin-invariant weighting is desired. Do not silently reinterpret existing filters.

Handle empty sets without division by zero. A set with exactly one eligible point has zero centered residual and no energy-shape sensitivity; include its weight in the global normalization as specified in Equation (8), and report this clearly. If no eligible observations exist globally, preserve the existing zero-RMSE behavior and report that no observations are available.

## 5. Implementation guidance

Primary source file:

```text
src/lib/ffdevel/parameters/errors/energy/energy.f90
```

Review these related files as needed:

```text
src/lib/ffdevel/parameters/errors/errors_dat.f90
src/lib/ffdevel/parameters/errors/errors.f90
src/lib/ffdevel/parameters/errors/sia_core.f90
src/lib/ffdevel/parameters/targetset.f90
src/lib/ffdevel/parameters/targetset_control.f90
src/bin/siapoints/siapoints.f90
```

### 5.1 Control and calculation

- Extend `TypeEFTEnergy` with a reference-mode field and named constants (follow existing enumeration/control-reader conventions).
- Initialize the mode in `ffdev_err_energy_init` and parse/validate it in `ffdev_err_energy_ctrl`.
- Extend `ffdev_err_energy_error`, factoring the observation selection and per-set offset/statistics calculation into appropriately documented private helpers.
- Preserve the existing explicit computational path and its numerical behavior.
- For centered calculations use a stable two-pass method: calculate the weighted offset, then calculate centered residuals and accumulate squared residuals. Avoid evaluating the variance as the difference of two large squared moments.
- For improved numerical stability, one may anchor the calculation to the first eligible difference $d_{s0}$ (or a suitable positive-weight point), compute the weighted mean of $d_{sk}-d_{s0}$, then calculate the centered residual from these shifted differences. Report the full offset reconstructed by adding the anchor.
- Use `real(DEVDP)` throughout. Avoid any new implicit unit conversions. The offset and energy RMSE use kcal/mol.
- Keep complexity linear in the number of geometries. Do not construct all pairwise differences.
- Do not change `geo%total_ene`, `geo%trg_energy`, component energies, gradients, Hessians, reference topologies, or stored weights to implement center alignment. Centering belongs to the individual energy penalty, which may have its own set selection and weighting.
- Do not change other penalties (including MUE, charge-related terms, gradients, Hessians, L1 or L2).

### 5.2 Per-set summary

Extend `ffdev_err_energy_summary`, preserving the existing explicit detailed output and overall RMSE reporting.

Print the chosen reference mode and a new per-set table whenever the energy summary is requested. For example:

```text
# Energy reference mode: centered
# Per-set energy errors
# OFFSET and RMSE in the active energy scale; offset is in kcal/mol
#
# SET   NPTS       SUM(W)       OFFSET         RMSE
# --- ------ ------------ ------------ ------------
    1    640   640.000000     ...          ...
    2    128    94.250000     ...          ...
# --- ------ ------------ ------------ ------------
# ALL    768   734.250000          N/A     ...
```

Use a consistent fixed-width layout with sufficient precision and range. The table contains:

- `SET`: global target-set index (not an index within a filtered list).
- `NPTS`: number of eligible points with positive effective weight.
- `SUM(W)`: sum of effective weights for that set.
- `OFFSET`: $c_s$ for centered mode. This is the correction relative to stored energy origins, **not necessarily the offset between raw electronic and MM energies**. In explicit mode print zero (no additional alignment was applied) or a documented N/A; use one convention consistently. Print N/A for empty sets and for the global row.
- `RMSE`: the unscaled per-set RMSE in the active energy scale (kcal/mol for abs; dimensionless for relative/log). Print N/A for empty sets; the global row agrees with `RepValue` for the same evaluation.

Where feasible, include selected set names or a set-index/name legend; avoid changing the identifiers of detailed rows.

In centered mode, the detailed point residual must be the quantity in Equation (5). For example, present aligned MM energy (`E(MM)-OFFSET`), stored target energy and their difference, with unambiguous labels. The energy decomposition columns should remain unmodified and be labeled as unaligned, if printed; do not imply that these components sum to the aligned total without including the offset.

The centered offset is a fitting alignment, not a physical energy contribution. Relative and logarithmic residuals are not meaningful for arbitrary centered origins; do not calculate them from centered energies. Print N/A or omit those columns in centered mode. Preserve the existing explicit summary behavior for relative and logarithmic modes. Ensure the per-set table always describes the active penalty scale and effective weights, not a different diagnostic scale.

Overall signed maximum error and absolute RMSE in centered mode must likewise use the centered residual. Preserve existing explicit-mode output conventions except for the new reference line and table. Avoid unrelated changes to general penalty summary scaling.

No extra offset should be appended to saved force-field parameters.

## 6. Sensitivity and identifiability analysis

Extend `energy_sia` in the same source module. Preserve the existing explicit reference-row subtraction and scale-dependent behavior.

For centered mode define the existing MM energy-parameter derivative as

$$
g_{ski}=\frac{\partial E_{sk}^{\mathrm{MM}}}{\partial p_i}.
\tag{10}
$$

Since the effective weights and selected observations are fixed locally, the offset derivative is

$$
\overline g_{si}=\frac{\sum_{k\in I_s}w_{sk}g_{ski}}{\Omega_s}.
\tag{11}
$$

The normalized sensitivity matrix must be

$$
\boxed{
J_{ski}=\sqrt{\frac{w_{sk}}{\Omega_E}}
\left(g_{ski}-\overline g_{si}\right).
}
\tag{12}
$$

Requirements:

- Center each derivative column **independently within each target set**, using exactly the eligible observations and weights used for the residual offset.
- Use the existing derivative machinery (`ffdev_sia_energy_row`) and its existing coordinate-dependence convention. Do not introduce any change to how fixed or relaxed coordinates are handled.
- In centered mode, use raw energy derivatives from that machinery without subtracting explicit reference derivatives. A uniform reference derivative cancels during centering.
- A practical implementation computes/store local sensitivity rows once, subtracts the weighted mean, then supplies rows multiplied by $\sqrt{w_{sk}}$ to the existing SIA machinery. Preserve parameter identity folding and global set/geometry labels. Centering may be performed before or after linear identity folding, provided folding is not applied twice.
- Pass the global normalization $\Omega_E$ to `ffdev_sia_report`, which already normalizes rows for reporting/diagnostics. Do not normalize twice and do not use separate per-set denominators for final Jacobian scaling.
- Keep the existing combined-SIA application of `mode`, `weight` and `scale_fac` in `errors.f90` unchanged.
- Label centered SIA output explicitly. Document that a uniform energy sensitivity is removed and a single observation contributes a zero sensitivity row.
- Do not include an offset parameter in the SIA columns.
- Reuse stable centering principles from `siapoints` (`energymode centered`, `design_spectrum`) where appropriate, but do not change its selection algorithms or weight conventions. For identical observations, weights and parameter derivatives, the centered `ffoptimize` and `siapoints` matrices must agree after accounting for normalization.

The following identity is a useful diagnostic for each set and parameter:

$$
\sum_{k\in I_s}w_{sk}(g_{ski}-\overline g_{si})=0.
\tag{13}
$$

It does not imply that the ordinary sum of already weighted Jacobian rows must be zero.

## 7. Regression tests

Follow the repository guidelines, placing reproducible tests under `share/ffdevel/tests/02.regressions/ffoptimize/`. Integrate with the existing regression infrastructure. Test the actual program/penalty and SIA paths, not only an independent script that reproduces the mathematical formulas.

### Required numerical fixture

For one target set, use the following MM-minus-QM differences and effective weights:

| Geometry | Difference (kcal/mol) | Weight | Expected centered residual |
| --- | ---: | ---: | ---: |
| 1 | 3.0 | 1 | -2.5 |
| 2 | 5.0 | 2 | -0.5 |
| 3 | 9.0 | 1 | 3.5 |

Expected values:

- NPTS = 3; SUM(W) = 4.
- OFFSET = 5.5 kcal/mol.
- Weighted residual sum = 0.
- Weighted squared residual sum = 19.
- RMSE = sqrt(19/4) = 2.179449471770337 kcal/mol.

Add another target set with differences 100 and 102 and unit weights. Its offset is 101 and its RMSE is 1. Global SUM(W) = 6 and global RMSE = sqrt(21/6) = 1.870828693386971. This verifies independent alignment but global point-weight pooling.

Construct these differences through controlled target energies and known MM results, or through a directly tested production helper plus a separate integration test.

### Test cases

1. **Backward compatibility:** missing reference keyword and explicit mode agree with one another and existing reference results for abs, rel and log.
2. **Centered input:** accepts target sets without references; excludes reference-only sets; rejects unknown mode and unsupported scale combinations with informative messages.
3. **Offsets:** verify analytic values, residuals, per-set RMSE, overall RMSE, and the zero weighted mean property using the fixture.
4. **Invariance:** add a common constant to either energy surface in each target set independently while retaining identical weights and eligible points. Residuals, RMSE and SIA must remain invariant within floating-point tolerance. Centering a target set with existing references must equal centering the same set without references when observations and weights agree.
5. **Weights and filtering:** nonuniform, uniform and Boltzmann effective weights; zero-weight exclusion; missing target energies; set selection; energy cutoffs; failed optimization status. Verify that excluded observations affect neither the mean nor the SIA.
6. **Edge cases:** empty eligible set, one eligible point, identical differences, and all points excluded. No division by zero, stale offsets, or spurious sensitivities.
7. **Scaling:** test `weis` and existing squared mode with non-default `weight` and `scale_fac`. Compare to Equation (9).
8. **Repeated evaluations:** perturb the force-field parameters and verify offsets are recomputed. Include a geometry-optimization case if feasible, and ensure the reference handling does not mutate energies or disrupt other penalties.
9. **SIA:** validate Equation (12) against finite differences of centered residuals on fixed geometries. Test nonuniform weights, multiple sets, parameter identities, constant sensitivity columns, and the exact selected observation count. For the numerical fixture, one possible derivative column is (1, 2, 4), whose weighted mean is 2.25; the centered derivatives are (-1.25, -0.25, 1.75). Compare after the expected square-root weight and global normalization.
10. **Summary:** verify actual row residuals, per-set NPTS, SUM(W), OFFSET, RMSE and global RMSE; verify centered relative/log columns are N/A or absent, and no extra offset enters saved force-field parameters.

Use scale-aware floating-point tolerances. Run relevant existing regression tests, particularly energy-related `ffoptimize` tests and centered `siapoints` tests. Do not update baseline outputs merely to hide regressions; justify any intentional output-format changes.

## 8. Documentation and completion criteria

Update the user documentation for the energy penalty with the new keyword, default, equations, weight and filter semantics, supported scales, per-set summary, and SIA behavior.

Document recommended usage:

- Use `reference = centered` for fitting the shape of intramolecular conformational energy surfaces where the absolute energy origin is arbitrary.
- Retain `reference = explicit` for interaction energies and other cases with a physical reference state.
- Centering is independent for every selected target set, even when two sets represent the same molecule. If their mutual relative energies must be retained, use an explicit common reference or combine conformations appropriately into one set.
- Centering removes the information associated with a common constant shift. SIA may expose previously masked parameter degeneracy and is not guaranteed to improve VIF or the condition number.

Deliver source changes, documentation and tests. Report the modified files, test commands, pass/fail results, any intentional backward-incompatible output-only changes, and limitations that remain.

Do not modify unrelated optimizer, target weighting, regularization or geometry-optimization functionality.
