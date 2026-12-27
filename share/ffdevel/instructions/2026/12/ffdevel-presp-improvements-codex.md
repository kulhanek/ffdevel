# Codex implementation instructions: robust multi-conformation RESP in FFDevel

## 1. Scope and objectives

Improve the `presp` executable in FFDevel, primarily in `src/bin/presp/presp.f90`. The reference implementation examined was commit `4b39ca0` (25 December 2026). Inspect the current checkout and adapt these instructions to its actual structure. Read and follow the repository's `AGENTS.md` before editing, preserve existing license headers, and keep changes local.

Implement three changes:

1. Robust parsing and validation of intermolecular charge-equivalence groups in `mult_mol`.
2. Introduce `iwmod = 2` for linearly weighted, per-conformation grid-size-normalised ESP fitting.
3. Correct the reported ESP fitting statistics for multi-conformation runs.

Add regression tests and document the new input syntax and weighting modes. Preserve the default `iwmod = 0` and the existing mathematical fitting behaviour of modes 0 and 1 for valid inputs, apart from correction of erroneous constraints and statistics. Do not change the default RESP restraint coefficients, units, charge-fitting stages, or solver algorithms.

## 2. Robust charge-equivalence parsing

### 2.1 Observed defect

The legacy `mult_mol` code reads an equivalence-group size using a formatted integer read:

```fortran
read(5,'(i5)') ntmp1
```

A blank record may be interpreted as zero, terminating the loop and silently discarding subsequent groups. In the 96-conformation dimethyl diphosphate test case, only the first of 17 groups was processed. The resulting number of unique unfrozen charge variables was 1057 rather than 12 in stage 1 and 97 rather than 2 in stage 2.

This prevents genuine multi-conformation charge fitting and makes conformational weighting largely ineffective.

### 2.2 Input grammar

The equivalence section occurs after the existing total/group charge constraints. Do not globally skip blank lines in earlier sections: they have their own legacy grammar.

At a group-header position:

- Read a complete text record using an appropriate character format and `iostat`.
- Skip records containing only whitespace (including tabs).
- Accept a strictly positive integer as the group size.
- Accept an explicit integer zero as the end-of-section marker.
- Accept EOF at a group-header position as a legacy end-of-section marker, including EOF after one or more trailing whitespace records.
- Reject negative counts, malformed headers, extra non-whitespace tokens, and integer overflow.
- EOF in a group payload is an error, not a successful termination.

Example of supported input (two groups, each containing three atom references):

```text
    3
    1    1    2    1    3    1

    3
    1    2    2    2    3    2

    0
```

Keep support for existing fixed-width pair records (legacy `16i5`, up to eight molecule/atom pairs per line), including multiple records for a group. Do not replace these with an unrestricted list-directed read without checking that fixed-width inputs with adjacent five-digit fields remain supported. Consume exactly the declared number of pairs. Detect missing or surplus fields, invalid numeric data, and incomplete pairs. If allowing blank lines within a payload, explicitly test this and never interpret them as missing zero-valued indices. Do not add a new comment syntax unless the current input format already supports it.

An explicit zero terminates the equivalence section. If this is the last input section, inspect the remainder and reject unexpected nonblank records, e.g. a second group after the terminator. If a later documented section exists, validate according to that grammar instead. Do not consume a later valid input section as equivalence data.

### 2.3 Backward compatibility

Accept legacy files terminated by a blank record followed by EOF, as well as files with no groups and files terminated by an explicit zero. A blank record between positive group headers must no longer terminate processing. This deliberately changes the interpretation of previously ignored valid-looking groups after blank records. Document the change.

Use `iostat_end` from `iso_fortran_env` (or an equivalent portable mechanism) to distinguish normal EOF from other I/O errors. Do not silently recover from malformed records. Preserve the existing single-molecule input path.

### 2.4 Validate references and equivalence topology

Before accessing `ibeg`, `iend`, `ivary`, or any charge arrays:

- Check that the molecule index is in the range 1 through `nmol`.
- Check that the local atom index is in the range 1 through the actual number of atoms in that molecule.
- Convert local indices to global indices only after validation.
- Ensure declared group sizes fit any allocated storage or allocate temporary arrays dynamically. Do not assume the maximum group size equals the maximum number of conformations.
- A one-member group may be accepted as a no-op; document this decision. Duplicate references may be deduplicated, but must never increase the count of independent fitted variables or cause self-referential mappings.
- Validate existing intramolecular equivalence indices as well if they feed the same mapping.

Equivalence is transitive: if A is equivalent to B and B to C, all three must resolve to one canonical charge variable. Merge the intramolecular and intermolecular equivalences instead of blindly overwriting pre-existing links. A disjoint-set (union-find) representation is recommended, or an equivalent deterministic connected-component algorithm. Select a deterministic representative compatible with the existing `data_prep` traversal (typically the smallest global atom index for a free class). Do not rely on one pass of pointer chasing to flatten arbitrary chains.

Preserve fixed-charge semantics (`ivary < 0`, including `-99`). A class containing a fixed charge must not inadvertently become free. If a class contains multiple fixed members, check their supplied charges for agreement within a documented tolerance compatible with QOUT precision (e.g. 1e-6 e); fail with an informative diagnostic if incompatible. Propagate the canonical fixed charge consistently, or reject ambiguous free/fixed combinations with a clear error if propagation cannot be supported safely. Document that policy and test it. Do not silently average incompatible fixed charges.

Ensure that the reduced total-charge/group-charge constraints refer to the correct merged variables and fixed charges. In fully shared conformational fits, identical molecular charge constraints can become redundant. Check that the existing constrained solver handles these correctly for both `ialg=0` and `ialg=1`. If needed, remove exact duplicate reduced rows (with matching right-hand sides) after fixed contributions have been eliminated; reject contradictory duplicates. Do not introduce a broader solver redesign in this task. Numerical charge tolerances must account for the six-decimal QOUT format in stage 2.

### 2.5 Diagnostics

Report at least:

- number of successfully processed intermolecular equivalence groups;
- number of atom references read;
- number of independent unfrozen charge variables after equivalences, before total/group charge constraints;
- number of fully fixed equivalence classes, if applicable.

Use a separate count for groups read and classes formed; overlapping groups need not correspond one-to-one to classes.

Include the group number, input line/record number if available, molecule index and atom index in relevant error messages. Return a nonzero process exit status for invalid input. Keep existing headings and output structure where practical.

For the known 96-conformation test, all 17 equivalence groups must be consumed in both stages. The expected number of independent unfrozen charge variables is 12 in stage 1 and 2 in stage 2 (one methyl carbon and one methyl hydrogen type).

## 3. Introduce iwmod = 2

### 3.1 Definitions and target objective

Let M be the number of conformations, K_i the number of ESP grid points in conformation i, w_i the supplied molecular weight, and r_ik the ESP residual. Use the same electrostatic units and point-charge model as the current implementation.

$$
r_{ik}(\mathbf q_i)=V_{ik}^{\mathrm{MM}}(\mathbf q_i)-V_{ik}^{\mathrm{QM}}.
\tag{1}
$$

The mode-2 objective is

$$
L^{(2)}=
\sum_{i=1}^{M}w_i\left[
\frac{K_{\mathrm{ref}}}{K_i}\sum_{k=1}^{K_i}r_{ik}^2
+R_i(\mathbf q_i)
\right].
\tag{2}
$$

The hyperbolic penalty in the sum-of-squares convention used here is

$$
R_i=2\,\mathrm{qwt}\sum_{a\in\mathcal A_i}
\left(\sqrt{q_{ia}^2+0.01}-0.1\right).
\tag{3}
$$

The factor 2 is required because the legacy normal equations are assembled without the factor of 2 in the gradient of the ESP sum of squares. A quadratic restraint, when selected by the existing input, must retain its existing reference charges and corresponding normal-equation convention.

Choose the reference grid size automatically as the weighted mean number of ESP points:

$$
K_{\mathrm{ref}}=\frac{\sum_i w_iK_i}{\sum_i w_i}.
\tag{4}
$$

Use a real-valued reference count (do not round). This preserves the total effective ESP-point weight of mode 1 while redistributing it among conformations according to the intended molecular weights. For equal K_i, modes 1 and 2 are identical.

### 3.2 Distinguish ESP and restraint weights

| Mode | Effective weight of each ESP squared residual, alpha_i | Molecular restraint weight, beta_i |
|---|---:|---:|
| 0 (legacy) | w_i squared | 1 |
| 1 (linear) | w_i | w_i |
| 2 (linear, grid-normalised) | w_i K_ref / K_i | w_i |

Do not square the Boltzmann weight in modes 1 or 2. Do not divide the RESP restraint coefficient by K_i.

With shared, identically restrained charges and normalised weights, the restraint remains a single penalty. Without normalisation, multiplying all supplied weights by a positive constant scales both data fitting and restraints by the same constant in modes 1 and 2, leaving the mathematical minimiser unchanged.

With the automatic K_ref, changing the sampling density of only one conformation changes K_ref and hence the overall data-to-restraint balance. The *relative* weighting of the conformational mean squared errors is nevertheless unchanged. If strict invariance to grid replication is required later, a fixed user-supplied reference K_ref can be added; it is not required for this implementation.

### 3.3 Implementation

Inspect `allocate_input_state`, `readin`, `mult_mol`, `matpot`, `matbld`, `rstran`, and the procedure that evaluates fitting statistics.

- Extend the `iwmod` validity check and output description to accept 2. Retain the existing default 0.
- Retain each conformation's ESP point count and atom count. The existing ESP sizing pass can be extended to store these counts; alternatively add a lightweight header scan. Avoid loading all ESP points into memory merely to compute counts.
- Validate that the number of ESP blocks matches the declared number of molecules and that their atom counts agree with the RESP input.
- Require positive grid counts for positively weighted conformations in mode 2 (prefer rejecting empty ESP blocks consistently with a clear diagnostic if unsupported elsewhere). Require finite nonnegative weights in modes 1 and 2 and a strictly positive total weight. Zero-weight conformations must not cause division by zero. A zero-weight independent free charge class with no data or restraint information should be diagnosed rather than silently treated as meaningful.
- Preserve the original sign semantics for mode 0 if necessary for legacy compatibility (its ESP factor is squared), but reject nonfinite weights.
- Precompute or centralise the factors alpha_i and beta_i so matrix accumulation, regularisation and statistics cannot diverge.
- Print the weighting mode, sum of input molecular weights, total number of ESP points, and K_ref for mode 2, with sufficient precision. Optionally print per-conformation counts and factors if useful. Increase the precision of the existing weight diagnostic so small positive weights are not displayed as zero.

For conformation i, the ESP normal-equation matrix and right-hand side are

$$
H_i=\alpha_i A_i^\mathrm{T}A_i,
\qquad
g_i=\alpha_i A_i^\mathrm{T}v_i.
\tag{5}
$$

Here A_i contains inverse atom-to-grid-point distances and v_i contains QM ESP values.

Use alpha_i directly when accumulating `awt`, `bwt`, and `ssvpot` in `matpot`. If constructing a rectangular weighted least-squares system in the future, its rows and observations would instead be scaled by the square root of alpha_i. The existing `ialg=1` SVD operates on the assembled square system; do not change its semantics.

For hyperbolic restraints in `rstran`, retain the existing iteration formula with beta_i selected from the table:

$$
H_{\mathrm{RST},ia,ia}^{(t)}=
\frac{\mathrm{qwt}\,\beta_i}
{\sqrt{(q_{ia}^{(t)})^2+0.01}}.
\tag{6}
$$

Keep the existing `ihfree` handling and the quadratic restraint logic. Apply beta_i to both matrix and right-hand-side restraint terms where applicable.

Consider whether the existing absolute restraint cutoff can inadvertently disable all restraints when weights are uniformly scaled down. Avoid introducing new absolute scale-dependent thresholds. Preserve legacy behaviour in mode 0; if changing a mode-1 threshold, test and document why. The theoretical weighting invariance can be limited by finite precision, regularisation cutoffs, KKT scaling, and SVD rank truncation; do not promise bitwise invariance.

## 4. Correct ESP RMSE and related statistics

### 4.1 Definitions

Let alpha_i be exactly the factor used for the ESP normal equations in the selected mode. Compute the following quantities using all conformations:

$$
S=\sum_i\alpha_i\sum_k r_{ik}^2,
\qquad
S_0=\sum_i\alpha_i\sum_k(V_{ik}^{\mathrm{QM}})^2.
\tag{7}
$$

$$
W_{\mathrm{ESP}}=\sum_i\alpha_i K_i.
\tag{8}
$$

Report absolute and relative RMS errors:

$$
\boxed{\mathrm{RMSE}_{\mathrm{ESP}}=\sqrt{S/W_{\mathrm{ESP}}}}
\tag{9}
$$

$$
\boxed{\mathrm{RRMS}_{\mathrm{ESP}}=\sqrt{S/S_0}.}
\tag{10}
$$

The RMSE is in the units of the fitted ESP; RRMS is dimensionless. Neither quantity includes the RESP restraint. These are descriptive fitting errors, not degrees-of-freedom-corrected estimates of statistical noise.

For mode 2, Equation (9) is exactly the square root of the molecular-weighted mean of the per-conformation ESP MSEs, with molecular weights normalised by their sum:

$$
\mathrm{RMSE}_{\mathrm{ESP}}^{(2)}
=\sqrt{\frac{\sum_i w_i K_i^{-1}\sum_k r_{ik}^2}{\sum_i w_i}}.
\tag{11}
$$

### 4.2 Fix the implementation

- Introduce persistent real-valued `W_ESP` (choose a project-consistent variable name). Reset it at every matrix build and accumulate alpha_i K_i once per conformation. Also track the unweighted total ESP point count separately.
- The legacy `NESP` is overwritten for every conformer and retains only the last grid count; it must not be used as the denominator of the overall error.
- Ensure `ssvpot` and `chipot` use the same weighting factors. In the reference revision, the legacy mode calls `evlchi` with the unweighted arrays while `ssvpot` is weighted. Correct this inconsistency: use `awt` and `bwt` with the matching weighted `ssvpot` for every mode. Do not change the fitting equations of mode 0 as a side effect of correcting statistics.
- Compute S either by direct residual accumulation (preferred for numerical stability if already traversing ESP points) or by the matching weighted quadratic form:

$$
S=S_0-2\mathbf q^\mathrm{T}\mathbf g+\mathbf q^\mathrm{T}H\mathbf q.
\tag{12}
$$

- In the quadratic-form path, clamp only small negative values attributable to roundoff, relative to the cancellation scale. A materially negative value is an error. Verify against direct residual sums in tests.
- Reject a nonpositive W_ESP. If S_0 is zero, report RRMS as undefined rather than dividing by zero; absolute RMSE remains meaningful.
- Update every output/statistics path, especially `pot_out`, `pun_sum`, and any unit-converted statistics, to avoid inconsistent denominators. A shared helper is recommended.
- Keep existing output headings where feasible for scripts consuming output, but replace misleading descriptions such as “standard error” with “weighted ESP RMSE” or add an explicit corrected labelled line. Document any change in output format. Print weighted sums and denominators with enough significant digits for small errors.

## 5. Regression tests and acceptance criteria

Use the repository's existing build/test infrastructure where available. If absent, add a small self-contained test driver and synthetic RESP/ESP fixtures; do not require proprietary or external quantum chemistry programs. Use Python or Fortran to construct ESP values from known atom-centred charges and add incompatible observations to exercise weighting. Build with runtime bounds checks when supported.

### 5.1 Parsing and equivalence tests

- Two or more groups separated by blank lines, tabs, and trailing whitespace; compare against an otherwise identical file without separators.
- Explicit zero terminator, EOF terminator, and empty section; verify legacy trailing-blank EOF.
- Multi-record groups, fixed-width fields, overlapping groups, duplicate references, and equivalence chains combined with intramolecular equivalence.
- Invalid molecule/atom indices (zero, negative, beyond range), malformed headers, negative or excessive sizes, truncated pairs, extra fields, premature EOF, and nonblank trailing data after zero: each must fail with a nonzero exit status and informative message.
- Fixed-charge classes, contradictory fixed charges, already equivalent atoms, and fully shared molecule charges. Confirm no unintended unfreezing and correct total charges for each molecule.
- Verify group/variable counts and charge equality within QOUT output precision (1e-6 e).

### 5.2 Weighting tests

- Test all three modes with two conformers having deliberately different grid sizes and different target ESPs. Check final charges against an independent constrained numerical reference.
- Equal grid counts: modes 1 and 2 should agree to numerical precision.
- Different grid counts: in mode 2 each conformer's summed ESP weight must be proportional to its molecular weight; verify Eq. (4) and the factors in the table.
- For mode 2, distinguish the ESP factor from the restraint factor using nonzero restraints and unequal counts.
- Multiply every molecular weight by a common factor; modes 1 and 2 should give matching PACs and RMSE within justified tolerance for well-conditioned full-rank problems. Test both LU and SVD; use a suitable rank threshold and report if constraints affect invariance.
- Verify original valid mode-0 and mode-1 inputs reproduce pre-change fitted charges within solver/output tolerances; corrected statistics may differ.
- Test invalid and zero weights, mismatched ESP blocks, and empty grids according to the documented policy.

### 5.3 Statistics tests

Independently evaluate Eq. (7)–(10) from original grid points and final charges under each mode. Compare program output with that reference, taking its printed precision into account. Include:

- unequal grid counts and nonuniform weights;
- conformations in reverse order (statistics must not depend on the last block);
- a single conformer with unit weight;
- common rescaling of weights (RMSE and RRMS invariant);
- perfect or near-perfect ESP fit;
- all-zero reference ESP with nonzero residuals (RRMS undefined);
- existing quadratic and hyperbolic restraint modes (no restraint contribution in ESP error).

### 5.4 Optional real-data validation

If the user-provided 96-conformation dimethyl diphosphate archive is available, run both stages for uniform and Boltzmann weights with the original input containing blank lines. Do not hard-code its conformer count or atom count in production code.

Expected results for mode 1, using independent tightly converged reference fits (values in e; small differences from stopping criteria and six-decimal stage-1 charge files are expected):

| Charge group | Uniform stage 2 | Boltzmann stage 2 |
|---|---:|---:|
| Methyl carbon | +0.000795 | +0.003477 |
| Methyl hydrogen | +0.007787 | +0.007268 |
| Ester oxygen | -0.397937 | -0.390148 |
| Phosphorus | +1.371117 | +1.350999 |
| Terminal oxygen | -0.834825 | -0.832146 |
| Bridging oxygen | -0.655374 | -0.643678 |

Expected diagnostics: 17 groups processed in each stage, 12 and 2 independent unfrozen charge variables, respectively, and net charge -2 per conformation. The dataset contains 97,282 ESP points; individual counts range from 985 to 1037. For the mode-1 corrected stage-2 fits, the uniform-weight RMSE is approximately 0.00337761 a.u. and the Boltzmann-weight RMSE is approximately 0.00345405 a.u. These references use each fit's own weighting scheme. Record and investigate materially larger discrepancies rather than tuning the solver to match rounded table values.

## 6. Deliverables

- Updated Fortran source following FFDevel formatting conventions.
- Regression tests/fixtures integrated into the existing test workflow where feasible.
- Updated user documentation of the equivalence grammar, weighting modes, automatic K_ref, and corrected ESP statistics.
- A concise change report listing modified files, tests run and their outcomes, any compatibility implications, and remaining limitations.

Do not modify unrelated FFDevel functionality. Do not claim successful validation unless the build and corresponding tests actually ran. If the real-data archive is unavailable, state that explicitly and complete the independent synthetic tests.
