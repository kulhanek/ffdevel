# FFDevel: decomposition of the projected Hessian diagonal

## Objective

Implement an optional diagnostic decomposition of the MM projected internal-coordinate Hessian diagonal (Hii) into individual force-field energy contributions.

Use **Strategy A: analytical Cartesian Hessian decomposition followed by projection**. FFDevel has already been switched to an analytical Hessian in the working version. Do not introduce the directional finite-difference approach (Strategy B), change the Hessian backend, or modify the objective function.

Work against the current checkout, follow its AGENTS.md and existing Fortran conventions, and adapt the references below if the code has changed since d3cef87.

## 1. Mathematical definition

For the MM energy,

$$
E(\mathbf{x})=\sum_\alpha E_\alpha(\mathbf{x}),
\tag{1}
$$

calculate the signed analytical Cartesian Hessian contributions

$$
\mathbf H_x^{(\alpha)}
=\frac{\partial^2 E_\alpha}
{\partial\mathbf{x}\,\partial\mathbf{x}^{\mathrm T}},
\qquad
\mathbf H_x=\sum_\alpha\mathbf H_x^{(\alpha)}.
\tag{2}
$$

Use the existing Wilson B-matrix definition (FFDevel's `jac` is its transpose):

$$
B_{ij}=\frac{\partial q_i}{\partial x_j}.
\tag{3}
$$

Calculate the pseudoinverse once at the current MM geometry, using exactly the existing SVD and its rank threshold. In the existing code, `ijac = (B^+)^T`.

Project each full Cartesian Hessian separately:

$$
\mathbf H_q^{(\alpha)}
=(\mathbf B^+)^{\mathrm T}\mathbf H_x^{(\alpha)}\mathbf B^+.
\tag{4}
$$

The quantity to report for coordinate i is

$$
H_{ii}^{(\alpha)}=\left[\mathbf H_q^{(\alpha)}\right]_{ii},
\qquad H_{ii}^{\rm MM}=\sum_\alpha H_{ii}^{(\alpha)}.
\tag{5}
$$

Keep the same internal-coordinate list and ordering (all bonds, angles and proper dihedrals) as the current ihess calculation. Do not restrict the Jacobian to active parameters or rescale the coordinates. Use the same MM geometry for every component. QM Hii is unchanged and is not decomposed.

Each contribution must include the complete Cartesian second derivative of that energy term, including terms involving nonzero individual gradients. Do not replace a bonded contribution by its bare FF force constant. Negative contributions are valid.

## 2. User interface

Add the following optional keyword to the `[ihess]` section:

```ini
[ihess]
enabled         on
summary         on
onlyffopt       on
realm           angle_k
decomposition   on
```

- Default: `decomposition off`.
- Support both `realm bond_k` and `realm angle_k` independently.
- Parse and print the setting using the same conventions as other ihess options.
- The option affects diagnostics only: it must not change RepValue, weights, scale factors, onlyffopt filtering, geometry optimization, or the objective.
- Produce decomposition only when a per-point summary is actually requested for that ihess instance, including initial/intermediate/final error summaries.
- Do not calculate/store the decomposition at every optimizer evaluation merely because the option is on. The original analytical Hessian and existing penalty evaluation remain the default path.

## 3. Force-field contributions

Use a single named component enumeration, shared by calculation, storage and output. Mirror the actual energy decomposition used by the analytical backend:

| Label | Energy component |
|---|---|
| Bond | bond_ene |
| Angle | angle_ene |
| Dih | dih_ene |
| Improper | impropr_ene |
| Ele14 | ele14_ene |
| Rep14 | rep14_ene |
| Dis14 | dis14_ene |
| Ele | ele_ene |
| Rep | rep_ene |
| Dis | dis_ene |
| SolEle | solel_ene |
| SolNP | solnp_ene |

Include solvent terms if present in the selected backend. Include any other contributions to the actual total Hessian in the current checkout; never silently omit them. If a method provides only a combined solvation Hessian, label it Solv and include it once, or reject an unsupported decomposition explicitly. Do not report fabricated zero subcomponents.

The LJ attraction (Dis) contribution includes the negative sign already present in its energy; its Hessian diagonal may have either sign.

## 4. Analytical Hessian implementation

Relevant code at d3cef87:

- `src/lib/ffdevel/forcefield/hessian.f90`: `ffdev_hessian_all` and bonded Hessian routines.
- `src/lib/ffdevel/forcefield/nbmodes/LJ.f90`: `ffdev_hessian_nb_lj`.
- `src/lib/ffdevel/forcefield/hessian_utils.f90`: `ffdev_hessian_calc_ihess`, bond/angle summaries.
- `src/lib/ffdevel/forcefield/jacobian.f90`: existing Jacobian, SVD, projection.
- `src/lib/ffdevel/parameters/errors/energy/ihess.f90`: TypeEFTIHess, init/control and summary.
- `src/lib/ffdevel/parameters/targetset.f90` and `errors/errors.f90`: calculation and summary lifecycle.
- `src/lib/ffdevel/forcefield/geometry_dat.f90` and `geometry.f90`: geometry allocation/lifetime if needed.

### 4.1. General design

Extend the analytical Hessian driver with an optional decomposition output or an equivalent explicit, local diagnostic interface. Keep existing call sites and behavior when the option is absent.

Allocate per-component Cartesian Hessians only during a requested diagnostic calculation, using the existing Cartesian layout `(3,natoms,3,natoms)` plus a component dimension. Initialize every buffer to zero for each geometry. Keep scratch storage local to the call; avoid global mutable state, stale arrays and aliasing of GEOMETRY pointer fields.

For a bonded routine that contributes to only one component, reuse its existing analytical accumulation, e.g. by directing accumulation to a zeroed component buffer or capturing the increment in the total Hessian around that routine. Do not independently rederive bonded Hessian formulas.

For the nonbonded routine, split the analytical pair contributions before summing them into the total Hessian. Preserve the existing interaction list, exclusions, pair classification, combining rules, charge scaling, global and per-type 1-4 scaling, energy and gradient bookkeeping. The component sum must represent the same Hamiltonian as the ordinary analytical Hessian.

### 4.2. Nonbonded analytical decomposition

For a central pair potential at displacement vector d, with r = |d|, its Cartesian 3-by-3 same-atom Hessian block is

$$
\mathbf T_\alpha=\left(
\frac{V_\alpha''(r)}{r^2}-\frac{V_\alpha'(r)}{r^3}
\right)\mathbf d\mathbf d^{\mathrm T}
+\frac{V_\alpha'(r)}{r}\mathbf I.
\tag{6}
$$

For a signed power-law energy term V = c r^(-n), this becomes

$$
\mathbf T_\alpha=n(n+2)c r^{-n-4}\mathbf d\mathbf d^{\mathrm T}
-nc r^{-n-2}\mathbf I.
\tag{7}
$$

Use n = 1 for electrostatics, 12 for LJ repulsion and 6 for LJ attraction. The attraction coefficient c is negative. Include the same effective coefficients and scale factors as in the actual analytical backend.

Accumulate +T into both same-atom blocks, and -T into both cross-atom blocks. Route these contributions to Ele/Rep/Dis or Ele14/Rep14/Dis14 according to the same pair classification as the existing energy routine. Prefer sharing the intermediate coefficients and block-accumulation logic between total and decomposed paths rather than duplicating the formulas.

Check the current analytical backend against energy/gradient calculations, in particular global 1-4 and charge scaling; historical d3cef87 implementations had different bookkeeping paths. If an inconsistency unrelated to the decomposition is found, report it and keep any necessary fix separately reviewable.

### 4.3. Projection

Use the existing Jacobian and pseudoinverse routines. Share the pseudoinverse across all components, and if practical the ordinary total projection too.

Use `ffdev_jacobian_get_ihess` (or its current equivalent) for each component and extract the diagonal with the established indices:

- Bond i: Hq(i,i).
- Angle i: Hq(nbonds+i,nbonds+i).

Retain only the projected diagonal arrays needed for the summary, releasing component matrices promptly. It is also acceptable to reuse a temporary projected matrix for each component. Do not store full per-component Hessians on every training geometry permanently.

### 4.4. Summary integration

Calculate the diagnostic at the MM geometry that produced the ordinary Hii values. Do not reoptimize or modify the geometry, energy, gradient, total Hessian, or cached QM quantities as a side effect of printing. If recomputing the analytical Hessian at summary time, use safe independently owned scratch buffers, not a shallow copy of a GEOMETRY object with aliased pointers. Preserve existing per-geometry state and respect parallel/serial execution.

If both ihess realms request decomposition, reuse the per-point component calculation where the summary lifecycle allows it. Avoid carrying an unvalidated cache across parameter or geometry changes.

## 5. Output

Preserve the existing individual bonds/angles summary tables and statistics, so existing log parsers remain compatible. When enabled, print an additional table immediately after the corresponding original table, with the same atom identities, ordering and onlyffopt filtering.

Suggested numeric columns (use wide fixed-width columns and enough decimals, e.g. F13.5 for each):

```text
Hii(QM) Hii(MM) K(FF) Bond Angle Dih Improper Ele14 Rep14 Dis14 Ele Rep Dis SolEle SolNP Sum Diff
```

- Hii(QM): existing K(target).
- Hii(MM): existing K(model).
- K(FF): actual bond_k or angle_k parameter for this topology coordinate, purely informational.
- Component columns: signed projected Cartesian Hessian contributions.
- Sum: sum of unrounded component values.
- Diff: Sum - Hii(MM), a decomposition consistency diagnostic (not the fitting residual).
- Include a header specifying units: kcal mol^-1 A^-2 for bonds; kcal mol^-1 rad^-2 for angles. Use FFDevel's native force-constant convention, no factor of two.
- Include all applicable component columns with deterministic order; genuinely absent physical terms may be zero. Do not silently hide unsupported terms.

The P-OS-P angle in dimethyl diphosphate is the motivating example. In the previous independent numerical analysis, its optimized angle_k was 21.76 whereas Hii(MM) was about 168.9; net LJ curvature alone was about 155.1 for one conformer. The new summary should make such compensation immediately visible. These figures are illustrative, not exact regression constants for a changed analytical backend.

## 6. Verification and regression tests

Add tests following the repository's existing regression conventions.

1. Default-off compatibility: original ihess results and summary format unchanged with decomposition omitted or explicitly off.
2. Cartesian additivity: component matrices sum to the ordinary analytical Cartesian Hessian elementwise. Check with scale-aware absolute/relative tolerances; also check symmetry.
3. Projected additivity: on the same geometry, independently project the total Cartesian Hessian and verify that every selected Hii equals the sum of projected contributions. Initially use, for double precision, an absolute tolerance of 1e-8 plus a relative tolerance of 1e-8 times the sum of absolute contributions, adjusting only with documented numerical evidence. A failed consistency check must be clearly diagnosed, not hidden by assigning the residual to another component.
4. Independent numerical checks: compare component analytical Cartesian Hessians against central differences of the corresponding energy or gradient at a fixed, possibly nonstationary geometry. Use several step sizes and suitable finite-difference tolerances. Include a nonzero bonded displacement, a torsion, and a pair with nonzero electrostatic, repulsive and attractive terms. Do not rely only on sum checks, which cannot detect misclassified or mutually compensating component errors.
5. Test ordinary and 1-4 interactions separately, including non-default SCEE, SCNB and global scales where supported.
6. Redundant coordinates: use a molecule with redundant angles/torsions and verify that the same pseudoinverse is used for every contribution. Include an independent coordinate and cases with signed/negative contributions.
7. Test both realms, onlyffopt on/off, independent decomposition settings, summary off, absent/inactive terms, multiple geometries/sets, and repeated initial/intermediate/final logs. When possible, verify serial/parallel results and that decomposition does not alter ordinary state or objective values.
8. Test the dimethyl diphosphate dataset if available in the working tree; compare against the ordinary analytical Hii calculated at the same MM geometry. Do not hard-code results from the earlier numerical backend.

## 7. Deliverables and acceptance criteria

- Implement the optional diagnostic in the current analytical backend.
- Document the `decomposition` option, column meanings, units and mathematically signed contributions using the repository's documentation style.
- Preserve the existing penalty calculation, SVD convention, and default output.
- Build and run relevant regression tests. Report any unavailable dependencies or tests not run.
- In the implementation summary, list modified files, show an example decomposition table, and report maximum Cartesian and projected additivity errors.

Do not implement Strategy B, Hessian reweighting, changes to point weights, new fitting penalties, or unrelated force-field changes as part of this task.
