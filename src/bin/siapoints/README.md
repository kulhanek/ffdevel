# siapoints

Select a subset of a scan for fitting energy parameters. Run from the directory
containing the topology and points. For example, save this as `scan.in` next to
the files produced by `genpoints`.

```text
[files]
points selected
metrics metrics.dat

[control]
energymode centered
finalsize 600
batchsize 100
keepbase on

[parameters]
enable bond_k
enable angle_k

{TARGETS}
[SET]
topology sys.stop
points points-base.pts
points points-singlepert.pts
points points-doublepert.pts
```

```sh
siapoints scan.in > scan.log
```

The initial sections belong to the default `{MAIN}` group. Put them before
`{TARGETS}` or introduce them explicitly with `{MAIN}`.

| Section | Key | Default | Meaning |
| --- | --- | --- | --- |
| `[files]` | `points` | `selected` | Directory for individual retained point files |
| `[files]` | `metrics` | `metrics.dat` | Whitespace-separated numeric table with a `#` header |
| `[files]` | `uncertainty` | Console only | Optional numeric table of parameter standard deviations at each reported point count |
| `[control]` | `design` | `d-optimal` | `d-optimal` or `e-optimal` |
| `[control]` | `energymode` | `auto` | `auto`, `absolute`, `relative`, or `centered` |
| `[control]` | `finalsize` | `-1` | Number of points to keep, including protected points. Any negative value uses the original base count. Zero is invalid. |
| `[control]` | `batchsize` | `100` | Positive number of removals between reports |
| `[control]` | `keepbase` | `off` | Set to `on` to protect all records from files ending in `-base.pts` |

With a negative `finalsize`, the target size equals the number of candidate
geometries with the fewest restraints. Selection still considers all candidates.
Use `keepbase on` to protect records from files ending in `-base.pts`.

Use a dedicated output directory separate from the inputs. The utility
creates missing directories and writes one record per file in input order,
starting with `siapoints-000001.pts`. These numbered filenames are reserved
for results. Reruns overwrite them without confirmation and remove the
remaining consecutive files when the new selection is smaller. Other
filenames are left alone.

The metrics file and console
include the initial and final counts. Use `batchsize 1` for every count.
To explore the curve, run down to the smallest feasible count, then rerun
with the desired `finalsize`, the same batch size and energy mode.

* Supply one candidate `[SET]` with any mixture of `point` and `points` entries.
  Standard TARGETS reference sets may precede it. References are fixed and
  excluded from the count and output. Use newline-terminated point files.
  Records are copied in input order, including energies and restraints.
  Reapply any external control-file weights separately when reusing the result.
* Choose parameters and identities in `{MAIN}` as for FF optimization. Omit
  the `[parameters]` section to use all generated parameters. Choosing only the parameters
  intended for fitting generally makes the metrics easier to interpret.

## Base and selected energy SIA

Before the first removal, the console reports the energy sensitivity and
identifiability analysis for the original minimum-restraint geometries.
The report uses the chosen energy mode and scales each derivative row by
`sqrt(weight / sum of base weights)`, as in the energy penalty for unscaled
energy differences. Zero-weight geometries contribute no information.
In centered mode each design uses its own weighted mean.

### Parameter Sensitivity and Identifiability Summary

Each row describes one parameter’s sensitivity vector and how much of it
can be reproduced by a linear combination of the other sensitivity vectors.

| Column | Description |
|--------|-------------|
| `L2Norm` | L2 norm of the sensitivity vector. |
| `VIF` | Uncentered variance inflation factor. A value of 1 indicates independence. Larger values indicate greater redundancy. |
| `ISF[%]` | Percentage of the sensitivity magnitude independent of all other parameters, `100/sqrt(VIF)`. |
| `Angle` | Angle in degrees between the vector and the subspace spanned by the others, `asin(ISF/100)`. It ranges from 0 for exact dependence to 90 for independence. |
| `ISM` | L2 norm of the component orthogonal to that subspace, `L2Norm*ISF/100`. |
| `MaxCorr` | Signed uncentered correlation with the other parameter having the largest absolute correlation. |
| `CorrPar` | Global ID of that parameter. Ties use the first match in column order. |

VIF, ISF and Angle describe the same redundancy. ISM combines independence
with overall sensitivity. A dependent vector has infinite VIF and zero ISM.
For a zero vector, ISF and Angle are undefined (`NA`). Both correlation
fields show `NA` when no pair of nonzero vectors is available for that row.

**Sensitivity correlation** compares sensitivity columns. The SVD rank
tolerance, numerical rank, identifiable percentage, condition number and
singular values follow. **Parameter estimate correlation from SVD** shows
correlations between fitted parameter estimates. Both matrices use global
parameter IDs for columns. Weak and null modes appear last.

The uncertainty table compares the base geometries with **all candidates**
before selection. It estimates the percentage drop in local parameter standard
deviation, assuming independent errors and a common noise scale.

* **Fixed observation** preserves each geometry's weight as new rows are added.
* **Fixed penalty** normalizes each design by its own total weight, keeping the
  overall quadratic energy penalty coefficient fixed. A common coefficient
  cancels in the ratio. Negative values mean uncertainty increases.

For a standard deviation ratio `r = SD(all) / SD(base)` from the unnormalized
weighted Jacobians, the columns are `100 * (1 - r)` and
`100 * (1 - r * sqrt(W_all / W_base))`, where W denotes total weight.
`New` marks a parameter that becomes identifiable and `NA` one that remains
unidentifiable. If all base weights are zero, the report is unavailable.
After the last removal, the console repeats the SIA diagnostics for the
selected points, using their own weights and energy offset. The second
uncertainty table compares the original base with the final selection.
If no base point has positive weight, the selected diagnostics still appear
and both comparisons are omitted. The metrics file is unchanged.

## Parameter uncertainty during reduction

Set `uncertainty uncertainty.dat` in `[files]` to save the console `SD` rows
as a numeric table. Each row gives the retained point count, then one column
per independent parameter for each weighting convention. Column suffixes are
global parameter IDs. Set `batchsize 1` to report every removal.

* `obs_ID` is the local standard deviation per unit of independent energy noise
  with fixed observation weights. Multiply by the assumed energy noise scale
  for an estimated parameter standard deviation.
* `pen_ID` is the same value multiplied by the square root of the retained
  total weight. It measures uncertainty on the scale of a unit normalized
  quadratic penalty and can increase when points are added.

Both columns measure uncertainty directly. Smaller values mean tighter
constraints. `Inf` means the parameter has a component in the numerical null
space. Even a full-rank design can have large uncertainties when columns are
nearly dependent. The noise model treats the reference as fixed and does
not estimate residual noise or account for model error.

## Selection and metrics

Each metrics row ends with the remaining point counts by perturbation order
(`base`, `single`, `double`, `triple`, `pert_4`, and so on through the highest
input order). These counts sum to `points`. The `rank` column still reports
the numerical rank of the sensitivity matrix.

The smallest restraint count in the original candidate set defines the base
order. For example, with four base restraints, a geometry with six restraints
counts as a double perturbation. Include base geometries to obtain absolute
orders. The baseline stays fixed during reduction. This classification uses
the geometry data even for mixed files. The `keepbase` option continues to
protect records by filename.

Each row starts with the analytical energy derivatives at the input geometry.
Choose how to handle the energy offset with `energymode` in `[control]`.

* `auto` uses `relative` when the candidate set links references and
  `absolute` otherwise.
* `absolute` uses the candidate derivatives directly, even with linked references.
* `relative` requires the candidate set to name at least one loaded reference
  set in `references`. The sum of the fixed reference geometries’ derivatives
  is subtracted from every candidate row.
* `centered` requires exactly one loaded set. It eliminates a common unknown
  energy offset by subtracting the weighted mean derivative of the retained
  geometries. Selection updates the mean after every removal, even within
  a reporting batch.

Rows are then scaled by the square root of the TARGETSET weight.
Target energy values are unnecessary for the derivative itself.

The default `design d-optimal` greedily maximizes the retained information determinant on the
identifiable subspace using the weighted rows before normalization. Each
deletion updates the remaining leverage scores. If every removable row is
essential to rank, selection maximizes the remaining lower-dimensional
pseudo-determinant and recomputes the SVD.

To protect the weakest identifiable direction, set
`design e-optimal` in `[control]`. This strategy prefers the highest remaining
rank, then the largest smallest nonzero singular value, then the largest
information pseudo-determinant for numerical ties. At full rank this
maximizes `sigma_min` at each step. After rank loss the reported `sigma_min`
is zero, but selection continues on the identifiable subspace.

E-optimal selection solves a rank-one secular equation for each candidate
and checks possible rank loss by direct SVD. It recomputes the spectrum
after every deletion, so it can be slower than D-optimal selection.
`batchsize` still controls reporting. Both strategies are greedy and carry
no global optimality guarantee.

Selection and reporting use the unnormalised weighted matrix J. Removing
observations reduces the available information even when the condition
number improves. Read the numerical rank alongside these diagnostics.

| Column | Meaning |
| --- | --- |
| `condition` | Ratio of largest to smallest singular value. Infinite when rank deficient. |
| `sigma_min` | Smallest singular value. Its square is the information in the weakest direction (E-optimality). |
| `logdet` | Natural log of det(JᵀJ), twice the sum of log singular values (D-optimality). |
| `R_E` | Squared ratio of current to initial `sigma_min`. A value of 0.8 means 80% of the initial weakest-direction information remains. |
| `eta_E` | Relative E-efficiency per point compared with the original base set. |

For a retained set of N points and the original B base points,

```text
eta_E = (sigma_min(current)^2 / N) / (sigma_min(base)^2 / B)
```

Both matrices use the configured observation weights. The divisors count
points, including zero-weight points. The reference contains all original
geometries in the minimum-restraint class, even if filtering later removes
some of them. In centered mode each set uses its own weighted mean.
Values above one indicate more information per point in the weakest
direction than the base design provides. A rank-deficient base gives
`NaN` throughout. With a full-rank base, a rank-deficient subset gives zero.

At numerical rank loss, `sigma_min` and `R_E` fall to zero and `logdet` becomes
negative infinity. If the initial matrix is rank deficient, `R_E` is undefined
(`NaN`) throughout. The supplementary `log_pseudodet` includes only identifiable
modes. Compare it at equal rank. The `weak` count includes identifiable modes
with singular value at most 0.001 times `sigma_max`.

To compare sampling strategies per unit weight across different sample
sizes, divide singular values by the square root of the retained total
weight. For full rank, subtract the number of parameters times the natural
log of that weight from `logdet`. FF penalty reports apply their own
objective normalisation. Statistical uncertainty estimates require the
unnormalised matrix with observation weights appropriate to the noise model.
