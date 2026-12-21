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
| `[files]` | `parameters` | `parameters.dat` | Per-parameter sensitivity diagnostics at each reported point count |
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
| `CorrID` | Global ID of that parameter. |
| `MaxPCorr` | Signed SVD-based parameter estimate correlation with the largest absolute value among other identifiable parameters. |
| `PCorrID` | Global ID of the parameter corresponding to `MaxPCorr`. |

VIF, ISF and Angle describe the same redundancy. ISM combines independence
with overall sensitivity. A dependent vector has infinite VIF and zero ISM.
For a zero vector, ISF and Angle are undefined (`NA`). Each correlation pair shows
`NA` when no valid partner exists. Sensitivity correlations require two nonzero
vectors. Estimate correlations require two identifiable parameters. Ties use
the first match in column order.

**Pairwise sensitivity correlation (uncentered)** compares sensitivity columns. The SVD rank
tolerance, numerical rank, identifiable percentage, condition number and
singular values follow. **Parameter estimate correlation (SVD-based)** shows
correlations between fitted parameter estimates. Both matrices use global
parameter IDs for columns.

**Weak and Null Directions in Parameter Space (SVD)** lists unit right
singular vectors in native parameter units, starting with the smallest
singular value. Mode numbers refer to the original singular value list.
Null modes have `Sigma` at or below the numerical rank tolerance. Weak modes
follow with `RelSigma = Sigma/Sigma_max <= 1.0E-03`. If no mode qualifies,
the table still shows the weakest mode. When all singular values are zero,
`RelSigma` is undefined and printed as `NA`.

After the last removal, the console repeats the SIA diagnostics for the
selected points, using their own weights and energy offset.

## Parameter sensitivities during reduction

The `parameters` file contains one row per reported point count. Column 1
gives the retained point count. Each parameter contributes four consecutive
columns, for example `L2Norm[0035]`, `VIF[0035]`, `ISM[0035]` and `ISG[0035]`
for global parameter ID 35. The three comment lines give captions, column
numbers and a separator. Set `batchsize 1` to report every removal.

Independent sensitivity gain is `ISG(N) = ISM(N) / ISM(base)`. Each design
uses its own total weight for normalization. A gain of 1 means unchanged
independent sensitivity. The file reports `NaN` when the original base has
no positive weight or the parameter has zero base ISM.

The final console table compares the original base with the selected points
and reports the base-10 logarithm of ISG. `New` means only the selected set
has positive ISM, `Lost` means only the base does, and `NA` means both are
zero. These rows show a dash for the logarithm. The comparison is omitted
when no base geometry has positive weight.

## Selection and metrics

The console and metrics file report `Points`, `Rank`, `SigmaMin`, `Condition`,
`LogDet`, `R_E`, `Eta_E` and `Eta_W`, followed by the remaining counts by perturbation
order (`Base`, `Single`, `Double`, `Triple`, `Pert4` and so on through the
highest input order). These counts sum to `Points`. The metrics file adds
column numbers between the captions and separator. It writes `Points` and
perturbation counts as six-column integers, `Rank` as a five-column integer,
and the remaining values in 16-column scientific notation.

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
maximizes `SigmaMin` at each step. After rank loss the reported `SigmaMin`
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
| `Condition` | Ratio of largest to smallest singular value. Infinite when rank deficient. |
| `SigmaMin` | Smallest singular value. Its square is the information in the weakest direction (E-optimality). |
| `LogDet` | Natural log of det(JᵀJ), twice the sum of log singular values (D-optimality). |
| `R_E` | Squared ratio of current to initial `SigmaMin`. A value of 0.8 means 80% of the initial weakest-direction information remains. |
| `Eta_E` | Relative E-efficiency per point compared with the original base set. |
| `Eta_W` | Relative E-efficiency per unit of point weight compared with the original base set. |

For N retained points of total weight W and B original base points of total weight W_base,

```text
Eta_E = (sigma_min(current)^2 / N) / (sigma_min(base)^2 / B)
Eta_W = (sigma_min(current)^2 / W) / (sigma_min(base)^2 / W_base)
```

Both matrices use the configured observation weights. `Eta_E` counts zero-weight
points. They contribute no weight to `Eta_W`. The reference contains all original
geometries in the minimum-restraint class, even if filtering later removes
some of them. In centered mode each set uses its own weighted mean.
Values above one indicate more information in the weakest direction per
point or per unit of weight than the base design provides. A rank-deficient base gives
`NaN` throughout. With a full-rank base, a rank-deficient subset gives zero.

At numerical rank loss, `SigmaMin` and `R_E` fall to zero and `LogDet` becomes
negative infinity. If the initial matrix is rank deficient, `R_E` is undefined
(`NaN`) throughout.

To compare sampling strategies per unit weight across different sample
sizes, divide singular values by the square root of the retained total
weight. For full rank, subtract the number of parameters times the natural
log of that weight from `LogDet`. FF penalty reports apply their own
objective normalisation. Statistical uncertainty estimates require the
unnormalised matrix with observation weights appropriate to the noise model.
