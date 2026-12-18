# siapoints

Select a subset of a scan for fitting energy parameters. Run from the directory
containing the topology and points. For example, save this as `scan.in` next to
the files produced by `genpoints`.

```text
[files]
points selected.pts
metrics metrics.dat

[control]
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
| `[files]` | `points` | `selected.pts` | Output stream of retained records |
| `[files]` | `metrics` | `metrics.dat` | Whitespace-separated numeric table with a `#` header |
| `[control]` | `finalsize` | Required | Positive number of points to keep, including protected points |
| `[control]` | `batchsize` | `100` | Positive number of removals between reports |
| `[control]` | `keepbase` | `off` | Set to `on` to protect all records from files ending in `-base.pts` |

Use distinct output paths separate from the inputs. Existing results are
overwritten without confirmation. The metrics file and console
include the initial and final counts. Use `batchsize 1` for every count.
To explore the curve, run down to the smallest feasible count, then rerun
with the desired `finalsize`, the same batch size and fresh output paths.

* Supply one candidate `[SET]` with any mixture of `point` and `points` entries.
  Standard TARGETS reference sets may precede it. References are fixed and
  excluded from the count and output. Use newline-terminated point files.
  Records are copied in input order, including energies and restraints.
  Reapply any external control-file weights separately when reusing the result.
* Choose parameters and identities in `{MAIN}` as for FF optimization. Omit
  the `[parameters]` section to use all generated parameters. Choosing only the parameters
  intended for fitting generally makes the metrics easier to interpret.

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

Each sensitivity row is the analytical energy derivative at the input geometry, minus
the sum of reference derivatives if specified, scaled by the square root of
the TARGETSET weight. Standalone scans use absolute energy derivatives.
Target energy values are unnecessary for the derivative itself.

Selection greedily maximizes the retained information determinant on the
identifiable subspace using the weighted rows before normalization. Each
deletion updates the remaining leverage scores. If every removable row is
essential to rank, selection maximizes the remaining lower-dimensional
pseudo-determinant and recomputes the SVD. This is a local design heuristic
and carries no global optimality guarantee.

Each reported SVD uses the current rows divided by the square root of their
total weight, as in the absolute Energy penalty. Read rank first. The weak
count includes identifiable modes with singular value at most 0.001 times
the largest. The condition number is infinite when rank deficient.
`log_pseudodet` is twice the sum of natural logs of identifiable singular
values. Compare it at equal rank, where larger is better.
