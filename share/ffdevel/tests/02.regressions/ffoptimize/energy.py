"""Run python3 energy.py bin/ffoptimize tests/2026/13.amber-gbsa."""
from pathlib import Path
import math
import os
import re
import subprocess
import sys
import tempfile

exe, data = (Path(arg).resolve() for arg in sys.argv[1:])
xyz = (data / "ch3cooh.xyz").read_text()
top = (data / "ch3cooh.stop").read_text()
center = "reference centered"
fixture = [[(-3, 1), (-5, 2), (-9, 1)], [(-100, 1), (-102, 1)]]


def run(groups=fixture, options=center, refs=False, stretch=False, delta=0, failure=None,
        optimize=False, identity=False, repeat=False):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "sys.stop").write_text(top.replace("674.600000", f"{674.6 + delta:.6f}"))
        identities = "[identities]\nbond_k types c3 hc = c3 c" if identity else ""
        targets = "{TARGETS}\n[SET]\nname ref\ntopology sys.stop\nisreference on\npoints ref.pts\n"
        (work / "ref.pts").write_text(xyz + "ENERGY\n0\n")
        for i, group in enumerate(groups):
            targets += f"[SET]\nname set{i}\ntopology sys.stop\n"
            if refs is True or (refs and i in refs):
                targets += "references ref\n"
            for j, (energy, weight) in enumerate(group):
                coords = xyz.replace("1.9380000", f"{1.938 + j * 0.1:.7f}") if stretch else xyz
                record = coords + "GRADIENT\n" + "0 0 0\n"*8 if energy is None else coords + f"ENERGY\n{energy}\n"
                if optimize and j == 0:
                    record += "RST\n3\n1 B 1.55 1 5\n2 A 115 1 5 6\n3 D 0 1 5 7 8\n"
                (work / f"{i}-{j}.pts").write_text(record)
                targets += f"points {i}-{j}.pts {weight}\n"
        (work / "targets").write_text(targets)
        (work / "ctrl").write_text(f"""{{FFPARAMS}}
[control]
verbosity 0
[files]
final saved.dat
{{MMOPT}}
[minimize]
rstmode constraints
{{FFERROR}}
[energy]
enabled {"off" if failure else "on"}
summary on
sia on
sia_matrix on
{options}
{{FFEVAL}}
{identities}
[parameters]
enable bond_k
[optgeo]
enabled {"on" if optimize else "off"}
""")
        if repeat:
            with (work / "ctrl").open("a") as ctrl:
                ctrl.write("{FFMANIP}\n[setprms]\nbond_k types c3 hc = 675.6\n{FFEVAL}\n[parameters]\nenable bond_k\n")
        proc = subprocess.run([exe, "targets", "ctrl"], cwd=work, text=True,
                              env=dict(os.environ, OMP_NUM_THREADS="1"),
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if failure:
            assert proc.returncode and failure in proc.stdout, proc.stdout[-1500:]
            return
        assert proc.returncode == 0, proc.stdout[-1500:]
        logs = work / "03.sumlogs"
        summary = "".join(p.read_text() for p in sorted(logs.glob("*.log")))
        sia = "".join(p.read_text() for p in logs.glob("*.sia"))
        values = list(map(float, proc.stdout.split("# STEP")[-1].splitlines()[2].split()[1:]))
        return values, summary, sia, (work / "saved.dat").read_text()


def close(actual, expected, tolerance=1e-9):
    assert math.isclose(actual, expected, rel_tol=tolerance, abs_tol=tolerance), (actual, expected)


def table(summary):
    lines = summary.split("# No eligible")[0].split("RMSE NAME")[1].split("\n\n")[0].strip().splitlines()
    return {key: [float(x) if x != "N/A" else None for x in fields[:4]]
            for key, *fields in (line.replace("#", "").split() for line in lines)}


def points(summary):
    return [list(map(float, row.split())) for row in
            summary.split("Residual\n")[1].split("# Maximum")[0].strip().splitlines()]


def matrix(sia):
    return [list(map(float, row.split())) for row in
            re.findall(r"(?m)^ +\d+ +\d+ +1 +[-0-9.]+E.*", sia)]


# The reference geometry cancels the MM energy exactly and has zero target.
values, summary, sia, saved = run(refs=True)
stats = table(summary)
assert list(stats) == ["2", "3", "ALL"]
assert stats["2"][:3] == [3, 4, 5.5]
assert stats["3"] == [2, 2, 101, 1]
assert stats["ALL"][:3] == [5, 6, None]
close(stats["2"][3], math.sqrt(19/4))
close(stats["ALL"][3], math.sqrt(21/6))
assert "relErr" not in summary and "logErr" not in summary
rows = points(summary)
assert [r[-1] for r in rows] == [-2.5, -0.5, 3.5, -1, 1]
assert sum(r[2]*r[-1] for r in rows[:3]) == 0
assert all(r[3]-r[4] == r[5] for r in rows)
assert "centered sensitivity" in sia and len(matrix(sia)) == 5
assert saved == run(options="reference explicit", refs=True)[3]

for scale in ("abs", "rel", "log"):
    args = dict(groups=[[(1, 1), (2, 2), (3, 1)]], refs=True, stretch=True)
    default = run(options="scale " + scale, **args)
    assert default == run(options="scale " + scale + "\nreference explicit", **args)
    assert table(default[1])["2"][0] == (2 if scale == "log" else 3)
    if scale != "abs":
        run(options=center + "\nscale " + scale, failure="requires scale abs")
for key, value in (("reference", "unknown"), ("reference", "centeredX"), ("scale", "absX")):
    run(options=f"{key} {value}", failure=f'Unknown value for {key}! Found "{value}".')

for mode, expected in (("weis", 3*math.sqrt(3.5)/2), ("we2is2", 3*3.5/4)):
    result = run(options=center + f"\nmode {mode}\nweight 3\nscale_fac 2")[0]
    close(result[0], expected, 0.0005)
    close(result[1], math.sqrt(3.5), 0.0005)

# Check the actual normalized Jacobian against fixed-coordinate differences.
for identity in (False, True):
    args = dict(stretch=True, identity=identity)
    _, summary, sia, _ = run(**args)
    jac = matrix(sia)
    assert len(jac) == 5 and len(jac[0]) == (7 if identity else 8)
    minus, plus = [run(delta=d, **args)[1] for d in (-1, 1)]
    assert table(minus)["2"][2] != table(plus)["2"][2]
    for row, left, right in zip(jac, points(minus), points(plus)):
        assert row[:2] == left[:2] == right[:2]
        close(row[3], math.sqrt(left[2]/6)*(right[-1]-left[-1])/2)
        assert not any(row[4:])
    shifted = [[(e + shift, w) for e, w in group] for group, shift in zip(fixture, (70, -300))]
    for other in (run(shifted, **args), run(refs=True, **args)):
        assert matrix(other[2]) == jac
        for a, b in zip(points(summary), points(other[1])):
            close(a[-1], b[-1])
        close(table(summary)["ALL"][3], table(other[1])["ALL"][3])

# Filters, cutoffs, missing targets and zero weights precede both means.
groups = [fixture[0] + [(None, 1), (-6, 0), (50, 1), (-50, 1)], fixture[1]]
options = center + "\nsets set0\nminfilter on\nminvalue -10\nmaxfilter on\nmaxvalue 0"
_, summary, sia, _ = run(groups, options, stretch=True)
assert list(table(summary)) == ["2", "ALL"]
assert matrix(sia) == matrix(run(fixture[:1], stretch=True)[2])
assert table(summary)["ALL"] == table(run(fixture[:1], stretch=True)[1])["ALL"]
_, summary, sia, _ = run(options=center + "\nwreference set_min\nwmaxene 0")
assert table(summary)["ALL"] == [2, 2, None, 0]
assert len(matrix(sia)) == 2 and all(not any(row[3:]) for row in matrix(sia))
assert table(run(options=center + "\nwmode uniform")[1])["ALL"][1] == 5
boltz = run(options=center + "\nwmode boltzmann\nwreference set_min\nwtemperature 1000")[1]
weights = [w * math.exp(-(e+9)/1.9872065) for e, w in fixture[0]]
close(table(boltz)["2"][1], sum(weights))
close(sum(w*r[-1] for w, r in zip(weights, points(boltz))), 0)

edges = [[(1, 0)], [(4, 3)], [(2, 1), (2, 1)], fixture[1]]
stats = table(run(edges)[1])
assert stats["2"] == [0, 0, None, None] and stats["3"][3] == stats["4"][3] == 0
close(stats["ALL"][3], math.sqrt(2/7))
_, summary, sia, _ = run(edges[:1])
assert "No eligible energy observations" in summary and not matrix(sia)
assert table(summary)["ALL"] == [0, 0, None, 0]

# The first geometry fails constrained optimization and must be omitted.
_, summary, sia, _ = run(fixture[:1], optimize=True)
assert table(summary)["2"][:2] == [2, 3]
assert [row[1] for row in matrix(sia)] == [2, 3]

# Re-evaluate the same penalty instance after editing a force constant.
before, after = run(stretch=True, repeat=True)[1].split("# Energy reference mode:")[1:]
assert table(before) == table(run(stretch=True)[1])
assert table(after) == table(run(stretch=True, delta=1)[1])

# One energy section pools its selected sets, preserving differences between
# their means. The effective weight sums are 4 and 2, respectively.
group = "reference group_centered"
values, summary, sia, _ = run(options=group, refs=True)
stats = table(summary)
offset = (4*5.5 + 2*101)/6
assert "group_centered sensitivity" in sia
assert "Energy reference mode: group_centered" in summary
assert stats["ALL"][:3] == [5, 6, None]
square = 0
for index, observations in enumerate(fixture, 2):
    close(stats[str(index)][2], offset)
    local = sum(w*(-e-offset)**2 for e, w in observations)
    close(stats[str(index)][3], math.sqrt(local/stats[str(index)][1]))
    square += local
close(stats["ALL"][3], math.sqrt(square/6))
close(values[1], math.sqrt(square/6), 0.0005)
for row, (energy, _) in zip(points(summary), fixture[0]+fixture[1]):
    close(row[-1], -energy-offset)

# Empty and unselected sets contribute nothing. A singleton still carries
# information when a second set supplies another observation.
selected = group + "\nsets set0 set1 set2"
groups = [[(0, 0)], [(1, 1)], [(5, 3)], [(100, 1)]]
_, summary, sia, _ = run(groups, selected)
assert list(table(summary)) == ["2", "3", "4", "ALL"]
assert table(summary)["2"] == [0, 0, None, None]
assert [r[-1] for r in points(summary)] == [3, -1]
assert [r[0] for r in matrix(sia)] == [3, 4]
assert table(run(groups, group + "\nsets set0")[1])["ALL"] == [0, 0, None, 0]
assert table(run(options=group + "\nsets set0")[1]) == table(run(fixture[:1])[1])
for scale in ("rel", "log"):
    run(options=group + "\nscale " + scale, failure="requires scale abs")

# The weighted derivative mean spans both sets, including a singleton.
args = dict(groups=[fixture[0], fixture[1][:1]], options=group, stretch=True, identity=True)
jac = matrix(run(**args)[2])
minus, plus = [points(run(delta=d, **args)[1]) for d in (-1, 1)]
assert len(jac) == len(minus) == len(plus) == 4 and jac[-1][3] != 0
for row, left, right in zip(jac, minus, plus):
    assert row[:2] == left[:2] == right[:2]
    close(row[3], math.sqrt(left[2]/5)*(right[-1]-left[-1])/2)

# Only the second set subtracts the reference geometry. Its reference
# derivative must be included before the shared mean is removed.
args.update(refs={1}, identity=False)
jac = matrix(run(**args)[2])
minus, plus = [points(run(delta=d, **args)[1]) for d in (-1, 1)]
assert len(jac) == 4
for row, left, right in zip(jac, minus, plus):
    close(row[3], math.sqrt(left[2]/5)*(right[-1]-left[-1])/2)
