"""Run with python3 constraints.py /path/to/genpoints /path/to/tests/2026/20.genpoints."""
from pathlib import Path
import math
import re
import subprocess
import sys
import tempfile


exe, data = (Path(arg).resolve() for arg in sys.argv[1:])


def delta(a, b):
    return [x-y for x, y in zip(a, b)]


def cross(a, b):
    return [a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3)]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def torsion(i, j, k, l):
    axis = delta(k, j)
    unit = [v/math.sqrt(dot(axis, axis)) for v in axis]
    a, b = cross(delta(i, j), axis), cross(delta(l, k), axis)
    return math.atan2(dot(unit, cross(a, b)), dot(a, b))


for projected in (False, True):
    option = "cstmode projected\n" if projected else ""
    label = "Projected" if projected else "AL"
    rank = "tolerance-scaled" if projected else "normalized constraint"
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        for name in ("sys.stop", "sys.xyz"):
            (work / name).symlink_to(data / name)
        ctrl = (data / "genpts.in").read_text().replace("nsteps  8", "nsteps  3")
        grid = [-179, -59, 61]
        if projected:
            ctrl = ctrl.replace("nsteps  3", "nsteps  3\nstart 60")
            grid = [60, -180, -60]
        (work / "ctrl").write_text(ctrl + "\n[minimize]\nrstmode constraints\n" + option)
        log = subprocess.check_output([exe, "ctrl"], cwd=work, text=True)
        total = 0
        worst = 0
        for order, name in enumerate(("base", "singlepert", "doublepert")):
            text = (work / f"points-{name}.pts").read_text()
            records = re.split(r"(?m)^ +17 *\n", text)[1:]
            if order:
                expected = int(re.search(fr"Order {order} attempted = \d+ converged = (\d+)", log).group(1))
            else:
                expected = 9-log.count("Skipping failed optimization of point")
            assert len(records) == expected > 0
            total += expected
            assert f"Final {rank} rank = {4+order} / {4+order}" in log
            for record in records:
                lines = record.splitlines()
                point = int(lines[0].split()[1])-1
                coords = [list(map(float, s.split()[1:])) for s in lines[1:18]]
                targets = [179, grid[point%3], grid[point//3], 179]
                rows = lines[lines.index("RST")+2:]
                assert len(rows) == 4+order
                for index, row in enumerate(rows):
                    _, kind, degrees, *atoms = row.split()
                    assert kind == "D"
                    if index < 4:
                        assert abs(float(degrees)-targets[index]) < 1e-10
                    angle = torsion(*(coords[int(a)-1] for a in atoms))
                    worst = max(worst, abs(math.remainder(angle-math.radians(float(degrees)), 2*math.pi)))
        assert log.count(f"# {label} converged") == total
        assert log.count(f"# {label} failed") == log.count("Skipping failed")
        assert worst <= 1e-6
        print("Saved points and maximum torsion error (rad)", total, worst)
