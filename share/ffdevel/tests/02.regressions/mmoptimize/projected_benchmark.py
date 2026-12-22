"""Run python3 projected_benchmark.py CHECKOUT tests/2026 from a built checkout."""
from pathlib import Path
import os
import statistics
import subprocess
import sys
import tempfile

import numpy as np


root, fixtures = (Path(arg).resolve() for arg in sys.argv[1:])
acid = fixtures / "13.amber-gbsa"
dip = fixtures / "20.genpoints"
methods = ["harmonic", "AL", "PSD", "PLBFGS"]
results = {name: [] for name in methods}


def samples():
    mixed = (acid / "ch3cooh.xyz").read_text() + (
        "RST\n3\n1 B 1.55 1 5\n2 A 115 1 5 6\n3 D -179 1 5 7 8\n")
    yield "acid", acid / "ch3cooh.stop", mixed
    yield "duplicate", acid / "ch3cooh.stop", mixed.replace("RST\n3", "RST\n4")+"4 B 1.55 5 1\n"
    # Start all three runs from the first stored base geometry.
    base = (dip / "points-base.pts").read_text().splitlines()[:19]
    for order, name in enumerate(("base", "singlepert", "doublepert")):
        lines = (dip / f"points-{name}.pts").read_text().splitlines()
        rows = [line.split() for line in lines[23:27+order]]
        for row, target in zip(rows, ("179", "-180", "-180", "179")):
            row[2] = target
        if order == 2:
            small = [row.copy() for row in rows]
            for row in small[4:]:
                coords = np.array([line.split()[1:] for line in base[2:]], float)
                a, b, c, d = coords[np.array(row[3:], int)-1]
                axis = (c-b)/np.linalg.norm(c-b)
                x, y = np.cross(a-b, axis), np.cross(d-c, axis)
                value = np.degrees(np.arctan2(axis @ np.cross(x, y), x @ y))
                row[2] = str((value+190) % 360-180)
            yield "double10", dip / "sys.stop", "\n".join(base + ["RST", "6"] + [" ".join(r) for r in small])+"\n"
        yield name, dip / "sys.stop", "\n".join(base + ["RST", str(len(rows))] + [" ".join(r) for r in rows])+"\n"


def field(log, key):
    return log.split(key, 1)[1].splitlines()[0].split()


def align(xyz, ref):
    a, b = [v-v.mean(axis=0) for v in (xyz, ref)]
    u, _, vt = np.linalg.svd(a.T @ b)
    u[:, -1] *= np.linalg.det(u @ vt)
    return np.linalg.norm(a @ u @ vt-b)/np.sqrt(len(a)), u @ vt


def measure(work, name, top, pts):
    (work / "sys.stop").unlink(missing_ok=True)
    (work / "sys.stop").symlink_to(top)
    (work / "in.pts").write_text(pts)
    logs = subprocess.check_output([work / "bench"], cwd=work, text=True,
                                   env=dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")).split("METHOD ")[1:]
    assert len(logs) == 6

    assert "failed:" in logs[4] and "Restoration iteration limit" in logs[5]
    for method, log in zip(methods, logs):
        failed, calls, rank, time, energy, rms, peak, dist, ang, cond = map(float, field(log, "RESULT "))
        xyz = np.array(field(log, "XYZ "), float).reshape(-1, 3)
        mult = np.array(field(log, "MULT "), float)
        normal = np.array(field(log, "NORMAL "), float).reshape(-1, 3)
        if name == "acid":
            count, elapsed = map(float, field(log, "REPEAT "))
            assert count == 5*calls
            print(f"  Five silent {method} runs {count:g} MM {elapsed*1000:.3f} ms")
        results[method].append((1-failed, calls, time*1000))
        if not failed and method != "harmonic":
            assert max(dist, ang) <= 1e-6 and peak <= .001 and rms <= .001
        if method == "AL":
            ref, ref_normal = xyz, normal
            rows = log.split("LAMBDA\n")[-1].splitlines()[:len(mult)]
            lam = np.array([float(row.split()[-1]) for row in rows])
            print("  AL KKT RMS/max", *field(log, "MAXKKT = ")[1:])
        comparison = "-"
        if method.startswith("P"):
            assert not failed or name == "doublepert", log[-1200:]
            if not failed:
                rmsd, rot = align(xyz, ref)
                diff = np.max(abs(normal @ rot-ref_normal)) if rank < len(mult) else max(abs(mult-lam))
                comparison = f"{rmsd:.2e} {diff:.2e}"
                assert rmsd < .001 and diff < .02
            steps, rejects, initial = field(log, "initial corrections = ")
            cv, svd, rest, back = field(log, "merit backtracks = ")
            skips, resets = field(log, "history resets = ")
            work_counts = " ".join([cv, svd, rest, initial, back, steps, rejects, skips, resets])
        elif method == "AL":
            work_counts = f"{int(calls)+2} 2 -"
        else:
            work_counts = "-"
        print(f"{name} {method} {int(1-failed)} {energy:.8f} {rms:.2e} {peak:.2e} {dist:.2e} {ang:.2e} "
              f"{rank:g} {cond:.3f} {calls:g} {time*1000:.3f} {work_counts} | {comparison}")


with tempfile.TemporaryDirectory() as tmp:
    work = Path(tmp)
    subprocess.run(["gfortran", "-fopenmp", "-fcheck=all", "-I", root / "src/lib/ffdevel",
                    Path(__file__).with_suffix(".f90"), "-L", root / "lib", f"-Wl,-rpath,{root}/lib",
                    "-lffdevel", "-o", work / "bench"], check=True)
    print("case method OK energy RMS max dist rad rank cond MM ms CV SVD rest initial back steps rejects skips resets | RMSD dLambda/force")
    for args in samples():
        measure(work, *args)
    for name, rows in results.items():
        ok, calls, times = zip(*rows)
        print(name, sum(ok), "median/worst MM", statistics.median(calls), max(calls),
              "ms", round(statistics.median(times), 3), round(max(times), 3))
