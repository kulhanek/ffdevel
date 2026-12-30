"""From a built checkout run python3 ihess.py /path/to/checkout /path/to/tests/2026."""
from pathlib import Path
import os
import re
import subprocess
import sys
import tempfile

import numpy as np


root, fixtures = (Path(arg).resolve() for arg in sys.argv[1:])
diphosphate = fixtures / "14.ihess-new"
acid = fixtures / "13.amber-gbsa"
points = re.split(r"(?m)(?=^17 *$)", (diphosphate / "dataset/52.minima/hess.pts").read_text())[1:]
labels = "Hii(QM) Hii(MM) K(FF) Bond Angle Dih Improper Ele14 Rep14 Dis14 Ele Rep Dis SolEle SolNP Sum Diff".split()


def derivatives(work):
    exe = work / "ihess"
    lib = root / "lib"
    subprocess.run(["gfortran", "-fopenmp", "-fcheck=all", "-I", root / "src/lib/ffdevel",
                    Path(__file__).with_suffix(".f90"), "-L", lib, f"-Wl,-rpath,{lib}",
                    "-lffdevel", "-o", exe], check=True)
    xyz = work / "point.xyz"
    xyz.write_text("".join(points[0].splitlines(True)[:19]))
    subprocess.run([exe, diphosphate / "sys.stop", xyz], check=True)
    subprocess.run([exe, acid / "ch3cooh.stop", acid / "ch3cooh.xyz", "solvent"], check=True)


def manufactured(work):
    """Independent energy-gradient differences along Cartesian basis vectors."""
    exe = work / "diagnostic"
    lib = root / "lib"
    subprocess.run(["gfortran", "-fopenmp", "-fcheck=all", "-I", root / "src/lib/ffdevel",
                    Path(__file__).with_name("ihess_diagnostic.f90"), "-L", lib,
                    f"-Wl,-rpath,{lib}", "-lffdevel", "-o", exe], check=True)

    def coordinates(x):
        a, b = x[0]-x[1], x[2]-x[1]
        r, s = np.linalg.norm(a), np.linalg.norm(b)
        u, v = a/r, b/s
        cosine = u @ v
        sine = np.sqrt(1-cosine**2)
        left = (cosine*u-v)/(sine*r)
        right = (cosine*v-u)/(sine*s)
        zero = np.zeros(3)
        rows = np.array([[u, -u, zero], [zero, -v, v], [left, -left-right, right]])
        return np.array([r, s, np.arccos(cosine)]), rows.reshape(3, 9).T

    def fixture(x, slope, stiffness):
        q, jac = coordinates(x)
        inverse = np.linalg.pinv(jac)

        def gradient(y, k):
            values, columns = coordinates(y)
            return columns @ (slope+k*(values-q))

        def cartesian(k):
            dx = 1e-5*np.eye(9).reshape(9, 3, 3)
            return np.array([(gradient(x+h, k)-gradient(x-h, k))/2e-5 for h in dx]).T

        hess = cartesian(stiffness)
        correction = np.diag(inverse @ cartesian(0) @ inverse.T)
        normal = jac[:, 2]
        multiplier = normal @ (jac @ slope)/(normal @ normal)
        constrained = np.diag(inverse @ np.array([
            (coordinates(x+h)[1][:, 2]-coordinates(x-h)[1][:, 2])*multiplier/2e-5
            for h in 1e-5*np.eye(9).reshape(9, 3, 3)]).T @ inverse.T)
        data = np.r_[x.ravel(), jac @ slope, hess.ravel()]
        return " ".join(map(str, data))+"\n", correction, constrained, stiffness

    def evaluate(rotation, shift):
        x = np.array([[1.1, 0, 0], [0, 0, 0], [-0.4, 1.3, 0]])
        y = x + [[0.08, 0, 0], [0, 0, 0], [0, -0.07, 0.1]]
        qm = fixture(x @ rotation+shift, [0, 0, 3.5], np.array([10, 20, 30]))
        mm = fixture(y @ rotation+shift, [2, -4, -3], np.array([11, 19, 32]))
        log = subprocess.check_output([exe], input=qm[0]+mm[0], text=True)
        assert log.count("invalid Cartesian data") == 2
        assert "Unconstrained stationary MM, rank=0" in log
        assert "nonstationary" in log and "provenance unverified" in log
        assert abs(float(re.search(r"lambda=\s*(\S+)", log)[1])+3.5) < 1e-9
        assert float(re.findall(r"residual=\s*(\S+)", log)[2]) < 1e-12
        # Central differences are second order. Allow truncation at 2h and
        # roundoff in the independent 1e-5 Cartesian reference for small terms.
        steps = np.array([float(line.split()[-1]) for line in log.splitlines() if "stepcheck" in line])
        np.testing.assert_allclose(steps, np.repeat(mm[1], 3), rtol=1e-5, atol=1e-6)
        tables = log.split("# Index   Type")[1:5]
        results = []
        for mode in (1, 2):
            rows = [line for table in tables[mode-1::2] for line in table.splitlines()[1:]
                    if re.match(r"^ +\d", line)]
            values = np.array([list(map(float, line.split()[-9:])) for line in rows])
            for side, offset in ((qm, 0), (mm, 3)):
                raw = side[3]+side[1]
                expected = np.column_stack((raw, side[mode], raw-side[mode]))
                np.testing.assert_allclose(values[:, offset:offset+3], expected, atol=1e-6, rtol=1e-5)
            np.testing.assert_allclose(values[:, 7], values[:, 6]-values[:, 8], atol=1e-8)
            results.append(values)
        assert np.min(results[0][:, 1:5:3]) < -0.01 and np.max(results[0][:, 1:5:3]) > 0.01
        return results

    reference = evaluate(np.eye(3), 0)
    rotated = evaluate(np.linalg.qr(np.random.default_rng(42).normal(size=(3, 3)))[0], [2, -4, 5])
    np.testing.assert_allclose(rotated, reference, atol=1e-6, rtol=1e-5)


def check_tables(log, expected):
    lines = log.splitlines()
    found = []
    ordinary = []
    for i, line in enumerate(lines):
        if line.startswith("# Individual "):
            ordinary = []
            for row in lines[i+4:]:
                if row.startswith("#"):
                    break
                ordinary.append(row.split())
        if " Hii decomposition" not in line:
            continue
        realm = line.split()[1]
        found.append(realm)
        assert line == f"# {realm} Hii decomposition"
        joins = 1 if realm == "Bond" else 2
        upper = "# " + "-"*27 + (" = " + "-"*29)*joins
        lower = "# ---- ---- ---- ------ -----" + " = ------ ---- ---- ------ -----"*joins
        assert lines[i+1] == upper + " " + "-"*(10*len(labels)-1)
        assert lines[i+2].split()[-len(labels):] == labels
        assert lines[i+3] == lower + " ---------"*len(labels)
        assert len(lines[i+2]) == len(lines[i+3])
        for offset, old in enumerate(ordinary):
            row = lines[i+4+offset]
            assert len(row) == len(lines[i+3]), (row, len(row), len(lines[i+3]))
            fields = row.split()
            assert all(re.fullmatch(r"-?\d+\.\d{2}", v) for v in fields[-len(labels):-1])
            assert fields[:-len(labels)] == old[:-3]
            q, m, k, *parts, total, diff = map(float, fields[-len(labels):])
            assert abs(float(old[-3])-q) < 0.00501 and abs(float(old[-2])-m) < 0.00501
            # Each printed contribution and the total can round by half a cent.
            assert abs(sum(parts)-total) <= 0.005*(len(parts)+1) + 1e-10
            assert k > 0 and total == m and abs(diff) <= 1e-8*(1+sum(map(abs, parts)))
            assert parts[-2:] == [0, 0]
        end = i+4+len(ordinary)
        assert end == len(lines) or not re.match(r"^ +\d", lines[end])
    assert found == expected*4, found


def check_sia(report):
    """Check selected topology indices, weighted RMSE scaling and combined rank."""
    assert "# Combined rank = 2 of 2" in report
    assert report.count("Geometry relaxation omitted.") == 2
    for column, (realm, indices) in enumerate((("Bonds", [2, 4, 6, 9]), ("Angles", [5]))):
        section = report.split(f"# IH({realm}) (fixed-geometry approximation)", 1)[1]
        assert f"rows = {4*len(indices)}, columns = 2" in section.split("# Global ID")[0]
        lines = section.split("# Global ID", 1)[1].splitlines()[1:]
        # Both sets have the same two geometries, with weights 1 and 4.
        normalizer = 10*len(indices)
        first = {}
        for target in (1, 2):
            for point in (1, 2):
                for index in indices:
                    fields = lines.pop(0).split()
                    assert list(map(int, fields[:3])) == [target, point, index]
                    values = list(map(float, fields[3:]))
                    assert len(values) == 2
                    if target == 1:
                        first[point, index] = values
                        assert abs(values[column]*normalizer**0.5 - 1) < 0.05
                    else:
                        for value, reference in zip(values, first[point, index]):
                            assert abs(value - 2*reference) < 1e-7


def check_diagnostics(log):
    assert "QM N/A (QM gradient not available)" in log
    assert "CV rank=1/2" in log and "not unique" in log
    assert "no active constraints" in log and "rel=N/A" in log
    assert "Approximate harmonic restraints" in log
    assert not re.search(r"\b(nan|inf)\b", log, re.I)
    for realm, count in (("angle_k", 1), ("bond_k", 4)):
        for mode, paired in (("full", 3), ("constraints", 2)):
            tables = re.split(r"# Realm "+realm+r" +mode "+mode+" ", log)[1:]
            assert len(tables) == 4
            differences, weights = [], []
            for point, table in enumerate(tables):
                rows = table.split("# Index   Type")[1].splitlines()[1:1+count]
                for row in rows:
                    fields = row.split()[-9:]
                    if point in (0, 2):
                        assert float(fields[1]) == 0 and fields[0] == fields[2]
                    if point == 3 or (point == 1 and mode == "constraints"):
                        assert fields[-2:] == ["N/A", "N/A"]
                        continue
                    differences.append(list(map(float, fields[-3:])))
                    weights.append([1, 1, 4, 4][point])
            expected = np.sqrt(np.average(np.square(differences), axis=0, weights=weights))
            pattern = rf"# Paired {realm} +{mode} eligible={4*count} paired={paired*count}\n# RMS Delta .*?\)(.*)"
            actual = list(map(float, re.search(pattern, log)[1].split()))
            np.testing.assert_allclose(actual, expected, rtol=1e-8, atol=1e-9)


def run(bond="", angle="", only="on", summary="on", threads=1, sia=False, diagnostic="", mixed=False, bond_realm="bond_k"):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "sys.stop").symlink_to(diphosphate / "sys.stop")
        (work / "points").write_text("".join(points[:2]))
        targets = "{TARGETS}\n"
        for name in ("first", "second"):
            weight = 4 if sia and name == "second" else 1
            if mixed:
                # A loaded zero gradient, a nonzero gradient and a missing record.
                zero = "GRADIENT\n"+"0 0 0\n"*17
                nonzero = "GRADIENT\n1 2 3\n"+"0 0 0\n"*16
                duplicate = "RST\n2\n1 A 140 6 9 10\n2 A 140 6 9 10\n"
                first = points[0].replace("HESSIAN", duplicate+zero+"HESSIAN")
                second = points[1].replace("HESSIAN", nonzero+"HESSIAN") if name == "first" else points[1]
                (work / name).write_text(first+second)
            source = name if mixed else "points"
            targets += f"[SET]\nname {name}\ntopology sys.stop\npoints {source} {weight}\n"
        (work / "targets").write_text(targets)
        ctrl = "{FFPARAMS}\n[control]\nverbosity 0\nseed 22\n{FFERROR}\n"
        expected = []
        for realm, option in (("Bond", bond), ("Angle", angle)):
            realm_key = bond_realm if realm == "Bond" else "angle_k"
            ctrl += f"[ihess]\nenabled on\nsummary {summary}\nonlyffopt {only}\nrealm {realm_key}\n"
            if sia:
                ctrl += "sia on\nsia_matrix on\n"
            if diagnostic:
                mode = diagnostic[realm] if isinstance(diagnostic, dict) else diagnostic
                ctrl += f"corrdiag {mode}\n"
            if option:
                ctrl += f"decomposition {option}\n"
            if option == summary == "on":
                expected.append(realm)
        ctrl += """{FFOPT}
[parameters]
enable bond_k types OS P
enable angle_k types P OS P
[optgeo]
enabled on
[minimize]
method shark
nsteps 3
intsamples 1
[shark]
algorithm CMA-ES
nruns 1
"""
        (work / "ctrl").write_text(ctrl)
        result = subprocess.run([root / "bin/ffoptimize", "targets", "ctrl"], cwd=work,
                                env=dict(os.environ, OMP_NUM_THREADS=str(threads)),
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if bond_realm == "bond_r0":
            assert result.returncode != 0 and "Unknown value for realm" in result.stdout
            return
        if diagnostic == "invalid":
            assert result.returncode != 0 and "Unknown value for corrdiag" in result.stdout
            return
        assert result.returncode == 0, result.stdout[-1500:]
        logs = {}
        if sia:
            reports = list((work / "03.sumlogs").glob("*.sia"))
            assert len(reports) == 3
            for report in reports:
                check_sia(report.read_text())
                logs[report.name] = report.read_text()
        for path in (work / "03.sumlogs").glob("*.log"):
            log = path.read_text()
            check_tables(log, expected)
            if diagnostic == "both" and summary == "on":
                check_diagnostics(log)
                log = re.sub(r"# Internal Hessian geometric correction[\s\S]*?\n# Index   Type.*?\n(?: +[0-9].*?\n)*",
                             "", log)
                log = re.sub(r"(?m)^# (?:Paired |RMS Delta |Uncorrected decomposition).*\n", "", log)
            elif isinstance(diagnostic, dict):
                assert log.count("geometric correction") == 8
                assert log.count("# RMS Delta DeltaC CorrD") == log.count(") N/A") == 2
                assert "# Paired angle_k constraints eligible=4 paired=0" in log
                assert "# Paired bond_k  full eligible=16 paired=0" in log
            else:
                assert "geometric correction" not in log
            logs[path.name] = log
        assert len(logs) == (6 if sia else 3) and any("intermediate" in name for name in logs)
        return logs


with tempfile.TemporaryDirectory() as tmp:
    manufactured(Path(tmp))
    derivatives(Path(tmp))
baseline = run()
assert baseline == run("off", "off")
both = run("on", "on")
assert both == run("on", "on", threads=2)
for name, log in both.items():
    stripped = re.sub(r"\n# (Bond|Angle) Hii decomposition\n(?:# .*\n){3}(?: +\d.*\n)*", "", log)
    assert stripped == baseline[name]
run("on", "off", only="off")
run("off", "on")
run("on", "on", summary="off")

run(sia=True)

plain = run("on", "on", sia=True, mixed=True, diagnostic="none")
assert plain == run("on", "on", sia=True, mixed=True, diagnostic="both")
run(summary="off", diagnostic="both")
run(diagnostic={"Bond": "full", "Angle": "constraints"})
run(diagnostic="invalid")
run(bond_realm="bond_r0")
