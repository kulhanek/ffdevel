"""From a built checkout run python3 ihess.py /path/to/checkout /path/to/tests/2026."""
from pathlib import Path
import os
import re
import subprocess
import sys
import tempfile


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


def run(bond="", angle="", only="on", summary="on", threads=1):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "sys.stop").symlink_to(diphosphate / "sys.stop")
        (work / "points").write_text("".join(points[:2]))
        targets = "{TARGETS}\n"
        for name in ("first", "second"):
            targets += f"[SET]\nname {name}\ntopology sys.stop\npoints points\n"
        (work / "targets").write_text(targets)
        ctrl = "{FFPARAMS}\n[control]\nverbosity 0\nseed 22\n{FFERROR}\n"
        expected = []
        for realm, option in (("Bond", bond), ("Angle", angle)):
            ctrl += f"[ihess]\nenabled on\nsummary {summary}\nonlyffopt {only}\nrealm {realm.lower()}_k\n"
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
                                stdout=subprocess.PIPE, text=True)
        assert result.returncode == 0, result.stdout[-1500:]
        logs = {}
        for path in (work / "03.sumlogs").glob("*.log"):
            log = path.read_text()
            check_tables(log, expected)
            logs[path.name] = log
        assert len(logs) == 3 and any("intermediate" in name for name in logs)
        return logs


with tempfile.TemporaryDirectory() as tmp:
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
