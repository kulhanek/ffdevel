"""Run with python3 constraints.py /path/to/ffoptimize /path/to/tests/2026/13.amber-gbsa."""
from pathlib import Path
import os
import re
import subprocess
import sys
import tempfile


exe, data = (Path(arg).resolve() for arg in sys.argv[1:])
plain = (data / "ch3cooh.xyz").read_text() + "ENERGY\n-110\n"
point = plain + "RST\n3\n1 B 1.55 1 5\n2 A 115 1 5 6\n3 D -179 1 5 7 8\n"
control = """{FFPARAMS}
[control]
verbosity 0
{MMOPT}
[minimize]
rstmode constraints
{FFERROR}
[bonds]
enabled on
summary on
sia on
onlyffopt off
{FFEVAL}
[parameters]
enable bond_k
[optgeo]
enabled on
"""


def run(points, threads, expected_failures=0, steps=None):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "sys.stop").symlink_to(data / "ch3cooh.stop")
        (work / "data.pts").write_text(points)
        (work / "targets").write_text("{TARGETS}\n[SET]\nname acid\ntopology sys.stop\npoints data.pts\n")
        ctrl = control.replace("[minimize]", f"[minimize]\nsteps {steps}") if steps else control
        (work / "ctrl").write_text(ctrl)
        result = subprocess.run([exe, "targets", "ctrl"], cwd=work, text=True, env=dict(os.environ, OMP_NUM_THREADS=str(threads)),
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        output = result.stdout
        assert "Failed constrained set/geometry" not in output
        assert "Cannot evaluate penalties" not in output and "STOP 1" not in output
        assert result.returncode == 0, output[-1500:]
        runs, failed, evals = map(int, re.findall(r"^# +Number of (?:geometry optimizations .*?|gradient evaluations) +: +(\d+)",
                                                  output, re.M))
        assert runs == points.count("ENERGY") and failed == expected_failures
        files = work / "03.sumlogs"
        return evals, next(files.glob("*.log")).read_text(), next(files.glob("*.sia")).read_text()


for projected in (False, True):
    if projected:
        control = control.replace("rstmode constraints", "rstmode constraints\ncstmode projected")
    single = run(point, 1)
    changed = point.replace("1.55", "1.56")
    pair = run(point+changed, 1)
    assert pair == run(point+changed, 2)
    assert pair[0] == single[0]+run(changed, 1)[0]
    assert "Sensitivity matrix rows = 14, columns = 5" in pair[2]
    baseline = run(plain, 1)[2]
    mixed = run(point*2+plain, 2)[2]
    assert "Sensitivity matrix rows = 21, columns = 5" in mixed
    # Failed attempts are counted. The next geometry still contributes to the report.
    invalid = point.replace("D -179 1 5 7 8", "B 1.57 1 5" if projected else "D 0 1 5 7 8")
    for threads in (1, 2):
        _, _, sia = run(invalid+plain, threads, expected_failures=1)
        assert sia == baseline
        evals, _, _ = run(point*2, threads, expected_failures=2, steps=1)
        assert evals == 2
    print("Constrained fitting and SIA checks passed. Pair evaluations", pair[0])

# SIAReg must inherit the same mask and avoid a second geometry evaluation.
control = control.replace("{FFEVAL}", "[siareg]\nenabled on\nsummary on\nrealm bond_k\n{FFEVAL}")
_, log, sia = run(invalid+plain, 2, expected_failures=1)
assert re.search(r"failed geometry optimizations +2 +1", log)
assert "Sensitivity matrix rows = 7, columns = 5" in sia
assert sia.count("installed common stage") == 1
