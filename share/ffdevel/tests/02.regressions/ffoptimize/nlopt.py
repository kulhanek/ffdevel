"""Run python3 nlopt.py /path/to/checkout /path/to/tests/2026 after building."""
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile


root, fixtures = (Path(arg).resolve() for arg in sys.argv[1:])
fixture = fixtures / "14.ihess-new"


def run(options):
    """Fit force constants against fixed bond lengths for a flat objective."""
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "sys.stop").symlink_to(fixture / "sys.stop")
        points = (fixture / "dataset/52.minima/hess.pts").read_text()
        (work / "points").write_text(re.split(r"(?m)(?=^17 *$)", points)[1])
        (work / "targets").write_text("{TARGETS}\n[SET]\nname flat\ntopology sys.stop\npoints points\n")
        (work / "ctrl").write_text("""{FFPARAMS}
[control]
seed 22
{FFERROR}
[bonds]
enabled on
{FFOPT}
[parameters]
enable bond_k types OS P
enable bond_k types O2 P
[optgeo]
enabled off
[minimize]
method nlopt
nsteps 300
minerrorchange 0.000001
""" + options)
        return subprocess.run([root / "bin/ffoptimize", "targets", "ctrl"], cwd=work,
                              env=dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1"),
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)


steps = []
for options, expected in (("", 1e-8), ("[nlopt]\ninitialstep 0.05\n", 1e-8),
                          ("[nlopt]\ninitialstep 0.05\nxtol_rel 0.001\n", 1e-3)):
    result = run(options)
    assert result.returncode == 0, result.stdout[-1500:]
    assert "NLOPT_XTOL_REACHED" in result.stdout, result.stdout[-2500:]
    assert float(result.stdout.split("(xtol_rel) =")[-1].split()[0]) == expected

    final = result.stdout.split("Final results")[-1].split("NLOpt finished")[0]
    steps.append(int(re.search(r"(?m)^ +([0-9]+) +", final).group(1)))

# A looser tolerance must actually change the stopping point.
assert steps[2] < steps[1], steps

# Every algorithm accepts the shared default and a positive override.
for algorithm in ("LN_COBYLA", "LN_BOBYQA", "LN_NEWUOA", "LN_NELDERMEAD",
                  "LN_SBPLX", "GN_DIRECT", "GN_DIRECT_L"):
    for setting, expected in (("", 1e-8), ("xtol_rel 0.001\n", 1e-3)):
        result = run(f"[nlopt]\nalgorithm NLOPT_{algorithm}\n{setting}")
        assert result.returncode == 0, (algorithm, result.stdout[-1500:])
        actual = float(result.stdout.split("(xtol_rel) =")[-1].split()[0])
        assert actual == expected, (algorithm, actual, expected)

for invalid in ("0", "-1", "NaN", "Inf"):
    result = run(f"[nlopt]\nxtol_rel {invalid}\n")
    assert result.returncode != 0 and "xtol_rel must be" in result.stdout, result.stdout[-1000:]
