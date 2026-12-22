"""Run python3 constraints_openmp.py bin/ffoptimize tests/2026/22.ffoptimize-cst."""
from pathlib import Path
import os
import re
import subprocess
import sys
import tempfile


exe, data = (Path(arg).resolve() for arg in sys.argv[1:])
# Keep the entire target set and exercise initial, optimization and final evaluations.
control, changes = re.subn(r"(?m)^nsteps\s+\d+ *$", "nsteps 2", (data / "ffopt.in").read_text())
assert changes == 1


def run(threads):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        for name in ("dataset", "sys.stop", "targetsets.in"):
            (work / name).symlink_to(data / name)
        (work / "ffopt.in").write_text(control)
        env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE", OPENBLAS_NUM_THREADS="1")
        proc = subprocess.run([exe, "targetsets.in", "ffopt.in"], cwd=work, env=env, text=True,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=180)
        assert proc.returncode == 0 and "terminated normally" in proc.stdout, proc.stdout[-1500:]
        assert int(re.search(r"Number of threads:\s+(\d+)", proc.stdout)[1]) == threads
        counts = re.findall(r"^# +Number of (?:geometry optimizations .*?|gradient evaluations) +: +(\d+)",
                            proc.stdout, re.M)
        assert len(counts) == 3 and int(counts[2]) > 0
        print(threads, "threads, runs / failures / evaluations", *counts, flush=True)
        logs = sorted((work / "03.sumlogs").glob("*.log"))
        assert len(logs) >= 2
        return counts, [path.read_bytes() for path in logs], (work / "final.prms").read_bytes()


reference = run(1)
for threads in (2, 4, 20, 20, 20):
    assert run(threads) == reference, f"Inconsistent results with {threads} threads"
