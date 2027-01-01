"""Run python3 selection.py /path/to/checkout /path/to/tests/2026/21.siapoints."""
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

root, fixture = (Path(arg).resolve() for arg in sys.argv[1:])
env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")


def select(work, selection, failure=None):
    """Evaluate one types selector and check its result or expected diagnostic."""
    (work / "ctrl").write_text("{FFEVAL}\n[parameters]\nenable " + selection + "\n")
    proc = subprocess.run([root / "bin/ffoptimize", "targets", "ctrl"], cwd=work, env=env,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if failure:
        assert proc.returncode and failure in proc.stdout, proc.stdout[-1500:]
    else:
        assert proc.returncode == 0, proc.stdout[-1500:]
        return {" ".join(row[3:9]) for line in proc.stdout.splitlines()
                if len(row := line.split()) >= 9 and row[1:3] == ["T", "----"]}


with tempfile.TemporaryDirectory() as tmp:
    work = Path(tmp)
    (work / "sys.stop").symlink_to(fixture / "sys.stop")
    points = (fixture / "dataset/53.pts/drv1.pts").read_text()
    (work / "points").write_text(re.split(r"(?m)(?=^17 *$)", points)[1])
    (work / "targets").write_text("{TARGETS}\n[SET]\ntopology sys.stop\npoints points\n")
    select(work, "dih_v types P OS P", "Missing atom type")
    select(work, "dih_v types P OS P XX", "Unknown atom type XX")
    select(work, "bond_k types XX P", "Unknown atom type XX")
    select(work, "angle_k types OS P O2 P", "Unexpected argument")
    select(work, "dih_v types P OS P O2 pn bad", "Invalid periodicity")
    assert select(work, "bond_k types P OS") == {"bond_k OS P -- -- 0"}
    assert select(work, "angle_k types O2 P OS") == {"angle_k OS P O2 -- 0"}
    assert select(work, "dih_v types O2 P OS P pn 3") == {"dih_v P OS P O2 3"}
    assert select(work, "dih_v types P OS P O2") == {f"dih_v P OS P O2 {n}" for n in range(1, 5)}
