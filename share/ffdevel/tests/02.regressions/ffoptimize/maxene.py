"""Run with python3 maxene.py /path/to/ffoptimize /path/to/tests/2026/13.amber-gbsa."""
from pathlib import Path
import os
import subprocess
import sys
import tempfile


exe, data = (Path(arg).resolve() for arg in sys.argv[1:])
with tempfile.TemporaryDirectory() as tmp:
    work = Path(tmp)
    (work / "sys.stop").symlink_to(data / "ch3cooh.stop")
    xyz = (data / "ch3cooh.xyz").read_text()
    (work / "data.pts").write_text("".join(xyz + f"ENERGY\n{e}\n" for e in (-108, -110, -107)))
    (work / "ctrl").write_text("""{FFPARAMS}
[control]
verbosity 0
{FFERROR}
[bonds]
enabled on
{FFEVAL}
[parameters]
enable bond_k
""")
    for shift, mode, cutoff in (("off", "auto", 2), ("on", "boltzmann", 2),
                                ("on", "auto", 0), ("off", "auto", -1)):
        (work / "targets").write_text(f"""{{TARGETS}}
[SET]
name acid
topology sys.stop
shift2zero {shift}
wmode {mode}
maxene {cutoff}
points data.pts
""")
        log = subprocess.check_output([exe, "targets", "ctrl"], cwd=work, text=True,
                                      env=dict(os.environ, OMP_NUM_THREADS="1"))
        marker = "Point weights after applying maxene"
        if cutoff < 0:
            assert marker not in log
            continue
        rows = log.split(marker)[1].splitlines()[2:5]
        energies, weights = zip(*(map(float, row.split()[1:]) for row in rows))
        assert energies == (2, 0, 3)
        assert weights[1:] == (1, 0)
        if mode == "boltzmann":
            assert 0 < weights[0] < 1
        else:
            assert weights[0] == (1 if cutoff == 2 else 0)
