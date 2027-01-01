"""Run python3 parameter_files.py /path/to/checkout /path/to/tests/2026/21.siapoints."""
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

root, fixture = (Path(arg).resolve() for arg in sys.argv[1:])
env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")


def run(work, commands, count):
    """Repeat the diphosphate set to generate independent PACs sharing atom types."""
    targets = "{TARGETS}\n" + "".join(
        f"[SET]\nname diphosphate{i}\ntopology sys.stop\npoints points\n" for i in range(count))
    (work / "targets").write_text(targets)
    (work / "ctrl").write_text("{FFPARAMS}\n[control]\npac_as_prms on\n{FFMANIP}\n[parameters]\nenable bond_k\n[files]\n" + commands)
    return subprocess.run([root / "bin/ffoptimize", "targets", "ctrl"], cwd=work, env=env,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)


with tempfile.TemporaryDirectory() as tmp:
    work = Path(tmp)
    (work / "sys.stop").symlink_to(fixture / "sys.stop")
    points = (fixture / "dataset/53.pts/drv1.pts").read_text()
    (work / "points").write_text(re.split(r"(?m)(?=^17 *$)", points)[1])
    proc = run(work, "load old.prms\n", 1)
    assert proc.returncode and "Loading global parameters is no longer supported" in proc.stdout, proc.stdout[-1500:]

    count = 64
    proc = run(work, "save snapshot.prms\namber snapshot.frcmod\n", count)
    assert proc.returncode == 0, proc.stdout[-1500:]
    assert "Save parameters file (save)" in proc.stdout and "Save AMBER parameters (amber)" in proc.stdout
    assert "BOND" in (work / "snapshot.frcmod").read_text()
    for name in ("snapshot.prms", "final.prms"):
        _, header, *rows = (work / name).read_text().splitlines()
        assert len(rows) > 999 and header == f"v1 {len(rows):05d}"
        charges = []
        for index, row in enumerate(rows, 1):
            fields, separator, comment = row.partition("#")
            columns = fields.split()
            assert len(columns) == 8 and columns[0] == f"{index:05d}", row
            if columns[1] == "pac":
                charges.append(comment.strip())
            else:
                assert not separator, row
        # The last of the 17 symmetry classes is fixed by the total charge.
        assert charges == [f"set {i} symmclass {j}" for i in range(1, count + 1) for j in range(1, 17)]

    # Only bond parameters change, so all AMBER self pairs must retain their input values.
    expected = {"CT": (1.908, 0.1094), "H1": (1.387, 0.0157), "O2": (1.6612, 0.21),
                "OS": (1.6837, 0.17), "P": (2.1, 0.2)}
    (work / "targets").write_text("{TARGETS}\n[SET]\ntopology sys.stop\npoints points\n")
    for mode in ("like-only", "all"):
        (work / "ctrl").write_text(f"""{{FFPARAMS}}
[control]
seed 22
nb_params {mode}
[files]
only_active off
amber {mode}-final.frcmod
{{FFERROR}}
[bonds]
enabled on
{{FFMANIP}}
[files]
amber {mode}-initial.frcmod
{{FFEVAL}}
[parameters]
enable bond_k
{{FFMANIP}}
[files]
amber {mode}-evaluated.frcmod
{{FFOPT}}
[parameters]
enable bond_k
[optgeo]
enabled off
[minimize]
method nlopt
nsteps 5
{{FFMANIP}}
[files]
amber {mode}-optimized.frcmod
""")
        proc = subprocess.run([root / "bin/ffoptimize", "targets", "ctrl"], cwd=work, env=env,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        assert proc.returncode == 0, proc.stdout[-1500:]
        for stage in ("initial", "evaluated", "optimized", "final"):
            amber = (work / f"{mode}-{stage}.frcmod").read_text()
            rows = amber.split("NONB\n")[1].strip().splitlines()
            actual = {atom: (float(radius), float(eps)) for atom, radius, eps in map(str.split, rows)}
            assert actual == expected, (mode, stage, actual)
