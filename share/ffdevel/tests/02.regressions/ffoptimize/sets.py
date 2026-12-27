"""Run python3 sets.py bin/ffoptimize tests/2026/13.amber-gbsa."""
from pathlib import Path
import os
import math
import re
import subprocess
import sys
import tempfile


exe, data = (Path(arg).resolve() for arg in sys.argv[1:])


def run(errors, names=("first", "second"), failure=None, optimize=False):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "sys.stop").symlink_to(data / "ch3cooh.stop")
        xyz = (data / "ch3cooh.xyz").read_text()
        # Identical coordinates cancel the MM energy against the reference.
        targets = "{TARGETS}\n"
        for index, name in enumerate(("ref", *names)):
            energy = (-110, -107, -103)[index]
            (work / f"{index}.pts").write_text(xyz + f"ENERGY\n{energy}\n")
            reference = "references ref" if index else "isreference on"
            targets += f"[SET]\nname {name}\ntopology sys.stop\n{reference}\npoints {index}.pts\n"
        (work / "targets").write_text(targets)
        (work / "ctrl").write_text(f"""{{FFPARAMS}}
[control]
verbosity 0
{{FFERROR}}
{errors}
{{FFEVAL}}
[parameters]
enable bond_k
[optgeo]
enabled {"on" if optimize else "off"}
""")
        proc = subprocess.run([exe, "targets", "ctrl"], cwd=work, text=True,
                              env=dict(os.environ, OMP_NUM_THREADS="1"),
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if failure:
            assert proc.returncode and failure in proc.stdout, proc.stdout[-1200:]
        else:
            assert proc.returncode == 0, proc.stdout[-1200:]
        logs = work / "03.sumlogs"
        return proc.stdout, "".join(p.read_text() for p in logs.glob("*.log")), \
            "".join(p.read_text() for p in logs.glob("*.sia"))


def values(output):
    return list(map(float, output.split("# STEP")[-1].splitlines()[2].split()[1:]))


energy = "[energy]\nenabled on\n"
default = values(run(energy)[0])
assert default == values(run(energy + "sets second ref first")[0])
assert math.isclose(default[1], math.sqrt(29), rel_tol=1e-5)

output, summary, sia = run(energy + "sets first\nsummary on\nsia on\nsia_matrix on")
assert values(output) == [3, 3]
assert re.findall(r"(?m)^ *([23]) +1 +1\.000 ", summary) == ["2"]
assert "Sensitivity matrix rows = 1," in sia
assert re.search(r"(?m)^ +2 +1 +1 +0\.00000000E", sia)

# Overlapping instances have independent denominators, weights and selections.
output, _, _ = run(energy + "sets first second\n" + energy +
                   "sets second\nweight 2\n[mue]\nenabled on\nsets first")
total, both, second, maximum = values(output)
assert both == default[1] and second == 7 and maximum == 3
assert math.isclose(total, math.sqrt(29) + 17, rel_tol=1e-4)

for selection, message in (("sets", "requires target set names"),
                           ("sets FIRST", "Unknown target set name"),
                           ("sets first first", "Repeated target set name")):
    run(energy + selection, failure=message)
run(energy + "sets first", ("first", "first"), failure="Ambiguous target set name")
for penalty in ("l1reg", "l2reg"):
    run(f"[{penalty}]\nsets first", failure="not supported for regularization")

# The shared point summary and geometry SIA must retain the global set index.
_, summary, sia = run("[bonds]\nenabled on\nsets second\nsummary on\nsia on\nsia_matrix on",
                      optimize=True)
assert re.findall(r"\[SET#(\d+)\]", summary) == ["00003"]
assert "Sensitivity matrix rows = 7," in sia
assert re.findall(r"(?m)^ +([123]) +1 +\d+ +[-0-9.]+E", sia)[:7] == ["3"] * 7
