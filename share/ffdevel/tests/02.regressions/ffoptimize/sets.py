"""Run python3 sets.py bin/ffoptimize tests/2026/13.amber-gbsa."""
from pathlib import Path
import os
import math
import re
import subprocess
import sys
import tempfile


exe, data = (Path(arg).resolve() for arg in sys.argv[1:])


def run(errors, names=("first", "second"), failure=None, optimize=False, weights=(1, 1, 1)):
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
            targets += f"[SET]\nname {name}\ntopology sys.stop\n{reference}\npoints {index}.pts {weights[index]}\n"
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
assert values(run(energy + "mode weis")[0]) == default
assert values(run(energy + "mode we2is2")[0]) == [29, default[1]]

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

    run(f"[{penalty}]\nmode we2is2", failure="Only mode weis")
    run(f"[{penalty}]\nenabled on\nmode weis\nrealm bond_k")

for key in ("scale_fac", "weight"):
    for invalid in (-1, 0):
        run(energy + f"{key} {invalid}", failure=f"{key} must be positive")

# Each unit mode spans the five independent bond constants. The mean L2
# penalty contributes weight / (scale_fac * 5) in every direction.
_, _, sia = run((energy + "sia on\n") * 2 +
                "[l2reg]\nenabled on\nrealm bond_k\nweight 2\nscale_fac 4")
rows = sia.split("Reg step^2  (symmetric local change)")[-1].splitlines()[1:6]
assert len(rows) == 5
for row in rows:
    assert list(map(float, row.split()[2:])) == [0, 0.1]

# The shared point summary and geometry SIA must retain the global set index.
_, summary, sia = run("[bonds]\nenabled on\nsets second\nsummary on\nsia on\nsia_matrix on",
                      optimize=True)
assert re.findall(r"\[SET#(\d+)\]", summary) == ["00003"]
assert "Sensitivity matrix rows = 7," in sia
assert re.findall(r"(?m)^ +([123]) +1 +\d+ +[-0-9.]+E", sia)[:7] == ["3"] * 7

# Each set contains one point, with referenced energies 3 and 7.
# A common origin therefore changes the relative weights across sets.
both = energy + "sets first second\n"
output, summary, sia = run(both + "summary on\n" + both + "wmode uniform\n" +
                           both + "wmode boltzmann\nwtemperature 1000\nwreference selected_min\n" +
                           both + "wmode boltzmann\nwreference set_min\n" +
                           both + "wmaxene 3\nwreference target\nsia on\nsia_matrix on\n",
                           weights=(1, 2, 6))
_, auto, uniform, boltzmann, per_set, cutoff = values(output)
assert math.isclose(auto, math.sqrt(39), rel_tol=1e-5)
assert uniform == default[1] and per_set == auto and cutoff == 3
ratio = 3 * math.exp(-4 / (0.0019872065 * 1000))
assert math.isclose(boltzmann, math.sqrt((9 + 49 * ratio) / (1 + ratio)), rel_tol=1e-5)
assert "Sensitivity matrix rows = 1," in sia
assert re.search(r"Final RMSE .*?= +6\.245 ", summary)
assert values(run(both + "wmode uniform", weights=(1, 0, 4))[0])[1] == 7
assert values(run(both + "wreference selected_min\nwmaxene 0")[0])[1] == 3
assert values(run(both + "wreference target\nwmaxene 2")[0])[1] == 0

# Scaling every point weight must leave both the objective and summary unchanged.
for penalty, optimize in (("zgrad", False), ("rmsd", True)):
    control = f"[{penalty}]\nenabled on\nsummary on\nsets first second\n"
    unit = run(control, optimize=optimize)
    scaled = run(control, optimize=optimize, weights=(1, 4, 4))
    assert values(unit[0])[1] > 0
    assert values(unit[0]) == values(scaled[0])
    label = r"Final error \(weighted per geometry\)" if penalty == "zgrad" else "Final weighted error"
    reported = re.findall(label + r" += +([0-9.]+)", scaled[1])
    assert len(reported) == (1 if penalty == "zgrad" else 2)
    assert all(math.isclose(float(x), values(scaled[0])[1], abs_tol=0.001) for x in reported)

for option, message in (("mode other", "Unknown value for mode"),
                        ("wmode other", "Unknown value for wmode"),
                        ("wreference other", "Unknown value for wreference"),
                        ("wtemperature 0", "wtemperature must be positive")):
    run(energy + option, failure=message)
