"""Run python3 siareg.py /path/to/checkout /path/to/tests/2026/21.siapoints."""
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

root, fixture = (Path(arg).resolve() for arg in sys.argv[1:])
env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
with tempfile.TemporaryDirectory() as tmp:
    test = Path(tmp) / "siareg"
    subprocess.run(["gfortran", "-fopenmp", "-fcheck=all", "-ffpe-trap=invalid,zero,overflow",
                    "-I", root / "src/lib/ffdevel", Path(__file__).with_suffix(".f90"),
                    "-L", root / "lib", "-lffdevel", f"-Wl,-rpath,{root}/lib", "-o", test], check=True)
    subprocess.run([test], env=env, check=True)

# Use complete diphosphate records, including restraint and gradient data.
points = (fixture / "dataset/53.pts/drv1.pts").read_text()
records = re.split(r"(?m)(?=^17 *$)", points)[1:]
stage = """{FFOPT}
[parameters]
enable dih_v types OS P OS P
enable dih_v types P OS P O2
[optgeo]
enabled off
[minimize]
method nlopt
nsteps 8
intsamples 3
"""
energy = """[energy]
enabled on
sia on
mode we2is2
reference centered
"""
prior = "[siareg]\nenabled on\nsummary on\n"


def run(options="", stages=stage, physical=energy, failure=None, count=24):
    """Fit a fixed sample and return stdout and event files, or verify rejection."""
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "sys.stop").symlink_to(fixture / "sys.stop")
        (work / "points").write_text("".join(records[:count]))
        (work / "targets").write_text("{TARGETS}\n[SET]\ntopology sys.stop\npoints points\n")
        (work / "ctrl").write_text("{FFPARAMS}\n[control]\nseed 22\n{FFERROR}\n" +
                                  physical + options + "\n" + stages)
        proc = subprocess.run([root / "bin/ffoptimize", "targets", "ctrl"], cwd=work, env=env,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if failure:
            assert proc.returncode and failure in proc.stdout, proc.stdout[-1500:]
            return
        assert proc.returncode == 0, proc.stdout[-1500:]
        files = {p.name[9:]: p.read_text() for p in (work / "03.sumlogs").glob("*")}
        return proc.stdout, files


def values(log):
    """Return total and raw errors from the normal log."""
    line = log.split("#         Error")[-1].splitlines()[2]
    result = list(map(float, line.split()))
    assert all(map(math.isfinite, result))
    return result


def contribution(log):
    """Return full precision raw and weighted values."""
    return list(map(float, log.split("# SIAReg raw weighted")[1].splitlines()[0].split()))


def close(x, y, tol=1e-10):
    assert math.isclose(x, y, rel_tol=tol, abs_tol=tol), (x, y)


initial = "001-001-0.initial.log"
final = "001-001-2.final.log"
sia = initial.replace(".log", ".sia")
_, baseline = run()
_, disabled = run("[siareg]\nenabled off")
assert baseline[sia] == disabled[sia]
assert values(baseline[final]) == values(disabled[final])[:2]
assert baseline[final[:-3]+"prms"] == disabled[final[:-3]+"prms"]

for method in ("ism-l1", "ism-l2", "svd-l2", "spectral-floor"):
    config = prior + f"method {method}\nweight 2\nscale_fac 4\n"
    _, logs = run(config)
    assert logs[sia].split("# SIAReg installed")[0] == baseline[sia]
    assert sum(v.count("installed common stage") for v in logs.values()) == 1
    assert "pending generation " not in logs[final.replace(".log", ".sia")]
    for event in (initial, final):
        raw, weighted = contribution(logs[event])
        total, data, reported, scaled = values(logs[event])
        close(raw, reported, 1e-4)
        close(weighted, scaled, 1e-4)
        close(weighted, raw/2)
        close(total, data**2 + weighted, 2e-4)
    _, refreshed = run(config + "update summary")
    assert values(refreshed[final]) == values(logs[final])
    assert "deferred" in refreshed[final.replace(".log", ".sia")]
    assert "Active generation 1" in refreshed["001-001-1.intermediate.sia"]
    if method.startswith("ism"):
        _, legacy = run(f"[{method[-2:]}reg]\nenabled on\nonlyffopt on")
        _, ordinary = run(config + "max_factor 1")
        close(values(legacy[initial])[2], contribution(ordinary[initial])[0], 1e-5)

# Nonzero references survive stage changes. The second stage starts at the accepted point.
_, logs = run(prior + "reference initial\nmethod ism-l2\nupdate summary", stage*2)
close(contribution(logs[initial])[0], 0)
assert contribution(logs[final])[0] > 0
close(contribution(logs[final])[0], contribution(logs["002-001-0.initial.log"])[0], 1e-6)
assert sum(v.count("installed common stage") for v in logs.values()) == 2

# Zero objective weight, no text summary and non-native units.
_, logs = run("[siareg]\nenabled on\nweight 0\nmethod ism-l2\nparameter_scale realm\nscale_dih_v 2\nmax_factor 1")
close(values(logs[initial])[2], 0.125/8/4, 1e-6)
close(values(logs[initial])[3], 0)
assert values(logs[final])[:2] == values(baseline[final])
joint = stage.replace("[parameters]", "[parameters]\nenable angle_a0 types OS P O2")
scales = "parameter_scale realm\nscale_dih_v 1\nscale_angle_a0 5\n"
_, logs = run(prior + scales + "realm all\nmethod ism-l2\nmax_factor 1", joint)
row = next(line for line in logs[initial].split("# Scaled independent roots")[1].splitlines() if "angle_a0" in line)
close(float(row.split()[11]), 5)
close(contribution(logs[initial])[0], ((float(row.split()[10])/5)**2+0.125)/9, 1e-8)
_, active = run(prior + scales, joint)
_, selected = run(prior + scales + "context selected", joint)
assert contribution(active[initial]) != contribution(selected[initial])
_, tied = run(prior, stage.replace("[parameters]", "[identities]\ndih_v types OS P OS P = P OS P O2\n[parameters]"))
assert re.search(r"nuisance priors\) +4 +4 +0", tied[initial])
_, empty = run(prior + "realm bond_k")
close(contribution(empty[initial])[0], 0)

# Two physical blocks exercise combined-mode diagnostics and single-source weighting.
extra = energy + "[zgrad]\nenabled on\nsia on\nmode we2is2\n"
_, combined = run(prior + "source energy", physical=extra)
assert "combined data modes: SIAReg" in combined[sia]
_, single = run(prior)
close(contribution(single[initial])[0], contribution(combined[initial])[0])
_, heavier = run(prior, physical=energy+"weight 8\nscale_fac 2\n")
close(contribution(heavier[initial])[0], 2*contribution(single[initial])[0])

# Randomized trials retain a common generation even when reporting the mean.
shark = stage.replace("method nlopt", "method shark") + "[shark]\nnruns 2\nbestsol mean\n"
out, logs = run(prior + "update summary", shark)
assert "mean parameters from all 2 runs" in out
assert "installed common stage" in logs["001-0.initial.sia"]
assert all("Active generation 1" in text for name, text in logs.items()
           if name.endswith(".sia") and name != "001-0.initial.sia")

for option, message in (("source cvpgrad", "SIAReg unavailable"), ("threshold 1.1", "threshold must"),
                        ("onlyffopt off", "inactive columns"), ("parameter_scale realm", "Missing SIAReg"),
                        ("weight -1", "nonnegative"), ("power NaN", "finite"), ("method unknown", "Unknown SIAReg")):
    run(prior + option, failure=message)
run(prior, physical=energy.replace("sia on", "sia off"), failure="SIAReg unavailable")
run(prior, physical=energy.replace("we2is2", "weis"), count=1, failure="SIAReg unavailable")

# A single linear physical block freezes w/(2*s*RMS) at each event.
_, linear = run(prior + "update summary", physical=energy.replace("we2is2", "weis")+"weight 3\nscale_fac 2\n")
for event in (initial, final):
    diagnostic = linear[event] if event == initial else linear[event.replace(".log", ".sia")]
    block = next(line for line in diagnostic.splitlines() if line.startswith("# Block Energy"))
    close(float(block.split()[-1]), 3/(4*values(linear[event])[1]), 1e-4)

# Uniform rescaling changes sigma and c reciprocally for the relative floor.
_, scaled = run(prior + "parameter_scale realm\nscale_dih_v 2")
close(contribution(single[initial])[0], contribution(scaled[initial])[0])
# Inserting an earlier active column must preserve selected root references.
_, remapped = run(prior + "method ism-l2\nmax_factor 1\nreference initial", stage+joint)
close(contribution(remapped[final])[0], contribution(remapped["002-001-0.initial.log"])[0])
# An explicit configuration change captures new references.
_, reset = run(prior + "method ism-l2", stage+"{FFERROR}\n"+energy+prior+"reference initial\n"+stage)
close(contribution(reset["002-001-0.initial.log"])[0], 0)

# Compare small fits after the initial interpolation model has been constructed.
# Report physical errors separately because the total objectives differ.
fit_stage = stage.replace("nsteps 8", "nsteps 120").replace("intsamples 3", "intsamples 40")
fit_stage += "[nlopt]\nalgorithm NLOPT_LN_BOBYQA\ninitialstep 0.02\n"
print("Method              RMS energy    Weighted prior    Objective")
for method in ("none", "l1reg", "l2reg", "ism-l1", "ism-l2", "svd-l2", "spectral-floor"):
    config = ""
    if method.endswith("reg"):
        config = f"[{method}]\nenabled on\nonlyffopt on\n"
    elif method != "none":
        config = prior + f"method {method}\n"
    if config:
        config += "weight 2\nscale_fac 4\n"
    _, logs = run(config, fit_stage)
    start = values(logs[initial])
    result = values(logs[final])
    penalty = result[2]/2 if config else 0
    close(result[0], result[1]**2+penalty, 2e-4)
    assert result[0] < start[0], (method, start, result)
    print(f"{method:16} {result[1]:12.6f} {penalty:17.6f} {result[0]:12.6f}")
