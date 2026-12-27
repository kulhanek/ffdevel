"""From a built checkout run python3 constraints.py /path/to/checkout /path/to/tests/2026."""
from pathlib import Path
import math
import re
import subprocess
import sys
import tempfile


root, fixtures = (Path(arg).resolve() for arg in sys.argv[1:])
acid = fixtures / "13.amber-gbsa"
xyz = (acid / "ch3cooh.xyz").read_text()
mixed = ["B 1.55 1 5", "A 115 1 5 6", "D -179 1 5 7 8"]
exact = "rstmode constraints\n"


def run(rows, controls=exact, fail=None, coords=xyz, solvent=False):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "sys.stop").symlink_to(acid / "ch3cooh.stop")
        if rows:
            coords += f"RST\n{len(rows)}\n" + "".join(f"{i} {row}\n" for i, row in enumerate(rows, 1))
        (work / "in.pts").write_text(coords)
        ctrl = "[files]\ntopology sys.stop\ninput in.pts\nfinal out.pts\nptsformat on\n"
        if controls is not None:
            ctrl += "[minimize]\n" + controls
        if solvent:
            ctrl += (acid / "solv.in").read_text()
        (work / "ctrl").write_text(ctrl)
        res = subprocess.run([root / "bin/mmoptimize", "ctrl"], cwd=work, text=True,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        log = res.stdout
        out = work / "out.pts"
        if "trajsamples 1" in (controls or ""):
            frames = (work / "traj.xyz").read_text().splitlines()
            assert len(frames) == 10*(int(re.search(r"initial corrections = (\d+)", log).group(1))+1)
            for i in range(0, len(frames), 10):
                coords = [list(map(float, s.split()[1:])) for s in frames[i+2:i+10]]
                assert abs(math.dist(coords[0], coords[4])-1.55) < 3e-6
        if fail:
            assert res.returncode and fail in log and not out.exists(), log[-1400:]
            assert "# AL converged" not in log and "SIGFPE" not in log
            return log
        assert res.returncode == 0, log[-1400:]
        pts = out.read_text()
        if rows and controls and exact in controls:
            projected = "cstmode projected" in controls
            assert ("# Projected converged" if projected else "# AL converged") in log
            key = "MAXPROJ" if projected else "MAXKKT"
            eta, rms, peak = map(float, re.search(key+r" = (.*)", log).group(1).split())
            assert eta <= 1 and rms <= 0.001 and peak <= 0.001
            saved = pts.split("RST\n")[1].splitlines()[1:]
            assert len(saved) == len(rows)
            for record, row in zip(saved, rows):
                _, kind, target, *atoms = record.split()
                original = row.split()
                assert kind == original[0] and atoms == original[2:]
                assert abs(float(target)-float(original[1])) < 1e-12
        else:
            assert "# Projected " not in log and "# AL " not in log and "Augmented Lagrangian" not in log
        return log, pts


def benchmark():
    # Report the last optimizer gradient (harmonic) or KKT residual (AL).
    for controls in ("", exact, exact+"[al-constraints]\nal_mu_dist 500\nal_mu_ang 500\n"):
        for target in (1.55, 1.56):
            rows = [f"B {target} 1 5", *mixed[1:]]
            log, pts = run(rows, controls)
            energy = float(pts.split("ENERGY\n")[1].split()[0])
            if controls:
                count = int(re.search(r"gradient evaluations = (\d+)", log).group(1))
                final = log.split("# AL outer solves")[0].splitlines()[-1].split()
                dist, angle, rms, peak = map(float, final[4:8])
            else:
                final = log.split("Final results")[-1].split("Geometry Restraint Summary")[0]
                fields = re.findall(r"^ +\d+ +[-.0-9]+ .*$", final, re.M)[-1].split()
                count = int(fields[0])
                rms, peak = map(float, fields[5:7])
                dev = [abs(float(x)) for x in re.findall(r"^ +\d+ [BAD] +\S+ +\S+ +(\S+)", log, re.M)]
                dist, angle = dev[-3], max(dev[-2:])
            print("Target, E_MM, evaluations, A, degrees, RMS, max",target,energy,count,dist,angle,rms,abs(peak))


with tempfile.TemporaryDirectory() as tmp:
    exe = Path(tmp) / "constraints"
    subprocess.run(["gfortran", "-fopenmp", "-fcheck=all", "-ffpe-trap=invalid,zero,overflow",
                    "-I", root / "src/lib/ffdevel", Path(__file__).with_suffix(".f90"),
                    "-L", root / "lib", f"-Wl,-rpath,{root}/lib", "-lffdevel", "-o", exe], check=True)
    unit = subprocess.check_output([exe], text=True)
    print(unit.splitlines()[0])
    last = unit.split("# CV TYPE")[1].splitlines()[1].split()
    assert abs(float(last[-1])+20) < 2e-6
    print("Diatomic lambda", last[-1])
    subprocess.run(["gfortran", "-fopenmp", "-fcheck=all", "-I", root / "src/lib/ffdevel",
                    Path(__file__).with_name("projected.f90"), "-L", root / "lib",
                    f"-Wl,-rpath,{root}/lib", "-lffdevel", "-o", exe], check=True)
    subprocess.run([exe], check=True)

for controls, expected in [(None, "l-bfgs (default)"), ("", "l-bfgs (default)"),
                           ("method l-bfgs\n", "l-bfgs"), ("method steepest-descent\nsteps 1\n", "steepest-descent")]:
    log, _ = run([], controls)
    line = next(line for line in log.splitlines() if "Energy minimization method (method)" in line)
    assert line.split("=")[1].strip() == expected
run([], "method steepest-descent-extra\n", "Unknown value for method")
assert run([], None)[1] == run([])[1]
assert run([], "method steepest-descent\nsteps 1\n")[1] == run([], exact+"method steepest-descent\nsteps 1\n")[1]
assert run(mixed, "")[1] == run(mixed, "rstmode restraints\n")[1]
assert run(mixed, "drvsteps 4\n")[1] == run(mixed, "rstmode restraints\ndrvsteps 4\n")[1]
for row in [mixed[0], "A 120 1 5 6", mixed[2], "D 179 1 5 7 8"]:
    run([row])
log, pts = run(mixed, exact+"minenergychange 100000\n")
assert "minenergychange ignored" in log
run(mixed, solvent=True)
run(["B 1.550000123 1 5"])
log, _ = run([mixed[0], "B 1.55 5 1"])
assert "Final normalized constraint rank = 1 / 2" in log and "nonunique" in log
run([mixed[0], "B 1.54 1 5"], fail="Conflicting duplicate")
run(["D 0 1 5 7 8"], fail="Antipodal")
run(["A 180 1 5 6"], fail="Invalid target")
run(["B 1 1 1"], fail="repeated atom")
run(["D 0 1 5 7 9"], fail="atom index")
run(mixed, exact+"minenergychange 1e5\n[al-constraints]\nal_maxiter 1\n", "Maximum AL outer")
run(mixed, exact+"steps 2\n", "budget exhausted")
x = [list(map(float, s.split()[1:])) for s in xyz.splitlines()[2:]]
run([f"B {math.dist(x[0],x[4])} 1 5"], exact+"steps 1\n", "budget exhausted")
for option, failure in [("method steepest-descent", "require method"), ("drvsteps 3", "drvsteps=0"),
                        ("al_maxiter 0", "positive"), ("al_disttol 0", "positive"), ("al_angtol NaN", "finite"),
                        ("al_mu_dist -1", "positive"), ("al_mu_ang 1e8", "maximum below"),
                        ("al_mu_factor 1", "exceed"), ("al_contract 1", "below"), ("al_rcond 0", "positive")]:
    section = "[al-constraints]\n" if option.startswith("al_") else ""
    run(mixed, exact+section+option+"\n", failure)
benchmark()

projected = exact+"cstmode projected\n"
for method in ("l-bfgs", "steepest-descent"):
    controls = f"method {method}\nsteps 10000\n"
    assert run([], controls)[1] == run([], projected+controls)[1]
    log, pts = run(mixed, projected+controls+"minenergychange 1e5\noutsamples 1\ntrajsamples 1\n")
    rows = [s.split() for s in log.split("# STEP EVALS")[1].split("# Final physical")[0].splitlines()[1:]]
    assert len(rows) == int(rows[-1][0])+1
    assert all(float(a[2]) >= float(b[2]) for a, b in zip(rows, rows[1:]))
    assert all(int(r[7]) == 3 and float(r[-1]) <= 0.1 for r in rows)
    assert (int(rows[-1][-2]) > 0) == (method == "l-bfgs")
    budget = int(rows[-1][1])
    print("Projected", method, budget, "evaluations")
    assert run(mixed, projected+f"method {method}\nsteps {budget}\n")[1] == pts
    run(mixed, projected+f"method {method}\nsteps {budget-1}\n", "budget exhausted")
for row in [mixed[0], "A 120 1 5 6", mixed[2], "D 179 1 5 7 8", "D 60 1 5 7 8", "D 0 1 5 7 8"]:
    run([row], projected)
run(mixed, projected, solvent=True)
log, _ = run([mixed[0], "B 1.55 5 1"], projected)
assert "Final tolerance-scaled rank = 1 / 2" in log and "Nonunique" in log
run([mixed[2], "D 181 1 5 7 8"], projected)
run([mixed[0], "B 1.54 1 5"], projected, "Conflicting duplicate")
for option, why in [("drvsteps 1", "drvsteps=0"), ("proj_rcond 1", "below one"),
                    ("proj_restore_maxiter 1", "Restoration iteration limit"),
                    ("proj_ls_maxiter 1", "Line search exhausted"),
                    ("proj_sd_scale 1e-18", "below coordinate precision"),
                    ("proj_disttol 0", "positive"), ("proj_restore_maxls 0", "positive"),
                    ("proj_angtol NaN", "finite"), ("proj_corr_ratio 2", "below one")]:
    section = "[projected-constraints]\n" if option.startswith("proj_") else ""
    run(mixed, projected+section+option+"\n", why)
log = run(mixed, projected+"[projected-constraints]\nproj_rcond 0.66\n", "Constraint rank changed")
assert int(re.search(r"history resets = \d+ (\d+)", log).group(1)) > 0
run(mixed, exact+"cstmode unknown\n", "Unknown value for cstmode")
run(mixed, "cstmode projected\n", "requires rstmode constraints")
run(mixed, projected+"constraint_algorithm al\n", "Unprocessed lines")
for mode, section, prefix in [("augmented-lagrangian", "al", "al"), ("projected", "projected", "proj")]:
    log, pts = run(mixed, exact+f"cstmode {mode}\n")
    assert f"=== [{section}-constraints]" in log and log.count("-constraints]") == 1
    controls = exact+f"cstmode {mode}\n[{section}-constraints]\n"
    assert run(mixed, controls+f"{prefix}_disttol 1e-6\n")[1] == pts

    # The internal default is 1e-6 radians. Its degree equivalent must reproduce the same optimization.
    key = prefix+"_angtol"
    default_deg = math.degrees(1e-6)
    pattern = rf"Angular tolerance \({key}\)\s*=\s*(\S+)"
    assert math.isclose(float(re.search(pattern, log).group(1)), default_deg)
    assert run(mixed, controls+f"{key} {default_deg}\n")[1] == pts
    custom_log, _ = run(mixed, controls+f"{key} 0.001\n")
    assert float(re.search(pattern, custom_log).group(1)) == 0.001
