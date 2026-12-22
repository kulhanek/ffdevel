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
        if fail:
            assert res.returncode and fail in log and not out.exists(), log[-1400:]
            assert "# AL converged" not in log and "SIGFPE" not in log
            return log
        assert res.returncode == 0, log[-1400:]
        pts = out.read_text()
        if rows and controls and exact in controls:
            assert "# AL converged" in log
            eta, rms, peak = map(float, re.search(r"MAXKKT = (.*)", log).group(1).split())
            assert eta <= 1 and rms <= 0.001 and peak <= 0.001
            saved = pts.split("RST\n")[1].splitlines()[1:]
            assert len(saved) == len(rows)
            for record, row in zip(saved, rows):
                _, kind, target, *atoms = record.split()
                original = row.split()
                assert kind == original[0] and atoms == original[2:]
                assert abs(float(target)-float(original[1])) < 1e-12
        else:
            assert "# AL " not in log and "Augmented Lagrangian" not in log
        return log, pts


def benchmark():
    # Report the last optimizer gradient (harmonic) or KKT residual (AL).
    for controls in ("", exact, exact+"al_mu_dist 500\nal_mu_ang 500\n"):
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
run(mixed, exact+"al_maxiter 1\nminenergychange 1e5\n", "Maximum AL outer")
run(mixed, exact+"steps 2\n", "budget exhausted")
x = [list(map(float, s.split()[1:])) for s in xyz.splitlines()[2:]]
run([f"B {math.dist(x[0],x[4])} 1 5"], exact+"steps 1\n", "budget exhausted")
for option, failure in [("method steepest-descent", "require method"), ("drvsteps 3", "drvsteps=0"),
                        ("al_maxiter 0", "positive"), ("al_disttol 0", "positive"), ("al_angtol NaN", "finite"),
                        ("al_mu_dist -1", "positive"), ("al_mu_ang 1e8", "maximum below"),
                        ("al_mu_factor 1", "exceed"), ("al_contract 1", "below"), ("al_rcond 0", "positive")]:
    run(mixed, exact+option+"\n", failure)
benchmark()
