"""Run python3 presp.py /path/to/presp [optional-pre-change-executable]."""
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
pairs = "    1    1    2    1\n"
first = "    2\n" + pairs
second = "    2\n    1    2    2    2\n"
shared = first + second
# Each tuple gives weight, grid size and the target charge on atom one.
sample = [(1., 2, .2), (3., 6, -.4)]


def run(mode=0, data=sample, groups=shared, solver=0, restraint=0, qwt=0.,
        links=None, initial=None, totals=None, invalid=None, blocks=None,
        local=None, global_rows="", program=exe, default=False):
    """Build collinear two-atom ESP blocks with alternating left/right points."""
    n = len(data)
    links = links or [(0, 0)] * n
    totals = totals or [0] * n
    iqopt = 2 if initial else 1
    options = "" if default else f"iwmod={mode},"
    inp = (f"test\n &cntrl nmol={n}, {options} ialg={solver}, rcond=1.e-14,"
           f" irstrnt={restraint}, qwt={qwt}, iqopt={iqopt}, ioutopt=1, /\n")
    esp = ""
    for i, (w, count, target) in enumerate(data):
        inp += f"{w:10.2E}\nexample\n{totals[i]:5}{2:5}\n"
        inp += "".join(f"{6:5}{link:5}\n" for link in links[i])
        inp += (local or [""] * n)[i] + "\n"
        esp += f"{2:5}{count:5}\n"
        for x in (0, 1):
            esp += " " * 17 + f"{x:16.7E}{0:16.7E}{0:16.7E}\n"
        for k in range(count):
            x = (-1, 2)[k % 2]
            potential = target / abs(x) - target / abs(x - 1)
            esp += f" {potential:16.7E}{x:16.7E}{0:16.7E}{0:16.7E}\n"
    if n > 1:
        inp += global_rows + "\n" + groups
    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        (root / "input").write_text(inp)
        (root / "espot").write_text(blocks(esp) if blocks else esp)
        if initial:
            (root / "qin").write_text("".join(f"{q:10.6f}" for q in initial) + "\n")
        result = subprocess.run([program, "-i", "input", "-o", "screen"],
                                cwd=root, capture_output=True, text=True)
        log = result.stdout + result.stderr
        if invalid:
            assert result.returncode and invalid in log, (inp, log)
            return
        assert result.returncode == 0, (inp, log)
        charges = list(map(float, (root / "qout").read_text().split()))
        assert len(charges) == 2*n
        if program == exe:
            punch = (root / "punch").read_text()
            for label in ("(ssvpot)", "(chipot)", "W_ESP", "Weighted ESP RMSE"):
                assert value(punch, label) == value(log, label)
            if "relative RMS undefined" in log:
                assert "relative RMS undefined" in punch
            else:
                assert value(punch, "ESP relative RMS") == value(log, "ESP relative RMS")
            esout = (root / "esout").read_text().splitlines()
            for field, label in zip(esout[0].split()[2:], ("(ssvpot)", "(chipot)")):
                close(float(field), value(log, label)*627.5095**2)
            assert int(esout[0].split()[0]) == len(esout)-1 == sum(d[1] for d in data)
        return charges, log


def value(log, label):
    return float(next(line.split()[-1] for line in log.splitlines() if label in line))


def close(actual, expected, tol=1.e-10):
    assert math.isclose(actual, expected, abs_tol=tol, rel_tol=1.e-9), (actual, expected)


def check_fit(mode, data, solver, restraint, qwt):
    """Solve the one-dimensional constrained objective by derivative bisection."""
    charges, log = run(mode, data, solver=solver, restraint=restraint, qwt=qwt)
    ref = sum(w*k for w, k, t in data) / sum(w for w, k, t in data)
    if mode == 2:
        close(value(log, "K_ref"), ref)
    factors = [((w*w, w, w*ref/k)[mode], 1 if mode == 0 else w) for w, k, t in data]
    lo, hi = -1., 1.
    for _ in range(80):
        q = (lo+hi)/2
        scale = math.hypot(q, .1) if restraint else 1.
        derivative = sum(a*k*.25*(q-t) + 2*b*qwt*q/scale
                         for (a, b), (_, k, t) in zip(factors, data))
        if derivative > 0:
            hi = q
        else:
            lo = q
    for x, y in zip(charges[::2], charges[1::2]):
        close(x, q, 2.e-6 if restraint else 5.1e-7)
        close(x+y, 0., 1.e-6)
        assert x == charges[0]

    # Reconstruct the unrestrained errors from rounded QOUT and every point.
    s = s0 = weight = 0.
    for i, ((a, b), (_, k, target)) in enumerate(zip(factors, data)):
        for j in range(k):
            x = (-1, 2)[j % 2]
            v = target/abs(x)-target/abs(x-1)
            fitted = charges[2*i]/abs(x)+charges[2*i+1]/abs(x-1)
            s += a*(v-fitted)**2
            s0 += a*v*v
            weight += a
    close(value(log, "W_ESP"), weight, weight*1.e-12)
    close(value(log, "(ssvpot)"), s0, s0*1.e-12)
    close(value(log, "(chipot)"), s, weight*2.e-7)
    rmse = value(log, "Weighted ESP RMSE")
    rrms = value(log, "ESP relative RMS")
    close(rmse, math.sqrt(s/weight), 6.e-7)
    close(rrms, math.sqrt(s/s0), 5.e-6)
    return charges, rmse, rrms


for solver in (0, 1):
    for mode in range(3):
        for restraint, qwt in [(0, 0.), (0, .04), (1, .01)]:
            fit = check_fit(mode, sample, solver, restraint, qwt)
            for data in [sample[::-1]] + ([
                    [(w*factor, k, t) for w, k, t in sample] for factor in (5, 1.e-9)
            ] if mode else []):
                other = check_fit(mode, data, solver, restraint, qwt)
                assert fit[0] == other[0]
                close(fit[1], other[1], 1.e-8)
                close(fit[2], other[2], 1.e-8)
    equal = [(1., 2, .2), (3., 2, -.4)]
    assert run(1, equal, solver=solver)[0] == run(2, equal, solver=solver)[0]
    for mode in (0, 1):
        if len(sys.argv) > 2:
            args = dict(mode=mode, solver=solver, groups=shared+"    0\n", qwt=.02)
            assert run(**args)[0] == run(**args, program=Path(sys.argv[2]).resolve())[0]

for mode in range(3):
    check_fit(mode, sample[:1], 0, 0, 0.)
check_fit(0, [(-1., 2, .2), sample[1]], 0, 0, 0.)
check_fit(2, [(0., 2, .2), (3., 6, -.4)], 0, 0, 0.)
assert run(default=True)[0] == run()[0]
for sep in ("", "\n", "   \n\t\n", " "*300+"\n"):
    for end in ("", "\n  \t\n", "  0\n\t\n"):
        charges, log = run(groups=first+sep+second+end)
        assert charges == run()[0]
        assert value(log, "equivalence groups") == 2
        assert value(log, "references read") == 4
        assert value(log, "unique UNfrozen") == 2

for end in ("", "\n", "0\n"):
    assert value(run(groups=end)[1], "unique UNfrozen") == 4
multi = "10\n" + "0000100001"*8 + "\n" + pairs
assert value(run(groups=multi)[1], "references read") == 10
chain = first + "2\n    2    1    2    2\n1\n    1    2\n"
assert value(run(groups=chain, links=[(2, 0), (0, 0)])[1], "unique UNfrozen") == 1

for bad in ("-1", "x", "2 3", "2/", "99999999999", "99999999\n"+pairs,
            "1\n    1", "1\n    1    x", "1\n"+pairs, "2\n\n"+pairs,
            "2\n    1    1", "0\n"+first, "1\n    1    1"+" "*300+"1"):
    run(groups=bad+"\n", invalid="equivalence group")
for idx in (0, -1, 3):
    for m, a in [(idx, 1), (1, idx)]:
        run(groups=f"1\n{m:5}{a:5}\n", invalid="equivalence group")
run(links=[(0, 3), (0, 0)], invalid="intramolecular")
run(totals=[0, 1], invalid="contradictory")
for solver in (0, 1):
    charges, log = run(links=[(0, 0), (-99, 0)], initial=[0., 0., .3, 0.], solver=solver)
    assert charges == [.3, -.3]*2 and value(log, "Fixed charge classes") == 1
    row = "    1   0.30000\n    2    1\n"
    assert run(local=["", row], solver=solver)[0] == charges
    assert run(global_rows=row, solver=solver)[0] == charges
run(links=[(-1, 0), (-99, 0)], initial=[.2, 0., .3, 0.], invalid="incompatible fixed")
zero = [(1., 2, 0.)]*2
charges, log = run(data=zero, links=[(-1, -1)]*2, initial=[.2, -.2]*2)
assert "relative RMS undefined" in log
close(value(log, "Weighted ESP RMSE"), .1)
for mode in (1, 2):
    for w in (-1., float("nan"), float("inf")):
        run(mode, [(w, 2, .2), sample[1]], invalid="weight")
    run(mode, [(0., 2, .2)]*2, invalid="weight")
    run(mode, [(0., 2, .2), sample[1]], groups="", invalid="zero-weight")
run(data=[(1., 0, .2)], invalid="grid counts")
run(blocks=lambda s: s+s, invalid="block count")
run(blocks=lambda s: "".join(s.splitlines(True)[:5]), invalid="block count")
run(data=sample[:1], blocks=lambda s: "    3"+s[5:]+"\n", invalid="atom count")
check_fit(2, [(2., 2, .2), (1., 6, -.4)], 1, 1, .01)
run(mode=0, data=[(float("nan"), 2, .2)], invalid="weight")
run(mode=0, data=[(0., 2, .2)]*2, invalid="ESP weight")
run(mode=3, invalid="iwmod")
run(links=[(-1, -1)]*2, initial=[.2, -.1]*2, invalid="violate")
assert run(links=[(-1, 0), (-99, 0)], initial=[.2, 0., .200001, 0.])[0] == [.2, -.2]*2
# The weighted quadratic reference term must follow beta, even for unlike grids.
for mode in (1, 2):
    q = run(mode, qwt=.1, initial=[.3, -.3, -.1, .1])[0][0]
    # The supplied references cancel under linear molecular weights.
    close(q, (-1.7 if mode == 1 else -1.25) / 5.8, 5.1e-7)


def large_fit():
    """Exercise 17 blank-separated classes and stage-to-stage QOUT on synthetic data."""
    groups = ""
    for atom in range(1, 18):
        groups += "\n   96\n"
        for start in range(1, 97, 8):
            groups += "".join(f"{m:5}{atom:5}" for m in range(start, start+8)) + "\n"
    block = "   17   17\n"
    for x in range(17):
        block += " "*17 + f"{x:16.7E}{0:16.7E}{0:16.7E}\n"
    for x in range(17):
        block += f" {-.1*x:16.7E}{x:16.7E}{.5:16.7E}{0:16.7E}\n"
    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        (root / "espot").write_text(block*96)
        for stage, free in [(1, 12), (2, 2)]:
            links = [0]*free + [-99]*(12-free) + [2]*5
            mol = "   1.00000\nexample\n   -2   17\n"
            mol += "".join(f"    6{link:5}\n" for link in links) + "\n"
            header = f"test\n &cntrl nmol=96, iwmod=1, iqopt={stage}, irstrnt=0, /\n"
            (root / "input").write_text(header + mol*96 + "\n" + groups)
            log = subprocess.check_output([exe, "-O", "-o", "screen"], cwd=root, text=True)
            assert value(log, "equivalence groups") == 17
            assert value(log, "references read") == 96*17
            assert value(log, "unique UNfrozen") == free
            qout = (root / "qout").read_text()
            charges = list(map(float, qout.split()))
            assert charges == charges[:17]*96
            close(sum(charges[:17]), -2., 17*.5e-6)
            if stage == 2:
                assert charges[2:12] == previous[2:12]
            previous = charges
            (root / "qin").write_text(qout)


large_fit()
print("presp regression tests passed")
