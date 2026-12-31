"""Run with python3 siapoints.py /path/to/siapoints /path/to/2026/20.genpoints."""
from pathlib import Path
import math
import re
import subprocess
import sys
import tempfile


def records(path):
    # Split the 17-atom genpoints fixture without stripping trailing whitespace.
    return re.split(rb"(?=^ +17 *\r?$)", path.read_bytes(), flags=re.M)[1:]


def select(count, batch, protect=True, mode=None, report=None, design=None):
    output = work / "results/subset"
    metrics = work / "curve.dat"
    # Reuse both paths to check that each run replaces previous results.
    energy = f"reference {mode}\n" if mode else ""
    strategy = f"design {design}\n" if design else ""
    (work / "scan.in").write_text(
        "[files]\npoints results/subset\nmetrics curve.dat\nparameters params.dat\n"
        f"[control]\n{energy}{strategy}finalsize {count}\nbatchsize {batch}\n"
        f"keepbase {'on' if protect else 'off'}\n"
        "[parameters]\nenable bond_k\n" + targets
    )
    log = subprocess.check_output([exe, "scan.in"], cwd=work, text=True)
    if report is not None:
        report.extend(log.splitlines())
    saved = (work / "params.dat").read_text().splitlines()
    title = "# Independent Sensitivity Comparison"
    if "# Base SIA unavailable" in log:
        assert title not in log
    else:
        comparison = log.splitlines()[log.splitlines().index(title)+1:]
        assert comparison[:2] == ["# ISG = ISM(New) / ISM(Base)", "# ISG > 1 indicates improvement."]
        assert comparison[2].endswith(f"{'ISM(Base)':>14}{'ISM(New)':>14}{'ISG':>14}{'logISG':>9}")
        assert comparison[3].endswith("  ------------"*3 + "  -------")
        final = list(map(float, saved[-1].split()[1:]))
        for j, line in enumerate(comparison[4:8]):
            assert len(line) == len(comparison[2]) == len(comparison[3])
            base, new, gain, log_gain = line.split()[-4:]
            ism, isg = final[4*j+2:4*j+4]
            assert math.isclose(float(new), ism, rel_tol=5.1e-5)
            if math.isnan(isg):
                assert float(base) == 0 and gain == ("New" if ism else "NA") and log_gain == "-"
            elif ism == 0:
                assert float(base) > 0 and gain == "Lost" and log_gain == "-"
            else:
                assert math.isclose(float(base), ism/isg, rel_tol=5.1e-5)
                assert math.isclose(float(gain), isg, rel_tol=5.1e-5)
                assert math.isclose(float(log_gain), math.log10(isg), abs_tol=0.005001)
    lines = metrics.read_text().splitlines()
    console = log.splitlines()
    start = console.index("# Training Set Reduction") + 1
    headings = lines[0].split()
    assert headings[:9] == "# Points Rank SigmaMin Condition LogDet R_E Eta_E Eta_W".split()
    assert console[start].split() == headings
    assert lines[1].split() == ["#"] + list(map(str, range(1, len(headings))))
    assert lines[2] == "# ------ -----" + " ----------------"*6 + " ------"*(len(headings)-9)
    assert console[start+1] == "# ------ ----- ------------ ------------ ------------ ---------- ------------ ------------" + " ------"*(len(headings)-9)
    rows = []
    for offset, line in enumerate(lines[3:]):
        assert len(line) == len(lines[2])
        shown = console[start+2+offset]
        assert len(shown) == len(console[start+1])
        fields = line.split()
        assert all(re.fullmatch(r"-?\d\.\d{9}E[+-]\d{2}|-?Infinity|NaN", item) for item in fields[2:8])
        assert line.endswith("".join(f" {int(value):6d}" for value in fields[8:]))
        assert line[9:14] == f"{int(fields[1]):5d}"
        view = shown.split()
        assert fields[:2] == view[:2] and fields[8:] == view[8:]
        for j in range(2, 8):
            x, y = float(fields[j]), float(view[j])
            tolerance = {4: 5.1e-5, 5: 5.1e-7}.get(j, 0)
            assert (math.isnan(x) and math.isnan(y)) or math.isclose(x, y, rel_tol=1e-9 if tolerance else 5e-4, abs_tol=tolerance)
        rows.append(fields)
    assert not any(line.startswith("SD ") for line in log.splitlines())
    assert "Estimated reduction in parameter uncertainty" not in log
    assert all(line.startswith("#") for line in saved[:3])
    assert saved[1].split()[1:] == list(map(str, range(1, 18)))
    assert saved[2].split()[1:] == ["-"*14] + ["-"*16]*16
    assert all(len(line) == 16 + 17*16 for line in saved)
    assert [line.split()[0] for line in saved[3:]] == [row[0] for row in rows]
    assert all(sum(map(int, row[8:])) == int(row[0]) for row in rows)
    files = sorted(output.glob("*.pts"))
    if count < 0:
        count = int(rows[-1][0])
    assert [f.name for f in files] == [f"siapoints-{i:06d}.pts" for i in range(1, count + 1)]
    assert all(len(records(f)) == 1 for f in files)
    return b"".join(f.read_bytes() for f in files), rows


exe, data = (Path(arg).resolve() for arg in sys.argv[1:])
with tempfile.TemporaryDirectory() as tmp:
    work = Path(tmp)
    (work / "sys.stop").symlink_to(data / "sys.stop")
    base = b"".join(records(data / "points-base.pts")[:2])
    points = records(data / "points-singlepert.pts")[:19]
    (work / "scan-base.pts").write_bytes(base)
    stream = work / "scan.pts"
    stream.write_bytes(b"".join(points))
    section = "[SET]\ntopology sys.stop\n"
    base_set = section + "points scan-base.pts\n"
    targets = "{TARGETS}\n" + base_set + section + "points scan.pts\n"
    (work / "default.in").write_text("[control]\nfinalsize 1\n" + targets)
    subprocess.check_output([exe, "default.in"], cwd=work)
    assert not (work / "fort.456").exists()
    assert not (work / "03.sumlogs").exists()
    assert len(records(work / "selected/siapoints-000001.pts")) == 1
    assert len((work / "parameters.dat").read_text().splitlines()) == 5
    assert len((work / "metrics.dat").read_text().splitlines()) == 5
    (work / "default.in").write_text("[parameters]\nenable bond_k\n" + targets)
    subprocess.check_output([exe, "default.in"], cwd=work)
    assert len(list((work / "selected").glob("*.pts"))) == 2
    (work / "bad.in").write_text("[control]\nfinalsize 0\n" + targets)
    result = subprocess.run([exe, "bad.in"], cwd=work, capture_output=True, text=True)
    assert result.returncode and "finalsize cannot be zero" in result.stdout + result.stderr
    assert select(-1, 5) == select(2, 5)
    assert select(-7, 5, False) == select(2, 5, False)
    assert select(21, 5)[0] == base + stream.read_bytes()
    unrelated = work / "results/subset/notes.txt"
    unrelated.write_text("keep")
    report = []
    subset, metrics = select(6, 5, report=report)
    assert select(6, 5, mode="explicit") == (subset, metrics)
    assert unrelated.read_text() == "keep"
    assert [int(row[0]) for row in metrics] == [21, 16, 11, 6]
    assert [row[8:] for row in metrics] == [["2", str(n)] for n in (19, 14, 9, 4)]
    assert all(math.isnan(float(row[j])) for row in metrics for j in (6, 7))
    assert float(metrics[0][5]) == 1
    for row in metrics:
        assert math.isclose(float(row[5]), (float(row[2]) / float(metrics[0][2]))**2, rel_tol=3e-9)
    # Duplicating observations doubles J^T J without changing its condition.
    original = targets
    targets += "points scan-base.pts\npoints scan.pts\n"
    _, doubled = select(42, 1)
    targets = original
    assert math.isclose(float(doubled[0][2]), math.sqrt(2) * float(metrics[0][2]))
    assert math.isclose(float(doubled[0][3]), float(metrics[0][3]))
    assert math.isclose(float(doubled[0][4]), float(metrics[0][4]) + 4 * math.log(2))
    assert subset.startswith(base)
    assert select(6, 1)[0] == subset
    assert select(2, 5)[0] == base

    # The first SET wins even when the later file has fewer restraints and a base suffix.
    targets = "{TARGETS}\n" + section + "points scan.pts\n" + base_set
    assert select(-1, 5)[0] == stream.read_bytes()
    targets = original

    # Splitting a scan preserves pooled offsets, but changes within-SET offsets.
    pooled = select(8, 5, False, "group_centered")
    separate = select(8, 5, False, "centered")
    (work / "tail.pts").write_bytes(b"".join(points[9:]))
    stream.write_bytes(b"".join(points[:9]))
    targets += section + "points tail.pts\n"
    assert select(8, 5, False, "group_centered") == pooled
    split = select(8, 5, False, "centered")
    assert split[1][0][2] != separate[1][0][2]
    assert select(8, 1, False, "centered")[0] == split[0]
    targets = original

    # Compare one greedy step with exhaustive leave-one-out SVDs.
    original = targets
    for mode, weight in [("explicit", 1), ("centered", 3), ("group_centered", 3)]:
        targets = original.replace("points scan.pts", f"points scan.pts {weight}")
        stream.write_bytes(b"".join(points))
        chosen, _ = select(20, 1, mode=mode, design="d-optimal")
        weakest, _ = select(20, 1, mode=mode, design="e-optimal")
        alternatives = {}
        for i in range(len(points)):
            stream.write_bytes(b"".join(points[:i] + points[i+1:]))
            candidate, rows = select(20, 1, mode=mode)
            assert int(rows[0][1]) == 4
            alternatives[candidate] = float(rows[0][4]), float(rows[0][2])
        assert alternatives[chosen][0] == max(v[0] for v in alternatives.values())
        assert alternatives[weakest][1] == max(v[1] for v in alternatives.values())

    targets = original
    stream.write_bytes(b"".join(points))
    reduced, curve = select(1, 1, False, "centered", design="e-optimal")
    assert [int(row[1]) for row in curve[-5:]] == [4, 3, 2, 1, 0]
    assert select(1, 5, False, "centered", design="e-optimal")[0] == reduced
    (work / "bad.in").write_text("[control]\ndesign invalid\n" + targets)
    result = subprocess.run([exe, "bad.in"], cwd=work, capture_output=True, text=True)
    assert result.returncode and "design must be" in result.stdout + result.stderr

    centered, rows = select(6, 5, mode="centered")
    assert select(6, 1, mode="centered")[0] == centered
    _, rows = select(1, 1, False, "centered")
    assert [int(row[1]) for row in rows[-2:]] == [1, 0]
    zero = list(map(float, (work / "params.dat").read_text().splitlines()[-1].split()[1:]))
    assert zero[::4] == zero[2::4] == [0]*4
    assert zero[1::4] == [math.inf]*4
    assert float(rows[-1][2]) == 0
    assert float(rows[-1][3]) == math.inf
    assert float(rows[-1][4]) == -math.inf
    assert float(rows[-1][5]) == 0

    (work / "ref.pts").write_bytes(points[0])
    reference = "[SET]\nname ref\nisreference on\ntopology sys.stop\npoint ref.pts\n"
    original = targets
    with_ref = targets.replace("{TARGETS}\n", "{TARGETS}\n" + reference)
    (work / "bad.in").write_text("[control]\nreference invalid\n" + original)
    result = subprocess.run([exe, "bad.in"], cwd=work, capture_output=True, text=True)
    assert result.returncode and "reference" in result.stdout + result.stderr
    targets = with_ref + "references ref\n"
    assert select(6, 5, mode="explicit") == select(6, 5)
    assert select(6, 5)[1] != metrics
    assert select(6, 5, mode="centered")[0] == centered
    assert select(2, 5)[0] == base
    # For two equal weights, centered rows are +/- half the difference.
    stream.write_bytes(points[1])
    targets = targets.replace(base_set, "")
    _, relative = select(1, 1, mode="explicit")
    stream.write_bytes(points[0] + points[1])
    targets = original.replace(base_set, "")
    _, centered_rows = select(2, 1, mode="centered")
    assert math.isnan(float(relative[0][5]))
    assert relative[0][1] == centered_rows[0][1] == "1"
    targets = original

    # Two singleton SETs have no within-SET contrast but one pooled contrast.
    stream.write_bytes(points[1])
    targets = "{TARGETS}\n" + section + "point ref.pts\n" + section + "points scan.pts\n"
    assert select(2, 1, mode="centered")[1][0][1] == "0"
    assert select(2, 1, mode="group_centered")[1] == centered_rows
    for design in ("d-optimal", "e-optimal"):
        assert select(1, 1, mode="centered", design=design)[0] == points[0]
    targets = original

    # Mix all orders in one file and check that empty classes remain visible.
    doubles = records(data / "points-doublepert.pts")[:3]
    stream.write_bytes(b"".join(doubles + points))
    _, rows = select(2, 4)
    assert (work / "curve.dat").read_text().splitlines()[0].split()[-3:] == ["R4", "R5", "R6"]
    assert rows[0][8:] == ["2", "19", "3"]
    assert rows[-1][8:] == ["2", "0", "0"]

    targets = original.replace(base_set, "")
    stream.write_bytes(base + b"".join(doubles + points))
    assert select(-1, 4) == select(24, 4)

    # Compare each design to an independently centered, fixed base set.
    full_base = records(data / "points-base.pts")[:16]
    (work / "scan-base.pts").write_bytes(b"".join(full_base))
    stream.write_bytes(b"".join(points))
    targets = original.replace("points scan.pts", "points scan.pts 3.0")
    report = []
    _, rows = select(16, 5, mode="centered", report=report)
    assert "# Sensitivity matrix rows = 16, columns = 4" in report
    def locate(prefix):
        return next(i for i, line in enumerate(report) if line.startswith(prefix))

    vif_start = locate("# Parameter Sensitivity and Identifiability Summary")
    vif_header = next(i for i in range(vif_start, len(report)) if report[i].endswith("PCorrID"))
    assert report[vif_header].split()[-9:] == "L2Norm VIF ISF[%] Angle ISM MaxCorr CorrID MaxPCorr PCorrID".split()
    assert len(report[vif_header]) == len(report[vif_header+1]) == len(report[vif_header+2])
    assert report[vif_header+1].endswith(" -------- -------" * 2)
    matrix = report.index("# Pairwise sensitivity correlation (uncentered)", vif_header)
    corr = report.index("# Parameter estimate correlation (SVD-based)", vif_header)
    ids = report[matrix+1].split()[-4:]
    saved = (work / "params.dat").read_text().splitlines()
    assert saved[0].split() == ["#", "points"] + [
        f"{name}[{int(pid):04d}]" for pid in ids for name in ("L2Norm", "VIF", "ISM", "ISG")]
    for j, line in enumerate(report[vif_header+2:vif_header+6]):
        total, vif, percent, angle, independent = map(float, line.split()[-9:-4])
        for row in saved[3:]:
            norm, inflation, ism, gain = map(float, row.split()[1+4*j:5+4*j])
            assert math.isclose(ism, norm/math.sqrt(inflation), rel_tol=2e-8)
            assert math.isclose(gain, ism/independent, rel_tol=2e-8)
        assert math.isclose(norm, total)
        assert gain == 1
        assert total > 0
        assert vif >= 1
        assert re.fullmatch(r" \s*\d+\.\d{2} [ \d]{4}\.\d [ \d]{4}\.\d .{16}", line[-82:-34])
        assert re.fullmatch(r"(   [ -]\d\.\d{3}  *\d+){2}", line[-34:])
        fraction = independent/total
        assert math.isclose(vif, 1/fraction**2, abs_tol=0.005001, rel_tol=3e-8)
        assert math.isclose(percent, 100*fraction, abs_tol=0.050001)
        assert math.isclose(angle, math.degrees(math.asin(fraction)), abs_tol=0.050001)
        for table, offset in ((matrix, -4), (corr, -2)):
            strongest = float(line.split()[offset])
            partner = line.split()[offset+1]
            pairwise = dict(zip(ids, map(float, report[table+3+j].split()[-4:])))
            del pairwise[ids[j]]
            assert strongest == pairwise[partner]
            assert abs(strongest) == max(map(abs, pairwise.values()))
    sigma = locate("# Mode   Singular value")
    assert report[sigma+1] == "# ---- ----------------"
    assert vif_header < matrix < locate("# SVD rank tolerance") < sigma
    assert all(not line.strip() for line in report[sigma+6:corr])
    directions = locate("# Weak and Null Directions in Parameter Space (SVD)")
    header = locate("# Type Mode")
    assert corr < directions < header
    assert "# Weak: sigma/sigma_max <= 1.0E-03" in report[directions:header]
    assert report[header].split()[1:] == ["Type", "Mode", "Sigma", "RelSigma", *ids]
    values = [float(report[sigma+1+i].split()[1]) for i in range(1, 5)]
    modes = [i for i in range(4, 0, -1) if i == 4 or values[i-1] <= 0.001*values[0]]
    for offset, mode in enumerate(modes):
        line = report[header+2+offset]
        assert len(line) == len(report[header]) == len(report[header+1])
        fields = line.split()
        assert fields[:2] == ["Weak", str(mode)]
        assert math.isclose(float(fields[2]), values[mode-1], rel_tol=5.1e-5)
        assert math.isclose(float(fields[3]), values[mode-1]/values[0], rel_tol=5.1e-5)
        assert math.isclose(math.hypot(*map(float, fields[4:])), 1, abs_tol=0.000101)
    assert not report[header+2+len(modes)].lstrip().startswith(("Weak ", "Null "))
    assert "# Column  Global ID  Realm  Term" not in report
    assert report[corr + 1].split()[1:10] == "ID ST Iden Realm TI TJ TK TL PN".split()
    for table in (matrix, corr):
        assert report[table + 2].endswith(" ------" * 4)
        assert len(report[table + 1]) == len(report[table + 2]) == len(report[table + 3])
    assert corr < locate("# Training Set Reduction")
    for j in range(4):
        fields = report[corr + 3 + j].split()
        assert fields[0] == report[corr + 1].split()[10 + j]
        assert fields[:9] == report[locate("# Independent Sensitivity Comparison")+5+j].split()[:9]
        assert fields[1:4] == ["T", "----", "bond_k"]
        assert fields[9 + j] == "1.000"
    assert math.isclose(values[-1], float(rows[-1][2])/4, rel_tol=1e-8)
    selected = report[locate("# Selected energy (centered)"):]
    assert selected.count("# Sensitivity matrix rows = 16, columns = 4") == 1
    assert math.isclose(float(rows[-1][6]), 1)
    for row in rows:
        ratio = (float(row[2]) / float(rows[-1][2]))**2
        total_weight = int(row[8]) + 3*int(row[9])
        assert math.isclose(float(row[6]), ratio*16/int(row[0]), rel_tol=3e-9)
        assert math.isclose(float(row[7]), ratio*16/total_weight, rel_tol=3e-9)
    targets = original.replace(section + "points scan.pts\n", "")
    report = []
    _, rows = select(1, 5, False, "centered", report)
    assert float(rows[0][6]) == 1
    assert float(rows[-1][6]) == 0
    selected = report[locate("# Selected energy (centered)"):]
    assert "# Numerical rank = 0 of 4" in selected
    header = next(i for i, line in enumerate(selected) if line.startswith("# Type Mode"))
    for offset, mode in enumerate(range(4, 0, -1)):
        assert selected[header+2+offset].split()[:4] == ["Null", str(mode), "0.0000E+00", "NA"]
    zero_row = ["0.00000000E+00", "Inf", "NA", "NA", "0.00000000E+00", "NA", "NA", "NA", "NA"]
    assert sum(line.split()[-9:] == zero_row for line in selected) == 4
    assert any("NA" in line for line in selected)

    targets = original.replace("points scan-base.pts", "points scan-base.pts 0.0")
    report = []
    select(35, 5, report=report)
    assert any(line.startswith("# Base SIA unavailable") for line in report)
    assert "# Sensitivity matrix rows = 19, columns = 4" in report
    gains = (work / "params.dat").read_text().splitlines()[-1].split()[4::4]
    assert all(math.isnan(float(value)) for value in gains)

    targets = original.replace("points scan.pts", "points scan.pts 3.0")
    report = []
    _, rows = select(20, 5, mode="centered", report=report)
    selected = report[locate("# Selected energy (centered)"):]
    mode = next(i for i, line in enumerate(selected) if line.startswith("# Mode   Singular value"))
    assert "# Sensitivity matrix rows = 20, columns = 4" in selected
    assert math.isclose(float(selected[mode+5].split()[1]), float(rows[-1][2])/math.sqrt(16+4*3), rel_tol=1e-8)
