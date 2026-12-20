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
    energy = f"energymode {mode}\n" if mode else ""
    strategy = f"design {design}\n" if design else ""
    (work / "scan.in").write_text(
        "[files]\npoints results/subset\nmetrics curve.dat\nuncertainty sd.dat\n"
        f"[control]\n{energy}{strategy}finalsize {count}\nbatchsize {batch}\n"
        f"keepbase {'on' if protect else 'off'}\n"
        "[parameters]\nenable bond_k\n" + targets
    )
    log = subprocess.check_output([exe, "scan.in"], cwd=work, text=True)
    if report is not None:
        report.extend(log.splitlines())
    rows = [line.split() for line in log.splitlines() if line.startswith("SIA ")]
    sd = [line.split()[1:] for line in log.splitlines() if line.startswith("SD ")]
    saved = (work / "sd.dat").read_text().splitlines()
    assert [line.split() for line in saved if not line.startswith("#")] == sd
    assert [line[0] for line in sd] == [row[1] for row in rows]
    lines = metrics.read_text().splitlines()
    assert lines[0].startswith("# points rank weak")
    assert [line.split() for line in lines[1:]] == [row[1:] for row in rows]
    assert all(sum(map(int, row[11:])) == int(row[1]) for row in rows)
    files = sorted(output.glob("*.pts"))
    if count < 0:
        count = int(rows[0][11])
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
    targets = "{TARGETS}\n[SET]\ntopology sys.stop\npoints scan-base.pts\npoints scan.pts\n"
    (work / "default.in").write_text("[control]\nfinalsize 1\n" + targets)
    subprocess.check_output([exe, "default.in"], cwd=work)
    assert len(records(work / "selected/siapoints-000001.pts")) == 1
    assert len((work / "metrics.dat").read_text().splitlines()) == 3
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
    assert any(line.split()[-2:] == ["New", "New"] for line in report)
    assert select(6, 5, mode="auto") == select(6, 5, mode="absolute") == (subset, metrics)
    assert unrelated.read_text() == "keep"
    assert [int(row[1]) for row in metrics] == [21, 16, 11, 6]
    assert [row[11:] for row in metrics] == [["2", str(n)] for n in (19, 14, 9, 4)]
    assert all(math.isnan(float(row[10])) for row in metrics)
    assert float(metrics[0][8]) == 1
    for row in metrics:
        assert math.isclose(float(row[8]), (float(row[5]) / float(metrics[0][5]))**2)
        assert row[7] == row[9]
    # Duplicating observations doubles J^T J without changing its condition.
    original = targets
    targets += "points scan-base.pts\npoints scan.pts\n"
    _, doubled = select(42, 1)
    targets = original
    for index in (4, 5):
        assert math.isclose(float(doubled[0][index]), math.sqrt(2) * float(metrics[0][index]))
    assert math.isclose(float(doubled[0][6]), float(metrics[0][6]))
    assert math.isclose(float(doubled[0][7]), float(metrics[0][7]) + 4 * math.log(2))
    assert subset.startswith(base)
    assert select(6, 1)[0] == subset
    assert select(2, 5)[0] == base

    # Compare one greedy step with exhaustive leave-one-out SVDs.
    original = targets
    for mode, weight in [("absolute", 1), ("centered", 3)]:
        targets = original.replace("points scan.pts", f"points scan.pts {weight}")
        stream.write_bytes(b"".join(points))
        chosen, _ = select(20, 1, mode=mode, design="d-optimal")
        weakest, _ = select(20, 1, mode=mode, design="e-optimal")
        alternatives = {}
        for i in range(len(points)):
            stream.write_bytes(b"".join(points[:i] + points[i+1:]))
            candidate, rows = select(20, 1, mode=mode)
            assert int(rows[0][2]) == 4
            alternatives[candidate] = float(rows[0][7]), float(rows[0][5])
        assert alternatives[chosen][0] == max(v[0] for v in alternatives.values())
        assert alternatives[weakest][1] == max(v[1] for v in alternatives.values())

    targets = original
    stream.write_bytes(b"".join(points))
    reduced, curve = select(1, 1, False, "centered", design="e-optimal")
    assert [int(row[2]) for row in curve[-5:]] == [4, 3, 2, 1, 0]
    assert select(1, 5, False, "centered", design="e-optimal")[0] == reduced
    (work / "bad.in").write_text("[control]\ndesign invalid\n" + targets)
    result = subprocess.run([exe, "bad.in"], cwd=work, capture_output=True, text=True)
    assert result.returncode and "design must be" in result.stdout + result.stderr

    centered, rows = select(6, 5, mode="centered")
    assert select(6, 1, mode="centered")[0] == centered
    _, rows = select(1, 1, False, "centered")
    assert [int(row[2]) for row in rows[-2:]] == [1, 0]
    assert all(float(v) == math.inf for v in (work / "sd.dat").read_text().splitlines()[-1].split()[1:])
    assert float(rows[-1][4]) == 0
    assert float(rows[-1][6]) == math.inf
    assert float(rows[-1][7]) == -math.inf
    assert float(rows[-1][8]) == 0

    (work / "ref.pts").write_bytes(points[0])
    reference = "[SET]\nname ref\nisreference on\ntopology sys.stop\npoint ref.pts\n"
    original = targets
    with_ref = targets.replace("{TARGETS}\n", "{TARGETS}\n" + reference)
    for mode, config in [("relative", original), ("relative", with_ref),
                         ("centered", with_ref), ("invalid", original)]:
        (work / "bad.in").write_text(f"[control]\nfinalsize 1\nenergymode {mode}\n" + config)
        result = subprocess.run([exe, "bad.in"], cwd=work, capture_output=True, text=True)
        assert result.returncode and "energymode" in result.stdout + result.stderr
    targets = with_ref + "references ref\n"
    assert select(6, 5, mode="relative") == select(6, 5, mode="auto") == select(6, 5)
    assert select(6, 5, mode="absolute") == (subset, metrics)
    # For two equal weights, centered rows are +/- half the difference.
    stream.write_bytes(points[1])
    targets = targets.replace("points scan-base.pts\n", "")
    _, relative = select(1, 1, mode="relative")
    stream.write_bytes(points[0] + points[1])
    targets = original.replace("points scan-base.pts\n", "")
    _, centered_rows = select(2, 1, mode="centered")
    assert math.isnan(float(relative[0][8]))
    assert float(relative[0][4]) > 0
    assert math.isclose(float(relative[0][4]), math.sqrt(2) * float(centered_rows[0][4]))
    targets = original

    # Mix all orders in one file and check that empty classes remain visible.
    doubles = records(data / "points-doublepert.pts")[:3]
    stream.write_bytes(b"".join(doubles + points))
    _, rows = select(2, 4)
    assert (work / "curve.dat").read_text().splitlines()[0].endswith(" base single double")
    assert rows[0][11:] == ["2", "19", "3"]
    assert rows[-1][11:] == ["2", "0", "0"]

    targets = original.replace("points scan-base.pts\n", "")
    stream.write_bytes(base + b"".join(doubles + points))
    assert select(-1, 4) == select(2, 4)

    # Compare each design to an independently centered, fixed base set.
    full_base = records(data / "points-base.pts")[:16]
    (work / "scan-base.pts").write_bytes(b"".join(full_base))
    stream.write_bytes(b"".join(points))
    targets = original.replace("points scan.pts", "points scan.pts 3.0")
    report = []
    _, rows = select(16, 5, mode="centered", report=report)
    assert report.count("# Estimated reduction in parameter uncertainty") == 2
    assert "# Sensitivity matrix rows = 16, columns = 4" in report
    def locate(prefix):
        return next(i for i, line in enumerate(report) if line.startswith(prefix))

    first, *_, last = [line.split()[2:] for line in report if line.startswith("SD ")]
    vif_start = locate("# Parameter Sensitivity and Identifiability Summary")
    vif_header = next(i for i in range(vif_start, len(report)) if report[i].endswith("CorrPar"))
    assert report[vif_header].split()[-7:] == "L2Norm VIF ISF[%] Angle ISM MaxCorr CorrPar".split()
    assert len(report[vif_header]) == len(report[vif_header+1]) == len(report[vif_header+2])
    matrix = locate("# Sensitivity correlation")
    ids = report[matrix+1].split()[-4:]
    for j, line in enumerate(report[vif_header+2:vif_header+6]):
        total, vif, percent, angle, independent, strongest = map(float, line.split()[-7:-1])
        assert total > 0
        assert vif >= 1
        assert re.fullmatch(r" \s*\d+\.\d{2} [ \d]{4}\.\d [ \d]{4}\.\d .{16}  [ -]\d\.\d{3} .{10}", line[-67:])
        fraction = independent/total
        assert math.isclose(vif, 1/fraction**2, abs_tol=0.005001, rel_tol=3e-8)
        assert math.isclose(percent, 100*fraction, abs_tol=0.050001)
        assert math.isclose(angle, math.degrees(math.asin(fraction)), abs_tol=0.050001)
        pairwise = dict(zip(ids, map(float, report[matrix+3+j].split()[-4:])))
        del pairwise[ids[j]]
        assert math.isclose(strongest, pairwise[line.split()[-1]], abs_tol=0.000501)
        assert math.isclose(abs(strongest), max(map(abs, pairwise.values())), abs_tol=0.000501)
    corr = locate("# Parameter estimate correlation from SVD")
    sigma = locate("# Mode   Singular value")
    assert vif_header < locate("# Sensitivity correlation") < locate("# SVD rank tolerance") < sigma
    assert corr == sigma + 5
    assert corr < locate("# Poorly determined combinations")
    gain = next(i for i, line in enumerate(report) if "Fixed observation (%)" in line)
    assert "# Column  Global ID  Realm  Term" not in report
    assert report[corr + 1].split()[1:10] == "ID ST Iden Realm TI TJ TK TL PN".split()
    for table in (locate("# Sensitivity correlation"), corr):
        assert report[table + 2].endswith(" ------" * 4)
        assert len(report[table + 1]) == len(report[table + 2]) == len(report[table + 3])
    assert report[gain + 1].startswith("# ---- -- ------")
    assert corr < gain < locate("SIA ")
    for j in range(4):
        fields = report[corr + 3 + j].split()
        assert fields[0] == report[corr + 1].split()[10 + j]
        assert fields[1:4] == ["T", "----", "bond_k"]
        assert fields[:9] == report[gain + 2 + j].split()[:9]
        assert fields[9 + j] == "1.000"
        obs, penalty = report[gain + 2 + j].split()[-2:]
        assert math.isclose(100 - float(obs), 100*float(first[j])/float(last[j]), abs_tol=1e-6)
        assert math.isclose(100 - float(penalty), 100*float(first[j+4])/float(last[j+4]), abs_tol=1e-6)
        assert math.isclose(100 - float(penalty), (100 - float(obs)) * math.sqrt((16 + 19*3)/16), abs_tol=1e-6)
    assert math.isclose(float(report[sigma + 1].split()[1]), float(rows[-1][4])/4, rel_tol=1e-8)
    selected = report[locate("# Selected energy (centered)"):]
    assert selected.count("# Sensitivity matrix rows = 16, columns = 4") == 1
    assert any("original base to selected points" in line for line in selected)
    gain_start = next(i for i, line in enumerate(selected) if "Fixed observation (%)" in line)
    assert all(abs(float(x)) < 1e-8 for line in selected[gain_start+2:gain_start+6] for x in line.split()[-2:])
    assert math.isclose(float(rows[-1][10]), 1)
    for row in rows:
        expected = (float(row[5]) / float(rows[-1][5]))**2 * 16 / int(row[1])
        assert math.isclose(float(row[10]), expected)
    targets = original.replace("points scan.pts\n", "")
    report = []
    _, rows = select(1, 5, False, "centered", report)
    gain = next(i for i, line in enumerate(report) if "Fixed observation (%)" in line)
    assert all(float(x) == 0 for line in report[gain+2:gain+6] for x in line.split()[-2:])
    assert float(rows[0][10]) == 1
    assert float(rows[-1][10]) == 0
    selected = report[locate("# Selected energy (centered)"):]
    assert "# Numerical rank = 0 of 4" in selected
    zero_row = ["0.00000000E+00", "Inf", "NA", "NA", "0.00000000E+00", "NA", "NA"]
    assert sum(line.split()[-7:] == zero_row for line in selected) == 4
    assert any("NA" in line for line in selected)

    targets = original.replace("points scan-base.pts", "points scan-base.pts 0.0")
    report = []
    select(35, 5, report=report)
    assert any(line.startswith("# Base SIA unavailable") for line in report)
    assert "# Sensitivity matrix rows = 19, columns = 4" in report
    assert "# Estimated reduction in parameter uncertainty" not in report

    targets = original.replace("points scan.pts", "points scan.pts 3.0")
    report = []
    _, rows = select(20, 5, mode="centered", report=report)
    selected = report[locate("# Selected energy (centered)"):]
    mode = next(i for i, line in enumerate(selected) if line.startswith("# Mode   Singular value"))
    assert "# Sensitivity matrix rows = 20, columns = 4" in selected
    assert math.isclose(float(selected[mode+1].split()[1]), float(rows[-1][4])/math.sqrt(16+4*3), rel_tol=1e-8)
