"""Run with python3 siapoints.py /path/to/siapoints /path/to/2026/20.genpoints."""
from pathlib import Path
import re
import subprocess
import sys
import tempfile


def records(path):
    # Split the 17-atom genpoints fixture without stripping trailing whitespace.
    return re.split(rb"(?=^ +17 *\r?$)", path.read_bytes(), flags=re.M)[1:]


def select(count, batch, protect=True):
    output = work / "subset.pts"
    metrics = work / "curve.dat"
    # Reuse both paths to check that each run replaces previous results.
    (work / "scan.in").write_text(
        "[files]\npoints subset.pts\nmetrics curve.dat\n"
        f"[control]\nfinalsize {count}\nbatchsize {batch}\n"
        f"keepbase {'on' if protect else 'off'}\n"
        "[parameters]\nenable bond_k\n" + targets
    )
    log = subprocess.check_output([exe, "scan.in"], cwd=work, text=True)
    rows = [line.split() for line in log.splitlines() if line.startswith("SIA ")]
    lines = metrics.read_text().splitlines()
    assert lines[0].startswith("# points rank weak")
    assert [line.split() for line in lines[1:]] == [row[1:] for row in rows]
    assert all(sum(map(int, row[8:])) == int(row[1]) for row in rows)
    assert len(records(output)) == count
    return output.read_bytes(), rows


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
    assert len(records(work / "selected.pts")) == 1
    assert len((work / "metrics.dat").read_text().splitlines()) == 3
    assert select(21, 5)[0] == base + stream.read_bytes()
    subset, metrics = select(6, 5)
    assert [int(row[1]) for row in metrics] == [21, 16, 11, 6]
    assert [row[8:] for row in metrics] == [["2", str(n)] for n in (19, 14, 9, 4)]
    assert subset.startswith(base)
    assert select(6, 1)[0] == subset
    assert select(2, 5)[0] == base

    # Compare one greedy step with exhaustive leave-one-out SVDs.
    chosen, _ = select(20, 1)
    alternatives = {}
    for i in range(len(points)):
        stream.write_bytes(b"".join(points[:i] + points[i+1:]))
        candidate, rows = select(20, 1)
        assert int(rows[0][2]) == 4
        alternatives[candidate] = float(rows[0][7])
    assert alternatives[chosen] == max(alternatives.values())

    # Mix all orders in one file and check that empty classes remain visible.
    doubles = records(data / "points-doublepert.pts")[:3]
    stream.write_bytes(b"".join(doubles + points))
    _, rows = select(2, 4)
    assert (work / "curve.dat").read_text().splitlines()[0].endswith(" base single double")
    assert rows[0][8:] == ["2", "19", "3"]
    assert rows[-1][8:] == ["2", "0", "0"]
