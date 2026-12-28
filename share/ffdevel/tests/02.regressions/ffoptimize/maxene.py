"""Run with python3 maxene.py /path/to/ffoptimize /path/to/tests/2026/13.amber-gbsa."""
from pathlib import Path
import os
import subprocess
import sys
import tempfile


exe, data = (Path(arg).resolve() for arg in sys.argv[1:])
with tempfile.TemporaryDirectory() as tmp:
    work = Path(tmp)
    (work / "sys.stop").symlink_to(data / "ch3cooh.stop")
    xyz = (data / "ch3cooh.xyz").read_text()
    (work / "data.pts").write_text("".join(xyz + f"ENERGY\n{e}\n" for e in (-108, -110, -107)))
    (work / "ctrl").write_text("""{FFPARAMS}
[control]
verbosity 0
{FFERROR}
[bonds]
enabled on
{FFEVAL}
[parameters]
enable bond_k
""")
    for shift, mode, cutoff in (("off", "auto", 2), ("on", "boltzmann", 2),
                                ("on", "auto", 0), ("off", "auto", 3), ("off", "auto", -1)):
        (work / "targets").write_text(f"""{{TARGETS}}
[SET]
name acid
topology sys.stop
shift2zero {shift}
wmode {mode}
maxene {cutoff}
points data.pts
""")
        log = subprocess.check_output([exe, "targets", "ctrl"], cwd=work, text=True,
                                      env=dict(os.environ, OMP_NUM_THREADS="1"))
        marker = "# Filter: maxene\n"
        final = "Final list: Number of target points"
        if cutoff < 0:
            assert marker not in log and final not in log
            continue

        # The filter lists only points strictly above the cutoff.
        before, report = log.split(marker, 1)
        header, _, separator, *lines = report.splitlines()
        assert float(header.split(">")[1].split()[0]) == cutoff
        end = lines.index(separator)
        excluded = [(int(point), float(energy))
                    for point, energy in (row.split() for row in lines[:end])]
        expected = [(point, energy) for point, energy in enumerate((2, 0, 3), 1)
                    if energy > cutoff]
        assert excluded == expected
        count = lines[end + 1]
        assert count.startswith("# Number of removed points:")
        assert int(count.split(":")[-1]) == len(expected)

        # Use the last pre-filter table to check retained weights.
        weights = {int(row[0]): float(row[2]) for row in map(str.split, before.splitlines())
                   if len(row) > 2 and row[1].startswith("data.pts:")}
        assert weights[2] == 1
        if mode == "boltzmann":
            assert 0 < weights[1] < 1
        else:
            assert weights[1] == 1

        # Only a reduced set gets a final table. IDs change, source names do not.
        if not expected:
            assert final not in report
            continue
        kept = [point for point, energy in enumerate((2, 0, 3), 1) if energy <= cutoff]
        summary, table = report.split(final, 1)[1].split("\n", 1)
        assert int(summary.split("=")[1]) == len(kept)
        rows = [row.split() for row in table.strip().split("\n\n", 1)[0].splitlines()
                if not row.startswith("#")]
        assert [(int(row[0]), row[1], float(row[2])) for row in rows] == [
            (index, f"data.pts:{point:05d}", weights[point])
            for index, point in enumerate(kept, 1)
        ]
