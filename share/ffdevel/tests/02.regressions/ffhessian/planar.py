"""Run with python3 planar.py /path/to/ffhessian /path/to/tests/2026/13.amber-gbsa."""
from pathlib import Path
import subprocess
import sys


exe, data = map(Path, sys.argv[1:])
# Planar proper and improper torsions must retain their sign under small
# out-of-plane displacements in the central differences of the gradient.
for options in ([], ["solvent", data / "solv.in"]):
    command = [exe, data / "ch3cooh.stop", data / "ch3cooh.xyz", *options, "test"]
    result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode or "FF Hessian terminated normally." not in result.stdout:
        raise RuntimeError(result.stdout)
