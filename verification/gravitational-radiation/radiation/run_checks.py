#!/usr/bin/env python3
"""Run all the finite certificates with assertions enabled, using no network."""
from pathlib import Path
import os
import subprocess
import sys

directory = Path(__file__).resolve().parent
environment = dict(os.environ)
environment.pop('PYTHONOPTIMIZE', None)
for name in ("radiation", "memory", "entropy", "jacobi"):
    filename = f"check_{name}.py"
    print(f"\n{filename}", flush=True)
    subprocess.run([sys.executable, filename], cwd=directory, env=environment, check=True)

print("\nAll four sets of assertions passed.")
