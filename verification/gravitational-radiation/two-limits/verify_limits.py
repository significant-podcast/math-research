"""Run all four checks and compare the printed statements to verification.txt."""
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Do not disable Python assertions.")

root = Path(__file__).resolve().parent
checks = ("check_mass.py", "check_master.py", "check_cone.py", "check_limits.py")
log = ""
for script in checks:
    line = "=== " + script + " ===\n"
    raw = subprocess.check_output([sys.executable, script], cwd=root, text=True)
    print(line + raw, end="")
    log += line + raw
if (root / "verification.txt").read_text() != log:
    raise RuntimeError("The checks ran but their text differs from verification.txt.")
print("All four scripts passed and reproduced the reference log.")

