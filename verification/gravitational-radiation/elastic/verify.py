"""Run the analytic identity checks and exterior integrations offline."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CHECKS = ("msolid.py", "mradial.py", "test_exterior.py")


def run(name):
    return subprocess.check_output(
        [sys.executable, str(ROOT / name)], cwd=ROOT, encoding="utf-8"
    ).replace("\r\n", "\n")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions.")
    with ThreadPoolExecutor(max_workers=3) as pool:
        solid, radial, exterior = pool.map(run, CHECKS)
    actual = solid + radial + exterior
    print(actual, end="")
    reference = (ROOT / "verification.txt").read_text(encoding="utf-8")
    if not reference.startswith(solid + radial):
        raise RuntimeError("Symbolic output differs from verification.txt. Inspect SymPy version and expressions.")
    if actual != reference:
        print("Assertions passed. Numerical output differs from the reference. Check rounding and integration settings.")
    else:
        print("All checks passed. Complete verification log reproduced.")
