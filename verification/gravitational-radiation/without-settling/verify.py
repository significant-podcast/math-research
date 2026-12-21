"""Run all four verification programs from an extracted copy of this folder."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CHECKS = ("check_radial.py", "check_signal.py", "initial_data.py", "check_exterior.py")


def run(name):
    return subprocess.check_output(
        [sys.executable, str(ROOT / name)], cwd=ROOT, encoding="utf-8"
    ).replace("\r\n", "\n")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    with ThreadPoolExecutor(max_workers=4) as pool:
        result = "".join(pool.map(run, CHECKS))
    print(result, end="")
    path = ROOT / "verification.txt"
    if path.exists():
        if result == path.read_text(encoding="utf-8"):
            print("All assertions passed. Complete reference log reproduced.")
        else:
            print("Assertions passed. Output differs from reference. Inspect floating-point rounding and versions.")

