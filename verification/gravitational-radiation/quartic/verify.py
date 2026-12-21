"""Run the exact checks and compare the saved log. No network access needed."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess
import sys
from tempfile import TemporaryDirectory

root = Path(__file__).resolve().parent
checks = ["qphysics.py", "qjoint.py", "qnull.py", "check_joint_memory.py"]


def run(name):
    result = subprocess.check_output([sys.executable, str(root / name)], cwd=root)
    return result.decode("utf-8").replace("\r\n", "\n")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions for these certificates.")
    with ThreadPoolExecutor(max_workers=4) as pool:
        result = "".join(pool.map(run, checks))
    print(result, end="")
    if result != (root / "verification.txt").read_text(encoding="utf-8"):
        raise RuntimeError("Scripts passed, but printed text differs from the saved log. Check versions and rounding.")
    with TemporaryDirectory() as temp:
        subprocess.run([sys.executable, str(root / "qplot.py")], cwd=temp, check=True)
        if (Path(temp) / "pulse-plot.tex").read_text() != (root / "pulse-plot.tex").read_text():
            raise RuntimeError("The regenerated figure differs from pulse-plot.tex.")
    print("All checks passed. Complete verification log and figure reproduced.")

