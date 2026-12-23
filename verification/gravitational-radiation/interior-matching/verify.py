"""Run the checks in separate processes, then compare the harmonic coefficients."""
from pathlib import Path
import subprocess
import sys

here = Path(__file__).resolve().parent
reports = here / 'results'
reports.mkdir(exist_ok=True)
if not __debug__:
    raise SystemExit("Run without -O so assertions are enabled")
for stem in ('material', 'normal', 'polar', 'axial', 'jost', 'exact'):
    print('Checking', stem, flush=True)
    cmd = [sys.executable, str(here/(stem+'.py'))]
    if stem=='exact':
        cmd.append('6')
    result = subprocess.run(cmd, check=True, capture_output=True, text=True, cwd=here)
    (reports/(stem+'.txt')).write_text(result.stdout, encoding='utf-8')
    if stem=='exact':
        line = result.stdout.splitlines()[-1]
        for term in ['214*t/105', '15131534*t/1157625', '-304*t/15', '608*t**2/15']:
            assert term in line, (term, line)
        from fractions import Fraction as F
        assert -F(3390466,1157625)-F(15131534,1157625)==-16
print("All checks passed. See results/ for full output.")
