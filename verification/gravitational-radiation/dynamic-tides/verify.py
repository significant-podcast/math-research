"""Reproduce the derivation checks in this folder. No network access required."""
from pathlib import Path
import subprocess
import sys
import os
if not __debug__:
    raise SystemExit('Keep assertions enabled.')
here=Path(__file__).resolve().parent
folder=here/'results'
folder.mkdir(exist_ok=True)
for stem in ('normal','ttmatter','zeros','overlaps','modes','polarstar','static2','coeff2','verifycoeff','response','transfer'):
    print('Checking',stem,flush=True)
    result=subprocess.run([sys.executable,str(here/(stem+'.py'))],cwd=here,
                          stdout=subprocess.PIPE,check=True,text=True)
    (folder/(stem+'.txt')).write_text(result.stdout,encoding='utf-8')
print('All programs completed. Output saved in results/.')
