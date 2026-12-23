"""Repeat the full certificate at 48 decimal places in an isolated copy."""
import tempfile,subprocess,sys
from pathlib import Path
from shutil import copy
if not __debug__:raise RuntimeError("Enable assertions.")
base=Path(__file__).resolve().parent
with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp)
    for name in ('physical.py','sweep.cpp','lifetimes.py','target.py'):
        copy(base/name,root/name)
    s=(base/'gaps.py').read_text()
    for a,b in [('10**38','10**48'),('range(36)','range(44)'),('73*k**73','89*k**89'),('factorial(36)','factorial(44)'),('range(18)','range(22)'),('range(16,-1,-1)','range(20,-1,-1)')]:
        assert a in s
        s=s.replace(a,b)
    (root/'gaps.py').write_text(s)
    a=(root/'target.py').read_text().replace("32 terms","42 terms").replace("65*4**65","85*4**85").replace("ONE/63","ONE/83").replace("range(30,-1,-1)","range(40,-1,-1)")
    (root/'target.py').write_text(a)
    subprocess.run([sys.executable,'-u','lifetimes.py'],cwd=root,check=True)
