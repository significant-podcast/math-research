"""Exact scalar checks on propagation, flux and the order of limits.

This verifies the finite algebra of the two-channel inverse, not the analytic
energy estimate or the existence of the retarded evolution.
"""
import sympy as S
from ttmatter import series
from contextlib import redirect_stdout
from io import StringIO

C,p,F,G,b,a,v1,L=S.symbols("C p F G b a v1 L")
a2=S.Rational(214,105)
q=C*p
r=-18*p**5*(C*F+C**2*G)
v=-S.Rational(1,45)+v1*q
# A^2 starts at mass degree 4, so only I+L A is needed here.
d=-a2*q**2
off=S.Rational(4,45)*q
delta=L*(d+r*off-r*d*v)
# -log(1+r v+delta), modulo C^4, with the exterior phase factored out
x=r*v+delta
expr=S.expand(-x+x**2/2-x**3/3)
L2=S.expand(expr.coeff(C,2).coeff(L))
L3=S.expand(expr.coeff(C,3).coeff(L))
assert S.simplify(L2-a2*p**2-S.Rational(8,5)*p**6*F)==0
assert S.simplify(L3-(S.Rational(8,5)*p**6*G-S.Rational(4,5)*a2*p**7*F-S.Rational(16,25)*p**11*F**2))==0
assert all(expr.coeff(C,i).coeff(L,j)==0 for i in range(4) for j in [2,3])
print("[C^2 L] =",L2)
print("[C^3 L] =",L3)
# Test a denominator with a symbolic coupled-matter pole.
s,O=S.symbols("s O",positive=True)
A=16*s**2*b**2/(5*O**4)
gamma=A*O**4/5
pole=S.I*O-C*gamma
assert S.expand(pole**2+O**2+S.Rational(2,5)*C*A*pole**5).coeff(C,1)==0
residue_sq=(8*s**2*a*b/5)**2
assert S.cancel(residue_sq/gamma)==4*s**2*a**2
print("linewidth =",gamma,"; two-peak area =",S.cancel(residue_sq/gamma))
# Compare the direct TT series in the other gauge through p^10.
with redirect_stdout(StringIO()):
    full=series(n=9)
from pathlib import Path
rows=(Path(__file__).parent/'results'/'polarstar.txt').read_text().splitlines()
for j in range(6):
    coef=next(line for line in rows if line.startswith(f'p^{2*j}: ')).split(' = ')[0].split(': ')[1]
    assert str(full[j])==coef
print("Two independent series agree through p^10.")
