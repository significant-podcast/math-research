"""Audit the symbolic connection, the cut of the transfer, and radial integration.
No experimental data or fitted waveforms enter. Use --fast for exact tests only.
"""
import sys
import sympy as s
import numpy as np
import exact
from connect import logseries
q,t=s.symbols('q t',real=True)
a=s.Rational(214,105)
b=s.Rational(15131534,1157625)
c=s.pi**2/3+s.Rational(116761,29400)
e=-s.Rational(304,15)
coeff=exact.match(6)
assert coeff[:6]==[0,0,a*t,0,b*t,e*t]
assert s.expand(coeff[6]).coeff(t,2)==s.Rational(608,15)
assert s.degree(coeff[6],t)==2
assert b==16-s.Rational(3390466,1157625)

# Independent input: Eq. (4.8) of arXiv:1607.07601. B and L include Euler's constant.
B,L=s.symbols('B L',real=True)
k=s.Rational(11,12)
alpha=a/2
c0=s.Rational(124627,44100)
z2=s.pi**2/6
h1=2*(k-B)
h2=2*(B**2+z2-2*k*B+alpha*L+c0)
h3=(-4*(B**3+3*z2*B+2*s.zeta(3))/3+4*k*(B**2+z2)
     -4*c0*B-4*alpha*(B*L+z2)+4*k*alpha*L+s.Rational(129268,33075)
     +428*s.pi**2/315)
c3=-s.Rational(2851,648)-8*s.zeta(3)/3+214*s.pi**2/315
assert s.expand(h2-h1**2/2)==a*L+c
assert s.simplify(h3-h1*h2+h1**3/3-c3)==0

# Jump calculation. Constants in even orders disappear from their own jump.
d4=s.Symbol('d4',real=True)
logh=2*q*(k-B)+q**2*(a*L+c)+q**3*c3+q**4*(b*L+d4)
logprod=s.expand(logh+logh.subs({q:-q,B:B+s.I*s.pi,L:L+s.I*s.pi}))
power=[s.S.One]
for n in range(1,5):
    power.append(s.expand(sum(j*logprod.coeff(q,j)*power[n-j] for j in range(1,n+1))/n))
cut=[s.expand(s.im(u)/s.pi) for u in power]
assert cut==[0,2,a,4*(a*L+c)-4*s.pi**2/3,s.expand(b+2*a*(a*L+c-s.pi**2))]
off=[s.simplify(u.subs(L,t+s.harmonic(n+6))*s.factorial(n+6)/4) for n,u in enumerate(cut)]
assert off[1:4]==[2520,20544,3533424+739584*t]
assert s.simplify(off[4]-s.factorial(10)/4*(b+2*a*(a*(t+s.harmonic(10))+c-s.pi**2)))==0
assert 2*a*2520*8*9==739584
assert 2*a*20544*9*10==s.diff(off[4],t)
print('Jump / pi:',cut)
print('K_n times d^(n+7), t=ln(2r0/d):',off)
print('Exact checks passed.')
if '--fast' in sys.argv: sys.exit(0)
# Separate ODE calculation. The code is numerical, not an interval enclosure.
eta=np.arange(4)
Z=float(s.EulerGamma+s.log(2))
expected=np.array([np.zeros_like(eta),np.full_like(eta,float(2*k)-2*Z,dtype=float),
    float(a)*(Z+eta)+float(c),np.full_like(eta,float(c3),dtype=float)])
for radius,points,rho,tol in [(.055,24,1.4,3e-13),(.085,32,1.1,7e-14)]:
    coef=logseries(radius,points,rho,tol,eta,64,6)
    print('Mass circle, samples, radius, tolerance:',radius,points,rho,tol)
    print('log H by order and eta (b0*z=1):')
    print(np.array2string(coef,precision=11,suppress_small=True))
    errors=[np.max(np.abs(coef[:4]-expected)),np.max(abs(np.diff(coef[4])-float(b))),
        np.max(abs(np.diff(coef[5])-float(e))),np.max(abs(np.diff(coef[6],n=2)-1216/15))]
    print('Max abs errors, orders 0-3, 4, 5, 6:',*[float(v) for v in errors])
    assert max(errors)<2e-5
print('Numerical cross-checks passed.')
