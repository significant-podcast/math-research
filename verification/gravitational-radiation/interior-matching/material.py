"""Exact material, static normalization, optical delay and flat front checks."""
import sympy as S

k, s, a, b, c = S.symbols("k s a b c", positive=True)
d = 2*b+5*c
equilibrium = [s*(10*b+4*c)+2*(k+s/3)*d-2*(1+3*k),
               a+2*b+c, k*(d-3)+2*s*(b+2*c-d/3)]
abc = S.solve(equilibrium,[a,b,c], dict=True)[0]
material = {k:S.Rational(1,4), s:S.Rational(1,8)}
coeffs = [S.factor(x.subs(abc).subs(material)) for x in [a,b,c,d]]
assert [v*59 for v in coeffs] == [-191,101,-11,147]
# The potential satisfies the conformally rescaled lapse equation.
H = (1+3*k)*(3-d)-2
L = ((b-H/7)/5).subs(abc).factor()
assert S.simplify(S.limit(s*L,s,0)-S.Rational(1,19)) == 0
ell = L.subs(material)
assert ell == S.Rational(309,826)
print("static a,b,c,d =",coeffs)
print("lambda/(MR^4), leading =",L,"=",ell)
print("18 lambda/(MR^4) =",18*ell,"; tidal log factor =",8*ell/5)
# Separate command static gain expansion uses Xi=(2/5)m x.Ax.
gain = -3-2*b/5+((1+3*k)*(6-2*d)/5+S.Rational(21,5))/7
assert gain.subs(abc).subs(material) == -S.Rational(179,59)
print("static command correction =",gain.subs(abc).subs(material))
# Static master mapping in RW gauge.
r,M,C,z,R,y = S.symbols("r M C z R y",positive=True)
f=1-2*M/r
def zerilli(H,K):
    return r/3*(K+f*(H-r*S.diff(K,r))/(2+3*M/r))
G=(1+3*M/r-6*(M/r)**3)/(1+3*M/(2*r))
assert S.simplify(zerilli(r**2*f,r**2-2*M**2)-r**3*G/6)==0
assert S.simplify(zerilli(r**(-3),r**(-3)).subs(M,0)-r**(-2))==0
# Center travel time integral in dimensionless radius y.
B=S.sqrt(1-2*C*y**2)
N=(3*S.sqrt(1-2*C)-B)/2
travel=S.integrate(S.series(1/(B*N),C,0,3).removeO(),(y,0,1))
print("center-to-surface time / R through C^2 =",travel)
assert travel.coeff(C,1)==S.Rational(5,3)
# Independent direct matter stress in a flat ball. Displacements do
# not affect the leading angular TF coefficient at large positive z.
v=S.symbols("v",real=True)
mu=3*M/(32*S.pi*R**3)
Q0=2*M*R**2/5
shear=4*mu*S.integrate(S.pi*(R**2-v**2)*S.exp(z*(v-R)),(v,-R,R))
front=S.limit(z**2*R**4*shear/Q0,z,S.oo)
print("flat limit of (zR)^4 H =",front)
assert front==S.Rational(15,8)
