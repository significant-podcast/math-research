"""Exact symbolic checks for the weak-field mass-floor argument.

Only algebraic identities and finite-dimensional inequalities are tested.
No conclusion about evolution, regularity or gauge existence follows from this file.
"""
from itertools import combinations

import sympy as sp

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

R = sp.Rational
eye = sp.eye(3)


def zero(value):
    assert sp.cancel(value) == 0, value


def positive_coefficients(poly, *variables):
    """Positivity on the closed nonnegative orthant, including its origin."""
    polynomial = sp.Poly(sp.expand(poly), *variables)
    assert polynomial.TC() > 0
    assert all(c >= 0 for c in polynomial.coeffs())


# Principal stretches l_i.  W0 excludes -p* J.  Normalize energies by rho.
l = sp.symbols("l1:4", positive=True)
J = sp.prod(l)
E = sp.Matrix([(a*a-1)/2 for a in l])
k, shear = R(1,4), R(1,8)
A = 2*shear*eye + (k-2*shear/3)*sp.ones(3)
U = E.dot(A*E)/2
H = A*E
p, clock = sp.symbols("p clock", real=True)
W0 = 1+p+clock+U
W = W0-p*J
D = [a*sp.diff(W0,a) for a in l]
energy = W/J
pressure = [-a*sp.diff(W,a)/J for a in l]
xsum = sum(a*a for a in l)
zero(U - (sum((a*a-1)**2 for a in l)+R(2,3)*(xsum-3)**2)/32)
zero(sum(D)-4*U-sum(H))
zero(sum(H)-R(3,8)*(xsum-3))
assert A.eigenvals() == {R(1,4): 2, R(3,4): 1}
for i,a in enumerate(l):
    zero(H[i]-(3*a*a+2*xsum-9)/24)
    zero(D[i]-a*a*H[i])
    zero(pressure[i]-(p-D[i]/J))
    zero(energy+pressure[i]-(W0-D[i])/J)
    zero(-a*sp.diff(energy,a)-(W0-D[i])/J)
    longitudinal = D[i]+A[i,i]*a**4
    zero(-a*sp.diff(pressure[i],a)-longitudinal/J)
    zero(longitudinal-a*a*(13*a*a+2*xsum-9)/24)
    zero(D[i]+longitudinal-(8*a**4+(2*xsum-9)*a*a)/12)
    assert A[i,i] == R(5,12)
    # H_i^2 <= 2 A_ii U by positivity of all principal minors.
    B = A[i,i]*A - A[:,i]*A[i,:]
    zero(E.dot(B*E)-(2*A[i,i]*U-H[i]**2))
    for size in range(1,4):
        for sub in combinations(range(3),size):
            assert B.extract(sub,sub).det() >= 0
print("Principal stresses, inertias, longitudinal speeds and stiffness bound checked.")

# If D_i > 0, write d=D_i/W0.  Causality implies 2d+d^2/2 <= 1.
d, r, z = sp.symbols("d r z", nonnegative=True)
dmax = sp.sqrt(6)-2
margin = 5-2*sp.sqrt(6)
zero(2*dmax+dmax**2/2-1)
zero(margin-(1-2*dmax))
assert 0 < dmax < R(1,2) and margin > 0
# Gamma = 1+r.  The excess at dmax over the claimed bound is nonnegative.
G = 1+r
v2 = 1-G**(-2)
zero(G*(1-dmax*v2)-1-margin*r-dmax*r*r/G)
# Exact normal energy per reference volume; w_i^2 are rest-frame components.
w1,w2 = sp.symbols("w1 w2", nonnegative=True)
wsq = (w1,w2,v2-w1-w2)
normal = G*J*(energy+sum(P*v for P,v in zip(pressure,wsq)))
zero(normal - (G*(W0-sum(t*v for t,v in zip(D,wsq)))-p*J/G))
print("Normal-energy identity and strictly positive kinetic margin 5 - 2 sqrt(6) checked.")

# min(l_i^2) <= 1/8 would imply S=sum(l_i^2) >= 59/16 by c_L^2 >= 0.
# Then max(l_i^2) = (S-1/8)/2 + r, r >= 0.  The opposing bounds on W0
# are incompatible even after replacing sum(l_i^4) by S^2.
S = R(59,16)+z
y = (S-R(1,8))/2
zero(13*R(1,8)+2*S-9-2*z)
def lower_bound(x):
    return (8*x*x+(2*S-9)*x)/12
upper_bound = R(9,8)+(S*S-2*S+3+R(2,3)*(S-3)**2)/32
gap = lower_bound(y+r)-upper_bound
positive_coefficients(gap, r,z)
zero(gap.subs(r,0)-(19*z*z/96+937*z/768+R(11083,24576)))
print("Causality excludes squared proper stretches <= 1/8 when W0-U <= 9 rho/8.")

# Flat second Taylor coefficient of int sqrt(g) R(g) in the TT + trace chart.
# Rotate the Fourier covector to the third axis.  Ric' is the Euclidean
# linearized Ricci symbol; -1/2 h:G' is the integrated quadratic coefficient.
a,b,u,q = sp.symbols("a b u q", real=True)
xi = sp.Matrix([0,0,q])
T = sp.Matrix([[a,b,0],[b,-a,0],[0,0,0]])
h = T+u*eye
assert T.trace()==0 and T*xi==sp.zeros(3,1)
ric = (q*q*h + h.trace()*xi*xi.T - xi*(h*xi).T - (h*xi)*xi.T)/2
zero(ric.trace()-2*q*q*u)
einstein = ric-ric.trace()*eye/2
quadratic = -(h*einstein).trace()/2
zero(quadratic - q*q*(-(T*T).trace()/4+u*u/2))
print("Fourier constraint symbol and TT/trace curvature coefficients -1/4, +1/2 checked.")

# Static field equations and the lapse multiplier at fixed reference volume.
rho,P,N,dN = sp.symbols("rho P N dN", real=True)
ddN = sp.Matrix(3,3,lambda i,j: sp.Symbol(f"N{min(i,j)}{max(i,j)}"))
lapN = 4*sp.pi*N*(rho+3*P)
ddN[2,2] = lapN-ddN[0,0]-ddN[1,1]
ric0 = ddN/N + 4*sp.pi*(rho-P)*eye
zero(ric0.trace()-16*sp.pi*rho)
bulk = ddN-lapN*eye-N*(ric0-ric0.trace()*eye/2)
for entry in bulk+8*sp.pi*N*P*eye:
    zero(entry)
zero(-N*P*h.trace()/2-(bulk*h).trace()/(16*sp.pi))
dP = -(rho+P)*dN/N
zero(rho*dN+(P*dN+N*dP))
I,calB,amp = sp.symbols("I B amp",positive=True)
clock_lapse = N*(amp*I/N+(amp*I)**2/(2*calB))
zero(clock_lapse.diff(amp).subs(amp,0)-I)
print("Static lapse, hydrostatic shape, metric pressure and clock cancellations checked.")
