"""Check the projections, lag transforms and constants in the two-limit report."""
import sympy as s

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

x, y, z = s.symbols("x y z", real=True)
v = s.Matrix([x, y, z])
A = s.diag(-1, -1, 2) / s.sqrt(6)
B = s.diag(1, -1, 0) / s.sqrt(2)
F = s.Rational

def sphere_average(p):
    """The exact even monomial integral in dimension three."""
    ans = 0
    for (i, j, k), coefficient in s.Poly(s.expand(p), x, y, z).terms():
        if i%2 or j%2 or k%2:
            continue
        ans += (coefficient*s.factorial2(i-1)*s.factorial2(j-1)
                *s.factorial2(k-1)/s.factorial2(i+j+k+1))
    return s.simplify(ans)

def angular(a, b):
    return 4*((a*b).trace()-2*(a*v).dot(b*v)
              +v.dot(a*v)*v.dot(b*v)/2)

def zero(value):
    assert s.simplify(value) == 0, value

q = angular(A,B)
b = 735*s.sqrt(3)/16 * (z*z-F(1,7)) * (x*x-y*y)
solid = (z*z-v.dot(v)/7)*(x*x-y*y)
zero(sum(s.diff(solid,i,2) for i in v))
zero(sphere_average(q*b)-1)
zero(sphere_average(q))
for a in [A,B]:
    zero(sphere_average(angular(a,a))-F(8,5))
    zero(sphere_average(b*angular(a,a)))
# At fixed z the absolute maximum of |x^2-y^2| is 1-z^2.
t = s.symbols("t", real=True)
poly = (t-F(1,7))*(1-t)
candidates = [s.S(0), s.S(1)] + s.solve(poly.diff(t), t)
maximum = max(abs(poly.subs(t,u)) for u in candidates if 0<=u<=1)
zero(maximum*735*s.sqrt(3)/16-135*s.sqrt(3)/16)
print("TT power, degree-four harmonic, mixed normalization and maximum verified.")

a = s.symbols("a", real=True)
lag = s.symbols("lag", positive=True)
kernel = s.gamma(a+1)*s.cos(s.pi*(a+1)/2)/(s.pi*lag**(a+1))
cubic = kernel.subs(a,7)*2*s.pi/4
quartic = kernel.diff(a).subs(a,8)*(-F(428,105))/4
zero(cubic*lag**8-2520)
zero(quartic*lag**9-20544)
zero(quartic*lag/(8*cubic)-F(107,105))
zero(-F(428,105)/4+F(107,105))
print("Off-diagonal Fourier coefficients 2520, 20544, ratio +107/105 and packet factor -107/105 verified.")

for ell in (2,4):
    r = s.symbols("r", positive=True)
    leg = s.legendre(ell,1-t/r)/2
    for degree in range(ell):
        zero(s.integrate(t**degree*leg,(t,0,2*r)))
    assert s.integrate(t**ell*leg,(t,0,2*r)) != 0
# A moving profile is constant under exchanging the four sign products
# after the signed finite difference divides by 4 eps^2.
eps, u = s.symbols("eps u", positive=True)
f = s.Function("f")
def excursion(lam,mu):
    return lam*mu*f(u-1/(lam**2+mu**2))
centered = sum(i*j*excursion(i*eps,j*eps) for i in [-1,1]
               for j in [-1,1])/(4*eps**2)
zero(centered.subs(u,1/(2*eps**2))-f(0))
print("Full-cone moments through ell-1 and delayed centered excursion verified.")

