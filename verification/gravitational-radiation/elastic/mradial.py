"""Exact algebra for the even quadrupole in a Schwarzschild exterior.

Run with Python and SymPy. This checks the radial equation, series matching,
power and Fourier constants in the surface calculation. Analytic remainder estimates
and the physical scope of linear response require separate arguments.
"""
import sympy as s

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

w, x = s.symbols("w x", positive=True)  # w=M/r, x=zr, mu=xw
f = 1 - 2*w
L = 4 + 6*w
# Martel and Poisson, gr-qc/0502028, (4.25)-(4.26), ell=2.
U = (16*(6 + 6*w) + 36*w**2*(4 + 2*w))/L**2
assert s.cancel(U - (24+24*w+36*w**2+18*w**3)/(2+3*w)**2) == 0
P = 2*w/f
Q = 6 - 2*P - U/f


def D(g):
    """r d/dr at fixed M and z."""
    return x*s.diff(g, x) - w*s.diff(g, w)


# Remove the radius-independent normalization. The outgoing mode X is
# proportional to x^(-2) A. In tortoise coordinates d/dr_* = f d/dr.
A = s.Function("A")(x, w)
X = A/x**2
radial = f*(D(f*D(X)) - f*D(X)) - (x**2 + f*U)*X
reduced = D(D(A)) + (P-5)*D(A) + Q*A - x**2*A/f**2
assert s.cancel(radial*x**2/f**2 - reduced) == 0
flat = s.exp(-x)*(1 + x + x**2/3)
assert s.simplify(D(D(flat)) - 5*D(flat) - x**2*flat) == 0
assert s.series(flat, x, 0, 4).removeO() == 1 - x**2/6

# Solve A = F + x^2 B + C (xw)^2 log(x) F through degree N in w.
# Multiplication by a real analytic scalar in mu leaves the ODE invariant.
N = 8
C, B2 = s.symbols("C B2", real=True)


def coefficients(g):
    return [s.expand(g).coeff(w, i) for i in range(N+1)]


p, q, t = [coefficients(s.series(g, w, 0, N+1).removeO())
           for g in (P, Q, f**-2)]
assert p[:3] == [0, 2, 4] and q[:3] == [0, -4, -s.Rational(79, 2)]


def lower(v, j, n):
    # Off-diagonal contributions at x^j w^n. The diagonal is (j-n)(j-n-5).
    return sum(((j-i)*p[n-i]+q[n-i])*v[i] for i in range(n))


F = [s.Integer(1)]
for n in range(1, N+1):
    F.append(-lower(F, 0, n)/(n*(n+5)))
assert F[:3] == [1, s.Rational(2, 3), s.Rational(87, 28)]

B = []
for n in range(N+1):
    force = sum(t[n-i]*F[i] for i in range(n+1))
    # L(mu^2 log(x) F) = mu^2 [ (P-5)F - 2w F' ].
    logterm = 0
    if n >= 2:
        k = n-2
        logterm = C*(sum(p[k-i]*F[i] for i in range(k+1)) - (5+2*k)*F[k])
    rhs = force - lower(B, 2, n) - logterm
    if n == 2:
        C, = s.solve(rhs, C)
        B.append(B2)  # Free coefficient set by the outgoing boundary condition.
    else:
        B.append(s.expand(rhs/((2-n)*(-3-n))))
assert B[:2] == [-s.Rational(1, 6), -s.Rational(7, 6)]
assert C == -s.Rational(214, 105)
print("F[0:3] =", F[:3], " B[0:2] =", B[:2], " C =", C)


def poly(v):
    return sum(c*w**i for i, c in enumerate(v))


def vanishes(g):
    num, den = s.fraction(s.cancel(g))
    assert den.subs(w, 0) != 0
    assert all(v == 0 for v in coefficients(num))


def radial_part(g, j):
    return j*g + D(g)


def op(g, j):
    dg = radial_part(g, j)
    return radial_part(dg, j) + (P-5)*dg + Q*g


F, B = poly(F), poly(B)
vanishes(op(F, 0))
vanishes(op(B, 2) + C*w**2*((P-5)*F + 2*D(F)) - F/f**2)
assert s.series(2*B/F, w, 0, 2).removeO() == -s.Rational(1, 3) - 19*w/9
print("Radial recurrences verified through w^%d. 2B/F = -1/3 - 19w/9 + O(w^2)." % N)

# The prescribed boundary value 3 F q/R^2 gives H=(2mu)^(-2mu) F/A
# for news divided by z^3 q. Positive frequency, z = -i omega.
M, R, omega = s.symbols("M R omega", positive=True)
c, d, beta, ell, ell2 = s.symbols("c d beta ell ell2", real=True)
# beta=B/F, ell=log(omega R), ell2=log(2 M omega).
z = -s.I*omega
mu = M*z
log_coulomb = -2*mu*(ell2-s.I*s.pi/2)
assert s.expand(log_coulomb+s.conjugate(log_coulomb)) == 2*s.pi*M*omega
ratio = (1+c*mu)*(1+C*mu**2*(ell-s.I*s.pi/2)+beta*(R*z)**2)+d*mu**3
power_den = s.expand(ratio*s.conjugate(ratio))
DR = 2*R**2*beta - c**2*M**2
scaled_power = 1 + omega**2*(2*C*M**2*ell + DR)
test = s.expand(power_den*scaled_power - 1)
assert all(test.coeff(omega, k) == 0 for k in range(4))
print("Power / exp(2 pi M |omega|) has log coefficient", 2*C, "and no cubic term.")

# Inverse Fourier transform away from zero separation, mixing factor 1/4.
v, gap = s.symbols("v gap", positive=True)
kernel = s.gamma(v+1)*s.cos(s.pi*(v+1)/2)/(s.pi*gap**(v+1))
assert s.simplify(2*s.pi*kernel.subs(v, 7)/4) == 2520/gap**8
assert s.simplify(2*C*s.diff(kernel, v).subs(v, 8)/4) == 20544/gap**9
assert s.simplify(2*s.pi*kernel.subs(v, 9)/4) == -181440/gap**10
assert s.simplify(s.diff(kernel, v).subs(v, 9)/kernel.subs(v, 9)
                  - s.harmonic(9) + s.EulerGamma + s.log(gap)) == 0
assert 181440//3 == 60480
print("Mixed kernels 2520 M/d^8 and 20544 M^2/d^9. Leading large-R correction 60480 M R^2/d^10.")
