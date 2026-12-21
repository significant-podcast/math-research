"""Rational enclosures for the flat elastic l=0 response to two l=2 commands.

The proof of the projection and the compact control construction is analytic.
Units are R=c=1. All assertions use exact fractions, including Bessel bounds.
"""
from dataclasses import dataclass
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


@dataclass(frozen=True)
class Box:
    lo: F
    hi: F

    def __post_init__(self):
        assert self.lo <= self.hi

    def __add__(self, rhs):
        rhs = box(rhs)
        return Box(self.lo + rhs.lo, self.hi + rhs.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, rhs):
        return self + (-box(rhs))

    def __rsub__(self, lhs):
        return (-self) + box(lhs)

    def __mul__(self, rhs):
        rhs = box(rhs)
        products = [x * y for x in (self.lo, self.hi) for y in (rhs.lo, rhs.hi)]
        return Box(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, rhs):
        rhs = box(rhs)
        assert rhs.lo * rhs.hi > 0
        return self * Box(F(1) / rhs.hi, F(1) / rhs.lo)

    def inside(self, lo, hi):
        assert F(lo) < self.lo <= self.hi < F(hi), (float(self.lo), float(self.hi))


def box(x):
    return x if isinstance(x, Box) else Box(F(x), F(x))


def j(n, x):
    """Spherical j_n by an alternating power series with a rigorous tail."""
    assert n in (0, 1, 2) and 0 < x.lo <= x.hi < 5
    term = box(1)
    for m in range(1, n + 1):
        term = term * x / (2 * m + 1)
    total = term
    for m in range(1, 24):
        term = -term * x * x / (2 * m * (2 * m + 2 * n + 1))
        total += term
    # From the first omitted term the absolute ratio is below 1/2.
    tail = max(abs(term.lo), abs(term.hi)) * F(25, 2 * 24 * 49) * 2
    return total + Box(-tail, tail)


s, a = F(1, 8), F(5, 12)


def radial(z):
    return a * z * j(0, z) - 4 * s * j(1, z)


# Existence of a radial eigenfrequency and its nonzero derivative there.
x = Box(F("2.63929207473326079"), F("2.63929207473326080"))
assert radial(box(x.lo)).lo > 0 > radial(box(x.hi)).hi
derivative = a * (j(0, x) - x * j(1, x)) - 4 * s * (j(0, x) - 2 * j(1, x) / x)
assert derivative.hi < 0
y = Box(F("4.8186660172533920"), F("4.8186660172533921"))
omega = Box(F("1.7036557085365233"), F("1.7036557085365234"))
(a * x * x / s).inside(y.lo**2, y.hi**2)
(a * x * x).inside(omega.lo**2, omega.hi**2)
print("Radial root, frequency and transverse wavenumber certified.")

# D(omega)/omega^6 at zero from the Taylor coefficients of the traction columns.
# L2 and T2 multiply omega^2, L4 and T4 multiply omega^4.
L2 = (s * F(4, 15) / a, s * F(2, 15) / a)
T2 = (F(4, 5), F(2, 5))
L4 = ((s * F(2, 105) - a / 15) / a**2, -s / (35 * a**2))
T4 = (-F(6, 35) / s, -F(8, 105) / s)


def det(L, T):
    return L[0] * T[1] - L[1] * T[0]


assert det(L2, T2) == 0
assert det(L2, T4) + det(L4, T2) == -F(472, 13125)
print("Normalized static traction determinant = -472/13125.")

# Unit preferred quadrupole, using the two regular longitudinal and shear waves.
L = (24*s*j(2,x) - 4*s*x*j(1,x) - a*x*x*j(2,x),
     2*s*(x*j(1,x) - 4*j(2,x)))
T = (12*s*(y*j(1,y) - 4*j(2,y)),
     s*((16-y*y)*j(2,y) - 2*y*j(1,y)))
rhs = (2*s, s)
D = det(L, T)
D.inside("0.02300916", "0.02300917")
CL, CT = det(rhs, T) / D, det(L, rhs) / D
CL.inside("7.1776090", "7.1776091")
CT.inside("-2.6345806", "-2.6345805")
print("Quadrupole traction determinant and two amplitudes certified.")

# Bessel overlap and quadratic force per unit radial mass and unit A:B.
Ixx = (j(1,x)*j(1,x) - j(0,x)*j(2,x)) / 2
Ixy = (x*j(2,x)*j(1,y) - y*j(2,y)*j(1,x)) / (x*x-y*y)
Ixx.inside("0.05552570", "0.05552571")
Ixy.inside("0.02262400", "0.02262401")
W = F(2,15) * (CL*x*Ixx + 3*CT*y*Ixy) / Ixx
W.inside("0.45677839", "0.45677840")
force = -2*a*x*x*W
force.inside("-2.65154631", "-2.65154630")
print("Overlap in (0.45677839, 0.45677840).")
print("Radial force coefficient in (-2.65154631, -2.65154630).")
