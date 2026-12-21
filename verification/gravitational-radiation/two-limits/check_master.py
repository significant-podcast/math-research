"""Independent symbolic check of the auxiliary flat master equation.

Use retarded coordinates (u,r,z=cos(theta),phi) and arbitrary radial-time
functions. Compute the first variation of Ricci from Christoffel symbols,
rather than inserting a reduced perturbation equation. No equation of motion
is imposed on f, j or G. All operations are exact SymPy identities.
"""
from functools import lru_cache

import sympy as sp

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

u, r, z, phi = coords = sp.symbols("u r z phi", real=True)
f, j, G = [sp.Function(s)(u, r) for s in ("f", "j", "G")]
A = 1 - z**2
eta = sp.Matrix([[-1,-1,0,0], [-1,0,0,0], [0,0,r*r/A,0], [0,0,0,r*r*A]])
inv = eta.inv()
indices = range(4)


def zero(expr):
    assert sp.cancel(expr) == 0


def connection(metric, inverse):
    """Christoffel expression; also used by linearity in the two arguments."""
    @lru_cache(None)
    def gamma(i, a, b):
        if a > b:
            return gamma(i, b, a)
        s = sum(inverse[i,k] * (
            metric[b,k].diff(coords[a]) + metric[a,k].diff(coords[b])
            - metric[a,b].diff(coords[k])) for k in indices if inverse[i,k] != 0)
        return sp.cancel(s/2)
    return gamma


C = connection(eta, inv)


def check(ell):
    L = ell*(ell+1)
    mu = L-2
    Y = sp.legendre(ell,z)
    Yz = Y.diff(z)
    Yzz = Y.diff(z,2)/2
    # Round trace-free Hessian has entries (Yzz, -A**2 Yzz).
    zero(Y.diff(z,2) - z*Yz/A + L*Y/(2*A) - Yzz)
    h = sp.zeros(4)
    h[0,0], h[0,2], h[2,0] = f*Y, j*Yz, j*Yz
    h[2,2], h[3,3] = r*r*G*Yzz, -r*r*G*A**2*Yzz
    zero((inv*h).trace())

    c1, c2 = connection(h,inv), connection(eta,-inv*h*inv)

    @lru_cache(None)
    def dC(i,a,b):
        return sp.cancel(c1(i,a,b)+c2(i,a,b))

    for a in indices:
        zero(sum(dC(i,a,i) for i in indices))

    @lru_cache(None)
    def dR(a,b):
        # Terms with the contracted dC vanish by trace-freeness.
        first = sum(dC(i,a,b).diff(coords[i]) for i in indices)
        product = sum(C(i,i,k)*dC(k,a,b) - C(i,b,k)*dC(k,a,i)
                      - dC(i,b,k)*C(k,a,i) for i in indices for k in indices)
        return sp.cancel(first + product)

    scalar = sp.cancel(dR(1,1)-2*dR(0,1)+(A*dR(2,2)+dR(3,3)/A)/r**2)

    def E(a,b):
        return sp.cancel(dR(a,b)-eta[a,b]*scalar/2)

    # Martel-Poisson harmonic conventions applied to 8*pi*T = DG_eta[h].
    # Orbit trace; contravariant r-vector; sphere trace and STF coefficients.
    Q = sp.cancel((E(1,1)-2*E(0,1))/Y)
    Qr = sp.cancel(2*(E(1,2)-E(0,2))/Yz)
    Qflat = sp.cancel((A*E(2,2)+E(3,3)/A)/(r**2*Y))
    Qsharp = sp.cancel((E(2,2)-E(3,3)/A**2)/Yzz)
    for expr in (Q,Qr,Qflat,Qsharp):
        assert not expr.has(z,phi)
    # A separate check of the absence of retarded derivatives in Q.
    assert all(u not in d.variables for d in Q.atoms(sp.Derivative))
    Z = r*G + 4*r*f/(L*mu) + 4*j/mu
    lhs = 2*Z.diff(u,r)-Z.diff(r,2)+L*Z/r**2
    rhs = -4*Qr/mu + Qsharp/r - sp.Rational(2,L*mu)*(
        -2*r**2*(Q.diff(r)-Q.diff(u)) + 2*r*Qflat + r*(mu-2)*Q)
    zero(lhs-rhs)
    print("ell=%d: all-angle linearized Einstein projections and sourced master identity checked." % ell)


if __name__ == "__main__":
    for degree in (2,4):
        check(degree)
