"""Exact checks for the flat auxiliary exterior cone calculation, ell=2,4.

Use a=1 by scaling lengths and retarded times by the tube radius.  The flat
operator is an algebraic device. These checks do not evolve the physical body
or prove uniform bounds on the metric of the Einstein-elastic problem.
"""
from math import factorial

import sympy as sp

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

z, y, t, h = sp.symbols("z y t h", positive=True)
m, c = sp.symbols("m c", real=True)
Q = sp.Rational


def zero(expr):
    """Check an identity over the rational function field."""
    assert sp.cancel(expr) == 0, expr


def hurwitz(d):
    """All roots of the real polynomial d are in the open left half-plane."""
    coeff = sp.Poly(d, z).all_coeffs()
    n = len(coeff) - 1
    assert coeff[0] == 1
    H = sp.Matrix(n, n, lambda i, j: coeff[2*j+1-i] if 0 <= 2*j+1-i <= n else 0)
    minors = [H[:j, :j].det() for j in range(1, n+1)]
    assert all(v > 0 for v in minors)
    return minors


def check_mode(ell):
    L = ell*(ell+1)
    mu = L-2
    # Bondi shear coefficient c, g_uu perturbation 2m/r, j_u = -mu*c/4.
    # The outgoing radial vector has components (-1,1) in flat (u,r).
    j_parallel = mu*c/4
    Zfar = Q(2, L*mu)*(mu*L*c/2 + 4*m - 2*L*j_parallel)
    zero(Zfar - Q(8, L*mu)*m)
    assert Q(L*mu, 8) == {2: 3, 4: 45}[ell]

    coef = [Q(factorial(ell+j), factorial(ell-j)*factorial(j)*2**j)
            for j in range(ell+1)]
    d = sum(coef[j]*z**(ell-j) for j in range(ell+1))
    minors = hurwitz(d)
    # Outgoing solution X=exp(-zy)*p(z,y); its Wronskian with X(-z) is 2z.
    p = sum(coef[j]/(z*y)**j for j in range(ell+1))
    zero(sp.diff(p,y,2)-2*z*sp.diff(p,y)-L*p/y**2)
    pm = p.subs(z,-z)
    zero(p*(z*pm+sp.diff(pm,y)) - pm*(-z*p+sp.diff(p,y))-2*z)
    zero(p.subs(y,1)*z**ell-d)
    assert d.subs(z,0) == coef[-1] > 0
    # Tube multiplier z**ell/d has a zero of order ell and unit direct term.
    assert sp.degree(z**ell-d,z) < ell

    # K_z = (A - exp(-T*z)*B) / (2*y**ell*z**(ell+1)*d).
    # A short Taylor calculation checks all vanishing moments and the first
    # nonvanishing one.  The volume kernel is causal, and all moments exist.
    T = 2*(y-1)
    A = d.subs(z,-z*y)*d
    B = d.subs(z,-z)*d.subs(z,z*y)
    expjet = sum((-T*z)**j/factorial(j) for j in range(2*ell+2))
    num = sp.Poly(A-expjet*B,z)
    assert all(num.nth(j) == 0 for j in range(2*ell+1))
    zero(num.nth(2*ell+1)-Q(2,2*ell+1)*(y**(2*ell+1)-1))
    static = (y**(ell+1)-y**(-ell))/((2*ell+1)*coef[-1])
    zero(num.nth(2*ell+1)/(2*y**ell*d.subs(z,0))-static)

    # Transform the truncated half-Legendre polynomial by repeated integration
    # by parts.  The residual delayed transfer is strictly proper and stable.
    leg = sp.legendre(ell,1-t/y)/2
    ends = sum(sp.diff(leg,t,j)*z**(ell-j) for j in range(ell+1))
    zero(2*y**ell*ends.subs(t,0)*d-A)
    tailnum = sp.cancel((2*y**ell*ends.subs(t,T)*d-B)/z**(ell+1))
    tailpoly = sp.Poly(tailnum,z,y,domain=sp.QQ)
    assert tailpoly.degree(z) < ell and tailpoly.degree(y) <= ell
    # After division by 2*y**ell the coefficients stay bounded for y>=1.
    # All poles are roots of the same d, independent of y.

    # Taylor/Young scale bounds with h>=1. Enlarging the lower endpoint
    # from integration over [1,h] to [0,h] gives convenient majorants.
    l1_near, l1_far = y**(ell+1)/h**ell, y
    l2_near, l2_far = l1_near/sp.sqrt(h), sp.sqrt(y)

    def split(left, right, power):
        return (sp.integrate(left/y**power, (y,0,h))
                + sp.integrate(right/y**power, (y,h,sp.oo)))

    zero(split(l1_near,l1_far,3) - (1+Q(1,ell-1))/h)
    # For d_u S1 with |S1| <= C/y**2, always transfer the derivative to
    # the kernel. On y>h the derivative of the cone impulse has uniformly
    # bounded total variation (two jumps, Legendre slope and stable tail).
    zero(split(l1_near/h,sp.Integer(1),2) - (1+Q(1,ell))/h)
    zero(split(l2_near,l2_far,2) - (2+Q(1,ell))/sp.sqrt(h))

    # Concrete large-time check at y=2. A causal unit step makes the outgoing
    # field the primitive of K_2. For t>2 only the stable delayed tail remains,
    # because the constant mode cancels. Test this primitive against the
    # slowly varying weight e^(-z t) at z=1/h via its exact transform.
    # h**(ell-1) times the Laplace integral tends to the static coefficient.
    exact = (A-sp.exp(-T*z)*B)/(2*y**ell*z**(ell+1)*d)
    val = static.subs(y,2)
    zero(sp.limit(exact.subs(y,2)/z**ell,z,0,dir="+")-val)
    if ell == 2:
        # The unit step convolved with K_2 at y=2 is a cubic up to t=2,
        # then a freely decaying oscillation. Check each piece in Laplace
        # space and the exact moving box average on [0,h], h>2.
        cubic = t**3/16-3*t**2/8+t/2
        zero(sp.diff(cubic,t)-leg.subs(y,2))
        polyjet = sum(sp.diff(cubic,t,j)*z**(3-j) for j in range(4))
        early = (polyjet.subs(t,0)-sp.exp(-2*z)*polyjet.subs(t,2))/z**4
        late = -3/(4*(z**2+3*z+3))
        zero(exact.subs(y,2)/z-early-sp.exp(-2*z)*late)
        beta = sp.sqrt(3)/2
        ring = -beta*sp.exp(-3*t/2)*sp.sin(beta*t)
        zero(-beta**2/((z+Q(3,2))**2+beta**2)-late)
        # box_integral(t) is the total integral to time h=2+t.
        box_integral = sp.exp(-3*t/2)*(sp.cos(beta*t)+sp.sqrt(3)*sp.sin(beta*t))/4
        zero(box_integral.subs(t,0)-sp.integrate(cubic,(t,0,2)))
        zero(sp.diff(box_integral,t)-ring)
        # The average is box_integral(h-2)/h and decays exponentially.
    print("ell=%d: angular factor %d, Hurwitz minors %s, step coefficient %s"
          % (ell,L*mu//8,minors,val))


if __name__ == "__main__":
    for degree in (2,4):
        check_mode(degree)
    print("Cone kernels, vanishing moments and moving-average scale integrals checked.")
