"""Exact checks for Permanent Bondi Displacement Memory from Quadrupolar Radiation to All Monopole Orders.

Run with Python 3 and SymPy. These checks do not solve a stellar boundary
problem. Constants from the earlier retarded and weak-mode notes are inputs.
"""
import sympy as s

Q = s.Rational
x, y, z = s.symbols("x y z", real=True)
v = s.Matrix([x, y, z])
north = s.Matrix([0, 0, 1])
r2 = v.dot(v)


def stf(label):
    a, b, c, d, e = s.symbols(label + "0:5", real=True)
    return s.Matrix([[a, b, c], [b, d, e], [c, e, -a-d]])


def tt(M):
    """Tangent trace removal at the north pole suffices by rotation."""
    top = M[:2, :2]
    return top - s.eye(2)*top.trace()/2


def mean(poly):
    """Exact unit-sphere average of a polynomial restricted to r=1."""
    value = 0
    for powers, coefficient in s.Poly(poly, x, y, z).terms():
        if all(p % 2 == 0 for p in powers):
            value += (coefficient*s.prod(s.factorial2(p-1) for p in powers)
                      / s.factorial2(1+sum(powers)))
    return s.simplify(value)


def laplacian(poly):
    return s.expand(sum(s.diff(poly, t, 2) for t in v))


def polar(A, B):
    u, w = A*north, B*north
    return tt(Q(3, 10)*(u[2]*B + w[2]*A) - Q(4, 15)*(u*w.T+w*u.T))


def verify_angular():
    A, B = stf("a"), stf("b")
    product = (A*B).trace()
    X = (A*v).dot(B*v) - r2*product/3
    Y = v.dot(A*v)*v.dot(B*v) - Q(4, 7)*r2*X - Q(2, 15)*r2**2*product
    assert laplacian(X) == laplacian(Y) == 0
    pole = {x: 0, y: 0, z: 1}
    flux = Q(8, 5)*product - Q(48, 7)*X + 2*Y
    assert s.expand(flux.subs(pole)-4*(tt(A)*tt(B)).trace()) == 0
    # The radial correction to the intrinsic Hessian is pure trace.
    hess = s.hessian(-Q(2, 7)*X+Y/180, [x, y, z]).subs(pole)
    assert (tt(hess) - polar(A, B)).applyfunc(s.expand) == s.zeros(2)
    print("General STF harmonic decomposition, energy and shear passed.")


def verify_readouts():
    A = s.diag(-1, -1, 2)/s.sqrt(6)
    B = s.diag(1, -1, 0)/s.sqrt(2)
    flux = 4*(A*B).trace()-8*(A*v).dot(B*v)+2*v.dot(A*v)*v.dot(B*v)
    h2 = 8*s.sqrt(3)*(x*x-y*y)/7
    h4 = s.sqrt(3)*(z*z-Q(1, 7))*(x*x-y*y)
    assert mean((flux-h2-h4)**2) == 0
    assert mean(h4*h4) == Q(16, 735)
    b4 = h4/mean(h4*h4)
    assert mean(b4*h2) == 0
    assert mean(2*b4*(h2/24+h4/360)) == Q(1, 180)
    assert 2*polar(A, B) == s.diag(1, -1)*s.sqrt(3)/5
    axial = s.diag(-1, -1, 2)/2
    potential = -s.legendre(2, z)/7+s.legendre(4, z)/350
    hplus = (1-z*z)*s.diff(potential, z, 2)/2
    energy = (axial*axial).trace()/5
    assert s.expand(hplus/energy+(1-z*z)*(3-z*z)/4) == 0
    # Eigenvalues of the plus form relative to the energy inner product.
    a, d, e, u, w = t = s.symbols("a d e u w", real=True)
    P = s.Matrix([[d-a/2, e, u], [e, -d-a/2, w], [u, w, a]])
    metric = s.hessian((P*P).trace(), t)
    form = s.hessian(polar(P, P)[0, 0], t)
    roots = (metric.inv()*form).eigenvals()
    assert set(roots) == {0, Q(2, 15), -Q(2, 15), s.sqrt(3)/10, -s.sqrt(3)/10}
    print("Axial and crossed readouts, degree-four test and optimal bound passed.")


def verify_kernels():
    # Given the reported coefficients of log H, reconstruct the jump.
    a = Q(214, 105)
    b = Q(15131534, 1157625)  # model input from the earlier canonical note
    c = s.pi**2/3 + Q(116761, 29400)
    L, lag, phase, c3, c4 = s.symbols("L lag phase c3 c4", real=True)
    # Add log H(+s) to log H(-s+i0), as a series in q=Ms.
    upper = [0, phase, a*L+c, c3, b*L+c4]
    lower = [0, -phase+2*s.I*s.pi, a*(L+s.I*s.pi)+c, -c3, b*(L+s.I*s.pi)+c4]
    values = [s.S.One]
    expected = [0, 2520, 20544, 3533424+739584*lag,
                Q(2382337184, 49)-2465280*s.pi**2+Q(52756992, 7)*lag]
    for n in range(1, 5):
        values.append(s.expand(sum(k*(upper[k]+lower[k])*values[n-k]
                                   for k in range(1, n+1))/n))
        jump = s.expand(s.im(values[n])/s.pi)
        assert s.degree(jump, L) <= 1
        # Integrate s^(6+n) exp(-sd), suppressing d^(-7-n).
        answer = s.factorial(6+n)*jump.subs(L, s.harmonic(6+n)+lag)/4
        assert s.simplify(answer-expected[n]) == 0
        print("K", n, "numerator =", s.expand(answer))


def verify_energy():
    # A damped line tests signs and the work normalization independently.
    eps, W, rho, w, x0 = s.symbols("eps W rho w x0", positive=True)
    p = s.Symbol("p")
    chi = W/(p*p+2*rho*p+x0**2)
    T = 2*s.sqrt(eps*W*rho)*p/(p*p+2*rho*p+x0**2)
    power = T.subs(p, s.I*w)*T.subs(p, -s.I*w)
    work = 2*eps*s.re((p*chi).subs(p, s.I*w))
    assert s.simplify(power-work) == 0
    at_zero = (p*chi).subs(rho, 0)
    for sign in (-1, 1):
        assert s.residue(at_zero, p, sign*s.I*x0) == W/2
    assert T.subs(rho, 0) == 0
    a, b = s.symbols("a b", real=True)
    assert s.simplify((a*b/40)**2 - (a*a/16)*(b*b/100)) == 0
    # The leading time profile integrates to the whole stored line weight.
    t = s.Symbol("t", nonnegative=True)
    assert s.integrate(2*rho*W*s.exp(-2*rho*t), (t, 0, s.oo)) == W
    print("Optical work, trapped residues, and leading linewidth cancellation passed.")


if __name__ == "__main__":
    verify_angular()
    verify_readouts()
    verify_kernels()
    verify_energy()
