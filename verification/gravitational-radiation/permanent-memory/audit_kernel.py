"""Exact checks of the fourth logarithm. Python 3 with SymPy. No network calls."""
import sympy as sp

R = sp.Rational
q, L, t, w, z, c, b, k, h3, h4 = sp.symbols("q L t w z c b k h3 h4", real=True)
a = R(214, 105)
b_ext = -R(3390466, 1157625)
b_harm = R(15131534, 1157625)
c_ref = sp.pi**2 / 3 + R(116761, 29400)


def inverse(f, shift):
    """Solve the shifted derivative equation on polynomials, with zero resonance constant."""
    if not f:
        return sp.S.Zero
    if shift == 0:
        return sp.integrate(f, t)
    return sp.expand((f - inverse(sp.diff(f, t), shift)) / shift)


def scalar_coefficients():
    """Even quadrupole, areal radius x, w=q/x, t=log x, Y=x^2 Z."""
    F = 1-2*w

    def terms(f):
        u = sp.series(f, w, 0, 5).removeO().expand()
        return [u.coeff(w, j) for j in range(5)]

    P = terms(2*w/F)
    U = terms((24+24*w+36*w**2+18*w**3)/(F*(2+3*w)**2)-6)
    T = terms(1/F**2)
    y = {}
    for m in [0, 2, 4]:
        for n in range(5):
            if (m, n) == (0, 0):
                y[m, n] = sp.S.One
                continue
            rhs = sum(T[j]*y.get((m-2, n-j), 0) for j in range(n+1))
            for j in range(1, n+1):
                f = y[m, n-j]
                rhs += U[j]*f-P[j]*((m-n+j-2)*f+sp.diff(f,t))
            y[m, n] = inverse(inverse(sp.expand(rhs), m-n), m-n-5)
            if m == n:
                # Fix the additive flat homogeneous solution after both inversions.
                y[m, n] -= y[m, n].subs(t, 0)
    assert y[2, 2] == -a*t
    assert sp.expand(y[4, 4] - y[2, 2]**2/2) == -b_ext*t
    print("Zerilli scalar, diagonal coefficients:", y[2, 2], y[4, 4])
    print("Transfer scale logarithm through q^4:", a*t*q**2+b_ext*t*q**4)


def calculate_cut():
    """Multiply the two transfers on the upper bank. Real analytic odd coefficients cancel."""
    log_h = q*k+q**2*(a*L+c)+h3*q**3+q**4*(b*L+h4)
    pair_log = (log_h + log_h.subs({q:-q, k:k-2*sp.pi*sp.I, L:L+sp.pi*sp.I})).expand()
    P = [sp.S.One]
    K = [sp.S.Zero]
    for n in range(1, 5):
        P.append(sp.expand(sum(j*pair_log.coeff(q,j)*P[n-j] for j in range(1,n+1))/n))
        jump = sp.expand(sp.im(P[n])/sp.pi)
        assert sp.degree(jump, L) <= 1
        # L=EulerGamma + log(2 r0 s) in the cut integral. Here z=log(2 r0/d).
        K.append(sp.expand(sp.factorial(n+6)/4 * jump.subs(L,z+sp.harmonic(n+6))))
    assert K[1:3] == [2520,20544]
    A, B = K[3]/sp.factorial(9), 4*K[4]/sp.factorial(10)
    diagnostic = sp.expand(B - 2*a*A - a**2/5 + 4*a*sp.pi**2/3)
    assert diagnostic == b
    assert sp.expand(K[4].diff(c)-5*a*K[3].diff(c)) == 0
    assert sp.expand(K[4].diff(z)-5*a*K[3].diff(z)) == 0
    print("K1 through K4, powers d^(7+n) removed:", K[1:])
    print("I_lag =", sp.collect(sp.expand(B - 2*a*A), sp.pi))
    print("Combined coefficient after eliminating c and the common scale:", diagnostic)
    for label, beta, calibration, expected in [
        ("Harmonic", b_harm, c_ref, R(2382337184, 49)),
        ("Exterior b with c fixed", b_ext, c_ref, R(1671092384, 49))]:
        fourth = K[4].subs({c:calibration,b:beta}).expand()
        assert fourth == expected - 2465280*sp.pi**2 + R(52756992,7)*z
        print(label, "d^11 K4 =", fourth)
    assert (b_harm-b_ext)*sp.factorial(10)/4 == 14515200


def angular_law():
    """Algebra on the transverse plane in the Blanchet et al. conventions."""
    A, B = sp.symbols("A B")
    D = B-A
    rank4 = A/3 + 2*B/3 - 2*D/21
    assert sp.expand(-4*D/7 + rank4/15 - (3*A/5-8*B/15)) == 0
    print("Equivalent transverse, trace-free angular coefficients verified.")


if __name__ == "__main__":
    scalar_coefficients()
    calculate_cut()
    angular_law()
