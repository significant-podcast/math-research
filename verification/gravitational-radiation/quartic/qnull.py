"""Exact rational certificate for the largest K9 response subject to K8 = 0.

Dimensionless interval [1,2]. Run with Python 3 and SymPy. Each input pulse
has unit norm, either L2 or the L2 norm of its third derivative on H^3_0.
The only floating point numbers in the certificate are for display.
"""
from math import comb
from sympy import Matrix, Rational as Q, Integer, zeros, ilcm


def integral(n):
    """Integral of z^n over [2,3], for integer n other than -1."""
    assert n != -1
    return (Integer(3)**(n + 1) - Integer(2)**(n + 1)) / (n + 1)


def gram(r, news):
    """Gram matrix for the functionals induced by (1-x)^8 x^i, x=(s-1)/(s+1)."""
    if not news:
        moments = [2 * sum((-1)**k * comb(14, k) * Q(1, (n + k + 1) * 3**(n + k + 1))
                           for k in range(15)) for n in range(2*r + 1)]
        return Matrix(r+1, r+1, lambda i, j: moments[i+j])

    # For the derivative norm use primitives w_i with -w_i''' = (1-x)^8 x^i.
    # Project out z^0,z^1,z^2 because all three endpoint traces vanish.
    C = Matrix(r+1, r+1, lambda i, l:
               Q((-1)**l * comb(i, l) * 2**(l+8), (l+5)*(l+6)*(l+7)))
    X = Matrix(r+1, r+1, lambda i, j: integral(-10-i-j))
    Y = Matrix(r+1, 3, lambda i, j: integral(-5-i+j))
    Z = Matrix(3, 3, lambda i, j: integral(i+j))
    return C * (X - Y * Z.inv() * Y.T) * C.T


def coefficients(r):
    """Truncations i=0,...,r-1 in the common basis with indices 0,...,r."""
    D, G = zeros(r+1), zeros(r+1)
    for i in range(r):
        D[i, i] = Q(comb(i + 7, 7), 2**8)
        b = Q(comb(i + 8, 8), 2**9)
        G[i, i] += b
        G[i+1, i+1] += b
        G[i, i+1] = G[i+1, i] = -b
    return D, G


def tail(p, r, news):
    """Trace bound for the omitted positive terms. Poincare gives 3^(-6) for news."""
    first = Q(2 * comb(r+p-1, p-1), 2**p * (2*r+1) * 3**(2*r+1))
    ratio = Q(r+p, 9*(r+1))
    return first / (1 - ratio) / (729 if news else 1)


def positive_definite(M):
    """Sylvester criterion with fraction-free Bareiss elimination."""
    denom = ilcm(*[x.q for x in M])
    A = [[int(x * denom) for x in row] for row in M.tolist()]
    prev = 1
    n = len(A)
    for k in range(n):
        pivot = A[k][k]
        if pivot <= 0:
            return False
        for i in range(k+1, n):
            for j in range(i, n):
                A[i][j] = A[j][i] = (pivot*A[i][j] - A[i][k]*A[k][j]) // prev
        prev = pivot
    return True


def certify(news, t, dt, d, dd, b, db, r=24):
    """Prove enclosures for the optimum, optimizer, norm and ratio.

    If S is the Gram matrix of E then ||E H E*|| < c is equivalent
    to positive definiteness of cS +/- S H S on this finite span.
    All rational candidate bounds below can be verified independently
    of the approximation method used to locate them.
    """
    S = gram(r, news)
    assert positive_definite(S)
    D, G = coefficients(r)
    A = S * D * S
    B = S * G * S
    T = B - t*A
    eb = tail(9, r, news)
    err = eb + (abs(t)+dt) * tail(8, r, news)
    assert err < dd and eb < db

    # Positive and negative extremal magnitudes are both in (d-dd,d+dd)
    # up to possible equality at the lower endpoint. Monotonicity in t
    # then gives a lower bound for the infimum over all real multipliers.
    for sign in [-1, 1]:
        assert positive_definite((d+dd-err)*S - sign*T)
        assert not positive_definite((d-dd+err)*S - sign*T)
        # At t - sign*dt the corresponding extreme reaches at least d+dd.
        # The norm at t is strictly smaller, so this brackets the minimizer.
        assert not positive_definite((d+dd+err)*S - sign*T - dt*A)

    # B is positive, so only its upper extremum is needed.
    assert positive_definite((b+db-eb)*S - B)
    assert not positive_definite((b-db+eb)*S - B)

    print("News" if news else "L2")
    for label, lo, hi in [("tau", t-dt, t+dt), ("d", d-dd, d+dd),
                          ("norm B", b-db, b+db),
                          ("fraction", (d-dd)/(b+db), (d+dd)/(b-db))]:
        print(f"  {label} in [{lo}, {hi}] ~ [{float(lo):.14g}, {float(hi):.14g}]")


def pulse_certificate(r=56):
    """Check a concrete Legendre pulse pair using an independent Taylor bound."""
    from math import factorial

    def double_factorial(n):
        result = 1
        for i in range(n, 1, -2):
            result *= i
        return result

    def moment(i, k):
        """Integral of x^i P_k(x) dx/2 on [-1,1] by Rodrigues' formula."""
        if i < k or (i-k) % 2:
            return Q(0)
        return Q(factorial(i), double_factorial(i-k)*double_factorial(i+k+1))

    def moments(f):
        return [sum(f[k]*moment(i, k) for k in f) for i in range(r)]

    def dot(f, h):
        return sum(f[k]*h[k]*Q(1, 2*k+1) for k in f.keys() & h.keys())

    def bilinear(q, u, v):
        """Taylor expansion of (3+(x+y)/2)^(-q) in (x+y)/6."""
        scale = Q(factorial(q-1), factorial(q+5)*3**q)
        return scale * sum(
            Q((-1)**i * comb(q+i-1, i), 6**i)
            * sum(comb(i, j)*u[j]*v[i-j] for j in range(i+1))
            for i in range(r))

    def error(q):
        scale = Q(factorial(q-1), factorial(q+5)*3**q)
        return scale * Q(comb(q+r-1, r), 3**r) / (1-Q(q+r, 3*(r+1)))

    # Legendre coefficients of g''' and h0''' on x=2s-3.
    f = {3: -1, 4: Q(6, 25), 5: -Q(1, 17), 6: Q(1, 80)}
    j = {4: 1, 5: -Q(9, 26), 6: Q(1, 12)}
    ff, fj, jj = dot(f, f), dot(f, j), dot(j, j)
    assert 0 < ff < 1 and 0 < jj < 1 and fj > 0
    u, v = moments(f), moments(j)
    a00, a01, ea = bilinear(2, u, u), bilinear(2, u, v), error(2)
    b00, b01, eb = bilinear(3, u, u), bilinear(3, u, v), error(3)
    # Both derivative norms are < 1 on an interval of unit length, so
    # the uniform kernel bounds also apply to these bilinear forms.
    assert a00 > ea and a01 > ea and b00 > eb
    cl, ch = (a01-ea)/(a00+ea), (a01+ea)/(a00-ea)
    assert Q("0.155459234") < cl <= ch < Q("0.155459236")
    # h''' = j-c f. Bound the residual and its norm before normalization.
    vl, vh = b01-eb-ch*(b00+eb), b01+eb-cl*(b00-eb)
    hl, hh = jj-2*ch*fj+cl**2*ff, jj-2*cl*fj+ch**2*ff
    assert vl > 0 and hl > 0
    dl, dh = Q("1.55671594826618e-11"), Q("1.55671594846618e-11")
    assert Q("0.99991466")**2 < vl**2/(ff*hh*dh**2)
    assert vh**2/(ff*hl*dl**2) < Q("0.99991468")**2
    # For an error delta in c and m=M/a, the combined signal vanishes
    # at delta = m*alpha/(1+m*beta), where kappa is the GR ratio.
    kappa = Q(856, 105)
    assert Q("0.05722227") < kappa*vl/(a00+ea)
    assert kappa*vh/(a00-ea) < Q("0.05722228")
    assert Q("2.9104") < kappa*(b00-eb)/(a00+ea)
    assert kappa*(b00+eb)/(a00-ea) < Q("2.9105")
    print("Legendre pulse certificate")
    print(f"  c ~ [{float(cl):.14g}, {float(ch):.14g}]")
    print("  fraction of optimal news null in [0.99991466, 0.99991468]")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O because all certificates use assertions.")
    certify(False, Q("0.4392150426226555"), Q("1e-10"),
            Q("1.45677362924404e-5"), Q("1e-15"),
            Q("2.36401595143013e-4"), Q("1e-14"))
    certify(True, Q("0.3566894483211833"), Q("1e-10"),
            Q("1.55671594836618e-11"), Q("1e-21"),
            Q("7.01248748836375e-10"), Q("1e-20"))
    pulse_certificate()
