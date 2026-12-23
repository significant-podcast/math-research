#!/usr/bin/env python3
"""Exact low-frequency checks for a static quadrupolar material boundary.

Usage: python axial.py  (requires SymPy).

x = r/(2M), q = Mz, f = 1 - 1/x, D = x d/dx, L = log(2qx).
The axial field is an auxiliary variable for the even quadrupole. Its ODE is

 ((D-3)(D+2) - x^-1 (D-3)(D+1)) y = 4 q^2 x^2 y/f.

The first calculation uses the Laurent expansion at fixed x directly. The
second checks the answer using the two characteristic exponents. The last
calculation checks the static map to a mass-type tidal deformability.
Only identities of rational numbers and polynomials are tested. Analytic
continuation and the existence of the interior row require separate proofs.
"""

import sympy as sp

L, x = sp.symbols("L x")
R = sp.Rational
zero = sp.Integer(0)


def require_equal(left, right, label):
    difference = sp.cancel(left - right)
    if difference != 0:
        raise AssertionError(f"{label}: residual {difference}")


def operator(value, p):
    """(p+d/dL-3)(p+d/dL+2) applied to a log polynomial."""
    return (p-3)*(p+2)*value + (2*p-1)*sp.diff(value, L) + sp.diff(value, L, 2)


def solve_log_polynomial(rhs, p, constant=zero):
    """Invert on polynomials, preserving the supplied free resonant constant."""
    rhs = sp.expand(rhs)
    if not rhs:
        return constant
    resonant = int(p == -2 or p == 3)
    result = constant
    for degree in range(sp.degree(rhs, L), -1, -1):
        order = degree + resonant
        diagonal = order*(2*p-1) if resonant else (p-3)*(p+2)
        remainder = sp.expand(rhs - operator(result, p))
        result += remainder.coeff(L, degree)*L**order/diagonal
    require_equal(operator(result, p), rhs, f"p={p} polynomial inversion")
    return sp.expand(result)


def physical_series(max_order=6):
    """Return c[n,p] multiplying q^n x^p for the outgoing solution.

    The upper power n-2 follows from analytic fixed-rho outgoing data.
    Computing down to p=n-8 suffices to recover p=-2 at n=6.
    Divide by the analytic coefficient of x^-2 L^0 to set it to one.
    The leading x^3 at n=5 comes from the flat outgoing solution. The
    free n>=6 x^3 coefficients do not affect the leading logs tested.
    """
    rho = sp.Symbol("rho")
    flat = sp.exp(-rho)*(rho**-2 + rho**-1 + R(1, 3))
    flat_h = 2**5*sp.series(flat, rho, 0, 4).removeO().expand().coeff(rho, 3)
    require_equal(flat_h, -R(32, 45), "flat outgoing regular coefficient")
    free = {(0, -2): sp.Integer(1), (5, 3): flat_h}
    for n in range(6, max_order+1):
        free[n, 3] = sp.Symbol(f"regular_{n}")
    coef = {}
    for n in range(max_order+1):
        for p in range(n-2, n-max_order-3, -1):
            higher = coef.get((n, p+1), zero)
            shifted = ((p-2)*(p+2)*higher + 2*p*sp.diff(higher, L)
                       + sp.diff(higher, L, 2))
            source = sum(coef.get((n-2, j), zero) for j in range(p-2, n-3))
            coef[n, p] = solve_log_polynomial(shifted + 4*source, p,
                                              free.get((n, p), zero))
    return coef


def direct_check():
    coef = physical_series()
    rate = {n: -coef[n, -2].coeff(L, 1) for n in (2, 4, 6)}
    shape = coef[6, 3].coeff(L, 1)
    require_equal(rate[2], R(214, 105), "quadratic log")
    require_equal(rate[4], -R(3390466, 1157625), "quartic log")
    require_equal(rate[6], R(1512394771238, 140390971875), "sixth log")
    require_equal(shape, R(128, 45), "regular-mode log")
    for (n, p), value in coef.items():
        # d_L y = -(a q^2+b q^4+c q^6)y + (128/45)q^6 x^3 through q^6.
        target = -sum(v*coef.get((n-j, p), zero) for j, v in rate.items())
        if (n, p) == (6, 3):
            target += shape
        require_equal(sp.diff(value, L), target, f"scale identity at {n},{p}")
    print("Direct Laurent expansion")
    for n in (2, 4, 6):
        print(f"  [q^{n} x^-2] y =", coef[n, -2])
    print("  [q^6 x^3 L] y =", shape)
    return rate, shape


def characteristic_check(rate, shape):
    """Solve the exponent problem independently of the log polynomials.

    Write y = x^(-2-sigma) sum_{n,k} u^n c[n,k] x^k, u=q^2. A regular
    x^3 contribution at u^n is determined by the resonance one order later.
    At n=3 the top free x^3 cannot affect k=0 and can be set to zero.
    """
    u = sp.Symbol("u")
    a, b, c = sp.symbols("a b c")
    h1, h2, unknown = sp.symbols("h1 h2 unknown")
    sigma = a*u + b*u**2 + c*u**3
    coef = {}
    solved = {}

    def poly(n, k):
        return sum(u**i*coef.get((i, k), zero) for i in range(n+1))

    def solve_one(eq, symbol):
        answer = sp.solve(eq, symbol)
        if len(answer) != 1:
            raise AssertionError(f"nonunique scalar equation {eq} for {symbol}")
        return answer[0]

    for n in range(4):
        # n=1 allows k=5. Resolving its amplitude at n=2 gives zero.
        upper = 0 if n == 0 else 5 + 2*(n-1)
        for k in range(upper, 2*n-7, -1):
            if k == 0:
                coef[n, k] = sp.Integer(int(n == 0))
            elif k == 5:
                coef[n, k] = {1: h1, 2: h2, 3: zero}[n]
            else:
                coef[n, k] = unknown
            p = k - 2 - sigma
            residual = ((p-3)*(p+2)*poly(n, k) - (p-2)*(p+2)*poly(n, k+1)
                        - 4*u*sum(poly(n-1, j) for j in range(k-2, upper+1)))
            eq = sp.expand(residual).coeff(u, n).subs(solved)
            if k == 5 and n > 1:
                var = h1 if n == 2 else h2
                solved[var] = solve_one(eq, var)
            elif k == 0 and n > 0:
                var = (a, b, c)[n-1]
                solved[var] = solve_one(eq, var)
            elif k in (0, 5):
                require_equal(eq, 0, "leading indicial root")
            else:
                coef[n, k] = solve_one(eq, unknown)

    require_equal(solved[a], rate[2], "exponent a")
    require_equal(solved[b], rate[4], "exponent b")
    require_equal(solved[c], R(153440219802466, 15021833990625), "exponent c")
    require_equal(solved[h1], 0, "early regular amplitude")
    require_equal(solved[h2], -R(224, 321), "decaying line regular amplitude")
    require_equal(-2*solved[a]*solved[h2], shape, "regular-mode cancellation")
    # For the growing eigenvector g=x^3+mix*d, the leading q^2 monodromy
    # maps x^3 to a*x^3 - 4*d/5, and d to -a*d, d ~ x^-2.
    mix = -R(2, 5)/solved[a]
    require_equal(solved[c] - shape*mix, rate[6], "sixth-order cancellation")
    print("Characteristic calculation")
    print("  sigma through q^6 =", sigma.subs(solved).subs(u, sp.Symbol("q")**2))
    print("  [q^4 x^3] in the decaying eigenmode =", solved[h2])
    print("  static decaying admixture in the growing eigenmode =", mix)


def static_tide_check(rate, shape):
    """Verify the potential, pure external tide and Love-number convention."""
    f = 1 - 1/x
    W = 4 + 3*f/(x*(4*x+3))
    w = 1/(2*x)
    v_rw = f*(6/x**2 - 3/x**3)
    v_zm = f/x**2*(24+24*w+36*w**2+18*w**3)/(2+3*w)**2
    require_equal(W**2 - f*sp.diff(W, x) - 16, v_rw, "RW factorization")
    require_equal(W**2 + f*sp.diff(W, x) - 16, v_zm, "ZM factorization")

    def darboux(value):
        return (f*sp.diff(value, x) + W*value)/4

    H = x*(x-1)
    K = x**2 - R(1, 2)
    tidal_zm = x/3*(K + 2*f/(4+3/x)*(H - x*sp.diff(K, x)))
    require_equal(darboux(x**3), 6*tidal_zm, "pure static external tide")
    require_equal(sp.limit(darboux(x**-2)*x**2, x, sp.oo), 1, "decaying normalization")

    # With g_tt perturbation -E r^2 + 3 Q/r^3, Q=-lambda E, the two ZM
    # leading terms are -E r^3/6 and 3 Q/r^2. Normalize by x=r/(2M).
    def zm_metric_factor(power):
        return (1 + (1-power)*R(1, 2))/3

    tidal_ratio = 3*zm_metric_factor(-3)/zm_metric_factor(2)/2**5
    require_equal(tidal_ratio, R(9, 16), "tidal decaying-to-growing ratio")
    Lambda = sp.Symbol("Lambda")
    measured = rate[6] + shape*tidal_ratio*Lambda
    require_equal(measured.coeff(Lambda), R(8, 5), "dimensionless tidal coefficient")
    print("Static matching in the mass-quadrupole convention")
    print("  [q^6 log q] log H_body =", measured)
    print("  [q^4 log q] log(H_body/H_canonical) =",
          rate[4] - R(15131534, 1157625))


def higher_log_check(rate):
    """Check the first double logarithm by direct evaluation at order eight.

    For a solution at fixed q, the x^-2 and x^3 coefficients at log x=0
    are analytic coordinates on the two-dimensional space. A conservative
    boundary row, divided by its first component, has second component
    -9 Lambda/16 + r2 q^2 + O(q^4). Higher coefficients cannot enter here.
    """
    coef = physical_series(max_order=8)
    Lambda, r2 = sp.symbols("Lambda r2")
    matched = {0: 1}
    log_inverse = {0: 0}
    for n in range(1, 9):
        matched[n] = (coef.get((n, -2), zero)
                      - R(9, 16)*Lambda*coef.get((n, 3), zero)
                      + r2*coef.get((n-2, 3), zero))
        # Differentiate -log(matched) with respect to q as a formal series.
        lower = sum(R(i, n)*log_inverse[i]*matched[n-i] for i in range(1, n))
        log_inverse[n] = sp.expand(-matched[n] - lower)
    seventh = log_inverse[7].coeff(L, 1)
    eighth = log_inverse[8].coeff(L, 2)
    require_equal(seventh, -R(128, 225) - R(4, 5)*rate[2]*Lambda, "seventh log")
    require_equal(eighth, -2*seventh, "eighth-order double log")
    sigma6 = R(153440219802466, 15021833990625)
    require_equal(eighth, rate[2]*(log_inverse[6].coeff(L, 1)-sigma6),
                  "Riccati double-log identity")
    print("Higher-order checks for an even boundary row")
    print("  [q^7 log q] log H_body =", seventh)
    print("  [q^8 log^2 q] log H_body =", eighth)


if __name__ == "__main__":
    rates, regular = direct_check()
    characteristic_check(rates, regular)
    static_tide_check(rates, regular)
    higher_log_check(rates)
    print("All rational identities passed.")
