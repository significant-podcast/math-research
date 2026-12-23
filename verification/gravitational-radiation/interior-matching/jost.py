#!/usr/bin/env python3
"""Independent numerical check of the first tidal logarithm.

Run python3 jost.py. Uses only the standard library and no series for the
low-frequency Zerilli wave. We solve the original equation inwards at
positive z with high-precision Taylor steps, then difference its measured
surface logarithmic derivative on a geometric grid. The checks are
convergence diagnostics, not rigorous error bounds.

Use x=zR, w=M/R and L=R X_r(R)/X(R) with r the areal radius. Write the
static decaying and growing solutions as V=r^-2 F(M/r), T=r^3 G(M/r).
With the normalizations F(0)=G(0)=1, the conserved Wronskian is
    V*T_{r_*} - T*V_{r_*} = 5.
A tidal admixture B M z^6 log(x) T to V therefore predicts
    [x^6 log x] L = 5 B w / [(1-2w) F(w)^2].
A common scalar multiplying X, including its long-range phase, cancels.
We compute F independently by reduction of order and numerical quadrature.

At each Taylor center s0 along s=zr, let y=s/s0-1, u=Mz/s0, p=1+y.
Prime denotes d/dy. The original Zerilli equation is a X''+b X'-c X=0,
where
    a = p^2 (p-2u)^2 (2p+3u)^2,
    b = 2u p (p-2u) (2p+3u)^2,
    c = s0^2 p^4 (2p+3u)^2
        + (p-2u)(24p^3+24u p^2+36u^2 p+18u^3).
This polynomial form gives short recurrences even at high precision.
"""

from decimal import Decimal as D, localcontext
from math import comb


def polynomials(s, u):
    """Coefficients in y = p-1. Index j aligns X[n-j] in each row."""
    # Ordinary polynomials in p, including leading zeros.
    a = [0, 0, 36*u**4, 12*u**3, -23*u**2, -4*u, 4]
    b = [0, -36*u**4, -30*u**3, 8*u**2, 8*u]
    c = [-36*u**4, -54*u**3, -12*u**2, -24*u, 24+9*s*s*u*u,
         12*s*s*u, 4*s*s]

    def translate(coef, offset):
        return [D(0)]*offset + [
            sum(D(value)*comb(i, j) for i, value in enumerate(coef) if i >= j)
            for j in range(len(coef))
        ]

    aa, bb, cc = translate(a, 0), translate(b, 1), translate(c, 2)
    return [(aa[j] if j < len(aa) else D(0),
             bb[j] if j < len(bb) else D(0), -cc[j])
            for j in range(9)]


def propagate(s, u, slope, h, order):
    """X=1, X'=slope at y=0. Return (1+h)X'(h)/X(h)."""
    rows = polynomials(s, u)
    series = [D(1), slope]
    lead = rows[0][0]
    for n in range(2, order + 1):
        rhs = D(0)
        for j in range(1, min(9, n + 1)):
            k = n - j
            aa, bb, cc = rows[j]
            rhs -= (aa*(k*(k-1)) + bb*k + cc)*series[k]
        series.append(rhs / (lead*(n*(n-1))))
    value = series[-1]
    derivative = D(0)
    for p in reversed(series[:-1]):
        derivative = derivative*h + value
        value = value*h + p
    return (1+h)*derivative/value


def jost(x, w, outer, step, order):
    """Start X_{r_*}/X=-z at s=outer and integrate inwards to s=x."""
    q = x*w
    s = D(outer)
    slope = -s/(1-2*q/s)
    while s > x:
        target = max(s*(1-step), x)
        slope = propagate(s, q/s, slope, target/s-1, order)
        s = target
    return slope


def static_decay(w):
    """F = 5 G(w) integral_0^1 t^4 / (f(wt) G(wt)^2) dt, by Romberg."""
    def grow(v):
        return (2+6*v-12*v**3)/(2+3*v)

    def integrand(t):
        v = w*t
        return t**4/((1-2*v)*grow(v)**2)

    row = [(integrand(D(0))+integrand(D(1)))/2]
    for j in range(1, 16):
        n = 2**j
        fine = row[0]/2 + sum(integrand(D(i)/n) for i in range(1, n, 2))/n
        new = [fine]
        for level, previous in enumerate(row, 1):
            new.append(new[-1] + (new[-1]-previous)/(4**level-1))
        if abs(new[-1]-row[-1]) < D("1e-35"):
            return 5*grow(w)*new[-1]
        row = new
    raise ArithmeticError("static quadrature failed to converge")


def extract(samples, x, ratio, extra):
    """P(E)L(x) / P(E)[x^6 log x], E f(x)=f(ratio*x).

    Zeros 0,...,6 denote simple factors E-ratio^j, killing analytic terms.
    Extra repeated zeros remove higher-order nuisance log polynomials.
    """
    roots = list(range(7)) + list(extra)
    values = samples[:len(roots)+1]
    scale = x**6 * ratio**6 * ratio.ln()
    for j in roots:
        c = ratio**j
        values = [b-c*a for a, b in zip(values, values[1:])]
        if j != 6:
            scale *= ratio**6-c
    return values[0]/scale


def experiment(w, x, outer, step, order, digits):
    with localcontext() as ctx:
        ctx.prec = digits
        ratio = D("0.5")
        f0 = static_decay(w)
        multiplier = (1-2*w)*f0*f0/(5*w)
        extra = [7, 7, 8, 8, 8]
        samples = [jost(x*ratio**i, w, outer, step, order)
                   for i in range(9+len(extra))]
        print("w =", w, "  x_max =", x, "  outer =", outer,
              "  step =", step, "  order =", order, "  digits =", digits)
        print("F =", format(f0, ".24f"))
        for terms in ([], [7, 7], extra):
            for start in (0, 1):
                coefficient = extract(samples[start:], x*ratio**start, ratio, terms)
                result = coefficient*multiplier
                error = abs(result-D(4)/45)
                print(f"filter {7+len(terms):2d}, shift {start}, "
                      f"B = {result:.28f}, abs error = {error:.3e}")
        return result


if __name__ == "__main__":
    # Each run uses 14 samples. The last estimate applies the degree-12
    # filter to j=1,...,13, omitting the widest point j=0. Tightening
    # the mesh checks leakage of unremoved powers at finite frequency.
    cases = [
        # w, x_max, outer, step size, Taylor order, digits, tolerance
        ("0.10", "2e-3", 90, "0.25", 154, 76, "1e-11"),
        ("0.10", "2e-5", 100, "0.22", 190, 95, "1e-17"),
        ("0.20", "2e-7", 100, "0.22", 190, 95, "1e-22"),
    ]
    for w, x, outer, step, order, digits, tol in cases:
        value = experiment(D(w), D(x), outer, D(step), order, digits)
        with localcontext() as ctx:
            ctx.prec = digits
            if abs(value-D(4)/45) >= D(tol):
                raise ArithmeticError("tidal logarithm outside tolerance")
        print("passed absolute tolerance", tol)
