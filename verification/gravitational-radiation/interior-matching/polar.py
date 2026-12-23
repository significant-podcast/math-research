#!/usr/bin/env python3
"""Polar quadrupole at a finite tube, exact arithmetic, Python standard library.

Run with  python3 polar.py

The input is the outgoing Zerilli equation for A = x^2 (2q)^(-2q) X/3,
where x = zr, w = M/r, q = xw, t = log x and f = 1 - 2w.  Put
    D = x d/dx - w d/dw,      P = 2w/f,
    U = (24+24w+36w^2+18w^3)/(2+3w)^2,   Q = 6 - 2P - U/f.
Then [D(D-5) + PD + Q] A = x^2 f^(-2) A.

We first solve for *unfactored* polynomials p[m,n](t) multiplying x^m w^n.
D acts as d + d/dt with d=m-n. Consequently the diagonal is
    d(d-5) p + (2d-5) p' + p''.
At d=0 or d=5 only the constant of integration is free. We normalize away
the analytic scalar C(q) by setting p[m,m](0)=0 for m>0 except for the
known static tidal contribution gamma G[5] at m=5. The d=5 constants
are the flat outgoing coefficient gamma at (5,0), and an arbitrary finite
coefficient at (6,1). Neither changes the logarithmic conclusions.

The checks below recover s2, s4, s6 and B and test, through x^6,
    A/C(q) = exp[(s2 q^2 + s4 q^4 + s6 q^6)t]
             * [F(x,w) + B x^6 w t G(w)],
with F log-free and G the growing static solution specified below. This
identity is a finite coefficient check, not a proof of series convergence.
All calculations use exact fractions. Truncating at w^N does not affect
lower columns because the coefficient equations are triangular in w.

For the trace map J(H)=(H,dH/dr_*), let V=J(r^(-2)F(0,w)), T=J(r^3 G).
Then x^6 w = M z^6 r^5. The derivative of t contributes only an analytic
term here. A regular analytic matching row l therefore contributes
    -[s6 M^6 + B M (l(0) T)/(l(0) V)] z^6 log(zR)
to the log of the transfer, assuming nonzero static gain and denominator.
Under G -> G + a w^5 F(0,w), T -> T + a M^5 V and s6 -> s6 - a B.
The sum is independent of this freedom in the tidal convention.
"""

from fractions import Fraction as Fr
from math import factorial


N = 14                       # Highest power of w, must be at least 6.
M_MAX = 6                    # Highest power of x.
DEG = 6                      # Capacity for log polynomials, checked below.
ZERO = (Fr(0),) * (DEG + 1)


def quotient(num, den):
    """Taylor coefficients of a rational function with den[0] nonzero."""
    y = []
    for n in range(N + 1):
        rhs = Fr(num[n]) if n < len(num) else Fr(0)
        for k in range(1, min(n + 1, len(den))):
            rhs -= den[k] * y[n - k]
        y.append(rhs / den[0])
    return y


P = quotient([0, 2], [1, -2])
# Denominator of U/f = (2+3w)^2 (1-2w).
U_OVER_F = quotient([24, 24, 36, 18], [4, 4, -15, -18])
Q = [6 * (n == 0) - 2 * P[n] - U_OVER_F[n] for n in range(N + 1)]
F_INV2 = quotient([1], [1, -4, 4])
assert P[0] == Q[0] == 0

# The solution G is normalized by G(0)=1 and regular at the horizon.
G = quotient([2, 6, 0, -12], [2, 3])
# Flat outgoing A = exp(-x) (1 + x + x^2/3).
GAMMA = -Fr(1, factorial(5)) + Fr(1, factorial(4)) - Fr(1, 3 * factorial(3))


def diagonal_solve(d, rhs, constant):
    """Solve (d + d_t)(d - 5 + d_t)p = rhs, highest log degree first."""
    p = [Fr(0)] * (DEG + 3)
    if d in (0, 5):
        assert rhs[DEG] == 0, "raise DEG to store the resonant integral"
        p[0] = constant
        for k in range(DEG - 1, -1, -1):
            p[k + 1] = (rhs[k] - (k + 1) * (k + 2) * p[k + 2]) / (
                (2 * d - 5) * (k + 1)
            )
    else:
        for k in range(DEG, -1, -1):
            p[k] = (
                rhs[k]
                - (2 * d - 5) * (k + 1) * p[k + 1]
                - (k + 1) * (k + 2) * p[k + 2]
            ) / (d * (d - 5))
    return tuple(p[:DEG + 1])


def solve(analytic, beta):
    """Compute the regular double series for specified free constants."""
    coeff = {}
    for m in range(M_MAX + 1):
        for n in range(N + 1):
            d = m - n
            rhs = list(ZERO)
            if m >= 2:
                for j in range(n + 1):
                    prev = coeff[m - 2, n - j]
                    for k in range(DEG + 1):
                        rhs[k] += F_INV2[j] * prev[k]
            for j in range(1, n + 1):
                prev = coeff[m, n - j] + (Fr(0),)
                for k in range(DEG + 1):
                    rhs[k] -= ((d + j) * P[j] + Q[j]) * prev[k]
                    rhs[k] -= P[j] * (k + 1) * prev[k + 1]
            constant = Fr(0)
            if d == 0:
                constant = analytic[m]
                # Each d=5 constant brings the full regular static solution.
                if m >= 5:
                    constant += G[5] * (GAMMA if m == 5 else beta)
            if d == 5:
                constant = GAMMA if m == 5 else beta
            coeff[m, n] = diagonal_solve(d, rhs, constant)
    return coeff


def check():
    unit = [Fr(1)] + [Fr(0)] * M_MAX
    a = solve(unit, Fr(0))
    assert GAMMA == -Fr(1, 45)
    assert all(a[5, n][0] == GAMMA * G[n] for n in range(N + 1))
    assert all(a[m, n] == ZERO for m in (1, 3) for n in range(N + 1))

    # No lower analytic diagonal coefficient survives the chosen gauge.
    s2 = a[2, 2][1]
    s4 = a[4, 4][1]
    b = a[6, 1][1]
    s6 = a[6, 6][1] - b * G[5]
    assert s2 == -Fr(214, 105)
    assert s4 == Fr(3390466, 1157625)
    assert b == Fr(4, 45)
    assert s6 == -Fr(1512394771238, 140390971875)

    # The coefficients of exp[(s2 q^2+s4 q^4+s6 q^6)t] through q^6.
    exponential = {
        0: (Fr(1),),
        2: (Fr(0), s2),
        4: (Fr(0), s4, s2**2 / 2),
        6: (Fr(0), s6, s2 * s4, s2**3 / 6),
    }
    for (m, n), p in a.items():
        reconstructed = list(ZERO)
        for j, terms in exponential.items():
            if j <= min(m, n):
                for k, value in enumerate(terms):
                    reconstructed[k] += value * a[m - j, n - j][0]
        if m == 6 and n >= 1:
            reconstructed[1] += b * G[n - 1]
        assert p == tuple(reconstructed), (m, n, p, reconstructed)

    # Check each independent integration constant. Analytic normalization
    # q^j A affects the second resonance (6,1) only for j=1.
    for j in range(1, M_MAX + 1):
        c = unit.copy()
        c[j] = Fr(1)
        alt = solve(c, GAMMA if j == 1 else Fr(0))
        for (m, n), p in a.items():
            shift = a.get((m - j, n - j), ZERO)
            assert alt[m, n] == tuple(u + v for u, v in zip(p, shift))
    alt = solve(unit, Fr(1))
    for (m, n), p in a.items():
        difference = list(ZERO)
        if m == 6 and n >= 1:
            difference[0] = G[n - 1]
        assert alt[m, n] == tuple(u + v for u, v in zip(p, difference))

    print("gamma =", GAMMA)
    for j in range(4):
        row = [str(a[2*j, n][0]) for n in range(7)]
        print("F%d[0:7] =" % j, ", ".join(row))
    print("s2 =", s2, " s4 =", s4, " B =", b, " s6 =", s6)
    print("resonance residuals (before each new coefficient)")
    for m, n, v, slope in [(2, 2, s2, -5), (4, 4, s4, -5),
                            (6, 1, b, 5), (6, 6, s6, -5)]:
        print("(%d,%d)" % (m, n), -slope * v)
    print("checked all powers 0 <= m <= 6, 0 <= n <=", N)
    print("checked all free constants through m=6")


if __name__ == "__main__":
    check()
