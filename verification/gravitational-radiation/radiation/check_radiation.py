"""Exact finite checks for separated quadrupole pulses. Run with Python 3 + SymPy.

All coefficients use G=c=1. The kernel tests are algebraic examples, not
measurements or a substitute for the continuum proofs. No external data.
"""

from itertools import combinations_with_replacement
from math import prod

import sympy as sp


def derivatives():
    # Past quadrupole g(-u), future h(u). On disjoint supports, integration
    # by parts removes all boundary terms and any constant in the logarithm.
    s, t, b = sp.symbols("s t b", positive=True)
    k = sp.log((s + t) / (2 * b))
    # Five derivatives on the past pulse give two cancelling minus signs.
    news = 2 * sp.diff(k + sp.Rational(11, 12), s, 5)
    flux = -sp.diff(news, t, 3) / 8  # future h''' and polarized Bondi factor
    memory = sp.Rational(8, 7) * sp.diff(k - sp.Rational(1613, 270), s, 4, t, 4)
    assert sp.simplify(news * (s + t)**5) == 48
    assert sp.simplify(flux * (s + t)**8) == 1260
    assert sp.simplify(memory * (s + t)**8) == -5760
    assert sp.simplify(memory + sp.Rational(4, 7) * 8 * flux) == 0
    assert sp.diff((s + t)**-2, s, 3, t, 3) == sp.factorial(7) / (s + t)**8
    print("Coefficients per M: late news 48, polarized flux 1260, mixed memory -5760.")


def angular_map():
    # On the unit sphere, P = I - n n^T. Homogenizing to degree four
    # identifies even scalar modes l=0,2,4 with ternary quartics.
    xyz = sp.symbols("x y z")
    n = sp.Matrix(xyz)
    r2 = n.dot(n)
    P = r2 * sp.eye(3) - n * n.T
    basis = [sp.diag(1, -1, 0), sp.diag(1, 1, -2)]
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        A = sp.zeros(3)
        A[i, j] = A[j, i] = 1
        basis.append(A)

    def sphere_average(powers):
        if any(a % 2 for a in powers):
            return sp.S.Zero
        return prod(sp.factorial2(a - 1) for a in powers) / sp.factorial2(sum(powers) + 1)

    monomials = [(i, j, 4 - i - j) for i in range(5) for j in range(5 - i)]
    columns = []
    for A, B in combinations_with_replacement(basis, 2):
        # P_A = 2 times the TT projection. Use self-adjointness on the unit sphere.
        tt = 4 * sp.trace(A * P * B * P) - 2 * sp.trace(P * A) * sp.trace(P * B)
        poly = sp.Poly(tt, *xyz)
        compact = 4 * (sp.trace(A * B) * r2**2 - 2 * (A * n).dot(B * n) * r2
                       + n.dot(A * n) * n.dot(B * n) / 2)
        assert poly == sp.Poly(compact, *xyz)
        average = sum(c * sphere_average(p) for p, c in poly.terms())
        assert average == sp.Rational(8, 5) * sp.trace(A * B)
        columns.append([poly.coeff_monomial(p) for p in monomials])
    M = sp.Matrix(columns).T
    assert M.shape == (15, 15) and M.det() != 0
    print("TT quartic map: rank 15. All 15 sphere averages equal (8/5) A:B.")


def kernel_samples():
    # Positive rational nodes and weights. Each sample matrix is exact.
    # The polynomial features are discrete tests, not distributional pulses.
    nodes = [sp.Rational(j, 3) for j in range(3, 9)]
    for p in (4, 5, 8):
        K = sp.Matrix([[(s + t)**(-p) for s in nodes] for t in nodes])
        assert all(K[:j, :j].det() > 0 for j in range(1, len(nodes) + 1))
        V = sp.Matrix([[s**j for j in range(4)] for s in nodes]) / 3
        G = V.T * K * V
        assert all(G[:j, :j].det() > 0 for j in range(1, 5))
    print("Kernels p=4,5,8: all leading minors positive at size 6 and after compression to 4.")


if __name__ == "__main__":
    derivatives()
    angular_map()
    kernel_samples()
