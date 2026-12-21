#!/usr/bin/env python3
"""Exact finite tests for Paper II. Run with Python 3.11+ and no options.

Only the selection of floor(N/log N) involves rounding. The cutoffs used for
the four prime windows are hard-coded and checked separately with Decimal.
All combinatorial tests, cyclotomic trace coefficients, and Euler factors are
integer or rational calculations. These examples certify no asymptotic claim.
"""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from itertools import combinations, product
from math import lcm, prod


def check(condition, *details):
    if not condition:
        raise AssertionError(details)


def prime_factors(n):
    """List prime factors with multiplicity, using trial division."""
    factors = []
    p = 2
    while p * p <= n:
        while n % p == 0:
            factors.append(p)
            n //= p
        p += 1
    if n > 1:
        factors.append(n)
    return factors


def gram_matrix(a, b, gap):
    """Construct the masked U^t V directly from the Goldbach rows."""
    size = len(a)
    out = [[0] * size for _ in range(size)]
    for k in range(2 * size - 1):
        active = [i for i in range(size)
                  if 0 <= k - i < size and abs(k - 2 * i) >= gap]
        left = [i for i in active if a[i] and b[k - i]]
        right = [j for j in active if b[j] and a[k - j]]
        for i, j in product(left, right):
            if abs(i - j) >= gap:
                out[i][j] += 1
    return out


def inner_counts(a, b, gap):
    """Independently sum P_ij, checking all four opposite-class distances."""
    size = len(a)
    out = [[0] * size for _ in range(size)]
    occupied = [l for l in range(size) if a[l]]
    for i, j in product(range(size), repeat=2):
        if abs(i - j) < gap:
            continue
        for l in occupied:
            v = l + j - i
            if (0 <= v < size and b[v] and abs(l - j) >= gap
                    and abs(l + j - 2 * i) >= gap):
                check(min(abs(x - y) for x in (i, l) for y in (j, v)) >= gap,
                      "opposite labels", i, j, l, v, gap)
                out[i][j] += 1
    return out


def pinned(a, b, P, s):
    return sum(P[i][s] * P[s][j] * P[i][j]
               for i, ai in enumerate(a) if ai
               for j, bj in enumerate(b) if bj)


def audit_matrix(a, b, gap):
    """Check the grading, cubic traces, and coefficient with s removed."""
    indices = range(len(a))
    T = [s for s in indices if a[s] and b[s]]
    K = gram_matrix(a, b, gap)
    P = inner_counts(a, b, gap)
    S = [[K[i][j] + K[j][i] for j in indices] for i in indices]
    D = [[K[i][j] - K[j][i] for j in indices] for i in indices]
    J = [1 - 2 * bit for bit in b]
    for i, j in product(indices, repeat=2):
        check(K[i][j] == a[i] * b[j] * P[i][j], "entry", a, b, gap, i, j)
        check((J[i] + J[j]) * K[i][j] == -2 * b[i] * K[i][j], "grading")
        if not T:
            check(J[i] * S[i][j] * J[j] == -S[i][j], "anticommutation")
    frobenius_sq = sum(((J[i] + J[j]) * K[i][j])**2
                       for i, j in product(indices, repeat=2))
    check(frobenius_sq == 4 * sum(K[s][j]**2 for s in T for j in indices),
          "Frobenius identity", a, b, gap)

    cyclic = mixed = real_cube = root3 = imaginary = 0
    # At pi/6 the rotated Hermitian part, doubled, is
    # H = (sqrt(3) S + i D)/2. Multiply the three entries explicitly,
    # accumulating 8 tr(H^3) in the basis sqrt(3), i over the integers.
    neighbors = [[j for j in indices if S[i][j]] for i in indices]
    for i in indices:
        for s in neighbors[i]:
            for j in neighbors[s]:
                if not S[j][i]:
                    continue
                cyclic += K[i][s] * K[s][j] * K[j][i]
                mixed += K[i][s] * K[s][j] * K[i][j]
                x, y, z = S[i][s], S[s][j], S[j][i]
                u, v, w = D[i][s], D[s][j], D[j][i]
                real_cube += x * y * z
                root3 += 3*x*y*z - x*v*w - u*y*w - u*v*z
                imaginary += 3*(x*y*w + x*v*z + u*y*z) - u*v*w

    check(real_cube == 2*cyclic + 6*mixed, "real cubic")
    check((root3, imaginary) == (24*mixed, 0), "rotated cubic")
    values = [pinned(a, b, P, s) for s in T]
    check(mixed == sum(values), "pinning", a, b, gap)
    deleted = []
    for s, value in zip(T, values):
        aa, bb = list(a), list(b)
        aa[s] = bb[s] = 0
        without = pinned(aa, bb, inner_counts(aa, bb, gap), s)
        check(0 <= without <= value, "deletion", s)
        deleted.append(without)
    return len(T), cyclic, mixed, real_cube, sum(deleted)


def exhaustive_arrays():
    total = have_overlap = positive = deleted_positive = 0
    for n in range(1, 7):
        vectors = list(product((0, 1), repeat=n))
        for a, b, gap in product(vectors, vectors, (1, 2, 3)):
            r, _, _, trace, deleted = audit_matrix(a, b, gap)
            total += 1
            have_overlap += (r > 0)
            positive += (trace > 0)
            deleted_positive += (deleted > 0)
    print("Binary arrays of length 1 through 6, G in {1,2,3}")
    print(f"  {total} cases, {have_overlap} with r>0, {positive} with tr(S^3)>0")
    print(f"  {deleted_positive} with a positive sum of deleted coefficients")
    print("  Any positive trace requires overlap. The finite converse is not assumed.")


def window_tests():
    print("Prime windows (4N,6N), with zero extension")
    print("  N    G    r    tr(K^3)    tr(K^2 K^t)    tr(S^3)    sum_{s in T} F_s^o")
    for N, first_gap in ((36, 10), (72, 16), (144, 28), (240, 43)):
        with localcontext() as ctx:
            ctx.prec = 50
            check(int(Decimal(N) / Decimal(N).ln()) == first_gap, "cutoff", N)
        labels = range((2*N+2)//3, N+1)
        a, b = [], []
        for s in labels:
            for side, n in ((a, 6*s-1), (b, 6*s+1)):
                factors = prime_factors(n)
                active = 4*N < n < 6*N
                side.append(int(active and len(factors) == 1))
                rough = int(active and all(p**3 > 6*N for p in factors))
                liouville = (-1)**len(factors)
                check(2*side[-1] == rough*(1-liouville), "rough sign", N, n)
        for gap in (first_gap, (N+95)//96):
            result = audit_matrix(a, b, gap)
            print("  " + "    ".join(map(str, (N, gap, *result))))


def local_closed_form(p, s):
    if p in (2, 3):
        return Q(p, p-1)**8
    c = 1 - Q(1, (p-1)**2)
    d = Q(1, (p-1)*(p-2))
    if (6*s-1)*(6*s+1) % p == 0:
        return c**3 * (1 + 2*d + d**2)
    return c**3 * (1 + 3*d + 3*d**2)


def local_by_counting(p, s):
    """Count the admissible tuples without classifying coincidences."""
    residues = range(p)

    def valid(index, sign):
        return (6*index + sign) % p != 0

    pairs = [sum(valid(l, -1) and valid(l+h, 1) for l in residues)
             for h in residues]
    count = sum(pairs[(s-i) % p]*pairs[(j-s) % p]*pairs[(j-i) % p]
                for i, j in product(residues, repeat=2)
                if valid(i, -1) and valid(j, 1))
    if p <= 7:
        # Also enumerate the five-dimensional box literally.
        direct = 0
        for i, j, l, m, n in product(residues, repeat=5):
            forms = (6*i-1, 6*j+1, 6*l-1, 6*(l+s-i)+1,
                     6*m-1, 6*(m+j-s)+1, 6*n-1, 6*(n+j-i)+1)
            direct += all(v % p != 0 for v in forms)
        check(count == direct, "literal enumeration", p, s)
    return Q(count, p**5) * Q(p, p-1)**8


def local_tests():
    cases = 0
    for p in range(2, 48):
        if len(prime_factors(p)) != 1:
            continue
        for s in range(p):
            check(local_closed_form(p, s) == local_by_counting(p, s),
                  "Euler factor", p, s)
            cases += 1
    print(f"Euler factors: {cases} (p,s) cases, every prime p<=47 and s mod p")
    print("  Direct five-variable enumeration also checked for p=2,3,5,7.")


def tensor_tests():
    cases = 0
    for d in range(1, 7):
        for r in range(d+1):
            signs = [-1]*r + [1]*(d-r)
            for k in range(1, 7):
                negative = sum(prod(t) == -1 for t in product(signs, repeat=k))
                check(2*negative == d**k - (d-2*r)**k, "tensor", d, r, k)
                cases += 1
    print(f"Tensor signs: {cases} cases, 1<=d,k<=6 and 0<=r<=d")


def check_factorization(positive, negative, start, steps, moduli):
    """Expand t^start times the product of (1-t^step), with integer coefficients."""
    poly = Counter({start: 1})
    for step in steps:
        shifted = {a+step: c for a, c in poly.items()}
        poly.subtract(shifted)
    check(+poly == Counter(positive - negative), "positive coefficients")
    check(-poly == Counter(negative - positive), "negative coefficients")
    check(all(any(step % q == 0 for step in steps) for q in moduli),
          "vanishing at all required roots of unity", steps)


def sample_collision():
    """Enumerate the two N=157 fibres using exact residue counts."""
    N = 157
    window = range(4*N + 1, 6*N)
    moduli = range(1, 11)
    check(9**3 < 6*N <= 10**3, "denominator ceiling")
    factors = {n: prime_factors(n) for n in window}
    primes = {n for n, ps in factors.items() if len(ps) == 1}

    def pairs(mask):
        return sum(n+2 in mask for n in mask)

    def report(mask):
        # Each sorted tuple encodes the whole histogram with multiplicity.
        # Fourier inversion modulo q makes these reports equivalent to the
        # complex samples. The q=1 row also fixes the cardinality.
        return tuple(tuple(sorted(n % q for n in mask)) for q in moduli)

    check((len(primes), pairs(primes)) == (46, 7), "full prime window")
    # At p=2,3,5,7 the residue-zero entries of any prime subset are zero.
    # Hence every matching nonnegative odd-Omega mask has prime support.
    eligible = {n for n, ps in factors.items() if len(ps) % 2 == 1}
    check({n for n in eligible if all(n % p for p in (2, 3, 5, 7))} == primes,
          "prime support forced on odd-Omega class")
    check(lcm(*moduli) == 2520 > 2*N, "single-point separation")
    check(len({report((n,)) for n in window}) == len(window), "all singletons")
    # Every matching binary mask is now a prime subset of size 45, so
    # comparing all 46 deletions exhausts its possible competitors.
    deletions = {report(primes - {p}) for p in primes}
    check(len(deletions) == len(primes), "all one-prime deletions")
    print("N=157: 46 primes, 7 pairs. All 46 one-prime deletions are distinct")
    print("  and uniquely recovered among binary odd-Omega masks.")

    left, right = {787, 929}, {857, 859}
    check(left | right <= primes, "two-element masks are prime subsets")
    check_factorization(left, right, 787, (70, 72), moduli)
    target = report(left)
    # No primality or parity filter in this enumeration.
    matches = {pair for pair in combinations(window, 2) if report(pair) == target}
    check(matches == {(787, 929), (857, 859)}, "full two-element fibre", matches)
    check((pairs(left), pairs(right)) == (0, 1), "two-element pair counts")
    check(report(primes - left) == report(primes - right), "complement reports")
    check((pairs(primes - left), pairs(primes - right)) == (7, 6),
          "complementary pair counts")
    print("  Full two-element fibre over all integers in the window:")
    for match in sorted(matches):
        print(f"    {match}: r={pairs(match)}, complement r={pairs(primes-set(match))}")

    first = {691, 769, 857, 877, 919}
    second = {709, 751, 857, 859, 937}
    third = {709, 751, 787, 929, 937}
    check_factorization(first, second, 691, (18, 60, 168), moduli)
    for expected, side in enumerate((first, second)):
        check(pairs(side) == expected, "five-element pair counts")
        check({x for x in side if x % 6 == 5} == {857}, "common left")
    check(pairs(third) == 0, "third five-element pair count")
    target = report(first)
    # A point in a zero-count residue class cannot occur. This exact pruning
    # leaves only 18 primes. Check every five-subset of the remaining list.
    candidates = [p for p in sorted(primes)
                  if all(p % q in row for q, row in zip(moduli, target))]
    check(len(candidates) == 18, "candidate prime count")
    matches = {side for side in combinations(candidates, 5) if report(side) == target}
    check(matches == {tuple(sorted(side)) for side in (first, second, third)},
          "prime-only five-element fibre", matches)
    print("  Full five-element fibre among subsets of primes:")
    for match in sorted(matches):
        print(f"    {match}: r={pairs(match)}")
    print("  Both polynomial identities hold. Residue counts agree for q=1,...,10.")


def weights_and_sieve():
    """Check the multiplicative split and convolution with small exact cutoffs."""
    def mu(n):
        ps = prime_factors(n)
        return 0 if len(ps) != len(set(ps)) else (-1)**len(ps)
    total = 0
    for z in (3, 5, 7, 11):
        def rough(n):
            return int(all(p > z for p in prime_factors(n)))
        for n in range(1, 751):
            g = rough(n)*mu(n)
            a = rough(n)*mu(n)**2
            check(a-g == a*(1-(-1)**len(prime_factors(n))), "split")
            rhs = sum(mu(n//d) for d in range(1,n+1)
                      if n % d == 0 and all(p <= z for p in prime_factors(d)))
            check(rhs == g, "smooth convolution")
            total += 1
    print(f"Multiplicative split and smooth convolution: {total} cases.")


if __name__ == "__main__":
    exhaustive_arrays()
    window_tests()
    local_tests()
    tensor_tests()
    sample_collision()
    weights_and_sieve()
    print("All finite identities passed. No limiting estimates were tested.")
