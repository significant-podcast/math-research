"""Finite checks for 'How much information survives a change of composition?'

Run with Python 3 and NumPy. No files, network access or random input needed.
Ranks involving complex floating point use a relative threshold. The signed
example and the small exhaustive test use exact integer elimination as well.
"""
from itertools import product
from math import gcd
import numpy as np


def exact_rank(rows):
    """Eliminate integer rows after scaling pivots, keeping entries integral."""
    pivots = {}
    for row in rows:
        x = list(map(int, row))
        for j in range(len(x)):
            if not x[j]:
                continue
            if j not in pivots:
                pivots[j] = x
                break
            y = pivots[j]
            a, b = x[j], y[j]
            x = [b * u - a * v for u, v in zip(x, y)]
            g = gcd(*x)
            if g > 1:
                x = [u // g for u in x]
    return len(pivots)


def ranks(f, integral=False):
    """All contexts of one period. Avoid the large matrix by summing its Gramian."""
    q = len(f)
    n = np.arange(q)
    add = f[(n[:, None] + n) % q]
    mul = f[(n[:, None] * n) % q]
    gram = np.zeros((q, q), complex)
    for a in range(q):
        block = add[:, (a * n) % q]
        gram += block.conj().T @ block
    vals = np.linalg.eigvalsh(gram)
    numeric = lambda t: int(np.sum(t > max(t) * 1e-9))
    A = numeric(np.linalg.svd(add, compute_uv=False))
    B = numeric(np.linalg.svd(mul, compute_uv=False))
    C = numeric(vals)
    if integral:
        assert (A, B) == (exact_rank(add), exact_rank(mul))
        assert C == exact_rank(add[b, (a * n) % q] for a in n for b in n)
    return (A, B, C), gram


def examples():
    n = np.arange(156)
    chi3 = np.array([0, 1, -1])[n % 3]
    chi4 = np.array([0, 1, 0, -1])[n % 4]
    f = chi3 * chi4 * np.cos(2 * np.pi * n / 13)
    abc, gram = ranks(f)
    assert abc == (8, 7, 156)
    assert np.allclose(gram / np.trace(gram), np.eye(156) / 156, atol=1e-12)
    print("Real product, mod 156. Ranks", abc, "and isotropic affine Gramian.")
    # The two spaces span 14 dimensions together, so 142 more are necessary.
    stacked = np.vstack((f[(n[:, None] + n) % 156], f[(n[:, None] * n) % 156]))
    joint = np.linalg.matrix_rank(stacked, tol=1e-8)
    assert (joint, abc[0] + abc[1] - joint, abc[2] - joint) == (14, 1, 142)
    print("Stacked rank", joint, "intersection", abc[0] + abc[1] - joint,
          "restoration cost", abc[2] - joint)
    n = np.arange(24)
    chi3 = np.array([0, 1, -1])[n % 3]
    square = np.where(n % 8 < 4, 1, -1)
    f = chi3 * square + 1 - chi3 ** 2
    assert set(f) == {-1, 1}
    abc, _ = ranks(f, integral=True)
    assert abc == (11, 9, 24)
    print("Sign sequence, mod 24. Ranks", abc)
    n = np.arange(72)
    f = (n % 6 == 1) * np.exp(2j * np.pi * n / 72)
    abc, gram = ranks(f)
    assert abc == (6, 4, 72)
    assert np.allclose(gram / np.trace(gram), np.eye(72) / 72, atol=1e-12)
    print("Complex sequence, mod 72. Ranks", abc, "and isotropic affine Gramian.")


def exhaustive():
    """Enumerate all signs through period eight and check the orbit formula."""
    total = 0
    for q in range(1, 9):
        for data in product([-1, 1], repeat=q):
            f = np.asarray(data)
            (A, B, C), _ = ranks(f, integral=True)
            support = np.flatnonzero(abs(np.fft.fft(f)) > 1e-8)
            orbit = {int(k * j % q) for k in support for j in range(q)}
            assert (len(support), len(orbit)) == (A, C)
            for k in support:
                assert {int(u * k % q) for u in range(q) if gcd(u, q) == 1} <= set(support)
            total += 1
    print(total, "periodic sign words checked by integer elimination.")


def switched():
    """Compare exact enumeration of alternating rows with Fourier dephasing."""
    N = 12
    n = np.arange(N)
    perm = n.copy()
    perm[1], perm[2] = 2, 1
    f = np.where(n % 3 == 0, 2.0, -1.0)
    f /= np.linalg.norm(f)
    p = 4 * np.sin(np.pi * n / N) ** 2 / N
    P = np.eye(N) - 2 * np.diag(p) + np.outer(p, p)
    x = np.zeros(N)
    x[[N // 3, 2 * N // 3]] = 0.5
    for t in range(4):
        G = np.zeros((N, N))
        for letters in product(range(N), repeat=t + 1):
            y = n
            for i, a in enumerate(letters):
                y = (y + a) % N if i % 2 == 0 else perm[(perm[y] + a) % N]
            G += np.outer(f[y], f[y])
        G /= N ** (t + 1)
        assert np.allclose(np.linalg.eigvalsh(G), np.sort(x), atol=1e-11)
        error2 = 1 - np.sort(x)[-2:].sum()
        loss = 1 - (1 - 6 / N) ** t
        assert loss - 4 / N - 1e-12 <= error2 <= loss + 1e-12
        print("Switches", t, "rank", np.sum(x > 1e-10), "rank-two squared error", round(error2, 9))
        x = P @ x


def gravity():
    """Check positive exponential quadrature and the exact block update."""
    R, A, m = 128.0, 24.0, 40
    nodes, weights = np.polynomial.legendre.leggauss(m)
    # Ordinary Gauss rules applied to lambda*exp(-t*lambda), for a numerical
    # comparison. The proof in the paper uses weight lambda on each panel.
    t = np.geomspace(1, R, 1001)
    bounds = [0.0, A/R]
    while bounds[-1] < A:
        bounds.append(min(2 * bounds[-1], A))
    approx = np.zeros_like(t)
    for a, b in zip(bounds, bounds[1:]):
        u = ((b - a) * nodes + a + b) / 2
        approx += np.exp(-np.outer(t, u)) @ (weights * u * (b - a) / 2)
    error = max(abs(1 - t*t*approx))
    assert error < 1e-8
    # The block update for any fixed positive rate is an affine semigroup.
    def compose(x, y):
        d, v = x
        e, w = y
        return d+e, np.exp(-u*e)*v + w
    b1 = (0.3, np.sin(u))
    b2 = (1.7, np.cos(u))
    b3 = (0.6, 1/(1+u))
    l = compose(compose(b1, b2), b3)
    r = compose(b1, compose(b2, b3))
    assert np.isclose(l[0], r[0]) and np.allclose(l[1], r[1])
    print("Power kernel, sampled max relative error", format(error, ".5g"))


def shared_history():
    """Diagonal restriction in normalized atom bases with product weights."""
    for length in range(1, 6):
        holds = np.array([sum(w) for w in product((0, 1), repeat=length)])
        numerators = 3**holds * 2**(length - holds)
        assert numerators.sum() == 5**length
        assert numerators @ numerators == 13**length
        prob = numerators / 5**length
        # Normalize both the product input and single-history output bases.
        n = len(prob)
        pull = np.zeros((n, n*n))
        ix = np.arange(n)
        pull[ix, ix*(n+1)] = 1
        J = np.sqrt(prob)[:, None] * pull / np.sqrt(np.kron(prob, prob))
        singular = np.linalg.svd(J, compute_uv=False)
        assert np.allclose(singular, 1 / np.sqrt(np.sort(prob)))
        assert np.isclose(singular[0], (5/2)**(length/2))
    print("Shared histories, lengths 1 to 5. Spectrum and collision probabilities verified.")


if __name__ == "__main__":
    examples()
    exhaustive()
    switched()
    gravity()
    shared_history()
