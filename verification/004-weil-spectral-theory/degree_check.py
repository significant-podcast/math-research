"""Check the finite change of basis in the derivative formula with Arb balls.

The analytic proof covers arbitrary orders. This independent regression test
forms the matrix from cotangent eigenvalues and a Fourier basis, then compares
each entry to the closed form. Omit the common positive factor 2/gamma**3.
"""
from flint import acb, arb, ctx


def verify_degree(m, numerator, denominator):
    alpha = arb(numerator) / denominator
    angle = arb.pi() * alpha
    shift = angle.cos() / angle.sin()
    angles = [(arb.pi() * j + angle) / m for j in range(m)]
    points = [acb(0, 2 * t).exp() for t in angles]
    speeds = [t.cos() / t.sin() for t in angles]

    # Row k, column l uses conj(v**k) * v**l / m. Powers have
    # unit modulus in the exact formula, so the entry depends on l-k.
    for difference in range(1 - m, m):
        entry = sum(c * v**difference for v, c in zip(points, speeds)) / m
        expected = acb(shift, (difference > 0) - (difference < 0))
        if not (abs(entry - expected) < arb(2)**-130):
            raise ArithmeticError((m, numerator, denominator, difference, entry))


if __name__ == "__main__":
    ctx.prec = 224
    for n, d in ((1, 3), (1, 2), (2, 3)):
        for order in range(1, 33):
            verify_degree(order, n, d)
        print(f"alpha = {n}/{d}, orders 1 to 32: every entry error < 2^-130")

