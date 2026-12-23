"""Flat TT traction, Born contrast, and a rational certificate for three poles.

Run with python ttmatter.py, using the standard library, assertions enabled.

P=(zR)^2 and x=-P. All Taylor coefficients, polynomial bounds, frequency
brackets and residue checks use exact fractions or scaled integers. The
zero-count interval [0,9] is in x. The TT calculation is first order in M.
"""
from fractions import Fraction as F
from math import comb, lcm

k, s = F(1, 4), F(1, 8)
cl2 = k + F(4, 3)*s


def HJL(n):
    """Regular TT amplitudes centered at h_ij=A_ij, at the sphere t=1."""
    h = [F(1)]
    for i in range(1, n+1):
        h.append(h[-1]/(2*i*(2*i+5)))
    j = [(2*i+3)*a/6 for i, a in enumerate(h)]
    l = [((2*i+3)*b-a/2)/2 for i, (a, b) in enumerate(zip(h, j))]
    return h, j, l


def basis(n):
    """Columns L and (T-3L)/P, each returning displacement and traction."""
    h = HJL(n+1)[0]

    def col(j, trans):
        # Each component has radial power t^(2j+1), where t=r/R.
        d = 2*j+2
        if trans:
            q = h[j]/s**j
            u, v = 6*q, (d+1)*q
        else:
            q = h[j]/cl2**j
            u, v = d*q, q
        normal = (k-2*s/3)*((d+1)*u-6*v)+2*s*(d-1)*u
        tangential = s*(u+(d-2)*v)
        return u, v, normal, tangential

    assert all(x == 3*y for x, y in zip(col(0, True), col(0, False)))
    a = [col(j, False) for j in range(n+1)]
    b = [tuple(x-3*y for x, y in zip(col(j+1, True), col(j+1, False)))
         for j in range(n+1)]
    return list(zip(*a)), list(zip(*b))


def conv(a, b):
    assert len(a) == len(b)
    return [sum(a[i]*b[j-i] for i in range(j+1)) for j in range(len(a))]


def diff(a, b):
    return [x-y for x, y in zip(a, b)]


def cramer(n):
    """Traction determinant, two displacement numerators and TT surface numerator."""
    h, j, _ = HJL(n)
    A, B = basis(n)
    det = diff(conv(A[2], B[3]), conv(A[3], B[2]))
    left = diff(conv(B[2], j), conv(B[3], h))
    right = diff(conv(A[3], h), conv(A[2], j))

    def num(i):
        return [s*(a+b) for a, b in zip(conv(A[i], left), conv(B[i], right))]

    u, v = num(0), num(1)
    numerator = [a+6*b for a, b in zip(conv(h, u), conv(j, v))]
    return det, u, v, numerator


def series(n=8):
    h, j, l = HJL(n)
    det, un, vn, sn = cramer(n)

    def divide(num):
        sol = []
        for d, v in enumerate(num):
            sol.append((v-sum(sol[a]*det[d-a] for a in range(d)))/det[0])
        return sol

    u, v = divide(un), divide(vn)
    norm = [F(3, 2)*x+12*(y+z) for x, y, z in zip(conv(h, h), conv(j, j), conv(l, l))]
    bulk = [12*s*x/(2*i+3) for i, x in enumerate(norm)]
    surface = [24*s*a for a in divide(sn)]
    # Integrate the potential difference 1/t - 3/2 + t^2/2 exactly.
    grav = [F(0)]+[-4*a*(F(1, 2*i+2)-F(3, 2*(2*i+3))+F(1, 2*(2*i+5)))
                   for i, a in enumerate(norm[:-1])]
    total = [a+b+c for a, b, c in zip(bulk, surface, grav)]
    assert total[:2] == [0, 0]
    lam = [-2*x/15 for x in total[2:]]
    assert lam[:4] == [F(309, 826), -F(7900031, 19737270), F(9116758163, 19925870580),
                       -F(1078783438706021, 2063224269206100)]
    print('Series in P=(zR)^2')
    for label, vec in [('U', u), ('V', v), ('angular norm', norm), ('direct', bulk),
                       ('surface', surface), ('gravity', grav), ('combined', total),
                       ('lambda/(MR^4)', lam)]:
        print(label, ', '.join(str(x) for x in vec[:5]))
    return lam


def majorant(n):
    """Uniform error for degree n truncations in x, including first derivatives."""
    # d_j=(j+1)^2 h_j 8^j, so H and J coefficients are bounded by d_j.
    # Substitution in basis() bounds each L,T coefficient by 6d_j.
    # Since d_(j+1)/d_j <= 4*8/14, (T-3L)/P is bounded by 96d_j.
    # On |P|=36 the ratio of consecutive d_j 36^j is decreasing and <1/2
    # from j=32 onward. Determinant and traction numerator bounds then
    # follow term by term from the formulas in cramer().
    j = 32
    values = [(i+1)**2*h*288**i for i, h in enumerate(HJL(j+1)[0])]
    assert values[-1]*2 < values[-2]
    M = 10**7
    assert sum(values[:-1])+2*values[-1] < M
    C = 10**32
    assert 2*6*96*M**2 < C and 28*s*6*96*M**4 < C
    # Cauchy bounds for the tails on [0,9] involve ratio 9/36=1/4.
    return F(C*(3*n+10), 4**(n+1))


def bernstein(poly):
    """Bernstein coefficients of the polynomial on [0,9], scaled by den."""
    n = len(poly)-1
    vals = [x*9**j/comb(n, j) for j, x in enumerate(poly)]
    den = lcm(*(x.denominator for x in vals))
    p = [int(v*den) for v in vals]
    return [sum(comb(k, j)*p[j] for j in range(k+1)) for k in range(n+1)], den


def split(p):
    """Midpoint de Casteljau subdivision, output scaled by another 2^n."""
    n = len(p)-1
    left, right = [p[0]<<n], [p[-1]<<n]
    for j in range(n-1, -1, -1):
        p = [x+y for x, y in zip(p, p[1:])]
        left.append(p[0]<<j)
        right.append(p[-1]<<j)
    return left, right[::-1]


def count(p, den, err, a=F(0), b=F(9), depth=0):
    """Count all roots including the uniform error allowance."""
    assert depth < 40
    t = den*err
    if min(p) > t or max(p) < -t:
        return 0
    # The derivative Bernstein coefficients are n*dp/(b-a).
    dp = [y-x for x, y in zip(p, p[1:])]
    crossing = (p[0] < -t and p[-1] > t) or (p[-1] < -t and p[0] > t)
    if crossing and (min(dp) > 9*t or max(dp) < -9*t):
        print('One simple root in x on', a, 'to', b)
        return 1
    left, right = split(p)
    scale = den << (len(p)-1)
    return (count(left, scale, err, a, (a+b)/2, depth+1) +
            count(right, scale, err, (a+b)/2, b, depth+1))


def interval(poly, a, b, err):
    """Exact interval Horner enclosure on a nonnegative interval, plus tail."""
    assert 0 <= a <= b <= 9
    q = lcm(a.denominator, b.denominator)
    aa, bb = int(a*q), int(b*q)
    den = lcm(*(x.denominator for x in poly))
    p = [int(x*den) for x in poly]
    lo = hi = 0
    w = 1
    for v in reversed(p):
        lo = (aa if lo >= 0 else bb)*lo+v*w
        hi = (bb if hi >= 0 else aa)*hi+v*w
        w *= q
    return F(lo, w//q*den)-err, F(hi, w//q*den)+err


def certify(n=110):
    err = majorant(n)
    assert err < F(51, 10**34)
    det, _, _, surf = cramer(n)
    # Change variable from P to x=-P.
    D, N = [[(-1)**i*v for i, v in enumerate(pol)] for pol in (det, surf)]
    Dr = [(i+1)*x for i, x in enumerate(D[1:])]
    bp, den = bernstein(D)
    assert count(bp, den, err) == 3
    eps = F(1, 10**23)
    modes = [('0.9349645953960063912170636', '0.30520236465763105743'),
             ('1.756203320063026565313303', '0.017651871097251939894'),
             ('2.997002293419419756848329', '0.00000240887949931527')]
    for freq, residue in modes:
        u = F(freq)
        a, b = (u-eps)**2, (u+eps)**2
        la, ha = interval(D, a, a, err)
        lb, hb = interval(D, b, b, err)
        assert ha < 0 < lb or hb < 0 < la
        der = interval(Dr, a, b, err)
        assert der[0]*der[1] > 0
        val = interval(N, a, b, err)
        # Residue in P of -16s N/(5 P^2 D), allowing for dx/dP=-1.
        rv = [16*s*v/(5*x*x*d) for x in (a, b) for d in der for v in val]
        assert min(rv) > 0 and max(abs(v-F(residue)) for v in rv) < F(1, 10**20)
        print('Omega =', freq, '+/- 1e-23, residue in P =', residue, '+/- 1e-20')


if __name__ == '__main__':
    series()
    certify()
    print('TT series and frequency certificates passed.')
