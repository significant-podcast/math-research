#!/usr/bin/env python3
"""Certified minimax shared-source ranks for the K8/K9 benchmark.

Run with SymPy and assertions enabled. All bounds use exact arithmetic.
The decimal weights merely propose trial projections. For p in {8,9} the
quadrupole kernel on [1,2] is (s+t)^(-p). In direct-news coordinates it
is proportional to (s+t)^(-p+6) projected off 3 moments on both variables.
With k the effective power, expand
  (5/2)^k (s+t)^(-k) = sum_i C(k+i-1,i) (3-2s)^i W(t)^(k+i) / 5^i.
The omitted uniform norm bounds the HS remainder, even under projections.
Source and target column Gram matrices H and G give GH for T* T acting
in the nonorthogonal source basis. Its trace is the squared HS norm.
For a rank-r common source projection the objective is the larger of
two HS errors, each relative to its own kernel. Individual errors are
also certified by selecting a single kernel (weight 0 or 1).
"""
from math import comb, isqrt, lcm
from sympy import Matrix, Rational as Q, eye

N = 34

def integral(n):
    # Moment of (3 - 2s)^n on [1,2].
    return Q(1, n+1) if n % 2 == 0 else Q(0)


def moment(n):
    # Moment of W^n for W(t)=5/(2t+3), n >= 2.
    assert n >= 2
    return Q(5, 2*(n-1)) * (1-Q(5,7)**(n-1))


def clear(A):
    den = lcm(*(int(x.q) for x in A))
    return (A * den).applyfunc(int), den


def root_bounds(x, scale=10**38):
    n = isqrt(int(x.p)*scale**2//int(x.q))
    assert Q(n**2, scale**2) <= x < Q((n+1)**2, scale**2)
    return Q(n,scale), Q(n+1,scale)


def problem(p, m):
    """m=0 for quadrupole L2, m=3 to project off direct-news moments."""
    ix = list(range(m,N))
    H = Matrix([[integral(i+j) for j in ix] for i in ix])
    if m:
        B = Matrix([[integral(i+j) for j in range(m)] for i in range(m)]).inv()
        C = Matrix([[integral(i+j) for j in range(m)] for i in ix])
        H -= C * B * C.T
    A = []
    tail = []
    for power in [p,p+1]:
        c = [Q(comb(power+i-1,i),5**i) for i in ix]
        G = Matrix([[moment(2*power+i+j) for j in ix] for i in ix])
        if m:
            # Target cross-moment between W^(power+i) and (3-2t)^j.
            C = Matrix([[sum(comb(j,l)*6**(j-l)*(-5)**l*moment(power+i-l)
                           for l in range(j+1)) for j in range(m)] for i in ix])
            G -= C * B * C.T
        G = Matrix(len(ix),len(ix),lambda i,j:c[i]*c[j]*G[i,j])
        D = G*H
        z = D.trace()
        assert z > 0
        A.append(D/z)
        # Uniform absolute kernel error, then normalize both operators.
        rem = Q(comb(power+N-1,N),5**N)/(1-Q(power+N,5*(N+1)))
        tail.append(2*rem/root_bounds(z)[0])
    return H,A,max(tail)


def certify(problem_data, r, theta):
    H,A,tail = problem_data
    M = theta*A[0]+(1-theta)*A[1]
    # Subspace iteration in the non-orthogonal polynomial basis. It can
    # produce any trial vectors. The independent residual test certifies them.
    D,den = clear(M)
    X = eye(H.rows)[:,:r]*10**250
    for _ in range(10):
        X = (D*X).applyfunc(lambda v:v//den)
    H0,_ = clear(H)
    HX = H0*X
    B = X.T*HX
    inv = B.inv()
    traces = []
    for op in A:
        J,d = clear(op)
        traces.append((inv*(HX.T*(J*X))).trace()/d)
    # Compress the weighted source covariance and its square.
    Y = D*X
    C = (HX.T*Y)/den
    S = inv*C
    mu = 1-S.trace()
    assert mu > 0
    # The complement has trace mu. Every eigenvalue on the selected
    # subspace exceeds mu, making it optimal for the block diagonal part.
    assert all((C-mu*B)[:i,:i].det() > 0 for i in range(1,r+1))
    leakage = (inv*(Y.T*H0*Y)).trace()/den**2-(S*S).trace()
    assert leakage >= 0
    # Ky Fan perturbation bounded by twice sqrt(r) times the HS leakage.
    lower = root_bounds(mu-2*root_bounds(r*leakage)[1])[0]-tail
    # At endpoint weights, report only the chosen individual error.
    worst = min(traces) if 0 < theta < 1 else S.trace()
    upper = root_bounds(1-worst)[1]+tail
    assert lower <= upper
    return lower,upper


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    tables = [
        (8,0,['0.51610874361','0.42190056685','0.21120699345']),
        (2,3,['0.4966297648','0.15259110','0.03100163'])
    ]
    scale = 10**11
    for p,m,weights in tables:
        data = problem(p,m)
        print('Quadrupole L2' if m == 0 else 'Direct-news energy L2')
        for r,t in enumerate(weights,start=1):
            for name,theta in [(f'K{p}',Q(1)), (f'K{p+1}',Q(0)), ('common',Q(t))]:
                lo,hi = certify(data,r,theta)
                left = int(lo*scale)
                assert Q(left,scale) < lo <= hi < Q(left+1,scale)
                print(f'  r={r} {name:6s}    0.{left:011d} < error < 0.{left+1:011d}')
