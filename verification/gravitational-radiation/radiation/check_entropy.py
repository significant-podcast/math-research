"""Certified bounds for K_8 on [1,2]. All numeric assertions use rationals.

Units with a=1 remove an irrelevant common factor. No floating-point
eigensolver is used. The last display uses exact integer inequalities.
"""
from fractions import Fraction as Q
from math import comb, lcm

r = 18
# The kernel multiplied by 128 in isometric coordinates.
z = 128**2 * (Q(1,2**14)-Q(2,3**14)+Q(1,4**14)) / (14*15)
c = [comb(i+7,7) for i in range(r+1)]
mom = [sum(Q((-1)**k*comb(14,k), 3**(n+k+1)*(n+k+1)) for k in range(15))
       for n in range(2*r-1)]
# Uniform trace-norm bound for the discarded positive series.
ratio = Q(r+8, 9*(r+1))
err = Q(c[r], (2*r+1)*3**(2*r+1))/(1-ratio)
# Congruence by diag(c_i^(-1/2)) turns G - x I into H - x diag(1/c_i).
scale = lcm(*(q.denominator for q in mom), *c)
H = [[int(mom[i+j]*scale) for j in range(r)] for i in range(r)]
def above(x):
    """Number of eigenvalues above x, via fraction-free symmetric inertia."""
    m = [[v*x.denominator for v in row] for row in H]
    for i in range(r):
        m[i][i] -= x.numerator*(scale//c[i])
    old, positives = 1, 0
    for k in range(r):
        pivot = m[k][k]
        assert pivot != 0
        positives += (pivot*old > 0)
        for i in range(k+1,r):
            for j in range(i,r):
                v = pivot*m[i][j]-m[i][k]*m[k][j]
                q,rem = divmod(v,old)
                assert not rem
                m[i][j] = m[j][i] = q
        old = pivot
    return positives

def probability(i):
    # Trial brackets are certified by the inertia test on both sides.
    lo,hi = Q(0),Q(1)
    for _ in range(53):
        x = (lo+hi)/2
        if above(x) >= i:
            lo=x
        else:
            hi=x
    assert above(lo) == i and above(hi) == i-1
    return lo**2/z,(hi+err)**2/z

def logcore(x):
    """Enclose ln x for 1<=x<=2 using the atanh series."""
    assert 1 <= x <= 2
    y=(x-1)/(x+1)
    val=2*sum(y**(2*i+1)/(2*i+1) for i in range(22))
    return val,val+2*y**45/(45*(1-y*y))

ln2lo,ln2hi = logcore(Q(2))
def bits(x):
    k=0
    while x < 1:
        x*=2
        k-=1
    while x > 2:
        x/=2
        k+=1
    low,high=logcore(x)
    return k+low/ln2hi,k+high/ln2lo

P = [probability(i) for i in range(1,5)]
assert all(0 < a <= b < 1 for a,b in P)
# Best rank-one and rank-two relative Hilbert-Schmidt errors.
for j,low,high in [(1,29915,29916),(2,1039,1040)]:
    assert Q(low,10**6)**2 < 1-sum(b for a,b in P[:j])
    assert 1-sum(a for a,b in P[:j]) < Q(high,10**6)**2
    print(f"Rank {j} error strictly between {low}/1000000 and {high}/1000000.")
# Sum of sqrt(probabilities) is trace/sqrt(z), bounded by 2.
assert (sum(c[i]*mom[2*i] for i in range(r))+err)**2 < 4*z
residual=1-sum(a for a,b in P)
assert 0 < residual < Q(1,100)
# Jensen on the normalized tail gives entropy <= 2 delta log2(2/delta).
hlo=sum(a*bits(1/b)[0] for a,b in P)
hhi=sum(b*bits(1/a)[1] for a,b in P)+2*residual*bits(2/residual)[1]
assert Q(103645,10**7)<hlo<hhi<Q(103646,10**7)
print("Temporal entropy strictly between 0.0103645 and 0.0103646 bits.")
ang=[Q(27,86),Q(27,86),Q(16,86),Q(16,86)]
alo,ahi=[sum(p*bits(1/p)[j] for p in ang) for j in (0,1)]
assert Q(19522931,10**7)**2 < hlo**2+alo**2 < hhi**2+ahi**2 < Q(19522932,10**7)**2
print("Crossing exponent strictly between 1.9522931 and 1.9522932.")
