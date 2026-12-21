#!/usr/bin/env python3
"""Rational enclosures of the joint temporal entropy and crossing rates.

Use Python 3.9+ with assertions enabled. No floating-point calculations.
The integer eigenvalue proposals have no authority beyond their certified
inertia brackets. All windows here are [1,2] with L2 quadrupole coordinates.
"""
from fractions import Fraction as Q
from math import comb, lcm
from functools import lru_cache


R = 20
N = R + 1
scale = 10**14
# q in ten-thousandths, followed by four candidate eigenvalues times 10^14.
proposals = {
    0:    [99923441631881, 76456073540, 102208583, 85952],
    5000: [99816505743050, 183193424407, 300472289, 359955],
    5158: [99816401392528, 183298773135, 299478989, 355057],
    5160: [99816401358938, 183298820471, 299465305, 354994],
    5162: [99816401357531, 183298835653, 299451593, 354931],
    10000:[99910507293560, 89384750025, 107882381, 74002],
}


def mul(A,B):
    return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]


# Let V have columns (1-x)^7 x^i, x in [0,1/3]. Then G=V*V.
mom = [sum(Q((-1)**j*comb(14,j), (i+j+1)*3**(i+j+1))
           for j in range(15)) for i in range(2*N-1)]
G = [[mom[i+j] for j in range(N)] for i in range(N)]


@lru_cache(None)
def component(p):
    # S_p = 2^(p-1) K_p in the isometric [0,1/3] coordinates.
    # Truncate its positive series to V C V*.
    C = [[0]*N for _ in range(N)]
    for i in range(R):
        d = comb(i+p-1,p-1)
        C[i][i] += d
        if p==9:
            C[i][i+1] -= d
            C[i+1][i] -= d
            C[i+1][i+1] += d
    z = 2**(2*p-2)*(Q(1,2**(2*p-2))-Q(2,3**(2*p-2))
                       +Q(1,4**(2*p-2))) / ((2*p-2)*(2*p-1))
    tail = Q(comb(R+p-1,p-1),(2*R+1)*3**(2*R+1))/(1-Q(R+p,9*(R+1)))
    # ||S_p^2 - (V C V*)^2||_op / z <= 2 tail / sqrt(z).
    assert 4*tail**2 < z*Q(9,scale)**2
    tr = Q(1,2)*(1-Q(1,2**(p-1)))/(p-1)
    assert tr**2 < 4*z  # Tr sqrt(rho_p) < 2, hence Tr sqrt(rho_q) < 3.
    GC = mul(G,C)
    return [[v/z for v in row] for row in mul(mul(GC,GC),G)]


def positive_count(A):
    """Inertia of a symmetric integer matrix by fraction-free elimination."""
    old = 1
    npos = 0
    for k in range(N):
        piv = A[k][k]
        assert piv
        npos += int(piv*old>0)
        for i in range(k+1,N):
            for j in range(i,N):
                v = piv*A[i][j] - A[i][k]*A[k][j]
                a,b = divmod(v,old)
                assert b == 0
                A[i][j]=A[j][i]=a
        old=piv
    return npos


def enclose(qnum):
    q=Q(qnum,10000)
    L,H = component(8),component(9)
    A=[[q*a+(1-q)*b for a,b in zip(x,y)] for x,y in zip(L,H)]
    den=lcm(*(a.denominator for mat in (A,G) for row in mat for a in row))
    def above(x):
        return positive_count([[int(den*(scale*a-x*b)) for a,b in zip(rowA,rowG)]
                                     for rowA,rowG in zip(A,G)])
    bounds=[]
    for i,x in enumerate(proposals[qnum]):
        assert above(x-2)==i+1 and above(x+2)==i
        bounds.append((Q(x-11,scale),Q(x+11,scale)))
    return bounds


def ln12(x):
    """Natural log enclosure on [1,2] by an atanh series."""
    assert 1<=x<=2
    y=(x-1)/(x+1)
    s=2*sum(y**(2*i+1)/(2*i+1) for i in range(22))
    return s,s+2*y**45/(45*(1-y*y))


L2,U2=ln12(Q(2))


def log2(x):
    assert x>=1
    k=0
    while x>2:
        x/=2
        k+=1
    a,b=ln12(x)
    return k+a/U2,k+b/L2


def entropy_brackets(P):
    assert all(0<a<=b<1 for a,b in P)
    delta=1-sum(a for a,b in P)
    assert 0<delta<Q(1,100)
    lo=sum(a*log2(1/b)[0] for a,b in P)
    hi=sum(b*log2(1/a)[1] for a,b in P)+2*delta*log2(3/delta)[1]
    return lo,hi


def interval(lo,hi,lower,upper):
    assert Q(lower)<lo<=hi<Q(upper)
    print('in ('+lower+', '+upper+')')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions.')
    entropy={q:entropy_brackets(enclose(q)) for q in proposals}
    print('K8 temporal entropy',end=' ')
    interval(*entropy[10000],'0.010364540','0.010364541')
    print('K9 temporal entropy',end=' ')
    interval(*entropy[0],'0.009040005','0.009040006')
    print('Balanced flagged entropy',end=' ')
    interval(*entropy[5000],'0.019356762','0.019356763')
    # Concavity places a maximum between the neighbors of q0.
    # Supporting secants from the other side bound its height.
    q0=5160
    lo,hi=entropy[q0]
    assert lo>max(entropy[q0+2][1],entropy[q0-2][1])
    top=2*hi-min(entropy[q0+2][0],entropy[q0-2][0])
    print('Universal entropy h* at q in (0.5158,0.5162)',end=' ')
    interval(lo,top,'0.019366155','0.019366159')
    ang=[Q(27,86),Q(27,86),Q(16,86),Q(16,86)]
    u,v=[sum(p*log2(1/p)[i] for p in ang) for i in (0,1)]
    print('Universal single-cut exponent',end=' ')
    interval(lo+u,top+v,'1.971631780','1.971631785')
    assert Q('1.952361677')**2 < lo**2+u**2 <= top**2+v**2 < Q('1.952361678')**2
    print('Universal two-crossing exponent in (1.952361677, 1.952361678)')
