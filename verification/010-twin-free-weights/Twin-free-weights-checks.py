"""Checks for Twin-free weights and marked divisor sums.

Python 3.10+ with NumPy. Run with assertions enabled. No network required.
The calculations here do not establish any asymptotic estimate.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import comb, isqrt, log, prod
import numpy as np
from numpy.polynomial.legendre import leggauss

I = log(27/22)
A = 2/5
B = 9/20

def constants(n):
    # Polynomial quadrature twice at independent orders as a precision check.
    grid, weights = leggauss(n)
    def nodes(lo, hi):
        return zip((lo+hi+(hi-lo)*grid)/2, (hi-lo)*weights/2)
    def f(x):
        m = max(x, .6-x)
        return log((1-x-m)/m)/(1-x)
    def moment(i):
        return sum(w*f(x)**i/x for l,h in [(.2,.3),(.3,1/3)] for x,w in nodes(l,h))
    a, a2 = moment(1), moment(2)
    b = log(2)
    z = 4*log(9/4)/I
    k = log(5/3)*(b-b*b/z)
    # Pointwise completion of the square off the genuine semiprime rows.
    def rho(t):
        return b*(.5-t)/(2*(1-t))
    def mass_density(t):
        return 2/(I*t*(.5-t))
    sharp = a2*sum(w*mass_density(t)/(1-rho(t)) for t,w in nodes(A,B))
    local_norm = log(5/3)*sum(w*mass_density(t)*rho(t)*(1-rho(t))
                              for t,w in nodes(A,B))
    assert sharp > z*a2+(a*b)**2/local_norm > z*a2+(a*b)**2/k
    return dict(A=a,A2=a2,beta=b,Z=z,reference=a*b,
                first_norm_squared=k,second_center=z*a2,
                positivity_threshold=z*a2+(a*b)**2/k,
                one_sided_threshold=sharp)

def small_factors(x):
    spf=np.zeros(x+1,dtype=np.int32)
    for i in range(2,isqrt(x)+1):
        if spf[i]==0:
            a=spf[i*i::i]
            a[a==0]=i
    def factors(n):
        out=[]
        while n>1:
            r=int(spf[n]) or n
            out.append(r)
            n//=r
        return tuple(out)
    return factors

def experiment(X, expected):
    # Integer powers avoid boundary rounding. The mark bands and small
    # redistribution cutoff are finite substitutes, not asymptotic parameters.
    factors=small_factors(X)
    marks=(5,7,11,13)
    nu=1/sum(Fraction(1,r) for r in marks)
    # Each class stores its twin count and its eligible recipients.
    by_class=defaultdict(lambda:[0,0])
    rows=defaultdict(Counter)
    full=Counter()
    weighted=0
    raw=0
    protected=0
    twin_marks=0
    p0=(2*X)//3+1
    for p in range(p0+(-1-p0)%6,X-2,6):
        a=p+1
        n=p+2
        f=factors(p)
        tag=tuple(r for r in marks if a%r==0)
        if len(f)!=1 and not (len(f)==3 and f[0]**5>X and f[2]**5<X**2):
            continue
        e=factors(n)
        labels=[q for q in e if q**5>X**2 and q**20<=X**9]
        if len(f)==1:
            if labels:
                protected+=1
                assert len(e)>1
            if len(e)==1:
                assert not labels and e[0]>5
                by_class[tag][0]+=1
                twin_marks+=len(tag)
            elif e[0]>5 and not labels:
                by_class[tag][1]+=1
            continue
        if len(e)!=3 or not labels or len(set(f))!=3:
            continue
        for q in set(labels):
            other=list(e)
            other.remove(q)
            s,t=other
            if s==t or s**3*q<=X or t**3*q*q>=X**2:
                continue
            assert s<t<q and len(labels)==1
            r=f[0]
            m=s*t
            assert q*m-r*f[1]*f[2]==2 and m%r!=0
            raw+=1
            weighted+=len(tag)
            rows[r,m][q]+=len(tag)
            full[r,m]+=len(tag)
    # Repeat the finite redistribution pointwise, using exact rational
    # weights for every type. Unchanged points contribute zero difference.
    delta=defaultdict(Fraction)
    changes={}
    for tag,(a,b) in by_class.items():
        assert b > 0
        changes[tag]=Fraction(a,b)
    for p in range(p0+(-1-p0)%6,X-2,6):
        if len(factors(p))!=1:
            continue
        tag=tuple(r for r in marks if (p+1)%r==0)
        e=factors(p+2)
        protected_here=any(q**5 > X**2 and q**20 <= X**9 for q in e)
        difference=0
        if len(e)==1:
            difference=-1
        elif e[0]>5 and not protected_here:
            difference=changes[tag]
        if protected_here or e[0]<=5:
            assert difference==0
        if len(e)==1:
            assert 1+difference==0
        if difference:
            delta[tag]+=difference
    assert all(value==0 for value in delta.values())
    diag=off=0
    for (r,m),v in rows.items():
        assert sum(v.values())==full[r,m]
        for q,w in v.items():
            diag+=w*w
            for s,u in v.items():
                if s!=q:
                    assert (s-q)%r==0
                    off+=w*u
    assert diag+off==sum(t*t for t in full.values())
    twins=recipients=0
    extra=Fraction()
    for tag,(a,b) in sorted(by_class.items()):
        assert b>0
        add=Fraction(a,b)
        assert (1+add)*b==a+b
        extra=max(extra,add)
        twins+=a
        recipients+=b
    assert len(by_class)==16
    assert (raw, weighted, protected, twins, recipients, extra)==expected
    assert twins and weighted and protected
    print('X',X,'raw six-prime tuples',raw,'mark occurrences',weighted,
          'weighted',nu*weighted,'diagonal/off before nu^2',diag,off)
    print('left primes in the protected range',protected,'twins',twins,
          'marked twin occurrences',twin_marks,'recipients',recipients,
          'mark classes',len(by_class),'maximum added weight',extra)

def band_brackets():
    # Check the pointwise product bracket, including when the local lower
    # sum is negative. This does not use any assumption on prime counts.
    checked = 0
    for depths in [(2,4,6),(4,4,4),(4,6,8)]:
        for counts in product(range(11), repeat=3):
            upper = [sum((-1)**j*comb(n,j) for j in range(d+1))
                     for n,d in zip(counts,depths)]
            gap = sum(comb(n,d)*prod(upper[:i]+upper[i+1:])
                      for i,(n,d) in enumerate(zip(counts,depths)))
            actual = int(sum(counts)==0)
            assert prod(upper)-gap <= actual <= prod(upper)
            checked += 1
    # The cost of all bands is bounded by this full geometric sum.
    for size in (100,1000,10000,100000):
        r=1/log(size)
        assert size*(1-3*r)/(1-r)+2*r/(1-r)**2 <= size
    for i in range(400,451):
        t=Fraction(i,1000)
        assert (Fraction(1,2)-t)/(1-t) >= Fraction(1,11)
    return checked

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O.')
    small,large=constants(20),constants(38)
    for key,value in large.items():
        assert abs(small[key]-value)<1e-12
        print(key,format(value,'.13f'))
    checks=band_brackets()
    assert checks == 3993
    print('band brackets',checks)
    # Recorded counts in the order used by the tuple assertion above.
    windows = {
        2_400_000: (49, 36, 2940, 5100, 13360, Fraction(5,3)),
        12_000_000: (191, 130, 13144, 20393, 62919, Fraction(3,4)),
        48_000_000: (808, 590, 50440, 68857, 236644, Fraction(13,23)),
    }
    for X,expected in windows.items():
        experiment(X, expected)
    print('All checks passed.')
