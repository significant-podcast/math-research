"""Rational enclosures for the first seven flat spheroidal quadrupole modes.

Run python modes.py with Python 3.10 or newer. Only the standard library is used.
No root finder or floating-point operation enters the proof. Decimal seeds
are converted to exact interval endpoints and every ordering is checked.

Write y = (omega R)^2 = -(zR)^2, t=r/R and a field as U(t)Yn + V(t)grad_S Y.
Its squared mass norm here is integral_0^1 (U^2+6V^2)t^2 dt. The common density,
radius, and angular normalization factors have been removed. Put

 Phi_a = t^2 sum_n (-a y t^2/4)^n / [n!(7/2)_n],
 L = (Phi'_{12/5}, Phi_{12/5}/t), S = (2 Phi_8/t,(Phi'_8+Phi_8/t)/3),
 E = (S-L)/y, f_y=(Phi_1(1),(Phi'_1(1)+Phi_1(1))/6).

The manuscript uses (3S-3L)/p^2 as its second basis column, so its
traction determinant is -3 times the one used below. The compliance,
residue weights and predicted poles are unchanged.

The boundary displacement and traction matrices have columns L,E and their
tractions, respectively. B_p(w) = f_y^T diag(1,6) (U(1),V(1)) with p=zR.
The compliance has a pole W_j/(y_j-y) with W_j=B_{i omega_j R}(w_j)^2 at
a simple eigenvalue. Replacing f_y by f_0 gives a_j^2=B_0(w_j)^2.

Polynomial enclosures on the full interval [0,36] use uniform Taylor tails
and Bernstein coefficients on gaps. To check every zero locally, interval
Horner evaluation verifies the derivative has one strict sign throughout
each bracket. Exact derivative signs and the signs on the gaps prove that
all seven roots are simple and there are no intervening roots. Positivity
of the free elasticity operator in this sector excludes nonpositive and
nonreal y on general grounds. This covers the flat limit only.
"""
from fractions import Fraction as Q
from math import comb, factorial, isqrt, lcm

s = Q(1, 8)
k = Q(1, 4)
N = 72
X = 10**36
seeds = [
    "0.87415879464401793552016795939789474551885413272",
    "3.08425010140039732650681167931460344738250903778",
    "8.98202274676126179518380278414858112015905647102",
    "12.92884262968134838237288119571967359604555263535",
    "18.58732944971197860789610553991356576884849288520",
    "29.15180098192842654841058088319420346231290215535",
    "33.66067176731715011766254010110676596240798199361",
]


def coeff(a, n):
    # (-a/4)^n / (n! (7/2)_n) = 15 (2n+2)(2n+4)(-a)^n/(2n+5)!.
    return Q(15*(2*n+2)*(2*n+4), factorial(2*n+5))*(-a)**n


def columns(n):
    e = 2*n+1
    def pack(u, v, a):
        radial = (k-2*s/3)*((e+2)*u-6*v)+2*s*e*u
        tangent = s*(u+(e-1)*v)
        return tuple(coeff(a,n)*v for v in (u, v, radial, tangent))
    return (pack(e+1, 1, Q(12,5)), pack(2,Q(e+2,3),8),
            (coeff(1,n), coeff(1,n)*Q(e+2,6)))


def entries():
    data = [columns(n) for n in range(N+2)]
    assert data[0][0] == data[0][1]
    left = [data[n][0] for n in range(N+1)]
    right = [tuple(a-b for a,b in zip(data[n+1][1],data[n+1][0]))
             for n in range(N+1)]
    forc = [data[n][2] for n in range(N+1)]
    return list(zip(*left)), list(zip(*right)), list(zip(*forc))


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


def mul(a,b):
    val = [Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            val[i+j] += x*y
    return tuple(val)


def majorant(n):
    # Every L, S, f entry at degree n, including one y derivative, on
    # 0<=y<=36 is bounded by this quantity using (7/2)_n>=n!.
    # E degree n uses columns of degree n+1 and is bounded by twice
    # majorant(n+1). The ratio majorant(n+1)/majorant(n) is bounded by
    # 72/(n+1)^2 * ((n+4)/(n+3))^2 * (n+3)/(n+2), decreasing in n.
    return Q((2*n+6)**2*(n+2)*72**n, factorial(n)**2)


def bernstein_bound(poly, a, b):
    """Exact convex-hull bound for poly on [a/X,b/X]."""
    d = len(poly)-1
    den = lcm(*(q.denominator for q in poly))
    # Scale the affine substitution y = (a+(b-a)t)/X by den*X^d.
    coeffs = [(p*den).numerator * X**(d-i) for i,p in enumerate(poly)]
    powers = [a**i for i in range(d+1)]
    ordinary = [(b-a)**j * sum(coeffs[i]*comb(i,j)*powers[i-j]
                                for i in range(j,d+1)) for j in range(d+1)]
    # Convert t^j to Bernstein basis of total degree d.
    fac = lcm(*(comb(d,j) for j in range(d+1)))
    scaled = [ordinary[j]*(fac//comb(d,j)) for j in range(d+1)]
    values = [sum(comb(i,j)*scaled[j] for j in range(i+1)) for i in range(d+1)]
    unit = den*X**d*fac
    return Q(min(values),unit), Q(max(values),unit)


class Box:
    """Simple rational interval arithmetic."""
    def __init__(self, lo, hi=None):
        self.lo = Q(lo)
        self.hi = Q(hi) if hi is not None else self.lo
        assert self.lo<=self.hi

    @staticmethod
    def coerce(v):
        return v if isinstance(v,Box) else Box(v)

    def __neg__(self):
        return Box(-self.hi,-self.lo)

    def __add__(self, other):
        o = Box.coerce(other)
        return Box(self.lo+o.lo,self.hi+o.hi)

    __radd__ = __add__

    def __sub__(self,other):
        return self+(-other)

    def __mul__(self,other):
        o = Box.coerce(other)
        v = (self.lo*o.lo,self.lo*o.hi,self.hi*o.lo,self.hi*o.hi)
        return Box(min(v),max(v))

    __rmul__ = __mul__

    def __truediv__(self,other):
        o = Box.coerce(other)
        assert o.lo*o.hi>0
        return self*Box(1/o.hi,1/o.lo)

    def sqrt(self):
        assert self.lo>=0
        return Box(Q(isqrt(self.lo*X**2//1),X),Q(isqrt(self.hi*X**2//1)+1,X))

    def out(self, digits=17):
        den = 10**digits
        lower = self.lo*den//1
        upper = -(-self.hi*den//1)
        assert upper-lower<=2
        def show(i):
            return ('-' if i<0 else '')+str(abs(i)//den)+'.'+str(abs(i)%den).zfill(digits)
        return '['+show(lower)+', '+show(upper)+']'


def evaluate(poly, a, b, err):
    """Interval Horner on a short bracket, with one uniform tail error."""
    den = lcm(*(q.denominator for q in poly))
    lo = hi = 0
    for i,p in enumerate(reversed(poly)):
        c = (p*den).numerator*X**i
        lo = c+lo*(a if lo>=0 else b)
        hi = c+hi*(b if hi>=0 else a)
    unit = den*X**(len(poly)-1)
    return Box(Q(lo,unit)-err,Q(hi,unit)+err)


def weight(left,right,f,der):
    """Minus the compliance numerator divided by determinant derivative."""
    u,v,a,b = left
    w,x,c,d = right
    h,j = f
    t = d*h-c*j
    l = a*j-b*h
    return -(h*(u*t+w*l)+6*j*(v*t+x*l))/der


def check_series(L,E,f,det):
    # Flat command H*exp(p)=4s [2s C_{y0}(y) - B_p(X)]/y,
    # X=(t,t/2),  C_{y0}=f_y^T diag(1,6) U adj(D) f_0/det.
    # For the low-order check all series are truncated after degree two.
    t = sub(E[3],tuple(v/2 for v in E[2]))[:3]
    r = sub(tuple(v/2 for v in L[2]),L[3])[:3]
    u = add(mul(L[0][:3],t),mul(E[0][:3],r))
    v = add(mul(L[1][:3],t),mul(E[1][:3],r))
    numer = add(mul(f[0][:3],u),mul(tuple(6*z for z in f[1][:3]),v))
    corr = []
    for i in range(3):
        compliance = (numer[i]-sum(det[i-j]*corr[j] for j in range(i)))/det[0]
        corr.append(compliance)
    H = [4*s*(2*s*corr[i]-f[0][i]-3*f[1][i]) for i in range(3)]
    assert H==[0,1,Q(795,826)]
    print('Flat command exp(p) H = 1 + 795 y/826 + O(y^2)')


def main():
    L,E,f = entries()
    det = sub(mul(L[2],E[3]),mul(E[2],L[3]))
    assert det[0]==-Q(59,420)
    print('det D(0) =',det[0])
    check_series(L,E,f,det)
    assert 4*majorant(N+1)<majorant(N)
    err = 4*majorant(N+1)
    bound = 4*sum(majorant(j) for j in range(N+2)) + err
    # Each entry and first derivative, exact or truncated, bounded by bound.
    # Each product error <=2 bound err. There are two products for det
    # and four products for det prime.
    det_err = 4*bound*err
    der_err = 8*bound*err
    assert err < Q(1,10**68) and det_err < Q(1,10**53)
    print('All individual entry and derivative errors < 1e-68')
    print('Uniform determinant error < 1e-53')
    brackets = [(Q(seed)*X//1, Q(seed)*X//1+1) for seed in seeds]
    gaps = zip([0]+[b for _,b in brackets],[a for a,_ in brackets]+[36*X])
    for i,(a,b) in enumerate(gaps):
        lo,hi = bernstein_bound(det,a,b)
        assert (lo>det_err if i%2 else hi < -det_err)
    print('All eight complementary gaps free of real roots')
    # X=t(1,1/2) obeys the weak identity L X=2s B_0^*. The spectral
    # expansion then gives sum_j (4s^2 a_j^2)/y_j = 5s and
    # sum_j (4s^2 a_j^2)/y_j^2 = 1/2. Here a_j=B_0(w_j).
    # For Fourier modes, the remaining weighted sum of |g_hat(i Omega_j)|^2
    # is bounded by each tail times ||g^(k)||_1^2 for k=1 and k=2.
    first = Box(5*s)
    second = Box(Q(1,2))
    for n,(a,b) in enumerate(brackets,1):
        y = Box(Q(a,X),Q(b,X))
        # Evaluate derivative by the product rule for a tight enclosure.
        def components(col):
            values = [evaluate(v,a,b,err) for v in col]
            primes = [evaluate(tuple(i*v[i] for i in range(1,N+1)),a,b,err)
                      for v in col[2:]]
            return values, primes
        left, dl = components(L)
        right, dr = components(E)
        fy = [evaluate(v,a,b,err) for v in f]
        der = dl[0]*right[3]+left[2]*dr[1]-dl[1]*right[2]-left[3]*dr[0]
        assert (der.lo>0 if n%2 else der.hi<0)
        a2 = weight(left,right,(Box(1),Box(Q(1,2))),der)
        W = weight(left,right,fy,der)
        assert a2.lo>0 and W.lo>0
        print('Mode',n)
        print('  y =', y.out(29))
        print('  omega R =',y.sqrt().out(25))
        print('  a_j^2 =', a2.out())
        print('  W_j =', W.out())
        print('  W_j/(20 y_j^2) =', (W/(20*y*y)).out())
        print('  W_j/100 =',(W/100).out(19))
        print('  4 s^2 a_j^2 =',(4*s*s*a2).out())
        first -= (4*s*s*a2)/y
        second -= (4*s*s*a2)/(y*y)
    print('Remaining command weights with j>7')
    print('  sum 4s^2 a_j^2 / y_j   =',first.out())
    print('  sum 4s^2 a_j^2 / y_j^2 =',second.out())
    assert first.lo>0 and first.hi<Q(371,10**4)
    assert second.lo>0 and second.hi<Q(321,10**6)
    print('All seven brackets have a unique simple root and two nonzero couplings.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Leave assertions enabled for certification.')
    main()
