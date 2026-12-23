"""Certify positive real cross-spectrum gaps for s=1/8. Python >= 3.10.

Run python gaps.py [integer cutoff, default 8000]. Keep assertions enabled.
Uses Python integer and Fraction arithmetic only, no numerical root guesses.
All reported decimal brackets are rounded outwards. The two root sequences
are independently isolated up to the stated endpoints, with G extended
past the elastic cutoff. Comparisons against all subsequent G zeros use
the cutoff margin.

The trig and elementary interval routines are adapted from enclose.py in
the preceding note Overlap-bounds.
"""
from fractions import Fraction as Q
from math import factorial, isqrt
from sys import argv

S = 10**38

class I:
    """Closed interval. Integer endpoints store units of 1/S."""
    __slots__ = ('l','h')

    def __init__(self,l,h):
        assert l <= h
        self.l,self.h = l,h

    def __neg__(self):
        return I(-self.h,-self.l)

    def __add__(self,v):
        if type(v) is int:
            return I(self.l+S*v,self.h+S*v)
        return I(self.l+v.l,self.h+v.h)

    __radd__ = __add__

    def __sub__(self,v):
        return self+(-v)

    def __rsub__(self,v):
        return (-self)+v

    def __mul__(self,v):
        if type(v) is int:
            return I(self.l*v,self.h*v) if v>=0 else (-self)*(-v)
        a,b,c,d = self.l*v.l,self.l*v.h,self.h*v.l,self.h*v.h
        return I(min(a,b,c,d)//S,-(-max(a,b,c,d)//S))

    __rmul__ = __mul__

    def __truediv__(self,n):
        assert type(n) is int and n>0
        return I(self.l//n,-(-self.h//n))

    def inv(self):
        assert self.l>0
        return I(S*S//self.h,-(-S*S//self.l))

    def sign(self):
        return 1 if self.l>0 else -1 if self.h<0 else 0

def constant(r):
    return I(r*S//1,-(-r*S//1))

def root(r):
    a = isqrt(r*S*S//1)
    return I(a,a+1)

def atan_recip(k):
    w = sum(Q((-1)**n,(2*n+1)*k**(2*n+1)) for n in range(36))
    return I(constant(w).l,constant(w+Q(1,73*k**73)).h)

# Machin's identity and the alternating series give an enclosure.
halfpi = 8*atan_recip(5)-2*atan_recip(239)
il,it,one = root(Q(5,12)),root(Q(1,8)),I(S,S)
il2,it2 = constant(Q(12,5)),constant(Q(8))
alpha,beta = il.inv(),it.inv()

def coefficients(parity):
    # On |r| <= 1, both point series remainders are below 1/S.
    assert factorial(36)>S
    return [constant(Q((-1)**i,factorial(2*i+parity))) for i in range(18)]

sn,cs = coefficients(1),coefficients(0)

def trig(x):
    # Reduce the midpoint by the nearest multiple of pi/2. Any integer
    # works provided the residual bound in the assertion holds.
    m = (x.l+x.h)//2
    n = (m+halfpi.l//2)//halfpi.l
    r = I(m,m)-n*halfpi
    assert -S<=r.l<=r.h<=S
    rr = r*r
    s,c = sn[-1],cs[-1]
    for j in range(16,-1,-1):
        s,c = s*rr+sn[j],c*rr+cs[j]
    s,c = s*r+I(-1,1),c+I(-1,1)
    s,c = ((s,c),(c,-s),(-s,-c),(-c,s))[n%4]
    # Extend to the whole argument interval by the addition formulas.
    h = x.h-m
    sin_delta,cos_delta = I(-h,h),I(S-h*h//(2*S)-1,S)
    return s*cos_delta+c*sin_delta,c*cos_delta-s*sin_delta

def bessel(x,ic,q):
    # Elementary expression for (w*j_2(x),x*j_2'(x)).
    s,c = trig(x)
    z = ic*q
    h = 3*z*z
    return ic*((h-1)*s-3*z*c), (4-3*h)*z*s+(3*h-1)*c


def low():
    """Prove that neither function has any positive zero on (0,4/5].

    Let Y=x^2, Q_a(Y)=15*j2(sqrt(a)*x)/(a*Y) and W_a the corresponding
    normalization of w(sqrt(a)*x)=sqrt(a)*x*j2'(sqrt(a)*x). The columns
    scale by a*Y/15, and each normalized determinant has zero constant.
    After dividing by Y, control the rest by a uniform Taylor bound.
    """
    from math import comb
    N = 24
    M = Q(16,25)
    def lin(*pairs):
        return [sum(c*P[i] for c,P in pairs if i<len(P))
                for i in range(max(len(P) for c,P in pairs))]
    def prod(P,R):
        T = [Q(0)]*(len(P)+len(R)-1)
        for i,p in enumerate(P):
            for j,r in enumerate(R):
                T[i+j] += p*r
        return T
    def series(a):
        q = [Q(1)]
        for n in range(1,N):
            q.append(-a*q[-1]/(2*n*(2*n+5)))
        c = [(2*n+1)*t for n,t in enumerate(q)]  # normalized C=w-q
        return q,c
    L,D = series(Q(12,5))
    T,E = series(Q(8))
    A,H = series(Q(1))
    u = [1,-1]   # 1-Y
    l = lin((8,prod(u,L)),(-4,D))
    t = lin((8,prod(u,T)),(-2,E))
    F = lin((1,prod(l,t)),(-24,prod(D,E)))
    G = lin((1,prod(E,lin((3,A),(1,H)))),(-4,prod(u,prod(T,A))))
    # For each normalized q and C at Y <= M, the nth term is bounded by
    # B_n=(2n+1)*(2M)^n/(n!)^2. Beyond the cut the ratios are <1/2.
    # For the tail divided by Y use 2*B_N/M, since Y^(n-1)<=M^(n-1).
    B = lambda n: (2*n+1)*(2*M)**n/factorial(n)**2
    assert 2*B(N+1)<B(N)
    tail = 2*B(N)/M
    norm = sum(B(n) for n in range(N))+M*tail
    # Each true and truncated product of two entries differs by <=
    # 2*norm*tail*Y. The absolute weights for F are <=12*10+24=144,
    # and for G <=4+4=8. Here |1-Y|<=1.
    for name,P,weight in [('F',F,144),('G',G,8)]:
        assert P[0]==0
        deg = len(P)-2
        # Convert P(Y)/Y to Bernstein form in Y/M. Its values lie in
        # the convex hull of these coefficients on the whole interval.
        co = [sum(P[j+1]*M**j*Q(comb(i,j),comb(deg,j))
                  for j in range(i+1)) for i in range(deg+1)]
        err = 2*weight*norm*tail
        assert min(co)>err or max(co)<-err, name
        print(name,'has no zeros on (0, 4/5].',flush=True)


def value(w,kind,derivative=True):
    """F/(64*x^2) or G and, if requested, its first derivative.

    Here w is x. For an argument c*x store L=x*j2(c*x), d=w(c*x).
    Then L'=d+L/x and d'=(6/x^2-c^2)L-d/x.
    """
    q = w.inv()
    u = q*q
    T,e = bessel(beta*w,it,q)
    C = e-q*T
    if derivative:
        T1 = e+q*T
        e1 = (6*u-it2)*T-q*e
        C1 = e1+u*T-q*T1
    if kind=='F':
        L,d = bessel(alpha*w,il,q)
        R,D = (3*u/2-1)*L-q*d/2,3*q*C/2
        B,H = q*(d-q*L)/4,(5*u/4-1)*T-q*e/4
        F = R*H-B*D
        if not derivative:
            return F
        L1 = d+q*L
        d1 = (6*u-il2)*L-q*d
        R1 = (3*u/2-1)*L1-3*q*u*L+(u*d-q*d1)/2
        D1 = 3*(q*C1-u*C)/2
        B1 = (q*d1-u*d+2*q*u*L-u*L1)/4
        H1 = (5*u/4-1)*T1-5*q*u*T/2+(u*e-q*e1)/4
        return F, R1*H+R*H1-B1*D-B*D1
    assert kind=='G'
    a,g = bessel(w,one,q)
    J = 2*q*a+g
    G = C*J+4*(1-u)*T*a
    if not derivative:
        return G
    a1,g1 = g+q*a,(6*u-1)*a-q*g
    J1 = 2*(q*a1-u*a)+g1
    return G, C1*J+C*J1+8*q*u*T*a+4*(1-u)*(T1*a+T*a1)


def roots(kind,stop):
    """Every accepted interval contains precisely one simple root."""
    out=[]
    seen=depth=0
    def sign(x):
        d=value(I(x,x),kind,False).sign()
        assert d, ('indeterminate endpoint',kind,x)
        return d
    # Quarter-unit boxes after a shorter initial box.
    for i in range(3,4*stop):
        todo=[(max(4*S//5,i*S//4),(i+1)*S//4,0)]
        while todo:
            a,b,k=todo.pop()
            seen+=1
            depth=max(depth,k)
            v,d=value(I(a,b),kind)
            if v.sign():
                continue
            if d.sign():
                left,right=sign(a),sign(b)
                if left!=right:
                    assert right==d.sign()
                    out.append(I(a,b))
                continue
            m=(a+b)//2
            assert a<m<b and k<70, ('unresolved interval',kind,a,b)
            todo.extend(((m,b,k+1),(a,m,k+1)))
    assert all(a.h<=b.l for a,b in zip(out,out[1:]))
    print(kind,'through',stop,'simple positive roots',len(out),
          'tests',seen,'depth',depth,flush=True)
    return out


def refine(X,kind,width):
    """Contract a known unique root by the mean value theorem.

    The exact root lies in m - f(m)/f'(X). When this improves too little,
    bisect, using the sign at the midpoint and the known derivative sign.
    """
    for _ in range(90):
        if X.h-X.l<=width:
            return X
        m=(X.h+X.l)//2
        _,D=value(X,kind)
        t=value(I(m,m),kind,False)
        c=D.sign()
        assert c
        N=I(m,m)-(c*t)*(c*D).inv()
        Y=I(max(N.l,X.l),min(N.h,X.h))
        if 2*(Y.h-Y.l)<=X.h-X.l:
            X=Y
        else:
            assert t.sign()
            X=I(X.l,m) if t.sign()==c else I(m,X.h)
    raise ArithmeticError('failure to contract')


def absolute(X):
    if X.sign():
        return X.sign()*X
    return I(0,max(X.h,-X.l))


def bracket(X,places=19):
    z=10**places
    def fmt(a):
        return ('-' if a<0 else '')+str(abs(a)//z)+'.'+str(abs(a)%z).zfill(places)
    return '['+fmt(X.l*z//S)+', '+fmt(-(-X.h*z//S))+']'


def ratio(X):
    """Absolute surface ratio |U/V|=|1+4(x^2-1)q(beta*x)/C(beta*x)|."""
    T,e=bessel(beta*X,it,X.inv())
    C=e-X.inv()*T
    return absolute(C+4*(X-X.inv())*T)*absolute(C).inv()


def main(stop):
    from bisect import bisect_left,bisect_right
    assert stop>=6000
    low()
    F=roots('F',stop)
    G=roots('G',stop+2)
    # Any G zero to the right of stop+2 has gap >2 and scaled gap >1.6.
    # Keep every pair that might have d<=1/10000 or x*d<=1/8. Here
    # d is the absolute frequency gap, x is the elastic frequency.
    d0=S//10000
    z0=S//8
    gl=[x.l for x in G]
    gh=[x.h for x in G]
    records=[]
    for j,X in enumerate(F):
        r=max(d0,-(-z0*S//X.l))
        for k in range(bisect_left(gh,X.l-r),bisect_right(gl,X.h+r)):
            records.append((j,k))
    print('Candidate pairs before contraction',len(records),flush=True)
    for power in (2,5,10,26):
        width=S//10**power
        keep=[]
        for j,k in records:
            F[j]=X=refine(F[j],'F',width)
            G[k]=Y=refine(G[k],'G',width)
            d=absolute(X-Y)
            z=X*d
            if d.l<=d0 or z.l<=z0:
                keep.append((j,k))
        records=keep
    rows=[]
    for j,k in records:
        X,Y=F[j],G[k]
        d=absolute(X-Y)
        z=X*d
        assert d.l>0 and (d.h<d0 or d.l>d0) and (z.h<z0 or z.l>z0)
        print('j',j+1,'k',k+1,'x',bracket(X),'g',bracket(Y))
        print(' gap',bracket(d),'x*gap',bracket(z))
        v=ratio(X)
        print(' |U/V|',bracket(v,10))
        if z.h<z0:
            assert v.l>S
        rows.append((d,z,j+1,k+1))
    for i,limit in enumerate([d0,z0]):
        ans=sorted(rows,key=lambda t:t[i].l)
        assert ans[0][i].h<limit
        assert all(ans[0][i].h<p[i].l for p in ans[1:])
        print('Unique minimum',('gap','x*gap')[i],bracket(ans[0][i]),
              'j',ans[0][2],'k',ans[0][3])
        print('Count strictly below',('1/10000','1/8')[i],
              sum(t[i].h<limit for t in rows))
    print('All modes with |U/V|<=1 satisfy x*gap>1/8 in this range.')
    if stop==8000:
        assert len(F)==11145


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled.')
    main(int(argv[1]) if len(argv)>1 else 8000)
