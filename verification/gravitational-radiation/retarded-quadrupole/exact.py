"""Exact local radial arithmetic, independent of the integration at infinity.
Logs are polynomials in t=log(rho) with symbolic coefficients. The free regular
coefficients at positive mass order are left undetermined.
"""
import sympy as s
from collections import defaultdict
from pathlib import Path
import ast
from math import factorial
t=s.Symbol('t', real=True)
# Read rational coefficients exactly, without evaluating Python divisions as floats.
src=Path(__file__).with_name('radial.py').read_text()
data={i.targets[0].id:ast.get_source_segment(src,i.value) for i in ast.parse(src).body
      if isinstance(i,ast.Assign) and isinstance(i.targets[0],ast.Name) and i.targets[0].id in ['ells','den','terms']}
ell,den,terms=[s.sympify(data[k]) for k in ['ells','den','terms']]
R=s.Rational
zero=s.S.Zero
def D(f,k=1):
    return s.diff(f,t,k) if f else zero
def inv(f,p):
    # (partial_t+p)^(-1) on polynomials. Set the resonance constant to zero.
    if not f: return zero
    if p==0: return s.integrate(f,t)
    return s.expand((f-inv(D(f),p))/p)
def particular(f,l,p):
    return inv(inv(s.expand(f),p-l),p+l+1)
def wr(X,i,l,n,p,deriv=False):
    # Wronskian coefficient at rho^0, including ALL powers of t.
    value=zero
    a=1
    for k in range(1+(-l-1-p)//2):
        j=l+2*k
        h=X[n,-j-1,i]
        value+=a*((2*j+1)*h-D(h))/(2*l+1)
        a=R(a,2*(k+1)*(2*l+2*k+3))
    return s.expand(value)
def physical(N):
    # Order n, power p, angular component i. A power p can be lowered by
    # at most one per remaining mass insertion.
    X=defaultdict(lambda:zero)
    tables=[[] for i in range(7)]
    for i,j,a,b,c in terms:
        if a!=0 or b!=0: tables[i].append((j,a,b,c))
    for n in range(N+1):
        for p in range(-5-n,N-n):
            for i in (0,2,3,6,5,1,4):
                l=ell[i]
                rhs=zero
                for j,a,b,c in tables[i]:
                    if a>n: continue
                    k=p+a-b
                    h=X[n-a,k,j%7]
                    if h: rhs+=c*(h if j<7 else k*h+D(h))
                for a in range(1,min(n+1,len(den))):
                    k=p+a
                    h=X[n-a,k,i]
                    if h: rhs-=den[a]*(k*k*h+2*k*D(h)+D(h,2))
                v=particular(rhs,l,p)
                X[n,p,i]=v
                if p==l:
                    if n:
                        X[n,p,i]+=s.Symbol('p%d_%d'%(n,i))
                    else:
                        # Flat retarded canonical solution.
                        X[n,p,i]+={0:R(2,15),1:R(-2,3),4:2}.get(i,0)
                if p!=-l-1: continue
                if i in (0,2,3,6):
                    target=-6 if (n,i)==(0,0) else 0
                    X[n,p,i]+=target-wr(X,i,l,n,-5-n).subs(t,0)
                else:
                    def row(j,k):
                        F=X[n,p,j]
                        return (p+k)*F+D(F)
                    if i==5:
                        div=X[n,p-1,2]+row(3,-2)+row(5,-2)/3+R(4,7)*row(6,5)
                        slope=R(-5,3)
                    elif i==1:
                        div=X[n,p-1,0]+row(1,-1)+R(3,5)*row(2,4)
                        slope=-3
                    else:
                        div=X[n,p-1,1]+R(2,5)*row(3,3)+row(4,0)+R(7,15)*row(5,3)
                        slope=-1
                    X[n,p,i]-=s.expand(div).subs(t,0)/slope
    return s.Matrix([[wr(X,i,ell[i],n,-5-n) for i in (0,3,2,6)] for n in range(N+1)])
def bg(a):
    return -sum(s.binomial(3,i) for i in range(min(a,3)+1))
def gauge(N,j):
    # A residual harmonic coordinate solves the scalar Schwarzschild wave
    # equation. j=0,1,2 has orbital degree 2,1,3 respectively. Set its
    # singular amplitude to one, with arbitrary regular part above flat order.
    l=(2,1,3)[j]
    X=defaultdict(lambda:zero)
    Z=defaultdict(lambda:zero)
    for n in range(N+1):
        for p in range(-l-1-n,N-n+1):
            f=X[n-2,p+2]
            rhs=(p+2)*(p+1)*f+(2*p+3)*D(f)+D(f,2)
            rhs-=sum(bg(a)*X[n-a,p-2+a] for a in range(n+1))
            X[n,p]=particular(rhs,l,p)
            if p==-l-1 and n==0: X[n,p]+=1
            if p==l:
                X[n,p]+=s.Symbol('x%d_%d'%(j,n)) if n else (-1)**(l+1)/(
                    s.factorial2(2*l+1)*s.factorial2(2*l-1))
    # Lie derivative of the contravariant metric density. Only four rows
    # contribute to the canonical normalization.
    for (n,p),h in list(X.items()):
        if not h: continue
        u,v,w=[h if j==i else zero for i in range(3)]
        Dr=lambda a:p*a+D(a)
        V=v+R(3,5)*w
        L=Dr(v)-v+R(3,5)*(Dr(w)+4*w)
        for a in range(N+1-n):
            Z[n+a,p-1-a,0]+=bg(a)*(L-a*V)
            Z[n+a,p-a,0]-=bg(a)*u
            Z[n+a,p-a,2]-=bg(a)*w
        Z[n,p-1,2]+=2*u-Dr(u)
        Z[n+2,p-3,2]+=Dr(u)
        Z[n,p,3]+=u
        Z[n,p-1,3]+=L/3
        Z[n+2,p-2,3]-=u/3
        Z[n+2,p-3,3]+=(2*V-L+2*Dr(V))/3
        Z[n,p-1,6]-=2*(Dr(w)-3*w)
        Z[n+2,p-2,6]-=u
        Z[n+2,p-3,6]+=4*V-2*w-L+2*Dr(w)
    return s.Matrix([[wr(Z,i,ell[i],n,-5-n) for i in (0,3,2,6)] for n in range(N+1)])
def match(N):
    P=physical(N)
    print('Physical column, transposed by order',P,flush=True)
    # For each scale t, the row w annihilates all pure-gauge columns and
    # is normalized by w.(-6,0,0,0)=1, so H(t)/H(0)=1/(w.P).
    K=N-2
    assert P[1,:]==s.zeros(1,4)
    G=[gauge(K,j) for j in range(3)]
    matrices=[s.Matrix.hstack(P[0,:].T if n==0 else s.zeros(4,1),
                            *(g[n,:].T for g in G)) for n in range(K+1)]
    inv0=matrices[0].inv()
    W=[inv0[0,:]]
    for n in range(1,K+1):
        W.append((-sum((W[n-i]*matrices[i] for i in range(1,n+1)),s.zeros(1,4))*inv0).applyfunc(s.expand))
    vals=[s.S.One,zero]
    out=[zero,zero]
    for n in range(2,N+1):
        vals.append(s.expand(sum(W[i].dot(P[n-i,:]) for i in range(n-1))))
        out.append(s.expand(-vals[n]-sum(i*out[i]*vals[n-i] for i in range(1,n))/n))
    print('log H(t)-log H(0) by order',out)
    return out
if __name__=='__main__':
    import sys
    match(int(sys.argv[1]) if len(sys.argv)>1 else 5)
