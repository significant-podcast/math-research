"""Outward interval tests for the sphere. No point root estimates."""
from fractions import Fraction as Q


import gaps, physical, target
from gaps import S, bessel, beta, it, value, absolute, bracket
if not __debug__: raise RuntimeError("Enable assertions.")

def rec(X,tag,n):
    h=X.inv()
    T,e=bessel(beta*X,it,h)
    V=e-h*T
    U=V+4*(X-h)*T
    norm=U*U+6*V*V-(9*(U-3*V)*(U-3*V)/10+3*V*V)*h*h
    assert norm.l>0
    W=(U+3*V)*(U+3*V)*norm.inv()/8
    G=absolute(value(X,'G',False))
    assert G.l>0 and W.l>0
    lo,hi=Q(X.l,S),Q(X.h,S)
    # gamma = 9 G^2 / (2 x^4 norm). Use exact fractions to avoid underflow.
    gl=Q(9*G.l**2,2*S*norm.h)/hi**4
    gh=Q(9*G.h**2,2*S*norm.l)/lo**4
    return gl,gh,100*gl*lo**8,100*gh*hi**8,X,W,tag,n

def fmt(a,b,k=13):
    n=len(str(a.numerator))-len(str(a.denominator))
    while Q(10)**n>a:n-=1
    z=Q(10)**(k-n)
    def dec(v):return str(v//10**k)+'.'+str(v%10**k).zfill(k)
    return '['+dec(a*z//1)+', '+dec(-(-b*z//1))+'] e'+str(n)

def show(row):
    gl,gh,ql,qh,X,W,tag,n=row
    # log 2 = 2 atanh(1/3); first omitted term times 9/8 bounds the tail.
    l2=2*sum(Q(1,(2*i+1)*3**(2*i+1)) for i in range(40))
    u2=l2+Q(9,4*81*3**81)
    print(tag,n,'x',bracket(X,16),'W',bracket(W,16))
    print(' x^8 b^2',fmt(ql,qh,18),'gamma',fmt(gl,gh),'half time',fmt(l2/(2*gh),u2/(2*gl)))

def main():
    ns=target.sweep(target.MAX_N)
    pairs=physical.main(ns)
    print('High roots',len(pairs))
    rows=[rec(X,tag,n) for X,tag,n in pairs]
    print('High candidates by rate')
    for row in sorted(rows)[:4]:show(row)
    print('High candidates by scaled coupling')
    for row in sorted(rows,key=lambda z:z[2])[:2]:show(row)
    cut=Q(3000**2,100*physical.HI**8)
    print('Lower bound for gamma outside high windows',fmt(cut,cut))
    gaps.low()
    boxes=gaps.roots('F',8000)
    assert len(boxes)==11145
    rows+=[rec(gaps.refine(X,'F',S//10**21),'mode',n) for n,X in enumerate(boxes,1)]
    for field,cutoff in [(2,Q(3000**2)),(0,cut)]:
        sr=sorted(rows,key=lambda z:z[field])
        print('Best scaled' if field else 'Best absolute')
        for row in sr[:2]:show(row)
        assert sr[0][field+1]<min(z[field] for z in sr[1:])
        assert sr[0][field+1]<cutoff
    print('Verified')
if __name__=='__main__':main()
