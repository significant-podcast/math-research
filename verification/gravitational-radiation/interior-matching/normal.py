"""Exact construction of the two by two normal form in the note.

All rectangles of Taylor coefficients are downward closed. The recursion
uses no values beyond the chosen rectangle, including at resonances.
"""
from fractions import Fraction as F

def mul(a,b):
    return tuple(a[2*i]*b[j]+a[2*i+1]*b[2+j] for i in (0,1) for j in (0,1))

def plus(*args):
    return tuple(sum(v) for v in zip(*args))

def minus(a):
    return tuple(-c for c in a)

def coeff(num,den,n):
    a=[]
    for k in range(n+1):
        a.append((F(num[k] if k<len(num) else 0)-
                    sum(den[j]*a[k-j] for j in range(1,min(k+1,len(den)))))/den[0])
    return a

def normal(mx=10,mw=12):
    zero=(F(0),)*4
    E=(F(1),F(0),F(0),F(1))
    S=(F(1),F(1),F(0),F(5))
    Si=(F(1),-F(1,5),F(0),F(1,5))
    assert mul(S,Si)==E
    P=coeff([0,2],[1,-2],mw)
    U=coeff([24,24,36,18],[4,4,-15,-18],mw)
    Q=[6*(j==0)-2*P[j]-U[j] for j in range(mw+1)]
    f2=coeff([1],[1,-4,4],mw)
    G=coeff([2,6,0,-12],[2,3],mw)
    B={}
    for n in range(mw+1):
        for m in (0,2):
            b=(F(0),F(0),-Q[n],-P[n]) if not m else (F(0),F(0),f2[n],F(0))
            if b!=zero:
                B[m,n]=mul(mul(Si,b),S)
    # D K - [diag(0,5),K] + R = B + B K - K R
    K={}
    R={}
    for m in range(0,mx+1,2):
        for n in range(mw+1):
            val=B.get((m,n),zero)
            for (i,j),b in B.items():
                if i<=m and j<=n:
                    val=plus(val,mul(b,K[(m-i,n-j)]))
            for (i,j),b in R.items():
                if i<=m and j<=n:
                    val=plus(val,minus(mul(K[(m-i,n-j)],b)))
            out=[F(0)]*4
            rem=[F(0)]*4
            for idx,delta in enumerate([0,-5,5,0]):
                if m-n!=delta:
                    out[idx]=val[idx]/(m-n-delta)
                else:
                    rem[idx]=val[idx]
                    if (m,n,idx)==(0,5,1):
                        out[idx]=G[5]
            K[m,n]=tuple(out)
            if tuple(rem)!=zero:
                R[m,n]=tuple(rem)
            assert rem[0]+rem[3]==0
    for n in range(mw+1):
        assert sum(K[0,n][i] for i in [1,3])+(n==0)==G[n]
    assert (0,5) not in R
    d2,d4,d6=[R[n,n][0] for n in [2,4,6]]
    b2,c0=R[2,7][1],R[6,1][2]
    print("d_2, d_4, d_6 =",d2,d4,d6)
    print("b_2, c_0 =",b2,c0)
    assert [d2,d4,d6]==[-F(214,105),F(3390466,1157625),-F(1512394771238,140390971875)]
    assert b2==-F(128,5) and c0==F(4,45)
    a=-d2
    sig6=-d6+b2*c0/(2*a)
    print("positive exponent at q^6 =",sig6)
    assert sig6==F(153440219802466,15021833990625)
    # Compare the eigen-exponent to Cipriani et al. arXiv:2602.08833, Eq. (178).
    # A small rectangular enlargement also obtains b_1 at q^6 and c_1 at q^4.
    d={i:R[i,i][0] for i in range(2,11,2)}
    b={i:R[i,i+5][1] for i in (2,4,6)}
    c={i:R[i+6,i+1][2] for i in (0,2,4)}
    sigma={2:a}
    for n in (4,6,8,10):
        t=sum(v*d.get(n+2-i,0) for i,v in d.items())
        t+=sum(v*c.get(n-4-i,0) for i,v in b.items())
        t-=sum(v*sigma.get(n+2-i,0) for i,v in sigma.items())
        sigma[n]=t/(2*a)
    assert sigma[4]==-d4 and sigma[6]==sig6
    assert sigma[8]==-F(71638806585865707261481,1520451676706008921875)
    assert sigma[10]==F(270360664939833821554899493653643,1099244369724415858768042968750)
    print("eigen-exponent through q^10 matches Eq. (178) exactly")
    # Ordered pairs (constant, coefficient of lambda/M^5).
    eps=(-d6-sig6,18*c0)
    seventh=tuple(-a*t/2 for t in eps)
    eighth=tuple(a*t for t in eps)
    assert seventh==(F(-128,225),-F(856,525))
    assert eighth==(F(256,225),F(1712,525))
    print("defect at q^6 =",*(str(v) for v in eps))
    print("seventh single log =",*(str(v) for v in seventh))
    print("eighth double log =",*(str(v) for v in eighth))
    print("first coefficients for each degree m in L, constant and Lambda")
    for m in range(2,7):
        print("m =",m,"power =",4+2*m,*(str(v) for v in eighth))
        eighth=tuple(v*2*a/(m+1) for v in eighth)
if __name__=="__main__":
    normal()
