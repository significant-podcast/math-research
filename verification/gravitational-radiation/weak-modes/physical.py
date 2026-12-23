"""High-frequency mode verification from signed-phase candidates and Pell reduction.

Receives the coarse indices from target.py via lifetimes.py.
"""
from target import MAX_N, S, PI, I, it, il, Q, value, absolute, refine, bracket, ratio
LO=8000
HI=40_000_000_000

def roots(X,kind):
    # Every accepted interval has a simple unique root. A rejected box
    # has no root, by strict sign or derivative and endpoint signs.
    todo=[(X,0)]
    result=[]
    while todo:
        W,d=todo.pop()
        v,a=value(W,kind)
        if v.sign(): continue
        if a.sign():
            left,right=[value(I(t,t),kind,False).sign() for t in [W.l,W.h]]
            assert left and right
            if left!=right:
                assert right==a.sign()
                result.append(refine(W,kind,S//10**23))
            continue
        m=(W.l+W.h)//2
        assert W.l<m<W.h and d<80
        todo.extend([(I(W.l,m),d+1),(I(m,W.h),d+1)])
    return result

def transverse():
    # Positive m,h with odd h and |m^2-2h^2|<=114. For m>=40 we have
    # 2m/3<h<3m/4, so (3m-4h,3h-2m) has strictly positive coordinates
    # and first coordinate <m. Reduction preserves norm and h parity.
    # At m<40, h^2 <= (39^2+114)/2 < 30^2.
    out=set()
    for m0 in range(1,40):
        for h0 in range(1,30,2):
            if abs(m0*m0-2*h0*h0)>114: continue
            m,h=m0,h0
            while m<=HI:
                if m>=7000:
                    out.add(m)
                m,h=3*m+4*h,2*m+3*h
    return sorted(out)

def main(indices):
    a,b=PI*il,PI*it
    assert a.l*MAX_N>(HI+1)*S and b.l*HI>(HI+1)*S and 7000*b.h<(LO-1)*S
    records=[]
    for tag,nums,step in [('L',indices,a),('T',transverse(),b)]:
        print(tag,'index candidates before trimming',len(nums))
        kept=0
        for n in nums:
            C=n*step
            if C.h<(LO-1)*S or C.l>(HI+1)*S: continue
            rad=10*C.inv().h
            kept+=1
            records.append((C.l-rad,C.h+rad,tag,n))
        print(tag,'windows retained',kept)
    records.sort()
    assert all(a[1]<b[0] for a,b in zip(records,records[1:]))
    print('Total disjoint windows',len(records))
    rows=[]
    for a,b,tag,n in records:
        box=I(a,b)
        f=roots(box,'F')
        for X in f:
            assert X.h<LO*S or X.l>LO*S
            assert X.h<HI*S or X.l>HI*S
            if X.h<LO*S or X.l>HI*S: continue
            rows.append((X,tag,n))
    return rows
