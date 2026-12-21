"""Independent integer and matrix checks for the Collatz research note."""
from csv import DictReader
from collections import Counter
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form

def F(x):
    return (3*x+1)//2 if x&1 else x//2

def record(x,k):
    w=0
    for t in range(k):
        w+=(x&1)<<t
        x=F(x)
    return w

def offset(w,k):
    B=s=0
    for j in range(k):
        if w>>j&1:
            B=3*B+(1<<j)
            s+=1
    return s,B

def cross(n,X):
    # Directly compare the three predicates using arbitrary-size integers.
    x=n
    s=0
    a=b=None
    for j in range(1,2049):
        s+=x&1
        x=F(x)
        if a is None and 3**s < 1<<j:a=j
        if b is None and x<X:b=j
        if (3*X+1)**s < (1<<(j-1))*X**s:
            assert a<=b<=j
            return a,b,j
    raise ArithmeticError('step cap reached')

def smith(X,k,A,relaxed):
    S=[]
    for n in range(X,2*X):
        if cross(n,X)[2 if relaxed else 1]>k:S.append(record(n,k))
    B=sorted(set(range(k))-set(A))
    def index(w,J):
        return sum(((w>>p)&1)<<b for b,p in enumerate(J))
    M=Matrix.zeros(1<<len(A),1<<len(B))
    for w in S:
        M[index(w,A),index(w,B)]+=1
    D=smith_normal_form(M,domain=ZZ)
    return len(S),[abs(int(D[i,i])) for i in range(min(D.shape)) if D[i,i]]

def check_last_shell():
    # Generate all low-bit residues passing the relaxed test. Extend one bit
    # at a time, keeping x=F^j(r), s=s_j(r). No loop over the full shell.
    m=26
    X=1<<m
    k=377
    lo=[0]+[next(s for s in range(j+1) if (3*X+1)**s >= X**s<<(j-1)) for j in range(1,k+1)]
    p3=[3**j for j in range(m+2)]
    counts=[0]*(k+2)
    hits=[]
    def visit(r,x,j,s):
        if j==m:
            # The next input bit is 1 and all subsequent ones are zero.
            x+=p3[s]
            for i in range(m+1,k+1):
                s+=x&1
                x=F(x)
                if s<lo[i]:
                    counts[i]+=1
                    if i==k:hits.append(r+X)
                    return
            raise ArithmeticError('unexpected survivor')
        b=x&1
        if s+b>=lo[j+1]:visit(r,F(x),j+1,s+b)
        if s+1-b>=lo[j+1]:visit(r+(1<<j),F(x+p3[s]),j+1,s+1-b)
    visit(0,0,0,0)
    print('Penultimate survivors:',sorted(hits))
    assert len(hits)==3
    for n in hits:
        assert cross(n,X)[2]==k
        y=n
        for _ in range(k-1):y=F(y)
        assert y%2==0 and (record(n+(1<<(k-1)),k)^record(n,k))==1<<(k-1)
    for j in range(m,k+1):
        assert sum(counts[j+1:])==data[m,j][2]
    print('All relaxed ranks, m=26 and k>=26, independently checked by low-bit lifting.')

data={}
with open('depths.csv') as file:
    for row in DictReader(file):
        data[int(row['m']),int(row['k'])]=tuple(int(row[i]) for i in ('coefficient','shell','relaxed'))
with open('shells.csv') as file:
    for row in DictReader(file):
        m=int(row['m'])
        X=1<<m
        for idx,key in enumerate(['coefficient','shell','relaxed']):
            n=int(row[key+'_witness'])
            j=int(row[key+'_zero'])
            assert cross(n,X)[idx]==j and data[m,j][idx]==0 and data[m,j-1][idx]>0
        if m<=14:
            H=Counter(cross(n,X) for n in range(X,2*X))
            for j in range(int(row['relaxed_zero'])+1):
                assert data[m,j]==tuple(sum(v for w,v in H.items() if w[b]>j) for b in range(3))
print('All witnesses and all depths on shells m<=14 checked by exact integer powers.')
for k in range(1,14):
    V=set()
    for n in range(1<<k):
        w=record(n,k)
        V.add(w)
        s,B=offset(w,k)
        assert (-B*pow(3**s,-1,1<<k))%(1<<k)==n
    assert len(V)==1<<k
print('Parity bijection and inverse through k=13 verified.')
assert smith(256,10,[3,5,8,9],False)==(31,[1]*10+[2])
assert smith(256,9,[0,3,5,8],True)==(51,[1]*10+[2])
print('Both nontrivial Smith normal forms verified.')
for m in range(12,41):
    d=5
    M=m-d
    R=M//3
    profiles=set()
    for a in range((1<<d)+1,1<<(d+1),2):
        n=a*(1<<M)-1
        y=a*3**M-1
        profiles.add(record(y,d))
        assert record(n,M)==(1<<M)-1
        D=1
        b=y
        q=0
        for t in range(R+1):
            assert a*3**(M+q)-D==(1<<t)*b and D&1
            if b&1:
                D=3*D-(1<<t)
                q+=1
            b=F(b)
    assert profiles==set(range(0,1<<d,2))
print('Prefix parametrization and valuation identity checked.')
check_last_shell()
