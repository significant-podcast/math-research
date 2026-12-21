"""Finite certificates from the arithmetic Weil form. No zeros are inputs.

The implication for multiplicity uses the Stage IV theorem in the note.
All inequalities use Arb real balls, never machine floats.
"""
from flint import arb, arb_mat, ctx


def require(condition, what):
    if not condition:
        raise ArithmeticError(what)


def weights(upper):
    """Prime powers strictly below upper and the von Mangoldt weights."""
    isprime=bytearray([1])*upper
    terms=[]
    for p in range(2,upper):
        if not isprime[p]:
            continue
        if p*p<upper:
            isprime[p*p::p]=bytes(1+(upper-1-p*p)//p)
        d=p
        while d<upper:
            terms.append((d,arb(p).log()))
            d*=p
    return sorted(terms,reverse=True)


def first_row(n,L):
    """Return the translate spacing h and the first row of the Weil matrix."""
    h=arb(2).log()*L/n
    q=h.exp()
    c=1+arb.const_euler()
    C=(2*arb.pi()).log()
    J=[c+1-C-arb(2).log()]
    pending=weights(1<<L)
    print('von Mangoldt indices:',[int(d) for d,_ in reversed(pending)],flush=True)
    S,V=arb(0),arb(0)
    for j in range(1,n+1):
        t=h*j
        y=t.exp()
        # Use exact integers at the ramp breakpoints, including equality.
        while pending and pending[-1][0]**n<(1<<(L*j)):
            d,l=pending.pop()
            V+=l
            S+=l/d
        z=1/y
        corr=1-(1-z*z).log()/2-z.atanh()/z
        J.append(((S-t+c)*y-V-C+corr)/y.sqrt())
    require(not pending,'all prime powers consumed')
    return h,[(q+1)*J[i]-q.sqrt()*(J[abs(i-1)]+J[i+1]) for i in range(n)]


def coefficients(n,L):
    """Cosine coefficients of the leverage numerator, including box weight."""
    h,row=first_row(n,L)
    matrix=arb_mat(n,n,[row[abs(i-j)] for i in range(n) for j in range(n)])
    inverse=matrix.inv()
    r=[sum(inverse[i,i+k] for i in range(n-k)) for k in range(n)]
    r.extend([arb(0),arb(0)])
    q=h.exp()
    co=[((1+q)*r[k]-q.sqrt()*(r[abs(k-1)]+r[k+1]))*(1 if k==0 else 2)
        for k in range(n+1)]
    require(all(c.is_finite() and c.rad()<arb(1)/10**15 for c in co),'inverse accuracy')
    return h,co


def prove(n,L,height,level):
    print('cells',n,'support exponent',L,'height',height,'threshold',level,flush=True)
    h,co=coefficients(n,L)
    cutoff=arb(level)/1000
    curv=2*cutoff+sum(abs(c)*(k*h)**2 for k,c in enumerate(co))
    print('absolute second derivative <=',curv.upper().str(13),flush=True)
    def margin(y):
        phase=y*h
        return sum(c*(phase*k).cos() for k,c in enumerate(co))-cutoff*(arb(1)/4+y*y)
    # For an interval of length d the linear interpolant has error <= curv*d*d/8.
    # Bisect only when this enclosure is inconclusive. Endpoints are dyadic.
    stack=[(arb(0),arb(height),margin(arb(0)),margin(arb(height)),0)]
    count,maxdepth=0,0
    covered=arb(0)
    slack=arb(10)**20
    while stack:
        a,b,left,right,k=stack.pop()
        require(k<=26 and left>0 and right>0,'unable to certify threshold')
        g=left.min(right)-curv*(b-a)**2/8
        if g>0:
            covered+=b-a
            count+=1
            maxdepth=max(maxdepth,k)
            slack=slack.min(g)
        else:
            mid=(a+b)/2
            middle=margin(mid)
            stack.extend([(a,mid,left,middle,k+1),(mid,b,middle,right,k+1)])
    require(covered==height and slack>0,'whole interval')
    print('certified leaves',count,'max depth',maxdepth,'minimum slack lower bound',
          slack.lower().str(12),'covered',covered.str(9),flush=True)
    print('uniform order upper bound below',(1/cutoff).str(12),flush=True)


if __name__=='__main__':
    ctx.prec=180
    for args in [(64,1,28,540),(512,3,100,540),(512,5,200,504)]:
        prove(*args)
