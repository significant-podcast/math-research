"""Real-ball checks of the exact phase and its reflected mark.

We use off-line evaluations of xi to check the analytic identities. This
is the untruncated phase, distinct from the finite prime computation.
The second run uses xi squared as an exact test of a multiple root.
"""
from flint import arb, acb, acb_series, ctx


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def value(b,y):
    s=acb(arb(1)/2+b,y)
    return s*(s-1)/2*(-s*arb.pi().log()/2).exp()*(s/2).gamma()*s.zeta()


def jet(b,y):
    s=acb_series([acb(arb(1)/2+b,y),1])
    z=s*(s-1)/2*(-s*arb.pi().log()/2).exp()*(s/2).gamma()*s.zeta()
    require(not z[0].contains(0),'xi nonzero')
    k=z[1]/z[0]
    dk=2*z[2]/z[0]-k*k
    require(k.real>0,'positive phase speed')
    return k.real,b*dk.conjugate()/k.real


def sign(b,y,power):
    x=(value(b,y)**power).real
    if x>0:return 1
    if x<0:return -1
    raise ArithmeticError('increase precision to decide sign')


def isolate(b,a,c,power):
    s=sign(b,a,power)
    require(s==-sign(b,c,power),'sign bracket')
    for _ in range(82):
        mid=(a+c)/2
        if sign(b,mid,power)==s:
            a=mid
        else:
            c=mid
    # Each Poisson summand is bounded on the interval by (1+radius/b)^2
    # times the central value. A phase increment < pi rules out two roots.
    mid=(a+c)/2
    speed,_=jet(b,mid)
    require(power*(c-a)*speed*(1+(c-a)/(2*b))**2<arb.pi(),'uniqueness')
    interval=arb(mid,(c-a)/2)
    _,mark=jet(b,interval)
    return mid,interval,mark


def run():
    ctx.prec=190
    ctx.cap=3
    for k in (4,6,8,10,12):
        b=arb(1)/(1<<k)
        # Find a sign change by integer scans. No tabulated ordinate is used.
        j=0
        while sign(b,arb(j),1)==sign(b,arb(j+1),1):
            j+=1
            require(j<=100,'no crossing in scan')
        mid,center,single=isolate(b,arb(j),arb(j+1),1)
        _,left,vleft=isolate(b,mid-2*b,mid,2)
        _,right,vright=isolate(b,mid,mid+2*b,2)
        require(left<center and center<right,'ordering')
        # At a zero of Re xi the squared phase is negative real.
        # Near a double zero the two different marks approach +i and -i.
        half=(right-left)/(2*b)
        det=abs(vleft-vright)**2
        print('b = 1 /',1<<k,'integer bracket',j,j+1)
        print('xi center',center.str(16),'mark',single.str(9))
        print('xi^2 locations',left.str(16),right.str(16))
        print('marks',vleft.str(10),vright.str(10))
        print('half separation / b',half.str(12),'Gram determinant',det.str(12))
        require(abs(half-1)<3*b*b and det>arb(399)/100,'phase check')


if __name__=='__main__':
    run()
