"""Dynamic tidal response of the specified elastic sphere.

Inputs are Laplace p = zR and P = p^2.  This program evaluates the
coefficient of C at fixed p.  Use p=1j*omega for a real frequency.
Taylor summation with arbitrary precision is intended for moderate |p|.
The integration-by-parts version in the note evaluates the same function.
"""
from functools import lru_cache
import mpmath as mp

def moduli():
    return mp.mpf(1)/4, mp.mpf(1)/8

@lru_cache(maxsize=14)
def coefficients(n, digits):
    """Entire Taylor series, including moments of D, in P."""
    with mp.workdps(digits):
        h=[mp.mpf(1)]
        for j in range(1,n):
            h.append(h[-1]/(2*j*(2*j+5)))
        b=[(2*j+3)*x/6 for j,x in enumerate(h)]
        c=[((2*j+3)*y-x/2)/2 for j,(x,y) in enumerate(zip(h,b))]
        D=[mp.fsum(h[j]*h[m-j]+8*(b[j]*b[m-j]+c[j]*c[m-j])
                   for j in range(m+1))/5 for m in range(n)]
        bulk=[x/(2*j+3) for j,x in enumerate(D)]
        contrast=[3*x/((2*j+2)*(2*j+3)*(2*j+5)) for j,x in enumerate(D)]
        return (h,b,bulk,contrast)

def columns(P,n=85):
    """Surface displacements and tractions for scalar and poloidal modes."""
    k,s=moduli()
    h=coefficients(n,mp.mp.dps)[0]
    def col(inv,transverse):
        Z=mp.mpf(0)
        a=[Z]*4
        for j in reversed(range(n)):
            d=2*j+2
            u,v=(6,d+1) if transverse else (d,1)
            r=(k-2*s/3)*((d+1)*u-6*v)+2*s*(d-1)*u
            t=s*(u+(d-2)*v)
            a=[old*P*inv+h[j]*x for old,x in zip(a,(u,v,r,t))]
        return a
    return col(1/(k+4*s/3),False),col(1/s,True)

def evaluate(p,n=85):
    """Return F, e^p H_flat, det D. The first two are regular at zero."""
    p=mp.mpmathify(p)
    P=p*p
    if P==0:
        return mp.mpf(309)/826,mp.mpf(1),mp.mpf(59)/140
    h,j,bulk,contrast=coefficients(n,mp.mp.dps)
    H,J,I,B=[mp.polyval(x[::-1],P) for x in (h,j,bulk,contrast)]
    _,s=moduli()
    L,T=columns(P,n)
    det=L[2]*T[3]-T[2]*L[3]
    def compliance(u,v):
        a=(T[3]*u-T[2]*v)/det
        b=(L[2]*v-L[3]*u)/det
        return H*(a*L[0]+b*T[0])+6*J*(a*L[1]+b*T[1])
    F=(4*P*B-12*s*I+16*s*s*compliance(H,J)/5)/P**2
    command=4*s*(H+3*J-2*s*compliance(1,mp.mpf(1)/2))/P
    return F,command,det/P

def front(p):
    """Bessel closed forms and Gauss-type quadrature, positive real p."""
    p=mp.mpf(p)
    k,s=moduli()
    def hjl(x):
        if abs(x)<mp.mpf('0.1'):
            h,j=coefficients(28,mp.mp.dps)[:2]
            l=[((2*i+3)*b-a/2)/2 for i,(a,b) in enumerate(zip(h,j))]
            return [mp.polyval(v[::-1],x*x) for v in [h,j,l]]
        h=15*((x*x+3)*mp.sinh(x)-3*x*mp.cosh(x))/x**5
        j=(15*(x*mp.cosh(x)-mp.sinh(x))/x**3-2*h)/6
        l=((x*x+6)*h+6*j)/12-h/4
        return h,j,l
    def surface(a,trans):
        x=p/mp.sqrt(a)
        f,b,_=hjl(x)
        df=6*b-f
        ddf=(x*x+6)*f-2*df
        if trans:
            u,v,du,dv=6*f,df+f,6*(df-f),ddf+df-f
        else:
            u,v,du,dv=df,f,ddf,df-f
        return u,v,(k-2*s/3)*(du+2*u-6*v)+2*s*du,s*(dv+u-v)
    H,J,_=hjl(p)
    a,b=surface(k+4*s/3,False),surface(s,True)
    g=(J*a[2]-H*a[3])/(a[2]*b[3]-a[3]*b[2])
    c=(H*b[3]-J*b[2])/(a[2]*b[3]-a[3]*b[2])
    compliance=H*(a[0]*c+b[0]*g)+6*J*(a[1]*c+b[1]*g)
    def integrand(x):
        t=1-x/p
        h,j,l=hjl(p-x)
        power=(h*h+8*(j*j+l*l))/5
        return ((4*p*p)*(t-t*t*(3-t*t)/2)-12*s*t*t)*power*mp.exp(-2*p)
    grid=[x for x in [0,1,3,10,30,90,200] if x<p]+[p]
    return p**3*(mp.quad(integrand,grid)/p+16*s*s*compliance*mp.exp(-2*p)/5)

if __name__=='__main__':
    mp.mp.dps=55
    for p in [0,0.2j,0.6j,0.9j,1j,1.4j,2j,3j,1,3,8]:
        f,h,d=evaluate(p)
        print(p, 'F',mp.nstr(f,19), 'command',mp.nstr(h,19))
        if p in (1,3,8):
            assert abs(front(p)-p**7*mp.exp(-2*p)*f) < mp.mpf("1e-42")
            print('difference in independent radial quadrature',mp.nstr(front(p)-p**7*mp.exp(-2*p)*f,6))
    for p in (20,100,1000,10000):
        print('p',p, 'scaled front',mp.nstr(front(p),17),'target',mp.nstr(mp.mpf(15)/32,10))
