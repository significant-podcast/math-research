"""Numerical extraction of the Zerilli logarithm by two different surface rows.

The integration imposes outgoing normalization at large scaled radius. There is
no fitted logarithm in the equation, initial data, or surface operator.
"""
import numpy as np
from scipy.integrate import solve_ivp

def choose_method(b, e, c, f, rtol):
    ans = solve_ivp(f, (b, e), np.asarray(c, dtype=complex), method="DOP853",
                    rtol=rtol, atol=rtol * 0.002)
    if not ans.success:
        raise RuntimeError(ans.message)
    return ans.y[:, -1]


def potential(w):
    return (24 + 24*w + 36*w**2 + 18*w**3) / (2+3*w)**2


def start(x, nu, nmax):
    # Y ~ sum a_n x^(-n). Derive the series of U by polynomial division.
    a, u = [1], []
    for n in range(nmax):
        num = [24,24,36,18][n] if n <= 3 else 0
        u.append((num - (12*u[-1] if n else 0) - (9*u[-2] if n>1 else 0))/4)
        v = sum(u[j]*nu**j*a[n-j] for j in range(n+1)) - n*(n+1)*a[n]
        if n:
            v += 2*nu*(n-1)*(n+1)*a[n-1]
        a.append(v/(2*n+2))
    y = sum(c/x**n for n,c in enumerate(a))
    yp = -sum(n*c/x**(n+1) for n,c in enumerate(a))
    return y,yp


def static(M, tol):
    # Frobenius data at small w, independently integrate the static equation.
    w0 = 1.e-6
    y0 = 1 + 2*w0/3 + 87*w0**2/28
    dy0 = -2*w0/3 - 2*87*w0**2/28
    def rhs(t, v):
        w=np.exp(t)
        f=1-2*w
        P=2*w/f
        Q=6-2*P-potential(w)/f
        return [-v[1], (P-5)*v[1]+Q*v[0]]
    y,dy = choose_method(np.log(w0),np.log(M),[y0,dy0],rhs,tol)
    return np.array([y,dy-2*y])


def rows(M, omega, outer, nmax, tol):
    # R=1. Continue from real x along x=1 to x=-i, then radially inwards.
    nu=-1j*M*omega
    def rhs(x, y):
        w=nu/x
        f=1-2*w
        return [y[1], ((2-2*w/x)*y[1]+potential(w)*y[0]/x**2)/f]
    y,yp=choose_method(outer,1.,start(outer,nu,nmax),rhs,tol)
    phase=1+2*nu*np.log(1-2*nu)
    pref=np.exp(-phase)/3
    a=pref*y
    da=pref*(yp+(2-1/(1-2*nu))*y)
    def deriv(x,v):
        w=nu/x
        f=1-2*w
        P=2*w/f
        Q=6-2*P-potential(w)/f
        return np.array([v[1],(5-P)*v[1]+(x*x/f**2-Q)*v[0]])
    v=choose_method(0.,-np.pi/2,[a,da],
        lambda t,v: 1j*deriv(np.exp(1j*t),v),tol)
    a,da=choose_method(0.,np.log(omega),v,
        lambda t,v: deriv(-1j*np.exp(t),v),tol)
    return np.array([a,da-2*a])


def slopes(M, outer, nmax, tol):
    F=static(M,tol)
    out=[]
    prev=None
    for k in range(5,13):
        omega=2.**(-k)
        # The stripped power omits the known exponential from tortoise time.
        P=-2*np.log(abs(rows(M,omega,outer,nmax,tol)/F))/(M*omega)**2
        if prev is not None:
            out.append((k,*( (prev-P)/np.log(2.) )))
        prev=P
    return np.array(out)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    for M in [.1,.2]:
        first=slopes(M,36.,16,1.e-13)
        second=slopes(M,48.,20,3.e-14)
        print("M/R",M,"   k     value         derivative     run difference")
        for old, new in zip(first,second):
            print("   %2d    %.9f  %.9f  %.3e" % (*new,max(abs(new-old))))
        assert np.max(abs(second[-2:,1:]+428/105))<0.0005
        assert np.max(abs(first[-2:,1:]-second[-2:,1:]))<0.0002

