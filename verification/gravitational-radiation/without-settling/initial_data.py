"""Solve the nonlinear spherical constraints for compatible velocity data.
These runs construct single initial slices, with no evolution of the body.
"""
from math import exp, pi, sqrt

from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

C, k, s = 0.03, 0.25, 0.125
rho = 3*C/(4*pi)
bR = sqrt(1-2*C)


def rest(x):
    b = sqrt(1-2*C*x*x)
    return b, (3*bR-b)/2, (b-bR)/(3*bR-b)


def constitutive(l, q, pressure):
    # Return energy W and both pressures in units of the rest density.
    a, c = (l*l-1)/2, (q*q-1)/2
    u, v = a+2*c, a-c
    w = 1-pressure*(l*q*q-1) + k*u*u/2 + 2*s*v*v/3
    pr = pressure-l*(k*u+4*s*v/3)/(q*q)
    pt = pressure-(k*u-2*s*v/3)/(l*q)
    return w, pr, pt


def velocity(x):
    z = (x-0.375)/0.225
    return exp(1-1/(1-z*z)) if abs(z)<1 else 0.


def slope(x):
    b, N, p = rest(x)
    return 1.5*x*x*N*(1+p)*velocity(x)**2/b**3


def cutoff(x):
    t = (x-0.7)/0.15
    if t<=0:
        return 0., 0.
    if t>=1:
        return 1., 0.
    a, b = exp(-1/t), exp(-1/(1-t))
    f = a/(a+b)
    return f, f*(1-f)*(1/t**2+1/(1-t)**2)/0.15


def run(eps, step, tol):
    def collar_ode(x, state):
        y, m, pr = state
        b, _, p = rest(x)
        q = y/x
        l = brentq(lambda l: constitutive(l,q,p)[1]-pr, 0.9, 1.1, xtol=1.e-14)
        w, _, pt = constitutive(l,q,p)
        g = sqrt(1-2*m/y)
        h = l*g/b
        dp = 2*h*(pt-pr)/y - (w/(l*q*q)+pr)*h*(m+3*C*y**3*pr)/(y*g)**2
        return [h, 3*C*x*x*g*w/b, dp]

    def solve(fn, span, init):
        r = solve_ivp(fn, span, init, method="DOP853", dense_output=True,
                      rtol=tol, atol=tol/100, max_step=step)
        if not r.success:
            raise RuntimeError(r.message)
        return r.sol

    def residual(trial, return_edge=False):
        col = solve(collar_ode, (1.,0.7), [1.,trial,0.])
        def shape(x):
            if x<=0.7:
                return x, 1.
            f, df = cutoff(x)
            c = col(x)
            return x+f*(c[0]-x), 1+f*(collar_ode(x,c)[0]-1)+df*(c[0]-x)
        def deriv(x, state):
            y, yp = shape(x)
            b, _, p = rest(x)
            g = sqrt(1+(eps*velocity(x))**2-2*state[0]/y)
            w = constitutive(b*yp/g,y/x,p)[0]
            return [3*C*x*x*g*w/b]
        # Inside x=0.1 the data are exactly static.
        sol = solve(deriv,(0.1,1.),[0.001*C])
        if return_edge:
            m = sol(1.)[0]
            l = bR*shape(1.)[1]/sqrt(1-2*m)
            return max(abs(sol(x)[0]-col(x)[1]) for x in [0.85,0.9,0.95,1.]), abs(constitutive(l,1.,0.)[1])
        return sol(1.)[0]-trial

    m = brentq(residual,C,C*(1+eps**2),xtol=1.e-16,rtol=1.e-15)
    err, traction = residual(m, True)
    assert m>C and err<1.e-11 and traction<1.e-10
    return (m-C)/(C*eps**2)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    c2 = quad(slope,0.15,0.60,epsabs=1.e-14,epsrel=1.e-13)[0]
    print("Constraint slope in (m-M)/(M eps^2): %.11f" % c2)
    print("eps        numerical ratio       difference from slope      change of settings")
    errors = []
    for eps in [0.04, 0.02, 0.01, 0.005]:
        a = run(eps,0.019,1.e-11)
        b = run(eps,0.010,1.e-13)
        print("%5.3f      %.11f           %+12.5g                 %.3g" % (eps,b,b-c2,abs(a-b)))
        assert abs(a-b)<1.e-7
        errors.append(abs(b-c2))
    assert all(3.5 < u/v < 4.5 for u,v in zip(errors,errors[1:]))
    print("Compatible collar, free traction and quadratic convergence checked.")

