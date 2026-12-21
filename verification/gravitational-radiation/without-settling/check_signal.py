"""Algebraic checks and numerical quadrature for the finite observation test."""
from math import factorial

import numpy as np
import sympy as sp
from scipy.special import expit, roots_legendre

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

x,y,z,t,n=sp.symbols("x y z t n",real=True)
R=sp.Rational
rad=x**2+y**2+z**2
A=sp.diag(-1,-1,2)/sp.sqrt(6)
B=sp.diag(1,-1,0)/sp.sqrt(2)
N=sp.Matrix([x,y,z])
Q=4*(sp.trace(A*B)*rad**2 - 2*(A*N).dot(B*N)*rad
     + N.dot(A*N)*N.dot(B*N)/2)
H4=sp.sqrt(3)*(z**2-rad/7)*(x**2-y**2)
H2=8*sp.sqrt(3)*(x**2-y**2)/7
assert sp.expand(Q-H4-rad*H2)==0
assert all(sp.expand(sum(sp.diff(h,u,2) for u in N))==0 for h in (H2,H4))
assert sp.integrate(3*(z**2-R(1,7))**2*(1-z**2)**2/4,(z,-1,1))==R(16,735)
assert sp.trace(A*B)==0
print("Orthogonality, harmonic decomposition and angular normalization checked.")
coef=(2*n+1)*(n+1)*(35/(2*n+5)-30/(2*n+3)+3/(2*n+1))/8
g=4*n*(n+1)/((2*n+3)*(2*n+5))
assert sp.cancel(coef-(n-1)*g)==0
assert g.subs(n,2)==R(8,21) and sp.limit(g,n,sp.oo)==1
assert all(c>0 for c in sp.Poly(sp.factor(sp.diff(g,n)).as_numer_denom()[0],n).all_coeffs())
print("Sharp fourth-harmonic scattering bounds checked.")

# Verify the cancellation in the sourced Zerilli-Moncrief expression.
m,r,L=sp.symbols("m r L",positive=True)
f=1-2*m/r
Lam=L-2+6*m/r
assert sp.simplify(Lam+2*f-r*f.diff(r)-L)==0
assert sp.expand(1-2*L*(L-2)/4*2/(L*(L-2)))==0
b,h,p,u,a,c,d=sp.symbols('b h p u a c d')
G=u**2/2+R(1,8)*(a+2*c)**2+R(1,12)*(a-c)**2
# Direct second Taylor coefficient in the normalized flat mass constraint.
gam=sp.sqrt(1+t**2*u**2)
el=((1+t*a)**2/gam**2-1)/2
et=((1+t*c)**2-1)/2
F=gam*(1+R(1,8)*(el+2*et)**2+R(1,12)*(el-et)**2)
assert sp.expand(F.diff(t,2).subs(t,0)/2-G)==0
# TOV identity for the affine part of the constraint in the areal reference radius.
rho,Y,dY,dm=sp.symbols('rho Y dY dm')
A0=4*sp.pi*r*(rho+p)/f
dp=-(rho+p)*(m+4*sp.pi*r**3*p)/(r*r*f)
dmprime=4*sp.pi*r**2*((rho+p)*(-dm/r+m*Y/r**2)/f-p*(dY+2*Y/r))
assert sp.cancel(dmprime+4*sp.pi*((2*r*p+r*r*dp)*Y+r*r*p*dY)+A0*(dm+4*sp.pi*r*r*p*Y))==0
print("Sourced master cancellation, flat Hessian and TOV identity checked.")

alpha=R(107,105)
assert factorial(7)//2==2520 and alpha*factorial(8)/2==20544
assert R(20544,8*2520)==alpha and (2*factorial(4))**2//4==576
assert sp.simplify(-sp.diff(x*(t-x)**-5,x)-7*(t-x)**-5
                   +8*(t-x)**-5+5*x*(t-x)**-6)==0
print("Inverse-transform constants, tail product, signs and ratio checked.")


def test_window(order):
    # Normalize chi to integral one. The weight K uses y=1/s to integrate to infinity.
    nodes,weights=roots_legendre(order)
    x=1.5+nodes/2
    chi=np.exp(-1/(1-nodes**2))
    chi_prime=-4*nodes*chi/(1-nodes**2)**2
    norm=np.dot(weights,chi)/2
    weights=weights/2
    chi,chi_prime=chi/norm,chi_prime/norm
    K=np.zeros_like(x)
    for lo,hi in [(0.,.25),(.25,1/3)]:
        y=lo+(1+nodes)*(hi-lo)/2
        if lo==0.:
            loss=np.ones_like(y)
        else:
            s=1/y
            loss=expit(-1/(s-3)+1/(4-s))
        K+=((1-np.outer(x,y))**-5)@(weights*(hi-lo)*loss*y**8)
    g=x**8*K
    d=weights*chi*x**-8
    # Center and scale for the two basis functions in the weighted projection.
    g0=g-np.dot(d,g)/d.sum()
    r=1/x-np.dot(d,1/x)/d.sum()
    r-=g0*np.dot(d,g0*r)/np.dot(d,g0*g0)
    m9=np.dot(d,1/x)
    old=x*chi_prime-7*chi
    new=chi*r*m9/np.dot(d,r*r)
    mom=lambda v,p:np.dot(weights,v*x**(-p))
    defect=lambda v:np.dot(weights,K*v)
    assert abs(mom(new,8))<2.e-13
    assert abs(defect(new))<1.e-17
    assert abs(mom(new,9)-m9)<2.e-13
    assert defect(old)<0 and abs(mom(old,8))<1.e-12 and abs(mom(old,9)-m9)<1.e-12
    return np.array([mom(chi,8),m9,defect(old),mom(new,8),mom(new,9),defect(new),
                     np.sqrt(np.dot(d,r*r))])


low,high=test_window(192),test_window(384)
assert np.max(abs(low-high))<2.e-12
print("Smooth window quadrature: 192 and 384 nodes agree to absolute 2e-12.")
for key,value in zip(("m8(chi)","m9(chi)","I(old)","m8(new)","m9(new)","I(new)","residual norm"),high):
    print("%-14s %.11g"%(key,value))

