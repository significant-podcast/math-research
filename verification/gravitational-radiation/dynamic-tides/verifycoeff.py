"""Independently substitute the constrained-action solution from coeff2.py
into the linearized covariant Einstein equations. The metric is expanded
through second order in compactness M at unit radius, and through order
t=z**2 in frequency. The symbol V is the angular coordinate displacement.
This test includes both distributional junction coefficients. It assumes
the prior normal-form convention for defining the tidal observable.
"""
import sympy as S
from sympy import Rational as R

z, M = S.symbols('z M'); r=S.symbols('r',positive=True)
k, s = R(1,4), R(1,8)


def einstein():
    """Derive angular coefficients of the linearized covariant Einstein tensor.

    The metric is -a dt**2 + b dr**2 + r**2 dOmega**2. Its perturbations are
    h_tt=a P, h_rr=b H, h_tr=z j, h_AB=r**2 K Omega_AB, with common factor
    exp(zt) Y. For covariance under SO(3), use a single axisymmetric harmonic
    evaluated after differentiation at theta=pi/4, away from angular zeros.
    """
    t, th, ph = S.symbols("t th ph")
    a,b,P,H,K,j = [S.Function(x)(r) for x in ("a","b","P","H","K","j")]
    x = [t,r,th,ph]
    I = range(4)
    Y = (3*S.cos(th)**2-1)/2
    L = S.exp(z*t)*Y
    g = S.diag(-a,b,r**2,r**2*S.sin(th)**2)
    h = S.diag(a*P,b*H,r**2*K,r**2*K*S.sin(th)**2)
    h[0,1]=h[1,0]=z*j
    h=h*L
    gi=g.inv()
    di=-gi*h*gi

    def christoffel(p,q,i,u,v):
        return sum(p[i,l]*(q[l,u].diff(x[v])+q[l,v].diff(x[u])-
                           q[u,v].diff(x[l])) for l in I)/2

    G={}
    dG={}
    for i in I:
        for u in I:
            for v in I:
                G[i,u,v]=christoffel(gi,g,i,u,v)
                dG[i,u,v]=christoffel(di,g,i,u,v)+christoffel(gi,h,i,u,v)
    Ric={}
    delta={}
    for i in I:
        for u in range(i,4):
            Ric[i,u]=sum(G[l,i,u].diff(x[l])-G[l,i,l].diff(x[u])+
                         sum(G[l,i,u]*G[m,l,m]-G[m,i,l]*G[l,u,m] for m in I)
                         for l in I)
            delta[i,u]=sum(dG[l,i,u].diff(x[l])-dG[l,i,l].diff(x[u])+
                           sum(G[l,i,u]*dG[m,l,m]-G[m,i,l]*dG[l,u,m]+
                               dG[l,i,u]*G[m,l,m]-dG[m,i,l]*G[l,u,m]
                               for m in I) for l in I)
    scalar=sum(gi[i,i]*Ric[i,i] for i in I)
    dscalar=sum(gi[i,i]*delta[i,i]+di[i,i]*Ric[i,i] for i in I)
    E={key:delta[key]-(g[key]*dscalar+h[key]*scalar)/2 for key in delta}

    def clean(expr):
        return S.cancel(expr.subs({t:0, th:S.pi/4})).expand()

    angular=E[3,3]/S.sin(th)**2
    rows=[clean(E[0,0]/L), clean(E[0,1]/(z*L)), clean(E[1,1]/L),
          clean(E[0,2]/(z*L.diff(th))), clean(E[1,2]/L.diff(th)),
          clean((E[2,2]+angular)/(2*r**2*L)),
          clean((E[2,2]-angular)/(L.diff(th,2)-S.cot(th)*L.diff(th)))]
    return rows, [a,b,P,H,K,j]
import coeff2 as profiles
base,unknowns=einstein()
v=profiles.v
t=S.symbols('t')
def trunc(g):
    return sum(x for x in g.expand().as_ordered_terms() if x.as_powers_dict()[M]<=2 and x.as_powers_dict()[t]<=1)
def vec(i):
    return sum(M**n*t**m*v[n,m][i] for n in range(3) for m in range(2))
u,j,h,U,V,D=[vec(i) for i in range(6)]
B=1+2*M*r**2+4*M**2*r**4
A=1+M*(r**2-3)+M**2*((r**2-3)**2/4+(r**4-3)/2)
P=-2*u; H=2*(h-u); K=2*(j-u); J=trunc(D*B)
rad=U.diff(r)+2*M*r*U+H/2
tan=U/r-3*V+K/2
theta=rad+2*tan
w=M*(1-r**2)/2
F=-w.diff(r)*U-k*theta-2*s*(rad-theta/3)
G=-w.diff(r)*U-k*theta-2*s*(tan-theta/3)
# The rows are tt, tr/z, rr, tA/z, rA, sphere trace half, sphere TF.
T=[A*(-(1+w)*theta-P), -J-(1+w)*U*B, B*(w*H+F), -(1+w)*r**2*V,
   -s*(B*U+r**2*V.diff(r)), G+w*K,-2*s*r**2*V]
subs={z**2:t}
for y,g in zip(unknowns,[A,B,P,H,K,J]):
    for d in range(3):
        subs[y.diff(r,d)]=g.diff(r,d)
    if y in unknowns[:2]:
        for d in range(1,3):
            subs[y**(-d)]=S.series(g**(-d),M,0,3).removeO().expand()
for i,(op,m) in enumerate(zip(base,T)):
    result=trunc(op.xreplace(subs)-6*M*m)
    assert result==0,(i,result)
print("Independent Einstein check passed for all seven bulk rows.")
# The derivative jumps in these equations are exterior minus interior.
def edge(y):
    return y.subs(r,1)
f=1-2*M
Hjump=edge(P-H)
Kjump=profiles.dK.subs(profiles.x,M)-edge(K.diff(r))
# In vacuum the rA component yields P_out' = K_out' + t*J/f - 2*M*P/f.
Pjump=profiles.dK.subs(profiles.x,M)+edge(t*J-2*M*P)/f-edge(P.diff(r))
def boundary(y):
    return trunc(S.series(y,M,0,3).removeO())
assert boundary(f*(Hjump-Kjump)-6*M*edge(U))==0
assert boundary(Kjump-Pjump-(1+M/f)*Hjump)==0
print("The moving edge and angular singular Einstein coefficients both match.")
