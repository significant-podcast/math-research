"""Finite-compactness response from the dynamic constrained action, SymPy.

Scale R=1, x=C=M/R and t=(zR)^2. Set [r^2]u=1 at the center.
Field order is (u,j,h,U,V,D). A suffix t on fields in the action
means the radial derivative. The shift is z D Y. Trial metric and
shift profiles are polynomials regular at the center. Matching uses
the analytic normal-form basis at r=1, including O(x^2 t).
No floating-point arithmetic is used.
"""
import sympy as sp
r,x=sp.symbols('r C', positive=True)
k=sp.Rational(1,4); s=sp.Rational(1,8); L=6
fields=(u,j,h,U,V,D,ut,jt,Ut,Vt,Dt)=sp.symbols('u j h U V D ut jt Ut Vt Dt')
d=lambda y:sp.diff(y,r)
def lagrangian():
    beta=sp.sqrt(1-2*x*r**2)
    N=(3*sp.sqrt(1-2*x)-beta)/2
    vp=d(N)/N
    bp=d(beta)/beta
    w=(beta-sp.sqrt(1-2*x))/(2*N)
    A=N/beta
    B=N*beta
    rad=Ut-bp*U+h-u
    tan=U/r-3*V+j-u
    E2=rad**2+2*tan**2+12*V**2+3*(U/(r*beta)+r*beta*Vt)**2
    e=rad+2*tan
    grav=A*(h*h/2+6*h*j-6*u*u)+ B*r**2*(
        jt**2-ut**2+2*(2*j-h)*((1/r+vp)*jt-vp*ut)+(2*j-h)**2*(1/r**2+2*vp/r)/2)
    W=(1+w)*(u**2/2+U*ut+6*V*u+vp*U*(3*u-h-2*j+6*V)+
               (d(vp)-(2/r-bp)*vp)*U**2/2)-w*(h+2*j-2*u)**2/2
    W+=k*e**2/2+s*(E2-e**2/3)
    # Derive compactness coefficients by algebraic expansion at C=0.
    g=[grav,sp.diff(grav,x),sp.diff(grav,x,2)/2]
    m=6*A*r**2*W
    # Kinetic part. Time derivatives on opposite frequency legs give -t.
    X=h-u-Dt+bp*D
    Z=j-u-D/r
    dyn=-A*r**2/(2*N**2)*(-4*X*Z-2*Z**2+3*D**2/(beta**2*r**2)+6*x*(1+w)*((U+D)**2/beta**2+6*r**2*V**2))
    return [sp.expand(b.subs(x,0)) for b in [g[0],g[1]-m,g[2]-sp.diff(m,x),dyn,sp.diff(dyn,x),sp.diff(dyn,x,2)/2]]

def equations(y):
    F=[sp.diff(y,f) for f in fields]
    # Input may depend on r. Chain rule applied after selecting profiles.
    def residual(v):
        repl=dict(zip(fields,list(v)+[d(v[q]) for q in [0,1,3,4,5]]))
        f=[b.xreplace(repl) for b in F]
        p=[f[6],f[7],sp.Integer(0),f[8],f[9],f[10]]
        return [sp.expand(z-d(b)) for z,b in zip(f[:6],p)]+[sp.expand(b.subs(r,1)) for b in p]
    return residual

op=list(map(equations,lagrangian()))
zero=sp.Integer(0)
def residual(n,m,v):
    # Six Euler residuals and six boundary momenta at order C^n t^m.
    accum=[zero]*12
    for a in range(n+1):
        for b in range(min(1,m)+1):
            if (n-a,m-b) in v:
                accum=[sp.expand(y+z) for y,z in zip(accum,op[a+3*b](v[n-a,m-b]))]
    return accum
def ansatz(n,m,power=2):
    a=sp.symbols('a0:'+str(n+m+1))
    return a,sum(c*r**(power+2*i) for i,c in enumerate(a))
def unique(eq,coef):
    data=[c for y in eq for c in sp.Poly(y,r).all_coeffs()]
    sol=sp.solve(data,coef,dict=True)
    assert len(sol)==1 and len(sol[0])==len(coef),(data,sol)
    return sol[0]
v={}
tr={}
for m in range(2):
    for n in range(3):
        # Flat diagonal equations first determine the three static metric
        # variables at each order in the presence of previously found sources.
        N=n+m+1
        a=sp.symbols('a0:'+str(N*3))
        v[n,m]=[sum(a[N*i+j]*r**(2*j+2) for j in range(N)) for i in range(3)]+[zero]*3
        eq=residual(n,m,v)
        sol=unique(eq[:3]+[a[0]-int(n+m==0)],a)
        v[n,m]=[y.subs(sol) for y in v[n,m]]
        # Divide the matter equations by C. Displacements at n=2
        # affect the metric only beyond the requested order.
        if n<2:
            a=sp.symbols('a0:'+str(2*(N+1)))
            v[n,m][3:5]=[sum(a[(N+1)*i+j]*r**(2*j+1-i) for j in range(N+1)) for i in range(2)]
            eq=residual(n+1,m,v)
            sol=unique(eq[3:5]+eq[9:11]+[a[0]-2*a[N+1]],a)
            v[n,m]=[y.subs(sol) for y in v[n,m]]
        # The shift Euler equation has an overall t.
        a,D1=ansatz(n,m,3)
        v[n,m][5]=D1
        eq=residual(n,m+1,v)
        sol=unique([eq[5]],a)
        v[n,m][5]=D1.subs(sol)
        eq=residual(n,m,v)
        tr[n,m]=[w.subs(r,1) for w in v[n,m][:2]]+eq[6:8]
        assert eq[:6]==[0]*6 and eq[9:11]==[0,0]
        print('boundary',n,m,tr[n,m],flush=True)
t=sp.symbols('t')
def trunc(y):
    return sp.series(sp.series(y,x,0,3).removeO(),t,0,2).removeO().expand()
u,j,pu,pj=[sum(x**n*t**m*z[i] for (n,m),z in tr.items()) for i in range(4)]
f=1-2*x
# Exterior reconstruction from continuous traces u,j and radial momenta.
K=2*(j-u)
dK=(pu+pj-4*f*j)/f
Dedge=sum(x**n*t**m*y[5].subs(r,1) for (n,m),y in v.items())
assert trunc(3*Dedge-f*(dK+2*u+K)+x*K)==0
print('Exterior and interior shifts agree.')
Z=trunc((K+f*(-2*u-dK)/(2+3*x))/3)
Zd=trunc(K-3*Z*(2+2*x+2*x**2)/(2+3*x))
print('Z',Z,'Zd',Zd)
R=sp.Rational
# Taylor coefficients of the analytic normal form at R=1.
T=1+3*x/2-9*x*x/4+t*(R(1,14)+67*x/84-214*x*x/525)
V=1+2*x/3+87*x*x/28+t*(-R(1,6)-7*x/6-214*x*x/525)
T1=f*(5+6*x-27*x*x/4+t*(R(1,2)+67*x/14)-2*T)
V1=f*(-2*x/3-87*x*x/14+t*(-R(1,3)-7*x/6-214*x*x/105)-2*V)
lam=trunc(trunc(T*Zd-T1*Z)/(18*trunc(Z*V1-Zd*V)))
print('lambda/R^5 =',lam,flush=True)
assert lam == sp.expand(x*(R(309,826)-R(7900031,19737270)*t)+x*x*(-R(843757,438606)+R(157639749161,74722014675)*t))
