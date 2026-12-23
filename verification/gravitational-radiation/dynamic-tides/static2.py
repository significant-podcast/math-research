"""Second compactness coefficient from a static constrained action.
Scale R=1 and normalize the exterior lapse tide to r^2.
"""
import sympy as sp
r,x=sp.symbols('r C', positive=True)
k=sp.Rational(1,4); s=sp.Rational(1,8); L=6
fields=(u,j,h,U,V,ut,jt,Ut,Vt)=sp.symbols('u j h U V ut jt Ut Vt')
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
    return [sp.expand(b.subs(x,0)) for b in [g[0],g[1]-m,g[2]-sp.diff(m,x)]]

def equations(y):
    F=[sp.diff(y,f) for f in fields]
    # Input may depend on r. Chain rule applied after selecting profiles.
    def residual(v):
        repl=dict(zip(fields,list(v)+[d(v[q]) for q in [0,1,3,4]]))
        f=[b.xreplace(repl) for b in F]
        p=[f[5],f[6],sp.Integer(0),f[7],f[8]]
        return [sp.expand(z-d(b)) for z,b in zip(f[:5],p)]+[sp.expand(b.subs(r,1)) for b in p]
    return residual

if __name__=='__main__':
    op=list(map(equations,lagrangian()))
    # Leading tide, potentials and displacement
    q0=[r*r,0,0, r*(-191+90*r*r)/59,(-191+101*r*r)/118]
    print('zeroth',op[0](q0));print('first forcing',op[1](q0))
    def ext(L1,L2,n):
        # Static vacuum metric in the exterior unit-tide convention.
        ue=r**2-2*x*r+3*(L1*x+L2*x*x)/r**3+9*x*x*L1/r**4
        je=-2*x*r+2*x*x+3*x*x*L1/(2*r**4)
        pu=-2*(1-2*x)*d(ue)-4*x*je
        pj=2*(1-2*x)*d(je)+4*(1-x)*je
        return [sp.expand(i.subs(r,1)).coeff(x,n) for i in (ue,je,pu,pj)]
    def metric(n,force,z1=0):
        a=sp.symbols('a0:'+str(3*(n+1)))
        W=sp.symbols('W')
        v=[sum(a[(n+1)*i+j]*r**(2*j+2) for j in range(n+1)) for i in range(3)]+[0,0]
        eq=[sp.expand(z+b) for z,b in zip(op[0](v),force)]
        eqs=[c for z in eq[:3] for c in sp.Poly(z,r).all_coeffs()]
        out=ext(W if n==1 else z1,W,n)
        eqs+= [z-b for z,b in zip([v[0].subs(r,1),v[1].subs(r,1),eq[5],eq[6]],out)]
        sol=sp.solve(eqs,(*a,W),dict=True)
        assert len(sol)==1 and len(sol[0])==len(a)+1
        return [z.subs(sol[0]) for z in v[:3]],sol[0][W]

    m1,L1=metric(1,op[1](q0))
    a=sp.symbols('b0:6')
    y1=m1+[sum(a[3*i+j]*r**(2*j+1-i) for j in range(3)) for i in range(2)]
    eq=[sp.expand(z+b) for z,b in zip(op[1](y1),op[2](q0))]
    eqs=[c for z in eq[3:5] for c in sp.Poly(z,r).all_coeffs()]+eq[8:10]
    z=sp.solve(eqs,a,dict=True)
    print('displacements',z)
    force=[w.subs(z[0]) for w in eq]
    m2,L2=metric(2,force,L1)
    print(L1,L2)
    assert L1==sp.Rational(309,826) and L2==-sp.Rational(843757,438606)
