"""Independent Regge-Wheeler gauge check for the polar solid at first mass order.

Run with Python 3.12 and SymPy 1.14. No other scripts are required.
Set R=1, z the dimensionless Laplace frequency and M compactness. Only the
coefficient of M in the homogeneous elastic matching row is calculated.
The code derives the linearized Einstein tensor from the metric, solves the
regular forced Navier system by polynomial recursion in z**2, checks all seven
Einstein equations through first mass order inside and outside, and compares
the surface determinant to the integral Wronskian. It checks the density jump
and the normalization of the exterior growing Zerilli mode separately.
"""
import sympy as S
from sympy import Rational as R

r, z, M = S.symbols("r z M")
k, s = R(1,4), R(1,8)
N = 5
zero = S.S.Zero
one = S.S.One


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
    sub={}
    # Jet the field products in M at the flat point. The z**2 terms
    # take their inputs from one lower frequency order.
    base=S.symbols("base:18")
    first=S.symbols("first:18")
    for i,v in enumerate([a,b,P,H,K,j]):
        for power in range(3):
            h0=base[3*i+power] if i>1 else S.Integer(power==0)
            sub[v.diff(r,power)]=h0+M*first[3*i+power]
    coeffs=[]
    for row in rows:
        e=row.xreplace(sub)
        b0=e.subs(M,0).expand()
        b1=e.diff(M).subs(M,0).expand()
        coeffs.append([[b0.coeff(z,0), b0.coeff(z,2)],
                       [b1.coeff(z,0), b1.coeff(z,2)]])
    return base,first,coeffs


def material():
    """Leading drive from the regular flat tide. Tension convention for F,B."""
    series=[]
    T=zero
    K0=j0=U0=V0=zero
    for n in range(N+1):
        T=r**3 if n==0 else T*r**2/(2*n*(2*n+5))
        K=T.diff(r)+3*T/r
        j=r*T.diff(r)+T
        P=K+(r*r*K0-r*j0)/2
        u,v=S.symbols("u0:"+str(n+2)),S.symbols("v0:"+str(n+2))
        U=sum(x*r**(2*i+1) for i,x in enumerate(u))
        V=sum(x*r**(2*i+1) for i,x in enumerate(v))
        theta=U.diff(r)+2*U/r-6*V/r+P/2+K
        F=(k-2*s/3)*theta+2*s*(U.diff(r)+P/2)
        G=(k-2*s/3)*theta+2*s*(U/r+K/2)
        A=2*s*V/r
        B=s*(V.diff(r)+(U-V)/r)
        radial=F.diff(r)+(2*F-2*G+6*A-6*B)/r-U0-j0+P.diff(r)/2
        angular=B.diff(r)+3*B/r+(G-5*A)/r-V0+P/(2*r)
        eqs=S.Poly((radial*r).expand(),r).all_coeffs()
        eqs+=S.Poly((angular*r).expand(),r).all_coeffs()
        eqs+=[F.subs(r,1),B.subs(r,1),u[0]-2*v[0]]
        sol,=S.solve(eqs,u+v,dict=True)
        assert len(sol)==len(u)+len(v)
        U,V,theta,F,G,A,B=[value.xreplace(sol).expand()
                           for value in (U,V,theta,F,G,A,B)]
        assert F.subs(r,1)==B.subs(r,1)==0
        series.append((T,K,j,P,U,V,theta,F,G,A,B))
        K0,j0,U0,V0=K,j,U,V
    return series


def metric(series,interior,field):
    """Solve for the order M state (K1,j1), checking every Einstein row.

    Interior growing amplitude of order M is chosen to vanish. It cancels
    from the final determinant. Exterior power r**(2n+1) of K1 is fixed
    uniquely by the first-order continuation of the regular static tide.
    """
    base,first,coeffs=field
    u,v=((r*r-3)/2,r*r) if interior else (-1/r,1/r)
    prev={}
    K0=j0=K10=j10=T10=zero
    records=[]
    for n,(T,K,j,P,U,V,theta,F,G,A,B) in enumerate(series):
        if not interior:
            U=V=theta=F=G=A=B=zero
        Ps=-r**2/2*(u.diff(r)*(K.diff(r)+2*P/r)+2*u*(K0-j0/r)
                    -2*v*j0/r+12*B+6*F)
        Hs=Ps+24*s*r*V
        fK=(Hs/r+u.diff(r)*K+6*U).expand()
        fj=(Hs+2*v*(P+K)+(v.diff(r)-u.diff(r))*j-12*r*V).expand()
        C=(r**2*K10-r*j10)/2
        X=(C+r*fK).expand()
        Y=(C+fj).expand()
        K1=j1=zero
        for d in range(1,2*n+5):
            # d K1 - 3 j1 = X, (d+1) j1 - 2 K1 = Y for monomials
            # K1 ~ r**d, j1 ~ r**(d+1).
            x=X.coeff(r,d)
            y=Y.coeff(r,d)
            det=d*(d+1)-6
            if d==2:
                assert x+y==0
                a,b=zero,y/3
            else:
                a,b=((d+1)*x+3*y)/det,(2*x+d*y)/det
            K1+=a*r**d
            j1+=b*r**(d+1)
        P1=(K1+C+Ps).expand()
        H1=(K1+C+Hs).expand()
        assert (K1.diff(r)-(P1-Ps-K1)/r-3*j1/r**2-fK).expand()==0
        assert (j1.diff(r)-P1+Ps-K1-fj).expand()==0
        jets={}
        for names,args in [(base,[one,one,P,P,K,j]),
                           (first,[2*u,2*v,P1,H1,K1,j1])]:
            for i,f in enumerate(args):
                for m in range(3):
                    jets[names[3*i+m]]=f.diff(r,m)
        rhs=[-6*(theta+P),-6*(U+j),-6*F,
             -6*r*V,-6*r*B,-6*(G-3*A),-6*r**2*A] if interior else [zero]*7
        for row,desired in zip(coeffs,rhs):
            for order in (0,1):
                now,lower=row[order]
                value=now.xreplace(jets)+(lower.xreplace(prev) if n else 0)
                result=(value-(desired if order else 0)).expand()
                assert result==0,(interior,n,order,result)
        if not interior:
            # Z = r/3 [K + (1-2M/r)/(2+3M/r) (H - r K')].
            T1=(r/3*(K1+(H1-r*K1.diff(r))/2-7*(P-r*K.diff(r))/(4*r))).expand()
            source=4*T.diff(r,2)/r-2*T.diff(r)/r**2-24*T/r**3
            assert (T1.diff(r,2)-6*T1/r**2-T10-source).expand()==0
            assert T1==T1.coeff(r,2*n+2)*r**(2*n+2)
            if not n:
                assert T1==3*r**2/2
            T10=T1
        prev=jets
        K0,j0,K10,j10=K,j,K1,j1
        records.append((K1,j1,H1,P1,fK,fj))
    return records


def check():
    field=einstein()
    series=material()
    inside=metric(series,True,field)
    outside=metric(series,False,field)
    print("All seven bulk Einstein rows and the exterior tide checked.")
    answer=[]
    for n in range(N+1):
        surf=integ=zero
        for i in range(n+1):
            K,j=series[i][1:3]
            dK,dj,dH,dP,fK,fj=[a-b for a,b in zip(inside[n-i],outside[n-i])]
            surf+=(j*dK-K*dj).subs(r,1)
            integ+=(j*fK-K*fj).expand()
        value=surf/180
        assert value==S.integrate(integ,(r,0,1))/180
        answer.append(value)
        # dK, ... above are order zero in z after the final summand.
        dK,dj,dH,dP,_,_=[a-b for a,b in zip(inside[n],outside[n])]
        dKm=djm=zero
        if n:
            dKm,djm=[a-b for a,b in zip(inside[n-1][:2],outside[n-1][:2])]
        assert (dP-dK).subs(r,1)==(dKm-djm).subs(r,1)/2
        # Remove the zeroth-mass field with the same surface dK,dj.
        hfree=dP.subs(r,1)
        kfree=(dP-dK+3*dj).subs(r,1)
        U=series[n][4].subs(r,1)
        # Only the jump in the non-K,j part of H survives after matching.
        Hjump=hfree-dH.subs(r,1)
        Kjump=kfree-dK.diff(r).subs(r,1)
        Pjump=kfree-dP.diff(r).subs(r,1)
        Pjump+=djm.subs(r,1)
        assert Hjump-Kjump==6*U
        assert Kjump-Pjump-Hjump==0
        print("p^%d: %s = %.15g" % (2*n,value,value))
    assert answer[:3]==[R(309,826),-R(7900031,19737270),R(9116758163,19925870580)]
    print("Surface density jump, angular jump and Wronskian integral checked.")


if __name__=="__main__":
    check()
