"""Exact checks of the active solid and the low-frequency memory tests."""
import sympy as sp

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

Q=sp.Rational
I=sp.eye(3)
x,y,z,R,r,M,rho=sp.symbols('x y z R r M rho', positive=True)
X=sp.Matrix([x,y,z])
S=sp.symbols('S0:5',real=True)
A=sp.Matrix([[S[0],S[1],S[2]],[S[1],S[3],S[4]],[S[2],S[4],-S[0]-S[3]]])
q=X.dot(A*X)
r2=X.dot(X)
k,s=sp.symbols('k s',positive=True)
a,b,c=sp.symbols("a b c",real=True)
par=(a,b,c)


def zero(g):
    assert all(sp.expand(v)==0 for v in g)


def lap(g):
    return sum(g.diff(u,2) for u in X)


def grad(g):
    return sp.Matrix([g.diff(u) for u in X])


# Verify equilibrium with M, R independent in intermediate expressions.
f=1-2*M*r*r/R**3
fR=1-2*M/R
N=(3*sp.sqrt(fR)-sp.sqrt(f))/2
p=rho*(sp.sqrt(f)-sp.sqrt(fR))/(2*N)
assert sp.simplify(p.diff(r)+(rho+p)*N.diff(r)/N)==0
assert p.subs(r,R)==0
assert sp.simplify((N.diff(r)/N-(M*r**3/R**3+4*sp.pi*r**3*p)/(r*r*f))
                   .subs(rho,3*M/(4*sp.pi*R**3)))==0
print("Static pressure, surface and lapse relations checked.")

# Bulk and surface equations as polynomial tensor identities.
u=(a*R**2+b*r2)*A*X+c*q*X
strain=(u.jacobian(X)+u.jacobian(X).T)/2
d=2*b+5*c
assert sp.expand(sp.trace(strain)-d*q)==0
zero(u.applyfunc(lap)-(10*b+4*c)*A*X)
zero(grad(q)-2*A*X)
zero(strain*X-(a*R**2+(2*b+c)*r2)*A*X-(b+2*c)*q*X)
assert sp.expand(lap(q))==0
assert sp.expand((A*X).dot(X)-q)==0

def solve_cases(force,shift):
    equations=[s*(10*b+4*c)+2*(k+s/3)*d-force,
               a+2*b+c,k*(d-shift)+2*s*(b+2*c-d/3)]
    mat,rhs=sp.linear_eq_to_matrix(equations,par)
    det=sp.factor(mat.det())
    assert det!=0
    print("Traction determinant",det)
    ans=sp.solve(equations,par,dict=True)[0]
    assert all(sp.simplify(e.subs(ans))==0 for e in equations)
    return ans

static=solve_cases(Q(4,5)*(1+3*k), Q(6,5))
dynamic=solve_cases(1,0)
spec={k:Q(1,4),s:Q(1,8)}
def at(g,case=static):
    return sp.factor(g.subs(case).subs(spec))
assert tuple(at(v) for v in (*par,d))==tuple(Q(n,295) for n in (-382,202,-22,294))
H=(1+3*k)*(Q(6,5)-d)+Q(21,5)
eta=-3-b+H/7
E=sp.factor(eta.subs(static))
assert sp.cancel(E-2*(36*k*s*s-2187*k*s-105*k-156*s*s-8*s)/(35*s*(57*k+4*s)))==0
assert at(H)==Q(1344,295) and at(eta)==-Q(179,59)
print('Static coefficients',*[at(v) for v in (*par,d,H,eta)])
print('Static relative slope in general',E)

# Isotropic angular and ball moments without a mesh.
def oddfact(m):
    return sp.factorial2(m) if m>0 else sp.Integer(1)
def average(poly,ball=True):
    total=0
    for degrees,coeff in sp.Poly(poly,*X).terms():
        if any(i%2 for i in degrees):
            continue
        n=sum(degrees)
        val=sp.prod(oddfact(i-1) for i in degrees)/oddfact(n+1)
        total+=coeff*val*(Q(3,n+3)*R**n if ball else 1)
    return sp.expand(total)
stf=X*X.T-r2*I/3
zero((q*stf).applyfunc(lambda p:average(p,False))-Q(2,15)*A)
zero((q*stf).applyfunc(average)-Q(2,35)*R**4*A)
Cc=sp.symbols('Cc')
vol=H*Cc/7
surf=(1-Cc)**5*(1+2*Cc)*(1-b*Cc)
assert sp.expand(vol+surf).coeff(Cc,1)==eta or sp.simplify(sp.expand(vol+surf).coeff(Cc,1)-eta)==0
print("STF angular and ball moments checked, including the displaced density jump.")

# Finite-size material propagation and propagation across the star.
assert tuple(at(v,dynamic) for v in par)==tuple(Q(n,59) for n in (-100,64,-28))
Q0=Q(2,5)*R**2
D0=a+(5*b+2*c)/7
zero((u*X.T+X*u.T).applyfunc(average)-D0*Q0*R**2*A)
plus=sp.diag(1,-1,0)/sp.sqrt(2)
cross=sp.Matrix([[0,1,0],[1,0,0],[0,0,0]])/sp.sqrt(2)
D1=-5*s*(a/5+b/7+2*(b+c)/35)
for P in (plus,cross):
    n2=average(z**2*sp.trace(P*strain))
    assert sp.expand(-2*s*n2-D1*Q0*R**2*sp.trace(P*A))==0
assert at(D0,dynamic)==-Q(436,413) and at(D1,dynamic)==Q(11,118)
assert -2*at(D0+D1,dynamic)==Q(795,413)
print('Dynamic displacement and retardation',at(D0,dynamic),at(D1,dynamic),
      'power curvature',-2*at(D0+D1,dynamic))

# Full angular conversion evaluated on the chosen polarizations.
E0=sp.diag(-1,-1,2)/sp.sqrt(6)
def read(P,U,V):
    q4=4*(sp.trace(U*V)*r2**2-2*(U*X).dot(V*X)*r2+X.dot(U*X)*X.dot(V*X)/2)
    h0=lap(lap(q4))/120
    h2=(lap(q4)-20*r2*h0)/14
    h4=sp.expand(q4-r2*h2-r2**2*h0)
    assert sp.simplify(lap(h4))==0
    return sp.trace(P*sp.hessian(8*(h2/24+h4/360),X)).subs({x:0,y:0,z:1}).simplify()
assert read(plus,E0,E0)==read(plus,plus,plus)==0
assert read(plus,E0,plus)==4*sp.sqrt(6)/5

# Ground the signed delay masks in exact beta moments of a test polynomial.
v=sp.symbols("v",positive=True)
chi=(v-1)**6*(2-v)**6
def Euler(f):
    return sp.expand(v*sp.diff(f,v)+f)
psi=Euler(chi)-8*chi
psi2=10*psi-Euler(psi)
def moment(poly,p):
    return sp.integrate(sp.expand(poly)/v**p,(v,1,2))
for j in range(8,11):
    assert sp.simplify(moment(psi,j)-(j-8)*moment(chi,j))==0
    assert sp.simplify(moment(psi2,j)-(j-8)*(10-j)*moment(chi,j))==0
assert Q(20544,8*2520)==Q(107,105)
print("Angle and two delay masks checked. Delay ratio",Q(20544,8*2520))

# Check the gapless oscillator formula and its second-order power contribution.
L,t=sp.symbols('L t',positive=True)
ans=L**2/2-2*L*t+3*t**2*sp.log((L+t)/t)-t**2+t**3/(L+t)
assert sp.cancel(ans.diff(L)-L**3/(L+t)**2)==0
assert ans.subs(L,0)==0
assert Q(2,3)*Q(107,105)*6==Q(428,105)
print("Gapless counterexample integral and log cancellation checked.")

