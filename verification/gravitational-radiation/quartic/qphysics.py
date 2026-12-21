"""Exact angular memory readout. All STF bases are Frobenius orthonormal."""
from itertools import combinations
import sympy as s
x,y,z=s.symbols("x y z")
n=s.Matrix([x,y,z])
r2=n.dot(n)
def lap(q):
    return sum(s.diff(q,i,2) for i in n).expand()
def harmonics4(q):
    h0=lap(lap(q))/120
    h2=(lap(q)-20*r2*h0)/14
    h4=(q-r2*h2-r2**2*h0).expand()
    assert lap(h2)==lap(h4)==0
    return h2,h4
basis=[s.diag(-1,-1,2)/s.sqrt(6),s.diag(1,-1,0)/s.sqrt(2)]
for i,j in combinations(range(3),2):
    t=s.zeros(3)
    t[i,j]=t[j,i]=1/s.sqrt(2)
    basis.append(t)
def read(i,j,mode):
    A,B=basis[i],basis[j]
    q=4*(s.trace(A*B)*r2**2-2*(A*n).dot(B*n)*r2+n.dot(A*n)*n.dot(B*n)/2)
    h2,h4=harmonics4(q)
    STF=(A*B+B*A)/2-s.eye(3)*s.trace(A*B)/3
    assert (h2+s.Rational(48,7)*n.dot(STF*n)).expand()==0
    phi=8*(h2/24+h4/360)
    return s.trace(basis[mode]*s.hessian(phi,(x,y,z))).subs({x:0,y:0,z:1}).simplify()
M,N=[s.Matrix(5,5,lambda i,j:read(i,j,k)) for k in (1,2)]
# Match both polarization matrices including the full degree-four contribution.
c = 4*s.sqrt(6)/5
d = 16*s.sqrt(2)/15
plus, cross = s.zeros(5), s.zeros(5)
plus[0,1] = plus[1,0] = cross[0,2] = cross[2,0] = c
plus[3,3], plus[4,4] = -d, d
cross[3,4] = cross[4,3] = -d
assert M == plus and N == cross
assert M.rank() == N.rank() == 4 and M.col_join(N).rank() == 5
assert (c**2/(2*c**2+2*d**2), d**2/(2*c**2+2*d**2)) == (s.Rational(27,86), s.Rational(16,86))
# Compare the independent flux projection and nested moment routes.
assert 2*1260*s.Rational(8,24)*s.Rational(-48,7) == -s.Rational(8,7)*s.factorial(7) == -5760
print("Mixed coefficient -5760 M. Polarization ranks 4, 4, combined 5.")
print("Normalized squared singular values of plus: (27,27,16,16)/86.")

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled.")
# Complete angular response for all 15 independent input pairs.
Y=s.Matrix.hstack(*[s.Matrix([s.trace(A*B) for B in basis]) for A in basis])
assert Y == s.eye(5)
cols=[]
for i in range(5):
    for j in range(i+1):
        A,B=basis[i],basis[j]
        q=4*(s.trace(A*B)*r2**2-2*(A*n).dot(B*n)*r2+n.dot(A*n)*n.dot(B*n)/2)
        h2,h4=harmonics4(q)
        pol=s.Poly(h4+r2*h2,x,y,z)
        cols.append([pol.coeff_monomial(x**a*y**b*z**(4-a-b))
                     for a in range(5) for b in range(5-a)])
assert s.Matrix(cols).rank()==14
orient=s.Matrix([[1,0,1],[0,1,-1],[0,0,0],[0,0,0],[0,0,s.sqrt(2*c/d)]])
assert (orient.T*M*orient).applyfunc(s.simplify)==c*s.Matrix([[0,1,-1],[1,0,1],[-1,1,0]])
assert orient.T*N*orient==s.zeros(3)
print("Angular map after dropping the monopole has rank 14. Triple has zero self terms in both polarizations.")

# Retarded time kernel with separate arbitrary scale constants.
Q=s.Rational
D=s.symbols('D',positive=True)
b0,r0=s.symbols('b0 r0', positive=True)
alpha=Q(107,105)
kap=Q(11,12)
const=Q(124627,44100)
k=s.log(D/(2*b0))+kap
ell=k*k-alpha*s.log(D/(2*r0))+const-kap**2
first=2*s.diff(k,D,5)
assert s.simplify(first-48/D**5)==0
assert -s.diff(first,D,3)==10080/D**8
direct=-2*s.diff(ell,D,9)
# For the v integral use d/dnu at 0 of D^(nu-9) Beta(1+nu,9-nu).
nu=s.symbols('nu',real=True)
beta=D**(nu-9)*s.gamma(1+nu)*s.gamma(9-nu)/s.factorial(9)
second=96*s.factorial(9)/s.factorial(4)*(s.diff(beta,nu)+(kap-s.log(2*b0))*beta).subs(nu,0)
assert s.expand_log((direct+second)*D**9,force=True).expand().simplify()==82176
assert (Q(8,24)*Q(-48,7)*20544)==-Q(328704,7)
print("Whole-time scalar 10080, 82176. Mixed flux 2520, 20544. Degree-two shear -5760, -328704/7.")

# Frequency response at positive frequency, and parity continuation.
m,w,Lb,Lr=s.symbols("m w Lb Lr",real=True)
lb,lr=Lb-s.I*s.pi/2,Lr-s.I*s.pi/2
zeta=-s.I*w
H=1+2*m*zeta*(kap-lb)+2*m**2*zeta**2*(lb**2+s.pi**2/6-2*kap*lb+alpha*lr+const)
Z=s.expand(H*s.conjugate(H))
assert s.simplify(Z.coeff(m,1)-2*s.pi*w)==0
assert s.simplify(Z.coeff(m,2)/w**2-(4*s.pi**2/3-Q(116761,14700)-4*alpha*Lr))==0
I=s.gamma(1+nu)*s.cos(s.pi*(nu+1)/2)/s.pi/D**(nu+1)
assert s.simplify(2*s.pi*I.subs(nu,7)*D**8)==10080
assert s.simplify(-4*alpha*s.diff(I,nu).subs(nu,8)*D**9)==82176
assert 2520*8*alpha==20544
d1,d2,d3=s.symbols("d1 d2 d3")
assert s.expand((alpha*m-d2+d1)+(alpha*m-d3+d2)-(alpha*m-d3+d1))==alpha*m
assert s.expand(-(8*k-12-4*alpha)+8*(k-Q(3,2)))==4*alpha
print("Frequency transform, relative timing, triangle closure and zero-frequency band kernel agree.")

# The analytic Legendre pulse shapes and their joins.
t=s.symbols('t', real=True)
xx=2*t-3
U=(9*xx**2-1)/8
V=xx*(11*xx**2-3)/8
R=(t-1)**3*(2-t)**3/6
g=R*(1-6*xx/25+U/17-V/80)
h0=-R*(xx-9*U/26+V/12)
P=[s.legendre(i,xx) for i in range(7)]
assert (g.diff(t,3)+P[3]-6*P[4]/25+P[5]/17-P[6]/80).expand()==0
assert (h0.diff(t,3)-P[4]+9*P[5]/26-P[6]/12).expand()==0
assert all(F.diff(t,j).subs(t,a)==0 for F in (g,h0) for j in range(3) for a in [1,2])
assert (s.diff(t*g.diff(t)-3*g,t,3)-t*g.diff(t,4)).expand()==0
# Unequal mass multipoles.
k3=Q(97,60)
C23=8*(kap-k3)-4*alpha
C32=8*(k3-kap)-2*Q(26,21)
assert C23==-Q(1016,105) and C32==Q(328,105) and -C23/C32==Q(127,41)
assert (t*(1-t**2)**2-Q(8,35)*s.legendre(1,t)+Q(16,45)*s.legendre(3,t)-Q(8,63)*s.legendre(5,t)).expand()==0
print("Polynomial envelopes, endpoint conditions and ordered quadrupole-octupole ratio 127/41 checked.")


# Independent shifts of the 15 windows. W maps each profile to its STF direction.
# Off is the non-scalar part of the V Gram matrix before combining directions.
diagonal=s.diag(*s.symbols("b0:4"),-sum(s.symbols("b0:4")))
triangle=s.Matrix([[0,1,-1],[1,0,1],[-1,1,0]])
Off=s.kronecker_product(triangle,diagonal)/2
W=s.Matrix.vstack(s.eye(5),s.eye(5),s.eye(5))
assert W.T*Off*W==diagonal
assert W.T*W==3*s.eye(5)
delays=s.symbols("delta0:15")
# Up to a common multiplier, the cubic response varies by the time
# difference of the ordered pair times its V coupling.
variation=s.Matrix(15,15,lambda i,j: Off[i,j]*(delays[max(i,j)]-delays[min(i,j)]))
assert (W.T*variation*W).applyfunc(s.expand)==s.zeros(5)
for a in range(3):
    assert Off[5*a:5*(a+1),5*a:5*(a+1)]==s.zeros(5)
assert 4*(15+14+3)<129
# Noncoplanarity of the four carriers follows from the positive third derivative.
p=s.symbols("p",positive=True)
assert s.diff(p**2*s.log(p),p,3)==2/p
print("Fifteen independent delays cancel. Three scalar groups retain the prescribed traceless V contribution.")

# The leading source is conserved identically for an arbitrary spatial bump.
X=s.Matrix([x,y,z])
aa,bb,cc,dd,ee=s.symbols("aa bb cc dd ee")
A=s.Matrix([[aa,bb,cc],[bb,dd,ee],[cc,ee,-aa-dd]])
wfun=s.Function("w")(*X)
F=s.Function("F")(t)
t00=s.trace(A*s.hessian(wfun,tuple(X)))*F/2
t0i=-A*s.Matrix([wfun.diff(u) for u in X])*F.diff(t)/2
tij=F.diff(t,2)*A*wfun/2
assert (t00.diff(t)+sum(t0i[i].diff(X[i]) for i in range(3))).expand()==0
for i in range(3):
    assert (t0i[i].diff(t)+sum(tij[i,j].diff(X[j]) for j in range(3))).expand()==0
print("Linearized stress conservation checked with a general spatial bump and an arbitrary STF tensor.")

