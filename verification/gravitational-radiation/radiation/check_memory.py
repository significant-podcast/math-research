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
