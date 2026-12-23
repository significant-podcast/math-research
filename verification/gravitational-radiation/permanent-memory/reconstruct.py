"""Verify Section VI of Permanent Bondi Displacement Memory.

Reconstruct one physical solution from the Zerilli equation and three
homogeneous gauge columns. The four harmonic rows define the moment.
The script does not use the coupled harmonic radial system. In the notation
of Section VI, t is the local logarithm, eta is the subtraction point,
w in column() is the spatial gauge amplitude h, and unknown is V.

Martel and Poisson (gr-qc/0502028), Lousto (gr-qc/0501088, App. B).
"""
import sympy as s
from functools import lru_cache
from collections import defaultdict
R = s.Rational
t, m, eta = s.symbols('t m eta')
unknown = s.symbols('v_regular')
N = 4

# Store (mass order n, radial power p) -> polynomial in log radius.
class Jet(defaultdict):
    def __init__(self):
        super().__init__(lambda:s.S.Zero)
    def add(self, n, p, value):
        if n <= N and value != 0: self[n,p] += value
    def __add__(self, other):
        h = Jet()
        for a in [self,other]:
            for (n,p),f in a.items(): h.add(n,p,f)
        return h
    def __sub__(self, other):
        return self+other.by(-1)
    def by(self, coeff=1, power=0):
        """Multiply by coeff(m) times radius^power, with m=q/radius."""
        u = Jet()
        for j, a in enumerate(coeffs(coeff)):
            if a:
                for (n,p),f in self.items(): u.add(n+j,p+power-j,a*f)
        return u
    def D(self,shift=0):
        u = Jet()
        for (n,p),f in self.items(): u.add(n,p,(p+shift)*f+s.diff(f,t))
        return u
    def harmonic_radius(self):
        """Reexpand x = rho + q by Taylor's formula. t becomes log(rho)."""
        h = Jet()
        for (n,p),f in self.items():
            for j in range(N-n+1):
                h.add(n+j,p-j,f)
                f = ((p-j)*f+s.diff(f,t))/(j+1)
        return h

@lru_cache(None)
def coeffs(a):
    polynomial = s.series(a,m,0,N+1).removeO().expand()
    return [polynomial.coeff(m,j) for j in range(N+1)]

def inv(f,k):
    f = s.expand(f)
    if not f: return s.S.Zero
    if k == 0: return s.integrate(f,t)
    return s.expand((f-inv(s.diff(f,t),k))/k)

def scalar():
    # Z starts with 3/x^2. Here m=q/x.
    F = 1-2*m
    U = (24+24*m+36*m**2+18*m**3)/(F*(2+3*m)**2)
    h = Jet()
    for n in range(N+1):
        for p in range(-2-n,3-n):
            rhs = sum(coeffs(F**-2)[j] * h[n-j,p+j-2] for j in range(n+1))
            for j in range(1,n+1):
                f = h[n-j,p+j]
                rhs += coeffs(U)[j]*f - coeffs(2*m/F)[j]*((p+j)*f+s.diff(f,t))
            h[n,p] = inv(inv(rhs,p+2),p-3)
            if p == -2:
                h[n,p] += (3 if n==0 else 0)-h[n,p].subs(t,0)
    return h

def rw():
    # Vacuum reconstruction with ell=2 and time derivative equal to one.
    Z = scalar()
    F, lam = 1-2*m, 2+3*m
    K = Z.by((6+6*m+6*m**2)/lam,-1)+Z.D().by(F,-1)
    H = K.D()+(Z.by(3,-1)-K).by(lam/F)
    J = Z.D()+Z.by((2-6*m-3*m**2)/(F*lam))
    # The density has entries a*S, c*n_i*S, g*n_i*n_j*S before restoring harmonicity.
    G = -(1+m)**3/(1-m)
    a = (K+H).harmonic_radius().by(G)
    c = J.harmonic_radius().by((1+m)**2)
    g = (K-H).harmonic_radius().by(1-m**2)
    return a,c,g

G = -(1+m)**3/(1-m)
def coordinate(ell, source, singular_amplitude=0, regular=False):
    # Solve the inhomogeneous scalar equation for each gauge component.
    # Truncate by grade n+p. The spatial coordinate derivative can lower
    # grade by one. The free regular vector coefficient only affects the
    # first row at order n+3, so its unknown value at n=1 is retained.
    h = Jet()
    for n in range(N+1):
        for p in range(-4-n,3-n):
            f = h[n-2,p+2]
            rhs = source[n,p] + (p+2)*(p+1)*f+(2*p+3)*s.diff(f,t)+s.diff(f,t,2)
            rhs -= sum(coeffs(G)[j]*h[n-j,p+j-2] for j in range(n+1))
            value = inv(inv(rhs,p-ell),p+ell+1)
            if p == -ell-1:
                value += (singular_amplitude if n==0 else 0)-value.subs(t,0)
            if p == ell and regular:
                value += (-1 if n==0 else unknown)-value.subs(t,0)
            h[n,p] = value
    return h

def column(j):
    # j=0 is physical. j=1,2,3 are homogeneous harmonic gauge columns.
    a,c,g = rw() if j==0 else (Jet(),Jet(),Jet())
    su = a.by(1,2) + c.D(2).by(1,1)
    sw = c.by(1,2) + g.D(2).by(1,1)
    u = coordinate(2,su,int(j==1))
    v = coordinate(1,sw.by(R(2,5)),int(j==2),j==0)
    w = coordinate(3,sw,int(j==3))
    V = v+w.by(R(3,5))
    L = v.D(-1)+w.D(4).by(R(3,5))
    # Apply the Lie derivative of the background inverse metric density.
    A = a + V.by(-m*s.diff(G,m),-1)+L.by(G,-1)-u.by(G)
    B = g.by(R(1,3))+u.by(1-m*m/3)+L.by((1-m*m)/3,-1)+V.D(1).by(2*m*m/3,-1)
    C = c-u.D().by(1-m*m,-1)+u.by(2,-1)-w.by(G)
    E = g+V.by(4*m*m,-1)-w.by(2*m*m,-1)-u.by(m*m)-L.by(m*m,-1)-w.D().by(2*(1-m*m),-1)+w.by(6,-1)
    return [A,B,C,E]

def row(x,l,n):
    # Flat regular Bessel series in the Wronskian, differentiating before FP.
    total, factor = s.S.Zero,s.S.One
    for k in range(1+((5+n)-l-1)//2):
        j = l+2*k
        f = x[n,-1-j]
        total += factor*((2*j+1)*f-s.diff(f,t))/(2*l+1)
        factor /= 2*(k+1)*(2*l+2*k+3)
    return s.expand(total).subs(t,eta)

cols = [column(j) for j in range(4)]
W = [s.Matrix(4,4, lambda i,j: row(cols[j][i], (2,2,3,4)[i],n)) for n in range(N+1)]
print('Flat boundary matrix:',W[0])
assert W[0].det() != 0
inverse = W[0].inv()
result = [inverse*s.Matrix([-6,0,0,0])]
for n in range(1,N+1):
    result.append((-inverse*sum((W[k]*result[n-k] for k in range(1,n+1)),s.zeros(4,1))).applyfunc(s.expand))
print('Coefficients of the physical amplitude:',[x[0] for x in result])
physical_log = [s.S.Zero]
for n in range(1,N+1):
    physical_log.append(s.expand(result[n][0]-sum(k*physical_log[k]*result[n-k][0] for k in range(1,n))/n))
print('Log of the amplitude relative to the fixed scalar:',physical_log)
difference = [s.expand(f-f.subs(eta,0)) for f in physical_log]
print('Log shift with finite-part scale:',difference)
print('Difference from the scalar at order four:',s.expand(difference[4]+R(3390466,1157625)*eta))

# Short explanation for the excess over the scalar coefficient.
assert result[0] == s.Matrix([1,0,0,0]) and result[1]==s.zeros(4,1)
a,c,g = rw()
s_v = (c.by(1,2)+g.D(2).by(1,1)).by(R(2,5))
v = coordinate(1,s_v,0,True)
assert [s.expand(s_v[1,p]) for p in (-3,-1,1)] == [R(6,5),-R(23,5),R(101,20)]
assert v[1,-3] == R(3,10) and v[1,-1]==R(43,20)
assert v[0,0] == R(6,5) and v[0,1]==-1
assert v[1,1] == 4*t+unknown
assert all(W[k][:,0].diff(unknown) == s.zeros(4,1) for k in range(4))
assert W[4][:,0].diff(unknown)==s.Matrix([24,0,0,0])
assert physical_log[4].diff(unknown)==4
assert physical_log[2]==R(107077,9800)+R(214,105)*eta
assert physical_log[3]==-4
assert physical_log[4]==4*unknown-R(353788460099,7779240000)+R(15131534,1157625)*eta
assert difference == [0,0,R(214,105)*eta,0,R(15131534,1157625)*eta]
Z = scalar()
z4 = s.expand(Z[4,-2]/3-(Z[2,-2]/3)**2/2)
assert z4 == R(3390466,1157625)*t
assert s.expand(difference[4]+z4.subs(t,eta)) == v[1,1].diff(t)*physical_log[4].diff(unknown)*eta
print('Regular vector resonance:',v[1,1])
print('Sensitivity of the amplitude logarithm to v_regular:',physical_log[4].diff(unknown))
print('Flat matching, scalar scale shift, 4 x 4 excess, and full harmonic shift verified.')
