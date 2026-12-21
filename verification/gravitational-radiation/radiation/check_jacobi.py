#!/usr/bin/env python3
"""Exact symbolic checks of three finite algebraic identities. Requires SymPy."""
from sympy import Matrix, Rational, diag, eye, expand, kronecker_product, ones, symbols

I = eye(2)
D = diag(1, -1)
X = Matrix([[0, 1], [1, 0]])
J = D * X

# Use a symmetric velocity gradient L=Y A^{-1} on the open chart det A != 0.
A = Matrix(2, 2, symbols("a0:4"))
l, m, n, p, q = symbols("l m n p q")
L = Matrix([[l, m], [m, n]])
K = p*D + q*X
Y = L*A
variables = [*A, l, m, n]
dL = K - L**2
rates = [*Y, dL[0,0], dL[0,1], dL[1,1]]
def derivative(f):
    return expand(sum(f.diff(z)*rate for z, rate in zip(variables, rates)))

assert Y.applyfunc(derivative) == (K*A).applyfunc(expand)
a, c = A.det(), Y.det()
M = (Y*A.adjugate()).applyfunc(expand)
assert M == M.T
b = M.trace()/2
S = (M-b*I).applyfunc(expand)
s, h = S[0,0], S[0,1]
assert S == s*D + h*X
assert expand(a*c - b**2 + s**2 + h**2) == 0
state = Matrix([a, b, c, s, h])
rhs = Matrix([2*b, c, -2*(p*s+q*h), p*a, q*a])
assert state.applyfunc(derivative) == rhs.applyfunc(expand)
print("Five-coordinate area equations and null constraint verified.")

# The six interaction directions and four explicit brackets span sp(4,R).
kron = kronecker_product
omega = kron(J, I)
V = [kron(x,y) for x in (D,X,J) for y in (D,X)]
Z = kron(D,D) + 2*kron(X,X)
brackets = [Z*B - B*Z for B in (kron(X,D),kron(D,X),kron(J,D),kron(J,X))]
assert brackets == [2*kron(J,I)-4*kron(I,J), -4*kron(J,I)+2*kron(I,J),
                    2*kron(X,I), -4*kron(D,I)]
basis = V + brackets
assert all((B.T*omega + omega*B).is_zero_matrix for B in basis)
assert Matrix.hstack(*(B.reshape(16,1) for B in basis)).rank() == 10
print("Symplectic Lie algebra rank verified as 6 + 4 = 10.")

# Use the polarized quadratic form Q = ac - b^2 + s^2 + h^2.
G = diag(0, -1, 0, 1, 1)
G[0,2] = G[2,0] = Rational(1,2)
def ray(t):
    return Matrix([t**2, t, 1, 0, 0])

t, u, v = symbols("t u v", real=True)
B = Matrix.hstack(ray(t),ray(u),ray(v))
H = B.T*G*B
assert all(H[i,i] == 0 for i in range(3))
product = H[0,1]*H[1,2]*H[2,0]
assert expand(product - ((t-u)*(u-v)*(v-t))**2/8) == 0

print("Distinct free-ray triple product is positive.")
