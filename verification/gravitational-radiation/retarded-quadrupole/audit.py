"""Exact independent checks of the even J=2 radial equations.

Run with Python 3 and SymPy, with the generated radial.py beside this file.
All identities are over Q(m,rho), m=M/r and rho=z*r, with harmonic radius r.
Distances below are in units of 1/z.  Write D = rho*d/d rho at fixed M*z.
These checks test the local wave equations, not the finite-part prescription
or the inverse Laplace transform.
"""
import ast
from pathlib import Path

import sympy as s
from sympy.polys.matrices import DomainMatrix

m, r = s.symbols('m rho')
field = s.QQ.frac_field(m, r)


def coeff_D(expr):
    """Apply D to coefficients only.  D m = -m and D rho = rho."""
    return r*expr.diff(r) - m*expr.diff(m)


def rat(matrix):
    """Convert to exact rational functions of both variables."""
    return DomainMatrix.from_Matrix(matrix.applyfunc(s.factor)).convert_to(field)


def radial_matrix():
    """Read symbolic fractions from the generated file before Python division."""
    source = Path(__file__).with_name('radial.py').read_text()
    data = {}
    for node in ast.parse(source).body:
        if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name):
            name = node.targets[0].id
            if name in ('den', 'terms'):
                data[name] = s.sympify(ast.get_source_segment(source, node.value))
    denom = sum(v*m**i for i, v in enumerate(data['den']))
    lower = s.zeros(7, 14)
    for i, j, a, b, value in data['terms']:
        lower[i, j] += value*m**a*r**b
    return s.eye(14)[7:, :].col_join(lower/denom)


# Each component is a row on the state (f,Df).  The angular ordering is that
# of derive.py: 00, two 0i components, trace, then the three STF ij components.
unit = s.eye(14)
a, b, c, d, e, f, g = [unit[i, :] for i in range(7)]
da, db, dc, dd, de, df, dg = [unit[i, :] for i in range(7, 14)]
H = s.Matrix.vstack(
    r*a + db-b + 3*(dc+4*c)/5,
    r*c + dd-2*d + (df-2*f)/3 + 4*(dg+5*g)/7,
    r*b + 2*(dd+3*d)/5 + de + 7*(df+3*f)/15,
)


def check_gauge(y, h):
    """Map all three residual harmonic-coordinate solutions into the state."""
    # xi^0 = u S, xi^i = v A_ij n_j + w (n_i S - 2 A_ij n_j/5),
    # S = A_ij n_i n_j.  Each Cartesian coordinate solves the scalar
    # Schwarzschild equation with the indicated orbital degree.
    u, v, w, du, dv, dw = [s.eye(6)[i, :] for i in range(6)]
    G = -(1+m)**3/(1-m)
    T = s.eye(6)[3:, :].col_join(s.Matrix.vstack(*[
        (-(1+m*m)*dp + (ell*(ell+1) - G*r*r)*p)/(1-m*m)
        for ell, p, dp in [(2, u, du), (1, v, dv), (3, w, dw)]
    ]))

    # Lie derivative of the weight-one inverse metric density.  Here V
    # measures the radial shift and L/r the spatial divergence.
    B, dB = v-2*w/5, dv-2*dw/5
    V, dV = v+3*w/5, dv+3*dw/5
    L = dv-v + 3*(dw+4*w)/5
    aa = coeff_D(G)*V/r + G*(L/r-u)
    Z = (1-m*m)*du-2*u
    bb = -(2*u+2*Z/5)/r - G*v
    cc = -Z/r-G*w
    dd0 = (2*m*m*V/r + (3-m*m)*(u+L/r) - 2*L/r + 2*m*m*dV/r)/3
    gg = m*m*(4*V-2*w)/r - m*m*(u+L/r) - 2*((1-m*m)*dw-3*w)/r
    ff = (-(1-m*m)*(dB-B)-2*w)/r + 2*gg/7
    ee = -2*B/r + 2*ff/3 - 2*gg/35
    P = s.Matrix.vstack(aa, bb, cc, dd0, ee, ff, gg)
    # The state map X sends (xi,Dxi) to (f,Df). Its derivative along all
    # scalar solutions must equal the full gravitational radial equation.
    X = P.col_join((coeff_D(P) + P*T).applyfunc(s.factor))
    x = rat(X)
    assert x.rank() == 6
    assert (h*x).is_zero_matrix
    assert (rat(coeff_D(X)) + x*rat(T) - y*x).is_zero_matrix
    print("Gauge map has rank 6. All three constraints and all seven "
          "second-order field equations vanish identically.", flush=True)
    return x


def check_zerilli(Y, y, h, gauge):
    """Use Martel & Poisson, arXiv:gr-qc/0502028, Eqs. (4.23)-(4.26)."""
    # R is the dimensionless areal radius. U and V are radial and tangential
    # traces of the spatial gothic field, C and L the angular coefficients.
    A = 1+m
    F = (1-m)/A
    M = r*m
    R = A*r
    U = d+e+2*f/3+12*g/35
    V = 3*d-U
    C = (e+f/3-8*g/35)/2
    L = (e-2*f/3+2*g/35)/2
    # Undo density trace reversal and express the spatial metric perturbation
    # in the even-parity spherical basis.
    tau = -F*a+U/F+A**2*V
    pRR = (tau/(2*F)-U/F**2)/A**2
    K = (tau/A**2-V)/2
    jR = -r*C/F
    G = -L
    Lam = 4+6*M/R
    # The gauge-invariant master scalar after eliminating the gauge vector.
    Z = (R/3*(K+3*G+2*F/Lam*(F*pRR-A*(coeff_D(K)+K*Y)-6*jR/R))).applyfunc(s.factor)
    potential = 2*F*(12*R**3 + 12*M*R**2 + 18*M**2*R + 9*M**3)/(R**3*(2*R+3*M)**2)
    z, z1, z2 = [rat(row) for row in (Z, coeff_D(Z), coeff_D(coeff_D(Z)))]
    dz = z1+z*y
    ddz = z2+(z1*y)*2+z*(rat(coeff_D(Y))+y*y)
    assert (z*gauge).is_zero_matrix and (dz*gauge).is_zero_matrix
    # d/dR_* = (F/rho) D.  A residual vanishing on the constraint subspace
    # belongs to the row span of H and the total derivative D H.
    star = F/r
    residual = (ddz*field.from_sympy(star**2)
                + dz*field.from_sympy(star*coeff_D(star))
                - z*field.from_sympy(1+potential))
    constraints = h.vstack(rat(coeff_D(H)) + h*y)
    assert constraints.rank() == 6
    assert constraints.vstack(residual).rank() == 6
    assert constraints.vstack(z).vstack(dz).rank() == 8
    print("Zerilli equation verified over Q(m,rho). Constraint rank is 6, "
          "remains 6 after adding the residual and rises to 8 after adding "
          "the two independent master data. Both annihilate the gauge map.")


if __name__ == '__main__':
    Y = radial_matrix()
    y, h = rat(Y), rat(H)
    gauge = check_gauge(y, h)
    check_zerilli(Y, y, h, gauge)
