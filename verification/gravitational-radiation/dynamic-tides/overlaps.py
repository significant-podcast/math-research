"""Independent rational tests for coupling to a uniform strain command.

The candidate at a root of the two-by-two traction determinant is the
longitudinal column times the radial traction of the second column, less
the second column times the radial traction of the longitudinal column.
The two source functionals are U+3V (uniform command) and H U + 6 J V
(on-shell TT wave). The same majorant as ttmatter.py applies since the
products have degree at most three with norm bound 14*6*96*(1e7)^3.

Requires ttmatter.py in the same directory. Run without -O.
"""
from fractions import Fraction as F
from ttmatter import HJL, basis, conv, diff, interval, majorant

n = 110
A, B = basis(n)
err = majorant(n)
h, j, _ = HJL(n)


def at_negative(p):
    return [(-1)**i*v for i, v in enumerate(p)]


def cross(i):
    return diff(conv(A[i], B[2]), conv(B[i], A[2]))


u, v = cross(0), cross(1)
command = at_negative([a+3*b for a, b in zip(u, v)])
radiation = at_negative([a+6*b for a, b in zip(conv(u, h), conv(v, j))])
certificates = [
    ('0.9349645953960063912170636', '0.30520236465763105743',
     '-0.917266852514', '-0.847240569675', '0.046644297030'),
    ('1.756203320063026565313303', '0.017651871097251939894',
     '0.939740061996', '0.627111972544', '0.033583033168'),
    ('2.997002293419419756848329', '0.00000240887949931527',
     '-0.032614513939', '-0.001940188434', '0.000038868105'),
]

for omega, residue, drive, emit, damping in certificates:
    a = (F(omega)-F(1, 10**23))**2
    b = (F(omega)+F(1, 10**23))**2
    for poly, center in ((command, drive), (radiation, emit)):
        lo, hi = interval(poly, a, b, err)
        assert lo*hi > 0
        assert max(abs(x-F(center)) for x in (lo, hi)) < F(1, 10**12)
    lower = (F(residue)-F(1, 10**20))*a**2/5
    upper = (F(residue)+F(1, 10**20))*b**2/5
    assert max(abs(x-F(damping)) for x in (lower, upper)) < F(1, 10**12)
    print('Omega =', omega, 'drive =', drive, 'emit =', emit, 'residue*Omega^4/5 =', damping)
print('Overlap and linewidth-factor intervals passed at absolute tolerance 1e-12.')
