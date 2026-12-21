"""Check the table, the included routine and the parity-swap calculations."""
from csv import DictReader
from fractions import Fraction
from pathlib import Path
import re

def F(n):
    return (3*n+1)//2 if n & 1 else n//2

def record(n, k):
    bits = []
    for _ in range(k):
        bits.append(n % 2)
        n = F(n)
    return bits

def inverse(bits):
    s, B = 0, 0
    modulus = 1 << len(bits)
    for i, bit in enumerate(bits):
        if bit:
            s += 1
            B = 3*B + (1 << i)
    return (-B * pow(3**s, -1, modulus)) % modulus

# This is the same verification routine as the one printed in Section 11.

def first_failures(n, X, cap=2048):
    x, s = n, 0
    A = B = None
    for j in range(1, cap + 1):
        bit = x & 1
        s += bit
        x = (3*x + 1)//2 if bit else x//2
        if A is None and 3**s < 2**j:
            A = j
        if B is None and x < X:
            B = j
        if (3*X + 1)**s < 2**(j-1) * X**s:
            assert A <= B <= j
            return A, B, j
    raise ArithmeticError("increase the step cap")

with open('shells.csv') as f:
    rows = {int(row['m']): row for row in DictReader(f)}
assert set(rows) == set(range(1, 27))
paper = Path('Collatz-Survival-Energy.tex')
if paper.exists():
    tex = paper.read_text()
    code = tex.split(r'\begin{verbatim}')[1].split(r'\end{verbatim}')[0]
    assert code in Path(__file__).read_text()
    tab = tex.split(r'\begin{tabular}{rrrrrr}')[1].split(r'\end{tabular}')[0]
    found = re.findall(r'^([0-9,&]+)\\\\', tab, re.MULTILINE)
    assert len(found) == 9
    for line in found:
        numbers = list(map(int, line.replace(',', '').split('&')))
        m = numbers[0]
        assert numbers == [int(rows[m][field]) for field in (
            'm','rank_at_m_plus_1','coefficient_zero','shell_zero',
            'relaxed_zero','relaxed_witness')]
    print("The 9 table rows and the printed routine agree with the supplied checks.")
for m, row in rows.items():
    for i, test in enumerate(('coefficient','shell','relaxed')):
        n = int(row[test+'_witness'])
        assert first_failures(n, 2**m)[i] == int(row[test+'_zero'])
assert record(3, 5) == [1,1,0,0,0] and record(19, 5) == [1,1,0,0,1]
assert inverse([1,1,1,0]) == 7 and inverse([1,0,1,1]) == 9
assert first_failures(3,2)[2] == 5
# 19 is outside I_1. Only the fixed parity filter applies to this translate.
for j in range(1,6):
    s = sum(record(19,j))
    assert 7**s >= 2**(j-1+s)
assert [n for n in [95592191,127456254,127456255] if first_failures(n,2**26)[1]>376] == [127456255]
print("All 78 witness checks and the short parity examples passed.")

# Exact arithmetic for the numerical margins in the proof of Theorem 7.1.
assert 2**15849 < 3**10000 < 2**15850
assert Fraction(194,100)**100 > 2**94
assert 3**5*Fraction(3,4)**40 < Fraction(5,1000)
rho_upper = Fraction(15850,10000)
for r in range(1,500):
    ones = (r + int(r > 6))//2
    assert r-2+Fraction(65,100)-rho_upper*ones > -Fraction(94,100)
for d in range(4,101):
    assert pow(3, 1 << (2*d-2), 1 << (2*d)) == 1

# Small instances of the swap identity, separate from the asymptotic
# construction. K and s here are small enough to form the full word.
for d in range(4,8):
    for c in range(1,6):
        s = 2**(2*d-2) - c
        w = [1]*(s-d) + [0,1]*(d-3) + [1,0]*3
        k = len(w)
        n = inverse(w)
        for j in range(4,d+1):
            v = w.copy()
            v[k-2*j:k-2*j+2] = [1,0]
            diff = (inverse(v)-n) % 2**k
            assert diff == (3**(c+j-1) * 2**(k-2*j)) % 2**k
print("Parity swap identities, modular powers and rational margins passed.")
