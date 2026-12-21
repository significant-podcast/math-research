from math import isqrt
M = 2096515707
for a in (32, 48, 72, 108, 162):
    for n in (5 + a*M, 7 + a*M):
        assert all(n % d for d in range(2, isqrt(n) + 1))
