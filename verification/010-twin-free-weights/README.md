# Twin-free weights and marked divisor sums

Checks for [the communication](../../preprints/010-twin-free-weights/Twin-free-weights.pdf), Sections 3 through 5.

## Reproduction

Run from this directory with Python 3.10 or later, NumPy and assertions enabled. The 22 December 2026 run used CPython 3.12.16 and NumPy 2.3.5. All inputs are in the script. The largest factor sieve allocates an array of 48,000,001 signed 32-bit integers.

```sh
OPENBLAS_NUM_THREADS=1 python3 Twin-free-weights-checks.py
```

The expected final line is `All checks passed.` The complete run is in [verification.txt](verification.txt). Floating-point output can vary in its last digits.

## What is checked

- The program checks the product inequalities for the upper and lower inclusion-exclusion sums on 3,993 triples of band counts. It checks the geometric level budget at four values of the sieve ratio and the bound 1/11 on a finite rational grid.
- Gauss–Legendre quadrature at orders 20 and 38 agrees to within 1e-12 for each reported quantity. The integral for the smallest left prime is split at 0.3. The one-sided sufficient threshold in Proposition 4.1 is approximately 0.39961340776. The value printed as `reference` is a product of separate densities.
- Exact factorization and integer exponent comparisons enumerate the three finite windows in Section 5. A second pass checks the redistributed weight at each left prime and the net change in all sixteen midpoint classes using rational arithmetic. The unweighted counts of six-prime tuples are 49, 191 and 808.
- The diagonal and off-diagonal counts in the output concern only the finite six-prime tuples with their substitute marks, before multiplying by the squared normalization. They do not evaluate the full weighted off-diagonal sum of Section 4.

The finite test uses the band {5, 7, 11, 13}, a least-factor cutoff of 5, no lower bound on the number of factors and no cap on added weight. The pointwise asymptotic cap, distribution estimates and limiting inequalities depend on the proofs. These computations imply no conclusion on the infinitude of twin primes.
