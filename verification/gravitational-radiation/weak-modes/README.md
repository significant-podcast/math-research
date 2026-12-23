# Energy and lifetime of almost nonradiating elastic modes

[Paper](../../../gravitational-radiation/Weak-modes.pdf) · [TeX](../../../gravitational-radiation/Weak-modes.tex) · [38-place output](report.txt) · [48-place output](precision.txt)

These checks reproduce the finite calculation in Sections X–XII and the numerical input to Section XIII. The homogeneous sphere has shear ratio 1/8 and bulk ratio 1/4.

## Reproduce the certificate

Use Python 3.10 or newer with assertions enabled and a C++17 compiler. The tested versions are CPython 3.12.16 and GCC 14.2.0. The Python code uses only the standard library. The scripts compile the integer sweep in a temporary directory, using `c++` by default. Set `CXX` to the compiler path if necessary.

Run from this directory. Both commands scan 20 billion longitudinal indices and can run without printing progress during the sweep. The second run increases the decimal precision of the interval arithmetic from 38 to 48 places and extends the elementary function series.

```sh
python3 lifetimes.py > run-38.txt
diff -u report.txt run-38.txt
python3 precision.py > run-48.txt
diff -u precision.txt run-48.txt
```

Each script should exit successfully and print `Verified` on its final line. Each comparison should be silent. In each report the exponent following a bracket applies to both endpoints.

## Expected results

The calculation isolates 11,145 free roots below 8,000. At higher frequencies, through 40 billion, it tests 3,199 longitudinal and 620 transverse windows. The fundamental minimizes the scaled coupling squared, `x^8 b^2`. Longitudinal center index 16,728,799,498 minimizes the leading damping rate. That index labels a center in one branch of the spectrum, not a position in the combined list of roots.

## How the checks work

- `target.py` and `sweep.cpp` select longitudinal candidates using the necessary phase inequality of Section XI. The C++ loop uses integer arithmetic throughout.
- `physical.py` generates transverse candidates by reducing the integer norm, checks disjointness of the combined windows and tests both frequency cutoffs.
- `gaps.py` encloses determinants and their derivatives, excludes small positive frequencies by a series bound and contracts root intervals. Opposite endpoint signs and a strictly signed derivative certify each accepted root.
- `lifetimes.py` evaluates the surface direction, integrated weight and radiation rate at each enclosed root. Exact fractions avoid underflow. The half-energy time uses the series for twice the inverse hyperbolic tangent at 1/3 with a geometric remainder.
- `precision.py` reruns the computation in an isolated copy at higher precision with the same integer sweep.

## Error allowance in the integer filter

Set `A = sqrt(5/12)`, `B = sqrt(10/3)`, `s = sin(pi t)` and `c = cos(pi t)`. The phase test measures the distance of `(B-A)n - 1/2 - delta(An)` to the nearest integer, where

    delta(t) = atan((sqrt(2)-1) s c / (1+(sqrt(2)-1)s²))/pi.

The periodic correction has absolute value below 1/8. Bounds on its first two derivatives are 1 and 5. The argument of the arctangent has absolute value below 1/4, so the alternating series gives an explicit error bound.

The two integer steps are the floors of `2^64` times A and B−A, reduced modulo `2^64`. The error of each step at index n is below `n / 2^64` on the circle. The code interpolates a table of `M = 2^14` cells with 20 additional phase bits, in units of `2^-40`. The total bound checked by `target.py` is

    5/(8M²) + 3/2^40 + 1/(M 2^20) + 3(2·10^10)/2^64 < 8·10^-9.

A slack of 8,800 units of `2^-40` covers this error and the truncation of the threshold. The raw residue lies between −5/8 and 5/8. At n ≥ 256 a distance at most 64/n from an integer can only be near zero in this representation. Smaller indices pass unconditionally. The first index in each dyadic block sets the conservative threshold for the block.

## Scope

The completeness of the search uses the analytic exclusion in Section XI. The reports list runners-up among the evaluated candidates only. The bounds apply to the free spectrum through the stated cutoff. They do not determine the damping rate at a specified positive compactness or establish the all-order expansion.
