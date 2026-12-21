# Information under a change of composition

Computational checks for [How much information survives a change of composition?](../../preprints/009-composition/Composition.pdf), Section 13.

## Reproduce the checks

Run from this directory with Python 3.9 or later and NumPy. The recorded run used CPython 3.12.16 and NumPy 2.3.5. All inputs are defined in the script. It uses no random sampling, network access or external data. Leave Python assertions enabled.

```sh
OPENBLAS_NUM_THREADS=1 python3 Composition-checks.py
```

The script exits successfully when all assertions pass. [verification.txt](verification.txt) contains the output of the 21 December 2026 run. The last digits of floating-point results can vary with the numerical libraries.

## Results

| Test | Expected result |
|---|---|
| Translation, dilation and affine ranks for periods 156, 24 and 72 | (8, 7, 156), (11, 9, 24), (6, 4, 72) |
| Stacked separate observations at period 156 | Rank 14, intersection dimension 1, additional dimension 142 |
| All sign words of lengths one through eight | 510 words checked |
| Alternating cyclic laws on 12 points with zero through three switches | Ranks 2, 11, 11, 11 |
| Exponential quadrature on 1,001 lags in [1, 128] | Maximum relative error below 1e-8 and agreement of both orders of block composition |
| Shared histories of lengths one through five | Singular values equal the inverse square roots of word probabilities, and collision probabilities equal (13/25) raised to the word length |

Integer elimination gives exact ranks for the sign example and the exhaustive sign enumeration. The shared-history collision check uses integer arithmetic. Fourier supports, the other matrix computations and quadrature use floating point. The rank tests use a relative threshold of 1e-9 for singular values or Gram eigenvalues and an absolute threshold of 1e-8 for the stacked matrix. The quadrature test includes the linear weight in the integrand, whereas the proof uses Gaussian quadrature for the weighted measure.

These checks concern finite examples. The asymptotic estimates and the infinite-dimensional statements depend on the proofs in the paper.
