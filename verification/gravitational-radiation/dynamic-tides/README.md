# Dynamic tides and the quadrupole response

[Manuscript](../../../gravitational-radiation/Dynamic-tides.pdf) · [TeX](../../../gravitational-radiation/Dynamic-tides.tex) · [Reference reports](results/)

## Reproduce the checks

The scripts use Python 3.12.16, SymPy 1.14.0 and mpmath 1.3.0. Run the following commands in this directory with Python assertions enabled. The scripts contain all model parameters and input data. They run offline after installation.

```sh
python3 -m pip install -r requirements.txt
python3 verify.py
```

The runner checks eleven programs in sequence. It stops on failure and writes each completed program’s output to its own text file in `results/`, replacing the corresponding reference report. On success it prints `All programs completed. Output saved in results/.` To compare a rerun against the committed reports, run `git diff -- results/` in a clean checkout.

The reports give seven simple roots in separate brackets through ωR = 6, each with two nonzero couplings. The two gauge calculations agree through p¹⁰. The independent field check covers all seven bulk equations and both surface conditions.

To regenerate the two figures, run `python3 draw.py`. It writes `figure.tex`. Both plots are already embedded in the manuscript.

## Evaluate the leading response

The Laplace frequency is p = zR. With p = −0.6i, the first mass coefficient is 0.6189518774499871 and the strain response with the surface time shift removed is 1.585715500875984.

```python
from response import evaluate, mp

mp.mp.dps = 55
p = mp.mpc(0, "-0.6")
F, command, traction = evaluate(p)
print("First mass coefficient", mp.nstr(F, 16))
print("Command response", mp.nstr(command, 16))
print("Traction determinant", mp.nstr(traction, 16))
```

The evaluator uses 85 terms by default. For large |p| or near a pole, increase the term count and precision and compare successive results. The leading response diverges at a pole. Near zero, the series in the manuscript avoids subtractive cancellation. For positive real p, `front(p)` evaluates the scaled response by Bessel functions and radial quadrature.

## What each calculation checks

- `normal.py` checks the exterior normalization and the exponent in Eq. (178) of the paper cited as reference 7.
- `ttmatter.py`, `zeros.py` and `overlaps.py` use rational bounds for the three poles and two cancellations through ωR = 3, including the pole weights and couplings.
- `modes.py` encloses the first seven frequencies, evaluates normalized spectral weights and bounds the remaining tails. Its header explains the normalization of the second column.
- `polarstar.py` computes the Einstein tensor in Regge–Wheeler gauge, the leading mass response, the surface jump and the Wronskian integral. `transfer.py` reads the resulting report, compares the two gauges and checks the logarithm and linewidth formulas.
- `static2.py` and `coeff2.py` compute the second compactness corrections in the static and dynamic problems. `verifycoeff.py` substitutes the resulting profiles into the covariant equations and the two surface identities.
- `response.py` evaluates the leading response and checks its scaled asymptote on the positive real Laplace axis. `draw.py` uses this evaluator.

These calculations test the series, matching conditions and finite spectral enclosures. The energy and time-domain arguments require separate proofs. The frequency brackets apply to the leading mass coefficient. They do not enclose the resonances of a star at finite compactness.
