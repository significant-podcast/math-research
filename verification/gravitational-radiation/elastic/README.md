# Elastic verification

## Reproduction

With Python 3, SymPy, SciPy and NumPy installed, run from the extracted directory with assertions enabled.

```sh
python3 verify.py
```

The reference environment used Python 3.12.16, SymPy 1.14.0, NumPy 2.3.5 and SciPy 1.17.0. No network connection or external input data are required.

- `msolid.py` checks static equilibrium, the elastic bulk and surface polynomials, integrals for the quadrupole and retardation, angular contraction, delay weights and cancellation by the passive response.
- `mradial.py` checks the exterior series recurrences, resonance, news power and inverse transform coefficients.
- `test_exterior.py` integrates the exterior wave equation for the two boundary components with two numerical settings. It tests the resulting slopes against the predicted limit.
- `verification.txt` contains the complete reference output. The runner compares the symbolic output and reports any change to the numerical log after testing the numerical tolerances. Floating-point results can vary by platform.

The code checks identities and integrations. The arguments for regularity, asymptotic estimates and the conditions on the final state are in the manuscript. The numerical calculation covers the exterior only. There is no nonlinear material evolution or detector data in the archive.

