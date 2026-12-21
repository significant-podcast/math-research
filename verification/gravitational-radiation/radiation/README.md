# Radiation verification

## Reproduce the finite calculations

Tested with Python 3.12.16 and SymPy 1.14.0. Use an environment with SymPy installed. The included runner starts each check in a separate process with assertions enabled. In the extracted directory run

```sh
python3 run_checks.py
```

The expected text is in `verification.txt`. Some enumeration order or formatting can vary by Python version. These are deterministic calculations on exact integers, rational numbers, algebraic quantities or symbolic polynomials.

| File | Scope |
| --- | --- |
| check_radiation.py | Tail coefficients, angular mean and positivity |
| check_memory.py | Harmonic and polarization calculations |
| check_entropy.py | Certified spectral bounds and crossing exponent |
| check_jacobi.py | Area equations, null invariant and Lie brackets |

These deterministic checks support the finite calculations of the manuscript. They do not establish the nonlinear evolution or prove the cited external theorems.

