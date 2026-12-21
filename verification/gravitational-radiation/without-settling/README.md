# Without settling verification

## Reproduce the checks

Use Python 3 with NumPy, SciPy and SymPy, tested on Python 3.12.16 with NumPy 2.3.5, SciPy 1.17.0 and SymPy 1.14.0. Extract the entire folder and run the following from it with assertions enabled.

```sh
python3 verify.py
```

The runner compares output with verification.txt. Last digits and solver tolerances can vary by platform. The tests check the following parts of the report.

- check_radial.py bounds Bessel functions, the free radial root, traction determinant, overlap and quadratic driving coefficient by rational interval arithmetic.
- check_signal.py verifies angular identities, the scattering inequality coefficients, the static variation, the delay constants and the window correction. The projection example uses numerical quadrature.
- initial_data.py solves the nonlinear radial constraint, including the matched outer collar. It checks the mass slope and surface traction.
- check_exterior.py integrates the real exterior Dirichlet wave equation at two multipole degrees, four frequencies and two outer radii. It tests the low-frequency scaling.

These are reproducible checks within the specified models. They do not evolve the full nonlinear nonspherical system. The proof of the Green function bounds, interior hypotheses, order of limits and regularity questions must be assessed separately.

