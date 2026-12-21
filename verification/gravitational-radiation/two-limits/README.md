# Two limits verification

## Reproduce the calculations

Run the following in this directory after extraction. The checks were run in Python 3.12 with SymPy 1.14.0. Do not enable Python optimization, which disables assertions.

    python3 -m pip install -r requirements.txt
    python3 verify_limits.py

The runner compares the resulting statements with verification.txt. Each Python script can also be run independently.

* check_mass.py derives the principal stress and cone restrictions from the constitutive law. It also checks the kinetic margin, the curvature Hessian symbol and the static linear cancellations.
* check_master.py computes the Einstein tensor variation directly in flat retarded coordinates. It checks the sourced scalar equation for arbitrary radial and time functions in the axisymmetric harmonics of degrees two and four, with exact angular dependence.
* check_cone.py verifies the cone scale integrals. It also checks a separate Dirichlet-tube version of the flat kernel with its delayed transient. The manuscript uses the simpler smooth cutoff and full cone, so that transient is not required for the proof.
* check_limits.py independently verifies the mixed angular weight, the calibrated lag coefficients, full cone moments and a moving pulse in the centered quotient.

These calculations test algebra. They do not establish global bounds for an Einstein–elastic solution, a radiating spectral measure, gauge existence or stability. No simulation of the star is included.

