# Interior matching and the quadrupole response

[Paper](../../../gravitational-radiation/Interior-matching.pdf) · [TeX](../../../gravitational-radiation/Interior-matching.tex) · [Recorded output](results/)

## Reproduce the checks

Run in this directory with Python assertions enabled. The recorded run used Python 3.12.16 and SymPy 1.14.0. No external data are required.

```sh
python3 -m pip install -r requirements.txt
python3 verify.py
```

The [runner](verify.py) executes six scripts and replaces the six text files in [results/](results/) with their current output. Use a working copy to compare against the reference files. A successful run ends with `All checks passed. See results/ for full output.`

## Inputs and scope

- [material.py](material.py) checks the equilibrium traction equations, the static command correction and the travel time. The leading normalized tidal deformability is `309/826`.
- [normal.py](normal.py) constructs a matrix change of basis in rational arithmetic. It checks the first repeated logarithms and the radial exponent through degree ten.
- [polar.py](polar.py) checks the unfactored Zerilli series through powers six and fourteen in the two radial variables. It tests the freedom to choose resonant constants.
- [axial.py](axial.py) checks a Darboux conversion from the auxiliary Regge–Wheeler variable and the seventh- and eighth-order logarithmic terms.
- [jost.py](jost.py) integrates the exterior equation in decimal arithmetic. The three final estimates of the tidal coefficient are compared with `4/45` at absolute tolerances of `1e-11`, `1e-17` and `1e-22`. These differences are numerical diagnostics without certified rounding or truncation bounds.
- [exact.py](exact.py) uses the earlier harmonic prescription for a canonical quadrupole. The runner invokes `python3 exact.py 6` and checks the difference of −16 between fourth-order logarithmic coefficients. It parses the rational data in [radial.py](radial.py) without importing the optional numerical routines. The generated file can be rebuilt with `python3 derive.py` in a working copy.

These checks concern coefficient identities and the exterior radial equation. The energy estimates and stability of the coupled system require separate analysis.
