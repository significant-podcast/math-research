# A retarded generator for monopole-dressed quadrupole memory

[Paper](../../../gravitational-radiation/Retarded-quadrupole.pdf) · [TeX](../../../gravitational-radiation/Retarded-quadrupole.tex) · [Recorded output](verification.txt)

## Reproduce the checks

Run in this directory with Python assertions enabled. The recorded run used Python 3.12.16, SymPy 1.14.0, NumPy 2.3.5 and SciPy 1.17.0. All input coefficients are in the scripts.

```sh
python3 -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
python3 audit.py
python3 verify.py
```

The [audit output](audit-results.txt) reports a gauge map of rank six and the Zerilli identity over the rational function field. The verification prints the first four positive-lag kernels, beginning with numerators 2520 and 20544, and ends with `Numerical cross-checks passed.` To omit the numerical integration, run `python3 verify.py --fast`. The numerical results can vary in their last digits.

## Inputs and scope

- [derive.py](derive.py) differentiates the vacuum reduced Ricci equation in a Cartesian harmonic basis. Its generated [radial.py](radial.py) is included. To regenerate it, run `python3 derive.py` in a working copy. This overwrites the local `radial.py`. Elapsed times in [generation.txt](generation.txt) depend on the machine.
- [audit.py](audit.py) checks the residual coordinate modes, three divergence equations and the even-parity Zerilli equation using exact linear algebra.
- [exact.py](exact.py) computes four finite-part Wronskians. In its output, `t` denotes the logarithm of the product of the Laplace frequency and the finite-part scale. The single logarithm at sixth order retains unknown regular coefficients.
- [verify.py](verify.py) checks the rational coefficients and transforms the tail formula in Eq. (4.8) of the paper by Marchand, Blanchet and Faye cited in the manuscript. In the kernel row, `t` denotes the logarithm of twice the finite-part scale divided by the pulse separation.
- [connect.py](connect.py) integrates the outgoing radial system and extracts coefficients on two mass circles. The numerical checks compare the low orders and the higher-order scale differences with the symbolic values, using a maximum absolute tolerance of `2e-5`.

The numerical comparisons are diagnostics. They provide no interval guarantee or proof of convergence at arbitrary frequency.
