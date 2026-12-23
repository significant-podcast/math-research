# Permanent Bondi Displacement Memory from Quadrupolar Radiation to All Monopole Orders

[Paper](../../../gravitational-radiation/Permanent-memory.pdf) · [TeX](../../../gravitational-radiation/Permanent-memory.tex) · [Python checks](Permanent-memory-checks.py) · [Recorded output](verification.txt)

## Reproduce the calculations

The recorded runs used Python 3.12.16 and SymPy 1.14.0. Run these commands from this directory with assertions enabled. None of the three scripts needs an input file or network access.

```sh
python3 -m pip install -r requirements.txt
python3 Permanent-memory-checks.py
python3 reconstruct.py
python3 audit_kernel.py
```

| Script | Recorded output | What it verifies |
|---|---|---|
| [Permanent-memory-checks.py](Permanent-memory-checks.py) | [verification.txt](verification.txt) | Angular projection, sharp bound, pulse observables, four separated kernels with the harmonic coefficients supplied, and a damped oscillator work identity |
| [reconstruct.py](reconstruct.py) | [reconstruction.txt](reconstruction.txt) | Section VI, including all four Wronskian rows and the independent evaluation of Eq. (13) |
| [audit_kernel.py](audit_kernel.py) | [kernel.txt](kernel.txt) | The scalar logarithm, both calibrated fourth-order kernels, Eq. (15), and the angular identity |

All three scripts should exit successfully. The first two kernel numerators are 2520 and 20544. In the two kernel scripts, `lag` and `z`, respectively, denote the logarithm of twice the finite-part scale divided by the pulse separation.

## Independent reconstruction

The reconstruction starts with the even quadrupole master equation and reconstructs the metric in Regge–Wheeler gauge. It solves three scalar coordinate equations and applies the prescribed harmonic finite parts. It uses no tables or code from the coupled harmonic calculation. The moment convention is shared by design.

The regular spatial coordinate term is `4*t + v_regular` with `t = log(rho)`. Its free constant is held fixed while `eta = log(p*r0)` varies. The response of the fourth-order amplitude logarithm to that constant is 4. After the full matrix elimination the expected difference from the scalar slope is `16*eta`. The sign reverses for the ratio of the matched transfer to the harmonic one.

## Interpretation

The two rational constants in the calibrated fourth-order kernel are 1671092384/49 and 2382337184/49. The kernel check holds the analytic quadratic term fixed and separately verifies its cancellation from the combination of the third and fourth coefficients. This comparison cannot determine the analytic dispersion of a particular body.

These are symbolic checks. The stellar boundary problem, the weak-mode survey and the hypotheses for identifying total displacement with null memory require separate analysis. See the [supplementary calculations](../).
