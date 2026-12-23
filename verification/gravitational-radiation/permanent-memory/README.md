# Permanent Bondi Displacement Memory from Quadrupolar Radiation to All Monopole Orders

[Paper](../../../gravitational-radiation/Permanent-memory.pdf) · [TeX](../../../gravitational-radiation/Permanent-memory.tex) · [Python checks](Permanent-memory-checks.py) · [Recorded output](verification.txt)

## Reproduce the checks

Run these commands in this directory with Python 3. The recorded run used Python 3.12.16 and SymPy 1.14.0. Leave Python optimization disabled so that assertions run.

```sh
python3 -m pip install -r requirements.txt
python3 Permanent-memory-checks.py
```

The script takes no arguments or data files. A successful run exits with status zero and prints the seven lines in [verification.txt](verification.txt). The first two kernel numerators are 2520 and 20544. In the next two, `lag` denotes the logarithm of twice the finite-part scale divided by the pulse separation.

## Scope

- Sections II, III and VI give the angular decomposition, the energy bound and the axial and two-pulse observables.
- Section V supplies the coefficients of the logarithm of the retarded transfer. The script checks the first four separated-pulse kernels using these inputs.
- Sections VIII–XII motivate the damped oscillator check, the trapped residues and the leading cancellation of the radiation width.

The checks cover the algebra. They take the exterior transfer coefficients and elastic overlap formulas as inputs. The stellar boundary problem, the frequency survey and the late-time hypotheses for total displacement memory require separate analysis.
