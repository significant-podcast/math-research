# Arithmetic parity: finite verification

Companion to [Arithmetic parity and the information content of spectral observables](../../preprints/005-arithmetic-parity/Arithmetic-Parity.pdf).

The original checks.py and checks.txt are extracted unchanged from the paper's source-and-checks bundle. Use Python 3.11 or newer, from this directory:

```sh
python3 checks.py > rerun.txt
diff -u checks.txt rerun.txt
```

The rerun on 21 December 2026 matched the saved output exactly. These are finite combinatorial examples, Euler-factor calculations, tensor signs and fibre tests; they establish no asymptotic claim.
