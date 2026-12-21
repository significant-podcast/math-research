# Weil multiplicity: computational checks

Companion to [Spectral multiplicity and first variation for the scalar Weil form](../../preprints/004-weil-spectral-theory/Weil-Multiplicity.pdf).

These scripts and recorded outputs are extracted unchanged from the manuscript's source-and-checks bundle. The original runs used Python 3.12.16 and python-flint 0.9.0; the pinned dependencies are in requirements.txt. Run from this directory:

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 phase_test.py > phase-rerun.txt
python3 scalar_gram.py > gram-rerun.txt
python3 degree_check.py > degree-rerun.txt
diff -u phase_test.txt phase-rerun.txt
diff -u scalar_gram.txt gram-rerun.txt
diff -u degree_check.txt degree-rerun.txt
```

Last-digit differences in printed enclosures can depend on the build. The phase and Gram checks concern local brackets and finite prime sums; the degree check tests factorial-basis matrix identities. They do not prove RH or exhaust the zeros. These checks were not rerun for this archive upload.
