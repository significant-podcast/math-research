# Collatz survival energy: computational checks

Companion to [A survival-energy characterization of the Collatz conjecture](../../preprints/008-collatz/Collatz-Survival-Energy.pdf).

The Python and C++ scripts, saved outputs and CSV data are extracted unchanged from the paper's checks bundle. Use Python 3.9 or later with SymPy. To check the printed table against the same LaTeX source without moving the polished manuscript, create a temporary working directory from this directory:

```sh
work=$(mktemp -d)
cp verify_paper.py audit.py shells.csv depths.csv verification.txt audit.txt "$work/"
cp ../../preprints/008-collatz/Collatz-Survival-Energy.tex "$work/"
(cd "$work" && python3 verify_paper.py > rerun.txt && diff -u verification.txt rerun.txt)
(cd "$work" && python3 audit.py > audit-rerun.txt && diff -u audit.txt audit-rerun.txt)
```

The saved shell data can be reproduced using a C++17 compiler and GMP development libraries:

```sh
mkdir -p rerun
g++ -std=c++17 -O3 shells.cpp -lgmpxx -lgmp -o rerun/run_shells
(cd rerun && ./run_shells 26 > shells.csv)
cmp shells.csv rerun/shells.csv
cmp depths.csv rerun/depths.csv
```

The exhaustive scan can take considerable time. shells.csv records first empty depths and witnesses; depths.csv records cardinalities by depth. The finite computations do not resolve the Collatz conjecture.

On 21 December 2026 the two Python checks were rerun and matched both saved outputs. The exhaustive C++ scan was not rerun during this upload.
