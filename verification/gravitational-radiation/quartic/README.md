# Quartic verification

## Reproduce

Use Python 3 with SymPy, tested with Python 3.12.16 and SymPy 1.14.0. Run from this directory with assertions enabled.

```sh
python3 verify.py
```

The runner checks the complete output against verification.txt and regenerates the pulse plot in an isolated directory. Numeric certificates use rational comparisons. The displayed decimal labels and plot coordinates are for readability. Printed approximations that round closely can coincide even where the rational endpoints differ.

- qphysics.py checks the STF angular map, retarded and Fourier kernels, ordered multipoles, pulse shapes, triangle, fifteen-delay cancellation and linearized conservation.
- qjoint.py certifies individual and common projection errors. In the news section the output labels K2 and K3 refer to powers after integration by parts.
- qnull.py certifies the constrained optima and the explicit pair, including the conditioning inequalities.
- check_joint_memory.py verifies the entropy and crossing intervals. It only needs the Python standard library.
- qplot.py generates pulse-plot.tex using the rounded display value of the null ratio. Use the exact integral ratio for the theorem.

The tests certify algebra and bounds within the specified assumptions. The analytical arguments, in particular existence of the smooth interpolants and use of the cited tensor theorems, are given in the manuscript.

