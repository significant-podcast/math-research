# Gravitational radiation and nonlinear memory

David S. Filippi, MD · 19–22 December 2026

Two quadrupole pulses can leave an interference signal in permanent gravitational memory even when their total radiated energy shows none. The main paper derives that signal at every monopole order and shows how to include long-lived elastic modes without waiting for the sphere to stop ringing.

<table>
  <thead>
    <tr><th align="left">Paper</th><th align="left">PDF</th><th align="left">TeX</th><th align="left">Verification</th></tr>
  </thead>
  <tbody>
    <tr><td><strong>Permanent Bondi Displacement Memory from Quadrupolar Radiation to All Monopole Orders</strong></td><td><a href="Permanent-memory.pdf">PDF</a></td><td><a href="Permanent-memory.tex">TeX</a></td><td><a href="../verification/gravitational-radiation/permanent-memory/">Checks</a></td></tr>
    <tr><th colspan="4" align="left">Supplementary Materials</th></tr>
    <tr><td>What gravitational radiation remembers</td><td><a href="Radiation-and-memory.pdf">PDF</a></td><td><a href="Radiation-and-memory.tex">TeX</a></td><td><a href="../verification/gravitational-radiation/radiation/">Checks</a></td></tr>
    <tr><td>Quartic gravitational memory</td><td><a href="Quartic-memory.pdf">PDF</a></td><td><a href="Quartic-memory.tex">TeX</a></td><td><a href="../verification/gravitational-radiation/quartic/">Checks</a></td></tr>
    <tr><td>An elastic source for quartic gravitational memory</td><td><a href="Elastic-source.pdf">PDF</a></td><td><a href="Elastic-source.tex">TeX</a></td><td><a href="../verification/gravitational-radiation/elastic/">Checks</a></td></tr>
    <tr><td>Gravitational memory without settling</td><td><a href="Memory-without-settling.pdf">PDF</a></td><td><a href="Memory-without-settling.tex">TeX</a></td><td><a href="../verification/gravitational-radiation/without-settling/">Checks</a></td></tr>
    <tr><td>Gravitational memory and the two limits</td><td><a href="Memory-and-the-two-limits.pdf">PDF</a></td><td><a href="Memory-and-the-two-limits.tex">TeX</a></td><td><a href="../verification/gravitational-radiation/two-limits/">Checks</a></td></tr>
    <tr><td>Global continuation of the canonical quadrupole</td><td><a href="Global-continuation.pdf">PDF</a></td><td><a href="Global-continuation.tex">TeX</a></td><td>—</td></tr>
    <tr><td>A retarded generator for monopole-dressed quadrupole memory</td><td><a href="Retarded-quadrupole.pdf">PDF</a></td><td><a href="Retarded-quadrupole.tex">TeX</a></td><td><a href="../verification/gravitational-radiation/retarded-quadrupole/">Checks</a></td></tr>
    <tr><td>Interior matching and the quadrupole response</td><td><a href="Interior-matching.pdf">PDF</a></td><td><a href="Interior-matching.tex">TeX</a></td><td><a href="../verification/gravitational-radiation/interior-matching/">Checks</a></td></tr>
    <tr><td>Dynamic tides and the quadrupole response</td><td><a href="Dynamic-tides.pdf">PDF</a></td><td><a href="Dynamic-tides.tex">TeX</a></td><td><a href="../verification/gravitational-radiation/dynamic-tides/">Checks</a></td></tr>
    <tr><td>Energy and lifetime of almost nonradiating elastic modes</td><td><a href="Weak-modes.pdf">PDF</a></td><td><a href="Weak-modes.tex">TeX</a></td><td><a href="../verification/gravitational-radiation/weak-modes/">Checks</a></td></tr>
  </tbody>
</table>

**Reading guide.** The [main paper](Permanent-memory.pdf) opens with the physical question and the two ways to specify the source. Sections V–VII derive the separated-pulse kernel and explain the extra 16 in the harmonic normalization. Section VIII gives the interference measurement. Sections IX–XIV treat the elastic sphere. Section XV states when null memory gives the total displacement.

Each TeX file is self-contained. Compile with a standard TeX Live installation using `latexmk -pdf <filename>.tex`.

[Computational verification](../verification/gravitational-radiation/) · [BibTeX for all 28 references](Permanent-memory.bib)

<details>
<summary>External sources cited in the main paper</summary>

The numbering follows the [references on pages 22–23](Permanent-memory.pdf#page=22). Entries 22–28 refer to supplementary manuscripts listed above.

| Ref. | Authors and paper | Use in the calculation |
|---|---|---|
| 1 | D. Christodoulou, [Nonlinear nature of gravitation and gravitational-wave experiments](https://doi.org/10.1103/PhysRevLett.67.1486) | Nonlinear displacement memory |
| 2 | A. G. Wiseman and C. M. Will, [Christodoulou's nonlinear gravitational-wave memory: evaluation in the quadrupole approximation](https://doi.org/10.1103/PhysRevD.44.R2945) | Quadrupole evaluation of the burst memory |
| 3 | L. Blanchet and T. Damour, [Hereditary effects in gravitational radiation](https://doi.org/10.1103/PhysRevD.46.4304) | Memory and scattering tails |
| 4 | M. Favata, [Post-Newtonian corrections to the gravitational-wave memory for quasicircular, inspiralling compact binaries](https://arxiv.org/abs/0812.0069) ([PDF](https://arxiv.org/pdf/0812.0069)) | Higher-order memory from the full flux |
| 5 | A. Edison and M. Levi, [Higher-order tails and RG flows due to scattering of gravitational radiation from binary inspirals](https://arxiv.org/abs/2310.20066) ([PDF](https://arxiv.org/pdf/2310.20066)) | Running of the squared quadrupole, Eq. (6.33) |
| 6 | A. Edison, [Parting gravity's tail: quadrupole tails at fifth order and beyond via integer partitions](https://arxiv.org/abs/2409.17222) ([PDF](https://arxiv.org/pdf/2409.17222)) | Fifth-order tail check, Eq. (5.8) |
| 7 | M. M. Ivanov, Y.-Z. Li, J. Parra-Martinez and Z. Zhou, [Resummation of universal tails in gravitational waveforms](https://arxiv.org/abs/2504.07862) ([PDF](https://arxiv.org/pdf/2504.07862)) | Universal tails and the quadrupole logarithm |
| 8 | A. Cipriani, A. Nagar, F. Fucito and J. F. Morales, [From the confluent Heun equation to a new factorized and resummed gravitational waveform for circularized, nonspinning, compact binaries](https://arxiv.org/abs/2602.08833) ([PDF](https://arxiv.org/pdf/2602.08833)) | Factorized linear waveform |
| 9 | L. Blanchet, G. Compère, G. Faye, R. Oliveri and A. Seraj, [Multipole expansion of gravitational waves: memory effects and Bondi aspects](https://arxiv.org/abs/2303.07732) ([PDF](https://arxiv.org/pdf/2303.07732)) | Angular law and Bondi balance |
| 10 | K. Mitman et al., [Computation of displacement and spin gravitational memory in numerical relativity](https://arxiv.org/abs/2007.11562) ([PDF](https://arxiv.org/pdf/2007.11562)) | Displacement memory and the mass aspect |
| 11 | D. Trestini and L. Blanchet, [Gravitational-wave tails of memory](https://arxiv.org/abs/2301.09395) ([PDF](https://arxiv.org/pdf/2301.09395)) | Radiative quadrupole in the memory integral |
| 12 | L. Blanchet, G. Faye, Q. Henry, F. Larrouturou and D. Trestini, [Gravitational wave flux and quadrupole modes from quasi-circular non-spinning compact binaries to the fourth post-Newtonian order](https://arxiv.org/abs/2304.11186) ([PDF](https://arxiv.org/pdf/2304.11186)) | Tail substitution and dimensional regularization |
| 13 | K. Cunningham et al., [Gravitational memory: new results from post-Newtonian and self-force theory](https://arxiv.org/abs/2410.23950) ([PDF](https://arxiv.org/pdf/2410.23950)) | Memory from first-order self-force amplitudes |
| 14 | S. Akhtar and R. Sturani, [Classical soft theorems meet the post-Newtonian expansion](https://arxiv.org/abs/2609.29895) ([PDF](https://arxiv.org/pdf/2609.29895)) | External soft limit and internal tails |
| 15 | L. Blanchet, [Post-Newtonian theory for gravitational waves](https://arxiv.org/abs/1310.1528) ([PDF](https://arxiv.org/pdf/1310.1528)) | Canonical multipolar iteration |
| 16 | T. Marchand, L. Blanchet and G. Faye, [Gravitational-wave tail effects to quartic non-linear order](https://arxiv.org/abs/1607.07601) ([PDF](https://arxiv.org/pdf/1607.07601)) | Radiative quadrupole through three mass insertions |
| 17 | L. Blanchet, G. Faye and F. Larrouturou, [The quadrupole moment of compact binaries to the fourth post-Newtonian order: from source to canonical moment](https://arxiv.org/abs/2204.11293) ([PDF](https://arxiv.org/pdf/2204.11293)) | Source moments and gauge moments |
| 18 | D. Trestini, F. Larrouturou and L. Blanchet, [The quadrupole moment of compact binaries to the fourth post-Newtonian order: relating the harmonic and radiative metrics](https://arxiv.org/abs/2209.02719) ([PDF](https://arxiv.org/pdf/2209.02719)) | Harmonic and radiative canonical moments |
| 19 | J. Parra-Martinez and Z. Zhou, [Priming black hole perturbations for the strong field](https://arxiv.org/abs/2612.17318) ([PDF](https://arxiv.org/pdf/2612.17318)) | Branch points of the angular momentum parameter |
| 20 | K. Martel and E. Poisson, [Gravitational perturbations of the Schwarzschild spacetime: A practical covariant and gauge-invariant formalism](https://arxiv.org/abs/gr-qc/0502028) ([PDF](https://arxiv.org/pdf/gr-qc/0502028)) | Zerilli–Moncrief master equation |
| 21 | C. O. Lousto, [Reconstruction of black hole metric perturbations from Weyl curvature II: the Regge–Wheeler gauge](https://arxiv.org/abs/gr-qc/0501088) ([PDF](https://arxiv.org/pdf/gr-qc/0501088)) | Metric reconstruction in Regge–Wheeler gauge |

</details>

Copyright © 2026 David S. Filippi, MD.
