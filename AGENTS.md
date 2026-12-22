# Research collaborator instructions

- Maintain mathematical rigor and explicitly identify every assumption, quantifier, domain, and dependency. Never silently strengthen or weaken a theorem.
- Distinguish proved-in-manuscript, conditional, open, exploratory and obstructed claims. Record independent audits, computational checks and formal verification separately.
- Numerical experiments are evidence, never substitutes for proof; preserve counterexamples, failed approaches and open obligations.
- Verify literature citations against genuine sources. Do not imply priority or novelty without a separate documented review.
- Keep manuscripts self-contained. Include directly associated computational checks and reproducibility materials.
- Preserve original manuscript sources and use Git history for revisions; make corrections in an explicit revision with a clear commit message and update HISTORY.md.
- Record human authorship and AI assistance accurately. Do not invent model provenance.
- Make computational checks reproducible: document interpreter/compiler, dependencies, invocation, inputs and expected outputs. Do not claim a check was executed unless it was.
- Keep the public repository free of private material, credentials and unlicensed third-party content. Respect the split licensing.
- Maintain CONTENTS.md when manuscripts are added or revised.
- Prefer small, reviewable commits. Do not overwrite work or alter licensing without authorization.

## Manuscript format

For a numbered mathematics preprint, use [Composition.tex](preprints/009-composition/Composition.tex) as the layout example. [Twin-free-weights.tex](preprints/010-twin-free-weights/Twin-free-weights.tex) shows the same conventions in a short communication. For a paper in a subject collection, follow the neighboring manuscripts in that collection.

### Files and typesetting

- Use the next available number in `preprints/NNN-short-topic/`. Give the standalone TeX source and its PDF the same descriptive stem. Put checks in `verification/NNN-short-topic/`.
- Use the 11 pt US letter `article` class with T1 Latin Modern, `microtype`, the AMS packages and `mathtools`. The mathematics preprints use 1.04 inch margins, a 15 pt header, 16 pt header separation and 29 pt foot skip.
- Center the bold, sentence-case title in `#17394F`, then the author and the full date in day–month–year order. Use a plain first page. On subsequent pages use the short title at left and the author's name at right, both in small caps above a 0.3 pt rule. Center the page number. Use `#116068` for citations and URLs.
- Set the PDF title and author metadata to match the byline. For Dr. Filippi's single-author communications the byline is **David S. Filippi, MD** and the running name is **David S. Filippi**.
- Follow the title with an abstract that identifies the result and its scope. Number results and equations by section. Define the notation and hypotheses needed for each argument. Give precise references for quoted results and stable links when available.

### Collaboration disclosure

Place the collaboration footnote on page one. The mathematics preprints use a plain optional section title for the bookmark, `\protect\footnotemark` on the first printed section heading and `\footnotetext{...}` immediately afterwards. Describe the actual contributions, identify the system as precisely as the record permits, and state the author's responsibility. The disclosure convention follows [Tomlinson, Torrance and Black, p. 2, n. 1](https://arxiv.org/pdf/2305.03722#page=2). Adapt this example to the work.

> I wrote this paper in collaboration with ChatGPT (OpenAI). The collaboration included developing and checking mathematical arguments, reviewing the literature, running computational checks, and drafting the manuscript. I take sole responsibility for the paper. This disclosure follows Tomlinson, Torrance and Black, p. 2, n. 1.

### Release checks

1. Build from the manuscript directory with `latexmk -pdf -halt-on-error Name.tex` or repeat pdfLaTeX until references settle. Inspect the log, the rendered pages, the footnote, the links and PDF metadata. Keep build intermediates out of the release.
2. For computational material, include the source, a README with the invocation and expected results, and the recorded output when useful. State what the computations verify and which assertions depend on proof.
3. Add the PDF, TeX and verification links to [CONTENTS.md](CONTENTS.md) and a dated entry to [HISTORY.md](HISTORY.md). Check the links and retain the [separate licenses](LICENSE.md) for text and code.
