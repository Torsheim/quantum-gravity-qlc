# Spectral reality on one parity arc

The [26 November manuscript](../manuscript/QLC_Symmetry_Breaking.pdf) constructs parity-breaking families of quantum Levi-Civita connections at fixed metric. These two research drafts ask when the scalar wave operator on **one** such family retains a real spectrum as the coefficients become complex. Both drafts are version 0.1 and await independent review.

| Date | Result | Files |
| --- | --- | --- |
| 30 November 2026 | Near zero amplitude the sixteen eigenvalues are simple, real and even analytic in the amplitude. A positive Hermitian symmetrizer exists. A positive diagonal vertex weight cannot serve as one at nonzero amplitude. | [PDF](2026-11-30/QLC_Parity_Spectrum_20261130.pdf) · [LaTeX](2026-11-30/manuscript.tex) · [BibTeX](2026-11-30/references.bib) |
| 7 December 2026 | For $-0.001 \leq b \leq 0.001$ the spectrum has one zero and fifteen positive simple eigenvalues, with a gap greater than 5.57422549 at unit scales. | [PDF](2026-12-07/QLC_Quantitative_Reality_20261207.pdf) · [LaTeX](2026-12-07/manuscript.tex) · [BibTeX](2026-12-07/references.bib) |

The worked centre has metric ratios $(4/3,12/11,3/4)$ and $-0.400542 < u_3 < -0.400541$. The manuscript continues its connection to $b=0.1$. The December bound on spectral reality covers a smaller interval. The maximal interval, possible collisions and a full spectral analysis of the other 203 centres lie outside these notes.

## Reproduce the checks

From the repository root, use Python 3.12 in a virtual environment. The notes require SymPy 1.14.0 and the standard library. The main supplement's requirements already include this version.

```sh
python -m pip install sympy==1.14.0
python -B notes/verify.py
```

[The driver](verify.py) checks the SHA-256 hashes of the input and the two shared modules, then recomputes each certificate in memory. It compares every field with the original JSON except the interpreter build string in the November records. It leaves the checkout unchanged. Run without Python optimization because the interval routines use assertions.

| Calculation | What the code checks | Original certificate |
| --- | --- | --- |
| [Weighted spectrum](weighted.py) | The 23 November audit uses the worked centre's rational enclosures and eight two-dimensional Walsh blocks. It checks sixteen disjoint eigenvalue intervals and the ratio of the two slice weights. | [23 November](certificates/2026-11-23.json) |
| [Parity controls](parity.py) | An exact symbolic test family checks the four paired Walsh blocks, translation symmetry, zero row sums, the imaginary diagonal and the order of the two operators. The analytic proof for actual connections is in the note. | [30 November](certificates/2026-11-30.json) |
| [Uniform interval](quantitative.py) | The freshly computed base spectrum feeds the root inclusion, contraction, 23 regularity checks and perturbation bound. The bound 0.21632905 is below the disk radius 1/4. The base enclosures are separated by at least 0.54811548. | [7 December](certificates/2026-12-07.json) |

The driver also tests 18 rational interval inclusions and rejects a zero-containing divisor, an inflated norm bound and optimized Python. The checks rely on the inherited reconstruction of the worked root and the manuscript's analytic arguments. For the full counting calculation see the [supplement](../supplement/README.md).

## Rebuild the PDFs

Use a standard TeX Live installation with pdfLaTeX, BibTeX, the AMS packages, geometry, booktabs and hyperref. These shell commands build both notes in a temporary directory, leaving the distributed PDFs untouched. Run from the repository root.

```sh
set -e
out=$(mktemp -d)
for date in 2026-11-30 2026-12-07; do
    mkdir "$out/$date"
    cp "notes/$date/manuscript.tex" "notes/$date/references.bib" "$out/$date/"
    (
        cd "$out/$date"
        pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
        bibtex manuscript
        pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
        pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
    )
done
echo "$out"
```

Each output is named `manuscript.pdf` under its date. PDF metadata and file hashes can differ across builds.

## Provenance

The dated PDFs, TeX and BibTeX sources and JSON certificates retain their original bytes. References in those documents to bundled predecessor ZIPs, package-relative paths, manifests, review prompts and execution logs describe the original dated packages. This checkout keeps only the inputs needed to replay the spectral checks. It contains no nested predecessor bundles in this directory.

[The worked-point input](worked_example_results.json) is the 23 November package's `inputs/worked_example_results.json`. It is byte-identical to `qlc_release/examples/worked_connection/worked_example_results.json` in the [archived v0.13 scientific ZIP](../archive/v0.13/Quantum_Gravity_QLC_Computational_Supplement.zip). The December calculation imports the original [directed interval arithmetic](../supplement/new_checks/verify_exception.py) and [fixed-metric contraction](../supplement/new_checks/verify_fixed_metric_example.py) from the 26 November supplement.

The three calculation modules adapt the original audit scripts to this layout. They return the computed data directly instead of extracting nested archives or overwriting the saved certificates. The [repository checksum list](../SHA256SUMS.txt) covers the distributed files. The original package hashes below identify the inputs before extraction.

| Original archive | SHA-256 |
| --- | --- |
| `QLC_Weighted_Spectrum_20261123.zip` | `bf41cd2be161c5fbd2a9bc87c4317d56241204558a0893b510dde8cf550b1f84` |
| `QLC_Parity_Spectrum_20261130.zip` | `b5e17f6d93393bd8bb33a05194010c7ebeb438b2232be13b203b97e78bf59f36` |
| `QLC_Quantitative_Reality_20261207.zip` | `44bcb06e70a6172e3fc7e616c2a405ede7f8810d018f67d6c607aba0c1ffba08` |
