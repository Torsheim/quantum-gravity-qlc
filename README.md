# Quantum Levi-Civita connections on the binary four-cube

*Symmetry breaking and spectral determination for quantum Levi-Civita connections on the binary four-cube*

**Marius Torsheim** · Research manuscript, 26 November 2026

[Read the revised paper](manuscript/QLC_Symmetry_Breaking.pdf) · [LaTeX source](manuscript/QLC_Symmetry_Breaking.tex) · [Computational supplement](supplement/) · [Spectral notes](notes/README.md)

Can a quantum Levi-Civita connection vary continuously while the metric stays fixed? On the sixteen vertices of the binary four-cube, the paper constructs such families and shows how the scalar wave operator distinguishes them.

## What changes when homogeneity is relaxed?

At the reference metric ratios **(4/3, 12/11, 3/4)**, the regular marked path–triangle sector has 512 reduced points over the complex numbers. Exactly 204 are real. These connections are isolated within the spatially homogeneous problem.

Each of the 204 centres lies on a real analytic family of star-preserving connections at the same metric. The deformation adds an imaginary term proportional to total parity. Translating by one spatial edge exchanges the signs of the amplitude $b$. At unit scales, the trace of the scalar wave operator locally determines the centre and $b^2$ on the union of the constructed arcs. Whether these arcs exhaust the local solution space remains open.

| Question | Result and scope | Where to look |
| --- | --- | --- |
| What does a scalar field detect? | At the reference ratios, a single time-bit input and one marked vertex separate the 512 homogeneous points. | Sections 2–3 |
| How does the choice of support matter? | The six transported regular mixed supports together have generic complex degree 3,072 over the ordered ratio base. A real count at any given metric requires separate analysis. | Section 4 and Appendix A |
| What can vary at fixed metric? | Local departures from homogeneity have a prescribed spatial parity. At unit scales the local dimension at each centre is between one and seven. | Section 5 |
| Does curvature separate the connections? | A marked curvature component separates the 512 points at unit scales. The paper also treats scalar curvature for a specified lift. | Section 6 |
| When is triangle balance forced? | The exceptional locus has a one-dimensional closure in the three-dimensional ratio base. Both unbalanced signatures occur on certified positive-ratio arcs. | Appendix A |

The [script index](supplement/README.md) connects the manuscript's arguments to the individual computational checks. The proofs of reconstruction, lifting and local spectral separation are in the paper.

## Follow-up notes

These preliminary notes concern **one worked family**. They have not undergone independent peer review.

- [30 November · Local reality of the scalar spectrum](notes/2026-11-30/QLC_Parity_Spectrum_20261130.pdf) proves local reality, simplicity and even dependence on the amplitude. At nonzero amplitude, no positive diagonal vertex weight makes the operator self-adjoint.
- [7 December · An explicit spectral-reality interval](notes/2026-12-07/QLC_Quantitative_Reality_20261207.pdf) certifies one zero and fifteen positive simple eigenvalues for $|b| \leq 10^{-3}$, with a gap greater than 5.57422549 at unit scales.

The manuscript continues the worked connection to $b=0.1$ and bounds its trace. The shorter interval above is the one certified for reality of the **entire spectrum**.

## Reproduce the calculations

Run these commands from the repository root with Python 3.12. The first command checks the distributed files using only the standard library. Use a virtual environment for the remaining commands.

```sh
python -B verify.py --checksums-only
python -m pip install -r supplement/requirements.txt
python -B verify.py
```

| Command | Coverage |
| --- | --- |
| `python -B verify.py` | File integrity, eleven revision checks, and both spectral notes |
| `python -B verify.py --baseline` | Also recompute the inherited geometry, curvature and spectral checks and validate earlier counting receipts |
| `python -B verify.py --counting` | Also rerun the counting proof in normal and optimized modes, compare 28 pairs of mathematical outputs and recompute the worked example |

Run the driver with assertions enabled. It launches optimized subprocesses where the counting protocol calls for them. Temporary outputs are discarded. To retain a transcript, redirect standard output to a file. To run the manuscript or note checks separately, see the [supplement](supplement/README.md) and [notes](notes/README.md).

To rebuild the paper with a standard TeX Live installation including Latin Modern and the LaTeX extra packages, run the following from the repository root. This leaves the distributed PDF untouched.

```sh
latexmk -pdf -halt-on-error -outdir=build manuscript/QLC_Symmetry_Breaking.tex
```

## Citation and history

The current title is *Symmetry breaking and spectral determination for quantum Levi-Civita connections on the binary four-cube*. Cite the manuscript by title and date and record the commit used for computations. See [citation metadata](CITATION.cff) and [data provenance](data_availability.txt).

The [original classification package](archive/v0.13/) is preserved with its own checksums. [Zenodo DOI 10.5281/zenodo.23825034](https://doi.org/10.5281/zenodo.23825034) identifies that earlier deposit only. See [licensing information](LICENSES.txt) for its scope.
