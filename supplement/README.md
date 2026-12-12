# Computational supplement

**Symmetry breaking and spectral determination for quantum Levi–Civita connections on the binary four-cube**

Extract this archive to one directory. The Python programs read the data relative to their own locations. An internet connection is only needed to install dependencies. The two baseline archives are extracted automatically to a temporary directory by the driver. Use Python 3.10 or later and run with assertions enabled.

```sh
python -m pip install -r requirements.txt
python -B verify.py
```

The default run checks the new results. For the new checks plus the inherited spectral and curvature checks, use `python -B verify.py --baseline`. For all checks, including a fresh computation of the original counting theorem in normal and optimized modes, use `python -B verify.py --counting`. Run from the directory containing this README. The driver removes its temporary extraction and counting output on exit. Redirect stdout to a file to retain its transcript.

## Proofs and checks

| Manuscript result | Script in new_checks | What it verifies |
|---|---|---|
| Unrestricted local parity | verify_rigidity.py | Ranks of the metric and realified star Jacobians in every spatial character and all eleven residue fields |
| Jacobian implementation | crosscheck_walsh.py | Direct polarization at all sixteen vertices for one residue point, independently of the character derivative formula |
| Explicit tangent directions | check_four_tangents.py | Four directions evaluated in every original Jacobian row at each modular component |
| Exact nonlinear deformation | verify_parity_identity.py | An off-involution regression test over Gaussian rationals of the quadratic defects in the original metric and star equations |
| Wave trace on the parity families | verify_arc_spectra.py and verify_trace_derivative.py | Two exact calculations of derivatives in opposite parameters using the four-coordinate system and the unreduced tensor equations |
| Validated worked branch | verify_fixed_metric_example.py | Overlapping interval contractions on 4,096 slabs in the squared amplitude, regularity of all 23 factors, endpoint values and wave trace bounds |
| Upper bound on exceptional dimension | verify_balance_dimension.py | Degree-eight coprimality, vertical fibres and the exceptional unit-coordinate strata in rational polynomial rings |
| Positive metric arcs of both signatures | verify_exception.py | Two interval contractions, all 23 units and nonzero derivatives of a metric ratio |
| Unreduced exceptional-point residuals | check_raw_exception.py | Independent enclosure consistency checks on the two contraction boxes; the existence proofs use the contractions |
| Isometry group | check_isometries.py | Exact enumeration for three choices of metric parameters; the group theorem itself is proved for general parameters |

The enclosed `Computational_supplement.zip` is the original baseline archive, SHA-256 `3b1cf7a4660312e5bc16611976585b1260244506959bece56a3a746d38f0e6df`. Its embedded article and README describe the earlier version of the counting, wave and curvature results. The updated article is supplied separately with this supplement. Paths in the inherited portions of the article are relative to the baseline supplement or to the inner frozen counting release as specified there. The directory `replay/` records the fresh verification of the baseline and the new calculations. The rank inequalities for the full local scheme and the passage from modular derivatives to real spectral separation use the proofs in the article.
