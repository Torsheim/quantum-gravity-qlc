# Quantum Levi-Civita classification: article and exact computational package

Research materials by Marius Torsheim for *Exact degree and real-point counts in a localized sector of quantum Levi-Civita connections on (Z₂)⁴: A computer-assisted classification of a marked path–triangle sector*.

The version 0.13 research package is archived in Zenodo, published 1 November 2026: **[10.5281/zenodo.23825034](https://doi.org/10.5281/zenodo.23825034)**. The computational supplement revision is 2.3.

## Files

- `Quantum_Gravity_QLC_Article.pdf` and `.tex`: GitHub reading copy with the published DOI citation and updated affiliation (Department of Mathematics, University of Oslo, Norway). The scientific content is unchanged.
- `Quantum_Gravity_QLC_Supplement.pdf`: standalone mathematical supplement.
- `Quantum_Gravity_QLC_Computational_Supplement.zip`: the exact scientific archive published in the Zenodo record, including editable sources, coefficient data, certificates, verification programs, pinned requirements and execution records.
- `data_availability.txt`, `CITATION.cff` and `LICENSES.txt`: availability, citation and licensing information.
- `SHA256SUMS.txt`: checksums for the other eight release files listed here.

The scientific ZIP is **5,476,257 bytes**, with SHA-256:

```text
3c72a854308583bee6f16084ff50af2271227c3c7105e3c18e0b31c0116feafc
```

It contains **323 files** under `qlc_release/`. Its internal `SHA256SUMS.txt` verifies the other **322 files**.

## Verification and replay

The archived complete replay records 20 normal and 20 optimized counting jobs, with all 28 mathematical result pairs equal, followed by the worked example. All **175 protected counting inputs** match those fresh replay records: 142 coefficient files, 28 arithmetic audit files and five further inputs. The final DOI citation update leaves these 175 inputs unchanged.

After extracting the ZIP, install its `requirements.txt`, enter `qlc_release/`, and run:

```sh
python -B reproduce.py --output ../qlc-results
```

The output directory must be new and outside the package. The written mathematical arguments remain part of the proof; the programs verify the exact computational certificates.

## Version provenance

The ZIP is frozen as prepared on 31 October 2026 and matches the published Zenodo file byte for byte. The current article adds the final archival citation to the frozen manuscript; the archive's internal administrative records retain their pre-deposit metadata. Its coefficient data and arithmetic verification programs match the historical GitHub snapshot `1cefff4a809dae7626169fad6f469b97babf8a95`. The historical ZIP and the Zenodo ZIP are distinct archive versions.

## Licenses

Original Python source and `requirements.txt` files use **MIT**. Original coefficient data, certificates, result records and mathematical documentation, including the article and supplement, use **CC BY 4.0**. These licenses apply to their respective categories; third-party dependencies retain their own licenses. See `LICENSES.txt` for the full notice and scope.

## Citation

Marius Torsheim, *Exact code and data for a marked path-triangle quantum Levi-Civita classification*, version 0.13 (article revision 0.13; computational supplement revision 2.3), Zenodo, 2026. https://doi.org/10.5281/zenodo.23825034.
