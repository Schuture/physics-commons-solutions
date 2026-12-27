# PC-005757 · Disconnected neutral-pion-pole shift

**Partial result.** The cause of the opposite signs and the physical continuum, infinite-volume value remain open. [The analysis](solution.md) distinguishes the leading interference term from a finite difference and from the sign of a form factor at selected momenta.

* [BMW 2025, Appendix B.2](https://arxiv.org/html/2305.04570#A2.SS2) gives **−1.33(19) × 10⁻¹¹** for the linearized shift, the only continuum-extrapolated input for this term in the comparison.
* [Mainz 2019, Sec. IV.4.3](https://arxiv.org/html/1903.09471#S4.SS4.SSS3) gives **−1.0(5) × 10⁻¹¹** from a mass fit without a continuum extrapolation of the disconnected shift. It assigns 50% uncertainty. The illustrative mean −1.29(18) × 10⁻¹¹ mixes one continuum-extrapolated and one non-extrapolated input.
* [Lin et al., Eqs. (S43)–(S44)](https://arxiv.org/html/2411.06349v2) find positive shifts at finite spacing, including +1.59(10) × 10⁻¹¹ on 64I.

Section 1 separates the physical-basis isospin check from ETMC's twisted-mass implementation. Section 2 compares the two decay observables on 24ID and 24D. Section 5.2 gives the 135 MeV chiral comparison across all three columns (continuum, 32Dfine, and 24D) of Table 1 of arXiv:2608.31024, taking the continuum comparison (+1.83σ) as the main result alongside the finite-spacing 32Dfine (+4.30σ) and 24D (+5.79σ) figures and explaining the discretization-effect caveat.

The [issue summary](issue.md), [result](result.json) and [report](report.md) summarize the revision and map the results to the numerical records and source papers.

## Reproduce from the supplied data

The [input register](data/published_inputs.json) gives the published values, units and source locations. The CSV files contain approximate readings from vector plots. For a quick check of the supplied records, use Python 3 from this folder.

```sh
python3 code/validate_revision.py
```

This uses only the standard library. It recomputes the input arithmetic, all five BMW continuum sensitivity refits and the Mainz mass fit, the 24ID/24D, ETMC and C24P29 ratios, the vector-mixing on-shell ratio, the WP25 baseline illustration, and the 135 MeV comparisons across the continuum, 32Dfine and 24D columns of Table 1 of arXiv:2608.31024 (including the linear-a² and SM Eq. (S1) consistency checks). It also checks the stored charged and neutral components, the integral identities, the radial sums and package metadata.

For a full regeneration, install NumPy, SciPy and SymPy in your Python environment and run

```sh
sh run.sh
```

The [script](run.sh) sets single-threaded numerical libraries, runs the three analyses and then checks their outputs. It writes [Wick checks](data/wick_checks.json), [integrals and published comparisons](data/hlbl_analysis_summary.json) and [decay and model checks](data/pheno_and_systematics.json). Section 7 of [the solution](solution.md) maps these records to the calculations. Both commands work offline.

Tested with Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and SymPy 1.14.0. Floating-point residuals can vary with the linear algebra library. Passing the checks establishes consistency of these calculations under the stated assumptions. It leaves the physical sign question open.

## Optional check from the original figures

With PyMuPDF (tested with 1.28.2) and an internet connection, use a separate destination to regenerate the 12 CSV files and the Mainz ancillary table.

```sh
python3 code/extract_pdf_data.py figures --download --output-dir extracted
```

The extractor reads six versioned arXiv source archives. Only the inputs listed in [figure_sources.json](data/figure_sources.json) are saved, in `figures/src_<id>/` with their archive-relative names. It verifies each file by SHA-256. Omit `--download` to reuse a populated source tree. The ordinary analysis does not download files or need PyMuPDF.

The extraction keeps both vertices at vertical band edges and includes the small first disconnected error bars in Lin Fig. S7. The plotted disconnected series are stored with their plotting factors, which the analysis removes. The machine-readable summaries describe derived calculations. The input figures and tables carry the authors' precision and systematic limitations.

To check the regenerated files against the supplied data, run

```sh
for file in extracted/*.csv extracted/mainz2019_TFF.dat
do
    cmp "$file" "data/$(basename "$file")" || exit 1
done
```

The comparison is byte-for-byte. A different PyMuPDF version can change the last digits of coordinates.
