# PC-013894 · Hot-QCD topological susceptibility

**Partial result.** The 155–1000 MeV comparison uses an isospin-symmetric light pair and a physical strange quark, with dynamical charm in the target above 250 MeV. The high-temperature reference is essentially BMWc 2016 in this scheme. BMWc supplies **92.74–95.69%** of the pointwise inverse-variance weight at 300–570 MeV and **100%** at every node from 600 MeV. Athenodorou et al. (arXiv:2208.08921, Secs. 3.2–3.3 and Fig. 11) already compared their spectral-projector results with isospin-corrected BMWc and pion-mass-rescaled Petreczky et al. data and reported a 2.5–3σ tension with BMWc at 300 and 365 MeV; adding modeled charm matching and common $m_s/m_\ell=27.42$ alignment leaves these excesses at **+2.87σ** and **+2.52σ**. The formulations' absolute normalizations remain unresolved.

For $Y=\chi_{\rm iso}^{1/4}=A(T/400\,\mathrm{MeV})^{-b}$ the results are

| Data and errors | $A$ [MeV] | $b$ |
|---|---:|---:|
| Common scheme, 300–600 MeV, correlated fit | **10.45 ± 0.41** | **1.895 ± 0.095** |
| Same fit excluding interpolated BMWc nodes, 350–600 MeV | 10.43 ± 0.42 | 1.882 ± 0.105 |
| BMWc only, 290–600 MeV, tabulated errors only | 10.42(19) | 1.89(7) |

The BMWc-only comparison uses diagonal errors, a different lower endpoint and no added scale or charm allowance. The first two rows use a conditional covariance model. Varying the assumed correlation of distinct BMWc table entries from zero to 0.5 raises the first amplitude uncertainty to 0.47 MeV. See [solution.md](solution.md) §§5–6 for definitions and limitations.

## Reproduce the analysis

Run these commands from this folder with Python 3, NumPy, SciPy and mpmath installed. The bundled inputs suffice offline.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 analyze_chi.py
python3 verify_revision.py
```

The analysis regenerates [results_summary.json](results_summary.json) and [result.json](result.json) from [data/](data/) and includes the slower differential-equation check. For a quick check run `python3 verify_revision.py` alone against the included results.

- [solution.md](solution.md) gives the scheme, assumptions, fit, pointwise table and remaining discrepancies. [result.json](result.json) records the revised claim.
- [correlated_fit.py](correlated_fit.py) builds the covariance and fits the free and fixed exponents. In `results_summary.json`, the original lookup keys `module_DE_reconcile` and `reconciled_curve` are retained for compatibility. They refer to the pointwise reference. Under `module_DE_reconcile`, see `power_law_fits` (last two entries), `fit_covariance` (log covariance in temperature order and sensitivity tests), `spectral_projector_vs_bmwc` and `sensitivity_leave_one_out`.
- `module_B_charm_and_diga` contains the matching table and the check of the two DIGA prefactor conventions. There is no change of normalization from switching conventions consistently.
- [ISSUE.md](ISSUE.md) contains replacement platform text; [issue.md](issue.md) mirrors its scientific sections with local links. [RESPONSE.md](RESPONSE.md) is the reply to the review.

## What the checks cover

The main run uses [make_result.py](make_result.py) to write the public claim. The verification program reads the numerical outputs without importing the analysis code. It reconstructs the aligned high-temperature inputs from the log table and the other studies, perturbs the BMWc table values to recover the spline response, and checks the covariance and fits using normal equations. It also checks the pointwise errors, both flavor choices, isospin conversion, Petreczky pulls (raw, isospin-plus-mass without $R_c$, fully aligned, charm-envelope range and pion-mass-rescaled gluonic baseline), spectral-projector pulls (isospin-only baseline, aligned, charm-envelope range, charm-plus-scale sensitivity and SP–Petreczky pulls) and charm envelope. It evaluates the central charm integrals with a different quadrature rule at the saved running masses and checks the DIGA constants at high precision. These tests check the calculations conditional on the input and covariance assumptions.

Run `python3 verify_tables.py` for an additional transcription check of the 13 numerical tables in `solution.md` against the unrounded results and input data.

To refresh the [figure](fit_diagnostics.png) from the saved weight and correlation arrays, run `python3 plot_revision.py` with Matplotlib installed. The primary analysis does not require Matplotlib. The tested numerical environment was Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and mpmath 1.3.0.

## Optional source extraction

The offline fit does not need paper archives. To check the input tables and plot readings against the source files, install PyMuPDF (tested with 1.28.2) and unpack the arXiv source bundles listed below under `eprint/<identifier>/`. For `hep-th/0410190` use `eprint/0410190/`. Keep each archive’s internal directory structure. For example, `eprint/1606.07494/som_ana.tex` contains the BMWc table. The optional first command below checks the 20 files read by the extractor against [their recorded checksums](source_files.sha256).

```bash
(cd eprint && sha256sum -c ../source_files.sha256)
python3 extract_data.py --eprint-dir eprint --output-dir regenerated
diff -qr data regenerated
```

The extractor parses numerical tables and ASCII files, uses some author-reported numbers as transcriptions, and reads vector coordinates or the embedded overlap raster for figure data. The comparison above used the versions available for this analysis. Changes to the archived plots, drawing order in PyMuPDF or floating-point libraries can change the last digits. The original input filenames are retained.

| Source archives | Material |
|---|---|
| [1606.07494](https://arxiv.org/e-print/1606.07494), [1606.03145](https://arxiv.org/e-print/1606.03145) | BMWc table in `som_ana.tex` and HISQ continuum curves in `data_to_arxiv/` |
| [2208.08921](https://arxiv.org/e-print/2208.08921), [2404.14151](https://arxiv.org/e-print/2404.14151) | Spectral-projector table and PTBC values in `main.tex` |
| [2204.01556](https://arxiv.org/e-print/2204.01556), [1512.06746](https://arxiv.org/e-print/1512.06746), [1807.07954](https://arxiv.org/e-print/1807.07954) | TWQCD and earlier staggered results in `chit_T_v3.tex`, `paper_jhep5.tex` and `paper.tex` |
| [2502.15407](https://arxiv.org/e-print/2502.15407), [2411.10217](https://arxiv.org/e-print/2411.10217), [2603.23022](https://arxiv.org/e-print/2603.23022) | Wilson and domain-wall figures |
| [2611.09150](https://arxiv.org/e-print/2611.09150), [2503.22243](https://arxiv.org/e-print/2503.22243) | Chiral-response and overlap figures |
| [hep-th/0410190](https://arxiv.org/e-print/hep-th/0410190) | DHLM scalar action from `figure1.eps` |
