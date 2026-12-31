# PC-013894 revision report

## Main result

This is a partial comparison of published estimates of the topological susceptibility in hot QCD. The isospin-symmetric reference uses the physical average light-quark mass and a physical strange quark, with dynamical charm above 250 MeV. BMWc 2016 supplies 92.74–95.69% of the pointwise weight at 300–570 MeV and 100% from 600 MeV. Athenodorou et al. (arXiv:2208.08921, Secs. 3.2–3.3 and Fig. 11) already compared their spectral-projector results with isospin-corrected BMWc and pion-mass-rescaled Petreczky et al. data and reported a 2.5–3σ tension with BMWc at 300 and 365 MeV. Adding modeled charm matching ($R_c^{1/4}$) and common $m_s/m_\ell = 27.42$ alignment shifts the SP–BMWc pulls only slightly, from +2.88σ and +2.58σ (isospin removal alone on the BMWc spline) to +2.87σ and +2.52σ (spanning [+2.83, +2.87]σ and [+2.47, +2.53]σ across the full charm-matching envelope, or +2.83σ and +2.48σ adding the modeled charm error on SP and independent 3% scale allowances), with aligned SP–Petreczky pulls of +2.34σ and +2.14σ—confirming that charm and light-mass conventions do not explain the tension within our semiclassical charm-matching model. The high-temperature amplitude is essentially BMWc’s.

For χ_iso^(1/4) = A(T/400 MeV)^(−b), the 300–600 MeV generalized least-squares fit gives **A = 10.45 ± 0.41 MeV, b = 1.895 ± 0.095**, χ² = 0.195 for 6 nominal degrees of freedom. The working covariance includes scale and charm as separate coherent shifts, reuse of the BMWc spline, repeated sampling of the Petreczky continuum fit and extra pointwise scatter. Omitting interpolated BMWc temperatures gives **10.43 ± 0.42 MeV and 1.882 ± 0.105**. The BMWc-only marginal-error comparison on 290–600 MeV is **10.42(19) MeV and 1.89(7)**. These errors answer different questions. Treating only scale and charm as correlated gives an amplitude error of 0.391 MeV. Allowing 0.5 correlation among the underlying BMWc table entries in the main model gives 0.472 MeV.

The two DIGA prefactor conventions agree at fixed flavor prescription. The density constant compensates for the power of two, so the numerical K factors remain unchanged.

## Reproduction

From the directory containing `solution.md` run

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 analyze_chi.py
python3 verify_revision.py
python3 verify_tables.py
python3 plot_revision.py
```

The first command after the export runs the original physics calculations with the revised fits and regenerates `results_summary.json` and `result.json`. The second is a short, separate check of the high-temperature inputs and covariance, matching quadrature, free and fixed-slope fits, omission tests and normalization identity. The third checks the transcription of the tables. The last regenerates the figure. The numerical analysis requires NumPy, SciPy and mpmath. Plotting uses Matplotlib. The optional source extractor uses PyMuPDF. The README lists commands for the paper archives. The platform format test is `python3 check.py submission` from the enclosing directory.

## Sources and checks

The starting materials were the problem, posted issue, review and published submission. The arXiv source archives linked in the README were used to repeat the table and figure extraction. The regenerated numerical inputs agreed with the original 12 JSON datasets. Original filenames were kept and table and equation locators were corrected for the arXiv PDFs. `source_files.sha256` records the 20 unpacked source files used for extraction.

- [BMWc](https://arxiv.org/pdf/1606.07494#page=47) and [Petreczky et al.](https://arxiv.org/pdf/1606.03145#page=13) supply the reference and HISQ continuum curves. The light-mass and isospin prescriptions use [Ding et al.](https://arxiv.org/abs/2611.09150) and [Grilli di Cortona et al.](https://arxiv.org/abs/1511.02867).
- Other inputs are [Athenodorou et al.](https://arxiv.org/pdf/2208.08921#page=21), [Bonanno et al.](https://arxiv.org/pdf/2404.14151#page=18), [Kotov et al.](https://arxiv.org/abs/2502.15407), [TWQCD](https://arxiv.org/abs/2204.01556), [JLQCD](https://arxiv.org/abs/2603.23022), [Gavai et al.](https://arxiv.org/abs/2411.10217), [Fodor et al.](https://arxiv.org/abs/2503.22243) and the earlier [2015](https://arxiv.org/abs/1512.06746) and [2018](https://arxiv.org/abs/1807.07954) studies by Bonati et al.
- The semiclassical check uses [DHLM](https://arxiv.org/abs/hep-th/0410190), [Borsanyi et al., Eqs. (16)–(17)](https://arxiv.org/pdf/1508.06917#page=5) and [Boccaletti and Nógrádi, Eqs. (2.5) and (3.3)](https://arxiv.org/pdf/2001.03383#page=4). The finite-decimal exponent gives d/(64 C) = 1.00000096 for zero flavors. The analytic product identity was checked with 40-digit arithmetic.

## Verification results

- A clean run starting from the unpacked sources reproduced all 12 submitted datasets, both result files and the figure byte for byte in the tested environment. The original format checker returned `valid: true` and `format ok`. It checks file presence, size and JSON format only.
- The independent check used a second spline implementation and solved the normal equations instead of using the production Cholesky and QR procedure. It recovered both sets of fit results, the fixed-slope fits, all covariance variants and the BMWc-only comparison. Its separate quadrature for the central charm ratio at 15 saved running masses differed by at most 1.38 × 10⁻⁶.
- `verify_tables.py` checked 671 numerical entries in the 13 tables against the unrounded results and input data, including the step-by-step Petreczky–BMWc pulls (without and with $R_c^{1/4}$) and the isospin-only vs fully aligned SP–BMWc and SP–Petreczky pulls. The four DIGA K-factor rows match the original calculation exactly.
- For the two lower-temperature comparisons, expressing BMWc in 2+1 flavors gives 38.40 ± 1.38 MeV at the Ding anchor of 210.8 MeV and 26.78 ± 0.92 MeV at the JLQCD temperature of 250 MeV. The 211 MeV grid value uses its own temperature. These comparisons do not enter the high-temperature fits.

## Remaining uncertainties

The high-temperature formulation discrepancies and control of cutoff effects, topology sampling and finite volume remain open. Intrinsic correlations of the published estimates are modeled. The quoted fit errors therefore depend on those assumptions. A semiclassical matching envelope is a sensitivity test, particularly near 250–350 MeV, and requires a nonperturbative check. No new lattice ensembles enter this revision.
