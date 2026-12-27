# PC-005757 revision report

## Main result

The physical sign and magnitude of the leading disconnected pion-pole shift remain open. For the derivative at zero disconnected admixture, [BMW, Appendix B.2](https://arxiv.org/html/2305.04570#A2.SS2) supplies the only continuum-extrapolated input in this comparison, **−1.33(19) × 10⁻¹¹**. [Mainz 2019, Sec. IV.4.3](https://arxiv.org/html/1903.09471#S4.SS4.SSS3) reports a with-minus-without difference from a mass fit and assigns 50% uncertainty, giving −1.0(5) × 10⁻¹¹. The illustrative −1.29(18) × 10⁻¹¹ average mixes one continuum-extrapolated and one non-extrapolated input. It does not improve the continuum estimate. [Lin et al., Supplement A.6](https://arxiv.org/html/2411.06349v2#A1.SS6) find +1.59(10) × 10⁻¹¹ on 64I at finite spacing.

The two ways of inserting the disconnected form factor enter additively in the derivative. For the distinct test shapes of Section 4.2 they contribute −0.572026 and −0.376116 in units of 10⁻¹¹. Their sum agrees with a symmetric difference, while the finite change also contains a quadratic term. This model check gives no estimate of the actual Mainz quadratic term.

The convention checks apply to specified operators and kernels. The independently contracted charged and neutral operators agree in the equal-light-mass Wilson test to a maximum relative difference of 3.1 × 10⁻¹⁵. This checks an isospin identity. It does not test ETMC's implementation. The imaginary decay-amplitude ratio on 24ID lies 2.02 nominal standard errors from zero. Its separation from the 24D on-shell TFF ratio is 2.99 nominal standard errors at zero covariance. These are different observables.

At 135 MeV the Lin 2025 total chiral slope predicts +2.12(20)% of the anomaly normalization (conditional connected +0.94(17)%, disconnected +1.18(11)%), and Mainz 2019 predicts −0.25(28)%. Comparing against all three columns of [Lin et al. 2026, Table 1](https://arxiv.org/html/2608.31024v1#S0.T1) with diagonal quoted errors, the continuum column yields a reconstructed isospin-symmetric sum of +0.50(86)% (unrounded error 0.8628%), giving a modest +1.83σ difference for the Lin 2025 total (+1.827σ unrounded; conditional connected +1.40σ, disconnected +1.26σ) and −0.83σ for Mainz 2019 (−0.823σ unrounded). We take this continuum comparison as the main decay-amplitude result. On the two individual coarse Iwasaki+DSDR ensembles, the reconstructed sums are +0.35(36)% on 32Dfine (+4.30σ for Lin 2025 total, +4.263σ unrounded; Mainz −1.31σ) and +0.22(26)% on 24D (+5.79σ, +5.846σ unrounded; Mainz −1.23σ), which would apply only under the unverified assumption that discretization effects between these coarse DSDR ensembles and the finer Iwasaki ensembles used for the Lin 2025 chiral slope (together with unquantified chiral-truncation, finite-volume and excited-state systematics) are small. The zero-covariance sum errors also agree closely with the combined isospin-symmetric decay widths in SM Eq. (S1). This comparison concerns the decay amplitude and does not settle the HLbL sign. The superseded `draft_result.json` file has been deleted and the issue description (and local `issue.md`) updated to match the revised submission.

## Reproduction

Run these commands from the folder containing `solution.md`. The first checks the supplied numerical records using only Python's standard library. The second regenerates the records and runs the same checks.

```sh
python3 code/validate_revision.py
sh run.sh
```

The run uses single-threaded linear algebra. The tested versions are Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and SymPy 1.14.0. The Wick test constructs its own seeded field. The two other analyses use `data/published_inputs.json`, the supplied CSVs and the Mainz ancillary form-factor table. The model calculations use positive Euclidean squared momenta in GeV². The pole integrals in the numerical records are in units of 10⁻¹¹.

| What to inspect | File under `data/` | Fields |
|---|---|---|
| Published shifts and refits | `hlbl_analysis_summary.json` | `published_shift_comparison`, `bmw_cont_extrap_check`, `mainz19_mass_fit_only` |
| Charged operators and controls | `wick_checks.json` | `charged_SU2_check`, `intermediate_time_control`, `trace_ordering_examples` |
| Decay and on-shell ratios | `hlbl_analysis_summary.json` | `24ID_24D_comparison` |
| Integral checks | `hlbl_analysis_summary.json` | `convergence`, `cutoffs_96_48`, `kernel_tests`, `proportional_example` |
| Distinct test shapes and momentum labels | `pheno_and_systematics.json` | `lowQ2_fits`, `nonproportional_derivative` |
| Radial sums and chiral predictions | `pheno_and_systematics.json` | `lin_rslice_and_2608`, including `c7w_2608_checks_by_column`, `linear_a2_extrapolation_check`, `SM_EqS1_width_crosscheck` |

The optional extraction in `README.md` uses PyMuPDF 1.28.2 and a manifest of source versions and SHA-256 digests. The extractor preserves both vertices at vertical band edges and includes short error bars on the first positive-radius samples of Lin Fig. S7 and two early-time connected samples of the C24P29 plot. A clean run starting with the source graphics and published inputs reproduced all 12 CSVs, the Mainz ancillary table and the three generated JSON records byte-for-byte in the tested environment. Digitized uncertainties are approximate and the diagonal fits omit bin correlations. The conditional model outputs give sensitivity checks only.

## Sources and limits

The starting material was the Physics Commons problem, earlier issue, review and accompanying code and data. The primary papers above and the following sources were checked using the arXiv HTML, PDFs or source graphics.

* [Christ et al., Tables I and III](https://arxiv.org/html/2208.03834) and [Lin et al., Table S I](https://arxiv.org/html/2411.06349v2#A1.SS2) supply the ratios. [Lin, Eq. (S45)](https://arxiv.org/html/2411.06349v2#A1.SS7) and [Mainz, Eqs. (55)–(57)](https://arxiv.org/html/1903.09471#S4.SS2) supply the chiral coefficients.
* [ETMC 2023](https://arxiv.org/html/2308.12458), [Mainz 2016](https://arxiv.org/html/1607.08174), [JLQCD 2012](https://arxiv.org/html/1206.1375) and [Su, Liu and Sun](https://arxiv.org/html/2607.27868v1) give operator definitions and ancillary observations. The same-sign TFF on C24P29 was already recorded on the platform.
* [Mainz E250](https://arxiv.org/html/2311.07330) and [its follow-up](https://arxiv.org/html/2503.11428) describe the preliminary momentum-dependent comparison. [Nyffeler, Table 3 and Appendix A](https://arxiv.org/pdf/1602.03398#page=11) provides kernel benchmarks. [WP25, Sec. 6.3](https://arxiv.org/html/2505.21476v3) gives the connected baseline used for illustration.

The analysis leaves the disagreement between published signs unexplained. A direct comparison would require matched loop and pion–vector traces, projected form factors and both disconnected insertions in the pole integral, with correlated errors and control of the continuum and infinite-volume limits.
