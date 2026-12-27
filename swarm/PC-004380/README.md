# PC-004380 · QED and secondary-pair sensitivity at the Z pole

This partial result gives selection-specific modeling budgets for heavy-flavor rates, forward–backward asymmetries and tau polarization at the parton level, after correcting four interference bugs in `code/qed_mc.cpp`. See [solution.md](solution.md) for definitions, bug fixes, mass-independence and charge-scaling checks, inputs and limitations, and [ISSUE.md](ISSUE.md) for the replacement issue text.

<!-- begin:headline -->

After fixing four interference bugs in the parton-level Monte Carlo, the matched **S4** initial–final interference (IFI) shifts at $\epsilon=10^{-4}$ are **(+3.64 ± 0.22) × 10⁻⁴** (μ), **(+1.11 ± 0.15) × 10⁻⁴** (b), and **(−1.89 ± 0.15) × 10⁻⁴** (c), restoring mass independence and approximate $Q_e Q_f$ charge scaling. The revised matched S4 absolute asymmetry uncertainty ratios to muons are **0.283 ± 0.030 for b** and **0.499 ± 0.034 for c**. Both S4 bootstrap 2.5th–97.5th percentile intervals ([0.223, 0.340] for b and [0.434, 0.567] for c) lie well below one. Using S2 for muons and S4 for quarks gives 0.251 ± 0.026 (b) and 0.442 ± 0.029 (c). Under matched S3 bare cuts the ratios are 0.240 ± 0.014 (b) and 0.511 ± 0.017 (c).

The revised S4 asymmetry budgets for b, c and μ are 1.98e−5, 3.48e−5 and 6.98e−5. The S2 muon budget is 7.88e−5. All ± values here are numerical standard errors (SEs) conditional on the stated model, keeping the posted one-SE allowance in the IFI rule. Section 7 of [the solution](solution.md) also gives the matched result without that allowance.

<!-- end:headline -->

All earlier heavy-flavor asymmetry budgets and ratios (both the original Round 0 matched S4 values 1.320 and 2.183 with $u(A_{\rm FB}^b)=6.20\times 10^{-5}$, $u(A_{\rm FB}^c)=1.03\times 10^{-4}$, and the intermediate Round 1 values 1.084 and 0.966 with $6.88\times 10^{-5}$ and $6.14\times 10^{-5}$) are withdrawn and replaced. With the four interference bugs corrected, lowering $m_b$ or $m_c$ to $m_\mu$ shows no mass drift ($|z|\le 1.67$ across all tested cuts), the IFI shifts follow approximate $Q_e Q_f$ scaling, and heavy-flavor asymmetry modeling budgets fall cleanly below the muon budget across all eight matched and cross-selection comparisons (0.14–0.31 for b and 0.25–0.75 for c).

The regenerated model gives S4 rate budgets $u(R_b)=7.04\times 10^{-6}$ and $u(R_c)=1.26\times 10^{-5}$, with relative rate uncertainty ratios to $R_\mu$ of 0.333 (b) and 0.746 (c) under matched S4, or 0.056 (b) and 0.126 (c) for realistic S4 vs S2. The tau budgets ($1.33\times 10^{-3}$ and $1.00\times 10^{-3}$) remain dominated by assumed hadronic decay and reconstruction sensitivities. A full detector-level pole fit remains open.

## Reproducing the comparison

Use Python 3.10 or later with the packages in [requirements.txt](requirements.txt). From this directory run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 code/combine_batches.py data/mc_main_batches.json data/mc_main.json data/paired_diff_stats.json
python3 code/build_tables_and_budget.py
python3 code/review_tables.py --check
python3 code/verify_review.py
python3 code/ifi_analytic_check.py
```

These commands recompute the budgets, mass-independence and charge-scaling audits, bootstrap/jackknife errors and figures from the included sums and verify every displayed table and `result.json`. For the C++ unit tests (including `li2_complex`, massive soft-IFI angular integral, and Kronecker contraction) and focused-vs-full comparison, run `bash code/run_ifi.sh --smoke`, followed optionally by `python3 code/verify_archive.py` to verify all 24 regenerated b, c and muon production batches. Section 9 of [solution.md](solution.md) gives the full regeneration commands.

* [data/ifi_summary.json](data/ifi_summary.json) contains the corrected asymmetry differences, charge-scaling and mass-independence audits, numerical resampling, cutoff checks, and paired replay covariance.
* [data/ifi/](data/ifi/) contains the scrambled-Sobol production sums (`mu.json`, `b.json`, `c.json`), mass-independence checks (`check_b_m_mu.json`, `check_c_m_mu.json`), cutoff checks, and replay moments. See [data/ifi/README.md](data/ifi/README.md).
* [data/final_budget.json](data/final_budget.json) contains the revised comparison and component budgets.
* [data/paired_diff_stats.json](data/paired_diff_stats.json) records the eight regenerated iid batches per flavor that supply the rate and tau production budgets.
