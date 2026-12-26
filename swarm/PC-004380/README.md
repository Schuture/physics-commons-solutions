# PC-004380 · QED and secondary-pair sensitivity at the Z pole

This partial result gives selection-specific modeling budgets for heavy-flavor rates, forward–backward asymmetries and tau polarization at the parton level. See [solution.md](solution.md) for definitions, inputs and limitations and [issue.md](issue.md) for the replacement issue text.

<!-- begin:headline -->

Under matched **S4** cuts, the new muon initial–final interference (IFI) shift is **(+3.12 ± 0.23) × 10⁻⁴**. The revised absolute asymmetry uncertainty ratios to muons are **1.084 ± 0.057 for b** and **0.966 ± 0.053 for c**. Both S4 bootstrap ranges (2.5th to 97.5th percentiles) include one. Using S2 for muons and keeping S4 for quarks gives 1.004 ± 0.047 and 0.896 ± 0.044, respectively. Under matched S3 bare cuts both are below one (0.764 ± 0.025 and 0.799 ± 0.026).

The S4 asymmetry budgets for b, c and μ are 6.88e−5, 6.14e−5 and 6.35e−5. The S2 muon budget is 6.85e−5. All ± values here are numerical standard errors (SEs). The ratios keep the posted one-SE allowance in the IFI model. Section 7 of [the solution](solution.md) also gives the matched result without that allowance.

<!-- end:headline -->

The ratio of **absolute asymmetry uncertainties** depends on both selections. For example, the revised b point estimate is above one for matched S4 and below one for both matched S3 cuts. The previous matched S4 values (b 1.320, c 2.183) are withdrawn as estimates of the ordering. In the same original table, b gave 0.800 for matched S2, 0.569 for matched S3 bare, 0.613 for matched S3 dressed and 0.766 for S4 vs S2. Charm gave 0.762 for S4 vs S3 bare. Those point estimates use only eight batches per flavor. The muon IFI shift at S4 was consistent with zero within a much larger sampling error.

The model gives relative rate uncertainty ratios of 0.165 for b and 0.284 for c under S4. The tau budget is dominated by assumed decay and reconstruction sensitivities. The selected quantities are proxies for shifts in an extraction with fixed acceptance corrections. A full detector-level pole fit remains open.

## Reproducing the comparison

Use Python 3.10 or later with the packages in [requirements.txt](requirements.txt). From this directory run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 code/build_tables_and_budget.py
python3 code/review_tables.py --check
python3 code/verify_review.py
```

The first command after the environment settings recomputes the budgets, numerical errors and plots from the included sums. The two checks cover the displayed numbers, the repeated cutoff entries, independent reconstructions of the old and new ratios, and the bootstrap errors for each comparison. For a small C++ comparison test, run `bash code/run_ifi.sh --smoke`. Optionally, follow it with `python3 code/verify_archive.py` to replay all 24 original b, c and muon production batches and check their cross sections and asymmetries. Section 9 of [solution.md](solution.md) gives the regeneration commands.

* [data/ifi_summary.json](data/ifi_summary.json) contains the new asymmetry differences, numerical resampling, half-sample comparisons and the original muon scan with paired errors.
* [data/ifi/](data/ifi/) contains the weighted sums and replay cross products. Its [data guide](data/ifi/README.md) gives a short standalone check of the muon shifts.
* [data/final_budget.json](data/final_budget.json) contains the revised comparison and component budgets.
* [data/paired_diff_stats.json](data/paired_diff_stats.json) records the original eight batches. They still supply the rate and tau estimates.
