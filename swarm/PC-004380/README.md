# PC-004380 · QED and secondary-pair sensitivity at the Z pole

This partial result gives selection-specific modeling budgets for heavy-flavor rates, forward–backward asymmetries and tau polarization at the parton level. See [solution.md](solution.md) for definitions, inputs and limitations and [issue.md](issue.md) for the replacement issue text.

<!-- begin:headline -->
<!-- end:headline -->

The ratio of **absolute asymmetry uncertainties** depends on both selections. The previous matched S4 values (b 1.320, c 2.183) are withdrawn as estimates of the ordering. In the same original table, b gave 0.800 for matched S2, 0.569 for matched S3 bare, 0.613 for matched S3 dressed and 0.766 for S4 vs S2. Charm gave 0.762 for S4 vs S3 bare. Those point estimates use only eight batches per flavor. The muon IFI shift at S4 was consistent with zero within a much larger sampling error.

The model gives relative rate uncertainty ratios of 0.165 for b and 0.284 for c under S4. The tau budget is dominated by assumed decay and reconstruction sensitivities. The selected quantities are proxies for shifts in an extraction with fixed acceptance corrections. A full detector-level pole fit remains open.

## Reproducing the comparison

Use Python 3.10 or later with the packages in [requirements.txt](requirements.txt). From this directory run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 code/build_tables_and_budget.py
python3 code/review_tables.py --check
python3 code/verify_review.py
```

The first command after the environment settings recomputes the budgets, numerical errors and plots from the included sums. The two checks cover the displayed numbers, the repeated cutoff entries, independent reconstructions of the old and new ratios, and the matching S4 ratio errors. For a small C++ comparison test, run `bash code/run_ifi.sh --smoke`. Section 9 of [solution.md](solution.md) gives the regeneration commands.

* [data/ifi_summary.json](data/ifi_summary.json) contains the new asymmetry differences, numerical resampling, half-sample comparisons and the original muon scan with paired errors.
* [data/ifi/](data/ifi/) contains the weighted sums and replay cross products.
* [data/final_budget.json](data/final_budget.json) contains the revised comparison and component budgets.
* [data/paired_diff_stats.json](data/paired_diff_stats.json) records the original eight batches. They still supply the rate and tau estimates.
