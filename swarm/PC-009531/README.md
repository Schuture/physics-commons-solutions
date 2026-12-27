# PC-009531 · Shear-band advance and arrest

This is a partial result for a band that has already formed. [Section 3](solution.md#3-stopping-lengths-for-two-adjacent-tips) gives the adjacent-tip stopping distribution. [Section 4](solution.md#4-in-line-jumps-and-off-band-yielding) tests what changes if a weak site can yield beyond an intact barrier.

**The main reduction in the Weibull half-probability stress comes from jumps on the seed row.** Allowing sites outside the row to yield gives a smaller, size-dependent net change. The comparison uses fixed remote stress, a length-16, width-one seed and the Picard kernel at unit $\beta$. Weibull(1.0, 1.5) denotes mean-one margins with shape 1.5. Runaway is a horizontal span of at least $L/2$ within two rows of the seed before the event limit. Gaps are permitted. For the separate strain-controlled tests see Sections 5 and 6.

The stress excess $D_{50}$ is where the runaway probability reaches one half. The two reductions are straight minus row and row minus full. The straight value is the numerical root of the two-tip dynamic program with zero sampling error. All other errors are one paired bootstrap standard error on the finer grid.

| $L$ | Straight $D_{50}$ (DP, SE 0) | Row-only $D_{50}$ | Full $D_{50}$ | In-line reduction | Off-band reduction |
|---:|---:|---:|---:|---:|---:|
| 128 | 0.8063 | 0.5342 ± 0.0045 | 0.4326 ± 0.0048 | 0.2722 ± 0.0045 | 0.1016 ± 0.0065 |
| 256 | 0.8271 | 0.5654 ± 0.0088 | 0.5222 ± 0.0043 | 0.2617 ± 0.0088 | 0.0432 ± 0.0096 |
| 512 | 0.8328 | 0.5720 ± 0.0104 | 0.5647 ± 0.0146 | 0.2608 ± 0.0104 | 0.0073 ± 0.0126 |

The additional off-band change at $L=512$ is unresolved (95% paired bootstrap interval $[-0.0265,0.0267]$). These crossings depend on size and the chosen span. Section 4.3 reports the interpolation and event-limit checks separately.

At excess 0.55 on the **original** fields, the row-only and full hit counts are 127 and 175 out of 200 ($L=128$), 68 and 88 out of 150 ($L=256$), and 25 and 26 out of 60 ($L=512$). The full-minus-row changes are $+0.240\pm0.032$, $+0.133\pm0.032$ and $+0.017\pm0.044$, using the paired trials. The count of events away from the band is a separate observable.

## Reproduce

Run from the directory containing this file. The scripts use Bash, GCC with C99 and libm, Python 3, NumPy, SciPy and Matplotlib. Calculations are single-threaded. The default command works from the supplied CSV files, without network access.

| Command | Effect |
|---|---|
| `python3 weibull_analysis.py` | Recompute `weibull_summary.json` from the per-realization CSVs, including probabilities, joint counts, stopped advances, stress crossings, uncertainty and sensitivity checks. |
| `python3 verify_estimates.py` | Check counts, paired probability changes and stress crossings against saved data and `result.json` with independent SciPy fits. Requires `scipy.optimize.isotonic_regression`. |
| `bash reproduce.sh` | Compile the simulators and regenerate all four analysis JSONs and five figures from the saved data. |
| `bash reproduce.sh --verify` | Replay the original full runs and both masks, compare with dense updates and independent row solves, check the small DP by enumeration and write `weibull_checks.json`. |
| `bash reproduce.sh --controls` | Regenerate just the six original-seed mask files before reanalyzing. |
| `bash reproduce.sh --weibull` | Regenerate all data for the matched comparison, including the original full grids and the new finer grids, then reanalyze. |
| `bash reproduce.sh --all` | Also rerun the other original lattice and atomistic experiments. This is the longest option. |

The simulation options write the corresponding data files. Runtime depends on hardware. The first three commands use saved trials and require no simulation.

### Direct check of the reviewer’s control

For example, replay all three stress blocks at $L=256$ in one call. To retain the realization matching at 0.55, include the preceding 0.40 block.

```bash
gcc -O3 -std=c99 -ffp-contract=off epm_sim.c -lm -o epm_sim
./epm_sim expB 256 picard 1.0 weibull 1.0 1.5 0.40,0.55,0.70 1 16 150 stress row_cohesive 301 row.csv
cmp row.csv data/expB_wb15_row_L256.csv
```

The geometries `tip_cohesive`, `row_cohesive` and `2d_cohesive` use the same complete field of $L^2$ draws and the same largest-excess update rule. The first mask permits reloading of the contiguous broken interval and yielding at its two neighbors. The second permits any site on the central row and leaves gaps intact. The third permits all sites. `1d_skip` fills gaps, so it is excluded from this comparison.

### Audit trail

- `weibull_runs.py` records the grid, number of trials per stress and seed for each size. Original data use `data/expB_wb15_{tip,row,2dcoh}_L{128,256,512}.csv`. The original full file at $L=256$ includes three extra high-stress blocks outside the matched comparison. Files ending in `_fine.csv` hold the new independent row and full runs.
- Pair by design, size, stress and `sample`. The checker in `weibull_analysis.py` verifies the saved field means and all identifying columns. `lb_final` gives the inclusive span. `advance` subtracts 16. A capped trial has `n_total_ev` equal to $80L$. The historical `runaway` flag includes these trials. The analysis uses actual span and separately reports the change if all capped trials are counted as hits.
- For each stress in the fine grid, the resampling unit is the pair of outcomes. `weibull_summary.json` gives the four joint counts in the order 00, 01, 10, 11 (row first, full second), one-standard-error estimates and percentile intervals. It also records the seven-point logistic fit used to assess interpolation sensitivity. All probability curves are size specific.
- Under stress control the masked runs need only update the seed-row slice of the 2D kernel. The optional `COHESIVE_TILES` implementation in `cohesive_tiles.h` bounds the stress at omitted sites and replays every prior transfer before a site becomes a candidate. There is no spatial cutoff. `EPM_DENSE=1 bash reproduce.sh --weibull` uses the slower direct implementation, including updates to masked-out rows.
- `theory_check.py`, `exact_two_tip_dp.py` and `analyze_all.py` write `theory_check.json`, `exact_dp_comparison.json` and `analysis_summary.json`. The other EPM data are in `data/`. `atomistic_aqs.c` writes to `atomistic/`. The plots are in `figs/`. [issue.md](issue.md) contains the replacement issue text and [RESPONSE.md](RESPONSE.md) the review reply.

