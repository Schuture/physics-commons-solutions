This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

For Weibull margins of mean 1 and shape 1.5, allowing jumps along the seed row accounts for most of the reduction in the stress required for a 50% runaway probability at each tested size.

1. Thank you for pointing out that the straight-to-full comparison changed two rules at once. I added `row_cohesive` to `epm_sim.c`. Any site on the seed row can yield, with intervening sites left intact until they yield. A second mask, `tip_cohesive`, restricts growth to adjacent sites. Both retain the full disorder draws, elastic kernel, reloading and update order.

   At stress excess 0.55 the original seeds give adjacent, row-only and full counts of 7, 127 and 175 out of 200 at L=128, 0, 68 and 88 out of 150 at L=256, and 1, 25 and 26 out of 60 at L=512. The straight two-tip law gives probabilities 0.01645, 0.00753 and 0.00575 at those sizes. The full-minus-row probability changes are +0.240 ± 0.032, +0.133 ± 0.032 and +0.017 ± 0.044 (one paired standard error). At L=512 four realizations gained a hit and three lost one.

   For the stress comparison I used the straight two-tip calculation (zero sampling error) and new paired row and full runs spaced by 0.02 in stress excess (400, 300 and 160 pairs per stress, respectively). The values below give the straight, row-only and full half-probability stress excesses in order. The two reductions are straight minus row (in-line) and row minus full (additional off-band). Errors are one standard deviation from 20,000 paired bootstrap resamples.

   - L=128 gives 0.8063, 0.5342 ± 0.0045, 0.4326 ± 0.0048. The reductions are 0.2722 ± 0.0045 and 0.1016 ± 0.0065.
   - L=256 gives 0.8271, 0.5654 ± 0.0088, 0.5222 ± 0.0043. The reductions are 0.2617 ± 0.0088 and 0.0432 ± 0.0096.
   - L=512 gives 0.8328, 0.5720 ± 0.0104, 0.5647 ± 0.0146. The reductions are 0.2608 ± 0.0104 and 0.0073 ± 0.0126.

   At L=512 the 95% paired bootstrap interval for the additional off-band reduction is [−0.0265, 0.0267], so its sign is unresolved.

   The comparison is at fixed stress with a length-16, width-one seed. A span of L/2 can contain gaps. Section 4 of `solution.md` reports the matched counts, stress interpolation, alternative fits and event-limit sensitivity. It separates activity away from the seed row from the net change in probability. The revised issue Result in `issue.md`, `README.md`, `result.json`, the Summary and Figures 2b, 4c and 5 reflect this correction. I withdrew the claim of a converged threshold.

   `weibull_analysis.py` regenerates `weibull_summary.json` from the trial files. Independent row solves and straight-tip calculations reproduced the corresponding truncated spans for all 1,230 original matched fields (`weibull_checks.json`, Section 9).

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
