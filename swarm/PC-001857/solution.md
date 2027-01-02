# Locating early shear rearrangements from unloaded geometry in 2D glass models

**PC-001857 · Partial result.** We ask a local ranking question. Given only an unloaded configuration, which particles will lie in neighborhoods that retain the largest nonaffine displacement after the first detected rearrangement? We measure this conditional on observing an event under each shear sign. A second analysis retains the posted cumulative displacement target, which can include reversible motion. Neither score estimates the probability that a whole sample will yield.

**223 of 285 new 400-particle samples** showed an event in both directions. We require a stress drop and a failure to return to the preceding configuration when that increment is reversed. Using 72 features of the unloaded positions and box, logistic regression ranked the top 5% of the two-sign first-event residual with mean held-out **ROC-AUC 0.630 within an ensemble and 0.582 across ensembles**. Eleven of 12 directed transfers among four ensembles exceeded 0.5. Removing radial shells gave 0.578 in transfer. A single angular mismatch using particle diameters gave 0.613. The fifth ensemble, `PIPL_lo`, had no sample with confirmed events in both directions. We withdraw the earlier claim of a plastic signal there.

## 1. Samples and protocol

The posted folder included summary tables and the generator, but omitted its required header and unloaded snapshots. This revision supplies a replacement `glass2d.hpp` and **new realizations** with the posted model families, sizes and sample counts. Only one full generation example had been specified. The initial conditions, preparation details and minimizer here are explicit choices. Changes in AUC from the earlier submission cannot be attributed solely to the detector. [The file inventory](posted_record.json) identifies the input record. The historical measurements are used only to check the review.

There are 285 configurations of 400 particles and 38 of 1,024, totaling 152,912 particles. The five small ensembles represent four interaction models, with two preparations of the polydisperse model. The initial states are finite Monte Carlo preparations quenched to force balance at zero applied strain. They can carry residual shear stress. We make no assumption of thermal equilibration.

| Ensemble | $N$ | Samples | Density | Final $T_p$ | Final sweeps | Swap fraction |
|---|---:|---:|---:|---:|---:|---:|
| KA2D | 400 | 38 | 1.2 | 0.45 | 500 | 0 |
| KAWCA2D | 400 | 55 | 1.2 | 0.45 | 500 | 0 |
| PIPL_hi | 400 | 50 | 1 | 0.50 | 500 | 0 |
| PIPL_lo | 400 | 55 | 1 | 0.06 | 2,400 | 0.25 |
| HARM2D | 400 | 87 | 0.88 | 0.005 | 500 | 0 |
| PIPL_lo_1024 | 1,024 | 12 | 1 | 0.06 | 2,400 | 0.25 |
| HARM_1024 | 1,024 | 20 | 0.88 | 0.005 | 500 | 0 |
| KAWCA_1024 | 1,024 | 6 | 1.2 | 0.45 | 500 | 0 |

We use reduced units for each model and write $q=r/d_{ij}$. Potentials are zero outside their cutoffs.

- **KA2D and KAWCA2D** use a nominal 65:35 binary mixture with $d_{AA},d_{AB},d_{BB}=(1,0.8,0.88)$ and $\epsilon_{AA},\epsilon_{AB},\epsilon_{BB}=(1,1.5,0.5)$. KA2D uses $4\epsilon_{ij}(q^{-12}-q^{-6})$ smoothed at 2.5. KAWCA2D uses the same pair energy shifted by $+\epsilon_{ij}$ up to $2^{1/6}$.
- **PIPL** uses $q^{-12}$ smoothed at 1.25 with $d_{ij}=(d_i+d_j)(1-0.2|d_i-d_j|)/2$. Diameters are the equally spaced mid-quantiles of $p(d)\propto d^{-3}$, with endpoint ratio 0.449 and continuum mean one, following the model in [Ozawa et al.](https://journals.aps.org/prresearch/abstract/10.1103/PhysRevResearch.2.023203). For both smoothed potentials we subtract the second-order Taylor polynomial in $q^2$ about the cutoff, making the potential and its first two radial derivatives vanish there.
- **HARM** uses equal counts of diameters 1 and 1.4, $d_{ij}=(d_i+d_j)/2$, and $(1-q)^2/2$ up to 1.

After minimizing with a stopping criterion of $\max_i|\mathbf f_i|\le10^{-11}$, we save the unloaded geometry. Independent copies of that minimum are sheared at zero temperature in the two directions $s=\pm1$. Every step applies $x\gets x+s\,\delta\gamma\,y$ with the corresponding Lees–Edwards boundary shift, then minimizes at fixed box strain. The maximum force tolerance is $10^{-7}$, except $10^{-8}$ for HARM2D at 400. Both branches run to the full stated limit, including any steps after the third event. The previous stopping rule truncated the count window once both the third event and strain 0.03 had been reached.

| Runs | $\delta\gamma$ | $\max\lvert\gamma\rvert$ | Stress threshold $\tau$ | Neighborhood cutoff $R$ |
|---|---:|---:|---:|---:|
| KA, WCA and PIPL at either size | 0.001 | 0.05 | 0.004 | 2.5 |
| HARM2D | 0.0005 | 0.06 | 0.0004 | 2.8 |
| HARM_1024 | 0.001 | 0.05 | 0.0004 | 2.8 |

## 2. Detecting and checking events

For energy per particle $u=U/N$, density $\rho=N/L^2$ and shear stress $\sigma_{xy}=L^{-2}\partial U/\partial\gamma$, the leading elastic change is $\Delta u\simeq s\sigma_{xy}\delta\gamma/\rho$. A step that unloads residual stress can lower energy while the signed stress **rises**. In the posted metadata 188/285 samples have a first-step flag in at least one direction. This includes all seven `PIPL_lo` samples reported to yield in both directions. The historical record contains no reversal data. See `historical_first.csv` and `audit.py`.

For positions $A,B$ we use the [Falk–Langer](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.57.7192) least-squares residual per neighbor

$$
D_i^2(A,B)=\min_F\frac{1}{|\mathcal N_i(A)|}
\sum_{j\in\mathcal N_i(A)}
\|\mathbf r_{ij}(B)-F\mathbf r_{ij}(A)\|^2 .
$$

Here $\mathcal N_i(A)$ contains all neighbors within $R$ in the reference state. Relative vectors use the sheared periodic images appropriate to their own state. $F$ is an unrestricted local $2\times2$ matrix.

For each step from minimum $A$ to minimum $B$, record the signed stress change $d=s[\sigma_{xy}(B)-\sigma_{xy}(A)]$. If $d<-\tau$, reverse the affine increment **on a copy** of $B$ and minimize again at the strain of $A$, obtaining $C$. The step counts once if

$$
d<-\tau \quad\text{and}\quad \max_i D_i^2(A,C)>10^{-5}.
$$

Energy is logged only. The forward run continues from $B$. To test the reported first-step problem, we also reverse the first increment of each sign regardless of the stress change. The event count is the number of strain increments meeting the test. The reported “yield fraction” is the fraction with at least one such increment in that sign. Bulk yielding would require a separate definition. Multiple rearrangements during an increment can merge. Small or stress-compensated events may be missed, and failing to return on this short cycle does not imply permanence on a longer unloading path.

For example, the first positive step of `PIPL_hi` configuration 0 gives $\Delta u=-4.046\times10^{-5}$, $d=+0.006045$ and $\max D_i^2(A,C)=2.07\times10^{-14}$. The old energy rule fires. The first accepted event is step 5, with $d=-0.04006$ and residual 0.1768. In `PIPL_lo` configuration 43, positive step 50 instead has $\Delta u=+3.586\times10^{-4}$, $d=-0.01577$ and residual 0.004433. A net energy loss is unnecessary for this test.

### Revised yield fractions and counts

The two directional columns count configurations with a confirmed event. “Both” requires at least one per sign, and “Both ≥3” requires at least three per sign. The mean numbers of accepted increments include zeros. The last column counts configurations flagged at the first step in either sign by each rule **on these same new trajectories**. The posted rule accepted $d<-\tau$ or $\Delta u<-u_*$ with $u_*=10^{-5}$ for KA, WCA and PIPL and $5\times10^{-7}$ for HARM.

| Ensemble | $n$ | Positive | Negative | Both | Both ≥3 | Drops + / − | Mean + / − | First, old → new |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| KA2D | 38 | 38 (100%) | 37 (97.4%) | 37 | 13 | 108 / 115 | 2.84 / 3.03 | 37 → 4 |
| KAWCA2D | 55 | 55 (100%) | 55 (100%) | 55 | 50 | 270 / 275 | 4.91 / 5.00 | 48 → 7 |
| PIPL_hi | 50 | 50 (100%) | 49 (98.0%) | 49 | 15 | 146 / 131 | 2.92 / 2.62 | 45 → 3 |
| PIPL_lo | 55 | 4 (7.3%) | 1 (1.8%) | 0 | 0 | 5 / 1 | 0.09 / 0.02 | 32 → 0 |
| HARM2D | 87 | 86 (98.9%) | 83 (95.4%) | 82 | 17 | 205 / 199 | 2.36 / 2.29 | 30 → 1 |
| **All 400** | **285** | **233 (81.8%)** | **225 (78.9%)** | **223** | **95** | **734 / 721** | **2.58 / 2.53** | **192 → 15** |
| PIPL_lo_1024 | 12 | 4 (33.3%) | 2 (16.7%) | 1 | 0 | 5 / 3 | 0.42 / 0.25 | 5 → 0 |
| HARM_1024 | 20 | 17 (85.0%) | 16 (80.0%) | 14 | 0 | 32 / 32 | 1.60 / 1.60 | 13 → 0 |
| KAWCA_1024 | 6 | 6 (100%) | 6 (100%) | 6 | 6 | 41 / 31 | 6.83 / 5.17 | 6 → 0 |

Across 40,680 forward increments at $N=400$, the earlier rule would count 3,277 flags with its early stop or 4,192 over the full window. In that full window 1,530 steps pass the stress test and **1,455** also fail to return. The other 75 stress drops reverse below threshold. Of 570 first increments (two per sample), 204 would pass the old rule, including 189 on energy alone. **180 of those 189 return below threshold.** All 180 have a negative leading elastic work term ($s\sigma_{xy}(0)<0$) and 178 have $d>0$. These observations are consistent with the elastic work term above.

Among all first increments outside the stress screen, 14 have a large return residual, including nine of the energy-only flags. The stress screen misses these motions. See [event_summary.csv](event_summary.csv), [first_steps.csv](first_steps.csv) and [events.csv](events.csv).

![First-step stress changes and residuals for the same 285 samples, with old and corrected flag counts](first_steps.png)

### Checks on the detector

**Numerics.** Independent NumPy calculations from the saved positions reproduce the forward, cumulative-to-first and returned fields for all 509 first events across both sizes, with largest absolute discrepancy $6.67\times10^{-16}$ or less. The maximum stress discrepancy for those snapshots is below $4.0\times10^{-15}$. Recomputing forces at zero strain across all 323 samples gives a maximum of $1.0035\times10^{-11}$, about $3.5\times10^{-14}$ above the solver’s nominal tolerance. The four-model finite-difference checks at strain 0.071 give maximum force and stress derivative errors below $4.69\times10^{-8}$ and $2.72\times10^{-9}$ respectively. Affine shear alone gives maximum $D_i^2<2.10\times10^{-29}$. See [audit.json](audit.json) and [engine_checks.json](engine_checks.json).

**Thresholds.** At $N=400$ the largest residual after reversing rejected stress candidates is $1.49\times10^{-12}$ and the smallest accepted one is $1.19\times10^{-5}$. Using return cutoffs $10^{-6}$ and $10^{-4}$ at the same stress screen gives 1,455 and 1,449 accepted steps. All six steps lost at the higher cutoff occur after the first event in their direction. The smallest value of $\max_i D_i^2(A,C)$ among first events is $1.092\times10^{-4}$, so the same trajectories give identical first-event labels throughout this return-cutoff range. Doubling the stress thresholds at the primary return cutoff gives 1,183 accepted steps. This last comparison concerns counts only. We did not reverse every subthreshold step after the first increment.

**Location.** For each of 458 first events at $N=400$ we compared the 20 particles with the largest $D_i^2(A,B)$ to the 20 with the largest $D_i^2(A,C)$. The mean overlap is 96.8% and the median is 100%. Seven events have less than half in common. Reversal can itself produce motion, so the locations need not coincide.

**Resolution.** We re-sheared the same unloaded configurations 0 and 1 of each small ensemble at half the strain increment (`step_refinement.csv`). Both grids detected events on the same 16 of 20 sign branches. The total count changed from 46 to 52, and 15 of those 16 first strains agreed within one original increment. For each branch with events on both grids we compared the two sets of 20 highest return residuals at its first event. The median overlap over all 16 was 20/20, but it fell to 1/20 on the negative branch of KA2D 0 and 0/20 on the positive branch of KAWCA2D 1. In the latter case the first strain shifted from 0.030 to 0.001. The coarse first step had residual 0.00205 but $d=-0.000608$, short of the 0.004 stress threshold. We report results at the stated resolution without assuming convergence.

## 3. Targets and unloaded predictors

For each direction divide the selected field by its own particle median, floored at $10^{-18}$. For two signs take the logarithm of one plus their arithmetic mean, as in the posted evaluation. For one sign use its normalized field alone inside the same transformation. The positive class is the top 5% **within each configuration**, using the 95th percentile. This selects 20 particles at 400 and 52 at 1,024. A single rearrangement can place several neighborhoods in this class.

| Target | Field per sign | Eligibility |
|---|---|---|
| `y_cycle1_iso` | $D_i^2(A,C)$ at the first confirmed step, comparing equal strains | First event in each sign |
| `y_drop1_iso` | $D_i^2(A,B)$ across the same forward step, including any elastic contribution | First event in each sign |
| `y_drop1_p` and `y_drop1_m` | Forward step for just that sign | Event in that sign |
| `y_cum3_iso` | Zero strain to just after the third confirmed step, or to the limit if fewer than three | All configurations, mixed displacement |
| `y_fixed_iso` | Zero strain to absolute strain 0.03 | All configurations, mixed displacement |

A missing first event has a missing field. **No end-of-run displacement substitutes for a first event.** `y_cycle1_later` excludes configurations with an accepted first step in either sign. `y_cum3_both1` uses the same eligible samples as the first-event analysis and `y_cum3_both3` requires at least three events per sign. Even there the accumulated displacement contains elastic deformation. The suffix `iso` denotes averaging over two signs of one shear plane only.

The inputs use unloaded particle centers and the box. There are no forces, stresses, energies, Hessians, modes or deformed coordinates in the predictor. The primary length scale $r_1$ comes from each unloaded sample's smoothed pair-distance histogram, choosing the largest peak between 0.55 and 1.35 times $L/\sqrt N$. All Voronoi neighborhoods are periodic and unweighted by particle size.

| Set | What is measured |
|---|---|
| `iso_all` | 72 columns. 12 Voronoi cell descriptors, 13 bond-angle and fabric descriptors, 12 local Delaunay and bond statistics, 21 radial descriptors and 14 neighborhood averages. |
| `no_rad` | 50 columns after removing the 21 radial columns and their one averaged version. Some remaining lengths still use $r_1$. |
| `motif_theta` | One smoothed steric mismatch score using **diameters**. Consecutive neighbors $j,k$ around $i$ define an observed angle. Compare it to the law-of-cosines angle for additive contact distances $(d_i+d_j)/2$, $(d_i+d_k)/2$ and $(d_j+d_k)/2$. Average the absolute difference around the cell, then smooth over particles. This [Tong–Tanaka-like construction](https://pmc.ncbi.nlm.nih.gov/articles/PMC6898187/) approximates contact in the nonadditive models. |

Smoothing includes the central particle and up to 39 neighbors inside $2.6r_1$ with Gaussian width $1.2r_1$. The original descriptor names are retained. Two circumradius extrema duplicate Voronoi vertex distances. The `topo_alpha_pers_*` columns subtract a half-bond statistic from a local circumradius statistic. They involve no persistence pairing.

## 4. Held-out ranking and transfer

Within each ensemble we permute the configuration IDs using NumPy's default generator with seed 101 and take the first $\lfloor0.7 n\rfloor$ for training. We apply outcome eligibility **after** splitting, with a minimum of two eligible training and two eligible test configurations per reported pair. Empty or undersized comparisons remain explicit in the tables. All particles in a sample stay together.

The main model is L2 logistic regression with $C=0.3$ and balanced class weights. We standardize each input using only source training particles and clip standardized values to $[-8,8]$. A fitted source model and scaler are applied unchanged to the destination's held-out configurations. ROC-AUC is computed over the pooled test particles of that destination. We average AUCs equally across within-ensemble fits or across directed transfers. As a check, `auc_cfg` restricts all positive-negative comparisons to the same configuration before averaging.

The 95% intervals use 2,000 bootstrap resamples of whole eligible test configurations separately in each destination. Every source tested on that destination shares its resample. This preserves dependence between transfer cells. The intervals condition on the fitted models, split and ensemble choices. They omit training and preparation uncertainty. The number of transfer cells above 0.5 is descriptive.

### Results at $N=400$

The 223 samples with events in both signs split into **154 training and 69 test configurations**. The train/test counts are 25/12 for KA2D, 38/17 for KAWCA2D, 35/14 for PIPL_hi and 56/26 for HARM2D. We use each training ensemble separately. The unrestricted cumulative comparison uses all 285 samples, with 197 training and 88 test configurations across five ensembles. [The ensemble table](ensemble_summary.csv) gives every denominator.

The first block ranks the residual on reversal, the second ranks motion during the forward increment, and the third repeats the submitted cumulative analysis with corrected event times. “Pairs” counts directed transfers above 0.5. The last column averages transfer AUCs computed within individual test configurations. The full scores are in [mean_scores.csv](mean_scores.csv) and [n400_targets.csv](n400_targets.csv).

| Response | Inputs | Within AUC [95%] | Transfer AUC [95%] | Pairs | Per-configuration AUC |
|---|---|---:|---:|---:|---:|
| **First residual** | 72 | **0.630 [0.599, 0.660]** | **0.582 [0.559, 0.604]** | 11/12 | 0.583 |
| First residual | 50 | 0.628 [0.595, 0.658] | 0.578 [0.555, 0.602] | 11/12 | 0.585 |
| First residual | Angle | 0.613 [0.580, 0.645] | 0.613 [0.580, 0.645] | 12/12 | 0.614 |
| First forward | 72 | 0.632 [0.601, 0.662] | 0.588 [0.565, 0.611] | 11/12 | 0.590 |
| First forward | 50 | 0.630 [0.597, 0.660] | 0.588 [0.564, 0.613] | 11/12 | 0.594 |
| First forward | Angle | 0.621 [0.590, 0.651] | 0.621 [0.590, 0.651] | 12/12 | 0.622 |
| **Third or end** | 72 | **0.679 [0.657, 0.701]** | **0.607 [0.594, 0.621]** | 20/20 | 0.608 |
| Third or end | 50 | 0.673 [0.649, 0.696] | 0.624 [0.609, 0.639] | 20/20 | 0.626 |
| Third or end | Angle | 0.660 [0.639, 0.683] | 0.660 [0.639, 0.683] | 20/20 | 0.664 |

![Held-out AUC matrices for first residual and cumulative targets](transfer_heatmaps.png)

**How strong is the ranking?** With the 72 geometric inputs the first-residual transfer AUC ranges from 0.489 to 0.620. Selecting the highest-scored 5% of pooled test particles gives mean precision 0.086 against prevalence 0.050. For the diameter-aware angle it gives 0.074, despite a higher mean AUC. AUC sums comparisons across the whole ranking. It does not guarantee better selection at a fixed budget. With one scalar, a positive fitted slope preserves the ordering apart from clipping ties, so multiple sources can give almost identical results on one destination.

**Same samples, different responses.** With the 223 eligible configurations held fixed, training and scoring the 72-input model on the cumulative field gives transfer AUC 0.617, compared with 0.582 for the first residual. The paired difference is +0.035 [0.010, 0.061]. Across the same configurations, the forward first-event field differs from the residual by +0.006 [−0.002, 0.017]. Each target has its own fit and shares the same test resamples. See [n400_matched_targets.csv](n400_matched_targets.csv).

**Choice of events.** After excluding even confirmed first-step events, 208 samples remain and the first-residual AUC is 0.624 within and 0.583 [0.560, 0.606] across ensembles. Conversely, only 95 of the 285 samples reach a third confirmed step under both signs. Restricting the cumulative endpoint to that group gives 0.627 in transfer, with only two test configurations apiece in KA2D and PIPL_hi. This selection favors samples with several events.

### Which features transfer?

For the first residual, the 12 local triangle, bond and neighbor descriptors (`topo`) give mean transfer AUC 0.580 [0.560, 0.599]. The 12 Voronoi cell descriptors give 0.573 [0.554, 0.593]. All 12 directed comparisons for each of these two groups have point estimates above 0.5. Three single-feature fits using hexatic order, log relative cell area and coordination give means of 0.509, 0.500 and 0.508. This comparison suggests useful information in the variation of distances and shapes around a particle beyond those individual packing statistics. It does not isolate a unique predictor.

For example, the coefficient of variation of distances to Voronoi neighbors, averaged in space (`cg_topo_bond_cv`), correlates positively with the continuous first-residual field in the four eligible ensembles. Its Spearman correlations are 0.125, 0.162, 0.163 and 0.073 in KA2D, KAWCA2D, PIPL_hi and HARM2D respectively. The corresponding values for the smoothed largest angular gap are 0.047, 0.111, 0.157 and 0.094. These are descriptive correlations over all eligible configurations in [n400_single_features.csv](n400_single_features.csv). The held-out comparisons use the feature sets in [n400_ablation.csv](n400_ablation.csv).

The weakest 72-input first-residual transfer is KAWCA2D to PIPL_hi at 0.489 [0.443, 0.532]. Dropping radial shells gives 0.497 on that pair. The improvement in mean transfer from removing the shells on the cumulative target does not carry over to the primary target. The diameter-aware mismatch gives a higher mean first-residual AUC than either geometry-only set, but uses additional physical information.

**Splits and sample count.** Refitting on five grouped splits (seeds 101 to 105) gives first-residual mean transfer AUCs from 0.575 to 0.589 for 72 inputs, 0.578 to 0.590 for 50, and 0.602 to 0.630 for the diameter-aware angle. These ranges describe overlapping data, with no claim of five independent replications. See [split_check.csv](split_check.csv) and the [training sample curves](train_convergence.png) for the primary split.

### Transfer to larger samples

Applying the 400-particle fits unchanged to the 1,024-particle test configurations gives the following mean AUCs. This includes transfer to larger samples from the same family. For the residual target only four HARM and two KAWCA test configurations qualify in the scored destinations. Just one PIPL_lo_1024 configuration out of 12 has events in both signs. It is held out and is insufficient for a scored destination. These size comparisons are exploratory. In addition to changing size, the HARM runs change the strain increment, end strain and force tolerance. They do not establish convergence in size.

| Target | Source × destination | 72 inputs | 50 inputs | Angle |
|---|---:|---:|---:|---:|
| First residual | 4 × 2 | 0.567 | 0.572 | 0.621 |
| Third or end | 5 × 3 | 0.614 | 0.626 | 0.651 |

Seven of eight first-residual transfers with 72 inputs exceed 0.5. The KAWCA2D to KAWCA_1024 score is 0.475. See [xsize_400_to_1024.csv](xsize_400_to_1024.csv) for every source, test count and score.

## 5. Interpretation and scope

We withdraw the earlier inference that the seven selected `PIPL_lo` configurations established plasticity. The historical IDs are 3, 6, 9, 21, 36, 42 and 52. An ID in the new runs labels a new sample. The posted first-step flags cannot distinguish the energy released by unloading residual stress from a jump to a different minimum. In the fresh sample at $N=400$, 4/55 have an accepted positive event (IDs 26, 36, 43, 44) and 1/55 a negative event (ID 52). **Zero have events in both directions.** Six of eight candidate steps failed to reverse. Applying the old rule to the same first increments would flag 32 configurations, all through energy alone, and all 32 return below the residual threshold.

There is consequently no two-sign first-event AUC or correlation for this 400-particle sample. We also repeated the descriptive angle-score check using the raw, positively oriented smoothed mismatch with no fitting (`pipl_lo_check.csv`). Its AUC for **cumulative displacement** is 0.770 (Spearman $\rho=0.451$) across all 55 samples and **0.776** [0.752, 0.800] ($\rho=0.455$) on the 50 with no detected event. These estimates pool all specified samples, separately from the held-out tests in section 4. A high score can arise from reversible nonaffine response or undetected events. The small one-sign subsets are insufficient to settle the interpretation.

[Richard et al.](https://arxiv.org/abs/2003.11629) benchmarked structural and response-based indicators. [Fan and Ma](https://www.nature.com/articles/s41467-021-21806-z) learned orientation-dependent susceptibility from static structure. Here the comparison is transfer of a fixed neighborhood ranking between specific ensembles with a stress-drop and reversal check on the labels. The transfer of elastic signatures in amorphous silicon to plastic rearrangements remains open after [Minamitani et al.](https://www.nature.com/articles/s41467-025-63424-z). The topological defects studied by [Wu et al.](https://www.nature.com/articles/s41467-025-66923-1) require vibrational modes, outside our input set. These labels identify high-residual neighborhoods along two deterministic shear paths. Outcomes are used to define the evaluation sample, so these scores alone cannot predict whether an unseen sample will have a detectable event. Calibration of local probabilities, transfer to other materials and three dimensions, and directional susceptibility remain open.

## 6. Reproduction

For a quick offline check, run `make verify` from this folder (which supplies [glass2d.hpp](glass2d.hpp), [Makefile](Makefile), and [data.zip](data.zip)). It verifies the data archive, historical flags, counts, pair means and numerical record using the Python standard library. For the full analysis, install the packages in `requirements.txt` and run the following commands. [DATA.md](DATA.md) specifies the preparation stages, binary layouts, complete output map and alternative entry points.

```bash
python3 pack_data.py --data data
make results DATA=data OUT=results
make refinement DATA=data OUT=results
make splits DATA=data OUT=results
```

To regenerate from seeds, compile the generator and use the eight manifest rows. The full invocations are also listed in [generation_commands.sh](generation_commands.sh). To re-shear the archived unloaded snapshots instead, add `--replay data` to the generation command.

```bash
make gen_aqs
python3 generate.py --show --out regenerated
python3 generate.py --out regenerated
make results DATA=regenerated OUT=regenerated_results
```

The archive [data.zip](data.zip) and [data_index.csv](data_index.csv) cover all 1,292 files. Rebuilding from seed and replaying from the archived minima each reproduced all 1,292 files across all 323 configurations byte for byte. [Validation](validation.json) checks 223 aggregate rows, 2,544 per-configuration scores and all 231 available primary AUCs across both sizes and size transfer. Reconstructing the top sets by sorting and refitting the geometry models reproduces 154 AUCs within $6\times10^{-17}$. The remaining 77 angle-score AUCs agree with direct scalar rankings using the fitted slope sign.

