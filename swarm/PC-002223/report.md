# PC-002223 revision report

## Result

The claim is partial. The four-regime cutoffs fail the lattice comparison. Referring to `R0`–`R3` strictly as input settings, at $L=16$ input setting `R0` has shell excess 0.91 and loop area 1.82, both above 0.5, and input setting `R1` gives 3.45 and 9.76. The two core-adjusted shell slopes ($0.00421\pm0.00069$ for `R1` and $0.00351\pm0.00152$ for `R0`) are not resolved: they differ by 0.000701, with a working standard error of 0.001673 if the fits are independent (0.42 standard errors). For input setting `R0`, 4000 resamples of whole launches give 95% percentile intervals of [0.71, 1.13] for shell excess and [0.96, 2.65] for loop area. Changing to a separate intercept at each core size gives a slope difference of $0.000811\pm0.001713$ (0.47 standard errors); restricting to overlapping $a_0\le25$ gives $0.00189\pm0.00239$ (0.79 standard errors); and binomial logistic regression gives $0.0158\pm0.0164$ (0.96 standard errors), with Pearson overdispersion 2.47–2.64 and within-window lag-1 residual autocorrelations up to 0.75 (`R0`) and 0.48 (`R1`). Only five different core and shell count pairs are shared out of 40 observed in each setting. All lattice bulk stability, bistability, and bulk-density claims are withdrawn for every lattice setting. The disabled call and fixed note have been removed.

At the original shell cutoff of 80 ions all six NaCl scenarios give the historical R2 output. At 15 mol/kg with fast shell mobility only the loop trigger fires, with area 2.12. At 18 mol/kg the input amorphous driving force is positive. The pure disordered profile has its maximum at 107 ions on the integer grid and is strictly concave. At cutoffs 140 and 160 the historical R3 test accepts the reflecting boundary as a minimum. The derivation is in Section 7.1 of `solution.md` and is checked by `verify_revision.py`.

The retained positive results concern a local capillarity condition and the kinetic sufficiency of a core-only description under stated model assumptions, specifically whole-slice boundaries $A=\{c=0\}$ and $B=\{c\ge c_B\}$ for the separable product-dynamics committor null result. Changing only the reactant boundary to the singleton $A=\{(0,0)\}$ on the separable grid `R0a_fake_2step_separable` breaks committor invariance ($\Delta a_{\rm TPE}=4.41$ already at $D_a=1$, and at $D_a=10^{-4}$: $\mathcal A=0.5936$, $\eta_q=0.9978$, $\mathcal G_q=0.4125$, $q(0,10)=0.5297$, $q(28,0\ldots55)=0.4410\ldots0.9878$, verified independently in `verify_revision.py`), and on a matched-mobility barrierless separable chain ($D_a=D_{\rm dir}=1, c_B=20$) gives $\mathcal A=0.5657$, $\eta_q=0.3419$ and $q(0,10)=0.5474$. By contrast, switching the six original-grid NaCl calculations from $A=\{(0,0)\}$ to $A=\{c=0\}$ reproduces every active R2 trigger and raw label at both concentrations ($\Delta\mathcal A\le0.0004$). With a full reactant slice, changing only shell mobility in a fixed-energy finite chain gives a rate ratio of 2.1745. The product model and the six-state loop example show the limits of inferences from projection and path statistics.

## Numerical checks

* Regenerating all simulation files in a clean copy from scratch (`verify_theorems_and_master_eq.py`, `run_lattice_suite.py`, `analyze_and_plot.py`, `verify_revision.py`, 11m25s single-threaded) reproduced all 11 archived files in `data/` byte-for-byte / array-for-array (all 4 shooting CSVs, all 3 JSON files, all 3 NPZ archives with 21 arrays, and `data/README.md`). A separate symmetric conductance solve in `verify_revision.py` independently verified all `theorem1` capillarity/envelope numbers, all 6 `theorem3_orthogonal` single-coordinate chains, all 7 finite-chain regimes (including `R_seq`, `eta_q`, `G_q_eq`, `mean_kl_tpe`, `tpt_cv`, `tpt_skew`, `E_th`, `c_TS`, `a_TS`, and all 7 `regime_curves`), all 10 archived `master_eq_fields.npz` arrays, all 4 convergence grids (including $d=0.5$), all 27 supersaturation sweep points, all 8 polymorph-gap rows, all 6 original-grid NaCl scenarios under both $A=\{(0,0)\}$ and $A=\{c=0\}$ (maximum absolute differences of $9.76\times10^{-11}$ in $\mathcal A$ and 0.000132 in loop area), all eight whole-slice vs singleton-reactant separable-grid solves (`separable_boundary_check`), the matched-mobility barrierless chain, the complementary bare-product boundary check ($B=\{c\ge52,a=0\}$), the exact $D_a\to\infty$ adiabatic limit ($\mathcal L^{\rm dyn}\to 0.3155$), the four-state analytic example, and the $r\ge 3\xi$ capillarity monotonicity identity. Direct Gillespie trajectory checks in `verify_revision.py` independently reproduce both the six-state loop statistic ($0.6474\pm0.0021$ vs $0.650$) and the matched-mobility singleton committor $q(0,10)$ ($0.5473\pm0.0079$ vs $0.5474$). The discrete concavity test and the second derivative in Section 7.1 certify the absence of an interior minimum on the model’s pure disordered slice at 18 mol/kg.
* The four production settings, all 15,360 shots, eight size runs, ten neighbor-definition runs and 18 umbrella windows were rerun. The shooting tables match the posted files byte for byte. All ten neighbor-definition runs reproduced the original summaries. All eight chemical-potential runs also reproduced the original summaries. The number of successful loops in those 40-launch runs equals the number of successes by construction. The archived per-launch sums and final excursions reproduce the point estimates. Only successes among the first 40 launch IDs enter the original loop mean. Censored runs contribute to its reference.
* Repeating WHAM to convergence of the window offsets left R0 and R1 unchanged. The R3 profile changed by up to 0.618690 thermal units after extending the iteration from 500 to 2324 updates. This is a numerical correction to a conditional finite-box profile. It provides no bulk phase measurement. The clean rebuild reproduced the same window counts, analyzed data and four figures.

## Reproduction

From the directory containing `solution.md`, use the archived paths, window histograms and shooting counts for a short rerun.

```bash
mkdir -p .tmp
export TMPDIR="$PWD/.tmp" MPLCONFIGDIR="$PWD/.tmp/matplotlib"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 analyze_and_plot.py
python3 verify_revision.py
```

To regenerate all simulation files first, run `python3 verify_theorems_and_master_eq.py` and `python3 run_lattice_suite.py` before the two Python commands above. `python3 run_lattice_suite.py --wham-only` reruns just the umbrella windows with existing lattice summaries. The runner supplies the seeds and compiles the C++ source. See `data/README.md` for the file layouts. Numerical checks use independently assembled symmetric conductances, direct path sums, residualized regressions and window offsets. A successful verification reproduces the **failure** of the lattice cutoffs.

The platform command `python3 check.py submission` from the enclosing directory checks format only. The checker was left unchanged.

## Sources and tools

* The problem statement, issue, numbered review and original submitted materials supplied with PC-002223.
* [Salvalaglio et al., PNAS (2015)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4291617/), Table 1, Eq. 8 and Fig. 6, for urea–water parameters and extrapolation.
* [Bulutoglu et al., PNAS Nexus (2022)](https://pmc.ncbi.nlm.nih.gov/articles/PMC9802385/), Eq. 18, Tables 1–2 and Fig. 4, for NaCl inputs and the comparison with a minimum-free-energy path.
* [Sosso et al.](https://arxiv.org/abs/1611.06456), [Finney and Salvalaglio on NaCl](https://arxiv.org/abs/2111.08038), [their colloid study](https://arxiv.org/abs/2212.12486) and [Minh and Sarupria](https://arxiv.org/abs/2609.09518) for context from the platform record.
* Web search and PMC article HTML and equation graphics. Numerical work used Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, Matplotlib 3.10.8 and g++ 11.4.0 with OpenMP limited to one thread. Markdown and equation checks used markdown-it-py and latex2mathml.

## Remaining questions

This revision does not determine whether unstable precursors confer additional predictive information in aqueous urea. The interface and amorphous parameters used for the urea test are conditional. There are no new urea trajectories, committor estimates or measured rate or polymorph effects. The conditional lattice cluster profiles do not determine bulk coexistence. The NaCl calculations use assumed kinetics and finite grids. The 18 mol/kg case is outside the unstable-precursor regime.
