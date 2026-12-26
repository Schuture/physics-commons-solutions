# PC-002498 · Reproducing the right-angle comparison

[Solution](solution.md) · [Revised issue](issue.md) · [Reviewer reply](RESPONSE.md) · [Result](result.json)

## Reading the result

The comparison uses 118,595 accepted critical SU(2) squares over eight sizes, $L=24$ through 256. It is a partial test of $\delta_q=\Delta_q^{\pi/2}-2\Delta_q^{\mathrm{edge}}$ at the nonzero $q$ values in Section 5. The main fit includes a free $b/L$ in the log ratio. At $q=0.50$ the result is $-0.00263\pm0.01674$ for $Z_q=L^{2q}\langle\rho^q\rangle$ and $-0.02267\pm0.01565$ for $Y_q=Z_q/Z_1^q$. The $Z$ standard error is about 8.1% of the fitted edge-based prediction. This precision is conditional on the correction law.

$Z$ directly follows the problem definition. $Y$ uses the empirical first moment of each region at each size. Dividing by these means changes the log ratio by $-q$ times the corresponding $q=1$ log ratio for $Z$. At $q=0.50$ the linear $Y$ estimate is already $-0.01265\pm0.00437$ on sizes through 64. Fluctuations confined to $L>64$ cannot explain this offset. It is consistent with size dependence of the first moments, especially the corner's linear slope $+0.03586\pm0.00921$ on all sizes. The cause of that trend and the infinite-size difference remain uncertain.

## Rebuild the numbers

From this directory run

```sh
sh reproduce.sh
```

The analysis needs Python 3, NumPy and SciPy. The script sets numerical libraries to one thread. It reads the archived data directly and regenerates four outputs before running an independent check.

- [`data/summary_final.txt`](data/summary_final.txt) shows the ensembles, main fits, first moments, size scans, correction models and region checks.
- [`data/estimator_comparison.csv`](data/estimator_comparison.csv) has one row per $(q,L_{\max})$, with $L_{\min}=24$. The prefixes `lin` and `invL` denote fits of $a-\delta\ln L$ and $a-\delta\ln L+b/L$. `Z` and `Y` are the fitted exponents of the corresponding corner-to-edge ratios. `_se` gives one statistical standard error. `Y_minus_Z` is the difference of separately weighted fits using `cov_ZY` for their covariance. `fit_of_difference` fits the paired log difference with its own weights. For $q=0$ both estimators give zero identically, as does $Y$ for $q=1$. Their goodness-of-fit fields are blank. The archive includes high moments for diagnostics. The tested grid is narrower.
- [`data/summary_final.json`](data/summary_final.json) includes the same upper cutoffs under `lmax_scan`. For example, `["lmax_scan"]["64"]["lin"]["moments"]["0.50"]` gives the four-size comparison. `log_ratios` follows `q_grid` order. `pairs` contains fits over lower cuts for six corner and edge choices. `fits_Z` includes regional slopes and log-density fits. `y=1.0` and the `_invL` suffix indicate the $1/L$ correction. The `d_alpha0` and `d_alpha0_Y` entries fit the derivatives of the two log ratios at zero. The `alpha0`, `mirlin`, `bulk`, `cyl` and `met` keys provide secondary checks. In the control groups `0.00` gives $\alpha_0$.
- [`data/sensitivity.txt`](data/sensitivity.txt) reports checks of the first-moment drift, the block counts and the statistical errors.

`analyze_final.py` constructs the paired log observables. `paired_fits.py` performs weighted fits and propagates covariance. `analyze.py` supplies the block reader and jackknife routines. The command-line analyses in `analyze.py` and `analyze_fss.py` are exploratory $Y$-only tools from the original submission.

To render the [size-cutoff figure](data/cutoff_comparison.png) from the CSV, run `python3 plot_comparison.py` with Matplotlib installed.

## Data

- `data/pilot/sq_L*.dat` and `data/prod/sq_L*.dat` contain the 17 critical square shards. Blocks at a common size are pooled by their accepted counts.
- `data/pilot/cyl_L*.dat` and `data/pilot/met_L*.dat` are cylinder and metallic controls. They do not enter the critical square fits.
- The three header lines contain the parameters and seed, ordered moment grid, and region sizes. `BLK_CNT` counts accepted realizations in each block. `RQ` and `LRQ` are sums of within-realization site averages of $\rho^q$ and $\rho^q\ln\rho$ respectively. `MAX_FRAC` is the maximum single-sample contribution as a fraction of a shard sum. To merge it, recover each maximum by multiplying by the corresponding shard sum, take the maximum and divide by the pooled sum. `HIST` is auxiliary. No histograms enter the fits.

## Uncertainty checks

Run `python3 verify_fits.py` for an independent check of the 140 rows of the comparison and their counterparts in the JSON. It reads the block sums without the analysis modules, checks the disorder seeds and counts, and computes each slope by projecting $-\ln L$ off the other design columns. It checks the per-size log ratios, standard errors and covariance, then forms the paired difference error directly from block deletions at fixed weights. It also checks the first moments, the predicted corner $\alpha$ values in the tested window and the edge scale for $q=0.50$.

The simulator floors site densities at $10^{-300}$ before taking logarithms. The verifier checks for possible clipping in the two main regions. If any site reached that floor, its contribution to the sum of $\rho^{-1/2}$ would be $10^{150}$. The sum over each accepted block is the region size times the corresponding `RQ` entry at $q=-0.50$. The largest such sum in the archive for these two regions is below $1.5\times10^7$. This check applies to recorded samples only.

[`sensitivity.py`](sensitivity.py) makes five additional comparisons for the main region pair at $q=0.50$, with results in [`data/sensitivity.txt`](data/sensitivity.txt).

1. **Block counts.** For a vector of block totals $t_b$ over $n_b$ realizations set $N=\sum_b n_b$, $m=\sum_b t_b/N$ and $d_b=t_b-n_bm$. Estimate the covariance of $m$ by $\sum_b d_b d_b^{\top}/(N^2-\sum_b n_b^2)$. For independent samples with common covariance $\Sigma$, the expectation of the numerator is $(N-\sum_b n_b^2/N)\Sigma$. This follows by expanding the residuals and using $\mathrm{Cov}(t_b,m)=n_b\Sigma/N$. Propagate it to the log ratios by the delta method, replacing each variation $d_{bg}$ by $d_{bg}/m_g$ before taking the log-ratio contrasts. The script refits with these variances and also reruns the original jackknife after excluding the pilot data.
2. **First moments.** The `C1`, `E1` and `R1` rows compare a constant to $a+b/L$ for $\ln Z_1^c$, $\ln Z_1^e$ and $r_1^Z$. Both descriptions impose zero limiting slope in $\ln L$. The two fits test whether finite-size variation can be accommodated under this restriction.
3. **Bootstrap.** In each of 10,000 draws, resample blocks with replacement independently within each shard, retaining the original number of blocks per shard. Use the same indices for all regions and moments, including the selected blocks' actual counts. Recompute both ratios, their slopes and the difference with fixed original weights and again with jackknife weights recalculated in each draw. The reported standard deviations use seed 2498. The resampling checks variability represented in the archived blocks. It cannot recover unobserved extremes.
4. **Nested sizes.** For a given model and estimator, let $h$ map the log ratios to their fitted slope (Section 4 of the solution). Pad the short-fit row by zeros for $L>64$. Use $h_{\rm full}-h_{\rm short}$ as the row for the change when adding larger sizes. Summing its squared entries times the respective per-size variances accounts for the shared data. The script also propagates the paired covariance to the change in the estimator difference.
5. **Common weights.** Let $z=r_{0.5}^Z$ and $y=r_{0.5}^Y$ denote the vectors of log ratios over sizes. The fitted difference is $h_Y y-h_Z z=h_Z(y-z)+(h_Y-h_Z)y$. The first term isolates the normalization change at fixed $Z$ weights, since $y-z=-0.5\,r_1^Z$. Reversing the order gives $h_Y(y-z)+(h_Y-h_Z)z$. Both calculations use the paired jackknife covariance of the two terms in the sum. Their individual errors should not be added in quadrature.

## Optional solver checks

A C++17 compiler, OpenBLAS and LAPACK are needed only for the simulator. Run in this directory, keeping new files outside the archive.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
g++ -std=c++17 -O3 -march=native -Wall -Wextra nd_su2.cpp -o nd_su2 -lopenblas -llapack -lm
./nd_su2 verify 0.02
./nd_su2 run 24 0 5.952 1 100 1 1001 replay_L24.dat 16 0.02
```

The final command repeats the first 100 attempted realizations of `data/pilot/sq_L24.dat`, corresponding to block 0. For a whole shard, take `L pbc_x W Ec n_samples n_blocks seed` from its first header line in that order, then give a new output filename, the leaf parameter 16 and `tau` from the header. The solver writes the largest first-attempt residual in `max_res`. Acceptance uses the final residual after any retry. Floating-point results may vary with the compiler and BLAS library.

To compare selected blocks to the archived sums directly, use

```sh
python3 replay_blocks.py ./nd_su2 --only sq_L24.dat
python3 replay_blocks.py ./nd_su2
python3 replay_blocks.py ./nd_su2 --dropped
```

The first command is a short example. The second checks block 0 of every square shard. The third checks all blocks with fewer accepted samples than attempts. The optional last simulator argument `sample_start` defaults to zero and lets the checks replay individual blocks with the correct disorder and retry seeds. For a shard with $N$ attempts and $B$ blocks, zero-based block $j$ spans attempts $\lceil jN/B\rceil$ through $\lceil(j+1)N/B\rceil-1$. Each replay checks the accepted count and all 672 entries of `RQ` and `LRQ` for its block, with relative tolerance $10^{-7}$. These checks reuse archived seeds and add no samples to any fit.

[Recorded solver checks](data/solver_validation.txt) include the six dense comparisons and both replay tables. Block 0 of each of the 17 critical square shards accounts for 2,463 attempts. The five blocks with exclusions account for another 330 attempts, with 325 accepted. In these replays, all accepted counts and 14,784 moment entries agreed at the saved precision. This is a spot check of the archived simulations.
