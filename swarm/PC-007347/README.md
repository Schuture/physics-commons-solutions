# PC-007347 · Total-spin corrections to eigenstate thermalization

[Solution](solution.md) · [Revised issue](issue.md) · [Reply to reviewers](RESPONSE.md) · [Result](result.json)

This is a partial result. The regular spin projection in Part I.1 addresses both the scalar and quadrupole examples of Murthy et al. For zero mean spin, the time-average bounds also require the ETH, energy and spin-distribution hypotheses stated there. The frequency-resolved KMS powers and asymptotic Gaussianity remain open.

## Reading the KMS results

Part II.3, Table B lists **115** nonzero-spin-change residuals $R=-\Gamma_S^{\rm KMS}$ including their signs, frequency coverage and $Q=L^2 R/S$. Only a rough grouping at small spin density is visible for $B$, $\beta=0$, $[1,3]$. The five points at $S/L\le1/6$ span $27.95$–$32.48$. At $(L,S)=(16,3),(18,4),(20,5)$ the values are $41.6,57.0,51.7$, each with just one frequency center.

Table C gives **all 88** exponent fits from `ed_fss_summary.json`. These are 44 fixed-$S$, 36 fixed-$S/\sqrt L$ and 8 fixed-$S/L$ entries. Each uses three or four sizes. Of the 88, 27 repeat the same sizes and trajectory under a different cutoff label. The central exponents range from $-8.65$ to $5.68$. Formal standard errors range from $0.30$ to $16.72$ (median $1.02$). They exclude systematic uncertainty from small sizes, binning and the density estimate. The fixed-$S/\sqrt L$ data disfavour a leading $L^{-1/2}$ dynamical residual but do not establish the conditional powers $2,3/2,1$. An entropy contribution of order $L^{-1/2}$ remains possible.

Ranges and formal errors below use all stored labels, including repeats. Distinct fits can still use some of the same measurements.

<!-- BEGIN TABLE SUMMARY -->

| Trajectory | Labels | Distinct fits | Range of α | Min SE | Median SE | Max SE |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Fixed S | 44 | 30 | -8.647 to 5.684 | 0.360 | 1.325 | 16.723 |
| Fixed S/√L | 36 | 23 | 0.610 to 3.883 | 0.304 | 0.810 | 2.079 |
| Fixed S/L | 8 | 8 | -0.265 to 2.929 | 0.314 | 0.887 | 1.623 |
| All | 88 | 61 | -8.647 to 5.684 | 0.304 | 1.019 | 16.723 |

<!-- END TABLE SUMMARY -->

For $B$ at $\beta=0.1$ in $[1,3]$, the fits at $S=3$, $S/\sqrt L=0.67$ and $S/L=0.167$ yield $3.83\pm0.50$, $3.12\pm0.43$ and $2.28\pm0.44$. Their differences from the respective predictions exceed the formal errors. Using only the frequency center shared across all sectors, $\Omega=1$, gives $2.83\pm0.56$, $2.01\pm0.58$ and $1.30\pm0.53$. These are sensitivity checks on the same data.

[All low-window $B$ points](kms_scaled.png) · [All distinct fixed-$y$ fits](kms_fixed_y.png)

## Quick verification

Run these commands in this folder. This check needs only the Python standard library.

```bash
python3 review_tables.py
python3 review_tables.py --data ed_rerun_summary.json
```

The first command uses the original archive `ed_fss_summary.json`. The second uses the separate [numerical rerun](ed_rerun_summary.json) and prints the maximum differences against the archive. These files cover the same measurements and fit labels.

The script checks the decomposition and rescaling of every nonzero-spin-change row. It reconstructs the eligible spin trajectories, independently recomputes all KMS and diagonal exponent fits (including errors, prefactors and sample counts), and compares the Part II tables to the data. `python3 review_tables.py --write` refreshes the marked tables. Both `fixed_y` and `fixed_s` use linear interpolation in spin, with the original cutoffs and no extrapolation.

The supplementary file `review_checks.json` contains the observables used to match mean energy in the scalar comparison and the low-window $B$ measurements by frequency and momentum. For each center the four counts are ordered by $(\Delta S,\omega)=(-2,+\Omega),(-2,-\Omega),(+2,+\Omega),(+2,-\Omega)$. The momentum lists start at index 1 and use `null` if a log combination is unavailable. `review_tables.py` reconstructs the original 18 low-window $B$ rows and the extra fits at a common center. The supplementary fits are separate from the 88 stored entries.

Two unavailable variance-ratio diagnostics for $A$ at $L=14,S=0$ use JSON `null`. This leaves every KMS entry unchanged.

## One-thread numerical reproduction

The analytic and ED scripts use Python with NumPy, SciPy, SymPy and Numba. Versions used for the checks were Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, SymPy 1.14.0 and Numba 0.61.2. Set the thread limits before importing numerical libraries. Use an empty cache directory for a new ED run. Analysis reads every `ed_L*.npz` in that directory.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 su2_eth_analytic.py
python3 small_ed_check.py
python3 su2_eth_ed.py --sizes 10 12 14 16 18 20 --checkpoint --ed-dir ./ed_cache --out-json ./ed_rerun.json
python3 review_checks.py --ed-dir ./ed_cache --out ./checks_rerun.json
python3 review_tables.py --data ./ed_rerun.json --checks ./checks_rerun.json
```

`su2_eth_analytic.py` writes `analytic_results.json` beside the script. The `--checkpoint` option saves each momentum block. Repeating the command reuses finished blocks, so start a new directory when changing the code or parameters. The ED command uses the periodic chain with $\lambda=3$ and stores the new summary separately to preserve the archived values. To repeat the analysis with existing caches, use `python3 su2_eth_ed.py --analyze-only --ed-dir ./ed_cache --out-json ./ed_rerun.json`. The narrow-bin diagnostic reruns $L=18$. On the full rerun the maximum absolute differences from the archive were $1.08\times10^{-11}$ for $R$, $2.15\times10^{-9}$ for $Q$, $6.68\times10^{-10}$ for $\alpha$ and $7.17\times10^{-11}$ for its formal SE (rounded). Floating-point roundoff may differ across math libraries. The full run is much slower than the table check, especially at $L=20$.

`review_checks.py` reads the same cache and does no new diagonalizations. `small_ed_check.py` tests the block construction against an independent product-basis calculation. The optional figures use Matplotlib (tested with 3.10.8). `python3 plot_kms.py` regenerates both PNGs directly from the KMS archive.
