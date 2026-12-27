# Stationary ARW avalanche extent · PC-013976

**Partial result.** The full archived series at $a=1/4$ give fitted exponents **0.2055–0.2760** (about **0.20–0.28** rounded outwards) as the correction exponent varies from 0.10 to 1.00. This is a spread of fitted values for the specified models and sizes. Other fractions and size cuts can give wider spreads. No uncertainty interval for an asymptotic exponent is claimed. Both a power near one quarter with corrections and a corrected logarithmic decay remain plausible. The rigorous result is a finite-volume lower bound in terms of the stationary variance of the central sleeper count.

- [Solution and proofs](solution.md) · [Numerical tables](fit_tables.md) · [Sensitivity figure](sensitivity.png) · [Machine-readable claim](result.json)
- [Replacement issue text](issue.md) · [Response to review](RESPONSE.md)

## Reproduce the fits

Use Python 3 with NumPy and SciPy. The reference run used Python 3.10, NumPy 2.2.6 and SciPy 1.15.3. Run these commands from the directory containing this README.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 analyze_arw.py
python3 tables.py
python3 certify_limit.py
python3 verify_fits.py
```

The first script reads the 35 archived files in [data/](data/) and rebuilds [data_summary.json](data_summary.json). The second rebuilds [fit_tables.md](fit_tables.md). The third independently bounds the uncapped shifted-log objectives at the power limit. The fourth uses simultaneous nonlinear least squares to check 570 varied-correction fits, 120 reciprocal fits and the numerical fields of [result.json](result.json). It also reproduces the two historical amplitude caps as a control, separate from the uncapped fit. No simulation is required for the refits. To regenerate into other files, use `python3 analyze_arw.py data new.json`, `python3 tables.py new.json new.md`, `python3 certify_limit.py new.json data` and `python3 verify_fits.py new.json`.

To recreate Figure 1 use `python3 plot_fits.py` with Matplotlib (reference version 3.10.8). It accepts optional input JSON and output PNG paths.

### Data and model keys

The three scaling series are `lam1o3`, `lam1` and `lam01` for $\lambda=1/3,1,0.10$. There are 21 odd-size files, five auxiliary even-size files, two auxiliary $\lambda=2$ files and seven single-size sweep files. Each `# fracs` entry starts with threshold label, distance, tail probability and chain standard error. The `R` records contain extent counts. The `# per_chain_p` rows contain fractions for each chain. `analyze_arw.py` verifies these against one another, using the original ten-decimal probabilities and SEs in the fits.

In `data_summary.json`, start with `series → lam1o3 → fits → 0.25`. The key `max` denotes the farther endpoint, outside the six fixed interior fractions. Sample sizes and measurements are under `rows_compact`. The key `sensitivity_025` holds separate fits dropping one or two small sizes or the largest size.

| Fit key | Model | Response |
|---|---|---|
| `mult_free_beta` | $C n^{-\beta}(1+b n^{-w})$, 19 fixed choices of $w$ | $P$ |
| `power_P` | $C n^{-\beta}$ | $P$ |
| `polylog` | $C/(\log n+c_0)^k$, uncapped, including the power limit | $P$ |
| `pade_free`, `log_corrected` | $1/P=c_1+c_2 X^q$ with $X=n$ or $\log n$ | $1/P$ |
| `pade_P`, `log_corrected_P` | Same reciprocal curves, refitted | $P$ |
| `pow_all`, `pow_ge801` | Original log-linear power slopes, all sizes or $n\ge801$ | $\log P$ |

[extent_fits.py](extent_fits.py) implements the fits. The `se` field is conditional on a specified correction and estimated weights. The `chi2` field is the unnormalised weighted sum of squares. A shifted-log `power_limit` has no finite $c_0,k,C$, so those fit fields and the regular three-parameter degrees of freedom are null. `fixed_shift` shows convergence at $a=1/4$. The fit tables do not combine scores across fractions.

## Sampling and checks

```bash
python3 indep_verify.py
gcc -O3 -Wall -Wextra arw_sim.c -lm -o arw_sim
python3 verify_small.py ./arw_sim
./arw_sim chain 101 0.3333333333333333 40 3000 20261225 replay.dat
```

The independent Python check uses small-state transition matrices and a FIFO simulator. The small C check runs 20 chains of 10,000 drives in each of six cases. The example C command replays `prod_lam1o3_n101.dat`. For another production run use `./arw_sim chain n lambda M T seed out.dat [max_lag]`. Read $n,M,T$ and seed from the first line. Pass the largest lag in the file's `AC` records (128 for $n\ge6401$, otherwise 64). For `lam_mode=2` supply `0.3333333333333333` for one third, since the rate printed in the header is rounded. Elapsed time is machine dependent. The seven `sw_*` files use an older output format and are retained as auxiliary data only. The largest simulations are substantially more expensive than refitting the archives.

### Separate check with new seeds

The [replication/](replication/) runs use the same C sampler at $\lambda=1/3$, a different seed $8675309+n$ for each of six sizes from 101 to 3201, and the chain counts and lengths in [replicate.py](replicate.py). None of these runs enter the archived fits. Run `python3 replicate.py` to read the supplied files and print [the comparison](replication.txt). The script compares $a=1/4$ probabilities, reports the deviation of the mean jump count from its exact value in estimated standard errors, scores the seven-size archived curves on the fresh sample with their parameters fixed, then refits each sample on the six shared sizes. The fixed curves are evaluated at previously measured sizes, so this checks sensitivity to sampling noise within the observed range.

To repeat the simulations, compile the C program as above and run `python3 replicate.py --simulate ./arw_sim --directory replay_check`. Choose a new directory. The simulation is much slower than analyzing the saved files.
