# PC-007932 · Interaction and stability comparisons in 3D glasses

[Solution](solution.md) · [Numerical result](result.json) · [All pairwise rows](data/pairwise.csv) · [Response to review](RESPONSE.md)

The question is whether changing the interaction at comparable preparation and stability changes the low-frequency exponent. The three IPL-12 ensembles share a preparation protocol ($N=1500$, $T_p=0.10$, swap-assisted MD), subject to the swap-energy caveat in §2.1 of the solution. KA-LJ ($N=1000$, $T_p=0.55$, ordinary MD) is a separate comparison.

For the modes with $N\,PR>2$, we detected no pairwise difference in the fitted density exponent on $[0.01,0.50]\,\omega_0$ within fixed-box (FB) or shear-minimized (SM) states. The 12 pointwise 95% parent-bootstrap intervals include zero. The SM difference for $m=2$ minus $m=\infty$ is +0.63 [−0.14, +1.54]. The precision does not establish equivalence.

On $[0.05,0.70]\,\omega_0$, four pairs have 95% intervals excluding zero and nominal two-sample KS $p<0.05$ in **both** classes.

| Pair (first minus second) | Δβ FB | Δβ SM |
|---|---:|---:|
| polynomial − m=∞ | +0.343 | +0.377 |
| m=2 − m=∞ | +0.660 | +0.809 |
| polynomial − KA-LJ | +0.380 | +0.465 |
| m=2 − KA-LJ | +0.698 | +0.897 |
| polynomial − m=2 | −0.318 | −0.432 |
| m=∞ − KA-LJ | +0.037 | +0.089 |

Polynomial minus m=2 is borderline in SM alone. Its 95% interval includes zero when shared simulation seeds are resampled jointly. Under that check, the intervals for the first four pairs still exclude zero in both classes. See §§3.2–3.4 for every interval and KS result. KS reference values treat modes as independent and are unadjusted. A phonon-hybridization explanation remains untested for every pair. The large-system asymptotic exponent remains open.

The [Fig. 8 caption of Mocanu et al.](https://arxiv.org/pdf/2609.12665v2#page=7) already describes similar frequency dependence below $\omega_0$ for the three fixed-box IPL-12 spectra. The comparison here extends to additional stability classes and to KA-LJ.

## Reproduce the comparison

Run in this directory with Python 3, NumPy, SciPy and Matplotlib. The supplied spectra are the inputs. No compilation or new simulation is required.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 analyze_factorial.py
python3 verify_windows.py --write
python3 make_tables.py
```

To check the published numbers without writing files, use the following commands.

```bash
python3 verify_windows.py
python3 make_tables.py --check
```

The independent check reads all six archives, solves the likelihood score by bisection and checks all 160 comparison rows. It repeats the bootstrap with 50,000 draws for the 24 main FB and SM contrasts in §§3.2–3.3. The [full summary](data/summary_analysis.json) and [diagnostics](data/window_checks.json) report the underlying estimates. The two $N=3000$ archives are small size checks, excluded from the main contrasts.

## Optional trajectory check

The [archived comparison](data/replay_check.json) covers the first FB and SM states per file. This command builds the C++ engine with GNU C++ and OpenMP in an isolated directory. It recreates the original swap-energy ordering solely for the three primary IPL-12 replays. See §5 of the solution for scope and limitations. The output directory `replay/` must be new.

```bash
python3 replay_archive.py --models poly m2 minf kalj poly3000 minf3000
```
