# PC-009453 · Passive absorbers driven by finite growing pulses

This is a **partial result** for one linear passive nonmagnetic device across a carrier band. The growth scan uses complex growing exponentials with the observation window ending at pulse shutoff, in the long-pulse limit. Theorem 1 of `solution.md` gives a uniform finite-duration error bound. We also give finite-pulse brackets at five rates. All bands are in angular frequency, in units with $c=\omega_1=1$.

## What the growth scan shows

| Band | Energy tolerance | Largest sampled relaxed thickness in units of $d_{\rm Roz}$ | Sampled $\sigma$ |
|---|---:|---:|---:|
| $[1,2]$ | 0.01 | 2.37433 | 0.799 |
| $[1,2]$ | 0.10 | 2.55550 | 0.685 |
| $[1,5]$ | 0.01 | 1.60218 | 0.634 |
| $[1,1.2]$ | 0.01 | 6.30147 | 0.909 |

The step in $\sigma$ is 0.01 with local refinement to 0.001. Section 4.1 specifies all grids. The table describes sampled rates only.

For $[1,2]$ at 1%, the largest sampled intermediate bracket on $0.20\le\sigma\le3.00$ is **7.345% at $\sigma=0.753$**, from $2.37095$ to $2.54509$ times $d_{\rm Roz}$. Its width is $100(U/L-1)$, with $L$ the relaxed lower bound and $U$ the vacuum-plus-sheet construction. At $\sigma=0.8$ it is 7.091%, and at $1$ it is 4.188%. These are widths of brackets on the physical infimum. The exact advantage of distributed slabs over a spacer plus sheet remains open. For a **finite pulse** with $\sigma T_p=8$ at $\sigma=0.753$, §4.1 gives $[2.36818,2.54957]$ in the same thickness units.

A bare vacuum gap is **optimal to leading order** at fast growth. Theorem 3 gives approximate brackets of 0.59135–0.62832 at $\sigma=5$ and 0.30930–0.31416 at $10$ in units of $d_{\rm Roz}$ on this octave. Under the local scalar assumptions of §2, Proposition 3a proves that vacuum minimizes the **line** thickness at 1% and $\sigma\ge5\omega_1$. The exact **finite-pulse** infimum remains open. For $\sigma T_p=8$, the finite-pulse brackets are approximately 0.627405–0.628317 and 0.313702–0.314159, respectively. A vacuum gap tuned to the finite-pulse 1% threshold stores 99% at shutoff, returns that 99% later and dissipates zero.

## Reproduce and check

Run commands in this folder. Use Python 3.10 and install the dependencies in `requirements.txt`. The three independent checks of the supplied data need only `python-flint` and the standard library.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 verify_growth.py
python3 finite_examples.py
python3 verify_energy.py
```

- `verify_growth.py` checks the witnesses, thickness ratios and gap percentages in `growth_witnesses.jsonl` and `table_growth_scan.csv`. It uses ball arithmetic over each full carrier band and the compactified pole interval at the sampled rates. The growth-rate extrema themselves are discrete. It also verifies the ordering of the four sampled highs and checks sheet lower bounds at $\sigma=0.753,0.8,1$ to resolve the largest sampled sheet-to-relaxed separation.
- `python3 scan_growth.py` regenerates those two files using NumPy, SciPy and Clarabel. Rerun `python3 verify_growth.py` after regenerating them. Each construction uses one admittance across the full band at its sampled rate. No optimization is needed to check the saved witnesses.
- `finite_examples.py` uses `finite_witnesses.json` for finite-pulse brackets on $[1,2]$ at 1% with $\sigma T_p=8$. Run `python3 finite_examples.py --generate` to regenerate and verify the three pairs of witnesses.
- `verify_energy.py` reads `results_pc009453.json` and writes `energy_checks.json`. It checks the lossy design D over the whole carrier band at finite duration and bounds the late reflection from below by integrating a spectral inequality. Section 4.3 distinguishes these bounds from finite-time simulation and quadrature estimates.
- `python3 review_baseline.py` regenerates `table_review_baseline.csv` with the original solver grids for the requested comparisons. Small feasibility errors in these coarse calculations are visible in the `primal_max_r2` column.
- `python3 fast_growth.py` writes `table_fast_growth.csv` and compares the impedance equation in Proposition 3a with direct transfer through sample layers. `python3 small_growth.py` prints the slope and bandwidth threshold in Corollary 2.1.
- `python3 plot_scan.py` renders `octave_scan.png` from the primary scan, using Matplotlib.
- `python3 solve_pc009453.py` runs the longer original comparisons, multilayer models, time-domain simulations and pulse controls. It writes `results_pc009453.json`, `table_complex_freq_bounds.csv` and `table_time_domain_energy.csv`. The new scan is separate from those coarse numerical estimates.

The revised issue text is in `issue.md`, the claim is in `result.json` and the numbered reply is in `RESPONSE.md`.
