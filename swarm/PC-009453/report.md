# PC-009453 revision report

## Main result

One device must meet the energy tolerance at every carrier. For long complex growing pulses observed through shutoff, the line problem gives the following largest **sampled** relaxed thickness ratios, in units of the corresponding steady Rozanov thickness.

| Angular frequency band | Energy tolerance | Growth rate in units of the lower frequency | Ratio |
|---|---:|---:|---:|
| [1,2] | 0.01 | 0.799 | 2.37433 |
| [1,2] | 0.10 | 0.685 | 2.55550 |
| [1,5] | 0.01 | 0.634 | 1.60218 |
| [1,1.2] | 0.01 | 0.909 | 6.30147 |

For the first benchmark, the widest sampled physical bracket over 0.20 to 3.00 has endpoints 2.37095 and 2.54509 at 0.753, a width of **7.345%** relative to the relaxed lower bound. At 0.8 it is 7.091%, and at 1 it is 4.188%. The growth grid is discrete. At each rate the numerical checks cover whole carrier and pole intervals. At 0.753 a separate lower bound for the sheet class resolves the ordering even against 0.752.

For finite pulses with $\sigma T_p=8$ at 0.753 the bounds become 2.36818 and 2.54957. At growth rates 5 and 10 the finite brackets are approximately 0.627405–0.628317 and 0.313702–0.314159 in the local scalar model. A vacuum gap tuned to the finite 1% threshold stores 99% of incident energy at shutoff, returns that 99% later and dissipates nothing. Section 4.3 also separates storage, late reflection, late loss and residual energy for lossy examples.

Theorem 3 gives leading-order optimality of vacuum at fast growth. Proposition 3a separately establishes minimal vacuum thickness for the limiting line condition at 1% and $\sigma\ge5\omega_1$ in the stated 1D model with real, scalar, local passive polarization. No such exact minimum is claimed for finite pulses.

## Reproduction

Run from the folder containing `solution.md` with Python 3.10 and the versions in `requirements.txt`. The first three commands after the environment settings check the supplied numerical data and need only python-flint. The remaining commands regenerate the studies. The longer baseline and simulation commands can be run separately.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 verify_growth.py
python3 finite_examples.py
python3 verify_energy.py

python3 scan_growth.py
python3 verify_growth.py
python3 plot_scan.py
python3 finite_examples.py --generate
python3 fast_growth.py
python3 small_growth.py
python3 review_baseline.py
python3 solve_pc009453.py
python3 verify_energy.py
```

The verifier checks 1,279 samples including 353 intermediate physical brackets. A clean regeneration reproduced the growth scan, fast-growth table, original-grid review comparisons and both witness files byte for byte. The full simulation rerun reproduced all existing numerical fields in the original results and now records the actual end times of the carrier sweeps. The spectral and finite-pulse checks passed on the regenerated data. In the fast-growth propagation check the maximum amplitude discrepancy over 96 layer updates was $5.45\times10^{-13}$. This numerical comparison checks the implementation. The analytical argument is in §3. The platform format checker reports `format ok` and does not assess the physics.

## Sources and tools

The revision uses the supplied platform problem and prior-results record, posted issue, reviewer requests, original solution, scripts and data. The original bibliography is retained in §7 of `solution.md`. The record links the [single-pulse all-time result](https://hexagonmath.org/pdf/2612.01883v1) and [experimental reflection integral](https://arxiv.org/abs/2611.38686). The distinction between these and the one-device windowed problem is discussed there. The references are from the supplied documents. No external paper or measurement was needed to obtain the revised numbers.

Calculations use NumPy and SciPy, Clarabel for conic optimization, CVXPY in the original comparisons, Arb via python-flint for independent checks, and Matplotlib for the scan figure. See `README.md` for file roles.

## Remaining questions

The physical infimum at intermediate growth remains bracketed. A general layer may outperform the tested sheet construction. No continuous extremum in growth rate is asserted. The exact finite-duration infimum, including for later window closure, general pulse envelopes and individual real phases, remains open. Finite-difference late energies stop at a finite horizon. The exact vacuum return and spectral lower bounds are reported separately from those estimates.
