# PC-011571 revision report

## Result

The revision retains a finite-window comparison at density 1 in unpinned IPL-10 glasses. It withdraws the monotonic stability claim and the interpretation of bond eigenvalue tails as measured frequency exponents. The table distinguishes the original N = 4000 estimates from a seeded check using 20 regenerated minima per preparation. CR, PW and D refer to the excess cage-relative norm, plane-wave complement and raw dipole projection. The last two columns use the Rayleigh frequency of each normalized displacement response selected at the original bond cutoff.

| T_p | Original minima | CR / PW / D | Linear Debye | λ cut | Rerun median Ω | Below / within / above mixed band |
|---|---:|---:|---:|---:|---:|---:|
| 0.50 | 80 | 2.29 / 1.77 / 1.94 | 3.62 | 0.624545 | 0.542 | 6 / 281 / 139 |
| 0.14 | 64 | 2.54 / 2.10 / 2.26 | 2.86 | 0.564455 | 0.588 | 2 / 221 / 202 |
| 0.08 | 40 | 2.87 / 2.53 / 2.67 | 1.56 | 0.365670 | 0.953 | 0 / 19 / 382 |

The 95% intervals of the original fits overlap for the two colder preparations within each filter. Approximate intervals for the preparation contrasts using the archived bootstrap errors also include zero for that step. For 20 regenerated minima per preparation, the Tp=0.08 minus 0.14 contrasts are +1.26, +1.17 and +1.42 (cage-relative, plane-wave complement and raw dipoles). All three subset percentile intervals lie above zero. The 0.14 minus 0.50 contrasts are −0.07, −0.01 and −0.05, with all three intervals including zero. These refits use the original windows and seed sequences. They show sensitivity to sample selection.

A positive-residual cumulative fit to the continuum Debye excess reverses the ordering on the original ensembles. Moving the residual floor or using a discrete sound reference appreciably changes those estimates. A separate nonlinear calculation now includes both dispersion signs and counts the wavevector disks analytically. Its corrected slopes are 3.88, 2.85 and 1.55.

The ancillary three-size spread for T_p = 0.08 is withdrawn because the old N = 4000 grid descended from 0.23404 to the nominal upper cutoff 0.20508. There were zero frequencies in that sub-acoustic window. The bond frequency distributions overlap the mixed band at the two warmer preparations and mostly exceed its upper limit at the coldest.

## Reproduction

Run in the directory containing `solution.md`. The first three Python commands reconstruct the diagnostics, tables and figures. The fourth checks the data, numerical identities and printed values and solves the generalized eigenproblem directly in particle space. The last two independently regenerate the spectra from the included coordinates and compare against the saved tables.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p work
export MPLCONFIGDIR="$PWD/work/matplotlib"
python3 review_analysis.py --out work/review_checks.json
python3 make_tables.py
python3 make_figures.py --from-summary --fig-dir work/figures
python3 verify.py --particle-basis
python3 bond_frequencies.py --states data/states.npz --out work/replay
python3 verify.py --replay work/replay
```

The C++ batch engine, seeds, sweep counts and optional larger runs are described in `REPRODUCE.md`. The original unaggregated spectra were not part of the posted material. Original marginal fits and their bootstrap errors are preserved as inputs, with new contrasts and regressions derived from the posted summaries. The new subset reuses seed sequences. It checks frequency support and window choices without increasing the original sample counts. The format checker is separate from numerical verification.

## Numerical validation

The saved-coordinate replay reproduced the numerical summary exactly. A separate generalized eigenproblem in particle coordinates gave the same counts for 1,252 selected directions, with maximum absolute differences by rank of 4.30 × 10⁻¹¹ in the eigenvalue and 8.43 × 10⁻¹⁰ in the response frequency. The largest rms force over the 60 regenerated minima was 9.99 × 10⁻¹³. At the first seed of each preparation the maximum relative discrepancy between the Hessian action and the central force difference was 1.60 × 10⁻⁹. The six figures regenerated identically from the distributed data. The original checker returned `format ok`.

## Sources and tools

* Supplied problem statement, platform issue, three review requests, original solution, numerical summary, C++ simulation and Python analysis files.
* The primary comparison uses Wang, Szamel and Flenner, [Phys. Rev. Lett. 127, 248001](https://doi.org/10.1103/PhysRevLett.127.248001), [preprint](https://arxiv.org/abs/2107.01505), [2022 erratum](https://doi.org/10.1103/PhysRevLett.129.019901) and [subsequent discussion](https://arxiv.org/abs/2211.07543). Also relevant are [Fu, Zheng and Wang](https://doi.org/10.1088/1674-1056/ad205e) on the quadratic excess and [Lerner and Bouchbinder](https://arxiv.org/abs/2208.05725) on size effects.
* Method comparisons use [Giannini et al.](https://arxiv.org/abs/2106.16231), [Mahajan et al.](https://arxiv.org/abs/2409.13169), [Shiraishi et al.](https://arxiv.org/abs/2301.06225) and [Richard et al.](https://arxiv.org/abs/2303.12887).
* Literature lookup used web search and article PDFs. Calculations used g++ with C++17 and OpenMP, Python, NumPy, SciPy sparse linear algebra and optimization, and Matplotlib. Each calculation used a single CPU core.

## Still open

A filter's sensitivity to the local component and its residual acoustic weight may both depend on frequency. The Debye excess can include acoustic corrections. The largest multi-sample N is 4000 and the coldest protocol shows evidence of aging. Neither the existence of a limiting power law, its exponent nor its preparation dependence is resolved for the large-system limit at fixed density and preparation taken before the low-frequency limit.
