# PC-008436 revision report

## Result

For the stated Haldane and spin-conserving Kane–Mele families, a path in each sector connects spatial inversion partners while keeping the gap open, the index fixed and inversion symmetry broken. In a unique periodic response to a half-cycle-antisymmetric drive their harmonic fields differ by a factor of (-1)^(n+1). This excludes a gap-stable common-phase-invariant classifier that must change under the relative even–odd sign flip on those measurable pairs. The Rice–Mele chain illustrates a gapped path with inversion-symmetric intermediate points.

The grid correction affects Main Result 4 and Sec. 3.3. The former apparent exception at high even orders disappears. Using 336 × 336 momenta and 1120 RK4 steps per cycle, the changes for orders 10 and 12 are +3.095 and +3.033 rad when varying the sublattice potential and +2.297 and +2.161 rad when varying intrinsic spin-orbit coupling at fixed potential. All 24 shifts are closer to $(n+1)\pi$ than to $n\pi$. The shifts have order-dependent residuals, especially on the second cut.

At 1120 steps per period, the largest change among all 24 shifts on refining the grid from 288 to 336 points per direction was 0.0001172 rad. At fixed Nₖ = 336, the largest change from 560 to 1120 steps was 0.0001584 rad. These are empirical differences. The study uses the same two spin blocks, Hamiltonian, drive, relaxation and Fourier convention as the original. It exploits the affine one-period RK4 map to impose periodicity and checks it against explicit propagation from the occupied band. The direct comparison uses 22 warm-up cycles at 280 steps per cycle on the 54 and 96 grids and at 200 steps on the 144 grid. The maximum difference in the 72 shifts is 7.29 × 10⁻¹⁰ rad. The static check uses valley masses and FHS indices on a separate 66 × 66 grid.

## Reproduction

Run in the directory containing `solution.md`. Python 3.10, NumPy 2.2.6 and Numba 0.61.2 were used. The numerical scripts use CPU double precision. The independent arithmetic and data checks need only Python's standard library.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PC008436_WORKERS=1
python3 verify_results.py
python3 run_pc008436.py --show
python3 run_pc008436.py --case 144 200
```

The first two commands check or display the saved data. I reran the third command in a clean copy and recovered both phase columns and both pairs of distances at all twelve orders to the displayed precision. Use `--direct 144 200` to run the original warm-up solver for that comparison, `--inversion` to regenerate all Sec. 3.3 data, or `python3 run_pc008436.py` for the full numerical suite. The results are in `km_convergence.json`, `results_data.json` and `convergence_spotcheck.json`.

The two band-inversion arrays in `results_data.json` cover orders 1–12, the range of the posted table. I dropped the unreported coarse-grid entries for orders 13–15 from these arrays. The separate inversion-partner checks in Sec. 3.1 retain their original order ranges.

I recalculated the band-inversion study and regenerated the drive and integrator checks with `--spotcheck`. All 60 phase differences and three integrator discrepancies in that file agreed with the submitted values. The amplitudes agreed to floating-point precision. I retained the other baseline simulations, including the pulse examples, and checked the same-phase residuals from the saved spectra.

The supplied format checker only checks the presence and basic format of the submission files. The mathematical argument is in Secs. 1–2. The verifier checks the discriminant identity, gap arithmetic, topology labels and phase tables independently of the simulation code.

## Sources and tools

- The supplied problem, platform issue, review, submitted solution, Python solver and data.
- [Qian et al., Sec. III and Figs. 2, 4–5](https://arxiv.org/pdf/2106.14263#page=6) for the Kane–Mele model, parameters, pulse observable and sign reversal at zero sublattice potential.
- [Neufeld et al., Sec. III E and Fig. 6](https://arxiv.org/pdf/2303.17300#page=14) for the first-principles time–frequency comparison of BiH and Na₃Bi.
- [Fukui, Hatsugai and Suzuki](https://arxiv.org/abs/cond-mat/0503172) for discretized Chern numbers and [Riaz et al.](https://doi.org/10.1088/1361-648X/aea1b4) for general background.
- The literature was checked against the primary papers using web search and the arXiv PDFs. Python, NumPy and Numba were used for simulation and verification. I checked the Python source with Ruff, the Markdown structure with markdown-it-py and the math syntax with [KaTeX](https://katex.org/).

## Limits

Classifiers insensitive to this flip, classes of fixed sublattice-potential sign, generic fixed-CEP pulses, Rashba spin mixing, first-principles materials and interactions remain open. The comparisons across a true band inversion are between selected endpoints. They do not locate a phase jump as a function of the tuning parameter. A time–frequency peak in a finite pulse and a continuous-wave Fourier phase are different observables. No quantitative correspondence between them is inferred here.
