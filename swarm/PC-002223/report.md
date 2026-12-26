# PC-002223 revision report

## Result

The claim is partial. The four-regime cutoffs fail the lattice comparison. At $L=16$, the nominal one-step control has shell excess 0.91 and loop area 1.82, both above 0.5. Nominal R1 gives 3.45 and 9.76. The two core-adjusted shell slopes differ by 0.000701, with a working standard error of 0.001673 if the fits are independent. For the control, 4000 resamples of whole launches give 95% percentile intervals of [0.71, 1.13] for shell excess and [0.96, 2.65] for loop area. Changing to a separate intercept at each core size gives a slope difference of $0.000811\pm0.001713$ under the same independence approximation. Only five different core and shell count pairs are shared out of 40 observed in each setting. The bulk stability and density claims are withdrawn for every lattice setting. The disabled call and fixed note have been removed.

At the original shell cutoff of 80 ions all six NaCl scenarios give the historical R2 output. At 15 mol/kg with fast shell mobility only the loop trigger fires, with area 2.12. At 18 mol/kg the input amorphous driving force is positive. The pure disordered profile has its maximum at 107 ions on the integer grid and is strictly concave. At cutoffs 140 and 160 the historical R3 test accepts the reflecting boundary as a minimum. The derivation is in Section 7.1 of `solution.md` and is checked by `verify_revision.py`.

The retained positive results concern a local capillarity condition and the kinetic sufficiency of a core-only description under stated model assumptions. With a full reactant slice, changing only shell mobility in a fixed-energy finite chain gives a rate ratio of 2.1745. The product model and the six-state loop example show the limits of inferences from projection and path statistics.

## Numerical checks

* Regenerating the finite-chain calculations in a clean copy gave byte-identical results. The ten archived master-equation field arrays and the original class labels agree with the posted ones. A separate symmetric conductance solve gave maximum absolute differences of $9.76\times10^{-11}$ in the restricted-flux ratio and 0.000132 in loop area over the NaCl comparisons. The discrete concavity test and the second derivative in Section 7.1 certify the absence of an interior minimum on the model’s pure disordered slice at 18 mol/kg.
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
