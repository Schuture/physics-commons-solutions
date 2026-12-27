# PC-011570 revision report

## Result

The revised submission offers a **cutoff-dependent estimate** on the original harmonic modes. Orthonormalizing selected raw bond dipoles gives a projector. The complementary weights add to the total density of states at every frequency. Identifying that complement with sound would require additional physics. The acoustic comparison here uses a separate dispersion fit to current-spectrum peaks.

The unplanted spring bound explains why narrow controls returned empty selections. Wider stiffness disorder alone selected 40–47 directions at disorder 0.50 and cutoff 1.5, and 28–33 at disorder 0.70 and cutoff 2. At full coupling a unit-stiffness host has an exact planted-subspace identity. The favorable disordered-lattice examples at cutoff 1.5 gave signed integral errors of −2.6% and +1.6%. In 2D the errors at the same cutoff reached −32.0% at lower coupling and −40.6% at full coupling with cutoff 2. Recomputing all 14 raw-projector errors at cutoffs 1.5 and 2 with exact Gaussian window masses changes them by at most 0.176 percentage points. The formula for the leading resonant correction now has coefficient one.

In the six main glass ensembles, the within-slice comparisons originally displayed span 0.79–0.98. Using every saved slice gives 0.19–0.98. Changing the cutoff from 2 to 8 reduces the window weight by factors of 3.62–30.06. The exported spectra retain this dependence.

## Reproduction

Run the following in the directory containing `solution.md`.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 review_checks.py
python3 summarize_results.py
python3 verify_results.py
python3 make_figures.py
```

- `review_checks.py` repeats the host, uniform-plant and signed resonant tests. `verify_results.py` audits synthetic weights, acoustic estimates, both correlation ranges, the 450 rows of `data/glass_spectra.csv` and the extra single-configuration example.
- To rebuild the synthetic projector data and check against the supplied SVD summaries, run `python3 recompute_projectors.py --out-dir work` then `python3 verify_results.py --synthetic-dir work`. The pinned calculation matched the SVD ranks, medians and projector metrics for all ten seeded cases. The comparison methods retain the original summaries. `python3 benchmark_synthetic.py --out-dir work` reruns all methods, including the slower baselines.
- Section 6 gives the C++17 and Python commands for the separate 2D glass example with the corrected generator. It includes the binary configuration and mode records. The 13 historical glass JSON records preserve the supplied aggregate data, using JSON null for missing values. The paired high-precision subset is taken from the original summary table. The historical configuration files are outside the supplied material. Only the archived statistics and curves can be audited for those ensembles.
- The platform format check `python3 check.py submission` returned `format ok`. It carries no physics score.

A clean-copy run passed the numerical checks. Regenerating the summary, CSV and all three figures reproduced the packaged files byte for byte. The corrected generator and analysis also reproduced the example configuration and mode table byte for byte. Only the run time differed in its JSON summary.

## Sources and tools

The problem statement, issue, three requests and submitted manuscript, code and data define the scope. The platform record cites [nonlinear phonon dispersion and excess](https://arxiv.org/abs/2605.04986), [experimental scattering and calorimetry](https://journals.aps.org/prx/abstract/10.1103/311v-1ftn) and [a molecular and atomistic glass comparison](https://arxiv.org/abs/2608.20049). The method uses the [bond-force-response operator](https://arxiv.org/abs/2106.16231).

Related methods checked for context include [mode enumeration](https://arxiv.org/abs/2404.12735), [Debye subtraction](https://arxiv.org/abs/2404.16996), [pseudoharmonic modes](https://arxiv.org/abs/2303.12887), [cage-relative displacements](https://arxiv.org/abs/2409.13169), [structure-factor methods](https://arxiv.org/abs/2601.19118) and [local response in a mean-field model](https://arxiv.org/abs/2607.23603). The benchmark numbers come from the supplied records and numerical checks. Tools included shell commands, web search and article records, Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, Matplotlib 3.10.8 and g++ 11.4.0.

## Open questions

The tests leave open a physically calibrated separation of quasi-localized motion from weak bonds and elastic heterogeneity, a cutoff chosen without labels, and transfer to other interactions and experimental observations. The glass evidence is limited by shared eigenvectors, finite bins, preparation history, mode coverage and the absence of independent target labels.
