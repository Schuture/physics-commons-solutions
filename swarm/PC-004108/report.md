# PC-004108 revision report

## Main result

The 21.56–32.11 K phase ranking is withdrawn. The revised calculation keeps the mean sampled cell shape and molecular centroids when constructing the thermodynamic integration (TI) references. It uses the three original input records at 50 K, zero imposed pressure, eight beads, the charged rigid model and a 10.5 Å cutoff. The FCC reference is supplied independently of the search.

| Input | Number of molecules | Fixed shape minus cubic FCC | Flexible shape minus cubic FCC | Flexible mean geometry |
|---|---:|---:|---:|---|
| `q_r5` | 36 | +18.73 ± 6.96 | +5.80 ± 1.88 | FCC-like, with late drift |
| `q_r0` | 48 | +33.06 ± 1.32 | +4.40 ± 3.26 | Two HCP-like and two FCC-like layers |
| `st_r0` | 72 | +25.67 ± 2.14 | +0.85 ± 1.65 | HCP-like |

These are finite-cell differences in the posted convention, in K per molecule. They use the newly calculated cubic FCC reference of −1316.82 ± 0.95. An independent flexible `q_r5` repeat gives −0.32 ± 1.57 relative to cubic FCC. Its opposite sign and the changes between production halves caution against a phase ranking. The uncertainties cover grouped TI samples only. The constrained runs are shorter. Their comparison with flexible cells includes changes in site positions, orientational sampling and equilibration as well as cell strain. The three mean orientational order parameters are 0.047, 0.042 and 0.053. None establishes a separate localized phase.

The original callers included a missing header. The replacement was reconstructed from the submitted interfaces, model and tests. Old random trajectories and results are not assumed reproducible. Earlier auxiliary output is isolated in `archive/`. The revised issue text is in `issue.md` and the numbered reply is in `RESPONSE.md`.

## Reproduction and checks

From the revised folder, follow section 5 of `solution.md`. Use `bash verify.sh` to rebuild all programs, run seven test groups and nine short simulations, reject two deliberate reversions of the geometry transfer, and recompute the published numbers from the saved records. The verification includes the recorded periodic site assignments, mixed stacking and the figure. The independent NumPy skew-cell energy differs from C++ by 1.14 × 10⁻¹² K per molecule. The maximum moving-list discrepancy was 4.55 × 10⁻¹² K.

Run `bash run_search.sh` to repeat both seeded 64-candidate searches. Both JSON files matched the saved ones byte for byte. Run `bash run_quantum_suite.sh` for all nine production calculations or pass individual labels. The production cases were run by label. The final schedules for `q_r0` and `st_r0` use 12 blocks each. After interruptions I repeated both from the beginning. The first four blocks of `q_r0` and all twelve blocks of `st_r0` matched the saved intermediate records byte for byte. Such reruns are reproducibility checks, not independent samples. Only one record per seed enters the tables.

Clean reruns of the original seed for `q_r5` and both FCC controls also reproduced the production JSON records and histograms byte for byte. The documented analysis of the nine production records regenerated `summary.json`, `lattice_fits.json` and `relaxation.svg` identically.

For independent reanalysis use `python3 -B summarize_all.py build/rerun --suite production --write build/summary.json`. The corresponding periodic assignment and plot commands are in section 5. The data analysis uses NumPy. Optional space-group output does not determine the structural labels. A second build with `g++ -O2 -std=c++17 -DCH4_SCALAR -ffp-contract=off` passed all seven tests and matched the native limit log. In a separate copy, the scalar two-bead `q_r5` calculation with the default strain setting also matched the explicit strain run.

From the parent directory, `python3 check.py submission` returns `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. It checks format only.

## Sources and tools

* The supplied problem, original issue, review, C++ callers, tests, Python model and search records define the question, potential and starts. The [submitted GitHub tree](https://github.com/Schuture/physics-commons-solutions/tree/b51fb0e53bc0f27203f929589ed86ccab10f544e/swarm/PC-004108) was checked for the header.
* [Maynard-Casely, Hester and Brand, IUCrJ (2020)](https://journals.iucr.org/m/issues/2020/05/00/zx5020/) describes the experimental methane phase-I target.
* [Poletaev and Oganov](https://arxiv.org/abs/2512.24849) and [Kapil and Engel](https://arxiv.org/abs/2102.13598) provide context on SSCHA searches and molecular crystal free energies.
* Tools included Bash, GCC 11.4, Python 3, NumPy 2.2.6, GitHub repository inspection, web literature lookup and an SVG renderer for visual checks. Simulations were single-threaded and time-shared one CPU core.

## What remains open

The search screens by mean potential energy plus pressure times mean volume. It does not establish blind selection of the known rotating phase against distinct, relaxed localized competitors. A decisive ranking needs evidence of persistent basin identity and control of sampling, cell choice, path discretization, quadrature, interaction cutoff and finite-size errors. The empirical rigid interaction also limits comparisons with experiment.
