# PC-007932 revision report

## Main result

The archived spectra give a finite-size comparison of fitted DOS exponents under two mechanical conditions. The three IPL-12 ensembles use the same nominal thermal preparation protocol. KA-LJ has different dynamics, size, temperature and density.

At N=1500 for IPL-12 and N=1000 for KA-LJ, on [0.01, 0.50]ω₀ all 12 fixed-box and shear-minimized pointwise 95% parent-bootstrap intervals for model differences include zero. The m=2 minus m=∞ shear-minimized interval spans −0.14 to +1.54. These data leave differences of order one possible. On [0.05, 0.70]ω₀ four pairs show differences in both classes. Polynomial and m=2 each exceed m=∞ and KA-LJ in effective slope. Polynomial versus m=2 in SM alone gives a borderline result. KS p-values are nominal and unadjusted. The interpretation in terms of phonon hybridization remains untested.

The missing m=2 versus KA-LJ comparison is now computed in every stored comparison window and class. Its primary-window differences are +0.158 in FB and +0.339 in SM. The wider differences are +0.698 in FB and +0.897 in SM. The revised analysis preserves the previously reported 136 comparisons and adds the 24 missing rows for this pair (six stability selections and four windows). The fixed-box three-model IPL-12 comparison is credited to prior work. The extension relative to Fig. 8 covers the additional stability selections and KA-LJ.

## Reproduction

The following commands use the six archived NumPy files and one numerical thread. Run them in the folder containing the revised solution.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 analyze_factorial.py
python3 verify_windows.py --write
python3 make_tables.py
python3 verify_windows.py
python3 make_tables.py --check
```

The last two commands can also be run directly on the distributed results. The first analysis uses the original conditional power-law likelihood and bootstrap seeds. The separate verifier reads all six archives, checks mode and configuration identifiers, frequency normalization, stability selections and all 160 comparison rows. It inverts the likelihood score by bisection and computes the KS statistic from the pooled empirical support. It checks the nominal p-values with SciPy. It also checks the paired force-tolerance and AQS records. Extending the main bootstrap from 500 to 50,000 draws leaves the same 12 primary intervals including zero, and the same four FB and five SM wider intervals excluding zero. When the overlapping simulation seed IDs are resampled jointly, the wider SM interval for polynomial minus m=2 crosses zero [−0.909, +0.013]. The remaining 23 intervals retain their classifications. All 50,000-draw results, participation checks and force-residual diagnostics are in `data/window_checks.json`.

The optional finite-difference test compares the relaxed work rate on the same volume-preserving path as the Schur stiffness. This avoids comparing curvatures on different strain paths at residual stress. Maximum absolute shear errors over the five small test systems fall from 0.00173 at step 0.0001 to 1.85×10⁻⁷ at step 0.000001. See `data/validation.txt`.

```bash
g++ -O3 -march=native -std=c++17 -fopenmp -shared -fPIC qlm_engine.cpp -o libqlm.so
python3 test_validate.py
```

For the optional replay below, the first FB/SM pair of each of the six archives matched at stored precision in energy per particle, elastic moduli, pressure, frequency scale, frequencies and participation ratios. See `data/replay_check.json`. The three N=1500 replays use the historical swap-energy order in a temporary build. This checks provenance for 12 states. The analysis itself reads the archived ensembles. Individual trajectories can be sensitive to compiler and hardware choices.

```bash
python3 replay_archive.py --models poly m2 minf kalj poly3000 minf3000
```

A clean run from the archives reproduced the summary, all five figures, seven generated solution tables, 24 structured contrasts and 160 CSV rows. The format check from the parent directory is `python3 check.py submission`. It reports `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. Its scope is file format only.

## Sources and tools

* The supplied problem, issue, review, original solution, simulation and analysis code, raw spectra, and numerical check records.
* [Mocanu et al., arXiv:2609.12665v2, Fig. 8 caption, p. 7](https://arxiv.org/pdf/2609.12665v2#page=7) and [model and sampling sections](https://arxiv.org/html/2609.12665v2). The similar frequency dependence of the three filtered IPL-12 spectra at fixed box was already reported there.
* [Chakraborty et al., arXiv:2412.06475v1](https://arxiv.org/html/2412.06475v1), [JCP article](https://doi.org/10.1063/5.0279200), for branch definitions, shear relaxation and the pressure difference in the KA-LJ comparison.
* Background and scope in [Lerner and Bouchbinder on HET](https://arxiv.org/abs/2405.07851v2), [their 2D study](https://arxiv.org/abs/2208.05725v2), [Schirmacher et al.](https://arxiv.org/abs/2310.02983v1), [the GHET follow-up](https://arxiv.org/abs/2509.04988v3) and [Pettinari, Lerner and Düring](https://arxiv.org/abs/2611.27564v1).
* Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, Matplotlib 3.10.8, GNU C++ 11.4.0, shell, local image inspection and online access to the cited literature.

## Limits and open question

The participation threshold removes ultralocal modes without projecting out acoustic admixture. Cutoff changes, few independent parents, limited low-frequency counts, the archived neighbor-swap issue and the different KA-LJ preparation limit inference. The separate N=3000 check changes both size and preparation, with only three parents per model. In the primary window it gives opposing FB and SM differences from just 5–17 modes per fit. See §3.6 for the conditional intervals and their limitations. Whether comparable preparations at fixed stability show an interaction-dependent asymptotic exponent or only changes in the prevalence and range of quartic excitations remains open.
