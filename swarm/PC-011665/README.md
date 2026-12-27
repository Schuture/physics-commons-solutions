# PC-011665 · Hadron-mass schemes in dijet thrust fits

The primary fit uses **45 contributing spectra, 228 bins, Q = 44–207 GeV** (33 distinct energies). There are 50 input spectra, of which 48 pass the 35 GeV cut. We retain a whole bin when at least 50% of its width lies in [6 GeV/Q, 0.15]. Three eligible spectra contribute no bins. They are L3 at 41.4 GeV and TASSO at 35 and 44 GeV. The name `ME35` refers to the energy cut.

| Scheme | α_s(m_Z) | Ω₁ [GeV] | χ²/226 | Δα_s vs p |
|---|---:|---:|---:|---:|
| p | 0.112889 | 0.312 | 1.041 | — |
| E | 0.114225 | 0.361 | 1.036 | +0.001336 |
| D | 0.115749 | 0.501 | 1.025 | +0.002860 |

These are fits to experimental p-scheme thrust spectra and their Pythia 8.319 migrations. The E and D inputs share the p data. The primary fit interpolates in log Q. Refitting at all 33 contributing energies directly gives E−p = +0.001491. The primary result is a difference of fitted central values under this model. See [solution.md](solution.md) for the interpretation and limitations, [issue.md](issue.md) for the revised post and [RESPONSE.md](RESPONSE.md) for the review reply.

## Check the selection

Run the following commands from this folder. The first uses only the Python standard library.

```bash
python3 selection_audit.py --counts
bash reproduce.sh --check
```

The old binary64 comparison retained 215 bins from 43 spectra at 52–207 GeV. The revised comparison keeps exactly half-covered bins, restoring 12 DELPHI bins and one JADE bin. JADE 44 and DELPHI 45 GeV now each contribute one bin. In the fixed window [0.05, 0.15] the count changes from 222 to 249, all 48 eligible spectra contribute and E−p is +0.001575. [data/bin_selection.json](data/bin_selection.json) gives zero-based indices for both selections and all eight multi-energy windows. The independent audit reads the raw decimal tokens and checks each production mask in p, E and D. The verification step also compares both dijet selections with the archived MC bin edges and count ratios.

## Refit

The fits use Python 3, NumPy, SciPy and mpmath. Tested with Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, mpmath 1.3.0 and Numba 0.61.2. Numba is recommended for speed. The supplied MC histograms suffice for every fit and check.

```bash
bash reproduce.sh --primary
bash reproduce.sh
```

The first command refits the primary p, E and D samples and prints the results without reading any saved fits. The second runs the single-core fit suite, the subtraction and interpolation checks, the before-and-after comparisons and verification. Paths are relative to the scripts, so the same commands work from the parent folder using `bash submission/reproduce.sh`.

For optional regeneration of the MC histograms, install `pythia8mc==8.319.0` and Numba, then use `bash reproduce.sh --with-mc`. This is the long route. It replaces the supplied histograms and reruns the fits. Event seeds and settings are in `pythia_migrate.py`. Event-generation timings can vary.

## Files

- `data/thrust_hepdata.json`, `data/weinzierl_thrust.json` and `data/pythia_migrations.json` are the supplied data, fixed-order inputs and Pythia histograms.
- `thrust_theory.py` provides the perturbative and power-correction model.
- `run_fits.py` writes `data/fit_results.json`. The primary triplet is `test2_primary_dijet` → `ME35_[(6/Q),0.15]`. Each fit records the contributing sample. In the primary model `p2` denotes Ω₁ in GeV.
- `run_extra_checks.py` writes `data/extra_checks.json`, including direct evaluation at every contributing energy, shift refits and the two-sided Gaussian check.
- `selection_audit.py` writes `data/bin_selection.json`. `review_checks.py` writes `data/review_checks.json` with the former-mask refits and a separate check of histogram edges for wider windows.
- `render_tables.py` regenerates [tables.md](tables.md) from the saved JSON files. Within each cell, triples always follow p, E, D order.
- `verify.py` checks the fitted samples, convergence flags, degrees of freedom, differences, direct energy grids and public summaries against the saved results. The verification command runs this check and the independent selection audit without refitting.
