# PC-011665 revision report

## Main result

The exact half-overlap test restores 13 bins at [0.14, 0.16] in the single-observable [6 GeV/Q, 0.15] thrust fit. Of 50 inputs, 48 pass the energy cut, and 45 contribute 228 bins at 33 energies from 44 to 207 GeV. The previous comparison kept 215 bins from 43 spectra at 52–207 GeV. JADE at 44 and DELPHI at 45 GeV each regain a bin.

The massless five-flavour N³LL′+NNLO R-gap implementation with Pythia 8.319 ratio migration and diagonal errors gives α_s(m_Z) = 0.112889 (p) and 0.114225 (E). Their difference falls from +0.001502 to **+0.001336** when the overlap test is corrected. The fitted moments are 0.312 and 0.361 GeV. Direct evaluation at every contributing energy, retaining the thrust spline and MC map, gives +0.001686 before and +0.001491 after the correction. Thus the decrease also occurs without energy interpolation.

The other changed fits give +0.001714, +0.001416 and +0.000819 for the 6/Q windows ending at 0.12, 0.18 and 0.30, respectively. The fixed [0.05, 0.15] window gains 27 bins and gives +0.001575 in 249 bins. The upper limits 0.22, 0.25 and 0.33 have unchanged selections. The scan is nonmonotonic. The result is partial and conditional on the generator and fit prescription.

A fitted mean shift from the same generator reduces the E−p difference to +0.0000653 on the default grid and +0.0000920 with direct evaluation. The model checks, including the constant and zero controls, are in §5 and §6 of `solution.md`. The old 35-energy comparison is superseded by explicit fits at each contributing energy.

## Reproduction

Run from the folder containing `solution.md` and `reproduce.sh`.

```bash
python3 selection_audit.py --counts
bash reproduce.sh --check
bash reproduce.sh --primary
bash reproduce.sh
```

The first command computes counts directly from decimal input tokens. The second compares all eight multi-energy masks against the actual fits in p, E and D and checks the stored results. The third refits the primary sample without saved fit results. The last regenerates the audit, fits, former-mask comparisons, numerical checks and Markdown tables. The wrapper restricts numerical libraries to one thread. The code was run with Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, mpmath 1.3.0 and Numba 0.61.2. It uses Python fractions and a separate decimal calculation for selection, SciPy least squares for fitting and optional serial Numba acceleration for the theory.

The supplied `data/thrust_hepdata.json`, `data/weinzierl_thrust.json` and `data/pythia_migrations.json` are unchanged. The refits use the archived Pythia histograms. Fresh event generation is an optional separate operation described in `README.md`. The experiment's `python3 check.py submission` checks format only.

## Verification

A clean run starting with only the three input JSON files in the data directory regenerated the selection audit, the three fit result files and the numerical tables. The fit records and the audit agreed with the first calculation after parsing the JSON. The tables agreed byte for byte. The standalone primary command also reproduced the archived p, E and D results without any saved fit outputs. The independent checks passed for 352 fit records. They check convergence flags, counts, degrees of freedom, shifts, direct energy grids and consistency with the reported values. The format checker returned `valid: true` and `format ok`.

## Sources consulted

The problem, prior issue, two review requests, posted solution, source code and input files establish the task and comparison baseline. The references consulted for conventions and context were

- [Salam and Wicke](https://arxiv.org/abs/hep-ph/0102343) on mass schemes and [Mateu, Stewart and Thaler](https://arxiv.org/abs/1209.3781) on the leading mass-dependent moment.
- [Abbate et al.](https://arxiv.org/abs/1006.3080) and [Benitez et al.](https://arxiv.org/abs/2412.15164) on resummed thrust, profiles and dijet cuts. The fixed-order coefficient input comes from [Weinzierl](https://arxiv.org/abs/0904.1077).
- [Nason and Zanderighi](https://arxiv.org/abs/2501.18173) and [Caola et al.](https://arxiv.org/abs/2301.03607) for the three-jet comparisons and [Aglietti and Ferrera](https://arxiv.org/abs/2502.01570) for the alternative shape-function context.

## What remains open

Only the p spectra are experimental inputs. The E and D fits reuse these measurements and use one generator for migration. Fitting a nonconstant mean shift from the same events is an internal diagnostic. Independent unfolding with joint uncertainties, other hadronization models, a broader theory uncertainty analysis and an explanation of the physical origin of any residual remain open. The fit differences alone do not establish statistical significance or a breakdown of leading-power universality.
