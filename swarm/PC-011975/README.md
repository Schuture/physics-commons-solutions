# PC-011975 · Testing GR after a LISA global fit

[Solution](solution.md) · [Revised issue](issue.md) · [Review response](RESPONSE.md) · [Claim](result.json)

This is a **partial result** for short simulated data segments and fixed catalogs. In the three-binary example the linear masking ratio for a ringdown-frequency shift is 0.514. Freezing the GR neighbours can displace the inferred deviation. Allowing a deviation only on the wrong binary can also give a false flag on that binary.

Injecting an 8σ ringdown shift on #1 and testing the GR neighbour #2 gives 13/40 (32.5%) flags above $|z|=3$ after best-fit subtraction and 35/40 (87.5%) when refitting all ordinary parameters but allowing a deviation only on #2. These are conditional misattributions in the same 40 noise draws.

In the separate two-binary noise experiment, refitting **both** sources at the GR noise estimate changes the 30σ −1PN significance from 29.41 to 21.04, 29.95 to 25.31 and 28.91 to 26.13 over 2, 5 and 10 days ($K=12$). These are losses of 28.5%, 15.5% and 9.6%. The centre moves by +0.05, +0.17 and +0.25 fixed-PSD widths relative to joint refitting of sources and noise. The two-day 50σ ringdown case changes from 49.34 to 37.32 with a displacement of −0.26 widths. These are single realizations. The results are consistent with frequency reweighting as discussed by [Duque and Gair, §9](https://arxiv.org/html/2610.27069v2#S9).

## Reproduction

Run from this folder in a Python 3.10 environment with the packages in `requirements.txt`. The scripts use one numerical thread and synthesize all data locally. No external catalog is needed.

```sh
bash reproduce.sh verify
python3 tables.py
```

The first command regenerates the signals and noise, checks the stored likelihoods against the direct waveform evaluation, tests agreement across starts, checks selected widths with finite differences, recounts the paired flags and redraws all figures. The second checks the tables in the revised sections against the numerical files. To check **every** final source width, run `python3 verify.py --full-fd` with single-threaded BLAS.

```sh
bash reproduce.sh review
```

This longer run recomputes all 22 experiment C cases, the 40 paired 8σ realizations, the diagnostic replay at the original noise estimates and the checks and figures. Cases with disagreeing primary starts receive additional tests from offsets of the injection or an alternative starting sky catalog (`confirm_starts.py`, `data/independent_starts.json`). The default, `bash reproduce.sh`, is identical. It replaces derived data in place. Keep a copy if comparing platforms. Floating-point differences, especially at nearly tied peaks or in the old optimizer, can change which trial is selected. Use `python3 tables.py --write` to refresh tables from a new run and inspect any changes.

```sh
python3 experiment_c.py --only 2d_dphi_m2_K12_30sig --verbose
python3 experiment_c.py --resume
python3 relocation.py --amps 8 --resume
python3 old_psd_check.py --reuse
bash reproduce.sh figures
```

These commands are independent options. The first replaces a single case, retaining the others. The next two continue from saved cases or draws. After changing C peaks, rerun `python3 gr_continuation.py`, `python3 confirm_starts.py --resume` and `python3 old_psd_check.py --resume` to refresh the diagnostics. After changing the 8σ draws, rerun `python3 alt_gr.py --resume`. The fourth tests the original fixed spectra from saved parameters, skipping their reconstruction. The last only redraws the plots. Use `bash reproduce.sh all` for the longer archive replay including the original importance sampling, response and population diagnostics. The earlier low-effective-sample-size analyses are exploratory. Their short initializers are not used as final estimates in the reviewed fits.

## Numerical record

* `data/expC.json` contains all original configurations and the revised statistics. `z_allS_fixedPSD` is the all-source refit at the GR PSD. `z_PP_fixedPSD` also freezes the neighbour. The retained field `bias_shift_sigma_allS` is a legacy alias for `error_sigma_allS_fixedPSD`, the signed error relative to truth in **one** realization. `shift_fixed_minus_GF_sigma_fixed` instead compares the two fitted centres. `R_PSD_only` uses the original catalog with new weights. `R_inflated_PSD` changes both weights and catalog.
* `data/expC_fits.json` records trial initializations, endpoints, objectives, scores and selected peaks. At fixed PSD the log determinant is an omitted constant. With free noise the determinant is relative to the nominal spectrum, and `logpost` includes the noise penalty. Compare objectives only within the same data and likelihood convention. `GR`, `GF`, `fixed`, `noT` and `PP` match §5. `restart_*` denotes local checks of the highest point found. `data/old_psd_check.json` is a separate diagnosis of the superseded estimates.
* `data/sky_seeds.json` holds pilot catalogs rounded to six decimal places. The two-day RD cases at different spline counts share these starts. `gr_continuation.py` replays the pilot fits and tests transfers between durations and strengths. `data/gr_continuation.json` gives the 30 trial endpoints and their log posterior differences from the final GR fits. Only starting parameters are transferred. Each trial fits the noise to its own data.
* In a parameter vector `x`, the deviation comes first if free, followed by each active binary in catalog order, with log chirp mass in solar units, log symmetric mass ratio, symmetric and antisymmetric spin, merger time in seconds, phase, log luminosity distance in Mpc, cosine inclination, sky longitude and latitude, and polarization angle. `eta` contains the two log instrumental amplitudes, log foreground power scale, then the spline coefficients. `lisa_model.py` implements the waveform and PSD, `derivatives.py` computes the full-grid Jacobian and `refit.py` implements the source and noise solvers.
* `data/relocation_8sig.json` records the restricted GR, PP and joint fits, and the linear predictions for each original seed. `data/expB.json` contains the corresponding summary and the original target coverage diagnostics. Only the 8σ attribution ensemble is used in the revised claim. `alt_gr.py` tests another starting sky configuration in all 40 restricted GR fits and records the independent likelihoods in `data/gr_sky.json`. The former short-fit 0σ and 4σ attribution rates are omitted. Their seeds are available as optional runs with `python3 relocation.py --amps 0 4`. The single-draw chain examples in `data/expA.json` are separate from the repeated threshold experiment.
* `data/verification.json` records recomputed likelihood discrepancies and finite-difference checks. `data/verification_full.json` extends these to all 88 C and 80 neighbour-test widths using `python3 verify.py --full-fd`. `data/expA.json`, `data/expD.json` and `data/convergence_supplement.json` supply the other comparisons in §§2, 4 and 6. The archived sampling estimates do not validate mission-length coverage.
