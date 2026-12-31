# PC-014743: Primordial Contribution to Stellar-Mass BBH Detections

Approximate hierarchical Bayesian mixture bounds on the detected primordial black-hole (PBH) catalog fraction $f_{\rm det}$ in GWTC-5.0 (`n = 257` BBHs; `GWTC6_ext` `n = 324`; `O1_O4a` `n = 153/156`), using deduplicated GWOSC summary JSON posteriors divided by the standard LVK parameter-estimation prior (`UniformSourceFrame` redshift, uniform detector-frame component masses, and exact Callister 2021 isotropic uniform-magnitude spins with $a_{\max}=0.99$), horizon-bounded 4D scrambled Sobol QMC selection integration (`N_sel = 16,384`), prior-consistent $\chi_{\rm eff}$ 4D QMC event reconstruction (`N_s = 512`), and collapsed joint PBH+ABH MCMC with Meng–Wong optimal bridge sampling.

## Claim Status
- **Verdict:** `partial` (summary-level GWOSC posteriors—full Zenodo PE/injection HDF5 files returned HTTP 403 and were respected without bypassing; analytic accretion-spin and $f_{\rm PBH}=1$ halo-enhancement surrogates; semi-analytic Finn–Chernoff selection function).

## Headline Results (`GWTC5`, `n = 257`, $\sigma_{\rm PBH} = 0.6$, $z_{\rm cut} = 15$ for `acc`, LVK `cosmo` PE prior)
- **Zero-spin core models (4/4 disfavor PBHs):**
  - `PL+2P` (`early_2body` / `halo_enhanced`): `ln B = -1.95 / -1.85`, `f_det,95 = 0.148 / 0.153`.
  - `pop1+2g` (`early_2body` / `halo_enhanced`): `ln B = -2.01 / -2.15`, `f_det,95 = 0.131 / 0.132`.
- **Accretion-spin core models ($z_{\rm cut}=15$, foreground-dependent / inconclusive):**
  - `PL+2P` (`early_2body` / `halo_enhanced`): `ln B = +0.99 / +0.83`, `f_det,95 = 0.141 / 0.177` (weak positive preference driven by missing high-spin hierarchical mergers in the single-spin foreground).
  - `pop1+2g` (`early_2body` / `halo_enhanced`): `ln B = -0.18 / -0.04`, `f_det,95 = 0.187 / 0.141` (inconclusive / compatible with zero once 2g high-spin remnants are included).
- **Multi-seed stability (independent `ev_seed`, `sel_seed`, `mcmc_seed`):**
  - `pop1+2g` (`early_2body`, 4 seeds `(42,2026), (5,5), (1,1), (7,7)`): `zero` spans `ln B = -2.24 to -2.01` (`f_det,95 = 0.121–0.139`); `acc` spans `ln B = -0.34 to -0.13` (`f_det,95 = 0.135–0.187`).
  - `PL+2P` (`early_2body`, seeds `(42,2026)` & `(5,5)`): `zero` gives `-1.95 / 0.148` and `-2.17 / 0.138`; `acc` remains mildly positive across seeds.
- **Extreme hyperparameter sweeps (foreground misfit diagnostics):**
  - Narrow width $\sigma = 0.3$: `ln B = +8.19` (`f_95 = 0.510`) on `PL+2P` and `+4.19` (`f_95 = 0.404`) on `pop1+2g` (bimodal on the two astrophysical mass peaks).
  - Strong accretion $z_{\rm cut} = 10$: `ln B = +13.89` (`f_95 = 0.161`) on single-spin `PL+2P`, collapsing by `-13.10` to `+0.79` (`f_95 = 0.163`) on hierarchical `pop1+2g`.
- **Implied $f_{\rm PBH,95}$ (`pop1+2g`, zero-spin, $\sigma = 0.6$, $m_c \in [3, 80]\,M_\odot$):** `3.4e-4` to `2.28e-3` (`early_2body`) and `2.7e-4` to `1.89e-3` (`halo_enhanced`).
- **Sensitivities (`pop1+2g`, zero-spin, `early_2body`):** PE priors `cosmo (-2.01 / 0.131)`, `dL2 (-2.29 / 0.147)`, `src_mass_cosmo (-2.25 / 0.105)`, `cosmo_flatchi (-0.70 / 0.174)`, `none (-0.97 / 0.146)`; shapes `split_normal / mc_corr / gaussian / student_t5` give `-2.01..-2.94` (`f_95 = 0.085–0.131`); `a_max = 1.00` (seed `5/5`) gives `zero -2.04 / 0.134`, `acc -0.22 / 0.148`; excl. `GW231123` `-2.25 / 0.127`; `GWTC6_ext` (`n=324`) `-1.65 / 0.135`; `O1_O4a` `+9.13 → -0.38`; QMC quadrature (`N_s = 256..2,048`) stable within `0.05` nats (`-2.90` to `-2.95`).
- **50-mock PE-prior calibration (`n = 257`, `m_c = 20 M_sun`, $\sigma = 0.6$):** `full_pe_corrected` achieves `bias = +0.016 to +0.022`, `cov_95 = 0.98–1.00`, `2%` null FP (`med_lnB = -2.90`, `med_f95 = 0.086`), vs `full_pe_uncorrected` (`bias = +0.069–+0.090`, `20%` FP); summary-projected `split_normal`/`mc_corr` maintain `100%` conservative coverage (`cov_95 = 1.00`) with `+0.119–+0.147` projection bias when ABH is not refit.
- Full tables are in `solution.md`, `inference_results.json`, and `mock_validation.json`.

## Reproducing All Results
All data are bundled in `catalog_dedup.json` (no network access required):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 hierarchical_inference.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 mock_validation.py
python3 make_figures.py
```

## Files
- `solution.md`: full methodology, tables, convergence diagnostics, and limitations.
- `result.json`: machine-readable structured summary.
- `build_catalog.py`, `catalog_dedup.json`: GWOSC deduplicated catalog builder and saved dataset.
- `selection_and_models.py`: Planck18 cosmology, exact Callister (2021) PE priors, Finn–Chernoff $p_{\rm det}$, `PL+2P`, `pop1+2g`, and PBH models.
- `hierarchical_inference.py`, `inference_results.json`: QMC + collapsed joint MCMC + Meng–Wong bridge sampling inference pipeline and outputs.
- `mock_validation.py`, `mock_validation.json`: 50-mock LVK PE-prior injection–recovery calibration.
- `make_figures.py`, `figs/fig1–fig3.png`: publication figures.
