# PC-013058: Host-Population and Dust Bias When Transferring the Type Ia Supernova Calibration

Offline-reproducible Pantheon+SH0ES reanalysis decomposing host-mass, dust, and selection effects between Cepheid-calibrated SNe Ia (`42` unique SNe in `37` hosts, `77` light-curve rows) and the SH0ES Hubble-flow sample (`238` unique SNe, `277` rows) using the **Hoyt et al. (2026, Union3.1, arXiv:2601.19424 App. F)** low-redshift host-mass correction (`+0.598926 dex` on non-calibrator `0.01 <= z_CMB < 0.15`) and a hierarchical intrinsic+dust model on selection-corrected magnitudes.

## Summary of Revised Results

- **Hoyt+26 low-`z` host-mass correction & calibrator scale audit:** Reproducing Hoyt et al. App. F (`114` rows flipped, `52/277` SH0ES HF, `max |Δ m_b_corr| = 3.55e-15 mag`) lowers Pantheon+SH0ES `S2` from `73.534 ± 1.048` to **`S2_Hoyt = 73.318 ± 1.045 km/s/Mpc`**. Forensic provenance (`HOSTGAL_LOGMASS.txt` lines 1–45) and cross-matches to **Leroy et al. (2019) z0MGS** (`N = 36` hosts), **Neill et al. (2009)** (`N = 17`), and **Uddin et al. (2020) CSP-I** (`N = 5`) show calibrator overrides sit systematically above the `-0.60 dex` low-`z` LePHARE scale (apart from four defective entries: `2021pit`, NGC 3147 `2008fv_comb` & `2021hpr`, and `2005df_ANU`), **but do not pin calibrators to zero offset on Prospector** — the indirect bridges span `-0.36` (Uddin+20 median, `-0.13` mean) to `+0.18 dex` (Neill+09 median; z0MGS `~-0.02` after `z0MGS − Prospector ≈ -0.19`).
- **Selection-vs-host-mass split (baseline-conditional):** Subtracting a volume-limited `BS21` baseline from `biasCor_m_b` isolates `δ_sel`, shifting raw fixed-Tripp `S0_fixedT` (`73.869`) by `-0.343 km/s/Mpc` (`+0.01009 mag` GLS) to **`S0_sel = 73.526 ± 1.048 km/s/Mpc`** (`73.526–73.573` across five baseline specifications including pure `z → 0` extrapolation). On real Pantheon+ data, the `-0.343 / -0.233 km/s/Mpc` division depends on the assumed volume-limited baseline (rebuilt closure cancels mass-independent baseline offsets identically and is not used as validation); independent synthetic ground-truth tests validate recovery to `<= 0.00029 mag` across six injected selection models and `+0.00048 / +0.00127 mag` in paired flux-limited Malmquist simulations while demonstrating exact 1-to-1 sensitivity to an unmodeled HF-vs-CAL baseline offset.
- **Dust vs. intrinsic decomposition (`M1a`, `N = 1309`, `4×36k` MCMC):** On selection- and Hoyt-mass-corrected data, the `-0.0543 mag` host-mass step splits into comparable **intrinsic** (`ΔM_B = -0.0271 ± 0.0161 mag` posterior, `P(<0) = 0.9523`; MLE `-0.0293`) and **dust-law** (`ΔR_B = +0.578 ± 0.284`, `P(>0) = 0.9785`; `R_B,LM = 3.42 ± 0.29`, `R_B,HM = 2.84 ± 0.14`) components (`M1b` dust-only `ΔAIC = -0.44`; `M1c` intrinsic-only `ΔAIC = +8.17`).
- **Transfer offsets and `H0` across calibrator mass-scale uncertainty (`-0.18` to `+0.36 dex`):**
  - **Hoyt-aligned benchmark (`0.00 dex` cal shift):** `ΔM_unwt = +0.0032 ± 0.0015 mag` (`+0.0020` int, `+0.0012` dust), `ΔM_gls = +0.0069 ± 0.0014 mag` (`+0.0038` int, `+0.0031` dust), **`H0 = 73.293 ± 1.046 km/s/Mpc`** (`73.296–73.326` across selection baselines).
  - **Upward and downward calibrator shifts:** Adding `+0.36 dex` moves `S2_Hoyt` from `73.318` to **`73.535 ± 1.048 km/s/Mpc`** (`+0.217`, 8 rows crossing `10^10`) and moves `M1a` (`HOYT_CAL`) across **`73.223` (`-0.18 dex`) → `73.293` (`0`) → `73.438` (`+0.13`) → `73.557 km/s/Mpc` (`+0.36`, `ΔM_gls = -0.0009 mag`)**, while `CLEAN_CAL` spans `73.380 → 73.645` (`0 → +0.36 dex`), `z0MGS` spans `73.302 → 73.645` (`0 → +0.19 dex`), and a per-host external Prospector-bridged composite (`23` unambiguous HM, `5` LM, `9` discrepant hosts) gives `73.691` sharp (`73.415 / 73.368` at `τ_M = 0.25 / 0.50`; `Uniform[-0.18, +0.36]` prior marginalization gives `σ_cal = ±0.115 km/s/Mpc`). Calibrator mass-scale uncertainty (`~0.26–0.42 km/s/Mpc` sharp) is comparable to the host-mass+dust term itself, while all variants remain `>= 5σ` above Planck (`67.4 ± 0.5`).
- **Exact `H0`–`ΔM_resid` degeneracy:** An achromatic residual offset `ΔM_resid` is strictly degenerate with `-5 log10 H0` in Cepheid+SN Ia data alone (`max |Δ ln L_joint| = 9.95e-13`) and propagates as `H0(ΔM_resid) = H0(0) × 10^(-ΔM_resid/5)` (`+0.182 ± 0.035 mag` required for Planck). The earlier `M3` residual-offset check is retracted as an independent test; strictly `H0`-independent calibrator `(R_B, τ_E)` tests (`p = 0.681` all 42, `p = 0.089` `|c|<0.15`) and internal calibrator mass steps (`-0.032 ± 0.047 mag`) show no significant discrepancy.

## Repository Contents

- `solution.md`: Complete revised report with tables, methodological caveats, and references.
- `result.json`: Machine-readable summary of claims, open questions, and verification.
- `revise_analysis.py` → `results_revised.json`: Main selection- and Hoyt-mass-corrected pipeline, calibrator mass-scale audit & shift scan, hierarchical `M0/M1a–M1d` MLE + `4×36k/4×24k` MCMC, exact degeneracy proof, and `M2` check.
- `verify_revision_checks.py` → `results_verification.json`: Independent synthetic injected-selection, paired flux-limited Malmquist & end-to-end `M1a` refit validation, model-free local-linear `(c, M*)` `biasCor` check, 37-host audit & external Prospector-bridged composite, smooth-sigmoid transition checks (`τ_M = 0, 0.25, 0.50`), host-clustered bootstrap (`B = 200 → 5000`), and extended `M1b 4×48k` convergence check (`max R̂ = 1.043`).
- `check_continuous_mass_and_surveys.py` → `results_continuous_mass.json`: Threshold-free continuous linear host-mass hierarchical model (`k = 16`, `N = 1309`, `N_q = 64`) and per-survey (`IDSURVEY`) leave-one-survey-out selection audit.
- `make_figures.py` → `figures/fig1–fig4.png`: Summary figures.
- `analyze_dust_host_h0.py`, `followup_and_verify.py` (`results.json`, `results_followup.json`): Pre-revision baseline library and W&H22/25 diagnostic helpers imported by `revise_analysis.py`.
- `data/`: Offline data package (`Pantheon+SH0ES.dat`, `shoes_cov_subset.npz`, `r22_table6_hosts.json`, `hoyt_mass_offset.json`, `hoyt_lowz_corrections.dat`, `external_host_masses.json`).

## Exact Reproduce Command

Requires Python 3 with `numpy`, `scipy`, `pandas`, `matplotlib`, and `numba` (offline, `<1 GB RAM`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 -u revise_analysis.py --workers 2 && \
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 -u verify_revision_checks.py && \
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 -u check_continuous_mass_and_surveys.py && \
  python3 make_figures.py
```
