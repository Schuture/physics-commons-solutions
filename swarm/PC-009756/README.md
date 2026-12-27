# PC-009756: Failure Strain Under 2D Quasistatic Shear — Loss of Skill in Tested Feature-Based Forecasts and a No-Fit Distribution Estimate in a Lattice Model

This package contains code, simulation summaries, analysis outputs, figures, and the full write-up (`solution.md`) for PC-009756, scoped strictly to unnotched 2D athermal quasistatic (AQS) simple shear in two simulated models:

1. **2D lattice elastoplastic model (EPM)** matching Pollard & Fielding (*Phys. Rev. Research* **4**, 043037, 2022; `epm2d.c`, `epm2d_replay.c`, `epm2d_r_probe.c`).
2. **2D swap-quenched polydisperse soft-disk glass** matching Ozawa, Berthier, Biroli & Tarjus (*Phys. Rev. Research* **4**, 023227, 2022; `glass2d.c`).

## Summary of Scoped Findings

- **Tested summary-feature forecasts vs. full-field information in the 2D Gaussian EPM (`N=128`, `n=300`):** Held-out 5-fold CV $R^2$ of the weakest-site gap `x1_weakest` drops from `0.9891` at `l0=0.025` to `0.2474` at `l0=0.040`, `0.0917` at `l0=0.050`, and `0.0048` at `l0=0.060`. Across all 10 tested unloaded and early-loading summary-feature regression models (`x1_weakest`, `min_w2`, `min_w4`, `min_w8`, `min_line`, `all_unloaded_ridge`, `all_unloaded_hgbr`, `early_g1+0.01`, `early_g1+0.02`, `early_g1+0.05`) for `l0=0.075–0.150`, 5-fold CV $R^2 \le 0.0952$—peaking at `0.0952 [-0.0654, +0.2500]` for `early_g1+0.05` (`l0=0.075`, `n=108`) and `0.0608 [-0.0002, +0.1227]` for `min_line` (`l0=0.125`, `n=300`; identically equal to the global zero-mode mean `gap_mean` under `init_bal=1`), with all remaining models $\le 0.0471$ and all 50 (model, `l0`) 95% bootstrap CIs including zero. This loss of skill is limited to those 10 tested summary-feature regression models: re-running the exact same initial fields with independent post-yield random draws (`epm2d_replay.c`, `results/epm_replay_forecast.csv`) as a parameter-free forecast gives $R^2_{\rm rerun} = 0.9382$ at `l0=0.060`, `0.8931` at `l0=0.075`, `0.7933` at `l0=0.090`, and `0.7151` at `l0=0.100` (Pearson $r = 0.969\text{–}0.853$), eroding strongly only at `l0=0.125–0.150` (and scaling monotonically with post-yield noise amplitude $l_w$ in `results/epm_replay_lw_sweep.csv`), while strictly unloaded static Eshelby-nucleus precursors (`epm2d_unloaded_nuclei.c`, zero pre-failure rearrangements) already recover 5-fold CV $R^2 = 0.3510$ at `l0=0.060` (`g2d_span`) and `0.3516` at `l0=0.075` (`g1d_k4`) before dropping at `l0 >= 0.090`.
- **Zero-free-parameter failure-strain distribution in the 2D Gaussian EPM:** Extending Pollard & Fielding Eqs. (28)–(33) with exact force-balance initial stress autocorrelation and two-axis Eshelby union (`pf_corr_theory.py`) gives mean KS distance `0.1071` (`PF_corr_2ax`) / `0.1155` (`PF_corr_2ax_S`) across 16 cutoff-converged ensembles (`l0 <= 0.075`, `N=64–512`), vs. `0.6005` for weakest-link, `0.2975` for corrected `PF_eq33_M2`, `0.3496` for literal `PF_eq29_lit`, and `0.0428` for a 3-parameter in-sample Weibull fit.
- **2D swap-quenched soft-disk glass (`N=1024`, `n=25–30` across four `Tini`):** No tested unloaded or early-loading feature set reliably beats the null for `gam_f` on 5-fold CV ($R^2 \le 0.0690$).

## Reproduction

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 bash reproduce.sh
```

See `solution.md` for full derivations, tables, limitations, and compilation instructions.
