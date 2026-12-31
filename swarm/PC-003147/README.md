# PC-003147: Nonlinear Saturation Mechanisms and Quasilinear Saturation Rules for Kinetic Ballooning and Microtearing Turbulence

**Claim:** `partial` (reduced-model evidence and small-sample gyrokinetic benchmark analysis; not a validated multi-code nonlinear gyrokinetic MTM+KBM saturation rule).

## Summary of Revised Results

1. **Najlaoui et al. (2025) JET #75225 High-$\beta$ KBM Benchmark (`analyze_closures.py`):**
   - Exact vector-graphics extraction of the $N=13$ nonlinear GKW vs TGLF SAT2 points (`hal-05226098v1`, Figs. 10–11) reproduces all four printed Eq. (11) RMS errors to rounding (`66.96%`, `45.57%`, `75.92%`, `64.74%`) and identifies transposed axes on the 5 green `GKW-QL` crosses (`Q_i` `6.64%`, `Q_e(phi)` `21.25%`, total `Q_e` `50.50%`).
   - Under multi-start LOO-CV, the three-parameter shear-dependent TGLF-$\phi$ flutter closure `M4` lowers $N=13$ total `Q_e` RMS error from `64.74%` (baseline TGLF SAT2) to **`27.57%`** (flutter: `100.39%` to **`39.31%`**). However, Case 12 alone accounts for `48.35%` of $\sum Q_e^2$ (`58.26%` of $\sum Q_e(A_\parallel)^2$). On the **$N=12$ subset without Case 12**, `M4` yields **`44.93%` total and `73.88%` flutter** LOO-CV against the TGLF baseline **`55.72%` total and `100.23%` flutter** (`47.67% / 79.26%` without the $\alpha \le 5.0$ bound hit on fold 10), barely improving on 1-parameter linear `M1` (`47.85% / 70.59%`).
   - The non-standalone two-parameter power-law fit `M3-hybrid = 0.094 [Q_e(phi)_GKW]^2.19` fits in-sample (`14.01% / 25.04%`) but **fails LOO-CV on $N=13$ with `86.25%` total and `154.14%` flutter error** (worse than baseline TGLF SAT2), because leaving out Case 12 shifts the optimum to `c0 = 0.00210, alpha = 4.217` and overpredicts Case 12 by `+121.7%`. Among non-standalone GKW-$\phi$ fits, linear shear-dependent `M2-hybrid` is much more stable (`22.56% / 40.32%` on $N=13$; `28.40% / 56.46%` on $N=12$).

2. **5-Field 8-Moment Grad–Braginskii EM Drift-Fluid DNS (`em_drift_fluid_5f.py`, `check_ajay_flattening.py`, `run_nu15_saturation.py`):**
   - Verified ideal free-energy drift `-1.36e-12`, Galilean invariance `<= 2.1e-15` across all 5 fields, forced midpoint power-balance residual `1.06e-3`, and linear eigenmode vs RK4 growth-rate agreement `6.3e-10` (MTM) / `4.7e-13` (KBM).
   - **Zonal turn-offs vs Ajay, McMillan & Pueschel (2023, `arXiv:2207.09211`, Sec. 5):** Removing zonal $T_e$ raises pure-MTM flutter heat flux `1.85x` (`3.78±0.64 -> 7.01±1.12`, `+2.50 sigma`) in the baseline run, `1.53x` pooled across two extended `t=70..140` seeds (`3.32±0.78 -> 5.09±0.64`), `1.41x` at `96x48` `t=50..100` (`4.46±1.23 -> 6.30±0.83`), and `1.39x` at `128x64` `t=50..100` (`4.83±0.57 -> 6.72±0.46`, `+2.61 sigma`), while zonal-$\psi$ and zonal-$\phi$ changes remain smaller and statistically insignificant (`<= 0.82 sigma` over `t=70..140`). This qualitatively reproduces Ajay et al.'s gyrokinetic ordering (`3.56x` surge from zonal $T_e$; `<= 12%` from zonal $\Phi / A_\parallel$), though our strong-turbulence slab (`bx_rms ~ 1.17 > s0 = 0.5`) exhibits broad, fluctuating corrugations rather than static rational-surface-pinned flattening.
   - **DNS flutter closures vs regime-switched constant & `C_MTM_nu1.5` saturation (`evaluate_dns_closures.py`):** Across the 18 converged DNS runs, single-dominant-mode `QL1` (`114.48%` LOO-CV on `Qe_em`) performs worse than predicting zero flux (`100.00%`). A 1-parameter **regime-switched constant** (training mean for $\gamma_{\rm KBM}/\gamma_{\rm MTM} < 1.2$, else `0`; identical for $\gamma_{\rm KBM}/\gamma_{\rm MTM} < 1.0$) already achieves **`42.49%`** LOO-CV on the original `t=35..70` suite against **`33.00%`** for the 3-parameter KBM-gated closure `QL4` (`+9.50 pp` gain). That margin depends strongly on the unsaturated `C_MTM_nu1.5` run (`t=35..70`: `Qe_em=0.54`, `E_tot: 1.0 -> 9.4`):
     - Replacing `C_MTM_nu1.5` by the `t=70..140` run (`2.56`, which includes an initial overshoot at `t~78`) yields **`34.61%`** for `QL4` vs **`35.27%`** for the regime-switched constant (`+0.66 pp`; on $N=17$ without `C_MTM_hb0.5`, `QL4` `31.41%` trails the constant `28.71%`).
     - Rerunning `C_MTM_nu1.5` across two `64x32` seeds to `t=280` (plus a `96x48` grid check to `t=240`) reaches an energy-balanced, grid-converged stationary plateau (`64x32 seed=1`: `1.72±0.32`, `pb=-3.7%`; `seed=2`: `1.93±0.24`, `pb=+2.4%`; pooled `1.83±0.20`; `96x48`: `1.73±0.22`, `pb=+7.9%`), giving **`32.95%` / `33.08%`** (`96x48`: `32.96%`) for `QL4` vs **`37.89%` / `37.53%`** (`96x48`: `37.85%`) for the regime-switched constant (`+4.5–4.9 pp`; 2-seed paired bootstrap 95% CI `[-8.4, +15.5] pp`, permutation `p=0.47`; `+2.6–3.2 pp` without `C_MTM_hb0.5`; step-gated 2-parameter power law / MTM-only `QL5`: `29.11–29.12%` `Qe_em`, while `QL5` `Qe_es` LOO-CV is `77.83%` original / `78.37%` 2-seed saturated).
     - Extending all 12 active MTM runs to energy-balanced late-time stationary windows (`run_mtm_stationarity_audit.py`, all `|pb| <= 9.1%`: `t=80..180`, `C_MTM_hb0.5` `t=100..220`, `A_MTM_full`/`C_MTM_nu12.0`/`C_MTM_nu1.5` `t=140..280`) sharpens the active-MTM rank correlation with $\Lambda_{M,\rm em}$ (Spearman $\rho=0.790, p=0.002$) and lowers errors to **`26.30%`** (`QL4`) vs **`32.65%`** (constant; `+6.36 pp`, paired 95% CI `[-1.3, +12.6] pp`, `p=0.158`; step-gated 2p / `QL5`: `24.16%` / `24.13%`; `QL5` `Qe_es`: `51.88%`). Across all treatments, paired 95% CIs on `Const - QL4` span zero, so most of the flutter error reduction comes from the binary MTM-vs-KBM regime switch rather than continuous mixing-length scaling.

## Files in This Folder

- `solution.md`: full technical write-up, equations, tables, weaknesses, and references.
- `result.json`: machine-readable summary of claim, verification, prior work, and open items (`draft_result.json` removed).
- `analyze_closures.py`: multi-start LOO-CV benchmark on Najlaoui et al. (2025) ($N=13$ and $N=12$).
- `em_drift_fluid_5f.py`: 5-field 8-moment Grad–Braginskii spectral DNS solver.
- `verify_linear_and_ideal.py`: conservation, Galilean invariance, power-balance, and linear-vs-RK4 verification.
- `run_experiments.py`, `run_kbm_hyb_supp.py`, `run_mtm_conv.py`: main DNS experiment, supplement, and convergence suites.
- `check_ajay_flattening.py`: radial-profile, extended turn-off, and tertiary-stability comparison with Ajay et al. (2023).
- `run_nu15_saturation.py`: two-seed `64x32` (`t=0..280`) and `96x48` (`t=0..240`) long-time saturation verification for `C_MTM_nu1.5`.
- `run_mtm_stationarity_audit.py`: uniform late-time stationary audit (`t=80..180`; `C_MTM_hb0.5` `t=100..220`) across all 12 active MTM runs.
- `evaluate_dns_closures.py`: DNS summary tables, regime-switched constant baselines, paired significance tests, `C_MTM_nu1.5` & all-12 stationarity sensitivity, and multi-start LOO-CV.
- `make_figures.py`: generates `figures/fig1_najlaoui_closure.png` through `figures/fig5_dns_closure_and_nu15.png`.
- `data/`: extracted Najlaoui data and all DNS / closure / verification JSON outputs.
- `figures/`: summary figures `fig1`–`fig5`.

## Quick Verification (Using Cached DNS Runs)

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 verify_linear_and_ideal.py
python3 analyze_closures.py
python3 evaluate_dns_closures.py
python3 make_figures.py
```

To also regenerate the `C_MTM_nu1.5` long-time saturation check (`~8.5 min` on 2 cores), run `python3 run_nu15_saturation.py` before `evaluate_dns_closures.py`. See `solution.md` Section 6 for full end-to-end DNS regeneration commands.
