# Verification Report — PC-003882 (Revised Submission)

## 1. Clean Single-Core Reproduction

Copied the complete submission directory to a clean temporary directory and executed:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u analyze_state_dep_feedback.py
```
- **Runtime:** `130.88 s` (primary run `132.1 s`, 1 CPU core).
- **Numerical diff vs `results_summary.json` (tolerance `1e-12`):** **0 numerical diffs** (only diff: `metadata.runtime_s`).

---

## 2. Independent Verification Checks

| Component | Check | Result |
|---|---|---|
| Analytical forcing bias | Exact formula $\lvert\alpha_0\rvert\ln(1+\beta_F)/\text{ECS}_{\text{local}}$ and centered finite-difference checks (differential and $0.5\times$ secant) across all 9 $\beta_F\in[0,0.25]$ | **PASS** (exact to 4 decimals; FD agreement $<10^{-5}$) |
| EA24 CESM2 continuum | TLS `Ldiff` reproduction vs `fig2.txt`; `fig3.txt` closure check (col 11 vs col 12); `f2x_pi = 4.1992`, `bg14_beta = 0.0376`, `rmse = 0.0453` | **PASS** (`fig2` median diff `2.01e-5`, max `9.19e-3`; col 11 closure `0.0131` vs col 12 `0.2871`) |
| Geoffroy (2013) 2-layer EBM | RK4 integration vs exact matrix exponential `scipy.linalg.expm` ($\varepsilon=1.00, 1.28, 1.50$) | **PASS** (max error `1.17e-9 K`; $\varepsilon=1.00$ gives exact $\gamma=0.0000$) |
| DeepMIP (Lunt et al. 2021) | Direct extraction of all 29 global-mean `tas`/`ts` runs from `lunt_et_al_deepmip_2020_supp.tar.gz` (`deepmip_lunt2021_gm_tas.json`); hand verification of all 13 transitions across 6 multi-$\text{CO}_2$ models and independent within-model demeaning OLS for pooled FE slopes | **PASS** (all prose sensitivities reproduced to `0.1 °C`, including GFDL 4 steps: `3.677, 4.199, 5.105, 4.677 K/dbl`; all 13 rows and pooled FE slopes exact to 4 decimals; cos vs spherical-band weighting agrees within `0.0122 °C`) |
| Cooper et al. (2024) Table S3 | Direct check of `sciadv.adk9461_sm.v2.pdf` Tables S1–S3, Text S4, Fig. S9 against 33 public AGCM NetCDF files (`cooper2024_table_s3.json`) | **PASS** (CAM4/5/6 LGMR exact means: $\Delta\lambda_{\text{PatternOnly}}=-0.5090\approx -0.51$, total $-0.4653\approx -0.47$, $\Delta\lambda_T=+0.0438\approx +0.04$; CAM4 alone has $\Delta\lambda_T=-0.028\approx -0.03$) |
| EIV marginal likelihood | 64-point Gauss–Hermite `log_lik_obs_gh` vs adaptive `scipy.integrate.quad` on `M5p` ($\mu_{\delta\alpha}=+0.51$, $\sigma_{\delta\alpha}=0.23$) at three $(\alpha_0,\gamma)$ test points | **PASS** (max diff $<10^{-12}$) |
| 2D & 3D quadrature + MCMC convergence | On `M5p` + $\mathcal{N}(0,0.2^2)$: grid `101..801`, GH `32/64/128`, exact scalar-vs-vector log-posterior check (`<1e-12`), and 4-chain RWM MCMC (`80,000` steps/chain); unclipped 3D piecewise grid check (`gc_pw ∈ [-0.80, +0.85]`) | **PASS** (GH `32/64/128` identical to 4 decimals; MCMC `accept=0.2169`, $\hat{R}=1.00015$, $\text{ESS}=31{,}901$, agrees with `grid_801` to $\le 0.0001$ on mean/sd/p05/p50/p95; unclipped 3D piecewise grid eliminates upper-tail clipping on $\gamma_{\text{cold}}$) |
| Helmert cumulative likelihood invariance | Orthonormal contrast rotation $Q$ and random level permutation on GFDL 5-level cumulative energy-balance likelihood | **PASS** (rotation diff `1.78e-15`, level permutation diff `3.55e-15`) |
| Posterior predictive checks | Standardized residuals ($z_{\text{hist}}, z_{\text{LGM}}$), DeepMIP within-model $\chi^2/6\text{ dof}$, and out-of-sample Cooper Table S3 $\Delta\lambda_T$ prediction | **PASS** (`M4`/`M5`/`M5p`/`M6`: $\lvert z\rvert\le 1.08$, DeepMIP $\chi^2/\text{dof}=0.93\text{–}1.15$; `M5p` predicts $\Delta\lambda_T=+0.0221\ [-0.1047,+0.1496]$ vs observed $+0.0438$) |
| Exact Bayes factors & 3D quadratic model | Direct marginal evidence ratios vs Savage–Dickey density ratios across 8 linear models ($\sigma_\gamma\in\{0.2,0.1,0.05\}$) and 4 smooth quadratic 3D models (`51×61×73` unclipped grid) | **PASS** (all direct vs Savage–Dickey ratios agree to $<10^{-3}$; `M4`/`M5`/`M5p` give $B_{01}=10.18\text{–}10.68$ at $\sigma_\gamma=0.2$ and $2.72\text{–}2.84$ at $\sigma_\gamma=0.05$; `M5pc` quadratic gives $\gamma_1(0)=+0.0107\ [-0.0587,+0.0810]$, $\gamma_2=+0.0007\ [-0.0023,+0.0038]$, $B_{\text{quad/lin}}=0.394$) |
| Hierarchical random-slope & Student-$t$ DeepMIP | Exact closed-form random-slope $v_m\sim\mathcal{N}(0,\tau_\gamma^2)$ vs `scipy.stats.multivariate_normal` ($\tau_\gamma=0$ vs FE); heavy-tailed Student-$t$ ($\nu=4,3$) vs `scipy.integrate.quad` ($\nu\to\infty$ vs FE) | **PASS** (RS vs `multivariate_normal` $\le 8.9\times 10^{-15}$, $\tau_\gamma=0$ vs FE $<10^{-12}$; Student-$t$ vs `quad` $\le 3.5\times 10^{-13}$, $\nu\to\infty$ core match $2.56\times 10^{-13}$; both keep zero inside the 90% CI across all 11 transitions incl. $\times 9$) |
| Information & ECS amplification decomposition | Leave-one-evidence-line-out precision/KL divergence vs closed-form Gaussian KL; 2D posterior ECS quantile propagation vs $-3.93/\alpha_{0,\text{p50}}$ | **PASS** (truncated-grid Gaussian KL `1.852` vs script `1.853 nats`; `M5p` $\text{ECS}_{\text{PI}}=2.79\ [2.11,4.05]\text{ K}$ matches $-3.93/(-1.4076)$ within $0.002\text{ K}$; forcing `+17.5%` vs feedback `+1.2% [-5.7%,+8.4%]` per $+3\text{ K}$) |
| Figures & text consistency | Visual inspection of `fig1_alpha_continuum_and_forcing.png`, `fig2_bayesian_posteriors_and_regimes.png`, and `fig3_robustness_beta_and_lomo.png`, plus automated float-level audit of all reported numbers in `solution.md`, `result.json`, `ISSUE.md`, and `RESPONSE.md` against `results_summary.json` | **PASS** |
