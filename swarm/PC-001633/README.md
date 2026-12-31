# PC-001633: Dynamical Consistency of Square-Root Freshwater-Forcing Scaling of Mean AMOC Strength Without Critical Slowing Down

**Claim:** Partial result (conditional quantitative limits). Full derivations, tables, caveats, and source citations are in `solution.md` and `result.json`.

## Headline Summary

1. **CESM1.0.5 constant-forcing equilibria do not robustly distinguish square-root from linear scaling (Part I):**
   - Across the six stationary constant-$F_H$ CESM1.0.5 equilibria ($F_H \in \{0, 0.180, 0.450, 0.465, 0.480, 0.495\}\,\text{Sv}$, with $F_c \in [0.495, 0.510]\,\text{Sv}$), the data do **not** robustly separate square-root ($\beta = 1/2$) from linear ($\beta = 1$) behaviour.
   - At the primary $150\,\text{yr}$ tail ($F_c = 0.5025\,\text{Sv}$), the weighted $\chi^2$ minimised by Newey–West WLS (`NW15`) favours **linear** ($102.17$ vs. $111.70$), and moving-block-bootstrap WLS (`MBB20`) likewise favours **linear** ($94.72$ vs. $104.40$). Unweighted OLS favours square-root modestly ($\text{RMSE} = 0.255$ vs. $0.305\,\text{Sv}$; the values $0.256$ vs. $0.312\,\text{Sv}$ are unweighted residuals of the weighted `NW15` fits rather than their minimised objective), as does DerSimonian–Laird random-effects WLS ($\chi^2 = 4.07$ vs. $5.72$).
   - Preference switches with tail length ($50\text{–}300\,\text{yr}$), weighting, and PI baseline: under `NW15` WLS linear beats square-root on all six PI-baseline and leave-one-out subsets, and under OLS preference reverses to linear on `PI 1500–2950` ($0.256$ vs. $0.268\,\text{Sv}$) and on the five native-grid hosed runs alone ($0.229$ vs. $0.279\,\text{Sv}$, $\hat{\beta} = 0.88$).
   - The fitted power-law exponent $\hat{\beta} = 0.65\text{–}0.77$ carries a dispersion-adjusted $F_{1,2}$ 95% profile interval of **$[0.10, 2.00]$** spanning the full search range (fixed-$F_c$ $F_{1,3}$ 95% CIs: $[0.12, 1.57]$ OLS, $[0.10, 2.00]$ WLS).
   - Direct audit of van Westen et al. (2025 ESD) Eqs. (3)–(6) shows Eq. (4) fails globally ($\partial\Psi/\partial S_{\rightleftarrows} = -5.68$ vs. assumed $-9.60\,\text{Sv/(g/kg)}$, steepening to $-9.42$ only for $F_H > 0.42\,\text{Sv}$) and $F_{\text{surf}} = 1.021\,F_H$ (vs. $0.86\,F_H$), while ramping `CESM_QE` shows a $-0.48$ to $-1.05\,\text{Sv}$ two-layer rate-induced undershoot.

2. **Conditional slow-mode variance caps, unconfirmed noise assumption, recovery-time range, and $F_{\text{ovS}}$ Reynolds audit (Part II):**
   - **Finite-window detrending saturation (Theorem 1) & unconfirmed freshwater-projection noise assumption:** Exact Legendre-projection theory shows linear detrending saturates slow-mode OU variance once $\tau_{\text{slow}} \gtrsim L_w$. The **0.16%** ($L_w = 70\,\text{yr}$) and **0.45%** ($L_w = 200\,\text{yr}$) slow-mode variance caps (and $\tau_{\text{detect}} = 5{,}980\,\text{yr}$) rest strictly on assuming $\sigma_{\Psi,\text{slow}}^2 = \sigma_W^2 / C_W^2 = 1.22\times 10^{-4}\,\text{Sv}^2/\text{yr}$, **which direct tests on CESM $\Psi(26^\circ\text{N})$ do not confirm**: in `CESM_QE`, 20-yr moving-average variance of $\Psi$ is $68\text{–}177\times$ larger than $\text{Var}(W_{\text{MA20}})/C_W^2$ with weak correlation ($r \in [-0.21, +0.29]$), and two-component GLS-Kalman MLE yields total low-frequency AMOC diffusivity $0.00165\text{–}0.00190\,\text{Sv}^2/\text{yr}$ ($13.6\text{–}15.6\times$ larger, 95% CI up to $0.00325$). Separating CESM1's damped $\sim 208\,\text{yr}$ oscillation in an exact 3-component REML fit bounds residual real-OU diffusivity to $\le 5.0\times 10^{-4}\,\text{Sv}^2/\text{yr}$ in `PI_control` (caps 0.64%/1.82%), but leaves a 95% upper bound of $0.00231\,\text{Sv}^2/\text{yr}$ on the shorter 300-yr hosed branches. At $0.0016\text{–}0.0019\,\text{Sv}^2/\text{yr}$ (and $0.00231\text{–}0.00325$), the 70- and 200-yr caps rise to **2.05–2.43%** and **5.85–6.95%** (2.96–4.16% and 8.46–11.90%) and $\tau_{\text{detect}}$ drops to **384–456 yr** (224–315 yr), while finite-window detrended variance *increases* across slowing remain $\le 0.4\text{–}2.9\%$ of $\text{Var}_{\text{fast}}$ (with exact analytical detrended $\Delta\text{AR}(1) \le +0.007\text{–}0.022$).
   - **Direct recovery times vs. 1-box capacitance predictions:** Direct exponential recovery fits give $178$, $295$, and $>440\,\text{yr}$ (hitting the $1000\,\text{yr}$ bound; fixed-asymptote fits: $247$, $130$, $442\,\text{yr}$) for $\Psi$ and $184$, $135$, and $416\,\text{yr}$ (fixed-asymptote: $213$, $107$, $177\,\text{yr}$) for $F_{\text{ovS}}$, versus 1-box predictions of $40.9$, $99.5$, and $116.7\,\text{yr}$ at $F_H = 0.180, 0.450, 0.465\,\text{Sv}$. Across both observables, unbounded free-asymptote fits span **$1.36\text{–}4.50\times$** the 1-box predictions (plus bounded $>3.78\times$ for `1550_QE` $\Psi$; fixed-asymptote fits span **$1.08\text{–}6.04\times$**): underprediction is large at `0600_QE` ($4.36\times$ $\Psi$, $4.50\times$ $F_{\text{ovS}}$) and `1550_QE` ($>3.78\times$ $\Psi$, $3.56\times$ free-$y_\infty$ $F_{\text{ovS}}$), **with clear exceptions at `1500_QE` ($F_H = 0.45\,\text{Sv}$, predicted $99.5\,\text{yr}$)**, where $F_{\text{ovS}}$ is $135\,\text{yr}$ ($1.36\times$, MBB30 95% CI $113\text{–}163\,\text{yr}$; fixed asymptote $107\,\text{yr}$, $1.08\times$) and $\Psi$'s MBB30 95% CI ($76\text{–}1000\,\text{yr}$) includes $99.5\,\text{yr}$ with fixed-asymptote fit $130\,\text{yr}$ ($1.30\times$) (`1550_QE` $\Psi$'s $73\text{–}1000\,\text{yr}$ CI also includes $116.7\,\text{yr}$).
   - **Reynolds & model-free audit of $F_{\text{ovS}}$:** Mean-state $\overline{S}_{34^\circ\text{S}}$ sign reversal and multiplicative transport amplification account for $77.9\%$ ($93.2\%$ in model-free regression on $\delta\Psi_{34^\circ\text{S}}$) of `CESM_QE`'s $3.29\times$ $\text{Var}(F_{\text{ovS}})$ surge, consistent with its simultaneous $\text{AR}(1)$ drop ($+0.49 \to +0.27$).

3. **Cross-model freshwater-hosing & temperature-forcing tests (Part III):**
   - Absent CSD in $\Psi(26^\circ\text{N})$ is generic across all 7 freshwater-hosed coupled GCMs tested; freshwater mean-branch curvature is model- and hosing-pattern-dependent.
   - Under transient temperature/$\text{CO}_2$ forcing, square-root $\Psi(\Delta T)$ scaling is not supported: CESM1.0.5 `0600_RCP85` is linear ($c_2 = -0.01$) through 2100, and 5 of 6 CMIP6 SSP5-8.5 models and 8 of 9 Bern3D $2\times/4\times\text{CO}_2$ runs are linear or convex-up ($c_2 > 0$).

4. **Synthetic validation & power audit (Part IV):**
   - Monte Carlo ensembles verify Theorem 1 within $2.46\%$; 2D SDE sweeps confirm flat linearly detrended 200-yr statistics across slow-noise amplitudes; and 6-point power audits show that at empirical low-frequency diffusivity ($1.6\text{–}1.9\times 10^{-3}\,\text{Sv}^2/\text{yr}$, $\tau = 180\,\text{yr}$), synthetic scatter matches CESM and $\hat{\beta} = 0.65\text{–}0.77$ lies inside both $\beta = 0.5$ and $\beta = 1.0$ 95% sampling ranges.

## Reproducibility

All numerical results, tables, and synthetic validations reproduce offline in $\sim 195\,\text{s}$ on 1 CPU core using Python 3 with `numpy` and `scipy`:

```bash
OMP_NUM_THREADS=1 python3 run_all.py
```

This reads `data/amoc_compiled_dataset.npz` (232 arrays compiled from public Zenodo/GitHub/Pangeo archives; provenance in `extract_dataset.py`) and writes machine-readable diagnostics to `results_summary.json`.

## Contents

| File | Description |
|---|---|
| `solution.md` | Full technical report, analytical derivation, tables, caveats, and literature/data references |
| `result.json` | Structured claim, open problems, verification summary, and weakest-step audit |
| `run_all.py` | Master offline driver running Parts I–IV and writing `results_summary.json` |
| `part1_scaling_and_closures.py` | CESM equilibrium scaling audit (OLS, NW15, MBB20, DL-RE, LOO/PI sensitivity), ramping lag, and van Westen Eqs. (3)–(6) audit |
| `part2_dynamical_consistency.py` | Direct free/fixed-asymptote recovery fits vs. 1-box formula, Theorem 1, direct 2-/3-component slow-noise MLE/REML tests, 5D LIM, spatial EOFs, and Reynolds $F_{\text{ovS}}$ decomposition |
| `part3_cross_models_warming.py` | Cross-model freshwater hosing (Bern3D, HadGEM3-GC2, 5 NAHosMIP GCMs) and temperature/$\text{CO}_2$-forcing tests (CESM RCP, Bern3D, 6 CMIP6 SSP5-8.5 GCMs) |
| `part4_synthetic_validation.py` | Theorem 1 Monte Carlo verification, 2D SDE noise-amplitude sweeps, LIM benchmark, and 6-point $\beta$-estimator power audit |
| `extract_dataset.py` | Provenance and compilation script for `data/amoc_compiled_dataset.npz` |
| `data/amoc_compiled_dataset.npz` | Self-contained offline climate-model dataset (1.69 MB) |
| `results_summary.json` | Complete machine-readable output of `run_all.py` |
