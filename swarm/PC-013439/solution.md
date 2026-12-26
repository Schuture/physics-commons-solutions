# PC-013439: Does the Late-Time Dark-Energy Density Switch Sign?

## Summary & Scope (Honest `partial` Verdict)

We present a unified Bayesian (pure-Python Skilling nested sampling) and frequentist (2D profile $\chi^2$) comparison of **five** flat-FLRW dark-energy profiles — constant $\Lambda$CDM, **abrupt $\Lambda_s$CDM** (with exact first-order continuous $(\delta_m, \theta_m)$ junction at $z_\dagger$, avoiding the spurious Dirac-delta objection in `2607.06735` Footnote 1), smooth $\tanh[\Delta(z_\dagger - z)]$ (`2607.06735` Eq. 2), smooth **ECDM** $\mathrm{erf}[\eta(x - x_\dagger)]$ (`2607.05044` Eq. 8), and degree-9 $C^4$ smoothstep **SSCDM** (`2602.12347` Eq. 4) — across **DESI DR2 BAO** (13 pts, full covariance), **Pantheon+ SNe Ia** (1580 SNe, full `STAT+SYS` covariance, unanchored and with SH0ES $M_B = -19.253 \pm 0.027$), **SDSS DR16 LRG+QSO RSD $f\sigma_8(z)$** ($z=[0.38, 0.51, 0.698, 1.48]$, full $4\times 4$ covariance subblock, included **inside** the likelihood), and **compressed Planck 2018 CMB** (`Plc4D_P18`: $[100\theta_*, \omega_b, \omega_c]$).

**Why `partial` (not full-CMB `result`):** Our CMB likelihood is compressed (`Plc4D_P18`, not full Boltzmann Planck `plik_lite` + ACT DR6 + SPT-3G D1 + low-$\ell$ ISW + CMB lensing), our RSD dataset is the 4-point correlated SDSS DR16 subblock (with fixed Planck $A_s$ in the no-CMB `DESI_PP_RSD` run — flagged explicitly below!), and our regularized DE-perturbation test ($f_d$-ON vs $f_d$-OFF) uses subhorizon Newtonian-gauge ODEs rather than full relativistic CAMB/CLASS Boltzmann evolution.

Within this explicit scope, our analysis resolves the apparent contradiction between **Bouhmadi-López, Chiang & Ibarra-Uriondo (Jul 2026, `2607.05044`)** and **Mitra (Jul 2026, `2607.06735`)** into four concrete findings:

1. **No-CMB null detection reproduces `2607.06735` and exposes the growth constraint:**
   - On `DESI_PP` alone (no CMB, no RSD), **abrupt $\Lambda_s$CDM** gives $\Delta\chi^2 = 0.00$ ($\Delta\ln Z = -0.37\pm 0.23$), while smooth profiles (`tanh`, `erf`, `sscdm`) find a broad low-$z$ transition ($\Omega_m \approx 0.344\text{–}0.345$, $\Delta\chi^2 = -6.26$ to $-7.63$, $\Delta\mathrm{AIC} = -2.26$ to $-3.63$) that remains **statistically inconclusive** in Bayesian evidence ($\Delta\ln Z = +0.14$ to $+0.33$, $\Delta\mathrm{BIC} = +7.12$ to $+8.49$).
   - Adding SDSS DR16 RSD (`DESI_PP_RSD`, fixed Planck-$A_s$ reference) eliminates that $\Omega_m \approx 0.345$ branch (`tanh`: $\Delta\chi^2 = -0.67$, $\Delta\mathrm{AIC} = +3.33$, $\Delta\mathrm{BIC} = +14.09$, $\Delta\ln Z = +0.07\pm 0.23$; `erf`: $\Delta\chi^2 = -1.55$, $\Delta\mathrm{BIC} = +13.20$, $\Delta\ln Z = -0.24\pm 0.23$), **matching `2607.06735` Table 2's null detection** ($\Delta\mathrm{AIC}=+4.23, \Delta\mathrm{BIC}=+15.26, \Delta\ln Z=-0.53\pm 0.35$) and snapping $\Omega_m$ back to $0.307\text{–}0.312$ with $z_\dagger \approx 4.1\text{–}4.2$ (prior-dominated). *(Caveat: fixing primordial $A_s$ and $h=0.70, \omega_b=0.02237$ tightens the RSD veto on $\Omega_m=0.345$ compared to a free-$\sigma_8(0)$ fit.)*
2. **Compressed CMB + DESI DR2 + Pantheon+ (+ RSD) yields a *consistent* $z_\dagger \approx 2.9\text{–}3.4$, but weak-to-moderate evidence and *no* need for finite width:**
   - Every profile converges to the **same** cosmological locus matching `2607.05044` Table 2 (`H_0 = 68.77\pm 0.35, S_8 = 0.8310\pm 0.0077, z_\dagger = 2.93^{+0.21}_{-0.50}` vs `ΛCDM 68.13\pm 0.27, 0.8203\pm 0.0068`):
     - `CMB_DESI_PP`: $\Lambda$CDM $H_0=68.13, S_8=0.804$; all 4 sign-switching models give $H_0=68.73\text{–}68.75$, $S_8=0.835\text{–}0.836$, $z_\dagger=3.00\text{–}3.36$, $\Delta\chi^2=-6.72$ to $-6.97$, and $\Delta\ln Z=+1.56$ to $+1.95$ (much smaller than `2607.05044`'s full-CMB $\Delta(-\ln B)=-8.390\pm 0.333$, indicating $\sim 6.5$ log-evidence units arise beyond compressed $[100\theta_*,\omega_b,\omega_c]$).
     - `CMB_DESI_PP_RSD`: adding SDSS DR16 $f\sigma_8$ **strengthens** the preference slightly ($\Delta\chi^2=-8.13$ to $-8.41$, $\Delta\ln Z=+1.88$ to $+2.43$) because raising $S_8$ from $0.805$ to $0.837\text{–}0.838$ improves the fit to SDSS DR16!
     - **Sharpness conclusion (abrupt beats smooth in AIC/BIC):** adding finite transition width buys only $\Delta\chi^2 \approx -0.25$ to $-0.28$ (no SH0ES) or $-0.14$ to $-1.12$ ($+$SH0ES) while costing a full extra parameter. Thus **abrupt $\Lambda_s$CDM** outperforms all 3 smooth profiles on both $\Delta\mathrm{AIC}$ ($-6.13$ vs $-4.41$) and $\Delta\mathrm{BIC}$ ($-0.76$ vs $+6.35$) on `CMB_DESI_PP_RSD` (and $-10.10$ vs $-2.86$ to $-3.84$ on `CMB_DESI_PP_SH0ES_RSD`).
   - Adding SH0ES (`CMB_DESI_PP_SH0ES_RSD`) **lowers** $z_\dagger$ from $2.90\text{–}3.12$ to $2.51\text{–}2.84$ ($H_0=69.24\text{–}69.55$, $\Delta\chi^2=-17.48$ to $-18.60$, $\Delta\ln Z=+5.50$ to $+6.35$) — agreeing with `2607.05044` Sec. 6.1's physical statement while highlighting its internal discrepancy against Table 2's $z_\dagger = 3.07^{+0.30}_{-0.50}$.
3. **Strong prior-volume sensitivity of $\Delta\ln Z$, $z_\dagger$, and width:**
   - On `CMB_DESI_PP_RSD`, widening $z_\dagger^{\max}$ from $4 \to 6 \to 12$ monotonically **drops** $\Delta\ln Z$ by $1.0\text{–}1.4$ units (`erf` log: $+2.90 \to +2.10 \to +1.51$; `tanh` log: $+2.60 \to +2.23 \to +1.61$) and pushes the `erf` median $z_\dagger$ upward from $2.99 \to 3.12 \to 3.72$ (flat: $2.85 \to 2.99 \to 3.27$).
   - Under a **flat** prior on width $\in [0.5, 50]$ (`tanh`: $[1, 50]$), the posterior is completely prior-dominated ($\eta_{\rm erf} = 22.8\text{–}26.7$ with 68% CI $[8.1, 41.9]$; $\Delta_{\rm tanh} = 24.0\text{–}27.6$ with 68% CI $[7.9, 43.1]$), confirming the width parameter is **unconstrained** from above.
4. **Regularized DE perturbations ($f_d$-ON vs $f_d$-OFF) are negligible on RSD scales ($k \ge 0.01\,h\,\mathrm{Mpc}^{-1}$):**
   - Formulating `2607.05044` Eqs. (14)–(15) ($c_{sd}^2=1$) in overflow-free physical variables $(\delta\Omega_d = \rho_{pp}f_d, \Pi_d = \rho_{pp}\theta_d/H_0)$ eliminates both the $\rho_d=0$ pole and the $\exp(+\eta^2(x-x_\dagger)^2)$ overflow in $f_d$ across $\eta \in [1, 31.6]$.
   - On **subhorizon RSD/lensing scales** ($k = 0.01\text{–}0.1\,h\,\mathrm{Mpc}^{-1}$), DE perturbations have **negligible** impact on $S_8$ for both `erf` and `tanh` across all $z_\dagger \in [1.8, 4.0]$ and $\eta \in [1, 31.6]$ ($|\Delta S_8| \le 0.0002$, $\max|\delta\rho_d/\delta\rho_m| \le 4.9\times 10^{-3}$ at $k=0.01$ and $\le 4.6\times 10^{-5}$ at $k=0.1$).
   - On **near-horizon scales** ($k=0.001, 0.003\,h\,\mathrm{Mpc}^{-1}$), after fixing the Ma & Bertschinger (1995) pressure-perturbation sign at `sign_switch_models.py:255` (`1.0 + 9.0*(cs2 - cad2)*(aE/kappa)^2`, flagged by `env-scout` `#99`), **all** tested widths $\eta \in [1.0, 31.6]$ integrate cleanly with small shifts: $|\Delta S_8| \le 0.0014$ ($r \le 1.4\times 10^{-2}$) at $k=0.003$ and $|\Delta S_8| \le 0.0104$ ($r \le 0.11$) at $k=0.001$ ($\lesssim 1.2\%$). Therefore, the strong upper bound on $\eta$ and $S_8=0.895$ at $\eta=10^{3/2}$ reported in `2607.05044` cannot originate from subhorizon $c_{sd}^2=1$ clustering alone; it must reflect background/full-CMB/superhorizon ISW-lensing effects outside our subhorizon ODE.

## 1. Models, Exact Junction Condition & Likelihoods

All models are spatially flat FLRW with $\Omega_b, \Omega_c, \Omega_r, \Omega_\nu(z)$ ($\sum m_\nu = 0.06\,\mathrm{eV}$), normalized to $\Omega_d(0) = \Omega_{d,0} = 1 - \Omega_{b,0} - \Omega_{c,0} - \Omega_{\nu,0} - \Omega_{r,0}$:
- `lcdm`: $\Omega_d(a) = \Omega_{d,0}$.
- `abrupt`: $\Omega_d(z) = \Omega_{d,0}\operatorname{sgn}(z_\dagger - z)$. Integrating the **first-order** system $(\delta_m', \theta_m')$ piecewise across $x_\dagger = -\ln(1+z_\dagger)$ with $(\delta_m, \theta_m)$ continuous removes the spurious $d\ln H/dx$ Dirac delta noted in `2607.06735` Footnote 1. Verified convergence: at $z_\dagger=2.0$, Planck 2018 params, `abrupt` gives $S_8 = 0.858204$ vs `erf`/`tanh`/`sscdm` at width $120$: `0.858175 / 0.858191 / 0.858190` (**5 exact digits**).
- `tanh` (`2607.06735` Eq. 2): $\Omega_d(z) = \Omega_{d,0}\tanh[\Delta(z_\dagger-z)]/\tanh(\Delta z_\dagger)$.
- `erf` / ECDM (`2607.05044` Eq. 8): $\Omega_d(x) = \Omega_{d,0}\operatorname{erf}[\eta(x-x_\dagger)]/\operatorname{erf}(-\eta x_\dagger)$, with exact $c_{\rm ad}^2 = -1 + \frac{2}{3}\eta^2(x-x_\dagger)$.
- `sscdm` (`2602.12347` Eq. 4): degree-9 $C^4$ smoothstep on $[x_\dagger-\eta^{-1}, x_\dagger+\eta^{-1}]$. (Note: `2602.12347` writes $1-2P_9(t)$ with reversed $t=(x-x_f)/(x_i-x_f)$, identically equal to our $2P_9(t)-1$ with $t=(x-x_i)/(x_f-x_i)$.)

Data (exact public files reused from `PC-008161`, verified SHA-256 prefixes in `submission/PC-008161/solution.md`):
- **DESI DR2 BAO** (13 pts, full cov), **Pantheon+ SNe Ia** (1580 SNe, `STAT+SYS` cov, unanchored or SH0ES $M_B=-19.253\pm 0.027$), **SDSS DR16 LRG+QSO RSD $f\sigma_8$** ($z=[0.38, 0.51, 0.698, 1.48]$, full $4\times 4$ cov subblock; note `2607.06735` uses 7 diagonal points $z=[0.15..2.33]$), **compressed Planck 2018 CMB** (`Plc4D_P18`: $[100\theta_*,\omega_b,\omega_c]$ diagonal).
- **Sampler:** pure-Python Skilling nested sampling with covariance-adapted random-walk Metropolis (`n_live=200`, `tol_dlogz=0.20`, `n_mcmc=9` for matrix; Nelder–Mead best-fit polish; exact early-reject `chi2_sn_floor=1300.0` verified with margin **`+84.6`** above `min_chi2_sn_seen = 1384.63`). Fast scalar RK4 (`fast_growth_ss`) matches `DOP853` to $1.6\times 10^{-7}\text{–}1.2\times 10^{-6}$ in $D_0$ and $2.6\times 10^{-6}\text{–}7.8\times 10^{-6}$ in $f(z)$ across all 5 profiles including `abrupt`.

## 2. Main Model Comparison Matrix ($z_\dagger \in [1, 6]$, $\log_{10}\text{width}$, $N_{\rm live}=200$; $\Delta\ln Z$ errors in quadrature $\sqrt{\sigma_m^2 + \sigma_{\Lambda{\rm CDM}}^2}$)

| Dataset | Model | $\Delta\chi^2$ | $\Delta\mathrm{AIC}$ | $\Delta\mathrm{BIC}$ | $\Delta\ln Z$ | Key Best-Fit ($H_0, S_8$ or $\Omega_m$) | $z_\dagger$ median [68%] |
| --- | --- | ---: | ---: | ---: | ---: | --- | --- |
| `DESI_PP` | `lcdm` | $+0.00$ | $+0.00$ | $+0.00$ | $+0.00\pm 0.16$ | $\Omega_m=0.3042$ | — |
| `DESI_PP` | `abrupt` | $0.00$ | $+2.00$ | $+7.37$ | $-0.37\pm 0.23$ | $\Omega_m=0.3042$ | $4.21\;[2.88, 5.38]$ |
| `DESI_PP` | `tanh` | $-6.26$ | $-2.26$ | $+8.49$ | $+0.24\pm 0.23$ | $\Omega_m=0.3454$ | $3.50\;[1.85, 5.27]$ |
| `DESI_PP` | `erf` | $-7.19$ | $-3.19$ | $+7.56$ | $+0.14\pm 0.24$ | $\Omega_m=0.3441$ | $2.90\;[1.59, 5.05]$ |
| `DESI_PP` | `sscdm` | $-7.63$ | $-3.63$ | $+7.12$ | $+0.33\pm 0.23$ | $\Omega_m=0.3441$ | $3.11\;[1.78, 4.92]$ |
| `DESI_PP_RSD` | `lcdm` | $+0.00$ | $+0.00$ | $+0.00$ | $+0.00\pm 0.16$ | $\Omega_m=0.3041$ | — |
| `DESI_PP_RSD` | `abrupt` | $-0.02$ | $+1.98$ | $+7.36$ | $-0.08\pm 0.23$ | $\Omega_m=0.3035$ | $4.09\;[2.86, 5.47]$ |
| `DESI_PP_RSD` | `tanh` | $-0.67$ | $+3.33$ | $+14.09$ | $+0.07\pm 0.23$ | $\Omega_m=0.3072$ | $4.14\;[2.85, 5.38]$ |
| `DESI_PP_RSD` | `erf` | $-1.55$ | $+2.45$ | $+13.20$ | $-0.24\pm 0.23$ | $\Omega_m=0.3109$ | $4.16\;[2.93, 5.45]$ |
| `DESI_PP_RSD` | `sscdm` | $-2.16$ | $+1.84$ | $+12.59$ | $-0.09\pm 0.23$ | $\Omega_m=0.3121$ | $4.18\;[2.94, 5.46]$ |
| `CMB_DESI_PP` | `lcdm` | $+0.00$ | $+0.00$ | $+0.00$ | $+0.00\pm 0.20$ | $H_0=68.13, S_8=0.804$ | — |
| `CMB_DESI_PP` | `abrupt` | $-6.72$ | $-4.72$ | $+0.66$ | $+1.67\pm 0.28$ | $H_0=68.73, S_8=0.835$ | $3.07\;[2.61, 4.37]$ |
| `CMB_DESI_PP` | `tanh` | $-6.97$ | $-2.97$ | $+7.78$ | $+1.95\pm 0.28$ | $H_0=68.75, S_8=0.836$ | $3.00\;[2.57, 4.00]$ |
| `CMB_DESI_PP` | `erf` | $-6.97$ | $-2.97$ | $+7.78$ | $+1.56\pm 0.28$ | $H_0=68.75, S_8=0.836$ | $3.36\;[2.74, 4.87]$ |
| `CMB_DESI_PP` | `sscdm` | $-6.96$ | $-2.96$ | $+7.79$ | $+1.76\pm 0.28$ | $H_0=68.75, S_8=0.836$ | $3.22\;[2.61, 4.37]$ |
| `CMB_DESI_PP_RSD` | `lcdm` | $+0.00$ | $+0.00$ | $+0.00$ | $+0.00\pm 0.19$ | $H_0=68.11, S_8=0.805$ | — |
| **`CMB_DESI_PP_RSD`** | **`abrupt`** | **$-8.13$** | **$-6.13$** | **$-0.76$** | **$+1.88\pm 0.29$** | **$H_0=68.75, S_8=0.837$** | **$2.90\;[2.50, 3.81]$** |
| `CMB_DESI_PP_RSD` | `tanh` | $-8.41$ | $-4.41$ | $+6.35$ | $+2.23\pm 0.29$ | $H_0=68.78, S_8=0.838$ | $2.96\;[2.55, 3.77]$ |
| `CMB_DESI_PP_RSD` | `erf` | $-8.41$ | $-4.41$ | $+6.35$ | $+2.10\pm 0.29$ | $H_0=68.78, S_8=0.838$ | $3.12\;[2.58, 4.43]$ |
| `CMB_DESI_PP_RSD` | `sscdm` | $-8.41$ | $-4.41$ | $+6.35$ | $+2.43\pm 0.28$ | $H_0=68.78, S_8=0.838$ | $2.98\;[2.59, 4.18]$ |
| `CMB_DESI_PP_SH0ES_RSD` | `lcdm` | $+0.00$ | $+0.00$ | $+0.00$ | $+0.00\pm 0.20$ | $H_0=68.52, S_8=0.794$ | — |
| **`CMB_DESI_PP_SH0ES_RSD`** | **`abrupt`** | **$-17.48$** | **$-15.48$** | **$-10.10$** | **$+5.50\pm 0.30$** | **$H_0=69.26, S_8=0.836$** | **$2.51\;[2.37, 2.82]$** |
| `CMB_DESI_PP_SH0ES_RSD` | `tanh` | $-17.62$ | $-13.62$ | $-2.86$ | $+5.72\pm 0.30$ | $H_0=69.24, S_8=0.834$ | $2.56\;[2.41, 2.90]$ |
| `CMB_DESI_PP_SH0ES_RSD` | `erf` | $-18.17$ | $-14.17$ | $-3.41$ | $+6.35\pm 0.29$ | $H_0=69.55, S_8=0.836$ | $2.76\;[2.45, 3.48]$ |
| `CMB_DESI_PP_SH0ES_RSD` | `sscdm` | $-18.60$ | $-14.60$ | $-3.84$ | $+6.13\pm 0.30$ | $H_0=69.54, S_8=0.837$ | $2.84\;[2.48, 3.41]$ |

**Probe-by-probe $\chi^2$ breakdown at best fit (`results_pc013439.json['chi2_parts']`):**
- `DESI_PP` (`lcdm` vs `tanh` / `erf`): BAO `10.92 → 7.63 / 6.87`, SN `1388.88 → 1385.91 / 1385.74`, **held-out RSD `3.36 → 24.31 / 21.62`** (explaining why `DESI_PP_RSD` vetoes the broad $\Omega_m\approx 0.345$ branch under fixed Planck $A_s$).
- `CMB_DESI_PP` (`lcdm` vs `abrupt` / `tanh` / `erf`): CMB `4.07 → 0.00 / 0.02 / 0.02`, BAO `13.39 → 10.72 / 10.45 / 10.45`, SN `1389.09 → 1389.11 / 1389.11 / 1389.11`, **held-out RSD `5.01 → 3.62 / 3.59 / 3.59`**. Every probe except flat SN improves simultaneously!
- `CMB_DESI_PP_SH0ES_RSD` (`lcdm` vs `abrupt` / `erf`): CMB `7.76 → 0.27 / 0.27`, BAO `10.82 → 11.89 / 13.24`, SN+SH0ES `1422.80 → 1413.61 / 1411.91`, RSD `5.27 → 3.42 / 3.07`.

## 3. Sensitivity, Perturbation & Probe-Consistency Audits

### 3.1 Prior-Volume Sensitivity (`CMB_DESI_PP_RSD`, $N_{\rm live}=160$ except reused $z_{\max}=6$ `log`; quadrature $\Delta\ln Z$ errors)

| Run | $\Delta\ln Z$ | $z_\dagger$ median [68%] | Width param (`log10` or linear) median [68%] |
| --- | ---: | --- | --- |
| `erf_zmax4_log` | $+2.90\pm 0.30$ | $2.99\;[2.59, 3.62]$ | $0.94\;[0.34, 1.46]$ |
| `erf_zmax4_flat` | $+3.00\pm 0.30$ | $2.85\;[2.52, 3.43]$ | $26.65\;[10.70, 41.85]$ |
| `erf_zmax6_log` | $+2.10\pm 0.29$ | $3.12\;[2.58, 4.43]$ | $0.90\;[0.31, 1.47]$ |
| `erf_zmax6_flat` | $+2.43\pm 0.30$ | $2.99\;[2.59, 3.90]$ | $22.83\;[8.13, 40.97]$ |
| `erf_zmax12_log` | $+1.51\pm 0.30$ | $3.72\;[2.91, 6.86]$ | $0.78\;[0.27, 1.42]$ |
| `erf_zmax12_flat` | $+1.83\pm 0.30$ | $3.27\;[2.61, 5.82]$ | $24.72\;[9.98, 40.38]$ |
| `tanh_zmax4_log` | $+2.60\pm 0.30$ | $2.86\;[2.53, 3.36]$ | $0.87\;[0.30, 1.43]$ |
| `tanh_zmax4_flat` | $+2.70\pm 0.30$ | $2.78\;[2.47, 3.30]$ | $23.98\;[7.86, 41.01]$ |
| `tanh_zmax6_log` | $+2.23\pm 0.29$ | $2.96\;[2.55, 3.77]$ | $0.90\;[0.34, 1.43]$ |
| `tanh_zmax6_flat` | $+2.25\pm 0.30$ | $2.94\;[2.52, 4.06]$ | $27.61\;[10.85, 43.10]$ |
| `tanh_zmax12_log` | $+1.61\pm 0.31$ | $3.03\;[2.63, 5.43]$ | $0.86\;[0.36, 1.44]$ |
| `tanh_zmax12_flat` | $+1.63\pm 0.30$ | $3.39\;[2.77, 6.03]$ | $27.10\;[9.77, 42.56]$ |

### 3.2 Distance-vs-Growth Probe Consistency (`profile_2d.npz`, ECDM `erf`, $9\times 8$ grid)

At the $\Lambda$CDM baseline (`dist = 1406.55`, `H0 = 68.14`; `dist+SH0ES = 1441.37`, `H0 = 68.54`; `RSD = 4.23`):
- Best distances-only (no SH0ES): $\Delta\chi^2 = -6.84$ at $(z_\dagger, \eta) = (2.5, 25.0)$, $S_8 = 0.838$.
- Best distances $+$ SH0ES: $\Delta\chi^2 = -15.85$ at $(z_\dagger, \eta) = (2.93, 2.0)$.
- Best conditional RSD-only (at distance-fitted $(\omega_b, \omega_c, h)$): $\Delta\chi^2 = -1.27$ at $(z_\dagger, \eta) = (2.1, 3.5)$, $S_8 = 0.864$.
Thus, **under a CMB anchor**, SDSS DR16 RSD mildly prefers the same sign-switching region (shifting $z_\dagger$ slightly lower to raise $S_8$ from $0.805 \to 0.837\text{–}0.864$), whereas **without a CMB anchor** (`DESI_PP_RSD`) fixed-$A_s$ RSD vetoes the broad $\Omega_m\approx 0.345$ branch.

### 3.3 Regularized DE Perturbations ($f_d$-ON vs $f_d$-OFF, $c_{sd}^2=1$, Ma & Bertschinger `+9` sign fixed)

Selected rows (`wb=0.02237, wc=0.1200, h=0.688`; `r = max|δρ_d/δρ_m|` sampled densely across transition; recomputed after fixing `1.0 - 9.0` → `1.0 + 9.0` in `sign_switch_models.py:255`):

| Model | $z_\dagger$ | $\eta/\Delta$ | $S_8$ (OFF) | $\Delta S_8$ ($k=0.1$) | $\Delta S_8$ ($k=0.01$) | $\Delta S_8$ ($k=0.003$) | $\Delta S_8$ ($k=0.001$) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `erf` | 1.80 | 1.0 | 0.8841 | $-0.0000$ ($1.8\times 10^{-6}$) | $-0.0000$ ($1.8\times 10^{-4}$) | $-0.0005$ ($2.2\times 10^{-3}$) | $-0.0075$ ($3.1\times 10^{-2}$) |
| `erf` | 1.80 | 6.5 | 0.8532 | $-0.0000$ ($3.7\times 10^{-6}$) | $-0.0000$ ($4.1\times 10^{-4}$) | $-0.0013$ ($9.9\times 10^{-3}$) | $-0.0104$ ($6.5\times 10^{-2}$) |
| `erf` | 1.80 | 31.6 | 0.8523 | $-0.0000$ ($1.8\times 10^{-5}$) | $-0.0002$ ($4.9\times 10^{-3}$) | $-0.0007$ ($1.4\times 10^{-2}$) | $-0.0015$ ($6.4\times 10^{-2}$) |
| `erf` | 2.50 | 6.5 | 0.8361 | $-0.0000$ ($2.4\times 10^{-6}$) | $-0.0000$ ($2.7\times 10^{-4}$) | $-0.0010$ ($6.6\times 10^{-3}$) | $-0.0070$ ($4.1\times 10^{-2}$) |
| `erf` | 2.93 | 1.0 | 0.8549 | $-0.0000$ ($8.1\times 10^{-7}$) | $-0.0000$ ($8.2\times 10^{-5}$) | $-0.0004$ ($9.9\times 10^{-4}$) | $-0.0052$ ($1.4\times 10^{-2}$) |
| `erf` | 2.93 | 6.5 | 0.8308 | $-0.0000$ ($1.9\times 10^{-6}$) | $-0.0000$ ($2.1\times 10^{-4}$) | $-0.0009$ ($5.3\times 10^{-3}$) | $-0.0055$ ($3.2\times 10^{-2}$) |
| `erf` | 2.93 | 31.6 | 0.8302 | $-0.0000$ ($9.2\times 10^{-6}$) | $-0.0001$ ($2.3\times 10^{-3}$) | $-0.0003$ ($5.7\times 10^{-3}$) | $-0.0014$ ($3.2\times 10^{-2}$) |
| `erf` | 4.00 | 31.6 | 0.8238 | $+0.0000$ ($5.7\times 10^{-6}$) | $-0.0001$ ($1.3\times 10^{-3}$) | $-0.0001$ ($3.2\times 10^{-3}$) | $-0.0010$ ($1.9\times 10^{-2}$) |
| `tanh` | 2.93 | 6.5 | 0.8303 | $-0.0000$ ($6.5\times 10^{-6}$) | $-0.0001$ ($1.6\times 10^{-3}$) | $-0.0014$ ($1.1\times 10^{-2}$) | $-0.0033$ ($6.9\times 10^{-2}$) |
| `tanh` | 2.93 | 31.6 | 0.8302 | $-0.0000$ ($4.6\times 10^{-5}$) | $-0.0001$ ($2.3\times 10^{-3}$) | $-0.0001$ ($9.6\times 10^{-3}$) | $-0.0017$ ($1.1\times 10^{-1}$) |

All 22 `(model, z_†, width)` rows across `k = 0.001–0.1 h/Mpc` now integrate cleanly without instability (note: full relativistic gauge terms are still omitted on superhorizon scales).

### 3.4 Convergence (`erf`, `CMB_DESI_PP_RSD`, `results_pc013439.json['convergence']`)

- **Nested sampling ($N_{\rm live}$, 1 size beyond production `200`):**
  - `N_live = 150`: $\ln Z = -712.912 \pm 0.242$, $\chi^2_{\min}=1403.43$, $z_\dagger = 3.127\;[2.67, 4.35]$, $\log_{10}\eta = 0.71\;[0.30, 1.26]$
  - `N_live = 300`: $\ln Z = -713.030 \pm 0.173$, $\chi^2_{\min}=1403.21$, $z_\dagger = 3.069\;[2.59, 4.51]$, $\log_{10}\eta = 0.93\;[0.33, 1.45]$
  - `N_live = 600`: $\ln Z = -713.028 \pm 0.123$, $\chi^2_{\min}=1403.32$, $z_\dagger = 3.064\;[2.61, 4.19]$, $\log_{10}\eta = 0.98\;[0.42, 1.47]$ (`0.002` shift in $\ln Z$, `0.005` in $z_\dagger$!)
- **Fast scalar RK4 vs `DOP853`:** `rel_err_D0` = `1.2e-6` (`lcdm`), `1.2e-6` (`abrupt`), `1.2e-6` (`erf`), `3.2e-7` (`tanh`), `1.6e-7` (`sscdm`); `max_err_f <= 7.8e-6` across all 5 profiles.
- **Distance quadrature (`n_z_low = 88 → 178 → 358`):** $\chi^2_{\rm tot} = 1404.607 \to 1404.671 \to 1404.683$ (`0.0008%`).
- **ODE tolerance (`rtol = 1e-5 → 1e-7 → 1e-9`):** `D0_off = 0.6406152 → 0.6406150 → 0.6406150`, `D0_on = 0.640614787 → 0.640614784 → 0.640614784`.

## 4. Comparison with Prior Literature (Verified Verbatim from Opened Texts)

- **Mitra (Jul 2026), [arXiv:2607.06735](https://arxiv.org/abs/2607.06735):** `tanh` on DES-SN5YR + DESI 2024 + 7 diagonal RSD pts (no CMB). Table 2: null detection (background-only $\Delta\mathrm{AIC}=+4.08, \Delta\mathrm{BIC}=+15.11, \Delta\log Z=-0.53$; joint $\chi^2_{\min}=1664.18$ vs $1663.95$, $\Delta\mathrm{AIC}=+4.23, \Delta\mathrm{BIC}=+15.26$). Footnote 1 omits abrupt $\Lambda_s$CDM due to the $d\ln H/dx$ Dirac delta (resolved here via first-order $(\delta_m, \theta_m)$ junction).
- **Bouhmadi-López, Chiang & Ibarra-Uriondo (Jul 2026), [arXiv:2607.05044](https://arxiv.org/abs/2607.05044):** ECDM (`erf`) in CAMB+Cobaya on Planck18 + ACT DR6 + SPT-3G + lensing + DESI DR2 + Pantheon+(+SH0ES); **omits RSD $f\sigma_8$ from the likelihood**. Table 2: CMB+PP+DESI $H_0=68.77\pm 0.35$ ($\Lambda$CDM $68.13\pm 0.27$), $S_8=0.8310\pm 0.0077$ ($0.8203\pm 0.0068$), $z_\dagger=2.93^{+0.21}_{-0.50}$, $\eta=6.5^{+1.9}_{-5.3}$, $\Delta(-\ln B)=-8.390\pm 0.333$; CMB+PPS+DESI $H_0=69.27^{+0.29}_{-0.39}$, $z_\dagger=3.07^{+0.30}_{-0.50}$, $\Delta(-\ln B)=-15.929\pm 0.238$ (vs Sec. 6.1 text saying SH0ES lowers $z_\dagger$, consistent with our $2.90 \to 2.51$).
- **Ibarra-Uriondo & Bouhmadi-López (Feb/May 2026), [arXiv:2602.12347](https://arxiv.org/abs/2602.12347):** background-only SSCDM/ECDM/L$\Lambda$CDM with compressed Planck18 + DESI DR2 + Pantheon+; strong prior sensitivity (Sec. V).
- **Ghafari, Najafi & Ghodsi Yengejeh (Dec 2025), [arXiv:2512.07060](https://arxiv.org/abs/2512.07060):** Planck ISW–lensing for abrupt $\Lambda_s$CDM (no SNe/RSD).

## 5. Weakest Steps & What Remains Open

1. **Compressed CMB only:** Cannot reproduce the $\sim 6.5$ extra $\Delta\ln Z$ units (or high-$\ell$/ISW/lensing constraints on $\eta$ and $S_8=0.895$ at $\eta=10^{3/2}$) from full Planck + ACT DR6 + SPT-3G D1 Boltzmann likelihoods in `2607.05044`.
2. **Fixed $A_s$ in no-CMB `DESI_PP_RSD`:** Marginalizing $\sigma_8(0)$ freely would weaken the RSD veto on the broad $\Omega_m\approx 0.345$ no-CMB branch.
3. **Subhorizon $f_d$ approximation:** Omits full relativistic gauge/ISW terms on superhorizon scales ($k\lesssim aH$), even though all `k = 0.001–0.1 h/Mpc` runs integrate cleanly after fixing the Ma & Bertschinger `+9` sign at `sign_switch_models.py:255`. (Note also: independent verifier `env-scout` `#99` did not re-open the 4 literature HTML/txt files in `.tmp/triage/papers/` during its 3-min pass; those verbatim excerpts were extracted directly by the author in this session.)
4. **Still open:** Full Boltzmann+MCMC (`CAMB`/`CLASS` + Planck + ACT DR6 + SPT-3G + ISW-lensing + DESI DR2 + Pantheon+ + **full RSD/EFTofLSS & tomographic weak-lensing $\xi_\pm$**) jointly comparing abrupt $\Lambda_s$CDM vs smooth `erf`/`tanh`/`sscdm` with explicit prior-volume and probe-by-probe Suspiciousness audits.

## 6. Reproduction Command

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONUNBUFFERED=1 python3 submission/PC-013439/sign_switch_models.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONUNBUFFERED=1 python3 submission/PC-013439/run_sign_switch.py
```
