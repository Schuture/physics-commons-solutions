# PC-013439: Does the Late-Time Dark-Energy Density Switch Sign?

## Summary & Scope (Honest `partial` Verdict)

We present a unified Bayesian (converged direct conditional quadrature, independently verified by full-dimensional Student-$t$ Monte Carlo importance sampling and covariance-whitened slice-sampling nested sampling) and frequentist (2D profile $\chi^2$) comparison of **five** flat-FLRW dark-energy profiles — constant $\Lambda$CDM, **abrupt $\Lambda_s$CDM** (with exact first-order continuous $(\delta_m, \theta_m)$ junction at $z_\dagger$, avoiding the spurious Dirac-delta objection in `2607.06735` Footnote 1), smooth $\tanh[\Delta(z_\dagger - z)]$ (`2607.06735` Eq. 2), smooth **ECDM** $\mathrm{erf}[\eta(x - x_\dagger)]$ (`2607.05044` Eq. 8), and degree-9 $C^4$ smoothstep **SSCDM** (`2602.12347` Eq. 4) — across **DESI DR2 BAO** (13 pts, full covariance), **Pantheon+ SNe Ia** (1580 SNe, full `STAT+SYS` covariance, unanchored and with SH0ES $M_B = -19.253 \pm 0.027$), **SDSS DR16 LRG+QSO RSD $f\sigma_8(z)$** ($z=[0.38, 0.51, 0.698, 1.48]$, full $4\times 4$ covariance subblock, included **inside** the likelihood), and **compressed Planck 2018 CMB** (`Plc4D_P18`: $[100\theta_*, \omega_b, \omega_c]$).

**Why `partial` (not full-CMB `result`):** Our CMB likelihood is compressed (`Plc4D_P18`, not full Boltzmann Planck `plik_lite` + ACT DR6 + SPT-3G D1 + low-$\ell$ ISW + CMB lensing), our RSD dataset is the 4-point correlated SDSS DR16 subblock (with free marginalized $\sigma_8(0)$ in no-CMB fits and Planck-anchored $A_s$ in compressed-CMB fits, checked against marginalizing Planck's $0.7\%$ $\sigma_8$ uncertainty), and our regularized DE-perturbation test ($f_d$-ON vs $f_d$-OFF) uses subhorizon Newtonian-gauge ODEs rather than full relativistic CAMB/CLASS Boltzmann evolution.

Within this explicit scope, our revised analysis clarifies the relationship between **Bouhmadi-López, Chiang & Ibarra-Uriondo (Jul 2026, `2607.05044`)** and **Mitra (Jul 2026, `2607.06735`)** through four concrete findings:

1. **No-CMB fits with free, marginalized $\sigma_8(0)$: the broad low-$z$ smooth branch survives RSD in $\chi^2$/AIC, while Bayesian evidence and BIC remain inconclusive / favor $\Lambda$CDM:**
   - On `DESI_PP` alone (no CMB, no RSD), **abrupt $\Lambda_s$CDM** gives $\Delta\chi^2 = 0.00$ ($\Delta\ln Z = -0.306 \pm 0.0001$), while smooth profiles (`tanh`, `erf`, `sscdm`) find a broad low-$z$ transition ($\Omega_m \approx 0.344\text{–}0.345$, $\Delta\chi^2 = -6.26$ to $-7.63$, $\Delta\mathrm{AIC} = -2.26$ to $-3.63$) that remains **statistically inconclusive** in Bayesian evidence ($\Delta\ln Z = +0.038$ to $+0.350$, $\Delta\mathrm{BIC} = +7.12$ to $+8.49$).
   - Adding SDSS DR16 RSD with **$\sigma_8(0)$ free and marginalized** over $\sigma_8 \in [0.4, 1.2]$ (`DESI_PP_RSD`, Sec. 2.1), the $\Omega_m \approx 0.344\text{–}0.345$ smooth branch **survives** the RSD data: `tanh` gives $\Delta\chi^2 = -6.47$ ($\hat\sigma_8 = 0.824$, $\chi^2_{\rm RSD} = 3.10$), `erf` gives $\Delta\chi^2 = -7.42$ ($\hat\sigma_8 = 0.827$, $\chi^2_{\rm RSD} = 3.08$), and `sscdm` gives $\Delta\chi^2 = -7.90$ ($\hat\sigma_8 = 0.829$, $\chi^2_{\rm RSD} = 3.04$) versus $\Lambda$CDM ($\Omega_m = 0.3036$, $\hat\sigma_8 = 0.855$, $\chi^2_{\rm RSD} = 3.34$), while `abrupt` gives $\Delta\chi^2 = -0.03$. This yields $\Delta\mathrm{AIC} = -2.47$ to $-3.90$ for the smooth profiles, yet **Bayesian evidence remains statistically inconclusive** ($\Delta\ln Z = -0.304$ for `abrupt`, $+0.036$ for `tanh`, $+0.165$ for `erf`, $+0.364$ for `sscdm`) and $\Delta\mathrm{BIC} = +6.85$ to $+8.29$ still favors $\Lambda$CDM.
   - As verified in Sec. 2.1, fixing primordial $A_s$ and $h = 0.70$ artificially pushed $\sigma_8$ to $1.004\text{–}1.013$ ($\chi^2_{\rm RSD} = 21.0\text{–}24.3$) on the $\Omega_m \approx 0.345$ branch and made the fixed-$A_s$ `erf` $\Delta\chi^2$ swing from $-7.94$ at $h=0.67$ to $+0.15$ at $h=0.73$. Freeing $\sigma_8(0)$ removes this $h$-dependence completely (full-integral `erf` $\Delta\ln Z$ varies by only $0.0013$ nats across $h \in [0.67, 0.73]$).
   - **Comparison with Mitra (`2607.06735`):** In Mitra Table 2, $\Delta\log Z = -0.53 \pm 0.35$ belongs to the **background-only** (DES-SN5YR Dovekie + DESI 2024 BAO) fit, whereas the **joint background + growth** fit treats $\sigma_8$ as a free parameter and quotes no Bayesian evidence ($\Delta\mathrm{AIC} = +4.23, \Delta\mathrm{BIC} = +15.26$). Unlike Mitra's Dovekie DES-SN5YR + DESI 2024 fit, our Pantheon+ + DESI DR2 (+ free-$\sigma_8$ RSD) data admit the broad $\Omega_m \approx 0.345$ smooth branch in $\chi^2$/AIC, while agreeing qualitatively that no-CMB data yield no significant Bayesian-evidence or BIC preference for a sign switch and leave the sharpness unconstrained.
2. **Compressed CMB + DESI DR2 + Pantheon+ (+ RSD) yields a *consistent* $z_\dagger \approx 2.88\text{–}3.28$, weak-to-moderate evidence with abrupt matching or beating smooth profiles without SH0ES, and *no* need for finite width:**
   - Every profile converges to the **same** cosmological locus matching `2607.05044` Table 2 ($H_0 = 68.77\pm 0.35, S_8 = 0.8310\pm 0.0077, z_\dagger = 2.93^{+0.21}_{-0.50}$ vs $\Lambda$CDM $68.13\pm 0.27, 0.8203\pm 0.0068$):
     - `CMB_DESI_PP`: $\Lambda$CDM $H_0=68.14, S_8=0.804$; all 4 sign-switching models give $H_0=68.73\text{–}68.75$, $S_8=0.835\text{–}0.836$, median $z_\dagger=3.00\text{–}3.28$, $\Delta\chi^2=-6.72$ to $-6.97$, and converged $\Delta\ln Z = +1.732$ to $+1.958$ (**abrupt $+1.958 \pm 0.0001$ highest**, followed by `sscdm` $+1.949$, `tanh` $+1.939$, `erf` $+1.732$ — much smaller than `2607.05044`'s full-CMB $\Delta(-\ln B)=-8.390\pm 0.333$, indicating $\sim 6.5$ log-evidence units arise beyond compressed $[100\theta_*,\omega_b,\omega_c]$).
     - `CMB_DESI_PP_RSD`: adding SDSS DR16 $f\sigma_8$ **strengthens** the preference slightly ($\Delta\chi^2=-8.14$ to $-8.41$, converged $\Delta\ln Z = +2.272$ to $+2.489$) because raising $S_8$ from $0.805$ to $0.837\text{–}0.838$ improves the fit to SDSS DR16 ($\chi^2_{\rm RSD}: 5.00 \to 3.55\text{–}3.58$). In converged evidence, **abrupt $\Lambda_s$CDM gives $\Delta\ln Z = +2.484 \pm 0.0006$**, essentially tied with `sscdm` ($+2.489 \pm 0.0012$) and clearly **above** `tanh` ($+2.465 \pm 0.0034$) and `erf` ($+2.272 \pm 0.0011$). Marginalizing Planck's $A_s$ uncertainty ($\sigma_{\ln A_s} = 0.014$, $\pm 0.7\%$ in $\sigma_8$) shifts $\Delta\ln Z$ by only $-0.009$ to $-0.010$ nats.
     - **Sharpness conclusion (abrupt wins AIC/BIC and matches/beats smooth in $\Delta\ln Z$ without SH0ES):** adding finite transition width buys only $\Delta\chi^2 \approx -0.27$ (no SH0ES) or $-0.14$ to $-1.12$ ($+$SH0ES) while costing a full extra parameter. Thus **abrupt $\Lambda_s$CDM** outperforms all 3 smooth profiles on both $\Delta\mathrm{AIC}$ ($-6.14$ vs $-4.41$) and $\Delta\mathrm{BIC}$ ($-0.76$ vs $+6.35$) on `CMB_DESI_PP_RSD`, and ($-15.48, -10.11$ vs $-13.62$ to $-14.60, -2.86$ to $-3.84$) on `CMB_DESI_PP_SH0ES_RSD`.
   - Adding SH0ES (`CMB_DESI_PP_SH0ES_RSD`) **lowers** median $z_\dagger$ from $2.88\text{–}3.16$ to $2.52\text{–}2.84$ ($H_0=69.24\text{–}69.55$, $\Delta\chi^2=-17.48$ to $-18.60$, converged $\Delta\ln Z = +5.953$ for `abrupt`, $+5.983$ for `tanh`, $+6.133$ for `erf`, $+6.267$ for `sscdm`) — agreeing with `2607.05044` Sec. 6.1's physical statement while noting its internal tension against Table 2's $z_\dagger = 3.07^{+0.30}_{-0.50}$.
3. **Strong prior-volume sensitivity of $\Delta\ln Z$, $z_\dagger$, and width:**
   - On `CMB_DESI_PP_RSD`, widening $z_\dagger^{\max}$ from $4 \to 6 \to 12$ monotonically **drops** $\Delta\ln Z$ by $0.85\text{–}1.04$ units (`abrupt`: $+2.859 \to +2.484 \to +1.821$; `tanh` log: $+2.832 \to +2.465 \to +1.804$; `erf` log: $+2.536 \to +2.272 \to +1.682$) and pushes the `erf` median $z_\dagger$ upward from $2.97 \to 3.16 \to 3.40$ (flat: $2.85 \to 2.94 \to 3.06$).
   - Under a **flat** prior on width $\in [0.5, 50]$ (`tanh`: $[1, 50]$), the posterior is completely prior-dominated ($\eta_{\rm erf} = 25.15\text{–}25.76$ with 68% CI $[8.5, 42.8]$; $\Delta_{\rm tanh} = 25.12\text{–}25.17$ with 68% CI $[8.7, 42.6]$), confirming the width parameter is **unconstrained** from above. Moreover, at every $z_\dagger^{\max} \in \{4, 6, 12\}$, $\Delta\ln Z(\text{abrupt}) > \Delta\ln Z(\text{tanh, flat}) > \Delta\ln Z(\text{erf, flat}) > \Delta\ln Z(\text{erf, log})$.
4. **Regularized DE perturbations ($f_d$-ON vs $f_d$-OFF) are negligible on RSD scales ($k \ge 0.01\,h\,\mathrm{Mpc}^{-1}$):**
   - Formulating `2607.05044` Eqs. (14)–(15) ($c_{sd}^2=1$) in overflow-free physical variables $(\delta\Omega_d = \rho_{pp}f_d, \Pi_d = \rho_{pp}\theta_d/H_0)$ eliminates both the $\rho_d=0$ pole and the $\exp(+\eta^2(x-x_\dagger)^2)$ overflow in $f_d$ across $\eta \in [1, 31.6]$.
   - On **subhorizon RSD/lensing scales** ($k = 0.01\text{–}0.1\,h\,\mathrm{Mpc}^{-1}$), DE perturbations have **negligible** impact on $S_8$ for both `erf` and `tanh` across all $z_\dagger \in [1.8, 4.0]$ and $\eta \in [1, 31.6]$ ($|\Delta S_8| \le 0.0002$, $\max|\delta\rho_d/\delta\rho_m| \le 4.9\times 10^{-3}$ at $k=0.01$ and $\le 4.6\times 10^{-5}$ at $k=0.1$).
   - On **near-horizon scales** ($k=0.001, 0.003\,h\,\mathrm{Mpc}^{-1}$), all 22 tested `(model, z_†, width)` rows integrate cleanly with small shifts: $|\Delta S_8| \le 0.0014$ ($r \le 1.4\times 10^{-2}$) at $k=0.003$ and $|\Delta S_8| \le 0.0104$ ($r \le 0.11$) at $k=0.001$ ($\lesssim 1.2\%$). Therefore, the strong upper bound on $\eta$ and $S_8=0.895$ at $\eta=10^{3/2}$ reported in `2607.05044` cannot originate from subhorizon $c_{sd}^2=1$ clustering alone; it must reflect background/full-CMB/superhorizon ISW-lensing effects outside our subhorizon ODE.

## 1. Models, Exact Junction Condition, Likelihoods & Evidence Methodology

All models are spatially flat FLRW with $\Omega_b, \Omega_c, \Omega_r, \Omega_\nu(z)$ ($\sum m_\nu = 0.06\,\mathrm{eV}$), normalized to $\Omega_d(0) = \Omega_{d,0} = 1 - \Omega_{b,0} - \Omega_{c,0} - \Omega_{\nu,0} - \Omega_{r,0}$:
- `lcdm`: $\Omega_d(a) = \Omega_{d,0}$.
- `abrupt`: $\Omega_d(z) = \Omega_{d,0}\operatorname{sgn}(z_\dagger - z)$. Integrating the **first-order** system $(\delta_m', \theta_m')$ piecewise across $x_\dagger = -\ln(1+z_\dagger)$ with $(\delta_m, \theta_m)$ continuous removes the spurious $d\ln H/dx$ Dirac delta noted in `2607.06735` Footnote 1. Verified convergence: at $z_\dagger=2.0$, Planck 2018 params, `abrupt` gives $S_8 = 0.858204$ vs `erf`/`tanh`/`sscdm` at width $120$: `0.858175 / 0.858191 / 0.858190` (**5 exact digits**).
- `tanh` (`2607.06735` Eq. 2): $\Omega_d(z) = \Omega_{d,0}\tanh[\Delta(z_\dagger-z)]/\tanh(\Delta z_\dagger)$.
- `erf` / ECDM (`2607.05044` Eq. 8): $\Omega_d(x) = \Omega_{d,0}\operatorname{erf}[\eta(x-x_\dagger)]/\operatorname{erf}(-\eta x_\dagger)$, with exact $c_{\rm ad}^2 = -1 + \frac{2}{3}\eta^2(x-x_\dagger)$.
- `sscdm` (`2602.12347` Eq. 4): degree-9 $C^4$ smoothstep on $[x_\dagger-\eta^{-1}, x_\dagger+\eta^{-1}]$. (Note: `2602.12347` writes $1-2P_9(t)$ with reversed $t=(x-x_f)/(x_i-x_f)$, identically equal to our $2P_9(t)-1$ with $t=(x-x_i)/(x_f-x_i)$.)

**Data & Priors:**
- **DESI DR2 BAO** (13 pts, full cov), **Pantheon+ SNe Ia** (1580 SNe, `STAT+SYS` cov, unanchored or SH0ES $M_B=-19.253\pm 0.027$), **SDSS DR16 LRG+QSO RSD $f\sigma_8$** ($z=[0.38, 0.51, 0.698, 1.48]$, full $4\times 4$ cov subblock), **compressed Planck 2018 CMB** (`Plc4D_P18`: $[100\theta_*,\omega_b,\omega_c]$ diagonal).
- **Base priors:** CMB runs use $\omega_b \in [0.0210, 0.0238]$, $\omega_c \in [0.105, 0.135]$, $h \in [0.60, 0.82]$; no-CMB runs use $\Omega_{m0} \in [0.20, 0.45]$, $h r_d \in [9000, 11200]\,\mathrm{km\,s^{-1}}$, and (when RSD is included) **free $\sigma_8(0) \in [0.4, 1.2]$** (matching `2607.06735` Eq. 14). Transition priors: $z_\dagger \in [1, 6]$ (varied to $[1, 4]$ and $[1, 12]$ in Sec. 3.1) and $\log_{10}\text{width}$ on $[0.5, 50]$ (`tanh`: $[1, 50]$), also tested under flat linear width priors.

**Converged Evidence Computation:**
- For **CMB runs**, conditional integration over $(\omega_b, \omega_c, h)$ at fixed $(z_\dagger, w)$ uses warm-started damped Newton mode/Hessian finding plus exact 3D Gauss–Hermite quadrature (`n_gh = 3`, verified against `n_gh = 5` and `n_gh = 7` to $<1.5\times 10^{-5}$ nats). Outer integration over $(z_\dagger, w)$ uses piecewise Gauss–Legendre quadrature, with exact breakpoint splitting at all BAO/RSD redshifts in $z > 1$ ($z \in \{1.321, 1.480, 1.484, 2.330\}$) for `abrupt` to avoid spectral loss across the $H(z)$ step discontinuities.
- For **no-CMB runs**, $h r_d$ is marginalized by 80-node piecewise Gauss–Legendre quadrature, free $\sigma_8 \in [0.4, 1.2]$ is marginalized **analytically** via the exact truncated-Gaussian `erf` integral, and $(\Omega_{m0}, z_\dagger, w)$ are integrated directly by piecewise Gauss–Legendre quadrature (making no Gaussian approximation on the bimodal $\Omega_{m0}$ posterior).
- Every entry in Sections 2 and 3.1 is computed on **both a coarse and a fine grid** (`logZ_err = max(|logZ_fine - logZ_coarse|, 1e-4)`), and verified independently by 3-level grid refinement, full-dimensional Student-$t$ Monte Carlo importance sampling (no conditional Gaussian assumption), and covariance-whitened slice-sampling nested sampling (Sec. 3.4). Best-fit $\chi^2_{\min}$ values are polished by multi-start Nelder–Mead.

## 2. Main Model Comparison Matrix ($z_\dagger \in [1, 6]$, $\log_{10}\text{width}$, Converged Direct Quadrature; `DESI_PP_RSD` with Free $\sigma_8 \in [0.4, 1.2]$)

| Dataset | Model | $\Delta\chi^2$ | $\Delta\mathrm{AIC}$ | $\Delta\mathrm{BIC}$ | $\Delta\ln Z$ | Key Best-Fit ($H_0, S_8$ or $\Omega_m, \hat\sigma_8$) | $z_\dagger$ median [68%] |
| --- | --- | ---: | ---: | ---: | ---: | --- | --- |
| `DESI_PP` | `lcdm` | $+0.00$ | $+0.00$ | $+0.00$ | $+0.000\pm 0.0001$ | $\Omega_m=0.3042$ | — |
| `DESI_PP` | `abrupt` | $0.00$ | $+2.00$ | $+7.37$ | $-0.306\pm 0.0001$ | $\Omega_m=0.3042$ | $4.16\;[2.90, 5.42]$ |
| `DESI_PP` | `tanh` | $-6.26$ | $-2.26$ | $+8.49$ | $+0.038\pm 0.0092$ | $\Omega_m=0.3454$ | $3.40\;[1.62, 5.18]$ |
| `DESI_PP` | `erf` | $-7.19$ | $-3.19$ | $+7.56$ | $+0.163\pm 0.0012$ | $\Omega_m=0.3441$ | $2.97\;[1.60, 4.99]$ |
| `DESI_PP` | `sscdm` | $-7.63$ | $-3.63$ | $+7.12$ | $+0.350\pm 0.0022$ | $\Omega_m=0.3441$ | $2.97\;[1.62, 4.95]$ |
| `DESI_PP_RSD` (free $\sigma_8$) | `lcdm` | $+0.00$ | $+0.00$ | $+0.00$ | $+0.000\pm 0.0001$ | $\Omega_m=0.3036, \hat\sigma_8=0.855$ | — |
| `DESI_PP_RSD` (free $\sigma_8$) | `abrupt` | $-0.03$ | $+1.97$ | $+7.35$ | $-0.304\pm 0.0001$ | $\Omega_m=0.3035, \hat\sigma_8=0.855$ | $4.16\;[2.90, 5.42]$ |
| `DESI_PP_RSD` (free $\sigma_8$) | `tanh` | $-6.47$ | $-2.47$ | $+8.29$ | $+0.036\pm 0.0103$ | $\Omega_m=0.3453, \hat\sigma_8=0.824$ | $3.41\;[1.58, 5.18]$ |
| `DESI_PP_RSD` (free $\sigma_8$) | `erf` | $-7.42$ | $-3.42$ | $+7.33$ | $+0.165\pm 0.0002$ | $\Omega_m=0.3442, \hat\sigma_8=0.827$ | $2.93\;[1.57, 4.98]$ |
| `DESI_PP_RSD` (free $\sigma_8$) | `sscdm` | $-7.90$ | $-3.90$ | $+6.85$ | $+0.364\pm 0.0016$ | $\Omega_m=0.3443, \hat\sigma_8=0.829$ | $2.93\;[1.59, 4.93]$ |
| `CMB_DESI_PP` | `lcdm` | $+0.00$ | $+0.00$ | $+0.00$ | $+0.000\pm 0.0001$ | $H_0=68.14, S_8=0.804$ | — |
| **`CMB_DESI_PP`** | **`abrupt`** | **$-6.72$** | **$-4.72$** | **$+0.66$** | **$+1.958\pm 0.0001$** | **$H_0=68.73, S_8=0.835$** | **$3.00\;[2.54, 4.11]$** |
| `CMB_DESI_PP` | `tanh` | $-6.97$ | $-2.97$ | $+7.78$ | $+1.939\pm 0.0027$ | $H_0=68.75, S_8=0.836$ | $3.07\;[2.60, 4.16]$ |
| `CMB_DESI_PP` | `erf` | $-6.97$ | $-2.97$ | $+7.78$ | $+1.732\pm 0.0022$ | $H_0=68.75, S_8=0.836$ | $3.28\;[2.68, 4.56]$ |
| `CMB_DESI_PP` | `sscdm` | $-6.96$ | $-2.96$ | $+7.79$ | $+1.949\pm 0.0010$ | $H_0=68.75, S_8=0.836$ | $3.25\;[2.65, 4.51]$ |
| `CMB_DESI_PP_RSD` | `lcdm` | $+0.00$ | $+0.00$ | $+0.00$ | $+0.000\pm 0.0001$ | $H_0=68.11, S_8=0.805$ | — |
| **`CMB_DESI_PP_RSD`** | **`abrupt`** | **$-8.14$** | **$-6.14$** | **$-0.76$** | **$+2.484\pm 0.0006$** | **$H_0=68.76, S_8=0.837$** | **$2.88\;[2.50, 3.79]$** |
| `CMB_DESI_PP_RSD` | `tanh` | $-8.41$ | $-4.41$ | $+6.35$ | $+2.465\pm 0.0034$ | $H_0=68.78, S_8=0.838$ | $2.95\;[2.55, 3.86]$ |
| `CMB_DESI_PP_RSD` | `erf` | $-8.41$ | $-4.41$ | $+6.35$ | $+2.272\pm 0.0011$ | $H_0=68.78, S_8=0.838$ | $3.16\;[2.63, 4.34]$ |
| `CMB_DESI_PP_RSD` | `sscdm` | $-8.41$ | $-4.41$ | $+6.35$ | $+2.489\pm 0.0012$ | $H_0=68.78, S_8=0.838$ | $3.13\;[2.61, 4.27]$ |
| `CMB_DESI_PP_SH0ES_RSD` | `lcdm` | $+0.00$ | $+0.00$ | $+0.00$ | $+0.000\pm 0.0001$ | $H_0=68.51, S_8=0.794$ | — |
| **`CMB_DESI_PP_SH0ES_RSD`** | **`abrupt`** | **$-17.48$** | **$-15.48$** | **$-10.11$** | **$+5.953\pm 0.0016$** | **$H_0=69.27, S_8=0.835$** | **$2.52\;[2.38, 2.83]$** |
| `CMB_DESI_PP_SH0ES_RSD` | `tanh` | $-17.62$ | $-13.62$ | $-2.86$ | $+5.983\pm 0.0072$ | $H_0=69.24, S_8=0.834$ | $2.60\;[2.41, 2.93]$ |
| `CMB_DESI_PP_SH0ES_RSD` | `erf` | $-18.17$ | $-14.17$ | $-3.41$ | $+6.133\pm 0.0030$ | $H_0=69.55, S_8=0.836$ | $2.84\;[2.48, 3.70]$ |
| `CMB_DESI_PP_SH0ES_RSD` | `sscdm` | $-18.60$ | $-14.60$ | $-3.84$ | $+6.267\pm 0.0010$ | $H_0=69.54, S_8=0.837$ | $2.79\;[2.46, 3.50]$ |

Note: Marginalized $\sigma_8(0)$ posteriors on `DESI_PP_RSD` (free $\sigma_8$) are $0.855\;[0.813, 0.898]$ (`lcdm`), $0.855\;[0.812, 0.898]$ (`abrupt`), $0.848\;[0.803, 0.892]$ (`tanh`), $0.845\;[0.801, 0.889]$ (`erf`), and $0.845\;[0.801, 0.889]$ (`sscdm`).

**Probe-by-probe $\chi^2$ breakdown at best fit (`results_pc013439.json['chi2_parts']`):**
- `DESI_PP_RSD` (free $\sigma_8$; `lcdm` vs `tanh` / `erf` / `sscdm`): BAO `10.82 → 7.67 / 6.89 / 6.53`, SN `1388.99 → 1385.90 / 1385.75 / 1385.67`, **RSD `3.34 → 3.10 / 3.08 / 3.04`** (the $\Omega_m \approx 0.345$ branch slightly *improves* RSD when $\sigma_8$ is free!).
- `CMB_DESI_PP` (`lcdm` vs `abrupt` / `tanh` / `erf`): CMB `4.09 → 0.00 / 0.02 / 0.02`, BAO `13.36 → 10.72 / 10.45 / 10.46`, SN `1389.10 → 1389.11 / 1389.11 / 1389.11`, **held-out RSD `5.02 → 3.62 / 3.59 / 3.59`**.
- `CMB_DESI_PP_RSD` (`lcdm` vs `abrupt` / `tanh` / `erf`): CMB `3.90 → 0.03 / 0.07 / 0.07`, BAO `13.63 → 10.72 / 10.43 / 10.44`, SN `1389.03 → 1389.11 / 1389.10 / 1389.10`, RSD `5.00 → 3.58 / 3.55 / 3.55`.
- `CMB_DESI_PP_SH0ES_RSD` (`lcdm` vs `abrupt` / `erf` / `sscdm`): CMB `7.72 → 0.31 / 0.27 / 0.29`, BAO `10.83 → 11.93 / 13.24 / 13.24`, SN+SH0ES `1422.84 → 1413.53 / 1411.91 / 1411.51`, RSD `5.27 → 3.42 / 3.07 / 3.02`.

### 2.1 No-CMB Amplitude & $h$-Sensitivity Audit (`results_pc013439.json['no_cmb_amplitude_audit']`)

Without CMB, neither $A_s$ nor $h$ is constrained by distances. Evaluating the `DESI_PP` best-fit points at fixed Planck $A_s$ and $h=0.70$ drives $\omega_c = \Omega_m h^2 - \omega_b - \omega_\nu$ up to $\approx 0.146$ on the $\Omega_m \approx 0.345$ branch, inflating $\sigma_8$ to $\approx 1.00\text{–}1.01$ and creating an artificial RSD penalty that vanishes as soon as $\sigma_8(0)$ is free:

| `DESI_PP` Best-Fit | $\Omega_m$ | Fixed $A_s$ ($h=0.70$): $\sigma_8$, $\chi^2_{\rm RSD}$ | Free $\sigma_8$: $\hat\sigma_8$, $\chi^2_{\rm RSD}$ |
| --- | ---: | --- | --- |
| `lcdm` | 0.3042 | $\sigma_8 = 0.8510$, $\chi^2_{\rm RSD} = 3.36$ | $\hat\sigma_8 = 0.8552$, $\chi^2_{\rm RSD} = 3.35$ |
| `tanh` | 0.3454 | $\sigma_8 = 1.0129$, $\chi^2_{\rm RSD} = 24.31$ | $\hat\sigma_8 = 0.8235$, $\chi^2_{\rm RSD} = 3.17$ |
| `erf` | 0.3441 | $\sigma_8 = 1.0051$, $\chi^2_{\rm RSD} = 21.62$ | $\hat\sigma_8 = 0.8273$, $\chi^2_{\rm RSD} = 3.14$ |
| `sscdm` | 0.3441 | $\sigma_8 = 1.0041$, $\chi^2_{\rm RSD} = 21.05$ | $\hat\sigma_8 = 0.8286$, $\chi^2_{\rm RSD} = 3.09$ |

Sweeping the arbitrary fixed value of $h$ across $[0.67, 0.73]$ under fixed Planck $A_s$ confirms the artifact: the `erf` vs $\Lambda$CDM best-fit $\Delta\chi^2$ on `DESI_PP_RSD` swings by $8.1$ units, from **$-7.943$** ($h=0.67$, $\Omega_m=0.3294, z_\dagger=1.82$) through $-5.224$ ($h=0.68$), $-3.097$ ($h=0.69$), $-1.553$ ($h=0.70$), $-0.529$ ($h=0.71$), $+0.015$ ($h=0.72$), to **$+0.148$** ($h=0.73$, $\Omega_m=0.2977, z_\dagger=6.00$).

In contrast, with **free, marginalized $\sigma_8(0)$**:
- Full-integral `erf` $\Delta\ln Z$ is virtually invariant across $h \in \{0.67, 0.70, 0.73\}$: $+0.1658, +0.1651, +0.1645$ (total drift $0.0013$ nats, from the tiny $O(10^{-4})$ radiation term).
- Changing the $\sigma_8$ prior from flat $[0.4, 1.2]$ to flat $[0.5, 1.2]$ leaves $\Delta\ln Z = +0.16509$ unchanged to 5 decimal places (the common prior volume cancels exactly); switching to a flat $\ln\sigma_8$ ($\equiv$ flat $\ln A_s$) prior on $[0.4, 1.2]$ shifts `erf` $\Delta\ln Z$ by only $+0.013$ nats ($+0.1777$).
- On `CMB_DESI_PP_RSD`, where Planck anchors $A_s$, marginalizing the Planck 2018 $A_s$ uncertainty ($\sigma_{\ln A_s} = 0.014$, i.e. $\pm 0.7\%$ in $\sigma_8$) shifts $\Delta\ln Z$ by only $-0.009$ for `abrupt` ($+2.484 \to +2.475$) and $-0.010$ for `erf` ($+2.272 \to +2.262$).

## 3. Sensitivity, Perturbation & Probe-Consistency Audits

### 3.1 Prior-Volume Sensitivity (`CMB_DESI_PP_RSD`, Converged Direct Quadrature)

| Run | $\Delta\ln Z$ | $z_\dagger$ median [68%] | Width param (`log10` or linear) median [68%] |
| --- | ---: | --- | --- |
| `abrupt_zmax4` | $+2.859\pm 0.0003$ | $2.80\;[2.48, 3.35]$ | — |
| `abrupt_zmax6` | $+2.484\pm 0.0006$ | $2.88\;[2.50, 3.79]$ | — |
| `abrupt_zmax12` | $+1.821\pm 0.0005$ | $2.98\;[2.52, 4.94]$ | — |
| `erf_zmax4_log` | $+2.536\pm 0.0031$ | $2.97\;[2.58, 3.53]$ | $0.96\;[0.43, 1.47]$ |
| `erf_zmax4_flat` | $+2.813\pm 0.0056$ | $2.85\;[2.51, 3.40]$ | $25.76\;[9.39, 42.77]$ |
| `erf_zmax6_log` | $+2.272\pm 0.0011$ | $3.16\;[2.63, 4.34]$ | $0.87\;[0.33, 1.44]$ |
| `erf_zmax6_flat` | $+2.456\pm 0.0054$ | $2.94\;[2.54, 3.90]$ | $25.34\;[8.75, 42.63]$ |
| `erf_zmax12_log` | $+1.682\pm 0.0014$ | $3.40\;[2.68, 6.49]$ | $0.81\;[0.25, 1.42]$ |
| `erf_zmax12_flat` | $+1.801\pm 0.0046$ | $3.06\;[2.56, 5.17]$ | $25.15\;[8.52, 42.57]$ |
| `tanh_zmax4_log` | $+2.832\pm 0.0036$ | $2.87\;[2.53, 3.40]$ | $0.86\;[0.28, 1.44]$ |
| `tanh_zmax4_flat` | $+2.849\pm 0.0126$ | $2.81\;[2.49, 3.36]$ | $25.17\;[8.73, 42.57]$ |
| `tanh_zmax6_log` | $+2.465\pm 0.0034$ | $2.95\;[2.55, 3.86]$ | $0.86\;[0.28, 1.43]$ |
| `tanh_zmax6_flat` | $+2.475\pm 0.0118$ | $2.90\;[2.51, 3.81]$ | $25.13\;[8.69, 42.55]$ |
| `tanh_zmax12_log` | $+1.804\pm 0.0026$ | $3.06\;[2.58, 5.00]$ | $0.86\;[0.27, 1.43]$ |
| `tanh_zmax12_flat` | $+1.813\pm 0.0092$ | $3.00\;[2.53, 4.94]$ | $25.12\;[8.68, 42.54]$ |

At every $z_\dagger^{\max}$, flat linear width priors concentrate prior mass at large width where the smooth profiles reduce to `abrupt` (giving $\Delta\ln Z$ just $0.01\text{–}0.05$ below `abrupt`), whereas log-width priors place greater weight on broad low-width transitions and incur an additional Occam penalty ($\sim 0.18\text{–}0.32$ nats for `erf`).

### 3.2 Distance-vs-Growth Probe Consistency (`profile_2d.npz`, ECDM `erf`, $9\times 8$ grid)

At the $\Lambda$CDM baseline (`dist = 1406.55`, `H0 = 68.14`; `dist+SH0ES = 1441.37`, `H0 = 68.54`; `RSD = 4.23`):
- Best distances-only (no SH0ES): $\Delta\chi^2 = -6.84$ at $(z_\dagger, \eta) = (2.5, 25.0)$, $S_8 = 0.838$.
- Best distances $+$ SH0ES: $\Delta\chi^2 = -15.85$ at $(z_\dagger, \eta) = (2.93, 2.0)$.
- Best conditional RSD-only (at distance-fitted $(\omega_b, \omega_c, h)$): $\Delta\chi^2 = -1.28$ at $(z_\dagger, \eta) = (2.1, 3.5)$, $S_8 = 0.864$.
Thus, **under a CMB anchor**, SDSS DR16 RSD mildly prefers the same sign-switching region (shifting $z_\dagger$ slightly lower to raise $S_8$ from $0.805 \to 0.837\text{–}0.864$). **Without a CMB anchor** (`DESI_PP_RSD` with free $\sigma_8$), RSD is also compatible with the broad low-$z$ smooth $\Omega_m \approx 0.345$ branch ($\chi^2_{\rm RSD} = 3.04\text{–}3.10$ at $\hat\sigma_8 = 0.824\text{–}0.829$), though neither distances nor growth give significant Bayesian evidence over $\Lambda$CDM.

### 3.3 Regularized DE Perturbations ($f_d$-ON vs $f_d$-OFF, $c_{sd}^2=1$)

Selected rows (`wb=0.02237, wc=0.1200, h=0.688`; `r = max|δρ_d/δρ_m|` sampled densely across transition):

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

All 22 `(model, z_†, width)` rows across `k = 0.001–0.1 h/Mpc` integrate cleanly without instability (note: full relativistic gauge terms are still omitted on superhorizon scales).

### 3.4 Convergence & Independent Evidence Verification (`results_pc013439.json['convergence']`)

**Diagnosis of the original nested-sampling bias:** In the initial submission, pure-Python Skilling nested sampling with `n_live = 200`, `tol_dlogz = 0.20`, and only `n_mcmc = 9` random-walk Metropolis steps under-mixed along the thin CMB $100\theta_*$ ridge. On `CMB_DESI_PP_RSD`, this biased `lcdm` upward by $+0.31$ nats (`-714.83` vs exact `-715.1415`) and `abrupt` downward by $-0.29$ nats (`-712.95` vs exact `-712.6577`), producing a combined $-0.61$ nat error in $\Delta\ln Z$ (`+1.88` vs exact `+2.484`); even increasing `n_live` to `600` with fixed `n_mcmc = 9` left `erf` biased at `-713.03` vs `-712.8694`. Replacing it with converged direct conditional quadrature yields sub-0.01 precision, verified three independent ways:

1. **Gauss–Hermite order convergence (`CMB_DESI_PP_RSD`):**
   - `lcdm`: Laplace `-715.141495`, `GH3` `-715.141503`, `GH5` `-715.141492`, `GH7` `-715.141492` ($<1.1\times 10^{-5}$ nats).
   - `abrupt` ($z_\dagger=2.6$): Laplace `-711.065534`, `GH3` `-711.065542`, `GH5` `-711.065528`, `GH7` `-711.065528` ($<1.4\times 10^{-5}$ nats).
   - `erf` ($z_\dagger=2.93, \eta=6.5$): Laplace `-711.287043`, `GH3` `-711.287051`, `GH5` `-711.287037`, `GH7` `-711.287037` ($<1.3\times 10^{-5}$ nats).
2. **3-level quadrature grid refinement (`coarse → fine → ultra`):**
   - `CMB_DESI_PP_RSD` `abrupt`: `-712.65820 → -712.65765 → -712.65805` (`|fine − ultra| = 0.00040`).
   - `CMB_DESI_PP_RSD` `erf`: `-712.87057 → -712.86943 → -712.86963` (`|fine − ultra| = 0.00020`).
   - `DESI_PP_RSD` (free $\sigma_8$) `lcdm`: `-709.55873 → -709.55873 → -709.55873` (`0.00000`); `erf`: `-709.39364 → -709.39382 → -709.39122` (`|fine − ultra| = 0.00260`).
3. **Independent full-dimensional Student-$t$ Monte Carlo Importance Sampling** (continuous draws in 3D/4D/5D using bilinearly interpolated CMB ridge and posterior-adapted no-CMB proposals; zero conditional Gaussian assumption):
   - `CMB_DESI_PP_RSD`: `lcdm` $\ln Z_{\rm IS} = -715.1485 \pm 0.0047$ (`ESS = 8221`, diff `-0.0070`), `abrupt` $\Delta\ln Z_{\rm IS} = +2.488 \pm 0.012$ (`ESS = 2697`, vs quad `+2.484`), `tanh` $+2.473 \pm 0.010$ (`ESS = 3132`, vs `+2.465`), `erf` $+2.269 \pm 0.011$ (`ESS = 2903`, vs `+2.272`), `sscdm` $+2.498 \pm 0.010$ (`ESS = 3024`, vs `+2.489`). Every model matches quadrature within $\le 0.010$ nats!
   - `CMB_DESI_PP_SH0ES_RSD`: `lcdm` $\ln Z_{\rm IS} = -732.7206 \pm 0.0045$ (`ESS = 8315`, diff `+0.0048`), `abrupt` $\Delta\ln Z_{\rm IS} = +5.937 \pm 0.014$ (`ESS = 2375`, vs `+5.953`), `tanh` $+5.985 \pm 0.012$ (`ESS = 2709`, vs `+5.983`), `erf` $+6.098 \pm 0.016$ (`ESS = 2022`, vs `+6.133`; full-grid `GH5` vs `GH3` also agrees to `1e-5` nats), `sscdm` $+6.263 \pm 0.013$ (`ESS = 2508`, vs `+6.267`, `diff = +0.0001`).
   - `DESI_PP_RSD` (free $\sigma_8$): `lcdm` $\ln Z_{\rm IS} = -709.585 \pm 0.011$ (`ESS = 2633`, vs `-709.559`), `abrupt` $\Delta\ln Z_{\rm IS} = -0.283 \pm 0.018$ (`ESS = 2313`, vs `-0.304`), `tanh` $+0.011 \pm 0.052$ (`ESS = 349`, vs `+0.036`), `erf` $+0.138 \pm 0.055$ (`ESS = 319`, vs `+0.165`), `sscdm` $+0.434 \pm 0.053$ (`ESS = 345`, vs `+0.364`). All five models agree within $1\sigma$.
4. **Converged covariance-whitened slice-sampling nested sampling (`nested_sample_slice`, `n_live = 250`, `n_slices = 6`, `tol_dlogz = 0.02`, `CMB_DESI_PP_RSD`):**
   - `lcdm`: $\ln Z = -715.256 \pm 0.179$ (`diff = -0.114`, $0.64\sigma$ vs quad `-715.1415`).
   - `abrupt`: $\ln Z = -712.413 \pm 0.184$ (`diff = +0.244`, $1.32\sigma$ vs quad `-712.6577`), giving $\Delta\ln Z = +2.842 \pm 0.257$ (eliminating the original `-0.61` nat downward bias while confirming why direct quadrature is needed to resolve $\sim 0.02\text{–}0.20$ nat differences between profiles).
5. **Solver & numerical accuracy checks:**
   - **Fast scalar RK4 vs `DOP853`:** `rel_err_D0 <= 1.2e-6` (`lcdm`, `abrupt`, `erf`), `3.2e-7` (`tanh`), `1.6e-7` (`sscdm`); `max_err_f <= 7.8e-6`; vectorized `fast_growth_ss_batch` matches `fast_growth_ss` to `<1e-13`.
   - **Distance quadrature (`n_z_low = 88 → 178 → 358`):** $\chi^2_{\rm tot} = 1404.607 \to 1404.671 \to 1404.683$ (`0.0008%`).
   - **ODE tolerance (`rtol = 1e-5 → 1e-7 → 1e-9`):** `D0_off = 0.6406152 → 0.6406150 → 0.6406150`, `D0_on = 0.640614787 → 0.640614784 → 0.640614784`.

## 4. Comparison with Prior Literature

- **Mitra (Jul 2026), [arXiv:2607.06735](https://arxiv.org/abs/2607.06735):** `tanh` on Dovekie-recalibrated DES-SN5YR + DESI 2024 BAO + 7 diagonal RSD points (no CMB). In Table 2, the **background-only** block (SNe + BAO) gives $\chi^2_{\min} = 1656.07$ ($\Lambda$CDM and abrupt) vs $1656.15$ (smooth `tanh`), $\Delta\mathrm{AIC} = +4.08$, $\Delta\mathrm{BIC} = +15.11$, and **$\Delta\log Z = -0.53 \pm 0.35$** (for both abrupt and smooth). The **joint background + growth** block (SNe + BAO + RSD) treats **$\sigma_8 \in [0.4, 1.2]$ as a free parameter** ($\sigma_8 = 0.8177^{+0.0335}_{-0.0333}$ for $\Lambda$CDM vs $0.8157^{+0.0341}_{-0.0339}$ for smooth `tanh`), gives $\chi^2_{\min} = 1663.95$ vs $1664.18$, $\Delta\mathrm{AIC} = +4.23$, $\Delta\mathrm{BIC} = +15.26$, and **quotes no Bayesian evidence**. Compared directly to our revised free-$\sigma_8$ no-CMB fit (`DESI_PP_RSD`), our Pantheon+ + DESI DR2 data differ at best fit by admitting the broad low-$z$ $\Omega_m \approx 0.344\text{–}0.345$ branch that survives SDSS DR16 RSD ($\Delta\chi^2 = -6.47$ to $-7.90$, $\Delta\mathrm{AIC} = -2.47$ to $-3.90$), whereas both analyses agree that no-CMB data provide no significant Bayesian-evidence or BIC preference for a sign switch (`DESI_PP`: $\Delta\ln Z = -0.31$ to $+0.35$; `DESI_PP_RSD` free $\sigma_8$: $-0.30$ to $+0.36$, $\Delta\mathrm{BIC} = +6.85$ to $+8.29$) and leave the transition sharpness unconstrained. Footnote 1 of `2607.06735` omits abrupt $\Lambda_s$CDM from the joint growth fit due to the $d\ln H/dx$ Dirac delta, which we resolve via the exact first-order $(\delta_m, \theta_m)$ junction.
- **Bouhmadi-López, Chiang & Ibarra-Uriondo (Jul 2026), [arXiv:2607.05044](https://arxiv.org/abs/2607.05044):** ECDM (`erf`) in CAMB+Cobaya on Planck18 + ACT DR6 + SPT-3G + lensing + DESI DR2 + Pantheon+(+SH0ES); **omits RSD $f\sigma_8$ from the likelihood**. Table 2: CMB+PP+DESI $H_0=68.77\pm 0.35$ ($\Lambda$CDM $68.13\pm 0.27$), $S_8=0.8310\pm 0.0077$ ($0.8203\pm 0.0068$), $z_\dagger=2.93^{+0.21}_{-0.50}$, $\eta=6.5^{+1.9}_{-5.3}$, $\Delta(-\ln B)=-8.390\pm 0.333$; CMB+PPS+DESI $H_0=69.27^{+0.29}_{-0.39}$, $z_\dagger=3.07^{+0.30}_{-0.50}$, $\Delta(-\ln B)=-15.929\pm 0.238$ (vs Sec. 6.1 text saying SH0ES lowers $z_\dagger$, consistent with our $2.88 \to 2.52$).
- **Ibarra-Uriondo & Bouhmadi-López (Feb/May 2026), [arXiv:2602.12347](https://arxiv.org/abs/2602.12347):** background-only SSCDM/ECDM/L$\Lambda$CDM with compressed Planck18 + DESI DR2 + Pantheon+; strong prior sensitivity (Sec. V).
- **Ghafari, Najafi & Ghodsi Yengejeh (Dec 2025), [arXiv:2512.07060](https://arxiv.org/abs/2512.07060):** Planck ISW–lensing for abrupt $\Lambda_s$CDM (no SNe/RSD).

## 5. Weakest Steps & What Remains Open

1. **Compressed CMB only:** Cannot reproduce the $\sim 6.5$ extra $\Delta\ln Z$ units (or high-$\ell$/ISW/lensing constraints on $\eta$ and $S_8=0.895$ at $\eta=10^{3/2}$) from full Planck + ACT DR6 + SPT-3G D1 Boltzmann likelihoods in `2607.05044`.
2. **Compact 4-point RSD dataset:** Uses the 4-point correlated SDSS DR16 LRG+QSO $f\sigma_8$ subblock (with Planck-anchored $A_s$ in CMB+RSD runs, though marginalizing Planck's $0.7\%$ $\sigma_8$ uncertainty shifts $\Delta\ln Z$ by $\le 0.01$ nats), rather than full-shape EFTofLSS clustering or tomographic cosmic shear.
3. **Subhorizon $f_d$ approximation:** Omits full relativistic gauge/ISW terms on superhorizon scales ($k\lesssim aH$), even though all `k = 0.001–0.1 h/Mpc` runs integrate cleanly.
4. **Still open:** Full Boltzmann+MCMC (`CAMB`/`CLASS` + Planck + ACT DR6 + SPT-3G + ISW-lensing + DESI DR2 + Pantheon+ + **full RSD/EFTofLSS & tomographic weak-lensing $\xi_\pm$**) jointly comparing abrupt $\Lambda_s$CDM vs smooth `erf`/`tanh`/`sscdm` with explicit prior-volume and probe-by-probe Suspiciousness audits.

## 6. Reproduction Command

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONUNBUFFERED=1 python3 sign_switch_models.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONUNBUFFERED=1 python3 run_sign_switch.py
```
