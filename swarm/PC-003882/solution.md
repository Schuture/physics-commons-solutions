# PC-003882: Temperature Dependence of the Equilibrium Net Radiative Feedback

## 1. Summary and Headline Quantitative Bounds

**Sign convention.** Following the problem statement, $\alpha(T) = dF_{\text{net}}/dT$ ($\text{W m}^{-2}\text{ K}^{-1}$) is negative for a stable climate, and its temperature derivative is $\gamma = d\alpha/dT$ ($\text{W m}^{-2}\text{ K}^{-2}$), so $\gamma > 0$ means weaker damping (higher climate sensitivity) at warmer global-mean surface temperature $T$. (Marvel & Webb 2025, *ESD* 16, 317–332, and Cooper et al. 2024, *Sci. Adv.* 10, eadk9461, write $\lambda$ for $\alpha$; Marvel & Webb 2025 write $\alpha$ for $\gamma$.)

**Core finding (`partial`).** Separating state-dependent radiative forcing non-logarithmicity (He et al. 2023; Byrne & Goldblatt 2014 as interpolated in Eisenman & Armour 2024) and transient/spatial warming-pattern effects (Geoffroy et al. 2013 two-layer efficacy; Cooper et al. 2024 LGM SST/SIC patterns; Marvel & Webb 2025 historical pattern effect) substantially reduces—and in several regimes flips the sign of—the apparent temperature dependence $\gamma$ inferred under pure logarithmic $\text{CO}_2$ forcing:

1. **Analytical forcing-bias term:** Ignoring non-logarithmic $\text{CO}_2$ forcing that grows by a fraction $\beta_F$ per doubling produces a spurious positive differential slope near preindustrial ($\alpha_0 = -1.25\text{ W m}^{-2}\text{ K}^{-1}$, $\text{ECS}_{\text{local}} = 3.2\text{ K}$; secant/effective bias is $0.5\times$ this) of
   $$\Delta\gamma_{\text{bias}} = \frac{|\alpha_0|\ln(1+\beta_F)}{\text{ECS}_{\text{local}}} = +0.0144\ (\beta_F=0.0376,\text{ BG14 effective}),\quad +0.0443\ (\beta_F=0.12,\text{ He23 76.3\% prop.}),\quad +0.0546\text{ to }+0.0712\text{ W m}^{-2}\text{ K}^{-2}\ (\beta_F=0.15\text{–}0.20).$$
   For He et al. (2023)'s amplification range, this differential forcing-side bias alone is ~55–71% of the canonical WCRP20/Sherwood et al. (2020) prior mean $\gamma \sim \mathcal{N}(+0.1, 0.1^2)$ (quoted in Marvel & Webb 2025); at EA24's stiffer preindustrial state ($\alpha_0 = -1.6336\text{ W m}^{-2}\text{ K}^{-1}$, $\text{ECS}_{\text{local}} = 2.5705\text{ K}$), it reaches $+0.0888$ to $+0.1159\text{ W m}^{-2}\text{ K}^{-2}$ ($+0.1025$ at $\beta_F=0.175$).
2. **Global-linear Bayesian bound (exact errors-in-variables Gauss–Hermite marginalization, verified against 4-chain MCMC to $\le 0.0003$):**
   - Historical + LGM energy balance **alone** cannot constrain $\gamma$ independently of the prior (`M2` Hist+pat, LGM log: median $+0.0986\ [-0.0515,+0.2506]$ under $\mathcal{N}(0.1,0.1^2)$ vs $+0.0152\ [-0.1342,+0.1656]$ under $\mathcal{N}(0,0.1^2)$ and $+0.0918\ [-0.2657,+0.4217]$ under $U[-0.5,0.5]$).
   - Adding fixed-boundary **DeepMIP Early Eocene within-model pairs** (4 models, excluding CESM1.2 $\times 6\to\times 9$; weak prior $\mathcal{N}(0,0.2^2)$) shrinks the 90% CI width by ~7× and collapses prior sensitivity:
     - Pure logarithmic forcing (`M6`): $\gamma = +0.0284\ [-0.0025,+0.0595]\text{ W m}^{-2}\text{ K}^{-2}$ ($P(\gamma>0)=0.9345$).
     - He et al. (2023) $\beta_F=0.12$ (`M4b`, 76.3% propagation): $\gamma = +0.0102\ [-0.0220,+0.0427]$ ($P>0=0.6994$).
     - He et al. (2023) $\beta_F=0.175$, no LGM pattern adjustment (`M4`): $\gamma = +0.0023\ [-0.0313,+0.0362]$ ($P>0=0.5452$; across all 5 priors median $+0.0020$ to $+0.0063$).
     - He et al. (2023) $\beta_F=0.175$ + Cooper et al. (2024) $\Delta\lambda=\mathcal{N}(-0.37,0.23^2)$ treated as upper-bound pattern removal (`M5`): $\gamma = +0.0067\ [-0.0272,+0.0409]$ ($P>0=0.6279$; across all 5 priors median $+0.0058$ to $+0.0107$).
     - **Single-transition sensitivity:** Including **CESM1.2 $\times 6\to\times 9$** ($s_{\text{dbl}}=9.7\text{ K}$) shifts `M4c` and `M5c` to $+0.0264\ [+0.0013,+0.0515]$ ($P>0=0.9587$) and $+0.0291\ [+0.0039,+0.0543]$ ($P>0=0.9718$), demonstrating that this single extreme warm transition controls whether global linear $\gamma > 0$ at 95% confidence.
3. **Asymmetric (cold vs warm) regime structure:** A single global-linear $\gamma$ masks opposite-signed cold and warm curvatures seen in CESM2 (Eisenman & Armour 2024, EA24). In our 3D piecewise-linear Bayesian check ($\mathcal{N}(0,0.2^2)$ priors, excl. CESM1.2 $\times 6\to\times 9$), warm-side $\gamma_{\text{warm}}$ is tightly bounded near zero ($-0.0010\ [-0.0382,+0.0366]$ for `M4`; $+0.0007\ [-0.0368,+0.0380]$ for `M5`), whereas cold-side $\gamma_{\text{cold}}$ remains poorly constrained by energy balance alone ($+0.0632\ [-0.1434,+0.2717]$ for `M4`; $+0.1136\ [-0.0990,+0.3018]$ for `M5`). On EA24's CESM2 continuum itself, He23 forcing tilts $\gamma$ sharply negative on $[-6,0)\text{ K}$ (from $+0.0072$ pure-log and $-0.0211$ raw BG14 to $-0.0876$ to $-0.1299$) while moderating warm-side $[0,+6)\text{ K}$ destabilization (from $+0.1938$ pure-log and $+0.1751$ raw BG14 to $+0.1406$ to $+0.1041$; dominated by `CLD+res`), and flips the CESM2 $\alpha_{+3\text{K}}-\alpha_{-6\text{K}}$ difference from $+0.7261$ (pure-log) / $+0.4694$ (raw BG14) to $-0.0942\ (\beta=0.12)$ through $-0.5070\ (\beta=0.20)\text{ W m}^{-2}\text{ K}^{-1}$.
4. **Why verdict is `partial`:** We do **not** claim a definitive equilibrium value of $\gamma(T)$ across Earth's climate continuum, because (i) He et al. (2023)'s $\beta_F$ is diagnosed from transient CMIP5/6 $1\text{pctCO}_2$ base states (modern to $4\times\text{CO}_2$), not equilibrated Snowball/LGM/Eocene atmospheres; (ii) Cooper et al. (2024)'s published $\Delta\lambda=\mathcal{N}(-0.37,0.23^2)$ mixes pattern and background-$T$ effects (their pattern-only CAM4/5/6 runs show $\Delta\lambda_{\text{PatternOnly}}<0$ dominates $\Delta\lambda_T>0$, but Table S3 values are absent from the open PMC HTML); (iii) EA24 is a single transient model using fixed CAM5 radiative kernels; and (iv) fixed-boundary multi-$\text{CO}_2$ DeepMIP pairs span only 4 models ($n=9\text{–}10$ transitions) with assumed $F_{2\times}(280)=4.0\text{ W m}^{-2}$ and $\pm 15\%$ fractional step uncertainty.

---

## 2. Analytical Forcing-Bias Identity

Define $\text{CO}_2$ radiative forcing with base-state doubling amplification $\beta_F$ per doubling as
$$F(C) = F_{2\times}(C_0)\,\frac{\exp(b\,u) - 1}{b}, \qquad u = \log_2(C/C_0), \quad b = \ln(1+\beta_F),$$
which reduces smoothly to $F_{2\times}(C_0)\,u$ as $\beta_F\to 0$ and satisfies $dF/du = F_{2\times}(C_0)(1+\beta_F)^u$. Because $u$ changes by $1$ per $\text{CO}_2$ doubling, $dT/du|_{u=0} = \text{ECS}_{\text{local}}$ (no $\ln 2$ factor). Near $C = C_0$, when true forcing obeys $F(C)$ while an analyst assumes pure logarithmic forcing $F_{\log}(C) = F_{2\times}(C_0)\,u$, the apparent differential feedback $\alpha_{\text{app}} = \alpha_{\text{true}}\,(dF_{\log}/dF) = \alpha_{\text{true}}\,e^{-bu}$ acquires a spurious slope
$$\Delta\gamma_{\text{bias}} = \left.\frac{d\alpha_{\text{app}}}{dT}\right|_{C_0} = \frac{|\alpha_0|\ln(1+\beta_F)}{\text{ECS}_{\text{local}}}$$
(the corresponding secant/effective bias is $\tfrac{1}{2}\,\Delta\gamma_{\text{bias}}$; verified by centered finite differences to $<10^{-5}$ for both differential and secant forms).

Evaluated at $\alpha_0 = -1.25\text{ W m}^{-2}\text{ K}^{-1}$, $\text{ECS}_{\text{local}} = 3.2\text{ K}$ (`forcing_bias_analytic_a0m1p25_ecs3p2`) and at EA24's stiffer preindustrial state $\alpha_0 = -1.6336\text{ W m}^{-2}\text{ K}^{-1}$, $\text{ECS}_{\text{local}} = F_{2\times,\text{PI}}/|\lambda_{\text{PI}}| = 2.5705\text{ K}$ (`forcing_bias_analytic_ea24_pi`) in [results_summary.json](file://results_summary.json):

| $\beta_F$ per doubling | Basis | $\Delta\gamma_{\text{bias}}$ ($\alpha_0=-1.25, \text{ECS}=3.2$) | $\Delta\gamma_{\text{bias}}$ (EA24 PI: $-1.6336, 2.5705$) |
|---:|---|---:|---:|
| 0.0000 | Pure logarithmic $\text{CO}_2$ forcing | 0.0000 | 0.0000 |
| 0.0376 | Fit to EA24's BG14 fixed-profile table (`u ∈ [-2, 4]`, RMSE $0.0453\text{ W m}^{-2}$) | +0.0144 | +0.0235 |
| 0.0500 | Approximate rounded BG14 slope | +0.0191 | +0.0310 |
| 0.1000 | Intermediate non-log sensitivity | +0.0372 | +0.0606 |
| 0.1200 | He23 76.3% propagation (`0.29/0.38 × 0.16`, see note below) | +0.0443 | +0.0720 |
| 0.1500 | He23 lower bound (`ΔT_2x` +15%/doubling) | +0.0546 | +0.0888 |
| 0.1750 | He23 midpoint | +0.0630 | +0.1025 |
| 0.2000 | He23 upper bound (`ΔT_2x` +20%/doubling) | +0.0712 | +0.1159 |
| 0.2500 | Raw He23 `IRF_2x` rate (~25%/doubling) | +0.0872 | +0.1418 |

**Propagation note from opened He et al. (2023) preprint:** He et al. report that $\text{IRF}_{2\times\text{CO}_2}$ increases by `24%` (first doubling) and `29%` (second doubling) (`~25%` per doubling overall) and accounts for roughly two-thirds of total RF, stating directly that `ΔT_2xCO2` increases by `~15–20%` per doubling from IRF alone. In the separate preindustrial-vs-AMIP comparison, a $+0.38\text{ W m}^{-2}$ IRF increase yields a $+0.29\text{ W m}^{-2}$ total RF increase ($0.29/0.38 = 76.3\%$), motivating our lower sensitivity $\beta_F = 0.12$ ($0.763 \times 0.16 \approx 0.122$).

---

## 3. Re-analysis of the CESM2 Continuum (Eisenman & Armour 2024)

We analyze the published source data of Eisenman & Armour (2024, *Nat. Commun.*, `10.1038/s41467-024-50406-w`): [fig1c.txt](file://data/fig1c.txt), [fig1w.txt](file://data/fig1w.txt), [fig2.txt](file://data/fig2.txt), and [fig3.txt](file://data/fig3.txt) (793 annual points; $T = -25.807$ to $+32.934\,^\circ\text{C}$, $\Delta T = -40.86$ to $+17.88\text{ K}$ relative to $T_0 = 15.0523\,^\circ\text{C}$, $F_0 = 0.0543\text{ W m}^{-2}$, $C_0 = 284.7\text{ ppm}$). EA24 Methods state that $F_{\text{GHG}}$ is obtained by cubic interpolation of the `"GAM"` column of `text03.txt` from Byrne & Goldblatt (2014; primary paper not opened here).

- **Exact reproduction check:** Porting EA24's total-least-squares (TLS) differential feedback (`compute_feedbacks_EA24.m`, half-window $3\text{ K}$) reproduces `fig2.txt`'s published $\lambda^{\text{diff}}$ to median absolute difference $2.01\times 10^{-5}\text{ W m}^{-2}\text{ K}^{-1}$ (max $9.19\times 10^{-3}\text{ W m}^{-2}\text{ K}^{-1}$). The preindustrial forcing slope is $F_{2\times,\text{PI}} = 4.1992\text{ W m}^{-2}$ and $\lambda_{\text{PI}} = -1.6336\text{ W m}^{-2}\text{ K}^{-1}$.
- **File-header column discrepancy in `fig3.txt`:** The header comment lists `Ldiff = m(:,8:13)` and labels the 6th column `c + res`. Numerical closure checks against `fig2.txt` show instead that 0-indexed **col 11** (`Ldiff(:,5)`) closes total $\lambda^{\text{diff}}$ to median $0.0131\text{ W m}^{-2}\text{ K}^{-1}$ (and col 5 closes $\lambda^{\text{eff}}$ to $3.9\times 10^{-5}$), versus col 12 ($0.2871$ / $0.2177$) and col 11+12 ($0.1925$ / $0.1393$). Accordingly, we label col 11 as `CLD+res` and report col 12 separately as `col12_unsummed` (EA24's Methods note that `F_c` includes `F_res`, consistent with col 11 = `CLD+res` and col 12 possibly being the unsummed/adjusted column).

### 3.1 Regime-by-Regime $\alpha(T)$ and Local $\gamma = d\alpha/dT$ (and Component Means)

Format: mean $\alpha$ (local linear slope $\gamma$), in $\text{W m}^{-2}\text{ K}^{-1}$ ($\text{W m}^{-2}\text{ K}^{-2}$). Component means use raw BG14 forcing from `fig3.txt`.

| $\Delta T$ bin (K) | $n$ | Pure log ($\beta=0$) | Raw BG14 | He23 ($\beta=0.12$) | He23 ($\beta=0.175$) | PL | LR | WV | ALB | CLD+res (c11) | col12 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `[-15,-10)` | 78 | $-0.7669\ (-0.2049)$ | $-0.4741\ (-0.1816)$ | $-0.2626\ (-0.1322)$ | $-0.1266\ (-0.1098)$ | $-3.1788$ | $+0.3149$ | $+1.2053$ | $+0.8125$ | $+0.4006$ | $-0.2661$ |
| `[-10,-6)` | 121 | $-1.6114\ (-0.1321)$ | $-1.3223\ (-0.1609)$ | $-0.9241\ (-0.1441)$ | $-0.7173\ (-0.1414)$ | $-3.2075$ | $-0.0557$ | $+1.3999$ | $+0.5871$ | $-0.0278$ | $-0.3449$ |
| `[-6,-3)` | 106 | $-1.7762\ (+0.0053)$ | $-1.6111\ (-0.0301)$ | $-1.2737\ (-0.0781)$ | $-1.1033\ (-0.0997)$ | $-3.2022$ | $-0.3523$ | $+1.5164$ | $+0.5056$ | $-0.0686$ | $-0.2872$ |
| `[-3,+0)` | 127 | $-1.7817\ (+0.0727)$ | $-1.7061\ (+0.0457)$ | $-1.5833\ (-0.0427)$ | $-1.5100\ (-0.0859)$ | $-3.2155$ | $-0.8174$ | $+1.7845$ | $+0.5572$ | $-0.0016$ | $-0.1096$ |
| `[+0,+3)` | 87 | $-1.3817\ (+0.2390)$ | $-1.3777\ (+0.2119)$ | $-1.4652\ (+0.1475)$ | $-1.5065\ (+0.1076)$ | $-3.2337$ | $-0.8445$ | $+1.8287$ | $+0.5380$ | $+0.3624$ | $+0.0130$ |
| `[+3,+6)` | 59 | $-0.8149\ (+0.1415)$ | $-0.8655\ (+0.1336)$ | $-1.0514\ (+0.1303)$ | $-1.1653\ (+0.1226)$ | $-3.2462$ | $-0.6881$ | $+1.8195$ | $+0.4784$ | $+0.7908$ | $+0.0717$ |
| `[+6,+10)` | 50 | $-0.5612\ (+0.0176)$ | $-0.6316\ (+0.0125)$ | $-0.8167\ (+0.0109)$ | $-0.9486\ (+0.0054)$ | $-3.2482$ | $-0.5877$ | $+1.8047$ | $+0.3070$ | $+1.1000$ | $+0.1921$ |
| `[+10,+15)` | 53 | $-0.4841\ (+0.0409)$ | $-0.5739\ (+0.0381)$ | $-0.7712\ (+0.0373)$ | $-0.9283\ (+0.0336)$ | $-3.2748$ | $-0.6467$ | $+1.9696$ | $+0.1079$ | $+1.2738$ | $+0.3339$ |

The warm-side destabilization is driven overwhelmingly by `CLD+res` (col 11), which surges from $-0.0016$ in `[-3,0)` to $+1.2738\text{ W m}^{-2}\text{ K}^{-1}$ in `[+10,+15)`, while the non-cloud sum `PL+LR+WV+ALB` actually becomes *more* stabilizing ($-1.6912 \to -1.8440$). The cold-side destabilization below $-6\text{ K}$ is driven by rising lapse-rate ($-0.8174 \to +0.3149$) and surface-albedo ($+0.5056 \to +0.8125$) feedbacks, partly offset by weaker water-vapor feedback ($+1.7845 \to +1.2053$).

### 3.2 Broad Slopes, LGM-vs-$2\times\text{CO}_2$ Sign Flip, and Transient Pattern-Effect Check

| Window | Pure log | Raw BG14 | He23 ($\beta=0.12$) | He23 ($\beta=0.15$) | He23 ($\beta=0.175$) | He23 ($\beta=0.20$) | Raw `CLD+res` | Raw `LR+WV` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `[-6, 0)` | $+0.0072$ | $-0.0211$ | $-0.0876$ | $-0.1050$ | $-0.1180$ | $-0.1299$ | $+0.0263$ | $-0.0567$ |
| `[-10, 0)` | $-0.0269$ | $-0.0587$ | $-0.0987$ | $-0.1102$ | $-0.1184$ | $-0.1255$ | $+0.0027$ | $-0.0558$ |
| `[0, +6)` | $+0.1938$ | $+0.1751$ | $+0.1406$ | $+0.1270$ | $+0.1156$ | $+0.1041$ | $+0.1458$ | $+0.0520$ |
| `[0, +15)` | $+0.0835$ | $+0.0750$ | $+0.0652$ | $+0.0596$ | $+0.0547$ | $+0.0495$ | $+0.0841$ | $+0.0313$ |
| `[-6, +3)` | $+0.0643$ | $+0.0367$ | $-0.0342$ | $-0.0540$ | $-0.0693$ | $-0.0838$ | $+0.0702$ | $-0.0311$ |

- **LGM-like ($\Delta T\in[-7,-5]\text{ K}$) vs $2\times\text{CO}_2$-like ($\Delta T\in[+2,+4]\text{ K}$) difference $\alpha_{+3\text{K}}-\alpha_{-6\text{K}}$ in CESM2:**
  - Pure log: $-1.0477 - (-1.7738) = \mathbf{+0.7261}$
  - Raw BG14: $-1.0803 - (-1.5498) = \mathbf{+0.4694}$
  - He23 $\beta=0.12$: $-1.2454 - (-1.1511) = \mathbf{-0.0942}$
  - He23 $\beta=0.15$: $-1.2958 - (-1.0372) = \mathbf{-0.2586}$
  - He23 $\beta=0.175$: $-1.3382 - (-0.9518) = \mathbf{-0.3864}$
  - He23 $\beta=0.20$: $-1.3808 - (-0.8739) = \mathbf{-0.5070}\text{ W m}^{-2}\text{ K}^{-1}$.
  Thus, applying He et al. (2023)'s forcing amplification flips the CESM2 sign and brings $\alpha_{+3\text{K}}-\alpha_{-6\text{K}}$ into the range of Cooper et al. (2024)'s $\Delta\lambda = -0.37\pm 0.23\text{ W m}^{-2}\text{ K}^{-1}$ *before* invoking LGM ice-sheet SST patterns—highlighting the risk of double-counting if He23 amplification persists at low $\text{CO}_2$ (an open radiative-transfer question, since He23 did not simulate glacial base states).
- **Transient 2-layer EBM deep-ocean efficacy test** (Geoffroy 2013 parameters $C_1=7.3$, $C_2=106$, $\gamma_{\text{heat}}=0.73$, true constant $\alpha = -1.6336$, driven by EA24's exact $F_{\text{BG14}}(t)$):
  - $\varepsilon = 1.00$: $\gamma = 0.0000$ in all three windows (exact limiting case).
  - $\varepsilon = 1.28$: $\gamma = -0.0192$ (`[-6,0)`), $+0.0167$ (`[0,+6)` and `[0,+15)`).
  - $\varepsilon = 1.50$: $\gamma = -0.0342$ (`[-6,0)`), $+0.0300$ (`[0,+6)` and `[0,+15)`).
  Because deep-ocean heat uptake lags most strongly at small $|\Delta T|$, $\varepsilon > 1$ generates a concave-up artifact matching ~91% of raw BG14's cold slope ($-0.0211$ on `[-6,0)`), ~10–17% of its warm slope on `[0,+6)` ($+0.1751$), and ~22–40% on `[0,+15)` ($+0.0750$).

![State-dependent alpha continuum and EA24 component decomposition](fig1_alpha_continuum_and_forcing.png)

---

## 4. Equilibrium DeepMIP, CMIP5/6, and Pleistocene Proxy Constraints

### 4.1 DeepMIP Early Eocene Fixed-Boundary Within-Model Transitions (Lunt et al. 2021)

Using the 4 DeepMIP models with multiple equilibrated $\text{CO}_2$ levels at fixed ice-free Eocene boundary conditions (values directly from opened `deepmip21.xml`, *Clim. Past* 17, 203–228; non-$\text{CO}_2$ $\times 1-\text{PI}$ warming: CESM1.2 $5.1$, GFDL CM2.1 $3.6$, HadCM3B $3.5$, COSMOS $3.1\,^\circ\text{C}$; uniform $F_{2\times}(280)=4.0\text{ W m}^{-2}$):

| Model | Transition | $\Delta T_{\text{step}}$ (K) | $T_{\text{mid}}-\text{PI}$ (K) | $s_{\text{dbl}}$ (K/dbl) | $\alpha$ ($\beta=0$) | $\alpha$ ($\beta=0.12$) | $\alpha$ ($\beta=0.175$) | $\alpha$ ($\beta=0.20$) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| CESM1.2 | $\times 1\to\times 3$ | 6.657 | 8.428 | 4.2 | $-0.9524$ | $-1.0433$ | $-1.0852$ | $-1.1043$ |
| CESM1.2 | $\times 3\to\times 6$ | 4.800 | 14.157 | 4.8 | $-0.8333$ | $-1.0560$ | $-1.1677$ | $-1.2204$ |
| CESM1.2 | $\times 6\to\times 9$ | 5.674 | 19.394 | 9.7 | $-0.4124$ | $-0.5715$ | $-0.6561$ | $-0.6972$ |
| GFDL CM2.1 | $\times 1\to\times 2$ | 3.700 | 5.450 | 3.7 | $-1.0811$ | $-1.1447$ | $-1.1731$ | $-1.1859$ |
| GFDL CM2.1 | $\times 2\to\times 3$ | 2.983 | 8.792 | 5.1 | $-0.7843$ | $-0.9082$ | $-0.9664$ | $-0.9932$ |
| GFDL CM2.1 | $\times 3\to\times 4$ | 1.951 | 11.259 | 4.7 | $-0.8511$ | $-1.0429$ | $-1.1365$ | $-1.1803$ |
| HadCM3B | $\times 1\to\times 2$ | 3.800 | 5.400 | 3.8 | $-1.0526$ | $-1.1146$ | $-1.1423$ | $-1.1547$ |
| HadCM3B | $\times 2\to\times 3$ | 3.861 | 9.230 | 6.6 | $-0.6061$ | $-0.7018$ | $-0.7468$ | $-0.7675$ |
| COSMOS | $\times 1\to\times 3$ | 8.242 | 7.221 | 5.2 | $-0.7692$ | $-0.8426$ | $-0.8765$ | $-0.8919$ |
| COSMOS | $\times 3\to\times 4$ | 1.743 | 12.213 | 4.2 | $-0.9524$ | $-1.1670$ | $-1.2718$ | $-1.3208$ |

**Data discrepancy disclosure (`dm_t02.xlsx` vs prose):** Comparing Table 2's $\times 3-\times 1$ warming sums against the prose doubling-normalized sensitivities yields small differences (CESM1.2: $\times 1\text{–}\times 3$ sums match within $\sim 0.3\text{ K}$; HadCM3B: $7.4$ vs $7.66\text{ K}$; COSMOS: $7.7$ vs $8.24\text{ K}$; GFDL: $5.7$ vs $6.68\text{ K}$), reflecting differences in averaging/TOA-imbalance handling across DeepMIP tables.

**Within-model pooled fixed-effects $\gamma$ ($\text{W m}^{-2}\text{ K}^{-2}$):**

| $\beta_F$ | Mean per-model (excl. $\times 9$) | Median (excl. $\times 9$) | Pooled FE excl. $\times 9$ ($n=9,\text{ dof}=4$) | Pooled FE incl. $\times 9$ ($n=10,\text{ dof}=5$) |
|---:|---:|---:|---:|---:|
| 0.000 | $+0.0358$ | $+0.0316$ | $+0.0274 \pm 0.0249$ | $+0.0418 \pm 0.0180$ |
| 0.050 | $+0.0277$ | $+0.0228$ | $+0.0188 \pm 0.0261$ | $+0.0371 \pm 0.0195$ |
| 0.120 | $+0.0153$ | $+0.0092$ | $+0.0055 \pm 0.0278$ | $+0.0297 \pm 0.0219$ |
| 0.150 | $+0.0096$ | $+0.0029$ | $-0.0005 \pm 0.0286$ | $+0.0261 \pm 0.0231$ |
| 0.175 | $+0.0048$ | $-0.0025$ | $-0.0057 \pm 0.0293$ | $+0.0231 \pm 0.0240$ |
| 0.200 | $-0.0002$ | $-0.0080$ | $-0.0111 \pm 0.0300$ | $+0.0198 \pm 0.0250$ |

Per-model slopes excluding $\times 9$ span both signs (`β=0.12`: CESM1.2 $-0.0022$, GFDL $+0.0206$, HadCM3B $+0.1078$, COSMOS $-0.0650$; `β=0.175`: CESM1.2 $-0.0144$, GFDL $+0.0095$, HadCM3B $+0.1033$, COSMOS $-0.0792$).

### 4.2 CMIP5/CMIP6 and Da et al. (2025) Pleistocene Check

- **CMIP5/CMIP6 abrupt-$4\times\text{CO}_2$** ([cmip56_forcing_feedback_ecs.json](file://data/cmip56_forcing_feedback_ecs.json), Zelinka et al. 2020):
  - CMIP5 ($n=29$): $\alpha = -1.0838 \pm 0.2879$ (median $-1.1003$), $\text{ERF}_{2\times} = 3.4089 \pm 0.4974\text{ W m}^{-2}$, $\text{ECS} = 3.304 \pm 0.742\text{ K}$.
  - CMIP6 ($n=53$): $\alpha = -1.0241 \pm 0.3542$ (median $-0.9250$), $\text{ERF}_{2\times} = 3.5264 \pm 0.4033\text{ W m}^{-2}$, $\text{ECS} = 3.776 \pm 1.072\text{ K}$.
- **Da et al. (2025, *Nat. Commun.*, `10.1038/s41467-025-61941-5`, PMID `40675993`, abstract opened via NCBI PubMed API):** Earth System Sensitivity $\sim 6.2\text{–}7.4\text{ K}$ ($3.2\text{–}12.0\text{ K}$, 95% CI). After adjusting for ice-sheet efficacy and slow feedbacks, glacial ECS $= 3.3\text{ K}$ ($2.1\text{–}6.3$) vs interglacial ECS $= 3.7\text{ K}$ ($1.7\text{–}6.3$). At $F_{2\times}=4.0\text{ W m}^{-2}$, these correspond to $\alpha = -1.2121$ vs $-1.0811\text{ W m}^{-2}\text{ K}^{-1}$ ($\Delta\alpha = +0.1310$, implying $\gamma \approx +0.0262\text{ W m}^{-2}\text{ K}^{-2}$ if $\Delta T = 5\text{ K}$), completely statistically indistinguishable given overlapping 95% CIs.
- **Cooper et al. (2024, *Sci. Adv.* 10, eadk9461):** Across 5 AGCMs (CAM4, CAM5, CAM6, GFDL-AM4, HadGEM3-GC3.1-LL) and 4 LGM SST/SIC reconstructions, mean $\Delta\lambda = \lambda_{2\times}-\lambda_{\text{LGM}} = -0.40$ (adopted $\mathcal{N}(-0.37, 0.23^2)\text{ W m}^{-2}\text{ K}^{-1}$, median LGM forcing efficacy $1.7$). Divided by $T_{2\times}-T_{\text{LGM}}\approx 9\text{ K}$, this corresponds to an implied *total* slope of $-0.0411\pm 0.0256\text{ W m}^{-2}\text{ K}^{-2}$. Crucially, Cooper et al.'s Fig. 2B caption states $\Delta\lambda$ includes *both* SST pattern effects and temperature dependence, and their scaled "pattern-only" CAM4/5/6 runs show $\Delta\lambda_{\text{PatternOnly}} < 0$ is larger in magnitude than the opposing $\Delta\lambda_T > 0$.

---

## 5. Exact Errors-in-Variables Bayesian Inference

We evaluate the marginal likelihood integrating out latent true $\Delta T$ via 64-point Gauss–Hermite quadrature without the Euclidean surface/arc-length Jacobian used in `LambdaBayes/LinesOfEvidence-submitted.ipynb`:
$$\Delta N_{\text{obs}} - \Delta F_{\text{obs}} = \left(\alpha_0 + \tfrac{1}{2}\gamma T + \delta\alpha\right) T + \varepsilon_{NF}, \qquad T_{\text{obs}} \sim \mathcal{N}(T, \sigma_T^2).$$
Inputs:
- **Historical** (`LambdaBayes` cell 81 / Marvel & Webb 2025): $\Delta T = 1.03 \pm 0.20/1.6449$, $\Delta F = 2.20 \pm 0.71/1.6449$, $\Delta N = 0.59 \pm 0.35/1.6449$; pattern effect $\delta\alpha_{\text{hist}} \sim \mathcal{N}(-0.5, 0.5^2)$ (i.e., historical pattern more stabilizing than equilibrium).
- **LGM** (non-$\text{CO}_2$ forcing from Cooper et al. 2024 Eq. 6 / WCRP20; equilibrium formulation omitting timescale parameter $\zeta\sim\mathcal{N}(0.06,0.2)$): $\Delta T = -6.0\pm 1.0\text{ K}$ (also tested Tierney $-6.1\pm 0.2$ and Annan $-5.0\pm 1.0$), $\Delta F_{\text{non-CO}_2} = -6.15\pm 2.0\text{ W m}^{-2}$ ($-3.2$ ice, $-1.1$ veg, $-1.0$ dust, $-0.28$ $\text{N}_2\text{O}$, $-0.57$ $\text{CH}_4$). The baseline $\text{CO}_2$ forcing $-2.27\text{ W m}^{-2}$ and SD $0.26\text{ W m}^{-2}$ are taken from `LambdaBayes/Meta_Analysis.ipynb` cell 41 (`GHG_forcing = N(-2.27-0.57-0.28, 0.26)`, where $0.26$ is the total GHG forcing SD; Cooper Eq. 6 instead gives $-0.57\times\mathcal{N}(4.0,0.3)\approx -2.28\pm 0.171\text{ W m}^{-2}$, which shifts `M5` by $\le 0.0001$). To isolate He23 without mixing in a baseline shift between $-2.27$ and pure-log $F_{2\times}=4.0$ ($-2.3916$), we scale $-2.27$ multiplicatively by $F_{\text{He23}}(185)/F_{\log}(185)$, yielding $-2.1948$ ($\beta_F=0.12$) and $-2.1640\text{ W m}^{-2}$ ($\beta_F=0.175$).
- **DeepMIP random-intercept likelihood:** Each model's Eocene intercept has $\alpha_m \sim \mathcal{N}(\alpha_0, \tau_m^2)$ with default $\tau_m = 0.8\text{ W m}^{-2}\text{ K}^{-1}$ analytically marginalized out and per-step $\sigma_k = \max(0.15|\alpha_k|, 0.15)$, so primarily *within-model* slopes constrain $\gamma$ (sensitivity to uninformative $\tau_m = 5.0$ and $25\%$ step error reported in §5.1).
- **Prior on $\alpha_0$:** weak $\mathcal{N}(-1.25, 1.5^2)$. Five priors on $\gamma$: $\mathcal{N}(0.1,0.1^2)$ (S20), $\mathcal{N}(0,0.1^2)$, $\mathcal{N}(0,0.2^2)$, $\mathcal{N}(0,0.05^2)$, and $U[-0.5,0.5]$.

### 5.1 Global-Linear Posterior for $\gamma$ (median [5%, 95%], $P(\gamma>0)$)

| Model | $\mathcal{N}(0.1,0.1^2)$ (S20) | $\mathcal{N}(0,0.1^2)$ | $\mathcal{N}(0,0.2^2)$ (weak) | $U[-0.5,0.5]$ |
|---|---:|---:|---:|---:|
| `M1` Hist(no pat)+LGM(log) | $+0.0708\ [-0.0749,+0.2217]$ (0.786) | $-0.0083\ [-0.1515,+0.1383]$ (0.463) | $-0.0160\ [-0.2363,+0.2215]$ (0.453) | $-0.0216\ [-0.3200,+0.3262]$ (0.455) |
| `M2` Hist(pat)+LGM(log) | $+0.0986\ [-0.0515,+0.2506]$ (0.860) | $+0.0152\ [-0.1342,+0.1656]$ (0.566) | $+0.0419\ [-0.2018,+0.2922]$ (0.611) | $+0.0918\ [-0.2657,+0.4217]$ (0.662) |
| `M3` +Cooper pat+He23($0.175$) | $+0.1140\ [-0.0366,+0.2657]$ (0.893) | $+0.0301\ [-0.1203,+0.1809]$ (0.629) | $+0.0817\ [-0.1659,+0.3307]$ (0.706) | $+0.1696\ [-0.1942,+0.4516]$ (0.781) |
| `M4` +He23($0.175$)+DeepMIP (no $\times 9$) | $+0.0063\ [-0.0268,+0.0397]$ (0.623) | $+0.0022\ [-0.0308,+0.0356]$ (0.544) | $+0.0023\ [-0.0313,+0.0362]$ (0.545) | $+0.0023\ [-0.0314,+0.0364]$ (0.545) |
| `M4b` +He23($0.12$)+DeepMIP (no $\times 9$) | $+0.0137\ [-0.0181,+0.0458]$ (0.761) | $+0.0100\ [-0.0218,+0.0420]$ (0.697) | $+0.0102\ [-0.0220,+0.0427]$ (0.699) | $+0.0104\ [-0.0220,+0.0430]$ (0.700) |
| `M4c` +He23($0.175$)+DeepMIP (**incl. $\times 9$**) | $+0.0282\ [+0.0033,+0.0531]$ (0.969) | $+0.0259\ [+0.0011,+0.0509]$ (0.957) | $+0.0264\ [+0.0013,+0.0515]$ (0.959) | $+0.0265\ [+0.0014,+0.0518]$ (0.959) |
| `M5` +Cooper+He23($0.175$)+DeepMIP (no $\times 9$) | $+0.0107\ [-0.0228,+0.0443]$ (0.700) | $+0.0065\ [-0.0269,+0.0401]$ (0.626) | $+0.0067\ [-0.0272,+0.0409]$ (0.628) | $+0.0068\ [-0.0273,+0.0411]$ (0.629) |
| `M5c` +Cooper+He23($0.175$)+DeepMIP (**incl. $\times 9$**) | $+0.0309\ [+0.0059,+0.0559]$ (0.979) | $+0.0286\ [+0.0036,+0.0536]$ (0.971) | $+0.0291\ [+0.0039,+0.0543]$ (0.972) | $+0.0293\ [+0.0040,+0.0546]$ (0.972) |
| `M6` Hist+LGM+DeepMIP (all log, no $\times 9$) | $+0.0311\ [+0.0005,+0.0619]$ (0.953) | $+0.0276\ [-0.0029,+0.0584]$ (0.932) | $+0.0284\ [-0.0025,+0.0595]$ (0.935) | $+0.0286\ [-0.0024,+0.0599]$ (0.935) |
| `M7` Tierney $\Delta T$ ($-6.1\pm 0.2$), as `M4` | $+0.0065\ [-0.0265,+0.0395]$ (0.628) | $+0.0025\ [-0.0304,+0.0355]$ (0.551) | $+0.0026\ [-0.0309,+0.0361]$ (0.551) | $+0.0027\ [-0.0310,+0.0363]$ (0.552) |
| `M8` Annan $\Delta T$ ($-5.0\pm 1.0$), as `M4` | $+0.0085\ [-0.0251,+0.0424]$ (0.662) | $+0.0044\ [-0.0293,+0.0382]$ (0.584) | $+0.0045\ [-0.0296,+0.0389]$ (0.586) | $+0.0046\ [-0.0297,+0.0391]$ (0.586) |

*(Corresponding $\alpha_0$ medians under $\mathcal{N}(0,0.2^2)$: `M4` $-1.2074\ [-1.6464,-0.8050]$, `M5` $-1.3446\ [-1.8008,-0.9051]$, `M6` $-1.2066\ [-1.6575,-0.7954]\text{ W m}^{-2}\text{ K}^{-1}$. Tight prior $\mathcal{N}(0,0.05^2)$ yields `M4` $+0.0020\ [-0.0293,+0.0335]$, `M5` $+0.0058\ [-0.0258,+0.0374]$. `LambdaBayes` Euclidean Jacobian check on `M2` + $\mathcal{N}(0.1,0.1^2)$ shifts $\gamma$ slightly upward from $+0.0986\ [-0.0515,+0.2506]$ ($P>0=0.8598$) to $+0.1043\ [-0.0456,+0.2561]$ ($P>0=0.8735$), a minor $+0.0057$ bias. **DeepMIP $\tau_m$ & step-error sensitivity (`deepmip_tau_sens`, $\mathcal{N}(0,0.2^2)$):** Default $\tau_m = 0.8$ slightly leaks $\alpha_0$ into $\gamma$; raising to uninformative $\tau_m = 5.0$ shifts `M4` from $+0.0023\ [-0.0313,+0.0362]$ ($P>0=0.5452$) to $-0.0027\ [-0.0403,+0.0350]$ ($0.4538$) and `M5` from $+0.0067\ [-0.0272,+0.0409]$ ($0.6279$) to $-0.0015\ [-0.0392,+0.0363]$ ($0.4747$); widening step error from $15\%$ to $25\%$ at $\tau_m=5.0$ gives `M4` $+0.0013\ [-0.0580,+0.0606]$ ($0.5141$) and `M5` $+0.0043\ [-0.0551,+0.0637]$ ($0.5471$), reinforcing the null-slope finding excl. $\times 9$. Note also: Cooper's $\zeta\sim\mathcal{N}(0.06,0.2)$ and $F_{2\times}=3.7\text{ W m}^{-2}$ affect posteriors minimally ($\le 0.0007$), and Zelinka 2020's CMIP6 first-run vs multi-run average differs by $0.0009$ across 7/53 models.)*

### 5.2 Piecewise-Linear 3D Posterior ($\alpha_0, \gamma_{\text{cold}}, \gamma_{\text{warm}}$)

Decoupling $\gamma_{\text{cold}}$ (LGM) from $\gamma_{\text{warm}}$ (historical + DeepMIP, excl. $\times 9$; weak $\mathcal{N}(0,0.2^2)$ priors on both slopes):

- **`M4` (no LGM pattern, He23 $\beta_F=0.175$):** $\alpha_0 = -1.1344\ [-1.6800,-0.5933]$, $\gamma_{\text{cold}} = +0.0632\ [-0.1434,+0.2717]$ ($\text{sd}=0.1242$), $\gamma_{\text{warm}} = -0.0010\ [-0.0382,+0.0366]$ ($\text{sd}=0.0219$).
- **`M5` (Cooper upper-bound pattern, He23 $\beta_F=0.175$):** $\alpha_0 = -1.2037\ [-1.7542,-0.6607]$, $\gamma_{\text{cold}} = +0.1136\ [-0.0990,+0.3018]$ ($\text{sd}=0.1210$), $\gamma_{\text{warm}} = +0.0007\ [-0.0368,+0.0380]$ ($\text{sd}=0.0219$).

![Bayesian posteriors across structural models and cold vs warm regimes](fig2_bayesian_posteriors_and_regimes.png)

---

## 6. Numerical Convergence and Validation

All checks on `M5` + $\mathcal{N}(0,0.2^2)$ (trapezoidal quadrature and exact endpoint interpolation for $P(\gamma>0)$):

1. **2D grid refinement:**

   | Grid | $\gamma$ mean | $\gamma$ sd | p05 | p50 | p95 | $P(\gamma>0)$ |
   |---|---:|---:|---:|---:|---:|---:|
   | `101×101` | $+0.0068$ | $0.0206$ | $-0.0284$ | $+0.0067$ | $+0.0420$ | $0.6257$ |
   | `201×201` | $+0.0068$ | $0.0206$ | $-0.0276$ | $+0.0067$ | $+0.0411$ | $0.6275$ |
   | `401×401` | $+0.0068$ | $0.0206$ | $-0.0272$ | $+0.0067$ | $+0.0409$ | $0.6279$ |
   | `801×801` | $+0.0068$ | $0.0206$ | $-0.0272$ | $+0.0067$ | $+0.0408$ | $0.6280$ |

2. **Gauss–Hermite order (`32, 64, 128`):** Identical to all 4 decimal places (`mean=0.0068`, `sd=0.0206`, `p05=-0.0272`, `p50=0.0067`, `p95=0.0409`, `P>0=0.6279`).
3. **Independent 4-chain RWM MCMC** (exact cross-check assertion `|scalar_lp - vec_lp| < 1e-12` passed):

   | Steps/chain | Accept | $\alpha_0$ $\hat{R}$ / ESS | $\gamma$ mean / sd | p05 / p50 / p95 | $\gamma$ $\hat{R}$ / ESS |
   |---:|---:|---:|---:|---:|---:|
   | 10,000 | 0.2378 | 1.00199 / 1,440 | $+0.0074$ / $0.0210$ | $-0.0273$ / $+0.0077$ / $+0.0419$ | 1.00157 / 4,216 |
   | 20,000 | 0.2358 | 1.00142 / 3,112 | $+0.0072$ / $0.0209$ | $-0.0277$ / $+0.0074$ / $+0.0413$ | 1.00090 / 8,214 |
   | 40,000 | 0.2339 | 1.00049 / 6,008 | $+0.0069$ / $0.0208$ | $-0.0272$ / $+0.0068$ / $+0.0411$ | 1.00012 / 17,389 |
   | 80,000 | 0.2345 | 1.00039 / 12,062 | $+0.0068$ / $0.0207$ | $-0.0270$ / $+0.0069$ / $+0.0405$ | 1.00030 / 33,651 |

   Agrees with `grid_801` to $\le 0.0003$ on every reported summary statistic.
4. **EA24 TLS half-window (`hw = 2, 3, 4, 5 K`):** `[-6,0)` $-0.0512 \to -0.0211 \to -0.0103 \to -0.0004$; `[0,+6)` $+0.1764 \to +0.1751 \to +0.1563 \to +0.1382$; `[0,+15)` $+0.0712 \to +0.0750 \to +0.0815 \to +0.0881$ (smooth damping of the PI stability trough as window widens).
5. **EA24 scaled constrained polynomial degree (`deg = 8, 10, 12, 14`):** `alpha_0` $-1.5494, -1.5552, -1.5651, -1.5584$; `[-6,0)` $+0.0157, +0.0172, +0.0126, +0.0133$; `[0,+6)` $+0.1651, +0.1722, +0.1788, +0.1735$; `[0,+15)` $+0.0530, +0.0480, +0.0517, +0.0522$.

---

## 7. Sources Opened and Scope Caveats

**Opened primary/public sources cited directly:**
- Eisenman, I. & Armour, K. C. (2024), *Nat. Commun.*, `10.1038/s41467-024-50406-w` (PMC text + source data `fig1c/fig1w/fig2/fig3.txt` + `compute_feedbacks_EA24.m`).
- He, H., Kramer, R. J., Soden, B. J., & Jeevanjee, N. (2023), *Science* arXiv preprint (`he2023_arxiv.pdf`: `IRF_2xCO2` +24%/+29%, `ΔT_2x` +15–20%/doubling, AMIP vs PI `+0.29/+0.38`).
- Cooper, V. T. et al. (2024), *Sci. Adv.* 10, `eadk9461`, `10.1126/sciadv.adk9461` (PMC text: $\Delta\lambda = \mathcal{N}(-0.37, 0.23^2)$, efficacy $1.7$, Eq. 6 WCRP20 forcings, pattern-only qualitative result).
- Marvel, K. & Webb, M. (2025), *Earth Syst. Dynam.* 16, 317–332, `10.5194/esd-16-317-2025` (XML/text + public `LambdaBayes/LinesOfEvidence-submitted.ipynb` cells 8, 14, 62–63, 71, 81 and `Meta_Analysis.ipynb` cell 41 for `-2.27` and total GHG SD `0.26`).
- Lunt, D. J. et al. (2021), *Clim. Past* 17, 203–228, DeepMIP Early Eocene (`deepmip21.xml` + Tables 1–2 `.xlsx`).
- Da, J. et al. (2025), *Nat. Commun.*, `10.1038/s41467-025-61941-5` (PubMed PMID `40675993` full title and abstract only; full article text not opened).
- Zelinka, M. D. et al. (2020) CMIP5/CMIP6 forcing/feedback/ECS JSON bundle (`cmip56_forcing_feedback_ecs.json`).

**Secondary/unopened references (cited only via opened papers above):** IPCC AR6 WGI Ch. 7 (problem entry source), Sherwood et al. / WCRP20 (2020; inputs taken verbatim via Cooper 2024 Eq. 6, Marvel & Webb 2025, and `LambdaBayes`), Byrne & Goldblatt (2014; interpolated in EA24 from `text03.txt`).

**Weakest step:** Extrapolating He et al. (2023)'s $\beta_F \in [0.12, 0.20]$ (diagnosed from transient modern-to-$4\times\text{CO}_2$ `1pctCO2` simulations) to equilibrated glacial ($\text{CO}_2 = 185\text{ ppm}$) and Eocene ($\times 1\text{–}\times 9$) base states, combined with (a) the inability to separate Cooper et al. (2024)'s $\Delta\lambda_{\text{PatternOnly}}$ from $\Delta\lambda_T$ without Table S3, (b) the strong leverage of the single CESM1.2 $\times 6\to\times 9$ transition on global-linear sign certainty ($P(\gamma>0)=0.628 \to 0.972$), and (c) EA24's single-model transient setup. A definitive answer requires online double-call $\text{IRF}$ diagnostics and equilibrated slab/coupled runs across multiple CMIP7-class models spanning glacial through $8\times\text{CO}_2$ climates with explicit SST-pattern decomposition.

---

## 8. Reproducibility

Files in `submission/PC-003882/`:
- [analyze_state_dep_feedback.py](file://analyze_state_dep_feedback.py)
- [results_summary.json](file://results_summary.json)
- [fig1_alpha_continuum_and_forcing.png](file://fig1_alpha_continuum_and_forcing.png)
- [fig2_bayesian_posteriors_and_regimes.png](file://fig2_bayesian_posteriors_and_regimes.png)
- `data/`: `fig1c.txt`, `fig1w.txt`, `fig2.txt`, `fig3.txt`, `README.txt` (EA24), `cmip56_forcing_feedback_ecs.json` (Zelinka 2020) — ~218 KB total.

Exact single-core reproduction command (~65 s):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-003882/analyze_state_dep_feedback.py
```
