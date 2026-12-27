# PC-003882: Temperature Dependence of the Equilibrium Net Radiative Feedback

## 1. Summary and Headline Quantitative Bounds

**Sign convention.** Following the problem statement, $\alpha(T) = dF_{\text{net}}/dT$ ($\text{W m}^{-2}\text{ K}^{-1}$) is negative for a stable climate, and its temperature derivative is $\gamma = d\alpha/dT$ ($\text{W m}^{-2}\text{ K}^{-2}$), so $\gamma > 0$ means weaker damping (higher climate sensitivity) at warmer global-mean surface temperature $T$. (Marvel & Webb 2025, *ESD* 16, 317–332, and Cooper et al. 2024, *Sci. Adv.* 10, eadk9461, write $\lambda$ for $\alpha$; Marvel & Webb 2025 write $\alpha$ for $\gamma$.)

**Core finding (`partial`).** Separating state-dependent radiative forcing non-logarithmicity (He et al. 2023; Byrne & Goldblatt 2014 as interpolated in Eisenman & Armour 2024) and transient/spatial warming-pattern effects (Geoffroy et al. 2013 two-layer efficacy; Cooper et al. 2024 LGM SST/SIC patterns, including Supplementary Table S3 / Fig. S9 pattern-only runs; Marvel & Webb 2025 historical pattern effect) substantially reduces—and in several regimes flips the sign of—the apparent temperature dependence $\gamma$ inferred under pure logarithmic $\text{CO}_2$ forcing:

1. **Analytical forcing-bias term:** Ignoring non-logarithmic $\text{CO}_2$ forcing that grows by a fraction $\beta_F$ per doubling produces a spurious positive differential slope near preindustrial ($\alpha_0 = -1.25\text{ W m}^{-2}\text{ K}^{-1}$, $\text{ECS}_{\text{local}} = 3.2\text{ K}$; secant/effective bias is $0.5\times$ this) of
   $$\Delta\gamma_{\text{bias}} = \frac{|\alpha_0|\ln(1+\beta_F)}{\text{ECS}_{\text{local}}} = +0.0144\ (\beta_F=0.0376,\text{ BG14 effective}),\quad +0.0443\ (\beta_F=0.12,\text{ He23 76.3\% prop.}),\quad +0.0546\text{ to }+0.0712\text{ W m}^{-2}\text{ K}^{-2}\ (\beta_F=0.15\text{–}0.20).$$
   For He et al. (2023)'s amplification range, this differential forcing-side bias alone is ~55–71% of the canonical WCRP20/Sherwood et al. (2020) prior mean $\gamma \sim \mathcal{N}(+0.1, 0.1^2)$ (quoted in Marvel & Webb 2025); at EA24's stiffer preindustrial state ($\alpha_0 = -1.6336\text{ W m}^{-2}\text{ K}^{-1}$, $\text{ECS}_{\text{local}} = 2.5705\text{ K}$), it reaches $+0.0888$ to $+0.1159\text{ W m}^{-2}\text{ K}^{-2}$ ($+0.1025$ at $\beta_F=0.175$).
2. **Global-linear Bayesian bound (exact errors-in-variables Gauss–Hermite marginalization, verified against 4-chain MCMC to $\le 0.0001$):**
   - Historical + LGM energy balance **alone** cannot constrain $\gamma$ independently of the prior (`M2` Hist+pat, LGM log: median $+0.0986\ [-0.0515,+0.2506]$ under $\mathcal{N}(0.1,0.1^2)$ vs $+0.0152\ [-0.1342,+0.1656]$ under $\mathcal{N}(0,0.1^2)$ and $+0.0918\ [-0.2657,+0.4217]$ under $U[-0.5,0.5]$).
   - Adding fixed-boundary **DeepMIP Early Eocene within-model pairs** from Lunt et al. (2021)'s supplementary NetCDF archive (4 multi-transition models, $n=10$ transitions excluding CESM1.2 $\times 6\to\times 9$, including all four consecutive GFDL CM2.1 steps $\times 1\to\times 2\to\times 3\to\times 4\to\times 6$; weak prior $\mathcal{N}(0,0.2^2)$) shrinks the 90% CI width by ~8× and collapses prior sensitivity:
     - Pure logarithmic forcing (`M6`): $\gamma = +0.0277\ [-0.0002,+0.0557]\text{ W m}^{-2}\text{ K}^{-2}$ ($P(\gamma>0)=0.9489$).
     - He et al. (2023) $\beta_F=0.12$ (`M4b`, 76.3% propagation): $\gamma = +0.0087\ [-0.0207,+0.0384]$ ($P>0=0.6876$).
     - He et al. (2023) $\beta_F=0.175$, no LGM pattern adjustment (`M4`): $\gamma = -0.0001\ [-0.0309,+0.0310]$ ($P>0=0.4989$; across all 5 priors median $-0.0001$ to $+0.0034$).
     - He et al. (2023) $\beta_F=0.175$ + Cooper et al. (2024) 5-AGCM/4-reconstruction **total** $\Delta\lambda=\mathcal{N}(-0.37,0.23^2)$ (`M5`, which mixes pattern and temperature-dependence terms): $\gamma = +0.0037\ [-0.0274,+0.0349]$ ($P>0=0.5777$; across all 5 priors median $+0.0033$ to $+0.0071$).
     - He et al. (2023) $\beta_F=0.175$ + Cooper et al. (2024) SI Table S3 / Fig. S9 **pattern-only** $\Delta\lambda_{\text{PatternOnly}}=\mathcal{N}(-0.51,0.23^2)$ (`M5p`, CAM4/CAM5/CAM6 LGMR mean): $\gamma = +0.0054\ [-0.0256,+0.0366]$ ($P>0=0.6135$; across all 5 priors median $+0.0048$ to $+0.0088$).
     - **Single-transition sensitivity (CESM1.2 $\times 6\to\times 9$, $s_{\text{dbl}}=9.74\text{ K}$):** Including this single extreme warm transition shifts `M4c`, `M5c` (Cooper total), and `M5pc` (Cooper pattern-only) to $+0.0230\ [-0.0009,+0.0470]$ ($P>0=0.9442$), $+0.0255\ [+0.0016,+0.0495]$ ($P>0=0.9606$), and $+0.0266\ [+0.0027,+0.0505]$ ($P>0=0.9665$), demonstrating that this one step largely controls whether global-linear $\gamma > 0$ exceeds 95% probability.
     - **IPSL & NorESM sensitivity:** Including the two single-transition DeepMIP models (IPSL-CM5A2 $\times 1.5\to\times 3$ and NorESM1-F $\times 2\to\times 4$, which have zero within-model degrees of freedom under free model intercepts) changes `M4`/`M5`/`M5p`/`M6` medians by $\le 0.0005\text{ W m}^{-2}\text{ K}^{-2}$ at $\tau_m=0.8$ and $\le 0.0001$ at $\tau_m=5.0$.
3. **Asymmetric (cold vs warm) regime structure:** A single global-linear $\gamma$ masks opposite-signed cold and warm curvatures seen in CESM2 (Eisenman & Armour 2024, EA24). In our unclipped 3D piecewise-linear Bayesian check ($\mathcal{N}(0,0.2^2)$ priors, excl. CESM1.2 $\times 6\to\times 9$), warm-side $\gamma_{\text{warm}}$ is tightly bounded near zero ($-0.0030\ [-0.0361,+0.0299]$ for `M4`; $-0.0018\ [-0.0348,+0.0314]$ for `M5`; $-0.0013\ [-0.0344,+0.0319]$ for `M5p`), whereas cold-side $\gamma_{\text{cold}}$ remains poorly constrained by energy balance alone ($+0.0667\ [-0.1439,+0.3011]$ for `M4`; $+0.1230\ [-0.0958,+0.3587]$ for `M5`; $+0.1462\ [-0.0712,+0.3797]$ for `M5p`). On EA24's CESM2 continuum itself, He23 forcing tilts $\gamma$ sharply negative on $[-6,0)\text{ K}$ (from $+0.0072$ pure-log and $-0.0211$ raw BG14 to $-0.0876$ to $-0.1299$) while moderating warm-side $[0,+6)\text{ K}$ destabilization (from $+0.1938$ pure-log and $+0.1751$ raw BG14 to $+0.1406$ to $+0.1041$; dominated by `CLD+res`), and flips the CESM2 $\alpha_{+3\text{K}}-\alpha_{-6\text{K}}$ difference from $+0.7261$ (pure-log) / $+0.4694$ (raw BG14) to $-0.0942\ (\beta=0.12)$ through $-0.5070\ (\beta=0.20)\text{ W m}^{-2}\text{ K}^{-1}$.
4. **Why verdict is `partial`:** We do **not** claim a definitive equilibrium value of $\gamma(T)$ across Earth's climate continuum, because (i) He et al. (2023)'s $\beta_F$ is diagnosed from transient CMIP5/6 $1\text{pctCO}_2$ base states (modern to $4\times\text{CO}_2$), not equilibrated Snowball/LGM/Eocene atmospheres; (ii) Cooper et al. (2024)'s Table S3 pattern-only separation ($\Delta\lambda_{\text{PatternOnly}} = -0.51\text{ W m}^{-2}\text{ K}^{-1}$ vs total $-0.47$ for LGMR) spans only three NCAR AGCMs (CAM4, CAM5, CAM6; GFDL-AM4 and HadGEM3-GC3.1-LL lack $-0.5\text{ K}$ pattern-only runs), lumps sea-ice changes into $\Delta\lambda_T$, and yields model-dependent signs of $\Delta\lambda_T$ (negative in CAM4, positive in CAM5/CAM6); (iii) EA24 is a single transient model using fixed CAM5 radiative kernels; and (iv) fixed-boundary multi-transition DeepMIP pairs span only 4 models ($n=10\text{–}11$ transitions) with assumed $F_{2\times}(280)=4.0\text{ W m}^{-2}$ and $\pm 15\%$ fractional step uncertainty.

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

- **Exact reproduction check:** Porting EA24's total-least-squares (TLS) differential feedback (`compute_feedbacks_EA24.m`, half-window $3\text{ K}$) reproduces `fig2.txt`'s published $\lambda^{\text{diff}}$ to median absolute difference $2.01\times 10^{-5}\text{ W m}^{-2}\text{ K}^{-1}$ (max $9.19\times 10^{-3}\text{ W m}^{-2}\text{ K}^{-1}$), and our constrained degree-12 polynomial reproduces `fig2.txt`'s published $\lambda^{\text{eff}}$ to median $0.0061\text{ W m}^{-2}\text{ K}^{-1}$. On $[-3,+3]\text{ K}$, comparing pure-log minus He23 ($\beta_F=0.175$) confirms our §2 analytical $0.5\times$ secant-vs-differential bias scaling empirically (empirical differential shift $+0.1484$ vs secant shift $+0.0802\text{ W m}^{-2}\text{ K}^{-2}$, ratio $0.540$). The preindustrial forcing slope is $F_{2\times,\text{PI}} = 4.1992\text{ W m}^{-2}$ and $\lambda_{\text{PI}} = -1.6336\text{ W m}^{-2}\text{ K}^{-1}$.
- **File-header column discrepancy in `fig3.txt`:** The header comment lists `Ldiff = m(:,8:13)` and labels the 6th column `c + res`. Numerical closure checks against `fig2.txt` show instead that 0-indexed **col 11** (`Ldiff(:,5)`) closes total $\lambda^{\text{diff}}$ to median $0.0131\text{ W m}^{-2}\text{ K}^{-1}$ (and col 5 closes $\lambda^{\text{eff}}$ to $3.9\times 10^{-5}$), versus col 12 ($0.2871$ / $0.2177$) and col 11+12 ($0.1925$ / $0.1393$). Accordingly, we label col 11 as `CLD+res` and report col 12 separately as `col12_unsummed`.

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
| `[+6, +15)` | $+0.0212$ | $+0.0170$ | $+0.0146$ | $+0.0119$ | $+0.0092$ | $+0.0062$ | $+0.0391$ | $+0.0265$ |
| `[0, +15)` | $+0.0835$ | $+0.0750$ | $+0.0652$ | $+0.0596$ | $+0.0547$ | $+0.0495$ | $+0.0841$ | $+0.0313$ |
| `[-6, +3)` | $+0.0643$ | $+0.0367$ | $-0.0342$ | $-0.0540$ | $-0.0693$ | $-0.0838$ | $+0.0702$ | $-0.0311$ |

- **Reconciliation with the DeepMIP Eocene temperature window (`[+6, +15) K`):** CESM2's strong warm-side destabilization occurs specifically across `[0, +6) K` ($+0.1156$ at $\beta_F=0.175$); across `[+6, +15) K`—the exact warming range probed by fixed-boundary DeepMIP Early Eocene transitions ($T_{\text{mid}}-\text{PI} = +5.4$ to $+14.2\text{ K}$, excl. $\times 9$)—waning surface-albedo feedback (`ALB` slope $-0.0441$) offsets moderate cloud (`+0.0391`) and `LR+WV` (`+0.0265`) increases, flattening CESM2 to $+0.0212$ (pure log) and $+0.0092\text{ W m}^{-2}\text{ K}^{-2}$ ($\beta_F=0.175$), in direct quantitative agreement with DeepMIP (§4.1, §5.1).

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

## 4. Equilibrium DeepMIP, CMIP5/6, Cooper Table S3, and Pleistocene Constraints

### 4.1 DeepMIP Early Eocene Fixed-Boundary Transitions (Lunt et al. 2021)

Lunt et al. (2021, *Clim. Past* 17, 203–227, Table 1) report eight DeepMIP Eocene models; we extract the exact cosine-latitude global-mean 2 m air temperatures (`tas`) for all 29 simulations directly from their official supplementary NetCDF archive (`lunt_et_al_deepmip_2020_supp.tar.gz`, archived in [deepmip_lunt2021_gm_tas.json](file://data/deepmip_lunt2021_gm_tas.json), alongside Table S1 TOA imbalances; exact spherical-band weighting agrees within $0.012\,^\circ\text{C}$). Every prose doubling-normalized sensitivity in Lunt et al. (2021, Sect. 3.1) is reproduced to $0.1\,^\circ\text{C}$:

- **Four multi-transition models ($n_m \ge 2$, baseline within-model dataset; $n=11$ transitions, $10$ excl. CESM1.2 $\times 6\to\times 9$):** CESM1.2 ($\times 1,\times 3,\times 6,\times 9$), **GFDL CM2.1 ($\times 1,\times 2,\times 3,\times 4,\times 6$ — four consecutive transitions)**, HadCM3B ($\times 1,\times 2,\times 3$), and COSMOS ($\times 1,\times 3,\times 4$).
- **Two single-transition models ($n_m = 1$, excluded from baseline within-model slope and evaluated explicitly in sensitivity checks):** IPSL-CM5A2 ($\times 1.5,\times 3$) and NorESM1-F ($\times 2,\times 4$). Because each provides only one fixed-boundary $\text{CO}_2$ transition, both have **zero within-model degrees of freedom** under a free per-model intercept $\alpha_m$ (pooled FE OLS or Bayesian $\tau_m\to\infty$), lack a $\times 1$ run to separate non-$\text{CO}_2$ warming from PI, and NorESM uses a paleomagnetic rather than mantle paleogeographic reference frame (Lunt et al. 2021, Sect. 2.2.8) while IPSL carries elevated TOA residuals ($+0.59, +0.76\text{ W m}^{-2}$, Table S1).
- **Two single-$\text{CO}_2$ models ($n_m = 0$):** INM-CM4-8 ($\times 6$ only) and MIROC4m ($\times 3$ only) cannot form fixed-boundary $\text{CO}_2$ pairs.

**GFDL CM2.1 and Table 2 reconciliation:** Lunt et al. (2021, Sect. 3.1) summarize GFDL's sensitivities as `"3.7 °C at ×1 to 5.1 °C at ×3, but it then decreases to 4.7 °C at ×4"`, omitting the intermediate $\times 2\to\times 3$ step from that sentence. Direct NetCDF `tas` analysis confirms that GFDL ran all five levels listed in Table 1 ($\times 1,\times 2,\times 3,\times 4,\times 6$), giving four consecutive sensitivities: $\times 1\to\times 2 = 3.677$ ($3.7$), $\times 2\to\times 3 = 4.199$ ($4.2$), $\times 3\to\times 4 = 5.105$ ($5.1$), and $\times 4\to\times 6 = 4.677\text{ K/dbl}$ ($4.7$); by contrast, $\times 1\to\times 3$ gives $6.134/\log_2 3 = 3.870\approx 3.9\text{ K/dbl}$, confirming numerically that `"3.7 °C at ×1"` refers to $\times 1\to\times 2$. The small difference between the $\times 1\to\times 3$ `tas` warming ($6.134\text{ K}$) and Lunt et al.'s Table 2 ($5.7\text{ K}$) / Fig. S6 ($5.9\text{ K}$ GCM, $5.8\text{ K}$ EBM sum) arises because their 1D EBM decomposition uses surface skin temperature `ts` ($\times 3 - \times 1 = 5.943\text{ K}$, $\times 3 - \text{PI} = 9.576\text{ K}$, matching the prose's $9.6\,^\circ\text{C}$) and linearizes radiative terms (as noted in Table 2's caption).

Fixed-boundary transitions (uniform $F_{2\times}(280)=4.0\text{ W m}^{-2}$; non-$\text{CO}_2$ $\times 1-\text{PI}$ `tas` warming: CESM1.2 $5.13$, GFDL $3.60$, HadCM3B $3.51$, COSMOS $3.09\,^\circ\text{C}$):

| Model | Transition | $\Delta T_{\text{step}}$ (K) | $T_{\text{mid}}-\text{PI}$ (K) | $s_{\text{dbl}}$ (K/dbl) | $\Delta\text{TOA}_{\text{S1}}$ | $\alpha$ ($\beta=0$) | $\alpha$ ($\beta=0.12$) | $\alpha$ ($\beta=0.175$) | $\alpha$ ($\beta=0.20$) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CESM1.2 | $\times 1\to\times 3$ | 6.632 | 8.448 | 4.184 | $-0.07$ | $-0.9560$ | $-1.0472$ | $-1.0893$ | $-1.1085$ |
| CESM1.2 | $\times 3\to\times 6$ | 4.777 | 14.153 | 4.777 | $+0.66$ | $-0.8374$ | $-1.0612$ | $-1.1734$ | $-1.2264$ |
| CESM1.2 | $\times 6\to\times 9$ | 5.700 | 19.391 | 9.744 | $+0.30$ | $-0.4105$ | $-0.5689$ | $-0.6531$ | $-0.6940$ |
| GFDL CM2.1 | $\times 1\to\times 2$ | 3.677 | 5.441 | 3.677 | $-0.18$ | $-1.0878$ | $-1.1518$ | $-1.1804$ | $-1.1932$ |
| GFDL CM2.1 | $\times 2\to\times 3$ | 2.456 | 8.508 | 4.199 | $-0.06$ | $-0.9526$ | $-1.1031$ | $-1.1738$ | $-1.2063$ |
| GFDL CM2.1 | $\times 3\to\times 4$ | 2.119 | 10.796 | 5.105 | $-0.05$ | $-0.7836$ | $-0.9602$ | $-1.0464$ | $-1.0867$ |
| GFDL CM2.1 | $\times 4\to\times 6$ | 2.736 | 13.223 | 4.677 | $-0.09$ | $-0.8552$ | $-1.1091$ | $-1.2382$ | $-1.2995$ |
| HadCM3B | $\times 1\to\times 2$ | 3.765 | 5.389 | 3.765 | $-0.06$ | $-1.0624$ | $-1.1249$ | $-1.1528$ | $-1.1654$ |
| HadCM3B | $\times 2\to\times 3$ | 3.848 | 9.196 | 6.578 | $0.00$ | $-0.6081$ | $-0.7042$ | $-0.7493$ | $-0.7701$ |
| COSMOS | $\times 1\to\times 3$ | 8.219 | 7.203 | 5.185 | $-0.13$ | $-0.7714$ | $-0.8450$ | $-0.8789$ | $-0.8944$ |
| COSMOS | $\times 3\to\times 4$ | 1.727 | 12.176 | 4.161 | $+0.17$ | $-0.9614$ | $-1.1781$ | $-1.2839$ | $-1.3333$ |
| *IPSL-CM5A2* (1 step) | $\times 1.5\to\times 3$ | 5.553 | 9.002 | 5.553 | $+0.17$ | $-0.7203$ | $-0.8150$ | $-0.8590$ | $-0.8791$ |
| *NorESM1-F* (1 step) | $\times 2\to\times 4$ | 2.858 | 8.189 | 2.858 | $+0.21$ | $-1.3998$ | $-1.6600$ | $-1.7848$ | $-1.8426$ |

**Within-model pooled fixed-effects $\gamma$ across the 4 multi-transition models ($\text{W m}^{-2}\text{ K}^{-2}$):**

| $\beta_F$ | Mean per-model (excl. $\times 9$) | Median (excl. $\times 9$) | Pooled FE excl. $\times 9$ ($n=10,\text{ dof}=5$) | Pooled FE incl. $\times 9$ ($n=11,\text{ dof}=6$) |
|---:|---:|---:|---:|---:|
| 0.000 | $+0.0341$ | $+0.0275$ | $+0.0270 \pm 0.0194$ | $+0.0399 \pm 0.0154$ |
| 0.050 | $+0.0257$ | $+0.0184$ | $+0.0181 \pm 0.0204$ | $+0.0345 \pm 0.0168$ |
| 0.120 | $+0.0130$ | $+0.0042$ | $+0.0043 \pm 0.0218$ | $+0.0259 \pm 0.0191$ |
| 0.150 | $+0.0072$ | $-0.0023$ | $-0.0021 \pm 0.0225$ | $+0.0218 \pm 0.0202$ |
| 0.175 | $+0.0021$ | $-0.0081$ | $-0.0076 \pm 0.0230$ | $+0.0182 \pm 0.0211$ |
| 0.200 | $-0.0031$ | $-0.0140$ | $-0.0134 \pm 0.0236$ | $+0.0145 \pm 0.0221$ |

Per-model slopes excluding $\times 9$ span both signs (`β=0.12`: CESM1.2 $-0.0025$, GFDL $+0.0109$, HadCM3B $+0.1105$, COSMOS $-0.0670$; `β=0.175`: CESM1.2 $-0.0147$, GFDL $-0.0014$, HadCM3B $+0.1060$, COSMOS $-0.0814$). With the corrected 4-step GFDL inputs, GFDL's own Eocene feedback is essentially flat under $\beta_F=0.175$.

### 4.2 Cooper et al. (2024) Table S3 Pattern-Only Separation, CMIP5/6, and Da et al. (2025)

- **Cooper et al. (2024, *Sci. Adv.* 10, eadk9461; SI Text S4, Table S3, Fig. S9, & public AGCM archive in [cooper2024_table_s3.json](file://data/cooper2024_table_s3.json)):**
  - Across 5 AGCMs (CAM4, CAM5, CAM6, GFDL-AM4, HadGEM3-GC3.1-LL) and 4 LGM SST/SIC reconstructions, the 5-AGCM LGMR mean is $\Delta\lambda = \lambda_{2\times}-\lambda_{\text{LGM}} = -0.40$ and their bootstrapped main-text total is $\Delta\lambda = \mathcal{N}(-0.37, 0.23^2)\text{ W m}^{-2}\text{ K}^{-1}$ (median LGM forcing efficacy $1.7$). Divided by the full state temperature span $T_{2\times}-T_{\text{LGM}}\approx 9\text{ K}$, this corresponds to an implied *total* secant rate of $-0.0411\pm 0.0256\text{ W m}^{-2}\text{ K}^{-2}$ (or twice this in differential $d\alpha/dT$ terms, since under linear $\alpha(T)=\alpha_0+\gamma T$ the secant midpoint separation is $\Delta T_{\text{mid}}=\tfrac{1}{2}(T_{2\times}-T_{\text{LGM}})$).
  - Crucially, Cooper et al.'s Supplementary **Table S3** separates SST-pattern and temperature-dependence contributions in CAM4, CAM5, and CAM6 (scaling LGMR and LongRunMIP $2\times\text{CO}_2$ SST anomalies to $\Delta\text{SST}=-0.5\text{ K}$ with fixed Late Holocene sea ice; verified directly against their public AGCM NetCDF files):

| AGCM (LGMR) | $\lambda_{2\times}^{-0.5\text{K}}$ | $\lambda_{\text{LGM}}^{-0.5\text{K}}$ | $\Delta\lambda_{\text{PatternOnly}}$ | $\Delta\lambda_T = \Delta\lambda - \Delta\lambda_{\text{PatternOnly}}$ | Total $\Delta\lambda = \lambda_{2\times}-\lambda_{\text{LGM}}$ |
|---|---:|---:|---:|---:|---:|
| CAM4 | $-1.98$ ($-1.984$) | $-1.55$ ($-1.559$) | $-0.42$ ($-0.425$) | $-0.03$ ($-0.028$) | $-0.45$ ($-0.453$) |
| CAM5 | $-1.59$ ($-1.593$) | $-1.24$ ($-1.244$) | $-0.35$ ($-0.349$) | $+0.04$ ($+0.038$) | $-0.31$ ($-0.311$) |
| CAM6 | $-1.30$ ($-1.301$) | $-0.55$ ($-0.548$) | $-0.75$ ($-0.753$) | $+0.12$ ($+0.121$) | $-0.63$ ($-0.632$) |
| **Mean (CAM4/5/6)** | **$-1.63$** | **$-1.12$** | **$-0.51$** ($-0.509$) | **$+0.04$** ($+0.044$) | **$-0.47$** ($-0.465$) |

  - Using the exact AGCM secant midpoint separations $\Delta T_{\text{mid}} = \tfrac{1}{2}(T_{2\times}-T_{\text{LGM}}) = 4.067, 4.122, 4.074\text{ K}$ (mean $4.088\text{ K}$), Cooper Table S3's direct AGCM temperature-dependence residuals $\Delta\lambda_T$ imply differential slopes $\gamma_T = \Delta\lambda_T/\Delta T_{\text{mid}}$ of $-0.0069$ (CAM4), $+0.0092$ (CAM5), and $+0.0297$ (CAM6), with 3-AGCM mean $+0.0107 \pm 0.0183\text{ W m}^{-2}\text{ K}^{-2}$—independently consistent with our forcing- and pattern-adjusted Bayesian bounds (§5.1, §6).

  - Because the mean pattern-only shift ($-0.51\text{ W m}^{-2}\text{ K}^{-1}$) is *more* negative than the corresponding 3-AGCM total ($-0.47$) and the 5-AGCM/4-reconstruction bootstrap total ($-0.37$), subtracting $0.37$ does **not** bound the pattern effect from above (only CAM4 alone goes the other way, with $\Delta\lambda_T = -0.03$, and $-0.074$ across all four reconstructions in the AGCM archive vs $+0.063$ in CAM5). Applying Cooper et al.'s Text S4 spread-combination procedure across all four LGM reconstructions (`lgmr`, `annan`, `amrhein`, `lgmDA`) in CAM4/CAM5/CAM6 gives $\Delta\lambda_{\text{PatternOnly}} = -0.5106 \pm 0.2681$ vs total $-0.4774 \pm 0.2064$ ($\Delta\lambda_T = +0.0332\text{ W m}^{-2}\text{ K}^{-1}$), closely matching Table S3's LGMR-only mean. Following Cooper et al. SI Text S4 and Fig. S9, we therefore retain the relabeled total-$\Delta\lambda$ case ($\mathcal{N}(-0.37, 0.23^2)$ in `M3`, `M5`, `M5c`) and add dedicated **pattern-only** cases (`M3p`, `M5p`, `M5pc`) using $\Delta\lambda_{\text{PatternOnly}} \sim \mathcal{N}(-0.51, 0.23^2)$, plus sensitivity checks for the 3-AGCM $\times$ 4-reconstruction distribution ($-0.5106 \pm 0.2681$) and the scaled 5-AGCM ratio ($-0.37 \times 0.5090/0.4653 = -0.4048 \pm 0.23$).
- **CMIP5/CMIP6 abrupt-$4\times\text{CO}_2$** ([cmip56_forcing_feedback_ecs.json](file://data/cmip56_forcing_feedback_ecs.json), Zelinka et al. 2020):
  - CMIP5 ($n=29$): $\alpha = -1.0838 \pm 0.2879$ (median $-1.1003$), $\text{ERF}_{2\times} = 3.4089 \pm 0.4974\text{ W m}^{-2}$, $\text{ECS} = 3.304 \pm 0.742\text{ K}$.
  - CMIP6 ($n=53$): $\alpha = -1.0241 \pm 0.3542$ (median $-0.9250$), $\text{ERF}_{2\times} = 3.5264 \pm 0.4033\text{ W m}^{-2}$, $\text{ECS} = 3.776 \pm 1.072\text{ K}$.
- **Da et al. (2025, *Nat. Commun.*, `10.1038/s41467-025-61941-5`, PMID `40675993`, abstract opened via NCBI PubMed API):** Earth System Sensitivity $\sim 6.2\text{–}7.4\text{ K}$ ($3.2\text{–}12.0\text{ K}$, 95% CI). After adjusting for ice-sheet efficacy and slow feedbacks, glacial ECS $= 3.3\text{ K}$ ($2.1\text{–}6.3$) vs interglacial ECS $= 3.7\text{ K}$ ($1.7\text{–}6.3$). At $F_{2\times}=4.0\text{ W m}^{-2}$, these correspond to $\alpha = -1.2121$ vs $-1.0811\text{ W m}^{-2}\text{ K}^{-1}$ ($\Delta\alpha = +0.1310$, implying $\gamma \approx +0.0262\text{ W m}^{-2}\text{ K}^{-2}$ if $\Delta T = 5\text{ K}$), statistically indistinguishable given overlapping 95% CIs.

---

## 5. Exact Errors-in-Variables Bayesian Inference

We evaluate the marginal likelihood integrating out latent true $\Delta T$ via 64-point Gauss–Hermite quadrature without the Euclidean surface/arc-length Jacobian used in `LambdaBayes/LinesOfEvidence-submitted.ipynb`:
$$\Delta N_{\text{obs}} - \Delta F_{\text{obs}} = \left(\alpha_0 + \tfrac{1}{2}\gamma T + \delta\alpha\right) T + \varepsilon_{NF}, \qquad T_{\text{obs}} \sim \mathcal{N}(T, \sigma_T^2).$$
Inputs:
- **Historical** (`LambdaBayes` cell 81 / Marvel & Webb 2025): $\Delta T = 1.03 \pm 0.20/1.6449$, $\Delta F = 2.20 \pm 0.71/1.6449$, $\Delta N = 0.59 \pm 0.35/1.6449$; pattern effect $\delta\alpha_{\text{hist}} \sim \mathcal{N}(-0.5, 0.5^2)$ (i.e., historical pattern more stabilizing than equilibrium).
- **LGM** (non-$\text{CO}_2$ forcing from Cooper et al. 2024 Eq. 6 / WCRP20; equilibrium formulation omitting timescale parameter $\zeta\sim\mathcal{N}(0.06,0.2)$): $\Delta T = -6.0\pm 1.0\text{ K}$ (also tested Tierney $-6.1\pm 0.2$ and Annan $-5.0\pm 1.0$), $\Delta F_{\text{non-CO}_2} = -6.15\pm 2.0\text{ W m}^{-2}$. Baseline $\text{CO}_2$ forcing $-2.27\text{ W m}^{-2}$ and total GHG SD $0.26\text{ W m}^{-2}$ are from `LambdaBayes/Meta_Analysis.ipynb` cell 41 (`GHG_forcing = N(-2.27-0.57-0.28, 0.26)`; Cooper Eq. 6 gives $-0.57\times\mathcal{N}(4.0,0.3)\approx -2.28\pm 0.171$, shifting `M5`/`M5p` by $\le 0.0001$). To isolate He23 without mixing in a baseline shift between $-2.27$ and pure-log $F_{2\times}=4.0$ ($-2.3916$), we scale $-2.27$ multiplicatively by $F_{\text{He23}}(185)/F_{\log}(185)$, yielding $-2.1948$ ($\beta_F=0.12$) and $-2.1640\text{ W m}^{-2}$ ($\beta_F=0.175$). LGM feedback shift $\delta\alpha_{\text{LGM}}$ is tested as: (i) $0$ (no LGM pattern adjustment: `M4`, `M4b`, `M4c`), (ii) $\mathcal{N}(+0.37, 0.23^2)$ (Cooper 5-AGCM/4-recon total $\Delta\lambda$: `M3`, `M5`, `M5c`), and (iii) $\mathcal{N}(+0.51, 0.23^2)$ (Cooper SI Table S3 / Fig. S9 pattern-only $\Delta\lambda_{\text{PatternOnly}}$: `M3p`, `M5p`, `M5pc`).
- **DeepMIP random-intercept likelihood:** Baseline uses the 4 multi-transition models ($n=10$ transitions excl. CESM1.2 $\times 6\to\times 9$, $11$ incl. $\times 9$), with Eocene intercept $\alpha_m \sim \mathcal{N}(\alpha_0, \tau_m^2)$ analytically marginalized out (default $\tau_m = 0.8\text{ W m}^{-2}\text{ K}^{-1}$) and per-step $\sigma_k = \max(0.15|\alpha_k|, 0.15)$. Sensitivity to $\tau_m=5.0$, $25\%$ step error, 6-model inclusion (adding IPSL & NorESM), 3-step prose/NetCDF GFDL, and Table S1 TOA correction is reported in §5.1.
- **Prior on $\alpha_0$:** weak $\mathcal{N}(-1.25, 1.5^2)$. Five priors on $\gamma$: $\mathcal{N}(0.1,0.1^2)$ (S20), $\mathcal{N}(0,0.1^2)$, $\mathcal{N}(0,0.2^2)$, $\mathcal{N}(0,0.05^2)$, and $U[-0.5,0.5]$.

### 5.1 Global-Linear Posterior for $\gamma$ (median [5%, 95%], $P(\gamma>0)$)

| Model | $\mathcal{N}(0.1,0.1^2)$ (S20) | $\mathcal{N}(0,0.1^2)$ | $\mathcal{N}(0,0.2^2)$ (weak) | $U[-0.5,0.5]$ |
|---|---:|---:|---:|---:|
| `M1` Hist(no pat)+LGM(log) | $+0.0708\ [-0.0749,+0.2217]$ (0.786) | $-0.0083\ [-0.1515,+0.1383]$ (0.463) | $-0.0160\ [-0.2363,+0.2215]$ (0.453) | $-0.0216\ [-0.3200,+0.3262]$ (0.455) |
| `M2` Hist(pat)+LGM(log) | $+0.0986\ [-0.0515,+0.2506]$ (0.860) | $+0.0152\ [-0.1342,+0.1656]$ (0.566) | $+0.0419\ [-0.2018,+0.2922]$ (0.611) | $+0.0918\ [-0.2657,+0.4217]$ (0.662) |
| `M3` +Cooper total ($-0.37$)+He23($0.175$) | $+0.1140\ [-0.0366,+0.2657]$ (0.893) | $+0.0301\ [-0.1203,+0.1809]$ (0.629) | $+0.0817\ [-0.1659,+0.3307]$ (0.706) | $+0.1696\ [-0.1942,+0.4516]$ (0.781) |
| `M3p` +Cooper pat-only ($-0.51$)+He23($0.175$) | $+0.1202\ [-0.0302,+0.2716]$ (0.906) | $+0.0365\ [-0.1139,+0.1870]$ (0.655) | $+0.0982\ [-0.1490,+0.3449]$ (0.744) | $+0.1985\ [-0.1599,+0.4593]$ (0.822) |
| `M4` +He23($0.175$)+DeepMIP (no $\times 9$) | $+0.0034\ [-0.0271,+0.0340]$ (0.572) | $-0.0001\ [-0.0305,+0.0305]$ (0.499) | $-0.0001\ [-0.0309,+0.0310]$ (0.499) | $-0.0000\ [-0.0310,+0.0311]$ (0.499) |
| `M4b` +He23($0.12$)+DeepMIP (no $\times 9$) | $+0.0117\ [-0.0174,+0.0410]$ (0.745) | $+0.0085\ [-0.0205,+0.0378]$ (0.685) | $+0.0087\ [-0.0207,+0.0384]$ (0.688) | $+0.0088\ [-0.0207,+0.0386]$ (0.688) |
| `M4c` +He23($0.175$)+DeepMIP (**incl. $\times 9$**) | $+0.0247\ [+0.0010,+0.0485]$ (0.957) | $+0.0227\ [-0.0010,+0.0465]$ (0.943) | $+0.0230\ [-0.0009,+0.0470]$ (0.944) | $+0.0231\ [-0.0008,+0.0471]$ (0.945) |
| `M5` +Cooper total ($-0.37$)+He23+DeepMIP | $+0.0071\ [-0.0237,+0.0379]$ (0.648) | $+0.0036\ [-0.0271,+0.0344]$ (0.577) | $+0.0037\ [-0.0274,+0.0349]$ (0.578) | $+0.0037\ [-0.0275,+0.0350]$ (0.578) |
| `M5p` +Cooper pat-only ($-0.51$)+He23+DeepMIP | $+0.0088\ [-0.0219,+0.0395]$ (0.681) | $+0.0053\ [-0.0254,+0.0361]$ (0.612) | $+0.0054\ [-0.0256,+0.0366]$ (0.614) | $+0.0055\ [-0.0257,+0.0368]$ (0.614) |
| `M5c` +Cooper total ($-0.37$)+DeepMIP (**incl. $\times 9$**) | $+0.0272\ [+0.0034,+0.0511]$ (0.971) | $+0.0251\ [+0.0013,+0.0490]$ (0.959) | $+0.0255\ [+0.0016,+0.0495]$ (0.961) | $+0.0257\ [+0.0016,+0.0497]$ (0.961) |
| `M5pc` +Cooper pat-only ($-0.51$)+DeepMIP (**incl. $\times 9$**) | $+0.0282\ [+0.0045,+0.0520]$ (0.975) | $+0.0262\ [+0.0025,+0.0499]$ (0.965) | $+0.0266\ [+0.0027,+0.0505]$ (0.967) | $+0.0267\ [+0.0028,+0.0508]$ (0.967) |
| `M6` Hist+LGM+DeepMIP (all log, no $\times 9$) | $+0.0299\ [+0.0023,+0.0576]$ (0.963) | $+0.0271\ [-0.0005,+0.0548]$ (0.947) | $+0.0277\ [-0.0002,+0.0557]$ (0.949) | $+0.0279\ [-0.0001,+0.0560]$ (0.950) |
| `M7` Tierney $\Delta T$ ($-6.1\pm 0.2$), as `M4` | $+0.0036\ [-0.0268,+0.0340]$ (0.577) | $+0.0002\ [-0.0301,+0.0306]$ (0.505) | $+0.0002\ [-0.0305,+0.0310]$ (0.505) | $+0.0002\ [-0.0306,+0.0311]$ (0.505) |
| `M8` Annan $\Delta T$ ($-5.0\pm 1.0$), as `M4` | $+0.0052\ [-0.0256,+0.0363]$ (0.610) | $+0.0017\ [-0.0291,+0.0327]$ (0.537) | $+0.0018\ [-0.0295,+0.0332]$ (0.537) | $+0.0018\ [-0.0296,+0.0334]$ (0.537) |

*(Corresponding $\alpha_0$ medians under $\mathcal{N}(0,0.2^2)$: `M4` $-1.2104\ [-1.6472,-0.8089]$, `M5` $-1.3459\ [-1.8000,-0.9076]$, `M5p` $-1.4076\ [-1.8581,-0.9714]$, `M6` $-1.2102\ [-1.6595,-0.7995]\text{ W m}^{-2}\text{ K}^{-1}$. Tight prior $\mathcal{N}(0,0.05^2)$ yields `M4` $-0.0001\ [-0.0291,+0.0291]$, `M5` $+0.0033\ [-0.0260,+0.0325]$, `M5p` $+0.0048\ [-0.0244,+0.0341]$. `LambdaBayes` Euclidean Jacobian check on `M2` + $\mathcal{N}(0.1,0.1^2)$ shifts $\gamma$ slightly upward from $+0.0986$ ($P>0=0.860$) to $+0.1043\ [-0.0456,+0.2561]$ ($0.8735$), a minor $+0.0057$ bias. Additional Cooper pattern-only sensitivities under $\mathcal{N}(0,0.2^2)$ excl. $\times 9$: scaled 5-AGCM ratio $\Delta\lambda = -0.405\pm 0.23$ gives $+0.0041\ [-0.0270,+0.0353]$ ($+0.0258\ [+0.0018,+0.0498]$ incl. $\times 9$); Cooper SM Fig. S4 doubled uncertainty ($\Delta\lambda_{\text{PatternOnly}} = -0.51\pm 0.46$) lowers `M5p` to $+0.0022\ [-0.0297,+0.0341]$ ($P>0=0.5443$); combining pattern-only $-0.51\pm 0.23$ with $\beta_F=0.12$ gives $+0.0138\ [-0.0158,+0.0436]$ ($0.7790$), and with purely logarithmic forcing ($\beta_F=0$) gives $+0.0323\ [+0.0043,+0.0604]$ ($0.9712$), illustrating that He23 forcing alone removes $-0.0269\text{ W m}^{-2}\text{ K}^{-2}$ from the pattern-adjusted slope.)*

**DeepMIP structural & hyperparameter sensitivities ($\mathcal{N}(0,0.2^2)$ prior; median [5%, 95%], $P(\gamma>0)$):**

| Variant | `M4` (no LGM pat) | `M5` (Cooper total $-0.37$) | `M5p` (Cooper pat-only $-0.51$) | `M6` (pure log) |
|---|---:|---:|---:|---:|
| Baseline (4 mod, 4-step GFDL NC, $\tau_m=0.8$, 15%) | $-0.0001\ [-0.0309,+0.0310]$ (0.499) | $+0.0037\ [-0.0274,+0.0349]$ (0.578) | $+0.0054\ [-0.0256,+0.0366]$ (0.614) | $+0.0277\ [-0.0002,+0.0557]$ (0.949) |
| 6 models (+IPSL & NorESM, $\tau_m=0.8$, 15%) | $-0.0004\ [-0.0306,+0.0301]$ (0.491) | $+0.0039\ [-0.0267,+0.0347]$ (0.583) | $+0.0059\ [-0.0247,+0.0366]$ (0.624) | $+0.0274\ [-0.0001,+0.0551]$ (0.950) |
| 6 models (+IPSL & NorESM, $\tau_m=5.0$, 15%) | $-0.0042\ [-0.0382,+0.0297]$ (0.419) | $-0.0032\ [-0.0371,+0.0308]$ (0.439) | $-0.0027\ [-0.0367,+0.0312]$ (0.447) | $+0.0261\ [-0.0040,+0.0563]$ (0.924) |
| 4 models, uninformative $\tau_m=5.0$, 15% | $-0.0043\ [-0.0383,+0.0297]$ (0.418) | $-0.0033\ [-0.0373,+0.0308]$ (0.437) | $-0.0029\ [-0.0369,+0.0312]$ (0.445) | — |
| 4 models, $\tau_m=5.0$, 25% step error | $-0.0009\ [-0.0550,+0.0532]$ (0.489) | $+0.0016\ [-0.0525,+0.0557]$ (0.519) | $+0.0026\ [-0.0515,+0.0567]$ (0.532) | — |
| 4 models, 3-step prose GFDL ($\times 1\to\times 3, \times 3\to\times 4, \times 4\to\times 6$) | $+0.0012\ [-0.0318,+0.0345]$ (0.525) | $+0.0056\ [-0.0278,+0.0392]$ (0.609) | $+0.0076\ [-0.0257,+0.0411]$ (0.647) | $+0.0282\ [-0.0017,+0.0584]$ (0.940) |
| 4 models, 3-step NC GFDL (skipping $\times 2$) | $-0.0011\ [-0.0338,+0.0319]$ (0.479) | $+0.0032\ [-0.0299,+0.0365]$ (0.564) | $+0.0052\ [-0.0278,+0.0384]$ (0.603) | $+0.0259\ [-0.0037,+0.0557]$ (0.926) |
| 4 models, Table S1 TOA-imbalance adjusted | $+0.0089\ [-0.0216,+0.0397]$ (0.685) | $+0.0128\ [-0.0180,+0.0438]$ (0.753) | $+0.0145\ [-0.0163,+0.0454]$ (0.781) | $+0.0378\ [+0.0097,+0.0662]$ (0.987) |

*(Note: Table S1 TOA-imbalance adjustment uses $\alpha_k = (\Delta N_{\text{S1}} - \Delta F_k)/\Delta T_k$, which shifts medians upward by $\sim +0.009$ primarily from CESM1.2's $+0.66\text{ W m}^{-2}$ TOA jump on $\times 3\to\times 6$; because DeepMIP TOA residuals mix equilibration drift with state-dependent energy non-conservation, $\Delta N=0$ with $\pm 15\%$–$25\%$ step error remains our baseline. Cooper's $\zeta\sim\mathcal{N}(0.06,0.2)$ and $F_{2\times}=3.7\text{ W m}^{-2}$ shift posteriors by $\le 0.0007$; Zelinka 2020's CMIP6 first-run vs multi-run average differs by $0.0009$ across 7/53 models.)*

### 5.2 Piecewise-Linear 3D Posterior ($\alpha_0, \gamma_{\text{cold}}, \gamma_{\text{warm}}$)

Decoupling $\gamma_{\text{cold}}$ (LGM) from $\gamma_{\text{warm}}$ (historical + DeepMIP, excl. $\times 9$; weak $\mathcal{N}(0,0.2^2)$ priors on both slopes; unclipped grid $\gamma_{\text{cold}}\in[-0.80,+0.85]$, $\gamma_{\text{warm}}\in[-0.40,+0.45]$):

- **`M4` (no LGM pattern, He23 $\beta_F=0.175$):** $\alpha_0 = -1.1301\ [-1.6751,-0.5848]$, $\gamma_{\text{cold}} = +0.0667\ [-0.1439,+0.3011]$ ($\text{sd}=0.1355$), $\gamma_{\text{warm}} = -0.0030\ [-0.0361,+0.0299]$ ($\text{sd}=0.0199$).
- **`M5` (Cooper total $-0.37\pm 0.23$, He23 $\beta_F=0.175$):** $\alpha_0 = -1.1896\ [-1.7421,-0.6374]$, $\gamma_{\text{cold}} = +0.1230\ [-0.0958,+0.3587]$ ($\text{sd}=0.1384$), $\gamma_{\text{warm}} = -0.0018\ [-0.0348,+0.0314]$ ($\text{sd}=0.0199$).
- **`M5p` (Cooper pattern-only $-0.51\pm 0.23$, He23 $\beta_F=0.175$):** $\alpha_0 = -1.2141\ [-1.7676,-0.6609]$, $\gamma_{\text{cold}} = +0.1462\ [-0.0712,+0.3797]$ ($\text{sd}=0.1373$), $\gamma_{\text{warm}} = -0.0013\ [-0.0344,+0.0319]$ ($\text{sd}=0.0199$).

![Bayesian posteriors across structural models and cold vs warm regimes](fig2_bayesian_posteriors_and_regimes.png)

### 5.3 Structural, Forcing-Range, and Leave-One-Model-Out Robustness

Eight additional diagnostics under the weak $\mathcal{N}(0,0.2^2)$ prior (excl. CESM1.2 $\times 6\to\times 9$ unless noted; Fig. 3) test whether the near-zero forcing- and pattern-adjusted bound is sensitive to model weighting, likelihood formulation, glacial forcing extrapolation, uncertainty in $\beta_F$, or inter-GCM slope heterogeneity / heavy-tailed transition errors, and quantify evidence-line information weights and implied ECS amplification:

1. **Leave-One-Model-Out (LOMO) across the 4 DeepMIP models ($\beta_F=0.175$):** Every 3-model subset still yields 90% credible intervals straddling zero:
   - Drop CESM1.2: `M4` $+0.0033\ [-0.0322,+0.0390]$ ($P>0=0.5599$), `M5p` $+0.0093\ [-0.0264,+0.0452]$ ($0.6665$).
   - Drop GFDL CM2.1: `M4` $-0.0008\ [-0.0402,+0.0390]$ ($0.4866$), `M5p` $+0.0070\ [-0.0329,+0.0470]$ ($0.6133$).
   - Drop HadCM3B: `M4` $-0.0127\ [-0.0453,+0.0202]$ ($0.2625$), `M5p` $-0.0072\ [-0.0401,+0.0259]$ ($0.3603$).
   - Drop COSMOS: `M4` $+0.0135\ [-0.0205,+0.0478]$ ($0.7431$), `M5p` $+0.0195\ [-0.0147,+0.0538]$ ($0.8256$).
2. **Step-subdivision invariance & cumulative level-based likelihood:** Weighting each DeepMIP model by $1/(n_m-1)$ so GFDL's four steps receive the same within-model dof weight as two-step models gives `M4` $-0.0005\ [-0.0363,+0.0356]$ ($0.4917$) and `M5p` $+0.0063\ [-0.0298,+0.0426]$ ($0.6131$). Formulating the DeepMIP energy balance directly at all simulation levels via orthonormal Helmert contrasts (exact invariance to level ordering and basis rotation verified to $\le 3.6\times 10^{-15}$, eliminating adjacent-step temperature-error correlation) gives `M4` $+0.0023\ [-0.0537,+0.0583]$ ($0.5264$) and `M5p` $+0.0060\ [-0.0500,+0.0620]$ ($0.5701$) at uninformative $\tau_m=5.0$ (`+0.0093` and `+0.0210` at $\tau_m=0.8$, reflecting stronger downweighting of COSMOS's short $1.73\text{ K}$ step in flux space; incl. $\times 9$ gives `M5p` $+0.0320\ [-0.0073,+0.0713]$ at $\tau_m=5.0$).
3. **Asymmetric (warm-only) $\beta_F$ and baseline $F_{2\times}(280)$ checks:** Applying He23 $\beta_F=0.175$ *only* to DeepMIP warm states ($\text{CO}_2>280\text{ ppm}$) while keeping LGM ($185\text{ ppm}$) at BG14 ($\beta_F=0.0376$) or pure logarithmic ($\beta_F=0$) shifts `M4` by $\le 0.0003$ ($+0.0001$ / $+0.0002$) and `M5p` by $\le 0.0003$ ($+0.0056$ / $+0.0057$), demonstrating that the global-linear Bayesian bound is driven by non-logarithmic forcing on the warm Eocene side (overlapping He et al.'s $1\times\text{–}4\times\text{CO}_2$ range) rather than glacial extrapolation, because LGM non-$\text{CO}_2$ forcing uncertainty ($\pm 2.0\text{ W m}^{-2}$) swamps the $0.11\text{ W m}^{-2}$ LGM $\text{CO}_2$ shift. Varying DeepMIP baseline $F_{2\times}(280)$ across $3.50, 3.70, 3.93\text{ (IPCC AR6)}, 4.00\text{ W m}^{-2}$ leaves `M5p` virtually unchanged ($+0.0054$ to $+0.0055$) and `M4` within $[-0.0001,+0.0009]$; marginalizing independent per-model $F_{2\times,m}\sim\mathcal{N}(3.93,0.45^2)$ via 16-point Gauss–Hermite quadrature yields nearly identical bounds (`M4` $+0.0004\ [-0.0302,+0.0312]$, $P>0=0.5084$; `M5p` $+0.0057\ [-0.0251,+0.0367]$, $P>0=0.6197$).
4. **Propagating $\beta_F$ uncertainty (trapezoidal mixture of normalized posteriors):** Marginalizing over He et al.'s direct $\Delta T_{2\times}$ range $\beta_F\sim U[0.15,0.20]$ gives `M4` $-0.0000\ [-0.0312,+0.0312]$, `M5` $+0.0037\ [-0.0277,+0.0351]$, `M5p` $+0.0055\ [-0.0260,+0.0368]$ (`M5pc` $+0.0266\ [+0.0026,+0.0506]$); over the broader propagation range $\beta_F\sim U[0.12,0.20]$ gives `M4` $+0.0024\ [-0.0288,+0.0335]$, `M5` $+0.0061\ [-0.0254,+0.0373]$, `M5p` $+0.0078\ [-0.0237,+0.0390]$ ($P>0=0.6597$; `M5pc` $+0.0280\ [+0.0039,+0.0520]$); and even spanning BG14 through He23 ($U[0.04,0.20]$) gives `M4` $+0.0089\ [-0.0237,+0.0402]$ and `M5p` $+0.0140\ [-0.0186,+0.0453]$ ($0.7629$).
5. **Cooper 3-AGCM $\times$ 4-reconstruction pattern-only distribution (`−0.5106 ± 0.2681`):** Gives `M5p` $= +0.0049\ [-0.0263,+0.0362]$ ($P>0=0.6019$), within $0.0005$ of Cooper Fig. S9's $\mathcal{N}(-0.51,0.23^2)$.
6. **Exact Bayes factors ($B_{01} = p(D\mid\gamma=0)/p(D\mid\gamma\ne 0)$) & smooth quadratic curvature ($\alpha(T)=\alpha_0+\gamma_1 T+\gamma_2 T^2$):**
   - Verified identically by direct marginal evidence integration and Savage–Dickey density ratios ($<10^{-3}$ agreement), the forcing- and pattern-adjusted models (excl. $\times 9$) actively favor constant feedback $\gamma=0$ over global-linear $\gamma\sim\mathcal{N}(0,\sigma_\gamma^2)$ across all three symmetric prior scales ($\sigma_\gamma=0.2, 0.1, 0.05$): `M4` $B_{01}=10.68, 5.41, 2.84$; `M5` $B_{01}=10.39, 5.27, 2.77$; `M5p` $B_{01}=10.18, 5.16, 2.72$. By contrast, pure-log `M6p` ($B_{01}=1.93, 1.01, 0.61$) and $\times 9$-included `M5pc` ($B_{01}=2.56, 1.33, 0.75$) remain inconclusive under $\sigma_\gamma=0.05\text{–}0.10$.
   - Allowing smooth quadratic curvature ($\gamma_2\sim\mathcal{N}(0,0.005^2)$, unclipped 3D grid) tests whether the multi-model data support CESM2's strong concave-up curvature ($\gamma_2=+0.00631\text{ W m}^{-2}\text{ K}^{-3}$ for EA24 $\beta_F=0.175$ over $[-10,+15]\text{ K}$). Excluding $\times 9$, the multi-model upper 95% bound on $\gamma_2$ is $+0.0019$ (`M4`: $\gamma_2=-0.0028\ [-0.0077,+0.0019]$, $B_{\text{quad/lin}}=0.911$) and $+0.0005$ (`M5p`: $\gamma_2=-0.0042\ [-0.0091,+0.0005]$, $B_{\text{quad/lin}}=1.664$). Even **including** CESM1.2 $\times 6\to\times 9$, the quadratic fit gives `M4c` $\gamma_1(0)=-0.0097\ [-0.0772,+0.0595]$, $\gamma_2=+0.0015\ [-0.0015,+0.0044]$ ($B_{\text{quad/lin}}=0.516$) and `M5pc` $\gamma_1(0)=+0.0107\ [-0.0587,+0.0810]$, $\gamma_2=+0.0007\ [-0.0023,+0.0038]$ ($B_{\text{quad/lin}}=0.394$)—showing that near-preindustrial slope stays compatible with zero even with $\times 9$ included and ruling out EA24's $+0.00631$ global curvature at $>95\%$ credibility.
7. **Inter-GCM slope heterogeneity (random slopes) & outlier-robust Student-$t$ DeepMIP likelihood (all 11 transitions, no manual $\times 9$ exclusion):** To test whether the positive shift when including CESM1.2 $\times 6\to\times 9$ (`M5pc` $+0.0266\ [+0.0027,+0.0505]$) is an artifact of forcing all four GCMs to share an identical slope under Gaussian transition errors, we extend the DeepMIP likelihood in two independent ways (both verified against `scipy` reference integrators to $\le 3.5\times 10^{-13}$):
   - *Hierarchical random slopes:* Adding centered per-model slope deviations $v_m\sim\mathcal{N}(0,\tau_\gamma^2)$ (exact closed-form covariance $D_m + \tau_m^2\mathbf{1}\mathbf{1}^\top + \tau_\gamma^2(x_m-\bar{x}_m)(x_m-\bar{x}_m)^\top$, marginalizing $\tau_\gamma\sim\text{HalfNormal}(0.05)$) keeps $\gamma=0$ inside the 90% credible interval even **with** CESM1.2 $\times 6\to\times 9$ included: at $\tau_m=0.8$, `M4c` $=+0.0198\ [-0.0169,+0.0559]$ ($P>0=0.8248$, $\tau_\gamma$ median $0.0339$, $B_{\text{rs/fe}}=1.224$) and `M5pc` $=+0.0274\ [-0.0080,+0.0668]$ ($0.9029$, $\tau_\gamma=0.0345$, $B_{\text{rs/fe}}=1.217$); at $\tau_m=5.0$, `M4c` $=+0.0186\ [-0.0296,+0.0636]$ ($0.7646$) and `M5pc` $=+0.0208\ [-0.0259,+0.0673]$ ($0.7924$, $\tau_\gamma=0.0363$, $B_{\text{rs/fe}}=1.353$). Excluding $\times 9$ gives `M4` $+0.0035\ [-0.0343,+0.0451]$ (`-0.0022` at $\tau_m=5.0$) and `M5p` $+0.0126\ [-0.0260,+0.0588]$ (`+0.0004` at $\tau_m=5.0$). Under a broader $\tau_\gamma\sim\text{HalfNormal}(0.10)$ incl. $\times 9$, `M5pc` gives $+0.0293\ [-0.0099,+0.0765]$ ($\tau_m=0.8$) and $+0.0215\ [-0.0356,+0.0845]$ ($\tau_m=5.0$).
   - *Heavy-tailed Student-$t$ transitions:* Replacing Gaussian step errors with Student-$t$ ($\nu=4$ or $3$, verified in the $\nu\to\infty$ limit to $2.56\times 10^{-13}$) likewise keeps zero inside the 90% CI across **all 11 transitions** without manual $\times 9$ exclusion: at $\nu=4$, `M4c` $=+0.0230\ [-0.0089,+0.0526]$ ($P>0=0.8874$) and `M5pc` $=+0.0284\ [-0.0029,+0.0580]$ ($0.9348$); at $\nu=3$, `M4c` $=+0.0228\ [-0.0109,+0.0535]$ ($0.8729$) and `M5pc` $=+0.0286\ [-0.0042,+0.0594]$ ($0.9269$). Excluding $\times 9$ yields `M4` $+0.0007\ [-0.0342,+0.0374]$ and `M5p` $+0.0079\ [-0.0276,+0.0457]$ at $\nu=4$ (`+0.0009` and `+0.0085` at $\nu=3$).
8. **Evidence-line information decomposition & forcing-vs-feedback ECS amplification:**
   - *Leave-One-Evidence-Line-Out precision ($1/\text{Var}(\gamma)$) & Kullback–Leibler divergence on `M5p` ($\mathcal{N}(0,0.2^2)$):* Relative to the prior ($\text{prec}=27.4$), Historical alone ($27.5$, $\text{KL}=0.000\text{ nats}$), LGM alone ($31.1$, $0.015\text{ nats}$), and Historical+LGM (`M3p`: $+0.0982\ [-0.1490,+0.3449]$, $\text{prec}=45.0$, $0.183\text{ nats}$) supply only $1.6\%$ of the full joint precision ($2810.3$, $99.0\%$ contraction, $\text{KL}=1.853\text{ nats}$). DeepMIP alone (excl. $\times 9$: $-0.0051\ [-0.0391,+0.0289]$, $\text{prec}=2354.7$, $1.766\text{ nats}$) supplies $83.8\%$ of total precision, while anchoring DeepMIP with LGM (`LGM+DeepMIP`: $+0.0061\ [-0.0251,+0.0373]$, $\text{prec}=2791.4$) adds the remaining lever-arm synergy. Even DeepMIP alone *including* $\times 9$ straddles zero ($+0.0226\ [-0.0027,+0.0479]$).
   - *Posterior forcing-vs-feedback ECS amplification (AR6 $F_{2\times}=3.93\text{ W m}^{-2}$):* Propagating the full 2D posterior $p(\alpha_0,\gamma\mid D)$ gives preindustrial $\text{ECS}_{\text{PI}} = 3.25\ [2.38,4.85]\text{ K}$ (`M4`), $2.91\ [2.18,4.32]\text{ K}$ (`M5`), and $2.79\ [2.11,4.05]\text{ K}$ (`M5p`), with feedback-only glacial-to-$2\times\text{CO}_2$ ratio $\text{ECS}_{\text{fb}}(+3\text{ K})/\text{ECS}_{\text{fb}}(-6\text{ K}) = 1.000\ [0.766,1.248]$ (`M4`) and $1.035\ [0.830,1.252]$ (`M5p`, directly consistent with Da et al. 2025's $3.7/3.3=1.12$). Over $+3\text{ K}$ (~1 doubling above PI), He23 forcing non-logarithmicity alone amplifies local sensitivity by $+17.5\%$, compared with $+0.0\%\ [-7.8\%,+8.3\%]$ (`M4`) and $+1.2\%\ [-5.7\%,+8.4\%]$ (`M5p`; total $+18.9\%\ [+10.8\%,+27.4\%]$) from true feedback temperature dependence—and even under fixed-slope `M5pc` (incl. $\times 9$), forcing ($+17.5\%$) is three times larger than feedback ($+5.8\%\ [+0.6\%,+12.3\%]$). Across $+10\text{ K}$ (PI to Eocene $4\times\text{CO}_2$), forcing amplifies sensitivity by $+38.1\%$ versus $+4.0\%\ [-16.7\%,+34.9\%]$ from feedback in `M5p` ($+0.0\%\ [-22.0\%,+34.1\%]$ in `M4`), whereas ignoring non-logarithmic forcing (`M6`) misattributes $+29.4\%\ [+0.0\%,+95.6\%]$ to feedback.

![Continuous beta_F sensitivity and M5p structural/LOMO robustness](fig3_robustness_beta_and_lomo.png)

---

## 6. Numerical Convergence and Validation

All checks on `M5p` (Cooper Table S3 pattern-only $-0.51\pm 0.23$, corrected 4-step GFDL DeepMIP) + $\mathcal{N}(0,0.2^2)$ (trapezoidal quadrature and exact endpoint interpolation for $P(\gamma>0)$):

1. **2D grid refinement:**

   | Grid | $\gamma$ mean | $\gamma$ sd | p05 | p50 | p95 | $P(\gamma>0)$ |
   |---|---:|---:|---:|---:|---:|---:|
   | `101×101` | $+0.0055$ | $0.0189$ | $-0.0272$ | $+0.0054$ | $+0.0380$ | $0.6111$ |
   | `201×201` | $+0.0055$ | $0.0189$ | $-0.0259$ | $+0.0055$ | $+0.0369$ | $0.6131$ |
   | `401×401` | $+0.0055$ | $0.0189$ | $-0.0256$ | $+0.0054$ | $+0.0366$ | $0.6135$ |
   | `801×801` | $+0.0055$ | $0.0189$ | $-0.0256$ | $+0.0054$ | $+0.0365$ | $0.6137$ |

2. **Gauss–Hermite order (`32, 64, 128`):** Identical to all 4 decimal places (`mean=0.0055`, `sd=0.0189`, `p05=-0.0256`, `p50=0.0054`, `p95=0.0366`, `P>0=0.6135`); independently verified against `scipy.integrate.quad` to $<10^{-12}$.
3. **Independent 4-chain RWM MCMC** (exact cross-check assertion `|scalar_lp - vec_lp| < 1e-12` passed):

   | Steps/chain | Accept | $\alpha_0$ $\hat{R}$ / ESS | $\gamma$ mean / sd | p05 / p50 / p95 | $\gamma$ $\hat{R}$ / ESS |
   |---:|---:|---:|---:|---:|---:|
   | 10,000 | 0.2162 | 1.00097 / 1,328 | $+0.0057$ / $0.0190$ | $-0.0251$ / $+0.0057$ / $+0.0370$ | 1.00025 / 3,938 |
   | 20,000 | 0.2164 | 1.00119 / 2,726 | $+0.0058$ / $0.0192$ | $-0.0258$ / $+0.0060$ / $+0.0374$ | 1.00009 / 7,965 |
   | 40,000 | 0.2159 | 1.00091 / 5,446 | $+0.0055$ / $0.0189$ | $-0.0254$ / $+0.0055$ / $+0.0370$ | 1.00012 / 15,954 |
   | 80,000 | 0.2169 | 1.00022 / 11,517 | $+0.0054$ / $0.0189$ | $-0.0255$ / $+0.0054$ / $+0.0364$ | 1.00015 / 31,901 |

   Agrees with `grid_801` to $\le 0.0001$ on every reported summary statistic.
4. **EA24 TLS half-window (`hw = 2, 3, 4, 5 K`):** `[-6,0)` $-0.0512 \to -0.0211 \to -0.0103 \to -0.0004$; `[0,+6)` $+0.1764 \to +0.1751 \to +0.1563 \to +0.1382$; `[0,+15)` $+0.0712 \to +0.0750 \to +0.0815 \to +0.0881$.
5. **EA24 scaled constrained polynomial degree (`deg = 8, 10, 12, 14`):** `alpha_0` $-1.5494, -1.5552, -1.5651, -1.5584$; `[-6,0)` $+0.0157, +0.0172, +0.0126, +0.0133$; `[0,+6)` $+0.1651, +0.1722, +0.1788, +0.1735$; `[0,+15)` $+0.0530, +0.0480, +0.0517, +0.0522$.
6. **Posterior predictive checks (PPC, $\mathcal{N}(0,0.2^2)$ prior):** All four primary models show tight data-model consistency across Historical, LGM, and 4-model DeepMIP (`M4`: $z_{\text{hist}}=+0.21$, $z_{\text{LGM}}=+0.45$, DeepMIP $\chi^2=6.69/6\text{ dof}=1.12$; `M5`: $+0.39$, $+0.91$, $6.82/6=1.14$; `M5p`: $+0.47$, $+1.08$, $6.90/6=1.15$; `M6`: $+0.19$, $+0.27$, $5.59/6=0.93$). Evaluated out of sample against Cooper Table S3's direct AGCM temperature-dependence residual ($\Delta\lambda_T = +0.0438\text{ W m}^{-2}\text{ K}^{-1}$ over $\Delta T_{\text{mid}}=4.088\text{ K}$), `M5p` predicts $+0.0221\ [-0.1047,+0.1496]\text{ W m}^{-2}\text{ K}^{-1}$ (and $+0.0270\ [-0.1280,+0.1830]$ over $5\text{ K}$ for Da et al. 2025), whereas pure-log `M6` predicts $+0.1132\ [-0.0008,+0.2277]\text{ W m}^{-2}\text{ K}^{-1}$.

---

## 7. Sources Opened and Scope Caveats

**Opened primary/public sources cited directly:**
- Eisenman, I. & Armour, K. C. (2024), *Nat. Commun.*, `10.1038/s41467-024-50406-w` (text + source data `fig1c/fig1w/fig2/fig3.txt` + `compute_feedbacks_EA24.m`).
- He, H., Kramer, R. J., Soden, B. J., & Jeevanjee, N. (2023), *Science* arXiv preprint (`IRF_2xCO2` +24%/+29%, `ΔT_2x` +15–20%/doubling, AMIP vs PI `+0.29/+0.38`).
- Cooper, V. T. et al. (2024), *Sci. Adv.* 10, `eadk9461`, `10.1126/sciadv.adk9461` (EuropePMC XML + Supplementary Materials `sciadv.adk9461_sm.v2.pdf` Tables S1–S3, Text S4, Figs. S8–S9 + public AGCM output archive `github.com/vtcooper/cooper_etal_2024_LGMpattern` / `doi:10.5281/zenodo.10651822`).
- Marvel, K. & Webb, M. (2025), *Earth Syst. Dynam.* 16, 317–332, `10.5194/esd-16-317-2025` (XML/text + public `LambdaBayes/LinesOfEvidence-submitted.ipynb` cells 8, 14, 62–63, 71, 81 and `Meta_Analysis.ipynb` cell 41 for `-2.27` and total GHG SD `0.26`).
- Lunt, D. J. et al. (2021), *Clim. Past* 17, 203–227, `10.5194/cp-17-203-2021` (Copernicus XML/PDF + Supplement `cp-17-203-2021-supplement.zip`: Table S1, Figs. S5–S6, and `lunt_et_al_deepmip_2020_supp.tar.gz` NetCDF `tas`/`ts` fields for all 8 models).
- Da, J. et al. (2025), *Nat. Commun.*, `10.1038/s41467-025-61941-5` (PubMed PMID `40675993` title and abstract only; full article text not opened).
- Zelinka, M. D. et al. (2020) CMIP5/CMIP6 forcing/feedback/ECS JSON bundle (`cmip56_forcing_feedback_ecs.json`).

**Secondary/unopened references (cited only via opened papers above):** IPCC AR6 WGI Ch. 7, Sherwood et al. / WCRP20 (2020; inputs via Cooper 2024 Eq. 6, Marvel & Webb 2025, and `LambdaBayes`), Byrne & Goldblatt (2014; interpolated in EA24).

**Weakest step:** Extrapolating He et al. (2023)'s $\beta_F \in [0.12, 0.20]$ (diagnosed from transient modern-to-$4\times\text{CO}_2$ `1pctCO2` simulations) to equilibrated Eocene ($\times 1\text{–}\times 9$) base states (and, for the EA24 CESM2 cold continuum, down to glacial $\text{CO}_2$, though §5.3 shows the global-linear Bayesian bound shifts by $\le 0.0003$ if LGM stays logarithmic), combined with (a) limited model coverage of Cooper et al. (2024)'s Table S3 pattern-only separation (3 NCAR AGCMs with LGMR, lumping sea-ice feedbacks into $\Delta\lambda_T$ and yielding opposing signs of $\Delta\lambda_T$ between CAM4 and CAM5/CAM6), (b) the strong leverage of the single CESM1.2 $\times 6\to\times 9$ transition on global-linear sign certainty ($P(\gamma>0)=0.614 \to 0.967$ for `M5p`), and (c) EA24's single-model transient setup. A definitive answer requires online double-call $\text{IRF}$ diagnostics and equilibrated slab/coupled runs across multiple CMIP7-class models spanning glacial through $8\times\text{CO}_2$ climates with explicit SST-pattern and sea-ice decomposition.

---

## 8. Reproducibility

Files in this submission folder:
- [analyze_state_dep_feedback.py](file://analyze_state_dep_feedback.py)
- [results_summary.json](file://results_summary.json)
- [fig1_alpha_continuum_and_forcing.png](file://fig1_alpha_continuum_and_forcing.png)
- [fig2_bayesian_posteriors_and_regimes.png](file://fig2_bayesian_posteriors_and_regimes.png)
- [fig3_robustness_beta_and_lomo.png](file://fig3_robustness_beta_and_lomo.png)
- [verification_report.md](file://verification_report.md)
- `data/`: `fig1c.txt`, `fig1w.txt`, `fig2.txt`, `fig3.txt`, `README.txt` (EA24), `cmip56_forcing_feedback_ecs.json` (Zelinka 2020), `deepmip_lunt2021_gm_tas.json` (Lunt et al. 2021 Supplement NetCDF & Table S1), `cooper2024_table_s3.json` (Cooper et al. 2024 SI Table S3 & public AGCM archive).

Exact single-core reproduction command (~131 s):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u analyze_state_dep_feedback.py
```
