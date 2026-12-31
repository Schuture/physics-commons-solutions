# Quantitative Reanalysis of Aging vs. Delayed-Memoryless Decay and Censored-MLE Scaling-Law Discriminability for Localized Turbulent Bands in Channel Flow (PC-010778)

## 1. Verdict, Scope, Published Baseline vs. New Contributions

**Verdict:** `partial` (strictly narrow statistical and stochastic-process reanalysis).

This document **does not** determine the asymptotic functional form of the characteristic decay lifetime $\tau(Re)$ of a fully localized turbulent band in plane Poiseuille (channel) flow (simple exponential vs. double-exponential vs. singular divergence). Only five published saturated or near-saturated Reynolds-number points exist over $Re \in [630, 670]$ (`Wu & Song 2026`, arXiv:2611.16263v1), and direct Navier–Stokes DNS beyond $Re \approx 670$ exceeds available computing resources (the authors note that resolving the scaling *"is out of the reach of our computation power"*).

### What is already published (prior baseline)

- **Wu & Song (2025, 2026)** already report approximately exponential (memoryless) post-transient survival curves for length-capped bands over $Re = 630\text{--}670$, find that mean lifetimes saturate with band length around $L \approx 110\text{--}140\,h$ at $Re = 640\text{--}660$, caution that their $Re = 670$ value (computed at $L = 110\,h$ rather than $140\,h$) may underestimate the saturated lifetime, and conclude qualitatively that the current $Re$ range and statistical uncertainties cannot distinguish between simple-exponential and super-exponential (or other) $\tau(Re)$ scaling laws.
- **Xu & Song (2022)** already measured length-dependent exponential lifetimes $\tau(L, Re)$ for shorter length-capped bands ($L = 38, 54, 69\,h$; $Re = 650\text{--}675$).
- **Mukund, Paranjape, Sitte, Yalnız & Hof (2025)** already report non-exponential aging of undamped turbulent stripes in laboratory channel experiments ($Re = 600, 620, 630$; Weibull $k = 5.9\text{--}9.5$) and localized DNS ($Re = 620$; $k = 8.7$), contrasting with memoryless decay in narrow periodic channel DNS ($Re = 730$, $k = 1.1$) and pipe flow.
- **Gomé, Tuckerman & Barkley (2020)** already established super-exponential (double-exponential) scaling for strongly confined bands in a narrow $24^\circ$ tilted periodic domain.

### What this reanalysis adds

Building on those published datasets (extracted directly from PDF vector graphics, with inferred sample/decay counts and reconstructed interval counts explicitly flagged where raw event tables are absent), we establish three self-contained, reproducible quantitative additions addressing **both** open questions in PC-010778:

1. **Vector-path extraction and forensic audit** across four primary papers, recovering exact inferred decay counts $r$ from published confidence intervals and flagging previously undocumented cross-figure/cross-paper discrepancies (Sections 2–3).
2. **Formal aging vs. delayed-memoryless tests and mechanistic decomposition** (addressing *"whether one characteristic lifetime exists at all near Re of about 650"*): formal right-censored Weibull MLE bounds on six Wu & Song (2026) post-$t_0$ length-capped survival curves using exact individual vector-extracted decay times (reproducing all six published MLE lifetimes to $0.001\%\text{--}0.20\%$; per-curve $k = 0.850\text{--}1.105$, excluding $k \ge 1.52$; pooled common-$k$ MLE $\hat k = 0.973$, 95% CI $[0.869, 1.084]$ across 246 decays); direct interval-censored multinomial model comparison on Mukund et al. (2025) Fig. 2(b,c) rejecting Wu & Song's proposed delayed-pure-exponential alternative even with free $(t_0, \tau_{\mathrm{mem}})$ and under overdispersion-adjusted QAIC ($\Delta\mathrm{QAIC} = +29.6\text{--}+88.1$, invariant to $N_w$ vs. $N_s$), while showing that a phenomenological Gompertz survival curve fits comparably to Weibull ($\Delta\mathrm{QAIC} = -2.83/-2.73$ at $Re = 630$) without claiming quantitative length-scale agreement with the saturating DNS hazard calibration (which has no single constant hazard length, and Mukund's Fig. 1 growth rate is an ensemble average of total turbulent length rather than one stripe's shrink speed); quantification of the $10\times\text{--}600\times$ survival excess when length-capped $\tau_{\mathrm{sat}}(Re)$ is extrapolated to $Re = 600\text{--}630$; a converged 1D Fokker–Planck PDE decomposing constant-drift geometric shrinkage ($\sim 31\text{--}60\%$ of $k - 1$ at $D = 0.3$, bounded above by the drift-speed-invariant $D = 0$ limit $k_{\mathrm{eff}} = 4.73$ or $44\text{--}76\%$ of $k - 1$ for $L_0 \sim U(120,240)$) from residual intrinsic aging; and a chipping-jump Monte Carlo model calibrated to Wu & Song (2026) Fig. 1(a) showing that undamped fluctuating bands above $L_c$ recover memoryless decay asymptotically (Section 4).
3. **Formal censored-MLE discriminability, five-point lack-of-fit audit, optimal censoring theorem, and DNS cost bounds** (quantifying the primary scaling-law open question): exact right-censored MLE model comparison across six candidate laws (validated on Gomé et al. 2020 as a positive control), showing that: (i) on the four verified length-saturated points ($Re = 630\text{--}660$), all six candidate laws fit well ($p_{\mathrm{GoF}} = 0.41\text{--}0.69$) and are indistinguishable ($\Delta\mathrm{AIC}(L2-L1) = +0.561$, log-quadratic $p = 0.43$); (ii) on the three Wu & Song (2026) points alone ($Re = 655\text{--}670$), simple exponential fits without significant deviation ($G^2 = 2.64, \mathrm{dof}=1, p = 0.104$; exact Type-I censored MC $p = 0.103$); and (iii) **on all five pooled points as used ($Re = 630\text{--}670$), a simple exponential is itself rejected ($G^2 = 13.98, \mathrm{dof}=3, p = 0.0029 \approx 0.003$; exact Type-I/Type-II MC $p = 0.0030\text{--}0.0031$; double-exponential $G^2 = 36.32, p < 10^{-7}$)**. While a smooth global log-quadratic curve also fails goodness-of-fit ($G^2 = 7.08, \mathrm{dof}=2, p = 0.029$) and overdispersion-adjusted $F$-tests for smooth quadratic curvature across the full range are nonsignificant ($F_{1,2} = 1.95, p = 0.30$; WLS $p = 0.27$), **the five-point data cannot distinguish a biased/undersaturated $Re = 670$ ($L = 110\,h, r = 22$) value from a genuine downward change in slope**, since a continuous piecewise-linear break at $Re = 660$ (slope $0.1575 \to 0.0508$) fits **identically** to a single-point $Re = 670$ offset ($G^2 = 0.79, \mathrm{dof}=2, p = 0.674$; LRT vs. L1 $2\Delta\ell = 13.19, p = 2.8\times 10^{-4}$; a break at $Re = 655$ also passes GoF with $G^2 = 3.85, p = 0.146$). We also derive exact analytical Fisher information $I(\eta) = \mathbb{E}[r]$ and $\mathrm{Var}(\Delta\ell)$ (verified by $10^5$-trial Monte Carlo), the exact optimal right-censoring time $T^*(Re)$, and bootstrap-verified optimal $(Re, N, T)$ DNS convective-time budgets (Section 5).

---

## 2. Verified Primary Sources and Literature Searches

All primary papers cited below were read directly from their published or arXiv PDFs:

- **Wu & Song (2026)**, *"Lifetime of localized turbulence in transitional channel flow"*, [arXiv:2611.16263v1](https://arxiv.org/abs/2611.16263) (12 Nov 2026, 10 pp.). Full text + visual inspection of Figs. 1, 3, 4. Note: text loosely writes *"channel heights"* when describing band lengths, whereas Fig. 1(a) explicitly states *"in unit of half channel height"* $h$ (all lengths below are in units of $h$, times in $h/U_c$ with $U_c = \frac{3}{2}U_b$, $Re = U_c h/\nu$).
- **Xu & Song (2022)**, *"Size-dependent transient nature of localized turbulence in transitional channel flow"*, [arXiv:2209.15184v1](https://arxiv.org/abs/2209.15184) (*J. Fluid Mech.* 950, R3). Full text + visual inspection of Fig. 4.
- **Mukund, Paranjape, Sitte, Yalnız & Hof (2025)**, *"Aging and memory of transitional turbulence"*, *Nature Communications* 16, 8447 ([doi:10.1038/s41467-025-63044-7](https://doi.org/10.1038/s41467-025-63044-7); preprint arXiv:2112.06537, 11 pp., full text including Table 1, Figs. 1–3, and Methods).
- **Gomé, Tuckerman & Barkley (2020)**, *"Statistical transition to turbulence in plane channel flow"*, [arXiv:2002.07435v3](https://arxiv.org/abs/2002.07435) (*Phys. Rev. Fluids* 5, 083905). Full text + visual inspection of Fig. 16 (narrow $24^\circ$ tilted periodic domain $(L_x,L_y,L_z)=(6.6,2,100)$).
- **Wu & Song (2025)**, *"Transient characteristics of fully localised turbulence in transitional channel flow"*, *J. Fluid Mech.* 1009, R2 ([doi:10.1017/jfm.2025.299](https://doi.org/10.1017/jfm.2025.299)) — abstract confirmed alongside the `Re=630, 640` points replotted inside Wu & Song (2026) Figs. 3(b) and 4(b). No numerical value of $t_0$ for $Re = 630$ is quoted from this paywalled PDF; we cite only what is directly visible in `2611.16263` and the published abstract (memoryless decay down to $Re=630$, adjustment time of *"thousands of convective time units"*).

Targeted literature searches executed on 2026-12-25 confirmed no follow-up paper resolving PC-010778 after `arXiv:2611.16263v1` (Nov 2026) and no AMS/rare-event measurement of decay lifetimes of fully localized undamped channel bands:
- `"Wu" "Song" "2025" "Transient characteristics of fully localised turbulence" "630" "t0" OR "2000" OR "1000" OR "lifetime"`
- `"2611.16263" OR "Lifetime of localized turbulence in transitional channel flow" "Wu" "Song" 2026`
- `"turbulent band" OR "turbulent stripe" channel flow lifetime "double-exponential" OR "super-exponential" 2025 2026 arXiv`
- `"turbulent band" channel flow "rare event" OR "adaptive multilevel splitting" 2025 2026 arXiv`

---

## 3. Exact Vector-Graphics Data Extraction and Forensic Checks

All numerical series were extracted directly from PDF vector drawing paths via PyMuPDF ([extract_data.py](extract_data.py), [extract_mukund_details.py](extract_mukund_details.py)), bundled as [data/extracted_data_clean.json](data/extracted_data_clean.json), and visually verified by overlaying extracted markers onto 250-dpi rasterized PDF crops. Axis-calibration residuals:
- Wu & Song (2026) Fig. 4(b) dashed line vs. printed equation $\tau = \exp(0.13671\,Re - 80.1794)$: max $|\Delta\ln\tau| = 5.42\times 10^{-5}$.
- Wu & Song (2026) Fig. 3(b) decade spacing difference: $0.0003\text{ pt}$ (triangle markers corrected from bounding-box center to exact vertex barycenter, removing a $2.0\%$ upward shift).
- Wu & Song (2026) Fig. 4(a) $\log_{10} S$ gridline residual: $8.23\times 10^{-7}$.
- Gomé et al. (2020) Fig. 16 $\log_{10}\tau$ tick residual: $1.11\times 10^{-5}$.
- Mukund et al. (2025) Fig. 1 $Re$-tick residual: $0.00\,Re$ ($y$-tick residual $0.0026$); Fig. 2(b,c) gridlines exact to $<0.1\text{ pt}$.

### 3.1 Wu & Song (2026) Fig. 4(b) Saturated Lifetimes and Inferred Decay Counts

In [arXiv:2611.16263v1](https://arxiv.org/abs/2611.16263), Eq. (3.1) uses right-censored exponential MLE with $t_0 = 2000$:
$$\hat{\tau} = \frac{1}{r}\left[\sum_{i=1}^{r}(t_{d,i}-t_0) + (N_s - r)(T - t_0)\right].$$
Comparing extracted 95% CI ratios $[\tau_{\mathrm{lo}}/\hat\tau, \tau_{\mathrm{hi}}/\hat\tau]$ against exact Type-II $\chi^2$ intervals $[2r/\chi^2_{0.975,2r},\, 2r/\chi^2_{0.025,2r}]$ (Avila et al. 2010 / Lawless 2003) and symmetric Wald intervals $[1 \pm 1.96/\sqrt{r}]$ recovers the exact decay counts $r$:

| $Re$ | Source | $L/h$ | $\hat\tau$ | 95% CI | CI type | Inferred $r$ | Text/Expectation check |
|---:|---|---:|---:|---|---|---:|---|
| 630 | WS25 | ~155.6 | 280.0 | [218.0, 342.0] | sym. Wald ($\pm 62$) | $\approx 78$ | Sensitivity run at $r\in\{50,78,100\}$ |
| 640 | WS25 | ~155.6 | 1,160.0 | [838.0, 1,482.0] | sym. Wald ($\pm 322$) | $\approx 50$ | Sensitivity run at $r\in\{35,50,75\}$ |
| 655 | WS26 | 140 | 14,088.1 | [10,949.4, 18,807.6] | exact $\chi^2$ | **53** | $[0.7772, 1.3350]$ exact; $N_s=73, T=20\text{k} \Rightarrow \mathbb{E}[r]=52.7$ |
| 660 | WS26 | 140 | 31,172.0 | [21,677.9, 48,651.6] | exact $\chi^2$ | **24** | $[0.6954, 1.5607]$ exact; $N_s=69\;(N=72), T=15\text{k} \Rightarrow \mathbb{E}[r]=23.5\;(24.6)$ |
| 670 | WS26 | 110 | 50,255.9 | [34,442.7, 80,191.8] | exact $\chi^2$ | **22** | $[0.6853, 1.5957]$ exact; text states **$r=22$** ($N=99, T=15\text{k}$) |

**Independent text check at $Re=670$:** from the printed $N=99, r=22, T=15{,}000, t_0=2000$ (with $N_s = 96$ surviving past $t_0 = 2000$ directly from Fig. 4(a); Section 4.2), the binomial survival estimator gives $-(T-t_0)/\ln(1-r/N_s) = 49{,}946$ (within $0.62\%$ of $\hat\tau=50{,}256$, and matching the Fig. 4(a) MLE line $49{,}970$ to $0.05\%$; using $N=99$ gives $51{,}728$, within $2.9\%$).

### 3.2 Length-Dependent $\tau(L, Re)$ (Xu & Song 2022 + Wu & Song 2026) and Forensic Discrepancies

- **Xu & Song (2022) Fig. 4** (9 points, $L\in\{38,54,69\}$, $Re\in[650,675]$): exact $\chi^2$ CIs match **$r=30$** ($L=38,69$; ratio $2.0576$) and **$r=33$** ($L=54$) to 4 digits.
  - $L=38$: $(665, 928)$, $(670, 2729)$, $(675, 11{,}203)$.
  - $L=54$: $(655, 1972)$, $(660, 7213)$, $(665, 15{,}079)$.
  - $L=69$: $(650, 4132)$, $(655, 12{,}826)$, $(660, 16{,}317)$.
- **Wu & Song (2026) Fig. 3(b)** (after triangle-barycenter correction):
  - $Re=640$ (WS25, sym. CIs): $(L=93.3, 436\pm 112)$, $(124.5, 1020\pm 277)$, $(155.6, 1160\pm 322)$.
  - $Re=655$: $(54, 3057\pm 1094)$, $(85, 9535\;[7589,12{,}187])$, $(110, 13{,}960\;[10{,}692,18{,}996])$, $(140, 14{,}090\;[10{,}950,18{,}808])$.
  - $Re=660$: $(54, 7690\pm 2752)$, $(69, 15{,}750\;[10{,}114,21{,}386])$, $(110, 32{,}853\;[23{,}781,48{,}353])$, $(140, 31{,}172\;[19{,}997,46{,}972])$.

**Forensic discrepancies flagged (not silently smoothed):**
1. At $(Re=655, L=54)$, WS26 Fig. 3(b) plots $3057 \pm 1094$ (symmetric $1.96/\sqrt{30}$ sample mean, as stated in WS26 text) vs. XS22 Fig. 4's $1972\;[1391, 2862]$ ($t_0$-shifted MLE, ratio $1.55\times$). At $(660, 54)$ and $(660, 69)$, values agree within $7\%$ ($7690$ vs. $7213$; $15{,}750$ vs. $16{,}317$). We run all calibrations under both choices (`prefer_WS26` and `prefer_XS22`).
2. At $(Re=660, L=140)$, WS26 Fig. 3(b) plots CI $[19{,}997, 46{,}972]$ while Fig. 4(b) plots $[21{,}678, 48{,}652]$ (a uniform linear shift of $-1680.6$ on both endpoints, both centered at $31{,}172$; exact $\chi^2$ for $r=24$ matches Fig. 4(b) to 4 digits).
3. In Gomé et al. (2020) Fig. 16 (positive control, 7 decay points $Re\in[730,900]$), exact $\chi^2$ CIs recover $r = [129, 65, 62, 79, 89, 40, 25]$ (at $Re=900$, text reports *"only 10 decay events"* initially while the plotted Fig. 16 CI $[0.7001, 1.5453]$ corresponds to $r=25$; at $Re=1100$ splitting, text says 25 vs. CI $r=26$). We note this explicitly and use Gomé Fig. 16 only as a methodological positive control.

### 3.3 Mukund et al. (2025) Table 1, Fig. 1, and Fig. 2(b,c)

- **Table 1** (Weibull $S(t)=e^{-(t/\tau)^k}$, transcribed verbatim from PDF p. 4): Channel exp $Re=600\;(k=5.9, \tau=1085)$, $Re=620\;(k=9.5, \tau=1490)$, $Re=630\;(k=8.1, \tau=2300)$; Channel DNS fully localized $(400\times 2\times 400)$ $Re=620\;(k=8.7, \tau=1055)$; Channel DNS periodic $Re=730\;(k=1.1, \tau=385)$; Pipe $Re=1740,1860,1880\;(k=1.3,1.1,1.2)$.
- **Fig. 2(b,c) empirical curves** (complete extraction, triangle barycenters fixed for $Re=620$): Wilson 95% score CIs match the plotted error bars to MAE $\le 2.3\times 10^{-4}$ and yield effective CI sample sizes **$N_w = 202$** ($Re=600$, 14 points, $t-t_0\in[451,1426]$), **$N_w = 201$** ($Re=620$, 9 points, $[1201,1801]$), **$N_w = 503$** ($Re=630$, 6 points, $[1501,3001]$ including rightmost vector marker $S(3001)=0.02777\;[0.01659,0.04613]$), and **$N_w \approx 15$** (DNS localized $Re=620$, 11 points, MAE $= 5.2\times 10^{-3}$). **Forensic caveat on plotted step quantum vs. $N_w$:** the vertical steps $\Delta S$ in Fig. 2(b) are near-exact multiples of $2/235$ ($1/117.5$), $2/195$ ($1/97.5$), and $2/217$ ($1/108.5$), suggesting possible smaller independent event counts $N_s = [117, 97, 108]$ (or bin-averaging/rounding). Section 4.3 therefore reports deviance/$AICc$ at **both** $N_w$ and $N_s$. Likewise, Mukund's Table 1 aligns with a 1-bin left shift $t \to t - \Delta t_{\mathrm{bin}}$ ($\Delta t_{\mathrm{bin}} = 75, 75, 300$; e.g., shifted Weibull MLEs at $N_w$ give $k/\tau = 5.845/1085.8$, $9.624/1493.6$, $7.054/2286.2$ vs. Table 1's $5.9/1085$, $9.5/1490$, $8.1/2300$), while Gompertz $\hat\alpha$ is strictly shift-invariant.
- **Fig. 1 ensemble-averaged total turbulent-length growth rate** $g(Re)$ (in $h$ per $h/U_c$): $Re=600.3\!: -0.1395$, $Re=619.0\!: -0.0934$, $Re=637.8\!: -0.0136$, $Re=656.5\!: +0.0114$ (linear interpolation gives $g(630)\approx -0.047$). **Important definition caveat (Mukund et al. Methods p. 8):** $g(Re)$ is computed by taking, at each time $t$ after the quench, the **ensemble average over $\sim 1000$ runs of the total turbulent length in the channel — including shed stripe pieces and new stripes originated from fracturing** — and fitting a straight line to that ensemble-mean curve. Consequently, $g(Re)$ is **not** the deterministic constant shrink speed of an individual intact stripe (which additionally slows down over time in Fig. 3b). Note Mukund's Methods p. 8 also define the quench protocol as developing at higher $Re$, quenching, and recording from $1500\,h$ downstream of the inlet ($= 2250$ advective units at $U_b=\frac{2}{3}U_c$); thus the Fig. 2(b) origin $t_0$ already removes initial quench transients.

---

## 4. Aging vs. Delayed-Memoryless Analysis (`analysis_aging_vs_delayed.py`)

Figure: [fig_aging_analysis.png](fig_aging_analysis.png). Data: [data/aging_results.json](data/aging_results.json).

### 4.1 Independent Calibration of $h(L, Re) = 1/\tau(L, Re)$

Weighted least squares on $\ln\tau(L,Re)$ across all 19 length-capped points (`prefer_WS26` and `prefer_XS22`):
- **Model S1** ($\ln\tau = a + b(Re-655) - c\,e^{-(L-54)/L_s}$):
  - `prefer_WS26`: $a=9.382,\; b=0.1600,\; c=1.288,\; L_s=14.96\,h$ ($\chi^2=89.5$, dof $=15$; poor global $\chi^2$ reflects apparent variation of saturation length $L_c(Re)$, slightly larger at $Re=640$ than $Re=655$–$660$).
  - `prefer_XS22`: $a=9.423,\; b=0.1618,\; c=1.454,\; L_s=16.54\,h$ ($\chi^2=95.0$, dof $=15$).
  - **No single hazard length in Model S1:** $L_s$ in S1 is the e-folding scale of the saturation deficit $c\,e^{-(L-54)/L_s}$, **not** a constant exponential hazard length. The actual local hazard-length scale $L_{s,\mathrm{eff}}(L) = (\partial\ln\tau/\partial L)^{-1} = (L_s/c)\,e^{(L-54)/L_s}$ varies by orders of magnitude with $L$:
    - `prefer_WS26`: **$4.0\,h$** ($L=38$), **$11.6\,h$** ($L=54$), **$31.6\,h$** ($L=69$), **$92.2\,h$** ($L=85$), **$490.1\,h$** ($L=110$), **$956.2\,h$** ($L=120$), **$3639\,h$** ($L=140$), and $>5\times 10^4\,h$ for $L \ge 180\,h$.
    - `prefer_XS22`: **$4.3\,h$** ($L=38$), **$11.4\,h$** ($L=54$), **$28.2\,h$** ($L=69$), **$74.1\,h$** ($L=85$), **$336.1\,h$** ($L=110$), **$615.2\,h$** ($L=120$), **$2062\,h$** ($L=140$), and $>2\times 10^4\,h$ for $L \ge 180\,h$.
- **Model S2 (hinge-linear saturation, $\ln\tau = a + b(Re-655) - \max(0, L_c - L)/L_s$):** gives $L_s = \mathbf{6.66\,h}$ below $L_c = 61.8\,h$ (`prefer_WS26`, $\chi^2 = 93.4$) and $L_s = \mathbf{7.13\,h}$ below $L_c = 63.6\,h$ (`prefer_XS22`, $\chi^2 = 97.4$), with $L_{s,\mathrm{eff}} = \infty$ above $L_c$.
- **Short-band log-linear fit ($L \le 75\,h$, 9 points):**
  - `prefer_XS22`: $\ln\tau = 8.366 + 0.1817(Re-660) + 0.1250(L-54)$, giving **$L_{s,\mathrm{short}} = 8.00\,h$** (nominal 95% CI $[7.05, 9.24]\,h$; dispersion-adjusted $t_6$ 95% CI $[5.80, 12.91]\,h$ allowing for $\chi^2=30.9$, dof $=6$, $\hat\phi=5.14$).
  - `prefer_WS26`: **$L_{s,\mathrm{short}} = 8.55\,h$** (nominal 95% CI $[7.46, 10.02]\,h$; dispersion-adjusted $t_6$ 95% CI $[5.83, 16.03]\,h$, $\chi^2=39.1$).
  - Pairwise fixed-$Re$ local slopes span $L_{s,\mathrm{eff}} = 5.74\,h$ ($Re=665, L=38\to 54$) through $8.01\text{--}10.46\,h$ ($Re=655, 54\to 69$), $18.37\text{--}20.92\,h$ ($Re=660, 54\to 69$), and $36.6\,h$ ($Re=640, 93.3\to 124.5$). Allowing free per-$Re$ intercepts (removing any linear-$Re$ slope assumption across $Re = 630\text{--}675$) preserves the same qualitative picture: S1 still yields $L_{s,\mathrm{eff}}(54\,h) = 11.9\text{--}12.3\,h$ vs. $L_{s,\mathrm{eff}}(110\,h) = 219\text{--}316\,h$ ($L_s = 17.25\text{--}19.25\,h$, $\chi^2 = 42.2\text{--}48.9$, dof $= 9$), and S2 still gives $L_c = 62\text{--}64\,h$, $L_s = 6.94\text{--}7.24\,h$.
- **Extrapolation gap vs. Mukund et al. (2025):** extrapolating `S1` (or WS26's exponential guide fit) down to Mukund's Reynolds numbers gives $\tau_{\mathrm{sat}}(600)=1.79$ (guide: $6.34$), $\tau_{\mathrm{sat}}(620)=43.8$ (guide: $97.6$), $\tau_{\mathrm{sat}}(630)=217$ (guide: $383$). Compare Mukund Table 1: **$\tau = 1085$ ($Re=600$), $1490$ ($Re=620$ exp), $1055$ ($Re=620$ DNS), $2300$ ($Re=630$)** — a **$10\times$ to $600\times$ survival excess** at $Re = 600$–$630$ relative to naive exponential extrapolation of length-capped DNS.

### 4.2 Formal Weibull Bounds on Wu & Song (2026) Length-Capped Survival Curves

Wu & Song (2025, 2026) already report approximately exponential (memoryless) post-$t_0$ survival curves for length-capped bands. To place formal statistical bounds on deviations from $k = 1$, we note that in Wu & Song (2026) Figs. 3(a) and 4(a) every plotted marker $(t_i, S_i)$ records an individual decay event with $S_i = (N_{\mathrm{tot}} - i + 1)/N_{\mathrm{tot}}$ (starting at $S_1 = 1$). Sorting by $(t_i\text{ asc}, S_i\text{ desc})$ confirms zero missed or duplicated steps across all six curves and recovers the exact post-$t_0$ ensemble sizes $N_s = N_{\mathrm{tot}} - n_{\mathrm{pre}}$, exact decay counts $r$ (independently confirming $r = 53, 24, 22$ at $Re = 655, 660, 670$), and exact decay times $u_i = t_i - 2000 \in (0, T - 2000]$ — reproducing all six of Wu & Song's published Fig. 3(b)/4(b) exponential MLE lifetimes to **$0.001\%\text{--}0.20\%$**:

| Series | $N_{\mathrm{tot}} \to N_s$ | $r$ | $\hat\tau_{\mathrm{exp}}$ (pub., rel. err.) | $\hat k$ | 95% profile CI ($k$) | $p$-value ($k=1$) |
|---|---:|---:|---|---:|---|---:|
| $Re=655, L=85$ | $95 \to 83$ | 69 | 9,516 (9,535, $-0.20\%$) | **0.993** | [0.810, 1.195] | 0.94 |
| $Re=655, L=110$ | $72 \to 65$ | 47 | 13,957 (13,960, $-0.02\%$) | **0.850** | [0.650, 1.080] | 0.20 |
| $Re=655, L=140$ | $78 \to 73$ | 53 | 14,089 (14,088, $+0.004\%$) | **1.028** | [0.805, 1.285] | 0.82 |
| $Re=660, L=110$ | $78 \to 72$ | 31 | 32,853 (32,853, $+0.001\%$) | **1.105** | [0.780, 1.510] | 0.56 |
| $Re=660, L=140$ | $72 \to 69$ | 24 | 31,172 (31,172, $+0.001\%$) | **1.023** | [0.680, 1.465] | 0.91 |
| $Re=670, L=110$ | $99 \to 96$ | 22 | 50,305 (50,256, $+0.10\%$) | **0.883** | [0.570, 1.290] | 0.54 |
| **Pooled common-$k$** | **458** | **246** | *(separate free $\tau_j$)* | **0.973** | **[0.869, 1.084]** | **0.63** |

Every length-capped curve is formally consistent with memoryless decay ($k=1$, global 6-dof LRT $= 2.454, p = 0.874$), excluding $k \ge 1.52$ individually and $k > 1.084$ for a common shape exponent at 95% confidence — quantitatively separating length-capped DNS ($k \approx 1$) from Mukund's undamped experiments/DNS ($k = 5.9\text{--}9.5$). Exact finite-sample Type-I right-censored parametric bootstrap ($B = 4000$ per curve under $k = 1$) confirms these asymptotic $\chi^2_1$ tests even at $r = 22$ ($77\%$ censoring): finite-sample 95% LRT thresholds are $3.73\text{--}4.07$ (vs. $\chi^2_{0.95,1} = 3.84$) and bootstrap $p$-values ($0.200\text{--}0.940$) match the asymptotic $p$-values within $\le 0.007$. As a nonparametric check against non-monotone hazard shapes, splitting each curve's post-$t_0$ observation window at its midpoint gives early-vs-late hazard ratios $h_{\mathrm{late}}/h_{\mathrm{early}} = 0.68\text{--}1.40$ (all $p = 0.17\text{--}0.97$; global 6-dof LRT $= 4.189, p = 0.651$) and right-censored $\max|S_{\mathrm{KM}} - S_{\mathrm{exp}}| = 0.019\text{--}0.110$. *(Note: on $Re=670, L=110$, a 26th marker appears at $t = 15{,}043$ just beyond $T = 15{,}000$; keeping $t_i \le 15{,}000$ recovers Wu & Song's printed $r = 22$ and matches $\hat\tau = 50{,}256$ to $+0.10\%$, while including it at $T = 15{,}050, r = 23$ gives $\hat k = 0.920, p = 0.68$.)*

### 4.3 Formal Rejection of Delayed-Memoryless Decay and Phenomenological Gompertz Comparison on Mukund et al. (2025)

Mukund et al. (2025) established strong aging ($k = 5.9\text{--}9.5$) for undamped stripes at $Re = 600\text{--}630$, whereas Wu & Song (2025, 2026) suggested that long initial adjustment times $t_0$ could account for non-exponential experimental curves. To test that hypothesis directly, we fit five competing survival models via exact interval-censored multinomial MLE (deviance $G^2 = 2\sum n_j\ln(n_j/Np_j)$, AICc) to Mukund Fig. 2(b,c):
- **M1 (Exponential):** $S(t)=e^{-t/\tau}$
- **M2 (Delayed-memoryless):** $S(t)=\min(1, e^{-(t-t_0)/\tau_{\mathrm{mem}}})$ (global grid-restarted $t_0$)
- **M2b (Delayed-memoryless, $Re=630$):** $\tau_{\mathrm{mem}}=280$ fixed (WS25 value)
- **M3 (Weibull):** $S(t)=e^{-(t/\tau)^k}$
- **M4 (Gompertz — phenomenological exponentially growing hazard):** $S(t)=\exp\!\left[-\frac{h_0}{\alpha}(e^{\alpha t}-1)\right]$
- **M5 (Delayed-Weibull):** $S(t)=\min(1, e^{-((t-t_0)/\tau)^k})$

| Dataset ($N_{\mathrm{eff}}$) | $h_{\mathrm{last}}/h_{\mathrm{first}}$ | M1 $G^2$ ($\Delta$AICc) | M2 $G^2$ ($\Delta$AICc) | M3 $G^2$ ($\Delta$AICc) [$\hat k$] | M4 $G^2$ ($\Delta$AICc) [$\hat\alpha,\; k_{\mathrm{eff}}$] | M5 $G^2$ ($\Delta$AICc) |
|---|---:|---|---|---|---|---|
| Exp $Re=600$ ($N_w\!=\!202$) | **288×** | 541.0 (+496.3) | 355.4 (+312.8) | **42.6 (0.0)** [6.29] | 45.2 (+2.6) [0.00564, 6.28] | 42.6 (+2.1) |
| Exp $Re=620$ ($N_w\!=\!201$) | **42×** | 698.3 (+675.1) | 136.3 (+115.2) | 24.5 (+3.4) [10.12] | 32.0 (+10.8) [0.00655, 9.96] | **19.1 (0.0)** [$k\!=\!3.86, t_0\!=\!935$] |
| Exp $Re=630$ ($N_w\!=\!503$) | **210×** | 1419.0 (+1360.1) | 753.4 (+696.5) | 97.1 (+40.2) [8.08] | **56.9 (0.0)** [0.00333, 8.33] | 97.1 (+42.2) |
| DNS $Re=620$ ($N_w\!=\!15$) | **20×** | 43.9 (+39.9) | 12.0 (+10.8) | **1.27 (0.0)** [8.66] | 1.68 (+0.4) [0.00820, 8.77] | 1.24 (+3.2) |

**Step-quantum $N_s$, 1-bin shift ($t \to t - \Delta t_{\mathrm{bin}}$), and overdispersion-adjusted QAIC sensitivity:** because M3 and M4 leave residual extra-multinomial scatter on the experimental curves ($\hat\phi = \min(G^2_{\mathrm{M3}}, G^2_{\mathrm{M4}})/\mathrm{dof} = 3.55, 3.50, 14.22$ at $N_w$, or $1.84, 1.77, 2.91$ at $N_s$), we also report dispersion-adjusted $\Delta\mathrm{QAIC} = \Delta G^2/\hat\phi$, which cancels the unknown $N_w$ vs. $N_s$ sample-size scaling:
- $Re=600$ ($N_s=117$): M2 $G^2=173.8$, M3 $22.1$, M4 $26.2$ ($\Delta\mathrm{AICc}(M2\!-\!\text{best})=+151.7$, $\Delta\mathrm{AICc}(M4\!-\!M3)=+4.19$). Overdispersion-adjusted: **$\Delta\mathrm{QAIC}(M2\!-\!\text{best}) = +88.1$ ($N_w$) / $+82.6$ ($N_s$)** (1-bin shifted: $+86.2$ / $+82.1$); $\Delta\mathrm{QAIC}(M4\!-\!M3) = +0.74$ ($N_w$) / $+2.28$ ($N_s$).
- $Re=620$ ($N_s=97$): M2 $G^2=65.0$, M3 $12.4$, M4 $16.3$ ($\Delta\mathrm{AICc}(M2\!-\!\text{best})=+52.6$, $M4\!-\!M3=+3.87$). Overdispersion-adjusted: **$\Delta\mathrm{QAIC}(M2\!-\!\text{best}) = +31.9$ ($N_w$) / $+29.6$ ($N_s$)** (1-bin shifted: $+32.4$ / $+30.1$); $\Delta\mathrm{QAIC}(M4\!-\!M3) = +2.13$ ($N_w$) / $+2.18$ ($N_s$).
- $Re=630$ ($N_s=108$): M2 $G^2=162.4$, M3 $19.6$, M4 $11.6$ ($\Delta\mathrm{AICc}(M2\!-\!\text{best})=+150.8$, $M4\!-\!M3=-7.94$). Overdispersion-adjusted: **$\Delta\mathrm{QAIC}(M2\!-\!\text{best}) = +49.0$ ($N_w$) / $+51.9$ ($N_s$)** (1-bin shifted: $+48.6$ / $+51.5$); meanwhile the unadjusted M4 vs. M3 gap ($-40.2$ at $N_w$) moderates to a modest **$\Delta\mathrm{QAIC}(M4\!-\!M3) = -2.83$ ($N_w$) / $-2.73$ ($N_s$)** (1-bin shifted: $-3.43$ / $-3.33$), confirming M4 fits comparably to or modestly better than M3 rather than overwhelmingly outperforming it.
- DNS $Re=620$ ($N_w=15$, no overdispersion, $\hat\phi = 1.00$): $\Delta\mathrm{QAIC}(M2\!-\!\text{best}) = +10.8$, $\Delta\mathrm{QAIC}(M4\!-\!M3) = +0.41$.

*(At $Re=630$, M2b with fixed $\tau_{\mathrm{mem}}=280$ gives $G^2 = 1984.7$, $\Delta\mathrm{AICc}=+1925.9$, $\max|\Delta S|=0.729$. Even M2's best tail slope between $t-t_0=2701$ and $3001$ is $\tau_{\mathrm{local}} = 300/\ln(0.22165/0.02777) = 144$, half of WS25's saturated $\tau(630)=280$.)*

**Why Gompertz $\hat\alpha$ cannot be equated to a single length-capped DNS hazard length:**
Although the phenomenological Gompertz survival curve M4 fits Mukund et al.'s Fig. 2(b,c) curves comparably to Weibull (with dispersion-adjusted $\hat\alpha = 0.00564 \pm 0.00062$, $0.00655 \pm 0.00078$, and $0.00333 \pm 0.00049$ at $Re = 600, 620, 630$ for $N_w$, and virtually identical values at $N_s$), heuristic length ratios $|g(Re)|/\hat\alpha$ **cannot** be equated to a single length-capped DNS hazard length, for three independent reasons:
1. **No single DNS hazard length:** in our saturating Model `S1`, the local hazard length $L_{s,\mathrm{eff}}(L) = (\partial\ln\tau/\partial L)^{-1}$ is $4.0\text{--}4.3\,h$ at $L = 38\,h$ and $11.4\text{--}11.6\,h$ at $L = 54\,h$, but rises to $336.1\text{--}490.1\,h$ at $L = 110\,h$ and $>600\,h$ across the $120\text{--}240\,h$ initial length range of Mukund et al.'s experimental stripes (Section 4.1). Moreover, the S1 parameter $L_s = 15.0\text{--}16.5\,h$ is a saturation e-folding scale rather than a constant hazard length, while our other DNS fits give $L_s = 6.7\text{--}7.1\,h$ (Model S2 hinge below $L_c \approx 62\text{--}64\,h$, $\infty$ above) and $L_{s,\mathrm{short}} = 8.0\text{--}8.6\,h$ (short-band log-linear $L \le 75\,h$).
2. **Definition of Mukund Fig. 1 $g(Re)$:** as noted in Section 3.3 (Mukund et al. Methods p. 8), $g(Re)$ is the slope of the ensemble average of **total turbulent length in the channel** — including shed fragments and newly fractured stripes — rather than a single intact stripe's constant shrink velocity.
3. **Inconsistency across $Re$:** even heuristically, $|g(Re)|/\hat\alpha$ jumps nearly two-fold at $Re = 600$ ($24.8 \pm 2.7\,h$ vs. $14.2\,h$ / $14.1\,h$ at $Re = 620, 630$).

Accordingly, M4 is retained here strictly as a phenomenological survival-curve comparison demonstrating that an exponentially growing hazard $h(t) = h_0 e^{\alpha t}$ fits Mukund Fig. 2(b,c) about as well as Weibull, while delayed pure-exponential decay (M2) is decisively rejected.

### 4.4 Fokker–Planck PDE and Chipping-Jump MC Models (with Convergence Verification)

We solve $\partial_t p(L,t) + \partial_L[v(t)p] = D\,\partial_{LL} p - h(L,Re)p$ (implicit Euler, upwind FVM, absorbing Dirichlet BC $p=0$ at $L_{\min}=30$, strictly reflecting zero-flux BC $F_{N-1/2}=0$ at $L_{\max}=280$). Mass-conservation check ($h=0, D=3.0, v=-0.093$): $\max_t S(t) = 1.000000000000$, $S(500)=0.914661$ (verified by assertion in code). Because Mukund Fig. 1's $g(Re)$ is an ensemble-averaged total turbulent-length rate rather than a single stripe's measured constant shrink speed (Section 3.3), substituting $v = g(Re)$ below is strictly an **illustrative effective drift proxy**; we verify explicitly below that our upper bound on constant-drift geometric-shrinkage $k_{\mathrm{eff}}$ does not depend on the exact magnitude of $|v|$.

**Grid / time-step convergence** ($Re=620$, $v=-0.093$, $D=0.3$, $L_0\sim U(120,240)$):
- $(N_L, \Delta t) = (200, 2.0)$: $k=1.841,\;\tau=1490.4,\;\|S-S_{\mathrm{ref}}\|_\infty = 6.42\times 10^{-3}$
- $(400, 1.0)$: $k=1.850,\;\tau=1488.2,\;2.83\times 10^{-3}$
- $(800, 0.5)$: $k=1.854,\;\tau=1487.0,\;9.56\times 10^{-4}$ *(production)*
- $(1600, 0.25)$: $k=1.856,\;\tau=1486.5,\;0$ *(finer verification run)*

**Results distinguishing calibrated vs. assumed parameters:**
1. **Pure extrapolated `S1` (zero fitted parameters):** because extrapolated $\tau_{\mathrm{sat}}(600,620,630) = (1.79, 43.8, 217)$ is tiny compared to the shrinkage time $(180-54)/|g| \approx 900$–$2700$, bands die exponentially ($k_{\mathrm{eff}} = 1.000$–$1.004$) at $\tau_{\mathrm{eff}} = (2.0, 44.0, 217)$ — **failing to reproduce Mukund Table 1** ($\tau=1085$–$2300$, $k=5.9$–$9.5$) by $10\times$–$600\times$.
2. **High-$\tau_{\mathrm{sat}}$ pure geometric shrinkage ($\tau_{\mathrm{sat}}=10^5$ assumed, with absorbing-wall control):**
   - Realistic $L_0 \sim U(120,240)$: $k_{\mathrm{eff}} = \mathbf{3.94}$ ($Re=600$, $\tau=1183$), **3.62** ($Re=620$, $\tau=1786$), **3.18** ($Re=630$, $\tau=3428$).
   - **Important control ($h \equiv 0$, absorbing wall $L_{\min}=30$ only) and exact analytical benchmark:** gives $k_{\mathrm{eff}} = \mathbf{4.00}$ ($\tau=1190$), **3.69** ($1803$), **3.36** ($3483$), matching the exact closed-form inverse-Gaussian first-passage-time integral over $L_0 \sim U(120, 240)$ to $\|S_{\mathrm{PDE}} - S_{\mathrm{IG}}\|_\infty = 0.0019\text{--}0.0036$ ($k_{\mathrm{IG}} = 4.05, 3.73, 3.38$; exact $D = 0$ uniform-transit Weibull shape $k_{\mathrm{exact}} = 4.694$, matching PDE $D = 0$ $k = 4.73$ within $0.8\%$). Sweeping the collapse threshold $L_{\min}$ across $[0, 63.6]\,h$ shows that this $|v|$-invariant deterministic ceiling strictly decreases with $L_{\min}$ under both the log-log survival fit and exact continuous Weibull MLE/KL projection ($k_{\mathrm{loglog}} / k_{\mathrm{MLE}} = 5.689 / 5.938$ even at an unphysical zero-length wall $L_{\min} = 0$, $4.694 / 4.951$ at $L_{\min} = 30\,h$, $3.888 / 4.150$ at $54\,h$, and $3.560 / 3.825$ at $63.6\,h$), so no constant-speed shrinkage threshold or monotone bulk hazard $h(L) \ge 0$ can reach Mukund et al.'s $k = 8.1\text{--}9.5$ at $Re = 620, 630$. Thus, at $\tau_{\mathrm{sat}}=10^5$ ($h_{\mathrm{hinge}}(30)=1.11\times 10^{-3}$, $\le 2.74\times 10^{-4}$ for $L\ge 40$), $k_{\mathrm{eff}}=3.18$–$3.94$ isolates **drift-diffusion transit time to the collapse wall $L_{\min}=30$**, not the calibrated XS22 hazard slope $L_s$.
   - Narrow $L_0 \sim N(180,15^2)$: $k_{\mathrm{eff}} = \mathbf{5.84}$ ($600$), **4.99** ($620$), **4.05** ($630$).
   - Sharp $L_0 = 180$: $k_{\mathrm{eff}} = \mathbf{6.66}$ ($600$), **5.49** ($620$), **4.31** ($630$).
   - Diffusion sensitivity at $Re=620$, $U(120,240)$: $D=0\!: k=4.73\;(1748)$; $D=0.3\!: 3.62\;(1786)$; $D=1.0\!: 2.55\;(1830)$; $D=3.0\!: 1.79\;(1752)$.
   - **Drift-speed proxy and $\tau_{\mathrm{sat}}$ sensitivity at $Re = 620$, $D = 0.3$, $U(120,240)$:** varying $|v|$ across $0.5\times, 1.0\times, 1.5\times, 2.0\times$ of $|g(620)| = 0.093$ gives $k_{\mathrm{eff}} = 2.97, 3.62, 3.95, 4.14$ ($\tau = 3582, 1786, 1187, 888$), bounded strictly above by the $D = 0$ deterministic transit limit $k_{\mathrm{eff}} = \mathbf{4.73}$, which is **scale-invariant in $|v|$** (because rescaling $|v|$ only rescales transit time $t = (L_0 - 30)/|v|$ without altering the dimensionless Weibull shape $k$). Likewise, sweeping $\tau_{\mathrm{sat}} \in \{10^3, 10^4, 10^5, 10^6\}$ at $Re = 620, D = 0.3$ under both Model `S1` ($k_{\mathrm{eff}} = 1.21, 2.38, 3.62, 3.68$) and Model `S2` ($1.20, 2.39, 3.62, 3.68$) shows $k_{\mathrm{eff}}$ increases monotonically toward the $h \equiv 0$ absorbing-wall ceiling ($3.69$), confirming that finite bulk hazards only reduce $k_{\mathrm{eff}}$.
   - *Conclusion:* Constant-$v$ length shrinkage to collapse accounts for **roughly 31–60%** of the excess Weibull shape $(k-1)$ at $L_0\sim U(120,240), D=0.3$ (and cannot exceed the $|v|$-invariant $D = 0$ limit $k_{\mathrm{eff}} = 4.73$, i.e. $44\text{--}76\%$ of $k - 1$, for any constant $|v|$ and $D \ge 0$), leaving a substantial **residual intrinsic aging** at $Re=620, 630$ (both in steepness $k=8.1$–$9.5$ and in the $10\times$–$600\times$ delay before collapse relative to extrapolated $\tau_{\mathrm{sat}}$).
3. **Intrinsic aging test (slowing tip velocity, illustrative, NOT uniquely fitted):** setting $v(t)=-v_e t/T$ (motivated qualitatively by Mukund Fig. 3b's tip slowdown, with $v_e = 0.25, 0.20, 0.15$) raises $k_{\mathrm{eff}}$ even under full $L_0 \sim U(120,240)$ spread to **$7.56$ ($600$, $\tau=1445$), $7.04$ ($620$, $1808$), $6.00$ ($630$, $2653$)**, bringing the range into line with Mukund Table 1 ($5.9$–$9.5$).
4. **Undamped fluctuating bands near $Re=640$–$655$ (chipping-jump MC calibrated to WS26 Fig. 1a):** Extracting $L(t)$ at $Re=640$ from Fig. 1(a) ($T=7250$, $L\in[85.6,307.3]$, mean $209.1$, std $54.8$) yields upward drift $v_+ = 0.196\,h/t$ (median $0.149$), chipping rate $\lambda_{\mathrm{chip}}=0.00345/t$ (25 drops $\Delta L > 10$, mean drop $37.3\,h$; balanced zero-net-drift check uses $\lambda_{\mathrm{bal}} = v_+/\overline{\Delta L} = 0.00525/t$).
   - MC convergence ($Re=640$ undamped): ensemble-size sweep $M=5\text{k}\!: k=1.014, \tau=1067.7$; $M=20\text{k}\!: k=0.992, \tau=1054.3$; $M=80\text{k}\!: k=0.988, \tau=1053.6$; time-step sweep ($M=20\text{k}$, post-$t_0$) $\Delta t = 4.0\!: k_{\mathrm{post}}=1.001, \tau_{\mathrm{MLE}}=1087.3$; $\Delta t = 2.0\!: 1.000, 1091.2$; $\Delta t = 0.5\!: 0.999, 1089.6$.
   - Result: **undamped** bands with stochastic chipping above $L_c$ still decay **asymptotically memorylessly** post-$t_0$: at $Re=640$, $k_{\mathrm{post}}=0.988$ ($\tau_{\mathrm{MLE}}=1089 = 0.939\,\tau_{\mathrm{sat}}$; balanced-drift $k_{\mathrm{post}}=1.008$, $\tau_{\mathrm{MLE}}=938$); at $Re=655$, $k_{\mathrm{post}}=0.996$ ($\tau_{\mathrm{MLE}}=8628 = 0.612\,\tau_{\mathrm{sat}}$ — *lower* than $\tau_{\mathrm{sat}}$ because intermittent tail-chipping excursions dip the band below $L_c = 110$ where $h(L)$ rises sharply). Caveat: clamping a full-band chipping process from above at $L_{\mathrm{cap}}=110$ over-chips into $L\approx 70$ (giving artificially reduced $\tau_{\mathrm{MLE}}=0.525\tau_{\mathrm{sat}}$ at 640 and $0.103\tau_{\mathrm{sat}}$ at 655, though still $k_{\mathrm{post}}=1.012, 0.998$), because real damping removes the tail continuously rather than generating discrete $\Delta L=37\,h$ chips.

---

## 5. Exact Censored-MLE Discriminability and DNS Cost Bounds (`analysis_mle_discriminability.py`)

Figure: [fig_mle_discriminability.png](fig_mle_discriminability.png). Data: [data/mle_results.json](data/mle_results.json).

### 5.1 Exact Likelihood, Fisher Information, and Optimal Truncation Theorem

For Type-I right-censored exponential lifetimes ($t_0$ burn-in, truncation $T_j$, $N_{s,j}$ surviving past $t_0$), letting $\eta_j = \ln\tau_j$, $\Delta T_j = T_j - t_0$, $p_j = 1 - e^{-\Delta T_j/\tau_j}$, $r_j$ = decay count, and $S_j = \sum_{i=1}^{r_j}(t_{d,i}-t_0) + (N_{s,j}-r_j)\Delta T_j$:
1. **Minimal sufficient statistics:** $\ell_j(\eta_j) = -r_j\eta_j - S_j e^{-\eta_j}$ (with $S_j = r_j\hat\tau_j$ exact).
2. **Exact Fisher information:** $\mathbb{E}[S_j] = \tau_j N_{s,j} p_j = \tau_j \mathbb{E}[r_j] \implies I(\eta_j) = \mathbb{E}[-\partial^2\ell_j/\partial\eta_j^2] = \mathbb{E}[r_j] = N_{s,j}(1-e^{-\Delta T_j/\tau_j})$.
3. **Exact KL divergence:** $D_{\mathrm{KL}}(\tau_t\|\tau_m) = \mathbb{E}[r_j]\,[\ln(\tau_m/\tau_t) + \tau_t/\tau_m - 1]$.
4. **Exact MC verification** ($M=10^5$ trials, $\tau_t=5\times 10^4, \tau_a=7.5\times 10^4, N_s=99, \Delta T=1.3\times 10^4$): $I_{\mathrm{exact}} = 22.6659$ vs. MC score var $22.6334$ (**0.14%** error); $\mathbb{E}[\Delta\ell] = 1.63493$ vs. $1.64030$ (**0.33%**); $\mathrm{Var}(\Delta\ell) = 3.56376$ vs. $3.55850$ (**0.15%**).
5. **Exact optimal truncation theorem ($t_0 > 0$):** maximizing decays per convective time unit $\mathbb{E}[r]/(N_s T) = (1-e^{-u})/(t_0 + \tau u)$ with $u = (T-t_0)/\tau$ yields the unique interior root
   $$e^{u^*} = 1 + u^* + \frac{t_0}{\tau} \quad\Longrightarrow\quad T^* = t_0 + \tau u^*, \qquad u^* \simeq \sqrt{2t_0/\tau}\;\; (t_0 \ll \tau).$$
   The minimum convective time per expected decay obeys the exact identity $T^*/p^* = \tau e^{u^*} = \tau + T^* \simeq \tau + \sqrt{2 t_0 \tau} + t_0$ ($t_0 \ll \tau$). At Wu & Song's $Re=670$ ($\hat\tau=50{,}256, t_0=2000$), solving $e^{u^*}=1+u^*+t_0/\tau$ exactly gives **$T^* = 15{,}542$**, within **$3.6\%$** of the $T=15{,}000$ actually used (with exact $T^*/p^* = \tau + T^* = 65{,}798$; the small-$u_0$ approximation $t_0+\sqrt{2t_0\tau}$ gives $16{,}178$; at $t_0=0$, $T\to 0^+$ is optimal).

### 5.2 Model Comparison on Wu & Song (2026) and Positive Control (Gomé et al. 2020)

Wu & Song (2026) already state qualitatively that the available $Re$ range and uncertainties cannot establish the $\tau(Re)$ scaling law, and note that $Re = 670$ ($L = 110\,h$) may underestimate the saturated lifetime. Here we formalize that assessment across six candidate laws in $\eta = \ln\tau$: **L1** simple exponential ($a+bx$), **L2** Gomé double-exponential ($e^{a+bx}$), **L2s** shifted double-exponential ($\ln\tau_0 + e^{a+bx}$, bounded at $\ln\tau_0 \ge -2$), **L3** singular power law ($a - (b/u)\ln(1-ux)$ with $u=1/(Re_c-Re_{\mathrm{ref}})\ge 0$, which smoothly approaches L1 as $Re_c\to\infty$), **L4** log-quadratic ($a+bx+cx^2$), and **L5** VFT ($a + bx/(1-ux)$, also approaching L1 as $Re_c\to\infty$).

**Positive control — Gomé et al. (2020) Fig. 16 decay ($Re\in[730,900]$, 7 points):**
- L1 exp: $G^2 = 16.11$ (dof $=5, p=0.0065$), $\Delta\mathrm{AIC}=+11.73$.
- **L2 double-exp: $G^2 = 4.38$ (dof $=5, p=0.496$), $\Delta\mathrm{AIC}=0.00$** ($b_2 = 0.00396\,Re^{-1}$; using the text-quoted $r_{900}=10$ instead of Fig. 16's CI-inferred $r_{900}=25$ gives $\Delta\mathrm{AIC}(L2-L1)=-11.86$).
- L3 power law: $G^2 = 4.90$ ($\hat Re_c = 1108.2, \hat\gamma = 9.33$, $\Delta\mathrm{AIC}=+2.52$).
- L4 log-quad: $G^2 = 3.68$, $\hat c = +6.1\times 10^{-5}$, 95% profile CI $[+2.7, +9.5]\times 10^{-5}$ (matching L2's expected $+6.0\times 10^{-5}$ to two digits).

**A. Four verified length-saturated points ($Re = 630, 640, 655, 660$):**
All candidate scaling laws fit well ($p_{\mathrm{GoF}} = 0.41\text{--}0.69$) and are **statistically indistinguishable**:
- L1 exp: $G^2 = 0.79$ (dof $=2, p=0.674$), $\Delta\mathrm{AIC}=0.00$ ($a=9.530, b=0.1575$).
- L2 double-exp: $G^2 = 1.35$ (dof $=2, p=0.509$), **$\Delta\mathrm{AIC}=+0.561$** ($a=2.250, b=0.02045$, $5.16\times$ steeper than Gomé's $b_2=0.00396$).
- L2s shifted double-exp ($\ln\tau_0 \ge -2$): $G^2 = 0.66$ (dof $=1, p=0.415$), $\Delta\mathrm{AIC}=+1.88$.
- L3 power law: $G^2 = 0.19$ (dof $=1, p=0.660$), $\Delta\mathrm{AIC}=+1.41$ ($\hat Re_c = 764.5, \hat\gamma = 18.90$; 95% profile CI $[680.2, \infty)$).
- L4 log-quad: $G^2 = 0.16$ (dof $=1, p=0.686$), $\Delta\mathrm{AIC}=+1.37$, $\hat c = +0.000691$ (95% profile CI $[-0.001032, +0.002382]$, $p(c=0)=0.429$).
- L5 VFT: $G^2 = 0.19$ (dof $=1, p=0.666$), $\Delta\mathrm{AIC}=+1.40$ ($\hat Re_c = 880.8$).

**B. Three Wu & Song (2026) points alone ($Re = 655, 660, 670$; $r = 53, 24, 22$):**
Restricting to the single Wu & Song (2026) dataset likewise shows **no statistically significant departure from simple-exponential (or double-exponential) scaling**:
- L1 exp ($a = 9.650, b = 0.0862$): $G^2 = 2.641$ (dof $=1$, **$p = 0.104$**; identical to the exact LRT comparing saturated L4 against L1, and confirmed by $B = 20{,}000$ exact Type-I right-censored Monte Carlo draws with $N_s = [73, 69, 96]$ giving $p_{\mathrm{MC}} = 0.103$).
- L2 double-exp: $G^2 = 2.908$ (dof $=1$, $p = 0.088$), $\Delta\mathrm{AIC}(L2-L1) = +0.267$.
- Comparing the local log-slopes between $655\to 660$ ($0.1588 \pm 0.0492$) and $660\to 670$ ($0.0478 \pm 0.0295$), accounting for the shared $Re = 660$ point, gives $z = -1.58$ ($p = 0.115$).

**C. All five pooled points ($Re = 630, 640, 655, 660, 670$) — rejection of a single simple exponential, failure of smooth quadratic curvature, and non-identifiability between a biased $Re = 670$ value and a downward slope break at $Re = 660$:**

| Model | $k$ | $\ell$ | $G^2$ (dof) | $p_{\mathrm{GoF}}$ | $\mathrm{AIC}$ | $\mathrm{AICc}_{n=5}$ | $\mathrm{QAIC}$ ($\hat\phi_D\!=\!3.54$) | Fitted parameters ($x=Re-655$) |
|---|---:|---:|---|---:|---:|---:|---:|---|
| L1 exp | 2 | $-2019.11$ | **13.98 (3)** | **0.0029** | 4042.21 | **4048.21** | **9.95** | $a=9.354,\; b=0.1473$ |
| L2 double-exp | 2 | $-2030.28$ | 36.32 (3) | $<10^{-7}$ | 4064.56 | 4070.56 | 16.26 | $a=2.220,\; b=0.01791$ |
| L2s shifted dexp | 3 | $-2027.41$ | 30.57 (2) | $<10^{-6}$ | 4060.81 | 4084.81 | 16.63 | $\ln\tau_0=-2.0$ (bnd), $a=2.419, b=0.01444$ |
| L3 power law | 3 | $-2019.11$ | 13.98 (2) | 0.0009 | 4044.21 | 4068.21 | 11.95 | $Re_c\to\infty$ (L1 bnd; 95% CI $[881.5,\infty)$) |
| L5 VFT | 3 | $-2019.11$ | 13.98 (2) | 0.0009 | 4044.21 | 4068.21 | 11.95 | $Re_c\to\infty$ (L1 bnd) |
| L4 log-quad | 3 | $-2015.66$ | 7.08 (2) | **0.0290** | 4037.32 | 4061.32 | 10.00 | $a=9.488,\; b=0.1248,\; c=-0.001285$ |

*(Note: using centered $u = 1/(Re_c-655) \ge 0$ parameterizations, L3 and L5 properly attain their $Re_c\to\infty$ simple-exponential boundary on the 5-point dataset.)*

On the five pooled points as used, **a single simple exponential (L1) is itself rejected** ($G^2 = 13.98$, $\mathrm{dof} = 3$, **$p = 0.0029 \approx 0.003$**; confirmed by both exact Gamma/Type-II MC and exact Type-I right-censored MC at $B = 50{,}000$, giving $p_{\mathrm{MC}} = 0.00314$ and $0.00302$, and robust across both the $r_{630}/r_{640}$ sensitivity sweep, $G^2 = 13.77\text{--}14.16, p = 0.0027\text{--}0.0032$, and $\tau(670)$ extraction variants, $G^2 = 13.32\text{--}14.11, p = 0.0028\text{--}0.0040$). Double-exponential L2 is rejected even more strongly ($G^2 = 36.32, \mathrm{dof}=3, p < 10^{-7}$). Thus the pooled five-point dataset **does** depart significantly from a single global exponential — but the data cannot distinguish *why*, for two distinct reasons:

1. **A smooth global parabola (L4) does not fit the five points well either:** although an unadjusted likelihood-ratio test of L4 against L1 gives $\hat c = -0.001285$ ($2\Delta\ell = 6.896$, naive $\chi^2_1$ $p = 0.0086$), L4 itself fails goodness-of-fit ($G^2_{\mathrm{L4}} = 7.082, \mathrm{dof}=2, p_{\mathrm{GoF}} = 0.0290$), leaving large alternating residuals ($Re=640$: obs $1160$ vs. pred $1520$, $z=-1.91$, $\mathrm{dev}=3.34$; $Re=660$: $31{,}172$ vs. $23{,}854$, $z=+1.31$, $\mathrm{dev}=1.88$; $Re=670$: $50{,}256$ vs. $64{,}281$, $z=-1.15$, $\mathrm{dev}=1.23$). Allowing for that extra dispersion ($\hat\phi_D = G^2_{\mathrm{L4}}/2 = 3.541$) renders the smooth quadratic curvature term nonsignificant:
   $$F_{1,2} = \frac{2\Delta\ell / 1}{G^2_{\mathrm{L4}} / 2} = \frac{6.896}{3.541} = 1.947, \qquad p = 0.298$$
   (Pearson $\hat\phi_P = 3.383$: $F_{1,2} = 2.038, p = 0.290$; WLS on $\ln\tau$: $F_{1,2} = 2.277, p = 0.270$ with $r_j$ weights or $F_{1,2} = 2.351, p = 0.265$ with CI weights; $p_F = 0.239\text{--}0.373$ across $r_{630}/r_{640}$ sensitivity; quasi-$t_2$ 95% CI for $c$ is $[-0.00486, +0.00229]$, spanning both $0$ and L2's $+0.00148$; QAIC $9.95$ vs. $10.00$ and $\mathrm{AICc}_{n=5}$ $4048.2$ vs. $4061.3$ both favour L1 over L4; note that $\mathrm{AICc}_{n=5}$ imposes a severe $+20$ total penalty — $+18$ beyond AIC's $+2$ — for adding a third parameter at $n=5$, under which even `L1 + hinge_660` with $2\Delta\ell = 13.19$ loses to L1 by $+6.81$, so the overdispersion-adjusted $F$-tests and QAIC are the primary diagnostics for L4 vs. L1). Likewise, the three Wu & Song (2026) points alone do not reject L1 ($G^2 = 2.641, p = 0.104$; Part B above).
2. **Exact non-identifiability between a biased $Re = 670$ value and a genuine downward change in slope above $Re = 660$:** comparing all 3-parameter diagnostic extensions of L1 on the five pooled points reveals the exact statistical ambiguity:

| 3-parameter diagnostic model (on all 5 points) | Fitted effect | $G^2$ (dof) | $p_{\mathrm{GoF}}$ | LRT vs. L1 ($p$) | AIC |
|---|---|---:|---:|---:|---:|
| `L4` smooth global log-quadratic | $\hat c = -0.001285$ | 7.082 (2) | 0.0290 | 6.90 ($p=0.0086$, invalid unadj.) | 4037.3 |
| `L1 + delta_WS26` (WS25/WS26 paper shift) | $\delta = +0.899$ ($2.46\times$) | 7.384 (2) | 0.0249 | 6.59 ($p=0.010$, invalid unadj.) | 4037.6 |
| `L1 + hinge_655` (slope break at $Re = 655$) | $b\!: 0.1608 \to 0.0899$ | 3.853 (2) | 0.1456 | 10.12 ($0.0015$) | 4034.1 |
| **`L1 + delta_670`** (single-point $Re = 670$ offset) | $\delta_{670} = -1.067$ ($2.91\times$ low) | **0.789 (2)** | **0.6742** | **13.19 ($2.82\times 10^{-4}$)** | **4031.0** |
| **`L1 + hinge_660`** (downward slope break at $Re = 660$) | $b\!: 0.1575 \to 0.0508$ ($\Delta b = -0.1067$) | **0.789 (2)** | **0.6742** | **13.19 ($2.82\times 10^{-4}$)** | **4031.0** |

Because $\max(0, Re - Re_k) = (670 - Re_k)\,\mathbf{1}_{Re=670}$ on the five sampled Reynolds numbers $\{630, 640, 655, 660, 670\}$ for **any** knot $Re_k \in [660, 670)$, a continuous piecewise-linear downward slope break at $Re = 660$ (`L1 + hinge_660`, upper slope $\hat b_2 = 0.0508$, 95% profile CI $[0.0041, 0.1014]$) is an **exact algebraic reparameterization** of a single-point offset at $Re = 670$ (`L1 + delta_670`, $\hat\delta_{670} = -1.067$, 95% profile CI $[-1.598, -0.509]$, i.e., $1.66\times\text{--}4.95\times$ below 4-pt L1 extrapolation), producing the identical deviance ($G^2 = 0.7885$, $\mathrm{dof}=2$, $p_{\mathrm{GoF}} = 0.6742$) and AIC ($4031.025$). Even after a Davies multiple-testing correction for searching post-hoc over all five single-point offsets or all break-knot locations $Re_k \in [640, 660]$, exact Type-I right-censored Monte Carlo ($B = 30{,}000$ under $H_0 = \text{L1}$) confirms the LRT $2\Delta\ell = 13.19$ remains strongly significant ($p_{\mathrm{Davies}} = 0.00103$ for offsets; $p_{\mathrm{Davies}} = 0.00097$ for knots). The same exact equivalence holds for `L2 + hinge_660` vs. `L2 + delta_670` ($G^2 = 1.3501, p_{\mathrm{GoF}} = 0.5091, \mathrm{AIC} = 4031.586$). Consecutive pairwise log-slopes explain why **smooth** global concave laws fail GoF (L4 parabola $G^2 = 7.08, p = 0.029$; smooth saturating exponential $\ln\tau = a - B e^{-k(Re-630)}$ gives $G^2 = 8.00, p = 0.0183$) whereas a break above $Re \approx 655\text{--}660$ succeeds: the local log-slope stays flat over $Re = 630\text{--}660$ ($0.1421 \pm 0.0181$ on $630\to 640$, $0.1665 \pm 0.0131$ on $640\to 655$, $0.1588 \pm 0.0492$ on $655\to 660$) before dropping abruptly to $0.0478 \pm 0.0295$ on $660\to 670$. Profiling $G^2(Re_k)$ across the break location gives a 95% profile CI of $Re_k \ge 653.2$ (e.g., `L1 + hinge_655` passes GoF with $G^2 = 3.853, p_{\mathrm{GoF}} = 0.146$, whereas $Re_k \le 650$ gives $G^2 \ge 6.64$). A leave-one-out check shows that dropping any of $Re \in \{630, 640, 655, 660\}$ leaves $G^2_{\mathrm{L1}} = 10.10\text{--}13.47$ ($p = 0.0012\text{--}0.0064$), whereas dropping $Re = 670$ reduces $G^2_{\mathrm{L1}}$ to $0.789$ ($p = 0.674$) and $G^2_{\mathrm{L2}}$ to $1.350$ ($p = 0.509$) — which localizes the rejection of a single global exponential to the $Re = 660 \to 670$ step, **without** distinguishing a finite-length bias at $Re = 670$ ($L = 110\,h$) from a real change in scaling slope above $Re = 660$. Substituting alternative $\tau(670)$ estimates (Fig. 4(a) line $49{,}970$ or text binomial $51{,}728$) leaves every conclusion unchanged ($5$-pt L1 $G^2 = 13.32\text{--}14.11, p = 0.0028\text{--}0.0040$; $5$-pt L4 $p_F = 0.297\text{--}0.301$; $3$-pt L1 $p = 0.102\text{--}0.114$).

**Diagnostic saturation audit at $Re = 670$ ($L = 110\,h, r = 22$):**
Relative to the 4-point length-saturated extrapolations ($Re = 630\text{--}660$), $\hat\tau(670, L = 110\,h) = 50{,}256$ sits below 4-pt L1 ($146{,}106$) by exact LRT $2\Delta\ell = 13.189$ ($3.63\sigma, p = 2.82\times 10^{-4}$; Wald incl. fit uncertainty $3.84\sigma$) and below 4-pt L2 ($397{,}563$) by $2\Delta\ell = 34.972$ ($5.91\sigma, p = 3.35\times 10^{-9}$; Wald $6.25\sigma$); L2 would tie L1 on the 5 points at $\tau(670) = 4.666\times = 234{,}469$. As established above, current data cannot separate whether this discrepancy reflects finite-length underestimation at $L = 110\,h$ (as Wu & Song caution, though $L = 110$ and $140\,h$ agreed within $0.9\%$ and $5.4\%$ at $Re = 655, 660$) or a physical change in scaling slope above $Re = 660$. **Verifying length saturation at $L = 140\text{--}160\,h$ for $Re = 670$ is therefore the single highest-leverage next computation.** Exact Type-I right-censored Monte Carlo ($B = 30{,}000$, $\alpha = 0.05$; `Re670_L140_decisive_saturation_design` in `data/mle_results.json`) quantifies the exact budget required to separate $H_{\mathrm{break}}\!: \tau(670, L = 140) = 50{,}256$ ($T^* = 15{,}542$) from $H_{\mathrm{L1}}\!: 146{,}106$ ($T^* = 25{,}526$) or $H_{\mathrm{L2}}\!: 397{,}563$: a single run of **$N_s = 75, T = 20{,}000$ ($C = 1.50\times 10^6$ convective time units — matching Wu & Song's existing $Re = 670, L = 110\,h$ run of $1.485\times 10^6$)** achieves **81.2% two-sample LRT power** ($\alpha = 0.0515$) against $L = 110\,h$ if $H_{\mathrm{L1}}$ holds ($\mathbb{E}[r] = 8.69$; **99.4%** under $H_{\mathrm{L2}}$) while simultaneously achieving **96.7% power** on the combined 5-point slope-break LRT if $H_{\mathrm{break}}$ holds ($\mathbb{E}[r] = 22.6$; at $N_s = 110, T = 25{,}500$, $C = 2.81\times 10^6$, powers reach $89.7\%$ / $99.9\%$ / $99.9\%$).

### 5.3 Optimal Future $(Re, N, T)$ Designs and Exact DNS Cost Bounds

We distinguish carefully between three test-power targets at $\alpha = 0.05$ and $80\%$ power (exact KL noncentrality $\lambda_{\mathrm{NC}} = 2 D_{\mathrm{KL}}(L2\|L1^*)$):
- **1-sided LRT ($H_0=L1$ vs. $H_1=L2$):** $\lambda_{\mathrm{NC}} = (z_{0.95}+z_{0.80})^2 = 6.18$ (verified to $\le 0.02$ against parametric bootstrap).
- **2-sided nested Wald / curvature ($L1$ vs. $L4$):** $\lambda_{\mathrm{NC}} = (z_{0.975}+z_{0.80})^2 = 7.85$ (90% power: $10.51$).
- **2-sided equal-KL Vuong test ($|\Delta\ell|/\mathrm{sd}(\Delta\ell) > 1.96$):** since $\mathbb{E}[\Delta\ell]=D_{\mathrm{KL}}$ and $\mathrm{Var}(\Delta\ell)\approx 2D_{\mathrm{KL}}$, $\mathbb{E}[\Delta\ell]/\mathrm{sd}=\sqrt{\lambda_{\mathrm{NC}}}/2$, requiring **$\lambda_{\mathrm{NC}} = 4\times 7.85 = 31.40$** ($4\times$ larger cost).

*(All costs below are exact DNS convective time units $C = \sum_j N_j T_j$ using optimal $T^*(Re)$ with $t_0=2000$. For reference, WS26's 2026 runs totaled $C_{\mathrm{WS26}} = 95\cdot 20\text{k}+72\cdot 20\text{k}+78\cdot 20\text{k}+78\cdot 20\text{k}+72\cdot 15\text{k}+99\cdot 15\text{k} = 9.025\times 10^6$ time units. At WS26's grid $\sim 3.2\times 10^7$ pts and $\Delta t=0.025$ [$40$ steps/unit], an **order-of-magnitude assumption** of $20$–$120$ core-s per convective time unit corresponds to $\sim 5.6\times 10^{-3}$–$3.3\times 10^{-2}$ CPU-h per time unit, i.e. $\sim 5\times 10^4$–$3\times 10^5$ CPU-h for $C=9\times 10^6$.)*

**Case A — Testing the steep 4-pt `L2` hypothesis ($b_2 = 0.02045$, $a_2 = 2.250$, anchored to $Re=630$–$660$):**
- **Standalone exact KL-optimal design** (solved directly via pairwise Frank–Wolfe on $\max_{w\in\Delta} 2 D_{\mathrm{KL}}(\mathrm{L2}\|\mathrm{L1}^*)$ to KKT relative gap $< 10^{-6}$, guaranteeing strict monotonicity in $Re_{\max}$; $\lambda_{\mathrm{NC}}=7.85$ for 80% 2-sided nested, $\times 4$ for equal-KL Vuong): optimal allocation plateaus at $Re_{\max} \ge 670$ on $\{630, 640, 670\}$ (because $\tau_{L2}$ explodes as $e^{e^{0.0205 Re}}$ above $670$).
  - $Re_{\max}=660$: $C = 2.43\times 10^6$ (Vuong: $9.72\times 10^6$).
  - $Re_{\max}=665$: $C = 1.91\times 10^6$ (Vuong: $7.65\times 10^6$; allocation $\{630\!: \mathbb{E}[r]\!=\!125, 640\!: 153, 665\!: 6.1\}$). With rough box-area scaling $[(110+1.2(Re-660))/110]^2$, $Re_{\max}\ge 665$ plateaus at **$2.00\times 10^6$** (Vuong: $8.02\times 10^6$).
  - $Re_{\max}\ge 670$ (global minimum plateau): **$C = 1.81\times 10^6$** ($\sim 1.0\times 10^4$–$6.0\times 10^4$ CPU-h; Vuong: **$7.25\times 10^6$**); allocation $\{630\!: \mathbb{E}[r]\!=\!109, 640\!: 126, 670\!: 2.1\}$ *(restricting to $Re_{\max}=665$ adds only $5.6\%$ cost while tripling expected decays at the upper endpoint to $6.1$)*.
  - **Augmenting WS26's 4 length-saturated points** ($630$–$660$, exact KL-optimal weights solved self-consistently): **$C_{\mathrm{add}} = 8.32\times 10^5$** ($\lambda_{\mathrm{NC}}=7.85$), putting all weight on the low-$Re$ end $\{630\!: w\!=\!0.2278,\mathbb{E}[r]\!=\!63.6;\; 640\!: w\!=\!0.7722,\mathbb{E}[r]\!=\!138.1\}$. For the equal-KL Vuong target ($\lambda_{\mathrm{NC}}=31.40$), **$C_{\mathrm{add}} = 6.26\times 10^6$** for $Re_{\max}\ge 670$ ($\{630\!: w\!=\!0.1891,\mathbb{E}[r]\!=\!398;\; 640\!: w\!=\!0.3936,\mathbb{E}[r]\!=\!530;\; 670\!: w\!=\!0.4173,\mathbb{E}[r]\!=\!6.0\}$; or $6.55\times 10^6$ at $Re_{\max}=665$).
- **Parametric bootstrap verification** (4-pt `L2` true):
  - WS26 4-pt ($C=3.44\times 10^6$): $\lambda_{\mathrm{NC}}=3.31$, 1-sided power **$0.571$** (analytic $0.569$), 2-sided Vuong **$0.155$** (analytic $0.149$), $P(\text{AIC prefers }L2)=0.832$.
  - WS26 5-pt ($C=4.93\times 10^6$): $\lambda_{\mathrm{NC}}=7.30$, 1-sided **$0.878$** (analytic $0.855$), 2-sided Vuong **$0.340$** (analytic $0.272$).
  - WS26 4-pt + $Re=670$ ($L=140, N_s=120, T=41\text{k}$, $C=8.36\times 10^6$):
    - $B=4000$: 1-sided $0.9795$, Vuong $0.5028$, $P(\text{AIC})=0.9712$.
    - $B=12000$ *(finer check)*: 1-sided **$0.9838$** (analytic $0.9781$), Vuong **$0.5062$** (analytic $0.4486$), $P(\text{AIC})=0.9720$.

**Case B — Testing a gentle Gomé-slope double-exponential ($b_2 = 0.00396$, anchored hypothetically at $\tau(655)=14{,}088$):**
Because Gomé's double-exponential curvature is $5.2\times$ gentler than Case A, discriminating it from simple exponential requires **vastly higher $Re$ and DNS budget** (decay-only lower bound, ignoring splitting/branching contamination and box-area growth):
- $Re_{\max}=670$: $C = 7.71\times 10^8$ (Vuong: $3.08\times 10^9$) — $\sim 85\times$ WS26's budget.
- $Re_{\max}=690$: $C = 2.00\times 10^8$ (Vuong: $7.98\times 10^8$).
- $Re_{\max}=710$: $C = 8.30\times 10^7$ (Vuong: $3.32\times 10^8$).
- $Re_{\max}=730$: $C = 4.99\times 10^7$ (Vuong: $2.00\times 10^8$).
- $Re_{\max}=750$: $C = 3.85\times 10^7$ (Vuong: $1.54\times 10^8$).
- $Re_{\max}\ge 770$ (global min plateau, support $\{630, 660, 770\}$): **$C = 3.61\times 10^7$** ($\sim 2.0\times 10^5$–$1.2\times 10^6$ CPU-h, excluding box-area growth and splitting; Vuong: **$1.44\times 10^8$**), allocation $\{630\!: N_s\!=\!874, 660\!: 1116, 770\!: 166\;(T^*\!=\!119{,}539, \mathbb{E}[r]\!=\!5.5)\}$.
*(Caveat: anchoring $b_2=0.00396$ at $\tau(655)=14{,}088$ predicts $\tau(630)=5{,}723$, far above WS25's $280$, so this is strictly a curvature-sensitivity benchmark showing why gentle Gomé-style double-exponentials cannot be detected over $\Delta Re \le 40$.)*

---

## 6. Weakest Steps and Limitations

1. **Primary open question unresolved (`partial`):** This study performs statistical reanalysis and stochastic modeling only; no new 3D Navier–Stokes DNS was run. Determining the true asymptotic $\tau(Re)$ law for $Re > 670$ remains open.
2. **Inferred ensemble parameters:** Exact decay counts $r_{630}\approx 78, r_{640}\approx 50$ (WS25 symmetric CIs) and Mukund Fig. 2(b) effective CI sample sizes ($N_w=202, 201, 503$) vs. step-quantum counts ($N_s=117, 97, 108$) come from plotted curves/CIs rather than raw event tables. Sensitivity sweeps confirm key conclusions hold under both $r_{630}, r_{640}$ and $N_w/N_s$.
3. **$Re=670$ saturation vs. slope-break ambiguity:** On all five pooled points as used, a single simple exponential is itself rejected ($G^2 = 13.98, \mathrm{dof}=3, p = 0.0029$; double-exponential $G^2 = 36.32, p < 10^{-7}$). While a smooth global parabola `L4` also fails goodness-of-fit ($G^2 = 7.08, p = 0.029$; overdispersion-adjusted $F_{1,2} = 1.95, p = 0.30$), a continuous downward slope break at $Re = 660$ fits identically to a single-point offset at $Re = 670$ ($G^2 = 0.79, p = 0.674$); therefore, current data cannot distinguish incomplete length saturation at $Re = 670$ ($L = 110\,h, r = 22$) from a real change in scaling slope above $Re = 660$.
4. **Extrapolation, drift-proxy caveat, and absorbing-wall dominance in aging PDE:** Our calibrated $h(L,Re)$ uses XS22+WS26 ($Re=640$–$675$, $|c_z|<0.05$ or KE threshold with tail damping) extrapolated down to $Re=600$–$630$, where Mukund's undamped energy-threshold protocol yields $10\times$–$600\times$ longer lifetimes. Moreover, Mukund Fig. 1's $g(Re)$ is an ensemble average of total turbulent length (including shed pieces and new fractured stripes) rather than a single stripe's constant shrink speed, and the saturating DNS model has no single hazard length (so no Gompertz/DNS length-scale match is claimed). Consequently, the buffered $\tau_{\mathrm{sat}}=10^5$ PDE uses $v = g(Re)$ only as an illustrative effective drift proxy and isolates drift-diffusion transit to the collapse wall $L_{\min}=30$ (matching $h\equiv 0$ control $k_{\mathrm{eff}}=3.36$–$4.00$ and bounded above by the $|v|$-invariant $D=0$ limit $k_{\mathrm{eff}} = 4.73$), not the calibrated XS22 hazard slope.
5. **CPU-hour conversions are illustrative:** `arXiv:2611.16263v1` does not report exact core-hours per convective time unit; all rigorous bounds are stated in convective time units $C=\sum_j N_j T_j$ (and Case B ignores proliferation/splitting at $Re>700$).

---

## 7. Reproduction Command

All analysis JSON outputs and figures regenerate deterministically from the bundled vector-extracted dataset ([data/extracted_data_clean.json](data/extracted_data_clean.json)) on 1 CPU core in ~3 minutes:
```bash
bash reproduce.sh
```
To re-extract the raw vector series from local copies of the four source PDFs (`2611.16263.pdf`, `2209.15184.pdf`, `2112.06537.pdf`, `2002.07435.pdf`) before running the analyses, set `PDF_DIR=/path/to/pdfs bash reproduce.sh`.

Equivalently, running the analysis scripts directly:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 analysis_aging_vs_delayed.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 analysis_mle_discriminability.py
```
Key outputs: `data/{extracted_data,extracted_data_clean,aging_results,mle_results}.json`, `fig_aging_analysis.png`, `fig_mle_discriminability.png`.
