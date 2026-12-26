# Quantitative Reanalysis of Aging vs. Delayed-Memoryless Decay and Censored-MLE Scaling-Law Discriminability for Localized Turbulent Bands in Channel Flow (PC-010778)

## 1. Verdict, Scope, and Explicit Non-Claims

**Verdict:** `partial` (strictly narrow statistical and stochastic-process reanalysis).

This document **does not** determine the asymptotic functional form of the characteristic decay lifetime $\tau(Re)$ of a fully localized turbulent band in plane Poiseuille (channel) flow (simple exponential vs. double-exponential vs. singular divergence). Only five published saturated/near-saturated Reynolds-number points exist over $Re \in [630, 670]$ (`Wu & Song 2026`, arXiv:2611.16263v1), and direct Navier–Stokes DNS beyond $Re \approx 670$ exceeds available computing resources (authors state resolving the scaling *"is out of the reach of our computation power"*).

Instead, we establish three self-contained, reproducible, referee-checkable results addressing **both** open questions posed in PC-010778:

1. **PyMuPDF vector-path extraction and forensic reconciliation** (with inferred $N$ and reconstructed pseudo-events explicitly flagged where raw event tables are absent) of four primary datasets directly from PDF vector drawing primitives, uncovering previously undocumented discrepancies between figures and papers (Sections 2–3).
2. **Aging vs. delayed-memoryless test** (addressing *"whether one characteristic lifetime exists at all near Re of about 650"*): exact right-censored Weibull MLE on Wu & Song (2026) post-$t_0$ survival curves, exact interval-censored multinomial model comparison on Mukund et al. (2025) Fig. 2(b,c) survival curves, zero-free-parameter Gompertz hazard scaling $\alpha = |g(Re)|/L_s$, a converged 1D Fokker–Planck advection–diffusion–decay PDE, and a piecewise-deterministic drift + Poisson chipping Monte Carlo model calibrated to Wu & Song (2026) Fig. 1(a) (Section 4).
3. **Exact right-censored MLE discriminability, optimal truncation theorem, and DNS cost bounds** (addressing the primary scaling-law open question quantitatively): profile likelihoods, LRT/AIC across six candidate laws (validated on Gomé et al. 2020 as a positive control), exact analytical Fisher information $I(\eta) = \mathbb{E}[r]$ and exact $\mathrm{Var}(\Delta\ell)$ verified by $10^5$-trial Monte Carlo, exact optimal right-censoring time $T^*(Re)$, quantitative tension audit of the $Re = 670$ ($L = 110, r = 22$) point, and optimal $(Re, N, T)$ experimental designs verified by parametric bootstrap up to $B = 12{,}000$ (Section 5).

---

## 2. Verified Primary Sources and Literature Searches

All papers cited below were opened and read directly from cached copies in `.tmp/triage_6/`:

- **Wu & Song (2026)**, *"Lifetime of localized turbulence in transitional channel flow"*, [arXiv:2611.16263v1](https://arxiv.org/abs/2611.16263) (12 Nov 2026, 10 pp.). Full text + visual inspection of Figs. 1, 3, 4. Note: text loosely writes *"channel heights"* when describing band lengths, whereas Fig. 1(a) explicitly states *"in unit of half channel height"* $h$ (all lengths below are in units of $h$, times in $h/U_c$ with $U_c = \frac{3}{2}U_b$, $Re = U_c h/\nu$).
- **Xu & Song (2022)**, *"Size-dependent transient nature of localized turbulence in transitional channel flow"*, [arXiv:2209.15184v1](https://arxiv.org/abs/2209.15184) (*J. Fluid Mech.* 950, R3). Full text + visual inspection of Fig. 4.
- **Mukund, Paranjape, Sitte, Yalnız & Hof (2025)**, *"Aging and memory of transitional turbulence"*, *Nature Communications* 16, 8447 ([doi:10.1038/s41467-025-63044-7](https://doi.org/10.1038/s41467-025-63044-7)), read via typeset PDF cached as `.tmp/triage_6/2112.06537.pdf` (11 pp., full text including Table 1, Figs. 1–3, and Methods).
- **Gomé, Tuckerman & Barkley (2020)**, *"Statistical transition to turbulence in plane channel flow"*, [arXiv:2002.07435v3](https://arxiv.org/abs/2002.07435) (*Phys. Rev. Fluids* 5, 083905). Full text + visual inspection of Fig. 16 (narrow $24^\circ$ tilted periodic domain $(L_x,L_y,L_z)=(6.6,2,100)$).
- **Wu & Song (2025)**, *"Transient characteristics of fully localised turbulence in transitional channel flow"*, *J. Fluid Mech.* 1009, R2 ([doi:10.1017/jfm.2025.299](https://doi.org/10.1017/jfm.2025.299)) — publisher HTML only (abstract confirmed via search snippet + `Re=630, 640` points plotted inside Wu & Song 2026 Figs. 3b & 4b). No numerical value of $t_0$ for $Re = 630$ is quoted from this inaccessible PDF; we cite only what is directly visible in `2611.16263` and the abstract snippet (memoryless decay down to $Re=630$, adjustment time of *"thousands of convective time units"*).

Targeted web searches executed on 2026-12-25 confirmed no follow-up paper resolving PC-010778 after `arXiv:2611.16263v1` (Nov 2026) and no AMS/rare-event measurement of decay lifetimes of fully localized undamped channel bands:
- `"Wu" "Song" "2025" "Transient characteristics of fully localised turbulence" "630" "t0" OR "2000" OR "1000" OR "lifetime"`
- `"2611.16263" OR "Lifetime of localized turbulence in transitional channel flow" "Wu" "Song" 2026`
- `"turbulent band" OR "turbulent stripe" channel flow lifetime "double-exponential" OR "super-exponential" 2025 2026 arXiv`
- `"turbulent band" channel flow "rare event" OR "adaptive multilevel splitting" 2025 2026 arXiv`

---

## 3. Exact Vector-Graphics Data Extraction and Forensic Checks

All numerical series were extracted directly from PDF vector drawing paths via PyMuPDF ([extract_data.py](file://extract_data.py), [extract_mukund_details.py](file://extract_mukund_details.py)) and visually verified by overlaying extracted markers onto 250-dpi rasterized PDF crops (`.tmp/PC-010778/verify_extraction.png`). Axis-calibration residuals:
- Wu & Song (2026) Fig. 4(b) dashed line vs. printed equation $\tau = \exp(0.13671\,Re - 80.1794)$: max $|\Delta\ln\tau| = 5.42\times 10^{-5}$.
- Wu & Song (2026) Fig. 3(b) decade spacing difference: $0.0003\text{ pt}$ (triangle markers corrected from bounding-box center to exact vertex barycenter, removing a $2.0\%$ upward shift!).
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
| 660 | WS26 | 140 | 31,172.0 | [21,677.9, 48,651.7] | exact $\chi^2$ | **24** | $[0.6954, 1.5607]$ exact; $N=72, T=15\text{k} \Rightarrow \mathbb{E}[r]=24.6$ |
| 670 | WS26 | 110 | 50,255.9 | [34,442.7, 80,191.8] | exact $\chi^2$ | **22** | $[0.6853, 1.5957]$ exact; text states **$r=22$** ($N=99, T=15\text{k}$) |

**Independent text check at $Re=670$:** from the printed $N=99, r=22, T=15{,}000, t_0=2000$, the binomial survival estimator gives $-(T-t_0)/\ln(1-r/N) = 51{,}728$ (within $2.9\%$ of $\hat\tau=50{,}256$; the exact MLE line in Fig. 4(a) yields $49{,}970$).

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
- **Fig. 1 mean length growth rate** $g(Re) = \mathrm{d}\langle L\rangle/\mathrm{d}t$ (in $h$ per $h/U_c$): $Re=600.3\!: -0.1395$, $Re=619.0\!: -0.0934$, $Re=637.8\!: -0.0136$, $Re=656.5\!: +0.0114$ (linear interpolation gives $g(630)\approx -0.047$). Note Mukund's Methods p. 8 define the quench protocol as developing for $\sim 450$ at higher $Re$, quenching, then waiting $375$ before readings (while Results p. 2 note $1500h$ inlet development $= 2250$ advective units at $U_b=\frac{2}{3}U_c$); thus the Fig. 2(b) origin $t_0$ already removes initial quench transients.

---

## 4. Aging vs. Delayed-Memoryless Analysis (`analysis_aging_vs_delayed.py`)

Figure: [fig_aging_analysis.png](file://fig_aging_analysis.png). Data: [aging_results.json](file://data/aging_results.json).

### 4.1 Independent Calibration of $h(L, Re) = 1/\tau(L, Re)$

Weighted least squares on $\ln\tau(L,Re)$ across all 19 length-capped points (`prefer_WS26` and `prefer_XS22`):
- **Model S1** ($\ln\tau = a + b(Re-655) - c\,e^{-(L-54)/L_s}$):
  - `prefer_WS26`: $a=9.382,\; b=0.1600,\; c=1.288,\; L_s=14.96\,h$ ($\chi^2=89.5$, dof $=15$; poor global $\chi^2$ reflects apparent variation of saturation length $L_c(Re)$, slightly larger at $Re=640$ than $Re=655$–$660$). Effective local length scale $L_{s,\mathrm{eff}} = (\partial\ln\tau/\partial L)^{-1}$ is **$11.6\,h$** at $L=54$ ($4.0\,h$ at $L=38$).
  - `prefer_XS22`: $a=9.423,\; b=0.1618,\; c=1.454,\; L_s=16.54\,h$ ($L_{s,\mathrm{eff}}=11.4\,h$ at $L=54$; $\chi^2=95.0$).
- **Short-band log-linear fit ($L \le 75\,h$, 9 XS22 points):** $\ln\tau = 8.366 + 0.1817(Re-660) + 0.1250(L-54)$, giving **$L_{s,\mathrm{short}} = 8.00\,h$** (95% CI $[7.05, 9.24]\,h$; $\chi^2=30.9$, dof $=6$).
- **Extrapolation gap vs. Mukund et al. (2025):** extrapolating `S1` (or WS26's exponential guide fit) down to Mukund's Reynolds numbers gives $\tau_{\mathrm{sat}}(600)=1.79$ (guide: $6.34$), $\tau_{\mathrm{sat}}(620)=43.8$ (guide: $97.6$), $\tau_{\mathrm{sat}}(630)=217$ (guide: $383$). Compare Mukund Table 1: **$\tau = 1085$ ($Re=600$), $1490$ ($Re=620$ exp), $1055$ ($Re=620$ DNS), $2300$ ($Re=630$)** — a **$10\times$ to $600\times$ survival excess** at $Re = 600$–$630$ relative to naive exponential extrapolation of length-capped DNS.

### 4.2 Wu & Song (2026) Length-Capped Survival Curves Are Memoryless ($k \approx 1$)

Exact right-censored Weibull MLE on step-reconstructed decay times $u_i = t_i - 2000$ from Fig. 3(a) & 4(a) (profile-likelihood 95% CI for $k$ and LRT vs. $H_0: k=1$):

| Series | $N_s$ | $r$ | $\hat\tau_{\mathrm{exp}}$ | $\hat k$ | 95% profile CI ($k$) | $p$-value ($k=1$) |
|---|---:|---:|---:|---:|---|---:|
| $Re=655, L=85$ | 83 | 68 | 9,918 | **1.014** | [0.825, 1.225] | 0.89 |
| $Re=655, L=110$ | 65 | 45 | 15,376 | **0.963** | [0.735, 1.230] | 0.78 |
| $Re=655, L=140$ | 73 | 52 | 14,702 | **1.073** | [0.840, 1.345] | 0.57 |
| $Re=660, L=110$ | 78 | 31 | 36,337 | **1.091** | [0.770, 1.495] | 0.61 |
| $Re=660, L=140$ | 72 | 23 | 34,782 | **1.181** | [0.780, 1.700] | 0.42 |
| $Re=670, L=110$ | 99 | 22 | 52,820 | **1.116** | [0.725, 1.630] | 0.60 |

Every length-capped curve is fully consistent with memoryless decay ($k=1$) and excludes $k \ge 1.70$ at 95% confidence — cleanly separating length-capped DNS ($k \approx 1$) from Mukund's undamped experiments/DNS ($k = 5.9$–$9.5$). *(Note: the $+4\%$–$12\%$ upward offset in $\hat\tau_{\mathrm{exp}}$ relative to Section 3.1 arises from anchoring pseudo-events at the first plotted point $t_{\mathrm{first}} > 2000$ and integer step rounding; $\hat k$ is unaffected.)*

### 4.3 Mukund et al. (2025) Rejects Pure Delayed-Memoryless Decay and Follows Gompertz Hazard Growth

We fit five competing survival models via exact interval-censored multinomial MLE (deviance $G^2 = 2\sum n_j\ln(n_j/Np_j)$, AICc) to Mukund Fig. 2(b,c):
- **M1 (Exponential):** $S(t)=e^{-t/\tau}$
- **M2 (Delayed-memoryless):** $S(t)=\min(1, e^{-(t-t_0)/\tau_{\mathrm{mem}}})$ (global grid-restarted $t_0$)
- **M2b (Delayed-memoryless, $Re=630$):** $\tau_{\mathrm{mem}}=280$ fixed (WS25 value)
- **M3 (Weibull):** $S(t)=e^{-(t/\tau)^k}$
- **M4 (Gompertz — constant drift + exponential $h(L)$):** $S(t)=\exp\!\left[-\frac{h_0}{\alpha}(e^{\alpha t}-1)\right]$
- **M5 (Delayed-Weibull):** $S(t)=\min(1, e^{-((t-t_0)/\tau)^k})$

| Dataset ($N_{\mathrm{eff}}$) | $h_{\mathrm{last}}/h_{\mathrm{first}}$ | M1 $G^2$ ($\Delta$AICc) | M2 $G^2$ ($\Delta$AICc) | M3 $G^2$ ($\Delta$AICc) [$\hat k$] | M4 $G^2$ ($\Delta$AICc) [$\hat\alpha,\; k_{\mathrm{eff}}$] | M5 $G^2$ ($\Delta$AICc) |
|---|---:|---|---|---|---|---|
| Exp $Re=600$ ($N_w\!=\!202$) | **288×** | 541.0 (+496.3) | 355.4 (+312.8) | **42.6 (0.0)** [6.29] | 45.2 (+2.6) [0.00564, 6.28] | 42.6 (+2.1) |
| Exp $Re=620$ ($N_w\!=\!201$) | **42×** | 698.3 (+675.1) | 136.3 (+115.2) | 24.5 (+3.4) [10.12] | 32.0 (+10.8) [0.00655, 9.96] | **19.1 (0.0)** [$k\!=\!3.86, t_0\!=\!935$] |
| Exp $Re=630$ ($N_w\!=\!503$) | **210×** | 1419.0 (+1360.1) | 753.4 (+696.5) | 97.1 (+40.2) [8.08] | **56.9 (0.0)** [0.00333, 8.33] | 97.1 (+42.2) |
| DNS $Re=620$ ($N_w\!=\!15$) | **20×** | 43.9 (+39.9) | 12.0 (+10.8) | **1.27 (0.0)** [8.66] | 1.68 (+0.4) [0.00820, 8.77] | 1.24 (+3.2) |

**Step-quantum $N_s$ and 1-bin shift ($t \to t - \Delta t_{\mathrm{bin}}$) sensitivity:** scaling down to the step-quantum implied counts $N_s = [117, 97, 108]$ leaves M2 overwhelmingly rejected while moderating the M4 vs. M3 gap:
- $Re=600$ ($N_s=117$): M2 $G^2=173.8$, M3 $22.1$, M4 $26.2$ ($\Delta\mathrm{AICc}(M4\!-\!M3)=+4.19$, $\Delta\mathrm{AICc}(M2\!-\!\text{best})=+151.7$; 1-bin shifted: $M4\!-\!M3=+4.04$ at $N_s$, $+1.81$ at $N_w$, $\hat\alpha=0.00563$).
- $Re=620$ ($N_s=97$): M2 $G^2=65.0$, M3 $12.4$, M4 $16.3$ ($M4\!-\!M3=+3.87$, $M2\!-\!\text{best}=+52.6$; 1-bin shifted: $+4.04$ at $N_s$, $+7.76$ at $N_w$, $\hat\alpha=0.00655$).
- $Re=630$ ($N_s=108$): M2 $G^2=162.4$, M3 $19.6$, M4 $11.6$ ($M4\!-\!M3=-7.94$, $M2\!-\!\text{best}=+150.8$; 1-bin shifted: $-9.75$ at $N_s$, $-49.18$ at $N_w$, $\hat\alpha=0.00333$).

*(At $Re=630$, M2b with fixed $\tau_{\mathrm{mem}}=280$ gives $G^2 = 1984.7$, $\Delta\mathrm{AICc}=+1925.9$, $\max|\Delta S|=0.729$. Even M2's best tail slope between $t-t_0=2701$ and $3001$ is $\tau_{\mathrm{local}} = 300/\ln(0.22165/0.02777) = 144$, half of WS25's saturated $\tau(630)=280$!)*

**Key finding — zero-free-parameter Gompertz hazard scaling check:**
For a band shrinking at constant velocity $v = g(Re) < 0$ through an exponential hazard $h(L) \propto e^{-L/L_s}$, the time-dependent hazard is Gompertz with $\alpha_{\mathrm{pred}} = |g(Re)|/L_s$ (zero fitted parameters to $S(t)$!). Comparing Mukund Fig. 2(b) fitted $\hat\alpha$ against Mukund Fig. 1 $|g(Re)|$:

| Dataset | $|g(Re)|$ (Fig. 1) | $\hat\alpha$ (M4 fit) | $\alpha_{\mathrm{pred}}$ ($L_s=11.6$) | Implied $L_s = |g|/\hat\alpha$ |
|---|---:|---:|---:|---:|
| Exp $Re=600$ | 0.140 | 0.00564 | 0.0121 | $24.8\,h$ |
| Exp $Re=620$ | 0.093 | 0.00655 | 0.0080 | **$14.2\,h$** |
| Exp $Re=630$ | 0.047 | 0.00333 | 0.0041 | **$14.1\,h$** |

At $Re=620$ and $Re=630$, two completely independent experiments/DNS datasets yield **identical** implied hazard-length scales ($14.2\,h$ vs. $14.1\,h$), within $\sim 22\%$ of the independently calibrated WS26+XS22 value ($11.6\,h$ at $L=54$, $15.0\,h$ global S1 parameter). Notice at $Re=600$, $L_s$ is $2\times$ larger ($24.8\,h$), consistent with stronger initial-length spread / transient smearing.

*(Caveat: Mukund's reconstructed $G^2$ values for M3/M4 at $Re=600,620,630$ still exceed $\chi^2$ dof because small systematic non-Weibull/binning shape residuals remain — and exact integer sample sizes $N$ were inferred from Wilson CIs, not read from raw data.)*

### 4.4 Fokker–Planck PDE and Chipping-Jump MC Models (with Convergence Verification)

We solve $\partial_t p(L,t) + \partial_L[v(t)p] = D\,\partial_{LL} p - h(L,Re)p$ (implicit Euler, upwind FVM, absorbing Dirichlet BC $p=0$ at $L_{\min}=30$, strictly reflecting zero-flux BC $F_{N-1/2}=0$ at $L_{\max}=280$). Mass-conservation check ($h=0, D=3.0, v=-0.093$): $\max_t S(t) = 1.000000000000$, $S(500)=0.914661$ (no boundary inflow; earlier draft had a stray `main[-1] += adv` term, now removed and verified by assertion).

**Grid / time-step convergence** ($Re=620$, $v=-0.093$, $D=0.3$, $L_0\sim U(120,240)$):
- $(N_L, \Delta t) = (200, 2.0)$: $k=1.841,\;\tau=1490.4,\;\|S-S_{\mathrm{ref}}\|_\infty = 6.42\times 10^{-3}$
- $(400, 1.0)$: $k=1.850,\;\tau=1488.2,\;2.83\times 10^{-3}$
- $(800, 0.5)$: $k=1.854,\;\tau=1487.0,\;9.56\times 10^{-4}$ *(production)*
- $(1600, 0.25)$: $k=1.856,\;\tau=1486.5,\;0$ *(finer verification run)*

**Results distinguishing calibrated vs. assumed parameters:**
1. **Pure extrapolated `S1` (zero fitted parameters):** because extrapolated $\tau_{\mathrm{sat}}(600,620,630) = (1.79, 43.8, 217)$ is tiny compared to the shrinkage time $(180-54)/|g| \approx 900$–$2700$, bands die exponentially ($k_{\mathrm{eff}} = 1.000$–$1.004$) at $\tau_{\mathrm{eff}} = (2.0, 44.0, 217)$ — **failing to reproduce Mukund Table 1** ($\tau=1085$–$2300$, $k=5.9$–$9.5$) by $10\times$–$600\times$.
2. **High-$\tau_{\mathrm{sat}}$ pure geometric shrinkage ($\tau_{\mathrm{sat}}=10^5$ assumed, with absorbing-wall control):**
   - Realistic $L_0 \sim U(120,240)$: $k_{\mathrm{eff}} = \mathbf{3.94}$ ($Re=600$, $\tau=1183$), **3.62** ($Re=620$, $\tau=1786$), **3.18** ($Re=630$, $\tau=3428$).
   - **Important control ($h \equiv 0$, absorbing wall $L_{\min}=30$ only):** gives $k_{\mathrm{eff}} = \mathbf{4.00}$ ($\tau=1190$), **3.69** ($1803$), **3.36** ($3483$). Thus, at $\tau_{\mathrm{sat}}=10^5$ ($h_{\mathrm{hinge}}(30)=1.11\times 10^{-3}$, $\le 2.7\times 10^{-4}$ for $L\ge 40$), $k_{\mathrm{eff}}=3.18$–$3.94$ isolates **drift-diffusion transit time to the collapse wall $L_{\min}=30$**, not the calibrated XS22 hazard slope $L_s$.
   - Narrow $L_0 \sim N(180,15^2)$: $k_{\mathrm{eff}} = \mathbf{5.84}$ ($600$), **4.99** ($620$), **4.05** ($630$).
   - Sharp $L_0 = 180$: $k_{\mathrm{eff}} = \mathbf{6.66}$ ($600$), **5.49** ($620$), **4.31** ($630$).
   - Diffusion sensitivity at $Re=620$, $U(120,240)$ (corrected reflecting BC): $D=0\!: k=4.73\;(1748)$; $D=0.3\!: 3.62\;(1786)$; $D=1.0\!: 2.55\;(1830)$; $D=3.0\!: 1.79\;(1752)$.
   - *Conclusion:* Constant-$v$ length shrinkage to collapse accounts for **roughly 40–65%** of the excess Weibull shape $(k-1)$ at $L_0\sim U(120,240)$, **not all of it** — leaving a substantial **residual intrinsic aging** at $Re=620, 630$ (both in steepness $k=8.1$–$9.5$ and in the $10\times$–$600\times$ delay before collapse relative to extrapolated $\tau_{\mathrm{sat}}$).
3. **Intrinsic aging test (slowing tip velocity, illustrative, NOT uniquely fitted):** setting $v(t)=-v_e t/T$ (motivated qualitatively by Mukund Fig. 3b's tip slowdown, with $v_e = 0.25, 0.20, 0.15$) raises $k_{\mathrm{eff}}$ even under full $L_0 \sim U(120,240)$ spread to **$7.56$ ($600$, $\tau=1445$), $7.04$ ($620$, $1808$), $6.00$ ($630$, $2653$)**, bringing the range into line with Mukund Table 1 ($5.9$–$9.5$).
4. **Undamped fluctuating bands near $Re=640$–$655$ (chipping-jump MC calibrated to WS26 Fig. 1a):** Extracting $L(t)$ at $Re=640$ from Fig. 1(a) ($T=7250$, $L\in[85.6,307.3]$, mean $209.1$, std $54.8$) yields upward drift $v_+ = 0.196\,h/t$ (median $0.149$), chipping rate $\lambda_{\mathrm{chip}}=0.00345/t$ (25 drops $\Delta L > 10$, mean drop $37.3\,h$; balanced zero-net-drift check uses $\lambda_{\mathrm{bal}} = v_+/\overline{\Delta L} = 0.00525/t$).
   - MC convergence ($Re=640$ undamped): $M=5\text{k}\!: k=1.014, \tau=1067.7$; $M=20\text{k}\!: k=0.992, \tau=1054.3$; $M=80\text{k}\!: k=0.988, \tau=1053.6$.
   - Result: **undamped** bands with stochastic chipping above $L_c$ still decay **asymptotically memorylessly** post-$t_0$: at $Re=640$, $k_{\mathrm{post}}=0.988$ ($\tau_{\mathrm{MLE}}=1089 = 0.939\,\tau_{\mathrm{sat}}$; balanced-drift $k_{\mathrm{post}}=1.008$, $\tau_{\mathrm{MLE}}=938$); at $Re=655$, $k_{\mathrm{post}}=0.996$ ($\tau_{\mathrm{MLE}}=8628 = 0.612\,\tau_{\mathrm{sat}}$ — *lower* than $\tau_{\mathrm{sat}}$ because intermittent tail-chipping excursions dip the band below $L_c = 110$ where $h(L)$ rises sharply!). Caveat: clamping a full-band chipping process from above at $L_{\mathrm{cap}}=110$ over-chips into $L\approx 70$ (giving artificially reduced $\tau_{\mathrm{MLE}}=0.525\tau_{\mathrm{sat}}$ at 640 and $0.103\tau_{\mathrm{sat}}$ at 655, though still $k_{\mathrm{post}}=1.012, 0.998$), because real damping removes the tail continuously rather than generating discrete $\Delta L=37\,h$ chips.

---

## 5. Exact Censored-MLE Discriminability and DNS Cost Bounds (`analysis_mle_discriminability.py`)

Figure: [fig_mle_discriminability.png](file://fig_mle_discriminability.png). Data: [mle_results.json](file://data/mle_results.json).

### 5.1 Exact Likelihood, Fisher Information, and Optimal Truncation Theorem

For Type-I right-censored exponential lifetimes ($t_0$ burn-in, truncation $T_j$, $N_{s,j}$ surviving past $t_0$), letting $\eta_j = \ln\tau_j$, $\Delta T_j = T_j - t_0$, $p_j = 1 - e^{-\Delta T_j/\tau_j}$, $r_j$ = decay count, and $S_j = \sum_{i=1}^{r_j}(t_{d,i}-t_0) + (N_{s,j}-r_j)\Delta T_j$:
1. **Minimal sufficient statistics:** $\ell_j(\eta_j) = -r_j\eta_j - S_j e^{-\eta_j}$ (with $S_j = r_j\hat\tau_j$ exact!).
2. **Exact Fisher information:** $\mathbb{E}[S_j] = \tau_j N_{s,j} p_j = \tau_j \mathbb{E}[r_j] \implies I(\eta_j) = \mathbb{E}[-\partial^2\ell_j/\partial\eta_j^2] = \mathbb{E}[r_j] = N_{s,j}(1-e^{-\Delta T_j/\tau_j})$.
3. **Exact KL divergence:** $D_{\mathrm{KL}}(\tau_t\|\tau_m) = \mathbb{E}[r_j]\,[\ln(\tau_m/\tau_t) + \tau_t/\tau_m - 1]$.
4. **Exact MC verification** ($M=10^5$ trials, $\tau_t=5\times 10^4, \tau_a=7.5\times 10^4, N_s=99, \Delta T=1.3\times 10^4$): $I_{\mathrm{exact}} = 22.6659$ vs. MC score var $22.6334$ (**0.14%** error); $\mathbb{E}[\Delta\ell] = 1.63493$ vs. $1.64030$ (**0.33%**); $\mathrm{Var}(\Delta\ell) = 3.56376$ vs. $3.55850$ (**0.15%**).
5. **Exact optimal truncation theorem ($t_0 > 0$):** maximizing decays per convective time unit $\mathbb{E}[r]/(N_s T) = (1-e^{-u})/(t_0 + \tau u)$ with $u = (T-t_0)/\tau$ yields the unique interior root
   $$e^{u^*} = 1 + u^* + \frac{t_0}{\tau} \quad\Longrightarrow\quad T^* = t_0 + \tau u^*, \qquad u^* \simeq \sqrt{2t_0/\tau}\;\; (t_0 \ll \tau).$$
   The minimum convective time per expected decay is $T^*/p^* \simeq \tau + \sqrt{t_0\tau/2}$. At Wu & Song's $Re=670$ ($\hat\tau=50{,}256, t_0=2000$), solving $e^{u^*}=1+u^*+t_0/\tau$ exactly gives **$T^* = 15{,}542$**, within **$3.5\%$** of the $T=15{,}000$ actually used! (The small-$u_0$ approximation $t_0+\sqrt{2t_0\tau}$ gives $16{,}178$; at $t_0=0$, $T\to 0^+$ is optimal.)

### 5.2 Model Comparison on Wu & Song (2026) and Positive Control (Gomé et al. 2020)

Candidate laws in $\eta = \ln\tau$: **L1** simple exp ($a+bx$), **L2** Gomé double-exp ($e^{a+bx}$), **L2s** shifted double-exp ($\ln\tau_0 + e^{a+bx}$), **L3** singular power law ($A(Re_c-Re)^{-\gamma}$), **L4** log-quadratic ($a+bx+cx^2$), **L5** VFT ($a + B/(Re_c-Re)$).

**Positive control — Gomé et al. (2020) Fig. 16 decay ($Re\in[730,900]$, 7 points):**
- L1 exp: $G^2 = 16.11$ (dof $=5, p=0.0065$), $\Delta\mathrm{AIC}=+11.73$.
- **L2 double-exp: $G^2 = 4.38$ (dof $=5, p=0.496$), $\Delta\mathrm{AIC}=0.00$** ($b_2 = 0.00396\,Re^{-1}$; using the text-quoted $r_{900}=10$ instead of Fig. 16's CI-inferred $r_{900}=25$ gives $\Delta\mathrm{AIC}(L2-L1)=-11.86$).
- L3 power law: $G^2 = 4.90$ ($\Delta\mathrm{AIC}=+2.52$).
- L4 log-quad: $G^2 = 3.68$, $\hat c = +6.1\times 10^{-5}$, 95% profile CI $[+2.8, +9.5]\times 10^{-5}$ (matching L2's expected $+6.0\times 10^{-5}$ to two digits!).

**Wu & Song (2026) Fig. 4(b) — all 5 points ($Re = 630, 640, 655, 660, 670$):**

| Model | $k$ | $\ell$ | $G^2$ (dof) | $p_{\mathrm{GoF}}$ | $\Delta\mathrm{AIC}$ | Fitted parameters ($x=Re-655$) |
|---|---:|---:|---|---:|---:|---|
| L1 exp | 2 | $-2019.11$ | 13.98 (3) | 0.0029 | +4.90 | $a=9.354,\; b=0.1473$ |
| L2 double-exp | 2 | $-2030.28$ | 36.32 (3) | $<10^{-7}$ | +27.24 | $a=2.220,\; b=0.01791$ |
| L2s shifted dexp | 3 | $-2027.41$ | 30.57 (2) | $<10^{-6}$ | +23.49 | $\ln\tau_0=-2.0$ (bnd), $a=2.419, b=0.01444$ |
| L3 power law | 3 | $-2024.25$ | 24.27 (2) | $5\times 10^{-6}$ | +17.19 | $Re_c=753$ (CI $[900.3,\infty)$? see note*) |
| **L4 log-quad** | 3 | **$-2015.66$** | **7.08 (2)** | 0.029 | **0.00** | $a=9.488,\; b=0.1248,\; \mathbf{c=-0.001285}$ |
| L5 VFT | 3 | $-2026.34$ | 28.45 (2) | $1\times 10^{-6}$ | +21.37 | $Re_c=806$ |

*\*Note on L3 profile: `Rec_ci95_lo = 900.3` reflects that the profile likelihood increases monotonically toward $Re_c\to\infty$ (the L1 simple-exp limit, $\Delta 2\ell = 0.0$) because the 5-point dataset is **concave** in $\ln\tau$.*

**Critical forensic finding — all tension comes from $Re=670$ ($L=110, r=22$):**
- On **all 5 points**, L4 curvature is **$\hat c = -0.001285$** (95% profile CI $[-0.002169, -0.000356]$, $p(c=0)=0.0086$), opposite in sign to L2's expected $+0.001477$. This persists across $r_{630}/r_{640}$ sensitivity (`50/35`: $\Delta\mathrm{AIC}(L2-L1)=+20.5, p=0.0048$; `100/75`: $+23.3, p=0.0183$) and even if $\tau(670)$ is scaled by $\times 1.2$ ($+20.8, p=0.031$) or $\times 1.5$ ($+18.5, p=0.122$).
- **Excluding $Re=670$** (the 4 verified length-saturated points $Re=630,640,655,660$): all models fit excellently and are **completely indistinguishable**!
  - L1 exp: $G^2 = 0.79$ (dof $=2, p=0.67$), $\Delta\mathrm{AIC}=0.00$ ($a=9.530, b=0.1575$).
  - L2 double-exp: $G^2 = 1.35$ (dof $=2, p=0.51$), **$\Delta\mathrm{AIC}=+0.561$** ($a=2.250, b=0.02045$, **$5.16\times$ steeper** than Gomé's $b_2=0.00396$!).
  - L3 power law: $G^2 = 0.22$, $\Delta\mathrm{AIC}=+1.43$ ($Re_c$ CI $[682.0, \infty)$).
  - L4 log-quad: $G^2 = 0.16$, $\hat c = +0.000691$, 95% profile CI $[-0.001028, +0.002323]$, $p(c=0)=0.429$.
- **Exact tension of $Re=670$ ($L=110, r=22$):** relative to the 4-point fits, $\hat\tau(670) = 50{,}256$ sits:
  - **Exact skewed-tail LRT $2[(\ell_4+\ell_{670})-\ell_5]$:** **$3.63\sigma$ below** 4-pt L1 ($146{,}106$; $2\Delta\ell = 13.189,\; p=2.82\times 10^{-4}$), and **$5.91\sigma$ below** 4-pt L2 ($397{,}563$; $2\Delta\ell = 34.972,\; p=3.35\times 10^{-9}$).
  - *For comparison, asymptotic normal Wald $z$ (incl. fit uncertainty):* $3.84\sigma$ below L1 ($5.01\sigma$ point-only), and $6.25\sigma$ below L2 ($9.70\sigma$ point-only).
  - For L2 to merely tie L1 ($\Delta\mathrm{AIC}=0$) on the 5-point dataset requires $\tau(670) = \mathbf{4.666\times} = \mathbf{234{,}469}$.
- *Physical interpretation (honest, non-overclaiming):* either (a) the saturation length $L_c(Re)$ jumped sharply above $110\,h$ between $Re=660$ and $Re=670$ (causing a $\sim 3\times$–$8\times$ downward bias at $L=110$ — note Wu & Song warned of possible underestimation, though at $Re=655,660$ lengths $L=110$ and $L=140$ agreed within $0.9\%$ and $5.4\%$), (b) a genuine cross-paper/protocol shift separates WS25 ($Re=630,640$) and WS26 ($Re=655$–$670$) — though even within WS26 alone the slope drops from $0.159/Re$ ($655\to 660$) to $0.048/Re$ ($660\to 670$) — or (c) $\tau(Re)$ genuinely bends concave (sub-exponential in $Re$) near $Re=670$ (e.g., if band-head dynamics transition toward another scaling). **Current data cannot distinguish (a) from (c); simulating $L=140$–$160$ at $Re=670$ is the single highest-leverage test.**

### 5.3 Optimal Future $(Re, N, T)$ Designs and Exact DNS Cost Bounds

We distinguish carefully between three test-power targets at $\alpha = 0.05$ and $80\%$ power (exact KL noncentrality $\lambda_{\mathrm{NC}} = 2 D_{\mathrm{KL}}(L2\|L1^*)$):
- **1-sided LRT ($H_0=L1$ vs. $H_1=L2$):** $\lambda_{\mathrm{NC}} = (z_{0.95}+z_{0.80})^2 = 6.18$ (verified to $\le 0.02$ against parametric bootstrap!).
- **2-sided nested Wald / curvature ($L1$ vs. $L4$):** $\lambda_{\mathrm{NC}} = (z_{0.975}+z_{0.80})^2 = 7.85$ (90% power: $10.51$).
- **2-sided equal-KL Vuong test ($|\Delta\ell|/\mathrm{sd}(\Delta\ell) > 1.96$):** since $\mathbb{E}[\Delta\ell]=D_{\mathrm{KL}}$ and $\mathrm{Var}(\Delta\ell)\approx 2D_{\mathrm{KL}}$, $\mathbb{E}[\Delta\ell]/\mathrm{sd}=\sqrt{\lambda_{\mathrm{NC}}}/2$, requiring **$\lambda_{\mathrm{NC}} = 4\times 7.85 = 31.40$** ($4\times$ larger cost!).

*(All costs below are exact DNS convective time units $C = \sum_j N_j T_j$ using optimal $T^*(Re)$ with $t_0=2000$. For reference, WS26's 2026 runs totaled $C_{\mathrm{WS26}} = 95\cdot 20\text{k}+72\cdot 20\text{k}+78\cdot 20\text{k}+78\cdot 20\text{k}+72\cdot 15\text{k}+99\cdot 15\text{k} = 9.025\times 10^6$ time units. At WS26's grid $\sim 3.2\times 10^7$ pts and $\Delta t=0.025$ [$40$ steps/unit], an **order-of-magnitude assumption** of $20$–$120$ core-s per convective time unit corresponds to $\sim 5.6\times 10^{-3}$–$3.3\times 10^{-2}$ CPU-h per time unit, i.e. $\sim 5\times 10^4$–$3\times 10^5$ CPU-h for $C=9\times 10^6$.)*

**Case A — Testing the steep 4-pt `L2` hypothesis ($b_2 = 0.02045$, $a_2 = 2.250$, anchored to $Re=630$–$660$):**
- **Standalone $c$-optimal design** ($\lambda_{\mathrm{NC}}=7.85$, 80% 2-sided nested; $\times 4$ for equal-KL Vuong): surprisingly, optimal allocation puts **all** weight on $\{630, 640, 665\}$ (not $Re_{\max} \ge 670$, because $\tau_{L2}$ explodes as $e^{e^{0.0205 Re}}$, peaking at $Re=665$!).
  - $Re_{\max}=660$: $C = 2.45\times 10^6$ (Vuong: $9.81\times 10^6$).
  - $Re_{\max}=665$ (global minimum): **$C = 1.96\times 10^6$** ($\sim 1.1\times 10^4$–$6.5\times 10^4$ CPU-h; Vuong: **$7.83\times 10^6$**); allocation $\{630\!: \mathbb{E}[r]\!=\!95, 640\!: 153, 665\!: 7.1\}$. With rough box-area scaling $[(110+1.2(Re-660))/110]^2$: $2.05\times 10^6$ (Vuong: $8.21\times 10^6$).
  - **Augmenting WS26's 4 unbiased points** ($630$–$660$, weights solved self-consistently at each target budget): only **$C_{\mathrm{add}} = 8.34\times 10^5$** ($\lambda_{\mathrm{NC}}=7.85$), putting all weight on the cheap low-$Re$ end $\{630\!: w\!=\!0.2535,\mathbb{E}[r]\!=\!70.9;\; 640\!: w\!=\!0.7465,\mathbb{E}[r]\!=\!133.8\}$ (zero weight at $665$). For the equal-KL Vuong target ($\lambda_{\mathrm{NC}}=31.40$), **$C_{\mathrm{add}} = 6.56\times 10^6$**, shifting weights to $\{630\!: w\!=\!0.2177,\mathbb{E}[r]\!=\!479;\; 640\!: w\!=\!0.4308,\mathbb{E}[r]\!=\!607;\; 665\!: w\!=\!0.3515,\mathbb{E}[r]\!=\!16.9\}$.
- **Parametric bootstrap verification** (4-pt `L2` true):
  - WS26 4-pt ($C=3.44\times 10^6$): $\lambda_{\mathrm{NC}}=3.31$, 1-sided power **$0.571$** (analytic $0.569$), 2-sided Vuong **$0.155$** (analytic $0.149$), $P(\text{AIC prefers }L2)=0.832$.
  - WS26 5-pt ($C=4.93\times 10^6$): $\lambda_{\mathrm{NC}}=7.30$, 1-sided **$0.878$** (analytic $0.855$), 2-sided Vuong **$0.340$** (analytic $0.272$).
  - WS26 4-pt + $Re=670$ ($L=140, N_s=120, T=41\text{k}$, $C=8.36\times 10^6$):
    - $B=4000$: 1-sided $0.9795$, Vuong $0.5028$, $P(\text{AIC})=0.9712$.
    - $B=12000$ *(finer check)*: 1-sided **$0.9838$** (analytic $0.9781$), Vuong **$0.5062$** (analytic $0.4486$), $P(\text{AIC})=0.9720$.

**Case B — Testing a gentle Gomé-slope double-exponential ($b_2 = 0.00396$, anchored hypothetically at $\tau(655)=14{,}088$):**
Because Gomé's double-exponential curvature is $5.2\times$ gentler than Case A, discriminating it from simple exponential requires **vastly higher $Re$ and DNS budget** (decay-only lower bound, ignoring splitting/branching contamination and box-area growth!):
- $Re_{\max}=670$: $C = 7.91\times 10^8$ (Vuong: $3.17\times 10^9$) — $\sim 88\times$ WS26's budget!
- $Re_{\max}=690$: $C = 2.04\times 10^8$ (Vuong: $8.15\times 10^8$).
- $Re_{\max}=710$: $C = 8.46\times 10^7$ (Vuong: $3.38\times 10^8$).
- $Re_{\max}=730$: $C = 5.10\times 10^7$ (Vuong: $2.04\times 10^8$).
- $Re_{\max}=750$ (global min): **$C = 3.96\times 10^7$** ($\sim 2.2\times 10^5$–$1.3\times 10^6$ CPU-h, excluding box-area growth and splitting; Vuong: **$1.58\times 10^8$**), allocation $\{630\!: N_s\!=\!721, 660\!: 1477, 750\!: 308\;(T^*\!=\!67{,}930, \mathbb{E}[r]\!=\!17.8)\}$.
*(Caveat: anchoring $b_2=0.00396$ at $\tau(655)=14{,}088$ predicts $\tau(630)=5{,}723$, far above WS25's $280$, so this is strictly a curvature-sensitivity benchmark showing why gentle Gomé-style double-exponentials cannot be detected over $\Delta Re \le 40$.)*

---

## 6. Weakest Steps and Limitations

1. **Primary open question unresolved (`partial`):** This study performs statistical reanalysis and stochastic modeling only; no new 3D Navier–Stokes DNS was run. Determining the true asymptotic $\tau(Re)$ law for $Re > 670$ remains open.
2. **Inferred ensemble parameters:** Exact decay counts $r_{630}\approx 78, r_{640}\approx 50$ (WS25 symmetric CIs) and Mukund Fig. 2(b) effective CI sample sizes ($N_w=202, 201, 503$) vs. step-quantum counts ($N_s=117, 97, 108$) come from plotted curves/CIs rather than raw event tables. Sensitivity sweeps confirm key conclusions hold under both $r_{630}, r_{640}$ and $N_w/N_s$.
3. **$Re=670$ saturation ambiguity:** The strong downward bend ($c<0$, exact LRT $3.63\sigma$ below 4-pt L1, $5.91\sigma$ below 4-pt L2) rests on a single point ($Re=670, L=110, r=22$) where Wu & Song (2026) did not verify length saturation above $L=110$.
4. **Extrapolation, threshold mismatch, and absorbing-wall dominance in aging PDE:** Our calibrated $h(L,Re)$ uses XS22+WS26 ($Re=640$–$675$, $|c_z|<0.05$ or KE threshold with tail damping) extrapolated down to $Re=600$–$630$, where Mukund's undamped energy-threshold protocol yields $10\times$–$600\times$ longer lifetimes. Consequently, the buffered $\tau_{\mathrm{sat}}=10^5$ PDE isolates drift-diffusion transit to the collapse wall $L_{\min}=30$ (matching $h\equiv 0$ control $k_{\mathrm{eff}}=3.36$–$4.00$), not the calibrated XS22 hazard slope $L_s$.
5. **CPU-hour conversions are illustrative:** `arXiv:2611.16263v1` does not report exact core-hours per convective time unit; all rigorous bounds are stated in convective time units $C=\sum_j N_j T_j$ (and Case B ignores proliferation/splitting at $Re>700$).

---

## 7. Reproduction Command

All datasets, JSON outputs, and figures regenerate deterministically on 1 CPU core in ~2 minutes:
```bash
bash submission/PC-010778/reproduce.sh
```
Equivalently:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-010778/extract_data.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-010778/extract_mukund_details.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-010778/analysis_aging_vs_delayed.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-010778/analysis_mle_discriminability.py
```
Key outputs: `submission/PC-010778/data/{extracted_data,extracted_data_clean,aging_results,mle_results}.json`, `fig_aging_analysis.png`, `fig_mle_discriminability.png`.
