# PC-010545: Do Abrupt Thermokarst Lake Changes Produce a Pan-Arctic Hydrological Transition?

**Verdict recommendation:** `partial` (conditional quantitative answer + empirical overdispersion audit + analytical criteria + calibrated multi-region simulation + detectability floor; full event-level pan-Arctic calibration and coupled 3D permafrost–atmosphere ESM feedbacks remain open).

## 1. Question and Quantitative Metric

Consider the net surface area $A(T)$ of Arctic permafrost-region (and specifically thermokarst-prone ice-rich) lakes along a global warming pathway $T(t) \in [T_0, T_1]$ with $\Delta T_{\mathrm{tot}} = T_1 - T_0 = 4.0\,^\circ\mathrm{C}$. To test whether pan-Arctic lake area can shift *much faster than its average rate per degree* within a narrow warming window $w$ (here primarily $w = 0.5\,^\circ\mathrm{C}$, with sensitivity at $w = 0.25\,^\circ\mathrm{C}$ and $1.0\,^\circ\mathrm{C}$), we define the **slope-amplification factor**
$$
\mathcal{R}(w) \;\equiv\; \frac{\max_{T \in [T_0, T_1-w]} \left|\frac{A(T+w)-A(T)}{w}\right|}{\left|\frac{A(T_1)-A(T_0)}{T_1-T_0}\right|}, \qquad
\mathcal{R}_0 \;\equiv\; \lim_{w\to 0^+} \mathcal{R}(w).
$$
Because even a *time-invariant* constant hazard $\lambda_0$ produces front-loaded exponential decay $A(T) = A_0 e^{-\lambda_0 (T-T_0)/\dot T}$ with $\mathcal{R}_0 = x/(1-e^{-x})$ where $x = \lambda_0 \Delta T_{\mathrm{tot}} / \dot T$, pure exponential depletion must be separated from threshold-induced synchronization. For every declining scenario ($A(T_1) < A(T_0)$), we therefore also compute the **matched-depletion benchmark** $\mathcal{R}_{\mathrm{depl}}(w)$ of a constant-hazard exponential curve reaching the same final ratio $A(T_1)/A(T_0)$, and report the excess ratio $\mathcal{R}_{\mathrm{exc}}(w) \equiv \mathcal{R}(w)/\mathcal{R}_{\mathrm{depl}}(w)$. We operationalize a pronounced pan-Arctic hydrological transition over window $w = 0.5\,^\circ\mathrm{C}$ as $\mathcal{R}(0.5\,^\circ\mathrm{C}) \ge 3$ (and examine $\mathcal{R} \ge 2$ and $\ge 5$ in phase diagrams).

## 2. Summary of Findings

Within the explicitly scoped models and opened empirical records below:

1. **The naive independent-lake law of large numbers (LLN) fails empirically, yet pan-Arctic annual fluctuations remain strongly buffered.** In Chen et al. (2023; 5.83 million lakes $>1\,\mathrm{ha}$, 28,479 drainages during 2001–2020), annual count mean $\hat\mu = 1{,}424\,\mathrm{yr}^{-1}$ and SD $s = 332\,\mathrm{yr}^{-1}$ yield raw Fano factor $D = s^2/\hat\mu = 77.4$ and detrended residual Fano factor $D_{\mathrm{det}} = 68.0$ (95% $\chi^2_{18}$ CI $[38.8,\,148.7]$; `ddof=0` sensitivity: $65.1$), giving Cox-process shock CV $c_v = 0.217$ (95% CI $[0.163,\,0.322]$) — $8.2\times$ the Poisson SD ($\sqrt{1424}=37.7$). Under a doubly stochastic Poisson (Cox) model, combining this pan-Arctic shock CV with regional burst volatility bounded from Nitze et al. (2020; minimum 17-yr regional CV $\ge 1.52$ for counts, $\ge 1.14$ for area) implies $K_{\mathrm{eff}} \approx 21\text{--}49$ effective independent drainage sectors for $\mathrm{CV}_{\mathrm{reg}} = 1.0\text{--}1.52$ (average pairwise correlation $\bar\rho \approx 0.02\text{--}0.05$). As an extreme upper bound if only the $\sim 50\%$ thermokarst subset fluctuates and is uncorrelated with non-thermokarst lakes, $c_{v,\mathrm{TK}} \le 0.434$ and $K_{\mathrm{eff}} \ge 5.3\text{--}12.2$ for $\mathrm{CV}_{\mathrm{reg}} = 1.0\text{--}1.52$ (or $1.3$ at $\mathrm{CV}_{\mathrm{reg}} = 0.5$).
2. **Cross-region cancellation and gross turnover further smooth observed net changes.** Across the four continental transects of Nitze et al. (2018) Table 1 (643,304 lakes; $118{,}182\,\mathrm{km}^2$ in 2014), regional net changes over 1999–2014 carry opposite signs (T1 W. Siberia $-5.46\%$, T2 E. Siberia $+3.67\%$, T3 Alaska $-0.62\%$, T4 E. Canada $-0.24\%$), yielding sign-cancellation ratio $\kappa = |\sum \Delta A_r|/\sum|\Delta A_r| = 0.735$ overall ($0.730$ on high+medium ice only; $0.471$ across permafrost zones C/D/S/I) and gross-turnover-to-net ratio $4.49\times$ ($4.43\times$ on high+medium ice; $5.36\times$ across C/D/S/I).
3. **Across all calibrated pan-Arctic scenarios (S0–S3b, including `cap_s = 1.00` cascade checks), a sharp $0\,^\circ\mathrm{C}$ MAAT threshold cliff ($J = 10.9$, matched to Nitze 2020), correlated Cox shocks, and subcritical-to-rising lateral cascades do NOT produce $\mathcal{R}(0.5\,^\circ\mathrm{C}) \ge 3$.** Under SSP2-4.5 ($\dot T = 0.02\,^\circ\mathrm{C}\,\mathrm{yr}^{-1}$, Arctic amplification $\alpha = 3.0$, $0 \to +4\,^\circ\mathrm{C}$):
   - Mean-curve $\mathcal{R}_{\mathrm{mean}}(0.5\,^\circ\mathrm{C}) \in [1.22,\,1.76]$ across S0–S3b (with $\mathcal{R}_{\mathrm{exc}} \in [0.40,\,1.22]$; every declining $J=10.9$ cliff scenario sits *below* matched constant-hazard depletion).
   - 95th-percentile single-realization $\mathcal{R}_{95}(0.5\,^\circ\mathrm{C}) \in [1.36,\,2.01]$ across S0–S3b (even with $K_{\mathrm{eff}} = 4$, $\mathrm{CV}_{\mathrm{reg}} = 1.0$, $\phi = 0.5$: $\mathcal{R}_{95} = 1.84$; with uncapped within-sector cascade `cap_s = 1.00`: `S3` gives $\mathcal{R}_{95} = 2.01$, `S3b` gives $1.95$).
   - Crucially, **kinetic drainage lag smooths the response beyond spatial MAAT heterogeneity alone.** Even in counterfactual `S4c` placing 100% of all pan-Arctic lake area inside a single $-6 \pm 0.5\,^\circ\mathrm{C}$ band with a $10.9\times$ jump at $0\,^\circ\mathrm{C}$ (under $\dot T = 0.02\,^\circ\mathrm{C}\,\mathrm{yr}^{-1}$), $\mathcal{R}_{\mathrm{mean}}(0.5\,^\circ\mathrm{C}) = 2.77$ ($\mathcal{R}_{\mathrm{exc}} = 0.86$), because at the population-weighted baseline mean hazard $\bar\lambda_0 = 4.51\times 10^{-3}\,\mathrm{yr}^{-1}$ (`thermokarst_ice_rich`, `hazard_scale=10`; all-lakes `S1c`: $1.90\times 10^{-3}\,\mathrm{yr}^{-1}$), the post-cliff drainage timescale $1/\bar\lambda_1 = 20.3\,\mathrm{yr}$ spans $\Delta T = 0.41\,^\circ\mathrm{C}$.
   - *Threshold-definition caveat:* Chen et al. (2023) define drainage as $>50\%$ area loss, whereas Nitze et al. (2020) use $>25\%$ loss; the `S1b`/`S2`/`S3`/`S4` runs apply Nitze's $10.9\times$ jump factor and elevated hazard scale on Chen's size-class ratios, which should be interpreted as an upper-end hazard parameterization rather than a single harmonized event definition.
4. **Sharp conditional parameter corner required for $\mathcal{R}(0.5\,^\circ\mathrm{C}) \ge 3$:**
   - **Common $0\,^\circ\mathrm{C}$ MAAT cliff** (permafrost-conditioned $\mathcal{N}(-6,\sigma_{\mathrm{MAAT}}^2)\mid\theta \le 0\,^\circ\mathrm{C}$, $\alpha = 3$, $\dot T = 0.02\,^\circ\mathrm{C}\,\mathrm{yr}^{-1}$, exact `brentq` intercepts on $n_\theta = 1600, \Delta T = 0.01\,^\circ\mathrm{C}$): for $J \le 100$, reaching $\mathcal{R}(0.5\,^\circ\mathrm{C}) \ge 3$ requires *both* pre-truncation global-equivalent spread $\sigma_{\mathrm{MAAT}}/\alpha \le 0.366\,^\circ\mathrm{C}$ ($\sigma_{\mathrm{MAAT}} \le 1.10\,^\circ\mathrm{C}$) *and* $J \ge 11.06$ at $\sigma_{\mathrm{MAAT}}/\alpha = 0.15\,^\circ\mathrm{C}$ ($J \ge 8.08$ as $\sigma_{\mathrm{MAAT}}/\alpha \to 0.01\,^\circ\mathrm{C}$) for the Nitze (2020) baseline rate ($\lambda_0 = 3.82\times 10^{-3}\,\mathrm{yr}^{-1}$); or $\sigma_{\mathrm{MAAT}}/\alpha \le 0.228\,^\circ\mathrm{C}$ ($\sigma_{\mathrm{MAAT}} \le 0.69\,^\circ\mathrm{C}$) *and* $J \ge 79.10$ at $0.15\,^\circ\mathrm{C}$ ($J \ge 56.92$ at $0.01\,^\circ\mathrm{C}$) for the Chen (2023) rate ($\lambda_0 = 2.44\times 10^{-4}\,\mathrm{yr}^{-1}$). The estimated pan-Arctic baseline (pre-truncation $\sigma_{\mathrm{MAAT}}/\alpha = 1.33\,^\circ\mathrm{C}$, $J = 10.9$; note conditioning $\mathcal{N}(-6,4^2)$ on $\theta \le 0\,^\circ\mathrm{C}$ shifts mean/SD to $-6.56 \pm 3.52\,^\circ\mathrm{C}$, $\mathrm{SD}/\alpha = 1.17\,^\circ\mathrm{C}$) lies at $\mathcal{R} = 1.259$ (Nitze rate) and $1.606$ (Chen rate) — over $3\times$ wider in thermal spread than the $\mathcal{R}=3$ boundary.
   - **Correlated interannual weather shocks alone** ($\mathrm{CV}_{\mathrm{reg}} = 1.0$, Nitze rate, $J=1$): achieving $\mathcal{R}_{95}(0.5\,^\circ\mathrm{C}) \ge 3$ requires *both* $K_{\mathrm{eff}} = 1$ (circumpolar synoptic lockstep) *and* multi-year AR(1) persistence $\phi \gtrsim 0.80$ ($\mathcal{R}_{95} = 3.14$ at $K_{\mathrm{eff}}=1, \phi=0.85$; vs $1.97$ at $\phi=0$). Over a 1-yr window ($w = 0.02\,^\circ\mathrm{C}$), weather bursts readily generate *apparent* instantaneous spikes ($\mathcal{R}_{95} = 2.51\text{--}12.85$ for $c_v = 0.217\text{--}1.00$), which average down rapidly over $w = 0.5\,^\circ\mathrm{C}$ (25 yr at $0.02\,^\circ\mathrm{C}\,\mathrm{yr}^{-1}$).
5. **Exact closed-form solution and invariant for Reinken et al. (2026) Eq. (C2) (no-merging limit, $\lambda_f = 0$, Variant 2):** we derive both the invariant $A_w(N) = N[\bar a_0 + (\mu/\lambda_d)\ln(N_0/N)]$ and exact time-domain solution $\bar a(t)=\bar a_0 e^{\mu t}$, $N(t)=N_0\exp[-(\lambda_d\bar a_0/\mu)(e^{\mu t}-1)]$, verified to $4.20\times 10^{-13}$ (RK4 ODE invariant), $1.1\times 10^{-12}$ / $1.1\times 10^{-15}$ (ODE vs exact $N(100), A_w(100)$), and $1.09\times 10^{-4}$ (Crank–Nicolson Fokker–Planck PDE at $n_z=800, \Delta t=0.025\,\mathrm{yr}$, clean 2nd-order convergence). Our TLM Monte Carlo reproduces Reinken et al. (2026) Table 2 regimes and Table 3 Eastern Siberia 100-yr water fractions ($f_w(100) = 0.508$ Variant 1 vs paper $0.53$; $0.526$ Variant 2 vs paper $0.55$; note paper reports SD *"temporarily reached values of 0.16"* / *"up to 0.14"*, not year-2099 SDs).
6. **Observational step-detectability floor:** given Webb et al. (2026) inter-product surface-water CV ($1.8\%$ GSWO, $2.2\%$ GLAD, $3.8\%$ Sentinel-2 across 245,166 lakes), exact noncentral-$t$ power (`df = L - 3`, 80% power, $\alpha = 0.05$) shows that separating a mid-record step from a linear trend requires a step $\ge 3.83\text{--}8.08\%$ over 30 yr ($\ge 5.37\text{--}11.33\%$ with exact finite-sample OLS AR(1) sandwich inflation at $\phi = 0.5$) and $\ge 2.04\text{--}4.30\%$ over 100 yr ($\ge 3.32\text{--}7.01\%$ at $\phi = 0.5$). For annual drainage counts (Chen 2023 detrended $\mathrm{CV} = 0.218$), a 50-yr (100-yr) record can only detect steps $\ge 35.4\%$ ($\ge 24.7\%$) iid, or $\ge 54.1\%$ ($\ge 40.3\%$) at $\phi = 0.5$.

## 3. Opened Data Sources and Reproducibility

All empirical inputs are transcribed verbatim in [empirical_data.json](file://empirical_data.json) from directly opened open-access sources (accessed 2026-12-25; Zenodo returned HTTP 403 anti-bot gate, Springer/Nature HTML returned 503, MDPI returned 403 — none were bypassed):

- **Reinken et al. (2026)**, *The Cryosphere* 20, 1967–1995 (`10.5194/tc-20-1967-2026`): full HTML, `t01–t03.xlsx`, and open GitHub code `https://github.com/cowniflow/TLM` (`model.py`, `parameterization.py`, `README.md`, `parameter/*.txt`).
- **Brovkin et al. (2025)**, *Surveys in Geophysics* 46, 303–326 (`10.1007/s10712-025-09885-9`): full XML via EuropePMC `PMC12095457`.
- **Chen et al. (2023)**, *Nature Communications* 14, 7359 (`10.1038/s41467-023-43207-0`): full XML via NCBI E-utilities `PMC10652023`.
- **Nitze et al. (2018)**, *Nature Communications* 9, 5423 (`10.1038/s41467-018-07663-3`): full XML via EuropePMC `PMC6303350`, Table 1.
- **Nitze et al. (2020)**, *The Cryosphere* 14, 4279–4297 (`10.5194/tc-14-4279-2020`): full HTML, `t01–t03.xlsx`, and PANGAEA metadata `10.1594/PANGAEA.922808`.
- **Webb et al. (2026)**, *Scientific Reports* 16, 5816 (`10.1038/s41598-026-35981-w`): full XML via NCBI E-utilities `PMC12894664`, Table 2.
- **Olefeldt et al. (2016)**, *Nature Communications* 7, 13043 (`10.1038/ncomms13043`): full XML via NCBI E-utilities `PMC5062615`, Table 2 ($1.30\times 10^6\,\mathrm{km}^2$ lake thermokarst landscape out of $18.41\times 10^6\,\mathrm{km}^2$ permafrost region).
- Metadata/abstracts only (not full text): Millman et al. (2026, EarthArXiv `10.31223/x58r3m`), Pascaud et al. (2026, ESPL `10.1002/esp.70467`), Liu et al. (2025, GSF `10.1016/j.gsf.2025.102147`, search summary only), Nitzbon et al. (2024, NCC `10.1038/s41558-024-02011-4`, search summary only).

**Reproduction command** (runs in ~196 s on 1 CPU core, <400 MB RAM):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -u submission/PC-010545/analyze_thermokarst.py
```
Outputs: `results_summary.json`, `fig1_empirical_synchrony.png`, `fig2_lln_reinken_bimodal.png`, `fig3_panarctic_phase_diagram.png`, `fig4_trajectories_detectability.png`.

**Minor source-code / text discrepancies noted during audit:**
- Reinken et al. (2026) Eq. (12) prints mean absolute deviation $\sum|R_{\log,n}-\bar R_{\log}|/N$, whereas `cowniflow/TLM/scripts/parameterization.py` line 185 computes the standard deviation `np.nanstd(log_returns[t])` (consistent with GBM).
- Nitze et al. (2020) Sec. 4.1.1 mentions "five very large lakes ... remaining 190 lakes (34.9%)" out of 192 drained lakes; the exact remainder is 187 lakes carrying $549.36 / 1622.04 = 33.9\%$ (top 5 carry $1072.68 / 1622.04 = 66.1\%$, matching Table 2 verbatim).

## 4. Pillar 1: Empirical Synchrony and Overdispersion Audit

### 4.1 Chen et al. (2023) Cox-Process Overdispersion & OLS Check
For $n = 20$ annual counts (2001–2020; sum $28{,}479 \approx 20 \times 1424$), mean $\hat\mu = 1424$, SD $s = 332$, and reported linear slope $\hat b = 23\,\mathrm{yr}^{-2}$:
- Sum of squared time deviations $S_{xx} = n(n^2-1)/12 = 665.0$.
- Residual SD $s_{\mathrm{res}} = \sqrt{[(n-1)s^2 - \hat b^2 S_{xx}]/(n-2)} = 311.13\,\mathrm{yr}^{-1}$, $\mathrm{SE}(\hat b) = 12.065$, $t = 1.906$, two-tailed $p = 0.0727$ ($\approx 0.08$ reported — internal consistency verified).
- Under a Cox process $D_t \mid \Lambda_t \sim \mathrm{Poisson}(\Lambda_t)$, the law of total variance gives $\mathrm{Var}(D_t) = \mathbb{E}[\Lambda_t] + \mathrm{Var}(\Lambda_t)$, so $c_v \equiv \sqrt{\mathrm{Var}(\Lambda_t)}/\mathbb{E}[\Lambda_t] = \sqrt{\max(0, s_{\mathrm{det}}^2 - \hat\mu)}/\hat\mu$:
  - Raw Fano factor $D_{\mathrm{raw}} = s^2/\hat\mu = 77.40$ ($c_{v,\mathrm{raw}} = 0.232$).
  - Detrended ($\mathrm{df}=18$): $D_{\mathrm{det}} = 67.98$ (95% $\chi^2_{18}$ CI $[38.8,\,148.7]$), $c_v = 0.217$ (95% CI $[0.163,\,0.322]$). With `ddof=0`: $D_{\mathrm{det}} = 65.05$, $c_v = 0.212$.
  - Sensitivity to unmodeled annual Landsat observation-coverage noise ($\mathrm{CV}_{\mathrm{cov}} \in \{0, 5, 10, 15\}\%$): $c_v$ declines monotonically to $\{0.217, 0.211, 0.192, 0.157\}$.
  - Heavy-tail size-class variance inflation lower bound (Cauchy–Schwarz on Chen 2023 count shares $p_c = (0.835, 0.151, 0.014)$ and area shares $w_c = (0.235, 0.409, 0.356)$): $N/N_{\mathrm{eff}} \ge \sum_c w_c^2/p_c = 10.23$, leaving $N_{\mathrm{eff}} \le 5.70\times 10^5$ if independent.
  - Size-dependent hazard exponent (log-log fit over approximate class midpoints $3.16, 31.6, 300\,\mathrm{ha}$ and 1984–2020 densities $0.64\%, 0.50\%, 0.38\%$): $h(a) \propto a^{-\beta}$ with $\beta \approx 0.114$ (opposite sign to Reinken 2026 Variant 2 uniform-by-count drainage, where per-lake hazard rises as $\lambda_d \bar a$).
  - Baseline annual lake-wise hazard: $28{,}479 / (5.83\times 10^6 \times 20) = 2.44\times 10^{-4}\,\mathrm{yr}^{-1}$ (1984–2020 reported density $0.61\% / 37 = 1.65\times 10^{-4}\,\mathrm{yr}^{-1}$).

### 4.2 Nitze et al. (2020) Regional Burst Bounds & Effective Sector Count $K_{\mathrm{eff}}$
In NW Alaska ($25{,}271\,\mathrm{km}^2$, 4,605 lakes $>1\,\mathrm{ha}$, ground temperatures $-3.5$ to $-0.8\,^\circ\mathrm{C}$), 2018 saw 192 drained lakes ($>25\%$ loss; $1{,}622.04\,\mathrm{ha}$; total net loss $2{,}062.56\,\mathrm{ha} \approx 4\%$ of implied $515.6\,\mathrm{km}^2$ lake area), exceeding the 1999–2014 mean by $10.9\times$ in count ($\bar r_0 = 17.61\,\mathrm{yr}^{-1} \implies \lambda_0 = 3.83\times 10^{-3}\,\mathrm{yr}^{-1}$) and $7.5\times$ in area.
- **Minimum 17-yr regional CV lemma:** Given 16 baseline years with mean $1$ and one extreme year at factor $M$, the sample variance is minimized when all 16 baseline years equal $1$, yielding $\mathrm{CV}_{\mathrm{reg,min}} = 1.517$ (count, $M=10.9$) and $1.140$ (area, $M=7.5$).
- **Implied $K_{\mathrm{eff}} = (\mathrm{CV}_{\mathrm{reg}}/c_v)^2$ and pairwise correlation $\bar\rho = (c_v/\mathrm{CV}_{\mathrm{reg}})^2$:**

| Assumed $\mathrm{CV}_{\mathrm{reg}}$ | $K_{\mathrm{eff}}$ (all lakes, $c_v=0.217$) | $\bar\rho$ | $K_{\mathrm{eff}}$ (TK-only UB, $c_v=0.434$) |
|---:|---:|---:|---:|
| 0.50 | 5.3 | 0.188 | 1.3 |
| 1.00 | 21.3 | 0.047 | 5.3 |
| 1.14 (Nitze 2020 area min) | 27.7 | 0.036 | 6.9 |
| 1.52 (Nitze 2020 count min) | 49.0 | 0.020 | 12.2 |
| 2.00 | 85.0 | 0.012 | 21.3 |

- **Within-region heavy-tail concentration (Nitze 2020 Table 2):** top 5 lakes (4 thermokarst = $813.88\,\mathrm{ha}$ + 1 lagoon = $258.8\,\mathrm{ha}$) carry $66.1\%$ of $1{,}622.04\,\mathrm{ha}$; top 10 carry $74.2\%$. Bounding the remaining 182 lakes between uniform and $\le 23.2\,\mathrm{ha}$ yields $N_{\mathrm{eff}} \in [9.77,\,10.10]$ out of 192 drained lakes ($\sim 19\times$ tail reduction).

### 4.3 Nitze et al. (2018) Table 1 Cross-Region Sign Cancellation
- **All 4 transects overall (643,304 lakes, $118{,}182\,\mathrm{km}^2$):** net $-1{,}736.9\,\mathrm{km}^2$ ($-1.47\%$), $\sum|\mathrm{net}| = 2{,}364.5\,\mathrm{km}^2$, $\kappa = 0.735$; growth $3{,}030.5$, loss $4{,}767.4$, turnover/net $= 4.49\times$.
- **High+medium ice only ($53{,}817\,\mathrm{km}^2$; note T4 E. Canada is only $0.44\%$ high+med ice vs T1 $75.1\%$, T2 $80.9\%$, T3 $91.1\%$):** net $-937.8\,\mathrm{km}^2$ ($-1.74\%$), $\kappa = 0.730$; turnover/net $= 4.43\times$.
- **Permafrost zones C/D/S/I summed across T1–T4 ($114{,}127\,\mathrm{km}^2$):** net $-1{,}370.6\,\mathrm{km}^2$ ($-1.20\%$), $\kappa = 0.471$; turnover/net $= 5.36\times$.

![Empirical synchrony, cross-region sign cancellation, and implied K_eff](file://fig1_empirical_synchrony.png)

## 5. Pillar 2: Analytical Theorems and Verification

### Theorem 1 — Convolution Smoothing & Weighted DKW Finite-Size Bound
Suppose $N$ independent lakes cross thresholds $T_{c,i} \stackrel{\mathrm{i.i.d.}}{\sim} F$ with density $f$ on $[T_0, T_1]$ and normalized area weights $w_i \ge 0$, $\sum w_i = 1$. Then:
1. The mean-curve amplification obeys $\mathcal{R}_0 \le \frac{T_1 - T_0}{F(T_1)-F(T_0)} \sup_{T\in[T_0,T_1]} f(T)$ (further reduced by convolution with any positive single-lake transition width).
2. For equal weights, $\mathbb{P}(\sup_T |\hat F_N(T) - F(T)| > \varepsilon) \le 2 e^{-2N\varepsilon^2}$ (DKW). For heavy-tailed area weights, the pointwise variance is $\sigma^2(T) = F(T)(1-F(T))/N_{\mathrm{eff}}$ with $N_{\mathrm{eff}} = 1/\sum w_i^2$.

*Numerical check* (Gaussian $\mathcal{N}(2,1)$ truncated to $[0,4]$; Pareto weights $\alpha_p = 1.6$ capped at $6000\times$ min): bound $\mathcal{R}_0 \le 1.672$ vs true $\mathcal{R}(0.5) = 1.655$; equal-weight $\mathbb{E}[\sup|\hat F_N - F|]$ scales with log–log slope **$-0.506$** (theory $-0.500$), and 95th-percentile values match the DKW bound closely:

| $N_{\mathrm{drawn}}$ | $N_{\mathrm{win}}$ | Eq. mean sup | Eq. q95 sup | DKW 95% bound | Heavy-tail $N_{\mathrm{eff}}$ (med) | $N_{\mathrm{win}}/N_{\mathrm{eff}}$ | HT q95 sup |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | 95 | 0.0849 | 0.1375 | 0.1390 | 40 | 2.41 | 0.3049 |
| 1,000 | 954 | 0.0277 | 0.0443 | 0.0440 | 212 | 4.51 | 0.1337 |
| 10,000 | 9,545 | 0.0083 | 0.0123 | 0.0139 | 1,322 | 7.22 | 0.0663 |
| 100,000 | 95,450 | 0.0026 | 0.0041 | 0.0044 | 6,904 | 13.82 | 0.0223 |

### Theorem 2 — Survival-Hazard Cliff Integral & Damköhler Scaling
Let baseline MAAT $\theta \sim g(\theta)$ evolve as $m(T) = \theta + \alpha(T - T_0)$ at constant warming rate $\dot T$, with drainage hazard $\lambda(m) = \lambda_0 + (\lambda_1 - \lambda_0)\mathbf{1}_{m \ge T_c}$ ($T_c = 0\,^\circ\mathrm{C}$, jump ratio $J = \lambda_1/\lambda_0$). The exact surviving fraction satisfies
$$
S(T) = \int g(\theta)\exp\!\left(-\frac{\lambda_0\,(T\wedge T_\times - T_0)_+ + \lambda_1\,(T - T_0\vee T_\times)_+}{\dot T}\right)d\theta, \qquad T_\times(\theta) = T_0 + \frac{T_c - \theta}{\alpha}.
$$
The dimensionless **drainage-to-warming Damköhler number** is $\mathrm{Da} = (\lambda_1 - \lambda_0)\sigma_{\mathrm{MAAT}}/(\alpha \dot T)$.
- **Adiabatic narrow limit** ($\sigma_{\mathrm{MAAT}} \to 0, \mathrm{Da} \to \infty$): $S(T)$ approaches a step, so $\mathcal{R}(w) \to \Delta T_{\mathrm{tot}}/w$ ($= 8.000$ for $\Delta T_{\mathrm{tot}}=4, w=0.5$). Verified: **`8.0000`**.
- **Constant-hazard limit** ($J = 1$): $S(T) = e^{-\lambda_0(T-T_0)/\dot T}$, $\mathcal{R}_0 = x/(1-e^{-x})$. Verified: $\max|S-S_{\mathrm{exact}}| = \mathbf{1.03\times 10^{-14}}$, $\mathcal{R}_{0,\mathrm{num}} = 1.581973$ vs exact $1.581977$ (2nd-order one-sided derivative).
- **Kinetic-lag ceiling:** At $\sigma_{\mathrm{MAAT}} = 0.5\,^\circ\mathrm{C}$, $\alpha=3.0$, $\dot T=0.02\,^\circ\mathrm{C}\,\mathrm{yr}^{-1}$ ($\mathrm{Da} = 0.315$), a $10.9\times$ cliff at the Nitze (2020) rate yields $\mathcal{R}(0.5\,^\circ\mathrm{C}) = 2.91$ (bimodal $f_{\mathrm{narrow}}=1.0$); only slowing warming to $0.01\,^\circ\mathrm{C}\,\mathrm{yr}^{-1}$ with $\alpha=3.5$ ($\mathrm{Da} = 0.540$) nudges it to $3.16$. Broad uniform MAAT ($[-12, 0]\,^\circ\mathrm{C}$) gives $\mathcal{R}(0.5) = 1.335$.

**Quadrature convergence** (Nitze-like benchmark $\lambda_0=4\times 10^{-3}, \lambda_1=4\times 10^{-2}, \alpha=3, \dot T=0.02, \mathcal{N}(-6,3^2)$; ref $n_\theta=12800, \Delta T=0.0025$: $S(4)=0.046161842$, $\mathcal{R}(0.5)=1.30064512$; relied-on setting is bold):

| $n_\theta$ | $\Delta T$ ($^\circ$C) | $S(4\,^\circ\mathrm{C})$ | $|{\rm err}_S|$ | $\mathcal{R}(0.5)$ | $|{\rm err}_{\mathcal{R}}|$ |
|---:|---:|---:|---:|---:|---:|
| 100 | 0.05 | 0.04614786 | $1.40\times 10^{-5}$ | 1.30062790 | $1.72\times 10^{-5}$ |
| 400 | 0.02 | 0.04615835 | $3.49\times 10^{-6}$ | 1.30061348 | $3.16\times 10^{-5}$ |
| **1,600** | **0.01** | **0.04616207** | **$2.25\times 10^{-7}$** | **1.30064500** | **$1.15\times 10^{-7}$** |
| 6,400 (ref. +1) | 0.005 | 0.04616186 | $1.59\times 10^{-8}$ | 1.30064519 | $7.33\times 10^{-8}$ |

### Theorem 3 — Cox-Process Saturation & Window-Length Separation
With $K_{\mathrm{eff}}$ independent synoptic sectors sharing positive annual shocks of mean $1$ and CV $\mathrm{CV}_{\mathrm{reg}}$, the pan-Arctic drainage-count CV obeys
$$
\mathrm{CV}(D_t) = \sqrt{\frac{1}{\bar\lambda N} + \frac{\mathrm{CV}_{\mathrm{reg}}^2}{K_{\mathrm{eff}}}} \xrightarrow{N\to\infty} \frac{\mathrm{CV}_{\mathrm{reg}}}{\sqrt{K_{\mathrm{eff}}}} > 0,
$$
defeating the naive $N^{-1/2}$ law (verified in Fig. 2a: at $N=10^6$, independent CV $= 0.0628$ vs theory $0.0640$; Cox $K=21$ CV $= 0.2245$ vs theory $0.2274$). Over a multi-year warming window $w$ spanning $m = w/\dot T$ years, AR(1) shocks with lag-1 persistence $\phi$ inflate window-mean variance by $(1+\phi)/(1-\phi)$. At $\dot T = 0.02\,^\circ\mathrm{C}\,\mathrm{yr}^{-1}$, $\lambda_0 = 3.82\times 10^{-3}\,\mathrm{yr}^{-1}$, and observed pan-Arctic $c_v = 0.217$:
- $w = 0.02\,^\circ\mathrm{C}$ (1 yr): $\mathcal{R}_{95} = 2.51$ ($\phi=0$), $2.49$ ($\phi=0.5$), $2.39$ ($\phi=0.8$).
- $w = 0.50\,^\circ\mathrm{C}$ (25 yr): $\mathcal{R}_{95} = 1.46$ ($\phi=0$), $1.53$ ($\phi=0.5$), $1.64$ ($\phi=0.8$).
Only at extreme pan-Arctic shock CV $c_v = 1.0$ *and* $\phi = 0.8$ does $\mathcal{R}_{95}(0.5\,^\circ\mathrm{C})$ approach $2.94$ (while 1-yr spikes hit $11.0\text{--}12.9$).

### Theorem 4 — Branching Cascades & Exact Invariant of Reinken et al. (2026) Eq. (C2)
**(a) Lateral cascade:** A Poisson branching process with offspring mean $R_0$ inside a hydrologically connected basin of cap $C$ yields uncapped mean avalanche size $1/(1-R_0)$ for $R_0 < 1$ (verified at $C=200$: $R_0=0, 0.25, 0.5, 0.75, 0.9 \to$ simulated mean $1.00, 1.34, 2.03, 3.86, 9.49$ vs theory $1.00, 1.33, 2.00, 4.00, 10.00$), and saturates at $C$ for $R_0 \ge 1$ ($R_0=1.2$: $31.1\%$ of bursts hit $C=200$, mean $66.1$).

**(b) Reinken et al. (2026) Eq. (C2) exact moment closure (no-merging limit, $\lambda_f = 0$, Variant 2):** Integrating Eq. (C2) against $1$ and $a$ cancels the GBM volatility $\sigma^2$ identically:
$$
\frac{dN}{dt} = -\lambda_d A_w, \qquad \frac{dA_w}{dt} = \mu A_w - \lambda_d \frac{A_w^2}{N}
\implies \frac{d(A_w/N)}{dN} = -\frac{\mu}{\lambda_d N}
\implies A_w(N) = N\left[\bar a_0 + \frac{\mu}{\lambda_d}\ln\!\frac{N_0}{N}\right].
$$
Without an area cap $A_{\mathrm{lim}}$, $A_w$ rises to a single peak at $N_{\mathrm{peak}} = N_0 e^{\lambda_d \bar a_0/\mu - 1}$ and then collapses abruptly as $N\to 0$ (coarsening-accelerated drainage because per-lake hazard $h = \lambda_d A_w/N$ diverges). The system also admits an exact time-domain closed-form solution: $\bar a(t) = \bar a_0 e^{\mu t}$, $N(t) = N_0 \exp\!\left[-\frac{\lambda_d \bar a_0}{\mu}(e^{\mu t}-1)\right]$, with $t_{\mathrm{peak}} = \frac{1}{\mu}\ln\!\frac{\mu}{\lambda_d \bar a_0}$. For Reinken Table 3 ($\mu=0.01321\,\mathrm{yr}^{-1}$, $\lambda_d=1.674\times 10^{-10}\,\mathrm{yr}^{-1}\mathrm{m}^{-2}$, $N_0=512$, $\bar a_0 = 0.5\,\mathrm{km}^2$): $\mu/\lambda_d = 78.87\,\mathrm{km}^2$, $N_{\mathrm{peak}} = 189.6$, $A_{w,\mathrm{peak}}/A_{\mathrm{cell}} = 9.344$, $t_{\mathrm{peak}} = 383.25\,\mathrm{yr}$. At $t=100\,\mathrm{yr}$, exact $N(100) = 503.166126$ and $A_w(100)/A_{\mathrm{cell}} = 0.58893132$ match the RK4 ODE to $1.1\times 10^{-12}$ / $1.1\times 10^{-15}$ (ODE invariant error $4.20\times 10^{-13}$).

**Crank–Nicolson Fokker–Planck PDE convergence** (in $z = \ln a$, zero-flux BCs, $T = 100\,\mathrm{yr}$; exact ODE $N(100) = 503.1661$, $A_w(100)/A_{\mathrm{cell}} = 0.588931$; relied-on setting bold):

| $n_z$ | $\Delta t$ (yr) | $N(100)$ | $A_w(100)/A$ | rel. err $N$ | rel. err $A_w$ | max rel. err invariant |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | 0.2 | 503.1279 | 0.593123 | $7.59\times 10^{-5}$ | $7.12\times 10^{-3}$ | $3.97\times 10^{-3}$ |
| 200 | 0.1 | 503.1567 | 0.589965 | $1.87\times 10^{-5}$ | $1.75\times 10^{-3}$ | $9.83\times 10^{-4}$ |
| **400** | **0.05** | **503.1638** | **0.589188** | **$4.66\times 10^{-6}$** | **$4.36\times 10^{-4}$** | **$2.44\times 10^{-4}$** |
| 800 (ref. +1) | 0.025 | 503.1655 | 0.588995 | $1.16\times 10^{-6}$ | $1.09\times 10^{-4}$ | $6.10\times 10^{-5}$ |

Clean $4.0\times$ error reduction per doubling confirms exact $O(\Delta z^2, \Delta t^2)$ convergence.

![LLN breakdown, Reinken Eq. C2 invariant, and bimodal clustering sweep](file://fig2_lln_reinken_bimodal.png)

## 6. Pillar 3: Reinken TLM Validation and Calibrated Pan-Arctic Ensemble

### 6.1 Reinken et al. (2026) TLM Validation (Table 2 & Table 3)
Our Python implementation reproduces all three Table 2 dynamic regimes (20×20 km cell, 1,000 yr): **A (Complete Drainage, v1):** $f_w(1000)=0.000, f_d=1.000, N=0$; **B (Oscillation, v2):** $f_w(1000)=0.323, f_{w,\max}=1.210, N=16.3$; **C (Stabilization, v2, $A_{\mathrm{lim}}=0.5$):** $f_w(1000)=0.505, N=94.0$. On Table 3 (40×40 km cell, 512 lakes, $f_w(0)=0.16$, 100 yr, synthetic lognormal initialization matching mean 50 ha since the Zenodo polygon file is gated):
- **Variant 1:** with merging $f_w(100) = 0.508$ (SD $0.110$), drain count $8\text{--}25$, $N(100) = 104.3$ (paper: $f_w = 0.53$, SD *"temporarily reached values of 0.16 and 0.07"*, drain count $5\text{--}17$, $N(100) = 161\text{--}266$); no merging $f_w(100) = 0.584$.
- **Variant 2:** with merging $f_w(100) = 0.526$ (SD $0.152$), drain count $1\text{--}14$, $N(100) = 102.6$ (paper: $f_w = 0.55$, SD *"up to 0.14 and 0.07"*, drain count $4\text{--}15$, $N(100) = 94\text{--}254$); no merging $f_w(100) = 0.591$ (matching ODE $0.589$ and PDE $0.589$). Merging lowers 100-yr water fraction by $\sim 0.065$ ($11\%$) via coarsening-enhanced drainage. Our Variant 1 `N(100)` falls below the paper's `161–266` range, likely because randomly placed synthetic initial circles overlap and merge immediately at `t = 1`.

### 6.2 Calibrated Pan-Arctic Scenarios (0 → +4 °C, SSP2-4.5 $\dot T = 0.02\,^\circ\mathrm{C}\,\mathrm{yr}^{-1}$, $\alpha = 3.0$)
Population stratified across Nitze (2018) T1–T4 × permafrost zones C/D/S/I × Chen (2023) 3 size classes (39 active groups; effective baseline MAAT mean/SD: thermokarst ice-rich $-7.27 \pm 4.18\,^\circ\mathrm{C}$, weighted mean $\bar\lambda_0 = 4.51\times 10^{-3}\,\mathrm{yr}^{-1}$ at `hazard_scale=10`; all-lakes $-5.45 \pm 4.48\,^\circ\mathrm{C}$, $\bar\lambda_0 = 1.90\times 10^{-3}\,\mathrm{yr}^{-1}$ at `hazard_scale=10`). Exact Binomial sampling over `(group, MAAT-stratum, sector)` lake counts is distributionally identical to individual Bernoulli lakes; when `dt < 1.0`, each annual Cox shock is held constant across its 1-yr calendar interval. Growth scenarios (`S0`, `S1d`) apply the identical exact logistic map $a_{k+1} = 2/[1+(2/a_k - 1)e^{-g\Delta t}]$ to surviving lakes in both mean-field and Monte Carlo (`S1d`: $\mathcal{R}_{\mathrm{mf}} = 1.378$ vs $\mathcal{R}_{\mathrm{mean}} = 1.362$; `S0`: $1.165$ vs $1.218$). (`commit` = extra fractional loss over a 200-yr plateau at $T = 4\,^\circ\mathrm{C}$.)

| Scenario | $A(4\,^\circ\mathrm{C})$ | $\mathcal{R}_{\mathrm{mean}}(0.5)$ | $\mathcal{R}_{\mathrm{depl}}(0.5)$ | $\mathcal{R}_{\mathrm{exc}}$ | $\mathcal{R}_{95}(0.5)$ | Commit |
|---|---:|---:|---:|---:|---:|---:|
| `S0_Null_Smooth_Indep` (growth+drain, $J=1$) | 1.105 | 1.218 | 1.000\* | 1.22\* | 1.360 | $-0.057$ |
| `S0b_Null_Nitze2020_Rate` ($J=1$) | 0.437 | 1.556 | 1.397 | 1.11 | 1.621 | 0.226 |
| `S1a_0C_Cliff_J10_Chen_TK` | 0.653 | 1.298 | 1.196 | 1.09 | 1.394 | 0.300 |
| `S1b_0C_Cliff_J10_Nitze_TK` | 0.141 | 1.477 | 2.022 | 0.73 | 1.534 | 0.106 |
| `S1c_0C_Cliff_J10_Nitze_All` | 0.239 | 1.445 | 1.723 | 0.84 | 1.503 | 0.182 |
| `S1d_0C_Cliff_J10_Nitze_Growth` | 0.180 | 1.362 | 1.883 | 0.72 | 1.422 | 0.126 |
| `S2a_Cox_Shocks_K21_ChenMatched` | 0.659 | 1.315 | 1.192 | 1.10 | 1.467 | 0.312 |
| `S2b_Cox_Shocks_K21_Nitze_AR05` | 0.144 | 1.484 | 2.010 | 0.74 | 1.662 | 0.116 |
| `S2c_Cox_Strong_K4_CV1_AR05` | 0.145 | 1.473 | 2.006 | 0.73 | 1.836 | 0.117 |
| `S3_Cascade_R0_07_Calibrated` (`cap=0.05`) | 0.051 | 1.754 | 2.615 | 0.67 | 1.955 | 0.049 |
| `S3_Cascade_R0_07_Cap100` (`cap=1.00`) | 0.051 | 1.764 | 2.624 | 0.67 | 2.008 | 0.048 |
| `S3b_Cascade_Rising_R0_0_to_085` (`cap=0.05`) | 0.003 | 1.680 | 4.089 | 0.41 | 1.830 | 0.003 |
| `S3b_Cascade_Rising_Cap100` (`cap=1.00`) | 0.003 | 1.676 | 4.148 | 0.40 | 1.947 | 0.003 |
| `S4_Hyp_NarrowMAAT_015x_Cliff` | 0.159 | 1.662 | 1.955 | 0.85 | 1.716 | 0.125 |
| `S4b_Hyp_SlowWarm_Narrow_J50` | 0.035 | 2.000 | 2.843 | 0.70 | 2.051 | 0.017 |
| `S4c_Hyp_SingleBand_m6_sd05` | 0.017 | 2.772 | 3.241 | 0.86 | 2.839 | 0.017 |

\*For `S0`, $A(4\,^\circ\mathrm{C}) > 1$ (net growth), so no declining exponential benchmark exists and $\mathcal{R}_{\mathrm{depl}}$ defaults to $1.000$. Removing the 5%/sector/yr cascade cap (`cap=1.00`) shifts `S3`/`S3b` $\mathcal{R}_{\mathrm{mean}}$ by $\le 0.01$ and $\mathcal{R}_{95}$ by $+0.05\text{--}0.12$. Note also in `S4c`, heterogeneous baseline hazards across permafrost zones/size classes lower $\mathcal{R}(0.5)$ from $2.91$ (homogeneous hazard, Theorem 2) to $2.77$. Notice committed post-warming drainage (`commit`) is large ($0.11\text{--}0.31$) in slow/moderate scenarios, consistent with Brovkin et al. (2025)'s emphasis on centennial disequilibrium.

**Ensemble convergence** (on `S2b` with $\phi=0$, annual shock held constant across sub-annual steps when $\Delta t < 1.0$; includes refinement to $N = 24{,}000, M = 320, \Delta t = 0.5$ *and* the real Chen 2023 count $N = 5.83\times 10^6$; exact mean-field $\mathcal{R}_{\mathrm{mf}} = 1.5011$ at $n_\theta=12$, $1.4993$ at $n_\theta=16$):

| $N_{\mathrm{lakes}}$ | $M_{\mathrm{ens}}$ | $\Delta t$ (yr) | $n_\theta$ | $A(4\,^\circ\mathrm{C})$ | $\mathcal{R}_{\mathrm{mf}}$ | $\mathcal{R}_{\mathrm{mean}}(0.5)$ | $\mathcal{R}_{95}(0.5)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2,000 | 40 | 2.0 | 6 | 0.1479 | 1.5173 | 1.5400 | 1.7743 |
| 6,000 | 80 | 1.0 | 8 | 0.1385 | 1.4919 | 1.4933 | 1.6109 |
| **12,000** | **160** | **1.0** | **12** | **0.1417** | **1.5011** | **1.4803** | **1.5912** |
| 24,000 (ref. +1) | 320 | 0.5 | 16 | 0.1408 | 1.4993 | 1.4876 | 1.6002 |
| 5,830,000 (real $N$) | 160 | 1.0 | 12 | 0.1436 | 1.5011 | 1.4984 | 1.5913 |

![2D Phase Diagrams for mean-curve R and shock-driven R_95](file://fig3_panarctic_phase_diagram.png)

*Figure 3 note:* Conditioning on baseline permafrost ($\theta \le 0\,^\circ\mathrm{C}$) eliminates the unphysical warm-tail decay rebound. Stars mark the estimated pan-Arctic regime ($\sigma_{\mathrm{MAAT}}/\alpha = 1.33\,^\circ\mathrm{C}, J = 10.9$). Panel (c) shows $\mathcal{R}_{95}(0.5\,^\circ\mathrm{C})$ reaches $\ge 3$ only at $(K_{\mathrm{eff}} = 1, \phi = 0.85)$.

## 7. Pillar 4: Observational Detectability Floor

Using Webb et al. (2026) Table 2 domain CVs ($1.8\%$ GSWO, $2.2\%$ GLAD, $3.8\%$ Sentinel-2) in a two-sided midpoint step-change OLS test controlling for a linear trend (`[1, t, step]`, exact `df = L - 3`, exact noncentral-$t$ power at 80%, $\alpha = 0.05$). Under AR(1) errors ($\phi = 0.5$), we compute the **exact finite-sample OLS sandwich variance inflation** $\sqrt{V_{\mathrm{AR}}[2,2]/(X'X)^{-1}[2,2]}$, where $V_{\mathrm{AR}} = (X'X)^{-1}(X'\Sigma X)(X'X)^{-1}$ and $\Sigma_{ij}=\phi^{|i-j|}$, giving inflation factors `0.949` ($L=10$), `1.259` ($L=20$), `1.403` ($L=30$), `1.529` ($L=50$), and `1.629` ($L=100$) (below the asymptotic $\sqrt{3} = 1.732$ because positive autocorrelation partially cancels in the trend-adjusted midpoint contrast at small $L$):

| Product (CV) | $L = 10\,\mathrm{yr}$ (iid / $\phi=0.5$) | $L = 20\,\mathrm{yr}$ (iid / $\phi=0.5$) | $L = 30\,\mathrm{yr}$ (iid / $\phi=0.5$) | $L = 50\,\mathrm{yr}$ (iid / $\phi=0.5$) | $L = 100\,\mathrm{yr}$ (iid / $\phi=0.5$) |
|---|---:|---:|---:|---:|---:|
| GSWO (1.8%) | 7.56% / 7.18% | 4.80% / 6.05% | 3.83% / 5.37% | 2.91% / 4.46% | 2.04% / 3.32% |
| GLAD (2.2%) | 9.24% / 8.77% | 5.87% / 7.39% | 4.68% / 6.56% | 3.56% / 5.45% | 2.49% / 4.06% |
| Sentinel-2 (3.8%) | 15.96% / 15.15% | 10.14% / 12.77% | 8.08% / 11.33% | 6.15% / 9.41% | 4.30% / 7.01% |
| Chen 2023 counts (21.8%) | — | 58.3% / 73.4% | 46.5% / 65.2% | 35.4% / 54.1% | 24.7% / 40.3% |

*(Caveat: Webb et al. 2026 CVs are 2016–2021 short-record interannual CVs including dry-condition mixed-pixel sensitivity; Sentinel-2 has higher variance partly from sharper detection of seasonal/wetland water dynamics, so actual sensor noise could differ over multi-decadal records.)*

![Scenario warming trajectories and observational step-detectability floor](file://fig4_trajectories_detectability.png)

## 8. Scope, Assumptions, Limitations, and Weakest Step

**Exact scope:** This analysis applies to the aggregate fractional surface area of Arctic permafrost-region lakes ($>1\,\mathrm{ha}$) under monotonic warming ($0 \to +4\,^\circ\mathrm{C}$ at $\dot T \in [0.01,\,0.04]\,^\circ\mathrm{C}\,\mathrm{yr}^{-1}$, $\alpha \in [2.5,\,3.5]$), using hazard-cliff, Cox-process, branching-cascade, and Reinken-type stochastic models parameterized from published summary statistics (not raw lake-polygon time series). It does *not* resolve sub-hectare ponds, floodplain dynamics (flagged separately by Brovkin et al. 2025), carbon/methane radiative feedbacks, or overshoot/cooling pathways.

**What remains open:** (i) Direct event-level calibration of both formation ($\lambda_f$) and drainage ($\lambda_d$) across all major circumpolar lake districts (raw Zenodo polygon inventories `7632013` and `15011122` were HTTP-403 gated); (ii) replacing zone-representative baseline MAAT distributions with gridded lake-area-weighted climatology (e.g., HydroLAKES + Obu 2019 + ERA5); (iii) testing dynamic ice-wedge/talik thermal physics, atmospheric blocking/persistence shifts ($\phi(T)$), and two-way hydrological–climate feedbacks inside a coupled ESM; (iv) extending satellite records past 30–50 yr with water-vs-inundated-vegetation discrimination.

**Weakest step:** The **parameterization of pan-Arctic effective sector count $K_{\mathrm{eff}}$ and baseline MAAT distribution** — specifically, inferring $K_{\mathrm{eff}}$ from a single global annual SD ($s = 332$ over $n = 20$ yr in Chen 2023, which mixes $\sim 50\%$ non-thermokarst lakes, unquantified Landsat coverage variation, and a $>50\%$ loss threshold) paired with one regional burst (Nitze 2020's NW Alaska $>25\%$ loss event in 2018), and assigning representative Gaussian MAAT bands per `(transect, permafrost zone)` rather than empirical gridded lake-weighted MAAT. If a future gridded audit finds that a large fraction of *thermokarst* lake area sits inside a much narrower thermal band (pre-truncation $\sigma_{\mathrm{MAAT}} \le 1.10\,^\circ\mathrm{C}$ at $J \le 100$), or if warming locks the Arctic into persistent synoptic extremes ($K_{\mathrm{eff}} \approx 1, \phi \gtrsim 0.8$), or if a threshold-triggered cascade drives synchronous multi-basin drainage across vast lowland plains exceeding our sector-level Poisson cascade model, $\mathcal{R}(0.5\,^\circ\mathrm{C})$ could move toward the $\ge 3$ corner mapped in Fig. 3.
