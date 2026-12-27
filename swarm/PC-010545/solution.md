# PC-010545: Do Abrupt Thermokarst Lake Changes Produce a Pan-Arctic Hydrological Transition?

**Verdict recommendation:** `partial` (conditional quantitative answer + empirical overdispersion audit + analytical criteria + calibrated multi-region simulation including lake formation, growth, and drainage + parameter provenance and sensitivity audit + detectability floor; full event-level pan-Arctic calibration of formation/drainage and coupled 3D permafrost–atmosphere ESM feedbacks remain open).

## 1. Question and Quantitative Metric

Consider the net surface area $A(T)$ of Arctic permafrost-region (and specifically thermokarst-prone ice-rich) lakes — counting lake formation, shoreline growth, and abrupt drainage — along a global warming pathway $T(t) \in [T_0, T_1]$ with $\Delta T_{\mathrm{tot}} = T_1 - T_0 = 4.0\,^\circ\mathrm{C}$. To test whether pan-Arctic lake area shifts *much faster than its average rate per degree* within a narrow warming window $w$ (here primarily $w = 0.5\,^\circ\mathrm{C}$, with sensitivity at $w = 0.25\,^\circ\mathrm{C}$ and $1.0\,^\circ\mathrm{C}$), we define the **net slope-amplification factor** and the **gross-variation amplification factor**
$$
\mathcal{R}(w) \;\equiv\; \frac{\max_{T \in [T_0, T_1-w]} \left|\frac{A(T+w)-A(T)}{w}\right|}{\left|\frac{A(T_1)-A(T_0)}{T_1-T_0}\right|}, \qquad
\mathcal{R}_{\mathrm{gross}}(w) \;\equiv\; \frac{\max_{T \in [T_0, T_1-w]} \left|\frac{A(T+w)-A(T)}{w}\right|}{\frac{1}{T_1-T_0}\int_{T_0}^{T_1}\left|\frac{dA}{dT}\right|dT}, \qquad
\mathcal{R}_0 \;\equiv\; \lim_{w\to 0^+} \mathcal{R}(w).
$$
Two normalization diagnostics are essential:
1. **Exponential depletion baseline:** Even a *time-invariant* constant hazard $\lambda_0$ without formation produces front-loaded decay $A(T) = A_0 e^{-\lambda_0 (T-T_0)/\dot T}$ with $\mathcal{R}_0 = x/(1-e^{-x})$ where $x = \lambda_0 \Delta T_{\mathrm{tot}} / \dot T$. For every declining scenario ($A(T_1) < A(T_0)$), we therefore also compute the **matched-depletion benchmark** $\mathcal{R}_{\mathrm{depl}}(w)$ of a constant-hazard exponential curve reaching the same final ratio $A(T_1)/A(T_0)$, and report the excess ratio $\mathcal{R}_{\mathrm{exc}}(w) \equiv \mathcal{R}(w)/\mathcal{R}_{\mathrm{depl}}(w)$.
2. **Non-monotonic growth-then-drainage cancellation:** When lake formation or shoreline growth exceeds early drainage so that $A(T)$ rises first and declines later, temporal sign cancellation shrinks the net-change denominator $|A(T_1)-A(T_0)|$ and can inflate $\mathcal{R}(w)$ arbitrarily high even on smooth trajectories. Reporting $\mathcal{R}_{\mathrm{gross}}(w)$ alongside $\mathcal{R}(w)$ (the two are equal on any monotonic trajectory) separates genuine local acceleration from near-zero net-change cancellation.

We operationalize a pronounced pan-Arctic hydrological transition over window $w = 0.5\,^\circ\mathrm{C}$ as $\mathcal{R}(0.5\,^\circ\mathrm{C}) \ge 3$ (and examine $\mathcal{R} \ge 2$ and $\ge 5$ in phase diagrams).

## 2. Summary of Findings

Within the explicitly scoped models and opened empirical records below:

1. **The naive independent-lake law of large numbers (LLN) fails empirically, yet pan-Arctic annual fluctuations remain strongly buffered.** In Chen et al. (2023; 5.83 million lakes $>1\,\mathrm{ha}$, 28,479 drainages during 2001–2020), annual count mean $\hat\mu = 1{,}424\,\mathrm{yr}^{-1}$ and SD $s = 332\,\mathrm{yr}^{-1}$ yield raw Fano factor $D = s^2/\hat\mu = 77.4$ and detrended residual Fano factor $D_{\mathrm{det}} = 68.0$ (95% $\chi^2_{18}$ CI $[38.8,\,148.7]$; `ddof=0` sensitivity: $65.1$), giving Cox-process shock CV $c_v = 0.217$ (95% CI $[0.163,\,0.322]$) — $8.2\times$ the Poisson SD ($\sqrt{1424}=37.7$). Under a doubly stochastic Poisson (Cox) model, combining this pan-Arctic shock CV with regional burst volatility bounded from Nitze et al. (2020; minimum 17-yr regional CV $\ge 1.52$ for counts, $\ge 1.14$ for area) implies $K_{\mathrm{eff}} \approx 21\text{--}49$ effective independent drainage sectors for $\mathrm{CV}_{\mathrm{reg}} = 1.0\text{--}1.52$ (average pairwise correlation $\bar\rho \approx 0.02\text{--}0.05$). As an extreme upper bound if only the $\sim 50\%$ thermokarst subset fluctuates and is uncorrelated with non-thermokarst lakes, $c_{v,\mathrm{TK}} \le 0.434$ and $K_{\mathrm{eff}} \ge 5.3\text{--}12.2$ for $\mathrm{CV}_{\mathrm{reg}} = 1.0\text{--}1.52$ (or $1.3$ at $\mathrm{CV}_{\mathrm{reg}} = 0.5$).
2. **Cross-region cancellation and gross turnover further smooth observed net changes.** Across the four continental transects of Nitze et al. (2018) Table 1 (643,304 lakes; $118{,}182\,\mathrm{km}^2$ in 2014), regional net changes over 1999–2014 carry opposite signs (T1 W. Siberia $-5.46\%$, T2 E. Siberia $+3.67\%$, T3 Alaska $-0.62\%$, T4 E. Canada $-0.24\%$), yielding sign-cancellation ratio $\kappa = |\sum \Delta A_r|/\sum|\Delta A_r| = 0.735$ overall ($0.730$ on high+medium ice only; $0.471$ across permafrost zones C/D/S/I) and gross-turnover-to-net ratio $4.49\times$ ($4.43\times$ on high+medium ice; $5.36\times$ across C/D/S/I).
3. **Across calibrated multi-region pan-Arctic scenarios with broad thermal spread and formation from zero up to initial drainage balance ($\gamma = f/\lambda_0 \in [0, 1]$) at baseline hazard scaling, $\mathcal{R}(0.5\,^\circ\mathrm{C})$ stays below 3 — but exceeds 3 under net-canceling excess formation, high unreplenished hazard scale, or narrow single-band warming.** Under SSP2-4.5 ($\dot T = 0.02\,^\circ\mathrm{C}\,\mathrm{yr}^{-1}$, Arctic amplification $\alpha = 3.0$, $0 \to +4\,^\circ\mathrm{C}$):
   - **No-formation baseline scenarios (`S0–S3b`, including `cap_s = 1.00` cascade checks):** $\mathcal{R}_{\mathrm{mean}}(0.5\,^\circ\mathrm{C}) \in [1.22,\,1.76]$ ($\mathcal{R}_{\mathrm{exc}} \in [0.40,\,1.22]$) and 95th-percentile single-realization $\mathcal{R}_{95}(0.5\,^\circ\mathrm{C}) \in [1.36,\,2.01]$.
   - **With lake formation up to initial balance ($\gamma \in [0.5, 1.0]$, constant or permafrost-limited stopping above $0\,^\circ\mathrm{C}$) and/or logistic shoreline growth, Cox shocks, and cascades at baseline hazard scaling:** $\mathcal{R}_{\mathrm{mean}}(0.5\,^\circ\mathrm{C}) \in [1.29,\,2.70]$ and $\mathcal{R}_{95}(0.5\,^\circ\mathrm{C}) \in [1.38,\,2.96]$ (at Nitze's baseline scale 10: `S1b` with $\gamma = 1$ gives $1.41$ mean / $1.48\text{--}1.51$ 95th; `S1d` combining formation + growth + drainage gives $1.68\text{--}1.71$ mean / $1.77\text{--}1.82$ 95th; `S2b` + formation + growth gives $1.71$ / $2.07$; `S3b` rising cascade + formation + growth gives $2.23$ / $2.52$, or $2.56$ / $2.88$ with uncapped cascade `cap_s=1.00`; at Chen's scale 1, adding both Nitze-2018 growth and balanced formation double-counts water gain and gives $2.70$ / $2.96$, $\mathcal{R}_{\mathrm{gross}} = 2.06$).
   - **Three explicit regimes where the model DOES reach $\mathcal{R}(0.5\,^\circ\mathrm{C}) \ge 3$:**
     1. *Excess formation / non-monotonic net cancellation:* When formation exceeds initial drainage ($\gamma > 1$), early expansion followed by late drainage shrinks $|A(4)-A(0)|$: mean-field $\mathcal{R}(0.5\,^\circ\mathrm{C})$ crosses $3$ at $\gamma = 2.29$ (`const`) / $2.64$ (`permafrost_only`) on `S1b` (reaching $4.99$ / $3.52$ at $\gamma = 3$) and at $\gamma = 1.88$ / $2.15$ on `S1d` (+growth), or when Nitze-2018 observed gross gain is paired with Chen-2023 drainage rates (`R = 33.6` as $A(4) \to 1.008$, or `4.56` permafrost-only), while $\mathcal{R}_{\mathrm{gross}}(0.5\,^\circ\mathrm{C})$ stays $\le 2.39$. Under warming-ramped permafrost formation ($f \propto (1+0.5T)\mathbf{1}_{m<0}$) shutting off abruptly at $0\,^\circ\mathrm{C}$, even $\mathcal{R}_{\mathrm{gross}}$ reaches $2.99\text{--}3.07$ at $\gamma = 1.5\text{--}2.0$ ($\mathcal{R} = 3.13\text{--}4.98$).
     2. *Single narrow thermal band (`S4c`, $\sigma = 0.5\,^\circ\mathrm{C}, J = 10.9$):* The original $-6\,^\circ\mathrm{C}$ band ($\mathcal{R}_{\mathrm{mean}} = 2.77$ without formation) is **not** a limiting case. Without formation, moving only the band centre warmer crosses $\mathcal{R} = 3$ at $\mu_{\mathrm{MAAT}} = -4.82\,^\circ\mathrm{C}$ and gives $\mathcal{R}_{\mathrm{mean}} = 3.18$ at $-4\,^\circ\mathrm{C}$, $3.43$ at $-3\,^\circ\mathrm{C}$, $3.69$ at $-2\,^\circ\mathrm{C}$, and $4.00$ at $-1\,^\circ\mathrm{C}$ (because less pre-cliff decay occurs before $T_\times = -\mu/\alpha$, though $\mathcal{R}_{\mathrm{exc}} \in [0.84, 0.90]$ stays below matched depletion). Adding constant or permafrost-only formation at $-6\,^\circ\mathrm{C}$ eliminates pre-cliff decay, crossing $\mathcal{R} = 3$ at $\gamma = 0.156$ (`const`) / $0.143$ (`pf_only`) and raising $\mathcal{R}$ to $4.31$ mean-field ($4.28\text{--}4.29$ MC mean) at $\gamma = 1.0$ (and $4.17\text{--}5.58$ across $\mu \in [-10, -1]\,^\circ\mathrm{C}$).
     3. *High unreplenished hazard scale:* On `S1b` without formation, increasing `hazard_scale` from $10$ to $30$ raises mean-field $\mathcal{R}(0.5\,^\circ\mathrm{C})$ from $1.49$ to $2.74$ (MC $2.76$) and crosses $3$ at `hazard_scale = 35.08` ($\bar\lambda_0 = 1.58\times 10^{-2}\,\mathrm{yr}^{-1}$, reaching $3.24$ at $40$ and $3.68$ at $50$). This rise is driven by artificial $T=0$ exponential depletion ($T^* = 0.25\,^\circ\mathrm{C}$, $\mathcal{R}_{\mathrm{exc}} \le 0.97$, nearly matched by the no-cliff $J=1$ curve at $2.49\text{--}3.39$); adding balanced initial formation ($\gamma = 1$) removes the $T=0$ disequilibrium and keeps `S1b` flat at $\mathcal{R} \in [1.37,\,1.56]$ across `hazard_scale` $= 0.5\text{--}50$ (`1.38` MC at scale $30$).
   - *Threshold-definition caveat:* Chen et al. (2023) define drainage as $>50\%$ area loss, whereas Nitze et al. (2020) use $>25\%$ loss; the `S1b`/`S2`/`S3`/`S4` runs apply Nitze's $10.9\times$ jump factor and elevated hazard scale on Chen's size-class ratios, which should be interpreted as an upper-end hazard parameterization rather than a single harmonized event definition.
4. **Mean-MAAT-dependent parameter corner required for $\mathcal{R}(0.5\,^\circ\mathrm{C}) \ge 3$:**
   - **Common $0\,^\circ\mathrm{C}$ MAAT cliff** (permafrost-conditioned $\mathcal{N}(\mu_{\mathrm{MAAT}},\sigma_{\mathrm{MAAT}}^2)\mid\theta \le 0\,^\circ\mathrm{C}$, $\alpha = 3$, $\dot T = 0.02\,^\circ\mathrm{C}\,\mathrm{yr}^{-1}$, exact `brentq` intercepts on $n_\theta = 1600, \Delta T = 0.01\,^\circ\mathrm{C}$): the original Fig. 3 boundaries ($\sigma_{\mathrm{MAAT}}/\alpha \le 0.366\,^\circ\mathrm{C}$ for Nitze 2020, $\le 0.228\,^\circ\mathrm{C}$ for Chen 2023 at $J \le 100$) apply **only to $\mu_{\mathrm{MAAT}} = -6\,^\circ\mathrm{C}$ without formation** and shift in **opposite directions** with $\mu_{\mathrm{MAAT}}$:
     - At the **Nitze (2020) rate** ($\lambda_0 = 3.82\times 10^{-3}\,\mathrm{yr}^{-1}$, $\gamma = 0$), warming $\mu_{\mathrm{MAAT}}$ from $-10\,^\circ\mathrm{C}$ to $-1\,^\circ\mathrm{C}$ expands the $J \le 100$ spread ceiling from $\sigma_{\mathrm{MAAT}}/\alpha = 0.257\,^\circ\mathrm{C}$ to $0.937\,^\circ\mathrm{C}$ (post-truncation $\mathrm{SD}/\alpha = 0.257$ to $0.627\,^\circ\mathrm{C}$; at $J=10.9$: $0.048$ to $0.451\,^\circ\mathrm{C}$) and lowers $\min J$ at $\sigma/\alpha = 0.15\,^\circ\mathrm{C}$ from $16.93$ to $6.38$.
     - At the **Chen (2023) rate** ($\lambda_0 = 2.44\times 10^{-4}\,\mathrm{yr}^{-1}$, $\gamma = 0$), cooling $\mu_{\mathrm{MAAT}}$ from $-2\,^\circ\mathrm{C}$ to $-10\,^\circ\mathrm{C}$ expands the $J \le 100$ spread ceiling from $0.181\,^\circ\mathrm{C}$ to $0.767\,^\circ\mathrm{C}$ (and at $J=10.9$ reaches $0.565\,^\circ\mathrm{C}$ at $-10\,^\circ\mathrm{C}$, because late-window crossing compresses a small total loss into the final $0.67\,^\circ\mathrm{C}$).
     - Adding **balanced formation ($\gamma = 1$)** widens the $\mathcal{R} \ge 3$ corner substantially at moderate-to-cold means (at $\mu = -6\,^\circ\mathrm{C}$, Nitze rate: max $\sigma/\alpha$ rises from $0.366$ to $0.509\,^\circ\mathrm{C}$ at $J=100$ and $0.145$ to $0.374\,^\circ\mathrm{C}$ at $J=10.9$; at $\mu \le -8\,^\circ\mathrm{C}$, zero pre-cliff slope yields $\mathcal{R} \ge 3$ even for $J \to 1^+$). Even so, at the estimated pan-Arctic spread ($\sigma_{\mathrm{MAAT}}/\alpha = 1.33\,^\circ\mathrm{C}, J = 10.9$), $\mathcal{R}(0.5\,^\circ\mathrm{C})$ remains below $3$ across all tested $\mu_{\mathrm{MAAT}} \in [-10, -1]\,^\circ\mathrm{C}$ ($1.09\text{--}1.84$ Nitze $\gamma=0$, $1.42\text{--}2.05$ Nitze $\gamma=1$; $1.26\text{--}2.06$ Chen $\gamma=0$, $1.31\text{--}2.64$ Chen $\gamma=1$).
   - **Correlated interannual weather shocks alone** ($\mathrm{CV}_{\mathrm{reg}} = 1.0$, Nitze rate, $J=1$): achieving $\mathcal{R}_{95}(0.5\,^\circ\mathrm{C}) \ge 3$ requires *both* $K_{\mathrm{eff}} = 1$ (circumpolar synoptic lockstep) *and* multi-year AR(1) persistence $\phi \gtrsim 0.80$ ($\mathcal{R}_{95} = 3.14$ at $K_{\mathrm{eff}}=1, \phi=0.85$; vs $1.97$ at $\phi=0$). Over a 1-yr window ($w = 0.02\,^\circ\mathrm{C}$), weather bursts readily generate *apparent* instantaneous spikes ($\mathcal{R}_{95} = 2.51\text{--}12.85$ for $c_v = 0.217\text{--}1.00$), which average down rapidly over $w = 0.5\,^\circ\mathrm{C}$ (25 yr at $0.02\,^\circ\mathrm{C}\,\mathrm{yr}^{-1}$).
5. **Exact closed-form solution and invariant for Reinken et al. (2026) Eq. (C2) (no-merging limit, $\lambda_f = 0$, Variant 2):** we derive both the invariant $A_w(N) = N[\bar a_0 + (\mu/\lambda_d)\ln(N_0/N)]$ and exact time-domain solution $\bar a(t)=\bar a_0 e^{\mu t}$, $N(t)=N_0\exp[-(\lambda_d\bar a_0/\mu)(e^{\mu t}-1)]$, verified to $4.20\times 10^{-13}$ (RK4 ODE invariant), $1.1\times 10^{-12}$ / $1.1\times 10^{-15}$ (ODE vs exact $N(100), A_w(100)$), and $1.09\times 10^{-4}$ (Crank–Nicolson Fokker–Planck PDE at $n_z=800, \Delta t=0.025\,\mathrm{yr}$, clean 2nd-order convergence). Our TLM Monte Carlo reproduces Reinken et al. (2026) Table 2 regimes and Table 3 Eastern Siberia 100-yr water fractions ($f_w(100) = 0.508$ Variant 1 vs paper $0.53$; $0.526$ Variant 2 vs paper $0.55$; note paper reports SD *"temporarily reached values of 0.16"* / *"up to 0.14"*, not year-2099 SDs).
6. **Observational step-detectability floor:** given Webb et al. (2026) inter-product surface-water CV ($1.8\%$ GSWO, $2.2\%$ GLAD, $3.8\%$ Sentinel-2 across 245,166 lakes), exact noncentral-$t$ power (`df = L - 3`, 80% power, $\alpha = 0.05$) shows that separating a mid-record step from a linear trend requires a step $\ge 3.83\text{--}8.08\%$ over 30 yr ($\ge 5.37\text{--}11.33\%$ with exact finite-sample OLS AR(1) sandwich inflation at $\phi = 0.5$) and $\ge 2.04\text{--}4.30\%$ over 100 yr ($\ge 3.32\text{--}7.01\%$ at $\phi = 0.5$). For annual drainage counts (Chen 2023 detrended $\mathrm{CV} = 0.218$), a 50-yr (100-yr) record can only detect steps $\ge 35.4\%$ ($\ge 24.7\%$) iid, or $\ge 54.1\%$ ($\ge 40.3\%$) at $\phi = 0.5$.

## 3. Opened Data Sources and Reproducibility

All empirical inputs are transcribed verbatim in [empirical_data.json](file://empirical_data.json) from directly opened open-access sources (accessed 2026-12-25; Zenodo returned HTTP 403 anti-bot gate, Springer/Nature HTML returned 503, MDPI returned 403 — none were bypassed):

- **Reinken et al. (2026)**, *The Cryosphere* 20, 1967–1995 (`10.5194/tc-20-1967-2026`): full HTML, `t01–t03.xlsx`, and open GitHub code `https://github.com/cowniflow/TLM` (`model.py`, `parameterization.py`, `README.md`, `parameter/*.txt`).
- **Brovkin et al. (2025)**, *Surveys in Geophysics* 46, 303–326 (`10.1007/s10712-025-09885-9`): full XML via EuropePMC `PMC12095457`.
- **Chen et al. (2023)**, *Nature Communications* 14, 7359 (`10.1038/s41467-023-43207-0`): full XML via NCBI E-utilities `PMC10652023`.
- **Nitze et al. (2018)**, *Nature Communications* 9, 5423 (`10.1038/s41467-018-07663-3`): full XML via EuropePMC `PMC6303350` / NCBI `PMC6303350`, Table 1.
- **Nitze et al. (2020)**, *The Cryosphere* 14, 4279–4297 (`10.5194/tc-14-4279-2020`): full HTML, `t01–t03.xlsx`, and PANGAEA metadata `10.1594/PANGAEA.922808`.
- **Webb et al. (2026)**, *Scientific Reports* 16, 5816 (`10.1038/s41598-026-35981-w`): full XML via NCBI E-utilities `PMC12894664`, Table 2.
- **Olefeldt et al. (2016)**, *Nature Communications* 7, 13043 (`10.1038/ncomms13043`): full XML via NCBI E-utilities `PMC5062615`, Table 2 ($1.30\times 10^6\,\mathrm{km}^2$ lake thermokarst landscape out of $18.41\times 10^6\,\mathrm{km}^2$ permafrost region).
- Metadata/abstracts only (not full text): Millman et al. (2026, EarthArXiv `10.31223/x58r3m`), Pascaud et al. (2026, ESPL `10.1002/esp.70467`), Liu et al. (2025, GSF `10.1016/j.gsf.2025.102147`, search summary only), Nitzbon et al. (2024, NCC `10.1038/s41558-024-02011-4`, search summary only).

**Reproduction command** (runs in ~555 s on 1 CPU core, <400 MB RAM):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -u analyze_thermokarst.py
```
Outputs: `results_summary.json`, `fig1_empirical_synchrony.png`, `fig2_lln_reinken_bimodal.png`, `fig3_panarctic_phase_diagram.png`, `fig4_trajectories_detectability.png`, `fig5_formation_and_sensitivity.png`. A fast (`<2 s`) standalone analytical and consistency check is provided in `verify_analytical.py` (`python3 verify_analytical.py`).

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

### Theorem 2 — Survival-Hazard Cliff Integral, Damköhler Scaling, and Exact $\gamma=1$ Formation Identity
Let baseline MAAT $\theta \sim g(\theta)$ evolve as $m(T) = \theta + \alpha(T - T_0)$ at constant warming rate $\dot T$, with drainage hazard $\lambda(m) = \lambda_0 + (\lambda_1 - \lambda_0)\mathbf{1}_{m \ge T_c}$ ($T_c = 0\,^\circ\mathrm{C}$, jump ratio $J = \lambda_1/\lambda_0$) and area-equivalent formation rate $f(m)$ ($f_0 = \gamma \lambda_0$ for $m < T_c$, and either $f_1 = f_0$ for constant formation or $f_1 = 0$ for permafrost-limited formation). Each stratum satisfies $\dot T\, dA_\theta/dT = f(m) - \lambda(m) A_\theta$ with $A_\theta(T_0) = 1$, admitting an exact piecewise-exponential closed form (`survival_hazard_curve_with_formation`, matching the no-formation formula at $\gamma = 0$ to $1.03\times 10^{-14}$). Without formation ($\gamma = 0$):
$$
S(T) = \int g(\theta)\exp\!\left(-\frac{\lambda_0\,(T\wedge T_\times - T_0)_+ + \lambda_1\,(T - T_0\vee T_\times)_+}{\dot T}\right)d\theta, \qquad T_\times(\theta) = T_0 + \frac{T_c - \theta}{\alpha}.
$$
The dimensionless **drainage-to-warming Damköhler number** is $\mathrm{Da} = (\lambda_1 - \lambda_0)\sigma_{\mathrm{MAAT}}/(\alpha \dot T)$.
- **Adiabatic narrow limit** ($\sigma_{\mathrm{MAAT}} \to 0, \mathrm{Da} \to \infty$): $S(T)$ approaches a step, so $\mathcal{R}(w) \to \Delta T_{\mathrm{tot}}/w$ ($= 8.000$ for $\Delta T_{\mathrm{tot}}=4, w=0.5$). Verified: **`8.0000`**.
- **Constant-hazard limit** ($J = 1, \gamma = 0$): $S(T) = e^{-\lambda_0(T-T_0)/\dot T}$, $\mathcal{R}_0 = x/(1-e^{-x})$. Verified: $\max|S-S_{\mathrm{exact}}| = \mathbf{1.03\times 10^{-14}}$, $\mathcal{R}_{0,\mathrm{num}} = 1.581973$ vs exact $1.581977$ (2nd-order one-sided derivative).
- **Exact single-cohort closed-form formula & hazard-independent adiabatic mixture limit (verified in `verify_analytical.py`):** For a single cohort at $\theta = \mu \le 0$ crossing $0\,^\circ\mathrm{C}$ at $T_\times = -\mu/\alpha$ with $r_0 = \lambda_0/\dot T$ and constant formation $\gamma = f/\lambda_0$, writing $A_\times = \gamma + (1-\gamma)e^{-r_0 T_\times}$ and $w_+ = \min(w, \Delta T_{\mathrm{tot}}-T_\times)$,
  $$
  \mathcal{R}_{\sigma\to 0}(w;\,\mu,\gamma,\lambda_0,J) \;=\; \frac{\Delta T_{\mathrm{tot}}}{w}\,\frac{(A_\times - \gamma/J)(1 - e^{-J r_0 w_+})}{1 - \gamma/J - (A_\times - \gamma/J)e^{-J r_0(\Delta T_{\mathrm{tot}}-T_\times)}}
  $$
  (verified against `survival_hazard_curve_with_formation` to $\le 3.0\times 10^{-6}$ across $\mu \in \{-10,-6,-4,-3,-2\}\,^\circ\mathrm{C}$ and $\gamma \in \{0,1\}$). This single expression explains all three sensitivities analytically: (i) at $\gamma = 0$, $A_\times = e^{-r_0 T_\times} = e^{+r_0 \mu/\alpha}$ grows exponentially as $\mu$ warms toward $0\,^\circ\mathrm{C}$, driving `S4c` above $3$ for $\mu > -4.82\,^\circ\mathrm{C}$; (ii) at $\gamma = 1$, $A_\times = 1$ eliminates pre-cliff decay and cancels $(1 - J^{-1})$ identically, giving $\mathcal{R}_{\sigma\to 0} = (\Delta T_{\mathrm{tot}}/w)(1 - e^{-J r_0 w_+})/(1 - e^{-J r_0(\Delta T_{\mathrm{tot}}-T_\times)})$ (which exceeds $5$ across $\mu \in [-10, -2]\,^\circ\mathrm{C}$ and rises near $\mu \to -10\,^\circ\mathrm{C}$ as $\Delta T_{\mathrm{tot}}-T_\times$ shrinks); and (iii) for a broad pan-Arctic MAAT mixture with CDF $F(T) = \mathbb{P}(\theta + \alpha T \ge 0)$ at $\gamma = 1$, taking $\lambda_0 \to \infty$ converges to the **hazard-independent adiabatic ceiling** $(\Delta T_{\mathrm{tot}}/w)\max_T[F(T+w)-F(T)]/[F(\Delta T_{\mathrm{tot}})-F(0)] = \mathbf{1.359}$ (permafrost-conditioned; `1.324` untruncated, $F(0)=0.0227, F(4)=0.8706$; matching numerical `hazard_scale = 1000` at `1.368` / `1.334`), proving why `S1b` with balanced formation remains bounded near $\sim 1.37$ regardless of `hazard_scale`.
- **Exact $\gamma = 1$ formation scaling identity:** When every permafrost stratum ($\theta \le T_c$) starts at initial steady state ($\gamma = 1$, $f_0 = \lambda_{0,i}$) and shares the same jump factor $J > 1$, $A_i(T) \equiv 1$ for $T \le T_\times$, and for $T > T_\times$ we have $1 - A_i^{\mathrm{const}}(T) = (1 - J^{-1})\,[1 - A_i^{\mathrm{pf}}(T)]$ identically. Because $\mathcal{R}(w)$ is invariant under affine rescaling $A \mapsto 1 + c(A-1)$, constant and permafrost-only formation yield **identically equal $\mathcal{R}(w)$ at $\gamma = 1$** across arbitrary weighted strata (verified on the 39-group pan-Arctic ensemble to $6.66\times 10^{-16}$), while absolute losses are $J/(J-1) = 1.101\times$ larger under permafrost-only formation. Moreover, if $T_\times > T_1 - \Delta T_{\mathrm{tot}}/3$ (e.g., $\mu_{\mathrm{MAAT}} < -8\,^\circ\mathrm{C}$ for $\alpha=3$), zero pre-cliff slope concentrates all area change into $[T_\times, T_1]$, forcing $\mathcal{R}(w) \ge \Delta T_{\mathrm{tot}}/\max(w, T_1-T_\times) > 3$ even as $J \to 1^+$ (when total area change is tiny).
- **Kinetic lag at $\mu = -6\,^\circ\mathrm{C}$ vs warmer bands and formation:** At $\mu = -6\,^\circ\mathrm{C}, \sigma_{\mathrm{MAAT}} = 0.5\,^\circ\mathrm{C}, \alpha=3.0, \dot T=0.02\,^\circ\mathrm{C}\,\mathrm{yr}^{-1}$ ($\mathrm{Da} = 0.315$), a $10.9\times$ cliff at the Nitze (2020) rate without formation yields $\mathcal{R}(0.5\,^\circ\mathrm{C}) = 2.91$ (Fig. 2c, bimodal $f_{\mathrm{narrow}}=1.0$); slowing warming to $0.01\,^\circ\mathrm{C}\,\mathrm{yr}^{-1}$ with $\alpha=3.5$ ($\mathrm{Da} = 0.540$) gives $3.16$. However, moving the narrow band warmer ($\mu = -3\,^\circ\mathrm{C}$, $\gamma=0$, reaching $3.49$ and crossing $3$ at $f_{\mathrm{narrow}} \approx 0.78$) or adding balanced initial formation ($\mu = -6\,^\circ\mathrm{C}$, $\gamma = 1$, reaching $4.17$ and crossing $3$ at $f_{\mathrm{narrow}} \approx 0.53$) removes pre-cliff depletion and pushes this bimodal system above $3$ even at $\dot T = 0.02\,^\circ\mathrm{C}\,\mathrm{yr}^{-1}$ (Fig. 2c; Secs. 6.3–6.4). Broad uniform MAAT ($[-12, 0]\,^\circ\mathrm{C}$) gives $\mathcal{R}(0.5) = 1.335$.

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

### 6.2 Pan-Arctic Model Parameters and Explicit Provenance (Published vs. Assumed)
The pan-Arctic population is stratified across Nitze (2018) transects T1–T4 $\times$ permafrost zones C/D/S/I $\times$ Chen (2023) 3 size classes (39 active groups; effective baseline MAAT mean/SD: thermokarst ice-rich $-7.27 \pm 4.18\,^\circ\mathrm{C}$, weighted mean $\bar\lambda_0 = 4.51\times 10^{-3}\,\mathrm{yr}^{-1}$ at `hazard_scale = 10`; all-lakes $-5.45 \pm 4.48\,^\circ\mathrm{C}$, $\bar\lambda_0 = 1.90\times 10^{-3}\,\mathrm{yr}^{-1}$ at `hazard_scale = 10`). Because several thermal and hazard parameters in `build_panarctic_population` and `run_panarctic_ensemble` are set in code rather than taken verbatim from published tables, every input is listed below with its exact provenance label:

| Parameter | Values used in baseline model | Provenance | Basis / notes |
|---|---|---|---|
| Transect $\times$ zone lake area `area_2014_km2` | T1–T4 $\times$ C/D/S/I (13 nonzero cells) | **Published** | Nitze et al. (2018) Table 1 (`empirical_data.json`). |
| Transect high+med ice share `ice_frac` | T1 $75.1\%$, T2 $80.9\%$, T3 $91.1\%$, T4 $0.44\%$ | **Published** (value) / **Assumption** (uniform across C/D/S/I) | Values from Nitze et al. (2018) Table 1; applied uniformly across zones within each transect because Table 1 does not cross-tabulate ice content $\times$ zone. |
| Observed gross annual water gain `g_ann` | `(growth_km2 / area_2014_km2) / 15` (raw range `0.00031–0.00503` $\mathrm{yr}^{-1}$) | **Published** (value) / **Assumption** (clamp `[0, 0.01]` $\mathrm{yr}^{-1}$, inactive) | Nitze et al. (2018) Table 1 1999–2014 `growth_km2` (combines shoreline expansion and new ponds/lakes $>1\,\mathrm{ha}$); none of the 13 active cells hits the `[0, 0.01]` clamp. |
| Size-class area shares & relative hazards | Small $(0.235, 0.64\%)$, Med $(0.409, 0.50\%)$, Large $(0.356, 0.38\%)$; overall $0.61\%$ | **Published** | Chen et al. (2023) Results (1984–2020 lake-wise densities); scaled to 2001–2020 pan-Arctic rate $\lambda_{\mathrm{pan}} = 2.44\times 10^{-4}\,\mathrm{yr}^{-1}$. |
| Cliff jump factor $J$ | $J = 10.9$ (baseline cliffs); $J=1$ (null); $J=50$ (`S4b`) | **Published** (value) / **Assumption** (step function at $0\,^\circ\mathrm{C}$) | Count burst factor 2018 vs 1999–2014 in NW Alaska (Nitze et al., 2020; $>25\%$ loss threshold); applied as an instantaneous step at local MAAT $= 0\,^\circ\mathrm{C}$. |
| Baseline MAAT `maat_specs` $(\mu, \sigma)$ ($^\circ\mathrm{C}$) | **T1 W. Sib.:** C $(-9.0, 2.5)$, D $(-3.5, 1.5)$, S $(-1.5, 1.0)$, I $(-0.5, 0.8)$<br>**T2 E. Sib.:** C $(-11.5, 2.5)$, D $(-4.0, 1.5)$, S $(-2.0, 1.0)$, I $(-0.5, 0.8)$<br>**T3 Alaska:** C $(-8.5, 3.0)$, D $(-2.5, 1.5)$, S $(-1.0, 1.0)$, I $(-0.5, 0.8)$<br>**T4 E. Can.:** C $(-7.5, 2.5)$, D $(-3.0, 1.5)$, S $(-1.0, 1.0)$, I $(0.0, 0.8)$ | **Assumption** | Representative zone-level climate bands chosen consistently with broad permafrost zonation literature (continuous $\lesssim -8\,^\circ\mathrm{C}$, discontinuous $-4$ to $-2\,^\circ\mathrm{C}$, sporadic/isolated $-2$ to $0\,^\circ\mathrm{C}$; Nitze 2020 ground temps $-3.5$ to $-0.8\,^\circ\mathrm{C}$), **not** measured lake-weighted MAATs from the four transects. Sensitivity in Sec. 6.5. |
| Permafrost-zone hazard multiplier `zone_mult` | `C: 0.7`, `D: 2.0`, `S: 1.3`, `I: 1.0` | **Assumption** | Qualitatively motivated by Chen et al. (2023) Fig. 1h/4h (discontinuous *spatial* density $\sim 2.5\times$ average; lake-wise zone ratios are not tabulated numerically in the main text). Sensitivity in Sec. 6.5. |
| Thermokarst hazard multiplier `tk_mult` | `2.5` (`thermokarst_ice_rich`) vs `1.0` (`all_lakes`) | **Assumption** | Qualitatively motivated by Chen et al. (2023) Fig. 1h/4d (very-likely TK *spatial* density $\sim 3\times$ average; large-lake lake-wise density $3\text{--}4\times$). Algebraically enters only via product `tk_mult * hazard_scale`. Sensitivity in Sec. 6.5. |
| Baseline `hazard_scale` | `1.0` (Chen-rate: `S0/S1a/S2a`), `3.0` (`S3`), `10.0` (Nitze-rate proxy: `S0b/S1b–d/S2b–c/S3b/S4`) | **Assumption** (cross-study scaling) | Bridges Chen (2023) $>50\%$ loss pan-Arctic rate ($2.44\times 10^{-4}\,\mathrm{yr}^{-1}$) to Nitze (2020) $>25\%$ loss NW Alaska rate ($3.82\times 10^{-3}\,\mathrm{yr}^{-1}$; `scale=10` gives weighted mean $\bar\lambda_0 = 4.51\times 10^{-3}\,\mathrm{yr}^{-1}$). Sensitivity (`0.5–50`) in Sec. 6.5. |
| Formation ratio $\gamma = f/\lambda_0$ & mode | `0` (drainage-only), `0.5–1.0` (balanced), sweep `0–3.0`; `const`, `permafrost_only`, `permafrost_ramp`, `nitze_gain` | **Assumption** (parametric sweep) | Area-equivalent formation rate relative to baseline $\lambda_0$ (or Nitze 2018 observed gross gain `g_ann`). Sensitivity in Sec. 6.3. |
| Cox-shock & cascade parameters | `K_eff = 21` (`S2a/S2b/S3/S3b`) or `4` (`S2c`); `cv_reg = c_v*sqrt(21) = 0.996` or `1.0`; `phi_ar1 = 0, 0.5`; `R0_cascade = 0.7`, `R0_rising`: $0 \to 0.85$ over $0 \to 2\,^\circ\mathrm{C}$; `cap_s`: `0.05` & `1.00` | **Inferred** (`K_eff`, `cv_reg`) / **Assumption** (`phi_ar1`, `R0`, `cap_s`) | `K_eff = 21` with `cv_reg ≈ 1.0` matches Chen (2023) detrended shock CV $0.217$ (Sec. 4.2); persistence $\phi$ and branching parameters are exploratory stress tests. |
| Logistic growth cap, warming rate $\dot T$, amplification $\alpha$ | Cap $2 A_0$; $\dot T = 0.02\,^\circ\mathrm{C}\,\mathrm{yr}^{-1}$ ($0.01$ in `S4b`); $\alpha = 3.0$ | **Assumption** | Standard SSP2-4.5 warming and Arctic amplification; structural assumption for logistic shoreline saturation. |

### 6.3 Calibrated Pan-Arctic Scenarios: Drainage-Only and With Lake Formation & Growth
In `run_panarctic_ensemble`, exact Binomial survival draws over `(group, MAAT-stratum, sector)` lake counts are now paired with **exact continuous-time Poisson-thinning lake births** ($\text{births} \sim \mathrm{Poisson}[N_{0,c} (f_c/\lambda_{\mathrm{eff},c})(1 - e^{-\lambda_{\mathrm{eff},c}\Delta t})]$), which is distributionally identical to individual birth–death lakes and matches the exact mean-field ODE $dA_i/dt = f_i - \lambda_i A_i$ with zero splitting error for piecewise-constant rates. When `include_growth=True`, surviving lakes expand via the exact logistic map $a_{k+1} = 2/[1+(2/a_k-1)e^{-g\Delta t}]$ and newborn lakes enter at unit normalized area (grown by $\Delta t/2$), aligned identically between mean-field and Monte Carlo. (`commit` = extra fractional loss over a 200-yr plateau at $T = 4\,^\circ\mathrm{C}$.)

| Scenario | Formation / Growth | $A(4\,^\circ\mathrm{C})$ | $\mathcal{R}_{\mathrm{mean}}(0.5)$ | $\mathcal{R}_{\mathrm{gross}}(0.5)$ | $\mathcal{R}_{\mathrm{depl}}(0.5)$ | $\mathcal{R}_{\mathrm{exc}}$ | $\mathcal{R}_{95}(0.5)$ | Commit |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| *Original drainage-only (and S0/S1d growth) scenarios:* | | | | | | | | |
| `S0_Null_Smooth_Indep` ($J=1$, scale 1) | $\gamma=0$, +growth | 1.105 | 1.218 | 1.139 | 1.000\* | 1.22\* | 1.360 | $-0.057$ |
| `S0b_Null_Nitze2020_Rate` ($J=1$, scale 10) | $\gamma=0$ | 0.437 | 1.556 | 1.556 | 1.397 | 1.11 | 1.621 | 0.226 |
| `S1a_0C_Cliff_J10_Chen_TK` (scale 1) | $\gamma=0$ | 0.653 | 1.298 | 1.298 | 1.196 | 1.09 | 1.394 | 0.300 |
| `S1b_0C_Cliff_J10_Nitze_TK` (scale 10) | $\gamma=0$ | 0.141 | 1.477 | 1.477 | 2.022 | 0.73 | 1.534 | 0.106 |
| `S1c_0C_Cliff_J10_Nitze_All` (scale 10) | $\gamma=0$ | 0.239 | 1.445 | 1.445 | 1.723 | 0.84 | 1.503 | 0.182 |
| `S1d_0C_Cliff_J10_Nitze_Growth` (scale 10) | $\gamma=0$, +growth | 0.180 | 1.362 | 1.362 | 1.883 | 0.72 | 1.422 | 0.126 |
| `S2a_Cox_Shocks_K21_ChenMatched` | $\gamma=0$ | 0.659 | 1.315 | 1.315 | 1.192 | 1.10 | 1.467 | 0.312 |
| `S2b_Cox_Shocks_K21_Nitze_AR05` | $\gamma=0$ | 0.144 | 1.484 | 1.484 | 2.010 | 0.74 | 1.662 | 0.116 |
| `S2c_Cox_Strong_K4_CV1_AR05` | $\gamma=0$ | 0.145 | 1.473 | 1.473 | 2.006 | 0.73 | 1.836 | 0.117 |
| `S3_Cascade_R0_07_Calibrated` (`cap=0.05`) | $\gamma=0$ | 0.051 | 1.754 | 1.754 | 2.615 | 0.67 | 1.955 | 0.049 |
| `S3_Cascade_R0_07_Cap100` (`cap=1.00`) | $\gamma=0$ | 0.051 | 1.764 | 1.764 | 2.624 | 0.67 | 2.008 | 0.048 |
| `S3b_Cascade_Rising_R0_0_to_085` (`cap=0.05`) | $\gamma=0$ | 0.003 | 1.680 | 1.680 | 4.089 | 0.41 | 1.830 | 0.003 |
| `S3b_Cascade_Rising_Cap100` (`cap=1.00`) | $\gamma=0$ | 0.003 | 1.676 | 1.676 | 4.148 | 0.40 | 1.947 | 0.003 |
| `S4_Hyp_NarrowMAAT_015x_Cliff` | $\gamma=0$ | 0.159 | 1.662 | 1.662 | 1.955 | 0.85 | 1.716 | 0.125 |
| `S4b_Hyp_SlowWarm_Narrow_J50` | $\gamma=0$ | 0.035 | 2.000 | 2.000 | 2.843 | 0.70 | 2.051 | 0.017 |
| `S4c_Hyp_SingleBand_m6_sd05` ($-6\pm 0.5\,^\circ\mathrm{C}$) | $\gamma=0$ | 0.017 | 2.772 | 2.772 | 3.241 | 0.86 | 2.839 | 0.017 |
| *New lake-formation, combined growth+formation, and hazard-scale scenarios:* | | | | | | | | |
| `S1a_Form1_Const` (scale 1) | $\gamma=1.0$ const | 0.715 | 1.466 | 1.466 | 1.152 | 1.27 | 1.578 | 0.277 |
| `S1a_Growth_Form1_Const` (scale 1, double-counted gain) | $\gamma=1.0$ const, +growth | 0.872 | 2.700 | 2.064 | 1.061 | 2.54 | 2.964 | 0.262 |
| `S1b_Form05_Const` (scale 10) | $\gamma=0.5$ const | 0.234 | 1.289 | 1.289 | 1.734 | 0.74 | 1.375 | 0.111 |
| `S1b_Form1_Const` (scale 10) | $\gamma=1.0$ const | 0.329 | 1.407 | 1.407 | 1.547 | 0.91 | 1.513 | 0.118 |
| `S1b_Form1_PFOnly` (scale 10) | $\gamma=1.0$ pf-only | 0.261 | 1.413 | 1.413 | 1.673 | 0.84 | 1.480 | 0.129 |
| `S1d_Growth_Form1_Const` (scale 10, all 3 processes) | $\gamma=1.0$ const, +growth | 0.385 | 1.710 | 1.710 | 1.463 | 1.17 | 1.818 | 0.129 |
| `S1d_Growth_Form1_PFOnly` (scale 10, all 3 processes) | $\gamma=1.0$ pf-only, +growth | 0.316 | 1.676 | 1.676 | 1.568 | 1.07 | 1.773 | 0.143 |
| `S2b_Cox_Form1_Growth` (shocks + all 3 processes) | $\gamma=1.0$ const, +growth | 0.401 | 1.705 | 1.705 | 1.441 | 1.18 | 2.068 | 0.162 |
| `S3_Cascade_Form1_Growth` (cascade + all 3) | $\gamma=1.0$ const, +growth | 0.092 | 1.576 | 1.576 | 2.271 | 0.69 | 1.849 | 0.058 |
| `S3b_RisingCasc_Form1_Growth` (`cap=0.05`, all 3) | $\gamma=1.0$ const, +growth | 0.028 | 2.226 | 2.225 | 2.958 | 0.75 | 2.524 | 0.001 |
| `S3b_RisingCasc_Form1_Cap100` (`cap=1.00`, +form) | $\gamma=1.0$ const | 0.028 | 2.560 | 2.557 | 2.966 | 0.86 | 2.878 | 0.001 |
| **`S4c_Form1_Const`** ($-6\pm 0.5\,^\circ\mathrm{C}$) | $\gamma=1.0$ const | 0.113 | **4.282** | 4.268 | 2.153 | 1.99 | **4.375** | 0.021 |
| **`S4c_Form1_PFOnly`** ($-6\pm 0.5\,^\circ\mathrm{C}$) | $\gamma=1.0$ pf-only | 0.024 | **4.287** | 4.276 | 3.065 | 1.40 | **4.370** | 0.024 |
| `S1b_HS30_NoForm` (scale 30, no formation) | $\gamma=0$ | 0.024 | 2.756 | 2.756 | 3.046 | 0.90 | 2.807 | 0.022 |
| `S1b_HS30_Form1_Const` (scale 30, bal. formation) | $\gamma=1.0$ const | 0.245 | 1.380 | 1.380 | 1.709 | 0.81 | 1.498 | 0.033 |

\*For `S0`, $A(4\,^\circ\mathrm{C}) > 1$ (net growth), so $\mathcal{R}_{\mathrm{depl}}$ defaults to $1.000$.

**Mean-field formation-rate sweep ($\gamma = f/\lambda_0 \in [0, 3.0]$):** The table below reports mean-field $\mathcal{R}(0.5\,^\circ\mathrm{C})$ (with $\mathcal{R}_{\mathrm{gross}}(0.5\,^\circ\mathrm{C})$ in parentheses whenever trajectories become non-monotonic, $A_{\max} > 1$):

| Model / Formation mode | $\gamma=0$ | $\gamma=0.25$ | $\gamma=0.5$ | $\gamma=1.0$ | $\gamma=1.5$ | $\gamma=2.0$ | $\gamma=3.0$ | Exact $\gamma$ for $\mathcal{R}=3$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `S1a` (Chen, const) | 1.313 | 1.348 | 1.388 | 1.480 | 1.595 (1.59) | 1.742 (1.70) | 2.208 (1.88) | $>3.0$ |
| `S1a` (Chen, pf-only) | 1.313 | 1.351 | 1.392 | 1.480 | 1.578 (1.58) | 1.688 (1.66) | 1.953 (1.80) | $>3.0$ |
| `S1b` (Nitze, const) | 1.489 | 1.393 | 1.297 | 1.413 | 1.860 (1.83) | 2.494 (2.11) | **4.994** (2.22) | **2.294** |
| `S1b` (Nitze, pf-only) | 1.489 | 1.386 | 1.287 | 1.413 | 1.793 (1.77) | 2.253 (2.03) | **3.524** (2.25) | **2.639** |
| `S1b` (Nitze, pf-ramp $1+0.5T$) | 1.489 | 1.382 | 1.296 | 2.023 | **3.131** (2.99) | **4.980** (3.07) | **19.92** (2.36) | $\approx 1.45$ |
| `S1d` (Nitze+growth, const) | 1.378 | 1.279 | 1.284 | 1.709 | 2.324 (2.14) | **3.256** (2.39) | **7.977** (2.15) | **1.885** |
| `S1d` (Nitze+growth, pf-only) | 1.378 | 1.274 | 1.290 | 1.680 | 2.171 (2.06) | 2.788 (2.30) | **4.655** (2.39) | **2.147** |
| `S4c` ($-6\pm 0.5\,^\circ\mathrm{C}$, const) | 2.784 | **3.134** | **3.503** | **4.305** | **5.200** (3.83) | **6.204** (3.51) | **8.633** (3.12) | **0.156** |
| `S4c` ($-6\pm 0.5\,^\circ\mathrm{C}$, pf-only) | 2.784 | **3.161** | **3.539** | **4.305** | **5.077** (3.88) | **5.853** (3.61) | **7.423** (3.27) | **0.143** |

*Observed Nitze (2018) gross-gain calibration:* Setting formation directly equal to $0.5\times, 1.0\times, 2.0\times$ Nitze (2018) Table 1 observed `g_ann` gives $\mathcal{R} = 1.40, 1.30, 1.75$ (`const`) and $1.38, 1.26, 1.78$ (`pf_only`) at Nitze's drainage scale `10`, because observed `g_ann` is smaller than $\bar\lambda_0 = 4.51\times 10^{-3}\,\mathrm{yr}^{-1}$. At Chen's lower drainage scale `1` ($\bar\lambda_0 = 4.51\times 10^{-4}\,\mathrm{yr}^{-1}$), $1.0\times$ Nitze `g_ann` exceeds initial drainage by $\sim 3.8\times$, causing early net growth ($A_{\max} = 1.064$) followed by drainage back to $A(4) = 1.008$ (`const`, $\mathcal{R} = 33.63$ purely from near-zero net denominator; $\mathcal{R}_{\mathrm{gross}} = 2.27$) or $A(4) = 0.901$ (`pf_only`, $\mathcal{R} = 4.56$; $\mathcal{R}_{\mathrm{gross}} = 2.39$). Thus, **excess formation pushes $\mathcal{R}(0.5)$ above 3 in multi-region runs through temporal growth-then-drainage sign cancellation rather than an abrupt single-window drop** (unless formation itself ramps steeply with warming and switches off abruptly at $0\,^\circ\mathrm{C}$), whereas in the single-band `S4c` model even modest formation ($\gamma \ge 0.16$) genuinely steepens the cliff drop ($\mathcal{R}_{\mathrm{gross}} = 4.31$ at $\gamma = 1$).

*Warming-pathway and window-width checks with formation:* Across SSP1-2.6 ($\dot T = 0.01\,^\circ\mathrm{C}\,\mathrm{yr}^{-1}$), SSP2-4.5 ($0.02$), and SSP5-8.5 ($0.04$), `S1b` shifts from $2.155 \to 1.489 \to 1.247$ without formation ($\gamma=0$), whereas balanced formation ($\gamma=1$) holds `S1b` nearly invariant at $1.387, 1.413, 1.421$ (and across Arctic amplification $\alpha = 2, 3, 4$: $1.328, 1.413, 1.412$ vs $1.578, 1.489, 1.531$ at $\gamma=0$). Across window widths $w \in \{0.25, 0.50, 1.00\}\,^\circ\mathrm{C}$, mean-field ratios remain tightly grouped: `S1b` ($\gamma=0$: $1.515, 1.489, 1.441$; $\gamma=1$: $1.427, 1.413, 1.372$) and `S1d` ($\gamma=0$: $1.397, 1.378, 1.314$; $\gamma=1$: $1.722, 1.709, 1.647$).

*Independent spatial process-model cross-check (24-cell Reinken 2026 Variant 2 TLM with 1-ha pond formation, GBM growth, circle merging/fission, and $0\,^\circ\mathrm{C}$ cliff):* To verify that explicit lake-size evolution, 1-ha pond initiation ($\lambda_f$), and circle merging do not alter our conclusions, we ran 24 spatial cells ($20\times 20\,\mathrm{km}$, 128 initial lakes, $f_w(0)=0.16$, 10 ensemble realizations, $0\to +4\,^\circ\mathrm{C}$ at $0.02\,^\circ\mathrm{C}\,\mathrm{yr}^{-1}, \alpha=3$) sampling either the stratified pan-Arctic thermokarst MAAT mixture ($-7.26 \pm 4.14\,^\circ\mathrm{C}$) or a single $\pm 0.5\,^\circ\mathrm{C}$ band:

| Spatial Reinken TLM case (24 cells, $J=10.9$ at $0\,^\circ\mathrm{C}$) | $A_{\max}$ | $A(4\,^\circ\mathrm{C})$ | $\mathcal{R}_{\mathrm{mean}}(0.5)$ | $\mathcal{R}_{\mathrm{gross}}(0.5)$ | $\mathcal{R}_{95}(0.5)$ | Formed / cell | Drained / cell |
|---|---:|---:|---:|---:|---:|---:|---:|
| Pan-Arctic, Nitze-like rate ($\mu=0.004, \lambda_f=0$) | 1.00 | 0.126 | **1.403** | 1.399 | 2.077 | 0.0 | 80.9 |
| Pan-Arctic, Nitze-like rate ($\mu=0.004, \lambda_f=10^{-9}\,\mathrm{m}^{-2}\mathrm{yr}^{-1}$) | 1.00 | 0.234 | **1.596** | 1.596 | 2.078 | 71.7 | 111.6 |
| Pan-Arctic, Nitze-like rate ($\mu=0.004, \lambda_f=5\times 10^{-9}$) | 1.00 | 0.591 | 2.608 | 2.496 | 4.112 | 343.1 | 192.4 |
| Pan-Arctic, Reinken Table 3 ($\mu=0.0132, \lambda_f=0$) | 3.55 | 0.384 | **21.455** | 2.316 | 41.126 | 0.0 | 16.4 |
| Pan-Arctic, Reinken Table 3 ($\mu=0.0132, \lambda_f=10^{-9}$) | 3.76 | 0.839 | **66.068** | 1.882 | 404.791 | 50.7 | 20.3 |
| Single band $-6\pm 0.5\,^\circ\mathrm{C}$ ($\mu=0.004, \lambda_f=0$) | 1.02 | 0.004 | **5.212** | **5.003** | 5.842 | 0.0 | 84.4 |
| Single band $-3\pm 0.5\,^\circ\mathrm{C}$ ($\mu=0.004, \lambda_f=0$) | 1.02 | 0.002 | **5.025** | **4.864** | 5.488 | 0.0 | 88.4 |

This independent spatial TLM reproduces every qualitative finding of the stratified ensemble: broad pan-Arctic thermal spread with Reinken Table 2 pond formation ($\lambda_f = 10^{-9}\,\mathrm{m}^{-2}\,\mathrm{yr}^{-1}$) and moderate growth keeps $\mathcal{R}_{\mathrm{mean}} = 1.60$ ($\mathcal{R}_{95} = 2.08$); pan-Arctic extrapolation of Reinken Table 3's rapid expansion ($\mu = 1.32\%\,\mathrm{yr}^{-1}$) produces a boom-and-bust curve ($A_{\max} = 3.55\text{--}3.76$) whose net ratio jumps to $21.5\text{--}66.1$ solely from temporal sign cancellation ($\mathcal{R}_{\mathrm{gross}} = 1.88\text{--}2.32 < 3$); and collapsing all cells into a single $\pm 0.5\,^\circ\mathrm{C}$ band drives genuine coarsening-accelerated collapse ($\mathcal{R}_{\mathrm{mean}} = 5.03\text{--}5.21, \mathcal{R}_{\mathrm{gross}} = 4.86\text{--}5.00$).

**Ensemble convergence** (on `S2b` with $\phi=0$, both drainage-only $\gamma = 0$ and new Poisson-Binomial formation $\gamma = 1$, including +1 refinement to $N = 24{,}000, M = 320, \Delta t = 0.5$ and real Chen 2023 count $N = 5.83\times 10^6$; relied-on setting bold):

| Mode | $N_{\mathrm{lakes}}$ | $M_{\mathrm{ens}}$ | $\Delta t$ (yr) | $n_\theta$ | $A(4\,^\circ\mathrm{C})$ | $\mathcal{R}_{\mathrm{mf}}$ | $\mathcal{R}_{\mathrm{mean}}(0.5)$ | $\mathcal{R}_{95}(0.5)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $\gamma=0$ | 2,000 | 40 | 2.0 | 6 | 0.1479 | 1.5173 | 1.5400 | 1.7743 |
| $\gamma=0$ | 6,000 | 80 | 1.0 | 8 | 0.1385 | 1.4919 | 1.4933 | 1.6109 |
| **$\gamma=0$** | **12,000** | **160** | **1.0** | **12** | **0.1417** | **1.5011** | **1.4803** | **1.5912** |
| $\gamma=0$ | 24,000 (ref. +1) | 320 | 0.5 | 16 | 0.1408 | 1.4993 | 1.4876 | 1.6002 |
| $\gamma=0$ | 5,830,000 (real $N$) | 160 | 1.0 | 12 | 0.1436 | 1.5011 | 1.4984 | 1.5913 |
| **$\gamma=1$ const** | **12,000** | **160** | **1.0** | **12** | **0.3355** | **1.4251** | **1.4154** | **1.6862** |
| $\gamma=1$ const | 24,000 (ref. +1) | 320 | 0.5 | 16 | 0.3331 | 1.4134 | 1.4189 | 1.6420 |
| $\gamma=1$ const | 5,830,000 (real $N$) | 160 | 1.0 | 12 | 0.3344 | 1.4251 | 1.4254 | 1.6210 |

### 6.4 Single-Band `S4c` Center Sweep and $\mu_{\mathrm{MAAT}}$-Dependent $\mathcal{R}=3$ Phase Boundaries
Placing 100% of lake area in a single $-6 \pm 0.5\,^\circ\mathrm{C}$ band (`S4c`) is **not** a limiting case. Varying only the band centre $\mu_{\mathrm{MAAT}}$ in the same simulator (`hazard_scale=10`, $J=10.9$, $\sigma=0.5\,^\circ\mathrm{C}$, no shocks) shows that kinetic drainage lag does *not* keep $\mathcal{R}(0.5\,^\circ\mathrm{C})$ below $3$ once the band lies warmer than $\mu_{\mathrm{crit}} = -4.82\,^\circ\mathrm{C}$ (without formation) or at any centre $\mu \in [-10, -1]\,^\circ\mathrm{C}$ once initial formation balances pre-cliff decay ($\gamma = 1$):

| Band centre $\mu_{\mathrm{MAAT}}$ | $\gamma=0$: $A(4)$ | $\mathcal{R}_{\mathrm{mf}}$ | $\mathcal{R}_{\mathrm{mean}}$ | $\mathcal{R}_{95}$ | $\mathcal{R}_{\mathrm{depl}}$ | $\mathcal{R}_{\mathrm{exc}}$ | $T^*$ ($^\circ\mathrm{C}$) | $\gamma=1$: $A(4)$ | $\mathcal{R}_{\mathrm{mf}}$ | $\mathcal{R}_{\mathrm{mean}}$ | $\mathcal{R}_{95}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $-10.0\,^\circ\mathrm{C}$ | 0.1414 | 2.392 | 2.382 | 2.447 | 2.021 | 1.18 | 3.53 | 0.3219 | 5.618 | 5.582 | 5.706 |
| $-8.0\,^\circ\mathrm{C}$ | 0.0479 | 2.478 | 2.472 | 2.536 | 2.656 | 0.93 | 2.87 | 0.1586 | 4.516 | 4.482 | 4.597 |
| $-6.0\,^\circ\mathrm{C}$ (orig. `S4c`) | 0.0172 | 2.784 | 2.767 | 2.828 | 3.241 | 0.85 | 2.21 | 0.1125 | 4.305 | 4.289 | 4.410 |
| $-5.0\,^\circ\mathrm{C}$ | 0.0105 | 2.967 | 2.955 | 3.027 | 3.509 | 0.84 | 1.87 | 0.1035 | 4.239 | 4.220 | 4.308 |
| **$-4.0\,^\circ\mathrm{C}$** | 0.0064 | **3.195** | **3.180** | 3.247 | 3.769 | 0.84 | 1.53 | 0.0983 | 4.221 | 4.194 | 4.284 |
| **$-3.0\,^\circ\mathrm{C}$** | 0.0040 | **3.442** | **3.425** | 3.487 | 4.002 | 0.86 | 1.19 | 0.0959 | 4.223 | 4.208 | 4.308 |
| **$-2.0\,^\circ\mathrm{C}$** | 0.0025 | **3.705** | **3.687** | 3.741 | 4.233 | 0.87 | 0.85 | 0.0939 | 4.192 | 4.176 | 4.262 |
| **$-1.0\,^\circ\mathrm{C}$** | 0.0016 | **4.019** | **3.999** | 4.060 | 4.439 | 0.90 | 0.53 | 0.0929 | 4.194 | 4.171 | 4.267 |

Without formation, warming $\mu_{\mathrm{MAAT}}$ raises $\mathcal{R}$ monotonically because pre-cliff exposure time $T_\times/\dot T$ shrinks (leaving $74\text{--}93\%$ of lake area intact when hitting the cliff at $-4$ to $-1\,^\circ\mathrm{C}$, vs $64\%$ at $-6\,^\circ\mathrm{C}$), while $\mathcal{R}_{\mathrm{depl}}$ rises in tandem ($\mathcal{R}_{\mathrm{exc}} \in [0.84, 0.90]$). With balanced formation ($\gamma=1$), pre-cliff loss vanishes at all $\mu$, yielding $\mathcal{R} \approx 4.2\text{--}4.3$ for $\mu \in [-6, -1]\,^\circ\mathrm{C}$ and rising to $5.58$ at $-10\,^\circ\mathrm{C}$ as the cliff compresses into the final $0.67\,^\circ\mathrm{C}$.

**How the $\mathcal{R}(0.5\,^\circ\mathrm{C}) = 3$ phase-diagram boundary changes with $\mu_{\mathrm{MAAT}}$:** The original Fig. 3(a,b) $\mathcal{R} = 3$ corner was computed for $\mu_{\mathrm{MAAT}} = -6\,^\circ\mathrm{C}$ ($\gamma=0$) only. Exact `brentq` intercepts across $\mu_{\mathrm{MAAT}} \in [-10, -1]\,^\circ\mathrm{C}$ (permafrost-conditioned $\mathcal{N}(\mu,\sigma^2)\mid\theta \le 0\,^\circ\mathrm{C}$, $\alpha = 3$, $\dot T = 0.02\,^\circ\mathrm{C}\,\mathrm{yr}^{-1}$, $n_\theta = 1600, \Delta T = 0.01\,^\circ\mathrm{C}$) reveal opposite mean-dependence in the fast-depletion (Nitze 2020) and slow-depletion (Chen 2023) regimes:

| Rate & $\mu_{\mathrm{MAAT}}$ | $\gamma=0$: max $\sigma/\alpha$ ($J=100$) [post-trunc] | $\gamma=0$: max $\sigma/\alpha$ ($J=10.9$) | $\gamma=0$: min $J$ ($\sigma/\alpha=0.15$) | $\gamma=0$: $\mathcal{R}(1.33, 10.9)$ | $\gamma=1$: max $\sigma/\alpha$ ($J=100$) [post-trunc] | $\gamma=1$: max $\sigma/\alpha$ ($J=10.9$) | $\gamma=1$: min $J$ ($\sigma/\alpha=0.15$) | $\gamma=1$: $\mathcal{R}(1.33, 10.9)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Nitze 2020** ($3.82\times 10^{-3}\,\mathrm{yr}^{-1}$) | | | | | | | | |
| $\mu = -10\,^\circ\mathrm{C}$ | 0.257 [0.257] | 0.048 | 16.93 | 1.089 | 0.613 [0.613] | 0.771 | $>1^\dagger$ | 2.048 |
| $\mu = -8\,^\circ\mathrm{C}$ | 0.307 [0.307] | 0.068 | 14.20 | 1.141 | 0.512 [0.512] | 0.426 | $>1^\dagger$ | 1.595 |
| $\mu = -6\,^\circ\mathrm{C}$ (orig.) | 0.366 [0.366] | 0.145 | 11.06 | 1.259 | 0.509 [0.509] | 0.374 | 4.69 | 1.422 |
| $\mu = -4\,^\circ\mathrm{C}$ | 0.434 [0.431] | 0.227 | 8.78 | 1.453 | 0.511 [0.502] | 0.364 | 5.60 | 1.433 |
| $\mu = -3\,^\circ\mathrm{C}$ | 0.482 [0.457] | 0.269 | 7.88 | 1.574 | 0.525 [0.489] | 0.364 | 5.80 | 1.495 |
| $\mu = -2\,^\circ\mathrm{C}$ | 0.624 [0.503] | 0.322 | 7.10 | 1.705 | 0.591 [0.483] | 0.381 | 5.91 | 1.588 |
| $\mu = -1\,^\circ\mathrm{C}$ | 0.937 [0.627] | 0.451 | 6.38 | 1.843 | 0.781 [0.533] | 0.464 | 5.95 | 1.703 |
| **Chen 2023** ($2.44\times 10^{-4}\,\mathrm{yr}^{-1}$) | | | | | | | | |
| $\mu = -10\,^\circ\mathrm{C}$ | 0.767 [0.767] | 0.565 | 5.46 | 2.064 | 0.863 [0.863] | 1.085 | $>1^\dagger$ | 2.642 |
| $\mu = -8\,^\circ\mathrm{C}$ | 0.336 [0.336] | none | 34.15 | 1.851 | 0.373 [0.373] | 0.216 | $>1^\dagger$ | 2.175 |
| $\mu = -6\,^\circ\mathrm{C}$ (orig.) | 0.228 [0.228] | none | 79.10 | 1.606 | 0.249 [0.249] | none | 73.35 | 1.794 |
| $\mu = -4\,^\circ\mathrm{C}$ | 0.192 [0.192] | none | 90.53 | 1.405 | 0.205 [0.205] | none | 87.69 | 1.513 |
| $\mu = -3\,^\circ\mathrm{C}$ | 0.185 [0.185] | none | 92.63 | 1.339 | 0.194 [0.194] | none | 90.73 | 1.422 |
| $\mu = -2\,^\circ\mathrm{C}$ | 0.181 [0.181] | none | 93.74 | 1.291 | 0.186 [0.186] | none | 92.58 | 1.356 |
| $\mu = -1\,^\circ\mathrm{C}$ | 0.189 [0.173] | none | 93.62 | 1.256 | 0.192 [0.175] | none | 93.17 | 1.308 |

$^\dagger$At $\gamma = 1$ and $\mu \le -8\,^\circ\mathrm{C}$, zero pre-cliff slope forces $\mathcal{R}(0.5) \ge 3$ already at $J = 1.01$ ($\mathcal{R} = 3.00\text{--}5.87$) even when total area loss is tiny (Theorem 2); near the right boundary ($\mu = -10\,^\circ\mathrm{C}, \gamma=1$), slower post-cliff decay at $J = 10.9$ also shifts warm-tail losses into $[3.5, 4.0]\,^\circ\mathrm{C}$ with smaller cumulative depletion, giving a wider $\mathcal{R}=3$ spread ceiling at $J = 10.9$ (`0.771` Nitze, `1.085` Chen) than at $J = 100$ (`0.613`, `0.863`). Note also at warm $\mu \ge -2\,^\circ\mathrm{C}$, conditioning on $\theta \le 0\,^\circ\mathrm{C}$ truncates the right tail so post-truncation $\mathrm{SD}/\alpha$ grows more modestly ($0.50\text{--}0.63\,^\circ\mathrm{C}$) than pre-truncation $\sigma/\alpha$ ($0.62\text{--}0.94\,^\circ\mathrm{C}$).

![2D Phase Diagrams for mean-curve R with mu_MAAT overlays and shock-driven R_95](file://fig3_panarctic_phase_diagram.png)

*Figure 3 note:* Background shading and `R=2` contour show $\mu_{\mathrm{MAAT}} = -6\,^\circ\mathrm{C}$ ($\gamma=0$, conditioned on $\theta \le 0\,^\circ\mathrm{C}$); colored $\mathcal{R}=3$ contours overlay $\mu_{\mathrm{MAAT}} = -10, -6, -4, -2\,^\circ\mathrm{C}$, illustrating the opposite mean-shifts for Chen (2023) vs. Nitze (2020) rates. Stars mark the estimated pan-Arctic spread ($\sigma_{\mathrm{MAAT}}/\alpha = 1.33\,^\circ\mathrm{C}, J = 10.9$). Panel (c) shows $\mathcal{R}_{95}(0.5\,^\circ\mathrm{C})$ reaches $\ge 3$ only at $(K_{\mathrm{eff}} = 1, \phi = 0.85)$.

### 6.5 Sensitivity to Assumed Thermal, Zone, Thermokarst, and Hazard-Scale Parameters
To quantify how strongly the code-set assumptions in Sec. 6.2 shape pan-Arctic ratios, we sweep `hazard_scale`, `tk_mult`, `zone_mult`, `maat_shift`, `maat_scale`, truncation at $\theta \le 0\,^\circ\mathrm{C}$, transect equalization, and compound perturbations on `S1b` (both without formation $\gamma=0$ and with balanced initial formation $\gamma=1$):

**1. Response to `hazard_scale` (on `S1b`, $J=10.9$ vs no-cliff $J=1$):**

| `hazard_scale` | $\bar\lambda_0$ ($\mathrm{yr}^{-1}$) | $\gamma=0$: $A(4)$ | $\gamma=0$: $\mathcal{R}_{\mathrm{mf}}$ | $\gamma=0$: $\mathcal{R}_{\mathrm{exc}}$ | $\gamma=0$: $T^*$ | No cliff ($J=1, \gamma=0$): $\mathcal{R}$ | $\gamma=1$ const/pf: $\mathcal{R}_{\mathrm{mf}}$ | $\gamma=1$ init-bal: $\mathcal{R}_{\mathrm{mf}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.5 | $2.26\times 10^{-4}$ | 0.7894 | 1.423 | 1.29 | 3.75 | 1.025 | 1.565 | 1.614 |
| 1.0 (`S1a`) | $4.51\times 10^{-4}$ | 0.6557 | 1.313 | 1.10 | 3.75 | 1.049 | 1.480 | 1.532 |
| 3.0 | $1.35\times 10^{-3}$ | 0.3965 | 1.133 | 0.78 | 1.01 | 1.149 | 1.408 | 1.463 |
| 5.0 | $2.26\times 10^{-3}$ | 0.2776 | 1.249 | 0.76 | 0.81 | 1.249 | 1.417 | 1.468 |
| **10.0 (`S1b`)** | **$4.51\times 10^{-3}$** | **0.1413** | **1.489** | **0.74** | **0.51** | **1.501** | **1.413** | **1.457** |
| 20.0 | $9.02\times 10^{-3}$ | 0.0534 | 2.156 | 0.83 | 0.25 | 2.002 | 1.388 | 1.428 |
| **30.0** | $1.35\times 10^{-2}$ | 0.0245 | **2.737** | 0.90 | 0.25 | 2.490 | **1.379** | 1.417 |
| **40.0** | $1.80\times 10^{-2}$ | 0.0121 | **3.238** | 0.94 | 0.25 | 2.956 | **1.374** | 1.411 |
| **50.0** | $2.26\times 10^{-2}$ | 0.0062 | **3.680** | 0.97 | 0.25 | **3.394** | **1.370** | 1.408 |

Without formation, `S1b` mean-field $\mathcal{R}(0.5\,^\circ\mathrm{C})$ rises from $1.49$ at scale $10$ to $2.74$ at scale $30$ (MC $2.76$) and crosses $3$ at `hazard_scale = 35.08` ($\bar\lambda_0 = 1.58\times 10^{-2}\,\mathrm{yr}^{-1}$, $4.1\times$ Nitze 2020's NW Alaska baseline and $65\times$ Chen 2023's pan-Arctic rate). Crucially, for all scales $\ge 15$, peak slope occurs in the very first window $T^* = 0.25\,^\circ\mathrm{C}$ ($[0, 0.5]\,^\circ\mathrm{C}$), $\mathcal{R}_{\mathrm{exc}} \le 0.97$, and the no-cliff $J=1$ exponential curve tracks closely ($2.49\text{--}3.39$): the rise is **artificial $T=0$ exponential depletion** from starting far out of equilibrium without lake formation. Once balanced initial formation ($\gamma=1$) is included, $\mathcal{R}(0.5\,^\circ\mathrm{C})$ becomes virtually insensitive to `hazard_scale` ($1.37\text{--}1.56$ across scales $0.5\text{--}50$, converging to the exact Theorem 2 hazard-independent adiabatic MAAT-mixture ceiling $1.324$ untruncated / $1.359$ permafrost-conditioned as $\lambda_0 \to \infty$; verified in `verify_analytical.py`).

**2. Response to `tk_mult`, `zone_mult`, `maat_specs`, and structural/compound perturbations (on `S1b`, `hazard_scale=10`):**

| Perturbation group | Variants tested | $\gamma=0$: $\mathcal{R}_{\mathrm{mf}}(0.5)$ range (details) | $\gamma=1$: $\mathcal{R}_{\mathrm{mf}}(0.5)$ range (details) |
|---|---|---|---|
| `tk_mult` (equivalent to scaling `hazard_scale`) | `1.0, 1.5, 2.5 (base), 4.0, 5.0` | **1.194 – 2.156** (`1.19, 1.30, 1.49, 1.89, 2.16`; $\mathcal{R}_{\mathrm{exc}} \le 0.83$) | **1.388 – 1.418** (`1.41, 1.42, 1.41, 1.39, 1.39`) |
| `zone_mult` `{C, D, S, I}` | `base {0.7,2,1.3,1}`, `unif {1,1,1,1}`, `steep {0.5,3,1.5,1}`, `extD {0.3,4,2,1}`, `Cheavy {1.5,1,1,1}` | **1.483 – 1.756** (`1.49, 1.48, 1.54, 1.76, 1.68`) | **1.396 – 1.413** (`1.41, 1.41, 1.41, 1.40, 1.40`) |
| Global `maat_shift` | `-3, -2, -1, 0, +1, +2, +3 °C` | **1.293 – 2.339** (`1.29, 1.35, 1.41, 1.49, 1.81, 2.13, 2.34`; $\mathcal{R}_{\mathrm{exc}} \le 0.88$) | **1.286 – 1.870** (`1.68, 1.68, 1.58, 1.41, 1.29, 1.61, 1.87`) |
| Intra-zone `maat_scale` | `0.25×, 0.5×, 1.0×, 1.5×, 2.0×` | **1.489 – 1.888** (`1.59, 1.56, 1.49, 1.64, 1.89`; truncated $\theta\le 0$: `1.59–1.56`) | **1.124 – 2.486** (`2.49, 1.93, 1.41, 1.12, 1.31`) |
| Continuous-only warming (shrinking inter-zone gap) | Shift zone `C` only by `+0, +2, +3, +4, +5 °C` (eff. MAAT `-7.27±4.18` to `-3.60±2.88 °C`) | **1.470 – 1.775** (`1.49, 1.47, 1.53, 1.62, 1.78`) | **1.182 – 1.528** (`1.41, 1.20, 1.18, 1.35, 1.53`) |
| Structural checks | Truncate $\theta \le 0$; equalize transects; smooth logistic cliff ($\Delta_m = 0.25\text{--}1.0\,^\circ\mathrm{C}$); non-Gaussian MAAT (Uniform/Laplace/$t_4$, matched $\mu,\sigma$); nonlinear warming $T(t)=4(t/200)^p$ ($p=0.5\text{--}2.0$); poleward/reverse zone $\alpha$ (up to `4.5/2.0/1.8/1.5`, $\mathrm{SD}(T_\times)=0.83\,^\circ\mathrm{C}$) | Truncate: **1.519**; equalized: **1.465** (trunc **1.494**); smooth cliff: **1.506–1.729**; non-Gaussian: **1.501–1.534**; nonlinear $p=0.5\text{--}2.0$: **1.277–3.100** ($T^*=0.25$ at $p=2$); zone $\alpha$: **1.207–1.927** | Smooth cliff: **1.387–1.217**; non-Gaussian: **1.245–1.607**; nonlinear $p=0.5\text{--}2.0$: **1.507–1.301**; zone $\alpha$: **1.382–1.983** |
| Compound perturbations | `+2 °C` + `hs=20`; `+2 °C` + `0.5×` spread + `steep` zone | `+2 °C, hs=20`: **2.839** ($\mathcal{R}_{\mathrm{exc}}=0.91, T^*=0.25$); warm+narrow+steep: **2.138** | `+2 °C, hs=20`: **1.852**; warm+narrow+steep: **1.687** |

Note that on single-band `S4c` ($\mu \in [-6,-2]\,^\circ\mathrm{C}$), softening the $0\,^\circ\mathrm{C}$ cliff into a logistic transition ($\Delta_m = 0.25\text{--}1.0\,^\circ\mathrm{C}$) lowers $\mathcal{R}$ strictly monotonically (e.g., $\mu=-3\,^\circ\mathrm{C}, \gamma=0$: $3.442 \to 3.180 \to 2.792 \to 2.314$; $\mu=-6\,^\circ\mathrm{C}, \gamma=1$: $4.305 \to 3.907 \to 3.313 \to 2.425$; verified in `verify_analytical.py`), confirming that the sharp step assumption is a conservative upper bound for single-band abruptness. Note also that at $\gamma = 1$, shrinking intra-zone spreads to $0.25\times$ (`maat_scale=0.25`) raises $\mathcal{R}$ more strongly ($2.49$, vs $1.59$ at $\gamma=0$) because without pre-cliff decay, individual permafrost zones cross $0\,^\circ\mathrm{C}$ in sharper pulses — while still staying below $3$ due to between-zone thermal separation (continuous $-11.5$ to $-7.5\,^\circ\mathrm{C}$ vs discontinuous $-4.0$ to $-2.5\,^\circ\mathrm{C}$).

**3. Joint 400-sample Latin-Hypercube global sensitivity & Spearman PRCC audit:** To move beyond one-at-a-time sweeps and rank which assumed parameters actually drive $\mathcal{R}(0.5\,^\circ\mathrm{C})$ when perturbed *simultaneously*, we draw 400 Latin-Hypercube samples across `maat_shift` $\in [-2.5, +2.5]\,^\circ\mathrm{C}$, independent per-(transect, zone) MAAT jitter $\in [-1.5, +1.5]\,^\circ\mathrm{C}$, `maat_scale` $\in [0.4, 1.6]$, independent `zone_mult` (`C` $\in [0.4, 1.5]$, `D` $\in [1.0, 3.5]$, `S` $\in [0.8, 2.0]$, `I` $\in [0.5, 1.5]$), and log-uniform effective hazard scale `tk_mult * hazard_scale` $\in [2.5, 75]$ (spanning `hazard_scale` $= 1\text{--}30$ at baseline `tk_mult = 2.5`):

| Joint LHS ensemble ($n = 400$) | $\mathcal{R}(0.5)$ [5th, med, 95th] | $P(\mathcal{R}\ge 3)$ | $\mathcal{R}_{\mathrm{gross}}$ [5th, med, 95th] | $P(\mathcal{R}_{\mathrm{gross}}\ge 3)$ | Dominant Spearman PRCC drivers |
|---|---:|---:|---:|---:|---|
| `LHS-A` ($\gamma = 0$, no formation) | [1.118, **1.459**, 3.078] | 6.2% | [1.118, 1.459, 3.078] | 6.2% | `eff_haz_scale` ($+0.784$), `maat_scale` ($-0.266$), `maat_shift` ($+0.204$) |
| `LHS-B` ($\gamma \in [0, 1]$, sub-bal.) | [1.141, **1.404**, 2.492] | **1.5%** | [1.141, 1.404, 2.492] | 1.5% | `eff_haz_scale` ($+0.585$), `maat_scale` ($-0.341$), `z_C` ($+0.100$) |
| `LHS-C` ($\gamma = 1$, balanced form.) | [1.138, **1.472**, 2.273] | **0.2%** | [1.138, 1.472, 2.273] | 0.2% | `maat_scale` ($-0.665$), `maat_shift` ($-0.406$), `eff_haz_scale` ($+0.286$) |
| `LHS-D` ($\gamma \in [0, 2.5]$, wide form.) | [1.185, **1.714**, 4.191] | 12.5% | [1.185, 1.616, 2.543] | 2.5% | `form_ratio` ($+0.619$), `eff_haz_scale` ($+0.509$), `maat_scale` ($-0.400$) |

The PRCC audit uncovers a sharp physical regime flip (Fig. 5e): without formation ($\gamma=0$), `eff_haz_scale` dominates ($\mathrm{PRCC}=+0.784$) via $T=0$ depletion, whereas under balanced formation ($\gamma=1$), `eff_haz_scale` drops to $+0.286$ and thermal spread `maat_scale` becomes the leading control ($-0.665$), while all four `zone_mult` multipliers remain minor ($|\mathrm{PRCC}| \le 0.22$). Across all 400 simultaneous multi-parameter draws spanning up to $30\times$ Chen's base rate, **98.5% ($\gamma \in [0, 1]$) to 99.8% ($\gamma = 1$)** remain below $\mathcal{R}(0.5\,^\circ\mathrm{C}) = 3$ (93.8% at $\gamma = 0$).

![Formation rate, S4c band-center, hazard-scale, one-at-a-time, and joint LHS PRCC sensitivities](file://fig5_formation_and_sensitivity.png)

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

**Exact scope:** This analysis applies to the aggregate fractional surface area of Arctic permafrost-region lakes ($>1\,\mathrm{ha}$) under monotonic warming ($0 \to +4\,^\circ\mathrm{C}$ at $\dot T \in [0.01,\,0.04]\,^\circ\mathrm{C}\,\mathrm{yr}^{-1}$, $\alpha \in [2.5,\,3.5]$), using hazard-cliff, Cox-process, branching-cascade, birth–death formation/growth, and Reinken-type stochastic models parameterized from published summary statistics plus explicit zone-level climate/hazard assumptions (Table in Sec. 6.2). It does *not* resolve sub-hectare ponds, floodplain dynamics (flagged separately by Brovkin et al. 2025), carbon/methane radiative feedbacks, or overshoot/cooling pathways.

**What remains open:** (i) Direct event-level calibration of both lake formation ($\lambda_f$) and drainage ($\lambda_d$) across all major circumpolar lake districts (raw Zenodo polygon inventories `7632013` and `15011122` were HTTP-403 gated); (ii) replacing assumed zone-level Gaussian MAAT bands and zone/thermokarst hazard multipliers with gridded lake-area-weighted climatology (e.g., HydroLAKES + Obu 2019 + ERA5) and harmonized drainage/formation event definitions; (iii) testing dynamic ice-wedge/talik thermal physics, warming-dependent lake formation trajectories, atmospheric blocking/persistence shifts ($\phi(T)$), and two-way hydrological–climate feedbacks inside a coupled ESM; (iv) extending satellite records past 30–50 yr with water-vs-inundated-vegetation discrimination.

**Weakest step:** The **joint reliance on assumed zone-level MAAT bands, assumed zone/thermokarst hazard multipliers and cross-study hazard scaling, uncalibrated pan-Arctic lake-formation rates, and inferred $K_{\mathrm{eff}}$** (from Chen 2023's 20-yr global SD mixing $\sim 50\%$ non-thermokarst lakes and $>50\%$ loss paired with Nitze 2020's $>25\%$ loss 2018 NW Alaska event). As shown in Sec. 6.3–6.5, our `< 3` multi-region finding depends on broad inter-zone thermal spread, formation not strongly exceeding initial drainage (avoiding net-canceling growth-then-drainage reversals or warming-ramped formation cutoffs), and hazard scaling not driven far into unreplenished $T=0$ depletion. If a gridded empirical audit finds most thermokarst lake area concentrated in a much narrower thermal band (whose critical width depends on the band's mean MAAT and formation balance, Sec. 6.4), or if warming triggers strong pre-threshold lake formation followed by synchronous drainage, or persistent circumpolar synoptic lockstep ($K_{\mathrm{eff}} \approx 1, \phi \gtrsim 0.8$), $\mathcal{R}(0.5\,^\circ\mathrm{C})$ can reach or exceed $3$.
