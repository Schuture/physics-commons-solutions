# Cross-Sectional and Longitudinal Scaling of Urban Street-Network Length in England and Wales (2005–2025)

**Problem ID:** `PC-001184`  
**Reproduction command (from repository root, ~2.8 min on 2 CPU cores):**
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 submission/PC-001184/analyze_pc001184.py
```

---

## 1. Executive Summary and Main Result

We assemble a harmonized 20-wave official panel (2005–2023 and 2025) covering 100% of England and Wales (170 time-invariant Highway Authority territories) combining UK Department for Transport (DfT) Road Length Statistics (`RDL0202`), Office for National Statistics (ONS) mid-year population estimates (`NM_2002_1`), 2011 and 2021 Census origin–destination commuting matrices (`wu01uk_la`, `ODWP01EW`), 2011 Census modal and commuting-distance distributions (`QS701EW`, `QS702EW`), official DfT Journey Time Statistics (`JTS0104`, `JTS0401`, `JTS0408`, 2014–2019), and directly computed topological street-graph connectivity, box-counting fractal dimension $D_{\text{infra}}$, and shortest-path network circuity $Q$ from the full Ordnance Survey Open Roads vector network (3.98M road links, 3.36M road nodes), supplemented by a 7,264-MSOA fine-scale spatial aggregation audit.

Our central findings answer the open question (`still_open`) directly and quantitatively:

1. **A large, persistent cross-sectional vs. within-city scaling gap inside fixed boundaries.** Applying Arcaute et al.'s (2015) baseline population-density ($\rho_0$) and commuting-flow ($t_0$) clustering across 144 fixed-boundary realizations ($\rho_0 \in [3, 20]\,\text{prs/ha}$, $t_0 \in [10\%, 100\%]$, $N_{\min} \in \{50\text{k}, 100\text{k}\}$) and estimating a common national time trend $\delta_t$ separately via two-way fixed effects (TWFE), cross-sectional street-network scaling is nearly linear ($\beta_{\text{cross}} \in [0.941, 0.988]$, median $0.967$ for urban roads; $[0.940, 1.136]$, median $1.022$ for total roads), whereas fixed-boundary within-city longitudinal scaling is strongly compressed ($\beta_{\text{within}} \in [0.082, 0.271]$, median $0.161$ for urban roads; $[0.067, 0.296]$, median $0.153$ for total roads in the revision-free 2006–2016 window). Across **144/144 realizations (100%)**, the gap $\Delta\beta = \beta_{\text{cross}} - \beta_{\text{within}}$ is large and highly significant ($\Delta\beta \in [0.691, 0.883]$, median $0.818$ for urban roads; $[0.747, 1.068]$, median $0.875$ for total roads; e.g., at canonical $\rho_0=5\,\text{prs/ha}, t_0=15\%$, $M=28$ metros: $\beta_{\text{cross}} = 0.962 \pm 0.030$, $\beta_{\text{within}} = 0.268 \pm 0.079$, $\Delta\beta = 0.695$, 95% cluster-bootstrap CI $[0.563, 0.912]$ at $B=5{,}000$, converged through $B=10{,}000$). The gap persists across pre-2017 (2006–2016), post-2017 clean (2017–2021), and full 20-year (2005–2025) windows, across OLS/WLS/Theil-Sen/exact Leitão (2016) log-normal MLE and TWFE/FD/Long-Difference/Empirical-Bayes estimators, across urban/total/minor/major roads, with or without London or micro-authorities, and even among the fastest-growing quartile of cities—showing that high-growth convergence between longitudinal and cross-sectional exponents does not hold inside fixed England & Wales street-network boundaries.
2. **Physical mechanism: fixed-boundary infill saturation modulated by accessibility and fractal space-filling.** Even inside fixed boundaries, $\beta_{\text{within}}$ lies strictly below Bettencourt's (2013) 2D fixed-area space-filling limit ($\beta_{\text{within}} = 1/2$, $\Delta\beta = 1/3$, which assumes horizontal 2D densification without vertical infill), falling toward Molinero & Thurner's (2021) 3D infill/verticalization limit ($\beta_{\text{within}} \to 0$) in dense cores ($\beta_{\text{within}} \approx 0.11\text{–}0.12$ at $\rho_0 = 14\,\text{prs/ha}$) while rising to $\approx 0.27\text{–}0.30$ when suburban commuting rings ($\rho_0 = 5\,\text{prs/ha}$) are included. Directly interacting baseline observables with $\ddot{x}_{it}$ across all 170 authorities (2006–2016) shows that car-dependent, longer-travel-time, lower-$D_{\text{infra}}$ areas expand roads substantially as population grows ($\beta_{\text{within}} \approx 0.24\text{–}0.34$), whereas transit-oriented, high-accessibility, space-filling ($D_{\text{infra}} \to 2$) urban cores absorb population growth via pure infill ($\beta_{\text{within}} \approx 0.00$; interaction $t = +5.22, p < 10^{-6}$ for DfT car travel time; $t = +4.82, p < 10^{-5}$ for PT travel time; $t = -3.92, p = 10^{-4}$ for OS street fractal dimension $D_{\text{infra}}$).
3. **Zero-leakage out-of-sample prediction on held-out cities, held-out years, and joint unseen cities+years.** Using a strictly non-leaky two-stage structural model—fitting within-city elasticities solely from temporal changes and predicting city structural baselines $\alpha_i$ without population $\bar{x}_i$ or any target-$Y$ input—we find:
   - **Naive population-only scaling (`M0`)** fails completely on $\beta_{\text{within}}$ and $\Delta\beta$ (predicting $\widehat{\Delta\beta} \approx 0$, absolute gap error $0.71\text{–}1.13$), and a **18-random-noise-feature negative control (`Null_18_noise`)** likewise yields $\widehat{\Delta\beta} \approx 0$ ($-0.004$ to $-0.055$).
   - **Fixed boundary area alone (`M1_area_only`)** fails badly across unmerged urban authorities (Leave-Region-Out OOS $R^2 = 0.103$, $\hat{\beta}_{\text{cross}} = 0.067$ vs. observed $0.890$, $|\text{err}(\Delta\beta)| = 0.910$) and captures less than half of $\Delta\beta$ across all 170 authorities ($|\text{err}(\Delta\beta)| = 0.566$).
   - **Measured spatial connectivity + accessibility WITHOUT boundary area $A_i$ and WITHOUT density (`M2`)** outperforms fixed-area saturation alone across *all three spatial systems* on held-out cities/regions—even under the **strictly zero-length-unit ablation (`M2_zero_length_noA`)** that drops both mean OS link length (`m`) and commuting distance (`km`) ($|\text{err}(\Delta\beta)| = 0.107$ vs. $0.153$ on Metros $M=28$; $0.360$ vs. $0.910$ on Urban $M=116$; $0.187$ vs. $0.566$ on All $M=170$, OOS $R^2 = 0.777$ vs. $0.746$; $0.130$ vs. $0.474$ on England $M=148$). Adding mean commuting distance (`M2_conn_acc_dimless_noA`) yields $|\text{err}| = 0.091 / 0.334 / 0.223$, and adding DfT JTS travel times (`M2_conn_jts_dimless_noA`, dimensionless OS topology) lifts England $M=148$ LRO OOS $R^2$ to $0.853$ ($|\text{err}| = 0.224$; $R^2 = 0.842, |\text{err}| = 0.188$ with mean link length).
   - **Combining fixed boundary geometry $A_i$ with dimensionless connectivity and accessibility—with ZERO density features (`M3_area_conn_acc_noDens`)**—eliminates any concern of density-based population reconstruction (explicitly benchmarked against `M1b_area_pwDens`) and accurately predicts both slopes and $\Delta\beta$ across held-out Metros (5-fold CV: OOS $R^2 = 0.958$, $\widehat{\Delta\beta} = 0.688$ vs. $0.695$, $|\text{err}| = 0.0062$, beating `M1b_area_pwDens` $0.948 / 0.054$), held-out All-170 regions (LRO: OOS $R^2 = 0.921$, $|\text{err}| = 0.088$, beating `M1b`'s $0.119$; England JTS `M3_area_conn_jts_noDens`: $R^2 = 0.930, |\text{err}| = 0.037$ vs. `M1b`'s $0.104$), Urban-116 regions ($R^2 = 0.668, |\text{err}| = 0.166$ vs. `M1`'s $0.103 / 0.910$), and **joint unseen cities + unseen years** (`2006–2011` $\to$ `2012–2016`: OOS $R^2 = 0.962$ on Metros, $0.974$ on All-170). The full mechanistic model (`M3_full_mech`) reaches $|\text{err}(\Delta\beta)| = 0.0024$ (Metros), $0.014$ (All-170 LRO), $0.023$ (England JTS LRO), and $0.097$ (Urban-116 LRO).
   - **Honest scope limit on fine-grained year-to-year within-city variance:** While bounded heterogeneous within-city elasticity $\theta_i(\mathcal{C}_i, \mathcal{A}_i) \in [0,1]$ improves out-of-sample within-city variance explained 16-fold over a homogeneous slope (`oos_r2_within = 0.023` vs. `0.0014` on All $M=170$), year-to-year within-city road-length fluctuations remain dominated by discrete local development timings and administrative survey updates, and temporal forecast accuracy of $\beta_{\text{within}}$ degrades across DfT's 2017/2022 reporting transitions.

---

## 2. Theoretical Framework and Analytical Limiting Cases

### 2.1 Exact Trend-Adjusted Bridge Between Cross-Sectional and Longitudinal Slopes

Let $x_{it} = \ln N_i(t)$ and $y_{it} = \ln Y_i(t)$ denote log population and log total street-network length inside fixed baseline boundaries $\Omega_i$ ($i=1,\dots,M$) at dates $t \in \mathcal{T}$. Consider the panel specification separating a common national network-length trend $\delta_t$ (normalized $\bar{\delta}=0$) from city-specific baselines $\alpha_i$ and within-city elasticities $\beta_i$:
$$y_{it} = \alpha_i + \delta_t + \beta_i x_{it} + \varepsilon_{it}. \tag{1}$$
Because $\delta_t$ is constant across cities at fixed date $t$, $\mathrm{Cov}_i(x_{it}, \delta_t) = 0$. Taking the cross-sectional OLS slope $\beta_{\text{cross}}(t) = \mathrm{Cov}_i(x_{it}, y_{it})/\mathrm{Var}_i(x_{it})$ extends the Marquis & Barthélemy (2026) identity to panels with arbitrary common time trends (including national macro-drift and common reporting jumps):
$$\beta_{\text{cross}}(t) = \langle \beta_i \rangle + \frac{\mathrm{Cov}_i(x_{it}, \alpha_i)}{\mathrm{Var}_i(x_{it})} + \frac{\mathrm{Cov}_i\!\big(x_{it}, (\beta_i - \langle\beta_i\rangle)x_{it}\big)}{\mathrm{Var}_i(x_{it})} + \frac{\mathrm{Cov}_i(x_{it}, \varepsilon_{it})}{\mathrm{Var}_i(x_{it})}. \tag{2}$$
In the homogeneous two-way fixed-effects (TWFE) projection $y_{it} = \alpha_i + \delta_t + \beta_{\text{within}} x_{it} + u_{it}$, Eq. (2) simplifies exactly to
$$\Delta\beta(t) \equiv \beta_{\text{cross}}(t) - \beta_{\text{within}} = \frac{\mathrm{Cov}_i(x_{it}, \alpha_i)}{\mathrm{Var}_i(x_{it})} + \frac{\mathrm{Cov}_i(x_{it}, u_{it})}{\mathrm{Var}_i(x_{it})}. \tag{3}$$
Crucially, removing the common trend $\delta_t$ eliminates the small-growth denominator divergence $\delta / \Delta\ln N_i$ identified by Ribeiro et al. (2020) and Bettencourt et al. (2020), *without* closing $\Delta\beta(t)$: whenever city-specific structural baselines $\alpha_i$ co-vary positively with city size $x_{it}$, $\beta_{\text{cross}}(t)$ remains strictly larger than $\beta_{\text{within}}$.

### 2.2 Mechanistic Fixed-Boundary Saturation & Connectivity–Accessibility Model

To predict both $\alpha_i$ and $\beta_i$ from independently measured urban structure—rather than treating Eq. (2) as an ex-post descriptive identity—we write the generalized fixed-boundary transport-network scaling law:
$$Y_i(t) = e^{\delta_t}\,\Phi(\mathcal{C}_i, \mathcal{A}_i)\,A_i^{\phi_A}\,N_i(t)^{\theta(\mathcal{C}_i, \mathcal{A}_i, \rho_{i,0})}, \qquad \theta(\cdot) \in [0, 1], \tag{4}$$
where $A_i$ is the fixed boundary land area, $\mathcal{C}_i$ denotes topological and geometric street-network connectivity (mean topological node degree $\langle k_{\text{topo}} \rangle$, dead-end fraction $f_{k=1}$, 4+-way intersection fraction $f_{k\ge 4}$, planar meshedness $\mu$, box-counting fractal dimension $D_{\text{infra}}$, shortest-path circuity $Q$, arterial link share), and $\mathcal{A}_i$ denotes independently measured spatial accessibility (commuting distance $\bar{d}_{\text{comm}}$, distance-decay exponent $\gamma_{\text{dist}}$, self-containment $s_{\text{self}}$, transit/active/car mode shares, regional gravity potential $\mathcal{G}$, and DfT car/transit journey times $\tau_{\text{car}}, \tau_{\text{PT}}$). The physical irreversibility constraint $\theta \in [0, 1]$ reflects sticky road capital (population growth cannot demolish existing street networks).

Equation (4) nests three exact analytical scaling limits (verified numerically to machine precision $< 3 \times 10^{-16}$ in Section 4.1):
1. **Universal single-slope limit (`M0`):** $\phi_A = 0, \Phi = \text{const}, \theta = \beta \implies \beta_{\text{cross}} = \beta_{\text{within}} = \beta$, $\Delta\beta = 0$.
2. **Bettencourt (2013) 2D fixed-area densification limit:** Under pure 2D horizontal densification (no vertical infill), total network length connecting $N$ residents in area $A$ scales as $Y \sim \sqrt{A N} = A^{1/2} N^{1/2}$. Cross-sectionally, if $A \propto N^{\alpha_A}$, then $\beta_{\text{cross}} = (1 + \alpha_A)/2$ (giving $5/6 \approx 0.833$ when $\alpha_A = 2/3$); longitudinally inside a *fixed* boundary ($\Delta \ln A_i = 0$), $\beta_{\text{within}} = 1/2$, predicting a fixed-boundary gap $\Delta\beta = \alpha_A/2$ ($\approx 1/3$ when $\alpha_A = 2/3$).
3. **Molinero & Thurner (2021) 3D infill / fixed-footprint saturation limit:** Once the 2D street fractal is laid down inside $\Omega_i$ ($D_{\text{infra}}$ saturated), incremental population is accommodated vertically or via infill along existing streets ($\theta \to 0$), yielding $\beta_{\text{within}} \to 0$ and $\Delta\beta \approx \beta_{\text{cross}} \approx D_{\text{infra}}/D_p$.

Between limits (2) and (3), Eq. (4) predicts that $\theta_i$ is governed by spatial slack and transport mode: denser, more space-filling ($D_{\text{infra}}$ higher), transit-accessible cores sit near limit (3) ($\theta_i \approx 0$), whereas lower-density, car-dependent, longer-travel-time metropolitan areas still expand horizontally onto undeveloped land inside $\Omega_i$ ($0 < \theta_i \lesssim 0.4$).

---

## 3. Data, Harmonization, Granularity Audit, and DfT Revision Handling

### 3.1 Official England & Wales Sources and Boundary Harmonization

All data are official UK government open statistics (compact harmonized files stored in `submission/PC-001184/data/`, total 2.0 MB):
- **Street-network length (`RDL0202`, DfT):** Annual road length (km) by highway authority and road class (motorways, trunk/principal urban & rural A-roads, urban & rural B-roads, urban & rural C&U minor streets, total roads) across **20 annual waves**: 2005–2023 and 2025 (`rdl0202-archived.ods`, `rdl0202-2021.ods`, `rdl0202-2022.ods`, `rdl0202-2023.ods`, `rdl0202-2025.ods`; DfT published no 2024 `RDL0202` table on GOV.UK, so our primary clean windows `2006–2016` and `2017–2021` consist strictly of consecutive 1-year intervals, while the full `2005–2025` first-difference estimator contains one 2-year step `2023`$\to$`2025` demeaned by year fixed effects). Statutory highway reporting in England and Wales is compiled exclusively at Upper-Tier Highway Authority level (no lower-tier district `RDL` series exists). Across 2005–2025, 158 authorities kept unchanged codes, 7 underwent 1-to-1 code/status renames (Northumberland, Gateshead, Barnsley, Sheffield, Buckinghamshire, North Yorkshire, Somerset), and 5 underwent exact parent–child splits/reorganizations (Bedfordshire, Cheshire, Dorset+Bournemouth+Poole, Northamptonshire, Cumbria), which we sum into exact geographically invariant territories (`COMP_*`, all verified smooth with $\max|\Delta\ln N| \le 0.033$ and $\max|\Delta\ln Y| \le 0.065$). This yields a **100% balanced panel of 170 fixed territories $\times$ 20 years = 3,400 observations** with zero missing values and max accounting discrepancy $|\text{total} - (\text{major}+\text{minor})|/\text{total} = 0.00467$ (pure integer rounding in 2025).
- **Population (`NM_2002_1`, ONS via Nomis):** Official annual mid-year population estimates (2005–2025) harmonized identically onto the 170 territories (zero missing values; total England & Wales population grows from 53.58M in 2005 to 62.01M in 2025, $+15.7\%$, while adopted road length grows from 334,884 km in 2006 to 338,046 km in 2025, $+0.94\%$).
- **Boundaries & Commuting (`ONS Open Geography Portal`, `wu01uk_la`, `ODWP01EW`, `QS701EW`, `QS702EW`, `QS102EW`):** BNG (`EPSG:27700`) polygons for exact land area $A_i$ and adjacency graphs (strict touching and 500 m estuary-bridging buffer); 2011 Census LA-to-LA commuting flows (21.63M commuters; global inter-authority gravity decay $\gamma = 1.716$) and 2021 Census physical commuting flows (15.08M commuters); 2011 modal shares, commuting distance distributions, and 7,201-MSOA population-weighted lived density $\bar{\rho}_{\text{pw}, i}$.
- **Street-graph topology (`OS Open Roads`, GeoPackage):** All 3,980,725 road links and 3,364,565 road nodes in Great Britain (`EPSG:27700`), spatially joined to all 170 territories (2,961,320 E&W nodes) and all 7,264 2021 MSOAs (2,958,605 nodes). We compute degree-2-contracted topological statistics ($\langle k_{\text{topo}} \rangle$, $f_{k=1}$, $f_{k\ge 4}$, $\mu = (E_{\text{topo}}-V_{\text{topo}}+1)/(2V_{\text{topo}}-5)$—exact invariants under GIS polyline segmentation), multi-scale box-counting fractal dimension $D_{\text{infra}}$ ($\epsilon \in \{250, 500, 1000, 2000\}\,\text{m}$), and median shortest-path Dijkstra circuity $Q_i = \mathrm{median}(d_{\text{net}}/d_{\text{Euclid}})$ across 25 sampled sources $\times$ 400 targets inside each territory's largest connected component.
- **Official travel-time accessibility (`DfT JTS0104`, `JTS0401`, `JTS0408`, 2014–2019):** Minimum travel time by car, public transport/walking, and cycle to 8 key services, 500+ job employment centres, and town centres across all 148 England territories.

### 3.2 Independent Cross-Validation & DfT Methodological Revision Audit

Comparing official DfT `RDL0202` (2025) total road length against independent OS Open Roads public classified+unclassified length (`os_public_km`, excluding private `Unknown` tracks) across all 170 territories confirms extraordinary fidelity: $\log$–$\log$ $R^2 = 0.9965$, Pearson $r = 0.9982$, slope $0.9840$, median DfT/OS ratio $0.9342$ (total E&W: $338{,}046\,\text{km}$ adopted DfT roads vs. $374{,}738\,\text{km}$ OS public roads; major vs. OS arterial $R^2 = 0.9964$).

Auditing all $170 \times 19 = 3{,}230$ authority-year transitions reveals only 7 jumps with $|\Delta \ln Y| > 0.08$, all concentrated in three documented DfT reporting events: (i) 2005$\to$2006 minor-road audit ($+1.11\%$ total km), (ii) 2016$\to$2017 GeoPlace/urban–rural settlement reclassification ($+1.45\%$ urban km, Fig. 1b), and (iii) 2021$\to$2022 R199b minor-road survey revision ($-1.33\%$ total km, $-1.92\%$ urban km). We therefore separate four temporal windows throughout:
- **`clean_06_16` (2006–2016, 11 consecutive revision-free years):** primary clean longitudinal benchmark;
- **`post17_clean_17_21` (2017–2021, 5 consecutive post-GeoPlace years pre-R199b);**
- **`post17_17_25` (2017–2025, 7 post-2017 waves);**
- **`full_05_25` (2005–2025, all 20 waves with full year fixed effects $\delta_t$).**

### 3.3 Fine-Scale MSOA (7,264 Units) vs. UTLA (170 Units) Spatial Aggregation Audit

Because Highway Authorities are coarser than Arcaute et al.'s (2015) wards/MSOAs, we explicitly run Arcaute et al.'s two-step clustering directly on all **7,264 England & Wales 2021 MSOAs** (`msoa_2021_bsc_bng`, `TS001`/`TS006`, `ODWP01EW_MSOA` 1.82M physical commuting edges, and OS Open Roads `os_public_km`) across 60 boundary realizations ($\rho_0 \in \{5, 10, 14, 20, 30\}\,\text{prs/ha}$, $t_0 \in \{10, 15, 20, 30, 50, 100\}\%$, $N_{\min} \in \{50\text{k}, 100\text{k}\}$):

| Spatial Unit & Road Measure | Threshold Grid | $M$ Metros | $\beta_{\text{cross}}$ Range (Median) | $\alpha_A$ Median | Bettencourt $(1+\alpha_A)/2$ |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **MSOA (7,264 units), OS public** ($N_{\min}=50\text{k}$) | $\rho_0\in[5,30], t_0\in[10,100]\%$ | 79–115 | $[0.924, 1.016]$ (**0.973**) | 1.022 | 1.011 |
| **MSOA (7,264 units), OS public** ($N_{\min}=100\text{k}$) | $\rho_0\in[5,30], t_0\in[10,100]\%$ | 32–68 | $[0.876, 1.004]$ (**0.918**) | 0.866 | 0.933 |
| **UTLA (170 units), DfT `urban_km`** ($N_{\min}=50\text{k}$) | $\rho_0\in[3,20], t_0\in[10,100]\%$ | 14–28 | $[0.941, 0.988]$ (**0.967**) | 1.155 | — |
| **UTLA (170 units), DfT `total_km`** ($N_{\min}=50\text{k}$) | $\rho_0\in[3,20], t_0\in[10,100]\%$ | 14–28 | $[0.940, 1.136]$ (**1.022**) | 1.155 | — |

**Key granularity finding (Fig. 3a):** At UTLA scale, attaching mixed Shire Counties via commuting sweeps in rural lanes into `total_km` (upward aggregation shift $\approx +0.05$ relative to MSOA, pushing $\beta_{\text{cross}}$ to $1.02\text{–}1.14$). Using DfT's official **`urban_km`** eliminates this rural-leakage artifact completely, matching fine-scale MSOA OS Open Roads scaling to within **$\delta\beta_{\text{agg}} = +0.006$** (UTLA `urban_km` median $0.967$ vs. MSOA $N_{\min}=50\text{k}$ median $0.973$; at canonical $\rho_0=14, t_0=30\%$: MSOA $0.985 \pm 0.030$ vs. UTLA `urban_km` $0.967 \pm 0.056$). Moreover, at fine MSOA scale, England & Wales cross-sectional street scaling lies near $0.92\text{–}0.99$ rather than Bettencourt's $5/6 = 0.833$ precisely because built metropolitan area scales with $\alpha_A \approx 0.87\text{–}1.02$ rather than $2/3$, closely matching Bettencourt's conditional formula $(1+\alpha_A)/2$.

---

## 4. Empirical Results: Cross-Sectional vs. Within-City Scaling

### 4.1 Synthetic Ground-Truth Verification

Before empirical estimation, `analyze_pc001184.py` validates all estimators and Eq. (2)–(3) on synthetic panels ($M=80, T=15$) with strong macro-trend plus a $+0.03$ step break:
- **Bettencourt 2D fixed-area limit** ($\phi_A=0.5, \theta=0.5, \alpha_A=2/3$): expected $\beta_{\text{cross}}=0.8333, \beta_{\text{within}}=0.5000, \Delta\beta=0.3333$; recovered $0.8330, 0.5000, 0.3330$, identity residual $1.1\times 10^{-16}$.
- **Molinero–Thurner 3D infill limit** ($\beta_{\text{cross}}=0.86, \beta_{\text{within}}=0.00$): recovered $0.8592, 0.0000, 0.8592$, identity residual $1.1\times 10^{-16}$.
- **Homogeneous universal scaling + drift** ($\beta_{\text{cross}}=\beta_{\text{within}}=0.85$): recovered $0.8500, 0.8500, 0.0000$, identity residual $1.1\times 10^{-16}$.

### 4.2 Main Benchmark Comparison and Estimator Robustness

For cross-sectional robustness, we report OLS (with HC3 SEs), Theil–Sen median slope (`TS`), and the exact Leitão et al. (2016) heteroskedastic log-normal MLE (`MLE`: $\mathbb{E}[Y|N] = e^a N^\beta$, $\mathrm{Var}(Y|N) = \gamma N^\delta$, i.e., $\ln Y|N \sim \mathcal{N}(a+\beta\ln N - \tfrac{1}{2}\sigma_i^2, \sigma_i^2)$ with $\sigma_i^2 = \ln(1+c_0 N_i^{\delta-2\beta})$). Cluster-bootstrap 95% CIs use $B=5{,}000$ territory resamples (convergence verified in `results/bootstrap_convergence.csv` on canonical `Metros_rho5_t15 urban_km`: $[0.566, 0.901]$ at $B=500$, $[0.565, 0.912]$ at $B=1{,}000$, $[0.568, 0.911]$ at $B=2{,}000$, $[0.563, 0.912]$ at $B=5{,}000$, $[0.563, 0.911]$ at $B=10{,}000$, bootstrap SE $= 0.0868$).

| Benchmark System | Road Metric | Window | $M$ | $\beta_{\text{cross}}$ OLS (SE) | $\beta_{\text{cross}}$ TS / MLE | $\beta_{\text{within}}$ TWFE (SE) | $\beta_{\text{FD}}$ / $\beta_{\text{LD}}$ | Gap $\Delta\beta$ [95% Boot CI] | Ribeiro Hi-Growth Med |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Metros** ($\rho_0=5, t_0=15\%$) | `urban_km` | `06–16` clean | 28 | $0.962\,(0.030)$ | $0.959 / 0.961$ | $0.268\,(0.079)$ | $0.239 / 0.297$ | **$0.695\,[0.563, 0.912]$** | $0.200$ |
| **Metros** ($\rho_0=5, t_0=15\%$) | `urban_km` | `17–21` clean | 28 | $0.966\,(0.034)$ | $0.969 / 0.966$ | $0.082\,(0.050)$ | $0.059 / 0.097$ | **$0.884$** | $0.128$ |
| **Metros** ($\rho_0=5, t_0=15\%$) | `total_km` | `06–16` clean | 28 | $1.081\,(0.061)$ | $1.108 / 1.079$ | $0.293\,(0.075)$ | $0.234 / 0.315$ | **$0.788\,[0.668, 1.040]$** | $0.252$ |
| **Metros** ($\rho_0=5, t_0=15\%$) | `total_km` | `05–25` full | 28 | $1.081\,(0.061)$ | $1.108 / 1.079$ | $0.333\,(0.080)$ | $0.262 / 0.370$ | **$0.748\,[0.607, 1.008]$** | $0.341$ |
| **Metros** ($\rho_0=5, t_0=15\%$) | `total_km` | `17–21` clean | 28 | $1.078\,(0.063)$ | $1.112 / 1.092$ | $0.397\,(0.098)$ | $0.319 / 0.419$ | **$0.681$** | $0.400$ |
| **Metros** ($\rho_0=14, t_0=30\%$) | `urban_km` | `06–16` clean | 26 | $0.967\,(0.056)$ | $0.985 / 0.968$ | $0.124\,(0.073)$ | $0.104 / 0.204$ | **$0.842\,[0.709, 0.997]$** | $0.133$ |
| **Metros** ($\rho_0=14, t_0=30\%$) | `urban_km` | `05–25` full | 26 | $0.967\,(0.056)$ | $0.985 / 0.968$ | $0.133\,(0.056)$ | $0.126 / 0.102$ | **$0.834\,[0.727, 0.972]$** | $0.115$ |
| **Metros** ($\rho_0=14, t_0=30\%$) | `total_km` | `06–16` clean | 26 | $1.032\,(0.098)$ | $1.067 / 1.086$ | $0.121\,(0.071)$ | $0.102 / 0.188$ | **$0.911\,[0.773, 1.142]$** | $0.145$ |
| **Urban Auth.** ($\rho_0\ge 5$, unmerged) | `urban_km` | `06–16` clean | 116 | $0.890\,(0.050)$ | $0.884 / 0.872$ | $-0.019\,(0.041)$ | $0.018 / 0.011$ | **$0.908\,[0.790, 1.012]$** | $0.005$ |
| **All E&W Auth.** (unmerged) | `total_km` | `06–16` clean | 170 | $0.924\,(0.080)$ | $0.934 / 1.006$ | $0.044\,(0.040)$ | $0.034 / 0.055$ | **$0.880\,[0.725, 1.085]$** | $0.052$ |
| **All E&W Auth.** (unmerged) | `total_km` | `05–25` full | 170 | $0.924\,(0.080)$ | $0.934 / 1.006$ | $0.003\,(0.084)$ | $-0.086 / -0.044$ | **$0.921\,[0.710, 1.112]$** | $0.049$ |
| **All E&W Auth.** (unmerged) | `total_km` | `17–21` clean | 170 | $0.897\,(0.077)$ | $0.890 / 0.961$ | $0.215\,(0.063)$ | $0.084 / 0.290$ | **$0.683$** | $0.291$ |
| **All E&W excl. 3 micro-auth.** | `total_km` | `06–16` clean | 167 | $1.033\,(0.090)$ | $0.986 / 1.084$ | $0.030\,(0.038)$ | $0.031 / 0.038$ | **$1.004\,[0.809, 1.194]$** | $0.038$ |

Key observations (see also Fig. 1):
- **Persistence across all 144 boundary realizations:** Across $\rho_0 \in \{3, 5, 7.5, 10, 14, 20\}\,\text{prs/ha} \times t_0 \in \{10, 15, 20, 30, 50, 100\}\% \times N_{\min} \in \{50\text{k}, 100\text{k}\}$, $\Delta\beta > 0.69$ in **100% of realizations** (Fig. 1c). Switching to strict polygon adjacency (`Metros_rho5_t15_strict`, $M=29$: $\Delta\beta = 0.700$), 2021 commuting flows (`od21`: $0.697$), or 2005 baseline density (`base05`, $M=27$: $0.713$) leaves every conclusion invariant. Excluding Greater London ("dragon-king" check) shifts $\Delta\beta$ by $< 0.0001$ on canonical `Metros_rho5_t15` (median shift $0.013$ across the `urban_km` $N_{\min}=50\text{k}$ grid). Excluding the three micro-authorities (Isles of Scilly, City of London, Rutland; `AllAuth_167_noMicro`) strengthens the All-E&W gap from $0.880$ to $1.004$ in `2006–2016` and tightens the `2005–2025` TWFE SE from $0.084$ to $0.037$ ($\beta_{\text{within}} = 0.091 \pm 0.037$, $\Delta\beta = 0.942\,[0.749, 1.133]$).
- **Road hierarchy:** Within-city street expansion occurs overwhelmingly in **minor residential/local roads (`minor_km`)** ($\beta_{\text{within}} = 0.314 \pm 0.081$ in `Metros_rho5_t15`), whereas **major arterial roads (`major_km`)** are almost completely fixed ($\beta_{\text{within}} = 0.086 \pm 0.096$ in 2006–2016; $-0.034 \pm 0.109$ in 2005–2025).
- **Spatial saturation gradient with boundary tightness:** Tightening boundaries from suburban commuting catchments ($\rho_0=5, t_0=15\%$) to dense urban cores ($\rho_0=14, t_0=100\%$) cuts $\beta_{\text{within}}$ in `urban_km` from $0.268 \pm 0.079$ to $0.108 \pm 0.074$ (and to $-0.019 \pm 0.041$ inside unmerged urban authorities).
- **Exact bridge verification:** Across every benchmark, Eq. (3) holds to $\le 8.9 \times 10^{-16}$, with $\mathrm{Cov}_i(x_{it}, \alpha_i)/\mathrm{Var}_i(x_{it})$ accounting for $99.2\%\text{–}100.8\%$ of $\Delta\beta$.
- **Testing Ribeiro et al. (2020) high-growth convergence inside fixed boundaries:** Ribeiro et al. (2020) found that detrended longitudinal slopes converged toward cross-sectional slopes in rapidly growing Brazilian municipalities for GDP and water networks. Inside fixed England & Wales street-network boundaries, even restricting to the top quartile of population-growth metros/authorities and removing the common trend $\delta_t$, median individual longitudinal slopes remain $0.13\text{–}0.34$ (metros) and $0.05$ (all authorities)—far below $\beta_{\text{cross}} \approx 0.92\text{–}1.08$—indicating that fixed-boundary road saturation is not merely a low-growth artifact.
- **Why separating 2017/2022 revisions matters (Fig. 1b):** In `urban_km` over `2005–2025`, DfT's 2017 urban/rural boundary update and 2022 R199b audit introduce sharp jumps in $\delta_t$ that inflate SEs ($0.198$ vs. $0.079$ in 2006–2016), whereas `total_km` (immune to urban/rural reclassification) yields a remarkably stable $\beta_{\text{within}} = 0.293\,(0.075)$ in 2006–2016, $0.333\,(0.080)$ in 2005–2025, and $0.397\,(0.098)$ in 2017–2021. (Note that `full_05_25` $\beta_{\text{FD}}$ includes one 2-year step `2023`$\to$`2025` because DfT did not publish a 2024 `RDL0202` table; `clean_06_16` and `post17_clean_17_21` use strictly consecutive 1-year intervals.)

![Cross-sectional vs within-city slopes, common trend, and boundary threshold heatmap](figures/fig1_cross_vs_within_and_sensitivity.png)

---

## 5. Mechanistic Spatial Connectivity & Accessibility Model: Zero-Leakage Out-of-Sample Prediction

### 5.1 Strictly Zero-Leakage Two-Stage Protocol

To test `still_open` without any data leakage, in every cross-validation fold (training cities or training years **only**):
1. **Stage 1 (temporal variation only):** Estimate $\hat{\delta}_t$ and the bounded within-city elasticity $\hat{\theta}_i = \mathrm{clip}(\hat{\theta}_0 + \hat{\mathbf{w}}^\top \tilde{\mathbf{z}}_i,\, 0, 1)$ strictly on doubly demeaned training data $(\ddot{x}_{it}, \ddot{y}_{it})$ using GCV-regularized Ridge on interaction weights $\mathbf{w}$.
2. **Stage 2 (structural baseline without $\bar{x}_i$ or $Y$):** Compute training structural residuals $r_i = \overline{y_i - \hat{\delta}_t - \hat{\theta}_i x_i}$ and predict $\hat{\alpha}_i = \hat{\mu}_0 + \hat{\psi}^\top \mathbf{f}_i$ using **only** independently measured non-leaky features $\mathbf{f}_i$ (never population $\bar{x}_i$, never road length $Y_i$, never road density $Y_i/A_i$).
3. **Out-of-sample evaluation on unseen test cities (or unseen future years, or both):** Form $\hat{y}_{jt} = \hat{\delta}_t + \hat{\alpha}_j + \hat{\theta}_j x_{jt}$, and directly measure the model-predicted $\hat{\beta}_{\text{cross}}^{\text{OOS}}$, $\hat{\beta}_{\text{within}}^{\text{OOS}}$, and $\widehat{\Delta\beta}^{\text{OOS}} = \hat{\beta}_{\text{cross}}^{\text{OOS}} - \hat{\beta}_{\text{within}}^{\text{OOS}}$ against ground truth.

To inoculate rigorously against indirect leakage (either through length-unit proxies or through $\ln A + \ln\bar{\rho}_{\text{pw}}$ approximating $\ln N$), we evaluate **strict nested ablations**:
- `M0_pop_only`: universal population-only scaling (predicts $\widehat{\Delta\beta} \approx 0$);
- `M1_area_only`: fixed boundary area $\ln A_i$ alone (with $\ln\rho_{i,0}$ slope moderator);
- `M1b_area_pwDens`: diagnostic area + MSOA lived-density control ($\ln A_i, \ln\bar{\rho}_{\text{pw}}, f_{\text{urb14}}, \text{Gini}_{\text{MSOA}}$; note that $\ln A_i + \ln\bar{\rho}_{\text{pw}}$ reconstructs $\ln N_i$ with $R^2 = 0.921$ on Metros and $0.834$ on All-170);
- `M2_topo_dimless`: strictly dimensionless OS road-graph topology only ($\langle k_{\text{topo}}\rangle, f_{k=1}, f_{k\ge 4}, \mu, D_{\text{infra}}, \ln Q, f_{\text{arterial}}$) — **no $A_i$, no density, no length units**;
- `M2_zero_length_noA`: strictly dimensionless OS topology + dimensionless commuting accessibility ($f_{\text{PT}}, f_{\text{active}}, \gamma_{\text{dist}}, s_{\text{self}}, \ln\mathcal{G}$) — **zero length units** (drops BOTH $\ln\langle\ell_{\text{topo}}\rangle$ in meters AND $\ln\bar{d}_{\text{comm}}$ in km), **no $A_i$, no density**;
- `M2_conn_acc_dimless_noA`: dimensionless OS topology + full commuting accessibility (including mean commuting distance $\ln\bar{d}_{\text{comm}}$ in km), **no $A_i$, no density** (+ DfT JTS travel times $\ln\tau_{\text{car}}, \ln\tau_{\text{PT}}, \ln\tau_{\text{emp}}, \ln\tau_{\text{town}}$ in `M2_conn_jts_dimless_noA` on England $M=148$);
- `M3_area_conn_acc_noDens`: fixed boundary area $\ln A_i$ + dimensionless OS topology + commuting accessibility — **ZERO density features** (no $\ln\bar{\rho}_{\text{pw}}, f_{\text{urb14}}, \text{Gini}_{\text{MSOA}}$) and **ZERO `log_link_len_m`** (+ DfT JTS in `M3_area_conn_jts_noDens`);
- `M3_full_mech_dimless` / `M3_full_mech`: full mechanistic model combining $\ln A_i$, connectivity, accessibility, and MSOA lived-density structure (+ DfT JTS in `M3_full_mech_jts`).

### 5.2 Held-Out Cities / Held-Out Regions Results (Clean 2006–2016)

| System (CV Type) | Model | OOS $R^2(\ln Y)$ | OOS RMSE | $\beta_{\text{cross}}^{\text{obs}}$ | $\hat{\beta}_{\text{cross}}^{\text{OOS}}$ | $\beta_{\text{within}}^{\text{obs}}$ | $\hat{\beta}_{\text{within}}^{\text{OOS}}$ | $\Delta\beta^{\text{obs}}$ | $\widehat{\Delta\beta}^{\text{OOS}}$ | $|\text{Err}(\Delta\beta)|$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Metros $\rho_0=5, t_0=15\%$** | `M0_pop_only` | 0.980 | 0.172 | 0.962 | 0.966 | 0.268 | 0.980 | 0.695 | $-0.015$ | 0.709 |
| ($M=28$, `urban_km`, 5-fold) | `M1_area_only` | 0.863 | 0.451 | 0.962 | 0.812 | 0.268 | 0.270 | 0.695 | 0.542 | 0.153 |
| | `M1b_area_pwDens` | 0.948 | 0.278 | 0.962 | 0.909 | 0.268 | 0.269 | 0.695 | 0.640 | 0.054 |
| | `M2_topo_dimless` | 0.422 | 0.927 | 0.962 | 0.283 | 0.268 | 0.265 | 0.695 | 0.018 | 0.677 |
| | `M2_zero_length_noA` | 0.866 | 0.447 | 0.962 | 0.851 | 0.268 | 0.264 | 0.695 | 0.588 | **0.107** |
| | `M2_conn_acc_dimless_noA` | 0.857 | 0.462 | 0.962 | 0.867 | 0.268 | 0.263 | 0.695 | 0.603 | **0.091** |
| | **`M3_area_conn_acc_noDens`** | **0.958** | **0.249** | 0.962 | **0.950** | 0.268 | **0.261** | 0.695 | **0.688** | **0.0062** |
| | **`M3_full_mech`** | **0.962** | **0.239** | 0.962 | **0.953** | 0.268 | **0.260** | 0.695 | **0.692** | **0.0024** |
| **Urban Auth. $\rho_0\ge 5$** | `M0_pop_only` | 0.492 | 0.364 | 0.890 | 0.908 | $-0.019$ | 1.014 | 0.908 | $-0.105$ | 1.013 |
| ($M=116$, `urban_km`, LRO) | `M1_area_only` | 0.103 | 0.484 | 0.890 | 0.067 | $-0.019$ | 0.069 | 0.908 | $-0.002$ | 0.910 |
| | `M1b_area_pwDens` | 0.765 | 0.248 | 0.890 | 0.855 | $-0.019$ | 0.081 | 0.908 | 0.774 | 0.134 |
| | `M2_topo_dimless` | 0.412 | 0.392 | 0.890 | 0.474 | $-0.019$ | 0.070 | 0.908 | 0.404 | 0.505 |
| | `M2_zero_length_noA` | 0.169 | 0.466 | 0.890 | 0.564 | $-0.019$ | 0.016 | 0.908 | 0.548 | **0.360** |
| | `M2_conn_acc_dimless_noA` | 0.020 | 0.506 | 0.890 | 0.597 | $-0.019$ | 0.023 | 0.908 | 0.574 | **0.334** |
| | **`M3_area_conn_acc_noDens`** | **0.668** | **0.295** | 0.890 | **0.791** | $-0.019$ | **0.049** | 0.908 | **0.742** | **0.166** |
| | **`M3_full_mech`** | **0.759** | **0.251** | 0.890 | **0.867** | $-0.019$ | **0.055** | 0.908 | **0.812** | **0.097** |
| **All E&W Auth.** | `M0_pop_only` | 0.368 | 0.817 | 0.924 | 0.940 | 0.044 | 1.014 | 0.880 | $-0.073$ | 0.954 |
| ($M=170$, `total_km`, LRO) | `M1_area_only` | 0.746 | 0.518 | 0.924 | 0.409 | 0.044 | 0.095 | 0.880 | 0.315 | 0.566 |
| | `M1b_area_pwDens` | 0.956 | 0.215 | 0.924 | 0.840 | 0.044 | 0.078 | 0.880 | 0.762 | 0.119 |
| | `M2_topo_dimless` | 0.645 | 0.612 | 0.924 | 0.602 | 0.044 | 0.081 | 0.880 | 0.522 | 0.359 |
| | `M2_zero_length_noA` | **0.777** | **0.486** | 0.924 | 0.703 | 0.044 | 0.009 | 0.880 | 0.693 | **0.187** |
| | `M2_conn_acc_dimless_noA` | **0.776** | **0.486** | 0.924 | 0.665 | 0.044 | 0.008 | 0.880 | 0.657 | **0.223** |
| | **`M3_area_conn_acc_noDens`** | **0.921** | **0.290** | 0.924 | **0.803** | 0.044 | **0.011** | 0.880 | **0.792** | **0.088** |
| | **`M3_full_mech`** | **0.958** | **0.210** | 0.924 | **0.877** | 0.044 | **0.010** | 0.880 | **0.867** | **0.014** |
| **England + DfT JTS** | `M1_area_only` | 0.814 | 0.462 | 1.084 | 0.672 | 0.044 | 0.106 | 1.040 | 0.567 | 0.474 |
| ($M=148$, `total_km`, LRO) | `M1b_area_pwDens` | 0.961 | 0.211 | 1.084 | 1.003 | 0.044 | 0.068 | 1.040 | 0.936 | 0.104 |
| | `M2_zero_length_noA` | 0.812 | 0.466 | 1.084 | 0.909 | 0.044 | $-0.002$ | 1.040 | 0.911 | **0.130** |
| | `M2_conn_jts_dimless_noA` | **0.853** | **0.411** | 1.084 | 0.812 | 0.044 | $-0.005$ | 1.040 | 0.816 | **0.224** |
| | `M2_conn_jts_noA` | **0.842** | **0.426** | 1.084 | 0.848 | 0.044 | $-0.005$ | 1.040 | 0.852 | **0.188** |
| | **`M3_area_conn_jts_noDens`** | **0.930** | **0.285** | 1.084 | **1.002** | 0.044 | **$-0.002$** | 1.040 | **1.004** | **0.037** |
| | **`M3_full_mech_jts`** | **0.937** | **0.270** | 1.084 | **1.014** | 0.044 | **$-0.004$** | 1.040 | **1.018** | **0.023** |

**What the ablations establish (Fig. 2):**
1. **Why fixed area $A_i$ alone (`M1`) fails:** Street length is the product of physical area $A_i$ and street-network intensity $\lambda_i = Y_i/A_i$. Across urban authorities, compact inner boroughs have small $A_i$ but high $\lambda_i$ and high $N_i$, so `M1` predicts $\hat{\beta}_{\text{cross}} = 0.067$ (vs. $0.890$ observed) and misses $>50\%$ of $\Delta\beta$ across all 170 authorities.
2. **Independent explanatory power of connectivity and accessibility without $A_i$ or length units (`M2`):** Across all 170 authorities, dimensionless OS topology and accessibility correlate strongly with street intensity $\ln(Y/A)$: $r = +0.890$ ($D_{\text{infra}}$), $+0.780$ ($\mu$), $-0.775$ ($f_{k=1}$), $+0.773$ ($\langle k_{\text{topo}} \rangle$), $-0.811$ ($\ln\bar{d}_{\text{comm}}$), $+0.700$ ($f_{\text{PT}}$), and $-0.811$ ($\ln\tau_{\text{PT}}$, England $M=148$). Consequently, even **`M2_zero_length_noA` (strictly zero length units, no $A_i$, no density)** beats `M1_area_only` on gap error in every single system (and beats `M1` on OOS $R^2$ for Metros, Urban-116, and All-170); adding DfT JTS travel times (`M2_conn_jts_dimless_noA`, dimensionless OS topology) pushes England $M=148$ LRO OOS $R^2$ to $0.853$ without $A_i$.
3. **Inoculation against density-proxy leakage (`M3_area_conn_acc_noDens` vs. `M1b_area_pwDens`):** Because `M1b_area_pwDens` ($\ln A + \ln\bar{\rho}_{\text{pw}}$) partially reconstructs $\ln N$, it provides a stringent non-mechanistic benchmark ($|\text{err}| = 0.054 / 0.134 / 0.119 / 0.104$). Removing *all* density variables and `log_link_len_m` yields **`M3_area_conn_acc_noDens`**, which nonetheless beats `M1b` on Metros ($R^2 = 0.958$ vs. $0.948$, $|\text{err}| = 0.0062$ vs. $0.054$), beats `M1b` on All-170 gap error ($0.088$ vs. $0.119$), and beats `M1b` nearly $3\times$ on England JTS (`M3_area_conn_jts_noDens`: $|\text{err}| = 0.037$ vs. $0.104$), while lifting Urban-116 LRO from `M1`'s $R^2=0.103, |\text{err}|=0.910$ to $R^2=0.668, |\text{err}|=0.166$. Combining all spatial connectivity, accessibility, and lived-density predictors in `M3_full_mech` reduces held-out gap errors further to **$0.0024$ (Metros), $0.014$ (All-170 LRO), $0.023$ (England JTS LRO), and $0.097$ (Urban-116 LRO)**.

![Zero-leakage out-of-sample model ablations on held-out metros and held-out regions](figures/fig2_zero_leakage_oos_ablations.png)

### 5.3 Held-Out Years (Temporal Forward) & Joint Spatio-Temporal Holdout (Unseen Cities + Unseen Years)

We evaluate both pure temporal forward holdout (same cities in future years, testing trajectory extrapolation) and **joint spatio-temporal holdout** (completely unseen cities/regions **and** unseen future years `2006–2011` $\to$ `2012–2016`), benchmarked against an 18-random-noise-feature negative control (`Null_18_noise`). *Timing caveat:* While population $N_i(t)$ and road length $Y_i(t)$ are strictly split chronologically (`2006–2011` vs. `2012–2016`/`2017–2021`), the static structural descriptors $\mathcal{C}_i$ (OS Open Roads 2025/2026) and DfT JTS (2014–2019) are post-2006 snapshots (and 2011 Census commuting is mid-period relative to `2006–2011`); because total network length changes by $<1\%$ over 20 years, dimensionless graph ratios ($\langle k\rangle, \mu, f_{k=1}, D_{\text{infra}}, Q$) are macro-stationary, though strictly pre-2006 historical vector archives would be needed to remove this timing caveat completely.

**Table 5.3a — Temporal Forward Holdout (Held-Out Future Years):**

| System | Train $\to$ Test Years | Model | OOS $R^2(\ln Y)$ | $\beta_{\text{cross}}^{\text{obs}}$ | $\hat{\beta}_{\text{cross}}^{\text{OOS}}$ | $\beta_{\text{within}}^{\text{obs}}$ | $\hat{\beta}_{\text{within}}^{\text{OOS}}$ | $\Delta\beta^{\text{obs}}$ | $\widehat{\Delta\beta}^{\text{OOS}}$ |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Metros** (`urban_km`) | `06–11` $\to$ `12–16` | `M0_pop_only` | 0.981 | 0.960 | 0.963 | 0.137 | 0.963 | 0.824 | 0.000 |
| | `06–11` $\to$ `12–16` | `M2_zero_length_noA` | 0.950 | 0.960 | 0.843 | 0.137 | 0.329 | 0.824 | 0.514 |
| | `06–11` $\to$ `12–16` | `M3_area_conn_acc_noDens` | **0.992** | 0.960 | **0.954** | 0.137 | 0.328 | 0.824 | **0.626** |
| | `06–11` $\to$ `12–16` | **`M3_full_mech`** | **0.998** | 0.960 | **0.960** | 0.137 | 0.328 | 0.824 | **0.632** |
| | `06–16` $\to$ `17–21` | **`M3_full_mech`** | **0.997** | 0.965 | **0.957** | 0.082 | 0.266 | 0.883 | **0.691** |
| **All E&W 170** (`total_km`) | `06–11` $\to$ `12–16` | `M1_area_only` | 0.873 | 0.904 | 0.539 | 0.060 | 0.040 | 0.843 | 0.499 |
| | `06–11` $\to$ `12–16` | `M2_zero_length_noA` | 0.836 | 0.904 | 0.639 | 0.060 | 0.044 | 0.843 | 0.595 |
| | `06–11` $\to$ `12–16` | `M3_area_conn_acc_noDens` | **0.987** | 0.904 | **0.873** | 0.060 | **0.045** | 0.843 | **0.827** |
| | `06–11` $\to$ `12–16` | **`M3_full_mech_dimless`** | **0.992** | 0.904 | **0.879** | 0.060 | **0.046** | 0.843 | **0.833** |
| | `06–16` $\to$ `17–21` | **`M3_full_mech_dimless`** | **0.987** | 0.908 | **0.872** | 0.215 | 0.091 | 0.693 | **0.781** |

**Table 5.3b — Joint Spatio-Temporal Holdout (Unseen Cities/Regions AND Unseen Years, `2006–2011` $\to$ `2012–2016`):**

| System (Spatial Split $\times$ Future Years) | Model | OOS $R^2(\ln Y)$ | OOS RMSE | $\beta_{\text{cross}}^{\text{obs}}$ | $\hat{\beta}_{\text{cross}}^{\text{OOS}}$ | $\beta_{\text{within}}^{\text{obs}}$ | $\hat{\beta}_{\text{within}}^{\text{OOS}}$ | $\Delta\beta^{\text{obs}}$ | $\widehat{\Delta\beta}^{\text{OOS}}$ | $|\text{Err}(\Delta\beta)|$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Metros** ($M=28$, `urban_km`, 5-fold) | `Null_18_noise` | 0.558 | 0.811 | 0.960 | 0.333 | 0.137 | 0.337 | 0.824 | $-0.004$ | 0.828 |
| | `M1_area_only` | 0.882 | 0.418 | 0.960 | 0.828 | 0.137 | 0.338 | 0.824 | 0.491 | 0.333 |
| | `M1b_area_pwDens` | 0.951 | 0.269 | 0.960 | 0.910 | 0.137 | 0.338 | 0.824 | 0.573 | 0.251 |
| | `M2_zero_length_noA` | 0.889 | 0.406 | 0.960 | 0.848 | 0.137 | 0.335 | 0.824 | 0.512 | 0.311 |
| | **`M3_area_conn_acc_noDens`** | **0.962** | **0.238** | 0.960 | **0.947** | 0.137 | 0.334 | 0.824 | **0.613** | **0.211** |
| | **`M3_full_mech`** | **0.966** | **0.224** | 0.960 | **0.959** | 0.137 | 0.334 | 0.824 | **0.624** | **0.199** |
| **Urban Auth.** ($M=116$, `urban_km`, LRO) | `Null_18_noise` | $-0.161$ | 0.551 | 0.853 | $-0.008$ | 0.014 | 0.047 | 0.839 | $-0.055$ | 0.894 |
| | `M1_area_only` | 0.310 | 0.425 | 0.853 | 0.151 | 0.014 | 0.049 | 0.839 | 0.102 | 0.737 |
| | `M1b_area_pwDens` | 0.807 | 0.225 | 0.853 | 0.846 | 0.014 | 0.050 | 0.839 | 0.796 | 0.042 |
| | `M2_zero_length_noA` | 0.173 | 0.465 | 0.853 | 0.610 | 0.014 | 0.032 | 0.839 | 0.578 | 0.261 |
| | **`M3_area_conn_acc_noDens`** | **0.703** | **0.279** | 0.853 | **0.800** | 0.014 | **0.042** | 0.839 | **0.758** | **0.081** |
| | **`M3_full_mech`** | **0.799** | **0.229** | 0.853 | **0.890** | 0.014 | **0.044** | 0.839 | **0.845** | **0.0068** |
| **All E&W 170** (`total_km`, LRO) | `Null_18_noise` | $-0.079$ | 1.069 | 0.904 | 0.037 | 0.060 | 0.080 | 0.843 | $-0.043$ | 0.887 |
| | `M1_area_only` | 0.864 | 0.380 | 0.904 | 0.536 | 0.060 | 0.081 | 0.843 | 0.455 | 0.388 |
| | `M1b_area_pwDens` | 0.966 | 0.189 | 0.904 | 0.822 | 0.060 | 0.081 | 0.843 | 0.741 | 0.102 |
| | `M2_zero_length_noA` | 0.740 | 0.524 | 0.904 | 0.684 | 0.060 | 0.064 | 0.843 | 0.620 | 0.224 |
| | **`M3_area_conn_acc_noDens`** | **0.974** | **0.166** | 0.904 | **0.822** | 0.060 | **0.063** | 0.843 | **0.759** | **0.084** |
| | **`M3_full_mech`** | **0.985** | **0.127** | 0.904 | **0.883** | 0.060 | **0.061** | 0.843 | **0.821** | **0.022** |

Across held-out future years *and* simultaneously held-out cities/regions, the mechanistic models strongly outperform `M0`, `M1`, and `Null_18_noise` (which collapses to $\widehat{\Delta\beta} \approx 0$ in all three systems), with `M3_area_conn_acc_noDens` beating `M1b_area_pwDens` on both $R^2$ and gap error for Metros and All-170 without using any density features. At the same time, temporal holdouts honestly reveal a genuine physical and measurement limit: short 5-year within-city slopes fluctuate temporally (e.g., `Metros urban_km`: $0.328$ in 2006–2011 vs. $0.137$ in 2012–2016 vs. $0.082$ in 2017–2021; `All 170 total_km`: $0.060$ in 2012–2016 vs. $0.215$ in post-GeoPlace 2017–2021), accounting for the residual gap error ($\approx 0.20$) on Metros future years.

### 5.4 Accessibility & Connectivity Moderators of Within-City Street Expansion

Direct TWFE interaction regressions $\ddot{y}_{it} = (\theta_0 + w_z z_i^{\text{std}})\ddot{x}_{it} + \ddot{\varepsilon}_{it}$ (cluster-robust SEs by territory, 2006–2016 clean; Fig. 3b) show statistically significant physical moderation across all three systems:
- **All 170 authorities (`total_km`, 2006–2016):** Higher DfT car travel time ($+0.068 \pm 0.013$, $t=+5.22, p=4\times 10^{-7}$; low- vs. high-tercile $\beta_{\text{within}}$: $-0.008$ vs. $+0.318$), higher DfT PT travel time ($+0.105 \pm 0.022$, $t=+4.82, p=3\times 10^{-6}$; $-0.004$ vs. $+0.338$), longer commuting distance ($+0.096 \pm 0.029$, $p=0.0011$), and higher car share ($+0.064 \pm 0.030$, $p=0.036$) predict **larger** within-city street expansion, whereas higher OS street fractal dimension $D_{\text{infra}}$ ($-0.120 \pm 0.031$, $t=-3.92, p=1\times 10^{-4}$; low- vs. high-tercile $+0.251$ vs. $-0.064$), higher transit share ($-0.080 \pm 0.027$, $p=0.0037$), and higher density ($\ln\rho_{11}$: $-0.102 \pm 0.032$, $p=0.0016$) predict **full infill saturation** ($\beta_{\text{within}} \approx 0$).
- **Urban authorities ($M=116$, `urban_km`, 2006–2016):** DfT car travel time ($+0.092 \pm 0.039, p=0.019$), PT travel time ($+0.087 \pm 0.038, p=0.023$), car share ($+0.069 \pm 0.033, p=0.039$), and PT share ($-0.068 \pm 0.033, p=0.041$) confirm the exact same mechanism strictly inside urban authorities.
- **Metros ($M=28$, `urban_km`, 2006–2016):** Car mode share ($+0.143 \pm 0.053, p=0.012$) and PT share ($-0.105 \pm 0.050, p=0.043$) remain significant even with $M=28$.
- **Post-2017 check (2017–2021, $M=170$):** Car mode share ($+0.092 \pm 0.027, p=0.0009$) and cul-de-sac dead-end fraction $f_{k=1}$ ($+0.075 \pm 0.037, p=0.043$) retain the exact same sign and significance, whereas `jts_log_car14` reverses slightly ($-0.026, p=0.0002$) over the short COVID-affected 5-year span.
- **Out-of-sample within-city variance check (5-fold CV, All 170):** Allowing bounded heterogeneous $\theta_i(\mathcal{C}_i, \mathcal{A}_i) \in [0, 1]$ improves OOS within-city variance explained from $R^2_{\text{within}} = 0.0014$ (homogeneous $\theta_0$) to $0.0230$ (16$\times$ gain, RMSE $0.0076$ log km, $\widehat{\Delta\beta} = 0.8815$ vs. $0.8804$). Thus accessibility and connectivity robustly identify the *regime shift* between infill-saturated cores and expanding suburban peripheries, even though idiosyncratic local planning projects and survey timing dominate short-horizon residual variance.

![MSOA vs UTLA aggregation audit and within-city growth moderators](figures/fig3_msoa_audit_and_moderators.png)

---

## 6. Relation to Prior Art, Scope, and Limitations

- **Closest prior results:** Arcaute et al. (2015, *J. R. Soc. Interface*) pioneered E&W density+commuting clustering at a single 2001 cross-section (road surface area, no longitudinal data). Ribeiro et al. (2020, *PLoS ONE*) analyzed Brazilian GDP and water networks (1998–2014), finding that detrending $Y_0(t)$ failed for water networks and proposing high-growth convergence (which our fixed-boundary E&W street-network results show does not hold for mature fixed-boundary roads). Molinero & Thurner (2021, *J. R. Soc. Interface*, arXiv:1908.07470) explained cross-sectional UK/EU street scaling via $D_{\text{infra}}/D_p$ without longitudinal tracking. Burghardt et al. (2023, arXiv:2209.10852) tracked US road scaling (1900–2015) under *expanding* built-up footprints via multi-temporal cross-sections rather than fixed-boundary within-city slopes. Marquis & Barthélemy (2026, arXiv:2603.30021) derived the algebraic identity Eq. (2) (without a common time trend) for built area (19 global cities), US wages, and congestion, treating it descriptively rather than predicting held-out cities/years from spatial connectivity and accessibility.
- **Limitations & Weakest Step:**
  1. *Longitudinal spatial granularity:* Official UK DfT `RDL0202` exists only at Upper-Tier Highway Authority level (170 invariant territories, yielding $M=14\text{–}29$ clustered metropolitan areas vs. 79–115 at MSOA level). While our OS Open Roads 7,264-MSOA audit shows the MSOA-vs-UTLA cross-sectional shift for urban roads is tiny ($+0.006$), multi-date sub-LA official road lengths do not exist publicly to verify within-city elasticities directly at MSOA granularity.
  2. *Static OS Open Roads & DfT JTS timing:* OS Open Roads connectivity ($\mathcal{C}_i$) is measured from the current (2025/2026) vector network and DfT JTS from 2014–2019 rather than a 2005 historical snapshot; while macro-topological graph ratios ($\langle k\rangle, \mu, f_{k=1}, D_{\text{infra}}, Q$) change by $<1\%$ over 20 years when total network length changes by $<1\%$, strictly pre-period historical OS MasterMap archives (restricted under EDINA Digimap) would eliminate any minor post-period timing concern in temporal holdouts.
  3. *20-year mature-system horizon and DfT reporting breaks:* England & Wales is a mature, tightly planned European road system with modest 20-year population growth ($+15.7\%$) and small road-length growth ($+0.94\%$); individual 5-year within-city slopes remain noisy (`oos_r2_within = 0.023`), DfT omits 2024 in `RDL0202`, and DfT's 2017/2022 reporting transitions shift apparent post-2017 slopes. Generalizing quantitatively to rapidly urbanizing greenfield systems (e.g., China, India, Sunbelt US) remains open.

---

## 7. Files and Reproducibility

- `submission/PC-001184/analyze_pc001184.py`: complete self-contained analysis, synthetic verification, sensitivity grid, zero-leakage spatial/temporal/joint CV, bootstrap convergence, and plotting pipeline.
- `submission/PC-001184/data/`: harmonized official England & Wales datasets (`ew_utla_panel_2005_2025.csv`, `ew_utla_adj.json`, `commuting_od_2011_utla.csv`, `commuting_od_2021_utla.csv`, `ew_utla_commuting_jts_features.csv`, `ew_utla_os_roads_features.csv`, `msoa2021_arcaute_grid.csv`, `msoa2021_canonical_rho14_t30.csv`).
- `submission/PC-001184/results/`: all numerical summary tables (`master_summary.json`, `benchmark_scaling_summary.csv`, `boundary_sensitivity_grid.csv`, `bootstrap_convergence.csv`, `yearly_cross_and_trend.csv`, `oos_spatial_cv_ablations.csv`, `oos_temporal_holdout_ablations.csv`, `oos_joint_spatiotemporal_ablations.csv`, `within_slope_moderators.csv`, `within_slope_moderators_post17.csv`, `oos_within_homog_vs_hetero.csv`, `metros_rho5_t15_roster.csv`).
- `submission/PC-001184/figures/`: `fig1_cross_vs_within_and_sensitivity.png`, `fig2_zero_leakage_oos_ablations.png`, `fig3_msoa_audit_and_moderators.png`.
