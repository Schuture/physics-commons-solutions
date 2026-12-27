# Sensitivity and Cross-System Predictability of Urban $\text{CO}_2$ Scaling Exponents Across City Boundaries and Fluctuation Models (PC-003864)

## 1. Executive Summary and Exact Claim

We quantify how urban $\text{CO}_2$ scaling exponents $\beta$—defined via the conditional mean $\mathbb{E}[Y \mid N] = \alpha N^\beta$ of annual fossil-fuel $\text{CO}_2$ emissions $Y$ given resident population $N$—depend jointly on city boundary definitions $(d_{\min}, c_{\min}, N_{\min})$ and statistical fluctuation models across **three independent national urban systems** for the **same 2021 indicator** and **two independent global gridded inventories**:

- **England & Wales** (7,264 Middle Layer Super Output Areas [MSOAs], 2021 Census + coarsened 331 Lower Tier Local Authorities [LTLAs]);
- **Metropolitan France** (34,735 Communes, 2020/2021 INSEE Census + coarsened 1,234 EPCIs);
- **Contiguous United States** (3,108 Counties, 2021 Census + ACS county commuting flows);
- **Emissions**: **ODIAC v2024** ($1\,\text{km} \times 1\,\text{km}$, full 12-month 2021 sum) and **GRACED 2021** ($0.1^\circ \times 0.1^\circ$, full 12-month terrestrial sum and four physical sectors: Ground Transport, Residential, Industry, Power).

Across **18,148 primary 3D boundary-cube evaluations** (3,042 cells per indicator, plus 20,193 cells on a $2\times$ finer convergence grid and 3,832 coarsened-granularity cells) fitted under **six scale-invariant statistical fluctuation models** (`LN_OLS`, `LN_free`, `Gauss_d1`, `Gauss_free`, `Gamma_GLM`, `Person_QPM`), we establish four new, checkable results:

1. **Joint Boundary $\times$ Estimator Regime Map & Reconciliation of the $\text{CO}_2$ Scaling Paradox**:
   - Standard log-log OLS (`LN_OLS`, fixed Taylor variance exponent $\delta=2$) is rejected by BIC in favor of non-OLS fluctuation models in **56.4%** of ODIAC 1 km cells and **75.1%** of GRACED Total cells (93.9% for Ground Transport, 91.6% for Residential, 66.2% for Industry, 58.8% for Power). `LN_OLS` and heteroskedastic Log-Normal MLE (`LN_free`, free $\delta$) disagree on the Leitão et al. (2016) $\Delta\mathrm{BIC} \ge 6$ scaling regime in **42.9%** of ODIAC cells and **55.3%** of GRACED Total cells.
   - Across all three countries, apparent **superlinearity ($\beta > 1$)** for total $\text{CO}_2$ is concentrated in **clipped morphological cores ($c_{\min} \ge 0.50$) and low population cutoffs ($N_{\min} \le 10\text{k}$)** (`Z3a`/`Z3b`). In the physically resolved **Functional Metropolitan Zone ($Z_2$: $d_{\min} \ge d_c$, $0.05 \le c_{\min} \le 0.30$, $N_{\min} \ge 50\text{k}$)**, statistically significant superlinearity is absent or rare across both inventories: **0.0%** of cells across *all six* estimators in France (ODIAC and GRACED Total4) and US GRACED Total4; **0.0%** across five estimators and **0.6%** (1/165) in `LN_free` for US ODIAC; and in England & Wales, **2.5%** (`LN_free`, 4/163), **8.6%** (`LN_OLS`), **4.3%** (`Person_QPM`) for GRACED Total4 and **6.7%** (`LN_free`, 11/163), **7.4%** (`LN_OLS`), **8.0%** (`Gamma_GLM`), **10.4%** (`Gauss_free`), **17.2%** (`Gauss_d1`), **0.0%** (`Person_QPM`) for ODIAC 1 km. Overall, $Z_2$ exhibits **linear-to-sublinear total $\text{CO}_2$ scaling** (ODIAC `LN_free` median $\beta = 1.063$ UK, $0.906$ FR, $0.843$ US; GRACED Total4 `LN_free` $0.965$ UK, $0.907$ FR, $0.826$ US; `Person_QPM` $0.910$–$0.964$ UK, $0.885$–$0.891$ FR, $0.791$–$0.810$ US).
   - Sectoral disaggregation reveals the underlying physical dichotomy in $Z_2$: **Ground Transport is robustly sublinear** ($\beta \approx 0.70$–$0.73$ US, $0.75$–$0.79$ FR, $0.93$–$0.98$ UK), **Residential** is linear in France ($1.01$–$1.02$) and the US ($0.97$–$1.02$) but superlinear in the UK ($1.10$–$1.11$ due to compact-district spatial spillover), **Industry** is near-linear ($0.88$–$1.15$), and **Power** is sublinear-to-linear under mean-consistent models ($0.63$–$1.01$) while OLS suffers a $+0.38$ to $+0.81$ heteroskedasticity artifact in $Z_2$.

2. **Two-Term Estimator-Shift Decomposition & Non-Tautological Curvature Test**:
   - Because $\mathbb{E}[\ln Y \mid N] = \ln\mathbb{E}[Y \mid N] - \frac{1}{2}\sigma_{\ln}^2(N)$ and urban $\text{CO}_2$ exhibits Taylor-law heteroskedasticity with $\delta < 2$ ($\sigma_{\ln}^2(N)$ decreases with $N$) plus a shared concave inverted-U per-capita profile across all three countries ($\mathrm{med}\text{ curvature } c_2 = \frac{1}{2}\frac{d^2\ln(Y/N)}{d(\ln N)^2} = -0.035$ for ODIAC), we derive and verify the first-order WLS/Jensen decomposition:
     $$\hat\beta_{\text{OLS}} - \hat\beta_{\text{LN\_free}} \approx \underbrace{-\frac{1}{2}\frac{\mathrm{Cov}(\ln N, \sigma_{\ln}^2(N))}{\mathrm{Var}(\ln N)}}_{\Delta\beta_{\text{Jensen}} > 0 \text{ when } \delta < 2} + \underbrace{\Big[\mathrm{slope}_{\text{unw}}(\tilde y, \ln N) - \mathrm{slope}_{w}(\tilde y, \ln N)\Big]}_{\Delta\beta_{\text{Reweight}} \text{ (concavity } \times w_i = 1/\sigma_{\ln,i}^2\text{)}}, \qquad \tilde y_i = \ln Y_i + \frac{1}{2}\sigma_{\ln,i}^2.$$
   - To avoid any circularity from inserting observed city-by-city residuals into $\Delta\beta_{\text{Reweight}}$, we also replace $\tilde y_i$ by a **smooth quadratic fit** $c_2 z_i^2$ ($z_i = \ln N_i - \overline{\ln N}$), yielding a **non-tautological smooth predictor** $\Delta\beta_{\text{Jensen}} + c_2[\mathrm{slope}_{\text{unw}}(z^2, z) - \mathrm{slope}_w(z^2, z)]$ using zero city-by-city residuals. Across all $n=3{,}042$ cells/indicator, this smooth predictor achieves **$r = 0.977, R^2 = 0.809, \text{RMSE} = 0.033$** on ODIAC 1 km (and $r = 0.944$–$0.969, R^2 = 0.361$–$0.745$ across all five GRACED indicators, with smooth curvature reweighting correlating at $r = 0.755$–$0.941$ with exact WLS reweighting). The full WLS/Jensen check confirms that the omitted joint-MLE variance-score term $\partial\sigma_{\ln}^2/\partial\beta$ is tiny ($R^2 = 1.0000, \text{RMSE} = 0.0004$ on ODIAC; $R^2 = 0.9956$–$1.0000$ on GRACED non-Power sectors; $R^2 = 0.9176$ on Power, where 83.8% of cells hit the $\delta=0.5$ lower bound). Consequently, all six country$\times$inventory cubes obey the ordering $\hat\beta_{\text{LN\_OLS}} > \hat\beta_{\text{Gamma}} \gtrsim \hat\beta_{\text{LN\_free}} \approx \hat\beta_{\text{Gauss\_free}} > \hat\beta_{\text{Person}}$.

3. **Uncertainty Calibration Caution**:
   - Comparing asymptotic Fisher / HC3 standard errors against non-parametric pairs bootstrap and 16-block spatial bootstrap ($B=400$) reveals that while OLS SEs are well-calibrated ($\mathrm{SE}_{\text{blkBoot}}/\mathrm{SE}_{\text{asym}} \approx 0.91$–$1.22$), asymptotic Fisher SEs for `LN_free` and naive quasi-Poisson SEs for `Person_QPM` **underestimate true finite-sample / spatial-block uncertainty by $1.4\times$ to $3.5\times$** (e.g., US functional `LN_free` $\mathrm{SE}_{\text{asym}} = 0.034$ vs $\mathrm{SE}_{\text{blkBoot}} = 0.080$; UK functional `Person_QPM` $\mathrm{SE}_{\text{asym}} = 0.047$ vs $\mathrm{SE}_{\text{blkBoot}} = 0.135$; UK MorphCore `Person_QPM` $0.042$ vs $0.147$).

4. **Structural Predictability Across Urban Systems (and Its Sharp Physical Limits)**:
   - We formulate a **two-parameter matched-weighting physical law** predicting $\beta(d_{\min}, c_{\min}, N_{\min})$ strictly from demographic/geographic boundary observables computed on $N \ge N_{\min}$ (**zero target-country $\text{CO}_2$ data and zero $Y>0$ mask leakage**), combining density allometry $\alpha_\rho^{(w)} = 1 - \beta_A^{(w)}$ and finite-footprint non-residential clipping $\mathrm{clip}^{(w)}(A; A_0) = \mathrm{Cov}_w(\ln N, \ln\frac{A}{A+A_0})/\mathrm{Var}_w(\ln N)$ (with $A_0$ searched over an extended grid $5$–$5{,}000\,\text{km}^2$):
     $$\hat\beta_{\text{struct}}(d_{\min}, c_{\min}, N_{\min}) = 1 + \gamma_{\text{eff}}\,\alpha_\rho^{(w)} + \lambda_{\text{clip}}\,\mathrm{clip}^{(w)}(A; A_0).$$
   - In **strict Leave-One-Country-Out (LOCO)** cross-validation across England & Wales, France, and the US (vs. a naive cross-country constant baseline with $R^2 = -0.22$ to $-0.86$), this law predicts pooled out-of-sample boundary sensitivity for **ODIAC 1 km** (`LN_OLS`: pooled $R^2 = +0.584, r = 0.766, \rho = 0.781, \text{RMSE} = 0.083$, sign accuracy $80.6\%$; held-out country $r = 0.843$ UK, $0.944$ FR, $0.782$ US; demeaned within-country sensitivity $R^2_{\text{within}} = +0.681$ UK, $+0.845$ FR, $+0.612$ US; raw country $R^2_{\text{raw}} = -0.247$ UK, $+0.238$ FR, $+0.551$ US), **GRACED Total4** (`Person_QPM`: pooled $R^2 = +0.557, r = 0.781, \rho = 0.807, \text{RMSE} = 0.060$, sign accuracy $90.1\%$, held-out $r = 0.911$ UK, $0.831$ FR, $0.870$ US), **GRACED Ground Transport** (`Person_QPM`: pooled $R^2 = +0.591, r = 0.787, \rho = 0.798, \text{RMSE} = 0.072$, sign accuracy $94.0\%$, held-out $r = 0.855$ UK, $0.904$ FR, $0.899$ US), and **GRACED Residential** (`LN_OLS`/`LN_free` sign accuracy $92.7$–$93.8\%$). Even a **zero-shot micro-unit transfer** using *only* $\bar\gamma_{\text{micro}}$ from the other two countries (0 city-level parameters) achieves held-out OLS correlations $r = 0.72$–$0.87$ (ODIAC) and $r = 0.73$–$0.94$ (Ground Transport).
   - **Predictability limits**: Cross-system geometric prediction breaks down for **point-source-dominated sectors** (`Industry` `LN_free` LOCO $R^2 = -0.001, r = 0.146$; `Gamma_GLM` $R^2 = -0.056$; `Power` dominated by national electricity-mix siting), fails for US `Residential Person_QPM` ($r = -0.639, R^2_{\text{raw}} = -5.70$), and leaves a $+0.10$ vertical offset in UK ODIAC (causing negative UK raw $R^2_{\text{raw}} = -0.247$ despite high within-country $R^2_{\text{within}} = +0.681$). In simultaneous cross-country + cross-granularity transfer to coarsened UK LTLAs and France EPCIs, GRACED `LN_free` spans $r = 0.317$–$0.883$ ($\text{RMSE} = 0.037$–$0.090$) and ODIAC `LN_OLS` attains $r = 0.575$–$0.587$, whereas **ODIAC `LN_free` fails on UK LTLAs** ($r = -0.052, \text{RMSE} = 0.311$) and is weak on French EPCIs ($r = 0.139$). Across all 18 country$\times$sector pairs, the *amplitude* of OLS boundary range and Jensen bias correlates significantly with elementary-unit emission dispersion $\mathrm{std}(\ln e_{\text{micro}})$ (Spearman $\rho = +0.618, p = 0.0063$ and $\rho = +0.571, p = 0.0134$).

---

## 2. Prior Literature Opened and Novelty

All cited papers below were downloaded and read directly from their PDFs/arXiv sources (with abstract-only or metadata-only items explicitly flagged):

- **Arcaute et al. (2015, *J. R. Soc. Interface*, arXiv:1301.1674)** and **Cottineau et al. (2017, *CEUS*, arXiv:1507.07878)** systematically varied density ($d_{\min}$), commuting ($c_{\min}$), and population ($N_{\min}$) cutoffs in England & Wales and France, demonstrating wide OLS exponent variability across ~5,000 city definitions. Neither paper analyzed $\text{CO}_2$ emissions, neither coupled boundary grids with probabilistic fluctuation-model MLEs/BIC, and neither derived or tested a cross-system predictor of boundary sensitivity.
- **Leitão et al. (2016, *R. Soc. Open Sci.*, arXiv:1604.02872)** and **Altmann (2020, *PLOS ONE*, arXiv:2006.14140)** introduced heteroskedastic Gaussian, Log-Normal, and Person-model MLEs with $\Delta\mathrm{BIC}$ hypothesis tests and spatial-interaction models, but only on fixed pre-aggregated city tables—not across fine-scale $(d_{\min}, c_{\min}, N_{\min})$ boundary cubes.
- **Oliveira, Andrade & Makse (2014, *Sci. Rep.*, arXiv:1401.7720)** reported superlinear US $\text{CO}_2$ scaling ($\beta \approx 1.46$) using City Clustering Algorithm (CCA) morphological cores and OLS, contrasting with near-linear administrative MSA estimates (Fragkias et al. 2013, cited in arXiv:1507.07878 & arXiv:2005.02978).
- Recent studies—**Sotomayor-Gómez & Samaniego (2020, arXiv:2005.02978)** (Chile mobile-phone spectral boundaries), **Alves, Rybski & Ribeiro (2021, arXiv:2111.00827)** (US/Brazil GDP commuting), **Tordoir & van Raan (2022, arXiv:2201.05875)** (Dutch municipal boundaries), **Ribeiro & Netto (2024/2025, arXiv:2404.02642)** (review restating boundary sensitivity and contextual universality as open), **Prieto-Curiel (2025, arXiv:2501.10902)**, **Sutton et al. (2025, arXiv:2509.14258)** (segmented density scaling on 117 fixed E&W MSOA indicators), **Marquis & Barthélemy (2026, arXiv:2603.30021, abstract)** (longitudinal vs cross-sectional), and **Yang et al. (2026, *Urban Informatics*, doi:10.1007/s44498-026-00125-w, metadata/summary)**—do not solve the joint 3D boundary-cube $\times$ fluctuation-model mapping for $\text{CO}_2$ or test cross-system predictability of boundary sensitivity.

**What is new here**: (i) the first joint $(d_{\min}, c_{\min}, N_{\min}) \times 6$-fluctuation-model $\times$ 2-inventory $\times$ 4-sector $\text{CO}_2$ scaling atlas across three national systems; (ii) the first-order two-term WLS/Jensen decomposition plus a non-tautological smooth-curvature test reconciling OLS and heteroskedastic MLEs ($r = 0.944$–$0.977$ smooth; $R^2 = 0.996$–$1.000$ WLS on non-Power); (iii) quantitative identification of non-residential footprint clipping and the shared U-shaped density / inverted-U emission profile explaining why morphological cores and low $N_{\min}$ yield apparent superlinearity; and (iv) strict zero-target-$Y$ leave-one-country-out and cross-granularity prediction tests establishing precisely which components of boundary sensitivity are predictable across systems and where prediction breaks down.

---

## 3. Data Provenance, Zonal Integration, and National Inventory Audit

All elementary spatial units, polygon geometries, spatial adjacency graphs, Census commuting origin–destination matrices, and 2021 $\text{CO}_2$ rasters were ingested directly from official public archives (scripts archived in `submission/PC-003864/ingest/`):

| Urban System | Elementary Units | Total Pop (M) | Total Area ($\text{km}^2$) | Planar Adj. Mean Deg. | Commuting OD Edges (Workers) | ODIAC 1 km 2021 ($\text{Mt CO}_2/\text{yr}$) | GRACED 0.1° 2021 Total4 ($\text{Mt CO}_2/\text{yr}$) | GRACED Shares (Pwr / Ind / Res / Trn) |
|---|---|---:|---:|---:|---|---:|---:|---|
| **England & Wales** | 7,264 MSOAs (`uk_msoa.npz`) | 59.60 | 151,062 | 5.80 | 1,821,636 (15.09M phys / 27.67M all) | 259.5 | 300.1 | 20% / 19% / 29% / 32% |
| **Metropolitan France** | 34,735 Communes (`fr_commune.npz`) | 66.14 | 548,527 | 5.94 | 904,635 (26.38M workers; PLM merged) | 298.0 | 285.7 | 10% / 20% / 29% / 41% |
| **Contiguous US** | 3,108 Counties (`us_county.npz`) | 329.72 | 7,654,957 | 6.01 | 132,279 (138.66M workers) | 4,889.5 | 4,615.3 | 33% / 21% / 12% / 34% |

**Data hygiene & exact integration checks**:
- **ODIAC v2024** (30-arcsec $\approx 1\,\text{km}$ monthly float32 GeoTIFFs via NASA US GHG Center TiTiler API, all 12 months of 2021 summed) is integrated onto exact unit polygons using **$4\times$ sub-pixel rasterization** ($\approx 250\,\text{m}$ sub-pixels in UK and France; $2\times \approx 500\,\text{m}$ in US counties where median area is $1{,}583\,\text{km}^2$), conserving national totals within $0.1$–$0.8\%$ of $1\times$ rasterization and matching official 2021 national territorial fossil $\text{CO}_2$ inventories (UK $\sim 270$–$300$, France $\sim 295$, US $\sim 4{,}800$–$4{,}900\,\text{Mt CO}_2/\text{yr}$). For the contiguous US, all 46 land-overlapping $6^\circ \times 6^\circ$ spatial tiles ($\times 12$ months $= 552$ GeoTIFF fetches) are verified programmatically to cover $3{,}108/3{,}108$ counties with **0** zero-emission counties and **0** skipped land boxes (only strictly verified deep-ocean boxes outside county bounds are omitted).
- **GRACED 2021** ($0.1^\circ$ daily global NetCDF4 via Figshare article `21427437`, all 12 months $\times$ 4 terrestrial sectors converted from $\text{kg C}/\text{h}$ to $\text{t C}/\text{yr}$ via $\times 24/1000$) is integrated via $10\times 10$ ($6\times 6$ US) sub-pixel polygon overlap. National GRACED totals agree with independent ODIAC totals within $4.1\%$ (France), $5.6\%$ (US: $4{,}615.3$ vs $4{,}889.5\,\text{Mt CO}_2/\text{yr}$), and $15.6\%$ (England & Wales).
- **Boundary & coastal zero-value audit**: In England & Wales, $1/7{,}264$ MSOAs (`Isles of Scilly 001`, pop $2{,}053$, lon $-6.30^\circ$, west of the $[-6^\circ, 2^\circ]$ UK ODIAC raster window) has zero ODIAC emission and $206$ coastal MSOAs fall outside GRACED's $0.1^\circ$ land-sea mask; in France, $6$ WWI uninhabited communes have `pop = 0`, $1{,}006$ tiny rural communes have zero ODIAC emission, and $108$ coastal communes have zero GRACED Total4 emission; in the US, $0/3{,}108$ counties have zero population, zero ODIAC, or zero GRACED Total4. All unit-level zeros are absorbed cleanly when aggregated into cities above $N_{\min} \ge 1\text{k}$–$50\text{k}$ (except isolated Power cells where cities lack power plants, giving $n=2{,}938$ vs $3{,}042$ cells).
- **French PLM arrondissements**: Paris (`75101`–`75120`), Lyon (`69381`–`69389`), and Marseille (`13201`–`13216`) in INSEE `base-flux-mobilite-domicile-lieu-travail-2020.csv` were remapped to city codes `75056`, `69123`, `13055` prior to aggregation (retaining 1.86M Paris inbound commuters).
- **US Connecticut 2021 harmony**: Used Census `co-est2021-alldata.csv` (legacy 8 CT counties `09001`–`09015`) matching 2021 Gazetteer, 2021 TIGER polygons, and ACS commuting flows.
- **UK 2021 lockdown WFH control**: Primary commuting matrix uses physical UK workplace commuters (`Place of work indicator == 3`, 15.09M workers) with denominator equal to physical commuters; sensitivity against including work-from-home workers (`ind in (1, 3)`, 27.67M) is explicitly quantified in Section 7.
- **Coarsened granularity systems** (built directly by exact aggregation of elementary units, adjacency, and commuting): **UK LTLAs** ($U=331$, median area $230.1\,\text{km}^2$) and **France EPCIs** ($U=1{,}234$, median area $372.2\,\text{km}^2$).

---

## 4. City Delineation Algorithm and Statistical Fluctuation Models

### 4.1 Arcaute–Cottineau 3D Boundary Delineation Cube
Following Arcaute et al. (2015) and Cottineau et al. (2017):
1. **Density percolation cores ($d_{\min}$)**: Retain elementary units with $\rho_u = N_u / A_u \ge d_{\min}$ and extract connected components $C_1, \dots, C_K$ of the spatial adjacency graph. Each national system exhibits a sharp percolation transition $d_c$ where the giant component fractures below $35\%$ of national population: **$d_c \approx 125\,\text{km}^{-2}$** in UK MSOAs ($70.5\% \to 33.3\%$ between $d=100$ and $150$), **$d_c \approx 40\,\text{km}^{-2}$** in France Communes ($88.6\% \to 29.9\%$ between $d=25$ and $50$), and **$d_c \approx 35\,\text{km}^{-2}$** in US Counties ($44.8\% \to 30.8\%$ between $d=25$ and $40$).
2. **Functional commuting attachment ($c_{\min}$)**: For each non-core unit $v$, compute the share $f_{v \to C_k} = \sum_{u \in C_k} W_{v \to u} / W_v^{\text{tot}}$ of resident commuters working in core $C_k$; attach $v$ to $k^*(v) = \arg\max_k f_{v \to C_k}$ if $f_{v \to C_{k^*}} \ge c_{\min}$. Setting $c_{\min} = 1.00$ yields pure morphological cores. We also test strictly contiguous OMB-style attachment (`contiguous_commuting=True`).
3. **Minimum population cutoff ($N_{\min}$)**: Retain cities with $N_k \ge N_{\min}$ and $Y_k > 0$, requiring $M \ge 20$ cities (checked for $M_{\min} \in \{20, 30, 40, 60\}$).
4. **Primary 3D Grid**: 14 density thresholds in UK ($25$–$4000\,\text{km}^{-2}$) and France ($15$–$3000\,\text{km}^{-2}$), 15 in US ($5$–$1000\,\text{km}^{-2}$), $\times$ 11 commuting thresholds $c_{\min} \in \{0.01, 0.03, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.70, 1.00\}$ $\times$ 7 population cutoffs $N_{\min} \in \{1\text{k}, 5\text{k}, 10\text{k}, 20\text{k}, 50\text{k}, 100\text{k}, 200\text{k}\}$, giving $931$ (UK), $986$ (FR), and $1{,}125$ (US) valid cells ($3{,}042$ cells/indicator; $18{,}148$ total primary fits).

### 4.2 Six Scale-Invariant Fluctuation Models & Synthetic Validation
All models parameterize the conditional mean $\mu(N_i) = \mathbb{E}[Y_i \mid N_i] = \alpha N_i^\beta$ and variance $\mathrm{Var}(Y_i \mid N_i) = \gamma \mu_i^\delta$ (`scaling_models.py`):

1. **`LN_OLS` (Log-Normal, fixed $\delta = 2$)**: $Y_i \sim \mathrm{LogNormal}(\ln\alpha + \beta\ln N_i - \frac{1}{2}\sigma^2, \sigma^2)$, $k=3$. Exact MLE of $\beta$ equals OLS of $\ln Y$ on $\ln N$; exact density Jacobian $-\sum\ln Y_i$ makes BIC strictly comparable to Gaussian and Gamma models.
2. **`LN_free` (Leitão et al. 2016 Heteroskedastic Log-Normal, free $\delta \in [0.5, 3.0]$)**: $\sigma_{\ln}^2(N_i) = \ln(1 + \gamma \mu_i^{\delta-2})$, $\mu_{\ln}(N_i) = \ln\mu_i - \frac{1}{2}\sigma_{\ln}^2(N_i)$, $k=4$, maximized via exact analytical gradients (`L-BFGS-B`) with exact Fisher Information SE. *Boundary-hit audit*: across ODIAC, GRACED Total4, Ground Transport, Residential, and Industry, only **0.6%–4.3%** of cells hit the $\delta = 0.5$ lower bound; by contrast, **83.8%** of `graced_Power` cells hit $\delta = 0.5$ (reflecting extreme discrete power-plant variance where unconstrained $\delta < 0.5$, so `Power` `LN_free` fits should be interpreted as boundary-constrained).
3. **`Gauss_d1` (Gaussian, fixed $\delta = 1$)**: $Y_i \sim \mathcal{N}(\mu_i, \gamma \mu_i)$, $k=3$ (additive independent-unit CLT scaling).
4. **`Gauss_free` (Gaussian, free $\delta \in [1.0, 2.0]$)**: $Y_i \sim \mathcal{N}(\mu_i, \gamma \mu_i^\delta)$, $k=4$, profiled analytically over $\gamma$ with exact analytical gradients and Fisher Information SE. (Following Leitão et al. 2016, `Gauss_free` restricts $\delta$ to the physical $[1.0, 2.0]$ interval—narrower than `LN_free`'s $[0.5, 3.0]$—to keep Gaussian variance strictly between additive-CLT and multiplicative scaling.)
5. **`Gamma_GLM` (Gamma Log-Link MLE, $\delta = 2$)**: $Y_i \sim \mathrm{Gamma}(\phi, \mu_i/\phi)$, $k=3$, solved to machine precision via damped Newton-Raphson. Directly models $\ln\mathbb{E}[Y\mid N]$ with equal relative city weights and zero log-space Jensen bias.
6. **`Person_QPM` (Scale-Invariant Overdispersed Person / Quasi-Poisson Log-Link)**: Solves Leitão et al.'s individual-allocation score equation $\sum_i (Y_i - \alpha N_i^\beta)\ln N_i = 0$ (unique global root via Brent's method, weighting cities by emission mass $\mu_i \propto N_i^\beta$), paired with scale-invariant quasi-Poisson dispersion $\hat\phi_{\text{QP}}$, HC sandwich SE, and quasi-BIC $\Delta\mathrm{BIC}_{\text{QP}} = (D_{\beta=1} - D_{\hat\beta})/\hat\phi_{\text{QP}} - \ln M$.

Following Leitão et al. (2016), we classify each cell via $\Delta\mathrm{BIC} = \mathrm{BIC}_{\beta=1} - \mathrm{BIC}_{\hat\beta}$: **linear** ($\Delta\mathrm{BIC} < 0$), **inconclusive** ($0 \le \Delta\mathrm{BIC} < 6$), **superlinear** ($\Delta\mathrm{BIC} \ge 6, \hat\beta > 1$), or **sublinear** ($\Delta\mathrm{BIC} \ge 6, \hat\beta < 1$).

**Verification (`scaling_models.py`)**:
- **Analytical gradient verification** vs central finite differences: max relative error $8.67\times 10^{-10}$ (`LN_free`) and $1.92\times 10^{-10}$ (`Gauss_free`).
- **Exact unit invariance** ($Y \to 3666.67\,Y$): $|\Delta\hat\beta| < 10^{-8}$ and $|\Delta(\Delta\mathrm{BIC})| < 10^{-10}$ across all 6 models.
- **Synthetic ground-truth recovery** ($M=300$ Zipf-distributed cities, 30 trials):
  - True $\beta=1.00, \delta=1.35$: `LN_OLS` biased to $1.0132$ (empirical bias $+0.0132$ vs exact analytical Jensen prediction $+0.0120$), while `LN_free` $=0.9997$ ($\hat\delta=1.33$), `Gauss_free` $=1.0001$, `Gamma_GLM` $=1.0014$, `Person_QPM` $=0.9993$.
  - True $\beta=0.92, \delta=1.40$: `LN_OLS` biased to $0.9402$ (bias $+0.0202$ vs Jensen prediction $+0.0230$), while `LN_free` $=0.9189$ ($\hat\delta=1.38$), `Gamma_GLM` $=0.9175$, `Gauss_free` $=0.9196$, `Person_QPM` $=0.9208$.
  - True $\beta=1.12, \delta=2.00$: all five models recover $\beta=1.11$–$1.12$ with zero Jensen bias ($+0.0000$).

---

## 5. Empirical Atlas: Statistically Robust vs. Regime-Flipping Regions

![Figure 1: Boundary phase maps](figures/fig1_boundary_phase_maps.png)

### 5.1 Full 3D Cube Summary Across All Six Estimators

Table 1 summarizes median $\hat\beta$, interquartile range (IQR), BIC regime shares, and BIC-winning continuous model across the entire 3D $(d_{\min}, c_{\min}, N_{\min})$ cube for ODIAC 1 km and GRACED Total4:

| System (Cells) | Indicator | `LN_OLS` Med [IQR] (sub/lin/sup) | `LN_free` Med [IQR] (sub/lin/sup) | `Gauss_free` Med [IQR] | `Gamma_GLM` Med [IQR] | `Person_QPM` Med [IQR] (sub/sup) | Med $\hat\delta_{\text{LN}}$ | Best BIC Share (`LN_free` / `LN_OLS` / other) |
|---|---|---:|---:|---:|---:|---:|---:|---|
| **UK MSOA** (931) | ODIAC 1 km | 1.211 [1.132–1.281] (0/28/58%) | 1.154 [1.067–1.262] (0/35/52%) | 1.122 [1.006–1.341] | 1.149 [1.029–1.267] | 0.994 [0.917–1.041] (0/2%) | 1.84 | 33.8% / 66.2% / 0.0% |
| **UK MSOA** (931) | GRACED Tot | 1.167 [1.069–1.236] (0/36/47%) | 1.019 [0.970–1.078] (3/56/20%) | 1.033 [0.968–1.089] | 1.073 [0.984–1.139] | 0.992 [0.959–1.059] (0/24%) | 1.14 | 89.2% / 6.3% / 4.5% |
| **FR Commune** (986) | ODIAC 1 km | 1.020 [0.954–1.115] (1/50/34%) | 0.956 [0.917–1.020] (14/43/11%) | 0.980 [0.926–1.074] | 0.999 [0.936–1.095] | 0.918 [0.896–0.960] (72/0%) | 1.64 | 58.5% / 26.5% / 15.0% |
| **FR Commune** (986) | GRACED Tot | 1.048 [0.952–1.122] (0/55/23%) | 0.962 [0.918–1.036] (5/61/6%) | 0.978 [0.919–1.054] | 0.986 [0.927–1.058] | 0.922 [0.898–0.971] (42/4%) | 1.53 | 58.5% / 24.8% / 16.6% |
| **US County** (1,125) | ODIAC 1 km | 0.973 [0.926–1.027] (0/80/3%) | 0.902 [0.855–0.935] (14/55/0%) | 0.908 [0.850–0.940] | 0.922 [0.866–0.988] | 0.859 [0.786–0.936] (66/3%) | 1.66 | 50.0% / 40.0% / 10.0% |
| **US County** (1,125) | GRACED Tot | 0.931 [0.887–0.994] (17/51/1%) | 0.877 [0.830–0.924] (41/27/1%) | 0.895 [0.835–0.932] | 0.895 [0.848–0.953] | 0.869 [0.804–0.923] (62/0%) | 1.62 | 58.0% / 40.2% / 1.9% |

Notice two immediate structural facts:
- **Independent inventory agreement**: In France and the US, median `LN_free` and `Person_QPM` agree between 1 km ODIAC and $0.1^\circ$ GRACED Total4 to within **$0.004$–$0.026$** (FR `LN_free` $0.956$ vs $0.962$, `Person_QPM` $0.918$ vs $0.922$; US `LN_free` $0.902$ vs $0.877$, `Person_QPM` $0.859$ vs $0.869$). Only UK shows a large inventory offset (`LN_free` $1.154$ ODIAC vs $1.019$ GRACED), which reflects UK's nightlight-weighted ODIAC distribution and major northern/Midlands industrial-power corridors (at `UK_MSOA d=300, c=0.15`, East Midlands–Yorkshire reaches $2.66\,\text{t C/cap}$, North East $1.79$, and North West $1.39$, versus $0.54\,\text{t C/cap}$ in London).
- **Widespread OLS rejection**: Across all 3,042 cells, non-OLS models (`LN_free`, `Gamma_GLM`, `Gauss_free`, or `Gauss_d1`) beat `LN_OLS` on BIC in **56.4%** (ODIAC), **75.1%** (GRACED Total4), **93.9%** (Ground Transport), **91.6%** (Residential), **66.2%** (Industry), and **58.8%** (Power) of cells, with strong evidence ($\Delta\mathrm{BIC}_{\text{hetero}} \ge 6$) for $\delta \neq 2$ in **27.9%–52.8%** of total-$\text{CO}_2$ cells.

### 5.2 Boundary Zones: Where Classification Is Robust vs. Regime-Flipping

Partitioning the 3D threshold cube into physically defined zones exposes *exactly* where urban $\text{CO}_2$ scaling flips regime (`regime_zones_summary.csv`):
- **$Z_1$ (Sub-Percolation, $d_{\min} < d_c$)**: A giant national cluster fuses distinct metropolitan areas ($N_{\max}/\sum N > 30\%$).
- **$Z_2$ (Functional Metropolitan Zone, $d_{\min} \ge d_c$, $0.05 \le c_{\min} \le 0.30$, $N_{\min} \ge 50\text{k}$)**: Encompasses OECD Functional Urban Areas ($c=0.15$) and US OMB Metropolitan Statistical Areas ($c=0.25$).
- **$Z_{3a}$ (Morphological Cores Only, $d_{\min} \ge d_c$, $c_{\min} \ge 0.50$, $N_{\min} \ge 50\text{k}$)**: Strips suburban commuter rings (analogous to CCA / built-up cores).
- **$Z_{3b}$ (Small-Town Inclusion, $d_{\min} \ge d_c$, $N_{\min} \le 10\text{k}$)**: Includes small residential cores of 1,000–10,000 people.

| Indicator | System | Zone | $n$ | `LN_OLS` Med (sub/lin/sup) | `LN_free` Med (sub/lin/sup) | `Person_QPM` Med (sub/sup) | OLS$\neq$LNf Flip |
|---|---|---|---:|---:|---:|---:|---:|
| **ODIAC 1 km** | UK | $Z_2$ Functional | 163 | 1.099 (0/76/7%) | 1.063 (0/75/7%) | 0.910 (0/0%) | 19% |
| **ODIAC 1 km** | UK | $Z_{3a}$ MorphCore | 90 | 1.184 (0/30/44%) | 1.176 (0/33/46%) | 1.021 (0/0%) | 16% |
| **ODIAC 1 km** | UK | $Z_{3b}$ Low $N_{\min}$ | 363 | **1.288 (0/0/100%)** | 1.226 (0/3/91%) | 1.016 (0/6%) | 9% |
| **ODIAC 1 km** | FR | $Z_2$ Functional | 180 | 0.944 (1/76/0%) | 0.906 (29/29/0%) | 0.885 (88/0%) | 61% |
| **ODIAC 1 km** | FR | $Z_{3b}$ Low $N_{\min}$ | 396 | **1.123 (0/12/78%)** | 1.019 (4/42/28%) | 0.931 (73/0%) | 66% |
| **ODIAC 1 km** | US | $Z_2$ Functional | 165 | 0.915 (1/67/0%) | 0.843 (30/37/1%) | 0.791 (90/0%) | 55% |
| **ODIAC 1 km** | US | $Z_{3a}$ MorphCore | 99 | 0.931 (0/78/0%) | 0.895 (7/45/0%) | 0.875 (77/0%) | 44% |
| **ODIAC 1 km** | US | $Z_{3b}$ Low $N_{\min}$ | 363 | 1.048 (0/69/9%) | 0.914 (14/65/0%) | 0.814 (88/0%) | 56% |
| **GRACED Tot** | UK | $Z_2$ Functional | 163 | 1.056 (0/77/9%) | 0.965 (8/62/2%) | 0.964 (0/4%) | 55% |
| **GRACED Tot** | FR | $Z_2$ Functional | 180 | 0.935 (0/91/0%) | 0.907 (0/61/0%) | 0.891 (41/0%) | 35% |
| **GRACED Tot** | US | $Z_2$ Functional | 165 | 0.887 (13/30/0%) | 0.826 (55/16/0%) | 0.810 (85/0%) | 55% |
| **Ground Transp.** | UK | $Z_2$ Functional | 163 | 0.980 (0/83/2%) | 0.931 (31/38/0%) | 0.929 (63/0%) | 66% |
| **Ground Transp.** | FR | $Z_2$ Functional | 180 | 0.790 (62/16/0%) | 0.764 (62/2/0%) | 0.755 (100/0%) | 39% |
| **Ground Transp.** | US | $Z_2$ Functional | 165 | **0.711 (92/3/0%)** | **0.703 (95/3/0%)** | **0.727 (94/0%)** | **2%** |
| **Residential** | FR | $Z_2$ Functional | 180 | 1.008 (0/91/1%) | 1.010 (0/98/0%) | 1.021 (0/2%) | 8% |
| **Residential** | US | $Z_2$ Functional | 165 | 1.021 (0/92/0%) | 1.017 (0/95/0%) | 0.967 (0/0%) | 12% |

![Figure 3: Sectoral and estimator hierarchy in Z2](figures/fig3_sectoral_and_estimators.png)

**Exact robustness rules answered**:
1. **Robustly sublinear regimes ($\Delta\mathrm{BIC} \ge 6, \beta < 1$ across all models)**: US Ground Transport in $Z_2$ (92–95% of cells across all 6 estimators, $\beta \approx 0.70$–$0.73$, only 2% OLS-vs-LNf flip), France Ground Transport in $Z_2$ ($0.75$–$0.79$, 62–100% sublinear), and France/US Total $\text{CO}_2$ under individual-weighted `Person_QPM` in $Z_2$ (88–90% sublinear in ODIAC, 41–85% in GRACED).
2. **Robustly linear regimes ($\Delta\mathrm{BIC} < 0$)**: France and US Residential $\text{CO}_2$ in $Z_2$ (91–98% linear across continuous models), Industry in $Z_2$ under heteroskedastic/mean models (63–94% linear across all three countries), and UK Total $\text{CO}_2$ in $Z_2$ (62–87% linear).
3. **Regime-flipping boundary transitions**:
   - Lowering $N_{\min}$ below $50\text{k}$ into $Z_{3b}$ flips France ODIAC OLS from **0% to 78% superlinear** (and US ODIAC OLS median from $0.915$ to $1.048$, 0% to 9% superlinear; France Ground Transport at $d=500, c=0.15$ flips from significant sublinear $\beta=0.797$ at $N_{\min}=100\text{k}$ to significant superlinear $\beta=1.136$ at $N_{\min}=5\text{k}$, while `LN_free` stays $0.76$–$0.85$).
   - Raising $c_{\min}$ from functional ($0.10$–$0.20$) to morphological cores ($0.50$–$1.00$) shifts $\hat\beta$ upward across all three countries (e.g., UK ODIAC $Z_2 \to Z_{3a}$ median $1.099 \to 1.184$; US ODIAC `LN_free` $0.843 \to 0.895$; France Ground Transport $0.83 \to 1.11$) because commuter rings emit much more $\text{CO}_2$ per capita than dense cores ($Z_2$ median `ring_core_e_ratio`: **$4.76\times$ UK, $2.42\times$ FR, $2.02\times$ US** in ODIAC; **$3.18\times, 2.96\times, 2.40\times$** in GRACED Total4; **$4.09\times, 6.31\times, 3.28\times$** in Ground Transport) and are disproportionately excluded from small towns.

---

## 6. Three-Mechanism Physical Theory & Cross-System Predictability

### 6.1 Mechanism 1: Two-Term Estimator-Shift Decomposition & Non-Tautological Curvature Test

![Figure 2: Estimator shift decomposition and shared inverted-U profile](figures/fig2_jensen_and_inverted_u.png)

When $\mathbb{E}[Y \mid N] = \alpha N^\beta$ and $\mathrm{Var}(Y \mid N) = \gamma \mu^\delta$ with $\delta < 2$, log-variance $\sigma_{\ln}^2(N) = \ln(1 + \gamma \mu^{\delta-2})$ decreases with $N$. Because $\mathbb{E}[\ln Y \mid N] = \ln\alpha + \beta\ln N - \frac{1}{2}\sigma_{\ln}^2(N)$, setting $\tilde y_i = \ln Y_i + \frac{1}{2}\sigma_{\ln}^2(N_i)$ yields the first-order WLS/Jensen decomposition linking OLS to inverse-variance weighted `LN_free` MLE ($w_i = 1/\sigma_{\ln,i}^2$):
$$\hat\beta_{\text{OLS}} - \hat\beta_{\text{LN\_free}} \approx \underbrace{-\frac{1}{2}\frac{\mathrm{Cov}(\ln N, \sigma_{\ln}^2)}{\mathrm{Var}(\ln N)}}_{\Delta\beta_{\text{Jensen}} > 0 \text{ for } \delta < 2} + \underbrace{\Big[\mathrm{slope}_{\text{unw}}(\tilde y, \ln N) - \mathrm{slope}_w(\tilde y, \ln N)\Big]}_{\Delta\beta_{\text{Reweight}} > 0 \text{ when } \ln(Y/N) \text{ is concave}}.$$
Because $\Delta\beta_{\text{Reweight}}$ uses the observed $\tilde y_i$, the full WLS/Jensen comparison is a *diagnostic of the first-order score balance*—specifically measuring how small the omitted joint-MLE variance-score term $\propto (\delta - 2)\sum \frac{\partial \ln \mathcal{L}}{\partial \sigma_{\ln,i}^2}\frac{\partial \sigma_{\ln,i}^2}{\partial \beta}$ is—rather than a residual-free prediction. To construct a **strictly non-tautological physical test** using zero city-by-city residuals, we fit only a global scalar quadratic curvature $c_2 = \frac{1}{2}\frac{d^2\ln(Y/N)}{d(\ln N)^2}$ across $z_i = \ln N_i - \overline{\ln N}$ and predict the reweighting term purely from smooth concavity: $\Delta\beta_{\text{Curv}} = c_2[\mathrm{slope}_{\text{unw}}(z^2, z) - \mathrm{slope}_w(z^2, z)]$.

Table 2 verifies both the non-tautological smooth predictor ($\Delta\beta_{\text{Jensen}} + \Delta\beta_{\text{Curv}}$) and the full first-order WLS/Jensen score balance across all 18,148 empirical boundary cells (`estimator_shift_summary.csv`):

| Indicator | Cells ($n$) | $\delta=0.5$ Cap Hit | Med. Emp. Shift | Med. Curv. $c_2$ | Jensen-Only $r$ (RMSE) | **Smooth Non-Taut. $r$ ($R^2$, RMSE, $r_{\text{rw}}$)** | Full WLS Balance $r$ ($R^2$, RMSE) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **ODIAC 1 km Total** | 3,042 | 1.4% | $+0.0438$ | $-0.0347$ | $0.900$ ($0.0501$) | **$0.977$ ($R^2=0.809$, $0.0328$, $0.941$)** | $1.0000$ ($1.0000$, $0.0004$) |
| **GRACED Total4** | 3,042 | 4.3% | $+0.0674$ | $-0.0258$ | $0.821$ ($0.0506$) | **$0.958$ ($R^2=0.472$, $0.0603$, $0.820$)** | $0.9980$ ($0.9959$, $0.0053$) |
| **GRACED Ground Transp.** | 3,042 | 0.6% | $+0.0388$ | $-0.0187$ | $0.843$ ($0.0575$) | **$0.969$ ($R^2=0.594$, $0.0587$, $0.872$)** | $0.9979$ ($0.9956$, $0.0061$) |
| **GRACED Residential** | 3,042 | 2.8% | $+0.0284$ | $-0.0143$ | $0.720$ ($0.0488$) | **$0.959$ ($R^2=0.361$, $0.0505$, $0.798$)** | $0.9981$ ($0.9961$, $0.0040$) |
| **GRACED Industry** | 3,042 | 4.3% | $+0.0787$ | $-0.0303$ | $0.903$ ($0.0505$) | **$0.945$ ($R^2=0.745$, $0.0581$, $0.755$)** | $1.0000$ ($1.0000$, $0.0008$) |
| **GRACED Power** | 2,938 | **83.8%** | $+0.5451$ | $-0.0225$ | $0.898$ ($0.1161$) | **$0.944$ ($R^2=0.678$, $0.1493$, $0.867$)** | $0.9887$ ($0.9176$, $0.0755$) |

**Concrete empirical illustration** (Fig. 2B, US Counties $d=100, c=0.15$): At $N \in [100\text{k}, 300\text{k})$ ($n=27$), mean per-capita ODIAC $\text{CO}_2$ is $8.19\,\text{t C/cap}$ vs median $3.59\,\text{t C/cap}$ (mean/median $= 2.28$, $\mathrm{std}(\ln e) = 0.97$); at $N \ge 3\text{M}$ ($n=17$), mean is $3.13$ vs median $3.15$ (mean/median $= 0.99$, $\mathrm{std}(\ln e) = 0.40$). Thus conditional-mean per-capita emissions fall by **$2.62\times$** (strongly sublinear), while geometric-mean medians stay nearly flat ($3.59 \to 3.83 \to 3.15$), pulling OLS toward linearity or superlinearity.

### 6.2 Mechanism 2 & 3: Shared Inverted-U Profile, Density Allometry, and Non-Residential Footprint Clipping

Elementary-unit micro-elasticities $\gamma_{\text{micro}} = \frac{\mathrm{Cov}_N(\ln\rho_u, \ln(y_u/n_u))}{\mathrm{Var}_N(\ln\rho_u)}$ are remarkably consistent across countries:
- **GRACED Total4**: $-0.288$ (UK), $-0.295$ (FR), $-0.273$ (US);
- **GRACED Ground Transport**: $-0.444$ (UK), $-0.564$ (FR), $-0.555$ (US);
- **ODIAC 1 km**: $-0.380$ (UK), $-0.251$ (FR), $-0.162$ (US) (urban $\rho \ge 300$: $-0.410$, $-0.303$, $-0.295$).

Yet despite $\gamma_{\text{micro}} < 0$ everywhere, per-capita emissions follow a shared **inverted-U profile** peaking around $N^* \approx 50\text{k}$–$200\text{k}$ in all three countries (Fig. 2B) for two physical reasons:
1. **U-shaped city density $\bar\rho(N)$**: Evaluated on benchmark functional slices (`d=500, c=0.15` for UK/FR; `d=100, c=0.15` for US), small isolated cores ($N \in [1\text{k}, 10\text{k})$) fail to attach low-density commuter rings and remain dense; mid-sized hubs ($[30\text{k}, 100\text{k})$ or $[100\text{k}, 300\text{k})$) attach wide suburban rings, dropping median $\bar\rho$ sharply (**UK** $1{,}142 \to 336 \to 884\,\text{km}^{-2}$ for $[1\text{k},10\text{k}) \to [100\text{k},300\text{k}) \to {\ge}1\text{M}$; **FR** $560 \to 118 \to 359\,\text{km}^{-2}$ for $[1\text{k},10\text{k}) \to [30\text{k},100\text{k}) \to {\ge}1\text{M}$; **US** $396$ [$n=3$; $121$ in $[10\text{k},30\text{k})$] $\to 52 \to 137\,\text{km}^{-2}$ for $[1\text{k},10\text{k}) \to [100\text{k},300\text{k}) \to {\ge}1\text{M}$); megacities ($>1\text{M}$) densify internally ($\beta_A < 1$, $\alpha_\rho = 1 - \beta_A > 0$), pulling per-capita $\text{CO}_2$ downward.
2. **Spatial functional segregation / non-residential footprint clipping**: Industrial estates, highway corridors, and logistics zones have low residential density and sit $5$–$10\,\text{km}$ outside dense residential cores. Directly verifying on UK LTLAs (`UK_LTLA`, raw enclave borough vs functional `d=500, c=0.15` cluster): **Exeter** jumps from $47.0\,\text{km}^2$ ($e_{\text{OD}}=0.364$, $e_{\text{Trn}}=0.119\,\text{t C/cap}$) to Greater Exeter ($2{,}448\,\text{km}^2$, $e_{\text{OD}}=0.538$, $e_{\text{Trn}}=0.527$), and **Norwich** jumps from $39.0\,\text{km}^2$ ($e_{\text{OD}}=0.364$, $e_{\text{Trn}}=0.173$) to Greater Norwich ($1{,}498\,\text{km}^2$, $e_{\text{OD}}=0.630$, $e_{\text{Trn}}=0.454$), compared to **Greater London** (33 boroughs: $1{,}572\,\text{km}^2$, $e_{\text{OD}}=0.421$, $e_{\text{Trn}}=0.217$; or `UK_MSOA d=300, c=0.15`: $10{,}180\,\text{km}^2$, $e_{\text{OD}}=0.542$, $e_{\text{Trn}}=0.322$). Modeling finite-footprint emission capture as $\psi(A) = (A/(A+A_0))^{\lambda_{\text{clip}}}$ yields our closed-form two-parameter **matched-weighting structural law**:
$$\hat\beta(d_{\min}, c_{\min}, N_{\min}; w) = 1 + \gamma_{\text{eff}}\,\alpha_\rho^{(w)} + \lambda_{\text{clip}}\,\frac{\mathrm{Cov}_w\!\left(\ln N,\, \ln\frac{A}{A + A_0}\right)}{\mathrm{Var}_w(\ln N)},$$
where **all geometric covariates** ($\alpha_\rho^{(w)}$, $\mathrm{clip}^{(w)}$) are computed strictly over cities with $N \ge N_{\min}$ (**zero $Y > 0$ mask leakage**), with $w_i = 1$ (unweighted) for `LN_OLS`/`Gamma_GLM`, $w_i \propto \sqrt{N_i}$ for heteroskedastic `LN_free`, and $w_i \propto N_i$ (mass-weighted) for `Person_QPM`. Matching predictor weights to estimator weights is theoretically required and increases `Person_QPM` LOCO $R^2$ from negative (mismatched) to **$+0.557$/$+0.591$** on GRACED Total4 and Ground Transport.

### 6.3 Strict Out-of-Sample Cross-System & Cross-Granularity Prediction Tests

![Figure 4: Strict LOCO cross-system prediction](figures/fig4_cross_system_prediction.png)

Table 3 reports strict **Leave-One-Country-Out (LOCO)** performance (parameters $(\gamma_{\text{eff}}, \lambda_{\text{clip}}, A_0)$ fit solely on the other two countries with equal country weight over an extended grid $A_0 \in \{5, 10, 20, 40, 80, 150, 300, 600, 1200, 2500, 5000\}\,\text{km}^2$; **zero target-country $\text{CO}_2$ data or $Y>0$ masks used**; full per-country metrics in `loco_per_country.csv`):

| Indicator | Estimator | Const. $R^2$ (RMSE) | 1p Dens. $R^2$ | **2p Matched LOCO $R^2$ ($r$, $\rho$, RMSE, Sign)** | Held-Out $r$ (UK / FR / US) | Held-Out $R^2_{\text{raw}}$ (UK / FR / US) | Held-Out $R^2_{\text{within}}$ (UK / FR / US) |
|---|---|---:|---:|---|---:|---:|---:|
| **ODIAC 1 km** | `LN_OLS` | $-0.665$ ($0.167$) | $-0.077$ | **$+0.584$ ($0.766, 0.781, 0.083, 80.6\%$)** | **$0.843$ / $0.944$ / $0.782$** | $-0.247$ / $+0.238$ / $+0.551$ | **$+0.681$ / $+0.845$ / $+0.612$** |
| **ODIAC 1 km** | `Gamma_GLM` | $-0.431$ ($0.181$) | $+0.292$ | **$+0.560$ ($0.749, 0.755, 0.100, 84.1\%$)** | $0.687$ / $0.885$ / $0.619$ | $+0.302$ / $+0.524$ / $+0.228$ | $+0.467$ / $+0.630$ / $+0.376$ |
| **ODIAC 1 km** | `LN_free` | $-0.652$ ($0.191$) | $+0.024$ | $+0.314$ ($0.569, 0.601, 0.123, 74.2\%$) | $0.607$ / $0.689$ / $0.294$ | $-0.446$ / $-0.669$ / $-0.185$ | $+0.367$ / $+0.155$ / $-0.090$ |
| **ODIAC 1 km** | `Person_QPM` | $-0.224$ ($0.107$) | $+0.224$ | $+0.347$ ($0.590, 0.620, 0.078, 83.0\%$) | $0.526$ / $0.704$ / $0.763$ | $+0.166$ / $-0.469$ / $+0.282$ | $+0.196$ / $+0.119$ / $+0.418$ |
| **GRACED Tot** | `LN_OLS` | $-0.565$ ($0.163$) | $+0.133$ | **$+0.533$ ($0.739, 0.805, 0.089, 84.4\%$)** | $0.598$ / $0.681$ / $0.907$ | $-0.044$ / $+0.408$ / $-0.060$ | $+0.217$ / $+0.425$ / $+0.781$ |
| **GRACED Tot** | `Person_QPM` | $-0.462$ ($0.110$) | $+0.071$ | **$+0.557$ ($0.781, 0.807, 0.060, 90.1\%$)** | **$0.911$ / $0.831$ / $0.870$** | $-0.065$ / $+0.577$ / $+0.290$ | $+0.022$ / $+0.688$ / $+0.602$ |
| **Ground Transp.** | `LN_OLS` | $-0.719$ ($0.215$) | $+0.523$ | $+0.440$ ($0.678, 0.688, 0.122, 77.4\%$) | $0.766$ / $0.861$ / $0.935$ | $-0.994$ / $+0.717$ / $-2.072$ | $+0.104$ / $+0.717$ / $+0.871$ |
| **Ground Transp.** | `Person_QPM` | $-0.574$ ($0.142$) | $+0.342$ | **$+0.591$ ($0.787, 0.798, 0.072, 94.0\%$)** | **$0.855$ / $0.904$ / $0.899$** | $-2.009$ / $+0.725$ / $+0.533$ | $-1.443$ / $+0.817$ / $+0.779$ |
| **Residential** | `LN_OLS` | $-0.522$ ($0.119$) | $-1.292$ | $+0.434$ ($0.660, 0.696, 0.073, 93.8\%$) | $0.352$ / $0.649$ / $0.611$ | $-0.304$ / $+0.341$ / $-0.810$ | $+0.026$ / $+0.414$ / $-0.075$ |
| **Residential** | `LN_free` | $-0.506$ ($0.074$) | $-0.982$ | $+0.331$ ($0.581, 0.611, 0.049, 92.7\%$) | $0.333$ / $0.413$ / $0.178$ | $-0.612$ / $+0.149$ / $-1.804$ | $-0.362$ / $+0.170$ / $-0.797$ |
| **Residential** | `Person_QPM` | $-0.863$ ($0.101$) | $-0.854$ | $+0.531$ ($0.768, 0.697, 0.051, 71.5\%$) | $0.793$ / $0.927$ / **$-0.639$** | $-1.268$ / $+0.832$ / **$-5.697$** | $-1.232$ / $+0.845$ / **$-2.299$** |
| **Industry** | `LN_free` | $-0.209$ ($0.161$) | $-0.454$ | $-0.001$ ($0.146, 0.325, 0.146, 69.2\%$) — *fails* | $-0.174$ / $+0.018$ / $+0.445$ | $-0.117$ / $-0.153$ / $-0.764$ | $-0.111$ / $-0.090$ / $+0.173$ |
| **Industry** | `Person_QPM` | $-0.528$ ($0.098$) | $-0.319$ | $+0.257$ ($0.544, 0.465, 0.068, 74.9\%$) | $0.743$ / $0.368$ / $0.635$ | $+0.482$ / $-0.344$ / $-0.992$ | $+0.482$ / $-0.023$ / $+0.287$ |

**Key nuances in per-country LOCO & $A_0$ calibration (`loco_per_country.csv`)**:
- **Raw vs demeaned per-country $R^2$**: Pooled LOCO $R^2$ combines between-country mean differences and within-country boundary sensitivity. Separating raw per-country $R^2_{\text{raw}}$ from demeaned $R^2_{\text{within}}$ reveals where country-specific baseline offsets (such as UK ODIAC's $+0.10$ nightlight/corridor offset or UK's shallower micro transport elasticity $-0.444$ vs FR/US $-0.56$) depress $R^2_{\text{raw}}$ even while boundary-sensitivity patterns remain strongly correlated ($r = 0.84$–$0.91$). Notably, `Residential Person_QPM` succeeds on pooled $R^2$ ($+0.531$) and France ($R^2_{\text{raw}} = +0.832$), yet **anti-correlates on the US** ($r = -0.639, R^2_{\text{raw}} = -5.70$) because US county residential emissions have slight positive density elasticity ($+0.033$) unlike UK/FR ($-0.13$).
- **Extended $A_0$ grid**: For ODIAC `LN_OLS` ($A_0 = 80, 600, 300\,\text{km}^2$), ODIAC `Gamma_GLM` ($40, 150, 150$), and GRACED Total4 `Person_QPM` ($600, 2500, 600$), optimal $A_0$ is strictly interior to $[5, 5000]\,\text{km}^2$. In several heavy-tailed or smooth folds (e.g., ODIAC `Person_QPM` FR/US, GRACED Total4 `LN_free` FR, Industry `Gamma`/`LN_free`), $A_0$ touches the $5{,}000\,\text{km}^2$ upper cap (or $5\,\text{km}^2$ lower cap in Ground Transport `Gamma`), reflecting near-linear clipping curvature across scales where $\mathrm{clip}(A; A_0)$ approaches $\beta_A$.
- **Strict Cross-Country + Cross-Granularity Transfer (`cross_granularity_prediction.csv`)**: Training exclusively on the *other two* fine/county systems and predicting held-out coarsened **UK LTLAs** (331 units, enclave boroughs yield $\beta_A = 1.11 > 1$) and **France EPCIs** (1,234 units, $\beta_A = 0.82$):
  - **GRACED `LN_free` (all 6 target$\times$sector pairs)**: $r$ spans **$0.317$ to $0.883$** and $\text{RMSE} = 0.037$–$0.090$: Ground Transport FR_EPCI ($r=0.760, \text{RMSE}=0.044, \text{sign } 99.1\%$) and UK_LTLA ($r=0.742, \text{RMSE}=0.090, \text{sign } 84.9\%$); Residential UK_LTLA ($r=0.883, \text{RMSE}=0.054, \text{sign } 100\%$) and FR_EPCI ($r=0.593, \text{RMSE}=0.037$); Total4 UK_LTLA ($r=0.620, \text{RMSE}=0.055$) and FR_EPCI ($r=0.317, \text{RMSE}=0.062, \text{sign } 82.5\%$).
  - **ODIAC 1 km**: `LN_OLS` transfers with $r = 0.575$ (`UK_LTLA`, $\text{RMSE} = 0.177$, $+0.15$ vertical UK offset) and $r = 0.587$ (`FR_EPCI`, $\text{RMSE} = 0.067$). By contrast, **ODIAC `LN_free` fails on UK LTLAs** ($r = -0.052, \text{RMSE} = 0.311$) and is weak on French EPCIs ($r = 0.139, \text{RMSE} = 0.064$), showing that coarse enclave-level ODIAC heteroskedastic weights are too noisy for two-parameter geometric transfer.
- **Zero-Shot Micro-Unit Transfer** (`zero_shot_micro_transfer.csv`, **0 city-level parameters**—applying only $\bar\gamma_{\text{micro}}$ from the other two countries to synthesize $\hat Y_u = N_u \rho_u^{\bar\gamma_{\text{micro}}}$ on the held-out country's units and running the 3D delineation cube): achieves held-out OLS correlations **$r = 0.809$ (UK), $0.872$ (FR), $0.718$ (US)** for ODIAC 1 km ($\text{RMSE} = 0.237, 0.104, 0.086$), **$r = 0.728$ (UK), $0.859$ (FR), $0.943$ (US)** for Ground Transport, and $r = 0.915, \text{RMSE} = 0.044$ for US GRACED Total4—demonstrating that micro density scaling drives the spatial sensitivity pattern while footprint clipping ($A_0$) and heteroskedasticity ($\delta$) supply the level shift.

---

## 7. Convergence, Granularity, Extraction, Dragon-King, and Bootstrap Audit

### 7.1 Threshold-Grid Refinement ($2\times$ Finer Resolution Beyond Primary Grid)
Refining all three axes simultaneously ($27$–$29$ $d_{\min}$ $\times$ $20$ $c_{\min}$ $\times$ $13$ $N_{\min}$, expanding $3{,}042 \to 20{,}193$ cells, a $6.6\times$ denser cube on ODIAC 1 km) confirms full numerical convergence (`grid_convergence.csv`):

| System | Cells (Primary $\to$ Fine) | `LN_OLS` Med ($\Delta$) | `LN_free` Med ($\Delta$) | `Gamma_GLM` Med ($\Delta$) | `Person_QPM` Med ($\Delta$) | Max Regime Share Shift |
|---|---|---:|---:|---:|---:|---:|
| **UK MSOA** | $931 \to 6{,}274$ | $1.2110 \to 1.2084$ ($-0.0025$) | $1.1541 \to 1.1581$ ($+0.0041$) | $1.1494 \to 1.1447$ ($-0.0047$) | $0.9941 \to 0.9995$ ($+0.0054$) | $4.1\text{ pp}$ (`Gamma` sup) |
| **FR Commune** | $986 \to 6{,}506$ | $1.0202 \to 1.0156$ ($-0.0047$) | $0.9557 \to 0.9589$ ($+0.0032$) | $0.9990 \to 0.9955$ ($-0.0035$) | $0.9179 \to 0.9177$ ($-0.0002$) | $2.3\text{ pp}$ (`Gamma` sup) |
| **US County** | $1{,}125 \to 7{,}413$ | $0.9731 \to 0.9737$ ($+0.0006$) | $0.9024 \to 0.9032$ ($+0.0008$) | $0.9216 \to 0.9232$ ($+0.0017$) | $0.8588 \to 0.8527$ ($-0.0061$) | $1.3\text{ pp}$ (`Person` sup) |

### 7.2 Minimum City Count ($M_{\min}$), Methodological Variants, and Dragon-King Sensitivity
- **$M_{\min}$ stability** ($M \ge 20, 30, 40, 60$ on ODIAC 1 km): `Person_QPM` shifts by $\le 0.008$ in all three countries ($0.994 \to 1.002$ UK; $0.918 \to 0.919$ FR; $0.859 \to 0.867$ US); `LN_OLS` and `LN_free` vary by $\le 0.027$ (US: `LN_OLS` $0.973 \to 0.977$, `LN_free` $0.902 \to 0.895$, `Gamma_GLM` $0.922 \to 0.906$).
- **Methodological & Extraction Variants** (`method_variants.csv`, 100 cells/country on ODIAC 1 km):
  - *4-season vs 12-month annual ODIAC*: $\text{RMSE} \le 0.0002$, **100.0% regime agreement** across all three countries and estimators.
  - *Strictly contiguous vs monocentric commuting*: $\text{RMSE} \le 0.00003$ (US, 100% agree), $0.0016$–$0.0020$ (UK, 99–100% agree), $0.0033$–$0.0117$ (FR, 83–99% agree).
  - *$1\times$ pixel-center vs $4\times$ sub-pixel zonal extraction*: small on large US counties (`LN_OLS` $\text{RMSE} = 0.0060$, 99% agree; `LN_free` $\text{RMSE} = 0.0174$, 95% agree; `Person_QPM` $\text{RMSE} = 0.0025$, 100% agree), moderate on French communes ($\text{RMSE} = 0.024$), but **large on small UK MSOAs** (mean bias $-0.0475$, $\text{RMSE} = 0.060$, regime agreement drops to 76%—demonstrating that sub-pixel zonal integration is essential at MSOA scale).
  - *UK 2021 all-workers (incl. COVID WFH) vs physical commuters*: near-zero mean bias ($+0.0025$ OLS, $-0.0007$ `LN_free`), local $\text{RMSE} = 0.047$–$0.070$ at intermediate $c_{\min}$ (83–92% regime agreement).
- **Dragon-king (leave-largest-city-out: London / Paris / NYC) sensitivity**: Median signed shift $\beta_{\text{full}} - \beta_{\text{no-top1}}$ (and median $|\Delta\beta|$) is modest for city-weighted models across all three countries (`LN_OLS`: $-0.023$ UK, $-0.011$ FR, $-0.007$ US; `LN_free`: $-0.026$, $-0.015$, $-0.001$ [median $|\Delta\beta| = 0.029, 0.020, 0.032$]; `Gamma_GLM`: $-0.016, -0.008, -0.005$), but **large for mass-weighted `Person_QPM` in monocentric primate systems** ($-0.125$ for London in UK ODIAC, $-0.047$ for Paris in FR ODIAC, vs $+0.021$ [median $|\Delta\beta|=0.036$] in multi-polar US).

### 7.3 Bootstrap (Pairs & 16-Block Spatial) vs. Asymptotic Uncertainty Audit
Table 4 compares analytical SEs against non-parametric pairs bootstrap and 16-quadrant spatial-block bootstrap ($B=400$, ODIAC 1 km, $N_{\min}=50\text{k}$; `bootstrap_uncertainty.csv`):

| Benchmark Definition ($M$) | `LN_OLS` $\hat\beta$ (asym / HC3 / pair / blk) | `LN_free` $\hat\beta$ (asym / pair / blk) | `Gamma_GLM` $\hat\beta$ (asym / rob / pair / blk) | `Person_QPM` $\hat\beta$ (asym / sand / pair / blk) |
|---|---|---|---|---|
| **UK Functional** ($d=300, c=0.15, M=110$) | $1.102$ (0.055 / 0.059 / 0.056 / 0.056) | $1.109$ (0.061 / **0.097 / 0.114**) | $1.106$ (0.062 / 0.071 / 0.082 / 0.075) | $1.004$ (0.047 / 0.103 / **0.117 / 0.135**) |
| **UK MorphCore** ($d=500, c=1.00, M=107$) | $1.210$ (0.050 / 0.061 / 0.057 / 0.054) | $1.208$ (0.053 / 0.075 / 0.073) | $1.189$ (0.057 / 0.072 / 0.074 / 0.076) | $1.054$ (0.042 / 0.096 / **0.146 / 0.147**) |
| **FR Functional** ($d=300, c=0.15, M=160$) | $0.946$ (0.025 / 0.022 / 0.022 / 0.021) | $0.934$ (0.023 / 0.029 / 0.026) | $0.946$ (0.027 / 0.021 / 0.024 / 0.024) | $0.889$ (0.019 / 0.021 / 0.033 / 0.033) |
| **FR MorphCore** ($d=500, c=1.00, M=85$) | $1.058$ (0.033 / 0.037 / 0.030 / 0.030) | $0.983$ (0.021 / **0.055 / 0.051**) | $1.048$ (0.035 / 0.028 / 0.031 / 0.029) | $0.936$ (0.016 / 0.019 / **0.046 / 0.043**) |
| **US Functional** ($d=50, c=0.15, M=125$) | $0.964$ (0.040 / 0.036 / 0.038 / 0.037) | $0.879$ (0.034 / **0.064 / 0.080**) | $0.902$ (0.043 / 0.042 / 0.053 / 0.056) | $0.887$ (0.028 / 0.045 / **0.073 / 0.082**) |
| **US MorphCore** ($d=100, c=1.00, M=111$) | $0.932$ (0.040 / 0.047 / 0.045 / 0.049) | $0.885$ (0.031 / 0.044 / 0.047) | $0.835$ (0.042 / 0.076 / 0.068 / 0.070) | $0.876$ (0.026 / 0.026 / 0.039 / 0.036) |

Thus, asymptotic model-based SEs are well-calibrated for `LN_OLS` and `Gamma_GLM` (with sandwich SEs), but systematically anti-conservative by $1.4\times$–$3.5\times$ for `LN_free` and naive `Person_QPM`; robust inference on conditional-mean scaling requires bootstrap or sandwich uncertainty bounds.

---

## 8. Scope, Limitations, and What Remains Open

- **Exact scope**: Cross-sectional 2021 production-based territorial fossil-fuel $\text{CO}_2$ emissions (ODIAC 1 km and GRACED $0.1^\circ$) across three high-income Western urban systems (England & Wales MSOAs/LTLAs, Metropolitan France Communes/EPCIs, Contiguous US Counties).
- **Weakest steps & limitations**:
  1. **US elementary-unit granularity**: US primary analysis uses counties (median area $1{,}583\,\text{km}^2$, much coarser than UK MSOAs $3.1\,\text{km}^2$ and French communes $11.0\,\text{km}^2$), so cross-country LOCO partially couples national urban morphology with unit scale; our cross-granularity test on coarsened UK LTLAs ($230\,\text{km}^2$) and French EPCIs ($372\,\text{km}^2$) shows transfer succeeds for GRACED `LN_free` ($r = 0.32$–$0.88$) and ODIAC `LN_OLS` ($r = 0.58$–$0.59$), but breaks down for ODIAC `LN_free` on UK LTLAs ($r = -0.05$).
  2. **$0.1^\circ$ raster-resolution leakage in GRACED**: At small footprint areas ($A_k \lesssim 80\,\text{km}^2$) in UK MSOAs and French communes, uniform area-weighted allocation of $0.1^\circ$ GRACED cells contributes to the clipping parameter $A_0$ alongside genuine physical land-use segregation (which persists in $1\,\text{km}$ ODIAC). Additionally, $206$ coastal UK MSOAs and $108$ coastal French communes lie outside GRACED's $0.1^\circ$ land-sea mask.
  3. **Power-sector lower-bound constraint & cross-country offsets**: `graced_Power` hits `LN_free`'s $\delta = 0.5$ lower bound in 83.8% of cells; UK ODIAC carries a $+0.10$ vertical offset relative to UK GRACED and FR/US ODIAC that depresses raw per-country $R^2_{\text{raw}}$ even where demeaned boundary sensitivity $R^2_{\text{within}} = +0.68$; and `Residential Person_QPM` anti-correlates on the US ($r = -0.64$).
  4. **Production vs consumption accounting & geographic scope**: Both ODIAC and GRACED measure territorial Scope-1 emissions rather than consumption-based Scope-3 carbon footprints. Generalization to rapidly urbanizing Global South systems, nationwide US Census tracts, longitudinal growth trajectories, and non-$\text{CO}_2$ indicators remains open.

---

## 9. Reproducibility

All compact verified elementary-unit datasets (`11 MB` total in `submission/PC-003864/data/`), source ingestion scripts (`ingest/`), analysis code, summary tables (`results/`), and figures (`figures/`) are self-contained inside `submission/PC-003864/`. To reproduce every synthetic test, 3D boundary cube, decomposition check, strict zero-$Y$ LOCO and cross-granularity prediction, robustness/bootstrap audit, and figure:

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 submission/PC-003864/reproduce_all.py
```

(Pass `--skip-fine` to reproduce all primary cubes, theory, coarsening, variants, bootstrap, and figures in ~12 minutes on 2 cores; full run including the 20,193-cell $2\times$ finer grid takes ~25–30 minutes on 2 cores.)
