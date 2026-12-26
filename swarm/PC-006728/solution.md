# Does the Urban Scaling Slope Change Across City Sizes? (PC-006728)

**Verdict:** `partial` (decisively resolved for 2010 Brazilian municipality AIDS deaths across all 5,565 municipalities, its 1996–2012 panel, Brazilian external-cause deaths and GDP, US county COVID-19 deaths across 6 waves, and US MSA roads/GDP; partial with respect to commuting-network covariates, UK/EU/OECD series without zero-complete raw tables + coordinates, and rural death-certificate underreporting).

---

## 1. Executive Summary & Core Findings

Using complete census-universe municipal and county count records (retaining all $y = 0$ units) matched by exact administrative code to geographic coordinates, we fit a nested hierarchy of **10 mean functional forms** $\times$ **10 discrete count likelihoods** (Poisson, NB1, NB2, NB-P power-variance, heteroscedastic NB2-het/NB2-het2, ZIP/ZINB2/ZINB2-het, Hurdle-NB2/HNB2-het; plus LogNormal-het/LogNormal-z/Gamma-het for continuous benchmarks) $\times$ **spatial autocorrelation controls** (27-UF / 50-state fixed effects, low-rank Matérn-3/2 spatial Gaussian Processes with $M = 50\text{–}600$ knots verified against exact Importance Sampling, and full 5,565-node sparse Leroux-CAR GLMMs via Laplace approximation), backed by spatial block cross-validation, spatial block bootstrap, simulation-based calibration (SBC) / parametric bootstrap, and numerical convergence checks.

1. **Brazil AIDS 2010 ($N = 5{,}565$ municipalities, 3,753 zeros = 67.4%, 12,105 deaths): Yes — $\beta(x)$ truly varies.**
   - Local scaling slope $\beta(x) = d\log m/d\log x$ is **concave and transitions from superlinear ($\sim 1.3\text{–}1.5$) in small/mid-size municipalities to near-linear ($\sim 1.0\text{–}1.1$) in large cities ($>300\text{k}$–$1\text{M}$)**.
   - Curvature does **not** vanish under spatial controls — it **strengthens** monotonically as spatial autocorrelation is removed: `LRT(quadratic vs power)` rises from $16.34$ (non-spatial NB2-het, $p = 5.3\times 10^{-5}$) to $25.38$ (27-UF FE) to $33.88$ (`lrGP50`), $37.98$ (`lrGP100`), $40.98$ (`lrGP200`), **$42.98$ (`lrGP400`, $\beta_2 = -0.0327 \pm 0.0044$, $z = -7.48$, $p = 7.4\times 10^{-14}$)**, and $44.26$ (`lrGP600`, one step beyond $M=400$). Residual Moran's $I$ drops from $+0.0726$ ($z = +9.40$) to **$-0.0027$** (`lrGP400`).
   - Full 5,565-node sparse Leroux-CAR agrees ($\beta_1 = 1.381$, $\beta_2 = -0.034$, `LRT_quad = 31.68`, `LRT_rl = 35.00`, Moran's $I = -0.0120$).
   - 4 of 5 independent macro-regions show $\beta_2 < 0$ (North $+0.0157$ [n=449, sparse], Northeast $-0.0199$, Southeast $-0.0350$ [LRT 15.53], South $-0.0601$ [LRT 8.68], Center-West $-0.0343$).
   - Spatial block bootstraps confirm concavity: **27-UF block bootstrap ($B=250$)** yields $\beta_2 = -0.0309$ $[-0.0424, -0.0108]$ (**250/250 negative**), piecewise slope jump $\Delta\beta@200\text{k} = -0.321$ $[-0.406, -0.196]$; **30-block $k$-means ($B=250$)** yields $\beta_2 = -0.0318$ $[-0.0475, -0.0086]$ (**248/250 negative**).

2. **Exact explanation of prior literature discrepancies (two distinct zero-dropping biases):**
   - **Dropping all $y = 0$ municipalities ($N = 1{,}812$)** reproduces Leitão et al. (2016) ($\beta = 0.6123$ vs reported $0.61$ in log-normal free-$\delta$ city model; $\beta = 1.0442$ vs reported $1.04$ in person/Poisson model) and Barthelemy (2019) ($a = -1.0079$, $b = 1.032\times 10^{-4}$, $\hat{\beta} = 0.9918$ vs reported $a = -1.009$, $b = 10^{-4}$, $\hat{\beta} = 0.99$, $P_c \approx 10{,}090$). Because conditioning on $Y \ge 1$ imposes a floor of 1 in small towns, it creates a **fake sublinear small-city slope** and **convex curvature** ($\beta_2 = +0.1553$ in NB2-het on $y>0$).
   - **Silent omission of 1,193 all-zero municipalities in `edugalt/scaling`'s `data.py` ($N = 4{,}372$)** — because DATASUS TabNet's `aids-1996-2012.dat` omits rows that are zero in all 17 years (verified identically by summing $12{,}105$ municipal + $46$ state-unknown = $12{,}151$ TabNet total) — biases $\hat{\beta}$ downward ($1.3205 \to 1.2567$ non-spatial; $1.252 \to 1.209$ in `lrGP100`) and **erases/weakens the curvature**: $\beta_2$ flips from $-0.0313$ to $+0.0027$ (non-spatial) and shrinks from $-0.0338$ (`LRT_q = 37.98`) to $-0.0149$ (`LRT_q = 5.43`), with `LRT_rl` dropping from `39.68` to `25.98`, in `lrGP100`.

3. **Zero inflation is absent in Brazil AIDS 2010, but real in US COVID-19:**
   - For Brazil AIDS 2010, once heteroscedastic dispersion (`NB2-het`: $\ln\alpha_i = \gamma_0 + \gamma_1 z_i$, $\gamma_1 \approx -0.29$ non-spatial, $-0.429 \pm 0.089$ in `lrGP400`, equivalent to Taylor exponent $\delta \approx 1.78$ in `NB-P`) is modeled, **zero inflation vanishes identically**: `ZINB2-het` gives $\Delta\ell = 0.00$ (`zi_deg=0`), $0.17$ (`zi_deg=1`), $2.23$ (`zi_deg=2`), and $\Delta\ell = +0.119$ conditional on `lrGP400` posterior mode $u^*$. All 3,753 zeros are NB sampling zeros (bin calibration observed vs predicted $P(y=0)$: `0.939/0.936` down to `0.000/0.000`). Hurdle-NB2-het is worse by $14.35$ log-lik points (`rate_logistic`).
   - By contrast, **US county COVID-19 deaths** exhibit substantial structural zero inflation (`ZINB2-het` $\Delta\ell = +15.33$ on May 2020 and $+35.27$ on Dec 2020, consistent with delayed epidemic introduction/reporting lags), and **Brazil external causes 2010** shows modest excess zeros ($\Delta\ell = +4.41$, `logit pi = -5.89 - 0.99 z`).

4. **Naive non-spatial LRTs suffer severe false-positive inflation under spatial correlation (SBC proof):**
   - Parametric bootstrap under a **true constant power law** without spatial correlation ($B=200$) gives well-behaved 95th percentiles (`quad = 2.95`, `piecewise-Davies = 5.50`, `rate_logistic = 3.87`; observed Brazil AIDS 2010 `16.34 / 30.16 / 33.98`, all $p_{\text{boot}} = 0.0050$).
   - Under a **true constant power law WITH Brazil-matched spatial GP correlation** ($\sigma_{\text{sp}} = 0.748$, $B=80$), a naive non-spatial NB2-het LRT suffers **37.5% FPR** (`quad`, $q_{95} = 13.22$) and **36.2% FPR** (`rate_logistic`, $q_{95} = 26.84$) at nominal $\alpha = 0.05$! Explicit spatial modeling (`lrGP`/`CAR`) is therefore mandatory — and in Brazil AIDS 2010, explicit spatial modeling **doubles** the LRT rather than eliminating it.

5. **Best functional form for Brazil AIDS: `rate_logistic` (asymptotically linear rural-to-urban rate transition), NOT threshold $a+bx$ and NOT unbounded quadratic:**
   - **Threshold $a+bx$ ($a < 0$, Barthelemy 2019 $P_c = 10{,}090$)** is strictly refuted: 254 of 2,522 municipalities with $x < 10{,}090$ report positive AIDS deaths (285 deaths), giving $\Delta\ell = -179.12$ even with floor $\eta = 10^{-4}$ ($\to -\infty$ as $\eta \to 0$).
   - **Affine-positive $a+bx$ ($a \ge 0$)** collapses onto isometry ($\Delta\ell = -251.14$ non-spatial, $-201.87$ in `lrGP400`) because $a>0$ forces $\beta(x) < 1$ everywhere, opposite to the rising rate.
   - **Single-year 2010 `lrGP400`:** `quadratic` ($\text{BIC} = 10{,}065.60$, $\text{AIC} = 10{,}025.85$, cubic collapses to $b_3 = 0.0000$) and `rate_logistic` ($\text{AIC} = 10{,}025.38$, $\text{BIC} = 10{,}071.75$, $+1.23$ log-lik for $+1$ df; rural $r_0 = 1.09$, urban $r_\infty = 7.46$ per 100k conditional on $u=0$, $x_c = 53{,}622$) are statistically close, and `piecewise` peaks at $x_c = 160{,}689$ (`lrGP100` scan; `lrGP400` $\beta_1 = 1.320$, $\Delta\beta = -0.250 \implies$ upper slope $1.070$, $\text{LRT} = 44.96$; non-spatial profile peak $x_c = 200{,}861$, 95% CI $[139{,}358, 289{,}506]$).
   - **Out-of-sample spatial block CV (4 blockings) & 1996–2012 panel decisively separate `rate_logistic` from `quadratic`:**
     - Across 27-UF, 10-, 20-, and 40-block CV on Brazil AIDS 2010, **`rate_logistic` ranks #1 in 4/4** ($\Delta\text{OOS}\,\ell = +10.6, +14.5, +11.0, +10.2$ vs power), beating `quadratic` ($+2.8, +4.3, +1.2, +1.0$) by $+7.8\text{ to }+10.2$ OOS log-lik points.
     - Across **all 8 individual years 1996–2012**, `rate_logistic` achieves `GP100 LRT = 23.2–39.7` (beats `quadratic` in 7/8 years; crushes `quadratic` in 1996: $23.2$ vs $1.3$!), and its transition population $x_c$ migrates downward from **$241\text{k}$ (1996) $\to 132\text{k}$ (2000) $\to 94\text{k}$ (2005) $\to 58\text{k}\text{–}78\text{k}$ (2008–2012)** — consistent with an epidemic diffusing down the urban hierarchy.
     - In pooled **2006–2010** (`58,295` deaths, 38.8% zeros) and **1996–2012** (`196,075` deaths, 21.4% zeros), `rate_logistic` crushes `quadratic`: **`GP100 LRT = 54.9` vs `38.3`** (5-yr) and **`51.4` vs `22.3`** (17-yr), confirmed by full 5,565-node **CAR-delaunay** on 1996–2012 (**`LRT_rl = 53.98` vs `LRT_quad = 16.18`**, $r_0 = 0.97 \to r_\infty = 6.90$/100k/yr, $x_c = 91{,}500$).

6. **Does one functional form serve different indicators and countries? NO.**
   - **Brazil external causes (2000, 2010, 2012):** mild monotone rural-to-urban step ($r_0 = 63.5 \to r_1 = 81.1$/100k in 2010, $x_c \approx 50\text{k}\text{–}85\text{k}$, `GP150 RL LRT = 12.5–19.4`, `CAR-del 2010 quad LRT = 6.23`).
   - **Brazil GDP 2010 ($N=5{,}565$, continuous):** **strongly U-shaped** (binned mean GDP/cap: `13.22 -> 11.83 -> 10.70 -> 12.77 -> 15.57 -> 21.27 -> 23.41 -> 30.33 kBRL/cap`)! Spatial `lrGP150` shrinks $\beta_2$ by 65% ($+0.0959 \to +0.0340 \pm 0.0032$, reflecting Moran's $I = 0.706$), yet curvature remains overwhelming: `LRT_sp(pw) = 139.41` beats monotone `rate_logistic` (`LRT_sp = 124.22`, by `7.59` log-lik) and `quadratic` (`LRT_sp = 116.55`), with a kink at `11,612` (`0.986 -> 1.194`). *(Earlier clipped bound `theta[0/1] <= 10.0` in `models.py` was widened to `(-25, 25)` and rerun so high-magnitude kBRL/cap values are unconstrained.)*
   - **US county COVID-19 deaths ($N=3{,}112$ contiguous counties + DC, 6 snapshots from 53.1% to 1.1% zeros):** **reverses sign over time!** Early waves (May–Oct 2020) are **convex urban-penalty** ($\beta_2 = +0.051 \to +0.027$; raw binned May 2020 deaths/100k `(0,5k]` to `(>1.5M]`: `2.2 -> 29.5`; `CAR-del Dec 2020` $\beta_2 = +0.0162$, `LRT = 11.47`), Dec 2020 is **U-shaped** (raw binned `155.2` rural $\to 91.4$ mid-size $\to 114.0$ metro; `GP120 RL LRT = 34.5`), and mature waves (Dec 2021–2022) **invert to rural-penalty** (Dec 2022 non-spatial `rate_logistic`: $468.0$ rural $\to 290.8$ urban per 100k, $x_c = 65{,}038$, `GP120 RL LRT = 37.6` vs `quad = 7.0`).
   - **USA MSA roads 2013 ($N=338$, functional metro boundaries):** **constant power law** ($\beta = 0.831$, $\beta_{2,\text{sp}} = -0.0070 \pm 0.0051$, `lrGP60 LRT(q/pw/rl) = 1.85 / 1.18 / 1.62`) — confirms our pipeline does not fabricate nonlinearity.
   - **USA MSA GDP 2013 ($N=381$):** near power-law in quadratic (`LRT_sp = 2.63`, $\beta_{2,\text{sp}} = +0.0117 \pm 0.0073$), with `piecewise LRT_sp = 15.19` (`rate_logistic LRT_sp = 10.37`) driven by a low-population kink at $106{,}654$ reflecting small oil/manufacturing outlier MSAs (e.g., Casper, WY: pop 81,143, \$92,577/capita; Columbus, IN: pop 79,549, \$64,929/capita).

---

## 2. Literature Triage & Positioning

All citations below were verified directly against opened files except where explicitly labeled abstract-only:

- **Leitão, Miotto, Gerlach & Altmann (2016)**, *"Is this scaling nonlinear?"*, *R. Soc. Open Sci.* 3, 150649 (`arXiv:1604.02872v1`, **opened PDF**): introduced probabilistic MLE with $\mathbb{E}[y|x] = \alpha x^\beta$, $\mathbb{V}[y|x] = \gamma \mathbb{E}[y|x]^\delta$ (Gaussian, Log-normal, Person models). On nonzero Brazil AIDS 2010 ($N=1{,}812$), found $\beta = 0.61$ (city log-normal free $\delta$) vs $\beta = 1.04$ (person model). Did not include $y=0$ municipalities, varying $\beta(x)$, or spatial autocorrelation.
- **Finance & Cottineau (2018)**, *"Are the absent always wrong? Dealing with zero values in urban scaling"*, *Environ. Plan. B* (`doi:10.1177/2399808318785634`; **abstract-only — paywalled full text**): showed discarding zero counts discards valid information and biases scaling conclusions.
- **Barthelemy (2019)**, *"Tomography of scaling"*, *J. R. Soc. Interface* 16(160):20190602 (`arXiv:1908.11549v2`, **opened PDF**): introduced local pairwise exponent $\beta_{\text{loc}}(r)$; on nonzero Brazil AIDS 2010, found power-law $\hat{\beta} = 0.74$ ($r^2=0.81$) vs threshold $a+bP^{\hat{\beta}}$ ($a=-1.009$, $b=0.00010$, $\hat{\beta}=0.99$, $r^2=0.93$, $P_c \approx 10{,}090$). Did not model zeros, dispersion, or spatial correlation.
- **Altmann (2020)**, *"Spatial interactions in urban scaling laws"*, *PLOS ONE* 15:e0243390 (`arXiv:2006.14140v1`, **opened PDF**): added gravitational/exponential token-interaction kernels to Brazil AIDS 2010 ($N=4{,}328$ via `edugalt/scaling`'s `data.py`, obtaining $\beta=1.16\text{–}1.17$ vs linear fit $0.77$). Kept constant $\beta$ and multinomial variance (no overdispersion or residual spatial test), and silently dropped 1,193 all-zero municipalities (plus 44 via fuzzy name matching to `spatial.csv`).
- **Loureiro, Neto, Sutton, Perc & Ribeiro (2025)**, *"Impact of inter-city interactions on disease scaling"*, *Sci. Rep.* 15, 498 (`arXiv:2501.01395v1`, **opened HTML**): fitted Cobb-Douglas and translog models in $\log N$ and $\log S$ (commuters) using ridge regression on nonzero log-transformed 2010 Brazilian disease counts; explicitly noted in Limitations that future work should *"account for zero disease counts in cities"* and that spatial correlation of elasticities was *"beyond the scope of this study"*.
- **Marquis & Barthelemy (2026)**, *"Urban scaling and the dynamics of individual cities"* (`arXiv:2603.30021`, **abstract opened**): showed cross-sectional scaling exponents do not generally match longitudinal trajectories of individual growing cities — motivating caution against interpreting our cross-sectional $\beta(x)$ causally as a growth trajectory.

---

## 3. Data Provenance & Hygiene

Compact processed CSVs live in `submission/PC-006728/data/` (total ~1.47 MB, offline-reproducible) with SHA-256 hashes of all raw downloads in `data/data_manifest.json`:

1. **Brazil municipal panel (1996–2012, DATASUS / IBGE via `edugalt/scaling` `data/brazil/raw_data`):**
   - Exact 6-digit IBGE code join to `kelvins/Municipios-Brasileiros/csv/municipios.csv` matches **5,565 / 5,565** municipalities with 2010 Census population $> 0$ (total pop `190,755,799`, range `[805, 11,253,503]`).
   - Exact reconciliation to TabNet `Total` rows: AIDS 2010 `12,105` municipal + `46` state-unknown (`XX0000`, 0.38%) = `12,151`; External Causes 2010 `141,215` + `2,041` unknown (1.42%) = `143,256`; GDP 2010 `3,770,084,875.8` thousand BRL exact.
   - `aids-1996-2012.dat` contains only **4,372** municipality rows (those with $\ge 1$ AIDS death in 1996–2012); the remaining **1,193** municipalities (median pop `4,506`, mean `5,849`, max `37,932`) had strictly 0 AIDS deaths in all 17 years 1996–2012. Note `431453` (`Pinto Bandeira (extinto)`) has `pop_2010 = 0` and is excluded.
2. **US county COVID-19 cumulative deaths (JHU CSSE `time_series_covid19_deaths_US.csv`):**
   - Filtered to contiguous 48 states + DC (`FIPS < 57000`, excluding AK/HI and territories, `Population > 0`, nonzero coordinates): **3,112** units, 6 cumulative snapshots (`2020-05-01` through `2022-12-31`, zero fraction `53.1% -> 1.1%`, total deaths `62,397 -> 1,069,170`).
3. **US MSA roads (2013, $N=338$) & GDP (2013, $N=381$):** from `edugalt/scaling` `data/usa/`, matching Altmann (2020) Table II sample sizes exactly.

---

## 4. Mathematical Formulation

Center population as $z_i = \ln(x_i / x_0)$ where $x_0 = \exp(\frac{1}{N}\sum_i \ln x_i)$ (`12,275.6` for Brazil 2010). The exact marginal mean is $m(x) = \mathbb{E}[Y \mid x]$ (including $y = 0$), and the local slope is $\beta(x) = d\ln m(x)/d\ln x = d\ln m/dz$.

### 4.1 Mean Specifications $m_0(z)$
- `iso` (1p): $\ln m_0 = c + z$ ($\beta \equiv 1$)
- `power` (2p): $\ln m_0 = c + \beta z$
- `affine_pos` (2p): $m_0 = e^a + e^b (x/x_0)$ ($a \ge 0$ baseline + linear; $\beta(x) \in (0,1)$)
- `threshold_hard` (2p): $m_0 = \max(e^b (x/x_0 - e^{z_c}), \eta)$ with fixed floor $\eta \in \{10^{-2}, 10^{-4}, 10^{-6}, 10^{-8}\}$
- `shifted_power` (3p): $m_0 = e^{c_0} + e^{c_1 + \beta z}$
- `quadratic` (3p): $\ln m_0 = c + \beta_1 z + \beta_2 z^2$ ($\beta(z) = \beta_1 + 2\beta_2 z$)
- `cubic` (4p): $\ln m_0 = c + \beta_1 z + \beta_2 z^2 + \beta_3 z^3$
- `piecewise` (4p): $\ln m_0 = c + \beta_1 z + \Delta\beta \cdot \text{softplus}_\tau(z - z_c)$, global 1D profile scan over $z_c$, exact hinge $\tau = 0$ (checked for $\tau = 0.5 \to 0$)
- `rate_logistic` (4p): $m_0(z) = e^z \left[r_0 + (r_\infty - r_0)\sigma\!\left(\frac{z - z_c}{w}\right)\right]$ with $r_0, r_\infty, w > 0$; smooth, strictly positive, handles both rising ($r_\infty > r_0$) and falling ($r_\infty < r_0$) per-capita rates, and satisfies $\beta(z) \to 1$ as $z \to \pm\infty$
- `spline_K` ($K$p): natural cubic spline with $K$ knots equally spaced across $[q_{0.01}, q_{0.99}]$ in $z$ (so the large-city tail is resolved rather than forced linear; tested $K = 3,4,5,6,8,12$)

### 4.2 Count Likelihoods & Dispersion
- `poisson`: $\text{Var} = \mu$
- `nb2`: $\text{Var} = \mu + \alpha \mu^2$ ($r = 1/\alpha$); `nb1`: $\text{Var} = \mu + \phi \mu$ ($r = \mu/\phi$)
- `nbp`: $\text{Var} = \mu + \gamma \mu^\delta$ ($r_i = \mu_i^{2-\delta}/\gamma$; nests NB1 at $\delta=1$, NB2 at $\delta=2$, generalizes Leitão et al.'s Taylor exponent $\delta$ to discrete counts with zeros)
- `nb2_het`: $\ln \alpha_i = \gamma_0 + \gamma_1 z_i$ (and `nb2_het2` adding $\gamma_2 z_i^2$)
- `zinb2` / `zinb2_het`: $P(Y=0) = \pi_i + (1-\pi_i)P_{\text{NB}}(0;\mu_i,r_i)$, $\operatorname{logit}\pi_i = \sum_{d=0}^{D_{\text{ZI}}} \eta_d z_i^d$, exact marginal mean $m_i = (1-\pi_i)\mu_i$ and $\beta(z) = (\ln\mu)' - \pi(z)\eta'(z)$
- `hnb2` / `hnb2_het`: $\operatorname{logit} P(Y>0) = \eta_0 + \eta_1 z_i$, zero-truncated NB for $Y > 0$, exact marginal mean $m_i = p_i \mu_i / (1 - P_{\text{NB}}(0;\mu_i,r_i))$
- Continuous benchmarks (`lognormal_het` matching Leitão et al. 2016 exact moment inversion, `lognormal_z`, `gamma_het`).

### 4.3 Spatial Autocorrelation Models
1. **State/UF fixed effects** (`G-1` intercept dummies).
2. **Low-rank Matérn-3/2 spatial GP GLMM (`lrGP`):** $u = Z w$, $w \sim \mathcal{N}(0, \sigma_{\text{sp}}^2 I_M)$ with $Z = K_{nm} L_{mm}^{-T}$ over $M \in \{50,100,200,400,600\}$ geographic $k$-means knots (chord distance, default $\ell = 2.5 \times \text{median NN knot spacing}$), estimated by exact Laplace marginal log-likelihood ($\frac{\partial\ell}{\partial\eta} = r(y-\mu)/(r+\mu)$, strictly positive Fisher weight $w_i = r\mu(r+y)/(r+\mu)^2$, globally concave Newton mode!). **Accuracy verified by unbiased Importance Sampling** using the Laplace Gaussian $q(w) = \mathcal{N}(w^*, H^{-1})$. For continuous LogNormal-z data, exact closed-form Woodbury/Sylvester marginal likelihood is used (no Laplace approximation).
3. **Full $N$-node Leroux-CAR NB2-het GLMM:** $u \sim \mathcal{N}(0, \tau^{-1} Q(\rho)^{-1})$, $Q(\rho) = (1-\rho) I + \rho (D - A)$ on planar Delaunay triangulation (and $k$-NN checks), exact sparse `splu` log-determinants $|Q(\rho)|$ and $|H(u^*)|$.
4. **Spatial residual tests & inference:** Dunn–Smyth randomized quantile residuals (exact KS normality check + Moran's $I$ analytical $z$ and permutation $p$), spatial block CV, and spatial block bootstrap.

*Unit tests verified:* exact PMF match vs `scipy.stats`, `NB2 -> Poisson` ($<10^{-5}$ at $\ln r = 16$), `NB-P -> NB2/NB1` ($<10^{-12}$), ZINB/Hurdle/ZIP normalization ($<10^{-8}$) and exact marginal $\mathbb{E}[Y]$ ($<10^{-6}$), and single-node Laplace vs 60-point Gauss–Hermite quadrature (`-2.5264` vs `-2.5197`, diff `-0.0067`).

---

## 5. Primary Results: Brazil AIDS 2010 ($N = 5{,}565$)

### 5.1 Literature Ablation (Effect of Dropping Zeros)

| Subset | $N$ | Zeros | $\hat{\beta}_{\text{OLS}}$ | $\hat{\beta}_{\text{Pois}}$ | $\hat{\beta}_{\text{NB2h, pow}}$ | $\hat{\beta}_{2,\text{NB2h}}$ (non-sp) | `lrGP100` $\hat{\beta}_2$ (`LRT_q`) | `dAIC(rl-pow)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $y > 0$ only (Leitão/Barthelemy/Loureiro) | 1,812 | 0 | 0.741 | 1.044 | 0.867 | **+0.1553** | — | −196.55 |
| `in_aids_dat` (Altmann `data.py` bug) | 4,372 | 2,560 | 0.557* | 1.158 | 1.257 | **+0.0027** | −0.0149 (`5.43`) | −41.50 |
| **Full 2010 Census universe** | **5,565** | **3,753** | **0.497*** | **1.175** | **1.320** | **−0.0313** | **−0.0338 (`37.98`)** | **−29.97** |

*\*For subsets containing zeros, OLS column reports $\ln(y+1)$ vs $\ln x$ strictly for diagnostic comparison. On $y>0$, Leitão LogNormal-het reproduces $\beta = 0.6123$ ($\delta = 2.791$) and Barthelemy NLS $a+bP^\beta$ reproduces $a=-1.0079, b=1.032\times 10^{-4}, \beta=0.9918$.*

### 5.2 Non-Spatial Factorial Model Table ($N = 5{,}565$)

Selected key families (full 50-model table in `results/stage1_brazil_aids_2010.json`):

| Family | `iso` | `power` | `affine_pos` | `thresh_hard` | `shifted_pow` | `quadratic` | `cubic` | `piecewise` | `rate_logistic` | `spline_5` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `poisson` ($\ell$) | −7451.31 | −6590.00 | −7451.31 | −7099.95 | −6590.00 | −6355.04 | −6353.49 | −6345.76 | −6341.22 | −6350.23 |
| `nb1` ($\ell$) | −5812.45 | −5663.84 | — | — | — | −5638.65 | −5634.24 | −5633.10 | −5629.30 | — |
| `nb2` ($\ell$) | −5552.09 | −5324.77 | −5552.09 | −5479.95 | −5324.68 | −5321.84 | −5316.30 | −5316.11 | −5314.07 | −5314.53 |
| `nbp` ($\ell$) | −5551.81 | −5317.66 | −5551.81 | −5479.72 | −5317.66 | −5309.44 | −5303.85 | −5302.41 | **−5300.55** | −5301.14 |
| `nb2_het` ($\ell$) | −5551.81 | −5317.66 | −5551.81 | −5479.79 | −5317.66 | −5309.49 | −5304.07 | −5302.58 | **−5300.67** | −5301.31 |
| `zinb2_het` ($\ell$) | −5412.51 | −5317.42 | −5412.51 | −5407.89 | −5317.25 | −5309.49 | −5304.02 | −5302.58 | −5300.50 | −5301.18 |
| `hnb2_het` ($\ell$) | −5405.51 | −5327.62 | −5405.51 | −5383.96 | −5327.62 | −5317.25 | −5317.21 | −5315.52 | −5315.02 | −5314.35 |

- **Best non-spatial AIC & BIC:** `nbp | rate_logistic` (`AIC = 10,613.09`, `BIC = 10,652.84`, $\delta = 1.78$) tied identically with `nb2_het | rate_logistic` (`AIC = 10,613.34`, `BIC = 10,653.08`, $\gamma_0 = -0.341$, $\gamma_1 = -0.291$). Adding $\gamma_2 z^2$ (`nb2_het2`) gives $\Delta\ell = 0.00$ for `rate_logistic`.
- **Zero-inflation check (`zinb2_het`):** `zi_deg=0`: $\Delta\ell = 0.00$ ($\text{logit}\,\pi = -15.0$); `zi_deg=1`: $\Delta\ell = +0.17$; `zi_deg=2`: $\Delta\ell = +2.23$.
- **Hard threshold floor sensitivity (`nb2_het`):** $\eta = 10^{-2} \to -5460.26$, $10^{-4} \to -5479.79$, $10^{-6} \to -5480.40$, $10^{-8} \to -5480.40$.
- **Vuong tests (`nb2_het | rate_logistic` vs):** `affine_pos` $z_{\text{BIC}} = +12.18$ ($p=4\times 10^{-34}$), `hnb2_het` $+4.88$ ($p=1.1\times 10^{-6}$), `zinb2_het` $+26.16$ ($p=7\times 10^{-151}$), `poisson` $+3.51$ ($p=4.6\times 10^{-4}$), `power` $z_{\text{AIC}} = +2.07$ ($p=0.038$) / $z_{\text{BIC}} = +1.16$ ($p=0.25$), `quadratic` $z_{\text{AIC}} = +1.70$ / $z_{\text{BIC}} = +0.98$, `piecewise` $+0.71$. *(Note: Vuong assumes independent obs; spatial block CV & GLMMs below handle correlation.)*

### 5.3 Bin-by-Bin Calibration (`nb2_het | rate_logistic` vs `nb2_het | power`)

| Pop. bin | $n$ | Zero obs / `rl` / `pow` / `pois` | Mean obs / `rl` / `pow` | Fano obs / `rl` / `pow` |
|---|---:|---:|---:|---:|
| $(0, 5\text{k}]$ | 1,301 | 0.939 / 0.936 / 0.940 / 0.904 | 0.067 / 0.069 / 0.064 | 1.14 / 1.08 / 1.07 |
| $(5\text{k}, 10\text{k}]$ | 1,212 | 0.857 / 0.861 / 0.854 / 0.787 | 0.160 / 0.160 / 0.169 | 1.10 / 1.15 / 1.14 |
| $(10\text{k}, 20\text{k}]$ | 1,401 | 0.705 / 0.713 / 0.692 / 0.585 | 0.373 / 0.388 / 0.421 | 1.17 / 1.31 / 1.31 |
| $(20\text{k}, 50\text{k}]$ | 1,043 | 0.438 / 0.435 / 0.424 / 0.285 | 1.174 / 1.135 / 1.151 | 2.17 / 1.86 / 1.81 |
| $(50\text{k}, 100\text{k}]$ | 325 | 0.138 / 0.122 / 0.138 / 0.040 | 3.588 / 3.724 / 3.407 | 2.87 / 2.99 / 2.84 |
| $(100\text{k}, 300\text{k}]$ | 204 | 0.010 / 0.016 / 0.024 / 0.001 | 12.422 / 11.869 / 10.765 | 9.05 / 7.68 / 7.93 |
| $(300\text{k}, 1\text{M}]$ | 64 | 0.000 / 0.000 / 0.000 / 0.000 | 39.250 / 42.690 / 46.080 | 13.50 / 18.77 / 27.86 |
| $(1\text{M}, 20\text{M}]$ | 15 | 0.000 / 0.000 / 0.000 / 0.000 | **257.67 / 251.74 / 490.93** | **276.79 / 304.06 / 1214.01** |

Dunn–Smyth randomized quantile residual KS test: `poisson|power` KS = `0.0766` ($p < 10^{-10}$), `nb2|power` `0.0215` ($p=0.011$), `nb2_het|rate_logistic` **`0.0165` ($p=0.095$)**.

### 5.4 Spatial Autocorrelation Models (Brazil AIDS 2010)

| Model | $\ell(\text{power})$ | $\ell(\text{quad})$ | $\ell(\text{pw})$ | $\ell(\text{rl})$ | LRT$_q$ | LRT$_{\text{rl}}$ | $\hat{\beta}_2$ (quad) | Moran's $I$ (`rl`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Non-spatial `nb2_het` | −5317.66 | −5309.49 | −5302.58 | −5300.67 | 16.34 | 33.98 | −0.0313 ± 0.007 | +0.0725 ($z=+9.39$) |
| 27-UF Fixed Effects | −5082.68 | −5069.99 | −5070.12 | −5069.81 | 25.38 | 25.74 | −0.031 ± 0.006 | +0.0401 ($z=+5.21$) |
| `lrGP50` | −5053.85 | −5036.91 | −5037.13 | −5036.17 | 33.88 | 35.36 | −0.033 | +0.0170 |
| `lrGP100` ($\ell=502$ km) | −5040.93 | −5021.94 | −5022.00 | −5021.09 | 37.98 | 39.68 | −0.034 ± 0.005 | +0.0095 |
| `lrGP200` | −5030.50 | −5010.01 | −5010.05 | −5009.08 | 40.98 | 42.84 | −0.033 | +0.0033 |
| **`lrGP400`** | **−5028.41** | **−5006.92** | **−5005.93*** | **−5005.69** | **42.98** | **45.44** | **−0.0327 ± 0.0044** | **−0.0027** |
| `lrGP600` (beyond $M=400$) | −5029.30 | −5007.17 | — | −5005.77 | 44.26 | 47.06 | −0.031 | — |
| `CAR-delaunay` ($\rho\approx0.997$) | −5029.85 | −5014.01† | −5013.36 | −5012.35 | 31.68 | 35.00 | −0.034 | −0.0120 ($z=-1.53$) |

*\*Rescanned at `lrGP100` optimal $x_c = 160{,}689$ (`LRT = 44.96`; using non-spatial $x_c = 195.7\text{k}$ gave `−5006.57`). †Polished warm-start from `lrGP400`; earlier unpolished run stopped at `−5016.24`. Note: `CAR-del rate_logistic` hits the upper bound `logit_rho = 6.8` (`rho = 0.99889`, effectively intrinsic ICAR), and `stage1` `M400_cubic` (`−5014.40`) is superseded by `stage1c_polish` `lrGP400_cubic_polished` (`−5006.92`, `b3 = 0.0000`).*
- **Homoscedastic check inside `lrGP400`:** `lrGP400h` gives `power = -5030.03`, `quad = -5015.71` (`LRT = 28.64`), `rl = -5014.62` (`LRT = 30.82`) — heteroscedastic $\gamma_1 = -0.429 \pm 0.089$ ($z=-4.83$) improves `rate_logistic` by $\Delta\ell = +8.93$ (`LRT = 17.86`).
- **Length-scale sensitivity (`lrGP100`):** $\ell = 250.8 / 501.5 / 1003.1\text{ km}$ yields $\beta_2 = -0.0339 / -0.0338 / -0.0329$ and `LRT_q = 39.16 / 37.98 / 36.53` (invariant to $0.001$ over a $4\times$ length-scale range!).
- **Jensen marginal-variance bias check:** `lrGP400` $v_i = \sigma_{\text{sp}}^2 \|Z_i\|^2$ has `mean=0.323, std=0.009`, `slope(0.5*v_i, log x) = -0.00038`, `quad = +0.00018` ($<1.2\%$ of $\beta_2$). `CAR-del` Hutchinson 200-probe check: `corr(v_i, log x) = -0.007`.
- **Note on `CAR-del` dispersion trade-off:** at $\rho \to 0.999$, per-node random effects $u_i$ partially absorb individual overdispersion, pulling `g1` down (`−1.20` polished quad, `−1.16` `rl`) vs well-conditioned `lrGP400` (`−0.429`).
- **Local slope $\beta(x)$ in `lrGP400` vs non-spatial `nb2_het`:** see `fig1_brazil_aids_2010.png` (Panel B); `nb2_het` `rate_logistic` peaks at $\beta \approx 1.461$ near $50\text{k}$, falling to $1.054$ ($2\text{k}$), $1.042$ ($1\text{M}$), $1.006$ ($5\text{M}$); `lrGP400` `rate_logistic` peaks near $\sim 1.36$ at $30\text{k}\text{–}50\text{k}$ and declines smoothly to $\sim 1.01$ above $5\text{M}$.
- **Within-macro-region fits (`nb2_het`):** North ($n=449$, 301 zeros) $\beta_2 = +0.0157$ (LRT 0.36); Northeast ($n=1{,}794$) $-0.0199$ (1.93); Southeast ($n=1{,}668$) $-0.0350$ (15.53, RL 19.53); South ($n=1{,}188$) $-0.0601$ (8.68, RL 10.11); Center-West ($n=466$) $-0.0343$ (2.66).

---

## 6. Temporal Stability (Brazil AIDS 1996–2012) & Cross-Indicator / Cross-Country Comparison

### 6.1 Brazil AIDS 1996–2012 Panel (`GP100`, plus `CAR-del` on 17-yr pooled)

| Window | $n$ | Zeros % | Deaths | `NB2h LRT` q / pw / rl | `GP100 LRT` q / pw / rl | `xc_rl` (NS / GP100) | `GP100 b2` | `ZI dLL` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1996 | 4,974 | 77.1% | 14,944 | 0.2 / 38.4 / **73.7** | 1.3 / 12.2 / **23.2** | 107k / 241k | −0.012 | −0.00 |
| 2000 | 5,507 | 77.8% | 10,656 | 20.4 / 47.4 / **63.7** | 19.7 / 23.8 / **25.9** | 92k / 132k | −0.042 | — |
| 2005 | 5,564 | 71.9% | 11,033 | 6.7 / 13.9 / **52.6** | 14.4 / 8.5 / **23.7** | 83k / 94k | −0.027 | −0.00 |
| 2008 | 5,564 | 68.4% | 11,796 | 12.9 / 30.6 / **41.3** | 26.0 / 29.2 / **30.1** | 78k / 76k | −0.029 | — |
| 2009 | 5,565 | 67.7% | 12,045 | 14.0 / 29.3 / **37.1** | 31.7 / 33.8 / **36.6** | 72k / 58k | −0.030 | — |
| 2010 | 5,565 | 67.4% | 12,105 | 16.3 / 30.2 / **34.0** | 38.0 / 37.9 / **39.7** | 79k / 59k | −0.034 | +0.17 |
| 2011 | 5,565 | 66.9% | 12,087 | 13.1 / 26.9 / **36.3** | 23.3 / 24.8 / **27.0** | 83k / 78k | −0.026 | — |
| 2012 | 5,565 | 66.6% | 11,867 | 19.4 / 28.0 / 23.7 | **32.6** / 30.3 / 32.0 | 87k / 62k* | −0.031 | +0.26 |
| **Pool 2006–10** | 5,565 | 38.8% | 58,295 | 0.9 / 18.9 / **59.6** | 38.3 / 50.5 / **54.9** | 80k / 66k | −0.025 | +0.04 |
| **Pool 1996–12** | 5,565 | 21.4% | 196,075 | 9.0 / 46.1 / **91.1** | 22.3 / 43.9 / **51.4** | 97k / 105k | −0.019 | +0.31 |

*\*In 2012 `GP100`, lower asymptote $r_0$ hit the parameter lower bound (boundary-seeking small-city floor); non-spatial 2012 gives $r_0 = 1.39$/100k, $r_1 = 9.84$/100k. **Full 5,565-node CAR-delaunay on Pool 1996–2012:** `power = -13,376.30`, `quadratic = -13,368.22` (`LRT=16.18`), **`rate_logistic = -13,349.31` (`LRT=53.98`, +37.8 over quad!)**, conditional $r_0 = 0.97 \to r_1 = 6.90$/100k/yr, $x_c = 91{,}500$.*

### 6.2 Other Indicators & Second Country (Brazil Ext/GDP, US County COVID-19, US MSAs)

| Dataset | $N$ | Zeros % | $\hat{\beta}_{\text{pow}}$ (sp) | Spatial LRT (q / pw / rl) | `b2` (sp / NS*) | Non-spatial `nb2_het` shape (`r0 -> r1`/100k; `xc`) | `ZI dLL` |
|---|---:|---:|---:|---:|---:|---|---:|
| BR Ext 2000 | 5,507 | 11.7% | 1.102 | 0.0 / 6.1 / **19.4** | — | Mild rising step: `46.0 -> 85.0`, `xc=85k` | — |
| BR Ext 2010 | 5,565 | 5.0% | 1.061 | 2.3 / 2.4 / **12.5** | — | Mild rising step: `63.5 -> 81.1`, `xc=50k` (`CAR q=6.23`) | **+4.41** |
| BR Ext 2012 | 5,565 | 3.6% | 1.038 | 1.1 / 5.0 / **15.9** | — | Mild rising step: `71.9 -> 82.1`, `xc=52k` | — |
| US COVID May20 | 3,112 | 53.1% | 1.255 | 10.3 / **13.1** / 10.8 | +0.051* | Convex urban penalty: `5.3 -> 39.5`, `xc=592k`† | **+15.33** |
| US COVID Jul20 | 3,112 | 37.3% | 1.191 | 12.5 / **20.5** / 14.7 | +0.033* | Convex urban penalty: `15.1 -> 66.3`, `xc=464k`† | — |
| US COVID Oct20 | 3,112 | 15.3% | 1.076 | 16.0 / 29.8 / **35.1** | +0.027* | Urban penalty easing: `42.5 -> 80.7`, `xc=429k` | — |
| US COVID Dec20 | 3,112 | 2.9% | 0.954 | 8.7 / 32.2 / **34.5** | +0.025* | **U-shape flip:** `155.1 -> 96.0` (`CAR q=11.47, b2=+0.016`) | **+35.27** |
| US COVID Dec21 | 3,112 | 1.5% | 0.919 | 4.9 / 36.6 / **41.8** | −0.008* | **Rural penalty:** `347.3 -> 210.6`, `xc=63k` | — |
| US COVID Dec22 | 3,112 | 1.1% | 0.917 | 7.0 / 30.5 / **37.6** | −0.009* | **Rural penalty:** `468.0 -> 290.8`, `xc=65k` | — |
| BR GDP 2010 (cont.) | 5,565 | 0% | 1.104 | 116.6 / **139.4** / 124.2 | **+0.0340 ± 0.0032** | **Strong U-shape**, kink `11,612` (`0.986 -> 1.194`) | n/a |
| USA Roads 2013 | 338 | 0% | 0.831 | 1.85 / 1.18 / 1.62 | −0.0070 ± 0.0051 | **Constant power law** | n/a |
| USA GDP 2013 | 381 | 0% | 1.131 | 2.63 / **15.19** / 10.37 | +0.0117 ± 0.0073 | Near power-law; small-MSA kink `107k` (Casper/Columbus) | n/a |

*\*US COVID `b2` column reports non-spatial `nb2_het` `b2`; `GP120` reduces Moran's $I$ from `0.281–0.507` to `0.082–0.158` (still positive), which is why we also verified `US COVID Dec 2020` with full 3,112-node `CAR-delaunay` (`b2 = +0.0162`, `LRT = 11.47`). †In `GP120`, early US waves (May/Jul 2020) push `rate_logistic` `xc` to `74.2M` / `9.9M` (approaching an unbounded convex curve over the observed county range); table shows non-spatial `nb2_het` `r0 -> r1; xc`.*

---

## 7. Validation: Spatial Block CV, Block Bootstrap, SBC & Convergence

### 7.1 Spatial Block Cross-Validation ($\Delta\text{OOS}\,\ell$ vs `power`)
- **Brazil AIDS 2010:** `rate_logistic` wins **4/4**: `UF-27` **`+10.6 ± 10.5`** (vs `pw +10.4`, `spl5 +9.0`, `quad +2.8`); `KM-10` **`+14.5 ± 8.3`** (`quad +4.3`); `KM-20` **`+11.0 ± 9.6`** (`quad +1.2`); `KM-40` **`+10.2 ± 10.1`** (`quad +1.0`).
- **US COVID 50-state CV:** `Dec 2020` **`rate_logistic +21.6 ± 14.3`** (`spl5 +19.9`, `pw +18.0`, `quad +12.3`); `May 2020` `pw +5.6 ± 16.8`, `quad −2.4`, `rl −3.0` (high inter-state heterogeneity during initial coastal wave).

### 7.2 Spatial Block Bootstrap (Brazil AIDS 2010, $B = 250$ each)
- **27-UF blocks:** $\hat{\beta}_2 = -0.0309$ $[-0.0424, -0.0108]$ (`frac < 0 = 1.000`), $\Delta\beta@200\text{k} = -0.321$ $[-0.406, -0.196]$, $x_{c,\text{rl}} = 81{,}339$ $[55{,}002, 154{,}598]$.
- **30-$k$-means blocks:** $\hat{\beta}_2 = -0.0318$ $[-0.0475, -0.0086]$ (`frac < 0 = 0.992`), $\Delta\beta@200\text{k} = -0.321$ $[-0.423, -0.193]$, $x_{c,\text{rl}} = 78{,}570$ $[49{,}933, 157{,}035]$.

### 7.3 Simulation-Based Calibration (SBC) & Parametric Bootstrap
- **Non-spatial $H_0$ (`power` NB2-het, $B=50,100,150,200$):** $q_{95}$ converges smoothly: `quad` $2.87 \to 2.88 \to 2.89 \to 2.95$ (obs $16.34$, $p_{\text{boot}} = 0.0050$); `pw-Davies` $6.00 \to 5.19 \to 5.43 \to 5.50$ (obs $30.16$, $p_{\text{boot}} = 0.0050$); `rl` $3.34 \to 3.73 \to 3.69 \to 3.87$ (obs $33.98$, $p_{\text{boot}} = 0.0050$).
- **Spatial $H_0$ naive non-spatial test ($\sigma_{\text{sp}} = 0.748$, $B=80$):** **FPR at nominal 5% $\chi^2$ = `37.5%` (`quad`, $q_{95} = 13.22$) and `36.2%` (`rl`, $q_{95} = 26.84$)**; even against this inflated null, Brazil AIDS 2010 achieves $p_{\text{naive}} = 0.0370$ (`3/81`).
- **Planted $H_1$ (`rate_logistic` NB2-het, $B=80$):** unbiased recovery across all 6 parameters ($r_0$: $-1.471$ vs $-1.478 \pm 0.134$; $r_1$: $+0.155$ vs $+0.159 \pm 0.074$; $x_c$: $78{,}714$ vs median $78{,}117$, IQR $[68.1\text{k}, 89.1\text{k}]$; $\gamma_1$: $-0.291$ vs $-0.293 \pm 0.050$); **power = `1.000` (`rl`), `0.988` (`quad`)**.

### 7.4 Convergence Tables (+ One Step Beyond)

| Check | Progression | Key Metric |
|---|---|---|
| Optimizer tol (`nb2_het rl`) | `gtol`: $10^{-5} \to 10^{-7} \to 10^{-9} \to 10^{-11}$ | $\ell$ varies by **$1.26\times 10^{-7}$**; $x_c$: $78{,}715.6 \to 78{,}713.7$ |
| Piecewise softplus $\tau$ | $0.5 \to 0.2 \to 0.05 \to 0.01 \to 0.0$ | $\ell$: $-5303.95 \to -5303.12 \to -5302.68 \to -5302.60 \to -5302.58$ |
| Spline knots $K$ (`nb2_het`) | $3 \to 4 \to 5 \to 6 \to 8 \to 12$ | AIC min $K=5$ (`10616.6`), BIC min $K=4$ (`10658.2`); $\beta(30\text{k}\text{–}1\text{M})$ stable across $K=5\text{–}12$ |
| Spatial GP knots $M$ | $50 \to 100 \to 200 \to 400 \to \mathbf{600}$ | $\ell_{\text{rl}}$: $-5036.17 \to -5021.09 \to -5009.08 \to -5005.69 \to \mathbf{-5005.77}$ (diff `0.08`!) |
| Laplace vs IS ($M=100$) | $S$: $100 \to 400 \to 1600 \to \mathbf{4000}$ | $\hat{\ell}_{\text{IS}} - \hat{\ell}_{\text{Lap}}$: $+0.055 \to +0.061 \to +0.065 \to \mathbf{+0.0538 \pm 0.0062}$ (ESS `86.5%`) |
| Laplace vs IS ($M=400$, $S=400$) | `power` / `rate_logistic` | Diff $+0.14 \pm 0.04$ (ESS `58.8%`) / $+0.18 \pm 0.04$ (ESS `62.7%`); LRT diff `0.04` |
| SBC bootstrap size $B$ | $50 \to 100 \to 150 \to 200$ | `q95_quad`: $2.87 \to 2.88 \to 2.89 \to 2.95$ |

---

## 8. Figures

- `figures/fig1_brazil_aids_2010.png`: per-capita rate fits, local slope $\beta(x)$ (non-spatial vs `lrGP400` + 95% UF block-boot band), and zero-count calibration across 8 size bins.
- `figures/fig2_panel_and_multicountry.png`: Brazil AIDS 1996–2012 $\beta(x)$ stability, non-spatial vs spatial LRT across all 9 datasets, and normalized per-capita shape comparison (showing sign reversal in US COVID-19 and U-shape in BR GDP).
- `figures/fig3_ablation_profile_cv.png`: zero-dropping ablation reproducing Leitão (2016), piecewise breakpoint profile log-likelihood (vs Barthelemy 2019 $P_c=10{,}090$), and spatial block CV.
- `figures/fig4_convergence_and_sbc.png`: `lrGP` knot convergence ($M=50\text{–}600$), SBC non-spatial vs spatial-$H_0$ false-positive inflation (note: `spatial H0` bars calibrate the naive **non-spatial** LRT, not `lrGP400`), and Laplace vs Importance Sampling check ($S=100\text{–}4{,}000$).

---

## 9. Weakest Step & Limitations

1. **Unmeasured rural reporting/underdiagnosis bias & absence of covariates:** We cannot separate genuine lower HIV/AIDS transmission in small Brazilian municipalities from possible lower diagnostic capacity or cause-of-death attribution on death certificates in rural towns (which could inflate the apparent rural-to-urban step $r_0 \to r_\infty$ without being an intrinsic urban scaling mechanism). Commuting-network flows (Loureiro et al. 2025) and socioeconomic/age covariates were not included.
2. **Residual spatial autocorrelation in US county COVID-19 `GP120`:** `GP120` reduced Moran's $I$ from `0.281–0.507` to `0.082–0.158` (still nonzero); we verified the key inversion-point curvature (`Dec 2020`) independently using full 3,112-node `CAR-delaunay` ($\beta_2 = +0.0162$, LRT $= 11.47$), but did not run full `CAR` on all 6 US snapshots.
3. **Cross-sectional vs longitudinal interpretation:** Per Marquis & Barthelemy (2026), our varying cross-sectional $\beta(x)$ characterizes the distribution across municipalities at fixed census boundaries, not the trajectory of an individual growing city.
4. **Scope:** Other series from Leitão (2016) / Barthelemy (2019) (e.g., UK train stations, OECD patents, EU cultural indicators) lack zero-complete municipal raw counts with coordinates in our open repositories and were not tested; Finance & Cottineau (2018) full text was paywalled (abstract only).
5. **Small-sample dispersion trade-off in `CAR`:** Near $\rho \to 0.999$, node-level CAR effects partially substitute for individual-level NB dispersion $\gamma_1$, which is why our primary spatial inference relies on the better-conditioned, IS-verified `lrGP400`/`lrGP600` (with `CAR` as a graph-based cross-check).

---

## 10. Reproduction

All processed datasets (`data/`, 1.47 MB) and scripts are self-contained offline inside `submission/PC-006728/`. To regenerate every table, JSON output, and figure (single CPU thread per process; Stage 1/2A/2B/3 can also run in parallel across 4 cores):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -u submission/PC-006728/run_stage1.py          # -> results/stage1_brazil_aids_2010.json (note: stage1b adds regions/lrGP600/IS/CAR polish)
python3 -u submission/PC-006728/run_stage1b.py         # updates stage1_brazil_aids_2010.json
python3 -u submission/PC-006728/run_stage1_polish.py   # -> results/stage1c_polish.json (~8 min)
python3 -u submission/PC-006728/run_stage2a_fast.py    # -> results/stage2a_aids_panel.json (~8 min)
python3 -u submission/PC-006728/run_stage2a_pool_car.py # -> results/stage2a_pool_car.json (~7.5 min)
python3 -u submission/PC-006728/run_stage2_partB.py    # -> results/stage2b_ext_us_cont.json (~29 min)
python3 -u submission/PC-006728/run_stage3_fast.py     # -> results/stage3_cv_boot_sbc_conv.json (~23 min)
python3 -u submission/PC-006728/make_figures.py        # -> figures/fig1..fig4.png (~3 s)
```
*(To rebuild `data/` from raw upstream GitHub downloads: `python3 submission/PC-006728/prepare_data.py`, checksums in `data/data_manifest.json`.)*
