# PC-003270: Long-Term Relation Between Geomagnetic Dipole Strength and Reversal Rate Across the Mesozoic and Cenozoic (0.05–252 Ma)

## 1. Executive Summary & Main Answer

We evaluate whether intervals of more frequent geomagnetic polarity reversals exhibit smaller mean or median dipole moments across **both the Mesozoic and Cenozoic eras (0.05–252 Ma, and marine-magnetic-anomaly-constrained 0.05–171 Ma)** under uniform quality selection, hierarchical study/temporal averaging, recording-material stratification, exact Bayesian changepoint modeling, exact Bayesian model comparison, and autocorrelation-preserving null inference. We analyze **both** major independent global absolute paleointensity compilations—**PINT v8.2.0** (3,912 entries in 0.05–252 Ma; 3,450 non-transitional with valid dipole moments across 242 studies) and the **Borok–Munich Absolute Paleointensity Database (2025-03-01)** (3,885 entries aligned to $\ge 0.05\text{ Ma}$; 3,252 non-transitional across 242 studies, after explicitly removing 761 Holocene $<0.05\text{ Ma}$ entries to match PINT's 50 ka floor)—against **GPTS2020** (Ogg 2020 / `GTS2020b`, 595 strict polarity reversals over 0–252 Ma) and **Macrostrat/GTS2012** (372 subchrons over 0–170.76 Ma).

### Direct Answer to `still_open`

**No: under consistent quality selection and uniform hierarchical averaging across both eras (0.05–252 Ma and 0.05–171 Ma), more frequently reversing intervals do NOT have robustly smaller mean or median dipole moments in the combined absolute paleointensity record of either database.** Instead, our dual-database analysis resolves the decades-long contradiction between prior studies (Ingham et al. 2014; Kulakov et al. 2019; Eid et al. 2022; Chi et al. 2025; Bristol et al. 2026) into **four quantified mechanisms**:

1. **Combined-record null / positive association across 0.05–252 Ma, driven by a ~3.5–6.0 Ma young-record dipole high**:
   - In **PINT v8.2.0** (0.05–252 Ma), study-cluster Spearman correlations $\rho_{\text{cl}}(R_{10}, M)$ are **positive or null** at every quality tier: $+0.205$ (`All`, 95% study-bootstrap CI $[+0.074, +0.332]$), $+0.200$ (`QPI >= 3`, $[+0.040, +0.350]$), $+0.152$ (`QPI >= 4`, $[-0.031, +0.323]$, Ebisuzaki phase-surrogate $p_{\text{phase}} = 0.150$), $+0.087$ (`QPI >= 5`, $[-0.149, +0.308]$, $p_{\text{phase}} = 0.359$), and $-0.024$ (`QPI >= 6`, $[-0.310, +0.268]$, $p_{\text{phase}} = 0.857$). **Borok–Munich (2025-03-01)** shows the identical pattern (`T+ N >= 5, RSE <= 10%`: $\rho_{\text{cl}} = +0.127$ $[-0.075, +0.324]$, $p_{\text{phase}} = 0.121$; `RSE <= 5%`: $+0.012$ $[-0.222, +0.257]$, $p_{\text{phase}} = 0.921$).
   - **Reversal-rate regime means** (study-cluster averages, units $10^{22}\text{ A m}^2 = 10\text{ ZAm}^2$): in PINT `QPI >= 4`, High-reversal intervals ($R_{10} > 3.5\text{ /Myr}$: mean $5.92$ $[5.45, 6.39]$, median $5.80$) are statistically indistinguishable from the Cretaceous Normal Superchron (CNS, $R=0$: mean $6.19$ $[5.04, 7.62]$, median $5.21$; Mann–Whitney $p = 0.662$) and from Low-reversal intervals ($0 < R_{10} \le 1.5\text{ /Myr}$: mean $5.76$ $[4.59, 7.45]$, $p = 0.436$). Borok–Munich `T+ N >= 5, RSE <= 10%` agrees identically (CNS $5.68$ $[4.52, 7.20]$ vs. High $5.65$ $[5.17, 6.20]$, $p = 0.527$).
   - Removing the oversampled 0–5 Ma interval (54.7% of all PINT sites, combining high $R_{10} \approx 4.4\text{ /Myr}$ with high dipole strength) or applying **equal-time binning** ($\Delta T = 10, 15\text{ Myr}$) flips the point estimate weakly negative in the combined record, but **never achieves autocorrelation-safe significance** across strict quality tiers (`PINT QPI >= 4`, 5–252 Ma: $\rho_{\text{cl}} = -0.129$ $[-0.341, +0.084]$, $p_{\text{phase}} = 0.241$; 10-Myr equal-time bins: $\rho = -0.196$, exact cyclic-shift $p_{\text{cyc}} = 0.395$; Borok–Munich `T+ N >= 5, RSE <= 10%`, 10-Myr bins: $\rho = -0.033$, $p_{\text{cyc}} = 0.944$). Excluding **both** 0–5 Ma and the CNS (`5–171 Ma excl. CNS`) collapses PINT `QPI >= 3..6` to noise ($\rho_{\text{cl}} \in [-0.082, +0.043]$, all $p_{\text{phase}} \ge 0.172$). In Borok–Munich `5–171 Ma excl. CNS`, the combined `T+ N >= 5, RSE <= 10%` subset is slightly negative ($\rho_{\text{cl}} = -0.225$ $[-0.448, +0.063]$, $p_{\text{naive}} = 0.092$, $p_{\text{phase}} = 0.042$—an artifact of a platykurtic single-wave null over 5–171 Ma; `RSE <= 5%`: $-0.374$ $[-0.664, -0.002]$, $p_{\text{phase}} = 0.365$), but material stratification proves this is driven **100% by Glass+SingleCrystal** ($\rho_{\text{cl}} = -0.675$, $n=16$ clusters), while **Borok–Munich Volcanic/WR `5–171 Ma excl. CNS` collapses to $+0.036$ $[-0.323, +0.386]$ ($p_{\text{phase}} = 0.853$, $p_{\text{naive}} = 0.834$)**.

2. **Exact Bayesian changepoint misalignment, empirical power bounds & rejection of global reversal-rate models**:
   - Exact dynamic-programming (DP) Normal–Inverse–Gamma changepoint modeling on cluster-mean $\ln M$ across 0.05–252 Ma finds decisive evidence for changepoints in PINT `QPI >= 3..4` ($BF(K>1\text{ vs }K=1) = 178\text{--}706$) and **strong to decisive** evidence in Borok–Munich ($BF = 21\text{--}388$), **but the dominant changepoint sits at ~3.5–6.0 Ma (expected changepoint count in 0–10 Ma $= 1.45\text{--}1.90$ under an index-uniform prior, and cleanly $0.62\text{--}1.02$ under a continuous-time $\Delta t$-weighted partition prior), NOT at the CNS boundaries** (expected changepoint count within $83.65 \pm 5\text{ Ma}$ is $0.00\text{--}0.07$, and within $120.96 \pm 5\text{ Ma}$ is $0.01\text{--}0.12$, across both priors for combined and PINT Volcanic subsets). In the 65–200 Ma Mesozoic window at study-cluster level, the exact DP posterior favors **no changepoint at all** ($K=1$, $BF(K>1\text{ vs }K=1) = 0.08$ at `QPI >= 3` and $0.24$ at `QPI >= 4`).
   - **Empirical CNS power calibration**: Monte Carlo simulations on the actual PINT `QPI >= 4` cluster ages ($n=174, n_{\text{CNS}}=31$) with empirical cluster residual noise ($\sigma_{\ln M} = 0.454$; full unconditioned scatter $0.520$) establish $\ge 80\%$ power to detect large global CNS boosts ($\ge 1.65\times$ at $\sigma=0.454$, or $\sim 1.7\text{--}2.0\times$ at $\sigma=0.52$), decisively ruling out a $2\times$ global CNS surge, while showing **low power** ($10\text{--}47\%$) for subtle $+25\%\text{--}+40\%$ CNS shifts against current cluster variance.
   - Exact Zellner–Siow Cauchy $g$-prior Bayes factors (confirmed by BIC) **strongly disfavor** both a universal linear reversal-rate law ($H_1: \ln M \sim R$, $\log BF_{10} = -2.81$ in PINT `QPI >= 4`, $-2.67$ in Borok–Munich `T+ N >= 5, RSE <= 10%`, i.e., $BF_{01} \approx 14\text{--}17$ in favor of a constant field) and a universal CNS-only step ($H_2$, $\log BF_{10} = -2.49$ to $-2.67$, $BF_{01} \approx 12\text{--}14$). Instead, the highest posterior probability model in **both** databases is the **material-by-reversal-rate interaction model with a $<5\text{ Ma}$ step** ($H_7$: posterior probability $0.688$ in PINT `QPI >= 4` [$\log BF_{10} = +3.53$]; $0.876$ in Borok–Munich `T+ N >= 5, RSE <= 10%` [$\log BF_{10} = +7.02$]; and $0.971$ in Borok–Munich `5–252 Ma` [$\log BF_{10} = +5.12$]).

3. **Sharp recording-material dichotomy across both eras (Crystallized Whole-Rock vs. SD-Favoring Glass/Single Crystals)**:
   - **Crystallized volcanic/whole-rock** (76.9% of PINT non-T sites, 79.8% of Borok–Munich non-T sites after accurately parsing baked contacts/porcellanites/sediments across `ROCKGROUP`/`ROCKTYPE`/`ROCKFORM`) exhibits **no inverse association with reversal rate in either era**: across 0.05–252 Ma it is *positively* correlated ($\rho_{\text{cl}} = +0.291$ $[+0.091, +0.470]$ in PINT `QPI >= 4`; $+0.375$ $[+0.131, +0.570]$ in Borok–Munich `T+ N >= 5, RSE <= 10%`), and after removing 0–5 Ma (`5–252 Ma`) or controlling for `<5 Ma` in 1-way REML mixed-effects models `(1 | study)`, its slope is **statistically indistinguishable from zero across every database and tier** (PINT `QPI >= 4` Volc-only `5–252 Ma`: $\rho_{\text{cl}} = +0.048$ $[-0.207, +0.272]$, REML $\beta_{R,\text{Volc}} = -0.0217$, $p = 0.565$; Borok–Munich `T+ N >= 5, RSE <= 10%`: $\rho_{\text{cl}} = +0.166$ $[-0.149, +0.425]$, REML $\beta_{R,\text{Volc}} = -0.0046$, $p = 0.908$; Mesozoic `65–200 Ma`: PINT `QPI >= 4` $\rho_{\text{cl}} = +0.072$ $[-0.298, +0.391]$, Borok–Munich $+0.269$ $[-0.184, +0.656]$).
   - **Single-domain-favoring non-whole-rock recorders (`Glass/SBG` + `SingleCrystal`)**, by contrast, show a **strong negative reversal-rate slope** ($\beta_{R,\text{Glass+SCP}} = -0.158$ to $-0.184\text{ Myr/rev}$ in REML, corresponding to a $\sim 15\text{--}17\%$ decrease in geometric-mean dipole moment per $+1\text{ rev/Myr}$; PINT `QPI >= 4` `5–252 Ma`: $\rho_{\text{cl}} = -0.699$ $[-0.849, -0.089]$; Borok–Munich `T+ N >= 5, RSE <= 10%` `5–252 Ma`: $\rho_{\text{cl}} = -0.653$ $[-0.872, -0.310]$, $p_{\text{phase}} = 0.049$; and `5–171 Ma excl. CNS`: $\rho_{\text{cl}} = -0.675$ $[-0.926, -0.409]$). The REML `R × Material` slope contrast $\Delta\beta_R = \beta_{R,\text{Glass+SCP}} - \beta_{R,\text{Volc}}$ is consistently negative across all five models ($-0.079$ to $-0.156$, reaching $p = 0.015$ in PINT `QPI >= 4` site-REML and $p = 0.0048$ in Borok–Munich `T+ N >= 5, RSE <= 10%` cluster-REML; $p = 3.60 \times 10^{-4}$ over `5–252 Ma`).
   - **Critical provenance limitation & lab-dropout ablation**: 100% of `SingleCrystal` entries in PINT v8.2.0 (30 sites, 5 study-age clusters across 252 Myr) derive from **4 papers by a single research group** (Tarduno/Cottrell/Smirnov 2000–2005), and **`97.7%–99.4%`** of screened PINT `Glass/SBG` (`85/87` at `QPI >= 4`; `327/329` at `QPI >= 3`) plus **`98.1%` (`52/53`)** of screened Borok–Munich `Glass/SBG` (`53/53 = 100%` SIO including Gee et al. 2000) derive from **a single research group** (Tauxe et al. 1993–2021, with overlapping DSDP/ODP compilations). Dropping all Tarduno and Tauxe references from `5–252 Ma` completely collapses the combined negative correlation to **zero or slightly positive** in both databases (PINT `QPI >= 4`: $\rho_{\text{cl}} = +0.031$ $[-0.209, +0.254]$, $p_{\text{phase}} = 0.679$; Borok–Munich `T+ N >= 5, RSE <= 10%`: $\rho_{\text{cl}} = +0.182$ $[-0.094, +0.422]$, $p_{\text{phase}} = 0.212$). Augmenting PINT v8.2.0 with newly published 2025–2026 screened sites (Chi et al. 2025 Hainan mid-CNS baked sediments, both uncorrected and cooling-rate-corrected, plus Bristol et al. 2026 post-CNS Deccan flows) strengthens the `5–252 Ma` negative correlation within the SD+Baked subset ($\rho_{\text{cl}} = -0.584$ uncorrected / $-0.549$ cooling-rate-corrected, $p_{\text{phase}} = 0.089\text{--}0.105$) while leaving the combined 0.05–252 Ma record statistically indistinguishable from zero ($\rho_{\text{cl}} = +0.132$ $[-0.049, +0.305]$; `5–252 Ma`: $-0.150$ $[-0.365, +0.063]$, $p_{\text{phase}} = 0.175$).

4. **Previously unreported QPI material-enrichment mechanism reconciling all prior conflicting papers**:
   - In PINT v8.2.0, `SingleCrystal` records carry a median `QPI = 5.5` (passing `QAGE=100%`, `QALT=100%`, `QMD=76.7%`, `QTRM=63.3%`, `QSTAT=56.7%`), whereas `Volcanic/Whole-rock` and `Glass/SBG` carry median `QPI = 3.0` (`Glass/SBG` passes `QDIR` at only $0.5\%$ and `QTRM` at $1.9\%$). Because 16 of 30 `SingleCrystal` sites (and 100% of those passing `QPI >= 5`) sit inside the CNS, **raising the PINT QPI threshold from `>= 0` to `>= 5` to `>= 6` mechanically inflates the CNS SingleCrystal share from $6.2\% \to 25.4\% \to 57.7\%$ (vs. $0.0\%$ outside the CNS at `QPI >= 5`)**, driving the unstratified CNS mean up from $5.97 \to 7.94 \to 10.29 \times 10^{22}\text{ A m}^2$ while the Volcanic/WR CNS mean stays flat ($5.08 \to 5.45 \times 10^{22}\text{ A m}^2$ through `QPI >= 5`).

---

## 2. Literature Positioning & Source Provenance

We strictly distinguish **full texts opened and read** from **verified abstracts/metadata** (publisher PDFs gated by paywall or anti-bot challenges were not bypassed):

- **Full texts opened and read**:
  - **Chi, Lhuillier, Meng, Zhang & Shcherbakov (2025)**, *Geophys. Res. Lett.* 52, e2025GL116894 (`10.1029/2025GL116894`, open-access PDF via LMU Munich): Reports 6 mid-CNS (~104.6 Ma) baked-sediment sites from Hainan ($94.8 \pm 11.0\text{ ZAm}^2$ uncorrected; $69\text{--}100\text{ ZAm}^2$ after 6–18% cooling-rate correction; Table 1). Demonstrates that in the Borok–Munich database during the CNS, crystallized volcanic rocks ($45.1 \pm 15.8\text{ ZAm}^2$, $N=26$ under strict $N_{\text{int}}\ge 5, \text{RSE}\le 5\%$) diverge significantly ($p = 10^{-3}\text{--}10^{-13}$) from single crystals ($122.7 \pm 12.9$), glasses ($106.5 \pm 35.7$), and baked sediments ($93.0 \pm 10.4$), and explicitly concludes that the combined 22-site strict dataset *"leaves open the question of the dependency between geomagnetic dipole strength and reversal frequency."*
  - **Huang, Tarduno, Yang, Bono et al. (2026)**, *Nat. Commun.* 17:10599 (`PMC13645726`): Late Permian (~260 Ma) Emeishan gabbro plagioclase single-crystal paleointensity ($4.1 \pm 0.7 \times 10^{22}\text{ A m}^2$), documenting systematic inconsistencies and multidomain low-field bias across bulk basalt datasets relative to single-crystal records (Permian scope only).
  - **PINT v8.0.0 Column Documentation** (`PINT_column_headings_v800.pdf`, `pintdb.org`): Confirms units of $10^{22}\text{ A m}^2$ ($= 10\text{ ZAm}^2$) for `VDM`, `VADM`, and `VDM/VADM`, and polarity coding (`N`, `R`, `T`, `O`).
- **Verified abstracts, metadata, and cross-references**:
  - **Ingham, Heslop, Roberts, Hawkins & Sambridge (2014)**, *J. Geophys. Res. Solid Earth* 119, 5290–5304 (`10.1002/2014JB010947`): Bayesian transdimensional changepoint analysis of pre-QPI PINT; found no statistically significant link between reversal frequency and paleointensity.
  - **Kulakov et al. (2019)**, *J. Geophys. Res. Solid Earth* 124, 9999–10022 (`10.1029/2018JB017287`): Quality-screened QPI-PINT compilation restricted to **65–200 Ma**; changepoint and rank tests distinguished highest dipole moments in the CNS vs. lower moments in the Jurassic hyperactivity interval.
  - **Bono et al. (2022)**, *Geophys. J. Int.* 229, 522–545 (`10.1093/gji/ggab490`) & *Geophys. Res. Lett.* (`10.1029/2022GL100898`, MCADAM): PINT v8.0.0 release with QPI scores and 4-Ga continuous dipole model; noted broadly comparable Mesozoic and Cenozoic medians without a joint reversal-rate/material/clustering reconciliation.
  - **Eid, Lhuillier, Shcherbakov & Shcherbakova (2022)**, *Geophys. J. Int.* 230, 1132–1146 (`10.1093/gji/ggac112`): Analyzed the Borok–Munich API database over **0–155 Ma** under strict Thellier+pTRM and Perrin–Shcherbakov criteria; found no robust dipole-moment vs. reversal-frequency correlation, attributing this partly to sparse older data prior to ~31 Ma.
  - **Bristol et al. (2026)**, *J. Geophys. Res. Solid Earth* 131, e2025JB033124 (`10.1029/2025JB033124`): Three screened post-CNS Deccan Traps flows (~66 Ma, `QPI = 7–8`, VDMs $7.0 \pm 0.8$ to $5.5 \pm 0.4 \times 10^{22}\text{ A m}^2$), distinguishing intensity range/variability from mean strength and keeping the reversal-rate relationship open.
  - **Chen, Biggin & Lloyd (2026)**, *Geophys. J. Int.* 244, ggaf490 (`10.1093/gji/ggaf490`): PINT v8.2.0 update (+206 site-means), analyzing full-vector paleosecular variation ($\text{PSV}_i$) stabilization over **0–17 Ma** (enhanced variability and lower VDMs prior to 5 Ma).

---

## 3. Data Provenance, Alignment & Methodology

### 3.1 Verified Local Datasets (`submission/PC-003270/data/`)
All raw files are stored locally in `data/` (~2.2 MB total) for 100% deterministic offline reproduction:
1. **PINT v8.2.0** (`PINTv820.xlsx`, `PINT_References.xlsx`, `PINT_methods.xlsx`, downloaded from `pintdb.org`): 4,854 global records (0.05–4,224 Ma); **3,912** in 0.05–252 Ma; **3,783** with positive dipole moment $M$ (`VDM`, falling back to `VADM`, then `VDM/VADM`, in $10^{22}\text{ A m}^2$; median `VDM/VADM = 1.0000` where both exist); **3,450** non-transitional (`P != 'T'`, removing 333 transitional sites) across 242 studies (`REF`). Material shares across the 3,450 sites: `Volcanic/Whole-rock` 2,654 (**76.9%**), `Glass/SBG` 419 (12.1%), `Baked` 333 (9.7%), `SingleCrystal` 30 (0.9%), `Other/Sedimentary` 14 (0.4%). Of all 3,450 sites, **1,887 (54.7%) fall in 0.05–5 Ma**; 2,714 in Cenozoic (0.05–66 Ma); 736 in Mesozoic (66–252 Ma); 257 in the CNS (83.65–120.964 Ma). Exact QPI verification: `QPI == sum(10 Q-flags)` for 3,646/3,646 scored rows (max abs diff `0.0`).
2. **Borok–Munich API Database (2025-03-01)** (`BorokMunich_2025_03_01.xlsx`, Open Data LMU `doi:10.5282/ubm/data.612`): 5,572 global sites across 433 references. Critically, our audit detected **761 Holocene/archaeomagnetic records at `< 0.05 Ma`** (geomMean $M \approx 8.6 \times 10^{22}\text{ A m}^2$) absent from PINT (which starts at 0.05 Ma). Aligning Borok–Munich to **0.05–252 Ma** yields 3,885 sites, **3,252** non-transitional with valid $M$ (`VDM -> VDMc -> VADM -> VADMc`) across 242 studies (2,500 Cenozoic, 752 Mesozoic, 249 CNS). Parsing `OBJECT` jointly with `ROCKGROUP`, `ROCKTYPE`, and `ROCKFORM` (matching PINT's baked-contact, porcellanite, bole, sedimentary, and impact-melt rules) yields closely aligned material shares: `Volcanic/Whole-rock` 2,594 (**79.8%**), `Baked` 330 (**10.1%**), `Glass/SBG` 292 (**9.0%**), `SingleCrystal` 31 (**1.0%**), `Other/Sedimentary` 5 (**0.2%**). Benchmark check against Chi et al. (2025, Fig. 3a): CNS `T+` single crystals give $N=16$, mean $12.41 \pm 1.17 \times 10^{22}\text{ A m}^2$ (exact match to Chi et al.'s $124.1 \pm 11.7\text{ ZAm}^2$).
3. **GPTS2020** (`gpts1968_2020.xlsx`, sheet `gpts`, column `GTS2020b` calibrated to Ogg 2020 / Gradstein et al. 2020): Strictly monotonic chron base ages through 538.8 Ma, giving **595 strict `n <-> r` polarity reversals in 0–252 Ma** (extending with real Paleozoic reversals through 290 Ma so right-boundary kernels at 252 Ma have zero truncation error). In `GTS2020b`, two polarity bridges marked `'g'` sit directly between opposite-polarity chrons (`C33r` base at `83.650 Ma` between `r` and `n`, and a Jurassic bridge at `195.210 Ma`); our strict parser aligns each bridge boundary cleanly to the exact chron base (`83.650 Ma` for `C33r`, single-counted), while the sensitivity test `GTS2020_with_g` additionally includes the **3 interior CNS `'g'` disputed brief subchrons** (~103.0, ~107.5, ~118.2 Ma; $595 + 3 \times 2 = \mathbf{601}$ transitions without double-counting the bridge boundaries). CNS bounds: **83.650–120.964 Ma** ($R = 0.00\text{ /Myr}$).
4. **Macrostrat / GTS2012** (`macrostrat_subchrons.json`, Macrostrat API `timescale_id=23`): **372 subchrons over 0–170.76 Ma** with CNS at 83.64–125.93 Ma (providing an independent ~5 Myr Barremian–Aptian `M0r` calibration sensitivity test).

### 3.2 Statistical & Bayesian Methods
1. **Boundary-reflected Gaussian KDE reversal rate** $R_h(t)$: Reflects reversal ages across $t=0$ (eliminating the $-47.3\%$ left-edge downward bias of unreflected KDE at $t=0.5\text{ Ma}$) and uses real Paleozoic reversals past 252 Ma; baseline $h = 10\text{ Myr}$, checked across $h \in \{3, 5, 10, 15\}\text{ Myr}$.
2. **Three hierarchical aggregation levels**: (i) raw cooling-unit sites, (ii) **study-age clusters** (grouping sites from the same study `REF` sorted in age with gap $\le \Delta t_{\text{gap}}$, baseline $2.0\text{ Myr}$, sensitivity $\{0.5, 1.0, 2.0, 5.0\}\text{ Myr}$, computing cluster arithmetic mean, geometric mean $\exp(\overline{\ln M})$, and median), and (iii) **non-overlapping equal-time bins** ($\Delta T \in \{5, 10, 15, 20\}\text{ Myr}$) averaging cluster means against exact bin reversal counts $R_{\text{bin}} = N_{\text{rev}} / \Delta T$.
3. **Uncertainty & autocorrelation-safe null tests**:
   - **Study-level block bootstrap** ($N_{\text{boot}} = 10,000$; converged vs. $20,000$): resamples whole studies (`REF`) with replacement via exact tie-aware vectorized weighted Spearman & OLS (verified to $2.2 \times 10^{-16}$ against `scipy.stats.spearmanr`).
   - **Autocorrelation-preserving null distributions** ($N_{\text{perm}} = 10,000$): (a) **Ebisuzaki (1997) Fourier phase-randomized surrogates** of $R(t)$ evaluated at exact irregular cluster ages (preserving $R(t)$'s exact power spectrum while ensuring stationarity under 0–5 Ma age clumping), (b) **continuous-time circular shifts** $R((t_i + \Delta)\bmod T)$, and (c) **exact dihedral cyclic-shift permutations** on equal-time bins. *Calibration caveat*: while Ebisuzaki phase surrogates hit exact nominal $\alpha = 0.05$ on Gaussian red-noise synthetic curves (Section 4), on the real non-Gaussian GPTS2020 $R_{10}(t)$ evaluated at highly irregular empirical PINT ages they reduce naive autocorrelation false positives by ~6× (from ~`0.92` to ~`0.15`), leaving ~`0.15` residual Type-I error; this further reinforces our null findings ($p_{\text{phase}} = 0.12\text{--}0.92$) while cautioning against over-interpreting any borderline $p_{\text{phase}} \approx 0.04\text{--}0.05$.
   - **Age-uncertainty (`DAGE`) Monte Carlo** ($N = 10,000$ draws): perturbs each cluster age by $\mathcal{N}(0, \overline{\text{DAGE}}^2)$ (using $5\%$ of age where missing), recomputing $R_{10}(t^*)$ and the correlation/slope distribution.
4. **Exact 1-way REML linear mixed-effects models** `(1 | study)`: Exact profile REML maximization via Woodbury block inversion (verified to $5.9 \times 10^{-8}$ against closed-form balanced ANOVA) for sequential models $M_1$ (`R`), $M_2$ (`R + I(<5Ma)`), $M_3$ (`R + I(<5Ma) + MAT`), $M_4$ (`MAT + I(<5Ma) + R_Volc + R_GlassSCP + R_BakedOther` interaction), plus dedicated strict `Volcanic/Whole-rock` REML models.
5. **Exact Dynamic-Programming Bayesian Changepoints + Forward–Backward Posteriors**:
   - **Poisson–Gamma DP** on binned GPTS2020 reversals ($\Delta t \in \{4, 2, 1, 0.5\}\text{ Myr}$, `Gamma(1, 0.4)` prior).
   - **Normal–Inverse–Gamma (NIG) DP** on ordered cluster-mean $\ln M$ (`min_seg = 3`, sensitivity `min_seg = 1, 5`, $(\kappa_0, \alpha_0) \in \{(0.2,2),(0.5,2),(1.0,2),(0.5,3)\}$, **plus a continuous-time $\Delta t$-weighted partition prior** removing index-density overweighting in 0–5 Ma), with exact forward–backward marginal changepoint probabilities $P(\text{cp at } m \mid y)$ satisfying $\sum_m P(\text{cp at } m \mid y) \equiv \mathbb{E}[K - 1 \mid y]$ to machine precision ($< 10^{-14}$).
6. **Exact Zellner–Siow Cauchy $g$-prior Bayes Factors** (Liang et al. 2008, *JASA*, cross-checked against BIC): High-precision quadrature ($4,001$ log-$g$ nodes) comparing 8 competing models $H_0 \dots H_7$ on cluster-mean $\ln M$.

---

## 4. Analytical & Synthetic Ground-Truth Validation

All six mathematical engines were verified on synthetic/analytical benchmarks (`validation_synthetic.py`, `results/validation_synthetic.json`) **before** empirical inference:

| Validation Test | Analytical / Synthetic Target | Observed Result | Pass |
| :--- | :--- | :--- | :---: |
| **1. KDE boundary reflection** (500 Poisson trials, $\lambda = 3.0\text{ /Myr}$) | Unbiased at $t=0.5\text{ Ma}$; expose unreflected edge bias | Reflected: $3.042$ (**$+1.4\%$** bias); Unreflected: $1.582$ (**$-47.3\%$** bias) | PASS |
| **2. Poisson–Gamma DP** (20 null + 20 3-regime planted $[0,80,120,200]$) | Null $K=1$; planted boundary recovery; FB identity $< 10^{-10}$ | Null $K=1$: **100%** (20/20); planted median boundary err **$0.0\text{ Myr}$**, $\mathbb{E}[\text{cp}_{80\pm2}]=1.03$, $\mathbb{E}[\text{cp}_{120\pm2}]=1.03$, $\min BF > 6\times 10^{43}$, FB err $3.7\times 10^{-14}$ | PASS |
| **3. NIG DP + Forward–Backward** (null vs. 4-seg planted $<15$ & CNS) | Null $K=1$; planted exact $K=4$; $\sum P(\text{cp}) = \mathbb{E}[K-1]$ | Null $K=1$ ($BF=0.18$); planted exact $K=4$ ($BF=9.7\times 10^{11}$); FB identity err **$8.4\times 10^{-15}$** | PASS |
| **4. Zellner–Siow exact $BF_{10}$** (null vs. linear vs. $R\times\text{Mat}$) | Null $BF_{10}<1$; planted linear & interaction $BF \gg 100$ | Null $BF_{10}=0.078$ ($\log BF_{\text{ZS}}=-2.55$ vs BIC $-2.31$); linear $BF=5.2\times 10^9$; interaction $BF_{\text{full/add}}=3.2\times 10^6$ | PASS |
| **5. 1-way REML vs. closed-form ANOVA** ($G=30, m=5$) | Exact match on $\hat\sigma_e^2$ and $\hat\sigma_u^2$ | Max abs error **$5.9\times 10^{-8}$** ($\hat\sigma_e^2=0.095053$, $\hat\sigma_u^2=0.314159$) | PASS |
| **6. Autocorrelation Type-I error** (300 trials, nominal $\alpha=0.05$) | Expose naive Spearman inflation; verify $\approx 0.05$ null size | Equispaced: naive **$0.580$** $\to$ circular-shift **$0.060$**; Clumped 0–5 Ma: naive **$0.693$** $\to$ Ebisuzaki phase **$0.030$** *(~0.15 residual vs. ~0.92 naive on real non-Gaussian GPTS2020 $R_{10}$)* | PASS |

Note especially Test 6: ignoring temporal autocorrelation of $R(t)$ and $M(t)$ inflates naive Spearman false-positive rates from $5\%$ to **$58\%\text{--}69\%$** (and up to ~`92%` on empirical irregular ages + GPTS2020 $R_{10}$), explaining why naive site-level $p$-values in prior literature can appear overwhelmingly significant even under a pure null.

---

## 5. Main Empirical & Bayesian Results

### 5.1 Core Multi-Tier, Multi-Window, Dual-Database Comparison

![Timeline of GPTS2020 reversal rate, PINT QPI>=4 cluster dipole moments by material, and DP NIG changepoint posterior](figures/fig1_timeline_changepoints.png)

*(Figure 1 plots all 174 PINT `QPI >= 4` study-age clusters by their modal material: `144` Volcanic/WR + `11` Glass/SBG + `5` SingleCrystal + `8` Baked + `6` Other/Sedimentary = `174`. In strict Volcanic/WR-only stratification below, `146` clusters appear because `4` mixed-material study-age clusters contain both Volcanic/WR and non-volcanic sites.)*

**Table 1: Spearman $\rho(R_{10}, M)$ and $\ln M$ regression slopes across quality tiers, windows, and both databases** (cluster-level $\Delta t_{\text{gap}}=2\text{ Myr}$, 10,000 study-block bootstraps, 10,000 Ebisuzaki phase-randomized surrogates):

| Database & Quality Tier | Window (Ma) | $N_{\text{site}}$ | $N_{\text{cl}}$ ($N_{\text{st}}$) | $\rho_{\text{site}}$ | $\rho_{\text{cl}}$ [95% study-boot CI] | $p_{\text{phase}}$ | $b_{\ln M}$ ($\text{Myr/rev}$) |
| :--- | :--- | ---: | ---: | ---: | :---: | ---: | ---: |
| **PINT v8.2.0** `All (non-T)` | 0.05–252 | 3,450 | 338 (242) | $+0.256$ | $+0.205\;[+0.074,+0.332]$ | $0.319$ | $+0.0302$ |
| **PINT v8.2.0** `QPI >= 3` | 0.05–252 | 1,927 | 230 (179) | $+0.180$ | $+0.200\;[+0.040,+0.350]$ | $0.047$ | $+0.0135$ |
| **PINT v8.2.0** `QPI >= 4` | 0.05–252 | 1,175 | 174 (136) | $+0.130$ | $+0.152\;[-0.031,+0.323]$ | $0.150$ | $-0.0013$ |
| **PINT v8.2.0** `QPI >= 4` | 0.05–171 | 1,142 | 164 (128) | $+0.114$ | $+0.139\;[-0.059,+0.324]$ | $0.106$ | $-0.0049$ |
| **PINT v8.2.0** `QPI >= 4` | 0.05–66 (Cen.) | 881 | 106 (90) | $+0.202$ | $+0.207\;[+0.002,+0.393]$ | $0.458$ | $-0.0229$ |
| **PINT v8.2.0** `QPI >= 4` | 65–200 (Kul.) | 275 | 62 (44) | $-0.332$ | $-0.108\;[-0.403,+0.187]$ | $0.533$ | $-0.0551$ |
| **PINT v8.2.0** `QPI >= 4` | 5–252 | 490 | 111 (80) | $-0.233$ | $-0.129\;[-0.341,+0.084]$ | $0.241$ | $-0.0599$ |
| **PINT v8.2.0** `QPI >= 4` | 0.05–252 excl. CNS | 1,012 | 144 (117) | $+0.261$ | $+0.235\;[+0.056,+0.402]$ | $0.065$ | $+0.0239$ |
| **PINT v8.2.0** `QPI >= 4` | 5–171 excl. CNS | 294 | 71 (53) | $+0.055$ | $-0.063\;[-0.287,+0.166]$ | $0.427$ | $-0.0561$ |
| **PINT v8.2.0** `QPI >= 5` | 0.05–252 | 539 | 103 (85) | $+0.040$ | $+0.087\;[-0.149,+0.308]$ | $0.359$ | $-0.0044$ |
| **PINT v8.2.0** `QPI >= 6` | 0.05–252 | 221 | 59 (47) | $-0.043$ | $-0.024\;[-0.310,+0.268]$ | $0.857$ | $-0.0686$ |
| **PINT v8.2.0** `QTRM & QALT` | 0.05–252 | 645 | 74 (62) | $+0.175$ | $+0.036\;[-0.237,+0.290]$ | $0.817$ | $-0.0219$ |
| **PINT v8.2.0** `QPI>=4 VDM-only` | 0.05–252 | 844 | 139 (111) | $+0.099$ | $+0.145\;[-0.058,+0.333]$ | $0.117$ | $+0.0017$ |
| **PINT v8.2.0** `QPI>=4 DAGE<=5` | 0.05–252 | 970 | 153 (122) | $+0.105$ | $+0.091\;[-0.102,+0.277]$ | $0.411$ | $-0.0164$ |
| **Borok–Munich** `T+ N>=3 RSE<=15` | 0.05–252 | 1,017 | 203 (142) | $+0.257$ | $+0.212\;[+0.042,+0.366]$ | $0.041$ | $+0.0275$ |
| **Borok–Munich** `T+ N>=5 RSE<=10` | 0.05–252 | 350 | 132 (101) | $+0.065$ | $+0.127\;[-0.075,+0.324]$ | $0.121$ | $+0.0031$ |
| **Borok–Munich** `T+ N>=5 RSE<=10` | 0.05–155 (Eid) | 312 | 119 (91) | $+0.058$ | $+0.155\;[-0.068,+0.360]$ | $0.303$ | $+0.0089$ |
| **Borok–Munich** `T+ N>=5 RSE<=10` | 5–252 | 203 | 92 (67) | $-0.305$ | $-0.173\;[-0.406,+0.086]$ | $0.185$ | $-0.0681$ |
| **Borok–Munich** `T+ N>=5 RSE<=10` | 5–171 excl. CNS | 99 | 57 (45) | $-0.184$ | $-0.225\;[-0.448,+0.063]$ | $0.042^{\dagger}$ | $-0.0883$ |
| **Borok–Munich** `T+ N>=5 RSE<=5` | 0.05–252 | 174 | 79 (68) | $-0.071$ | $+0.012\;[-0.222,+0.257]$ | $0.921$ | $-0.0346$ |
| **Borok–Munich** `T+ N>=5 RSE<=5` | 5–252 | 99 | 53 (46) | $-0.366$ | $-0.283\;[-0.520,-0.008]$ | $0.166$ | $-0.1320$ |
| **Borok–Munich** `T+ N>=5 RSE<=5` | 5–171 excl. CNS | 42 | 29 (26) | $-0.398$ | $-0.374\;[-0.664,-0.002]$ | $0.365$ | $-0.1617$ |

$^{\dagger}$For Borok–Munich `T+ N >= 5, RSE <= 10%` over `5–171 Ma excl. CNS`, $p_{\text{phase}} = 0.042 < p_{\text{naive}} = 0.092$ (because the single-wave surrogate null over `5–171 Ma` is platykurtic/arcsine-like, and the 95% study-bootstrap CI spans zero $[-0.448, +0.063]$). Material stratification (Section 5.2) confirms this effect is driven **100% by `Glass+SCP`** ($\rho_{\text{cl}} = -0.675$ $[-0.926, -0.409]$, $n=16$ cl, $p_{\text{phase}} = 0.160$; `Glass` alone $-0.810$, $n=14$), while **`Volcanic/WR` collapses to $+0.036$ $[-0.323, +0.386]$ ($p_{\text{phase}} = 0.853$, $p_{\text{naive}} = 0.834$, $n=36$ cl)**.

**Equal-time binning (10 Myr and 15 Myr non-overlapping bins, exact dihedral cyclic-shift $p_{\text{cyc}}$)** removes 0–5 Ma oversampling completely, yet yields **no statistically significant inverse correlation in the combined record**:
- PINT `QPI >= 3`: 10-Myr ($B=23$) $\rho = -0.154$ ($p_{\text{cyc}} = 0.630$; excl. CNS $+0.142$, $p=0.605$); 15-Myr ($B=16$) $\rho = -0.314$ ($p_{\text{cyc}} = 0.531$).
- PINT `QPI >= 4`: 10-Myr ($B=19$) $\rho = -0.196$ ($p_{\text{cyc}} = 0.395$; excl. CNS $+0.218$, $p=0.467$); 15-Myr ($B=16$) $\rho = -0.451$ ($p_{\text{cyc}} = 0.250$).
- PINT `QPI >= 5`: 10-Myr ($B=17$) $\rho = -0.293$ ($p_{\text{cyc}} = 0.382$; excl. CNS $-0.003$, $p=1.000$).
- Borok–Munich `T+ N >= 5, RSE <= 10%`: 10-Myr ($B=18$) $\rho = -0.033$ ($p_{\text{cyc}} = 0.944$; excl. CNS $+0.077$, $p=0.933$); 15-Myr ($B=15$) $\rho = -0.385$ ($p_{\text{cyc}} = 0.267$).
- Volcanic/WR ONLY: PINT `QPI >= 4` 10-Myr ($B=18$) $\rho = -0.038$ ($p_{\text{cyc}} = 0.861$); Borok–Munich `T+ N >= 5, RSE <= 10%` 10-Myr ($B=17$) $\rho = +0.597$ ($p_{\text{cyc}} = 0.029$) and 15-Myr ($B=13$) $\rho = -0.017$ ($p_{\text{cyc}} = 0.962$).

### 5.2 Reversal-Rate Regimes & Recording-Material Dichotomy

![Material dichotomy across reversal-rate regimes and QPI single-crystal enrichment in CNS](figures/fig2_material_dichotomy_regimes.png)

**Table 2: Study-cluster mean [95% study-bootstrap CI] / geometric mean / median dipole moments ($10^{22}\text{ A m}^2$) across GPTS2020 reversal-rate regimes:**

| Dataset & Recorder Class | CNS ($R=0$) | Low ($0<R\le 1.5$) | Mod ($1.5<R\le 3.5$) | High ($R>3.5$, all) | High ($R>3.5$, $\ge 5\text{ Ma}$) | MW $p$ (High vs CNS) | MW $p$ (High$\ge 5$ vs CNS) |
| :--- | :---: | :---: | :---: | :---: | :---: | ---: | ---: |
| **PINT `QPI>=4` ALL** | $6.19\,[5.04,7.62]$ / $5.39$ / $5.21$ ($31$) | $5.76\,[4.59,7.45]$ ($19$) | $5.55\,[4.32,7.02]$ ($30$) | $5.92\,[5.45,6.39]$ / $5.14$ / $5.80$ ($94$) | $4.69\,[3.84,5.67]$ / $3.97$ / $4.61$ ($28$) | $0.662$ | $0.059$ |
| **PINT `QPI>=4` Volcanic/WR** | $5.28\,[4.19,6.71]$ / $4.68$ / $4.46$ ($23$) | $5.58\,[4.31,7.58]$ ($15$) | $5.77\,[4.35,7.57]$ ($24$) | **$6.12\,[5.65,6.61]$** / $5.38$ / $6.15$ ($84$) | $4.99\,[4.00,6.12]$ / $4.25$ / $4.74$ ($22$) | **$0.024$** (High>CNS) | $0.794$ |
| **PINT `QPI>=4` Glass+SCP** | **$10.63\,[8.75,12.52]$** / $9.99$ / $11.35$ ($5$) | $7.00\,[5.30,8.69]$ ($2$) | $8.84$ ($1$) | **$4.14\,[2.76,5.58]$** / $3.57$ / $4.46$ ($8$) | **$2.82\,[1.88,4.67]$** / $2.53$ / $2.62$ ($4$) | **$0.0016$** | **$0.016$** |
| **BM `T+ N>=5 RSE<=10` ALL** | $5.68\,[4.52,7.20]$ / $4.95$ / $4.70$ ($25$) | $6.05\,[4.55,7.93]$ ($15$) | $5.29\,[4.20,6.48]$ ($25$) | $5.65\,[5.17,6.20]$ / $5.05$ / $5.66$ ($67$) | $4.45\,[3.72,5.26]$ / $3.95$ / $4.06$ ($27$) | $0.527$ | $0.220$ |
| **BM `T+ N>=5 RSE<=10` Volc/WR** | $4.37\,[3.71,5.35]$ / $4.12$ / $4.18$ ($17$) | $5.88\,[3.88,8.82]$ ($8$) | $5.72\,[4.45,7.10]$ ($20$) | **$6.13\,[5.56,6.75]$** / $5.59$ / $6.10$ ($48$) | $5.12\,[4.34,5.89]$ / $4.65$ / $5.31$ ($17$) | **$0.00087$** (High>CNS) | $0.105$ (High>CNS) |
| **BM `T+ N>=5 RSE<=10` Glass+SCP** | **$8.95\,[6.26,11.09]$** / $7.73$ / $8.74$ ($7$) | $6.32\,[4.03,8.55]$ ($6$) | $2.70\,[2.55,2.85]$ ($2$) | **$4.35\,[3.75,4.93]$** / $3.80$ / $3.58$ ($17$) | **$2.81\,[2.14,3.81]$** / $2.64$ / $2.46$ ($8$) | **$0.016$** | **$0.014$** |

**Table 3: Exact 1-way REML Mixed-Effects Models `(1 | study)` on $\ln M$ — Decomposition & `R × Material` Interaction:**

| Dataset & Level | ICC | Unadj. $b_R$ ($p$) | $+I_{<5\text{Ma}}$ $b_R$ ($p$) | Interact $b_{R,\text{Volc}}$ ($p$) | Interact $b_{R,\text{Glass+SCP}}$ ($p$) | Slope Diff $\Delta\beta_R$ ($p$) | Volc-Only `5–252 Ma` $b_R$ ($p$) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **PINT `QPI>=3` cluster** | $0.76$ | $-0.0137\;(0.464)$ | $-0.0740\;(6.0\times 10^{-4})$ | $-0.0335\;(0.179)$ | **$-0.1154\;(0.0042)$** | $-0.0819\;(0.072)$ | $-0.0175\;(0.603)$ |
| **PINT `QPI>=4` cluster** | $0.61$ | $-0.0157\;(0.480)$ | $-0.0897\;(9.6\times 10^{-4})$ | $-0.0451\;(0.122)$ | **$-0.1580\;(0.0100)$** | $-0.1129\;(0.086)$ | $-0.0217\;(0.565)$ |
| **PINT `QPI>=4` site** | $0.32$ | $-0.0092\;(0.686)$ | $-0.0665\;(0.013)$ | $-0.0217\;(0.445)$ | **$-0.1781\;(0.0029)$** | **$-0.1564\;(0.015)$** | $-0.0236\;(0.518)$ |
| **BM `T+ N>=3 RSE<=15` cl.** | $0.22$ | $+0.0133\;(0.538)$ | $-0.0593\;(0.022)$ | $-0.0186\;(0.536)$ | **$-0.0979\;(0.015)$** | $-0.0793\;(0.087)$ | $-0.0124\;(0.715)$ |
| **BM `T+ N>=5 RSE<=10` cl.** | $0.27$ | $-0.0074\;(0.772)$ | $-0.1002\;(0.0011)$ | $-0.0345\;(0.297)$ | **$-0.1840\;(1.3\times 10^{-4})$** | **$-0.1495\;(0.0048)$** | $-0.0046\;(0.908)$ |
| **BM `T+ N>=5 RSE<=10` `5–252`** | $0.42$ | — | — | $-0.0069\;(0.851)$ | **$-0.2456\;(1.1\times 10^{-5})$** | **$-0.2387\;(3.6\times 10^{-4})$** | $-0.0046\;(0.908)$ |

**Laboratory-concentration & QPI-enrichment audit (why Glass+SCP cannot yet establish a universal law)**:
- **QPI material-enrichment bias**: In PINT v8.2.0, `SingleCrystal` ($N=30$) has median `QPI = 5.5` (`QAGE=100%`, `QALT=100%`, `QMD=76.7%`, `QTRM=63.3%`, `QSTAT=56.7%`, `QACN=50.0%`), vs. median `3.0` for `Volcanic/Whole-rock` ($N=2,506$) and `Glass/SBG` ($N=419$; `QDIR=0.5%`, `QTRM=1.9%`), and `1.0` for `Baked` ($N=235$). As the QPI cutoff rises (`>=0, >=3, >=4, >=5, >=6`), the SingleCrystal share **inside the CNS** surges from **`6.2% -> 7.8% -> 9.8% -> 25.4% -> 57.7%`** while **outside the CNS** it drops to **`0.4% -> 0.5% -> 0.4% -> 0.0% -> 0.0%`**, inflating the unstratified CNS mean from $5.97 \to 6.42 \to 6.66 \to 7.94 \to 10.29 \times 10^{22}\text{ A m}^2$ even though the Volcanic/WR CNS mean stays nearly constant ($5.08 \to 5.45 \to 5.35 \to 5.45 \times 10^{22}\text{ A m}^2$ through `QPI >= 5`, only reaching $7.13$ at `QPI >= 6` with $N=10$ volcanic sites).
- **Extreme laboratory concentration**: All 30 `SingleCrystal` sites across 0.05–252 Ma come from **4 papers by one laboratory** (Cottrell & Tarduno 2000; Tarduno et al. 2001, 2002; Tarduno & Cottrell 2005; only 5 study-age clusters). For `Glass/SBG`, **`52/53` (`98.1%`)** of screened Borok–Munich `T+ N >= 5, RSE <= 10%` sites (`53/53 = 100%` Scripps Institution of Oceanography including Gee et al. 2000) and **`327/329` (`99.4%`)** of `QPI >= 3` / **`85/87` (`97.7%`)** of `QPI >= 4` PINT sites come from **one laboratory** (Tauxe et al. 1993–2021), including overlapping DSDP/ODP compilations (e.g., 72 Ma & 122 Ma repeated across 1993/1998/2000). Dropping all Tarduno and Tauxe references from `5–252 Ma` eliminates the negative correlation completely in both databases (Section 5.4, steps 14–15). Even within `Glass/SBG`, including 0.05–5 Ma (where young glasses average $5.9\text{--}7.4 \times 10^{22}\text{ A m}^2$ despite high $R_{10}$) reduces the Borok–Munich `0.05–252 Ma` correlation to $\rho_{\text{cl}} = -0.102$ ($p_{\text{phase}} = 0.794$).

### 5.3 Exact Bayesian Changepoints, Empirical CNS Power & Exact Zellner–Siow Model Comparison

**Table 4: Exact DP Normal–Inverse–Gamma Changepoints (`min_seg = 3`, cluster-mean $\ln M$) & Forward–Backward Expected Changepoint Counts** (including continuous-time $\Delta t$-weighted partition prior check):

| Dataset, Domain & Partition Prior | $N_{\text{cl}}$ | MAP $K$ | $BF(K>1\text{ vs }K=1)$ | $\mathbb{E}[\text{cp}_{0\text{--}10\text{Ma}}]$ | $\mathbb{E}[\text{cp}_{83.65\pm 5}]$ | $\mathbb{E}[\text{cp}_{121\pm 5}]$ | MAP Segments `[Age Ma] (n, geomMean M)` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| **PINT `QPI>=3` ALL (0.05–252)** *(index)* | 230 | 2 | $178.4$ | **$1.64$** | $0.01$ | $0.01$ | `[0.1–6.0] (87, 5.59)` ; `[6.1–251.9] (143, 4.53)` |
| **PINT `QPI>=4` ALL (0.05–252)** *(index)* | 174 | 3 | $493.8$ | **$1.85$** | $0.02$ | $0.05$ | `[0.1–6.0] (69, 5.76)` ; `[6.0–135.1] (89, 4.96)` ; `[136.8–251.9] (16, 3.29)` |
| **PINT `QPI>=4` Volc (0.05–252)** *(index)* | 146 | 2 | $341.5$ | **$1.45$** | $0.01$ | $0.09$ | `[0.1–6.0] (65, 5.86)` ; `[6.1–251.9] (81, 4.52)` |
| **PINT `QPI>=4` ALL (0.05–171)** *(index)* | 164 | 2 | $53.3$ | **$1.78$** | $0.02$ | $0.04$ | `[0.1–6.0] (69, 5.76)` ; `[6.0–167.0] (95, 4.82)` |
| **PINT `QPI>=3` ALL (65–200)** *(index)* | 80 | **1** | **$0.08$** | $0.00$ | $0.09$ | $0.05$ | `[65.0–193.0] (80, 4.74)` *(no changepoint)* |
| **PINT `QPI>=4` ALL (65–200)** *(index)* | 62 | **1** | **$0.24$** | $0.00$ | $0.18$ | $0.17$ | `[65.0–193.0] (62, 4.99)` *(no changepoint)* |
| **PINT `QPI>=4` ALL (5–252)** *(index)* | 111 | 2 | **$0.38$** | $0.22$ | $0.03$ | $0.07$ | `[5.3–135.1] (95, 5.05)` ; `[136.8–251.9] (16, 3.29)` |
| **BM `T+ N>=3 RSE<=15` (0.05–252)** *(index)* | 203 | 2 | $388.0$ | **$1.76$** | $0.04$ | $0.03$ | `[0.1–6.0] (63, 5.79)` ; `[6.0–251.2] (140, 4.17)` |
| **BM `T+ N>=5 RSE<=10` (0.05–252)** *(index)* | 132 | 3 | $21.2$ | **$1.55$** | $0.02$ | $0.06$ | `[0.1–3.4] (37, 6.03)` ; `[3.5–134.4] (79, 4.91)` ; `[135.0–251.3] (16, 3.15)` |
| **BM `T+ N>=5 RSE<=10` Volc (0.05–252)** *(index, `max_k=10`)* | 93 | 6 | $231.5$ | **$1.60$** | $0.13$ | $0.43^{\ddagger}$ | `[0.1–0.1] (3, 4.96)`; `[0.1–3.4] (25, 6.49)`; `[3.5–56.1] (24, 5.36)`; `[58.0–127.5] (23, 4.15)`; `[129.6–134.4] (6, 7.62)`; `[135.0–251.3] (12, 3.21)` |
| **BM `T+ N>=5 RSE<=10` (5–252)** *(index)* | 92 | **1** | **$0.28$** | $0.12$ | $0.03$ | $0.06$ | `[5.4–251.3] (92, 4.54)` *(no changepoint)* |
| **PINT `QPI>=4` ALL (0.05–252)** *($\Delta t$ time prior)* | 174 | 4 | $342.7$ | **$1.02$** | $0.07$ | $0.06$ | `[0.1–3.7] (66, 5.74)` ; `[5.6–145.8] (95, 4.90)` ; `[160.1–214.0] (10, 3.82)` ; `[250.0–251.9] (3, 2.31)` |
| **PINT `QPI>=4` Volc (0.05–252)** *($\Delta t$ time prior)* | 146 | 4 | $393.4$ | **$1.02$** | $0.07$ | $0.12$ | `[0.1–6.1] (66, 5.82)` ; `[6.9–145.8] (72, 4.67)` ; `[165.8–201.5] (5, 4.32)` ; `[250.0–251.9] (3, 2.31)` |
| **BM `T+ N>=5 RSE<=10` ALL (0.05–252)** *($\Delta t$ time prior)* | 132 | 2 | $5.30$ | **$0.62$** | $0.02$ | $0.03$ | `[0.1–3.6] (40, 5.96)` ; `[5.4–251.3] (92, 4.54)` |

$^{\ddagger}$In `BM_T+_N5_RSE10_Volc_0_252` (`max_k=10`, no ceiling hit), the elevated $\mathbb{E}[\text{cp}_{121\pm 5}] = 0.43$ is driven by a brief **pre-CNS** volcanic high (`[129.6–134.4 Ma]`, $n=6$, geomMean $7.62$) dropping *down* into a **low** CNS segment (`[58.0–127.5 Ma]`, geomMean $4.15$)—the exact **opposite sign** to a CNS dipole boost.

Compare Table 4 against the GPTS2020 Poisson–Gamma DP changepoints (Section 6.1): GPTS2020 puts $\mathbb{E}[\text{cp}] = 1.12\text{--}1.18$ at the CNS end (`74–86 Ma`) and $0.99\text{--}1.16$ at the CNS onset (`118–124 Ma`), whereas combined paleointensity places **$\le 0.07$** expected changepoints at either CNS boundary and concentrates the dominant break at ~3.5–6.0 Ma (matching Chen et al. 2026's ~5 Ma stabilization boundary). Under the index-uniform partition prior, $\mathbb{E}[\text{cp}_{0\text{--}10\text{Ma}}] = 1.45\text{--}1.90$ partly absorbs ~0.5–0.8 expected splits within 0.08–0.15 Ma because ~40% of clusters sit in 0–6 Ma; weighting transition probabilities by inter-cluster time gaps $\Delta t_i$ removes that index-density inflation cleanly ($\mathbb{E}[\text{cp}_{0\text{--}10\text{Ma}}] = 1.02$ in PINT, $0.62$ with $K=2, BF=5.30$ in Borok–Munich) while leaving CNS boundary mass negligible ($\le 0.07$ combined, $\le 0.12$ PINT Volc). Across all 12 index-prior sensitivity configurations (`min_seg` $\in \{1,3,5\}$, $\kappa_0 \in \{0.2, 0.5, 1.0\}$, $\alpha_0 \in \{2, 3\}$ on PINT `QPI >= 4`), $\mathbb{E}[\text{cp}_{0\text{--}10\text{Ma}}] = 1.44\text{--}2.10$ while $\mathbb{E}[\text{cp}_{83.65\pm 5}] \le 0.03$ and $\mathbb{E}[\text{cp}_{121\pm 5}] \le 0.08$.

**Table 4b: Empirical-Age & Empirical-Noise CNS Power / Minimum Detectable Effect (MDE)** (planted CNS step $\Delta\ln M$ on the exact PINT `QPI >= 4` cluster ages [$n=174, n_{\text{CNS}}=31$], `<5 Ma` offset $+0.20$, detrended empirical cluster noise $\sigma_{\ln M} = 0.454$, 30 Monte Carlo trials per step):

| Planted CNS Step $\Delta\ln M$ (Factor) | `ZS H2` Power ($BF>3$) | `ZS H2` Med. $\log BF_{10}$ | `DP 65–200` Power ($BF>3$) | `DP 65–200` Med. $BF$ | `DP 0–252` Med. $\mathbb{E}[\text{cp}_{83.65\pm 5}]$ | `DP 0–252` Med. $\mathbb{E}[\text{cp}_{121\pm 5}]$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| $+0.25$ ($1.28\times$) | $10.0\%$ | $-1.82$ | $13.3\%$ | $0.47$ | $0.01$ | $0.04$ |
| $+0.35$ ($1.42\times$) | $46.7\%$ | $+0.79$ | $43.3\%$ | $2.80$ | $0.05$ | $0.10$ |
| **$+0.50$ ($1.65\times$)** | **$96.7\%$** | **$+7.67$** | **$80.0\%$** | **$15.98$** | **$0.54$** | **$0.64$** |
| $+0.60$ ($1.82\times$) | $100.0\%$ | $+10.80$ | $93.3\%$ | $190.8$ | $0.53$ | $0.94$ |
| $+0.70$ ($2.01\times$) | $100.0\%$ | $+17.44$ | $100.0\%$ | $5,696$ | $0.55$ | $1.01$ |

*Power interpretation*: Under realistic irregular PINT ages and cluster noise ($\sigma_{\ln M}=0.454$, or full unconditioned $\sigma_{\ln M}=0.520$), our Bayesian changepoint and Zellner–Siow tests reach $\ge 80\%$ power for **large CNS boosts ($\ge 1.65\times$, or $\sim 1.7\text{--}2.0\times$ at $\sigma=0.52$)**—showing that a global $\sim 2\times$ CNS dipole surge would have been detected cleanly—whereas modest $+25\%\text{--}+40\%$ CNS shifts (such as Chi et al. 2025's $+40\%$ vs. present day) lie below the 80% MDE of current combined compilations.

**Table 5: Exact Zellner–Siow Cauchy $g$-prior $\log BF_{10}$ (vs. $H_0$ constant), BIC cross-check, and posterior model probability:**

| Model | PINT `QPI>=4` 0.05–252 ($n=174$) $\log BF_{\text{ZS}}$ / $\log BF_{\text{BIC}}$ ($P$) | BM `T+ N>=5 RSE<=10` 0.05–252 ($n=132$) $\log BF_{\text{ZS}}$ / $\log BF_{\text{BIC}}$ ($P$) | BM `T+ N>=5 RSE<=10` 5–252 ($n=92$) $\log BF_{\text{ZS}}$ / $\log BF_{\text{BIC}}$ ($P$) |
| :--- | :---: | :---: | :---: |
| $H_0$: Constant | $0.00$ / $0.00$ ($0.020$) | $0.00$ / $0.00$ ($0.001$) | $0.00$ / $0.00$ ($0.006$) |
| $H_1$: Reversal rate $R$ only | **$-2.81$** / $-2.58$ ($0.001$) | **$-2.67$** / $-2.43$ ($0.000$) | $-0.39$ / $-0.08$ ($0.004$) |
| $H_2$: CNS step only | **$-2.49$** / $-2.25$ ($0.002$) | **$-2.67$** / $-2.44$ ($0.000$) | $-2.02$ / $-1.77$ ($0.001$) |
| $H_3$: Young $<5\text{ Ma}$ step | $+1.11$ / $+1.41$ ($0.062$) | $+1.88$ / $+2.21$ ($0.005$) | — |
| $H_4$: Material only | $-2.39$ / $-2.69$ ($0.002$) | $-0.41$ / $-0.60$ ($0.001$) | $+0.42$ / $+0.38$ ($0.009$) |
| $H_5$: Material $+ <5\text{ Ma}$ | $+1.06$ / $+0.36$ ($0.058$) | $+4.29$ / $+3.85$ ($0.057$) | — |
| $H_6$: Material $+ <5\text{ Ma} + R$ (common) | $+2.11$ / $+0.86$ ($0.167$) | $+4.34$ / $+3.36$ ($0.060$) | $+0.25$ / $-0.22$ ($0.007$) |
| **$H_7$: Material $\times R$ ($+ <5\text{ Ma}$)** | **$+3.53$ / $+1.67$ ($0.688$)** | **$+7.02$ / $+5.60$ ($0.876$)** | **$+5.12$ / $+4.51$ ($0.971$)** |

### 5.4 Exact 4-Paper Reconciliation Ablation, Lab Dropout & 2025–2026 Augmentation

![Ablation reconciling prior conflicting papers and exact Bayesian model comparison](figures/fig3_reconciliation_ablation_bf.png)

| Ablation Step (One Dial Changed at a Time) | $N_{\text{site}}$ | $N_{\text{cl}}$ | $\rho_{\text{site}}$ ($p_{\text{naive}}$) | $\rho_{\text{cl}}$ [95% study-boot CI] | $p_{\text{phase}}$ | Interpretation |
| :--- | ---: | ---: | ---: | :---: | ---: | :--- |
| **1. Kulakov (2019) regime**: PINT `65–200 Ma`, `QPI>=4`, all mat. | 275 | 62 | **$-0.332$** ($1.6\times 10^{-8}$) | $-0.108\;[-0.407,+0.187]$ | $0.522$ | Strong site-level signal collapses under study-age clustering |
| **2. Remove SingleCrystals**: `65–200 Ma`, `QPI>=4`, no SCP | 256 | 58 | $-0.312$ ($3.5\times 10^{-7}$) | $-0.055\;[-0.371,+0.252]$ | $0.672$ | Half of remaining cluster signal disappears |
| **3. Volcanic/WR ONLY**: `65–200 Ma`, `QPI>=4` | 191 | 47 | $-0.167$ ($0.021$) | **$+0.072\;[-0.298,+0.398]$** | $0.811$ | Entire Kulakov effect disappears in crystallized volcanics |
| **4. Glass+SCP ONLY**: `65–200 Ma`, `QPI>=4` | 69 | 9 | $-0.288$ ($0.016$) | $-0.583\;[-0.887,+0.176]$ | $0.333$ | Signal concentrates in 9 Glass+SCP clusters from 2 labs |
| **5. Expand to both eras**: PINT `0.05–252 Ma`, `QPI>=4`, all mat. | 1,175 | 174 | **$+0.130$** ($7.5\times 10^{-6}$) | $+0.152\;[-0.031,+0.323]$ | $0.150$ | Cenozoic 0–5 Ma high-$M$/high-$R$ flips sign positive |
| **6. Remove 0–5 Ma**: PINT `5–252 Ma`, `QPI>=4`, all mat. | 490 | 111 | $-0.233$ ($1.7\times 10^{-7}$) | $-0.129\;[-0.341,+0.084]$ | $0.241$ | Weak negative, non-significant under cluster/phase null |
| **7. Eid (2022) setup**: BM `0.05–155 Ma`, `T+ N>=5 RSE<=10` | 312 | 119 | $+0.058$ ($0.31$) | $+0.155\;[-0.068,+0.360]$ | $0.303$ | Exact reproduction of Eid's null across 0–155 Ma |
| **8. BM excl. 0–5 Ma**: BM `5–155 Ma`, `T+ N>=5 RSE<=10` | 165 | 79 | $-0.278$ ($3.0\times 10^{-4}$) | $-0.135\;[-0.417,+0.158]$ | $0.211$ | Matches PINT `5–252 Ma` almost identically |
| **9. + Chi (2025) & Bristol (2026)**$^{\S}$ (uncorr.): `0.05–252`, `QPI>=4` | 1,184 | 176 | $+0.115$ ($7.5\times 10^{-5}$) | $+0.132\;[-0.049,+0.305]$ | $0.192$ | Combined 2026-updated record stays null/slightly positive |
| **10. + Chi (2025) & Bristol (2026)**$^{\S}$ (uncorr.): `5–252`, `QPI>=4` | 499 | 113 | $-0.256$ ($6.6\times 10^{-9}$) | $-0.150\;[-0.365,+0.063]$ | $0.175$ | CR-corrected Chi (2025): $-0.148\;[-0.363,+0.063]$ ($p_{\text{phase}}=0.184$) |
| **11. + Chi (2025) SD+Baked subset**: `5–252 Ma`, `QPI>=4` | 91 | 22 | $-0.457$ ($5.3\times 10^{-6}$) | **$-0.584\;[-0.786,-0.249]$** | $0.089$ | CR-corrected: $-0.549\;[-0.768,-0.200]$ ($p_{\text{phase}}=0.105$) |
| **12. Lab dropout (no Tarduno/Tauxe)**: PINT `5–252`, `QPI>=4` | 381 | 93 | $-0.025$ ($0.63$) | **$+0.031\;[-0.209,+0.254]$** | $0.679$ | Removing 2 labs eliminates combined negative signal |
| **13. Lab dropout (no Tarduno/Tauxe)**: BM `5–252`, `T+ N>=5 RSE<=10` | 146 | 67 | $+0.036$ ($0.66$) | **$+0.182\;[-0.094,+0.422]$** | $0.212$ | Replicates in Borok–Munich (`b_lnM = +0.025`) |

$^{\S}$*Augmentation disclosure*: Chi et al. (2025) Table 1 provides all 6 exact uncorrected and cooling-rate-corrected Hainan VDMs (`104.6 Ma`, Baked, `QPI=6.0`). For Bristol et al. (2026) (`~66 Ma`, 3 Deccan flows, Volcanic/WR, `QPI=7.0` per abstract's `QPI=7–8`), the base and top flow VDMs (`7.0` and `5.5 × 10^22 Am^2`) are directly reported in the abstract while the middle flow (`6.25`) is linearly interpolated; varying that middle flow across the entire `[5.5, 7.0]` interval shifts augmented cluster $\rho_{\text{cl}}$ by $\le 0.003$.

---

## 6. Convergence & Sensitivity Tables

### 6.1 GPTS2020 DP Grid-Resolution Convergence (0–252 Ma; one step finer than relied-on $\Delta t = 1\text{ Myr}$)

| Grid Spacing $\Delta t$ | Bins $n$ | MAP $K$ | CNS Quiet Segment (dur $\ge 10\text{ Myr}$) | $\mathbb{E}[\text{cp}_{30\text{--}42\text{Ma}}]$ | $\mathbb{E}[\text{cp}_{74\text{--}86\text{Ma}}]$ | $\mathbb{E}[\text{cp}_{118\text{--}124\text{Ma}}]$ |
| :--- | ---: | ---: | :--- | ---: | ---: | ---: |
| `4.0 Myr` | 63 | 14 | `[84.0, 120.0) Ma` ($R = 0.000$) | $0.70$ | $1.15$ | $1.16$ |
| `2.0 Myr` | 126 | 14 | `[84.0, 120.0) Ma` ($R = 0.000$) | $0.76$ | $1.18$ | $1.10$ |
| **`1.0 Myr` (baseline)** | 252 | 14 | `[75.0, 120.0) Ma` ($R = 0.044$) | $0.81$ | $1.14$ | $1.03$ |
| **`0.5 Myr` (finer check)** | 504 | 14 | `[74.5, 120.5) Ma` ($R = 0.043$) | $0.62$ | $1.12$ | $0.99$ |

### 6.2 Monte Carlo & Bootstrap Convergence (PINT `QPI >= 4`, 0.05–252 Ma; one step beyond relied-on $N=10,000$)

| Resamples $N$ | Study-Boot 95% CI of $\rho_{\text{cl}}$ | Boot SE($\rho_{\text{cl}}$) | Circular-Shift $p_{\text{shift}}$ | Ebisuzaki Phase $p_{\text{phase}}$ |
| ---: | :---: | ---: | ---: | ---: |
| `1,000` | $[-0.0452, +0.3184]$ | $0.0949$ | $0.0659$ | $0.1578$ |
| `5,000` | $[-0.0358, +0.3220]$ | $0.0916$ | $0.0692$ | $0.1476$ |
| **`10,000` (baseline)** | $[-0.0295, +0.3267]$ | $0.0907$ | $0.0707$ | $0.1405$ |
| **`20,000` (beyond check)** | $[-0.0300, +0.3253]$ | $0.0906$ | $0.0667$ | $0.1413$ |

All CI endpoints stabilize to $\le 0.0014$ and $p$-values to $\le 0.004$ between $N=10,000$ and $N=20,000$. Age-uncertainty (`DAGE`) Monte Carlo converges identically between $N=5,000$ ($\rho = +0.1474\;[+0.1229,+0.1691]$, $b_{\ln M} = -0.0015$) and $N=10,000$ ($\rho = +0.1474\;[+0.1229,+0.1690]$, $b_{\ln M} = -0.0015$); over `5–252 Ma`, `DAGE` MC gives $\rho = -0.1327\;[-0.1587,-0.1053]$.

### 6.3 Comprehensive Physical & Methodological Sensitivity Summary (PINT `QPI >= 4`)

| Sensitivity Dimension | Specification | $\rho_{\text{cl}}$ [95% boot CI] | $p_{\text{phase}}$ | $b_{\ln M}$ |
| :--- | :--- | :---: | ---: | ---: |
| **KDE bandwidth** (`0.05–252`) | $h = 3 / 5 / 10 / 15\text{ Myr}$ | $-0.020$ / $-0.008$ / $+0.152$ / $+0.177$ | $0.887$ / $0.956$ / $0.141$ / $0.072$ | $-0.014$ to $+0.003$ |
| **KDE bandwidth** (`5–252`) | $h = 3 / 5 / 10 / 15\text{ Myr}$ | $-0.154$ / $-0.158$ / $-0.129$ / $-0.112$ | $0.144$ / $0.134$ / $0.230$ / $0.354$ | $-0.047$ to $-0.062$ |
| **CNS disputed `'g'` subchrons** | `GTS2020 + 'g'` (601 trans.; `0.05–252` / `5–252`) | $+0.152$ / $-0.129$ | $0.153$ / $0.236$ | $-0.001$ / $-0.061$ |
| **Alternative timescale** | **Macrostrat GTS2012** (`0.05–171` / `5–171` / `65–171`) | $+0.110$ / $-0.109$ / $-0.135$ | $0.106$ / $0.383$ / $0.553$ | $-0.010$ / $-0.057$ / $-0.064$ |
| **Cluster gap $\Delta t_{\text{gap}}$** | $0.5 / 1.0 / 2.0 / 5.0\text{ Myr}$ (`0.05–252`) | $+0.163$ / $+0.159$ / $+0.152$ / $+0.103$ | $0.105$ / $0.135$ / $0.143$ / $0.297$ | $+0.002$ to $-0.015$ |
| **Polarity selection** | Incl. `P=='T'` / `N`-only / `R`-only (`0.05–252`) | $+0.095$ / $+0.129$ / $+0.242$ | $0.247$ / $0.372$ / $0.123$ | $-0.027$ / $+0.011$ / $+0.006$ |
| **Cooling-rate bias** | $-15\%$ on `QACN=0` SCP/Baked/Intrusive (`0.05–252` / `5–252`) | $+0.174$ / $-0.112$ | $0.143$ / $0.285$ | $+0.005$ / $-0.056$ |

---

## 7. Scope, Limitations & What Remains Open

1. **Exact scope**: Our conclusions apply strictly to the Mesozoic–Cenozoic absolute paleointensity record (`0.05–252 Ma` and marine-anomaly-constrained `0.05–171 Ma`) as compiled in PINT v8.2.0 and Borok–Munich (2025-03-01), plus the 2025–2026 Hainan/Deccan sensitivity augmentation. We make **no** claim regarding Paleozoic/Precambrian superchrons (e.g., PCRS/Kiaman or Ediacaran ultra-weak states) or relative paleointensity / directional secular-variation dispersion proxies ($\text{PSV}_i$, $S$, $\varepsilon_F$).
2. **Weakest steps & statistical/physical ambiguities**:
   - **Recording-material dichotomy vs. two-laboratory concentration**: The decisive split between crystallized whole-rock volcanics (zero inverse slope in both eras) and single-domain-favoring recorders (`Glass/SBG` + `SingleCrystal` + mid-CNS baked sediments: strong negative slope $\sim -0.16\text{ to }-0.25\text{ Myr/rev}$ in `5–252 Ma`) cannot yet be resolved purely statistically from existing archives, because whole-rock volcanics may suffer age-dependent multidomain/thermochemical remanent magnetization (TCRM) low-field bias (Chi et al. 2025; Huang et al. 2026), whereas existing Mesozoic–Cenozoic `SingleCrystal` ($N_{\text{cl}}=5$, 1 lab) and `Glass/SBG` ($N_{\text{cl}}=11\text{--}27$, 98–99% 1 lab) archives are too sparse and laboratory-concentrated to rule out inter-laboratory or recorder-specific bias.
   - **Empirical CNS minimum detectable effect & lithological text parsing**: With empirical cluster scatter $\sigma_{\ln M} \approx 0.45\text{--}0.52$, current global archives have $\ge 80\%$ changepoint/BF power only for large CNS boosts ($\ge 1.65\text{--}2.0\times$), leaving modest $+25\%\text{--}+40\%$ global shifts underpowered; furthermore, lithological classification requires parsing free-text rock descriptors in both PINT (`GROUP`/`TYPE`/`FORM`/`COMMENTS`) and Borok–Munich (`ROCKGROUP`/`ROCKTYPE`/`ROCKFORM` alongside `OBJECT`).
   - **Autocorrelation null calibration**: REML Wald $p$-values account for within-study clustering but not simultaneously for temporal autocorrelation of $R(t)$, while Ebisuzaki phase surrogates reduce naive autocorrelation false positives ~6× on real non-Gaussian GPTS2020 $R_{10}(t)$ + irregular ages (~`0.92` $\to$ ~`0.15` residual Type-I error).
3. **What remains open**: Acquiring cooling-rate-corrected, multi-laboratory absolute paleointensities from single-domain-dominated recorders (baked sediments, single silicate crystals, and unaltered volcanic glasses) across **non-CNS high-reversal Cenozoic (5–23 Ma), Early Cretaceous (122–145 Ma), and Middle–Late Jurassic (155–171 Ma)** intervals to test directly whether the negative slope observed in current Glass/SCP subsets reproduces independently across laboratories and outside the CNS.

---

## 8. Deterministic Reproduction

From ``:
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 run_all.py
```
This single offline command (fixed seed `20261227`, runtime ~3.5–4 min on 2 CPU cores) runs:
1. `validation_synthetic.py` $\to$ `results/validation_synthetic.json` (verifying all 6 synthetic/analytical benchmarks),
2. `analysis_geomag.py` $\to$ `results/analysis_geomag.json` and `results/tables_report.txt`,
3. `make_figures.py` $\to$ `figures/fig1_timeline_changepoints.png`, `figures/fig2_material_dichotomy_regimes.png`, `figures/fig3_reconciliation_ablation_bf.png`.
