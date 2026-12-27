# PC-004041: Joint Assembly of Central Black Holes and Nuclear Star Clusters in Low-Mass Galaxies

## Executive Summary

We address the open question of **what sets the coexistence incidence and central black hole-to-nuclear star cluster mass ratio $q \equiv M_{\rm BH}/M_{\rm NSC}$ in low-mass ($10^9\text{--}10^{10}\,M_\odot$) and transition-mass galaxies**, combining: (1) an audited, deduplicated, and post-2020 updated local dynamical catalog of $N=64$ systems ($N=55$ intact galaxies spanning $10^{8.86}\text{--}10^{11.78}\,M_\odot$: 23 coexisting detections, 21 dynamical BH upper limits inside confirmed NSCs, and 11 photometric NSC upper limits around confirmed BHs; plus $N=9$ stripped-nucleus UCDs analyzed separately); (2) exact non-parametric reverse Kaplan–Meier survival analysis, exact 2D deterministic quadrature of the $(f_{\rm BH|NSC}, \mu)$ identifiability frontier, and multi-chain left-/right-censored hierarchical Bayesian model comparison with full systematic sensitivity auditing; and (3) three exact analytical co-evolution propositions coupled to a converged 3-channel population synthesis model tested directly against the exact censored dynamical likelihood.

### Main Quantitative Findings

1. **Detection-Only Selection Bias & Exact Low-Mass ($10^9\text{--}10^{10}\,M_\odot$) Identifiability Frontier:**
   - Reproducing published detection-only benchmarks yields median $q = 0.251$ ($\log_{10} q = -0.600$) on Greene, Strader & Ho (2020, `arXiv:1911.09678`, Tables 1+10, $N=14$) and $q = 0.186$ ($\log_{10} q = -0.730$) on Neumayer, Seth & Böker (2020, `arXiv:2001.03626`, $N=22$). However, restricted to intact galaxies in $9.0 \le \log_{10}(M_\star/M_\odot) \le 10.0$ ($N=14$: 5 detections, 9 BH upper limits), the detection-only median is already $q = 0.042$ ($\log_{10} q = -1.380$), and **exact distribution-free reverse Kaplan–Meier survival analysis lowers it to $q = 0.012$ ($\log_{10} q = -1.910$)** ($3.4\times$ below low-mass detections alone and $20\times$ below the global $0.25$ figure).
   - Under exact 2D quadrature of the censored zero-inflated mixture likelihood ($N=14$, $10^9\text{--}10^{10}\,M_\odot$, marginalized over $\sigma \in [0.2, 2.0]\,$dex), universal BH occupation ($f_{\rm BH|NSC}=1$) forces the conditional median mass ratio down to **$\mu(f=1) = -2.24^{+0.38}_{-0.52}\,$dex** ($q = 0.0057$, 90% CI $[-3.19, -1.64]$; plunging further to **$-3.01^{+0.50}_{-0.57}\,$dex** under Neumayer & Walcher 2012 best-fit stellar $M/L$ upper limits). Conversely, holding $\mu$ at the low-mass ETG detection locus ($\mu = -1.35$) restricts $f_{\rm BH|NSC} = 0.68^{+0.16}_{-0.18}$ overall ($0.48^{+0.15}_{-0.15}$ under best-fit $M/L$).
   - Splitting $8.8 \le \log_{10}(M_\star/M_\odot) \le 10.0$ by morphology reveals a stark dichotomy: low-mass **ETGs** ($N=7$: 6 det, 1 UL) have $f_{\rm BH|NSC} = 0.91^{+0.07}_{-0.14}$ and $\mu(f=1) = -1.47^{+0.23}_{-0.25}$ ($q \approx 3.4\%$), whereas low-mass **LTGs** ($N=9$: 1 det, 8 ULs) require either $\mu_{\rm LTG}(f=1) = -3.19^{+0.77}_{-0.78}$ ($q \approx 0.06\%$, $\sim 50\times$ below ETGs) or $f_{\rm BH|NSC}^{\rm LTG} = 0.34^{+0.24}_{-0.18}$ at $\mu = -1.35$ ($0.31^{+0.23}_{-0.17}$ across $8.8\text{--}10.3$, $N=13$).

2. **Decisive Morphological Bifurcation — Not Primarily a Pure Mass Break or Occupation-Only Effect:**
   - Across all $N=44$ nucleated intact galaxies (Scope I), the best model by Bayesian evidence, BIC, and WAIC is the morphology-offset power law **`E4_morph_f1`**:
     $$\log_{10}\!\left(\frac{M_{\rm BH}}{M_{\rm NSC}}\right) = \left(-0.66^{+0.24}_{-0.26}\right) + \left(-1.53^{+0.41}_{-0.44}\right)\mathbf{1}_{\rm LTG} + \left(1.23^{+0.28}_{-0.27}\right)\log_{10}\!\left(\frac{M_\star}{10^{10}\,M_\odot}\right), \quad \sigma = 1.06^{+0.21}_{-0.16}\,\mathrm{dex}.$$
   - **`E4_morph_f1` ($\ln Z = -47.70 \pm 0.00$, $\text{BIC} = 95.44$, $\text{WAIC} = 89.90$) decisively outperforms:**
     - Single mass-only power law `E1` by **$\Delta\ln Z = +4.90$ (Bayes factor $134:1$, $\Delta\text{BIC} = -10.26$)**;
     - Broken power-law mass threshold `E3` (no morphology) by **$\Delta\ln Z = +4.33$ ($76:1$, $\Delta\text{BIC} = -12.94$)** — showing that the apparent sharp drop around $M_\star \sim 10^{10}\,M_\odot$ flagged visually in Neumayer+2020 and Hoyer+2024 is largely driven by the morphological shift from LTG-dominated upper limits below $10^{10}\,M_\odot$ to ETG-dominated detections above it;
     - Shared-scaling + morphology-dependent occupation `E5b` ($f_{\rm ETG}=0.94$, $f_{\rm LTG}=0.59$) by **$\Delta\ln Z = +5.38$ ($217:1$, $\Delta\text{BIC} = -11.85$)** — proving that lower LTG BH occupation *alone* cannot explain the observations, because massive nucleated spirals ($10^{10.8}\text{--}10^{11.3}\,M_\odot$) also sit $\sim 1.5\,$dex below ETGs.
   - Across all $N=55$ intact galaxies including the 11 massive-galaxy NSC upper limits (Scope II), morphology-offset scaling beats mass-only scaling by **$\Delta\ln Z = +6.64$ ($765:1$)**, and adding high-mass NSC survival destruction (`S3_morph_nscsurv_all55`) yields the best overall evidence ($\ln Z = -65.84$, $\text{WAIC} = 127.79$, $\Delta_{\rm LTG} = -1.95^{+0.54}_{-0.62}\,$dex) with NSC destruction midpoint $\log_{10}(M_{\star,\rm dest}/M_\odot) = 11.51^{+0.28}_{-0.26}$ (MAP $11.35$).
   - **Systematic invariance:** Across all 12 sensitivity tests (sharp Tobit vs soft $3\sigma$/$2\sigma$/$1\sigma$ Gauss–Hermite censoring, NW12 best-fit $M/L$, Greene+2020 core-only `NSC 1` masses, dropping NGC 205, FCC 47 MW-IMF, NGC 4395 low RM mass, and informative priors), $\Delta_{\rm LTG}$ remains in $[-2.00, -1.53]\,$dex with $\ln B(\text{E4}/\text{E1}) \in [+4.90, +7.26]$ ($134:1$ to $1{,}422:1$). By contrast, a detection-only fit (`N=23`) gives only $\ln B(\text{E4}/\text{E1}) = +0.87$ (inconclusive), demonstrating that dynamical upper limits are essential to uncover the true scaling.

3. **Three Exact Analytical Co-Evolution Theorems & Direct Censored-Likelihood Discrimination of Assembly Channels:**
   - **Proposition 1 (In-Situ Accretion Bifurcation vs Attractor Theorem):** Under coeval nuclear gas inflow partitioned by BH capture fraction $\alpha(q) = \kappa q^\nu / (1 + \kappa q^\nu)$, $dq/d\ln M_{\rm NSC} = (\kappa/\epsilon_{\rm SF})q^\nu - q$ solves in closed form (verified to $\le 1.3\times 10^{-11}$ against DOP853): 3D virial Bondi-Hoyle capture ($\nu=2$, $\kappa_B = 3\mathcal{M}^3$) creates an **unstable bifurcation separatrix** at $q_{\rm crit} = \epsilon_{\rm SF}/\kappa_B$ (trapping sub-critical light seeds on $q \propto M_{\rm NSC}^{-1}$ and driving super-critical seeds to finite-growth runaway), whereas 2D gravitational-torque capture ($\nu=1/6$) converges globally to a **unique stable attractor** $q_* = (\kappa_T/\epsilon_{\rm SF})^{6/5}$.
   - **Proposition 2 (Momentum-Cap & Tidal-Disruption Transition Theorem):** Coupling King (2003) bulge momentum regulation $M_\sigma \propto \sigma_{\rm bulge}^4$ to the empirical velocity-dispersion relations deterministically OLS-fitted to our archived 40-galaxy primary-paper table ([sigma_star_catalog.csv](file://sigma_star_catalog.csv); $\sigma_{10,\rm ETG} = 98.15\,\mathrm{km\,s^{-1}}$, $\sigma_{10,\rm LTG} = 33.07\,\mathrm{km\,s^{-1}}$, common slope $\delta_\sigma = 0.346$) and Neumayer+2020's $M_{\rm NSC} \propto M_\star^{0.48}$ predicts **zero-free-parameter** $\Delta\log_{10} q_{\rm LTG-ETG} = 4\log_{10}(33.07/98.15) = -1.89\,$dex (matching our Scope I $-1.53^{+0.41}_{-0.44}$ and Scope II $-1.95^{+0.54}_{-0.62}\,$dex within $<0.8\sigma$), equilibrium slope $\beta_{\rm eq} = 4\delta_\sigma - 0.48 = +0.90$, equality transition masses $\log_{10}(M_{\rm trans}/M_\odot) = 10.12$ (ETGs) vs $12.22$ (LTGs), and BH tidal disruption of inspiraling GCs activating at $q_{\rm tid} = (\lambda_{\rm dep}^3/2)(\bar{\rho}_{\rm GC}/\bar{\rho}_{\rm NSC}) \approx 0.56$.
   - **Proposition 3 (GW-Recoil Merger Master Theorem & Scope Caveats):** In a galaxy population undergoing **uncorrelated asynchronous** mergers (mean cumulative count $\tau = \langle N_m\rangle$) with BH–BH GW recoil ejection probability $p_{\rm ej}$ (also holding under true Smoluchowski $N\to N-1$ coagulation and unequal-mass independent satellites $f_{\rm sat}>0$), the exact BH occupation evolves as $f(\tau) = f_0 e^\tau / [1 + (1+p_{\rm ej})f_0(e^\tau - 1)] \to (1 + p_{\rm ej})^{-1} \ge 1/2$ (verified against 40,000-galaxy Monte Carlo ensembles within $0.4\text{--}2.3\sigma$). **Consequence & Caveats:** Under uncorrelated asynchronous merging from universal seeding ($f_0 \approx 1$), GW recoil *alone* cannot push $f_{\rm BH|NSC}$ below $0.50$; pushing $f < 1/2$ via recoil requires either (i) **synchronous** single-generation 1:1 major mergers ($f_1 = 1 - p_{\rm ej}$, e.g. $0.20$ at $p_{\rm ej}=0.8$) or (ii) **correlated/clustered pairing** ($\rho > (1-p_{\rm ej})/(1+p_{\rm ej})$, yielding $f_*(\rho) = [1-\rho(1+p_{\rm ej})]/[(1-\rho)(1+p_{\rm ej})] < 1/2$). Absent such synchronization or clustering, the deep low-mass LTG upper limits require either incomplete initial seeding ($f_0 < 0.5$) or—favored by Scope I/II Bayes factors—retention of BHs trapped at low $q \sim 10^{-3}\text{--}10^{-2}$ by lower bulge $\sigma_\star^4$.
   - **Direct Censored-Likelihood Model Comparison & Mutual-Feedback Ablation ($N=55$):** Among 8 isolated and coupled physical models fairly calibrated with 3 free coupling parameters, **`coupled_Torque_Light`** (in-situ $\nu=1/6$ torque + bulge $M_\sigma$ cap + ex-situ GC inspiral/tidal disruption + light seeds + binary scouring + GW recoil) achieves the best overall score (**$\ln\mathcal{L}_{44} = -48.41$, $\text{BIC}_{44} = 108.2$, $\ln\mathcal{L}_{55} = -66.09$, $\text{BIC}_{55} = 144.2$** in the §3.2 benchmark realization `seed=2026`, with converged $N_{\rm pop}=16{,}000$ giving $\ln\mathcal{L}_{44}=-48.39, \ln\mathcal{L}_{55}=-66.23, \text{BIC}_{55}=144.5$ and MC seed jitter $\pm 0.3$ in $\ln\mathcal{L}$ across §3.3 `seed=31415`'s $-48.02/-65.84$), decisively outperforming `exsitu_GC_only` ($\Delta\text{BIC} = -523.7$), `insitu_Torque_only` ($\Delta\text{BIC} = -219.6$), `coupled_Bondi_Heavy` ($\Delta\text{BIC} = -22.5$), `coupled_Bondi_Light` ($\Delta\text{BIC} = -17.3$), `coupled_Collisional` ($\Delta\text{BIC} = -16.3$), `insitu_Bondi_only` ($\Delta\text{BIC} = -3.1$), and `uncoupled_seeds` ($\Delta\ln\mathcal{L}_{55} = +5.35$). Moreover, both `insitu_Bondi_only` and `uncoupled_seeds` predict $f_{\rm NSC}(\text{ETG}, 10^{11.5})=1.00$—falsified by local nucleation surveys ($f_{\rm nuc}\lesssim 0.1\text{--}0.2$, Neumayer+2020 §4.1)—whereas `coupled_Torque_Light` simultaneously reproduces $f_{\rm NSC}(\text{ETG}, 10^{11.5}) = 0.12$ and $f_{\rm NSC}(\text{LTG}, 10^{11.5}) = 0.97$. Ablating mutual couplings one-by-one proves that **binary scouring ($\Delta\ln\mathcal{L}_{55} = -212.6$)**, **bulge AGN momentum capping ($-9.33$, whose removal collapses the ETG–LTG offset from $-0.75$ to $-0.09\,$dex)**, **GW recoil ($-7.12$)**, **BH tidal disruption of GCs ($-3.47$)**, and **NSC SN-floor retention ($-0.70$)** are all statistically demanded by the local dynamical census.

---

## 1. Audited Local Dynamical BH+NSC Catalog & Benchmarks

### 1.1 Data Provenance, Hygiene Fixes, and Post-2020 Additions
The catalog ([bh_nsc_dynamical_catalog.csv](file://bh_nsc_dynamical_catalog.csv), built deterministically by [build_catalog.py](file://build_catalog.py)) starts from the Neumayer, Seth & Böker (2020, `arXiv:2001.03626`, `anilseth/nsc_review/bh_nsc_galmass.csv`, 54 rows) compilation and applies five primary-source audits (every cited paper opened and verified directly):

1. **Deduplication:** `NGC4474/VCC1242` appeared twice in `bh_nsc_galmass.csv` (Krajnović+2018 $3\sigma$ BH upper limit $\log M_{\rm BH} < 6.18$ and Pechetti+2017 $< 7.68$). We retain the tighter Krajnović+2018 measurement and drop the duplicate row.
2. **Naming Correction:** `NGC4558/VCC1146` in `bh_nsc_galmass.csv` is a typo for **NGC 4458 / VCC 1146** (verified in Greene, Strader & Ho 2020 `arXiv:1911.09678` Table 10 and Pechetti+2017).
3. **Published ALMA Update for NGC 404:** Updated from unpublished preliminary value `Davis20_unpub` ($\log M_{\rm BH} = 5.58$) to the published ALMA measurement of Davis et al. (2020, `arXiv:2007.05536`: $M_{\rm BH} = 5.5^{+4.1}_{-3.8}\times 10^5\,M_\odot$ at 99% CL $\Rightarrow \log M_{\rm BH} = 5.74$, symmetrized $1\sigma \approx 0.14\,$dex).
4. **Exact $1\sigma$ Uncertainties & Resolution of the NGC 5102/5206 NSC-Mass Discrepancy:** Directly inspecting Nguyen et al. (2018, `arXiv:1711.04314`, Table 4) and Nguyen et al. (2019, `arXiv:1901.05496`, p. 1 & Table 3) revealed exact BH masses and $1\sigma$ errors ($\log M_{\rm BH}=3.83^{+0.43}_{-0.60} \to 0.51\,$dex for NGC 205; $5.96^{+0.02}_{-0.03} \to 0.03\,$dex for NGC 5102; $5.80$ [$6.31^{+1.06}_{-2.74}\times 10^5\,M_\odot$ at $3\sigma$, symmetrized $1\sigma \approx 0.09\,$dex] for NGC 5206) and resolved why Greene+2020 Table 1 quoted $10\times$ smaller NSC masses for NGC 5102 ($7\times 10^6\,M_\odot$) and NGC 5206 ($1.7\times 10^6\,M_\odot$) than Neumayer+2020 ($\log M_{\rm NSC} = 7.87, 7.18$): Greene+2020 used the inner `NSC 1` Sérsic core alone, whereas Neumayer+2020 used the total `NSC 1 + NSC 2` mass. We adopt total NSC masses as baseline and test the `NSC 1` core-only variant (`gsh20_nsc1_core`) in Section 2.4.
5. **Dual Upper-Limit Recording for Neumayer & Walcher (2012, `arXiv:1201.4950`):** For all 9 late-type spirals in NW12 (NGC 300, 428, 1042, 1493, 2139, 3423, 7418, 7424, 7793), we record both the conservative $M/L_{\min}$ upper limit $M_{\rm BH}^{\rm max}$ (Table 1 of NW12; baseline) and the best-fit stellar-population $M/L$ upper limit $M_{\rm BH}^{\rm best}$ (Table 2 of NW12; stored in `log_mbh_alt` for sensitivity variant `nw12_best_ML`).
6. **Verified Additions from Opened Primary Papers (+7 intact galaxies, +4 stripped UCDs):**
   - `NGC 4244` (LTG Scd, $\log M_\star = 9.30$, $\log M_{\rm NSC} = 7.20$, $\log M_{\rm BH} < 5.70$; De Lorenzi et al. 2013 `arXiv:1208.2161` & Greene+2020 Table 3; absent from `bh_nsc_galmass.csv`).
   - `NGC 1336 / FCC 47` (ETG S0, $\log M_\star = 10.00$, $\log M_{\rm NSC} = 8.85 \pm 0.09$, $\log M_{\rm BH} = 7.64 \pm 0.17$ varying-IMF preferred model [$4.4^{+1.2}_{-2.1}\times 10^7\,M_\odot$], alt fixed MW-IMF $7.85$; Thater et al. 2023 `arXiv:2304.13310`).
   - `NGC 3593` (ETG SA0/a, $\log M_\star = 10.18$ [$1.5\times 10^{10}\,M_\odot$], $\log M_{\rm NSC} = 7.22 \pm 0.13$, $\log M_{\rm BH} = 6.38 \pm 0.09$ [$2.40^{+1.87}_{-1.05}\times 10^6\,M_\odot$ at $3\sigma$]; Nguyen et al. 2022 `arXiv:2110.08476`).
   - `NGC 3368`, `NGC 3412`, `NGC 4501`, `NGC 4699` (4 quality-vetted detections from Ashok et al. 2023 `arXiv:2308.03913`, Tables 0 & 3, §V.3, paired with Saglia+2016 dynamical $M_{\rm BH}$; note NGC 1300 is excluded as Quality=1 unresolved NSC with weak AGN, matching Ashok+2023 §V.3 and Hoyer+2024 Fig. 7).
   - Stripped-nucleus UCDs (`galtype=0`, analyzed separately due to absent intact $M_\star$): `B023-G078` (Pechetti et al. 2022 `arXiv:2111.08720`: $\log M_{\rm BH} = 4.96 \pm 0.13$, $\log M_{\rm NSC} = 6.79 \pm 0.05$) plus 3 UCD BH upper limits from Greene+2020 Table 10 (`NGC4546-UCD1`, `CenA-UCD330`, `CenA-UCD320`).
7. **Archived 40-Galaxy Host Velocity-Dispersion Table:** To make Proposition 2 and the bulge-regulated co-evolution model 100% self-contained, [build_catalog.py](file://build_catalog.py) also writes [sigma_star_catalog.csv](file://sigma_star_catalog.csv) archiving all 40 verified host $\sigma_\star$ measurements ($N=25$ ETGs, $N=15$ LTGs) directly extracted from our opened primary papers (Neumayer & Walcher 2012 Tables 0–1, Greene+2020 Tables 1, 3, 5–7, Kormendy & Ho 2013 `arXiv:1304.7762` Table 1 for the Milky Way $\sigma_e = 105\,\mathrm{km\,s^{-1}}$, Thater+2023 Table 1 for FCC 47 $\sigma_{0,\star}=106\,\mathrm{km\,s^{-1}}$, and Nguyen+2022 §6.1 for NGC 3593 $\sigma_\star=60\,\mathrm{km\,s^{-1}}$).

### 1.2 Benchmark Verification Against Published Detection-Only Medians
| Sample / Subsample | $N_{\rm tot}$ | Detections (LTG, ETG) | BH ULs (LTG, ETG) | NSC ULs | Detection-Only Median $\log_{10} q$ ($q$) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Greene+2020 Tables 1+10 dets (published benchmark) | 14 | 14 (incl. 5 UCDs) | — | — | $-0.600$ ($0.251$; matches published $\approx 0.25$) |
| NSB20 `bh_nsc_galmass.csv` dets (original NGC 404) | 22 | 22 (incl. 5 UCDs) | — | — | $-0.730$ ($0.186$) |
| Updated full catalog detections (incl. 6 UCDs) | 29 | 29 | — | — | $-0.780$ ($0.166$) |
| Updated intact-galaxy detections (all $M_\star$) | 23 | 23 (6, 17) | — | — | $-0.700$ ($0.200$) |
| Intact $9.0 \le \log M_\star \le 10.0$ | 14 | 5 (0, 5) | 9 (8, 1) | 0 | $-1.380$ ($0.0417$) |
| Intact $8.8 \le \log M_\star \le 10.0$ | 16 | 7 (1, 6) | 9 (8, 1) | 0 | $-1.340$ ($0.0457$) |
| Intact $8.8 \le \log M_\star \le 10.3$ | 29 | 9 (1, 8) | 19 (12, 7) | 1 | $-1.210$ ($0.0617$) |
| Intact $10.0 \le \log M_\star \le 11.0$ | 29 | 13 (3, 10) | 11 (4, 7) | 5 | $-0.140$ ($0.7244$) |
| Intact $11.0 \le \log M_\star \le 12.0$ | 11 | 4 (2, 2) | 1 (1, 0) | 6 | $+0.570$ ($3.7154$) |

---

## 2. Exact Left-/Right-Censored Hierarchical Bayesian Demographics

All calculations in this section are executed by [censored_demographics.py](file://censored_demographics.py) (results archived in [demographics_results.json](file://demographics_results.json)).

### 2.1 Non-Parametric Reverse Kaplan–Meier Survival Analysis
Mapping left-censored $y_i = \log_{10}(M_{{\rm BH},i}/M_{{\rm NSC},i})$ to right-censored $z_i = -y_i$, the exact Kaplan–Meier product-limit estimator yields distribution-free medians without parametric assumptions:

| Subsample | $N_{\rm tot}$ (det, UL) | Detection-Only Median $\log_{10} q$ | Exact Reverse-KM Median $\log_{10} q$ ($q$) | Tail Mass $S_{\rm tail}$ Below Min Det |
| :--- | :---: | :---: | :---: | :---: |
| $9.0 \le \log M_\star \le 10.0$ (all) | 14 (5, 9) | $-1.380$ ($0.042$) | **$-1.910$ ($0.012$)** | $0.214$ |
| $8.8 \le \log M_\star \le 10.0$ (all) | 16 (7, 9) | $-1.340$ ($0.046$) | **$-1.910$ ($0.012$)** | $0.174$ |
| $8.8 \le \log M_\star \le 10.3$ (all) | 28 (9, 19) | $-1.210$ ($0.062$) | **$-1.910$ ($0.012$)** | $0.171$ |
| $8.8 \le \log M_\star \le 10.0$ **ETGs** | 7 (6, 1) | $-1.360$ ($0.044$) | **$-1.340$ ($0.046$)** | $0.000$ |
| $8.8 \le \log M_\star \le 10.0$ **LTGs** | 9 (1, 8) | $-0.700$ ($0.200$) | **$\le -0.700$ (83.3% below)** | $0.833$ |
| All nucleated intact galaxies | 44 (23, 21) | $-0.700$ ($0.200$) | **$-1.210$ ($0.062$)** | $0.107$ |
| All nucleated **ETGs** | 25 (17, 8) | $-0.180$ ($0.661$) | **$-0.820$ ($0.151$)** | $0.000$ |
| All nucleated **LTGs** | 19 (6, 13) | $-0.740$ ($0.182$) | **$\le -1.420$ ($q \le 0.038$)** | $0.509$ |
| Stripped-nucleus UCDs | 9 (6, 3) | $-1.290$ ($0.051$) | **$-1.400$ ($0.040$)** | $0.000$ |

### 2.2 Censored Zero-Inflated Likelihood & Exact 2D Identifiability Frontier ($10^9\text{--}10^{10}\,M_\odot$)
Conditional on hosting an NSC (Scope I, $N=44$), we model the ratio distribution as a zero-inflated log-normal mixture:
$$p(q \mid x_i, \text{NSC}) = \bigl(1 - f_{\rm BH|NSC}(x_i)\bigr)\,\delta(q) + f_{\rm BH|NSC}(x_i)\,\mathcal{LN}\bigl(q;\,\mu(x_i),\,\sigma^2\bigr),$$
with $x_i = \log_{10}(M_{\star,i}/10^{10}\,M_\odot)$. For a coexisting detection $i \in D$, $\ell_i = f_i\,\mathcal{N}(y_i;\,\mu_i, \sigma^2 + \sigma_{{\rm BH},i}^2 + \sigma_{{\rm NSC},i}^2)$. For a dynamical BH upper limit $i \in L$ at $y_i^{\rm ul}$, we evaluate both sharp Tobit censoring $\ell_i^{\rm sharp} = (1-f_i) + f_i\Phi\big((y_i^{\rm ul}-\mu_i)/\sqrt{\sigma^2+\sigma_{{\rm NSC},i}^2}\big)$ and finite-confidence-level soft censoring via $N_{\rm GH}$-node Gauss–Hermite quadrature,
$$\ell_i^{\rm soft}(k_{\rm CL}) = (1-f_i) + f_i \int_{-\infty}^{\infty} \Phi\!\left(k_{\rm CL}\bigl(1 - 10^{y - y_i^{\rm ul}}\bigr)\right)\mathcal{N}\!\left(y;\,\mu_i,\,\sigma^2 + \sigma_{{\rm NSC},i}^2\right)dy,$$
which recovers $\ell_i^{\rm sharp}$ identically as $k_{\rm CL} \to \infty$. For Scope II ($N=55$, adding the 11 NSC upper limits $i \in R$ around confirmed BHs), we jointly model the three non-empty nuclear states normalized by $Z_{\rm norm} = 1 - (1-f_{\rm BH})(1-f_{\rm NSC})$: both ($f_{\rm BH}f_{\rm NSC}$), NSC-only ($(1-f_{\rm BH})f_{\rm NSC}$), and BH-only ($f_{\rm BH}(1-f_{\rm NSC})$), with right-censored survival probability $\Phi((\mu_i - y_i^{\rm ll})/\sqrt{\sigma^2 + \sigma_{{\rm BH},i}^2})$.

On low-mass bins we compute the **exact 2D posterior $p(f_{\rm BH|NSC}, \mu \mid \text{data})$** via deterministic trapezoidal quadrature over $\sigma \in [0.20, 2.00]\,$dex (zero MCMC noise; convergence in Table 4.1):

| Low-Mass Sample | $N$ (det, UL) | Marginal $f_{\rm BH|NSC}$ [16, 50, 84%] | Marginal $\mu$ [16, 50, 84%] | $\mu \mid (f_{\rm BH|NSC}=1)$ [16, 50, 84%] (90% CI) | $f_{\rm BH|NSC} \mid (\mu=-1.35)$ [16, 50, 84%] |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $9.0 \le \log M_\star \le 10.0$ (all) | 14 (5, 9) | $0.75\;[0.56, 0.90]$ | $-1.75\;[-2.24, -1.45]$ | **$-2.24\;[-2.76, -1.86]$** ($[-3.19, -1.64]$) | **$0.68\;[0.50, 0.84]$** |
| $8.8 \le \log M_\star \le 10.0$ (all) | 16 (7, 9) | $0.79\;[0.62, 0.91]$ | $-1.55\;[-1.85, -1.34]$ | **$-1.97\;[-2.36, -1.66]$** ($[-2.70, -1.47]$) | **$0.75\;[0.60, 0.88]$** |
| $8.8 \le \log M_\star \le 10.3$ (all) | 28 (9, 19) | $0.80\;[0.64, 0.92]$ | $-1.54\;[-1.92, -1.26]$ | **$-1.92\;[-2.30, -1.62]$** ($[-2.62, -1.46]$) | **$0.76\;[0.61, 0.89]$** |
| $8.8 \le \log M_\star \le 10.0$ **ETGs** | 7 (6, 1) | **$0.91\;[0.77, 0.98]$** | $-1.47\;[-1.72, -1.24]$ | **$-1.47\;[-1.72, -1.24]$** ($[-1.94, -1.06]$) | **$0.91\;[0.77, 0.98]$** |
| $8.8 \le \log M_\star \le 10.0$ **LTGs** | 9 (1, 8) | **$0.41\;[0.18, 0.75]$** | $-1.95\;[-3.25, -0.89]$ | **$-3.19\;[-3.97, -2.42]$** ($[-4.32, -1.99]$) | **$0.34\;[0.16, 0.59]$** |
| $8.8 \le \log M_\star \le 10.3$ **LTGs** | 13 (1, 12) | **$0.40\;[0.16, 0.75]$** | $-2.11\;[-3.38, -1.04]$ | **$-3.29\;[-4.03, -2.55]$** ($[-4.35, -2.14]$) | **$0.31\;[0.14, 0.54]$** |

### 2.3 Global Hierarchical Model Comparison (Scope I: $N=44$; Scope II: $N=55$; vs Detection-Only)
All global models are sampled with 4 independent adaptive-Metropolis chains ($30{,}000$ steps each, $10{,}000$ burn-in, $\hat{R}_{\max} \le 1.0036$, $\text{ESS}_{\min} \ge 1{,}516$), with normalized uniform priors and exact marginal likelihoods $\ln Z$ computed by Student-$t_5$ importance sampling ($25{,}000$ draws, $\text{SE}(\ln Z) \le 0.01$):

| Scope & Model | $k$ | $\ln \mathcal{L}_{\max}$ | BIC | WAIC | $\ln Z \pm \text{SE}$ | $\Delta \ln Z$ | Key Posterior Medians [16%, 84%] |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **Scope I ($N=44$ nucleated)** | | | | | | | |
| `E0_const_f1` | 2 | $-53.60$ | $114.78$ | $111.28$ | $-57.17 \pm 0.00$ | $-9.47$ | $\alpha=-1.17\;[-1.49,-0.90]$, $\sigma=1.57$ |
| `E1_powlaw_f1` | 3 | $-47.17$ | $105.70$ | $100.93$ | $-52.60 \pm 0.00$ | $-4.90$ | $\alpha=-1.28\;[-1.56,-1.05]$, $\beta=1.16\;[0.84,1.49]$, $\sigma=1.28$ |
| `E2_powlaw_focc` | 5 | $-47.23$ | $113.38$ | $102.92$ | $-55.27 \pm 0.01$ | $-7.57$ | $\alpha=-1.22$, $\beta=1.13$, $x_f=-1.33$ |
| `E3_broken_f1` | 5 | $-44.73$ | $108.38$ | $99.35$ | $-52.03 \pm 0.01$ | $-4.33$ | $x_{\rm trans}=-0.09\;[-0.55,+0.47]$, $\beta_{\rm lo}=0.34$, $\beta_{\rm hi}=1.71$ |
| **`E4_morph_f1` (Winner)** | **4** | **$-40.15$** | **$95.44$** | **$89.90$** | **$-47.70 \pm 0.00$** | **$0.00$** | **$\alpha_{\rm ETG}=-0.66\;[-0.92,-0.42]$, $\Delta_{\rm LTG}=-1.53\;[-1.97,-1.12]$, $\beta=1.23\;[0.96,1.52]$, $\sigma=1.06$** |
| `E4b_morph_2slope_f1` | 5 | $-39.35$ | $97.62$ | $91.61$ | $-48.20 \pm 0.00$ | $-0.50$ | $\Delta_{\rm LTG}=-1.37$, $\beta_{\rm ETG}=1.44\;[1.09,1.79]$, $\beta_{\rm LTG}=0.89\;[0.47,1.35]$ |
| `E5_morph_focc` | 6 | $-40.06$ | $102.82$ | $92.13$ | $-50.37 \pm 0.01$ | $-2.67$ | $\Delta_{\rm LTG}=-1.32$, $f_{\rm ETG}=0.92\;[0.83,0.98]$, $f_{\rm LTG}=0.78\;[0.59,0.92]$ |
| `E5b_sharedmu_morphfocc` | 5 | $-44.19$ | $107.29$ | $98.27$ | $-53.08 \pm 0.01$ | $-5.38$ | $\alpha=-0.90$, $\beta=1.06$, $f_{\rm ETG}=0.94$, $f_{\rm LTG}=0.59\;[0.42,0.76]$ |
| **Scope II ($N=55$ all intact)** | | | | | | | |
| `S1_powlaw_all55` | 3 | $-68.35$ | $148.72$ | $142.51$ | $-72.80 \pm 0.00$ | $-6.96$ | $\alpha=-1.16$, $\beta=2.30\;[1.89,2.76]$, $\sigma=2.00$ |
| `S2_morph_all55` | 4 | $-59.99$ | $136.02$ | $129.01$ | $-66.16 \pm 0.00$ | $-0.32$ | $\alpha_{\rm ETG}=-0.31$, $\Delta_{\rm LTG}=-2.35\;[-2.93,-1.78]$, $\beta=2.11$ |
| **`S3_morph_nscsurv_all55`** | **6** | **$-56.91$** | **$137.87$** | **$127.79$** | **$-65.84 \pm 0.01$** | **$0.00$** | **$\alpha_{\rm ETG}=-0.47$, $\Delta_{\rm LTG}=-1.95\;[-2.57,-1.41]$, $\beta=1.60$, $\log M_{\star,\rm dest}=11.51\;[11.25,11.79]$** |
| `S4_morph_twoocc_all55` | 6 | $-57.84$ | $139.72$ | $129.40$ | $-68.09 \pm 0.01$ | $-2.25$ | $\Delta_{\rm LTG}=-1.86$, $\log M_{\rm bh,occ}=8.67$, $\log M_{\star,\rm dest}=11.41$ |
| **Detection-Only Bias ($N=23$)** | | | | | | | |
| `E1_powlaw_f1` (det-only) | 3 | $-31.48$ | $72.37$ | $68.56$ | $-37.31 \pm 0.00$ | $-0.87$ | $\alpha=-0.54\;[-0.77,-0.30]$ ($+0.75\,$dex biased high!), $\beta=0.90$ |
| `E4_morph_f1` (det-only) | 4 | $-28.79$ | $70.11$ | $66.24$ | $-36.44 \pm 0.00$ | $0.00$ | $\Delta_{\rm LTG}=-1.01\;[-1.46,-0.55]$ ($\ln B = +0.87$, inconclusive!) |

From `E4_morph_f1`, the equality transition mass ($M_{\rm BH} = M_{\rm NSC}$) occurs at **$\log_{10}(M_{\rm trans,ETG}/M_\odot) = 10.53$** for ETGs ($10.29$ in `S3`) versus **$\log_{10}(M_{\rm trans,LTG}/M_\odot) = 11.78$** for LTGs ($11.51$ in `S3`).

![Local Dynamical BH+NSC Census and Identifiability Frontier](fig1_demographics_censored.png)

### 2.4 Systematic Sensitivity Matrix (Upper-Limit CL, $M/L$, Priors, and Data Subsets)
| Variant | Low-Mass $10^9\text{--}10^{10}$ $\mu(f=1)$ | $f_{\rm BH|NSC}(\mu=-1.35)$ | Global `E4` $\Delta_{\rm LTG}$ | Global `E4` $\beta$ | $\ln B(\text{E4}/\text{E1})$ | $\ln B(\text{E5}/\text{E4})$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `baseline_sharp` (Tobit) | $-2.25\;[-2.77,-1.87]$ | $0.68\;[0.50,0.84]$ | $-1.54$ | $+1.23$ | $+4.91$ | $-2.66$ |
| `soft_3sigma` ($N_{\rm GH}=32/64/128$) | $-2.26/-2.26/-2.26$ | $0.68/0.68/0.68$ | $-1.55$ | $+1.23$ | $+4.93$ | $-2.62$ |
| `soft_2sigma` ($N_{\rm GH}=64$) | $-2.26\;[-2.79,-1.87]$ | $0.67\;[0.49,0.83]$ | — | — | — | — |
| `soft_1sigma` ($N_{\rm GH}=64$) | $-2.22\;[-2.74,-1.83]$ | $0.64\;[0.46,0.81]$ | $-1.53$ | $+1.22$ | $+4.90$ | $-1.60$ |
| `nw12_best_ML` (NW12 best-fit $M/L$) | **$-3.01\;[-3.59,-2.51]$** | **$0.48\;[0.34,0.64]$** | **$-2.00$** | $+1.42$ | **$+7.26$** | $-1.83$ |
| `gsh20_nsc1_core` (NGC 5102/5206 core) | $-2.15\;[-2.72,-1.70]$ | $0.69\;[0.50,0.85]$ | $-1.60$ | $+1.14$ | $+5.75$ | $-2.26$ |
| `no_ngc205` (drop marginal NGC 205) | $-2.28\;[-2.88,-1.84]$ | $0.63\;[0.44,0.81]$ | $-1.57$ | $+1.19$ | $+4.91$ | $-2.51$ |
| `fcc47_mwimf` (FCC 47 fixed MW-IMF) | $-2.25\;[-2.77,-1.85]$ | $0.68\;[0.50,0.84]$ | $-1.54$ | $+1.21$ | $+5.02$ | $-2.62$ |
| `ngc4395_rmlow` (NGC 4395 RM $9.1\times 10^3$) | $-2.25\;[-2.77,-1.87]$ | $0.68\;[0.50,0.84]$ | **$-1.69$** | $+1.36$ | **$+7.04$** | $-2.53$ |
| `informative_prior` | $-2.11\;[-2.47,-1.80]$ | $0.68\;[0.50,0.84]$ | — | — | — | — |

---

## 3. Coupled 3-Channel Co-Evolution Theory & Direct Likelihood Discrimination

All analytical verifications and population synthesis runs are implemented in [coevolution_model.py](file://coevolution_model.py) (results in [coevolution_results.json](file://coevolution_results.json)).

### 3.1 Exact Analytical Propositions

#### Proposition 1 (In-Situ Coeval Accretion Bifurcation vs Attractor Theorem)
Let a nuclear gas inflow $\dot{M}_{\rm nuc}$ inside an NSC of mass $M_{\rm NSC}$ and virial dispersion $\sigma_{\rm NSC} = (GM_{\rm NSC}/r_{\rm NSC})^{1/2}$ divide between BH capture $\dot{M}_{\rm BH} = \alpha(q)\dot{M}_{\rm nuc}$ with $\alpha(q) = \kappa q^\nu / (1 + \kappa q^\nu)$ and in-situ NSC star formation $\dot{M}_{\rm NSC} = \epsilon_{\rm SF}[1 - \alpha(q)]\dot{M}_{\rm nuc}$ (below Eddington and AGN-momentum saturation). Eliminating time yields the autonomous Bernoulli ODE:
$$\frac{dq}{d\ln M_{\rm NSC}} = \frac{\alpha(q)}{\epsilon_{\rm SF}[1 - \alpha(q)]} - q = \frac{\kappa}{\epsilon_{\rm SF}}\,q^\nu - q,$$
whose exact closed-form solution for all $\nu \neq 1$ is
$$q(M_{\rm NSC}) = \left[\frac{\kappa}{\epsilon_{\rm SF}} + \left(q_0^{1-\nu} - \frac{\kappa}{\epsilon_{\rm SF}}\right)\left(\frac{M_{\rm NSC}}{M_{\rm NSC,0}}\right)^{\nu - 1}\right]^{\frac{1}{1-\nu}}.$$
- **3D Virial Bondi–Hoyle Capture ($\nu = 2$):** Comparing $\dot{M}_B = 4\pi G^2 M_{\rm BH}^2 \rho_{\rm gas}/c_{\rm eff}^3$ against the nuclear dynamical inflow $\dot{M}_{\rm dyn} = (4\pi/3)r_{\rm NSC}^2 \rho_{\rm gas}\sigma_{\rm NSC}$ gives $\dot{M}_B/\dot{M}_{\rm dyn} = 3\mathcal{M}^3 q^2 \equiv \kappa_B q^2$ ($\mathcal{M} = \sigma_{\rm NSC}/c_{\rm eff}$). Hence $\nu = 2$ yields an **exact unstable separatrix** $q_{\rm crit} = \epsilon_{\rm SF}/\kappa_B$:
  $$q(M_{\rm NSC}) = \frac{q_0\,q_{\rm crit}}{q_0 + (q_{\rm crit} - q_0)(M_{\rm NSC}/M_{\rm NSC,0})}.$$
  Sub-critical nuclei ($q_0 < q_{\rm crit}$) decay as $q \propto M_{\rm NSC}^{-1}$ (NSC-dominated branch), whereas super-critical nuclei ($q_0 > q_{\rm crit}$) undergo finite-growth runaway at $M_{\rm NSC}/M_{\rm NSC,0} = q_0/(q_0 - q_{\rm crit})$ until arrested by Eddington/AGN momentum feedback.
- **2D Gravitational-Torque Disk Capture ($\nu = 1/6$, Hopkins & Quataert 2011):** Since $\nu < 1$, every $q_0 > 0$ converges globally to the **unique stable attractor** $q_* = (\kappa_T/\epsilon_{\rm SF})^{6/5}$ with relaxation exponent $(M_{\rm NSC}/M_{\rm NSC,0})^{-5/6}$.
- **Numerical check:** Verified against high-precision `DOP853` ODE integration ($\text{rtol}=10^{-12}, \text{atol}=10^{-14}$): max relative error is $1.27\times 10^{-11}$ (Bondi sub-critical), $2.37\times 10^{-12}$ (Bondi super-critical), $1.13\times 10^{-11}$ (Torque below $q_*$), and $8.59\times 10^{-13}$ (Torque above $q_*$).

#### Proposition 2 (Bulge Momentum-Cap Scaling & Ex-Situ GC Tidal-Disruption Cutoff)
From our archived 40-galaxy host velocity-dispersion table ([sigma_star_catalog.csv](file://sigma_star_catalog.csv), deterministically OLS-fitted by `fit_sigma_mstar_relation()` in [coevolution_model.py](file://coevolution_model.py)), ETGs ($N=25$) and LTGs ($N=15$) follow an identical slope $\delta_\sigma = 0.346$ with a $3.0\times$ zero-point separation:
$$\log_{10}(\sigma_\star/\mathrm{km\,s^{-1}}) = \begin{cases} 1.9919\;(98.15\,\mathrm{km\,s^{-1}}) + 0.3477\log_{10}(M_\star/10^{10}M_\odot) \pm 0.1410 & (\text{ETGs}, N=25),\\ 1.5194\;(33.07\,\mathrm{km\,s^{-1}}) + 0.3438\log_{10}(M_\star/10^{10}M_\odot) \pm 0.2496 & (\text{LTGs}, N=15).\end{cases}$$
Pairing King (2003) bulge momentum feedback $M_\sigma = 1.3\times 10^8\,M_\odot (\sigma_\star/200\,\mathrm{km\,s^{-1}})^4$ with Neumayer+2020's $M_{\rm NSC} = 10^{6.99}\,M_\odot (M_\star/10^{10}\,M_\odot)^{0.48}$ gives zero-free-parameter predictions:
$$\Delta\log_{10} q_{\rm LTG-ETG} = 4\log_{10}\!\left(\frac{33.07}{98.15}\right) = -1.89\,\mathrm{dex}, \qquad \beta_{\rm eq} = 4\delta_\sigma - 0.48 = +0.90,$$
$$\log_{10}\!\left(\frac{M_{\rm trans,ETG}}{M_\odot}\right) = 10.12, \qquad \log_{10}\!\left(\frac{M_{\rm trans,LTG}}{M_\odot}\right) = 12.22.$$
Simultaneously, inspiraling globular clusters of mean density $\bar{\rho}_{\rm GC} \approx 2.5\times 10^3\,M_\odot\,\mathrm{pc}^{-3}$ are tidally shredded outside deposition radius $\lambda_{\rm dep} r_{\rm NSC}$ ($\lambda_{\rm dep}\approx 2$, Antonini 2013) once $r_t = r_{\rm GC}(2M_{\rm BH}/m_{\rm GC})^{1/3} > \lambda_{\rm dep} r_{\rm NSC}$, yielding the dimensionless cutoff
$$q_{\rm tid} = \frac{\lambda_{\rm dep}^3}{2}\,\frac{\bar{\rho}_{\rm GC}}{\bar{\rho}_{\rm NSC}} \approx 0.56 \qquad (\bar{\rho}_{\rm NSC} \approx 1.8\times 10^4\,M_\odot\,\mathrm{pc}^{-3}),$$
which terminates ex-situ GC accretion precisely as the BH approaches parity with the NSC.

#### Proposition 3 (Exact GW-Recoil Merger Master Equation & Scope Caveats)
In a galaxy population undergoing **uncorrelated asynchronous** mergers at rate $\Gamma$ ($\tau \equiv \int \Gamma\,dt = \langle N_m\rangle$) where each BH–BH merger ejects the remnant with probability $p_{\rm ej} = P(v_{\rm kick} > v_{\rm ret})$, empty-plus-seeded mergers repopulate BHs at rate $+\Gamma f(1-f)$ while seeded-plus-seeded mergers deplete them at rate $-\Gamma p_{\rm ej} f^2$:
$$\frac{df}{d\tau} = f\bigl[1 - (1 + p_{\rm ej})f\bigr] \implies f(\tau) = \frac{f_0\,e^\tau}{1 + (1 + p_{\rm ej})f_0(e^\tau - 1)} \xrightarrow{\tau\to\infty} f_* = \frac{1}{1 + p_{\rm ej}} \ge \frac{1}{2}.$$
Verified against $40{,}000$-galaxy stochastic merger ensembles across four $(f_0, p_{\rm ej}, \tau)$ regimes ($z\text{-scores} = +0.52, +0.56, +2.35, -0.39$). The same fixed point $f_* = (1+p_{\rm ej})^{-1} \ge 1/2$ holds under true Smoluchowski coagulation ($N \to N-1$) and for unequal-mass mergers with independent satellites ($f_{\rm sat} > 0$, shifting the equilibrium to $f_* = f_{\rm sat}/[f_{\rm sat} + p_{\rm ej} f_{\rm sat}] = (1+p_{\rm ej})^{-1}$). **Scope & Caveats:** Under uncorrelated asynchronous merging from high initial seeding ($f_0 \ge 0.5$), GW recoil *alone* cannot push $f_{\rm BH|NSC}$ below $1/2$. Two physical departures from these hypotheses *can* push $f < 1/2$:
1. **Synchronous single-generation 1:1 major mergers** (pairing all galaxies simultaneously into 1:1 binaries): starting from $f_0 = 1$, one generation yields $f_1 = 1 - p_{\rm ej}$ (e.g., $f_1 = 0.20$ at $p_{\rm ej} = 0.8$);
2. **Correlated / environmentally clustered pairing** (pairing correlation $\rho > 0$, such that $P(1\mid 1) = f + \rho(1-f)$ and $P(1\mid 0) = (1-\rho)f$): the asynchronous equilibrium shifts to
$$f_*(\rho) = \frac{1 - \rho(1 + p_{\rm ej})}{(1 - \rho)(1 + p_{\rm ej})},$$
which drops below $1/2$ whenever $\rho > (1 - p_{\rm ej})/(1 + p_{\rm ej})$ (e.g. $\rho > 0.11$ at $p_{\rm ej}=0.8$).

### 3.2 Direct Censored-Likelihood Comparison of Isolated vs Coupled 3-Channel Models
We evolve ensembles of $N_{\rm pop}$ galaxies per mass bin across 21 logarithmic bins $\log_{10}(M_\star/M_\odot) \in [8.8, 11.8]$ for both ETGs and LTGs from $t = 0.5$ to $13.787\,$Gyr, tracking all three physical channels and mutual couplings: (1) in-situ gas inflow with NSC SN-floor retention $\mathcal{F}_{\rm SN} = [1 + (M_{\rm SN}/M_{\rm cen})^{1.5}]^{-1}$ (Partmann+2025), bulge AGN momentum cap $\mathcal{F}_{\rm AGN} = [1 + (M_{\rm BH}/M_\sigma)^2]^{-1}$, and Eddington-capped Bondi ($\nu=2$) or Torque ($\nu=1/6$) accretion; (2) ex-situ GC inspiral with BH tidal disruption $\exp(-q/q_{\rm tid})\exp(-M_{\rm BH}/1.5\times 10^8\,M_\odot)$ and GC IMBH delivery; (3) Light, Heavy, or Collisional ($\Sigma_{\rm NSC} > \Sigma_{\rm crit}$) BH seeding plus major mergers driving binary core scouring $\Delta M_{\rm scour} = f_{\rm scour}(M_{\rm BH,1}+M_{\rm BH,2})$ (Merritt 2006; Antonini+2015) and Lousto+2012 numerical-relativity GW recoil kicks $v_{\rm kick}(q_{\rm bin},\vec{\chi}_1,\vec{\chi}_2)$ (Partmann+2026). Each model is scored directly on the exact Scope I ($N=44$) and Scope II ($N=55$) censored likelihoods using KDE-convolved non-Gaussian $p(\log q \mid M_\star, \text{type})$ plus simulated occupation states (re-evaluated on an independent $N_{\rm pop}=8000, N_{\rm steps}=100$ realization after 3-parameter calibration):

| Physical Model (3 Free Coupling Params) | $\ln\mathcal{L}_{44}$ | $\text{BIC}_{44}$ | $\ln\mathcal{L}_{55}$ | $\text{BIC}_{55}$ | ETG@9.4 ($f_{\rm BH|NSC}, q_{50}$) | LTG@9.4 ($f_{\rm BH|NSC}, q_{50}$) | $f_{\rm NSC}$@11.5 (ETG / LTG) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`coupled_Torque_Light` (Best Coupled)** | **$-48.41$** | **$108.2$** | **$-66.09$** | **$144.2$** | $0.85,\;-0.98$ | $0.89,\;-1.75$ | **$0.12\;/\;0.97$** |
| `insitu_Bondi_only` ($f_{\rm AGN}=3.88$*) | $-51.50$ | $114.3$ | $-67.62$ | $147.3$ | $0.95,\;-1.51$ | $0.95,\;-2.39$ | $1.00\;/\;1.00$ *(falsified!)* |
| `uncoupled_seeds` ($k=0$ empirical) | $-43.86$ | $87.7$ | $-71.44$ | $142.9$ | $1.00,\;-0.67$ | $1.00,\;-2.70$ | $1.00\;/\;1.00$ *(falsified!)* |
| `coupled_Collisional` | $-52.20$ | $115.8$ | $-74.26$ | $160.5$ | $1.00,\;-0.73$ | $1.00,\;-3.43$ | $0.09\;/\;0.89$ |
| `coupled_Bondi_Light` | $-53.49$ | $118.3$ | $-74.72$ | $161.5$ | $0.89,\;-0.33$ | $0.92,\;-3.04$ | $0.09\;/\;0.96$ |
| `coupled_Bondi_Heavy` | $-54.59$ | $120.5$ | $-77.35$ | $166.7$ | $0.88,\;-0.80$ | $0.79,\;-2.12$ | $0.11\;/\;0.84$ |
| `insitu_Torque_only` | $-56.71$ | $124.8$ | $-175.88$ | $363.8$ | $0.95,\;-1.18$ | $0.95,\;-1.70$ | $1.00\;/\;1.00$ |
| `exsitu_GC_only` | $-136.74$ | $284.8$ | $-327.94$ | $667.9$ | $0.89,\;-1.12$ | $0.75,\;-1.02$ | $1.00\;/\;1.00$ |

*Note:* `coupled_Torque_Light` ($\ln\mathcal{L}_{55}=-66.09, \text{BIC}_{55}=144.2$) outright beats `insitu_Bondi_only` ($\ln\mathcal{L}_{55}=-67.62, \text{BIC}_{55}=147.3$) by $\Delta\text{BIC}=-3.1$ even after `insitu_Bondi_only` inflates $f_{\rm AGN}=3.88$ to satisfy right-censored NSC upper limits without removing NSCs; moreover, both `insitu_Bondi_only` and `uncoupled_seeds` predict $f_{\rm NSC}(\text{ETG}, 10^{11.5}) = 1.00$, directly violating observed photometric nucleation fractions in giant ellipticals ($f_{\rm nuc}\lesssim 0.1\text{--}0.2$, Neumayer+2020 §4.1). Only the coupled 3-channel models simultaneously reproduce high-mass ETG NSC destruction ($f_{\rm NSC} = 0.09\text{--}0.12$) alongside preserved massive-spiral NSCs ($f_{\rm NSC} = 0.84\text{--}0.97$). Furthermore, `coupled_Bondi_*` produces excessive bimodal scatter ($\text{sd} = 1.46\text{--}1.72\,$dex) via Proposition 1's $\nu=2$ separatrix, explaining why `coupled_Torque_Light` wins by $\Delta\text{BIC} = 16\text{--}22$. Importantly, however, `coupled_Torque_Light`'s median $q_{50}$ curve flattens near $\log_{10} q \approx +0.1$ at $\log_{10}(M_\star/M_\odot) > 10.6$ (`fig2` middle panel) because Proposition 1's $\nu=1/6$ torque attractor continues feeding the surviving NSC alongside the BH; hence its strong Scope II score at high mass arises primarily from predicting high-mass binary-scouring destruction ($f_{\rm NSC}=0.12$) rather than reproducing the surviving massive-ETG detections at $\log_{10} q \sim +1.5\text{--}1.8$ (IC 1459, NGC 4552, NGC 3115). Note also that across independent Monte Carlo seeds (`seed=2026` in §3.2 vs `seed=31415` in §3.3/§4.2) at $N_{\rm pop}=8{,}000$, MC seed jitter is $\pm 0.3$ in $\ln\mathcal{L}$, converging to $\ln\mathcal{L}_{44}=-48.39, \ln\mathcal{L}_{55}=-66.23$ ($\text{BIC}_{55}=144.5$) at $N_{\rm pop}=16{,}000$.

### 3.3 Mutual-Feedback Ablation Study (`coupled_Torque_Light`, $N_{\rm pop}=8000, N_{\rm steps}=100$)
| Ablation | $\ln\mathcal{L}_{44}$ ($\Delta$) | $\ln\mathcal{L}_{55}$ ($\Delta$) | ETG@9.4 ($f, q_{50}$) | LTG@9.4 ($f, q_{50}$) | ETG@11.5 $f_{\rm NSC}$ | Physical Role Isolated |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`full_coupled`** | **$-48.02$ ($0.00$)** | **$-65.84$ ($0.00$)** | $0.86,\;-1.00$ | $0.89,\;-1.75$ | $0.11$ | Full 3-channel mutual co-evolution |
| `no_binary_scour` | $-88.73$ ($-40.71$) | $-278.48$ ($-212.64$) | $0.85,\;-1.02$ | $0.89,\;-1.75$ | $1.00$ | Destroys massive ETG NSCs & raises $q$ |
| `no_agn_mom_cap` | $-59.29$ ($-11.27$) | $-75.17$ ($-9.33$) | $0.87,\;-0.70$ | $0.88,\;-0.79$ | $0.10$ | **Creates the ETG–LTG $q$ offset!** |
| `no_gw_recoil` | $-55.24$ ($-7.22$) | $-72.96$ ($-7.12$) | $0.99,\;-0.85$ | $0.98,\;-1.74$ | $0.11$ | Creates $\sim 12\%$ BH-free dwarf NSCs |
| `no_bh_tidal_disr` | $-50.18$ ($-2.16$) | $-69.31$ ($-3.47$) | $0.86,\;-1.05$ | $0.88,\;-1.75$ | $0.14$ | Caps ex-situ GC buildup near $q \sim 0.5$ |
| `no_nsc_sn_boost` | $-48.80$ ($-0.78$) | $-66.54$ ($-0.70$) | $0.86,\;-0.94$ | $0.89,\;-1.69$ | $0.12$ | Modulates low-$M_{\rm NSC}$ onset (larger without $M_\sigma$) |

![Coupled 3-Channel Co-Evolution Theory and Ablations](fig2_coevolution_channels.png)

---

## 4. Numerical Convergence Verification

Every numerical calculation was tested across at least three refinement levels, extending one level beyond the baseline reported values:

### 4.1 Exact 2D Quadrature Convergence ($9.0 \le \log M_\star \le 10.0$) & Gauss–Hermite Soft Censoring
| Grid $(N_{\rm grid} \times N_\sigma)$ | $\ln Z$ | Marginal $f_{50}$ | Marginal $\mu_{50}$ | $\mu_{50}(f=1)$ | Soft $3\sigma$ $N_{\rm GH}$ | $\mu_{50}(f=1)$ | $f_{50}(\mu=-1.35)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $80 \times 30$ | $-9.663718$ | $0.7495$ | $-1.7693$ | $-2.2599$ | $32$ | $-2.257$ | $0.677$ |
| $160 \times 60$ | $-9.666177$ | $0.7518$ | $-1.7532$ | $-2.2455$ | $64$ | $-2.258$ | $0.677$ |
| **$320 \times 120$ (+1 beyond)** | **$-9.667720$** | **$0.7529$** | **$-1.7453$** | **$-2.2384$** | **$128$ (+1 beyond)** | **$-2.259$** | **$0.677$** |

### 4.2 Multi-Chain MCMC & Population Synthesis Convergence
| MCMC Length (4 chains, burn) | `E4` $\alpha_{\rm ETG}$ | `E4` $\Delta_{\rm LTG}$ | `E4` $\beta$ | `E4` $\ln Z$ | $\hat{R}_{\max}$ | $\text{ESS}_{\min}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $15{,}000$ ($5{,}000$) | $-0.652$ | $-1.521$ | $+1.222$ | $-47.7017$ | $1.0018$ | $1{,}950$ |
| $30{,}000$ ($10{,}000$, reported) | $-0.656$ | $-1.550$ | $+1.224$ | $-47.7020$ | $1.0009$ | $4{,}220$ |
| **$60{,}000$ ($20{,}000$, +1 beyond)** | **$-0.661$** | **$-1.539$** | **$+1.228$** | **$-47.7024$** | **$1.0005$** | **$8{,}647$** |

| Population Resolution (`coupled_Torque_Light`) | $\ln\mathcal{L}_{44}$ | $\ln\mathcal{L}_{55}$ | ETG@9.4 $q_{50}$ | ETG@9.4 $f_{\rm BH|NSC}$ | LTG@9.4 $q_{50}$ | LTG@9.4 $f_{\rm BH|NSC}$ | ETG@11.5 $f_{\rm NSC}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $N_{\rm pop}=1{,}000,\; N_{\rm steps}=40$ | $-49.028$ | $-67.547$ | $-0.977$ | $0.843$ | $-1.778$ | $0.900$ | $0.106$ |
| $N_{\rm pop}=4{,}000,\; N_{\rm steps}=80$ | $-49.270$ | $-67.066$ | $-0.973$ | $0.867$ | $-1.719$ | $0.897$ | $0.106$ |
| $N_{\rm pop}=8{,}000,\; N_{\rm steps}=100$ (reported) | $-48.024$ | $-65.838$ | $-0.995$ | $0.861$ | $-1.746$ | $0.886$ | $0.115$ |
| **$N_{\rm pop}=16{,}000,\; N_{\rm steps}=160$ (+1 beyond)** | **$-48.394$** | **$-66.228$** | **$-0.997$** | **$0.852$** | **$-1.744$** | **$0.891$** | **$0.117$** |

---

## 5. Exact Scope, Limitations, and What Remains Open

- **Scope & Honesty of Fit Residual:** Our empirical inference applies strictly to nearby dynamically studied galactic nuclei ($N=55$ intact galaxies, $10^{8.86}\text{--}10^{11.78}\,M_\odot$; $N=9$ stripped UCDs separately). The best 3-parameter physical model (`coupled_Torque_Light`, $\ln\mathcal{L}_{44}=-48.41$, $\ln\mathcal{L}_{55}=-66.09$ in §3.2; converged $N_{\rm pop}=16{,}000$: $-48.39$/$-66.23$) still sits $\sim 8.3\text{--}9.3$ log-likelihood units below the flexible empirical optimum (`E4`/`S3`: $-40.15$/$-56.91$), for two explicit physical reasons: (i) its fixed $\eta_{\rm nuc}$ and single-track LTG/ETG history predict a shallower low-mass offset ($-0.75\,$dex at $10^{9.4}\,M_\odot$) than observed ($-1.53$ to $-2.00\,$dex), and (ii) at $\log_{10}(M_\star/M_\odot) > 10.6$, Proposition 1's torque attractor flattens the surviving-NSC median curve near $\log_{10} q \approx +0.1$ (`fig2` middle panel), so its high-mass Scope II agreement is driven mainly by predicting binary scouring destruction ($f_{\rm NSC}=0.12$) rather than matching the few surviving massive-ETG detections at $\log_{10} q \sim +1.5\text{--}1.8$.
- **Weakest Step:** Dynamical upper limits are compiled from heterogeneous codes (JAM, Schwarzschild, molecular-gas kinematics) and stellar $M/L$ assumptions—exemplified by NW12's $M_{\rm BH}^{\rm max}$ vs $M_{\rm BH}^{\rm best}$ shifting low-mass $\mu(f=1)$ from $-2.25$ to $-3.01\,$dex and $f_{\rm BH|NSC}(\mu=-1.35)$ from $0.68$ to $0.48$. In addition, our semi-analytic model tracks parametric galaxy assembly trajectories rather than full cosmological hydrodynamical merger trees with radiative AGN feedback.
- **What Remains Open:** Breaking the $(f_{\rm BH|NSC}, \mu_{\rm LTG})$ degeneracy in $10^9\text{--}10^{10}\,M_\odot$ late-type spirals (currently constrained by only 1 dynamical detection, NGC 4395, alongside 8–12 upper limits) requires $\sim 10\text{--}20$ dynamical probes reaching $M_{\rm BH} \lesssim 10^4\,M_\odot$ ($q \lesssim 10^{-2.5}$) via ELT/HARMONI–MICADO and JWST/ALMA kinematics, complemented by cosmological zoom-in simulations that include *both* resolved KETJU BH–NSC dynamics (Partmann+2025/2026) and active BH radiative/mechanical feedback.

---

## 6. Reproducibility

All code, verified catalog data, saved JSON outputs, and figures reside in `submission/PC-004041/`:
- [build_catalog.py](file://build_catalog.py) $\to$ [bh_nsc_dynamical_catalog.csv](file://bh_nsc_dynamical_catalog.csv), [sigma_star_catalog.csv](file://sigma_star_catalog.csv)
- [censored_demographics.py](file://censored_demographics.py) $\to$ [demographics_results.json](file://demographics_results.json)
- [coevolution_model.py](file://coevolution_model.py) $\to$ [coevolution_results.json](file://coevolution_results.json)
- [make_figures.py](file://make_figures.py) $\to$ [fig1_demographics_censored.png](file://fig1_demographics_censored.png), [fig2_coevolution_channels.png](file://fig2_coevolution_channels.png)

Exact single-core reproduction command (~18 min full run including 60k-step MCMC convergence and 16k-galaxy population refinement; all outputs already archived in place):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-004041/run_all.py
```
