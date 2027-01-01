# PC-004019: Calibrated Multi-Observable Bayesian Disentanglement of Host, Foreground-Halo, and Intergalactic Dispersion Measures in Fast Radio Bursts

## Executive Summary

We construct, calibrate, and out-of-sample validate a unified **hierarchical Bayesian multi-observable sightline-decomposition framework** that jointly models extragalactic dispersion measure ($\mathrm{DM}_{\mathrm{obs}}$), spectroscopic host redshift ($z$), Galactic-subtracted signed noisy Faraday rotation measure ($\mathrm{RM}_{\mathrm{host}}$), censored 1 GHz pulse scattering timescales ($\tau_{1\mathrm{GHz}}$, combining detections and exact left-censored Tobit upper limits with optional high-$\tau$ survey selection bias), host-galaxy optical flattening ($u = 1 - b/a$), and mapped foreground galaxy groups/halos (wide-field Gfinder group excess $X$ and narrow-field spectroscopic FLIMFLAM DR1 / compact-group halos) across a deduplicated offline catalog of **138 localized FRBs** (**133 non-PRS** primary sample + **5 persistent-radio-source [PRS]** stress tests).

**Scope of the main claim (narrowed after full MCMC convergence and mock hyperparameter-refitting audits):** On the current 133-FRB catalog (where only 20 sightlines have wide-field Gfinder group counts and none use spectroscopic foreground mapping in training), the converged model yields **well-calibrated per-sightline $(\mathrm{DM}_{\mathrm{host+src}}, \mathrm{DM}_{\mathrm{fg,halo}}, \mathrm{DM}_{\mathrm{IGM}})$ credible intervals**, strong out-of-sample conditional DM-predictive gains over DM+$z$ alone, and well-identified **total cosmic baryon fraction** ($f_d = f_{\mathrm{IGM}} + f_{\mathrm{halo}}$), **host+source DM population**, and **four positive host/foreground physical couplings**. However, **the diffuse-versus-intervening-halo split $(f_{\mathrm{IGM}}, f_{\mathrm{halo}})$ is NOT unbiasedly isolated on this sparse-foreground catalog**: the converged fiducial posterior abuts the prior upper bound $f_{\mathrm{halo}} \le 0.50$, shifts to unphysical $f_{\mathrm{halo}} = 0.68$ if that bound is relaxed to $0.80$, and exhibits $\mathrm{RMSE} \approx 0.10\text{--}0.11$ (mean 68% width $\approx 0.23$) when refit on realistic catalog-matched mocks—tightening by $3.3\text{--}3.5\times$ to $\mathrm{RMSE} \approx 0.03$ once 40 sightlines carry spectroscopic foreground constraints.

**Headline quantitative results (all numbers verbatim from [`results/pc004019_results.json`](results/pc004019_results.json) and [`results/sightline_posteriors.csv`](results/sightline_posteriors.csv)):**

1. **Converged Population Posteriors & Multi-Observable Scaling Relations (Full Joint `T4_full`, $N=133$ non-PRS FRBs, 4 genuinely dispersed starts, $\max\hat{R} = 1.030$, $\min\mathrm{ESS} = 249$):**
   - **Total cosmic diffuse+halo baryon fraction:** $f_d = f_{\mathrm{IGM}} + f_{\mathrm{halo}} = 0.953\,[0.923, 0.972]$ (68% CI; 90% CI $[0.899, 0.977]$). Under the fiducial prior $f_{\mathrm{halo}} \le 0.50$, the converged diffuse-vs.-halo split is **$f_{\mathrm{IGM}} = 0.499\,[0.458, 0.560]$** (90% CI $[0.431, 0.625]$) and **$f_{\mathrm{halo}} = 0.453\,[0.388, 0.488]$** (90% CI $[0.328, 0.497]$, abutting the $0.50$ prior truncation), with $F_{\mathrm{IGM}} = 0.249\,[0.149, 0.416]$ and $\phi_{\mathrm{fg}} = 74.4\,[54.6, 97.9]\,\mathrm{pc\,cm^{-3}}$. Relaxing $f_{\mathrm{halo}} \le 0.80$ shifts the split to $f_{\mathrm{IGM}} = 0.267\,[0.192, 0.403]$, $f_{\mathrm{halo}} = 0.681$ while leaving $f_d = 0.953$ and all host/auxiliary couplings unchanged, showing that the diffuse-vs.-halo split on this catalog is prior- and shape-model-sensitive rather than an unbiased measurement.
   - **Dispersed-start and quadrature-grid convergence:** All four widely separated initializations ($f_{\mathrm{IGM},0} \in \{0.44, 0.55, 0.72, 0.81\}$) converge to $f_{\mathrm{IGM}} \in [0.493, 0.503]$ and $f_{\mathrm{halo}} \in [0.446, 0.460]$ (global MAP $\ln p = -1260.61$, $+13.0$ nats above the earlier unconverged MAP). Across four quadrature grids (`coarse` to `fine`), the full MCMC posterior medians agree within $0.007$ in $f_{\mathrm{IGM}}$ ($0.496\text{--}0.502$) and $0.008$ in $f_{\mathrm{halo}}$ ($0.445\text{--}0.453$), with `fiducial (41,23,11)` vs. `fine (65,37,17)` matching to $0.0016$ in $f_{\mathrm{IGM}}$ ($0.4985$ vs. $0.5001$) and $0.0031$ in $f_{\mathrm{halo}}$ ($0.4525$ vs. $0.4494$); an extended $4\times 11{,}000$ independent run gives $\max\hat{R}=1.018$, $f_{\mathrm{IGM}} = 0.4960$, $f_{\mathrm{halo}} = 0.4544$.
   - **Host+circumburst log-normal DM population:** $\mu_h = 4.716\,[4.567, 4.837]$ (median rest-frame $\mathrm{DM}_{\mathrm{host+src}} = 111.7\,\mathrm{pc\,cm^{-3}}$), $\sigma_h = 0.693\,[0.564, 0.829]$.
   - **Four simultaneously positive physical couplings:**
     - **Foreground group excess** (Gfinder $X$): $k_{\mathrm{gf}} = 37.5\,[16.5, 65.7]\,\mathrm{pc\,cm^{-3}}$ per excess group (90% CI $[6.8, 89.2]$, consistent with Wang & Fang 2026, `2610.23333`, $k = 45.1\,\mathrm{pc\,cm^{-3}}$).
     - **Host optical inclination** ($1-b/a$): $\beta_q = +2.10\,[1.45, 2.71]$ (90% CI $[+0.91, +3.07]$), confirming edge-on disk path-length enhancement (Marnoch et al. 2026, `2610.13062`; Wang & Fang 2026, `2610.23333`).
     - **Host Faraday rotation** ($|\mathrm{RM}_{\mathrm{host}}|$): $\gamma_{\mathrm{RM}} = +1.59\,[1.20, 1.99]$ ($\sigma_{\mathrm{RM}} = 1.11\,[0.84, 1.42]$ natural-log units), a strong host $\mathrm{DM}$–$|\mathrm{RM}|$ scaling (Verdi et al. 2026, `2609.30616`).
     - **Censored rest-frame scattering** ($\tau_{\mathrm{rest,1GHz}} = (1+z)^3 \tau_{\mathrm{obs,1GHz}}$): $\gamma_\tau = +1.06\,[0.49, 1.66]$ ($\sigma_\tau = 2.33\,[1.97, 2.81]$ natural-log units $= 1.01\,\mathrm{dex}$, consistent with Verdi et al. 2026's $1.07\,\mathrm{dex}$).
2. **Apples-to-Apples 5-Tier Observable Ablation (Exact Conditional DM-Predictive Scoring on Identical Target $\mathrm{DM}_{\mathrm{obs},i}$):**
   - Adding all four auxiliary layers (`T0` $\to$ `T4_full`) improves exact Bayes leave-one-out conditional DM predictive density by **$\Delta\mathrm{ELPD}_{\mathrm{LOO,DM}} = +19.99 \pm 5.27$** ($3.8\sigma$) across all 133 non-PRS FRBs (**$+11.43 \pm 2.94$**, $3.9\sigma$, on the 64 FRBs with $\ge 2$ auxiliary observables), reduces strictly proper $\mathrm{CRPS}_{\mathrm{DM}}$ monotonically across every tier from **$95.98 \to 85.30\,\mathrm{pc\,cm^{-3}}$** ($-11.1\%$ all 133; **$82.10 \to 67.92\,\mathrm{pc\,cm^{-3}}$, $-17.3\%$** on multi-obs 64), reduces $\mathrm{RMSE}_{\mathrm{DM}}$ monotonically from **$171.6 \to 157.0\,\mathrm{pc\,cm^{-3}}$** ($-8.5\%$), and contracts median 68% $\mathrm{DM}_{\mathrm{host+src}}$ interval width on multi-obs sightlines from **$160.4 \to 124.1\,\mathrm{pc\,cm^{-3}}$** ($-22.6\%$; $-28.8\%$ on RM-measured sightlines, $-24.9\%$ on $\tau$-measured sightlines).
   - **Marginal information ranking over DM+$z$ alone:** Mapped foregrounds (`+12.04 ± 5.01` ELPD, CRPS `-4.92`) $>$ Faraday RM (`+4.84 ± 3.32`, CRPS `-3.59`) $>$ host $b/a$ (`+2.44 ± 1.67`, CRPS `-1.43`) $>$ censored $\tau$ alone (`-0.22 ± 2.16`, CRPS `-0.56`). After exact anti-aliased RM conditioning (`T3`, $\Delta\mathrm{ELPD}=+20.08 \pm 5.19$), adding censored $\tau$ (`T3 -> T4`) yields modest proper-score refinement ($\mathrm{CRPS}_{\mathrm{DM}}$ $85.76 \to 85.30$ all / $68.96 \to 67.92$ multi-64; $\mathrm{RMSE}_{\mathrm{DM}}$ $158.4 \to 157.0$) with flat $\mathrm{ELPD}_{\mathrm{LOO,DM}}$ ($-0.09$ all / $+0.28$ multi-64), consistent with Mas-Ribas & James (2026, `2508.13317`: $\tau$-only $R^2(\ln\mathrm{DM}_{\mathrm{host}}) = 0.205$ vs. $0.547$ full joint).
3. **Independent Held-Out Spectroscopic Foreground Validation (8 FLIMFLAM DR1 Sightlines, Trained Strictly on 125 Non-FLIMFLAM FRBs):**
   - Blind `T4_full` predictions (zero FLIMFLAM spectroscopy used) improve held-out $\mathrm{CRPS}_{\mathrm{DM}}$ from $54.45 \to 48.14\,\mathrm{pc\,cm^{-3}}$ ($-11.6\%$) and $\mathrm{ELPD}_{\mathrm{DM}}$ from $-48.92 \to -48.11$, achieving empirical blind coverage of **$7/8$ (87.5%) at 68% CI and $8/8$ (100%) at 90% CI** for both $\mathrm{DM}_{\mathrm{IGM}}$ and $\mathrm{DM}_{\mathrm{fg,halo}}$, and **$6/8$ (75.0%) at 68% CI / $7/8$ (87.5%) at 90% CI** for $\mathrm{DM}_{\mathrm{host+src}}$ against FLIMFLAM DR1 fiducial reconstructions (`2402.00505` Table 3).
   - On $z=1.015$ **FRB 20220610A** (Gordon et al. 2024, `2311.10815`), sequential conditioning shifts rest-frame $\mathrm{DM}_{\mathrm{host+src}}$ from $142\,[56, 373]$ (`DM+z`) $\to 274\,[149, 497]$ (`+RM 860`) $\to 337\,[194, 597]$ (`+tau 4.93 ms`) $\to 325\,[189, 564]\,\mathrm{pc\,cm^{-3}}$ (`+Group 82`), with $\mathrm{DM}_{\mathrm{fg,halo}} = 665\,[485, 813]$ and $\mathrm{DM}_{\mathrm{IGM}} = 527\,[444, 693]\,\mathrm{pc\,cm^{-3}}$ and residual host–foreground anti-correlation $\rho = -0.52$.
4. **Realistic Mock Hyperparameter Refitting, SBC Calibration, & Identifiability Phase Map:**
   - **Hyperparameter refitting on 8 catalog-matched $N=133$ realistic mocks** (4 High-$f_{\mathrm{IGM}}$ truth $0.72/0.20$ + 4 Mid-$f_{\mathrm{IGM}}$ truth $0.54/0.40$, refitting all 14 hyperparameters via converged 4-chain MCMC): total cosmic $f_d$ is recovered cleanly ($\mathrm{bias} = -0.012$, $\mathrm{RMSE} = 0.027$, 68% width $0.072$, $7/8$ 68% coverage), whereas individual $f_{\mathrm{IGM}}$ ($\mathrm{bias} = -0.032$, $\mathrm{RMSE} = 0.103$, mean $w_{68} = 0.237$, $6/8$ 68% coverage) and $f_{\mathrm{halo}}$ ($\mathrm{bias} = +0.017$, $\mathrm{RMSE} = 0.111$, mean $w_{68} = 0.225$, $6/8$ 68% coverage) exhibit large realization-to-realization scatter along the anti-correlated $(f_{\mathrm{IGM}}, f_{\mathrm{halo}})$ ridge (and mild interior shrinkage $-0.088/+0.085$ at high $f_{\mathrm{IGM}} = 0.72$). Adding 40 FLIMFLAM-like spectroscopic foreground sightlines (`SpecFG40`, 2 mocks) cuts RMSE by $3.3\text{--}3.5\times$ to **$0.031$ ($f_{\mathrm{IGM}}$) and $0.032$ ($f_{\mathrm{halo}}$)** ($w_{68} \approx 0.10$).
   - **End-to-end refit sightline calibration** across all $8 \times 133 = 1{,}064$ catalog-matched mock sightlines (marginalized over the *refit* hyperparameter posteriors rather than oracle truths) maintains calibrated coverage: **69.7% / 90.1%** ($\mathrm{DM}_{\mathrm{host+src}}$), **68.5% / 85.2%** ($\mathrm{DM}_{\mathrm{fg,halo}}$), and **78.1% / 94.4%** ($\mathrm{DM}_{\mathrm{IGM}}$, mildly conservative due to refit $f_{\mathrm{IGM}}$ uncertainty). Oracle-$\theta$ SBC ($N=400\text{--}800$) likewise confirms nominal calibration across well-specified, high-$\tau$ selection, and heavy-tailed Student-$t_4$ regimes (all PIT KS $p \ge 0.22$ on host DM).
   - **Identifiability boundary:** Relative posterior variance reduction on $\mathrm{DM}_{\mathrm{host+src}}$ rises from **26.0%** at $z=0.05$ to **63.0%** at $z=0.70$ and **64.5%** at $z=1.20$ at observed scatter (and **48.7%–78.7%** at $0.5\times$ scatter), while absolute 68% host interval width still grows from $76 \to 127\,\mathrm{pc\,cm^{-3}}$.

---

## 1. Compiled Offline Multi-Observable Localized FRB Catalog

All raw tables were compiled directly from official arXiv LaTeX sources and public GitHub repositories via [`build_catalog.py`](build_catalog.py) into four self-contained offline CSV files under [`data/`](data/):

| Dataset File | Rows | Primary Provenance (Directly Opened Sources) | Role in Analysis |
|---|---:|---|---|
| [`data/frb_unified_catalog.csv`](data/frb_unified_catalog.csv) | 138 (133 non-PRS + 5 PRS) | Backbone: Wang & Fang (`2610.23333` Table A1/A2, NE2025+YT2020, Gfinder $X$, $b/a$, PRS flags); augmented with Verdi et al. (`2609.30616` Table A2: DSA-110 $\mathrm{RM}_{\mathrm{host}}$ & obs-frame $\tau_{1\mathrm{GHz}}$ detections/ULs), Marnoch et al. (`2610.13062`: CRAFT $b/a$), Khrykin et al. (`2402.00505` Table 3 & `2509.08896` Table 1: FLIMFLAM DR1 + MUSE RM), Gordon et al. (`2311.10815`: FRB 20220610A group DM & RM), and `FRBs/FRB` repository (183 FRB JSONs + 104 host JSONs for NE2001 & literature $\tau$) | Primary inference, 5-tier ablation, systematics, held-out FLIMFLAM DR1, FRB 20220610A, PRS stress tests |
| [`data/frbsample_connor0924.csv`](data/frbsample_connor0924.csv) | 69 (`baryon_sample=True`) | Connor et al. (`2409.16952`, `liamconnor/frb_baryon_connor2024`) | Limiting Case L1 benchmark |
| [`data/zhou26_92frbs.csv`](data/zhou26_92frbs.csv) | 92 | Zhou et al. (`2611.28068` Table 1) | Limiting Case L2 benchmark |
| [`data/flimflam_dr1.csv`](data/flimflam_dr1.csv) | 8 | Khrykin et al. (`2402.00505` Table 3: $\mathrm{DM}_{\mathrm{ARGO}}(f_{\mathrm{IGM}}=1)$, $\mathrm{DM}_{\mathrm{fg,halo}}(f_{\mathrm{gas}}=1)$) | Held-out spectroscopic foreground ground truth |

**Non-PRS Observable Coverage ($N=133$, zero cross-catalog redshift mismatches $>0.01$):**
- Signed rest-frame $\mathrm{RM}_{\mathrm{host}}$: **48** sightlines.
- 1 GHz observer-frame scattering $\tau_{1\mathrm{GHz}}$: **47** total (**21** host-attributed detections + **25** left-censored upper limits; **1** sightline, `FRB20221219A`, $\tau_{1\mathrm{GHz}} = 73.76\,\mathrm{ms}$, is flagged `intervening_scatt_flag=True` following Verdi et al. `2609.30616` Sec. 5.2 and tested in Module 3).
- Optical host axis ratio $q = b/a$: **37** sightlines.
- Gfinder foreground group-count excess $X$: **20** sightlines.
- Independent spectroscopic FLIMFLAM DR1 sightlines: **8** sightlines (`FRB20180924B`, `20190608B`, `20190714A`, `20191001A`, `20200430A`, `20200906A`, `20211127I`, `20211212A`).
- Sightlines with $\ge 2$ auxiliary observables (`subset_multi64`): **64** sightlines.
- **5 PRS stress-test FRBs** excluded from the primary fit and evaluated out-of-sample under the fitted non-PRS hyperparameters: `FRB20121102A`, `FRB20190417A`, `FRB20190520B`, `FRB20201124A`, `FRB20240114A`.
- *Redshift convention note on FRB 20220610A:* Our backbone catalog (`2610.23333` Table A1 / `FRBs/FRB` JSON) records $z = 1.015$, while Gordon et al. (`2311.10815` Sec. 4.5.1) refined host galaxy G1 to $z = 1.017$ (a $0.2\%$ shift, $\Delta M_0 \approx 2\,\mathrm{pc\,cm^{-3}}$). We adopt the catalog $z=1.015$ consistently in all code and tables.

---

## 2. Hierarchical Physical & Statistical Model

Implemented in [`frb_model.py`](frb_model.py) (Numba-accelerated with bit-exact precomputed constant grids and block caching verified to $0.000 \times 10^0$ against full uncached evaluation).

### 2.1 Sightline Dispersion-Measure Conservation & Exact Cosmology
For each localized sightline $i$ at spectroscopic redshift $z_i$,
$$\mathrm{DM}_{\mathrm{obs},i} = \mathrm{DM}_{\mathrm{MW,disk},i} + \mathrm{DM}_{\mathrm{MW,halo},i} + \varepsilon_{\mathrm{MW},i} + \mathrm{DM}_{\mathrm{IGM},i} + \mathrm{DM}_{\mathrm{fg,halo},i} + \frac{\mathrm{DM}_{\mathrm{host+src},i}}{1 + z_i},$$
with Galactic subtraction uncertainty $\varepsilon_{\mathrm{MW},i} \sim \mathcal{N}\!\left(0,\, \sigma_{\mathrm{MW},i}^2\right)$, $\sigma_{\mathrm{MW},i} = \sqrt{(0.25\,\mathrm{DM}_{\mathrm{MW,disk},i})^2 + (15\,\mathrm{pc\,cm^{-3}})^2}$ (fiducial `NE2025 + YT2020`, bracketed against `NE2001 + 30/50 pc cm^-3` and high-latitude $\mathrm{DM}_{\mathrm{MW,disk}} < 100\,\mathrm{pc\,cm^{-3}}$ in Module 3).

The full-baryon Macquart integral uses Planck 2018 flat $\Lambda$CDM ($H_0 = 67.4\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$, $\Omega_m = 0.315$, $\Omega_b = 0.0493$, $Y_{\mathrm{He}} = 0.245$, $\chi_e = 1 - Y_{\mathrm{He}}/2 = 0.8775$):
$$M_0(z) = \frac{3 c H_0 \Omega_b \chi_e}{8\pi G m_p} \int_0^z \frac{1+z'}{\sqrt{\Omega_m(1+z')^3 + \Omega_\Lambda}}\,dz',$$
verified via 64-point Gauss–Legendre quadrature against `scipy.integrate.quad` to $\le 2.09 \times 10^{-16}$ across $z \in [0.1, 2.0]$.

### 2.2 Two-Component Cosmic Split & Hybrid Anti-Aliasing Convolution
- **Diffuse IGM:** $\mathrm{DM}_{\mathrm{IGM},i} = f_{\mathrm{IGM}} M_0(z_i)\,\Delta_i$, where $\Delta_i$ follows the exact Macquart et al. (2020) PDF $p_{\mathrm{Mac}}(\Delta \mid \sigma_{\mathrm{Mac},i}) = A \Delta^{-3}\exp\!\left[-(\Delta^{-3}-C_0)^2 / (18 \sigma_{\mathrm{Mac},i}^2)\right]$ with $\sigma_{\mathrm{Mac},i} = F_{\mathrm{IGM}}/\sqrt{z_i}$ and $(A, C_0)$ solved via Brent root-finding in singularity-free $v = \Delta^{-1}$ coordinates ($\int p\,d\Delta = 0.9990\text{--}1.0000$, $\int \Delta p\,d\Delta = 0.969\text{--}1.000$ across $\sigma \in [0.1, 1.2]$).
- **Intervening Foreground Halos:** Skewed Gamma distribution $\mathrm{DM}_{\mathrm{fg,halo},i} \sim \mathrm{Gamma}(k_i = \mu_{\mathrm{fg},i}/\phi_{\mathrm{fg}},\, \mathrm{scale}=\phi_{\mathrm{fg}})$ with mean $\mu_{\mathrm{fg},i} = \max(f_{\mathrm{halo}} M_0(z_i) + \mathbb{I}_{\mathrm{gf},i}\,k_{\mathrm{gf}} X_i,\, 2.0)$. Note that both $\mathrm{DM}_{\mathrm{IGM}}$ (with $\sigma_{\mathrm{Mac}} = F_{\mathrm{IGM}}/\sqrt{z}$) and $\mathrm{DM}_{\mathrm{fg,halo}}$ (with fixed scale $\phi_{\mathrm{fg}}$) have mean $\propto M_0(z) \propto z$ and variance $\propto z$; without direct spectroscopic foreground measurements on most sightlines, the split between $f_{\mathrm{IGM}}$ and $f_{\mathrm{halo}}$ rests largely on higher-order parametric skewness differences between the Macquart and Gamma forms plus the 20 Gfinder sightlines. When optional spectroscopic FLIMFLAM DR1 conditioning is enabled (Module 4 validation and Module 5B scaling test), $\mathrm{DM}_{\mathrm{IGM},i}$ and $\mathrm{DM}_{\mathrm{fg,halo},i}$ condition directly on ARGO $\mathrm{DM}_{\mathrm{ARGO},i}$ and mapped halos $\mathrm{DM}_{\mathrm{fg},i}(f_{\mathrm{gas}} = f_{\mathrm{halo}}/0.36)$; for `FRB 20220610A` Stage 4, Gordon+24's $82\,\mathrm{pc\,cm^{-3}}$ compact group shifts the foreground mean.
- **Hybrid Anti-Aliasing IGM$\ast$MW Convolution:** Whenever $\mu_{\mathrm{IGM},i} < 2.5\,\sigma_{\mathrm{MW},i}$ ($22/133$ low-$z$ / high-$\sigma_{\mathrm{MW}}$ sightlines), we integrate over $v = \Delta^{-1}$ ($n_v = \max(n_{\mathrm{mw}}, 19)$) against the smooth Gaussian $\mathcal{N}(d - \mu_{\mathrm{IGM}}/v \mid 0, \sigma_{\mathrm{MW}}^2)$, and use Gauss–Hermite MW integration when $\mu_{\mathrm{IGM},i} \ge 2.5\,\sigma_{\mathrm{MW},i}$.

### 2.3 Multi-Observable Host+Circumburst Likelihood Conditional on $h_i = \ln \mathrm{DM}_{\mathrm{host+src},i}$
1. **Optical Inclination Prior (`b/a`):** $h_i \mid u_i \sim \mathcal{N}(\mu_h + \beta_q (u_i - \bar{u}),\, \sigma_h^2)$ with $u_i = 1 - b/a$ (or $-\ln(b/a)$ in Module 3). When $b/a$ is unobserved, $u_i$ is marginalized analytically: $h_i \sim \mathcal{N}(\mu_h,\, \sigma_h^2 + \beta_q^2 \mathrm{Var}(u))$.
2. **Exact Anti-Aliased Signed Noisy Faraday Rotation (`RM_host`):** Rest-frame $\mathrm{RM}_{\mathrm{host},i}$ is modeled as a symmetric 50/50 sign mixture convolved with measurement + foreground-halo RM noise $\sigma_{\mathrm{RM,tot},i} = \sqrt{\sigma_{\mathrm{RM,meas},i}^2 + [15(1+z_i)^2]^2}$ (foreground floor motivated by Khrykin et al. `2509.08896` $B_{\mathrm{fg}} \lesssim 4\,\mu\mathrm{G}$; omitted in zero-noise mock mode `exact_zero_mw_err` to match the mock generator):
   $$p(\mathrm{RM}_{\mathrm{host},i} \mid h_i) = \int_0^\infty \frac{1}{2}\Big[\mathcal{N}(\mathrm{RM}_{\mathrm{host},i} \mid +R, \sigma_{\mathrm{RM,tot},i}^2) + \mathcal{N}(\mathrm{RM}_{\mathrm{host},i} \mid -R, \sigma_{\mathrm{RM,tot},i}^2)\Big]\,\mathrm{LogNormal}\!\left(R \mid \alpha_{\mathrm{RM}} + \gamma_{\mathrm{RM}}(h_i - 4.8),\, \sigma_{\mathrm{RM}}^2\right) dR.$$
   *Numerical fix:* Evaluating this integral via fixed 17-point Gauss–Hermite quadrature in $r = \ln R$ severely aliases high-SNR RM FRBs ($|\mathrm{RM}_{\mathrm{host}}|/\sigma_{\mathrm{RM,tot}} \in [25, 47]$, e.g., `FRB20220920A`, `FRB20220825A`, `FRB20230124A`, `FRB20220831A`), producing pointwise errors up to 82 nats and per-FRB jumps up to 3.2 nats when refining $n_h$. We replaced it with a hybrid anti-aliased quadrature: 15-point Gauss–Hermite in $R = |\mathrm{RM}| + \sigma z > 0$ whenever $|\mathrm{RM}| \ge 7\sigma$, 32-point Gauss–Legendre in $R$ on $[\max(10^{-9}, |\mathrm{RM}|-8\sigma), |\mathrm{RM}|+8\sigma]$ for intermediate SNR, and 32-point Gauss–Legendre in $r = \ln R$ for low SNR ($|\mathrm{RM}| < 2\sigma$). Self-tests verify $\int_{-3000}^{3000} p\,dy = 0.9986$ and maximum log-density error **$1.06 \times 10^{-7}$** against `scipy.integrate.quad` across $|\mathrm{RM}|/\sigma$ up to 47.
3. **Censored Scattering Likelihood (Tobit Survival + Selection Bias, `tau_1GHz`):** Rest-frame scattering $\tau_{\mathrm{rest},i} = (1+z_i)^3 \tau_{\mathrm{obs},i}$ (Verdi et al. `2609.30616` Sec. 2.2) follows $\ln\tau_{\mathrm{rest},i} \sim \mathcal{N}(\mu_{\tau,i}(h_i),\, \sigma_\tau^2)$ with $\mu_{\tau,i} = \alpha_\tau + \gamma_\tau (h_i - 4.8)$. Detections contribute the Gaussian density (fractional error in quadrature), while upper limits contribute the exact left-censored survival CDF $\Phi((\ln\tau_{\mathrm{lim,rest},i} - \mu_{\tau,i})/\sigma_\tau)$. Under optional high-$\tau$ survey selection $S(\tau_{\mathrm{obs}}) = [1 + (\tau_{\mathrm{obs}}/\tau_{\mathrm{sel}})^2]^{-1/2}$ (Mas-Ribas & James `2508.13317`), both detections and upper limits are renormalized by exact Gauss–Hermite $Z_{\mathrm{sel}}$ (self-test integral $0.9996$, exact CDF $0.7618$ vs. numerical $0.7590$).

### 2.4 Priors, Dispersed-Start Converged MCMC, & Apples-to-Apples Predictive Scoring
- **Priors:** Fiducial bounds $f_{\mathrm{IGM}} \in [0.25, 0.98]$, $f_{\mathrm{halo}} \in [0.02, 0.50]$ (widened to $[0.10, 0.98]$ and $[0.02, 0.80]$ in Module 3 `WideHalo_fhalo080`), weakly informative Planck non-stellar baryon budget $f_d = f_{\mathrm{IGM}} + f_{\mathrm{halo}} \sim \mathcal{N}(0.90, 0.06^2)$ truncated to $[0.45, 0.98]$, $\phi_{\mathrm{fg}} \sim \mathcal{N}(85, 35^2)$, $F_{\mathrm{IGM}} \sim \mathcal{N}(0.32, 0.25^2)$, and broad regularizing Gaussians on regression slopes ($k_{\mathrm{gf}} \sim \mathcal{N}(45, 35^2)$, $\beta_q \sim \mathcal{N}(1, 1.5^2)$, $\gamma_{\mathrm{RM}} \sim \mathcal{N}(1, 1^2)$, $\gamma_\tau \sim \mathcal{N}(1.5, 1.5^2)$).
- **Multi-Start Optimization & Dispersed-Start Sampling:** Global MAP estimation uses multi-start Powell + L-BFGS-B in normalized $[0, 1]^d$ coordinates with a smooth quadratic constraint barrier. Posterior sampling uses **4 strictly independent Adaptive Block-Metropolis chains** (Haario et al. 2001) initialized from **4 genuinely dispersed anchors** spanning the full cosmic split ($f_{\mathrm{IGM},0} \approx 0.43, 0.56, 0.71, 0.81$ and $f_{\mathrm{halo},0} \approx 0.48, 0.36, 0.21, 0.09$). Full and physical sub-block proposal covariances (`cosmic`, `(f_IGM, f_halo, F_IGM)` ridge, single-parameter `F_IGM`, `fg`, `host`, `RM`, `tau`) are adapted strictly during burn-in and **frozen for all production draws** ($4 \times 7{,}000 = 28{,}000$ production draws for fiducial `T4_full`, $4 \times 11{,}000 = 44{,}000$ extended) to guarantee exact detailed balance. Exact split-$\hat{R}$ is computed across all 8 half-chains alongside autocorrelation ESS and per-chain summaries.
- **Exact Hyperparameter-Marginalized Sightline Posteriors & Apples-to-Apples Conditional DM-Predictive Scoring:** Identical to our exact 2D quadrature mixture marginalization across $S=60$ MCMC draws and exact conditional target $\ln p(\mathrm{DM}_{\mathrm{obs},i} \mid \mathrm{aux}_i, \boldsymbol{\theta}) = \ln p(\mathrm{DM}_{\mathrm{obs},i}, \mathrm{aux}_i \mid \boldsymbol{\theta}) - \ln p(\mathrm{aux}_i \mid \boldsymbol{\theta})$ (stabilized importance-sampled LOO-ELPD$_{\mathrm{DM}}$, strictly proper $\mathrm{CRPS}_{\mathrm{DM}}$, $\mathrm{RMSE}_{\mathrm{DM}}$, $\mathrm{MAE}_{\mathrm{DM}}$).

---

## 3. Mandatory Limiting Cases & Benchmarks (Module 1)

| Benchmark | Sample / Setup | Our Result (Converged 4-Chain MCMC) | Published / Ground-Truth Reference | Outcome |
|---|---|---|---|:---:|
| **L1: Connor+24/25** (`2409.16952`) | 69 baryon-sample FRBs (`DM+z`, `NE2001+40`) | Single-comp $f_d = 0.939\,[0.885, 0.969]$; 2-comp $f_{\mathrm{IGM}} = 0.636\,[0.504, 0.792]$, $f_{\mathrm{halo}} = 0.297\,[0.138, 0.432]$, $f_d = 0.938\,[0.901, 0.967]$ ($\max\hat{R} = 1.026$) | $f_{\mathrm{IGM}} = 0.76^{+0.10}_{-0.11}$, $f_d \approx 0.93$ (`2409.16952` Fig. 2) | **PASS** ($<1\sigma$) |
| **L2: Zhou+26** (`2611.28068`) | 92 FRBs (`DM+z`, `NE2001+50`) | $\mu_h = 4.535\,[4.332, 4.704]$, $\sigma_h = 1.059\,[0.929, 1.211]$, mean $\mathrm{DM}_{\mathrm{host}} = 163.3\,\mathrm{pc\,cm^{-3}}$ ($\max\hat{R} = 1.012$) | $\mu_h = 4.576$, $\sigma_h = 0.964$, mean $\mathrm{DM}_{\mathrm{host}} = 154.5\,\mathrm{pc\,cm^{-3}}$ (`2611.28068` Sec. 3) | **PASS** ($0.9\%$ in $\mu_h$) |
| **L3: Mas-Ribas & James** (`2508.13317`) | 150 realistic mocks ($\sigma_\tau = 0.76\,\mathrm{dex}$, $\tau_{\mathrm{sel}} = 15\,\mathrm{ms}$) | **$\tau$-only:** $R^2(\ln\mathrm{DM}_h) = 0.205$, MAE $= 85.2$, med $w_{68} = 167.6$; **DM+$z$+$\tau$:** $R^2 = 0.348$; **Full Joint:** $R^2 = 0.547$, MAE $= 64.2$, med $w_{68} = 114.6$ | $\tau$-only fails to invert $\mathrm{DM}_{\mathrm{host}}$ under scatter + selection bias | **PASS** |
| **L4: Low-Noise Mock** | $N=180$, $\sigma_{\mathrm{MW}}=0$, $F_{\mathrm{IGM}}=0.06$, $\sigma_h=0.22$, $\phi_{\mathrm{fg}}=25$ | **MCMC (MAP):** $f_{\mathrm{IGM}} = 0.767\,[0.736, 0.794]$ (MAP $0.767$, true $0.72$), **$f_{\mathrm{halo}} = 0.116\,[0.092, 0.147]$ (MAP $0.114$, true $0.16$)**, **$f_d = 0.884\,[0.873, 0.895]$ (MAP $0.881$, true $0.880$)**, $\phi_{\mathrm{fg}} = 33.7\,[25.3, 43.8]$ ($25$), $\mu_h = 4.796\,[4.720, 4.872]$ ($4.90$), $\beta_q = 1.59$ ($1.40$), $\gamma_{\mathrm{RM}} = 1.04$ ($1.25$), $\gamma_\tau = 1.37$ ($1.80$); sightline $R^2(\ln\mathrm{DM}_h) = 0.846$, med rel err $= 11.5\%$ | Exact $f_d$ recovery ($0.4\%$); $\sim 1.5\sigma$ anti-correlated $(f_{\mathrm{IGM}}, f_{\mathrm{halo}}, \phi_{\mathrm{fg}})$ ridge trade-off even at low noise (nuisance $\sigma_h$ boundary gives $\max\hat{R}=1.40$ on $\beta_q$, while $f_{\mathrm{halo}}$ $\hat{R}=1.06$) | **PARTIAL** ($f_d$ exact; $(f_{\mathrm{IGM}}, f_{\mathrm{halo}})$ ridge visible even at low noise) |

*Note on L4:* Explicitly reporting $f_{\mathrm{halo}} = 0.116\,[0.092, 0.147]$ (MAP $0.114$) against truth $0.16$ alongside $f_{\mathrm{IGM}} = 0.767$ (truth $0.72$) and $f_d = 0.884$ (truth $0.880$) reveals that even in a low-noise $N=180$ mock, the sum $f_d$ is pinned to $0.4\%$ while $(f_{\mathrm{IGM}}, f_{\mathrm{halo}}, \phi_{\mathrm{fg}})$ still trades off by $\pm 0.045$ along the anti-correlated ridge (this single realization's empirical mean $(D_{\mathrm{fg}} - k_{\mathrm{gf}} X)/M_0$ is $0.152$ vs. $0.160$, and raising $\phi_{\mathrm{fg}} = 25 \to 34$ trades directly against $f_{\mathrm{halo}} = 0.16 \to 0.12$). Full realistic-noise hyperparameter recovery is tested across 10 mocks in Section 7.3.

---

## 4. 5-Tier Observable Ablation & Real-Data Posteriors (Module 2)

### 4.1 Full Joint Model (`T4_full`) Population Hyperparameters ($N=133$ Non-PRS FRBs)

| Parameter | Physical Meaning | Posterior Median | 68% CI | 90% CI | Split-$\hat{R}$ | ESS |
|---|---|---:|---:|---:|---:|---:|
| $f_{\mathrm{IGM}}$ | Diffuse IGM baryon fraction ($f_{\mathrm{halo}} \le 0.50$ prior) | **0.4985** | $[0.4580, 0.5598]$ | $[0.4311, 0.6251]$ | 1.025 | 249 |
| $f_{\mathrm{halo}}$ | Intervening foreground halo fraction ($f_{\mathrm{halo}} \le 0.50$ prior) | **0.4525** | $[0.3875, 0.4878]$ | $[0.3275, 0.4966]$ | 1.025 | 262 |
| $f_d = f_{\mathrm{IGM}}+f_{\mathrm{halo}}$ | Total diffuse+halo cosmic baryon fraction (derived) | **0.9527** | $[0.9232, 0.9724]$ | $[0.8990, 0.9774]$ | — | — |
| $F_{\mathrm{IGM}}$ | Macquart IGM feedback fluctuation | **0.2487** | $[0.1485, 0.4157]$ | $[0.1077, 0.5577]$ | 1.004 | 624 |
| $\phi_{\mathrm{fg}}$ | Foreground halo Gamma scale [$\mathrm{pc\,cm^{-3}}$] | **74.43** | $[54.59, 97.89]$ | $[43.62, 112.52]$ | 1.008 | 301 |
| $k_{\mathrm{gf}}$ | Gfinder group-excess DM shift [$\mathrm{pc\,cm^{-3}}$] | **37.48** | $[16.48, 65.72]$ | $[6.76, 89.22]$ | 1.030 | 273 |
| $\mu_h$ | Host $\ln\mathrm{DM}_{\mathrm{host+src}}$ location | **4.7155** | $[4.5667, 4.8367]$ | $[4.4674, 4.9015]$ | 1.016 | 266 |
| $\sigma_h$ | Host $\ln\mathrm{DM}_{\mathrm{host+src}}$ dispersion | **0.6928** | $[0.5644, 0.8294]$ | $[0.4868, 0.9339]$ | 1.003 | 387 |
| $\beta_q$ | Host flattening slope on $(1 - b/a)$ | **+2.103** | $[+1.446, +2.710]$ | $[+0.907, +3.075]$ | 1.006 | 375 |
| $\alpha_{\mathrm{RM}}$ | $\ln|\mathrm{RM}_{\mathrm{host}}|$ pivot intercept ($h=4.8$) | **4.798** | $[4.488, 5.057]$ | $[4.288, 5.238]$ | 1.018 | 265 |
| $\gamma_{\mathrm{RM}}$ | $\ln|\mathrm{RM}_{\mathrm{host}}|$ vs. $\ln\mathrm{DM}_{\mathrm{host}}$ slope | **+1.589** | $[+1.203, +1.992]$ | $[+0.915, +2.272]$ | 1.009 | 286 |
| $\sigma_{\mathrm{RM}}$ | Intrinsic $\ln|\mathrm{RM}_{\mathrm{host}}|$ scatter | **1.112** | $[0.841, 1.417]$ | $[0.650, 1.639]$ | 1.016 | 324 |
| $\alpha_\tau$ | $\ln\tau_{\mathrm{rest,1GHz}}$ pivot intercept ($h=4.8$) | **$-0.800$** | $[-1.274, -0.335]$ | $[-1.603, -0.066]$ | 1.007 | 319 |
| $\gamma_\tau$ | $\ln\tau_{\mathrm{rest,1GHz}}$ vs. $\ln\mathrm{DM}_{\mathrm{host}}$ slope | **+1.065** | $[+0.495, +1.659]$ | $[+0.122, +2.045]$ | 1.005 | 297 |
| $\sigma_\tau$ | Intrinsic $\ln\tau_{\mathrm{rest}}$ scatter ($1.01\,\mathrm{dex}$) | **2.334** | $[1.972, 2.813]$ | $[1.739, 3.130]$ | 1.009 | 342 |

*Important caveat on $(f_{\mathrm{IGM}}, f_{\mathrm{halo}})$:* The converged 90% CI for $f_{\mathrm{halo}}$ ($[0.328, 0.497]$) presses directly against the prior upper truncation $f_{\mathrm{halo}} \le 0.50$. As tested in Section 5 (`WideHalo_fhalo080`), removing that truncation allows the parametric Gamma component to absorb most of the cosmic DM ($f_{\mathrm{halo}} = 0.681$, $f_{\mathrm{IGM}} = 0.267$) while $f_d = 0.953$ stays invariant. Thus $f_{\mathrm{IGM}} = 0.499$ and $f_{\mathrm{halo}} = 0.453$ are **prior-bounded conditional model estimates**, not an unbiased measurement of the cosmic diffuse-vs.-halo split.

### 4.2 Cumulative 5-Tier & Single-Layer Marginal Ablation Table (Exact DM-Predictive Scores)

| Model Tier | Max $\hat{R}$ | $\mathrm{ELPD}_{\mathrm{LOO,DM}}$ (All 133) | $\Delta\mathrm{ELPD}$ vs. T0 (All 133) | $\mathrm{CRPS}_{\mathrm{DM}}$ (All 133) | $\mathrm{RMSE}_{\mathrm{DM}}$ (All 133) | $\Delta\mathrm{ELPD}$ (Multi-64) | $\mathrm{CRPS}_{\mathrm{DM}}$ (Multi-64) | Med $w_{68}(\mathrm{DM}_h)$ (Multi-64) | Med $w_{68}(\mathrm{DM}_h)$ ($b/a$ 37 / RM 48 / $\tau$ 46) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **T0: DM+$z$** | 1.017 | $-871.57$ | $0.00$ | 95.98 | 171.6 | $0.00$ | 82.10 | 160.4 | 140.2 / 161.9 / 164.8 |
| **T1: +FG (2-comp + Gfinder)** | 1.019 | $-859.54$ | $+12.04 \pm 5.01$ | 91.06 | 167.8 | $+2.23 \pm 1.79$ | 79.82 | 165.0 | 147.7 / 161.5 / 161.5 |
| **T2: +Host $b/a$** | 1.027 | $-856.77$ | $+14.81 \pm 4.91$ | 89.23 | 165.6 | $+6.25 \pm 2.09$ | 75.79 | 154.0 | 128.2 / 154.7 / 155.1 |
| **T3: +Signed RM** | 1.024 | **$-851.49$** | **$+20.08 \pm 5.19$** | 85.76 | 158.4 | $+11.15 \pm 3.10$ | 68.96 | **123.9** | **106.2** / 116.1 / 124.3 |
| **T4: +Censored $\tau$ (Full)** | 1.030 | $-851.58$ | **$+19.99 \pm 5.27$** | **85.30** | **157.0** | **$+11.43 \pm 2.94$** | **67.92** | 124.1 | 111.7 / **115.2** / **123.7** |
| *Marginal: DM+$z$+$b/a$* | 1.019 | $-869.13$ | $+2.44 \pm 1.67$ | 94.55 | 170.4 | $+3.56 \pm 1.36$ | 79.07 | 150.9 | 125.0 / 156.8 / 162.0 |
| *Marginal: DM+$z$+RM* | 1.032 | $-866.73$ | $+4.84 \pm 3.32$ | 92.39 | 164.4 | $+4.94 \pm 3.20$ | 74.85 | 130.8 | 120.4 / 125.8 / 133.5 |
| *Marginal: DM+$z$+$\tau$* | 1.024 | $-871.79$ | $-0.22 \pm 2.16$ | 95.42 | 169.9 | $+0.32 \pm 1.84$ | 79.80 | 161.2 | 143.9 / 162.7 / 165.1 |

*Units: $\mathrm{CRPS}_{\mathrm{DM}}$, $\mathrm{RMSE}_{\mathrm{DM}}$, and $w_{68}$ are in $\mathrm{pc\,cm^{-3}}$ ($\mathrm{MAE}_{\mathrm{DM}}$ decreases monotonically $133.5 \to 130.0 \to 125.7 \to 121.5 \to 119.4\,\mathrm{pc\,cm^{-3}}$). On multi-obs 64, median 68% foreground width contracts monotonically across two-component tiers from $140.7 \to 131.2 \to 126.5 \to 123.6\,\mathrm{pc\,cm^{-3}}$ ($-12.2\%$), and median IGM width is $70.6\,\mathrm{pc\,cm^{-3}}$. With exact anti-aliased RM quadrature, Faraday RM provides a substantially larger jump (`T2 -> T3`: $+5.27$ ELPD, multi-64 host $w_{68}$ $154.0 \to 123.9$), while censored $\tau$ alone shows near-zero ELPD gain ($-0.22 \pm 2.16$) and modest incremental CRPS/RMSE improvement (`T3 -> T4`).*

**Out-of-Sample Stress Test on 5 PRS FRBs** (evaluated under converged non-PRS `T4_full` posteriors; see [`results/sightline_posteriors.csv`](results/sightline_posteriors.csv)):
`FRB20190417A` ($z=0.128$, $\mathrm{DM}_{\mathrm{exgal}}=1259.4$) yields $\mathrm{DM}_{\mathrm{host+src}} = 1076\,[227, 1313]\,\mathrm{pc\,cm^{-3}}$ ($\mathrm{DM}_{\mathrm{fg}}=112$, $\mathrm{DM}_{\mathrm{IGM}}=81$); `FRB20190520B` ($z=0.241$, $\mathrm{DM}_{\mathrm{exgal}}=1080.8$) yields $790\,[132, 1126]\,\mathrm{pc\,cm^{-3}}$ ($\mathrm{DM}_{\mathrm{fg}}=149$, $\mathrm{DM}_{\mathrm{IGM}}=140$); `FRB20240114A` ($z=0.130$, $\mathrm{DM}_{\mathrm{exgal}}=431.5$) yields $294\,[132, 397]\,\mathrm{pc\,cm^{-3}}$; while moderate-DM `FRB20121102A` ($126\,[66, 207]$) and `FRB20201124A` ($123\,[63, 190]$) lie in the normal host range.

![5-Tier Observable Ablation and Held-Out FLIMFLAM DR1 Validation](figures/fig1_ablation_and_flimflam.png)

---

## 5. Systematic Robustness Brackets (Module 3)

| Systematic Variant | $N$ | Max $\hat{R}$ | $f_{\mathrm{IGM}}$ [68% CI] | $f_{\mathrm{halo}}$ [68% CI] | $f_d$ | $\mu_h$ | $k_{\mathrm{gf}}$ | $\beta_q$ | $\gamma_{\mathrm{RM}}$ | $\gamma_\tau$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Fiducial (`NE2025+YT2020`, $f_{\mathrm{halo}}\le 0.50$)** | 133 | 1.030 | **0.499** $[0.458, 0.560]$ | **0.453** $[0.388, 0.488]$ | 0.953 | 4.716 | 37.5 | +2.10 | +1.59 | +1.06 |
| `NE2001 + MW_halo 30` | 133 | 1.040 | 0.513 $[0.462, 0.588]$ | 0.440 $[0.360, 0.485]$ | 0.952 | 4.778 | 40.1 | +2.04 | +1.64 | +1.24 |
| `NE2001 + MW_halo 50` | 133 | 1.030 | 0.500 $[0.455, 0.567]$ | 0.447 $[0.382, 0.484]$ | 0.947 | 4.531 | 34.7 | +2.36 | +1.40 | +1.11 |
| `HighLat (DM_MW,disk < 100)` | 121 | 1.044 | 0.503 $[0.457, 0.573]$ | 0.447 $[0.380, 0.488]$ | 0.951 | 4.777 | 35.9 | +1.98 | +1.78 | +0.93 |
| `Geom (-ln b/a)` | 133 | 1.104 | 0.507 $[0.459, 0.571]$ | 0.444 $[0.375, 0.482]$ | 0.952 | 4.720 | 34.0 | +0.75 | +1.68 | +1.10 |
| `TauSel (15 ms selection)` | 133 | 1.033 | 0.498 $[0.459, 0.566]$ | 0.454 $[0.388, 0.489]$ | 0.953 | 4.709 | 36.4 | +2.14 | +1.62 | +1.38 |
| `Incl. FRB 20221219A` | 133 | 1.037 | 0.501 $[0.463, 0.563]$ | 0.450 $[0.389, 0.486]$ | 0.954 | 4.714 | 42.2 | +2.18 | +1.53 | +1.12 |
| **`WideHalo` ($f_{\mathrm{halo}} \le 0.80$, $f_{\mathrm{IGM}} \ge 0.10$)** | 133 | 1.039 | **0.267** $[0.192, 0.403]$ | **0.681** $[0.544, 0.758]$ | **0.953** | 4.707 | 37.9 | +2.08 | +1.52 | +1.15 |

**Key systematic takeaway (revised after convergence):** Once all systematic chains properly converge, the previously reported Galactic-halo swing in $f_{\mathrm{IGM}}$ disappears—across `NE2001+30`, `NE2001+50`, `HighLat`, `Geom`, `TauSel`, and `Incl. 221219A`, $f_{\mathrm{IGM}}$ stays within $[0.498, 0.513]$ and $f_{\mathrm{halo}} \in [0.440, 0.454]$, while changing Galactic halo DM by $20\,\mathrm{pc\,cm^{-3}}$ (`NE2001+30` vs. `+50`) shifts the host location $\mu_h$ from $4.778 \to 4.531$ (median host DM $119 \to 93\,\mathrm{pc\,cm^{-3}}$, as expected physically). Instead, **`WideHalo_fhalo080` exposes the true dominant systematic on the diffuse-vs.-halo partition**: relaxing $f_{\mathrm{halo}} \le 0.50$ to $0.80$ shifts $f_{\mathrm{IGM}} \to 0.267$ and $f_{\mathrm{halo}} \to 0.681$ while leaving $f_d = 0.953$, $\mu_h = 4.707$, and all four auxiliary couplings ($k_{\mathrm{gf}}, \beta_q, \gamma_{\mathrm{RM}}, \gamma_\tau$) completely intact.

---

## 6. Independent Held-Out Spectroscopic Validation & FRB 20220610A (Module 4)

### 6.1 Held-Out FLIMFLAM DR1 Sightlines (Strictly Trained on 125 Non-FLIMFLAM FRBs)

Training `T0` ($\max\hat{R}=1.006$) and `T4_full` ($\max\hat{R}=1.036$; $f_{\mathrm{IGM}}=0.496$, $f_{\mathrm{halo}}=0.458$, $f_d=0.954$) exclusively on the 125 non-FLIMFLAM FRBs (zero spectroscopic leakage), blind `T4_full` outperforms `T0` on held-out DM prediction ($\mathrm{ELPD}_{\mathrm{DM}}: -48.92 \to -48.11$; $\mathrm{CRPS}_{\mathrm{DM}}: 54.45 \to 48.14\,\mathrm{pc\,cm^{-3}}$, $-11.6\%$) and achieves well-calibrated empirical coverage against FLIMFLAM DR1 Table 3 (`2402.00505`, fiducial $f_{\mathrm{IGM}}=0.59$, $f_{\mathrm{gas}}=0.55$): **87.5% (7/8) at 68% CI and 100% (8/8) at 90% CI** for both $\mathrm{DM}_{\mathrm{IGM}}$ and $\mathrm{DM}_{\mathrm{fg,halo}}$, and **75.0% (6/8) at 68% CI / 87.5% (7/8) at 90% CI** for $\mathrm{DM}_{\mathrm{host+src}}$.

| FRB ID | $z$ | $\mathrm{DM}_{\mathrm{host}}$ `T0` ($w_{68}$) | $\mathrm{DM}_{\mathrm{host}}$ **Blind `T4`** [68% CI] | $\mathrm{DM}_{\mathrm{host}}$ `T4+FF` ($w_{68}$) | $\mathrm{DM}_{\mathrm{fg}}$ **Blind `T4`** [68% CI] | FLIMFLAM $\mathrm{DM}_{\mathrm{fg}}$ Ref. |
|---|---:|---:|---:|---:|---:|---:|
| `FRB20180924B` | 0.321 | 79.6 (83.9) | 60.1 $[31, 110]$ | 70.0 (78.5) | 84 $[36, 129]$ | $6 \pm 6$ |
| `FRB20190608B` | 0.118 | 183.5 (119.4) | 193.2 $[136, 243]$ | 203.9 (75.1) | 34 $[6, 85]$ | $17 \pm 11$ |
| `FRB20190714A` | 0.236 | 254.0 (251.0) | 218.8 $[113, 332]$ | 93.2 (108.8) | 129 $[50, 222]$ | $177 \pm 51$ |
| `FRB20191001A` | 0.234 | 244.6 (233.5) | **98.9** $[53, 178]$ | 66.0 (65.8) | **222** $[140, 281]$ | **$198 \pm 40$** |
| `FRB20200430A` | 0.161 | 197.0 (153.9) | 195.4 $[128, 262]$ | 152.8 (79.1) | 60 $[17, 121]$ | $66 \pm 18$ |
| `FRB20200906A` | 0.369 | 223.8 (280.7) | 163.5 $[79, 331]$ | 138.7 (161.1) | 155 $[21, 271]$ | $21 \pm 13$ |
| `FRB20211127I` | 0.047 | 118.2 (60.8) | 77.0 $[39, 124]$ | 79.1 (53.9) | 36 $[2, 88]$ | $12 \pm 7$ |
| `FRB20211212A` | 0.071 | 95.2 (59.9) | 48.4 $[24, 90]$ | 35.9 (41.7) | 46 $[7, 86]$ | $7 \pm 9$ |

*Note:* Conditioning directly on FLIMFLAM ARGO+halo constraints (`T4+FF`) narrows $\mathrm{DM}_{\mathrm{host}}$ 68% intervals strongly (e.g., `20190608B` $119.4 \to 75.1$, `20191001A` $233.5 \to 65.8$, `20200430A` $153.9 \to 79.1\,\mathrm{pc\,cm^{-3}}$). Notice that on quiet foreground sightlines (`20180924B`, `20200906A`, `20211212A`), blind `T4` predicts somewhat higher median $\mathrm{DM}_{\mathrm{fg}}$ ($84, 155, 46\,\mathrm{pc\,cm^{-3}}$) reflecting the converged model's higher $f_{\mathrm{halo}} \approx 0.46$, and `T4+FF` yields $\mathrm{CRPS}_{\mathrm{DM}} = 64.51$ because $f_{\mathrm{gas,eff}} = \min(f_{\mathrm{halo}}/0.36, 1.0) = 1.0$ over-weights FLIMFLAM's $f_{\mathrm{gas}}=1$ halos relative to FLIMFLAM DR1's fiducial $f_{\mathrm{gas}}=0.55$.

### 6.2 Sequential Multi-Observable Decomposition of $z=1.015$ FRB 20220610A

| Conditioning Stage ($\mathrm{DM}_{\mathrm{exgal}} = 1393.9\,\mathrm{pc\,cm^{-3}}$) | Rest-Frame $\mathrm{DM}_{\mathrm{host+src}}$ [68% CI] ($w_{68}$) | $\mathrm{DM}_{\mathrm{fg,halo}}$ [68% CI] | $\mathrm{DM}_{\mathrm{IGM}}$ [68% CI] | $\rho(\mathrm{DM}_h, \mathrm{DM}_{\mathrm{fg}})$ |
|---|---:|---:|---:|---:|
| 1. `DM + z` only | $142\,[56, 373]$ (318) | $704\,[477, 866]$ | $569\,[455, 792]$ | $-0.43$ |
| 2. `+ RM_host = 860 rad m^-2` | $274\,[149, 497]$ (348) | $667\,[464, 821]$ | $553\,[449, 740]$ | $-0.44$ |
| 3. `+ tau_1GHz = 4.93 ms` | $337\,[194, 597]$ (403) | $639\,[444, 798]$ | $543\,[444, 724]$ | $-0.50$ |
| 4. `+ Compact Group (82 pc cm^-3)` (`2311.10815`) | **$325\,[189, 564]$** (376) | **$665\,[485, 813]$** | **$527\,[444, 693]$** | **$-0.52$** |

Conditioning on the large rest-frame Faraday RM ($860\,\mathrm{rad\,m^{-2}}$) and strong scattering ($\tau_{1\mathrm{GHz}}=4.93\,\mathrm{ms}$) raises inferred rest-frame $\mathrm{DM}_{\mathrm{host+src}}$ from $142 \to 325\,[189, 564]\,\mathrm{pc\,cm^{-3}}$, while the persistent $\rho = -0.52$ host–foreground anti-correlation and the shift in $\mathrm{DM}_{\mathrm{fg}}$ vs. $\mathrm{DM}_{\mathrm{IGM}}$ under the converged $(f_{\mathrm{IGM}}, f_{\mathrm{halo}})$ split underscore why full-sightline foreground spectroscopy is needed at $z \sim 1$.

---

## 7. SBC Calibration, Identifiability Phase Map, & Realistic Mock Hyperparameter Refitting (Modules 5A & 5B)

### 7.1 Oracle-Hyperparameter SBC Empirical Coverage & PIT Uniformity ($N=400$ Realistic Mocks)

| SBC Scenario ($N=400$ mocks, true $\boldsymbol{\theta}$ fixed at converged `T4_full` median) | $\mathrm{DM}_{\mathrm{host+src}}$ 68% / 90% (KS $p$) | $\mathrm{DM}_{\mathrm{fg,halo}}$ 68% / 90% (KS $p$) | $\mathrm{DM}_{\mathrm{IGM}}$ 68% / 90% (KS $p$) | Host $w_{68}$ Contraction vs. `T0` |
|---|---:|---:|---:|---:|
| **Well-Specified (`T4_full` truth)** | **0.695 / 0.917** ($p=0.267$) | **0.713 / 0.907** ($p=0.363$) | **0.665 / 0.922** ($p=0.500$) | **$-22.0\%$** |
| **High-$\tau$ Selection ($\tau_{\mathrm{sel}}=15\,\mathrm{ms}$, Uncorrected)** | **0.698 / 0.895** ($p=0.216$) | **0.675 / 0.920** ($p=0.055$) | **0.680 / 0.905** ($p=0.991$) | **$-16.9\%$** |
| **High-$\tau$ Selection ($\tau_{\mathrm{sel}}=15\,\mathrm{ms}$, Corrected)** | **0.698 / 0.895** ($p=0.309$) | **0.675 / 0.920** ($p=0.055$) | **0.680 / 0.905** ($p=0.981$) | **$-16.8\%$** |
| **Misspecified Heavy-Tail Host (Student-$t_4$)** | **0.730 / 0.925** ($p=0.449$) | **0.730 / 0.917** ($p=0.085$) | **0.672 / 0.897** ($p=0.586$) | **$-24.1\%$** |

*Binomial standard errors at $N=400$ are $\pm 0.023$ (68%) and $\pm 0.015$ (90%). Median host bias is tiny ($-3.7$ to $+1.8\,\mathrm{pc\,cm^{-3}}$).*

### 7.2 2D Identifiability Phase Map Across Redshift $z$ & Intrinsic Scatter

| Observable / Scatter Regime | $z=0.05$ FVR ($w_{68}$) | $z=0.15$ FVR ($w_{68}$) | $z=0.35$ FVR ($w_{68}$) | $z=0.70$ FVR ($w_{68}$) | $z=1.20$ FVR ($w_{68}$) |
|---|---:|---:|---:|---:|---:|
| `DM + z` only (baseline) | 0.0% ($76$) | 0.0% ($113$) | 0.0% ($154$) | 0.0% ($195$) | 0.0% ($198$) |
| `FG + Host b/a` only | 11.9% ($68$) | 18.1% ($94$) | 15.0% ($127$) | 17.6% ($149$) | 36.0% ($163$) |
| **`Full Joint` (real $\sigma_{\mathrm{RM}}, \sigma_\tau$)** | **26.0%** ($76$) | **38.1%** ($97$) | **45.2%** ($121$) | **63.0%** ($106$) | **64.5%** ($127$) |
| `Full Joint` ($0.5\times$ tighter scatter) | 48.7% ($55$) | 59.8% ($71$) | 72.7% ($77$) | 78.7% ($86$) | 78.0% ($100$) |

*FVR = median fractional posterior variance reduction $1 - \mathrm{Var}(\mathrm{DM}_{\mathrm{host}}\mid \mathrm{full})/\mathrm{Var}(\mathrm{DM}_{\mathrm{host}}\mid \mathrm{DM}+z)$; $w_{68}$ in $\mathrm{pc\,cm^{-3}}$.*

![SBC Empirical Coverage and Identifiability Phase Map](figures/fig2_sbc_and_identifiability.png)

### 7.3 Realistic Mock Hyperparameter Refitting & End-to-End Refit Sightline Calibration (Module 5B)

To directly test how accurately the population parameters ($f_{\mathrm{IGM}}$, $f_{\mathrm{halo}}$, $f_d$, and host/auxiliary couplings) are recovered when **all 14 hyperparameters are refit from realistic data** (rather than held at their true values), we generated **8 catalog-matched realistic $N=133$ mocks** using the exact real spectroscopic redshifts, Galactic DM errors, and auxiliary-observable missingness pattern (20 Gfinder, 37 $b/a$, 48 RM, 46 censored $\tau$, zero spectroscopic foregrounds): 4 realizations with a High-$f_{\mathrm{IGM}}$ truth ($f_{\mathrm{IGM}}=0.72$, $f_{\mathrm{halo}}=0.20$, $f_d=0.92$) and 4 with a Mid-$f_{\mathrm{IGM}}$ truth ($f_{\mathrm{IGM}}=0.54$, $f_{\mathrm{halo}}=0.40$, $f_d=0.94$). To test what data break the $(f_{\mathrm{IGM}}, f_{\mathrm{halo}})$ degeneracy, we additionally refit **2 spectroscopically-augmented `SpecFG40` mocks** ($N=133$ with 40 sightlines given FLIMFLAM-like ARGO+halo constraints). Every mock was refit via converged 4-chain dispersed MCMC ($\max\hat{R} \in [1.035, 1.079]$), and end-to-end sightline intervals were marginalized over the *refit* hyperparameter posterior.

| Mock Realization ($N=133$) | True $(f_{\mathrm{IGM}}, f_{\mathrm{halo}}, f_d)$ | Max $\hat{R}$ | Refit $f_{\mathrm{IGM}}$ [68% CI] | Refit $f_{\mathrm{halo}}$ [68% CI] | Refit $f_d$ | End-to-End Refit Sightline 68% Cov (Host / FG / IGM) |
|---|---:|---:|---:|---:|---:|---:|
| `CatMock_HighIGM_1` | $(0.72, 0.20, 0.92)$ | 1.035 | $0.608\,[0.475, 0.754]$ | $0.300\,[0.165, 0.428]$ | 0.911 | 0.68 / 0.67 / 0.82 |
| `CatMock_HighIGM_2` | $(0.72, 0.20, 0.92)$ | 1.050 | $0.808\,[0.649, 0.882]$ | $0.099\,[0.041, 0.245]$ | 0.912 | 0.60 / 0.65 / 0.75 |
| `CatMock_HighIGM_3` | $(0.72, 0.20, 0.92)$ | 1.036 | $0.543\,[0.456, 0.697]$ | $0.384\,[0.243, 0.468]$ | 0.929 | 0.68 / 0.59 / 0.76 |
| `CatMock_HighIGM_4` | $(0.72, 0.20, 0.92)$ | 1.063 | $0.567\,[0.474, 0.708]$ | $0.355\,[0.215, 0.450]$ | 0.929 | 0.77 / 0.56 / 0.62 |
| `CatMock_MidIGM_1` | $(0.54, 0.40, 0.94)$ | 1.045 | $0.607\,[0.479, 0.736]$ | $0.304\,[0.186, 0.434]$ | 0.915 | 0.71 / 0.72 / 0.88 |
| `CatMock_MidIGM_2` | $(0.54, 0.40, 0.94)$ | 1.072 | $0.550\,[0.434, 0.693]$ | $0.321\,[0.194, 0.433]$ | 0.872 | 0.76 / 0.71 / 0.88 |
| `CatMock_MidIGM_3` | $(0.54, 0.40, 0.94)$ | 1.079 | $0.604\,[0.507, 0.757]$ | $0.342\,[0.189, 0.437]$ | 0.949 | 0.74 / 0.77 / 0.74 |
| `CatMock_MidIGM_4` | $(0.54, 0.40, 0.94)$ | 1.046 | $0.498\,[0.445, 0.590]$ | $0.428\,[0.343, 0.480]$ | 0.928 | 0.64 / 0.80 / 0.79 |
| `SpecFG40_HighIGM` (40 spec.) | $(0.72, 0.20, 0.92)$ | 1.043 | **$0.760\,[0.709, 0.811]$** | **$0.163\,[0.120, 0.206]$** | 0.926 | 0.74 / 0.65 / 0.68 |
| `SpecFG40_MidIGM` (40 spec.) | $(0.62, 0.30, 0.92)$ | 1.049 | **$0.601\,[0.547, 0.661]$** | **$0.327\,[0.272, 0.389]$** | 0.937 | 0.68 / 0.63 / 0.79 |

**Aggregate Hyperparameter Recovery & End-to-End Refit Calibration Summary:**

| Mock Group | Parameter | Mean Bias | RMSE | Mean 68% Width | 68% / 90% Hyperparam Coverage |
|---|---|---:|---:|---:|---:|
| **8 Catalog-Matched Mocks** (all) | $f_{\mathrm{IGM}}$ | $-0.032$ | **0.103** | 0.237 | 75% (6/8) / 100% (8/8) |
| **8 Catalog-Matched Mocks** (all) | $f_{\mathrm{halo}}$ | $+0.017$ | **0.111** | 0.225 | 75% (6/8) / 100% (8/8) |
| **8 Catalog-Matched Mocks** (all) | $f_d = f_{\mathrm{IGM}}+f_{\mathrm{halo}}$ | $-0.012$ | **0.027** | 0.072 | 88% (7/8) / 100% (8/8) |
| **8 Catalog-Matched Mocks** (all) | $\mu_h$ / $\beta_q$ / $\gamma_{\mathrm{RM}}$ | $+0.046$ / $-0.175$ / $-0.061$ | 0.156 / 0.405 / 0.176 | 0.240 / 1.066 / 0.750 | 38% / 75% / 88% (90%: 75% / 100% / 100%) |
| *Subset: 4 High-$f_{\mathrm{IGM}}$ (0.72/0.20)* | $f_{\mathrm{IGM}}$ / $f_{\mathrm{halo}}$ | $-0.088$ / $+0.085$ | 0.137 / 0.140 | 0.247 / 0.231 | 50% / 50% (90%: 100% / 100%) |
| *Subset: 4 Mid-$f_{\mathrm{IGM}}$ (0.54/0.40)* | $f_{\mathrm{IGM}}$ / $f_{\mathrm{halo}}$ | $+0.025$ / $-0.051$ | 0.051 / 0.070 | 0.228 / 0.218 | 100% / 100% (90%: 100% / 100%) |
| **2 `SpecFG40` Mocks** (+40 spec. FG) | $f_{\mathrm{IGM}}$ / $f_{\mathrm{halo}}$ / $f_d$ | $+0.011$ / $-0.005$ / $+0.011$ | **0.031 / 0.032 / 0.013** | **0.108 / 0.102 / 0.065** | 100% / 100% / 100% |

**End-to-End Refit Sightline Calibration across all $N = 8 \times 133 = 1{,}064$ catalog-matched mock sightlines** (using refit hyperparameter posteriors): $\mathrm{DM}_{\mathrm{host+src}}$ **0.697 (68%) / 0.901 (90%)**, $\mathrm{DM}_{\mathrm{fg,halo}}$ **0.685 / 0.852**, $\mathrm{DM}_{\mathrm{IGM}}$ **0.781 / 0.944**. Additionally, refitting two **double-sample complete-auxiliary mocks without foreground spectroscopy** ($N=266$, 100% Gfinder + $b/a$ + RM + $\tau$, zero spectroscopic foregrounds; [`run_extended_checks.py`](run_extended_checks.py), [`results/pc004019_extended_checks.json`](results/pc004019_extended_checks.json)) still yields large split errors—`HighIGM` ($0.72/0.20$): $f_{\mathrm{IGM}}=0.802\,[0.707, 0.874]$, $f_{\mathrm{halo}}=0.143\,[0.077, 0.228]$, $f_d=0.946$; `MidIGM` ($0.54/0.40$): $f_{\mathrm{IGM}}=0.692\,[0.604, 0.756]$, $f_{\mathrm{halo}}=0.256\,[0.192, 0.334]$, $f_d=0.950$ ($\mathrm{RMSE} = 0.122 / 0.110$)—because wide-field group-count excess $X$ shifts foreground DMs around their mean without anchoring the baseline halo zero-point $f_{\mathrm{halo}} M_0(z)$. Thus, **sightline credible intervals remain well-calibrated end-to-end**, while **recovering $f_{\mathrm{IGM}}$ and $f_{\mathrm{halo}}$ separately to $\sim \pm 0.03$ specifically requires direct spectroscopic foreground mapping on tens of sightlines** (which cuts RMSE by $3.3\text{--}3.5\times$ to $0.031/0.032$ in `SpecFG40`).

---

## 8. Multi-Grid MCMC Convergence, Dispersed Starts, & Legacy Audit (Module 6)

### 8.1 Full 4-Chain Dispersed-Start MCMC Posterior Across Quadrature Grids

| Grid Level | $(n_h, n_{\mathrm{fg}}, n_{\mathrm{mw}})$ | $\ln\mathcal{L}(\boldsymbol{\theta}_{\mathrm{med}})$ | MAP $\ln p$ | Max $\hat{R}$ (ESS) | MCMC $f_{\mathrm{IGM}}$ [68% CI] | MCMC $f_{\mathrm{halo}}$ [68% CI] | MCMC $\mu_h$ | MCMC $\gamma_{\mathrm{RM}}$ | Med $w_{68}(\mathrm{DM}_h)$ | 220610A $\mathrm{DM}_h$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `coarse` | $(25, 15, 7)$ | $-1260.001$ | $-1259.85$ | 1.042 (127) | $0.5024\,[0.4581, 0.5644]$ | $0.4454\,[0.3849, 0.4844]$ | 4.7256 | 1.513 | 129.84 | 356.4 |
| `medium` | $(33, 19, 9)$ | $-1260.610$ | $-1260.41$ | 1.052 (107) | $0.4955\,[0.4561, 0.5646]$ | $0.4529\,[0.3887, 0.4857]$ | 4.7233 | 1.551 | 125.51 | 361.5 |
| **`fiducial`** | **$(41, 23, 11)$** | **$-1260.789$** | **$-1260.61$** | **1.030 (249)** | **$0.4985\,[0.4580, 0.5598]$** | **$0.4525\,[0.3875, 0.4878]$** | **4.7155** | **1.589** | **121.36** | **362.2** |
| **`fine`** | **$(65, 37, 17)$** | **$-1260.315$** | **$-1260.15$** | **1.038 (183)** | **$0.5001\,[0.4558, 0.5630]$** | **$0.4494\,[0.3843, 0.4874]$** | **4.7307** | **1.531** | **119.72** | **361.5** |
| `ultra_fine` (eval) | $(97, 55, 25)$ | $-1260.135$ | — | — | — | — | — | — | 119.66 | 361.2 |

Between `fiducial (41, 23, 11)` and `fine (65, 37, 17)`, $\ln\mathcal{L}$ changes by only $+0.47$ nats ($0.037\%$; shrinking to $+0.18$ nats at `ultra_fine`), and the **MCMC posterior itself** agrees to $0.0016$ ($0.3\%$) in $f_{\mathrm{IGM}}$, $0.0031$ ($0.7\%$) in $f_{\mathrm{halo}}$, $0.015$ in $\mu_h$, and $0.7\,\mathrm{pc\,cm^{-3}}$ ($0.2\%$) on FRB 20220610A.

### 8.2 Dispersed-Start Per-Chain Agreement, Extended Chains, Legacy GH17 Check, & SBC Count

| Diagnostic Check | Start / Budget | Max $\hat{R}$ / ESS | $f_{\mathrm{IGM}}$ [68% CI] | $f_{\mathrm{halo}}$ [68% CI] | $\mu_h$ | Max $\ln p$ |
|---|---|---:|---:|---:|---:|---:|
| **Fiducial Chain 0** | Start $(f_{\mathrm{IGM}}, f_{\mathrm{halo}}) = (0.44, 0.49)$ | — | $0.5007\,[0.4580, 0.5684]$ | $0.4461\,[0.3770, 0.4832]$ | 4.7369 | $-1262.14$ |
| **Fiducial Chain 1** | Start $(0.55, 0.36)$ | — | $0.4929\,[0.4553, 0.5437]$ | $0.4602\,[0.4021, 0.4912]$ | 4.7178 | $-1262.37$ |
| **Fiducial Chain 2** | Start $(0.72, 0.21)$ | — | $0.5029\,[0.4525, 0.5877]$ | $0.4465\,[0.3694, 0.4861]$ | 4.7042 | $-1262.94$ |
| **Fiducial Chain 3** | Start $(0.81, 0.11)$ | — | $0.4987\,[0.4628, 0.5510]$ | $0.4547\,[0.3966, 0.4878]$ | 4.6980 | $-1262.54$ |
| **Fiducial Pooled** (`4x7000`, seed 202604) | $28{,}000$ production draws | **1.030** / 249 | **0.4985** $[0.4580, 0.5598]$ | **0.4525** $[0.3875, 0.4878]$ | 4.7155 | $-1262.14$ |
| **Extended Pooled** (`4x11000`, seed 9090) | $44{,}000$ production draws | **1.018** / 353 | **0.4960** $[0.4564, 0.5558]$ | **0.4544** $[0.3942, 0.4876]$ | 4.7287 | $-1261.93$ |
| **Indep. Algorithm: DE-MC+Stretch** (`3x30x240`, seed 202699) | 3 dispersed ensembles ($0.45, 0.60, 0.77$) | — | **0.5017** $[0.4550, 0.5674]$ | **0.4482** $[0.3817, 0.4866]$ | 4.7362 | $-1262.03$ |
| *Legacy GH17 RM Check* (unchanged RM kernel) | `4x5000` dispersed starts | 2.365 / 41 | $0.4925\,[0.4508, 0.5503]$ | $0.4571\,[0.3974, 0.4886]$ | — | $-1258.40$ |

*Algorithmic & secondary-quadrature invariance ([`run_extended_checks.py`](run_extended_checks.py)):* An independent affine-invariant ensemble sampler (3 dispersed DE-MC + Goodman–Weare stretch ensembles, individual medians $f_{\mathrm{IGM}} = 0.492, 0.508, 0.508$, $f_{\mathrm{halo}} = 0.455, 0.439, 0.445$) matches the 4-chain Adaptive Block-Metropolis posterior within $0.004$. Refining the 1D IGM$\ast$MW lookup grid $n_d = 72 \to 144 \to 288 \to 512$ changes total $\ln\mathcal{L}$ smoothly by only $+0.43 \to +0.56 \to +0.58$ nats ($0.046\%$), and replacing midpoint Gamma weights with exact `gammainc` CDF bin weights shifts $\ln\mathcal{L}$ by $+0.40$ nats while changing $\ln p(0.50/0.45) - \ln p(0.70/0.25)$ by only $+0.06$ nats ($+3.97 \to +4.03$). Even on the unchanged 17-point Gauss–Hermite RM likelihood, dispersed starts converge to the same $(f_{\mathrm{IGM}}, f_{\mathrm{halo}}) = (0.493, 0.457)$ region (reaching $\ln p = -1258.40$, $+15.2$ nats above the original submission's stuck MAP $-1273.62$), while legacy GH17 aliasing spikes cause RM-chain trapping ($\max\hat{R} = 2.365$), eliminated by exact anti-aliased RM quadrature ($\max\hat{R} = 1.030$, dropping to $1.018$ at $4\times 11{,}000$).

**SBC Mock-Count Convergence ($N = 100 \to 800$):** Host 68%/90% coverage converges across `N=100` (`0.640/0.940`), `N=200` (`0.630/0.875`), `N=400` (`0.710/0.938`), and `N=800` (**`0.676/0.915`**; foreground **`0.716/0.929`**, IGM **`0.688/0.905`**).

![Dispersed-Start & Multi-Grid MCMC Convergence and Realistic Mock Hyperparameter Refitting](figures/fig3_convergence_and_mock_refit.png)

---

## 9. Scope, Limitations, & Weakest Step

1. **Unresolved Diffuse-vs.-Halo Baryon Partition Without Dense Foreground Spectroscopy (Weakest Step):** Both real-data prior-sensitivity testing (`WideHalo_fhalo080`: $f_{\mathrm{IGM}}$ drops from $0.499 \to 0.267$ and $f_{\mathrm{halo}}$ rises from $0.453 \to 0.681$ when lifting $f_{\mathrm{halo}} \le 0.50$ to $0.80$) and realistic catalog-matched mock hyperparameter refitting (Section 7.3: $f_{\mathrm{IGM}}$ / $f_{\mathrm{halo}}$ $\mathrm{RMSE} = 0.103 / 0.111$, mean 68% width $\approx 0.23$, vs. $f_d$ $\mathrm{RMSE} = 0.027$) demonstrate that the current 133-FRB catalog with only 20 wide-field Gfinder sightlines cannot robustly separate diffuse IGM from intervening halos at the population level under a parametric Macquart + Gamma split. Breaking this degeneracy to $\sim \pm 0.03$ requires spectroscopic foreground mapping along $\gtrsim 40$ localized sightlines (`SpecFG40`), paired with hydrodynamically calibrated non-parametric cosmic/halo DM templates.
2. **Real-Catalog Auxiliary Sparsity & Host-Dominated Scattering Assumption:** Only 64/133 non-PRS FRBs currently have $\ge 2$ auxiliary observables (48 RM, 46 host-attributed $\tau$, 37 $b/a$, 20 Gfinder $X$). The scattering likelihood assumes a single host-dominated screen (excluding intervening-halo outlier `FRB20221219A`, though Module 3 confirms invariance when included), and Galactic halo uncertainty shifts the host location $\mu_h$ by $\sim 25\,\mathrm{pc\,cm^{-3}}$ (`NE2001+30` vs. `+50`).
3. **Host ISM vs. Circumburst Decomposition:** Because non-PRS localized FRBs generally lack compact-nebula diagnostics, the model estimates combined $\mathrm{DM}_{\mathrm{host+src}}$ rather than separating diffuse host ISM from sub-pc circumburst plasma (only extreme PRS bursts like `FRB20190417A` / `FRB20190520B` stand out as excess-host outliers).

---

## 10. Exact Offline Reproduction

All data files live locally under `data/` (zero network calls). Exact deterministic one-line reproduction command (runs self-tests, all modules including mock refits and multi-grid MCMC convergence, and regenerates all three figures; supports `FRB_WORKERS=2` for bit-identical 2-core execution in ~30 min):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 run_all.py
```

---

## 11. References (All Primary Papers Directly Opened & Audited)

1. **Cordes, J. M., & Chatterjee, S.** (2019), *Fast Radio Bursts: An Extragalactic Enigma*, ARAA 57, 417, [arXiv:1906.05878](https://arxiv.org/abs/1906.05878).
2. **Macquart, J.-P., Prochaska, J. X., McQuinn, M., et al.** (2020), *A census of baryons in the Universe from localized fast radio bursts*, Nature 581, 391, [arXiv:2005.13161](https://arxiv.org/abs/2005.13161).
3. **Zhang, B.** (2023), *The Physics of Fast Radio Bursts*, Rev. Mod. Phys. 95, 035005, [arXiv:2212.03972](https://arxiv.org/abs/2212.03972).
4. **Gordon, A. C., Fong, W., Simha, S., et al.** (2024), *A Fast Radio Burst in a Compact Galaxy Group at $z \sim 1$*, ApJ, [arXiv:2311.10815](https://arxiv.org/abs/2311.10815).
5. **Khrykin, I. S., Ata, M., Lee, K.-G., et al.** (2025), *FLIMFLAM DR1: The First Constraints on the Cosmic Baryon Distribution from 8 FRB sightlines*, ApJ, [arXiv:2402.00505](https://arxiv.org/abs/2402.00505).
6. **Connor, L., Ravi, V., Sharma, K., et al.** (2025), *A gas-rich cosmic web revealed by the partitioning of the missing baryons*, Nature Astronomy 9, 1226, [arXiv:2409.16952](https://arxiv.org/abs/2409.16952).
7. **Mo, J.-f., Zhu, W., & Feng, L.-L.** (2025), *The dispersion measure and scattering of Fast Radio Bursts: contributions from multi-components, and clues for the intrinsic properties*, [arXiv:2502.05838](https://arxiv.org/abs/2502.05838).
8. **Hussaini, M., Connor, L., Konietzka, R. M., et al.** (2025), *A Correlation Between FRB Dispersion Measure and Foreground Large-Scale Structure*, ApJL, [arXiv:2506.04186](https://arxiv.org/abs/2506.04186).
9. **Li, R.-N., Xu, K., Gao, D.-H., et al.** (2025), *Calibrating $\mathrm{DM}_{\mathrm{IGM}}$–$z$ Relation using Host Galaxy Properties of Fast Radio Bursts*, ApJ, [arXiv:2507.01270](https://arxiv.org/abs/2507.01270).
10. **Mas-Ribas, L., & James, C. W.** (2026), *A $\tau$–$\mathrm{DM}$ relation for FRB hosts?*, [arXiv:2508.13317](https://arxiv.org/abs/2508.13317).
11. **Khrykin, I. S., Tejos, N., Prochaska, J. X., et al.** (2025), *Magnetic fields in galactic environments probed by fast radio bursts*, A&A, [arXiv:2509.08896](https://arxiv.org/abs/2509.08896).
12. **Kumar, A., Rajabi, F., & Houde, M.** (2026), *Disentangling propagation effects from Fast Radio Burst spectra: An analysis on simulated data*, [arXiv:2608.23522](https://arxiv.org/abs/2608.23522).
13. **Verdi, F. M., Ravi, V., Sherman, M. B., et al.** (2026), *Tracing the Host-Galaxy Environments of FRBs with a New Sample of Localized Sources Detected with the DSA-110*, [arXiv:2609.30616](https://arxiv.org/abs/2609.30616).
14. **Marnoch, L., Ryder, S. D., Simha, S., et al.** (2026), *An Empirical Relationship Between Fast Radio Burst Dispersion Measure and Host Galaxy Inclination*, PASA, [arXiv:2610.13062](https://arxiv.org/abs/2610.13062).
15. **Wang, J., & Fang, T.** (2026), *Foreground Groups and Host-Galaxy Geometry in the Dispersion-Measure Scatter of Fast Radio Bursts*, [arXiv:2610.23333](https://arxiv.org/abs/2610.23333).
16. **Zhou, Q., Gao, R., Li, Z., & Zhu, Z.-H.** (2026), *Probabilistic foreground diagnostics from dispersion measure excess in individual fast radio bursts*, [arXiv:2611.28068](https://arxiv.org/abs/2611.28068).
17. **Haario, H., Saksman, E., & Tamminen, J.** (2001), *An adaptive Metropolis algorithm*, Bernoulli 7(2), 223–242, doi:10.2307/3318737.
18. **Goodman, J., & Weare, J.** (2010), *Ensemble samplers with affine invariance*, Commun. Appl. Math. Comput. Sci. 5(1), 65–80, doi:10.2140/camcos.2010.5.65.
