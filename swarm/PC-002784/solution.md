# Physical Origin and Intrinsicness of the Galactic Dark-Matter Core Radius vs. Stellar Disk Scale Length Correlation (`PC-002784`)

## 1. Executive Summary & Scoped Findings

We perform a uniform multi-profile rotation-curve decomposition, correlated measurement-error and censoring analysis, and forward-modeled mock-injection/recovery campaign across the full 175-galaxy SPARC catalog (focusing on the $N = 147$ clean sample with quality flag $Q \le 2$, inclination $i \ge 30^\circ$, and $N_{\rm pts} \ge 6$, plus cross-audits against Li et al. 2020, Donato, Gentile & Salucci 2004, Parodi 2018/2021, and 54 FIRE-2 hydrodynamical halos from Lazar et al. 2020). Within the SPARC disk galaxy population ($6.78 \le \log_{10}(M_*/M_\odot) \le 11.39$, $0.18 \le R_D \le 18.76\,$kpc), our analysis resolves both linked open questions of `PC-002784` as follows:

1. **Question (1) — Intrinsicness vs. Artifacts:** The reported $r_c$–$R_D$ correlation is **neither purely an observational/fitting artifact nor the tight, near-linear one-to-one coupling ($\log r_c = 1.05\log R_D + 0.33$, $r=0.90$, $\mathrm{rms}=0.16\,$dex) reported by Donato et al. (2004)**.
   - After exact deconvolution of fitting errors and correlated distance errors ($\mathrm{Cov}(\delta\log r_c, \delta\log R_D) = \sigma_{\log D}^2$) via bivariate hierarchical maximum likelihood (Kelly 2007), SPARC exhibits a genuine, profile-dependent intrinsic correlation that is **significantly shallower and $\sim 2\times$ broader** than Donato et al. (2004):
     - **Burkert** (fixed $D, i$, SPS $\Upsilon_d \sim \mathrm{LN}(0.5, 0.1\,\mathrm{dex})$, $N=135$ clean interior-bound galaxies): $\beta_{\rm int} = 0.71 \pm 0.08$, $\sigma_{\rm int} = 0.284 \pm 0.023\,$dex, $r_{\rm int} = +0.653 \pm 0.060$ (full-sample Tobit left/right-censored regression over all $N=147$ galaxies: $\beta = 0.719 \pm 0.083$, $\sigma_{\rm int} = 0.324 \pm 0.026\,$dex).
     - **pISO** (exact profile used by Donato et al. 2004, $N=138$): $\beta_{\rm int} = 0.41 \pm 0.13$, $\sigma_{\rm int} = 0.374 \pm 0.039\,$dex, $r_{\rm int} = +0.351 \pm 0.118$ (Tobit $N=147$: $\beta = 0.469 \pm 0.114$, $\sigma_{\rm int} = 0.387 \pm 0.033\,$dex), dropping to $\beta_{\rm int} = 0.29 \pm 0.24$ ($r_{\rm int} = +0.187 \pm 0.162$) in spiral types $T \le 7$.
   - The correlation survives in the **high-precision distance subsample** (TRGB/Cepheids/UMa/SNe, $N=59$, where distance covariance contributes only $2.8\%$ of $\mathrm{Cov}(\log r_c, \log R_D)$): Burkert $\beta_{\rm int} = 0.61 \pm 0.12$, $\sigma_{\rm int} = 0.254 \pm 0.029\,$dex, $r_{\rm int} = +0.633 \pm 0.075$.
   - **Four distinct methodological biases reconcile the conflicting literature:**
     1. *Maximum-disk fitting & sample selection in Donato+2004*: On the exact $N=14$ Donato+2004 galaxies in SPARC, Donato+2004's heterogeneous fits give $r = +0.937$, $b = 1.19 \pm 0.13$, $\mathrm{rms} = 0.134\,$dex; uniform SPARC SPS-prior pISO refitting reduces this to $r = +0.604$, $b = 0.76 \pm 0.29$, $\mathrm{rms} = 0.305\,$dex (Li+2020 pISO: $r = +0.533$, $b = 0.65 \pm 0.30$, $\mathrm{rms} = 0.314\,$dex). Across SPARC, imposing maximum-disk $\Upsilon_d$ pushes pISO cores outward toward $2.2\,R_D$, inflating the well-constrained pISO slope from $0.43 \pm 0.10$ ($r = 0.370$, intercept $+0.16$) to $0.73 \pm 0.09$ ($r = 0.601$, intercept $+0.35$).
     2. *Free-distance MCMC drift*: Letting $D$ vary in MCMC and scaling $R_D$ to $D_{\rm fit}$ moves $(R_D, r_c)$ along slope $+1$: in Li+2020's Hubble-flow subsample ($N=79$), this inflates Burkert $r$ from $+0.540 \to +0.785$ and slope from $0.86 \pm 0.15 \to 1.10 \pm 0.10$ (vs. $r = +0.361$, $b = 0.51 \pm 0.16$ in high-precision distances).
     3. *Prior-anchoring in `coreNFW`*: Parametrizing $r_c = \eta R_{\rm eff}$ with a flat prior $\log\eta \in [\log 0.1, \log 3.75]$ (Mancera Piña et al. 2026) artificially inflates the posterior-median correlation across $N=147$ galaxies from $r = +0.280$ ($\mathrm{rms}=0.669\,$dex) under an $R_D$-independent prior $\log(r_c/\mathrm{kpc}) \in [-1.5, 2.0]$ to $r = +0.468$ ($\mathrm{rms}=0.396\,$dex) — and on the $N=59$ weakly constrained galaxies from $r = +0.440$ ($\mathrm{rms}=0.546\,$dex) to $r = +0.764$ ($b = 0.88 \pm 0.10$, $\mathrm{rms}=0.274\,$dex).
     4. *Linear-plot & outlier masking in Parodi (2018/2021)*: Parodi's own published Table B.2 ($N=79$, $T \ge 8$) actually contains a highly significant log-log correlation ($r = +0.433$, $p = 6.8\times 10^{-5}$, $\rho = +0.448$, $b = 0.48 \pm 0.11$, $\mathrm{rms}=0.325\,$dex for Burkert; $r = +0.415$, $p = 1.4\times 10^{-4}$ for pISO); its weak linear Pearson $r = +0.259$ was driven by $12/79$ ($15.2\%$) right-censored outliers with $r_0 > R_{\rm last}$ plus restriction to $T \ge 8$.
   - **Structural mediation**: Global galaxy mass/size scaling accounts for over half of the raw Burkert correlation ($r = +0.613$, $N=115$ with measured $V_{\rm flat}$): controlling for $(V_{\rm flat}, M_*)$ leaves a statistically significant residual partial correlation $r_{\rm part} = +0.272$ (95% CI $[+0.11, +0.43]$, $p = 3.3\times 10^{-3}$; $+0.364$ at fixed $\Upsilon_d=0.5$), which diminishes to $r_{\rm part} = +0.162$ ($p = 0.083$) when controlling for $(V_{\rm flat}, M_{\rm bar})$ and $r_{\rm part} = +0.140$ ($[-0.03, +0.32]$, $p = 0.136$) when additionally controlling for the observational radial extent $R_{\rm last}$.

2. **Question (2) — Physical Origin in Collisionless & Feedback-Cored $\Lambda$CDM:** Forward-modeled mock-injection and recovery across $20$ dark-matter universes ($N_{\rm MC} = 100$ full-SPARC realizations per model on exact SPARC baryonic curves, radial grids, and velocity errors, with self-consistent observer $(D, i, \Upsilon_d)$ propagation) establishes four sharp conclusions:
   - **A tight Donato-like law is inconsistent with SPARC even under full nuisance errors:** Injecting true Burkert halos following Donato+2004 ($\sigma_{\rm int} = 0.10\text{--}0.16\,$dex) with full SPARC $(D, i, \Upsilon_d, \delta V)$ perturbations (`M7b`/`M7c`) recovers $b = 0.95\text{--}0.97 \pm 0.07$, $\mathrm{med}\log(r_c/R_D) = +0.50\text{--}+0.52$, $r_{\rm part}(r_c, R_D \mid V_{\rm flat}, M_*) = +0.62\text{--}+0.64$ ($+0.57\text{--}+0.59$ at fixed $V_{\rm flat}, M_*, R_{\rm last}$), and $\Delta\chi^2_{\rm NFW-Burk} = +21.9\text{ to }+22.2$ ($f_{\rm pref,Burk} = 78\text{--}79\%$) — strongly contradicting SPARC ($b = 0.69\text{--}0.73$, $+0.28\text{--}+0.33$, $r_{\rm part} = +0.27\text{--}+0.36$ / $+0.14\text{--}+0.26$, $\Delta\chi^2 = +6.4$, $f_{\rm pref,Burk} = 59\%$).
   - **Pure collisionless NFW automatically generates a steep, strong apparent Burkert $r_c$–$R_D$ correlation — refuting claims that such a correlation requires DM–baryon interactions — yet fails decisively on core shape and HSB–LSB normalization:** Unmodified cuspy NFW halos (`M1a`–`M1e`) fitted with Burkert on SPARC grids yield $r = 0.751\text{--}0.788$, $b = 0.83\text{--}0.94$, $\mathrm{rms} = 0.24\text{--}0.28\,$dex (driven by $r_s \propto M_{200}^{0.43}$ co-scaling and finite-window projection), with shared distance errors boosting $r_{\rm part}(V_{\rm flat})$ to $+0.413\text{--}+0.462$ while joint conditioning on $(V_{\rm flat}, M_*, R_{\rm last})$ reduces `M1a`/`M1b` to $+0.016\text{--}+0.067$; adding Gnedin+2004 adiabatic contraction (`M2`) produces $r_{\rm part}(V_{\rm flat}, M_*) = +0.360$ ($+0.219$ at fixed $V_{\rm flat}, M_*, R_{\rm last}$). However, NFW and NFW+AC fail decisively on profile shape ($\Delta\chi^2_{\rm NFW-Burk} = -7.5\text{ to }-12.2$, $f_{\rm pref,Burk} = 3\text{--}12\%$ vs. SPARC $+6.4$ and $59\%$) and yield the wrong sign for $\Delta_{\rm LSB-HSB}\log(r_c/R_D)$ ($-0.18$ in `M1a` vs. SPARC $+0.07$).
   - **Uncoupled-core null (`M6`) isolates the genuine fixed-mass size coupling:** Cored halos drawn from $M_{200}$ alone (zero direct $R_D$ coupling) under full observer $(D, i, \Upsilon_d)$ nuisances recover $r = 0.533 \pm 0.065$, $b = 0.62 \pm 0.09$ purely from mass scaling, radial windowing, and shared distance errors, with artifact floors of $r_{\rm part}(V_{\rm flat}) = +0.230$, $r_{\rm part}(V_{\rm flat}, M_*) = +0.125$, and $r_{\rm part}(V_{\rm flat}, M_*, R_{\rm last}) = +0.048$ — confirming that SPARC's $r_{\rm part}(V_{\rm flat}, M_*) = +0.272\text{--}+0.364$ contains a genuine $\Delta r_{\rm part} \approx +0.15\text{--}+0.24$ dark–luminous size coupling beyond mass scaling and observational nuisances.
   - **Feedback-cored $\Lambda$CDM reproduces the global relation, dwarf regime, AND LSB regime — leaving massive spirals ($\log M_* \ge 10.0$) as the primary residual tension:**
     - Scattered feedback-cored `coreNFW` (`M4b`: $r_c = \eta R_{\rm eff}$ with $\sigma_{\log\eta} = 0.25\,$dex + high-mass SN quenching) simultaneously matches SPARC's Burkert slope ($0.77 \pm 0.04$ vs. $0.69\text{--}0.73$), correlation ($0.767 \pm 0.028$ vs. $0.66\text{--}0.72$), scatter ($0.234 \pm 0.014$ vs. $0.233\text{--}0.291\,$dex), fixed-$(V_{\rm flat}, M_*)$ partial $r$ ($+0.335$ vs. $+0.272\text{--}+0.364$; $+0.212$ vs. $+0.140\text{--}+0.258$ at fixed $V_{\rm flat}, M_*, R_{\rm last}$), global core preference ($52.1\%$, $\Delta\chi^2=+4.90$ vs. $58.8\%$, $+6.38$), and **LSB disks** ($r_{\rm LSB} = 0.803, b_{\rm LSB} = 0.62, f_{\rm pref,LSB} = 70.3\%$ vs. SPARC $0.751, 0.64, 51.5\%$). `DC14` with $\Lambda$CDM halo spin–concentration coupling (`M3c`, $\rho = -0.35$) matches overall core preference ($54.1\%$, $\Delta\chi^2=+5.55$), the Burkert-vs-pISO asymmetry ($r_{\rm pISO}=0.393$ vs. SPARC $0.370\text{--}0.395$), fixed-$(V_{\rm flat}, M_*)$ partial $r$ ($+0.257$; $+0.145$ at fixed $V_{\rm flat}, M_*, R_{\rm last}$), and the positive LSB–HSB ratio offset ($+0.047$ vs. SPARC $+0.069$).
     - Direct analysis of the 54 **FIRE-2** cosmological hydrodynamical halos (Lazar et al. 2020 Tables E1–E2, C1) confirms an intrinsic feedback-driven $r_c$–$r_{1/2}$ correlation ($N=37$ resolved cores: $r = +0.836$, $p = 1.3\times 10^{-10}$, $\mathrm{med}\,r_c/r_{1/2} = 0.50$, peaking at $0.66$ in bright dwarfs and falling to $0.45$ in contracted MW halos); forward-modeled FIRE-2 `core-Einasto` mocks (`M5`) match SPARC's global correlation ($0.723$ vs. $0.721$), slope ($0.68$ vs. $0.69$), scatter ($0.240\,$dex), and LSBs ($f_{\rm pref,LSB} = 55.6\%$ vs. $51.5\%$).
     - **Specific residual tension in massive spirals ($\log M_* \ge 10.0$, $N=51$):** Contrary to the premise that LSBs pose the hardest challenge, SPARC LSBs sit squarely inside the peak SN-feedback mass window ($M_* \sim 10^{8}\text{--}10^{9.7}\,M_\odot$) and are readily matched by all feedback-cored $\Lambda$CDM models. Instead, the residual tension lies in **massive spirals ($\log M_* \ge 10.0$)**: in an apples-to-apples comparison over $\Lambda$CDM NFW (`NFW_LCDM`), **$51.0\%$ (`spsY`) / $51.9\%$ (`fixY`)** of massive SPARC spirals prefer Burkert by $\Delta\chi^2 > 4$ ($49.0\%$ over $\Lambda$CDM DC14) — exceeding SN-quenched `coreNFW` (`M4b`: $24.1\%$ over `NFW_LCDM`) and contracted FIRE-2 (`M5`: $26.8\%$ over `NFW_LCDM`), and approached only when cores persist at high mass (`M4c`: $43.6\%$). Separately, releasing the Moster+2013 SHMR prior (`NFW_Flat`) drops SPARC's massive-spiral median $\Delta\chi^2_{\rm NFW-Burk}$ from $+4.52 \to +1.22$ (with $25.5\%$ preferring `NFW_Flat`), yet **$41.2\%$** still prefer Burkert over `NFW_Flat` by $\Delta\chi^2 > 4$ — pointing either to high-mass core persistence (AGN/bar/progenitor feedback) or to unmodeled bulge/$\Upsilon_d$/non-circular-motion systematics.

---

## 2. Data, Models, and Statistical Methods

### 2.1 Public Datasets (Bundled Offline in `submission/PC-002784/data/`)

1. **SPARC Database (Lelli, McGaugh & Schombert 2016):** `SPARC_Lelli2016c.mrt` (175 disk galaxies with Spitzer $[3.6]\,\mu\mathrm{m}$ photometry: $D, e_D, f_D, i, e_i, L_{[3.6]}, R_{\rm eff}, R_{\rm disk}, \Sigma_{\rm disk}, M_{\rm HI}, V_{\rm flat}, Q$) and `MassModels_Lelli2016c.mrt` (3,391 rotation-curve points with $R, V_{\rm obs}, \delta V_{\rm obs}, V_{\rm gas}, V_{\rm disk}, V_{\rm bul}$). We define the **primary clean sample** as $Q \le 2$, $i \ge 30^\circ$, and $N_{\rm pts} \ge 6$ ($N = 147$ galaxies), and track sensitivity across All-175, $Q=1$ only ($N=93$), high-precision distances (`f_D` $\in \{2,3,4,5\}$: TRGB, Cepheids, UMa cluster, SNe; $N=68$, median $\sigma_{\log D} = 0.039\,$dex), Hubble-flow distances (`f_D` $=1$; $N=79$, median $\sigma_{\log D} = 0.109\,$dex), Parodi's $T \ge 8$ subset ($N=79$), spirals $T \le 7$ ($N=90$), and well-constrained interior-core subsets ($e_{\log r_c} < 0.25$ or $<0.15\,$dex and $r_c < R_{\rm last}$). Central surface brightness follows Parodi (2018/2021) Eq. (4) with $M_{\odot,[3.6]} = 3.24$: $\mu_{0,[3.6]} = 24.812 - 2.5\log_{10}(\Sigma_{\rm disk}/[L_\odot\,\mathrm{pc}^{-2}])$, with HSB/LSB split at $\mu_{0,[3.6]} = 19.63\,$mag arcsec$^{-2}$ (also cross-checked at the sample median $\Sigma_{\rm disk}$).
2. **Li et al. (2020) Comprehensive SPARC Halo Catalog:** `parameter_{Burkert,pISO,NFW_Flat,NFW_LCDM,DC14_Flat,DC14_LCDM,coreNFW_Flat,coreNFW_LCDM,Lucky13_Flat,Lucky13_LCDM}.mrt` (all 175 galaxies, `emcee` MCMC fits with free $D, i, \Upsilon_d, \Upsilon_b$).
3. **Donato, Gentile & Salucci (2004) Table 1:** `donato2004_table1.csv` (all 25 galaxies; exact reproduction of Eq. 9: $b = 1.058 \pm 0.107$, $a = 0.327$, $r = 0.899$, $\mathrm{rms} = 0.156\,$dex vs. published $1.05 \pm 0.11$, $0.33 \pm 0.04$, $r = 0.90$, $\mathrm{rms} = 0.16\,$dex; $14/25$ match SPARC).
4. **Parodi (2018/2021) Table B.2:** `parodi2021_tableB2.csv` (all 79 SPARC $T \ge 8$ galaxies; reproduces published $r_{0,\rm pISO}/r_{0,\rm Burk} = 0.558$ slope and median $r_{0,\rm Burk}/R_D = 2.02$).
5. **Lazar et al. (2020) FIRE-2 Simulation Catalog:** `fire2_lazar2020_tables.csv` (all 54 FIRE-2 zoom-in halos from Tables E1, E2, and C1 spanning $M_* = 3.7\times 10^4$ to $1.3\times 10^{11}\,M_\odot$, with $M_{\rm halo}, r_{\rm vir}, V_{\rm max}, M_*, r_{1/2}, r_{\rm conv}, \tilde{\rho}_s, \tilde{r}_s, r_{c,\rm cEin}$, and baryonic-contracted MW core radii $r_{c,\rm BC}$).

### 2.2 Halo Circular-Velocity Profiles & Fitting Engine (`halo_models.py`, `fit_sparc.py`)

With $G = 4.3009172706\times 10^{-6}\,\mathrm{kpc}\,M_\odot^{-1}\,(\mathrm{km\,s^{-1}})^2$ and $H_0 = 73\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$, total circular velocity is
$$V_{\rm tot}^2(r) = V_{\rm DM}^2(r) + V_{\rm gas}|V_{\rm gas}| + \Upsilon_{\rm disk} V_{\rm disk}|V_{\rm disk}| + \Upsilon_{\rm bul} V_{\rm bul}|V_{\rm bul}|,$$
preserving the sign of $V_{\rm gas}$ across the 361 SPARC radii with central HI depressions. All halo profiles implemented in `halo_models.py` are:
- **Burkert (1995):** $\rho(r) = \rho_0[(1+r/r_c)(1+(r/r_c)^2)]^{-1}$, $M(r) = 2\pi\rho_0 r_c^3[\frac{1}{2}\ln(1+x^2)+\ln(1+x)-\arctan x]$ ($x=r/r_c$).
- **Pseudo-isothermal (pISO):** $\rho(r) = \rho_0[1+(r/r_c)^2]^{-1}$, $V^2(r) = 4\pi G\rho_0 r_c^2[1 - \arctan(x)/x]$.
- **NFW (1996):** $V^2(r) = V_{200}^2 (c_{200}/x)[\ln(1+x)-x/(1+x)]/[\ln(1+c_{200})-c_{200}/(1+c_{200})]$ ($x=r/r_s$, $r_s=r_{200}/c_{200}$).
- **NFW + Adiabatic Contraction (Gnedin et al. 2004):** Solves $r_i M_{\rm NFW}(\bar{r}_i) = r_f[M_{\rm bar}(\bar{r}_f)+(1-f_b)M_{\rm NFW}(\bar{r}_i)]$ with $\bar{r}/r_{200} = 0.85(r/r_{200})^{0.80}$ at each radius.
- **DC14 (Di Cintio et al. 2014b):** Double power-law $(\alpha,\beta,\gamma)$ profile with slopes and $c_{-2,\rm DC14}/c_{\rm NFW} = 1 + 3\times 10^{-5}\exp[3.4(X+4.5)]$ determined by $X = \log_{10}(M_*/M_{200})$ for $-4.1 \le X \le -1.3$ (reverting to NFW for $X < -4.1$), integrated via split-domain 32-point Gauss-Legendre quadrature (exact to $<10^{-12}$ including $\beta < 3$ regimes; verified against Li+2020 `Chi2_red` to $0.01$ on benchmark galaxies including DDO 154, NGC 3198, IC 2574, UGC 05721).
- **coreNFW (Read et al. 2016):** $V_{\rm coreNFW}^2(r) = V_{\rm NFW}^2(r)\tanh^n(r/r_c)$, with $n = \tanh(0.04\,t_{\rm SF}/t_{\rm dyn})$ ($t_{\rm SF}=14\,$Gyr) or $n=1$ (full core).
- **FIRE-2 `core-Einasto` (Lazar et al. 2020):** $\rho(r) = \tilde{\rho}_s\exp\{-\frac{2}{\alpha_\epsilon}[((r+r_c)/\tilde{r}_s)^{\alpha_\epsilon}-1]\}$ ($\alpha_\epsilon=0.16$) with exact incomplete-gamma enclosed mass (Eq. B5) and $(r_c, \tilde{r}_s/r_{-2}, c_{\rm F2}/c_{\rm DM})$ calibrated to $M_*/M_{200}$ (Tables 1–3).

For every SPARC galaxy ($N=175$), `fit_sparc.py` performs a **global profile-likelihood scan** over $\log_{10}(r_c/\mathrm{kpc}) \in [-1.5, 2.0]$ (71 points, profiling out $\log\rho_0$ and $\Upsilon$) followed by continuous `L-BFGS-B` refinement and exact $\Delta\mathcal{L}=1$ asymmetric error bars $(e_{\log r_c}^-, e_{\log r_c}^+)$ plus boundary/window flags (`hit_lo`, `hit_hi`, `rc > R_last`, `rc < R_min`). We run **five fitting prescriptions** for both Burkert and pISO: (i) `fixY` (fixed $D, i$, $\Upsilon_d=0.5, \Upsilon_b=0.7$), (ii) `sps` (fixed $D, i$, SPS lognormal prior $\log\Upsilon_d \sim \mathcal{N}(\log 0.5, 0.1^2)$ — **primary fiducial**), (iii) `freeY` (flat $\Upsilon_d \in [0.1, 1.5]$), (iv) `maxD` (maximum non-overshooting disk within $r \le 4R_D$, capped at $\Upsilon_d \in [0.15, 1.5]$), and (v) `freeDi` (free $D, i$ under SPARC Gaussian priors + SPS $\Upsilon$). We additionally fit `NFW` (flat and $\Lambda$CDM priors), `DC14` ($\Lambda$CDM priors), and **`coreNFW` under two $r_c$ priors**: $R_D$-independent $\log_{10}(r_c/\mathrm{kpc}) \in [-1.5, 2.0]$ vs. $R_{\rm eff}$-anchored $\log_{10}(r_c/R_{\rm eff}) \in [\log_{10} 0.1, \log_{10} 3.75]$ (Mancera Piña et al. 2026 §2.1.1).

Full deterministic `emcee` MCMC validation on a 25-galaxy stratified subsample (24 walkers, 1,000 burn-in, 6,000 production steps; $N_{\rm steps}/\max\tau = 61.4$ across all 25 galaxies) confirms that our profile-likelihood $\log r_c$ agrees with MCMC posterior medians to a median difference of **$0.0028\,$dex** ($r = 0.99908$, $N=21$ interior-bound galaxies; $\mathrm{med}(\sigma_{\rm prof}/\sigma_{\rm MCMC}) = 0.884$; see Section 5 convergence table).

### 2.3 Correlated-Error Hierarchical MLE & Censored Tobit Regression (`analyze_intrinsic.py`)

Because $r_c = D\theta_c$ and $R_D = D\theta_D$ share the same galaxy distance $D$, distance error $\sigma_{\log D, i} = (e_{D,i}/D_i)/\ln 10$ induces a known positive error covariance $+\sigma_{\log D,i}^2$. Modeling $x_i^{\rm true} \sim \mathcal{N}(\mu_x, \tau_x^2)$ and $y_i^{\rm true} \mid x_i^{\rm true} \sim \mathcal{N}(\alpha + \beta x_i^{\rm true}, \sigma_{\rm int}^2)$ yields the exact marginalized bivariate Gaussian likelihood
$$\begin{pmatrix} \log R_{D,i} \\ \log r_{c,i} \end{pmatrix} \sim \mathcal{N}\!\left(\begin{pmatrix} \mu_x \\ \alpha + \beta\mu_x \end{pmatrix},\; \begin{pmatrix} \tau_x^2 + \sigma_{x,\rm phot}^2 + \sigma_{\log D,i}^2 & \beta\tau_x^2 + \sigma_{\log D,i}^2 \\ \beta\tau_x^2 + \sigma_{\log D,i}^2 & \beta^2\tau_x^2 + \sigma_{\rm int}^2 + \sigma_{y,\rm fit,i}^2 + \sigma_{\log D,i}^2 \end{pmatrix}\right),$$
giving unbiased maximum-likelihood estimates of $(\alpha_{\rm int}, \beta_{\rm int}, \sigma_{\rm int}, r_{\rm int})$ (with $r_{\rm int} = \beta_{\rm int}\tau_x / \sqrt{\beta_{\rm int}^2\tau_x^2 + \sigma_{\rm int}^2}$ and 400-draw bootstrap uncertainties) and an exact additive variance-covariance budget. To account for galaxies whose core radii fall outside the observed radial window ($r_c > R_{\rm last}$ right-censored; $r_c < R_{\rm min}$ left-censored), we also fit a left/right-censored Tobit likelihood across all $N=147$ clean galaxies. Both estimators pass synthetic ground-truth recovery tests (`verify_self_checks.py`, Section 5).

---

## 3. Part I — Intrinsicness, Artifact Decomposition, and Literature Reconciliation

### 3.1 Uniform SPARC $r_c$–$R_D$ Scaling Across Profiles, Priors, and Sample Cuts

Table 1 summarizes OLS regressions ($\log_{10} r_c = b\log_{10} R_D + a$) across fitting prescriptions and sample definitions from `results/sparc_rc_rd_matrix.csv`.

| Prescription | Subset | $N$ | Pearson $r$ | Spearman $\rho$ | Slope $b$ | Intercept $a$ | $\mathrm{rms}$ (dex) |
|---|---|---:|---:|---:|---:|---:|---:|
| **Donato+2004 (published, pISO/URC)** | **Literature $N=25$** | **25** | **+0.899** | **+0.871** | **$1.06 \pm 0.11$** | **$+0.33$** | **0.156** |
| Burkert `sps` (fixed $D,i$) | Clean ($Q\le 2,i\ge 30^\circ,N\ge 6$) | 147 | +0.441 | +0.561 | $0.60 \pm 0.10$ | $+0.55$ | 0.430 |
| Burkert `sps` (fixed $D,i$) | Well-constr ($e<0.25, r_c<R_{\rm last}$) | 129 | +0.660 | +0.670 | $0.71 \pm 0.07$ | $+0.41$ | 0.283 |
| Burkert `sps` (fixed $D,i$) | High-prec dist (`f_D` $\in\{2..5\}$) | 68 | +0.278 | +0.438 | $0.40 \pm 0.17$ | $+0.66$ | 0.489 |
| Burkert `sps` (fixed $D,i$) | Hubble-flow dist (`f_D` $=1$) | 79 | +0.638 | +0.688 | $0.87 \pm 0.12$ | $+0.38$ | 0.349 |
| Burkert `fixY` ($\Upsilon_d=0.5$, fixed $D,i$) | Well-constr ($e<0.25, r_c<R_{\rm last}$) | 131 | +0.737 | +0.734 | $0.71 \pm 0.06$ | $+0.38$ | 0.229 |
| Burkert `maxD` (max-disk, fixed $D,i$) | Well-constr ($e<0.25, r_c<R_{\rm last}$) | 103 | +0.673 | +0.659 | $0.71 \pm 0.08$ | $+0.56$ | 0.276 |
| **pISO `sps` (fixed $D,i$)** | **Clean ($N=147$)** | **147** | **+0.212** | **+0.314** | **$0.31 \pm 0.12$** | **$+0.27$** | **0.502** |
| **pISO `sps` (fixed $D,i$)** | **Well-constr ($e<0.25, r_c<R_{\rm last}$)** | **126** | **+0.370** | **+0.400** | **$0.43 \pm 0.10$** | **$+0.16$** | **0.377** |
| pISO `freeY` (flat $\Upsilon_d$, fixed $D,i$) | Well-constr ($e<0.25, r_c<R_{\rm last}$) | 120 | +0.254 | +0.297 | $0.31 \pm 0.11$ | $+0.16$ | 0.422 |
| **pISO `maxD` (max-disk, fixed $D,i$)** | **Well-constr ($e<0.25, r_c<R_{\rm last}$)** | **111** | **+0.601** | **+0.581** | **$0.73 \pm 0.09$** | **$+0.35$** | **0.337** |
| Li+2020 Burkert ($R_D$ at SPARC $D$) | Clean ($N=147$) | 147 | +0.436 | +0.539 | $0.63 \pm 0.11$ | $+0.53$ | 0.462 |
| Li+2020 Burkert ($R_D$ at $D_{\rm fit}$) | Clean ($N=147$) | 147 | +0.588 | +0.625 | $0.81 \pm 0.09$ | $+0.48$ | 0.415 |
| Li+2020 Burkert ($R_D$ at $D_{\rm fit}$) | High-prec dist (`f_D` $\in\{2..5\}$) | 68 | +0.361 | +0.481 | $0.51 \pm 0.16$ | $+0.62$ | 0.464 |
| **Li+2020 Burkert ($R_D$ at $D_{\rm fit}$)** | **Hubble-flow dist (`f_D` $=1$)** | **79** | **+0.785** | **+0.767** | **$1.10 \pm 0.10$** | **$+0.30$** | **0.326** |
| Li+2020 pISO ($R_D$ at $D_{\rm fit}$) | High-prec dist (`f_D` $\in\{2..5\}$) | 68 | +0.189 | +0.212 | $0.25 \pm 0.16$ | $+0.32$ | 0.451 |
| **Li+2020 pISO ($R_D$ at $D_{\rm fit}$)** | **Hubble-flow dist (`f_D` $=1$)** | **79** | **+0.606** | **+0.611** | **$0.89 \pm 0.13$** | **$+0.03$** | **0.398** |
| `coreNFW` ($R_D$-independent $\log r_c$) | Clean ($N=147$, post. med) | 147 | +0.280 | +0.280 | $0.55 \pm 0.16$ | $+0.08$ | 0.669 |
| `coreNFW` ($r_c = \eta R_{\rm eff}$ prior) | Clean ($N=147$, post. med) | 147 | +0.468 | +0.413 | $0.59 \pm 0.09$ | $+0.11$ | 0.396 |
| **`coreNFW` ($R_D$-independent $\log r_c$)** | **Weakly constr ($e_{\rm free}>0.35$)** | **59** | **+0.440** | **+0.476** | **$0.73 \pm 0.20$** | **$-0.52$** | **0.546** |
| **`coreNFW` ($r_c = \eta R_{\rm eff}$ prior)** | **Weakly constr ($e_{\rm free}>0.35$)** | **59** | **+0.764** | **+0.709** | **$0.88 \pm 0.10$** | **$-0.28$** | **0.274** |

Three structural findings immediately stand out from Table 1:
1. **Profile dependence (Burkert vs. pISO):** Under identical SPS priors, pISO yields a systematically shallower slope ($b = 0.43$ vs. $0.71$), weaker correlation ($r = 0.370$ vs. $0.660$), and larger scatter ($\mathrm{rms} = 0.377$ vs. $0.283\,$dex) than Burkert. Physically, Burkert's $\rho \propto r^{-3}$ outer profile locks $r_c$ to the outer rotation-curve turnover/scale radius, whereas pISO's asymptotically flat $\rho \propto r^{-2}$ profile decouples $r_c$ from outer halo mass and pushes massive declining spirals toward tiny unresolved cores ($19$ left-censored $r_c < R_{\rm min}$ galaxies in pISO vs. $4$ in Burkert).
2. **Maximum-disk inflation in pISO:** Switching pISO from SPS $\Upsilon_d$ to maximum-disk (`pISO_maxD`) forces the disk to absorb the inner velocity peak at $2.2\,R_D$, pushing the halo core radius outward to $\sim 2.2\,R_D$ and inflating well-constrained pISO parameters from $r = 0.370, b = 0.43, a = +0.16$ to $r = 0.601, b = 0.73 \pm 0.09, a = +0.35$ (reproducing Donato+2004's $+0.33$ intercept!).
3. **Free-distance MCMC drift & `coreNFW` prior anchoring:** In Li+2020's Hubble-flow subsample ($N=79$), evaluating $R_D$ at the MCMC-fitted distance $D_{\rm fit}$ inflates Burkert slope from $0.86 \to 1.10$ ($r = 0.540 \to 0.785$) and pISO slope from $0.69 \to 0.89$ ($r = 0.458 \to 0.606$), whereas in high-precision distances (`f_D` $\in\{2..5\}$) $D_{\rm fit} \approx D_{\rm SPARC}$ and the slopes stay flat ($0.51 \pm 0.16$ for Burkert, $0.25 \pm 0.16$ for pISO). Independently, parametrizing `coreNFW` via $r_c = \eta R_{\rm eff}$ with $\eta \in [0.1, 3.75]$ (Mancera Piña et al. 2026) shrinks posterior-median scatter by $41\%$ globally ($0.669 \to 0.396\,$dex) and halves scatter while inflating $r = +0.440 \to +0.764$ on the $59$ weakly constrained galaxies, quantitatively verifying the parametrization warning in Mancera Piña et al. (2026) §3.1.

### 3.2 Exact Audit of the Donato+2004 14-Galaxy Overlap & Parodi (2021) Reconciliation

On the **$14/25$ Donato et al. (2004) galaxies present in SPARC** (`results/donato_overlap14.csv`: UGC 05721, UGC 08490, F568-V1, NGC 3992, UGC 04325, F571-8, F583-1, NGC 3109, IC 2574, NGC 5585, NGC 2403, NGC 2976, ESO 116-G012, ESO 079-G014), the correlation degrades step-by-step from Donato+2004's compilation to uniform SPARC modeling:
- Donato+2004 original ($R_C^{\rm D04}$ vs. $R_D^{\rm D04}$, $N=14$): $r = +0.937$, $b = 1.19 \pm 0.13$, $a = +0.25$, $\mathrm{rms} = 0.134\,$dex.
- Replacing optical $R_D^{\rm D04}$ with Spitzer $[3.6]\,\mu\mathrm{m}$ $R_D^{\rm SPARC}$ alone: $r = +0.824$, $b = 1.04 \pm 0.21$, $\mathrm{rms} = 0.218\,$dex ($+63\%$ scatter jump).
- Replacing Donato+2004's heterogeneous literature $R_C$ with uniform SPARC pISO (`sps`, fixed $D$): **$r = +0.604$, $b = 0.76 \pm 0.29$, $a = +0.11$, $\mathrm{rms} = 0.305\,$dex** (Li+2020 pISO: $r = +0.533$, $b = 0.65 \pm 0.30$, $\mathrm{rms} = 0.314\,$dex). Dramatic individual shifts occur in massive/LSB systems where Donato+2004 adopted maximum-disk fits — e.g., **NGC 3992** ($R_C^{\rm D04} = 23.2\,$kpc vs. Li+2020 pISO $1.41\,$kpc, our pISO `sps` $1.28\,$kpc) and **F568-V1** ($14.5\,$kpc vs. Li+2020 pISO $1.42\,$kpc, our pISO `sps` $1.42\,$kpc).
- Uniform SPARC Burkert (`sps`) on the same 14 galaxies yields $r = +0.712$, $b = 0.72 \pm 0.20$, $a = +0.42$, $\mathrm{rms} = 0.216\,$dex (Li+2020 Burkert: $r = +0.583$, $b = 0.55 \pm 0.22$, $\mathrm{rms} = 0.233\,$dex).

Conversely, for **Parodi (2018/2021)** ($N=79$ SPARC $T \ge 8$ late-types/dwarfs), auditing Parodi's own published Table B.2 (`data/parodi2021_tableB2.csv`) resolves the apparent contradiction:
- In **linear** coordinates (as visually plotted in Parodi Fig. 12 right panel), Pearson $r$ is weak ($r = +0.259$, $p = 0.021$ for Burkert; $r = +0.226$, $p = 0.045$ for pISO) because **$12/79$ ($15.2\%$) of Parodi's fitted cores exceed $R_{\rm last}$** (creating extreme linear outliers such as UGC 2023 at $r_0 = 22.18\,$kpc and IC 2574 at $18.38\,$kpc) and $T \ge 8$ cuts out massive spirals ($\sigma(\log R_D) = 0.326\,$dex vs. $0.353\,$dex in full SPARC).
- In **log–log** coordinates, Parodi's own Table B.2 exhibits a highly significant correlation: **$r = +0.433$ ($p = 6.8\times 10^{-5}$), $\rho = +0.448$, $b = 0.48 \pm 0.11$, $\mathrm{rms} = 0.325\,$dex** (Burkert) and $r = +0.415$ ($p = 1.4\times 10^{-4}$, $b = 0.52 \pm 0.13$, $\mathrm{rms} = 0.374\,$dex, pISO), rising to $r = +0.490$ ($p = 2.6\times 10^{-5}$) once the 12 $r_0 > R_{\rm last}$ galaxies are excluded.

### 3.3 Correlated-Error Variance–Covariance Budget, Distance-Invariant Ratio, and Tobit Censoring

Table 2 reports the exact bivariate Kelly MLE deconvolution (`sx_phot = 0.04` dex; sensitivity in Section 5) and Tobit censored regressions from `results/intrinsic_analysis_summary.json`.

| Model & Sample | $N$ | $\beta_{\rm int}$ | $\sigma_{\rm int}$ (dex) | $r_{\rm int}$ | $f_{\mathrm{cov}, D}$ | $f_{\mathrm{var}, \rm fit}$ | $f_{\mathrm{var}, D}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Burkert `sps` — Clean no-bound** | **135** | **$0.71 \pm 0.08$** | **$0.284 \pm 0.023$** | **$+0.653 \pm 0.060$** | **8.4%** | **4.0%** | **5.0%** |
| Burkert `sps` — Clean all | 147 | $0.70 \pm 0.10$ | $0.321 \pm 0.030$ | $+0.605 \pm 0.066$ | 9.8% | 13.2% | 3.2% |
| Burkert `sps` — Well-constr ($e<0.25, r_c<R_{\rm last}$) | 129 | $0.69 \pm 0.09$ | $0.275 \pm 0.024$ | $+0.652 \pm 0.065$ | 8.6% | 3.6% | 5.3% |
| **Burkert `sps` — High-prec dist (`f_D` $\in\{2..5\}$)** | **59** | **$0.61 \pm 0.12$** | **$0.254 \pm 0.029$** | **$+0.633 \pm 0.075$** | **2.8%** | **7.0%** | **1.8%** |
| Burkert `sps` — Hubble-flow (`f_D` $=1$) | 76 | $0.82 \pm 0.12$ | $0.301 \pm 0.038$ | $+0.652 \pm 0.088$ | 12.6% | 2.5% | 6.9% |
| Burkert `sps` — Parodi $T \ge 8$ no-bound | 69 | $0.53 \pm 0.11$ | $0.238 \pm 0.026$ | $+0.578 \pm 0.096$ | 17.2% | 23.4% | 8.2% |
| Burkert `sps` — Spirals $T \le 7$ no-bound | 84 | $0.73 \pm 0.11$ | $0.308 \pm 0.033$ | $+0.556 \pm 0.091$ | 9.9% | 3.1% | 4.5% |
| **pISO `sps` — Clean no-bound** | **138** | **$0.41 \pm 0.13$** | **$0.374 \pm 0.039$** | **$+0.351 \pm 0.118$** | **14.1%** | **10.9%** | **4.2%** |
| pISO `sps` — High-prec dist (`f_D` $\in\{2..5\}$) | 60 | $0.41 \pm 0.14$ | $0.280 \pm 0.040$ | $+0.448 \pm 0.138$ | 4.6% | 19.2% | 1.5% |
| pISO `sps` — Spirals $T \le 7$ no-bound | 86 | $0.29 \pm 0.24$ | $0.431 \pm 0.051$ | $+0.187 \pm 0.162$ | 21.3% | 9.3% | 3.0% |
| Burkert `fixY` — Clean no-bound | 136 | $0.68 \pm 0.06$ | $0.223 \pm 0.015$ | $+0.722 \pm 0.044$ | 9.0% | 3.7% | 6.8% |
| Burkert `maxD` — Clean no-bound | 115 | $0.71 \pm 0.07$ | $0.282 \pm 0.021$ | $+0.654 \pm 0.049$ | 8.5% | 7.3% | 5.0% |
| *Tobit censored $[R_{\rm min}, R_{\rm last}]$ — Burkert `sps`* | *147 (126u/17r/4l)* | *$0.719 \pm 0.083$* | *$0.324 \pm 0.026$* | *—* | *—* | *—* | *—* |
| *Tobit censored $[R_{\rm min}, R_{\rm last}]$ — pISO `sps`* | *147 (118u/10r/19l)* | *$0.469 \pm 0.114$* | *$0.387 \pm 0.033$* | *—* | *—* | *—* | *—* |

- **Distance-error covariance** accounts for **$8.4\%$** of $\mathrm{Cov}(\log r_c, \log R_D)$ in Burkert (`sps`, $12.6\%$ in Hubble-flow, $2.8\%$ in high-precision distances) and **$14.1\%$** in pISO (`sps`, $21.3\%$ in spirals).
- **Distance-invariant angular ratio test:** $\log_{10}(r_c/R_D) = \log_{10}(\theta_c/\theta_D)$ is strictly independent of $D$. In Burkert `sps` ($N=135$), $\mathrm{med}\log_{10}(r_c/R_D) = +0.329$ ($r_c \approx 2.13 R_D$) with $\mathrm{std} = 0.306\,$dex ($\mathrm{IQR} = 0.399\,$dex) — nearly double Donato+2004's $0.16\,$dex scatter — and **anticorrelates** with $\log_{10} R_D$ ($r = -0.308$, $p = 2.7\times 10^{-4}$, slope $-0.269 \pm 0.072$), directly confirming sub-linear scaling ($\beta < 1$). In pISO `sps` ($N=138$), $\mathrm{med}\log_{10}(r_c/R_D) = -0.029$ ($\mathrm{std} = 0.444\,$dex) strongly anticorrelates with both $\log_{10} R_D$ ($r = -0.442$, $p = 5.7\times 10^{-8}$, slope $-0.56 \pm 0.10$) and $\log_{10} M_*$ ($r = -0.338$, $p = 5.0\times 10^{-5}$).
- **Censoring invariance:** Full-sample Tobit censored regression over all $N=147$ galaxies (explicitly treating $r_c > R_{\rm last}$ as right-censored and $r_c < R_{\rm min}$ as left-censored) matches the Kelly MLE within $<0.5\sigma$ ($\beta = 0.719 \pm 0.083, \sigma_{\rm int}=0.324\,$dex for Burkert; $\beta = 0.469 \pm 0.114, \sigma_{\rm int}=0.387\,$dex for pISO).

### 3.4 Partial Correlations & Structural Stratification

Table 3 gives partial correlations of $\log_{10} r_c$ vs. $\log_{10} R_D$ (2,000-draw bootstrap 95% CIs) controlling for global mass/velocity and radial-window covariates (`Clean_noBnd_Vflat`).

| Conditioning Set $Z$ | Burkert `sps` ($N=115$) $r_{\rm part}$ [95% CI] | $p$-value | $b_x$ | Burkert `fixY` ($N=116$) $r_{\rm part}$ | pISO `sps` ($N=117$) $r_{\rm part}$ |
|---|---:|---:|---:|---:|---:|
| None (raw) | $+0.613$ | $3.3\times 10^{-13}$ | $0.71 \pm 0.09$ | $+0.672$ | $+0.348$ |
| Fixed $\log D$ | $+0.481$ [$+0.34, +0.61$] | $5.4\times 10^{-8}$ | $0.69 \pm 0.12$ | $+0.513$ | $+0.261$ |
| Fixed $\log V_{\rm flat}$ | $+0.288$ [$+0.11, +0.45$] | $1.8\times 10^{-3}$ | $0.40 \pm 0.12$ | $+0.433$ | $+0.219$ |
| Fixed $\log M_*$ | $+0.262$ [$+0.09, +0.43$] | $4.8\times 10^{-3}$ | $0.39 \pm 0.13$ | $+0.372$ | $+0.212$ |
| **Fixed $(\log V_{\rm flat}, \log M_*)$** | **$+0.272$ [$+0.11, +0.43$]** | **$3.3\times 10^{-3}$** | **$0.41 \pm 0.12$** | **$+0.364$** | **$+0.214$** |
| Fixed $\log M_{\rm bar}$ | $+0.181$ [$+0.02, +0.35$] | $5.3\times 10^{-2}$ | $0.27 \pm 0.13$ | $+0.296$ | $+0.180$ |
| Fixed $(\log V_{\rm flat}, \log M_{\rm bar})$ | $+0.162$ [$-0.01, +0.33$] | $8.3\times 10^{-2}$ | $0.25 \pm 0.13$ | $+0.241$ | $+0.169$ |
| Fixed $\log R_{\rm last}$ | $+0.132$ [$-0.04, +0.31$] | $1.59\times 10^{-1}$ | $0.16 \pm 0.11$ | $+0.276$ | $+0.158$ |
| Fixed $(\log V_{\rm flat}, \log M_*, \log R_{\rm last})$ | $+0.140$ [$-0.03, +0.32$] | $1.36\times 10^{-1}$ | $0.19 \pm 0.12$ | $+0.258$ | $+0.169$ |

Stratifying SPARC (`Burkert_sps`, $N=135$, `results/sparc_stratified_analysis.csv`) by stellar mass and surface brightness reveals:
- **Low-mass dwarfs ($\log M_* < 8.5$, $N=26$):** $r = +0.528$, $b = 0.49$, $\mathrm{rms} = 0.235\,$dex; $65.4\%$ prefer Burkert over $\Lambda$CDM NFW ($\Delta\chi^2 > 4$, med $\Delta\chi^2 = +8.41$), dropping to **$15.4\%$** over $\Lambda$CDM DC14 ($\mathrm{med}\,\chi^2_\nu$: Burkert $0.35$, DC14 $0.80$, NFW $1.91$).
- **Intermediate peak-feedback ($8.5 \le \log M_* < 10.0$, $N=58$):** $r = +0.558$, $b = 0.67$, $\mathrm{rms} = 0.222\,$dex; $56.9\%$ prefer Burkert over $\Lambda$CDM NFW ($\mathrm{med}\,\Delta\chi^2 = +7.03$), dropping to $25.9\%$ over DC14 ($\mathrm{med}\,\chi^2_\nu$: Burkert $0.51$, DC14 $0.78$, NFW $1.56$).
- **Massive spirals ($\log M_* \ge 10.0$, $N=51$):** Correlation weakens to **$r = +0.345$**, $b = 0.56$, and scatter inflates to **$\mathrm{rms} = 0.349\,$dex**; $51.0\%$ prefer Burkert over $\Lambda$CDM NFW ($\mathrm{med}\,\Delta\chi^2 = +4.52$) and $49.0\%$ over $\Lambda$CDM DC14 ($\mathrm{med}\,\chi^2_\nu$: Burkert $1.59$, DC14 $2.27$, NFW $2.52$). Crucially, removing the Moster+2013 SHMR prior (`NFW_Flat`) cuts median $\Delta\chi^2$ from $+4.52 \to +1.22$ (with $25.5\%$ preferring `NFW_Flat` over Burkert by $>4$), yet **$41.2\%$** still prefer Burkert over `NFW_Flat` by $\Delta\chi^2 > 4$.
- **LSB ($\mu_{0,[3.6]} \ge 19.63$, $N=33$) vs. HSB ($\mu_{0,[3.6]} < 19.63$, $N=102$):** LSBs exhibit a **tighter** Burkert correlation ($r = +0.733, b = 0.64, \mathrm{rms} = 0.233\,$dex) than HSBs ($r = +0.623, b = 0.75, \mathrm{rms} = 0.306\,$dex), with $54.5\%$ preferring Burkert over $\Lambda$CDM NFW ($\mathrm{med}\,\Delta\chi^2 = +4.44$), dropping to just **$15.2\%$** over $\Lambda$CDM DC14 ($\mathrm{med}\,\chi^2_\nu$: Burkert $0.48$, DC14 $1.06$, NFW $2.00$).

---

## 4. Part II — Physical Origin: Mock-Injection/Recovery & FIRE-2 Hydrodynamical Halos

### 4.1 Forward-Modeled Mock Universes on Exact SPARC Radial Grids (`mock_injection.py`)

Using the exact SPARC baryonic profiles ($V_{\rm disk}, V_{\rm bul}, V_{\rm gas}$), radial sampling grids $\{R_i\}$, and velocity uncertainties $\{\delta V_i\}$ of all $N = 147$ clean galaxies, we inject 20 distinct dark-matter universes ($N_{\rm MC} = 100$ realizations each; $50$ for Gnedin+2004 adiabatic contraction) with cosmological SHMR scatter ($\sigma_{\log M_{200}} = 0.15\,$dex, Moster+2013; Behroozi+2019 & $V_{\rm flat}$-matched sensitivity) and $c_{200}(M_{200})$ scatter ($\sigma_{\log c} = 0.11\,$dex, Dutton & Macciò 2014), both without and with full SPARC observer nuisance perturbations: intrinsic M/L scatter ($\delta\log\Upsilon_d \sim \mathcal{N}(0, 0.1^2)$) plus observer distance and inclination errors ($D_{\rm obs} = f_{D,\rm obs} D_{\rm true}$, $i_{\rm obs} = i_{\rm true} + \delta i$) propagated self-consistently into $(r_{\rm obs} = f_{D,\rm obs} r_{\rm true},\; R_{D,\rm obs} = f_{D,\rm obs} R_D,\; R_{\rm last,obs} = f_{D,\rm obs} R_{\rm last},\; M_{*,\rm obs} = f_{D,\rm obs}^2 M_*,\; V_{\rm bar,obs}^2 = f_{D,\rm obs} V_{\rm bar,fid}^2,\; V_{\rm flat,obs} = f_{I,\rm obs} V_{\rm flat})$ so that shared-distance covariance $\mathrm{Cov}(\log R_{D,\rm obs}, \log r_{c,\rm fit}) = +\sigma_{\log D}^2$ is faithfully generated. Every mock galaxy is passed through the **identical** Burkert, pISO, and $\Lambda$CDM-NFW fitting pipeline as the apples-to-apples real SPARC benchmark (`REAL_SPARC_benchmark`, fixed $\Upsilon_d=0.5$, `results/mock_injection_summary.csv`).

Table 4 presents the head-to-head comparison across 12 orthogonal diagnostics for 17 representative models (medians across $N_{\rm MC}$ realizations; $1\sigma$ realization spreads are $\pm 0.01\text{--}0.06$ in $r$ and $\pm 0.01\text{--}0.09$ in slope; all 20 models including the 3 no-nuisance baselines `M1a_NFW_SHMR`, `M3a_DC14_SHMR`, and `M6_UncoupledCore_Null` are tabulated in `results/mock_injection_summary.csv`).

| Universe / Model | $r_{\rm Burk}$ | $b_{\rm Burk}$ | $\mathrm{rms}_{\rm B}$ | $r_{\rm pISO}$ | $r\mid V_{\rm f}$ | $r\mid V_{\rm f},M_*$ | $\mathrm{med}\log\frac{r_c}{R_D}$ | $\Delta_{\rm LSB-HSB}$ | $r_{\rm hiM}$ | $r_{\rm LSB}$ | $\Delta\chi^2_{\rm N-B}$ | $f_{\rm B}$ (all / lo / int / hi / LSB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **REAL SPARC (1:1 `fixY`)** | **0.721** | **0.69** | **0.233** | **0.395** | **+0.433** | **+0.364** | **+0.275** | **+0.069** | **0.496** | **0.751** | **+6.38** | **59% (65 / 62 / 52 / 52)** |
| *REAL SPARC (`spsY` ref.)* | *0.661* | *0.73* | *0.291* | *0.370* | *+0.288* | *+0.272* | *+0.329* | *+0.008* | *0.345* | *0.733* | *+6.51* | *56% (65 / 57 / 51 / 55)* |
| `M1e` NFW NoNoise Limit | 0.788 | 0.89 | 0.245 | 0.773 | +0.301 | +0.203 | +0.206 | $-0.206$ | 0.608 | 0.862 | **$-11.25$** | **0% (0 / 0 / 0 / 0)** |
| `M1a` NFW SHMR + nuis | 0.764 | 0.91 | 0.282 | 0.706 | +0.413 | +0.202 | +0.191 | $-0.176$ | 0.560 | 0.827 | **$-9.18$** | **11% (3 / 9 / 16 / 8)** |
| `M1b` NFW Spin ($\rho=-0.35$) | 0.780 | 0.94 | 0.272 | 0.733 | +0.462 | +0.260 | +0.194 | $-0.162$ | 0.572 | 0.828 | **$-9.11$** | **11% (3 / 8 / 19 / 8)** |
| `M1c` NFW $V_{\rm flat}$-matched | 0.751 | 0.83 | 0.257 | 0.697 | +0.150 | +0.117 | +0.178 | $-0.217$ | 0.479 | 0.805 | **$-7.51$** | **10% (23 / 10 / 4 / 22)** |
| `M1d` NFW Behroozi+19 | 0.781 | 0.83 | 0.236 | 0.757 | +0.298 | +0.204 | +0.220 | $-0.169$ | 0.585 | 0.838 | **$-11.30$** | **3% (3 / 3 / 2 / 3)** |
| `M2` NFW + Adiab. Contr. | 0.770 | 0.81 | 0.241 | 0.635 | +0.483 | +0.360 | **+0.064** | $-0.043$ | 0.584 | 0.798 | **$-12.20$** | **12% (12 / 11 / 11 / 14)** |
| `M3a` DC14 SHMR + nuis | 0.552 | 0.63 | 0.332 | 0.387 | +0.295 | +0.211 | +0.330 | +0.016 | 0.568 | 0.564 | **+6.03** | **55% (86 / 57 / 36 / 75)** |
| `M3b` DC14 $V_{\rm flat}$-matched | 0.305 | 0.36 | 0.390 | $-0.111$ | $-0.197$ | +0.051 | +0.125 | +0.036 | 0.220 | 0.428 | +4.86 | 53% (89 / 60 / 25 / 69) |
| **`M3c` DC14 + Spin + nuis** | **0.568** | **0.65** | **0.322** | **0.393** | **+0.330** | **+0.257** | **+0.346** | **+0.047** | **0.547** | **0.631** | **+5.55** | **54% (90 / 55 / 32 / 78)** |
| `M4a` coreNFW (no scatter) | 0.852 | 0.81 | 0.176 | 0.842 | +0.541 | +0.450 | +0.410 | $-0.131$ | 0.670 | 0.893 | +6.48 | 58% (77 / 72 / 35 / 73) |
| **`M4b` coreNFW Scat+Quench** | **0.767** | **0.77** | **0.234** | **0.674** | **+0.515** | **+0.335** | **+0.355** | **$-0.079$** | **0.533** | **0.803** | **+4.90** | **52% (69 / 71 / 24 / 70)** |
| **`M4c` coreNFW Scat NoQnch** | **0.780** | **0.84** | **0.245** | **0.703** | **+0.511** | **+0.322** | **+0.385** | **$-0.116$** | **0.555** | **0.825** | **+8.11** | **60% (73 / 68 / 44 / 69)** |
| **`M5` FIRE-2 `core-Einasto`** | **0.723** | **0.68** | **0.240** | **0.617** | **+0.405** | **+0.218** | **+0.325** | **$-0.084$** | **0.525** | **0.777** | **+2.89** | **46% (59 / 59 / 27 / 56)** |
| `M6` UncoupledCore + nuis | 0.533 | 0.62 | 0.344 | 0.311 | **+0.230** | **+0.125** | +0.256 | $-0.094$ | 0.386 | 0.480 | **+18.90** | **80% (85 / 87 / 69 / 85)** |
| `M7a` Donato+04 ($\sigma=0.10$) | 0.936 | 1.05 | 0.136 | 0.924 | +0.864 | +0.849 | +0.554 | $-0.011$ | 0.865 | 0.936 | **+26.12** | **88% (89 / 94 / 83 / 91)** |
| `M7b` Donato+04 ($\sigma=0.10$, nuis) | 0.814 | **0.97** | 0.246 | 0.697 | **+0.710** | **+0.640** | **+0.523** | $-0.002$ | 0.506 | 0.836 | **+22.17** | **78% (89 / 89 / 60 / 88)** |
| `M7c` Donato+04 ($\sigma=0.16$, nuis) | 0.793 | **0.95** | 0.263 | 0.681 | **+0.684** | **+0.615** | **+0.501** | +0.005 | 0.489 | 0.832 | **+21.88** | **79% (90 / 90 / 61 / 90)** |

Note that shared observer distance errors boost the single-covariate $r_{\rm part}(r_c, R_D \mid V_{\rm flat})$ even in cuspy NFW (`M1a`: $+0.413$, `M1b`: $+0.462$) and uncoupled cores (`M6`: $+0.230$), whereas conditioning jointly on $(V_{\rm flat}, M_*)$ and $(V_{\rm flat}, M_*, R_{\rm last})$ (`M1a`: $+0.202 / +0.016$; `M6`: $+0.125 / +0.048$; `M3c`: $+0.257 / +0.145$; `M4b`: $+0.335 / +0.212$; `M7b/c`: $+0.615\text{--}+0.640 / +0.565\text{--}+0.591$ vs. SPARC `fixY` $+0.364 / +0.258$ and `spsY` $+0.272 / +0.140$) together with profile-shape $\Delta\chi^2_{\rm NFW-Burk}$ sharply separates the physical models.

### 4.2 Direct Analysis of the 54 FIRE-2 Cosmological Hydrodynamical Halos (`Lazar+2020`)

Direct regression of the published physical core radius $r_c$ (using Lazar et al. 2020's contracted $r_{c,\rm BC}$ for MW halos and $r_{c,\rm cEin}$ for dwarfs) against equivalent disk scale length $R_D = r_{1/2}/1.678$ across the 54 FIRE-2 halos (`results/fire2_lazar2020_analysis.csv`) shows:
- **All resolved FIRE-2 cores ($r_c > r_{\rm conv}$, $N=37$):** $r = +0.836$ ($p = 1.3\times 10^{-10}$), $\rho = +0.688$, $b = 1.36 \pm 0.15$, $\mathrm{rms} = 0.200\,$dex, $\mathrm{med}(r_c/r_{1/2}) = 0.500$ ($\mathrm{med}\,r_c/R_D = 0.839$, $\mathrm{std}\log(r_c/R_D) = 0.216\,$dex).
- **Dwarfs ($N=27$ resolved, Classical + Bright Dwarfs):** $r = +0.938$ ($p = 5.5\times 10^{-13}$), $b = 1.54 \pm 0.11$, $\mathrm{rms} = 0.139\,$dex; bright dwarfs peak at $\mathrm{med}(r_c/r_{1/2}) = 0.664$.
- **Milky Way-mass spirals ($N=10$ resolved, $M_* = 1.9\times 10^{10}\text{--}1.3\times 10^{11}\,M_\odot$):** Correlation weakens sharply to $r = +0.420$ ($p = 0.23$), $b = 0.91 \pm 0.69$, $\mathrm{rms} = 0.217\,$dex, and $\mathrm{med}(r_c/r_{1/2})$ drops to $0.454$ due to baryonic contraction.
- **Mock-observing the 54 FIRE-2 dark-matter profiles with Burkert fits** (using Lazar et al. 2020 Appendix C's baryonic-contracted $\rho_{\rm cEin,BC}$ Eq. C1 / Table C1 for the 7 `bc`-flagged MW halos and $\rho_{\rm cEin}$ for the remaining 47 halos) over SPARC-like radial grids $[r_{\rm min}, 5 r_{1/2}]$ ($M_* \ge 10^7\,M_\odot$, $N=39$) yields $r = +0.876$ ($p = 2.8\times 10^{-13}$), $b = 0.90 \pm 0.08$, $\mathrm{rms} = 0.094\,$dex, $\mathrm{med}\log(r_c^{\rm Burk}/R_D) = +0.298$ ($+0.318$ in bright dwarfs vs. $+0.215$ in MW spirals, $\mathrm{med}\,r_c^{\rm Burk} = 3.13\,$kpc) — showing directly that projecting a feedback-modified `core-Einasto` density profile onto the Burkert fitting function systematically boosts $r_c^{\rm Burk} \approx 2\,r_c^{\rm cEin}$ and reproduces SPARC's $+0.28\text{--}+0.33\,$dex normalization.

---

## 5. Convergence, Sensitivity, and Analytical Self-Checks

Every numerical discretization, Monte Carlo ensemble, and prior choice was refined at least one step beyond the baseline relied upon in Sections 3–4:

### 5.1 Numerical Convergence Tables

1. **Grid resolution on `REAL_SPARC_benchmark` (`mock_injection.py`):**
   - $N_{\rm grid} = 55$: $r = 0.72056$, $b = 0.68886$, $\mathrm{rms} = 0.23335\,$dex
   - $N_{\rm grid} = 106$ (fiducial): $r = 0.72111$, $b = 0.68916$, $\mathrm{rms} = 0.23308\,$dex
   - $N_{\rm grid} = 211$ ($+1$ step beyond fiducial): $r = 0.72135$, $b = 0.68932$, $\mathrm{rms} = 0.23297\,$dex ($\Delta \le 0.00024$).
   - Parabolic sub-grid interpolation at $N_{\rm grid}=106$ matches continuous `L-BFGS-B` across $N=136$ interior-bound galaxies with median $|\Delta\log r_c| = 0.00028\,$dex (95th pct $0.00120\,$dex).

2. **Deterministic `emcee` MCMC Chain-Length Convergence ($N=25$ stratified SPARC subsample, 24 walkers, 1,000 burn-in, `results/mcmc_validation.csv`; $\mathrm{med}\,\tau_{\log r_c} = 42.5$ interior / $47.1$ all, $\max\tau = 97.8$, $N_{\rm steps}/\max\tau = 61.4$ across all 25 galaxies):**
   - Interior-bound ($N=21$) vs. $N_{\rm steps} = 6000$:
     - $500$ vs. $6000$: $\mathrm{med}|\Delta\log r_c| = 0.0019\,$dex, $\max = 0.0113\,$dex, $\mathrm{med}|\Delta\sigma| = 0.0008\,$dex
     - $1000$ vs. $6000$: $\mathrm{med}|\Delta\log r_c| = 0.0012\,$dex, $\max = 0.0088\,$dex, $\mathrm{med}|\Delta\sigma| = 0.0006\,$dex
     - $2000$ vs. $6000$: $\mathrm{med}|\Delta\log r_c| = 0.0011\,$dex, $\max = 0.0059\,$dex, $\mathrm{med}|\Delta\sigma| = 0.0004\,$dex
     - $4000$ vs. $6000$ ($+1$ step beyond $4000$): $\mathrm{med}|\Delta\log r_c| = 0.0005\,$dex, $\max = 0.0048\,$dex, $\mathrm{med}|\Delta\sigma| = 0.0003\,$dex (all 25 including 4 `hit_hi` galaxies: $\mathrm{med}|\Delta\log r_c| = 0.0005\,$dex, $\mathrm{med}|\Delta\sigma| = 0.0003\,$dex).
   - Profile-likelihood vs. 6,000-step MCMC ($N=21$ interior-bound): $\mathrm{med}|\Delta\log r_c| = 0.0028\,$dex, $r = 0.99908$, $\mathrm{med}(\sigma_{\rm prof}/\sigma_{\rm MCMC}) = 0.884$.

3. **Mock Monte Carlo Ensemble Convergence ($N_{\rm MC} = 10 \to 25 \to 50 \to 100$, `results/mock_convergence_table.csv`):**

| Model | $N_{\rm MC}=10$ ($r$, $b$, $\mathrm{rms}$, $r\mid V,M_*$) | $N_{\rm MC}=25$ | $N_{\rm MC}=50$ (relied) | $N_{\rm MC}=100$ ($+1$ step) |
|---|---|---|---|---|
| `M1a_NFW_SHMR_nuis` | 0.764, 0.914, 0.280, +0.213 | 0.766, 0.917, 0.285, +0.205 | 0.764, 0.910, 0.282, +0.220 | 0.764, 0.907, 0.282, +0.202 |
| `M3a_DC14_SHMR_nuis` | 0.555, 0.638, 0.338, +0.185 | 0.561, 0.640, 0.334, +0.213 | 0.552, 0.641, 0.334, +0.207 | 0.552, 0.633, 0.332, +0.211 |
| `M4b_coreNFW_ScatQuench` | 0.765, 0.775, 0.235, +0.317 | 0.765, 0.778, 0.235, +0.324 | 0.765, 0.775, 0.235, +0.329 | 0.767, 0.774, 0.234, +0.335 |
| `M5_FIRE2_coreEinasto` | 0.744, 0.687, 0.229, +0.251 | 0.719, 0.680, 0.238, +0.211 | 0.721, 0.683, 0.240, +0.209 | 0.723, 0.683, 0.240, +0.218 |
| `M6_UncoupledCore_nuis` | 0.589, 0.672, 0.334, +0.135 | 0.535, 0.607, 0.346, +0.133 | 0.538, 0.613, 0.344, +0.109 | 0.533, 0.620, 0.344, +0.125 |
| `M7b_Donato04_0p10_nuis` | 0.813, 0.971, 0.240, +0.645 | 0.814, 0.966, 0.241, +0.632 | 0.817, 0.968, 0.243, +0.639 | 0.814, 0.968, 0.246, +0.640 |

All summary medians stabilize to $\le 0.005$ in $r$ and $\mathrm{rms}$ and $\le 0.01\text{--}0.02$ in slope and partial $r$ between $N_{\rm MC} = 50$ and $N_{\rm MC} = 100$.

### 5.2 Sensitivity & Analytical Self-Checks

- **Kelly MLE Photometric-Error & Distance-Covariance Sensitivity (`Burkert_sps`, $N=135$, 300-draw bootstrap):**
  - $\sigma_{\log R_D,\rm phot} = 0.02\,$dex: $\beta_{\rm int} = 0.706 \pm 0.084$, $\sigma_{\rm int} = 0.285 \pm 0.023\,$dex, $r_{\rm int} = 0.650$
  - $\sigma_{\log R_D,\rm phot} = 0.04\,$dex (fiducial): $\beta_{\rm int} = 0.713 \pm 0.085$, $\sigma_{\rm int} = 0.284 \pm 0.023\,$dex, $r_{\rm int} = 0.653$ ($\pm 0.084$ at 400 bootstrap draws in Table 2)
  - $\sigma_{\log R_D,\rm phot} = 0.08\,$dex ($+1$ step): $\beta_{\rm int} = 0.744 \pm 0.090$, $\sigma_{\rm int} = 0.280 \pm 0.023\,$dex, $r_{\rm int} = 0.667$
  - Setting $\sigma_{\log D} = 0$ (ignoring distance covariance) shifts $\beta_{\rm int} \to 0.731 \pm 0.082$ and $r_{\rm int} \to 0.665$, directly demonstrating the $+0.018$ slope and $+0.012$ $r$ inflation from uncorrected distance errors.
- **SHMR Sensitivity:** Replacing Moster+2013 (`M1a`) with Behroozi+2019 (`M1d`) shifts pure-NFW Burkert $r$ by only $+0.004$ ($0.777 \to 0.781$) and slope from $0.89 \to 0.83$.
- **All Analytical & Synthetic Self-Checks (`verify_self_checks.py`) PASS:** small-$r$ solid-body $d\ln V/d\ln r = 1.000$ (Burkert, pISO) and $0.500$ (NFW); large-$r$ pISO $V_\infty$ within $2.5\times 10^{-5}$; exact `coreNFW`($r_c=0$ or $n=0$), `DC14`($X<-4.1$, plus exact Di Cintio+2014b Eq. 6 `dc14_c200_from_nfw`), and `NFW+AC`($M_{\rm bar}=0$) reduction to NFW; exact FIRE-2 `core-Einasto` $V(r_{200})=V_{200}$ and Appendix C `cEin_BC` quadrature matching `scipy.integrate.quad` to $3.4\times 10^{-16}$; exact Li+2020 `Chi2_red` reproduction to $0.01$; exact Donato+2004 Eq. (9) and Parodi (2021) Table B.2 reproduction; unbiased synthetic recovery of correlated-error Kelly MLE (true $b=0.65,\sigma=0.25 \to 0.657\pm 0.023, 0.246\pm 0.006$) and Tobit censored MLE (true $b=0.65,\sigma=0.30 \to 0.667\pm 0.022, 0.300\pm 0.006$).

---

## 6. Exact Scope, Weakest Step, and What Remains Open

- **Exact Scope:** All quantitative conclusions apply strictly to late-type rotation-supported disk galaxies in the SPARC catalog ($N=175$ total; $N=147$ with $Q \le 2, i \ge 30^\circ, N_{\rm pts} \ge 6$, $6.78 \le \log M_*/M_\odot \le 11.39$) and to the seven parametric/hydro-calibrated dark-matter models tested (`Burkert`, `pISO`, `NFW`, `NFW+AC`, `DC14`, `coreNFW`, `FIRE-2 core-Einasto`). We do **not** extrapolate to giant ellipticals (e.g., M87), ultra-faint dwarf spheroidals ($M_* < 10^6\,M_\odot$), or non-equilibrium gas kinematics outside SPARC's 1D rotation curves.
- **Weakest Step:** Our mock-injection models represent hydrodynamical $\Lambda$CDM halos via spherical analytic profiles (`DC14`, `coreNFW`, `FIRE-2 core-Einasto`) injected onto SPARC's empirical baryonic curves rather than full 3D mock H I data-cube tilted-ring fits of cosmological hydrodynamical galaxies (which also incorporate non-circular motions, halo triaxiality, pressure-support/asymmetric-drift biases, and self-consistent AGN feedback at $M_* \ge 10^{10}\,M_\odot$). In particular, the residual $41.2\%$ preference for Burkert over flat-prior NFW in massive spirals ($\log M_* \ge 10.0$) could reflect either genuine high-mass cores (AGN/bar/progenitor feedback) or unmodeled bulge/radial-$\Upsilon_*$/non-circular-motion systematics (as highlighted in Mancera Piña et al. 2026 Appendix D).
- **What Remains Open:** (1) Full 3D H I cube mock-observations (e.g., `3D-Barolo`) of large cosmological hydrodynamical suites including AGN feedback (e.g., NIHAO-AGN, TNG50, FIRE-2/3 massive disks) to determine whether the $41\%$ Burkert preference in massive SPARC spirals ($\log M_* \ge 10.0$) is driven by AGN/bar-induced cores, absence of adiabatic contraction, or bulge/$\Upsilon_*$ mass-modeling degeneracies; and (2) extending the uniform correlated-error and censoring analysis to early-type/elliptical galaxies with independent dynamical tracers (e.g., Jeans/Schwarzschild models) to test whether the giant-elliptical extension claimed by Donato et al. (2004) survives homogeneous modeling.

---

## 7. Closest Prior Results & References (All Opened & Audited)

- **Donato, Gentile & Salucci (2004)**, MNRAS 353, L17 (`arXiv:astro-ph/0403206`): Established $\log R_C = (1.05 \pm 0.11)\log R_D + (0.33 \pm 0.04)$ ($r=0.90$, $\mathrm{rms}=0.16\,$dex) on 25 heterogeneous galaxies; we audit all 25 and the 14 SPARC overlaps directly.
- **Parodi (2018/2021)**, `arXiv:1808.06140`: Decomposed 79 SPARC $T \ge 8$ galaxies with Burkert/pISO and claimed no $r_0$–$R_d$ correlation visually from linear Fig. 12; we audit Table B.2 and reconcile it quantitatively.
- **Li, Lelli, McGaugh, Starkman & Schombert (2019)**, MNRAS 482, 5106 (`arXiv:1811.00553`) & **Li, Lelli, McGaugh & Schombert (2020)**, ApJS 247, 31 (`arXiv:2001.10538`): Published 7-profile MCMC SPARC halo fits and $r_s$–$L_{[3.6]}$ scalings, without variance-covariance decomposition of $r_c$–$R_D$, prior-anchoring tests, or mock-injection recovery against $\Lambda$CDM halo families.
- **Lazar et al. (2020)**, MNRAS 497, 2393 (`arXiv:2004.10817`): Introduced the FIRE-2 `core-Einasto` profile and tabulated 54 simulated halos; we directly quantify their $r_c$–$r_{1/2}$ relation and mock-observe them with Burkert fits on SPARC-like grids.
- **Burkert (2020)**, ApJ 904, 161 (`arXiv:2006.11111`): Analyzed $\Sigma_0 = \rho_0 r_0$ and $r_0$–$M_{\rm vir}$ against Fuzzy Dark Matter without examining $r_c$–$R_D$ intrinsicness or SPARC mock injection.
- **Bhatia, Salucci et al. (2026)**, `arXiv:2604.27320`: Extended coadded URC profiles in SPARC/PROBES to $2R_{\rm opt}$ without individual-galaxy variance-covariance decomposition or forward-modeled mock-injection testing.
- **Mancera Piña et al. (2026)**, `arXiv:2609.25220`: Analyzed 48 `3D-Barolo` gas-rich disks + 8 MW satellites with `coreNFW`, finding large scatter in $\eta = r_c/R_{\rm eff}$ and $n$ at fixed $M_*$ and warning that parametrizing $r_c = \eta R_{\rm eff}$ can create artificial correlations; our work is the first to quantitatively measure that exact prior-anchoring bias on SPARC, decompose the full distance/fitting/censoring/mass-scaling variance budget, and perform head-to-head mock-injection/recovery across collisionless NFW, adiabatic contraction, DC14, `coreNFW`, FIRE-2, uncoupled-core, and Donato-coupled universes on exact SPARC radial grids.
- Also opened & reviewed for problem framing: **Abdalla et al. (2022)** (`arXiv:2203.06142`), **CosmoVerse White Paper (2025)** (`arXiv:2504.01669`), **Salucci (2019)** (`arXiv:1811.08843`), **Karukes & Salucci (2017)** (`arXiv:1609.06903`), **Di Paolo, Salucci & Erkurt (2019)** (`arXiv:1805.07165`), and **Mancera Piña et al. (2025)** (`arXiv:2505.22727`).

---

## 8. Reproducibility & Exact CLI Command

All code and small offline input tables live in `submission/PC-002784/`:
- `data/`: `SPARC_Lelli2016c.mrt`, `MassModels_Lelli2016c.mrt`, Li+2020 `parameter_*.mrt`, `donato2004_table1.csv`, `parodi2021_tableB2.csv`, `fire2_lazar2020_tables.csv`.
- `halo_models.py`: All 7 dark-matter profiles, cosmological relations, and data loaders (incl. Li+2020 unit test).
- `verify_self_checks.py`: 11 analytical limiting-case, published-benchmark, and synthetic-recovery self-checks.
- `fit_sparc.py`: Uniform 175-galaxy multi-profile global profile-likelihood fits + 25-galaxy deterministic `emcee` validation & convergence check (~10 min, 1 thread).
- `analyze_intrinsic.py`: Donato+04/Parodi audits, prescription matrix, `coreNFW` prior-anchoring test, Kelly correlated-error MLE, Tobit censored regression, partial correlations, and mass/HSB–LSB stratification (~2.8 min, 1 thread).
- `mock_injection.py`: 20-model $\times 100$-MC forward-modeled mock-injection/recovery, grid & $N_{\rm MC}$ convergence tables, and 54-halo FIRE-2 direct + mock analysis (~9 min, 1 thread).
- `run_all.py`: Master single-command runner executing all 5 scripts in sequence.

**Full end-to-end reproduction command (deterministic seeds, 1 CPU thread, <500 MB RAM, ~22 min total; individual stages can also be run directly):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-002784/run_all.py
```
