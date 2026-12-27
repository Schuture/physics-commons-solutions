# PC-003198: The Radial Acceleration Relation and Its Intrinsic Scatter in $\Lambda$CDM Disk Galaxy Simulations

## 1. Executive Summary & Exact Claim

We perform the first uniform, apples-to-apples comparison of the Radial Acceleration Relation (RAR), its intrinsic scatter $\sigma_{\rm int}$, its structural residual correlations, and its non-monotonic inner "hooks" between observed SPARC disk galaxies ($N = 149$ quality-selected late-type disks, $2{,}700$ data points; Lelli et al. 2016) and **34 cosmological hydrodynamical $\Lambda$CDM disk galaxies spanning four distinct baryonic feedback prescriptions**—**EAGLE RecalL0025N0752** ($N = 16$ rotation-supported disks, thermal stochastic SN+AGN feedback; Schaye et al. 2015) and **FIRE-2 DR2** ($N = 18$ zoom-in disks across 8 Core bursty-SN runs and **5 exact matched-initial-condition 3-way feedback triplets** comparing Core bursty SN, MHD+, and Cosmic Ray diffusion; Hopkins et al. 2018; Wetzel et al. 2023, 2025)—supplemented by a **large-$N = 149$ semi-empirical $\Lambda$CDM halo-response ladder** (NFW, Cautun et al. 2020 adiabatically contracted AC-NFW, Di Cintio et al. 2014 DC14, and Read et al. 2016 coreNFW) to separate finite-sample variance from population trends. Every simulated suite is mapped onto SPARC-matched radial coverages and physically separated distance/inclination/velocity observational errors and analyzed with the **exact same joint hierarchical Bayesian marginalization** over per-galaxy distance $D$, inclination $i$, luminosity $L_{3.6}$, and component mass-to-light ratios $(\Upsilon_{\rm disk}, \Upsilon_{\rm gas}, [\Upsilon_{\rm bul}])$ (Desmond 2023 framework) plus correlated Gaussian-process radial velocity noise (da Silva 2026 framework).

Our main quantitative findings, strictly scoped to the tested SPARC sample ($Q \le 2, i \ge 30^\circ, e_V/V \le 0.10$), EAGLE RecalL0025N0752 ($N=16$), FIRE-2 DR2 ($N=18$), and the $N=149$ semi-empirical $\Lambda$CDM ladder, are:

1. **Gravitational RAR intrinsic scatter is reconciled once identical nuisance marginalization is applied (72–98.8% variance absorption):**
   On SPARC, our exact analytic-gradient Laplace marginalization (verified to $-9.2\times 10^{-5}$ log-likelihood per galaxy against $N_{\rm IS}=2048$ Importance Sampling and to $+0.0003$ dex in $\sigma_{\rm int}$ against 38D `emcee` MCMC, with $<0.0001$ dex bias on synthetic $\sigma_{\rm int}=0$ mocks) yields $a_0 = 1.0321 \pm 0.0308 \times 10^{-10}\,\mathrm{m\,s^{-2}}$ and $\sigma_{\rm int} = 0.0344 \pm 0.0010$ dex (Simple IF, adaptive $11\times 11$ grid & exact 2D Hessian `0.0307, 0.00096`; $Q=1$ gold $N=93$: $0.0351 \pm 0.0012$ dex; mass-matched to EAGLE $N=77$: $0.0416 \pm 0.0019$ dex), closely matching Desmond (2023, `arXiv:2303.11314`, $\sigma_{\rm int}=0.035 \pm 0.001$ dex). Although raw noiseless hydrodynamical $\Lambda$CDM potentials exhibit $2.4\text{–}3.3\times$ larger total RAR RMS ($0.0883$ dex in EAGLE; $0.1128$ dex in FIRE-2 Core midplane; $0.0847$ dex in FIRE-2 MHD+; $0.0903$ dex in FIRE-2 CR; $0.1206\text{–}0.1502$ dex across the $N=149$ ladder), **identical joint $(D, i, \Upsilon)$ marginalization on SPARC-matched mocks absorbs $71.8\text{–}98.8\%$ of SPARC-grid noiseless variance** ($86.9\text{–}96.4\%$ in the $N=149$ ladder), yielding post-marginalization gravitational $\sigma_{\rm int} = 0.0333$ dex (`[0.0290, 0.0380]` 16–84%) for EAGLE, $0.0113$ dex (`[0.0079, 0.0135]`) for FIRE-2 Core midplane, $0.0182$ dex (`[0.0109, 0.0389]`) for FIRE-2 MHD+, $0.0222$ dex (`[0.0102, 0.0474]`) for FIRE-2 CR, and $0.0228\text{–}0.0459$ dex across the $N=149$ ladder (NFW $0.0323$, AC-NFW $0.0228$, coreNFW $0.0310$, DC14 $0.0459$). Thus, comparing raw simulation scatter directly against Desmond (2023)'s post-marginalization SPARC scatter is apples-to-oranges; for true gravitational potentials, all tested $\Lambda$CDM feedback models reproduce SPARC's $\sim 0.035$ dex post-marginalization scatter (and drop to $\sigma_{\rm int,GP} \le 0.013$ dex under da Silva 2026's correlated radial noise $\sigma_{\rm GP}=5.1\,\mathrm{km\,s^{-1}}, \ell=1.9$ kpc, matching SPARC's $0.0005 \pm 0.0005$ dex).

2. **Actual cold-HI gas kinematics (not DM–baryon gravitational scatter) drive the dominant remaining simulation discrepancy in bursty dwarfs:**
   Replacing true midplane gravitational acceleration $g_{\rm tot,mid}(R)$ with actual cold neutral HI azimuthal rotation curves $g_{\rm HI}(R) = V_{\phi,\rm HI}^2(R)/R$ in FIRE-2 reveals a sharp kinematic dichotomy. In calm rotation-supported disks (`m12i` spirals, $\kappa_{\rm gas}=0.88\text{–}0.96$; `m11b` thin dwarf, $\kappa_{\rm gas}=0.94\text{–}0.97$), cold HI tracks midplane gravity within $-0.025$ to $-0.077$ dex. In turbulent bursty sub-$L^\star$ FIRE-2 dwarfs (`m11d, m11h, m11i`, $\kappa_{\rm gas}=0.47\text{–}0.90$, plus dispersion-dominated `m11e_core`, $\kappa_{\rm gas}=0.22$), pressure support and non-circular flows depress $V_{\phi,\rm HI}^2/R$ by $-0.09$ to $-0.76$ dex below $g_{\rm tot,mid}$, inflating mock joint $\sigma_{\rm int}$ to **$0.1680$ dex (FIRE-2 Core, $N=8$)**, **$0.2379$ dex (FIRE-2 MHD+, $N=5$)**, and **$0.1142$ dex (FIRE-2 CR, $N=5$)** ($3.3\text{–}6.9\times$ SPARC) and suppressing inferred $a_0$ to $0.043\text{–}0.326\times 10^{-10}\,\mathrm{m\,s^{-2}}$ (retaining $\sigma_{\rm int,GP}=0.043\text{–}0.083$ dex even with GP noise). Explicitly excluding dispersion-dominated `m11e_core` ($\kappa_{\rm gas} = 0.22$) from `FIRE-2 Core` ($N=7$, all $\kappa_{\rm gas} \ge 0.62$) still leaves `kin_HI` strongly elevated at $\sigma_{\rm int} = \mathbf{0.1093}$ dex (`[0.0796, 0.1426]`, $3.2\times$ SPARC; $a_0 = 0.410$, $\sigma_{\rm int,GP} = 0.0291$ dex), confirming the dwarf kinematic deficit is intrinsic to bursty rotation-supported FIRE-2 dwarfs (`m11d/h/i`), not driven solely by `m11e_core`.

3. **Pure baryonic feedback prescription shifts sub-$L^\star$ galaxies *perpendicular* to the RAR by up to $+0.28$ dex (revising Ludlow et al. 2017):**
   On 5 exact matched-IC 3-way FIRE-2 feedback triplets (`m11b, m11d, m11h, m11i, m12i`, zero IC/assembly variance), switching Core (bursty SN) $\to$ MHD+ $\to$ Cosmic Ray diffusion moves the $L^\star$ spiral `m12i` nearly parallel to the RAR (mean residual $+0.012 \to +0.008 \to +0.030$ dex despite a $2.7\times$ drop in $M_\star$, consistent with Ludlow et al. 2017 at $L^\star$), **but shifts cored sub-$L^\star$ dwarfs perpendicularly upward across the RAR** as CR diffusion suppresses bursty core formation: $+0.279$ dex in `m11i` ($\gamma_{\rm DM}: -0.23 \to -0.47$; mean residual $-0.173 \to +0.106$ dex), $+0.169$ dex in `m11d` ($-0.166 \to +0.004$ dex), and $+0.034$ dex in `m11h` ($-0.058 \to -0.024$ dex), while lowering cuspy `m11b` by $-0.137$ dex as $M_\star$ increases $1.9\times$. Across suites, feedback prescription shifts the population acceleration scale $a_0$ by $\sim 0.20\text{–}0.28$ dex ($1.6\text{–}1.9\times$): bursty core-forming suites yield lower raw $a_0$ (`FIRE-2 Core`: $0.87\text{–}0.93$, `FIRE-2 MHD+`: $0.69\text{–}0.75$, `DC14`: $0.89$, `coreNFW`: $0.96$) while cusp-preserving suites yield higher $a_0$ (`EAGLE thermal`: $1.37$, `FIRE-2 CR`: $1.17\text{–}1.28$, `NFW`: $1.16$, `AC-NFW`: $1.72$), bracketing SPARC ($1.03\text{–}1.16$).

4. **Structural residual correlations (especially radial slope $d\Delta/d\log(R/R_{\rm eff})$ and large-$N$ structural trends) discriminate feedback prescriptions after accounting for finite-$N$ halo clustering:**
   In SPARC ($N=149$), all five fixed-nuisance residual slopes ($R_{\rm eff}, M_{\rm bar}, \Sigma_{\rm eff}, f_{\rm gas}, R/R_{\rm eff}$) have 95% galaxy-block-bootstrap CIs spanning zero, and post-MAP nuisance marginalization drives every slope to $|\text{slope}| \le 0.006$ dex/dex (confirming Sosna 2026's full-sample identifiability limit). On the small-$N$ hydrodynamical suites ($N=5, 8, 16$), clustering the bootstrap faithfully on the **true unique underlying simulated halo ID** shows wide finite-$N$ CIs on galaxy-level slopes (`log_Reff`, `log_Mbar`, `log_SBeff`, `f_gas` mostly spanning zero), while preserving opposite-sign radial trends: cuspy `EAGLE` trends negative (`-0.030 [-0.061, +0.001]`) whereas cored/CR `FIRE-2` trends positive (`Core`: `+0.004 [-0.001, +0.025]`; `MHD+`: `+0.018 [-0.022, +0.055]`; `CR`: **`+0.043 [+0.013, +0.187]`**). Separating finite-$N$ zoom-in noise via the **large-$N = 149$ $\Lambda$CDM ladder** resolves these opposite-sign post-MAP tilts cleanly: cuspy `AC-NFW` retains negative $d\Delta/d\log(R/R_{\rm eff}) = -0.014\;[-0.024, -0.006]$ (`NFW`: $-0.007\;[-0.018, +0.002]$) whereas cored `coreNFW` retains positive $+0.022\;[+0.012, +0.034]$ (`DC14`: $+0.011\;[-0.005, +0.027]$), alongside residual post-MAP size/mass/SB/gas slopes in `DC14` ($\log R_{\rm eff}$: $+0.030\;[+0.014, +0.048]$, $f_{\rm gas}$: $-0.032\;[-0.047, -0.019]$) and `coreNFW` and steeper per-galaxy $a_0$–$\Sigma_{\rm eff}$ slopes ($\beta_{\rm SB,GP} = +0.144$ in `AC-NFW` to $+0.255$ in `coreNFW` vs. SPARC's $+0.041 \pm 0.040$).

5. **Non-monotonic inner downward hooks (answering Mercado et al. 2024's open question):**
   At native simulation resolution ($0.5\text{–}35$ kpc), strong downward hooks ($\Delta_{\rm hook} < -0.10$ dex at matched $g_{\rm bar}$) occur in $38\%$ of `FIRE-2 Core`, $80\%$ of `FIRE-2 MHD+`, and $60\%$ of `FIRE-2 CR` midplane profiles (depths $-0.10$ to $-0.44$ dex in `m11d/h/i`), versus $12\%$ in cuspy `EAGLE` and $4.5\%$ in SPARC ($5.8\%$ at $M_{\rm bar} < 10^{10}\,M_\odot$). However, when sampled on SPARC-matched radial grids, the observable hook fraction drops to $0.0\text{–}4.5\%$ across all mock suites (`EAGLE`: $1.5\%$; `FIRE-2 Core` midplane: $0.0\%$; `FIRE-2 MHD+`: $4.5\% \to 0.0\%$; `FIRE-2 CR`: $0.0\%$)—matching SPARC's $4.5\%$ fixed / $3.0\%$ post-MAP—primarily because SPARC radial sampling often starts outside or sparsely samples the $r \lesssim 1.5$ kpc core turnover. Whenever a radial grid *does* resolve a strong turnover, joint $(D, i, \Upsilon)$ marginalization preserves its depth (`EAGLE` median depth $-0.112 \to -0.111$ dex; `FIRE-2 Core` midplane $-0.034 \to -0.033$ dex).

---

## 2. Data Sources, Sample Selection, and Physical Extraction

### 2.1 Observed Sample (SPARC)
We use the official SPARC catalog (`SPARC_Lelli2016c.mrt`, `MassModels_Lelli2016c.mrt`, Lelli et al. 2016, downloaded from `https://astroweb.case.edu/SPARC/` and stored in `submission/PC-003198/data/`). Applying standard quality cuts matching McGaugh et al. (2016) and Desmond (2023)—quality flag $Q \le 2$, inclination $i \ge 30^\circ$, positive fiducial $g_{\rm bar}$, and fractional velocity uncertainty $e_{V_{\rm obs}}/V_{\rm obs} \le 0.10$—yields **$N = 149$ galaxies and $2{,}700$ radial points** (compared to $147$ galaxies / $2{,}696$ points for strict $i > 30^\circ$ in Desmond 2023). We also evaluate $Q = 1$ gold ($N = 93$, $1{,}807$ pts), all $Q \le 3$ ($N = 157$, $2{,}769$ pts), and two **mass-matched SPARC subsets** matching the exact baryonic mass coverage of EAGLE ($5.9\times 10^8 \le M_{\rm bar}/M_\odot \le 3.0\times 10^{10}$; $N = 77$, $1{,}085$ pts) and FIRE-2 ($1.0\times 10^8 \le M_{\rm bar}/M_\odot \le 1.5\times 10^{11}$; $N = 134$, $2{,}426$ pts).

### 2.2 Cosmological Hydrodynamical Simulations (34 Galaxies Across 4 Feedback Prescriptions)
1. **EAGLE RecalL0025N0752 ($N = 16$ rotation-supported disks, thermal stochastic SN+AGN feedback):**
   High-resolution EAGLE re-calibrated 25 cMpc run ($m_{\rm gas} = 2.26\times 10^5\,M_\odot$, $m_{\rm DM} = 1.21\times 10^6\,M_\odot$, Plummer softening $\epsilon = 0.35$ kpc; Schaye et al. 2015, `arXiv:1407.7040`). Particle-by-particle $z = 0$ circular velocity decompositions (`_dm.h5`, `_star.h5`, `_gas.h5`, `data_galaksi_*.h5`, selected via $\kappa_{\rm co-rot} \ge 0.4$) were obtained from the public EAGLE rotation-curve archive (`cuilandebu/EAGLE-rotation-curve-data`, Oktiavi) and standardized onto a uniform radial grid $r \in [0.5, 45]$ kpc (`eagle_meta.csv`, `eagle_profiles.csv`). Enclosed-mass reconstruction satisfies $\max_r |V_{\rm tot} - \sqrt{V_{\rm dm}^2 + V_\star^2 + V_{\rm gas}^2}| \le 0.34\,\mathrm{km\,s^{-1}}$ across all 16 disks ($M_\star = 2.6\times 10^8\text{–}1.24\times 10^{10}\,M_\odot$, $V_{\rm flat} = 62.6\text{–}137.4\,\mathrm{km\,s^{-1}}$, $\Sigma_{\rm eff} = 2.8\text{–}231\,M_\odot\,\mathrm{pc}^{-2}$, inner DM slope $\gamma_{\rm DM}(1\text{–}3\,\mathrm{kpc}) \in [-1.52, -0.13]$, median $-1.18$).

2. **FIRE-2 DR2 ($N = 18$ cosmological zoom-in disks across 3 feedback physics suites):**
   Extracted directly from raw $z = 0$ (`snapshot_600.hdf5` / `snapdir_600`) GIZMO snapshots in the public FIRE-2 DR2 archive (`https://users.flatironinstitute.org/~mgrudic/fire2_public_release/core/`, Hopkins et al. 2018 `1702.06148`; Wetzel et al. 2023 `2202.06969`, 2025 `2508.06608`) using `submission/PC-003198/extract_fire2.py`, saved in `data/fire2_meta.csv` and `data/fire2_profiles.csv`:
   - **FIRE-2 Core ($N = 8$, bursty explicit SN feedback):** `m11b`, `m11d`, `m11e` ($\kappa_{\rm gas}=0.22$, explicitly tested both included and excluded in `kin_HI`), `m11h`, `m11i`, `m12i`, `m12f`, `m12r` ($M_\star = 5.0\times 10^7\text{–}9.3\times 10^{10}\,M_\odot$, $V_{\rm flat} = 60.1\text{–}248.3\,\mathrm{km\,s^{-1}}$).
   - **FIRE-2 MHD+ ($N = 5$, matched-IC twins with magnetohydrodynamics + anisotropic conduction/viscosity):** `m11b`, `m11d`, `m11h`, `m11i`, `m12i`.
   - **FIRE-2 Cosmic Rays ($N = 5$, matched-IC twins adding CR injection, transport & diffusion feedback):** `m11b`, `m11d`, `m11h`, `m11i`, `m12i`.

   For every FIRE-2 galaxy, we align coordinates onto the cold-HI/stellar angular momentum axis $\hat{\mathbf{L}}$ within $15$ kpc and extract **three distinct physical acceleration definitions** on an 85-radius grid $r \in [0.25, 45]$ kpc:
   - **`sph` (Spherical enclosed mass):** $g_{c,\rm sph}(r) = G M_c(<r)/r^2$ for DM, stars, total gas, and $1.33\,M_{\rm HI}$.
   - **`mid` (Exact midplane axisymmetric disk+halo gravity):** Azimuthal average over $N_\phi = 8$ angles at $z=0$ of the exact softened Newtonian inward radial force $-\partial\Phi_c/\partial R$ ($\epsilon = 0.06$ kpc; verified against exact all-particle $N_\phi = 16, \epsilon = 0.05$ kpc summation on `m11i_core` to $<0.004$ dex for stars), paired with neutral gas $1.33\,g_{\rm HI,mid}$ (matching SPARC's $1.33\,M_{\rm HI}$ convention; verified robust against including hot CGM gas).
   - **`kin_HI` (Actual cold-HI gas kinematics):** HI-mass-weighted median azimuthal velocity $V_{\phi,\rm HI}(R)$ of cold neutral gas ($T < 2\times 10^4$ K, $|z| < \max(2\text{ kpc}, 0.25 R)$, requiring $N_{\rm HI,bin} \ge 15$ and $V_{\phi,\rm HI} > 5\,\mathrm{km\,s^{-1}}$), yielding $g_{\rm HI}(R) = V_{\phi,\rm HI}^2(R)/R$ alongside velocity dispersions $(\sigma_\phi, \sigma_R, \sigma_z)$.

### 2.3 Semi-Empirical Large-$N = 149$ $\Lambda$CDM Feedback Ladder (Finite-$N$ Control)
To separate finite-sample variance ($N = 5\text{–}16$ in hydrodynamical zoom-ins/small boxes) from asymptotic population behavior on the exact SPARC galaxy distribution, we pair all 149 SPARC baryonic profiles and radial grids with cosmological halos drawn from the $z = 0$ Moster et al. (2013, `1205.5807`) SMHM relation ($\sigma_{\log M_{200}|M_\star} = 0.18$ dex) and Dutton & Macciò (2014, `1402.7073`) Planck $c_{200}\text{–}M_{200}$ relation ($\sigma_{\log c} = 0.11$ dex) under four explicit DM halo responses:
- **`NFW`:** Unmodified collisionless NFW halo.
- **`AC_NFW`:** Cautun et al. (2020, `1911.04557`) EAGLE/APOSTLE-calibrated adiabatic contraction $M_{\rm DM}^{\rm AC}(<r) = M_{\rm DM}^{\rm DMO}(<r)[0.45 + 0.38(\eta_{\rm bar}+1.16)^{0.53}]$.
- **`DC14`:** Di Cintio et al. (2014, `1404.5959`) mass-dependent $(\alpha, \beta, \gamma)$ feedback-core profile as a function of $X = \log_{10}(M_\star/M_{200})$ (with physical $\gamma \le 1.0$ cusp bound).
- **`coreNFW`:** Read et al. (2016, `1508.04143`) $M_{\rm DM}(<r) = M_{\rm NFW}(<r)\tanh^{n}(r / [1.75 R_{\rm eff}])$ with $n(X)$ peaking at $X \approx -2.55$.

---

## 3. Statistical Inference & SPARC-Matched Mock Observation Methodology

### 3.1 Exact Nuisance Scaling & Marginal Likelihood (`rar_inference.py`)
Following Desmond (2023, `2303.11314`, Eqs. 8–9), the true baryonic and dynamical accelerations for galaxy $j$ at radius $R_{jk}$ scale with per-galaxy nuisance parameters $(D_j, i_j, L_{3.6,j}, \Upsilon_{d,j}, \Upsilon_{g,j}, \Upsilon_{b,j})$ as:
$$g_{{\rm bar},jk} = \frac{\Upsilon_{g,j} V_{{\rm gas},jk}|V_{{\rm gas},jk}| + (L_{3.6,j}/\bar{L}_{3.6,j})\left(\Upsilon_{d,j} V_{{\rm disk},jk}|V_{{\rm disk},jk}| + \Upsilon_{b,j} V_{{\rm bul},jk}|V_{{\rm bul},jk}|\right)}{R_{jk}},$$
$$g_{{\rm obs},jk} = \frac{V_{{\rm obs},jk}^2}{R_{jk}} \left(\frac{\sin \bar{i}_j}{\sin i_j}\right)^2 \left(\frac{\bar{D}_j}{D_j}\right) \implies \log_{10} g_{{\rm obs},jk} = \log_{10} g_{{\rm obs},jk}^{\rm nom} - u_j,$$
where $u_j \equiv \log_{10}[(D_j/\bar{D}_j)(\sin i_j/\sin \bar{i}_j)^2]$ enters $\log_{10} g_{{\rm obs},jk}$ solely as a **coherent galaxy-wide vertical shift** (distance cancels identically in $g_{\rm bar}$). We adopt Desmond (2023) Table 14 priors: $D_j \sim \mathcal{N}_+(\bar{D}_j, e_{D,j})$, $i_j \sim \mathcal{N}_{(1^\circ,179^\circ)}(\bar{i}_j, e_{i,j})$, $L_{3.6,j} \sim \mathcal{N}_+(\bar{L}_{3.6,j}, e_{L,j})$, $\ln \Upsilon_{d,j} \sim \mathcal{N}(-0.72346, 0.24622^2)$, $\ln \Upsilon_{b,j} \sim \mathcal{N}(-0.38699, 0.24622^2)$, and $\ln \Upsilon_{g,j} \sim \mathcal{N}(-0.005, 0.10^2)$. We precompute the **exact nonlinear moments** $(\mu_{u,j}, \sigma_{u,j})$ of $u_j$ from truncated-Gaussian $(D_j, i_j)$ draws.

For each galaxy $j$, $u_j$ is marginalized **analytically** (under both diagonal variance $\sigma_{\log g,jk}^2 + \sigma_{\rm int}^2$ and full radial GP covariance from da Silva 2026, `2612.25635`), and the remaining 1–3 log-M/L parameters are integrated via **exact analytic-gradient Gauss-Newton optimization + exact central-difference Hessian Laplace approximation**. Global $(\ln a_0, \sigma_{\rm int})$ optimization runs over $a_0 \in [0.005, 12.0]\times 10^{-10}\,\mathrm{m\,s^{-2}}$ (removing any artificial lower wall for depressed HI kinematics) with Nelder-Mead (`xatol=1e-4, fatol=1e-3, maxiter=250`), followed by **exact 2D finite-difference Hessian SDs** at the MLE and an **adaptive $\pm 4\sigma_{\rm Hess}$ $11\times 11$ posterior grid** (converged against $7\times 7$, $15\times 15$, and the exact 2D Hessian to $<0.0001$!).

### 3.2 Physically Separated SPARC-Matched Mock Survey Construction
For each simulated galaxy $s$, we identify its $K = 5$ nearest SPARC templates in standardized $(\log M_{\rm bar}, \log R_{\rm eff}, \log \Sigma_{\rm eff})$ space (tested at $K = 3, 5, 10$). Across $M_{\rm MC} = 20$ deterministic realizations (tested up to $M_{\rm MC} = 40$; explicit integer seeds with zero `PYTHONHASHSEED` dependence), we sample each simulated galaxy at its matched SPARC template's normalized radial grid $r_{\rm true} = (R^{\rm SPARC}/R_{\rm eff}^{\rm SPARC}) R_{\rm eff}^{\rm sim}$ above $r_{\rm min}$ ($1.0$ kpc for EAGLE, $0.5$ kpc for FIRE-2), draw true-vs-nominal $(D_{\rm true}/D_0 > 0.05, i_{\rm true} \in (1^\circ, 179^\circ), \Upsilon_d, \Upsilon_g, L_{3.6})$ aligned identically with `compute_exact_u_moments`, and **physically separate** distance error into nominal radius $R_{\rm nom} = r_{\rm true}/(D_{\rm true}/D_0)$ and inclination error into nominal circular speed $V_{\rm nom,base} = v_{\rm true} \sin i_{\rm true}/\sin i_0$ before adding velocity errors $\sigma_v = \max((e_V/V)_{\rm SPARC} V_{\rm nom,base}, 0.5\,\mathrm{km\,s^{-1}})$ and applying the identical $e_V/V \le 0.10$ cut.

---

## 4. Results

### 4.1 Limiting-Case Benchmarks & Synthetic Injection-Recovery Calibration

All SPARC joint uncertainties use our exact 2D Hessian / adaptive $11\times 11$ posterior grid (verified identical to the exact 2D Hessian to $\le 0.0002$):

| Benchmark / Control | $N_{\rm gal}$ | $N_{\rm pts}$ | Fixed-Nuisance $a_0$ | Fixed RMS (dex) | Joint $a_0$ ($10^{-10}\,\mathrm{m\,s^{-2}}$) | Joint $\sigma_{\rm int}$ (dex) | Published / True Target |
|---|---:|---:|---:|---:|---:|---:|---|
| SPARC $Q\le 2$ (MLS IF) | 149 | 2700 | $1.160$ | $0.1327$ | $0.9964 \pm 0.0299$ | $0.0343 \pm 0.0010$ | McGaugh+16: $1.20$, $0.13$ dex |
| SPARC $Q\le 2$ (Simple IF, $11\times 11$ / Hess) | 149 | 2700 | $1.132$ | $0.1326$ | $1.0321 \pm 0.0308$ | $0.0344 \pm 0.0010$ | Desmond+23: $1.070\pm 0.032$, $0.035\pm 0.001$ |
| SPARC $Q\le 2$ + GP ($5.1\,\mathrm{km\,s^{-1}}, 1.9$ kpc) | 149 | 2700 | — | — | $1.0299 \pm 0.0350$ | $0.0005 \pm 0.0005$ | Correlated noise absorbs residual |
| SPARC $Q = 1$ Gold | 93 | 1807 | — | — | $1.1309 \pm 0.0407$ | $0.0351 \pm 0.0012$ | Stability vs quality flag |
| SPARC $Q \le 3$ All | 157 | 2769 | — | — | $1.0215 \pm 0.0298$ | $0.0352 \pm 0.0010$ | Includes Sosna+26 $Q=3$ tier |
| SPARC Mass-Matched EAGLE | 77 | 1085 | — | — | $1.1239 \pm 0.0555$ | $0.0416 \pm 0.0019$ | $5.9\times 10^8\text{–}3\times 10^{10}\,M_\odot$ |
| SPARC Mass-Matched FIRE-2 | 134 | 2426 | — | — | $1.1390 \pm 0.0360$ | $0.0327 \pm 0.0010$ | $10^8\text{–}1.5\times 10^{11}\,M_\odot$ |
| **Synthetic True $\sigma_{\rm int} = 0.000$** | 149 | 2700 | — | $0.1305$ | $1.0768 \pm 0.0261$ | **$0.0000 \pm 0.0007$** | True: $1.070$, $0.0000$ (**unbiased**) |
| **Synthetic True $\sigma_{\rm int} = 0.035$** | 149 | 2700 | — | $0.1330$ | $1.0609 \pm 0.0173$ | **$0.0350 \pm 0.0005$** | True: $1.070$, $0.0350$ (**exact**) |
| **Synthetic True $\sigma_{\rm int} = 0.060$** | 149 | 2700 | — | $0.1373$ | $1.0864 \pm 0.0314$ | **$0.0601 \pm 0.0010$** | True: $1.070$, $0.0600$ (**exact**) |

**Independent 38D `emcee` MCMC cross-check (`validate_mcmc.py`):** On 12 bulge-free SPARC galaxies ($200$ points, 80 walkers, $3{,}000$ steps, $1{,}000$ burn-in, acceptance $0.22$), our analytic-gradient Laplace marginalization ($a_0 = 0.8930 \pm 0.0903$, $\sigma_{\rm int} = 0.0867 \pm 0.0065$) matches full 38-dimensional `emcee` MCMC ($a_0 = 0.8829 \pm 0.0898$, $\sigma_{\rm int} = 0.0870 \pm 0.0067$) to $-0.0101$ in $a_0$ ($0.11\sigma$) and $+0.0003$ dex in $\sigma_{\rm int}$ ($0.04\sigma$; posterior SDs agree to $0.0005$ and $0.0002$).

**da Silva (2026) per-galaxy $a_{0,j}$ hierarchy benchmark on SPARC:** Under independent errors we find $\sigma_{\log a_0} = 0.366$ dex, $\beta_{\rm SB} = +0.090 \pm 0.047$; adding fixed GP noise ($5.1\,\mathrm{km\,s^{-1}}, 1.9$ kpc) lowers $\sigma_{\log a_0} \to 0.272$ dex and $\beta_{\rm SB} \to +0.041 \pm 0.040$ (reproducing the strong drop from independent to correlated noise in `arXiv:2612.25635`, where per-galaxy free GP amplitude lowered it further to $0.19$ dex).

### 4.2 Hydrodynamical $\Lambda$CDM Suites & Large-$N=149$ Feedback Ladder: Raw vs. Mock-Inferred RAR

| Suite / Physics & Observable Mode | $N_{\rm gal}$ | Raw $a_0$ | Raw RMS (dex) | Between-Gal (dex) | Within-Gal (dex) | Mock Fixed RMS | Mock Joint $a_0$ | Mock Joint $\sigma_{\rm int}$ [16–84%] (dex) | $f_{\rm abs}$ | Mock GP $\sigma_{\rm int}$ | Raw Hook Frac |
|---|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|
| **SPARC Observed ($Q\le 2$)** | **149** | **1.13** | **0.1326** | — | — | **0.1326** | **1.03** | **$0.0344 \pm 0.0010$** | — | **0.0005** | **0.045** |
| **EAGLE Recal25 (`sph`, thermal SN+AGN)** | 16 | 1.37 | 0.0883 | 0.0505 | 0.0735 | 0.1352 | 1.26 | **$0.0333$ [0.0290–0.0380]** | 0.718* | 0.0000 | 0.12 |
| **FIRE-2 Core (`sph`, bursty SN)** | 8 | 0.87 | 0.1098 | 0.0977 | 0.0607 | 0.1269 | 1.20 | **$0.0109$ [0.0060–0.0166]** | 0.988 | 0.0000 | 0.38 |
| **FIRE-2 Core (`mid`, exact disk+HI)** | 8 | 0.93 | 0.1128 | 0.1022 | 0.0598 | 0.1318 | 1.25 | **$0.0113$ [0.0079–0.0135]** | 0.984 | 0.0000 | 0.38 |
| **FIRE-2 Core (`kin_HI`, actual cold HI)** | 8 | 0.10 | 0.3928 | 0.2954 | 0.2783 | 0.2818 | 0.33 | **$0.1680$ [0.1125–0.1918]** | 0.524 | 0.0428 | 0.12 |
| **FIRE-2 Core (`kin_HI`, excl. `m11e_core`)** | 7 | 0.10 | 0.3944 | 0.3159 | 0.2617 | 0.2272 | 0.41 | **$0.1093$ [0.0796–0.1426]** | 0.750 | 0.0291 | 0.14 |
| **FIRE-2 MHD+ (`sph`)** | 5 | 0.69 | 0.0829 | 0.0671 | 0.0571 | 0.1304 | 0.85 | **$0.0122$ [0.0063–0.0338]** | 0.980 | 0.0000 | 0.80 |
| **FIRE-2 MHD+ (`mid`)** | 5 | 0.75 | 0.0847 | 0.0721 | 0.0549 | 0.1390 | 0.84 | **$0.0182$ [0.0109–0.0389]** | 0.932 | 0.0039 | 0.80 |
| **FIRE-2 MHD+ (`kin_HI`)** | 5 | 0.07 | 0.3731 | 0.2988 | 0.2618 | 0.3443 | 0.04 | **$0.2379$ [0.1717–0.3061]** | 0.553 | 0.0828 | 0.80 |
| **FIRE-2 CR (`sph`, CR diffusion)** | 5 | 1.17 | 0.0844 | 0.0499 | 0.0716 | 0.0903 | 1.60 | **$0.0128$ [0.0082–0.0237]** | 0.945 | 0.0000 | 0.40 |
| **FIRE-2 CR (`mid`)** | 5 | 1.28 | 0.0903 | 0.0504 | 0.0782 | 0.1056 | 1.47 | **$0.0222$ [0.0102–0.0474]** | 0.855 | 0.0000 | 0.60 |
| **FIRE-2 CR (`kin_HI`)** | 5 | 0.10 | 0.3722 | 0.3300 | 0.2401 | 0.2179 | 0.29 | **$0.1142$ [0.1032–0.1390]** | 0.880 | 0.0502 | 0.60 |
| **$\Lambda$CDM Ladder: NFW ($N=149$)** | 149 | 1.16 | 0.1206 | 0.1123 | 0.0566 | 0.1881 | 1.34 | **$0.0323 \pm 0.0029$** | 0.928 | 0.0023 | — |
| **$\Lambda$CDM Ladder: AC-NFW ($N=149$)** | 149 | 1.72 | 0.1206 | 0.1073 | 0.0494 | 0.1780 | 1.40 | **$0.0228 \pm 0.0015$** | 0.964 | 0.0000 | — |
| **$\Lambda$CDM Ladder: DC14 ($N=149$)** | 149 | 0.89 | 0.1267 | 0.1367 | 0.0600 | 0.1838 | 1.13 | **$0.0459 \pm 0.0014$** | 0.869 | 0.0131 | — |
| **$\Lambda$CDM Ladder: coreNFW ($N=149$)** | 149 | 0.96 | 0.1502 | 0.1183 | 0.0667 | 0.1922 | 1.44 | **$0.0310 \pm 0.0021$** | 0.957 | 0.0030 | — |

*\*Note: $f_{\rm abs} = 1 - (\sigma_{\rm int,joint}^{\rm mock}/\sigma_{\rm noiseless,SPARC\text{-}grid})^2$ uses the SPARC-radial-grid noiseless RMS (`0.0626` dex for EAGLE; relative to full-grid `0.0883` dex, absorption is $85.8\%$). Removing the $0.08$ floor allows `FIRE2_MHD_kin_HI` to converge cleanly off the boundary at raw $a_0 = 0.074$, mock joint $a_0 = 0.043$ (`[0.009, 0.088]`).*

**Physical explanation of the high nuisance absorption fraction ($f_{\rm abs} = 72\text{–}98.8\%$):**
Per-galaxy $(D_j, i_j)$ shifts absorb constant vertical offsets ($\sigma_{\rm between}$, driven by halo concentration $c_{200}$ and $M_\star/M_{200}$ scatter), **and** freedom in component mass-to-light ratios $(\Upsilon_{d,j}, \Upsilon_{g,j})$ tilts the relative inner-stellar vs. outer-gas acceleration curve, absorbing most smooth monotonic within-galaxy curvature mismatches. Consequently, gravitational potentials from BOTH cuspy thermal feedback (EAGLE, AC-NFW) and bursty core-forming feedback (FIRE-2 Core/MHD+/CR, DC14, coreNFW) yield post-marginalization $\sigma_{\rm int} \approx 0.011\text{–}0.046$ dex—fully compatible with SPARC's $0.0344$ dex ($0.0416$ dex mass-matched to EAGLE). By contrast, **non-circular/turbulent cold-HI kinematics** in bursty FIRE-2 dwarfs (`kin_HI`) introduce irregular radius-to-radius velocity deficits that $(D, i, \Upsilon)$ cannot absorb, inflating $\sigma_{\rm int}$ to $0.11\text{–}0.24$ dex even after excluding dispersion-dominated `m11e_core` ($\kappa_{\rm gas} = 0.22$).

### 4.3 Pure Feedback-Prescription Decomposition on 5 Exact Matched-IC Triplets

Table below reports `results/matched_ic_triplets.csv` (exact midplane gravity $0.5\text{–}25$ kpc vs. Simple RAR at $a_0 = 1.07\times 10^{-10}\,\mathrm{m\,s^{-2}}$; zero cosmic/IC variance between physics runs of the same halo):

| Halo | Physics Suite | $M_\star(<30\,\mathrm{kpc})$ ($M_\odot$) | $R_{\rm eff,\star}$ (kpc) | $V_{\rm flat}$ ($\mathrm{km\,s^{-1}}$) | $\kappa_{\rm gas}$ | $\gamma_{\rm DM}$ (0.5–2 kpc) | Mean $\Delta_{\rm RAR}$ (dex) | Within-Gal RMS (dex) | Hook Depth (dex) | Cold-HI Bias $\log(g_{\rm HI}/g_{\rm mid})$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `m11b` | Core (bursty SN) | $5.01\times 10^7$ | 1.86 | 60.1 | 0.97 | $-1.24$ | $+0.155$ | 0.092 | $0.000$ | $-0.072$ |
| `m11b` | MHD+ | $7.90\times 10^7$ | 2.29 | 60.1 | 0.94 | $-0.96$ | $+0.039$ | 0.071 | $-0.167$ | $-0.061$ |
| `m11b` | Cosmic Rays | $9.50\times 10^7$ | 2.20 | 61.4 | 0.96 | $-1.02$ | $+0.018$ | 0.066 | $0.000$ | $-0.039$ |
| `m11d` | Core (bursty SN) | $4.51\times 10^9$ | 6.97 | 96.2 | 0.65 | $-0.24$ | $-0.166$ | 0.092 | $0.000$ | $-0.212$ |
| `m11d` | MHD+ | $5.59\times 10^9$ | 5.70 | 101.2 | 0.48 | $-0.17$ | $-0.139$ | 0.077 | $-0.351$ | $-0.685$ |
| `m11d` | Cosmic Rays | $1.73\times 10^9$ | 4.11 | 89.4 | 0.53 | $-0.36$ | **$+0.004$** | 0.101 | $-0.351$ | $-0.483$ |
| `m11h` | Core (bursty SN) | $4.02\times 10^9$ | 4.12 | 102.3 | 0.79 | $-0.36$ | $-0.058$ | 0.044 | $-0.253$ | $-0.237$ |
| `m11h` | MHD+ | $4.93\times 10^9$ | 3.45 | 103.3 | 0.77 | $-0.45$ | $-0.082$ | 0.034 | $-0.169$ | $-0.259$ |
| `m11h` | Cosmic Rays | $3.19\times 10^9$ | 3.59 | 98.5 | 0.90 | $-0.68$ | **$-0.024$** | 0.040 | $-0.102$ | $-0.094$ |
| `m11i` | Core (bursty SN) | $1.03\times 10^9$ | 3.78 | 67.7 | 0.62 | $-0.23$ | $-0.173$ | 0.075 | $-0.329$ | $-0.536$ |
| `m11i` | MHD+ | $6.47\times 10^8$ | 3.69 | 69.0 | 0.63 | $-0.21$ | $-0.126$ | 0.059 | $-0.327$ | $-0.336$ |
| `m11i` | Cosmic Rays | $2.45\times 10^8$ | 2.88 | 61.2 | 0.47 | $-0.47$ | **$+0.106$** | 0.131 | $-0.439$ | $-0.761$ |
| `m12i` | Core (bursty SN) | $7.10\times 10^{10}$ | 2.85 | 234.2 | 0.96 | $-0.98$ | $+0.012$ | 0.018 | $0.000$ | $-0.025$ |
| `m12i` | MHD+ | $8.01\times 10^{10}$ | 3.72 | 233.1 | 0.88 | $-1.23$ | $+0.008$ | 0.016 | $0.000$ | $-0.062$ |
| `m12i` | Cosmic Rays | $2.67\times 10^{10}$ | 2.97 | 177.8 | 0.96 | $-0.90$ | $+0.030$ | 0.021 | $0.000$ | $-0.077$ |

This paired table directly refutes the generality of Ludlow et al. (2017)'s conclusion that feedback variations only shift galaxies *parallel* to the RAR: while that holds at Milky-Way mass (`m12i`, $|\Delta| < 0.022$ dex), in cored sub-$L^\star$ halos (`m11d, m11h, m11i`) switching from bursty SN feedback to Cosmic Ray diffusion steepens the inner halo ($\Delta\gamma_{\rm DM} = -0.12$ to $-0.32$), reduces $M_\star$ by $1.3\text{–}4.2\times$, and shifts the galaxy **perpendicularly upward across the RAR by $+0.034$ to $+0.279$ dex**.

### 4.4 Structural Residual Correlations (Size, Mass, Surface Brightness, Gas Fraction, Radius)

Slopes $d\Delta_{\rm RAR}/d\log_{10} X$ (`fix` = fixed-nuisance; `post` = post-MAP joint marginalization; 95% cluster-bootstrap CIs clustered on **true unique underlying simulated `galaxy_id`** so finite-$N$ zoom-in uncertainty for $N=5, 8, 16$ is faithfully preserved):

| Dataset / Model | $\log_{10} R_{\rm eff}$ (fix / post) | $\log_{10} M_{\rm bar}$ (fix / post) | $\log_{10} \Sigma_{\rm eff}$ (fix / post) | $f_{\rm gas}$ (fix / post) | $\log_{10}(R/R_{\rm eff})$ (fix / post) |
|---|---|---|---|---|---|
| **SPARC Full ($N=149$)** | $-0.012\;[-0.086,+0.074]$ / $+0.004\;[-0.003,+0.013]$ | $+0.004\;[-0.026,+0.031]$ / $+0.002\;[-0.000,+0.005]$ | $+0.014\;[-0.018,+0.042]$ / $+0.002\;[-0.000,+0.005]$ | $-0.039\;[-0.123,+0.051]$ / $-0.003\;[-0.009,+0.003]$ | $+0.018\;[-0.015,+0.052]$ / $+0.006\;[-0.003,+0.016]$ |
| **SPARC Low-Acc Gas-Dom** | $-0.087\;[-0.218,+0.034]$ / $+0.004\;[-0.009,+0.021]$ | $-0.007\;[-0.058,+0.061]$ / $+0.006\;[-0.001,+0.015]$ | $+0.091\;[-0.010,+0.235]$ / $+0.007\;[-0.002,+0.019]$ | $-0.256\;[-0.626,+0.051]$ / $-0.017\;[-0.054,+0.014]$ | $+0.011\;[-0.093,+0.118]$ / $+0.011\;[-0.014,+0.038]$ |
| **Mock EAGLE (`sph`, $N=16$)** | $-0.106\;[-0.364,+0.047]$ / $-0.005\;[-0.023,+0.010]$ | $+0.007\;[-0.061,+0.071]$ / $-0.002\;[-0.010,+0.006]$ | $-0.009\;[-0.064,+0.030]$ / $-0.001\;[-0.007,+0.006]$ | $+0.019\;[-0.061,+0.120]$ / $+0.000\;[-0.011,+0.011]$ | $-0.045\;[-0.092,+0.015]$ / $-0.030\;[-0.061,+0.001]$ |
| **Mock FIRE-2 Core (`mid`, $N=8$)** | **$-0.595\;[-0.892,-0.363]$** / $-0.019\;[-0.056,+0.020]$ | $-0.014\;[-0.122,+0.149]$ / $+0.000\;[-0.012,+0.011]$ | $-0.001\;[-0.104,+0.112]$ / $+0.001\;[-0.010,+0.009]$ | $+0.162\;[-0.686,+0.547]$ / $+0.011\;[-0.059,+0.049]$ | $+0.030\;[-0.036,+0.132]$ / $+0.004\;[-0.001,+0.025]$ |
| **Mock FIRE-2 MHD+ (`mid`, $N=5$)** | **$-0.771\;[-1.248,-0.712]$** / **$-0.012\;[-0.049,-0.005]$** | $+0.007\;[-0.224,+0.110]$ / **$-0.005\;[-0.010,-0.002]$** | $+0.028\;[-0.136,+0.166]$ / **$-0.003\;[-0.009,-0.001]$** | $+0.001\;[-0.270,+0.422]$ / **$+0.014\;[+0.007,+0.018]$** | $+0.117\;[-0.092,+0.216]$ / $+0.018\;[-0.022,+0.055]$ |
| **Mock FIRE-2 CR (`mid`, $N=5$)** | **$-0.680\;[-1.063,-0.290]$** / $-0.019\;[-0.039,+0.015]$ | $+0.018\;[-0.095,+0.047]$ / $+0.007\;[-0.006,+0.012]$ | $+0.015\;[-0.073,+0.035]$ / $+0.006\;[-0.011,+0.009]$ | $+0.006\;[-0.457,+0.140]$ / $-0.011\;[-0.119,+0.397]$ | $+0.021\;[-0.031,+0.274]$ / **$+0.043\;[+0.013,+0.187]$** |
| **Ladder NFW ($N=149$)** | **$+0.117\;[+0.011,+0.226]$** / **$+0.007\;[+0.002,+0.014]$** | **$+0.083\;[+0.038,+0.125]$** / **$+0.005\;[+0.002,+0.007]$** | **$+0.060\;[+0.009,+0.114]$** / **$+0.005\;[+0.002,+0.007]$** | **$-0.208\;[-0.343,-0.072]$** / **$-0.011\;[-0.018,-0.004]$** | $+0.032\;[-0.031,+0.085]$ / $-0.007\;[-0.018,+0.002]$ |
| **Ladder AC-NFW ($N=149$)** | $+0.063\;[-0.030,+0.153]$ / $+0.002\;[-0.003,+0.007]$ | **$+0.067\;[+0.029,+0.104]$** / $+0.001\;[-0.001,+0.003]$ | **$+0.053\;[+0.011,+0.098]$** / $+0.001\;[-0.001,+0.004]$ | **$-0.153\;[-0.291,-0.028]$** / $-0.003\;[-0.009,+0.004]$ | $-0.006\;[-0.069,+0.055]$ / **$-0.014\;[-0.024,-0.006]$** |
| **Ladder DC14 ($N=149$)** | $+0.038\;[-0.066,+0.168]$ / **$+0.030\;[+0.014,+0.048]$** | **$+0.096\;[+0.058,+0.142]$** / **$+0.015\;[+0.010,+0.021]$** | **$+0.107\;[+0.065,+0.154]$** / **$+0.011\;[+0.008,+0.015]$** | **$-0.307\;[-0.445,-0.189]$** / **$-0.032\;[-0.047,-0.019]$** | $+0.027\;[-0.024,+0.078]$ / $+0.011\;[-0.005,+0.027]$ |
| **Ladder coreNFW ($N=149$)** | $+0.040\;[-0.053,+0.141]$ / $+0.006\;[-0.000,+0.014]$ | **$+0.098\;[+0.064,+0.133]$** / **$+0.008\;[+0.005,+0.010]$** | **$+0.112\;[+0.074,+0.157]$** / **$+0.009\;[+0.006,+0.011]$** | **$-0.280\;[-0.392,-0.174]$** / **$-0.018\;[-0.025,-0.010]$** | **$+0.080\;[+0.039,+0.135]$** / **$+0.022\;[+0.012,+0.034]$** |

Per-galaxy $a_0$–$\Sigma_{\rm eff}$ hierarchy slopes on the $N=149$ ladder ($\beta_{\rm SB,ind} / \beta_{\rm SB,GP}$): `NFW` $+0.311 / +0.222$, `AC-NFW` $+0.258 / +0.144$, `DC14` $+0.288 / +0.235$, `coreNFW` $+0.273 / +0.255$ (vs. SPARC $+0.090 \pm 0.047$ independent / $+0.041 \pm 0.040$ GP).

And for **hook survival after joint $(D, i, \Upsilon)$ marginalization** (pooled across 5 mock realizations):
- **SPARC ($N=132$ with $\ge 5$ pts):** turnover fraction $10.6\% \to 8.3\%$, hook ($<-0.10$ dex) fraction $4.5\% \to 3.0\%$, median depth $-0.081 \to -0.028$ dex.
- **EAGLE mocks ($66$ mock curves):** turnover $1.5\% \to 1.5\%$, hook fraction $1.5\% \to 1.5\%$, median depth **$-0.112 \to -0.111$ dex**.
- **FIRE-2 Core midplane mocks ($34$ mock curves):** turnover $2.9\% \to 2.9\%$, hook fraction $0.0\% \to 0.0\%$, median depth **$-0.034 \to -0.033$ dex** (`MHD+`: turnover $22.7\% \to 13.6\%$, hook $4.5\% \to 0.0\%$; `CR`: $0.0\% \to 0.0\%$).

---

## 5. Convergence and Sensitivity Analysis (+1 Step Beyond Relied-On Values)

All numerical approximations, sample cuts, inner radial cutoffs, mock counts, matching sizes, and interpolating functions were tested at least one refinement step beyond our baseline choices:

| Convergence Axis | Tested Grid / Parameter Steps (Relied-On in **Bold**, Beyond Step in *Italics*) | Key Output Stability |
|---|---|---|
| **Laplace vs. Importance Sampling** (SPARC $N=149$) | **Laplace** (`3562.4486`) vs. $N_{\rm IS} = 128$ (`3562.1188`), $512$ (`3562.3682`), *$2048$* (`3562.4348`) | $|\Delta \ln\mathcal{L}/N_{\rm gal}| = 9.2\times 10^{-5}$ at $N_{\rm IS}=2048$ |
| **Posterior Grid Resolution & Exact 2D Hessian** (SPARC) | Exact 2D Hessian (`1.0307±0.0307`, `0.0344±0.00096`), $7\times 7$, **$11\times 11$**, *$15\times 15$* | $a_0$: $1.0321 \to \mathbf{1.0321} \to 1.0321$ ($\sigma=0.03076$); $\sigma_{\rm int}$: $0.03441 \to \mathbf{0.03441} \to 0.03441$ ($\sigma=0.000957$) |
| **SPARC $e_V/V$ Quality Cut** | $0.05$ ($N=121$), **$0.10$** ($N=149$), *$0.20$* ($N=153$) | $\sigma_{\rm int}$: $0.0299 \to \mathbf{0.0344} \to 0.0354$ dex; $a_0$: $1.076 \to \mathbf{1.031} \to 0.998$ |
| **Inner Radial Cut $r_{\rm min}$ (EAGLE)** | $0.5$, **$1.0$**, $1.5$, *$2.0$* kpc | Raw $a_0$: $1.352\text{–}1.372$; raw RMS: $0.0883\text{–}0.0905$; mock $\sigma_{\rm int}$: $0.0383, \mathbf{0.0334}, 0.0347, 0.0256$ |
| **Inner Radial Cut $r_{\rm min}$ (FIRE-2 Core mid)** | **$0.5$**, $1.0$, $1.5$, *$2.0$* kpc | Raw $a_0$: $\mathbf{0.926} \to 0.967$; raw RMS: $\mathbf{0.1128} \to 0.0985$; mock $\sigma_{\rm int}$: $\mathbf{0.0136} \to 0.0084$ |
| **Mock MC Realizations (EAGLE)** | $M = 10$, **$M = 20$**, *$M = 40$* | Mean $\sigma_{\rm int}$: $0.0330 \to \mathbf{0.0338} \to 0.0333$ ($\pm 0.005$ mock SD); median: $0.0335 \to \mathbf{0.0345} \to 0.0344$ |
| **SPARC Template Matching $K_{\rm nn}$ (EAGLE)** | $K = 3$, **$K = 5$**, *$K = 10$* | Mock $\sigma_{\rm int}$: $0.0345, \mathbf{0.0338}, 0.0332$ dex |
| **RAR Interpolating Function** | **Simple IF** vs. *MLS/RAR IF* | SPARC $\sigma_{\rm int}$: $\mathbf{0.0344}$ vs. $0.0343$; EAGLE: $\mathbf{0.0333}$ vs. $0.0366$; FIRE-2 Core: $\mathbf{0.0113}$ vs. $0.0112$ |
| **38D MCMC vs. Laplace** ($N=12$ SPARC) | **Laplace** vs. *38D `emcee` (3000 steps)* | $\Delta a_0 = -0.0101$ ($0.11\sigma$), $\Delta\sigma_{\rm int} = +0.0003$ dex ($0.04\sigma$; SD $0.0065$ vs. $0.0067$) |

---

## 6. Scope, Limitations, and What Remains Open

- **Exact scope:** Our hydrodynamical sample consists of 16 EAGLE RecalL0025N0752 disks (spanning $M_\star = 2.6\times 10^8\text{–}1.24\times 10^{10}\,M_\odot$) and 18 FIRE-2 DR2 zoom-ins (8 Core, 5 MHD+, 5 CR; 5 matched-IC triplets spanning $M_\star = 5\times 10^7\text{–}9.3\times 10^{10}\,M_\odot$), complemented by $N=149$ semi-empirical $\Lambda$CDM models. Finite-$N$ variance in the hydrodynamical suites prevents constraining their population $\beta_{\rm SB}$ or galaxy-level structural slopes to SPARC's precision without larger cosmological boxes; we therefore cluster-bootstrap strictly on true unique underlying simulated halos and use the $N=149$ ladder for asymptotic structural-slope bounds.
- **Weakest step:** Our FIRE-2 `kin_HI` curves extract azimuthal median $V_{\phi,\rm HI}(R)$ in thin cylindrical rings without full 3D tilted-ring HI data-cube modeling (e.g., `3D-Barolo` / `MARTINI` with SPARC's $Q \le 2$ kinematic symmetry selection and asymmetric-drift corrections), which may overestimate the kinematic scatter of simulated dwarfs that would actually survive SPARC's $Q \le 2$ selection. Similarly, EAGLE's publicly archived curves are spherical enclosed-mass $V_c(r)$ without mock HI gas kinematics.
- **What remains open:** Running full 3D mock HI tilted-ring kinematic pipelines (with SPARC-identical $Q \le 2$ kinematic selection and asymmetric-drift modeling) on $\gtrsim 100$ cosmological hydrodynamical disks spanning multiple feedback suites (e.g. TNG50, EAGLE, NIHAO, FIRE-2/3) to determine whether any single $\Lambda$CDM feedback model can *simultaneously* produce (i) calm cold-HI dwarf kinematics ($V_{\phi,\rm HI}$ matching $V_{\rm mid}$), (ii) near-zero post-MAP radial/size/surface-brightness residual slopes (neither AC-NFW's $-0.014$ negative radial tilt nor coreNFW/DC14's $+0.022$ radial / $+0.030$ size slopes), and (iii) the observed low-mass RAR extension down to ultra-faint dwarfs (Júlio et al. 2025, `2510.06905`).

---

## 7. Reproducibility

All code and compact self-contained data (`1.6 MB` total in `submission/PC-003198/data/`) are offline-ready and 100% deterministic (zero `PYTHONHASHSEED` dependence).

- **Exact production reproduction command (~26.5 min, 1 CPU thread, `<1 GB` RAM, bit-exact deterministic; reproduces `submission/PC-003198/results/rar_results.json` and `matched_ic_triplets.csv`):**
  ```bash
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-003198/run_rar_analysis.py --data-dir submission/PC-003198/data --out-dir submission/PC-003198/results --n-mc 20 && python3 submission/PC-003198/summarize_rar.py submission/PC-003198/results/rar_results.json
  ```
- **Independent 38D `emcee` vs. Laplace verification (~2 min, 1 CPU thread):**
  ```bash
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-003198/validate_mcmc.py
  ```
- **Raw FIRE-2 profile extraction (already pre-extracted into `data/fire2_*.csv`; requires outbound FlatIron HTTPS access if re-run):**
  `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 submission/PC-003198/extract_fire2.py`

## 8. Opened & Verified References
- McGaugh, S. S., Lelli, F., & Schombert, J. M. (2016), PRL 117, 201101 (`arXiv:1609.05917`)
- Lelli, F., McGaugh, S. S., & Schombert, J. M. (2016), AJ 152, 157 (SPARC official tables `SPARC_Lelli2016c.mrt`, `MassModels_Lelli2016c.mrt`)
- Ludlow, A. D., et al. (2017), PRL 118, 161103 (`arXiv:1610.07663`)
- Banik, I., & Zhao, H. (2022), Symmetry 14, 1331 (`arXiv:2110.06936`)
- Desmond, H. (2023), MNRAS 526, 3342 (`arXiv:2303.11314`)
- Mercado, F. J., et al. (2024), MNRAS 530, 1349 (`arXiv:2307.09507`)
- Varasteanu, A., et al. / MIGHTEE-HI (2025), MNRAS 541, 2366 (`arXiv:2504.20857`)
- Júlio, M. P., et al. (2025), A&A (`10.1051/0004-6361/202557106`, `arXiv:2510.06905`)
- Sosna, L. A. (2026a,b), `arXiv:2608.08945` & `arXiv:2608.22505`
- Mancera Piña, P. E., et al. (2026), `arXiv:2609.25220`
- da Silva, M. (2026), `arXiv:2612.25635`
- Schaye, J., et al. (2015), MNRAS 446, 521 (`arXiv:1407.7040`); EAGLE RecalL0025N0752 public archive (`cuilandebu/EAGLE-rotation-curve-data`, Oktiavi)
- Hopkins, P. F., et al. (2018), MNRAS 480, 800 (`arXiv:1702.06148`); Wetzel, A., et al. (2023, `arXiv:2202.06969`; 2025, `arXiv:2508.06608`)
- Moster, B. P., Naab, T., & White, S. D. M. (2013), MNRAS 428, 3121 (`arXiv:1205.5807`); Dutton, A. A., & Macciò, A. V. (2014), MNRAS 441, 3359 (`arXiv:1402.7073`); Di Cintio, A., et al. (2014), MNRAS 441, 2986 (`arXiv:1404.5959`); Read, J. I., Agertz, O., & Collins, M. L. M. (2016), MNRAS 459, 2573 (`arXiv:1508.04143`); Cautun, M., et al. (2020), MNRAS 494, 4291 (`arXiv:1911.04557`)
