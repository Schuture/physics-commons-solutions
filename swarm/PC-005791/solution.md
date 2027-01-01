# PC-005791: Origin and Location Changes of Compact Gamma-Ray Flares in Flat-Spectrum Radio Quasar Jets

## Executive Summary & Scoped Claim

Coupling an exact full-angle stratified broad-line region (BLR) + dusty torus (DT) + Shakura–Sunyaev accretion disk/corona internal $\gamma\gamma$-opacity solver (`128 × 256` quadrature), an implicit finite-volume time-dependent Jones (1968) Klein–Nishina (KN)/Thomson kinetic cooling solver (`400 × 400` grid), and exact relativistic Beloborodov (2017, `arXiv:1701.02847` Eqs. 26 & 33–37) external-Compton-dragged magnetic-reconnection plasmoid dynamics (completing the Compton-drag extension deferred in Christie et al. 2019, `arXiv:1807.08041`), we confront three compact-region mechanisms — **(A) full-jet conical shock**, **(B) standing hydrodynamic recollimation pinch** (evaluated with both global $f_{\rm pinch}$ [$k=29/27$] and per-flare $f_{{\rm pinch},k}$ [$k=56/52$]), and **(C) self-consistent Compton-dragged relativistic magnetic-reconnection plasmoids** ($k=31/29$) — on **strictly equal terms** using **mechanism-specific `400 × 400` kinetic observables** for every model against **28 bright compact FSRQ flares** (Acharyya et al. 2021, 18 flares in 9 FSRQs; Meyer et al. 2019, 10 flares in 5 FSRQs; **76 observed-only constraints** across all 28 flares and **70 observed-only constraints** across the 26 non-negative-lag flares, plus a secondary check adding the canonical FSRQ Compton-dominance floor $CD \ge 2$ for 104 / 96 constraints) and **37 explicitly tabulated long-timescale GeV/optical flare pairs** across 11 blazars (Kundu et al. 2025, 47 total in Sec. 2), with full Monte Carlo uncertainty propagation ($N_{\rm MC}=8{,}000$, converged to $16{,}000$):

1. **Equal-Terms, Mechanism-Specific Model Discrimination — What Survives and What Does Not:**
   - **Strictly equal negative-lag treatment & multi-plasmoid audit:** Computing `400 × 400` 6-hr binned LCCF light curves for 500 stochastic same-site multi-plasmoid chains (with Sironi, Giannios & Petropoulou 2016 size–velocity anti-correlation and common electron injection $p_{\rm inj}=2.4, \gamma_{\max}=2000$) yields `0.0%` with lag $<-2\text{ hr}$ (`[p10, p50, p90] = [+0.77, +1.40, +2.59] hr` for 4C 21.35 and `[+0.10, +0.34, +0.97] hr` for CTA 102); reproducing the observed negative lags (`-5.8 ± 0.4 hr` in 4C 21.35 and `-13.9 ± 1.7 hr` in CTA 102) requires spectrally distinct multi-component emission (e.g., a softer envelope preceding a harder component by `8.1–19.5 hr`, yielding `-4.63 hr` and `-14.10 hr` with $r_{\rm pk}=0.995, 0.814$), which is not unique to plasmoids. Therefore, all three single-zone models (A, B, and single-plasmoid C) receive the **identical** single-zone negative-lag penalty (`+39.95` across those two flares) in all 28-flare totals, and we report the 26 non-negative-lag flares alongside all 28 flares everywhere.
   - **Why shared jet-scale kinetics failed and what mechanism-specific kinetics establish:** When all models share a single jet-scale cooling profile (reproducing our baseline ablation), equal negative-lag treatment raises Model C from `5.43` to `45.38`, and removing the assumed $CD \ge 2$ floor leaves per-flare Model B (`6.27` on 26 flares; `46.22` on 28) nearly tied with Model C (`5.43` / `45.38`) because Model B was allowed to pinch to $f_{\rm pinch}=0.05$ without recomputing synchrotron cooling or particle escape. Computing **each model's own `400 × 400` kinetic profiles** — with upstream conical field $B'_0(d) = 0.4\,\mathrm{G}\,(d/\mathrm{pc})^{-1}$, PIC-calibrated internal plasmoid field $B''_p = \sqrt{2}\,B'_0(d)$ ($u''_{B,p} = 2\,u'_{B,0}$, Sironi et al. 2016; Christie et al. 2019 Sec. 2.1), exact source-specific relativistic viewing-angle kinematics $(\theta_{\rm obs}, \theta_{\rm rec}=\theta'_{\rm obs})$ guaranteeing $\delta_j \equiv \delta_{j,\rm VLBA}$ and $\delta_p \le 2\,\Gamma_{\rm lab}$, closed-island electron confinement ($t''_{\rm esc}\to\infty$, Petropoulou et al. 2016 Eq. 8; Christie et al. 2019 Eq. 2), and open shock advection ($t'_{\rm esc}=3\,r'/c$) for Models A and B — restores a large, strictly nested-monotonic ($\chi^2_{B,\rm pf}\le \chi^2_{B,\rm glob}\le \chi^2_A$ on $28/28$ flares) separation **strictly on the 76 / 70 observed constraints with NO assumed $CD \ge 2$ floor**:
     - **VLBA collimation ($\theta_j\Gamma_j \sim U[0.15, 0.35]$, observed-only, NO $CD$ floor):**
       - **26 non-negative-lag flares ($N=70$):** Model A $\chi^2 = \mathbf{88.25}$ ($\mathrm{BIC}=198.71$), global Model B ($f=0.20$) $\mathbf{42.55}$ ($\mathrm{BIC}=157.25$), per-flare Model B $\mathbf{36.55}$ ($\mathrm{BIC}=257.47$), vs. closed-island Model C ($f_p=0.05$) **$\chi^2 = \mathbf{1.00}$** ($\mathrm{BIC}=124.21$, $26/26$ pass).
       - **All 28 flares ($N=76$, equal negative-lag penalty $+39.95$):** Model A $\mathbf{131.66}$ ($\mathrm{BIC}=252.92$), global Model B $\mathbf{82.50}$ ($\mathrm{BIC}=208.09$), per-flare Model B $\mathbf{76.50}$ ($\mathrm{BIC}=319.02$), vs. Model C **$\mathbf{40.95}$** ($\mathrm{BIC}=175.20$).
       - **Exact physical boundary separating Model B from Model C:** Almost the entire Model B deficit (`36.01` of `36.55`) comes from the 4 positive-lag flares (`3C 454.3 Dec 2009`, `PKS 1510-089 Nov 2011 & Feb 2012`, `PKS 1502+106 Feb 2009`), where pinching small enough to clear causality triggers **both** synchrotron-cooling lag collapse from flux compression ($B'=B'_0/f$ alone at $t'_{\rm esc}=20\,r'/c$ still gives per-flare $\chi^2_{26}=34.53$) **and** advective truncation ($t'_{\rm esc}=3\,r'/c$ alone at uncompressed $B'=B'_0$ gives `22.01`; $3\times$-capped compression at `esc=3` gives `21.52`). Only a hypothetical pinch that *simultaneously* avoids compression beyond $3\times$ AND traps electrons for $t'_{\rm esc}\ge 20\,r'/c$ (`B_cap3_esc20`) drops to $\chi^2_{26}=5.22$ on observed-only VLBA data — and still fails at `65.10` (global `94.93`) once $CD \ge 2$ is enforced.
     - **Wider opening angles (observed-only, NO $CD$ floor):** Under causal $\theta_j=1/\Gamma_j$, 26-flare $\chi^2$ is `435.39` (A), `67.92` (B global), `58.97` (B per-flare), vs. **`7.81`** (C; 28-flare `47.76`); under canonical $\theta_j\sim U[0.10,0.20]\text{ rad}$, 26-flare $\chi^2$ is `1981.70` (A), `89.80` (B global), `89.78` (B per-flare), vs. **`21.89`** (C; 28-flare `61.84`).
     - **Secondary check adding the canonical FSRQ prior $CD \ge 2$ ($N=104/96$, with $B''_p = \sqrt{2}\,B'_0$):** Model C remains unchanged at `1.00` (VLBA), `7.81` ($1/\Gamma_j$), and `21.89` (canonical) on 26 flares (because minijet boosting $u''_{\rm ext}\propto (\Gamma_{\rm lab}/\Gamma_j)^2$ maintains $CD_C > 2$ on all 28 flares despite $u''_{B,p}=2\,u'_{B,0}$), while per-flare Model B worsens to `75.26` (VLBA), `247.42` ($1/\Gamma_j$), and `487.72` (canonical).
   - **Explicit plasmoid-mechanism ablations — what the 28 flares DO and DO NOT test:**
     - **Directly tested across all brackets (observed-only, NO $CD$ floor):** **Closed magnetic-island electron confinement** ($t''_{\rm esc}\to\infty$) is strongly tested: replacing closed confinement with open escape ($t''_{\rm esc}=3\,r''_p/c$) raises Model C's 26-flare $\chi^2$ from `1.00` to **`66.71`** (VLBA), `7.81` to **`53.35`** ($1/\Gamma_j$), and `21.89` to **`40.55`** (canonical); even leaky confinement ($t''_{\rm esc}=20\,r''_p/c$) raises VLBA $\chi^2_{26}$ to **`36.30`** because compact fast plasmoids at $r''_p=0.05\,\theta_j d$ lose electrons before completing 10–25 hr Thomson cooling lags.
     - **NOT tested under VLBA light-crossing causality without a $CD$ prior:** Setting the minijet boost to 1 ($\Gamma_p=1, \delta_p=\delta_j$) gives $\chi^2_{26} = \mathbf{0.73}$ ($\mathrm{BIC}=115.44$) — slightly lower than `1.00` ($\mathrm{BIC}=124.21$) for boosted Model C — and removing causality leaves VLBA Model C at `0.98`. Thus, **under tight VLBA collimation with pure light-crossing causality and no $CD$ prior, these 28 flares test sub-jet compactness + weak magnetic compression + closed-island confinement, NOT relativistic minijet beaming** (though minijet beaming shifts inferred DT flare distances outward from `7–31 R_BLR` to `29–64 R_BLR` — `38–64 R_BLR = 1.5–2.6 R_DT` on the 4 positive-lag flares, overlapping Kundu+2025's PKS 1510-089 locations of `30–57 R_BLR`).
     - **Where minijet beaming IS directly tested:** (i) under wider opening angles without any $CD$ prior ($\theta_j=1/\Gamma_j$: `7.81` vs. **`15.49`** for `boost=1`, causality active against `0.62` with causality removed; canonical: `21.89` vs. **`46.82`**, vs. `0.17` without causality); (ii) under Petropoulou et al. (2016, Eq. 18) plasmoid growth-timescale causality ($\Delta t_{1/2}\approx 5.86\,r''_p/(c\delta_p)$ for $\beta_g=0.1$, observed-only, NO $CD$ floor: VLBA `13.47` vs. **`25.46`** for `boost=1`; $1/\Gamma_j$ `39.86` vs. **`112.11`**; canonical `75.05` vs. **`233.25`**); and (iii) when the FSRQ $CD \ge 2$ prior is imposed with $B''_p=\sqrt{2}\,B'_0$ (VLBA `1.00` vs. **`25.42`** for `boost=1`; $1/\Gamma_j$ `7.81` vs. **`39.79`**; canonical `21.89` vs. **`72.28`**).
   - **Additional independent Model B checks:** Intra-source flare distance does not rise monotonically with flare flux ($r=+0.010, p=0.979$ across all 9 Acharyya+2021 pairs; $r=-0.029, p=0.963$ with `2/5` brighter-is-closer across the 5 pairs having distinct per-flare distance diagnostics, while Kundu+2025's 11 multi-flare sources swing by a median factor of `2.46×`), and a $10\times$ pinch suppresses Kundu+2025 $R_{\gamma/\rm opt}$ by `264–315×`.
2. **Beloborodov (2017) Three-Regime Composition Phase Diagram & Energy-Dependent BLR-vs.-DT Site Switching (Model Prediction):**
   - Computing the exact Beloborodov (2017, Eqs. 26 & 33–37) force balance with the **same** PIC internal field $B''_p = \sqrt{2}\,B'_0(d)$, closed-island confinement, exact stress-energy tensor projection $F_{\rm proj}(u_p, \theta_{\rm rec})$, and self-consistent `400 × 400` local kinetic $\langle\gamma_e^2 f_{\rm KN}\rangle(d)$ (`398.3` at $0.8\,R_{\rm BLR}$ vs. `5,874.1` at $0.5\,R_{\rm DT}$) preserves exact $(1+\sigma)/\sigma$ cancellation ($\mathcal{D}_{\rm drag}(\sigma=30)/\mathcal{D}_{\rm drag}(\sigma=10)=0.969$, $d_{\rm drag}/R_{\rm BLR}=2.06\text{–}2.08$ invariant across $\sigma=10\text{–}30$ at $\mu_{\rm eff}=60$) and separates fiducial FSRQs ($L_D=2\times10^{46}\,\mathrm{erg\,s}^{-1}, \Gamma_j=18, \sigma=15, \theta_{\rm rec}=90^\circ$) into three composition regimes:
     1. **Pure / heavy $e^-p$ ($\mu_{\rm eff} > \mu_{\rm crit,BLR}=\mathbf{163.8}$, $n_\pm/n_p < 5.1$):** Never drag-quenched inside the BLR ($\mathcal{D}_{\max,\rm BLR}=0.09$ at $\mu_{\rm eff}=1836$; head-on $\theta_{\rm rec}=0^\circ$ has $\mu_{\rm crit,BLR}=653.5$, still $\mathcal{D}=0.36<1$ for pure $e^-p$).
     2. **Canonical pair-loaded window ($\mu_{\rm crit,DT}=\mathbf{25.5} < \mu_{\rm eff} < \mathbf{163.8}$, $n_\pm/n_p\approx 5\text{–}35$):** BLR-drag-quenched ($\mathcal{D}_{\max,\rm BLR}=1.64\text{–}5.46$) and DT-unquenched ($\mathcal{D}(0.5\,R_{\rm DT})=0.26\text{–}0.85$), with $d_{\rm drag}/R_{\rm BLR}=1.11\text{–}2.32$ (`1.06–2.22` across $36\times$ in $L_D$, `1.72–2.18` across $\Gamma_j=12\text{–}30$).
     3. **Pure $e^\pm$ pair regime ($\mu_{\rm eff} < 25.5$, e.g. $\mu_{\rm eff}=1$):** Quenched across both BLR ($\mathcal{D}=163.8$) and DT ($\mathcal{D}=25.5$, $d_{\rm drag}=56.7\,R_{\rm BLR}=2.27\,R_{\rm DT}$).
   - Across $d/R_{\rm BLR}\in[0.03, 50]$ at equal dissipated reconnection power and $\mu_{\rm eff}=60$ (all BLR peaks strictly interior at `0.09–0.81 R_BLR` [1 GeV] and `1.41 R_BLR` [30 GeV]): the BLR dominates at **1 GeV** ($R_{\rm DT/BLR}=0.45\text{–}0.70$; $0.74$ at $\mu_{\rm eff}=30$), whereas at **30 GeV** joint BLR $\gamma\gamma$ edge shift (`1.41 R_BLR`) and Klein–Nishina softening allow unquenched DT minijets to outshine the BLR ($R_{\rm DT/BLR}=1.20\text{–}1.50\times$; $2.61\times$ at $\mu_{\rm eff}=30$, dropping to $0.36\times$ in pure $e^-p$) inside the critical alignment cone $\Delta\theta_{\rm align}=|90^\circ-\theta_{\rm rec}| < \Delta\theta_{\rm crit}(\sigma) = \mathbf{12.51^\circ\,(\sigma=5),\, 8.44^\circ\,(\sigma=10),\, 6.84^\circ\,(\sigma=15),\, 5.15^\circ\,(\sigma=30)}$.

---

## 1. Published Observational Datasets & Provenance

All scripts run 100% offline from the self-contained, cross-verified CSV tables in [data/](file://data/), constructed from primary papers and VizieR catalogs by [build_tables.py](file://build_tables.py):

| Dataset File | Primary Source | Size & Verified Checks |
|---|---|---|
| [acharyya21_flares.csv](file://data/acharyya21_flares.csv) | Acharyya, Chadwick & Brown (2021, *MNRAS* 500, 5297, [arXiv:2011.01073](https://arxiv.org/abs/2011.01073), Tables 1–7 & Sec. 6.1) | **18 flares** in 9 FSRQs ($\tau_{\rm int}$, $\delta$, $r_{\rm em}$, $\Delta\mathrm{AIC}$, 10 LCCF lags [8 non-negative, 2 negative], $E_{\max}$, $E_{\rm cut}$). Exact causal check $r_{\rm em}=c\delta\tau_{\rm int}$ matches Table 3 to $\le 0.0096\times10^{13}\text{ m}$. |
| [meyer19_flares.csv](file://data/meyer19_flares.csv) | Meyer, Scargle & Blandford (2019, *ApJ* 877, 39, [arXiv:1902.02291](https://arxiv.org/abs/1902.02291), Tables 1 & 5) | **10 flares** in 5 FSRQs (95% BLR lower limit $r_{\rm lim}/R_{\rm Ly\alpha}=0.64\text{–}1.95$, $E_{\rm HEP}$, $E_{\tau_{\gamma\gamma}=1}$, $t_{\rm cool,BLR}$, $t_{\rm cool,DT}$, orbital $\tau_{\rm decay}$). |
| [kundu25_flare_pairs.csv](file://data/kundu25_flare_pairs.csv) | Kundu, Bala, Barat & Chatterjee (2025, *MNRAS*, [arXiv:2505.03010](https://arxiv.org/abs/2505.03010), Tables 1, 4–6 & Sec. 4.1) | **37 explicitly tabulated flare-pair ratios** across 11 blazars (35 in Table 5 + 3C 279 flares 3 & 5; Sec. 2 notes 47 pairs total). All 37/37 lie at $d\ge 5.34\,R_{\rm BLR}$ (median $13.87\,R_{\rm BLR}=0.53\,R_{\rm DT}$, 14/37 beyond $R_{\rm DT}$). |
| [costamante18.csv](file://data/costamante18.csv), [jorstad17_knots.csv](file://data/jorstad17_knots.csv), [fsrq_master_params.csv](file://data/fsrq_master_params.csv) | Costamante et al. (2018, VizieR `J/MNRAS/477/4749`, $N=106$ FSRQs), Jorstad et al. (2017, VizieR `J/ApJ/846/98/table7`, 120 43 GHz VLBA knots), Homan et al. (2021, MOJAVE XIX, `J/ApJ/923/67`) | Per-source $L_D$, $L_{\rm BLR}$, $R_{\rm BLR}=0.1\,L_{D,46}^{1/2}\text{ pc}$, $R_{\rm DT}=2.5\,L_{D,46}^{1/2}\text{ pc}$, and VLBA $(\delta_j\pm\sigma_\delta, \Gamma_j\pm\sigma_\Gamma, \theta_v\pm\sigma_\theta)$. |

---

## 2. Physics Kernel, Mechanism Parameterizations, and Convergence Verification

Implemented and benchmarked in [physics_kernel.py](file://physics_kernel.py) (outputs in [kernel_benchmarks.json](file://kernel_benchmarks.json)). All production runs in [flare_mechanisms_analysis.py](file://flare_mechanisms_analysis.py) execute at the exact relied-on resolutions `(n_mu, n_l) = (128, 256)` for $\tau_{\gamma\gamma}$ and `(n_gamma, n_time) = (400, 400)` for the kinetic PDE.

### 2.1 Governing Equations & Mechanism-Specific Physical Prescriptions
1. **Full-Angle Stratified BLR + Dusty Torus + Accretion Disk/Corona Radiation Field & $\gamma\gamma$ Opacity:** Finite-thickness stratified spherical BLR ($r\in[0.85,1.15]\,R_i$, 12 volume-weighted radial sub-shells, $\xi_{\rm BLR}=0.10$, 8 principal lines from He II LyC 54.4 eV at $0.5\,R_{\rm BLR}$ to H$\alpha$ 1.89 eV at $2.0\,R_{\rm BLR}$) + 8-bin $T=1000\text{ K}$ blackbody dusty torus ring at $R_{\rm DT}=2.5\,L_{D,46}^{1/2}\text{ pc}$ ($\xi_{\rm DT}=0.30$) + Shakura–Sunyaev accretion disk ring ($10\,R_S, 15\text{ eV}, L_D$) and X-ray corona ($30\,R_S, 2\text{ keV}, 0.05\,L_D$; Ghisellini & Tavecchio 2009). External BLR/DT $\gamma\gamma$ optical depth $\tau_{\gamma\gamma}(E_{\rm rest}, d)$ depends on the dissipation distance $d$ along the jet ray and tests emission location rather than internal dissipation physics.
2. **Time-Dependent Jones (1968) Klein–Nishina Kinetic Continuity Solver:** Solves
   $$\frac{\partial N(\gamma, t')}{\partial t'} - \frac{\partial}{\partial\gamma}\!\left[\left(|\dot{\gamma}_{\rm syn}(\gamma, B')| + \sum_i |\dot{\gamma}_{{\rm IC},i}(\gamma; u'_i, \epsilon'_i)|\right) N(\gamma, t')\right] + \frac{N(\gamma, t')}{t'_{\rm esc}} = Q(\gamma, t')$$
   via unconditionally positive, flux-conservative implicit backward-Euler upwind discretization (`solve_banded((0, 1), ...)`), exact Jones (1968) / Moderski et al. (2005) $f_{\rm KN}(b)$ (16-pt Gauss–Legendre for $b<0.1$, dilogarithm for $b\ge 0.1$, accurate to $<10^{-12}$), exact Jones IC emissivity, and synchrotron R-band emissivity.
3. **Explicit Mechanism-Specific Parameterizations (No Shared Jet-Scale Shortcut):** Under upstream conical magnetic flux conservation $B'_0(d) = 0.4\,\mathrm{G}\,(d/\mathrm{pc})^{-1}$ (Ghisellini & Tavecchio 2009), each model evaluates its own `400 × 400` kinetic observables in its own comoving frame:
   - **Model A (Full-Jet Conical Shock):** Comoving radius $r' = \theta_j d$, field $B' = B'_0(d)$, bulk $(\Gamma_j, \delta_j)$, open post-shock advective escape $t'_{\rm esc} = 3\,r'/c$ (downstream flow $v'\approx c/3$), causal bound $d_{\max}^{\rm A} = c\delta_j\tau_{\rm var}/\theta_j$.
   - **Model B (Standing Hydrodynamic Recollimation Pinch):** Comoving radius $r' = f_{\rm pinch}\theta_j d$ ($f_{\rm pinch}\in\{0.05, 0.08, 0.13, 0.20, 0.30, 0.45, 0.65, 0.80, 1.00\}$, recovering Model A identically at $f_{\rm pinch}=1.0$), toroidal flux-compressed field $B'_{\rm pinch} = B'_0(d)/f_{\rm pinch}$, post-shock deceleration factor $(0.75 + 0.25\,f_{\rm pinch})$, open advective escape $t'_{\rm esc} = 3\,r'/c$. To map the exact physical boundary separating Model B from Model C without assuming any $CD$ prior, we run four VLBA ablations: `B_comp_esc20` ($B'=B'_0/f$, $t'_{\rm esc}=20\,r'/c$), `B_uncomp_esc3` (uncompressed $B'=B'_0$, $t'_{\rm esc}=3\,r'/c$), `B_cap3_esc3` ($B'=\min(B'_0/f, 3\,B'_0)$, $t'_{\rm esc}=3\,r'/c$), and `B_cap3_esc20` ($B'=\min(B'_0/f, 3\,B'_0)$, $t'_{\rm esc}=20\,r'/c$).
   - **Model C (Compton-Dragged Reconnection Plasmoids):** Comoving plasmoid radius $r''_p = f_p\theta_j d$ with single self-consistent $f_p = 0.05$ ($w''_\perp = 0.10\,\theta_j d$, sensitivity-checked at $f_p = 0.025$ and $0.10$), **PIC-calibrated internal plasmoid magnetic field** $B''_p = \sqrt{2}\,B'_0(d)$ ($u''_{B,p} = 2\,u'_{B,0}$, Sironi, Giannios & Petropoulou 2016; Christie et al. 2019 Sec. 2.1 — replacing the original submission's mistaken assumption $B''_p \le B'_0$), exact source-specific relativistic viewing-angle kinematics ($\cos\theta_{\rm obs} = (1 - 1/(\Gamma_j\delta_j))/\beta_j$, $\cos\theta_{\rm rec} = (\cos\theta_{\rm obs}-\beta_j)/(1-\beta_j\cos\theta_{\rm obs})$, guaranteeing $\delta_j \equiv \delta_{j,\rm VLBA}$ and $\delta_p \le 2\,\Gamma_{\rm lab}$ identically) fed directly into `solve_flare_kinetics`, and **closed magnetic-island electron confinement** ($t''_{\rm esc}\to\infty$, implemented as $10^6\,r''_p/c$, matching Petropoulou et al. 2016 Eq. 8 & Christie et al. 2019 Eq. 2). Alongside apples-to-apples light-crossing causality ($t_{\rm var} \ge r''_p/(c\delta_p)$), we evaluate Petropoulou et al. (2016, Eq. 18) plasmoid growth-timescale causality ($\Delta t_{1/2} \approx (1 - 1/\sqrt{2}) w''_f / (\beta_g c \delta_p) \approx 5.86\,r''_p/(c\delta_p)$ at $\beta_g=0.1$) and explicit mechanism ablations (`esc=20`, `esc=3`, `boost=1`, and causality removed).
4. **Exact Beloborodov (2017) Force Balance:** Coupling magnetic pushing force $f'_{\rm push} = \xi (u'_B / 2 r'_p)(1 - u_p^2/\sigma)$ ($\xi=0.10$) to relativistic Compton drag $f'_{\rm drag,\parallel} = n'_e\sigma_T[1 + \frac{2}{3}\langle(\gamma_e^2-1)f_{\rm KN}\rangle] u'_{\rm ext} F_{\rm proj}(u_p, \theta_{\rm rec})$ with exact axisymmetric stress-energy tensor projection $F_{\rm proj} = \Gamma_p^2[\beta_p(1+p_{\parallel\parallel}) - (1+\beta_p^2)\bar{\mu}'\cos\theta_{\rm rec}]$ cancels $n'_e$ identically and yields $1 - u_p^2/\sigma = \mathcal{C}_{\rm drag}(d) F_{\rm proj}(u_p,\theta_{\rm rec})$ with $\mathcal{C}_{\rm drag} = 4[1+\frac{2}{3}\langle(\gamma_e^2-1)f_{\rm KN}\rangle]\ell'_{\rm ext}/(\xi\sigma\mu_{\rm eff})$, where $\ell'_{\rm ext}=\sigma_T u'_{\rm ext} r'_p/(m_e c^2)$ and $\mu_{\rm eff}=\rho'/(n'_e m_e)$.

### 2.2 Limiting Cases & 4-Level Numerical Convergence Tables

All four limiting-case benchmarks pass identically: (1) Gould & Schréder peak `0.25564 sigma_T` at `s = 1.9678`, head-on Ly$\alpha$ threshold `25.6000 GeV`, $f_{\rm KN}$ continuity `5.41e-7` at $b=0.1$; (2) thin-shell radiation errors `(7.67e-9, 1.80e-4, 7.66e-10)`; (3) Dmytriiev+2025 4FGL J0733.8+0455 ($d=0.95\,R_{\rm BLR} \implies E_{\tau=1}=7.21\text{ GeV}$ obs, $\tau(10\text{ GeV})=3.94$ vs `29.04` at $0.5\,R_{\rm BLR}$ and `0.00` at $1.5\,R_{\rm BLR}$) & Meyer+2019 Table 5 benchmarks; (4) zero-drag Christie+2019 $\Gamma_p=\sqrt{11}$ (`err = 1.34e-16`), Beloborodov tensor projections (`<2e-16`), $\mathcal{D}(\sigma=30)/\mathcal{D}(\sigma=10) = 0.9692$, and kinetic particle conservation `<3e-14`.

| $\tau_{\gamma\gamma}$ Grid $(N_\mu \times N_l)$ (3C 454.3, $0.95\,R_{\rm BLR}$) | $\tau(50/100\text{ GeV})$ | $E_{\tau=1}^{\rm obs}$ (GeV) | Kinetic Grid $(N_\gamma \times N_t)$ ($0.5\,R_{\rm DT}$) | `esc=20` lag / $\tau_{\rm dec}$ / $\beta_{\rm LP}$ | **Closed (`esc=1e6`)** `cent_lag` / $\tau_{\rm dec}$ (hr) | **Shock (`esc=3`)** `cent_lag` / $\tau_{\rm dec}$ (hr) |
|---|---|---|---|---|---|---|
| $32 \times 64$ | `7.9677 / 24.0137` | `15.0141` | $100 \times 100$ | `+1.8548 / 19.3788 / 0.06823` | `+21.3539 / 28.6884` | `+1.2341 / 7.0792` |
| $64 \times 128$ | `9.0350 / 24.9419` | `14.8404` | $200 \times 200$ | `+1.9275 / 18.8027 / 0.06875` | `+19.4410 / 26.0409` | `+1.3449 / 7.0902` |
| **$128 \times 256$ (prod)** | **`8.5565 / 24.5080`** | **`14.9342`** | **$400 \times 400$ (prod)** | **`+1.9883 / 18.1889 / 0.06834`** | **`+18.4136 / 24.8112`** | **`+1.4053 / 6.9316`** |
| **$256 \times 512$ ($2\times$)** | **`8.5810 / 24.6662`** | **`14.9306`** | **$800 \times 800$ ($2\times$)** | **`+2.0141 / 17.6900 / 0.06824`** | **`+17.8989 / 24.2228`** | **`+1.4361 / 6.9330`** |

From production (`128 × 256`, `400 × 400`) to $2\times$ finer grids: $E_{\tau=1}$ converges to `0.024%`, $\beta_{\rm LP}$ to `0.15%`, closed-island `cent_lag` / $\tau_{\rm dec}$ to `2.8% / 2.4%`, and shock-advection `cent_lag` / $\tau_{\rm dec}$ to `2.1% / 0.02%`.

---

## 3. Equal-Terms, Mechanism-Specific Confrontation Across 28 Flares & 37 Flare Pairs

Executed at exact `128 × 256` and `400 × 400` resolutions in [flare_mechanisms_analysis.py](file://flare_mechanisms_analysis.py) (outputs in [analysis_results.json](file://analysis_results.json)).

### 3.1 Transparent Audit of the Original Shared Jet-Scale Baseline (VLBA)

We first reproduce the original submission's shared jet-scale baseline (all models sharing one jet-frame kinetic profile at `esc=20`) and its equal-terms ablations:

| Shared Jet-Scale VLBA Variant | A (Conical) | B Global | B Per-Flare | C (Plasmoid) | Diagnostic Finding |
|---|---|---|---|---|---|
| Original (with $CD\ge 2$, zero neg-lag on C, 28 flares) | `142.37` | `133.51` | `110.35` | `5.43` | Unearned `-39.95` neg-lag advantage on C |
| Equal negative-lag penalty (with $CD\ge 2$, 28 flares) | `142.37` | `133.51` | `110.35` | **`45.38`** | Raises C from `5.43` to `45.38` |
| **No $CD\ge 2$ floor** + equal neg-lag (28 flares) | `132.94` | `46.22` | **`46.22`** | **`45.38`** | Pinch (`f=0.05`) gets free uncompressed lags |
| **No $CD\ge 2$ floor** (26 ex-neg-lag flares) | `89.64` | `6.27` | **`6.27`** | **`5.43`** | Only `0.84` separation under shared profile |
| Model C with `minijet_boost = 1` or causality removed | — | — | — | **`5.43`** | Boost & causality untested in shared profile |

This confirms that the shared jet-scale comparison could not distinguish a pinched shock from plasmoids once the assumed $CD\ge 2$ floor and asymmetric negative-lag carve-out were removed (`6.27 / 46.22` here vs. `6.24 / 46.19` on the original 15-node kinetic grid, a `0.03` interpolation difference), and did not test plasmoid-scale kinetics. We replace it below with **mechanism-specific `400 × 400` kinetics** on **strictly equal terms**.

### 3.2 Mechanism-Specific Cooling-Lag & Opacity Profiles Across the 9 FSRQs (VLBA, `400 × 400`)

| FSRQ | $d_{\min}(\tau\le 2)/R_{\rm BLR}$ | Model A Lag (BLR / `0.5 R_DT`, hr) | Model B (`f=0.08`) Lag (`0.5 R_DT`, hr) | **Model C Closed Fast** Lag (`0.8 R_BLR` / `0.5 R_DT` / `2 R_DT`, hr) | Model C `boost=1` Lag (`0.5 R_DT`, hr) | Model C Open (`esc=3`) Lag (`2 R_DT`, hr) | Observed Acharyya+21 LCCF Lags (hr) |
|---|---|---|---|---|---|---|---|
| **3C 454.3** | `1.78` | `+0.18 / +19.87` | **`+1.48`** | `+0.02 / +0.99 / +30.19` | `+19.60` | **`+2.56`** | `+11.5±3.3` (Dec09), `+0.1±1.3` (Nov10) |
| **CTA 102** | `1.22` | `+0.09 / +9.59` | **`+0.93`** | `+0.01 / +0.54 / +19.28` | `+9.78` | **`+0.76`** | `-13.9±1.7` (Sep12), `+5.6±7.2` (Feb16) |
| **B2 1520+31** | `1.84` | `+0.40 / +16.88` | **`+0.15`** | `+0.03 / +2.42 / +43.52` | `+10.16` | **`+2.20`** | Inconclusive |
| **PKS 1510-089** | `1.43` | `+0.06 / +5.54` | **`+0.22`** | `+0.01 / +0.32 / +10.70` | `+5.55` | **`+0.12`** | `+17.5±2.4` (Nov11), `+25.5±8.0` (Feb12) |
| **PKS 1502+106** | `2.06` | `+0.13 / +12.98` | **`+0.62`** | `+0.01 / +0.79 / +29.67` | `+12.41` | **`+0.82`** | `+10.6±4.1` (Feb09), `+0.5±2.7` (Jul15) |
| **PKS 1424-41** | `1.97` | `+0.23 / +16.34` | **`+0.31`** | `+0.02 / +1.18 / +39.73` | `+13.12` | **`+0.81`** | Inconclusive |
| **3C 279** | `1.36` | `+0.20 / +14.10` | **`+0.25`** | `+0.02 / +0.95 / +31.57` | `+11.29` | **`+0.52`** | `+0.9±2.8` (Jun15) |
| **4C 21.35** | `1.31` | `+0.32 / +24.32` | **`+0.56`** | `+0.04 / +3.68 / +93.80` | `+20.20` | **`+1.18`** | `-5.8±0.4` (Jun10) |
| **PKS 0454-234** | `2.04` | `+0.14 / +12.56` | **`+0.45`** | `+0.01 / +0.69 / +24.11` | `+11.74` | **`+0.64`** | Inconclusive |

Two mechanism-specific effects emerge directly from the `400 × 400` PDE: (i) pinching Model B to $f=0.08$ collapses the `0.5 R_DT` cooling lag by **$10\text{–}100\times$** (to `0.15–1.48 hr`) due to compressed-field synchrotron cooling and advective escape; (ii) exact viewing-angle minijet beaming ($\Gamma_{\rm lab}, \delta_p$) shortens observer-frame cooling as $\Gamma_{\rm lab}^{-3/2}\delta_p^{-1/2}$, shifting closed-island Model C's 10–25 hr lags from `0.5 R_DT` out to `1.5–2.6 R_DT` (`38–64 R_BLR`, overlapping Kundu+2025's PKS 1510-089 locations of `30–57 R_BLR`), whereas **open escape (`esc=3`) collapses those lags to `0.12–2.56 hr` even at `2 R_DT`**.

### 3.3 Equal-Terms Mechanism-Specific 28-Flare & 26-Flare Comparison (Primary: Observed-Only; Secondary: With $CD\ge 2$ Prior)

All three single-zone models receive the **identical** negative-lag penalty (`+39.95`) on 28 flares; nested monotonicity $\chi^2_{B,\rm pf}\le \chi^2_{B,\rm glob}\le \chi^2_A$ is verified on $28/28$ flares across every bracket and prior setting. BIC counts $k=28/26$ distances for Model A, $+1$ global $f_{\rm pinch}$ ($29/27$) or per-flare $f_{{\rm pinch},k}$ ($56/52$) for Model B, $+1$ global $f_p$ ($29/27$) for `boost=1` Model C, and $+3$ global $(f_p,\sigma,\mu_{\rm eff})$ ($31/29$) for dragged Model C:

| Bracket & Constraint Set | $N_{\rm obs}$ | Model A ($k=28/26$) $\chi^2$ / BIC | Model B Global ($k=29/27$) $\chi^2$ / BIC ($f_{\rm glob}$) | Model B Per-Flare ($k=56/52$) $\chi^2$ / BIC | **Model C Closed Fast ($k=31/29$) $\chi^2$ / BIC (Pass)** |
|---|---|---|---|---|---|
| **VLBA — Observed-Only (26 ex-neg)** | **70** | `88.25 / 198.71` (`14/26`) | `42.55 / 157.25` (`0.20`) | `36.55 / 257.47` (`22/26`) | **`1.00 / 124.21` (`26/26`)** |
| **VLBA — Observed-Only (All 28, eq. lag)** | **76** | `131.66 / 252.92` | `82.50 / 208.09` (`0.20`) | `76.50 / 319.02` | **`40.95 / 175.20`** |
| **Causal $1/\Gamma_j$ — Observed-Only (26)** | **70** | `435.39 / 545.85` (`4/26`) | `67.92 / 182.63` (`0.05`) | `58.97 / 279.89` (`22/26`) | **`7.81 / 131.01` (`25/26`)** |
| **Causal $1/\Gamma_j$ — Observed-Only (28)** | **76** | `497.73 / 618.99` | `107.87 / 233.46` (`0.05`) | `98.92 / 341.45` | **`47.76 / 182.01`** |
| **Canonical $[0.10,0.20]$ — Obs-Only (26)** | **70** | `1981.70 / 2092.16` (`3/26`) | `89.80 / 204.51` (`0.05`) | `89.78 / 310.70` (`19/26`) | **`21.89 / 145.09` (`22/26`)** |
| **Canonical $[0.10,0.20]$ — Obs-Only (28)** | **76** | `2063.61 / 2184.87` | `131.04 / 256.63` (`0.05`) | `131.02 / 373.54` | **`61.84 / 196.09`** |
| *VLBA — With $CD\ge 2$ prior (26 / 28)* | *96 / 104* | `99.24 / 142.64` | `96.66 / 139.06` (`0.80`) | `75.26 / 116.34` (`16/26`) | **`1.00 / 40.95`** (`BIC 133.37/184.93`) |
| *Causal $1/\Gamma_j$ — With $CD\ge 2$ (26 / 28)* | *96 / 104* | `447.46 / 509.80` | `316.10 / 368.09` (`0.45`) | `247.42 / 296.22` (`4/26`) | **`7.81 / 47.76`** (`BIC 140.17/191.73`) |
| *Canonical — With $CD\ge 2$ (26 / 28)* | *96 / 104* | `1993.77 / 2075.68` | `669.43 / 732.62` (`0.30`) | `487.72 / 547.52` (`3/26`) | **`21.89 / 61.84`** (`BIC 154.25/205.81`) |

**Model B Physical Decomposition (VLBA, 26 / 28 Flares — Mapping the Exact Separation Boundary):**

| Model B Variant | Physical Assumptions | Obs-Only (26 / 28) Global | Obs-Only (26 / 28) Per-Flare | With $CD\ge 2$ (26 / 28) Global | With $CD\ge 2$ (26 / 28) Per-Flare |
|---|---|---|---|---|---|
| **Full Model B** | $B'=B'_0/f$, open advection $t'_{\rm esc}=3\,r'/c$ | `42.55 / 82.50` | **`36.55 / 76.50`** | `96.66 / 139.06` | `75.26 / 116.34` |
| `B_comp_esc20` | $B'=B'_0/f$ alone (artificially long `esc=20`) | `40.34 / 80.29` | **`34.53 / 74.48`** | `94.93 / 137.33` | `73.09 / 114.17` |
| `B_uncomp_esc3` | Open advection `esc=3` alone ($B'=B'_0$) | `33.21 / 73.16` | **`22.01 / 61.96`** | `50.98 / 91.13` | `37.78 / 77.73` |
| `B_cap3_esc3` | $3\times$-capped compression, open `esc=3` | `24.64 / 64.59` | **`21.52 / 61.47`** | `96.66 / 139.06` | `68.44 / 109.52` |
| `B_cap3_esc20` | $3\times$-capped compression **AND** `esc=20` | `5.24 / 45.19` | **`5.22 / 45.17`** | `94.93 / 137.33` | `65.10 / 106.19` |

In observed-only VLBA, `36.01` of Model B's `36.55` 26-flare $\chi^2$ arises from the 4 positive-lag flares (`A21_01`: `9.62`, `A21_07`: `11.35`, `A21_08`: `9.41`, `A21_09`: `5.63`). Model C (`1.00`) beats Model B on observed-only VLBA data whenever the pinch either compresses magnetic flux as $B'\propto f^{-1}$ (`34.53`) or has open shock advection $t'_{\rm esc}=3\,r'/c$ (`21.52–22.01`); only simultaneously capping compression at $3\times$ AND retaining electrons for $t'_{\rm esc}\ge 20\,r'/c$ lowers Model B to `5.22` (which still fails at `65.10` / `94.93` once $CD\ge 2$ is enforced).

**Magnetic-Field & Electron-Slope Robustness Sweep (VLBA, Exact `400 × 400`, 26 Non-Negative-Lag Flares):**

| Sweep Variant | $B'_0(1\text{ pc})$ / $B''_p/B'_0$ / $p_{\rm inj}$ | Obs A | Obs B glob / pf | **Obs C closed** | Obs `C_b1` | **Obs `C_esc3`** | Obs PGS16 (`C` vs `b1`) | $CD\ge 2$ Bpf / C / `C_b1` |
|---|---|---|---|---|---|---|---|---|
| Weak jet field ($0.25\times$) | `0.1 G / √2 / 2.4` | `84.50` | `26.45 / 24.19` | **`0.25`** | `0.69` | **`66.60`** | `12.52` vs `18.52` | `35.19 / 0.25 / 0.69` |
| Half jet field ($0.5\times$) | `0.2 G / √2 / 2.4` | `85.78` | `32.59 / 30.45` | **`0.37`** | `0.69` | **`66.63`** | `12.76` vs `20.15` | `49.84 / 0.37 / 3.59` |
| **Fiducial** | **`0.4 G / √2 / 2.4`** | **`88.25`** | **`42.55 / 36.55`** | **`1.00`** | **`0.73`** | **`66.71`** | **`13.47` vs `25.46`** | **`75.26 / 1.00 / 25.42`** |
| Double jet field ($2\times$) | `0.8 G / √2 / 2.4` | `91.34` | `60.34 / 43.07` | **`0.43`** | `1.97` | **`67.01`** | `13.36` vs `37.38` | `146.40 / 9.21 / 125.77` |
| Uncompressed plasmoid | `0.4 G / 1.0 / 2.4` | `88.25` | `42.55 / 36.55` | **`0.54`** | `0.67` | **`66.70`** | `12.88` vs `22.00` | `75.26 / 0.54 / 10.82` |
| Core PIC plasmoid ($2\times$) | `0.4 G / 2.0 / 2.4` | `88.25` | `42.55 / 36.55` | **`0.27`** | `1.09` | **`66.75`** | `12.90` vs `30.66` | `75.26 / 1.60 / 60.07` |
| Hard injection | `0.4 G / √2 / 2.0` | `87.13` | `41.65 / 35.91` | **`0.33`** | `0.70` | **`65.22`** | `12.99` vs `23.94` | `80.90 / 0.33 / 25.10` |
| Soft injection | `0.4 G / √2 / 3.0` | `89.38` | `43.77 / 37.47` | **`0.19`** | `0.89` | **`67.60`** | `12.58` vs `27.44` | `83.00 / 0.21 / 25.97` |

Across a $64\times$ span in jet magnetic energy density ($B'_0(1\text{ pc})=0.1\text{–}0.8\text{ G}$), the full PIC envelope-to-core internal field range ($B''_p/B'_0=1.0\text{–}2.0$), and hard-to-soft electron spectra ($p_{\rm inj}=2.0\text{–}3.0$), closed-island Model C (`0.19–1.00`) consistently beats Model B (`24.19–43.07`) and open-escape Model C (`65.22–67.60`) on strictly observed-only data, and PGS16 growth-timescale causality favors minijet beaming across every point (`12.52–13.47` vs `18.52–37.38`).

**4-Level MC Uncertainty-Propagation Convergence Ladder (VLBA, Observed-Only, 26 Non-Negative-Lag Flares; independent RNG seed per $N_{\rm MC}$):**

| $N_{\rm MC}$ | Mean $P_{\rm feas}$ (A) | Mean $P_{\rm feas}$ (B) | Mean $P_{\rm feas}$ (C) | $\chi^2_{\rm A}$ | $\chi^2_{B,\rm glob}$ | $\chi^2_{B,\rm pf}$ | $\chi^2_{\rm C}$ |
|---|---|---|---|---|---|---|---|
| `500` | `0.1734` | `0.7206` | `0.9394` | `88.31` | `42.60` | `36.57` | `1.00` |
| `2,000` | `0.1722` | `0.7254` | `0.9408` | `87.85` | `42.45` | `36.50` | `1.00` |
| **`8,000` (relied-on)** | **`0.1711`** | **`0.7233`** | **`0.9393`** | **`88.40`** | **`42.31`** | **`36.32`** | **`1.00`** |
| **`16,000` ($2\times$ check)** | **`0.1724`** | **`0.7236`** | **`0.9391`** | **`88.34`** | **`42.42`** | **`36.42`** | **`1.00`** |

### 3.4 Plasmoid-Scale Mechanism Ablations — What the 28 Flares Do and Do Not Test

We ablate confinement, minijet beaming, causality, growth-timescale causality (Petropoulou et al. 2016 Eq. 18), $f_p$, and $\mu_{\rm eff}$ across all three brackets (`26` non-negative-lag flares shown; add `+39.95` for equal-terms `28`-flare totals):

| Opening Bracket & Prior | **Model C Full** (`closed, boost`) | Leaky (`esc=20`) | **Open (`esc=3`)** | **`boost = 1` (closed)** | Causality Removed | **PGS16 Growth** (`boost`) | **PGS16 Growth** (`boost = 1`) |
|---|---|---|---|---|---|---|---|
| **VLBA — Observed-Only ($N=70$)** | **`1.00`** (`BIC 124.21`) | `36.30` | **`66.71`** | **`0.73`** (`BIC 115.44`) | `0.98` | **`13.47`** (`24/26`) | **`25.46`** |
| **Causal $1/\Gamma_j$ — Obs-Only ($N=70$)** | **`7.81`** (`BIC 131.01`) | `8.36` | **`53.35`** | **`15.49`** (`BIC 130.20`) | `0.62` | **`39.86`** (`21/26`) | **`112.11`** |
| **Canonical — Obs-Only ($N=70$)** | **`21.89`** (`BIC 145.09`) | `22.49` | **`40.55`** | **`46.82`** (`BIC 161.53`) | `0.17` | **`75.05`** (`12/26`) | **`233.25`** |
| *VLBA — With $CD\ge 2$ ($N=96$)* | **`1.00`** (`BIC 133.37`) | `36.69` | `69.42` | **`25.42`** (`BIC 148.66`) | `0.98` | `13.47` | **`50.08`** |
| *Causal $1/\Gamma_j$ — With $CD\ge 2$ ($N=96$)* | **`7.81`** (`BIC 140.17`) | `8.50` | `53.85` | **`39.79`** (`BIC 163.03`) | `0.62` | `39.86` | **`137.74`** |
| *Canonical — With $CD\ge 2$ ($N=96$)* | **`21.89`** (`BIC 154.25`) | `22.49` | `40.71` | **`72.28`** (`BIC 195.51`) | `0.17` | `75.05` | **`259.42`** |

*(Model C VLBA sensitivity: across $\mu_{\rm eff}\in\{30, 60, 100, 200, 1836\}$, $\chi^2_{26}$ stays `0.77–1.45` [PGS16 `13.24–13.43`]; across $f_p\in\{0.025, 0.050, 0.100\}$, $\chi^2_{26}$ is `1.32, 1.00, 2.34` [PGS16 `5.35, 13.75, 22.90`].)*

**Exact Physical Verdict from the Ablation Table:**
1. **Closed magnetic-island confinement IS directly tested by the 26 flares** across all brackets without any $CD$ prior (`1.00` vs `66.71` open / `36.30` leaky under VLBA; `7.81` vs `53.35` under $1/\Gamma_j$; `21.89` vs `40.55` under canonical). Leaky `esc=20` strongly degrades VLBA (`36.30`) while remaining close to closed confinement under wider brackets (`8.36` vs `7.81`, `22.49` vs `21.89`) because $r''_p=0.05\,\theta_j d$ is $4\text{–}10\times$ smaller under tight VLBA collimation ($\theta_j\approx 0.25/\Gamma_j$), pushing $20\,r''_p/c$ below the observed 10–25 hr cooling lags whereas open $3\,r''_p/c$ truncates them across all three brackets. **Direct 6-hr Welsh LCCF check (`400 × 400`, median over 6 bin-edge phases):** Under instantaneous impulse injection ($t''_{\rm inj}=r''_p/c$), the simultaneous sub-hour rise anchors the 6-hr Welsh LCCF peak at `+3.0 to +5.4 hr` even when the cooling centroid lag is `+9.5 to +25.1 hr`; under physical Petropoulou et al. (2016) growth-time injection ($t''_{\rm inj}=10\text{–}25\,r''_p/c$), closed islands directly reproduce large positive 6-hr Welsh LCCF lags (**`+9.48 to +20.99 hr`** in 3C 454.3 at `38–50 R_BLR`, obs `+11.5±3.3 hr`; **`+8.01 to +18.21 hr`** in PKS 1502+106, obs `+10.6±4.1 hr`; **`+6.17 to +12.87 hr`** in PKS 1510-089 at `57–64 R_BLR`, obs `+17.5±2.4 / +25.5±8.0 hr`), whereas open escape (`esc=3`, $t''_{\rm inj}=10\,r''_p/c$) collapses to **`0.03–1.03 hr`** under both estimators.
2. **Relativistic minijet beaming ($\delta_p/\delta_j > 1$) is NOT favored under tight VLBA collimation with pure light-crossing causality and no $CD$ prior:** `boost = 1` closed islands give $\chi^2_{26}=0.73$ ($\mathrm{BIC}=115.44$) vs `1.00` ($\mathrm{BIC}=124.21$) for boosted plasmoids, and removing causality changes `1.00` only to `0.98`. Under that combination, these 28 flares test **sub-jet compactness + weak magnetic compression ($B''_p=\sqrt{2}B'_0$) + closed-island confinement**, not minijet beaming.
3. **Relativistic minijet beaming IS directly tested** once any one of three physical conditions holds: (a) wider opening angles $\theta_j \ge 1/\Gamma_j$ (observed-only $\Delta\chi^2 = +7.68$ to $+24.93$, causality active against `0.62` / `0.17` when removed); (b) Petropoulou et al. (2016, Eq. 18) plasmoid growth-timescale causality ($\Delta t_{1/2}\approx 5.86\,r''_p/(c\delta_p)$, observed-only $\Delta\chi^2 = +11.99$ VLBA, $+72.25$ $1/\Gamma_j$, $+158.20$ canonical); or (c) the FSRQ $CD \ge 2$ floor alongside PIC $B''_p=\sqrt{2}\,B'_0$ ($\Delta\chi^2 = +24.42$ VLBA, $+31.98$ $1/\Gamma_j$, $+50.39$ canonical, because boosting $u''_{\rm ext}\propto (\Gamma_{\rm lab}/\Gamma_j)^2$ offsets $u''_{B,p}=2\,u'_{B,0}$).

### 3.5 Computed Multi-Plasmoid Negative-Lag Audit, Intra-Source Scaling, & Kundu+2025 Check

- **Multi-plasmoid 6-hr binned LCCF negative-lag audit (`400 × 400`, [physics_kernel.py](file://physics_kernel.py)):** Using exact boxcar 6-hr bin-averaging and Welsh (1999) LCCF matching Acharyya+2021 Sec. 4.3:
  - *Same-site stochastic chains with common injection ($p_{\rm inj}=2.4, \gamma_{\max}=2000$, SGP16 size–velocity anti-correlation, 500 realizations):* **4C 21.35** (`d = 8 R_BLR`, obs `-5.8 ± 0.4 hr`) yields `0.0%` below `-2 hr` (`[p10, p50, p90] = [+0.77, +1.40, +2.59] hr`, median $r_{\rm pk}=0.871$); **CTA 102** (`d = 10 R_BLR`, obs `-13.9 ± 1.7 hr`) yields `0.0%` below `-2 hr` (`[p10, p50, p90] = [+0.10, +0.34, +0.97] hr`, median $r_{\rm pk}=0.964$). Adding **unordered random per-plasmoid spectral scatter** ($p_i\in[1.80, 2.80]$, $\gamma_{\max,i}\in[800, 8000]$, 500 realizations) still yields only `0.4%` (`[+0.94, +1.87, +3.79] hr`, 4C 21.35) and `0.2%` (`[-0.02, +0.32, +1.25] hr`, CTA 102) below `-2 hr`, and **`0.0%`** within `±3 hr` of either observed lag. Same-site unordered plasmoid chains do **not** reproduce these negative lags.
  - *Two-component spectrally distinct BLR-edge bursts ($d = 2 R_{\rm BLR}$, softer envelope $p=2.8, \gamma_{\max}=800$ followed by harder merger/second component $p=1.8, \gamma_{\max}=8000$):* Delay `8.1 hr` in 4C 21.35 yields **`-4.63 hr`** ($r_{\rm pk}=0.995$); delay `19.5 hr` in CTA 102 yields **`-14.10 hr`** ($r_{\rm pk}=0.814$). Because this requires distinct component spectra (a multi-zone structure not unique to reconnection), negative lags are penalized equally across all single-zone models in Sec. 3.3.
- **Intra-source power scaling ($d_{\rm rec}\propto P_{\rm jet}^{1/(2-\kappa)}$):** Using the mechanism-specific distances $d_{\rm best,C}$, $\Delta\log d_{\rm best}$ shows no correlation with $\Delta\log F_{\rm peak}$ across all 9 Acharyya+2021 pairs ($r=+0.010, p=0.979$) or strictly the 5 pairs with distinct per-flare distance diagnostics (`3C 279`, `3C 454.3`, `CTA 102`, `PKS 1502+106`, `PKS 1510-089`: $r=-0.029, p=0.963$, `2/5` brighter-is-closer — `3C 454.3` Nov 2010 `5.5×` brighter yet closer at `1.81` vs `38.44 R_BLR`, and `3C 279` Dec 2013 brighter yet closer at `1.22` vs `11.73 R_BLR`). Across Kundu+2025's 11 multi-flare sources, intra-source distance swings by a median factor of **`2.46×`** (up to `13.7×` in 3C 279).
- **Kundu+2025 kinetic check (`400 × 400`, `128 × 256`):** Reproduces the steep monotonic drop of $R_{\gamma/\rm opt}(d)$ across 4 overlapping FSRQs (`3C 454.3`, `PKS 1510-089`, `PKS 0454-234`, `3C 279`), and confirms that a $10\times$ pinch suppresses $R_{\gamma/\rm opt}$ by **`264–315×`** (`276×`, `264×`, `289×`, `315×` — combining $f_{\rm pinch}^{-2}=100\times$ magnetic-energy compression with the $3.16\times$ downward shift in R-band resonant Lorentz factor $\gamma_R\propto B'^{-1/2}$).
- **Spectral-curvature (`beta_LP`) audit vs. Acharyya+2021 Table 4 (`400 × 400`):** Across all 18 Acharyya+2021 flares at their best-fit VLBA distances (all outside `1.15 R_BLR`), intrinsic 0.1–30 GeV curvature is modest (`median_LP = 0.014, 0.051, 0.081` vs `median_Neither = 0.023, 0.078, 0.097` for Models C, `C_b1`, B; Spearman $r = -0.44$ to $-0.53$ vs $-\Delta\mathrm{AIC}$), confirming that published `|dAIC|` values reflect Fermi-LAT photon statistics (brightest flares rejecting a power law) rather than external-opacity curvature and therefore do not separate mechanisms on summary tables.

---

## 4. Beloborodov (2017) Composition Phase Diagram & Kinetic 1 GeV / 30 GeV Flux Dominance Map

Evaluated at exact `400 × 400` / `128 × 256` with the **same** PIC internal plasmoid magnetic field $B''_p = \sqrt{2}\,B'_0(d)$ and closed-island confinement ($t''_{\rm esc}\to\infty$) as Section 3 (at canonical $f_p=0.06$, $\theta_j=1/\Gamma_j$, isolating the effect of $B''_p=\sqrt{2}\,B'_0$ and closed confinement relative to the original Section 4 calculation), yielding self-consistent local kinetic $\langle\gamma_e^2 f_{\rm KN}\rangle(d)$ rising from **`398.3`** at $0.8\,R_{\rm BLR}$ (KN regime) to **`5,874.1`** at $0.5\,R_{\rm DT}$ (Thomson regime):

| Regime | $\sigma$ | $\Gamma_j$ | $\mu_{\rm eff}$ | $L_D$ ($10^{46}$) | $\theta_{\rm rec}$ | $\mathcal{D}_{\max}$ (BLR) | $\mathcal{D}(0.5\,R_{\rm DT})$ | **$d_{\rm drag}/R_{\rm BLR}$** | $\mu_{\rm crit,BLR}$ / $\mu_{\rm crit,DT}$ | Physical Regime |
|---|---|---|---|---|---|---|---|---|---|---|
| Pure $e^\pm$ pair | 15 | 18 | 1 | 2.0 | $90^\circ$ | `163.78` | **`25.51`** | **`56.67`** (`2.27 R_DT`) | `163.8 / 25.5` | Quenched in BLR **and** DT |
| Pair-rich | 15 | 18 | 30 | 2.0 | $90^\circ$ | `5.46` | `0.85` | **`2.32`** | `163.8 / 25.5` | BLR-quenched, DT-unquenched |
| **Fiducial ($\sigma=10$)** | **10** | **18** | **60** | **2.0** | **$90^\circ$** | **`2.77`** | **`0.43`** | **`2.08`** | **`166.3 / 25.9`** | **BLR-quenched, DT-unquenched** |
| **Fiducial ($\sigma=15$)** | **15** | **18** | **60** | **2.0** | **$90^\circ$** | **`2.73`** | **`0.43`** | **`2.07`** | **`163.8 / 25.5`** | **BLR-quenched, DT-unquenched** |
| **Fiducial ($\sigma=30$)** | **30** | **18** | **60** | **2.0** | **$90^\circ$** | **`2.69`** | **`0.42`** | **`2.06`** | **`161.2 / 25.1`** | **BLR-quenched, DT-unquenched** |
| Moderate pairs | 15 | 18 | 100 | 2.0 | $90^\circ$ | `1.64` | `0.26` | **`1.11`** | `163.8 / 25.5` | Weakly BLR-quenched |
| Heavy pair-loaded | 15 | 18 | 200 | 2.0 | $90^\circ$ | `0.82` | `0.13` | `0.00` | `163.8 / 25.5` | Unquenched everywhere |
| **Pure $e^-p$** | **15** | **18** | **1836** | **2.0** | **$90^\circ$** | **`0.09`** | **`0.01`** | **`0.00`** | **`163.8 / 25.5`** | **Unquenched everywhere** |
| Low-$\Gamma$ / High-$\Gamma$ | 15 | 12 / 30 | 60 | 2.0 | $90^\circ$ | `2.81 / 4.25` | `0.30 / 0.61` | **`1.72 / 2.18`** | `168.3 / 254.9` (BLR) | BLR-quenched, DT-unquenched |
| Low-$L_D$ / 3C 454.3 | 15 | 18 | 60 | 0.2 / 7.2 | $90^\circ$ | `1.31 / 4.47` | `0.13 / 0.67` | **`1.06 / 2.22`** | `78.6 / 268.0` (BLR) | BLR-quenched, DT-unquenched |
| Head-on ($\mu=200$ / $e^-p$) | 15 | 18 | 200 / 1836 | 2.0 | $0^\circ$ | `3.27 / 0.36` | `0.51 / 0.06` | **`2.16 / 0.00`** | `653.5 / 101.2` | Pure $e^-p$ still unquenched |

**Exact Kinetic Jones-KN 1 GeV & 30 GeV Two-Peak Apparent-Flux Dominance Landscape** ($L_D=2\times10^{46}, \Gamma_j=18, \mu_{\rm eff}=60, B''_p=\sqrt{2}B'_0$, closed island, $d/R_{\rm BLR}\in[0.03, 50]$ — all BLR peaks strictly interior at `0.09–0.81 R_BLR` [1 GeV] and `1.41 R_BLR` [30 GeV]):

| $\sigma$ | $\Delta\theta_{\rm align}$ | $\Gamma_p$ (BLR / DT) | $\delta_p/\delta_j$ (BLR / DT) | Peak $d_{\rm pk}/R_{\rm BLR}$ (1 / 30 GeV) | $R_{\rm DT/BLR}$ (1 GeV) | **$R_{\rm DT/BLR}$ (30 GeV, KN+$\gamma\gamma$)** | $R_{\rm DT/BLR}$ (30 GeV, KN only) | Dominant Site (1 / 30 GeV) |
|---|---|---|---|---|---|---|---|---|
| **5** | $0^\circ$ / $10^\circ$ / $15^\circ$ | `1.53/2.10` .. `1.35/1.96` | `2.68/3.95` .. `2.12/3.02` | `0.12–0.16 / 3.2` ; `1.41 / 3.2` | `0.697 / 0.682 / 0.604` | **`1.199 / 1.159`** / `0.864` | `1.199 / 1.159 / 0.864` | BLR / **DT, DT**, BLR |
| **10** | $0^\circ$ / $5^\circ$ / $10^\circ$ | `1.98/2.82` .. `1.80/2.69` | `3.70/5.46` .. `3.07/4.33` | `0.12–0.16 / 3.2` ; `1.41 / 3.2` | `0.584 / 0.576 / 0.527` | **`1.322 / 1.298`** / `0.888` | `1.322 / 1.298 / 0.888` | BLR / **DT, DT**, BLR |
| **15** | $0^\circ$ / $5^\circ$ / $10^\circ$ / $30^\circ$ | `2.35/3.39` .. `1.80/2.93` | `4.49/6.63` .. `1.99/1.84` | `0.12–0.81 / 3.2–9.6` ; `1.41 / 3.2–7.3` | `0.529 / 0.516 / 0.443 / 0.039` | **`1.389 / 1.234`** / `0.696 / 0.074` | `1.389 / 1.234 / 0.696 / 0.040` | BLR / **DT, DT**, BLR, BLR |
| **30** | $0^\circ$ / $5^\circ$ / $10^\circ$ | `3.23/4.71` .. `2.90/4.47` | `6.29/9.30` .. `4.57/5.58` | `0.09–0.27 / 3.2–5.5` ; `1.41 / 3.2–5.5` | `0.448 / 0.433 / 0.286` | **`1.496 / 1.029`** / `0.385` | `1.455 / 1.002 / 0.353` | BLR / **DT, DT**, BLR |

**Composition Sensitivity ($\sigma=15, \Delta\theta_{\rm align}=0^\circ$):** $\mu_{\rm eff}=30 \implies (R_{1\,\mathrm{GeV}}=0.737, R_{30\,\mathrm{GeV}}=\mathbf{2.610})$; $\mu_{\rm eff}=60 \implies (0.529, \mathbf{1.389})$; $\mu_{\rm eff}=100 \implies (0.480, 0.917)$; $\mu_{\rm eff}=200 \implies (0.413, 0.600)$; pure $e^-p$ $\mu_{\rm eff}=1836 \implies (0.286, 0.358)$.

**Critical Alignment Cone $\Delta\theta_{\rm align,crit}(\sigma)$ at $\mu_{\rm eff}=60$ (DT wins inside cone):**
- At **1 GeV**: `0°` (BLR dominates at equal dissipated power for $\mu_{\rm eff}=60$).
- At **30 GeV (KN + $\gamma\gamma$)**: **`12.51°` ($\sigma=5$), `8.44°` ($\sigma=10$), `6.84°` ($\sigma=15$), `5.15°` ($\sigma=30$)** (KN-only unattenuated: `12.51°, 8.44°, 6.84°, 5.01°`).

**Self-Consistent Plasmoid-Frame Klein–Nishina Drag-Relief Check (`400 × 400`):** Evaluating $\langle\gamma_e^2 f_{\rm KN}\rangle''(u_p)$ self-consistently in the boosted plasmoid rest frame ($\Gamma_{\rm lab} = \Gamma_j\Gamma_p \le 72$) across $u_p \in [0.05, \sqrt{\sigma}]$ confirms that the opposing drag term $\mathcal{C}_{\mu=1}(u_p) F_{\rm proj}(u_p)$ remains **strictly monotonic** at both `0.8 R_BLR` and `0.5 R_DT` (unique stable equilibrium root, no bistability). Because relativistic plasmoid motion blueshifts external photons deeper into Klein–Nishina suppression, fixed-point iterative plasmoid-frame kinetics lower $\langle\gamma_e^2 f_{\rm KN}\rangle''$ from `377.4 -> 55.3` (`0.8 R_BLR`) and `5,844.2 -> 1,471.0` (`0.5 R_DT`) at $f_p=0.06$ (and `442.2 -> 60.8` and `6,350.9 -> 1,664.9` at unified $f_p=0.05$), shifting the BLR-quenched / DT-unquenched composition window downward by $4\text{–}7\times$ to richer pair loading: $\mu_{\rm crit,pl}(0.8\,R_{\rm BLR} / 0.5\,R_{\rm DT}) = \mathbf{17.0 / 6.4}$ ($f_p=0.06$) and $\mathbf{15.5 / 6.0}$ ($f_p=0.05$, vs. jet-frame upper bounds `114.9 / 25.4` and `112.2 / 23.0` at those radii). Thus the jet-frame Beloborodov (2017) table above and the plasmoid-frame iterative calculation bracket the pair-loaded site-switching window across $6 \lesssim \mu_{\rm eff} \lesssim 164$.

---

## 5. Exact Scope, Limitations, and What Remains Open

1. **Scope:** Conclusions apply to the 28 published flare summaries of Acharyya+2021 and Meyer+2019 plus the 37 tabulated flare pairs of Kundu+2025 under a stratified spherical-shell BLR ($\xi_{\rm BLR}=0.10$) + 1000 K DT ($\xi_{\rm DT}=0.30$) + disk/corona and conical $B'_0(d) = 0.4\,\mathrm{G}\,(d/\mathrm{pc})^{-1}$.
2. **Key Limitations & Open Questions:**
   - *(a) Summary-table fits & multi-zone negative lags:* Published summary tables do not contain raw Fermi-LAT FT1 photon event lists. Our multi-plasmoid audit shows that neither single-zone shocks nor same-site plasmoid chains with a common injection spectrum reproduce the negative lags in CTA 102 (`-13.9±1.7 hr`) and 4C 21.35 (`-5.8±0.4 hr`); fitting them requires multi-component / distinct-spectrum modeling, which remains open.
   - *(b) What the 28 flares test vs. leave degenerate:* Under tight VLBA collimation with pure light-crossing causality and no assumed $CD$ floor, these 28 flares test sub-jet compactness, weak magnetic compression, and closed-island electron confinement ($\Delta\chi^2_{26}=35.6\text{–}87.3$ against Models B and A; $\Delta\chi^2_{26}=65.7$ against open escape), whereas relativistic minijet beaming ($\delta_p/\delta_j > 1$) is not favored there (`boost=1` gives `0.73` vs `1.00`) and is only constrained when wider opening angles ($\theta_j\ge 1/\Gamma_j$), PGS16 growth-timescale causality, or a $CD\ge 2$ floor with $B''_p=\sqrt{2}B'_0$ is imposed. Simultaneous multi-wavelength SEDs (measuring $CD$ per flare) and minute-scale suborbital light curves are needed to test minijet beaming independently of opening-angle priors.
   - *(c) Model-predicted site switching & unmeasured jet parameters:* The Beloborodov (2017) BLR-vs.-DT site-switching boundary is a model prediction assuming equal dissipated reconnection power across BLR and DT scales and pair-loaded jets ($\mu_{\rm eff} < 164$ in the jet-frame drag upper bound at $\theta_{\rm rec}=90^\circ$, shifting down to $\mu_{\rm eff}\approx 6\text{–}17$ under self-consistent plasmoid-frame KN drag relief); direct observational measurements of FSRQ jet pair loading $\mu_{\rm eff}$, radial magnetization $\sigma(d)$, parabolic collimation $R(d)\propto d^{0.5\text{–}0.8}$, and radial dissipation efficiency $\epsilon_{\rm rec}(d)$ remain open.

---

## 6. Offline Reproduction Command

From the folder containing `run_all.py`, run the full offline kernel benchmark + equal-terms mechanism-specific 28-flare/37-pair analysis + extended verification suite (deterministic, single-threaded, $\approx 10.2\text{ min}$ on 1 CPU core using only `data/*.csv`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_all.py
```

To validate existing outputs (`kernel_benchmarks.json` and `analysis_results.json`) instantaneously:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_all.py --check-only
```

---

## 7. References (Opened Primary Sources & Catalogs Only)

1. **Acharyya, A., Chadwick, P. M., & Brown, A. M. (2021)**, *MNRAS* 500, 5297, [arXiv:2011.01073](https://arxiv.org/abs/2011.01073) (Tables 1–7, Sec. 4.3 & 6.1).
2. **Agarwal, A., Shukla, A., Mannheim, K., Vaidya, B., & Banerjee, A. (2024)**, *ApJL* 968, L1, [arXiv:2405.09612](https://arxiv.org/abs/2405.09612).
3. **Beloborodov, A. M. (2017)**, *ApJ* 850, 141, [arXiv:1701.02847](https://arxiv.org/abs/1701.02847) (Sec. 3.1–3.3, Eqs. 26 & 33–39).
4. **Christie, I. M., Petropoulou, M., Sironi, L., & Giannios, D. (2019)**, *MNRAS* 482, 65, [arXiv:1807.08041](https://arxiv.org/abs/1807.08041) (Sec. 2.1 $B''_p\simeq\sqrt{2}B'_{\rm up}$, Eq. 2 closed-island electron kinetics, Eqs. 7–8).
5. **Costamante, L., Cutini, S., Tosti, G., Antolini, E., & Tramacere, A. (2018)**, *MNRAS* 477, 4749, VizieR `J/MNRAS/477/4749` ($N=106$ FSRQs).
6. **Dermer, C. D. (1995)**, *ApJL* 446, L63, [doi:10.1086/187931](https://doi.org/10.1086/187931).
7. **Dmytriiev, A., Acharyya, A., & Böttcher, M. (2025)**, [arXiv:2502.04154](https://arxiv.org/abs/2502.04154) (Tables 1–2, 4FGL J0733.8+0455 $d/R_{\rm BLR}=0.95^{+0.09}_{-0.02}$).
8. **Ghisellini, G., & Tavecchio, F. (2009)**, *MNRAS* 397, 985, [arXiv:0902.0793](https://arxiv.org/abs/0902.0793).
9. **Golan, O., & Levinson, A. (2015)**, *ApJ* 809, 23, [arXiv:1506.08598](https://arxiv.org/abs/1506.08598).
10. **Gould, R. J., & Schréder, G. P. (1967)**, *Phys. Rev.* 155, 1404, [doi:10.1103/PhysRev.155.1404](https://doi.org/10.1103/PhysRev.155.1404).
11. **Homan, D. C. et al. (2021)**, MOJAVE XIX, *ApJ* 923, 67, [arXiv:2109.04977](https://arxiv.org/abs/2109.04977) & VizieR `J/ApJ/923/67/mojave19`.
12. **Jones, F. C. (1968)**, *Phys. Rev.* 167, 1159, [doi:10.1103/PhysRev.167.1159](https://doi.org/10.1103/PhysRev.167.1159).
13. **Jorstad, S. G. et al. (2017)**, *ApJ* 846, 98, VizieR `J/ApJ/846/98/table1,table7` (120 43 GHz VLBA knots).
14. **Kundu, A., Bala, S., Barat, S., & Chatterjee, R. (2025)**, *MNRAS*, [arXiv:2505.03010](https://arxiv.org/abs/2505.03010) (Tables 1–8, Sec. 4.1).
15. **Meyer, M., Scargle, J. D., & Blandford, R. D. (2019)**, *ApJ* 877, 39, [arXiv:1902.02291](https://arxiv.org/abs/1902.02291) (Tables 1 & 5, Sec. 5.1.1).
16. **Meyer, M., Petropoulou, M., & Christie, I. M. (2021)**, *ApJ* 912, 40, [arXiv:2012.09944](https://arxiv.org/abs/2012.09944).
17. **Moderski, R., Sikora, M., Coppi, P. S., & Aharonian, F. (2005)**, *MNRAS* 363, 954, [arXiv:astro-ph/0504388](https://arxiv.org/abs/astro-ph/0504388).
18. **Petropoulou, M., Giannios, D., & Sironi, L. (2016)**, *MNRAS* 462, 3325, [arXiv:1606.07447](https://arxiv.org/abs/1606.07447) (Eqs. 5–8, Eq. 18 growth doubling time).
19. **Roychowdhury, A. (2026)**, [arXiv:2603.14305](https://arxiv.org/abs/2603.14305).
20. **Sironi, L., Giannios, D., & Petropoulou, M. (2016)**, *MNRAS* 462, 48, [arXiv:1605.02071](https://arxiv.org/abs/1605.02071) (PIC internal plasmoid magnetic field $B''_p \simeq \sqrt{2}\,B'_{\rm up}$, size–velocity scaling).
21. **Welsh, W. F. (1999)**, *PASP* 111, 1347, [doi:10.1086/316457](https://doi.org/10.1086/316457) (Local Cross-Correlation Function used in Acharyya+2021 Sec. 4.3 and Sec. 3.5).
