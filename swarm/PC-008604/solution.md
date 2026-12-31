# PC-008604: Neutrino and Escaping Cosmic-Ray Output of Blazar Jets and Its Relation to Gamma Rays

**Status:** Revised steady-state one-zone partial solution (`result.json` with **`verdict: "partial"`**; scoped strictly to the homogeneous steady-state one-zone sub-runaway framework; unmodeled physics — explicit $\mu^\pm/\pi^\pm$ synchrotron cooling, continuous radial BLR/multi-zone jet structure, time-dependent flares, EBL attenuation, and source-by-source population fitting — are explicitly disclosed).  
**Reproduction:** `bash run_all.sh` (single-core, deterministic, self-contained in this directory).

---

## 1. Executive Summary & Exact Answer

Holding the observed broadband gamma-ray flux $F_{\rm GeV}$ (0.1–100 GeV) fixed while sweeping the hadronic gamma-ray fraction $f_{{\rm had},\gamma} \in [0, 1]$ across **7 archetype blazar states** (quiescent and flaring FSRQ, compact FSRQ, quiescent and flaring LBL, quiescent and flaring HBL) and **3 physical emission regimes** using a self-consistent steady-state 1D one-zone kinetic lepto-hadronic solver (synchrotron + SSA + full Klein-Nishina IC/EC + proton synchrotron + Bethe-Heitler + Kelner & Aharonian 2008 photopion + exact internal $\gamma\gamma \to e^+e^-$ pair-cascade reprocessing + advective/diffusive CR escape), we obtain **77 sub-runaway solutions** (**39 converged** to `tol = 5e-5`; **38 reached `max_iter`** with `converged = False` — audited via `max_iter = 250` reruns in Sec. 4.5). Median global energy ledger residual across the 77 rows is $|e_{\rm res}| = 4.48\times 10^{-7}$ (69/77 below $10^{-3}$). Another **13 excluded rows** in `sweep_results_raw.csv` (90 total) comprise 6 finite SSC-collapse points, 1 `NaN` row (`FSRQ_F_3C279 C_opaque_core`), 5 supercritical/runaway rows, and 1 high-$B$ low-$\gamma_{e,\min}$ pile-up row (`HBL_Q_Mkn421 B=100 G`, $e_{\rm res} = -0.072$, $L_\nu/L_{\rm GeV} = 3.40\times 10^{-4}$). All spectral comparisons below enforce a **uniform symmetric two-sided spectral test** (`0.75 <= rat_GeV <= 1.25`, `1/3 <= rat_opt <= 3`, `1/3 <= rat_X <= 3`, `rat_TeV <= 10`) on **converged** solutions (`sed_allowed_2s_conv`), while also tracking explicit lower-TeV (`rat_TeV >= 0.1`) and 5-band (`1/3 <= rat_MeV <= 3`) flags.

**Core quantitative findings (all scoped to steady-state homogeneous one-zone jets with power-law $\alpha_p = 1.0$, $\gamma_p^{\min} = 100$, and $t'_{\rm esc} = R'/c$ unless stated otherwise):**

1. **Mechanism dependence at fixed observed GeV flux under converged two-sided spectral constraints:**
   - **Flaring Mkn 421 (`HBL_F_Mkn421`):** Hybrid $p\gamma$+BH at $f_{{\rm had},\gamma} = 0.325$ (`converged = True`, `rat_opt = 0.82, rat_X = 0.85, rat_TeV = 0.72`) gives $L_\nu/L_{\rm GeV} = 0.427$ and $L_{\rm CR,esc}/L_{\rm GeV} = 1.35\times 10^4$ ($P_{\rm jet}/L_{\rm Edd} = 13.7$). Refitted proton-synchrotron solutions at $B = 30, 50, 100\text{ G}$ ($f_{{\rm had},\gamma} > 0.999$, all `converged = True`) with field-rescaled primary electrons ($\gamma_e \propto \sqrt{B_0/B}$, fixed $\alpha_e = 1.65$, baseline $\gamma_{p,\max} = 1.5\times 10^9\sqrt{50/B}$) restoring `rat_opt = 2.16–2.17` and `rat_X = 0.46` yield **$L_\nu/L_{\rm GeV} = 1.54\times 10^{-2},\ 5.85\times 10^{-3},\ 1.61\times 10^{-3}$** before muon cooling (**$6.39\times 10^{-3},\ 2.50\times 10^{-3},\ 6.51\times 10^{-4}$** after analytic $\mu^\pm$ cooling, $f_{\rm surv,tot} = 0.405\text{--}0.426$) and $L_{\rm CR,esc}/L_{\rm GeV} = 8.21, 4.37, 2.03$, while TeV stays 10–22× below the anchor (`rat_TeV = 0.045–0.100`). Hardening $\alpha_e \to 1.20$ to compensate fast cooling brings optical and X-ray near unity (`rat_opt ~ 1.15–1.19, rat_X ~ 0.81–0.82`) with $L_\nu/L_{\rm GeV} = 7.93\times 10^{-3}, 3.16\times 10^{-3}, 9.45\times 10^{-4}$ uncooled. Raising $\gamma_{p,\max}$ to $(7.5, 6.0, 4.5)\times 10^9$ (`0.19–0.21` of proton synchrotron burnoff; `verify_psyn_refit.csv`, Sec. 4.8) **reproduces TeV** (`rat_TeV = 0.51–0.90`) alongside optical, X-ray, and GeV, giving $L_\nu/L_{\rm GeV} = 1.95\times 10^{-2}, 6.85\times 10^{-3}, 1.81\times 10^{-3}$ ($\alpha_e = 1.65$) or $9.03\times 10^{-3}, 3.47\times 10^{-3}, 9.51\times 10^{-4}$ ($\alpha_e = 1.20$, all five bands within `0.51–1.19×` anchor) uncooled (`5.61e-3, 1.85e-3, 5.07e-4` / `2.80e-3, 1.02e-3, 2.89e-4` after analytic $\mu^\pm$ and $\pi^\pm$ cooling, $f_{\rm surv,tot} = 0.27\text{--}0.31$) and $L_{\rm CR,esc}/L_{\rm GeV} = 1.09\text{--}4.98$.
   - **Quiescent 3C 279 (`FSRQ_Q_3C279`, like-for-like converged comparison):** All `FSRQ_Q_3C279` hybrid (`6/6`) and proton-synchrotron (`3/3`) rows converge (`tol = 5e-5`). Passing the same two-sided spectral test (`0.75 <= rat_GeV <= 1.25`, `1/3 <= rat_opt, rat_X <= 3`, `rat_TeV <= 10`, and also satisfying `rat_TeV >= 0.1`):
     - *Hybrid $p\gamma$+BH:* The grid maximum at $f_{{\rm had},\gamma} = 0.193$ gives **$L_\nu/L_{\rm GeV} = 0.205$**, $L_{\rm CR,esc}/L_{\rm GeV} = 3.82\times 10^3$, $P_{\rm jet}/L_{\rm Edd} = 41.2$ (`rat_opt = 0.87, rat_X = 0.73, rat_MeV = 0.82, rat_TeV = 8.97`; rising to $0.225$ at the exact `rat_TeV <= 10` ceiling $f_{{\rm had},\gamma} = 0.213$). The pure-hadronic hybrid point ($1.035$) converges but is **excluded** (`rat_opt = 0.09, rat_X = 0.12, rat_TeV = 13.7`).
     - *Proton-synchrotron ($B = 60, 80, 100\text{ G}$):* At fixed low-$B$ $\alpha_e = 2.75$, suppressed EC forces X-rays to come from cascades whose Bethe-Heitler pairs overshoot TeV whenever `rat_X >= 1/3`, so no $B = 30\text{--}120\text{ G}$ row satisfies both `rat_X >= 1/3` and `rat_TeV <= 10` (Sec. 4.8). Refitting the fast-cooled primary-electron synchrotron slope ($\alpha_e = 1.5$, $\gamma_{e,\max}$ scaled by $2\sqrt{B_0/B}$) yields converged two-sided allowed solutions across $B = 60, 80, 100\text{ G}$ (`rat_opt = 1.09–1.16, rat_X = 0.85–0.95, rat_GeV = 1.00–1.02, rat_TeV = 4.24–9.55`; note `rat_MeV = 0.195–0.238` remains below the leptonic EC anchor) with **$L_\nu/L_{\rm GeV} = 0.154,\ 0.096,\ 0.066$** uncooled (**$0.099,\ 0.059,\ 0.035$** after analytic $\mu^\pm$ cooling), $L_{\rm CR,esc}/L_{\rm GeV} = 109, 72.5, 52.8$, and $P_{\rm jet}/L_{\rm Edd} = 1.74\text{--}2.10$.
     - *Like-for-like contrast:* In quiescent 3C 279, the converged two-sided neutrino contrast between hybrid and proton-synchrotron is **`1.3–3.1×` uncooled** (`1.5–3.4×` against $f_{\rm had}=0.213$) and **`2.1–5.8×` after analytic $\mu^\pm$ cooling** (`2.3–6.4×`), while escaping cosmic-ray power still contrasts by **`35–72×`** (`3.82e3` vs `52.8–109`) and jet power by **`20–24×`** (`41.2` vs `1.74–2.10`).
   - **Other states (`LBL_Q`, `HBL_Q`, `FSRQ_F`, `C_opaque_core`):** Refitted `LBL_Q_PKS0426` proton-synchrotron (`B = 30, 40, 100 G`, all `converged = True`) yields $L_\nu/L_{\rm GeV} = 2.19\times 10^{-2}, 1.16\times 10^{-2}, 1.72\times 10^{-3}$ uncooled (`1.35e-2, 6.81e-3, 9.28e-4` $\mu$-cooled; only `B = 30 G` passes `rat_X >= 1/3` at fixed $\alpha_e = 1.46$). Refitted `HBL_Q_Mkn421` (`B = 30, 50 G`, `converged = True`) gives $L_\nu/L_{\rm GeV} = 3.24\times 10^{-3}, 1.23\times 10^{-3}$ uncooled (`2.00e-3, 7.06e-4` $\mu$-cooled; `B = 100 G` gives `3.40e-4` in `sweep_results_raw.csv`). Flaring in-BLR `FSRQ_F_3C279` (`rat_X = 24.8–90.7×`, `0/3` converged) and `LBL_F_PKS0426` (`B = 30 G`: `rat_X = 210×`, `B = 60 G`: `rat_opt = 5.25×`, `B = 100 G`: `rat_X = 0.29×`, `0/3` converged) proton-synchrotron solutions fail the two-sided spectral test. Under the symmetric two-sided test, **0/21** `C_opaque_core` rows reproduce the anchor optical flux (`rat_opt = 0.0002–0.144`, `0.021–0.090` on sub-runaway rows near unit GeV flux), showing that $\gamma$-opaque compact cores require a separate larger-scale optical emission zone.
   - **$\gamma$-opaque compact core reprocessing (`PKS 2345-16`):** Internal pair cascades produce a **non-monotonic crossover** in $(L_\nu/L_{\rm GeV})$ vs $\tau_{\gamma\gamma}$ (Sec. 4.4–4.5), turning into a supercritical oscillation above $\ell_\gamma \gtrsim 1$ (`R = 1e14 cm` jumps `75.5×` in $F_\nu$ at `max_iter = 250`).
2. **Exact calorimetric bound verified on all 70 hadronic clean rows (0 violations):** Defining $\mathcal{R}_{{\rm EM}/\nu} \equiv L'_{\rm EM,had}/L'_\nu = (1-\xi_\nu)/\xi_\nu + (\eta_{\rm BH} + \eta_{p,\rm syn})/(\xi_\nu \eta_{p\gamma})$, every steady-state model obeys $L_\nu/L_{\rm GeV} = f_{{\rm had,GeV}}/(\zeta_{\rm cas}^{\rm (GeV)} \mathcal{R}_{{\rm EM}/\nu}) \le [(L_X+L_{\rm MeV})/L_{\rm GeV}]/(\zeta_{\rm cas}^{(X+\rm MeV)} \mathcal{R}_{{\rm EM}/\nu})$. Numerically $\mathcal{R}_{{\rm EM}/\nu}$ rises from $1.21\text{--}1.23$ (flaring FSRQ hybrid) and $1.52\text{--}2.19$ (quiescent FSRQ hybrid) to **`8.25\text{--}17.83`** (`FSRQ_Q_3C279` refitted $p$-synch $B=60\text{--}100$ G), `53.7–709` (`LBL_Q` $p$-synch), `337–905` (`HBL_Q` $p$-synch $B=30\text{--}50$ G), and **`74.8–694`** (`HBL_F` refitted $p$-synch $B=30\text{--}100$ G).
3. **Population upper bounds on $\langle f_{{\rm had},\gamma}\rangle$ across Rodrigues+ (2024)'s 324 blazars** (`4×` Fermi-LAT extrapolation, `f_grid = 4001`):
   - **Hybrid $p\gamma$+BH:** FSRQs bounded to $\langle f_{{\rm had},\gamma}\rangle \le 0.0055\text{--}0.0065$ (IceCube/ACT `2507.03989`, 5%), **$\le 0.0055\text{--}0.022$** (2LAC FSRQ-specific `1611.03874` Table 4, 5%–17%), $\le 0.0345\text{--}0.0375$ (all-2LAC, 27%), and $\le 0.066\text{--}0.074$ (all-2LAC, 50%). LBL/IBL: $\le 0.057$ (5%), $\le 0.218$ (27%). HBL: $\le 0.028$ (5%), $\le 0.168$ (27%).
   - **$\gamma$-opaque core:** FSRQs (`3C 279` ref) $\le 0.00225$ (5%), $\le 0.00225\text{--}0.00875$ (FSRQ 2LAC 5–17%), $\le 0.0158$ (all-2LAC 27%), $\le 0.032$ (50%). LBL/IBL: $\le 0.0118$ (5%), $\le 0.159$ (27%), and $\le 0.327$ (50%).
   - **Proton-synchrotron (quiescent, refitted):** LBL/IBL (`2.04%` uncooled, `B = 40 G` median) and HBL (`0.34%` uncooled, `B = 30–50 G` median) remain **100% compatible** with $f_{{\rm had},\gamma}=1$ under all IceCube limits; FSRQs (`3C 279` ref, `B = 80 G` median across `60, 80, 100 G`) give **`66.4%` uncooled** (`<=0.075` ACT 5%, `<=0.075–0.256` FSRQ 2LAC 5–17%, `<=0.407` all-2LAC 27%; spanning `45.3%–106.4%` across `B = 100–60 G`) and **`40.5%` $\mu^\pm$-cooled est.** (`<=0.123` ACT 5%, `<=0.123–0.419` FSRQ 2LAC 5–17%, `<=0.666` all-2LAC 27%; spanning `24.4%–68.4%` across `B = 100–60 G`).
   - **Stress-test of Moretti & Caccianiga (2025, `2507.17908`, $>60\%$ FSRQs):** Under an Eddington cap ($P_p^{\rm 2s} \le L_{\rm Edd}$), **none** of our sub-runaway one-zone FSRQ regimes reaches 60% (`S1_hybrid_3C279ref_EddCap` saturates at `6.55%` FSRQ / `12.51%` total; `S3_opaque_core_EddCap` at `5.87%` FSRQ / `15.29%` total; `S2_proton_synch_EddCap` at `40.36%` uncooled / `~24.6%` $\mu$-cooled FSRQ).
4. **Heavy-nucleus survival vs protons (`PKS 2345-16` radiation field):** At $E_{\rm obs} = 1$ EeV, advective escape preserves $99.3\%$ ($p$), $80.5\%$ ($^4$He), $78.6\%$ ($^{14}$N), and $71.1\%$ ($^{56}$Fe), whereas Kolmogorov diffusive trapping ($10\times$ ceiling) drops survival to $93.2\%$ ($p$), $29.2\%$ ($^4$He), $26.9\%$ ($^{14}$N), and **$19.7\%$ ($^{56}$Fe)** *(note: `r_gdr` is the intact-species 1-nucleon knockout interaction rate, not energy-per-nucleon loss rate; 16-pt uniform Lorentzian quadrature has 5–8% single-bin error at `hi = 150 MeV`, averaging to `<0.1%` integrated across the broadband photon field)*.

---

## 2. Data Provenance, Catalog Audit & Opened Literature

All input data are bundled in `data/` with exact URLs and SHA-256 checksums documented in [DATA_SOURCES.md](data/DATA_SOURCES.md). No `zenodo.org` requests were made; no anti-bot gates were bypassed.

### Rodrigues+ (2024) CSV Audit (`pop_catalog_audit.json`)
- **Critical data bug flagged:** The `Fermi Name` column in `xrod/lephad-blazars/model_parameters.csv` repeats **`3FGL J2036.8-2830`** on **all 324 rows** (`unique = 1`). All joins and source keys in this work strictly use `CGRABS Name` (324 unique), `Association` (324 unique), and `(RA, dec)` (0 duplicates).
- **Class counts in CSV:** 241 FSRQ, 38 LBL, 22 IBL, 17 HBL, 3 BCU, 3 NLS1 (`n = 324` total, self-consistent). *(Note: Rodrigues+ 2024 `arXiv:2307.13024` text states `237` FSRQs and contains an arithmetic typo `237 + 88 + 3 + 3 = 331 != 324`.)*
- **README discrepancy:** `xrod/lephad-blazars/README.md` states torus covering factor `0.5`, whereas Rodrigues+ (2024, `arXiv:2307.13024` Sec. 2.3) states `0.3`. Both were tested on `3C 279` and `PKS 2345-16` (`+3.7%` difference on `3C 279` `F_GeV` and `-0.17%` on `PKS 2345-16` `F_nu`); we adopt `0.3` per the paper text.
- **Rodrigues+ (2024) baseline sums verified:** 106/324 `L_p_best > 0`, 62/324 `L_p_min > 0`, 218/324 pure leptonic; $\sum F_{\nu_\mu}^{\rm best} = 7.103\times 10^{-11}\ \mathrm{erg\,cm^{-2}\,s^{-1}}$ (1$\sigma$ range $9.38\times 10^{-12}$ to $2.173\times 10^{-10}$); $\sum \dot{N}_{\rm IC}^{\rm best} = 3.39\ \mathrm{yr}^{-1}$ (`0.40`–`11.51`); all BL Lac sources (`LBL, IBL, HBL`) have `Dissipation Radius Best Fit == 0` (external fields off).

### Opened Literature Cited
1. Rodrigues et al. (2024), *A&A* 681, A119 (`arXiv:2307.13024`, full HTML + CSV/AM³ outputs).
2. Abbasi et al. (IceCube Collaboration, 2025), ACT mm-bright blazar stacking (`arXiv:2507.03989`, full HTML: ~5% of diffuse flux at $\gamma=2.5$, 1 TeV–10 PeV, completeness-corrected; 0.25$\sigma$ post-trial).
3. Aartsen et al. (IceCube Collaboration, 2017), *ApJ* 835, 45 (`arXiv:1611.03874`, full HTML: **Table 4** maximal diffuse contributions, 10 TeV–2 PeV: **all 2LAC blazars** `19%–27%` equal-weight / `7%` $\gamma$-weight / `10%` $\gamma$ extrap.; **FSRQs `5%–17%` / `5%` / `7%`**; LSPs `6%–15%` / `5%` / `7%`; ISP/HSPs `9%–15%` / `5%` / `7%`; LSP-BL Lacs `3%–13%` / `6%` / `9%`; plus $\le 50\%$ at $\gamma=-2.2$).
4. Kouch et al. (2026), *A&A* 708, A383 (`arXiv:2510.16585`, full HTML: $\lesssim 8\%$ of cosmic neutrinos during major optical flares).
5. Moretti & Caccianiga (2025), *A&A* 704, A184 (`arXiv:2507.17908`, full HTML: $>60\%$ FSRQs claim at $2\sigma$; 2.7$\sigma$ post-trial, 4.0$\sigma$ KS test after 6 trials above Dec $20^\circ$).
6. Sasse & dos Anjos (2026), *Nucl. Phys. B* (`arXiv:2609.10128`, full HTML: 4 blazars, optically thin large-scale jet UHECRs $10^{20}$ eV, $L_{\rm UHECR} \sim 10^{44}$–$10^{46}\ \mathrm{erg\,s^{-1}}$, cosmogenic $\gamma \le 7.5\%$, no internal $\gamma\gamma$ reprocessing).
7. Rodrigues, Rieger, Bohdan & Padovani (2026), *A&A* 706, A351 (`arXiv:2508.18345`, full HTML: extended jet model for TXS 0506+056 and KM3NeT candidate PKS 0605-085, $L_j/L_{\rm Edd} \simeq 0.45\text{--}0.90$, ~1% $L_{\rm Edd}$ in protons).
8. Podlesnyi & Oikonomou (2026), *OJA* 9 (`arXiv:2511.01361`, abs only: time-lagged stacking $p_{\rm post\text{-}trial}\sim 0.1$).
9. Prandini & Ghisellini (2022), *Galaxies* 10(1), 35 (`arXiv:2202.07490`, abs only).
10. Kelner & Aharonian (2008), *Phys. Rev. D* 78, 034013 (`arXiv:0803.0688v3`, full HTML; **Tables 1–3 parsed verbatim** into `ka08_tables.json`).
11. Klinger et al. (2024), AM³ code paper (`arXiv:2312.13371`, full HTML: Appendix A.3–A.4 Bethe-Heitler & $\gamma\gamma$ cross-checks).

---

## 3. Physical Model & Exact Calorimetric Relations

### Coupled Steady-State 1D Kinetic Equations (`microphysics.py`, `lephad_solver.py`)
In a comoving spherical blob of radius $R'$, magnetic field $B'$, bulk Lorentz factor $\Gamma_b$, viewing angle $\theta_{\rm obs}=1/\Gamma_b$ ($\delta_D = \Gamma_b$), and volume $V' = \frac{4}{3}\pi R'^3$:

$$\frac{\partial}{\partial\gamma}\!\left[\dot{\gamma}_e^{\rm cool}(\gamma)\,n_e(\gamma)\right] + \frac{n_e(\gamma)}{t'_{{\rm esc},e}} = Q_e^{\rm pri} + Q_e^{\gamma\gamma} + Q_e^{\rm BH} + Q_e^{p\gamma,\pi^\pm}$$
$$\frac{\partial}{\partial\gamma_p}\!\left[\dot{\gamma}_p^{\rm cool}(\gamma_p)\,n_p(\gamma_p)\right] + \frac{n_p(\gamma_p)}{t'_{{\rm esc},p}(\gamma_p)} = Q_p^{\rm pri}$$
$$Q_\gamma^{\rm esc}(x) = Q_\gamma^{\rm tot}(x)\,f_{\rm esc}(\tau_{\rm SSA} + \tau_{\gamma\gamma}), \qquad n_\gamma^{\rm int}(x) = Q_\gamma^{\rm esc}(x)\,t'_{\rm esc,\gamma}$$

- **Discretization:** Implicit upwind finite-volume scheme for bin populations $N_i = n_i\Delta\gamma_i$ with cooling rate $r_i = |\dot{\gamma}_i|/(\gamma_i-\gamma_{i-1})$, guaranteeing positivity, exact particle conservation, and exact discrete energy balance ($\sim 10^{-16}$).
- **Processes:** Pitch-angle-averaged synchrotron (Aharonian, Kelner & Prosekin 2010 Eq. D7) + exact SSA (Rybicki & Lightman 1979); full Klein-Nishina inverse Compton (Jones 1968) with **kernel-matched cooling** $\dot{\gamma}_{\rm IC}$ evaluated from the exact discrete emission $(x_1 - x_0)$; proton synchrotron; Bethe-Heitler cooling via Chodorowski, Zdziarski & Sikora (1992) $\phi(\kappa)$ (with sign fix in $1 - 2.91\kappa^{-1} - 78.35\kappa^{-2} - 1837\kappa^{-3}$ verified continuous to $0.17\%$ at $\kappa=25$) and energy-conserving pair injection over the exact KA08 Eq. (64) kinematic domain; $p\gamma$ photopion production via KA08 Tables 1–3 for $\gamma, e^+, e^-, \nu_\mu, \bar\nu_\mu, \nu_e, \bar\nu_e$ (hoisted interpolation + exact energy-matched proton cooling); exact Gould & Schréder (1967) $\gamma\gamma$ opacity (cancellation-free identity) + AAN83 pair-cascade spectrum normalized to exact pair energy; BLR (Ly$\alpha$ 10.2 eV at $0.1 L_d$, He II 40.8 eV at $0.05 L_d$, scattered disk $0.01 L_d$) and 500 K dusty torus ($\xi_{\rm torus}=0.3$) following Rodrigues+ (2024) Eq. (1).
- **BLR radial profile caveat (R3, `lephad_solver.py:743–757`):** Production runs use a **piecewise step** at $r_{\rm diss} = R_{\rm BLR}$ (`d_rel = Gamma_b` for $r_{\rm diss} \le R_{\rm BLR}$, dropping to $\Gamma_b(1-\beta_b\mu)(R_{\rm BLR}/r_{\rm diss})$ for $r_{\rm diss} > R_{\rm BLR}$). For $\Gamma_b = 27.8$ (`3C 279`), this produces a **discontinuous `12.14×` drop** in $u'_{\rm BLR}$ across $1.00 \to 1.01\,R_{\rm BLR}$ (and `65.55×` between `FSRQ_F_3C279` at $0.95 R_{\rm BLR}$ and `FSRQ_Q_3C279` at $1.44 R_{\rm BLR}$), and omits the Ghisellini & Tavecchio (2009) `17/12` isotropic-shell prefactor inside $R_{\rm BLR}$. The false comment `"Smooth continuous match"` has been removed from `lephad_solver.py`, and exact sensitivity vs smooth GT09 `(17/12)/(1+(r/R)^3)` is quantified in **Sec. 4.7**.
- **Adaptive Picard damping:** Nonlinear pair cascades are iterated to relative energy-density change `< tol`, with automatic damping reduction (`eff_damp *= 0.7` down to `0.12`) when `rel_diff` grows, plus one exact final photohadronic refresh. **Diagnostic caveat (R1):** Because `e_res_glob` is computed using the *current damped* fields `gdot_e_ic` and `n_ph_int`, global energy balance (`|e_res_glob| ~ 1e-7`) holds **even when the Picard iterate has not converged** (e.g., `AM3 PKS 0426-380`: `e_res = -3.94e-7` at `rel_diff = 0.054`!).
- **Cosmology & observer transform:** Flat $\Lambda$CDM ($H_0 = 67.4\ \mathrm{km\,s^{-1}\,Mpc^{-1}}$, $\Omega_m = 0.315$, $\Omega_\Lambda = 0.685$); $\nu F_\nu(\epsilon_{\rm obs}) = \frac{\delta_D^4}{4\pi D_L^2}\epsilon' L'_{\epsilon'}$; two-sided jet power $P_{\rm jet} = 2\pi R'^2 \Gamma_b^2 c (u'_e + u'_p + u'_B)$ and $L_{\rm Edd} = 1.257\times 10^{38}(M_{\rm BH}/M_\odot)\ \mathrm{erg\,s^{-1}}$.

### Exact Calorimetric Scaling Relations
From steady-state proton energy conservation $\eta_{\rm CR} + \eta_{p\gamma} + \eta_{\rm BH} + \eta_{p,\rm syn} + \eta_{p,\rm ad} = 1$ with $L'_\nu = \xi_\nu \eta_{p\gamma} L'_p$ — where KA08 Tables 1–3 give $\xi_\nu \in [0.352, 0.491]$ for $\rho \ge 3.0$ (`0.352` at the $\Delta$ peak $\rho=3$, `0.490–0.491` in multi-pion $\rho=10\text{--}30$, `0.479` at $\rho=100$) and **`0.536–0.567` near threshold ($\rho = 1.2\text{--}1.5$)** — and injected hadronic EM power $L'_{\rm EM,had} = [(1-\xi_\nu)\eta_{p\gamma} + \eta_{\rm BH} + \eta_{p,\rm syn}]L'_p$:

$$\mathcal{R}_{{\rm EM}/\nu} \equiv \frac{L'_{\rm EM,had}}{L'_\nu} = \frac{1-\xi_\nu}{\xi_\nu} + \frac{\eta_{\rm BH}}{\xi_\nu\eta_{p\gamma}} + \frac{\eta_{p,\rm syn}}{\xi_\nu\eta_{p\gamma}}$$

$$\frac{L_\nu}{L_{\gamma,\rm GeV}} = \frac{f_{{\rm had,GeV}}}{\zeta_{\rm cas}^{\rm (GeV)}\,\mathcal{R}_{{\rm EM}/\nu}} \;\le\; \frac{1}{\zeta_{\rm cas}^{(X+\rm MeV)}\,\mathcal{R}_{{\rm EM}/\nu}} \cdot \frac{L_X + L_{\rm MeV}}{L_{\gamma,\rm GeV}}, \qquad \frac{L_{\rm CR,esc}}{L_{\gamma,\rm GeV}} = \frac{\eta_{\rm CR}}{\eta_{\rm EM,had}} \cdot \frac{f_{{\rm had,GeV}}}{\zeta_{\rm cas}^{\rm (GeV)}}$$

where $\zeta_{\rm cas}^{(b)} \in [0, 1]$ is the fraction of $L'_{\rm EM,had}$ escaping in observer band $b$ after internal $\gamma\gamma$ reprocessing. Every single hadronic clean row in `sweep_results.csv` (**70/70** with finite bound; 7 pure-leptonic rows have $L_\nu=0$) satisfies this inequality with **0 violations**.

---

## 4. Verification, `AM³` Benchmark & Convergence Tables

### 4.1 Microphysics & Kinetic Benchmarks (`verify_microphysics.json`)
| Check | Numerical Result | Exact / Reference | Relative Error |
|---|---|---|---|
| Synchrotron $\int_0^\infty G(x)\,dx$ | `1.074189` | `1.074844` ($16\pi/27\sqrt{3}$) | `6.10e-4` |
| KN IC factor $f_{\rm KN}(b)$, $b=10^{-4}\text{--}10$ | matches Jones (1968) | direct quadrature | `2.2e-6` – `5.0e-5` |
| KN IC factor $f_{\rm KN}(b=100)$ | `1.2303e-3` | `1.2268e-3` | `2.92e-3` |
| $\gamma\gamma$ cross section peak $\sigma_{\max}/\sigma_T$ | `0.25564` at $s_0=1.966$ | `0.2556` at $s_0=1.966$ | `<2e-4` |
| BH $\phi(\kappa)$ splice jump at $\kappa=25$ | `669.37` vs `670.52` | continuous fit | `1.73e-3` |
| KA08 branching at threshold ($\rho=1.2\text{--}1.5$) | $f_\gamma=0.221\text{--}0.266, f_\nu=0.536\text{--}0.567, f_e=0.198\text{--}0.212$ | near-threshold $\pi^\pm$ | exact KA08 tables |
| KA08 branching at $\Delta$ peak ($\rho=3$) | $(f_\gamma, f_\nu, f_e) = (0.513, 0.352, 0.135)$ | $\approx(0.50, 0.375, 0.125)$ | `~2%` |
| KA08 branching multi-pion ($\rho=10\text{--}30$) | $(f_\gamma, f_\nu, f_e) = (0.328\text{--}0.334, 0.490\text{--}0.491, 0.175\text{--}0.180)$ | $\approx(0.333, 0.500, 0.167)$ | `<2%` |
| Upwind cooling break ($n_{\rm dec}=40$) | slow `-2.00000007`, fast `-3.062` (cutoff adj.) | `-2.000`, `-3.000` (far from $g_{\max}$) | `num_err=1.35e-16`, `E_err=1.54e-16` |

### 4.2 Direct Benchmark Against Published Rodrigues+ (2024) `AM³` Outputs (`verify_am3_benchmark.csv`, `n_dec=16, max_iter=80, tol=1e-6`)
| Source (Class, $z$) | `it` / `conv` / `rel_diff` | $F_X$/AM³ | $F_{\rm MeV}$/AM³ | $F_{\rm GeV}$/AM³ | $F_\nu$/AM³ | $E_\nu^{\rm pk}$ [PeV] (Ours / AM³) | $e_{\rm res,glob}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| **3C 279** (FSRQ, 0.54) | `80 / False / 1.37e-3` | 0.55 | 0.39 | 0.66 | — (lep) | — / 1.97 | `+7.33e-6` |
| **Mkn 421** (HBL, 0.03) | `35 / True / 8.06e-7` | 0.67 | 1.80 | 0.87 | — (lep) | — / 0.53 | `+2.57e-4` |
| **PKS 2345-16** (FSRQ, 0.58) | `80 / False / 7.31e-6` | 0.47 | 0.42 | 0.46 | **0.62** | **0.229 / 0.237** | `+1.24e-8` |
| **PKS 0426-380** (LBL, 1.10) | `80 / False / 5.40e-2` | 0.39 | 0.49 | 0.34 | **0.54** | **0.906 / 1.054** | `-3.94e-7` |

*Note:* Only **1/4** (`Mkn 421`) converged within `max_iter=80`; high-iteration reruns (`max_iter=250`, Sec. 4.5) converge `3C 279` and `PKS 2345-16` while reducing `PKS 0426-380` `rel_diff` from `5.40e-2` to `2.33e-4` (`F_X` `-9.8%`, `F_nu` `-6.1%`).  
*Residual explanation (R5):* No parameter was tuned to AM³. On pure SSC (`Mkn 421`, `L_p=0`), bolometric `F_bol/F_bol_AM3 = 0.816` (`Syn[1e-2,1e5] = 0.752`, `IC[1e7,1e13] = 0.945`, `SynPk = 2.98 vs 1.85 keV`; AM³ radiates `0.724 L_e` vs `0.591 L_e`). The `1.80×` MeV excess (`3.94×` at 1 MeV) is dominated by the `exp(-gamma/gamma_max)` tail vs AM³'s steeper cutoff: toggling **`cutoff_exp = False` flips the 1 MeV ratio from `3.94×` to `0.53×`** (`MeV` band `1.805 -> 1.207`, `F_bol: 0.816 -> 0.848`). On `3C 279`, `PKS 2345-16`, and `PKS 0426-380`, the ~0.34–0.66× offset reflects BLR thin-shell dilution (Sec. 4.7), torus covering factor (`0.3` vs `0.5`), steady-state equilibrium vs AM³'s $t_{\rm sim}=3R'/c$, KA08 vs Hümmer+ (2010) `simA` (plus explicit $\mu^\pm/\pi^\pm$ synchrotron cooling in AM³), and cosmology ($H_0=67.4$ vs $70$).

### 4.3 Grid & Iteration-Tolerance Convergence (`verify_grid_convergence.csv`, `verify_tol_convergence.csv`)
Production sweeps use $n_{\rm dec} = 12$ pts/decade; verification extends to $n_{\rm dec} = 16$ and $20$.

| Case | $n_{\rm dec}$ | `it` / `conv` | $F_X$ | $F_{\rm GeV}$ | $F_{\nu,\rm all}$ | $L_\nu/L_{\rm GeV}$ | $e_{\rm res,glob}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `PKS_2345-16` | 8 | `70 / False` | `9.830e-13` | `7.307e-12` | `4.575e-12` | `0.6261` | `+1.23e-8` |
| `PKS_2345-16` (prod) | 12 | `70 / False` | `9.812e-13` | `7.638e-12` | `4.762e-12` | `0.6235` | `+1.24e-8` |
| `PKS_2345-16` | 16 | `70 / False` | `1.060e-12` | `7.663e-12` | `4.796e-12` | `0.6259` | `+1.24e-8` |
| `PKS_2345-16` (ref) | 20 | `70 / False` | `1.095e-12` | `7.771e-12` | `4.808e-12` | `0.6187` | `+1.24e-8` |
| `Thick_Core` ($\tau_{10}\gg 1$) | 8 | `60 / True` | `5.710e-14` | `5.037e-13` | `1.145e-13` | `0.2273` | `+1.58e-8` |
| `Thick_Core` (prod) | 12 | `60 / True` | `5.806e-14` | `5.272e-13` | `1.263e-13` | `0.2397` | `+1.58e-8` |
| `Thick_Core` (ref) | 16 | `60 / True` | `6.239e-14` | `5.233e-13` | `1.232e-13` | `0.2355` | `+1.57e-8` |

`Thick_Core` converges (`3/3 True`), shifting `F_GeV` **0.7%**, `F_nu` **2.5%**, and `L_nu/L_GeV` **1.7%** from `n_dec=12` to `16`. `PKS_2345-16` reached `max_iter=70` with `conv=False` on `4/4` rows (later verified converged at `it=60` with `tol=5e-5` in Sec. 4.5, agreeing to `<0.01%` in `F_GeV` and `F_nu`!), shifting `F_GeV` **1.7%**, `F_nu` **1.0%**, and `L_nu/L_GeV` **0.8%** between `n_dec=12` and `20` (11.6% in $F_X$ near the steep valley).  
Tolerance convergence on `Thick_Core` ($n_{\rm dec}=12$): `tol=1e-3` ($F_{\rm GeV}=5.2728\times 10^{-13}$, `it=30`, `conv=True`), `1e-5` (`5.2721\times 10^{-13}`, `it=60`, `conv=True`), `1e-7` (`5.2721\times 10^{-13}`, `it=80`, `conv=True`, `rel=4.80e-8`), `1e-9` (`5.2721\times 10^{-13}`, `it=80`, `rel=4.86e-8` — saturated to 8 significant digits).

### 4.4 Physics Sensitivity & $\tau_{\gamma\gamma}$ Reprocessing (`verify_sensitivity.csv`, `verify_tau_reprocessing.csv`)
- **Escape geometry (`leaky` vs exact Gould 1979 uniform sphere):** `F_GeV` differs by `0.66%`, `F_nu` by `0.05%`.
- **BH pair spectrum (`broad_ka08` vs `narrow` $\delta$-like at $\gamma_p$):** `F_X` changes `+8.7%`, `F_GeV` `+11.8%`, `F_nu` `+6.4%`, `L_nu/L_GeV` `-4.8%`.
- **Pair reinjection toggle (`no_pair_reinjection` vs `baseline`):** Reinjection boosts `F_GeV` by **+78%** (`4.28e-12 -> 7.64e-12`) in `PKS 2345-16`.
- **Adiabatic cooling (`with_adiabatic`, $t_{\rm ad}=R'/c$):** Suppresses `F_GeV` `2.8×` and `F_nu` `5.8×` (`L_nu/L_GeV`: `0.623 -> 0.303`).
- **Diffusive CR trapping (`bohm`/`kolmogorov`, $10\times R'/c$ ceiling):** Both hit the $10\,t_{\rm adv}$ ceiling at $\gamma_p \le 10^6$, boosting `F_nu` **353×** (`4.76e-12 -> 1.68e-9`) via nonlinear proton-target feedback and collapsing `L_CR/L_GeV` from `5.70e4` to `339`.
- **Optical-depth reprocessing sweep (`PKS 2345-16`, `max_iter=55`, $R' = 10^{16}\to 5\times 10^{13}$ cm; only `1/6` converged!):**

| $R'$ [cm] | $\ell_\gamma$ | $\tau_{\gamma\gamma}(10\,\mathrm{GeV})$ | $\tau_{\gamma\gamma}(1\,\mathrm{TeV})$ | X-ray boost | MeV boost | $L_\nu/L_{\rm GeV}$ (on / no reinj.) | `conv_on` (`n_iter=55`) | $e_{\rm res,glob}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1.0e16` | `0.001` | `0.010` | `5.79` | `1.53×` | `1.39×` | `0.752 / 1.752` | **`True`** | `+1.12e-7` |
| `3.0e15` | `0.002` | `0.029` | `2.92` | `1.29×` | `1.46×` | `0.667 / 1.389` | `False` | `+5.05e-8` |
| `1.0e15` | `0.006` | `0.101` | `3.14` | `1.25×` | `1.79×` | `0.731 / 1.757` | `False` | `+6.07e-8` |
| `3.0e14` | `0.046` | `0.352` | `9.52` | `1.51×` | `3.79×` | `0.782 / 2.896` | `False` | `+5.22e-7` |
| `1.0e14` | **`1.015`** | **`4.87`** | **`76.9`** | **`10.93×`** | **`48.17×`** | **`1.733 / 4.469`*** | **`False`** | `+3.56e-4` |
| `5.0e13` | **`63.4`** | **`450.7`** | **`2037`** | **`759.5×`** | **`3005.7×`** | **`83.42 / 5.900`*** | **`False`** | `+4.69e-2` |

\*Both $\ell_\gamma \gtrsim 1$ rows are **supercritical snapshots**, NOT steady-state equilibria (Sec. 4.5).

### 4.5 High-Iteration Convergence Audit (R1, `verify_r1_highiter.csv`, `n_dec=12, tol=5e-5, max_iter=250, damping=0.45`)
Because **38/77** rows in `sweep_results.csv` (`A`: `21/36 True`, `B`: `13/20 True`, `C`: `5/21 True`), **3/4** `AM³` benchmarks, **4/4** `PKS 2345-16` grid rows, and **5/6** $\tau_{\gamma\gamma}$ rows hit `max_iter` with `converged = False`, we audited the worst-case rows at `max_iter = 250`:

| Case | Production `it (conv)` | `max_iter=250` `it (conv)` | `rel_diff` | $\Delta F_X$ | $\Delta F_{\rm GeV}$ | $\Delta F_\nu$ or $\Delta(L_\nu/L_{\rm GeV})$ | $e_{\rm res}$ (prod $\to$ 250) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `AM3_3C 279`\* | `80 (False)` | **`58 (True)`** | `4.33e-5` | `-4.91%` | `+3.18%` | — | `+7.33e-6 -> +1.17e-5` |
| `AM3_Mkn 421`\* | `35 (True)` | **`29 (True)`** | `4.41e-5` | `-6.09%` | `-2.99%` | — | `+2.57e-4 -> +2.59e-4` |
| `AM3_PKS 2345-16`\* | `80 (False)` | **`60 (True)`** | `3.19e-5` | `-7.45%` | `-0.32%` | `-0.70%` | `+1.24e-8 -> +1.21e-8` |
| `AM3_PKS 0426-380`\* | `80 (False)` | `250 (False)` | `2.33e-4` | **`-9.81%`** | `-1.57%` | **`-6.12%`** | `-3.94e-7 -> -2.65e-10` |
| `tau_PKS2345_R1e14` | `55 (False)` | **`250 (False)`** | **`1.11e-1`** | **`109.7×`** | `+1.21%` | **`75.5×`** (`1.73 -> 129.3`) | `+3.56e-4 -> +2.55e-2` |
| `FSRQ_F_3C279_B100G` | `50 (False)` | `250 (False)` | `2.18e-3` | `+5.53%` | `+6.51%` | **`-3.11%`** (`4.911 -> 4.758`) | `+2.11e-3 -> +1.86e-4` |
| `LBL_F_PKS0426_B100G` | `50 (False)` | `250 (False)` | `1.12e-2` | **`+194.0%`** | `-1.57%` | **`+123.0%`** (`0.0103 -> 0.0230`) | `+1.65e-4 -> +1.49e-4` |

\*`AM³` production used `n_dec=16, tol=1e-6`, whereas `verify_r1_highiter.csv` used `n_dec=12, tol=5e-5` (so the `~3–6%` `Mkn 421` shift reflects grid spacing, not iteration drift). `tau_PKS2345_R1e14`, `FSRQ_F_3C279_B100G`, and `LBL_F_PKS0426_B100G` used identical `n_dec=12, tol=5e-5`. **Key takeaway:** At moderate opacity ($\ell_\gamma \ll 1$), `converged=False` causes `~3–10%` drift on optically thin rows and up to **`+123%` in $L_\nu/L_{\rm GeV}$** on stiff flaring `LBL_F B=100 G` (which fails the two-sided spectral test and is excluded from all headline claims); at $\ell_\gamma \ge 1$ (`tau_R1e14`), damped Picard enters an oscillatory supercritical cascade requiring time-dependent evolution.

### 4.6 Muon & Pion Synchrotron Cooling Audit (`verify_muon_cooling.csv`, all 20/20 `B_proton_synch` rows)
Evaluating $E_{\nu,\mu,\rm cool}^{\rm obs} = \frac{1}{3}\frac{\delta_D}{1+z}m_\mu c^2\sqrt{\frac{3 m_\mu^3 c}{4 m_e^2 \sigma_T u'_B \tau_\mu}}$ (and $\frac{1}{4}$ for $\pi^\pm$, with $f_{\rm surv,tot} = f_{\rm surv,\pi}[\frac{1}{3} + \frac{2}{3}/(1+(E_{\nu,\rm pk}/E_{\mu,c})^2)]$) shows **all 20/20 `B_proton_synch` rows** suffer non-negligible $\mu^\pm$ cooling (`f_surv_tot = 0.405–0.803`), while $\pi^\pm$ cooling remains negligible at baseline $\gamma_{p,\max}$ (`f_surv_pi = 0.966–0.998`, $E_{\pi,c}^{\rm obs} = 1.76\text{--}16.3$ EeV):

| State | $B$ [G] | `conv` | $E_\nu^{\rm pk}$ [PeV] | $E_{\mu,c}^{\rm obs}$ [PeV] | $f_{\rm surv,tot}$ | $L_\nu/L_{\rm GeV}$ (unc. $\to$ cool.) | `rat_opt` / `rat_X` / `rat_TeV` | `ok2s` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`FSRQ_Q_3C279`** | **60 / 80 / 100** | `T/T/T` | 628 / 519 / 519 | 591 / 443 / 355 | `0.643 / 0.610 / 0.540` | **`0.154->0.099 / 0.096->0.059 / 0.066->0.035`** | `1.09–1.16 / 0.85–0.95 / 4.24–9.55` | **`T/T/T`** |
| `FSRQ_F_3C279` | 30 / 80 / 100 | `F/F/F` | 761 / 428 / 353 | 1183 / 443 / 355 | `0.803 / 0.675 / 0.664` | `2.62->2.10 / 4.58->3.09 / 4.91->3.26` | `21.5–76.8 / 24.8–90.7 / 1.49–1.77` | `F/F/F` |
| `FSRQ_Q_PKS2345` | 30 / 60 / 100 | `F/T/T` | 494 / 408 / 278 | 522 / 261 / 157 | `0.682 / 0.521 / 0.486` | `0.806->0.550 / 0.325->0.169 / 0.129->0.063` | `0.92–0.95 / 0.06–0.47 / 327–1864` | `F/F/F` |
| `LBL_Q_PKS0426` | 30 / 40 / 100 | `T/T/T` | 486 / 401 / 186 | 424 / 318 / 127 | `0.618 / 0.586 / 0.540` | `2.19e-2->1.35e-2 / 1.16e-2->6.81e-3 / 1.72e-3->9.28e-4` | `0.96–1.00 / 0.04–0.40 / 0.77–7.33` | `T/F/F` |
| `LBL_F_PKS0426` | 30 / 60 / 100 | `F/F/F` | 273 / 331 / 225 | 424 / 212 / 127 | `0.803 / 0.521 / 0.486` | `6.06->4.86 / 9.50e-2->4.95e-2 / 1.03e-2->5.02e-3` | `1.38–295 / 0.29–210 / 0.76–2.15` | `F/F/F` |
| `HBL_Q_Mkn421` | 30 / 50 | `T/T` | 583 / 397 | 509 / 305 | `0.618 / 0.576` | `3.24e-3->2.00e-3 / 1.23e-3->7.06e-4` | `1.75 / 0.56 / 0.018–0.030` | `T/T` |
| **`HBL_F_Mkn421`** | **30 / 50 / 100** | `T/T/T` | 1255 / 706 / 397 | 509 / 305 / 153 | **`0.414 / 0.426 / 0.405`** | **`1.54e-2->6.39e-3 / 5.85e-3->2.50e-3 / 1.61e-3->6.51e-4`** | **`2.16–2.17 / 0.46 / 0.045–0.100`** | **`T/T/T`** |

*(Power lost by cooled $\mu^\pm$ radiates as secondary $e^\pm$ synchrotron, slightly raising $\mathcal{R}_{{\rm EM}/\nu}$ and lowering the neutrino yield — shifting `FSRQ_3C279ref` median `B = 80 G` from `66.4%` to **`40.5%`** of IceCube diffuse flux.)*

### 4.8 Post-Review Refit & Like-for-Like Audit (`verify_psyn_refit.csv`)
To quantify electron-slope sensitivity, flaring Mkn 421 TeV reproduction (`log_gp_max = 11.5`), and the exact like-for-like converged quiescent 3C 279 comparison:

1. **Flaring Mkn 421 (`HBL_F_Mkn421`, $B = 30, 50, 100\text{ G}$, all `converged = True`):**
   - *Baseline $\gamma_{p,\max} = 1.5\times 10^9\sqrt{50/B}$ (`0.05` $\gamma_{p,\rm burnoff}$), fixed $\alpha_e = 1.65$:* fast synchrotron cooling steepens the electron spectrum so `rat_opt/rat_X ~ 4.7`; balancing optical and X-ray (`rat_opt ~ 2.17, rat_X ~ 0.46`) gives $L_\nu/L_{\rm GeV} = 1.54\times 10^{-2}, 5.85\times 10^{-3}, 1.61\times 10^{-3}$ uncooled (`6.39e-3, 2.50e-3, 6.51e-4` $\mu$-cooled), with `rat_TeV = 0.100, 0.072, 0.045` (10–22× below anchor).
   - *Baseline $\gamma_{p,\max}$, hardened $\alpha_e = 1.20$:* compensates fast cooling so `rat_opt = 1.15–1.19, rat_X = 0.81–0.82, rat_MeV = 1.14–1.18`, giving $L_\nu/L_{\rm GeV} = 7.93\times 10^{-3}, 3.16\times 10^{-3}, 9.45\times 10^{-4}$ uncooled (`3.59e-3, 1.35e-3, 3.83e-4` $\mu$-cooled; `rat_TeV = 0.045–0.099`).
   - *TeV-reproducing $\gamma_{p,\max} = (7.5, 6.0, 4.5)\times 10^9$ (`0.19–0.21` $\gamma_{p,\rm burnoff}$, well below Hillas):* reproduces `rat_TeV = 0.90, 0.69, 0.51` alongside optical, X-ray, and GeV, giving $L_\nu/L_{\rm GeV} = 1.95\times 10^{-2}, 6.85\times 10^{-3}, 1.81\times 10^{-3}$ ($\alpha_e = 1.65$; `5.61e-3, 1.85e-3, 5.07e-4` cooled) or $9.03\times 10^{-3}, 3.47\times 10^{-3}, 9.51\times 10^{-4}$ ($\alpha_e = 1.20$, **all five bands within `0.51–1.19×` anchor**; `2.80e-3, 1.02e-3, 2.89e-4` cooled), $L_{\rm CR}/L_{\rm GeV} = 1.09\text{--}4.98$, at $E_\nu^{\rm pk} = 0.86\text{--}3.28\text{ EeV}$ where both $\mu^\pm$ and $\pi^\pm$ cooling act ($f_{\rm surv,\pi} = 0.78\text{--}0.87$, $f_{\rm surv,tot} = 0.27\text{--}0.31$).
2. **Quiescent 3C 279 (`FSRQ_Q_3C279`, all `converged = True`):**
   - *Hybrid $p\gamma$+BH:* grid-allowed point at $f_{{\rm had},\gamma} = 0.193$ gives $L_\nu/L_{\rm GeV} = 0.205$ (`rat_opt=0.87, rat_X=0.73, rat_MeV=0.82, rat_GeV=0.99, rat_TeV=8.97`), rising to $0.225$ at the exact `rat_TeV <= 10` boundary ($f_{{\rm had},\gamma} = 0.213$, `rat_TeV = 9.68`); pure-hadronic ($1.035$) fails (`rat_opt=0.09, rat_X=0.12, rat_TeV=13.7`).
   - *Proton-synchrotron at fixed $\alpha_e = 2.75$:* raising $B$ from $0.7\text{ G}$ to $60\text{--}100\text{ G}$ suppresses primary EC X-rays ($u_{\rm ext}/u_B \propto B^{-2}$), leaving 96–99% of X-rays to cascades. Across $B = 30\text{--}120\text{ G}$ (`verify_psyn_refit.csv`), `opt`-matched rows with `rat_X >= 1/3` (`B <= 80 G`) overshoot TeV via Bethe-Heitler pair synchrotron (`rat_TeV = 12.8–40.2`), while rows with `rat_TeV <= 10` (`B > 92 G`, e.g. `100–120 G`) underproduce X-rays (`rat_X = 0.17–0.25`; at `B = 92 G`, `rat_X = 0.30, rat_TeV = 10.02`). Boosting `L_e` (`gmean_ox`) across `B = 60–100 G` still gives `rat_TeV = 14.6–21.9`.
   - *Proton-synchrotron with refitted $\alpha_e = 1.50$ ($\gamma_{e,\max}$ scaled by $2\sqrt{B_0/B}$):* primary synchrotron restores X-rays (`f_had_X = 0.18–0.40`), yielding converged two-sided allowed solutions across $B = 60, 80, 100\text{ G}$ with $L_\nu/L_{\rm GeV} = 0.154, 0.096, 0.066$ uncooled (`0.099, 0.059, 0.035` $\mu$-cooled), `rat_opt = 1.09–1.16`, `rat_X = 0.85–0.95`, `rat_TeV = 4.24–9.55` (`rat_MeV = 0.20–0.24` remains below the leptonic EC shoulder). Hence the like-for-like contrast against hybrid ($0.205$) is **`1.3–3.1×` uncooled (`2.1–5.8×` $\mu$-cooled)**, while $L_{\rm CR}/L_{\rm GeV}$ still contrasts by **`35–72×`**.

### 4.7 BLR Radial Profile Sensitivity (R3, `verify_blr_profile_sensitivity.csv`)
Comparing production `piecewise_step` against the smooth Ghisellini & Tavecchio (2009) `(17/12)/(1+(r/R_BLR)^3)` profile at fixed `(L_e, L_p)` (`L_p = 1.0e45` for `3C 279` Q/F, `2.53e46 erg/s` for `PKS 2345-16`), using the exact same Shakura-Sunyaev scattered disk component and `u_BLR_prime = u_Lya + u_HeII + u_sc_disk` as `lephad_solver.build_external_photon_field`:

| State ($r_{\rm diss}/R_{\rm BLR}$) | Profile | $u'_{\rm BLR}$ [erg/cm³] | `conv` | $F_{\rm GeV}$ | $F_\nu$ | $L_\nu/L_{\rm GeV}$ | $\nu_{\rm eff,p\gamma}$ | $e_{\rm res,glob}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `FSRQ_Q_3C279` (`1.444`) | `piecewise_step` | `0.501` | `True` | `2.00e-10` | `2.75e-11` | `0.138` | `5.68e-5` | `+5.09e-8` |
| `FSRQ_Q_3C279` (`1.444`) | `gt09_smooth_17_12` | **`11.59` (`23.1×`)** | `True` | `1.02e-9` | `5.05e-10` | **`0.494` (`3.59×`)** | **`1.04e-3` (`18.4×`)** | `+7.55e-7` |
| `FSRQ_F_3C279` (`0.950`) | `piecewise_step` | `32.82` | `True` | `3.04e-9` | `3.18e-10` | `0.105` | `6.56e-4` | `+2.20e-7` |
| `FSRQ_F_3C279` (`0.950`) | `gt09_smooth_17_12` | `25.03` (`0.76×`) | `True` | `2.85e-9` | `2.52e-10` | `0.088` (`0.85×`) | `5.19e-4` (`0.79×`) | `+1.90e-7` |
| `FSRQ_Q_PKS2345` (`1.108`) | `piecewise_step` | `0.371` | `False` | `2.21e-11` | `1.62e-11` | `0.731` | `3.71e-5` | `+4.28e-8` |
| `FSRQ_Q_PKS2345` (`1.108`) | `gt09_smooth_17_12` | **`4.05` (`10.9×`)** | `False` | `7.09e-11` | `4.88e-11` | **`0.688` (`0.94×`)** | **`1.12e-4` (`3.02×`)** | `+1.34e-7` |

**Key physical finding:** Under the piecewise step, `u'_BLR` jumps **`65.55×`** and $\nu_{{\rm eff},p\gamma}$ jumps **`11.55×`** from quiescent (`1.44 R_BLR`) to flaring (`0.95 R_BLR`) `3C 279`; under smooth GT09 `(17/12)/(1+(r/R)^3)`, `u'_BLR` changes only **`2.16×`** and the flare/quiescent $\nu_{{\rm eff},p\gamma}$ ratio collapses to **`0.50×`** (because `FSRQ_Q_3C279` has `2×` larger `R_blob` and lower `boost_BLR`, increasing target photon number density $n'_{\rm BLR} R'$ once the cliff is removed; real BLRs lie between the Lambertian shell and smooth GT09 limits). Note that `verify_blr_profile_sensitivity.csv` is reproduced verbatim by `verify_addendum.py` (`PKS 2345-16` both `conv=False` at `it=120`, `rel_diff=9.1e-5/6.8e-5`).

---

## 5. Fixed-SED Mechanism Sweep Across States & Regimes

Full results: `sweep_results.csv` (77 sub-runaway rows: **39 `converged=True`, 38 `converged=False`**; 13 excluded rows retained in `sweep_results_raw.csv`) and `sweep_summary.json`. All `Max SED-allowed` columns below enforce the **uniform symmetric two-sided spectral test** (`0.75 <= rat_GeV <= 1.25`, `1/3 <= rat_opt <= 3`, `1/3 <= rat_X <= 3`, `rat_TeV <= 10`).

![Mechanism scaling across FSRQ, LBL, and HBL](fig1_mechanism_scaling.png)

![Representative SEDs and cascade reprocessing](fig2_seds_and_cascades.png)

| State | Regime | `conv` (`T/n`) | Max 2-sided SED-allowed $f_{{\rm had},\gamma}$ | $L_\nu/L_{\rm GeV}$ at $f_{\max,\rm SED}$ | $L_\nu/L_{\rm GeV}$ (pure had., unc.) | $L_{\rm CR,esc}/L_{\rm GeV}$ (pure had.) | $P_{\rm jet}/L_{\rm Edd}$ (pure had.) |
|---|---|---:|---:|---:|---:|---:|---:|
| `FSRQ_Q_3C279` | Hybrid $p\gamma$+BH | **`6/6`** | `0.193` | **`0.205`** (`0.225` at $0.213$) | `1.035` (excl.) | `2.21e4` (`3.82e3` at $0.193$) | `253` (`41.2` at $0.193$) |
| `FSRQ_Q_3C279` | $p$-Synch ($B=60\text{--}100$ G)\*\* | **`3/3`** | `1.000` | **`0.066–0.154`** (`0.035–0.099` cool.) | `0.066–0.154` | `52.8–109` | `1.74–2.10` |
| `FSRQ_Q_3C279` | $\gamma$-Opaque Core | `1/4` | `0.000` (opt fail) | — | `0.291` (`f_had=0.15`) | `8.66e3` | `38.4` |
| `FSRQ_F_3C279` (in BLR) | Hybrid $p\gamma$+BH | `1/6` | `0.108` | `0.150` | `1.292` | `1.93e3` | `384` |
| `FSRQ_F_3C279` (in BLR) | $p$-Synch ($B=30\text{--}100$ G)\*\* | `0/3` | `0.000` (X-ray fail) | — | `2.62–4.91` | `25–28` | `1.65–2.97` |
| `FSRQ_F_3C279` (in BLR) | $\gamma$-Opaque Core | `0/1` | `0.000` (opt/X fail) | — | `1.246` | `8.33e3` | `566` |
| `FSRQ_Q_PKS2345` | Hybrid $p\gamma$+BH | `4/6` | `0.000` (TeV fail\*) | — | `0.854` | `1.09e5` | `52.2` |
| `FSRQ_Q_PKS2345` | $p$-Synch ($B=30\text{--}100$ G; 60–100 conv.)\*\* | `2/3` | `0.000` (TeV/X fail\*) | — | `0.129–0.806` (`0.129–0.325` conv.) | `53–153` (`53–98` conv.) | `0.09–0.19` |
| `LBL_Q_PKS0426` | Hybrid $p\gamma$+BH | `1/6` | `0.018` | `0.0072` | `4.926` (`rG=0.04`) | `5.34e6` | `8024` |
| `LBL_Q_PKS0426` | $p$-Synch ($B=30\text{--}100$ G)\*\* | **`3/3`** | `1.000` (`B=30 G`) | **`0.0219`** (`1.35e-2` cool.) | `0.0017–0.0219` | `4.43–18.2` | `3.54–32.6` |
| `LBL_Q_PKS0426` | $\gamma$-Opaque Core | `0/4` | `0.000` (opt fail) | — | `0.305` (`f_had=0.35`) | `7.22e3` | `535` |
| `LBL_F_PKS0426` | Hybrid $p\gamma$+BH | `1/4` | `0.098` | `0.080` | `0.080` (`f_had=0.10`) | `7.04e3` | `892` |
| `LBL_F_PKS0426` | $p$-Synch ($B=30\text{--}100$ G)\*\* | `0/3` | `0.000` (opt/X fail) | — | `0.0103–6.06` | `6.09–15.1` | `2.87–8.97` |
| `HBL_Q_Mkn421` | Hybrid $p\gamma$+BH | `4/4` | `0.236` | `0.241` | `0.356` (`f_had=0.36`) | `2.76e4` | `13.7` |
| `HBL_Q_Mkn421` | $p$-Synch ($B=30, 50$ G\*\*\*) | **`2/2`** | `1.000` | `1.23e-3–3.24e-3` | `1.23e-3–3.24e-3` | `4.22–7.61` | `6.17–17.1` |
| `HBL_Q_Mkn421` | $\gamma$-Opaque Core | `4/4` | `0.000` (opt/X fail) | — | `0.476` (`f_had=0.35`) | `2.52e4` | `8.23` |
| `HBL_F_Mkn421` | Hybrid $p\gamma$+BH | `4/4` | `0.325` | `0.427` | `0.427` (`f_had=0.33`) | `1.35e4` | `13.7` |
| `HBL_F_Mkn421` | $p$-Synch ($B=30\text{--}100$ G)\*\* | **`3/3`** | `1.000` | **`1.61e-3–1.54e-2`** (`6.51e-4–6.39e-3` cool.) | `1.61e-3–1.54e-2` | `2.03–8.21` | `1.55–17.1` |
| `HBL_F_Mkn421` | $\gamma$-Opaque Core | `0/4` | `0.000` (opt/X fail) | — | `0.675` (`f_had=0.41`) | `1.48e4` | `16.5` |

\*`FSRQ_Q_PKS2345` failed `rat_TeV <= 10` relative to its tiny BLR-absorbed pure-leptonic anchor TeV flux.  
\*\*All `B_proton_synch` neutrino fluxes are uncooled upper bounds; $\mu^\pm$ synchrotron cooling lowers them by `20%–60%` (Table in Sec. 4.6). For `HBL_F_Mkn421`, baseline $\gamma_{p,\max}$ underpredicts TeV (`rat_TeV = 0.045–0.100`), while raising $\gamma_{p,\max}$ to `(4.5–7.5)e9` reproduces TeV (`rat_TeV = 0.51–0.90`, Sec. 4.8).  
\*\*\*`HBL_Q_Mkn421` `B = 100 G` ($L_\nu/L_{\rm GeV} = 3.40\times 10^{-4}$) is retained in `sweep_results_raw.csv` ($e_{\rm res} = -0.072$, filtered by $|e_{\rm res}| < 0.05$).

**Key flare-state insight:** Under the production piecewise BLR profile, `FSRQ_F_3C279` (`0.95 R_BLR`) shows `11.5×` lower `L_CR/L_GeV` (`2.21e4 -> 1.93e3`) than `FSRQ_Q_3C279` (`1.44 R_BLR`), **but Sec. 4.7 proves that apparent flare jump is driven by crossing the discontinuous BLR cliff** (`F/Q` $\nu_{{\rm eff},p\gamma}$ flips from `11.55×` to `0.50×` under smooth GT09). Even with a smooth BLR, flaring LBLs (`LBL_F_PKS0426`, no external field) show ~4× higher SSC-driven $p\gamma$ efficiency, and flaring in-BLR `FSRQ_F` proton-synchrotron flips from neutrino-quiet to neutrino-loud + X-ray-ruled-out (`rat_X = 24.8–90.7×`), while flaring `LBL_F` proton-synchrotron remains unconverged and fails the two-sided optical/X-ray bounds across `B = 30–100 G`.

---

## 6. Population Propagation Across 324 Blazars & Comparison to IceCube/ACT/2LAC/Kouch+/MC25

Anchored to Rodrigues+ (2024, Sec. 4.3): the 324-blazar sample sum (`7.103e-11 erg cm^-2 s^-1` $\nu_\mu+\bar\nu_\mu$) equals **5.0%** of the IceCube all-sky diffuse flux (1-flavor anchor `1.421e-9 erg cm^-2 s^-1`; analytic check vs $E^2 dN_{1\nu}/dE = 6\times 10^{-9}(E/1\,\mathrm{PeV})^{-0.5}\ \mathrm{GeV\,cm^{-2}\,s^{-1}\,sr^{-1}}$ gives `3.2%` over 10 TeV–2 PeV and `10.3%` over 100 TeV–10 PeV). Multiplying by `4×` (Rodrigues+ 2024's Fermi-LAT luminosity-function extrapolation: 5% $\to$ ~20%; sensitivity `3×–6×` recorded in `pop_scenarios.csv`) compares directly to published all-sky limits — **including `1611.03874` Table 4's tighter FSRQ-specific limit (`5%–17%` equal-weight; `5%` $\gamma$-weight; `7%` $\gamma$ extrap.)** alongside the all-2LAC `19%–27%` limit:

![Population bounds vs published IceCube limits](fig3_population_bounds.png)

### Per-Class Upper Bounds (`pop_bounds_per_class.csv`, 4× extrapolation, `f_grid = 4001`)
| Blazar Class ($N$) | Mechanism | $\%\,$IC at $f_{\max,\rm sub}$ | $\langle f_{{\rm had},\gamma}\rangle_{\max}$ (ACT 5%) | FSRQ 2LAC (`5–17%`) | All-2LAC (`27%`) | All-2LAC (`50%`) | $\sum L_{\rm CR}^{\rm iso}$ cap at 27% [erg/s] |
|---|---|---:|---:|---:|---:|---:|---:|
| **FSRQ** (241, 3C 279 ref) | Hybrid $p\gamma$+BH | `714%` | **`0.0055`** | **`0.0055–0.0210`** | **`0.0345`** | **`0.0660`** | `5.60e52` |
| **FSRQ** (241, PKS 2345 ref) | Hybrid $p\gamma$+BH | `589%` | **`0.0065`** | **`0.0065–0.0220`** | **`0.0375`** | **`0.0743`** | `1.20e53` |
| **FSRQ** (241, 3C 279 ref) | $\gamma$-Opaque Core\* | `201%`\* | **`0.00225`** | **`0.00225–0.00875`** | **`0.0158`** | **`0.0320`** | `4.71e52` |
| **FSRQ** (241, PKS 2345 ref) | $\gamma$-Opaque Core\* | `143%`\* | **`0.00375`** | **`0.00375–0.0133`** | **`0.0213`** | **`0.0448`** | `4.51e52` |
| **FSRQ** (241, 3C 279 ref) | $p$-Synch ($B=80$ G med., unc.) | `66.4%` | **`0.075`** | **`0.075–0.256`** | **`0.407`** | **`0.753`** | `2.35e51` |
| **FSRQ** (241, 3C 279 ref) | $p$-Synch ($B=80$ G med., $\mu$-cool.)\*\* | **`40.5%`** | **`0.123`** | **`0.123–0.419`** | **`0.666`** | `1.000` | — |
| **FSRQ** (241, PKS 2345 ref) | $p$-Synch ($B=60$ G, unc. / cool.) | `224% / 117%` | `0.022 / 0.043` | `0.022–0.076 / 0.043–0.146` | `0.120 / 0.231` | `0.223 / 0.428` | `9.38e50` |
| **LBL+IBL** (60) | Hybrid $p\gamma$+BH | `56.2%` | **`0.057`** | — | **`0.218`** | **`0.341`** | `2.74e53` |
| **LBL+IBL** (60) | $\gamma$-Opaque Core\* | `53.5%`\* | **`0.0118`** | — | **`0.159`** | **`0.327`** | `3.36e52` |
| **LBL+IBL** (60) | $p$-Synch ($B=40$ G med., unc.) | **`2.04%`** | **`1.000`** | — | **`1.000`** | **`1.000`** | `9.42e49` |
| **HBL** (17) | Hybrid $p\gamma$+BH | `54.6%` | **`0.0275`** | — | **`0.168`** | **`0.329`** | `9.27e51` |
| **HBL** (17) | $\gamma$-Opaque Core\* | `72.9%`\* | **`0.016`** | — | **`0.109`** | **`0.225`** | `4.63e51` |
| **HBL** (17) | $p$-Synch ($B=30\text{--}50$ G med., unc.) | **`0.34%`** | **`1.000`** | — | **`1.000`** | **`1.000`** | `2.55e48` |

\*Sub-runaway ceilings: `FSRQ_3C279ref C_opaque_core` `f_max_sub = 0.149`, `FSRQ_PKS2345ref C_opaque_core` `0.147`, `LBL_IBL C_opaque_core` `0.352`, `HBL C_opaque_core` `0.351`.  
\*\*`FSRQ_3C279ref` median `B = 80 G` $\mu$-cooled estimate multiplies by `f_surv_tot = 0.6104` from `verify_muon_cooling.csv` (across `B = 60, 80, 100 G`: uncooled `106.4%, 66.4%, 45.3%`; $\mu$-cooled `68.4%, 40.5%, 24.4%`). Note `pop_bounds_per_class.csv` treats each class *independently* against the full diffuse limit.

### Optical-Flare & Overlapping-Source Cross-Checks (R4)
- **Kouch+ (2026, `2510.16585`, $\lesssim 8\%$ during major optical flares):** At 5% flare duty cycle × 10× $\gamma$-ray flux:
  - `S4_flare_duty5pct_x10_A_hybrid_pgBH` ($f_{{\rm had},\gamma} = 0.10$): **`67.9%`** of diffuse flux (**8.5×** over Kouch+ 2026), restricting flaring hybrid jets to $\langle f_{{\rm had},\gamma}\rangle \lesssim 0.01$.
  - `S4_flare_duty5pct_x10_C_opaque_core_MISSING_LBL`: **`NaN` (not computed; no silent `0.0` fallback)** because `LBL_F_PKS0426 C_opaque_core` immediately triggered supercritical runaway (`tau10 = inf`, `err = nan`) with 0 clean rows in `sweep_results.csv` (and 4/5 `FSRQ_F_3C279 C_opaque_core` rows exploded or produced `NaN`).
  - `S4_flare_duty5pct_x10_B_proton_synch_XRAY_RULED_OUT_MU_COOLED`: unphysical (`1609.8%` raw uncooled) because flaring in-BLR `FSRQ_F` (`rat_X = 24.8–90.7×`, `conv=False`, $\mu$-cooled) massively violates X-ray SEDs and flaring `LBL_F` (`conv=False`, `rat_opt = 295, 5.25` at `B = 30, 60 G`, `rat_X = 0.29` at `B = 100 G`) fails the two-sided optical/X-ray bounds.
- **Sasse & dos Anjos (2026, `2609.10128`, 4 overlapping sources; `pop_overlap_comparison.csv`):** For `AP Librae`, `TXS 1700+685`, `PKS 2326-502`, and `PKS 2345-16`, Rodrigues+ (2024)'s compact one-zone baseline already carries $P_p^{\rm 2s} = 8.6\times 10^{46}$–$6.0\times 10^{48}\ \mathrm{erg\,s^{-1}}$ ($0.39$–$81\,L_{\rm Edd}$), far above the $10^{44}$–$10^{46}\ \mathrm{erg\,s^{-1}}$ optically thin UHECR power in `2609.10128`.
- **Rodrigues+ (2026, `2508.18345`, `PKS 0605-08`):** The compact one-zone R24 fit (`CGRABS J0607-0834`) has $P_p^{\rm 2s} = 0.40\,L_{\rm Edd}$ and $E_\nu^{\rm pk} = 0.65$ PeV, whereas the extended multi-zone proton-synchrotron/EeV jet in `2508.18345` reaches $>100$ PeV neutrinos with only ~1% $L_{\rm Edd}$ in protons — showing that **multi-zone radial structure** decouples PeV neutrino bounds from EeV CR/neutrino production.
- **Volumetric CR luminosity density context (`z <= 0.3`, $N=41$):** Beaming-invariant all-energy ($\gamma_p \ge 100$) emissivity $\dot{\varepsilon}_{\rm CR} = V_{\rm com}^{-1}\sum_{z\le 0.3} L_{\rm CR}^{\rm iso}$ ($V_{\rm com} = 7.918\times 10^9\ \mathrm{Mpc}^3$) reaches `1.44e49 erg Mpc^-3 yr^-1` for `S0_R24_bestfit` (dominated by 4 super-Eddington low-$z$ BL Lac/BCU sources: `1H 1914-194`, `ZS 0214+083`, `3C 371`, `PKS B1413+135`), drops to `1.66e47` for `S1_EddCap(f=0.005)`, and `1.73e46` (`1.72e46` EddCap) for `S2_proton_synch`. Because $\gamma_p^{\max} \le 10^7$ in R24, these are all-energy proton reservoirs ($E_p \ll 10^{19}$ eV), not direct Auger UHECR budgets ($\sim 10^{44}\ \mathrm{erg\,Mpc^{-3}\,yr^{-1}}$).

---

## 7. Assumptions, Limitations & Weakest Step

1. **Weakest step — Single-zone steady-state + population archetype extrapolation:** Assigning quiescent `3C 279` / `PKS 0426-380` / `Mkn 421` scaling curves across all 324 blazars (plus a fixed $4\times$ Fermi-LAT completeness factor; sensitivity `3×–6×` saved) ignores source-by-source variance in $B'$, $R'$, $R_{\rm diss}/R_{\rm BLR}$, $\gamma_p^{\max}$, and spectral index $\alpha_p$ (fixed $\alpha_p = 1.0$, matching Rodrigues+ 2024; softer $\alpha_p = 2.0$ dramatically raises $L_{\rm CR,esc}$ and $P_{\rm jet}/L_{\rm Edd}$ at fixed $L_\nu$).
2. **Unmodeled microphysics & dynamics:**
   - **No explicit $\mu^\pm/\pi^\pm$ synchrotron cooling** inside the kinetic equations (affects **all 20/20** `B_proton_synch` rows by `20%–60%`, quantified analytically in Sec. 4.6).
   - **Discontinuous BLR step** at $r_{\rm diss} = R_{\rm BLR}$ (`12.14×` jump; omits GT09 `17/12`), driving most of the `FSRQ_F` vs `FSRQ_Q` flare $p\gamma$ jump (quantified in Sec. 4.7).
   - **Picard iteration limits:** `38/77` sweep rows, `3/4` `AM³` rows, `4/4` `PKS 2345-16` grid rows, and `5/6` $\tau$ rows hit `max_iter` with `converged = False` (audited at `max_iter=250` in Sec. 4.5); `ell_gam >= 1` (`R = 1e14, 5e13`) enters a supercritical cascade requiring time-dependent evolution.
   - Bethe-Heitler pair spectrum uses exact CZS92 energy-loss rate + KA08 Eq. (64) domain with a calibrated log-normal shape (`+6–12%` sensitivity vs $\delta$-like injection; exact Blumenthal 1970 Eq. 10 double integral not implemented).
   - Steady-state ignores time-dependent flare lags (`2511.01361`), multi-zone radial structure (`2508.18345`), and EBL attenuation (dominant above 100 GeV–TeV).
   - `diffusive_bohm` and `diffusive_kolmogorov` both hit the adopted `10 R'/c` trapping ceiling at $\gamma_p \le 10^6$; `verify_nuclei_survival.csv` `r_gdr` is an intact-species interaction rate (`5–8%` single-bin 16-pt Lorentzian quad error at `hi=150 MeV`, `<0.1%` integrated).
   - `HBL_Q_Mkn421` `B_proton_synch` covers `B = 30, 50 G` in `sweep_results.csv`, while `B = 100 G` ($L_\nu/L_{\rm GeV} = 3.40\times 10^{-4}$) is retained in `sweep_results_raw.csv` because its low-$\gamma_{e,\min}$ pile-up gives $|e_{\rm res}| = 0.072 > 0.05$ (`HBL_F_Mkn421` covers all three `B = 30, 50, 100 G` cleanly).

---

## 8. File Index & Reproduction Command

```bash
bash run_all.sh
```
*(Strictly 1 CPU core via `OMP/OPENBLAS/MKL/NUMBA_NUM_THREADS=1`; uses bundled `data/model_parameters.csv`, `data/am3_ref/*.csv`, and `ka08_tables.json` — fully offline and reproducible.)*

- Reports & metadata: `README.md`, `solution.md`, `result.json`.
- Code: `microphysics.py`, `lephad_solver.py`, `verify_solver.py`, `run_mechanism_sweep.py`, `run_lbl_hbl_sweep.py`, `population_analysis.py`, `make_plots.py`, `verify_addendum.py`, `run_all.sh`.
- Inputs: `ka08_tables.json`, `data/model_parameters.csv`, `data/am3_ref/*.csv`, `data/DATA_SOURCES.md`.
- Verification tables: `verify_microphysics.json`, `verify_am3_benchmark.csv`, `verify_grid_convergence.csv`, `verify_tol_convergence.csv`, `verify_sensitivity.csv`, `verify_tau_reprocessing.csv`, `verify_nuclei_survival.csv`, `verify_r1_highiter.csv`, `verify_muon_cooling.csv`, `verify_psyn_refit.csv`, `verify_blr_profile_sensitivity.csv`.
- Sweep & population tables: `sweep_results.csv`, `sweep_results_raw.csv`, `sweep_summary.json`, `sweep_representative_seds.npz`, `pop_catalog_audit.json`, `pop_scenarios.csv`, `pop_bounds_per_class.csv`, `pop_overlap_comparison.csv`.
- Figures: `fig1_mechanism_scaling.png`, `fig2_seds_and_cascades.png`, `fig3_population_bounds.png`.
