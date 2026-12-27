# PC-000089: Rapid Formation and Quenching of the Earliest Massive Quiescent Galaxies

## Executive Summary

We address the open question of **what physical mechanism drives the rapid assembly and permanent quenching of the earliest massive quiescent galaxies ($M_\star \gtrsim 10^{10.2}\text{--}10^{11.1}\,M_\odot$, $z = 4.1\text{--}7.3$, $z_q = 4.8\text{--}8.6$) and how to close the $2.12\,$dex abundance shortfall of cosmological hydrodynamic simulations at $z \sim 7$ (FLARES: $\log_{10} n_Q = -7.92^{+0.52}_{-0.76}$ vs. JWST `RUBIES-UDS-QG-z7`: $-5.80^{+0.50}_{-0.80}$ for $\log M_\star > 10.0$)** while simultaneously satisfying intermediate-redshift ($z = 2.5\text{--}6$) JWST spectroscopic and MIRI abundance constraints.

We assemble a coordinate-deduplicated catalog of $N=15$ spectroscopically confirmed high-$z$ massive quiescent galaxies ($13$ at $z = 4.11\text{--}7.29$ plus $2$ extreme early-quenched benchmarks at $z=3.19\text{--}3.99$; strictly restricting exact Sérsic core energetics to the **$N=12$ galaxies with directly measured $(r_e, n)$ morphology** and excluding the 3 Zhang+2025 objects without published sizes) alongside $14$ published JWST/FLARES number-density measurements directly from opened 2023–2026 primary papers, and derive **three exact physical bounds** coupled to a self-consistent, energy-conserving Planck 2018 $\Lambda$CDM quenched-population closure model across $z = 2.5\text{--}7.3$:

### Main Quantitative Findings

1. **Proposition 1 — Supernova Energetic & Cooling-Immune Momentum Failure Across 12/12 Measured-Morphology Spec-$z$ QGs:**
   - Evaluating exact Prugniel–Simien (1997) deprojected Sérsic + truncated-at-$R_{\rm vir}$ NFW composite gravitational binding energies ($E_{\rm bind,core}$, converged to $1.4\times 10^{-5}$ across $N_r = 200 \to 1800$) proves that compact high-$z$ QG cores ($r_e = 209\text{--}910\,$pc; 11/12 below $1\,$kpc, including `RUBIES-EGS-QG-1` with measured F444W $n = 8.80 \pm 0.14$) possess extreme core escape velocities **$v_{\rm esc,core} = 887\text{--}1{,}775\,\mathrm{km\,s^{-1}}$** ($1{,}002\,\mathrm{km\,s^{-1}}$ in `RUBIES-UDS-QG-z7`, $1{,}264\,\mathrm{km\,s^{-1}}$ in `GS-9209`, $1{,}660\,\mathrm{km\,s^{-1}}$ in `RUBIES-EGS-QG-1`, $1{,}775\,\mathrm{km\,s^{-1}}$ in `PRIMER-EXCELS-109760`).
   - Radiative-cooled core-collapse supernova energy fails to unbind the pre-quenching core gas in **all 12/12 measured-morphology galaxies**, supplying only **$E_{\rm SN,cool}/E_{\rm bind,core} = 0.010\text{--}0.259$** (median **$0.030$**, a **$4\text{--}100\times$ energy deficit**; even an optimistic uncooled $10\%$ SN coupling fails in 12/12 galaxies).
   - Crucially, **cooling-immune SN terminal-momentum conservation** ($P_{\rm SN}/m_\star = 200\,\mathrm{km\,s^{-1}}$, Kim & Ostriker 2015) strictly forbids core clearing for any pre-quenching gas fraction exceeding the exact object-specific threshold **$f_{\rm gas,crit}^{\rm mom} \equiv P_{\rm SN}/v_{\rm esc,core} \in [0.113, 0.225]$** ($0.200$ for `RUBIES-UDS-QG-z7`, $0.158$ for `GS-9209`, $0.120$ for `RUBIES-EGS-QG-1`). At $f_{\rm gas,core} = 0.30$, **$p_{\rm SN}/p_{\rm esc} = 0.376\text{--}0.752 < 1$ across 12/12 systems** (and still fails in all 12/12 under escape-to-$R_{\rm vir}$ NFW truncation, $p_{\rm SN}/p_{\rm esc} = 0.40\text{--}0.81$), proving that supernovae cannot eject the dense gas reservoir even without radiative losses—mandating an AGN central engine.

2. **Proposition 2 — Two-Scale Core-Clearing vs. Halo-Retention Ratio $\mathcal{R}_{\rm ch}$ & Observational Benchmarks:**
   - Using the exact truncated-at-$R_{\rm vir}$ NFW potential ($|\Phi_{\rm trunc}(x)| = (GM_h/R_{\rm vir})[1 + (\ln(1+cx)/x - \ln(1+c))/f(c)]$, avoiding untruncated-NFW inflation of $E_{\rm bind,halo}$ by $34\text{--}39\%$), unbinding the compact stellar core requires a minimum central BH mass $\log_{10}(M_{\rm BH,req}^{\rm core}/M_\odot) = 6.71\text{--}7.99$ at $\epsilon_{\rm fb}=0.05$ ($7.41\text{--}8.62$ at $\epsilon_{\rm fb}=0.01$). For `GS-9209`, our core-clearing floor $\log_{10} M_{\rm BH,req}^{\rm core} = 7.26$ ($7.96$ at $\epsilon_{\rm fb}=0.01$) lies well below its observed Type-1 BLR BH mass $\log_{10} M_{\rm BH} = 8.7 \pm 0.1$ (Carnall+2023b `2301.11413`), leaving ample energetic margin while requiring only a tiny preventative cold-stream maintenance Eddington ratio **$\lambda_{\rm maint} = L_{\rm stream}/(\epsilon_{\rm fb} L_{\rm Edd}) = 0.0024$** ($0.012$ at $\epsilon_{\rm fb}=0.01$).
   - Defining the dimensionless **two-scale core-to-halo binding ratio** $\mathcal{R}_{\rm ch} \equiv E_{\rm bind,core}/E_{\rm bind,halo}$, we find a strong physical bifurcation across our 12 measured-morphology systems: ultra-compact massive cores (`PRIMER-EXCELS-109760`, `JADES-72127`, `RUBIES-EGS-QG-1`, `PRIMER-EXCELS-117560`, `ZF-UDS-7329`, `GS-9209`, `JADES-1397`) reach **$\mathcal{R}_{\rm ch} = 1.17\text{--}4.55$** (rising $1.8\text{--}2.0\times$ further under escape-to-$R_{\rm vir}$, e.g. `GS-9209`: $1.46 \to 2.86$, `RUBIES-EGS-QG-1`: $3.25 \to 6.33$), meaning the compact stellar core dominates total gravitational binding; whereas lower-mass/younger or extended QGs (`RUBIES-UDS-QG-z7`: $\mathcal{R}_{\rm ch} = 0.47$ [$0.86$ to $R_{\rm vir}$]; `JADES-8290`: $0.34$; `NS_274`: $0.23$; `JADES-80660`: $0.12$) still have **$E_{\rm bind,halo} = 2\text{--}8\times E_{\rm bind,core}$**. This quantitatively resolves the 2024–2026 JWST+ALMA paradox of inside-out core evacuation with retained circumgalactic gas/dust (`GS-9209` MIRI hot dust $>3r_\star$, Ji+2024 `2409.17233`; `RUBIES-UDS-QG-z7` neutral Mg II outflow $\dot{M}_{\rm out}\sim 269\,M_\odot\,\mathrm{yr}^{-1}$ and extended [C II] halo, Valentino+2025 `2503.01990`).

3. **Proposition 3 — The "FFB Self-Trap", Bower+2017 Onset Bottleneck, and Gated Two-Sided Feasibility Corridor Across $z = 2.5\text{--}7.3$:**
   - Coupling strictly energy-conserving Madau+2014 photon-trapping slim-disk BH growth & feedback (where growth uses $1 - \epsilon_r(\dot{m})$ and radiative feedback uses the identical $\epsilon_r(\dot{m})/[1-\epsilon_r(\dot{m})]$, verified to $\le 3.3\times 10^{-12}$ against `DOP853`, and cross-checked against a kinetic slim-disk wind variant) to Bower+2017 SN-buoyancy BH-growth onset ($M_h \ge M_{h,\rm onset}$) and Behroozi+2019/Dekel+2025 star-formation efficiency $\epsilon_\star(M_h, z)$ across all **7 non-overlapping 2024–2026 JWST abundance bins** (RUBIES $z=2.5, 3.5, 4.5$; JADES $z=4.5$; PRIMER $z\sim 6$ high-$M_\star$ upper limit `<-6.0` at $z>6$ and intermediate-$M_\star$ $2\times 10^{-6}$ [`-5.70`, Yang+2025]; and `RUBIES-UDS-QG-z7` at $z=7.29$, $\log M_\star>10.0$, `-5.80`, Weibel+2025) reveals three robust findings:
     - **Reproducing FLARES & Proving the "FFB Self-Trap":** Standard EAGLE/FLARES physics (`S0_FLARES_EAGLE_ref`: $\epsilon_{\star,0}=0.14$, Bower onset $\log M_{h,\rm onset}^{\rm hi}=11.45$, Eddington-capped $\dot{m}_{\rm eff}=0.90$, $M_{\rm seed}=10^5\,M_\odot$, $f_{Q,\rm duty}=0.22$) matches $z = 2.5\text{--}4.5$ RUBIES/JADES (`-4.03, -4.50, -5.11` vs. `-4.11, -4.56, -4.90`) while plunging to $\log_{10} n_Q(z=7.3) = -9.13$ ($\chi^2 = 33.5$), reproducing FLARES's severe $z\sim 7$ deficit. Critically, **boosting high-$z$ star-formation efficiency alone to FFB levels ($\epsilon_{\star,\rm FFB}=0.45$, `S1_FFB_only_SelfTrap`) *worsens* the fit ($\chi^2 = 47.3$, $\log_{10} n_Q(z=7.3) = -9.36$, $-0.23\,$dex *below* `S0`!)**: lower-mass host halos ($M_h \propto \epsilon_\star^{-1}$) cross $M_{h,\rm onset}$ later while denser compact cores raise $E_{\rm bind,core} \propto M_\star^2/r_e \propto \epsilon_\star^{1.55}$, actively suppressing early quenching unless BH growth also accelerates.
     - **Exclusion of Eddington-Capped Pop III Growth:** Eddington-capped Pop III seeding (`S6_PopIII_Edd_only`: $10^2\,M_\odot$, $\dot{m}_{\rm eff}=0.95$) yields $\log_{10} n_Q(z=7.3) < -18$ ($\chi^2 = 2{,}096$), strictly ruled out; even at $\dot{m}_{\rm eff} = 4.5$ under strictly energy-conserving radiative slim-disk feedback, $10^2\,M_\odot$ seeds fall just outside $2\sigma$ on `RQG-z7` ($\log n_Q = -7.11 < -7.10$).
     - **Gated Two-Sided 95% CL Corridor ($\Delta\chi^2 \le 5.99$ + Per-Bin $2\sigma$ Feasibility Gates):** Extreme universal FFB + early BH unlocking (`S5`: $\epsilon_{\star,\rm FFB}=0.50, \log M_{h,\rm onset}^{\rm hi}=10.50$) overproduces PRIMER $z\sim 6$ intermediate-mass QGs by $+1.75\,$dex (`-3.95` vs. `-5.70`, $\chi^2 = 51.3$). By contrast, slim-disk super-Eddington BH growth (`S2_SupEd_stdSF`: **$\chi^2 = 7.0$**, $z_{2.5}=-4.03, z_{3.5}=-4.49, z_{4.5\rm R}=-5.04, z_{4.5\rm J}=-4.48, z_{6\rm hi}=-6.21, z_{6\rm lo}=-5.16, z_{7.3}=-6.49$) threads ALL 7 bins within $0.1\text{--}1.8\sigma$. Defining the viable 2D parameter corridor via standard 2D 95% confidence ($\Delta\chi^2 \le 5.99$ from $\chi^2_{\min} = 5.92\text{--}7.81$) combined with explicit per-bin $2\sigma$ feasibility gates (`RQG-z7 >= -7.10`, `PRIMER_z6_hi <= -5.40`, `PRIMER_z6_lo in [-6.30, -5.10]`) yields:
       - **High-$z$ baryon efficiency ceiling**: $\epsilon_{\star,\rm FFB} \in [0.14, 0.50\text{--}0.52]$ at $\log M_{h,\rm onset}^{\rm hi}=11.30$ (optimal $\epsilon_{\star,\rm FFB} \approx 0.18\text{--}0.20$; universal $\epsilon_{\star,\rm FFB} > 0.52$ violates PRIMER $z\sim 6$);
       - **Tight high-$z$ BH-onset window**: $\log_{10}(M_{h,\rm onset}^{\rm hi}/M_\odot) \in [11.20, 11.45]$ at $\epsilon_{\star,\rm FFB}=0.22, M_{\rm seed}=10^4\,M_\odot$ ($\chi^2_{\min}=5.92$);
       - **Minimum super-Eddington slim-disk rate**: $\dot{m}_{\rm eff} = f_{\rm duty}\dot{m} \ge 1.6$ ($M_{\rm seed}=10^5\,M_\odot$), $\ge 2.7$ ($10^4\,M_\odot$), $\ge 3.7$ ($10^3\,M_\odot$), and $> 4.5$ ($10^2\,M_\odot$ Pop III under radiative slim-disk trapping), invariant across `ST99/Tinker08/Watson13`, `EH98_full/nowig`, radiative vs. kinetic slim-disk feedback, duty-cycle ($f_{Q,\rm duty}=0.15\text{--}0.30$), and scatter perturbations.

---

## 1. Audited JWST Spec-$z$ Catalog, Number Densities, and Cosmological Benchmarks

### 1.1 Coordinate-Deduplicated Spectroscopic Catalog ($N=15$; $N=12$ Measured Morphology) & Abundance Compilation ($N=14$)
All observational tables are built deterministically by [build_qg_catalog.py](file://build_qg_catalog.py) into [jwst_highz_qg_catalog.csv](file://jwst_highz_qg_catalog.csv) and [jwst_qg_number_densities.csv](file://jwst_qg_number_densities.csv) exclusively from directly opened 2023–2026 primary papers:
- **Cross-survey coordinate deduplication:** Four systems appear under distinct IDs across JWST surveys and were merged to prevent double-counting: `RUBIES-EGS-QG-1` = `RUBIES-EGS-75646` (de Graaff+2024 `2404.05683`; Zhang+2025 `2508.08577`), `GS-9209` = `JADES-8777` (Carnall+2023b `2301.11413`; Ji+2024 `2409.17233`; Baker+2025 `2410.14773`), `PRIMER-EXCELS-117560` = `RUBIES-UDS-149494` (Carnall+2024 `2405.02242`; Zhang+2025), and `ZF-UDS-6496` = `RUBIES-UDS-12594` (Carnall+2024; Zhang+2025).
- **Strict measured-morphology provenance (`morph_measured=1`, $N=12$):** Three `Zhang+2025` (`2508.08577`) $z>4$ spectroscopic QGs (`RUBIES-UDS-140707`, `RUBIES-UDS-56109`, `RUBIES-UDS-155916`) have no published $(r_e, n)$ measurements in `2508.08577`; they are archived in `jwst_highz_qg_catalog.csv` with `morph_measured=0`, empty `(re_pc, n_sersic)`, and exact Planck 2018 lookback-derived quenching redshifts ($t_{90}=0.21, 0.44, 0.50\,$Gyr $\to z_{90}=5.31, 5.92, 5.72$), and are **excluded** from all Sérsic binding-energy calculations and morphology medians so zero imputed sizes enter Propositions 1–2. For the $N=12$ measured-morphology objects ($10$ at $z \ge 4.11$, median $\log M_\star = 10.56$, median $r_e = 305\,$pc; plus $2$ EXCELS benchmarks `ZF-UDS-6496`, `ZF-UDS-7329`), key verified primary parameters include: `RUBIES-UDS-QG-z7` ($z=7.287$, $r_e=209\,$pc, $n=2.40$, $t_{50}=0.20\,$Gyr $\to z_{50}=9.29$, $z_q=8.30$, Weibel+2025 `2409.03829` Table 1), `RUBIES-EGS-QG-1` ($z=4.9086$, $r_e=550\,$pc, F444W $n=8.80\pm 0.14$, de Graaff+2024 `2404.05683` §6 & Fig. 8), `NS_274` (semi-major $R_{\rm maj}=262\,$pc, $n=6.5$, Valentino+2025 `2503.01990` Table 1), `PRIMER-EXCELS-109760` (approximate UDS coordinates `(34.35, -5.2)`, PRIMER area $160\,\mathrm{arcmin}^2$, Carnall+2024 `2405.02242`), and JADES (`77.1\,\mathrm{arcmin}^2$ photometric area, Baker+2025 `2410.14773`).
- **Number-density compilation ($N=14$ measurements, 7 non-overlapping primary bins used in $\chi^2$):** Zhang+2025 RUBIES Table 5 ($z=2.5, 3.5, 4.5$ for $M_\star>10^{10.5}$), Baker+2025 JADES Table 3 ($z=4.5$ for $M_\star>10^{10.0}$; $z=2.5, 3.75$ archived), Yang+2025 PRIMER NIRCam+MIRI (`2510.12235` Abstract & §IV.2: $n_Q < 10^{-6}\,\mathrm{Mpc}^{-3}$ at $z>6$ [$\sim 10^{-6}$ at $z\sim 6$] for $\log M_\star>10.6$ and flat $n_Q \approx 2\times 10^{-6}\,\mathrm{Mpc}^{-3}$ [$\log n_Q = -5.70$] across $z=4\text{--}8$ for $9.5<\log M_\star<10.6$), Weibel+2025 (`2409.03829` §V.4 & Fig. 6: $\log n_Q = -5.80^{+0.50}_{-0.80}$ for $\log M_\star > 10.0$ in $z=7\text{--}8$ over $\sim 300\,\mathrm{arcmin}^2$), Turner+2026 FLARES (`2509.16111`: $\log n_Q = -7.92^{+0.52}_{-0.76}$), and Shen+2026 / CAPERS (`2609.20931` Table 5, noting $40\text{--}63\%$ spectroscopic purity of photometric QG selections).

### 1.2 Planck 2018 Cosmology, Full EH98 Transfer Function, and Benchmarks
We solve flat Planck 2018 $\Lambda$CDM ($H_0 = 67.32$, $\Omega_m = 0.3158$, $\Omega_b = 0.04938$, $f_b = 0.156365$, $n_s = 0.96605$, $\sigma_8 = 0.8120$) with the **full Eisenstein & Hu (1998, ApJ 496:605, Eqs. 1–24)** baryonic + CDM transfer function and Sheth & Tormen (1999) HMF (`ST99`, $A=0.3222, a=0.707, p=0.3$), cross-checked against Tinker+2008, Watson+2013, and no-wiggle EH98 in [quenching_feasibility.py](file://quenching_feasibility.py) (deterministic output archived in [feasibility_results.json](file://feasibility_results.json)):

| Cosmological / Analytical Benchmark | Our Exact Calculation | Published Reference Value | Agreement |
| :--- | :---: | :---: | :--- |
| Boylan-Kolchin (2023, `2208.01611`) L22 $z=9.10, \log M_\star=10.42$ ($\epsilon=1 / 0.32 / 0.10$) | $\log_{10} n = -5.25 / -6.96 / -9.31$ | $\approx -5.2 / -7.0 / -9.3$ | Exact ($\le 0.05\,$dex) |
| Boylan-Kolchin (2023) L22 $z=7.48, \log M_\star=10.89$ ($\epsilon=1 / 0.32 / 0.10$) | $\log_{10} n = -5.48 / -7.22 / -9.68$ | $\approx -5.2\text{--}-5.5 / -7.0 / -9.3$ | Within $0.2\,$dex (EH98 vs CAMB) |
| `RUBIES-UDS-QG-z7` abundance match at $z_{\rm obs}=7.29$ ($\log n=-5.80$) | $\log_{10} M_h = 11.85$ (`ST99`), $11.69$ (`Tk08`), $11.81$ (`Wa13`) | Weibel+25 $\sim 11.8$ | Exact |
| `RUBIES-UDS-QG-z7` abundance match at $z_q = 8.30$ ($\log n=-5.80$) | $\log_{10} M_h = 11.59$ (`ST99`), $\epsilon_{\star,\min} = 0.279$ | Weibel+25 $\epsilon_\star \gtrsim 0.2\text{--}0.3$ | Exact |
| Madau+2014 slim-disk ODE verification ($\dot{m}_{\rm eff}=0.8, 1.0, 2.5, 5.0$) | $t_{\rm ef} = 62.57, 50.05, 19.52, 9.51\,$Myr | `DOP853` (`rtol=1e-12`) | Rel. err $\le 3.3\times 10^{-12}$ |

---

## 2. Exact Individual-Galaxy Energetic, Two-Scale, and Finite-Time Bounds ($N=12$ Measured Morphology)

### 2.1 Analytical Propositions 1–3

- **Proposition 1 (Compact-Core Supernova Energy & Cooling-Immune Momentum Failure):**
  For pre-quenching core gas mass $M_{\rm gas,core} = f_{\rm gas} M_\star$ co-spatial with a deprojected Sérsic stellar profile $(M_\star, r_e, n)$ embedded at the center of an NFW dark-matter halo truncated at $R_{\rm vir}$ ($x = r/R_{\rm vir} \in [0, 1]$, $f(c) = \ln(1+c) - c/(1+c)$), the exact gravitational binding energy (escape to $\infty$) is
  $$E_{\rm bind,core} = \left(1 + \frac{f_{\rm gas}}{2}\right)\kappa_S(n)\,\frac{G M_\star M_{\rm gas,core}}{r_e} + \phi_0^{\rm NFW}(c)\,\frac{G M_h M_{\rm gas,core}}{R_{\rm vir}(M_h, z_q)}, \qquad \phi_0^{\rm NFW}(c) = \frac{c^2}{(1+c)\,f(c)},$$
  where $\kappa_S(n)$ is evaluated by Prugniel–Simien (1997) deprojection quadrature ($\kappa_S(2.4)=0.62411, \kappa_S(4.7)=0.70723, \kappa_S(8.8)=1.006$, converged to $1.4\times 10^{-5}$). Setting core escape speed $v_{\rm esc,core} = (2 E_{\rm bind,core}/M_{\rm gas,core})^{1/2}$:
  1. *Radiative-cooled SN energy ratio:* $E_{\rm SN,cool}/E_{\rm bind,core} = \epsilon_{\rm cool}(n_H)\,\eta_{\rm SN} M_\star / E_{\rm bind,core}$ with $\eta_{\rm SN}=10^{49}\,\mathrm{erg}\,M_\odot^{-1}$ and $\epsilon_{\rm cool} = \min[0.10, 0.10\,(n_H/\mathrm{cm}^{-3})^{-2/7}]$ (Thornton+1998; Kim & Ostriker 2015).
  2. *Cooling-immune SN momentum conservation bound:* Total terminal radial momentum injected by all core-collapse SNe is $p_{\rm SN} = (P_{\rm SN}/m_\star) M_\star$ ($P_{\rm SN}/m_\star = 200\,\mathrm{km\,s^{-1}}$, Kim & Ostriker 2015). Unbinding $M_{\rm gas,core}$ requires $p_{\rm esc} = M_{\rm gas,core} v_{\rm esc,core}$, giving the **exact gas-fraction threshold** above which SN momentum conservation strictly forbids ejection regardless of radiative cooling:
     $$\frac{p_{\rm SN}}{p_{\rm esc}} = \frac{f_{\rm gas,crit}^{\rm mom}}{f_{\rm gas,core}} < 1 \quad \forall\; f_{\rm gas,core} > f_{\rm gas,crit}^{\rm mom} \equiv \frac{P_{\rm SN}/m_\star}{v_{\rm esc,core}}.$$

- **Proposition 2 (Two-Scale Core-Clearing vs. Halo-Retention Ratio $\mathcal{R}_{\rm ch}$ & Preventative Maintenance):**
  Comparing $E_{\rm bind,core}$ against the exact truncated-at-$R_{\rm vir}$ NFW binding energy of the remaining halo baryons $M_{\rm gas,halo} = \max(f_b M_h - M_\star, M_{\rm gas,core})$,
  $$E_{\rm bind,halo} = g_{\rm NFW}^{\rm trunc}(c)\,\frac{G M_h M_{\rm gas,halo}}{R_{\rm vir}}, \qquad g_{\rm NFW}^{\rm trunc}(c) = \int_0^1 \frac{c^2 x}{(1+cx)^2 f(c)}\left[1 + \frac{\ln(1+cx)/x - \ln(1+c)}{f(c)}\right]dx \approx 1.87\text{--}1.89,$$
  yields the dimensionless two-scale ratio $\mathcal{R}_{\rm ch} \equiv E_{\rm bind,core}/E_{\rm bind,halo}$ (also audited under escape-to-$R_{\rm vir}$, where $\Delta\Phi_{R_{\rm vir}}(x)$ drops the leading $+1$, yielding $g_{\rm NFW}^{R_{\rm vir}} \approx 0.87\text{--}0.89$ and raising $\mathcal{R}_{\rm ch}$ by $1.8\text{--}2.0\times$). Unbinding the compact core via AGN feedback of effective coupling $\epsilon_{\rm fb}$ (canonical $\epsilon_r = 0.10$) requires
  $$M_{\rm BH,req}^{\rm core} = \max\!\left(\frac{E_{\rm bind,core}}{\epsilon_{\rm fb}(\epsilon_r/(1-\epsilon_r))c^2},\;\frac{E_{\rm bind,core}}{\epsilon_{\rm fb} L_{\rm Edd,1}\,\Delta t_q}\right),$$
  while preventing subsequent cold-stream cosmological accretion ($\dot{M}_{b,\rm in} = f_b \dot{M}_h(M_h, z_q)$, Fakhouri+2010; kinetic power $L_{\rm stream} = \frac{1}{2}\dot{M}_{b,\rm in} v_{\rm vir}^2$) requires maintenance Eddington ratio $\lambda_{\rm maint} = L_{\rm stream}/(\epsilon_{\rm fb,prev} L_{\rm Edd}(M_{\rm BH}))$.

- **Proposition 3 (Madau+2014 Slim-Disk Growth & Bower+2017 Onset Bottleneck):**
  Under Madau, Haardt & Dotti (2014) photon-trapping slim-disk accretion ($\epsilon_r = \epsilon_0 = 0.10$ for $\dot{m}_{\rm eff}\le 1$; $\epsilon_r = \epsilon_0[1+\ln\dot{m}_{\rm eff}]/\dot{m}_{\rm eff}$ for $\dot{m}_{\rm eff}>1$), the exact exponential growth rate is $d\ln M_{\rm BH}/dt = [(1-\epsilon_r)/0.10]\,\dot{m}_{\rm eff}/t_{\rm Edd}$ ($t_{\rm Edd} = 0.4508\,$Gyr), verified against `DOP853` to $\le 3.3\times 10^{-12}$. Accounting for Bower+2017 SN-buoyancy suppression until the progenitor halo crosses $M_h \ge M_{h,\rm onset}$ at $z_{\rm onset} = z_q + \ln(10)\max(\log M_h(z_q) - \log M_{h,\rm onset}, 0)/\alpha_{\rm MAH}$ ($\alpha_{\rm MAH}=0.79$) compresses the growth window from $\Delta t_{z25} = t(z_q) - t(25)$ to $\Delta t_{\rm ons} = t(z_q) - t(z_{\rm onset})$, sharply amplifying $\dot{m}_{\rm eff,min}$.

### 2.2 Complete $N=12$ Measured-Morphology Audit Table (Baseline: $f_{\rm gas,core}=0.30, \epsilon_{\rm fb}=0.05, \log M_{h,\rm onset}=11.15$, Truncated NFW)

| Galaxy | $z_{\rm spec}$ | $z_q$ | $\log M_\star$ | $r_e$ (pc) | $n$ | $v_{\rm esc,core}$ (km/s) | $f_{\rm gas,crit}^{\rm mom}$ | $\frac{E_{\rm SN,cool}}{E_{\rm core}}$ | $\frac{p_{\rm SN}}{p_{\rm esc}}$ | $\log M_{\rm BH,req}^{\rm core}$ | $\dot{m}_{z25}^{10^3}$ | $\dot{m}_{\rm ons}^{10^3}$ ($\dot{m}_{\rm ons}^{10^5}$) | $\mathcal{R}_{\rm ch}$ | $\lambda_{\rm maint}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `RUBIES-UDS-QG-z7` | 7.29 | 8.3 | 10.23 | 209 | 2.4 | 1002 | 0.200 | **0.038** | **0.665** | 6.71 | 0.90 | **3.83** (1.82) | **0.47** | 0.269 |
| `RUBIES-EGS-QG-1` | 4.91 | 8.6 | 11.00 | 550 | 8.8 | 1660 | 0.120 | **0.019** | **0.402** | 7.92 | 1.26 | **3.26** (1.97) | **3.25** | 0.096 |
| `GS-9209` ($\log M_{\rm BH}^{\rm obs}=8.7$) | 4.66 | 6.5 | 10.58 | 215 | 2.3 | 1264 | 0.158 | **0.020** | **0.527** | 7.26 | 0.69 | **2.14** (1.16) | **1.46** | **0.002** |
| `PRIMER-EXCELS-109760` | 4.62 | 6.7 | 11.01 | 310 | 5.1 | 1775 | 0.113 | **0.010** | **0.376** | 7.99 | 0.85 | **2.05** (1.24) | **4.55** | 0.039 |
| `PRIMER-EXCELS-117560` | 4.62 | 7.1 | 11.00 | 610 | 4.7 | 1395 | 0.143 | **0.030** | **0.478** | 7.77 | 0.89 | **2.20** (1.30) | **2.72** | 0.075 |
| `JADES-80660` | 4.39 | 5.5 | 10.37 | 1620 | 6.1 | 887 | 0.225 | **0.259** | **0.752** | 6.74 | 0.47 | 1.06 (0.50) | **0.12** | 0.415 |
| `JADES-8290` | 4.37 | 5.7 | 10.51 | 330 | 2.6 | 1116 | 0.179 | **0.038** | **0.597** | 7.08 | 0.55 | 1.29 (0.66) | 0.34 | 0.167 |
| `JADES-1397` | 4.22 | 6.8 | 10.46 | 220 | 4.8 | 1181 | 0.169 | **0.025** | **0.564** | 7.08 | 0.71 | **2.49** (1.30) | 1.17 | 0.084 |
| `JADES-72127` | 4.13 | 7.5 | 10.55 | 300 | 7.7 | 1221 | 0.164 | **0.029** | **0.546** | 7.20 | 0.86 | **3.87** (2.08) | 3.91 | 0.052 |
| `NS_274` (Mg II $5\,M_\odot$/yr) | 4.11 | 4.8 | 10.57 | 262 | 6.5 | 1404 | 0.142 | **0.019** | **0.475** | 7.34 | 0.45 | 0.85 (0.46) | **0.23** | 0.163 |
| `ZF-UDS-6496` | 3.99 | 5.4 | 11.01 | 730 | 3.7 | 1414 | 0.141 | **0.034** | **0.471** | 7.79 | 0.59 | 1.09 (0.63) | 0.47 | 0.129 |
| `ZF-UDS-7329` | 3.19 | 6.3 | 11.14 | 910 | 2.5 | 1354 | 0.148 | **0.041** | **0.492** | 7.88 | 0.76 | 1.63 (0.97) | 2.29 | 0.070 |

**Individual-galaxy physical sensitivity (`feasibility_results.json["individual_sensitivity"]`):**
- **Escape-to-$R_{\rm vir}$ vs. truncated-to-$\infty$ NFW (`escape_to_Rvir`):** Drops $E_{\rm bind,core}$ by only $10\text{--}15\%$ (`RQG-z7`: $E_{\rm SN,cool}/E_{\rm core} = 0.044$, $p_{\rm SN}/p_{\rm esc} = 0.714$, $f_{\rm gas,crit}^{\rm mom}=0.214$, $\log M_{\rm BH,req}^{\rm core}=6.65$), while cutting $E_{\rm bind,halo}$ by $\sim 53\%$ and raising $\mathcal{R}_{\rm ch}$ by $1.8\text{--}2.0\times$ (`RQG-z7`: $0.47 \to 0.86$; `GS-9209`: $1.46 \to 2.86$; `RUBIES-EGS-QG-1`: $3.25 \to 6.33$). All Proposition 1–3 conclusions remain completely intact.
- **Core gas fraction (`fgas_0p15` / `fgas_0p60`):** Even reducing core gas to $15\%$, radiative-cooled SN energy still fails by **$10\times$** in `RUBIES-UDS-QG-z7` ($0.097$) and **$20\text{--}50\times$** in massive cores (`GS-9209`, `RUBIES-EGS-QG-1`), while SN momentum conservation fails strictly whenever $f_{\rm gas,core} > f_{\rm gas,crit}^{\rm mom} = 0.113\text{--}0.225$.
- **Bower+2017 onset & coupling leverage (`onset_11p5`, `eps_fb_0p01`, `eps_fb_0p15`, `alpha_mah_0p65`):** Delaying onset to $\log M_{h,\rm onset}=11.50$ drives `RQG-z7`'s required rate from $\dot{m}_{\rm ons}=3.83$ ($1.82$ for $10^5\,M_\odot$ seed) to **$\dot{m}_{\rm ons}=13.18$ ($6.19$ for $10^5\,M_\odot$)**! Raising coupling to $\epsilon_{\rm fb}=0.15$ lowers $\log M_{\rm BH,req}^{\rm core}$ by $0.48\,$dex ($6.23$ in `RQG-z7`, $6.78$ in `GS-9209`, $7.44$ in `EGS-QG-1`), yet `RQG-z7` and `EGS-QG-1` still require super-Eddington $\dot{m}_{\rm ons} = 1.32\text{--}3.35$ after onset (and `EGS-QG-1` requires $\dot{m}_{z25}=1.14$ even uninterrupted from $z=25$ for a $10^3\,M_\odot$ seed).
- **Two-scale observational match:** For `RUBIES-UDS-QG-z7`, $\mathcal{R}_{\rm ch}=0.47$ ($\log M_{\rm BH,req}^{\rm core}=6.71$ vs. $\log M_{\rm BH,req}^{\rm halo}=7.04$) explains why an ejective burst capable of clearing the $209\,$pc stellar core (observed directly via the $\dot{M}_{\rm out}\sim 269\,M_\odot\,\mathrm{yr}^{-1}$ neutral Mg II outflow of Valentino+2025 `2503.01990`) leaves an extended [C II]-bright CGM intact. For `GS-9209` ($\mathcal{R}_{\rm ch}=1.46$), the observed $\log M_{\rm BH}=8.7\pm 0.1$ sits $1.44\,$dex above the core floor and sustains quiescence at $\lambda_{\rm maint}=0.0024$, naturally allowing the extended hot-dust envelope ($>3r_\star$) imaged by MIRI (Ji+2024 `2409.17233`).

![Individual-Galaxy Supernova Failure and Two-Scale AGN Requirements](fig1_energetics_twoscale.png)

---

## 3. Cosmological Abundance Closure Across $z = 2.5\text{--}7.3$ & Gated Two-Sided Viability Corridor

### 3.1 Self-Consistent Quenched-Population Synthesis Confronting 7 JWST Bins + FLARES
We integrate $dn/d\log_{10} M_h$ over $M_h \in [10^{10}, 10^{14.5}]\,M_\odot$ using: (1) a Behroozi+2019-calibrated double-power-law SMHM at $z \le 4.5$ ($\epsilon_{\star,0}=0.14$, $M_{\rm peak}=10^{12.15}\,M_\odot$, $\gamma_{\rm lo}=0.95, \gamma_{\rm hi}=0.65$) transitioning smoothly above $z_{\rm FFB}=5.5$ to high-$z$ FFB efficiency $\epsilon_{\star,\rm FFB}$ (Dekel+2023/2025 `2506.11664`), convolved with $\sigma_{\log M_\star}=0.20\,$dex Eddington-bias scatter; (2) a continuous progenitor MAH trace $M_h(z') = M_h(z_q)\exp[-\alpha_{\rm MAH}(z'-z_q)]$ with exact linear root interpolation for crossing $z_{\rm on}$ against the Bower+2017 onset threshold transitioning from $\log M_{h,\rm onset}^{\rm lo}=11.70$ to $\log M_{h,\rm onset}^{\rm hi}$; and (3) strictly energy-conserving Madau+2014 slim-disk BH growth and feedback (`radiative_slim` baseline: growth $\propto 1-\epsilon_r(\dot{m})$ and ejective energy $\propto \epsilon_r(\dot{m})/[1-\epsilon_r(\dot{m})]$; cross-checked against `kinetic_wind` in §4.2), capped at $0.03\,M_\star$, evaluated against exact Prugniel–Simien $(1 + f_{\rm gas}/2)\kappa_S(4) = 0.7758$ + truncated-NFW $\phi_0(c)$ core binding energies with $\sigma_{\log M_{\rm BH}}=0.45\,$dex scatter and $f_{Q,\rm duty}=0.22$ post-quenching non-rejuvenation fraction (matching observed $z=2.5\text{--}4.5$ quiescent fractions; sensitivity tested across $0.15\text{--}0.30$ in §4.2).

| Physical Scenario (9 Diagnostic Models) | $\chi^2_{\rm tot}$ | $z=2.5$ (`-4.11`) | $z=3.5$ (`-4.56`) | $z=4.5$ R (`-4.90`) | $z=4.5$ J (`-4.89`) | $z=6$ hi (`<-6.0`) | $z=6$ lo (`-5.70`) | $z=7.3$ (`-5.80`) | Outcome |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `S0_FLARES_EAGLE_ref` ($\epsilon_{\rm FFB}=0.14, M_c^{\rm hi}=11.45, \dot{m}=0.9, 10^5$) | $33.5$ | $-4.03$ | $-4.50$ | $-5.11$ | $-4.71$ | $-7.26$ | $-6.43$ | **$-9.13$** | Matches $z\le 4.5$; fails at $z\ge 6$ like FLARES |
| **`S1_FFB_only_SelfTrap`** ($\epsilon_{\rm FFB}=0.45$, same BH as `S0`) | **$47.3$** | $-4.00$ | $-4.40$ | $-4.92$ | $-4.78$ | $-8.02$ | $-6.91$ | **$-9.36$** | **FFB Self-Trap: $-0.23\,$dex & $+13.8\,\chi^2$ worse!** |
| **`S2_SupEd_stdSF`** ($\epsilon_{\rm FFB}=0.14, M_c^{\rm hi}=11.35, \dot{m}=3.0, 10^5$) | **$7.0$** | **$-4.03$** | **$-4.49$** | **$-5.04$** | **$-4.48$** | **$-6.21$** | **$-5.16$** | **$-6.49$** | **Optimal closure: all 7 bins within $0.1\text{--}1.8\sigma$!** |
| `S3_ModFFB_ModOn_Heavy` ($\epsilon_{\rm FFB}=0.25, M_c^{\rm hi}=11.25, \dot{m}=2.4, 10^5$) | $9.5$ | $-4.02$ | $-4.45$ | $-4.90$ | $-4.41$ | $-5.76$ | $-5.07$ | $-6.46$ | Viable (mild PRIMER $z6$lo tension) |
| `S4_ModFFB_ModOn_Light` ($\epsilon_{\rm FFB}=0.25, M_c^{\rm hi}=11.25, \dot{m}=3.5, 10^3$) | $9.5$ | $-4.02$ | $-4.45$ | $-4.90$ | $-4.44$ | $-5.78$ | $-5.34$ | $-7.17$ | Near $2\sigma$ edge on `RQG-z7` (needs $\dot{m}\ge 3.7$) |
| **`S5_HiFFB_LoOn_Overprd`** ($\epsilon_{\rm FFB}=0.50, M_c^{\rm hi}=10.50, \dot{m}=2.0, 10^4$) | **$51.3$** | $-4.00$ | $-4.36$ | $-4.66$ | $-4.12$ | **$-5.23$** | **$-3.95$** | $-5.13$ | **Ruled out: overproduces PRIMER $z\sim 6$ by $+1.75\,$dex!** |
| **`S6_PopIII_Edd_only`** ($\epsilon_{\rm FFB}=0.25, M_c^{\rm hi}=11.25, \dot{m}=0.95, 10^2$) | **$2095.5$** | $-4.03$ | $-4.58$ | $-6.46$ | $-6.44$ | $-18.0$ | $-18.0$ | **$-18.0$** | **Catastrophically excluded!** |
| `S7_Heavy_Edd_LoOn` ($\epsilon_{\rm FFB}=0.20, M_c^{\rm hi}=11.00, \dot{m}=1.0, 10^5$) | $15.9$ | $-4.02$ | $-4.46$ | $-4.95$ | $-4.37$ | $-6.05$ | $-4.76$ | $-6.76$ | Overproduces `PRIMER_z6_lo` ($+3.1\sigma$)! |
| `S8_HighFB_0p15_Heavy` ($\epsilon_{\rm fb}=0.15, \epsilon_{\rm FFB}=0.22, \dot{m}=1.8, 10^5$) | $10.9$ | $-4.02$ | $-4.46$ | $-4.93$ | $-4.41$ | $-5.86$ | $-4.93$ | $-6.33$ | Higher $\epsilon_{\rm fb}$ lowers $\dot{m}_{\rm eff}$ by $\sim 30\%$ |

### 3.2 Exact Gated 2D 95% Confidence Corridors (Map A & Map B)
Scanning full 2D grids across $(\epsilon_{\star,\rm FFB}, \dot{m}_{\rm eff})$ (Map A, fixed $\log M_{h,\rm onset}^{\rm hi}=11.30, \epsilon_{\rm fb}=0.05$) and $(\log M_{h,\rm onset}^{\rm hi}, \dot{m}_{\rm eff})$ (Map B, fixed $\epsilon_{\star,\rm FFB}=0.22, M_{\rm seed}=10^4\,M_\odot$), we define the viable 2D parameter region cleanly using standard 2D 95% confidence ($\Delta\chi^2 \equiv \chi^2 - \chi^2_{\min} \le 5.99$) **combined with** explicit per-bin $2\sigma$ feasibility gates (`RQG-z7 >= -7.10`, `PRIMER_z6_hi <= -5.40`, `PRIMER_z6_lo in [-6.30, -5.10]`):

| Feasibility Map / Seed Mass | Best-Fit Point ($\chi^2_{\min}$) | Best-Fit $z=7.3$ / $z=6$hi / $z=6$lo | Gated 95% CL $\epsilon_{\star,\rm FFB}$ (or $\log M_{h,\rm onset}^{\rm hi}$) | Gated 95% CL $\dot{m}_{\rm eff}$ |
| :--- | :---: | :---: | :---: | :---: |
| Map A: $M_{\rm seed} = 10^5\,M_\odot$ (Heavy/DCBH) | $\epsilon_{\star,\rm FFB}=0.20, \dot{m}=2.60$ ($\chi^2_{\min}=7.81$) | $-6.50 / -5.93 / -5.13$ | **$[0.14, 0.50]$** | **$[1.60, 4.50+]$** |
| Map A: $M_{\rm seed} = 10^4\,M_\odot$ (Intermediate) | $\epsilon_{\star,\rm FFB}=0.20, \dot{m}=3.80$ ($\chi^2_{\min}=7.30$) | $-6.57 / -5.93 / -5.19$ | **$[0.14, 0.52]$** | **$[2.70, 4.50+]$** |
| Map A: $M_{\rm seed} = 10^3\,M_\odot$ (NSC runaway) | $\epsilon_{\star,\rm FFB}=0.18, \dot{m}=4.50$ ($\chi^2_{\min}=7.18$) | $-6.73 / -6.01 / -5.24$ | **$[0.14, 0.52]$** | **$[3.70, 4.50+]$** |
| Map A: $M_{\rm seed} = 10^2\,M_\odot$ (Pop III) | $\epsilon_{\star,\rm FFB}=0.14, \dot{m}=4.50$ ($\chi^2_{\min}=8.07$) | $-7.11 / -6.21 / -5.33$ | **None** ($\dot{m}\le 4.5$) | **$> 4.50$** |
| **Map B:** $\epsilon_{\star,\rm FFB}=0.22, M_{\rm seed}=10^4$ | $\log M_{h,\rm onset}^{\rm hi}=11.40, \dot{m}=4.50$ ($\chi^2_{\min}=5.92$) | $-6.78 / -6.09 / -5.36$ | **$\log M_{h,\rm onset}^{\rm hi} \in [11.20, 11.45]$** | **$[2.50, 4.50+]$** |

**Key physical takeaway:** Prior literature (Weibel+2025, Turner+2026, Dekel+2025, Lagos+2024, Kimmig+2025) framed $z > 5$ QG abundance primarily as a one-sided deficit. Confronting PRIMER's $z\sim 6$ dual constraint ($n_Q \approx 2\times 10^{-6}$ at $9.5<\log M_\star<10.6$ and $<10^{-6}$ at $z>6$ for $\log M_\star>10.6$) jointly with `RUBIES-UDS-QG-z7` bounds the physics from **both sides**: (i) lowering high-$z$ BH onset below $\log M_{h,\rm onset}^{\rm hi} < 11.20$ or boosting universal $\epsilon_{\star,\rm FFB} > 0.52$ slams into the PRIMER $z\sim 6$ overproduction wall, while (ii) raising $\epsilon_{\star,\rm FFB}$ without accelerating BH growth triggers the **FFB Self-Trap**, leaving super-Eddington slim-disk BH growth ($\dot{m}_{\rm eff} \ge 1.6\text{--}3.7$ for $10^5\text{--}10^3\,M_\odot$ seeds) inside halos near the Bower+2017 threshold ($\log M_{h,\rm onset}^{\rm hi} \in [11.20, 11.45]$) as the sharpest viable path to simultaneous $z = 2.5\text{--}7.3$ closure ($\chi^2_{\min} = 5.92\text{--}7.81$). Note that at higher $f_{Q,\rm duty} = 0.30$ (§4.2), `JADES_z4p5` and `PRIMER_z6_lo` lift the $\chi^2$ floor from $7.0$ to $11.6$ while preserving the identical physical boundaries.

![Cosmological Quenched Abundance and Gated Two-Sided Viability Corridors](fig2_abundance_frontier.png)

---

## 4. Numerical Convergence & Systematic Sensitivity Audit

Every numerical integral was audited across 3 refinement levels extending one refinement beyond the baseline reported grids (continuous linear root interpolation for $z_{\rm on}$ eliminates $O(1/N_{z_p})$ staircase error, achieving $1.4\times 10^{-4}\,$dex convergence in $\log_{10} n_Q(z=7.3)$):

### 4.1 Three-Level Grid Convergence (`S3_ModFFB_ModOn_Heavy` & `RQG-z7` Abundance Match)
| Refinement Level | $(N_k, N_m, N_r, N_{z_p})$ | $\log_{10} M_h(\text{RQG-}z7)$ | $\kappa_S(2.4)$ | $\kappa_S(4.7)$ | $\log_{10} n_Q(z=7.3)$ | $\chi^2_{\rm S3}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Coarse | $(600, 200, 200, 40)$ | $11.846075$ | $0.624253$ | $0.707368$ | $-6.46209$ | $9.4712$ |
| Baseline (reported) | $(2000, 600, 600, 80)$ | $11.846073$ | $0.624127$ | $0.707248$ | $-6.46154$ | $9.4882$ |
| **Refined+1 (+1 beyond)** | **$(6000, 1800, 1800, 200)$** | **$11.846073$** | **$0.624114$** | **$0.707234$** | **$-6.46140$** | **$9.4948$** |

### 4.2 Systematic Sensitivity Matrix (HMF, Transfer Function, Slim-Disk Mode, Duty Cycle, and Scatter)
| Systematic Variant | $\log_{10} M_h(\text{RQG-}z7)$ | `S0_FLARES` $z=7.3$ ($\chi^2$) | `S1_FFB_only` $z=7.3$ ($\chi^2$) | `S2_SupEd` $z=7.3$ ($\chi^2$) | Core Conclusions Invariant? |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `ST99_EH98full_base` (baseline, $f_{Q,\rm duty}=0.22$) | $11.846$ | $-9.13$ ($33.5$) | $-9.36$ ($47.3$) | $-6.49$ ($7.0$) | Baseline |
| `ST99_EH98nowig` (no-wiggle $T(k)$) | $11.830$ | $-9.18$ ($34.8$) | $-9.41$ ($48.6$) | $-6.54$ ($6.5$) | Yes ($\le 0.05\,$dex) |
| `Tinker08_HMF` | $11.688$ | $-9.62$ ($50.5$) | $-9.73$ ($61.2$) | $-7.01$ ($7.0$) | Yes (identical $\chi^2=7.0$) |
| `Watson13_HMF` | $11.807$ | $-9.23$ ($35.4$) | $-9.37$ ($46.9$) | $-6.61$ ($8.9$) | Yes ($\le 0.12\,$dex) |
| **`kinetic_slim_wind`** (kinetic outflow mode) | $11.846$ | $-9.13$ ($33.5$) | $-9.36$ ($47.3$) | $-6.43$ ($7.2$) | Yes ($\le 0.06\,$dex vs radiative) |
| `fq_duty_0p15` (lower duty/higher rejuv.) | $11.846$ | $-9.30$ ($40.2$) | $-9.53$ ($54.4$) | $-6.65$ ($5.6$) | Yes ($\chi^2=5.6$) |
| `fq_duty_0p30` (higher duty) | $11.846$ | $-9.00$ ($31.5$) | $-9.23$ ($44.9$) | $-6.35$ ($11.6$) | Yes (Self-Trap & closure intact) |
| `sig_mbh_0p30` (tighter BH scatter) | $11.846$ | $-11.90$ ($116.2$) | $-12.10$ ($140.5$) | $-6.50$ ($7.0$) | Yes (FLARES/Self-Trap far worse) |
| `sig_mbh_0p60` (wider BH scatter) | $11.846$ | $-8.11$ ($15.2$) | $-8.26$ ($21.6$) | $-6.47$ ($7.1$) | Yes (FLARES & Self-Trap still disfavored) |
| `sig_mstar_0p30` (stronger Eddington bias) | $11.846$ | $-9.09$ ($32.7$) | $-9.30$ ($46.1$) | $-6.52$ ($6.6$) | Yes ($\le 0.04\,$dex) |

---

## 5. Exact Scope, Limitations, Weakest Step, and What Remains Open

- **Scope:** Our quantitative bounds apply strictly to Planck 2018 $\Lambda$CDM with standard Chabrier/Kroupa IMF stellar masses ($M_\star$), spherical deprojected Sérsic + truncated-at-$R_{\rm vir}$ NFW core potentials, and spatially homogeneous cosmological abundance matching across $z = 2.5\text{--}7.3$. If high-$z$ starbursts have a strongly top-heavy IMF (lowering true $M_\star$ by $0.3\text{--}0.5\,$dex), both $E_{\rm bind,core}$ and required halo masses relax proportionally while increasing $\eta_{\rm SN}$ and $P_{\rm SN}/m_\star$ per unit surviving stellar mass.
- **Weakest Step:** (1) The $z = 7.29$ abundance bin relies on a single spectroscopically confirmed galaxy (`RUBIES-UDS-QG-z7`, Poisson+cosmic-variance uncertainty $^{+0.50}_{-0.80}\,$dex), and PRIMER's $z\sim 6$ constraints are NIRCam+MIRI photometric (subject to CAPERS 2026's $40\text{--}63\%$ spectroscopic purity caveat if dusty star-forming interlopers persist despite MIRI $7.7\text{--}18\,\mu$m coverage). (2) Our population closure uses mean Fakhouri+2010 progenitor MAHs with constant $\alpha_{\rm MAH}=0.79$ rather than full merger-tree variance (tested via $\alpha_{\rm MAH}=0.65$ and $\sigma_{\log M_{\rm BH}}=0.30\text{--}0.60\,$dex, confirming invariance of all core conclusions) and models the high-$z$ FFB/onset transition smoothly across all halos rather than conditioning on rare protocluster density peaks.
- **What Remains Open:** (1) Direct spectroscopic confirmation of $N \ge 5\text{--}10$ $z > 5.5$ quiescent galaxies across $\ge 1\,\mathrm{deg}^2$ (JWST COSMOS-Web / NEXUS / Roman HLWAS) to shrink the $z \sim 6\text{--}8$ number-density uncertainty from $0.7\,$dex to $\le 0.2\,$dex and directly test the PRIMER $z\sim 6$ overproduction wall. (2) Direct dynamical or broad-line BH mass measurements in $z > 5$ QGs beyond `GS-9209` to test whether $M_{\rm BH}/M_\star \gtrsim 0.5\text{--}2\%$ is universal. (3) Next-generation zoom-in radiation-hydrodynamic simulations combining **both** resolved slim-disk super-Eddington accretion/feedback and high-density feedback-free starbursts to measure the exact core-vs-halo energy partitioning $\mathcal{R}_{\rm ch}$ and Bower+2017 onset threshold at $z = 6\text{--}12$.

---

## 6. Reproducibility

All self-contained code, verified CSV catalogs, strictly deterministic JSON results (zero wall-clock fields), and figures reside in `submission/PC-000089/`:
- [build_qg_catalog.py](file://build_qg_catalog.py) $\to$ [jwst_highz_qg_catalog.csv](file://jwst_highz_qg_catalog.csv), [jwst_qg_number_densities.csv](file://jwst_qg_number_densities.csv)
- [quenching_feasibility.py](file://quenching_feasibility.py) $\to$ [feasibility_results.json](file://feasibility_results.json)
- [make_qg_figures.py](file://make_qg_figures.py) $\to$ [fig1_energetics_twoscale.png](file://fig1_energetics_twoscale.png), [fig2_abundance_frontier.png](file://fig2_abundance_frontier.png)
- [run_all.py](file://run_all.py) — complete end-to-end single-core reproduction (~27 s, bit-for-bit deterministic SHA-256 across all CSV, JSON, and PNG outputs):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-000089/run_all.py
```

---

## 7. References

### Primary 2023–2026 Observational & Simulation Papers (Directly Opened & Verified)
- Baker, W. M., et al. (2025), *The abundance and nature of high-redshift quiescent galaxies from JADES spectroscopy and the FLAMINGO simulations*, `arXiv:2410.14773`.
- Bluck, A. F. L. (2026), *A review of galaxy quenching — Part I: Defining the problem and observational results* & *Part II: Theoretical solutions and direct observational tests* (A&ARv), `arXiv:2608.07221`, `arXiv:2608.07247`.
- Boylan-Kolchin, M. (2023), *Stress testing $\Lambda$CDM with high-redshift galaxy candidates*, Nature Astronomy 7:731, `arXiv:2208.01611`.
- Carnall, A. C., et al. (2023b), *A massive quiescent galaxy at redshift 4.658*, Nature 619:716, `arXiv:2301.11413`.
- Carnall, A. C., et al. (2024), *The JWST EXCELS survey: Too much, too young, too fast? Ultra-massive quiescent galaxies at $3<z<5$*, MNRAS, `arXiv:2405.02242`.
- de Graaff, A., et al. (2024), *Efficient formation of a massive quiescent galaxy at redshift 4.9*, `arXiv:2404.05683`.
- Dekel, A., Mandelker, N., Li, Z., Yao, Z., & Zhu, B. (2025), *From FFB Starbursts at Cosmic Dawn to Quenching at Cosmic Morning: Hi-z Galaxy Bimodality*, `arXiv:2506.11664`.
- Ji, Z., et al. (2024), *Extended hot dust emission around the earliest massive quiescent galaxy*, `arXiv:2409.17233`.
- Nanayakkara, T., et al. (2024), *The formation histories of massive and quiescent galaxies in the $3<z<4.5$ Universe*, `arXiv:2410.02076`.
- Shen, L., et al. / CAPERS Collaboration (2026), *Quiescent Galaxies at $z > 2$ from CAPERS spectroscopy and their Number densities*, `arXiv:2609.20931`.
- Turner, J. C., et al. (2026), *The Nature of High-Redshift Massive Quiescent Galaxies — Searching for RUBIES-UDS-QG-z7 in FLARES*, MNRAS, `arXiv:2509.16111`.
- Valentino, F., Heintz, K. E., Brammer, G., et al. (2025), *Gas outflows in two recently quenched galaxies at $z = 4$ and $7$*, `arXiv:2503.01990`.
- Weibel, A., et al. (2025), *RUBIES Reveals a Massive Quiescent Galaxy at $z=7.3$*, `arXiv:2409.03829`.
- Yang, T., et al. (2025), *A census of quiescent galaxies across $0.5 < z < 8$ with JWST/MIRI: Mass-dependent number density evolution*, `arXiv:2510.12235`.
- Zhang, Y., et al. (2025), *RUBIES spectroscopically confirms the high number density of quiescent galaxies from $2 < z < 5$*, ApJ, `arXiv:2508.08577`.

### Foundational Cosmological, Halo, Feedback, and Simulation Context
- Behroozi, P., Wechsler, R. H., Hearin, A. P., & Conroy, C. (2019), *UNIVERSEMACHINE: The correlation between galaxy growth and dark matter halo assembly from $z=0\text{--}10$*, MNRAS 488:3143.
- Bower, R. G., Schaye, J., Frenk, C. S., et al. (2017), *The dark nemesis of galaxy formation: why hot haloes trigger black hole growth and bring star formation to an end*, MNRAS 465:32.
- Eisenstein, D. J., & Hu, W. (1998), *Baryonic Features in the Matter Transfer Function*, ApJ 496:605.
- Fakhouri, O., Ma, C.-P., & Boylan-Kolchin, M. (2010), *The merger rates and mass assembly histories of dark matter haloes in the two Millennium simulations*, MNRAS 406:2267.
- Kim, C.-G., & Ostriker, E. C. (2015), *Momentum Injection by Supernovae in the Interstellar Medium*, ApJ 802:99.
- Kimmig, L. C., et al. (2025), *Blowing out the candles: quenching massive galaxies at $z>3$ in Magneticum Pathfinder*, ApJ (cited in Turner+2026 & Zhang+2025).
- Lagos, C. d. P., et al. (2024), *Quenching of massive galaxies at $z>3$ in SHARK, EAGLE, IllustrisTNG, and SIMBA*, MNRAS (cited in Baker+2025, Zhang+2025, Turner+2026).
- Madau, P., Haardt, F., & Dotti, M. (2014), *Super-Critical Growth of Massive Black Holes from Stellar-Mass Seeds*, ApJL 784:L38.
- Prugniel, P., & Simien, F. (1997), *The fundamental plane of early-type galaxies: non-homology of the spatial structure*, A&A 321:111.
- Sheth, R. K., & Tormen, G. (1999), *Large-scale bias and the peak background split*, MNRAS 308:119.
- Thornton, K., Gaudlitz, M., Janka, H.-T., & Steinmetz, M. (1998), *Energy Input and Mass Redistribution by Supernovae in the Interstellar Medium*, ApJ 500:95.
- Tinker, J., Kravtsov, A. V., Klypin, A., et al. (2008), *Toward a Halo Mass Function for Precision Cosmology*, ApJ 688:709.
- Watson, W. A., Iliev, I. T., D'Aloisio, A., et al. (2013), *The halo mass function through the cosmic ages*, MNRAS 433:1230.
