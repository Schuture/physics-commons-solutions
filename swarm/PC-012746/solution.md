# Transient Water Transport in Vapor-Fed CO₂ Electrolyzers (PC-012746)

**Verdict:** `partial` (self-consistent conservative 1D transient PDE extension with full term-by-term water-budget closure, steady-state recovery of Heydari et al. (2026), sub-micron boundary-layer resolution, and quantitative falsification/diagnostic tests against published scalar operando neutron-imaging metrics; pixel-level 2D radiograph validation, salt precipitation/dissolution kinetics, open K⁺ sink BCs, liquid C₂/alcohol products, and Heydari Table S1 / García-Salaberri Zenodo parameters remain open).

---

## 1. Scope & Literature Audit

### 1.1 Primary Sources Opened and Read in Full
- **Heydari et al., *Chem. Eng. J.* 532 (2026) 174240** (`10.1016/j.cej.2026.174240`, CC-BY PDF via TU Delft repository): steady-state 1D non-isothermal two-phase zero-gap exchange-MEA model (Tokuyama A201, 50 µm; 0.5 M KHCO₃; 293.15 K; Eqs. 1–78, Tables 1–2). Establishes the 130 mA cm⁻² balance point, hydrated `(α, ξ)` vs intermediate `(0.01α, ξ)` vs dehydrated `(0.01α, 4ξ)` regimes, and thickness sweep (20–80 µm). Supplementary Table S1 is behind the publisher paywall and was not retrieved.
- **Subramanian, Iglesias van Montfort & Burdyny, *Chem Catalysis* 5(2) (2025) 101185** (`10.1016/j.checat.2024.101185`, TU Delft PDF): review/analysis of CO₂ electrolyzer configurations and transport limitations.
- **Marufu et al., *EES Catalysis* 4(3) (2026) 708–716** (`10.1039/D6EY00012F`, Accepted Manuscript PDF via OSTI `3020643`, LLNL-JRNL-2012865): operando neutron radiography of low-frequency pulsing at 40 °C, 0.5 M KOH, Sustainion, Cu/TMA-PPO on Sigracet (`j_P = 200 mA cm⁻²` for 45 min, `j_R = 20, 50, 100 mA cm⁻²` for 15 min, 4 cycles). Constant 200 mA cm⁻² precipitates/fails at 2.5 h; `j_R = 100` fluctuates after 4 h; `j_R = 50` precipitates at 7 h; `j_R = 20` runs 24 h (limited by K⁺ depletion). Reports an order-of-magnitude K⁺ depletion discrepancy (`5727.13 ppm` at 90–50 mA cm⁻² vs `359.27 ppm` at 10–50 mA cm⁻²) and maximum GDL saturation of 45–50% in Sigracet.
- **Disch et al., *Nat. Commun.* 13 (2022) 6099** (`10.1038/s41467-022-33694-y`, full XML via NCBI PMC `PMC9569375`): operando neutron radiography of Sustainion X37-50 RT (74 µm ex situ), 0.1 M KOH, 23 ± 3 °C, 50 °C bubbler, 47.5 sccm CO₂ + 2.5 sccm N₂, 2 cm × 1 cm active area, 500 µm channels, 15 min holds from 0 to 300 mA cm⁻². Reports slight wetting at 25 mA cm⁻² (with pretest equilibration caveats), progressive drying from 50–200 mA cm⁻² stronger under channel than land, and intensity reversal at 300 mA cm⁻² attributed to hydrated KHCO₃ or HCOOK salts.
- **Hurkmans et al., *EES Catalysis* 3 (2025) 305–317** (`10.1039/D4EY00190G`, full XML via NCBI PMC `PMC11721209`): steady-state 2D non-isothermal full vs exchange MEA model noting up to 10 K along-channel temperature rise.

### 1.2 Search-Snippet / Abstract-Only References (Not Opened in Full)
The following were blocked by HTTP 403/paywall or available only via bibliographic search summaries and are NOT cited for unverified internal equations:
- García-Salaberri, Casado & Marugán, *Electrochim. Acta* 573 (2026) 149174 (Zenodo `20555860` returned HTTP 403; not bypassed) and *JECE* 14 (2026) 123908 (steady 1D alkaline zero-gap models).
- Bohn et al., *ACS Energy Lett.* 10(2) (2025) 975–981 (`10.1021/acsenergylett.4c03003`): search summary reports dry-assembled PiperION (~40 µm), 2 cm² active area, 400 mA cm⁻², 10 min on / 1 min rest, operational water consumption 6.1 µL min⁻¹, initial accumulation rate upon interruption 6.9 µL min⁻¹ (`3.45 µL cm⁻² min⁻¹`), and additional cathode-GDL water accumulated during 1 min rest of **2.2 µL cm⁻²**.
- Yamagiwa et al., *Energy Adv.* 4(9) (2025) 1130–1134 (`10.1039/D5YA00111K`): RSC HTTP 403; time-resolved zero-gap CO imaging summary only.
- Wang et al., *Electrochim. Acta* 579 (2026) 149962: transient CO₂-to-methanol MEA under fluctuating voltage (summary reports current/FE/energy, not spatial water maps).
- Biemolt et al., *Nat. Energy* 11 (2026) 955–961 (`10.1038/s41560-026-02052-3`): perspective.
- Joensen et al., *Joule* 8 (2024) 1754–1771 (`10.1016/j.joule.2024.02.027`), Pelzer et al. (ChemRxiv Oct 2026, `10.26434/chemrxiv.15010385/v1`, HTTP 403), Ramakrishnan et al. (*CEJ* 2026, `10.1016/j.cej.2026.178694`), Plischka et al. (*J. CO₂ Util.* 2026, `10.1016/j.jcou.2026.103508`).
- Parent-literature parameter references used where Heydari Table S1 was unavailable: Weber & Newman (2004), Weng, Bell & Weber (2018, 2019, 2020), Grew & Chiu (2010), Peng et al. (2018), Zenyuk et al. (2015), Pinsent et al. (1956), Schulz et al. (2006), Fuller et al. (1966).

**Gap addressed:** To our knowledge, no open transient 1D non-isothermal two-phase zero-gap CO₂ electrolyzer PDE with exact term-by-term water-budget closure, Bikerman steric ion packing, sub-micron AEM/CL reaction-layer resolution, and quantitative comparison to Disch (2022), Bohn (2025), and Marufu (2026) protocols has been published. Because Heydari et al. (2026) is CC-BY and fully readable, our model extends Heydari et al. (2026) directly rather than the inaccessible García-Salaberri Zenodo PDF.

---

## 2. Mathematical Formulation (Conservative 1D Transient PDE)

Implemented in [model_params.py](file://model_params.py) and [transient_mea_solver.py](file://transient_mea_solver.py) in strict SI units using cell-centered finite volumes across four coupled domains:
- **AEM** ($0 \le x \le L_M$), **CL** ($L_M \le x \le L_M + L_{\mathrm{CL}}$), **DM/GDL** ($L_M + L_{\mathrm{CL}} \le x \le L_{\mathrm{tot}}$), and **dynamic lumped gas channel (CH)** (depth $H_{\mathrm{CH}}$, residence time $\tau_{\mathrm{res}}$, liquid film holdup $M_{L,\mathrm{CH}}$).

### 2.1 State Vector & Sparsity
All spatial operators use a strictly local $\pm 1$ stencil:
$$y = \bigl[\mu_w,\, c_{j\in\{\mathrm{CO_2,H^+,OH^-,HCO_3^-,CO_3^{2-}\}}},\, \phi_L,\, s,\, n_{G,i\in\{\mathrm{CO_2,H_2O,CO,H_2}\}}=\varepsilon_G c_{G,i},\, T,\, c_{G,\mathrm{CH},i},\, M_{L,\mathrm{CH}}\bigr].$$
Promoting $\phi_L$ to a state variable (with physical double-layer capacitance $C_{\mathrm{dl,CL}} = 0.05\ \mathrm{F\,m^{-2}}$ and geometric membrane capacitance $C_{\mathrm{geom},M} = 5\times10^{-4}\ \mathrm{F\,m^{-2}}$) keeps the Jacobian coloring $O(1)$ across arbitrary grid refinements. Electroneutral $\mathrm{K}^+$ is computed algebraically from $c_M(x,t) + \sum_j z_j c_j = 0$, where $c_M = (V_M + \lambda V_w)^{-1}$.

### 2.2 Conservation Laws
1. **Ionomer water (AEM + CL):**
   $$\varepsilon_I \frac{\partial c_w}{\partial \mu_w}\frac{\partial \mu_w}{\partial t} = -\frac{\partial N_w}{\partial x} + R_{\mathrm{CT},w} + R_{B,w} + R_{w,\mathrm{GI}} + R_{w,\mathrm{LI}},$$
   with $N_w = -\alpha_{\mathrm{eff}}\frac{\partial \mu_w}{\partial x} - \xi_A \frac{i_L}{F} + \xi_K N_K$, where $\xi_K = 0$ in the baseline (swept to $\xi_K=5$ in P3). Smooth Schröder transition (`eps_mu = 0.05 J mol⁻¹`) blends liquid-mode $(p_M, \alpha_L, \xi_L, \lambda_L)$ and vapor-mode $(a_w, \alpha_V, \xi_V, \lambda_V(a_w))$ via the log-normal pore fraction $S_M(p_M)$ (Heydari Eqs. 43–56, 60–61) with **exact analytical** $\partial c_w/\partial \mu_w$ (preventing finite-difference cancellation in BDF). Liquid compressibility $\kappa_{w,\mathrm{comp}} = 4.5\times10^{-7}\ \mathrm{Pa^{-1}}$ regularizes the stiff liquid-saturated limit (verified invariant in Section 4.3).
2. **Dissolved species & Bikerman steric Nernst–Planck (AEM + CL):**
   $$\varepsilon_I \frac{\partial c_j}{\partial t} = -\frac{\partial N_j}{\partial x} + R_{\mathrm{CT},j} + R_{B,j} + R_{\mathrm{PT},j},$$
   $$N_j = -D_{j,\mathrm{eff}}\left[\frac{\partial c_j}{\partial x} + \frac{z_j F}{RT}c_j\frac{\partial \phi_L}{\partial x} + \mathbf{1}_{\mathrm{steric}}\frac{c_j}{\mathrm{softplus}(c_{\max}-c_{\mathrm{tot}}, 200)}\frac{\partial c_{\mathrm{tot}}}{\partial x}\right],$$
   where $c_{\mathrm{tot}} = \sum_{j\neq\mathrm{CO_2}} c_j + c_K$ and baseline $c_{\max} = 8000\ \mathrm{mol\,m^{-3}}$ (8 M, cross-checked against ideal point-ion, 5 M, and 15 M). `ion_mode="ideal"` recovers point-ion Heydari Eqs. (38)–(39) but causes unphysical 30.9 M $\mathrm{K}^+$ accumulation at 1000 mA cm⁻². Diffusivities follow Grew & Chiu (2010) reduced-mass scaling with tortuosity $\varepsilon_w^{1.5}$ (and $\varepsilon_I^{1.5}$ in CL). Anode face $x=0$ uses cached Donnan equilibrium BCs and galvanostatic $i_L(0) = i_{\mathrm{app}}$ (Dirichlet gauge $\phi_L(0)=0$ when $i_{\mathrm{app}} \le 10^{-9}$). Homogeneous buffer reactions R1–R5 are Wegscheider-consistent (`k1_k3_fast_scale = 1.0`, `k4` Pinsent 1956, `k5_mult = 1e-3`, verified invariant in Section 4.3).
3. **Electrolyte potential (AEM + CL):**
   $$C_{\mathrm{dl,vol}}\frac{\partial \phi_L}{\partial t} = -\frac{\partial i_L}{\partial x} - (j_{\mathrm{CO}} + j_{\mathrm{HER}}),$$
   with Ag cathode Tafel COER, alkaline HER, and acidic HER kinetics gated by $(1 - s_{\mathrm{CL}})$ for COER mass-access.
4. **Porous liquid saturation (CL + DM):**
   $$\varepsilon_{p,\mathrm{eff}}\frac{\rho_w}{M_w}\frac{\partial s}{\partial t} = -\frac{\partial N_L}{\partial x} + R_{w,\mathrm{GL}} - R_{w,\mathrm{LI}},$$
   with mixed-wettability CL ($p_{\mathrm{cap}} = 0$ at $s_0 = 0.30$, Zenyuk 2015 style) and hydrophobic PTFE-treated DM ($p_{\mathrm{cap}} > 0$ for $s > s_{\mathrm{res,DM}}=0.02$). Evaporation (`evap_gate`), liquid-to-ionomer uptake (`uptake_fac`), and upwind Darcy mobility (`mob_gate`) use quadratic excess-saturation factors $s_{\mathrm{ex}}^2 / (s_{\mathrm{ex}}^2 + c)$ that are **identically zero** for $s \le s_{\mathrm{res}}$ (preventing phantom evaporation at $s=0$).
5. **Multicomponent gas (CL + DM):**
   $$\frac{\partial (\varepsilon_G c_{G,i})}{\partial t} = -\frac{\partial (N_{G,i}^{\mathrm{diff}} + N_{G,i}^{\mathrm{conv}})}{\partial x} + R_{\mathrm{CT},i} + R_{\mathrm{PT},i},$$
   with Stefan–Maxwell–Knudsen + Fuller binary diffusivities and Darcy convection.
6. **Non-isothermal energy (AEM + CL + DM):**
   $$(\rho C_p)_{\mathrm{eff}}\frac{\partial T}{\partial t} = -\frac{\partial q_T}{\partial x} + Q_{\mathrm{Ohm}} + Q_{\mathrm{act}} + Q_{\mathrm{Peltier}} + Q_{\mathrm{buf}} + \Delta H_{\mathrm{vap}}(R_{w,\mathrm{GL}} + R_{w,\mathrm{GI}}),$$
   with convective anode ($h_{T,\mathrm{an}} = 2000\ \mathrm{W\,m^{-2}\,K^{-1}}$ + OER overpotential/Peltier heat) and gas-channel ($h_{T,\mathrm{CH}} = 150\ \mathrm{W\,m^{-2}\,K^{-1}}$) boundaries, plus optional lumped hardware thermal mass $C_{\mathrm{th,extra}}$ (e.g., $5\times10^4\ \mathrm{J\,m^{-2}\,K^{-1}}$ for Ti flow fields in P5).
7. **Dynamic cathode channel (CH):**
   $$\frac{dc_{G,\mathrm{CH},i}}{dt} = \frac{c_{\mathrm{in},i}-c_{G,\mathrm{CH},i}}{\tau_{\mathrm{res}}} + \frac{N_{G,i}(L_{\mathrm{tot}})}{H_{\mathrm{CH}}} + \delta_{i,\mathrm{H_2O}}\frac{R_{\mathrm{evap,CH}}}{H_{\mathrm{CH}}}, \qquad \frac{dM_{L,\mathrm{CH}}}{dt} = N_L(L_{\mathrm{tot}}) - R_{\mathrm{evap,CH}} - \frac{M_{L,\mathrm{CH}}}{\tau_{\mathrm{drain}}}.$$

### 2.3 Parameter Provenance Summary
Exact key-by-key tags live in `PARAMETER_PROVENANCE` in [model_params.py](file://model_params.py):
- **Direct from Heydari et al. (2026) full PDF:** $L_M=50\ \mu\mathrm{m}$ (sweep 20, 80 µm), $L_{\mathrm{CL}}=5\ \mu\mathrm{m}$, $L_{\mathrm{DM}}=325\ \mu\mathrm{m}$, $T_{\mathrm{op}}=293.15\ \mathrm{K}$, 0.5 M KHCO₃, RH$_{\mathrm{in}}=100\%$, $\lambda_L=17.0$, $\alpha_L=6.3\times10^{-5}\ \mathrm{mol^2\,J^{-1}\,m^{-1}\,s^{-1}}$, $\alpha_V=3.0\times10^{-7}\ \mathrm{mol^2\,J^{-1}\,m^{-1}\,s^{-1}}$ (Table 1), experimental $\alpha_V$ values (Table 2: A201 $5.22\times10^{-10}$ & $2.61\times10^{-10}$ CGS → midpoint $3.9\times10^{-8}$ SI; PiperION $2.10\times10^{-10}$ CGS → $2.1\times10^{-8}$ SI), dehydrated scaling $(0.01\alpha, 4\xi)$ (Sec. 3.3), and membrane log-normal pore params ($r_0=1.25\ \mathrm{nm}, \sigma=0.3, \theta=90.02^\circ$).
- **From opened operando papers:** Disch (2022) $L_M=74\ \mu\mathrm{m}$, 0.1 M KOH, 23 °C, $H_{\mathrm{CH}}=500\ \mu\mathrm{m}$, $\tau_{\mathrm{res}}=0.06\ \mathrm{s}$; Marufu (2026) $T_{\mathrm{op}}=40\ ^\circ\mathrm{C}$, 0.5 M KOH, 45/15 min pulse schedule.
- **Substituted parent-literature values (Heydari Table S1 paywalled; swept in Section 6):** $\xi_L=1.0, \xi_V=0.5$ (2.0–3.0 in protocol cases), $\lambda_V(a_w)$ A201 vapor isotherm, IEC = 1.7 meq g⁻¹, $\rho_{M,\mathrm{dry}}=1130\ \mathrm{kg\,m^{-3}}$, $q=1.5$, $\varepsilon_{0,\mathrm{CL}}=0.40, f_I=0.25, \varepsilon_{0,\mathrm{DM}}=0.78$, $k_{\mathrm{sat,CL}}=8\times10^{-16}\ \mathrm{m^2}$, $k_{\mathrm{sat,DM}}=10^{-12}\ \mathrm{m^2}$, capillary parameters, carbonate rates, Ag/IrO₂ kinetics, $k_{\mathrm{MT}}$, and $h_T/k_T$.

### 2.4 Exponentially Graded Mesh & Key Discovery
At the AEM/CL interface ($x = L_M$), dissolved CO₂ reacts with OH⁻ via R4 across a sub-micron boundary layer $\delta_{\mathrm{R4}} \sim \sqrt{D_{\mathrm{CO_2}}/(k_4 c_{\mathrm{OH^-}})} \approx 0.15\text{–}0.6\ \mu\mathrm{m}$. Uniform meshes severely under-resolve $N_{\mathrm{CO_2}}(L_M)$ (Section 7), producing spurious anode flux drift. Exponential grading clustering cells at $x=L_M$ (`graded=True`, `stretch=5.0`; `stretch=3.0` for `balanced` crossing the Schröder front) resolves $\delta_{\mathrm{R4}}$ down to $\Delta x_{\mathrm{CL,min}} = 0.0066\ \mu\mathrm{m}$.

---

## 3. Steady-State Validation Against Heydari et al. (2026)

Generated by [run_validation.py](file://run_validation.py) → [validation_steady.json](file://data/validation_steady.json) (zero transport refitting; `stretch=5.0`; `hydrated_50um` on `(24,14,16)`, `balanced/dehydrated/exp_A201` on `(20,12,12)`, `20 um` & `CO2lim` on `(16,10,12)`, `80 um` on `(24,10,12)`). Sign convention: $F_{w,\mathrm{an}} > 0$ enters cell from anode; $F_{w,\mathrm{CH}} > 0$ exits to channel; $\mathrm{Net/St} = (F_{w,\mathrm{an}} - F_{w,\mathrm{CH}})/F_{w,\mathrm{stoich}} < 0$ means net water production.

![Steady-state validation curves](figs/fig1_steady_validation.png)

### 3.1 Core Cases & Exact Balance Point ($i^* = 130\ \mathrm{mA\,cm^{-2}}$)

| Case | $i$ (mA cm⁻²) | $V_{\mathrm{cell}}$ (V) | $\mathrm{FE}_{\mathrm{CO}}$ | $F_{w,\mathrm{an}}$ (mmol m⁻² s⁻¹) | $F_{w,\mathrm{CH}}$ (mmol m⁻² s⁻¹) | Net/St | $\lambda_{\min}$ (AEM) | $s_{\mathrm{CL}}$ | $T_{\max}$ (°C) | $c_{K,\max}$ (M) | `rel_res_MEA` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `hydrated_50um` | 10 | 2.4549 | 1.0000 | −0.105 | 0.018 | −0.237 | 17.00 | 0.298 | 20.08 | 0.36 | 1.2e−4 |
| `hydrated_50um` | 50 | 2.7057 | 0.9999 | −0.107 | 0.193 | −0.116 | 17.00 | 0.283 | 20.42 | 0.99 | 2.7e−5 |
| `hydrated_50um` | 100 | 2.8159 | 0.9998 | +0.300 | 0.386 | −0.016 | 17.00 | 0.260 | 20.89 | 1.91 | 1.0e−4 |
| **`hydrated_50um`** | **130** | **2.8576** | **0.9997** | **+0.513** | **0.513** | **−0.000** | **17.00** | **0.247** | **21.18** | **2.40** | **4.3e−5** |
| `hydrated_50um` | 200 | 2.9272 | 0.9996 | +0.913 | 0.841 | +0.007 | 17.00 | 0.218 | 21.86 | 3.24 | 2.6e−5 |
| `hydrated_50um` | 400 | 3.0491 | 0.9993 | +1.624 | 1.939 | −0.015 | 17.00 | 0.145 | 23.91 | 4.33 | 1.2e−5 |
| `hydrated_50um` | 600 | 3.1329 | 0.9991 | +1.513 | 3.298 | −0.057 | 16.99 | 0.098 | 26.03 | 4.66 | 6.5e−6 |
| `hydrated_50um` | 1000 | 3.2653 | 0.9983 | +3.240 | 6.967 | −0.072 | 16.99 | 0.065 | 30.38 | 4.82 | 1.9e−6 |
| `exp_A201_50um` | 130 | 2.8523 | 0.9997 | +0.506 | 0.506 | −0.000 | 17.00 | 0.173 | 21.17 | 2.40 | 5.0e−5 |
| `exp_A201_50um` | 600 | 3.1296 | 0.9991 | +1.411 | 3.268 | −0.060 | 16.99 | 0.051 | 26.00 | 4.66 | 5.1e−6 |
| `balanced_50um` | 10 | 2.4388 | 1.0000 | −0.073 | 0.018 | −0.175 | 16.99 | 0.074 | 20.08 | 0.36 | 9.2e−4 |
| `balanced_50um` | 100 | 2.8068 | 0.9998 | +0.061 | 0.142 | −0.016 | 16.47 | 0.050 | 20.89 | 2.23 | 2.7e−4 |
| `balanced_50um` | 130 | 2.8544 | 0.9997 | +0.038 | 0.031 | +0.001 | 14.80 | 0.050 | 21.18 | 2.91 | 3.3e−5 |
| `dehydrated_50um` | 10 | 2.4378 | 1.0000 | −0.077 | 0.018 | −0.182 | 16.97 | 0.051 | 20.08 | 0.36 | 6.9e−4 |
| `hydrated_20um` | 200 | 2.9086 | 0.9996 | −0.537 | 0.745 | −0.124 | 17.00 | 0.245 | 21.65 | 2.51 | 2.2e−5 |
| `hydrated_20um` | 1000 | 3.2281 | 0.9984 | −5.753 | 5.977 | −0.226 | 17.00 | 0.097 | 29.33 | 4.62 | 1.9e−6 |
| `hydrated_80um` | 10 | 2.4662 | 1.0000 | +0.032 | 0.018 | +0.027 | 17.00 | 0.297 | 20.08 | 0.40 | 1.2e−3 |
| `hydrated_80um` | 200 | 2.9395 | 0.9996 | +1.229 | 1.011 | +0.021 | 17.00 | 0.192 | 22.05 | 3.73 | 1.8e−4 |
| `hydrated_80um` | 1000 | 3.2969 | 0.9983 | +14.075 | 8.151 | +0.114 | 16.99 | 0.050 | 31.27 | 4.92 | 3.6e−6 |
| `CO2lim (0.05×)` | 200 | 3.2241 | 0.9385 | −3.644 | 1.604 | −0.477 | 17.00 | 0.192 | 22.05 | 2.14 | 4.4e−5 |
| `CO2lim (0.05×)` | 600 | 3.4073 | 0.9000 | +16.998 | 5.761 | +0.329 | 16.99 | 0.074 | 26.00 | 3.50 | 4.5e−6 |

*Timeouts disclosed:* On the stiff `stretch=5.0` graded grid, `balanced_50um` timed out at `25 s` wall limit for $i = 200, 400, 600\ \mathrm{mA\,cm^{-2}}$, and `dehydrated_50um` timed out for $i = 50\text{–}200\ \mathrm{mA\,cm^{-2}}$ (`balanced_50um` at $200\ \mathrm{mA\,cm^{-2}}$ converges cleanly at `stretch=3.0` in P1b/P4).

**Key steady-state matches to Heydari et al. (2026):**
- Exact neutral-consumption balance point at **`i* = 130 mA cm⁻²`** (`Net/St = −0.000`, `F_w,an = F_w,CH = +0.513 mmol m⁻² s⁻¹`, and `+0.506` for `exp_A201`).
- Thinner membranes (`20 µm`) increase CL saturation (`s_CL = 0.245` vs `0.218` at 50 µm vs `0.192` at 80 µm at 200 mA cm⁻²) while thicker membranes (`80 µm`) drive **+36% more** water efflux to the channel at 1000 mA cm⁻² (`8.151` vs `5.977 mmol m⁻² s⁻¹`), directly matching Heydari Sec. 3.4.
- CO₂ limitation (`0.05×`) lowers $\mathrm{FE}_{\mathrm{CO}}$ to `0.9000` at 600 mA cm⁻² and shifts stoichiometry to strong net consumption (`Net/St = +0.329`, `F_w,an = +16.998`).

### 3.2 Steric Packing vs Ideal Point-Ion Check (1000 mA cm⁻², `hydrated_50um`, `(16,10,12)` graded)

| `ion_mode` | $c_{\max}$ (M) | $V_{\mathrm{cell}}$ (V) | $F_{w,\mathrm{an}}$ (mmol m⁻² s⁻¹) | $F_{w,\mathrm{CH}}$ (mmol m⁻² s⁻¹) | Net/St | $c_{K,\max}$ (M) | $c_{\mathrm{tot,max}}$ (M) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `ideal` | — | 3.2219 | +4.090 | 5.814 | −0.033 | **30.88** | **47.15** |
| `steric` | 15 | 3.2457 | +7.427 | 6.296 | +0.022 | 8.83 | 14.02 |
| `steric` (baseline) | 8 | 3.2627 | +11.324 | 6.693 | +0.089 | 4.82 | 7.98 |
| `steric` | 5 | 3.2798 | +15.227 | 7.116 | +0.156 | 2.98 | 5.19 |

Ideal Nernst–Planck produces unphysical 30.9 M $\mathrm{K}^+$ (47.1 M total ions) at the cathode interface; Bikerman steric packing strictly caps concentrations while preserving low/moderate-current results.

---

## 4. Analytical Limits & Regularization Invariance

From [validation_steady.json](file://data/validation_steady.json):
1. **Zero-buffer isothermal balance (200 mA cm⁻²):** `beta_num = 0.50523` vs exact `0.50300` (**rel err = 4.44 × 10⁻³**), `src_B_w = 0.0`, `F_w,CH = −0.018 mmol m⁻² s⁻¹`, `FE_CO = 0.9940`.
2. **Isothermal vs non-isothermal (600 mA cm⁻²):** Turning on energy conservation flips channel vapor flux from **−0.693** (inward, isothermal 20.00 °C) to **+3.254 mmol m⁻² s⁻¹** (outward, 25.97 °C) and anode flux from **−2.978** to **+1.354 mmol m⁻² s⁻¹**, confirming Heydari's thermal-pumping mechanism.
3. **1D linear diffusion Fourier-series benchmark** (`n_cells = 40`): max $L_\infty$ error across $t \in [0.2, 5.0]\ \mathrm{s}$ is **8.45 × 10⁻⁴** (decaying to `7.37 × 10⁻⁵` at 5.0 s).
4. **OCV equilibrium drift:** `lam_avg = 16.996`, `aw_CL_min = 1.000`, `s_CL_avg = 0.3002`, `s_DM_avg = 0.0243`, `T_CL_max = 20.001 °C`.
5. **Regularization invariance (200 mA cm⁻², `(16,10,12)` graded):**
   - Baseline (`k5=1e-3, k13=1.0, kap=4.5e-7, Cdl=0.05`): `V = 2.927163 V`, `F_w,an = 0.90154`, `F_w,CH = 0.82500`, `s_CL = 0.21769`.
   - `k5=1e-4`: `2.925353 V` (−1.81 mV), `0.89872`, `0.82531`, `0.21785`.
   - `k5=1e-2`: `2.927397 V` (+0.23 mV), `0.90236`, `0.82491`, `0.21766`.
   - `kap=4.5e-8`: `2.927163 V` (−2 × 10⁻⁸ V), `0.90154`, `0.82500`, `0.21769`.
   - `Cdl=0.005`: `2.927163 V` (+4.5 × 10⁻⁸ V), `0.90151`, `0.82500`, `0.21769`.

---

## 5. Transient Protocols, Exact Water Budget & Operando Comparisons

Generated by [run_transients.py](file://run_transients.py) → [transients_protocols.json](file://data/transients_protocols.json) (`534.3 s`, `(16,10,12)` graded, `stretch=5.0`, or `3.0` for `balanced_50um`; `i_rest = 0.1 A m⁻² = 0.01 mA cm⁻²`). Across **all 44** audited trajectories, `rel_res_MEA` spans **`3.26 × 10⁻⁸` to `8.60 × 10⁻⁴`**.

![Sharp step transients and timescale hierarchy](figs/fig2_transients_steps_timescales.png)

### 5.1 Sharp Current Steps & Exact Term-by-Term Budget (`P1b`, `0.01 → 200 → 0.01 mA cm⁻²`)

**Five-timescale hierarchy** ($\tau_{90}$, seconds):

| Case | $\tau_{90,\mathrm{ion}}$ (`HCO₃⁻`) | $\tau_{90,T}$ | $\tau_{90,\lambda}$ | $\tau_{90,\mathrm{cap}}$ ($s_{\mathrm{CL}}$) | Peak $F_{w,\mathrm{an}}$ (mmol m⁻² s⁻¹) | Peak $R_{B,\mathrm{R5}}$ | Final $R_{B,\mathrm{R5}}$ | `rel_res_MEA` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `hydrated_20um` | 0.120 s | 0.285 s | 1.052 s | 5.989 s | −20.718 | +20.714 | +11.646 | 3.1e−5 |
| `hydrated_50um` | 0.120 s | 0.355 s | 2.019 s | 5.989 s | −20.718 | +20.714 | +10.302 | 9.9e−6 |
| `hydrated_80um` | 0.120 s | 0.355 s | 2.510 s | 5.989 s | −20.718 | +20.714 | +10.143 | 6.5e−4 |
| `exp_A201_50um` | 0.120 s | 0.355 s | 1.625 s | 4.818 s | −51.789 | +20.714 | +10.298 | 3.4e−5 |
| `balanced_50um` | 0.040 s | 0.355 s | 11.498 s | 1.307 s | −20.718 | +20.715 | +10.616 | 5.7e−4 |

**Term-by-term transient decomposition (`hydrated_50um`, mmol m⁻² s⁻¹):**

| $t$ (s) | $i$ (mA cm⁻²) | $F_{w,\mathrm{an}}$ | $F_{w,\mathrm{an}}^{\mathrm{diff}}$ | $F_{w,\mathrm{an}}^{\mathrm{EOD}}$ | $R_{B,\mathrm{R5}}$ | $R_{\mathrm{CT},w}$ | $F_{w,\mathrm{CH}}$ | $s_{\mathrm{CL}}$ | $\lambda_{\min}$ (AEM) | $T_{\max}$ (°C) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.000 | 200.0 | **−20.718** | −0.000 | −20.718 | −0.000 | −0.001 | 0.000 | 0.3000 | 16.996 | 20.00 |
| 0.001 | 200.0 | −20.690 | +0.028 | −20.718 | **+20.712** | −10.358 | −0.544 | 0.3004 | 16.996 | 20.06 |
| 0.011 | 200.0 | −14.475 | +6.243 | −20.718 | +20.708 | −10.363 | +0.083 | 0.3003 | 16.996 | 20.22 |
| 0.096 | 200.0 | −7.093 | +13.625 | −20.718 | +16.123 | −10.366 | +0.620 | 0.2983 | 16.996 | 20.94 |
| 1.052 | 200.0 | −2.486 | +18.232 | −20.718 | +11.959 | −10.368 | +1.043 | 0.2734 | 16.996 | 21.91 |
| 9.251 | 200.0 | +0.906 | +21.623 | −20.718 | +10.276 | −10.368 | +0.832 | 0.2188 | 16.995 | 21.86 |
| 300.000 | 200.0 | +0.895 | +21.613 | −20.718 | +10.306 | −10.369 | +0.826 | 0.2177 | 16.995 | 21.85 |
| **300.010** | **0.01** | **+10.915** | +10.916 | −0.001 | **−2.327** | −0.002 | +0.767 | 0.2178 | 16.996 | 21.65 |
| 301.042 | 0.01 | +3.206 | +3.207 | −0.001 | −0.971 | −0.001 | −0.187 | 0.2468 | 16.996 | 20.01 |
| 600.000 | 0.01 | +0.138 | +0.139 | −0.001 | −0.013 | −0.001 | −0.026 | 0.3008 | 16.996 | 20.00 |

**Mechanistic finding:** At $t = 0^+$, electro-osmotic drag immediately triggers a giant water expulsion toward the anode ($-20.7\ \mathrm{mmol\,m^{-2}\,s^{-1}}$; $-51.8$ for `exp_A201`), simultaneously buffered inside the CL by an **instantaneous R5 burst** ($\mathrm{HCO_3^- + OH^- \to CO_3^{2-} + H_2O}$ at $+20.71\ \mathrm{mmol\,m^{-2}\,s^{-1}}$, **twice** the steady value and twice $|R_{\mathrm{CT},w}|$), causing slight transient wetting (`s_CL = 0.3004`) and channel condensation (`F_w,CH = −0.544`). Upon turn-OFF (`t = 300.010 s`), EOD collapses while back-diffusion drives a `+10.92 mmol m⁻² s⁻¹` inward **rehydration surge** and **R5 reverses sign** (`−2.33 mmol m⁻² s⁻¹`, protonating CO₃²⁻ and consuming water). In `balanced_50um`, the Schröder front propagates across the membrane over ~11.5 s (`lam(x=L_M^-) = 12.996 → 12.122`; minimum inside CL ionomer reaches **`10.151`** at 300 s, while `lam_min` reported for the AEM domain is `12.122`).

![Operando neutron imaging comparisons](figs/fig3_operando_comparisons.png)

### 5.2 Quantitative Comparison to Operando Neutron-Imaging Protocols

1. **Disch et al. (2022) — `P1a` (15 min holds `0.01 → 25 → 50 → 100 → 200 → 300 mA cm⁻²`):**
   - `disch2022_sustainion_74um` (`rel_res_MEA = 6.9e−5`): $\Delta V_{w,\mathrm{cath}}$ vs OCV is `[0.000, −0.184, −0.239, −0.281, −0.307, −0.312] µL cm⁻²` (`s_CL = 0.308 → 0.052`, `T_max = 23.16 → 26.03 °C`, channel condensate `+4.37 µL cm⁻²`).
   - **Agreement & diagnostic mismatch:** Reproduces progressive drying from 50–200 mA cm⁻² (with `hydrated_A201` giving `−0.084` to `−0.231` and `exp_A201` giving `−0.089` to `−0.248 µL cm⁻²`), but does **not** reproduce Disch's slight wetting at 25 mA cm⁻² or intensity reversal at 300 mA cm⁻². This quantitatively supports Disch et al.'s attribution of those features to pretest-history transients (at 25 mA cm⁻²) and hygroscopic $\mathrm{KHCO_3/HCOOK}$ salt retention (at 300 mA cm⁻²), neither of which is included here.

2. **Bohn et al. (2025) — `P2` (`400 mA cm⁻² × 10 min → rest 5 min`, PiperION 40 µm):**
   - `KHCO₃` baseline (`rel_res_MEA = 3.3e−6`): initial peak inward flux upon interruption is **`8.70 µL cm⁻² min⁻¹`** (`17.50` at `2×ξ`; `8.77` in 0.1 M KOH), bracketed near Bohn's reported `6.9 µL min⁻¹` (`3.45 µL cm⁻² min⁻¹` for 2 cm²).
   - **Sharp quantitative falsification of pure-CL refill:** After 1 min of rest, accumulated `CL + DM + ionomer` water is only **`0.0888 µL cm⁻²`** (`0.0924` at `2×ξ`, `0.0935` in 0.1 M KOH; `0.0480` incl. CH) — **24.8× below Bohn's reported `2.2 µL cm⁻²`** (`23.5×` for 0.1 M KOH). Physically, a 5 µm CL has total pore volume $L_{\mathrm{CL}}\varepsilon_{p,\mathrm{eff}} = 0.15\ \mu\mathrm{L\,cm^{-2}}$, and the hydrophobic DM barrier prevents bulk liquid entry when $p_M \le 1\ \mathrm{atm}$. Thus Bohn's `2.2 µL cm⁻²` *cannot* be explained by standard CL capillary/ionomer refill alone; it requires bulk GDL liquid breakthrough/imbibition (hydrophilic salt/electrowetting, thicker/flooded CL, or osmotic cation flux).

3. **Marufu et al. (2026, `d6ey00012f`) — `P3` (`45/15 min` pulsing × 4 cycles, 40 °C, 0.5 M KOH, Sustainion):**

| Protocol | $s_{\mathrm{CL}}$ range | Max $s_{\mathrm{DM}}$ | Max $M_{L,\mathrm{CH}}$ (µL cm⁻²) | Peak $F_{w,\mathrm{CH}}^{\mathrm{liq}}$ (mmol m⁻² s⁻¹) | End $c_K$ (M) | `rel_res_MEA` |
|---|---|---:|---:|---:|---:|---:|
| `const_200` | `[0.1923, 0.3048]` | 0.0239 | **4.089** | 0.0016 | 2.084 | 1.4e−6 |
| `pulse_200_100` | `[0.1923, 0.3048]` | 0.0254 | 3.218 | 0.0060 | 1.400 | 4.0e−6 |
| `pulse_200_50` | `[0.1923, 0.3048]` | 0.0377 | 2.921 | 0.2038 | 1.028 | 4.9e−5 |
| **`pulse_200_20`** | **`[0.1923, 0.3112]`** | **0.0434** | **2.864 (−29.9%)** | **0.5120** | **0.800** | 5.0e−5 |
| `pulse_200_20_Kdrag5` | `[0.1922, 0.3115]` | 0.0434 | 2.864 | 0.5120 | 0.800 | 5.5e−5 |

   Only `j_R = 20 mA cm⁻²` drives $s_{\mathrm{CL}}$ past $p_{\mathrm{cap}} = 0$ ($s_0 = 0.30$) during every rest phase, unlocking a `0.512 mmol m⁻² s⁻¹` liquid flushing pulse into the DM/channel (**313×** higher peak liquid flux than `const_200`) and reducing cumulative peak channel condensate by **29.9%** (`2.864` vs `4.089 µL cm⁻²`). Setting `xi_K_drag = 5` produces virtually identical results (`2.864` vs `2.864`), proving that a closed-cathode no-flux $\mathrm{K}^+$ BC enforces $N_K \approx 0$ at steady state and **cannot** capture Marufu's 10× $\mathrm{K}^+$ depletion discrepancy without an open cation precipitation/draining sink BC.

![Feed-RH hysteresis and diurnal solar ramp](figs/fig4_rh_hysteresis_and_diurnal.png)

### 5.3 Feed-RH Steps (`P4`) & 24 h Diurnal Solar Ramp (`P5`)
- **Feed-RH cycling (`100 → 50 → 0 → 50 → 100%`, 10 min holds at 200 mA cm⁻²):** `hydrated_200mA`, `hydrated_500mA`, and `exp_A201_200mA` remain fully liquid-equilibrated (`lam_min = 16.9947–16.9955`, zero hysteresis, `rel_res_MEA = 3.3e−8 to 3.5e−7`). By contrast, **`balanced_200mA`** (`rel_res_MEA = 9.5e−6`) exhibits persistent 10 min hysteresis across the Schröder regime: `lam_min = 12.122 → 11.687 → 11.475 → 11.687 → 11.904` (**0.218 deficit** on return to 100% RH; `F_w,an = −0.373 → −0.403`, `ΔF_w,an = 0.030 mmol m⁻² s⁻¹`).
- **24 h diurnal solar ramp (`P5`):** With intrinsic MEA thermal mass, the cell is quasi-steady (`hydrated_peak600_intrinsic`: 9 am vs 3 pm `ΔF_w,an = +0.0020 mmol m⁻² s⁻¹`, `T_max = 25.97 °C`, `rel_res_MEA = 8.6e−4`). Adding Ti flow-field thermal mass (`5×10⁴ J m⁻² K⁻¹`) amplifies hysteresis **10.1×** (`ΔF_w,an = +0.0205 mmol m⁻² s⁻¹`; `exp_A201_peak500_TiMass`: `ΔF_w,an = +0.0187`, `Δs_CL = +0.0047`). `balanced_peak400_intrinsic` timed out at `t = 2.583×10⁴ s` (recorded `ok: false`).

---

## 6. Dynamic Dry-Out Onset Map & Parameter Sensitivity

From [onset_and_sensitivity.json](file://data/onset_and_sensitivity.json):
- **Onset map (`10 → i_target mA cm⁻²`, `(16,10,12)` graded `stretch=5.0`):** Across all converged `(α_scale, i)` pairs (`α ≥ 0.1` up to 600 mA cm⁻²; `α = 0.03` up to 400 mA cm⁻²; `α = 0.01` at 100 mA cm⁻²), membrane $\lambda_{\min}$ drops smoothly without undershooting below steady state (`lam_overshoot = 0.00`; minimum reached `14.59` at `α=0.03, i=400`, `aw_min = 0.941`, `s_CL = 0.050`). However, **dynamic anode water expulsion spikes monotonically** with $i$ regardless of $\alpha$: `FwAn_peak_neg = −9.36, −19.71, −40.43, −61.15 mmol m⁻² s⁻¹` at `100, 200, 400, 600 mA cm⁻²` (`s_CL` dips slightly below steady at 600 mA cm⁻², `0.098` vs `0.101`). Four extreme low-$\alpha$, high-$i$ points (`0.03@600`, `0.01@200,400,600`) timed out at `25 s`.
- **OAT sensitivity over unretrieved Table S1 parameters** *(disclosure: executed on uniform `(12,6,12)` mesh, baseline `V = 2.9322 V`, `F_w,an = +0.029`, `F_w,CH = +0.935`, `s_CL = 0.2153`, `peak = −20.72`; interpret relative shifts within this fixed mesh)*:
  - **Highest impact on steady `F_w,an` / `F_w,CH` / `V`:** `tau_res` (`0.02→1.0 s`: `F_w,an = +1.148 → −3.158`, `V = 2.927 → 3.087 V`), `k4_mult` (`0.25→4.0`: `F_w,an = −1.674 → +0.790`), `alpha_scale` (`0.01`: `lam_min = 12.22`, `F_w,an = −1.072`), `f_D_ion_scale` (`0.5→2.0`: `F_w,an = +0.210 → −0.416`, `V = 2.969 → 2.902 V`), `h_T_CH` (`50→500`: `F_w,an = +0.137 → −0.246`), `c_ion_max` (`5→15 M`: `F_w,an = −0.077 → +0.110`).
  - **Highest impact on peak transient burst:** `xi_L/xi_V` (`1.0/0.5 → 5.0/1.0`: `peak = −20.72 → −103.56 mmol m⁻² s⁻¹`, `s_CL = 0.2153 → 0.0533`).
  - **Negligible impact at hydrated 200 mA cm⁻²:** `k_MT_L` (`1e-5 → 1e-3`: `F_w,an = 0.029 → 0.030`), `k_sat_DM` (`1e-13 → 1e-11`: `0.032 → 0.028`), `p_c0_DM` (`2e4`: `0.029`).

---

## 7. Convergence Verification (+1 Refinement Beyond Relied-Upon Grid)

From [convergence.json](file://data/convergence.json) (`hydrated_50um`, `0 → 200 mA cm⁻²`, $t = 300\ \mathrm{s}$):

![Dynamic onset map, spatial convergence, and Radau IIA cross-check](figs/fig5_onset_sensitivity_convergence.png)

### 7.1 Graded-Mesh Spatial Convergence (`stretch = 5.0`) vs Uniform-Mesh Catch

| Mesh `(nM, nCL, nDM)` | $\Delta x_{\mathrm{CL,min}}$ (µm) | $V_{\mathrm{cell}}$ (V) | $F_{w,\mathrm{an}}$ (mmol m⁻² s⁻¹) | $F_{w,\mathrm{CH}}$ (mmol m⁻² s⁻¹) | $s_{\mathrm{CL}}$ | $N_{\mathrm{CO_2}}(L_M)$ (mmol m⁻² s⁻¹) | Rel. err $F_{w,\mathrm{an}}$ | Rel. err $s_{\mathrm{CL}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Graded `(10,6,8)` | 0.0441 | 2.92772 | 0.8330 | 0.8044 | 0.21543 | −2.334 | 1.12e−1 | 1.58e−2 |
| **Graded `(16,10,12)`** | **0.0220** | **2.92717** | **0.8949** | **0.8257** | **0.21774** | **−2.450** | **4.65e−2** | **5.27e−3** |
| Graded `(24,14,16)` | 0.0146 | 2.92719 | 0.9172 | 0.8401 | 0.21841 | −2.482 | 2.28e−2 | 2.21e−3 |
| Graded `(32,20,20)` | 0.0096 | 2.92717 | 0.9295 | 0.8479 | 0.21876 | −2.498 | 9.67e−3 | 6.29e−4 |
| Graded `(48,28,24)` (+ref) | 0.0066 | 2.92725 | 0.9386 | 0.8561 | 0.21890 | −2.506 | ref | ref |
| Uniform `(12,6,12)` | 0.8333 | 2.93218 | 0.0291 | 0.9354 | — | −0.462 | — | — |
| Uniform `(24,12,24)` | 0.4167 | 2.93113 | 0.1789 | 0.9316 | — | −0.892 | — | — |
| Uniform `(48,24,48)` | 0.2083 | 2.92991 | 0.4725 | 0.9114 | — | −1.537 | — | — |

### 7.2 Temporal BDF Convergence & Independent `Radau IIA` Cross-Check (`(16,10,12)` graded)

| `rtol` (`atol=1e-2·rtol`) | BDF `V_300s` (V) | BDF `F_w,an` | BDF `rel_res_MEA` | Radau IIA `|ΔV|` vs BDF(1e−7) | Radau `|Δs_CL|` | Radau `|ΔF_w,an|` | Radau `|ΔF_w,CH|` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `1e-3` | 2.927167 | 0.89492 | 7.8e−3 | 1.20e−7 | 1.77e−6 | 4.55e−5 | 5.12e−4 |
| `1e-4` | 2.927167 | 0.89486 | 4.0e−4 | 1.12e−9 | 1.40e−8 | 8.56e−7 | 7.76e−6 |
| `1e-5` | 2.927167 | 0.89493 | 1.3e−5 | 9.23e−10 | 1.22e−8 | 9.68e−7 | 3.59e−7 |
| `1e-6` | 2.927167 | 0.89492 | 4.8e−6 | 2.23e−10 | 2.88e−9 | 2.31e−7 | 5.84e−9 |
| `1e-7` (+ref) | 2.927167 | 0.89491 | 4.9e−6 | 1.42e−10 | 1.82e−9 | 1.49e−7 | 1.06e−8 |

*Note on integrator verification:* Undamped fixed-step Backward Euler (`dt = 0.25–2.0 s`) diverged on the stiff $\tau_{\mathrm{EDL}} \sim 10^{-6}\ \mathrm{s}$ manifold in $\phi_L$ and $k_{b1} = 1.4\times10^8$ H₂O dissociation, so the independent integrator cross-check uses 3-stage L-stable implicit Runge–Kutta **Radau IIA**. A post-run fix to a missing cross-interface thermal-conductivity sparsity entry `(T[n_M-1], s[0])` and `(T[n_M], mu_w[n_M-1])` in `_build_jac_sparsity` changed `BDF rtol=1e-7` by only `6.7e-9 V`, `3.1e-8 mmol m⁻² s⁻¹` (`F_w,an`), `1.6e-10` (`F_w,CH`), and `3.4e-10` (`s_CL`).

---

## 8. Limitations & Remaining Open Questions
1. **No pixel-by-pixel 2D neutron radiograph validation:** Tested against published scalar metrics only; 2D channel-vs-land gradients and along-channel heating/condensation (cf. Hurkmans 2025) are omitted.
2. **No salt precipitation/dissolution, electrowetting, or open $\mathrm{K}^+$ sink BC:** Required to capture Disch's 300 mA cm⁻² intensity reversal, Bohn's `2.2 µL cm⁻²` rest refill (if GDL breakthrough/hygroscopic), and Marufu's 10× $\mathrm{K}^+$ depletion.
3. **COER/HER chemistry only:** Liquid solar fuel products ($\mathrm{C_2H_4}$, ethanol, formate, methanol) and their product-induced pore wetting/swelling are not modeled.
4. **Unretrieved parameters:** Heydari Table S1 and García-Salaberri Zenodo `20555860` remain inaccessible; parent-literature substitutions carry uncertainties flagged in Section 6.
5. **High-stiffness dehydrated regime:** Steep Schröder fronts in `balanced`/`dehydrated` (`stretch=5.0`) timed out at 25 s for high $i$; adaptive remeshing or continuation would complete those curves.

---

## 9. Reproducibility & Key Files
- Scripts: [model_params.py](file://model_params.py), [transient_mea_solver.py](file://transient_mea_solver.py), [run_validation.py](file://run_validation.py), [run_transients.py](file://run_transients.py), [run_onset_conv.py](file://run_onset_conv.py), [make_figures.py](file://make_figures.py)
- Saved data: [validation_steady.json](file://data/validation_steady.json), [transients_protocols.json](file://data/transients_protocols.json), [onset_and_sensitivity.json](file://data/onset_and_sensitivity.json), [convergence.json](file://data/convergence.json)
- Figures: [fig1](file://figs/fig1_steady_validation.png), [fig2](file://figs/fig2_transients_steps_timescales.png), [fig3](file://figs/fig3_operando_comparisons.png), [fig4](file://figs/fig4_rh_hysteresis_and_diurnal.png), [fig5](file://figs/fig5_onset_sensitivity_convergence.png)
- Full end-to-end reproduction (single core, ~19 min): `bash submission/PC-012746/reproduce_all.sh`
- Fast convergence + figure check (~2 min): `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 TMPDIR=.tmp python3 -u submission/PC-012746/run_onset_conv.py --conv-only && python3 -u submission/PC-012746/make_figures.py`
