# PC-001261: Temperature Dependence of Mantle Heat Loss and the Thermal Catastrophe

## Main Result (Claim & Scope)

On a single common Earth energy budget ($C_m = 6.35\times 10^{27}\text{ J K}^{-1}$, 4-isotope BSE decay mix with $Q_R(4.5\text{ Ga})/Q_R(0\text{ Ga})=4.679$, $\tau_R=2.916\text{ Gyr}$, modern anchor $T_{p,0}=1623\text{ K}$, $T_s=288\text{ K}$, $Q_{\mathrm{conv},0}\in[35,41]\text{ TW}$, $Ur_{\mathrm{conv}}\in[0.20,0.42]$), comparing nine candidate physical controls on convective heat loss $Q_{\mathrm{conv}}(T_p, \text{state})$ yields four concrete conclusions (and clarifies **why petrological $T_p(t)$ + modern $(Q_0, Ur_{\mathrm{conv}})$ alone cannot uniquely single out one mechanism**):

1. **Exact catastrophe threshold & distinction between $\beta_{Ra}$ and $\beta_{\mathrm{eff}}$:**
   Defining the effective temperature exponent $\beta_{\mathrm{eff}}(T_p) \equiv \partial \ln Q_{\mathrm{conv}} / \partial \ln(T_p - T_s)$ (distinct from the Nusselt–Rayleigh exponent $\beta_{Ra}$ in $Nu \propto Ra^{\beta_{Ra}}$), classical Arrhenius temperature-dependent viscosity ($\beta_{Ra}=1/3, E_a=300\text{ kJ mol}^{-1}$) has $\beta_{\mathrm{eff}}(T_{p,0}) = +7.43$, whereas reducing $\beta_{Ra}$ to Christensen's (1985) $0.10$ at the same $E_a$ gives $\beta_{\mathrm{eff}}(T_{p,0}) = +2.93$. For power-law `M0` ($Q \propto \Delta T^{\beta_{\mathrm{eff}}}$), avoiding $T_p(2.5\text{ Ga}) > 2030\text{ K}$ / $T_p(3.5\text{ Ga}) > 2150\text{ K}$ / $T_p(4.0\text{ Ga}) > 2200\text{ K}$ at $Ur_{\mathrm{conv}}=0.30$ requires:
   $$\beta_{\mathrm{eff}} \le \beta_{\mathrm{crit}} = \begin{cases} +1.76 / +1.42 / +1.36 & (Q_{c,0}=0\text{ TW}), \\ +2.85 / +2.31 / +2.20 & (Q_{c,0}=5\text{ TW}), \\ +3.61 / +3.31 / +3.14 & (Q_{c,0}=10\text{ TW}), \\ +4.55 / +4.55 / +4.47 & (Q_{c,0}=15\text{ TW}), \end{cases}$$
   falling to $+0.46 / +0.23 / +0.19$ at $Ur_{\mathrm{conv}}=0.15, Q_{c,0}=0\text{ TW}$. Because `solve_beta_crit` enforces *both* $T_p(\text{age})\le T_{\mathrm{limit}}$ and non-divergence ($T_p<6000\text{ K}$) over the full $0\text{--}4.5\text{ Ga}$ window, `qc10_T2p5_2030 = +3.61` and `qc15_T2p5_2030 = +4.55` sit on the **pre-4.5 Ga divergence cliff** (where $T_p(2.5\text{ Ga})$ is still $1956\text{ K}$ and $1834\text{ K}$, respectively, while runaway hits $6000\text{ K}$ before $4.5\text{ Ga}$ — which is also why `qc15_T2p5_2030` and `qc15_T3p5_2150` coincide at $+4.55$).

2. **Prior-survival ranking ("without fine-tuning", $N=2000$ wide priors per mechanism) against the H10 petrological envelope** ($T_p(1.5\text{ Ga})\in[1670,1880]\text{ K}$, $T_p(2.5\text{ Ga})\in[1770,2030]\text{ K}$, $T_p(3.5\text{ Ga})\in[1750,2150]\text{ K}$):
   - **Fail without fine-tuning ($\le 2.5\%$ survival):** continental blanketing + Arrhenius (`M7_continents_M1`: **0.0%**, worse than `M1` because smaller early continental area increases heat loss), high core heat flux + Arrhenius (`M6_highQc_M1`, $Q_{c,0}\in[12,22]\text{ TW}$: **1.8%**; H10 survivors span $Q_{c,0}\in[12.29,19.90]\text{ TW}$, and at nominal $E_a=300\text{ kJ mol}^{-1}$ `M6_highQc_15TW` diverges while `M6_highQc_20TW` passes `S25`), Arrhenius viscosity alone (`M1_arrhenius`, $E_a\in[150,450]$, $\beta_{Ra}\in[0.25,1/3]$: **1.9%**; H10 survivors have $\beta_{\mathrm{eff}}\in[3.58,5.34]$, $Ur\in[0.276,0.419]$, $Q_c\in[6.56,11.95]\text{ TW}$, while nominal `M1_Ea150` at $(Ur,Q_c)=(0.30,7\text{ TW})$ still diverges), and delayed stagnant-to-mobile lid transition + Arrhenius (`M8_stag_mob_M1`, $t_{\mathrm{onset}}\in[2,4]\text{ Ga}$: **2.5%**, confirming Bonnet Gibet & Tosi 2026).
   - **Over-damped with evolving $T_l$ (4.8% H10, 100.0% non-catastrophic, 0.8% S25):** grain-damage with $T_l=(T_p+T_s)/2$ (`M4_grain_damage`, corrected Foley & Bercovici 2014 Eq. 4 & 54 including $D\propto \mu_m$): because the net mantle viscosity exponent cancels to $-(|\beta_{Ra}|-\beta_\mu-|\beta_D|)=-0.097 / -0.100 / +0.004$ for $(m,p)=(2,4)/(3,4)/(3,5)$, grain-growth healing $h_l\propto e^{-E_h/RT_l}$ over-damps cooling at nominal $E_h=500\text{ kJ mol}^{-1}$ ($\beta_{\mathrm{eff}}=-3.87/-11.10/-12.45$, too flat/cool for H10). Lower healing ($E_h=350\text{ kJ mol}^{-1}$, `m2p4`) yields $\beta_{\mathrm{eff}}=+0.29$ and passes H10 (`T_2.5=1800 K`, `T_3.5=1801 K`).
   - **Marginal (13.2%):** constant-regassing deep water cycling (`M5a_water_const`, quasi-steady melting-depth dehydration only), which lowers $\beta_{\mathrm{eff}}(T_{p,0})$ from $+7.43$ to $+3.65$ at nominal $E_a=300, r_w=1.5$ — still above $\beta_{\mathrm{crit}}$ and diverging before 3.5 Ga ($T_{2.5}=2487\text{ K}$).
   - **Succeed broadly without fine-tuning (22–43% survival):** four physically distinct lithospheric/volatile controls all suppress $\beta_{\mathrm{eff}}$ into the viable band:
     - `M4_gd_fixTl` (corrected Foley & Bercovici 2014 Eq. 4 & 54 with **fixed** brittle–ductile shear-zone temperature $T_l=(T_{p,0}+T_s)/2=955.5\text{ K}$): **43.0%** (`57.6%` non-catastrophic; $\beta_{\mathrm{eff}} = 1.56\ [1.54, 3.54]$).
     - `M2_yield` (weak yield-stress / plate-boundary exponent $\beta_y\in[0.05,0.20]$): **38.3%** ($\beta_{\mathrm{eff}} = 2.64\ [2.04, 3.38]$).
     - `M5b_water_var` (temperature-dependent regassing efficiency, exact $E_a^{\mathrm{eff}} = E_a - r_w R A_{\mathrm{regas}}$): **30.2%** (**87.0%** non-catastrophic; $\beta_{\mathrm{eff}} = 0.30\ [-1.44, 1.74]$; requires $W(3.5\text{ Ga})/W_0 = 0.12\ [0.05, 0.23]$, i.e. 4–20× drier Archean mantle — matching Thames & Foley 2026's reported 1–2 orders of magnitude).
     - `M3_dehyd_bend` (Korenaga melt-dehydration stiffening + beam bending, $\chi_b\in[0.25,0.95]$): **22.1%** (**100.0%** non-catastrophic; $\beta_{\mathrm{eff}} = 2.51\ [-0.09, 4.23]$; note nominal $\chi_b=0.85$ gives $\beta_{\mathrm{eff}}=-4.18$ and cools *too slowly* for H10).

3. **Flat Proterozoic envelope (`S25`: $<50\text{ K}$ change since 1.5 Ga, Sudholz & Copley 2025) cannot be met by heat-flow scaling alone:**
   Across the 10 non-high-$Q_c$ mechanisms, `S25` survival (evaluated using the slightly looser MC box $T_p(1.5\text{ Ga})\in[1573,1690]\text{ K}$, $T_p(2.5\text{ Ga})\in[1650,1850]\text{ K}$, $T_p(3.5\text{ Ga})\in[1650,2050]\text{ K}$) is **0.0%**, except for extreme negative-$\beta_{\mathrm{eff}}$ tails in `M3_dehyd_bend` (**0.05%**, $n=1/2000$ at $\beta_{\mathrm{eff}}=-11.86$) and `M4_grain_damage` avg-$T_l$ (**0.8%**, $n=16/2000$ at $\beta_{\mathrm{eff}}=-12.81\ [-14.75,-9.32]$), plus high-$Q_c$ `M6_highQc_M1` (**1.8%**). Because the instantaneous modern energy balance mandates $\dot{T}_p(0) = -(Q_{\mathrm{conv},0} - Q_{R,0} - Q_{c,0})/C_m = -97.41\text{ K Gyr}^{-1}$ at $(Q_0, Ur, Q_c)=(38\text{ TW}, 0.30, 7\text{ TW})$ **independently of $\beta_{\mathrm{eff}}$**, linear cooling alone is $146.11\text{ K}$ over 1.5 Gyr; matching $\le 50\text{ K}$ cooling in 1.5 Gyr requires $Ur_{\mathrm{eff}} = (Q_{R,0}+Q_{c,0})/Q_0 \ge 0.8235$.

4. **Non-uniqueness & degeneracy-breaking observables:**
   Because `M2_yield`, `M3_dehyd_bend`, `M4_gd_fixTl` (and low-$E_h$ `M4_grain_damage`), and `M5b_water_var` overlap broadly in $T_p(t)$ and $\beta_{\mathrm{eff}}$, modern $(Q_0, Ur_{\mathrm{conv}})$ + petrological $T_p(t)$ **cannot uniquely identify the controlling mechanism** (making this a genuine `partial` answer to the open question of which physical mechanism actually operated on Earth). However, **two independent geological observables help break the degeneracy** among H10 survivors:
   - **Implied Archean plate speed ratio $v(3.5\text{ Ga})/v_0$** (inferred from $Q\propto \Delta T\sqrt{v}$, NOT solved from an independent plate-mantle force balance): `M3_dehyd_bend` and `M4_grain_damage` (`avg T_l`) predict **slower** Archean plates (`0.65 [0.50, 0.83]` and `0.69 [0.52, 0.88]`), `M2_yield` and `M4_gd_fixTl` predict **faster** plates (`1.95 [1.39, 2.96]` and `1.44 [1.14, 3.32]`), `M5b_water_var` bridges unity (`1.11 [0.69, 1.96]`), and `M8_stag_mob_M1` forms a disjoint low-velocity island (`0.23 [0.08, 0.68]` at $\beta_{\mathrm{eff}}\approx 4.8$).
   - **Archean mantle hydration ratio $W(3.5\text{ Ga})/W_0$:** `M5b_water_var` uniquely requires 4–20× Archean drying (`0.12 [0.05, 0.23]`) followed by Proterozoic rehydration (vs modest `0.34 [0.27, 0.44]` for `M5a`).

**Exact scope:** 1D globally averaged mantle energy balance comparing idealized published scaling laws on a common footing; does NOT resolve 2D/3D plate-mantle force balance, self-consistent core cooling feedback, or real-Earth water/crustal-thickness likelihoods. Because four distinct mechanisms survive wide priors with overlapping $T_p(t)$, **this does not uniquely select a single mechanism operating on Earth** — hence verdict **`partial`**.

---

## 1. Prior Literature & Access Status

- **Opened full-text PDFs:**
  - **Driscoll & Davies (2023)**, *JGR Solid Earth* 128(1), e2022JB025355 (White Rose deposit 2022): reviews thermal catastrophe, Davies (1980), Christensen (1985) ($\beta=0.1$ vs $1/3$), and Driscoll & Bercovici (2014).
  - **Bonnet Gibet & Tosi (2026)**, `arXiv:2603.25232v3`: Bayesian core–mantle inversion with delayed stagnant-to-mobile lid transition; quotes Herzberg et al. (2010) ($1625\pm 25\text{ K}$ today, $\sim 1955\text{ K}$ at 2.5 Ga) and Jaupart et al. (2015) ($46\pm 3\text{ TW}$ total); finds T-dependent viscosity alone still overshoots 2.5 Ga by 350–1150 K.
  - **Foley & Bercovici (2014)**, `arXiv:1410.7652` (*GJI* 199, 580–603): derives transitional plate-tectonic grain-damage scaling Eq. (54)–(60) and Table 1 constants for $(m,p)\in\{(2,4),(3,4),(3,5)\}$; notes explicitly (p. 71) that a full thermal evolution using these scalings was left as future work.
- **Search-summary / abstract-only (NOT opened full-text):**
  - **Thames & Foley (2026)**, *JGR Solid Earth* 131(9), e2025JB033701 (`doi:10.1029/2025JB033701`; ESSOAr returned HTTP 403, skipped): variable regassing efficiency yields mantle water varying inversely with $T$ by 1–2 orders of magnitude and constrains total Earth water to 1.25–1.7 ocean masses.
  - **Herzberg, Condie & Korenaga (2010)**, *EPSL* (abstract/search summary + cited in Bonnet Gibet & Tosi 2026).
  - **Sudholz & Copley (2025)**, *GRL* (abstract/search summary: cratonic xenolith roots suggest $<50^\circ\text{C}$ $T_p$ change since Mesoproterozoic).
  - **Ganne & Feng (2017)**, *G-Cubed* 18(3), 872–888; **Crowley, Gérault & O'Connell (2011)**, *EPSL*; **Korenaga (2008)**, *Rev. Geophys.* 46, RG2007; **Christensen (1985)**, *JGR* 90, 2995–3007 (via Driscoll & Davies 2023); **Conrad & Hager (1999)**, *GRL* 26, 3041–3044.

---

## 2. Unified Formulation & Validation

Implemented in [mantle_thermal_models.py](file://mantle_thermal_models.py) and [extra_checks.py](file://extra_checks.py).

- Common energy balance: $C_m \dot{T}_p = Q_R(t) + Q_c(t) - Q_{\mathrm{conv}}(T_p, \text{state})$, $Q_c(t) = Q_{c,0}\exp[-(t-4.5\text{ Gyr})/5\text{ Gyr}]$, every law normalized so $Q_{\mathrm{conv}}(T_{p,0}) = Q_{\mathrm{conv},0}$.
- Exact analytical check for `M5b`: quasi-steady equilibrium of $F_{\mathrm{deg}} \propto v_{\mathrm{rel}} h_m(T_p) W$ and $F_{\mathrm{reg}} \propto v_{\mathrm{rel}} \exp[A_{\mathrm{regas}}(1/T_p - 1/T_{p,0})]$ yields $W_{\mathrm{eq}}(T_p)/W_0 = [h_{m0}/h_m(T_p)]\exp[A_{\mathrm{regas}}(1/T_p - 1/T_{p,0})]$, reducing the Arrhenius viscosity activation energy **exactly** to $E_a^{\mathrm{eff}} = E_a - r_w R A_{\mathrm{regas}}$ (plus dehydration-depth stiffening). Note: backward integration of the full dissipative 2-ODE $(T_p, W_m)$ system is mathematically unstable ($+\tau_w^{-1}$ eigenvalue); therefore `M5a/M5b` use exact QSS backward integration validated against **stable forward-in-time 2-ODE runs** (Section 3).
- Exact `M4` formula from Foley & Bercovici (2014) Eq. (4), (54)–(60), Table 1: because $D = f\mu_m\kappa/(\gamma A_0 d^2) \propto \mu_m$, $H h'_l \propto h_l$, $\mu'_l = \mu_l/\mu_m$, and $Ra_0 \propto \Delta T/\mu_m$, holding $T_i'$ and $L'$ fixed yields:
  $$Q \propto \Delta T^{1+|\beta_{Ra}|}\,\mu_m^{-(|\beta_{Ra}|-\beta_\mu-|\beta_D|)}\,\mu_l^{-\beta_\mu}\,h_l^{-|\beta_D|}.$$
  Including $D\propto \mu_m$ reduces the interior mantle viscosity exponent to $-0.097 / -0.100 / +0.004$ for $(m,p)=(2,4)/(3,4)/(3,5)$, nearly cancelling mantle-viscosity temperature dependence. Both evolving $T_l=(T_p+T_s)/2$ (`M4_grain_damage`) and fixed brittle–ductile transition $T_l=(T_{p,0}+T_s)/2=955.5\text{ K}$ (`M4_gd_fixTl`) are evaluated. (Note: an earlier draft omitted $D\propto\mu_m$ in the $\mu_m$ exponent; fixed and fully re-run after independent verification.)

**Time-step convergence & independent `Radau` check** ([results_summary.json](file://results_summary.json)):

| $\Delta t$ (Myr) | M3 $T_{2.5}$ (K) | M3 $T_{3.5}$ (K) | M5b $T_{2.5}$ (K) | M5b $T_{3.5}$ (K) | M4 $T_{2.5}$ (K) | M4 $T_{3.5}$ (K) |
|---:|---:|---:|---:|---:|---:|---:|
| 40.0 | 1722.312 | 1684.672 | 1754.374 | 1729.912 | 1710.619 | 1670.582 |
| 20.0 (MC) | 1722.538 | 1684.677 | 1754.881 | 1730.272 | 1710.803 | 1670.547 |
| 10.0 | 1722.538 | 1684.677 | 1754.881 | 1730.272 | 1710.803 | 1670.547 |
| 5.0 (rep) | 1722.538 | 1684.677 | 1754.881 | 1730.272 | 1710.803 | 1670.547 |
| 2.5 | 1722.538 | 1684.677 | 1754.881 | 1730.272 | 1710.803 | 1670.547 |
| 1.25 | 1722.538 | 1684.677 | 1754.881 | 1730.272 | 1710.803 | 1670.547 |
| 0.625 (finer) | 1722.538 | 1684.677 | 1754.881 | 1730.272 | 1710.803 | 1670.547 |

Independent `scipy.integrate.solve_ivp` (`Radau`, `rtol=atol=1e-10`) matches `RK4(0.625 Myr)` on `M3` ($\chi_b=0.65$) to **$5.92\times 10^{-9}\text{ K}$** at 2.5 Ga.

![Backward trajectories and local beta_eff](figures/fig1_trajectories_and_beta.png)

*Note on panel (b): the shaded green band ($[-0.5, 2.3]$) shows the typical overlap / `M0` H10-compatible region ($q_{16}\text{--}q_{84}=[0.41, 2.39]$); H10 survivors of `M2_yield` and `M3_dehyd_bend` extend higher ($q_{84}=3.38$ and $4.23$, respectively).*

---

## 3. Unified Comparison, Extra Checks & Degeneracy Space

### 3.1 Prior-Survival & Discriminant Observables ($N=2000$ per mechanism)

| Mechanism | No-cat | H10 pass | S25 pass | $\beta_{\mathrm{eff}}$ (H10, q16/50/84) | $v_{3.5}/v_0$ (H10) | $t_{\mathrm{peak}}$ (Ga) | $W_{3.5}/W_0$ (H10) |
|---|---:|---:|---:|---|---|---|---|
| `M0_powerlaw` ($\beta\in[-0.3,3]$) | 0.921 | 0.612 | 0.000 | 1.47 [0.41, 2.39] | 1.18 [0.84, 1.80] | 3.56 [3.06, 4.50] | — |
| `M1_arrhenius` ($E_a\in[150,450]$) | 0.023 | 0.019 | 0.000 | 4.26 [3.80, 4.68] | 3.87 [2.61, 5.98] | 4.50 [3.97, 4.50] | — |
| `M2_yield` ($\beta_y\in[0.05,0.20]$) | 0.487 | 0.383 | 0.000 | 2.64 [2.04, 3.38] | 1.95 [1.39, 2.96] | 4.38 [3.44, 4.50] | — |
| `M3_dehyd_bend` ($\chi_b\in[0.25,0.95]$) | 1.000 | 0.221 | 0.0005* | 2.51 [-0.09, 4.23] | 0.65 [0.50, 0.83] | 2.90 [2.70, 3.22] | — |
| `M4_grain_damage` (FB14, avg $T_l$) | 1.000 | 0.048 | 0.008† | -0.60 [-1.86, 0.58] | 0.69 [0.52, 0.88] | 3.06 [2.84, 3.32] | — |
| `M4_gd_fixTl` (FB14, fixed $T_l$) | 0.576 | 0.430 | 0.000 | 1.56 [1.54, 3.54] | 1.44 [1.14, 3.32] | 4.08 [3.28, 4.50] | — |
| `M5a_water_const` ($A_{\mathrm{regas}}=0$) | 0.173 | 0.132 | 0.000 | 1.87 [0.67, 3.06] | 2.57 [1.65, 3.96] | 4.50 [3.68, 4.50] | 0.34 [0.27, 0.44] |
| `M5b_water_var` ($A_{\mathrm{regas}}\in[5,35]\text{kK}$) | 0.870 | 0.302 | 0.000 | 0.30 [-1.44, 1.74] | 1.11 [0.69, 1.96] | 3.52 [3.00, 4.50] | 0.12 [0.05, 0.23] |
| `M6_highQc_M1` ($Q_c\in[12,22]\text{ TW}$) | 0.343 | 0.018 | 0.018 | 4.79 [4.56, 5.37] | 5.30 [3.51, 6.90] | 4.50 [4.47, 4.50] | — |
| `M7_continents_M1` | 0.001 | 0.000 | 0.000 | — | — | — | — |
| `M8_stag_mob_M1` ($t_{\mathrm{on}}\in[2,4]\text{ Ga}$) | 0.050 | 0.025 | 0.000 | 4.83 [4.48, 5.41] | 0.23 [0.08, 0.68] | 2.78 [2.36, 3.24] | — |

`*` Single extreme draw (`n=1/2000`, $\beta_{\mathrm{eff}}=-11.86$) passed `S25` for `M3_dehyd_bend`.
`†` `n=16/2000` strongly negative draws ($\beta_{\mathrm{eff}}=-12.81\ [-14.75, -9.32]$) passed `S25` for `M4_grain_damage` (avg $T_l$).
*Note:* $v_{3.5}/v_0$ here and in Fig. 3 is **inferred** via $Q\propto \Delta T\sqrt{v}$ rather than solved from an independent plate-mantle force balance (which is why `M0/M2/M4/M5b` align closely along a single curve at fixed $T_{3.5}$, while `M3` shifts slightly via dehydration and `M8` drops sharply via the stagnant-lid prefactor).

![Prior survival and beta_crit](figures/fig2_survival_and_betacrit.png)

![Discriminant space](figures/fig3_discriminant_space.png)

### 3.2 Extra Validation Checks ([extra_checks.json](file://extra_checks.json))

1. **Forward-in-time 2-ODE validation of `M5b_water_var` QSS approximation (`x_w_0 = 0.50 OM`, `tau_w = 0.4 Gyr`, `Ur = 0.30`, `Q_c = 7 TW`):**
   - `A15000_tau0p4` ($A_{\mathrm{regas}}=15000\text{ K}$, $T_p(4.5\text{ Ga})=1900\text{ K}$, $W(4.5\text{ Ga})=0.10\text{ OM}$): cools smoothly and rehydrates to $T_p(2.5\text{ Ga})=1899.1\text{ K}$, $T_p(0)=1706.7\text{ K}$, $Q(0)=35.28\text{ TW}$, $W(2.5\text{ Ga})=0.049\text{ OM}$, $W(0)=0.177\text{ OM}$ (vs $W_{\mathrm{eq}}(0)=0.216\text{ OM}$), $W(3.5\text{ Ga})/W(0)=0.234$, with **median relative QSS tracking error `8.1%`** (max `17.8%`) over the last 3 Gyr.
   - `A14000_tau0p4` ($A_{\mathrm{regas}}=14000\text{ K}$, $T_p(4.5\text{ Ga})=2000\text{ K}$, $W(4.5\text{ Ga})=0.05\text{ OM}$): gives $T_p(2.5\text{ Ga})=1943.6\text{ K}$, $T_p(0)=1719.0\text{ K}$, $Q(0)=36.44\text{ TW}$, $W(0)=0.167\text{ OM}$, $W(3.5\text{ Ga})/W(0)=0.182$.
   - *Caveat:* the more extreme forward check in [results_summary.json](file://results_summary.json) (`M5b_forward_check`: $A_{\mathrm{regas}}=22000\text{ K}$, $T_p(4.5\text{ Ga})=1950\text{ K}$, $W(4.5\text{ Ga})=0.04\text{ OM}$, $\tau_w=0.5\text{ Gyr}$) stalls cooling ($T_p(0)=1951.0\text{ K}$, $W(0)=0.0155\text{ OM}$, $Q(0)=31.17\text{ TW}$) because strong regassing suppression at high $T_p$ leaves the mantle too dry and viscous to cool over 4.5 Gyr from that initial condition — illustrating that viable `M5b` histories require either moderate $A_{\mathrm{regas}}\sim 14\text{--}15\text{ kK}$ or higher initial water/temperature.

2. **`M4_grain_damage` lithospheric shear-zone temperature sensitivity (`E_v=300`, `E_h=500 kJ/mol`, `Ur=0.30`, `Q_c=7 TW`):**

   | $(m, p)$ | `tl_mode` | $\beta_{\mathrm{eff}}(T_{p,0})$ | $T_{2.5}$ (K) | $T_{3.5}$ (K) | H10 pass | Diverged |
   |---|---|---:|---:|---:|:---:|:---:|
   | `m2p4` | `avg` ($T_l=(T_p+T_s)/2$) | -3.871 | 1710.8 | 1670.5 | False | False |
   | `m2p4` | `fixed` ($T_l=955.5\text{ K}$) | +3.430 | 2036.8 | 2477.4 | False | False |
   | `m3p4` | `avg` ($T_l=(T_p+T_s)/2$) | -11.097 | 1659.7 | 1624.6 | False | False |
   | `m3p4` | `fixed` ($T_l=955.5\text{ K}$) | +3.676 | 2082.2 | 2744.2 | False | True |
   | `m3p5` | `avg` ($T_l=(T_p+T_s)/2$) | -12.448 | 1655.2 | 1622.3 | False | False |
   | `m3p5` | `fixed` ($T_l=955.5\text{ K}$) | +1.548 | 1858.4 | 1914.3 | True | False |

   With the corrected $D\propto \mu_m$ factor in Eq. (4) & (54), evolving $T_l(T_p)$ is **not** required to avoid divergence: grain-damage avoids blow-up even at **fixed** $T_l$ for `m2p4` and `m3p5` (with `m3p5 fixed` passing H10 at $\beta_0=+1.55$, and `M4_gd_fixTl` achieving **43.0%** H10 survival overall), whereas evolving $T_l(T_p)$ **over-damps** cooling to $\beta_0 \le -3.87$ at nominal $E_h=500\text{ kJ mol}^{-1}$ (passing H10 only at lower $E_h$, e.g. `m2p4` at $E_h=350\text{ kJ mol}^{-1}$ gives $\beta_0=+0.29$, H10=True).

3. **Independent MC sample-size check ($N=4000$, seed `99999` vs baseline $N=2000$ H10 survival):**
   - `M1_arrhenius`: `0.01725` (vs `0.0185`, $\Delta=-0.0013$)
   - `M2_yield`: `0.3850` (vs `0.3825`, $\Delta=+0.0025$)
   - `M3_dehyd_bend`: `0.2080` (vs `0.2210`, $\Delta=-0.0130$)
   - `M4_grain_damage` (avg $T_l$): `0.0450` (vs `0.0480`, $\Delta=-0.0030$)
   - `M4_gd_fixTl` (fixed $T_l$): `0.43325` (vs `0.4295`, $\Delta=+0.0038$)
   - `M5b_water_var`: `0.3015` (vs `0.3020`, $\Delta=-0.0005$)
   All agree within $\le 0.013$ (consistent with binomial sampling error $\sqrt{p(1-p)/2000}\approx 0.005\text{--}0.011$).

4. **Present-day `S25` cooling-rate energy bound (`Ur=0.30`, `Q_c=7 TW`, `Q_0=38 TW`, $C_m=6.35\times 10^{27}\text{ J K}^{-1}$):**
   - $\dot{T}_p(0) = -97.41\text{ K Gyr}^{-1}$ (independent of $\beta_{\mathrm{eff}}$)
   - Linear cooling over 1.5 Gyr: `146.11 K`
   - Minimum effective Urey ratio for $\le 50\text{ K}$ cooling in 1.5 Gyr: **$Ur_{\mathrm{eff}} = (Q_{R,0}+Q_{c,0})/Q_0 = 0.8235$**.

---

## 4. Limitations & Weakest Step

The **weakest step** is that `M2_yield`, `M3_dehyd_bend`, `M4_grain_damage` / `M4_gd_fixTl`, and `M5b_water_var` are evaluated via **prior-volume survival** under subjective parameter priors (e.g., $\chi_b\in[0.25,0.95]$, $\beta_y\in[0.05,0.20]$, $A_{\mathrm{regas}}\in[5,35]\text{ kK}$, $E_h\in[350,600]\text{ kJ mol}^{-1}$), rather than constrained by first-principles laboratory/3D-mantle priors or jointly inverted against geological observables beyond $T_p(t)$, $Q_{\mathrm{conv},0}$, and $Ur_{\mathrm{conv}}$ (such as Phanerozoic freeboard, crustal thickness, Archean metamorphic gradients, plate-speed proxies, and core dynamo history). Moreover, `M4` holds $T_i'$ and $L'$ fixed rather than solving Eq. (59) of Foley & Bercovici (2014) simultaneously with a lower boundary layer, and `M5` omits surface-ocean dryout feedback in the QSS backward pass. Because our calculation cleanly bounds $\beta_{\mathrm{crit}}$, eliminates single-control Arrhenius/continental/late-onset models, and maps the degenerate viable class plus discriminant observables—without uniquely identifying which single physical mechanism dominates on Earth—the appropriate verdict is **`partial`**.

---

## 5. Reproduction Command

```bash
bash submission/PC-001261/reproduce.sh
```
(1 CPU core, `<4 GB` RAM, ~6.5 min total.)
