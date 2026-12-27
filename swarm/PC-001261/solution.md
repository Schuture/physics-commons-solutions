# PC-001261: Temperature Dependence of Mantle Heat Loss and the Thermal Catastrophe

## Main Result (Claim & Scope)

On a single common Earth mantle energy budget ($C_m = 6.35\times 10^{27}\text{ J K}^{-1}$, 4-isotope BSE decay mix with $Q_R(4.5\text{ Ga})/Q_R(0\text{ Ga})=4.679$, $\tau_R=2.916\text{ Gyr}$, modern anchor $T_{p,0}=1623\text{ K}$, $T_s=288\text{ K}$, $Q_{\mathrm{conv},0}\in[35,41]\text{ TW}$, $Ur_{\mathrm{conv}}\in[0.20,0.42]$, $Q_{c,0}\in[4,12]\text{ TW}$), comparing explicitly modelled published heat-loss laws alongside assumed-exponent parameterizations and a fixed-$T_l$ grain-damage variant yields four concrete conclusions—reinforcing, with explicit nonlinear scaling laws on a common budget, the conclusion of Seales & Lenardic (2020, `arXiv:1910.13654`) that **competing thermal-history hypotheses remain viable under petrological $T_p(t)$ and modern $(Q_0, Ur_{\mathrm{conv}})$ constraints alone**:

1. **Exact catastrophe threshold & distinction between $\beta_{Ra}$ and $\beta_{\mathrm{eff}}$:**
   Defining the effective temperature exponent $\beta_{\mathrm{eff}}(T_p) \equiv \partial \ln Q_{\mathrm{conv}} / \partial \ln(T_p - T_s)$ (distinct from the Nusselt–Rayleigh exponent $\beta_{Ra}$ in $Nu \propto Ra^{\beta_{Ra}}$), classical Arrhenius temperature-dependent viscosity ($\beta_{Ra}=1/3, E_a=300\text{ kJ mol}^{-1}$) has $\beta_{\mathrm{eff}}(T_{p,0}) = +7.43$, whereas reducing $\beta_{Ra}$ to Christensen's (1985) $0.10$ at the same $E_a$ gives $\beta_{\mathrm{eff}}(T_{p,0}) = +2.93$. For power-law `M0` ($Q \propto \Delta T^{\beta_{\mathrm{eff}}}$) at $Ur_{\mathrm{conv}}=0.30$ (requiring non-divergence $<6000\text{ K}$ over $0\text{--}4.5\text{ Ga}$), keeping $T_p$ within the **Herzberg et al. (2010) ambient-mantle upper bounds** ($T_p(2.5\text{ Ga}) \le 1873\text{ K}$ [$1600\,^\circ\text{C}$], $T_p(3.5\text{ Ga}) \le 1923\text{ K}$ [$1650\,^\circ\text{C}$], $T_p(4.0\text{ Ga}) \le 2000\text{ K}$) requires:
   $$\beta_{\mathrm{eff}} \le \beta_{\mathrm{crit}}^{\mathrm{H10}} = \begin{cases} -0.66 / -0.46 / +0.30 & (Q_{c,0}=0\text{ TW}), \\ +1.10 / +1.04 / +1.49 & (Q_{c,0}=5\text{ TW}), \\ +1.78 / +1.62 / +1.97 & (Q_{c,0}=7\text{ TW}), \\ +2.84 / +2.51 / +2.71 & (Q_{c,0}=10\text{ TW}), \\ +4.55 / +4.27 / +4.27 & (Q_{c,0}=15\text{ TW}), \end{cases}$$
   falling to $-3.15 / -2.89 / -1.68$ at $Ur_{\mathrm{conv}}=0.15, Q_{c,0}=0\text{ TW}$. Without core heat flow ($Q_{c,0}=0$), meeting Herzberg et al.'s $1873\text{ K}$ ($1600\,^\circ\text{C}$) 2.5 Ga ambient ceiling at $Ur_{\mathrm{conv}}=0.30$ thus requires a **negative** $\beta_{\mathrm{eff}}$ (more sluggish heat loss at higher $T_p$), whereas adding $5\text{--}10\text{ TW}$ of core heat flow lifts $\beta_{\mathrm{crit}}$ into the weak-positive range ($+1.10$ to $+2.84$). For comparison, under the **wider upper bounds** ($2030 / 2150 / 2200\text{ K}$ at $2.5 / 3.5 / 4.0\text{ Ga}$), the $Ur_{\mathrm{conv}}=0.30$ thresholds are higher: $+1.76/+1.42/+1.36$ ($0\text{ TW}$), $+2.85/+2.31/+2.20$ ($5\text{ TW}$), $+3.30/+2.69/+2.55$ ($7\text{ TW}$), $+3.61/+3.31/+3.14$ ($10\text{ TW}$), and $+4.55/+4.55/+4.47$ ($15\text{ TW}$; falling to $+0.46/+0.23/+0.19$ at $Ur_{\mathrm{conv}}=0.15, Q_{c,0}=0$). Because `solve_beta_crit` enforces both $T_p(\text{age})\le T_{\mathrm{limit}}$ and non-divergence ($<6000\text{ K}$) over $0\text{--}4.5\text{ Ga}$, `qc15_T2p5_1873 = +4.55` (and wide `qc10_T2p5_2030 = +3.61`, `qc15_T2p5_2030 = +4.55`, `qc15_T3p5_2150 = +4.55`) sit on the pre-4.5 Ga divergence cliff ($T_p(2.5\text{ Ga})=1834\text{ K}$ at $15\text{ TW}$).

2. **Revised prior-survival ranking ($N=2000$ wide priors per model), separating explicitly modelled published laws from assumed-exponent parameterizations and author-modified variants:**
   Evaluated against the **primary Herzberg et al. (2010) ambient-mantle envelope (`H10`)** ($T_p(1.5\text{ Ga})\in[1698,1878]\text{ K}$, $T_p(2.5\text{ Ga})\in[1773,1873]\text{ K}$, $T_p(3.5\text{ Ga})\in[1723,1923]\text{ K}$; sources itemized in Section 2.1), alongside single-bound `H10_25cap` (lowering *only* the 2.5 Ga upper bound to $1873\text{ K}$), original `H10_wide` ($2.5\text{ Ga}\le 2030\text{ K}$), and Ganne & Feng (2017) (`GF17`):
   - **Explicitly modelled published laws that survive broadly (~20% under `H10`, ~21–24% under `H10_25cap`, ~34–44% under `GF17`):**
     - `M3_dehyd_bend` (Korenaga 2003, 2006, 2008 melt-dehydration stiffening + plate bending, $\chi_b\in[0.25,0.95]$): **20.2%** `H10` (**20.7%** `H10_25cap`, **22.1%** `H10_wide`, **43.9%** `GF17`; **100.0%** non-catastrophic; $\beta_{\mathrm{eff}} = 2.49\ [0.01, 4.16]$ at $T_{p,0}$, turning negative at higher $T_p$).
     - `M5b_water_var` (Thames & Foley 2026 temperature-dependent regassing efficiency, exact $E_a^{\mathrm{eff}} = E_a - r_w R A_{\mathrm{regas}}$): **19.9%** `H10` (**23.7%** `H10_25cap`, **30.2%** `H10_wide`, **34.4%** `GF17`; **87.0%** non-catastrophic; $\beta_{\mathrm{eff}} = -0.18\ [-1.79, 1.10]$; requires $W(3.5\text{ Ga})/W_0 = 0.15\ [0.08, 0.24]$, i.e., 4–13× drier Archean mantle).
   - **Explicitly modelled published laws with low survival (~4.5–4.7% under `H10`):**
     - `M5a_water_const` (constant-regassing deep water cycling, melting-depth dehydration only): **4.7%** `H10` (**10.2%** `H10_25cap`, **13.2%** `H10_wide`, **7.7%** `GF17`; nominal $\beta_{\mathrm{eff}}=+3.65$ still diverges before 3.5 Ga).
     - `M4_grain_damage` (Foley & Bercovici 2014 Eq. 4, 54, 67, 68 with evolving $T_l=(T_p+T_s)/2$): **4.5%** `H10` (**4.7%** `H10_25cap`, **4.8%** `H10_wide`, **10.1%** `GF17`; **100.0%** non-catastrophic). Because including $D\propto\mu_m$ cancels the interior viscosity exponent to $-(|\beta_{Ra}|-\beta_\mu-|\beta_D|)=-0.097 / -0.100 / +0.004$ for $(m,p)=(2,4)/(3,4)/(3,5)$, grain-growth healing $h_l\propto e^{-E_h/RT_l}$ over-damps cooling at nominal $E_h=500\text{ kJ mol}^{-1}$ ($\beta_{\mathrm{eff}}=-3.87/-11.10/-12.45$). Survival comes **exclusively from `(m=2, p=4)`** at lower $E_h$ (**13.9%** in the pooled run; **11.7%** in dedicated $N=2000$ per-row check), versus **0.0%** for `m3p4` and `m3p5` across all three H10 envelopes.
   - **Explicitly modelled single-control Arrhenius laws that fail without fine-tuning ($\le 0.6\%$ under `H10`):**
     - `M1_arrhenius` ($\beta_{Ra}\in[0.25,1/3]$, $E_a\in[150,450]$): **0.6%** `H10` (**1.5%** `H10_25cap`, **1.9%** `H10_wide`; `H10` survivors require high $Ur\in[0.321,0.418]$ and $Q_c\in[9.84,11.95]\text{ TW}$).
     - `M6_highQc_M1` ($Q_{c,0}\in[12,22]\text{ TW}$): **0.5%** `H10` (**1.8%** `H10_25cap`/`H10_wide`; `H10` survivors span $Q_c\in[12.48,19.90]\text{ TW}$).
     - `M8_stag_mob_M1` (delayed stagnant-to-mobile lid transition + Arrhenius, $t_{\mathrm{onset}}\in[2,4]\text{ Ga}$): **0.2%** `H10` (**0.3%** `H10_25cap`, **2.5%** `H10_wide`, confirming Bonnet Gibet & Tosi 2026).
     - `M7_continents_M1` (continental blanketing + Arrhenius): **0.0%** across all H10 envelopes.
   - **Assumed-exponent parameterizations & author-modified variants (reported separately from modelled published laws):**
     - `M0_powerlaw` (assumed power-law $\beta_{\mathrm{eff}}\in[-0.3,3.0]$): **38.3%** `H10` (**43.9%** `H10_25cap`, **61.2%** `H10_wide`, **54.2%** `GF17`).
     - `M4_gd_fixTl` (**author-modified fixed-$T_l$ variant**, NOT Foley & Bercovici 2014): **19.1%** `H10` (**27.2%** `H10_25cap`, **43.0%** `H10_wide`, **27.3%** `GF17`). Freezing $T_l \equiv T_{l0}=955.5\text{ K}$ identically removes both lithospheric viscosity $\mu_l^{-\beta_\mu}$ and grain-growth healing $h_l^{-|\beta_D|}$ (`max |Q(Eh=350) - Q(Eh=600)| = 0.0 W`), so the $E_h$ prior has zero effect. Survival differs sharply across Table 1 rows: **41.8%** `H10` (**47.3%** `H10_25cap`, **73.3%** `H10_wide`) for `m3p5` (where $|\beta_{Ra}|-\beta_\mu-|\beta_D|=-0.0041\approx 0$, pinning $\beta_{\mathrm{eff}}\approx +1.55$), versus only **9.1% / 4.8%** `H10` (**17.8% / 14.8%** `H10_25cap`, **28.5% / 24.9%** `H10_wide`) for `m2p4` and `m3p4`.
     - `M2_weak_beta` (formerly `M2_yield`; **assumed weaker heat-flow exponent** $\beta_{Ra}\in[0.05,0.20]$, NOT a modelled yield-stress mechanism): **13.7%** `H10` (**21.0%** `H10_25cap`, **38.3%** `H10_wide`, **18.9%** `GF17`). Its formula is algebraically identical to `M1_arrhenius` (`max |Q_M2 - Q_M1| = 0.0 W`); using `M1`'s $\beta_{Ra}\in[0.25,1/3]$ recovers `M1`'s survival (**0.6%** `H10`, **1.5%** `H10_25cap`, **1.7%** `H10_wide`).

3. **Flat Proterozoic envelope (`S25`: $<50\text{ K}$ change since 1.5 Ga, Sudholz & Copley 2025) cannot be met by heat-flow scaling alone:**
   Across all 10 non-high-$Q_c$ models, `S25` survival ($T_p(1.5\text{ Ga})\in[1573,1690]\text{ K}$, $T_p(2.5\text{ Ga})\in[1650,1850]\text{ K}$, $T_p(3.5\text{ Ga})\in[1650,2050]\text{ K}$) is **0.0%**, except for extreme negative-$\beta_{\mathrm{eff}}$ tails in `M3_dehyd_bend` (**0.05%**, $n=1/2000$ at $\beta_{\mathrm{eff}}=-11.86$) and `M4_grain_damage` avg-$T_l$ (**0.80%**, $n=16/2000$ from `m3p4`/`m3p5` at $\beta_{\mathrm{eff}}=-12.81\ [-14.75,-9.32]$), plus high-$Q_c$ `M6_highQc_M1` (**1.80%**). Because the instantaneous modern energy balance mandates $\dot{T}_p(0) = -(Q_{\mathrm{conv},0} - Q_{R,0} - Q_{c,0})/C_m = -97.41\text{ K Gyr}^{-1}$ at $(Q_0, Ur, Q_c)=(38\text{ TW}, 0.30, 7\text{ TW})$ **independently of $\beta_{\mathrm{eff}}$**, linear cooling alone is $146.11\text{ K}$ over 1.5 Gyr; matching $\le 50\text{ K}$ cooling in 1.5 Gyr requires $Ur_{\mathrm{eff}} = (Q_{R,0}+Q_{c,0})/Q_0 \ge 0.8235$.

4. **Non-uniqueness & degeneracy-breaking observables (building on Seales & Lenardic 2020):**
   Consistent with Seales & Lenardic (2020, `arXiv:1910.13654`), multiple physically distinct controls—explicitly `M3_dehyd_bend` and `M5b_water_var` (each ~20% under `H10`), plus low-$E_h$ `m2p4` `M4_grain_damage` (13.9% within `m2p4`), `M5a_water_const` (4.7%), and any plate-boundary / channel-flow physics that yields $\beta_{Ra}\lesssim 0.15$ (`M2_weak_beta`)—overlap broadly in $T_p(t)$, so modern $(Q_0, Ur_{\mathrm{conv}})$ and petrological $T_p(t)$ alone cannot uniquely identify which mechanism operated on Earth. Two independent observables help separate `H10` survivors:
   - **Implied Archean plate speed ratio $v(3.5\text{ Ga})/v_0$** (inferred from $Q\propto \Delta T\sqrt{v}$ normalized to each draw's $Q_0$, NOT solved from an independent plate-mantle force balance): even though `H10` survivors overlap tightly in $T_p(2.5\text{ Ga})$ (medians $1800\text{--}1814\text{ K}$ across all viable models; [extra_checks.json](file://extra_checks.json)), `M3_dehyd_bend` (`0.64 [0.49, 0.83]`, **97.3%** slower than today) and `M4_grain_damage` (`m2p4`, avg $T_l$: `0.66 [0.52, 0.88]`, **95.5%** slower) strongly predict **slower** Archean plates; `M5b_water_var` spans unity (`0.93 [0.64, 1.36]`, **58.5%** slower); whereas `M2_weak_beta` (`1.56 [1.31, 1.98]`), `M5a_water_const` (`1.80 [1.43, 2.72]`), and `M4_gd_fixTl` (`1.20 [1.14, 2.11]`) predict **100.0% faster** Archean plates ($v_{3.5}/v_0 > 1$).
   - **Archean mantle hydration ratio $W(3.5\text{ Ga})/W_0$:** `M5b_water_var` uniquely requires 4–13× Archean drying (`0.15 [0.08, 0.24]`) followed by Proterozoic rehydration (vs `0.42 [0.35, 0.48]` for `M5a_water_const`).

**Exact scope:** 1D globally averaged mantle energy balance comparing idealized published scaling laws and assumed-exponent parameterizations on a common footing; does NOT resolve 2D/3D plate-mantle force balance, self-consistent core cooling feedback, or joint likelihoods against freeboard/crustal-thickness/paleomagnetic proxies. Because multiple distinct mechanisms remain viable with overlapping $T_p(t)$—without uniquely identifying Earth's dominant control—the verdict is **`partial`**.

---

## 1. Prior Literature & Access Status

- **Opened full-text PDFs:**
  - **Herzberg, Condie & Korenaga (2010)**, *EPSL* 292, 79–88: PRIMELT2 primary magma estimates for non-arc basalts give modern $T_p = 1350\pm 50\,^\circ\text{C}$ ($1623\pm 50\text{ K}$), peaking at $\sim 1500\text{--}1600\,^\circ\text{C}$ ($1773\text{--}1873\text{ K}$) at 2.5–3.0 Ga ($\pm 60\,^\circ\text{C}$ $2\sigma$ PRIMELT2 uncertainty; Proterozoic basalts match Korenaga's $Ur=0.23\text{--}0.38$ curves; Archean basalts show $\pm 100\,^\circ\text{C}$ scatter around $Ur=0.38$, with caution prior to $\sim 3\text{ Ga}$; komatiites at $1710\text{--}1800\,^\circ\text{C}$ are attributed to hot plumes, not ambient mantle).
  - **Seales & Lenardic (2020)**, *ApJ* 893, 114 (`arXiv:1910.13654v2`): uncertainty quantification over $>1.25\times 10^6$ forward runs of the constant-$\beta_{Ra}$ Arrhenius formula $Q=Q_0(T_p/T_0)^{1+\beta}[\eta(T_0)/\eta(T_p)]^\beta$ across $\beta\in[-0.15,0.30]$ constrained by Ganne & Feng (2017) and $Ur$; **already concluded that layered parametric, initial-condition, and structural uncertainties leave competing plate-tectonic thermal-history hypotheses viable** (bimodal/peaked around $\beta\approx 0.1\text{--}0.15$ with a secondary $\beta<0$ mode). Our study extends this framework by explicitly implementing nonlinear published functional forms (`M3`, `M4`, `M5a/b`, `M6–M8`) rather than constant-$\beta_{Ra}$ proxies, adding 2025–2026 mechanisms/constraints (`M5b`, `M8`, `S25`), exact $\beta_{\mathrm{crit}}(Ur,Q_c)$ and `S25` bounds, and discriminant observables.
  - **Driscoll & Davies (2023)**, *JGR Solid Earth* 128(1), e2022JB025355 (White Rose deposit 2022): reviews the thermal catastrophe, Davies (1980), Christensen (1985) ($\beta=0.1$ vs $1/3$), and Driscoll & Bercovici (2014).
  - **Bonnet Gibet & Tosi (2026)**, `arXiv:2603.25232v3`: Bayesian core–mantle inversion with delayed stagnant-to-mobile lid transition; quotes $T_{p,0}=1625\pm 25\text{ K}$ (Herzberg et al. 2010), $Q_{\mathrm{tot}}=46\pm 3\text{ TW}$ (Jaupart et al. 2015), and 2.5 Ga estimates near $1955\text{ K}$ (citing Herzberg et al. 2010 and Frost et al. 2022); finds T-dependent viscosity alone overshoots today's $T_p$ by 350–1150 K at 2.5 Ga.
  - **Foley & Bercovici (2014)**, `arXiv:1410.7652` (*GJI* 199, 580–603): derives transitional grain-damage scaling Eq. (4), (54)–(60), (67) and Table 1 constants for $(m,p)\in\{(2,4),(3,4),(3,5)\}$, explicitly defining $T_l=(T_m+T_s)/2$ (Section 8.1, p. 66) and noting (p. 71) that a full thermal evolution was left as future work.
- **Abstract / search-summary / secondary citation only (NOT opened full-text):**
  - **Thames & Foley (2026)**, *JGR Solid Earth* 131(9), e2025JB033701 (`doi:10.1029/2025JB033701`); **Sudholz & Copley (2025)**, *GRL* 52(2), e2024GL112851 (`<50 °C` $T_p$ change since Mesoproterozoic from cratonic xenolith geotherms); **Ganne & Feng (2017)**, *G-Cubed* 18(3), 872–888 (linear bounds digitized from Seales & Lenardic 2020 Fig. 1; reports Herzberg et al. 2010 range as $\sim 150\text{--}250\,^\circ\text{C}$ above today); **Frost et al. (2022)**, *G-Cubed* 23(3), e2021GC009764 (cited in Bonnet Gibet & Tosi 2026); **Crowley, Gérault & O'Connell (2011)**, *EPSL*; **Korenaga (2003, 2006, 2008)**, *GRL* / *Rev. Geophys.* 46, RG2007; **Christensen (1985)**, *JGR* 90, 2995–3007; **Conrad & Hager (1999)**, *GRL* 26, 3041–3044; **Höink et al. (2013)**, *PEPI*.

---

## 2. Petrological Envelopes, Unified Formulation & Numerical Validation

Implemented in [mantle_thermal_models.py](file://mantle_thermal_models.py) and [extra_checks.py](file://extra_checks.py).

### 2.1 Petrological Temperature Envelopes and Source of Each Bound

Every temperature bound used in this study is explicitly sourced below (modern anchor $T_{p,0}=1623\text{ K} = 1350\,^\circ\text{C}$, Herzberg et al. 2010 Sec. 2.3):

| Envelope | 1.5 Ga (K) | 2.5 Ga (K) | 3.5 Ga (K) | Source of each bound |
|---|---|---|---|---|
| **`H10` (primary: Herzberg et al. 2010 ambient)** | `[1698, 1878]` ($1425\text{--}1605\,^\circ\text{C}$) | `[1773, 1873]` ($1500\text{--}1600\,^\circ\text{C}$) | `[1723, 1923]` ($1450\text{--}1650\,^\circ\text{C}$) | **1.5 Ga:** Herzberg et al. (2010) Fig. 1 & Sec. 2.2/3.1 (Proterozoic $Ur=0.23\text{--}0.38$ curves $\sim 1507\text{--}1554\,^\circ\text{C}$, enclosing 0.8–1.9 Ga non-arc basalts at $\sim 1449\text{--}1604\,^\circ\text{C}$ with $\pm 60\,^\circ\text{C}$ $2\sigma$ PRIMELT2 uncertainty). **2.5 Ga:** Herzberg et al. (2010) Abstract (p. 79), Sec. 3.5 & 4 (p. 85): peak ambient $T_p \sim 1500\text{--}1600\,^\circ\text{C}$ ($150\text{--}250\,^\circ\text{C}$ above today, as also summarized by Ganne & Feng 2017; individual 2.5–3.0 Ga non-arc basalts cluster at $1509\text{--}1610\,^\circ\text{C}$ with one point at $1641\,^\circ\text{C}$, while komatiites at $1710\text{--}1800\,^\circ\text{C}$ are plumes). **3.5 Ga:** Herzberg et al. (2010) Sec. 3.1 (p. 82) & Fig. 1: $\pm 100\,^\circ\text{C}$ scatter around the $Ur=0.38$ curve ($\sim 1550\,^\circ\text{C}$), enclosing all 3.25–3.52 Ga non-arc basalts ($1473\text{--}1625\,^\circ\text{C}$). |
| **`H10_25cap` (2.5 Ga upper bound sensitivity)** | `[1670, 1880]` | `[1770, 1873]` | `[1750, 2150]` | Isolates lowering *only* the original 2.5 Ga upper bound from $2030\text{ K}$ to Herzberg et al.'s $1873\text{ K}$ ($1600\,^\circ\text{C}$), while retaining the original 1.5 Ga range and a loose pre-3 Ga ceiling (reflecting Herzberg et al. 2010 p. 82 caution on pre-3 Ga tectonic style). |
| **`H10_wide` (original wide bracket)** | `[1670, 1880]` | `[1770, 2030]` | `[1750, 2150]` | Original submission's wide sensitivity bracket: $2030\text{ K}$ ($1757\,^\circ\text{C}$) added $+75\text{ K}$ above Bonnet Gibet & Tosi (2026)'s $1955\text{ K}$ quote (citing Herzberg+ 2010 & Frost+ 2022), exceeding Herzberg et al.'s ambient ceiling by $157\text{ K}$; $2150\text{ K}$ at 3.5 Ga is a loose anti-catastrophe ceiling. Shown only for sensitivity comparison. |
| **`GF17` (Ganne & Feng 2017)** | `[1638, 1873]` | `[1670, 1906]` | `[1701, 1939]` | Ganne & Feng (2017) linear ambient bounds digitized from Seales & Lenardic (2020) Fig. 1 ($\sim 1365\text{--}1600\,^\circ\text{C}$, $1397\text{--}1633\,^\circ\text{C}$, $1428\text{--}1666\,^\circ\text{C}$). |
| **`S25` (flat Proterozoic)** | `[1573, 1690]` | `[1650, 1850]` | `[1650, 2050]` | Motivated by Sudholz & Copley (2025, *GRL*): $<50\,^\circ\text{C}$ $T_p$ change since Mesoproterozoic ($\sim 1.4\text{--}1.5\text{ Ga}$), with a generous $+17\text{ K}$ buffer above $1673\text{ K}$ at 1.5 Ga and relaxed Archean bounds. |

### 2.2 Common Energy Balance, Heat-Loss Laws & Convergence

- Common energy balance: $C_m \dot{T}_p = Q_R(t) + Q_c(t) - Q_{\mathrm{conv}}(T_p, \text{state})$, $Q_c(t) = Q_{c,0}\exp[-(t-4.5\text{ Gyr})/5\text{ Gyr}]$, every law normalized so $Q_{\mathrm{conv}}(T_{p,0}) = Q_{\mathrm{conv},0}$.
- **`M1_arrhenius` vs `M2_weak_beta` (formerly `M2_yield`):** Both use the identical Arrhenius Nusselt–Rayleigh formula $Q = Q_0 (\Delta T / \Delta T_0)^{1+\beta_{Ra}} [\eta(T_p)/\eta(T_{p,0})]^{-\beta_{Ra}}$ (`max |Q_M2 - Q_M1| = 0.0 W`). `M1_arrhenius` draws $\beta_{Ra}\in[0.25,1/3]$, whereas `M2_weak_beta` simply assumes a weaker exponent $\beta_{Ra}\in[0.05,0.20]$ (motivated by Christensen 1985; Conrad & Hager 1999; Höink et al. 2013; Seales & Lenardic 2020 Eq. 5–7) rather than explicitly modelling yield stress.
- **`M4_grain_damage` (Foley & Bercovici 2014) vs `M4_gd_fixTl` (author-modified fixed-$T_l$ variant):** From Foley & Bercovici (2014) Eq. (4), (54)–(60), (67), Table 1—where $D = f\mu_m\kappa/(\gamma A_0 d^2) \propto \mu_m$, $H h'_l = h_l A_0^{p-1} d^2/\kappa \propto h_l$ ($h_m$ cancels in $D h_m / (H h_l)$), $\mu'_l = \mu_l/\mu_m$, and $Ra_0 \propto \Delta T/\mu_m$—holding $T_i'$ and $L'$ fixed yields:
  $$Q \propto \Delta T^{1+|\beta_{Ra}|}\,\mu_m^{-(|\beta_{Ra}|-\beta_\mu-|\beta_D|)}\,\mu_l^{-\beta_\mu}\,h_l^{-|\beta_D|}.$$
  Including $D\propto \mu_m$ reduces the interior mantle viscosity exponent $-(|\beta_{Ra}|-\beta_\mu-|\beta_D|)$ to $-0.0968$ (`m2p4`), $-0.0998$ (`m3p4`), and $+0.0041$ (`m3p5`).
  - `M4_grain_damage` implements Foley & Bercovici (2014)'s definition $T_l=(T_p+T_s)/2$ (Section 8.1, p. 66).
  - `M4_gd_fixTl` is our own modified variant fixing $T_l \equiv T_{l0} = (T_{p,0}+T_s)/2 = 955.5\text{ K}$. Because $(1/T_l - 1/T_{l0})\equiv 0$, freezing $T_l$ **identically removes both $\mu_l^{-\beta_\mu}$ and the grain-growth healing factor $h_l^{-|\beta_D|}$** (`max |Q(E_h=350) - Q(E_h=600)| = 0.0 W`), leaving only $Q \propto \Delta T^{1+|\beta_{Ra}|}\mu_m^{-(|\beta_{Ra}|-\beta_\mu-|\beta_D|)}$.
- **`M5a_water_const` / `M5b_water_var`:** Quasi-steady equilibrium of $F_{\mathrm{deg}} \propto v_{\mathrm{rel}} h_m(T_p) W$ and $F_{\mathrm{reg}} \propto v_{\mathrm{rel}} \exp[A_{\mathrm{regas}}(1/T_p - 1/T_{p,0})]$ yields $W_{\mathrm{eq}}(T_p)/W_0 = [h_{m0}/h_m(T_p)]\exp[A_{\mathrm{regas}}(1/T_p - 1/T_{p,0})]$, reducing the Arrhenius activation energy exactly to $E_a^{\mathrm{eff}} = E_a - r_w R A_{\mathrm{regas}}$ (plus melting-depth dehydration). Because backward integration of the dissipative 2-ODE $(T_p, W_m)$ system has an unstable $+\tau_w^{-1}$ eigenvalue, QSS backward runs are validated against stable forward-in-time 2-ODE integrations (Section 3.3).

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

Independent `scipy.integrate.solve_ivp` (`Radau`, `rtol=atol=1e-10`) agrees with `RK4(0.625 Myr)` on `M3` ($\chi_b=0.65$) to **$5.92\times 10^{-9}\text{ K}$** at 2.5 Ga. In addition, a Monte Carlo time-step check across 500 draws each for the six steepest models (`M1_arrhenius`, `M2_weak_beta`, `M3_dehyd_bend`, `M5a_water_const`, `M5b_water_var`, `M8_stag_mob_M1`; [extra_checks.json](file://extra_checks.json)) confirms that `dt = 20 Myr` and `dt = 5 Myr` produce **zero pass/fail flips** on both `H10` and `H10_wide` and agree to $\max|\Delta T_{2.5}| \le 5\times 10^{-6}\text{ K}$ across all non-diverging trajectories.

![Backward trajectories and local beta_eff](figures/fig1_trajectories_and_beta.png)

*Note on panel (a)–(b): `M3_dehyd_bend` ($\chi_b=0.30$, solid green) and `M5b_water_var` ($A_{\mathrm{regas}}=15\text{ kK}$, solid purple) both pass cleanly through the revised `H10` ambient envelope despite very different $\beta_{\mathrm{eff}}(T_p)$ profiles—`M3` starts positive ($+3.33$ at $T_{p,0}$) and bends negative at hotter Archean $T_p$, while `M5b` stays near $-0.15$. The shaded green band in panel (b) ($[0.18, 2.08]$) shows the `M0` `H10` survivor $q_{16}\text{--}q_{84}$ range.*

---

## 3. Unified Comparison, Diagnostics & Degeneracy Space

### 3.1 Prior-Survival Across Envelopes & Discriminant Observables ($N=2000$ per model)

| Model | No-cat | `H10` (primary) | `H10_25cap` | `H10_wide` | `GF17` | `S25` | $\beta_{\mathrm{eff}}$ (`H10`, q16/50/84) | $v_{3.5}/v_0$ (`H10`) | $W_{3.5}/W_0$ (`H10`) |
|---|---:|---:|---:|---:|---:|---:|---|---|---|
| **Explicitly modelled published laws** | | | | | | | | | |
| `M3_dehyd_bend` ($\chi_b\in[0.25,0.95]$) | 1.000 | **0.202** | 0.207 | 0.221 | 0.439 | 0.0005* | 2.49 [0.01, 4.16] | 0.64 [0.49, 0.83] | — |
| `M5b_water_var` ($A_{\mathrm{regas}}\in[5,35]\text{ kK}$) | 0.870 | **0.199** | 0.237 | 0.302 | 0.344 | 0.000 | -0.18 [-1.79, 1.10] | 0.93 [0.64, 1.36] | 0.15 [0.08, 0.24] |
| `M5a_water_const` ($A_{\mathrm{regas}}=0$) | 0.173 | **0.047** | 0.102 | 0.132 | 0.077 | 0.000 | 1.62 [0.49, 3.07] | 1.80 [1.43, 2.72] | 0.42 [0.35, 0.48] |
| `M4_grain_damage` (FB14, $T_l=(T_p+T_s)/2$) | 1.000 | **0.045** | 0.047 | 0.048 | 0.101 | 0.008† | -0.66 [-1.87, 0.56] | 0.66 [0.52, 0.88] | — |
| `M1_arrhenius` ($\beta_{Ra}\in[0.25,1/3]$) | 0.023 | **0.006** | 0.015 | 0.019 | 0.009 | 0.000 | 4.40 [3.80, 4.93] | 2.67 [2.38, 3.51] | — |
| `M6_highQc_M1` ($Q_c\in[12,22]\text{ TW}$) | 0.343 | **0.005** | 0.018 | 0.018 | 0.044 | 0.018 | 4.80 [4.42, 5.16] | 3.18 [2.81, 4.45] | — |
| `M8_stag_mob_M1` ($t_{\mathrm{on}}\in[2,4]\text{ Ga}$) | 0.050 | **0.002** | 0.003 | 0.025 | 0.003 | 0.000 | 4.60 [4.54, 4.77] | 0.27 [0.19, 1.55] | — |
| `M7_continents_M1` | 0.001 | **0.000** | 0.000 | 0.000 | 0.0005 | 0.000 | — | — | — |
| **Assumed-exponent / modified variants** | | | | | | | | | |
| `M0_powerlaw` ($\beta_{\mathrm{eff}}\in[-0.3,3]$) | 0.921 | **0.383** | 0.439 | 0.612 | 0.542 | 0.000 | 1.04 [0.18, 2.08] | 1.01 [0.80, 1.41] | — |
| `M4_gd_fixTl` (fixed-$T_l$ variant; no healing) | 0.576 | **0.191** | 0.272 | 0.430 | 0.273 | 0.000 | 1.55 [1.54, 3.39] | 1.20 [1.14, 2.11] | — |
| `M2_weak_beta` (M1 law, $\beta_{Ra}\in[0.05,0.20]$) | 0.487 | **0.137** | 0.210 | 0.383 | 0.189 | 0.000 | 2.48 [1.96, 3.22] | 1.56 [1.31, 1.98] | — |

`*` Single extreme draw (`n=1/2000`, $\beta_{\mathrm{eff}}=-11.86$) passed `S25` for `M3_dehyd_bend`.
`†` `n=16/2000` strongly negative draws ($\beta_{\mathrm{eff}}=-12.81\ [-14.75,-9.32]$, from `m3p4` and `m3p5`) passed `S25` for `M4_grain_damage` (avg $T_l$).
*Note:* $v_{3.5}/v_0$ here and in Fig. 3 is inferred via $Q\propto \Delta T\sqrt{v}$ normalized to each draw's present-day $Q_0$, rather than solved from an independent plate-mantle force balance.

![Prior survival and beta_crit](figures/fig2_survival_and_betacrit.png)

![Discriminant space](figures/fig3_discriminant_space.png)

### 3.2 Per-`(m, p)` Row Breakdown of Grain-Damage (`M4_grain_damage` vs `M4_gd_fixTl`) and $\beta_{Ra}$ Sweep (`M2_weak_beta`)

1. **Grain-damage `(m, p)` row breakdown** (both pooled $N=2000$ in [results_summary.json](file://results_summary.json) and dedicated $N=2000$ per-row check in [extra_checks.json](file://extra_checks.json)):

   | Variant | `(m, p)` | $\beta_{\mathrm{eff}}(T_{p,0})$ ($E_v=300, E_h=500$) | `H10` (pooled / ded. $N=2000$) | `H10_25cap` (pooled / ded.) | `H10_wide` (pooled / ded.) | `GF17` (pooled / ded.) | Notes |
   |---|---|---:|---:|---:|---:|---:|---|
   | `M4_grain_damage` (FB14, avg $T_l$) | `m2p4` | -3.871 | **13.9%** / **11.7%** | 14.5% / 12.9% | 15.0% / 14.0% | 29.1% / 30.4% | Survives at lower $E_h\in[350,540]\text{ kJ mol}^{-1}$ |
   | `M4_grain_damage` (FB14, avg $T_l$) | `m3p4` | -11.097 | **0.0%** / **0.05%** | 0.0% / 0.05% | 0.0% / 0.05% | 1.9% / 2.2% | Over-damped ($\beta_0\le -4.6$ even at $E_h=350$) |
   | `M4_grain_damage` (FB14, avg $T_l$) | `m3p5` | -12.448 | **0.0%** / **0.0%** | 0.0% / 0.0% | 0.0% / 0.0% | 0.3% / 0.3% | Over-damped ($\beta_0\le -6.7$ even at $E_h=350$) |
   | `M4_gd_fixTl` (fixed-$T_l$ variant) | `m2p4` | +3.430 | **9.1%** / **8.6%** | 17.8% / 16.6% | 28.5% / 29.0% | 14.5% / 13.9% | $E_h$ drops out; $\beta_0\in[3.08,3.78]$ |
   | `M4_gd_fixTl` (fixed-$T_l$ variant) | `m3p4` | +3.676 | **4.8%** / **6.0%** | 14.8% / 13.1% | 24.9% / 21.7% | 8.7% / 9.3% | $E_h$ drops out; $\beta_0\in[3.31,4.04]$ |
   | `M4_gd_fixTl` (fixed-$T_l$ variant) | `m3p5` | +1.548 | **41.8%** / **41.9%** | 47.3% / 46.7% | 73.3% / 74.4% | 56.5% / 57.3% | $E_h$ drops out; $\mu_m$ cancels ($\beta_0\in[1.53,1.56]$) |

   Thus, the high pooled survival of our fixed-$T_l$ variant is **not** a generic property of grain-damage healing: freezing $T_l$ removes $h_l$ identically (`max |Q(Eh=350) - Q(Eh=600)| = 0.0 W`), and survival is heavily concentrated in the `m3p5` row where $|\beta_{Ra}|-\beta_\mu-|\beta_D| = -0.0041 \approx 0$. Conversely, fixing $E_h$ at Foley & Bercovici (2014)'s nominal $500\text{ kJ mol}^{-1}$ in `M4_grain_damage` (avg $T_l$, dedicated $N=2000$/row in [extra_checks.json](file://extra_checks.json)) drops `m2p4` survival to **3.35%** `H10` (**20.4%** `GF17`) while `m3p4` and `m3p5` remain **0.0%** on both `H10` and `GF17` (pooled **1.1%** `H10`).

2. **Continuous $\beta_{Ra}$ sweep in the identical `M1`/`M2_weak_beta` Arrhenius law** ($N=1000$ per fixed $\beta_{Ra}$, [extra_checks.json](file://extra_checks.json)):

   | Fixed $\beta_{Ra}$ | 0.00 | 0.05 | 0.10 | 0.15 | 0.20 | 0.25 | 0.30 | 1/3 |
   |---|---:|---:|---:|---:|---:|---:|---:|---:|
   | $\beta_{\mathrm{eff}}(T_{p,0})$ ($E_a=300$) | +1.00 | +1.96 | +2.93 | +3.89 | +4.86 | +5.82 | +6.79 | +7.43 |
   | `H10` pass | **49.8%** | **33.4%** | **17.8%** | **8.2%** | **2.9%** | **0.8%** | **0.5%** | **0.1%** |
   | `H10_25cap` pass | 53.7% | 41.0% | 27.7% | 14.0% | 5.7% | 2.0% | 1.6% | 0.3% |
   | `H10_wide` pass | 70.2% | 73.0% | 51.3% | 24.5% | 8.8% | 3.4% | 1.6% | 0.3% |
   | `GF17` pass | 66.6% | 45.8% | 25.4% | 11.5% | 4.3% | 1.5% | 0.7% | 0.2% |

   Running `M2_weak_beta` with `M1`'s exponent range $[0.25, 1/3]$ ($N=2000$) yields **0.6%** (`H10`), **1.5%** (`H10_25cap`), **1.7%** (`H10_wide`), and **0.8%** (`GF17`), confirming that `M2_weak_beta`'s higher survival arises purely from assuming smaller $\beta_{Ra}$ rather than modelling yield stress—mirroring Seales & Lenardic (2020)'s single-law $\beta$ sweep.

### 3.3 Additional Validation Checks ([extra_checks.json](file://extra_checks.json))

1. **Forward-in-time 2-ODE validation of `M5b_water_var` QSS approximation (`x_w_0 = 0.50 OM`, `Ur = 0.30`, `Q_c = 7 TW`, $A_{\mathrm{regas}}=15000\text{ K}$):**
   - **Exact modern-Earth shooting comparison (`M5b_forward_shoot_modern`):** shooting $(T_p(4.5\text{ Ga}), W_{\mathrm{eq}}(T_p(4.5\text{ Ga})))$ in the full dynamical 2-ODE system to hit modern $T_p(0)=1623.00\text{ K}$ directly compares against the backward QSS curve ($T_{2.5}=1810.8\text{ K}$, $T_{3.5}=1827.6\text{ K}$, `H10=True`):
     - $\tau_w = 0.10\text{ Gyr}$: $T_p(4.5\text{ Ga})=1741.5\text{ K}\to 1623.00\text{ K}$, $Q(0)=36.26\text{ TW}$, $W(0)=0.455\text{ OM}$ (vs $W_{\mathrm{eq}}=0.500\text{ OM}$), $T_{2.5}=1800.1\text{ K}$, $T_{3.5}=1815.7\text{ K}$ (`H10=True`), $\max_t|T_{\mathrm{fwd}}-T_{\mathrm{QSS}}|=11.9\text{ K}$, **median $W$ tracking error `2.3%`**.
     - $\tau_w = 0.25\text{ Gyr}$: $T_p(4.5\text{ Ga})=1722.9\text{ K}\to 1623.00\text{ K}$, $Q(0)=34.32\text{ TW}$, $W(0)=0.408\text{ OM}$, $T_{2.5}=1783.5\text{ K}$, $T_{3.5}=1795.7\text{ K}$ (`H10=True`), $\max_t|T_{\mathrm{fwd}}-T_{\mathrm{QSS}}|=32.0\text{ K}$, **median $W$ tracking error `6.8%`**.
     - $\tau_w = 0.40\text{ Gyr}$: $T_p(4.5\text{ Ga})=1710.6\text{ K}\to 1623.00\text{ K}$, $Q(0)=32.89\text{ TW}$, $W(0)=0.375\text{ OM}$, $T_{2.5}=1770.7\text{ K}$ (just below $1773\text{ K}$), $\max_t|T_{\mathrm{fwd}}-T_{\mathrm{QSS}}|=46.2\text{ K}$, **median $W$ tracking error `10.4%`**.
     As $\tau_w$ shrinks, the dynamical 2-ODE trajectory converges smoothly onto QSS while quantifying the finite-$\tau_w$ rehydration lag ($W(0)<W_{\mathrm{eq}}(0)$).
   - **Unshot forward checks & stalling caveat:** at $\tau_w=0.4\text{ Gyr}$ from $T_p(4.5\text{ Ga})=1900\text{ K}, W=0.10\text{ OM}$ ($A_{\mathrm{regas}}=15000\text{ K}$), the mantle cools and rehydrates with median QSS error `8.1%` to $T_p(0)=1706.7\text{ K}, Q(0)=35.28\text{ TW}$, whereas an extreme $A_{\mathrm{regas}}=22000\text{ K}$ run from $1950\text{ K}, 0.04\text{ OM}$ stalls at $T_p(0)=1951.0\text{ K}, W(0)=0.0155\text{ OM}$ ([results_summary.json](file://results_summary.json)). Across `H10` survivors (`M5b_H10_Ea_eff_summary`), variable regassing reduces the bare activation energy $E_a\in[200,400]\text{ kJ mol}^{-1}$ to $E_a^{\mathrm{eff}} = 95.1\ [24.1, 162.8]\text{ kJ mol}^{-1}$ ($A_{\mathrm{regas}} = 17.2\ [10.0, 26.2]\text{ kK}$).

2. **Core heat-flux schedule, mantle heat capacity $C_m$, and modern $T_{p,0}\pm 25\text{ K}$ robustness (`tau_c_sensitivity_H10_N1000`, `Cm_sensitivity_H10_N1000`, `Tp0_pm25K_sensitivity_H10_N1000`, $N=1000$ each on `H10`):**
   - Faster core decay ($\tau_c = 3\text{ Gyr}$): `M5b_water_var` **17.5%**, `M3_dehyd_bend` **14.0%**, `M5a_water_const` **8.7%**, `M4_grain_damage` (FB14 avg $T_l$) **2.8%**, `M1_arrhenius` **0.8%** (variants: `M4_gd_fixTl` 25.3%, `M2_weak_beta` 17.3%).
   - Baseline ($\tau_c = 5\text{ Gyr}$): `M3_dehyd_bend` **19.9%**, `M5b_water_var` **19.6%**, `M5a_water_const` **4.8%**, `M4_grain_damage` **3.8%**, `M1_arrhenius` **0.3%** (variants: `M4_gd_fixTl` 21.5%, `M2_weak_beta` 13.6%).
   - Constant core heat flux ($\tau_c \to \infty$): `M3_dehyd_bend` **30.6%**, `M5b_water_var` **23.3%**, `M4_grain_damage` **5.5%**, `M5a_water_const` **2.4%**, `M1_arrhenius` **0.1%** (variants: `M4_gd_fixTl` 14.0%, `M2_weak_beta` 7.5%).
   - Mantle heat capacity across the literature range $C_m \in \{5.50, 6.35, 7.00\}\times 10^{27}\text{ J K}^{-1}$ (Korenaga 2008 uses $7.0\times 10^{27}\text{ J K}^{-1}$): $\beta_{\mathrm{crit}}^{\mathrm{H10}}(2.5\text{ Ga}, Ur=0.30)$ stays negative at $Q_{c,0}=0\text{ TW}$ (`-1.42`, `-0.66`, `-0.09`; at $7\text{ TW}$: `+1.05`, `+1.78`, `+2.35`), `S25` still requires $Ur_{\mathrm{eff}} \ge 0.8471 / 0.8235 / 0.8054$, and `M3_dehyd_bend` (`25.0% / 21.1% / 16.9%`) and `M5b_water_var` (`20.9% / 20.8% / 18.5%`) remain the top two modelled published laws (vs `M4_grain_damage` `6.5% / 4.6% / 3.4%`, `M5a` `2.4% / 5.2% / 7.4%`, `M1` `0.0% / 0.6% / 0.9%`).
   - Varying modern $T_{p,0}\in[1598, 1648]\text{ K}$ ($\pm 25\text{ K}$, Bonnet Gibet & Tosi 2026) shifts `H10` survival by $\le 1.1\%$ across all seven tested models (`M3` 18.5% vs 18.4%, `M5b` 17.2% vs 18.3%, `M4_gd_fixTl` 18.5% vs 18.0%, `M2_weak_beta` 12.6% vs 12.4%, `M5a` 4.3% vs 4.0%, `M4` avg-$T_l$ 3.5% vs 3.6%, `M1` 0.2% vs 0.2%).
   Across all core heat-flux schedules, heat-capacity choices, and modern-$T_{p,0}$ uncertainty, **`M3_dehyd_bend` and `M5b_water_var` remain the top two explicitly modelled published mechanisms**, while `M1_arrhenius` remains $<1\%$ and `M4_grain_damage` (FB14 avg $T_l$) remains $\le 6.5\%$.

3. **Independent MC sample-size check ($N=4000$, seed `99999` vs baseline $N=2000$ across `H10` / `H10_25cap` / `H10_wide`):**
   - `M1_arrhenius`: `0.0043` vs `0.0060` (`H10`), `0.0150` vs `0.0150` (`H10_25cap`), `0.0173` vs `0.0185` (`H10_wide`)
   - `M2_weak_beta`: `0.1380` vs `0.1365`, `0.2058` vs `0.2095`, `0.3850` vs `0.3825`
   - `M3_dehyd_bend`: `0.1930` vs `0.2015`, `0.1998` vs `0.2070`, `0.2080` vs `0.2210`
   - `M4_grain_damage`: `0.0380` vs `0.0445`, `0.0415` vs `0.0465`, `0.0450` vs `0.0480`
   - `M4_gd_fixTl`: `0.1990` vs `0.1910`, `0.2693` vs `0.2715`, `0.4333` vs `0.4295`
   - `M5a_water_const`: `0.0498` vs `0.0470`, `0.0943` vs `0.1015`, `0.1280` vs `0.1315`
   - `M5b_water_var`: `0.1985` vs `0.1990`, `0.2375` vs `0.2370`, `0.3063` vs `0.3020`
   All agree within $\le 0.0085$ on `H10` ($\le 0.013$ on `H10_wide`), matching binomial sampling error.

4. **Present-day `S25` cooling-rate energy bound (`Ur=0.30`, `Q_c=7 TW`, `Q_0=38 TW`, $C_m=6.35\times 10^{27}\text{ J K}^{-1}$):**
   - $\dot{T}_p(0) = -97.41\text{ K Gyr}^{-1}$ (independent of $\beta_{\mathrm{eff}}$), giving `146.11 K` linear cooling over 1.5 Gyr; matching $\le 50\text{ K}$ cooling in 1.5 Gyr requires **$Ur_{\mathrm{eff}} = (Q_{R,0}+Q_{c,0})/Q_0 \ge 0.8235$**.
   - Even at the **most favorable corner of the common prior box** ($Q_0 = 35\text{ TW}$, $Ur_{\mathrm{conv}} = 0.42$, $Q_{c,0} = 12\text{ TW}$), net present-day heat loss is still $8.30\text{ TW}$ ($\dot{T}_p(0) = -41.25\text{ K Gyr}^{-1}$, $61.87\text{ K}$ linear over 1.5 Gyr, $Ur_{\mathrm{eff}} = 0.7629 < 0.8084$ required at $35\text{ TW}$), explaining analytically why **0.0%** of every positive-$\beta_{\mathrm{eff}}$ model passes `S25` inside the common prior.

---

## 4. Limitations & Weakest Step

The **weakest step** is that viability is measured by **prior-volume survival** under subjective parameter priors (e.g., $\chi_b\in[0.25,0.95]$, $\beta_{Ra}\in[0.05,0.20]$, $A_{\mathrm{regas}}\in[5,35]\text{ kK}$, $E_h\in[350,600]\text{ kJ mol}^{-1}$) in a 1D global energy balance without plate-mantle force balance, self-consistent core cooling, or joint likelihoods against independent geological records (Phanerozoic freeboard, crustal thickness, Archean metamorphic gradients, plate-speed proxies, and paleomagnetism). In addition, `M4` holds $T_i'$ and $L'$ fixed rather than solving Foley & Bercovici (2014) Eq. (59) jointly with a lower boundary layer, `M5` omits surface-ocean dryout feedback in the QSS backward pass, `M2_weak_beta` parameterizes rather than derives a reduced $\beta_{Ra}$, and $v_{3.5}/v_0$ is inferred from $Q\propto\Delta T\sqrt{v}$. Because this study bounds $\beta_{\mathrm{crit}}$, eliminates single-control Arrhenius/continental/late-onset models, and compares explicit nonlinear physical laws while leaving multiple controls viable (consistent with Seales & Lenardic 2020), the verdict is **`partial`**.

---

## 5. Reproduction Command

From inside the submission directory:

```bash
bash reproduce.sh
```
(1 CPU core, `<4 GB` RAM, ~10 min total.)
