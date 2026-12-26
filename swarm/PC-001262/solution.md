# PC-001262: Effect of a Crystallizing Basal Magma Ocean on Early Core Cooling

## Main Result (Claim & Scope)

In a coupled, energy-conserving 1D spherical core + basal magma ocean (BMO) + solid-mantle thermodynamic model evaluated against **matched solid-lowermost-mantle controls** (identical initial $T_{\mathrm{CMB},0}$, mid-mantle $T_{m,0}$, radiogenic inventory, and mantle rheology), whether a crystallizing BMO **reduces or enhances** core-mantle boundary heat extraction $Q_{\mathrm{CMB}}(t)$ is governed by an exact energy-partition threshold and **changes sign during crystallization across most convective early-Earth parameter space**:

1. **Exact energy-partition criterion (well-mixed adiabatic BMO):**
   $$Q_{\mathrm{CMB}}^{\mathrm{BMO}}(t) = \chi_c(t)\,[Q_{\mathrm{top}}(t) - Q_{R,b}(t)] + [1-\chi_c(t)]\,Q_{R,c}(t), \qquad \chi_c(t) = \frac{C_c^{\mathrm{eff}}}{C_c^{\mathrm{eff}} + C_b^{\mathrm{eff}}},$$
   where $C_b^{\mathrm{eff}} = C_{S,b} + C_{L,b} + C_{G,b}$ is the BMO's combined sensible, latent, and FeO-segregation gravitational effective heat capacity per unit $\dot{T}_{\mathrm{CMB}}$. Relative to a matched solid-mantle control $Q_{\mathrm{CMB}}^{\mathrm{solid}}(t)$, the BMO enhances instantaneous core cooling ($\mathcal{R} \equiv Q_{\mathrm{CMB}}^{\mathrm{BMO}}/Q_{\mathrm{CMB}}^{\mathrm{solid}} > 1$) **if and only if** the heat-extraction enhancement $\mathcal{E}_{\mathrm{top}} \equiv Q_{\mathrm{top}}/Q_{\mathrm{CMB}}^{\mathrm{solid}}$ exceeds
   $$\mathcal{E}_{\mathrm{crit}}(t) = 1 + \frac{C_b^{\mathrm{eff}}}{C_c^{\mathrm{eff}}}\!\left(1 - \frac{Q_{R,c}}{Q_{\mathrm{CMB}}^{\mathrm{solid}}}\right) + \frac{Q_{R,b}}{Q_{\mathrm{CMB}}^{\mathrm{solid}}}.$$
   For plausible early-Earth thick BMOs ($h_{b,0} = 600\text{ km}$, $\Delta S_m = 652\text{ J kg}^{-1}\text{ K}^{-1}$, $D_{\mathrm{FeO}} = 0.50$, homogeneous initial HPEs with $f_h = 0.58$), $C_b^{\mathrm{eff}}/C_c^{\mathrm{eff}} = 5.34$ ($\chi_c = 0.158$) and $\mathcal{E}_{\mathrm{crit},0} = 6.63$.

2. **Regime map across $3 \times 4000$ coupled early-Earth realizations (separating trajectory ratio $\mathcal{R}_{\mathrm{traj}}(t)$ from matched-state instantaneous ratio $\mathcal{R}_{\mathrm{same}}(t) \equiv Q_{\mathrm{CMB}}^{\mathrm{BMO}}(t) / Q_{\mathrm{CMB}}^{\mathrm{solid}}(T_{\mathrm{CMB}}^{\mathrm{BMO}}(t), T_m^{\mathrm{BMO}}(t))$):**
   - **Stratified / conductive BMO (`M3_strat`, Laneuville et al. 2018-type):** Reduces core cooling in **100.0%** of models ($\mathcal{R}_0$ median 0.033 [0.017, 0.060]; $\langle\mathcal{R}_{\mathrm{traj}}\rangle_{\mathrm{life}}$ median 0.040 [0.021, 0.076]; $\langle\mathcal{R}_{\mathrm{same}}\rangle_{\mathrm{life}}$ median 0.028 [0.02, 0.05]; Earth-like subset $N=495$: $\langle\mathcal{R}_{\mathrm{same}}\rangle$ 0.018 [0.012, 0.025]), with **0.0%** ever reaching $\mathcal{R}_{\mathrm{same}}>1$, **99.9%** `always_reduces`, and **3.1%** exhibiting core basal-heating reversal ($Q_{\mathrm{CMB}} < 0$).
   - **Well-mixed BMO beneath an impermeable lower thermal boundary layer (`M1_tbl`, Labrosse et al. 2007 / Lherm et al. 2024-type, $f_{\mathrm{pc}} = 1$):** Reduces both initial ($\mathcal{R}_0$ median 0.183 [0.115, 0.263]) and lifetime-mean ($\langle\mathcal{R}_{\mathrm{traj}}\rangle_{\mathrm{life}}$ median 0.382 [0.246, 0.513]; $\langle\mathcal{R}_{\mathrm{same}}\rangle_{\mathrm{life}}$ median 0.265 [0.16, 0.39]; Earth-like $N=451$: $\langle\mathcal{R}_{\mathrm{same}}\rangle$ 0.308 [0.22, 0.42]) heat extraction in **100.0%** of models, and reduces cumulative 0.5 Gyr and 4.5 Gyr core cooling in **100.0%** of models. **Crucially, 0.0% of all 4000 `M1_tbl` models (0.0% Earth-like) ever reach $\mathcal{R}_{\mathrm{same}} > 1$:** the 60.5% (74.7% Earth-like) late crossovers seen in $\mathcal{R}_{\mathrm{traj}}(t)$ (`reduces_then_enhances`) are **entirely accumulated thermal lag** (the insulated core remains hotter than the diverged solid control, e.g., $+793\text{ K}$ at $t_{\mathrm{cross}}=3.44\text{ Gyr}$ in `M1_tbl_Drad1`), combined with FeO liquidus depression reducing $C_b^{\mathrm{eff}}$ toward zero — not genuine instantaneous BMO enhancement.
   - **Well-mixed BMO with permeable melting/freezing phase-change BC (`M2a_pc`, Labrosse et al. 2018 / Agrusta et al. 2019-type, total $Nu$ enhancement $f_{\mathrm{pc}} \in [1.5, 5.0]$):** **Initially reduces** core cooling in **87.3%** of models (91.4% Earth-like; $\mathcal{R}_0$ median 0.567 [0.334, 0.935]), **yet straddles neutrality over its lifetime**: $\langle\mathcal{R}_{\mathrm{traj}}\rangle_{\mathrm{life}} < 1$ in **52.0%** (59.4% Earth-like; median **0.976 [0.596, 1.518]**) and $\langle\mathcal{R}_{\mathrm{same}}\rangle_{\mathrm{life}} < 1$ in **59.8%** (median **0.879 [0.51, 1.41]**; Earth-like $N=571$: 0.832 [0.52, 1.29]). **Unlike `M1_tbl`, the `M2a_pc` crossover IS genuinely physical:** **88.7%** of all `M2a_pc` runs (**91.2%** Earth-like) reach **$\mathcal{R}_{\mathrm{same}} > 1$** during crystallization (and 80.1% / 87.9% Earth-like are `reduces_then_enhances` in $\mathcal{R}_{\mathrm{traj}}$). Cumulative core cooling exceeds the solid control in **35.9%** of models over 0.5 Gyr (35.2% Earth-like) and **29.3%** over 4.5 Gyr (15.9% Earth-like).
   - **Asymptotic pinned-adiabat limit (`M2b_pinned`, Labrosse et al. 2024-type $T_m = T_b\eta_2$, with $\eta_2 = T_m/T_{b,\mathrm{ad}} < 1$):** With fixed $\eta_m = 10^{21}\text{ Pa s}$ while BMO is alive (reverting to Arrhenius $\eta_m(T_m)$ post-freeze), $\mathcal{R}_0 = 1.265$, $\langle\mathcal{R}_{\mathrm{traj}}\rangle_{\mathrm{life}} = 1.829$, and the 600-km BMO freezes in 0.478 Gyr (`always_enhances`, $\Delta T_{4.5}-\Delta T_{4.5}^{\mathrm{sol}}=+74.4\text{ K}$, $Q_{P,\mathrm{now}}=27.4\text{ TW}$); with Arrhenius $\eta_m(T_m)$ and a 3000 K melting cap, $\mathcal{R}_0 = 5.306$, $\langle\mathcal{R}_{\mathrm{traj}}\rangle_{\mathrm{life}} = 8.626$, and it freezes in 0.095 Gyr ($\Delta T_{4.5}-\Delta T_{4.5}^{\mathrm{sol}}=+104.1\text{ K}$, $Q_{P,\mathrm{now}}=26.5\text{ TW}$). (Note: $\langle\mathcal{R}_{\mathrm{same}}\rangle$ is inflated in `M2b_pinned` because raising $T_m$ toward the adiabat drives $\Delta T_2$ in the unpinned solid-control formula close to zero.)

3. **Evolution as the BMO crystallizes & role of HPE enrichment:**
   - As $h_b$ shrinks, fractional FeO enrichment ($\dot{\xi}_b = -\frac{4\pi r_b^2 \rho_b \xi_b(1-D_{\mathrm{FeO}})}{M_b}\dot{r}_b$) steepens $\Delta S_{\mathrm{eff}} = (\alpha_b g_b/c_{p,b})T_b - m_p\rho_b g_b + m_\xi C_\xi$, which **shrinks** $C_{R_b} = \eta_b/\Delta S_{\mathrm{eff}}$ and collapses $C_{L,b}$. In `M2a_pc`, this drives genuine instantaneous crossover past $\mathcal{R}_{\mathrm{same}} = 1$ (at $t_{\mathrm{cross,same}} = 1.453\text{ Gyr}$, $h = 53\text{ km}$ for `M2a_f2_Drad1`; $0.818\text{ Gyr}$, $103\text{ km}$ for `M2a_f3_Drad1`; $0.510\text{ Gyr}$, $175\text{ km}$ for `M2a_f4_Drad1`). In `M1_tbl` ($f_{\mathrm{pc}}=1$), FeO collapse shrinks $C_b^{\mathrm{eff}}$ but never overcomes $Q_{R,b}>0$ and $C_b^{\mathrm{eff}}>0$ in $\mathcal{R}_{\mathrm{same}}$ (so $\mathcal{R}_{\mathrm{same}}\le 0.78$ in `M1_tbl_Drad1`), producing only thermal-lag crossings in $\mathcal{R}_{\mathrm{traj}}$.
   - With homogeneous initial HPEs ($E_{\mathrm{HPE},0} = 1$), varying $D_{\mathrm{rad}}$ from $1.0$ to $0.005$ has weak leverage on $\langle\mathcal{R}\rangle_{\mathrm{life}}$ (Spearman $\rho = +0.025$ to $+0.033$) because decay offsets shrinking mass and eutectic/lock-up ends the liquid phase at $h_{b,\min}=20\text{ km}$. By contrast, **primordial HPE enrichment** ($E_{\mathrm{HPE},0} \ge 4$, $f_{\mathrm{HPE},b,0} \ge 0.59$, $Q_{R,b,0} \ge 31.6\text{ TW}$) **reverses core heat flow** ($Q_{\mathrm{CMB}} < 0$, basal heating) in both `M1_tbl` ($-0.33$ to $-1.57\text{ TW}$) and `M3_strat` ($-2.09$ to $-9.97\text{ TW}$), stalling crystallization past 4.5 Gyr; permeable `M2a_pc` ($f_{\mathrm{pc}}=3\text{--}4$) prevents reversal even at $E_{\mathrm{HPE},0}=5$ ($Q_{\mathrm{CMB},0} = +7.7$ to $+12.3\text{ TW}$).

**Exact scope:** Results apply to a globally uniform, 1D spherical, parameterized core–BMO–mantle energy model using the parameter priors stated in Section 4 (including fixed eutectic cap $\xi_{\mathrm{eut}}=0.50$, freeze/lock-up cutoff $h_{b,\min}=20\text{ km}$, and externally prescribed $f_{\mathrm{pc}}$). This does **not** settle the true value of $f_{\mathrm{pc}}$ in 3D compressible Earth convection with lateral FeO-rich piles or melt percolation; rather, it converts the dispute into a sharp threshold condition on $(f_{\mathrm{pc}}, h_{b,0}, \Delta S_m, D_{\mathrm{FeO}}, \alpha_b, E_{\mathrm{HPE},0})$ and shows why both "insulating" and "enhancing" claims occur in plausible regimes and sequentially in the same planet's history.

---

## 1. Prior Literature & What Was Still Open

Opened full-text sources:
- **Driscoll & Davies (2023)**, *JGR Solid Earth* 128(1), e2022JB025355 (published 2023, White Rose deposit 2022, full text PDF): reviews the new core paradox and notes (p. 13) that Davies & Greenwood (2021) found a BMO-buffered dynamo worked at $k=70\text{ W m}^{-1}\text{ K}^{-1}$ only with a modified Labrosse et al. (2007) BMO, not with the original model or without a BMO.
- **Labrosse, Morison, Deguen & Alboussière (2018)**, *J. Fluid Mech.* 846, 5–36 (`arXiv:1708.00791`, full text PDF): derives the permeable melting/freezing phase-change BC governed by $\Phi = \tau_\phi/\tau_\eta$; for one phase-change boundary (bottom only), $Ra_c$ drops from $657.5$ to $153$, $\lambda_c \approx 5$, weakly nonlinear $dNu/dRa$ roughly doubles, and bulk $\langle T \rangle > 1/2$.
- **Labrosse, Morison & Tackley (2024)**, *C. R. Géoscience* 356(S1), 5–21 (`doi:10.5802/crgeos.275`, full text PDF): couples 2D StagYY mantle convection with a fractional-crystallizing BMO and Eq. (12) giving $\Phi \sim 4\times 10^{-8}$ (deep inside the $\Phi \lesssim 10^{-1}$ flow-through limit cited from Agrusta et al. 2019). Shows no lower TBL forms while the solid mantle is well mixed, until dense FeO-rich basal piles grow. Ran a **single example calculation** without a parameter sweep or matched solid-mantle control.
- **Lherm, Nakajima & Blackman (2024)**, `arXiv:2409.06031` (full text PDF): couples PREM-based EOS, BMO fractional FeO enrichment ($D_{\mathrm{BMO}}=0.85$), core/BMO entropy budgets, and impermeable lower TBL ($\Delta T_2, \delta_2$). Sweeps $T_{\mathrm{CMB},0}$ across the BMO/no-BMO boundary ($5620\text{ K}$) without comparing BMO vs solid mantle at **matched** initial conditions, assumes homogeneous radiogenic heating ($D_{\mathrm{rad}}=1, E_{\mathrm{HPE},0}=1$), and omits the melting/freezing phase-change BC.
- **Wang & Wu (2026)**, *Natl. Sci. Rev.* 13, nwaf578 (`doi:10.1093/nsr/nwaf578`, full text PDF): prescribes a gamma-distribution rapid demise of a water-bearing BMO during Archean mantle overturn, showing accelerated CMB cooling.
- **Dragulet & Stixrude (2025)**, `arXiv:2508.00791` (full text PDF): ab-initio BMO electrical/thermal conductivity for Fe-enriched silicate melts (supports $k_b \sim 8\text{ W m}^{-1}\text{ K}^{-1}$ scale).

Search-summary / abstract-only references (not opened full-text): Labrosse, Hernlund & Coltice (2007, *Nature* 450, 866), Blanc, Stegman & Ziegler (2020, *EPSL* 534, 116085), Agrusta et al. (2019, *GJI* 220, 1878), Laneuville et al. (2018, *PEPI* 276, 86), Boukaré, Badro & Samuel (2025, *Nature*), Lark et al. (2026, *EPSL* 680, 119880), and Kiernan et al. (2026, `arXiv:2606.16340`).

**Gap addressed here:** None of the opened studies derives the exact $\mathcal{E}_{\mathrm{crit}}(t)$ partition condition or systematically compares matched BMO vs solid-mantle $Q_{\mathrm{CMB}}(t)$ across all three physical lower-boundary paradigms (`M1_tbl`, `M2a_pc`/`M2b_pinned`, `M3_strat`) plus fractional FeO, $D_{\mathrm{rad}}$, and primordial HPE enrichment $E_{\mathrm{HPE},0}$.

---

## 2. Governing Equations & Model Design

Implemented in [bmo_core_model.py](file://bmo_core_model.py) (and vectorized ensemble runner [run_ensembles_fast.py](file://run_ensembles_fast.py)):

- **Core (PREM-calibrated Labrosse 2015 polynomial):** $R_c = 3480\text{ km}$, $\rho_c(r) = 12500(1 - r^2/L_\rho^2)\text{ kg m}^{-3}$ ($L_\rho = 7636\text{ km}$, giving $M_c = 1.932\times 10^{24}\text{ kg}$ and $\rho(R_c)=9904\text{ kg m}^{-3}$), $c_{p,c}=715\text{ J kg}^{-1}\text{ K}^{-1}$, $T_c(r) = T_{\mathrm{CMB}}\exp[(R_c^2-r^2)/L_T^2]$ ($L_T=5800\text{ km}$, giving $C_{S,c}=1.612\times 10^{27}\text{ J K}^{-1}$ and $Q_{A,c}=8.82\text{ TW}$ at $T_{\mathrm{CMB}}=4000\text{ K}, k_c=70\text{ W m}^{-1}\text{ K}^{-1}$). Quadratic liquidus anchored so $R_{\mathrm{ic}}(4000\text{ K}) = 1221.0\text{ km}$ ($T_{L0,c}=5855.3\text{ K}$, $\Delta S_c=127\text{ J kg}^{-1}\text{ K}^{-1}$, $\Delta\rho_{\xi,\mathrm{ICB}}=500\text{ kg m}^{-3}$). Exact Gubbins et al. (2004) core entropy budget $E_{\Phi,c} = E_{S,c}+E_{R,c}+E_{L,c}+E_{G,c}-E_{k,c}$.
- **BMO ($R_c \le r \le r_b(t)$, thickness $h_b = r_b - R_c$):** Well-mixed adiabat $T_b = T_{\mathrm{CMB}}\eta_b$ with $\eta_b = \exp[-(\alpha_b g_b/c_{p,b})h_b]$ pinned to the linearized liquidus $T_L(r_b,\xi_b)$. Differentiating $T_{\mathrm{CMB}}\eta_b = T_L(r_b,\xi_b)$ with fractional FeO balance $\dot{\xi}_b = C_\xi \dot{r}_b$ ($C_\xi = -4\pi r_b^2 \rho_b \xi_b(1-D_{\mathrm{FeO,eff}})/M_b$, with eutectic cap $D_{\mathrm{FeO,eff}}=1$ for $\xi_b \ge \xi_{\mathrm{eut}}=0.50$) yields
  $$C_{R_b} \equiv \frac{\dot{r}_b}{\dot{T}_{\mathrm{CMB}}} = \frac{\eta_b}{(\alpha_b g_b/c_{p,b})T_b - m_p\rho_b g_b + m_\xi C_\xi} > 0,$$
  $$C_b^{\mathrm{eff}} = M_b c_{p,b}\tfrac{1+\eta_b}{2} + 4\pi r_b^2 \rho_b T_b \Delta S_m C_{R_b} + 4\pi r_b^2 \rho_b \beta_{\mathrm{FeO}}\xi_b(1-D_{\mathrm{FeO,eff}})\Delta\psi_b C_{R_b}.$$
  Radiogenic heating uses the 4-isotope BSE mix of Jaupart et al. (2015) / Lherm et al. (2024) Table S7 ($f_h=0.58$, yielding $Q_{R,\mathrm{mantle}}(4.5\text{ Gyr})=11.48\text{ TW}$, $Q_{R,\mathrm{mantle}}(0)=53.70\text{ TW}$, $Q_{R,\mathrm{BSE}}(4.5\text{ Gyr})=19.79\text{ TW}$), tracked by exact fractional distillation $\dot{f}_{\mathrm{HPE},b} = D_{\mathrm{rad}} f_{\mathrm{HPE},b} \dot{M}_b / M_b$ when freezing ($\dot{M}_b<0$) and returned to the solid mantle upon lock-up ($h_{b,\min}=20\text{ km}$).
- **Four BMO–mantle regimes:**
  - `M1_tbl`: Classical lower TBL ($f_{\mathrm{enh}} = 1.0$) with $T_b$ replacing $T_{\mathrm{CMB}}$.
  - `M2a_pc`: Total phase-change $Nu$ enhancement $f_{\mathrm{enh}} = 1 + (f_{\mathrm{pc}}-1)\,s_\Phi(\Phi)\,s_B(B_{\mathrm{eff}})$ (no double-counting with $Ra_{\mathrm{cr}}$), where $s_\Phi=(1+\Phi/10)^{-1}$ uses Eq. (12) of Labrosse et al. (2024), and optional pile cutoff $s_B=[1+(B_{\mathrm{eff}}/B_{\mathrm{crit}})^4]^{-1}$.
  - `M2b_pinned`: Asymptotic pinned-adiabat limit $T_m = T_b\,\eta_2$ (Labrosse et al. 2024; $\eta_2 = T_m/T_{b,\mathrm{ad}} < 1$), tested with fixed $\eta_m = 10^{21}\text{ Pa s}$ while BMO is alive (reverting to Arrhenius $\eta_m(T_m)$ post-freeze) and with Arrhenius $\eta_m(T_m)$ plus a 3000 K upper-mantle melting cap.
  - `M3_strat`: Conductive/stratified BMO capping $Q_{\mathrm{CMB}} \le 4\pi R_c r_b k_b (T_{\mathrm{CMB}}-T_b)/(h_{\mathrm{strat}})$ with exact energy-conserving freezing rate. Note that conductive core retention decouples $T_b = T_{\mathrm{CMB}}\eta_b$ from the liquidus $T_L(r_b,\xi_b)$ while alive (reaching $\max(T_b - T_L) = 392.7\text{ K}$ in baseline `M3_strat_Drad1`), an explicit idealization of an unmixed superheated basal layer.
- **Solid-mantle control (`has_bmo=False`):** Identical $T_{\mathrm{CMB},0}, T_{m,0}$, radiogenic total, $k_1, k_2, \eta_{m0}, f_{\nu,\mathrm{lm}}, \beta_m$, and lower-TBL scaling with $r_b \equiv R_c$.

---

## 3. Validation & Numerical Convergence

All numbers from [validation.json](file://validation.json) and [extra_checks.json](file://extra_checks.json):

- **V1 (Exact partition identity):** $\max |Q_{\mathrm{CMB}} - [\chi_c(Q_{\mathrm{top}}-Q_{R,b})+(1-\chi_c)Q_{R,c}]| / \max|Q_{\mathrm{top}}| = 1.162 \times 10^{-16}$.
- **V2 (Zero-BMO limit, $h_{b,0}=500\text{ m}$ vs solid control):** $\max |\Delta T_{\mathrm{CMB}}| = 0.000\text{ K}$.
- **V3 (Pure sensible-heat limit, $\Delta S_m = \beta_{\mathrm{FeO}} = m_\xi = f_h = c_K = 0$):** relative error in $\chi_c = 0.000$.
- **V4 (Analytical threshold $\mathcal{E}_{\mathrm{crit},0}$):** setting $f_{\mathrm{pc}}$ from $\mathcal{E}_{\mathrm{crit},0}$ ($f_{\mathrm{crit}} = 6.1780$ after exact $s_\Phi$ factor) yields $\mathcal{R}_0 = 1.000000$.
- **V5 (Independent ODE solver):** `scipy.integrate.solve_ivp` (`Radau`, `rtol=atol=1e-9`) gives $t_{\mathrm{freeze}} = 1.06276\text{ Gyr}$ for `M2a_pc` ($f_{\mathrm{pc}}=3, D_{\mathrm{rad}}=0.1$) vs RK4 ($\Delta t = 0.3125\text{ Myr}$) $1.06250\text{ Gyr}$ (diff **0.258 Myr**, within one output step). Note: an initial run without a eutectic FeO cap allowed unphysical $\xi_b > 1$ (2.13 in unclamped Radau) in a 1-km remnant film, producing a 343 Myr tail discrepancy; adding $\xi_{\mathrm{eut}}=0.50$ and $h_{b,\min}=20\text{ km}$ eliminated this artifact completely.
- **V6 (Global energy conservation):** $\le 2.13 \times 10^{-16}$ across all 16 baseline cases and convergence runs.
- **V7 (Vectorized vs scalar RK4 audit):** 6 paired checks (`dt=10 Myr`, no adaptive substeps) agree to $\le 1.46 \times 10^{-11}\text{ K}$ in $T_{\mathrm{CMB}}(4.5\text{ Gyr})$ and $\le 0.008\text{ W}$ in $Q_0$; the 1.8% max discrepancy printed in `results_summary.json` arises strictly from `dt=10 Myr` discrete endpoint averaging (`sum/cnt` vs `trapezoid`) in short-lived BMO runs (diff in $T_{\mathrm{CMB}}(4.5\text{ Gyr})$ vs `dt=2.5 Myr` adaptive RK4 is $\le 1.84\text{ K}$ in `M3_strat`, $\le 0.40\text{ K}$ in `M2a_pc`).

**Time-step convergence table** (`M1_tbl` $D_{\mathrm{rad}}=0.05$; `M2a_pc` $f_{\mathrm{pc}}=3, D_{\mathrm{rad}}=0.1$; `M3_strat` $D_{\mathrm{rad}}=1$):

| $\Delta t$ (Myr) | M1 $t_{\mathrm{fr}}$ (Gyr) | M1 $\langle\mathcal{R}\rangle$ | M2a $t_{\mathrm{fr}}$ (Gyr) | M2a $t_{\mathrm{cross}}$ (Gyr) | M2a $\langle\mathcal{R}\rangle$ | M2a $T_{\mathrm{CMB,now}}$ (K) | M3 $t_{\mathrm{fr}}$ (Gyr) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 20.0 | 4.240 | 0.3498 | 1.060 | 0.760 | 0.8981 | 4088.49 | 2.580 |
| 10.0 (ens.) | 4.240 | 0.3498 | 1.060 | 0.760 | 0.8981 | 4088.25 | 2.580 |
| 5.0 (maps) | 4.245 | 0.3505 | 1.060 | 0.765 | 0.8980 | 4088.25 | 2.580 |
| 2.5 (base) | 4.245 | 0.3505 | 1.0625 | 0.765 | 0.9015 | 4088.37 | 2.5825 |
| 1.25 | 4.2438 | 0.3503 | 1.0625 | 0.765 | 0.9015 | 4088.54 | 2.5838 |
| 0.625 | 4.2444 | 0.3504 | 1.0625 | 0.7656 | 0.9015 | 4088.63 | 2.5838 |
| 0.3125 (finer) | 4.2447 | 0.3504 | 1.0625 | 0.7656 | 0.9015 | 4088.64 | 2.5834 |

**Radial grid convergence** (`M2a_pc`, $\Delta t = 2.5\text{ Myr}$): $n_{\mathrm{grid}} \in \{100, 200, 400, 800, 1600\}$ gives identical $t_{\mathrm{freeze}} = 1.0625\text{ Gyr}$, $\langle\mathcal{R}\rangle_{\mathrm{life}} = 0.901525 \to 0.901530$, and $T_{\mathrm{CMB,now}} = 4088.391 \to 4088.366\text{ K}$ ($<0.025\text{ K}$ across $100\to 1600$ and $<0.0015\text{ K}$ across $400\to 1600$).

**Ensemble $N$ convergence** (`M2a_pc` median $\langle\mathcal{R}\rangle_{\mathrm{life}}$ / `frac(<1)`): $N=250$: 0.955 / 0.544; $N=500$: 0.978 / 0.526; $N=1000$: 0.971 / 0.527; $N=2000$: 0.996 / 0.503; $N=4000$: 0.976 / 0.520. (`M1_tbl`: 0.375 → 0.382; `M3_strat`: 0.040 → 0.040.)

---

## 4. Key Quantitative Results

### 4.1 Matched Baseline Suite ($T_{\mathrm{CMB},0}=5400\text{ K}$, $T_{m,0}=2250\text{ K}$, $h_{b,0}=600\text{ km}$)

Solid control yields $Q_{\mathrm{CMB},0}=27.4\text{ TW}$, $\Delta T_{4.5}=1306\text{ K}$, $T_{\mathrm{CMB,now}}=4094\text{ K}$, $Q_{P,\mathrm{now}}=27.0\text{ TW}$, $Q_{\mathrm{CMB,now}}=7.5\text{ TW}$. (A lower-viscosity solid control $\eta_{m0}=1.5\times 10^{14}, f_{\nu,\mathrm{lm}}=3$ in [extra_checks.json](file://extra_checks.json) yields $Q_{P,\mathrm{now}}=28.9\text{ TW}$, $Q_{\mathrm{CMB,now}}=10.0\text{ TW}$, $T_{\mathrm{CMB,now}}=3714\text{ K}$, $R_{\mathrm{ic,now}}=2116\text{ km}$, $E_{\Phi,\mathrm{now}}=401\text{ MW/K}$, and preserves the same crossover ordering: `M1_tbl` $\langle\mathcal{R}_{\mathrm{traj}}\rangle=0.380$, `M2a_f3` $0.912$, `M2a_f4` $1.165$, `M2a_f7` $1.852$, `M3_strat` $0.020$. Note neither baseline hits exact modern Earth $Q_P\approx 38\text{ TW}, R_{\mathrm{ic}}=1221\text{ km}$ simultaneously; the Earth-like filtered ensemble subsets provide that comparison.)

| Case | $\mathcal{R}_0$ | $\langle\mathcal{R}_{\mathrm{traj}}\rangle$ | $\langle\mathcal{R}_{\mathrm{same}}\rangle$ | $\max\mathcal{R}_{\mathrm{same}}$ | $t_{\mathrm{fr}}$ (Gyr) | $t_{\mathrm{cross}}$ / $t_{\mathrm{cross,same}}$ (Gyr) | $\Delta T_{4.5}-\Delta T_{4.5}^{\mathrm{sol}}$ (K) | $R_{\mathrm{ic,now}}$ (km) | Regime Class ($\mathcal{R}_{\mathrm{traj}}$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `M1_tbl_Drad1` | 0.124 | 0.366 | 0.250 | 0.783 | 3.905 | 3.443 / none | $-677.0$ | 0 | `reduces_then_enhances`* |
| `M1_tbl_Drad0p05` | 0.124 | 0.350 | 0.23 | 0.72 | 4.245 | 3.770 / none | $-781.3$ | 0 | `reduces_then_enhances`* |
| `M2a_f2_Drad1` | 0.293 | 0.640 | 0.516 | 1.561 | 1.635 | 1.328 / 1.453 | $-108.4$ | 0 | `reduces_then_enhances` |
| `M2a_f3_Drad1` | 0.462 | 0.924 | 0.782 | 2.325 | 1.028 | 0.728 / 0.818 | $+11.1$ | 245 | `reduces_then_enhances` |
| `M2a_f4_Drad1` | 0.632 | 1.215 | 1.050 | 3.094 | 0.750 | 0.400 / 0.510 | $+42.7$ | 824 | `reduces_then_enhances` |
| `M2a_f7_Drad1` | 1.139 | 2.098 | 1.85 | 5.36 | 0.415 | — / — | $+75.9$ | 1107 | `always_enhances` |
| `M2a_f4_Drad0p05` | 0.632 | 1.183 | 1.02 | 2.95 | 0.770 | 0.428 / 0.535 | $+40.4$ | 799 | `reduces_then_enhances` |
| `M2a_f4_DFeO0p15` | 0.657 | 1.213 | 1.06 | 2.45 | 0.778 | 0.315 / 0.415 | $+42.7$ | 824 | `reduces_then_enhances` |
| `M2a_f4_pile` | 0.646 | 1.228 | 1.07 | 2.69 | 0.768 | 0.348 / 0.452 | $+43.7$ | 835 | `reduces_then_enhances` |
| `M2b_pinned_fixeta` | 1.265 | 1.829 | 25.7† | — | 0.478 | — / — | $+74.4$ | 1097 | `always_enhances` |
| `M2b_pinned_arrh` | 5.306 | 8.626 | 108.4† | — | 0.095 | — / — | $+104.1$ | 1281 | `always_enhances` |
| `M3_strat_Drad1` | 0.034 | 0.047 | 0.03 | 0.03 | 2.583 | — / none | $-571.9$ | 0 | `always_reduces` |
| `M3_strat_h0p2` | 0.171 | 0.259 | 0.18 | 0.20 | 3.508 | — / none | $-680.7$ | 0 | `always_reduces` |
| `M2a_f3_hbmin10` | 0.462 | 0.919 | 0.78 | 2.30 | 1.088 | 0.765 / 0.855 | $+8.1$ | 0 | `reduces_then_enhances` |
| `M2a_f3_hbmin50` | 0.462 | 0.764 | 0.65 | 1.46 | 0.950 | 0.765 / 0.855 | $-18.3$ | 0 | `reduces_then_enhances` |
| `M2a_f3_xieut0p70` | 0.462 | 0.902 | 0.76 | 2.23 | 1.063 | 0.765 / 0.855 | $+5.3$ | 0 | `reduces_then_enhances` |

`*` In `M1_tbl`, `reduces_then_enhances` in $\mathcal{R}_{\mathrm{traj}}$ reflects accumulated thermal lag (+FeO lowering $C_b^{\mathrm{eff}}$), NOT instantaneous enhancement ($\max\mathcal{R}_{\mathrm{same}}<0.8$ in both cases). `†` In `M2b_pinned`, $\mathcal{R}_{\mathrm{same}}$ diverges because pinning $T_m = T_b\eta_2$ collapses $\Delta T_2$ in the unpinned solid-control denominator.

Sensitivity to freeze/eutectic cutoffs is clean: changing `h_b_min` from 20 to 10 km or `xi_eut` from 0.50 to 0.70 changes `t_cross` by $0\text{ Myr}$ and $\langle\mathcal{R}\rangle_{\mathrm{life}}$ by $<2\%$; a large 50-km lock-up cutoff truncates the final FeO-boosted peak and lowers $\langle\mathcal{R}\rangle_{\mathrm{life}}$ from $0.90$ to $0.76$.

![Matched trajectories](figures/fig1_matched_trajectories.png)

### 4.2 Phase Diagrams & Primordial HPE Enrichment

Across [phase_map_fpc_hb0.csv](file://phase_map_fpc_hb0.csv) (168 runs), the lifetime-neutral contour $\langle\mathcal{R}\rangle_{\mathrm{life}} = 1$ lies at $f_{\mathrm{pc}} \approx 2.8$ for $h_{b,0}=100\text{ km}$ and $f_{\mathrm{pc}} \approx 3.8\text{--}4.0$ for $h_{b,0}=1000\text{ km}$ — right inside the $f_{\mathrm{pc}} \approx 2\text{--}4$ range suggested by Labrosse et al. (2018) / Agrusta et al. (2019). Across [phase_map_dfeo_dsm.csv](file://phase_map_dfeo_dsm.csv) (70 runs), 56/70 are `reduces_then_enhances`, 10/70 `always_reduces`, and 4/70 `always_enhances`. Across [phase_map_hb0_drad.csv](file://phase_map_hb0_drad.csv) (112 runs with homogeneous initial HPEs, $E_{\mathrm{HPE},0}=1$), no reversals occur even at $D_{\mathrm{rad}}=0.005$.

![Phase diagrams](figures/fig2_phase_diagrams.png)

When the BMO starts **primordially enriched** in HPEs ($E_{\mathrm{HPE},0} = c_{b,0}/c_{m,0} \in [1, 5]$, $D_{\mathrm{rad}}=0.05$, [extra_checks.json](file://extra_checks.json)), basal heating ($Q_{\mathrm{CMB}} < 0$) turns on at $E_{\mathrm{HPE},0} \ge 4$ ($f_{\mathrm{HPE},b,0} = 0.588$, $Q_{R,b,0} = 31.6\text{ TW}$) for both `M1_tbl` ($Q_{\mathrm{CMB},0} = -0.33\text{ to }-1.57\text{ TW}$, $t_{\mathrm{fr}}=4.5\text{ Gyr}$) and `M3_strat` ($Q_{\mathrm{CMB},0} = -2.09\text{ to }-9.97\text{ TW}$), whereas `M2a_pc` ($f_{\mathrm{pc}}=3\text{--}4$) stays strictly positive ($+7.7\text{ to }+12.3\text{ TW}$) even at $E_{\mathrm{HPE},0}=5$.

### 4.3 Early-Earth Prior Ensembles ($N=4000$ each)

Priors: $T_{\mathrm{CMB},0}\in[4800,5900]\text{ K}$, $T_{m,0}\in[1950,2550]\text{ K}$, $h_{b,0}\in[200,1000]\text{ km}$, $D_{\mathrm{FeO}}\in[0.15,0.85]$, $\log_{10} D_{\mathrm{rad}}\in[-2,0]$, $\Delta S_m\in[300,700]\text{ J kg}^{-1}\text{ K}^{-1}$, $m_p\in[3,8]\text{ K GPa}^{-1}$ (clipped so $m_{\mathrm{ad}}>m_p+1$), $m_\xi\in[-1000,-300]\text{ K}$, $\alpha_b\in[0.8,1.8]\times 10^{-5}\text{ K}^{-1}$, $\log_{10}f_{\nu,\mathrm{lm}}\in[0,2]$, $k_2\in[4,15]\text{ W m}^{-1}\text{ K}^{-1}$, $c_K\in[0,40]\text{ ppm}$, $\beta_m\in\{0.1,0.2,1/3\}$, and $f_{\mathrm{pc}}\in[1.5,5.0]$ for `M2a_pc`. Earth-like filter: $T_{\mathrm{CMB,now}}\in[3500,4400]\text{ K}$, $Q_{P,\mathrm{now}}\in[28,50]\text{ TW}$, $R_{\mathrm{ic,now}}\in[700,1700]\text{ km}$.

Dominant Spearman rank correlations with $\langle\mathcal{R}\rangle_{\mathrm{life}}$ in `M2a_pc`: $f_{\mathrm{pc}}$ ($+0.664$), $h_{b,0}$ ($-0.375$), $\Delta S_m$ ($-0.286$), $D_{\mathrm{FeO}}$ ($-0.246$), $\alpha_b$ ($+0.197$), $T_{m,0}$ ($-0.139$), $m_p$ ($-0.120$), $T_{\mathrm{CMB},0}$ ($+0.097$), $\beta_m$ ($+0.080$), $k_2$ ($+0.065$), $f_{\nu,\mathrm{lm}}$ ($+0.036$), $D_{\mathrm{rad}}$ ($+0.033$). In `M3_strat`, conduction dominates: $f_{\nu,\mathrm{lm}}$ ($+0.713$), $\alpha_b$ ($+0.378$), $k_2$ ($-0.371$), $T_{\mathrm{CMB},0}$ ($-0.293$).

![Ensemble distributions and drivers](figures/fig3_ensemble_and_drivers.png)

---

## 5. Limitations & Weakest Step

The **weakest step** is treating the solid-mantle melting/freezing heat-transfer enhancement $f_{\mathrm{pc}}$ in `M2a_pc` as a constant scalar multiplier ($f_{\mathrm{pc}} \in [1.5, 5.0]$) rather than computing it dynamically from 3D compressible Stokes convection with evolving FeO-rich basal piles, non-linear rheology, and upper-mantle partial melting. Because $f_{\mathrm{pc}}$ is the #1 driver ($\rho = +0.664$) and the $\langle\mathcal{R}\rangle_{\mathrm{life}}=1$ transition sits directly inside $f_{\mathrm{pc}} \approx 2.8\text{--}4.0$, pinning down whether Earth's early BMO had $\langle\mathcal{R}\rangle_{\mathrm{life}} < 1$ or $> 1$ requires high-$Ra$ 3D spherical phase-change convection simulations with self-consistent FeO cumulate blanketing and melt percolation (extending Labrosse et al. 2024).

Additional explicit assumptions: (i) constant BMO $\rho_b, g_b, c_{p,b}, \alpha_b$ and linearized liquidus; (ii) abrupt lock-up transition at $h_{b,\min}=20\text{ km}$ (no two-phase mush compaction layer); (iii) fixed modern core liquidus anchoring (no explicit core composition evolution or exsolution); (iv) no upper-mantle magma ocean coupling or volatile ($H_2O$) depression of the solidus (Wang & Wu 2026).

---

## 6. Reproduction Command

```bash
bash submission/PC-001262/reproduce.sh
```
(1 CPU core, `<4 GB` RAM, ~2.5 min total; generates `validation.json`, `phase_map_*.csv`, `trajectories_baseline.json`, `ensemble_*.csv`, `results_summary.json`, `extra_checks.json`, and `figures/*.png`.)
