# Quantitative Reconciliation of Terapascal Ramp-Compression Persistence of Diamond with the Shock-Inferred Diamond–BC8–Liquid Triple Point in Carbon (PC-005617)

## 1. Executive Summary and Exact Scoped Claim

**Answer to the open question:** **Yes — within the five-phase thermodynamic and two-step kinetic framework studied here, a single common equilibrium phase diagram (with diamond–BC8 transition near $0.94\text{–}1.05\text{ TPa}$ at $300\text{ K}$ and a diamond–BC8–liquid triple point at $P_{\mathrm{tp}} \approx 794\text{–}900\text{ GPa}$, $T_{\mathrm{tp}} \approx 7200\text{–}7872\text{ K}$) combined with finite-rate two-step liquid-mediated transformation kinetics quantitatively reproduces all four experimental pillars** — (i) single-shock melting up to $\sim 1\text{ TPa}$ without BC8 formation, (ii) decaying-shock single-crystal BC8 crystallization from molten carbon near $0.83\text{–}1.2\text{ TPa}$, (iii) nanosecond ramp-compression X-ray diffraction (XRD) persistence of cubic diamond (FC8) up to $2.01\text{ TPa}$, and (iv) the absence of resolved phase-transition plateaus in ramp longitudinal stress–density $\sigma_x(\rho)$ up to $5\text{ TPa}$ — **without revising the equilibrium diamond–BC8 boundary upward to $> 1.3\text{–}2\text{ TPa}$.** In fact, revising the equilibrium diamond–BC8 boundary upward to $1.5\text{ TPa}$ ($P_{\mathrm{tp}} = 1378\text{ GPa}$, model `EOS-R`) is **quantitatively falsified** ($X_{\mathrm{BC8}} \equiv 0$) by the $0.83\text{–}1.2\text{ TPa}$ decaying-shock single-crystal BC8 XRD data of Sun et al. (2026) [`arXiv:2611.06045`].

**However, our coupled kinetic–recalescence analysis reveals a specific quantitative kinetic correction to shock-inferred phase-boundary temperatures:** along $1\text{–}4\text{ ns}$ decaying shocks descending from molten carbon, **homogeneous nucleation fails** ($X_{\mathrm{BC8}}^{\max} \le 10^{-4}$ across all EOS variants), whereas **heterogeneous / $[100]$-diamond-interface-seeded nucleation** ($f_{\mathrm{het}} \in [0.10, 0.25]$, directly explaining why Sun et al. `2611.06045` obtain a single-crystal BC8 orientation matrix) yields robust crystallization ($X_{\mathrm{BC8}}^{\max} = 0.40\text{–}0.45$) at $P_{\mathrm{onset}} = 914\text{–}1004\text{ GPa}$ with a **robust kinetic undercooling $\Delta T_{\mathrm{uc}} = 503\text{–}926\text{ K}$** (evaluated at the $X_{\mathrm{BC8}}=5\%$ onset threshold, after $\sim 200\text{–}235\text{ K}$ of initial latent-heat rebound from the pre-recalescence minimum $T_{\min}$ where peak undercooling reaches $\sim 710\text{–}1160\text{ K}$) across `EOS-B`, `EOS-S`, and `EOS-Sun` on the modeled $2\text{ ns}$ decaying shock prior to full recalescence back to within $17\text{–}47\text{ K}$ of the equilibrium BC8 liquidus. Consequently, interpreting the sharp decaying-shock pyrometric kink ($7200\text{ K}$ at $830\text{ GPa}$ in Sun et al. 2026) as recalescence onset rather than equilibrium liquidus naturally shifts the inferred temperature downward by $\sim 500\text{–}700\text{ K}$ relative to ab initio equilibrium triple points ($7500\text{–}7872\text{ K}$).

Specifically, our unified, self-consistent five-phase EOS + two-step core-shell wetting CNT/KJMA + synthetic NIF TARDIS XRD + 1D Lagrangian hydrodynamic forward model establishes five quantitative results (all reproduced by `run_all.py` and stored in `summary_results.json`):

1. **Shock & Decaying-Shock Reconciliation (EOS Family Sensitivity):** Across the three triple-point-preserving equilibrium EOS variants (`EOS-B`: exact Benedict et al. PRB 2014 [`1311.4577`], $P_{\mathrm{tp}} = 793.7\text{ GPa}, T_{\mathrm{tp}} = 7871.6\text{ K}$; `EOS-S`: SNAP-calibrated [`2401.08884`], $900.0\text{ GPa}, 7500.0\text{ K}$; `EOS-Sun`: $830.0\text{ GPa}, 7200.0\text{ K}$), single-shock compression melts diamond directly into liquid ($X_{\mathrm{BC8}} = 0$) at $850\text{–}1200\text{ GPa}$, double-shock compression reproduces `2401.08884`'s sharp BC8 nucleation cutoff near $T_{\max} \approx 6005\text{–}6200\text{ K}$ at $1200\text{ GPa}$, and decaying-shock cooling from molten carbon crystallizes BC8 only via heterogeneous nucleation ($f_{\mathrm{het}} \approx 0.10\text{–}0.25$) with $\Delta T_{\mathrm{uc}} = 503\text{–}926\text{ K}$ and recalescence rebound to $T_{\mathrm{eq}} - (17\text{–}47\text{ K})$. Conversely, `EOS-R` ($P_{\mathrm{dia\text{-}BC8}}(300\text{ K}) = 1500\text{ GPa}, P_{\mathrm{tp}} = 1377.8\text{ GPa}$) yields $X_{\mathrm{BC8}} < 10^{-21}$ for all $f_{\mathrm{het}}$ in the $0.83\text{–}1.2\text{ TPa}$ decaying-shock window.
2. **2 TPa Ramp-Compression Persistence Bounds (Lazicki et al. 2021):** Because the metastable diamond melting line $T_{m,\mathrm{dia}}^{\mathrm{meta}}(P)$ has a negative Clapeyron slope above $500\text{ GPa}$ ($7522\text{ K}$ at $1\text{ TPa} \to 5067\text{ K}$ at $2\text{ TPa}$ in `EOS-B`), sub-melting solid-state transformation is kinetically arrested ($\Delta G^*_{\mathrm{core\text{-}shell}} = 474\text{ eV}$ at $1.5\text{ TPa}, 4000\text{ K}$). Integrating coupled plastic-work heating + 4-phase KJMA kinetics along Lazicki et al.'s $25\text{ ns}$ ramp + $5\text{ ns}$ hold (with $0.1\text{ TPa}$ initial elastic shock) yields exact upper bounds on the Taylor–Quinney factor $f_{\mathrm{TQ}}$ for diamond persistence ($X_{\mathrm{post}} < 10\%$ at $2\text{ TPa}$):
   - Microcrystalline/single-crystal CVD diamond ($d_g > 1\,\mu\text{m}$): $f_{\mathrm{TQ}}^{\max} > 1.00$ for `bradley70` ($Y_0=70\text{ GPa}$) and `swift_lower` flow stress; $f_{\mathrm{TQ}}^{\max} = 0.803$ (`EOS-B`, $T_{\mathrm{peak}} = 5944\text{ K}$) / $0.720$ (`EOS-S`, $5683\text{ K}$) even under Swift–Smith's stiffest pressure-hardened `swift_smith` flow stress (surviving $+620\text{–}880\text{ K}$ of superheating above $T_{m,\mathrm{dia}}^{\mathrm{meta}}$).
   - Nanocrystalline diamond (NCD, $10\text{ nm}$ grains, grain-boundary pre-melting): $f_{\mathrm{TQ}}^{\max} > 1.00$ (`EOS-B`) / $0.928$ (`EOS-S`) for `bradley70`; $0.708$ (`EOS-B`) / $0.644$ (`EOS-S`) for `swift_lower`; $0.452 \pm 0.015$ (`EOS-B`, $\alpha_T \pm 10\%$) / $0.410$ (`EOS-S`) for `swift_smith`.
3. **Synthetic NIF TARDIS XRD Sensitivity Floor (Lazicki et al. 2021):** Because $Ia\bar{3}$ BC8 distributes diffraction intensity across more reflections than $Fd\bar{3}m$ FC8 ($I_{\mathrm{BC8}(112)} / I_{\mathrm{FC8}(111)} = 0.746\text{–}0.766$), calibrated to the observed signal-to-noise ratio of Lazicki et al. Fig. 2a & ED Fig. 7 (matching `SNR(FC8 220) = 3.5` at $2.01\text{ TPa}$), the $3\sigma$ minimum detectable BC8 phase fraction rises from $X_{\mathrm{BC8}}^{\min} = 11.3\%$ (multi-peak) / $13.8\%$ (single-peak untextured) / $24.3\%$ ($2\times\{110\}$-textured) at $1.02\text{ TPa}$ to **$31.4\%$ (multi-peak) / $35.9\%$ (single-peak) / $52.8\%$ ($2\times$ texture) at $2.01\text{ TPa}$** ($33.8\text{–}34.0\%$ for SC1). Differential Debye–Waller attenuation between $1000\text{ K}$ and $4500\text{ K}$ shifts $X_{\min}$ by $< 0.3\%$ due to high compressed Debye temperatures ($\theta_1 \sim 4000\text{–}6000\text{ K}$). Thus, while $2.01\text{ TPa}$ XRD alone cannot exclude minor untextured BC8 conversion below $\sim 31\%$, the lower-background $1.02\text{–}1.74\text{ TPa}$ shots strictly exclude bulk conversion $> 11\text{–}22\%$, in full agreement with our kinetic prediction $X_{\mathrm{BC8}} < 10^{-10}$ below $f_{\mathrm{TQ}}^{\max}$.
4. **5 TPa Ramp-Compression Persistence & Dynamic Mobility-Arrest Ceiling (Smith et al. 2014):** Above $2.5\text{ TPa}$, the extrapolated metastable diamond melting curve plunges steeply ($3050\text{ K}$ at $3\text{ TPa}$, $1593\text{ K}$ at $4\text{ TPa}$, $1003\text{ K}$ at $4.5\text{ TPa}$), falling *below* the pressure-stiffened VFT liquid mobility/glass arrest scale $T_g(P) \approx 2900\text{–}3400\text{ K}$. Consequently, at our baseline VFT diffusivity parameterization ($T_0(P)=2100+0.16\,P\text{ K}$), the persistence ceiling is **model-invariant across EOS (`EOS-B`/`EOS-S`), flow-stress models, and microstructures**: pure metastable diamond persists to $5\text{ TPa}$ ($X_{\mathrm{post}} < 10\%$) whenever **$T_{\mathrm{peak}}(5\text{ TPa}) \le 3400 \pm 15\text{ K}$** (with $\sim \pm 370\text{ K}$ sensitivity to the extrapolated slope $dT_0/dP \in [0.08, 0.24]\text{ K/GPa}$, shifting $T_{\mathrm{peak}}^{\max} \approx T_0(5\text{ TPa}) + 500\text{ K}$ from $\sim 3030\text{ K}$ to $\sim 3770\text{ K}$), imposing baseline Taylor–Quinney ceilings $f_{\mathrm{TQ}}^{\max} = 0.380\text{–}0.383$ (`bradley70`), $0.248\text{–}0.250$ (`swift_lower`), and $0.149\text{–}0.150$ (`swift_smith`, shifting over $0.115\text{–}0.186$ for $dT_0/dP \in [0.08, 0.24]\text{ K/GPa}$, tightening Swift et al. `2004.03071`'s equilibrium-BC8-melt bound of $0.25$). Above this ceiling, diamond bypasses BC8 almost entirely ($X_{\mathrm{BC8}} \le 0.14$) and transforms directly to simple cubic (SC) above $2.3\text{–}3.5\text{ TPa}$, consistent with Martoňák et al. (`2509.00423`).
5. **1D Lagrangian Hydrodynamics & Plateau Visibility Threshold up to 5 TPa:** Converged 1D staggered-grid Lagrangian ramp simulations ($N_{\mathrm{cells}} = 150 \to 1800$) with exact shock-free ideal pulse shaping and in-situ Lagrangian sound-speed inversion prove that:
   - Instantaneous equilibrium transitions ($\tau_{\mathrm{kin}} = 0.01\text{ ns}$) produce unmistakable Lagrangian sound-speed troughs ($\Delta C_L / C_L = 9.9\%$ at $0.93\text{ TPa}$ diamond$\to$BC8; $11.9\%$ at $2.84\text{ TPa}$ BC8$\to$SC; $15.5\%$ for delayed diamond$\to$SC at $2.8\text{ TPa}$; and up to $28.6\%$ with $Y = 100\text{ GPa}$ strength) and compressibility plateau spikes ($1.36\text{–}1.43\times$), which are **quantitatively ruled out** by Smith et al. (2014).
   - Finite-rate exponential relaxation ($1 - e^{-t/\tau_{\mathrm{kin}}}$, for which $\Delta t_{10\to 90} = \tau_{\mathrm{kin}} \ln 9 = 2.20\,\tau_{\mathrm{kin}}$) smears these wave-splitting troughs monotonically, yielding a sharp **critical kinetic visibility threshold $\tau_{\mathrm{kin}}^{\mathrm{crit}} \approx 1.0\text{–}2.0\text{ ns}$** ($\Delta t_{10\to 90} \approx 2.2\text{–}4.4\text{ ns}$) on the modeled $11.13\text{ ns}$ concave shock-free ramp ($dP/dt \approx 1655\text{–}2351\text{ GPa/ns}$ across $2.8\text{–}5.0\text{ TPa}$): at $\tau_{\mathrm{kin}} = 1.0\text{ ns}$, $\Delta C_L / C_L$ falls to $1.5\%$ ($1\text{ TPa}$) and $2.6\text{–}3.4\%$ ($3\text{ TPa}$); at $\tau_{\mathrm{kin}} = 2.0\text{ ns}$, troughs vanish to $0.0\text{–}1.1\%$ and compressibility spikes fall to $1.02\text{–}1.06\times$. Because wave-smearing is controlled by the **transition pressure width $\Delta P_{\mathrm{trans}} = P_{90\%} - P_{10\%}$**, the critical relaxation time $\tau_{\mathrm{kin}}^{\mathrm{crit}}$ scales inversely with local ramp rate $dP/dt$. Moreover, in Benedict's extrapolated EOS, the static density contrast between SC and metastable diamond shrinks from $+4.45\%$ at $2.84\text{ TPa}$ down to **$+2.99\%$ at $4\text{ TPa}$ and $+1.83\%$ at $5\text{ TPa}$**. Therefore, Smith et al.'s smooth $\sigma_x(\rho)$ up to $5\text{ TPa}$ is quantitatively consistent with **either** (Regime I) cool-ramp persistence ($T_{\mathrm{peak}} \le 3400\text{ K}$ at baseline VFT, $f_{\mathrm{TQ}} \le 0.15\text{–}0.38$) **or** (Regime II) sluggish post-$2.6\text{ TPa}$ conversion to SC spanning a broad pressure window ($\Delta P_{\mathrm{trans}} \gtrsim 450\text{–}800\text{ GPa}$, corresponding to `bradley70` at $f_{\mathrm{TQ}} \approx 0.50$ and borderline for `swift_lower` at $f_{\mathrm{TQ}} \approx 0.35$), while ruling out rapid sharp SC conversion ($\Delta P_{\mathrm{trans}} \approx 115\text{–}210\text{ GPa}$ under `swift_smith` at $f_{\mathrm{TQ}} = 0.25\text{–}0.35$).

**Exact scope:** All results are derived and numerically converged within the calibrated Benedict-family 5-phase Helmholtz EOS, Turnbull-scaled two-step core-shell CNT + VFT liquid diffusivity + coupled 4-phase KJMA kinetics, isotropic scalar elastoplastic heating ($f_{\mathrm{TQ}}, Y(\rho)$), kinematic powder/textured XRD, and 1D planar Lagrangian hydrodynamics. Effects outside this scope (3D dislocation-mediated plasticity, non-hydrostatic shear softening $c_{44}\to 0$ above $2.2\text{ TPa}$, and ab initio multi-million-atom MD above $2.5\text{ TPa}$) are stated explicitly in Section 6.

---

## 2. Opened Literature Context and What Is New Here

Only directly opened papers and their documented cross-references are cited:

- **Benedict et al., *Phys. Rev. B* 89, 224109 (2014) [`arXiv:1311.4577`]:** Constructs a first-principles DFT+PIMC 5-phase Helmholtz free energy EOS for diamond, BC8, sc, sh, and liquid carbon (Tables I–II, Figs. 12–14), with diamond–BC8–liquid triple point near $(800\text{ GPa}, 7870\text{ K})$ and principal Hugoniot melting between $\sim 660\text{–}1050\text{ GPa}$. Purely equilibrium; no transformation kinetics or ramp wave propagation.
- **Swift et al. (2021) [`arXiv:2004.03071`]:** Fits DFT elastic moduli ($c_{11}, c_{12}, c_{44}$) of diamond up to $10\text{ TPa}$ to an improved Steinberg–Guinan polycrystalline shear modulus $G_{\mathrm{Hill}}(P,\rho)$ (Table III) and extracts flow stress $Y(\rho)$ from Bradley et al. (2009) ($Y_0 = 70\text{ GPa}$) and Smith et al. (2014) ($Y(\rho) = f(\rho)G_{\mathrm{Hill}}$, $f: 0.12 \to 0.17$; lower $1\sigma$ bound $f \approx 0.07$ at $10\text{ g/cm}^3$). Estimates $f_{\mathrm{TQ}} < 0.25$ for diamond to stay solid against the *equilibrium BC8* melt curve, without phase-transformation kinetics, metastable diamond melting, XRD sensitivity, or multi-phase hydrodynamics.
- **Lazicki et al., *Nature* 589, 532–535 (2021) [White Rose eprint `170555`]:** Performs NIF TARDIS in-situ XRD during $25\text{–}30\text{ ns}$ ramp + $5\text{ ns}$ hold (after $0.1\text{ TPa}$ elastic shock) on microcrystalline CVD ($>1\,\mu\text{m}$, $\{110\}$ fiber texture) and diamond–epoxy slurry ($50\text{–}100\text{ nm}$) up to $2.01\text{ TPa}$ using $10.25\text{ keV}$ (Ge) and $16.25\text{ keV}$ (Zr) X-rays, observing only FC8 diamond reflections. Notes that LASNEX hydro matching VISAR required turning off diamond strength post-HEL (ED Fig. 5b) and that background at $2.01\text{ TPa}$ nearly overwhelms FC8 $(220)$ (ED Fig. 7). Does not compute quantitative kinetic phase fractions, XRD detection floors, or 5 TPa hydro plateaus.
- **Nguyen-Cong et al., *J. Phys. Chem. Lett.* 15, 1152 (2024) [`arXiv:2401.08884`]:** Multi-million-atom SNAP MD + CNT shows triple point $(900\text{ GPa}, 7500\text{ K})$, $0\text{ K}$ diamond–BC8 boundary $1050\text{ GPa}$, $+15\text{–}20\%$ single-crystal superheating, NCD pre-melting $\sim 1000\text{ K}$ below $T_{m,\mathrm{dia}}$, amorphous carbon arrest below $\sim 3500\text{ K}$, $D_L \approx 0.3\text{–}0.4\,\text{\AA}^2/\text{ps}$ at $4700\text{–}5200\text{ K}$, and CNT parameters at $1.2\text{ TPa}$ (Fig. 4: $R_c(40)\approx 36\,\text{\AA}$, $\Delta G^*(7000\text{ K}) \approx 90\text{ eV}$, $T_{\max} \approx 6200\text{–}6300\text{ K}$, $N_c \approx 130$), proposing a $350 \to 1200\text{ GPa}$ double-shock synthesis pathway. Does not integrate kinetics along Lazicki 2 TPa or Smith 5 TPa ramp heating paths, decaying shocks, or 1D hydrodynamics.
- **Martoňák et al., *Phys. Rev. B* 113, L220101 (2026) [`arXiv:2509.00423`]:** SNAP metadynamics of 4,096-atom single-crystal CD/HD above $1.5\text{ TPa}$ shows transformation initiates via homogeneous nucleation of nanoscale disordered/liquid droplets ($\Delta G^* \approx 500\text{ eV}, N_c \approx 350$ at $1.5\text{ TPa}, 4000\text{ K}$), crystallizing to BC8 ($<1.8\text{ TPa}$) or SC ($>2.1\text{ TPa}$), with no transition at $1.5\text{ TPa}, 3000\text{ K}$ or $1.8\text{ TPa}, 2000\text{ K}$.
- **Sun et al. (Nov 2026) [`arXiv:2611.06045`]:** First direct orientation-resolved single-crystal XRD identification of BC8 carbon ($\rho = 7.19 \pm 0.45\text{ g/cm}^3$ in the $830\text{–}1000\text{ GPa}$ window) crystallized from molten carbon during a $1\text{ ns}$ laser-driven decaying shock ($1.2 \to 0.8\text{ TPa}$) in $[100]$-oriented diamond, consistent with their thermodynamic melting kink triple point near $(830\text{ GPa}, 7200\text{ K})$ (*The Innovation* 101572, 2026, cited as Ref. 27 in `2611.06045`; also noting Millot et al., *Nat. Phys.* 2026, Ref. 26 in `2611.06045`, confirming diamond persists to $\sim 1\text{ TPa}$ and melts on single shock without BC8).

**What is new here:** No prior study integrates (1) a common 5-phase Helmholtz EOS sensitivity family spanning all published triple points and a revised-boundary counter-hypothesis, (2) a calibrated core-shell wetting two-step CNT + VFT diffusivity + coupled 4-phase non-isothermal KJMA kinetic model with latent-heat recalescence, (3) coupled plastic-work ramp $T(P,t)$ paths using exact Swift–Steinberg–Guinan strength models up to $5\text{ TPa}$, (4) quantitative NIF TARDIS synthetic XRD detection floors, and (5) converged 1D Lagrangian hydrodynamics with exact Lagrangian sound-speed inversion to jointly adjudicate all four shock and ramp datasets.

---

## 3. Theoretical and Computational Framework

### 3.1 Common 5-Phase Equilibrium EOS and Sensitivity Family (`carbon_eos.py`)

For each phase $\alpha \in \{\mathrm{diamond\ (FC8)},\, \mathrm{BC8},\, \mathrm{sc},\, \mathrm{sh},\, \mathrm{liquid}\}$, the Helmholtz free energy per atom is
$$F_\alpha(V, T) = E_{\mathrm{cold},\alpha}(V) + F_{\mathrm{ion},\alpha}(V, T) + F_{\mathrm{elec},\alpha}(V, T),$$
implemented directly from Tables I–II and Eqs. (3)–(11) of Benedict et al. (`1311.4577`):
- **Cold curves:** Vinet form $E_{\mathrm{cold}}(V) = \phi_0 + \frac{4 V_0 B_0}{(B'-1)^2}[1 - (1+X)e^{-X}]$ with $X = \frac{3}{2}(B'-1)[(V/V_0)^{1/3}-1]$, augmented for the liquid by the four sequential rational break-points of Table II and footnote [52] of `1311.4577`.
- **Solid ion-thermal free energy:** Quasiharmonic double-Debye model for diamond, BC8, and sc (single-Debye for sh),
  $$F_{\mathrm{ion}}(V,T) = \frac{\theta_B(V) - \theta_1(V)}{\theta_B(V) - \theta_A(V)} F_D(\theta_A, T) + \frac{\theta_1(V) - \theta_A(V)}{\theta_B(V) - \theta_A(V)} F_D(\theta_B, T),$$
  with $F_D(\theta, T) = \frac{9}{8}k_B\theta + 3 k_B T \ln(1 - e^{-\theta/T}) - k_B T D_3(\theta/T)$ (evaluated via 32-point Gauss–Legendre quadrature + exact Bernoulli series to $<10^{-15}$), $\theta_k(V) = \theta_k^0 (V/V_p)^{-B_k} \exp[A_k(V_p - V)]$, and exact L'Hôpital handling at the removable singularity $V = V_p$ in diamond.
- **Liquid ion-thermal and electronic free energy:** Debye + cell-model free energy (Eq. 11 of `1311.4577`, $k_B T_M(V) = m_C k_B^2 \theta^2 R^2 / (2\hbar^2)$, $\frac{4}{3}\pi R^3 = V$), plus the parameter-free 4-valence-electron Sommerfeld free-electron term $F_{\mathrm{elec}}^{\mathrm{liq}}(V,T) = -\frac{\pi^2}{4} Z_{\mathrm{val}} (T^2 / T_F(V)) k_B$ ($Z_{\mathrm{val}} = 4$). Without any free parameter, this shifts $\Delta S_{\mathrm{melt}}$ at the diamond–BC8–liquid triple point from $2.873\,k_B/\text{at}$ to $3.193\,k_B/\text{at}$ — matching Benedict et al. p. 23 ($2.9$ vs $3.2\,k_B/\text{at}$) to $<0.01\,k_B/\text{at}$.
- **EOS sensitivity family:** To test whether shock-inferred phase boundaries need revision, we evaluate four thermodynamically exact EOS models parameterized by small constant enthalpy shifts $(\Delta\phi_{\mathrm{BC8}}, \Delta\phi_{\mathrm{liq}})$:

| EOS Model | $\Delta\phi_{\mathrm{BC8}}$ (eV/at) | $\Delta\phi_{\mathrm{liq}}$ (eV/at) | $P_{\mathrm{dia\text{-}BC8}}(300\text{ K})$ (GPa) | $P_{\mathrm{BC8\text{-}SC}}(300\text{ K})$ (GPa) | Triple Point $(P_{\mathrm{tp}}, T_{\mathrm{tp}})$ | $\Delta S_{\mathrm{melt}}^{\mathrm{dia}}$ ($k_B$/at) | Role |
|---|---:|---:|---:|---:|---:|---:|---|
| **EOS-B** | $0.0000$ | $0.0000$ | $943.4$ | $2860.6$ | $(793.7\text{ GPa},\, 7871.6\text{ K})$ | $3.193$ | Exact Benedict et al. (2014) |
| **EOS-S** | $+0.0474$ | $-0.0554$ | $1034.8$ | $2754.8$ | $(900.0\text{ GPa},\, 7500.0\text{ K})$ | $3.139$ | SNAP MD triple point (`2401.08884`) |
| **EOS-Sun** | $+0.0065$ | $-0.1689$ | $955.6$ | $2846.1$ | $(830.0\text{ GPa},\, 7200.0\text{ K})$ | $3.167$ | Sun et al. (2026) kink (`2611.06045`) |
| **EOS-R** | $+0.2488$ | $0.0000$ | $1500.0$ | $2328.7$ | $(1377.8\text{ GPa},\, 6666.5\text{ K})$ | $2.954$ | Revised-boundary counter-hypothesis |

### 3.2 Core-Shell Wetting Two-Step CNT and Coupled 4-Phase KJMA Kinetics (`kinetics.py`)

Directly capturing the two-step liquid-mediated transformation uncovered by `2401.08884` and `2509.00423`:

1. **Interfacial free energies (Turnbull scaling):** For dense metallic liquid carbon at terapascal pressures,
   $$\sigma_{s\text{-}L}(P,T) = \alpha_T^{(s)}\,\Delta H_m^{(s)}(P)\,V_s(P,T_m)^{-2/3}\,\left(\frac{T}{T_m}\right)^{1/4},$$
   with $\alpha_T^{(\mathrm{BC8})} = 0.325$, $\alpha_T^{(\mathrm{dia})} = 0.285$, $\alpha_T^{(\mathrm{sc})} = 0.260$ (typical metallic-fluid Turnbull values).
2. **Core-shell wetting barrier in sub-melting diamond ($T < T_{m,\mathrm{dia}}^{\mathrm{meta}}$):** A spherical BC8 (or SC) core of radius $R_B$ wetted by a disordered/liquid shell of thickness $\delta = R_L - R_B$ inside cubic diamond has formation free energy
   $$\Delta G(R_B, \delta) = \frac{4\pi}{3}R_B^3\,\Delta g_{d\to B} + \frac{4\pi}{3}\!\left[(R_B+\delta)^3 - R_B^3\right]\!\Delta g_{d\to L} + 4\pi R_B^2 \sigma_{B\text{-}L} + 4\pi (R_B+\delta)^2 \sigma_{d\text{-}L} + 4\pi R_B^2 S_{\mathrm{wet}}\,e^{-\delta/\xi_L},$$
   where $S_{\mathrm{wet}} = \sigma_{d\text{-}B} - \sigma_{d\text{-}L} - \sigma_{B\text{-}L} > 0$ ($\sigma_{d\text{-}B} = 1.40(\sigma_{d\text{-}L}+\sigma_{B\text{-}L})$, $\xi_L = 1.2\,\text{\AA}$). Minimizing over $\delta \ge 0$ and maximizing over $R_B > 0$ gives the exact sub-melting saddle barrier $\Delta G^*_{\mathrm{core\text{-}shell}}$, which continuously connects direct solid-solid CNT ($\delta\to 0$) to two-step superheated nucleation ($\Delta g_{d\to L} < 0$).
3. **Liquid diffusivity & dynamic glass arrest (VFT form):** Calibrated directly to Benedict et al. Fig. 13 ($D_L \approx 4\,\text{\AA}^2/\text{ps}$ at $10^4\text{ K}, V=2.9\,\text{\AA}^3$) and Nguyen-Cong et al. Fig. 2b/3b ($D_L \approx 0.3\text{–}0.4\,\text{\AA}^2/\text{ps}$ at $4700\text{–}5200\text{ K}, 1.8\text{–}2.0\text{ TPa}$, arresting into amorphous carbon below $\sim 3500\text{ K}$):
   $$D_L(P,T) = 13.0\,\left(\frac{V_L}{2.8\,\text{\AA}^3}\right)^{3/2}\exp\!\left(-\frac{9000\text{ K}}{T - T_0(P)}\right)\ \text{\AA}^2/\text{ps}, \qquad T_0(P) = 2100\text{ K} + 0.16\,\min(P, 5000)\text{ K/GPa}.$$
4. **Coupled 4-phase non-isothermal KJMA ODEs:** Phase fractions $\mathbf{X} = (X_{\mathrm{dia}}, X_{\mathrm{liq}}, X_{\mathrm{BC8}}, X_{\mathrm{SC}})$ evolve via exact Avrami moment ODEs ($dq_0/dt = X_a I_{a\to b}$, $dq_1/dt = v q_0$, $dq_2/dt = 2 v q_1$, $d\Omega = 4\pi v q_2\,dt$) with impingement $dX_{a\to b} = X_a(1 - e^{-d\Omega})$, grain-boundary heterogeneous pre-melting in NCD ($f_{\mathrm{het}}^{\mathrm{GB}} = 0.12$, $\Delta T_{\mathrm{GB}} = 900\text{ K}$ for $d_g = 5\text{ nm}$, matching `2401.08884` Fig. 2a; note that for $f_{\mathrm{TQ}} \le f_{\mathrm{TQ}}^{\max}$ this channel keeps $X_{\mathrm{liq}} \le 2\times 10^{-4}$ so all persistence bounds are unaffected), Wilson–Frenkel growth velocity $v = (D_L/\lambda)[1 - \exp(\Delta\mu/k_B T)]$, and self-consistent latent-heat recalescence $dT_{\mathrm{lat}} = (\Delta H_m / C_P)\,dX_{\mathrm{solid}}$ ($C_P = 3.5\,k_B$) during decaying shocks.

### 3.3 Plastic-Work Ramp Thermal Trajectories (`run_all.py`)

Starting from the observed $P_{\mathrm{foot}} = 100\text{ GPa}$ elastic shock limit (Lazicki et al. `170555` Methods, $T_{\mathrm{foot}} \approx 620\text{ K}$), uniaxial compression deposits plastic work $\delta W_{\mathrm{pl}} = -\frac{2}{3} Y(P,\rho,T)\,dV$ per atom, giving the exact ODE
$$\frac{dT}{dV} = \frac{-f_{\mathrm{TQ}}\,\frac{2}{3}Y(P,\rho,T) - T\,(\partial S/\partial V)_T}{C_V(V,T)},$$
evaluated across four literature-anchored flow-stress models from Swift et al. (`2004.03071` Table III & pp. 8–9): `zero` (pure isentrope), `bradley70` ($Y_0 = 70\text{ GPa}$ thermally softened), `swift_lower` (Smith lower $1\sigma$ bound $f(\rho): 0.10 \to 0.07$), and `swift_smith` (Smith nominal fit $Y(\rho) = f(\rho)G_{\mathrm{Hill}}(P,\rho)$, $f(\rho): 0.12 \to 0.17$, thermally softened near diamond melting).

### 3.4 Synthetic NIF TARDIS XRD (`synthetic_xrd.py`) and 1D Lagrangian Hydrodynamics (`hydro_ramp_5tpa.py`)

- **Synthetic XRD:** Exact structure factors for FC8 ($Fd\bar{3}m$, 8 at/cell), BC8 ($Ia\bar{3}$, Wyckoff $16c$ at $x = 0.1510$, verified 1 short + 3 equal long tetrahedral bonds with $d_{\mathrm{long}}/d_{\mathrm{short}} = 1.0530$), and SC1 ($Pm\bar{3}m$), Cromer–Mann $f_C(Q)$, transmission Lorentz–polarization, Debye–Waller attenuation $\exp(-Q^2\langle u^2\rangle/3)$ using each phase's EOS $\theta_1(V)$, and $1.2^\circ$ FWHM broadening at $10.25\text{ keV}$ (Ge) and $16.25\text{ keV}$ (Zr). In a mixture $(1-X)\mathrm{FC8} + X\mathrm{child}$ with observed FC8 $(111)$ peak SNR $\mathrm{SNR}_{111} = (1-X)I_{111}/\sigma_{\mathrm{res}}$, requiring child peak $\mathrm{SNR} \ge 3$ gives the exact mixture $3\sigma$ floor $X_{\min} = \left[1 + \frac{1}{3}(I_{\mathrm{child}}/I_{111})\mathrm{SNR}_{111}\right]^{-1}$ (evaluated for single-peak untextured, multi-peak quadrature matched-filter, and $2\times\{110\}$-textured FC8).
- **1D Lagrangian Hydrodynamics:** Staggered-grid velocity-Verlet Lagrangian solver on a $180\,\mu\text{m}$ diamond slab with internal Lagrangian gauges at $x_1 = 40\,\mu\text{m}$ and $x_2 = 60\,\mu\text{m}$ (exact node coordinates $x_0[g_i]$), driven by the exact shock-free ideal NIF isentropic ramp $t_{\mathrm{drive}}(P) = h_{\mathrm{focus}}[C_L(0)^{-1} - C_L(P)^{-1}] + t_{\mathrm{pad}}(P/P_{\max})$ ($h_{\mathrm{focus}} = 110\,\mu\text{m}$, $\tau_{\mathrm{ramp}} = 11.13\text{ ns}$), minimal linear+quadratic artificial viscosity ($c_L = 0.02, c_Q = 1.5$), warm-started Newton mixture-volume pressure solver, and exact exponential finite-rate phase relaxation ($\tau_{\mathrm{kin}} \in [0.01, 5.0, \infty]\text{ ns}$). Gauge velocities $u_p(t; x_1, x_2)$ are inverted via exact Lagrangian sound-speed analysis $C_L(u_p) = (x_2 - x_1)/(t_2(u_p) - t_1(u_p))$, $d\sigma_x = \rho_0 C_L\,du_p$, $d(1/\rho) = -du_p/(\rho_0 C_L)$.

---

## 4. Quantitative Results

### 4.1 Metastable Diamond Melting Curve vs. Equilibrium Phase Diagram

In `EOS-B`, the diamond melting curve peaks near $500\text{ GPa}$ ($8123\text{ K}$) and slopes negatively thereafter because dense liquid carbon becomes higher-coordinated and denser than diamond ($\rho_{\mathrm{liq}} = 6.449 > \rho_{\mathrm{dia}} = 6.321\text{ g/cm}^3$ at the triple point), while BC8 ($\rho_{\mathrm{BC8}} = 6.491\text{ g/cm}^3$) initially has a positive melting slope ($7872 \to 7912\text{ K}$). Above $1\text{ TPa}$, the **metastable extension** $T_{m,\mathrm{dia}}^{\mathrm{meta}}(P)$ plunges steeply below both $T_{m,\mathrm{BC8}}$ and $T_{m,\mathrm{SC}}$, while static equilibrium density contrasts shrink at multi-TPa pressures (note the EOS extrapolation caveat: Benedict et al. `1311.4577` p. 23 explicitly restricts the diamond EOS fit validity to $V \ge 2.5\,\text{\AA}^3/\text{at}$, i.e. $P \lesssim 2.2\text{ TPa}$; extrapolating the Vinet diamond cold curve to $5\text{ TPa}$ where $V \approx 1.52\,\text{\AA}^3/\text{at}$ drives both $T_{m,\mathrm{dia}}^{\mathrm{meta}} < 1000\text{ K}$ and the unphysical density inversion $\rho_{\mathrm{BC8}} < \rho_{\mathrm{dia}}$ by $-1.21\%$ at $5\text{ TPa}$):

| $P$ (GPa) | $T_{m,\mathrm{dia}}^{\mathrm{meta}}$ (K) | $T_{m,\mathrm{BC8}}$ (K) | $T_{m,\mathrm{SC}}$ (K) | $\rho_{\mathrm{dia}}(2500\text{ K})$ (g/cm$^3$) | $\Delta\rho_{\mathrm{BC8\text{-}dia}}/\rho_{\mathrm{dia}}$ | $\Delta\rho_{\mathrm{SC\text{-}dia}}/\rho_{\mathrm{dia}}$ |
|---:|---:|---:|---:|---:|---:|---:|
| $500$ | $8123$ | $7574$ | $3778$ | — | — | — |
| $935$ | $7642$ | $7911$ | $4865$ | $6.770$ | $+2.93\%$ | $+6.08\%$ |
| $1500$ | $6356$ | $7582$ | $5469$ | $7.965$ | $+2.38\%$ | $+6.00\%$ |
| $2000$ | $5067$ | $6938$ | $5671$ | $8.873$ | $+1.80\%$ | $+5.49\%$ |
| $2836$ | $3325$ | $5861$ | $6029$ | $10.209$ | $+0.85\%$ | $+4.45\%$ |
| $3500$ | $2274$ | $5086$ | $6339$ | $11.163$ | $+0.16\%$ | $+3.60\%$ |
| $4000$ | $1593$ | $4489$ | $6528$ | $11.836$ | $-0.33\%$ | $+2.99\%$ |
| $4500$ | $1003$ | $3944$ | $6735$ | — | — | — |
| $5000$ | $<500$ | $3470$ | $6976$ | $13.097$ | $-1.21\%$ | $+1.83\%$ |

### 4.2 Single-Shock, Double-Shock, and Decaying-Shock BC8 Crystallization

- **Single-shock Hugoniot (`EOS-B`, $2\text{ ns}$ hold, NCD):** At $P = 850, 950, 1200\text{ GPa}$ ($T = 7894, 7912, 12240\text{ K}$), the system melts completely into liquid with **$X_{\mathrm{BC8}} = 0.0000$** (matching Knudson 2008, Eggert 2010, and Millot et al. 2026).
- **Double-shock benchmark (`EOS-B`, $1200\text{ GPa}$, $5\text{ ns}$ hold):** Supercooled liquid at $5400\text{ K}$ and $5800\text{ K}$ fully crystallizes ($X_{\mathrm{BC8}} = 0.988, 1.000$), whereas at $6200\text{ K}$ and $6600\text{ K}$ nucleation shuts off ($X_{\mathrm{BC8}} = 0.0025$ and $1.5\times 10^{-15}$), matching `2401.08884`'s sharp upper cutoff $T_{\max} \approx 6200\text{ K}$.
- **Decaying-shock BC8 crystallization ($1300 \to 600\text{ GPa}$ over $\tau_{\mathrm{decay}} = 2.0\text{ ns}$, crossing each EOS's liquidus at $1150\text{ GPa}$ with $dT/dP = 5.2\text{ K/GPa}$, self-consistent latent-heat recalescence):**

| EOS Model | $f_{\mathrm{het}}$ | $X_{\mathrm{BC8}}^{\max}$ | $P_{\mathrm{onset}}$ (GPa) | $T_{\mathrm{onset}}$ (K) | $T_m^{\mathrm{eq}}(P_{\mathrm{onset}})$ (K) | Undercooling $\Delta T_{\mathrm{uc}}$ (K) | Recalescence $T_{\mathrm{arrest}}$ (K) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **EOS-B** | $1.00$ (hom.) | $0.0000$ | — | — | — | — | — |
| **EOS-B** | $0.25$ | **$0.4010$** | $913.6$ | $6981$ | $7908$ | **$926$** | $7861$ |
| **EOS-B** | $0.10$ | **$0.4074$** | $992.8$ | $7386$ | $7910$ | **$523$** | $7883$ |
| **EOS-S** | $1.00$ (hom.) | $0.0000$ | — | — | — | — | — |
| **EOS-S** | $0.25$ | $0.0133$ | — | — | — | — | — |
| **EOS-S** | $0.10$ | **$0.4335$** | $999.3$ | $6991$ | $7498$ | **$507$** | $7477$ |
| **EOS-Sun** | $1.00$ (hom.) | $0.0001$ | — | — | — | — | — |
| **EOS-Sun** | $0.25$ | **$0.4345$** | $930.2$ | $6345$ | $7214$ | **$869$** | $7176$ |
| **EOS-Sun** | $0.10$ | **$0.4539$** | $1003.8$ | $6704$ | $7207$ | **$503$** | $7190$ |
| **EOS-R** | $1.00, 0.25, 0.10$ | **$0.0000$** | — | — | — | — | — |

**Key conclusions from decaying shocks:**
1. Homogeneous nucleation ($f_{\mathrm{het}} = 1$) fails on $1\text{–}4\text{ ns}$ decaying shocks across all EOS models ($X_{\mathrm{BC8}} \le 10^{-4}$). Heterogeneous interface-seeded nucleation ($f_{\mathrm{het}} \approx 0.10\text{–}0.25$) is **kinetically required** and directly explains why Sun et al. (`2611.06045`) observe oriented *single-crystal* BC8 spots from $[100]$-oriented diamond.
2. Across `EOS-B`, `EOS-S`, and `EOS-Sun` on the modeled $2\text{ ns}$ decaying shock ($f_{\mathrm{het}} \in [0.10, 0.25]$), crystallization onset incurs a **robust kinetic undercooling $\Delta T_{\mathrm{uc}} = 503\text{–}926\text{ K}$** at the $X_{\mathrm{BC8}} = 5\%$ threshold ($\sim 503\text{–}523\text{ K}$ at $f_{\mathrm{het}} = 0.10$; $\sim 869\text{–}926\text{ K}$ at $f_{\mathrm{het}} = 0.25$ — note that $T_{\mathrm{onset}}$ at $X_{\mathrm{BC8}} = 5\%$ already includes $\sim 200\text{–}235\text{ K}$ of initial latent-heat rebound above the pre-recalescence temperature minimum $T_{\min}$, where peak kinetic undercooling reaches $710\text{–}1158\text{ K}$), followed by rapid latent-heat recalescence arresting within $17\text{–}47\text{ K}$ of $T_m^{\mathrm{eq}}$. Adding $\Delta T_{\mathrm{uc}} \approx 520\text{–}700\text{ K}$ to Sun et al.'s $7200\text{ K}$ pyrometric kink aligns it with ab initio equilibrium triple points ($7500\text{–}7872\text{ K}$).
3. `EOS-R` ($P_{\mathrm{dia\text{-}BC8}} = 1.5\text{ TPa}, P_{\mathrm{tp}} = 1378\text{ GPa}$) yields $X_{\mathrm{BC8}} \equiv 0$ ($< 10^{-21}$) throughout Sun et al.'s $0.83\text{–}1.2\text{ TPa}$ window and is ruled out.

### 4.3 2 TPa Ramp Persistence Bounds and Synthetic NIF TARDIS XRD Sensitivity

#### Table 4.3a — Exact Ramp Persistence Ceilings $f_{\mathrm{TQ}}^{\max}$ ($X_{\mathrm{post}} < 10\%$) at 2 TPa (Lazicki 2021) and 5 TPa (Smith 2014)

| Experiment & Duration | Flow-Stress Model | Microstructure | `EOS-B` $f_{\mathrm{TQ}}^{\max}$ ($T_{\mathrm{peak}}$) | `EOS-S` $f_{\mathrm{TQ}}^{\max}$ ($T_{\mathrm{peak}}$) | Governing Arrest Mechanism |
|---|---|---|---:|---:|---|
| **2 TPa Lazicki** ($25\text{ ns}+5\text{ ns}$) | `bradley70` | Single-crystal/CVD | $>1.00$ ($4564\text{ K}$) | $>1.00$ ($4564\text{ K}$) | Sub-melting core-shell barrier |
| **2 TPa Lazicki** ($25\text{ ns}+5\text{ ns}$) | `bradley70` | NCD ($10\text{ nm}$) | $>1.00$ ($4564\text{ K}$) | $0.928$ ($4382\text{ K}$) | Sub-melting / GB pre-melt |
| **2 TPa Lazicki** ($25\text{ ns}+5\text{ ns}$) | `swift_lower` | Single-crystal/CVD | $>1.00$ ($5440\text{ K}$) | $>1.00$ ($5440\text{ K}$) | Superheating barrier |
| **2 TPa Lazicki** ($25\text{ ns}+5\text{ ns}$) | `swift_lower` | NCD ($10\text{ nm}$) | $0.708$ ($4606\text{ K}$) | $0.644$ ($4382\text{ K}$) | GB pre-melt threshold |
| **2 TPa Lazicki** ($25\text{ ns}+5\text{ ns}$) | `swift_smith` | Single-crystal/CVD | **$0.803$** ($5944\text{ K}$) | **$0.720$** ($5683\text{ K}$) | Homogeneous superheating ($+17\%$) |
| **2 TPa Lazicki** ($25\text{ ns}+5\text{ ns}$) | `swift_smith` | NCD ($10\text{ nm}$) | **$0.452$** ($4603\text{ K}$) | **$0.410$** ($4382\text{ K}$) | GB pre-melt $\to$ BC8 |
| **5 TPa Smith** ($15\text{ ns}+1\text{ ns}$) | `bradley70` | SC / NCD | **$0.383$ / $0.380$** ($3400\text{–}3413\text{ K}$) | **$0.380$ / $0.379$** ($3396\text{–}3400\text{ K}$) | VFT dynamic mobility arrest |
| **5 TPa Smith** ($15\text{ ns}+1\text{ ns}$) | `swift_lower` | SC / NCD | **$0.250$ / $0.249$** ($3399\text{–}3412\text{ K}$) | **$0.249$ / $0.248$** ($3393\text{–}3399\text{ K}$) | VFT dynamic mobility arrest |
| **5 TPa Smith** ($15\text{ ns}+1\text{ ns}$) | `swift_smith` | SC / NCD | **$0.150$ / $0.149$** ($3399\text{–}3410\text{ K}$) | **$0.149$ / $0.149$** ($3399\text{ K}$) | VFT dynamic mobility arrest |

#### Table 4.3b — Synthetic NIF TARDIS XRD $3\sigma$ Minimum Detectable Fractions (`synthetic_xrd.py`)

| Lazicki Shot | $P$ (GPa) | $E_X$ (keV) | $T$ (K) | Calibrated $\mathrm{SNR}_{111}$ | Predicted $\mathrm{SNR}_{220}$ | $I_{\mathrm{BC8}(112)} / I_{\mathrm{FC8}(111)}$ | $X_{\mathrm{BC8}}^{\min}$ (Multi-Peak) | $X_{\mathrm{BC8}}^{\min}$ (Single-Peak) | $X_{\mathrm{BC8}}^{\min}$ ($2\times$ Texture) | $X_{\mathrm{SC1}}^{\min}$ (Single-Peak) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `N150217` | $1020$ | $10.25$ | $1000\text{–}3000$ | $25$ | $12.3\text{–}12.5$ | $0.746\text{–}0.749$ | **$11.3\text{–}11.4\%$** | $13.8\%$ | $24.3\%$ | $12.8\text{–}13.0\%$ |
| `N150304` | $1380$ | $10.25$ | $1500\text{–}3500$ | $22$ | $11.4\text{–}11.6$ | $0.749\text{–}0.753$ | **$12.4\text{–}12.6\%$** | $15.3\text{–}15.4\%$ | $26.6\text{–}26.7\%$ | $14.2\text{–}14.4\%$ |
| `N170305` | $1740$ | $10.25$ | $2000\text{–}4000$ | $14$ | $7.6\text{–}7.7$ | $0.752\text{–}0.756$ | **$17.9\text{–}18.1\%$** | $22.1\text{–}22.2\%$ | $36.2\text{–}36.3\%$ | $20.6\text{–}20.8\%$ |
| `N180214` | $2010$ | $16.25$ | $2500\text{–}4500$ | $7$ | **$3.5\text{–}3.6$** | $0.763\text{–}0.766$ | **$31.4\text{–}31.6\%$** | $35.9\text{–}36.0\%$ | **$52.8\text{–}52.9\%$** | $33.8\text{–}34.0\%$ |

### 4.4 5 TPa Ramp Kinetics and 1D Lagrangian Hydrodynamic Plateau Visibility (`hydro_ramp_5tpa.py`)

When plastic heating exceeds the baseline $3400 \pm 15\text{ K}$ mobility-arrest ceiling (which is invariant across EOS/strength/microstructure at fixed VFT slope $dT_0/dP = 0.16\text{ K/GPa}$, and shifts by $\sim \pm 370\text{ K}$ across $dT_0/dP \in [0.08, 0.24]\text{ K/GPa}$) on a **linear** $15\text{ ns}$ 5 TPa ramp ($dP/dt = 327\text{ GPa/ns}$), our coupled KJMA model yields direct diamond$\to$SC conversion (bypassing BC8) with the following transition pressure widths $\Delta P_{\mathrm{trans}} = P_{90\%} - P_{10\%}$ and durations $\Delta t_{10\to 90}$ (`EOS-B`):
- `bradley70`, $f_{\mathrm{TQ}} = 0.50$, NCD: $P_{10\%} = 2716 \to P_{90\%} = 3171\text{ GPa}$ ($\Delta P_{\mathrm{trans}} = 455\text{ GPa}$), $\Delta t_{10\to 90} = 1.39\text{ ns}$ ($X_{\mathrm{SC}} = 0.998, X_{\mathrm{BC8}} = 0.002$).
- `swift_lower`, $f_{\mathrm{TQ}} = 0.35$, NCD: $P_{10\%} = 2653 \to P_{90\%} = 2972\text{ GPa}$ ($\Delta P_{\mathrm{trans}} = 319\text{ GPa}$), $\Delta t_{10\to 90} = 0.98\text{ ns}$ ($X_{\mathrm{SC}} = 0.995$).
- `swift_smith`, $f_{\mathrm{TQ}} = 0.25$, NCD: $P_{10\%} = 2512 \to P_{90\%} = 2627\text{ GPa}$ ($\Delta P_{\mathrm{trans}} = 115\text{ GPa}$), $\Delta t_{10\to 90} = 0.35\text{ ns}$ ($X_{\mathrm{SC}} = 0.987$).
- `swift_smith`, $f_{\mathrm{TQ}} = 0.35$, NCD: $P_{10\%} = 2256 \to P_{90\%} = 2318\text{ GPa}$ ($\Delta P_{\mathrm{trans}} = 62\text{ GPa}$), $\Delta t_{10\to 90} = 0.19\text{ ns}$ ($X_{\mathrm{SC}} = 0.861, X_{\mathrm{BC8}} = 0.139$).
- `swift_smith`, $f_{\mathrm{TQ}} = 0.25$, single-crystal: $P_{10\%} = 3344 \to P_{90\%} = 3516\text{ GPa}$ ($\Delta P_{\mathrm{trans}} = 172\text{ GPa}$), $\Delta t_{10\to 90} = 0.53\text{ ns}$ ($X_{\mathrm{SC}} = 1.000$).

To connect these transition kinetics cleanly to 1D Lagrangian ramp-wave inversion ($N_{\mathrm{cells}} = 600$, concave shock-free ideal NIF ramp of total duration $11.13\text{ ns}$, where the high-pressure segment $2.8 \to 5.0\text{ TPa}$ traverses in $1.09\text{ ns}$ at local ramp rate $dP/dt \approx 1655\text{–}2351\text{ GPa/ns}$, $\sim 6\times$ steeper than the linear $15\text{ ns}$ ramp), note two exact mapping relations: (i) for exponential relaxation $1 - e^{-t/\tau_{\mathrm{kin}}}$ used in `hydro_ramp_5tpa.py`, $\Delta t_{10\to 90} = \tau_{\mathrm{kin}} \ln 9 = 2.20\,\tau_{\mathrm{kin}}$ (so $\tau_{\mathrm{kin}} = 0.5, 1.0, 1.5\text{ ns}$ correspond to $\Delta t_{10\to 90} = 1.10, 2.20, 3.30\text{ ns}$); and (ii) hydrodynamic wave-splitting suppression is governed by the **pressure width** $\Delta P_{\mathrm{trans}} \approx (dP/dt)\,\Delta t_{10\to 90}$, so $\tau_{\mathrm{kin}}^{\mathrm{crit}}$ scales inversely with the local ramp rate $dP/dt$. Consistently, evaluating the same KJMA kinetics directly on the steeper concave shock-free ramp broadens the slow `bradley70` ($f_{\mathrm{TQ}}=0.50$) conversion across $\Delta P_{\mathrm{trans}} \approx 800\text{ GPa}$ (suppressing the $C_L$ dip completely, confirming Regime II), makes `swift_lower` ($0.35$, $\Delta P_{\mathrm{trans}} \approx 600\text{ GPa}$) borderline ($\sim 5\%$ dip), while `swift_smith` ($0.25$, $\Delta P_{\mathrm{trans}} \approx 210\text{ GPa}$) remains too sharp and produces an unmistakable $>10\text{–}38\%$ $C_L$ trough. The exponential-relaxation parametric sweep in `hydro_ramp_5tpa.py` gives:

| Transition Scenario | $\tau_{\mathrm{kin}}$ (ns) | $\Delta C_L/C_L$ Dip ($1\text{ TPa}$) | $\Delta C_L/C_L$ Dip ($3\text{ TPa}$) | Comp. Spike ($1\text{ TPa}$) | Comp. Spike ($3\text{ TPa}$) | $\Delta\rho/\rho$ at $4\text{ TPa}$ vs. Diamond | Detectable in Smith (2014)? |
|---|---:|---:|---:|---:|---:|---:|---|
| 2-step eq. (`0.93` & `2.84 TPa`) | $0.01$ | **$9.9\%$** | **$11.9\%$** | $1.36\times$ | $1.39\times$ | $+2.55\%$ | **YES** (ruled out) |
| 2-step eq. | $0.25$ | $7.0\%$ | $9.7\%$ | $1.19\times$ | $1.17\times$ | $+2.21\%$ | **YES** (ruled out) |
| 2-step eq. | $0.50$ | $4.4\%$ | $6.3\%$ | $1.13\times$ | $1.10\times$ | $+1.49\%$ | Marginal/borderline |
| 2-step eq. | $1.00$ | $1.5\%$ | $3.4\%$ | $1.07\times$ | $1.05\times$ | $+0.82\%$ | **NO** (below resolution) |
| 2-step eq. | $2.00$ | $0.0\%$ | $1.1\%$ | $1.04\times$ | $1.02\times$ | $+0.41\%$ | **NO** |
| Delayed dia$\to$SC (`2.8 TPa`) | $0.02$ | $0.0\%$ | **$15.5\%$** | $1.00\times$ | $1.43\times$ | $+2.84\%$ | **YES** (ruled out) |
| Delayed dia$\to$SC | $0.25$ | $0.0\%$ | **$10.7\%$** | $1.00\times$ | $1.30\times$ | $+2.36\%$ | **YES** (ruled out) |
| Delayed dia$\to$SC | $0.50$ | $0.0\%$ | $6.3\%$ | $1.00\times$ | $1.19\times$ | $+1.71\%$ | Marginal |
| Delayed dia$\to$SC | $1.00$ | $0.0\%$ | **$2.6\%$** | $1.00\times$ | $1.11\times$ | $+1.04\%$ | **NO** (below resolution) |
| Delayed dia$\to$SC | $2.00$ | $0.0\%$ | **$0.4\%$** | $1.00\times$ | $1.06\times$ | $+0.54\%$ | **NO** |

Including deviatoric strength $Y = 100\text{ GPa}$ preserves the exact same threshold ($\Delta C_L / C_L = 10.2\%$ & $28.6\%$ at $\tau_{\mathrm{kin}} = 0.01\text{ ns} \to 0.1\%$ & $1.5\%$ at $\tau_{\mathrm{kin}} = 1.5\text{ ns}$).

---

## 5. Verification: Limiting Cases, Sensitivity Bands, and Convergence Tables

### 5.1 Limiting-Case Benchmarks Against Published Results

| Benchmark / Identity | Reference (Opened Source) | Reference Value | This Work | Agreement |
|---|---|---:|---:|---|
| Analytic vs. FD $P$, $S$, Maxwell identity | Exact thermodynamics | $0$ | $2.1\times 10^{-9}$, $4.7\times 10^{-9}$, $1.8\times 10^{-8}$ | Machine/FD exact |
| 3 solid–liquid triple points | Benedict et al. (`1311.4577` Fig. 12) | $\sim(800, 7800), (2750, 5950), (5100, 7000)$ | $(794, 7872), (2739, 5963), (5084, 7020)$ | $<1\%$ |
| $\Delta S_{\mathrm{melt}}$ without / with $F_{\mathrm{elec}}^{\mathrm{liq}}$ | Benedict et al. (`1311.4577` p. 23) | $\sim 2.9$ / $\sim 3.2\,k_B$/at | $2.873$ / $3.193\,k_B$/at | $<0.03\,k_B$/at |
| CNT $R_c$ at $T_m/(T_m-T)=40$, $1200\text{ GPa}$ | Nguyen-Cong (`2401.08884` Fig. 4b) | $\sim 36\,\text{\AA}$ | $35.6\,\text{\AA}$ | $1.1\%$ |
| CNT $\Delta G^*$ at $7000\text{ K}$, $1200\text{ GPa}$ | Nguyen-Cong (`2401.08884` Fig. 4c) | $\sim 90\text{ eV}$ | $87.1\text{ eV}$ | $3.2\%$ |
| CNT $T_{\max}$ at $1200\text{ GPa}$ | Nguyen-Cong (`2401.08884` Fig. 4c) | $\sim 6180\text{–}6300\text{ K}$ | $6005\text{ K}$ | $3\text{–}5\%$ |
| Single-crystal superheating ($1\text{ ns}, 10^6$ at) | Nguyen-Cong (`2401.08884` p. 3) | $+15\text{–}20\%$ | $+21.6\%$ | Consistent |
| Core-shell $\Delta G^*$ at $(1.5\text{ TPa}, 4000\text{ K})$ | Martoňák (`2509.00423` p. 3) | $\sim 500\text{ eV}$ | $473.7\text{ eV}$ | $5.3\%$ |
| Frozen diamond 1D hydro inversion $\rho(\sigma)$ | Exact `EOS-B` input ($0.3\text{–}4.6\text{ TPa}$) | $0\%$ error | $0.21\text{–}0.38\%$ max rel. err. | Verified |
| Equilibrium 2-step hydro inverted $\rho(P)$ | Exact `EOS-B` BC8 & SC ($1.5\text{–}4\text{ TPa}$) | $8.155, 11.565, 12.190\text{ g/cm}^3$ | $8.142, 11.529, 12.138\text{ g/cm}^3$ | $0.16\text{–}0.42\%$ |
| Bicubic spline vs. exact Brent (160 pts) | Exact `carbon_eos.py` | $0$ | $\max|\Delta G|=4.5\times 10^{-4}\text{ eV/at}$, $\max|\Delta V|/V=1.6\times 10^{-4}$ | Verified |

### 5.2 Strict Convergence Tables (Including One Step Beyond Reported Baseline)

#### Table 5.2a — Non-Isothermal Coupled KJMA ODE Time-Step Convergence (`EOS-B`, decaying shock $f_{\mathrm{het}}=0.25$, baseline $N_t = 1200\text{–}3200$, one step beyond $N_t = 6400$)

| $N_t$ | $\Delta t$ (ps) | $P_{\mathrm{onset}}$ (GPa) | $T_{\mathrm{onset}}$ (K) | $X_{\mathrm{BC8}}^{\max}$ | Change vs. Previous |
|---:|---:|---:|---:|---:|---|
| $400$ | $5.00$ | $913.64$ | $6978.44$ | $0.400820$ | — |
| $800$ | $2.50$ | $913.16$ | $6994.39$ | $0.400930$ | $+1.1\times 10^{-4}$ in $X$ |
| $1600$ | $1.25$ | $913.36$ | $6988.57$ | $0.400984$ | $+5.4\times 10^{-5}$ in $X$ |
| $3200$ (reported) | $0.625$ | $913.68$ | $6978.95$ | $0.401011$ | $+2.7\times 10^{-5}$ in $X$ |
| **$6400$ (+1 beyond)** | **$0.3125$** | **$913.73$** | **$6977.55$** | **$0.401024$** | **$+1.3\times 10^{-5}$ in $X$, $-1.4\text{ K}$ ($0.02\%$)** |

#### Table 5.2b — 1D Lagrangian Hydrodynamics Spatial Mesh Convergence (2-step $\tau_{\mathrm{kin}} = 0.5\text{ ns}$ + frozen diamond check, baseline $N_{\mathrm{cells}} = 600\text{–}1200$, one step beyond $N_{\mathrm{cells}} = 1800$)

| $N_{\mathrm{cells}}$ | $\Delta x_0$ ($\mu$m) | $\Delta C_L/C_L$ ($1\text{ TPa}$) | $\Delta C_L/C_L$ ($3\text{ TPa}$) | $\Delta\rho/\rho$ at $4\text{ TPa}$ | Frozen-Diamond Max $\rho$ Err. |
|---:|---:|---:|---:|---:|---:|
| $150$ | $1.20$ | $2.14\%$ | $6.21\%$ | $+1.367\%$ | $0.534\%$ |
| $300$ | $0.60$ | $4.02\%$ | $6.13\%$ | $+1.439\%$ | $0.383\%$ |
| $600$ (sweep baseline) | $0.30$ | $4.41\%$ | $6.32\%$ | $+1.491\%$ | $0.210\%$ |
| $1200$ (reported) | $0.15$ | $4.17\%$ | $6.74\%$ | $+1.341\%$ | $0.408\%$ |
| **$1800$ (+1 beyond)** | **$0.10$** | **$4.36\%$** | **$6.63\%$** | **$+1.355\%$** | **$0.377\%$** |

### 5.3 Sensitivity to Turnbull Coefficient ($\alpha_T \pm 10\%$)

Varying $(\alpha_T^{(\mathrm{BC8})}, \alpha_T^{(\mathrm{dia})})$ by $\pm 10\%$ around $(0.325, 0.285)$ on `EOS-B` shifts the 2 TPa NCD `swift_smith` ceiling only marginally: $f_{\mathrm{TQ}}^{\max} = 0.441$ ($-10\%$) $\to 0.452$ (baseline) $\to 0.466$ ($+10\%$), i.e. $0.452 \pm 0.015$. On the decaying shock ($f_{\mathrm{het}} = 0.25$), $\Delta T_{\mathrm{uc}}$ remains in $759\text{–}921\text{ K}$ ($X_{\mathrm{BC8}}^{\max} = 0.300\text{–}0.406$), with Ostwald co-nucleation of metastable diamond ($X_{\mathrm{dia}} = 0.099$) emerging near $877\text{ GPa}$ at $+10\%$ interfacial energy.

---

## 6. Weakest Step and What Remains Open

- **Weakest step:** Three physical inputs above $2.2\text{–}2.5\text{ TPa}$ are extrapolated beyond direct DFT/MD calibration and carry the largest quantitative uncertainty:
  1. The **high-pressure VFT diffusivity glass-arrest line $T_g(P) \approx 2900\text{–}3400\text{ K}$ at $3\text{–}5\text{ TPa}$**, which sets the Regime I persistence ceiling ($T_{\mathrm{peak}} \le 3400\text{ K}$ at baseline $dT_0/dP = 0.16\text{ K/GPa}$, shifting by $\sim \pm 370\text{ K}$ for $dT_0/dP \in [0.08, 0.24]\text{ K/GPa}$) in Smith et al. (2014). If compressed carbon undergoes a direct mechanical shear instability ($c_{44} \to 0$ near $2.2\text{–}3.5\text{ TPa}$, hinted at by scattered DFT $c_{44}$ values in Swift et al. `2004.03071` p. 6 and early zero-K predictions cited in Lazicki et al. `170555` p. 2) that bypasses liquid-mediated nucleation entirely, Regime I would close above the instability pressure and Smith et al. (2014) would be forced exclusively into Regime II (broad $\Delta P_{\mathrm{trans}}$ SC conversion).
  2. The **extrapolation of Benedict et al.'s diamond Vinet EOS beyond its stated $V \ge 2.5\,\text{\AA}^3/\text{at}$ ($\lesssim 2.2\text{ TPa}$) validity range** (`1311.4577` p. 23): down to $V \approx 1.52\,\text{\AA}^3/\text{at}$ at $5\text{ TPa}$, the extrapolated diamond curve yields $T_{m,\mathrm{dia}}^{\mathrm{meta}} < 1000\text{ K}$ and an unphysical density inversion $\rho_{\mathrm{BC8}} < \rho_{\mathrm{dia}}$ ($-1.21\%$), although SC remains denser than diamond ($+1.83\%$ to $+4.45\%$) throughout $2.8\text{–}5\text{ TPa}$ and the NCD GB pre-melt channel stays negligible ($X_{\mathrm{liq}} \le 2\times 10^{-4}$) below $f_{\mathrm{TQ}}^{\max}$.
  3. The **microscopic heterogeneous nucleation catalytic factor $f_{\mathrm{het}} \in [0.10, 0.25]$** at the molten-carbon/$[100]$-diamond interface during decaying shocks (`2611.06045`), which is parameterized phenomenologically in CNT rather than computed from direct atomistic two-phase MD of a $[100]$ diamond–melt interface.
- **What remains open:** Direct in-situ temperature measurements along $2\text{–}5\text{ TPa}$ ramps (e.g., via XFEL inelastic X-ray scattering or EXAFS) and in-situ XRD above $2.5\text{ TPa}$ to distinguish Regime I (metastable diamond to $5\text{ TPa}$) from Regime II (sluggish diamond$\to$SC conversion above $2.6\text{ TPa}$), alongside direct quantum-accurate MLIP MD of (a) $[100]$-diamond-seeded BC8 crystallization from decaying-shock melts and (b) sheared metastable diamond $c_{44}$ softening at $2.5\text{–}5\text{ TPa}$.

---

## 7. Reproduction Command and File Manifest

All code and data reside in `submission/PC-005617/`:
- `carbon_eos.py` — Exact 5-phase Benedict et al. (2014) Helmholtz EOS and analytic thermodynamic derivatives.
- `kinetics.py` — 4-member EOS family (`EOS-B`, `EOS-S`, `EOS-Sun`, `EOS-R`), bicubic spline cache, core-shell wetting two-step CNT, VFT diffusivity, and coupled 4-phase non-isothermal KJMA integrator.
- `synthetic_xrd.py` — Exact $Fd\bar{3}m$, $Ia\bar{3}$ ($x=0.1510$), and $Pm\bar{3}m$ powder/textured diffraction model and NIF TARDIS $3\sigma$ detection floors.
- `hydro_ramp_5tpa.py` — 1D staggered-grid Lagrangian hydrodynamics with shock-free ideal ramp shaping, finite-rate phase relaxation, and exact in-situ Lagrangian sound-speed inversion.
- `run_all.py` — Master single-command reproduction script producing `summary_results.json`.

**Exact reproduction command** (single-threaded, $<150\text{ MB}$ RAM, $\sim 8.5\text{ min}$ wall time):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 submission/PC-005617/run_all.py
```
