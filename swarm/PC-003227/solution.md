# Unified Multi-Reservoir Solution to the Origin of Metal and Isotope Enhancements in Galactic Cosmic-Ray Sources (PC-003227)

## 1. Executive Summary and Main Quantitative Results

We investigate the astrophysical origin of elemental and isotopic enhancements in Galactic cosmic-ray sources (GCRSs) by constructing a unified, self-consistent four-reservoir model—combining **hot superbubble (SB) plasma**, **warm interstellar medium (WNM/WIM)**, **massive-star wind termination shocks (WTSs)**, and **refractory dust grains (ISM dust, thermally sputtered SB dust, and freshly condensed CCSN/WR ejecta dust)**—coupled to:
1. A self-consistent Galactic leaky-box spallation solver with Bethe–Bloch ionization losses and Gleeson–Axford modulation inverting live CRDB v4 space-mission isotopic data (ACE-CRIS & Ulysses-HET, 9 stable isotopic ratios from Ne to Ni) with full correlated cross-section and grammage uncertainty propagation;
2. A stationary spherical advection–diffusion–spallation boundary-value solver for compact star-cluster cavities (Blasi & Morlino 2024, MNRAS 527, 8118, arXiv:2307.11663);
3. A size-resolved bimodal (THEMIS/MRN) thermal dust sputtering model in hot SB plasma coupled to Ellison et al. (1997) grain acceleration timescales;
4. Official INAF ORFEO Limongi & Chieffi (2018, ApJS 237, 13, arXiv:1805.09640) solar-metallicity stellar yields (Set R, Set I, Set F, and all 27 time-resolved wind trajectories weighted by instantaneous mechanical wind power following Voss et al. 2009), alongside Geneva Wolf–Rayet benchmarks (Meynet & Maeder 2005); and
5. All 27 primary/mostly-primary elemental GCR source abundances (H–Zr; Tatischeff et al. 2021, MNRAS 508, 1321, arXiv:2106.15581, Table 3), the Peron et al. (2024, Nature Astronomy, arXiv:2407.07509) Vela young star-cluster gamma-ray prior ($x_w \sim 1\text{--}10\%$), and the independent radioactive clocks $^{60}\text{Fe}/^{56}\text{Fe}$ (Binns et al. 2016) and $^{59}\text{Ni}/^{60}\text{Ni}$ (Wiedenbeck et al. 1999).

Our four principal new findings directly resolve the major open questions left unaddressed by Tatischeff et al. (2021):

1. **Exact Analytic Upper-Bound Theorem on $^{58}\text{Fe}/^{56}\text{Fe}$ from Gas-Phase WTS Acceleration**:
   Because preferential refractory dust acceleration ($\epsilon_{\rm eff} = \epsilon_{\rm dust}/\epsilon_{\rm gas} \times F_{\rm Fe} \approx 20$, $f_d(\text{Fe}) = 0.97$) overwhelmingly dilutes gas-phase iron, and because He-burning produces $^{22}\text{Ne}$ $>20\times$ more efficiently than weak $s$-process $^{58}\text{Fe}$ (leaving the nucleosynthetic leverage $(R_{58/56}^{\rm WTS}-1)/(R_{22/20}^{\rm WTS}-R_{22/20}^{\rm GCRS})$ nearly invariant across stellar rotation velocities $v_{\rm rot} = 0, 150, 300\text{ km s}^{-1}$ and even pure WC-phase winds), gas-phase WTS acceleration pegged to $(^{22}\text{Ne}/^{20}\text{Ne})_{\rm GCRS}$ satisfies a strict closed-form upper bound when dust is unenriched ISM dust ($x_d^{\rm ej}=0$, $Z_{\rm src}=Z_\odot$):
   - Under Tatischeff et al. (2021) Eq. (4) ($f_d^{\rm w}(\text{Fe}) = 0.97$), WTS supplies only $f_{\rm Fe}^{\rm WTS} = 0.22\%$ of GCR Fe, giving $R_{58/56} = 1.0019$ (analytic upper bound $1.0021$).
   - Even after correcting WTS to physically dust-free winds ($f_d^{\rm w} = 0$, $n_{\rm cav} = 0$), WTS supplies $f_{\rm Fe}^{\rm WTS} = 6.80\%$ of GCR Fe (Prantzos+2018 LC18 mix), yielding **$R_{58/56} = 1.0590$ (upper bound $1.0691$)**, and across all LC18 rotation models and pure WC-phase winds **$R_{58/56} \le 1.0631$ (upper bound $\le 1.0780$)**—falling $2.3\sigma$ below Binns et al. (2008) ($1.69 \pm 0.27$) and $3.3\sigma$ below our CRDB ACE-CRIS inversion ($1.831 \pm 0.235$). Even under a generous Geneva WR benchmark ($R_{58/56}^{\rm WR} = 4.0\times$, $\epsilon = 20.2$), $R_{58/56} = 1.2162$ (upper bound $1.2566$), and compact-cluster cavity spallation ($n_{\rm cav} = 10\text{ cm}^{-3}$) suppresses this further to $R_{58/56} \le 1.0233$ ($1.0065$ for LC18).

2. **Sharp Upper Bound on Compact Star-Cluster Cavity Density ($n_{\rm cav} \le 1.2\text{ cm}^{-3}$ for Blasi & Morlino Benchmark Geometry)**:
   Solving Blasi & Morlino (2024) Eq. (7) with their Kraichnan diffusion law ($D(p) \propto \beta (p/Z)^{1/2}$, $D_0 = 3\times 10^{26}\text{ cm}^2\text{ s}^{-1}$) and benchmark cluster cavity geometry ($R_s = 24.3\text{ pc}$, $R_b = 139.0\text{ pc}$; Blasi & Morlino Eqs. 2–3) shows that at $n_{\rm cav} = 10\text{ cm}^{-3}$ ($E = 1\text{ GeV/n}$), escape survival drops to $S_{\rm cav}(^{20}\text{Ne}) = 0.09178$ and $S_{\rm cav}(^{56}\text{Fe}) = 0.01713$ ($S_{\rm Fe}/S_{\rm Ne} = 0.1866$). Matching $(^{22}\text{Ne}/^{20}\text{Ne})_{\rm GCRS}$ then forces $x_w = 48.7\%$ (unconstrained, $\Delta\chi^2 = +18.1$) or $47.0\%$ (with Peron+2024 prior, $\Delta\chi^2 = +38.7$ relative to $n_{\rm cav}=0$), violating Peron et al. (2024)'s Vela cluster bound ($x_w \le 10\%$) by $\sim 5\times$. Imposing $x_w \le 10\%$ restricts the mean cavity density of the $^{22}\text{Ne}$-producing WTS population (at the Blasi & Morlino cavity radius and $D_0 = 3\times 10^{26}\text{ cm}^2\text{ s}^{-1}$) to **$n_{\rm cav} \le 1.2\text{ cm}^{-3}$** (95% profile CL with Peron+2024 prior: $n_{\rm cav} \le 0.7\text{ cm}^{-3}$; tightening further for Blasi & Morlino's lower $D_0 = 1.1\times 10^{25}\text{ cm}^2\text{ s}^{-1}$, while relaxing for much smaller cavities such as $R_s = 10\text{ pc}, R_b = 50\text{ pc}$).

3. **Quantitative Resolution of the $^{58}\text{Fe}/^{56}\text{Fe}$ Trilemma via Joint 27-Element + 9-Isotope + $^{60}\text{Fe}$/$^{59}\text{Ni}$ Inference**:
   In the full 8-parameter unified model (M6b, 320,000 multi-chain MCMC draws, $\max\hat{R} = 1.0011$, $\min\text{ESS} = 2976$), all four standard astrophysical mechanisms proposed to elevate $^{58}\text{Fe}/^{56}\text{Fe}$ are tightly clamped by orthogonal elemental and isotopic constraints:
   - **Cure A (Fresh CCSN ejecta dust $x_d^{\rm ej}$)**: Because CCSN ejecta are $\alpha$-enhanced ($\text{Si/Fe} = 3.36\times$, $\text{Mg/Fe} = 1.70\times$, $\text{Ni/Fe} = 2.39\times$) and depleted in $^{29}\text{Si}/^{28}\text{Si}$ ($0.57\times$) and $^{60}\text{Ni}/^{58}\text{Ni}$ ($0.56\times$) in LC18 Set R, the joint fit restricts **$x_d^{\rm ej} < 7.63\%$ (95% CL; median $1.74\%$)** and fresh CCSN iron fraction **$f_{^{56}\text{Fe}}^{\rm ej} < 6.58\%$ (95% CL; median $1.50\%$)**. Using the physically decayed CCSN $^{56}\text{Fe}$ yield (including $0.070\,M_\odot$ of explosive $^{56}\text{Ni} \to ^{56}\text{Fe}$ within 77 days, giving pure-CCSN $(^{60}\text{Fe}/^{56}\text{Fe})_{\rm CCSN} = 8.409\times 10^{-4}$), this Galactic-mean cap predicts undecayed $^{60}\text{Fe}/^{56}\text{Fe} = 1.26\times 10^{-5}$ (68% CI $[3.47\times 10^{-6}, 3.07\times 10^{-5}]$, **95% upper bound $5.53\times 10^{-5}$**)—below Binns et al. (2016)'s central ACE-CRIS measurement $(7.5 \pm 2.9)\times 10^{-5}$ and compatible only with its $-1\sigma$ tail ($\sim 4.6\times 10^{-5}$ at $\Delta t \le 0.70\text{ Myr}$, with only $3.9\%$ of posterior draws exceeding random draws from Binns+2016; conditional $\Delta t = 1.35^{+1.82}_{-1.02}\text{ Myr}$ and $(^{59}\text{Ni}/^{60}\text{Ni})_{\rm prim} = 2.4\times 10^{-8}$, 95% $< 5.2\times 10^{-3} \ll 0.055$ Wiedenbeck+1999 limit). Thus, not only does fresh CCSN dust fail to lift $^{58}\text{Fe}/^{56}\text{Fe}$, its Galactic-mean upper bound independently supports Binns et al. (2016)'s conclusion that the detected $^{60}\text{Fe}$ reflects a *local* nearby OB-association SN enhancement (e.g., Scorpius–Centaurus, $<1\text{ kpc}$) above the Galactic average.
   - **Cure B (Inner-Galaxy metallicity baseline $Z_{\rm src}/Z_\odot$, Prantzos 2012)**: Clamped by solar-to-sub-solar Ulysses-HET $^{25,26}\text{Mg}/^{24}\text{Mg}$ ($0.833 \pm 0.099$, $0.794 \pm 0.097$) and $^{29,30}\text{Si}/^{28}\text{Si}$ ($1.010 \pm 0.095$, $0.964 \pm 0.136$) to **$Z_{\rm src}/Z_\odot = 1.011 \pm 0.064$ (95% CL: $[0.887, 1.137]$)**, ruling out high-$Z$ inner-Galaxy origin for $^{58}\text{Fe}$.
   - **Cure C (Bulk superbubble wind mixing, M1 / Tatischeff Model 2)**: Excluded by $\Delta\chi^2 = +58.6$ over M2 ($\chi^2 = 127.3$ vs $68.7$), forcing $x_w = 93.5\%$, overpredicting N/Ne, and still giving $R_{58/56} = 1.001$.
   - **Cure D (Pure WC-phase WR dust $x_d^{\rm WR}$)**: Clamped to $x_d^{\rm WR} = 0.0\%$ ($\Delta\chi^2 = 0.0$) by C/Fe and $^{25,26}\text{Mg}/^{24}\text{Mg}$ overproduction.
   - Across the entire 8-parameter unified posterior (M6b), **$(^{58}\text{Fe}/^{56}\text{Fe})_{\rm GCRS}/{\rm SS} = 1.100^{+0.075}_{-0.072}$ (95% CL: $[0.965, 1.256]$)**, establishing a robust $2.5\text{--}3.1\sigma$ residual tension with ACE-CRIS ($1.831 \pm 0.235$) that vanishes completely under Ulysses-HET $^{58}\text{Fe}/^{56}\text{Fe}$ ($1.144 \pm 0.38$, reducing $\chi^2$ by $-11.0$ with zero extra parameters). Thus, reconciling all elemental and isotopic GCR observations requires *either* (i) true GCR $^{58}\text{Fe}/^{56}\text{Fe}$ near the Ulysses-HET / lower ACE-CRIS range within experimental and spallation systematics, *or* (ii) a non-standard, $\alpha$-neutral, neutron-rich Fe-selective dust component (such as near-Chandrasekhar / high-density SN Ia iron grains) not present in standard massive-star winds or CCSN ejecta.

4. **Superbubble Thermal Dust Sputtering vs Warm-ISM Dust (Resolving Tatischeff et al. 2021 Sec. 5.3)**:
   Bimodal size-resolved thermal sputtering in hot SB plasma ($T_{\rm SB} \sim 4\text{ MK}$) preferentially destroys small carbonaceous/PAH grains ($a_0 = 1.5\text{ nm}$) while preserving large silicate/Fe grains ($a_0 = 140\text{ nm}$): at $\chi_{\rm sput} \equiv n_H \tau_{\rm SN} = 0.005\text{ cm}^{-3}\text{ Myr}$, $F_{\rm C} = 0.572$ ($f_{d,\rm eff}(\text{C}): 0.57 \to 0.326$) whereas $F_{\rm Fe} = 0.920$. Mild SB sputtering ($\chi_{\rm sput} \approx 0.0045\text{ cm}^{-3}\text{ Myr}$) improves the C/O and C/Fe match ($C_{\rm mod}/C_{\rm obs}: 1.211 \to 0.964$, $\Delta\chi^2_{\rm el} = -1.7$), yielding posterior $\chi_{\rm sput} = 0.0048^{+0.0225}_{-0.0044}\text{ cm}^{-3}\text{ Myr}$ and $F_{\rm C} = 0.58^{+0.37}_{-0.20}$. Heavy sputtering ($\chi_{\rm sput} \ge 0.05\text{ cm}^{-3}\text{ Myr}$) is disfavored both mildly by $\chi^2$ ($\Delta\chi^2 = +1.6\text{ to }+3.2$) and severely by Ellison et al. (1997) acceleration physics: maintaining $\epsilon_{\rm eff} = \epsilon F_{\rm Fe} \approx 19.5$ requires raw $\epsilon \ge 34\text{--}68$, compounding the $t_{\rm SNR}/t_{\rm loss} = 0.167$ injection suppression in tenuous ($n = 0.01\text{ cm}^{-3}$) superbubbles relative to WIM ($t_{\rm loss} = 0.02\text{ Myr} < t_{\rm SNR} = 0.1\text{ Myr}$). Finally, the joint fit sharpens the superbubble volatile dominance to **$f_{\rm SB} = 0.947^{+0.038}_{-0.066}$ (95% CL: $f_{\rm SB} > 0.792$, i.e., warm ISM $< 20.8\%$)** and $x_w = 7.36^{+1.00}_{-0.85}\%$ (without Peron+2024 prior: $7.70^{+1.14}_{-0.93}\%$, independently agreeing with Vela gamma-ray limits).

---

## 2. Exact Scope, Data Provenance, and Physical Assumptions

### 2.1 Primary Data Inputs (All Stored Verbatim in `submission/PC-003227/data/`)
1. **Elemental GCR Source Abundances** ([tatischeff2021_table3.json](file://data/tatischeff2021_table3.json)): Verbatim digitization of Table 3 of Tatischeff et al. (2021, MNRAS 508, 1321, arXiv:2106.15581) covering all 27 primary/mostly-primary elements from H ($Z=1$) through Zr ($Z=40$) normalized to $\text{Fe}=1000$, including both $E_{\min} = 100\text{ keV/n}$ and $E_{\min} = 3\text{ MeV/n}$ H/He normalizations, Lodders (2003) / Standard Cosmic (SC) abundances, ISM dust depletion fractions $f_d \pm \sigma_{f_d}$, and $(1-X_0)(A/Q)$ rigidity injection factors across WNM, WIM, hot SB ($\log T = 6, 7$), and WTS winds.
2. **Space-Mission Isotopic Measurements** ([crdb_isotopes.json](file://data/crdb_isotopes.json)): Live REST query from **CRDB v4** (Maurin et al. 2014, 2020, 2023) for 1 AU observations of $^{21,22}\text{Ne}/^{20}\text{Ne}$ (ACE-CRIS, Binns et al. 2005, ApJ 634, 351), $^{25,26}\text{Mg}/^{24}\text{Mg}$ and $^{29,30}\text{Si}/^{28}\text{Si}$ (Ulysses-HET, Connell 2001), $^{54,57,58}\text{Fe}/^{56}\text{Fe}$ and $^{60}\text{Ni}/^{58}\text{Ni}$ (ACE-CRIS, Wiedenbeck et al. 2001; plus Ulysses-HET $^{58}\text{Fe}/^{56}\text{Fe} = 0.0044 \pm 0.00115$ from Connell 2001), $^{60}\text{Fe}/^{56}\text{Fe} = (7.5 \pm 2.9)\times 10^{-5}$ (Binns et al. 2016, Science 352, 677), and $^{59}\text{Ni}/^{60}\text{Ni} < 0.055$ (Wiedenbeck et al. 1999; Lingenfelter 2019, ApJS 245, 30), referenced to Lodders et al. (2009) solar ratios (with solar wind $^{22}\text{Ne}/^{20}\text{Ne} = 0.0735$).
3. **Massive-Star Nucleosynthesis & Time-Resolved Wind Yields** ([lc18_yields_derived.json](file://data/lc18_yields_derived.json)): Extracted directly from official INAF ORFEO Limongi & Chieffi (2018, ApJS 237, 13) solar-metallicity tables (`Set R`, `Set I`, `Set F`, and all 27 time-resolved wind trajectories `a013r000wnd`–`a120r300wnd` in `A_wind.tgz`), IMF-integrated ($\alpha = 2.35$, $M \in [13, 120]\,M_\odot$) using:
   - The empirical rotation-velocity mixture of Prantzos et al. (2018, MNRAS 476, 3432, arXiv:1802.02824) at solar $Z$ (baseline), plus pure $v_{\rm rot} = 0, 150, 300\text{ km s}^{-1}$ and $50/50$ $v=0/300$ sensitivity variants;
   - First-principles time-resolved WTS yield weighting by instantaneous mechanical wind power $L_w(t) = \frac{1}{2}\dot{M}(t) v_\infty(t)^2$ using the evolutionary-stage terminal velocity prescription of Voss et al. (2009, A&A 504, 531) (yielding $(^{22}\text{Ne}/^{20}\text{Ne})_{\rm WTS} = 1.707 = 23.2\times\text{SW}$ and $(^{58}\text{Fe}/^{56}\text{Fe})_{\rm WTS} = 1.868\times\text{SS}$), plus unweighted total winds (`wind_unw`) and pure WC-phase winds (`wc_phase_only`, $R_{22/20} = 117.1\times$, $R_{58/56} = 5.35\times$);
   - Undecayed (`.nod`) yields for radioactive $^{60}\text{Fe}$ and $^{59}\text{Ni}$ divided by physically **decayed** CCSN $^{56}\text{Fe}$ (`8.501e-4`, including $0.070\,M_\odot$ of explosive $^{56}\text{Ni} \to ^{56}\text{Fe}$ decay within 77 days) and decayed $^{60}\text{Ni}$: $(^{60}\text{Fe}/^{56}\text{Fe})_{\rm CCSN} = 8.409\times 10^{-4}$ ($5.884\times 10^{-4}$ relative to total massive-star $^{56}\text{Fe}$), $(^{59}\text{Ni}/^{56}\text{Fe})_{\rm CCSN} = 2.213\times 10^{-3}$.
   - **Data-quality discovery**: Direct mass-by-mass inspection of LC18 Set R identified the known anomalous $^{54}\text{Fe}$ overproduction spike in the rotating $15\,M_\odot$ model `015a150` ($0.276\,M_\odot$, $155\times$ solar; documented in Prantzos et al. 2018, pp. 12, 16, 27). We therefore test both `ccsn_only_setR_clean54` (interpolating `015a150` $^{54}\text{Fe}$ across neighbors) and raw `ccsn_only_setR` plus `tot_setF` (all $M \le 120\,M_\odot$ exploding) in the sensitivity matrix; all conclusions are invariant.

### 2.2 Explicit Scope & Modeling Assumptions
- Elemental injection follows the Tatischeff et al. (2021) linear rigidity scaling $f_{A/Q}(i) = (1-X_0)(A/Q)$ in the gas phase and mass-independent dust sputtered-ion injection $\epsilon_{\rm dust}/\epsilon_{\rm gas}$ in the refractory phase (with H and He carrying Tatischeff+2021's $E_{\min} \in [100\text{ keV/n}, 3\text{ MeV/n}]$ interpolation plus $35\%$ low-energy spectral-slope systematic band; verified invariant under a completely H/He-independent **Metals-only $Z \ge 6$** sensitivity fit).
- Galactic propagation uses a stationary energy-loss leaky-box model calibrated to $^{21}\text{Ne}/^{20}\text{Ne}$ with cumulative partial spallation cross-sections (exact Binns et al. 2005 Table A1 measured values for $^{24}\text{Mg}, ^{28}\text{Si} \to \text{Ne}$, and Webber/Tsao–Silberberg benchmarks with explicit $\pm 15\text{--}30\%$ uncertainties for other channels). We do not solve a full 3D diffusive-reacceleration halo PDE (e.g. GALPROP/DRAGON), but verify that our inverted $(^{22}\text{Ne}/^{20}\text{Ne})_{\rm GCRS} = 0.3753$ agrees within $1.0\%$ with Binns et al. (2005)'s $^{21}\text{Ne}$-tracer result ($0.3793$) and test Boschini et al. (2020)'s GALPROP value ($0.317$) explicitly in the sensitivity matrix.
- For ultra-heavy elements ($30 \le Z \le 40$), Tatischeff et al. (2021) Table 3 provides $f_w(i) = 1.0$; we retain $f_w(Z \ge 30) = 1$ consistently with Table 3 and note the resulting weak $s$-process residual in Ga–Y ($Z = 31\text{--}39$) explicitly in Section 6.

---

## 3. Exact Analytic Upper-Bound Theorem for Gas-Phase WTS Acceleration on $^{58}\text{Fe}/^{56}\text{Fe}$

### 3.1 Formulation and Proof
Consider any two-phase gas + dust GCR source model in which: (i) standard cosmic (SC) gas (hot SB and/or warm ISM, weight $1-x_w$) and massive-star wind termination shocks (WTS, weight $x_w$) are injected with rigidity factors $f_{A/Q}^{\rm SC}(i)$ and $f_{A/Q}^{\rm w}(i)$; (ii) WTS nuclei traverse a cluster cavity with mass-dependent escape survival probability $S_{\rm cav}(A) \in (0, 1]$; (iii) refractory dust grains have unenriched SC isotopic composition ($x_d^{\rm ej} = 0$, $Z_{\rm src} = Z_\odot$) with enhancement $\epsilon \equiv \epsilon_{\rm dust}/\epsilon_{\rm gas}$; and (iv) optional linear $A/Q$ isotopic mass bias in gas is represented by $m_{\rm Ne} \in \{1, 22/20\}$ and $m_{\rm Fe} \in \{1, 58/56\}$.

Define $R_{22/20}^{\rm GCRS} \equiv (^{22}\text{Ne}/^{20}\text{Ne})_{\rm GCRS} / (^{22}\text{Ne}/^{20}\text{Ne})_{\rm SW}$, $R_{22/20}^{\rm WTS}$, $R_{58/56}^{\rm WTS}$, $s_{22/20} \equiv S_{\rm cav}(22)/S_{\rm cav}(20)$, $s_{56/20} \equiv S_{\rm cav}(56)/S_{\rm cav}(20)$, $s_{58/56} \equiv S_{\rm cav}(58)/S_{\rm cav}(56)$, and wind elemental normalizations $f_w(^{20}\text{Ne}), f_w(^{56}\text{Fe})$. Because Ne is purely volatile ($f_d(\text{Ne}) = 0$), fixing $(^{22}\text{Ne}/^{20}\text{Ne})_{\rm GCRS}$ uniquely determines the wind-to-SC gas weight ratio $W \equiv x_w/(1-x_w)$:
$$W = \frac{f_{A/Q}^{\rm SC}(\text{Ne})}{f_{A/Q}^{\rm w}(\text{Ne})\,S_{\rm cav}(20)\,f_w(^{20}\text{Ne})} \cdot \frac{R_{22/20}^{\rm GCRS} - m_{\rm Ne}}{m_{\rm Ne}\,R_{22/20}^{\rm WTS}\,s_{22/20} - R_{22/20}^{\rm GCRS}}. \tag{1}$$

Normalized to $\epsilon_{\rm gas}\,{\rm SC}(^{56}\text{Fe}) = 1$, the $^{56}\text{Fe}$ and $^{58}\text{Fe}$ source fluxes are
$$C(^{56}\text{Fe}) = \underbrace{\epsilon f_d(\text{Fe})}_{D_{56}} + \underbrace{(1-x_w)(1-f_d(\text{Fe})) f_{A/Q}^{\rm SC}(\text{Fe})}_{G_{56}^{\rm SC}} + \underbrace{x_w (1-f_d^{\rm w}(\text{Fe})) f_w(^{56}\text{Fe}) f_{A/Q}^{\rm w}(\text{Fe}) S_{\rm cav}(56)}_{G_{56}^{\rm w}}, \tag{2}$$
$$C(^{58}\text{Fe}) / (^{58}\text{Fe}/^{56}\text{Fe})_{\rm SS} = D_{56} + m_{\rm Fe}\,G_{56}^{\rm SC} + m_{\rm Fe}\,R_{58/56}^{\rm WTS}\,s_{58/56}\,G_{56}^{\rm w}. \tag{3}$$

Substituting $x_w = W/(1+W) \le W$, dropping the positive gas terms $G_{56}^{\rm SC} + G_{56}^{\rm w} > 0$ from the denominator, and using $1-x_w \le 1$, we obtain the **exact algebraic upper bound** on $\Delta R_{58/56} \equiv (^{58}\text{Fe}/^{56}\text{Fe})_{\rm GCRS}/{\rm SS} - 1$:
$$\Delta R_{58/56} < \frac{(1-f_d(\text{Fe})) f_{A/Q}^{\rm SC}(\text{Fe})(m_{\rm Fe}-1) + \Gamma_{\rm WTS}\!\left(m_{\rm Fe} R_{58/56}^{\rm WTS} s_{58/56} - 1\right)}{\epsilon\,f_d(\text{Fe})}, \tag{4}$$
where the dimensionless WTS iron-to-neon leverage factor is
$$\Gamma_{\rm WTS} \equiv (1-f_d^{\rm w}(\text{Fe}))\,\frac{f_{A/Q}^{\rm SC}(\text{Ne})\,f_{A/Q}^{\rm w}(\text{Fe})}{f_{A/Q}^{\rm w}(\text{Ne})}\,\frac{f_w(^{56}\text{Fe})}{f_w(^{20}\text{Ne})}\,\frac{R_{22/20}^{\rm GCRS} - m_{\rm Ne}}{m_{\rm Ne} R_{22/20}^{\rm WTS} s_{22/20} - R_{22/20}^{\rm GCRS}}\,s_{56/20}. \tag{5}$$

**Physical insight**: Eq. (4)–(5) exposes why gas-phase WTS acceleration is fundamentally incapable of reproducing ACE-CRIS $^{58}\text{Fe}/^{56}\text{Fe}$:
1. **Dust dilution**: $\epsilon f_d(\text{Fe}) \approx 20.2 \times 0.97 = 19.6$ suppresses any gas-phase isotopic shift by a factor of $\sim 20$.
2. **Nucleosynthetic ratio invariance**: In core He-burning, $^{22}\text{Ne}$ is produced directly via $^{14}\text{N}(\alpha,\gamma)^{18}\text{F}(\beta^+)^{18}\text{O}(\alpha,\gamma)^{22}\text{Ne}$, while $^{58}\text{Fe}$ requires neutron capture via $^{22}\text{Ne}(\alpha,n)^{25}\text{Mg}$ on pre-existing $^{56}\text{Fe}$ seeds. Thus $(R_{58/56}^{\rm WTS}-1)/(R_{22/20}^{\rm WTS}-R_{22/20}^{\rm GCRS})$ remains tightly locked to $0.04\text{--}0.05$ across all LC18 rotation rates and even pure WC-phase ejecta (where $R_{58/56}^{\rm WTS}$ rises to $5.35\times$, but $R_{22/20}^{\rm WTS}$ rises simultaneously to $117.1\times$, shrinking $x_w$ to $1.36\%$!).
3. **Cavity spallation suppression**: Because $\sigma_{\rm inel}(^{56}\text{Fe}) / \sigma_{\rm inel}(^{20}\text{Ne}) \approx 2.0$, any non-zero cluster cavity density $n_{\rm cav} > 0$ makes $s_{56/20} = S_{\rm cav}(56)/S_{\rm cav}(20) < 1$ (dropping to $0.152$ at $n_{\rm cav} = 10\text{ cm}^{-3}$), tightening the upper bound even further.

### 3.2 Evaluation Across Stellar Models, Dust Prescriptions, and Cavity Spallation

| Case ($\epsilon = 20.2$, $f_d(\text{Fe})=0.97$ unless noted) | $R_{22/20}^{\rm WTS}$ | $R_{58/56}^{\rm WTS}$ | $x_w$ (%) | $f_{\rm Fe}^{\rm WTS}$ (%) | Exact $R_{58/56}$ | Analytic UB Eq. (4) | Gap vs Binns+08 ($1.69\pm0.27$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| LC18 Prantzos18 WTS (T21 Eq. 4 $f_d^{\rm w}=0.97$, ACE $^{22}\text{Ne}$) | 23.2 | 1.87 | 7.77 | 0.22 | 1.0019 | 1.0021 | $2.55\sigma$ |
| LC18 Prantzos18 WTS (dust-free $f_d^{\rm w}=0$, $n_{\rm cav}=0$) | 23.2 | 1.87 | 7.77 | 6.80 | 1.0590 | 1.0691 | $2.34\sigma$ |
| LC18 Prantzos18 WTS (dust-free, + isotopic $A/Q$ bias) | 23.2 | 1.87 | 6.79 | 5.99 | 1.0562 | 1.0645 | $2.35\sigma$ |
| LC18 Prantzos18 WTS (dust-free, $n_{\rm cav}=1\text{ cm}^{-3}$) | 23.2 | 1.87 | 10.49 | 5.09 | 1.0435 | 1.0515 | $2.39\sigma$ |
| LC18 Prantzos18 WTS (dust-free, $n_{\rm cav}=10\text{ cm}^{-3}$) | 23.2 | 1.87 | 50.15 | 0.80 | 1.0065 | 1.0132 | $2.53\sigma$ |
| LC18 Prantzos18 WTS (dust-free, Boschini $^{22}\text{Ne}=4.31\times$) | 23.2 | 1.87 | 5.79 | 5.16 | 1.0447 | 1.0504 | $2.39\sigma$ |
| LC18 $v=0\text{ km s}^{-1}$ WTS (dust-free, $n_{\rm cav}=0$) | 18.0 | 1.70 | 10.59 | 9.06 | 1.0631 | 1.0780 | $2.32\sigma$ |
| LC18 $v=150\text{ km s}^{-1}$ WTS (dust-free, $n_{\rm cav}=0$) | 33.0 | 2.19 | 5.18 | 4.63 | 1.0551 | 1.0613 | $2.35\sigma$ |
| LC18 $v=300\text{ km s}^{-1}$ WTS (dust-free, $n_{\rm cav}=0$) | 14.6 | 1.38 | 13.92 | 11.60 | 1.0437 | 1.0578 | $2.39\sigma$ |
| LC18 pure WC-only phase (dust-free, $n_{\rm cav}=0$) | 117.1 | 5.35 | 1.36 | 1.23 | 1.0534 | 1.0551 | $2.36\sigma$ |
| Geneva WR generous ($R_{58}=4.0\times, R_{22}=21.2\times, \epsilon=20.2$) | 21.2 | 4.00 | 8.65 | 7.21 | 1.2162 | 1.2566 | $1.75\sigma$ |
| Geneva WR extreme low-$\epsilon$ ($R_{58}=4.0\times, \epsilon=13.0$ [$-1\sigma$]) | 21.2 | 4.00 | 8.65 | 10.74 | 1.3222 | 1.3987 | $1.36\sigma$ |
| Geneva WR generous + compact cluster $n_{\rm cav}=10\text{ cm}^{-3}$ | 21.2 | 4.00 | 53.16 | 0.81 | 1.0233 | 1.0504 | $2.47\sigma$ |

---

## 4. Self-Consistent Galactic & Cluster-Cavity Propagation Results and Verification

### 4.1 Galactic Leaky-Box Spallation Inversion with Full Uncertainty Covariance
In [propagation.py](file://propagation.py) (Part A), we solve the stationary leaky-box equation with Bethe–Bloch ionization losses $w(E) = |dE/dX|$ and Davis et al. (2000) / Binns et al. (2005) rigidity-dependent escape length $\Lambda_{\rm esc}(E) = \Lambda_0 \beta \min(1, (R/4\text{ GV})^{-0.6})$, mapped to 1 AU via the exact Gleeson–Axford (1968) force-field equation including the Liouville factor $J_{\rm 1AU}(E) = (p_{\rm 1AU}^2/p_{\rm ISM}^2) J_{\rm ISM}(E + (Z/A)\phi)$. Calibrating $\Lambda_0$ to the purely secondary tracer $^{21}\text{Ne}/^{20}\text{Ne}$ (ACE-CRIS $0.2137 \pm 0.0054$ at $151\text{ MeV/n}$, $\phi = 400\text{ MV}$) yields **$\Lambda_0 = 22.78\text{ g cm}^{-2}$** (matching Binns et al. 2005's $\sim 25\text{ g cm}^{-2}$). Propagating measurement uncertainties alongside correlated partial/total cross-section uncertainties ($\pm 3.3\text{--}4.7\%$ for Binns+2005 Table A1 measured $^{24}\text{Mg},^{28}\text{Si}\to\text{Ne}$; $\pm 15\text{--}30\%$ elsewhere), $\sigma_\phi = 50\text{ MV}$, and $\sigma_{\gamma_s} = 0.1$ via both exact Jacobian + Monte Carlo covariance ($N_{\rm MC} = 10^5$) and a 200-draw nonlinear end-to-end MC check gives:

| Isotopic Ratio | Raw Source Ratio | Source / Solar ($\pm \sigma_{\rm tot}$) | $\sigma_{\rm obs}$ | $\sigma_{\rm prop}$ | Nonlinear MC200 Check | Literature Benchmark |
|---|---:|---:|---:|---:|---:|---|
| $^{22}\text{Ne}/^{20}\text{Ne}$ | 0.37533 | $5.106 \pm 0.294$ | 0.222 | 0.192 | $5.132 \pm 0.231$ | Binns+05 $^{21}\text{Ne}$-tracer: $0.3793$ ($5.16\times$); avg $5.30\pm0.30$ |
| $^{25}\text{Mg}/^{24}\text{Mg}$ | 0.10549 | $0.833 \pm 0.099$ | 0.058 | 0.080 | $0.851 \pm 0.099$ | Ulysses-HET (Connell 2001): solar/sub-solar |
| $^{26}\text{Mg}/^{24}\text{Mg}$ | 0.11065 | $0.794 \pm 0.097$ | 0.052 | 0.082 | $0.783 \pm 0.104$ | Ulysses-HET (Connell 2001): solar/sub-solar |
| $^{29}\text{Si}/^{28}\text{Si}$ | 0.05131 | $1.010 \pm 0.095$ | 0.073 | 0.061 | $1.014 \pm 0.098$ | Ulysses-HET: solar ($1.0$) |
| $^{30}\text{Si}/^{28}\text{Si}$ | 0.03226 | $0.964 \pm 0.136$ | 0.096 | 0.097 | $0.948 \pm 0.139$ | Ulysses-HET: solar ($1.0$) |
| $^{54}\text{Fe}/^{56}\text{Fe}$ | 0.06720 | $1.055 \pm 0.193$ | 0.170 | 0.091 | $1.057 \pm 0.193$ | ACE-CRIS: solar ($1.0$) |
| $^{57}\text{Fe}/^{56}\text{Fe}$ | 0.03023 | $1.309 \pm 0.141$ | 0.140 | 0.013 | $1.306 \pm 0.136$ | ACE-CRIS: mildly elevated |
| $^{58}\text{Fe}/^{56}\text{Fe}$ | 0.00563 | $1.831 \pm 0.235$ | 0.231 | 0.039 | $1.805 \pm 0.237$ | Binns+08: $1.69\pm0.27$; Ulysses-HET: $1.144\pm0.38$ |
| $^{60}\text{Ni}/^{58}\text{Ni}$ | 0.44049 | $1.144 \pm 0.126$ | 0.126 | 0.005 | $1.130 \pm 0.135$ | ACE-CRIS: solar-like |

Notice a key physical feature of the covariance decomposition: for Mg and Si isotopes, spallation cross-section uncertainty dominates ($\sigma_{\rm prop} > \sigma_{\rm obs}$), whereas for $^{58}\text{Fe}/^{56}\text{Fe}$, negligible secondary production from Co/Ni makes $\sigma_{\rm prop} = 0.039 \ll \sigma_{\rm obs} = 0.231$—confirming that the ACE-CRIS vs Ulysses-HET discrepancy cannot be blamed on Galactic spallation cross-sections! (Note: because the leaky-box energy-loss solver uses 1st-order backward-Euler stepping, $\Lambda_0$ drifts slightly from $22.78\text{ g cm}^{-2}$ at $N_E=200$ toward its continuum limit $\approx 23.66\text{ g cm}^{-2}$, which cancels out of all inverted isotopic ratios via $^{21}\text{Ne}$ recalibration to $<0.04\%$.)

### 4.2 Compact Star-Cluster Cavity Advection–Diffusion–Spallation Solver (Blasi & Morlino 2024)
In [propagation.py](file://propagation.py) (Part B), we discretize Blasi & Morlino (2024) Eq. (7) on their exact benchmark cluster cavity domain $r \in [R_s, R_b]$ with **$R_s = 24.3\text{ pc}$, $R_b = 139.0\text{ pc}$** (Blasi & Morlino Eqs. 2–3), $u(r) = u_2 (R_s/r)^2$, $u_2 = 500\text{ km s}^{-1}$, and Kraichnan turbulence **$D(p) = D_0 \beta (p/Z)^{1/2}$** with $D_0 = 3.0\times 10^{26}\text{ cm}^2\text{ s}^{-1}$, using a conservative finite-volume Scharfetter–Gummel scheme. Across cavity density $n_{\rm cav} \in [0, 30]\text{ cm}^{-3}$ at $E = 1\text{ GeV/n}$, escape survival drops steeply and mass-selectively:
- $n_{\rm cav} = 0.2\text{ cm}^{-3}$: $S_{\rm Ne} = 0.9367$, $S_{\rm Fe} = 0.8772$ ($S_{\rm Fe}/S_{\rm Ne} = 0.9365$)
- $n_{\rm cav} = 1.0\text{ cm}^{-3}$: $S_{\rm Ne} = 0.7304$, $S_{\rm Fe} = 0.5443$ ($S_{\rm Fe}/S_{\rm Ne} = 0.7452$)
- $n_{\rm cav} = 3.0\text{ cm}^{-3}$: $S_{\rm Ne} = 0.4198$, $S_{\rm Fe} = 0.2033$ ($S_{\rm Fe}/S_{\rm Ne} = 0.4843$)
- $n_{\rm cav} = 10.0\text{ cm}^{-3}$: $S_{\rm Ne} = 0.09178$, $S_{\rm Fe} = 0.01713$ ($S_{\rm Fe}/S_{\rm Ne} = 0.1866$)

**Explicit Geometry & Diffusion Scope**: The density bound $n_{\rm cav} \le 1.2\text{ cm}^{-3}$ derived in Section 5.2 applies specifically to this Blasi & Morlino (2024) benchmark cavity ($R_s = 24.3\text{ pc}, R_b = 139.0\text{ pc}, D_0 = 3.0\times 10^{26}\text{ cm}^2\text{ s}^{-1}$). Adopting Blasi & Morlino's lower diffusion coefficient $D_0 = 1.1\times 10^{25}\text{ cm}^2\text{ s}^{-1}$ makes cavity spallation even more severe ($S_{\rm Ne}(1\text{ cm}^{-3}) = 0.4324$, $S_{\rm Ne}(10\text{ cm}^{-3}) = 0.0007$, tightening the bound further), whereas a much smaller compact cavity ($R_s = 10\text{ pc}, R_b = 50\text{ pc}, D_0 = 3\times 10^{26}\text{ cm}^2\text{ s}^{-1}$) increases escape survival substantially ($S_{\rm Ne}(1\text{ cm}^{-3}) = 0.9478$, $S_{\rm Ne}(10\text{ cm}^{-3}) = 0.6099$, $S_{\rm Fe}(10\text{ cm}^{-3}) = 0.3963$).

### 4.3 Analytical Limiting Cases & Grid Convergence Tables (Including +1 Size Beyond Relied-Upon Resolution)

**Analytical & Physical Limiting-Case Verifications**:
1. *Galactic zero-grammage + zero-modulation limit* ($\Lambda_0 \to 10^{-8}$, $\phi = 0$, $w \to 0$): relative error between observed and source ratios = **$5.35\times 10^{-11}$**.
2. *Cluster cavity zero-spallation limit* ($n_{\rm cav} = 0$): $S_{\rm cav} = 1 + 4.03\times 10^{-15}$; radial flux conservation error = **$4.03\times 10^{-15}$**.
3. *Cluster cavity pure-diffusion analytic limit* ($u_2 = 0$, exact $\sinh(\kappa r)/r$ solution under Kraichnan $\delta_D = 1/2$): numerical $0.385355$ vs exact analytic $0.385353$, relative error = **$5.21\times 10^{-6}$**.
4. *Cluster cavity pure-advection analytic limit* ($D \to 0$, exact $\exp[-\gamma_{\rm spall}(R_b^3-R_s^3)/(3 u_2 R_s^2)]$): numerical $0.147612$ vs exact analytic $0.146600$, relative error = **$6.90\times 10^{-3}$** (1st-order Scharfetter–Gummel upwind truncation at $\text{Pe} \to \infty$).
5. *Thermal dust sputtering $\tau_{\rm SN} \to 0$ limit*: $|F_{\rm C} - 1| = \mathbf{0.0}$; single-size exact analytic integral $S(a_0) = 1 - 3/x + 6/x^2 - 6(1-e^{-x})/x^3$ vs numerical quadrature ($N_t = 20000$): absolute error = **$7.64\times 10^{-10}$**.
6. *Binns et al. (2005/2007) no-dust, no-$A/Q$ isotopic limit*: switching off dust fractionation ($\epsilon=1, f_d=0$) and $A/Q$ bias recovers **$p_{\rm WR} = 20.20\%$** for LC18 WTS ($R_{58/56} = 1.174$) and **$p_{\rm WR} = 20.00\%$** for Geneva WR ($R_{58/56} = 1.600$), reproducing Binns et al. (2005/2007)'s classic 20%/80% WR/ISM mix.
7. *Tatischeff et al. (2021) Table 4 Models 1–5 elemental benchmark* ($\log T_{\rm SB} = 6.6$, Boschini $^{22}\text{Ne}/^{20}\text{Ne} = 0.317$, Tatischeff+2021 decoupled dust/gas fits):

| Tatischeff+2021 Model | $x_w$ Calc (T21 Pub) | $\epsilon$ Calc (T21 Pub) | $\chi^2_{\rm joint}$ (27 el) | $\chi^2_{\rm dust}$ Calc (T21) | $\chi^2_{\rm gas}$ Calc (T21) |
|---|---:|---:|---:|---:|---:|
| Model 1 (70WNM/30WIM + AccW) | 11.23% (10.3%) | 58.8 (33.8) | 74.8 | 26.3 (24.6) | 40.6 (24.7) |
| Model 2 (SB + WindsSB) | 46.05% (48.9%) | 26.2 (23.2) | 71.8 | 28.6 (28.0) | 57.0 (32.3) |
| **Model 3 (SB + AccW)** | **6.16% (5.9%)** | **21.0 (20.2)** | **44.8** | **27.8 (26.9)** | **21.6 (13.2)** |
| Model 4 (60SB/28WNM/12WIM+WSB) | 53.93% (56.0%) | 31.0 (24.6) | 72.3 | 27.3 (26.4) | 53.0 (32.4) |
| Model 5 (60SB/28WNM/12WIM+AccW) | 8.25% (7.7%) | 33.5 (24.4) | 57.2 | 26.7 (25.0) | 27.6 (18.3) |

Our forward solver reproduces Model 3 ($x_w = 6.16\%$ vs $5.9\%$, $\epsilon = 21.0$ vs $20.2$, $\chi^2_{\rm dust} = 27.8$ vs $26.9$) and the exact ranking Model 3 $\succ$ Model 5 $\succ$ Model 2 $\approx$ Model 4 $\approx$ Model 1; minor differences in $\chi^2_{\rm gas}$ reflect our exact simultaneous $f_d$ error propagation vs Tatischeff+2021's decoupled slope fits (and exact log-power-law interpolation between $\log T = 6$ and $7$).

**Numerical Convergence Tables** (relied-upon production grids bolded; every table includes one resolution doubling beyond the relied-upon size):

*(a) Galactic Energy-Loss Grid ($N_E$) & Monte Carlo Cross-Section Covariance ($N_{\rm MC}$)*:
| $N_E$ | $\Lambda_0$ ($\text{g cm}^{-2}$) | $(^{22}\text{Ne}/^{20}\text{Ne})_{\rm src}$ | $(^{58}\text{Fe}/^{56}\text{Fe})_{\rm src}/\text{SS}$ | $N_{\rm MC}$ | $\sigma(^{22}\text{Ne})$ | $\sigma(^{58}\text{Fe})$ | Max Rel Err vs Exact |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 50 | 20.569 | 0.37428 | 1.8285 | $10^3$ | 0.2944 | 0.2405 | 3.16% |
| 100 | 21.936 | 0.37517 | 1.8304 | $10^4$ | 0.2957 | 0.2362 | 1.02% |
| **200** | **22.779** | **0.37533** | **1.8314** | **$10^5$** | **0.2943** | **0.2350** | **0.26%** |
| 400 (+1) | 23.217 | 0.37543 | 1.8321 | Exact Jacobian | 0.2943 | 0.2350 | 0.00% |

*(b) Blasi & Morlino Cavity Radial Grid ($N_r$, Kraichnan $\delta_D=1/2$, $R_s=24.3\text{ pc}, R_b=139\text{ pc}$, $n_{\rm cav} = 10\text{ cm}^{-3}$, $E = 1\text{ GeV/n}$) & Dust Grain Size Grid ($N_a$, $T_{\rm SB}=4\text{ MK}$, $\chi_{\rm sput}=0.01\text{ cm}^{-3}\text{ Myr}$)*:
| $N_r$ | $S_{\rm cav}(^{20}\text{Ne})$ | $S_{\rm cav}(^{56}\text{Fe})$ | $S_{\rm Fe}/S_{\rm Ne}$ | Flux Cons Err | $N_a$ | $F_{\rm C}$ | $F_{\rm sil}$ | $F_{\rm Fe}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | 0.091812 | 0.017146 | 0.18675 | $5.97\times 10^{-15}$ | 50 | 0.504543 | 0.822263 | 0.851007 |
| 200 | 0.091784 | 0.017130 | 0.18663 | $4.01\times 10^{-14}$ | 100 | 0.504549 | 0.822311 | 0.851048 |
| **400** | **0.091777** | **0.017126** | **0.18660** | **$4.29\times 10^{-14}$** | **200** | **0.504550** | **0.822323** | **0.851058** |
| 800 (+1) | 0.091775 | 0.017125 | 0.18660 | $6.89\times 10^{-14}$ | 400 (+1) | 0.504550 | 0.822325 | 0.851060 |

*(c) Multi-Chain Adaptive MCMC Chain-Length Convergence (Model M4, 4 independent chains)*:
| Total Draws ($4 \times N_{\rm step}$) | Mean Acc Rate | $\max\hat{R}$ | $\min\text{ESS}$ | $\epsilon$ (median $\pm \sigma$) | $x_w$ (%) | $x_d^{\rm ej}$ (%) |
|---|---:|---:|---:|---:|---:|---:|
| 20k ($4\times 5\text{k}$) | 0.239 | 1.0129 | 378 | $19.10 \pm 2.68$ | $7.09 \pm 0.66$ | $1.4 \pm 1.8$ |
| **80k** ($4\times 20\text{k}$) | **0.215** | **1.0029** | **1579** | **$18.97 \pm 2.68$** | **$7.12 \pm 0.65$** | **$1.5 \pm 1.7$** |
| **320k (+1)** ($4\times 80\text{k}$) | **0.205** | **1.0005** | **6750** | **$19.01 \pm 2.71$** | **$7.11 \pm 0.65$** | **$1.4 \pm 1.7$** |

All discretizations ($N_E$, $N_r$, $N_a$, $N_{\rm MC}$, MCMC chain length) are converged to $<0.04\%$ in source ratios, $<0.001\%$ in cavity survival and sputtering multipliers, and $\max\hat{R} \le 1.0020$, $\min\text{ESS} \ge 2959$ across all 8-parameter production chains.

---

## 5. Joint 4-Reservoir Model Ladder, Compact-Cluster Bound, and Thermal Sputtering Analysis

### 5.1 Nested Physical Model Ladder (27 Elements + 9 Correlated Isotopes, $N_{\rm eff} = 35$)

| Model | $k_{\rm free}$ | $\chi^2_{\rm tot}$ | $\chi^2_{\rm el}$ | $\chi^2_{\rm iso}$ | AIC | BIC | $x_w$ (%) | $x_d^{\rm ej}$ (%) | $Z_{\rm src}/Z_\odot$ | $\chi_{\rm sput}$ ($\text{cm}^{-3}\text{ Myr}$) | Pred $R_{58/56}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **M0**: Warm ISM + WTS + ISM dust | 3 | 101.21 | 76.89 | 24.31 | 107.21 | 111.87 | 13.98 | 0.0 | 1.00 | 0.0000 | 1.039 |
| **M1**: Hot SB bulk wind mix + ISM dust | 4 | 127.29 | 98.84 | 28.45 | 135.29 | 141.51 | 93.53 | 0.0 | 1.00 | 0.0000 | 1.001 |
| **M2**: Hot SB + dust-free WTS + ISM dust | 4 | 68.73 | 45.48 | 23.25 | **76.73** | **82.95** | 6.71 | 0.0 | 1.00 | 0.0000 | 1.060 |
| **M3**: M2 + SB thermal sputtering | 5 | 67.00 | 43.82 | 23.18 | 77.00 | 84.78 | 6.76 | 0.0 | 1.00 | 0.0045 | 1.060 |
| **M4**: M2 + fresh CCSN ejecta dust | 5 | 68.73 | 45.48 | 23.25 | 78.73 | 86.51 | 6.71 | 0.0 | 1.00 | 0.0000 | 1.060 |
| **M5**: M2 + metallicity shift $Z_{\rm src}$ | 5 | 68.65 | 45.27 | 23.38 | 78.65 | 86.43 | 6.57 | 0.0 | 1.02 | 0.0000 | 1.078 |
| **M6a**: Unified 4-Reservoir (no Peron prior) | 8 | 66.96 | 43.71 | 23.26 | 82.96 | 95.41 | 6.65 | 0.0 | 1.01 | 0.0044 | 1.073 |
| **M6b**: Unified 4-Reservoir (+ Peron prior) | 8 | 68.57 | 43.52 | 23.51 | 84.57 | 97.02 | 6.48 | 0.0 | 1.02 | 0.0044 | 1.084 |

**Residual Diagnosis of M2**:
- In the 27 elemental channels ($\chi^2_{\rm el} = 45.48$), 17 elements (including C, O, Mg, Al, S, Ar, Ca, Fe, Co, Ni, Zn, Ge, Se, Kr, Sr, Zr) lie within $|z| < 1.2$, H lies at $z = +1.52$, and the excess above $\chi^2 \sim 23$ comes specifically from semi-volatile Na ($z = -3.21$) and the known SuperTIGER weak $s$-process ultra-heavy excess in Ga ($+2.73$), As ($+1.49$), Br ($+1.53$), Rb ($+1.51$), and Y ($+1.77$) (Murphy et al. 2016), where Table 3 lacks massive-star $f_w(Z \ge 30)$ enhancements.
- In the 9 correlated isotopic channels ($\chi^2_{\rm iso} = 23.25$), $^{22}\text{Ne}/^{20}\text{Ne}$ ($z = -0.09$), $^{29,30}\text{Si}/^{28}\text{Si}$ ($-0.11, +0.27$), $^{54}\text{Fe}/^{56}\text{Fe}$ ($-0.30$), and $^{60}\text{Ni}/^{58}\text{Ni}$ ($-1.12$) fit cleanly, while **$^{58}\text{Fe}/^{56}\text{Fe}$ ($z = -3.29$)** and **$^{57}\text{Fe}/^{56}\text{Fe}$ ($z = -2.07$)** are underpredicted, and Ulysses-HET **$^{26}\text{Mg}/^{24}\text{Mg}$ ($z = +2.21$)** and **$^{25}\text{Mg}/^{24}\text{Mg}$ ($z = +1.44$)** are slightly sub-solar—directly blocking any high-$Z_{\rm src}$ or WC-dust cure!

### 5.2 Compact Star-Cluster Cavity Density Bound (M7 Profile Scan; Blasi & Morlino Benchmark $R_s=24.3\text{ pc}, R_b=139\text{ pc}$, Kraichnan $D_0=3\times 10^{26}\text{ cm}^2\text{ s}^{-1}$)

| $n_{\rm cav}$ ($\text{cm}^{-3}$) | $S_{\rm cav}(^{20}\text{Ne})$ | $S_{\rm cav}(^{56}\text{Fe})$ | $x_w$ (no prior) | $\chi^2$ (no prior) | $x_w$ (+ Peron+24) | $\chi^2$ (+ Peron+24) | Pred $R_{22/20}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.0 | 1.000 | 1.000 | 6.7% | 68.7 | 6.6% | 70.4 | 5.03 |
| 0.2 | 0.937 | 0.877 | 7.1% | 69.5 | 7.0% | 71.4 | 5.01 |
| 0.5 | 0.848 | 0.718 | 7.9% | 70.6 | 7.7% | 73.0 | 5.00 |
| **1.0** | **0.730** | **0.544** | **9.3%** | **72.1** | **9.0%** | **75.5** | **4.97** |
| 1.5 | 0.634 | 0.419 | 10.8% | 73.5 | 10.4% | 77.9 | 4.94 |
| 2.0 | 0.552 | 0.328 | 12.5% | 74.6 | 11.9% | 80.1 | 4.92 |
| 3.0 | 0.420 | 0.203 | 16.0% | 76.6 | 15.2% | 84.3 | 4.89 |
| 5.0 | 0.251 | 0.085 | 24.3% | 79.9 | 23.0% | 92.2 | 4.83 |
| 10.0 | 0.092 | 0.017 | 48.7% | 86.8 | 47.0% | 109.1 | 4.78 |

Even *without* the Peron et al. (2024) Vela prior, increasing $n_{\rm cav}$ to $10\text{ cm}^{-3}$ degrades $\chi^2$ by $+18.1$ because massive C, N, O overproduction accompanies $x_w = 48.7\%$. Adding the Peron et al. (2024) bound ($x_w \sim 1\text{--}10\%$) rules out $n_{\rm cav} = 10\text{ cm}^{-3}$ by $\Delta\chi^2 = +38.7$ ($>6\sigma$) and enforces **$n_{\rm cav} \le 1.2\text{ cm}^{-3}$** for $x_w \le 10\%$ (95% profile CL: $n_{\rm cav} \le 0.7\text{ cm}^{-3}$ at this benchmark cavity size and $D_0$).

### 5.3 Superbubble Thermal Dust Sputtering vs Warm-ISM Dust Profile (Tatischeff+2021 Sec. 5.3)

| $\chi_{\rm sput} = n_H \tau_{\rm SN}$ ($\text{cm}^{-3}\text{ Myr}$) | $\chi^2_{\rm tot}$ | $\chi^2_{\rm el}$ | Raw $\epsilon$ | $F_{\rm C}$ | $F_{\rm Fe}$ | $C_{\rm mod}/C_{\rm obs}$ | Physical Interpretation |
|---:|---:|---:|---:|---:|---:|---:|---|
| 0.000 (WIM / unsputtered) | 68.7 | 45.5 | 17.3 | 1.000 | 1.000 | 1.211 | Slight C excess (+21%) |
| 0.002 | 67.7 | 44.5 | 17.8 | 0.823 | 0.967 | 1.117 | Mild PAH erosion |
| **0.005 (Profile MLE)** | **67.0** | **43.9** | **18.6** | **0.558** | **0.920** | **0.964** | **Optimal C/Fe & C/O match** |
| 0.010 ($n=0.01, \tau=1\text{ Myr}$) | 67.3 | 44.1 | 20.2 | 0.489 | 0.851 | 0.950 | Canonical SB inter-SN exposure |
| 0.020 | 67.6 | 44.5 | 23.5 | 0.408 | 0.739 | 0.945 | Moderate silicate erosion |
| 0.050 | 68.6 | 45.4 | 33.5 | 0.281 | 0.527 | 0.948 | Heavy erosion; raw $\epsilon$ doubles |
| 0.100 | 69.6 | 46.4 | 50.6 | 0.187 | 0.356 | 0.951 | Severe Ellison+97 bottleneck |
| 0.150 | 70.2 | 46.9 | 67.6 | 0.140 | 0.270 | 0.953 | Unphysical dust-injection load |

At $n_{\rm SB} = 0.01\text{ cm}^{-3}$ and $T_{\rm SB} = 4\text{ MK}$, Ellison et al. (1997) / Tatischeff et al. (2021) Eq. (20) yields grain momentum-loss timescale $t_{\rm loss} = 0.60\text{ Myr} > t_{\rm SNR} = 0.1\text{ Myr}$ ($t_{\rm SNR}/t_{\rm loss} = 0.167$), versus $t_{\rm loss} = 0.02\text{ Myr}$ in WIM ($n = 0.3\text{ cm}^{-3}$, $f_{\rm eff} = 1.0$). Because $\chi^2_{\rm el}$ separates mild SB sputtering ($\chi_{\rm sput} \approx 0.005$) from unsputtered WIM dust ($\chi_{\rm sput} = 0$) by only $\Delta\chi^2 = 1.7$ (limited by the $\pm 12\%$ uncertainty on $f_d(\text{C}) = 0.57 \pm 0.12$), C/O abundances alone mildly favor continuous-replenishment SB dust at $\chi_{\rm sput} \sim 0.005\text{ cm}^{-3}\text{ Myr}$ while disfavoring old/heavily-sputtered SB interiors ($\chi_{\rm sput} \gtrsim 0.05$).

---

## 6. Full 8-Parameter Bayesian MCMC Posteriors, Sensitivity Matrix, and Radioactive Clocks

### 6.1 Orthogonalized Multi-Chain Adaptive MCMC Posteriors (4 Chains $\times$ 80,000 Steps = 320,000 Draws)
Parameterizing the unified model in orthogonalized $(\epsilon_{\rm eff} \equiv \epsilon F_{\rm Fe},\, \log_{10}\chi_{\rm sput})$ eliminates the $\epsilon \cdot F_{\rm Fe} = \text{const}$ banana ridge and yields rapid, uniform convergence across all 8 parameters:
- **M6b (+ Peron+2024 Vela WTS prior)**: $\text{acc} = 0.160$, $\max\hat{R} = 1.0011$, $\min\text{ESS} = 2976$.
- **M6a (No Peron prior)**: $\text{acc} = 0.161$, $\max\hat{R} = 1.0020$, $\min\text{ESS} = 2959$.

| Parameter / Derived Quantity | M6b (+ Peron+24) Median [68% CI] | M6b 95% CI | M6b $\hat{R}$ / ESS | M6a (No Peron) Median [95% CI] |
|---|---:|---:|---:|---:|
| $f_{\rm SB}$ (SB fraction of SC gas) | $0.9470\;[0.8807,\, 0.9850]$ | $[0.7919,\, 0.9980]$ | 1.0008 / 3350 | $0.9389\;[0.7593,\, 0.9974]$ |
| $\log_{10}(T_{\rm SB}/\text{K})$ | $6.8020\;[6.5763,\, 6.9439]$ | $[6.3295,\, 6.9911]$ | 1.0011 / 3594 | $6.7848\;[6.2928,\, 6.9902]$ |
| $\epsilon_{\rm eff} = \epsilon F_{\rm Fe}$ | $19.50\;[16.91,\, 22.86]$ | $[14.84,\, 27.35]$ | 1.0002 / 2976 | $20.07\;[15.03,\, 28.63]$ |
| $x_w$ (WTS gas fraction) | $0.0736\;[0.0651,\, 0.0836]$ | $[0.0581,\, 0.0956]$ | 1.0004 / 4179 | $0.0770\;[0.0597,\, 0.1024]$ |
| $x_d^{\rm ej}$ (fresh CCSN dust frac) | $0.0174\;[0.0048,\, 0.0424]$ | $[0.0007,\, 0.0763]$ | 1.0006 / 3914 | $0.0180\;[0.0007,\, 0.0803]$ |
| $\log_{10}(\chi_{\rm sput} / \text{cm}^{-3}\text{ Myr})$ | $-2.307\;[-3.305,\, -1.554]$ | $[-3.893,\, -1.125]$ | 1.0010 / 4215 | $-2.293\;[-3.877,\, -1.126]$ |
| $Z_{\rm src}/Z_\odot$ | $1.0105\;[0.9467,\, 1.0749]$ | $[0.8870,\, 1.1369]$ | 1.0001 / 5130 | $0.9958\;[0.8711,\, 1.1240]$ |
| $w_{E_{\min}}$ (H/He $E_{\min}$ weight) | $0.6583\;[0.3426,\, 0.8891]$ | $[0.0782,\, 0.9816]$ | 1.0008 / 4233 | $0.6701\;[0.0901,\, 0.9826]$ |
| *Derived*: $f_{^{56}\text{Fe}}^{\rm ej}$ (fresh CCSN Fe frac) | $0.0150\;[0.0041,\, 0.0365]$ | $[0.0006,\, 0.0658]$ | (6000 draws) | — |
| *Derived*: undecayed $(^{60}\text{Fe}/^{56}\text{Fe})_{\rm gal}$ (decayed $^{56}\text{Fe}$ denom.) | $1.26\times 10^{-5}\;[3.47\times 10^{-6},\, 3.07\times 10^{-5}]$ | $[5.13\times 10^{-7},\, 5.53\times 10^{-5}]$ | (6000 draws) | — |
| *Derived*: raw $\epsilon$ | $22.68\;[18.95,\, 29.96]$ | $[16.32,\, 44.70]$ | (6000 draws) | — |
| *Derived*: $F_{\rm C}$ (sputtered C survival) | $0.584\;[0.380,\, 0.958]$ | $[0.240,\, 0.989]$ | (6000 draws) | — |
| *Derived*: pred $(^{22}\text{Ne}/^{20}\text{Ne})/\text{SW}$ | $5.087\;[4.803,\, 5.374]$ | $[4.512,\, 5.655]$ | (6000 draws) | — |
| *Derived*: pred $(^{58}\text{Fe}/^{56}\text{Fe})/\text{SS}$ | $1.100\;[1.028,\, 1.175]$ | $[0.965,\, 1.256]$ | (6000 draws) | — |
| *Derived*: $\Delta t_{^{60}\text{Fe}}$ (Myr, conditional on low-tail Binns+16 draw) | $1.35\;[0.33,\, 3.16]$ | $[0.07,\, 6.17]$ | ($n=235/6000$) | — |
| *Derived*: $(^{59}\text{Ni}/^{60}\text{Ni})_{\rm prim}$ at $\Delta t_{^{60}\text{Fe}}$ | $2.4\times 10^{-8}\;[1.2\times 10^{-15},\, 4.1\times 10^{-4}]$ | $[4.6\times 10^{-27},\, 5.2\times 10^{-3}]$ | ($n=235/6000$) | — |

### 6.2 Systematic Sensitivity Matrix (11 Data & Stellar-Yield Scenarios)

| Scenario | M2 $\chi^2$ | M2 $R_{58/56}$ | M4 $\chi^2$ | M4 $R_{58/56}$ | M4 $x_w$ (%) | M4 $x_d^{\rm ej}$ (%) | M4 $\epsilon$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Baseline (ACE-CRIS + LC18 Prantzos18 Set R clean54) | 68.73 | 1.060 | 68.73 | 1.060 | 6.71 | 0.0 | 17.25 |
| **Metals-only $Z \ge 6$** (25 elem + 9 iso, no H/He slope) | 66.02 | 1.060 | 66.02 | 1.060 | 6.72 | 0.0 | 17.20 |
| **Ulysses-HET $^{58}\text{Fe}/^{56}\text{Fe}$ ($1.14 \pm 0.38$)** | **57.74** | **1.059** | **57.74** | **1.059** | **6.72** | **0.0** | **17.41** |
| Boschini+2020 $^{22}\text{Ne}/^{20}\text{Ne}$ ($4.31\times$ SC) | 67.09 | 1.051 | 67.09 | 1.051 | 5.26 | 0.0 | 16.01 |
| LC18 pure rotating $v = 150\text{ km s}^{-1}$ | 66.20 | 1.060 | 66.20 | 1.060 | 4.51 | 0.0 | 16.19 |
| LC18 non-rotating $v = 0\text{ km s}^{-1}$ | 71.79 | 1.059 | 71.79 | 1.059 | 9.06 | 0.0 | 18.51 |
| LC18 Set F (all $M \le 120\,M_\odot$ explode) | 68.73 | 1.060 | 68.73 | 1.060 | 6.71 | 0.0 | 17.25 |
| LC18 Set R RAW (incl. `015a150` $^{54}\text{Fe}$ spike) | 68.73 | 1.060 | 68.73 | 1.060 | 6.71 | 0.0 | 17.25 |
| **Cure D: Pure WC-phase WR dust ($x_d^{\rm WR}$)** | 68.73 | 1.060 | 68.73 | 1.060 | 6.71 | 0.0 | 17.25 |
| T21 Geneva elemental winds + LC18 isotopes | 77.64 | 1.052 | 77.64 | 1.052 | 6.67 | 0.0 | 19.78 |
| Geneva WR high-$^{58}\text{Fe}$ ($R_{58}=4.0\times, R_{22}=21.2\times$) | 76.03 | 1.193 | 76.03 | 1.193 | 7.48 | 0.0 | 20.69 |

Every single scenario confirms the robustness of our findings:
- Dropping H and He entirely (**Metals-only $Z \ge 6$**) shifts $x_w$ by $0.01\%$ ($6.71\% \to 6.72\%$) and $\epsilon$ by $0.05$ ($17.25 \to 17.20$), proving zero sensitivity to H/He $E_{\min}$ assumptions.
- Substituting Ulysses-HET $^{58}\text{Fe}/^{56}\text{Fe}$ reduces $\chi^2$ by **$-10.99$** with zero extra parameters.
- Across LC18 rotation models ($v = 0, 150$, Prantzos18), Set F, raw Set R, Cure D (WC-phase dust), and Geneva WR, the MLE $x_d^{\rm ej}$ stays clamped at $0.0\%$ and $R_{58/56}$ never exceeds $1.06$ (LC18) or $1.19$ (Geneva WR).

---

## 7. Weakest Step & Exact Reproduction Command

### Weakest Step / Key Caveats
1. **Nuclear fragmentation cross-sections for Fe/Mg/Si** outside Binns et al. (2005) Table A1 ($^{24}\text{Mg}, ^{28}\text{Si} \to \text{Ne}$) rely on literature parametrizations (Webber+1990/1998/2003; Tsao–Silberberg) inside a stationary energy-loss leaky-box model rather than a 3D diffusive-reacceleration halo PDE (GALPROP/DRAGON). Although we explicitly propagate $\pm 15\text{--}30\%$ correlated cross-section uncertainties and confirm $\sigma_{\rm prop}(^{58}\text{Fe}/^{56}\text{Fe}) = 0.039 \ll \sigma_{\rm obs} = 0.231$, subtle systematic shifts in Ulysses-HET vs ACE-CRIS $^{25,26}\text{Mg}/^{24}\text{Mg}$ ($\sigma_{\rm prop} = 0.08$) can moderately shift the upper tail of $Z_{\rm src}/Z_\odot$ (by $\sim \pm 0.05$).
2. **Stellar yield model coverage**: Our main isotopic yields come from Limongi & Chieffi (2018) plus a parametric Geneva WR high-$^{58}\text{Fe}$ sensitivity check; we did not integrate rotating binary-stripped WR yields (e.g., Brinkman et al. 2019/2023) or weak $s$-process $Z \ge 30$ yields, nor did we model a separate near-Chandrasekhar SN Ia iron-dust reservoir (which our trilemma identifies as the prime surviving theoretical alternative if ACE-CRIS $^{58}\text{Fe}/^{56}\text{Fe} \ge 1.6$ is confirmed by future missions).
3. **Thermal sputtering grain-size distribution**: Our bimodal THEMIS-like grain model assumes a fixed small-carbonaceous mass fraction $f_{\rm small,C} = 0.45$ and continuous steady-state cloud replenishment; variations in $f_{\rm small,C} \in [0.25, 0.65]$ shift the optimal $\chi_{\rm sput}$ scale by a factor of $\sim 2$, though the qualitative separation between mild ($\chi_{\rm sput} \sim 0.005$) and heavy ($\chi_{\rm sput} \ge 0.05$) sputtering and the $\Delta\chi^2 \sim 1.7$ weakness of C/O alone remain unchanged.

### Exact Reproduction Command
All input data tables are self-contained inside `submission/PC-003227/data/` (derived from raw downloaded tables via [extract_data.py](file://extract_data.py)). To reproduce every calculation, limiting-case test, convergence table, sensitivity scan, and multi-chain MCMC posterior (writing `submission/PC-003227/results_summary.json` in ~3.8 minutes on $\le 2$ CPU cores):

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 submission/PC-003227/run_inference.py
```

Individual verification modules can also be run standalone:
- `OMP_NUM_THREADS=2 python3 submission/PC-003227/propagation.py` (Galactic leaky-box + Blasi & Morlino cavity BVP, analytical limits, $N_E/N_r/N_{\rm MC}$ convergence)
- `OMP_NUM_THREADS=2 python3 submission/PC-003227/dust_sputtering.py` (Bimodal SB thermal sputtering, Ellison+97 timescales, $N_a$ convergence)
- `OMP_NUM_THREADS=2 python3 submission/PC-003227/model_and_bounds.py` (Exact Analytic Upper-Bound Theorem, Tatischeff+2021 Table 4 & Binns+2005 limiting cases)

## 8. Verified References (All Directly Opened & Checked)
- Binns, W. R., et al. (2005), ApJ 634, 351 (arXiv:astro-ph/0508398)
- Binns, W. R., et al. (2007/2008), SSRv 130, 439 (arXiv:0707.4645); NewAR 52, 427
- Binns, W. R., et al. (2016), Science 352, 677
- Blasi, P., & Morlino, G. (2024), MNRAS 527, 8118 (arXiv:2307.11663)
- Boschini, M. J., et al. (2020), ApJS 250, 27 (arXiv:2006.01337)
- Connell, J. J. (2001), Proc. 27th ICRC, 5, 1751 (via CRDB v4)
- Gabici, S., et al. (2019), IJMPD 28, 1930022 (arXiv:1903.11584)
- Limongi, M., & Chieffi, A. (2018), ApJS 237, 13 (arXiv:1805.09640) & official INAF ORFEO yield tables
- Lingenfelter, R. E. (2019), ApJS 245, 30 (arXiv:1903.06330)
- Peron, G., et al. (2024), Nature Astronomy (arXiv:2407.07509)
- Prantzos, N. (2012), A&A 538, A80 (arXiv:1112.4343)
- Prantzos, N., et al. (2018), MNRAS 476, 3432 (arXiv:1802.02824)
- Tatischeff, V., Raymond, J. C., Duprat, J., Gabici, S., & Recchia, S. (2021), MNRAS 508, 1321 (arXiv:2106.15581)
- Wiedenbeck, M. E., et al. (1999), ApJ 523, L61; Wiedenbeck, M. E., et al. (2001), AdSpR 27, 773 (via CRDB v4)
