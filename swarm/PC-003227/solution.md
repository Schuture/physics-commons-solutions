# Unified Multi-Reservoir Solution to the Origin of Metal and Isotope Enhancements in Galactic Cosmic-Ray Sources (PC-003227)

## 1. Executive Summary and Main Quantitative Results

We investigate the astrophysical origin of elemental and isotopic enhancements in Galactic cosmic-ray sources (GCRSs) by constructing a unified, self-consistent four-reservoir model—combining **hot superbubble (SB) plasma**, **warm interstellar medium (WNM/WIM)**, **massive-star wind termination shocks (WTSs)**, and **refractory dust grains (ISM dust, thermally sputtered SB dust, and freshly condensed CCSN/WR ejecta dust)**—coupled to:
1. A self-consistent Galactic leaky-box spallation solver with Bethe–Bloch ionization losses and Gleeson–Axford modulation inverting live CRDB v4 space-mission isotopic data (ACE-CRIS & Ulysses-HET, 9 stable isotopic ratios from Ne to Ni) with full correlated cross-section and grammage uncertainty propagation;
2. A stationary spherical advection–diffusion–spallation boundary-value solver for compact star-cluster cavities (Blasi & Morlino 2024, MNRAS 527, 8118, arXiv:2307.11663);
3. A size-resolved bimodal (THEMIS/MRN) thermal dust sputtering model in hot SB plasma coupled to Ellison et al. (1997) grain acceleration timescales;
4. Official INAF ORFEO Limongi & Chieffi (2018, ApJS 237, 13, arXiv:1805.09640) solar-metallicity stellar yields (Set R, Set I, Set F, and all 27 time-resolved wind trajectories weighted by instantaneous mechanical wind power following Voss et al. 2009), alongside Geneva Wolf–Rayet benchmarks (Meynet & Maeder 2005); and
5. All 27 primary/mostly-primary elemental GCR source abundances (H–Zr; Tatischeff et al. 2021, MNRAS 508, 1321, arXiv:2106.15581, Table 3) and the independent radioactive clocks $^{60}\text{Fe}/^{56}\text{Fe}$ (Binns et al. 2016) and $^{59}\text{Ni}/^{60}\text{Ni}$ (Wiedenbeck et al. 1999).

All joint fits and cavity-density profile limits below are **strictly prior-free on the WTS gas fraction $x_w$**. In particular, we do *not* impose $x_w \le 10\%$ as an observational bound from Peron et al. (2024, Nature Astronomy, arXiv:2407.07509): that study derives a calorimetric *lower limit* on star-cluster cosmic-ray acceleration efficiency ($\eta_{\min} \approx 0.5\%$, implying a sizable wind contribution $\varepsilon_w \gg 1\%$, quoted roughly as $\sim 1\text{--}10\%$ overall) from Fermi-LAT observations of young Vela clusters, and notes that matching $(^{22}\text{Ne}/^{20}\text{Ne})_{\rm GCRS}$ without $A/Q$ rigidity bias requires $\varepsilon_w \sim 16\%$ wind material (corresponding to $\eta_{\max} \sim 10\%$). We also explicitly report the **poor absolute goodness of fit** of the full 35-observable model ($\chi^2/\text{dof} = 66.96/27 = 2.48$, $p = 3.0\times 10^{-5}$ in M6; driven by ACE-CRIS $^{58}\text{Fe}/^{56}\text{Fe}$, $^{57}\text{Fe}/^{56}\text{Fe}$, Ulysses $^{26}\text{Mg}/^{24}\text{Mg}$, semi-volatile Na, and unmodeled weak $s$-process ultra-heavy elements $Z = 31\text{--}39$) and present both nominal and overdispersion-adjusted ($F$-test / $\chi^2_{\rm red}$-scaled) uncertainty intervals alongside a well-fit subset check.

Our four principal findings address the open quantitative questions left unaddressed by Tatischeff et al. (2021):

1. **Exact Analytic Upper-Bound Theorem on $^{58}\text{Fe}/^{56}\text{Fe}$ from Gas-Phase WTS Acceleration**:
   Because preferential refractory dust acceleration ($\epsilon_{\rm eff} = \epsilon_{\rm dust}/\epsilon_{\rm gas} \times F_{\rm Fe} \approx 20$, $f_d(\text{Fe}) = 0.97$) overwhelmingly dilutes gas-phase iron, and because He-burning produces $^{22}\text{Ne}$ $>20\times$ more efficiently than weak $s$-process $^{58}\text{Fe}$ (leaving the nucleosynthetic leverage $(R_{58/56}^{\rm WTS}-1)/(R_{22/20}^{\rm WTS}-R_{22/20}^{\rm GCRS})$ nearly invariant across stellar rotation velocities $v_{\rm rot} = 0, 150, 300\text{ km s}^{-1}$ and even pure WC-phase winds), gas-phase WTS acceleration pegged to $(^{22}\text{Ne}/^{20}\text{Ne})_{\rm GCRS}$ satisfies a strict closed-form upper bound when dust is unenriched ISM dust ($x_d^{\rm ej}=0$, $Z_{\rm src}=Z_\odot$):
   - Under Tatischeff et al. (2021) Eq. (4) ($f_d^{\rm w}(\text{Fe}) = 0.97$), WTS supplies only $f_{\rm Fe}^{\rm WTS} = 0.22\%$ of GCR Fe, giving $R_{58/56} = 1.0019$ (analytic upper bound $1.0021$).
   - Even after correcting WTS to physically dust-free winds ($f_d^{\rm w} = 0$, $n_{\rm cav} = 0$), WTS supplies $f_{\rm Fe}^{\rm WTS} = 6.80\%$ of GCR Fe (Prantzos+2018 LC18 mix), yielding **$R_{58/56} = 1.0590$ (upper bound $1.0691$)**, and across all LC18 rotation models and pure WC-phase winds **$R_{58/56} \le 1.0631$ (upper bound $\le 1.0780$)**—falling $2.3\sigma$ below Binns et al. (2008) ($1.69 \pm 0.27$) and $3.3\sigma$ below our CRDB ACE-CRIS inversion ($1.831 \pm 0.235$). Even under a generous Geneva WR benchmark ($R_{58/56}^{\rm WR} = 4.0\times$, $\epsilon = 20.2$), $R_{58/56} = 1.2162$ (upper bound $1.2566$), and compact-cluster cavity spallation ($n_{\rm cav} = 10\text{ cm}^{-3}$) suppresses this further to $R_{58/56} \le 1.0233$ ($1.0065$ for LC18).

2. **Prior-Free Upper Bound on Compact Star-Cluster Cavity Density (Blasi & Morlino Benchmark Geometry)**:
   Solving Blasi & Morlino (2024) Eq. (7) with their Kraichnan diffusion law ($D(p) \propto \beta (p/Z)^{1/2}$, $D_0 = 3\times 10^{26}\text{ cm}^2\text{ s}^{-1}$) and benchmark cluster cavity geometry ($R_s = 24.3\text{ pc}$, $R_b = 139.0\text{ pc}$; Blasi & Morlino Eqs. 2–3) shows that at $n_{\rm cav} = 10\text{ cm}^{-3}$ ($E = 1\text{ GeV/n}$), escape survival drops to $S_{\rm cav}(^{20}\text{Ne}) = 0.09178$ and $S_{\rm cav}(^{56}\text{Fe}) = 0.01713$ ($S_{\rm Fe}/S_{\rm Ne} = 0.1866$). Without any prior on $x_w$, matching $(^{22}\text{Ne}/^{20}\text{Ne})_{\rm GCRS}$ at $n_{\rm cav} = 10\text{ cm}^{-3}$ forces $x_w = 47.6\%$ in the full 8-parameter unified model M6+$n_{\rm cav}$ ($48.7\%$ in the restricted unsputtered 5-parameter model M4+$n_{\rm cav}$), degrading the joint fit monotonically by **$\Delta\chi^2 = +13.24$** in M6+$n_{\rm cav}$ (**$+18.07$** in M4+$n_{\rm cav}$) due to Ne depletion and wind N/C/H/isotopic mismatch.
   - In the full 8-parameter **M6+$n_{\rm cav}$** profile ($\chi^2_{\min} = 66.96$, $\text{dof} = 27$, $\chi^2/\text{dof} = 2.48$, $p = 3.0\times 10^{-5}$), the nominal profile-likelihood limit is **$n_{\rm cav} \le 1.10\text{ cm}^{-3}$** (95% one-sided boundary CL, $\Delta\chi^2 = 2.71$) and **$n_{\rm cav} \le 1.75\text{ cm}^{-3}$** (95% two-sided Wilks CL, $\Delta\chi^2 = 3.84$). Accounting for the poor absolute fit yields **$n_{\rm cav} \le 2.34\text{ cm}^{-3}$** (95% one-sided) / **$\le 4.28\text{ cm}^{-3}$** (95% two-sided) with a free elemental systematic floor ($\sigma_{\rm sys} = 14.9\%$, $\chi^2_{\rm el} = 27.6/26$, exact log-determinant LRT $\Delta(-2\ln\mathcal{L}) = +6.56$ at $10\text{ cm}^{-3}$), and relaxes under a uniform $F_{1,27}$-ratio adjustment ($s^2 = \chi^2_{\min}/\text{dof} = 2.48$) to **$n_{\rm cav} \le 4.38\text{ cm}^{-3}$** (95% one-sided; $3.95\text{ cm}^{-3}$ via $\Delta\chi^2/s^2$) and **$n_{\rm cav} \le 7.36\text{ cm}^{-3}$** (95% two-sided; at $n_{\rm cav} = 10\text{ cm}^{-3}$, $F = 5.34$, $p_F = 0.029$).
   - In the restricted 5-parameter **M4+$n_{\rm cav}$** profile ($\chi_{\rm sput} = 0$, $f_{\rm SB} = 1$, $Z_{\rm src} = 1$; $\chi^2_{\min} = 68.73$, $\text{dof} = 30$, $\chi^2/\text{dof} = 2.29$, $p = 7.2\times 10^{-5}$), the nominal 95% bounds are **$n_{\rm cav} \le 0.76\text{ cm}^{-3}$** (one-sided) / **$\le 1.16\text{ cm}^{-3}$** (two-sided), relaxing under the $F_{1,30}$ test to **$\le 2.34\text{ cm}^{-3}$** (one-sided) / **$\le 3.96\text{ cm}^{-3}$** (two-sided; $F(10\text{ cm}^{-3}) = 7.89$, $p_F = 0.0087$).
   - On the well-fit subset ($Z \le 30$ excluding Na + Ulysses-HET $^{58}\text{Fe}$, where M6 achieves an acceptable $\chi^2/\text{dof} = 25.22/16 = 1.58$, $p = 0.066$), $\Delta\chi^2(10\text{ cm}^{-3}) = +12.05$, giving nominal 95% one-sided **$n_{\rm cav} \le 2.42\text{ cm}^{-3}$** (two-sided $\le 3.36\text{ cm}^{-3}$) and $F$-adjusted 95% one-sided **$\le 4.14\text{ cm}^{-3}$** (two-sided $\le 6.00\text{ cm}^{-3}$). All density bounds apply specifically to this benchmark cavity size and $D_0$ (tightening for Blasi & Morlino's lower $D_0 = 1.1\times 10^{25}\text{ cm}^2\text{ s}^{-1}$ and relaxing for much smaller cavities such as $R_s = 10\text{ pc}, R_b = 50\text{ pc}$).

3. **Quantitative Resolution of the $^{58}\text{Fe}/^{56}\text{Fe}$ Trilemma via Prior-Free Joint 27-Element + 9-Isotope + $^{60}\text{Fe}$/$^{59}\text{Ni}$ Inference**:
   In the full 8-parameter prior-free unified model (**M6**, 320,000 multi-chain MCMC draws, $\max\hat{R} = 1.0020$, $\min\text{ESS} = 2959$; MLE $\chi^2/\text{dof} = 66.96/27 = 2.48$, $p = 3.0\times 10^{-5}$), all four standard astrophysical mechanisms proposed to elevate $^{58}\text{Fe}/^{56}\text{Fe}$ are tightly clamped by orthogonal elemental and isotopic constraints:
   - **Cure A (Fresh CCSN ejecta dust $x_d^{\rm ej}$)**: Because CCSN ejecta are $\alpha$-enhanced ($\text{Si/Fe} = 3.36\times$, $\text{Mg/Fe} = 1.70\times$, $\text{Ni/Fe} = 2.39\times$) and depleted in $^{29}\text{Si}/^{28}\text{Si}$ ($0.57\times$) and $^{60}\text{Ni}/^{58}\text{Ni}$ ($0.56\times$) in LC18 Set R, the prior-free joint fit restricts **$x_d^{\rm ej} < 6.70\%$** (one-sided 95% CL; 95% equal-tailed CI $[0.07\%, 8.03\%]$; median $1.80\%$) and fresh CCSN iron fraction **$f_{^{56}\text{Fe}}^{\rm ej} < 5.65\%$** (one-sided 95% CL; 95% CI $[0.06\%, 6.74\%]$; median $1.57\%$). Using the physically decayed CCSN $^{56}\text{Fe}$ yield (including $0.070\,M_\odot$ of explosive $^{56}\text{Ni} \to ^{56}\text{Fe}$ within 77 days, giving pure-CCSN $(^{60}\text{Fe}/^{56}\text{Fe})_{\rm CCSN} = 8.409\times 10^{-4}$), this Galactic-mean cap predicts undecayed $^{60}\text{Fe}/^{56}\text{Fe} = 1.32\times 10^{-5}$ (68% CI $[3.61\times 10^{-6}, 3.14\times 10^{-5}]$, **one-sided 95% UL $4.75\times 10^{-5}$**, 95% equal-tailed CI $[5.00\times 10^{-7}, 5.67\times 10^{-5}]$)—below Binns et al. (2016)'s central ACE-CRIS measurement $(7.5 \pm 2.9)\times 10^{-5}$ and compatible only with its $-1\sigma$ tail ($497/12000 = 4.1\%$ of posterior draws exceed random draws from Binns+2016; conditional $\Delta t = 1.20^{+2.01}_{-0.90}\text{ Myr}$ and $(^{59}\text{Ni}/^{60}\text{Ni})_{\rm prim} = 1.3\times 10^{-7}$, one-sided 95% $< 3.6\times 10^{-3} \ll 0.055$ Wiedenbeck+1999 limit). Under overdispersion tempering ($s^2 = 2.48$), the one-sided 95% limits widen to $x_d^{\rm ej} < 11.96\%$, $f_{^{56}\text{Fe}}^{\rm ej} < 10.11\%$, and undecayed $^{60}\text{Fe}/^{56}\text{Fe} \le 8.50\times 10^{-5}$, still far too small to lift $^{58}\text{Fe}/^{56}\text{Fe}$.
   - **Cure B (Inner-Galaxy metallicity baseline $Z_{\rm src}/Z_\odot$, Prantzos 2012)**: Clamped by solar-to-sub-solar Ulysses-HET $^{25,26}\text{Mg}/^{24}\text{Mg}$ ($0.833 \pm 0.099$, $0.794 \pm 0.097$) and $^{29,30}\text{Si}/^{28}\text{Si}$ ($1.010 \pm 0.095$, $0.964 \pm 0.136$) to **$Z_{\rm src}/Z_\odot = 0.996 \pm 0.065$ (95% CI: $[0.871, 1.124]$**; tempered $s^2=2.48$: $0.972^{+0.098}_{-0.101}$, 95% CI $[0.781, 1.176]$), ruling out a high-$Z$ inner-Galaxy origin for $^{58}\text{Fe}$.
   - **Cure C (Bulk superbubble wind mixing, M1 / Tatischeff Model 2)**: Excluded by $\Delta\chi^2 = +58.6$ over M2 ($\chi^2 = 127.3$ vs $68.7$), forcing $x_w = 93.5\%$, overpredicting N/Ne, and still giving $R_{58/56} = 1.001$.
   - **Cure D (Pure WC-phase WR dust $x_d^{\rm WR}$)**: Clamped to $x_d^{\rm WR} = 0.0\%$ ($\Delta\chi^2 = 0.0$) by C/Fe and $^{25,26}\text{Mg}/^{24}\text{Mg}$ overproduction.
   - Across the entire 8-parameter prior-free unified posterior (M6), **$(^{58}\text{Fe}/^{56}\text{Fe})_{\rm GCRS}/{\rm SS} = 1.086^{+0.076}_{-0.073}$ (95% CI: $[0.947, 1.244]$**; tempered $s^2 = 2.48$: **$1.086^{+0.125}_{-0.117}$, 95% CI $[0.865, 1.343]$**), establishing a robust residual tension with ACE-CRIS ($1.831 \pm 0.235$) that vanishes completely under Ulysses-HET $^{58}\text{Fe}/^{56}\text{Fe}$ ($1.144 \pm 0.38$, reducing $\chi^2$ by $-11.0$ in M2 and $-11.4$ in M6 with zero extra parameters). Thus, reconciling all elemental and isotopic GCR observations requires *either* (i) true GCR $^{58}\text{Fe}/^{56}\text{Fe}$ near the Ulysses-HET / lower ACE-CRIS range within experimental and spallation systematics, *or* (ii) a non-standard, $\alpha$-neutral, neutron-rich Fe-selective dust component (such as near-Chandrasekhar / high-density SN Ia iron grains) not present in standard massive-star winds or CCSN ejecta.

4. **Superbubble Thermal Dust Sputtering vs Warm-ISM Dust (Resolving Tatischeff et al. 2021 Sec. 5.3)**:
   Bimodal size-resolved thermal sputtering in hot SB plasma preferentially destroys small carbonaceous/PAH grains ($a_0 = 1.5\text{ nm}$) while preserving large silicate/Fe grains ($a_0 = 140\text{ nm}$): at $T_{\rm SB} = 4\text{ MK}$ and $\chi_{\rm sput} \equiv n_H \tau_{\rm SN} = 0.005\text{ cm}^{-3}\text{ Myr}$, $F_{\rm C} = 0.572$ ($f_{d,\rm eff}(\text{C}): 0.57 \to 0.326$) whereas $F_{\rm Fe} = 0.920$ (at the profiled fit temperature $\log T_{\rm SB} = 7.0$, $F_{\rm C} = 0.558$ and $F_{\rm Fe} = 0.909$). Mild SB sputtering ($\chi_{\rm sput} \approx 0.0045\text{ cm}^{-3}\text{ Myr}$) improves the C/O and C/Fe match ($C_{\rm mod}/C_{\rm obs}: 1.211 \to 0.964$, $\Delta\chi^2_{\rm el} = -1.7$), yielding prior-free M6 posterior $\chi_{\rm sput} = 0.0051^{+0.0231}_{-0.0045}\text{ cm}^{-3}\text{ Myr}$ and $F_{\rm C} = 0.57^{+0.38}_{-0.19}$. Heavy sputtering ($\chi_{\rm sput} \ge 0.05\text{ cm}^{-3}\text{ Myr}$) is disfavored mildly by $\chi^2$ ($\Delta\chi^2 = +1.6\text{ to }+3.2$) and severely by Ellison et al. (1997) acceleration physics: maintaining $\epsilon_{\rm eff} = \epsilon F_{\rm Fe} \approx 20$ requires raw $\epsilon \ge 34\text{--}68$, compounding the $t_{\rm SNR}/t_{\rm loss} = 0.167$ injection suppression in tenuous ($n = 0.01\text{ cm}^{-3}$) superbubbles relative to WIM ($t_{\rm loss} = 0.02\text{ Myr} < t_{\rm SNR} = 0.1\text{ Myr}$). Finally, the prior-free joint fit yields superbubble volatile share **$f_{\rm SB} = 0.939^{+0.044}_{-0.076}$ (95% CI $[0.759, 0.997]$; one-sided 95% lower bound $> 0.795$**; tempered $s^2 = 2.48$: $0.859^{+0.100}_{-0.187}$, 95% CI $[0.368, 0.994]$) and WTS gas mixing fraction **$x_w = 7.70^{+1.14}_{-0.93}\%$ (95% CI $[5.97\%, 10.24\%]$**; tempered $s^2 = 2.48$: $8.84^{+2.34}_{-1.76}\%$, 95% CI $[5.83\%, 14.16\%]$). At the M6 MLE ($x_w = 6.65\%$), WTS winds supply $4.97\%$ of all GCR nuclei ($9.08\%$ of nucleons and $17.5\%$ of $Z \ge 6$ metals), lying above the calorimetric lower limit ($\varepsilon_w \gg 1\%$) from Vela young clusters (Peron et al. 2024).

---

## 2. Exact Scope, Data Provenance, and Physical Assumptions

### 2.1 Primary Data Inputs (All Stored Verbatim in `data/`)
1. **Elemental GCR Source Abundances** ([tatischeff2021_table3.json](file://data/tatischeff2021_table3.json)): Verbatim digitization of Table 3 of Tatischeff et al. (2021, MNRAS 508, 1321, arXiv:2106.15581) covering all 27 primary/mostly-primary elements from H ($Z=1$) through Zr ($Z=40$) normalized to $\text{Fe}=1000$, including both $E_{\min} = 100\text{ keV/n}$ and $E_{\min} = 3\text{ MeV/n}$ H/He normalizations, Lodders (2003) / Standard Cosmic (SC) abundances, ISM dust depletion fractions $f_d \pm \sigma_{f_d}$, and $(1-X_0)(A/Q)$ rigidity injection factors across WNM, WIM, hot SB ($\log T = 6, 7$), and WTS winds.
2. **Space-Mission Isotopic Measurements** ([crdb_isotopes.json](file://data/crdb_isotopes.json)): Live REST query from **CRDB v4** (Maurin et al. 2014, 2020, 2023) for 1 AU observations of $^{21,22}\text{Ne}/^{20}\text{Ne}$ (ACE-CRIS, Binns et al. 2005, ApJ 634, 351), $^{25,26}\text{Mg}/^{24}\text{Mg}$ and $^{29,30}\text{Si}/^{28}\text{Si}$ (Ulysses-HET, Connell 2001), $^{54,57,58}\text{Fe}/^{56}\text{Fe}$ and $^{60}\text{Ni}/^{58}\text{Ni}$ (ACE-CRIS, Wiedenbeck et al. 2001; plus Ulysses-HET $^{58}\text{Fe}/^{56}\text{Fe} = 0.0044 \pm 0.00115$ from Connell 2001), $^{60}\text{Fe}/^{56}\text{Fe} = (7.5 \pm 2.9)\times 10^{-5}$ (Binns et al. 2016, Science 352, 677), and $^{59}\text{Ni}/^{60}\text{Ni} < 0.055$ (Wiedenbeck et al. 1999; Lingenfelter 2019, ApJS 245, 30), referenced to Lodders et al. (2009) solar ratios (with solar wind $^{22}\text{Ne}/^{20}\text{Ne} = 0.0735$).
3. **Massive-Star Nucleosynthesis & Time-Resolved Wind Yields** ([lc18_yields_derived.json](file://data/lc18_yields_derived.json)): Extracted directly from official INAF ORFEO Limongi & Chieffi (2018, ApJS 237, 13) solar-metallicity tables (`Set R`, `Set I`, `Set F`, and all 27 time-resolved wind trajectories `a013r000wnd`–`a120r300wnd` in `A_wind.tgz`), IMF-integrated ($\alpha = 2.35$, $M \in [13, 120]\,M_\odot$) using:
   - The empirical rotation-velocity mixture of Prantzos et al. (2018, MNRAS 476, 3432, arXiv:1802.02824) at solar $Z$ (baseline), plus pure $v_{\rm rot} = 0, 150, 300\text{ km s}^{-1}$ and $50/50$ $v=0/300$ sensitivity variants;
   - First-principles time-resolved WTS yield weighting by instantaneous mechanical wind power $L_w(t) = \frac{1}{2}\dot{M}(t) v_\infty(t)^2$ using the evolutionary-stage terminal velocity prescription of Voss et al. (2009, A&A 504, 531) (yielding $(^{22}\text{Ne}/^{20}\text{Ne})_{\rm WTS} = 1.707 = 23.2\times\text{SW}$ and $(^{58}\text{Fe}/^{56}\text{Fe})_{\rm WTS} = 1.868\times\text{SS}$), plus unweighted total winds (`wind_unw`) and pure WC-phase winds (`wc_phase_only`, $R_{22/20} = 117.1\times$, $R_{58/56} = 5.35\times$);
   - Undecayed (`.nod`) yields for radioactive $^{60}\text{Fe}$ and $^{59}\text{Ni}$ divided by physically **decayed** CCSN $^{56}\text{Fe}$ (`8.501e-4`, including $0.070\,M_\odot$ of explosive $^{56}\text{Ni} \to ^{56}\text{Fe}$ decay within 77 days) and decayed $^{60}\text{Ni}$: $(^{60}\text{Fe}/^{56}\text{Fe})_{\rm CCSN} = 8.409\times 10^{-4}$ ($5.884\times 10^{-4}$ relative to total massive-star $^{56}\text{Fe}$), $(^{59}\text{Ni}/^{56}\text{Fe})_{\rm CCSN} = 2.213\times 10^{-3}$.
   - **Data-quality discovery**: Direct mass-by-mass inspection of LC18 Set R identified the known anomalous $^{54}\text{Fe}$ overproduction spike in the rotating $15\,M_\odot$ model `015a150` ($0.276\,M_\odot$, $155\times$ solar; documented in Prantzos et al. 2018, pp. 12, 16, 27). We therefore test both `ccsn_only_setR_clean54` (interpolating `015a150` $^{54}\text{Fe}$ across neighbors) and raw `ccsn_only_setR` plus `tot_setF` (all $M \le 120\,M_\odot$ exploding) in the sensitivity matrix; all conclusions are invariant.

### 2.2 Explicit Scope & Modeling Assumptions
- Elemental injection follows the Tatischeff et al. (2021) linear rigidity scaling $f_{A/Q}(i) = (1-X_0)(A/Q)$ in the gas phase and mass-independent dust sputtered-ion injection $\epsilon_{\rm dust}/\epsilon_{\rm gas}$ in the refractory phase (with H and He carrying Tatischeff+2021's $E_{\min} \in [100\text{ keV/n}, 3\text{ MeV/n}]$ interpolation plus $35\%$ low-energy spectral-slope systematic band; verified invariant under a completely H/He-independent **Metals-only $Z \ge 6$** sensitivity fit).
- **No gamma-ray upper-bound prior on $x_w$**: Peron et al. (2024, Nature Astronomy, arXiv:2407.07509) detect Fermi-LAT gamma-ray emission from young star clusters in the Vela molecular ridge (RCW 32, RCW 36, RCW 38) and, under the calorimetric hypothesis, derive a *lower limit* on the CR acceleration efficiency ($\eta_{\min} \approx 0.5\%$, implying a cluster-wind share $\varepsilon_w \gg 1\%$ and a rough $\sim 1\text{--}10\%$ contribution estimate). They separately note that matching $(^{22}\text{Ne}/^{20}\text{Ne})_{\rm GCRS} \approx 0.317$ with $X_w \approx 1.56$ requires $\varepsilon_w \sim 16\%$ wind material without $A/Q$ rigidity enhancement (inferring $\eta_{\max} \sim 10\%$ so as not to overshoot $^{22}\text{Ne}/^{20}\text{Ne}$). Because Peron et al. (2024) do not establish an observational upper bound $x_w \le 10\%$, our inference imposes flat physical priors only and uses no Peron et al. (2024) prior on $x_w$. (Note also the definitional distinction: $x_w$ is the pre-$A/Q$, pre-dust gas mixing fraction, which is roughly $2\text{--}3\times$ smaller than a rigidity-unweighted wind-material fraction because $f_{A/Q}^{\rm w}(\text{Ne})/f_{A/Q}^{\rm SB}(\text{Ne}) \approx 3.0$ and $f_w(\text{Ne}) = 2.39$.)
- Galactic propagation uses a stationary energy-loss leaky-box model calibrated to $^{21}\text{Ne}/^{20}\text{Ne}$ with cumulative partial spallation cross-sections (exact Binns et al. 2005 Table A1 measured values for $^{24}\text{Mg}, ^{28}\text{Si} \to \text{Ne}$, and Webber/Tsao–Silberberg benchmarks with explicit $\pm 15\text{--}30\%$ uncertainties for other channels). We do not solve a full 3D diffusive-reacceleration halo PDE (e.g. GALPROP/DRAGON), but verify that our inverted $(^{22}\text{Ne}/^{20}\text{Ne})_{\rm GCRS} = 0.3753$ agrees within $1.0\%$ with Binns et al. (2005)'s $^{21}\text{Ne}$-tracer result ($0.3793$) and test Boschini et al. (2020)'s GALPROP value ($0.317$) explicitly in the sensitivity matrix.
- For ultra-heavy elements ($30 \le Z \le 40$), Tatischeff et al. (2021) Table 3 provides $f_w(i) = 1.0$; we retain $f_w(Z \ge 30) = 1$ consistently with Table 3 and diagnose the resulting weak $s$-process residual in Ga–Y ($Z = 31\text{--}39$) explicitly in Section 5.1.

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
3. **Cavity spallation suppression**: Because $\sigma_{\rm inel}(^{56}\text{Fe}) / \sigma_{\rm inel}(^{20}\text{Ne}) \approx 2.0$, any non-zero cluster cavity density $n_{\rm cav} > 0$ makes $s_{56/20} = S_{\rm cav}(56)/S_{\rm cav}(20) < 1$ (dropping to $0.187$ at $n_{\rm cav} = 10\text{ cm}^{-3}$), tightening the upper bound even further.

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
In [propagation.py](file://propagation.py) (Part A), we solve the stationary leaky-box equation with Bethe–Bloch ionization losses $w(E) = |dE/dX|$ and Davis et al. (2000) / Binns et al. (2005) rigidity-dependent escape length $\Lambda_{\rm esc}(E) = \Lambda_0 \beta \min(1, (R/4\text{ GV})^{-0.6})$, mapped to 1 AU via the exact Gleeson–Axford (1968) force-field equation including the Liouville factor $J_{\rm 1AU}(E) = (p_{\rm 1AU}^2/p_{\rm ISM}^2) J_{\rm ISM}(E + (Z/A)\phi)$. Calibrating $\Lambda_0$ to the purely secondary tracer $^{21}\text{Ne}/^{20}\text{Ne}$ (ACE-CRIS $0.2137 \pm 0.0054$ at $151\text{ MeV/n}$, $\phi = 400\text{ MV}$) yields **$\Lambda_0 = 22.78\text{ g cm}^{-2}$** (matching Binns et al. 2005's $\sim 25\text{ g cm}^{-2}$). Propagating measurement uncertainties alongside correlated partial/total cross-section uncertainties ($\pm 3.3\text{--}4.7\%$ for Binns+2005 Table A1 measured $^{24}\text{Mg},^{28}\text{Si}\to\text{Ne}$; $\pm 15\text{--}30\%$ elsewhere), $\sigma_\phi = 60\text{ MV}$, and $\sigma_{\gamma_s} = 0.1$ via both exact Jacobian + Monte Carlo covariance ($N_{\rm MC} = 10^5$) and a 200-draw nonlinear end-to-end MC check gives:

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

Notice a key physical feature of the covariance decomposition: for Mg and Si isotopes, spallation cross-section uncertainty dominates ($\sigma_{\rm prop} > \sigma_{\rm obs}$), whereas for $^{58}\text{Fe}/^{56}\text{Fe}$, negligible secondary production from Co/Ni makes $\sigma_{\rm prop} = 0.039 \ll \sigma_{\rm obs} = 0.231$—confirming that the ACE-CRIS vs Ulysses-HET discrepancy cannot be blamed on Galactic spallation cross-sections. (Note: because the leaky-box energy-loss solver uses 1st-order backward-Euler stepping, $\Lambda_0$ drifts slightly from $22.78\text{ g cm}^{-2}$ at $N_E=200$ toward its continuum/Crank–Nicolson limit $23.67\text{ g cm}^{-2}$, which cancels out via $^{21}\text{Ne}$ recalibration to $<0.04\%$ for $^{22}\text{Ne}/^{20}\text{Ne}$, $0.055\%$ for $^{58}\text{Fe}/^{56}\text{Fe}$, and $<0.28\%$ across all 9 ratios.)

### 4.2 Compact Star-Cluster Cavity Advection–Diffusion–Spallation Solver (Blasi & Morlino 2024)
In [propagation.py](file://propagation.py) (Part B), we discretize Blasi & Morlino (2024) Eq. (7) on their exact benchmark cluster cavity domain $r \in [R_s, R_b]$ with **$R_s = 24.3\text{ pc}$, $R_b = 139.0\text{ pc}$** (Blasi & Morlino Eqs. 2–3), $u(r) = u_2 (R_s/r)^2$, $u_2 = 500\text{ km s}^{-1}$, and Kraichnan turbulence **$D(p) = D_0 \beta (p/Z)^{1/2}$** with $D_0 = 3.0\times 10^{26}\text{ cm}^2\text{ s}^{-1}$, using a conservative finite-volume Scharfetter–Gummel scheme. Across cavity density $n_{\rm cav} \in [0, 30]\text{ cm}^{-3}$ at $E = 1\text{ GeV/n}$, escape survival drops steeply and mass-selectively:
- $n_{\rm cav} = 0.2\text{ cm}^{-3}$: $S_{\rm Ne} = 0.9367$, $S_{\rm Fe} = 0.8772$ ($S_{\rm Fe}/S_{\rm Ne} = 0.9365$)
- $n_{\rm cav} = 1.0\text{ cm}^{-3}$: $S_{\rm Ne} = 0.7304$, $S_{\rm Fe} = 0.5443$ ($S_{\rm Fe}/S_{\rm Ne} = 0.7452$)
- $n_{\rm cav} = 3.0\text{ cm}^{-3}$: $S_{\rm Ne} = 0.4198$, $S_{\rm Fe} = 0.2033$ ($S_{\rm Fe}/S_{\rm Ne} = 0.4843$)
- $n_{\rm cav} = 10.0\text{ cm}^{-3}$: $S_{\rm Ne} = 0.09178$, $S_{\rm Fe} = 0.01713$ ($S_{\rm Fe}/S_{\rm Ne} = 0.1866$)

**Explicit Geometry, Diffusion, Energy, and Secondary-$^{21}\text{Ne}$ Scope**: The prior-free density limits derived in Section 5.2 ($n_{\rm cav} \le 1.10\text{ cm}^{-3}$ nominal, $\le 2.34\text{ cm}^{-3}$ with a free elemental systematic floor $\sigma_{\rm sys}$, and $\le 4.38\text{ cm}^{-3}$ $F$-adjusted at 95% one-sided CL in M6+$n_{\rm cav}$) apply specifically to this Blasi & Morlino (2024) benchmark cavity ($R_s = 24.3\text{ pc}, R_b = 139.0\text{ pc}, D_0 = 3.0\times 10^{26}\text{ cm}^2\text{ s}^{-1}$, $E = 1\text{ GeV/n}$). Evaluating isotopes at $E_{\rm iso} = 0.5\text{ GeV/n}$ (matching ACE-CRIS/Ulysses-HET interstellar energies) leaves the bound essentially unchanged ($\le 1.06\text{ cm}^{-3}$ nominal / $\le 4.00\text{ cm}^{-3}$ $F$-adjusted), whereas adopting Blasi & Morlino's lower diffusion coefficient $D_0 = 1.1\times 10^{25}\text{ cm}^2\text{ s}^{-1}$ tightens it to $\le 0.36\text{ cm}^{-3}$ nominal ($\le 1.19\text{ cm}^{-3}$ $F$-adjusted), and a smaller cavity ($R_s = 10\text{ pc}, R_b = 50\text{ pc}$) or higher energy ($E = 10\text{ GeV/n}$) relaxes it to $\le 7.18$ and $\le 2.13\text{ cm}^{-3}$ nominal, respectively (Section 5.2). In addition, solving the coupled two-species cavity BVP for in-source $^{22}\text{Ne} + p \to ^{21}\text{Ne}$ spallation (`solve_cluster_cavity_secondary_21ne` in [propagation.py](file://propagation.py)) shows that wind $^{22}\text{Ne}$ fragmentation alone injects primary-like $(^{21}\text{Ne}/^{20}\text{Ne})_{\rm GCRS} = 0.0142$ at $n_{\rm cav} = 1\text{ cm}^{-3}$, $0.0368$ at $3\text{ cm}^{-3}$, and $0.0898$ at $10\text{ cm}^{-3}$ ($42\%$ of the entire observed 1 AU $^{21}\text{Ne}/^{20}\text{Ne} = 0.2137$ before Galactic propagation), confirming that treating primary attenuation alone is conservative at high $n_{\rm cav}$.

### 4.3 Analytical Limiting Cases & Grid Convergence Tables (Including +1 Size Beyond Relied-Upon Resolution)

**Analytical & Physical Limiting-Case Verifications**:
1. *Galactic zero-grammage + zero-modulation limit* ($\Lambda_0 \to 10^{-9}$, $\phi = 0$, $w \to 0$): relative error between observed and source ratios = **$5.35\times 10^{-11}$**.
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

All discretizations ($N_E$, $N_r$, $N_a$, $N_{\rm MC}$, MCMC chain length) are converged to $<0.04\%$ in $^{22}\text{Ne}/^{20}\text{Ne}$ ($<0.28\%$ across all 9 isotopic ratios vs 2nd-order Crank–Nicolson), $<0.001\%$ in cavity survival and sputtering multipliers, and $\max\hat{R} \le 1.0020$, $\min\text{ESS} \ge 2959$ across our 8-parameter prior-free production chain.

---

## 5. Joint 4-Reservoir Model Ladder, Prior-Free Compact-Cluster Bound, and Thermal Sputtering Analysis

### 5.1 Nested Physical Model Ladder (27 Elements + 9 Correlated Isotopes, $N_{\rm eff} = 35$, Strictly Prior-Free)

| Model | $k_{\rm free}$ | dof | $\chi^2_{\rm tot}$ | $\chi^2_{\rm el}$ | $\chi^2_{\rm iso}$ | $\chi^2/\text{dof}$ | $p$-value | AIC | BIC | $x_w$ (%) | $x_d^{\rm ej}$ (%) | $Z_{\rm src}/Z_\odot$ | $\chi_{\rm sput}$ ($\text{cm}^{-3}\text{ Myr}$) | Pred $R_{58/56}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **M0**: Warm ISM + WTS + ISM dust | 3 | 32 | 101.21 | 76.89 | 24.31 | 3.16 | $4.1\times 10^{-9}$ | 107.21 | 111.87 | 13.98 | 0.0 | 1.00 | 0.0000 | 1.039 |
| **M1**: Hot SB bulk wind mix + ISM dust | 4 | 31 | 127.29 | 98.84 | 28.45 | 4.11 | $1.3\times 10^{-13}$ | 135.29 | 141.51 | 93.53 | 0.0 | 1.00 | 0.0000 | 1.001 |
| **M2**: Hot SB + dust-free WTS + ISM dust | 4 | 31 | 68.73 | 45.48 | 23.25 | 2.22 | $1.1\times 10^{-4}$ | **76.73** | **82.95** | 6.71 | 0.0 | 1.00 | 0.0000 | 1.060 |
| **M3**: M2 + SB thermal sputtering | 5 | 30 | 67.00 | 43.82 | 23.18 | 2.23 | $1.2\times 10^{-4}$ | 77.00 | 84.78 | 6.76 | 0.0 | 1.00 | 0.0045 | 1.060 |
| **M4**: M2 + fresh CCSN ejecta dust | 5 | 30 | 68.73 | 45.48 | 23.25 | 2.29 | $7.2\times 10^{-5}$ | 78.73 | 86.51 | 6.71 | 0.0 | 1.00 | 0.0000 | 1.060 |
| **M5**: M2 + metallicity shift $Z_{\rm src}$ | 5 | 30 | 68.65 | 45.27 | 23.38 | 2.29 | $7.3\times 10^{-5}$ | 78.65 | 86.43 | 6.57 | 0.0 | 1.02 | 0.0000 | 1.078 |
| **M6**: Unified 4-Reservoir (prior-free) | 8 | 27 | 66.96 | 43.71 | 23.26 | 2.48 | $3.0\times 10^{-5}$ | 82.96 | 95.41 | 6.65 | 0.0 | 1.01 | 0.0044 | 1.073 |

**Absolute Goodness-of-Fit & Residual Diagnosis of M6**:
Every model in the ladder exhibits a **poor absolute fit** to the full 35-observable dataset ($\chi^2/\text{dof} = 2.22\text{--}2.48$, $p = 3.0\times 10^{-5}\text{--}1.2\times 10^{-4}$ for M2–M6). Breaking down M6 ($\chi^2_{\rm tot} = 66.96$, $\text{dof} = 27$) pinpoints the exact physical sources of excess $\chi^2$:
- In the 27 elemental channels ($\chi^2_{\rm el} = 43.71$), the 16 well-modeled elements with $Z \le 30$ excluding Na contribute only $\chi^2 = 13.75$ (with C, O, Mg, Al, S, Ar, Ca, Fe, Co, Ni, Zn all well fit, and H [$+1.52$], N [$-1.88$], Ne [$+1.42$], Si [$+1.47$] mild). The excess comes from two localized physical effects: semi-volatile **Na** ($z = -3.23$, $\chi^2 = 10.45$) and the 10 ultra-heavy elements **$Z > 30$** ($\chi^2 = 19.51$: Ga $+2.69$, Y $+1.75$, Br $+1.50$, Rb $+1.49$, As $+1.48$), reflecting the known SuperTIGER weak $s$-process excess (Murphy et al. 2016) where Tatischeff et al. (2021) Table 3 sets $f_w(Z \ge 30) = 1.0$.
- In the 9 correlated isotopic channels ($\chi^2_{\rm iso} = 23.26$), $^{22}\text{Ne}/^{20}\text{Ne}$ ($z = +0.03$), $^{29,30}\text{Si}/^{28}\text{Si}$ ($0.00, +0.35$), $^{54}\text{Fe}/^{56}\text{Fe}$ ($-0.26$), and $^{60}\text{Ni}/^{58}\text{Ni}$ ($-1.10$) fit cleanly, while ACE-CRIS **$^{58}\text{Fe}/^{56}\text{Fe}$ ($z = -3.23$)** and **$^{57}\text{Fe}/^{56}\text{Fe}$ ($z = -2.03$)** are underpredicted, and Ulysses-HET **$^{26}\text{Mg}/^{24}\text{Mg}$ ($z = +2.33$)** and **$^{25}\text{Mg}/^{24}\text{Mg}$ ($z = +1.54$)** are slightly sub-solar—directly blocking any high-$Z_{\rm src}$ or WC-dust cure. When restricted to the $Z \le 30$ (excluding Na) elements plus Ulysses-HET $^{58}\text{Fe}/^{56}\text{Fe}$ ($N_{\rm eff} = 24$), M6 achieves an acceptable absolute fit ($\chi^2 = 25.22$, $\text{dof} = 16$, $\chi^2/\text{dof} = 1.58$, $p = 0.066$; M4: $\chi^2 = 27.34$, $\text{dof} = 19$, $\chi^2/\text{dof} = 1.44$, $p = 0.097$). Because the full-dataset fit has $\chi^2/\text{dof} \approx 2.3\text{--}2.5$, we report both nominal and overdispersion-adjusted uncertainty bounds below.

### 5.2 Prior-Free Compact Star-Cluster Cavity Density Bound (M7 Profile Scan; Blasi & Morlino Benchmark $R_s=24.3\text{ pc}, R_b=139\text{ pc}$, Kraichnan $D_0=3\times 10^{26}\text{ cm}^2\text{ s}^{-1}$)

We scan $n_{\rm cav} \in [0, 10]\text{ cm}^{-3}$ purely from the elemental + isotopic likelihood with **no prior on $x_w$**, profiling over all 8 parameters of **M6+$n_{\rm cav}$** (primary) and, for comparison, over the 5 parameters of **M4+$n_{\rm cav}$** ($\chi_{\rm sput} = 0, f_{\rm SB} = 1, Z_{\rm src} = 1$ fixed):

| $n_{\rm cav}$ ($\text{cm}^{-3}$) | $S_{\rm cav}(^{20}\text{Ne})$ | $S_{\rm cav}(^{56}\text{Fe})$ | M6 $x_w$ (%) | M6 $\chi^2$ | M6 $\Delta\chi^2$ | M6 $R_{22/20}$ | M4 $x_w$ (%) | M4 $\chi^2$ | M4 $\Delta\chi^2$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.0 | 1.000 | 1.000 | 6.65 | 66.96 | +0.00 | 5.12 | 6.71 | 68.73 | +0.00 |
| 0.2 | 0.937 | 0.877 | 7.07 | 67.51 | +0.55 | 5.11 | 7.13 | 69.49 | +0.76 |
| 0.5 | 0.851 | 0.728 | 7.78 | 68.33 | +1.36 | 5.10 | 7.90 | 70.58 | +1.86 |
| 1.0 | 0.730 | 0.544 | 9.17 | 69.47 | +2.51 | 5.10 | 9.33 | 72.14 | +3.41 |
| 1.2 | 0.688 | 0.488 | 9.76 | 69.87 | +2.90 | 5.09 | 9.93 | 72.69 | +3.96 |
| 1.5 | 0.631 | 0.416 | 10.68 | 70.41 | +3.44 | 5.09 | 10.85 | 73.46 | +4.73 |
| 2.0 | 0.548 | 0.323 | 12.26 | 71.19 | +4.23 | 5.08 | 12.47 | 74.62 | +5.89 |
| 3.0 | 0.420 | 0.203 | 15.73 | 72.54 | +5.57 | 5.07 | 16.01 | 76.62 | +7.89 |
| 5.0 | 0.258 | 0.090 | 23.77 | 74.86 | +7.89 | 5.04 | 24.28 | 79.94 | +11.21 |
| 10.0 | 0.092 | 0.017 | 47.55 | 80.20 | +13.24 | 4.99 | 48.74 | 86.80 | +18.07 |

**Physical Driver of $\Delta\chi^2(n_{\rm cav})$**: Even without any external constraint on $x_w$, heavy cavity spallation degrades the elemental and isotopic fit monotonically. At $n_{\rm cav} = 10\text{ cm}^{-3}$, maintaining $(^{22}\text{Ne}/^{20}\text{Ne})_{\rm GCRS}$ while $S_{\rm cav}(^{20}\text{Ne}) = 0.092$ forces $x_w = 47.6\%$ in M6 ($48.7\%$ in M4). Because $(1-x_w)$ drops by half while lighter wind-enriched nuclei ($^{12}\text{C}, ^{14}\text{N}$) survive spallation better than $^{20}\text{Ne}$, total Ne is depleted ($\Delta z^2 = +5.23$), N is overproduced ($+2.22$), H is suppressed ($+1.31$), C worsens ($+1.12$, even after $\chi_{\rm sput}$ climbs $10\times$ from $0.0044$ to $0.047\text{ cm}^{-3}\text{ Myr}$ to absorb wind C—which explains why M6 has smaller $\Delta\chi^2 = +13.24$ than unsputtered M4's $+18.07$), and isotopic $\chi^2$ rises by $+2.98$. (As a descriptive reference only—not a prior or bound—$x_w$ crosses $10\%$ at $n_{\rm cav} = 1.28\text{ cm}^{-3}$ [$1.22\text{ cm}^{-3}$ in M4] and $16\%$ at $n_{\rm cav} = 3.07\text{ cm}^{-3}$ [$3.00\text{ cm}^{-3}$ in M4].)

**Exact Prior-Free Confidence Limits (Nominal vs Overdispersion-Adjusted for the Poor Absolute Fit)**:

| Model / Dataset (Prior-Free) | $\chi^2_{\min}/\text{dof}$ ($p$-value) | $\Delta\chi^2(10)$ [$F(10)$, $p_F$] | Nominal 95% 1-sided ($\Delta\chi^2=2.71$) | Nominal 95% 2-sided ($\Delta\chi^2=3.84$) | Scaled $\chi^2/s^2$ 95% 1-sided / 2-sided | $F$-Test 95% 1-sided / 2-sided |
|---|---:|---:|---:|---:|---:|---:|
| **M6+$n_{\rm cav}$ (full 8-param)** | $66.96/27 = 2.48$ ($3.0\times 10^{-5}$) | $+13.24$ [$5.34$, $0.029$] | **$\le 1.10\text{ cm}^{-3}$** | **$\le 1.75\text{ cm}^{-3}$** | $\le 3.95$ / $\le 6.51\text{ cm}^{-3}$ | **$\le 4.38$ / $\le 7.36\text{ cm}^{-3}$** |
| **M4+$n_{\rm cav}$ (5-param, $\chi_{\rm sput}=0$)** | $68.73/30 = 2.29$ ($7.2\times 10^{-5}$) | $+18.07$ [$7.89$, $0.0087$] | **$\le 0.76\text{ cm}^{-3}$** | **$\le 1.16\text{ cm}^{-3}$** | $\le 2.15$ / $\le 3.52\text{ cm}^{-3}$ | **$\le 2.34$ / $\le 3.96\text{ cm}^{-3}$** |
| **M6+$\sigma_{\rm sys}$+$n_{\rm cav}$** (exact log-det, $\sigma_{\rm sys}=14.9\%$, $\chi^2_{\rm el}=27.6/26$) | $-2\ln\mathcal{L}=63.40$ | $+6.56$ (LRT) | **$\le 2.34\text{ cm}^{-3}$** | **$\le 4.28\text{ cm}^{-3}$** | — | — |
| M6+$n_{\rm cav}$ (Ulysses $^{58}\text{Fe}$, all 27 el) | $55.58/27 = 2.06$ ($9.7\times 10^{-4}$) | $+12.77$ [$6.21$, $0.019$] | $\le 1.29\text{ cm}^{-3}$ | $\le 2.05\text{ cm}^{-3}$ | $\le 3.46$ / $\le 5.54\text{ cm}^{-3}$ | $\le 3.82$ / $\le 6.24\text{ cm}^{-3}$ |
| M6+$n_{\rm cav}$ ($Z \le 30$ excl. Na + Ulysses $^{58}\text{Fe}$) | $25.22/16 = 1.58$ ($0.066$) | $+12.05$ [$7.64$, $0.014$] | $\le 2.42\text{ cm}^{-3}$ | $\le 3.36\text{ cm}^{-3}$ | $\le 3.70$ / $\le 5.17\text{ cm}^{-3}$ | $\le 4.14$ / $\le 6.00\text{ cm}^{-3}$ |
| M4+$n_{\rm cav}$ ($Z \le 30$ excl. Na + Ulysses $^{58}\text{Fe}$) | $27.34/19 = 1.44$ ($0.097$) | $+14.67$ [$10.20$, $0.0048$] | $\le 1.67\text{ cm}^{-3}$ | $\le 2.41\text{ cm}^{-3}$ | $\le 2.44$ / $\le 3.53\text{ cm}^{-3}$ | $\le 2.71$ / $\le 4.05\text{ cm}^{-3}$ |

**Energy, Diffusion-Coefficient, Cavity-Size, Yield, and Data Sensitivity of Prior-Free M6+$n_{\rm cav}$**:

| Cavity / Model Variant (Prior-Free M6+$n_{\rm cav}$) | Nominal 95% 1-sided / 2-sided | $F$-Test 95% 1-sided / 2-sided |
|---|---:|---:|
| Baseline ($E=1\text{ GeV/n}$, $R_s=24.3\text{ pc}, R_b=139\text{ pc}, D_0=3\times 10^{26}$) | $\le 1.10$ / $\le 1.75\text{ cm}^{-3}$ | $\le 4.38$ / $\le 7.36\text{ cm}^{-3}$ |
| Energy-matched ($E_{\rm el}=1.0$, $E_{\rm iso}=0.5\text{ GeV/n}$) | $\le 1.06$ / $\le 1.66\text{ cm}^{-3}$ | $\le 4.00$ / $\le 6.51\text{ cm}^{-3}$ |
| High-energy regime ($E = 10\text{ GeV/n}$) | $\le 2.13$ / $\le 3.45\text{ cm}^{-3}$ | $\le 8.90$ / $\le 15.21\text{ cm}^{-3}$ |
| Blasi & Morlino slow diffusion ($D_0 = 1.1\times 10^{25}\text{ cm}^2\text{ s}^{-1}$) | $\le 0.36$ / $\le 0.54\text{ cm}^{-3}$ | $\le 1.19$ / $\le 1.83\text{ cm}^{-3}$ |
| Smaller compact cavity ($R_s=10\text{ pc}, R_b=50\text{ pc}, D_0=3\times 10^{26}$) | $\le 7.18$ / $\le 11.32\text{ cm}^{-3}$ | $\le 29.07$ / $\le 49.84\text{ cm}^{-3}$ |
| Boschini+2020 $^{22}\text{Ne}/^{20}\text{Ne}$ ($4.31\times$ SC; $\Delta\chi^2(10)=10.28$, $p_F=0.050$) | $\le 1.42$ / $\le 2.36\text{ cm}^{-3}$ | $\le 6.04$ / $\le 9.97\text{ cm}^{-3}$ |
| LC18 non-rotating $v=0\text{ km s}^{-1}$ ($\Delta\chi^2(10)=15.13$, $p_F=0.023$) | $\le 0.90$ / $\le 1.36\text{ cm}^{-3}$ | $\le 3.65$ / $\le 6.42\text{ cm}^{-3}$ |
| LC18 pure rotating $v=150\text{ km s}^{-1}$ ($\Delta\chi^2(10)=11.43$, $p_F=0.037$) | $\le 1.47$ / $\le 2.41\text{ cm}^{-3}$ | $\le 5.35$ / $\le 8.49\text{ cm}^{-3}$ |
| Fixed $T_{\rm SB} = 4\text{ MK}$ ($\log T_{\rm SB}=6.6$; $\Delta\chi^2(10)=12.05$, $p_F=0.035$) | $\le 2.37$ / $\le 3.26\text{ cm}^{-3}$ | $\le 5.93$ / $\le 8.59\text{ cm}^{-3}$ |
| Metals-only $Z \ge 6$ (no H/He; $\Delta\chi^2(10)=12.02$, $p_F=0.036$) | $\le 1.18$ / $\le 1.90\text{ cm}^{-3}$ | $\le 4.92$ / $\le 8.34\text{ cm}^{-3}$ |

Two conclusions follow cleanly without relying on any Vela upper bound: (1) high-density cavities ($n_{\rm cav} = 10\text{ cm}^{-3}$ at Blasi & Morlino's benchmark geometry and $D_0$) are disfavored by the elemental+isotopic data alone ($\Delta\chi^2 = +13.2$ to $+18.1$, $p_F = 0.005\text{--}0.029$ after $F$-test scaling; $\Delta(-2\ln\mathcal{L}) = +6.56$ even with a free elemental systematic floor $\sigma_{\rm sys}$ that brings $\chi^2_{\rm el}/\text{dof}_{\rm el} = 1.06$), and would separately inject in-source secondary $(^{21}\text{Ne}/^{20}\text{Ne})_{\rm GCRS} = 0.090$ ($42\%$ of the observed 1 AU ratio) via $^{22}\text{Ne} + p \to ^{21}\text{Ne}$ alone; and (2) the quantitative 95% upper limit depends on how sputtering and the poor absolute fit are treated—ranging from $n_{\rm cav} \le 1.10\text{--}1.75\text{ cm}^{-3}$ (nominal M6) through $\le 2.34\text{--}4.28\text{ cm}^{-3}$ (free $\sigma_{\rm sys}$ with exact log-determinant) to $\le 4.38\text{--}7.36\text{ cm}^{-3}$ (uniform $F$-test M6), with the well-fit subset ($p = 0.066\text{--}0.097$) confirming $n_{\rm cav} \lesssim 2\text{--}4\text{ cm}^{-3}$ (95% one-sided).

### 5.3 Superbubble Thermal Dust Sputtering vs Warm-ISM Dust Profile (Tatischeff+2021 Sec. 5.3)

At each fixed $\chi_{\rm sput} = n_H \tau_{\rm SN}$, profiling $\log T_{\rm SB}$ prefers $\log T_{\rm SB} \approx 6.94\text{--}7.00$ (for comparison, the standalone $T_{\rm SB} = 4\text{ MK}$ benchmark in [dust_sputtering.py](file://dust_sputtering.py) gives $F_{\rm C} = 0.572, F_{\rm Fe} = 0.920$ at $\chi_{\rm sput} = 0.005$ and $F_{\rm C} = 0.505, F_{\rm Fe} = 0.851$ at $\chi_{\rm sput} = 0.010$):

| $\chi_{\rm sput} = n_H \tau_{\rm SN}$ ($\text{cm}^{-3}\text{ Myr}$) | $\chi^2_{\rm tot}$ | $\chi^2_{\rm el}$ | Raw $\epsilon$ | $F_{\rm C}$ (prof. $T_{\rm SB}$) | $F_{\rm Fe}$ (prof. $T_{\rm SB}$) | $C_{\rm mod}/C_{\rm obs}$ | Physical Interpretation |
|---:|---:|---:|---:|---:|---:|---:|---|
| 0.000 (WIM / unsputtered) | 68.7 | 45.5 | 17.3 | 1.000 | 1.000 | 1.211 | Slight C excess (+21%) |
| 0.002 | 67.7 | 44.5 | 17.8 | 0.823 | 0.963 | 1.117 | Mild PAH erosion |
| **0.005 (Profile MLE)** | **67.0** | **43.9** | **18.6** | **0.558** | **0.909** | **0.964** | **Optimal C/Fe & C/O match** |
| 0.010 ($n=0.01, \tau=1\text{ Myr}$) | 67.3 | 44.1 | 20.2 | 0.489 | 0.831 | 0.950 | Canonical SB inter-SN exposure |
| 0.020 | 67.6 | 44.5 | 23.5 | 0.408 | 0.709 | 0.945 | Moderate silicate erosion |
| 0.050 | 68.6 | 45.4 | 33.5 | 0.281 | 0.491 | 0.948 | Heavy erosion; raw $\epsilon$ doubles |
| 0.100 | 69.6 | 46.4 | 50.6 | 0.187 | 0.325 | 0.951 | Severe Ellison+97 bottleneck |
| 0.150 | 70.2 | 46.9 | 67.6 | 0.140 | 0.243 | 0.953 | Unphysical dust-injection load |

At $n_{\rm SB} = 0.01\text{ cm}^{-3}$ and $T_{\rm SB} = 4\text{ MK}$, Ellison et al. (1997) / Tatischeff et al. (2021) Eq. (20) yields grain momentum-loss timescale $t_{\rm loss} = 0.60\text{ Myr} > t_{\rm SNR} = 0.1\text{ Myr}$ ($t_{\rm SNR}/t_{\rm loss} = 0.167$), versus $t_{\rm loss} = 0.02\text{ Myr}$ in WIM ($n = 0.3\text{ cm}^{-3}$, $f_{\rm eff} = 1.0$). Because $\chi^2_{\rm el}$ separates mild SB sputtering ($\chi_{\rm sput} \approx 0.005$) from unsputtered WIM dust ($\chi_{\rm sput} = 0$) by only $\Delta\chi^2 = 1.7$ (limited by the $\pm 12\%$ uncertainty on $f_d(\text{C}) = 0.57 \pm 0.12$), C/O abundances alone mildly favor continuous-replenishment SB dust at $\chi_{\rm sput} \sim 0.005\text{ cm}^{-3}\text{ Myr}$ while disfavoring old/heavily-sputtered SB interiors ($\chi_{\rm sput} \gtrsim 0.05$).

---

## 6. Full 8-Parameter Prior-Free Bayesian MCMC Posteriors, Sensitivity Matrix, and Radioactive Clocks

### 6.1 Orthogonalized Multi-Chain Adaptive MCMC Posteriors (Prior-Free M6: 4 Chains $\times$ 80,000 Steps = 320,000 Draws)
Parameterizing the unified model in orthogonalized $(\epsilon_{\rm eff} \equiv \epsilon F_{\rm Fe},\, \log_{10}\chi_{\rm sput})$ eliminates the $\epsilon \cdot F_{\rm Fe} = \text{const}$ banana ridge and yields uniform convergence across all 8 parameters with flat physical priors only (no $x_w$ prior):
- **M6 (Prior-Free, primary, 320k steps / 240k post-burn-in draws)**: $\text{acc} = 0.161$, $\max\hat{R} = 1.0020$, $\min\text{ESS} = 2959$ (MLE $\chi^2/\text{dof} = 66.96/27 = 2.48$, $p = 3.0\times 10^{-5}$).
- **M6 Overdispersion-Tempered Sensitivity ($\chi^2 \to \chi^2 / s^2$ with $s^2 = 2.480$, 4 chains $\times$ 40k = 160k steps)**: $\max\hat{R} = 1.0040$, $\min\text{ESS} = 1350$, illustrating directly how the poor absolute fit widens posterior intervals.

| Parameter / Derived Quantity | M6 (Prior-Free) Median [68% CI] | M6 95% CI [q025, q975] | M6 1-sided 95% (q05 / q95) | M6 $\hat{R}$ / ESS | Tempered ($s^2=2.48$) Median [95% CI] |
|---|---:|---:|---:|---:|---:|
| $f_{\rm SB}$ (SB fraction of SC gas) | $0.9389\;[0.8631,\, 0.9826]$ | $[0.7593,\, 0.9974]$ | $>0.7954$ | 1.0016 / 3382 | $0.8590\;[0.3682,\, 0.9938]$ |
| $\log_{10}(T_{\rm SB}/\text{K})$ | $6.7848\;[6.5452,\, 6.9365]$ | $[6.2928,\, 6.9902]$ | $>6.3695$ | 1.0003 / 4267 | $6.6367\;[6.0591,\, 6.9790]$ |
| $\epsilon_{\rm eff} = \epsilon F_{\rm Fe}$ | $20.07\;[17.20,\, 23.74]$ | $[15.03,\, 28.63]$ | $[15.66,\, 26.83]$ | 1.0014 / 3699 | $24.12\;[14.92,\, 44.55]$ |
| $x_w$ (WTS gas fraction) | $0.0770\;[0.0677,\, 0.0884]$ | $[0.0597,\, 0.1024]$ | $<0.0977$ | 1.0020 / 3919 | $0.0884\;[0.0583,\, 0.1416]$ |
| $x_d^{\rm ej}$ (fresh CCSN dust frac) | $0.0180\;[0.0049,\, 0.0432]$ | $[0.0007,\, 0.0803]$ | $<0.0670$ | 1.0017 / 2959 | $0.0346\;[0.0015,\, 0.1444]$ |
| $\log_{10}(\chi_{\rm sput} / \text{cm}^{-3}\text{ Myr})$ | $-2.293\;[-3.272,\, -1.555]$ | $[-3.877,\, -1.126]$ | $<-1.223$ | 1.0016 / 4242 | $-2.383\;[-3.922,\, -1.088]$ |
| $Z_{\rm src}/Z_\odot$ | $0.9958\;[0.9324,\, 1.0610]$ | $[0.8711,\, 1.1240]$ | $<1.1044$ | 1.0013 / 4769 | $0.9722\;[0.7811,\, 1.1762]$ |
| $w_{E_{\min}}$ (H/He $E_{\min}$ weight) | $0.6701\;[0.3500,\, 0.8954]$ | $[0.0901,\, 0.9826]$ | $[0.1521,\, 0.9668]$ | 1.0004 / 4435 | $0.6096\;[0.0518,\, 0.9811]$ |
| *Derived*: $f_{^{56}\text{Fe}}^{\rm ej}$ (fresh CCSN Fe frac) | $0.0157\;[0.0043,\, 0.0373]$ | $[0.0006,\, 0.0674]$ | $<0.0565$ | (12k draws) | $0.0294\;[0.0013,\, 0.1209]$ |
| *Derived*: undecayed $(^{60}\text{Fe}/^{56}\text{Fe})_{\rm gal}$ (decayed $^{56}\text{Fe}$ denom.) | $1.32\times 10^{-5}\;[3.61\times 10^{-6},\, 3.14\times 10^{-5}]$ | $[5.00\times 10^{-7},\, 5.67\times 10^{-5}]$ | $<4.75\times 10^{-5}$ | (12k draws) | $2.47\times 10^{-5}\;[1.10\times 10^{-6},\, 1.02\times 10^{-4}]$ |
| *Derived*: raw $\epsilon$ | $23.49\;[19.41,\, 31.12]$ | $[16.64,\, 45.73]$ | $<40.44$ | (12k draws) | — |
| *Derived*: $F_{\rm C}$ (sputtered C survival) | $0.574\;[0.381,\, 0.953]$ | $[0.239,\, 0.988]$ | — | (12k draws) | — |
| *Derived*: pred $(^{22}\text{Ne}/^{20}\text{Ne})/\text{SW}$ | $5.143\;[4.851,\, 5.433]$ | $[4.568,\, 5.724]$ | — | (12k draws) | — |
| *Derived*: pred $(^{58}\text{Fe}/^{56}\text{Fe})/\text{SS}$ | $1.086\;[1.013,\, 1.162]$ | $[0.947,\, 1.244]$ | $<1.215$ | (12k draws) | $1.086\;[0.865,\, 1.343]$ |
| *Derived*: $\Delta t_{^{60}\text{Fe}}$ (Myr, conditional on low-tail Binns+16 draw) | $1.20\;[0.30,\, 3.21]$ | $[0.05,\, 5.63]$ | $<4.69$ | ($n=497/12000$) | — |
| *Derived*: $(^{59}\text{Ni}/^{60}\text{Ni})_{\rm prim}$ at $\Delta t_{^{60}\text{Fe}}$ | $1.3\times 10^{-7}\;[1.1\times 10^{-15},\, 4.5\times 10^{-4}]$ | $[4.5\times 10^{-25},\, 4.9\times 10^{-3}]$ | $<3.6\times 10^{-3}$ | ($n=497/12000$) | — |

**Robustness of Prior-Free M6 Posteriors Across Four Treatments of the Poor Absolute Fit** (all multi-chain MCMC, $\max\hat{R} \le 1.0065$, $\min\text{ESS} \ge 1178$):

| Statistical Treatment (Prior-Free on $x_w$) | $f_{\rm SB}$ Med [95% CI] | $x_w$ (%) Med [95% CI] | $x_d^{\rm ej}$ 1-s 95% UL | $Z_{\rm src}/Z_\odot$ Med [95% CI] | Undec. $^{60}\text{Fe}/^{56}\text{Fe}$ 1-s 95% UL | Pred $R_{58/56}$ Med [95% CI] |
|---|---:|---:|---:|---:|---:|---:|
| **Primary M6** (320k, $\chi^2/\text{dof}=2.48$) | 0.939 [0.759, 0.997] | 7.70 [5.97, 10.24] | $<6.70\%$ | 0.996 [0.871, 1.124] | $\le 4.75\times 10^{-5}$ | **1.086 [0.947, 1.244]** |
| **Overdispersion-tempered** ($s^2=2.48$, 160k) | 0.859 [0.368, 0.994] | 8.84 [5.83, 14.16] | $<11.96\%$ | 0.972 [0.781, 1.176] | $\le 8.50\times 10^{-5}$ | **1.086 [0.865, 1.343]** |
| **Explicit elemental floor $\sigma_{\rm sys}$** (log-det, 160k; $\sigma_{\rm sys}=20.6^{+6.7}_{-5.9}\%$) | 0.849 [0.283, 0.994] | 8.77 [6.46, 12.98] | $<10.68\%$ | 0.987 [0.858, 1.117] | $\le 7.80\times 10^{-5}$ | **1.090 [0.939, 1.275]** |
| **Well-fit subset** ($Z\le 30$ excl. Na + Ulysses $^{58}\text{Fe}$, $\chi^2/\text{dof}=1.58$, $p=0.066$, 160k) | 0.895 [0.581, 0.995] | 9.02 [6.77, 12.41] | $<9.18\%$ | 0.934 [0.809, 1.063] | $\le 6.65\times 10^{-5}$ | **1.037 [0.895, 1.213]** |

Across all four independent treatments, every physical conclusion holds unchanged: superbubble volatiles dominate ($f_{\rm SB}$ median $0.85\text{--}0.94$), $x_w$ remains $7.7\text{--}9.0\%$, fresh CCSN dust stays below $6.7\text{--}12.0\%$ (95% one-sided), metallicity stays solar ($Z_{\rm src}/Z_\odot = 0.93\text{--}1.00$), and predicted $R_{58/56}$ stays capped at $1.04\text{--}1.09$ (upper 95% edge $\le 1.21\text{--}1.34$).

### 6.2 Systematic Sensitivity Matrix (11 Data & Stellar-Yield Scenarios, Prior-Free)

| Scenario | M2 $\chi^2$ ($\chi^2/\text{dof}$) | M2 $R_{58/56}$ | M4 $\chi^2$ | M4 $R_{58/56}$ | M4 $x_w$ (%) | M4 $x_d^{\rm ej}$ (%) | M4 $\epsilon$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Baseline (ACE-CRIS + LC18 Prantzos18 Set R clean54) | 68.73 (2.22) | 1.060 | 68.73 | 1.060 | 6.71 | 0.0 | 17.25 |
| **Metals-only $Z \ge 6$** (25 elem + 9 iso, no H/He slope) | 66.02 (2.20) | 1.060 | 66.02 | 1.060 | 6.72 | 0.0 | 17.20 |
| **Ulysses-HET $^{58}\text{Fe}/^{56}\text{Fe}$ ($1.14 \pm 0.38$)** | **57.74 (1.86)** | **1.059** | **57.74** | **1.059** | **6.72** | **0.0** | **17.41** |
| Boschini+2020 $^{22}\text{Ne}/^{20}\text{Ne}$ ($4.31\times$ SC) | 67.09 (2.16) | 1.051 | 67.09 | 1.051 | 5.26 | 0.0 | 16.01 |
| LC18 pure rotating $v = 150\text{ km s}^{-1}$ | 66.20 (2.14) | 1.060 | 66.20 | 1.060 | 4.51 | 0.0 | 16.19 |
| LC18 non-rotating $v = 0\text{ km s}^{-1}$ | 71.79 (2.32) | 1.059 | 71.79 | 1.059 | 9.06 | 0.0 | 18.51 |
| LC18 Set F (all $M \le 120\,M_\odot$ explode) | 68.73 (2.22) | 1.060 | 68.73 | 1.060 | 6.71 | 0.0 | 17.25 |
| LC18 Set R RAW (incl. `015a150` $^{54}\text{Fe}$ spike) | 68.73 (2.22) | 1.060 | 68.73 | 1.060 | 6.71 | 0.0 | 17.25 |
| **Cure D: Pure WC-phase WR dust ($x_d^{\rm WR}$)** | 68.73 (2.22) | 1.060 | 68.73 | 1.060 | 6.71 | 0.0 | 17.25 |
| T21 Geneva elemental winds + LC18 isotopes | 77.64 (2.50) | 1.052 | 77.64 | 1.052 | 6.67 | 0.0 | 19.78 |
| Geneva WR high-$^{58}\text{Fe}$ ($R_{58}=4.0\times, R_{22}=21.2\times$) | 76.03 (2.45) | 1.193 | 76.03 | 1.193 | 7.48 | 0.0 | 20.69 |

Every scenario confirms the robustness of our findings:
- Dropping H and He entirely (**Metals-only $Z \ge 6$**) shifts $x_w$ by $0.01\%$ ($6.71\% \to 6.72\%$) and $\epsilon$ by $0.05$ ($17.25 \to 17.20$), proving negligible sensitivity to H/He $E_{\min}$ assumptions.
- Substituting Ulysses-HET $^{58}\text{Fe}/^{56}\text{Fe}$ reduces $\chi^2$ by **$-10.99$** in M2 (and $-11.38$ in M6) with zero extra parameters.
- Across LC18 rotation models ($v = 0, 150$, Prantzos18), Set F, raw Set R, Cure D (WC-phase dust), and Geneva WR, the MLE $x_d^{\rm ej}$ stays clamped at $0.0\%$ and $R_{58/56}$ never exceeds $1.06$ (LC18) or $1.19$ (Geneva WR).

---

## 7. Weakest Step & Exact Reproduction Command

### Weakest Step / Key Caveats
1. **Poor absolute goodness of fit on the full 35-observable dataset**: The full model yields $\chi^2/\text{dof} = 66.96/27 = 2.48$ ($p = 3.0\times 10^{-5}$), driven by ACE-CRIS $^{58}\text{Fe}/^{56}\text{Fe}$ ($z=-3.23$), $^{57}\text{Fe}/^{56}\text{Fe}$ ($-2.03$), Ulysses $^{26}\text{Mg}/^{24}\text{Mg}$ ($+2.33$), semi-volatile Na ($-3.23$), and unmodeled weak $s$-process enhancements in $Z = 31\text{--}39$ ($\chi^2 = 19.51$). Nominal $\Delta\chi^2$ and untempered MCMC bounds therefore understate systematic uncertainty if unmodeled residuals are correlated with fitted parameters; accordingly, we explicitly report overdispersion-adjusted ($F$-test and $s^2 = 2.48$ tempered MCMC), explicit elemental systematic-floor ($\sigma_{\rm sys}$ with exact log-determinant), and well-fit $Z \le 30$ (excl. Na) + Ulysses $^{58}\text{Fe}$ subset ($p = 0.066\text{--}0.097$) limits alongside nominal bounds.
2. **Nuclear fragmentation cross-sections for Fe/Mg/Si** outside Binns et al. (2005) Table A1 ($^{24}\text{Mg}, ^{28}\text{Si} \to \text{Ne}$) rely on literature parametrizations (Webber+1990/1998/2003; Tsao–Silberberg) inside a stationary energy-loss leaky-box model rather than a 3D diffusive-reacceleration halo PDE (GALPROP/DRAGON). Although we explicitly propagate $\pm 15\text{--}30\%$ correlated cross-section uncertainties and confirm $\sigma_{\rm prop}(^{58}\text{Fe}/^{56}\text{Fe}) = 0.039 \ll \sigma_{\rm obs} = 0.231$, subtle systematic shifts in Ulysses-HET vs ACE-CRIS $^{25,26}\text{Mg}/^{24}\text{Mg}$ ($\sigma_{\rm prop} = 0.08$) can moderately shift the upper tail of $Z_{\rm src}/Z_\odot$ (by $\sim \pm 0.05$).
3. **Stellar yield model coverage**: Our main isotopic yields come from Limongi & Chieffi (2018) plus a parametric Geneva WR high-$^{58}\text{Fe}$ sensitivity check; we did not integrate rotating binary-stripped WR yields (e.g., Brinkman et al. 2019/2023) or weak $s$-process $Z \ge 30$ yields, nor did we model a separate near-Chandrasekhar SN Ia iron-dust reservoir (which our trilemma identifies as the prime surviving theoretical alternative if ACE-CRIS $^{58}\text{Fe}/^{56}\text{Fe} \ge 1.6$ is confirmed by future missions).
4. **Thermal sputtering grain-size distribution**: Our bimodal THEMIS-like grain model assumes a fixed small-carbonaceous mass fraction $f_{\rm small,C} = 0.45$ and continuous steady-state cloud replenishment; variations in $f_{\rm small,C} \in [0.25, 0.65]$ shift the optimal $\chi_{\rm sput}$ scale by a factor of $\sim 2$, though the qualitative separation between mild ($\chi_{\rm sput} \sim 0.005$) and heavy ($\chi_{\rm sput} \ge 0.05$) sputtering and the $\Delta\chi^2 \sim 1.7$ weakness of C/O alone remain unchanged. (In addition, the lookup table in `model_and_bounds.py` uses uniform $\Delta\chi_{\rm sput} = 0.005\text{ cm}^{-3}\text{ Myr}$ spacing, which linearly interpolates the steep PAH erosion across $\chi_{\rm sput} \in (0, 0.005)$; replacing it with a log-refined grid shifts the nuisance $\chi_{\rm sput}$ MLE from $0.0044$ to $0.0023\text{ cm}^{-3}\text{ Myr}$ at nearly identical $F_{\rm C}$, while changing M6 $\chi^2$ by only $-0.037$, $R_{58/56}$ by $<0.001$, and $\Delta\chi^2(n_{\rm cav} = 10)$ by $+0.037$.)

### Exact Reproduction Command
All input data tables are self-contained inside `data/` (derived from raw downloaded tables via [extract_data.py](file://extract_data.py)). From the submission folder, reproduce every calculation, limiting-case test, convergence table, prior-free profile scan, sensitivity check, and multi-chain MCMC posterior (writing `results_summary.json` in ~8.6 minutes on $\le 2$ CPU cores):

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 run_inference.py
```

Individual verification modules can also be run standalone:
- `OMP_NUM_THREADS=2 python3 propagation.py` (Galactic leaky-box + Blasi & Morlino cavity BVP, analytical limits, $N_E/N_r/N_{\rm MC}$ convergence)
- `OMP_NUM_THREADS=2 python3 dust_sputtering.py` (Bimodal SB thermal sputtering, Ellison+97 timescales, $N_a$ convergence)
- `OMP_NUM_THREADS=2 python3 model_and_bounds.py` (Exact Analytic Upper-Bound Theorem, Tatischeff+2021 Table 4 & Binns+2005 limiting cases)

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
