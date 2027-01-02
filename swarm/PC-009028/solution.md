# PC-009028: Origin of Weak X-Ray Polarization in Subcritical Accreting Pulsars

## 1. Executive Summary & Exact Scope

Using a unified, first-principles, three-stage coupled polarized radiative-transfer and general-relativistic propagation framework directly benchmarked against published IXPE, NICER, and NuSTAR observations of **Her X-1** (`arXiv:2206.07138`, `arXiv:2304.00889`, `arXiv:2405.00509`) and **Cen X-3** (`arXiv:2209.02447`, `arXiv:2603.02780`), we quantitatively determine the relative roles of:
1. **Stage 1 (Polar-cap magnetized atmosphere & vacuum resonance):** Converged two-mode Redheffer star-product (adding-doubling) radiative transfer in hydrostatic plane-parallel hydrogen atmospheres with full azimuth-averaged magnetized Thomson phase matrix, magnetized free-free opacity, QED vacuum dielectric tensor, and continuous Landau–Zener non-adiabatic mode conversion across the vacuum resonance — tested for cooling-outward, isothermal, an initial fixed-slice Her X-1 scan (69 runs representing 66 distinct parameter sets at fixed $T_{\rm cool}=1.5$ keV, $\Delta\ln y=0.4$, $\mu=0.4632$), and an extended 4D scan of 480 distinct parameter sets spanning $T_{\rm cool}\in\{0.5, 0.7, 1.0, 1.5\}$ keV, transition width $\Delta\ln y\in\{0.4, 0.7, 1.0, 1.5\}$, $T_{\rm hot}\in\{2.5, 4.0, 6.0, 10.0, 15.0\}$ keV, and $y_{\rm tr}\in\{0.3, 0.7, 1.5, 3.0, 6.0, 12.0\}\text{ g cm}^{-2}$;
2. **Stage 2 (Magnetospheric GR QED vacuum + accretion-stream plasma birefringence):** Exact Schwarzschild null-geodesic ray tracing (`d^2 u / dphi^2 = 3 u^2 - u`) with exact parallel-transported polarization basis, exact GR static-observer (FIDO) dipole magnetic field, and adaptive rotating-eigenmode-frame Rodrigues Stokes transport (`ds/dl = Omega_eff x s`) through QED quasi-tangential (QT) regions and dipolar magnetospheric accretion curtains (both discontinuous top-hat and smooth triangular cross-stream density profiles, single-pole and antipodal two-pole footprints);
3. **Stage 3 (Circumstellar disk-wind scattering & phase-modulated partial covering):** Exact single-scattering Thomson Stokes integration over axisymmetric and tilted equatorial conical disk winds illuminated by the Stage 1+2 beam, coupled to Morrison–McCammon solar-abundance partial-covering photoelectric absorption anchored directly to Table 5 of Zhao et al. (2026, `arXiv:2603.02780`).

### Main Quantitative Findings

1. **Model Limits on Purely Birefringent Magnetospheric Propagation & Footprint-Matched Viewing-Angle Contrast:**
   - Magnetospheric QED QT + accretion-stream plasma birefringence (proposed in Mushtukov et al. 2026, `arXiv:2608.27699`, which evaluated only generic dipoles at $E_{\rm surf}=1,8$ keV and did not evaluate Her X-1 or Cen X-3) depends strongly on both viewing angle $\psi$ and accretion-stream footprint topology.
   - At the **actual IXPE-inferred equatorial geometries** of **Her X-1** ($i_p=85^\circ$, $\theta_m=12.1^\circ \Rightarrow \psi_1\in[72.9^\circ,97.1^\circ]$, $B_p=4.0\times10^{12}$ G, $\dot{M}=10^{17}\text{ g s}^{-1}$) and **Cen X-3** ($i_p=70.2^\circ$, $\theta_m=17.0^\circ \Rightarrow \psi_1\in[53.2^\circ,87.2^\circ]$, $B_p=3.3\times10^{12}$ G, $\dot{M}=2\times10^{17}\text{ g s}^{-1}$), purely birefringent magnetospheric propagation of a $100\%$-X-mode seed leaves **67.38–88.54%** (Her X-1) and **38.01–77.12%** (Cen X-3) phase-averaged 2–8 keV PD across all six tested top-hat footprints (filled caps $\theta_{\max}=0.06, 0.10, 0.20$ rad, hollow ring $[0.06, 0.10]$ rad, $90^\circ$ asymmetric arc, and two antipodal poles). For a smoother **triangular** stream boundary (`cap_0.10_2poles`), adiabatic vacuum–plasma transition ($\Gamma_{\rm tr} \propto E^3$) leaves **77.46%** (Her X-1, $+3.20\%/\text{keV}$) and **71.55%** (Cen X-3, $+2.41\%/\text{keV}$). Even paired with a standard cooling-outward magnetized atmosphere, `std_atm + mag` stays at **40.38%** (`58.10% -> 17.30%`, $-9.18\%/\text{keV}$) in Her X-1 and **30.61%** (`46.82% -> 10.20%`, $-8.37\%/\text{keV}$) in Cen X-3 — well above IXPE measurements ($8.6\text{–}10.1\%$ in Her X-1; $5.8\pm0.3\%$ in Cen X-3).
   - Over the exact same six top-hat footprints, the **polar-viewing test case** ($B_p=3.5\times10^{12}$ G, $i_p=25^\circ$, $\theta_m=15^\circ$, $\psi_1\in[10^\circ,40^\circ]$, $\dot{M}=10^{17}\text{ g s}^{-1}$) gives **7.52–32.46%** (`7.52%` for `cap_0.06_1pole`, `19.02%` for `arc90_0.10_1pole`, `21.37%` for `cap_0.10_1pole` and `cap_0.10_2poles`, `29.23%` for `ring_0.06_0.10_1pole`, `32.46%` for `cap_0.20_2poles`; **34.86%** for triangular `cap_0.10_2poles`; **3.72%** for `std_atm + mag`), with large RVM polarization-angle deviations (**$7.4^\circ\text{–}62.1^\circ$**, vs. $\le 0.14^\circ$ axisymmetric and $\le 0.61^\circ$ for a $90^\circ$ arc in Her X-1 and Cen X-3).
   - Because the upper end of the polar-viewing top-hat range (**32.46%** for the wide `cap_0.20_2poles` footprint; **34.86%** triangular) is close to the lowest Cen X-3 top-hat value (**38.01%** for the compact `cap_0.06_1pole` footprint), the polar-versus-equatorial separation is not a wide gap between overall extremal ranges across different footprints, but a **consistent footprint-matched viewing-angle contrast**: at fixed footprint topology, polar viewing yields **2.3×–5.1× lower PD** than Cen X-3 and **2.7×–9.0× lower PD** than Her X-1 (and **8.2×–10.9× lower** with a standard cooling atmosphere). Nonetheless, every tested Her X-1 and Cen X-3 footprint remains far above the 5–15% IXPE band, so within this unscattered birefringent model magnetospheric propagation alone cannot supply the primary depolarization in Her X-1 or Cen X-3.

2. **Parameter-Space Constraints & Viable Cool-Base Regime of Hydrostatic Overheated Atmospheres:**
   - **Eight-energy screen definition (`run_analysis.py` lines 103–112):** All pass counts in this section evaluate an eight-energy screen over $E_\infty\in\{2.0, 2.5, 3.0, 3.5, 4.5, 5.5, 7.0, 8.0\}$ keV ($E_{\rm loc}=1.3057 E_\infty$) with $E_\infty^{-1.2}$ weighting, requiring: (i) magnitude of the $E_\infty^{-1.2}$-weighted signed mean $|\overline{\mathrm{PD}}_{\rm sgn}| \in [5\%, 15\%]$, (ii) no flip flag triggered by sampled points simultaneously above $+2\%$ and below $-2\%$ ($\neg[\max \mathrm{PD} > +2\% \land \min \mathrm{PD} < -2\%]$), and (iii) magnitude of the ordinary least-squares fitted linear slope of $|\mathrm{PD}(E)|$ across the eight energies $|\mathrm{slope}_{\rm lin}(|\mathrm{PD}|)| \le 1.5\%/\text{keV}$ (a broadband linear-fit trend, not a pointwise/local derivative bound).
   - **Original fixed-parameter warm-base slice:** Fixing $T_{\rm cool}=1.5$ keV, transition width $\Delta\ln y=0.4$, and the single emission cosine $\mu=0.4632$ (Her X-1 primary pole at $\psi=85^\circ$, $B_p=4.0\times10^{12}$ G), our initial **69 runs contain 66 distinct parameter sets** (45 single-zone models spanning $T_{\rm hot}\in\{2.5, 4.0, 5.5, 8.0, 15.0, 25.0\}$ keV and $y_{\rm tr}\in[0.2, 20.0]\text{ g cm}^{-2}$, plus 24 inhomogeneous runs at $T_{\rm hot}=15$ keV, $\sigma_{\ln y}\in\{0.0, 0.5, 1.0, 1.5\}$, of which the three zero-spread $\sigma_{\ln y}=0.0$ runs at $y_{\rm tr}=0.5, 1.0, 2.0\text{ g cm}^{-2}$ repeat single-zone parameter sets). **0 / 66 distinct parameter sets (0 / 69 runs)** pass this eight-energy screen at $\mu=0.4632$ — and **0 / 66** also pass under exact two-pole Schwarzschild GR phase-averaged multi-angle integration across Her X-1's full spin phase ($i_p=85^\circ, \theta_m=12.1^\circ$) or under stricter zero-sign-change / local-slope cuts.
   - **Extended 4D scans for Her X-1 and Cen X-3 (`480` distinct hydrostatic models each):** Opening $T_{\rm cool}\in\{0.5, 0.7, 1.0, 1.5\}$ keV and $\Delta\ln y\in\{0.4, 0.7, 1.0, 1.5\}$ across $T_{\rm hot}\in\{2.5, 4.0, 6.0, 10.0, 15.0\}$ keV and $y_{\rm tr}\in\{0.3, 0.7, 1.5, 3.0, 6.0, 12.0\}\text{ g cm}^{-2}$ shows:
     - At $T_{\rm cool}=1.5$ keV, **0 / 120 models** pass the eight-energy screen across all four tested widths $\Delta\ln y\in[0.4, 1.5]$ for both Her X-1 and Cen X-3 (whether at single cosine or two-pole GR phase-averaged); across all sampled warm-base ($T_{\rm cool}=1.5$ keV) models, the transfer produces either high steeply falling PD or a large in-band O-to-X PA flip as $y_V(E)\propto E^2 B^2$ sweeps across the photosphere.
     - **However, hydrostatic overheated atmospheres with vacuum-resonance mode conversion are NOT generally excluded:** in a restricted **cool-base, predominantly broad-transition sub-region** ($T_{\rm cool}\le 1.0$ keV, primarily $\Delta\ln y\ge 0.7$), **16 / 480 models (3.3%; 10 X-mode, 6 O-mode)** pass the eight-energy screen for Her X-1 at $\mu_{\rm p1}=0.4632$ (**14 / 480** under exact two-pole GR phase-averaged Her X-1 emission; **7 / 480** at $\mu_{\rm p2}=0.3596$; **6 / 480** at both $\mu_{\rm p1}$ and $\mu_{\rm p2}$; **39 / 480** flux-averaged), and **23 / 480 models (4.8%; 15 X-mode, 8 O-mode)** pass for Cen X-3 ($B_p=3.3\times10^{12}$ G) at $\mu_{\rm cen}=0.6117$ (**31 / 480** under two-pole GR phase-averaged Cen X-3 emission, all at $T_{\rm cool}\le 0.7$ keV).
     - **Tightening checks (strict single-sign and adjacent local slope):** Because the eight-energy screen's flip flag requires sampled values both $> +2\%$ and $< -2\%$, **3 of the 16** Her X-1 screen-passing models at $\mu_{\rm p1}$ change sign while staying within $\pm 2\%$ on the minority-sign side — with $(T_{\rm cool}, \Delta\ln y, T_{\rm hot}, y_{\rm tr})$ equal to $(0.7\text{ keV}, 1.0, 2.5\text{ keV}, 12.0\text{ g cm}^{-2})$, which changes sign twice (`[-8.33, -5.72, -3.29, -1.17, +0.43, -2.41, -10.91, -15.89]%`), plus $(0.7, 1.0, 4.0, 0.7)$ and $(0.7, 1.5, 2.5, 1.5)$ — leaving **13 / 480 (2.7%; 9 X-mode, 4 O-mode; 12 / 480 two-pole GR)** strictly single-sign across all eight energies (where the magnitude of the weighted signed mean equals the weighted mean of $|\mathrm{PD}|$ identically). Similarly, **4 of the 23** Cen X-3 screen-passing models at $\mu_{\rm cen}$ change sign within $\pm 2\%$, leaving **19 / 480 (4.0%; 15 X-mode, 4 O-mode; 28 / 480 two-pole GR)** strictly single-sign. Because criterion (iii) constrains the eight-point fitted linear slope of $|\mathrm{PD}|$ rather than a pointwise derivative, **0 / 480** models in either source satisfy an adjacent-sample local-slope bound $\max|\Delta|\mathrm{PD}|/\Delta E|\le 1.5\%/\text{keV}$ (the screen-passing models have max adjacent slopes of $2.66\text{–}14.30\%/\text{keV}$ in Her X-1 and $2.73\text{–}14.20\%/\text{keV}$ in Cen X-3).
     - Among the strictly single-sign passing models, the cool-base broad-transition X-mode benchmark **$T_{\rm hot}=4.0$ keV, $T_{\rm cool}=0.7$ keV, $y_{\rm tr}=1.5\text{ g cm}^{-2}$, $\Delta\ln y=1.0$** gives $E_\infty^{-1.2}$-weighted signed mean $\mathrm{PD}=\mathbf{-9.65\%}$ (`[-12.14, -10.31, -8.44, -7.72, -8.84, -11.22, -9.49, -2.33]%`, strictly negative across all eight energies; two-pole GR phase-avg **$-9.26\%$**) and fitted linear slope of $|\mathrm{PD}|$ of $\mathbf{-0.856\%/\text{keV}}$ (and remains strictly negative and screen-passing with moderate lateral spread $\sigma_{\ln y}=0.5$: $-10.06\%$, fitted linear slope $+0.193\%/\text{keV}$), while the O-mode benchmark **$T_{\rm hot}=2.5$ keV, $T_{\rm cool}=0.7$ keV, $y_{\rm tr}=1.5\text{ g cm}^{-2}$, $\Delta\ln y=0.7$** gives weighted signed mean $\mathrm{PD}=\mathbf{+13.36\%}$ (strictly positive across all eight energies in Her X-1; two-pole GR **$+12.28\%$**) and fitted linear slope of $|\mathrm{PD}|$ of $\mathbf{+0.454\%/\text{keV}}$. Vacuum-resonance ablation (`include_vacuum=False` vs. `True`) confirms that QED vacuum-resonance mode conversion is essential to stabilize all three representative passing models (turning vacuum polarization off causes sign flips exceeding $\pm 2\%$ or $-36\%$ PD).

3. **Three-Stage Attribution Budget & Two Viable Polar-Cap Classes:**
   - Within these models, the primary depolarization ($\sim 5\text{--}7\times$, from classical $50\text{--}80\%$ down to $\sim 10\text{--}15\%$) in **equatorial-viewing subcritical XRPs (Her X-1, Cen X-3)** must arise in the **polar-cap emission region**, where **two distinct classes remain viable**:
     1. **Cool-base, broad-transition hydrostatic overheated atmospheres with vacuum-resonance mode conversion** ($T_{\rm cool}\lesssim 1.0$ keV, $\Delta\ln y\gtrsim 0.7$, constrained to ~3% of our extended 4D grid on the eight-energy screen [`16/480`; `13/480` strictly single-sign] and sensitive within a factor of $\sim 1.5\text{–}2$ in $y_{\rm tr}$ near sign-crossing boundaries). Propagated through full Stage 2 (2-pole GR QED + top-hat stream) + Stage 3 (tilted equatorial disk wind + partial covering), the strictly single-sign representative models remain flip-free (`|dPA/dE| <= 0.26 deg/keV`):
        - **Her X-1 Main-on:** X-mode (`T_cool=0.7, T_hot=4.0, y_tr=1.5, width=1.0`) gives `L4 = 7.52% -> L5 = 6.12%` (`[6.82, 4.74, 6.20, 6.78]%`, $d\mathrm{PD}/dE=+0.15\%/\text{keV}$, $d\mathrm{PA}/dE=+0.22^\circ/\text{keV}$); O-mode (`T_cool=0.7, T_hot=2.5, y_tr=1.5, width=0.7`) gives `L4 = 11.16% -> L5 = 12.50%` (`[11.38, 15.35, 11.98, 10.55]%`, $d\mathrm{PA}/dE=+0.10^\circ/\text{keV}$), rising to `15.80%` under warped-disk occultation $T_{\rm dir}=0.25$.
        - **Cen X-3 Bright (with Zhao+26 Table 5 $N_H, f_{\rm cov}$):** X-mode (`T_cool=0.7, T_hot=4.0, width=1.0`) gives `L4 = 6.48% -> L5 = 4.45%` ($d\mathrm{PD}/dE=-0.31\%/\text{keV}$) at $y_{\rm tr}=1.5$ and `L4 = 8.10% -> L5 = 5.78%` (`[7.45, 5.08, 4.44, 5.06]%`, $d\mathrm{PD}/dE=-0.44\%/\text{keV}$, closely matching IXPE $5.8\pm0.3\%$) at $y_{\rm tr}=2.0$, with $|d\mathrm{PA}/dE|\le 0.26^\circ/\text{keV}$ phase-averaged (and phase-localized $|\Delta\mathrm{PA}_{7-2.5}|$ up to $9.7^\circ\text{–}13.4^\circ$ where direct X-mode and wind polarization partially cancel).
     2. **Energy-smooth moderately polarized polar-cap emission** (e.g., thermal Comptonization + plasma–vacuum ellipticity, `arXiv:2608.24396`), which requires no tuned hydrostatic temperature-transition profile:
        - **Cen X-3 Bright** (`CenX3_ComptonCap_X14_Wind`, X-cap $-14\%$, $\tau_w=0.25$, Table 5 $N_H, f_{\rm cov}$): `L5 = 6.66%` (`[7.34, 7.26, 5.90, 4.94]%`, $d\mathrm{PD}/dE=-0.58\%/\text{keV}$, $|d\mathrm{PA}/dE|=0.34^\circ/\text{keV}$, max phase $|\Delta\mathrm{PA}_{7-2.5}|=1.48^\circ$).
        - **Her X-1 Main-on / Short-on** (`HerX1_MainOn/ShortOn_ComptonCap_O12_Wind`, O-cap $+12\%$, $\tau_w=0.18$): Main-on `L5 = 10.76%` (`[11.00, 10.54, 10.09, 11.43]%`, $d\mathrm{PD}/dE=+0.09\%/\text{keV}$, $d\mathrm{PA}/dE=-0.03^\circ/\text{keV}$), rising to `14.34%` ($+3.58$ pp, ~35–40% of the observed Main-on $\to$ Short-on doubling) under $T_{\rm dir}=0.25$.
   - Across both viable polar-cap classes, **Stage 2 (magnetospheric propagation)** supplies a secondary **$\sim 18\text{--}35\%$ relative PD reduction** (two-pole GR mixing $<1$ pp), and **Stage 3 (optically thin axisymmetric disk-wind scattering + partial covering)** sets broadband offsets and superorbital modulations while bounding phase-averaged $|d\mathrm{PA}/dE|\le 0.34^\circ/\text{keV}$ in Cen X-3 (versus $-3.9\pm1.2^\circ/\text{keV}$ observed).

### Explicit Scope & Assumptions
- Subcritical hotspot accretion ($L_X \lesssim L_{\rm crit}$, no radiation-supported extended accretion column); dipolar exterior magnetic field with Schwarzschild GR metric ($M=1.4\,M_\odot$, $R=10$ km, $1+z_g = 1.3057$); pure ionized hydrogen atmosphere in hydrostatic equilibrium ($Y_e=1$, $\mu_m=0.5$) with prescribed parametric $T(y)$ and elastic magnetized Thomson + free-free transfer in Stage 1 (no inelastic Compton frequency redistribution or self-consistent energy balance); unscattered birefringent magnetospheric propagation in Stage 2 (strictly valid for $\dot{M}\lesssim 10^{16}\text{ g s}^{-1}$ and an isolated propagation bound at $\dot{M}=1\text{--}2\times10^{17}\text{ g s}^{-1}$, per `arXiv:2608.27699` Appendix E); single-scattering Thomson approximation in Stage 3 ($\tau_w \le 0.25$). All claims are strictly scoped to the parameter domains computed and tabulated below.

---

## 2. Observational Benchmarks & Prior Work Audited

All observational numbers in [data/ixpe_benchmarks.json](file://data/ixpe_benchmarks.json) were extracted directly from opened arXiv HTML papers:

| Source | Geometry ($i_p$, $\theta_m$, $\chi_p$) | Viewing $\psi_1$ range | $B_p$ (surface) | IXPE 2–8 keV PD & PA | Energy Dependence | Opened References |
|---|---|---|---|---|---|---|
| **Her X-1** (Main-on) | $85^\circ$ ($68\text{–}109^\circ$), $12.1\pm3.7^\circ$, $56.9\pm1.6^\circ$ | $72.9^\circ\text{–}97.1^\circ$ (equatorial) | $4.0\times10^{12}$ G ($E_{\rm cyc}\approx38$ keV) | $8.63\pm0.62\%$, $8.61\pm0.60\%$, $10.08\pm0.61\%$; phase-res. $5\text{–}15\%$ | $\mathrm{PD}\propto E^{+0.46\pm0.20}$ (BIC prefers const); $\Gamma_{\rm PA}=0.04\pm0.10$ (flat) | `2206.07138`, `2304.00889`, `2405.00509` |
| **Her X-1** (Short-on) | Precessed / warped-disk occulted | Equatorial | $4.0\times10^{12}$ G | $18.2\pm2.3\%$, $19.2\pm1.4\%$; $\mathrm{PA}\approx42^\circ$ | Energy-independent within errors | `2304.00889`, `2405.00509` Table 2 |
| **Cen X-3** (Bright) | $70.2\pm2.7^\circ$, $17.0^\circ$, $49.0^\circ$ | $53.2^\circ\text{–}87.2^\circ$ (equatorial) | $3.3\times10^{12}$ G ($E_{\rm cyc}=30.3\pm0.2$ keV) | $5.8\pm0.3\%$ ($49.6\pm1.5^\circ$); phase-res. $3.1\text{–}15.1\%$ (flux anti-corr.) | $[6.8\pm0.6, 5.5\pm0.5, 5.5\pm0.6, 5.2\pm1.2]\%$; $d\mathrm{PD}/dE=-0.3\pm0.2\%/\text{keV}$, $d\mathrm{PA}/dE=-3.9\pm1.2^\circ/\text{keV}$ + phase-local PA(E) | `2209.02447` Tables 1–3, `2603.02780` Tables 2–5 |

**Closest Prior Work & Novelty Over 2026 Literature:**
- **Mushtukov et al. (Aug/Dec 2026, `arXiv:2608.27699` v2):** Modeled GR QED QT + accretion-stream plasma birefringence for monoenergetic $100\%$-X-mode generic dipoles ($E_{\rm surf}=1,8$ keV), with zero Her X-1 evaluations and no intrinsic atmosphere or disk-wind coupling. **New here:** We reproduce their Figs. 2 & 5 benchmarks and evaluate their mechanism across 2.5–7.0 keV at the actual equatorial geometries and six footprint topologies of Her X-1 and Cen X-3, quantifying both the footprint-matched polar-vs-equatorial viewing contrast and the high residual PD at equatorial viewing.
- **Sokolova-Lapa et al. (Aug 2026, `arXiv:2608.24396`):** Computed thermal Comptonization + plasma–vacuum ellipticity in homogeneous isothermal slabs under a single-emitting-point RVM approximation (0–30% soft-band PD), without vertical temperature inversion, finite-cap QED QT propagation, accretion-stream birefringence, or disk-wind scattering. **New here:** Our coupled 3-stage pipeline maps out both where hydrostatic overheated atmospheres fail (warm base $T_{\rm cool}=1.5$ keV) and where they succeed (cool base $T_{\rm cool}\le 1.0$ keV, broad transition $\Delta\ln y\ge 0.7$), and propagates both cool-base hydrostatic caps and energy-smooth moderate-PD caps through Stage 2 + Stage 3.
- **Markozov et al. (Apr 2026, `arXiv:2604.01218`):** Accretion-channel MC transfer for $E \ge 0.4 E_{\rm cyc}$ ($\gtrsim 12\text{–}15$ keV for Cen X-3 / Her X-1, above IXPE 2–8 keV) assuming point-source empty-space propagation.
- **Zhao et al. (Mar 2026, `arXiv:2603.02780`):** Phenomenological two-component RVM fit to Cen X-3 with NICER/NuSTAR phase-modulated $N_H(\phi), f_{\rm cov}(\phi)$ (Table 5), without physical polar-cap RT, magnetospheric propagation, or Thomson wind integration. **New here:** We couple physical Thomson disk-wind integration directly to their Table 5 partial-covering parameters and quantitatively bound the phase-averaged and phase-localized PA(E) swings achievable from optically thin axisymmetric wind scattering.

---

## 3. Physical Model & Numerical Methods

### 3.1 Stage 1: Two-Mode Polarized Magnetized Atmosphere RT ([atmosphere_rt.py](file://atmosphere_rt.py))
In a plane-parallel hydrostatic magnetized hydrogen atmosphere ($P = g y = \rho k_B T / (0.5 m_p)$, relativistic surface gravity $g = (GM/R^2)(1-r_s/R)^{-1/2} = 2.433\times10^{14}\text{ cm s}^{-2}$ for $M=1.4M_\odot, R=10$ km), the normal-mode polarization ellipticity parameter with QED vacuum polarization (Lai & Ho 2002, 2003; Ho & Lai 2003) is
$$\beta_{\rm pol}(\rho, E, \mu) = \frac{u_e^{1/2}(1-\mu^2)}{2\mu(1-u_e^{-1})}\left(1 - \frac{\rho_V(E,B)}{\rho}\right), \qquad u_e = \left(\frac{E_{\rm cyc}}{E}\right)^2,$$
with exact weak-field vacuum-resonance density $\rho_V = \frac{m_p}{Y_e} \frac{3\delta (1-u_e^{-1}) m_e \omega^2}{4\pi e^2} = 9.5695\times10^{-5}\text{ g cm}^{-3}$ at $B=10^{12}$ G, $E=1$ keV ($\delta = \frac{\alpha_f}{45\pi}(B/B_{\rm QED})^2$, matching Mushtukov+26 Eq. 28's $9.64\times10^{-5}$ before the $1-u_e^{-1}=0.9925$ factor). Labeling orthogonal modes continuously by physical linear character ($X$-like: $|K_X|\le 1$, $p_q=(K^2-1)/(K^2+1)\le 0$; $O$-like: $|K_O|\ge 1$, $p_q\ge 0$), the circular-basis projections $|e_\pm^{(j)}|^2 = (1 \pm K_j\mu)^2/[2(1+K_j^2)]$, $|e_0^{(j)}|^2 = K_j^2(1-\mu^2)/(1+K_j^2)$ yield the exact azimuth-averaged magnetized Thomson phase matrix
$$R_{i\to j}(\mu, \mu') = \frac{3}{4}\kappa_{T0}\sum_{\alpha\in\{+,-,0\}}\lambda_\alpha(u_e)\,|e_\alpha^{(i)}(\mu')|^2\,|e_\alpha^{(j)}(\mu)|^2,$$
which reduces identically to Chandrasekhar's (1960) Rayleigh phase matrix at $B=0$ ($\lambda_\pm=\lambda_0=1$) and conserves scattering opacity to $2.86\times10^{-16}$. Magnetized free-free absorption uses the thermal Gaunt factor and $\sum_\alpha \lambda_\alpha |e_\alpha^{(j)}|^2$.

At the exact vacuum-resonance column depth $y_V$ (found by 60-step bisection on $\rho(y)=\rho_V$ and embedded in an adaptively $\sinh$-clustered log column-depth grid), upward and downward intensities cross a zero-thickness Landau–Zener transfer layer with doubly-stochastic conversion matrix
$$M_{\rm LZ}(\mu) = \begin{pmatrix} 1 - P_{\rm conv}(\mu) & P_{\rm conv}(\mu) \\ P_{\rm conv}(\mu) & 1 - P_{\rm conv}(\mu) \end{pmatrix}, \qquad P_{\rm conv}(\mu) = 1 - \exp\!\left(-\frac{\pi}{2}\frac{\Omega_C^2}{|d\Omega_L/ds|}\Big|_{\rho_V}\right),$$
evaluated with the exact local hydrostatic density scale height $H_{\rho,\rm eff} = y_V / [\rho_V (d\ln\rho/d\ln y)_{y_V}]$ (including steepening across inverse-$T(y)$ transitions). The multi-layer boundary-value problem is solved **non-iteratively and unconditionally stably** via asymmetric Redheffer star-product (adding-doubling) initialized by second-order Crank–Nicolson on sub-layers of $\Delta\tau \le 10^{-3}$. Accretion-heated profiles follow $T(y) = T_{\rm cool}(1 + 0.02\kappa_{T0}y)^{1/4} + (T_{\rm hot}-T_{\rm cool})[1+\exp((\ln y - \ln y_{\rm tr})/\Delta\ln y)]^{-1}$, and lateral inhomogeneity averages Stokes $(I,Q)$ over $\ln y_{\rm tr} \sim \mathcal{N}(\ln y_{\rm tr,med}, \sigma_{\ln y}^2)$ via 9-point Gauss–Hermite quadrature.

### 3.2 Stage 2: Exact Schwarzschild GR Ray Tracing & Coupled QED/Plasma Stokes Transport ([magnetosphere_prop.py](file://magnetosphere_prop.py))
Null geodesics in the Schwarzschild metric ($r_s = 2GM/c^2 = 4.1345$ km, $u_0=r_s/(2R)=0.20672$, $\psi_{\max}=131.91^\circ$) are mapped bijectively via exact composite Gauss–Legendre integration of $\psi(\alpha_{\rm em})$ (matching Poutanen 2020 to $\le 0.0305^\circ$ over $10^\circ\text{–}125^\circ$) and propagated outward along singularity-free proper-length geodesic ODEs:
$$\frac{dr}{d\ell} = \cos\alpha_{\rm loc}\sqrt{1-\frac{r_s}{r}}, \qquad \frac{d\phi}{d\ell} = \frac{\sin\alpha_{\rm loc}}{r}, \qquad \frac{d\alpha_{\rm loc}}{d\ell} = -\frac{\sin\alpha_{\rm loc}}{r}\frac{1 - \frac{3}{2}\frac{r_s}{r}}{\sqrt{1-\frac{r_s}{r}}}.$$
Because each Schwarzschild geodesic is planar, the plane normal $\hat{e}_2^{\rm tr}$ is parallel-transported identically. The static-observer (FIDO) dipole field uses the exact Schwarzschild vacuum solution (Wasserman & Shapiro 1983; Muslimov & Tsygan 1992; verified symbolically to zero Maxwell residual). Along each ray, we integrate $d\boldsymbol{s}/d\ell = \boldsymbol{\Omega}_{\rm eff} \times \boldsymbol{s}$ using exact Rodrigues rotation in the rotating $\mathbf{B}_\perp$ eigenmode frame (Mushtukov+26 Eq. 18), combining QED vacuum birefringence $|\boldsymbol{\Omega}_{\rm QED}| = \frac{2}{15}\frac{\alpha_f}{4\pi}\frac{\omega_{\rm loc}}{c}(B_\perp/B_{\rm QED})^2$ with cold magnetized plasma linear and circular birefringence ($\Delta n_L, \Delta n_C$, Mushtukov+26 Eqs. 32–33) inside the dipolar accretion curtain $F(r,\theta_m)=\sin^2\theta_m - r/R_m = 0$ (thickness $H=H_d\sin^2\theta_m\sin\xi_f$, mass-continuity surface density $\Sigma = \dot{M}/[4\pi r \sin\theta_m v_{\rm ff}(r)]$, both top-hat and triangular density profiles). Adaptive step bisection explicitly detects thin curtain crossings via sign changes $F_0 F_1 \le 0$ and resolves both $\mathbf{B}_\perp$ rotation and the vacuum–plasma eigenmode tilt angle $\arctan(\Omega_C/\Omega_L)$. Energy-band dephasing ($\Phi_E = 2\pi$) is cross-checked against exact 11-sub-energy coherent integration ($80.94\%$ vs. $82.13\%$). Projection from the right-handed ray basis $(\hat{e}_1^\infty \times \hat{e}_2^{\rm tr} = +\hat{k}_\infty)$ to the IAU left-handed sky basis $(\hat{e}_N \times \hat{e}_E = -\hat{k}_\infty)$ is verified directly against 3D coherency-matrix projection ($|\Delta q|, |\Delta u| < 10^{-16}$).

### 3.3 Stage 3: Disk-Wind Thomson Scattering & Partial-Covering Absorption ([wind_scattering.py](file://wind_scattering.py))
An axisymmetric or tilted conical equatorial wind (half-opening $\Delta\theta_w = 25^\circ$, radial Thomson depth $\tau_w$) is illuminated by the Stage 1+2 beam $(I, Q)(\psi_m)$ and integrated with the exact Thomson scattering phase matrix into the observer sky frame. Direct pulsar Stokes parameters are attenuated by $T_{\rm dir}(E,\phi) = [1 - f_{\rm cov}(\phi)] + f_{\rm cov}(\phi)\exp[-N_H(\phi)\sigma_{\rm ph}(E)]$ using Morrison & McCammon (1983) solar-abundance cross-sections (including the 7.11 keV Fe K edge).

---

## 4. Verification, Limiting Cases & Convergence Tables

All numbers below are from [results/exp0_verification.json](file://results/exp0_verification.json):

### 4.1 Analytic & Published Benchmark Verification
| Stage | Test / Benchmark | Computed Value | Exact / Reference Value | Status |
|---|---|---|---|---|
| 1 | Magnetized Thomson scattering conservation ($B=4\times10^{12}$ G) | Rel. err $= 2.86\times10^{-16}$ | $0$ | PASS |
| 1 | Zero-field Chandrasekhar pure-scattering limb PD ($N_\mu=64$) | $-11.6965\%$ (limb), $-0.0010\%$ ($\mu\to 1$) | $-11.7127\%$ (limb), $0\%$ ($\mu=1$) | PASS |
| 1 | Isothermal pure-absorption LTE ($B=4\times10^{12}$ G) | $\max|\mathrm{PD}| = 6.48\times10^{-10}$ | $0$ | PASS |
| 1 | Isothermal scattering+abs thermal blackbody enclosure | $\max|\mathrm{PD}| = 1.72\times10^{-9}$ | $0$ | PASS |
| 1 | Standard cooling atm ($B=4\times10^{12}$ G, $E=4$ keV) LZ flip | no-vac $-50.92\%$; $P_{\rm conv}=0$: $-52.09\%$; $P_{\rm conv}=1$: $+50.00\%$; exact LZ: $+49.96\%$ | Exact sign flip at $y_V=0.2527\text{ g cm}^{-2}$ | PASS |
| 1 | Independent sparse Crank–Nicolson BVP cross-check of passing cool-base models ($2\text{–}8$ keV) | X-mode ($0.7,4.0,1.5,1.0$): $-9.69\%$ vs $-9.65\%$ ($\max|\Delta|=0.085$ pp); O-mode ($0.7,2.5,1.5,0.7$): $+13.32\%$ vs $+13.36\%$ ($\max|\Delta|=0.044$ pp) | Independent direct BVP solver (zero shared RT code) | PASS |
| 2 | Schwarzschild light bending vs. Poutanen (2020) [$10^\circ\text{–}125^\circ$] | $\max|\Delta\alpha| = 0.0305^\circ$, $\psi_{\max}=131.91^\circ$ | $<0.05^\circ$ (analytic approx accuracy) | PASS |
| 2 | Point-cap adiabatic RVM limit ($\theta_{\max}=10^{-5}$ rad, X-mode) | $\mathrm{PD}=99.99995\%$, $|\mathrm{PA}-90^\circ|=0.0000^\circ$ | $100\%$, $0^\circ$ | PASS |
| 2 | Mushtukov+26 Fig. 2 ($B_p=10^{12}$ G, $E_{\rm surf}=1$ keV, $\dot{M}=0$) | $\theta=0.1$: QED $33.2\%(10^\circ)\to56.8\%(90^\circ)$ vs no-QED $49.4\to98.7\%$; $\theta=0.4$: QED $12.0\%(10^\circ), 39.7\%(20^\circ), 80.4\%(40^\circ)$ > no-QED $2.1\%, 8.7\%, 40.3\%$ | Reproduces exact compact-depolarization vs extended-alignment crossover | PASS |
| 2 | Mushtukov+26 Fig. 5 ($B_p=3\times10^{12}$ G, $\theta=0.1$, $\dot{M}=10^{17}$) | $E=8$ keV: top-hat $0.5\%(10^\circ), 43.4\%(30^\circ), 58.7\%(85^\circ)$ vs smooth triang $4.4\%, 82.0\%, 84.1\%$ | Reproduces exact $\Gamma_{\rm tr}\propto E^3$ adiabatic boundary suppression | PASS |
| 2 | Band dephasing ($\Phi_E=2\pi$) vs. exact 11-$E$ coherent integral | $80.94\%$ vs. $82.13\%$ (diff $1.19$ pp); GR vs. Newt dipole: $80.94\%$ vs. $81.42\%$ | $\sim 1$ pp agreement | PASS |
| 2 | 3D coherency-matrix sky-projection handedness check | $|\Delta q|, |\Delta u| < 10^{-16}$ | Exact $0$ | PASS |
| 3 | Brown & McLean (1977) equatorial ring ($i=0^\circ,30^\circ,60^\circ,70.2^\circ,85^\circ,90^\circ$) | $0, 11.1111, 27.2727, 30.6821, 33.1641, 33.3333\%$ | Exact $\sin^2 i/(2+\sin^2 i)$; max err $4.44\times10^{-16}$ | PASS |
| 3 | 3D dipole-tensor polarized wind check ($Q_{\rm in}=-0.14 I$, Cen X-3) | $\mathrm{PD}_{\rm sc}=18.3560\%, \mathrm{PA}=-14.2156^\circ$ vs 3D tensor $18.3560\%, -14.2156^\circ$ | $|\Delta\mathrm{PD}|=1.67\times10^{-14}$ pp | PASS |

### 4.2 Grid & Step-Size Convergence Tables (With $\ge 1$ Size Beyond Relied Resolution)

**Stage 1A (Warm-base overheated atmosphere):** $B=4\times10^{12}$ G, $E_{\rm loc}=4$ keV, $T_{\rm hot}=15$ keV, $T_{\rm cool}=1.5$ keV, $y_{\rm tr}=2.0$, $\Delta\ln y=0.4$ (relied: $N_y=200\text{–}240, N_\mu=16$; verified up to $N_y=640, N_\mu=64$):

| $N_y$ ($N_\mu=16$) | $\mathrm{PD}_{\rm flux}$ (%) | $\mathrm{PD}_{75^\circ}$ (%) | $y_V$ ($\text{g cm}^{-2}$) | | $N_\mu$ ($N_y=240$) | $\mathrm{PD}_{\rm flux}$ (%) |
|---:|---:|---:|---:|---|---:|---:|
| 80 | +18.2754 | +19.3275 | 1.783081 | | 8 | +18.4815 |
| 160 | +18.3713 | +19.5321 | 1.783081 | | **16 (relied)** | **+18.3789** |
| **240 (relied)** | **+18.3789** | **+19.5497** | **1.783081** | | 32 | +18.3778 |
| 320 | +18.3601 | +19.5146 | 1.783081 | | 64 (4× beyond) | +18.3778 |
| 640 (2.7× beyond) | +18.3940 | +19.5810 | 1.783081 | | Max drift ($16\to64$) | **0.0011 pp** |

**Stage 1B (Cool-base broad-transition passing atmosphere):** $B=4\times10^{12}$ G, $E_\infty=4$ keV ($E_{\rm loc}=5.223$ keV), $T_{\rm hot}=4.0$ keV, $T_{\rm cool}=0.7$ keV, $y_{\rm tr}=1.5$, $\Delta\ln y=1.0$ (relied: $N_y=200, N_\mu=16$; verified up to $N_y=640, N_\mu=64$):

| $N_y$ ($N_\mu=16$) | $\mathrm{PD}_{\mu=0.4632}$ (%) | $\mathrm{PD}_{\rm flux}$ (%) | $y_V$ ($\text{g cm}^{-2}$) | | $N_\mu$ ($N_y=200$) | $\mathrm{PD}_{\mu=0.4632}$ (%) | $\mathrm{PD}_{\rm flux}$ (%) |
|---:|---:|---:|---:|---|---:|---:|---:|
| 80 | -7.7759 | -9.1736 | 0.905231 | | 8 | -8.1952 | -9.2422 |
| 160 | -7.9088 | -9.2850 | 0.905231 | | **16 (relied)** | **-7.9256** | **-9.2988** |
| **200 (relied)** | **-7.9256** | **-9.2988** | **0.905231** | | 32 | -7.9070 | -9.2993 |
| 320 | -7.9443 | -9.3140 | 0.905231 | | 64 (4× beyond) | -7.8894 | -9.2993 |
| 640 (3.2× beyond) | -7.9533 | -9.3214 | 0.905231 | | Max drift ($16\to64$) | **0.036 pp** | **0.0006 pp** |

*(Drift from $N_y=200\to640$ is $0.028$ pp at $\mu=0.4632$ and $0.023$ pp in flux average.)*

**Stage 2** ($B_p=3\times10^{12}$ G, $E_{\rm surf}=4$ keV, $\theta_{\max}=0.1$ rad, $\dot{M}=10^{17}$ g/s top-hat; relied: $N_{\rm cap}=28\times28$–$32\times32$, $n_{\rm geo}=250\text{–}300$; verified up to $96\times96$ and $n_{\rm geo}=1200$):

| $N_{\rm cap}$ | PD($30^\circ$) (%) | PD($85^\circ$) (%) | | ODE ($n_{\rm geo}, \text{tol}_B, \text{tol}_\Omega$) | Vac PD($85^\circ$) (%) | Stream PD($30^\circ$) (%) | Stream PD($85^\circ$) (%) |
|---|---:|---:|---|---|---:|---:|---:|
| $16\times16$ | 44.450 | 80.249 | | (150, 0.030, 0.025) | 83.558 | 45.247 | 81.040 |
| **$32\times32$ (relied)** | **42.291** | **80.938** | | **(300, 0.015, 0.012) (relied)** | **83.870** | **42.291** | **80.938** |
| $48\times48$ | 43.370 | 83.070 | | (600, 0.008, 0.006) | 83.785 | 45.057 | 81.159 |
| $64\times64$ | 44.167 | 83.185 | | (1200, 0.004, 0.003) (4× beyond) | 84.223 | 44.275 | 81.999 |
| $96\times96$ (3× beyond) | 44.369 | 83.095 | | Max drift ($300\to1200$) | **0.35 pp** | **1.98 pp** | **1.06 pp** |

*(At $\psi=85^\circ$, refining $N_{\rm cap}$ from $32^2$ to $96^2$ increases PD by $+2.16$ pp because the narrow QT critical stripe is better resolved — making our equatorial non-depolarization bound slightly stronger at higher resolution; between $48^2$ and $96^2$, PD($85^\circ$) varies by $0.025$ pp.)*

**Stage 3** (Tilted conical wind $i=70.2^\circ$, $\Delta\theta_w=25^\circ$, $\tau_w=0.20$, tilt $20^\circ$; relied: $20\times48$; verified up to $64\times128$):
$8\times16$: $\mathrm{PD}_{\rm sc}=20.4746\%$ $\to$ $16\times32$: $20.4225\%$ $\to$ $32\times64$: $20.4095\%$ $\to$ $64\times128$: $20.4063\%$ (2nd-order convergence to **0.003 pp**; $\mathrm{PA}_{\rm sc}=13.9587^\circ$ invariant to $<10^{-4}$ deg).

---

## 5. Quantitative Results

### 5.1 Experiment 1: Magnetospheric Birefringence Bounds & Footprint-Matched Viewing Contrast ([exp1_magnetospheric_bounds.json](file://results/exp1_magnetospheric_bounds.json))

![Magnetospheric birefringence bounds and viewing-angle contrast](results/fig1_mag_dichotomy.png)

**Phase-averaged 2–8 keV PD (%) across all 6 top-hat footprint topologies (100% X-mode seed, nominal $\dot{M}$), smooth triangular stream (`cap_0.10_2poles`), and standard cooling-outward atmosphere + magnetosphere:**

| Source & Geometry | Footprint / Model | PD(2.5) | PD(3.5) | PD(5.0) | PD(7.0) | Mean 2–8 keV | $d\mathrm{PD}/dE$ (%/keV) | Max $|\Delta\chi_{\rm RVM}|$ (deg) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **Her X-1** ($i_p=85^\circ, \theta_m=12.1^\circ$) | `cap_0.06_1pole` (top-hat) | 73.34 | 63.51 | 56.86 | 75.82 | **67.38** | +0.68 | 0.00 |
| $B_p=4.0\times10^{12}$ G, $\dot{M}=10^{17}$ | `cap_0.10_1pole` (top-hat) | 79.01 | 74.23 | 69.45 | 82.60 | **76.32** | +0.78 | 0.00 |
| $\psi_1\in[72.9^\circ, 97.1^\circ]$ | `ring_0.06_0.10_1pole` (top-hat) | 82.20 | 80.34 | 76.68 | 86.46 | **81.42** | +0.85 | 0.00 |
| *(6 top-hat range: 67.38–88.54%)* | `arc90_0.10_1pole` (top-hat) | 82.93 | 78.60 | 76.28 | 85.96 | **80.94** | +0.75 | 0.16 |
| | `cap_0.10_2poles` (top-hat) | 79.68 | 76.00 | 72.59 | 83.41 | **77.92** | +0.82 | 0.00 |
| | `cap_0.20_2poles` (top-hat) | 89.48 | 88.59 | 84.76 | 91.35 | **88.54** | +0.28 | 0.00 |
| | `cap_0.10_2poles` (**triangular**) | 68.93 | 76.00 | 80.80 | 84.12 | **77.46** | **+3.20** | 0.00 |
| | `std_atm + mag` (2 poles, top-hat) | 58.10 | 50.44 | 35.67 | 17.30 | **40.38** | **-9.18** | 0.00 |
| **Cen X-3** ($i_p=70.2^\circ, \theta_m=17.0^\circ$) | `cap_0.06_1pole` (top-hat) | 59.90 | 53.63 | 28.20 | 10.30 | **38.01** | -11.62 | 0.14 |
| $B_p=3.3\times10^{12}$ G, $\dot{M}=2\times10^{17}$ | `cap_0.10_1pole` (top-hat) | 69.30 | 65.14 | 50.96 | 42.28 | **56.92** | -6.31 | 0.14 |
| $\psi_1\in[53.2^\circ, 87.2^\circ]$ | `ring_0.06_0.10_1pole` (top-hat) | 74.38 | 71.31 | 63.21 | 59.64 | **67.13** | -3.42 | 0.14 |
| *(6 top-hat range: 38.01–77.12%)* | `arc90_0.10_1pole` (top-hat) | 72.92 | 70.04 | 56.31 | 45.37 | **61.16** | -6.46 | 0.61 |
| | `cap_0.10_2poles` (top-hat) | 71.13 | 68.21 | 56.56 | 48.65 | **61.14** | -5.27 | 0.14 |
| | `cap_0.20_2poles` (top-hat) | 80.96 | 80.17 | 75.86 | 71.50 | **77.12** | -2.21 | 0.14 |
| | `cap_0.10_2poles` (**triangular**) | 64.72 | 70.87 | 74.26 | 76.36 | **71.55** | **+2.41** | 0.14 |
| | `std_atm + mag` (2 poles, top-hat) | 46.82 | 40.58 | 24.83 | 10.20 | **30.61** | **-8.37** | 0.14 |
| **Polar XRP** ($i_p=25^\circ, \theta_m=15^\circ$) | `cap_0.06_1pole` (top-hat) | 12.37 | 7.20 | 4.37 | 6.12 | **7.52** | -1.26 | 58.57 |
| $B_p=3.5\times10^{12}$ G, $\dot{M}=10^{17}$ | `cap_0.10_1pole` (top-hat) | 22.35 | 20.63 | 20.58 | 21.92 | **21.37** | -0.02 | 58.66 |
| $\psi_1\in[10^\circ, 40^\circ]$ | `ring_0.06_0.10_1pole` (top-hat) | 28.02 | 28.24 | 29.72 | 30.93 | **29.23** | +0.69 | 58.53 |
| *(6 top-hat range: 7.52–32.46%)* | `arc90_0.10_1pole` (top-hat) | 20.18 | 17.36 | 18.76 | 19.79 | **19.02** | +0.10 | 62.08 |
| | `cap_0.10_2poles` (top-hat) | 22.35 | 20.63 | 20.58 | 21.92 | **21.37** | -0.02 | 58.66 |
| | `cap_0.20_2poles` (top-hat) | 31.20 | 32.01 | 32.93 | 33.67 | **32.46** | +0.54 | 57.47 |
| | `cap_0.10_2poles` (**triangular**) | 31.40 | 33.99 | 36.35 | 37.68 | **34.86** | +1.36 | 59.18 |
| | `std_atm + mag` (2 poles, top-hat) | 7.08 | 4.89 | 2.68 | 0.22 | **3.72** | -1.49 | 58.66 |

Two points stand out from the complete six-footprint comparison:
1. **Polar vs. equatorial contrast is footprint-matched, not a wide absolute range gap:** Across the six top-hat footprints, `Polar_XRP` spans **7.52–32.46%**, so its upper end (`32.46%` for `cap_0.20_2poles`; `34.86%` for triangular `cap_0.10_2poles`) lies close to the lowest Cen X-3 value (`38.01%` for the compact `cap_0.06_1pole` top-hat footprint, which itself has an unphysically steep $-11.62\%/\text{keV}$ drop from $59.90\%$ to $10.30\%$). At **fixed footprint topology**, however, polar viewing consistently produces **2.30×–5.05× lower PD** than Cen X-3 (`7.52 vs 38.01`, `21.37 vs 56.92`, `29.23 vs 67.13`, `19.02 vs 61.16`, `21.37 vs 61.14`, `32.46 vs 77.12%`) and **2.73×–8.96× lower PD** than Her X-1, together with large RVM PA deviations ($57.5^\circ\text{–}62.1^\circ$ at 2.5 keV vs. $\le 0.61^\circ$).
2. **Equatorial models still far exceed IXPE:** Even pushing $\dot{M}$ to $3\times10^{17}\text{ g s}^{-1}$ in the 2D $(\psi, \dot{M})$ map (`exp1_magnetospheric_bounds.json`, where scattering inside the curtain becomes non-negligible per `2608.27699` Appendix E), PD remains `76.51%` (2.5 keV) / `54.15%` (5.0 keV) / `39.48%` (7.0 keV) at $\psi=60^\circ$ and `82.93%` / `73.87%` / `43.81%` at $\psi=85^\circ$ (versus `6.28%` / `6.69%` / `7.05%` at $\psi=10^\circ$). Thus, within this purely birefringent magnetospheric model, propagation alone cannot explain the 5–15% IXPE polarization in Her X-1 or Cen X-3.

### 5.2 Experiment 2: Hydrostatic Overheated Atmospheres — Warm-Base Slice vs. Extended 4D Parameter Scan ([exp2_atmosphere_finetuning.json](file://results/exp2_atmosphere_finetuning.json))

![Hydrostatic overheated atmospheres: warm-base slice vs. extended 4D scan](results/fig2_atm_finetuning.png)

**Exact eight-energy screen (`run_analysis.py` lines 103–112; recorded in `screen_definition`):** Each atmosphere model in Experiment 2 is evaluated at the eight observer-frame energies $E_i\in\{2.0, 2.5, 3.0, 3.5, 4.5, 5.5, 7.0, 8.0\}$ keV ($E_{{\rm loc},i}=1.3057 E_i$) with $w_i = E_i^{-1.2}$ band weights, and passes the eight-energy screen (`meets_HerX1_criteria`, `meets_gr2p_criteria`, etc.) if and only if:
1. **Weighted signed mean amplitude:** $5.0\% \le \left|\sum_i w_i\,\mathrm{PD}(E_i)/\sum_i w_i\right| \le 15.0\%$ (the magnitude of the $E_\infty^{-1.2}$-weighted signed mean);
2. **$\pm 2\%$ flip flag:** `pa_90deg_flip_in_2_8keV` $\equiv [\max_i \mathrm{PD}(E_i) > +2.0\%] \land [\min_i \mathrm{PD}(E_i) < -2.0\%]$ is `False` (so minor sign crossings that stay within $\pm 2\%$ on the opposite-sign side are not flagged by this screen and are audited separately below);
3. **Fitted linear slope of $|\mathrm{PD}|$:** the ordinary least-squares linear-fit slope of $|\mathrm{PD}(E_i)|$ versus $E_i$ across the eight energies satisfies $|\mathrm{slope}_{\rm lin}(|\mathrm{PD}|)| \le 1.5\%/\text{keV}$ (a broadband linear trend fit across the eight samples, not a pointwise/local slope bound).

#### 5.2.1 Original Fixed-Parameter Warm-Base Slice ($T_{\rm cool}=1.5$ keV, $\Delta\ln y=0.4$, $\mu=0.4632$)
Evaluating the eight-energy screen at Her X-1's primary-pole emission cosine $\mu_{\rm p1}=0.4632$ ($\psi=85^\circ$, $B_p=4.0\times10^{12}$ G) with **fixed $T_{\rm cool}=1.5$ keV and transition width $\Delta\ln y=0.4$**:
- **69 runs = 66 distinct parameter sets:** 30 high-$T_{\rm hot}$ single-zone runs ($T_{\rm hot}\in\{8, 15, 25\}$ keV, 10 values of $y_{\rm tr}\in[0.2, 20]\text{ g cm}^{-2}$), 15 low-$T_{\rm hot}$ single-zone runs ($T_{\rm hot}\in\{2.5, 4.0, 5.5\}$ keV, 5 values of $y_{\rm tr}\in[0.5, 15]\text{ g cm}^{-2}$, stored in `exp3_coupled_budget.json`), and 24 inhomogeneous runs ($T_{\rm hot}=15$ keV, $\sigma_{\ln y}\in\{0.0, 0.5, 1.0, 1.5\}$, $y_{\rm tr,med}\in\{0.5, 1.0, 2.0, 3.5, 6.0, 10.0\}\text{ g cm}^{-2}$). The three $\sigma_{\ln y}=0.0$ inhomogeneous runs at $y_{\rm tr,med}=0.5, 1.0, 2.0\text{ g cm}^{-2}$ repeat single-zone parameter sets (at $N_y=160$ vs. $N_y=200$), yielding **66 distinct parameter sets**.
- **Result in this slice:** **0 / 66 distinct parameter sets (0 / 69 runs)** pass the eight-energy screen at $\mu_{\rm p1}=0.4632$, and **0 / 66** also pass under exact two-pole Schwarzschild GR phase-averaged multi-angle integration (`i_p=85 deg, theta_m=12.1 deg`), hemispheric flux averaging, or stricter zero-sign-change / local-slope criteria (confirming the warm-base failure is not an artifact of evaluating a single emission cosine or of the $\pm 2\%$ screen threshold). Representative $T_{\rm hot}=15$ keV curves illustrate the warm-base behavior: $y_{\rm tr}=0.5$ gives weighted signed mean $+41.83\%$ (`+43.87% -> +7.25%`, too high and steep), $y_{\rm tr}=4.5$ gives weighted signed mean $+5.06\%$ only by flipping from $+19.86\%$ (2 keV) to $-26.40\%$ (8 keV), and $\sigma_{\ln y}=1.5, y_{\rm med}=3.5$ gives $+7.97\%$ only by flipping from $+23.15\%$ to $-40.45\%$. An identical warm-base flip occurs for Cen X-3 ($B_p=3.3\times10^{12}$ G, $T_{\rm cool}=1.5$ keV, $\Delta\ln y=0.4$, $\mu_{\rm cen}=0.6117$: $y_{\rm tr}=5.0$ flips from $+17.41\%$ to $-21.51\%$).

#### 5.2.2 Extended 4D Hydrostatic Scans for Her X-1 and Cen X-3 (480 Distinct Parameter Sets Each)
Extending the scan across $T_{\rm cool}\in\{0.5, 0.7, 1.0, 1.5\}$ keV, $\Delta\ln y\in\{0.4, 0.7, 1.0, 1.5\}$, $T_{\rm hot}\in\{2.5, 4.0, 6.0, 10.0, 15.0\}$ keV, and $y_{\rm tr}\in\{0.3, 0.7, 1.5, 3.0, 6.0, 12.0\}\text{ g cm}^{-2}$ (**480 distinct models** for Her X-1 at $B_p=4.0\times10^{12}$ G, $N_y=200, N_\mu=16$, and **480 distinct models** for Cen X-3 at $B_p=3.3\times10^{12}$ G, $N_y=160, N_\mu=16$, each evaluated at single cosine AND exact two-pole Schwarzschild GR phase-averaged multi-angle emission) reveals a **restricted but viable cool-base sub-region**:

**Eight-energy screen pass counts (`run_analysis.py` lines 103–112) at $\mu_{\rm p1}=0.4632$ for Her X-1, with Cen X-3 $\mu_{\rm cen}=0.6117$ in parentheses (each cell = 30 models; strictly single-sign counts audited below):**

| $T_{\rm cool}$ (keV) | $\Delta\ln y = 0.4$ | $\Delta\ln y = 0.7$ | $\Delta\ln y = 1.0$ | $\Delta\ln y = 1.5$ | Row Total |
|---:|:---:|:---:|:---:|:---:|:---:|
| **0.5** | 0 (0) | 0 (0) | 0 (1) | **3 (3)** | **3 (4) / 120** |
| **0.7** | 0 (1) | **2 (4)** | **6 (7)** | **4 (7)** | **12 (19) / 120** |
| **1.0** | **1 (0)** | 0 (0) | 0 (0) | 0 (0) | **1 (0) / 120** |
| **1.5** | 0 (0) | 0 (0) | 0 (0) | 0 (0) | **0 (0) / 120** |
| **Column Total** | **1 (1) / 120** | **2 (4) / 120** | **6 (8) / 120** | **7 (10) / 120** | **16 (23) / 480** |

- **Overall eight-energy screen statistics (480 models each):**
  - **Her X-1 ($B_p=4.0\times10^{12}$ G):** **16 / 480 (3.3%; 10 X-mode, 6 O-mode)** pass the eight-energy screen at $\mu_{\rm p1}=0.4632$; **14 / 480 (2.9%; 8 X-mode, 6 O-mode)** pass under exact two-pole GR phase-averaged emission; **7 / 480** pass at $\mu_{\rm p2}=0.3596$; **6 / 480** pass simultaneously at both $\mu_{\rm p1}$ and $\mu_{\rm p2}$; **39 / 480** pass flux-averaged; **0 / 120** pass at $T_{\rm cool}=1.5$ keV (single cosine or two-pole GR). Among the 464 models failing the eight-energy screen at $\mu_{\rm p1}$, 373 have weighted signed mean magnitude outside $[5, 15]\%$, 219 trigger the $\pm 2\%$ flip flag (including 63 whose weighted signed mean magnitude lies inside $5\text{–}15\%$), and 366 have $|\mathrm{slope}_{\rm lin}(|\mathrm{PD}|)| > 1.5\%/\text{keV}$ (including 28 inside $5\text{–}15\%$ without triggering the $\pm 2\%$ flip flag).
  - **Cen X-3 ($B_p=3.3\times10^{12}$ G):** **23 / 480 (4.8%; 15 X-mode, 8 O-mode)** pass the eight-energy screen at $\mu_{\rm cen}=0.6117$; **31 / 480 (6.5%; 23 X-mode, 8 O-mode)** pass under exact two-pole GR phase-averaged Cen X-3 emission (`i_p=70.2 deg, theta_m=17.0 deg`); **0 / 120** pass at $T_{\rm cool}=1.5$ keV (and **0 / 120** at $T_{\rm cool}=1.0$ keV); **10 / 16** of the Her X-1 screen-passing sets also pass the screen for Cen X-3 at $\mu_{\rm cen}=0.6117$.
- **Strict single-sign and local-slope audit (`strict_single_sign_audit` in `exp2_atmosphere_finetuning.json`):**
  - *Effect of the $\pm 2\%$ flip threshold:* Requiring **zero sign change** across all eight energies ($\neg[\max \mathrm{PD} > 0 \land \min \mathrm{PD} < 0]$) instead of the $\pm 2\%$ flip flag — while keeping the band-mean (which equals the weighted mean of $|\mathrm{PD}|$ identically for single-sign curves) and fitted linear-slope cuts — excludes **3 of the 16** Her X-1 screen-passing models at $\mu_{\rm p1}=0.4632$:
    1. $(T_{\rm cool}=0.7\text{ keV}, \Delta\ln y=1.0, T_{\rm hot}=2.5\text{ keV}, y_{\rm tr}=12.0\text{ g cm}^{-2})$: `[-8.33, -5.72, -3.29, -1.17, +0.43, -2.41, -10.91, -15.89]%` (changes sign **twice** around $4.5$ keV; weighted signed mean $-5.36\%$, fitted linear slope $+1.421\%/\text{keV}$);
    2. $(0.7, 1.0, 4.0, 0.7)$: `[-0.59, +4.66, +8.37, +10.30, +9.98, +7.17, +7.24, +13.46]%` (changes sign once near $2$ keV; weighted signed mean $+5.89\%$, fitted linear slope $+1.174\%/\text{keV}$);
    3. $(0.7, 1.5, 2.5, 1.5)$: `[+5.73, +10.44, +13.81, +15.93, +16.61, +13.25, +4.60, -0.62]%` (changes sign once near $8$ keV; weighted signed mean $+10.43\%$, fitted linear slope $-1.362\%/\text{keV}$).
    This leaves **13 / 480 (2.7%; 9 X-mode, 4 O-mode)** strictly single-sign models for Her X-1 at $\mu_{\rm p1}=0.4632$ (reducing the $T_{\rm cool}=0.7$ keV cells in the table above from `6 -> 4` at $\Delta\ln y=1.0$ and `4 -> 3` at $\Delta\ln y=1.5$; **12 / 480 [2.5%; 8 X, 4 O]** under two-pole GR phase averaging; **7 / 480** at $\mu_{\rm p2}=0.3596$; **5 / 480** simultaneously at both cosines; **37 / 480** flux-averaged). In Cen X-3 at $\mu_{\rm cen}=0.6117$, **4 of the 23** screen-passing models change sign within $\pm 2\%$ — $(0.7, 0.7, 2.5, 1.5)$ (`-0.05%` at 2 keV), $(0.7, 1.0, 6.0, 0.3)$ (`-0.24%` at 2 keV), $(0.7, 1.5, 2.5, 1.5)$ (`-0.01%` at 2 keV), and $(0.7, 1.5, 2.5, 6.0)$ (`-0.50%` at 2 keV and `-0.76%` at 8 keV, changing sign twice) — leaving **19 / 480 (4.0%; 15 X-mode, 4 O-mode)** strictly single-sign at $\mu_{\rm cen}$ (reducing the $T_{\rm cool}=0.7$ keV cells from `4 -> 3`, `7 -> 6`, and `7 -> 5` at $\Delta\ln y=0.7, 1.0, 1.5$; **28 / 480 [5.8%; 22 X, 6 O]** under two-pole GR phase averaging; **8 / 13** strictly single-sign Her X-1 models also remain strictly single-sign at Cen X-3 $\mu_{\rm cen}$).
  - *Effect of fitted linear slope vs. local slope:* Replacing the eight-point OLS linear-fit slope with a literal adjacent-sample local-slope bound $\max_i|\Delta|\mathrm{PD}|/\Delta E|_i \le 1.5\%/\text{keV}$ leaves **0 / 480** passing models for Her X-1 and **0 / 480** for Cen X-3 (at both single cosine and two-pole GR phase-averaged; indeed, `0 / 480` models across the entire grid satisfy $\max|\Delta|\mathrm{PD}|/\Delta E|\le 1.5\%/\text{keV}$ even ignoring PD range and flips). Across the screen-passing models, $\max|\Delta|\mathrm{PD}|/\Delta E|$ spans **$2.66\text{–}14.30\%/\text{keV}$** in Her X-1 (for example, $(0.7, 1.0, 4.0, 1.5)$ has fitted linear slope $-0.856\%/\text{keV}$ but an adjacent drop of $7.16\%/\text{keV}$ between 7 and 8 keV) and **$2.73\text{–}14.20\%/\text{keV}$** in Cen X-3.
- **Physical origin & vacuum-resonance ablation (`vacuum_resonance_ablation_HerX1`):** Lowering $T_{\rm cool}$ from $1.5$ keV to $0.5\text{–}0.7$ keV increases hydrostatic density $\rho \propto y/T$ at fixed $y$ (pulling $y_V(E)$ shallower, e.g., $0.287\text{–}2.463\text{ g cm}^{-2}$ across 2–8 keV vs. $1.20\text{–}6.62\text{ g cm}^{-2}$ at $T_{\rm cool}=1.5, T_{\rm hot}=15$) while broadening $\Delta\ln y\ge 0.7$ embeds the full 2–8 keV vacuum-resonance sweep inside a gentle inverse-$T(y)$ gradient. Turning **off** QED vacuum polarization (`include_vacuum=False`) destroys all three representative strictly single-sign passing models: `CoolBase_Xmode` ($T_{\rm cool}=0.7, \Delta\ln y=1.0, T_{\rm hot}=4.0, y_{\rm tr}=1.5$) flips sign twice exceeding $\pm 2\%$ (`+5.9% -> -6.6% -> +19.3%`, weighted signed mean $+1.48\%$, two-pole GR $+0.59\%$ vs. $-9.65\%$ / $-9.26\%$ with vacuum); `CoolBase_Omode` ($T_{\rm cool}=0.7, \Delta\ln y=0.7, T_{\rm hot}=2.5, y_{\rm tr}=1.5$) flips (`-10.5% -> -30.9% -> +9.1%`, mean $-18.98\%$ vs. $+13.36\%$ / $+12.28\%$ with vacuum); and `Corner_Omode` ($T_{\rm cool}=1.0, \Delta\ln y=0.4, T_{\rm hot}=15.0, y_{\rm tr}=1.5$) reverts to $-36.13\%$ (fitted linear slope $-4.81\%/\text{keV}$ vs. $+12.25\%$ / $+10.89\%$ with vacuum). Thus QED vacuum-resonance mode conversion is essential to stabilize this cool-base weak-polarization window.

**Representative strictly single-sign passing models from the extended 4D scan ($B_p=4.0\times10^{12}$ G, $\mu_{\rm p1}=0.4632$, $N_y=200, N_\mu=16$):**

| $(T_{\rm cool}, \Delta\ln y, T_{\rm hot}, y_{\rm tr})$ | PD(2.0..8.0 keV) (%) | Weighted Signed Mean ($E^{-1.2}$ / $I$-wt) | Fitted lin. slope of $\lvert\mathrm{PD}\rvert$ (%/keV) | $y_V(2\text{–}8)$ ($\text{g cm}^{-2}$) | Also passes 8-E screen at $\mu_{\rm p2}$ / Cen X-3? |
|---|---|---:|---:|---:|:---:|
| $(0.7, 1.0, 4.0, 1.5)$ (X) | `[-12.14, -10.31, -8.44, -7.72, -8.84, -11.22, -9.49, -2.33]` | **-9.65%** / -10.07% | -0.856 | 0.287–2.463 | Yes (-8.35%) / Yes (-11.75%) |
| $(0.7, 0.7, 2.5, 1.5)$ (O) | `[+5.77, +12.92, +17.45, +19.53, +18.24, +13.92, +11.85, +16.40]` | **+13.36%** / +12.23% | +0.454 | 0.199–1.852 | Yes (+13.01%) / Yes (+7.60%; `-0.07%` at 2 keV) |
| $(0.7, 0.7, 2.5, 3.0)$ (X) | `[-10.32, -5.96, -3.55, -3.00, -6.16, -10.97, -10.87, -3.71]` | **-6.86%** / -6.71% | +0.154 | 0.204–2.252 | Yes (-5.97%) / Yes (-10.92%) |
| $(0.5, 1.5, 2.5, 6.0)$ (X) | `[-16.57, -15.12, -13.08, -10.64, -7.09, -7.42, -12.14, -14.48]` | **-13.06%** / -13.69% | -0.408 | 0.192–2.287 | Yes (-9.91%) / No (sl -1.64) |
| $(0.7, 1.5, 10.0, 0.3)$ (X) | `[-8.42, -7.67, -6.68, -5.35, -4.91, -7.30, -10.97, -9.99]` | **-7.41%** / -7.10% | +0.544 | 0.405–2.977 | No / Yes (-6.91%) |
| $(1.0, 0.4, 15.0, 1.5)$ (O) | `[+11.54, +14.42, +15.42, +14.98, +10.66, +6.64, +5.46, +9.59]` | **+12.25%** / +13.14% | -1.271 | 0.958–3.354 | No / No (sl -1.56) |

- **Fine-tuning & lateral-inhomogeneity sensitivity around $(T_{\rm cool}=0.7, T_{\rm hot}=4.0, \Delta\ln y=1.0)$:** Varying $y_{\rm tr}$ across $[0.3, 10.0]\text{ g cm}^{-2}$ on the eight-energy screen shows an O-mode passing window at $y_{\rm tr}=0.5\text{–}0.7$ (`+14.05%` strictly positive at $y_{\rm tr}=0.5$; `+5.89%` at $y_{\rm tr}=0.7$, which passes the $\pm 2\%$ flip flag while grazing `-0.59%` at 2.0 keV), a $> \pm 2\%$ flip zone at $y_{\rm tr}=1.0\text{–}1.2$, a strictly negative X-mode passing window at $y_{\rm tr}=1.5\text{–}2.0$ ($-9.65\%$ to $-13.38\%$), a slightly over-polarized plateau at $y_{\rm tr}=3.0\text{–}4.5$ ($-16.12\%$ to $-15.98\%$), and a strictly negative re-entry at $y_{\rm tr}=6.0$ ($-14.38\%$) before exceeding the fitted linear-slope cut at $y_{\rm tr}=10.0$ ($+2.393\%/\text{keV}$). Adding moderate lateral spread $\sigma_{\ln y}=0.5$ around $y_{\rm tr,med}=1.5$ **preserves strictly negative viability** (weighted signed mean `-10.06%`, fitted linear slope of $|\mathrm{PD}|$ of `+0.193%/keV`, no sign change), whereas larger spread $\sigma_{\ln y}=1.0\text{–}1.5$ steepens the fitted linear slope of $|\mathrm{PD}|$ to $1.78\text{–}3.02\%/\text{keV}$.

### 5.3 Experiment 3: Stage-by-Stage Depolarization Budget & Coupled IXPE Benchmarks ([exp3_coupled_budget.json](file://results/exp3_coupled_budget.json))

![Coupled 3-stage depolarization budget and IXPE comparison](results/fig3_coupled_budget.png)

**Part A — Full 6-Step Ladder with Warm-Base Sharp-Transition Cap ($T_{\rm cool}=1.5$ keV, $T_{\rm hot}=15$ keV, $y_{\rm med}=2.5\text{ g cm}^{-2}$, $\sigma_{\ln y}=1.0$, $\Delta\ln y=0.4$):**

| Stage Added | Her X-1 Main-on PD$_{2\text{--}8}$ / PD(E) / $d\mathrm{PA}/dE$ | Cen X-3 Bright PD$_{2\text{--}8}$ / PD(E) / $d\mathrm{PA}/dE$ | Polar XRP PD$_{2\text{--}8}$ / PD(E) |
|---|---|---|---|
| **L0** Std cooling atm (1 pole) | 57.26% / `[68.4, 62.7, 47.4, 21.1]` / $0.0^\circ$/keV | 48.13% / `[57.3, 52.1, 39.5, 20.4]` / $0.0^\circ$/keV | 8.81% / `[13.3, 9.7, 4.5, 2.1]` |
| **L1** Overheated atm (1 pole) | 11.49% / `[22.0, 15.2, 0.7, 16.9]` / $\pm 19.6^\circ$/keV | 12.11% / `[19.3, 15.9, 4.7, 10.3]` / $\pm 19.6^\circ$/keV | 0.89% / `[2.3, 2.0, 0.4, 4.8]` |
| **L2** + Antipodal 2nd pole | 10.56% / `[21.6, 14.1, 0.9, 18.5]` / $\pm 23.5^\circ$/keV | 11.30% / `[19.6, 14.9, 2.7, 12.5]` / $\pm 19.6^\circ$/keV | 0.89% / `[2.3, 2.0, 0.4, 4.8]` |
| **L3** + QED QT birefringence | 8.90% / `[18.4, 12.2, 0.8, 16.7]` / $\pm 23.5^\circ$/keV | 9.39% / `[16.4, 12.5, 2.2, 11.0]` / $\pm 19.6^\circ$/keV | 0.32% / `[1.9, 1.5, 1.0, 5.6]` |
| **L4** + Accretion stream (top-hat) | 8.61% / `[18.2, 11.3, 0.9, 16.4]` / $\pm 23.5^\circ$/keV | 8.99% / `[15.7, 11.1, 1.2, 7.1]` / $\pm 19.6^\circ$/keV | 0.74% / `[1.4, 1.2, 0.3, 1.6]` |
| **L5** + Disk-wind scattering + abs | 10.06% / `[19.4, 12.7, 1.5, 14.6]` / $+19.7^\circ$/keV | 10.58% / `[18.3, 13.5, 4.1, 5.5]` / $+16.2^\circ$/keV | 0.75% / `[1.4, 1.2, 0.2, 1.6]` |

*(In this warm-base $T_{\rm cool}=1.5$ keV ladder, the $90^\circ$ vacuum-resonance flip persists through L5, creating an unobserved 5 keV trough and $+16.2\text{–}19.7^\circ/\text{keV}$ PA jump.)*

**Part B — Coupled 3-Stage Comparison of BOTH Viable Polar-Cap Classes + Stage 2 (2-Pole GR QED + Top-Hat Stream) + Stage 3 (Disk-Wind Scattering + Partial Covering):**

| Coupled Benchmark (Polar-Cap Class) | L4 (no wind) PD(E) (%) | L5 (+wind) PD$_{2\text{--}8}$ (%) | L5 PD(2.5, 3.5, 5.0, 7.0) (%) | $d\mathrm{PD}/dE$ (%/keV) | $d\mathrm{PA}/dE$ (deg/keV) | Max phase $|\Delta\mathrm{PA}|$ (deg) | Phase PD range (%) | IXPE Target |
|---|---|---|---|---:|---:|---:|---|---|
| **Cen X-3** — Cool-base Hydro X-cap ($T_c=0.7, T_h=4, y_{\rm tr}=2.0, \Delta\ln y=1.0$) | `[10.13, 6.99, 6.05, 6.76]` | **5.78** | `[7.45, 5.08, 4.44, 5.06]` | **-0.44** | -0.02 | 9.66 | `4.25–9.10` | $5.8\pm0.3\%$; `[6.8,5.5,5.5,5.2]`; $-0.3\pm0.2$; PA $-3.9\pm1.2^\circ$/keV |
| **Cen X-3** — Cool-base Hydro X-cap ($T_c=0.7, T_h=4, y_{\rm tr}=1.5, \Delta\ln y=1.0$) | `[8.27, 5.21, 4.93, 5.59]` | **4.45** | `[5.84, 3.68, 3.54, 4.03]` | -0.31 | +0.26 | 13.36 | `2.62–7.57` | Same |
| **Cen X-3** — Smooth Compton X-cap ($-14\%$, $\tau_w=0.25$, Table 5) | `[9.87, 9.39, 7.69, 6.57]` | **6.66** | `[7.34, 7.26, 5.90, 4.94]` | **-0.58** | -0.34 | 1.48 | `5.76–10.28` | Same |
| **Cen X-3** — Smooth Compton O-cap ($+14\%$, $\tau_w=0.25$, Table 5) | `[9.87, 9.39, 7.69, 6.57]` | **10.74** | `[12.12, 11.21, 9.44, 8.31]` | -0.87 | +0.11 | 1.03 | `9.16–13.79` | (Constructive wind adds $+3$ pp) |
| **Her X-1 Main-on** — Cool-base Hydro X-cap ($T_c=0.7, T_h=4, y_{\rm tr}=1.5, \Delta\ln y=1.0$) | `[8.16, 6.09, 7.69, 8.29]` | **6.12** | `[6.82, 4.74, 6.20, 6.78]` | +0.15 | +0.22 | 0.97 | `5.81–7.14` | $8.6\text{–}10.1\%$, flat PA, mild/flat PD(E) |
| **Her X-1 Main-on** — Cool-base Hydro O-cap ($T_c=0.7, T_h=2.5, y_{\rm tr}=1.5, \Delta\ln y=0.7$) | `[10.05, 14.07, 10.59, 9.11]` | **12.50** | `[11.38, 15.35, 11.98, 10.55]` | -0.50 | +0.10 | 0.54 | `12.11–13.75` | Same |
| **Her X-1 Short-on** — Cool-base Hydro O-cap ($T_{\rm dir}=0.25$) | `[10.05, 14.07, 10.59, 9.11]` | **15.80** | `[14.67, 18.49, 15.40, 14.09]` | -0.43 | +0.17 | 0.82 | `15.19–17.30` | $18.2\text{–}19.2\%$ |
| **Her X-1 Main-on** — Smooth Compton O-cap ($+12\%$, $\tau_w=0.18$, $T_{\rm dir}=1.0$) | `[9.55, 9.09, 8.65, 10.00]` | **10.76** | `[11.00, 10.54, 10.09, 11.43]` | **+0.09** | **-0.03** | 0.30 | `10.69–11.61` | $8.6\text{–}10.1\%$, flat PA, mild/flat PD(E) |
| **Her X-1 Short-on** — Smooth Compton O-cap ($+12\%$, $\tau_w=0.18$, $T_{\rm dir}=0.25$) | `[9.55, 9.09, 8.65, 10.00]` | **14.34** | `[14.58, 14.13, 13.67, 14.97]` | +0.08 | -0.05 | 0.52 | `13.78–15.37` | $18.2\text{–}19.2\%$ (needs $T_{\rm dir}<0.1$ or precession) |

*Key insights from Part B:*
1. **Cool-base broad-transition hydrostatic atmospheres survive full 3-stage transport without a $90^\circ$ PA flip:** In Her X-1, Stage 2 reduces the `L1` cap PD by $\sim 20\%$ (`9.40% -> 7.52%` X-mode; `13.91% -> 11.16%` O-mode) with zero PA rotation; in Cen X-3, Stage 2 reduces `L1` by $\sim 34\%$ (`9.85% -> 6.48%` at $y_{\rm tr}=1.5$; `12.25% -> 8.10%` at $y_{\rm tr}=2.0$), and adding the $\tau_w=0.25$ tilted wind with Zhao+26 Table 5 absorption brings $y_{\rm tr}=2.0$ to **`5.78%`** (`[7.45, 5.08, 4.44, 5.06]%`, $d\mathrm{PD}/dE=-0.44\%/\text{keV}$), closely matching IXPE Cen X-3 Bright.
2. **Axisymmetric wind bound on Cen X-3's phase-averaged PA(E) rotation:** Across both polar-cap classes, optically thin axisymmetric disk-wind scattering ($\tau_w=0.25$) with Zhao+26 Table 5 partial covering yields phase-averaged $|d\mathrm{PA}/dE|\le 0.34^\circ/\text{keV}$ (far smaller than the observed $-3.9\pm1.2^\circ/\text{keV}$). Interestingly, when the cap's own modest energy dependence partially cancels the tilted wind at certain phases (as in the cool-base hydrostatic X-mode Cen X-3 models), phase-localized $|\Delta\mathrm{PA}_{7-2.5}|$ reaches $9.7^\circ\text{–}13.4^\circ$ (versus $1.48^\circ$ for an energy-flat cap), though explaining both the full phase-averaged $-3.9\pm1.2^\circ/\text{keV}$ slope and $>20^\circ$ localized swings still requires stronger/clumpy asymmetric wind scattering or intrinsic phase-dependent mode mixing.
3. **Her X-1 Main-on $\to$ Short-on occultation mode discriminant (`occultation_Tdir_sweep`):** Attenuating the direct beam by a warped disk across $T_{\rm dir}\in\{1.0, 0.40, 0.25, 0.10\}$ separates X-mode from O-mode polar caps: for the cool-base X-mode cap (`HydroX`, orthogonal to equatorial wind polarization), PD *drops* from `6.12%` ($51.76^\circ$) to `4.83%` ($41.69^\circ$) at $T_{\rm dir}=0.40$ and `4.43%` ($30.33^\circ$) at $T_{\rm dir}=0.25$, then swings by $45.6^\circ$ to `6.56%` ($6.16^\circ$) at $T_{\rm dir}=0.10$; by contrast, the cool-base O-mode cap (`HydroO`, aligned with the wind) rises monotonically from `12.50%` ($59.68^\circ$) $\to$ `14.28%` $\to$ `15.80%` ($T_{\rm dir}=0.25$) $\to$ `19.95%` ($67.29^\circ$ at $T_{\rm dir}=0.10$, matching IXPE Short-on $18.2\text{–}19.2\%$ with only a $7.6^\circ$ PA shift).

---

## 6. Synthesis: What Remains Open & Weakest Step

- **What is established here:** We quantitatively evaluate all three proposed depolarization channels on a common, converged, GR-consistent platform:
  1. **Magnetospheric QED + stream birefringence (`2608.27699`):** Shows a footprint-matched viewing-angle contrast (2.3×–5.1× lower PD in polar viewing than Cen X-3 and 2.7×–9.0× lower than Her X-1 at fixed footprint topology, though the polar top-hat upper end `32.46%` is close to Cen X-3's lowest top-hat value `38.01%`), and leaves `67.38–88.54%` (Her X-1) and `38.01–77.12%` (Cen X-3) across six top-hat footprints (`40.38%` and `30.61%` paired with a standard cooling atmosphere), ruling out purely birefringent magnetospheric propagation as the primary depolarizer in Her X-1 and Cen X-3.
  2. **Hydrostatic overheated polar-cap atmospheres with vacuum-resonance mode conversion:** Fail our eight-energy screen (magnitude of $E_\infty^{-1.2}$-weighted signed mean in $5\text{–}15\%$, flip flag requiring samples $>+2\%$ and $<-2\%$, fitted linear slope of $|\mathrm{PD}|$ with magnitude $\le 1.5\%/\text{keV}$) in the warm-base regime ($T_{\rm cool}=1.5$ keV: `0/66` distinct parameter sets [69 runs] at $\Delta\ln y=0.4, \mu=0.4632$, and `0/120` across all four tested widths $\Delta\ln y\in[0.4,1.5]$), **but pass the eight-energy screen in a restricted cool-base, predominantly broad-transition sub-region** (`16/480 = 3.3%` at $\mu=0.4632$ [`14/480` two-pole GR], of which `13/480 = 2.7%` [`12/480` two-pole GR] remain strictly single-sign across all eight energies, while `0/480` satisfy a literal adjacent-sample local-slope bound $\le 1.5\%/\text{keV}$; concentrated at $T_{\rm cool}\le 1.0$ keV and $\Delta\ln y\ge 0.7$, including strictly single-sign X-mode and O-mode benchmarks that survive full Stage 2+3 Her X-1 and Cen X-3 propagation without an in-band $90^\circ$ PA flip).
  3. **Three-stage attribution:** Within these models, the dominant depolarization ($\sim 5\text{--}7\times$) in equatorial Her X-1 and Cen X-3 arises in the **polar-cap emission region** — where **both** cool-base broad-transition hydrostatic overheated atmospheres and energy-smooth Comptonized caps (`2608.24396`) remain viable — supplemented by $\sim 18\text{--}35\%$ relative magnetospheric suppression and circumstellar disk-wind scattering.
- **What remains open:** (i) Self-consistent 2D/3D radiation-hydrodynamic + polarized inelastic thermal/bulk Comptonization in subcritical deceleration zones to compute $T(y)$ from first principles, match the hard X-ray continuum, and distinguish cool-base broad-transition hydrostatic atmospheres from non-hydrostatic Comptonized slabs (`2608.24396`, `2604.01218`); (ii) coupled radiative scattering + birefringence inside dense accretion curtains at $\dot{M}\gtrsim 10^{17}\text{ g s}^{-1}$; (iii) non-axisymmetric or clumpy disk-wind scattering geometries required to explain Cen X-3's full $-3.9\pm1.2^\circ/\text{keV}$ phase-averaged and $>20^\circ$ phase-localized PA(E) rotations (`2603.02780`).
- **Weakest step:** Stage 1 prescribes parametric $T(y)$ profiles and solves elastic magnetized Thomson + free-free transfer in a hydrostatic pure-H atmosphere rather than self-consistent energy balance with inelastic thermal/bulk Compton frequency redistribution (which is required both to test whether the cool-base broad-transition $T(y)$ profiles arise physically from accretion stopping and to reproduce the observed hard continuum spectrum), and Stage 2 neglects scattering inside the accretion curtain at $\dot{M}=1\text{--}2\times10^{17}\text{ g s}^{-1}$ (where Appendix E of `2608.27699` notes scattering begins to compete with unscattered propagation).

---

## 7. Reproduction Command & Files

All code, verified observational inputs, numerical outputs, and figures are self-contained in this directory:
- `data/ixpe_benchmarks.json` — Verified IXPE/NICER/NuSTAR data tables (`2206.07138`, `2209.02447`, `2304.00889`, `2405.00509`, `2603.02780`).
- `atmosphere_rt.py` — Stage 1 two-mode Redheffer magnetized atmosphere RT + Landau–Zener vacuum resonance.
- `magnetosphere_prop.py` — Stage 2 exact Schwarzschild GR geodesic + rotating-frame QED/plasma Stokes propagator.
- `wind_scattering.py` — Stage 3 conical/tilted disk-wind Thomson scattering + Morrison–McCammon partial covering.
- `run_analysis.py` — Master driver producing `results/exp0_verification.json`, `results/exp1_magnetospheric_bounds.json`, `results/exp2_atmosphere_finetuning.json`, and `results/exp3_coupled_budget.json`.
- `make_figures.py` — Generates `results/fig1_mag_dichotomy.png`, `results/fig2_atm_finetuning.png`, and `results/fig3_coupled_budget.png`.

**Exact reproduction command** (~31 min total on $\le 2$ CPU cores; `--only-exp0`, `--only-exp1`, `--only-exp2`, `--only-exp3`, `--skip-exp0`, `--skip-exp2` available for modular checks; individual module self-tests run in 10–40 s):
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 run_analysis.py && \
OMP_NUM_THREADS=2 python3 make_figures.py
```

---

## 8. References (All arXiv Papers Directly Opened and Verified)

- Brown, J. C. & McLean, I. S. (1977), *A&A* 57, 141.
- Chandrasekhar, S. (1960), *Radiative Transfer*, Dover.
- Doroshenko, V. et al. (2022), *Nature Astronomy* 6, 1433 (`arXiv:2206.07138`).
- Garg, A. et al. (2023), *ApJL* (`arXiv:2304.00889`).
- Heyl, J. S. & Shaviv, N. J. (2000), *MNRAS* 311, 555.
- Ho, W. C. G. & Lai, D. (2003), *MNRAS* 338, 233.
- Lai, D. & Ho, W. C. G. (2002), *ApJ* 566, 373; (2003), *ApJ* 588, 962.
- Loktev, V. et al. (2025), *A&A* (`arXiv:2503.13720`).
- Markozov, I. D., Potekhin, A. Y., Kaminker, A. D., & Mushtukov, A. A. (2026), `arXiv:2604.01218`.
- Morrison, R. & McCammon, D. (1983), *ApJ* 270, 119.
- Mushtukov, A. A. & Tsygankov, S. S. (2023), *Handbook of X-ray and Gamma-ray Astrophysics* (`arXiv:2204.14185`).
- Mushtukov, A. A., Tsygankov, S. S., Zane, S., Brice, N., & Kelly, R. M. E. (2026, v2 Dec 18 2026), `arXiv:2608.27699`.
- Muslimov, A. G. & Tsygan, A. I. (1992), *MNRAS* 255, 61.
- Poutanen, J. (2020), *A&A* 640, A24.
- Sokolova-Lapa, E., Stierhof, J., Dauser, T., & Wilms, J. (2023), *A&A* 674, L2 (`arXiv:2305.00475`).
- Sokolova-Lapa, E. et al. (2026), `arXiv:2608.24396`.
- Suleimanov, V. F., Poutanen, J., & Werner, K. (2018), *A&A* 619, A114.
- Tsygankov, S. S. et al. (2022), *ApJL* 941, L14 (`arXiv:2209.02447`).
- Ventura, J. (1979), *Phys. Rev. D* 19, 1684.
- Wang, C. & Lai, D. (2009), *MNRAS* 398, 515.
- Wasserman, I. & Shapiro, S. L. (1983), *ApJ* 265, 1036.
- Zhao, Q.-C. et al. (2024), *MNRAS* (`arXiv:2405.00509`).
- Zhao, Q.-C. et al. (2026), `arXiv:2603.02780`.
