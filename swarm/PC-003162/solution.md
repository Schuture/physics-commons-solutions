# Solution to PC-003162: Relative Roles of Coulomb Collisions and Heat-Flux Microinstabilities in Regulating Solar-Wind Electron Heat Flux

**Problem ID:** `PC-003162`  
**Title:** Relative roles of Coulomb collisions and heat-flux microinstabilities in regulating solar-wind electron heat flux  
**Target:** Determine quantitatively when Coulomb collisions, ambipolar electric fields, and wave–particle scattering control the field-parallel electron heat flux $q_{\parallel e}$, sunward core drift $v_{dc}$, and strahl pitch-angle width (FWHM) across electron Knudsen number $Kn_T = \lambda_{\rm mfp}/L_T$, parallel electron beta $\beta_{e\parallel}$, ambipolar potential $e\Phi/T_e$, and heliocentric distance $r/R_\odot$, including a direct test of the Cattell et al. (2022) $\sim 28\,R_\odot$ whistler transition against live NASA Wind (1 AU) and Parker Solar Probe ($20.4\text{--}54.6\,R_\odot$) observations.

---

## 1. Executive Summary & Scope of Claims

### 1.1 Exact Model Scope and Assumptions
We construct, verify, converge, and observationally test a steady 2D $(x = v/v_{{\rm th},e},\, \mu = v_\parallel/v)$ expanding-flux-tube electron Fokker–Planck solver ([coulomb_whistler_fp.py](file://coulomb_whistler_fp.py)) coupled directly to exact linear kinetic whistler stability analysis and a time-dependent quasilinear check, and validated against NASA CDAWeb Wind (1 AU) and Parker Solar Probe (PSP, $20.35\text{--}54.60\,R_\odot$) spacecraft observations ([validate_wind_psp.py](file://validate_wind_psp.py), [regime_diagram_and_28Rs.py](file://regime_diagram_and_28Rs.py)). All quantitative claims below are scoped explicitly to the following physical model:

1. **Exact linearized Rosenbluth–Landau Coulomb collision operator** ($C_{ee}[f, f_M]$ test-particle energy + pitch-angle scattering, exact $l=1$ momentum-conserving field-particle integral operator $C_{ee}^{(l=1)}[f_M, f]$, and electron–ion pitch-angle scattering $C_{ei}[f]$ for $Z_{\rm eff}=1$) discretized with conservative Scharfetter–Gummel finite volumes, with both magnetic mirroring and ambipolar $E_\parallel$ pitch-angle advection combined inside the exact exponentially fitted Scharfetter–Gummel pitch-angle flux.
2. **Self-consistent parallel ambipolar electric field $E_\parallel$** iterated via secant root-finding to enforce exact zero parallel current $J_\parallel = 0$ ($|J_{\rm res}| < 10^{-5}$ in normalized units), self-consistently generating the sunward core drift $v_{dc}/v_{{\rm th},e}$ balancing the outward suprathermal flux.
3. **Prescribed Liouville magnetic-moment-conserving coronal strahl inflow** at the escaping energy boundary $x_{\rm esc} = \sqrt{\phi_{\rm amb}}$ ($\phi_{\rm amb} \equiv e\Phi/T_e$), parameterized by $T_{\rm cor}/T_e = 5.0$, magnetic focusing ratio $R_B = 12.0$, amplitude $A_s = 42.0$, coronal optical-depth scale $Kn_{\rm cor} = 0.50$, and background temperature profile $\gamma_T \equiv -d\ln T_e/d\ln r = 2/3$ ($n_e \propto B \propto r^{-2}$). The inflow is strictly monotone decreasing in both $x_\parallel$ and $x_\perp$ (eliminating artificial bump-on-tail modes) and is optical-depth attenuated as $\exp(-Kn_{\rm cor}/Kn_T)$ to recover exact Spitzer–Härm conduction at $Kn_T \ll 1$.
4. **Cold-plasma weak-growth linear kinetic whistler dispersion** (Kennel 1966; Stix 1992; Verscharen et al. 2019, 2022) evaluated directly on the numerical 2D distribution $f_e(x, \mu)$ on a converged `(32 × 10)` wave grid ($\omega/|\Omega_e| \in [0.005, 0.55]$, $\theta_k \in \{0^\circ, 30^\circ, 50^\circ, 62^\circ, 70^\circ, 74^\circ, 76.5^\circ, 78.5^\circ, 80.5^\circ, 82.5^\circ\}$, verified to `0.32%` vs `(60 × 29)`) subject to $k\rho_e \le 2.5$ and restricting to genuine cyclotron-resonant electromagnetic modes ($m = -1$ oblique fan or $m = +1$ normal cyclotron parallel WHFI; excluding pure $m = 0$ electrostatic Landau bumps).
5. **Two explicit quasilinear (QL) marginal-stability wave-diffusion closures** activated *only* when $\gamma_{\max}[f_e; \beta_{e\parallel}] > \gamma_{\rm thresh} = 10^{-4}|\Omega_e|$, using high-resolution root tracking (exact bisection of the primary oblique-fan crossing $\gamma_{\rm fan}(D_w) = \gamma_{\rm thresh}$ combined with a dense local valley scan, golden-section minimum refinement, and upper-branch bisection so no narrow stable interval is stepped over):
   - **Model I (`fan_local_only`):** pitch-angle diffusion strictly localized to the linearly unstable $m = -1$ fan-resonance strips $x_\parallel = x_{{\rm res,fan}} \pm 0.55$.
   - **Model II (`broadband_cascade`, parameterized cross-$90^\circ$ closure):** fan-triggered broadband + cross-$90^\circ$ strahl-to-halo isotropization acting over $x \ge x_{r,\min}(\beta_{e\parallel}) = \mathrm{clip}(3.2/\sqrt{\beta_{e\parallel}}, 1.35, 3.0)$ (phenomenologically representing cross-$90^\circ$ strahl scattering; Micera et al. 2020; Colomban et al. 2024). High-resolution sweeps over $D_w$ reveal a **two-root fold structure** across $\beta_{\rm crit} < \beta_{e\parallel} \le \beta_{\rm merge}$ (at $Kn_T = 2.0, \phi_{\rm amb} = 5.0$, $\beta_{\rm crit} = 1.57$ and $\beta_{\rm merge} = 4.500$, bracket `[4.500, 4.501]`): **Root 1 ($D_1$, the primary reported state)** is the **first marginally stable state reached as $D_w$ grows from zero**, where the primary oblique $m = -1$ fan drops below $\gamma_{\rm thresh}$ before the secondary parallel $m = +1$ WHFI activates, opening a linearly stable interval $[D_1, D_{1b}]$ where $\gamma_{\max}(D_w) \le \gamma_{\rm thresh}$. Only above $D_{1b}$ does cross-$90^\circ$ halo isotropization transiently excite a secondary parallel $m = +1$ WHFI island that stabilizes at an upper **Root 2 ($D_2$)** branch. Time-dependent 2D FP + QL wave-amplitude evolution (Section 2.4) — including single-mode evolution from $D_0 \ll 1$, a gradual radial-expansion ramp $\beta(\tilde{t})$, and a two-mode separate-amplitude $(D_{\rm fan}(t), D_{\rm par}(t))$ calculation — confirms that the system arrests at **Root 1** across $\beta_{e\parallel} \le \beta_{\rm merge}$ and jumps to the deeply regulated high-$D_w$ branch ($D_1 = D_2$) only once the intervening stable valley closes at $\beta_{e\parallel} > \beta_{\rm merge}$. Accordingly, **Root 1** is adopted as the primary self-consistent state throughout this study, with the upper Root 2 branch reported separately for reference.

### 1.2 Summary of Four Quantitative Findings

1. **Cross-$90^\circ$ Scattering Bottleneck, Two-Root Fold Bifurcation & Time-Dependent Selection (`Model I` vs `Model II` Root 1):** At $(Kn_T = 2.0, \phi_{\rm amb} = 5.0)$, pure localized $m = -1$ oblique fan diffusion (`Model I`) cannot scatter strahl electrons across $90^\circ$ ($\mu = 0$) and removes only **$f_{\rm wave} \equiv 1 - q_{\rm sat}/q_{\rm coul} = 0.04\%\text{--}8.2\%$** of $q_{\parallel e}$ across $\beta_{e\parallel} \in [1.60, 8.00]$ ($q_{\parallel e}/q_0 = 0.4002 \to 0.3675$ vs $q_{\rm coul}/q_0 = 0.4003$; $0.9\%\text{--}8.2\%$ over $\beta_{e\parallel} \in [2.0, 8.0]$). In `Model II`, the physically reached **first marginally stable state (Root 1)** exhibits two distinct regimes separated by the exact band-merger threshold **$\beta_{\rm merge} = 4.500$** (bracket `[4.500, 4.501]`):
   - **Pre-merger primary-fan branch ($\beta_{\rm crit} = 1.57 < \beta_{e\parallel} \le 4.500$):** Root 1 removes only **$0.04\%\text{--}16.0\%$** of $q_{\parallel e}$ ($q_{\parallel e}/q_0 = 0.4002 \to 0.3363$, $D_1 = 0.09 \to 6.39$, $v_{dc}/v_{\rm th} = -0.1074 \to -0.0990$, $8\,T_e$ strahl FWHM $= 26.1^\circ \to 40.3^\circ$), separated from the secondary parallel $m = +1$ WHFI island by a linearly stable interval $[D_1, D_{1b}]$ (including $[5.25, 6.25]$ at $\beta_{e\parallel} = 4.0$, where $q_{\parallel e}/q_0 = 0.3478$, $f_{\rm wave} = 13.1\%$, robust under both `(60 × 29)` wave-grid refinement and $x_{\max} = 8.0$ domain extension).
   - **Post-merger high-$\beta$ branch ($\beta_{e\parallel} > 4.500$):** Primary oblique-fan and secondary parallel-WHFI unstable bands overlap with no intervening stable valley ($D_1 = D_2$), so Root 1 jumps discontinuously to strong regulation: **$82.0\%\text{--}87.5\%$** heat-flux reduction for $\beta_{e\parallel} \in [5.0, 8.0]$ ($q_{\parallel e}/q_0 = 0.0723 \to 0.0502$, $D_1 = D_2 = 148.6 \to 230.0$, $v_{dc}/v_{\rm th} = -0.0197 \to -0.0134$, FWHM $= 55.6^\circ \to 56.0^\circ$), obeying **$q_{\parallel e}/q_0 = 0.2535\,\beta_{e\parallel}^{-0.779}$** ($\log R^2 = 0.9999$ over $\beta_{e\parallel} \in [5.0, 8.0]$). Coupled time-dependent 2D FP + QL simulations at $R_\Omega = |\Omega_e|/\nu_0 = 5000$ confirm that single-mode trajectories from $D_0 = 10^{-3}$ arrest at Root 1 for $\beta_{e\parallel} = 1.6, 2.0, 3.0$, a gradual radial-expansion ramp $\beta(\tilde{t}) = 1.4 + 0.5\,\tilde{t}$ tracks Root 1 smoothly through $\beta = 4.4$ before jumping past $\beta_{\rm merge} = 4.500$, and a two-mode calculation evolving $D_{\rm fan}(t)$ and $D_{\rm par}(t)$ separately under $\gamma_{\rm fan}$ and $\gamma_{\rm par}$ settles cleanly at Root 1 even from an abrupt quench at $\beta_{e\parallel} = 4.0$ ($D_{\rm fan} = 5.252, D_{\rm par} = 0.000, q/q_0 = 0.3477$) while genuinely igniting $D_{\rm par} = 147.88$ ($q/q_0 = 0.0725$) at $\beta_{e\parallel} = 5.0$.
2. **Dimensionless 4-Regime Phase Diagram & Exact Onset Boundary $\beta_{\rm crit}(Kn_T, \phi_{\rm amb})$:** Across $(Kn_T, \beta_{e\parallel}, \phi_{\rm amb})$ on the converged `(32 × 10)` wave grid:
   - **Regime I (Collisional Spitzer–Härm, $Kn_T < 0.30, f_{\rm wave} < 5\%$):** 18 of 72 grid points; Coulomb collisions suppress oblique whistlers up to $\beta_{\rm crit} = 7.57, 10.12, 17.65$ at $Kn_T = 0.15$ for $\phi_{\rm amb} = 3.5, 5.0, 6.5$.
   - **Regime II (Ambipolar-Dominated, $Kn_T \ge 0.30, f_{\rm wave} < 5\%$):** 38 of 72 points at $\phi_{\rm amb} = 5.0$ (31 linearly stable below $\beta_{\rm crit}$, plus 7 linearly unstable points with weak `< 5%` primary-fan quench: $f_{\rm wave} = 0.5\%\text{--}4.3\%$); $\beta_{\rm crit}(Kn_T, \phi_{\rm amb})$ reaches a minimum of $1.60, 1.57, 1.51$ near $Kn_T \sim 1\text{--}2$ for $\phi_{\rm amb} = 3.5, 5.0, 6.5$.
   - **Regime III (Mixed Coulomb–Whistler Crossover, $5\% \le f_{\rm wave} < 50\%$):** 8 of 72 points ($f_{\rm wave} = 6.6\%\text{--}16.9\%$), spanning the pre-merger primary-fan branch up to $\beta_{\rm merge}(Kn_T)$ (including $Kn_T = 0.30, \beta = 8.0$ and $Kn_T = 4.0\text{--}8.0, \beta = 5.5$).
   - **Regime IV (Whistler-Regulated Merged Band, $f_{\rm wave} \ge 50\%$):** 8 of 72 high-$\beta$ merged points ($Kn_T \in [0.60, 2.00]$ at $\beta = 5.5, 8.0$ and $Kn_T \in [4.0, 8.0]$ at $\beta = 8.0$, with $f_{\rm wave} = 83.2\%\text{--}89.7\%$, $q_{\parallel e}/q_0 = 0.0401\text{--}0.0673$). Because Root 1 has a discontinuous fold jump at $\beta_{\rm merge}(Kn_T)$, a single smooth 5-parameter algebraic crossover formula degrades across all 72 points ($R^2 = 0.7898$, median relative error $26.4\%$, hitting optimization bounds; the smooth $0.3197\,\beta_{e\parallel}^{-0.907}$ ceiling belongs strictly to the upper Root 2 branch, which is inaccessible from $D_w = 0$ below $\beta_{\rm merge}$).
3. **2×2 Factorial Explanation of the Cattell et al. (2022) $\sim 28\,R_\odot$ Whistler Onset Transition:** Because linear whistler onset $\beta_{\rm crit}(Kn_T(r), \phi_{\rm amb}(r))$ is evaluated at $D_w = 0$, the onset-occurrence ablation against all **$N = 46,457$** live 1-min PSP E4+E6+E7 samples ($r = 20.35\text{--}54.60\,R_\odot$) and **$N = 25,768$** Wind 1 AU samples is completely unaffected by the Root 1 vs Root 2 selection and yields a **14.6× jump** in the whistler-unstable occurrence fraction $P(\beta_{e\parallel} \ge \beta_{\rm crit})$ across $28\,R_\odot$: from **$1.0\%$** at $21.3\,R_\odot$ ($20\text{--}24\,R_\odot$) to **$9.6\%$** at $26.4\,R_\odot$, **$14.0\%$** at $30.5\,R_\odot$, **$16.4\%$** at $37.9\,R_\odot$, **$16.1\%$** at $47.0\,R_\odot$, and **$20.4\%$** at $215\,R_\odot$ (small-$N = 1,155$, $Kn_T = 0.39$ bin at $52.9\,R_\odot$: $5.7\%$). The 2×2 factorial ablation isolates the two onset mechanisms:
   - **Low-$\beta_{e\parallel}(r)$ resonance shift alone** (holding $\phi_{\rm amb} = 4.5$ fixed) yields $P = 1.0\% \to 10.3\% \to 15.8\% \to 17.3\%$, driving **$\sim 90\%$** of the suppression inside $28\,R_\odot$.
   - **Elevated near-Sun ambipolar potential $\phi_{\rm amb}(r)$ alone** (holding the empirical 1 AU Wind $\beta_{e\parallel}$ distribution fixed while raising $\phi_{\rm amb}: 4.5 \to 7.15$) reduces unstable occurrence from $20.4\%$ to $15.4\%$ (**$24.3\%$ relative suppression**), elevating $\beta_{\rm crit}$ from $1.64 \to 1.83$ and reducing pure-Coulomb $q/q_0$ from $0.383 \to 0.300$.
   - *Revised 90th-percentile heat-flux suppression on Root 1:* Because $\beta_{p90} = 2.22\text{--}2.85$ at $30.5\text{--}47.0\,R_\odot$ and $215\,R_\odot$ lies above $\beta_{\rm crit}$ but well below $\beta_{\rm merge}$, `Model II` Root 1 predicts only weak 90th-percentile heat-flux suppression immediately outside $28\,R_\odot$ (`0.0%` at $21.3, 26.4\,R_\odot$ $\to$ **`0.6%–1.9%`** at $30.5\text{--}47.0\,R_\odot$, and **`2.2%`** at $215\,R_\odot$; strong `56%–77%` suppression at $\beta_{p90}$ occurs only on the upper Root 2 branch).
4. **Quantitative Validation & Honest Discrepancy Boundaries Against Live NASA Wind + PSP Data:**
   - Against single-instrument **Wind 1 AU** (`WI_ELM2_3DP`, $N = 25,768$, anti-sunward outward $q_\parallel$ fraction `76.7%`; inter-instrument `WI_H5_SWE` velocity differences explicitly excluded due to `~95–207 km/s` cross-instrument calibration offsets), in the high-$Kn_T$ ($> 0.5$) $\beta_{e\parallel}$ comparison, **Model II Root 1** matches the observed 90th-percentile heat-flux ceiling only at the highest merged bin $\beta_{\rm med} = 7.37$ (`0.0524` vs observed `0.0531`, **`-1.3%`**, $f_{\rm wave} = 87.2\%$). At $\beta_{\rm med} = 2.34$ and $4.31$, Root 1 sits on the pre-merger primary-fan branch ($q_{\parallel e}/q_0 = 0.3967$ and $0.3380$, $f_{\rm wave} = 3.3\%$ and $15.8\%$), substantially overshooting Wind `p90` (`0.1485` and `0.0947`, `+167.1%` and `+257.0%`). Across all 8 $\beta_{e\parallel}$ bins, Root 1 improves log-space goodness of fit over Coulomb-only from $R^2_{\log} = -1.584$ to **$R^2_{\log}(\text{Root 1}) = -0.078$** (median relative error **`47.4%`**), directly showing that arresting at Root 1 leaves a major intermediate-$\beta$ regulation deficit across $\beta_{e\parallel} \in [0.6, 4.5]$ (whereas the upper Root 2 branch alone would yield $R^2_{\log} = +0.741$, median error `14.1%`).
   - Across Wind $Kn_T$ bins (with slow-wind Parker-spiral effective scale $Kn_{\rm eff} = 0.35\,Kn_T$), all 7 median points have $\beta_{\rm med} < \beta_{\rm crit}$ on the spiral scale, so correlation remains **$r = 0.992$** and collisional bins match within $8.0\%\text{--}14.1\%$ ($0.0173$ vs $0.0160$ at $Kn_T = 0.17$; $0.0275$ vs $0.0320$ at $Kn_T = 0.27$), while upper bins ($\beta_{\rm med} \in [0.69, 1.13]$) overshoot medians by $\sim 2\times$ (median relative error `102.2%`; on the unscaled radial-$Kn_T$ column, the $Kn_T = 0.27, \beta = 2.56$ bin moves from `0.0582` on Root 2 to `0.2202` on Root 1).
   - Against **solar-wind-frame Galilean-transformed PSP SPAN-E L3 PAD** snapshots ($N = 4,074$ matched scans across 7 windows, $20.35\text{--}48.99\,R_\odot$), all 7 windows have $\beta_{\rm med} \le 1.174 < \beta_{\rm crit}$ (whistler-inactive), so all model predictions are unchanged: observed $q/q_0$ jumps $4\text{--}10\times$ across $28\,R_\odot$ ($0.0290, 0.0124$ at $20.4, 24.6\,R_\odot \to 0.0635$ at $27.9\,R_\odot \to 0.1159, 0.1012, 0.1021, 0.1314$ at $29.3\text{--}48.6\,R_\odot$); our model matches Galilean-corrected core drift $v_{dc}/v_{{\rm th},c}$ within **$2.3\%\text{--}4.7\%$** outside $28\,R_\odot$ (`E6_29Rs`: $-0.0336$ vs $-0.0344$; `E6_36Rs`: $-0.0642$ vs $-0.0613$; `E6_48Rs`: $-0.0630$ vs $-0.0647$), while overshooting observed $q/q_0$ inside $25\,R_\odot$ ($0.271\text{--}0.371$ vs $0.012\text{--}0.029$) and underestimating near-Sun strahl FWHM ($26^\circ\text{--}27^\circ$ vs $47^\circ\text{--}71^\circ$).

---

## 2. Kinetic Model Formulation, Two-Root Structure & Verification (Stage 1)

### 2.1 Governing 2D $(x, \mu)$ Kinetic Equation
Working in normalized speed $x \equiv v/v_{{\rm th},e}$ ($v_{{\rm th},e} = \sqrt{2 k_B T_e/m_e}$), pitch-angle cosine $\mu \equiv v_\parallel/v \in [-1, 1]$, and temperature-gradient Knudsen number
$$Kn_T \equiv \frac{\lambda_{\rm mfp}}{L_T} = \frac{v_{{\rm th},e}\tau_e}{r/\gamma_T}, \qquad Kn_0 \equiv \frac{4}{3\sqrt{\pi}} Kn_T, \qquad \tau_e = \frac{3\sqrt{m_e}(k_B T_e)^{3/2}}{4\sqrt{2\pi}\, n_e e^4 \ln\Lambda},$$
the steady gyrotropic electron distribution $f(x, \mu)$ along a radially expanding flux tube ($B \propto r^{-2}$, $n_e \propto r^{-2}$, $T_e \propto r^{-\gamma_T}$ with $\gamma_T = 2/3$, so $L_T/L_B = L_T/L_n = 2/\gamma_T = 3$) solves:
$$C_{ee}[f, f_M] + C_{ee}^{(l=1)}[f_M, f] + C_{ei}[f] + \frac{\partial}{\partial \mu}\!\left[(1-\mu^2)\big(\nu_\perp(x) + D_w(x,\mu)\big)\frac{\partial f}{\partial \mu} - V_\mu(x,\mu) f\right] - \mathcal{L}_{E,x}(E_\parallel)[f] - \nu_{\rm rad}(x,\mu) f + S_{\rm rad}(x,\mu) = 0.$$
Here:
- The Coulomb test-particle operator uses $D_x(x) = x\,G(x)$, $V_x(x) = -2x\,D_x(x)$, and $\nu_\perp(x) = [\mathrm{erf}(x) - G(x) + Z_{\rm eff}]/(2x^3)$ with Chandrasekhar function $G(x) = [\mathrm{erf}(x) - (2/\sqrt{\pi})x e^{-x^2}]/(2x^2)$, paired with the exact $l=1$ momentum-conserving field-particle operator $C_{ee}^{(l=1)}[f_M, f] = \mu\,\mathcal{M}_{\rm field}[f_1](x)$ (`build_coulomb_1d_field_matrix` in [coulomb_whistler_fp.py](file://coulomb_whistler_fp.py)).
- Magnetic mirroring and parallel electric pitch-angle advection are combined into a single exponentially fitted Scharfetter–Gummel pitch-angle flux velocity
  $$V_\mu(x, \mu_f) = \frac{1}{2} Kn_0 (1 - \mu_f^2)\left(\frac{L_T}{L_B} x - \frac{E_{\rm tot}}{x}\right), \qquad E_{\rm tot} = 1 + \frac{L_T}{L_n} + \delta E,$$
  eliminating first-order upwind mirroring diffusion while strictly preserving positivity, with $\delta E$ solved by secant iteration to enforce $J_\parallel = 0$ ($|J_{\rm res}| \le 1.2\times 10^{-9}$ at $\beta = 4.0$ convergence points, and $< 10^{-5}$ everywhere).
- Radial flux-tube exchange smoothly separates trapped ($x < x_{\rm esc} = \sqrt{\phi_{\rm amb}}$) and escaping ($x > x_{\rm esc}$) electrons via $w_{\rm esc}(x) = \frac{1}{2}[1 + \tanh((x - x_{\rm esc})/0.30)]$: trapped core electrons exchange with local hot/cold Maxwellian reservoirs at $\Delta r/r = 0.08$ ($h_{\rm trap} = (\Delta r/r)\gamma_T$); outward escaping electrons ($\mu \ge 0$) receive optical-depth-attenuated ($\tau_{\rm att} = e^{-Kn_{\rm cor}/Kn_T}$) Liouville magnetic-moment-conserving coronal inflow $f_{\rm cor}(x,\mu) \propto A_s e^{-\phi_{\rm amb}/T_{\rm cor}} T_{\rm cor}^{-3/2}\exp\!\big[-(x^2\mu^2 + R_B x^2(1-\mu^2))/T_{\rm cor}\big]$ averaged with 4-point Gauss–Legendre quadrature over each $\mu$-cell; sunward escaping electrons ($\mu < 0$) experience exospheric loss ($\propto (1-\tau_{\rm att}) f_{\rm cold}$).

### 2.2 Limiting-Case Verification: Exact 2D Spitzer–Härm ($Z=1$) and Kennel–Petschek (1966)
Both core operators are verified against exact analytical limits ([stage1_fp_verification.json](file://stage1_fp_verification.json)):

**Table 1a: Exact 2D $(N_x, N_\mu)$ Spitzer–Härm ($Z=1$, $Kn_T = 10^{-3}$) Convergence (`solve_local_spitzer_harm_2d`)**

| Grid $(N_x, N_\mu)$ | $\kappa_{\rm SH}$ | Rel. Err. vs Exact SH (`3.203`) | Rel. Err. vs Braginskii (`3.1616`) | $\alpha_{\rm SH}$ (Exact `0.703`) | $q_{\parallel e}/q_0$ | $|J_{\rm res}|$ |
|---:|---:|---:|---:|---:|---:|---:|
| `(40, 32)` | `3.24890` | `1.433%` | `2.76%` | `0.70400` | `0.0010830` | `0.0` |
| `(60, 48)` | `3.22346` | `0.639%` | `1.96%` | `0.70340` | `0.0010745` | `0.0` |
| `(80, 64)` | `3.21454` | `0.360%` | `1.67%` | `0.70317` | `0.0010715` | `0.0` |
| `(120, 96)` | `3.20817` | `0.162%` | `1.47%` | `0.70301` | `0.0010694` | `0.0` |
| **`(160, 128)`** | **`3.20594`** | **`0.092%`** | **`1.40%`** | **`0.70295`** (`0.007%`) | **`0.0010686`** | **`0.0`** |

In the full nonlinear solver `solve_2d_fp` at $\phi_{\rm amb} = 100$ on `(80, 64)`, small-$Kn_T$ conduction yields $\kappa_{\rm eff} = 3.1319$ ($q/q_0 = 0.0010440$) at $Kn_T = 10^{-3}$ (within `0.94%` of Braginskii `3.1616` and `2.2%` of exact SH `3.203`), smoothly decreasing via finite-$\Delta r$ kinetic delocalization to $\kappa_{\rm eff} = 2.5151$ at $Kn_T = 5\times 10^{-3}$ and $2.0710$ at $Kn_T = 10^{-2}$.

**Table 1b: Exact Kennel & Petschek (1966) Parallel Bi-Maxwellian Whistler Threshold ($\tilde{\omega}_{\rm crit} = A/(A+1)$, $\beta_{e\parallel} = 1.0$, Grid `(120, 96)`)**

| Anisotropy $A = T_\perp/T_\parallel - 1$ | Exact $\tilde{\omega}_{\rm crit} = A/(A+1)$ | Numerical $\tilde{\omega}_{\rm crit}$ | Rel. Error | Peak $\gamma_{\max}/|\Omega_e|$ |
|---:|---:|---:|---:|---:|
| `0.25` | `0.20000` | `0.19871` | `0.64%` | `3.415e-3` |
| `0.50` | `0.33333` | `0.33263` | `0.21%` | `4.064e-2` |
| `1.00` | `0.50000` | `0.49947` | `0.11%` | `1.704e-1` |

### 2.3 Cross-$90^\circ$ Bottleneck, High-Resolution Valley Detection & Two-Root Fold Bifurcation (`Model I` vs `Model II`)
With $D_w = 0$ ($\phi_{\rm amb} = 5.0$, production grid `(80, 96)`), pure Coulomb + ambipolar transport transitions monotonically from collisional conduction ($Kn_T = 0.05$: $q/q_0 = 0.0161$, $v_{dc} = -0.0070$, $\mathrm{FWHM} = 144.0^\circ$, $\gamma_{\rm fan}(\beta=2) = -9.79\times 10^{-5}$) through $Kn_T = 0.30$ ($q/q_0 = 0.2425$, $v_{dc} = -0.0520$, $\mathrm{FWHM} = 27.9^\circ$) to the collisionless ambipolar peak at $Kn_T = 1.0\text{--}2.0$ ($q/q_0 = 0.4175\text{--}0.4003$, $v_{dc} = -0.1064\text{--}-0.1074$, $\mathrm{FWHM} = 25.8^\circ\text{--}25.3^\circ$, $\gamma_{\rm fan}(\beta=2) = +3.38\times 10^{-3}\text{--}+3.79\times 10^{-3}$).

To resolve arbitrarily narrow stable intervals between the primary oblique $m = -1$ fan quench and the secondary parallel $m = +1$ WHFI onset in `Model II`, `solve_self_consistent_coulomb_whistler` first bisects $\gamma_{\rm fan}(D_w) = \gamma_{\rm thresh}$ to `< 0.05%` relative precision in $D_w$ (yielding $D_{\rm fan}$), then performs a fine local scan around $D_{\rm fan}$ (`[0.98, ..., 1.38] * D_fan`) with golden-section minimum refinement if $\gamma_{\max}(D_{\rm fan}) > \gamma_{\rm thresh}$, and finally bisects the valley entry $D_1$, valley exit $D_{1b}$, and upper global marginal-stability boundary $D_2$. Because $\gamma_{\rm fan}(D_w)$ decreases monotonically from $D_w = 0$, no stable state can exist below $D_{\rm fan}$, and every intervening stable valley $[D_1, D_{1b}]$ is guaranteed to be resolved. At $Kn_T = 2.0, \phi_{\rm amb} = 5.0, \gamma_{\rm thresh} = 10^{-4}|\Omega_e|$, bisection pinpoints the exact band-merger threshold at **$\beta_{\rm merge} = 4.500$** (bracket `[4.500, 4.501]`): **contrary to a coarse fixed-probe scan that steps over $D \in [5.25, 6.25]$ at $\beta_{e\parallel} = 4.0$, the two roots have NOT merged at $\beta_{e\parallel} = 4.0$** (nor even at $\beta_{e\parallel} = 4.50$, where a narrow valley still remains at $D = 6.39$ with $\gamma_{\min} = 9.997\times 10^{-5}|\Omega_e|$). Across $\gamma_{\rm thresh} \in \{10^{-5}, 10^{-4}, 10^{-3}\}|\Omega_e|$ at $Kn_T = 2.0, \phi_{\rm amb} = 5.0$, $\beta_{\rm merge}$ shifts monotonically as **`4.001`**, **`4.500`**, and **`7.368`**.

**Table 2: Cross-$90^\circ$ Bottleneck & Exact Two-Root Structure — `Model I` (Localized $m=-1$ Fan) vs `Model II` Root 1 (Primary First Stable State) & Root 2 (Secondary Upper Branch) at $Kn_T = 2.0, \phi_{\rm amb} = 5.0$, Grid `(80, 96)`** (`q_coul = 0.4003`, `v_dc_coul = -0.1074`, `FWHM_coul = 25.3°`)

| $\beta_{e\parallel}$ | $\gamma_{{\rm fan},0}/|\Omega_e|$ | `Model I` $q_{\rm sat}/q_0$ ($f_{\rm wave}$) | Stable Valley $[D_1, D_{1b}]$ | **`M2 Root 1` (Primary)** $q_{\rm sat}/q_0$ ($f_{\rm wave}$) | `M2 Root 1` $v_{dc}/v_{\rm th}$ | `M2 Root 1` FWHM | Secondary $m=+1$ Peak $\gamma_{\rm par}$ | `M2 Root 2` (Upper Ref.) $q/q_0$ ($f_{\rm wave}$; $D_2$) |
|---:|---:|---:|:---:|---:|---:|---:|---:|---:|
| `0.10–1.20` | `< 0` | `0.4003` (`0.0%`) | Stable at `0` | `0.4003` (`0.0%`) | `-0.1074` | `25.3°` | `0` | `0.4003` (`0.0%`; `0.0`) |
| `1.60` | `+3.42e-4` | `0.4002` (`0.0%`) | `[0.09, 6.19]` | **`0.4002` (`0.0%`)** | `-0.1074` | `26.1°` | `+1.04e-3` | `0.2109` (`47.3%`; `37.26`) |
| `2.00` | `+3.79e-3` | `0.3966` (`0.9%`) | `[1.09, 6.09]` | **`0.3961` (`1.1%`)** | `-0.1076` | `32.4°` | `+1.43e-3` | `0.1776` (`55.6%`; `42.94`) |
| `3.00` | `+1.28e-2` | `0.3881` (`3.0%`) | `[3.50, 6.06]` | **`0.3683` (`8.0%`)** | `-0.1057` | `37.2°` | `+2.18e-3` | `0.1116` (`72.1%`; `81.54`) |
| `4.00` | `+2.15e-2` | `0.3813` (`4.7%`) | **`[5.25, 6.25]`** | **`0.3478` (`13.1%`)** | `-0.1018` | `39.3°` | `+2.78e-3` | `0.0857` (`78.6%`; `118.55`) |
| `4.50` | `+2.66e-2` | `0.3788` (`5.4%`) | `[6.39, 6.39]` | **`0.3363` (`16.0%`)** | `-0.0990` | `40.3°` | `+3.01e-3` | `0.0783` (`80.4%`; `134.13`) |
| `5.00` | `+3.02e-2` | `0.3761` (`6.1%`) | Merged (`D_1=D_2`) | **`0.0723` (`82.0%`)** | `-0.0197` | `55.6°` | `+3.14e-3` | `0.0723` (`82.0%`; `148.57`) |
| `8.00` | `+5.23e-2` | `0.3675` (`8.2%`) | Merged (`D_1=D_2`) | **`0.0502` (`87.5%`)** | `-0.0134` | `56.0°` | `+4.89e-3` | `0.0502` (`87.5%`; `229.96`) |

*Physical interpretation of the fold bifurcation:* Under broadband cross-$90^\circ$ diffusion (`Model II`), weak-to-moderate scattering ($D_1 = 0.09\text{--}6.39$) stabilizes the primary oblique $m = -1$ fan (`Root 1`) across $\beta_{e\parallel} \in [1.60, 4.50]$, reducing $q_{\parallel e}/q_0$ by only `0.04%–16.0%` while the secondary parallel $m = +1$ WHFI remains below threshold across $[D_1, D_{1b}]$. Above $\beta_{\rm merge} = 4.500$, the primary oblique-fan and secondary parallel-WHFI unstable bands merge continuously with no intervening stable valley ($\gamma_{\min} = 2.71\times 10^{-4}|\Omega_e| > 10^{-4}|\Omega_e|$ at $\beta = 5.0$), so the first marginally stable state jumps directly to $D_1 = D_2 = 148.6\text{--}230.0$ (`82.0%–87.5%` heat-flux reduction).

### 2.4 Time-Dependent 2D Fokker–Planck + Quasilinear Verification of Root Selection
To test directly whether time-dependent quasilinear dynamics gets past Root 1 to Root 2 or arrests at Root 1, we integrate both (i) the single-amplitude coupled system (`run_time_dependent_ql`, Test 7 in [coulomb_whistler_fp.py](file://coulomb_whistler_fp.py))
$$\frac{\partial f}{\partial \tilde{t}} = -A\big(D(\tilde{t}), \delta E(\tilde{t})\big)\,f + M_{\rm field}[f_1] + S_{\rm rad}, \qquad J_\parallel(\tilde{t}) = 0, \qquad \frac{d D}{d\tilde{t}} = 2\,R_\Omega\big(\gamma_{\max}[f(\tilde{t}); \beta(\tilde{t})] - \gamma_{\rm thresh}\big)\,D(\tilde{t}),$$
and (ii) a **two-mode separate-amplitude system** (`run_two_mode_td_ql`) where oblique-fan energy $D_{\rm fan}(\tilde{t})$ and parallel-WHFI energy $D_{\rm par}(\tilde{t})$ evolve independently under their own linear growth rates $\gamma_{\rm fan} - \gamma_{\rm thresh}$ and $\gamma_{\rm par} - \gamma_{\rm thresh}$ (with $D_{\rm eff} = D_{\rm fan} + D_{\rm par}$), on the production `(80, 96)` grid at $Kn_T = 2.0, \phi_{\rm amb} = 5.0, R_\Omega = |\Omega_e|/\nu_0 = 5000, \gamma_{\rm thresh} = 10^{-4}|\Omega_e|$, and $D(0) = 10^{-3}$.

**Table 2b: Time-Dependent 2D FP + QL Evolution on `(80, 96)` ($Kn_T = 2.0, \phi_{\rm amb} = 5.0, R_\Omega = 5000, D_0 = 10^{-3}$)**

| Experiment | $\beta_{e\parallel}$ | $D_{\rm peak}$ / Modes | Final / Instantaneous $D$ | Final / Instantaneous $q_{\parallel e}/q_0$ | $\gamma_{\max}/|\Omega_e|$ | Steady Root Reached |
|---|---:|---:|---:|---:|---:|---|
| Single-mode fixed $\beta$ | `1.60` | `D_pk = 0.092` | `0.092` | `0.4003` | `+1.02e-4` | **Root 1** (`D_1 = 0.093`) |
| Single-mode fixed $\beta$ | `2.00` | `D_pk = 1.56` | `1.090` | `0.3962` | `+1.00e-4` | **Root 1** (`D_1 = 1.090`) |
| Single-mode fixed $\beta$ | `3.00` | `D_pk = 6.31` | `3.499` | `0.3682` | `+1.00e-4` | **Root 1** (`D_1 = 3.500`) |
| Single-mode abrupt quench | `4.00` | `D_pk = 118.55` | `118.55` | `0.0858` | `+1.00e-4` | Single-scalar overshoot $\to$ Root 2 |
| Single-mode merged | `5.00` | `D_pk = 148.53` | `148.53` | `0.0723` | `+1.00e-4` | **Unique merged root** (`D_1=D_2=148.6`) |
| **Radial ramp $\beta(\tilde{t}) = 1.4 + 0.5\tilde{t}$** | `2.00` | — | `1.050` | `0.3967` | `+1.30e-4` | **Tracks Root 1** |
| **Radial ramp $\beta(\tilde{t}) = 1.4 + 0.5\tilde{t}$** | `2.99` | — | `3.493` | `0.3700` | `+1.33e-4` | **Tracks Root 1** |
| **Radial ramp $\beta(\tilde{t}) = 1.4 + 0.5\tilde{t}$** | `4.01` | — | `5.432` | `0.3476` | `+6.75e-5` | **Tracks Root 1** (inside valley) |
| **Radial ramp $\beta(\tilde{t}) = 1.4 + 0.5\tilde{t}$** | `4.40` | — | `6.318` | `0.3386` | `+8.54e-5` | **Tracks Root 1** |
| **Radial ramp $\beta(\tilde{t}) = 1.4 + 0.5\tilde{t}$** | `4.61` | — | `6.773` | `0.3338` | `+1.46e-4` | Valley closes ($\gamma_{\rm par} > 10^{-4}$) |
| **Radial ramp $\beta(\tilde{t}) = 1.4 + 0.5\tilde{t}$** | `5.00` | — | `134.80` | `0.0781` | `+1.41e-4` | **Jumps to merged high-$D$ branch** |
| **Two-mode $(D_{\rm fan}, D_{\rm par})$** | `2.00` | `D_par = 0.000` | `D_fan = 1.089` | `0.3959` | `gf=+1.00e-4, gp=0` | **Root 1** ($D_{\rm par}$ dormant) |
| **Two-mode $(D_{\rm fan}, D_{\rm par})$** | `3.00` | `D_par = 0.000` | `D_fan = 3.500` | `0.3684` | `gf=+1.00e-4, gp=0` | **Root 1** ($D_{\rm par}$ dormant) |
| **Two-mode $(D_{\rm fan}, D_{\rm par})$** | `4.00` | `D_par = 0.000` | `D_fan = 5.252` | `0.3477` | `gf=+9.84e-5, gp=+5.38e-6` | **Root 1** (no quench overshoot!) |
| **Two-mode $(D_{\rm fan}, D_{\rm par})$** | `5.00` | `D_fan = 0.129` | `D_par = 147.88` | `0.0725` | `gf=-1.20e-4, gp=+1.01e-4` | **Genuine $D_{\rm par}$ ignition** |

*Dynamical conclusion:* Starting from $D_0 = 10^{-3}$ in the single-mode model at fixed $\beta_{e\parallel} = 1.6, 2.0, 3.0$, even substantial transient overshoot ($D_{\rm peak} = 6.31$ at $\beta = 3.0$) relaxes back to **Root 1** (`D = 0.092, 1.090, 3.499`, `q/q_0 = 0.4003, 0.3962, 0.3682`), and a radial-expansion ramp $\beta(\tilde{t})$ crossing $\beta_{\rm crit} = 1.57$ from below tracks **Root 1** smoothly across $\beta = 2.0, 3.0, 4.0, 4.4$ (`q/q_0 = 0.3967, 0.3700, 0.3476, 0.3386`), jumping to the high-$D$ branch only past $\beta_{\rm merge} = 4.500$. Crucially, the two-mode $(D_{\rm fan}, D_{\rm par})$ test shows that the single-mode abrupt-quench overshoot at $\beta = 4.0$ is purely an artifact of letting $\gamma_{\rm par}$ instantaneously inherit $D_{\rm fan}$: when $D_{\rm fan}$ and $D_{\rm par}$ evolve separately from $10^{-3}$, **$\beta = 2.0, 3.0$, and $4.0$ all settle cleanly at Root 1** (`D_fan = 1.089, 3.500, 5.252`, `D_par = 0.000`, `q/q_0 = 0.3959, 0.3684, 0.3477`), whereas at $\beta = 5.0$ ($> \beta_{\rm merge}$) the oblique fan genuinely ignites $D_{\rm par}$ from noise up to `147.88` (`q/q_0 = 0.0725`) while $D_{\rm fan}$ decays. This establishes **Root 1** as the physically selected steady state.

### 2.5 Active-Whistler 2D Grid Convergence up to `(160, 256)`, `gamma_thresh` Sensitivity & Wave-Grid Convergence
At the benchmark point $Kn_T = 2.0, \beta_{e\parallel} = 4.0, \phi_{\rm amb} = 5.0$ ([table_fp_convergence.csv](file://table_fp_convergence.csv)), the stable valley $[D_1, D_{1b}]$ persists cleanly across all 6 spatial/angular grids up to **`(160, 128)`** and **`(160, 256)`**:

**Table 3a: Coupled 2D $(N_x, N_\mu)$ Convergence up to `(160, 128)` & `(160, 256)` at $Kn_T = 2.0, \beta_{e\parallel} = 4.0, \phi_{\rm amb} = 5.0$ (`Model II` Root 1 Primary + Root 2 Ref.)**

| Grid $(N_x, N_\mu)$ | Wall Time | $q_{\rm coul}/q_0$ (Rel.) | Stable Valley $[D_1, D_{1b}]$ | **`R1` $q_{\rm sat}/q_0$ (Rel.)** | `R1` $f_{\rm wave}$ | `R1` $v_{dc}$ (${\rm coul}\to{\rm sat}$) | `R1` FWHM (${\rm coul}\to{\rm sat}$) | `R2` $q/q_0$ (Rel.; $D_2$) | $|J_{\rm res}|$ |
|---:|---:|---:|:---:|---:|---:|---:|---:|---:|---:|
| `(40, 32)` | `5.0 s` | `0.36023` (`13.55%`) | `[3.60, 7.64]` | `0.32920` (`8.21%`) | `8.6%` | `-0.09436 → -0.09805` | `40.8° → 48.1°` | `0.09669` (`13.58%`; `92.3`) | `8.42e-11` |
| `(60, 48)` | `6.0 s` | `0.38693` (`7.14%`) | `[4.62, 6.61]` | `0.34274` (`4.44%`) | `11.4%` | `-0.10319 → -0.09949` | `33.8° → 44.7°` | `0.08804` (`3.42%`; `111.4`) | `3.29e-10` |
| `(80, 64)` | `7.6 s` | `0.39969` (`4.08%`) | `[5.06, 6.24]` | `0.34905` (`2.68%`) | `12.7%` | `-0.10728 → -0.10205` | `29.8° → 42.3°` | `0.08591` (`0.92%`; `117.8`) | `4.66e-10` |
| `(120, 96)` | `12.6 s` | `0.41133` (`1.28%`) | `[5.36, 5.94]` | `0.35557` (`0.86%`) | `13.6%` | `-0.10916 → -0.10436` | `25.3° → 39.3°` | `0.08501` (`0.14%`; `121.8`) | `1.16e-09` |
| **`(160, 128)`** | **`25.1 s`** | **`0.41639` (`0.07%`)** | **`[5.46, 5.80]`** | **`0.35865` (`0.00%`)** | **`13.9%`** | **`-0.10986 → -0.10456`** | **`22.8° → 37.9°`** | **`0.08471` (`0.49%`; `123.2`)** | **`6.36e-10`** |
| **`(160, 256)`** | **`49.5 s`** | **`0.41669` (`0.00%`)** | **`[5.49, 5.82]`** | **`0.35864` (`0.00%`)** | **`13.9%`** | **`-0.10991 → -0.10457`** | **`19.0° → 35.8°`** | **`0.08513` (`0.00%`; `122.7`)** | **`6.38e-10`** |

*Convergence honesty note:* The Root 1 stable valley `[D_1, D_1b]` converges cleanly from `[3.60, 7.64]` to `[5.46, 5.80]` at `(160, 128)` and `[5.49, 5.82]` at `(160, 256)`, with `q_sat` (`0.35865` vs `0.35864`, `< 0.001%`) and `v_dc_sat` (`-0.10456` vs `-0.10457`) converged to `< 1%` already at `(120, 96)`. Because uniform $\mu$-grid spacing near $\mu = 1$ scales in pitch angle as $\Delta\alpha \approx \sqrt{2\Delta\mu}$, the narrow pure-Coulomb strahl width `FWHM_coul` continues narrowing mildly from `25.3°` at `(120, 96)` to `22.8°` at `(160, 128)` and `19.0°` at `(160, 256)` (while Root 1 `FWHM_sat` shifts `39.3° -> 35.8°`).

**Table 3b: Marginal-Stability Threshold $\gamma_{\rm thresh}$ Sensitivity at $\beta_{e\parallel} = 4.0$ (Pre-Merger) and $\beta_{e\parallel} = 5.0$ (Post-Merger at Fiducial Threshold) ($Kn_T = 2.0, \phi_{\rm amb} = 5.0$, Grid `(80, 96)`) & Wave-Grid Convergence**

| $\beta_{e\parallel}$ | $\gamma_{\rm thresh}/|\Omega_e|$ | Stable Valley $[D_1, D_{1b}]$ ($\gamma_{\min}$) | **`Root 1` (Primary)** $q_{\rm sat}/q_0$ ($f_{\rm wave}$) | `Root 1` $v_{dc}$ / FWHM | `Root 2` (Upper Ref.) $q/q_0$ ($f_{\rm wave}$; $D_2$) | Wave Grid ($N_\omega \times N_\theta$) | $\beta_{\rm crit}(Kn_T=2, \phi=5)$ | Rel. Err. vs `(60 × 29)` |
|---:|---:|:---:|---:|:---:|---:|:---:|---:|---:|
| `4.0` | `1e-5` | `[5.39, 5.40]` (`9.81e-6`)* | **`0.3464` (`13.5%`)** | `-0.1015` / `39.5°` | `0.0571` (`85.7%`; `195.7`) | `24 × 7` (coarse) | `1.6449` | `4.95%` |
| **`4.0`** | **`1e-4` (fid.)** | **`[5.25, 6.25]` (`1.08e-5`)** | **`0.3478` (`13.1%`)** | **`-0.1018` / `39.3°`** | `0.0857` (`78.6%`; `118.6`) | **`32 × 10` (prod.)** | **`1.5724`** | **`0.32%`** |
| `4.0` | `1e-3` | `[4.11, 9.22]` (`2.75e-5`) | **`0.3594` (`10.2%`)** | `-0.1041` / `37.5°` | `0.1550` (`61.3%`; `50.7`) | `60 × 29` (ref.) | `1.5673` | `0.00%` |
| `5.0` | `1e-5` | Merged (`3.29e-4`) | **`0.0465` (`88.4%`)** | `-0.0126` / `56.8°` | `0.0465` (`88.4%`; `251.6`) | — | — | — |
| **`5.0`** | **`1e-4` (fid.)** | **Merged (`2.71e-4`)** | **`0.0723` (`82.0%`)** | **`-0.0197` / `55.6°`** | `0.0723` (`82.0%`; `148.6`) | — | — | — |
| `5.0` | `1e-3` | `[5.77, 9.35]` (`2.70e-4`) | **`0.3414` (`14.7%`)** | `-0.0998` / `39.3°` | `0.1340` (`66.5%`; `64.0`) | — | — | — |

*\*Threshold-sensitivity & robustness notes:* At $\beta_{e\parallel} = 4.0$, on **Root 1**, varying $\gamma_{\rm thresh}$ over two orders of magnitude $[10^{-5}, 10^{-3}]|\Omega_e|$ shifts $q_{\rm sat}/q_0$ only mildly from **`0.3464` to `0.3594`** ($f_{\rm wave} = 13.5\% \to 10.2\%$), although at $\gamma_{\rm thresh} = 10^{-5}|\Omega_e|$ the stable valley narrows to `[5.39, 5.40]` ($\gamma_{\min} = 9.81\times 10^{-6}|\Omega_e|$, since $\beta_{\rm merge}(10^{-5}) = 4.001$); the previously quoted `0.057–0.155` range (`0.0571–0.1550`) applies specifically to the upper **Root 2** branch at $\beta_{e\parallel} = 4.0$. At $\beta_{e\parallel} = 5.0$, the bands are merged at $\gamma_{\rm thresh} = 10^{-5}$ and $10^{-4}|\Omega_e|$ (`q_sat/q_0 = 0.0465` and `0.0723`, `f_wave = 88.4%` and `82.0%`), whereas raising $\gamma_{\rm thresh}$ to $10^{-3}|\Omega_e|$ reopens a stable valley `[5.77, 9.35]` (`q_sat/q_0 = 0.3414`, `f_wave = 14.7%`, with $\beta_{\rm merge}(10^{-3}) = 7.368$). The $\beta_{e\parallel} = 4.0$ stable valley is also verified under both reference `(60 × 29)` wave-grid refinement (`D in [5.83, 6.24]`, `q_1 = 0.3422`, `f_wave = 14.5%`, within `1.6%` of `(32 × 10)`) and velocity-domain extension to $x_{\max} = 8.0$ on `(98, 96)` (`D in [5.24, 6.25]`, `q_1 = 0.3494`, `f_wave = 13.1%`, within `0.4%`).

---

## 3. Dimensionless Regime Boundaries & Scaling Structure (Stage 2)

### 3.1 Exact Whistler-Onset Boundary $\beta_{\rm crit}(Kn_T, \phi_{\rm amb})$
Using exact bisection over $\beta_{e\parallel} \in [0.10, 20.0]$ on $\gamma_{\rm fan}[f_0; \beta_{e\parallel}] = 10^{-4}|\Omega_e|$ (at $D_w = 0$) on the converged `(32 × 10)` wave grid ([stage2_regime_and_validation.json](file://stage2_regime_and_validation.json)):

**Table 4: Exact Whistler-Onset Threshold $\beta_{\rm crit}(Kn_T, \phi_{\rm amb})$ (and Pure-Coulomb Baseline $q_{\rm coul}/q_0$)**

| $Kn_T$ | $\phi_{\rm amb} = 3.5$: $\beta_{\rm crit}$ ($q_{\rm coul}/q_0$) | $\phi_{\rm amb} = 5.0$: $\beta_{\rm crit}$ ($q_{\rm coul}/q_0$) | $\phi_{\rm amb} = 6.5$: $\beta_{\rm crit}$ ($q_{\rm coul}/q_0$) |
|---:|---:|---:|---:|
| `0.15` | `7.57` (`0.0908`) | `10.12` (`0.0715`) | `17.65` (`0.0558`) |
| `0.25` | `2.47` (`0.2384`) | `2.68` (`0.1909`) | `3.08` (`0.1427`) |
| `0.40` | `1.85` (`0.3524`) | `1.97` (`0.3173`) | `2.13` (`0.2483`) |
| `0.60` | `1.63` (`0.3743`) | `1.69` (`0.3886`) | `1.82` (`0.3246`) |
| `1.00` | `1.60` (`0.3982`) | `1.57` (`0.4175`) | `1.58` (`0.3809`) |
| `2.00` | `1.72` (`0.2910`) | `1.57` (`0.4003`) | `1.51` (`0.3980`) |
| `5.00` | `1.80` (`0.2555`) | `1.62` (`0.3612`) | `1.52` (`0.3699`) |
| `10.00` | `1.84` (`0.2433`) | `1.65` (`0.3371`) | `1.55` (`0.3402`) |

*Physical trends:* (1) Collisional scattering for $Kn_T \le 0.25$ drives $\beta_{\rm crit}$ steeply upward; (2) in the inner-heliosphere collisionality regime ($Kn_T \in [0.15, 0.60]$), raising $\phi_{\rm amb}$ from $3.5 \to 6.5$ monotonically stabilizes whistlers ($\beta_{\rm crit}: 7.57 \to 17.65$ at $Kn_T=0.15$; $1.63 \to 1.82$ at $Kn_T=0.60$) by trapping more electrons into the isotropic core, whereas at very high $Kn_T \ge 2.0$, raising $x_{\rm esc} = \sqrt{\phi_{\rm amb}}$ places the escaping beam slightly closer to the $m = -1$ resonance, mildly reducing $\beta_{\rm crit}$ from $1.72 \to 1.51$.

### 3.2 Full 72-Point 2D $(Kn_T, \beta_{e\parallel})$ Regime Diagram (Root 1 Primary) & Post-Merger Scaling
Across the $8 \times 9 = 72$-point grid at $\phi_{\rm amb} = 5.0$ ([table_regime_diagram.csv](file://table_regime_diagram.csv)), evaluating the primary **Root 1** state yields:
- **18 points** in `I_Collisional_SH` ($Kn_T < 0.30, f_{\rm wave} = 0\%$),
- **38 points** in `II_Ambipolar_Dominated` ($Kn_T \ge 0.30, f_{\rm wave} < 5\%$: 31 linearly stable points with $f_{\rm wave} = 0\%$, plus 7 linearly unstable points with weak primary-fan quench $f_{\rm wave} = 0.5\%\text{--}4.3\%$),
- **8 points** in `III_Mixed_Coulomb_Whistler` ($5\% \le f_{\rm wave} < 50\%$: $f_{\rm wave} = 6.6\%\text{--}16.9\%$, on the pre-merger primary-fan branch), and
- **8 points** in `IV_Whistler_Regulated` ($f_{\rm wave} \ge 50\%$: $f_{\rm wave} = 83.2\%\text{--}89.7\%$, where the primary oblique-fan and secondary parallel-WHFI bands have merged with no intervening stable valley — independently verified by brute-force fine-$D$ sweeps across all 8 points, each having $\min \gamma_{\max} \ge 3.44\times 10^{-4}|\Omega_e| > 10^{-4}|\Omega_e|$). At $\phi_{\rm amb} = 5.0, \gamma_{\rm thresh} = 10^{-4}|\Omega_e|$, the exact band-merger boundary $\beta_{\rm merge}(Kn_T)$ separating Regimes II–III from Regime IV forms a U-shaped curve mirroring $\beta_{\rm crit}(Kn_T)$: **`8.145`** at $Kn_T = 0.30$, **`4.107`** at $Kn_T = 0.60$, reaching a minimum of **`3.932`** at $Kn_T = 1.00$, then rising to **`4.500`** at $Kn_T = 2.00$, **`5.520`** at $Kn_T = 4.00$, and **`6.506`** at $Kn_T = 8.00$ (`beta_merge_vs_kn_phi5` in [stage1_fp_verification.json](file://stage1_fp_verification.json)).

**Table 5: Selected Slice of the 72-Point 2D Regime Map at $\phi_{\rm amb} = 5.0$ (`Model II` Root 1 Primary: $q_{\rm sat}/q_0$ and Wave Fraction $f_{\rm wave}$)**

| $Kn_T$ | $\beta = 0.10$ | $\beta = 0.50$ | $\beta = 1.20$ | $\beta = 2.00$ | $\beta = 3.50$ | $\beta = 5.50$ | $\beta = 8.00$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.05` | `0.0161` (`0.0%`) | `0.0161` (`0.0%`) | `0.0161` (`0.0%`) | `0.0161` (`0.0%`) | `0.0161` (`0.0%`) | `0.0161` (`0.0%`) | `0.0161` (`0.0%`) |
| `0.15` | `0.0715` (`0.0%`) | `0.0715` (`0.0%`) | `0.0715` (`0.0%`) | `0.0715` (`0.0%`) | `0.0715` (`0.0%`) | `0.0715` (`0.0%`) | `0.0715` (`0.0%`) |
| `0.30` | `0.2425` (`0.0%`) | `0.2425` (`0.0%`) | `0.2425` (`0.0%`) | `0.2425` (`0.0%`) | `0.2390` (`1.5%`) | `0.2321` (`4.3%`) | `0.2236` (`7.8%`) |
| `0.60` | `0.3886` (`0.0%`) | `0.3886` (`0.0%`) | `0.3886` (`0.0%`) | `0.3867` (`0.5%`) | `0.3567` (`8.2%`) | **`0.0528` (`86.4%`)** | **`0.0401` (`89.7%`)** |
| `1.00` | `0.4175` (`0.0%`) | `0.4175` (`0.0%`) | `0.4175` (`0.0%`) | `0.4126` (`1.2%`) | `0.3694` (`11.5%`) | **`0.0616` (`85.3%`)** | **`0.0463` (`88.9%`)** |
| `2.00` | `0.4003` (`0.0%`) | `0.4003` (`0.0%`) | `0.4003` (`0.0%`) | `0.3961` (`1.1%`) | `0.3556` (`11.2%`) | **`0.0673` (`83.2%`)** | **`0.0502` (`87.5%`)** |
| `4.00` | `0.3702` (`0.0%`) | `0.3702` (`0.0%`) | `0.3702` (`0.0%`) | `0.3676` (`0.7%`) | `0.3378` (`8.8%`) | `0.3076` (`16.9%`) | **`0.0500` (`86.5%`)** |
| `8.00` | `0.3442` (`0.0%`) | `0.3442` (`0.0%`) | `0.3442` (`0.0%`) | `0.3425` (`0.5%`) | `0.3215` (`6.6%`) | `0.2980` (`13.4%`) | **`0.0478` (`86.1%`)** |

*Scaling laws and why a single power law does not describe Root 1 across $\beta \in [2, 8]$:*
- **Post-merger high-$\beta$ ceiling ($Kn_T = 2.0$, $\beta_{e\parallel} \in \{5.0, 5.5, 6.0, 8.0\} > \beta_{\rm merge}$):** On the genuinely merged branch where Root 1 = Root 2, log-linear regression yields a clean power-law ceiling:
  $$\frac{q_{\parallel e}}{q_0} = 0.2535\,\beta_{e\parallel}^{-0.779} \qquad (\log R^2 = 0.9999).$$
- **Across the full active range ($\beta_{e\parallel} \in [2.0, 8.0]$):** Because Root 1 stays near the ambipolar plateau up to $\beta_{\rm merge} = 4.500$ (`0.3961 -> 0.3363`) and then drops discontinuously by a factor of `4.7×` to `0.0723` at $\beta = 5.0$, a single power-law fit across $\beta \in [2, 8]$ is poor (`1.638 beta^{-1.680}`, $\log R^2 = 0.8565$), and a smooth 5-parameter algebraic crossover formula across all 72 points degrades to $R^2 = 0.7898$ (median relative error `26.4%`, hitting parameter bounds $p_c = 5.00, \delta = 3.00, m = 1.20$). The smooth scaling $q_{\parallel e}/q_0 = 0.3197\,\beta_{e\parallel}^{-0.907}$ ($\log R^2 = 0.9922$) and 72-point crossover fit ($R^2 = 0.8502$) apply **only** to the upper Root 2 branch, which is separated from $D_w = 0$ by a linearly stable valley for $\beta_{e\parallel} \le \beta_{\rm merge}$.

---

## 4. Quantitative Test of the Cattell et al. (2022) $\sim 28\,R_\odot$ Transition (2×2 Factorial Ablation)

Evaluating our converged `(32 × 10)` model linear onset threshold $\beta_{\rm crit}(Kn_T(r), \phi_{\rm amb}(r))$ (evaluated at $D_w = 0$) directly against all **$N = 46,457$** live 1-min PSP E4+E6+E7 samples ($r = 20.35\text{--}54.60\,R_\odot$) and **$N = 25,768$** Wind 1 AU samples using $\phi_{\rm amb}(r) = 4.5 + 2.7\,(21\,R_\odot/r)^{1.2}$ yields the 2×2 factorial ablation ([table_28Rs_ablation.csv](file://table_28Rs_ablation.csv)):

**Table 6: 2×2 Factorial Ablation of the Cattell et al. (2022) $\sim 28\,R_\odot$ Whistler Onset Transition Over 46,457 PSP + 25,768 Wind Samples (Root 1 Primary for $q_{p90}$)**

| Radial Bin ($R_\odot$) | $r_{\rm med}$ ($R_\odot$) | $N$ | $Kn_T$ | $\beta_{\rm med}$ | $\beta_{p90}$ | $\phi_{\rm amb}$ | $\beta_{\rm crit}$ (full) | $\beta_{\rm crit}$ ($\phi=4.5$) | `P_full` | `P_lowB` (only) | `P_hiPhi` (1 AU $\beta$) | $q_{\rm med}/q_0$ (full) | **`R1` $q_{p90}/q_0$ ($f_{\rm wave}$)** | `R2` Ref. $q_{p90}$ ($f_{\rm wave}$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `[20, 24]` PSP | `21.3` | `6,641` | `0.65` | `0.30` | `0.64` | `7.15` | `1.83` | `1.64` | **`1.0%`** | `1.0%` | `15.4%` | `0.3002` | `0.3002` (`0.0%`) | `0.3002` (`0.0%`) |
| `[24, 28]` PSP | `26.4` | `4,544` | `0.59` | `0.49` | `1.71` | `6.55` | `1.83` | `1.67` | **`9.6%`** | `10.3%` | `15.4%` | `0.3204` | `0.3204` (`0.0%`) | `0.3204` (`0.0%`) |
| `[28, 34]` PSP | `30.5` | `10,507` | `0.54` | `0.64` | `2.38` | `6.23` | `1.86` | `1.71` | **`14.0%`** | `15.8%` | `14.8%` | `0.3220` | **`0.3195` (`0.8%`)** | `0.0844` (`73.8%`) |
| `[34, 42]` PSP | `37.9` | `10,719` | `0.49` | `0.73` | `2.85` | `5.83` | `1.89` | `1.77` | **`16.4%`** | `17.3%` | `14.4%` | `0.3247` | **`0.3186` (`1.9%`)** | `0.0734` (`77.4%`) |
| `[42, 52]` PSP | `47.0` | `12,891` | `0.46` | `0.86` | `2.31` | `5.53` | `1.91` | `1.83` | **`16.1%`** | `17.5%` | `14.0%` | `0.3250` | **`0.3232` (`0.6%`)** | `0.0879` (`73.0%`) |
| `[52, 68]` PSP | `52.9` | `1,155` | `0.39` | `0.95` | `1.86` | `5.39` | `2.03` | `1.96` | **`5.7%`** | `6.9%` | `12.3%` | `0.2947` | `0.2947` (`0.0%`) | `0.2947` (`0.0%`) |
| `1 AU` Wind | `215.0` | `25,768` | `1.67` | `0.90` | `2.22` | `4.50` | `1.61` | `1.61` | **`20.4%`** | `20.4%` | `20.4%` | `0.3829` | **`0.3746` (`2.2%`)** | `0.1688` (`55.9%`) |

**Sharp quantitative separation of linear onset vs Root-1 heat-flux suppression:**
- Across $28\,R_\odot$, the linear onset threshold predicts a **14.6× jump** in whistler-unstable occurrence (`1.0%` at $21.3\,R_\odot$ $\to$ `14.0%` at $30.5\,R_\odot$ and `16.4%` at $37.9\,R_\odot$).
- **Low-$\beta_{e\parallel}(r)$ resonance shift alone (`P_lowB`)** already suppresses the unstable fraction to **`1.0%`** at $21.3\,R_\odot$ ($\sim 90\%$ of the near-Sun drop), because $\beta_{p90}$ plunges from $2.38\text{--}2.85$ outside $28\,R_\odot$ to $0.64$ at $21.3\,R_\odot$.
- **High near-Sun $\phi_{\rm amb}(r)$ alone (`P_hiPhi`)** provides a secondary **`24.3%` relative suppression** (`20.4% -> 15.4%`), shifting $\beta_{\rm crit}$ from $1.64 \to 1.83$ and reducing unregulated heat flux from $0.383 \to 0.300$.
- **Important Root-1 caveat on heat-flux regulation:** Because $\beta_{p90} = 2.22\text{--}2.85$ outside $28\,R_\odot$ lies above $\beta_{\rm crit}$ but well below $\beta_{\rm merge}$, `Model II` Root 1 predicts only **`0.6%–1.9%`** heat-flux reduction at $p_{90}$ between $30.5$ and $47.0\,R_\odot$ (`2.2%` at 1 AU), rather than the `73%–77%` (`56%`) suppression found on the upper Root 2 branch. Thus the model explains the **linear onset of whistler wave occurrence** across $28\,R_\odot$, not strong local heat-flux clamping at $\beta_{p90} \approx 2.2\text{--}2.9$.

---

## 5. Quantitative Observational Validation Against NASA CDAWeb Wind (1 AU) and PSP ($20.4\text{--}54.6\,R_\odot$) Data (Stage 3)

### 5.1 Live Datasets, Single-Instrument Hygiene, and Exact Solar-Wind-Frame Galilean Reductions
All public NASA CDAWeb observations were processed by [validate_wind_psp.py](file://validate_wind_psp.py) into [stage3_wind_psp_observations.json](file://stage3_wind_psp_observations.json):

1. **Wind 1 AU (2019-01-01 to 2019-01-31, single-instrument `WI_ELM2_3DP`, $N = 25,768$):** Exact single-instrument Galilean rest-frame parallel heat flux $\mathbf{q}_e = \mathbf{E}_{\rm flux} - \mathbf{V}_e\cdot\mathbf{P} - (\frac{1}{2}\mathrm{Tr}\,\mathbf{P} + \frac{1}{2}m_e n_e V_e^2)\mathbf{V}_e$, with `76.7%` directed anti-sunward along the Parker spiral. Overall medians: $Kn_T = 1.67$ (IQR `0.99–3.11`), $\beta_{e\parallel} = 0.90$ (IQR `0.59–1.46`), $q_{\parallel e}/q_0 = 0.1593$. *(Inter-instrument `WI_H5_SWE` minus `WI_ELM2_3DP` velocity differences are explicitly excluded due to `~95–207 km/s` cross-instrument calibration offsets; core drift $v_{dc}$ is validated cleanly on single-instrument Galilean-corrected PSP SPAN-E L3 PAD below.)*
2. **Parker Solar Probe Encounters 4, 6, and 7 ($r = 20.35\text{--}54.60\,R_\odot$):**
   - 1-min background (`N = 46,457`: `PSP_FLD_L3_SQTN_RFS_V1V2` + `PSP_FLD_L2_MAG_RTN_1MIN` + `PSP_SWP_SPI_SF00_L3_MOM`, exact CGS $\beta_{e\parallel} = 0.402672\, n_e[\mathrm{cm}^{-3}]\, T_e[\mathrm{eV}] / B[\mathrm{nT}]^2$).
   - Seven 3-hr `PSP_SWP_SPE_SF0_L3_PAD` snapshots (`N = 4,074` matched scans spanning $20.35\text{--}48.99\,R_\odot$): strahl FWHM at $E = 253.3\,$eV, sunward deficit $f(172.5^\circ)/f(90^\circ)$ at $E = 203.9\,$eV, and **exact solar-wind-frame Galilean-transformed** suprathermal + zero-current core-balanced parallel heat flux and core drift using the signed solar-wind velocity along the outward strahl axis $U_\parallel = \mathbf{V}_{\rm RTN}\cdot(s_{\rm out}\,\hat{\mathbf{b}}_{\rm RTN}) \in [+201, +318]\,$km/s (`SPI_MOM` + `MAG_1MIN`):
     $$\Gamma_{\parallel,{\rm sw}} = \Gamma_{\parallel,{\rm sc}} - n_s U_\parallel, \qquad Q_{\parallel,{\rm sw}} = Q_{\parallel,{\rm sc}} - U_\parallel\left(\frac{3}{2}P_{\parallel s} + P_{\perp s}\right) + 3\,\mathrm{KE}_U\,\Gamma_{\parallel,{\rm sc}} - \mathrm{KE}_U\,U_\parallel n_s,$$
     giving $q_{\parallel e} = Q_{\parallel,{\rm sw}} - \frac{5}{2}T_c\,\Gamma_{\parallel,{\rm sw}}$ and $v_{dc}/v_{{\rm th},c} = -\Gamma_{\parallel,{\rm sw}}/(n_e v_{{\rm th},c})$ integrated over $E \in [\max(35\,$eV$, 1.8\,T_c), 1500\,$eV$]$.

### 5.2 Model vs Live Wind 1 AU Data: $\beta_{e\parallel}$ Ceiling, $Kn_T$ Transition & Joint 2D $(Kn_T, \beta_{e\parallel})$ Table

**Table 7: Model II (Root 1 Primary & Root 2 Upper Ref.) vs Live Wind 1 AU High-$Kn_T$ ($Kn_T > 0.5$) $\beta_{e\parallel}$-Ceiling ($\phi_{\rm amb} = 4.8$)**

| $\beta_{e\parallel}$ Bin | $\beta_{\rm med}$ | $Kn_{T,\rm med}$ | $N$ | Obs $q/q_0$ med | Obs $q/q_0$ `p90` | Model $q_{\rm coul}/q_0$ | **`R1` (Primary)** $q_{\rm sat}/q_0$ (Rel. vs `p90`; $f_{\rm wave}$) | `R2` (Upper Ref.) $q/q_0$ (Rel. vs `p90`; $f_{\rm wave}$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `[0.10, 0.25]` | `0.21` | `2.07` | `148` | `0.3000` | `0.3412` | `0.3894` | `0.3894` (`+14.1%`; `0.0%`) | `0.3894` (`+14.1%`; `0.0%`) |
| `[0.25, 0.50]` | `0.42` | `2.06` | `3,632` | `0.2399` | `0.3467` | `0.3897` | `0.3897` (`+12.4%`; `0.0%`) | `0.3897` (`+12.4%`; `0.0%`) |
| `[0.50, 0.80]` | `0.64` | `2.36` | `6,767` | `0.1948` | `0.2974` | `0.3833` | `0.3833` (`+28.9%`; `0.0%`) | `0.3833` (`+28.9%`; `0.0%`) |
| `[0.80, 1.20]` | `0.97` | `1.80` | `5,471` | `0.1573` | `0.2385` | `0.3959` | `0.3959` (`+66.0%`; `0.0%`) | `0.3959` (`+66.0%`; `0.0%`) |
| `[1.20, 2.00]` | `1.49` | `1.61` | `5,175` | `0.1307` | `0.2078` | `0.4008` | `0.4008` (`+92.8%`; `0.0%`) | `0.4008` (`+92.8%`; `0.0%`) |
| `[2.00, 3.50]` | `2.34` | `1.24` | `1,538` | `0.0908` | `0.1485` | `0.4104` | **`0.3967` (`+167.1%`; `3.3%`)** | `0.1406` (`-5.3%`; `65.7%`) |
| `[3.50, 6.00]` | `4.31` | `1.58` | `187` | `0.0618` | `0.0947` | `0.4017` | **`0.3380` (`+257.0%`; `15.8%`)** | `0.0814` (`-14.0%`; `79.7%`) |
| **`[6.00, 15.0]`** | **`7.37`** | **`1.27`** | **`84`** | **`0.0351`** | **`0.0531`** | `0.4097` | **`0.0524` (`-1.3%`; `87.2%`)** | `0.0524` (`-1.3%`; `87.2%`) |

- **Goodness of fit vs Wind `p90` (Root 1 primary):** Across all 8 bins, Root 1 improves log-space $R^2$ over Coulomb-only from **`-1.584`** to **`-0.078`** (median relative error **`47.4%`**), matching Wind `p90` closely in the highest merged bin ($\beta_{\rm med} = 7.37$: `0.0524` vs `0.0531`, **`-1.3%`**).
- **Honest intermediate-$\beta$ regulation deficit ($\beta_{e\parallel} \in [0.6, 4.5]$):** Observed Wind `p90` declines monotonically from `0.347` ($\beta=0.42$) through `0.208` ($\beta=1.49$), `0.1485` ($\beta=2.34$), and `0.0947` ($\beta=4.31$). Because cold-plasma onset does not occur until $\beta_{\rm crit} \approx 1.61$ *and* the first marginally stable state (Root 1) arrests at weak primary-fan quenching (`3.3%` and `15.8%`) across $\beta \in [1.61, \beta_{\rm merge}]$, Root 1 overshoots Wind `p90` by `1.7–3.6×` across $\beta \in [1.0, 4.3]$. (The upper Root 2 branch would give $R^2_{\log} = +0.741$ and `14.1%` median error, but as shown in Section 2.4 is separated from $D_w = 0$ by a linearly stable valley at $\beta = 2.34$ and $4.31$.) This quantitatively shows that explaining observed 1 AU regulation at $\beta \in [0.6, 4.5]$ requires physics beyond single-amplitude cold-plasma QL saturation (warm-plasma dispersion, nonlinear wave-wave coupling/parametric decay, or cumulative radial scattering).

**Table 8: Model II (Root 1 Primary) vs Live Wind 1 AU Collisional-to-Collisionless $Kn_T$ Transition** ([table_wind_1au_binned.csv](file://table_wind_1au_binned.csv); slow-wind Parker-spiral effective $Kn_{\rm eff} = 0.35\,Kn_T$)

| $Kn_T$ Bin | $Kn_{T,\rm med}$ | $N$ | $\beta_{\rm med}$ | Obs $q/q_0$ med [IQR] | Model $q/q_0$ ($Kn_{\rm eff}$) | Model $q/q_0$ (radial $Kn_T$, Root 1) |
|---|---:|---:|---:|---|---:|---:|
| `[0.10, 0.20]` | `0.17` | `366` | `2.20` | `0.0160` `[0.0091–0.0271]` | `0.0173` (`+8.0%`) | `0.0932` |
| `[0.20, 0.35]` | `0.27` | `1,356` | `2.56` | `0.0320` `[0.0153–0.0585]` | `0.0275` (`-14.1%`) | `0.2202` |
| `[0.35, 0.60]` | `0.46` | `1,619` | `1.58` | `0.0626` `[0.0337–0.0883]` | `0.0889` (`+41.9%`) | `0.3560` |
| `[0.60, 1.00]` | `0.82` | `3,184` | `1.13` | `0.1121` `[0.0634–0.1648]` | `0.2367` (`+111.2%`) | `0.4123` |
| `[1.00, 2.00]` | `1.33` | `8,037` | `0.83` | `0.1544` `[0.1099–0.2085]` | `0.3568` (`+131.1%`) | `0.4081` |
| `[2.00, 4.00]` | `2.84` | `7,528` | `0.87` | `0.2049` `[0.1607–0.2488]` | `0.4143` (`+102.2%`) | `0.3746` |
| `[4.00, 10.0]` | `5.26` | `3,573` | `0.69` | `0.1928` `[0.1395–0.2460]` | `0.3949` (`+104.9%`) | `0.3489` |

Correlation on the Parker-spiral effective scale is **$r = 0.992$** with collisional bins matching within `8.0%–14.1%`; in the four upper bins ($\beta_{\rm med} \in [0.69, 1.13] < \beta_{\rm crit}$), our stationary cold-plasma model sits at its unregulated ambipolar plateau ($\sim 2\times$ above Wind medians, `wind_kn_med_rel_err = 102.2%`). On the unscaled radial-$Kn_T$ column, only the $Kn_T = 0.27, \beta = 2.56$ bin is whistler-active, giving `0.2202` on Root 1 (vs `0.0582` on Root 2).

**Table 9: Observed Wind 1 AU Joint 2D $(Kn_T, \beta_{e\parallel})$ Regimes ($N = 25,537$ inside joint bounds)**

| $Kn_T$ Bin | $\beta \in [0.1, 0.5]$: $q/q_0$ ($N$) | $\beta \in [0.5, 1.5]$: $q/q_0$ ($N$) | $\beta \in [1.5, 10.0]$: $q/q_0$ ($N$) |
|---|---:|---:|---:|
| `[0.05, 0.30]` (Collisional) | `0.0532` (`174`) | `0.0274` (`293`) | `0.0206` (`818`) |
| `[0.30, 1.00]` (Transitional) | `0.1108` (`419`) | `0.1152` (`2,699`) | `0.0597` (`2,018`) |
| `[1.00, 10.0]` (Collisionless) | `0.2450` (`3,554`) | `0.1826` (`12,423`) | `0.1208` (`3,139`) |

### 5.3 Live PSP Near-Sun Radial Profile & Galilean-Corrected SPAN-E L3 PAD Comparison ($20.35\text{--}54.60\,R_\odot$)

**Table 10: Seven Solar-Wind-Frame Galilean-Corrected PSP SPAN-E L3 PAD Windows ($N = 4,074$ Scans) vs Model II (All 7 Windows Have $\beta_{\rm med} < \beta_{\rm crit}$, Whistler-Inactive)**

| Window | $r_{\rm med}$ [`min–max`] ($R_\odot$) | $N_{\rm scans}$ | $U_\parallel$ (km/s) | $\beta_{\rm med}$ | $Kn_{T,\rm med}$ | $\phi_{\rm amb}$ | Obs $q/q_0$ [IQR] | Model $q/q_0$ | Obs FWHM | Model FWHM | Obs $v_{dc}$ | Model $v_{dc}$ | Obs Deficit |
|---|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| `E6_20Rs` | `20.4` [`20.35–20.40`] | `507` | `+253` | `0.379` | `0.56` | `7.30` | `0.0290` `[0.0201–0.0405]` | `0.2706` | `71.3°` | `27.3°` | `-0.0304` | `-0.0469` | `1.08` |
| `E6_24Rs` | `24.6` [`24.27–24.97`] | `482` | `+318` | `0.366` | `1.04` | `6.73` | `0.0124` `[0.0078–0.0187]` | `0.3713` | `46.8°` | `26.4°` | `-0.0317` | `-0.0671` | `1.21` |
| `E4_28Rs` | `27.9` [`27.88–27.91`] | `772` | `+201` | `0.585` | `0.52` | `6.42` | `0.0635` `[0.0525–0.0770]` | `0.3059` | `72.0°` | `27.3°` | `-0.0353` | `-0.0571` | `1.20` |
| `E6_29Rs` | `29.3` [`28.93–29.77`] | `511` | `+214` | `1.174` | `0.28` | `6.31` | `0.1159` `[0.0834–0.1465]` | `0.1753` | `53.8°` | `28.3°` | **`-0.0344`** | **`-0.0336`** | `1.05` |
| `E6_36Rs` | `36.4` [`35.92–36.80`] | `515` | `+286` | `0.517` | `0.50` | `5.90` | `0.1012` `[0.0740–0.1292]` | `0.3251` | `41.3°` | `27.1°` | **`-0.0613`** | **`-0.0642`** | `0.95` |
| `E6_48Rs` | `48.6` [`48.15–48.99`] | `515` | `+238` | `0.776` | `0.42` | `5.49` | `0.1021` `[0.0786–0.1401]` | `0.3064` | `41.2°` | `27.5°` | **`-0.0647`** | **`-0.0630`** | `3.15*` |
| `E4_54Rs` | `48.1` [`47.76–48.48`] | `772` | `+302` | `0.371` | `0.68` | `5.50` | `0.1314` `[0.1029–0.1597]` | `0.3888` | `35.1°` | `26.5°` | `-0.0649` | `-0.0855` | `0.79` |

*\*Note:* `E6_48Rs` (`deficit = 3.15`) reflects an anomalous bidirectional/switchback anti-sunward flux enhancement in the $203.9\,$eV channel during that 3-hr window; `E4_54Rs` spans `47.76–48.48 R_sun` on the E4 inbound leg.

*Honest agreement & discrepancy analysis for PSP:* Because all 7 windows have $\beta_{\rm med} \le 1.174 < \beta_{\rm crit}$, all model entries in Table 10 are unaffected by the Root 1 / Root 2 selection. Outside $28\,R_\odot$, Galilean-corrected observed core drift $v_{dc}/v_{{\rm th},c}$ matches our self-consistent $J_\parallel = 0$ model within **$2.3\%\text{--}4.7\%$** at `E6_29Rs` (`-0.0344` vs `-0.0336`), `E6_36Rs` (`-0.0613` vs `-0.0642`), and `E6_48Rs` (`-0.0647` vs `-0.0630`). Inside $25\,R_\odot$ (where electromagnetic whistlers are absent), observed Galilean-corrected $q/q_0$ (`0.0124–0.0290`) is much lower and strahl FWHM (`46.8°–71.3°`) much broader than our fixed-$T_{\rm cor}/T_e$ local model (`0.271–0.371`, `26.4°–27.3°`), quantitatively isolating the roles of lower near-Sun $T_{\rm cor}/T_e \sim 2\text{--}3$, radial transport history, and near-Sun large-amplitude electrostatic waves (Cattell et al. 2022; Raouafi et al. 2023).

---

## 6. Closest Prior Results, Literature Audit, Weakest Step, and What Remains Open

### 6.1 Exact Literature Searches Conducted & Opened Primary Sources
1. **Verscharen, Klein & Maruca (2019),** *Living Rev. Sol. Phys.* 16:5 (`arXiv:1902.03448`): Poses the open problem of joint collisional and microinstability control of solar-wind electron heat flux.
2. **Halekas et al. (2021),** *ApJ* 916:16 (`arXiv:2010.10302`): Establishes PSP near-Sun heat-flux anticorrelation with $\beta_e$ and solar-wind speed.
3. **Cattell et al. (2022),** *ApJL* 924:L33 (`arXiv:2111.03619`): Directly observes that narrowband whistlers are very rarely observed inside $\sim 28\,R_\odot$ ($\sim 0.13\,$AU) and occur outside $28\,R_\odot$ for $\beta_{e\parallel} \sim 1\text{--}10$ consistent with the whistler heat-flux fan instability; left the quantitative separation of low-$\beta(r)$ vs high-$\phi_{\rm amb}(r)$ open.
4. **Verscharen et al. (2022),** *Front. Astron. Space Sci.* (`arXiv:2206.10403`): Semi-graphical QL framework for electron-driven instabilities; restates global collisional + wave heat-flux closure as open.
5. **Raouafi et al. (2023),** *Space Sci. Rev.* (`arXiv:2301.02727`): Synthesizes PSP whistler strahl-to-halo scattering, sunward deficits, and ubiquitous large-amplitude electrostatic waves ($\sim 220\,$mV/m) inside $\sim 30\,R_\odot$.
6. **Colomban et al. (2024),** *A&A* 684:A143 (`arXiv:2402.06016`): Quantifies Solar Orbiter + PSP whistler pitch-angle diffusion between $0.2$ and $1\,$AU, showing counter-streaming whistlers at $0.2\,$AU are up to two orders of magnitude more efficient than strahl-aligned whistlers.
7. **Tang, Adhikari, Zank & Shen (2026),** *Front. Astron. Space Sci.* 13:1810495 (`doi:10.3389/fspas.2026.1810495`): Solves 1D FP electron transport from $0.2$ to $2.2\,$AU with an externally prescribed fixed wave-diffusion amplitude without marginal-stability clamping, without $J_\parallel = 0$ core-drift iteration, without $(Kn_T, \beta_{e\parallel}, \phi_{\rm amb})$ dominance boundaries, and without testing the $\sim 28\,R_\odot$ transition inside $0.2\,$AU.

### 6.2 Weakest Step & Explicitly Open Questions (`still_open`)
**Weakest step:**
1. `Model II` (`broadband_cascade`) parameterizes cross-$90^\circ$ pitch-angle diffusion via a single scalar wave amplitude $D_w$ rather than evolving a self-consistent 2D $(k_\parallel, k_\perp)$ wave-kinetic / nonlinear parametric-decay spectrum. As our high-resolution root scan and time-dependent QL checks prove, the first marginally stable state reached from $D_w = 0$ (**Root 1**) arrests at weak primary-fan quenching (`0.04%–16.0%`) across the entire intermediate-$\beta$ band $\beta_{e\parallel} \in [1.6, 4.5]$ and jumps discontinuously to strong regulation (`82%–88%`) only above $\beta_{\rm merge} = 4.500$ (which itself shifts from `4.001` to `7.368` across $\gamma_{\rm thresh} \in [10^{-5}, 10^{-3}]|\Omega_e|$; Table 3b). Consequently, the model does not account for the observed Wind 1 AU heat-flux suppression at $\beta_{e\parallel} \in [0.6, 4.5]$ (`R^2_log = -0.078` vs `p90`).
2. Our steady single-point flux-tube model keeps the coronal inflow ratio ($T_{\rm cor}/T_e = 5.0, R_B = 12, A_s = 42$) fixed and uses cold-plasma electromagnetic whistler dispersion ($k\rho_e \le 2.5$), omitting warm-plasma dispersion shifts, radial transport history along the Parker spiral, and non-whistler electrostatic modes inside $25\,R_\odot$ (where Galilean-corrected PSP $q/q_0 = 0.012\text{--}0.029$ and strahl FWHM $= 47^\circ\text{--}71^\circ$).

**What remains open (`still_open`):**
1. **Bridging intermediate-$\beta$ regulation ($\beta_{e\parallel} \in [0.6, 4.5]$):** Replacing single-amplitude cold-plasma QL saturation with full warm-plasma Vlasov–Maxwell dispersion coupled to a 2D $(k_\parallel, k_\perp)$ nonlinear wave-kinetic / parametric-decay spectrum (testing whether warm-plasma onset shifts and nonlinear generation of counter-streaming whistlers eliminate both the $\beta \in [0.6, 1.6]$ onset gap and the $\beta \in [1.6, 4.5]$ Root-1/Root-2 fold gap relative to Wind 1 AU and PSP data).
2. **Near-Sun electrostatic & radially coupled transport ($< 28\,R_\odot$):** Incorporating oblique electrostatic ion-/electron-acoustic and solitary-wave quasilinear scattering plus radially evolving $T_{\rm cor}/T_e(r), \phi_{\rm amb}(r), J_\parallel(r)=0$ transport from $10\,R_\odot$ to $1\,$AU to explain the low Galilean-corrected PSP $q/q_0 = 0.012\text{--}0.029$ and broad $47^\circ\text{--}71^\circ$ strahl FWHM inside $25\,R_\odot$ where electromagnetic whistlers disappear.

---

## 7. Single-Command Reproduction & File Inventory

All computations reproduce deterministically in **~1,038 seconds (~17 min) on $\le 2$ CPU cores** via:
```bash
OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 submission/run_all.py
```

**File inventory in `submission/`:**
- [solution.md](file://solution.md) — Complete self-contained derivation, verification, time-dependent QL check, convergence, ablation, observational validation, and literature audit.
- [run_all.py](file://run_all.py) — Single-command master reproduction driver.
- [coulomb_whistler_fp.py](file://coulomb_whistler_fp.py) — Stage 1 2D $(x,\mu)$ FP + exact Rosenbluth–Landau + combined SG mirroring/$E_\parallel$ ($J_\parallel=0$) + `(32 × 10)` Kennel/Stix whistler stability + high-resolution two-root QL solver (defaulting to Root 1) + time-dependent QL verification, `(160, 256)` convergence, $\gamma_{\rm thresh}$ sensitivity ($\beta = 4.0, 5.0$), and wave-grid checks.
- [regime_diagram_and_28Rs.py](file://regime_diagram_and_28Rs.py) — Stage 2 onset boundary $\beta_{\rm crit}(Kn_T, \phi_{\rm amb})$, 72-point 2D Root-1 regime map, post-merger scaling fit, 2×2 $\sim 28\,R_\odot$ ablation, and Wind/PSP validation.
- [validate_wind_psp.py](file://validate_wind_psp.py) — Stage 3 single-instrument Wind 3DP (1 AU) and solar-wind-frame Galilean-transformed PSP (E4/E6/E7) data reduction pipeline (reuses bundled [stage3_wind_psp_observations.json](file://stage3_wind_psp_observations.json) when raw CDAWeb cache is absent).
- [stage1_fp_verification.json](file://stage1_fp_verification.json) & [table_fp_convergence.csv](file://table_fp_convergence.csv)
- [stage2_regime_and_validation.json](file://stage2_regime_and_validation.json), [table_regime_diagram.csv](file://table_regime_diagram.csv), & [table_28Rs_ablation.csv](file://table_28Rs_ablation.csv)
- [stage3_wind_psp_observations.json](file://stage3_wind_psp_observations.json), [table_wind_1au_binned.csv](file://table_wind_1au_binned.csv), & [table_psp_radial_obs.csv](file://table_psp_radial_obs.csv)
- [result.json](file://result.json), [ISSUE.md](file://ISSUE.md), & [RESPONSE.md](file://RESPONSE.md)
