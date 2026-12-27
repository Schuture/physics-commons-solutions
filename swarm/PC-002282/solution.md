# PC-002282: Can Collimated Jets Allow Rapid Black Hole Growth in High-Redshift Quasar Hosts?

**Verdict:** `partial` (2D axisymmetric non-relativistic hydrodynamic simulations + semi-analytic cocoon check + illustrative spin-regulated growth ODE; omits 3D kink/KH instabilities, MHD/magnetic collimation, relativistic speeds, radiative trapping, clumpy ISM, and cosmological gas exhaustion).

---

## Executive Summary

1. **Validated 2D axisymmetric spherical-polar $(r,\theta)$ HLLC hydro solver (`jet2d_hllc.cpp`)** tested on 5 analytic/self-similar benchmarks (1D Sod $L_1=1.0\text{–}2.8\times 10^{-3}$; 2D Sedov $\Delta E/E=0.00$, $R_s\propto t^{0.4086}$; 2D Bondi $\gamma=1.5$ $\dot{M}$ error $0.093\%$, $\max|\Delta\rho|/\rho=0.071\%$; uniform isotropic bubble $R\propto t^{0.5762}$; collimated $15^\circ$ jet $z_h\propto t^{0.5809}$ over $[1.5,9.0]$) with grid convergence verified both in the transitional $v_j=25$ run (`96×48` $\to$ `128×64` $\to$ `256×128`, $\le 3.2\%$ in $\dot{M}_{\rm in}(r_0)$ and $\le 2.6\%$ in $E_{\rm coc}$) and in a choked light-jet $v_j=50$ run (`96×48` $\to$ `128×64`, $1.31\%$ in same-solid-angle $f_{\rm in}(r_0)$ and $0.37\%$ in $E_{\rm coc}$).
2. **Direct 53-run 2D HLLC grid (5 matched jet-off controls + 48 jet runs across $v_j = 25, 50, 100$) using same-solid-angle inflow comparison ($\theta > \theta_j$ in both jet and jet-off controls) shows that equatorial inflow choking is governed jointly by thrust ratio $\Pi_j$, jet velocity / density contrast ($v_j/v_{\rm in,0}$ or $\rho_j/\rho_{\rm polar}$), opening angle $\theta_j$, disk aspect ratio $H/R$, and cooling $\chi_{\rm cool}$ — NOT by $\Pi_j$ alone:**
   - **Nozzle-cone isolation:** In the $H/R=0.25$ adiabatic jet-off control at $r_0$, the polar cone $\theta \le \theta_j$ carries $0.68\%$ ($15^\circ$), $5.75\%$ ($30^\circ$), and $23.55\%$ ($45^\circ$) of total inflow ($0.18\%, 0.71\%, 1.89\%$ at $3r_0$). Comparing over the **same solid angle ($\theta > \theta_j$)** isolates dynamical cocoon disruption from geometric removal of the nozzle cone.
   - **Simulated limits at $v_j = 25$ ($v_j/v_{\rm in,0}=50$, 22 jet runs):** Direct tests at high $\Pi_j$ show that **no tested $v_j=25$ run reaches 50% same-solid-angle suppression at $r_0$** because raising $L_j$ at fixed $v_j$ drives $\rho_j/\rho_{\rm polar} > 1$ (heavy ballistic jets), causing rapid polar breakout ($t_{\rm break}=1.0\text{–}1.6\,t_{\rm ff}$), narrower cocoons, and saturation above $f_{\rm in}=0.5$. For $H/R=0.25$ adiabatic, same-angle $f_{\rm in}(r_0, \theta>\theta_j)$ remains **$0.722$** at $\Pi_j=440.7$ ($15^\circ$, full-angle $0.717$), **$0.663$** at $\Pi_j=69.7$ and **$0.641$** at $\Pi_j=203.2$ ($30^\circ$, full-angle $0.625, 0.604$), and **$0.655$** at $\Pi_j=32.5$, **$0.618$** at $\Pi_j=70.6$, and **$0.534$** at $\Pi_j=609.6$ ($45^\circ$; full-angle including the $23.55\%$ nozzle cone crosses $0.50$ in $\Pi_j\in[32.5, 70.6]$). Thick tori ($H/R=0.40, 30^\circ$) stay at $0.523$ up to $\Pi_j=77.2$ (full-angle crosses $0.50$ in $[25.7, 77.2]$); thin disks ($H/R=0.15$) keep $0.628$ at $\Pi_j=270.9$; strong cooling ($\chi_{\rm cool}=0.1$) keeps $0.774$ at $\Pi_j=255.2$. At $r=3r_0$ (same solid angle), $v_j=25$ brackets 50% suppression for $45^\circ$ in $\Pi_j\in[2.03, 8.13]$ ($\Pi_{j,50}^{(3r_0)}\approx 5.4$) and reaches $0.500$ at $\Pi_j=69.7$ for $30^\circ$ ($0.475$ at $\Pi_j=203.2$), while $15^\circ$ stays $0.593$ at $\Pi_j=440.7$.
   - **Directly bracketed 50% same-solid-angle thresholds at $r_0$ in faster, lighter jets ($v_j = 50$ and $100$, $\rho_j/\rho_{\rm polar} < 1$, 24 jet runs):** Doubling $v_j$ at fixed $\Pi_j$ drops $\rho_j/\rho_{\rm polar}$ by $4\times$, doubles mechanical luminosity $L_j$, widens the cocoon, and genuinely chokes equatorial inflow below 50% strictly for $\theta > \theta_j$:
     - **$v_j = 50$ ($v_j/v_{\rm in,0}=100$, $H/R=0.25$ adiabatic):** $30^\circ$ brackets 50% in **$\Pi_j \in [32.51, 50.00]$** ($f_{\rm same}: 0.515\to 0.474$, log-linear $\Pi_{j,50}=38.0$); $45^\circ$ brackets 50% in **$\Pi_j \in [32.51, 40.00]$** ($0.506\to 0.463$, $\Pi_{j,50}=33.5$); thick $H/R=0.40, 30^\circ$ brackets 50% in **$\Pi_j \in [2.00, 5.00]$** ($0.535\to 0.480$, $\Pi_{j,50}=3.6$); and thin $H/R=0.15, 30^\circ$ brackets 50% in **$\Pi_j \in [69.69, 200.03]$** ($0.624\to 0.430$, $\Pi_{j,50}=136.8$, a $38\times$ monotonic rise from $H/R=0.40\to 0.15$). Meanwhile, $15^\circ$ ($0.578$ at $\Pi_j=69.7$, $\rho_j/\rho_p=1.28$) and strong cooling ($\chi_{\rm cool}=0.1$: $0.613$ at $\Pi_j=69.7$ and $0.633$ at $\Pi_j=200.0$) remain unchoked ($>0.5$).
     - **$v_j = 100$ ($v_j/v_{\rm in,0}=200$, $H/R=0.25$ adiabatic):** even narrow jets become hyper-light ($\rho_j/\rho_p \le 0.023$) and bracket 50% suppression in **$\Pi_j \in [1.00, 5.00]$** ($15^\circ$, $\Pi_{j,50}=3.5$; verified against `128×64` to $0.25\%$ and $M_j=30$ to $3.4\%$) and **$\Pi_j \in [3.00, 10.00]$** ($30^\circ$, $\Pi_{j,50}=6.9$).
   - **In-sample light-jet scaling ($\rho_j/\rho_{\rm polar}<1$, 39 runs):** Adding $\ln(v_j/v_{\rm in,0})$ to log-odds regression on $f_{\rm in}(r_0, \theta>\theta_j)$ cuts `RMS` from $0.1110$ ($\Pi_j$-only) to **$0.0519$** (`LOO_RMS` $0.1249\to 0.0646$) with velocity exponent $e_{v_j}=+1.065$ versus $a_\Pi=+0.359$, while confirming robust thin-vs-thick ($c_{H/R}=+1.332$) and cooling ($d_{\rm cool}=-0.626$) trends. This descriptive fit is strictly in-sample and is **not** used to extrapolate thresholds.
3. **Illustrative spin-regulated BH growth ODE (`cocoon_and_growth.py`, Huško et al. 2025 Eqs. 3–5 & 9–12, $z=15\to 6$) recomputed via direct same-solid-angle simulation interpolation (zero extrapolation):**
   - Replacing untested full-angle thresholds with directly simulated same-solid-angle curves shows that the effective Eddington ratio $f_{\rm eff}$ and $10^9\,M_\odot$ assembly time are **not** single robust predictions; they depend strongly on the jet velocity/inflow-speed ratio $(v_j/c, v_{\rm in}/c)$, evaluation radius ($r_0$ vs $3r_0$), assumed fallback delay, and burst-vs-continuous spin evolution.
   - At $f_{\rm supply}=10$ ($M_0=10^4\,M_\odot$, $a_0=0.9$, $H/R=0.25$ adiabatic), direct $v_j=25$ same-angle curves at $r_0$ stay unchoked across $15^\circ\text{–}45^\circ$, raising equilibrium $f_{\rm eff}$ to **$6.15\text{–}7.74$** ($t_{10^9}=72.7\text{–}91.5\,$Myr at $(v_j/c,v_{\rm in}/c)=(0.10,0.003)$, or $6.34\text{–}7.86$ at velocity-matched $(0.15,0.003)$) — removing the earlier apparent match with Massonneau et al. (2023)'s $2\text{–}3\,\dot{M}_{\rm Edd}$, which was an artifact of the untested full-angle threshold and discontinuous fallback cliff.
   - In the velocity-matched $v_j=50$ light-jet regime ($v_j/v_{\rm in}=100$), fast jets in deep potentials $(0.30, 0.003)$ ($\Pi_{\rm eq}=25.2$) still remain below the bracketed thresholds ($f_{\rm eff}=5.30\text{–}6.99$), whereas lower inflow speeds $(0.10, 0.001)$ ($\Pi_{\rm eq}=226.5$) push $30^\circ$ and $45^\circ$ into the genuinely choked regime ($f_{\rm eff}=4.41, 3.50$ from direct hydro survival alone, or $1.78, 1.52$ with an assumed $t_{\rm fb}/t_{\rm ep}=3$ fallback delay). Accordingly, we omit single-point growth rates and the Massonneau et al. comparison from our headline result.

---

## 1. Literature Context & Scope

- **Bromberg et al. (2011, `arXiv:1107.1326`, Eqs. 5–6, 12–18, Table 1):** Relativistic/Newtonian collimated jet cocoon in a static, uniform or power-law, adiabatic ($\gamma=4/3$), gravity-free, cooling-free medium ($\tilde L < 1$: $z_h\propto t^{3/5}$, $r_c\propto t^{3/5}$, $P_c\propto t^{-4/5}$). Here we add polar-to-equatorial flattening $H/R$, equatorial inflow ram pressure, point-mass gravity, optically thin cooling, and direct 2D HLLC simulations across both light ($\rho_j/\rho_{\rm polar}<1$) and heavy ($\rho_j/\rho_{\rm polar}>1$) jet regimes.
- **Regan et al. (2019, `arXiv:1811.04953`):** Super-Eddington bipolar jets from DCBH seeds evacuate $\sim 0.1\,$pc, cool/fall back, and yield effective $0.1\text{–}0.5\,\dot{M}_{\rm Edd}$ (growth factor $3\text{–}300$ over $500\,$Myr).
- **Massonneau et al. (2023, `arXiv:2201.08766`, A&A 670, A180):** Isolated galaxy hydro ($12\,$pc resolution) where super-Eddington jets self-regulate accretion to $2\text{–}3\,\dot{M}_{\rm Edd}$. (Because our revised ODE growth rates depend strongly on velocity regime and uncalibrated fallback parameters, we do not claim a quantitative match to this range.)
- **Huško et al. (2025, `arXiv:2410.09450v2`, Eqs. 1, 3–5, 9–12, Footnote 3):** Cosmological protocluster zoom-in showing subgrid jets lower final BH masses via higher feedback efficiency; provides the MAD BZ jet efficiency ($\kappa=0.05$) and spin evolution ($s_{\rm HD}+s_{\rm EM}$) used in our illustrative Section 4 ODE (fixing radiative efficiency at $0.1$ rather than spin-dependent $\epsilon_r(a)$).
- **Related context:** Quadri et al. (2025, `arXiv:2505.05556v1`), Zana et al. (2025, `arXiv:2508.21114v1`), Volonteri (2010, `1003.4404`), Volonteri et al. (2011, `1103.5565`), Inayoshi et al. (2019, `1911.05791`), Volonteri et al. (2021, `2110.10175`).

---

## 2. Numerical Method, Diagnostics & Validation (`jet2d_hllc.cpp`)

### 2.1 Solver, Nucleus Setup & Same-Solid-Angle Inflow Diagnostics

`jet2d_hllc.cpp` solves the 2D axisymmetric spherical-polar $(r,\theta)$ compressible Euler equations with point-mass gravity, passive jet tracer $f_{\rm tr}\in[0,1]$, and exponential radiative cooling on a logarithmic radial × uniform polar grid ($r\in[r_{\rm in}, r_{\rm out}]=[1, 25]$, $\theta\in[0,\pi/2]$ with polar/equatorial reflection representing symmetric bipolar jets). Discretization uses Van Leer PLM reconstruction, HLLC Riemann fluxes (PVRS wave-speed estimates with Einfeldt bounds), SSP-RK2 time integration, exact finite-volume geometric pressure source terms, a diode inner accretion boundary outside the jet nozzle ($\theta > \theta_j$), and an ambient inflow-fed / zero-gradient outflow outer boundary.

Normalized units: $r_0=r_{\rm in}=1$, $\rho_{\rm eq}(r_0)=1$, $GM=1 \implies v_K(r_0)=1$, $t_{\rm ff}(r_0)=1$. Flattened ambient profile:
$$\rho(r,\theta) = r^{-\beta}\!\left[\delta_p + (1-\delta_p)\exp\!\left(-\frac{\cos^2\theta}{2(H/R)^2}\right)\right],\quad P = \frac{\rho}{\gamma(\beta+1)r},$$
with $\beta=1.5$, $\delta_p=0.1$, $\gamma=5/3$, initial infall $v_r=-0.5\,r^{-1/2}\exp[-\cos^2\theta/(2(H/R)^2)]$ ($v_{\rm in,0}=0.5$), and cooling time $t_{\rm cool} = \chi_{\rm cool}\,t_{\rm ff}(r_0)/\max(\rho,10^{-4})$ toward $P_{\rm eq}=0.1\,P_{\rm init}(\rho/\rho_{\rm init})$. The nozzle injects two-sided luminosity $L_j$ across $\theta \le \theta_j$ at velocity $v_j$ and Mach number $M_j=10$. At `nt=48` ($\Delta\theta = 1.875^\circ$), $\theta_j = 15^\circ, 30^\circ, 45^\circ$ span exactly $8, 16, 24$ angular cells with cell faces coinciding cleanly with $\theta_j$.

**Dimensionless parameters:**
- Momentum-flux (thrust) ratio: $\Pi_j \equiv (L_j / v_j) / \dot{P}_{\rm eq,0}$, where $\dot{P}_{\rm eq,0} = \dot{M}_{\rm eq,0} v_{\rm in,0} = 4\pi r_0^2 v_{\rm in,0}^2 \int_0^{\pi/2}\sin\theta\,e^{-\cos^2\theta/(2(H/R)^2)}\,d\theta$ (with nozzle enthalpy contributing a $2.3\%$ offset: $F_{1,\rm tot}/(L_j/v_j)=0.9767$).
- Velocity ratio and energy-flux ratio: $v_j/v_{\rm in,0} \in \{50, 100, 200\}$ for $v_j \in \{25, 50, 100\}$, with $\Lambda_E \equiv L_j / (\frac{1}{2}\dot{M}_{\rm eq,0} v_{\rm in,0}^2) = 2\Pi_j (v_j/v_{\rm in,0})$.
- Jet-to-polar density contrast at $r_0$: $\rho_j / \rho_{\rm polar} \approx [L_j / (2\pi r_0^2 (1-\cos\theta_j) v_j^3)] / \delta_p \propto \Pi_j / [(1-\cos\theta_j)(v_j/v_{\rm in,0})^2]$.

**Same-solid-angle vs full-angle inflow diagnostics:** In addition to total $0\text{–}90^\circ$ inflow, `jet2d_hllc.cpp` directly integrates inward mass flux strictly over $\theta > \theta_j$ (`Mdot_in_r0_gt_thj`, `Mdot_in_3r0_gt_thj`, and fixed cuts $>15^\circ, >30^\circ, >45^\circ$) in both jet and jet-off runs. For every jet run at $t\ge 2$, gas inside $\theta\le\theta_j$ flows strictly outward at both $r_0$ and $3r_0$ (`Mdot_in_gt_thj == Mdot_in` to machine precision), whereas in the jet-off controls the polar cone $\theta\le\theta_j$ carries a non-negligible inward flux at $r_0$:

| Jet-off control (`96×48`, $t\in[2,6]$) | $\langle\dot{M}_{\rm off}(r_0)\rangle$ | Cone $\le 15^\circ$ | Cone $\le 30^\circ$ | Cone $\le 45^\circ$ | $\langle\dot{M}_{\rm off}(3r_0)\rangle$ | Cone $\le 30^\circ$ ($3r_0$) | Cone $\le 45^\circ$ ($3r_0$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `off_hr015` ($H/R=0.15$, ad) | 1.8474 | 1.18% | 5.41% | 19.86% | 1.3937 | 1.34% | 2.47% |
| `off_hr025` ($H/R=0.25$, ad) | 2.7433 | 0.68% | 5.75% | 23.55% | 2.1792 | 0.71% | 1.89% |
| `off_hr040` ($H/R=0.40$, ad) | 4.0910 | 1.02% | 7.21% | 23.27% | 3.3406 | 1.42% | 6.59% |
| `off_hr025_c05` ($\chi_{\rm cool}=0.5$) | 3.1915 | 1.44% | 6.44% | 18.42% | 2.5177 | 1.75% | 4.32% |
| `off_hr025_c01` ($\chi_{\rm cool}=0.1$) | 3.5261 | 1.00% | 3.95% | 9.58% | 2.8618 | 2.02% | 5.02% |

Our primary survival metric is therefore the **same-solid-angle ratio** $f_{\rm in}(r,\theta>\theta_j) \equiv \langle\dot{M}_{\rm in}(r,\theta>\theta_j)\rangle_{2\text{–}6} / \langle\dot{M}_{\rm off}(r,\theta>\theta_j)\rangle_{2\text{–}6}$, which isolates dynamical cocoon disruption of equatorial gas from geometric replacement of the polar cone by the jet nozzle. Full-angle ratios $f_{\rm in,full}(r_0)$ (which include removal of the nozzle cone) are reported alongside it in `hydro_grid_summary.csv` and Table 3.1.

### 2.2 Benchmarks & Resolution Convergence

| Benchmark | Grid | Measured Metric | Analytic / Reference | Status |
|---|---|---|---|---|
| 1D Sod ($t=0.2$) | $400\times 1$ | $L_1(\rho)=1.59\times 10^{-3},\;v_x=2.81\times 10^{-3},\;P=1.00\times 10^{-3}$ | Exact Riemann | PASS |
| 2D Sedov–Taylor ($t=0.05$) | $128\times 16$ | $\Delta E/E=0.00$, $R_{\rm end}=0.3070$, slope $0.4086$ | $R_{\rm ex}=0.3117$, slope $0.4000$ | PASS |
| 2D Bondi ($\gamma=1.5, t=4$) | $128\times 8$ | $\dot{M}=6.27737$, $\max|\Delta\rho|/\rho=0.071\%$ | $\dot{M}_{\rm ex}=6.28319$ ($0.093\%$) | PASS |
| Iso. wind bubble ($L_j=50$) | $128\times 32$ | slope $0.5762$, $E_{\rm coc}=596.0$ | Weaver slope $0.600$, $E_{\rm inj}=600$ | PASS |
| Collim. jet ($15^\circ, \gamma=4/3$) | $128\times 64$ | slope $0.5809$ ($[1.5,9.0]$), $E_{\rm coc}=1884.4$ | B11 slope $0.600$, $E_{\rm inj}=2000$ | PASS\* |

*(\*In `bubble_jet`, tracer head slope over $[1.5,8.0]$ is $0.5571$, $[1.5,10.0]$ is $0.6311$, and $[5,10]$ is $0.8485$ after cocoon equator reflection at $t=3.75$.)*

**Resolution convergence (`hydro_convergence.csv`):**

| Case | Grid | Cells/$\theta_j$ | $t_{\rm end}$ | $t_{\rm break}$ | $\langle\dot{M}_{\rm in}(r_0)\rangle$ | $f_{\rm in}(r_0,\theta>\theta_j)$ | $E_{\rm coc,end}$ | Rel. diff ($\dot{M}$ or $f_{\rm same}$ / $E_{\rm coc}$) |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `L300_t30_hr25` ($v_j=25$) | `96×48` | 16.0 | 3.0 | 2.70 | 2.1410 | — | 864.92 | $2.78\%$ / $2.60\%$ vs `256×128` |
| `L300_t30_hr25` ($v_j=25$) | `128×64` | 21.3 | 3.0 | 2.85 | 2.1496 | — | 866.49 | $3.20\%$ / $2.42\%$ vs `256×128` |
| `L300_t30_hr25` ($v_j=25$) | `256×128` | 42.7 | 3.0 | 2.85 | 2.0830 | — | 888.02 | reference |
| `v50_Pi69p7_t30_hr25` ($v_j=50$ choked) | `96×48` | 16.0 | 6.0 | 1.20 | 1.2513 | **0.4840** | 1973.43 | **$1.31\%$** / **$0.37\%$** vs `128×64` |
| `v50_Pi69p7_t30_hr25` ($v_j=50$ choked) | `128×64` | 21.3 | 6.0 | 1.40 | 1.2614 | **0.4904** | 1966.25 | reference |
| `v100_Pi5_t15_hr25` ($v_j=100$ choked) | `96×48` | 8.0 | 6.0 | 1.20 | 1.2204 | **0.4479** | 280.78 | **$0.25\%$** / **$0.83\%$** vs `128×64` |
| `v100_Pi5_t15_hr25` ($v_j=100$ choked) | `128×64` | 10.7 | 6.0 | 1.20 | 1.2127 | **0.4490** | 278.48 | reference |

---

## 3. Sub-Question 1 Results: Direct Threshold Brackets, Heavy-Jet Saturation & Light-Jet Choking

### 3.1 Strict Summary of Bracketed 50% Thresholds and Simulated Limits (Same Solid Angle $\theta > \theta_j$ at $r_0$)

We report 50%-suppression thresholds **only where adjacent simulations directly bracket $f_{\rm in} = 0.50$** (log-linearly interpolated between the bracketing runs); everywhere else we report strictly the simulated limits from our 46-jet-run `96×48` grid (`hydro_grid_summary.csv`):

| Velocity $v_j$ ($v_j/v_{\rm in,0}$) | $\theta_j$ | $H/R$ | $\chi_{\rm cool}$ | Status at $r_0$ ($\theta>\theta_j$) | Direct Bracket or Simulated Limit | Interp. $\Pi_{j,50}$ ($\Lambda_{E,50}$) | $\rho_j/\rho_{\rm polar}$ at bracket/limit | Note on full-angle $r_0$ & same-angle $3r_0$ |
|---|---:|---:|---:|---|---|---:|---:|---|
| 25 (50) | $15^\circ$ | 0.25 | $\infty$ | **Limit (no crossing)** | $f_{\rm same}=0.722$ at $\Pi_j=440.7$ ($L_j=10844$) | — | 32.42 | Full $r_0$: $0.717$; same $3r_0$: $0.593$ |
| 25 (50) | $30^\circ$ | 0.25 | $\infty$ | **Limit (no crossing)** | $f_{\rm same}=0.663$ at $69.7$; $0.641$ at $203.2$ | — | 1.30 / 3.80 | Full $r_0$: $0.625/0.604$; **$3r_0$ crosses at $69.7$** ($0.500\to 0.475$) |
| 25 (50) | $45^\circ$ | 0.25 | $\infty$ | **Limit (no crossing)** | $f_{\rm same}=0.655$ ($32.5$), $0.618$ ($70.6$), $0.534$ ($609.6$) | — | 0.28 / 0.60 / 5.22 | Full $r_0$ crosses in $[32.5, 70.6]$; **$3r_0$ in $[2.03, 8.13]$ ($\approx 5.4$)** |
| 25 (50) | $30^\circ$ | 0.15 | $\infty$ | **Limit (no crossing)** | $f_{\rm same}=0.628$ at $\Pi_j=270.9$ ($L_j=4000$) | — | 3.04 | Full $r_0$: $0.594$; same $3r_0$: $0.523$ |
| 25 (50) | $30^\circ$ | 0.40 | $\infty$ | **Limit (no crossing)** | $f_{\rm same}=0.553$ ($25.7$), $0.523$ ($77.2$) | — | 0.76 / 2.28 | Full $r_0$ crosses in $[25.7, 77.2]$; $3r_0$ already $0.384$ at $7.7$ |
| 25 (50) | $30^\circ$ | 0.25 | 0.1 | **Limit (no crossing)** | $f_{\rm same}=0.774$ at $\Pi_j=255.2$ ($L_j=6280$) | — | 4.77 | Full $r_0$: $0.743$; same $3r_0$: $0.655$ |
| **50 (100)** | **$30^\circ$** | **0.25** | **$\infty$** | **BRACKETED** | $\Pi_j\in[32.51, 50.00]$ ($f_{\rm same}: 0.515\to 0.474$) | **38.0** ($7.6\times 10^3$) | 0.15–0.23 | `128×64` at $69.7$: $0.490$ vs $0.484$; $0.441$ at $140.0$ |
| **50 (100)** | **$45^\circ$** | **0.25** | **$\infty$** | **BRACKETED** | $\Pi_j\in[32.51, 40.00]$ ($f_{\rm same}: 0.506\to 0.463$) | **33.5** ($6.7\times 10^3$) | 0.07–0.09 | Drops to $0.350$ at $\Pi_j=70.6$ ($3r_0$: $0.189$) |
| **50 (100)** | **$30^\circ$** | **0.40** | **$\infty$** | **BRACKETED** | $\Pi_j\in[2.00, 5.00]$ ($f_{\rm same}: 0.535\to 0.480$) | **3.6** ($7.2\times 10^2$) | 0.015–0.037 | Thick torus chokes at $\sim 10\times$ lower $\Pi_j$ |
| 50 (100) | $15^\circ$ | 0.25 | $\infty$ | **Limit (no crossing)** | $f_{\rm same}=0.611$ ($32.5$), $0.578$ ($69.7$) | — | 0.60 / 1.28 | Turns heavy ($\rho_j/\rho_p>1$) before choking at $r_0$ |
| **50 (100)** | **$30^\circ$** | **0.15** | **$\infty$** | **BRACKETED** | $\Pi_j\in[69.69, 200.03]$ ($f_{\rm same}: 0.624\to 0.430$) | **136.8** ($2.7\times 10^4$) | 0.20–0.56 | Thin disk requires $38\times$ higher $\Pi_j$ than $H/R=0.40$ |
| 50 (100) | $30^\circ$ | 0.25 | 0.1 | **Limit (no crossing)** | $f_{\rm same}=0.613$ ($69.7$), $0.633$ ($200.0$) | — | 0.33 / 0.94 | Cooling prevents choking at $r_0$ across light-jet regime |
| **100 (200)** | **$15^\circ$** | **0.25** | **$\infty$** | **BRACKETED** | $\Pi_j\in[1.00, 5.00]$ ($f_{\rm same}: 0.684\to 0.448$) | **3.5** ($1.4\times 10^3$) | 0.005–0.023 | Drops to $0.350$ at $\Pi_j=200$ (`128×64`: $0.449$; $M_j=30$: $0.463$) |
| **100 (200)** | **$30^\circ$** | **0.25** | **$\infty$** | **BRACKETED** | $\Pi_j\in[3.00, 10.00]$ ($f_{\rm same}: 0.583\to 0.464$) | **6.9** ($2.8\times 10^3$) | 0.004–0.012 | Drops to $0.390$ at $\Pi_j=32.5$ ($3r_0$: $0.257$) |

### 3.2 Physical Explanation: Why $\Pi_j$ Alone Fails and Why Heavy Jets Saturate

1. **Heavy-jet saturation at fixed $v_j = 25$:** Increasing $L_j$ at fixed $v_j=25$ raises $\rho_j/\rho_{\rm polar} \propto L_j/(\Omega_j v_j^3)$ linearly across unity. Once $\rho_j/\rho_{\rm polar} \gtrsim 0.5\text{–}1$, the jet enters the heavy ballistic regime: it drills rapidly along the pole ($t_{\rm break}=1.0\text{–}1.6\,t_{\rm ff}$), deposits a smaller fraction $(1-v_h/v_j)$ of its power into lateral shocks, and actually inflates a **narrower** tracer cocoon ($\theta_{c,\rm tr}$ shrinks from $64.7^\circ\to 45.9^\circ$ for $30^\circ$ between $L_j=300$ and $1715$, and from $55.3^\circ\to 32.8^\circ$ for $15^\circ$ between $L_j=50$ and $10844$). Consequently, extrapolating a low-$\Pi_j$ log-odds fit at fixed $v_j=25$ fails completely: same-solid-angle $f_{\rm in}(r_0)$ saturates above $0.5$ across every tested $v_j=25$ sequence (up to $\Pi_j=440.7$ for $15^\circ$, $203.2$ for $30^\circ$, and $609.6$ for $45^\circ$).
2. **Independent control by jet velocity / lightness ($v_j/v_{\rm in,0}$ and $\rho_j/\rho_{\rm polar}$):** Controlled comparisons at **identical $\Pi_j$** prove that momentum flux alone does not determine choking:
   - At $30^\circ, \Pi_j=69.7$: $v_j=25$ ($\rho_j/\rho_p=1.30$) gives $f_{\rm same}(r_0)=0.663$, whereas $v_j=50$ ($\rho_j/\rho_p=0.33$, $2\times$ higher $L_j$) drops to **$0.484$** ($\theta_{c,\rm tr}$ widens from $45.9^\circ\to 64.7^\circ$).
   - At $45^\circ, \Pi_j=70.6$: $v_j=25$ ($\rho_j/\rho_p=0.60$) gives $0.618$, whereas $v_j=50$ ($\rho_j/\rho_p=0.15$) drops to **$0.350$** ($\theta_{c,\rm tr}: 57.2^\circ\to 74.1^\circ$).
   - At $45^\circ, \Pi_j=32.5$ (both light, $\rho_j/\rho_p < 0.3$): $v_j=25$ gives $0.655$, whereas $v_j=50$ drops to **$0.506$**.
   - At $30^\circ, \Pi_j=32.5$: $v_j=50$ ($\rho_j/\rho_p=0.15$) gives $0.515$, whereas $v_j=100$ ($\rho_j/\rho_p=0.038$) drops to **$0.390$**.
   - At $15^\circ, \Pi_j=69.7$: $v_j=50$ ($\rho_j/\rho_p=1.28$) gives $0.578$, whereas $v_j=100$ ($\rho_j/\rho_p=0.32$) drops to **$0.419$** (and even surpasses the $v_j=25, L_j=10844$ run despite $37\%$ *lower* $L_j=6860$!).
3. **In-sample descriptive scaling (strictly within the 39 light-jet runs with $\rho_j/\rho_{\rm polar} < 1$, not extrapolated):** A $\Pi_j$-only log-odds fit to $f_{\rm in}(r_0,\theta>\theta_j)$ fails badly (`RMS = 0.1110`, `LOO_RMS = 0.1249`, wrong sign $b_{\sin\theta}=-0.126$). Adding $\ln(v_j/v_{\rm in,0})$ drops `RMS` to **$0.0519$** (`LOO_RMS = 0.0646`, `dof = 33`):
   $$\ln\!\left(\frac{1-f_{\rm same}}{f_{\rm same}}\right) = 0.096 + 0.359\ln\Pi_j + 1.065\ln\!\left(\frac{v_j/v_{\rm in,0}}{50}\right) + 0.481\ln(\sin\theta_j) + 1.332\ln(H/R) - 0.626\log_{10}(1+\chi_{\rm cool}^{-1}).$$
   The sensitivity to velocity ratio ($e_{v_j}=+1.065$) is $3\times$ stronger than to $\Pi_j$ alone ($a_\Pi=+0.359$), reflecting that light, high-velocity jets inject higher mechanical energy flux $\Lambda_E \propto \Pi_j (v_j/v_{\rm in})$ at lower density contrast $\rho_j/\rho_p \propto \Pi_j / (v_j/v_{\rm in})^2$.
4. **Robustness of geometry, cooling, and 3-ODE comparison:** Thin disks ($H/R=0.15$) retain substantially more inflow than thick tori ($H/R=0.40$) in both $v_j=25$ and $v_j=50$ regimes ($f_{\rm same}=0.624$ vs $0.484$ at $H/R=0.25$ and $0.414$ already at $\Pi_j=15.4$ for $H/R=0.40$ at $v_j=50$); strong cooling ($\chi_{\rm cool}=0.1$) rescues inflow above 50% ($0.613$ vs $0.484$ at $v_j=50, \Pi_j=69.7$). The 3-ODE Bromberg extension recovers exact pure B11 scaling ($0.6000, 0.6000, -0.8000$) and breakout times ($24.6\%$ median error on the 10-run subset) but misses 2D lateral bow-shock draping ($\mathrm{RMS}(f_{\rm same})=0.236$).
5. **Hyper-light energy-driven $v_j=100$ regime ($15^\circ$ vs $30^\circ$):** At $v_j=100$, both $15^\circ$ ($\Pi_{j,50}=3.5$) and $30^\circ$ ($\Pi_{j,50}=6.9$) are hyper-light ($\rho_j/\rho_p \sim 0.004\text{–}0.023$) with high specific kinetic energy ($v_j^2/2 = 5000$), so injecting the same luminosity $L_j$ through a $4\times$ narrower $15^\circ$ nozzle drives an intense inner-radius kinetic bow shock. Direct robustness tests on `v100_Pi5_t15_hr25` confirm this is neither a grid nor nozzle-pressure artifact: `128×64` gives $f_{\rm same}=0.4490$ vs $0.4479$ at `96×48` ($0.25\%$ diff, identical $t_{\rm break}=1.20$), and raising $M_j$ from $10\to 30$ ($9\times$ lower nozzle thermal pressure) shifts $f_{\rm same}$ by only $3.4\%$ ($0.4479\to 0.4633$, identical $t_{\rm break}=1.20$ and $\theta_{c,\rm tr}=70.3^\circ$). Relativistic inertia/enthalpy is nevertheless required to extrapolate this regime to $v_j \to c$.
6. **Late-time stationarity check ($t_{\rm end}=12\,t_{\rm ff}$ at $\Pi_j=69.7, 30^\circ, H/R=0.25$ ad):** Extending integration to $2\times$ longer duration shows that inflow suppression continues to deepen secularly past $t=6\,t_{\rm ff}$ as outer gas is steadily eroded: for $v_j=25$, $f_{\rm same}(r_0)$ averages $0.667$ over $[2,6]$, $0.528$ over $[6,12]$, and reaches $0.484$ at $t=12$; for light $v_j=50$, $f_{\rm same}(r_0)$ averages $0.487$ over $[2,6]$, $0.369$ over $[6,12]$, and reaches $0.317$ at $t=12$. Thus our $[2,6]\,t_{\rm ff}$ metrics characterize prompt/early-episode suppression, while longer sustained episodes deepen choking by $\sim 20\text{–}25\%$ while preserving the large heavy-vs-light jet gap.

![2D axisymmetric HLLC benchmarks and heavy-jet vs light-jet morphology](fig1_hydro_benchmarks_and_morphology.png)

*Figure 1.* (a) 1D Sod shock tube ($N=400$), (b) Weaver-like isotropic bubble & Bromberg-like collimated $15^\circ$ jet $t^{3/5}$ scaling with Sedov/Bondi summaries, (c) heavy ballistic breakout (`L1715_t30_hr25`, $v_j=25, \Pi_j=69.7, \rho_j/\rho_p=1.30$, narrow cocoon, $f_{\rm same}=0.663$), and (d) light cocoon choking (`v50_Pi70p6_t45_hr25`, $v_j=50, \Pi_j=70.6, \rho_j/\rho_p=0.15$, wide cocoon crushing equatorial inflow to $f_{\rm same}=0.350$).

![Same-solid-angle inflow survival vs Pi_j, fixed-Pi_j velocity contrast, and convergence](fig2_phase_diagram_Pi_j.png)

*Figure 2.* (a) Directly simulated same-solid-angle inflow survival $f_{\rm in}(r_0,\theta>\theta_j)$ vs $\Pi_j$ for $H/R=0.25$ adiabatic across $v_j=25$ (all stay $>0.5$), $v_j=50$ ($30^\circ, 45^\circ$ bracket $0.5$), and $v_j=100$ ($15^\circ, 30^\circ$ bracket $0.5$). (b) Real-time same-angle inflow at fixed $\Pi_j\approx 70$ contrasting heavy $v_j=25$ vs light $v_j=50$ jets. (c) Resolution convergence across `96×48 → 128×64 → 256×128` (`v25`) and `96×48 → 128×64` (`v50` choked, `1.3%` diff in $f_{\rm same}$).

---

## 4. Sub-Question 2: Recomputed Illustrative Spin-Regulated BH Growth ($z=15\to 6$)

Using Planck18 flat $\Lambda$CDM ($t(z=15)=269.2\,$Myr, $t(z=6)=929.5\,$Myr, $\Delta t=660.2\,$Myr, $t_{\rm Sal}(0.1)=45.06\,$Myr, RK4 `dt=0.05 Myr`, zero-jet Eddington error $1.03\times 10^{-12}$) and Huško et al. (2025) Eqs. (3–5, 9–12) for MAD BZ jet efficiency and spin-down, we recompute BH growth by **directly interpolating our simulated same-solid-angle $f_{\rm in}(r_0,\theta>\theta_j)$ tables** (conservatively clamped at the highest simulated $\Pi_j$, zero extrapolation). We compare **direct hydro survival** ($f_{\rm duty}=f_{\rm in,same}$) against an **episodic fallback prescription** ($t_{\rm fb}/t_{\rm ep}=3, f_{\rm leak}=0.1$, triggered **only** when directly simulated $f_{\rm in,same} < 0.50$) across velocity-matched regimes where $v_j/v_{\rm in}$ matches our 2D hydro ($50, 100, 200$):

| Illustrative Scenario ($M_0=10^4\,M_\odot$, $f_{\rm sup}=10$, $a_0=0.9$, $H/R=0.25$ ad) | Hydro $v_j$ | $(v_j/c, v_{\rm in}/c)$ | $\Pi_{\rm eq}$ ($\Pi_{j,50}$) | Mode | $a_{\rm end}$ | $f_{\rm eff,eq}$ | $t_{10^9}$ [Myr] | $z(10^9)$ |
|---|---:|---|---|---|---:|---:|---:|---:|
| `Edd_nojet` ($f_{\rm sup}=1$) | — | — | 0 (—) | no jet | 0.9980 | 1.00 | 576.3 | 6.5 |
| `SE3_nojet` ($f_{\rm sup}=3$) | — | — | 0 (—) | no jet | 0.9964 | 3.00 | 183.5 | 10.3 |
| `v25, orig. vel., 15° / 30° / 45°` | 25 | (0.10, 0.003) | 75.5 (none) | direct = fb | 0.1813 | **7.74 / 6.61 / 6.15** | **72.7 / 85.0 / 91.5** | 12.6 / 12.3 / 12.2 |
| `v25, vel.-matched, 15° / 30° / 45°` | 25 | (0.15, 0.003) | 50.3 (none) | direct = fb | 0.1813 | **7.86 / 6.77 / 6.34** | **71.6 / 83.1 / 88.8** | 12.7 / 12.4 / 12.2 |
| `v25 at 3r0, 30° / 45°` | 25 | (0.10, 0.003) | 75.5 (69.7 / 5.4) | fallback | 0.1813 | **2.75 / 1.43** | **206.7 / 395.0** | 9.9 / 7.8 |
| `v50 deep nucleus, 15° / 30° / 45°` | 50 | (0.30, 0.003) | 25.2 (— / 38.0 / 33.5) | direct = fb | 0.1813 | **6.99 / 5.30 / 5.43** | **80.8 / 109.8 / 108.7** | 12.4 / 11.7 / 11.8 |
| `v50 low-v_in, 15° / 30° / 45°` | 50 | (0.10, 0.001) | 226.5 (— / 38.0 / 33.5) | direct | 0.1813 | **5.78 / 4.41 / 3.50** | **97.1 / 127.3 / 160.7** | 12.0 / 11.4 / 10.7 |
| `v50 low-v_in, 30° / 45°` | 50 | (0.10, 0.001) | 226.5 (38.0 / 33.5) | fallback | 0.1813 | **1.78 / 1.52** | **317.7 / 371.9** | 8.5 / 8.0 |
| `v50 low-v_in, 30°, continuous f_eff` | 50 | (0.10, 0.001) | 1027.3 (38.0) | fallback | 0.6782 | **1.41** | **435.9** | 7.4 |
| `v50 low-v_in, SANE phi=10 / k=0.005, 30°` | 50 | (0.10, 0.001) | 441 / 749 (38.0) | fallback | 0.915 / 0.798 | **1.59 / 1.47** | **359.6 / 403.7** | 8.1 / 7.7 |
| `v50 low-v_in, 30°, M0=10^2 (Pop-III)` | 50 | (0.10, 0.001) | 226.5 (38.0) | fallback | 0.1813 | **1.78** | **443.4** | 7.4 |
| `v50 low-v_in, 30°, f_sup=30` | 50 | (0.10, 0.001) | 111.5 (38.0) | fallback | 0.1214 | **6.23** | **89.8** | 12.2 |
| `v100 low-v_in, 15° (direct / fb) & 30° (fb)` | 100 | (0.20, 0.001) | 113.2 (3.5 / 6.9) | direct / fb | 0.1813 | **3.87 / 1.30 / 1.42** | **145.6 / 432.4 / 397.5** | 11.0 / 7.5 / 7.7 |

**Key takeaway from recomputing the growth model:**
1. **Why the prior headline numbers and Massonneau et al. comparison are withdrawn:** Even applying only the legacy 10-run same-solid-angle refit ($\Pi_{\rm crit}=348.0, 122.3, 70.5$) shifts $f_{\rm eff}$ from $2.71\to 5.55$ at $30^\circ$ and $1.86\to 2.72$ at $45^\circ$. Using the directly simulated $v_j=25$ curves at $r_0$ (which never cross 50% suppression) shifts $f_{\rm eff}$ further to $6.61$ ($30^\circ$) and $6.15$ ($45^\circ$). The earlier $2.71\,\dot{M}_{\rm Edd}$ match to Massonneau et al. (2023)'s $2\text{–}3\,\dot{M}_{\rm Edd}$ was therefore an artifact of the untested full-angle threshold ($\Pi_{\rm crit}=69.7$) sitting just below MAD $\Pi_{\rm eq}=75.5$ with a $1.79\times$ step discontinuity.
2. **Wide physical range, not a single rate:** Depending on whether the host-nucleus velocity scaling puts MAD equilibrium below or above the light-jet choking bracket ($v_{\rm in}/c=0.003$ vs $0.001$), whether $r_0$ or $3r_0$ governs long-term feeding, whether cocoon choking triggers an episodic fallback delay ($t_{\rm fb}/t_{\rm ep}=3$) or only continuous partial suppression, and whether Huško et al. Eqs. (4) & (10) receive burst $f_{\rm supply}$ or time-averaged $f_{\rm eff}$, equilibrium $f_{\rm eff}$ spans **$1.3\text{–}7.9\,\dot{M}_{\rm Edd}$** ($t_{10^9}\approx 72\text{–}443\,$Myr). Across this entire range, collimated jets do not prevent super-Eddington growth from $10^4\,M_\odot$ seeds to $10^9\,M_\odot$ by $z=6$ if sustained $f_{\rm supply}=10$ inflow is available, while strong choking (light jets in lower-$v_{\rm in}$ halos with fallback cycles) slows growth by $3\text{–}6\times$ relative to unchoked inflow.

![Illustrative direct-hydro BH growth tracks and sensitivity across velocity and fallback regimes](fig3_duty_cycle_and_bh_growth.png)

*Figure 3.* (a) Illustrative $z=15\to 6$ BH mass tracks ($f_{\rm supply}=10, M_0=10^4\,M_\odot$, capped at $10^{10}\,M_\odot$) built strictly from directly simulated same-solid-angle hydro curves. (b) Sensitivity of equilibrium $f_{\rm eff}$ across velocity regimes $(v_j/c, v_{\rm in}/c)$, direct-hydro vs episodic-fallback duty cycle, and burst vs continuous-$f_{\rm eff}$ spin-down.

---

## 5. Limitations & Open Physics

1. **Single-parameter collapse fails:** Inflow choking depends jointly on $\Pi_j$, $v_j/v_{\rm in}$ ($\rho_j/\rho_{\rm polar}$), $\theta_j$, $H/R$, and $\chi_{\rm cool}$; non-relativistic $v_j=100$ runs probe hyper-light energy-driven cocoons ($\rho_j/\rho_p \sim 10^{-2}$) where relativistic inertia/enthalpy becomes relevant in real AGN jets.
2. **2D non-relativistic hydrodynamics:** Omits 3D kink/Kelvin–Helmholtz instabilities, jet wobble/precession (which enlarges effective $\theta_j$), MHD magnetic collimation/pressure, relativistic inertia/enthalpy, radiation trapping and photon-driven winds, Keplerian rotation/angular-momentum barriers, clumpy turbulent high-$z$ ISM, and temperature/opacity-dependent cooling.
3. **Subgrid growth-model assumptions:** The illustrative Section 4 ODE assumes constant $f_{\rm supply}$, fixed $\epsilon_r=0.1$, no host-galaxy gas exhaustion, and an uncalibrated fallback multiplier $t_{\rm fb}/t_{\rm ep}$ plus leakage $f_{\rm leak}$, while the burst ($f_{\rm supply}$) vs continuous ($f_{\rm eff}$) spin-evolution choice reverses SANE-vs-MAD ordering.

---

## 6. Reproducibility & Files

- `jet2d_hllc.cpp`: 2D axisymmetric spherical-polar HLLC solver (`g++ -O3 -fopenmp -std=c++17`, `OMP_NUM_THREADS=2`) with both full-angle and same-solid-angle ($\theta > \theta_j$) inflow diagnostics.
- `run_hydro_suite.py`: Compiles the solver, runs the 5 benchmarks (`hydro_benchmarks.json`, `bench_*.csv`), executes the complete 53-run `96×48` production grid (`hydro_grid_summary.csv`, `ts_*.csv`, `snap_*.csv`), and runs both resolution convergence tests (`hydro_convergence.csv`).
- `cocoon_and_growth.py`: Pure B11 3-ODE check, 3-ODE vs hydro check, strict bracketed 50%-threshold & simulated-limit extractor, in-sample light-jet descriptive regression, legacy 10-run same-angle diagnostic check, and direct-hydro RK4 growth ODE (`ode_and_growth_results.json`, `growth_grid.csv`).
- `make_figures.py`: Generates `fig1_hydro_benchmarks_and_morphology.png`, `fig2_phase_diagram_Pi_j.png`, and `fig3_duty_cycle_and_bh_growth.png`.
