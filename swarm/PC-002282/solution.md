# PC-002282: Can Collimated Jets Allow Rapid Black Hole Growth in High-Redshift Quasar Hosts?

**Verdict:** `partial` (2D axisymmetric non-relativistic hydrodynamic benchmark + semi-analytic cocoon model + episodic spin-regulated growth ODE; omits 3D kink/KH instabilities, MHD/magnetic collimation, radiative trapping, clumpy ISM, and cosmological inflows).

> **Metadata note:** The `PC-002282` entry in `files/problems.json` omits the `still_open` key. The open core addressed here is drawn verbatim from `statement`: determining when a collimated jet escapes while leaving enough inflow for rapid growth versus coupling strongly enough to interrupt inflow, quantifying the resulting accretion rate and duty cycle for flattened gas geometries, and assessing whether this mechanism can grow $z > 5$, $\sim 10^9\,M_\odot$ quasars.

---

## Executive Summary

1. **Custom C++/OpenMP 2D axisymmetric spherical-polar $(r,\theta)$ HLLC hydro solver (`jet2d_hllc.cpp`) validated on 4 analytic/self-similar benchmarks** (after fixing a transverse-momentum flux typo `wr.rho * unr -> wr.rho * utr` in the $S_M < 0$ branch of `hllc_flux`, nozzle CFL inclusion, and cell-center spherical area evaluation for $\dot{M}_{\rm in}$):
   - **1D Sod shock tube ($N=400, t=0.2$):** $L_1(\rho)=1.59\times 10^{-3}$, $L_1(v_x)=2.81\times 10^{-3}$, $L_1(P)=1.00\times 10^{-3}$.
   - **2D Sedov–Taylor blast wave ($128\times 16, t=0.05$):** total-energy drift $0.00\times 10^0$, $R_{\rm end}=0.3070$ (analytic $0.3117$, $1.5\%$), $R_s \propto t^{0.4086}$ (analytic $0.4000$).
   - **2D spherical Bondi accretion ($128\times 8, \gamma=1.5, t=4$):** $\dot{M}_{\rm in}=6.27737$ vs exact $6.28319$ ($0.093\%$ error), $\max|\Delta\rho|/\rho = 0.071\%$.
   - **Uniform-ambient self-similar expansion:** isotropic Weaver-like wind bubble ($128\times 32$) gives $R \propto t^{0.5762}$ (exact $0.600$, $E_{\rm coc}/E_{\rm inj}=596.0/600=99.3\%$); collimated $15^\circ$ jet ($128\times 64, \gamma=4/3$) gives $z_h \propto t^{0.5809}$ (Bromberg et al. 2011 exact $0.600$, $E_{\rm coc}/E_{\rm inj}=1884.4/2000=94.2\%$).
2. **A narrow jet escapes while sustaining equatorial inflow across a wide range of powers; choking is governed strongly by opening angle $\theta_j$, disk aspect ratio $H/R$, and radiative cooling $\chi_{\rm cool} = t_{\rm cool}/t_{\rm ff}$:**
   - Across 10 light-jet ($\rho_j/\rho_{\rm polar}=0.030\text{–}0.897$, $v_j/v_K=25$) 2D HLLC simulations plus 5 matched jet-off baselines (`96×48`, $\ge 8$ cells across $\theta_j$), the empirical log-odds fit reproduces $\langle\dot{M}_{\rm in}(r_0)\rangle/\dot{M}_{\rm off}$ to **$\mathrm{RMS}=0.0221$** ($\mathrm{RMS}=0.0283$ at $3r_0$):
     $$\ln\!\left(\frac{1-f_{\rm in}}{f_{\rm in}}\right) = 0.559 + 0.425\ln\Pi_j + 1.189\ln(\sin\theta_j) + 1.109\ln(H/R) - 0.529\log_{10}(1+\chi_{\rm cool}^{-1})$$
     where $\Pi_j \equiv F_1 / \dot{P}_{\rm eq,0} = (L_j/v_j)/(\dot{M}_{\rm eq,0}v_{\rm in,0})$.
   - **Critical $\Pi_{j,\rm crit}$ ($f_{\rm in}(r_0)=0.5$, 95% delta-method CIs for `n=10, dof=5`, `LOO_RMS=0.0535`, max leverage `0.833` at `cool01`):** **$440.7$** $[71.3, 2725.1]$ ($\theta_j=15^\circ$, extrapolation above simulated $\Pi_j=12.2$ — CI overlaps MAD $\Pi_{\rm eq}=75.5$), **$69.7$** $[33.0, 147.4]$ ($\theta_j=30^\circ$), **$26.4$** $[14.6, 47.9]$ ($\theta_j=45^\circ$) at $H/R=0.25$ adiabatic; **$264.6$** $[79.5, 880.6]$ ($H/R=0.15$) vs **$20.4$** $[8.7, 47.9]$ ($H/R=0.40$) at $\theta_j=30^\circ$; **$255.2$** $[69.9, 931.3]$ with strong cooling ($\chi_{\rm cool}=0.1$). Excluding direct nozzle blockage ($\theta\le\theta_j$, which accounts for $47.2\%$ of `L800_t45`'s $49.9\%$ suppression) leaves thin-vs-thick ($c_{H/R}: +1.109\to +1.166$) and cooling ($d_{\rm cool}: -0.529\to -0.437$) intact while moderating opening-angle scaling ($b_{\sin\theta}: 1.189\to 0.724$).
   - **Two non-trivial 2D hydro results:** (i) **Thin disks ($H/R=0.15$) retain *more* inflow than thick tori ($H/R=0.40$)** at fixed $L_j=300,\theta_j=30^\circ$ ($f_{\rm in}=0.722/0.658$ vs $0.566/0.379$ at $r_0/3r_0$), reversing the naive 1D $\Pi_j$ expectation because a thin disk presents a smaller solid angle to the wide polar cocoon shock while venting polar energy efficiently; (ii) the **3-ODE Bromberg-extended model** recovers exact B11 scaling ($0.6000,0.6000,-0.8000$) and breakout times ($24.5\%$ median error), **yet fails to capture lateral bow-shock choking** ($\theta_{c,\rm ODE}\le 35.3^\circ$ vs $32.8^\circ\text{–}87.2^\circ$ hydro; $\mathrm{RMS}(f_{\rm in})=0.280$), demonstrating why 2D hydro is required.
   - **3-level convergence (`L300_t30_hr25`, $t\le 3$):** `96×48` ($16$ cells/$\theta_j$) $\to$ `128×64` ($21$) $\to$ `256×128` ($43$) agrees within **$3.2\%$** in $\langle\dot{M}_{\rm in}(r_0)\rangle$, **$2.6\%$** in $E_{\rm coc}$, and identical **$t_{\rm break}=2.85\,t_{\rm ff}$** at `128×64` and `256×128`.
3. **Coupled to Huško et al. (2025, `arXiv:2410.09450v2`) MAD spin-down and jet efficiency (RK4, $z=15\to 6$, $\Delta t=660.2\,$Myr), rapid growth to $10^9\,M_\odot$ is achieved for narrow jets or spun-down MAD equilibria, while wide/thick/high-spin systems self-regulate to $f_{\rm eff}\approx 1.7\text{–}2.7\,\dot{M}_{\rm Edd}$:**
   - Using the parameter-free thrust ratio $\Pi_j = \epsilon_{\rm jet}/[(v_j/c)(v_{\rm in}/c)]$ ($F_{1,\rm tot}/(L_j/v_j)=0.977$ including $2.3\%$ nozzle enthalpy) with baseline $(v_j/c, v_{\rm in}/c)=(0.1, 0.003)$, supply $f_{\rm supply}=10\,\dot{M}_{\rm Edd}$ ($M_0=10^4\,M_\odot$, $a_0=0.9$, $H/R=0.25$, adiabatic), and `dt=0.05 Myr`:
     - Under **burst-mode** accretion (`f_edd_supply` in Huško+2025 Eqs. 4 & 10), a high-spin MAD seed starts with $\Pi_j=3485$ (choking even $15^\circ$), **spins down rapidly to $a_{\rm eq}=0.1813$**, and drops $\Pi_j$ by $46\times$ to **$75.5$** — right across the $30^\circ$ boundary ($\Pi_{\rm crit}=69.7$).
     - Result: **$15^\circ$** breaks out ($f_{\rm eff}=6.79$, $t_{10^9}=84.9\,$Myr, $z=12.3$); **$30^\circ$** self-regulates to **$f_{\rm eff}=2.71\,\dot{M}_{\rm Edd}$** (matching Massonneau et al. 2023's $2\text{–}3\,\dot{M}_{\rm Edd}$; $t_{10^9}=211.0\,$Myr, $z=9.9$; Pop-III $M_0=10^2\,M_\odot$: $293.6\,$Myr, $z=8.8$); **$45^\circ$** is choked ($f_{\rm eff}=1.86$, $t_{10^9}=305.7\,$Myr, $z=8.7$).
     - **Model-dependent SANE vs MAD ordering:** In burst mode (`f_edd_supply` in Eqs. 4 & 10), weak BZ torque ($\kappa=0.005$ at MAD $\phi$, or low-flux SANE $\phi_{\rm BH}=10$) fails to spin down ($a_{\rm end}=0.7983, 0.9152$), sustaining higher $\Pi_j$ ($249.7, 147.1$) and growing *slower* ($f_{\rm eff}=1.72, 2.08$; $t_{10^9}=345.3, 275.5\,$Myr) than spun-down MAD ($211.0\,$Myr). **However**, if time-averaged $f_{\rm eff}$ (rather than burst $f_{\rm supply}$) enters Eqs. (4) & (10), MAD $30^\circ$ stalls at $a_{\rm end}=0.6358, f_{\rm eff}=1.56, t_{10^9}=393.6\,$Myr and **SANE outgrows MAD** ($f_{\rm eff}=1.95\text{–}2.06, t_{10^9}=278.5\text{–}296.5\,$Myr).

---

## 1. Literature Context & Exact Novelty Delta

Only papers directly opened and verified in this work (or summarized directly from `files/problems.json` / `.tmp/` cache) are cited:

- **Bromberg et al. (2011, `arXiv:1107.1326`, Eqs. 5–6, 12–18, Table 1):** Relativistic/Newtonian collimated jet cocoon in a **static, uniform or power-law, adiabatic ($\gamma=4/3$), gravity-free, cooling-free** medium. Exact Newtonian collimated limit ($\tilde L < 1$, Eqs. 15–18 & Table 1): $\tilde L = [L_j/(\rho_a t^2\theta_0^4 c^5)]^{2/5}$, $z_h\propto t^{3/5}$, $r_c\propto t^{3/5}$, $P_c\propto t^{-4/5}$ (Eqs. 12–14 give jet cross-section, luminosity, and $\Gamma_{j1}=1/\theta_0$). **Delta:** We add polar-to-equatorial flattening $H/R$, equatorial inflow ram pressure, point-mass gravity, optically thin cooling, and direct 2D HLLC verification.
- **Regan et al. (2019, `arXiv:1811.04953`, Abstract):** Super-Eddington bipolar jets from DCBH seeds evacuate $\sim 0.1\,$pc, fail to escape the halo, cool/fall back, and yield effective $0.1\text{–}0.5\,\dot{M}_{\rm Edd}$ (growth factor $3\text{–}300$ over $500\,$Myr).
- **Massonneau et al. (2023, `arXiv:2201.08766`, Abstract, A&A 670, A180):** Isolated galaxy hydro ($12\,$pc resolution); super-Eddington jets self-regulate accretion to $2\text{–}3\,\dot{M}_{\rm Edd}$, evacuating gas to kpc scales without stopping large-scale inflow.
- **Huško et al. (2025, `arXiv:2410.09450v2`, Eqs. 1, 3–5, 9–12, Footnote 3):** Cosmological protocluster zoom-in showing subgrid jets lower final BH masses via higher feedback efficiency; lacks pc-scale cocoon-breakout vs equatorial-inflow resolution (`collimat`/`cocoon`: 0 occurrences). We extract their exact MAD BZ jet efficiency ($\kappa=0.05$, Eqs. 3–5) and spin evolution ($s_{\rm HD}+s_{\rm EM}$, Eqs. 9–12, including Footnote 3's corrected minus sign vs Ricarte et al. 2023); note Eq. (1) uses spin-dependent Novikov–Thorne $\epsilon_r(a)$, fixed here at $0.1$.
- **Quadri et al. (2025, `arXiv:2505.05556v1`)** and **Zana et al. (2025, `arXiv:2508.21114v1`)** (reviewed in `work/triage/agn.md`): High-$z$ zoom-ins with pc-scale softening/subgrid feedback that do not sweep $(\theta_j, L_j, H/R, \chi_{\rm cool})$ to derive a converged jet-escape vs inflow-choking phase boundary.
- **Source/settled references:** Volonteri (2010, `1003.4404`), Volonteri et al. (2011, `1103.5565`), Inayoshi et al. (2019, `1911.05791`), Volonteri et al. (2021, `2110.10175`).

---

## 2. Numerical Method & Validation (`jet2d_hllc.cpp`, `cocoon_and_growth.py`)

### 2.1 2D Axisymmetric Spherical-Polar HLLC Solver (`jet2d_hllc.cpp`)

Solves the compressible Euler equations with point-mass gravity, passive jet tracer $f_{\rm tr}\in[0,1]$, and exponential radiative cooling on a logarithmic radial × uniform polar grid ($r\in[r_{\rm in}, r_{\rm out}]$, $\theta\in[0,\pi/2]$ with reflection at pole and equator, representing bipolar symmetric jets). Uses Van Leer PLM reconstruction, HLLC Riemann fluxes (PVRS wave-speed estimates with Einfeldt bounds), SSP-RK2 time integration, exact finite-volume geometric pressure source terms $P(A_{r,1}-A_{r,0})/V$ and $P(A_{\theta,1}-A_{\theta,0})/V$ (zero residual for uniform pressure), diode inner sink (outside jet nozzle), and inflow-fed/outflow outer boundary.

Units: $r_0=r_{\rm in}=1$, $\rho_{\rm eq}(r_0)=1$, $GM=1 \implies v_K(r_0)=1$, $t_{\rm ff}(r_0)=1$. Flattened nucleus density and virial pressure:
$$\rho(r,\theta) = r^{-\beta}\!\left[\delta_p + (1-\delta_p)\exp\!\left(-\frac{\cos^2\theta}{2(H/R)^2}\right)\right],\quad P = \frac{\rho}{\gamma(\beta+1)r},$$
with $\beta=1.5$, $\delta_p=0.1$, $\gamma=5/3$, initial equatorial infall $v_r=-0.5\,r^{-1/2}\exp[-\cos^2\theta/(2(H/R)^2)]$, and cooling time $t_{\rm cool} = \chi_{\rm cool}\,t_{\rm ff}(r_0)/\max(\rho,10^{-4})$ toward $P_{\rm eq}=0.1\,P_{\rm init}(\rho/\rho_{\rm init})$. Jet nozzle injects two-sided luminosity $L_j$ at speed $v_j=25$, Mach number $M_j=10$, ensuring **light AGN jets** ($\rho_j/\rho_{\rm polar}=0.030\text{–}0.897$; earlier heavy-jet tests at $v_j=5\text{–}10$ produced $\rho_j/\rho_{\rm polar}=10\text{–}29$ ballistic bullets with $<13\%$ suppression and were excluded from the production grid).

**Bugs caught and fixed during validation:** (1) One-letter typo in `hllc_flux` (`sm < 0` branch used `wr.rho * unr` instead of `wr.rho * utr`), which generated spurious transverse momentum flux and blew up Bondi/Sedov; (2) CFL loop skipped ghost nozzle cells where $v_j \gg c_s$; (3) $\dot{M}_{\rm in}$ diagnostic used face area $r_e^2$ instead of cell-center area $r_c^2$ (cutting Bondi error from $2.64\%$ to $0.093\%$).

| Benchmark | Grid | Measured Metric | Analytic / Reference | Status |
|---|---|---|---|---|
| 1D Sod ($t=0.2$) | $400\times 1$ | $L_1(\rho)=1.59\times 10^{-3},\;v_x=2.81\times 10^{-3},\;P=1.00\times 10^{-3}$ | Exact Riemann | PASS |
| 2D Sedov–Taylor ($t=0.05$) | $128\times 16$ | $\Delta E/E=0.00$, $R_{\rm end}=0.3070$, slope $0.4086$ | $R_{\rm ex}=0.3117$, slope $0.4000$ | PASS |
| 2D Bondi ($\gamma=1.5, t=4$) | $128\times 8$ | $\dot{M}=6.27737$, $\max|\Delta\rho|/\rho=0.071\%$ | $\dot{M}_{\rm ex}=6.28319$ ($0.093\%$) | PASS |
| Iso. wind bubble ($L_j=50$) | $128\times 32$ | slope $0.5762$, $E_{\rm coc}=596.0$ | Weaver slope $0.600$, $E_{\rm inj}=600$ | PASS |
| Collim. jet ($15^\circ, \gamma=4/3$) | $128\times 64$ | slope $0.5809$ ($[1.5,9.0]$), $E_{\rm coc}=1884.4$ | B11 slope $0.600$, $E_{\rm inj}=2000$ | PASS\* |

*(\*Caveat on `bubble_jet`: the tracer head shows a late-time jump at $t=8\text{–}9$ where local slope spikes to $1.87\text{–}2.04$ after the cocoon hits the equator by $t=3.75$; fit over $[1.5,8.0]$ gives $0.5571$, $[1.5,10.0]$ gives $0.6311$, $[5,10]$ gives $0.8485$. Also in `jet2d_hllc.cpp`, nozzle enthalpy shifts exact thrust slightly to $F_{1,\rm kin}/(L_j/v_j)=0.9709$ and $F_{1,\rm tot}/(L_j/v_j)=0.9767$, and jet-off baselines exceed analytic $\dot{M}_{\rm eq,0}$ by $1.564, 1.394, 1.315\times$ for $H/R=0.15, 0.25, 0.40$ due to gravitational acceleration inside $r_0$.)*

### 2.2 Resolution Convergence (`L300_t30_hr25`, $t\le 3.0$)

| Grid | Cells / $\theta_j$ | $t_{\rm break}$ [$t_{\rm ff}$] | $\langle\dot{M}_{\rm in}(r_0)\rangle_{1.5\text{–}3}$ | $\langle\dot{M}_{\rm in}(3r_0)\rangle_{1.5\text{–}3}$ | $E_{\rm coc}(t=3)$ | Rel. diff $\dot{M}_{r_0}$ / $E_{\rm coc}$ vs `256×128` |
|---|---:|---:|---:|---:|---:|---|
| `96×48` | 16.0 | 2.70 | 2.1410 | 1.0416 | 864.92 | $2.78\%$ / $2.60\%$ |
| `128×64` | 21.3 | 2.85 | 2.1496 | 1.0500 | 866.49 | $3.20\%$ / $2.42\%$ |
| `256×128` | 42.7 | 2.85 | 2.0830 | 0.9764 | 888.02 | ref. ($E_{\rm inj}=900$) |

*(Note: `512×256` was not executed because at $2\times 10^6$ cell-updates/s on the 2-core cap it requires $\sim 21\,$min even for $t=1.5, r_{\rm out}=10$.)*

### 2.3 Semi-Analytic 3-ODE Cocoon Check & RK4 Verification (`cocoon_and_growth.py`)

- **Pure Bromberg+2011 limit** (uniform, static, $\gamma=4/3$, $\tilde L_N \ll 1$): $z_h\propto t^{0.6000}$, $r_c\propto t^{0.6000}$, $P_c\propto t^{-0.8000}$ (exact to 4 decimal places).
- **ODE tolerance convergence** (`RK45`, unclamped `rtol=1e-5, 1e-7, 1e-9` with linearly interpolated `t_break`): `f_in_geom = 1.0` unchanged (`rel_err = 0.0`, because the 3-ODE cocoon stays narrow and never crosses the equatorial disk; note earlier `RK23`/`max(rtol,1e-6)` clamp and grid-snapped `t_break` have been fixed).
- **RK4 growth solver:** zero-jet Eddington limit error $1.03\times 10^{-12}$. Regan+2019 check ($0.1\text{–}0.5\,\dot{M}_{\rm Edd}$, $500\,$Myr): factor $2.72\text{–}147.6$ ($\epsilon_r=0.1$) or $3.03\text{–}257.1$ ($\epsilon_r=0$) vs published $3\text{–}300$.
- **RK4 timestep convergence (all production runs now use `dt_myr=0.05`):**
  - `f_sup=10` (`SE10_MAD_t30_hr25`, uncapped): `dt=2.0` exceeds explicit stability ($a_{\rm end}=0.2233$, $\log_{10}M=31.335$); for `dt <= 1.0`, $a_{\rm end}=0.181318$ to all 6 digits and `rel_err(M_end)` $= 1.66\%, 0.34\%, 0.12\%$ (`dt=1.0, 0.5, 0.25` vs `0.1`).
  - **`f_sup=30` (`growth_grid` `th=30°, H/R=0.25, chi=0.5`, fixing Pass 1 instability):** `dt=0.5` was unstable ($a_{\rm end}=0.2024$, $t_{10^9}=36.61\,$Myr, `log10 M=96.30`); for `dt <= 0.25`, $a_{\rm end}=0.121379$ to all 6 digits, $f_{\rm eff,eq}=18.8104$, $t_{10^9}=30.67\,$Myr, and `rel_err(M_end)` $= 2.58\times 10^{-4}$ (`dt=0.25`), $4.69\times 10^{-3}$ (`0.1`), $2.59\times 10^{-4}$ (`0.05` vs `0.02`). All 9 `f_sup=30, M_0=10^4` rows in `growth_grid.csv` now reach $a_{\rm end}=0.1214$ with monotonic $H/R$ ordering ($t_{10^9}=21.48<23.95<27.84$ at $15^\circ$; $25.33<30.67<67.45$ at $30^\circ$; $28.93<36.92<98.01$ at $45^\circ$).

---

## 3. Sub-Question 1 Results: Polar Breakout vs Lateral Cocoon Choking

All 10 jet runs (`96×48`, $r_{\rm in}=1, r_{\rm out}=25, v_j=25, t_{\rm end}=6.0$) are normalized against their matched jet-off control (`off_hr015`: $\dot{M}_{r_0}=1.8474$, `off_hr025`: $2.7433$, `off_hr040`: $4.0910$, `off_hr025_c05`: $3.1915$, `off_hr025_c01`: $3.5261$) averaged over $t\in[2,6]\,t_{\rm ff}$:

| Run | $L_j$ | $\theta_j$ | $H/R$ | $\chi_{\rm cool}$ | $\Pi_j$ | $\rho_j/\rho_p$ | $t_{\rm brk}$ | $\theta_{c,\rm tr}$ | $f_{\rm in}(r_0)$ | $f_{\rm in}(3r_0)$ | $f_{\rm end}(r_0)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `L10_t15_hr25` | 10 | $15^\circ$ | 0.25 | $\infty$ | 0.41 | 0.030 | 3.20 | $45.9^\circ$ | **0.954** | 0.917 | 0.921 |
| `L50_t15_hr25` | 50 | $15^\circ$ | 0.25 | $\infty$ | 2.03 | 0.150 | 3.20 | $55.3^\circ$ | **0.905** | 0.852 | 0.841 |
| `L300_t15_hr25` | 300 | $15^\circ$ | 0.25 | $\infty$ | 12.19 | 0.897 | 1.80 | $32.8^\circ$ | **0.822** | 0.753 | 0.738 |
| `L50_t30_hr25` | 50 | $30^\circ$ | 0.25 | $\infty$ | 2.03 | 0.038 | 4.60 | $66.6^\circ$ | **0.809** | 0.671 | 0.730 |
| `L300_t30_hr25` | 300 | $30^\circ$ | 0.25 | $\infty$ | 12.19 | 0.228 | 2.80 | $64.7^\circ$ | **0.696** | 0.579 | 0.626 |
| `L800_t45_hr25` | 800 | $45^\circ$ | 0.25 | $\infty$ | 32.51 | 0.278 | 2.60 | $62.8^\circ$ | **0.501** | **0.414** | **0.404** |
| `L300_t30_hr15` | 300 | $30^\circ$ | 0.15 | $\infty$ | 20.32 | 0.228 | 2.80 | $74.1^\circ$ | **0.722** | 0.658 | 0.663 |
| `L300_t30_hr40` | 300 | $30^\circ$ | 0.40 | $\infty$ | 7.72 | 0.228 | 3.00 | $60.9^\circ$ | **0.566** | **0.379** | 0.507 |
| `L300_t30_cool05` | 300 | $30^\circ$ | 0.25 | 0.5 | 12.19 | 0.228 | 2.80 | $72.2^\circ$ | **0.770** | 0.657 | 0.728 |
| `L300_t30_cool01` | 300 | $30^\circ$ | 0.25 | 0.1 | 12.19 | 0.228 | 2.80 | $87.2^\circ$ | **0.767** | 0.700 | 0.737 |

**Empirical log-odds fit (`n=10`, 5 parameters, 5 dof; max leverage `0.833` at `L300_t30_cool01`):**
- At **$r_0$** (in-sample $\mathrm{RMS}=0.0221$, **`LOO_RMS=0.0535`**): $(c_0, a_\Pi, b_{\sin\theta}, c_{H/R}, d_{\rm cool}) = (0.559, 0.425, 1.189, 1.109, -0.529)$. Delta-method 95% CIs on $\Pi_{\rm crit}(f_{\rm in}=0.5)$: $15^\circ$: $440.7\,[71.3, 2725.1]$ (overlaps MAD $\Pi_{\rm eq}=75.5$!), $30^\circ$: $69.7\,[33.0, 147.4]$, $45^\circ$: $26.4\,[14.6, 47.9]$, $H/R=0.15$: $264.6\,[79.5, 880.6]$, $H/R=0.40$: $20.4\,[8.7, 47.9]$, $\chi_{\rm cool}=0.1$: $255.2\,[69.9, 931.3]$.
- At **$3r_0$** (in-sample $\mathrm{RMS}=0.0283$, **`LOO_RMS=0.0661`**): $(c_0, a_\Pi, b_{\sin\theta}, c_{H/R}, d_{\rm cool}) = (1.936, 0.336, 1.365, 1.491, -0.634)$.
- **Nozzle-solid-angle blockage caveat (`j <= j_jet_max`):** In `jet2d_hllc.cpp`, `L_j > 0` excludes the jet nozzle cells from `Mdot_in_r0` while `off_*` integrates $0\text{–}90^\circ$. This measures total accretion fraction, not purely lateral cocoon disruption. Independent verification on the 5 jet-off controls (`work/verify/PC-002282/report.md`) shows `off(>45°)/off_full = 0.7645` (`47.2%` of `L800_t45`'s $49.9\%$ suppression is direct nozzle blockage; `f_in(>45°) = 0.6552`), `off(>30°)/off_full = 0.9279–0.9605`, and `off(>15°)/off_full = 0.9856–0.9932`. Refitting on $\theta > \theta_j$ moderates $b_{\sin\theta}$ ($1.189\to 0.724$) and shifts $\Pi_{\rm crit}(45^\circ): 26.4\to 70.6$, $30^\circ: 69.7\to 122.4$, $15^\circ: 440.7\to 348.3$, while leaving thin-vs-thick ($c_{H/R}: +1.109\to +1.166$) and cooling ($d_{\rm cool}: -0.529\to -0.437$) robust.
- Note: Expressing the fit directly in $L_j$ (instead of $\Pi_j = F_1/\dot{P}_{\rm eq,0}$, which divides by $H/R$) shifts $c_{H/R}$ from $+1.109$ to $+0.689$ ($r_0$) and $+1.491$ to $+1.159$ ($3r_0$): **even at fixed $L_j$, thin disks preserve significantly more inflow than thick tori.**
- **3-ODE comparison:** With calibrated $(c_{\rm col},\eta_{\rm inj})=(0.70,0.80)$, the 3-ODE model reproduces breakout times to $24.6\%$ median relative error, yet predicts $\theta_{c,\rm ODE}\le 35.3^\circ$ and $f_{\rm in,ODE}\ge 0.987$ for all 10 runs ($\mathrm{RMS}=0.280$) because its scalar lateral velocity at $\theta_{\rm eff}$ misses 2D bow-shock draping around the equatorial disk.

![2D axisymmetric HLLC benchmarks and breakout vs choking morphology](fig1_hydro_benchmarks_and_morphology.png)

*Figure 1.* (a) 1D Sod shock tube ($N=400$), (b) Weaver-like isotropic bubble & Bromberg-like collimated $15^\circ$ jet $t^{3/5}$ scaling plus Sedov/Bondi annotations, (c) `L50_t15_hr25` polar breakout leaving equatorial disk intact, and (d) `L800_t45_hr25` wide cocoon crushing equatorial inflow (white/pink contours: tracer $f_{\rm tr}=0.05, 0.5$).

![Breakout-vs-choking phase diagram, time evolution, and convergence](fig2_phase_diagram_Pi_j.png)

*Figure 2.* (a) Inflow survival $f_{\rm in}$ vs $\Pi_j$: 2D HLLC points (vertical bars show $r_0\to 3r_0$) and log-odds fit curves ($\mathrm{RMS}=0.022$). (b) $\dot{M}_{\rm in}(3r_0)$ normalized to the *common adiabatic* baseline `off_hr025` (so the cooled $\chi=0.1$ curve reflects both reduced cocoon pressure and enhanced disk infall; matched-baseline `f_in_supp_3r0=0.700` vs adiabatic `0.579` is listed in Table above). (c) 3-level convergence across `96×48`, `128×64`, and `256×128`.

---

## 4. Sub-Question 2 Results: Episodic Duty Cycle & $z=15\to 6$ BH Growth

Using Planck-like flat $\Lambda$CDM ($H_0=67.4\,\mathrm{km\,s^{-1}\,Mpc^{-1}}, \Omega_m=0.315$), $t(z=15)=269.2\,$Myr and $t(z=6)=929.5\,$Myr ($\Delta t=660.2\,$Myr), with pure-H $t_{\rm Sal}(0.1)=45.05\,$Myr (Huško+2025 Eq. 1 uses spin-dependent $\epsilon_r(a)$, fixed here at $0.1$). In physical units, the parameter-free jet thrust to equatorial inflow momentum ratio (neglecting the $2.3\%$ nozzle enthalpy term) is:
$$\Pi_j = \frac{\epsilon_{\rm jet}(a, f_{\rm Edd})}{(v_j/c)\,(v_{\rm in}/c)}.$$
Above $\Pi_{j,\rm crit}(\theta_j, H/R, \chi_{\rm cool})$, choking triggers an episodic fallback delay $t_{\rm fb}/t_{\rm ep}=3$ with residual leakage $f_{\rm leak}=0.1$ (introducing an abrupt $1.79\times$ step $f_{\rm duty}: 0.500\to 0.280$ at $\Pi_j=\Pi_{\rm crit}$; equilibrium `SE10_MAD_t30` sits strictly above at $\Pi_j=75.5>69.7$). The baseline table feeds burst-mode $f_{\rm supply}$ into Huško+2025 Eqs. (4) & (10) (valid for on/off bursts where active accretion runs at $f_{\rm supply}$); the continuous-$f_{\rm eff}$ alternative is reported below it. Inside Eq. (11) $s_{\rm EM}=-\mathrm{sgn}(a)\epsilon_{\rm EM}[1/(k|\Omega_H|)-2|a|]$, $|a|$ and $|\Omega_H|$ ensure electromagnetic spin-down toward $a=0$ for both spin signs.

| Scenario ($M_0=10^4\,M_\odot$, $f_{\rm supply}=10$, $a_0=0.9$, `dt=0.05 Myr`) | $\Pi_j: 0\to\mathrm{end}$ | $\Pi_{\rm crit}(r_0)$ | $a_{\rm end}$ | $f_{\rm duty,eq}$ | $f_{\rm eff,eq}$ | $t_{10^9}$ [Myr] | $z(10^9)$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Edd_nojet` ($f_{\rm sup}=1$) | 0 | — | 0.9980 | 1.000 | 1.00 | 576.3 | 6.5 |
| `SE3_nojet` ($f_{\rm sup}=3$) | 0 | — | 0.9964 | 1.000 | 3.00 | 183.5 | 10.3 |
| `MAD 15°, H/R=0.25` | 3484.6 $\to$ 75.5 | 440.8\* | 0.1813 | 0.679 | **6.79** | **84.9** | 12.3 |
| `MAD 30°, H/R=0.25` | 3484.6 $\to$ 75.5 | 69.7 | 0.1813 | 0.271 | **2.71** | **211.0** | 9.9 |
| `MAD 45°, H/R=0.25` | 3484.6 $\to$ 75.5 | 26.4 | 0.1813 | 0.186 | **1.86** | **305.7** | 8.7 |
| `MAD 30°, M0=10^2` (Pop-III) | 3484.6 $\to$ 75.5 | 69.7 | 0.1813 | 0.271 | 2.71 | 293.6 | 8.8 |
| `MAD 30°, chi_cool=0.1` | 3484.6 $\to$ 75.5 | 255.2 | 0.1813 | 0.626 | **6.26** | **92.7** | 12.1 |
| `MAD 30°, H/R=0.15` (thin) | 3484.6 $\to$ 75.5 | 264.6 | 0.1813 | 0.630 | **6.30** | **92.1** | 12.2 |
| `MAD 30°, H/R=0.40` (thick) | 3484.6 $\to$ 75.5 | 20.4 | 0.1813 | 0.170 | **1.70** | **332.9** | 8.3 |
| `Weak BZ kappa=0.005, 30°` | 348.5 $\to$ 249.7 | 69.7 | 0.7983 | 0.172 | **1.72** | **345.3** | 8.2 |
| `Low-flux SANE phi=10, 30°` | 136.4 $\to$ 147.1 | 69.7 | 0.9152 | 0.208 | **2.08** | **275.5** | 9.0 |
| `MAD 30°, f_sup=30` | 4104.7 $\to$ 37.2 | 69.7 | **0.1214** | **0.566** | **16.99** | **34.2** | **13.8** |

*(\*Extrapolated from $\Pi_j \le 12.2$; 95% CI $[71.3, 2725.1]$ overlaps MAD $\Pi_{\rm eq}=75.5$.)*

**Alternative continuous-throttling sensitivity (`f_eff` instead of `f_supply` in Huško+2025 Eqs. 4 & 10):**
- `MAD 15°`: $a_{\rm end}=0.2240, \Pi_j=104.1, f_{\rm eff}=6.49, t_{10^9}=92.0\,$Myr ($z=12.2$).
- `MAD 30°`: $a_{\rm end}=0.6358, \Pi_j=340.8, f_{\rm eff}=1.56, t_{10^9}=393.6\,$Myr ($z=7.8$) — **flips below both SANE variants!**
- `MAD 45°`: $a_{\rm end}=0.7276, \Pi_j=339.0, f_{\rm eff}=1.25, t_{10^9}=489.7\,$Myr ($z=7.0$).
- `Weak BZ kappa=0.005, 30°`: $a_{\rm end}=0.9587, \Pi_j=151.0, f_{\rm eff}=2.06, t_{10^9}=278.5\,$Myr ($z=9.0$).
- `Low-flux SANE phi=10, 30°`: $a_{\rm end}=0.9475, \Pi_j=175.2, f_{\rm eff}=1.95, t_{10^9}=296.5\,$Myr ($z=8.8$).

**Sensitivity sweeps around `MAD 30°, H/R=0.25`:**
- $v_j/c \in \{0.03, 0.1, 0.3\} \implies f_{\rm eff,eq} = \{1.72, 2.71, 6.07\}$, $t_{10^9}=\{330.4, 211.0, 96.0\}\,$Myr.
- $v_{\rm in}/c \in \{0.001, 0.003, 0.01\} \implies f_{\rm eff,eq} = \{1.78, 2.71, 6.17\}$, $t_{10^9}=\{319.2, 211.0, 94.3\}\,$Myr.
- $t_{\rm fb}/t_{\rm ep} \in \{1, 3, 10\} \implies f_{\rm eff,eq} = \{3.89, 2.71, 1.70\}$, $t_{10^9}=\{147.3, 211.0, 333.1\}\,$Myr.
- $f_{\rm leak} \in \{0.0, 0.1, 0.3\} \implies f_{\rm eff,eq} = \{1.90, 2.71, 4.33\}$, $t_{10^9}=\{323.6, 211.0, 130.5\}\,$Myr.
- $\kappa_{\rm BZ} \in \{0.005, 0.02, 0.05\} \implies a_{\rm end}=\{0.798, 0.451, 0.181\}$, $f_{\rm eff,eq}=\{1.72, 1.73, 2.71\}$ (plateau below $\kappa\approx 0.03$ where higher retained spin offsets lower $\kappa$!).

Note: Uncapped $660\,$Myr growth at constant $f_{\rm supply}=10$ reaches unphysical runaway masses ($\sim 10^{36}\,M_\odot$) because host-galaxy gas exhaustion and quenching are omitted; physically meaningful outputs are $t_{10^9}$, $z(10^9)$, and `growth_100myr` (plotted capped at $10^{10}\,M_\odot$).

![Episodic duty cycle, spin-down self-regulation, and z=15->6 BH growth](fig3_duty_cycle_and_bh_growth.png)

*Figure 3.* (a) Mass growth tracks ($z=15\to 6$, capped at $10^{10}\,M_\odot$ for display) contrasting Eddington no-jet, MAD $15^\circ/30^\circ/45^\circ$, strong cooling, weak BZ ($\kappa=0.005$), true low-flux SANE ($\phi_{\rm BH}=10$), and Pop-III $10^2\,M_\odot$ seeds. (b) Huško+2025 spin trajectories showing rapid convergence to $a_{\rm eq}=0.12\text{–}0.18$ for MAD vs retained high spin for weak-BZ/SANE.

---

## 5. Limitations & Weakest Step

1. **Weakest step — extrapolation, nozzle-blockage & burst-mode assumptions:** The 10-run HLLC grid spans $\Pi_j \in [0.41, 32.51]$ (5 fit params, 5 dof; `LOO_RMS=0.0535`, max leverage `0.833` at `cool01`), so $\Pi_{\rm crit}(15^\circ)=440.7\,[71.3,2725.1]$ (overlapping $\Pi_{\rm eq}=75.5$) and the high-spin transient ($\Pi_0=3485$) extrapolate far outside the simulated range; $47.2\%$ of `L800_t45`'s $49.9\%$ suppression at $r_0$ is direct nozzle-angle blockage (`theta<=45°`, though $c_{H/R}$ and $d_{\rm cool}$ remain robust); the `f_edd_supply` vs `f_eff` choice in Huško+2025 Eqs. (4) & (10) reverses the SANE-vs-MAD ranking; and the episodic fallback multiplier $t_{\rm fb}/t_{\rm ep}\in[1,10]$ (with a $1.79\times$ step at $\Pi_j=\Pi_{\rm crit}$) plus $f_{\rm leak}\in[0,0.3]$ span $\sim 3.6\times$ in $t_{10^9}$.
2. **2D axisymmetry & missing physics:** Suppresses 3D kink/Kelvin–Helmholtz instabilities, jet wobble/precession (which enlarges effective $\theta_j$ toward the choked $45^\circ$ regime), magnetic fields/collimation, relativistic dynamics ($v_j\ll c$ here), radiation trapping/photon-driven winds, angular momentum/Keplerian disk support, and clumpy turbulent high-$z$ ISM.
3. **Cooling law & resolution:** Optically thin $t_{\rm cool}\propto \rho^{-1}$ omits temperature-dependent line/Compton/free-free physics and opacity trapping; `512×256` was skipped under the 2-core cap.
4. **Reconciling literature:** In our framework, Regan et al. (2019)'s $0.1\text{–}0.5\,\dot{M}_{\rm Edd}$ corresponds to low nuclear binding / long halo fallback / wide effective coupling ($v_{\rm in}/c\ll 0.003$, $t_{\rm fb}/t_{\rm ep}\gg 10$), whereas Massonneau et al. (2023)'s $2\text{–}3\,\dot{M}_{\rm Edd}$ matches our baseline spun-down MAD $30^\circ$ result ($f_{\rm eff}=2.71$), and Huško et al. (2025)'s lower BH masses with jets reflect the $3\text{–}10\times$ reduction relative to an unchoked super-Eddington supply (`f_eff = 1.7–2.7` vs `f_sup = 10`).

---

## 6. Reproducibility & Files in `work/PC-002282/`

- `jet2d_hllc.cpp`: 2D axisymmetric spherical-polar HLLC solver (`g++ -O3 -fopenmp -std=c++17`).
- `run_hydro_suite.py`: Compiles solver, summarizes 4 benchmarks (`hydro_benchmarks.json`), runs 15-run `96×48` grid (`hydro_grid_summary.csv`), and runs 3-level convergence (`hydro_convergence.csv`); total runtime **12.55 min** at `OMP_NUM_THREADS=2`.
- `cocoon_and_growth.py`: Pure B11 3-ODE check (`RK45`, unclamped `rtol`), ODE-vs-hydro calibration, HLLC log-odds regression with `LOO_RMS`/leverage/95% CIs, RK4 $z=15\to 6$ growth grid (`dt_myr=0.05`, `growth_grid.csv`), `f_eff` alternative and parameter sensitivity sweeps (`ode_and_growth_results.json`, `ode_phase_grid.csv`); runtime **66.8 s** on 1 core.
- `make_figures.py`: Generates `fig1_hydro_benchmarks_and_morphology.png`, `fig2_phase_diagram_Pi_j.png`, `fig3_duty_cycle_and_bh_growth.png`.
- Compact snapshots & timeseries: `bench_*.csv`, `ts_*.csv`, `snap_breakout.csv`, `snap_trans.csv`, `snap_trans_128x64.csv`, `snap_choked.csv` (total directory ~1.5 MB).
