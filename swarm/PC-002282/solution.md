# PC-002282: Can Collimated Jets Allow Rapid Black Hole Growth in High-Redshift Quasar Hosts?

**Verdict:** `partial` (2.5D axisymmetric non-relativistic hydrodynamic simulations of collimated jets in an exact rotationally + pressure-supported self-similar accreting flattened disk + semi-analytic cocoon check + instantaneous MAD/SANE thrust mapping; omits 3D kink/KH instabilities, MHD collimation, relativistic dynamics, radiation trapping, clumpy ISM, and self-consistent cosmological fallback/gas-exhaustion cycles; 660 Myr extrapolated BH mass-growth rates are withdrawn).

---

## Executive Summary

1. **Exact 2.5D axisymmetric rotationally + pressure-supported flattened disk solver (`jet2d_hllc.cpp`):**
   - **Why the Round-1 ambient failed:** In a non-rotating spherical potential $\Phi(r)=-GM/r$, a flattened density/pressure profile has an uncompensated polar pressure gradient $\partial_\theta P$ (and zero-gradient inner diode BC kills radial pressure support), causing equatorial density near $r_0$ to collapse from $0.97\to 0.32$ ($t=2$) $\to 0.17$ ($t=6$, below $0.35$ at $46^\circ$) for $H/R=0.25$ and making $H/R=0.15$ nearly isotropic by $t=2$.
   - **Exact rotating-disk + polar-corona equilibrium:** We extended `jet2d_hllc.cpp` to 2.5D $(r,\theta,\phi)$ axisymmetric HLLC hydrodynamics with conservative angular-momentum advection ($L_\phi = \rho r\sin\theta\,v_\phi$), Strang-split implicit tridiagonal $r\phi$ shear viscosity ($\nu(r) = \frac{2}{3}u_0\sqrt{GM r}$, local viscous heat radiated away while jet/cocoon shock heating remains adiabatic), self-similar inner power-law diode BCs, and cooling equilibrium $T_{\rm eq}=T_{\rm init}$. All 5 analytic benchmarks pass unchanged (`Sod` $L_1=(1.59, 2.81, 1.00)\times 10^{-3}$; `Sedov` $\Delta E/E=0.00$, $R_s\propto t^{0.4086}$; `Bondi` $\gamma=1.5$ $\dot{M}$ error $0.093\%$; isotropic bubble $t^{0.5753}$; collimated $15^\circ$ jet $t^{0.5809}$).
   - **Verified disk-structure maintenance through $t=40\,t_{\rm ff}$:** Across all 5 matched jet-off controls (`H/R = 0.15, 0.25, 0.40`; adiabatic & $\chi_{\rm cool}=0.5, 0.1$), equatorial density and accretion rate remain steady over $t\in[0,20]\,t_{\rm ff}$ and stay strongly flattened through $t=40\,t_{\rm ff}$: for $H/R=0.25$ adiabatic, $\rho_{\rm eq}(r_0)=0.973\to 0.974$ ($t=12, 20$) $\to 0.935$ ($t=40$), $\rho_{\rm eq}/\rho_{45^\circ}=8.89\to 8.80$ ($t=20$) $\to 8.34$ ($t=40$), and $\dot{M}_{\rm off}(r_0)=1.2445\to 1.2329$ ($t=20$, $0.9\%$) $\to 1.2287$ ($t=40$, $1.3\%$); for $H/R=0.15$, $\rho_{\rm eq}/\rho_{45^\circ}=9.95\to 9.75$ ($t=20$) $\to 9.61$ ($t=40$); for $H/R=0.40$, $\rho_{\rm eq}/\rho_{45^\circ}=2.64\to 2.64$ ($t=20$) $\to 2.65$ ($t=40$); for $\chi_{\rm cool}=0.1$, $\dot{M}_{\rm off}$ holds to $0.04\%$ and $\rho_{\rm eq}/\rho_{45^\circ}=8.89$ unchanged through $t=40$.
2. **Revised 33-run rotating-disk hydro suite (`96×48`, $t_{\rm end}=20\,t_{\rm ff}$ with 8 key runs extended to $t_{\rm end}=40\,t_{\rm ff}$, same-solid-angle $\theta>\theta_j$ inflow metric):**
   - **Multi-stage temporal evolution & window dependence:** Extending beyond $[2,6]\,t_{\rm ff}$ reveals a physical multi-stage response on the rotating disk: prompt breakout ($[2,6]$), cocoon back-reaction dip ($[6,12]$), post-breakout inner-disk recovery ($[12,20]$), and multi-orbital ($T_{\rm orb}(3r_0)\approx 33\,t_{\rm ff}$) oscillations plus advected outer-disk depletion over $[20,40]$. Resolution convergence (`96×48` $\to$ `128×64`) agrees to $2.5\%$ in $[6,12]$ and $[12,20]$ for heavy $v_j/v_{\rm in}=50$ ($30^\circ, \Pi_j=69.7$) and $1.8\%/5.5\%$ in $[2,6]/[6,12]$ for light $v_j/v_{\rm in}=100$; extending $r_{\rm out}=25\to 50$ (`118×48`) on $45^\circ, \Pi_j=203.2$ agrees to $\le 0.21\%$ across every window through $t=40\,t_{\rm ff}$, confirming the late-time evolution is physical rather than an outer-boundary artifact.
   - **Narrowed heavy-jet survival vs wide-angle late-time choking ($v_j/v_{\rm in,0}=50$, $v_j=12.5$):**
     - **Narrow heavy jets ($15^\circ, H/R=0.25$ ad) genuinely settle unchoked:** At $\Pi_j=440.7$ ($\rho_j/\rho_p=41.0$), same-angle $f_{\rm in}(r_0)$ settles to **$0.646$ ($[20,30]$) and $0.640$ ($[30,40]$)** (minimum across all windows $0.628$ in $[6,12]$).
     - **Moderate $30^\circ$ heavy jets ($H/R=0.25$ ad) remain $>0.50$ through $t=40$, with slow late drift:** At $\Pi_j=69.7$ ($\rho_j/\rho_p=1.65$), $f_{\rm same}=0.756, 0.594, 0.671, 0.611, 0.527$ across $[2,6], [6,12], [12,20], [20,30], [30,40]$ (and $0.645$ in $[12,20]$ at $\Pi_j=203.2$). Notably, the lighter $\Pi_j=12.2$ run ($\rho_j/\rho_p=0.29$) dips *lower* ($0.489$ in $[6,12]$) than heavy $\Pi_j=69.7$ ($0.594$), demonstrating non-monotonic heavy-jet decoupling.
     - **Wide $45^\circ$ heavy jets do NOT stay unchoked at late time:** We explicitly withdraw the universal heavy-jet non-choking claim. At $45^\circ, H/R=0.25$, both $\Pi_j=70.6$ and $\Pi_j=203.2$ dip below $0.50$ in $[6,12]$ ($0.466, 0.450$), rebound to $0.598$ in $[12,20]$, and fall again to **$0.496$** and **$0.426$** in $[30,40]$ (verified to $0.21\%$ at $r_{\rm out}=50$).
   - **Light jets ($v_j/v_{\rm in,0}=100$, $v_j=25$) choke more strongly across every window at identical $\Pi_j$:**
     - At $30^\circ, H/R=0.25$ ad, $\Pi_j=69.7$ ($\rho_j/\rho_p=0.41$) sits $10\text{–}17$ percentage points below the heavy $v_j/v_{\rm in}=50$ run across every window ($0.642, 0.423, 0.544, 0.491, 0.429$ across $[2,6]\to[30,40]$), bracketing $50\%$ suppression in $\Pi_j\in[32.5, 69.7]$ over $[6,12]$ ($\Pi_{50}=46.2$) and $[6,20]$ ($\Pi_{50}=65.8$) and in $[69.7, 140.0]$ over $[12,20]$ ($\Pi_{50}=121.6$).
     - At $45^\circ, H/R=0.25$ ad, $\Pi_j=70.6$ ($\rho_j/\rho_p=0.19$) stays **below $0.50$ in every single window through $t=40$** ($0.431, 0.375, 0.453, 0.476, 0.380$), bracketing $50\%$ against $\Pi_j=12.2$ in $[12.2, 70.6]$ ($\Pi_{50}=38.6$ in $[6,12]$, $31.4$ in $[12,20]$, $36.3$ in $[6,20]$).
     - At $v_j/v_{\rm in,0}=200$ ($v_j=50$), hyper-light $15^\circ$ jets ($\rho_j/\rho_p=0.01\text{–}0.03$) drop below $0.50$ in $[12,20]$ already at $\Pi_j=1.0$ ($0.449$) and $5.0$ ($0.489$) after staying $>0.69$ over $[2,12]$.
   - **Disk thickness ($H/R$) and radiative cooling ($\chi_{\rm cool}$) confirmed on the steady rotating disk:**
     - **Thin vs thick disks ($30^\circ$ ad):** At $v_j/v_{\rm in}=50$, thin $H/R=0.15$ stays $\ge 0.59$ up to $\Pi_j=270.9$ ($0.695$ in $[12,20]$, $0.658$ in $[6,20]$), whereas thick $H/R=0.40$ chokes below $0.50$ already at $\Pi_j=7.7$ ($0.425$ in $[12,20]$, $0.481$ in $[6,20]$) and oscillates strongly at $\Pi_j=25.7$ ($0.465, 0.459, 0.709, 0.492$ across $[6,12]\to[30,40]$). At $v_j/v_{\rm in}=100$, thick $H/R=0.40$ drops to $0.405$ in $[12,20]$ at $\Pi_j=15.4$, whereas thin $H/R=0.15$ requires $\Pi_j=200$ to choke ($0.445, 0.468, 0.441$ across $[2,6]\to[12,20]$).
     - **Strong cooling ($\chi_{\rm cool}=0.1$):** Prevents mean choking at $30^\circ$ in both velocity regimes ($[6,20]$ mean $0.845$ at $v_j/v_{\rm in}=50, \Pi_j=69.7$ and $0.888$ at $v_j/v_{\rm in}=100, \Pi_j=69.7$), though the $t=40$ trace reveals large-amplitude episodic shell-collapse oscillations ($f_{\rm same}$ swinging between $\sim 0.16$ and $\sim 1.19$, window means $0.586\text{–}1.191$).
3. **Withdrawal of 660 Myr extrapolated BH growth rates:** Because our $t=40\,t_{\rm ff}$ rotating-disk runs demonstrate that strongly coupled adiabatic and cooled regimes continue to oscillate or drift on multi-orbital timescales rather than settling to a constant asymptotic duty cycle, we **remove the 660 Myr cosmological BH growth ODE rates and `growth_grid.csv`** that applied short-window survival fractions over $z=15\to 6$. Instead, Section 4 maps instantaneous high-$z$ MAD/SANE jet efficiencies (Huško et al. 2025) into our dimensionless $(\Pi_j, v_j/v_{\rm in})$ plane to identify which nuclear regimes sit in the prompt-escape vs cocoon-coupled zones.

---

## 1. Literature Context & Scope

- **Bromberg et al. (2011, `arXiv:1107.1326`, Eqs. 5–6, 12–18, Table 1):** Collimated cocoon propagation in static, uniform/power-law, adiabatic, gravity-free, cooling-free media ($z_h, r_c\propto t^{3/5}$, $P_c\propto t^{-4/5}$). Here we test collimated jets in an exact 2.5D rotationally + pressure-supported accreting flattened disk with point-mass gravity and optically thin cooling.
- **Regan et al. (2019, `arXiv:1811.04953`):** Bipolar super-Eddington jets from DCBH seeds evacuate $\sim 0.1\,$pc and regulate effective growth to $0.1\text{–}0.5\,\dot{M}_{\rm Edd}$ over $500\,$Myr.
- **Massonneau et al. (2023, `arXiv:2201.08766`, A&A 670, A180):** Isolated galaxy hydro ($12\,$pc resolution) where super-Eddington jets self-regulate accretion to $2\text{–}3\,\dot{M}_{\rm Edd}$.
- **Huško et al. (2025, `arXiv:2410.09450v2`, Eqs. 3–5, 9–12):** Protocluster zoom-in showing subgrid jets lower final BH masses; used in Section 4 strictly to map instantaneous MAD/SANE equilibrium spin $a_{\rm eq}$ and jet efficiency $\epsilon_j$ into dimensionless thrust ratio $\Pi_j = \epsilon_j/[(v_j/c)(v_{\rm in}/c)]$.
- **Related context:** Quadri et al. (2025, `arXiv:2505.05556v1`), Zana et al. (2025, `arXiv:2508.21114v1`), Volonteri (2010, `1003.4404`), Volonteri et al. (2011, `1103.5565`), Inayoshi et al. (2019, `1911.05791`), Volonteri et al. (2021, `2110.10175`).

---

## 2. Numerical Method, Rotating-Disk Equilibrium & Validation (`jet2d_hllc.cpp`)

### 2.1 2.5D Axisymmetric Solver & Exact Self-Similar Rotating Disk + Corona

`jet2d_hllc.cpp` solves the 2.5D axisymmetric spherical-polar $(r,\theta,\phi)$ compressible Euler equations with conservative specific angular-momentum density $L_\phi = \rho R v_\phi$ ($R = r\sin\theta$), point-mass gravity, passive jet tracer $f_{\rm tr}\in[0,1]$, Strang-split implicit tridiagonal $r\phi$ viscous angular-momentum transport, and exponential cooling on a logarithmic-radial × uniform-polar grid ($r\in[1,25]$, $\theta\in[0,\pi/2]$). Discretization uses Van Leer PLM reconstruction (reconstructing $l = R v_\phi$ alongside primitives), HLLC Riemann fluxes (PVRS wave speeds with Einfeldt bounds), SSP-RK2 time integration (`cfl=0.45`, verified against `cfl=0.35` to $\le 0.2\%$), and exact finite-volume geometric pressure source terms.

Normalized units: $r_0=r_{\rm in}=1$, $\rho_{\rm eq}(r_0)=1$, $GM=1 \implies v_K(r_0)=1$, $t_{\rm ff}(r_0)=1$. To maintain a genuinely flattened ambient over multi-orbital timescales, we superpose a hydrostatic polar corona and a rotationally + pressure-supported self-similar disk (valid because steady radial and polar momentum balance are linear in $(\rho, P, \rho v_\phi^2)$):
$$\rho(r,\theta) = \left(\frac{r}{r_0}\right)^{-\beta}\!\left[\delta_p + (1-\delta_p)\sin^n\theta\right],\qquad
P(r,\theta) = \frac{GM}{r}\left(\frac{r}{r_0}\right)^{-\beta}\!\left[\frac{\delta_p(1-\tfrac{1}{2}u_0^2)}{\beta+1} + h^2(1-\delta_p)\sin^n\theta\right],$$
$$v_r(r) = -u_0\sqrt{\frac{GM}{r}},\qquad
v_\phi^2(r,\theta) = \frac{\rho_{\rm disk}}{\rho}\left[1 - \tfrac{1}{2}u_0^2 - (\beta+1)h^2\right]\frac{GM}{r},\qquad
n = \frac{1-\tfrac{1}{2}u_0^2}{h^2} - (\beta+1),$$
with $\beta=1.5$, $\gamma=5/3$, $\delta_p=0.1$, $u_0 = v_{\rm in,0}/v_K(r_0) = 0.25$, and aspect ratio $h = H/R \in \{0.15, 0.25, 0.40\}$ ($n = 40.56, 13.00, 3.55$). With kinematic $r\phi$ viscosity $\nu(r) = \frac{2}{3}u_0\sqrt{GM r}$ (where the implicit tridiagonal solve updates $L_\phi$ conservatively and changes total energy by the exact mechanical work $\Delta(\frac{1}{2}\rho v_\phi^2)$, modelling local radiation of background viscous heat while leaving jet/cocoon shock heating fully adiabatic), all five conservation equations have **identically zero analytic residual** everywhere in $(r,\theta)$ and are regular at the polar axis ($v_\phi\propto \sin^{n/2}\theta\to 0$). Inner boundaries outside the nozzle use self-similar power-law diode extrapolation (hydrostatic pressure continuation if $v_r\ge 0$); outer boundaries feed the analytic disk for inflow ($v_r<0, f_{\rm tr}<0.01$) and use zero-gradient outflow otherwise. Cooling relaxes hot shocked gas ($P > P_{\rm eq}$) toward the ambient equilibrium temperature (`T_eq_fac = 1.0`, $P_{\rm eq} = P_{\rm init}\rho/\rho_{\rm init}$) on $t_{\rm cool}=\chi_{\rm cool}\,t_{\rm ff}(r_0)/\max(\rho,10^{-4})$, so unperturbed disk gas does not cool or collapse.

**Dimensionless parameters:** Thrust ratio $\Pi_j \equiv (L_j/v_j)/\dot{P}_{\rm in,0}$ where $\dot{P}_{\rm in,0} = \dot{M}_{\rm in,0} v_{\rm in,0} = 4\pi r_0^2 u_0^2 \int_0^{\pi/2}\sin\theta[\delta_p + (1-\delta_p)\sin^n\theta]\,d\theta$; velocity ratio $v_j/v_{\rm in,0}\in\{50, 100, 200\}$ ($v_j\in\{12.5, 25, 50\}$ at $v_{\rm in,0}=0.25$, $M_j=10$); and jet-to-polar density contrast $\rho_j/\rho_{\rm polar} \approx [L_j/(2\pi r_0^2(1-\cos\theta_j)v_j^3)]/\delta_p$. Primary metric: **same-solid-angle survival** $f_{\rm in}(r_0, \theta>\theta_j) \equiv \langle \dot{M}_{\rm in}(r_0, \theta>\theta_j) / \dot{M}_{\rm off}(r_0, \theta>\theta_j)\rangle$ evaluated over explicit time windows $[2,6], [6,12], [12,20], [6,20]$, plus $[20,30], [30,40]$ for $t_{\rm end}=40$ runs.

### 2.2 Benchmarks, Rotating-Disk Equilibrium Audit & Convergence

All 5 analytic benchmarks pass unchanged (`hydro_benchmarks.json`): 1D Sod $N=400$ $L_1=(1.59, 2.81, 1.00)\times 10^{-3}$; 2D Sedov $128\times 16$ $\Delta E/E=0.00$, $R_s\propto t^{0.4086}$; 2D Bondi $128\times 8$ ($\gamma=1.5$) $\dot{M}$ error $0.093\%$, $\max|\Delta\rho|/\rho=0.071\%$; isotropic bubble $R\propto t^{0.5753}$; collimated $15^\circ$ jet $z_h\propto t^{0.5809}$.

**Rotating-disk control maintenance (`96×48`, $t=0\to 40\,t_{\rm ff}$):**

| Control | $\dot{M}_{\rm off}(r_0)$ at $t=(0, 12, 20, 40)$ | $\rho_{\rm eq}(r_0)$ at $t=(0, 12, 20, 40)$ | $\rho_{\rm eq}/\rho_{45^\circ}$ at $t=(0, 20, 40)$ | Nozzle cone $\le(15^\circ, 30^\circ, 45^\circ)$ |
|---|---|---|---|---|
| `off_hr015` ($H/R=0.15$, ad) | $0.8606, 0.8509, 0.8369, 0.7100$ | $0.970, 0.972, 0.977, 1.024$ | **$9.95 \to 9.75 \to 9.61$** | $1.16\%, 4.58\%, 9.99\%$ |
| `off_hr025` ($H/R=0.25$, ad) | $1.2445, 1.2363, 1.2329, 1.2287$ | $0.973, 0.974, 0.974, 0.935$ | **$8.89 \to 8.80 \to 8.34$** | $0.80\%, 3.13\%, 6.94\%$ |
| `off_hr040` ($H/R=0.40$, ad) | $1.8865, 1.8762, 1.8845, 1.9222$ | $0.975, 0.975, 0.973, 0.961$ | **$2.64 \to 2.64 \to 2.65$** | $0.51\%, 2.65\%, 9.58\%$ |
| `off_hr025_c05` ($\chi=0.5$) | $1.2445, 1.2423, 1.2442, 1.2434$ | $0.973, 0.974, 0.973, 0.974$ | **$8.89 \to 8.89 \to 8.89$** | $0.85\%, 3.34\%, 7.41\%$ |
| `off_hr025_c01` ($\chi=0.1$) | $1.2445, 1.2426, 1.2453, 1.2450$ | $0.973, 0.975, 0.974, 0.974$ | **$8.89 \to 8.89 \to 8.89$** | $0.86\%, 3.38\%, 7.50\%$ |

Because the disk genuinely stays equatorially concentrated, polar cone inflow at $45^\circ$ drops from $23.55\%$ (collapsed Round-1 control) to $6.94\%$ ($H/R=0.25$).

**Resolution & outer-boundary checks (`hydro_convergence.csv`):**

| Case | Grid | $r_{\rm out}$ | $t_{\rm end}$ | $f_{\rm same}[2,6]$ | $f_{\rm same}[6,12]$ | $f_{\rm same}[12,20]$ | $f_{\rm same}[30,40]$ | $E_{\rm coc,max}$ | Rel. diff vs ref |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| `v12p5_Pi69p7_t30_hr25` (heavy) | `96×48` | 25 | 20 | 0.7558 | 0.5938 | 0.6707 | — | 918.19 | $2.51\%$ ($[6,12]$), $2.49\%$ ($[12,20]$), $0.04\%$ ($E_{\rm coc}$) |
| `v12p5_Pi69p7_t30_hr25` (heavy) | `128×64` | 25 | 20 | 0.7526 | 0.6091 | 0.6878 | — | 917.86 | reference |
| `v25_Pi69p7_t30_hr25` (light) | `96×48` | 25 | 12 | 0.6416 | 0.4231 | — | — | 1331.96 | $1.78\%$ ($[2,6]$), $5.47\%$ ($[6,12]$), $0.15\%$ ($E_{\rm coc}$) |
| `v25_Pi69p7_t30_hr25` (light) | `128×64` | 25 | 12 | 0.6532 | 0.4476 | — | — | 1333.93 | reference |
| `v12p5_Pi203p2_t45_hr25` ($r_{\rm out}$) | `96×48` | 25 | 40 | 0.5442 | 0.4504 | 0.5979 | 0.4264 | 2443.84 | $0.18\%$ ($[6,12]$), $0.00\%$ ($[12,20]$), **$0.21\%$ ($[30,40]$)** |
| `v12p5_Pi203p2_t45_hr25` ($r_{\rm out}$) | `118×48` | 50 | 40 | 0.5447 | 0.4512 | 0.5979 | 0.4255 | 5321.34 | reference (matched $\Delta\ln r$) |

---

## 3. Rotating-Disk Jet Results: Multi-Window Brackets, Disk Thickness, Cooling & Late-Time Stationarity

### 3.1 Complete Multi-Window Same-Solid-Angle Summary (`hydro_grid_summary.csv`)

Every jet run ($28$ runs + $5$ controls) is evaluated strictly over the same solid angle ($\theta > \theta_j$) across prompt $[2,6]$, back-reaction $[6,12]$, post-breakout $[12,20]$, combined $[6,20]$, and (for 8 extended runs) late $[20,30]$ and $[30,40]$ windows:

| $v_j/v_{\rm in}$ | $\theta_j$ | $H/R$ | $\chi_{\rm cool}$ | $\Pi_j$ ($\rho_j/\rho_p$) | $[2,6]$ | $[6,12]$ | $[12,20]$ | $[6,20]$ | $[20,30]$ | $[30,40]$ | Status / Bracket ($r_0, \theta>\theta_j$) |
|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---|
| 50 | $15^\circ$ | 0.25 | $\infty$ | 2.0 (0.19) / 69.7 (6.5) / **440.7 (41.0)** | 0.910 / 0.833 / **0.811** | 0.629 / 0.601 / **0.628** | 0.629 / 0.698 / **0.690** | 0.629 / 0.655 / **0.663** | **0.646** | **0.640** | **Settled $>0.60$ all windows** |
| 50 | $30^\circ$ | 0.25 | $\infty$ | 12.2 (0.29) / **69.7 (1.65)** / 203.2 (4.8) | 0.844 / **0.756** / 0.723 | 0.489 / **0.594** / 0.552 | 0.605 / **0.671** / 0.645 | 0.556 / **0.637** / 0.606 | **0.611** | **0.527** | Heavy $>0.50$ to $t=40$ (slow drift); light $\Pi=12.2$ dips $0.489$ in $[6,12]$ |
| 50 | $45^\circ$ | 0.25 | $\infty$ | 8.1 (0.09) / 32.5 (0.35) / **70.6 (0.76)** / **203.2 (2.20)** | 0.827 / 0.718 / **0.608** / **0.544** | 0.779 / 0.403 / **0.466** / **0.450** | 0.572 / 0.603 / **0.598** / **0.598** | 0.659 / 0.519 / **0.542** / **0.535** | **0.604 / 0.533** | **0.496 / 0.426** | **Crosses $<0.50$ in $[6,12]$ ($\Pi_{50}=22.7$) & $[30,40]$** |
| 50 | $30^\circ$ | **0.15** | $\infty$ | 20.3 (0.33) / 270.9 (4.43) | 0.786 / 0.627 | 0.588 / 0.608 | 0.842 / 0.695 | 0.735 / 0.658 | — | — | **Thin disk stays $>0.59$ to $\Pi_j=271$** |
| 50 | $30^\circ$ | **0.40** | $\infty$ | 7.7 (0.28) / **25.7 (0.92)** | 0.859 / **0.816** | 0.557 / **0.465** | 0.425 / **0.459** | 0.481 / **0.462** | **0.709** | **0.492** | **Thick torus chokes $<0.50$ already at $\Pi=7.7$** (oscillates at $25.7$) |
| 50 | $30^\circ$ | 0.25 | **0.1** | **69.7 (1.65)** / 255.2 (6.04) | **1.093** / 1.100 | **1.191** / 1.175 | **0.586** / 0.600 | **0.845** / 0.842 | **0.840** | **0.718** | **Means $>0.58$ all windows** (large episodic oscillations $0.16\text{–}1.19$) |
| 100 | $15^\circ$ | 0.25 | $\infty$ | 69.7 (1.62) | 0.729 | 0.545 | 0.710 | 0.641 | — | — | Narrow $15^\circ$ stays $>0.54$ |
| 100 | $30^\circ$ | 0.25 | $\infty$ | 12.2 (0.07) / 32.5 (0.19) / **69.7 (0.41)** / 140.0 (0.83) | 0.806 / 0.723 / **0.642** / 0.564 | 0.763 / 0.566 / **0.423** / 0.439 | 0.526 / 0.616 / **0.544** / 0.489 | 0.626 / 0.595 / **0.492** / 0.468 | **0.491** | **0.429** | **BRACKETED:** $\Pi_{50}=46.2$ ($[6,12]$), $65.8$ ($[6,20]$), $121.6$ ($[12,20]$); $0.429$ in $[30,40]$ |
| 100 | $45^\circ$ | 0.25 | $\infty$ | 12.2 (0.03) / **70.6 (0.19)** | 0.788 / **0.431** | 0.738 / **0.375** | 0.555 / **0.453** | 0.632 / **0.419** | **0.476** | **0.380** | **BRACKETED & $<0.50$ all windows:** $\Pi_{50}=38.6$ ($[6,12]$), $31.4$ ($[12,20]$), $36.3$ ($[6,20]$) |
| 100 | $30^\circ$ | **0.15** | $\infty$ | 200.0 (0.82) | 0.445 | 0.468 | 0.441 | 0.453 | — | — | Thin disk chokes at high $\Pi_j=200$ |
| 100 | $30^\circ$ | **0.40** | $\infty$ | 15.4 (0.14) | 0.742 | 0.574 | 0.405 | 0.476 | — | — | Thick torus chokes at $13\times$ lower $\Pi_j=15.4$ |
| 100 | $30^\circ$ | 0.25 | **0.1** | 69.7 (0.41) | 0.992 | 1.029 | 0.785 | 0.888 | — | — | Strong cooling rescues light jet ($0.888$ vs $0.492$ ad) |
| 200 | $15^\circ$ | 0.25 | $\infty$ | 1.0 (0.01) / 5.0 (0.03) | 0.828 / 0.756 | 0.944 / 0.693 | **0.449 / 0.489** | 0.657 / 0.575 | — | — | Hyper-light narrow jet chokes in $[12,20]$ already at $\Pi_j=1\text{–}5$ |

### 3.2 Physical Synthesis & Late-Time Stationarity Audit ($t \le 40\,t_{\rm ff}$)

1. **Disk thickness ($H/R$) & radiative cooling ($\chi_{\rm cool}$) hold cleanly on a genuinely flattened background:** With rotational + pressure support maintaining $\rho_{\rm eq}/\rho_{45^\circ} = 9.75, 8.80, 2.64$ for $H/R = 0.15, 0.25, 0.40$ at $t=20$, thin disks retain substantially more equatorial inflow than thick tori in both velocity regimes ($H/R=0.15$ stays $>0.59$ up to $\Pi_j=271$ at $v_j/v_{\rm in}=50$ and only chokes at $\Pi_j=200$ at $v_j/v_{\rm in}=100$, whereas thick $H/R=0.40$ chokes already at $\Pi_j=7.7$ and $15.4$). In-sample descriptive log-odds regression on the 19 light-jet runs ($\rho_j/\rho_p < 1$) confirms positive thickness sensitivity ($c_{H/R}=+1.259$ in $[12,20]$, $+0.934$ in $[6,20]$) and strong cooling protection ($d_{\rm cool}=-1.298$ in $[12,20]$, $-2.085$ in $[6,20]$; `RMS = 0.061` in $[12,20]$ with $e_{v_j}=+0.533$). The 3-ODE Bromberg extension recovers exact pure B11 slopes ($0.6000, 0.6000, -0.8000$) and breakout times (`median rel err` reported in `ode_and_growth_results.json`), while missing 2D lateral cocoon draping and epicyclic disk oscillations.
2. **Velocity/density-contrast control persists to $t=40\,t_{\rm ff}$, but wide heavy jets still choke late:** At fixed $\Pi_j \approx 70$, doubling $v_j/v_{\rm in,0}$ from $50\to 100$ drops $\rho_j/\rho_{\rm polar}$ by $4\times$ and reduces $f_{\rm same}(r_0)$ in every window through $t=40\,t_{\rm ff}$: at $30^\circ$, heavy $0.527$ vs light $0.429$ in $[30,40]$; at $45^\circ$, heavy $0.496$ vs light $0.380$ in $[30,40]$. However, only **narrow heavy jets ($15^\circ, \Pi_j=440.7$)** truly settle to a flat late-time plateau above $0.50$ (`0.646` in $[20,30]$, `0.640` in $[30,40]$, spread $0.062$); heavy $30^\circ$ ($\Pi_j=69.7$) drifts slowly downward (`0.671 -> 0.611 -> 0.527`), and heavy $45^\circ$ ($\Pi_j=70.6, 203.2$) crosses below $0.50$ in both $[6,12]$ ($0.466, 0.450$) and $[30,40]$ ($0.496, 0.426$).
3. **Why non-stationarity occurs over $t\in[6,40]\,t_{\rm ff}$:** In a rotating disk, $T_{\rm orb}(3r_0)\approx 33\,t_{\rm ff}$ and the inflow advection time from $r=5r_0$ to $r_0$ at $u_0=0.25$ is $t_{\rm in}(5)\approx 27\,t_{\rm ff}$. Outer-disk material displaced or eroded by the cocoon at $t\sim 3\text{–}10$ therefore arrives at $r_0$ around $t\sim 25\text{–}40$, while epicyclic waves drive multi-orbital rebounds (most dramatically in thick $H/R=0.40$: $0.459\to 0.709\to 0.492$, and strongly cooled $\chi_{\rm cool}=0.1$: episodic shell-collapse swings $0.16\text{–}1.19$).

![2.5D Rotating-Disk Equilibrium Validation and Late-Time Jet Morphology](fig1_hydro_benchmarks_and_morphology.png)

*Figure 1.* (a) Flattening ratio $\rho_{\rm eq}(r_0)/\rho_{45^\circ}(r_0)$ over $t\in[0,40]\,t_{\rm ff}$ across all rotating-disk controls vs the collapsed prior non-rotating control, with analytic benchmark metrics. (b–d) Density maps (and jet tracer contours at $0.05, 0.5$) at $t=40\,t_{\rm ff}$ for the rotating control (`off_hr025`), heavy $30^\circ$ breakout (`v12p5_Pi69p7_t30_hr25`), and light $45^\circ$ cocoon disruption (`v25_Pi70p6_t45_hr25`).

![Same-Angle Inflow Survival Across Jet Velocity, Disk Thickness, Cooling and Numerical Checks](fig2_phase_diagram_Pi_j.png)

*Figure 2.* (a) Same-angle survival $f_{\rm in}(r_0,\theta>\theta_j)$ vs $\Pi_j$ for $H/R=0.25$ adiabatic in $[12,20]$ (filled) and $[6,12]$ (open). (b) Disk-thickness ($H/R=0.15, 0.25, 0.40$) and cooling ($\chi_{\rm cool}=0.1$) dependence at $30^\circ$ over $[6,20]$ on the steady rotating disk. (c) Resolution convergence (`96×48` vs `128×64`) and outer-boundary check (`r_out=25` vs `50` through $t=40$).

---

## 4. Instantaneous High-$z$ Regime Mapping & Withdrawal of 660 Myr Growth Extrapolations

In our earlier submission, short-window survival fractions were inserted into a $660\,$Myr ($z=15\to 6$) spin-regulated BH growth ODE. Our $t=40\,t_{\rm ff}$ rotating-disk tests show that strongly coupled jet-disk runs still undergo multi-orbital oscillations and advected outer-disk depletion over $t\le 40\,t_{\rm ff}$ (representing only a few inner orbital times, compared to $\gtrsim 10^4$ nuclear free-fall times over $660\,$Myr) and do **not** converge to a constant asymptotic duty cycle. **We therefore withdraw the 660 Myr BH mass-growth rates, $t_{10^9}$ times, and `growth_grid.csv`.**

Instead, using Huško et al. (2025, Eqs. 3–5, 9–12) to compute equilibrium spin $a_{\rm eq}$ and Blandford–Znajek jet efficiency $\epsilon_j(a_{\rm eq}, f_{\rm Edd})$, we map instantaneous high-$z$ super-Eddington BH states directly into the dimensionless $(\Pi_j, v_j/v_{\rm in})$ plane ($\Pi_j = \epsilon_j/[(v_j/c)(v_{\rm in}/c)]$):

| Instantaneous BH State (Huško+2025) | $a_{\rm spin}$ | $\epsilon_j$ | $\Pi_j$ ($v_r=50$, $0.15, 0.003$) | $\Pi_j$ ($v_r=100$, $0.30, 0.003$) | $\Pi_j$ ($v_r=100$, $0.10, 0.001$) | $\Pi_j$ ($v_r=200$, $0.20, 0.001$) |
|---|---:|---:|---:|---:|---:|---:|
| MAD eq., $f_{\rm Edd}=3$ | 0.3922 | 0.06846 | 152.1 | 76.1 | 684.6 | 342.3 |
| MAD eq., $f_{\rm Edd}=10$ | 0.1813 | 0.02265 | 50.3 | 25.2 | 226.5 | 113.2 |
| MAD eq., $f_{\rm Edd}=30$ | 0.1214 | 0.01115 | 24.8 | 12.4 | 111.5 | 55.8 |
| SANE ($\phi=10$), $f_{\rm Edd}=10$ | 0.9152 | 0.04414 | 98.1 | 49.0 | 441.4 | 220.7 |
| Initial high-spin MAD ($a=0.9, f=10$) | 0.9000 | 1.04539 | 2323.1 | 1161.5 | 10453.9 | 5226.9 |

**Regime interpretation (strictly within our 2.5D hydro domain):**
- In **deep potentials** ($v_{\rm in}/c \approx 0.003$, $v_j/c \approx 0.15\text{–}0.30$), spin-down equilibrium MAD states at $f_{\rm Edd}=10\text{–}30$ sit at $\Pi_j \approx 12\text{–}50$, where narrow-to-moderate jets ($\theta_j\le 30^\circ$) in thin/moderate rotating disks ($H/R\le 0.25$) or cooled nuclei ($\chi_{\rm cool}=0.1$) remain mostly unchoked ($f_{\rm same}\gtrsim 0.55\text{–}0.85$ over $[6,20]$), whereas thick adiabatic tori ($H/R=0.40$) already experience $>50\%$ suppression.
- In **shallower / lower-$v_{\rm in}$ halos** ($v_{\rm in}/c \approx 0.001$) or during **initial high-spin transients** ($a\approx 0.9$), MAD jets reach $\Pi_j \gtrsim 110\text{–}10^4$ in the light/hyper-light regime ($v_j/v_{\rm in}=100\text{–}200$), directly inside our strongly choked cocoon domain ($f_{\rm same} < 0.50$) unless strong radiative cooling or thin-disk geometry mitigates lateral coupling.
- Translating these instantaneous $t\le 40\,t_{\rm ff}$ survival fractions into $660\,$Myr cosmological BH mass assembly requires self-consistent 3D radiative-MHD fallback cycles and host-galaxy gas-supply evolution, which remain open.

![Late-Time Stationarity Audit and Dimensionless High-z Regime Mapping](fig3_duty_cycle_and_bh_growth.png)

*Figure 3.* (a) Full $t\in[0,40]\,t_{\rm ff}$ same-angle survival trajectories across all 8 extended runs showing window dependence, heavy-vs-light separation, settled narrow heavy-jet survival ($15^\circ$), wide heavy-jet late choking ($45^\circ$), and cooled/thick oscillations. (b) Dimensionless $(v_j/v_{\rm in,0}, \Pi_j)$ hydro phase plane ($H/R=0.25$ ad, colored by $[6,20]$ survival) with instantaneous Huško et al. (2025) MAD equilibrium states overlaid.

---

## 5. Limitations & Open Physics

1. **Multi-orbital non-stationarity & finite duration ($t \le 40\,t_{\rm ff}$):** Only narrow heavy jets ($15^\circ$) settle to a flat plateau over $[20,40]$; moderate/wide jets, thick tori, and strongly cooled runs exhibit multi-orbital oscillations or slow advected outer-disk depletion, preventing rigorous extrapolation to $660\,$Myr duty cycles.
2. **Idealized 2.5D non-relativistic hydrodynamics:** Omits 3D kink/Kelvin–Helmholtz instabilities, jet wobble/precession, MHD magnetic collimation/pressure, relativistic inertia/enthalpy, radiative trapping and photon-driven winds, self-gravity, clumpy turbulent ISM, and temperature/opacity-dependent cooling.
3. **Viscous background idealization:** Background $r\phi$ viscous dissipation is assumed to be locally radiated away to maintain exact scale height $H/R$, whereas real super-Eddington slim disks couple advected heat and vertical puffing self-consistently.

---

## 6. Reproducibility & Files

- `jet2d_hllc.cpp`: 2.5D axisymmetric spherical-polar $(r,\theta,\phi)$ HLLC solver with exact rotating flattened disk + hydrostatic corona, implicit tridiagonal $r\phi$ viscosity, and same-solid-angle ($\theta>\theta_j$) plus disk-stratification diagnostics.
- `run_hydro_suite.py`: Compiles `jet2d_hllc.cpp`, runs all 5 analytic benchmarks (`hydro_benchmarks.json`, `bench_*.csv`), executes the 33-run `96×48` rotating-disk suite (`hydro_grid_summary.csv`, `ts_*.csv`, `snap_*.csv`), and runs both `128×64` convergence tests plus the `r_out=50` (`118×48`) check (`hydro_convergence.csv`) on 2 CPU cores.
- `cocoon_and_growth.py`: Pure B11 3-ODE check, 3-ODE vs rotating-hydro check (`ode_phase_grid.csv`), multi-window bracketed threshold & simulated-limit extraction, $t=40\,t_{\rm ff}$ stationarity audit, in-sample light-jet descriptive scaling, and instantaneous MAD/SANE thrust mapping (`ode_and_growth_results.json`).
- `make_figures.py`: Generates `fig1_hydro_benchmarks_and_morphology.png`, `fig2_phase_diagram_Pi_j.png`, and `fig3_duty_cycle_and_bh_growth.png`.
