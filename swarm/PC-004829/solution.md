# PC-004829: Ohmic-vs-Viscous Heating Partition and Reconnection-Site Separation Across 3D Null, Separator, QSL, and Uniform-Field MHD Relaxation Runs

## 1. Exact Claim & Scope

We quantify the Ohmic-vs-viscous heating partition and separate reconnection-site dissipation from ordinary perturbation/wave damping across **89** 3D compressible resistive–viscous Evans–Hawley constrained-transport MHD runs (`code/mhd3d_ct.cpp`, exact background-field splitting $\mathbf{B}_1 = \mathbf{B} - \mathbf{B}_{\mathrm{pot}}$, explicit uniform resistivity $\eta$ and isotropic Newtonian kinematic viscosity $\nu$, closed line-tied walls, pure central fluxes `num_damp = 0.0`, $\nabla\cdot\mathbf{B} \le 1.7\times 10^{-13}$). We compare undriven magnetic relaxation (`relax`, $t=2.0$) of an identical localized azimuthal $A_z$ current-filament perturbation across a **single 3D null** (`null`), a **single 3D separator** (`sep`), **quasi-separatrix layers** (`qsl`, $b_g \in \{0.3, 1.0, 3.0\}$), and a **matched no-reconnection uniform-field control** (`--geom qsl --bg 100`, verified identical to exact `--geom uniform` $\mathbf{B}_{\mathrm{pot}}=(0,0,1)$ to 4 significant digits), all normalized to core rms field $B_{\mathrm{rms,core}} = 1.0$ inside $[-0.6, 0.6]^3$.

**Verdict recommendation: `partial`** — directly quantifies the Ohmic-vs-viscous heating partition, its sensitivity to $\mathrm{Pr}_m = \nu/\eta$, $\beta$, guide field $b_g$, and 3D magnetic geometry, and the separation between baseline perturbation damping and localized hyperbolic-collapse dissipation within moderate-Lundquist ($S \sim 50\text{–}400$) resistive–viscous MHD. It does **not** establish reconnection-driven viscous dominance at $\mathrm{Pr}_m = 1$ under boundary driving, and explicitly leaves **nonthermal accelerated particles** (kinetic/PIC), **coronal Lundquist numbers $S \sim 10^8\text{–}10^{12}$**, **anisotropic Braginskii viscosity**, **open wave-absorbing boundaries**, **converged steady-state driven reconnection**, and **non-axisymmetric 3D null spine-fan collapse** open.

### Main Quantitative Findings

1. **Domain-integrated viscous dominance ($f_{\mathrm{visc}} = H_{\mathrm{visc}}/(H_\Omega+H_{\mathrm{visc}}) > 50\%$) in these relaxation runs is controlled primarily by $\mathrm{Pr}_m = \nu/\eta$, not by low $\beta$ and not by reconnection alone:**
   - **No-reconnection uniform-field control (`ctrl_bg100`, $48^3$, $\eta=0.005$, $t=2.0$):** With no null, separator, or QSL, resistive–viscous damping of the imposed $A_z$ perturbation and its outward-propagating torsional Alfvén wave packets already gives **$f_{\mathrm{visc}} = 69.1\%$ ($\beta=0.05$) and $68.9\%$ ($\beta=4.0$) at $\mathrm{Pr}_m = 10$** ($69.4\%$ / $69.1\%$ at $32^3$; identical to exact `--geom uniform` to 4 digits), and **$32.1\%$ ($\beta=0.05, 0.1$) and $31.8\%$ ($\beta=4.0$) at $\mathrm{Pr}_m = 1$** ($32.3\%$ / $31.9\%$ at $32^3$).
   - **High-$\beta$ ($\beta=4.0$) vs low-$\beta$ ($\beta=0.05$) across all geometries at $\mathrm{Pr}_m = 10$ ($48^3$, Table 1):** Viscous heating already exceeds or approaches $50\%$ at high $\beta$ across the geometries:
     - `null`: **$70.4\%$ ($\beta=0.05$) vs $69.7\%$ ($\beta=4.0$)** ($0.7$ pp shift; $32^3$: $71.1\%$ vs $70.4\%$);
     - `qsl` ($b_g=1.0$): **$63.1\%$ ($\beta=0.05$) vs $60.9\%$ ($\beta=4.0$)** ($2.2$ pp shift; $32^3$: $63.7\%$ vs $61.6\%$);
     - `qsl` ($b_g=0.3$): **$62.1\%$ ($\beta=0.05$) vs $55.7\%$ ($\beta=4.0$)** ($6.4$ pp shift; $32^3$: $63.3\%$ vs $56.9\%$);
     - `sep`: **$56.3\%$ ($\beta=0.05$; $55.9\%$ at $64^3$) vs $48.5\%$ ($\beta=4.0$)** ($7.8$ pp shift).
   - **Global separator scaling (`relax`, 11 $48^3$ runs, $\beta \in [0.05, 4.0]$, $\mathrm{Pr}_m \in [0.25, 10]$, Table 3):** A log-linear fit (bootstrap 95% CI, 5000 resamples, `code/analyze_pc004829.py`) gives
     $$\frac{H_{\mathrm{visc}}}{H_\Omega} = 0.409\,[0.370, 0.460]\;\mathrm{Pr}_m^{+0.460\,[0.380, 0.616]}\;\beta^{-0.057\,[-0.096, -0.011]} \qquad (\text{log-RMSE} = 0.109),$$
     confirming strong $\mathrm{Pr}_m$ control ($+0.46$) and weak global $\beta$ dependence ($-0.057$). Note that at $\mathrm{Pr}_m = 10$, both `sep` ($H_{\mathrm{visc}}=0.0280$, $f_{\mathrm{visc}}=56.3\%$) and `qsl` ($0.0313\text{–}0.0317$, $62.1\text{–}63.1\%$) produce *less* total viscous heating and *lower* global $f_{\mathrm{visc}}$ than `ctrl_bg100` ($0.0345$, $69.1\%$), because current-sheet formation increases $H_\Omega$ and traps energy locally rather than radiating Alfvén waves into the outer domain.
   - **Lundquist scan ($\eta = \nu$ from $0.02 \to 0.0025$ at $\mathrm{Pr}_m=1$, $\beta=0.05$, $48^3$, Table 4):** Lowering $\eta$ raises global $f_{\mathrm{visc}}$ in `sep` ($30.7\% \to 32.6\% \to 34.2\% \to 35.9\%$ on $48^3$; $64.0\%$ at $\eta=0.0025, \mathrm{Pr}_m=10$), **but the same qualitative rise occurs in `ctrl_bg100` on the exact same $48^3$ grid** ($29.0\% \to 31.0\% \to 32.1\% \to 32.7\%$ at $\mathrm{Pr}_m=1$, and **$76.0\%$** at $\eta=0.0025, \mathrm{Pr}_m=10$), because smaller $\eta$ reduces the immediate $t=0$ Ohmic decay of the imposed filament before flows develop. However, the *excess* heating of `sep` over `ctrl_bg100` grows sharply as $\eta$ decreases (from $+15\%$ in $H_\Omega$ and $+25\%$ in $H_{\mathrm{visc}}$ at $\eta=0.02$, to $+110\%$ in $H_\Omega$ and $+141\%$ in $H_{\mathrm{visc}}$ at $\eta=0.0025$).

2. **Separating reconnection-site dissipation from the uniform-field baseline isolates genuine current-sheet collapse and a clear low-$\beta$ compressible viscous excess specifically in `sep` and weak-guide-field `qsl(b_g=0.3)` (`fig5_reconnection_separation.png`):**
   - **Spatial localization (`core` $[-0.6, 0.6]^3$ and 1D $z$-profiles, `fig5(a)`):** In `ctrl_bg100` ($48^3$), two torsional Alfvén wave packets travel outward along $\pm z$ (double-peaked $dH_{\mathrm{visc}}/dz$ peaking at $|z| \approx 0.8$), depositing **$77\text{–}83\%$ of $H_{\mathrm{visc}}$ outside the core cube** (`19.5%` inside core at $\mathrm{Pr}_m=1$, `22.9%` at $\mathrm{Pr}_m=10$; `|J| > Jmax(0)` accounts for $<0.5\%$ of $H_\Omega$). By contrast, **`sep` and `qsl(b_g=0.3)` trap dissipation at $z \approx 0$**: `57–66%` of $H_\Omega$ and `45–52%` of $H_{\mathrm{visc}}$ remain inside $[-0.6, 0.6]^3$ (`63–75%` inside $|z|\le 0.6$, with $<4\%$ in $|z|>1.4$), $J_{\max}$ intensifies to $1.4\text{–}1.9\times J_{\max}(0)$ with current-sheet thinning ($w/d \approx 2.7\text{–}3.0$ at $\mathrm{Pr}_m=1$), and $\Phi_{\max}$ rises strongly above its $t=0$ value.
   - **Baseline-subtracted core excess ($\Delta H_{\Omega,c} = H_{\Omega,c} - H_{\Omega,c}^{\mathrm{ctrl}}$, $\Delta H_{\mathrm{visc},c} = H_{\mathrm{visc},c} - H_{\mathrm{visc},c}^{\mathrm{ctrl}}$, $48^3$, Table 1 & `fig5(b)`):**
     - **`sep` ($\mathrm{Pr}_m = 10$):** At $\beta=4.0$, core excess is overwhelmingly Ohmic ($\Delta H_{\Omega,c} = +0.0065$, $\Delta H_{\mathrm{visc},c} = +0.0012$, $\Delta f_{\mathrm{visc},c} = 15.4\%$; inside $|x|,|y|\le 0.6, |z|\le 0.8$ `rz` box: $+0.0070, -0.0012$). Lowering $\beta \to 0.05$ unlocks strong core viscous excess ($\Delta H_{\Omega,c} = +0.0061$, $\Delta H_{\mathrm{visc},c} = +0.0067$, $\Delta f_{\mathrm{visc},c} = 52.5\%$; `rz` box: $48.8\%$; raw core $f_{\mathrm{visc},c}$ rises from $36.4\% \to 50.6\%$). At $\mathrm{Pr}_m = 1$, `sep` $\Delta f_{\mathrm{visc},c}$ nearly doubles from $19.5\%$ ($\beta=4.0$) to $35.2\%$ ($\beta=0.05$).
     - **`qsl(b_g=0.3)` ($\mathrm{Pr}_m = 10$):** Core excess viscous share jumps from **$22.8\%$ ($\beta=4.0$: $+0.0045, +0.0013$; `rz` box: $+0.0050, -0.0011$) to $64.9\%$ ($\beta=0.05$: $+0.0043, +0.0079$; `rz` box: $59.8\%$)**, with raw core $f_{\mathrm{visc},c}$ rising $40.3\% \to 56.0\%$. At $\mathrm{Pr}_m = 1$ ($48^3$), `qsl(b_g=0.3)` $\Delta f_{\mathrm{visc},c}$ likewise rises from $26.4\%$ ($\beta=4.0$) to $38.6\%$ ($\beta=0.05$), whereas `null` ($75.0\% \to 75.9\%$; global $37.6\% \to 38.8\%$) and `qsl(b_g=1.0)` (global $30.0\% \to 30.9\%$) remain nearly $\beta$-invariant.
     - **`qsl(b_g=1.0)` ($\mathrm{Pr}_m = 10$):** High viscosity ($\nu=0.05$) suppresses current-sheet formation ($J_{\max} = 5.30$ vs $4.84$ at $t=0$), leaving minimal core excess ($\Delta H_{\Omega,c} = +0.0014$, $\Delta H_{\mathrm{visc},c} = +0.0013$ at $\beta=0.05$ and $0.0000$ at $\beta=4.0$).
     - **`null` ($\mathrm{Pr}_m = 10$):** The axisymmetric $A_z$ perturbation produces zero excess core Ohmic heating ($\Delta H_{\Omega,c} = -0.0003$ at $\beta=0.05$, $+0.0001$ at $\beta=4.0$) and large, nearly $\beta$-independent core viscous heating ($\Delta H_{\mathrm{visc},c} = +0.0159$ / $+0.0154$) driven by torsional Alfvén-wave phase mixing in the strongly varying spine-fan background field.
   - **Physical mechanism — compressible vs vortical viscous split (`fig5(c)`):** Splitting $Q_{\mathrm{visc}}$ into dilatational $H_{\mathrm{visc,comp}} = \int \frac{4}{3}\mu(\nabla\cdot\mathbf{u})^2 dV$ and vortical $H_{\mathrm{visc,vort}} = \int \mu|\nabla\times\mathbf{u}|^2 dV$ explains the $\beta$ dependence across all geometries: in `sep` and `qsl(b_g=0.3)` at $\mathrm{Pr}_m=10$, $H_{\mathrm{visc,vort}}$ is nearly $\beta$-invariant (`sep`: $0.0191$ vs $0.0196$; `qsl(0.3)`: $0.0221$ vs $0.0240$), whereas $H_{\mathrm{visc,comp}}$ increases **$4\text{–}5\times$** as $\beta$ drops from $4.0 \to 0.05$ (`sep`: $7.7\% \to 31.4\%$ of $H_{\mathrm{visc}}$; `qsl(0.3)`: $8.3\% \to 30.0\%$), accounting for essentially the entire $\beta$ shift. By contrast, axisymmetric `null` ($1.2\% \to 7.2\%$) and `ctrl_bg100` ($1.6\% \to 6.5\%$) are overwhelmingly incompressible vortical shear, explaining why their viscous fractions barely vary with $\beta$.
   - **Current-sheet core mask ($|\mathbf{J}| \ge 0.5 J_{\max}(t)$):** Inside the resistive sheet core itself, **Ohmic heating dominates in every geometry and regime tested** ($f_{\mathrm{visc,cs}} = 26.0\%$ for `sep` and $31.2\%$ for `qsl(0.3)` even at $\beta=0.05, \mathrm{Pr}_m=10$, and $2.5\text{–}18.3\%$ at $\mathrm{Pr}_m=1$). Thus, the low-$\beta$ viscous excess is deposited in the surrounding compressible collapse/outflow neighborhood rather than inside the resistive peak of the current sheet.

3. **Matched $\beta = 0.1, \mathrm{Pr}_m = 1$ geometry comparison against `ctrl_bg100` ($48^3$, $\eta=\nu=0.005$, $B_{\mathrm{rms,core}}=1.0$, $t=2.0$, Table 2 & `fig2`):**
   - **Core-localized energy conversion vs escaping waves:** `sep` ($H_{\Omega,c}=0.0171, H_{\mathrm{visc},c}=0.0071$, $2.5\times / 4.3\times$ `ctrl_bg100`) and `qsl(b_g=0.3)` ($0.0147, 0.0067$, $2.2\times / 4.1\times$) exhibit strong current-sheet collapse ($J_{\max}=8.68, 9.17$) and peak parallel voltage $\Phi_{\max} = 0.0555, 0.0541$ (vs $0.0298, 0.0285$ at $t=0$). `null` exhibits torsional spine/fan slippage ($\Phi_{\max}: 0.0143 \to 0.0419$, $J_{\max}=8.54$) with strong core vortical shear ($H_{\mathrm{visc},c}=0.0107$, $f_{\mathrm{visc},c}=52.9\%$) and spine-wall Ohmic dissipation ($27.2\%$ of $H_\Omega$ in $|z|>1.4$). Increasing the QSL guide field ($b_g=0.3 \to 1.0 \to 3.0$) channels energy into escaping Alfvén waves ($E_{\mathrm{wave,pk}}: 0.0417 \to 0.0536 \to 0.0557$, matching `ctrl_bg100`'s $0.0559$) and suppresses excess $\Phi_{\max}$ above $t=0$ by $\sim 10\times$; `qsl(b_g=3.0)` is within $\sim 10\%$ of `ctrl_bg100` in every metric (`core`: $0.0070, 0.0017$ vs $0.0068, 0.0017$).

4. **No claim of viscous dominance at $\mathrm{Pr}_m = 1$ under continuous boundary driving (retracted and diagnosed, Table 4):**
   - We remove the earlier claim that viscous heating exceeds Ohmic heating at $\mathrm{Pr}_m = 1$ in `driven` mode (`u_0=0.05, t=3.0`). Beyond lacking $64^3$ grid convergence (global $f_{\mathrm{visc}}$ drops from $59.6\% \to 51.2\%$ between $32^3$ and $48^3$ for `drv_b005_p1` and $57.4\% \to 50.1\%$ for `drv_b4_p1`, while total dissipation is still $<4\%$ of $W_{\mathrm{bndy}}$), our new $48^3$ spatial and control diagnostics show that: (i) in `drv_b005_p1` ($48^3$), **$64.0\%$ of viscous heating sits near the driven shear walls ($|z|>1.4$; $42.0\%$ in $|z|\ge 1.65$ alone)** and only **$1.1\%$** sits inside the core cube ($0.45\%$ of $H_\Omega$; $2.1\% / 0.7\%$ in $|z|\le 0.6$; see `fig5(a)`); (ii) inside the current sheet ($|\mathbf{J}|\ge 0.5 J_{\max}$), Ohmic heating dominates **$3:1$** ($f_{\mathrm{visc,cs}} = 25.2\%$ at $48^3$, $29.0\%$ at $32^3$); and (iii) the matched no-reconnection driven control `drv_bg100_b005_p1` yields an even *higher* global viscous share (**$59.7\%$ at $48^3$**, with $69.4\%$ of $H_{\mathrm{visc}}$ in $|z|>1.4$ and $53.9\%$ in $|z|\ge 1.65$; $32^3$: $64.7\%$ at $\mathrm{Pr}_m=1$ and $87.3\%$ at $\mathrm{Pr}_m=10$).

---

## 2. Numerical Method, Diagnostics & Unit Tests

- **Solver (`code/mhd3d_ct.cpp`):** 3D compressible resistive–viscous MHD on a `sinh`-stretched Cartesian grid (`Lx=Ly=1.5, Lz=2.0`, `sx=sy=1.8, sz=1.0`), Evans–Hawley staggered Constrained Transport ($\nabla\cdot\mathbf{B}_1 = 0$ to machine precision, max $\le 1.7\times 10^{-13}$ across all 89 runs), exact background-field splitting $\mathbf{B}_1 = \mathbf{B} - \mathbf{B}_{\mathrm{pot}}$, Lorentz force $\mathbf{J}\times\mathbf{B}$ ($\mathbf{J}=\nabla\times\mathbf{B}_1$), full compressible Newtonian viscous stress tensor $\tau = \mu[\nabla\mathbf{u} + (\nabla\mathbf{u})^T - \frac{2}{3}(\nabla\cdot\mathbf{u})\mathbf{I}]$, internal-energy evolution with explicit positive-definite $Q_\Omega = \eta|\mathbf{J}|^2$ and $Q_{\mathrm{visc}} = \tau:\mathbf{S}$, RK2 Heun time stepping, and pure central fluxes (`num_damp = 0.0`).
- **Four exact potential backgrounds ($\nabla\times\mathbf{B}_{\mathrm{pot}} = \nabla\cdot\mathbf{B}_{\mathrm{pot}} = 0$, normalized to $B_{\mathrm{rms,core}} = 1.0$ inside $[-0.6, 0.6]^3$):**
  - `null`: $B_0(x, y, -2z)$;
  - `sep`: $B_0(x(z_0-z)+\alpha x,\; y(-z_0-z)-\alpha y,\; z^2-z_0^2-\frac{1}{2}(x^2+y^2))$, $z_0=0.7, \alpha=0.5$;
  - `qsl`: $B_0(y, x, b_g)$, $b_g \in \{0.3, 1.0, 3.0\}$;
  - No-reconnection control: `--geom qsl --bg 100` (and exact `--geom uniform`, $\mathbf{B}_{\mathrm{pot}}=(0,0,1)$, verified identical to `--bg 100` to 4 significant digits on $32^3$).
- **Non-invasive spatial and mechanism diagnostics added to `code/mhd3d_ct.cpp`:** Integrated with the exact RK2 Heun quadrature alongside total `H_ohm, H_visc` without altering a single floating-point operation of the MHD update (verified bit-for-bit identical on all 19 original CSV columns across all 8 previously fixed $48^3$ runs):
  - `H_ohm_core, H_visc_core`: inside the matched core cube $|x|,|y|,|z| \le 0.6$;
  - `H_ohm_rz, H_visc_rz`: inside $|x|,|y|\le 0.6, |z|\le 0.8$ (spanning both separator nulls at $z=\pm 0.7$);
  - `H_ohm_wall, H_visc_wall`: inside the $z$-wall sheaths $|z|\ge L_z - 0.35 = 1.65$;
  - `H_ohm_cs, H_visc_cs`: inside the instantaneous current sheet $|\mathbf{J}| \ge 0.5 J_{\max}(t)$ (same mask as `L, w, d`);
  - `H_ohm_exc, H_visc_exc`: inside cells with current intensified above initial peak, $|\mathbf{J}| > J_{\max}(0)$;
  - `H_ohm_par, H_ohm_par_core`: parallel Ohmic heating $\eta J_\parallel^2$;
  - `H_visc_comp, H_visc_vort`: compressible $\frac{4}{3}\mu(\nabla\cdot\mathbf{u})^2$ and vortical $\mu|\nabla\times\mathbf{u}|^2$ viscous terms;
  - Optional `--out_prof` 1D $z$-profiles (`data/profiles/*_prof.csv`).
- **Phase 0 Unit Tests (`data/eq_*.csv`, `data/alf_*.csv`):**
  - **Equilibrium hold (`null`, `sep`, `qsl`, $32^3$, $t=1.0$):** `EK = 0`, `dEtot_rel = 0`, `Jmax = 0`, `divB_max = 0` identically.
  - **Periodic standing Alfvén damping (`8×8×64`, $L_z=1.0, k_0=\pi, t=3.0$):** Resistive-only ($\eta=0.02, \nu=0$): `H_ohm = 8.905e-7`, `dEtot_rel = -3.48e-9`, decay rate `-0.2019` vs exact `-0.1974` (`2.3%`). Viscous-only ($\eta=0, \nu=0.02$): `H_visc = 8.899e-7` (`0.07%` match), `dEtot_rel = -4.09e-10`, rate `-0.1971` (`0.16%`). Combined ($\eta=\nu=0.01$): `H_ohm = 4.457e-7`, `H_visc = 4.443e-7`, `dEtot_rel = -2.09e-9`, rate `-0.1996` (`1.14%`).
- **`Phi_max` fixed-sign integration:** `compute_phi_max` integrates `phi += epar * ds` over both legs of each RK4 field line from $z=0$, matching analytic QSL $t=0$ `0.028448` to `0.18%` (`0.028499` on $48^3$). All 20 newly run/rerun $48^3$ runs in Tables 1–2 and all newly run $32^3$ runs use the fixed-sign integral (`Phi_max` is cited only from fixed-sign $48^3$ runs).

---

## 3. Quantitative Tables & Grid Convergence

### Table 1: Cross-Geometry $\mathrm{Pr}_m = 10$ Comparison at $\beta = 0.05$ vs $\beta = 4.0$ ($48^3$, `relax`, $\eta=0.005, \nu=0.05, t=2.0$)

| Run ($48^3$) | $\beta$ | $H_\Omega$ | $H_{\mathrm{visc}}$ | $f_{\mathrm{visc}}$ | $H_{\Omega,c}$ | $H_{\mathrm{visc},c}$ | $f_{\mathrm{visc},c}$ | $\Delta H_{\Omega,c}$ | $\Delta H_{\mathrm{visc},c}$ | $\Delta f_{\mathrm{visc},c}$ | $f_{\mathrm{visc,cs}}$ | $\frac{H_{\mathrm{visc,comp}}}{H_{\mathrm{visc}}}$ | $J_{\max,\mathrm{pk}}$ | $\Phi_{\max,\mathrm{pk}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ctrl_bg100_b005_p10` | 0.05 | 0.0154 | 0.0345 | **69.1%** | 0.0082 | 0.0079 | 49.2% | — | — | — | 10.1% | 6.5% | 4.96 | 0.0300 |
| `null_b005_p10` | 0.05 | 0.0198 | 0.0470 | **70.4%** | 0.0079 | 0.0238 | 75.0% | −0.0003 | +0.0159 | — | 11.2% | 7.2% | 5.96 | 0.0287 |
| `qsl_b005_p10` ($b_g=1$) | 0.05 | 0.0183 | 0.0313 | **63.1%** | 0.0096 | 0.0092 | 49.1% | +0.0014 | +0.0013 | 48.6% | 19.4% | 12.7% | 5.30 | 0.0323 |
| `qsl_bg03_b005_p10` | 0.05 | 0.0194 | 0.0317 | **62.1%** | 0.0124 | 0.0158 | **56.0%** | +0.0043 | +0.0079 | **64.9%** | 31.2% | **30.0%** | 7.16 | 0.0437 |
| `sep_b005_p10` | 0.05 | 0.0217 | 0.0280 | **56.3%** | 0.0143 | 0.0146 | **50.6%** | +0.0061 | +0.0067 | **52.5%** | 26.0% | **31.4%** | 6.97 | 0.0455 |
| `ctrl_bg100_b4_p10` | 4.00 | 0.0153 | 0.0340 | **68.9%** | 0.0081 | 0.0072 | 46.9% | — | — | — | 8.4% | 1.6% | 4.86 | 0.0288 |
| `null_b4_p10` | 4.00 | 0.0200 | 0.0461 | **69.7%** | 0.0082 | 0.0225 | 73.4% | +0.0001 | +0.0154 | — | 6.0% | 1.2% | 4.98 | 0.0283 |
| `qsl_b4_p10` ($b_g=1$) | 4.00 | 0.0189 | 0.0294 | **60.9%** | 0.0096 | 0.0072 | 42.9% | +0.0014 | −0.0000 | — | 15.8% | 3.6% | 4.95 | 0.0293 |
| `qsl_bg03_b4_p10` | 4.00 | 0.0209 | 0.0263 | **55.7%** | 0.0126 | 0.0085 | 40.3% | +0.0045 | +0.0013 | **22.8%** | 11.7% | 8.3% | 5.33 | 0.0337 |
| `sep_b4_p10` | 4.00 | 0.0227 | 0.0214 | 48.5% | 0.0146 | 0.0084 | 36.4% | +0.0065 | +0.0012 | **15.4%** | 10.1% | 7.7% | 5.29 | 0.0362 |

*(Subscript $c$ = core cube $[-0.6,0.6]^3$; $\Delta$ = excess above matched `ctrl_bg100`; $f_{\mathrm{visc,cs}}$ = viscous share inside $|\mathbf{J}|\ge 0.5 J_{\max}(t)$. At $32^3$, `ctrl_bg100_b005_p10_32` and `ctrl_unif_b005_p10_32` both give $f_{\mathrm{visc}}=69.4\%$ [$H_\Omega=0.0150, H_{\mathrm{visc}}=0.0340$], `qsl_b005_p10_32` gives $63.7\%$, and `qsl_b4_p10_32` gives $61.6\%$. In the larger `rz` box $|x|,|y|\le 0.6, |z|\le 0.8$, $\Delta f_{\mathrm{visc,rz}}$ at $\beta=0.05$ is $48.8\%$ for `sep` and $59.8\%$ for `qsl(0.3)`, vs negative $\Delta H_{\mathrm{visc,rz}}$ at $\beta=4.0$.)*

### Table 2: Matched Geometries with Uniform-Field Control ($\beta = 0.1, \mathrm{Pr}_m = 1, 48^3, \eta=\nu=0.005, t=2.0$)

| Run ($48^3$) | $\Delta E_B$ | $H_\Omega$ | $H_{\mathrm{visc}}$ | $f_{\mathrm{visc}}$ | $H_{\Omega,c}$ | $H_{\mathrm{visc},c}$ | $f_{\mathrm{visc},c}$ | $\Delta f_{\mathrm{visc},c}$ | $f_{\mathrm{visc,cs}}$ | $E_{K,\mathrm{pk}}$ | $E_{\mathrm{wave,pk}}$ | $\Phi_{\max}(0)\!\to\!\mathrm{pk}$ | $|\Delta E_{\mathrm{tot}}|/|\Delta E_B|$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ctrl_bg100_b01_p1` | −0.0282 | 0.0182 | 0.0086 | 32.1% | 0.0068 | 0.0017 | 19.6% | — | 2.8% | 0.0315 | 0.0559 | 0.0285→0.0308 | 1.8% |
| `null_b01_p1` | −0.0630 | 0.0338 | 0.0215 | 38.9% | 0.0095 | 0.0107 | 52.9% | 76.8% | 2.5% | 0.0363 | 0.0386 | 0.0143→0.0419 | 3.2% |
| `sep_b01_p1` | −0.0550 | 0.0297 | 0.0152 | 33.8% | 0.0171 | 0.0071 | 29.4% | 34.6% | 12.3% | 0.0189 | 0.0372 | 0.0298→**0.0555** | 5.5% |
| `qsl_bg03_b01` | −0.0563 | 0.0279 | 0.0151 | 35.1% | 0.0147 | 0.0067 | 31.4% | 39.0% | 18.3% | 0.0218 | 0.0417 | 0.0285→**0.0541** | 10.7% |
| `qsl_bg10_b01` | −0.0463 | 0.0263 | 0.0118 | 30.9% | 0.0085 | 0.0023 | 21.2% | 27.1% | 15.8% | 0.0265 | 0.0536 | 0.0285→0.0340 | 5.4% |
| `qsl_bg30_b01` | −0.0328 | 0.0200 | 0.0091 | 31.3% | 0.0070 | 0.0017 | 19.8% | — | 6.5% | 0.0303 | 0.0557 | 0.0285→0.0311 | 1.8% |

### Table 3: Separator $\beta$ & $\mathrm{Pr}_m$ Scaling Grid ($48^3$, `relax`, $\eta=0.005, t=2.0$) & $\mathrm{Pr}_m=1$ Controls

| Run ($48^3$) | $\beta$ | $\mathrm{Pr}_m$ | $\Delta E_B$ | $H_\Omega$ | $H_{\mathrm{visc}}$ | $f_{\mathrm{visc}}$ | $H_{\mathrm{visc}}/H_\Omega$ | $f_{\mathrm{visc},c}$ | $\Delta f_{\mathrm{visc},c}$ | $E_{K,\mathrm{pk}}$ | $|\Delta E_{\mathrm{tot}}|/|\Delta E_B|$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `sep_b005_p025` | 0.05 | 0.25 | −0.0570 | 0.0341 | 0.0069 | 16.9% | 0.20 | — | — | 0.0204 | 7.0% |
| `sep_b005_p05` | 0.05 | 0.50 | −0.0560 | 0.0326 | 0.0110 | 25.2% | 0.34 | — | — | 0.0199 | 7.1% |
| `sep_b005_p1` | 0.05 | 1.00 | −0.0560 | 0.0304 | 0.0158 | 34.2% | 0.52 | 29.9% | 35.2% | 0.0192 | 5.4% |
| `sep_b005_p3` | 0.05 | 3.00 | −0.0540 | 0.0260 | 0.0234 | 47.3% | 0.90 | — | — | 0.0167 | 3.7% |
| `sep_b005_p10` | 0.05 | 10.0 | −0.0510 | 0.0217 | 0.0280 | 56.3% | 1.29 | 50.6% | 52.5% | 0.0122 | 2.0% |
| `sep_b02_p1` | 0.20 | 1.00 | −0.0540 | 0.0289 | 0.0144 | 33.3% | 0.50 | — | — | 0.0185 | 5.6% |
| `sep_b1_p1` | 1.00 | 1.00 | −0.0520 | 0.0279 | 0.0125 | 31.0% | 0.45 | — | — | 0.0181 | 5.8% |
| `sep_b4_p1` | 4.00 | 1.00 | −0.0500 | 0.0296 | 0.0111 | 27.2% | 0.37 | 18.9% | 19.5% | 0.0168 | 8.0% |
| `sep_b4_p3` | 4.00 | 3.00 | −0.0490 | 0.0262 | 0.0171 | 39.5% | 0.65 | — | — | 0.0148 | 4.1% |
| `sep_b4_p10` | 4.00 | 10.0 | −0.0470 | 0.0227 | 0.0214 | 48.5% | 0.94 | 36.4% | 15.4% | 0.0105 | 2.1% |
| `ctrl_bg100_b005_p1` | 0.05 | 1.00 | −0.0282 | 0.0183 | 0.0086 | 32.1% | 0.47 | 19.8% | — | 0.0316 | 1.8% |
| `ctrl_bg100_b4_p1` | 4.00 | 1.00 | −0.0281 | 0.0178 | 0.0083 | 31.8% | 0.47 | 17.9% | — | 0.0299 | 3.2% |

### Table 4: Lundquist Scan (with Control), Driven Cautionary Diagnostics, & Grid Convergence

| Group / Run | $N^3$ | $\beta$ | $\mathrm{Pr}_m$ | $\eta$ | $H_\Omega$ | $H_{\mathrm{visc}}$ | $f_{\mathrm{visc}}$ | Notes / Spatial Diagnostic |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `eta_0.02_p1_48` / `ctrl_bg100_eta0.02_p1` | $48^3$ / $48^3$ | 0.05 | 1.0 | 0.02 | 0.0483 / 0.0419 | 0.0214 / 0.0171 | 30.7% / 29.0% | Excess over ctrl only $+15\%$ $H_\Omega$, $+25\%$ $H_{\mathrm{visc}}$ ($t=0$ decay) |
| `eta_0.01_p1_48` / `ctrl_bg100_eta0.01_p1` | $48^3$ / $48^3$ | 0.05 | 1.0 | 0.01 | 0.0395 / 0.0292 | 0.0191 / 0.0131 | 32.6% / 31.0% | Excess over ctrl $+35\%$ $H_\Omega$, $+45\%$ $H_{\mathrm{visc}}$ |
| `sep_b005_p1` / `ctrl_bg100_b005_p1` | $48^3$ / $48^3$ | 0.05 | 1.0 | 0.005 | 0.0304 / 0.0183 | 0.0158 / 0.0086 | 34.2% / 32.1% | Excess over ctrl $+66\%$ $H_\Omega$, $+84\%$ $H_{\mathrm{visc}}$ |
| `eta_0.0025_p1_48` / `ctrl_bg100_eta0.0025_p1` | $48^3$ / $48^3$ | 0.05 | 1.0 | 0.0025 | 0.0220 / 0.0105 | 0.0123 / 0.0051 | 35.9% / 32.7% | Excess over ctrl $+110\%$ $H_\Omega$, $+141\%$ $H_{\mathrm{visc}}$ |
| `eta_0.0025_b005_p10_48` / `ctrl_bg100_eta0.0025_p10` | $48^3$ / $48^3$ | 0.05 | 10.0 | 0.0025 | 0.0151 / 0.0088 | 0.0268 / 0.0280 | 64.0% / 76.0% | `sep` remains below ctrl globally ($H_{\mathrm{visc}}$ also lower than ctrl) |
| `drv_b005_p1` (cautionary; retracted) | $48^3$ | 0.05 | 1.0 | 0.005 | 0.0042 | 0.0045 | 51.2% | 64.0% of $H_{\mathrm{visc}}$ in $|z|>1.4$ (42.0% in $|z|\ge 1.65$); 1.1% core; $f_{\mathrm{visc,cs}}=25.2\%$ |
| `drv_b005_p1_32` (cautionary; retracted) | $32^3$ | 0.05 | 1.0 | 0.005 | 0.0047 | 0.0070 | 59.6% | 62.8% of $H_{\mathrm{visc}}$ in $|z|>1.4$; 2.3% core; $f_{\mathrm{visc,cs}}=29.0\%$ |
| `drv_bg100_b005_p1` / `drv_bg100_b005_p1_32` | $48^3$ / $32^3$ | 0.05 | 1.0 | 0.005 | 0.0002 / 0.0002 | 0.0002 / 0.0003 | 59.7% / 64.7% | Control exceeds `drv_b005_p1` at both grids; 69.4% of $H_{\mathrm{visc}}$ in $|z|>1.4$ at $48^3$ |
| `drv_b005_p10_32` / `drv_bg100_b005_p10_32` | $32^3$ / $32^3$ | 0.05 | 10.0 | 0.005 | 0.0039 / 0.0002 | 0.0164 / 0.0013 | 80.8% / 87.3% | $48^3$ `drv_b005_p10`: 74.9%; wall-layer dominated |
| Conv `sep_b005_p1` ($32^3\to 48^3\to 64^3$) | $32\text{–}64^3$ | 0.05 | 1.0 | 0.005 | 0.0279→0.0315 | 0.0156→0.0160 | 35.8→34.2→33.7% | $dE_{\mathrm{rel}}$: $-2.93\text{e-}5\to -1.31\text{e-}5$ ($N^{-1.16}$) |
| Conv `sep_b005_p10` ($32^3\to 48^3\to 64^3$) | $32\text{–}64^3$ | 0.05 | 10.0 | 0.005 | 0.0207→0.0221 | 0.0279→0.0281 | 57.5→56.3→55.9% | $dE_{\mathrm{rel}}$: $-1.28\text{e-}5\to -4.03\text{e-}6$ ($N^{-1.67}$) |
| Conv `ctrl_bg100_b005_p10` ($32^3\to 48^3$) | $32\text{–}48^3$ | 0.05 | 10.0 | 0.005 | 0.0150→0.0154 | 0.0340→0.0345 | 69.4→69.1% | $dE_{\mathrm{rel}}$: $-4.54\text{e-}5\to -2.06\text{e-}5$ ($N^{-1.95}$) |
| Conv `qsl` ($b_g=0.3/1/3$, $48^3\to 64^3$) | $48\text{–}64^3$ | 0.10 | 1.0 | 0.005 | 0.0279→0.0292 | 0.0151→0.0153 | $\le 0.7$ pp shift | $b_g=0.3$: 35.1→34.4%; $1.0$: 30.9→30.3%; $3.0$: 31.3→31.2% |

*(Amplitude $a_0 \in \{0.10, 0.25, 0.50\}$ on $32^3$ leaves `sep` global $f_{\mathrm{visc}}$ nearly invariant at $37.1\%, 35.8\%, 35.7\%$. Extending $t=2\to 4$ on $32^3$ with matched `t4_ctrl_bg100` controls gives: at $\mathrm{Pr}_m=1$, `sep` $36.9\%$ vs ctrl $31.9\%$ with baseline-subtracted core excess $\Delta f_{\mathrm{visc},c}=37.3\%$; at $\mathrm{Pr}_m=10$, `sep` $51.6\%$ vs ctrl $64.4\%$ with $\Delta f_{\mathrm{visc},c}=43.5\%$ and current-sheet $f_{\mathrm{visc,cs}}=22.9\%$. Excluding the $t\in[0,0.2]$ initial transient on $48^3$ at $\mathrm{Pr}_m=10$ sharpens the core-excess $\beta$ contrast: `sep` $\Delta f_{\mathrm{visc},c}$ rises from $7.5\%$ ($\beta=4$) to $46.4\%$ ($\beta=0.05$) over $t\in[0.2,2.0]$ [and negative to $49.8\%$ over $t\in[0.2,1.0]$], and `qsl(0.3)` rises from $8.9\%$ to $58.1\%$ [$12.3\%\to 61.1\%$], while `ctrl_bg100` stays at $73.0\text{–}74.7\%$ globally and $f_{\mathrm{visc,cs}}\le 28.5\%$.)*

---

## 4. Weakest Step & What Remains Open

- **Weakest steps:**
  1. **Relaxation-perturbation entanglement & box-size sensitivity:** Even after subtracting `ctrl_bg100` inside the core box, undriven relaxation of an imposed $A_z$ filament mixes initial current decay, transient Alfvén-wave launch, and hyperbolic collapse. Expanding the core box from $[-0.6, 0.6]^3$ to $|x|,|y|\le 0.6, |z|\le 0.8$ shifts $\Delta f_{\mathrm{visc}}$ by $\sim 3\text{–}5$ pp (`sep` $\beta=0.05, \mathrm{Pr}_m=10$: $52.5\% \to 48.8\%$; `qsl(0.3)`: $64.9\% \to 59.8\%$), so low-$\beta$ core excess at $\mathrm{Pr}_m=10$ is best stated as comparable to Ohmic ($\sim 49\text{–}53\%$) for `sep` and moderately viscous-dominant ($\sim 60\text{–}65\%$) for `qsl(0.3)`, vs strongly Ohmic-dominant ($\le 23\%$) at $\beta=4.0$.
  2. **Axisymmetric perturbation on `null`:** The axisymmetric $A_z(r,z)$ perturbation excites torsional shear/phase mixing around the spine-fan null rather than non-axisymmetric spine-fan collapse, leaving `null` nearly $\beta$-independent; non-axisymmetric null collapse remains to be tested.
  3. **Staggering-induced total-energy residual & closed reflecting walls:** Pairing cell-centered $\mathbf{u}\cdot(\mathbf{J}_c\times\mathbf{B}_{cc})$ with edge-centered $-(\mathbf{u}\times\mathbf{B})\cdot\mathbf{J}$ leaves a grid-convergent residual ($0.8\text{–}10.7\%$ of $|\Delta E_B|$ in $48^3/64^3$; up to $17.4\%$ in coarse $32^3$ runs), and closed walls reflect escaping waves back into `core_r`. In `driven` mode, boundary-layer shear dominates at $t=3.0$ and is not converged at $48^3$.
- **Still open:**
  1. Nonthermal/accelerated particle share (requires 3D kinetic PIC or coupled hybrid/test-particle modeling at low $\beta$);
  2. High coronal Lundquist numbers $S \sim 10^8\text{–}10^{12}$ (plasmoid-mediated turbulent reconnection);
  3. Anisotropic Braginskii parallel viscosity (dominant in magnetized low-$\beta$ coronal plasma) rather than isotropic Newtonian $\nu$, and open wave-absorbing boundaries;
  4. Long-time, grid-converged steady-state boundary-driven reconnection with wall-layer separation, and non-axisymmetric 3D null spine-fan collapse.

---

## 5. Closest Prior Result & Reproduction

- **Stevenson & Parnell (2015), *JGR* (arXiv:1509.07729, Sec. 6.4 & Sec. 7):** High-$\beta$ ($\bar\beta=4.8$) near-MHS separator with anomalous resistivity ($\eta_d=0.001, j_{\mathrm{crit}}=10$) and uniform background kinematic viscosity ($\nu=0.01$) converted $99.77\%$ Ohmic vs $0.23\%$ viscous; leaves open when low $\beta$ yields greater viscous than Ohmic heating. Our baseline-subtracted core results show that even at $\mathrm{Pr}_m=10$, high-$\beta$ separator collapse produces overwhelmingly Ohmic core excess ($\Delta f_{\mathrm{visc},c} \le 15\%$), whereas low $\beta$ unlocks substantial compressible viscous heating ($\sim 49\text{–}53\%$ in `sep`, $\sim 60\text{–}65\%$ in `qsl(b_g=0.3)`) in the surrounding collapse zone while Ohmic heating still dominates inside the resistive sheet core.
- **Pontin, Galsgaard & Klimchuk (2026), *ApJ* (arXiv:2606.29429):** Braided resistive MHD at $\mathrm{Pr}_m \sim 1$ finds Joule dissipation exceeds viscous by $\sim 3\times$ (consistent with our $\mathrm{Pr}_m=1$ `sep` and `qsl` relaxation runs, where Ohmic heating dominates globally, in the core, and inside the current sheet).
- **Olshevsky et al. (2013), *PRL* 111, 045002 (arXiv:1509.07969):** 3D PIC null-point cluster converts $>85\%$ of magnetic energy to particle energy (thermal energy in the closing summary).
- **Reproduce:**
```bash
g++ -O3 -march=native -fopenmp -std=c++17 -Wall -Wextra \
  code/mhd3d_ct.cpp -o mhd3d_ct -lm
# Example: 48^3 separator and matched no-reconnection control (beta=0.05, Pr_m=10)
OMP_NUM_THREADS=2 ./mhd3d_ct --geom sep --mode relax --nx 48 --ny 48 --nz 48 \
  --sx 1.8 --sy 1.8 --sz 1.0 --beta 0.05 --eta 0.005 --nu 0.05 --a0 0.25 \
  --num_damp 0.0 --t_end 2.0 --dt_out 0.1 --n_seed 19 --threads 2 \
  --out_csv data/runs/sep_b005_p10.csv --out_meta data/runs/sep_b005_p10.meta \
  --out_prof data/profiles/sep_b005_p10_prof.csv
OMP_NUM_THREADS=2 ./mhd3d_ct --geom qsl --bg 100 --mode relax --nx 48 --ny 48 --nz 48 \
  --sx 1.8 --sy 1.8 --sz 1.0 --beta 0.05 --eta 0.005 --nu 0.05 --a0 0.25 \
  --num_damp 0.0 --t_end 2.0 --dt_out 0.1 --n_seed 19 --threads 2 \
  --out_csv data/runs/ctrl_bg100_b005_p10.csv --out_meta data/runs/ctrl_bg100_b005_p10.meta \
  --out_prof data/profiles/ctrl_bg100_b005_p10_prof.csv
# Regenerate summary_pc004829.json, scaling_fit.json, control_comparison.json, and all 5 figures:
python3 code/analyze_pc004829.py
```
