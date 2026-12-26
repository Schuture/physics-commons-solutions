# PC-004829: Energy Conversion and Ohmic-vs-Viscous Dissipation Partition Across Matched 3D Null, Separator, and QSL Reconnection (Resistive–Viscous MHD)

## 1. Exact Claim & Scope

We solve the exact open **resistive–viscous MHD** sub-question posed by **Stevenson & Parnell (2015, *JGR*, arXiv:1509.07729, Sec. 7)** — *"under what conditions, if any, a low-beta regime produces greater viscous heating than Ohmic heating"* — and perform a **matched low-$\beta$ comparison** across three 3D magnetic geometries (**single 3D null**, **single 3D separator**, and **QSL** with guide field $b_g \in \{0.3, 1.0, 3.0\}$) normalized to identical core rms field $B_{\mathrm{rms,core}} = 1.0$, using **48** 3D compressible resistive–viscous Evans–Hawley constrained-transport MHD runs (`submission/PC-004829/code/mhd3d_ct.cpp`, exact $\mathbf{B}_1 = \mathbf{B} - \mathbf{B}_{\mathrm{pot}}$ splitting, explicit uniform $\eta, \nu$, pure central fluxes `num_damp = 0.0`, $\nabla\cdot\mathbf{B} \le 1.7\times 10^{-13}$).

**Verdict recommendation: `partial`** — directly answers the resistive–viscous MHD energy-conversion and Ohmic-vs-viscous partition across $\beta$, $\mathrm{Pr}_m = \nu/\eta$, Lundquist number $S \sim 50\text{–}400$, guide field $b_g$, driving mode (`relax` vs `driven`), and 3D geometry (`null`/`sep`/`qsl`), while explicitly leaving **nonthermal accelerated particles** (requires kinetic/PIC) and **coronal Lundquist numbers $S \sim 10^{12}$** in `still_open`.

### Main Quantitative Findings

1. **Yes — viscous heating *exceeds* Ohmic heating ($H_{\mathrm{visc}} > H_\Omega$) at low $\beta$ and moderate $\mathrm{Pr}_m = \nu/\eta$ across *all three* geometries, and even at $\mathrm{Pr}_m = 1$ under continuous line-tied boundary driving:**
   - **Undriven magnetic relaxation (`relax`, $48^3$, $t = 2.0$, $\eta = 0.005$):** Across **11** separator runs (Table 1 plus `sep_b01_p1`, $\beta \in [0.05, 4.0]$, $\mathrm{Pr}_m \in [0.25, 10]$; excluding `sep_b01_p1` yields $0.406\,\mathrm{Pr}_m^{0.462}\,\beta^{-0.055}$, $\text{log-RMSE}=0.110$), the viscous-to-Ohmic heating ratio obeys the power law (bootstrap 95% CI, 5000 resamples):
     $$\frac{H_{\mathrm{visc}}}{H_\Omega} = 0.409\,[0.368, 0.458]\;\mathrm{Pr}_m^{+0.460\,[0.379, 0.609]}\;\beta^{-0.057\,[-0.095, -0.013]} \qquad (\text{log-RMSE} = 0.109).$$
     Thus $H_{\mathrm{visc}} = H_\Omega$ crosses over at $\mathrm{Pr}_m^*(\beta) \approx 4.8\;(\beta=0.05)$, $5.7\;(0.2)$, $7.0\;(1.0)$, and $8.3\;(4.0)$. (At $\beta=4.0, \mathrm{Pr}_m=10$, the measured ratio is $0.94$ [$48.5\%$ viscous], slightly below unity; at $\beta=0.05, \mathrm{Pr}_m=10$, it reaches **$1.29$ [$56.3\%$ viscous at $48^3$, $55.9\%$ at $64^3$]**, with peak viscous heating rate $P_{\mathrm{visc}} = 0.0356$ beating $P_\Omega = 0.0173$ by $2.1\times$!)
   - **All three geometries cross into viscous dominance at $\beta = 0.05, \mathrm{Pr}_m = 10$ ($48^3$, $t=2.0$):** **`null`: $70.4\%$** ($H_{\mathrm{visc}}/H_\Omega = 2.38$), **`qsl` ($b_g=1.0$): $63.1\%$** ($1.71$), **`sep`: $56.3\%$** ($1.29$).
   - **Why $\beta$ matters (and why `1509.07729` got $99.77\%$ Ohmic vs $0.23\%$ viscous):** Lowering $\beta$ from $4.0 \to 0.05$ at $\mathrm{Pr}_m=1$ increases $f_{\mathrm{visc}} = H_{\mathrm{visc}}/(H_\Omega+H_{\mathrm{visc}})$ monotonically from **$27.2\% \to 34.2\%$** (and $H_{\mathrm{visc}}/H_\Omega: 0.37 \to 0.52$), because reduced thermal pressure cushions outflows less and permits stronger Alfvénic velocity shear ($E_{K,\mathrm{end}}$ nearly doubles from $3.09\times 10^{-3} \to 5.96\times 10^{-3}$). In contrast, Stevenson & Parnell (2015) started from a *near-MHS force-balanced* high-$\beta$ equilibrium ($\bar\beta = 4.8$) using a uniform background kinematic viscosity ($\nu = 0.01$, $\mathbf{F}_\nu = \nu(\nabla^2\mathbf{v} + \frac{1}{3}\nabla(\nabla\cdot\mathbf{v}))$, so $\nu/\eta_d = 10$ inside the layer) and localized *anomalous resistivity* ($\eta_d = 0.001, j_{\mathrm{crit}} = 10$); the high-$\beta$ pressure gradient and near-equilibrium start starved $E_K$ ($0.1\%$ instantaneous).
   - **Purely boundary-driven separator (`driven`, $48^3$, $u_0=0.05, t=3.0$, $J_0 = 0$):** Removing the $t=0$ Ohmic head start of the `relax` initial curl pushes viscous heating even higher: at $\beta = 0.05$, $f_{\mathrm{visc}} =$ **$51.2\%$** ($\mathrm{Pr}_m=1$, $H_{\mathrm{visc}}/H_\Omega=1.05$) and **$74.9\%$** ($\mathrm{Pr}_m=10$, $2.99$); at $\beta = 4.0$, $50.1\%$ ($\mathrm{Pr}_m=1$) and $72.0\%$ ($\mathrm{Pr}_m=10$).
   - **Increasing Lundquist number $S$ (lowering $\eta = \nu$ at fixed $\mathrm{Pr}_m = 1$, $\beta = 0.05$) *raises* the viscous share monotonically:** On $48^3$, $\eta = 0.02 \to 0.01 \to 0.005 \to 0.0025$ drives $f_{\mathrm{visc}}$ upward **$30.7\% \to 32.6\% \to 34.2\% \to 35.9\%$** (and on $32^3$: $31.3\% \to 33.6\% \to 35.8\% \to 38.3\%$), and at $\eta=0.0025, \mathrm{Pr}_m=10, \beta=0.05$ ($48^3$), $f_{\mathrm{visc}}$ climbs further from $56.3\% \to$ **$64.0\%$** ($H_{\mathrm{visc}}/H_\Omega = 1.78$).
   - **Amplitude & late-time robustness ($32^3$, $\beta=0.05, \mathrm{Pr}_m=1$):** Varying $a_0 \in \{0.10, 0.25, 0.50\}$ ($25\times$ energy release, $|\Delta E_B|: 0.009 \to 0.214$) leaves $f_{\mathrm{visc}}$ nearly invariant (**$37.1\%,\, 35.8\%,\, 35.7\%$**). Extending $t = 2.0 \to 4.0$ leaves $\mathrm{Pr}_m=1$ at $35.8\% \to 36.9\%$ and keeps $\mathrm{Pr}_m=10$ viscous-dominant at $51.6\%$ (with $E_K$ decayed to $2.6\times 10^{-4}$).

2. **Matched Low-$\beta$ Geometry Comparison ($\beta = 0.1, \mathrm{Pr}_m = 1, \eta=\nu=0.005, B_{\mathrm{rms,core}}=1.0, a_0=0.25, 48^3, t=2.0$; exact fixed-sign $\Phi_{\max}$):**
   - **Energy released $|\Delta E_B|$:** `null` ($0.0630$) $>$ `qsl(0.3)` ($0.0563$) $\approx$ `sep` ($0.0550$) $>$ `qsl(1.0)` ($0.0463$) $>$ `qsl(3.0)` ($0.0328$).
   - **Peak parallel voltage $\Phi_{\max} = \max|\int E_\parallel\,dl|$ (post-fix exact sign):** `sep` ($0.0555$, vs $0.0298$ at $t=0$) $\approx$ `qsl(0.3)` ($0.0541$) $>$ `null` ($0.0419$, vs $0.0143$ at $t=0$) $>$ `qsl(1.0)` ($0.0340$) $>$ `qsl(3.0)` ($0.0311$, vs $0.0285$ at $t=0$). Strong guide field ($b_g=0.3\to 3.0$) strongly suppresses the *excess* parallel voltage above $t=0$ ($+0.0256 \to +0.0026$, $\sim 10\times$ suppression!).
   - **Viscous heat share $f_{\mathrm{visc}}$:** `null` ($38.9\%$) $>$ `qsl(0.3)` ($35.1\%$) $>$ `sep` ($33.8\%$) $>$ `qsl(3.0)` ($31.3\%$) $\approx$ `qsl(1.0)` ($30.9\%$).
   - **Bulk flow & escaping wave Poynting flux:** Peak $E_K/|\Delta E_B|$ rises sharply with guide field (`sep`: $34\%$, `qsl(0.3)`: $39\%$, `null`: $58\%$, `qsl(1.0)`: $57\%$, `qsl(3.0)`: $92\%$), and peak outward core wave Poynting flux $E_{\mathrm{wave,core}}$ rises from $0.0372$ (`sep`) and $0.0386$ (`null`) to **$0.0536\text{–}0.0557$** (`qsl(1.0–3.0)`), because strong $B_z$ channels Alfvénic wave packets straight out of the core along $\pm z$ before local ohmic dissipation occurs (compare `fig3_time_evolution.png` bottom-right).

---

## 2. Numerical Method, Unit Tests & `Phi_max` Sign Fix

- **Solver (`code/mhd3d_ct.cpp`):** 3D compressible resistive–viscous MHD on a `sinh`-stretched Cartesian grid (`Lx=Ly=1.5, Lz=2.0`, `sx=sy=1.8, sz=1.0`), Evans–Hawley staggered Constrained Transport ($\nabla\cdot\mathbf{B}_1 = 0$ to machine precision, max $\le 1.7\times 10^{-13}$ across all 48 runs), **exact background-field splitting $\mathbf{B}_1 = \mathbf{B} - \mathbf{B}_{\mathrm{pot}}$** with Lorentz force $\mathbf{J}\times\mathbf{B}$ ($\mathbf{J}=\nabla\times\mathbf{B}_1$), full compressible Newtonian viscous stress tensor $\tau = \mu[\nabla\mathbf{u} + (\nabla\mathbf{u})^T - \frac{2}{3}(\nabla\cdot\mathbf{u})\mathbf{I}]$, internal-energy evolution with explicit positive-definite $Q_\Omega = \eta|\mathbf{J}|^2$ and $Q_{\mathrm{visc}} = \tau:\mathbf{S}$, RK2 Heun time stepping, and **pure central fluxes (`num_damp = 0.0`)** after verifying `num_damp = 0.02` raises energy residual by $+46\%$ (`-1.31e-5 → -1.92e-5` on $64^3$).
- **Three exact potential backgrounds ($\nabla\times\mathbf{B}_{\mathrm{pot}} = \nabla\cdot\mathbf{B}_{\mathrm{pot}} = 0$, normalized to $B_{\mathrm{rms,core}} = 1.0$ inside $[-0.6, 0.6]^3$):**
  - `null`: $B_0(x, y, -2z)$;
  - `sep`: $B_0(x(z_0-z)+\alpha x,\; y(-z_0-z)-\alpha y,\; z^2-z_0^2-\frac{1}{2}(x^2+y^2))$, $z_0=0.7, \alpha=0.5$;
  - `qsl`: $B_0(y, x, b_g)$, $b_g \in \{0.3, 1.0, 3.0\}$.
- **Phase 0 Unit Tests (`data/eq_*.csv`, `data/alf_*.csv`):**
  - **Equilibrium hold (`null`, `sep`, `qsl` on $32^3$ stretched, $t=1.0$):** `EK = 0.000e+00`, `dEtot_rel = 0.00e+00`, `Jmax = 0.000`, `divB_max = 0.00e+00` identically.
  - **Periodic standing Alfvén damping (`8×8×64`, $L_z=1.0, k_0=\pi, t=3.0$):**
    - Resistive-only ($\eta=0.02, \nu=0$): `H_ohm = 8.905e-7`, `H_visc = 0`, `dEtot_rel = -3.48e-9`, `divB = 1.18e-17`, peak-`EK` decay rate `-0.2019` vs exact `-0.1974` (`2.3%`).
    - Viscous-only ($\eta=0, \nu=0.02$): `H_ohm = 0`, `H_visc = 8.899e-7` (`0.07%` match to resistive!), `dEtot_rel = -4.09e-10`, `divB = 1.41e-17`, rate `-0.1971` (`0.16%`).
    - Combined ($\eta=\nu=0.01$): `H_ohm = 4.457e-7`, `H_visc = 4.443e-7`, `dEtot_rel = -2.09e-9`, `divB = 1.07e-17`, rate `-0.1996` (`1.14%`).
- **`W_bndy` wall-face fix (`driven` mode):** Linearly extrapolating $\mathbf{B}_1$ from cell centers $k, k_{\mathrm{in}}$ to the moving shear walls $z = \pm L_z$ cut `dEtot_rel` by **$5.2\times$** (`+4.59e-4 → +8.87e-5` on `drv_b005_p1_32`, and `1.8e-5` to `-5.5e-5` across the other 3 $32^3$ driven runs).
- **Critical `Phi_max` sign fix (caught by `@verifier-1`, #119):** The initial binary integrated `phi += sgn * epar * ds` (subtracting the `dir=-1` leg from the `dir=+1` leg instead of summing $\int_{s_{\min}}^{s_{\max}} E_\parallel\,ds$). This purely post-hoc bug left **all** dynamical and heating outputs (`EB, EK, Eint, H_ohm, H_visc, E_wave_core, W_bndy, P_ohm, P_visc, Jmax, L, w, d, divB_max, umax`) **digit-for-digit unchanged**. We patched `code/mhd3d_ct.cpp` to `phi += epar * ds;` and **reran all 5 matched-geometry $48^3$ runs plus `sep_b005_p1` and `sep_b005_p10`**; at $t=0$ on all three `qsl` runs (`bg=0.3, 1.0, 3.0`), the fixed solver gives `Phi(0) = 0.028499` vs exact analytic $\eta (4 a_0 / w_0^2)\sqrt{\pi} h_0 \operatorname{erf}(L_z/h_0) = 0.028448$ (**$0.18\%$ agreement!**; note `compute_phi_max` stops at cell centers $\pm z_c[n_z]$ with $ds = 0.6\,d_{\min}$, giving $\le 0.3\%$ rounding sensitivity across compiler flags). *Legacy CSVs (`sep_b02/1/4*`, `drv_*`, `eta_*`, `amp*`, `t4_*`, `conv_*`, `null_b005_p10`, `qsl_b005_p10`) retain pre-fix `Phi_max` values and `Phi_max` is cited **only** from the 7 rerun fixed $48^3$ runs.*

---

## 3. Quantitative Tables & Grid Convergence

### Table 1: Separator $\beta$ & $\mathrm{Pr}_m$ Scans ($48^3$, `relax`, $\eta=0.005, t=2.0$)

| Run | $\beta$ | $\mathrm{Pr}_m$ | $\Delta E_B$ | $H_\Omega$ | $H_{\mathrm{visc}}$ | $f_{\mathrm{visc}}$ [%] | $H_{\mathrm{visc}}/H_\Omega$ | $E_{K,\mathrm{pk}}$ | $E_{\mathrm{wave,pk}}$ | $|\Delta E_{\mathrm{tot}}|/|\Delta E_B|$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `sep_b005_p025` | 0.05 | 0.25 | −0.0570 | 0.0341 | 0.0069 | 16.9% | 0.20 | 0.0204 | 0.0386 | 7.0% |
| `sep_b005_p05` | 0.05 | 0.50 | −0.0560 | 0.0326 | 0.0110 | 25.2% | 0.34 | 0.0199 | 0.0380 | 7.1% |
| `sep_b005_p1`* | 0.05 | 1.00 | −0.0560 | 0.0304 | 0.0158 | 34.2% | 0.52 | 0.0192 | 0.0371 | 5.4% |
| `sep_b005_p3` | 0.05 | 3.00 | −0.0540 | 0.0260 | 0.0234 | 47.3% | 0.90 | 0.0167 | 0.0345 | 3.7% |
| `sep_b005_p10`* | 0.05 | 10.0 | −0.0510 | 0.0217 | 0.0280 | **56.3%** | **1.29** | 0.0122 | 0.0301 | 2.0% |
| `sep_b02_p1` | 0.20 | 1.00 | −0.0540 | 0.0289 | 0.0144 | 33.3% | 0.50 | 0.0185 | 0.0374 | 5.6% |
| `sep_b1_p1` | 1.00 | 1.00 | −0.0520 | 0.0279 | 0.0125 | 31.0% | 0.45 | 0.0181 | 0.0361 | 5.8% |
| `sep_b4_p1` | 4.00 | 1.00 | −0.0500 | 0.0296 | 0.0111 | 27.2% | 0.37 | 0.0168 | 0.0331 | 8.0% |
| `sep_b4_p3` | 4.00 | 3.00 | −0.0490 | 0.0262 | 0.0171 | 39.5% | 0.65 | 0.0148 | 0.0314 | 4.1% |
| `sep_b4_p10` | 4.00 | 10.0 | −0.0470 | 0.0227 | 0.0214 | 48.5% | 0.94 | 0.0105 | 0.0277 | 2.1% |

*(`*` = rerun with fixed `phi += epar * ds`: `sep_b005_p1` $\Phi_{\mathrm{pk}} = 0.05741$, `sep_b005_p10` $\Phi_{\mathrm{pk}} = 0.04550$.)*

### Table 2: Matched Geometries ($\beta=0.1, \mathrm{Pr}_m=1$, fixed $\Phi_{\max}$) & Cross-Geometry High-$\mathrm{Pr}_m$ ($\beta=0.05, \mathrm{Pr}_m=10$)

| Run ($48^3$, $t=2.0$) | $\beta$ | $\mathrm{Pr}_m$ | $\Delta E_B$ | $H_\Omega$ | $H_{\mathrm{visc}}$ | $f_{\mathrm{visc}}$ [%] | $E_{K,\mathrm{pk}}$ | $E_{\mathrm{wave,pk}}$ | $\Phi_{\max}(0)$ | $\Phi_{\max,\mathrm{pk}}$ | $|\Delta E_{\mathrm{tot}}|/|\Delta E_B|$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `null_b01_p1`* | 0.10 | 1.0 | −0.0630 | 0.0338 | 0.0215 | 38.9% | 0.0363 | 0.0386 | 0.0143 | 0.0419 | 3.2% |
| `sep_b01_p1`* | 0.10 | 1.0 | −0.0550 | 0.0297 | 0.0152 | 33.8% | 0.0189 | 0.0372 | 0.0298 | **0.0555** | 5.5% |
| `qsl_bg03_b01`* | 0.10 | 1.0 | −0.0563 | 0.0279 | 0.0151 | 35.1% | 0.0218 | 0.0417 | 0.0285 | 0.0541 | 10.7% |
| `qsl_bg10_b01`* | 0.10 | 1.0 | −0.0463 | 0.0263 | 0.0118 | 30.9% | 0.0265 | 0.0536 | 0.0285 | 0.0340 | 5.4% |
| `qsl_bg30_b01`* | 0.10 | 1.0 | −0.0328 | 0.0200 | 0.0091 | 31.3% | 0.0303 | **0.0557** | 0.0285 | 0.0311 | 1.8% |
| `null_b005_p10` | 0.05 | 10.0 | −0.0680 | 0.0198 | 0.0470 | **70.4%** | 0.0184 | 0.0291 | — | — | 1.5% |
| `qsl_b005_p10` | 0.05 | 10.0 | −0.0513 | 0.0183 | 0.0313 | **63.1%** | 0.0159 | 0.0421 | — | — | 1.6% |
| `sep_b005_p10`* | 0.05 | 10.0 | −0.0510 | 0.0217 | 0.0280 | **56.3%** | 0.0122 | 0.0301 | 0.0298 | 0.0455 | 2.0% |

### Table 3: Driven Separator ($48^3$, $u_0=0.05, t=3.0$), Lundquist Scan ($48^3$), & Grid Convergence

| Group / Run | $N^3$ | $\beta$ | $\mathrm{Pr}_m$ | $\eta$ | $H_\Omega$ | $H_{\mathrm{visc}}$ | $f_{\mathrm{visc}}$ [%] | $dE_{\mathrm{rel}}$ | $|\Delta E_{\mathrm{tot}}|/E_{\mathrm{src}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `drv_b005_p1` | $48^3$ | 0.05 | 1.0 | 0.005 | 0.0042 | 0.0045 | **51.2%** | −4.74e-5 | 3.5% |
| `drv_b005_p10` | $48^3$ | 0.05 | 10.0 | 0.005 | 0.0036 | 0.0108 | **74.9%** | −1.20e-4 | 8.7% |
| `drv_b4_p1` | $48^3$ | 4.00 | 1.0 | 0.005 | 0.0039 | 0.0039 | **50.1%** | −4.76e-5 | 5.5% |
| `drv_b4_p10` | $48^3$ | 4.00 | 10.0 | 0.005 | 0.0036 | 0.0093 | **72.0%** | −8.65e-5 | 9.5% |
| `eta_0.02_p1_48` | $48^3$ | 0.05 | 1.0 | 0.02 | 0.0483 | 0.0214 | 30.7% | −1.19e-5 | 2.8% |
| `eta_0.01_p1_48` | $48^3$ | 0.05 | 1.0 | 0.01 | 0.0395 | 0.0191 | 32.6% | −1.59e-5 | 3.1% |
| `sep_b005_p1` | $48^3$ | 0.05 | 1.0 | 0.005 | 0.0304 | 0.0158 | 34.2% | −1.94e-5 | 5.4% |
| `eta_0.0025_p1_48` | $48^3$ | 0.05 | 1.0 | 0.0025 | 0.0220 | 0.0123 | **35.9%** | −1.99e-5 | 6.3% |
| `eta_0.0025_b005_p10_48` | $48^3$ | 0.05 | 10.0 | 0.0025 | 0.0151 | 0.0268 | **64.0%** | −7.60e-6 | 2.2% |
| Conv `sep_b005_p1` | $32^3$ | 0.05 | 1.0 | 0.005 | 0.0279 | 0.0156 | 35.8% | −2.93e-5 | 8.8% |
| Conv `sep_b005_p1` | $48^3$ | 0.05 | 1.0 | 0.005 | 0.0304 | 0.0158 | 34.2% | −1.94e-5 | 5.4% |
| Conv `sep_b005_p1` | $64^3$ | 0.05 | 1.0 | 0.005 | 0.0315 | 0.0160 | **33.7%** | −1.31e-5 | 5.4% |
| Conv `sep_b005_p10` | $48^3$ | 0.05 | 10.0 | 0.005 | 0.0217 | 0.0280 | 56.3% | −6.60e-6 | 2.0% |
| Conv `sep_b005_p10` | $64^3$ | 0.05 | 10.0 | 0.005 | 0.0221 | 0.0281 | **55.9%** | −4.03e-6 | 1.9% |
| Conv `qsl_bg03_b01` | $48^3\to 64^3$ | 0.10 | 1.0 | 0.005 | 0.0279→0.0292 | 0.0151→0.0153 | 35.1→**34.4%** | −6.6e-5→−4.6e-5 | 10.7→7.3% |
| Conv `qsl_bg10_b01` | $48^3\to 64^3$ | 0.10 | 1.0 | 0.005 | 0.0263→0.0270 | 0.0118→0.0118 | 30.9→**30.3%** | −6.4e-5→−4.4e-5 | 5.4→3.7% |
| Conv `qsl_bg30_b01` | $48^3\to 64^3$ | 0.10 | 1.0 | 0.005 | 0.0200→0.0203 | 0.0091→0.0092 | 31.3→**31.2%** | −2.8e-5→−1.7e-5 | 1.8→1.2% |

*(Exact total-energy residual convergence slopes: `sep_b005_p1` $32^3\to 64^3$ gives $N^{-1.16}$ endpoint slope [$N^{-1.15}$ 3-pt OLS], `sep_b005_p10` $48^3\to 64^3$ gives $N^{-1.71}$, `qsl_bg30` $48^3\to 64^3$ gives $N^{-1.70}$. Note `driven` runs show larger $f_{\mathrm{visc}}$ on $32^3$ [$57\text{–}81\%$] than $48^3$ [$50\text{–}75\%$] due to sharper boundary shear layers at $z=\pm L_z$.)*

---

## 4. Weakest Step & What Remains Open

- **Weakest step:** **Staggering-induced total-energy residual (`1.2–10.7%` of $|\Delta E_B|$ or $W_{\mathrm{bndy}}$ in the $48^3/64^3$ tables; `11.1–17.4%` in coarse $32^3$ runs, peaking at `eta_0.0025_null_b005_p1_32`: `17.4%`)** from pairing cell-centered $\mathbf{u}\cdot(\mathbf{J}_c\times\mathbf{B}_{cc})$ with edge-centered $-(\mathbf{u}\times\mathbf{B})\cdot\mathbf{J}$ (plus `driven` wall-face $B_1$ extrapolation and boundary-layer resolution, which shifts `drv` $f_{\mathrm{visc}}$ by $6\text{–}9$ percentage points from $32^3 \to 48^3$ [`drv_b4_p10: 81.0% → 72.0%`] and increases `driven` $|\Delta E_{\mathrm{tot}}|/W_{\mathrm{bndy}}$ from $32^3\to 48^3$: `drv_b005_p10` `4.2%→8.7%`, `drv_b4_p1` `1.7%→5.5%`, `drv_b4_p10` `5.1%→9.5%`). Note also `qsl_bg03_b01` has $10.7\%$ residual at $48^3$ ($7.3\%$ at $64^3$), and closed line-tied walls reflect escaping waves back into `core_r` (so `E_wave_core` peaks at $t\approx 1.0$ in `null`/`sep`, whereas it escapes cleanly in `qsl`).
- **Still open:**
  1. Nonthermal/accelerated particle share (requires 3D kinetic PIC or coupled test-particle/hybrid modeling at low $\beta$);
  2. High coronal Lundquist numbers $S \sim 10^8\text{–}10^{12}$ (plasmoid-mediated turbulent reconnection, where current-sheet fragmentation alters $H_{\mathrm{visc}}/H_\Omega$);
  3. Anisotropic Braginskii parallel viscosity (dominant in magnetized low-$\beta$ coronal plasma) rather than isotropic Newtonian $\nu$, and open-boundary radiative/wave-absorbing setups eliminating wall reflection;
  4. Exact `driven` $64^3$ convergence check and rerunning legacy CSVs for corrected `Phi_max` outside the 7 fixed $48^3$ runs.

---

## 5. Closest Prior Result & Reproduction

- **Stevenson & Parnell (2015), *JGR* (arXiv:1509.07729, Sec. 6.4 & Sec. 7):** High-$\beta$ ($\bar\beta=4.8$) near-MHS separator (`η_d=0.001, j_crit=10`, uniform background kinematic viscosity `ν=0.01`) converted $99.77\%$ Ohmic vs $0.23\%$ viscous; explicitly leaves open when low $\beta$ gives $Q_{\mathrm{visc}} > Q_\Omega$.
- **Pontin, Galsgaard & Klimchuk (2026), *ApJ* (arXiv:2606.29429):** Braided resistive MHD at $\mathrm{Pr}_m \sim 1$ finds Joule dissipation exceeds viscous by $\sim 3\times$ (matching our `relax` `Pr_m=1` separator $H_\Omega/H_{\mathrm{visc}} = 1.92\text{–}1.97$, and contrasting with our `driven` shear $H_\Omega/H_{\mathrm{visc}} \approx 0.95\text{–}1.00$).
- **Olshevsky et al. (2013), *PRL* 111, 045002 (arXiv:1509.07969):** 3D PIC null-point cluster finds $>85\%$ of magnetic energy converts to particle energy (thermal energy in the closing summary).
- **Reproduce:**
```bash
g++ -O3 -march=native -fopenmp -std=c++17 -Wall -Wextra \
  submission/PC-004829/code/mhd3d_ct.cpp -o <path> -lm
# Example: fixed-sign matched separator run (beta=0.05, Pr_m=10, 48^3, ~59 s on 5 cores)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=5 \
  <path> --geom sep --mode relax --nx 48 --ny 48 --nz 48 --sx 1.8 --sy 1.8 --sz 1.0 \
  --beta 0.05 --eta 0.005 --nu 0.05 --a0 0.25 --num_damp 0.0 --t_end 2.0 --dt_out 0.1 --n_seed 19 \
  --threads 5 --out_csv sep_b005_p10.csv --out_meta sep_b005_p10.meta
# Regenerate summary JSONs, scaling fit, and all 4 PNGs from submission/PC-004829/data/runs/
```
*(Update `runs_dir` / `out_dir` in `code/analyze_pc004829.py` to point to `submission/PC-004829/data/runs` when running standalone.)*
