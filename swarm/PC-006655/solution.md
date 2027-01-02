# PC-006655: Formation Rate of Turbulence-Generated Current Sheets and Feedback of Transient Reconnection on Turbulent Cascades

## Executive Summary & Explicit Scope

We investigate the open questions of **PC-006655** (Nakamura et al. 2025, `arXiv:2407.09670`, Sec. 2.3.3; Russell et al. 2025, `arXiv:2512.11631`, Objective 8) **within the sharply defined regime of strongly magnetized 2D collisionless two-scale fluid/gyrofluid turbulence**, using two validated dealiased pseudospectral models:
1. **2D Isothermal Kinetic Reduced Electron Heating Model (KREHM)** with exact gyrokinetic ion finite-Larmor-radius (FLR) response $\hat{\Gamma}_0(k_\perp^2\rho_i^2/2)$ and electron inertia $d_e$ (Zocco & Schekochihin 2011; Liu et al. 2025 PRL, `arXiv:2407.06020`), and
2. **2D 4-Field Finite-$\beta$ Hall-Inertial Reduced MHD (HALL4)** retaining arbitrary plasma $\beta = \beta_i + \beta_e$ via $c_\beta^2 = \beta/(2+\beta)$, parallel magnetic/density fluctuations $Z$, parallel ion flow $V$, ion inertial length $d_i$, and electron inertia $d_e$ (Fitzpatrick & Porcelli 2004).

Across a fully reproducible campaign of **27 forced nonlinear direct numerical simulations** (all parameters, forcing amplitudes, dissipation coefficients, snapshot intervals, windows, and RNG seeds tabulated verbatim in `data/run_parameters.csv` and regenerable via `code/run_campaign.py`; resolutions $256^2$–$512^2$, plus exact pre-production benchmarks V1–V3b in `data/validation_summary.json`), sampled at a **clock-independent uniform physical cadence** ($\Delta t_{\rm snap} = 0.005$, refined to $0.0025$ for the seed-101 $16\times$ cadence audit and fast high-$k_f$/high-$b$ runs, while the seed-202 cadence audit runs down to $0.005$), we establish four findings with explicit operational definitions, cadence-sensitivity bounds, and scope qualifications:

1. **Cadence-Audited, Clock-Independent X-Point Track First-Activation Rates & Cutoff-Dependent Scaling (`still_open` Part 1):**  
   Tracking **all** topological magnetic X-points (Hessian saddles $\det H < 0$ of $\psi$) continuously in time via local electron-velocity ($\mathbf{u}_e$) advection before applying activity thresholds eliminates the monotonic divergence that caused legacy active-only 2-frame tracking to grow $5.1\times$ and $8.5\times$ on seed 101 ($0.040 \to 0.0025$) and $3.7\times$ and $4.8\times$ on seed 202 ($0.040 \to 0.005$). In the primary protocol, each continuously linked X-point track contributes at most one counted event at its **first active frame** ($f_0 > 0$, $t_{f_0} \le t_{\rm end}-T_{\rm margin}$, requiring $\ge 2$ active frames), so $\dot{n}_{\rm rec}$ measures the **rate of first activations of qualifying topological X-point tracks** (not independently validated distinct current-sheet births). Both the cumulative active time $\tau_{\rm act} = N_{\rm act}\Delta t_{\rm snap}$ and the integrated flux proxy $\Delta\psi = \sum_{\rm act} |E_z|\Delta t_{\rm snap}$ are **accumulated across any inactive gaps** along each track, and both active-frame selection ($|E_z| \ge 0.05\,b_{\rm rms}^2$) and integration use the **full electric field** $E_z = -\partial_t\psi$ from `solver2d.c`, which includes the direct magnetic forcing $F_\Psi$ (and linear dissipation $\mathcal{D}\Psi$).  
   **Measured cadence sensitivity (Suite A, $N=256$, Sec. 3.2):** Only seed 101 reaches $\Delta t_{\rm snap} = 0.0025$; seed 202 reaches $\Delta t_{\rm snap} = 0.005$. Across the six cutoffs audited in Tables 1a–1b ($\eta_\psi\in\{0.05, 0.10\}$, $T_{\min}\in\{0.02, 0.04, 0.06, 0.09\}$), coarsening $0.0025 \to 0.005$ on seed 101 shifts rates by $-5.0\%$ to $+6.4\%$ (`eonly_s101`: $+2.5\%$ at $\eta_\psi=0.05$, $-1.4\%$ at $\eta_\psi=0.10$, $+5.0\%$ at $T_{\min}=0.04$; `ioncp_s101`: $-5.0\%$, $0.0\%$, $+1.3\%$), while coarsening $0.0025 \to 0.010$ shifts rates by $-12.5\%$ to $+11.6\%$ (`eonly_s101`: $+4.1\%$ at $\eta_\psi=0.05$, $+10.7\%$ at $T_{\min}=0.04$; `ioncp_s101`: $-10.0\%$ at $\eta_\psi=0.05$, $-7.7\%$ at $T_{\min}=0.04$). On seed 202, coarsening $0.005 \to 0.010$ raises electron-only (`eonly_s202`) rates by **$+9.9\%$** at $\eta_\psi=0.05$ ($2.22 \to 2.44$), **$+9.9\%$** at $\eta_\psi=0.10$ ($1.43 \to 1.58$), **$+22.8\%$** at $T_{\min}=0.02$ ($3.12 \to 3.83$), **$+18.4\%$** at $T_{\min}=0.04$ ($2.01 \to 2.38$), and **$+9.8\%$** at $T_{\min}=0.06$ ($1.40 \to 1.53$), while lowering $T_{\min}=0.09$ by **$-10.8\%$** ($0.89 \to 0.79$); on `ioncp_s202`, coarsening $0.005 \to 0.010$ shifts rates by $-2.9\%$ ($\eta_\psi=0.05$), $0.0\%$ ($\eta_\psi=0.10$), $-7.0\%$ ($T_{\min}=0.02$), $-11.7\%$ ($T_{\min}=0.04$), $0.0\%$ ($T_{\min}=0.06$), and $+1.5\%$ ($T_{\min}=0.09$).  
   Fitting the phenomenological form
   $$\dot{n}_{\rm rec}(\ge \text{cutoff}) = C_0 \, \frac{b_{\rm rms}}{\lambda_c^3} \sqrt{1 + \left(\frac{c_\rho \rho_*}{\lambda_c}\right)^2} \left(\frac{\lambda_c}{d_e}\right)^{\alpha_d}, \qquad \rho_* = \begin{cases} \rho_i & \text{(low-}\beta\text{ KREHM, }\tau=1\text{)}, \\ \sqrt{\dfrac{\beta}{2+\beta}}\,d_i & \text{(finite-}\beta\text{ HALL4)}, \end{cases}$$
   across $N = 19$ independent isotropic forced KREHM and HALL4 runs shows that the parameters are **cutoff-dependent** rather than a single cutoff-free universal law:
   - For the track-integrated full-$|E_z|$ flux-proxy cutoff **$\Delta\psi \ge 0.05\,b_{\rm rms}\lambda_c$** (accounting for $75.5\text{--}97.5\%$ of total active-X-point $\sum |E_z|$ across the 19 isotropic runs, and $85.3\text{--}97.5\%$ on `B1` and `C`): $C_0 = 0.00190$, $c_\rho = 1.30$ (95% bootstrap CI $[1.00, 1.95]$), **$\alpha_d = +1.37$** ($[0.96, 1.70]$, $F=43.1$ vs. $\alpha_d=0$), $R^2_{\log} = 0.917$, $\mathrm{RMSE}_{\log} = 0.210$ ($1.23\times$), remaining stable under doubled snapshot interval ($\alpha_d = +1.28$), episodic debouncing ($\alpha_d = +1.26$, splitting gaps $>0.04$), and $\theta_J/\theta_E$ threshold variations ($\alpha_d = +1.17\text{ to }+1.44$).
   - Raising the flux-proxy cutoff systematically lowers the scale-separation exponent: **$\alpha_d = +0.96$** ($[0.58, 1.25]$, $R^2_{\log}=0.914$) at $\eta_\psi = 0.10$, **$+0.44$** ($[0.11, 0.93]$, $R^2_{\log}=0.926$) at $\eta_\psi = 0.15$, and **$+0.11$** ($[-0.36, 0.59]$, $F=0.3$, consistent with $0$, $R^2_{\log}=0.932$) at $\eta_\psi = 0.20$. Thus, positive scale-separation multiplicity ($\alpha_d > 0$) holds across the tested runs for smaller flux-proxy cutoffs ($\eta_\psi \le 0.10$ and gap-accumulated active-time cutoffs $T_{\min} \le 0.06$), while the highest-$\Delta\psi$ tracks ($\eta_\psi = 0.20$) scale nearly independently of $d_e$.
   - Across the $N=14$ constant-$(b_{\rm rms},\lambda_c)$ runs (`B1+B4+C`) at fixed physical gap-accumulated active time $T_{\min}$, $\alpha_d$ likewise decreases monotonically from $+1.53$ ($T_{\min}=0.02$) and $+1.26$ ($0.04$, stride-2 $+1.35$) to $+0.97$ ($0.06$) and $+0.59$ ($0.09$); using Alfvén-normalized cumulative active time $\tau_{\rm act} \ge 0.06\,\lambda_c/b_{\rm rms}$ across all $N=19$ runs yields $\alpha_d = +1.46$, $c_\rho = 0.80$, $R^2_{\log} = 0.894$.

2. **Electron-Only $\leftrightarrow$ Ion-Coupled Transition & Cutoff-Qualified Sign Reversal:**  
   As $\lambda_c/\rho_i$ decreases from $13.8$ (ion-coupled, `B1_ri0.014`) to $0.48$ (electron-only, `B1_ri0.44`) at $N=384$, the static per-snapshot observables shift cleanly: ion outflow coupling drops $\chi_{\rm ion} = 0.832 \to 0.019$, median local electric-field ratio (using full $E_z$) rises $4.7\times$ ($R_{\rm loc} = |E_z|/b_{\rm up}^2 = 0.41 \to 1.93$), the **expanded active-X-point mask** area fraction drops $2.8\times$ ($f_{\rm area} = 4.8\% \to 1.7\%$; defined in Sec. 3.3), static active X-point density drops $2.1\times$ ($n_{\rm active} = 0.64 \to 0.30$), and mean cumulative track active time (accumulated across gaps) drops $4.2\times$ ($\tau_{\rm act} = 0.392 \to 0.093$ at $\eta_\psi=0.05$). Under clock-free full-$|E_z|$ flux-proxy cutoffs, the electron-only/ion-coupled track first-activation rate ratio remains above $1$ across all tested cutoffs: **$2.77\times$** ($\eta_\psi=0.05$), **$2.06\times$** ($0.10$), **$1.58\times$** ($0.15$), and **$1.63\times$** ($0.20$) at $N=384$ (and on the two-seed $N=256$ mean at $\Delta t_{\rm snap}=0.005$: $2.19\times$ at $\eta_\psi=0.05$ [$2.25\times$ `s101`, $2.14\times$ `s202`; $2.08\times$ `s101` at $0.0025$] and $1.58\times$ at $\eta_\psi=0.10$ [$1.46\times$ `s101`, $1.70\times$ `s202`; $1.49\times$ `s101` at $0.0025$]). Under fixed physical cumulative active time $T_{\min}$, the ratio stays above $1$ for $T_{\min} < \tau_{\rm act,e-only}$ ($2.66\times, 2.07\times, 1.54\times$ at $T_{\min}=0.02, 0.04, 0.06$ at $N=384$; $2.09\times, 1.58\times, 1.26\times$ on the two-seed $N=256$ mean at $\Delta t_{\rm snap}=0.005$) **but flattens to $1.02\times$ ($N=384$) and drops to $0.87\times$ ($N=256$ two-seed mean at $0.005$; $0.70\times$ for `s101` at $0.0025$) at $T_{\min} = 0.09$** because $T_{\min}=0.09$ censors short-lived electron-only tracks while passing long-lived ion-coupled tracks.

3. **Ambient Parameter Governance ($\beta$, Amplitude, Anisotropy, Correlation-Scale Driver, Rice-Taylor Deficit):**  
   - **Plasma $\beta$:** Isolated finite-$\beta$ HALL4 coalescence validates Liu et al. (2025, SM Eq. 3) directly: $R_{\rm rec} = 0.605\sqrt{\frac{\beta}{2+\beta}}\,d_i/R$ to $1.5\%$ across $\beta \in [1, 8]$. In forced HALL4 turbulence (`C_hall4`, $N=256$, $\lambda_c/d_i \approx 0.65$), increasing $\beta$ from $0.05 \to 5.0$ drives the system from ion-coupled ($\chi_{\rm ion}=0.446$, full-$E_z$ $R_{\rm loc}=0.39$, expanded-mask $f_{\rm area}=5.6\%$) into electron-only ($\chi_{\rm ion}=0.090$, full-$E_z$ $R_{\rm loc}=0.81\text{--}0.90$, expanded-mask $f_{\rm area}=3.1\%$) while raising the flux-proxy-thresholded track first-activation rate $2.62\times$ ($\eta_\psi=0.05$: $0.52 \to 1.36$) and $2.14\times$ ($\eta_\psi=0.10$: $0.42 \to 0.90$).
   - **Fixed-dissipation amplitude & anisotropy:** At fixed physical $\nu_H, \mu_{\rm hypo}$ (`B3fix_b0.12`, `B1_ri0.22`, `B3fix_b0.45`), raising $b_{\rm rms}$ ($0.144 \to 0.524$) increases the effective hyper-Reynolds number and yields a superlinear exponent $1.48$ at $\eta_\psi=0.05$ ($1.25$ at $\eta_\psi=0.10$). Anisotropic forcing ($A_f = 2, 4$) reduces realized $\lambda_c$ ($0.197 \to 0.129$) and expanded-mask $f_{\rm area}$ ($2.5\% \to 1.4\%$) while increasing $\dot{n}_{\rm rec}(\eta_\psi=0.05)$ ($1.72 \to 4.44$, within $15\text{--}37\%$ of the isotropic $\eta_\psi=0.05$ fit evaluated at the realized $\lambda_c$).
   - **Correlation-scale driver & Rice-Taylor deficit:** Upstream fields track correlation-scale transverse increments ($b_{\rm up}/\langle\Delta b_T(\lambda_c)\rangle = 1.23\text{--}1.89$ across all 27 runs; $1.40\text{--}1.83$ on `B1+C`), extending Khan et al. (2026) to forced two-scale collisionless turbulence. Total topological saddles equal $0.20\text{--}0.46$ of the Gaussian Rice-Taylor expectation $(2\sqrt{3}\pi\lambda_T^2)^{-1}$.

4. **Exact Aluie Coarse-Grained Cross-Scale Transfer Feedback (`still_open` Part 2, independent of temporal tracking):**  
   Using a positive-definite Gaussian filter verified against exact spectral flux to $3.6\times 10^{-13}\text{--}2.8\times 10^{-10}$ across all 27 runs:
   - The **expanded active-X-point mask** $\mathcal{R}_{\rm rec}$—defined per snapshot as the union of connected $|J_z| \ge 1.5\,J_{\rm rms}$ components intersecting the $3\times 3$ grid neighborhood of active X-points and active X-point disks of radius $\max(\mathrm{round}(1.5\,\delta_{\rm cs}/\Delta x), 2)$ cells, followed by one 1-cell binary dilation (Sec. 3.3)—occupies $f_{\rm area} = 1.7\text{--}7.6\%$ across `B1` and `C` and carries **$13.5\text{--}58.5\%$** of total forward cross-scale transfer $\Pi_{\rm tot}$ at the electron scale $k_\ell \approx 1.7/d_e$ (a **$5.7\text{--}11.7\times$ spatial concentration factor**). Specifically, on `B1_ri0.014` ($\lambda_c/\rho_i = 13.8$, expanded-mask $f_{\rm area}=4.8\%$), $\mathcal{R}_{\rm rec}$ carries **$55.7\%$** of $\Pi_{\rm tot}$ at $k_\ell = 55$ ($11.7\times$ concentration), **$27.7\%$** of $J_z^2$, and **$52.1\%$** of **magnetic hyperdissipation** ($\varepsilon_{\rm hyper}^{(B)} = \nu_H\langle(\nabla_\perp^2 J_z)^2\rangle$, excluding electron kinetic, ion/vorticity, and density/pressure hyperdissipation as well as hypodissipation—not total energy loss); on `B1_ri0.44` ($\lambda_c/\rho_i = 0.48$, expanded-mask $f_{\rm area}=1.7\%$), $\mathcal{R}_{\rm rec}$ carries **$13.5\%$** of $\Pi_{\rm tot}$ ($8.1\times$ concentration), **$5.7\%$** of $J_z^2$, and **$5.7\%$** of magnetic hyperdissipation, while the unexpanded high-current threshold mask $|J_z| \ge 1.5\,J_{\rm rms}$ ($9.4\text{--}12.8\%$ of the domain across `B1` and `C`) consistently carries **$49.0\text{--}59.4\%$** of $J_z^2$ ($49.3\text{--}59.4\%$ on `B1`).
   - Entering the electron-only regime (`B1_ri0.014` $\to$ `B1_ri0.44`) boosts downscale cascade $\Pi_{\rm tot}$ by **$2.06\times$** ($3.77\times 10^{-3} \to 7.76\times 10^{-3}$ across the tabulated scales; $2.12\times$ at the overall peak $8.00\times 10^{-3}$) and low-$k$ upscale inverse magnetic transfer $|\Pi_B(k_\ell = 3.2)|$ by **$2.57\times$** ($2.84\times 10^{-4} \to 7.31\times 10^{-4}$), with $\Pi_{\rm Hall}$ surging **$92\times$** ($-3.16\times 10^{-6} \to -2.91\times 10^{-4}$) to supply $40\%$ of the inverse magnetic transfer.

> **Honest Scope Boundaries:** All results apply strictly to **2D strongly magnetized ($\delta B_\perp \ll B_0$) isothermal collisionless fluid/gyrofluid models** (KREHM and HALL4) with electron inertia $d_e$ and 6th-order hyperdissipation + low-$k$ hypodissipation. They do **not** include 3D oblique tearing, flux-rope kinking, finite-$k_\parallel$ critical balance, weak-guide-field ($\delta B/B_0 \sim 1$) non-gyrotropic ion kinetics in planetary bow shocks/foreshocks, kinetic Landau damping, or 3D occurrence rates per unit volume. In addition: (i) the measured rates $\dot{n}_{\rm rec}$ are **first activations of qualifying topological X-point tracks** with active time and $|E_z|$ accumulated across inactive gaps and using the **full electric field** $E_z = -\partial_t\psi$ including direct magnetic forcing $F_\Psi$ (and dissipation $\mathcal{D}\Psi$), rather than independently validated distinct sheet births or forcing-free reconnected flux; (ii) finite-cadence sensitivity is audited down to $\Delta t_{\rm snap}=0.0025$ only on seed 101 and to $0.005$ on seed 202 (where coarsening $0.005 \to 0.010$ shifts `eonly_s202` by $+9.9\%$ at $\eta_\psi=0.05$ and $+18.4\%$ at $T_{\min}=0.04$); (iii) conditioned Aluie transfer, area, $J_z^2$, and magnetic hyperdissipation shares are evaluated over the **expanded mask $\mathcal{R}_{\rm rec}$** (neighboring current components, X-point disks, and one dilation), and the $52.1\%$ share is specifically **magnetic hyperdissipation** rather than total energy loss; and (iv) all rates and fitted exponents depend systematically on the chosen event-size cutoff ($\eta_\psi$ or $T_{\min}$), as quantified in Sec. 4.

---

## 1. Governing Equations, Exact Invariants, and Numerical Method

### 1.1 Two Strongly Magnetized 2D Collisionless Models

On a doubly periodic domain $[0, 2\pi]^2$ in Alfvénic units ($L_0 = 1$, $B_0 = 1$, $v_{A0} = 1$), with $\mathbf{B}_\perp = \nabla\psi \times \hat{\mathbf{z}}$, $J_z = -\nabla_\perp^2\psi$, $\mathbf{u}_E = \hat{\mathbf{z}}\times\nabla\phi$, and Poisson bracket $\{P, Q\} = \partial_x P \partial_y Q - \partial_y P \partial_x Q$:

**Model 0 — 2D Isothermal KREHM** (Zocco & Schekochihin 2011; Liu et al. 2025, `arXiv:2407.06020`, Eqs. A1–A3):
$$\frac{\partial \Omega}{\partial t} + \{\phi, \Omega\} = \{\psi, \nabla_\perp^2 \psi\} + \mathcal{D}\Omega + F_\Omega, \qquad \hat{\Omega}_{\mathbf{k}} = -G(k)\hat{\phi}_{\mathbf{k}}, \quad G(k) = \frac{2}{\rho_i^2}\left[1 - I_0(\alpha)e^{-\alpha}\right], \quad \alpha = \frac{1}{2}k^2\rho_i^2,$$
$$\frac{\partial \Psi}{\partial t} + \{\phi, \Psi\} = -\rho_s^2\{\psi, \Omega\} + \mathcal{D}\Psi + F_\Psi, \qquad \Psi = (1 - d_e^2\nabla_\perp^2)\psi, \quad \rho_s = \frac{\rho_i}{\sqrt{2\tau}},$$
with $\tau = T_{0i}/T_{0e} = 1$ ($\rho_s = \rho_i/\sqrt{2}$), conserving exact total free energy $W$, generalized cross-helicity $H_c$, and generalized anastrophy $A_g$ in the inviscid unforced limit.

**Model 1 — 2D 4-Field Finite-$\beta$ Hall-Inertial RMHD (HALL4)** (Fitzpatrick & Porcelli 2004, PoP 11, 4713):
$$\frac{\partial \omega}{\partial t} + \{\phi, \omega\} = \{\psi, \nabla_\perp^2 \psi\} + \mathcal{D}\omega + F_\omega, \qquad \omega = \nabla_\perp^2\phi,$$
$$\frac{\partial \Psi}{\partial t} + \{\phi, \Psi\} = -d_i\{\psi, Z\} + \mathcal{D}\Psi + F_\Psi, \qquad \Psi = (1 - d_e^2\nabla_\perp^2)\psi,$$
$$\frac{\partial Z}{\partial t} + \{\phi, Z\} = c_\beta^2\left(\{\psi, V\} + d_i\{\psi, \nabla_\perp^2\psi\}\right) + \mathcal{D}Z, \qquad c_\beta^2 = \frac{\beta}{2+\beta},$$
$$\frac{\partial V}{\partial t} + \{\phi, V\} = \{\psi, Z\} + \mathcal{D}V,$$
conserving exact total energy $E = \frac{1}{2}\int[|\nabla\phi|^2 + |\nabla\psi|^2 + d_e^2(\nabla^2\psi)^2 + Z^2/c_\beta^2 + V^2]\,d^2x$, with effective ion dispersion scale $\rho_\beta = \sqrt{\frac{\beta}{2+\beta}}\,d_i$.

### 1.2 Pseudospectral Solver, Exact Snapshot Landing, and Complete Run Parameters

`code/solver2d.c` uses circular 2/3-rule dealiasing ($k \le \lfloor N/3\rfloor$), 4th-order Integrating-Factor Runge-Kutta (IFRK4) for exact linear dissipation $\mathcal{D}_k = -\nu_H k^6 - \mu_{\rm hypo}(k_{\rm hypo}/k)^4$, smooth Ornstein-Uhlenbeck (OU) broadband forcing in $k_{f,\min} \le \sqrt{k_x^2 + (k_y/A_f)^2} \le k_{f,\max}$, and exact timestep clamping onto `next_snap` for $t \ge t_{\rm spin}$ so that every snapshot is written at **exact** uniform physical spacing $\Delta t_{\rm snap}$ regardless of the CFL timestep. At each snapshot, `save_snapshot()` outputs the **full** electric field
$$E_z = -\frac{\partial\psi}{\partial t} = -(1 - d_e^2\nabla_\perp^2)^{-1}\left(\mathrm{RHS}_{{\rm nl},\Psi} + \mathcal{D}\Psi + F_\Psi\right),$$
which includes the nonlinear induction/Hall terms, linear dissipation $\mathcal{D}\Psi$, and the direct magnetic OU forcing $F_\Psi$. Every parameter for all 27 production simulations (`N, model, rho_i, d_i, beta, d_e, aniso_A, kf_min, kf_max, b_target, force_amp, tau_f, nu_H, mu_hypo, k_hypo, cfl, t_spin, t_end, dt_snap, max_snaps, seed`) is recorded in `data/run_parameters.csv` and generated directly by `code/run_campaign.py`.

---

## 2. Exact Pre-Production Validation (V1, V2, V3a, V3b)

Before executing turbulence sweeps, `solver2d.c` passed four exact benchmarks (`data/validation_summary.json`, Fig. 1):

![Pre-production exact validations V1, V2, V3a, V3b](figures/fig1_validation.png)

- **V1 (Linear KAW / Whistler dispersion):** Exact analytic $\omega(\mathbf{k})$ reproduced to $3.8\times 10^{-12}\text{--}3.5\times 10^{-9}$ across KREHM ($k\rho_i \in [0.5, 8.0]$) and HALL4 ($\beta \in [0.2, 4.0]$, $k d_i \in [0.7, 6.0]$).
- **V2 (Inviscid conservation & RK4 order):** Broadband nonlinear unforced tests conserve $W$, $H_c$, and $A_g$ to $10^{-13}\text{--}10^{-11}$ at $\Delta t = 4\times 10^{-3}$ with empirical RK4 order $4.6\text{--}5.0$.
- **V3a (1D collisionless tearing eigenvalue):** 2D nonlinear growth rates match exact 1D Fourier-Galerkin eigenvalues ($M=64$) to $7.24\times 10^{-5}\text{--}2.09\times 10^{-3}$ ($\rho_i \in \{0.30, 0.60, 1.00\}$).
- **V3b (Two-island coalescence, Liu+2025 SM Eq. 3):** HALL4 coalescence across $\beta \in \{0.1, 0.3, 1.0, 3.0, 8.0\}$ gives $R_{\rm peak}/(\rho_\beta/R) = 0.624, 0.605, 0.600$ across $\beta \in [1, 8]$, directly validating $R_{\rm rec} = 0.605\sqrt{\frac{\beta}{2+\beta}}\,d_i/R$ to $1.5\%$.

---

## 3. Topological X-Point Track Protocol & Aluie Spatial Filtering

### 3.1 Root Cause of Active-Only Divergence & Operational Definition of Track First-Activation Rates

Audit of the original tracking procedure identified two distinct failure modes:
1. **Clock-coupled 2-frame minimum duration:** Scaling $\Delta t_{\rm snap}$ with nominal $\tau_{\rm nl} = [b_{\rm tgt} k_f \sqrt{1+(\rho_* k_f)^2}]^{-1}$ while counting 2-snapshot tracks baked the fitted clock directly into the duration threshold.
2. **Pre-threshold active-only linking (chattering fragmentation):** Filtering snapshots to active X-points ($|J_z| \ge \theta_J J_{\rm rms}$ and $|E_z| \ge \theta_E\cdot 0.05\,b_{\rm rms}^2$) *before* linking frames caused persistent structures whose $|E_z|$ or $|J_z|$ briefly dipped across threshold to split into multiple spurious events as $\Delta t_{\rm snap} \to 0$. Because ion-coupled tracks remain active $\sim 4\times$ longer than electron-only tracks, this fragmentation inflated ion-coupled counts disproportionately at fine $\Delta t_{\rm snap}$ even under a fixed physical minimum duration $T_{\min}$ (e.g., `A_cad_ioncp_s101` legacy `T_min=0.04` rises from $1.55$ at $\Delta t=0.040$ to $4.25$ at $\Delta t=0.0025$, forcing the legacy electron-only/ion-coupled ratio below $1$).

**Revised operational protocol (`code/analyze_turbulence.py`):**
1. At every snapshot (spaced at uniform physical $\Delta t_{\rm snap} = 0.005$ or $0.0025$), locate **all** exact topological X-points ($\nabla\psi=0, \det H < 0$) via sub-grid Newton-Raphson refinement and bilinearly sample $J_z$ and the **full electric field** $E_z = -\partial_t\psi$ saved by `solver2d.c` (Sec. 1.2, which includes nonlinear terms, linear dissipation $\mathcal{D}\Psi$, and direct magnetic forcing $F_\Psi$).
2. Link **all** topological saddles continuously across snapshots using local electron-velocity advection $\mathbf{u}_e$ and tight $\Delta t$-scaled Hungarian matching radius $r_{\rm link} = \min(\max(2\Delta x, 1.5 d_e, 3 v_{\rm est}\Delta t), 0.25\lambda_c)$, preserving topological track identity across transient dips in $|J_z|$ or $|E_z|$.
3. Flag each frame along a track as active when $|J_z| \ge \theta_J J_{\rm rms}(t)$ ($\theta_J=1.5$) and $|E_z| \ge \theta_E\cdot 0.05\,b_{\rm rms}^2(t)$ ($\theta_E=1.0$), using the **full** electric field $E_z$ (including direct magnetic forcing $F_\Psi$).
4. In the primary protocol (`debounce_gap=None`), each continuously linked topological X-point track yields **at most one event**, timestamped at its **first active frame** $f_0$, and counted in $\dot{n}_{\rm rec} = N_{\rm events} / (L_{\rm box}^2 T_{\rm eff})$ if $f_0 > 0$, $t_{f_0} \le t_{\rm end} - T_{\rm margin}$ (preventing initial-frame and right-edge censoring), $N_{\rm act} \ge 2$ active frames, and the track passes one of the following **clock-independent track-level cutoffs**, where both active time and $|E_z|$ integration are **accumulated across all active frames of the track (including across any inactive gaps)**:
   - **Dimensionless track-integrated full-$|E_z|$ flux proxy:** $\Delta\psi = \sum_{\rm act} |E_z|\,\Delta t_{\rm snap} \ge \eta_\psi\,b_{\rm rms}\lambda_c$ for $\eta_\psi \in \{0.05, 0.10, 0.15, 0.20\}$ (zero time/clock dependence, summed over all active frames of the track across any inactive gaps using full $|E_z|$ including direct magnetic forcing $F_\Psi$ and without restricting the sign of $E_z$);
   - **Fixed physical cumulative active time:** $\tau_{\rm act} = N_{\rm act}\,\Delta t_{\rm snap} \ge T_{\min}$ for $T_{\min} \in \{0.02, 0.04, 0.06, 0.09\}$ (accumulated across any inactive gaps along the track, not required to be contiguous);
   - **Alfvén-normalized cumulative active time:** $\tau_{\rm act} \ge c_T (\lambda_c / b_{\rm rms})$ ($c_T = 0.06$, independent of $\rho_*$ and $d_e$, likewise accumulated across gaps).
   Accordingly, $\dot{n}_{\rm rec}$ is reported throughout as the **first-activation rate of qualifying X-point tracks** (not independently validated as counting distinct current-sheet births, since a pre-existing inactive saddle activating after $t_0$ is counted and separate active intervals on one track are combined), $\tau_{\rm act}$ (`tau_dpsi05`, `tau_T04`) is the mean cumulative active time accumulated across gaps for complete qualifying tracks ($f_0 > 0$, last active frame $f_1 < N_{\rm snap}-1$), $\Delta\psi$ is a track-integrated full-$|E_z|$ flux proxy rather than an isolated forcing-free reconnected flux, and $R_{\rm loc} = |E_z|/b_{\rm up}^2$ (Sec. 4.1, Fig. 3b) likewise uses the full electric field $E_z$.
5. Cross-check against debounced multi-episode splitting (`debounce_0.04`, splitting a track into separate episodes only when an inactive gap exceeds $0.04$ time units while still accumulating across gaps $\le 0.04$ and using full $E_z$), $\theta_J/\theta_E$ threshold shifts, stride decimations (`stride_2`, `stride_4`), the Schmitt-trigger contiguous-spell check in `data/extra_robustness.json` (Sec. 5.2, still using full $E_z$), and the legacy active-only 2-frame tracker.

### 3.2 Two-Seed Cadence Sensitivity Audit (Suite A, $N=256$)

Table 1a contrasts the topological X-point first-activation tracker against the legacy active-only tracker on two independent seeds (`s101`, `s202`) of electron-only ($\rho_i = 0.44$) and ion-coupled ($\rho_i = 0.014$) KREHM turbulence (Fig. 2a). **Only seed 101 reaches $\Delta t_{\rm snap} = 0.0025$** (spanning $16\times$ refinement from $0.040 \to 0.0025$), whereas **seed 202 reaches $\Delta t_{\rm snap} = 0.0050$** (spanning $8\times$ refinement from $0.040 \to 0.0050$).

**Table 1a: Measured track first-activation rates $\dot{n}_{\rm rec}$ across snapshot cadences (Suite A, $N=256$).**

| Run & $\Delta t_{\rm snap}$ | Topo $\Delta\psi\ge 0.05$ ($\lvert E_z\rvert$%) | Topo $\Delta\psi\ge 0.10$ | Topo $T\ge 0.02$ | Topo $T\ge 0.04$ | Topo $T\ge 0.06$ | Topo $T\ge 0.09$ | Legacy 2f | Legacy $T\ge 0.04$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `eonly_s101` $0.0400$ | 0.79 (37%) | 0.61 | 0.89 | 0.89 | 0.89 | 0.34 | 1.55 | 1.58 |
| `eonly_s101` $0.0200$ | 2.08 (74%) | 1.38 | 2.33 | 2.33 | 1.50 | 0.54 | 2.48 | 2.56 |
| `eonly_s101` $0.0100$ | 2.26 (87%) | 1.20 | 3.41 | 2.06 | 1.29 | 0.78 | 4.10 | 2.38 |
| `eonly_s101` $0.0050$ | **2.22** (87%) | **1.22** | 3.19 | **1.95** | 1.27 | 0.77 | 5.80 | 2.29 |
| `eonly_s101` $0.0025$ | **2.17** (86%) | **1.24** | 3.05 | **1.86** | 1.24 | 0.72 | **7.88** | 2.16 |
| `ioncp_s101` $0.0400$ | 0.83 (96%) | 0.73 | 0.94 | 0.94 | 0.94 | 0.89 | 1.57 | 1.55 |
| `ioncp_s101` $0.0200$ | 0.99 (99%) | 0.85 | 1.09 | 1.09 | 1.06 | 0.98 | 2.60 | 2.49 |
| `ioncp_s101` $0.0100$ | 0.94 (98%) | 0.82 | 1.29 | 1.11 | 1.03 | 0.95 | 4.60 | 3.53 |
| `ioncp_s101` $0.0050$ | **0.99** (96%) | **0.83** | 1.46 | **1.21** | 1.04 | 0.98 | 8.07 | 4.33 |
| `ioncp_s101` $0.0025$ | **1.04** (96%) | **0.83** | 1.47 | **1.20** | 1.07 | 1.03 | **13.36** | **4.25** |
| `eonly_s202` $0.0400$ | 0.85 (31%) | 0.65 | 0.90 | 0.90 | 0.90 | 0.19 | 1.54 | 1.52 |
| `eonly_s202` $0.0200$ | 2.02 (66%) | 1.28 | 2.55 | 2.55 | 1.36 | 0.55 | 2.74 | 2.75 |
| `eonly_s202` $0.0100$ | 2.44 (85%) | 1.58 | 3.83 | 2.38 | 1.53 | 0.79 | 4.10 | 2.51 |
| `eonly_s202` $0.0050$ | **2.22** (88%) | **1.43** | 3.12 | **2.01** | 1.40 | 0.89 | 5.66 | 2.31 |
| `ioncp_s202` $0.0400$ | 0.89 (96%) | 0.75 | 0.97 | 0.97 | 0.97 | 0.79 | 1.96 | 1.89 |
| `ioncp_s202` $0.0200$ | 0.95 (97%) | 0.83 | 1.14 | 1.14 | 1.05 | 0.86 | 3.22 | 3.11 |
| `ioncp_s202` $0.0100$ | 1.01 (97%) | 0.84 | 1.45 | 1.14 | 1.08 | 0.93 | 5.52 | 3.82 |
| `ioncp_s202` $0.0050$ | **1.04** (96%) | **0.84** | 1.56 | **1.29** | 1.08 | 0.92 | 9.45 | 4.66 |

**Table 1b: Measured relative cadence sensitivity (% shift on coarsening from the finer interval) for each seed and cutoff.**

| Seed & Coarsening Step | $\Delta\psi\ge 0.05$ | $\Delta\psi\ge 0.10$ | $T\ge 0.02$ | $T\ge 0.04$ | $T\ge 0.06$ | $T\ge 0.09$ |
|---|---:|---:|---:|---:|---:|---:|
| `eonly_s101`: $0.0025 \to 0.0050$ | $+2.5\%$ | $-1.4\%$ | $+4.5\%$ | $+5.0\%$ | $+2.5\%$ | $+6.4\%$ |
| `eonly_s101`: $0.0050 \to 0.0100$ ($0.0025 \to 0.0100$) | $+1.6\%$ ($+4.1\%$) | $-1.5\%$ ($-2.9\%$) | $+6.7\%$ ($+11.6\%$) | $+5.5\%$ ($+10.7\%$) | $+1.2\%$ ($+3.7\%$) | $+2.0\%$ ($+8.5\%$) |
| `ioncp_s101`: $0.0025 \to 0.0050$ | $-5.0\%$ | $0.0\%$ | $-1.0\%$ | $+1.3\%$ | $-2.9\%$ | $-4.5\%$ |
| `ioncp_s101`: $0.0050 \to 0.0100$ ($0.0025 \to 0.0100$) | $-5.3\%$ ($-10.0\%$) | $-2.1\%$ ($-2.1\%$) | $-11.6\%$ ($-12.5\%$) | $-8.9\%$ ($-7.7\%$) | $-1.5\%$ ($-4.3\%$) | $-3.1\%$ ($-7.5\%$) |
| `eonly_s202`: $0.0050 \to 0.0100$ ($0.0025$ not run) | **$+9.9\%$** | **$+9.9\%$** | **$+22.8\%$** | **$+18.4\%$** | **$+9.8\%$** | **$-10.8\%$** |
| `ioncp_s202`: $0.0050 \to 0.0100$ ($0.0025$ not run) | $-2.9\%$ | $0.0\%$ | $-7.0\%$ | $-11.7\%$ | $0.0\%$ | $+1.5\%$ |

Key conclusions from Tables 1a–1b:
- **Legacy tracker divergence confirmed:** Over $0.040 \to 0.0025$ on seed 101, legacy 2-frame rates grow **$5.1\times$** (e-only) and **$8.5\times$** (ion-coupled), and over $0.040 \to 0.005$ on seed 202 they grow **$3.7\times$** and **$4.8\times$**. Even at equal physical $T_{\min}=0.04$ (`Legacy T>=0.04`), the ion-coupled rate climbs to $4.25$ (`s101`) and $4.66$ (`s202`), giving spurious e-only/ion-coupled ratios $0.50\text{--}0.51$ ($0.25\text{--}0.26$ at $T_{\min}=0.09$), quantitatively reproducing the reviewer's round-1 finding.
- **Measured topological-tracker cadence sensitivity:** The topological tracker avoids monotonic divergence as $\Delta t_{\rm snap}$ is refined, with finite-cadence sensitivity quantified per seed and cutoff in Table 1b:
  - On **seed 101** (the only seed run to $\Delta t_{\rm snap}=0.0025$), the finest $2\times$ step ($0.0025 \to 0.0050$) changes rates by $-5.0\%$ to $+6.4\%$ across all six cutoffs, while the $4\times$ step ($0.0025 \to 0.0100$) changes rates by $-12.5\%$ to $+11.6\%$ (smaller for flux-proxy cutoffs: $+4.1\%$ and $-2.9\%$ in e-only, $-10.0\%$ and $-2.1\%$ in ion-coupled).
  - On **seed 202** (run to $\Delta t_{\rm snap}=0.0050$), coarsening $0.0050 \to 0.0100$ produces larger shifts in electron-only turbulence—**$+9.9\%$** at $\Delta\psi\ge 0.05$ and $\Delta\psi\ge 0.10$, **$+18.4\%$** at $T_{\min}=0.04$, **$+22.8\%$** at $T_{\min}=0.02$, **$+9.8\%$** at $T_{\min}=0.06$, and **$-10.8\%$** at $T_{\min}=0.09$—and $-11.7\%$ to $+1.5\%$ in ion-coupled turbulence. Thus, while rates at $\Delta t_{\rm snap}=0.0050$ agree across seeds `s101` and `s202` within $0.1\text{--}17.6\%$ depending on cutoff ($0.1\text{--}6.1\%$ at $\Delta\psi\ge 0.05$ and $T\ge 0.04$), finite-cadence sensitivity at $\Delta t_{\rm snap} = 0.005\text{--}0.010$ can reach $\sim 10\%$ for flux-proxy cutoffs and $\sim 18\text{--}23\%$ for short cumulative active-time cutoffs on individual seeds.
- **Exact dependence on $T_{\min}$:** At $\Delta t_{\rm snap}=0.0050$ (two-seed mean across `s101` and `s202`), the topological e-only/ion-coupled track first-activation rate ratio is **$2.19\times$** at $\Delta\psi\ge 0.05$ (`s101`: $2.25\times$ at $0.005$, $2.08\times$ at $0.0025$; `s202`: $2.14\times$), **$1.58\times$** at $\Delta\psi\ge 0.10$ (`s101`: $1.46\times$ at $0.005$, $1.49\times$ at $0.0025$; `s202`: $1.70\times$), **$2.09\times$** at $T\ge 0.02$, **$1.58\times$** at $T\ge 0.04$, **$1.26\times$** at $T\ge 0.06$, and drops to **$0.87\times$** at $T\ge 0.09$ (`s101`: $0.78\times$ at $0.005$, $0.70\times$ at $0.0025$; `s202`: $0.97\times$) due to censoring of short-lived electron-only tracks ($\tau_{\rm act} \approx 0.09$).

### 3.3 Exact Positive-Definite Aluie Spatial Filtering, Expanded Mask, and Magnetic Hyperdissipation Metric

Using Gaussian filter $\hat{G}_\ell(k) = \exp(-\frac{1}{2}k^2/k_\ell^2)$ across 16 log-spaced scales $k_\ell \in [1.5, k_{\max}/1.8]$, the pointwise cross-scale free-energy flux $\Pi_\ell(\mathbf{x}) = \Pi_\ell^{(K_i)} + \Pi_\ell^{(Y)} + \Pi_\ell^{(B,\rm MHD+e)} + \Pi_\ell^{(B,\rm Hall)}$ satisfies exact global balance $\langle \Pi_\ell(\mathbf{x}) \rangle = \Pi_{\rm spec}(k_\ell)$ to **$3.6\times 10^{-13}\text{--}2.8\times 10^{-10}$** across all 27 runs.

**Exact definition of the expanded active-X-point mask $\mathcal{R}_{\rm rec}$ (`compute_aluie_transfer` in `code/analyze_turbulence.py`):** On each sampled snapshot (purely single-snapshot, independent of temporal tracking), let `hi_j` be the high-current mask $|J_z| \ge 1.5\,J_{\rm rms}$ decomposed into 4-connected components via `scipy.ndimage.label` (SciPy default non-periodic domain edges), and let active X-points be saddles satisfying $|J_z| \ge 1.5\,J_{\rm rms}$ and $|E_z| \ge 0.05\,b_{\rm rms}^2$ (using the full electric field $E_z = -\partial_t\psi$). The spatial mask $\mathcal{R}_{\rm rec}$ (area fraction $f_{\rm area} = \langle \mathbf{1}_{\mathcal{R}_{\rm rec}} \rangle$, complement $\mathcal{R}_{\rm bulk} = \mathcal{R}_{\rm rec}^c$) is constructed as:
1. the union of all 4-connected $|J_z| \ge 1.5\,J_{\rm rms}$ components intersecting the periodically wrapped $3\times 3$ grid neighborhood around each active X-point's nearest grid cell (**neighboring current components**), and
2. periodically wrapped circular disks of radius $r = \max(\mathrm{round}(1.5\,\delta_{\rm cs}/\Delta x), 2)$ grid cells centered on each active X-point (**X-point disks**),
3. followed by **one iteration of 1-cell 4-connected binary dilation** (`scipy.ndimage.binary_dilation(..., iterations=1)`, SciPy default non-periodic domain edges).

All reported $f_{\rm area}$, conditioned Aluie transfer shares ($\Pi_{\rm rec}/\Pi_{\rm tot}$, $\mathcal{C} = (\Pi_{\rm rec}/\Pi_{\rm tot})/f_{\rm area}$, $\Pi_B^{\rm rec}$, $\Pi_{\rm Hall}^{\rm rec}$), $J_z^2$ shares, and magnetic hyperdissipation shares are attributed specifically to this **expanded mask $\mathcal{R}_{\rm rec}$** (not to bare connected $|J_z| \ge 1.5\,J_{\rm rms}$ components containing an active X-point). For comparison, `mask_allJ` denotes the unexpanded threshold set $|J_z| \ge 1.5\,J_{\rm rms}$ (area fraction $f_{\rm area,allJ} = 9.4\text{--}12.8\%$ across `B1` and `C`).

**Exact definition of the magnetic hyperdissipation share (`diss_hyp_rec`):** Alongside the current-squared share $\langle J_z^2 \mathbf{1}_{\mathcal{R}_{\rm rec}}\rangle / \langle J_z^2 \rangle$, `compute_aluie_transfer` evaluates $\langle (\nabla_\perp^2 J_z)^2 \mathbf{1}_{\mathcal{R}_{\rm rec}}\rangle / \langle (\nabla_\perp^2 J_z)^2 \rangle$. Because the 6th-order hyperdissipation operator (`hyper_p = 3`) dissipates magnetic energy $U_B = \frac{1}{2}\langle |\nabla\psi|^2\rangle$ at the rate $\varepsilon_{\rm hyper}^{(B)} = \nu_H \sum_{\mathbf{k}} k^8 |\hat{\psi}_{\mathbf{k}}|^2 = \nu_H \langle (\nabla_\perp^2 J_z)^2 \rangle$, this diagnostic is strictly the share of **magnetic hyperdissipation**. It **excludes** electron kinetic-energy hyperdissipation ($\nu_H d_e^2 k^{10}|\hat{\psi}_{\mathbf{k}}|^2$), ion/vorticity ($K_i$) and density/pressure ($Y$) hyperdissipation, and low-$k$ hypodissipation ($\varepsilon_{\rm hypo}$), and therefore is **not** a share of total energy loss.

---

## 4. Quantitative Campaign Results & Cutoff-Sensitivity Audit

![Cadence sensitivity, clock-free scaling collapse, and cutoff dependence of alpha_d](figures/fig2_scaling_collapse.png)

### 4.1 Complete Revised Campaign Summary ($N=27$ Runs, Uniform Physical Cadence)

In the table below, $\dot{n}$ denotes the qualifying topological X-point **track first-activation rate** (Sec. 3.1, with active time and full-$|E_z|$ integration accumulated across gaps and direct magnetic forcing $F_\Psi$ included in $E_z = -\partial_t\psi$), $\tau_{.05}$ is the mean cumulative track active time at $\eta_\psi=0.05$, $R_{\rm loc} = |E_z|/b_{\rm up}^2$ uses full $E_z$, and $f_A$ ($f_{\rm area}$), $\Pi_{\rm rec}^{\rm sub}$ ($\mathcal{C}$), and $J^2_{\rm rec}$ are evaluated on the **expanded mask $\mathcal{R}_{\rm rec}$** (Sec. 3.3):

| Run Key | Model | $N$ | $\lambda_c/\rho_*$ | $b_{\rm rms}$ | $\lambda_c$ | $\dot{n}(\Delta\psi_{.05})$ | $\dot{n}(\Delta\psi_{.10})$ | $\dot{n}(T_{.04})$ | $\tau_{.05}$ | $R_{\rm loc}$ | $\chi_{\rm ion}$ | $f_A$ | $\Pi_{\rm rec}^{\rm sub}$ ($\mathcal{C}$) | $J^2_{\rm rec}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `B1_ri0.44` | KREHM | 384 | 0.48 | 0.298 | 0.211 | $2.45\pm 0.21$ | 1.54 | 2.35 | 0.093 | 1.93 | 0.019 | 1.7% | 13.5% (8.1×) | 5.7% |
| `B1_ri0.22` | KREHM | 384 | 0.90 | 0.288 | 0.197 | $1.72\pm 0.17$ | 1.22 | 2.12 | 0.146 | 1.03 | 0.055 | 2.5% | 20.2% (8.0×) | 10.7% |
| `B1_ri0.11` | KREHM | 384 | 1.70 | 0.310 | 0.187 | $1.48\pm 0.15$ | 1.16 | 1.96 | 0.222 | 0.69 | 0.137 | 3.4% | 26.1% (7.6×) | 13.9% |
| `B1_ri0.055` | KREHM | 384 | 3.09 | 0.305 | 0.170 | $1.50\pm 0.15$ | 1.28 | 1.90 | 0.341 | 0.47 | 0.299 | 6.2% | 41.7% (6.8×) | 25.7% |
| `B1_ri0.0275` | KREHM | 384 | 6.16 | 0.336 | 0.169 | $1.54\pm 0.15$ | 1.33 | 1.97 | 0.396 | 0.38 | 0.530 | 7.6% | 58.5% (7.7×) | 37.4% |
| `B1_ri0.014` | KREHM | 384 | 13.81 | 0.286 | 0.193 | $0.88\pm 0.12$ | 0.75 | 1.14 | 0.392 | 0.41 | 0.832 | 4.8% | 55.7% (11.7×) | 27.7% |
| `B2_kf2.5` | KREHM | 384 | 1.49 | 0.270 | 0.327 | $0.35\pm 0.07$ | 0.18 | 0.73 | 0.240 | 1.28 | 0.074 | 2.6% | 26.6% (10.3×) | 12.3% |
| `B2_kf7.0` | KREHM | 384 | 0.61 | 0.289 | 0.134 | $3.82\pm 0.32$ | 2.95 | 3.31 | 0.097 | 1.20 | 0.046 | 1.8% | 12.9% (7.0×) | 5.8% |
| `B2_kf10.0` | KREHM | 384 | 0.45 | 0.271 | 0.099 | $7.56\pm 0.52$ | 6.37 | 5.03 | 0.065 | 1.36 | 0.043 | 2.1% | 13.1% (6.3×) | 6.3% |
| `B3fix_b0.12` | KREHM | 384 | 0.89 | 0.144 | 0.195 | $0.63\pm 0.10$ | 0.50 | 0.92 | 0.391 | 1.24 | 0.055 | 3.2% | 24.3% (7.6×) | 12.2% |
| `B3fix_b0.45` | KREHM | 384 | 0.90 | 0.524 | 0.197 | $4.14\pm 0.34$ | 2.53 | 2.96 | 0.071 | 1.34 | 0.046 | 2.3% | 15.7% (6.9×) | 8.8% |
| `B4_de0.060` | KREHM | 384 | 0.86 | 0.279 | 0.189 | $0.80\pm 0.12$ | 0.68 | 0.84 | 0.243 | 0.70 | 0.105 | 2.7% | 16.6% (6.3×) | 9.3% |
| `B4_de0.020` | KREHM | 384 | 0.88 | 0.307 | 0.194 | $2.93\pm 0.25$ | 1.65 | 3.70 | 0.102 | 1.07 | 0.042 | 2.7% | 23.0% (8.7×) | 10.7% |
| `B5_aniso2` | KREHM | 384 | 0.70 | 0.253 | 0.154 | $3.03\pm 0.24$ | 2.13 | 3.30 | 0.122 | 1.13 | 0.040 | 1.9% | 13.4% (7.2×) | 6.0% |
| `B5_aniso4` | KREHM | 384 | 0.59 | 0.203 | 0.129 | $4.44\pm 0.30$ | 2.78 | 4.12 | 0.089 | 1.20 | 0.036 | 1.4% | 9.0% (6.4×) | 4.3% |
| `C_hall4_b0.05` | HALL4 | 256 | 4.04 | 0.311 | 0.189 | $0.52\pm 0.09$ | 0.42 | 0.68 | 0.445 | 0.39 | 0.446 | 5.6% | 38.7% (6.9×) | 21.5% |
| `C_hall4_b0.20` | HALL4 | 256 | 2.00 | 0.284 | 0.181 | $1.10\pm 0.13$ | 0.90 | 1.34 | 0.349 | 0.47 | 0.244 | 7.1% | 42.5% (6.0×) | 25.1% |
| `C_hall4_b0.50` | HALL4 | 256 | 1.52 | 0.279 | 0.204 | $0.99\pm 0.12$ | 0.74 | 1.22 | 0.338 | 0.78 | 0.151 | 4.0% | 30.1% (7.6×) | 15.1% |
| `C_hall4_b1.00` | HALL4 | 256 | 1.11 | 0.265 | 0.192 | $1.44\pm 0.15$ | 1.01 | 1.86 | 0.219 | 0.67 | 0.141 | 4.3% | 24.8% (5.7×) | 14.6% |
| `C_hall4_b2.00` | HALL4 | 256 | 0.95 | 0.258 | 0.202 | $1.27\pm 0.14$ | 0.88 | 1.45 | 0.213 | 0.90 | 0.147 | 4.9% | 29.9% (6.1×) | 16.2% |
| `C_hall4_b5.00` | HALL4 | 256 | 0.80 | 0.281 | 0.204 | $1.36\pm 0.15$ | 0.90 | 1.44 | 0.220 | 0.81 | 0.090 | 3.1% | 18.4% (6.0×) | 9.4% |

### 4.2 Full Scaling-Fit & Tracker-Sensitivity Matrix

Table 2 reports the exact M2 refits of qualifying X-point track first-activation rates across **all** clock-independent cutoffs (gap-accumulated full-$|E_z|$ flux proxy $\Delta\psi$ and gap-accumulated active time $\tau_{\rm act}$), cadence decimations (`stride_2`), debounced episodic splitting (`debounce_0.04`), and activity thresholds ($\theta_J, \theta_E$) over the $N=19$ independent isotropic forced runs (`B1+B2+B3+B4+C`) and the $N=14$ constant-$(b_{\rm rms}, \lambda_c)$ subset (`B1+B4+C`):

| Event Definition / Tracker Variant | $N_{\rm fit}$ | $C_0$ | $c_\rho$ [95% CI] | $\alpha_d$ [95% CI] | $R^2_{\log}$ ($M_1$) | $F$ vs. $\alpha_d=0$ | $\mathrm{RMSE}_{\log}$ | `B1` e-only/ion | `B4` $d_{.02}/d_{.06}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Flux proxy $\Delta\psi \ge 0.05\,b\lambda_c$ (base) | 19 | 0.00190 | 1.30 [1.00, 1.95] | **+1.37** [+0.96, +1.70] | 0.917 (0.694) | 43.1 | 0.210 | **2.77** | 3.68 |
| Flux proxy $\Delta\psi \ge 0.05$ (`stride_2`, $2\Delta t$) | 19 | 0.00186 | 1.64 [1.09, 2.66] | **+1.28** [+1.00, +1.61] | 0.932 (0.699) | 54.6 | 0.196 | **3.29** | 4.10 |
| Flux proxy $\Delta\psi \ge 0.05$ (`debounce_0.04`) | 19 | 0.00228 | 1.58 [1.05, 2.25] | **+1.26** [+1.06, +1.55] | 0.943 (0.702) | 67.6 | 0.172 | **3.12** | 3.55 |
| Flux proxy $\Delta\psi \ge 0.05$ ($\theta_J=1.0$ / $2.0$) | 19 | 0.00308 / 0.00119 | 2.15 / 0.92 | **+1.17 / +1.44** | 0.936 / 0.902 | — | — | 3.54 / 1.93 | — |
| Flux proxy $\Delta\psi \ge 0.05$ ($\theta_E=0.5$ / $2.0$) | 19 | 0.00216 / 0.00233 | 1.49 / 1.43 | **+1.24 / +1.21** | 0.926 / 0.928 | — | — | 2.77 / 2.77 | — |
| Flux proxy $\Delta\psi \ge 0.10\,b\lambda_c$ (base) | 19 | 0.00342 | 0.91 [0.71, 1.36] | **+0.96** [+0.58, +1.25] | 0.914 (0.828) | 16.1 | 0.218 | **2.06** | 2.44 |
| Flux proxy $\Delta\psi \ge 0.10$ (`stride_2`, $2\Delta t$) | 19 | 0.00347 | 1.21 [0.77, 1.80] | **+0.86** [+0.56, +1.21] | 0.930 (0.828) | 23.5 | 0.197 | **2.30** | 2.63 |
| Flux proxy $\Delta\psi \ge 0.15\,b\lambda_c$ | 19 | 0.00685 | 0.75 [0.33, 1.20] | **+0.44** [+0.11, +0.93] | 0.926 (0.899) | 5.9 | 0.196 | **1.58** | 1.40 |
| Flux proxy $\Delta\psi \ge 0.20\,b\lambda_c$ | 19 | 0.00988 | 0.60 [0.09, 0.98] | **+0.11** [-0.36, +0.59] | 0.932 (0.930) | 0.3 | 0.203 | **1.63** | 1.15 |
| Alfvén cum. time $\tau_{\rm act}\ge 0.06\,\lambda_c/b_{\rm rms}$ | 19 | 0.00231 | 0.80 [0.51, 1.36] | **+1.46** [+1.08, +1.78] | 0.894 (0.559) | 50.3 | 0.214 | **1.89** | 4.46 |
| Fixed cum. $T_{\min} = 0.02$ (const $b,\lambda_c$) | 14 | 0.00211 | 1.52 [0.97, 2.97] | **+1.53** [+0.60, +1.88] | 0.859 (0.348) | 39.9 | 0.181 | **2.66** | 5.88 |
| Fixed cum. $T_{\min} = 0.04$ (const $b,\lambda_c$) | 14 | 0.00304 | 1.12 [0.74, 1.82] | **+1.26** [+0.14, +1.60] | 0.778 (0.275) | 24.9 | 0.196 | **2.07** | 4.38 |
| Fixed cum. $T_{\min} = 0.04$ (`stride_2`, $2\Delta t$) | 14 | 0.00220 | 1.49 [0.94, 3.01] | **+1.35** [+0.23, +1.72] | 0.826 (0.363) | 29.2 | 0.187 | **2.46** | 4.78 |
| Fixed cum. $T_{\min} = 0.06$ (const $b,\lambda_c$) | 14 | 0.00426 | 1.00 [0.54, 2.12] | **+0.97** [-0.52, +1.43] | 0.657 (0.261) | 12.7 | 0.203 | **1.54** | 3.04 |
| Fixed cum. $T_{\min} = 0.09$ (const $b,\lambda_c$) | 14 | 0.00780 | 0.56 [0.09, 1.70] | **+0.59** [-0.86, +1.18] | 0.438 (0.229) | 4.1 | 0.216 | **1.02** | 1.97 |

Table 2 separates tracker-setting sensitivity from cutoff dependence:
1. **Global-fit stability under $2\times$ coarsening and threshold shifts:** Across the $N=19$ isotropic runs, coarsening $\Delta t_{\rm snap}$ by $2\times$ (`stride_2`) changes individual run rates by $-8.6\%$ to $+8.6\%$ at $\eta_\psi=0.05$ and $-8.4\%$ to $+9.2\%$ at $T_{\min}=0.04$, shifting the fitted $\alpha_d$ by $\le 0.11$ ($+1.37 \to +1.28$ at $\eta_\psi=0.05$, $+0.96 \to +0.86$ at $\eta_\psi=0.10$, $+1.26 \to +1.35$ at $T_{\min}=0.04$). Debouncing gaps $>0.04$ (`debounce_0.04`) shifts $\alpha_d$ from $+1.37$ to $+1.26$, and varying $\theta_E \in [0.5, 2.0]$ changes $\alpha_d$ by $0.03$.
2. **Physical cutoff dependence is real and quantified:** Both $\alpha_d$ and the electron-only/ion-coupled ratio depend monotonically on the track cutoff. Positive $\alpha_d$ is strong for smaller cutoffs ($\eta_\psi \le 0.10$, $T_{\min} \le 0.04$), but vanishes ($\alpha_d = +0.11$, 95% bootstrap CI $[-0.36, +0.59]$) at $\eta_\psi = 0.20$. Similarly, the fixed cumulative-active-time electron-only rise holds for $T_{\min} \le 0.06$ but flattens to $\sim 0.87\text{--}1.02$ at $T_{\min}=0.09$ because $T_{\min}=0.09$ approaches the mean electron-only cumulative active time ($\tau_{\rm act} \approx 0.093$ vs. $0.392$ in ion-coupled).

### 4.3 Regime Transition and Exact Aluie Cascade Feedback

![Electron-only to ion-coupled transition in KREHM and finite-beta HALL4](figures/fig3_regime_transition.png)

![Exact Aluie coarse-grained cross-scale energy transfer feedback](figures/fig4_aluie_feedback.png)

Scale-by-scale Aluie decomposition (`data/campaign_summary.json`, Fig. 4) on `B1_ri0.44` ($\lambda_c/\rho_i = 0.48$, **expanded-mask** $f_{\rm area}=1.67\%$) vs. `B1_ri0.014` ($\lambda_c/\rho_i = 13.8$, **expanded-mask** $f_{\rm area}=4.76\%$). All conditioned transfer shares ($\Pi_{\rm rec}$, $\Pi_{\rm rec}/\Pi_{\rm tot}$, $\mathcal{C}$, $\Pi_B^{\rm rec}$, $\Pi_{\rm Hall}^{\rm rec}$), area fractions $f_{\rm area}$, $J_z^2$ shares, and magnetic hyperdissipation shares below and in Fig. 4 are evaluated over the **expanded mask $\mathcal{R}_{\rm rec}$** (neighboring $|J_z|\ge 1.5\,J_{\rm rms}$ connected components touching the $3\times 3$ neighborhood of active X-points, X-point disks of radius $\max(\mathrm{round}(1.5\,\delta_{\rm cs}/\Delta x), 2)$ cells, and one 1-cell binary dilation; Sec. 3.3). On `B1_ri0.014`, this expanded mask carries **$27.7\%$** of $J_z^2$ and **$52.1\%$** of **magnetic hyperdissipation** $\varepsilon_{\rm hyper}^{(B)} \propto (\nabla_\perp^2 J_z)^2$ (not total energy loss; Fig. 4c); on `B1_ri0.44`, it carries **$5.7\%$** of $J_z^2$ and **$5.7\%$** of magnetic hyperdissipation (spanning $5.7\text{--}52.1\%$ across `B1` and $9.4\text{--}28.6\%$ across `C`).

| Scale $k_\ell$ | Regime ($\lambda_c/\rho_i$) | $\Pi_{\rm tot}$ | $\Pi_{\rm rec}$ ($\Pi_{\rm rec}/\Pi_{\rm tot}$) | Conc. $\mathcal{C}$ | $\Pi_B$ | $\Pi_B^{\rm rec}$ | $\Pi_{\rm Hall}$ | $\Pi_{\rm Hall}^{\rm rec}$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 3.2 ($<k_f$) | e-only (0.48) | $-1.40\times 10^{-4}$ | $+8.78\times 10^{-6}$ | — | **$-7.31\times 10^{-4}$** | $+2.80\times 10^{-6}$ | **$-2.91\times 10^{-4}$** | $+1.21\times 10^{-6}$ |
| 3.2 ($<k_f$) | ion-cpl (13.8) | $-6.11\times 10^{-6}$ | $+9.13\times 10^{-6}$ | — | $-2.84\times 10^{-4}$ | $-1.36\times 10^{-5}$ | $-3.16\times 10^{-6}$ | $-1.26\times 10^{-7}$ |
| 15.2 (sub-$\lambda_c$) | e-only (0.48) | $+7.63\times 10^{-3}$ | $+9.37\times 10^{-4}$ (12.3%) | **7.3×** | $+3.54\times 10^{-3}$ | $+6.10\times 10^{-4}$ | $+1.46\times 10^{-3}$ | $+2.61\times 10^{-4}$ |
| 15.2 (sub-$\lambda_c$) | ion-cpl (13.8) | $+3.77\times 10^{-3}$ | $+9.35\times 10^{-4}$ (24.8%) | **5.2×** | $+1.68\times 10^{-3}$ | $+4.96\times 10^{-4}$ | $+9.81\times 10^{-6}$ | $+6.23\times 10^{-6}$ |
| 42.5 ($\approx 1.3/d_e$) | e-only (0.48) | **$+7.76\times 10^{-3}$** | $+1.08\times 10^{-3}$ (13.9%) | **8.3×** | $+4.28\times 10^{-3}$ | $+6.39\times 10^{-4}$ | $+1.54\times 10^{-3}$ | $+2.49\times 10^{-4}$ |
| 42.5 ($\approx 1.3/d_e$) | ion-cpl (13.8) | $+2.46\times 10^{-3}$ | $+1.28\times 10^{-3}$ (52.1%) | **10.9×** | $+1.46\times 10^{-3}$ | $+7.16\times 10^{-4}$ | $+2.39\times 10^{-5}$ | $+1.50\times 10^{-5}$ |
| 55.0 ($\approx 1.7/d_e$) | e-only (0.48) | $+7.29\times 10^{-3}$ | $+9.83\times 10^{-4}$ (**13.5%**) | **8.1×** | $+4.12\times 10^{-3}$ | $+5.69\times 10^{-4}$ | $+1.44\times 10^{-3}$ | $+2.15\times 10^{-4}$ |
| 55.0 ($\approx 1.7/d_e$) | ion-cpl (13.8) | $+1.97\times 10^{-3}$ | $+1.10\times 10^{-3}$ (**55.7%**) | **11.7×** | $+1.21\times 10^{-3}$ | $+6.21\times 10^{-4}$ | $+2.32\times 10^{-5}$ | $+1.43\times 10^{-5}$ |

---

## 5. Grid Convergence (Suite A: $256^2 \to 384^2 \to 512^2$)

Holding all physical parameters, forcing, dissipation ($\nu_H = 9.058\times 10^{-12}$, $\mu_{\rm hypo} = 0.1900$), snapshot interval ($\Delta t_{\rm snap} = 0.005$), and RNG seed (`105`) strictly identical across `A_conv_N256`, `B1_ri0.22`, and `A_conv_N512` ($\rho_i=0.22, d_e=0.030$; $f_{\rm area}$ and $\Pi_{\rm rec}^{\rm sub}$ refer to the expanded mask $\mathcal{R}_{\rm rec}$):

| Grid $N$ | $k_{\max}d_e$ | $b_{\rm rms}$ | $\lambda_c$ | $j_{\rm rms}$ | $\dot{n}(\Delta\psi_{.05})$ | $\dot{n}(\Delta\psi_{.10})$ | $\dot{n}(T_{.04})$ | $R_{\rm loc}$ | $\chi_{\rm ion}$ | $L/\delta$ | $f_{\rm area}$ | $\Pi_{\rm rec}^{\rm sub}$ | Cons. Err |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 256 | 2.55 | 0.294 | 0.195 | 2.99 | $1.90\pm 0.18$ | 0.86 | 2.44 | 0.74 | 0.061 | 4.60 | 2.30% | 17.5% | $2.8\times 10^{-10}$ |
| 384 | 3.84 | 0.288 | 0.197 | 2.79 | $1.72\pm 0.17$ | 1.22 | 2.12 | 1.03 | 0.055 | 6.00 | 2.52% | 20.2% | $2.2\times 10^{-10}$ |
| 512 | 5.10 | 0.286 | 0.194 | 2.71 | $1.97\pm 0.24$ | 1.38 | 2.34 | 1.28 | 0.052 | 6.57 | 2.12% | 16.9% | $7.1\times 10^{-11}$ |

Between $N=384$ and $N=512$, $b_{\rm rms}$ ($0.7\%$), $\lambda_c$ ($1.5\%$), $j_{\rm rms}$ ($2.9\%$), $\chi_{\rm ion}$, $L/\delta$, and $\dot{n}_{\rm rec}$ ($\Delta\psi_{.05}$, $\Delta\psi_{.10}$, $T_{.04}$) all agree within $1\sigma$ Poisson error, while $N=256$ slightly under-resolves $L/\delta$ and $R_{\rm loc}$ (hence all primary KREHM scans `B1`–`B5` are run at $N=384$).

### 5.2 Additional Robustness Checks (`data/extra_robustness.json`)

Three targeted follow-up checks (with exact parameters and seeds recorded in `data/extra_robustness.json`, using the same full $E_z = -\partial_t\psi$ from `solver2d.c`) further test grid resolution at small $d_e$, $N=384$ seed variance, matching radius $r_{\rm link}$, and Schmitt-trigger contiguous-hysteresis spells:
1. **$N=512$ fixed-dissipation check of smallest $d_e$ (`A_conv_de020_N512` vs. `B4_de0.020`, $d_e=0.020$, $k_{\max} d_e = 3.40$ vs. $2.56$, identical $\nu_H, \mu_{\rm hypo}$, `seed=402`):** $b_{\rm rms} = 0.304$ vs. $0.307$, $\lambda_c = 0.192$ vs. $0.194$, $\dot{n}(\Delta\psi_{.05}) = 2.69$ vs. $2.93\pm 0.25$, $\dot{n}(\Delta\psi_{.10}) = 1.85$ vs. $1.65$, and $\dot{n}(T_{.04}) = 3.58$ vs. $3.70$ — confirming within $1\sigma$ that positive $\alpha_d$ at $d_e=0.020$ is grid-converged.
2. **Second independent $N=384$ seeds for `B1` endpoints (`seed=201` for $\rho_i=0.014$, `seed=206` for $\rho_i=0.44$):** yield $\dot{n}(\Delta\psi_{.05}) = 0.91$ vs. $2.95$ (ratio $3.24\times$, vs. $2.77\times$ on primary seeds), $\dot{n}(\Delta\psi_{.10}) = 0.68$ vs. $1.83$ ($2.69\times$), $\dot{n}(T_{.04}) = 1.26$ vs. $2.57$ ($2.04\times$), $\dot{n}(T_{.06}) = 1.11$ vs. $1.82$ ($1.64\times$), and $\dot{n}(T_{.09}) = 0.92$ vs. $0.98$ ($1.07\times$). Moreover, normalizing `B1` rates by realized $b_{\rm rms}/\lambda_c^3$ removes single-seed amplitude/scale scatter and yields a flat ion-coupled plateau followed by a monotonic rise across `B1` (`0.0224, 0.0222, 0.0242, 0.0312, 0.0457, 0.0773` at $\eta_\psi=0.05$, a $3.45\times$ increase).
3. **Matching-radius $r_{\rm link}$ ($0.5\times, 1.0\times, 2.0\times$) and Schmitt-trigger contiguous-hysteresis spells (enter $1.5 J_{\rm rms}, 0.05 b^2$; exit $<0.75 J_{\rm rms}$ or $<0.0125 b^2$, still using full $E_z$):** Varying $r_{\rm link}$ from $1\times$ to $2\times$ changes topological $\dot{n}(\Delta\psi_{.05})$ by $0.0\%$ (`ri=0.014`: $0.91\to 0.91$; `de=0.020` $512^2$: $2.69\to 2.69$) and $4.4\%$ (`ri=0.44`: $2.95\to 2.82$), and $\dot{n}(T_{.04})$ by $\le 1.6\%$. Under Schmitt-trigger contiguous spells ($\Delta t=0.005$), the electron-only/ion-coupled ratio shows the same cutoff progression: $2.55\times$ ($\Delta\psi_{.05}$), $2.15\times$ ($\Delta\psi_{.10}$), $1.68\times$ ($T_{.04}$), $1.19\times$ ($T_{.06}$), and $0.75\times$ ($T_{.09}$).

---

## 6. Reproducibility

All code, exact run parameters (`data/run_parameters.csv`), summary datasets (`data/campaign_summary.json`, `data/runs_table.csv`, `data/validation_summary.json`, `data/extra_robustness.json`), and figure scripts are self-contained inside this directory. On Linux with `gcc`, `libfftw3.so.3`, and Python (`numpy`, `scipy`, `matplotlib`):

- **Fast live verification (~110 s on $\le 2$ CPU cores):** compiles `code/solver2d.c`, runs live V1–V3b validations, runs live clock-independent cadence-sensitivity checks on electron-only and ion-coupled KREHM ($N=256$) comparing the topological vs. legacy trackers, re-fits all scaling variants from `data/campaign_summary.json`, and regenerates all four figures:
  ```bash
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 code/reproduce.py --fast
  ```
- **Regenerate any individual production run or the entire 27-run campaign verbatim from `data/run_parameters.csv`:**
  ```bash
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 code/run_campaign.py --run B1_ri0.44 --workdir ./repro_runs
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 code/run_campaign.py --all --workdir ./repro_runs --refit
  ```

---

## 7. References

1. Nakamura, R., Burch, J. L., Birn, J., et al. (2025), *Outstanding questions and future research of magnetic reconnection*, Space Sci. Rev. (`arXiv:2407.09670`, Sec. 2.3.3).
2. Russell, A. J. B., et al. (2025), *UK White Paper on Magnetic Reconnection*, UK Space Frontiers 2035 (`arXiv:2512.11631`, Objective 8).
3. Liu, Z., Silva, L. M., Milanese, L. M., Zhou, M., Mandell, N. R., & Loureiro, N. F. (2025), *Electron-Only Magnetic Reconnection and Inverse Magnetic-Energy Transfer at Subion Scales*, Phys. Rev. Lett. 134, 155201 (`arXiv:2407.06020`).
4. Khan, M. B., Shay, M. A., Oughton, S., Matthaeus, W. H., Haggerty, C. C., Adhikari, S., Cassak, P. A., Fordin, S., O'Donnell, D., Yang, Y., Bandyopadhyay, R., & Roy, S. (2026), *Factors Controlling the Statistics of Magnetic Reconnection in MHD Turbulence*, Phys. Rev. E (`arXiv:2510.07502`).
5. Khan, M. B., Shay, M. A., Bandyopadhyay, R., Adhikari, S., Matthaeus, W. H., Cassak, P. A., Stawarz, J. E., Roy, S., Oughton, S., Haggerty, C. C., Yang, Y., Pecora, F., & TenBarge, J. M. (2026), *Turbulence at the Correlation Scale as the Driver of Magnetic Reconnection: In Situ Observations and Kinetic Simulations* (`arXiv:2611.17450`).
6. Stawarz, J. E., Muñoz, P. A., Bessho, N., Bandyopadhyay, R., Nakamura, T. K. M., et al. (2024), *The Interplay Between Collisionless Magnetic Reconnection and Turbulence*, Space Sci. Rev. (`arXiv:2407.20787`).
7. Foldes, R., Cerri, S. S., Marino, R., & Camporeale, E. (2024), *Evidence of Dual Energy Transfer Driven by Magnetic Reconnection at Sub-Ion Scales* (`arXiv:2408.02505`).
8. Shi, C., Velli, M., Sioulas, N., & Zhang, Z. (2026), *Properties of Current Sheets in Two-Dimensional Tearing-Mediated Incompressible Magnetohydrodynamic Turbulence*, ApJ (`arXiv:2510.16707`).
9. Albert, I. F., Toledo-Redondo, S., Montagud-Camps, V., Castilla, A., Fargette, N., Lavraud, B., Louarn, P., Owen, C. J., & Zouganelis, I. (2026), *Current Sheets and Magnetic Reconnection Statistics by Solar Orbiter at Few to Tens of Ion Inertial Lengths II: Conditions for Reconnection, and Current Sheet Planarity* (`arXiv:2611.02199`).
10. Wang, Y., Swisdak, M., Drake, J. F., Shay, M. A., Chasapis, A., & Cozzani, G. (2026), *Magnetic Energy Conversion during Turbulent Reconnection in the Earth's Magnetotail* (`arXiv:2612.23531`).
