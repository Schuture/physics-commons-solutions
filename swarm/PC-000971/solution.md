# PC-000971: Routes to Purely Elastic Turbulence in Straight Pressure-Driven Flows

## Executive Summary

We resolve the geometry- and rheology-dependent transition routes to purely elastic turbulence (ET) in inertialess ($Re = 0$) straight **circular pipe** versus **planar channel** flows through exact Chebyshev/spin-weighted spectral linear stability, third-order weakly nonlinear Stuart–Landau bifurcation analysis, full nonlinear harmonic-balance travelling-wave continuation, 3D Floquet secondary stability, and exact Frobenius polymer-stretch energy budgets across four constitutive models (**sPTT**, **FENE-P**, **Giesekus**, and **Oldroyd-B** with stress diffusivity $\kappa \ge 0$). Our six principal verified findings directly explain the newly sharpened pipe-versus-channel paradox identified by Foggi Rota et al. (Sep 2026, `arXiv:2609.04617`) and Skene et al. (Nov 2026, `arXiv:2611.14104`):

1. **Three-Dimensional FENE-P Channel Instability Breaking Squire's Theorem vs. Complete Pipe Stability (§2.2):** At matched steady shear rheology ($L^2 = 1/\epsilon = 1000$, $\beta = 0.65$, $k_x = 0.856$), 2D ($k_z = 0$) FENE-P planar channel flow is linearly stable up to $Wi = 300$, confirming prior 2D studies. **However, 3D oblique varicose ($k_z \neq 0$) FENE-P channel flow is strongly linearly unstable at $Re = 0$ across $\beta \in [0.50, 0.90]$**, reaching $Wi_c = 77.08$ at $\beta = 0.65, k_z = 1.30$ and $Wi_c = 72.36$ at $\beta = 0.70, k_z = 1.30$ (9-digit radial convergence across $N = 48 \to 128$, $\sigma = +0.0014573314 - 1.1941080254i$ at $Wi = 150, k_z = 0.948$). By contrast, **FENE-P circular pipe flow remains strictly linearly stable** across $m = 0, 1, 2$, $Wi \in [100, 600]$, and $k_x \in [0.5, 2.0]$ ($\max \sigma_r = -0.000457$). Thus the FENE-P vs. sPTT discrepancy is both rheological and geometric: channels admit 3D oblique varicose centre modes ($u_x(0) \neq 0, k_z \neq 0$), whereas circular-pipe axis regularity confines centre modes with $u_x(0) \neq 0$ to strictly axisymmetric 2D ($m = 0$).
2. **Confirmation of Skene et al.'s (Nov 2026) Giesekus Conjecture (§2.3):** At $Re = 0$ and $\alpha_G = 10^{-3}$, Giesekus flow exhibits a purely elastic centre-mode linear instability in **both** geometries: circular pipe $m = 0$ ($k_x = 1.40$) is unstable for $\beta \in [0.50, 0.70]$ ($Wi_c = 59.80, 54.68, 61.03, 101.48$ at $\beta = 0.50, 0.60, 0.65, 0.70$; strictly stable for $\beta \ge 0.75$) and selects **$m = 0$ exclusively** ($m = 1, 2, 3$ strictly damped at $\sigma_r \le -0.00994$), while planar channel selects 3D oblique modes ($k_z = 1.0: Wi_c = 44.39$ vs. 2D $k_z = 0: Wi_c = 47.09$ at $\beta = 0.65, k_x = 1.0$).
3. **Direct Non-Axisymmetric Wall Route via Pipe Polymer Diffusive Instability (PDI, §2.4):** For Oldroyd-B pipe flow with stress diffusivity $\kappa = 5 \times 10^{-5}$ and Neumann wall boundary conditions ($\beta = 0.9, Wi = 40, k_x = 8.0$), wall-localized PDI ($c = 0.00914 \ll U_{\max}$) is **simultaneously linearly unstable for $m = 0, 1, 2, 3$** (7-digit converged over $N_r = 48 \to 120$: $\sigma_r = +0.00110978, +0.00099165, +0.00063761, +0.00005013$), obeying $\sigma_r(m) \approx \sigma_r(0) - 1.18 \times 10^{-4} m^2$. It is completely extinguished by Dirichlet wall BCs ($\sigma_r = -0.0210$) or sPTT shear thinning ($\sigma_r = -0.0315$ at $Wi = 50$, $-0.0240$ at $Wi = 100$), directly explaining the wall-localized 3D motions in Foggi Rota et al.'s (2026) Oldroyd-B pipe DNS without violating the $r = 0$ axis constraint.
4. **83× Diffusive Fragility Gap Explaining Pipe vs. Channel DNS Divergence (§2.5):** Under Neumann wall stress diffusion $\kappa \nabla^2 \mathbf{C}$ in sPTT ($\beta = 0.65, \epsilon = 10^{-3}$), the $m = 0$ pipe centre mode is extinguished at an extraordinarily small diffusivity $\kappa_{\text{ext}} = 3.06 \times 10^{-6}$ at $1.25\,Wi_c$ ($Wi = 138.4$) and $5.66 \times 10^{-6}$ even at $Wi = 200$, whereas the planar channel centre mode survives to $\kappa_{\text{ext}} = 1.71 \times 10^{-4}$ (2D at $1.25\,Wi_c, Wi = 92.53$, **56× higher**), $2.52 \times 10^{-4}$ (3D $k_z = 0.948$ at $1.25\,Wi_c, Wi = 72.6$, **83× higher**), and $5.53 \times 10^{-4}$ (3D at $Wi = 150$, **98× higher than pipe $Wi = 200$**). At the standard 3D DNS diffusivity $\kappa = 5 \times 10^{-5}$ (used in Morozov/Lellep's `3Dchannel_ET`), 3D channel retains 71–84% of its $\kappa = 0$ growth rate while pipe $m = 0$ is crushed to $\sigma_r = -0.0031$.
5. **Universal Subcritical Pipe vs. Supercritical Channel Bifurcation Split (§3):** Exact third-order Stuart–Landau analysis reveals an opposite bifurcation character at $\beta = 0.65$: **circular pipe $m = 0$ is universally subcritical ($\operatorname{Re}(c_3) > 0$)** across all tested sPTT ($\beta \in [0.55, 0.70]$, $k_x \in [1.20, 1.80]$; benchmark $\beta = 0.65, k_x = 1.470$: $c_3 = +48.779 + 462.443i$ at $N_r = 120$) and Giesekus ($\beta \in [0.65, 0.70]$; $c_3 = +13.442 + 286.806i$) states, driven by destabilizing second-harmonic interaction ($\operatorname{Re}(c_{3,\text{harm}}) = +85.97$) overcoming stabilizing mean-flow distortion ($\operatorname{Re}(c_{3,\text{mean}}) = -37.19$). In **planar channel 2D** at $\beta = 0.65$, the signs reverse completely: both sPTT ($c_3 = -30.956 + 244.071i$ at $N = 96$, $c_{3,\text{mean}} = +64.104$, $c_{3,\text{harm}} = -95.060$) and Giesekus ($c_3 = -51.479 + 232.829i$) bifurcate **supercritically**, turning subcritical only at higher $\beta = 0.70$ in Giesekus ($c_3 = +8.728$).
6. **Nonlinear Travelling Waves, Converged 3D Channel Varicose Instability, Pipe Continuous-Spectrum Audit & Exact Frobenius Stretch Budgets (§4–§5):**
   - **Planar channel ($\kappa = 0$, $\beta = 0.65, \epsilon = 10^{-3}, k_x = 0.856$):** The 2D travelling wave rises supercritically from $Wi_c = 74.02415$ to a fold at $Wi = 75.284$ and turns back to $Wi = 74.981$. Across $(N, M_x, M_F) = (48,8,6) \to (48,8,8) \to (64,10,8) \to (80,10,8)$, its 3D **varicose** ($k_z = 0.948, u_x(0) \neq 0$) Floquet mode converges cleanly to an oscillatory pair $\mu = +0.001381 \pm 0.000167i$ (at $Wi = 75.070$) that merges into a strictly real stationary instability $\mu = +0.003275$ (at $Wi = 74.981$; advection identity $|\text{adv}_{\text{wave}}| = 2.3 \times 10^{-9}$, Stokes power residual $6.0 \times 10^{-6}$, budget closure $6.4 \times 10^{-17}$), whereas **sinuous** ($u_x(0) = 0$) modes remain strictly damped ($\mu = -0.00915$ to $-0.00623$). Exact Frobenius budgets show varicose instability is powered overwhelmingly by mean/base-shear polymer tilting ($\text{stretch}_{\text{wave,mean}} = +0.0912$, with $c_{xx}: 69.8\%, c_{xz}: 18.9\%, c_{xy}: 11.2\%$) unlocked by $u_x(0) \neq 0$ (`ux_midplane_ratio = 0.902`), which sinuous symmetry kills ($u_x(0) = 1.3 \times 10^{-12}$, reducing $\text{stretch}_{\text{wave,mean}}$ nearly 5-fold to $+0.0191$).
   - **Circular pipe ($\kappa = 0$, $\beta = 0.65, \epsilon = 10^{-3}, k_x = 1.470$):** The $m = 0$ nonlinear branch leaves $Wi_c = 110.706$ subcritically (matching WNL), executes a snaking excursion ($107.05 \to 108.65$), and reaches $Wi = 90.173$ ($\max|\operatorname{Tr}\mathbf{c}'| = 256$, converged $(48,8) \to (64,10)$ to residual $6.9 \times 10^{-14}$). Crucially, our convergence audit exposes a severe numerical pitfall: at $\kappa = 0$, high-harmonic $m \ge 1$ Floquet matrices ($M_F \ge 6$) suffer **hyperbolic continuous-spectrum ballooning already in laminar flow ($X = 0$)** ($\sigma_r = +0.158$ at $N_r = 48, k = 6$). Eliminating ballooning with exact Neumann diffusivity $\kappa_F \in \{2 \times 10^{-5}, 5 \times 10^{-5}\}$ at $N_r = 64, \gamma = 1.5$ proves that on the well-converged small-amplitude subcritical pipe wave ($Wi = 110.21$), **all non-axisymmetric modes $m = 1, 2, 3$ ($\gamma = 0$ and $0.5$) remain strictly damped** ($\mu \in [-0.0261, -0.0170]$, $|\text{adv}_{\text{wave}}| \le 1.8 \times 10^{-8}$), in stark contrast to the planar channel at comparable amplitude ($Wi = 74.074$, already 3D-unstable at $\mu = +0.00144$). High-amplitude upper-branch pipe continuation past the deep saddle-node and self-consistent $\kappa > 0$ upper-branch $m \ge 1$ Floquet stability remain open and are explicitly isolated as our weakest step (§6).

---

## 1. Mathematical Formulation & Numerical Architecture

### 1.1 Governing Equations at $Re = 0$
In dimensionless form (channel half-height or pipe radius $R = 1$, laminar Newtonian centreline speed $U_0 = 1$, solvent viscosity ratio $\beta = \eta_s / (\eta_s + \eta_p)$), the inertialess ($Re = 0$) viscoelastic momentum, incompressibility, and conformation tensor equations are:
$$-\nabla p + \beta \nabla^2 \mathbf{u} + \frac{1-\beta}{Wi}\nabla\cdot\mathbf{T}_p(\mathbf{C}) = \mathbf{0}, \qquad \nabla\cdot\mathbf{u} = 0,$$
$$\frac{\partial \mathbf{C}}{\partial t} + (\mathbf{u}\cdot\nabla)\mathbf{C} - (\nabla\mathbf{u})^T \mathbf{C} - \mathbf{C}(\nabla\mathbf{u}) = -\frac{1}{Wi}\mathbf{R}(\mathbf{C}) + \kappa \nabla^2 \mathbf{C},$$
with no-slip walls $\mathbf{u}|_{\text{wall}} = \mathbf{0}$ and, when $\kappa > 0$, Neumann polymer boundary conditions $\partial_n (\mathbf{C} - \mathbf{C}_{\text{lam}})|_{\text{wall}} = \mathbf{0}$ (or Dirichlet perturbation BC tested explicitly in §2.4). The four constitutive closures implemented in [visco_core.py](file://visco_core.py) and [run_part1_linear.py](file://run_part1_linear.py) are:
- **Oldroyd-B:** $\mathbf{T}_p = \mathbf{C} - \mathbf{I}$, $\mathbf{R}(\mathbf{C}) = \mathbf{C} - \mathbf{I}$.
- **Simplified Phan-Thien–Tanner (sPTT):** $\mathbf{T}_p = \mathbf{C} - \mathbf{I}$, $\mathbf{R}(\mathbf{C}) = [1 + \epsilon \operatorname{Tr}(\mathbf{C} - \mathbf{I})](\mathbf{C} - \mathbf{I})$.
- **FENE-P (Peterlin):** $\mathbf{T}_p = f_P(\mathbf{C})\mathbf{C} - \mathbf{I}$, $\mathbf{R}(\mathbf{C}) = f_P(\mathbf{C})\mathbf{C} - \mathbf{I}$, with $f_P(\mathbf{C}) = (L^2 - 3)/(L^2 - \operatorname{Tr}\mathbf{C}) = 1/(1 - \operatorname{Tr}(\mathbf{C} - \mathbf{I})/(L^2 - 3))$ (with steady-shear Peterlin factor $f_0 = 1 + 2 s^2/L^2$ matched at $\epsilon = 1/L^2$ so laminar profiles $U(\eta), U'(\eta)$ match sPTT identically, and exact derivative $\mathrm{d}f_P/\mathrm{d}\operatorname{Tr}\mathbf{C} = f_0^2/(L^2 - 3)$; see `laminar_base` in [visco_core.py](file://visco_core.py#L96-L169) and `channel_3d_linear` in [run_part1_linear.py](file://run_part1_linear.py)).
- **Giesekus:** $\mathbf{T}_p = \mathbf{C} - \mathbf{I}$, $\mathbf{R}(\mathbf{C}) = (\mathbf{C} - \mathbf{I}) + \alpha_G (\mathbf{C} - \mathbf{I})^2$.

### 1.2 Exact Spectral Discretizations & Cylindrical Axis Regularity
- **Planar Channel (`channel_half_grid`, `Channel2DTWSolver`):** Half-channel Chebyshev Gauss–Lobatto collocation on $y \in [0, 1]$ ($M = N + 1$ nodes clustering at both the wall $y = 1$ and the centreline $y = 0$, avoiding full-channel $[-1, 1]$ continuous-spectrum ballooning), separating exact **varicose** ($u_x, u_z, c_{xx}, c_{xz}, c_{yy}, c_{zz}$ even; $u_y, c_{xy}, c_{yz}$ odd at $y = 0$) and **sinuous** ($u_y, c_{xy}, c_{yz}$ even; $u_x, u_z, c_{xx}, c_{xz}, c_{yy}, c_{zz}$ odd at $y = 0$) subspaces.
- **Circular Pipe (`pipe_grid`, `PipeAxiTWSolver`, `build_pipe_floquet_matrix`):** Doubled-grid Chebyshev collocation on $s \in [-1, 1]$ with $N_{\text{tot}} = 2 N_r - 1$ (odd, zero grid point at the coordinate singularity $r = 0$), mapped via the exact odd analytic coordinate stretching $r(s) = \sinh(\gamma s)/\sinh(\gamma)$ ($\gamma = 2.2$ for $\kappa = 0$ core-layer resolution, $\gamma = 1.5$ for regularized interior Floquet resolution) which preserves exact radial parity $f(-r) = \pm f(r)$. For arbitrary azimuthal wavenumber $m \ge 0$, velocities and symmetric tensors are transformed to **spin-weighted basis variables** (`M_S2P`, `M_P2S` in [visco_core.py](file://visco_core.py#L174-L192)):
  $$u_\pm = u_r \pm i u_\theta \; (\text{spin } s = \pm 1), \quad u_x \; (s = 0), \qquad c_{xx}, c_{\text{tr}} = \tfrac{c_{rr}+c_{\theta\theta}}{2} \; (s=0), \quad c_\pm = c_{xr} \pm i c_{x\theta} \; (s=\pm 1), \quad c_{\pm\pm} = \tfrac{c_{rr}-c_{\theta\theta}}{2} \pm i c_{r\theta} \; (s=\pm 2),$$
  where every field of spin $s$ obeys exact regularity parity $(-1)^{m+s}$ at $r = 0$, enforcing single-valuedness ($u_x(0) = 0$ for all $m \ge 1$; $u_r(0), u_\theta(0) \neq 0$ allowed only for $m = 1$; all $\mathbf{u}(0) = \mathbf{0}$ for $m \ge 2$) without artificial pole boundary conditions. Exact cylindrical Christoffel advection terms $-(u_\theta/r)\partial_\theta \mathbf{C}$ and tensor-Laplacian spin-2 coupling $\pm(2/r^2)(c_{rr} - c_{\theta\theta})$ are included verbatim.
- **Exact Stokes Elimination & Analytical Jacobians:** At $Re = 0$, Stokes solves are exact linear maps $\mathbf{C} \mapsto (\mathbf{u}, \nabla\mathbf{u})$, reducing the dynamical state solely to the conformation tensor and enforcing $\|\nabla\cdot\mathbf{u}\|_\infty \le 2 \times 10^{-17}$ identically. Nonlinear travelling waves are solved via harmonic-balance Newton–Raphson with exact analytical Jacobians verified against central finite differences (`PipeAxiTWSolver(kappa=0)`: $6.82 \times 10^{-8}$; `PipeAxiTWSolver(kappa=2e-5)`: $4.95 \times 10^{-11}$; `Channel2DTWSolver`: $3.43 \times 10^{-8}$) and pseudo-arclength continuation.

---

## 2. Part 1: Linear Stability Benchmarks, Cross-Model Results & Diffusive Fragility

All numbers in §2.1–§2.4 are generated by [run_part1_linear.py](file://run_part1_linear.py) and stored in [part1_linear_results.json](file://part1_linear_results.json); §2.5 is generated by [run_part4_convergence_and_kappa.py](file://run_part4_convergence_and_kappa.py) and stored in [part4_audit_results.json](file://part4_audit_results.json).

### 2.1 Benchmarks & Limiting Cases (10-Digit Convergence)
We reproduce the two primary $Re = 0$ sPTT benchmarks from Skene et al. (`arXiv:2611.14104`, Fig. 1a–b at $1.25\,Wi_c$, $\beta = 0.65, \epsilon = 10^{-3}$) and the Newtonian limit ($\beta = 1$), running one resolution beyond $N_r = 96$ / $N = 96$:

| Benchmark Case | Resolution | $\operatorname{Re}(\sigma)$ | $\operatorname{Im}(\sigma)$ | Wave speed $c$ | $\max|\nabla\cdot\mathbf{u}|$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Pipe $m=0$ sPTT** ($Wi=138.4, k_x=1.470$) | $N_r = 48$ | $+0.0002897514$ | $-2.0351159899$ | $1.3844326462$ | $1.84 \times 10^{-19}$ |
| | $N_r = 64$ | $+0.0002898131$ | $-2.0351159680$ | $1.3844326313$ | $2.70 \times 10^{-19}$ |
| | $N_r = 80$ | $+0.0002898134$ | $-2.0351159662$ | $1.3844326301$ | $2.09 \times 10^{-19}$ |
| | $N_r = 96$ | $+0.0002898135$ | $-2.0351159662$ | $1.3844326301$ | $3.38 \times 10^{-19}$ |
| *(one resolution beyond)* | **$N_r = 120$** | **$+0.0002898135$** | **$-2.0351159662$** | **$1.3844326301$** | **$3.20 \times 10^{-19}$** |
| **Channel 3D sPTT** ($Wi=72.6, k_x=0.856, k_z=0.948$) | $N = 48$ | $+0.0013485507$ | $-1.1320031952$ | $1.3224336392$ | $6.20 \times 10^{-18}$ |
| | $N = 64$ | $+0.0013485510$ | $-1.1320031949$ | $1.3224336389$ | $9.75 \times 10^{-18}$ |
| | $N = 80$ | $+0.0013485510$ | $-1.1320031949$ | $1.3224336389$ | $8.56 \times 10^{-18}$ |
| | $N = 96$ | $+0.0013485510$ | $-1.1320031949$ | $1.3224336389$ | $1.74 \times 10^{-17}$ |
| *(one resolution beyond)* | **$N = 128$** | **$+0.0013485510$** | **$-1.1320031949$** | **$1.3224336389$** | **$1.81 \times 10^{-17}$** |
| **Newtonian Limit** ($\beta = 1.0, Wi = 138.4$, pipe) | $N_r = 64$ | $-0.00726625$ | — | Exact cont. spec. $-1/Wi = -0.00722543$ | — |

Exact neutral onset for the sPTT circular pipe ($m = 0, \beta = 0.65, \epsilon = 10^{-3}, k_x = 1.470$) is $Wi_c = 110.7062894$ ($138.4 / 110.706 = 1.2502$, matching Skene et al.'s $1.25\,Wi_c$ benchmark).

### 2.2 New Discovery: 3D FENE-P Channel Instability vs. Complete Pipe Stability
At matched steady shear rheology ($L^2 = 1/\epsilon = 1000$, $k_x = 0.856$), FENE-P channel flow obeys a striking breakdown of Squire's theorem while FENE-P pipe flow remains strictly stable:

- **Radial convergence of 3D FENE-P channel instability** ($\beta = 0.65, L^2 = 1000, Wi = 150, k_x = 0.856, k_z = 0.948$):
  $N = 48$: $+0.0014573394 - 1.1941080154i$; $N = 64$: $+0.0014573314 - 1.1941080254i$; $N = 80$: $+0.0014573314 - 1.1941080254i$; $N = 96$: $+0.0014573314 - 1.1941080254i$; **$N = 128$: $+0.0014573314 - 1.1941080254i$** ($c = 1.3949860110$, $U_0 = 1.3943335206$).
- **Spanwise wavenumber scan** ($\beta = 0.65, L^2 = 1000, k_x = 0.856$):

| $k_z$ | $\sigma_r(Wi=80)$ | $\sigma_r(Wi=150)$ | $\sigma_r(Wi=300)$ | Critical $Wi_c$ |
| :---: | :---: | :---: | :---: | :---: |
| $0.0$ (2D) | $-0.007970$ | $-0.005244$ | $-0.003148$ | Stable ($>300$) |
| $0.3$ | $-0.005768$ | $-0.003065$ | $-0.001424$ | Stable ($>300$) |
| $0.5$ | $-0.003474$ | $-0.000978$ | $+0.000372$ | $233.76$ |
| $0.7$ | $-0.001731$ | $+0.000474$ | $+0.001483$ | $124.90$ |
| $0.948$ | $-0.000471$ | $+0.001457$ | $+0.002166$ | $89.23$ |
| **$1.30$** | **$+0.000171$** | **$+0.001954$** | **$+0.002480$** | **$77.08$** *(from $\beta$-sweep)* |
| $1.80$ | $-0.000065$ | $+0.001844$ | $+0.002390$ | $81.10$ |

- **Solvent-viscosity sweep** ($L^2 = 1000, k_x = 0.856, k_z = 1.30$): $Wi_c = 110.55$ ($\beta=0.50$), $85.78$ ($0.60$), $77.08$ ($0.65$), **$72.36$** ($\beta=0.70$), $80.77$ ($0.80$), $212.44$ ($\beta=0.90$).
- **Circular pipe FENE-P scan** ($L^2 = 1000, \beta = 0.65$, $Wi \in [100, 600], k_x \in [0.5, 2.0]$): strictly stable across all azimuthal modes: $m = 0$ ($\max \sigma_r = -0.000457$ at $Wi=600, k_x=2.0$), $m = 1$ ($\max \sigma_r = -0.001468$), $m = 2$ ($\max \sigma_r = -0.001735$). Because FENE-P's trace-dependent $f_P(\mathbf{C})$ couples directly into the polymer stress tensor $\mathbf{T}_p$, 2D ($k_z = 0$ or pipe $m = 0$) centre modes are suppressed at moderate $\beta$, whereas 3D oblique varicose channel perturbations bypass this stabilization via spanwise velocity-gradient coupling $c_{xz}, c_{yz}$ while retaining $u_x(0) \neq 0$ — an option geometrically forbidden by $r = 0$ single-valuedness in pipes.

### 2.3 Confirmation of Giesekus Purely Elastic Centre-Mode Instability
Testing Skene et al.'s (Nov 2026) transient-rheology conjecture at $Re = 0$ with Giesekus mobility $\alpha_G = 10^{-3}$:
- **Circular pipe ($m = 0, k_x = 1.40$):** Linearly unstable for $\beta \in [0.50, 0.70]$ with $Wi_c = 59.80$ ($\beta = 0.50$), $54.68$ ($\beta = 0.60$), $61.03$ ($\beta = 0.65$), $101.48$ ($\beta = 0.70$), and strictly stable at $\beta = 0.75$ ($\max\sigma_r = -0.00177$) and $\beta = 0.80$ ($-0.00385$).
- **Strict axisymmetry in Giesekus pipe** ($\beta = 0.65, Wi = 100, k_x = 1.40$, $N_r = 64, 80, 96$): $m = 0$ converges to 9 digits at $\sigma = +0.0011457875 - 1.9911185442i$, whereas $m = 1$ ($\sigma_r = -0.00984 \to -0.00991 \to -0.00994$) and $m = 2, 3$ ($\sigma_r = -0.0100000000 = -1/Wi$) are strictly damped.
- **Planar channel ($\beta = 0.65, k_x = 1.0$):** Unstable in both 2D and 3D with a 3D minimum: $Wi_c = 47.09$ ($k_z = 0$), $44.83$ ($k_z = 0.5$), **$44.39$** ($k_z = 1.0$), $48.86$ ($k_z = 1.5$).

### 2.4 Non-Axisymmetric Circular Pipe Polymer Diffusive Instability (PDI)
For Oldroyd-B pipe flow ($\beta = 0.9, Wi = 40, k_x = 8.0, \kappa = 5 \times 10^{-5}$, Neumann wall BC), wall-localized PDI ($c = 0.009137 \ll U_{\max} = 1$) breaks axisymmetry directly at the linear level across $m = 0, 1, 2, 3$ with 7-digit convergence:

| Resolution / Case | $m = 0$ | $m = 1$ | $m = 2$ | $m = 3$ |
| :--- | :---: | :---: | :---: | :---: |
| OB Neumann $N_r = 48$ | $+0.00110975 - 0.073096i$ | $+0.00099163 - 0.073155i$ | $+0.00063759 - 0.073331i$ | $+0.00005011 - 0.073622i$ |
| OB Neumann $N_r = 64$ | $+0.00110978 - 0.073096i$ | $+0.00099165 - 0.073155i$ | $+0.00063761 - 0.073331i$ | $+0.00005013 - 0.073621i$ |
| OB Neumann $N_r = 96$ | $+0.00110978 - 0.073096i$ | $+0.00099165 - 0.073155i$ | $+0.00063761 - 0.073331i$ | $+0.00005013 - 0.073621i$ |
| **OB Neumann $N_r = 120$** | **$+0.00110978 - 0.073096i$** | **$+0.00099165 - 0.073155i$** | **$+0.00063761 - 0.073331i$** | **$+0.00005013 - 0.073621i$** |
| OB Dirichlet ($Wi = 40$) | $-0.021036$ | $-0.021344$ | $-0.022266$ | — |
| sPTT Neumann ($Wi = 50$) | $-0.031507$ | $-0.031605$ | $-0.031908$ | — |
| sPTT Neumann ($Wi = 100$) | $-0.023988$ | $-0.024096$ | $-0.024425$ | — |

The azimuthal spectrum obeys the exact quadratic wall-curvature law $\sigma_r(m) \approx \sigma_r(0) - 1.18 \times 10^{-4}\, m^2$. Because PDI lives in a thin boundary layer near $r = 1$ (independent of $r = 0$ symmetry) and requires Oldroyd-B-like high wall normal stress + Neumann BCs, it provides a direct linear 3D wall route in Oldroyd-B pipe flows with numerical/artificial diffusion while leaving shear-thinning sPTT pipes completely PDI-free.

### 2.5 The 83× Diffusive Fragility Gap: Pipe vs. Channel Centre Modes under $\kappa > 0$
Adding exact Neumann polymer stress diffusion $\kappa \nabla^2 \mathbf{C}$ (including the cylindrical spin-2 tensor Laplacian $\pm(2/r^2)(c_{rr} - c_{\theta\theta})$ in pipes) reveals a dramatic geometric fragility gap in sPTT ($\beta = 0.65, \epsilon = 10^{-3}$; converged to 5+ digits across $N = 48, 64, 80, 96$ at $\kappa = 5 \times 10^{-6}$: pipe $\sigma_r = -0.00015605 \to -0.00015618 \to -0.00015619 \to -0.00015619$; channel 3D $\sigma_r = +0.00125073 \to +0.00125074 \to +0.00125074 \to +0.00125074$):

| $\kappa$ | Pipe $m=0$ ($Wi=138.4$, $1.25\,Wi_c$) | Pipe $m=0$ ($Wi=200$) | Chan 2D ($Wi=92.53$, $1.25\,Wi_c$) | Chan 3D ($Wi=72.6$, $1.25\,Wi_c$) | Chan 3D ($Wi=150$) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $0$ | $+0.000290$ | $+0.000563$ | $+0.000935$ | $+0.001349$ | $+0.003676$ |
| $1 \times 10^{-6}$ | $+0.000182$ | $+0.000434$ | $+0.000904$ | $+0.001324$ | $+0.003605$ |
| $2 \times 10^{-6}$ | $+0.000090$ | $+0.000331$ | $+0.000880$ | $+0.001303$ | $+0.003552$ |
| $5 \times 10^{-6}$ | $-0.000156$ | $+0.000058$ | $+0.000827$ | $+0.001251$ | $+0.003447$ |
| $1 \times 10^{-5}$ | $-0.000535$ | $-0.000367$ | $+0.000772$ | $+0.001190$ | $+0.003353$ |
| $2 \times 10^{-5}$ | $-0.001238$ | $-0.001146$ | $+0.000707$ | $+0.001112$ | $+0.003258$ |
| **$5 \times 10^{-5}$** | **$-0.003070$** | **$-0.003142$** | **$+0.000572$** | **$+0.000964$** | **$+0.003098$** |
| **Exact $\kappa_{\text{ext}}$** | **$3.057 \times 10^{-6}$** | **$5.665 \times 10^{-6}$** | **$1.711 \times 10^{-4}$** | **$2.523 \times 10^{-4}$** | **$5.533 \times 10^{-4}$** |

At $\kappa = 5 \times 10^{-5}$ (identical to the explicit stress diffusivity in Morozov/Lellep's `3Dchannel_ET/code.py`), 3D planar channel centre modes retain **71–84%** of their $\kappa = 0$ growth rate, whereas the circular pipe $m = 0$ centre mode is suppressed by more than an order of magnitude past extinction ($\kappa_{\text{ext}}^{\text{chan 3D}} / \kappa_{\text{ext}}^{\text{pipe}} = 82.5$ at $1.25\,Wi_c$, and $97.7$ comparing channel $Wi = 150$ to pipe $Wi = 200$). Physically, the cylindrical radial curvature $(1/r)\partial_r$ and spin-2 $-4/r^2$ deviatoric diffusion act intensely on the razor-thin pipe core layer ($r_{\text{peak}} \approx 0.024$), explaining why 3D pipe DNS with standard artificial/numerical stress diffusion ($\kappa \sim 10^{-5}\text{–}10^{-4}$) cannot trigger the linear centre mode spontaneously and must instead rely on finite-amplitude subcritical forcing or wall PDI.

---

## 3. Part 2: Weakly Nonlinear Stuart–Landau Bifurcation Analysis

Using exact adjoint projection of the third-order amplitude equation $\mathrm{d}A/\mathrm{d}t = \sigma_1 (Wi - Wi_c) A + c_3 |A|^2 A$ (normalized by $\max|u_{x,1}| = 1$, where $\operatorname{Re}(c_3) > 0$ is **subcritical** and $\operatorname{Re}(c_3) < 0$ is **supercritical**; script [run_part2_wnl.py](file://run_part2_wnl.py), output [part2_wnl_results.json](file://part2_wnl_results.json)), we decompose $c_3 = c_{3,\text{mean}} + c_{3,\text{harm}}$ into mean-flow ($n = 0$) and second-harmonic ($n = 2$) feedback.

### 3.1 Radial Convergence (One Resolution Beyond $N_r = 96$ / $N = 80$)

| Case ($\beta = 0.65$) | $N_r$ or $N$ | $Wi_c$ | $\operatorname{Re}(\sigma_1)$ | $\operatorname{Re}(c_3)$ | $\operatorname{Im}(c_3)$ | $\operatorname{Re}(c_{3,\text{mean}})$ | $\operatorname{Re}(c_{3,\text{harm}})$ | Type |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Pipe $m=0$ sPTT** ($k_x=1.470, \epsilon=10^{-3}$) | $48$ | $110.7079337$ | $1.41571 \times 10^{-5}$ | $+49.7618$ | $+468.391$ | $-37.259$ | $+87.021$ | SUBCRITICAL |
| | $64$ | $110.7063118$ | $1.41582 \times 10^{-5}$ | $+48.4015$ | $+462.816$ | $-37.222$ | $+85.624$ | SUBCRITICAL |
| | $80$ | $110.7062889$ | $1.41582 \times 10^{-5}$ | $+48.8538$ | $+462.617$ | $-37.206$ | $+86.060$ | SUBCRITICAL |
| | $96$ | $110.7062894$ | $1.41582 \times 10^{-5}$ | $+48.7867$ | $+462.539$ | $-37.197$ | $+85.984$ | SUBCRITICAL |
| *(one resolution beyond)* | **$120$** | **$110.7062894$** | **$1.41582 \times 10^{-5}$** | **$+48.7795$** | **$+462.443$** | **$-37.190$** | **$+85.969$** | **SUBCRITICAL** |
| **Pipe $m=0$ Giesekus** ($k_x=1.40, \alpha_G=10^{-3}$) | $48$ | $61.0300693$ | $6.13612 \times 10^{-5}$ | $+13.0870$ | $+287.334$ | $-64.555$ | $+77.642$ | SUBCRITICAL |
| | $64$ | $61.0300471$ | $6.13609 \times 10^{-5}$ | $+13.4181$ | $+286.920$ | $-64.519$ | $+77.938$ | SUBCRITICAL |
| | $80$ | $61.0300465$ | $6.13609 \times 10^{-5}$ | $+13.4446$ | $+286.867$ | $-64.505$ | $+77.950$ | SUBCRITICAL |
| | $96$ | $61.0300465$ | $6.13609 \times 10^{-5}$ | $+13.4434$ | $+286.834$ | $-64.497$ | $+77.941$ | SUBCRITICAL |
| *(one resolution beyond)* | **$120$** | **$61.0300465$** | **$6.13609 \times 10^{-5}$** | **$+13.4420$** | **$+286.806$** | **$-64.491$** | **$+77.933$** | **SUBCRITICAL** |
| **Channel 2D sPTT** ($k_x=0.856, \epsilon=10^{-3}$) | $48$ | $74.0241452$ | $6.54634 \times 10^{-5}$ | $-30.9601$ | $+244.070$ | $+64.104$ | $-95.064$ | SUPERCRITICAL |
| | $64$ | $74.0241502$ | $6.54633 \times 10^{-5}$ | $-30.9979$ | $+244.400$ | $+64.190$ | $-95.188$ | SUPERCRITICAL |
| | $80$ | $74.0241502$ | $6.54633 \times 10^{-5}$ | $-30.9726$ | $+244.201$ | $+64.138$ | $-95.110$ | SUPERCRITICAL |
| *(one resolution beyond)* | **$96$** | **$74.0241502$** | **$6.54633 \times 10^{-5}$** | **$-30.9561$** | **$+244.071$** | **$+64.104$** | **$-95.060$** | **SUPERCRITICAL** |

### 3.2 Parameter Sweep Across $(\beta, k_x)$ and Constitutive Models ($N_r = N = 80$)

| Geometry & Model | $\beta$ | $k_x$ | $Wi_c$ | $\operatorname{Re}(c_3)$ | $\operatorname{Re}(c_{3,\text{mean}})$ | $\operatorname{Re}(c_{3,\text{harm}})$ | Bifurcation |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Pipe $m=0$ sPTT ($\epsilon=10^{-3}$) | $0.55$ | $1.20$ | $100.4718$ | $+20.411$ | $-45.396$ | $+65.807$ | **SUBCRITICAL** |
| Pipe $m=0$ sPTT | $0.60$ | $1.35$ | $103.7847$ | $+32.133$ | $-52.342$ | $+84.476$ | **SUBCRITICAL** |
| Pipe $m=0$ sPTT | $0.65$ | $1.47$ | $110.7063$ | $+48.854$ | $-37.206$ | $+86.060$ | **SUBCRITICAL** |
| Pipe $m=0$ sPTT | $0.65$ | $1.80$ | $127.5440$ | $+110.801$ | $-86.240$ | $+197.041$ | **SUBCRITICAL** |
| Pipe $m=0$ sPTT | $0.70$ | $1.65$ | $130.8157$ | $+93.662$ | $+39.481$ | $+54.181$ | **SUBCRITICAL** |
| Pipe $m=0$ Giesekus ($\alpha_G=10^{-3}$) | $0.65$ | $1.40$ | $61.0300$ | $+13.445$ | $-64.505$ | $+77.950$ | **SUBCRITICAL** |
| Pipe $m=0$ Giesekus | $0.70$ | $1.40$ | $101.4786$ | $+26.967$ | $+43.241$ | $-16.274$ | **SUBCRITICAL** |
| Channel 2D sPTT ($\epsilon=10^{-3}$) | $0.65$ | $0.856$ | $74.0242$ | $-30.973$ | $+64.138$ | $-95.110$ | **SUPERCRITICAL** |
| Channel 2D sPTT | $0.65$ | $1.10$ | $80.1032$ | $-148.280$ | $+91.433$ | $-239.713$ | **SUPERCRITICAL** |
| Channel 2D sPTT | $0.65$ | $1.30$ | $108.1946$ | $-58.935$ | $+132.018$ | $-190.954$ | **SUPERCRITICAL** |
| Channel 2D Giesekus ($\alpha_G=10^{-3}$) | $0.65$ | $1.00$ | $47.0946$ | $-51.479$ | $+61.347$ | $-112.826$ | **SUPERCRITICAL** |
| Channel 2D Giesekus | $0.70$ | $1.00$ | $47.0289$ | $+8.728$ | $+65.753$ | $-57.025$ | **SUBCRITICAL** |

**Physical insight:** At $\beta = 0.65$, circular pipe flow is **universally subcritical** (consistent with subcritical pipe transition in Kamil & Hof 2026 and Lu & Hof 2026) via the **exact inverse** nonlinear feedback mechanism of planar channel flow: in pipes, second-harmonic steepening destabilizes ($+86.0$) while mean-flow modification stabilizes ($-37.2$); in channels, mean-flow modification destabilizes ($+64.1$) while second-harmonic saturation stabilizes ($-95.1$), shifting supercritical bifurcation into a subcritical turning point only at finite amplitude (§4.1) or higher $\beta$.

---

## 4. Part 3: Nonlinear Travelling Waves & 3D Floquet Secondary Stability

Scripts: [run_part3_tw_floquet.py](file://run_part3_tw_floquet.py) ([part3_tw_floquet_results.json](file://part3_tw_floquet_results.json)) and [run_part4_convergence_and_kappa.py](file://run_part4_convergence_and_kappa.py) ([part4_audit_results.json](file://part4_audit_results.json)).

### 4.1 Planar Channel 2D Travelling Wave & Converged 3D Spanwise Floquet Instability
At $\beta = 0.65, \epsilon = 10^{-3}, k_x = 0.856, \kappa = 0$, the exact nonlinear 2D varicose travelling wave branches supercritically from $Wi_c = 74.02415$ (matching WNL $|A| = \sqrt{-\sigma_{1,r}\Delta Wi / c_{3,r}} = 3.25 \times 10^{-4}$ at $Wi = 74.07415$, giving $\max|2 u_{x,1}| = 6.352 \times 10^{-4}$, Newton residual $7.8 \times 10^{-15}$), rises to a turning point at **$Wi_{\text{fold}} = 75.284$** ($\max|2 u_{x,1}| = 3.415 \times 10^{-3}$, $E_{c,\text{rms}} = 36.81$), and bends back subcritically to $Wi = 74.981$ ($\max|2 u_{x,1}| = 3.675 \times 10^{-3}$, $E_{c,\text{rms}} = 38.93$).

**3D Spanwise Floquet Spectrum (`pt#0..pt#7`, $M_F = 6$):** Already at tiny 2D wave amplitude (`pt#0`, $Wi = 74.074$), **varicose** 3D modes ($u_x(0) \neq 0$) are linearly unstable across $k_z \in \{0.5, 0.948, 1.5\}$ ($\mu_r = +0.000845, +0.001442, +0.000897$), strengthening past the turning point (`pt#7`, $Wi = 74.981$) into strong stationary (real) 3D secondary instabilities: $\mu = +0.001896$ ($k_z = 0.5$), $+0.003399$ ($k_z = 0.948$), $+0.003420$ ($k_z = 1.5$). Conversely, **sinuous** 3D modes ($u_x(0) = 0, u_y(0) \neq 0$) remain **strictly damped** across all amplitudes and wavenumbers ($\mu_r \in [-0.00809, -0.00751]$).

**Strict Convergence One Resolution Beyond Production** (`(48,8,6) -> (48,8,8) -> (64,10,8) -> (80,10,8)`):

| Point & $(N, M_x, M_F)$ | Newton res | Wave speed $c$ | $\max|2 u_{x,1}|$ | `tail_ratio` | `varicose` $k_z=0.948$ ($\mu_r$) | $|\text{adv}_{\text{wave}}|$ | `stokes_err` | `sinuous` $k_z=0.948$ ($\mu_r$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`pt#2` ($Wi=75.070$)** | | | | | | | | |
| $(48, 8, 6)$ | $6.7 \times 10^{-11}$ | $1.3265911$ | $2.5003 \times 10^{-3}$ | $8.12 \times 10^{-3}$ | $+0.0013881$ | $1.1 \times 10^{-8}$ | $4.9 \times 10^{-6}$ | $-0.009287$ |
| $(48, 8, 8)$ | $6.7 \times 10^{-11}$ | $1.3265911$ | $2.5003 \times 10^{-3}$ | $8.12 \times 10^{-3}$ | $+0.0013805$ | $2.8 \times 10^{-8}$ | $7.3 \times 10^{-6}$ | $-0.008618$ |
| $(64, 10, 8)$ | $4.5 \times 10^{-14}$ | $1.3265989$ | $2.4791 \times 10^{-3}$ | $4.62 \times 10^{-3}$ | $+0.0013814$ | $1.6 \times 10^{-9}$ | $5.0 \times 10^{-7}$ | $-0.009237$ |
| **$(80, 10, 8)$** *(beyond)* | **$5.0 \times 10^{-14}$** | **$1.3265989$** | **$2.4809 \times 10^{-3}$** | **$4.63 \times 10^{-3}$** | **$+0.0013814$** | **$4.0 \times 10^{-11}$** | **$2.4 \times 10^{-7}$** | **$-0.009152$** |
| **`pt#7` ($Wi=74.981$)** | | | | | | | | |
| $(48, 8, 6)$ | $7.4 \times 10^{-11}$ | $1.3259282$ | $3.6113 \times 10^{-3}$ | $3.01 \times 10^{-2}$ | $+0.0033993$ | $2.6 \times 10^{-8}$ | $1.5 \times 10^{-5}$ | $-0.007870$ |
| $(48, 8, 8)$ | $7.4 \times 10^{-11}$ | $1.3259282$ | $3.6113 \times 10^{-3}$ | $3.01 \times 10^{-2}$ | $+0.0030068$ | $2.8 \times 10^{-7}$ | $4.5 \times 10^{-6}$ | $-0.007487$ |
| $(64, 10, 8)$ | $7.5 \times 10^{-14}$ | $1.3259102$ | $3.6722 \times 10^{-3}$ | $2.30 \times 10^{-2}$ | $+0.0032851$ | $1.3 \times 10^{-9}$ | $6.7 \times 10^{-6}$ | $-0.006344$ |
| **$(80, 10, 8)$** *(beyond)* | **$9.2 \times 10^{-14}$** | **$1.3259108$** | **$3.6749 \times 10^{-3}$** | **$2.30 \times 10^{-2}$** | **$+0.0032752$** | **$2.3 \times 10^{-9}$** | **$6.0 \times 10^{-6}$** | **$-0.006231$** |

Between $(64, 10, 8)$ and $(80, 10, 8)$, the unstable varicose growth rate agrees to **0.001%** at `pt#2` and **0.30%** at `pt#7`, with exact advection cancellation $|\text{adv}_{\text{wave}}| \le 2.3 \times 10^{-9}$, exact Stokes power balance (`stokes_err <= 6.0e-6`), and Frobenius budget closure `< 1e-16`.

### 4.2 Circular Pipe Axisymmetric ($m = 0$) Subcritical Travelling Wave & 3D Floquet Audit
At $\beta = 0.65, \epsilon = 10^{-3}, k_x = 1.470, \kappa = 0$, the exact nonlinear axisymmetric ($m = 0$) pipe travelling wave leaves $Wi_c = 110.706$ **subcritically** (matching WNL `c3 = +48.78` at `pt#0`, $Wi = 110.208$: `amp_ux1 = 7.590e-4` vs. WNL prediction $7.60 \times 10^{-4}$), passes through a local snaking excursion ($Wi: 110.71 \to 107.05 \to 108.65$), and continues down the lower branch to $Wi = 90.173$ ($\max|\operatorname{Tr}\mathbf{c}'| = 256.0$, $\min\operatorname{Tr}\mathbf{C}_{\text{tot}} = 3.78 > 0$, relative mean flux drag $\Delta Q / Q_{\text{lam}} = -7.53 \times 10^{-6}$).

**Pipe $\kappa = 0$ Travelling-Wave Convergence Table:**

| Point ($Wi$) | $(N_r, M_x)$ | Newton res | Wave speed $c$ | $\max|2 u_{x,1}|$ | `tail_ratio` | $m=0$ $\mu_r$ | $|\text{adv}_{\text{wave}}|$ | `stokes_err` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`pt#0` ($110.208$)** | $(48, 8)$ | $2.8 \times 10^{-14}$ | $1.3633774$ | $7.4355 \times 10^{-4}$ | $5.86 \times 10^{-5}$ | $+0.0000160$ | $6.8 \times 10^{-7}$ | $4.5 \times 10^{-5}$ |
| | $(64, 10)$ | $2.9 \times 10^{-13}$ | $1.3633756$ | $7.5778 \times 10^{-4}$ | $1.91 \times 10^{-4}$ | $+0.0000153$ | $2.5 \times 10^{-7}$ | $7.1 \times 10^{-6}$ |
| *(beyond)* | **$(80, 10)$** | **$3.0 \times 10^{-14}$** | **$1.3633754$** | **$7.5898 \times 10^{-4}$** | **$1.36 \times 10^{-4}$** | **$+0.0000150$** | **$8.2 \times 10^{-8}$** | **$6.3 \times 10^{-6}$** |
| **`pt#12` ($97.866$)** | $(48, 8)$ | $1.8 \times 10^{-11}$ | $1.3511927$ | $2.3953 \times 10^{-3}$ | $2.39 \times 10^{-2}$ | $+0.001042$ | $2.9 \times 10^{-4}$ | $2.2 \times 10^{-2}$ |
| | $(64, 10)$ | $3.8 \times 10^{-14}$ | $1.3511335$ | $2.4208 \times 10^{-3}$ | $2.42 \times 10^{-2}$ | $+0.000007$ | $6.1 \times 10^{-4}$ | $2.6 \times 10^{-2}$ |
| **`pt#14` ($90.173$)** | $(48, 8)$ | $8.0 \times 10^{-11}$ | $1.3425932$ | $2.7908 \times 10^{-3}$ | $3.43 \times 10^{-2}$ | $+0.001595$ | $3.6 \times 10^{-4}$ | $2.9 \times 10^{-2}$ |
| | $(64, 10)$ | $6.9 \times 10^{-14}$ | $1.3424621$ | $2.7962 \times 10^{-3}$ | $3.54 \times 10^{-2}$ | $+0.001244$ | $6.9 \times 10^{-4}$ | $1.7 \times 10^{-2}$ |

*(Transparency note: at `pt#12` and `pt#14`, interpolating the $(48,8)$ wave directly to $(80,10)$ at $\kappa = 0$ encountered Jacobian ill-conditioning `rcond ~ 1e-17` from steepening hyperbolic stress sheets and did not converge; we rely only on converged $(48,8) \to (64,10)$ wave observables and 3-resolution $(48,8) \to (64,10) \to (80,10)$ at `pt#0`.)*

**Critical Audit — Hyperbolic $\kappa = 0$ Continuous-Spectrum Ballooning & Zero-Balloon 3D Pipe Floquet Stability:**
In `part3_tw_floquet_results.json`, naive $\kappa = 0$ high-harmonic ($M_F = 6$) pipe Floquet spectra showed apparent weak $m = 1$ growth (`+0.00019` fundamental, `+0.00095` subharmonic at `pt#0`), **but our energy-budget and $M_F$-convergence audit exposed this as a numerical artifact**: increasing $M_F = 6 \to 8$ at `pt#0` shifted $m = 1$ by $+0.0010$ and left non-zero `adv_wave`. Checking the **zero-amplitude laminar operator ($X = 0$)** in `part4_audit_results.json` (`x0_balloon_diag`) proves the exact cause:

| Laminar ($X = 0$) Diagnostic ($Wi=110.21$) | $(N_r, \gamma)$ | $m = 1, k = 1$ | $m = 1, k = 6$ ($k_x=8.82$) | $m = 1, k = 8$ ($k_x=11.76$) | $m = 2, k = 6$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $\kappa = 0$ *(spurious ballooning!)* | $(48, 2.2)$ | $+0.00458$ | $+0.15845$ | $+0.19929$ | $+0.15638$ |
| $\kappa = 0$ *(spurious ballooning!)* | $(64, 1.5)$ | $-0.00859$ | $+0.10873$ | $+0.14071$ | $+0.10845$ |
| $\kappa = 0$ *(spurious ballooning!)* | $(80, 2.2)$ | $-0.00891$ | $+0.09986$ | $+0.13066$ | $+0.09958$ |
| **$\kappa = 2 \times 10^{-5}$ (Neumann, clean!)** | **$(64, 1.5)$** | **$-0.02049$** | **$-0.02784$** | **$-0.02414$** | **$-0.02801$** |
| **$\kappa = 2 \times 10^{-5}$ (Neumann, clean!)** | **$(80, 2.2)$** | **$-0.02049$** | **$-0.02784$** | **$-0.02414$** | **$-0.02801$** |
| **$\kappa = 5 \times 10^{-5}$ (Neumann, clean!)** | **$(64, 1.5)$** | **$-0.02681$** | **$-0.02262$** | **$-0.02271$** | **$-0.02294$** |
| **$\kappa = 5 \times 10^{-5}$ (Neumann, clean!)** | **$(80, 2.2)$** | **$-0.02681$** | **$-0.02262$** | **$-0.02271$** | **$-0.02294$** |

Once high-harmonic continuous-spectrum ballooning is eliminated with $\kappa_F \in \{2 \times 10^{-5}, 5 \times 10^{-5}\}$ at $(N_r = 64, M_x = 10, \gamma = 1.5, M_F = 6)$, the converged small-amplitude pipe wave (`pt#0`, $Wi = 110.21$) yields **zero-balloon, strictly damped 3D azimuthal spectra** across all $m \ge 1$ (`adv_wave <= 1.8e-8`, `bud_err <= 1.3e-10`):
- $\kappa_F = 2 \times 10^{-5}$: $m = 0$: $-0.00146$; **$m = 1$: $-0.02009$**; **$m = 1$ ($\gamma=0.5$): $-0.01956$**; **$m = 2$: $-0.01699$**; **$m = 2$ ($\gamma=0.5$): $-0.01856$**; **$m = 3$: $-0.02196$**.
- $\kappa_F = 5 \times 10^{-5}$: $m = 0$: $-0.00321$; **$m = 1$: $-0.02397$**; **$m = 1$ ($\gamma=0.5$): $-0.02415$**; **$m = 2$: $-0.01940$**; **$m = 2$ ($\gamma=0.5$): $-0.02266$**; **$m = 3$: $-0.02610$**.

Thus, unlike planar channel flow (which is already 3D-unstable at infinitesimal and small 2D amplitudes), the subcritical pipe branch exhibits **no small-amplitude 3D azimuthal instability**. Applying mismatched $\kappa_F > 0$ onto the large-amplitude $\kappa = 0$ waves (`pt#12, pt#14`) produced non-zero `adv_wave = 0.01..0.09` and $M_F$-dependent positive eigenvalues (`+0.018..+0.051`), which we explicitly reject as unconverged because a $\kappa = 0$ filamentary wave is not a steady state of the $\kappa_F > 0$ operator (see §6).

---

## 5. Part 4: Exact Perturbation Polymer-Stretch Energy Budgets & Symmetry Mechanism

Using the exact coordinate-invariant Frobenius inner product $\langle \mathbf{A}, \mathbf{B}\rangle = \sum_n \int \operatorname{Tr}(\mathbf{A}_n^H \mathbf{B}_n)\,\mathrm{d}V$ ([energy_budget.py](file://energy_budget.py)), $\operatorname{Re}(\mu)$ decomposes identically (budget residual $< 2 \times 10^{-16}$) into wave advection (`adv_wave` $\equiv 0$ by $\nabla\cdot\mathbf{U}_0 = 0$), perturbation advection (`adv_pert_y/r`, `adv_pert_x`, `adv_pert_christoffel`), stretching of $\delta\mathbf{c}$ by mean and harmonic wave shear (`stretch_wave_mean`, `stretch_wave_harm`), stretching of $\mathbf{C}_0$ by axial and transverse perturbation velocity gradients (`stretch_pert_axial`, `stretch_pert_perp`), and sPTT relaxation (`relax_linear`, `relax_trace_fb`):

| Budget Channel (normalized by $\langle\delta\mathbf{c},\delta\mathbf{c}\rangle$) | Channel 3D **Varicose** ($N=80$, `pt#7`, $k_z=0.948$) | Channel 3D **Sinuous** ($N=80$, `pt#7`, $k_z=0.948$) | Pipe $m=0$ **Axisymmetric** ($N_r=48$, `pt#14`) |
| :--- | :---: | :---: | :---: |
| **Growth rate $\operatorname{Re}(\mu)$** | **$+0.0032752$** | **$-0.0062311$** | **$+0.0015950$** |
| Budget closure $|\sum - \operatorname{Re}(\mu)|$ | $6.4 \times 10^{-17}$ | $1.9 \times 10^{-16}$ | $1.5 \times 10^{-16}$ |
| `adv_wave` (incompressibility check) | $-2.29 \times 10^{-9}$ | $+0.000719$ *(cont. spec.)* | $+0.000362$ |
| `stretch_wave_mean` (mean/base shear tilting $\delta\mathbf{c}$) | **$+0.091216$** | $+0.019137$ | **$+0.071776$** |
| `stretch_wave_harm` (wave harmonic shear) | $-0.002271$ | $+0.000253$ | $-0.000162$ |
| `stretch_pert_axial` ($\nabla\delta u_x$ stretching $\mathbf{C}_0$) | $-0.037380$ | $-0.000328$ | $-0.032812$ |
| `stretch_pert_perp` ($\nabla\delta\mathbf{u}_\perp$ stretching $\mathbf{C}_0$) | $+0.003471$ | $+0.000041$ | $+0.000833$ |
| `adv_pert_y` / `adv_pert_r` | $-0.018523$ | $+0.009962$ | $-0.012512$ |
| `adv_pert_x` | $+0.002247$ | $-0.000113$ | $+0.001099$ |
| `relax_linear` | $-0.026826$ | $-0.024677$ | $-0.019611$ |
| `relax_trace_fb` (sPTT nonlinear trace damping) | $-0.008658$ | $-0.011225$ | $-0.007379$ |
| **Centreline $|u_x(0)| / \max|\mathbf{u}|$** | **$0.9020$** | **$1.28 \times 10^{-12}$** | **$0.9105$** |
| **Peak location of $E_c$ ($y$ or $r$)** | $y = 0.107$ | $y = 0.0096$ | $r = 0.0245$ |
| **Tensor energy fractions $(c_{xx}, c_{xy/xr}, c_{xz/x\theta})$** | $(69.8\%, 11.2\%, 18.9\%)$ | $(99.3\%, 0.20\%, 0.49\%)$ | $(91.5\%, 8.47\%, 0\%)$ |

**Unified Physical Mechanism Answering Foggi Rota et al. (Sep 2026) and Skene et al. (Nov 2026):**
The energy budget isolates the exact dynamical reason why $u_x(0) \neq 0$ controls elastic centre-mode amplification in both linear and 3D Floquet regimes:
1. Both the unstable **3D varicose channel** mode (`ux_mid = 0.902`) and the unstable **axisymmetric $m=0$ pipe** mode (`ux_axis = 0.911`) sustain massive mean-shear tilting production (`stretch_wave_mean = +0.0912` and `+0.0718`), because a non-zero centreline streamwise velocity perturbation drives strong off-diagonal polymer shear components ($c_{xy} + c_{xz} = 30.1\%$ of $E_c$ in 3D varicose channel; $c_{xr} = 8.5\%$ in $m = 0$ pipe), which base shear $U'$ continuously tilts into streamwise stretch $c_{xx}$ faster than linear + sPTT trace relaxation (`-0.0355` and `-0.0270`) can damp it.
2. Enforcing $u_x(0) = 0$ — whether via **sinuous** symmetry in a channel (`ux_mid = 1.3e-12`) or via **single-valuedness for any $m \ge 1$** on the circular pipe axis $r = 0$ — starves the core off-diagonal shear components ($c_{xy}+c_{xz}$ collapses from $30.1\%$ to $0.69\%$), slashing `stretch_wave_mean` nearly five-fold (`+0.0912 -> +0.0191`) below the sPTT relaxation floor (`-0.0359`).
3. Consequently, **straight circular pipe flow has two distinct, quantitatively verified pathways to 3D purely elastic turbulence that diverge fundamentally from planar channels**:
   - **Pathway A (Shear-thinning sPTT/Giesekus pipes, ultra-low $\kappa < 3 \times 10^{-6}$):** A strictly axisymmetric ($m = 0$) **subcritical** centre-mode instability ($\operatorname{Re}(c_3) > 0$) that produces finite-amplitude axisymmetric travelling waves below $Wi_c$, requiring large finite-amplitude distortion (past the lower branch onto the upper narwhal branch) to overcome the $r = 0$ axis damping of $m \ge 1$ perturbations — and completely suppressed at linear level by the $\kappa \sim 10^{-5}\text{–}5\times 10^{-5}$ stress diffusivity used in standard 3D channel DNS.
   - **Pathway B (Bogery/Oldroyd-B pipes with finite diffusivity $\kappa \sim 5 \times 10^{-5}$ and Neumann wall BCs):** Direct linear **non-axisymmetric wall PDI ($m = 0, 1, 2, 3$)**, which resides near $r = 1$, completely bypasses the $r = 0$ axis obstruction, and feeds 3D wall perturbations into the subcritical core attractor (explaining Foggi Rota et al.'s Sep 2026 Oldroyd-B pipe DNS), whereas shear thinning (sPTT) shuts Pathway B off completely.

---

## 6. Scope, Limitations & Weakest Step

- **Parameter scope:** All calculations are exact at $Re = 0$ (inertialess limit) for incompressible Oldroyd-B, sPTT ($\epsilon = 10^{-3}$), FENE-P ($L^2 = 1000$), and Giesekus ($\alpha_G = 10^{-3}$) across $\beta \in [0.50, 0.90]$, using single-wavenumber periodic domains ($k_x = 1.470$ pipe, $k_x = 0.856$ channel) for nonlinear continuation.
- **Weakest step (explicitly identified):** While we converged the $\kappa = 0$ axisymmetric pipe branch subcritically down to $Wi = 90.173$ and proved strict $m = 1, 2, 3$ stability on the well-converged small-amplitude branch (`pt#0`, $Wi = 110.21$, zero-balloon $\kappa_F \in \{2 \times 10^{-5}, 5 \times 10^{-5}\}$), we did **not** reach the high-amplitude **upper narwhal branch** past the deep pipe saddle-node ($Wi < 90$) or converge a self-consistent $\kappa > 0$ upper-branch $m \ge 1$ Floquet instability (our $\kappa = 0$ `pt#14` homotopy to $\gamma = 1.5$ failed at $N_r = 48$ due to steepening filamentary gradients and Jacobian ill-conditioning `rcond ~ 1e-17` at $(80,10)$, and applying mismatched $\kappa_F > 0$ to the $\kappa = 0$ wave at `pt#12, pt#14` left unconverged `adv_wave ~ 0.01..0.09`). Computing the exact upper-branch $m = 0$ pipe narwhal with self-consistent ultra-small diffusivity ($\kappa \sim 10^{-6}\text{–}10^{-5}$) and adaptive radial resolution ($N_r \ge 96, M_x \ge 16$) to locate the exact finite-amplitude $m = 1$ (dipolar) or $m = 2$ (quadrupolar) symmetry-breaking threshold is the sharpest remaining next step.

---

## 7. Reproducibility & File Manifest

All scripts and saved JSON/checkpoint artifacts inside `submission/PC-000971/` are self-contained (zero `.tmp/` dependencies, total directory size ~0.85 MB):
- [visco_core.py](file://visco_core.py) — Spectral grids, laminar base flows, exact spin-weighted pipe Stokes/linear/nonlinear/Floquet operators (supporting $\kappa = 0$ and exact Neumann $\kappa > 0$).
- [channel_tw_floquet.py](file://channel_tw_floquet.py) — Half-channel 2D varicose travelling-wave solver and 3D spanwise Floquet operators (varicose & sinuous).
- [energy_budget.py](file://energy_budget.py) — Exact cylindrical and channel Frobenius perturbation conformation energy budgets & Stokes power checks.
- [run_part1_linear.py](file://run_part1_linear.py) $\to$ [part1_linear_results.json](file://part1_linear_results.json) (~199 s on 1 core).
- [run_part2_wnl.py](file://run_part2_wnl.py) $\to$ [part2_wnl_results.json](file://part2_wnl_results.json) (~121 s on 1 core).
- [run_part3_tw_floquet.py](file://run_part3_tw_floquet.py) $\to$ [part3_tw_floquet_results.json](file://part3_tw_floquet_results.json) + `tw_checkpoints_k0.npz` (~25 min on 3 cores).
- [run_part4_convergence_and_kappa.py](file://run_part4_convergence_and_kappa.py) $\to$ [part4_audit_results.json](file://part4_audit_results.json) (~29 min on 3 cores).

**Reproduction Commands:**
```bash
cd submission/PC-000971
# Fast Parts 1 & 2 exact linear + weakly nonlinear reproduction (~5.3 min on 1 core):
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 run_part1_linear.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 run_part2_wnl.py
# Full Parts 3 & 4 nonlinear TW continuation, kappa fragility & high-res convergence (~54 min on 3 cores):
OPENBLAS_NUM_THREADS=3 OMP_NUM_THREADS=1 python3 run_part3_tw_floquet.py
OPENBLAS_NUM_THREADS=3 OMP_NUM_THREADS=1 python3 run_part4_convergence_and_kappa.py
```

---

## 8. References

### Directly Opened Primary Papers
1. **Skene, C. S., Oishi, C. M., Burns, K. J., Linkmann, M., Vasil, G. M., & Morozov, A. (Nov 2026).** *Three-dimensional linear instability of pressure-driven viscoelastic flows at zero Reynolds number* (`arXiv:2611.14104`, full PDF read).
2. **Foggi Rota, G., Izbassarov, D., Tekriwal, M., & Rosti, M. E. (Sep 2026).** *Elastic turbulence in straight pipes and ducts* (`arXiv:2609.04617`, full PDF read).
3. **Kamil, M., & Hof, B. (Sep 2026).** *Purely elastic instability and turbulence in straight pipe flow* (`arXiv:2609.16492`, full PDF read).
4. **Lu, D., & Hof, B. (Feb 2026).** *Onset of elastic turbulence in straight pipes* (`arXiv:2602.23498`, full PDF read).
5. **Morozov, A., Lellep, M., Capocci, F., & Linkmann, M. (Sep 2025).** *Purely elastic turbulence in straight channels* (`arXiv:2509.03175`, full PDF read).
6. **Beneitez, M., Page, J., Dubief, Y., & Kerswell, R. R. (Aug 2024).** *Transition to purely elastic turbulence in 2D FENE-P channel flow via polymer diffusive instability* (`arXiv:2408.11508`, full PDF read).
7. **Lellep, M., Linkmann, M., & Morozov, A. (2024).** *Purely elastic turbulence in pressure-driven channel flows*, PNAS (`arXiv:2312.08091`, full PDF read).
8. **Morozov, A. (2022).** *Coherent structures in plane channel flow of dilute polymer solutions with vanishing inertia*, Phys. Rev. Lett. (`arXiv:2201.01274`, abstract read).

### Directly Inspected Open Code Repositories
- **Morozov et al. (`github.com/AlexanderMorozovUoE/3Dchannel_ET`, `code.py`):** Verified 3D channel DNS parameters (`sPTT eps=0.001`, explicit stress diffusivity `kappa=5e-5`, `beta=0.8`, `Wi=150`, `Re=0.01`).

### Classical Context (Referenced via Opened Papers Above)
- Standard viscoelastic constitutive equations (Oldroyd-B, sPTT, FENE-P, Giesekus) and prior 2D channel centre-mode/narwhal benchmarks (Khalid et al. 2021; Buza et al. 2022) cited within Skene et al. (`arXiv:2611.14104`) and Lellep et al. (`arXiv:2312.08091`).
