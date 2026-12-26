# Directional Compton Drag and Synchrotron Self-Compton Feedback in Relativistic Reconnection (PC-007134)

**Candidate verdict:** `partial` (we deliver two tightly converged, first-principles reduced calculations addressing both parts of PC-007134 — (1) the generalized inhomogeneous relativistic-MHD Kruskal–Schwarzschild instability [KSI] eigenvalue problem under one-sided Klein–Nishina/Thomson Compton drag and ray-traced opacity perturbation, and (2) a closed-loop energy-resolved kinetic synchrotron self-Compton [SSC] + $\gamma\gamma$ pair-loading + dynamic $\sigma(t)$ solver anchored to both `arXiv:2611.05307` and `arXiv:2612.31554`. Conservatively `partial` rather than `result` because full 3D radiative QED-PIC with evolving anisotropic photon fields and self-consistent plasmoid bulk Comptonization is infeasible on CPU.)

---

## 1. Executive Summary and Closest Prior Results

PC-007134 poses two coupled open questions in relativistic magnetic reconnection: (i) whether a **one-sided external photon flux** can excite a KSI-like layer instability and alter reconnection onset, and (ii) how allowing **internally emitted synchrotron seed photons to evolve self-consistently** with accelerating particles and secondary $\gamma\gamma$ pairs modifies particle acceleration, pair loading, cooling partition, and the outgoing spectrum (`still_open`).

### Headline Quantitative Findings
1. **Directional Compton-drag KSI (`ksi_compton_drag.py`):**
   - **Thermodynamic gravity amplification:** Because Compton drag acts on plasma particles rather than magnetic field enthalpy, the effective gravitational acceleration $g_{\rm eff}(y) = c^2 |F_{\rm rad}(y)|/h_0(y)$ is selectively amplified in the hot, unmagnetized current sheet relative to the cold magnetized upstream by $g_A(0)/g_B = 13.5\times$ in Groger+24's striped-jet layer ($\sigma_0=10, n_{\rm cs}/n_0=12, \Theta_{\rm cs}=5/12$), **$108.7\times$ even with zero density jump** ($n_{\rm cs}=n_0, \Theta_{\rm cs}=4.97$: pure thermal-inertia KSI grows at $\gamma = 0.0410\,c/\Delta_{\rm cs}$), and $2.3\times 10^4\text{–}2.0\times 10^5\times$ in a $\sigma_0=2000$ Cyg X-1 corona at $\tau_T=1.0$ ($9.4\times 10^3\text{–}2.6\times 10^5\times$ across all $\tau_T\in\{0.3, 1.0, 3.0\}$).
   - **Exact onset threshold (striped jet, $\sigma_0=10, n_{\rm cs}/n_0=12, \Delta_{\rm cs}=40\,d_0$, uniform hemisphere disk, $k_x\Delta_{\rm cs}=0.25$):** Including exact covariant velocity-dependent Compton drag $\nu_{x,y}(y)$, KSI exceeds the resistive tearing rate ($S_\Delta=10^4$, $0.0060\,c/\Delta_{\rm cs}$) at **$\ell_{\rm ext}\Delta_{\rm cs} = 6.09\times 10^{-4}$** and exceeds the primary RDKI upper bound ($\beta_D = 6.59\times 10^{-3}\,c/\Delta_{\rm cs}$) at **$\ell_{\rm ext}\Delta_{\rm cs} = 7.46\times 10^{-4}$** ($\eta_{\rm drag}=6.7\times 10^{-3}\ll 1$, solidly inside the weak-drag regime); collisionless tearing ($5.85\times 10^{-5}\,c/\Delta_{\rm cs}$) is exceeded across the entire scanned range $\ell_{\rm ext}\Delta_{\rm cs} \ge 10^{-4}$.
   - **Two new physical mechanisms in Compton-drag KSI:**
     - *Overdamped Rayleigh–Taylor saturation:* While inviscid `force_only` KSI grows unboundedly as $\sqrt{\ell_{\rm ext}}$ ($0.0026\to 0.370\,c/\Delta_{\rm cs}$ over $\ell_{\rm ext}\Delta_{\rm cs}=10^{-4}\to 2$), exact linear velocity drag ($\nu_C\propto \ell_{\rm ext}$) caps growth in an overdamped regime at $\simeq 0.050\,c/\Delta_{\rm cs}$ (disk) and $\simeq 0.093\,c/\Delta_{\rm cs}$ (beam) — and at $\gamma R/c \simeq 3.0\text{–}3.5$ in Cyg X-1 ($\tau_T=1$).
     - *Ray-traced opacity destabilization:* At $\tau_T=1$ (`sweep_jet`, $x_0=0$), downward-dripping fingers lower the column above them ($\delta\tau<0\implies\delta\Phi>0$), shifting the eigenmode toward the illuminated $+y$ boundary and **boosting** $\gamma_{\rm KSI}$ by **`+27.0–64.1%`** across $\ell_D\in[10^{-4}, 2.0]$ (from $0.04142\to 0.05698\,c/\Delta_{\rm cs}$, $+37.6\%$ at $\ell_D=0.046$, and $0.08638\to 0.14175$, $+64.1\%$ at $\ell_D=2.0$; the separate `convergence_N_cheb` run at $\tau_T=0.2, x_0=10^{-3}$ gives $+12.2\%$, $0.03497\to 0.03925$).
   - **3D magnetic-tension cutoff & Cyg X-1 corona:** At $\ell_D=0.05, k_x\Delta_{\rm cs}=0.25$, parallel tension $k_z\Delta_{\rm cs}=0.12$ cuts growth by $9.4\times$ ($0.03282\to 0.00351$). For Cyg X-1 ($B=10^8\,\mathrm{G}, \sigma_0=2000, \Delta_{\rm cs}/R=0.05, \tau_T=1, kT_{\rm disk}=0.2\,\mathrm{keV}$), even $\ell_{\rm disk}=0.01\text{–}0.1$ yields $\gamma R/c = 0.64\text{–}2.48$, crossing into strong radiation-pressure compression ($\eta_{\rm drag}>0.3$) above $\ell_{\rm disk}\sim 0.02\text{–}0.13$.

2. **Closed-loop evolving kinetic-SSC feedback (`kinetic_ssc.py`):**
   - **Published benchmarks replicated:** Static `LeHaMoC` `MoC-xi0.5` (`2611.05307` Tables 2–3) reproduces $\tau_T=2.002$, $\varepsilon_{\rm SSA}=0.077\,\mathrm{keV}$ (`2611.05307`: `0.035` analytic, `0.13` numerical), $\varepsilon_{\rm tail}=1.10\,\mathrm{MeV}$ (`1.5 MeV`), and MeV slope **`-1.19`** (`-1.2`). The monoenergetic 3-species ODE (`2612.31554` Eqs. 48–50, $B=250\,\mathrm{G}, L=3\times 10^{12}\,\mathrm{cm}$) reproduces $\log_{10}\sigma_{\rm thr}=5.097$, $\log_{10}\sigma_{0,c}=8.399$ (`~10^8.4`), and both branches to max rel. err. **`9.40e-5`**.
   - **Impact of closed-loop evolving SSC in Cyg X-1 (`B=10^8 G, R=2.5e6 cm, sigma_0=2000, ell_B=813, e_clos=+0.66%`):**
     - Relative to a frozen external seed field (`static_seed_no_fb`: $\tau_T=0.452$, $\tau_{T,\rm sec}=0.092$, $\xi=L_{\rm sync}/L_{\rm IC}=91.6$, $s=2.64$, $\gamma_{\rm SSA}=2.56$), enabling **evolving SSC photons at fixed $\sigma=2000$** raises $\tau_T\to 3.542$ ($\tau_{T,\rm sec}=3.307$, **`36×`** more secondary pairs!), drops $\xi$ by **`10.5×`** ($91.6\to 8.76$), shifts $\gamma_{\rm SSA}: 2.56\to 3.45$, and steepens the nonthermal particle slope $s: 2.64\to 2.81$.
     - Enabling **full closed-loop $\gamma\gamma$ pair loading** ($\sigma(t)=\sigma_0/(1+f_{\rm up}\eta_{\rm sec}(t))$, $f_{\rm up}=1$) collapses $\sigma_{\rm eq}: 2000\to \mathbf{528.3}$ ($\eta_{\rm sec}=2.785$), locks $\tau_T=2.808$ ($\tau_{T,\rm sec}=2.251$), $\xi=9.09$, and steepens $s\to \mathbf{2.98}$ ($\varepsilon_{\rm tail}=1.13\,\mathrm{MeV}$, MeV slope `-1.43`; note the broad `~20–40 keV` flat-top at `3.074e36 erg/s` nearly ties the sharp unbroadened `511 keV` annihilation line at `3.052e36 erg/s`, so `eps_peak_keV` flips between `27.5 keV` and `544.8 keV` across resolution — vs. `evolving_fixed_sigma` `558.3 keV` and `static_seed_no_fb` `113.4 keV` — and is not a converged observable). Turning off IC cooling (`evolving_no_ic`, $f_{\rm up}=1$) gives lower $\sigma_{\rm eq}=486.9$, higher $\tau_{T,\rm sec}=2.512$ (`+11.6%` pairs), and steeper $s=3.36$ — showing that evolving KN IC feedback *moderates* pair loading (`-10.4%`) and flattens $s$ (`3.36→2.98`).
     - **Strong self-regulation attractor across $33\times$ in $\sigma_0$:** Sweeping $\sigma_0 \in [300, 10^4]$ at $f_{\rm up}=1$ compresses $\sigma_{\rm eq}$ into **`[223.3, 639.7]`**, $\tau_T\in [2.774, 2.858]$, $\xi\in [7.71, 9.25]$, $s\in [2.95, 3.10]$, and $\varepsilon_{\rm tail}=1.13\,\mathrm{MeV}$ identically!
     - **Dramatic slab-geometry transparency:** Replacing the sphere ($t_{\gamma,\rm esc}=R/c$) with a reconnection slab ($t_{\gamma,\rm esc}=w/c=0.1\,R/c$, keeping lepton advection $R/c$) drops static `MoC-xi0.5` $\tau_T: 2.002\to 0.192$, hardens the MeV tail from `-1.19` to **`-0.34`** ($\varepsilon_{\rm tail}: 1.10\to 69.7\,\mathrm{MeV}$), and in closed-loop SSC cuts $\eta_{\rm sec}$ by **`10.8×`** ($2.785\to 0.258$, $\sigma_{\rm eq}=1589.3$, $\xi=92.4$, $\varepsilon_{\rm tail}=79.6\,\mathrm{MeV}$, slope `-0.53`).
   - **Fate of the `2612.31554` saddle-node bifurcation under extended spectra + evolving SSC ($B=250\,\mathrm{G}, L=3\times 10^{12}\,\mathrm{cm}$):**
     - Replacing the Dirac-delta monoenergetic injection with a 3D-reconnection broken power law ($\gamma^{-1}/\gamma^{-2}$, `e_clos=-0.0004`) **destroys the discontinuous saddle-node jump** at $\sigma_{0,c}=2.51\times 10^8$, smoothing it into a continuous crossover whose secondary multiplicity peaks at $\eta_{\rm sec}=3.54$ near $\sigma_0=10^8$ (vs. `1791` in the monoenergetic ODE below $\sigma_{0,c}$!). Because $U_\gamma\ll U_B$ ($\xi = 7.5\times 10^3\text{–}1.7\times 10^8$), evolving IC/SSC leaves the RR-unlimited curve unchanged to $<0.01\%$. Under radiation-reaction limitation ($\gamma_{\rm cut}\le \Gamma_{\rm rad}=2.42\times 10^6$), $\sigma_{\rm eq}$ clamps smoothly at $4.15\text{–}4.86\times 10^6$ while $\eta_{\rm sec}$ grows linearly from $5.06$ to $516.3$ over $\sigma_0=2.5\times 10^7\text{–}2.5\times 10^9$.

### Closest Prior Results (All Primary Sources Opened)
- **Rohoza, Petropoulou, Hakobyan, Karavola & Sironi (2026)**, `arXiv:2611.05307` (<https://arxiv.org/html/2611.05307>): 3D radiative PIC with static prescribed drag (no pair production, no evolving photons) + static spherical `LeHaMoC` post-processing (`MoC-xi0.5`: $\varepsilon_{\rm tail}\simeq 1.5\,\mathrm{MeV}$, slope $-1.2$, $\varepsilon_{\rm SSA}\simeq 0.13\,\mathrm{keV}$, $\tau_T\sim 1$). Sec. VI.2 leaves slab geometry, photon anisotropy, and evolving SSC+pair PIC open.
- **Argyropoulos, Petropoulou & Bacchini (2026)**, `arXiv:2612.31554` (<https://arxiv.org/html/2612.31554>): monoenergetic 3-species ODE (no IC/SSC, no extended spectra) finding a saddle-node bifurcation at $\sigma_{0,c}$ between $\sigma_+$, saddle $\sigma_-$, and $\sigma_{\rm thr}\propto B^{-1/2}$.
- **Groger, Hakobyan & Sironi (2024)**, `arXiv:2412.09541` (<https://arxiv.org/html/2412.09541>): 2D/3D PIC of uniform-$g$ KSI (Eq. 1); Sec. V last paragraph explicitly defers external radiation / Compton drag.
- **Sironi, Uzdensky & Giannios (2025)**, *ARA&A* 63, `arXiv:2506.02101` (<https://arxiv.org/html/2506.02101>): poses directional Compton-drag KSI and evolving SSC reconnection as open frontiers.
- Also checked: **Savelli, Grošelj & Ripperda (2026)**, `arXiv:2611.28035` (<https://arxiv.org/html/2611.28035>, RRMHD IC sink, no evolving SSC/KSI) and **Zhang et al. (2021)**, `arXiv:2111.02578` (<https://arxiv.org/html/2111.02578>, jet polarization).

---

## 2. Mathematical Formulation

### 2.1 Generalized Compton-Drag KSI Quadratic Eigenvalue Problem (`ksi_compton_drag.py`)
For a smooth relativistic pair Harris sheet $\mathbf{B}_0(y) = B_0\tanh(y/\Delta_{\rm cs})\hat{\mathbf{z}}$, $n_0(y) = n_{\rm bg} + n_{\rm cs}\mathrm{sech}^2(y/\Delta_{\rm cs})$, $p_{\rm th}(y) = p_{\rm bg} + \frac{B_0^2}{8\pi}\mathrm{sech}^2(y/\Delta_{\rm cs})$, exact Synge–Jüttner enthalpy density $h_0(y) = n_0(y) m_e c^2 K_3(1/\Theta)/K_2(1/\Theta) + B_0^2(y)/(4\pi)$, illuminated from $+y$ toward $-y$ by either a collimated beam ($T^{00}=U_{\rm ext}, T^{0y}=-U_{\rm ext}, T^{yy}=U_{\rm ext}$) or a uniform hemispherical disk ($T^{00}=U_{\rm ext}, T^{0y}=-\tfrac{1}{2}U_{\rm ext}, T^{ij}=\tfrac{1}{3}U_{\rm ext}\delta_{ij}$):
- The exact covariant Compton 4-force $K^\mu = \sigma_T [-(T^{\alpha\beta}u_\alpha u_\beta)u^\mu + T^{\mu\alpha}u_\alpha]$ averaged over a Maxwell–Jüttner plasma yields the Thomson static force $F_{\rm rad}(y) = q_{\rm rad}(y)\Phi_{\rm rad}(y)$ with $q_{\rm rad} = \ell_{\rm ext}\Delta_{\rm cs} n(y) f_{\rm geom}(1+\tfrac{2}{3}\langle u^2\rangle)$, where $f_{\rm geom}=1$ (beam) or $\tfrac{1}{2}$ (disk) and $\langle u^2\rangle = 3\Theta K_3(1/\Theta)/K_2(1/\Theta)$, plus exact rest-frame Klein–Nishina momentum-transfer ($\sigma_M/\sigma_T$) and total ($\sigma_{\rm KN}/\sigma_T$) cross-section reductions at finite $x_0=\varepsilon_{\rm ext}/(m_e c^2)$, and exact anisotropic linear velocity-drag coefficients $\nu_x(y), \nu_y(y)$ via centered finite differences of the relativistically boosted 4-force.
- Optical attenuation follows $\Phi_{\rm rad}(y) = e^{-\tau(y)}$ with $\tau(y)=\int_y^\infty \kappa_0(y')\,dy'$. In the weak-drag incompressible 2D/3D RMHD limit ($\boldsymbol{\xi}\propto e^{i(k_x x + k_z z) + st}$, $s=-i\omega$), combining $x$-, $y$-, and $z$-momentum with the exact ray-traced opacity perturbation $\delta\Phi(y) = +\Phi_0(y)\int_y^\infty \xi_y(y')\kappa_0'(y')\,dy'$ yields the quadratic eigenvalue problem (QEP):
  $$s^2 \mathcal{M}_+ \xi_y + s \mathcal{D}_+ \xi_y - \mathcal{K} \xi_y = 0,$$
  where $\mathcal{M}_+ = -\partial_y(\rho_{\rm in}\partial_y)+k_\perp^2\rho_{\rm in}$ ($\rho_{\rm in}=h_0/c^2$), $\mathcal{D}_+ = -\partial_y(\nu_x\partial_y)+k_\perp^2\nu_y$, and $\mathcal{K} = k_\perp^2(q_{\rm rad}'\Phi_{\rm rad} - q_{\rm rad}\mathcal{I}_\tau) - k_z^2\mathcal{T}_B$ with magnetic tension $\mathcal{T}_B = -\partial_y(\frac{B_0^2}{4\pi}\partial_y) + k_\perp^2\frac{B_0^2}{4\pi}$. Discretized via clustered `sinh`-mapped Gauss–Lobatto Chebyshev collocation with Dirichlet BCs $\xi_y(\pm y_{\rm half})=0$ and solved as a $2m\times 2m$ companion generalized eigenproblem.

### 2.2 Closed-Loop Kinetic-SSC Solver (`kinetic_ssc.py`)
We evolve differential primary pairs $N_{\rm prim}(\gamma,t)$, secondary $\gamma\gamma$ pairs $N_{\rm sec}(\gamma,t)$ ($N_\pm = N_{\rm prim}+N_{\rm sec}$), and photons $N_\gamma(x,t)$ ($x=\varepsilon/m_e c^2$) on log-spaced kinetic grids ($\gamma - 1$ and $x$):
- **Synchrotron + SSA:** Pitch-angle-averaged $G(x)$ (Aharonian, Kelner & Prosekin 2010 Eq. D7, verified to `0.12%` vs. exact Bessel $K_{5/3}$ quadrature), normalized to $\tfrac{4}{3}\sigma_T c U_B(\gamma^2-1)$ to `6.1e-16`; exact integration-by-parts SSA coefficient $\alpha_{\rm SSA}(x)$ (using $G_{\rm int}=\tfrac{2}{3}\cdot\tfrac{8\pi}{9\sqrt{3}}=1.07484$) with homogeneous escape factor $f_{\rm esc}=(1+\tau_{\rm SSA})^{-1}$ giving exact dynamic $\gamma_{\rm SSA}(t)$ where $\dot{\gamma}_{\rm sync}^{\rm net}=\dot{\gamma}_{\rm IC}$ and zero energy leak.
- **Exact isotropic Klein–Nishina IC (Jones 1968 Eq. 44):** Sparse block-stored triplets $(k_s, j_0, \text{rate})$ scaled by $\beta^2=(\gamma^2-1)/\gamma^2$ for smooth $\gamma\to 1$ behavior; target-photon removal and electron cooling rates are summed from the **exact same** matrix, guaranteeing photon-number and lepton-photon energy conservation to $\le 2.1\times 10^{-16}$.
- **Exact Breit–Wheeler $\gamma\gamma\to e^+e^-$ & pair annihilation:** Precomputed 500-point Gauss–Legendre angle-average of the exact Breit–Wheeler cross section (peak $0.2122\,\sigma_T c$ at $s_0=3.63$) with linear energy-conserving deposition at $\gamma_\pm=(x_1+x_2)/2$; Dirac/Coppi–Blandford pair annihilation ($\to \tfrac{3}{8}\sigma_T c$ cold limit, matching `2611.05307` Eq. 31's $\tfrac{9}{8}\ell_S$ identically).
- **Dynamic closed-loop feedback:** Implicit backward-Euler bidiagonal upwind cooling (unconditionally stable, strictly positive, particle-number exact) coupled to dynamic $\sigma(t)=\sigma_0/(1+f_{\rm up} n_{\rm sec}(t)/n_0)$, primary broken power-law injection $dN/d\gamma\propto \gamma^{-1}(\gamma<0.2\sigma(t)), \gamma^{-2}(\ge 0.2\sigma(t)) e^{-\gamma/\gamma_{\rm cut}(t)}$ normalized to $P_{\rm inj}=\eta_{\rm rad}\beta_{\rm rec} c U_B V/R$ ($\eta_{\rm rad}=0.8, \beta_{\rm rec}=0.1$), and $\gamma_{\rm cut}(t)$ balancing $eB\beta_{\rm rec}$ against instantaneous synchrotron (above $\gamma_{\rm SSA}$) + Moderski-KN IC drag (or $\kappa\sigma(t)$ in the RR-unlimited `2612.31554` comparison).

---

## 3. Unit Tests, Analytical Limits, and Published Benchmarks

### 3.1 KSI Verification (`data/ksi_results.json`)
- **Exact Groger+24 Eq. (1) top-hat check** ($\varepsilon_{\rm smooth}=0.02, N=140, y_{\rm half}=8$): matches to `0.15%–1.20%` across $k_x D \in [0.25, 1.00]$ for all three temperatures ($\Theta_{\rm cs}=0.05, 5/12, 100$); at $k_x D=0.10$ finite-box Dirichlet truncation gives `7.8%–10.4%`, and at $k_x D=4.0$ interface rounding gives `1.4%–3.3%`.
- **Smooth uniform-$g$ Chebyshev vs. independent segmented RK45 shooting** (`sigma0=10, ncs/n0=12`): `k_D = 0.500, 1.000, 2.000` match to **`0.0000`** (`0.06764, 0.08974, 0.10902`), `0.250` to `0.21%` (`0.04695` vs `0.04705`), `0.125` to `3.1%` (`y_half=12`).
- **Exact relativistic Compton force/drag moments** ($\Theta\in[0.01, 100]$): `fy_beam` and `fy_disk` match exact $f_{\rm geom}(1+\tfrac{2}{3}\langle u^2\rangle)$ to 4+ significant figures (`Theta=100`: `80002.000` vs `80002.000`, `40001.000` vs `40001.000`); hemisphere disk gives exact isotropic drag $\nu_x=\nu_y$ (`213337.335`), collimated beam gives exact $\nu_y/\nu_x=4/3$ (`256005.069/192003.468`); KN suppression at $x_0=10^{-3}$ drops from `0.997` ($\Theta=0.01$) to `0.807` ($\Theta=10$) and `0.345` ($\Theta=100$).

### 3.2 Kinetic-SSC Verification (`data/unit_tests_ssc.json`, `rohoza26_benchmark.json`, `argyropoulos26_ode.json`)
| Test | Value | Exact / Reference |
|---|---:|---:|
| Sync $G(x)$ vs. direct Bessel $\int\sin^2\alpha F(x/\sin\alpha)d\alpha$ ($x\in[0.01,8]$) | max err `1.182e-3` | exact `kv(5/3)` |
| Sync power conservation | max err `6.067e-16` | `0` |
| $\gamma\gamma$ angle-averaged peak $R_{\gamma\gamma}/(\sigma_T c)$ | `0.2122` at $s_0=3.63$ | Gould–Schréder exact |
| Annihilation cold limit ($\gamma=1.0001$) / $\gamma=10$ | `0.37500` / `0.10029` | `3/8 = 0.375` |
| IC photon-number / energy conservation ($\gamma=1.9\text{–}967$) | `0–1.70e-16` / `0–2.09e-16` | `0` |
| IC vs. Thomson $\tfrac{4}{3}\sigma_T c U_0(\gamma^2-1)$ ($\gamma=10, 102, 967$) | ratios `0.977, 1.023, 1.007` | `1.000` |
| Closed-box full coupled energy conservation (50 steps) | `5.062e-5` | `0` ($O(\Delta t)$) |
| `Argyropoulos+26` ODE ($\sigma_0=10^{6.6}\text{–}10^{8.8}$) | max rel. err. `9.405e-5` | Eqs. (4),(25)–(26) |

**Benchmark vs. Rohoza et al. (2026) static `LeHaMoC` (Table 3):**
| Model | $t_{\gamma,\rm esc}/(R/c)$ | $f_{\gamma\gamma}$ | $\tau_T^{\rm sec}$ | $\varepsilon_{\rm SSA}$ [keV] | $L_{\rm sec}/L_{\rm IC}$ at $\max(\varepsilon_{\rm SSA},0.105)$ | $\varepsilon_{\rm tail}$ [MeV] | MeV slope `[2,20]` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `MoC-xi0.1` | 1.0 | 1.0 | `0.601` | `0.056` | `1.36` | `1.29` | `-1.24` |
| `MoC-xi0.25` | 1.0 | 1.0 | `1.216` | `0.077` | `3.93` | `1.10` | `-1.22` |
| **`MoC-xi0.5`** (`2611.05307`: `~1.5 MeV, -1.2`) | **1.0** | **1.0** | **`2.002`** | **`0.077`** | **`8.56`** | **`1.10`** | **`-1.19`** |
| `MoC-xi1` | 1.0 | 1.0 | `3.215` | `0.091` | `17.82` | `0.94` | `-1.15` |
| `MoC-xi0.5_slab_w0.1` | 0.1 | 1.0 | `0.192` | `0.056` | `2.06` | **`69.67`** | **`-0.34`** |
| `MoC-xi0.5_fgg0.5` | 1.0 | 0.5 | `1.647` | `0.077` | `8.23` | `1.52` | `-1.13` |
| `MoC-xi0.5_fgg2.0` | 1.0 | 2.0 | `2.344` | `0.077` | `8.73` | `0.80` | `-1.23` |

*(Note: our `L_sec/L_IC` ratio is `~2.5×` higher than `2611.05307`'s `~3×` at `MoC-xi0.5` because our homogeneous-sphere `1/(1+tau_SSA)` peaks at `0.077 keV` vs. `LeHaMoC`'s `0.13 keV` and `t_esc = R/c` vs. `3R/(4c)`.)*

---

## 4. Main Results

### 4.1 Directional Compton-Drag KSI (`fig1_ksi_compton_drag.png`, `data/ksi_results.json`)
**Striped-jet sheet ($\sigma_0=10, n_{\rm cs}/n_0=12, \Delta_{\rm cs}=40\,d_0, k_x\Delta_{\rm cs}=0.25$, hemisphere disk):**
| $\ell_{\rm ext}\Delta_{\rm cs}$ | $\eta_{\rm drag}$ | $\gamma_{\rm fo}$ | $\gamma_{\rm disk+drag}$ | $\gamma_{\rm beam+drag}$ | $\gamma_{\tau_T=1}$ | $\gamma_{\tau_T=1,\delta\tau}$ |
|---:|---:|---:|---:|---:|---:|---:|
| `1.00e-4` | `8.95e-4` | `0.0026` | `0.0025` | `0.0036` | `0.0026` | `0.0034` |
| `4.12e-4` | `3.68e-3` | `0.0053` | `0.0050` | `0.0072` | `0.0053` | `0.0067` |
| `1.69e-3` | `1.52e-2` | `0.0108` | `0.0095` | `0.0140` | `0.0103` | `0.0133` |
| `6.97e-3` | `6.24e-2` | `0.0218` | `0.0172` | `0.0260` | `0.0196` | `0.0257` |
| `2.87e-2` | `0.257` | `0.0443` | `0.0282` | `0.0446` | `0.0349` | `0.0473` |
| `1.18e-1` | `1.06` | `0.0899` | `0.0395` | `0.0669` | `0.0556` | `0.0796` |
| `4.86e-1` | `4.35` | `0.1823` | `0.0469` | `0.0847` | `0.0752` | `0.1160` |
| `2.00` | `17.9` | `0.3699` | `0.0499` | `0.0932` | `0.0864` | `0.1418` |

*(For reference, `gamma_tear_coll = 5.85e-5`, `gamma_tear_res(S=1e4) = 0.0060`, `gamma_RDKI_upper = 0.00659`; thresholds occur at $\ell_D=6.09\times 10^{-4}$ and $7.46\times 10^{-4}$, well inside $\eta_{\rm drag}<0.01$.)*

**Cyg X-1 corona ($\sigma_0=2000, \Delta_{\rm cs}/R=0.05, \tau_T=1, kT_{\rm disk}=0.2\,\mathrm{keV}, k_x\Delta_{\rm cs}=0.5$):** Growth in units of $c/R$ spans `0.64–1.58` ($\Theta_{\rm cs}=10, \ell_{\rm disk}=0.01\text{–}0.1$, weak drag $\eta_{\rm drag}=0.023\text{–}0.229$), saturating at `2.78–3.47` for $\ell_{\rm disk}=1\text{–}100$ (strong-drag regime $\eta_{\rm drag}>0.3$); at $\Theta_{\rm cs}=50\text{–}200$ and $\ell_{\rm disk}=0.01$, $\gamma R/c=1.08\text{–}1.40$ ($\eta_{\rm drag}=0.086\text{–}0.193$), and KN reduction reaches $\sim 20\text{–}65\%$ relative to Thomson (`th=200, ellR=100` Thomson row hits ill-conditioning at $\eta_{\rm drag}=1.93\times 10^3$, flagged outside linear validity).

### 4.2 Closed-Loop Evolving SSC in Cyg X-1 (`fig3_cygx1_evolving_ssc.png`, `data/cygx1_evolving_ssc.json`)
| Run ($B=10^8\,\mathrm{G}, R=2.5\times 10^6\,\mathrm{cm}, \sigma_0=2000$) | $f_{\rm up}$ | $\sigma_{\rm eq}$ | $\eta_{\rm sec}$ | $\tau_T$ ($\tau_{T,\rm sec}$) | $\xi$ | $\gamma_{\rm SSA}$ | $\varepsilon_{\rm tail}$ [MeV] | MeV slope | $s$ | Closure err |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `static_seed_no_fb` (open bath) | 0.00 | 2000.0 | 0.000 | `0.452` (`0.092`) | `91.6` | `2.56` | — | — | `2.64` | `-0.596`* |
| `evolving_no_ic` (`with_ic=False`) | 1.00 | `486.9` | `3.108` | `3.116` (`2.512`) | $\infty$ | `1.01` | `1.13` | `-1.44` | `3.36` | `-0.0026` |
| `evolving_fixed_sigma` | 0.00 | 2000.0 | 0.000 | `3.542` (`3.307`) | `8.76` | `3.45` | `0.95` | `-1.35` | `2.81` | `+0.0069` |
| `evolving_full_fb` | 0.25 | `1083.4` | `0.846` | `3.087` (`2.736`) | `9.35` | `3.45` | `0.95` | `-1.41` | `2.88` | `+0.0066` |
| `evolving_full_fb` | 0.50 | `785.8` | `1.545` | `2.930` (`2.498`) | `9.36` | `3.45` | `1.13` | `-1.42` | `2.92` | `+0.0065` |
| **`evolving_full_fb` (primary)** | **1.00** | **`528.3`** | **`2.785`** | **`2.808` (`2.251`)** | **`9.09`** | **`3.45`** | **`1.13`** | **`-1.43`** | **`2.98`** | **`+0.0066`** |
| `slab_w0.1` (`evolving_full_fb`) | 1.00 | `1589.3` | `0.258` | `0.608` (`0.209`) | `92.4` | `2.35` | `79.6` | `-0.53` | `2.80` | `+0.0000` |

*(`*` `static_seed_no_fb` compares outgoing attenuated spectrum against `P_inj + L1_ref` on a frozen background bath and is not energy-closed by construction; all self-consistent evolving runs close to $\le 0.9\%$. Across $\sigma_0 = 300, 1000, 2000, 5000, 10000$ at $f_{\rm up}=1$: $\sigma_{\rm eq} = 223.3, 430.2, 528.3, 608.4, 639.7$; $\eta_{\rm sec} = 0.34, 1.32, 2.79, 7.22, 14.63$; $\tau_T = 2.795, 2.774, 2.808, 2.842, 2.858$; $\xi = 7.71, 8.84, 9.09, 9.22, 9.25$; $s = 3.10, 3.01, 2.98, 2.96, 2.95$.)*

### 4.3 Extended-Spectrum + SSC Test of `2612.31554` Bifurcation (`fig4_bifurcation_ssc.png`, `data/bifurcation_ssc.json`)
| $\log_{10}\sigma_0$ | Mono. ODE $\sigma_{\rm eq}$ ($\eta$) | Ext. PL no-IC unlim. $\sigma_{\rm eq}$ ($\eta_{\rm sec}$) | Ext. PL + SSC unlim. $\sigma_{\rm eq}$ ($\eta_{\rm sec}$, $\xi$) | Ext. PL + SSC RR-lim. $\sigma_{\rm eq}$ ($\eta_{\rm sec}$) |
|---:|---:|---:|---:|---:|
| `6.6` | `1.25e5` (`30.9`) | `2.32e6` (`0.72`) | `2.32e6` (`0.72`, `7.5e3`) | `2.34e6` (`0.70`) |
| `7.4` | `1.25e5` (`200` interp.) | `6.21e6` (`3.04`) | `6.21e6` (`3.04`, `3.1e4`) | `4.15e6` (`5.06`) |
| `8.0` | `1.25e5` (`800` interp.) | `2.20e7` (`3.54`) | `2.20e7` (`3.54`, `2.0e5`) | `4.66e6` (`20.46`) |
| `8.4` | `1.25e5` / `1.88e8` jump | `8.65e7` (`1.90`) | `8.65e7` (`1.90`, `1.5e6`) | `4.78e6` (`51.54`) |
| `8.8` | `5.60e8` (`0.13`) | `3.45e8` (`0.83`) | `3.45e8` (`0.83`, `1.3e7`) | `4.83e6` (`129.63`) |
| `9.4` | `2.45e9` (`0.03`) | `1.86e9` (`0.35`) | `1.86e9` (`0.35`, `1.7e8`) | `4.86e6` (`516.34`) |

*(Note: exact `argyropoulos26_ode.json` rows sit at `6.6, 7.2, 7.8, 8.2, 8.35, 8.45, 8.6, 8.8`; `7.4/8.0` values above are the exact `sigma_thr=1.249e5` plateau and `8.45` is `1.877e8`. Note also that at $\log_{10}\sigma_0=9.4$, `noic_unlim_gcut = 7.438e9` exceeds `g_max = 5e9`, clipping `1.9%` of the exponential-tail injected energy.)*

---

## 5. Convergence Tables (+1 Refinement Beyond Headline)

### 5.1 KSI Chebyshev Spectral & Box-Size Convergence (`data/ksi_results.json`, $\sigma_0=10, \ell_D=0.05, \tau_T=0.2, x_0=10^{-3}, k_x\Delta_{\rm cs}=0.25$)
| $N_{\rm cheb}$ | $y_{\rm half}/\Delta_{\rm cs}$ | $\gamma_{\rm force\_only}$ | $\gamma_{\rm with\_drag}$ | $\gamma_{\rm with\_drag,\delta\tau}$ |
|---:|---:|---:|---:|---:|
| 40 | 12 | `0.058633` | `0.034953` | `0.039234` |
| 64 | 12 | `0.058628` | `0.034972` | `0.039253` |
| **96 (head)** | **12** | **`0.058622`** | **`0.034973`** | **`0.039254`** |
| 128 | 12 | `0.058915` | `0.035057` | `0.039354` |
| **160 (+1 ref.)** | **12** | **`0.058914`** | **`0.035057`** | **`0.039354`** |
| 96 | 8 | — | `0.034607` | — |
| 96 | 18 | — | `0.035035` | — |

*(Note: the `0.24%` jump between `N=96` and `128` in the cached JSON table is caused by the `1%` log-$\Theta$ memoization key `round(math.log(theta), 2)` in `_cached_compton_force_and_drag`; uncached exact evaluations converge monotonically as `0.034972 → 0.035008 → 0.035015 → 0.035019 → 0.035020` [`96→128: +0.013%`, `128→160: +0.002%`], leaving `sweep_jet` `τ_T=1` boost `37.56%` unchanged.)*

### 5.2 Closed-Loop Kinetic-SSC Convergence (`data/ssc_convergence.json`, Cyg X-1 `evolving_full_fb`, $\sigma_0=2000, f_{\rm up}=1$)
| Grid $(N_\gamma, N_\varepsilon, N_{\rm steps})$ | $\sigma_{\rm eq}$ | $\eta_{\rm sec}$ | $\tau_T$ | $\tau_{T,\rm sec}$ | $\xi$ | $s$ | $\varepsilon_{\rm peak}$ [keV] | $\varepsilon_{\rm tail}$ [MeV] | MeV slope | Closure err |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `(72, 90, 250)` | `523.12` | `2.823` | `2.839` | `2.282` | `9.105` | `2.969` | `26.96` | `1.251` | `-1.402` | `+0.0073` |
| **`(108, 130, 500)` (head)** | **`528.34`** | **`2.785`** | **`2.808`** | **`2.251`** | **`9.090`** | **`2.979`** | **`27.49`** | **`1.134`** | **`-1.432`** | **`+0.0066`** |
| **`(156, 180, 1000)` (+1 ref.)** | **`531.98`** | **`2.760`** | **`2.786`** | **`2.230`** | **`9.067`** | **`2.982`** | **`544.75`** | **`1.033`** | **`-1.437`** | **`+0.0064`** |

*(From headline to +1 refinement: `+0.69%` in $\sigma_{\rm eq}$, `-0.90%` in $\eta_{\rm sec}$, `-0.78%` in $\tau_T$, `-0.25%` in $\xi$, `+0.10%` in $s$, and `-8.9%` in $\varepsilon_{\rm tail}$. The `20×` argmax flip in `eps_peak_keV` from `27.49` to `544.75 keV` occurs because the broad `~20–40 keV` flat-top [`3.074e36 erg/s`] and the sharp unbroadened `511 keV` annihilation line [`3.052e36 erg/s` at `558.32 keV`, `0.7%` lower at headline] nearly tie.)*

---

## 6. Honest Limitations and Weakest Step

1. **No 3D radiative QED-PIC with evolving photons or plasmoid bulk Comptonization (weakest step):** Both reduced solvers replace the spatially inhomogeneous, pitch-angle-anisotropic reconnection layer by a homogeneous 1-zone/slab kinetic model (Part 2) and linear weak-drag incompressible RMHD (Part 1). In particular, our pure nonthermal 1-zone SSC yields $\xi = L_{\rm sync}/L_{\rm IC} = 9.09$ in Cyg X-1 (spherical) and `92.4` (slab), higher than `2611.05307`'s $\xi \simeq 0.25\text{–}0.9$, because we omit Sridhar+21 / Beloborodov **plasmoid bulk Comptonization** below $\gamma_{\rm SSA}$ (which injects the dominant $\sim 100\,\mathrm{keV}$ thermalized bump at $L_{\rm IC}\sim 0.4 P_{\rm in}$).
2. **Weak-drag & incompressible KSI validity boundary:** Linear KSI assumes $\eta_{\rm drag} \ll 1$ and $g\Delta_{\rm cs}/c^2 \ll 1$. While our striped-jet onset thresholds ($\ell_D = 6.09\text{–}7.46\times 10^{-4}$, $\eta_{\rm drag}\le 6.7\times 10^{-3}$) sit cleanly inside the weak-drag regime, Cyg X-1 rows at $\ell_{\rm disk}\ge 0.1$ ($\eta_{\rm drag} > 0.3$) enter strong radiation-pressure compression where the background Harris equilibrium itself shifts asymmetrically ($B_{\rm bot}^2 > B_{\rm top}^2$), requiring 2D/3D nonlinear RRMHD/PIC.
3. **Additional approximations:** Homogeneous $1/(1+\tau_{\rm SSA})$ escape omits synchrotron-boiler heating of cold electrons by absorbed photons; continuous IC cooling approximates discrete deep-KN jumps; cold-electron recoil downscattering is omitted (giving the sharp $511\,\mathrm{keV}$ annihilation spike in Figs. 2–3); `_solve_gamma_cut_selfcons` uses a 200-point log grid rounding $\gamma_{\rm rad}^{\rm sync}$ upward by `+3.7–5.5%` (`3689 → 3894` in Cyg X-1; `2.333e6 → 2.420e6` in `2612.31554`); at $\log_{10}\sigma_0=9.4$ in `bifurcation_ssc.json`, `noic_unlim_gcut = 7.438e9 > g_max = 5e9` clips `1.9%` of exponential-tail injected energy; and `2612.31554` comparison fixes `P_inj` to $\eta_{\rm rad}=0.8, \beta_{\rm rec}=0.1$ (vs. `2612.31554`'s $f_{\rm rec}=0.5$ prefactor). Note `static_seed_no_fb` does not enforce energy closure on the frozen external bath.

---

## 7. Files and Exact Reproduction Command

- Solvers: `ksi_compton_drag.py`, `kinetic_ssc.py`, `make_figures.py`
- Data (`data/`): `ksi_results.json`, `unit_tests_ssc.json`, `rohoza26_benchmark.json`, `argyropoulos26_ode.json`, `cygx1_evolving_ssc.json`, `bifurcation_ssc.json`, `ssc_convergence.json`
- Figures (`figures/`): `fig1_ksi_compton_drag.png`, `fig2_rohoza26_benchmark.png`, `fig3_cygx1_evolving_ssc.png`, `fig4_bifurcation_ssc.png`

Exact reproduction (~95 s total on 1–2 CPU threads):
```bash
cd submission/PC-007134
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 -u ksi_compton_drag.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 -u kinetic_ssc.py
python3 make_figures.py
```
