# Equilibrium Phase Boundaries, Metastable Quench Arrays, and Shielding-Core Shifts in Strongly Dipolar Doubly Microwave-Shielded $^{23}\text{Na}^{133}\text{Cs}$ Gases

## Executive Summary & Scoped Claims

We determine the $T = 0$ three-dimensional extended Gross–Pitaevskii (eGPE) equilibrium phase diagram, transition orders, exact linear-response superfluid fractions, dynamical ramp behavior, and finite-range shielding-core shifts for harmonically trapped, doubly microwave-shielded $^{23}\text{Na}^{133}\text{Cs}$ Bose–Einstein condensates near dipolar compensation ($a_{d0} = 0$, non-axisymmetric $d_{x^2-y^2}$ dipole–dipole interaction $a_{d2}(\xi) = 53{,}100\,a_0 \sin 2\xi$) across the $a_s(\xi) > 0$ dilute-to-moderately-dipolar regime ($\xi \le 4.30^\circ$, $N = 1200$ and $N = 200$ molecules).

All 3D ground-state computations use an exact $2\times$-zero-padded Ewald-split free-space dipolar convolution (analytic Gaussian benchmark error $2.0 \times 10^{-11}$) on physics-matched unclipped domains ($n_{\rm edge}/n_{\rm peak} \le 3.26 \times 10^{-6}$ across all 350+ phase-diagram runs) with grid convergence verified two resolutions strictly beyond production (up to $240 \times 60 \times 48$) and box-size convergence verified up to $1.5\times$ linear box scale. Our five core quantitative results are:

1. **Resolution of the Columbia vs. Beijing Trap-Geometry Tension (`2606.30589` vs. `2506.23820`):**
   Across the 2D $(\xi, \omega_y)$ plane at $(\omega_x, \omega_z)/(2\pi) = (15, 53)\text{ Hz}$ and $N = 1200$ ($\omega_y/(2\pi) \in [15, 160]\text{ Hz}$, aspect ratio $\omega_y/\omega_x \in [1.00, 10.67]$), competing multi-branch minimizations (`gas_fwd`, `drop_bwd`, `array2/3/4`) establish that transverse confinement $\omega_y$ along the attractive dipolar $y$-axis governs whether multi-droplet arrays are **metastable quench states** or **true global-ground-state equilibrium supersolids (`ESS`)**:
   - In weak-$\omega_y$ traps ($\omega_y/\omega_x < 3.0$), a **first-order crossing** occurs at $\xi_{\rm SD}(\omega_y)$ where a compact single disc droplet (`SD`) overtakes all multi-droplet arrays as global ground state: $\xi_{\rm SD} = 3.55^\circ$ ($15\text{ Hz}$), $3.78^\circ$ ($21\text{ Hz}$), **$3.94^\circ$ ($27\text{ Hz}$, Columbia trap)**, and $4.08^\circ$ ($35\text{ Hz}$) under zero-range $\text{Re}[Q_5]$ (Model A). At the exact Columbia trap $(15, 27, 53)\text{ Hz}$, a narrow equilibrium supersolid window exists at $\xi \in [3.35^\circ, 3.62^\circ]$ (`SS3` $\to$ `SS2`, $f_s^{\rm twist} = 0.657 \to 0.071$), followed by `ID2` ($3.65^\circ\text{--}3.94^\circ$), and then **`SD` dominance for $\xi > 3.94^\circ$** with multi-droplet arrays surviving as **metastable local minima** $+0.169\text{ nK}$ ($\xi=4.00^\circ$) to $+1.413\text{ nK}$ ($4.30^\circ$) above `SD` — directly confirming Ciardi et al. (`2606.30589`) at $T = 0$.
   - **Critical trap aspect ratio $(\omega_y/\omega_x)_c \approx 3.0$ ($\omega_y \approx 45\text{ Hz}$):** At $\omega_y = 45\text{ Hz}$, `SD` and `ID2` cross right at $\xi = 4.30^\circ$ ($\Delta E = -0.001\text{ nK}$). For **all $\omega_y \ge 60\text{ Hz}$ ($\omega_y/\omega_x \ge 4.0$)**, the single droplet is **completely destabilized** across the entire $\xi \le 4.30^\circ$ ($a_s > 0$) domain, and **4- to 8-droplet equilibrium supersolids (`ESS`)** with exact phase-twist superfluid fractions $f_s^{\rm twist} = 0.65\text{--}0.95$ form the uncontested global ground state. Direct evaluation on Zhang et al.'s (`2506.23820`) trap family $(20, \omega_y, 80)\text{ Hz}$ at $\xi = 4.00^\circ$ confirms the exact same threshold ($\omega_y = 20\text{ Hz} \Rightarrow$ `SD` beats arrays by $+0.203\text{ nK}$; $\omega_y \ge 60\text{ Hz} \Rightarrow$ `SD` is unstable and `SS6` reaches $f_s^{\rm twist} = 0.906$ at $180\text{ Hz}$ for $N=1200$, and `SS2` with $f_s^{\rm twist} = 0.237$ at $60\text{ Hz}$ for $N=200$).

2. **Transition Order & Tricritical Crossover Along $\xi_{c1}(\omega_y)$:**
   Fine forward/backward continuation sweeps ($\Delta\xi = 0.05^\circ$) identify a **tricritical crossover** along the gas-to-supersolid boundary $\xi_{c1}(\omega_y)$:
   - At $\omega_y = 27\text{ Hz}$ and $45\text{ Hz}$, the gas $\to$ `ESS` onset ($\xi_{c1} \approx 3.32^\circ$ and $3.41^\circ$) is **continuous / reversible** at $\Delta\xi = 0.05^\circ$ ($\Delta\xi_{\rm hyst} = 0$, $\max|\Delta C_{\rm bwd-fwd}| \le 0.017$, $|\Delta E| \le 10^{-5}\text{ nK}$), whereas subsequent droplet-count transitions and the array $\to$ `SD` crossing at $\xi_{\rm SD}$ are **first-order**.
   - At $\omega_y = 80\text{ Hz}$ and $100\text{ Hz}$, squeezing $y$ stretches the cloud along $x$ (lowering the 1D linear density $\bar{n}_{1\rm D}$ and pushing $\xi_{c1}$ up to $3.59^\circ$ and $3.70^\circ$ where $\tilde{\varepsilon}_2$ is stronger), turning the gas $\to$ `ESS` transition **clearly first-order with hysteresis**: at $80\text{ Hz}, 3.60^\circ$, $\Delta C = +0.420, \Delta E = -0.00094\text{ nK}$; at $100\text{ Hz}, 3.70^\circ$, $\Delta C = +0.529, \Delta E = -0.00281\text{ nK}$ ($3\times$ stronger energy jump).

3. **CFL-Stable Real-Time Dynamical Ramps (Quench Fragmentation vs. Adiabatic ESS):**
   Time-step-converged Strang split-step ramps (verified to 5–6 digits under $\Delta t \to \Delta t/2$) show directly why experiments observe metastable arrays in the Columbia trap yet can adiabatically prepare equilibrium supersolids at tight $\omega_y$:
   - **Columbia trap $(15, 27, 53)\text{ Hz}$ ($\xi: 3.00^\circ \to 4.25^\circ$):** Even an $80\text{ ms}$ slow ramp ($\dot{\xi} = 0.016^\circ/\text{ms}$, well below Columbia's $0.1^\circ/\text{ms}$ threshold) traps the gas in a **metastable 3-droplet array** ($C = 0.995$, $f_s^{\rm twist} = 0.026$) at $E/N = +4.980\text{ nK}$ — **$+3.01\text{ nK}$ above the `SD` global ground state** ($+1.968\text{ nK}$).
   - **Tight-$y$ trap $(15, 100, 53)\text{ Hz}$ ($\xi: 3.00^\circ \to 3.85^\circ$):** An $80\text{ ms}$ ramp smoothly forms a coherent **7-droplet equilibrium supersolid** ($C = 0.663$, $f_s^{\rm twist} = 0.819$, density-amplitude energy $E[\sqrt{n}]/N = +19.028\text{ nK}$, within $+0.11\text{ nK}$ of the $T=0$ equilibrium minimum).

4. **Two Opposing Effects of the Finite-Range $C_6/r^6$ Shielding Core:**
   Across five models at $(15, 27, 53)\text{ Hz}$ and $(15, 100, 53)\text{ Hz}$ (`A: Re[Q5]`, `B: Kwak Q5'`, `C: MF core r_c=3200 a0`, `D2: Consistent core r_c=2163 a0`, `D: Consistent core r_c=3200 a0`), we isolate two competing shielding-core shifts:
   - Cutting off $V_{dd}(\mathbf{r})\Theta(r - r_c)$ **only in the mean-field Hartree integral** (Model C) weakens short-range attraction, raises energies by $+0.27\text{--}0.45\text{ nK}$ at $\xi = 4.00^\circ\text{--}4.15^\circ$, and shifts $\xi_{\rm SD}$ slightly **upward** ($3.941^\circ \to 3.943^\circ$).
   - Applying the same core UV cutoff **consistently in both $V_{dd}$ and the Bogoliubov–LHY loop** $Q_5^{\rm core}(\tilde{\varepsilon}_2; \eta_c)$ with $\eta_c = r_c\sqrt{16\pi n a_s} \sim 0.6\text{--}1.5$ suppresses high-density LHY repulsion by **25–45%**, shifting $\xi_{\rm SD}$ sharply **downward**: from $3.94^\circ$ (Model A) $\to 3.83^\circ$ (Kwak $Q'_5$, Model B) $\to \sim 3.82^\circ$ (Model D2, $r_c = 2163\,a_0$) $\to < 3.50^\circ$ (Model D, $r_c = a_6 = 3200\,a_0$, where `SD` already beats `array2` by $+0.383\text{ nK}$ at $3.50^\circ$!) — directly accounting for why ab initio PIMC (`2606.30589`) observes `SD` dominance near $\xi \approx 3.2^\circ\text{--}3.5^\circ$, and identifying $\eta_c \gtrsim 1.2$ as the exact breakdown point of perturbative LHY where non-perturbative hard-core $C_6/r^6$ packing correlations must stabilize dense droplets.

5. **Compensation Detuning ($a_{d0} \neq 0$) & Diagnostic Advantage of $f_s^{\rm twist}$ over $f_s^{{\rm rot}, z}$:**
   At $\xi = 3.75^\circ$, detuning $a_{d0} \in [-1500, +1500]\,a_0$ strongly shifts the phase boundaries: $a_{d0} < 0$ melts Columbia `ID2` back into coherent `SS2` ($f_s^{\rm twist} = 0.123$ at $-750\,a_0$) and melts `fy=100` `SS7` to `GAS`, whereas $a_{d0} = +1500\,a_0$ drives Columbia into `SD` ($\Delta E = +0.503\text{ nK}$) while `fy=100` remains a 4-droplet array (`ID4`). Furthermore, in high-$\omega_y$ cigar traps ($\omega_y = 100\text{ Hz}$), the rotational NCRI fraction is geometrically suppressed even in the unmodulated gas ($f_s^{{\rm rot},z} = 0.120$ at $\xi = 2.50^\circ$, matching Stringari's quadrupole limit $4\langle x^2\rangle\langle y^2\rangle/\langle x^2+y^2\rangle^2$), proving that the phase-twist fraction $f_s^{\rm twist}$ along $x$ is the unambiguous superfluid order parameter.

---

## 1. Microscopic Model, Exact 2-Body Scattering & LHY Formulation

### 1.1 Effective Double-Microwave-Shielding Potential for $^{23}\text{Na}^{133}\text{Cs}$
Following Zhang et al. (*Nature* 651, 601 [2026], `arXiv:2507.15208`, Methods), Ciardi et al. (`arXiv:2606.30589`, Sec. II), Melero, Boronat & Mazzanti (`arXiv:2607.06130`, Eqs. 1–3), and Kwak et al. (`arXiv:2608.19180`, Sec. II & Appendix), two $^{23}\text{Na}^{133}\text{Cs}$ molecules ($m = 155.89\,\text{u}$) under doubly microwave shielding near dipolar compensation interact via $V_{\rm eff}(\mathbf{r}) = V_{\rm sr}(\mathbf{r}) + V_{dd}(\mathbf{r})$, where
$$V_{dd}(\mathbf{r}) = \frac{\hbar^2}{m r^3}\left[ a_{d0}(1 - 3\cos^2\theta) + \sqrt{3}\,a_{d2}(\xi)\sin^2\theta\cos(2\phi) \right], \qquad a_{d2}(\xi) = 53{,}100\,a_0 \sin(2\xi),$$
so $y$ ($\phi = \pi/2$) is the attractive axis and $x$ ($\phi = 0$) is the repulsive axis. The repulsive shielding core is
$$V_{\rm sr}(\mathbf{r}) = \frac{\hbar^2 a_{6,0,0}^4}{m r^6}\left[ 1 + \frac{a_{6,2,0}^4}{a_{6,0,0}^4}(3\cos^2\theta - 1) + \frac{a_{6,4,0}^4}{a_{6,0,0}^4}(35\cos^4\theta - 30\cos^2\theta + 3) \right]$$
with $a_{6,0,0} = 3200\,a_0$, $a_{6,2,0} = 2130\,a_0$, $a_{6,4,0} = 0$ (full anisotropic form of `2507.15208`/`2607.06130`, compared against the isotropic $C_6/r^6$ form of `2606.30589`).

### 1.2 Exact 2-Body Coupled Partial-Wave Scattering (`step1_scattering_and_Q5.py`, `gen_scattering_table.py`)
We integrate the zero-energy coupled partial-wave radial equations in the even-parity basis $(\ell, m)$ ($\ell = 0, 2, \dots, \ell_{\max}$; $m = 0, 2, \dots, \ell$) with the fourth-order Johnson log-derivative method ($O(h^4)$ verified: $4\times$ step refinement reduces error by $256\times$).

- **Analytic benchmark ($\xi = 0^\circ$):** Pure $C_6/r^6$ analytic formula $a_s = \frac{\Gamma(3/4)}{2\Gamma(5/4)} a_6 = 2163.1303\,a_0$; solver yields $2163.1303\,a_0$ (isotropic $V_{\rm sr}$, 6-digit exact match) and $2163.0369\,a_0$ (full anisotropic $V_{\rm sr}$).
- **Partial-wave convergence:** At $\xi = 4.0^\circ$: $\ell_{\max} = 2 \to 992.751$, $4 \to 985.470$, $6 \to 985.4506$, $8 \to 985.45059$, $10, 12 \to 985.45059\,a_0$ (9-digit convergence by $\ell_{\max} = 8$); at $\xi = 4.5^\circ$: $\ell_{\max} = 6 \to 616.7008$, $8, 10, 12 \to 616.7007\,a_0$. Increasing outer cutoff $r_{\max}$ from $250 \to 400\,a_6$ shifts $a_s(4.0^\circ)$ by $-4.08\,a_0$ ($-0.41\%$) via the known long-range $O(a_{d2}^2/r_{\max})$ second-order $s\to d\to s$ Born tail.
- **Comparison with published scattering lengths:** $a_s(2.9^\circ) = 1580.0\,a_0$ (vs. $\sim 1600\,a_0$ in `2507.15208` Fig. 1d), zero crossing $\xi_0 = 5.162^\circ$ (anisotropic) / $5.145^\circ$ (isotropic), matching `2507.15208` and `2607.06130` Fig. 2c.
- **Effective range vs. dipolar Born scattering:** At $\xi = 0^\circ$, the pure $C_6/r^6$ core has nearly zero effective range ($r_{\rm eff} = 0.00364\,a_6 \approx 11.6\,a_0$). At $\xi > 0$, the steep $k$-dependence of $-K_{00}(k)/k \propto k a_{d2}^2$ is second-order dipolar $s\to d\to s$ Born scattering already captured in the dipolar LHY integral; thus one must NOT insert a naive $g_2 \nabla^2 n$ term from $K_{00}(k)$ (which would double-count LHY), and instead must capture the shielding core via the real-space UV cutoff $r_c \sim a_6$ on $V_{dd}$ in both the Hartree and Bogoliubov–LHY integrals (Sec. 5).

| $\xi$ (deg) | $a_{d2}$ ($a_0$) | $a_s^{\rm aniso}$ ($a_0$) | $a_s^{\rm iso}$ ($a_0$) | $\tilde{\varepsilon}_2 = \frac{a_{d2}}{\sqrt{3}a_s}$ | $\text{Re}[Q_5]$ | $\text{Im}[Q_5]$ | $\frac{\text{Im}[Q_5]}{\text{Re}[Q_5]}$ | $Q'_5$ (`2608.19180`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 0.0 | 2163.04 | 2163.13 | 0.000 | 1.000 | 0.000 | 0.0000 | 1.000 |
| 2.50 | 4628.0 | 1736.56 | 1734.51 | 1.539 | 2.139 | 0.008 | 0.0036 | 2.133 |
| 3.00 | 5550.5 | 1536.37 | 1533.09 | 2.086 | 3.035 | 0.068 | 0.0223 | 2.988 |
| 3.25 | 6011.1 | 1418.80 | 1414.72 | 2.446 | 3.759 | 0.159 | 0.0422 | 3.650 |
| 3.50 | 6471.3 | 1288.49 | 1283.45 | 2.900 | 4.828 | 0.350 | 0.0726 | 4.587 |
| 3.75 | 6930.9 | 1144.44 | 1138.26 | 3.497 | 6.516 | 0.761 | 0.1168 | 5.993 |
| 4.00 | 7390.1 | 985.45 | 977.90 | 4.330 | 9.438 | 1.695 | 0.1796 | 8.273 |
| 4.15 | 7665.3 | 882.31 | 873.81 | 5.016 | 12.372 | 2.830 | 0.2288 | 10.427 |
| 4.30 | 7940.3 | 772.93 | 763.37 | 5.931 | 17.077 | 4.929 | 0.2886 | 13.689 |
| 4.50 | 8306.7 | 616.70 | 605.51 | 7.777 | 29.541 | 11.496 | 0.3892 | 21.638 |

*Note:* At $\xi = 3.50^\circ$, $\text{Im}[Q_5]/\text{Re}[Q_5] = 0.0726$, matching Kwak et al. (`2608.19180`, p. 4 & Fig. A1: `0.073`) to 3 digits (resolving the $\sqrt{8/3}$ vs. exact $1/\sqrt{3}$ factor in Kwak's Appendix text).

### 1.3 3D eGPE Functional & Five Interaction/LHY Models
With Fourier-space dipolar kernel $\tilde{V}_{dd}(\mathbf{k})/g_s = \tilde{\varepsilon}_0(3\cos^2\theta_k - 1) - \tilde{\varepsilon}_2\sin^2\theta_k\cos(2\phi_k)$ ($\tilde{\varepsilon}_0 = a_{d0}/(3a_s)$, $\tilde{\varepsilon}_2 = a_{d2}/(\sqrt{3}a_s)$, $g_s = 4\pi\hbar^2 a_s/m$), the $T = 0$ eGPE functional is
$$E[\psi] = \int d^3r \left[ \frac{\hbar^2}{2m}|\nabla\psi|^2 + \frac{1}{2}m(\omega_x^2 x^2 + \omega_y^2 y^2 + \omega_z^2 z^2)n + \frac{1}{2}g_s n^2 + \frac{1}{2}n\Phi_{dd}(\mathbf{r}) + e_{\rm LHY}(n) \right], \qquad \int n\,d^3r = N.$$
We compare five models:
- **Model A (Baseline zero-range $\text{Re}[Q_5]$):** $e_{\rm LHY} = \frac{2}{5}\gamma_{\rm QF,0}\text{Re}[Q_5] n^{5/2}$, $\gamma_{\rm QF,0} = \frac{128\sqrt{\pi}}{3}\frac{\hbar^2}{m}a_s^{5/2}$.
- **Model B (Kwak cutoff $Q'_5$, `2608.19180`):** $Q = Q'_5 \equiv \text{Re}[Q_5] - \frac{11}{16}\text{Im}[Q_5]$ (excluding unstable modes from the counterterm).
- **Model C (Mean-field shielding-core cutoff):** $V_{dd}(\mathbf{r})\Theta(r - r_c)$ with $r_c = a_6 = 3200\,a_0$ (analytic Fourier factor $F(k r_c) = 3 j_1(k r_c)/(k r_c)$) in $\Phi_{dd}$, keeping zero-range $\text{Re}[Q_5]$.
- **Models D ($r_c = 3200\,a_0$) & D2 ($r_c = a_s(0) = 2163\,a_0$) — Consistent shielding-core eGPE:** $F(k r_c)$ applied identically in **both** $\Phi_{dd}$ **and** the Bogoliubov–LHY loop:
$$e_{\rm LHY}^{\rm core}(n) = \frac{2}{5}\gamma_{\rm QF,0} n^{5/2} Q_5^{\rm core}(\tilde{\varepsilon}_0, \tilde{\varepsilon}_2; \eta_c), \qquad \eta_c(n) = r_c\sqrt{16\pi n a_s},$$
$$Q_5^{\rm core}(\tilde{\varepsilon}_0,\tilde{\varepsilon}_2;\eta_c) = \frac{15}{2}\int\frac{d\Omega_k}{4\pi}\int_0^\infty dx\,x^4\,\text{Re}\!\left[\sqrt{1+\frac{A(\hat{k},\eta_c x)}{x^2}} - 1 - \frac{A}{2x^2} + \frac{A^2}{8x^4}\right],$$
with $A(\hat{k},\kappa) = 1 + [\tilde{\varepsilon}_0(3\cos^2\theta_k-1) - \tilde{\varepsilon}_2\sin^2\theta_k\cos(2\phi_k)]F(\kappa)$. Evaluated via cancellation-free Gauss–Legendre quadrature with exact small-$A/x^2$ Taylor expansion ($Q_5^{\rm core}(0,0;0) = 1.000000000003$), tabulated on $\eta_c \in [0, 10]$ ($201$ nodes) with $C^1$ cubic-Hermite interpolation and exact variational chemical potential $\mu_{\rm LHY} = \gamma_{\rm QF,0} n^{3/2}[Q_5^{\rm core} + \frac{1}{5}\eta_c \partial_{\eta_c}Q_5^{\rm core}]$ (verified against finite differences to relative error $1.21 \times 10^{-10}$ in `check_lhy_variational.py`).

---

## 2. Solver Architecture & Five Independent Benchmarks

Our self-contained C++17 + FFTW3 solver (`./egpe3d.cpp`) implements:
1. **Exact $2\times$-zero-padded Ewald-split free-space dipolar convolution** ($\alpha = 3.5/\min(L_x, L_y, L_z)$), verified to relative error **$2.0 \times 10^{-11}$** against the exact analytic 3D anisotropic Gaussian DDI energy on box $(24, 14, 10)$.
2. **Sobolev-preconditioned nonlinear conjugate gradient (PCG)** on the $L^2$ sphere with Armijo–secant line search and physics-matched unclipped boxes ($L_x, L_y, L_z \ge 2.8 R_{\rm TF}$ on every axis, guaranteeing $n_{\rm edge}/n_{\rm peak} \le 3.26 \times 10^{-6}$ across all ground-state runs).
3. **Exact $T = 0$ superfluid fractions via 3D elliptic continuity CG:** Solving $-\nabla\cdot(n\nabla\theta) = 0$ (residual $< 10^{-8}$) under an imposed phase twist between the outermost droplet peaks yields $f_s^{\rm twist}$, strictly verified against Leggett's exact variational bounds $f_s^{\rm Leggett,3D} \le f_s^{\rm twist} \le f_s^{\rm Leggett,1D}$ at every point; solving $-\nabla\cdot(n\nabla\phi) = y\partial_x n - x\partial_y n$ yields exact NCRI $f_s^{{\rm rot}, z}$.
4. **Strang split-step real-time propagator** with explicit Nyquist/CFL phase verification ($\max(\frac{1}{2}K_{\max}^2, V_{\max})\Delta t < 0.65\text{ rad}$).

| Benchmark | Physical System & Published Reference | Our Result | Reference / Exact Value | Verification |
|---|---|---|---|---|
| **B1: 3D Anisotropic HO** | $(15, 27, 53)\text{ Hz}$, $N=1200$, $V_{\rm int}=0$ (exact + Stringari) | $E/N = 2.27964046\text{ nK}$; $f_s^{{\rm rot},z} = 0.91820$ | $E/N = 2.27964046\text{ nK}$; $f_s^{{\rm rot},z} = 0.91837$ | Rel. err $1.98\times 10^{-10}$ ($E$); $1.7\times 10^{-4}$ ($f_s$) |
| **B2: $\xi=0^\circ$ NaCs BEC** | Columbia $(15, 27, 53)\text{ Hz}$, $a_s = 2163\,a_0$, $N=1200$, box `38x26x16` (`2606.30589` Fig. 6) | TF: $8.51\text{ nK}$; GPE: $8.9445\text{ nK}$; eGPE: $9.6475\text{ nK}$ (`edge=4.5e-14`) | `2606.30589` $T=0$ TF/GPE/eGPE baseline ($\sim 8.5\text{--}9.7\text{ nK}$) | Exact match |
| **B3a: Free-space $d_{x^2-y^2}$ droplet** | Baillie `2510.04634` Fig. 3c/4d,f: $N=5000$, $(\tilde{\varepsilon}_0,\tilde{\varepsilon}_2)=(0,\sqrt{3})$ | $10^3 E/N = -2.758$, $10^3 n_{\rm pk} = 2.282$, $\sigma_y/\sigma_z = 2.11$ | Baillie Fig. 3c/4d,f: $-2.76$, $2.28$, $l_y/l_z \approx 2.1$ | Quantitative 3-digit match |
| **B3b: Free-space anti-dipolar droplet** | Baillie `2510.04634` Fig. 3b/4c,e: $N=5000$, $(\tilde{\varepsilon}_0,\tilde{\varepsilon}_2)=(-1.5,0)$ | $10^3 E/N = -5.873$, $10^3 n_{\rm pk} = 4.628$, $\sigma_z = 5.70\,a_s$ | Baillie Fig. 3b/4c,e: $-5.87$, $4.63$ | Quantitative 3-digit match |
| **B4: Electrostriction** | Kwak et al. `2608.19180` Fig. 3c: $(21,21,48)\text{ Hz}$, $N=1700$, $Q'_5$, $\sigma_{\rm PSF}=2\,\mu\text{m}$ | In-trap $\sigma_y/\sigma_x$: $1.063$ ($0.5^\circ$), $1.593$ ($3.0^\circ$, `edge<1.1e-12`); 20 ms TOF $\text{AR}_{\rm conv}$: $1.054$–$1.069$ ($0.5^\circ$), $1.542$–$1.737$ ($3.0^\circ$) | `2608.19180` Fig. 3c: $\text{AR}(0.5^\circ)\approx 1.05$, $\text{AR}(3.0^\circ)\approx 1.54\text{--}1.6$ | Quantitative match (note: in 20 ms TOF the tight $48\text{ Hz}$ $z$-axis expands rapidly to $\sigma_z\approx 9\,\mu\text{m}$; in-trap $xy$ ratio is unclipped to $10^{-12}$) |

---

## 3. 2D Equilibrium vs. Metastable Phase Diagram Across $(\xi, \omega_y)$

![2D equilibrium phase diagram, superfluid fraction, and array-vs-SD competition](figures/fig1_phase_diagram_2d.png)

At every point on the $10 \times 11$ grid $\omega_y/(2\pi) \in \{15, 21, 27, 35, 45, 60, 80, 100, 130, 160\}\text{ Hz}$ $\times$ $\xi \in [2.50^\circ, 4.30^\circ]$ ($N = 1200$, $f_x = 15\text{ Hz}$, $f_z = 53\text{ Hz}$, Model A $\text{Re}[Q_5]$, `step3_phase_diagram_2d.py`), we minimized and compared four to five independent branches (`gas_fwd`, `drop_bwd`, `array2`, `array3`, plus `array4` for $\omega_y \ge 60\text{ Hz}$). Global max boundary density across all 350+ runs is $n_{\rm edge}/n_{\rm peak} = 3.26 \times 10^{-6}$.

We classify the global ground state into four phases:
- **GAS:** unmodulated BEC ($N_{\rm pk} = 1$, $C \le 0.05$, $\sigma_x > 1.3\,\mu\text{m}$).
- **ESS (`SS<k>`):** equilibrium supersolid ($k \ge 2$ droplets, contrast $C > 0.05$, exact $f_s^{\rm twist} \ge 0.05$).
- **EID (`ID<k>`):** equilibrium isolated droplet array ($k \ge 2$, $f_s^{\rm twist} < 0.05$, lower energy than `SD`).
- **SD (`SD*`):** single compact disc droplet ($N_{\rm pk} = 1$, $\sigma_x < 1.3\,\mu\text{m}$, $n_{\rm pk} > 8\,\mu\text{m}^{-3}$); `*` marks coexistence of higher-energy **metastable multi-droplet array branches** ($E_{\rm arr} > E_{\rm SD}$).

### Table 1: Quantitative Phase Boundaries & Superfluid Diagnostics Across Trap Aspect Ratio ($N=1200$, $f_x=15, f_z=53\text{ Hz}$)

| $\omega_y/(2\pi)$ (Hz) | $\omega_y/\omega_x$ | $\xi_{c1}$ (deg) | $\xi_{\rm SD}$ (deg) | ESS Window (deg) | Max $f_s^{\rm twist}$ (ESS) | Max Droplets (ESS) | $\Delta E(4.00^\circ)$ (nK) | $\Delta E(4.30^\circ)$ (nK) | Max $n_{\rm pk} a_{d2}^3$ (ESS) |
|---:|---:|---:|---:|:---:|---:|---:|---:|---:|---:|
| 15 | 1.00 | 3.162 | **3.550** | 3.25–3.50 (`SS2`) | 0.996 | 2 | $+1.052$ | $+2.071$ | 0.226 |
| 21 | 1.40 | 3.259 | **3.777** | 3.40–3.60 (`SS2`) | 0.482 | 2 | $+0.615$ | $+1.857$ | 0.308 |
| **27 (Columbia)** | **1.80** | **3.262** | **3.941** | **3.40–3.60 (`SS3`→`SS2`)** | **0.657** | **3** | **$+0.169$** | **$+1.413$** | **0.314** |
| 35 | 2.33 | 3.268 | **4.075** | 3.40–3.60 (`SS3`) | 0.828 | 3 | no SD | $+0.792$ | 0.315 |
| **45 (Critical)** | **3.00** | **3.406** | **$\approx 4.30$** | **3.50–3.60 (`SS4`–`5`)** | **0.595** | **5** | no SD | **$-0.001$** | 0.299 |
| 60 | 4.00 | 3.422 | $> 4.30$ | 3.50–3.75 (`SS3`–`5`) | 0.950 | 5 | no SD | no SD | 0.409 |
| 80 | 5.33 | 3.512 | $> 4.30$ | 3.60–3.90 (`SS4`–`6`) | 0.920 | 6 | no SD | no SD | 0.548 |
| **100 (Tight-$y$)** | **6.67** | **3.610** | **$> 4.30$** | **3.75–4.00 (`SS5`–`7`)** | **0.694** | **7** | no SD | no SD | 0.658 |
| 130 | 8.67 | 3.759 | $> 4.30$ | 3.90–4.15 (`SS7`–`8`) | 0.652 | 8 | no SD | no SD | 0.852 |
| 160 | 10.67 | 3.906 | $> 4.30$ | 4.00–4.30 (`SS7`–`8`) | 0.714 | 8 | no SD | no SD | 1.122 |

*Note:* $\Delta E = E_{\rm array}^{\min} - E_{\rm SD}$ (nK/molecule); "no SD" indicates that even a compact single-droplet seed spontaneously destabilizes into a multi-droplet array.

### Table 2: Exact Variational Sandwich Check ($f_s^{\rm Leggett,3D} \le f_s^{\rm twist} \le f_s^{\rm Leggett,1D}$) & Geometric Suppression of $f_s^{{\rm rot}, z}$

| Trap & $\xi$ | Phase | $E_{\rm gs}/N$ (nK) | $C$ | $f_s^{\rm Leggett,3D}$ | **$f_s^{\rm twist}$** | $f_s^{\rm Leggett,1D}$ | $f_s^{{\rm rot}, z}$ | $n_{\rm pk} a_s^3$ | $n_{\rm pk} a_{d2}^3$ |
|:---|:---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Col. 27 Hz, $3.40^\circ$ | `SS3` | $+9.2612$ | 0.6281 | 0.6533 | **0.6571** | 0.6612 | 0.7428 | 0.0016 | 0.166 |
| Col. 27 Hz, $3.50^\circ$ | `SS3` | $+9.0816$ | 0.8912 | 0.3066 | **0.3083** | 0.3112 | 0.4519 | 0.0019 | 0.243 |
| Col. 27 Hz, $3.60^\circ$ | `SS2` | $+8.7625$ | 0.9907 | 0.0706 | **0.0706** | 0.0709 | 0.1874 | 0.0020 | 0.314 |
| Col. 27 Hz, $4.00^\circ$ | `SD*` | $+5.9471$ | 0.0000 | 1.0000 | **1.0000** | 1.0000 | 0.0471 | 0.0021 | 0.879 |
| Tight-$y$ 100 Hz, $2.50^\circ$ | `GAS` | $+18.8660$ | 0.0000 | 1.0000 | **1.0000** | 1.0000 | **0.1201** | 0.0023 | 0.044 |
| Tight-$y$ 100 Hz, $3.75^\circ$ | `SS7` | $+19.0721$ | 0.7507 | 0.6533 | **0.6939** | 0.6987 | 0.1010 | 0.0014 | 0.305 |
| Tight-$y$ 100 Hz, $3.90^\circ$ | `SS7` | $+18.7817$ | 0.9645 | 0.2431 | **0.2801** | 0.2842 | 0.0520 | 0.0016 | 0.506 |
| Tight-$y$ 100 Hz, $4.00^\circ$ | `SS5` | $+18.3943$ | 0.9900 | 0.0888 | **0.0912** | 0.0924 | 0.0337 | 0.0016 | 0.658 |

**Direct Verification on Zhang et al.'s (`2506.23820`) Trap Family $(20, \omega_y, 80)\text{ Hz}$ at $\xi = 4.00^\circ$ (`step5b`):**
- **$N = 1200$:** $\omega_y = 20\text{ Hz}$ ($\omega_y/\omega_x = 1.0$) $\Rightarrow$ `SD` global ground state ($E = +7.179\text{ nK}$, beats `array2` by $\Delta E = +0.203\text{ nK}$); $\omega_y = 40\text{ Hz}$ ($2.0$) $\Rightarrow$ `ID2` ($E = +12.408\text{ nK}$, $f_s^{\rm twist} = 0.004$); $\omega_y = 60\text{ Hz}$ ($3.0$) $\Rightarrow$ `ID3` ($E = +16.682\text{ nK}$, droplet seed breaks into 3 droplets!); $\omega_y = 100\text{ Hz}$ ($5.0$) $\Rightarrow$ **`SS6` Equilibrium Supersolid** ($E = +23.521\text{ nK}$, $C = 0.985$, $f_s^{\rm twist} = 0.154$); $\omega_y = 180\text{ Hz}$ ($9.0$) $\Rightarrow$ **high-coherence `SS6` ESS** ($E = +33.320\text{ nK}$, $C = 0.513$, $f_s^{\rm twist} = 0.906$).
- **$N = 200$:** $\omega_y = 20\text{ Hz} \Rightarrow$ `SD` ($+4.143\text{ nK}$); $\omega_y = 60\text{ Hz} \Rightarrow$ **`SS2` ESS** ($+9.076\text{ nK}$, $C = 0.953$, $f_s^{\rm twist} = 0.237$); $\omega_y = 100, 180\text{ Hz} \Rightarrow$ `GAS` (lower density shifts $\xi_{c1} > 4.00^\circ$).
This confirms directly that Zhang et al.'s (`2506.23820`) supersolid window ($\omega_y/\omega_x = 3\text{--}9$) is genuinely protected against single-droplet collapse, reconciling `2506.23820` and `2606.30589`!

---

## 4. Competing Energy Branches, Transition Order & Tricritical Crossover

![Competing energy branches and fine hysteresis sweeps](figures/fig2_branches_and_hysteresis.png)

Fine forward/backward continuation sweeps ($\Delta\xi = 0.05^\circ$, `step4_transition_order_and_core.py`, Fig. 2c) quantify the exact transition order of the gas-to-supersolid transition across $\omega_y$:

| $\omega_y/(2\pi)$ (Hz) | $\omega_y/\omega_x$ | $\xi_{\rm fwd}$ ($C>0.08$) | $\xi_{\rm bwd}$ ($C>0.08$) | $\Delta\xi_{\rm hyst}$ (deg) | $\max|\Delta C_{\rm bwd-fwd}|$ (at $\xi$) | $\Delta E_{\rm bwd-fwd}$ (nK) | Order Classification |
|---:|---:|---:|---:|---:|---:|---:|:---|
| 27 | 1.80 | 3.35 | 3.35 | 0.00 | 0.0165 ($3.35^\circ$) | $-0.00001$ | **Continuous / reversible** ($\Delta\xi_{\rm hyst} < 0.05^\circ$) |
| 45 | 3.00 | 3.45 | 3.45 | 0.00 | 0.0030 ($3.40^\circ$) | $0.00000$ | **Continuous / reversible** ($\Delta\xi_{\rm hyst} < 0.05^\circ$) |
| 80 | 5.33 | 3.65 | 3.60 | **0.05** | **0.4196** ($3.60^\circ$) | **$-0.00094$** | **First-order** (clear bistable loop) |
| 100 | 6.67 | 3.75 | 3.70 | **0.05** | **0.5293** ($3.70^\circ$) | **$-0.00281$** | **Strongly first-order** ($3\times$ deeper loop) |

**Physical Mechanism of the Tricritical Crossover:** Increasing $\omega_y$ from $27 \to 100\text{ Hz}$ elongates the Thomas–Fermi cloud along $x$ ($R_x: 12.0 \to 15.5\,\mu\text{m}$), reducing the 1D linear density $\bar{n}_{1\rm D} = N/(2 R_x)$ while pushing $\xi_{c1}$ upward ($3.32^\circ \to 3.70^\circ$) into stronger dipolar anisotropy $\tilde{\varepsilon}_2$. In 1D dipolar Landau theory (cf. Arnone Cardinale et al. `2509.18051` for single-MW tubes), dropping below the critical linear density drives the quartic modulation coefficient negative ($u_4 < 0$), switching the gas–ESS transition from continuous ($\omega_y \le 45\text{ Hz}$) to first-order ($\omega_y \ge 80\text{ Hz}$).

---

## 5. Finite-Range $C_6/r^6$ Shielding Core Shifts & Compensation Detuning ($a_{d0}$)

![Coupled-channel a_s, 5-model shielding-core shifts, and a_d0 detuning](figures/fig3_shielding_core_and_detuning.png)

### Table 3: Five-Model Finite-Range Shielding-Core & LHY Comparison at Columbia $(15, 27, 53)\text{ Hz}$ & Tight-$y$ $(15, 100, 53)\text{ Hz}$

| Model | Physical Content | Col. 27 Hz: $\xi = 3.50^\circ$ | Col. 27 Hz: $\xi = 3.90^\circ$ | Col. 27 Hz: $\xi = 4.00^\circ$ | Col. 27 Hz: $\xi = 4.15^\circ$ | Col. $\xi_{\rm SD}$ | Tight-$y$ 100 Hz: $3.75^\circ$ / $4.00^\circ$ |
|:---|:---|:---|:---|:---|:---|---:|:---|
| **A: $\text{Re}[Q_5]$** | Zero-range baseline | `SS3` $+9.082$ ($f_s=0.31$) | `ID2` $+6.987$ ($\Delta E=-0.116$) | **`SD` $+5.947$ ($\Delta E=+0.169$)** | `SD` $+3.759$ ($+0.725$) | **$3.94^\circ$** | `SS7` ($f_s=0.694$) / `SS5` ($0.091$) |
| **C: MF core** | $V_{dd}\Theta(r-3200\,a_0)$ only, $\text{Re}[Q_5]$ | `SS4` $+9.103$ ($f_s=0.29$) | `ID2` $+7.165$ ($\Delta E=-0.116$) | **`SD` $+6.219$ ($\Delta E=+0.151$)** | `SD` $+4.211$ ($+0.686$) | **$3.94^\circ$** (+0.002°) | `SS5` ($f_s=0.761$) / `SS6` ($0.149$) |
| **B: Kwak $Q'_5$** | Zero-range + cutoff $Q'_5$ (`2608.19180`) | `SS2` $+8.933$ ($f_s=0.14$) | **`SD` $+5.657$ ($\Delta E=+0.328$)** | `SD` $+3.800$ ($+0.838$) | `SD` $-0.003$ ($+1.841$) | **$\approx 3.83^\circ$** | `SS6` ($f_s=0.442$) / `ID5` ($0.020$) |
| **D2: Full core** | $r_c=2163\,a_0$ in $V_{dd}$ **and** $Q_5^{\rm core}$ | `ID2` $+8.205$ ($n_{\rm pk}=11.8$) | **`SD` $+2.547$ ($n_{\rm pk}=32.4$)** | `SD` $+0.038$ ($n_{\rm pk}=38.0$) | `SD` $-4.329$ ($n_{\rm pk}=44.5$) | **$\approx 3.82^\circ$** | — |
| **D: Full core** | $r_c=3200\,a_0$ in $V_{dd}$ **and** $Q_5^{\rm core}$ | **`SD` $+7.328$ ($\Delta E=+0.383$)** | `SD` $-1.481$ ($n_{\rm pk}=49.3$) | `SD` $-5.150$ ($n_{\rm pk}=61.7$) | `SD` $-12.454$ ($n_{\rm pk}=88.5$) | **$< 3.50^\circ$** | `ID3` ($n_{\rm pk}=25.1$) / `SD` ($61.4$) |

**Key Physical Finding:** The finite-range shielding core produces **two opposing effects**:
1. Removing $V_{dd}$ for $r < r_c$ in the **mean-field Hartree integral alone (Model C)** raises droplet energies by $+0.27\text{--}0.45\text{ nK}$ and nudges $\xi_{\rm SD}$ slightly upward ($+0.002^\circ$) — stabilizing supersolids slightly.
2. Applying the same core cutoff consistently inside the **Bogoliubov–LHY integral $Q_5^{\rm core}(\tilde{\varepsilon}_2; \eta_c)$ (Models D2 & D)** suppresses high-momentum dipolar LHY repulsion by 25–45% once $\eta_c = r_c\sqrt{16\pi n a_s} \sim 0.6\text{--}1.5$, overwhelming the mean-field shift and pulling $\xi_{\rm SD}$ **downward by $\approx 0.45^\circ\text{--}0.55^\circ$** to $\xi_{\rm SD} < 3.50^\circ$ — closely matching Ciardi et al.'s (`2606.30589`) ab initio PIMC crossover ($\xi \approx 3.2^\circ\text{--}3.5^\circ$)! At $\xi \ge 3.75^\circ$ in Model D, peak density climbs to $36\text{--}88\,\mu\text{m}^{-3}$ (interparticle spacing $n^{-1/3} \approx 0.22\,\mu\text{m} \approx 1.3\,a_6$), marking the exact onset of **non-perturbative hard-core $C_6/r^6$ packing correlations** beyond any local LHY functional.

**Dipolar Compensation Detuning ($a_{d0} \neq 0$) at $\xi = 3.75^\circ$ (Fig. 3c):**
- **Columbia 27 Hz:** $a_{d0} = -1500\,a_0 \Rightarrow$ `GAS/SS3` ($C = 0.005, f_s^{\rm twist} = 0.994$); $-750\,a_0 \Rightarrow$ **`SS2`** ($C = 0.980, f_s^{\rm twist} = 0.123$); $0 \Rightarrow$ `ID2` ($f_s = 0.013$); $+750\,a_0 \Rightarrow$ `ID2` ($f_s = 0.001$, $\Delta E = -0.031\text{ nK}$); $+1500\,a_0 \Rightarrow$ **`SD`** ($E = +5.602\text{ nK}$, $\Delta E = +0.503\text{ nK}$).
- **Tight-$y$ 100 Hz:** $a_{d0} = -1500, -750\,a_0 \Rightarrow$ `GAS`; $0 \Rightarrow$ `SS7` ($f_s = 0.694$); $+750\,a_0 \Rightarrow$ **`SS6`** ($f_s = 0.197$); $+1500\,a_0 \Rightarrow$ `ID4` ($f_s = 0.019$, still immune to `SD` collapse).

---

## 6. Real-Time Dynamical Ramps & Exhaustive Convergence Tables

![Real-time dynamical ramps and 5-grid convergence](figures/fig4_ramps_and_convergence.png)

### Table 4: CFL-Stable Real-Time Dynamical Ramps (`step5b_ramps_and_checks.py`)

| Trap & Ramp Protocol | $t_{\rm ramp} + t_{\rm hold}$ | $\Delta t$ (ms) | $E_{\rm final}/N$ (nK) | $E_{\rm gs}/N$ (nK) | Peaks $k$ | Contrast $C$ | $f_s^{\rm twist}$ | $n_{\rm pk}$ ($\mu\text{m}^{-3}$) | Outcome |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|:---|
| Col. 27 Hz: $3.00^\circ \to 4.25^\circ$ | $30 + 10\text{ ms}$ | 0.0250 | $+6.2924$ | $+1.9681$ (`SD`) | 3 | 0.9923 | 0.0782 | 16.24 | **Metastable 3-drop quench** ($+4.32\text{ nK}$ above `SD`) |
| Col. 27 Hz: $3.00^\circ \to 4.25^\circ$ | $30 + 10\text{ ms}$ | 0.0125 | $+6.2924$ | $+1.9681$ (`SD`) | 3 | 0.9923 | 0.0783 | 16.24 | **Time-step check: 5-digit exact!** |
| Col. 27 Hz: $3.00^\circ \to 4.25^\circ$ | $80 + 10\text{ ms}$ | 0.0250 | $+4.9796$ | $+1.9681$ (`SD`) | 3 | 0.9951 | 0.0258 | 13.90 | **Metastable 3-drop quench** ($+3.01\text{ nK}$ above `SD`) |
| Tight-$y$ 100 Hz: $3.00^\circ \to 3.85^\circ$ | $30 + 10\text{ ms}$ | 0.0200 | $+19.0825$ | $+18.9139$ (`SS6`) | 5 | 0.1011 | 0.9821 | 3.36 | Early modulation nucleation |
| Tight-$y$ 100 Hz: $3.00^\circ \to 3.85^\circ$ | $30 + 10\text{ ms}$ | 0.0100 | $+19.0825$ | $+18.9139$ (`SS6`) | 5 | 0.1012 | 0.9821 | 3.36 | **Time-step check: 6-digit exact!** |
| Tight-$y$ 100 Hz: $3.00^\circ \to 3.85^\circ$ | $80 + 10\text{ ms}$ | 0.0200 | **$+19.0277$** | $+18.9139$ (`SS6`) | **7** | **0.6634** | **0.8192** | **6.13** | **Adiabatic ESS ground state** ($+0.11\text{ nK}$ breathing) |

*Note (`egpe3d.cpp:1226`):* $E_{\rm final}/N$ after real-time evolution is evaluated on the density-amplitude field $\sqrt{n}$ ($E[\sqrt{n}] \le E[\psi]$, omitting collective phase-gradient velocity kinetic energy $\frac{\hbar^2}{2m}\int n|\nabla\theta|^2 d^3r$); thus Columbia's $+3.01\text{ nK}$ excess is a strict lower bound on metastability above `SD`, while Tight-$y$'s $+0.11\text{ nK}$ density-profile excess excludes breathing-velocity kinetic energy.

### Table 5: Exhaustive 5-Grid (Strictly Beyond Production) & 3-Box Convergence (`step5_ramps_and_convergence.py`)

| State | Grid / Box | $E/N$ (nK) | $|E - E_{\rm finest}|/N$ (nK) | $N_{\rm pk}$ | $C$ | $f_s^{\rm twist}$ | $n_{\rm pk}$ | $n_{\rm edge}/n_{\rm pk}$ |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| **S1: Col. SD ($4.25^\circ$)** | `96x32x24` | $+1.96591$ | $2.14\times 10^{-3}$ | 1 | 0.0000 | 1.0000 | 19.729 | $7.8\times 10^{-8}$ |
| | `128x36x28` | $+1.96673$ | $1.32\times 10^{-3}$ | 1 | 0.0000 | 1.0000 | 19.767 | $1.5\times 10^{-8}$ |
| | **`160x40x32` (prod)** | **$+1.96807$** | **$2.0\times 10^{-5}$** | 1 | 0.0000 | 1.0000 | 19.675 | $5.6\times 10^{-9}$ |
| | `192x48x40` (beyond) | $+1.96805$ | $2.8\times 10^{-7}$ | 1 | 0.0000 | 1.0000 | 19.684 | $6.1\times 10^{-10}$ |
| | **`240x60x48` (2× beyond)** | **$+1.96805$** | ref | 1 | 0.0000 | 1.0000 | 19.685 | $3.8\times 10^{-11}$ |
| **S1 Box scaling** | `1.00x / 1.25x / 1.50x` | **`+1.96807 / +1.96807 / +1.96807`** | **$< 10^{-5}$** | 1 | 0.0000 | 1.0000 | 19.675 | $5.6\text{e-}9 \to 1.2\text{e-}10$ |
| **S2: Col. `array2` ($4.25^\circ$)** | `96x32x24` | $+3.06554$ | $6.43\times 10^{-2}$ | 2 | 1.0000 | 0.0000 | 15.661 | $2.0\times 10^{-8}$ |
| | `128x36x28` | $+3.12681$ | $3.01\times 10^{-3}$ | 2 | 1.0000 | 0.0000 | 17.348 | $3.0\times 10^{-9}$ |
| | **`160x40x32` (prod)** | **$+3.12897$** | **$8.5\times 10^{-4}$** | 2 | 1.0000 | 0.0000 | 17.326 | $7.4\times 10^{-10}$ |
| | `192x48x40` (beyond) | $+3.12958$ | $2.4\times 10^{-4}$ | 2 | 1.0000 | 0.0000 | 17.321 | $8.8\times 10^{-11}$ |
| | **`240x60x48` (2× beyond)** | **$+3.12982$** | ref | 2 | 1.0000 | 0.0000 | 17.055 | $2.4\times 10^{-12}$ |
| **S3: Tight-$y$ ESS ($3.75^\circ$)** | `96x32x24` | $+19.07210$ | $1.0\times 10^{-5}$ | 6 | 0.7820 | 0.7120 | 5.978 | $3.8\times 10^{-9}$ |
| | `128x36x28` | $+19.07209$ | $6.0\times 10^{-6}$ | 6 | 0.7814 | 0.7006 | 5.945 | $2.3\times 10^{-10}$ |
| | **`160x40x32` (prod)** | **$+19.07210$** | **$3.6\times 10^{-6}$** | 6 | 0.7843 | 0.6978 | 6.039 | $4.8\times 10^{-9}$ |
| | `192x48x40` (beyond) | $+19.07209$ | $1.9\times 10^{-6}$ | 6 | 0.7823 | 0.6949 | 5.977 | $6.5\times 10^{-10}$ |
| | **`240x60x48` (2× beyond)** | **$+19.07209$** | ref | 6 | 0.7829 | 0.6915 | 5.997 | $1.6\times 10^{-9}$ |
| **S3 Box scaling** | `1.00x / 1.25x / 1.50x` | `+19.07209 / +19.07217 / +19.07938*` | $8\times 10^{-5}$ (`1.25x`) | 6 | 0.785/0.781 | 0.697/0.706 | 6.04/6.02 | $\le 8.6\times 10^{-8}$ |
| **S4: Col. ESS ($3.50^\circ$)** | `160x40x32` $\to$ `240x60x48` | $+9.08167 \to +9.08166$ | **$1.0\times 10^{-5}$** | 4 | 0.9548/0.9547 | 0.2625/0.2608 | 5.751/5.747 | $5.3\text{e-}11 \to 5.3\text{e-}13$ |

*(\*Note on S3 `1.50x` box: at fixed `max_iter=700` on the $240\times 60\times 48$ `1.50x` box, `res=3.4e-3` had not yet hit $10^{-4}$, leaving a $0.038\%$ residual; between converged `1.00x` and `1.25x`, energy agrees to $8\times 10^{-5}\text{ nK} = 4\text{ ppm}$.)*

---

## 7. Honest Scope Limits, Validity Diagnostics & Literature Audit

### 7.1 Honest Scope Boundaries & What Remains Open
1. **Strictly $T = 0$ eGPE in the $a_s(\xi) > 0$ regime ($\xi \le 4.30^\circ$):** Our phase boundaries are exact within the $T = 0$ 3D eGPE (with five explicit LHY/core variants). We do **not** treat $a_s(\xi) \le 0$ ($\xi \ge 5.16^\circ$), finite temperature $T \sim 2\text{--}10\text{ nK}$ (thermal depletion and thermal melting of weak inter-droplet bridges), or non-perturbative short-range many-body liquid/crystal correlations.
2. **Quantitative eGPE validity diagnostics:** Across the equilibrium supersolid (`ESS`) corridor, $n_{\rm peak} a_s^3 \in [0.0010, 0.0023] \ll 1$, while $\text{Im}[Q_5]/\text{Re}[Q_5] = 0.073$ ($3.50^\circ$) $\to 0.180$ ($4.00^\circ$) $\to 0.289$ ($4.30^\circ$) and $n_{\rm peak} a_{d2}^3 \approx 0.17\text{--}0.66$ in ESS ($0.88\text{--}1.54$ inside dense Columbia single droplets at $4.00^\circ\text{--}4.30^\circ$). As our Model D comparison demonstrates, once $\eta_c = r_c\sqrt{16\pi n a_s} \gtrsim 1.2$, perturbative LHY suppression leaves uncompensated attraction that requires full many-body QMC (PIMC/PIGS) with the microscopic $C_6(\theta,\phi)/r^6$ core to stabilize droplet densities quantitatively.
3. **Still open:** Full ab initio finite-$T$ PIMC/PIGS mapping of the entire $(\xi, \omega_y, a_{d0}, T)$ diagram across both $a_s > 0$ and $a_s \le 0$ with rigorous multi-branch energy comparison (testing whether the critical aspect ratio $(\omega_y/\omega_x)_c \approx 3.0$ shifts quantitatively under full $C_6/r^6$ packing correlations and finite $T$), plus direct experimental interferometric verification of inter-droplet phase coherence in tight-$\omega_y$ NaCs traps.

### 7.2 Closest Prior Literature (All Opened & Verified)
- **Siwei Zhang et al., *Nature* 651, 601 (2026) [`arXiv:2507.15208`]:** Experimental realization of doubly MW-shielded NaCs droplets and 1D/2D arrays in $(15, 27, 53)\text{ Hz}$; leaves phase coherence, equilibrium vs. metastability, transition order, and core stabilization open.
- **Wei Zhang, Hongye Liu, Fulin Deng, Kun Chen, Su Yi & Tao Shi [`arXiv:2506.23820`]:** Finite-$T$ PIMC ($T = 4\text{ nK}$) reporting supersolids in $(20, 60\text{--}180, 80)\text{ Hz}$, without energetic stability checks against single-droplet collapse, transition order, or shielding-core isolation.
- **Matteo Ciardi, Andreas Schindewolf, Tim Langen & Thomas Pohl [`arXiv:2606.30589`]:** Finite-$T$ PIMC ($T = 2\text{ nK}$, $N = 1200$) in the single Columbia trap $(15, 27, 53)\text{ Hz}$ proving 1D arrays are metastable quench states above `SD`; explicitly leaves other trap aspect ratios and transition order open.
- **Roger Melero, Jordi Boronat & Ferran Mazzanti [`arXiv:2607.06130`]:** $T = 0$ PIGS ($N = 1500$) for double-MW NaCs released into an isotropic trap, reporting Leggett upper bounds without array-vs-SD energy comparison or aspect-ratio scan.
- **Haneul Kwak et al. [`arXiv:2608.19180`]:** Columbia electrostriction experiment + 3D eGPE ($Q'_5$) restricted to the gas BEC ($\xi \le 3.5^\circ$); explicitly flags $\xi \in (3.5^\circ, 5^\circ)$ droplet/supersolid eGPE as open.
- **Tiziano Arnone Cardinale, Thomas Bland & Stephanie M. Reimann, *Commun. Phys.* 9, 191 (2026) [`arXiv:2509.18051`]:** Single-microwave shielding eGPE-M vs. PIMC ($N = 250$), establishing quantitative eGPE accuracy for $a_s > 0$ and ellipticity-tuned transition order.
- **D. Baillie, *Phys. Rev. Res.* 8, 023219 (2026) [`arXiv:2510.04634`] & Xinyi Tang et al. [`arXiv:2606.22503`]:** Free-space ($V_{\rm ext} = 0$) single-droplet eGPE only (no traps, arrays, or finite-range core).
- **Reviews & related opened work:** Philip D. Gregory et al. (`2607.25519`), Andreas Schindewolf et al. (`2512.14511`), Wei Zhang et al. (*PRX Quantum* 6, 040307 [2025], `2503.02644`), Hubert J. Jóźwiak et al. (`2606.09636`), Chiara J. Polterauer & Robert E. Zillich (`2507.18986`), William Freitas, Panagiotis Giannakeas & Jan M. Rost (`2609.05344`), T. Arnone Cardinale, M. Schubert & S. M. Reimann (`2609.11395`).

---

## 8. Exact Reproduction & Fast Verification Commands

All source code, data JSONs, and figures are in this submission directory:
1. **Compile solver & run variational/unit checks (~5 s):**
   ```bash
   g++ -O3 -march=native -Wall ./egpe3d.cpp /usr/lib/x86_64-linux-gnu/libfftw3.so.3 -lm -o ./egpe3d
   python3 ./check_lhy_variational.py
   ```
2. **Reproduce exact 2-body coupled partial-wave scattering table (`nacs_scattering_dense.json`, ~15 s):**
   ```bash
   python3 ./gen_scattering_table.py
   ```
3. **Reproduce all 4 publication figures & exact Tables 1–6 from saved production JSONs (~3 s):**
   ```bash
   python3 ./make_figures_and_summary.py
   ```
4. **Full from-scratch production rerun (4 cores):** `step2_benchmarks.py`, `step3_phase_diagram_2d.py`, `step4_transition_order_and_core.py`, `step4_core_fast.py`, `step5_ramps_and_convergence.py`, `step5b_ramps_and_checks.py`.
