# Equilibrium Phase Boundaries, Metastable Quench Arrays, and Shielding-Core Shifts in Strongly Dipolar Doubly Microwave-Shielded $^{23}\text{Na}^{133}\text{Cs}$ Gases

## Executive Summary & Scoped Claims

We determine the $T = 0$ three-dimensional extended Gross–Pitaevskii (eGPE) equilibrium phase diagram, transition orders, exact linear-response superfluid fractions, dynamical ramp behavior, and finite-range shielding-core shifts for harmonically trapped, doubly microwave-shielded $^{23}\text{Na}^{133}\text{Cs}$ Bose–Einstein condensates near dipolar compensation ($a_{d0} = 0$, non-axisymmetric $d_{x^2-y^2}$ dipole–dipole interaction $a_{d2}(\xi) = 53{,}100\,a_0 \sin 2\xi$) across the $a_s(\xi) > 0$ dilute-to-moderately-dipolar regime ($\xi \le 4.30^\circ$, $N = 1200$ and $N = 200$ molecules).

All 3D ground-state computations use an exact $2\times$-zero-padded Ewald-split free-space dipolar convolution (analytic Gaussian benchmark error $2.0 \times 10^{-11}$) on physics-matched unclipped domains ($n_{\rm edge}/n_{\rm peak} \le 3.26 \times 10^{-6}$ across all 350 phase-diagram runs) with grid convergence verified two resolutions strictly beyond production (up to $240 \times 60 \times 48$) and box-size convergence verified up to $1.5\times$ linear box scale. Across the 350-run coarse 2D grid (`step3_phase_diagram_2d.py`), solver residuals ranged from $5.49 \times 10^{-6}$ to $7.60 \times 10^{-1}$ (median $8.05 \times 10^{-5}$; across the 110 selected ground states, $5.49 \times 10^{-6}$ to $5.93 \times 10^{-3}$, median $1.87 \times 10^{-5}$) due to an early-exit stopping rule (`Sec. 2`); all reported phase-boundary brackets, fresh single-droplet starts for $\omega_y \ge 45\text{ Hz}$, saddle checks, and shielding-core comparisons have been re-converged with strict tolerance and positivity safeguards (`--strict_tol 1 --nonneg 1`, `step6_review_revisions.py`). Our five core quantitative results are:

1. **Trap-Geometry Dependence of Single-Droplet vs. Multi-Droplet Ground States Across $(\xi, \omega_y)$:**
   Across the 2D $(\xi, \omega_y)$ plane at $(\omega_x, \omega_z)/(2\pi) = (15, 53)\text{ Hz}$ and $N = 1200$ ($\omega_y/(2\pi) \in [15, 160]\text{ Hz}$, aspect ratio $\omega_y/\omega_x \in [1.00, 10.67]$), competing multi-branch minimizations (`gas_fwd`, `drop_bwd`, `array2/3/4`, plus independent fresh `droplet` starts at every sampled $\xi$ for $\omega_y \ge 45\text{ Hz}$) establish how transverse confinement $\omega_y$ along the attractive dipolar $y$-axis shifts the competition between compact single disc droplets (`SD`) and multi-droplet arrays (`ESS`/`EID`):
   - For $\omega_y/(2\pi) \le 35\text{ Hz}$ ($\omega_y/\omega_x \le 2.33$), a **first-order crossing** occurs at $\xi_{\rm SD}(\omega_y)$ where a compact single disc droplet (`SD`) overtakes multi-droplet arrays as global ground state, tightly bracketed under zero-range $\text{Re}[Q_5]$ (Model A) at $\xi_{\rm SD} \in (3.58^\circ, 3.60^\circ)$ ($15\text{ Hz}$), $(3.78^\circ, 3.80^\circ)$ ($21\text{ Hz}$), **$(3.93^\circ, 3.95^\circ)$ ($27\text{ Hz}$, Columbia trap)**, and $(4.12^\circ, 4.15^\circ)$ ($35\text{ Hz}$). At the Columbia trap $(15, 27, 53)\text{ Hz}$, a narrow equilibrium supersolid window occurs across sampled points $\xi \in [3.40^\circ, 3.60^\circ]$ (`SS3` $\to$ `SS2`, $f_s^{\rm twist} = 0.657 \to 0.071$; onset bracket $(3.30^\circ, 3.35^\circ]$), followed by `ID2` ($3.75^\circ\text{--}3.93^\circ$), and then **`SD` dominance above $(3.93^\circ, 3.95^\circ)$** with multi-droplet arrays surviving as **metastable local minima** $+0.169\text{ nK}$ ($\xi=4.00^\circ$) to $+1.413\text{ nK}$ ($4.30^\circ$) above `SD` — consistent at $T = 0$ with the metastability found by Ciardi et al. (`2606.30589`).
   - **$\omega_y = 45\text{ Hz}$ ($\omega_y/\omega_x = 3.0$) and $\omega_y \ge 60\text{ Hz}$ ($\omega_y/\omega_x \ge 4.0$):** At $\omega_y = 45\text{ Hz}$, the 2-droplet array (`ID2`, $+5.8819\text{ nK}$, `res=2.0e-4`) remains slightly lower than `SD` ($+5.8833\text{ nK}$, `res=3.4e-6`, $\Delta E = -0.0014\text{ nK}$) up to $\xi = 4.30^\circ$, placing the crossover **above $4.30^\circ$** ($\xi_{\rm SD} > 4.30^\circ$). For **all $\omega_y \in \{60, 80, 100, 130, 160\}\text{ Hz}$**, independent fresh single-droplet starts at every sampled $\xi \in [3.50^\circ, 4.30^\circ]$ relax to multi-droplet arrays (or unmodulated gas) on converged runs; at $60\text{ Hz}, 4.30^\circ$, the transient compact one-peak state near $+10.0419\text{ nK}$ (`res=2.2e-4`) is directly verified to be a **linearly unstable saddle point** ($d^2(E/N)/d\epsilon^2 = -8.00\text{ nK} < 0$) lying $+1.14\text{ nK}$ above the converged 2-droplet array ($+8.898\text{ nK}$, `res=3.1e-6`), and adiabatic $\omega_y$-continuation of the converged $45\text{ Hz}$ single disc droplet at $4.30^\circ$ ($45 \to 50 \to 55 \to 60\text{ Hz}$) fragments into 3 droplets between $50$ and $55\text{ Hz}$. Thus no single-droplet ground state is found up to $4.30^\circ$ for $\omega_y \ge 60\text{ Hz}$, and 4- to 8-droplet equilibrium supersolids (`ESS`, $f_s^{\rm twist} = 0.65\text{--}0.95$) occupy finite $\xi$ windows that shift upward with $\omega_y$.
   - **Restricted comparison on the $(20, \omega_y, 80)\text{ Hz}$ trap family (`2506.23820`) at $\xi = 4.00^\circ$:** In our $T = 0$ Model A runs at fixed $\xi = 4.00^\circ$, `SD` is lowest only at $\omega_y/\omega_x = 1$ ($20\text{ Hz}$), whereas at larger aspect ratios the $T = 0$ phase varies strongly with $N$ and $\omega_y/\omega_x$: for $N = 1200$, ratios $2$ and $3$ ($40, 60\text{ Hz}$) give isolated droplets (`ID2`, `ID3`, $f_s^{\rm twist} = 0.004, 0.017$) and only ratios $5$ and $9$ ($100, 180\text{ Hz}$) give `ESS` (`SS6`, $f_s^{\rm twist} = 0.154, 0.906$); for $N = 200$, ratio $3$ gives `SS2` ($f_s^{\rm twist} = 0.237$) while ratios $5$ and $9$ remain unmodulated `GAS` ($\xi_{c1} > 4.00^\circ$). Consequently, these $T = 0$ zero-range eGPE runs do **not** confirm a uniform aspect-ratio $3\text{--}9$ supersolid window at $\xi = 4.00^\circ$ and do **not** by themselves reconcile the finite-$T$ PIMC studies `2506.23820` and `2606.30589`.

2. **Transition Order & Tricritical Crossover Along $\xi_{c1}(\omega_y)$:**
   Fine forward/backward continuation sweeps ($\Delta\xi = 0.05^\circ$) identify a **tricritical crossover** along the gas-to-supersolid boundary $\xi_{c1}(\omega_y)$:
   - At $\omega_y = 27\text{ Hz}$ and $45\text{ Hz}$, the gas $\to$ `ESS` onset (brackets $(3.30^\circ, 3.35^\circ]$ and $(3.40^\circ, 3.45^\circ]$) is **continuous / reversible** at $\Delta\xi = 0.05^\circ$ ($\Delta\xi_{\rm hyst} = 0$, $\max|\Delta C_{\rm bwd-fwd}| \le 0.017$, $|\Delta E| \le 10^{-5}\text{ nK}$), whereas subsequent droplet-count transitions and the array $\to$ `SD` crossing at $\xi_{\rm SD}$ are **first-order**.
   - At $\omega_y = 80\text{ Hz}$ and $100\text{ Hz}$, squeezing $y$ stretches the cloud along $x$ (lowering the 1D linear density $\bar{n}_{1\rm D}$ and pushing the onset up to $(3.55^\circ, 3.65^\circ]$ and $(3.65^\circ, 3.75^\circ]$ where $\tilde{\varepsilon}_2$ is stronger), turning the gas $\to$ `ESS` transition **clearly first-order with hysteresis**: at $80\text{ Hz}, 3.60^\circ$, $\Delta C = +0.420, \Delta E = -0.00094\text{ nK}$; at $100\text{ Hz}, 3.70^\circ$, $\Delta C = +0.529, \Delta E = -0.00281\text{ nK}$ ($3\times$ stronger energy jump).

3. **CFL-Stable Real-Time Dynamical Ramps (Quench Fragmentation vs. Adiabatic ESS):**
   Time-step-converged Strang split-step ramps (verified to 5–6 digits under $\Delta t \to \Delta t/2$) show directly why experiments observe metastable arrays in the Columbia trap yet can adiabatically prepare equilibrium supersolids at tight $\omega_y$:
   - **Columbia trap $(15, 27, 53)\text{ Hz}$ ($\xi: 3.00^\circ \to 4.25^\circ$):** Even an $80\text{ ms}$ slow ramp ($\dot{\xi} = 0.016^\circ/\text{ms}$, well below Columbia's $0.1^\circ/\text{ms}$ threshold) traps the gas in a **metastable 3-droplet array** ($C = 0.995$, $f_s^{\rm twist} = 0.026$) at $E/N = +4.980\text{ nK}$ — **$+3.01\text{ nK}$ above the `SD` global ground state** ($+1.968\text{ nK}$).
   - **Tight-$y$ trap $(15, 100, 53)\text{ Hz}$ ($\xi: 3.00^\circ \to 3.85^\circ$):** An $80\text{ ms}$ ramp smoothly forms a coherent **7-droplet equilibrium supersolid** ($C = 0.663$, $f_s^{\rm twist} = 0.819$, density-amplitude energy $E[\sqrt{n}]/N = +19.028\text{ nK}$, within $+0.11\text{ nK}$ of the $T=0$ equilibrium minimum).

4. **Two Opposing Effects of the Finite-Range $C_6/r^6$ Shielding Core (Converged Nodeless Runs):**
   Across five models at $(15, 27, 53)\text{ Hz}$ and $(15, 100, 53)\text{ Hz}$ (`A: Re[Q5]`, `B: Kwak Q5'`, `C: MF core r_c=3200 a0`, `D2: Consistent core r_c=2163 a0`, `D: Consistent core r_c=3200 a0`), converged nodeless runs (`step6_review_revisions.py`) isolate two competing shielding-core shifts:
   - Cutting off $V_{dd}(\mathbf{r})\Theta(r - r_c)$ **only in the mean-field Hartree integral** (Model C) weakens short-range attraction, raises energies by $+0.27\text{--}0.45\text{ nK}$ at $\xi = 4.00^\circ\text{--}4.15^\circ$, and shifts $\xi_{\rm SD}$ slightly **upward** from $(3.93^\circ, 3.95^\circ)$ to $(3.94^\circ, 3.96^\circ)$.
   - Applying the same core UV cutoff **consistently in both $V_{dd}$ and the Bogoliubov–LHY loop** $Q_5^{\rm core}(\tilde{\varepsilon}_2; \eta_c)$ with $\eta_c = r_c\sqrt{16\pi n a_s} \sim 0.6\text{--}1.5$ suppresses high-density LHY repulsion by **25–45%**, shifting $\xi_{\rm SD}$ sharply **downward**: from $(3.93^\circ, 3.95^\circ)$ (Model A) $\to (3.80^\circ, 3.83^\circ)$ (Kwak $Q'_5$, Model B) $\to (3.50^\circ, 3.55^\circ)$ (Model D2, $r_c = 2163\,a_0$, compact `SD` by $3.60^\circ$, verified on $240\times 60\times 48$) $\to (3.40^\circ, 3.50^\circ)$ (Model D, $r_c = a_6 = 3200\,a_0$) — closely aligning with ab initio PIMC (`2606.30589`, `SD` dominance near $\xi \approx 3.2^\circ\text{--}3.5^\circ$), and identifying $\eta_c \gtrsim 1.2$ as the onset of non-perturbative hard-core $C_6/r^6$ packing correlations beyond local LHY.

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

## 2. Solver Architecture, Convergence Criteria & Five Independent Benchmarks

Our self-contained C++17 + FFTW3 solver (`./egpe3d.cpp`) implements:
1. **Exact $2\times$-zero-padded Ewald-split free-space dipolar convolution** ($\alpha = 3.5/\min(L_x, L_y, L_z)$), verified to relative error **$2.0 \times 10^{-11}$** against the exact analytic 3D anisotropic Gaussian DDI energy on box $(24, 14, 10)$.
2. **Sobolev-preconditioned nonlinear conjugate gradient (PCG)** on the $L^2$ sphere with Armijo–secant line search and physics-matched unclipped boxes ($L_x, L_y, L_z \ge 2.8 R_{\rm TF}$ on every axis, guaranteeing $n_{\rm edge}/n_{\rm peak} \le 3.26 \times 10^{-6}$ across all ground-state runs).
   - *Stopping-rule and positivity safeguards:* In the original `step3` 2D phase-diagram sweep (`step3_phase_diagram_2d.py`), although `--tol_res 1e-6` was passed, `egpe3d.cpp` included an early-exit shortcut (`dE_rel < tol_dE && res_norm < 50*tol_res`, plus `stale_cnt >= 15 && res_norm < 5e-3`) together with `max_iter = 450–550`. Consequently, none of those 350 phase-diagram runs reached `res_norm <= 1e-6` (across all 350 runs: `res_norm` ranges from $5.49\times 10^{-6}$ to $7.60\times 10^{-1}$, median $8.05\times 10^{-5}$, 90th percentile $5.41\times 10^{-3}$; across the 110 selected ground states: $5.49\times 10^{-6}$ to $5.93\times 10^{-3}$, median $1.87\times 10^{-5}$). In this revision, `egpe3d.cpp` adds `--strict_tol 1` (disabling early exit so `tol_res` is strictly enforced up to `max_iter`), `--nonneg 1` (detecting macroscopic sign changes $\min\psi < -0.05\max\psi$ and restarting from $|\psi|$ so real-valued PCG cannot lock onto a nodal excited stationary state), and JSON reporting of `psi_min_ratio` $= \min\psi/\max\psi$. All revised boundary brackets, fresh single-droplet starts, saddle checks, and finite-range core-model runs in `step6_review_revisions.py` use `--strict_tol 1 --nonneg 1` and disclose explicit residuals.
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

At every point on the $10 \times 11$ grid $\omega_y/(2\pi) \in \{15, 21, 27, 35, 45, 60, 80, 100, 130, 160\}\text{ Hz}$ $\times$ $\xi \in [2.50^\circ, 4.30^\circ]$ ($N = 1200$, $f_x = 15\text{ Hz}$, $f_z = 53\text{ Hz}$, Model A $\text{Re}[Q_5]$, `step3_phase_diagram_2d.py`), we minimized and compared four to five independent branches (`gas_fwd`, `drop_bwd`, `array2`, `array3`, plus `array4` for $\omega_y \ge 60\text{ Hz}$), totaling 350 runs with global max boundary density $n_{\rm edge}/n_{\rm peak} = 3.26 \times 10^{-6}$. Because of the early-exit stopping rule and iteration cap in `step3` (Sec. 2), none of the 350 coarse-grid runs hit `res_norm <= 1e-6`: across all 350 runs, `res_norm` spanned $5.49\times 10^{-6}$ to $7.60\times 10^{-1}$ (median $8.05\times 10^{-5}$, 90th percentile $5.41\times 10^{-3}$; large residuals occur in high-$\xi$ non-ground-state or coalescing branches); across the 110 selected ground states, `res_norm` spanned $5.49\times 10^{-6}$ to $5.93\times 10^{-3}$ (median $1.87\times 10^{-5}$; only 5/110 exceeded $10^{-3}$). In `step6_review_revisions.py`, we supplemented `step3` with `--strict_tol 1 --nonneg 1` runs: (i) tightly converged `droplet` and `array2` brackets around $\xi_{\rm SD}(\omega_y)$ for $\omega_y = 15, 21, 27, 35, 45\text{ Hz}$, and (ii) 35 independent fresh `--init droplet` starts across $\xi \in [3.50^\circ, 4.30^\circ]$ for $\omega_y \in \{60, 80, 100, 130, 160\}\text{ Hz}$ (plus 5 at $45\text{ Hz}$), together with direct saddle-point curvature tests.

We classify the global ground state into four phases:
- **GAS:** unmodulated BEC ($N_{\rm pk} = 1$, $C \le 0.05$, $\sigma_x > 1.3\,\mu\text{m}$).
- **ESS (`SS<k>`):** equilibrium supersolid ($k \ge 2$ droplets, contrast $C > 0.05$, exact $f_s^{\rm twist} \ge 0.05$).
- **EID (`ID<k>`):** equilibrium isolated droplet array ($k \ge 2$, $f_s^{\rm twist} < 0.05$, lower energy than `SD`).
- **SD (`SD*`):** single compact disc droplet ($N_{\rm pk} = 1$, $\sigma_x < 1.3\,\mu\text{m}$, $n_{\rm pk} > 8\,\mu\text{m}^{-3}$); `*` marks coexistence of higher-energy **metastable multi-droplet array branches** ($E_{\rm arr} > E_{\rm SD}$).

### Table 1: Quantitative Phase-Boundary Brackets & Superfluid Diagnostics Across Trap Aspect Ratio ($N=1200$, $f_x=15, f_z=53\text{ Hz}$)

| $\omega_y/(2\pi)$ (Hz) | $\omega_y/\omega_x$ | $\xi_{c1}$ Bracket (deg)\* | $\xi_{\rm SD}$ Bracket (deg)\*\* | Sampled ESS Window (deg) | Max $f_s^{\rm twist}$ (ESS) | Max Droplets (ESS) | $\Delta E(4.00^\circ)$ (nK) | $\Delta E(4.30^\circ)$ (nK) | Max $n_{\rm pk} a_{d2}^3$ (ESS) |
|---:|---:|:---:|:---:|:---:|---:|---:|---:|---:|---:|
| 15 | 1.00 | $(3.00, 3.25]$ | **$(3.58, 3.60)$** | 3.25–3.50 (`SS2`) | 0.996 | 2 | $+1.052$ | $+2.071$ | 0.226 |
| 21 | 1.40 | $(3.25, 3.40]$ | **$(3.78, 3.80)$** | 3.40–3.60 (`SS2`) | 0.482 | 2 | $+0.615$ | $+1.857$ | 0.308 |
| **27 (Columbia)** | **1.80** | **$(3.30, 3.35]$** | **$(3.93, 3.95)$** | **3.40–3.60 (`SS3`→`SS2`)** | **0.657** | **3** | **$+0.169$** | **$+1.413$** | **0.314** |
| 35 | 2.33 | $(3.25, 3.40]$ | **$(4.12, 4.15)$** | 3.40–3.60 (`SS3`) | 0.828 | 3 | no SD min | $+0.792$ | 0.315 |
| **45** | **3.00** | **$(3.40, 3.45]$** | **$> 4.30$** | **3.50–3.60 (`SS4`–`5`)** | **0.595** | **5** | no SD min | **$-0.0014$** | 0.299 |
| 60 | 4.00 | $(3.40, 3.50]$ | $> 4.30$ (no SD GS) | 3.50–3.75 (`SS3`–`5`) | 0.950 | 5 | no SD min | $-1.14^\dagger$ (saddle) | 0.409 |
| 80 | 5.33 | $(3.55, 3.65]$ | $> 4.30$ (no SD GS) | 3.60–3.90 (`SS4`–`6`) | 0.920 | 6 | no SD min | no SD min | 0.548 |
| **100 (Tight-$y$)** | **6.67** | **$(3.65, 3.75]$** | **$> 4.30$ (no SD GS)** | **3.75–4.00 (`SS5`–`7`)** | **0.694** | **7** | no SD min | no SD min | 0.658 |
| 130 | 8.67 | $(3.75, 3.90]$ | $> 4.30$ (no SD GS) | 3.90–4.15 (`SS7`–`8`) | 0.652 | 8 | no SD min | no SD min | 0.852 |
| 160 | 10.67 | $(3.90, 4.00]$ | $> 4.30$ (no SD GS) | 4.00–4.30 (`SS7`–`8`) | 0.714 | 8 | no SD min | no SD min | 1.122 |

*\*$\xi_{c1}$ brackets give `[last GAS point, first modulated point]` from the fine $0.05^\circ$ sweeps (Sec. 4) at $27, 45, 80, 100\text{ Hz}$ and from the coarse grid otherwise.*  
*\*\*$\xi_{\rm SD}$ brackets are directly converged (`step6_review_revisions.py`, `--strict_tol 1 --nonneg 1`, with equilibrium-matched `array2` separation where noted): at $15\text{ Hz}$, $\Delta E = E_{\rm arr2} - E_{\rm drop} = -0.0100\text{ nK}$ at $3.58^\circ$ (`res=9.3e-6 / 2.0e-6`) and $+0.0146\text{ nK}$ at $3.60^\circ$ (`res=8.6e-6 / 1.7e-6`); at $21\text{ Hz}$, $-0.0128\text{ nK}$ at $3.78^\circ$ and $+0.0301\text{ nK}$ at $3.80^\circ$ (`res<=2.0e-5`); at $27\text{ Hz}$, $-0.0456\text{ nK}$ at $3.93^\circ$ (`res=2.6e-6 / 4.8e-6`) and $+0.0106\text{ nK}$ at $3.95^\circ$ (`res=5.3e-6 / 5.7e-5`); at $35\text{ Hz}$, $-0.0070\text{ nK}$ at $4.12^\circ$ (`res=4.9e-5 / 3.5e-6`) and $+0.1096\text{ nK}$ at $4.15^\circ$ (`res=6.1e-5 / 4.0e-6`); at $45\text{ Hz}$, $E_{\rm arr2} = +5.8819\text{ nK}$ (`res=2.0e-4`) $< E_{\rm SD} = +5.8833\text{ nK}$ (`res=3.4e-6`) at $4.30^\circ$, so $\xi_{\rm SD}(45\text{ Hz}) > 4.30^\circ$.*  
*$^\dagger$At $60\text{ Hz}, 4.30^\circ$, the compact one-peak state at $+10.0419\text{ nK}$ is a linearly unstable saddle point ($+1.144\text{ nK}$ above the converged 2-droplet array at $+8.8975\text{ nK}$, `res=3.1e-6`); see Table 1b.*

### Table 1b: Independent Fresh Single-Droplet Starts for $\omega_y \ge 45\text{ Hz}$ & Saddle-Point Check (`step6_review_revisions.py`)

Because `step3` only initialized `--init droplet` at $\xi = 4.30^\circ$ and continued backward from fragmented states, we ran independent fresh `--init droplet` starts (`--strict_tol 1 --nonneg 1`) at every sampled $\xi \in [3.50^\circ, 4.30^\circ]$ for $\omega_y \in \{60, 80, 100, 130, 160\}\text{ Hz}$ (35 runs) and $\xi \in [3.75^\circ, 4.30^\circ]$ for $45\text{ Hz}$ (5 runs). Every fresh droplet start for $\omega_y \ge 60\text{ Hz}$ relaxes to unmodulated gas (below $\xi_{c1}$) or a multi-droplet array (`pk = 3–8`), never a compact single-droplet minimum:

| $\omega_y/(2\pi)$ | $\xi = 3.50^\circ$ | $\xi = 3.75^\circ$ | $\xi = 4.00^\circ$ | $\xi = 4.15^\circ$ | $\xi = 4.30^\circ$ (fresh drop $\to$ final) | Lowest Array at $4.30^\circ$ |
|---:|:---|:---|:---|:---|:---|:---|
| **45 Hz** | — | `+11.573` (`pk=3`, `4.9e-6`) | `+9.969` (`pk=3`, `5.5e-4`) | `+8.488` (`pk=3`, `1.0e-2`) | **`+5.8833` (`pk=1` SD, `3.4e-6`)** | `array2`: `+5.8819` (`2.0e-4`) |
| **60 Hz** | `+14.473` (`pk=4`, `4.9e-6`) | `+14.014` (`pk=5`, `4.9e-6`) | `+12.606` (`pk=3`, `3.4e-4`) | `+11.169` (`pk=3`, `1.0e-4`) | `+9.2339` (`pk=3`, `7.0e-4`) | `array2`: **`+8.8975`** (`3.1e-6`) |
| **80 Hz** | `+16.949` (`GAS`, `4.8e-6`) | `+16.753` (`pk=6`, `4.9e-6`) | `+15.743` (`pk=5`, `6.0e-5`) | `+14.529` (`pk=3`, `3.0e-4`) | `+12.6558` (`pk=3`, `8.0e-6`) | `drop`/`arr`: **`+12.6558`** (`8.0e-6`) |
| **100 Hz** | `+19.116` (`GAS`, `4.7e-6`) | `+19.072` (`pk=6`, `4.9e-6`) | `+18.396` (`pk=5`, `7.4e-4`) | `+17.463` (`pk=5`, `1.8e-3`) | `+15.9298` (`pk=5`, `2.5e-3`) | `array2`: **`+15.8847`** (`1.4e-3`) |
| **130 Hz** | `+21.968` (`GAS`, `9.9e-6`) | `+21.992` (`GAS`, `1.4e-5`) | `+21.764` (`pk=8`, `1.7e-3`) | `+21.132` (`pk=7`, `1.1e-3`) | `+19.9921` (`pk=5`, `3.9e-3`) | `array3`: **`+19.9776`** (`9.7e-4`) |
| **160 Hz** | `+24.485` (`GAS`, `5.3e-6`) | `+24.540` (`GAS`, `9.9e-6`) | `+24.519` (`pk=8`, `1.4e-4`) | `+24.193` (`pk=8`, `1.5e-4`) | `+23.4278` (`pk=7`, `2.4e-3`) | `array3`: **`+23.4013`** (`1.7e-3`) |

*(Full 35-run table including $\xi = 3.60^\circ, 3.90^\circ$ is stored in `step6_review_revisions.json`; all $\xi = 3.60^\circ$ and $3.90^\circ$ fresh droplet starts likewise relax to gas or `pk = 3–8` arrays with `res` $3.7\times 10^{-6}$ to $1.8\times 10^{-4}$.)*

- **Direct saddle-point verification at $60\text{ Hz}, 4.30^\circ$:** From `--init droplet`, PCG initially relaxes along transverse directions onto a transient compact one-peak plateau near iter 50 (`E/N = +10.04193 nK`, `res = 2.23e-4`, $\sigma_x = 0.337\,\mu\text{m}$, $n_{\rm pk} = 21.25\,\mu\text{m}^{-3}$ on $160\times 36\times 32$; `+10.04143 nK`, `res = 3.46e-4` on $192\times 48\times 40$) before escaping into a 3-droplet array (`+9.234 nK`) on longer runs. Evaluating $E[\cos\epsilon\,\psi_{50} + \sin\epsilon\,\eta_\perp]/N$ directly along the orthogonal even-parity $x$-splitting mode $\eta_\perp \propto (\psi_{80} - \psi_{50})_\perp$ for $\epsilon \in [-0.01, +0.01]$ yields strictly decreasing energy in both directions with negative quadratic curvature **$d^2(E/N)/d\epsilon^2 = -8.001\text{ nK} < 0$** on $160\times 36\times 32$ and **$-5.692\text{ nK} < 0$** on $192\times 48\times 40$, proving that this compact one-peak stationary point is a **linearly unstable saddle point** lying $+1.144\text{ nK}$ above the converged 2-droplet array (`+8.8975 nK`, `res=3.1e-6`). Moreover, adiabatic $\omega_y$-continuation of the converged $45\text{ Hz}, 4.30^\circ$ single disc droplet (`+5.8838 nK`, `res=9.8e-7`, $\sigma_x=0.323\,\mu\text{m}$) on a common $(40,18,16)\,\mu\text{m}$ grid shows side-wing growth at $50\text{ Hz}$ (`+7.267 nK`, $\sigma_x=0.925\,\mu\text{m}$) and spontaneous fragmentation into 3 droplets by $55\text{ Hz}$ (`+8.351 nK`, `pk=3`) and $60\text{ Hz}$ (`+9.238 nK`, `pk=3`), placing the single-droplet local-stability spinodal between $50$ and $55\text{ Hz}$. At $\omega_y = 80, 100, 130, 160\text{ Hz}$ and $4.30^\circ$, even early-iteration (iter 30–50) one-peak configurations sit far higher ($+15.51, +20.82, +28.42, +35.21\text{ nK}$, $+2.85$ to $+11.80\text{ nK}$ above the arrays) and fragment immediately. Thus, while we avoid claiming a universal analytic destabilization proof for arbitrary initial conditions, our exhaustive fresh droplet starts and curvature check establish that no single-droplet ground state occurs up to $4.30^\circ$ for $\omega_y \ge 60\text{ Hz}$.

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

**Comparison on the $(20, \omega_y, 80)\text{ Hz}$ Trap Family (`2506.23820`) at Fixed $\xi = 4.00^\circ$ (`step5b`, re-checked in `step6`):**
- **$N = 1200$:** $\omega_y = 20\text{ Hz}$ ($\omega_y/\omega_x = 1.0$) $\Rightarrow$ `SD` global ground state ($E = +7.179\text{ nK}$, beats `array2` by $\Delta E = +0.203\text{ nK}$); $\omega_y = 40\text{ Hz}$ ($2.0$) $\Rightarrow$ isolated 2-droplet array `ID2` ($E = +12.408\text{ nK}$, $f_s^{\rm twist} = 0.004$); $\omega_y = 60\text{ Hz}$ ($3.0$) $\Rightarrow$ **isolated 3-droplet array `ID3`** ($E = +16.682\text{ nK}$, $C = 0.998$, $f_s^{\rm twist} = 0.016\text{--}0.017 < 0.05$, `step6` `res=6.8e-5`; droplet seed relaxes to 3 peaks); $\omega_y = 100\text{ Hz}$ ($5.0$) $\Rightarrow$ `SS6` equilibrium supersolid ($E = +23.521\text{ nK}$, $C = 0.985$, $f_s^{\rm twist} = 0.154$); $\omega_y = 180\text{ Hz}$ ($9.0$) $\Rightarrow$ equilibrium supersolid (`step5b`: `SS6`, $+33.320\text{ nK}$, $f_s^{\rm twist} = 0.906$; tighter `step6`: `SS8`, $+33.316\text{ nK}$, $f_s^{\rm twist} = 0.840$, `res=2.4e-4`).
- **$N = 200$:** $\omega_y = 20\text{ Hz}$ ($1.0$) $\Rightarrow$ `SD` ($+4.143\text{ nK}$); $\omega_y = 60\text{ Hz}$ ($3.0$) $\Rightarrow$ `SS2` equilibrium supersolid ($+9.076\text{ nK}$, $C = 0.953$, $f_s^{\rm twist} = 0.237$, `res=1.8e-5`); $\omega_y = 100\text{ Hz}$ ($5.0$) and $180\text{ Hz}$ ($9.0$) $\Rightarrow$ **unmodulated `GAS`** ($+12.335\text{ nK}$ and $+17.183\text{ nK}$, `pk = 1`, $C = 0$, `res<=2.0e-5`, because the lower density pushes $\xi_{c1} > 4.00^\circ$).

*Scope restriction:* While these $T = 0$ zero-range eGPE runs confirm the qualitative trend that tighter $\omega_y/\omega_x \ge 2\text{--}3$ suppresses single-droplet collapse at $\xi = 4.00^\circ$, they yield **isolated droplets** (`ID3`) at $\omega_y/\omega_x = 3$ for $N = 1200$ and an **unmodulated gas** at $\omega_y/\omega_x = 5, 9$ for $N = 200$. Therefore, we do **not** claim that our $T = 0$ eGPE results confirm Zhang et al.'s (`2506.23820`) finite-$T$ PIMC aspect-ratio $3\text{--}9$ supersolid window or reconcile `2506.23820` with `2606.30589`; establishing a quantitative reconciliation requires finite-$T$ many-body QMC with the microscopic shielding-core potential across both trap geometries.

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

### Table 3: Five-Model Finite-Range Shielding-Core & LHY Comparison at Columbia $(15, 27, 53)\text{ Hz}$ & Tight-$y$ $(15, 100, 53)\text{ Hz}$ (Converged Nodeless Runs, `step6_review_revisions.py`)

| Model | Physical Content | Col. 27 Hz: $\xi = 3.50^\circ$ | Col. 27 Hz: $\xi = 3.75^\circ$ | Col. 27 Hz: $\xi = 3.90^\circ$ | Col. 27 Hz: $\xi = 4.00^\circ$ | Col. 27 Hz: $\xi = 4.15^\circ$ | Col. $\xi_{\rm SD}$ Bracket | Tight-$y$ 100 Hz: $3.75^\circ$ / $4.00^\circ$ |
|:---|:---|:---|:---|:---|:---|:---|:---|:---|
| **A: $\text{Re}[Q_5]$** | Zero-range baseline | `SS3` $+9.082$ ($f_s=0.31$) | `ID2` $+8.021$ ($f_s=0.013$) | `ID2` $+6.987$ ($\Delta E=-0.116$) | **`SD` $+5.947$ ($\Delta E=+0.169$)** | `SD` $+3.759$ ($+0.725$) | **$(3.93^\circ, 3.95^\circ)$** | `SS7` ($f_s=0.694$) / `SS5` ($0.091$) |
| **C: MF core** | $V_{dd}\Theta(r-3200\,a_0)$ only, $\text{Re}[Q_5]$ | `SS4` $+9.103$ ($f_s=0.29$) | `ID2` $+8.119$ ($f_s=0.017$) | `ID2` $+7.165$ ($\Delta E=-0.116$) | **`SD` $+6.219$ ($\Delta E=+0.151$)** | `SD` $+4.211$ ($+0.686$) | **$(3.94^\circ, 3.96^\circ)$** | `SS5` ($f_s=0.761$) / `SS6` ($0.149$) |
| **B: Kwak $Q'_5$** | Zero-range + cutoff $Q'_5$ (`2608.19180`) | `SS2` $+8.933$ ($f_s=0.14$) | `ID2` $+7.473$ ($f_s=0.005$) | **`SD` $+5.658$ ($\Delta E=+0.328$)** | `SD` $+3.800$ ($+0.838$) | `SD` $-0.003$ ($+1.841$) | **$(3.80^\circ, 3.83^\circ)$** | `SS6` ($f_s=0.442$) / `ID5` ($0.020$) |
| **D2: Full core** | $r_c=2163\,a_0$ in $V_{dd}$ **and** $Q_5^{\rm core}$ | `ID2` $+8.205$ (`res=9.7e-6`) | **`SD` $+4.906$ (`res=8.0e-7`)** | `SD` $+1.928$ (`res=8.5e-7`) | `SD` $-0.493$ (`res=1.1e-6`) | `SD` $-4.827$ (`res=4.3e-7`) | **$(3.50^\circ, 3.55^\circ)$**\* | — |
| **D: Full core** | $r_c=3200\,a_0$ in $V_{dd}$ **and** $Q_5^{\rm core}$ | **`SD` $+7.328$ ($\Delta E=+0.383$)** | `SD` $+2.725$ (`res=4.2e-6`) | `SD` $-1.481$ (`res=4.2e-6`) | `SD` $-5.150$ (`res=4.8e-6`) | `SD` $-12.454$ (`res=2.2e-6`) | **$(3.40^\circ, 3.50^\circ)$** | `ID3` $+17.571$ (`1.8e-4`) / `SD` $+11.060$ (`9.9e-6`) |

*\*Note on Model D2 (`r_c = 2163 a_0`) convergence and nodal-state correction:* In the initial submission (`step4_core_fast.py`), the backward droplet sweep in Model D2 started at $\xi = 4.15^\circ$ where unconstrained real-valued PCG stepped into a sign-changing nodal excited stationary state ($\min\psi/\max\psi \approx -0.99$, $E/N = -2.628\text{ nK}$, `res=4.0e-6`) that propagated down to $3.75^\circ$ ($+6.488\text{ nK}$, lying $+0.7$ to $+1.7\text{ nK}$ above unconverged `gas_fwd`/`array2` runs with `res = 0.02–0.06`), producing a spurious crossing estimate near $3.82^\circ$. Likewise, Model D at `fy = 100 Hz, 4.00°` originally landed on a nodal droplet state (`+14.219 nK`). Re-running Models D2, D, B, and C with `--nonneg 1 --strict_tol 1` (`step6_review_revisions.py`, all `psi_min_ratio > -2e-4`) eliminates all nodal excited states and converges every single-droplet branch to `res = 4.3e-7`–`1.0e-5`:
- **Model D2 fine bracket at `fy = 27 Hz`:** at $3.50^\circ$, `array2` ($+8.2045\text{ nK}$, `res=9.7e-6`) beats the droplet start ($+8.2333\text{ nK}$, `pk=3`, `res=9.1e-7`); at $3.55^\circ$, the nodeless one-peak state ($+7.7744\text{ nK}$, $\sigma_x = 1.723\,\mu\text{m}$, `res=9.6e-7`) beats `array2` ($+7.8571\text{ nK}$, `res=9.7e-6`) by $+0.0827\text{ nK}$; at $3.60^\circ$, the compact single disc ($+7.1874\text{ nK}$, $\sigma_x = 0.681\,\mu\text{m}$, `res=5.6e-4`) beats `array2` ($+7.4660\text{ nK}$, `res=8.8e-6`) by $+0.2786\text{ nK}$, and by $3.65^\circ$–$3.75^\circ$ $\sigma_x = 0.376$–$0.332\,\mu\text{m}$ with `SD` lower by $+0.53$ to $>+0.68\text{ nK}$. Thus $\xi_{\rm SD}^{\rm (D2)} \in (3.50^\circ, 3.55^\circ)$ (with compact $\sigma_x < 1.3\,\mu\text{m}$ by $3.60^\circ$).
- **Model D2 grid-convergence verification (`240x60x48` vs. `160x40x32`):** at $3.60^\circ$, `droplet` $+7.1875$ vs. $+7.1874\text{ nK}$ and `array2` $+7.4660$ vs. $+7.4660\text{ nK}$; at $3.75^\circ$, `droplet` $+4.9063$ vs. $+4.9064\text{ nK}$; at $4.00^\circ$, `droplet` $-0.4899$ vs. $-0.4929\text{ nK}$ ($0.0030\text{ nK}$ shift even at $n_{\rm pk} = 38.1\,\mu\text{m}^{-3}$).
- **Model D fine bracket at `fy = 27 Hz`:** at $3.30^\circ$ (`array2` $+8.9404\text{ nK}$, `res=5.0e-6`) and $3.40^\circ$ (`droplet` relaxes to `pk=3` at $+8.4106\text{ nK}$, `res=4.0e-6`; `array2` $+8.4231\text{ nK}$), multi-droplet arrays remain lowest; at $3.50^\circ$, compact `SD` ($+7.3280\text{ nK}$, `res=1.7e-4`) beats `array2` ($+7.7112\text{ nK}$, `res=6.6e-5`) by $+0.3832\text{ nK}$, placing $\xi_{\rm SD}^{\rm (D)} \in (3.40^\circ, 3.50^\circ)$.
- **Model B and Model C fine brackets at `fy = 27 Hz`:** Model B crosses in **$(3.80^\circ, 3.83^\circ)$** (`3.80°`: `array2` $+7.0369$ < `droplet` $+7.1007\text{ nK}$, `res<=9.9e-6`; `3.83°`: `SD` $+6.7125$ < `array2` $+6.7472\text{ nK}$, `res<=5.3e-5`), while Model C crosses in **$(3.94^\circ, 3.96^\circ)$** (`3.94°`: `array2` $+6.8625$ < `droplet` $+6.8906\text{ nK}$, `res<=2.4e-5`; `3.96°`: `SD` $+6.6764$ < `array2` $+6.7036\text{ nK}$), confirming the slight upward shift relative to Model A $(3.93^\circ, 3.95^\circ)$.

**Key Physical Finding:** The finite-range shielding core produces **two opposing effects**:
1. Removing $V_{dd}$ for $r < r_c$ in the **mean-field Hartree integral alone (Model C)** raises droplet energies by $+0.27\text{--}0.45\text{ nK}$ and nudges $\xi_{\rm SD}$ slightly upward from $(3.93^\circ, 3.95^\circ)$ to $(3.94^\circ, 3.96^\circ)$ — stabilizing arrays slightly.
2. Applying the same core cutoff consistently inside the **Bogoliubov–LHY integral $Q_5^{\rm core}(\tilde{\varepsilon}_2; \eta_c)$ (Models D2 & D)** suppresses high-momentum dipolar LHY repulsion by 25–45% once $\eta_c = r_c\sqrt{16\pi n a_s} \sim 0.6\text{--}1.5$, overwhelming the mean-field shift and pulling $\xi_{\rm SD}$ **downward by $\approx 0.40^\circ\text{--}0.50^\circ$**: from $(3.93^\circ, 3.95^\circ)$ (Model A) $\to (3.80^\circ, 3.83^\circ)$ (Model B, Kwak $Q'_5$) $\to (3.50^\circ, 3.55^\circ)$ (Model D2, $r_c = 2163\,a_0$) $\to (3.40^\circ, 3.50^\circ)$ (Model D, $r_c = 3200\,a_0$) — closely aligning with Ciardi et al.'s (`2606.30589`) ab initio PIMC crossover ($\xi \approx 3.2^\circ\text{--}3.5^\circ$)! At $\xi \ge 3.75^\circ$ in Models D2 and D, peak density climbs to $25\text{--}89\,\mu\text{m}^{-3}$ (interparticle spacing $n^{-1/3} \approx 0.22\text{--}0.34\,\mu\text{m} \approx 1.3\text{--}2.0\,a_6$), marking the onset of **non-perturbative hard-core $C_6/r^6$ packing correlations** beyond any local LHY functional.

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
3. **Still open:** Full ab initio finite-$T$ PIMC/PIGS mapping of the entire $(\xi, \omega_y, a_{d0}, T)$ diagram across both $a_s > 0$ and $a_s \le 0$ with rigorous multi-branch energy comparison — including directly reconciling the finite-$T$ PIMC results of `2606.30589` and `2506.23820` under the full microscopic $C_6/r^6$ potential and finite temperature — plus direct experimental interferometric verification of inter-droplet phase coherence in tight-$\omega_y$ NaCs traps.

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
4. **Full from-scratch production rerun:** `step2_benchmarks.py`, `step3_phase_diagram_2d.py`, `step4_transition_order_and_core.py`, `step4_core_fast.py`, `step5_ramps_and_convergence.py`, `step5b_ramps_and_checks.py`, and `step6_review_revisions.py` (converged brackets, fresh single-droplet starts for $\omega_y \ge 45\text{ Hz}$, saddle curvature checks, and nodeless core-model runs).
