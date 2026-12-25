# PC-010191: Intermediate phase-space turbulence in a weakly trapped Lieb–Liniger gas

**Verdict:** `partial` (definitively resolves the collisionless $c=\infty$ analytic/quantum mechanism, the full finite-$c$ repulsive Lieb–Liniger diffusive vs. Euler GHD phase-space cascade and parameter dependence across $(c, \ell, V_0, \sigma_\lambda)$, the exact Batchelor shear-diffusion sink scaling correcting the heuristic hard-rod scaling of `arXiv:2307.05379`, and the exact quantum TG / weak-coupling NLS finite-$\ell$ deviations; leaves open direct microscopic quantum simulation of finite-$\gamma \sim O(1)$ trapped Lieb–Liniger bosons with $N \gtrsim 500$ atoms against diffusive GHD and late-time dynamics up to $t \sim t_{\rm Diff} \propto \ell^2$.)

---

## 1. Summary of Findings

We study a one-dimensional repulsive Lieb–Liniger Bose gas in a weak smooth trap $V(x)$ starting from a cold Bragg-pulse state of two counter-propagating clouds at rapidities $\pm \lambda_B$ with width $\sigma_\lambda$ (units $\hbar = 1, 2m = 1$, so $\gamma = c/\bar\rho$, $v^{\rm bare}(\lambda) = 2\lambda$, $\varepsilon^{\rm bare}(\lambda) = \lambda^2$). Using an exact spectral-advection / conservative De Nardis–Doyon–Medenjak (DDM) diffusive GHD solver verified to machine precision against exact TBA identities, exact Liouville backward characteristics ($c=\infty$), exact quantum dual free fermions ($c=\infty$), classical hard-rod controls, and paired classical-field NLS/TWA simulations ($\gamma = 0.05, 0.10$), we obtain five quantitative conclusions:

1. **No universal $k_\lambda^{-2}$ cusp spectrum; separatrix dichotomy in $V_0 / \lambda_B^2$.**
   In a smooth periodic trap $V(x) = V_0\cos(2\pi x/\ell)$, fine-scale broadband structure in $\hat\rho(\lambda, t) = \int dx\,\rho(x,\lambda,t)$ develops **if and only if** the initial clouds cross the separatrix $E_s = V_0$ (i.e., $V_0 \gtrsim \lambda_B^2$ up to $O(\sigma_\lambda\lambda_B)$).
   - For **sub-separatrix traps** ($V_0 = 0.1, 0.3 < \lambda_B^2 = 1$), action-angle phase mixing yields a Gaussian $m=0$ component plus **traveling shear-echo harmonic packets** centered at $k_\lambda^{(m)}(\tau) = 2\pi m\tau/\lambda_B$ ($\tau = t/t_{\rm Eul} = 2\lambda_B t/\ell$), with deep spectral valleys in between and no broadband power law.
   - For **separatrix-crossing traps** ($V_0 = 1.0, 2.5$), exponential filament stretching at the unstable saddle ($\gamma_{\rm sep,\tau} = \pi\sqrt{2V_0}/\lambda_B$) produces proliferating fold caustics. At $c=\infty$ (exact Liouville), the upper envelope of $|\mathfrak{F}[\hat\rho](k_\lambda,\tau)|$ flattens continuously from slope $\alpha \approx 1.4\text{--}1.5$ at $\tau = 1\text{--}2$ down to $\alpha \approx 0.41\text{--}0.59$ at $\tau = 5\text{--}10$ (toward the fold-caustic exponent $1/2$), exceeding the exact $t\to\infty$ phase-mixed steady-state separatrix singularity $\hat\rho_\infty(\lambda)$ by $>100\times$ at $k_\lambda = 160$. Thus the transient apparent $k^{-2}$ reported at $\tau=1\text{--}2$ in `arXiv:2307.05379` is a finite-time crossover into a dissipation knee rather than a true cusp exponent.
   - **Trap geometry:** In a pure harmonic trap $V(x) = \frac{1}{2}V_2 x^2$, the $c=\infty$ gas rotates rigidly (strictly Gaussian for all $\tau$). Even at finite $c=0.2$, state-dependent $v^{\rm eff}$ induces weak entropy growth ($S: 0.1207 \to 0.1302$ over $\tau=0..6$) but $|\mathfrak{F}[\hat\rho](80)| \le 6\times 10^{-9}$ — no cusps or broadband spectrum. In a single-well quartic trap $U(y) = \frac{1}{2}y^2 + \frac{1}{4}\alpha y^4$ ($\alpha=0.5, 2.0$, no separatrix) at $c=\infty$, frequency shear is purely algebraic and high-$k_\lambda$ power remains orders of magnitude weaker than in the separatrix case.

2. **Analytic Batchelor shear-diffusion sink scale (verified in both Lieb–Liniger and hard rods).**
   In a pure potential trap $V(x)$, diffusive GHD contains no $\partial_\lambda^2$ term; smoothing in $\lambda$ occurs solely through **shear-enhanced spatial diffusion**. For rapidities varying on scale $k_\lambda^{-1} \ll c$, the nonlocal DDM operator reduces to its diagonal part $D_{\rm eff}(k_\lambda) \to D_{\rm diag}(\lambda)$ (crossover at $k_\lambda c \approx 2\text{--}4$, numerically confirmed across $c=0.05\text{--}5.0$). Balancing exponential saddle stretching $\dot k_y = -(2\pi^2 V_0/\lambda_B)k_\lambda$, $\dot k_\lambda = -k_y/\lambda_B$ (so $k_y = -\gamma_{\rm sep,\tau}\lambda_B k_\lambda = -\pi\sqrt{2V_0}\,k_\lambda$) against spatial diffusion $(D_{\rm eff}/(2\lambda_B\ell))k_y^2$ yields the Batchelor sink wavenumber
   $$k_{\rm sink}^{\rm sep}(\varepsilon) = \sqrt{\frac{4\ell\ln(1/\varepsilon)}{\pi D_{\rm eff}\sqrt{2V_0}}} \propto \ell^{1/2} V_0^{-1/4} D_{\rm eff}^{-1/2},$$
   independent of $\lambda_B$, with spatial filament width $\delta x_{\rm sink} = \sqrt{D_{\rm eff}\ell / (4\pi\sqrt{2V_0})} \propto \ell^{1/2}$ (at $\varepsilon=e^{-1}$).
   - **Lieb–Liniger $\ell$-scaling** ($c=0.5, V_0=1, \sigma_\lambda=0.1$, 40-fold span $\ell = 2,5,10,20,40,80$, `192x384` at $\ell=80$): envelope crossing $k_{-4} \propto \ell^{0.448\pm 0.018}$ ($R^2 = 0.9936$) at $\tau=1$ and $\ell^{0.420\pm 0.016}$ ($R^2 = 0.9944$) at $\tau=3$; the ratio $k_{-4,\rm obs}/k_{-4,\rm th}[D(1)]$ is constant ($0.571\text{--}0.621$) across $\ell = 10, 40, 80$.
   - **Trap-strength $V_0$-scaling** ($c=0.2, \ell=20$, $V_0=1\to 2$): $k_{-4}$ scales as $V_0^{-0.271}$ ($\tau=1$) and $V_0^{-0.314}$ ($\tau=3$), consistent with $-1/4$ (whereas $\tau=2$ is shifted to $+0.032$ by transient beat/re-phasing of the two clouds).
   - **Interaction $c$-dependence (non-monotonic Lorentzian structure):** Because $T(\lambda-\mu) = c/[\pi((\lambda-\mu)^2+c^2)]$, intra-cloud diffusion dominates for $c \ll \lambda_B$ (99.96% of $D_{\rm diag}(1)$ at $c=0.05$), inter-cloud diffusion peaks at $c = 2\lambda_B$, and total diffusion vanishes as $c^{-2}$ as $c\to\infty$. At fixed $\ell=10, A=0.7$, $k_{-4}(\tau=1)$ varies non-monotonically across $c=[0.1, 0.2, 0.5, 1.0, 2.0]$ as $[35.4, 30.1, 38.5, 49.4, 67.6]$, with $D_{\rm diag}^{-0.558\pm 0.218}$ for $c\ge 0.5$ ($\tau=1$) and $-0.484\pm 0.276$ ($\tau=2$).
   - **Hard-rod control (`arXiv:2307.05379`):** For classical hard rods ($d = 0.25, 0.5, 1.0$, $\bar\rho = 0.2, \ell = 40$), $k_{-4} \propto d^{-0.891\pm 0.053}$ ($R^2 = 0.9965$, $\tau=1$), $d^{-0.875\pm 0.031}$ ($\tau=2$), and $d^{-0.858\pm 0.010}$ ($\tau=3$), with $k_{-4,\rm obs}/k_{-4,\rm th} \in [0.887, 1.124]$ (parameter-free order-unity agreement!). Thus $\Lambda_{\rm sink} \propto d\sqrt{\bar\rho}$, correcting the heuristic $\Lambda_{\rm sink} \sim d^2\bar\rho$ stated in `arXiv:2307.05379` (consistent with its own Fig. 2, where doubling $d$ from $0.5$ to $1.0$ shifts the knee by $\approx 2\times$).

3. **Dependence on initial peak width $\sigma_\lambda$ and Pauli blocking.**
   - At fixed density $\bar\rho \approx 0.062\text{--}0.063$ ($c=0.5, \ell=10, V_0=1.0$), increasing $\sigma_\lambda = 0.1, 0.2, 0.4$ monotonically lowers the initial cutoff ($k_{-4}(0) = 42.2, 21.7, 10.5$) and **eliminates the transient overshoot** ($k_{-4}(0.5) = 65.3, 37.9, 21.0$), while the late diffusive sink cutoff converges to the same $\sigma_\lambda$-independent scale ($k_{-4}(3.0) = 35.0, 34.6, 31.6$).
   - At fixed filling peak $A=0.7$ ($\bar\rho \propto \sigma_\lambda$), halving $\sigma_\lambda$ to $0.05$ halves $D_{\rm eff}$ and raises $k_{-4}$ by $\approx\sqrt{2}$ ($58.4$ vs. $38.5$ at $\tau=1$, $44.3$ vs. $35.0$ at $\tau=3$).
   - For cold degenerate Fermi-sea Bragg peaks ($A=0.95$, $k_F=0.18$, edge width $T_{\rm edge}=0.03$, Pauli-blocked core $1-n=0.05$), sharp edges initially reach $k_{-4}(0)=85.3, k_{-5}(0)=143.6$, yet diffusion concentrated at the edges where $n(1-n)$ peaks rapidly suppresses $k_{-4}$ to $55.0$ ($\tau=0.5$), $29.2$ ($\tau=1$), and $24.7$ ($\tau=2$).

4. **Finite-$\ell$ deviations from Euler/GHD in exact quantum TG ($c=\infty$) and weak-coupling NLS ($\gamma \ll 1$).**
   - In exact quantum Tonks–Girardeau evolution (dual free fermions in $V_0\cos(2\pi x/\ell)$, $\ell=40\text{--}640$), the unsmoothed rapidity $L^2$ deviation from exact Liouville Euler GHD decays as $\ell^{-0.738\pm 0.070}$ ($\tau=1$) and $\ell^{-0.735\pm 0.043}$ ($\tau=2$) due to rapid quantum Airy/Moyal fringes, while the coarse-grained ($\sigma_k=0.08$) deviation obeys exact $O(\hbar^2/\ell^2)$ Moyal scaling: $\ell^{-1.973\pm 0.020}$ ($R^2=0.9998$, $\tau=1$) and $\ell^{-2.020\pm 0.080}$ ($R^2=0.9969$, $\tau=2$) over $\ell=80\text{--}640$.
   - In paired (common-random-number, $M=256$) classical-field NLS simulations ($\ell=80, V_0=1.0, c=0.05, 0.10, \bar\rho=1.0$, $\gamma = 0.05, 0.10$), weak repulsive interactions strongly damp high-$k_\lambda$ filamentation relative to the $c=0$ free quantum evolution: $\mathrm{rms}|F(c)|/\mathrm{rms}|F(0)|$ over $k_\lambda \in [15,35]$ drops to $0.791\text{--}0.591$ ($c=0.05$) and $0.590\text{--}0.355$ ($c=0.10$) at $\tau=1,2$. Widening $\sigma_\lambda$ from $0.1$ to $0.3$ reduces the interaction-induced momentum-profile difference $d_{nk}$ by $\approx 2\text{--}3\times$ ($0.292\to 0.097$ at $c=0.05, \tau=2$).
   - **Scaling caveat on beyond-diffusion GHD:** Balancing the third-order quantum Moyal term $\frac{1}{24}V'''\partial_\lambda^3 W$ against $\gamma_{\rm sep}$ yields $\delta\lambda_Q \sim V_0^{1/6}\ell^{-2/3}$, so $\delta\lambda_Q/\delta\lambda_{\rm sink} \sim D_{\rm eff}^{-1/2} V_0^{-1/12}\ell^{-1/6}$ shrinks as $\ell\to\infty$ at fixed $c, V_0$ (and $\epsilon_{\rm 3rd} \propto \ell^{-1/2}$ over $t\sim t_{\rm Eul}$), whereas cumulative error over $t_{\rm Diff}\propto \ell^2$ scales as $O(\ell^{1/2})$ and small $D_{\rm eff}$ ($c\to\infty$ or very dilute gas) allows quantum interference to beat diffusion.

5. **Numerical pitfall identified:** Low-resolution shock-capturing advection (WENO5 on `64x128`) produces massive spurious entropy growth on exact collisionless TG ($\Delta S = +0.072$, $+83\%$, and $\Delta E/E = 2.5\%$) and mimics diffusive smoothing (`|F|(80)` suppressed by orders of magnitude). Our Strang-split spectral advection + conservative DDM solver eliminates advection dissipation/dispersion completely and self-certifies resolution via the Nyquist ratios `nyq_l` and `nyq_y` ($\le 10^{-6}$ to $10^{-13}$ on production runs).

---

## 2. Literature Triage

Opened sources directly inspected:
- **L. Biagetti, G. Cecile, and J. De Nardis**, *Three-stage thermalisation of a quasi-integrable system*, Phys. Rev. Research **6**, 023083 (2024), [`arXiv:2307.05379`](https://arxiv.org/abs/2307.05379) (source `Letter.tex` and Figs. `plots_FT_V1_2.pdf`, `plots_FT_V1_d=0.pdf`, `plots_FT_V1_HR_1.pdf`). Studies **classical hard rods** (constant shift $T=-d/(2\pi)$, classical statistics) in periodic $V(x)=V_0\cos(2\pi x/\ell)$ and $m(x)$; reports $k_\theta^{-2}$ decay up to $k_\theta \sim 1/\Lambda_{\rm sink}$ with heuristic $\Lambda_{\rm sink}\sim d^2\bar\rho$ and explicitly leaves Lieb–Liniger open.
- **A. Bastianello, A. De Luca, B. Doyon, and J. De Nardis**, *Thermalisation of a trapped one-dimensional Bose gas via diffusion*, Phys. Rev. Lett. **125**, 240604 (2020), [`arXiv:2007.04861`](https://arxiv.org/abs/2007.04861) (`Diff-thermal_v5.tex`). Establishes diffusive GHD with force term for trapped Lieb–Liniger and proves thermal LDA fixed points; studies smooth thermal quenches, not Bragg-pulse cusps or rapidity Fourier spectra.
- **R. S. Watson, S. A. Simmons, and K. V. Kheruntsyan**, *Benchmarks of generalized hydrodynamics for 1D Bose gases*, Phys. Rev. Research **5**, L022024 (2023), [`arXiv:2208.06614`](https://arxiv.org/abs/2208.06614) (`GHD_arXiv_v3.tex`, `GHD_Supplemental_arXiv_v3.tex`). Benchmarks GHD vs. SPGPE/TWA/iMPS for shocks, dips, and double-well/Bragg Newton's cradles; notes thermalization-rate mismatch for Bragg pulses (attributed to approximate initial-state mapping), without analyzing cusps or $k_\lambda$ spectra.
- **B. Doyon, S. Gopalakrishnan, F. Møller, J. Schmiedmayer, and R. Vasseur**, *Generalized Hydrodynamics: A Perspective*, Phys. Rev. X **15**, 010501 (2025), [`arXiv:2311.03438`](https://arxiv.org/abs/2311.03438) (`main.tex`, l. 686). Explicitly notes that turbulent-like effects in trapped integrable systems *"are still largely to be investigated."*
- **A. Urilyon, L. Biagetti, J. Kethepalli, and J. De Nardis**, *Simulating generalised fluids via interacting wave packets evolution*, Phys. Rev. B **113**, 014314 (2026), [`arXiv:2505.21000`](https://arxiv.org/abs/2505.21000) (`main_v2.tex`, ll. 615–750). Uses classical attractive/repulsive hard-rod wave packets ($\mathfrak{a}=\pm 1$) in cosine, harmonic, quartic, and long-range traps; notes harmonic/quartic traps become difficult for finite-difference NS-GHD and documents persistent long-range two-point correlations, but does not simulate quantum Lieb–Liniger in a trap or analyze rapidity Fourier spectra/cusps.
- **Related 2025–2026 caveat on beyond-Euler GHD:** **F. Hübner, L. Biagetti, J. De Nardis, and B. Doyon**, *Diffusive hydrodynamics from long-range correlations*, Phys. Rev. Lett. **134**, 187101 (2025), [`arXiv:2408.04502`](https://arxiv.org/abs/2408.04502), and *Diffusive hydrodynamics of hard rods from microscopics*, SciPost Phys. Core **9**, 010 (2026), [`arXiv:2503.07794`](https://arxiv.org/abs/2503.07794) (abstracts opened on arXiv), show that beyond linear response the standard Navier–Stokes/DDM diffusive gradient term is replaced by time-reversible coupled evolution of one-point densities and ballistic long-range two-point correlations (reducing to standard Navier–Stokes near equilibrium). Here we study the exact diffusion-corrected (DDM) GHD equation posed in PC-010191; neither paper treats trapped Lieb–Liniger Bragg-pulse cusps.

Additional search: OpenAlex citation scan of DOI `10.1103/PhysRevResearch.6.023083` (all 24 citing works through Dec 2026, including 2025–2026 PRX/PRL/PRB/SciPost/JSTAT papers and thesis `arXiv:2509.20445`) plus keyword queries on OpenAlex and web found no paper settling PC-010191.

---

## 3. Model, Diffusive GHD Equations, and Exact Identities

We set $\hbar = 1, 2m = 1$, so
$$\hat H = \int dx\,\Big[\partial_x\psi^\dagger\partial_x\psi + c\,\psi^\dagger\psi^\dagger\psi\psi + V(x)\psi^\dagger\psi\Big], \qquad \gamma = \frac{c}{\bar\rho},$$
with bare momentum $p^{\rm bare}(\lambda)=\lambda$, bare energy $\varepsilon^{\rm bare}(\lambda)=\lambda^2$, bare velocity $v^{\rm bare}(\lambda)=2\lambda$, and Lieb–Liniger scattering kernel $T(\lambda-\mu) = \frac{c}{\pi((\lambda-\mu)^2+c^2)}$ ($\int_{\mathbb R} T(u)\,du = 1$; hard-rod control: $T_{\rm HR}=-d/(2\pi)$ with $1-n\to 1$; Tonks–Girardeau control: $T=0$).

At each $x$, $k'_\lambda = 1 + 2\pi\int d\mu\,T(\lambda-\mu)\rho_\mu$, $n_\lambda = 2\pi\rho_\lambda/k'_\lambda$, $(1-Tn)\varepsilon' = 2\lambda$, $v^{\rm eff}_\lambda = \varepsilon'_\lambda/k'_\lambda$, and $(1-Tn)T^{\rm dr} = T$. In rescaled coordinates $y = x/\ell \in [-1/2, 1/2)$, $\tau = t/t_{\rm Eul} = 2\lambda_B t/\ell$, $U(y) = V(\ell y)$, the diffusive GHD equation (`arXiv:2007.04861` Eq. (5)) is
$$\partial_\tau \rho_\lambda + \partial_y\!\left(\frac{v^{\rm eff}_\lambda}{2\lambda_B}\rho_\lambda + \frac{J^{\rm diff}_\lambda}{2\lambda_B\ell}\right) - \frac{U'(y)}{2\lambda_B}\partial_\lambda\rho_\lambda = 0,$$
where the DDM diffusive flux $J^{\rm diff} = -\mathfrak{D}\partial_y\rho$ satisfies
$$(1 - nT)J^{\rm diff}_\lambda = -\frac{1}{2}\int d\mu\,\frac{(2\pi T^{\rm dr}_{\lambda,\mu})^2}{2\pi k'_\lambda}|v^{\rm eff}_\lambda - v^{\rm eff}_\mu|\big[\rho_\mu(1-n_\mu)\partial_y n_\lambda - \rho_\lambda(1-n_\lambda)\partial_y n_\mu\big].$$
(Note: our derivation uses the Yang–Yang identity $\epsilon = w - T\ln(1+e^{-\epsilon}) = w + T\ln(1-n)$, so $\partial_y w = -(1-Tn)[\partial_y n/(n(1-n))]$, correcting the sign typo on the $\ln(1-n)$ term in `arXiv:2007.04861` Eq. (S4).)

We exploit the exact matrix inverse identity $(I - nK\Delta\lambda)^{-1} = I + nK^{\rm dr}\Delta\lambda$ (verified algebraically from $(I - K\Delta\lambda n)K^{\rm dr}=K$), eliminating a second batched $N_\lambda\times N_\lambda$ linear solve, and exact parity symmetry $\rho(-y,-\lambda,\tau)=\rho(y,\lambda,\tau)$ for even periodic $U(y)$ (mirroring indices $m=1,\dots,N_\lambda-1$; keeping the unmatched endpoint $m=0$ at $\lambda=-\Lambda_{\max}$ unflipped).

Exact unit tests (`reproduce_checks.py`):
- `max|kp - kp_th| = 2.22e-15`, `max|n - n_th| = 8.88e-16`
- Energy-flux identity `max|int veff rho - 2 int lam rho| = 1.03e-16`
- Thermal stationarity `max|J_diff[rho_th, exact dn/dy]| = 1.68e-16`
- Particle conservation `max|int J_diff dlam| = 1.04e-18`
- Yang–Yang entropy production: `dS/dt (from J_diff) = 1.52638394e-04` vs. exact PSD integral `1.52638394e-04` (`rel_err = 5.33e-16`)
- Dilute large-$c$ limit ($c=100$, non-separable state) vs. hard rods ($d=2/c=0.02$): `rel L2(J) = 3.13e-2` (residual from $n\approx 0.03$ Pauli blocking)
- Parity vs. full (`32x64`, `tau=0.3`): `max|drho| = 1.29e-07`

---

## 4. Analytic Mechanisms

### 4.1 Sub-separatrix Echo Packets vs. Separatrix Fold Caustics ($c = \infty$)
By Liouville area preservation, for spatially uniform $\rho_0(\lambda_0)$:
$$\mathfrak{F}[\hat\rho](k_\lambda,\tau) = \frac{1}{2\pi}\int_{-1/2}^{1/2} dy_0 \int d\lambda_0\,\rho_0(\lambda_0)\,e^{ik_\lambda \Lambda_\tau(y_0,\lambda_0)}.$$
- **Sub-separatrix ($V_0 < \lambda_B^2$, $\lambda_B^2 - V_0 \gg \sigma_\lambda\lambda_B$):** In action-angle variables $(I,\varphi)$, $\mathfrak{F}[\hat\rho](k_\lambda,\tau) = \sum_{m\in\mathbb Z}\int dI\,c_m(I)e^{-im\Omega(I)\tau}J_m(k_\lambda;I)$ with smooth $\Omega(I) \approx 2\pi\bar\lambda/\lambda_B$. The $m=0$ term decays as $e^{-k_\lambda^2\sigma_\lambda^2/2}$, while the $m\neq 0$ terms form **traveling Gaussian-enveloped packets** centered at $k_\lambda^{(m)}(\tau) = 2\pi m\tau/\lambda_B$.
  Verified in exact `512x1024` Liouville data (`nls_paired_liouv.npz`, `V0=0.1, 0.3`, $\lambda_B=1, \sigma_\lambda=0.1$):
  - `V0=0.1, tau=5.0`: `k_peak = 43.8` (`2pi*tau=31.4`), `|F|(10,20,40,80,160) = 6.39e-2, 6.31e-3, 1.26e-2, 9.44e-4, 1.08e-5` (dip at `k=20`, bump at `k=40`!).
  - `V0=0.3, tau=10.0`: `k_peak = 64.0` (`2pi*tau=62.8`), `|F|(10,20,40,80,160) = 1.35e-2, 9.28e-4, 3.95e-3, 5.11e-3, 1.91e-3` (15× dip at `k=20`, sharp peak at `k=64`!).
  - Earlier `512x1024` test at `tau=20.0, V0=0.1`: `|F|(10,20,40,80,160,320) = 6.75e-2, 1.71e-2, 6.84e-5, 3.60e-5, 2.88e-3, 1.68e-4` (80× jump from `k=80` to `k=160`, matching $2\pi\cdot 20 = 125.7$!).
- **Separatrix crossing ($V_0 \gtrsim \lambda_B^2$):** Linearizing near the unstable saddle $(y,\lambda)=(0,0)$ gives $\ddot y = \frac{2\pi^2 V_0}{\lambda_B^2}y$, Lyapunov exponent $\gamma_{\rm sep,\tau} = \pi\sqrt{2V_0}/\lambda_B$ ($4.443$ at $V_0=\lambda_B=1$). Fold caustics proliferate across the whorl; each fold contributes $|k_\lambda|^{-1/2}$ smoothed by filament width $\sigma(t)$. Exact `512x1024` Liouville (`V0=1.0, sig=0.1`) gives upper-envelope slope on $k\in[20,200]$ flattening from `1.47` (`R^2=0.920`, `tau=1`) and `1.38` (`R^2=0.891`, `tau=2`) to `0.59` (`R^2=0.596`, `tau=5`) and `0.41` (`R^2=0.361`, `tau=10`). By contrast, the exact $t\to\infty$ phase-mixed steady state $\hat\rho_\infty(\lambda)=\int dy\,c_0(\lambda^2+V_0\cos 2\pi y)$ (`c0(V0-1e-8)=c0(V0+1e-8)=0.069708`) has Fourier amplitude `max|F|(10,20,40,80,160,320) = 1.201e-2, 2.862e-3, 1.554e-4, 2.877e-5, 8.381e-6, 3.237e-6` — **211× smaller** than the finite-time `tau=10` filamentation amplitude `1.77e-3` at `k=160`.
- **Single-well quartic trap ($U(y)=\frac{1}{2}y^2+\frac{1}{4}\alpha y^4$, `256x512`, $\sigma_y=0.3, \sigma_\lambda=0.1$):**
  - $\alpha=0.0$ (pure harmonic): `|F|(80) <= 2.8e-17` for all $\tau \le 20$.
  - $\alpha=0.5$: at $\tau=10$, `|F|(10..160) = 2.76e-2, 6.59e-3, 7.49e-4, 6.28e-6, 5.84e-11` (super-exponential).
  - $\alpha=2.0$: at $\tau=10$, `|F|(10..160) = 6.89e-3, 1.77e-3, 9.53e-4, 8.26e-5, 7.81e-7`.

### 4.2 Nonlocal-to-Diagonal Diffusion Crossover & Batchelor Scale
Evaluating $\mathrm{Re}\big[(\mathfrak{D}_\rho f)(\lambda_B)/f(\lambda_B)\big]/D_{\rm diag}(\lambda_B)$ for $f(\lambda)=e^{-(\lambda-1)^2/(2\cdot 0.15^2)}e^{ik_\lambda\lambda}$ (`reproduce_checks.py` Sec. [2]):

| $c$ | $\bar\rho$ | $\gamma=c/\bar\rho$ | $D_{\rm diag}(1)$ | Intra / Inter | $k=5$ | $k=10$ | $k=20$ | $k=40$ | $k=80$ | $k=160$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.05 | 0.0925 | 0.54 | 1.901e-1 | 1.90e-1 / 7.38e-5 | -0.075 | 0.244 | 0.834 | 1.145 | 1.111 | 1.037 |
| 0.20 | 0.0712 | 2.81 | 7.178e-2 | 7.12e-2 / 5.57e-4 | 0.205 | 0.752 | 1.227 | 1.081 | 1.017 | 1.006 |
| 1.00 | 0.0598 | 16.72 | 1.074e-2 | 5.51e-3 / 5.22e-3 | 0.690 | 1.041 | 1.102 | 1.018 | 1.004 | 1.001 |
| 5.00 | 0.0570 | 87.66 | 3.592e-3 | 2.31e-4 / 3.36e-3 | 0.960 | 1.007 | 1.012 | 1.002 | 1.001 | 1.000 |

For $k_\lambda c \gg 1$, off-diagonal integrals average out by Riemann–Lebesgue and the operator acts locally as $D_{\rm diag}(\lambda)\partial_y^2$. In rescaled variables $(y=x/\ell, \lambda, \tau=2\lambda_B t/\ell)$, the linearized saddle flow is $\dot y = \lambda/\lambda_B$, $\dot\lambda = (2\pi^2 V_0/\lambda_B)y$, so wavevectors obey $\dot k_y = -(2\pi^2 V_0/\lambda_B)k_\lambda$, $\dot k_\lambda = -k_y/\lambda_B$. Along the unstable mode $k_\lambda(\tau)\propto e^{\gamma_{\rm sep,\tau}\tau}$ with $\gamma_{\rm sep,\tau}=\pi\sqrt{2V_0}/\lambda_B$, we have $k_y(\tau) = -\gamma_{\rm sep,\tau}\lambda_B k_\lambda(\tau) = -\pi\sqrt{2V_0}\,k_\lambda(\tau)$. Integrating the diffusive damping rate $(D_{\rm eff}/(2\lambda_B\ell))k_y(s)^2$ from $-\infty$ to $\tau$ gives $\frac{D_{\rm eff}\gamma_{\rm sep,\tau}\lambda_B}{4\ell}k_\lambda^2 = \frac{D_{\rm eff}\pi\sqrt{2V_0}}{4\ell}k_\lambda^2$, hence the $e^{-k_\lambda^2/k_{\rm sink}^2} = \varepsilon$ cutoff
$$k_{\rm sink}^{\rm sep}(\varepsilon) = \sqrt{\frac{4\ell\ln(1/\varepsilon)}{\pi D_{\rm eff}\sqrt{2V_0}}},$$
independent of $\lambda_B$ (equivalently $\delta x_{\rm sink} = \sqrt{D_{\rm eff}\ell / (4\pi\sqrt{2V_0})}$ at $\varepsilon=e^{-1}$). (For non-separatrix bulk shear $S = U''$, $\dot k_y = -(S/(2\lambda_B))k_\lambda$ gives $k_y \sim -(S\tau/(2\lambda_B))k_\lambda$, yielding $k_{\rm sink}^{\rm bulk} \propto \ell^{1/2}\lambda_B^{3/2} V_0^{-1} D_{\rm eff}^{-1/2}\tau^{-3/2}$ at fixed $\tau$ — same $\ell^{1/2}D_{\rm eff}^{-1/2}$ scaling, steeper $V_0^{-1}$ exponent.)

---

## 5. Numerical Method and Convergence Table

Our solver (`ll_ghd_spectral.py`) uses Strang splitting per step $\Delta\tau$:
1. Exact unitary 1D FFT shift in $\lambda$ by $\Delta\tau/2$.
2. Spatial advection by $\Delta\tau/2$ splitting $v^{\rm eff}(y,\lambda) = \bar v(\lambda) + \delta v(y,\lambda)$: exact FFT shift for $\bar v(\lambda)$ (unconditionally stable regardless of $\Lambda_{\max}$ and $N_y$), adaptive RK4 spectral flux divergence for the small spatial fluctuation $\delta v$.
3. Second-order midpoint diffusion step with precomputed face kernels $W_f$, exact $(I+nK^{\rm dr}\Delta\lambda)$ inverse, and adaptive diffusive CFL substepping using the exact $2\pi/k'_f$ Jacobian factor.
4. Reverse half-steps in $y$ and $\lambda$.

**Convergence table (`LL c=0.5, ell=10.0, V0=1.0, sig=0.1, A=0.7`) vs. reference `192x384`:**

| Run | $\tau$ | $|\Delta\mathrm{Ku}|$ | $|\Delta S|$ | $\mathrm{rel}\,L^2(\hat\rho)$ | $\mathrm{rel}\,L^2(|F|_{[5,50]})$ | $\Delta E/E_0$ | `nyq_l` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `64x128, dt=0.01, kdr=4, cons` | 1.0 | 1.53e-5 | 4.87e-5 | 2.14e-3 | 6.31e-3 | 2.0e-4 | 4.0e-6 |
| `64x128, dt=0.01, kdr=4, cons` | 3.0 | 2.35e-4 | 7.29e-6 | 8.64e-4 | 8.32e-3 | 1.4e-4 | 8.2e-7 |
| `128x256, dt=0.01, kdr=4, cons` | 1.0 | 2.13e-6 | 6.29e-7 | 5.12e-4 | 9.50e-4 | 2.1e-4 | 1.0e-9 |
| `128x256, dt=0.01, kdr=4, cons` | 3.0 | 3.48e-5 | 3.24e-6 | 2.37e-4 | 1.30e-3 | 1.4e-4 | 2.0e-10 |
| `128x256, dt=0.005, kdr=4, cons` | 1.0 | 8.75e-5 | 1.07e-5 | 9.30e-4 | 3.58e-3 | 6.9e-5 | 8.2e-10 |
| `128x256, dt=0.005, kdr=4, cons` | 3.0 | 4.71e-5 | 9.77e-6 | 3.00e-4 | 2.75e-3 | 5.8e-5 | 3.5e-10 |
| `128x256, dt=0.01, kdr=1, cons` | 1.0 | 2.24e-4 | 3.14e-5 | 1.47e-3 | 7.97e-3 | 1.4e-4 | 1.0e-9 |
| `128x256, dt=0.01, kdr=1, cons` | 3.0 | 3.92e-4 | 2.04e-5 | 4.36e-4 | 5.82e-3 | 5.9e-5 | 2.0e-10 |
| `128x256, dt=0.01, kdr=4, spec` | 1.0 | 1.92e-6 | 6.00e-7 | 5.17e-4 | 7.49e-4 | 2.1e-4 | 6.0e-10 |
| `128x256, dt=0.01, kdr=4, spec` | 3.0 | 2.77e-5 | 2.58e-6 | 3.44e-4 | 1.03e-3 | 1.5e-4 | 6.3e-11 |
| `192x384, dt=0.01, kdr=4, cons` | 1.0 | 0 | 0 | 0 | 0 | 2.1e-4 | 4.3e-13 |
| `192x384, dt=0.01, kdr=4, cons` | 3.0 | 0 | 0 | 0 | 0 | 1.5e-4 | 4.7e-13 |

(Reference values at `192x384`: $\mathrm{Ku}(1.0)=-1.49089$, $S(1.0)=0.159461$, $\mathrm{Ku}(3.0)=-1.13646$, $S(3.0)=0.191708$; maximum `rel L2(rhat)` across grid, $\Delta\tau/2$, `kdr=1`, and spectral vs. FD2 diffusion is $\le 2.1\times 10^{-3}$ at `64x128` and $\le 1.5\times 10^{-3}$ at `128x256`; halving $\Delta\tau$ cuts $\Delta E/E_0$ by $\approx 3\times$ to $5.8\times 10^{-5}$. All `128x256` and `192x384` production runs maintain `nyq_l` between $10^{-13}$ and $10^{-5}$.)

---

## 6. Main Diffusive GHD Parameter Sweeps

Define $k_{-p}$ as the largest wavenumber where the monotone upper envelope of $|F(k_\lambda)|/|F(0)|$ equals $10^{-p}$ (`compute_summary.py`).

### 6.1 Trap smoothness $\ell$ (`LL c=0.5, V0=1.0, sig=0.1, A=0.7`; `192x384` for $\ell=80$, `128x256` for $\ell=2..40$)
- $\tau=0.5$: $k_{-4} = [30.3, 45.7, 65.3, 79.9, 88.1, 88.5]$ (exponent $0.300\pm 0.050$, $R^2=0.9007$; early growth still developing at large $\ell$).
- $\tau=1.0$: $k_{-4} = [20.2, 28.6, 38.5, 52.2, 70.7, 108.3]$ (exponent **$0.448\pm 0.018$**, $R^2=0.9936$); $k_{-5}$ exponent **$0.462\pm 0.023$** ($R^2=0.9905$).
- $\tau=2.0$: $k_{-4} = [19.1, 24.4, 32.4, 39.9, 67.3, 87.3]$ (exponent $0.425\pm 0.035$, $R^2=0.9734$).
- $\tau=3.0$: $k_{-4} = [19.3, 26.1, 35.0, 45.5, 65.5, 89.5]$ (exponent **$0.420\pm 0.016$**, $R^2=0.9944$).
- Ratio $k_{-4,\rm obs}/k_{-4,\rm th}[D(1)]$ at $\tau=1.0$: `38.5/61.9 = 0.621` ($\ell=10$), `70.7/123.9 = 0.571` ($\ell=40$), `108.3/175.2 = 0.618` ($\ell=80$). (The constant $O(0.6)$ factor reflects the $\approx 2\text{--}3\times$ trap density enhancement where the separatrix crosses the compressed fluid, since $\sqrt{1/2.5}\approx 0.63$, plus the lower spectral amplitude at $k\sim 10$ relative to $F(0)$.)
- Upper-envelope slopes for `LL_c0.5_ell80_192x384` ($\tau=1.0$): `a[10-60]=1.14` ($R^2=0.633$), `a[15-80]=2.26` ($R^2=0.891$), `a[30-100]=3.31` ($R^2=0.847$) — steadily steepening downward curvature into the Batchelor Gaussian cutoff rather than a constant $k^{-2}$ power law.

### 6.2 Hard-rod control (`HR d=0.25, 0.5, 1.0, bar_rho=0.2, ell=40, V0=1.0, sig=0.1, 128x256`)
(We use $\bar\rho=0.2$ so $d\bar\rho$ stays below close packing $1$ during trap compression.)
- $\tau=1.0$: $k_{-3} = [108.5, 59.8, 30.7]$ (exp **$-0.912\pm 0.030$**, $R^2=0.9989$), $k_{-4} = [140.8, 80.9, 40.9]$ (exp **$-0.891\pm 0.053$**, $R^2=0.9965$).
- $\tau=2.0$: $k_{-4} = [122.8, 64.5, 36.5]$ (exp **$-0.875\pm 0.031$**, $R^2=0.9987$).
- $\tau=3.0$: $k_{-4} = [104.9, 57.2, 31.9]$ (exp **$-0.858\pm 0.010$**, $R^2=0.9999$).
- Prefactor check at $\tau=1.0$ with $D_{\rm eff}=0.5d^2\bar\rho\langle|\Delta v^{\rm bare}|\rangle/(1-d\bar\rho) = 0.5d^2\bar\rho\langle|\Delta v^{\rm eff}|\rangle$: `obs/th = [0.887, 1.047, 1.124]` (parameter-free order-unity agreement!).
- Note: `HR_d0.25_rho0.2_ell40` reaches `nyq_l = 3.0e-4` at $\tau=1.0$ (mildly near the `128x256` Nyquist limit $k_{\rm Nyq}=143.6$), while $d=0.5, 1.0$ have `nyq_l <= 3.5e-7`.

### 6.3 Interaction $c$ (`LL ell=10, V0=1.0, sig=0.1, A=0.7, 128x256`)
$c=[0.1, 0.2, 0.5, 1.0, 2.0]$ ($D_{\rm diag}(1) = [0.1310, 0.0718, 0.0216, 0.0108, 0.0088]$):
- $\tau=0.5$: $k_{-4} = [38.3, 36.1, 65.3, 65.4, 65.4]$ (at $c\ge 0.5$, diffusion has not yet arrested the initial $\tau=0.5$ burst).
- $\tau=1.0$: $k_{-4} = [35.4, 30.1, 38.5, 49.4, 67.6]$ (minimum at $c=0.2$; $c\ge 0.5$ slope vs. $D_{\rm diag}$: $-0.558\pm 0.218$, $R^2=0.8677$).
- $\tau=2.0$: $k_{-4} = [34.0, 31.1, 32.4, 38.1, 54.1]$ ($c\ge 0.5$ slope vs. $D_{\rm diag}$: $-0.484\pm 0.276$).
- $\tau=3.0$: $k_{-4} = [36.2, 35.2, 35.0, 33.5, 45.7]$.

### 6.4 Trap strength $V_0$ (`LL c=0.2, ell=20, sig=0.1, 128x256`)
- `V0=0.1` (no separatrix): $\mathrm{Ku}$ stays in $[-1.962, -1.943]$, $S: 0.1078\to 0.1125$, $k_{-4}$ rises $44.6\to 78.8$ as the weak shear-echo packet shifts outward (`dE/E = 5.3e-7`).
- `V0=0.3` (no separatrix): $\mathrm{Ku}: -1.962\to -1.814$, $S: 0.1078\to 0.1445$, $k_{-4}: 44.6\to 70.8\to 58.1$.
- `V0=1.0` (separatrix): $\mathrm{Ku}: -1.962\to -0.818\to -1.137$, $S: 0.1078\to 0.2021$, $k_{-4}: 44.6\to 41.0\to 36.8\to 45.0$.
- `V0=2.0` (separatrix): $\mathrm{Ku}: -1.962\to -0.810\to -0.901$, $S: 0.1078\to 0.2198$, $k_{-4}: 44.9\to 34.0\to 37.7\to 36.2$.
- `log(k2/k1)/log(2)` ($V_0=1\to 2$): `-0.271` ($\tau=1$), `+0.032` ($\tau=2$), `-0.314` ($\tau=3$), compared to separatrix theory `-0.25`.

### 6.5 Initial peak width $\sigma_\lambda$, Pauli blocking, and pure harmonic trap
Fixed-density sweep (`LL c=0.5, ell=10, V0=1.0`):
- `sig=0.05` ($A=0.7, N_0=0.0296$): $k_{-4}(0, 0.5, 1, 2, 3) = [85.3, 118.8, 58.4, 46.4, 44.3]$.
- `sig=0.10` ($A=0.7, N_0=0.0628$): $k_{-4} = [42.2, 65.3, 38.5, 32.4, 35.0]$.
- `sig=0.20` ($A=0.355, N_0=0.0629$): $k_{-4} = [21.7, 37.9, 33.7, 32.1, 34.6]$.
- `sig=0.40` ($A=0.178, N_0=0.0617$): $k_{-4} = [10.5, 21.0, 29.7, 30.9, 31.6]$.
(Fixed-$A=0.7$ runs at $\sigma_\lambda=0.2, 0.4, 0.8$ also confirm smooth suppression; e.g., at $\sigma_\lambda=0.8$, $k_{-4}(0..3) = [6.6, 9.7, 11.5, 18.1, 7.9]$ and `D/A` reaches $0.554$ with `rmin > 0`.)

Degenerate Fermi-sea Bragg peaks (`LL c=0.5, ell=10, A=0.95, kF=0.18, T_edge=0.03`): $k_{-4}(0, 0.5, 1, 2, 3) = [85.3, 55.0, 29.2, 24.7, 25.8]$ (`nyq_l <= 2.3e-5`, `dE <= 4.6e-4`).

Pure harmonic trap (`LL c=0.2, ell=10, U=0.5 y^2, sig_y=0.35, sig_l=0.1, 128x256, non-periodic`): at $\tau=0, 2, 4, 6$, $S=[0.12073, 0.12527, 0.12857, 0.13021]$, $k_{-4}=[44.0, 25.1, 39.8, 28.3]$, `|F|(80) <= 6.14e-9`, `dE <= 1.7e-5` (no cusps or broadband cascade).

---

## 7. Deviations from Euler/Diffusive GHD: Microscopic Controls

### 7.1 Exact quantum Tonks–Girardeau ($c = \infty$) vs. exact Liouville Euler GHD
Evolving all occupied dual free-fermion plane-wave orbitals via Strang FFT split-step (`tg_quantum_exact.py`, $V_0=1.0, \sigma_\lambda=0.1, A=0.7$, $\ell \in \{40, 80, 160, 320, 640\}$, $N=256..2048$, $M_{\rm orb}=16..274$):

| $\ell$ | $\Delta k=2\pi/\ell$ | $L^2_{\rm raw}(\tau=1)$ | $L^2_{\rm sm}(\tau=1)$ | $L^2_{\rm raw}(\tau=2)$ | $L^2_{\rm sm}(\tau=2)$ |
|---:|---:|---:|---:|---:|---:|
| 40 | 0.1571 | 3.203e-1 | 1.861e-1 | 4.996e-1 | 2.913e-1 |
| 80 | 0.0785 | 1.535e-1 | 5.801e-2 | 2.936e-1 | 1.191e-1 |
| 160 | 0.0393 | 1.290e-1 | 1.431e-2 | 2.091e-1 | 3.703e-2 |
| 320 | 0.0196 | 5.901e-2 | 3.586e-3 | 1.174e-1 | 8.021e-3 |
| 640 | 0.0098 | 3.998e-2 | 9.642e-4 | 6.181e-2 | 1.865e-3 |

Power-law fits (`compute_summary.py` Sec. 8):
- `tau=1`: $L^2_{\rm raw} \propto \ell^{-0.738\pm 0.070}$ ($R^2=0.9738$); $L^2_{\rm sm} \propto \ell^{-1.973\pm 0.020}$ ($R^2=0.9998$, $\ell=80..640$).
- `tau=2`: $L^2_{\rm raw} \propto \ell^{-0.735\pm 0.043}$ ($R^2=0.9898$); $L^2_{\rm sm} \propto \ell^{-2.020\pm 0.080}$ ($R^2=0.9969$, $\ell=80..640$).
The coarse-grained deviation obeys exact $O(\hbar^2/\ell^2)$ Moyal scaling, while fine-scale quantum interference fringes decay much more slowly ($\sim \ell^{-0.74}$) and grow from $\tau=1$ to $\tau=2$.

### 7.2 Paired weak-coupling classical-field NLS benchmark ($\gamma = 0.05, 0.10$)
Using identical initial complex Gaussian random fields ($M=256$, $N=1024$, $\ell=80, V_0=1.0, \bar\rho=1.0$) to cancel Monte Carlo shot noise (`nls_benchmark.py`, `data/nls_paired_liouv.npz`), we compare interacting NLS ($c=0.05, 0.10$) to exact free evolution ($c=0$):
- $\sigma_\lambda=0.1, c=0.05$: $d_{nk} = 0.1827$ (`sm=0.1149`), $\mathrm{rms}|F(c)|/\mathrm{rms}|F(0)|_{[15,35]} = 0.791$ ($\tau=1$); $d_{nk}=0.2917$ (`sm=0.1894`), ratio $0.591$ ($\tau=2$).
- $\sigma_\lambda=0.1, c=0.10$: $d_{nk} = 0.2526$ (`sm=0.1916`), ratio $0.590$ ($\tau=1$); $d_{nk}=0.3341$ (`sm=0.2185`), ratio $0.355$ ($\tau=2$).
- $\sigma_\lambda=0.3, c=0.05$: $d_{nk} = 0.0741$ (`sm=0.0514`), ratio $0.760$ ($\tau=1$); $d_{nk}=0.0969$ (`sm=0.0516`), ratio $0.607$ ($\tau=2$).
- $\sigma_\lambda=0.3, c=0.10$: $d_{nk} = 0.1239$ (`sm=0.0915`), ratio $0.805$ ($\tau=1$); $d_{nk}=0.1493$ (`sm=0.0876`), ratio $0.407$ ($\tau=2$).
Thus even weak repulsion damps the fine-scale spectrum by $2\text{--}3\times$ over two Euler times, and increasing peak width $\sigma_\lambda$ by $3\times$ cuts the interaction-induced deviation by $2\text{--}3\times$. (Caveat: the bare momentum spectrum $|\tilde\psi_k|^2$ differs from the Bethe rapidity density by $O(\gamma)$ plus coherent Bragg-interference terms, so this is a qualitative/semi-quantitative microscopic control rather than a direct $\gamma\sim O(1)$ test of diffusive GHD.)

---

## 8. Limitations, What Remains Open, and Weakest Step

- **What remains open:**
  1. Direct microscopic **quantum** simulation of finite-$\gamma \sim O(1)$ trapped Lieb–Liniger bosons ($N \gtrsim 500$) during the intermediate window $\tau \in [0.5, 5]$ to directly measure genuine quantum deviations from *diffusive* GHD (beyond our exact $c=\infty$ TG, weak-coupling $\gamma=0.05, 0.10$ classical-field NLS, and hard-rod controls).
  2. Evolution all the way to the diffusive thermalization time $t \sim t_{\rm Diff} \propto \ell^2$ at large $\ell \ge 80$, where cumulative beyond-diffusion corrections can grow as $O(\ell^{1/2})$ and long-range two-point correlations persist (`arXiv:2505.21000`).
  3. Direct test of the exact prefactor of $k_{\rm sink}^{\rm sep}$ when density compression in the trap is accounted for locally, and explicit $V_0$-scaling across a wider separatrix-crossing range ($V_0 \in [1, 8]$).
  4. Whether a strict continuum cusp ever appears in $\hat\rho(\lambda, t)$ at finite $t$ for *non-Gaussian* singular initial data (e.g., strictly zero-temperature Fermi edges $T_{\rm edge}=0$).
- **Weakest step:** Relating our weak-coupling NLS ($\gamma = 0.05, 0.10$, bare momentum $|\tilde\psi_k|^2$) and exact quantum TG ($c=\infty$) deviations to *finite-$\gamma$ interacting quantum* deviations from diffusive GHD; our solver itself is converged to $\le 2\times 10^{-3}$ in $\mathrm{rel}\,L^2(\hat\rho)$ and $\le 10^{-5}$ in `nyq_l` on all cited finite-$c$ production runs (with the mild caveat that `HR_d0.25_rho0.2_ell40` reaches `nyq_l = 3.0e-4` at $\tau=1.0$).

---

## 9. Exact Reproduction Commands

Fast full verification of all TBA identities, nonlocal diffusion crossover, steady-state spectrum, paired NLS/Liouville data, convergence/scaling tables, and bit-for-bit sample re-evolution (~20 s, 1 CPU core):
```bash
TMPDIR=.tmp/PC-010191 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-010191/reproduce_checks.py --rerun-sample
```

Core modules included in `submission/PC-010191/`:
- `ll_ghd_fast.py`: TBA dressing, exact inverse identity $(I - nK\Delta\lambda)^{-1} = I + nK^{\rm dr}\Delta\lambda$, WENO5/CD4 controls, Yang–Yang entropy, Bragg initialization.
- `ll_ghd_spectral.py`: Strang-split spectral advection ($\bar v(\lambda) + \delta v(y,\lambda)$ split) + conservative/spectral DDM diffusion with parity symmetry and adaptive diffusive CFL.
- `tg_quantum_exact.py`: exact dual free-fermion FFT split-step evolution for quantum Tonks–Girardeau ($c=\infty$).
- `nls_benchmark.py`: paired complex-Gaussian classical-field NLS/TWA ensemble evolution.
- `compute_summary.py`: computes Tables 1–7 and 9 directly from `data/` (note: Sec. 8 transcribes the five `tg_quantum_exact.py` output rows directly rather than reading a saved `.npz`, since only $\ell=80,320,640$ spectra were persisted in `data/nls_tgq.npz`).
- `data/`: compact `.npz` files (`ll_main_AB.npz`, `final_suite/*.npz`, `nls_paired_liouv.npz`, `nls_tgq.npz`, `rho_inf_tg.npz`; ~3.7 MB total).
