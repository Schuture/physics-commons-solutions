# Resolution of Opposite Chiral Responses to Rotation in Effective Models and Lattice QCD (PC-002163)

## Executive Summary

A persistent open tension in rotating QCD (active through December 2026) is why chiral effective models (NJL, LSM$_q$, fRG-LSM$_q$, and standard PLSM$_q$ with static Polyakov potentials) universally predict **rotational suppression of chiral symmetry breaking** ($dT_\chi/d\Omega^2 < 0$), whereas dynamical lattice QCD simulations with imaginary rotation $\Omega = i\Omega_I$ (Yang & Huang, arXiv:2307.05755 and arXiv:2612.16078; Braguta et al., arXiv:2602.23094 and arXiv:2612.29608) find chiral condensate suppression and Polyakov-loop enhancement under $\Omega_I$, inferring **rotational catalysis** ($dT_\chi/d\Omega^2 > 0$, $dT_d/d\Omega^2 > 0$, locked at $T_\chi \approx T_d$) upon analytic continuation to real $\Omega$. Two competing hypotheses have been proposed: (i) breakdown of analytic continuation from $\Omega_I$ to $\Omega$ (e.g., via $R \to \infty$ fractal nonanalyticity, Takada arXiv:2608.25849 / arXiv:2610.07779; Pătuleanu & Ambruș arXiv:2609.34858), and (ii) missing nonperturbative negative gluonic rotational inertia near $T_c$ in effective quark models.

We address this tension inside a **single bounded-cylinder 2-flavor Polyakov–Linear-Sigma-Model with quarks (PLSM$_q$)** solved under **identical causal cylindrical boundary conditions** for **both real $\Omega$ and imaginary $\Omega_I$** (allowing full complex SU(3) Polyakov loops $L = re^{i\phi}$), via two exact theorems (symbolically verified in `verify_theorems_symbolic.py`) and converged numerical benchmarks (`run_all.py`, `results_data.json`):

1. **Theorem 1 — Finite-$R$ Analyticity vs. Continuation Breakdown Mechanisms (Sec. 2):** At any fixed finite radius $R > 0$, the exact Bessel-mode causality inequality $\xi_{n,1}/(n+1/2) > 1$ and the unit-circle root property of $D(u, L) = (1+u)(1+(3L-1)u+u^2)$ ensure that fixed-$(\sigma, L)$ $\Omega_{\rm pot}(\sigma, L; T, \Omega)$ is holomorphic and even on the vertical strip $|\operatorname{Re}\Omega| < 1/R$ (with natural boundary $\operatorname{Re}\Omega = \pm 1/R$). Consequently, at any nondegenerate $C$-even static minimum, the followed $C$-even stationary branch continues analytically in $w = \Omega^2$ around $\Omega = 0$ ($c_{2n}^{\rm imag} = (-1)^n c_{2n}^{\rm real}$ verified to $1.01\times 10^{-10}$, $1.97\times 10^{-7}$, and $4.74\times 10^{-6}$ for fixed-$(\sigma, L)$ $\Omega_{\rm pot}$ and $2.01\times 10^{-10}$–$5.49\times 10^{-4}$ for equilibrium $\sigma_{\rm eq}$). **Small-$\Omega_I$ analytic continuation itself cannot reverse the sign of $dT_\chi/d\Omega^2|_0$.** Its Taylor radius of convergence around $\Omega = 0$ is $\Omega_{\rm branch}(R,T) = \min(1/R,\, |\Omega_{\rm sing}(R,T)|)$, while finite-window lattice continuation encounters three distinct obstructions on different scales:
   - **Located complex-$\Omega$ Lee–Yang crossover branch points** $|\Omega_{\rm LY}|R$ (solving $g_\sigma = g_L = \det\mathcal{M}_{2\times 2} = 0$ directly in $\mathbb{C}^3$, resolution-converged to $\le 1.9\times 10^{-9}$, and certified via the Argument Principle—zero winding number of $\det\mathcal{M}$ and zero monodromy on $|w| = 0.92|w_{\rm LY}|$): at fixed $T = T_{1/2}$, the exact nearest principal-sheet branch point lies strictly inside $|\Omega|R < 1$ at every aspect ratio tested and shrinks monotonically from **$|\Omega_{\rm LY}|R = 0.778$** ($RT=0.69$) down to **$0.380$** ($RT=2.03$) and **$0.198$** ($RT=3.94$) for static PLSM$_q$ ($\kappa_g = 0$), and from **$0.532$** down to **$0.322$** and **$0.200$** for $\kappa_g = -20$ (whereas the low-order ratio heuristic $\sqrt{|c_4/c_6|}R$ fluctuates non-monotonically and artificially exceeds $1$ at small $RT$). This directly explains the fixed-$T$ Taylor failure observed on the lattice (arXiv:2307.05755). Tracking the smooth pseudocritical curve $T_\chi(\Omega_I)$ instead removes the fixed-$T$ Lee–Yang obstruction, cutting Padé $[2/2]$ error at $\Omega R = 0.50$ from $131\%$ down to **$0.3\%$** (from $\Omega_I R \le 0.35$) for static PLSM$_q$; however, at $\kappa_g = -20$, imaginary rotation sharpens deconfinement while real rotation exhibits a non-monotonic light-cylinder turnover above $\Omega R \approx 0.55$, causing continuations past $\Omega R \gtrsim 0.5$ to overpredict $T_\chi(\Omega)$ by $>160\%$.
   - **First-order Takada $C$-breaking transitions of the global minimum at $\Omega_{I,C} R \gg 1$:** Under exact $2\pi$-periodic bosonic gluonic coupling ($\Omega_{\rm pot}(\tilde{\Omega}_I+2\pi,\theta_q)=\Omega_{\rm pot}(\tilde{\Omega}_I,\theta_q+\pi)$ verified to $4.34\times 10^{-19}$), negative gluonic inertia ($\kappa_g=-20$) drives a first-order $Z_3$ $C$-breaking jump of the **global minimum** to $\phi \approx 2\pi/3$ ($\operatorname{Im} L \approx 0.84$–$0.86$) at $\tilde{\Omega}_{I,C}/\pi = 1.15$–$1.20$ for $T = 215$–$300$ MeV (compared to no $C$-breaking at $T \le 230$ MeV and $\tilde{\Omega}_{I,C}/\pi = 1.80, 0.95$ at $T = 260, 300$ MeV for $\kappa_g = 0$). At $R = 2$ fm, these onsets correspond to **$\Omega_{I,C} R = 7.87$–$14.90 \gg 1$**, far outside the causal disk $|\Omega|R \le 1$; moreover, explicit Cartesian $3\times 3$ Hessian checks confirm that the followed $C$-even branch remains smooth and strictly locally stable ($\det\mathcal{M}_{2\times 2} > 0$, $M_{L_i L_i} > 0$) across every first-order onset. Thus $\Omega_{I,C}$ does not enter $\Omega_{\rm branch}(R, T)$, but instead sets a separate large-$\Omega_I$ global-minimum boundary for wide-window imaginary-axis fits at $\tilde{\Omega}_I \sim \mathcal{O}(\pi)$.
   - **$R \to \infty$ fractal pinching:** Finite-$R$ mode discretization smooths the unbounded rational $\nu = p/q$ fractal structure (arXiv:2609.34858, arXiv:2610.07779) on a width that pinches monotonically as $\Delta\tilde{\Omega}_I / \pi \simeq 0.72 / (RT)$ around $\nu = 0$ ($T=220$ MeV) and pinches from $0.145$ to $0.102$ for $RT = 2 \to 4$ around $\nu = 1/2$ ($T=350$ MeV).

2. **Theorem 2 — Universal No-Go & Exact Coupled Chiral–Polyakov Sign-Flip Thresholds (Sec. 3):** By exact algebraic sign proofs for the Polyakov-modified Fermi–Dirac distribution $n_L(x)$ (including a 26-positive-monomial proof of $\partial_\sigma \mathcal{I}_q < 0$ and a 4-line IBP + positive Maclaurin-series proof of $\partial_L \mathcal{I}_q > 0$ valid for all $L \in [0,1]$, $R,T,M>0$, and all $\sigma$-independent BCs), we prove that **any** pure-quark, static-Polyakov ($\partial_L \mathcal{I}_g = 0$), or non-negative-inertia-derivative ($\partial_L \mathcal{I}_g \ge 0$) model **universally satisfies** $\partial\sigma/\partial\Omega^2|_0 < 0$, $\partial L/\partial\Omega^2|_0 > 0$, and $dT_{1/2}/d\Omega^2|_0 < 0$. Inverting the coupled $2\times 2$ Hessian yields two exact, strictly ordered critical thresholds for $-\partial_L\mathcal{I}_g$, $\Lambda_d < \Lambda_\chi$ (with strictly positive gap $\Lambda_\chi - \Lambda_d = \frac{\det\mathcal{M}}{M_{\sigma\sigma} M_{\sigma L}} |\partial_\sigma \mathcal{I}_q| > 0$). In our quadratic-in-$L$ parametrization $\mathcal{I}_g = \kappa_g R^2 T^4 L^2$, this requires a **negative gluonic contribution** $K_{2,g} \equiv \mathcal{I}_g/(P_0 R^2) < K_{2,g}^{\rm crit,\;\chi} < 0$, dividing the phase response into **three exact regimes**:
   - **Regime I** ($K_{2,g} > K_{2,g}^{\rm crit,\;d}$): Joint rotational suppression ($dT_\chi/d\Omega^2 < 0$, $dT_d/d\Omega^2 < 0$).
   - **Regime II** ($K_{2,g}^{\rm crit,\;\chi} < K_{2,g} < K_{2,g}^{\rm crit,\;d} < 0$): **Split response**—confinement is already catalyzed ($dT_d/d\Omega^2 > 0$) while chiral symmetry breaking is still suppressed ($dT_\chi/d\Omega^2 < 0$). Directly verified at $R=2$ fm, $\kappa_g = -7.2$ ($K_{2,g} = -4.47$, total $K_2 = +1.83 > 0$), $|\Omega|R = 0.25$: real rotation gives $\Delta T_d = +0.28$ MeV alongside $\Delta T_\chi = -0.27$ MeV ($\Delta T_{1/2} = -0.41$ MeV); imaginary rotation mirrors this with $\Delta T_d = -0.45$ MeV and $\Delta T_\chi = +0.09$ MeV ($\Delta T_{1/2} = +0.24$ MeV).
   - **Regime III** ($K_{2,g} < K_{2,g}^{\rm crit,\;\chi} < 0$): **Simultaneous chiral and deconfinement catalysis** ($dT_\chi/d\Omega^2 > 0$, $dT_d/d\Omega^2 > 0$) with locked transitions ($T_\chi \approx T_d$). Across $R = 1, 2, 3, 5$ fm ($T_0 = 270$ MeV, spectral BC), the critical threshold for the **gluonic part alone** is **$K_{2,g}^{\rm crit,\;\chi} \in [-6.12, -5.25]$** ($-6.71$ at $T_0=208$ MeV; $[-6.52, -4.23]$ across all four BCs at $R=2$ fm), normalized by total PLSM$_q$ pressure $P_0$. Adding the positive quark inertia $K_{2,q} \in [+3.65, +7.82]$, the **total dimensionless moment of inertia** $K_2 = K_{2,g} + K_{2,q}$ at the chiral threshold is **not universally negative**: it equals **$-1.61$** at $R = 1$ fm ($-3.67$ at $R = 2$ fm, $T_0 = 208$ MeV) but is **positive, $+0.93, +1.40, +1.70$**, at $R = 2, 3, 5$ fm ($T_0 = 270$ MeV), while $K_2^{\rm crit,\;d} \in [+1.23, +2.89]$ is positive in every case. Thus chiral catalysis requires a negative *gluonic* inertia ($K_{2,g} < 0$), not necessarily a negative *total* $K_2$; any dynamical QCD state with negative total $K_2$ (such as our Regime III benchmark $\kappa_g = -20$, where $K_{2,g} = -12.41$ and total $K_2 = -6.11$ at $R = 2$ fm) automatically sits well beyond the chiral threshold.

3. **Boundary-Condition & Radial-Profile Robustness (Sec. 4):** All four BCs (Spectral, Dirichlet, massless MIT-bag, and massive MIT-bag—explicitly documenting the boundary chiral-symmetry breaking jump of the massive MIT-bag BC) and local radial evaluations ($\rho = 0$, $\rho = R/2$, and volume-averaged) reproduce the Theorem 2 sign flip, with gluonic thresholds $K_{2,g}^{\rm crit,\;\chi} \in [-6.52, -4.23]$ and positive total thresholds $K_2^{\rm crit,\;\chi} \in [+0.93, +2.21]$ across all four BCs at $R = 2$ fm, and a monotonic radial gluonic-threshold hierarchy $|K_{2,g}^{\rm crit,\;\chi}(\rho=0)| = 0.26 < |K_{2,g}^{\rm crit,\;\chi}(R/2)| = 3.67 < |K_{2,g}^{\rm crit,\;\chi}(\text{vol})| = 5.38$ (total $K_2^{\rm crit,\;\chi} = -0.09, -0.22, +0.92$).

4. **Honest Scope Statement:** The negative gluonic moment of inertia (parametrized via $\kappa_g$) is an external nonperturbative input motivated by pure-gauge lattice results (arXiv:2612.16078, arXiv:2612.29608) rather than derived *ab initio* from SU(3) Yang–Mills; furthermore, pure-gauge lattice $K_2^{\rm YM}$ is normalized by pure-glue pressure $P_0^{\rm YM}$ at $T > T_c^{\rm YM}$ in a square box, so it serves only as an order-of-magnitude benchmark for our gluonic component $K_{2,g}$ (normalized by total PLSM$_q$ pressure $P_0$ in a cylinder at $T_\chi < T_0$) rather than an identically normalized observable or a direct match to total $K_2$. What is rigorously established within this effective model is (a) exact finite-$R$ analyticity of the followed $C$-even branch with directly located, argument-principle-certified Lee–Yang radii and clear separation from large-$\Omega_I$ global-minimum $C$-breaking jumps, and (b) the exact fermionic no-go theorem and closed-form gluonic-inertia thresholds separating Regimes I, II, and III.

**Single-command offline reproduction (from the submission directory):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_all.py
```
This script verifies all symbolic proofs, runs all convergence tables, all 5 limiting-case benchmarks, all certified complex Lee–Yang and $C$-even Hessian stability checks, and all Theorem 2, BC, and radial computations, writing strict JSON output to `results_data.json` (exit code 0, zero warnings under `python3 -W always`).

---

## 1. Bounded-Cylinder PLSM$_q$ Formulation

### 1.1 Model Parameters and Static Grand Potential

We adopt the 2-flavor ($N_f = 2$, $N_c = 3$) Polyakov–Linear-Sigma-Model with quarks (PLSM$_q$) in a rigidly rotating cylinder of radius $R$, using the exact benchmark parameters of Singha, Busuioc, Ambruș, & Chernodub (arXiv:2503.17291v3, Table 1 & Eqs. 7–9):
- Meson sector: $f_\pi = 0.093\text{ GeV}$, $m_\pi = 0.138\text{ GeV}$, $m_\sigma = 0.600\text{ GeV}$, $g = 3.3$, giving $\lambda = (m_\sigma^2 - m_\pi^2)/(2f_\pi^2) = 19.7048$, $v^2 = f_\pi^2 - m_\pi^2/\lambda = 0.0076825\text{ GeV}^2$, $h = f_\pi m_\pi^2 = 0.0017711\text{ GeV}^3$, and
  $$V_M(\sigma) = \frac{\lambda}{4}(\sigma^2 - v^2)^2 - h\sigma.$$
- Logarithmic Polyakov-loop potential (with $T_0 = 0.270\text{ GeV}$ default, plus $T_0 = 0.208\text{ GeV}$ sensitivity check):
  $$V_L(L, \bar{L}; T, \Omega) = T^4 \left[ -\frac{1}{2} a_{\rm eff}(T, \Omega)\, L\bar{L} + b(T) \ln \mathcal{H}(L, \bar{L}) \right],$$
  where $a(T) = a_0 + a_1 (T_0/T) + a_2 (T_0/T)^2$, $b(T) = b_3 (T_0/T)^3$ with $a_0 = 3.51$, $a_1 = -2.47$, $a_2 = 15.2$, $b_3 = -1.75$, and the SU(3) Haar measure is
  $$\mathcal{H}(L, \bar{L}) = 1 - 6 L\bar{L} + 4(L^3 + \bar{L}^3) - 3(L\bar{L})^2.$$
  For $\mu = 0$ and real $\Omega$ (and along the $C$-even stationary branch under imaginary $\Omega$), charge-conjugation symmetry gives $L = \bar{L} \in (-1/3, 1)$, where $\mathcal{H}(L, L) = (1 - L)^3(1 + 3L)$ factorizes without catastrophic cancellation as $L \to 1^-$. Under imaginary rotation $\Omega = i\Omega_I$, $C$-breaking admits complex conjugate saddle points $L = r e^{i\phi}$, $\bar{L} = L^* = r e^{-i\phi}$ inside the SU(3) Weyl alcove, which we parametrize smoothly and free of boundary walls via the SU(3) diagonal phase angles $(\alpha_1, \alpha_2)$ with $\alpha_3 = -(\alpha_1 + \alpha_2)$:
  $$L = \frac{1}{3}\sum_{c=1}^{3} e^{i\alpha_c}, \qquad \mathcal{H}(\alpha_1, \alpha_2) = \frac{64}{27}\sin^2\!\frac{\alpha_1-\alpha_2}{2}\sin^2\!\frac{2\alpha_1+\alpha_2}{2}\sin^2\!\frac{\alpha_1+2\alpha_2}{2}.$$

### 1.2 Cylindrical Mode Quantization and Four Boundary Conditions

Dirac fermions of constituent mass $M = g\sigma$ confined to a cylinder of radius $R$ have quantized half-integer total angular momentum $m = \pm(n + 1/2)$ ($n = 0, 1, 2, \dots$), longitudinal momentum $p_z \in (-\infty, \infty)$, and transverse momenta $q_{n,l} = \xi_{n,l}/R$ with dispersion $E_{n,l}(p_z) = \sqrt{p_z^2 + q_{n,l}^2 + M^2}$. We implement four cylindrical boundary conditions:
1. **Spectral BC** (arXiv:2503.17291 Eq. 74, baseline): $\xi_{n,l} = j_{n,l}$ (the $l$-th positive zero of $J_n$). Preserves chiral symmetry at $\rho = R$.
2. **Dirichlet-shifted BC** (mirroring Dirichlet lattice walls, arXiv:2612.16078): $\xi_{n,l} = j_{n+1,l}$. Preserves chiral symmetry at $\rho = R$.
3. **Massless MIT-bag BC**: two branches ($s = \pm 1$, each weight $1/2$) satisfying $J_n(\xi) = s J_{n+1}(\xi)$. Preserves chiral symmetry ($d\xi/dM = 0$).
4. **Exact Massive MIT-bag BC**: two branches satisfying $J_n(\xi) = s\bigl(\sqrt{1 + (MR/\xi)^2} - s MR/\xi\bigr)J_{n+1}(\xi)$, spline-interpolated in $MR$. As proved by Singha et al. (arXiv:2503.17291 Sec. III.A) and confirmed in Sec. 4.3, $d\xi^{(+)}_{n,l}/d(MR)|_{0} > 0$ on the lower-energy $s=+1$ branch generates an explicit boundary chiral-symmetry breaking term $\propto +g T^3/R$ opposing $h = f_\pi m_\pi^2$.

### 1.3 Real vs. Imaginary Rotation Quark Grand Potential and Local Radial Profile

Using the renormalized zero-temperature subtraction (standard in arXiv:2503.17291, where the $\Omega$-independent vacuum contribution is absorbed into the meson potential so no cutoff artifact contaminates rotational derivatives), the volume-averaged thermal quark grand potential at $\mu = 0$ is:
- **Real rotation** ($|\Omega|R < 1$, $\beta = 1/T$, $L = \bar{L}$, including both quark and antiquark branches):
  $$F_q(\sigma, L; T, \Omega) = -\frac{4 N_f N_c T}{\pi^2 R^2}\sum_{n=0}^{\infty}\sum_{l=1}^{\infty} \int_0^\infty dp_z \sum_{\varsigma = \pm 1} \frac{1}{3}\ln\!\left[1 + 3L e^{-\beta(E_{n,l} - \varsigma m\Omega)} + 3L e^{-2\beta(E_{n,l} - \varsigma m\Omega)} + e^{-3\beta(E_{n,l} - \varsigma m\Omega)}\right].$$
- **Imaginary rotation** ($\Omega = i\Omega_I$, $\tilde{\Omega}_I \equiv \beta\Omega_I$, quark imaginary chemical potential phase $\theta_q$, complex $L = r e^{i\phi}$):
  $$F_q(\sigma, r, \phi; T, i\Omega_I, \theta_q) = -\frac{2 N_f N_c T}{\pi^2 R^2}\sum_{n=0}^{\infty}\sum_{l=1}^{\infty} \int_0^\infty dp_z \sum_{\varsigma = \pm 1} \frac{1}{3}\ln\left|1 + 3 L e^{-\beta E_{n,l} + i(\theta_q + \varsigma m\tilde{\Omega}_I)} + 3 L^* e^{-2\beta E_{n,l} + 2i(\theta_q + \varsigma m\tilde{\Omega}_I)} + e^{-3\beta E_{n,l} + 3i(\theta_q + \varsigma m\tilde{\Omega}_I)}\right|^2.$$
  For local radial evaluation at dimensionless radius $x = \rho/R \in [0, 1]$ under spectral BC, each mode $(n, l)$ carries the exact normalized radial density weight
  $$w_{n,l}(\rho) = \frac{J_n^2(\xi_{n,l}\rho/R) + J_{n+1}^2(\xi_{n,l}\rho/R)}{2 J_{n+1}^2(\xi_{n,l})}, \qquad \frac{2}{R^2}\int_0^R w_{n,l}(\rho)\,\rho\,d\rho = 1.$$

### 1.4 Rotating Gluonic Coupling, $K_2 = K_{2,g} + K_{2,q}$ Decomposition, and Pure-Gauge Comparison

To incorporate the dynamical gluonic moment of inertia into the Polyakov potential while preserving exact $\Omega \leftrightarrow i\Omega_I$ analyticity and Takada's $2\pi$-periodicity, we parametrize
$$a_{\rm eff}(T, \Omega) = a(T) + \kappa_g R^2\,\Omega_{\rm eff}^2(\Omega), \qquad \Omega_{\rm eff, per}^2(\Omega) = 4 T^2 \sinh^2\!\left(\frac{\Omega}{2T}\right),$$
and compare directly against the purely quadratic form $\Omega_{\rm eff, quad}^2(\Omega) = \Omega^2$. Under imaginary rotation $\Omega = i\Omega_I$, $\Omega_{\rm eff, per}^2(i\Omega_I) = -4T^2\sin^2(\tilde{\Omega}_I/2)$ is strictly $2\pi$-periodic in $\tilde{\Omega}_I$ (bosonic Matsubara symmetry), whereas $\Omega_{\rm eff, per}^2(\Omega) = \Omega^2 + \mathcal{O}(\Omega^4/T^2)$ agrees identically with $\Omega_{\rm eff, quad}^2$ at $\mathcal{O}(\Omega^2)$.

Following the dimensionless moment-of-inertia convention of Yang & Huang (arXiv:2612.16078v1, Appendix C, Eq. 74) and Braguta et al. (arXiv:2612.29608), we define the **total** dimensionless renormalized moment of inertia $K_2$ and its **gluonic** ($K_{2,g}$) and **quark** ($K_{2,q}$) pieces normalized by the total static PLSM$_q$ pressure $P_0$:
$$K_2 \equiv \frac{\mathcal{I}_{\rm tot}}{P_0 R^2} = K_{2,g} + K_{2,q}, \qquad \mathcal{I}_{\rm tot} \equiv -\left.\frac{\partial^2 \Omega_{\rm pot}}{\partial \Omega^2}\right|_{\Omega = 0} = \mathcal{I}_g + \mathcal{I}_q, \qquad P_0 \equiv -\bigl(\Omega_{\rm pot}(0) - V_M^{\rm vac}\bigr),$$
with
$$K_{2,g} \equiv \frac{\mathcal{I}_g}{P_0 R^2} = \kappa_g \frac{T^4 L^2}{P_0}, \qquad K_{2,q} \equiv \frac{\mathcal{I}_q}{P_0 R^2} > 0,$$
where $\mathcal{I}_g = -\partial^2 V_L/\partial\Omega^2|_0 = \kappa_g R^2 T^4 L^2$.

**Important distinction when comparing to pure-gauge lattice $K_2^{\rm YM}$:** Pure-gauge SU(3) lattice studies measure $K_2^{\rm YM} = \mathcal{I}_g^{\rm YM}/(P_0^{\rm YM} R^2)$ above the pure-glue deconfinement temperature $T_c^{\rm YM}$ in a square lattice of half-width $R = a L_s/2$, where there are no quarks and the denominator is the positive pure-glue pressure $P_0^{\rm YM}$ (yielding the continuum fit $K_2^{\rm YM}(T) = 2.23 - 1.11/(T/T_c - 1) \in [-38.7, -5]$ for $1 \le T/T_c \lesssim 1.15$, arXiv:2612.16078 App. C). In our 2-flavor PLSM$_q$ model at $T = T_\chi \approx 216$–$239$ MeV (below $T_0 = 270$ MeV), two distinctions arise:
1. **$K_{2,g}$ vs. total $K_2$:** Because quarks carry a large positive inertia $K_{2,q} \in [+3.65, +7.82]$, the gluonic piece $K_{2,g}$ and the total $K_2 = K_{2,g} + K_{2,q}$ differ substantially—in fact, at $R = 2, 3, 5$ fm ($T_0 = 270$ MeV), total $K_2$ is still *positive* at the chiral sign-flip threshold even though $K_{2,g} < 0$ (Sec. 3.3).
2. **Pressure normalization ($P_0$ vs. $P_0^{\rm YM}$):** At $T_\chi < T_0 = 270$ MeV, the total pressure $P_0/T^4 \approx 0.17$–$0.31$ is composed of quark pressure $P_q/T^4 \approx 0.66$–$0.72$, a negative Polyakov-potential contribution $P_g/T^4 = -V_L(L_0)/T^4 \approx -0.34$ to $-0.39$ (since $L_0 > 0$ is quark-induced below $T_0$), and meson contribution $P_M/T^4 \approx -0.07$ to $-0.11$. Consequently, pure-gauge $K_2^{\rm YM}$ cannot be equated one-to-one with either $K_{2,g}$ or total $K_2$: it provides only an order-of-magnitude benchmark for the sign and strength of the nonperturbative gluonic sector. For normalization-independent reference, we also report $\mathcal{I}_g^{\rm crit,\;\chi}/(R^2 T^4) = \kappa_g^{\rm crit,\;\chi} L^2$ and $\mathcal{I}_q/(R^2 T^4)$ in Sec. 3.3.

---

## 2. Theorem 1: Finite-$R$ Analyticity Strip, Located Complex Lee–Yang Singularities, Takada $C$-Breaking, and $R \to \infty$ Fractal Pinching

### 2.1 Statement and Proof of Theorem 1

**Theorem 1 (Finite-$R$ Analyticity Strip, Followed $C$-Even Branch Radius, and Global-Minimum Obstructions).** *For any fixed finite radius $R > 0$, temperature $T > 0$, real quark mass $M = g\sigma \ge 0$, and real Polyakov loop $L \in (-1/3, 1)$ (or $L = 1$ in pure LSM$_q$, where $V_L = 0$), under Spectral, Dirichlet, or MIT-bag boundary conditions:*
1. *(Causality Bound and Exact Holomorphy Strip)* Every transverse mode obeys $\xi_{n,l}/(n + 1/2) \ge \xi_{n,1}/(n+1/2) > 1$ for all $n \ge 0, l \ge 1$, with $\lim_{n\to\infty} \xi_{n,1}/(n+1/2) = 1^+$ (via $\xi_{n,1} = n + 1.85576\,n^{1/3} + \mathcal{O}(n^{-1/3})$ for Bessel zeros and $\xi_{n,1}^{\rm MIT} > n + 1/2$). For any complex $\Omega \in \mathbb{C}$ in the compact sub-strip $|\operatorname{Re}\Omega| \le (1-\delta)/R$ ($\delta > 0$), every mode satisfies $\operatorname{Re}[E_{n,l}(p_z) - \varsigma m\Omega] \ge \delta\sqrt{p_z^2 + q_{n,l}^2 + M^2} > 0$, so $|u_\varsigma| = |e^{-\beta(E_{n,l} - \varsigma m\Omega)}| < 1$ strictly. Moreover, the cubic Polyakov determinant factors as $D(u, L) = 1 + 3Lu + 3Lu^2 + u^3 = (1 + u)\bigl(1 + (3L - 1)u + u^2\bigr)$, whose quadratic factor has discriminant $(3L-1)^2 - 4 = 3(L-1)(3L+1) \le 0$ on $L \in [-1/3, 1]$ and root product $1$ (verified in `verify_theorems_symbolic.py`); hence **all three roots of $D(u, L) = 0$ lie strictly on $|u| = 1$**, guaranteeing $D(u_\varsigma, L) \ne 0$ everywhere inside $|\operatorname{Re}\Omega| < 1/R$. Uniform convergence of the mode sum and $p_z$ integral, together with entirety of $V_L$ in $\Omega$, proves that $\Omega_{\rm pot}(\sigma, L; T, \Omega)$ is **holomorphic and strictly even in $\Omega$** throughout the vertical strip $|\operatorname{Re}\Omega| < 1/R$ (equivalently holomorphic in $w = \Omega^2$ on the parabolic domain $|w| + \operatorname{Re} w < 2/R^2$). Conversely, the $p_z = 0$ endpoint singularities where $u_\varsigma$ hits a root $e^{i\theta_j}$ of $D(u, L)=0$ occur at $\Omega_{n,1,k}^\pm = \pm\frac{\sqrt{(\xi_{n,1}/R)^2 + M^2}}{n+1/2} + i\frac{T}{n+1/2}(\theta_j + 2\pi k)$ ($k \in \mathbb{Z}$), which accumulate densely along $\operatorname{Re}\Omega = \pm 1/R$ as $n \to \infty$; thus $\operatorname{Re}\Omega = \pm 1/R$ is the exact natural boundary of fixed-$(\sigma, L)$ $F_q$, whose Taylor series around $\Omega = 0$ has exact radius of convergence $1/R$.
2. *(Exact Analyticity Radius of the Followed $C$-Even Branch vs. Global-Minimum $C$-Breaking Onset)* At any non-degenerate $C$-even static minimum $(\sigma_0, L_0)$ ($\operatorname{Im} L_0 = 0$, $L_0 \in (-1/3, 1)$, $\det\mathcal{M}_{2\times 2}(T, 0) > 0$), the holomorphic implicit-function theorem guarantees that the **followed $C$-even stationary branch** $(\sigma_{C\text{-even}}(\Omega), L_{C\text{-even}}(\Omega))$ and its grand potential are holomorphic functions of $w = \Omega^2$ on a nonempty open disk $|\Omega| < \Omega_{\rm branch}(R, T)$, where Taylor coefficients around $\Omega = 0$ obey $c_{2n}^{\rm imag} = (-1)^n c_{2n}^{\rm real}$ identically for all $n \ge 1$. The exact Taylor convergence radius of this followed $C$-even branch is bounded by the light cylinder and by the nearest principal-sheet singularity inside $|\operatorname{Re}\Omega| < 1/R$:
   $$\Omega_{\rm branch}(R, T) = \min\!\left(\frac{1}{R},\; |\Omega_{\rm sing}(R, T)|\right),$$
   where $\Omega_{\rm sing}(R, T)$ is the nearest complex-$\Omega$ singularity of the followed $C$-even branch in $|\operatorname{Re}\Omega| < 1/R$—in our crossover benchmarks, a **Lee–Yang / spinodal branch point** $\Omega_{\rm LY}(R, T)$ solving $g_\sigma = g_L = \det\mathcal{M}_{2\times 2}(\sigma, L; \Omega_{\rm LY}^2) = 0$ (or, in principle, a complex-branch zero of $D(u_\varsigma, L(\Omega))$, $E_{n,l}(\sigma(\Omega))$, or $L(\Omega) \in \{1, -1/3\}$, none of which occur before $\Omega_{\rm LY}$ in any benchmark below).
   *Distinction from first-order $C$-breaking transitions:* A **first-order** Takada $C$-breaking transition at $\Omega_I = \Omega_{I,C}(R, T)$ is a free-energy level crossing where a distinct $C$-broken minimum ($\phi \approx 2\pi/3$) drops below the $C$-even minimum. It creates a first-order kink in the **global-minimum** free energy along the imaginary axis, but **does not by itself make the followed $C$-even branch singular** (its $3\times 3$ Cartesian Hessian remains strictly positive definite at $\Omega_{I,C}$, verified in Table 2.2), and in our $R = 2$ fm benchmarks occurs at $\Omega_{I,C} R = 7.87$–$14.90 \gg 1$, far outside the causal disk $|\Omega|R \le 1$. Thus $\Omega_{I,C}(R, T)$ does *not* bound the Taylor radius $\Omega_{\rm branch}(R, T)$ around $\Omega = 0$, but instead sets an independent imaginary-axis validity limit $\Omega_I < \Omega_{I,C}(R, T)$ for wide-window continuations (e.g., Padé or rational fits at $\tilde{\Omega}_I \sim \mathcal{O}(\pi)$) fitted to global-minimum equilibrium data.
3. *(Exact Takada Periodicity and $R \to \infty$ Fractal Pinching)* Under $\Omega_{\rm eff, per}^2$, shifting $\tilde{\Omega}_I \to \tilde{\Omega}_I + 2\pi$ multiplies $e^{\pm i m \tilde{\Omega}_I} = e^{\pm i(n + 1/2)\tilde{\Omega}_I}$ by $-1 = e^{\pm i\pi}$ while leaving $\Omega_{\rm eff, per}^2$ strictly invariant, proving the exact identity $\Omega_{\rm pot}(\tilde{\Omega}_I + 2\pi, \theta_q) = \Omega_{\rm pot}(\tilde{\Omega}_I, \theta_q + \pi)$ (Takada, arXiv:2608.25849). At finite $R$, the mode spectrum truncates effectively at $m_{\max} \sim RT$, smoothing the unbounded rational $\nu = \tilde{\Omega}_I/(2\pi) = p/q$ fractal peaks/dips (arXiv:2609.34858, arXiv:2610.07779) over an angular width $\Delta\tilde{\Omega}_I \sim \mathcal{O}(1/(RT))$ that pinches to zero as $RT \to \infty$. $\square$

### 2.2 Numerical Verification of Theorem 1

#### Table 2.1: Exact Mode Causality Ratios $\xi_{n,1}/(n + 1/2) > 1$ (`theorem1.causality_mode_ratios`)

| $n$ | $m = n + 1/2$ | Spectral $\xi_{n,1}/m$ | Dirichlet $\xi_{n,1}/m$ | Massless MIT-bag $\xi_{n,1}/m$ |
|---:|---:|---:|---:|---:|
| 0 | 0.5 | 4.80965 | 7.66341 | 2.86939 |
| 1 | 1.5 | 2.55447 | 3.42375 | 1.75325 |
| 2 | 2.5 | 2.05425 | 2.55206 | 1.50758 |
| 10 | 10.5 | 1.37862 | 1.48475 | 1.17863 |
| 50 | 50.5 | 1.13103 | 1.15169 | 1.06041 |
| 120 | 120.5 | 1.07355 | 1.08205 | 1.03353 |

#### Table 2.2: First-Order Takada $C$-Breaking Onsets and $C$-Even 3D Hessian Stability at $R = 2.0$ fm (`theorem1.takada_c_breaking`, 41-point scan on $\tilde{\Omega}_I/\pi \in [0, 2]$)

At every first-order onset $\tilde{\Omega}_{I,C}/\pi$, we report both the physical dimensionless velocity $\Omega_{I,C} R = \tilde{\Omega}_{I,C} \cdot RT$ and the Cartesian $3\times 3$ Hessian $(M_{\sigma\sigma}, \det\mathcal{M}_{2\times 2}, M_{L_i L_i})$ of the followed $C$-even stationary branch ($\operatorname{Im} L = 0$, signed real $L_r \in (-1/3, 1)$) evaluated at $\Omega_{I,C}$:

| $T$ (MeV) | $\kappa_g$ | $\tilde{\Omega}_{I,C}/\pi$ | $\Omega_{I,C} R$ | $\max \operatorname{Im} L$ | $\phi(2\pi)/\pi$ | Followed $C$-even at $\Omega_{I,C}$: $L_r$, $\det\mathcal{M}_{2\times 2}$, $M_{L_i L_i}$ |
|---:|---:|---:|---:|---:|---:|---|
| 215.0 | 0.0 | None | — | 0.0000 | 1.0000 | Global minimum stays $C$-even across $[0, 2\pi]$ |
| 215.0 | $-20.0$ | **1.15** | **7.87** | **0.8421** | 1.0000 | $L_r = +0.9723$, $\det\mathcal{M}_2 = +9.66$, $M_{L_i L_i} = +6.24\times 10^3 > 0$ (stable) |
| 230.0 | 0.0 | None | — | 0.0000 | 1.0000 | Global minimum stays $C$-even across $[0, 2\pi]$ |
| 230.0 | $-20.0$ | **1.20** | **8.79** | **0.8480** | 1.0000 | $L_r = +0.9792$, $\det\mathcal{M}_2 = +18.85$, $M_{L_i L_i} = +1.58\times 10^4 > 0$ (stable) |
| 260.0 | 0.0 | **1.80** | **14.90** | 0.4558 | 0.6696 | $L_r = -0.0466$, $\det\mathcal{M}_2 = +1.89\times 10^{-2}$, $M_{L_i L_i} = +9.28\times 10^{-3} > 0$ (stable) |
| 260.0 | $-20.0$ | **1.20** | **9.93** | **0.8561** | 0.6696 | $L_r = +0.9886$, $\det\mathcal{M}_2 = +68.62$, $M_{L_i L_i} = +1.08\times 10^5 > 0$ (stable) |
| 300.0 | 0.0 | **0.95** | **9.07** | 0.5775 | 0.6678 | $L_r = +0.6038$, $\det\mathcal{M}_2 = +3.63\times 10^{-2}$, $M_{L_i L_i} = +2.57 > 0$ (stable) |
| 300.0 | $-20.0$ | **1.20** | **11.46** | **0.8611** | 0.6678 | $L_r = +0.9944$, $\det\mathcal{M}_2 = +304.0$, $M_{L_i L_i} = +1.04\times 10^6 > 0$ (stable) |

*Key physical findings:*
1. **Non-singularity of the followed $C$-even branch and scale separation from $|\Omega|R \le 1$:** Across all six $C$-breaking transitions, the onset lies at **$\Omega_{I,C} R \in [7.87, 14.90] \gg 1$**—nearly an order of magnitude outside the causal disk $|\Omega|R \le 1$—and the followed $C$-even stationary branch has a strictly positive-definite $3\times 3$ Cartesian Hessian ($M_{\sigma\sigma} > 0$, $\det\mathcal{M}_{2\times 2} > 0$, $M_{L_i L_i} > 0$) right through the level crossing (even at $T = 260$ MeV, $\kappa_g = 0$, where $L_r$ passes smoothly through $0$ to $-0.0466$). Hence these transitions do not limit the small-$\Omega$ Taylor radius $\Omega_{\rm branch}(R, T)$.
2. **Global-minimum boundary for wide-window imaginary-axis fits:** Even near the static crossover ($T = 215$–$230$ MeV), where static-Polyakov models ($\kappa_g = 0$) exhibit no $C$-breaking on $[0, 2\pi]$, negative gluonic inertia ($\kappa_g = -20$) increases $a_{\rm eff}(T, i\Omega_I) = a(T) + 4|\kappa_g|(RT)^2\sin^2(\tilde{\Omega}_I/2)$, triggering a hard first-order global-minimum transition to $\phi \approx 2\pi/3$ at $\tilde{\Omega}_{I,C}/\pi = 1.15$–$1.20$ that terminates smooth global-minimum fits on $\tilde{\Omega}_I \sim \mathcal{O}(\pi)$. (At $\tilde{\Omega}_I = 2\pi$, $\sin^2(\pi)=0$ restores the exact static gluonic coupling, so $\phi(2\pi)/\pi$ is identical for $\kappa_g = 0$ and $\kappa_g = -20$, matching the Roberge–Weiss $\theta_q = \pi$ point.)

#### Table 2.3: Finite-$R$ Fractal Pinching Width $\Delta\tilde{\Omega}_I/\pi$ vs. $RT$ in LSM$_q$ at $\rho = R/2$ (`theorem1.fractal_pinching`)

In the unbounded far field (arXiv:2609.34858), irrational $\nu = \tilde{\Omega}_I/(2\pi)$ returns to the broken vacuum ($\sigma/f_\pi \approx 1$), while odd-$p+q$ rationals $\nu = p/q$ produce chiral-restoration dips whenever $T/q > T_c = 146.5$ MeV. Measuring the half-width at half-maximum (HWHM) of both the $\nu = 0$ origin basin ($T = 220$ MeV $> T_c$) and the $\nu = 1/2$ rational dip ($T = 350$ MeV, $T/2 = 175$ MeV $> T_c$) quantitatively confirms $\Delta\tilde{\Omega}_I \propto 1/(RT)$:

| $RT$ | $\nu = 0$ ($T=220$ MeV): dip $\to$ plat | HWHM$/\pi$ | $(RT)\cdot\text{HWHM}/\pi$ | $\nu = 1/2$ ($T=350$ MeV): dip $\to$ plat | HWHM$/\pi$ | $(RT)\cdot\text{HWHM}/\pi$ |
|---:|---|---:|---:|---|---:|---:|
| 0.5 | $0.838 \to 0.942$ | 0.4395 | 0.220 | $0.998 \to 0.998$ (gapped) | — | — |
| 1.0 | $0.144 \to 0.860$ | 0.3911 | 0.391 | $0.913 \to 0.913$ (gapped) | — | — |
| 1.5 | $0.077 \to 0.915$ | 0.3758 | 0.564 | $0.720 \to 0.720$ (gapped) | — | — |
| 2.0 | $0.063 \to 0.963$ | 0.3209 | 0.642 | $0.461 \to 0.717$ | 0.1450 | 0.290 |
| 3.0 | $0.056 \to 0.998$ | 0.2334 | 0.700 | $0.191 \to 0.977$ | 0.1198 | 0.359 |
| 4.0 | $0.054 \to 1.006$ | **0.1801** | **0.720** | $0.144 \to 1.042$ | **0.1017** | **0.407** |

At large $RT$, the origin analyticity basin pinches cleanly as $\Delta\tilde{\Omega}_I^{(0)}/\pi \simeq 0.72/(RT)$ (i.e., fixed linear velocity $\Omega_I R \approx 2.26$), and the $\nu = 1/2$ fractal dip pinches monotonically from $0.1450\pi$ ($RT=2$) to $0.1017\pi$ ($RT=4$).

#### Table 2.4: Located Complex Lee–Yang Branch Points and Fixed-$T$ Condensate Continuation Breakdown Across $RT \in [0.5, 4.0]$ (`theorem1.continuation_benchmark`)

Evaluated at $T = T_{1/2}(0, R)$ across six aspect ratios matching lattice geometries (arXiv:2307.05755, arXiv:2612.16078). To determine the exact analyticity radius $\Omega_{\rm branch}(R, T)$ directly rather than relying on low-order series ratios, we analytically continue the $C$-even equations to complex $(\sigma, L, w = \Omega^2) \in \mathbb{C}^3$ (`RotatingPLSMq.locate_lee_yang_singularity`), solve $(g_\sigma, g_L, \det\mathcal{M}_{2\times 2}) = (0, 0, 0)$ via complex Newton to residual $\le 10^{-14}$, verify straight-line principal-sheet path tracking from $w = 0$ to $0.999\,w_{\rm LY}$ (finding $\min|D| > 0.99$ and square-root scaling ratio $|\sigma(0.999\,w_{\rm LY}) - \sigma_{\rm LY}| / |\sigma(0.9999\,w_{\rm LY}) - \sigma_{\rm LY}| = 3.15$–$3.18$ vs. exact $\sqrt{10} = 3.162$), and **certify via the Argument Principle** that $\det\mathcal{M}_{2\times 2}(w)$ has zero winding number ($|\text{wind}| \le 2.2\times 10^{-12}$) and zero monodromy ($\le 10^{-12}$) around $|w| = 0.92\,|w_{\rm LY}|$, proving no closer singularity exists on the principal sheet. For comparison, we also list the low-order ratio heuristic $\sqrt{|c_4/c_6|}R$ (extracted on $\Omega_I R \le 0.04$) alongside Taylor `[2], [4], [6]` and Padé `[2/2], [4/2]` errors extrapolated from $\Omega_I R \le 0.25$ (to $\Omega R = 0.25$) and $\Omega_I R \le 0.60$ (to $\Omega R = 0.50$):

| Setup | $RT$ | $R$ (fm) | $T_{1/2}$ (MeV) | **Exact $|\Omega_{\rm LY}|R$** ($\operatorname{Re} \pm i\operatorname{Im}$) | Heuristic $\sqrt{|c_4/c_6|}R$ | Win $0.25 \to \Omega R=0.25$: T2 / T4 / T6 / P22 / P42 | Win $0.60 \to \Omega R=0.50$: T2 / T4 / T6 / P22 / P42 |
|---|---:|---:|---:|---|---:|---|---|
| `static_kg0` | 0.69 | 0.45 | 303.6 | **0.778** ($0.723 \pm 0.287i$) | 2.220 | 6.3% / **0.1%** / **0.0%** / 0.2% / **0.0%** | 24.7% / **2.8%** / **1.5%** / 4.4% / **1.1%** |
| `static_kg0` | 1.11 | 0.90 | 244.2 | **0.657** ($0.588 \pm 0.293i$) | 2.011 | 7.4% / **0.1%** / **0.1%** / 0.7% / **0.1%** | 27.1% / **1.0%** / 7.0% / 14.4% / 6.4% |
| `static_kg0` | 1.56 | 1.35 | 229.4 | **0.502** ($0.417 \pm 0.280i$) | 0.533 | 5.5% / 1.8% / **0.6%** / 2.4% / **0.6%** | 14.7% / 18.3% / 32.1% / 34.5% / 29.6% |
| `static_kg0` | 2.03 | 1.79 | 223.6 | **0.380** ($0.300 \pm 0.234i$) | 0.221 | 2.4% / 6.6% / **2.2%** / 7.4% / **1.8%** | 0.5%$^*$ / 62.9% / 64.3% / 131.1% / 64.4% |
| `static_kg0` | 2.98 | 2.69 | 218.9 | **0.252** ($0.196 \pm 0.158i$) | 0.121 | 0.8%$^*$ / 28.6% / 17.8% / 36.6% / 16.3% | 4.3%$^*$ / 144.3% / 256.9% / 1529.1% / 447.1% |
| `static_kg0` | 3.94 | 3.59 | 216.9 | **0.198** ($0.157 \pm 0.120i$) | 0.133 | 1.1%$^*$ / 53.7% / 57.3% / 93.6% / 57.2% | 4.1%$^*$ / 174.5% / 395.4% / 485.9% / 1120.6% |
| `lat_kgm20_per` | 0.69 | 0.45 | 303.6 | **0.532** ($0.528 \pm 0.069i$) | 0.658 | 51.7% / 10.7% / **1.8%** / 7.0% / **0.3%** | 100.4% / 67.3% / 39.0% / 100.0% / 73.4% |
| `lat_kgm20_per` | 1.11 | 0.90 | 244.2 | **0.439** ($0.424 \pm 0.112i$) | 0.879 | 28.9% / 3.5% / **0.4%** / **1.0%** / **1.1%** | 65.9% / 11.4% / 30.7% / 266.7% / 139.5% |
| `lat_kgm20_per` | 1.56 | 1.35 | 229.4 | **0.367** ($0.340 \pm 0.137i$) | 0.668 | 22.0% / **4.6%** / **4.9%** / 8.3% / **4.9%** | 36.7% / 59.9% / 146.6% / 456.6% / 545.6% |
| `lat_kgm20_per` | 2.03 | 1.79 | 223.6 | **0.322** ($0.238 \pm 0.217i$) | 0.287 | 13.4% / 18.3% / 11.9% / 23.8% / 12.9% | 13.2% / 132.1% / 290.6% / 428.2% / 12487% |
| `lat_kgm20_per` | 2.98 | 2.69 | 218.9 | **0.238** ($0.160 \pm 0.175i$) | 0.051 | 3.8%$^*$ / 54.1% / 29.1% / 66.3% / 27.6% | 19.9% / 251.5% / 585.2% / 393.1% / 827.8% |
| `lat_kgm20_per` | 3.94 | 3.59 | 216.9 | **0.200** ($0.126 \pm 0.156i$) | 0.120 | 17.5% / 90.7% / 50.8% / 113.6% / 52.1% | 44.0% / 343.1% / 840.0% / 393.1% / 613.0% |

$^*$ Small `T2` error at a single point reflects an accidental inflection crossing of the sigmoid $\sigma(\Omega^2)$, while higher orders (`T4, T6, P22, P42`) diverge once the target lies outside the exact Lee–Yang convergence disk $|\Omega_{\rm LY}|R$ (`lat_kgm20_quad` matches `lat_kgm20_per` closely across all six $RT$: exact $|\Omega_{\rm LY}|R = 0.546, 0.441, 0.367, 0.322, 0.238, 0.200$, all argument-principle certified).

*Why exact singularity location improves on the low-order ratio heuristic:* For a complex-conjugate pair $w_{\rm LY} = |w_{\rm LY}| e^{\pm i\alpha}$, Taylor coefficients oscillate as $c_{2n} \sim A |w_{\rm LY}|^{-n}\cos(n\alpha + \phi_0)$, so the low-order heuristic $\sqrt{|c_4/c_6|}R$ artificially blows up past $1$ whenever $c_6$ is small (giving $2.22$ and $2.01$ at $RT = 0.69, 1.11$ even though the true branch point is already at $0.778$ and $0.657 < 1$!) and dips non-monotonically when $c_4$ crosses near zero (giving $0.051 \to 0.120$ for `lat_kgm20_per` at $RT = 2.98 \to 3.94$, precisely where $w_{\rm LY} R^2$ rotates across the imaginary $w$-axis from $+0.0096 + 0.1034i$ at $RT=2.03$ to $-0.0051 + 0.0562i$ at $RT=2.98$ and $-0.0083 + 0.0393i$ at $RT=3.94$, reflecting imaginary-axis Polyakov sharpening). Directly locating $w_{\rm LY}$ removes these artifacts completely: **in all 18 cases, the certified exact $|\Omega_{\rm LY}|R$ lies strictly inside $|\Omega|R < 1$ and shrinks strictly monotonically with $RT$** (as $|\Omega_{\rm LY}|R \approx 0.75/(RT)$ for `static_kg0` at $RT \ge 1.1$). Resolution convergence at $RT = 2.03$ (`theorem1.lee_yang_convergence`) confirms agreement to $1.90\times 10^{-9}$ (`static_kg0`: $0.380204$) and $1.75\times 10^{-9}$ (`lat_kgm20_per`: $0.322325$) between $(78, 55, 40)$ and $(118, 90, 70)$. Extrapolating fixed-$T$ condensates beyond $|\Omega_{\rm LY}|R$ inevitably causes Taylor divergence and spurious Padé poles—directly reproducing the fixed-$T$ Taylor breakdown noted on the lattice (arXiv:2307.05755). As shown in Sec. 3.4, tracking the smooth crossover curve $T_\chi(\Omega_I)$ instead removes this fixed-$T$ Lee–Yang obstruction at moderate $\Omega$.

---

## 3. Theorem 2: Exact Coupled Chiral–Polyakov Sign-Flip Criterion & Three-Regime Phase Diagram

### 3.1 Exact Algebraic Lemmas (Symbolically Verified)

Define the Polyakov-modified Fermi–Dirac occupancy $n_L(x) \equiv \frac{Lu + 2Lu^2 + u^3}{D(u, L)}$ with $u = e^{-x} \in (0, 1)$, $D(u, L) = 1 + 3Lu + 3Lu^2 + u^3$, and $g(x, L) \equiv \frac{1}{3}\ln D(e^{-x}, L)$, so that $-\partial_x g = n_L(x)$ and $\partial_x^2 g = -n_L'(x)$. Expanding $F_q$ to $\mathcal{O}(\Omega^2)$ around $\Omega = 0$ gives $F_q(\sigma, L; T, \Omega) = F_q(\sigma, L; T, 0) - \frac{1}{2}\mathcal{I}_q(\sigma, L; T)\Omega^2 + \mathcal{O}(\Omega^4)$, where
$$\mathcal{I}_q(\sigma, L; T) = \frac{8 N_f N_c}{ \pi^2 R^2 T} \sum_{n,l} m_n^2 \int_0^\infty dp_z\,\bigl[-n_L'(\beta E_{n,l})\bigr].$$

**Lemma 1 (Universal Signs of Quark Inertia and Cross-Susceptibility).** *For all $R > 0$, $T > 0$, $\sigma > 0$, $L \in (0, 1]$, and every positive $\sigma$-independent mode spectrum $\{q_{n,l}\}$:*
- **(1a) Positive quark moment of inertia ($\mathcal{I}_q > 0$):**
  $$D^2\bigl(-n_L'(x)\bigr) = u\bigl(L + 4Lu + (3 + 3L^2)u^2 + 4Lu^3 + Lu^4\bigr) > 0 \implies \mathcal{I}_q > 0.$$
- **(1b) Positive chiral–Polyakov cross-Hessian ($M_{\sigma L} \equiv \partial^2\Omega_{\rm pot}/\partial\sigma\partial L > 0$):**
  $$D^2\,\frac{\partial n_L}{\partial L} = u(1-u)(1+u)^3 > 0 \implies M_{\sigma L} = \frac{8 N_f N_c g^2\sigma}{\pi^2 R^2}\sum_{n,l}\int_0^\infty \frac{dp_z}{E_{n,l}}\,\frac{\partial n_L}{\partial L} > 0.$$
- **(1c) Strictly negative mass derivative of quark inertia ($\partial_\sigma \mathcal{I}_q < 0$):** Differentiating $\mathcal{I}_q$ with respect to $\sigma$ brings down $-n_L''(x)\,\beta g^2\sigma/E$. Setting $u = 1/(1+w)$ and $L = 1/(1+s)$ with $w > 0, s \ge 0$, exact polynomial division yields
  $$(1+w)^7(1+s)^3\,\frac{n_L''(x)\,D^3}{1 - u} = \sum_{a,b} c_{a,b}\, s^a w^b,$$
  which consists of **26 monomials with strictly positive integer coefficients** ($\min c_{a,b} = 1$, $\max c_{a,b} = 648$, verified in `verify_theorems_symbolic.py`). Hence $-n_L''(x) < 0$ pointwise everywhere, proving **$\partial_\sigma \mathcal{I}_q < 0$ universally**.
- **(1d–1e) Strictly positive Polyakov derivative of quark inertia ($\partial_L \mathcal{I}_q > 0$):** Using the exact identity $h_L(E) \equiv \partial_L g(E, L) = \frac{u + u^2}{D} = \frac{1}{2\cosh E + 3L - 1}$ (where $E = \sqrt{k^2 + x_0^2}$ with $k = \beta p_z$, $x_0 = \beta\sqrt{q_{n,l}^2 + M^2} > 0$), each mode integral in $\partial_L \mathcal{I}_q$ is $J(x_0, L) = \int_0^\infty h_L''(\sqrt{k^2+x_0^2})\,dk$. Using the exact identity $h_L''(E) = \frac{d}{dk}\!\bigl(k\,h_L'(E)/E\bigr) + \frac{x_0^2}{E}\frac{d}{dE}\!\bigl(h_L'(E)/E\bigr)$ (for all $k \ge 0$ with $E \ge x_0 > 0$) and integrating over $k \in [0, \infty)$ eliminates the total derivative $\bigl[k\,h_L'(E)/E\bigr]_0^\infty = 0$ identically, yielding
  $$J(x_0, L) = \int_0^\infty \frac{x_0^2}{E}\frac{d}{dE}\!\left(\frac{h_L'(E)}{E}\right) dk.$$
  Differentiating directly, $\frac{d}{dE}[h_L'(E)/E] = N(E, L) / [E^2(2\cosh E + 3L - 1)^3]$ where $N(E, L)$ is linear in $L$ with strictly negative slope $\partial_L N = 6(\sinh E - E\cosh E) < 0$ for all $E > 0$. Therefore $N(E, L) \ge N(E, 1) = 2(E\cosh 2E + \sinh 2E - 2E\cosh E + 2\sinh E - 3E)$ on $L \in [0, 1]$. Expanding $N(E, 1)$ in powers of $E$ gives $N(E, 1) = \sum_{n=1}^{\infty} c_{2n+1} E^{2n+1}$ with
  $$c_{2n+1} = \frac{2}{(2n+1)!}\bigl[(2n+3)2^{2n} - 4n\bigr] > 0 \quad \forall n \ge 1.$$
  Hence $J(x_0, L) > 0$ for every mode $(n, l)$ and every $L \in [0, 1]$, proving **$\partial_L \mathcal{I}_q > 0$ universally**. $\square$

### 3.2 Theorem 2: Coupled Hessian Inversion, Universal No-Go, and Closed-Form Thresholds

Differentiating the coupled equilibrium equations $\partial_\sigma \Omega_{\rm pot} = 0$, $\partial_L \Omega_{\rm pot} = 0$ with respect to $w = \Omega^2$ at $w = 0$ gives the exact linear-response system
$$\begin{pmatrix} M_{\sigma\sigma} & M_{\sigma L} \\ M_{\sigma L} & M_{LL} \end{pmatrix} \begin{pmatrix} \partial\sigma/\partial\Omega^2|_0 \\ \partial L/\partial\Omega^2|_0 \end{pmatrix} = \frac{1}{2}\begin{pmatrix} \partial_\sigma \mathcal{I}_q \\ \partial_L \mathcal{I}_q + \partial_L \mathcal{I}_g \end{pmatrix},$$
where stability of the non-rotating minimum requires $M_{\sigma\sigma} > 0$, $M_{LL} > 0$, and $\det\mathcal{M} \equiv M_{\sigma\sigma} M_{LL} - M_{\sigma L}^2 > 0$. Inverting gives:
$$\left.\frac{\partial\sigma}{\partial\Omega^2}\right|_0 = \frac{M_{LL}\,\partial_\sigma\mathcal{I}_q - M_{\sigma L}\bigl(\partial_L\mathcal{I}_q + \partial_L\mathcal{I}_g\bigr)}{2\det\mathcal{M}}, \qquad \left.\frac{\partial L}{\partial\Omega^2}\right|_0 = \frac{-M_{\sigma L}\,\partial_\sigma\mathcal{I}_q + M_{\sigma\sigma}\bigl(\partial_L\mathcal{I}_q + \partial_L\mathcal{I}_g\bigr)}{2\det\mathcal{M}},$$
and by the implicit-function theorem along the constant-condensate crossover contour $\sigma(T_{1/2}(\Omega^2), \Omega^2) = f_\pi/2$ (with $\partial\sigma/\partial T < 0$),
$$\left.\frac{dT_{1/2}}{d\Omega^2}\right|_0 = -\frac{\partial\sigma/\partial\Omega^2|_0}{\partial\sigma/\partial T|_0} \implies \operatorname{sgn}\!\left(\left.\frac{dT_{1/2}}{d\Omega^2}\right|_0\right) = \operatorname{sgn}\!\left(\left.\frac{\partial\sigma}{\partial\Omega^2}\right|_0\right).$$

**Corollary 2.1 (Universal No-Go for Pure-Quark, Static-Polyakov, and Non-Negative $\partial_L\mathcal{I}_g$ Models).** *Whenever $\partial_L\mathcal{I}_g \ge 0$ (including pure LSM$_q$/NJL, static-Polyakov PLSM$_q$/PNJL with $\kappa_g = 0$, and positive-$\kappa_g$ perturbative gluon models), Lemma 1 implies $\partial_\sigma\mathcal{I}_q < 0$, $\partial_L\mathcal{I}_q > 0$, and $M_{\sigma L} > 0$, so **universally**:*
$$\left.\frac{\partial\sigma}{\partial\Omega^2}\right|_0 < 0, \qquad \left.\frac{\partial L}{\partial\Omega^2}\right|_0 > 0, \qquad \left.\frac{dT_{1/2}}{d\Omega^2}\right|_0 < 0.$$
*No tuning of quark masses, couplings, cylinder radius $R$, or $\sigma$-independent boundary conditions can produce chiral rotational catalysis without a **negative** gluonic Polyakov-loop inertia derivative $\partial_L\mathcal{I}_g < 0$.*

**Theorem 2 (Exact Thresholds and Three-Regime Classification).** *Setting $-\partial_L\mathcal{I}_g > 0$, the deconfinement and chiral responses flip sign at two strictly ordered closed-form thresholds:*
$$\Lambda_d \equiv \partial_L\mathcal{I}_q + \frac{M_{\sigma L}}{M_{\sigma\sigma}}|\partial_\sigma\mathcal{I}_q| \;<\; \Lambda_\chi \equiv \partial_L\mathcal{I}_q + \frac{M_{LL}}{M_{\sigma L}}|\partial_\sigma\mathcal{I}_q|,$$
*whose gap is strictly positive by thermodynamic stability:*
$$\Lambda_\chi - \Lambda_d = \frac{\det\mathcal{M}}{M_{\sigma\sigma} M_{\sigma L}}\,|\partial_\sigma\mathcal{I}_q| > 0.$$
*For $V_L$ with $\mathcal{I}_g = \kappa_g R^2 T^4 L^2$ ($\partial_L\mathcal{I}_g = 2\kappa_g R^2 T^4 L$), these translate directly into critical gluonic couplings $\kappa_g^{\rm crit}$ and **gluonic** dimensionless moments of inertia $K_{2,g}^{\rm crit} = \mathcal{I}_g^{\rm crit}/(P_0 R^2)$:*
$$\kappa_g^{\rm crit,\;\chi} = -\frac{\Lambda_\chi}{2 R^2 T^4 L} < \kappa_g^{\rm crit,\;d} = -\frac{\Lambda_d}{2 R^2 T^4 L} < 0, \qquad K_{2,g}^{\rm crit,\;\chi} = \kappa_g^{\rm crit,\;\chi}\frac{T^4 L^2}{P_0} < K_{2,g}^{\rm crit,\;d} = \kappa_g^{\rm crit,\;d}\frac{T^4 L^2}{P_0} < 0,$$
*while the corresponding **total** dimensionless moments of inertia at threshold are $K_2^{\rm crit,\;d} = K_{2,g}^{\rm crit,\;d} + K_{2,q}$ and $K_2^{\rm crit,\;\chi} = K_{2,g}^{\rm crit,\;\chi} + K_{2,q}$ (whose sign depends on whether $|K_{2,g}^{\rm crit}|$ exceeds the positive quark contribution $K_{2,q}$). This divides the rotating QCD phase response into **three exact regimes**:*
- **Regime I ($K_{2,g} > K_{2,g}^{\rm crit,\;d}$, equivalently $K_2 > K_2^{\rm crit,\;d}$):** Joint suppression ($\partial\sigma/\partial\Omega^2 < 0$, $\partial L/\partial\Omega^2 > 0$, $dT_{1/2}/d\Omega^2 < 0$, $dT_d/d\Omega^2 < 0$).
- **Regime II ($K_{2,g}^{\rm crit,\;\chi} < K_{2,g} < K_{2,g}^{\rm crit,\;d} < 0$, equivalently $K_2^{\rm crit,\;\chi} < K_2 < K_2^{\rm crit,\;d}$):** Split response—confinement catalyzed ($\partial L/\partial\Omega^2 < 0$, $dT_d/d\Omega^2 > 0$) while chiral symmetry breaking remains suppressed ($\partial\sigma/\partial\Omega^2 < 0$, $dT_{1/2}/d\Omega^2 < 0$).
- **Regime III ($K_{2,g} < K_{2,g}^{\rm crit,\;\chi} < 0$, equivalently $K_2 < K_2^{\rm crit,\;\chi}$):** Simultaneous chiral and deconfinement catalysis ($\partial\sigma/\partial\Omega^2 > 0$, $\partial L/\partial\Omega^2 < 0$, $dT_{1/2}/d\Omega^2 > 0$, $dT_d/d\Omega^2 > 0$).

### 3.3 Quantitative Thresholds: Gluonic $K_{2,g}$ vs. Total $K_2 = K_{2,g} + K_{2,q}$ and Pure-Gauge Comparison

#### Table 3.1: Exact Theorem 2 Thresholds at $T = T_\chi(0, R)$ Across $R = 1$–$5$ fm and $T_0 = 208$ MeV (`theorem2.thresholds`)

| $R$ (fm) | $T_0$ (MeV) | $T_\chi, T_d$ (MeV) | $\kappa_g^{\rm crit,\;d}$ | $\kappa_g^{\rm crit,\;\chi}$ | $K_{2,g}^{\rm crit,\;d}$ | **$K_{2,g}^{\rm crit,\;\chi}$** | $K_{2,q}$ | $K_2^{\rm crit,\;d}$ | **$K_2^{\rm crit,\;\chi}$** | $K_2|_{\kappa_g=-20}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.0 | 270 | 238.91, 224.38 | $-2.989$ | $-7.955$ | $-1.974$ | **$-5.254$** | $+3.648$ | $+1.674$ | **$-1.606$** | $-9.56$ |
| 2.0 | 270 | 221.55, 217.97 | $-5.863$ | $-8.653$ | $-3.637$ | **$-5.367$** | $+6.301$ | $+2.663$ | **$+0.933$** | $-6.11$ |
| 3.0 | 270 | 218.02, 216.55 | $-7.357$ | $-9.813$ | $-4.295$ | **$-5.730$** | $+7.128$ | $+2.833$ | **$+1.398$** | $-4.55$ |
| 5.0 | 270 | 215.59, 215.02 | $-8.839$ | $-10.962$ | $-4.932$ | **$-6.117$** | $+7.821$ | $+2.889$ | **$+1.704$** | $-3.34$ |
| 2.0 | 208 | 195.32, 173.51 | $-3.465$ | $-12.849$ | $-1.809$ | **$-6.709$** | $+3.037$ | $+1.228$ | **$-3.672$** | $-7.41$ |

*(Additional fields in `results_data.json`: $\Lambda_d = 0.2267, 0.9847, 2.4450, 7.4759, 0.5691\text{ GeV}^2$; $\Lambda_\chi = 0.6034, 1.4532, 3.2614, 9.2720, 2.1101\text{ GeV}^2$; pressure-independent ratios $\mathcal{I}_g^{\rm crit,\;\chi}/(R^2 T^4) = -1.634, -0.996, -0.994, -1.019, -3.875$ vs. $\mathcal{I}_q/(R^2 T^4) = +1.135, +1.169, +1.236, +1.303, +1.754$; total pressure $P_0/T^4 = 0.3111, 0.1855, 0.1734, 0.1666, 0.5776$.)*

*Key physical takeaways:*
1. **Gluonic vs. total moment of inertia at threshold:** The nearly volume-insensitive band **$-6.12$ to $-5.25$** ($R = 1, 2, 3, 5$ fm, $T_0 = 270$ MeV; $-6.71$ at $T_0 = 208$ MeV) is the **gluonic part $K_{2,g}^{\rm crit,\;\chi}$ only**. Once the positive quark contribution $K_{2,q} \in [+3.65, +7.82]$ is added, the **total** dimensionless moment of inertia $K_2^{\rm crit,\;\chi} = K_{2,g}^{\rm crit,\;\chi} + K_{2,q}$ at the chiral sign-flip threshold is **negative only at $R = 1$ fm ($-1.606$) and $T_0 = 208$ MeV ($-3.672$)**, and is **positive at $R = 2, 3, 5$ fm ($+0.933, +1.398, +1.704$)**! Likewise, the total $K_2$ at the deconfinement threshold $K_2^{\rm crit,\;d} \in [+1.228, +2.889]$ is **strictly positive** in every case. Hence **chiral catalysis does not require the total moment of inertia $K_2$ to be negative**: it requires the *gluonic* contribution $K_{2,g}$ (more generally $\partial_L \mathcal{I}_g$) to be sufficiently negative ($K_{2,g} < K_{2,g}^{\rm crit,\;\chi} < 0$).
2. **Revised comparison with pure-gauge lattice $K_2^{\rm YM}$ (including pure-glue $V_L$ calibration, `theorem2.pure_glue_VL_mapping`):** Pure-gauge SU(3) lattice simulations report $K_2^{\rm YM}(T) = 2.23 - 1.11/(T/T_c - 1) \in [-38.7, -5]$ for $1 \le T/T_c \lesssim 1.15$ (arXiv:2612.16078 App. C), which is a pure-gluon quantity normalized by pure-glue pressure $P_0^{\rm YM}$ at $T > T_c^{\rm YM}$ in a square box. It is therefore **not** directly comparable to our total 2-flavor PLSM$_q$ threshold $K_2^{\rm crit,\;\chi} \in [-1.61, +1.70]$, nor is it normalization-identical to our $P_0$-normalized gluonic part $K_{2,g}^{\rm crit,\;\chi} \in [-6.12, -5.25]$. To make this normalization difference explicit inside our own Polyakov potential $V_L$ ($N_f = 0$), evaluating $T^4 L_{\rm YM}^2 / P_0^{\rm YM}$ at $T/T_0 = 1.02, 1.05, 1.10, 1.15$ yields $5.37, 2.50, 1.50, 1.16$ (2–9$\times$ larger than $T^4 L^2/P_0 \in [0.56, 0.66]$ in 2-flavor PLSM$_q$ at $T_\chi < T_0$). Matching pure-gauge $K_2^{\rm YM, lat} = -53.27, -19.97, -8.87, -5.17$ inside pure-glue $V_L$ thus implies **$\kappa_g^{\rm YM} = -9.92, -7.98, -5.91, -4.47$** (versus $\kappa_g^{\rm crit,\;\chi} \in [-10.96, -7.96]$ and $\kappa_g^{\rm crit,\;d} \in [-8.84, -2.99]$): near $T/T_0 \approx 1.02$–$1.05$, the pure-glue-implied $\kappa_g$ straddles the chiral catalysis threshold and exceeds the deconfinement threshold, while by $T/T_0 \approx 1.10$–$1.15$ it falls into Regime II/I. Meanwhile, our illustrative Regime III benchmark $\kappa_g = -20$ (giving $K_{2,g} = -12.41$, total $K_2 = -6.11 < 0$ at $R = 2$ fm) represents a stronger negative gluonic coupling (corresponding to $K_2^{\rm YM} \approx -50$ at $T/T_0 = 1.05$ and $-30$ at $T/T_0 = 1.10$). Importantly, because total $K_2^{\rm crit,\;\chi}$ is already positive ($+0.93$ to $+1.70$) at $R = 2$–$5$ fm, any dynamical QCD state whose *total* $K_2$ is negative automatically sits well past the chiral catalysis threshold.
3. **Regime II split-response window:** The relative gluonic Regime II window $(K_{2,g}^{\rm crit,\;d} - K_{2,g}^{\rm crit,\;\chi})/|K_{2,g}^{\rm crit,\;\chi}|$ narrows as $R$ grows and $T_\chi - T_d \to 0$ (from $62\%$ at $R=1$ fm to $19\%$ at $R=5$ fm), and widens to $73\%$ when $T_0 = 208$ MeV increases the static splitting $T_\chi - T_d = 21.8$ MeV.

**Exact vs. Finite-Difference Verification of $dT_{1/2}/d\Omega^2|_0$ at $R = 2.0$ fm ($T_{1/2}(0) = 222.01$ MeV, `theorem2.crossover_curvature_check`):**
- $\kappa_g = 0.0$ (Regime I; $K_{2,g} = 0$, $K_2 = +6.30$): exact $-3.006432\text{ GeV}^{-1}$ vs. central real/imag FD ($\Omega R = 0.05$) $-3.006043\text{ GeV}^{-1}$ (rel. err. $1.29\times 10^{-4}$; $C_2 \equiv \frac{1}{T_{1/2} R^2}\frac{dT_{1/2}}{d\Omega^2} = -0.1318$).
- $\kappa_g = -7.2$ (Regime II; $K_{2,g} = -4.47$, $K_2 = +1.83$): exact $-0.525620\text{ GeV}^{-1}$ vs. FD $-0.525569\text{ GeV}^{-1}$ (rel. err. $9.69\times 10^{-5}$; $C_2 = -0.0230$).
- $\kappa_g = -20.0$ (Regime III; $K_{2,g} = -12.41$, $K_2 = -6.11$): exact **$+3.884713\text{ GeV}^{-1}$** vs. FD **$+3.884123\text{ GeV}^{-1}$** (rel. err. $1.52\times 10^{-4}$; $C_2 = +0.1703$).

### 3.4 Full Bounded-Cylinder Real vs. Imaginary Phase Diagrams & Direct $T_c(\Omega_I) \to T_c(\Omega)$ Continuation

#### Table 3.2: Real vs. Imaginary Crossover Shifts ($\Delta T_\chi, \Delta T_{1/2}, \Delta T_d$ in MeV) at $R = 2.0$ fm (`theorem2.phase_curves_R2`)

| Setup ($T_\chi(0), T_d(0)$ MeV) | $|\Omega|R$ | Real $\Delta T_\chi$ | Real $\Delta T_{1/2}$ | Real $\Delta T_d$ | Imag $\Delta T_\chi$ | Imag $\Delta T_{1/2}$ | Imag $\Delta T_d$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| **A: LSM$_q$** (164.95, —) | 0.25 | $-1.89$ | $-1.87$ | — | $+1.84$ | $+1.82$ | — |
| | 0.50 | $-7.95$ | $-7.88$ | — | $+7.06$ | $+6.98$ | — |
| | 0.70 | $-16.84$ | $-16.70$ | — | $+13.21$ | $+13.06$ | — |
| **B: PLSM$_q$ static** $\kappa_g=0$ (221.54, 217.98) | 0.25 | $-1.82$ | $-1.88$ | $-1.60$ | $+1.69$ | $+1.78$ | $+1.50$ |
| | 0.50 | $-8.05$ | $-8.32$ | $-7.16$ | $+6.26$ | $+6.58$ | $+5.48$ |
| | 0.70 | $-18.49$ | $-19.01$ | $-16.92$ | $+11.27$ | $+11.84$ | $+9.77$ |
| **C1: Pert. $K_{2,g} > 0$** $\kappa_g=+5$ (221.53, 217.98) | 0.25 | $-2.84$ | $-2.88$ | $-2.86$ | $+2.86$ | $+2.88$ | $+2.90$ |
| | 0.50 | $-11.50$ | $-11.64$ | $-11.44$ | $+11.65$ | $+11.69$ | $+11.88$ |
| | 0.70 | $-23.50$ | $-23.85$ | $-23.16$ | $+23.86$ | $+23.81$ | $+24.57$ |
| **C2: Regime II Split** $\kappa_g=-7.2$ (221.54, 217.98) | **0.25** | **$-0.27$** | **$-0.41$** | **$+0.28$** | **$+0.09$** | **$+0.24$** | **$-0.45$** |
| | 0.50 | $-2.63$ | $-3.13$ | $-0.79$ | $-0.05$ | $+0.29$ | $-2.31$ |
| | 0.70 | $-10.45$ | $-11.29$ | $-8.12$ | $-8.78$ | $-0.10$ | $-5.40$ |
| **C3: Regime III per.** $\kappa_g=-20$ (221.48, 218.02) | **0.25** | **$+2.63$** | **$+2.32$** | **$+3.68$** | **$-2.62$** | **$-2.35$** | **$-3.66$** |
| | **0.50** | **$+8.09$** | **$+7.12$** | **$+10.43$** | **$-16.47$** | **$-8.28$** | **$-13.33$** |
| | **0.70** | **$+5.19$** | **$+3.74$** | **$+7.37$** | **$-26.63$** | **$-12.28$** | **$-23.26$** |
| **C3b: Regime III quad.** $\kappa_g=-20$ (221.48, 218.02) | 0.25 | $+2.63$ | $+2.31$ | $+3.68$ | $-2.62$ | $-2.35$ | $-3.67$ |
| | 0.50 | $+8.02$ | $+7.06$ | $+10.37$ | $-16.52$ | $-8.33$ | $-13.40$ |
| | 0.70 | $+5.00$ | $+3.56$ | $+7.19$ | $-26.66$ | $-12.40$ | $-23.29$ |

Three major physical features emerge directly from Table 3.2:
1. **Direct observation of Regime II (Split Response):** At $\kappa_g = -7.2$ ($K_{2,g} = -4.47$, total $K_2 = +1.83$) and $|\Omega|R = 0.25$, deconfinement flips to catalysis ($\Delta T_d = +0.28$ MeV real, $-0.45$ MeV imag) while the chiral transition remains suppressed ($\Delta T_\chi = -0.27$ MeV real, $+0.09$ MeV imag; $\Delta T_{1/2} = -0.41$ MeV real, $+0.24$ MeV imag), confirming Theorem 2's strict inequality $K_{2,g}^{\rm crit,\;\chi} < K_{2,g}^{\rm crit,\;d} < 0$.
2. **Simultaneous catalysis and chiral–deconfinement locking in Regime III ($\kappa_g = -20$, $K_{2,g} = -12.41$, total $K_2 = -6.11$):** Both $T_\chi$ and $T_d$ increase under real rotation ($T_\chi = 229.6$, $T_d = 228.5$ MeV at $\Omega R = 0.50$, locked within $1.1$ MeV) and decrease under imaginary rotation, with exact small-$\Omega$ mirror symmetry at $|\Omega|R = 0.25$ ($\Delta T_\chi = +2.63$ vs. $-2.62$ MeV; $\Delta T_d = +3.68$ vs. $-3.66$ MeV) and near-identical periodic vs. quadratic results ($\le 0.19$ MeV difference up to $|\Omega|R = 0.70$).
3. **Real-axis light-cylinder turnover vs. imaginary-axis sharpening in Regime III:** For $\kappa_g = -20$, real rotation produces a **non-monotonic peak** ($\Delta T_\chi$ rises to $+8.09$ MeV at $\Omega R = 0.50$ then turns over to $+5.19$ MeV at $\Omega R = 0.70$) because the quark moment of inertia diverges as $\Omega R \to 1^-$ while the constant-$\kappa_g$ gluonic term stays quadratic. Conversely, on the imaginary axis $a_{\rm eff}(T, i\Omega_I) = a(T) + |\kappa_g| R^2 \Omega_I^2$ *increases*, driving the Polyakov transition toward a sharp near-first-order jump above $\Omega_I R \approx 0.45$ ($\Delta T_\chi$ steepens sharply from $-2.62$ MeV at $0.25$ to $-16.47$ MeV at $0.50$ and $-26.63$ MeV at $0.70$, while smooth $\Delta T_{1/2}$ shifts only to $-8.28$ and $-12.28$ MeV).

#### Table 3.3: Direct Pseudocritical-Curve Continuation $T_\chi(\Omega_I), T_{1/2}(\Omega_I) \to$ Real $\Omega$ at $R = 2.0$ fm (`theorem2.Tc_continuation_R2`)

| Setup | Fit window $\Omega_I R$ | Method | Pred $\Delta T_\chi(0.25)$ [err] | Pred $\Delta T_\chi(0.50)$ [err] | Pred $\Delta T_\chi(0.70)$ [err] | Pred $\Delta T_{1/2}(0.25)$ [err] | Pred $\Delta T_{1/2}(0.50)$ [err] |
|---|---|---|---:|---:|---:|---:|---:|
| **B: static $\kappa_g=0$** | True real | — | **$-1.82$** | **$-8.05$** | **$-18.49$** | **$-1.88$** | **$-8.32$** |
| | $\le 0.35$ | T4 | $-1.80$ [0.9%] | $-7.81$ [3.0%] | $-16.82$ [9.0%] | $-1.87$ [0.6%] | $-8.06$ [3.1%] |
| | $\le 0.35$ | **P22** | **$-1.81$ [0.4%]** | **$-8.02$ [0.3%]** | **$-18.26$ [1.2%]** | **$-1.88$ [0.2%]** | **$-8.24$ [1.0%]** |
| | $\le 0.60$ | T4 | $-1.76$ [3.0%] | $-7.51$ [6.7%] | $-15.88$ [14.1%] | $-1.85$ [1.9%] | $-7.87$ [5.4%] |
| | $\le 0.60$ | P22 | $-1.79$ [1.6%] | $-7.80$ [3.0%] | $-17.34$ [6.3%] | $-1.87$ [0.6%] | $-8.17$ [1.8%] |
| **C3: $\kappa_g=-20$** | True real | — | **$+2.63$** | **$+8.09$** | **$+5.19$** | **$+2.32$** | **$+7.12$** |
| | $\le 0.35$ | T4 | $+2.91$ [10.6%] | $+13.46$ [66.3%] | $+30.96$ [496.7%] | $+2.46$ [6.3%] | $+10.53$ [47.9%] |
| | $\le 0.35$ | P22 | $+2.96$ [12.5%] | $+14.93$ [84.5%] | $+43.96$ [747.4%] | $+2.47$ [6.6%] | $+10.72$ [50.4%] |
| | $\le 0.60$ | T4 | $+2.81$ [7.0%] | $+9.38$ [15.9%] | $+13.67$ [163.5%] | $+2.65$ [14.5%] | $+12.04$ [69.1%] |
| | $\le 0.60$ | P22 | $+3.06$ [16.4%] | $+11.22$ [38.7%] | $+19.88$ [283.1%] | $+2.83$ [22.3%] | $+14.80$ [107.8%] |

*Actionable lesson for lattice QCD extrapolations:* Continuing $T_\chi(\Omega_I)$ instead of fixed-$T$ $\sigma(T_\chi, \Omega_I)$ bypasses the fixed-$T$ Lee–Yang singularity, improving static-PLSM$_q$ accuracy at $\Omega R = 0.50$ from $131\%$ (Table 2.4) to **$0.3\%$–$3.0\%$** (and $1.2\%$ at $\Omega R = 0.70$). In the Regime III negative-$K_{2,g}$ setting, imaginary-to-real continuation of $T_\chi(\Omega_I)$ **unambiguously recovers the correct positive sign and small-$\Omega$ curvature** ($6.3\%$–$10.6\%$ at $\Omega R = 0.25$), but extrapolating past $\Omega R \gtrsim 0.50$ severely overpredicts $T_\chi(\Omega)$ ($163\%$–$747\%$ at $\Omega R = 0.70$) because the imaginary axis sharpens deconfinement while the real axis turns over near the light cylinder.

---

## 4. Convergence Studies, Limiting Cases, and BC / Radial Robustness

### 4.1 Mode-Sum and Longitudinal Quadrature Convergence (`convergence`)

#### Table 4.1a: Mode-Sum $(M_{\max}, K_{\max})$ Convergence at $R = 2$ fm, $T = 221.6$ MeV, $N_{p_z} = 80$, $\kappa_g = -20$ ($\Omega R = 0.7$, $\tilde{\Omega}_I = 1.5\pi$)

| $(M_{\max}, K_{\max})$ | Real $\sigma/f_\pi$ | $|\Delta\sigma_{\rm real}|$ | Imag $\sigma/f_\pi$ ($\phi/\pi$) | $|\Delta\sigma_{\rm imag}|$ | $\partial\sigma/\partial\Omega^2|_0$ | $|\Delta(\partial\sigma/\partial\Omega^2)|$ |
|---|---:|---:|---:|---:|---:|---:|
| $(30, 30)$ | 0.640783003 | $9.08\times 10^{-3}$ | 0.960924440 (0.6667) | $6.82\times 10^{-8}$ | $+20.876931095$ | $1.08\times 10^{-3}$ |
| $(50, 50)$ | 0.632180737 | $4.77\times 10^{-4}$ | 0.960924377 (0.6667) | $5.35\times 10^{-9}$ | $+20.875851056$ | $1.19\times 10^{-6}$ |
| $(80, 80)$ | 0.631710225 | $6.26\times 10^{-6}$ | 0.960924372 (0.6667) | $0.00$ | $+20.875852248$ | $0.00$ |
| $(120, 120)$ | 0.631703982 | $2.13\times 10^{-8}$ | 0.960924372 (0.6667) | $0.00$ | $+20.875852248$ | $0.00$ |
| $(160, 120)$ (ref.) | 0.631703961 | — | 0.960924372 (0.6667) | — | $+20.875852248$ | — |

#### Table 4.1b: Longitudinal $N_{p_z}$ Convergence ($R=2$ fm, $(80,80)$) & $R=5$ fm Convergence ($T=215.6$ MeV, $\Omega R=0.4$)

| $N_{p_z}$ ($R=2$ fm) | Real $\sigma/f_\pi$ (err) | Imag $\sigma/f_\pi$ (err) | $\partial\sigma/\partial\Omega^2|_0$ (err) |
|---:|---|---|---|
| 40 | $0.6317102219$ ($3.51\times 10^{-9}$) | $0.9609244455$ ($7.34\times 10^{-8}$) | $+20.8758520900$ ($1.66\times 10^{-7}$) |
| 80 | $0.6317102254$ ($2.27\times 10^{-13}$) | $0.9609243721$ ($1.47\times 10^{-14}$) | $+20.8758522483$ ($7.80\times 10^{-9}$) |
| 120 (ref.) | $0.6317102254$ (—) | $0.9609243721$ (—) | $+20.8758522561$ (—) |

At $R = 5.0$ fm ($T = 215.6$ MeV, $N_{p_z} = 50$), checking one resolution step beyond the relied $(100, 100)$:
- $(80, 80)$: $\sigma_0/f_\pi = 0.48316536$, $\sigma(\Omega R=0.4)/f_\pi = 0.19247776$, $\kappa_g^{\rm crit,\;d} = -8.832505$, $\kappa_g^{\rm crit,\;\chi} = -10.962228$.
- $(100, 100)$: $\sigma_0/f_\pi = 0.48316424$, $\sigma(\Omega R=0.4)/f_\pi = 0.19245280$, $\kappa_g^{\rm crit,\;d} = -8.832798$, $\kappa_g^{\rm crit,\;\chi} = -10.962545$.
- $(140, 100)$: $\sigma_0/f_\pi = 0.48316422$ (diff $2\times 10^{-8}$), $\sigma(\Omega R=0.4)/f_\pi = 0.19244997$ (diff $2.8\times 10^{-6}$), $\kappa_g^{\rm crit,\;d} = -8.832809$ (diff $1.1\times 10^{-5}$), $\kappa_g^{\rm crit,\;\chi} = -10.962557$ (diff $1.2\times 10^{-5}$).

### 4.2 Verification of All Five Exact Limiting Cases (`limiting_cases`)

1. **[LC1] Static $R \to \infty$ Limit (vs. arXiv:2503.17291 Eq. 125):** Infinite-volume static LSM$_q$ gives $T_\chi = 146.50$ MeV (Ref. value: $147$ MeV); static PLSM$_q$ gives $T_\chi = 212.50$ MeV, $T_d = 212.00$ MeV (Ref. value: $212$ MeV).
2. **[LC2] Real Rotation Static-Polyakov PLSM$_q$ (vs. arXiv:2503.17291 Fig. 7):** At $T = 220$ MeV ($\kappa_g = 0$), $\sigma/f_\pi$ decreases strictly monotonically with $\Omega R \in \{0.00, 0.30, 0.50, 0.70, 0.85\}$ for all $R$:
   - $R = 1.0$ fm: $0.9041 \to 0.8739 \to 0.7876 \to 0.5844 \to 0.2729$.
   - $R = 2.0$ fm: $0.6126 \to 0.4575 \to 0.2498 \to 0.1278 \to 0.0708$.
   - $R = 3.0$ fm: $0.3516 \to 0.2437 \to 0.1560 \to 0.0914 \to 0.0538$.
   - $R = 5.0$ fm: $0.2225 \to 0.1717 \to 0.1196 \to 0.0741 \to 0.0450$.
3. **[LC3] Imaginary Rotation Match to Pătuleanu & Ambruș (arXiv:2609.34858 Eqs. 74 & 77):**
   - **On-axis ($\rho = 0$, $R = 6$ fm, $T = 150$ MeV, LSM$_q$) vs. exact unbounded Eq. (77):** At $\tilde{\Omega}_I/\pi = 0.0, 0.5, 1.0, 1.5, 2.0$, our bounded-cylinder solution gives $\sigma/f_\pi = 0.2904024, 0.7246642, 0.9901534, 1.1217757, 1.1631918$ vs. exact Eq. (77) $0.2891966, 0.7246635, 0.9901534, 1.1217757, 1.1631918$ (differences $1.21\times 10^{-3}$ [finite-$R$ shift at $\tilde{\Omega}_I=0$], $7.18\times 10^{-7}$, $2.80\times 10^{-9}$, $1.05\times 10^{-10}$, and $3.36\times 10^{-10}$).
   - **Far-field rational $\nu = p/q$ ($\rho = R/2$, $T = 220$ MeV, LSM$_q$) vs. Eq. (74):** As $R = 2, 4, 7$ fm grows, at odd-$p+q$ $\nu = 1/2$ ($\tilde{\Omega}_I = \pi$), $\sigma/f_\pi = 0.9319, 0.9223, 0.9220$ matches the static condensate at $T/2 = 110$ MeV ($0.9319, 0.9223, 0.9220$) to all 4 digits (confirming $T_{c;q} = q T_{c;\rm static}$); at even-$p+q$ $\nu = 1/3$ ($\tilde{\Omega}_I = 2\pi/3$), $\sigma/f_\pi$ rises to $0.9746 \to 1.0070 \to \mathbf{1.0081} > 1$, confirming the ghost-like super-vacuum enhancement of arXiv:2609.34858.
4. **[LC4] Exact Real-vs.-Imaginary Taylor Symmetry $c_{2n}^{\rm imag} = (-1)^n c_{2n}^{\rm real}$ ($n = 1, 2, 3$ at $R = 2$ fm):**

| Observable / Regime | **Exact $|\Omega_{\rm LY}|R$** ($\operatorname{Re}\pm i\operatorname{Im}$) | Heuristic $\sqrt{|c_4/c_6|}R$ | $c_2$ rel. diff. | $c_4$ rel. diff. | $c_6$ rel. diff. |
|---|---:|---:|---:|---:|---:|
| Fixed-$(\sigma, L)$ $\Omega_{\rm pot}$ ($T=221.6$ MeV, $\kappa_g=-20$) | $1.000$ (strip) | — | $1.01\times 10^{-10}$ | $1.97\times 10^{-7}$ | $4.74\times 10^{-6}$ |
| Equilibrium $\sigma_{\rm eq}$: LSM$_q$ ($T=150$ MeV) | **0.7187** ($0.7082 \pm 0.1221i$) | 0.926 | $5.53\times 10^{-10}$ | $1.90\times 10^{-6}$ | $4.78\times 10^{-5}$ |
| Equilibrium $\sigma_{\rm eq}$: PLSM$_q$ static ($T=200$ MeV) | **0.7073** ($0.6995 \pm 0.1042i$) | 0.768 | $5.27\times 10^{-9}$ | $6.03\times 10^{-6}$ | $9.12\times 10^{-5}$ |
| Equilibrium $\sigma_{\rm eq}$: PLSM$_q$ static ($T_\chi=221.6$ MeV) | **0.3422** ($0.2785 \pm 0.1987i$) | 0.283 | $4.08\times 10^{-10}$ | $2.56\times 10^{-6}$ | $5.49\times 10^{-4}$ |
| Equilibrium $\sigma_{\rm eq}$: PLSM$_q$ $\kappa_g=-20$ ($T_\chi=221.6$ MeV) | **0.2986** ($0.2046 \pm 0.2176i$) | 0.143 | $2.01\times 10^{-10}$ | $2.09\times 10^{-5}$ | $8.88\times 10^{-5}$ |

*(All four equilibrium $|\Omega_{\rm LY}|R$ values are argument-principle certified with $|\text{winding}| \le 1.7\times 10^{-12}$ and monodromy $\le 4.4\times 10^{-13}$.)*

5. **[LC5] Exact Takada Periodicity (arXiv:2608.25849):** Across all tested states $(T, \sigma, r, \phi, \tilde{\Omega}_I, \theta_q, \kappa_g)$, $\max|\Omega_{\rm pot}(\tilde{\Omega}_I + 2\pi, \theta_q) - \Omega_{\rm pot}(\tilde{\Omega}_I, \theta_q + \pi)| = \mathbf{4.34\times 10^{-19}}$.

### 4.3 Boundary-Condition and Local Radial-Profile Robustness (`bc_radial`)

#### Table 4.2: Boundary-Condition Robustness at $R = 2.0$ fm (`bc_radial.bc_robustness`)

| Boundary condition | $T_\chi, T_d$ (MeV) | $\kappa_g^{\rm crit,\;d}, \kappa_g^{\rm crit,\;\chi}$ | $K_{2,g}^{\rm crit,\;d}$ | **$K_{2,g}^{\rm crit,\;\chi}$** | $K_{2,q}$ | $K_2^{\rm crit,\;d}$ | **$K_2^{\rm crit,\;\chi}$** | Real $\Delta(\sigma/f_\pi)|_{0.4}$ ($\kappa_g=0 \to -20$) | Imag $\Delta(\sigma/f_\pi)|_{0.4}$ ($\kappa_g=0 \to -20$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Spectral** (`2503.17291`) | 221.56, 217.97 | $-5.86, -8.65$ | $-3.64$ | **$-5.37$** | $+6.30$ | $+2.66$ | **$+0.93$** | $-0.2316 \to \mathbf{+0.2103}$ | $+0.2148 \to \mathbf{-0.2153}$ |
| **Dirichlet** (`2612.16078`) | 230.64, 230.02 | $-4.06, -5.19$ | $-3.32$ | **$-4.24$** | $+6.46$ | $+3.13$ | **$+2.21$** | $-0.0802 \to \mathbf{+0.0683}$ | $+0.0656 \to \mathbf{-0.1275}$ |
| **Massless MIT-bag** | 213.71, 213.28 | $-10.26, -12.39$ | $-5.40$ | **$-6.52$** | $+8.46$ | $+3.06$ | **$+1.94$** | $-0.3075 \to \mathbf{+0.1615}$ | $+0.3389 \to \mathbf{-0.2537}$ |
| **Massive MIT-bag**$^\ddagger$ | 209.90, 209.90 | $-15.13, -21.58$ | $-2.96$ | **$-4.23$** | $+5.66$ | $+2.70$ | **$+1.43$** | $-0.8990 \to -0.0169$ ($\kappa_g=-30$: $\mathbf{+0.0013}$; $\Delta T_{\rm jump}: \mathbf{-7.08 \to -0.14 \to +3.39}$ MeV) | $+0.0384 \to \mathbf{-0.8990}$ |

$^\ddagger$ For the exact massive MIT-bag BC, explicit boundary chiral-symmetry breaking ($d\xi^{(+)}/d(MR)|_0 > 0$) induces a first-order coexistence jump ($\sigma/f_\pi: 0.866 \to 0$) at $T_{\rm jump} = 209.90$ MeV (bisected via global-minimum multi-start optimization to avoid superheated spinodal hysteresis). Linear response is evaluated just below coexistence at $T_{\rm eval} = 207.0$ MeV (where smaller $L_0 = 0.121$ yields $\kappa_g^{\rm crit,\;\chi} = -21.58$, while the gluonic threshold $K_{2,g}^{\rm crit,\;\chi} = -4.23$ and total threshold $K_2^{\rm crit,\;\chi} = +1.43$ remain in the same bands as the other BCs). Consistent with $\kappa_g^{\rm crit,\;\chi} = -21.58$, at $\kappa_g = -20$ both $\Delta(\sigma/f_\pi)|_{0.4} = -0.0169$ and $\Delta T_{\rm jump} = -0.14$ MeV ($T_{\rm jump} = 209.75$ MeV) remain slightly negative, whereas crossing past the threshold to $\kappa_g = -30$ ($K_{2,g} = -5.88$, total $K_2 = -0.22$) produces an unambiguous sign flip to $\Delta(\sigma/f_\pi)|_{0.4} = +0.0013$ and $\Delta T_{\rm jump} = +3.39$ MeV ($T_{\rm jump} = 213.29$ MeV, vs. $202.81$ MeV / $\Delta T_{\rm jump} = -7.08$ MeV at $\kappa_g = 0$). Notice that **all four BCs at $R = 2$ fm have positive total $K_2^{\rm crit,\;\chi} \in [+0.93, +2.21]$**, while all four require strictly negative gluonic $K_{2,g}^{\rm crit,\;\chi} \in [-6.52, -4.23]$.

#### Table 4.3: Local Radial Profile at $R = 2.0$ fm, $T = 221.6$ MeV (Spectral BC, `bc_radial.radial_profile`)

| Location | $\sigma_0/f_\pi$ | $L_0$ | $\kappa_g^{\rm crit,\;d}, \kappa_g^{\rm crit,\;\chi}$ | $K_{2,g}^{\rm crit,\;d}$ | **$K_{2,g}^{\rm crit,\;\chi}$** | $K_{2,q}$ | $K_2^{\rm crit,\;d}$ | **$K_2^{\rm crit,\;\chi}$** | Real $\Delta(\sigma/f_\pi)|_{0.4}$ ($\kappa_g=0 \to -20$) | Imag $\Delta(\sigma/f_\pi)|_{0.4}$ ($\kappa_g=0 \to -20$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **On-axis ($\rho = 0$)** | 0.1805 | 0.3994 | $-0.12, -0.51$ | $-0.06$ | **$-0.26$** | $+0.17$ | $+0.11$ | **$-0.09$** | $-0.0028 \to \mathbf{+0.4550}$ | $+0.0029 \to \mathbf{-0.0580}$ |
| **Interior ($\rho = R/2$)** | 0.2146 | 0.3965 | $-3.19, -7.05$ | $-1.66$ | **$-3.67$** | $+3.44$ | $+1.78$ | **$-0.22$** | $-0.0451 \to \mathbf{+0.2510}$ | $+0.0747 \to \mathbf{-0.0571}$ |
| **Volume-averaged** | 0.5233 | 0.3400 | $-5.85, -8.66$ | $-3.63$ | **$-5.38$** | $+6.30$ | $+2.66$ | **$+0.92$** | $-0.2306 \to \mathbf{+0.2114}$ | $+0.2154 \to \mathbf{-0.2142}$ |

Because only $m = \pm 1/2$ modes survive at $\rho = 0$ while fermionic orbital angular momentum $m^2 \sim (p_\perp \rho)^2$ grows quadratically with radius, the local gluonic threshold obeys a strict radial hierarchy $|K_{2,g}^{\rm crit,\;\chi}(\rho=0)| = 0.26 < |K_{2,g}^{\rm crit,\;\chi}(R/2)| = 3.67 < |K_{2,g}^{\rm crit,\;\chi}(\text{vol})| = 5.38$, while the total threshold changes sign from negative on-axis ($-0.09$) and at $\rho = R/2$ ($-0.22$) to positive in the volume average ($+0.92$). (Caveat: here $\kappa_g R^2 \Omega_{\rm eff}^2$ is spatially uniform, whereas in full lattice QCD, arXiv:2612.16078 and arXiv:2602.23094 find that the local gluonic response itself scales with $v^2 = \Omega^2 \rho^2$, producing the spatially inhomogeneous mixed phase—our local-quark calculation isolates the fermionic half of that radial competition.)

---

## 5. Scope, Caveats, Comparison to Prior Literature, and Open Questions

### 5.1 Relation to Closest Prior Published Results (Through December 2026)

- **Singha, Busuioc, Ambruș, & Chernodub (arXiv:2503.17291v3, Apr 2026)** and **Singha, Ambruș, & Chernodub (arXiv:2407.07828v2, Feb 2025)** solved bounded-cylinder PLSM$_q$ under **real rotation only** with a static Polyakov potential; we reproduce their static and real-$\Omega$ benchmarks (`LC1`, `LC2`), extend the identical bounded-cylinder system to **imaginary rotation with complex $L$**, and prove why static-Polyakov models are barred from chiral catalysis (Corollary 2.1).
- **Pătuleanu & Ambruș (arXiv:2609.34858v1, Sep 2026)** and **Pătuleanu, Fodor, Ambruș, & Crucean (arXiv:2502.09738v2, Jun 2025)** solved **unbounded** imaginary-rotation LSM$_q$ (no Polyakov loop, no cylinder BC); we reproduce both their on-axis Eq. (77) to $10^{-10}$ and rational $\nu = p/q$ far-field Eq. (74) (`LC3a/b`), while proving and quantifying how finite-$R$ boundaries restore an analytic disk $|\Omega| < \Omega_{\rm branch}(R,T)$ whose width pinches as $1/(RT)$.
- **Takada (arXiv:2608.25849v2, Aug 2026; arXiv:2610.07779v2, Nov 2026)** proved the exact nonperturbative $\tilde{\Omega}_I \to \tilde{\Omega}_I + 2\pi$ Roberge–Weiss mapping and $R\to\infty$ fractal bulk limit; we implement a $2\pi$-periodic bosonic gluonic coupling obeying Takada's identity to $4.34\times 10^{-19}$ (`LC5`), show that negative gluonic inertia lowers the global-minimum $C$-breaking onset to $\tilde{\Omega}_{I,C}/\pi = 1.15$–$1.20$ near $T_c$ ($\Omega_{I,C} R = 7.87$–$11.46 \gg 1$), and verify that the followed $C$-even branch remains smooth and locally stable across these first-order level crossings (Table 2.2).
- **Cao (arXiv:2310.03310v2, Dec 2023)** explored ad-hoc variable shifts in an unbounded PNJL model without cylinder quantization, analyticity bounds, or $K_2$ analysis; our bounded-cylinder formulation proves exact small-$\Omega$ analyticity, directly locates complex Lee–Yang branch points, and replaces ad-hoc shifts with the exact coupled Hessian threshold $K_{2,g}^{\rm crit,\;\chi}$ and total $K_2^{\rm crit,\;\chi}$.
- **Yang & Huang (arXiv:2307.05755v1, Jul 2023; arXiv:2612.16078v1, Dec 2026)**, **Braguta, Chernodub, Gershtein, & Roenko (arXiv:2602.23094v1, Feb 2026)**, and **Braguta, Chernodub, Eremeev, & Roenko (arXiv:2612.29608v1, Dec 2026)** established dynamical lattice chiral/deconfinement catalysis under $\Omega_I$, negative pure-gauge $K_2^{\rm YM} < 0$ below $T_s \simeq 1.5 T_c$, and a pure-glue Clausius–Clapeyron link between $K_2^{\rm YM} < 0$ and $dT_d/d\Omega^2 > 0$. Our Theorem 2 extends this link analytically to the **coupled chiral–Polyakov sector**, proving the universal fermionic No-Go, deriving the strictly ordered split thresholds $K_{2,g}^{\rm crit,\;\chi} < K_{2,g}^{\rm crit,\;d} < 0$ (and showing that total $K_2 = K_{2,g} + K_{2,q}$ at threshold can be positive once quark inertia is included), and quantifying both the directly located Lee–Yang fixed-$T$ Taylor breakdown and the moderate-$\Omega$ continuation warning for $T_\chi(\Omega_I)$.

### 5.2 Honest Caveats, Weakest Steps, and Remaining Open Problems

1. **External nonperturbative gluonic input and normalization mismatch:** Our effective model takes the negative gluonic inertia (parametrized via $\kappa_g$) as an external input motivated by pure-gauge lattice results; deriving the sign and magnitude of $\mathcal{I}_g(T)$ *ab initio* from nonperturbative SU(3) Yang–Mills + dynamical quarks remains an open first-principles problem. Moreover, because pure-gauge $K_2^{\rm YM}$ is normalized by pure-glue pressure $P_0^{\rm YM}$ at $T > T_c^{\rm YM}$ in a square lattice whereas our $K_{2,g}$ is normalized by total PLSM$_q$ pressure $P_0$ in a cylinder at $T_\chi < T_0$, quantitative comparisons between $K_{2,g}$ and $K_2^{\rm YM}$ are order-of-magnitude only.
2. **Uniform mean-field vs. self-consistent radial profiles:** Our main phase diagrams use a volume-averaged $(\sigma, L)$ and spatially uniform $\kappa_g R^2\Omega_{\rm eff}^2$; a full coupled self-consistent 2D BVP for $\sigma(\rho), L(\rho)$ with radial gradient terms $(\partial_\rho\sigma)^2$ and local $v^2 = \Omega^2\rho^2$ gluonic inertia is left for future work (our Sec. 4.3 local-mode evaluation bounds the quark contribution across $\rho \in [0, R/2]$).
3. **Vacuum renormalization & beyond-mean-field fluctuations:** Following arXiv:2503.17291, we use the renormalized zero-temperature subtraction with $\Omega$-independent vacuum (noting the Rindler vs. Minkowski vacuum scheme subtlety discussed in Zhu, Chen, & Huang, arXiv:2511.03230v3) and mean-field thermodynamics without meson-loop (fRG) fluctuations.
4. **Heavy pion mass in current Wilson-Dirac lattice data:** Current $N_f = 2$ rotating Wilson-Dirac simulations (arXiv:2612.16078) operate at heavy pion masses ($m_\pi/m_\rho \approx 0.96$–$0.97$); physical-pion-mass continuum-extrapolated rotating lattice QCD (and direct tests of whether physical $N_f = 2+1$ QCD sits in Regime III everywhere or approaches Regime II near $T_s$) remains open.

---

## 6. Reproducibility & File Inventory

All computations are 100% deterministic, offline, single-core Python (`numpy`, `scipy`, `numba`, `sympy`):
- `verify_theorems_symbolic.py`: SymPy exact algebraic proofs of Theorem 1a ($|u|=1$ root locus of $D(u,L)$), Lemma 1a–1e, Theorem 2 gap identity, and Takada $2\pi$-periodicity.
- `plsmq_rot.py`: Numba-accelerated bounded-cylinder PLSM$_q$ solver (Spectral, Dirichlet, massless/massive MIT-bag BCs; exact SU(3) Weyl-alcove complex-$L$ parametrization; analytic $\Omega=0$ Hessian & $K_2 = K_{2,g} + K_{2,q}$ kernel; complexified $C$-even Lee–Yang branch-point locator with Argument Principle certification; Cartesian 3D $C$-even Hessian stability checker; local radial mode weights; warm-started crossover finder).
- `continuation_and_fractal.py`: Exact arXiv:2609.34858 Eq. (77) on-axis solver, Chebyshev even-Taylor extractor, and anchored Taylor `[2],[4],[6]` / Padé `[2/2],[4/2]` window continuations.
- `run_all.py`: Single-command master suite producing all tables and writing `results_data.json`.

**Exact reproduction command (run inside the submission folder):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_all.py
```

---

## 7. Opened Primary References

All references below were opened and verified directly during this study:

1. J.-C. Yang and X.-G. Huang, *"QCD on Rotating Lattice with Staggered Fermions"*, [arXiv:2307.05755v1](https://arxiv.org/abs/2307.05755) (11 Jul 2023).
2. G. Cao, *"Effects of imaginary and real rotations on QCD matters"*, [arXiv:2310.03310v2](https://arxiv.org/abs/2310.03310) (27 Dec 2023).
3. P. Singha, V. E. Ambruș, and M. N. Chernodub, *"Inhibition of splitting of the chiral and deconfinement transition due to rotation in QCD: the phase diagram of linear sigma model coupled to Polyakov loop"*, Phys. Rev. D **110**, 094053 (2024), [arXiv:2407.07828v2](https://arxiv.org/abs/2407.07828) (13 Feb 2025).
4. T. Pătuleanu, A. D. Fodor, V. E. Ambruș, and C. Crucean, *"Dirac fermions under imaginary rotation"*, Phys. Rev. D **111**, 116004 (2025), [arXiv:2502.09738v2](https://arxiv.org/abs/2502.09738) (12 Jun 2025).
5. P. Singha, S. Busuioc, V. E. Ambruș, and M. N. Chernodub, *"Linear sigma model with quarks and Polyakov loop in rotation: phase diagrams, Tolman-Ehrenfest law and mechanical properties"*, Phys. Rev. D **112**, 094031 (2025), [arXiv:2503.17291v3](https://arxiv.org/abs/2503.17291) (14 Apr 2026).
6. Z.-B. Zhu, H.-L. Chen, and X.-G. Huang, *"Chiral symmetry breaking in accelerating and rotating frames"*, Phys. Rev. D **113**, 034005 (2026), [arXiv:2511.03230v3](https://arxiv.org/abs/2511.03230) (6 Feb 2026).
7. V. V. Braguta, M. N. Chernodub, Ya. A. Gershtein, and A. A. Roenko, *"Spatially inhomogeneous confinement-deconfinement phase transition in rotating QGP"*, PoS **LATTICE2025**, 097 (2026), [arXiv:2602.23094v1](https://arxiv.org/abs/2602.23094) (26 Feb 2026).
8. R. Takada, *"Imaginary Rotation Breaks Charge Conjugation in Hot QCD"*, [arXiv:2608.25849v2](https://arxiv.org/abs/2608.25849) (30 Aug 2026).
9. T. Pătuleanu and V. E. Ambruș, *"Strongly interacting fermions under imaginary rotation"*, [arXiv:2609.34858v1](https://arxiv.org/abs/2609.34858) (28 Sep 2026).
10. R. Takada, *"Fractal phase structure of QCD under imaginary rotation"*, Phys. Rev. D **114**, 094046 (2026), [arXiv:2610.07779v2](https://arxiv.org/abs/2610.07779) (20 Nov 2026).
11. J.-C. Yang and X.-G. Huang, *"QCD on Rotating Lattice with Wilson-Dirac Fermions"*, [arXiv:2612.16078v1](https://arxiv.org/abs/2612.16078) (10 Dec 2026).
12. V. V. Braguta, M. N. Chernodub, E. I. Eremeev, and A. A. Roenko, *"Relating negative moment of inertia and phase structure of vortical gluon plasma"*, [arXiv:2612.29608v1](https://arxiv.org/abs/2612.29608) (17 Dec 2026).
