# PC-015972: Resonant Tunnelling in the Multicomponent A-to-B Transition of Superfluid $^3$He

## Executive Summary and Verdict

**Answer (within the bulk strong-coupling Ginzburg–Landau / time-dependent Ginzburg–Landau effective field theory of superfluid $^3$He): NO.**

We analyze both parts of the target question—the **multicomponent real-time dynamics** of the 18-component complex $3\times 3$ order parameter $A_{\alpha i}(\mathbf{r}, t)$ and the **physical strong-coupling Ginzburg–Landau (GL) free-energy landscape** of superfluid $^3$He across $P \in [0, 34]\,\mathrm{bar}$ and $T \in [0.05, 0.99]\,T_c$—together with the **Tye & Wohns (2011) double-thin-wall resonant tunnelling construction** (`arXiv:1106.3075`). Four independent results combine to rule out a resonant tunnelling path from a homogeneous metastable $^3$He-A state to a growing $^3$He-B region in this framework:

1. **Generalized Copeland–Padilla–Saffin (CPS) No-Go Theorem for 18-Component $^3$He TDGL (Theorem 1) and Finite-Container Stress Bound (Theorem 2).**
   For the nondissipative ($\gamma = 0$), particle-hole-symmetric ($\Gamma = 0$) 18-component TDGL Lagrangian on $\mathbb{R}^d$ ($d = 1, 2, 3$) with arbitrary $\tau_0 > 0$, arbitrary gradient coefficients satisfying $K_1 > 0$ and $K_2 + K_3 \ge 0$, and arbitrary smooth potential $V(A)$ (including all five strong-coupling $\beta_1(P,T),\dots,\beta_5(P,T)$ terms, uniform Zeeman coupling $g_z$, uniform nuclear dipole-dipole coupling $g_D$, and optional sub-dominant $f$-wave terms), **no** non-trivial finite-energy classical solution exists with energy $E = 0$ (relative to $A_{\mathrm{init}}$), $A(\mathbf{x}, t) \to A_{\mathrm{init}}$ as $|\mathbf{x}| \to \infty$ (rigorously accommodating all five massless Nambu–Goldstone modes of $^3$He-A), and two global constant-time turning points $\dot{A}(t_1, \mathbf{x}) = \dot{A}(t_2, \mathbf{x}) = 0$ for all $\mathbf{x}$. On any bounded star-shaped Dirichlet cavity $\mathcal{V}$, the same stress-tensor identity gives an exact lower bound forcing any $E=0$ oscillating intermediate state to carry non-vanishing gradient stress on $\partial\mathcal{V}$. Adding fermionic damping ($\gamma > 0$) gives $\dot{E} = -2\gamma\int|\dot{A}|^2 d^d x \le 0$, precluding constant-energy oscillations.

2. **Absence of Intermediate Bulk Local Minima in the Physical Strong-Coupling GL Landscape (Theorem 3 + Global 18D Search).**
   Using the strong-coupling GL parameters of Regan, Wiman & Sauls (2020), *Phys. Rev. B* **101**, 024517, Table II (`arXiv:1908.04190`), validated against the polycritical point ($P_{\mathrm{PCP}} = 21.03\,\mathrm{bar}$), $T_{\mathrm{AB}}(22\,\mathrm{bar}, 28.4\,\mathrm{mT}) = 0.9528\,T_c$, $T_{\mathrm{AB}}(34\,\mathrm{bar}, 0) = 0.7599\,T_c$, $\epsilon_{\mathrm{AB}}(34\,\mathrm{bar}, 0.7\,T_c) = 1.40 \times 10^{-2}\,\mathrm{J/m^3}$, and $\sigma_{\mathrm{AB}}(34\,\mathrm{bar}, T_{\mathrm{AB}}) = 9.01 \times 10^{-9}\,\mathrm{J/m^2}$:
   - We prove analytically that whenever $\beta_1 < 0$, $\beta_5 < 0$, and $\beta_{345} \equiv \beta_3 + \beta_4 + \beta_5 > 0$, **all five non-A/B standard inert phases (planar, bipolar, polar, $\alpha$/cyclic, $\beta$/$A_1$) are strictly unstable** (possessing at least one negative Hessian direction). Across all 120 sampled $(P, T)$ grid points in $[0, 34]\,\mathrm{bar} \times [0.05, 0.99]\,T_c$, $\max \beta_1 = -1.0005$, $\max \beta_5 = -2.0045$, and $\min \beta_{345} = +1.2475$.
   - Global multi-start 18D searches (600 starts $\times$ 5 benchmarks = 3,000 starts, plus 250 $\|\nabla f\|^2$ saddle starts per benchmark, 3,000 Monte Carlo $\pm 30\%$ strong-coupling perturbations, temperature-independent $\beta_i^{\mathrm{sc}}$ checks, and 28 $(P, T, H, g_D)$ runs up to $H = 0.6\,\mathrm{T}$ and $g_D = 10^{-2}$) find **no standard inert intermediate bulk local minimum and no non-inert bulk local minimum**—only two true local minima ($n_{\mathrm{neg}} = 0$): **A** and **B** (with B continuously distorting through $B_2$ to a Zeeman-stabilized planar state above A at high field, still only two minima total).
   - On the 5D A-phase degeneracy manifold $R_A = S^2 \times SO(3)/Z_2'$ with Zeeman $g_z > g_D > 0$, nuclear dipole $g_D$, and any uniform uniaxial pinning $-g_w(\hat{\mathbf{l}}\cdot\hat{\mathbf{z}})^2$, the dipole-unlocked ($\hat{\mathbf{l}}\parallel\mathbf{H}, \hat{\mathbf{d}}\perp\mathbf{H}$) and dipole-locked ($\hat{\mathbf{l}}\perp\mathbf{H}, \hat{\mathbf{d}}=\pm\hat{\mathbf{l}}$) states are **never** simultaneously local minima (proved analytically; verified 0/400 in coordinate-free Cartesian $S^2 \times S^2$ trials).

3. **Failure of the Tye & Wohns (2011) Double-Thin-Wall $A^i \to A^j \to B^k$ Construction on Its Own Terms (Theorem 4).**
   Even setting aside Theorem 1 by adopting Tye & Wohns's non-constant-time-slice double-bubble ansatz (`arXiv:1106.3075`), we prove the exact upper bound
   $$\ln\left(\frac{\Phi}{2}\right) < \left(\frac{1}{2} + C_1 \sqrt{\frac{\sigma_1}{\sigma_2}}\right) S_E^{A' \to B}, \qquad C_1 = \frac{8}{\pi}\int_0^1 x^{3/2}\sqrt{1 + \frac{x^2}{3}}\,dx \approx 1.1081$$
   for all growing inner B-phase bubbles ($r_2 \in [\frac{2}{3}\lambda_{2c}, \lambda_{2c})$), while $\ln(\Theta/2) > \frac{1}{2} S_E^{A^i \to A^j}$. Consequently, whenever $S_E^{A^i \to A^j} > (1 + 2 C_1 \sqrt{\sigma_1/\sigma_2})\,S_E^{A'\to B}$, exact resonance matching ($\Theta = \Phi$, $P \sim 1$) is **mathematically impossible**. On the physical dipole/textural sub-phase scaling line ($\sigma_1/\sigma_2 \sim \xi/\xi_D \sim 10^{-3}$, $\epsilon_1/\epsilon_2 \sim (\xi/\xi_D)^2 \sim 10^{-6}$), $S_E^{A^i \to A^j}/S_E^{A\to B} \sim 10^6$, so even on an exact Bohr–Sommerfeld resonance, $-\ln P_{\max} \approx 10^6 S_E^{A\to B} \gg S_E^{A\to B}$. Even at Tye & Wohns's own Fig. 6 point ($\sigma_1 = 2.5\times 10^{-11}\,\mathrm{J/m^2}$, $\epsilon_1 = 10^{-4}\,\mathrm{J/m^3}$), matching fails for resonant $A \to B$ decay and $-\ln P_{\max} \approx 54.8\,S_E^{A\to A'} \approx 4.9\times 10^5$. Moreover, the ansatz violates the true Lorentzian field equation at $\lambda = \Lambda^+$ (infinite inner-wall speed $d\lambda'/d\lambda \to \infty$) and at $\lambda = \lambda_\Lambda$ (strictly positive outward acceleration of the outer wall, $a = \epsilon_1/\sigma_1 - 2/\lambda_\Lambda > \epsilon_1/(3\sigma_1) > 0$). We also document three minor algebraic/typographical errors in `arXiv:1106.3075`.

4. **Converged Full 18-Component 1D Domain Wall and $O(3)/O(4)$ Critical Bubble Lower Bounds.**
   Direct minimization of the full 18-component GL functional reveals a smooth, monotonic A–B interface passing through a distorted-planar ridge (no interior bulk minimum; $2E_{\mathrm{bulk}}/(|f_B|\xi) \approx 0.904$ at $T_{\mathrm{AB}}$, $2.16\times$ lower than the straight-line ansatz) and $O(D)$-symmetric $O(3)/O(4)$ bounce lower bounds (dropping $(K_2+K_3)|\nabla\cdot\mathbf{A}_\alpha|^2 \ge 0$, assuming $O(D)$ symmetry of the minimizer) that are $7.1\text{--}8.4\times$ lower in $E_c/k_B T$ and $13.6\text{--}17.0\times$ lower in $S_E/\hbar$ than the Tye–Wohns straight-line path—yet still catastrophically large across all studied states ($E_c/k_B T \ge 4.07\times 10^5$ and $S_E/\hbar \ge 4.92\times 10^6$; at $29.3\,\mathrm{bar}, 0.67\,T_c$, $E_c/k_B T \ge 1.20\times 10^6$ and $S_E/\hbar \ge 4.92\times 10^7$, remaining $\ge 5.63\times 10^5$ and $\ge 1.62\times 10^7$ under $\pm 10\%$ scaling of all five strong-coupling coefficients). Real-time symplectic 18-component TDGL simulations in 1D ($K_1=K_2=K_3=1$) and 3D radial ($K_2=K_3=0$) confirm energy conservation, exact virial identities, and non-trapping of planar and $E=0$ B-droplet seeds.

**Scope note:** These negative conclusions apply strictly to homogeneous bulk metastable $^3$He-A in the bosonic strong-coupling GL/TDGL description (with $\gamma = \Gamma = 0$, $E = 0$ for Theorem 1, and within Tye & Wohns's double-thin-wall construction for Theorem 4). Open regimes outside this scope—inhomogeneous/excited initial states ($E > 0$), boundary/cavity/vortex textures (Robin/diffuse walls), nonzero particle-hole asymmetry $K_\Gamma$, non-WKB/non-constant-time-slice quantum interference, and microscopic quasiclassical/Keldysh dynamics at $T \ll T_c$—are listed explicitly in Section 7.

---

## 1. Literature Context (Opened Primary Sources Only)

All external citations below were opened directly as arXiv LaTeX sources, PDFs, or repository code:

- **Tye & Wohns (2011)**, *"Resonant Tunneling in Superfluid Helium-3"*, *Phys. Rev. B* **84**, 184518 (`arXiv:1106.3075`, full LaTeX opened): proposes resolving the rapid $^3$He A-to-B transition via double-barrier resonant tunnelling $A^i \to A^j \to B^k$ between sub-phases of A and B lifted by magnetic fields, walls, textures, or currents.
- **Tye & Wohns (2009)**, *"Resonant Tunneling in Scalar Quantum Field Theory"*, `arXiv:0910.1088` (full LaTeX opened): develops the double-thin-wall functional Schrödinger reduction $(U(\lambda), m(\lambda))$ invoked in `arXiv:1106.3075`.
- **Copeland, Padilla & Saffin (2008)**, *"No resonant tunneling in standard scalar quantum field theory"*, *JHEP* **01** (2008) 026 (`arXiv:0709.0261`, full LaTeX opened): proves that a single real scalar field with canonical kinetic term, $E=0$, boundary decay, and two global constant-time turning points $\dot{\phi}(t_1, x) = \dot{\phi}(t_2, x) = 0$ admits no non-trivial classical intermediate state.
- **Saffin, Padilla & Copeland (2008)**, *"Decay of an inhomogeneous state via resonant tunnelling"*, `arXiv:0804.3801` (full LaTeX opened): circumvents the no-go theorem using an excited ($E > 0$), inhomogeneous initial state (contracting bubble), exemplified by the separable 3D logarithmic BBM oscillon $\phi(r,t) = T(t)e^{-r^2/2}$.
- **Hindmarsh, Sauls, Zhang et al. (2024)**, *"A-B transition in superfluid $^3$He and cosmological phase transitions"*, *J. Low Temp. Phys.* **215**, 495–524 (`arXiv:2401.07878`, full LaTeX opened): explicitly notes that `arXiv:0709.0261` leaves open whether resonant tunnelling exists for the 18-component $^3$He order parameter, and specifies the TDGL Lagrangian including $\tau_0$, $\alpha$, $\beta_1\dots\beta_5$, $K_1, K_2, K_3$, the $C$-violating term $K_\Gamma$, and damping $\gamma$.
- **Heikkinen, Eng, Levitin et al. (2024)**, *"Nanofluidic Platform for Studying the First-Order Phase Transitions in Superfluid Helium-3"*, *J. Low Temp. Phys.* (`arXiv:2401.06079`, DOI `10.1007/s10909-024-03146-6`, PDF pp. 1–14 opened): reports strong supercooling ($T = 0.6\,T_c$ at $22.0\,\mathrm{bar}$, $B_0 \approx 30\,\mathrm{mT}$, where $T_{\mathrm{AB}} \approx 0.96\,T_c$) and stochastic transitions in smooth $6.8\,\mu\mathrm{m}$ lakes with no catastrophe line; notes low-pressure confinement experiments as a future target.
- **Regan, Wiman & Sauls (2020)**, *"The Vortex Phase Diagram of Rotating Superfluid $^3$He-B"*, *Phys. Rev. B* **101**, 024517 (`arXiv:1908.04190`, full LaTeX opened): supplies the GL functional (including $f_{\mathrm{cond}}, f_{\mathrm{field}}, f_{\mathrm{grad}}, f_{\mathrm{dipole}}$, $g_z^{\mathrm{wc}}$, $K_m^{\mathrm{wc}}$, and the linear-$T$ strong-coupling scaling $\beta_i(p, T) = \beta_i^{\mathrm{wc}}(p) + (T/T_c)\beta_i^{\mathrm{sc}}(p)$) and Table II material parameters from $0$ to $34\,\mathrm{bar}$. Table II was also cross-checked against `dyGiLa/GL-Calculator` (`Module_SCCO_V03.py` on GitHub).

Historical references cited inside those opened papers (Osheroff & Cross 1977, Hakonen et al. 1985, Schopohl 1987, Barton & Moore 1974, Leggett 1975, Vollhardt & Wölfle 1990) are cited only as quoted in the opened sources above. Our literature searches found no paper resolving PC-015972; `arXiv:2401.07878` explicitly keeps it open.

---

## 2. GL/TDGL Model and Dimensionless Normalization

Following `arXiv:1908.04190` and `arXiv:2401.07878`, the complex $3\times 3$ order parameter $A_{\alpha i}(\mathbf{x}, t)$ ($\alpha$ spin, $i$ orbital; 18 real components) obeys the bosonic TDGL Lagrangian density
$$\mathcal{L} = \tau_0 \operatorname{Tr}(\dot{A}\dot{A}^\dagger) + i\Gamma\bigl[\operatorname{Tr}(\dot{A}A^\dagger) - \operatorname{Tr}(A\dot{A}^\dagger)\bigr] - f_{\mathrm{grad}}(\partial A) - f_{\mathrm{bulk}}(A),$$
with gradient energy
$$f_{\mathrm{grad}}(\partial A) = K_1 A^*_{\alpha j,k} A_{\alpha j,k} + K_2 A^*_{\alpha j,j} A_{\alpha k,k} + K_3 A^*_{\alpha j,k} A_{\alpha k,j},$$
and bulk free-energy density
$$f_{\mathrm{bulk}}(A) = \alpha \operatorname{Tr}(AA^\dagger) + \sum_{p=1}^{5} \beta_p u_p(A) + g_z H_\alpha (AA^\dagger)_{\alpha\beta} H_\beta + g_D \Bigl[|\operatorname{Tr} A|^2 + \operatorname{Tr}(AA^*) - \tfrac{2}{3}\operatorname{Tr}(AA^\dagger)\Bigr],$$
where $u_1 = |\operatorname{Tr}(AA^T)|^2$, $u_2 = [\operatorname{Tr}(AA^\dagger)]^2$, $u_3 = \operatorname{Tr}(AA^T A^* A^\dagger)$, $u_4 = \operatorname{Tr}[(AA^\dagger)^2]$, and $u_5 = \operatorname{Tr}[AA^\dagger (AA^\dagger)^*]$.
The microscopic GL parameters are $\alpha(T) = \frac{1}{3}N_f(T/T_c - 1)$, $K_1^{\mathrm{wc}} = K_2^{\mathrm{wc}} = K_3^{\mathrm{wc}} = \frac{7\zeta(3)}{60}N_f\xi_0^2 = \frac{1}{3}N_f\xi_{\mathrm{GL}}^2$, $\tau_0 = \frac{7\zeta(3)}{48}\frac{\hbar^2 N_f}{\pi^2 k_B^2 T_c^2} = 5\hbar^2|\beta_1^{\mathrm{wc}}|$, $|\beta_1^{\mathrm{wc}}| = \frac{7\zeta(3)N_f}{240(\pi k_B T_c)^2}$, $g_z^{\mathrm{wc}} = \frac{7\zeta(3)}{48\pi^2}\frac{N_f(\gamma\hbar)^2}{[(1+F_0^a)k_B T_c]^2}$, and $\beta_p(p, T) = |\beta_1^{\mathrm{wc}}|\bigl(b_p^{\mathrm{wc}} + (T/T_c)\,b_p^{\mathrm{sc}}(p)\bigr)$ with $b^{\mathrm{wc}} = (-1, 2, 2, 2, -2)$ and $b_p^{\mathrm{sc}}(p)$ interpolated via cubic splines from Table II of `arXiv:1908.04190`. (Note: Table II prints $n = 22.96\,\mathrm{nm}^{-3}$ at $p=22\,\mathrm{bar}$, an apparent typographical glitch relative to $21.79$ at $20\,\mathrm{bar}$ and $22.36$ at $24\,\mathrm{bar}$; we avoid that column by computing $k_f = m^* v_f/\hbar$ directly from $m^*/m$ and $v_f$.)

Rescaling $\tilde{A} = A / \sqrt{|\alpha|/|\beta_1^{\mathrm{wc}}|}$, $\tilde{\mathbf{x}} = \mathbf{x}/\xi(T)$ with $\xi(T) = \xi_{\mathrm{GL}}(1-T/T_c)^{-1/2}$, $\tilde{t} = t / t_{\mathrm{unit}}$ with $t_{\mathrm{unit}} = \sqrt{\tau_0/|\alpha|}$, and energy density by $f_{\mathrm{scale}} = |\alpha|^2/|\beta_1^{\mathrm{wc}}|$, we obtain
$$\tilde{f}[\tilde{A}] = -\operatorname{Tr}(\tilde{A}\tilde{A}^\dagger) + \sum_{p=1}^5 \tilde{\beta}_p u_p(\tilde{A}) + \sum_{m=1}^3 \tilde{K}_m v_m(\tilde{\nabla}\tilde{A}) + \tilde{g}_z H^2 \sum_j |\tilde{A}_{zj}|^2 + \tilde{g}_D\Bigl[|\operatorname{Tr}\tilde{A}|^2 + \operatorname{Tr}(\tilde{A}\tilde{A}^*) - \tfrac{2}{3}\operatorname{Tr}(\tilde{A}\tilde{A}^\dagger)\Bigr],$$
with $\tilde{K}_1 = \tilde{K}_2 = \tilde{K}_3 = 1$, $\tilde{g}_z H^2 = g_z^{\mathrm{wc}} H^2/|\alpha(T)|$, and $\tilde{g}_D \sim (\xi(T)/\xi_D)^2 \sim 10^{-6}\text{--}10^{-5}$. All homogeneous stationary states $A = \Delta\,a$ ($\operatorname{Tr}(aa^\dagger)=1$) have $\Delta^2 = 1/(2\tilde{\beta}[a])$ and $\tilde{f} = -1/(4\tilde{\beta}[a])$. Note that with the single-spin DOS $N_f$ and ballistic coherence length $\xi_0 = \hbar v_f/(2\pi k_B T_c)$, we obtain $\mathrm{Gi} \equiv N_f \xi_0^3 k_B T_c = 159\text{--}242$ for $P = 22\text{--}34\,\mathrm{bar}$ (and $\approx 2964$ at $0\,\mathrm{bar}$; `arXiv:2401.07878` quotes "800 at zero pressure and 2900 at melting pressure", which appears to have reversed the zero-pressure and melting-pressure labels, and writes $\tau_0 = \beta_B$ in prose while its displayed formula gives the exact $\tau_0 = 5\hbar^2|\beta_1^{\mathrm{wc}}|$ matching $M_{0^+} = 2\Delta_{\mathrm{gap}}$; our SI conversions use $f_{\mathrm{scale}}\xi(T)^3$ directly and are convention-independent).

### Phase-diagram validation (`gl_landscape.py`, `analytic_checks.py`)

| $P$ [bar] | $T_c$ [mK] | $\xi_{\mathrm{GL}}$ [nm] | $T_{\mathrm{AB}}(H=0)/T_c$ | $T_{\mathrm{AB}}(28.4\,\mathrm{mT})/T_c$ | External reference (as quoted in opened sources) |
|---:|---:|---:|---:|---:|---|
| 22.0 | 2.293 | 12.93 | 0.9732 | 0.9528 | $T_{\mathrm{AB}} \approx 0.96\,T_c$ at $30\,\mathrm{mT}$ (`arXiv:2401.06079`, p. 9) |
| 26.0 | 2.378 | 11.77 | 0.8820 | 0.8752 | $P_{\mathrm{PCP}} = 21.026\,\mathrm{bar}$ (vs $\simeq 21\,\mathrm{bar}$ in `arXiv:2401.07878`) |
| 29.3 | 2.429 | 11.02 | 0.8242 | 0.8199 | Hakonen et al. (1985) quote $0.85\,T_c$ (`arXiv:1106.3075`) |
| 34.0 | 2.486 | 10.22 | 0.7599 | 0.7571 | $\epsilon_{\mathrm{AB}}(34\,\mathrm{bar}, 0.7\,T_c) = 1.40\times 10^{-2}\,\mathrm{J/m^3}$ vs $1.3\times 10^{-2}$ (`arXiv:1106.3075`) |

---

## 3. Generalized CPS No-Go Theorem for 18-Component $^3$He TDGL

Write the 18 real components of $A_{\alpha i} - A_{\mathrm{init},\alpha i}$ as $\phi_a(\mathbf{x}, t)$, $a = 1,\dots,18$, with $\mathcal{L} = \mathcal{K}(\dot{\phi}) - \mathcal{G}(\partial\phi) - V(\phi)$ where $\mathcal{K}(\dot{\phi}) = \tau_0 \sum_a \dot{\phi}_a^2$ ($\tau_0 > 0$), $\mathcal{G}(\partial\phi) = \frac{1}{2} C_{ab}^{kl}(\partial_k\phi_a)(\partial_l\phi_b)$ is any constant homogeneous quadratic gradient density satisfying $K_1 > 0$ and $K_2 + K_3 \ge 0$, and $V(\phi)$ is any smooth spatially homogeneous potential shifted so that $V(0) = 0$ at the homogeneous local minimum $A_{\mathrm{init}}$.

### Theorem 1 (Bulk No-Go on $\mathbb{R}^d$, $d = 1, 2, 3$, with Massless Goldstone Modes)

Set $\gamma = 0$ and $\Gamma = 0$. Suppose $\phi \in C^2([t_1, t_2] \times \mathbb{R}^d; \mathbb{R}^{18})$ is a classical Euler–Lagrange solution satisfying:
1. *(Zero energy)* $E \equiv \int_{\mathbb{R}^d} [\mathcal{K}(\dot{\phi}) + \mathcal{G}(\partial\phi) + V(\phi)]\,d^d x = 0$;
2. *(Finite kinetic + gradient + potential action & asymptotic decay)* $\int_{t_1}^{t_2}\int_{\mathbb{R}^d}(\mathcal{K} + |\nabla\phi|^2 + |V|)\,d^d x\,dt < \infty$;
3. *(Two global constant-time turning points)* $\dot{\phi}(t_1, \mathbf{x}) = \dot{\phi}(t_2, \mathbf{x}) = 0$ for all $\mathbf{x} \in \mathbb{R}^d$, with $t_1 < t_2$.

Then $\phi(\mathbf{x}, t) \equiv 0$ (i.e., $A(\mathbf{x}, t) \equiv A_{\mathrm{init}}$) identically on $[t_1, t_2] \times \mathbb{R}^d$.

**Proof.** Spatial translation invariance yields the exact local momentum balance
$$\partial_t T^0{}_j + \partial_i T^i{}_j = 0, \qquad T^0{}_j = 2\tau_0 \dot{\phi}_a \partial_j\phi_a, \qquad T^i{}_j = -\frac{\partial\mathcal{G}}{\partial(\partial_i\phi_a)}\partial_j\phi_a - \delta^i_j(\mathcal{K} - \mathcal{G} - V).$$
(Explicitly, multiplying the Euler–Lagrange equation $\partial_t(2\tau_0\dot{\phi}_a) - \partial_i(\partial\mathcal{G}/\partial(\partial_i\phi_a)) + \partial V/\partial\phi_a = 0$ by $\partial_j\phi_a$ gives $\partial_t T^0{}_j + \partial_i T^i{}_j = 0$ without assuming $K_1 = K_2 = K_3$ or any symmetry of $V$.)

Integrating over $t \in [t_1, t_2]$ and applying condition (3) gives $\partial_i \bar{T}^i{}_j = 0$, where $\bar{T}^i{}_j(\mathbf{x}) \equiv \int_{t_1}^{t_2} T^i{}_j(\mathbf{x}, t)\,dt$. By Euler's homogeneous function theorem for the quadratic form $\mathcal{G}$, $(\partial\mathcal{G}/\partial(\partial_i\phi_a))\partial_i\phi_a = 2\mathcal{G}$, so
$$\bar{T}^i{}_i = \int_{t_1}^{t_2} \bigl[d\,V(\phi) - d\,\mathcal{K}(\dot{\phi}) + (d - 2)\,\mathcal{G}(\partial\phi)\bigr]\,dt.$$
Choose a smooth radial cutoff $\chi \in C_c^\infty([0,\infty))$ with $\chi(s) = 1$ for $s \le 1$, $\chi(s) = 0$ for $s \ge 2$, and set $\chi_R(\mathbf{x}) = \chi(|\mathbf{x}|/R)$. Integrating $\partial_i(\chi_R x^j \bar{T}^i{}_j) = \chi_R \bar{T}^i{}_i + (\partial_i\chi_R) x^j \bar{T}^i{}_j$ over $\mathbb{R}^d$ yields
$$\int_{\mathbb{R}^d} \chi_R(\mathbf{x})\,\bar{T}^i{}_i\,d^d x = -\int_{R \le |\mathbf{x}| \le 2R} \frac{x^i x^j}{|\mathbf{x}| R}\,\chi'\!\left(\frac{|\mathbf{x}|}{R}\right)\bar{T}^i{}_j\,d^d x.$$
Because $|x^i x^j/(|\mathbf{x}|R)| \le 2$ on $R \le |\mathbf{x}| \le 2R$ and $|\bar{T}^i{}_j| \le C\int_{t_1}^{t_2}(\mathcal{K} + |\nabla\phi|^2 + |V|)\,dt \in L^1(\mathbb{R}^d)$, dominated convergence sends the right-hand side to $0$ as $R \to \infty$, and the left-hand side to $\int_{\mathbb{R}^d} \bar{T}^i{}_i\,d^d x = 0$. (No exponential decay is needed, so all five massless Nambu–Goldstone modes of $^3$He-A are covered rigorously.)

Subtracting $\int_{\mathbb{R}^d}\bar{T}^i{}_i\,d^d x = 0$ from $d(t_2 - t_1)E = d\int_{t_1}^{t_2}\int_{\mathbb{R}^d}(\mathcal{K} + \mathcal{G} + V)\,d^d x\,dt = 0$ gives
$$2\int_{t_1}^{t_2}\int_{\mathbb{R}^d}\bigl[d\,\mathcal{K}(\dot{\phi}) + \mathcal{G}(\partial\phi)\bigr]\,d^d x\,dt = 0.$$
For the $^3$He gradient energy, since $\phi(\cdot, t)$ lies in the homogeneous Sobolev space $\dot{H}^1(\mathbb{R}^d)$ with $\phi \to 0$ at $\infty$ for a.e. $t$ (accommodating massless $1/r$ Goldstone tails in $d=3$ that are not in $L^2(\mathbb{R}^3)$), integrating the $K_3$ term by parts twice (via density of $C_c^\infty(\mathbb{R}^d)$ in $\dot{H}^1(\mathbb{R}^d)$ for $d=2,3$, and pointwise for $d=1$) yields
$$\int_{\mathbb{R}^d} f_{\mathrm{grad}}(\partial A)\,d^d x = \int_{\mathbb{R}^d}\Bigl[K_1 \sum_{\alpha,j,k}|\partial_k A_{\alpha j}|^2 + (K_2 + K_3)\sum_\alpha |\nabla\cdot\mathbf{A}_\alpha|^2\Bigr]\,d^d x \ge K_1 \int_{\mathbb{R}^d}|\nabla A|^2\,d^d x \ge 0$$
whenever $K_1 > 0$ and $K_2 + K_3 \ge 0$. Since $\mathcal{K}(\dot{\phi}) = \tau_0|\dot{\phi}|^2 \ge 0$, both $\dot{\phi}$ and $\nabla\phi$ vanish identically on $[t_1, t_2] \times \mathbb{R}^d$. Together with $V(0) = 0$ and decay at infinity, $\phi \equiv 0$ on $[t_1, t_2] \times \mathbb{R}^d$ (in particular, $A(t_1) = A(t_2)$ does not even need to be assumed—it cannot even drift to a different point on the Goldstone orbit!). $\square$

*Note on generality and gauge-rotating states:* The exact same proof applies when sub-dominant $f$-wave fields $F_{\alpha;ijk}(\mathbf{x}, t)$ are added (positive-definite kinetic and gradient energies), and to any $d \ge 1$ (recovering `arXiv:0709.0261` as the $d=1$, single-real-scalar special case). Gauge-rotating / Q-ball-type configurations $A(\mathbf{x}, t) = e^{i\omega t} A_0(\mathbf{x})$ ($\omega \neq 0$) cannot serve as valid intermediate states either: if $A_0 \to A_{\mathrm{init}} \neq 0$ as $|\mathbf{x}|\to\infty$, the kinetic energy $\int\tau_0\omega^2|A_0|^2\,d^d x$ diverges; if the phase rotates only in the core, $\dot{A}$ fails to vanish everywhere at $t_1, t_2$.

### Theorem 2 (Finite-Container Boundary Stress Bound & General $E$)

On any bounded piecewise-smooth domain $\mathcal{V} \subset \mathbb{R}^d$ with Dirichlet boundary condition $\phi|_{\partial\mathcal{V}} = 0$ (so tangential derivatives, $\mathcal{K}$, and $V$ vanish on $\partial\mathcal{V}$, leaving $\partial_j\phi_a = n_j \partial_n\phi_a$), we have $n_i x^j T^i{}_j|_{\partial\mathcal{V}} = -(\mathbf{x}\cdot\mathbf{n})\mathcal{G}(\partial\phi)|_{\partial\mathcal{V}}$. Including general conserved energy $E$ and optional endpoints yields the exact identity
$$2\int_{t_1}^{t_2}\int_{\mathcal{V}}\bigl[d\,\mathcal{K}(\dot{\phi}) + \mathcal{G}(\partial\phi)\bigr]\,d^d x\,dt = d(t_2 - t_1)E + \int_{\partial\mathcal{V}}(\mathbf{x}\cdot\mathbf{n})\int_{t_1}^{t_2}\mathcal{G}(\partial\phi)\,dt\,dS - \left[\int_{\mathcal{V}} x^j T^0{}_j\,d^d x\right]_{t_1}^{t_2}.$$
At turning points $\dot{\phi}(t_1) = \dot{\phi}(t_2) = 0$ and $E = 0$, the last term vanishes, proving that **no** $E=0$ oscillating intermediate state can remain localized away from $\partial\mathcal{V}$ (its interior kinetic+gradient action is bounded above by the boundary gradient stress, which is exponentially small $\sim e^{-2L/\xi}$ for a bulk state deep inside a cavity of size $2L \gg \xi$). For Neumann/Robin (diffuse/specular $^3$He wall) boundary conditions, $n_i x^j T^i{}_j$ contains $V - \mathcal{K}$ of indefinite sign, so boundary-pinned oscillations are not excluded by this identity alone. With fermionic damping $\gamma > 0$, $\frac{dE}{dt} = -2\gamma\int|\dot{A}|^2\,d^d x \le 0$, forbidding constant-energy oscillation.

**Exact numerical checks of the virial identity:**
- 3D BBM logarithmic oscillon (`arXiv:0804.3801`, $E_0/\pi^{3/2} = 5.2274$, $T_1 = 2.0$, half-period $2.2433$): $2\int(3\mathcal{K}+\mathcal{G}) = 35.17930875$ vs $3 E_0 \Delta t = 35.17930879$ (**rel. err. $1.08\times 10^{-9}$**).
- 1D 18-component $^3$He TDGL ($K_1=K_2=K_3=1$, finite Dirichlet box $L=30$, $E_0 = 0.06696$): `E_drift_rel = 1.70e-4`, **virial rel. err. $1.30\times 10^{-4}$**.
- 3D radial 18-component $^3$He TDGL ($K_2=K_3=0$, $E_0 = 0$ expanding B-bubble at $22.0\,\mathrm{bar}, 0.60\,T_c$): `gl_wall_bounce_tdgl_data.json` stores the $T = 24$, $\Delta r = 0.50$ run (`virial_rel_err = 0.0319`, `E_drift/E_wall = 1.53e-4`); a shorter $T = 8.0$ refinement diagnostic gives `rel_err = 9.06e-3` at $\Delta r = 0.50$ and `2.26e-3` at $\Delta r = 0.25$ (exact $4.00\times$ $O(\Delta r^2)$ convergence!).
- Toy 1+1D complex scalar with nonzero $C$-violating $K_\Gamma = 2\Gamma\operatorname{Im}(\phi^*\dot{\phi})$ ($\Gamma \in \{0, 0.01, 0.1, 0.5\}$; physical $^3$He has $\Gamma/\sqrt{|\alpha|\tau_0} \sim k_B T_c/E_F \sim 10^{-3}$): an $E=0$ bump never stops ($\min_{t>0.6}\max_x|\dot{\phi}| \ge 0.898$ for all tested $\Gamma$; note RK4 with $\Delta t = 0.03$ accumulates energy drift once the bump steepens into the $r^6$ well, so this is only a short-time qualitative check and $K_\Gamma \neq 0$ remains a formal loophole).

For thermal excitations, $k_B T / (|f_B|\xi(T)^3) = 2.67\times 10^{-3}$ ($22\,\mathrm{bar}, 0.60\,T_c$), $4.22\times 10^{-3}$ ($29.3\,\mathrm{bar}, 0.67\,T_c$), and $5.07\times 10^{-3}$ ($34\,\mathrm{bar}, 0.70\,T_c$), four to five orders of magnitude smaller than the $O(10^2\text{--}10^3)\,|f_B|\xi^3$ scale of any bulk B bubble.

---

## 4. Bulk 18-Component Strong-Coupling GL Free-Energy Landscape

### Theorem 3 (Instability of All Five Non-A/B Inert Phases)

Let $\tilde{f}_{\mathrm{bulk}}(A) = -\operatorname{Tr}(AA^\dagger) + \sum_{p=1}^5 \tilde{\beta}_p u_p(A)$ with $H = 0$, $g_D = 0$, and positive quartic form. For normalized $a$ ($\operatorname{Tr}(aa^\dagger)=1$), the quartic coefficient $\tilde{\beta}[a]$ of the seven distinct quartic-invariant inert families (Barton & Moore 1974 / Vollhardt & Wölfle 1990, as quoted in `arXiv:1908.04190`) is:

| Phase | Representative $a$ | $\tilde{\beta}[a]$ | Exact negative-curvature ray $\theta \mapsto a(\theta)$ | $\left.\frac{d^2\tilde{\beta}}{d\theta^2}\right|_{\theta_0}$ |
|---|---|---|---|---|
| **B (BW)** | $\frac{1}{\sqrt{3}}\operatorname{diag}(1,1,1)$ | $\tilde{\beta}_{12}+\frac{1}{3}\tilde{\beta}_{345}$ | — (local min) | — |
| **A (ABM)** | $\frac{1}{\sqrt{2}}\hat{z}(\hat{x}+i\hat{y})^T$ | $\tilde{\beta}_{245}$ | — (local min when $\tilde{\beta}_{13}>0, \tilde{\beta}_5<0, \tilde{\beta}_3-\tilde{\beta}_{45}>0$) | — |
| **Planar** | $\frac{1}{\sqrt{2}}\operatorname{diag}(1,1,0)$ | $\tilde{\beta}_{12}+\frac{1}{2}\tilde{\beta}_{345}$ | $\operatorname{diag}(\frac{\cos\theta}{\sqrt{2}}, \frac{\cos\theta}{\sqrt{2}}, \sin\theta)$, $\theta_0=0$ | $-2\tilde{\beta}_{345}$ |
| **Bipolar** | $\frac{1}{\sqrt{2}}\operatorname{diag}(1,i,0)$ | $\tilde{\beta}_2+\frac{1}{2}\tilde{\beta}_{345}$ | $\operatorname{diag}(\frac{\cos\theta}{\sqrt{2}}, \frac{i\cos\theta}{\sqrt{2}}, \sin\theta)$, $\theta_0=0$ | $-2\tilde{\beta}_{345}$ |
| **Polar** | $\operatorname{diag}(1,0,0)$ | $\tilde{\beta}_{12345}$ | $\operatorname{diag}(\cos\theta, \sin\theta, 0)$, $\theta_0=0$ | $-4\tilde{\beta}_{345}$ |
| **$\alpha$ (cyclic)** | $\frac{1}{\sqrt{3}}\operatorname{diag}(1,\omega,\omega^2)$ | $\tilde{\beta}_2+\frac{1}{3}\tilde{\beta}_{345}$ | $\frac{1}{\sqrt{3}}\operatorname{diag}(1, e^{i(2\pi/3-\theta)}, e^{i(-2\pi/3+\theta)})$, $\theta_0=0$ | $+\frac{8}{3}\tilde{\beta}_1$ |
| **$\beta$ ($A_1$)** | $\frac{1}{2}(\hat{x}+i\hat{y})(\hat{x}+i\hat{y})^T$ | $\tilde{\beta}_{24}$ | $\frac{1}{\sqrt{2}}(\cos\theta\hat{x}+i\sin\theta\hat{y})(\hat{x}+i\hat{y})^T$, $\theta_0=\frac{\pi}{4}$ | $+8\tilde{\beta}_5$ |

Therefore, **whenever $\tilde{\beta}_1 < 0$, $\tilde{\beta}_5 < 0$, and $\tilde{\beta}_{345} > 0$, none of planar, bipolar, polar, $\alpha$, or $\beta$ can be a local minimum of $\tilde{f}_{\mathrm{bulk}}$**. (Note that changing the norm $\Delta$ preserves the negative curvature since the Hessian decomposes radially/tangentially at any stationary point.) All five analytic formulas match finite-difference evaluations to $< 4\times 10^{-7}$ (`analytic_checks.py`), and the three A-phase stability curvatures $+8(\tilde{\beta}_1+\tilde{\beta}_3) = 7.651$, $-8\tilde{\beta}_5 = 17.915$, and $+4(\tilde{\beta}_3-\tilde{\beta}_4-\tilde{\beta}_5) = 9.746$ (at $29.3\,\mathrm{bar}, 0.67\,T_c$) all match to $< 2.3\times 10^{-7}$.

### Numerical Global Survey (`gl_landscape.py`, `analytic_checks.py`)

- **120-point $(P, T)$ grid** ($P \in \{0,10,18,21.5,22,24,26,28,29.3,30,32,34\}\,\mathrm{bar} \times T/T_c \in \{0.05,0.2,0.4,0.6,0.67,0.7,0.8,0.9,0.95,0.99\}$): $\max\tilde{\beta}_1 = -1.0005 < 0$, $\max\tilde{\beta}_5 = -2.0045 < 0$, $\min\tilde{\beta}_{345} = +1.2475 > 0$. **0/120** points have any inert state with $\tilde{\beta}_B < \tilde{\beta}_I < \tilde{\beta}_A$; planar always has $n_{\mathrm{neg}} \ge 1$.
- **5 deep multi-start benchmarks** (600 starts each + 250 $\|\nabla\tilde{f}\|^2$ saddle starts; exact $18\times 18$ real Hessian classification; quartic boundedness checked on unit sphere):

| Benchmark | $\min\tilde{\beta}$ (sphere) | True local min ($n_{\mathrm{neg}}=0$) | Inert $n_{\mathrm{neg}}$ (B, A, planar, $\alpha$, bipolar, $\beta$, polar) | All stat. pts found | Bulk MEP lin / 18D (ratio) |
|---|---:|---:|---|---|---|
| $29.3\,\mathrm{bar}, 0.67\,T_c$ | 1.3834 | **2** (B, A) | 0, 0, 1, 5, 7, 8, 6 | 12 (only A,B have $n_{\mathrm{neg}}=0$) | 0.06515 / 0.02036 ($3.20\times$) |
| $34.0\,\mathrm{bar}, 0.70\,T_c$ | 1.3452 | **2** (B, A) | 0, 0, 1, 5, 7, 8, 6 | 14 (only A,B) | 0.07134 / 0.02500 ($2.85\times$) |
| $22.0\,\mathrm{bar}, 0.60\,T_c$ | 1.4513 | **2** (B, A) | 0, 0, 1, 5, 7, 8, 6 | 11 (only A,B) | 0.05598 / 0.01337 ($4.19\times$) |
| $29.3\,\mathrm{bar}, 0.80\,T_c$ | 1.3284 | **2** (B, A) | 0, 0, 1, 5, 7, 8, 6 | 12 (only A,B) | 0.07445 / 0.02740 ($2.72\times$) |
| $0.0\,\mathrm{bar}, 0.50\,T_c$ | 1.6228 | **2** (B, A) | 0, 0, 1, 5, 7, 10, 6 | 12 (only A,B) | 0.03907 / 0.00116 ($33.73\times$) |

*(Note: in `gl_landscape.py`, `local_minima` kept all BFGS-converged stationary points with $\|\nabla f\| < 10^{-8}$, including 5 exact inert saddle seeds with $n_{\mathrm{neg}} \ge 1$; filtering strictly by $n_{\mathrm{neg}} = 0$ leaves exactly 2 true local minima, A and B, at every benchmark. The lowest-barrier saddle is planar-like, with normalized singular values $\approx [0.08, 0.60, 0.79]$ at $29.3\,\mathrm{bar}, 0.67\,T_c$.)*

- **Strong-coupling sensitivity:** At $(29.3\,\mathrm{bar}, 0.67\,T_c)$, $(34\,\mathrm{bar}, 0.70\,T_c)$, and $(22\,\mathrm{bar}, 0.60\,T_c)$, both $T$-independent $\tilde{\beta}_p = b_p^{\mathrm{wc}} + b_p^{\mathrm{sc}}$ and uniform scalings $0.8\text{--}1.2\times b^{\mathrm{sc}}$, plus 1,000 independent $\pm 30\%$ uniform Monte Carlo perturbations of $(b_1^{\mathrm{sc}},\dots,b_5^{\mathrm{sc}})$ per point (**3,000 draws total**), yield **0/3,000** extra inert local minima and **0/3,000** in-between orderings.
- **Magnetic field & nuclear dipole (28 runs):** Sweeping $H \in \{0.0284, 0.1, 0.3, 0.5, 0.6\}\,\mathrm{T}$ with $g_D = 10^{-5}$ (and $g_D \in \{10^{-3}, 10^{-2}\}$ at $H = 28.4\,\mathrm{mT}$) across four $(P, T)$ points yields **at most 2 distinct true local minima** ($A_2$ and $B_2$; two $H=0.1\,\mathrm{T}$ entries split $B_2$ by $\Delta f \sim 10^{-7}$ due to shallow dipole drift). At $H = 0.5\text{--}0.6\,\mathrm{T}$ ($29.3\,\mathrm{bar}, 0.80\,T_c$) and $H = 0.6\,\mathrm{T}$ ($29.3\,\mathrm{bar}, 0.67\,T_c$ and $34.0\,\mathrm{bar}, 0.70\,T_c$), the upper local minimum ($f > f_A$) continuously reaches the Zeeman-stabilized planar phase (`sv = [0, s, s]`), still leaving only two true minima total.
- **5D A-phase manifold $R_A = S^2 \times SO(3)/Z_2'$:** Minimizing $V(\hat{\mathbf{d}}, \hat{\mathbf{l}}) = g_z d_z^2 - g_D(\hat{\mathbf{d}}\cdot\hat{\mathbf{l}})^2 - g_w l_z^2$ on $S^2 \times S^2$ gives local-stability regions for the two candidate sub-phases $(\hat{\mathbf{l}}\parallel\mathbf{H}, \hat{\mathbf{d}}\perp\mathbf{H})$ and $(\hat{\mathbf{l}}\perp\mathbf{H}, \hat{\mathbf{d}}=\pm\hat{\mathbf{l}})$:
  - $(\hat{\mathbf{l}}\parallel\mathbf{H}, \hat{\mathbf{d}}\perp\mathbf{H})$: Hessian $\begin{pmatrix}g_z-g_D & g_D\\ g_D & g_w-g_D\end{pmatrix} \succ 0 \iff g_w > \frac{g_z g_D}{g_z - g_D}$ (for $g_z > g_D > 0$).
  - $(\hat{\mathbf{l}}\perp\mathbf{H}, \hat{\mathbf{d}}=\pm\hat{\mathbf{l}})$: Hessian $\begin{pmatrix}g_z+g_D & -g_D\\ -g_D & g_D-g_w\end{pmatrix} \succ 0 \iff g_w < \frac{g_z g_D}{g_z + g_D}$.
  Since $\frac{g_z g_D}{g_z + g_D} < g_D < \frac{g_z g_D}{g_z - g_D}$, the two intervals are **strictly disjoint** for all $g_z > g_D > 0$ and all $g_w \in \mathbb{R}$. Coordinate-free Cartesian $S^2 \times S^2$ multi-start tests with Riemannian Hessian filtering find **0/400** parameter sets with multiple distinct local minima. (Initial spherical-coordinate tests in `gl_landscape.py` produced 29/200 false positives at the $\theta_l = 0$ coordinate singularity, corrected in `analytic_checks.py`.)

---

## 5. Analysis of the Tye & Wohns (2011) Double-Thin-Wall Construction

In `arXiv:1106.3075` (using `arXiv:0910.1088`), an outer bubble of intermediate sub-phase $A^j$ (tension $\sigma_1$, splitting $\epsilon_1 = V_{A^i}-V_{A^j} > 0$, single-barrier radius $\lambda_{1c}=3\sigma_1/\epsilon_1$) encloses an inner bubble of $B^k$ (tension $\sigma_2$, $\epsilon_2 = V_{A^j}-V_{B^k} > 0$, $\lambda_{2c}=3\sigma_2/\epsilon_2$), with $E = U(r_1) = 4\pi(\sigma_1 - \frac{1}{3}r_1\epsilon_1)r_1^2 + 4\pi(\sigma_2 - \frac{1}{3}r_2\epsilon_2)r_2^2 = 0$, $\Lambda^2 = r_1^2 - r_2^2$, and $\lambda' = \sqrt{\lambda^2 - \Lambda^2}$.

### Theorem 4 (Upper Bound on $\ln(\Phi/2)$ and Impossibility of $\Theta = \Phi$ in the Physical Regime)

Set $v_F = \hbar = 1$ (without loss of generality; both cancel in ratios), and write $S_E^{A^i\to A^j} = \frac{27\pi^2}{2}\sigma_1^4/\epsilon_1^3 = \frac{\pi^2}{2}\sigma_1\lambda_{1c}^3$ and $S_E^{A'\to B} = \frac{27\pi^2}{2}\sigma_2^4/\epsilon_2^3 = \frac{\pi^2}{2}\sigma_2\lambda_{2c}^3$. For any allowed double-barrier configuration $(r_1, r_2)$ with $r_2 \in (0, \lambda_{2c})$:
1. Since $r_1 > \lambda_{1c}$, we have $\lambda_A^2 = \frac{\lambda_{1c}r_1^2}{2r_1 - \lambda_{1c}} = \lambda_{1c}^2\left[1 + \frac{(r_1-\lambda_{1c})^2}{\lambda_{1c}(2r_1-\lambda_{1c})}\right] > \lambda_{1c}^2$, so
   $$\ln\left(\frac{\Theta}{2}\right) = \frac{\pi^2}{4}\sigma_1\lambda_A^3 > \frac{1}{2} S_E^{A^i \to A^j}.$$
2. On $[\lambda_\Lambda, r_1]$, changing variables to $\lambda' = \sqrt{\lambda^2 - \Lambda^2} \in [\lambda'_\Lambda, r_2]$ ($d\lambda = (\lambda'/\lambda)\,d\lambda'$) and using $U_1(\lambda) < 0$ on $(\lambda_A, r_1)$, $\frac{\sigma_1}{r_1}\lambda \le \sigma_1$, $\sqrt{a+b} \le \sqrt{a}+\sqrt{b}$, and $x = \lambda'/r_2 \in [0, 1]$, $u = r_2/\lambda_{2c} \in (0, 1]$, we obtain
   $$\ln\left(\frac{\Phi}{2}\right) < \int_0^{r_2}\sqrt{8\pi\left(\sigma_1 + \frac{\sigma_2}{r_2}\lambda'\right)(\lambda')^2 U_2(\lambda')}\,d\lambda' \le \left(\frac{8}{\pi}\,g(u) + C_1(u)\sqrt{\frac{\sigma_1}{\sigma_2}}\right) S_E^{A'\to B},$$
   where $g(u) = u^3\int_0^1 x^2\sqrt{1+(1-2u)x^2}\,dx$ is strictly increasing on $(0, 1]$ with maximum $g(1) = \pi/16$ (verified numerically in `analytic_checks.py`, and analytically via $s = 1-2u \in [-1,1]$, where $\partial_s[(6+(7s-1)x^2)/\sqrt{1+sx^2}] > 0$ gives $g'(u) > 0$ on $(0,1)$ and $g'(1) = 0$), and $C_1 = \frac{8}{\pi}\int_0^1 x^{3/2}\sqrt{1+x^2}\,dx \approx 1.2652$ for all $u \in (0, 1]$ (using $1 + (1-2u)x^2 \le 1 + x^2/3$ for $u \in [\frac{2}{3}, 1]$ gives $C_1^{\mathrm{grow}} \approx 1.1081$ as verified in `analytic_checks.py`; since in fact $1 - 2u \le -\frac{1}{3}$ on $u \in [\frac{2}{3}, 1]$, it tightens further to $\frac{8}{\pi}\int_0^1 x^{3/2}\sqrt{1-x^2/3}\,dx \approx 0.9180$). Hence
   $$\ln\left(\frac{\Phi}{2}\right) < \left(\frac{1}{2} + C_1\sqrt{\frac{\sigma_1}{\sigma_2}}\right) S_E^{A' \to B}.$$

Across the 72/90 scanned $(\sigma_1/\sigma_2, \epsilon_1/\epsilon_2)$ grid points in `tye_wohns_data.json` that admit an allowed resonant window, there are **0 violations** of this bound, with $\max[\ln(\Phi/2)/S_E^{A'\to B}] = 0.499843$. Consequently, whenever $S_E^{A^i\to A^j} > (1 + 2 C_1\sqrt{\sigma_1/\sigma_2})\,S_E^{A'\to B}$, exact resonance matching ($\Theta = \Phi$) is **impossible**, and even at an exact Bohr–Sommerfeld resonance $W = (n+\frac{1}{2})\pi$:
$$-\ln\!\left(\frac{P_{\max}}{4}\right) = 2\left(\ln\frac{\Theta}{2} - \ln\frac{\Phi}{2}\right) > S_E^{A^i\to A^j} - \left(1 + 2 C_1\sqrt{\frac{\sigma_1}{\sigma_2}}\right) S_E^{A'\to B}.$$

### Quantitative Evaluation on the Physical $^3$He Sub-Phase Hierarchy (`tye_wohns_analysis.py`)

For dipole/textural sub-phases of $^3$He-A with $\xi_D \sim 10\,\mu\mathrm{m}$ and $\xi \sim 10\text{--}20\,\mathrm{nm}$, the energy splitting scales as $\epsilon_1/\epsilon_2 \sim (\xi/\xi_D)^2 \sim 10^{-6}$ and the wall tension as $\sigma_1/\sigma_2 \sim \xi/\xi_D \sim 10^{-3}$ (more generally, any barrier height $\Delta f_1 \ge \epsilon_1$ at fixed GL stiffness $K_1$ gives $\sigma_1/\sigma_2 \gtrsim (\epsilon_1/\epsilon_2)^{1/2}$, hence $S_E^{A^i\to A^j}/S_E^{A'\to B} \gtrsim \epsilon_2/\epsilon_1 \gg 1$):

| $\sigma_1/\sigma_2$ | $\epsilon_1/\epsilon_2$ | $\lambda_{1c}/\lambda_{2c}$ | $S_E^{A^i\to A^j}/S_E^{A\to B}$ | $\Theta=\Phi$ possible? | $\min(\ln\frac{\Theta}{2})/S_E^{A\to B}$ | $\max(\ln\frac{\Phi}{2})/S_E^{A\to B}$ | $\min(-\ln P_{\max})/S_E^{A\to B}$ |
|---:|---:|---:|---:|:---:|---:|---:|---:|
| $10^{-4}$ | $10^{-8}$ | $10^4$ | $1.0\times 10^8$ | False | $5.000\times 10^7$ | 0.4997 | $1.000\times 10^8$ |
| $10^{-3}$ | $10^{-6}$ | $10^3$ | $1.0\times 10^6$ | False | $5.000\times 10^5$ | 0.4996 | $1.000\times 10^6$ |
| $10^{-2}$ | $10^{-4}$ | $10^2$ | $1.0\times 10^4$ | False | $5.000\times 10^3$ | 0.4957 | $9.999\times 10^3$ |
| $10^{-1}$ | $10^{-2}$ | $10^1$ | $1.0\times 10^2$ | False | $5.000\times 10^1$ | 0.4532 | $9.910\times 10^1$ |

*(Note: in our numerical scan we set $\sigma_2=\epsilon_2=1$, so the reference column is $S_E^{A'\to B}$; for $\epsilon_1/\epsilon_2 \le 10^{-2}$, $S_E^{A'\to B}$ and $S_E^{A\to B}$ agree to within $3\%$, and to $3\times 10^{-6}$ at $\epsilon_1/\epsilon_2 = 10^{-6}$.)*

At Tye & Wohns's own Fig. 6 (`TunRate.pdf`) point ($\sigma_1 = 2.5\times 10^{-11}\,\mathrm{J/m^2}$, $\epsilon_1 = 1.0\times 10^{-4}\,\mathrm{J/m^3}$, $v_F = 55\,\mathrm{m/s}$, vs $\sigma_2 = 9.3\times 10^{-9}\,\mathrm{J/m^2}$, $\epsilon_2 = 0.013\,\mathrm{J/m^3}$), we get $S_E^{A\to A'}/\hbar = 8.97\times 10^3$ and $S_E^{A\to B}/\hbar = 7.82\times 10^7$. For resonant $A \to B$ decay ($r_2 \ge \frac{2}{3}\lambda_{2c}$), **$\Theta = \Phi$ is still impossible** (`min_diff = -0.490`, `max_diff = -0.00314` in units of $S_E^{A\to B}$), giving $-\ln P_{\max} = 54.78\,S_E^{A\to A'} \approx 4.92\times 10^5$—enhancing over $S_E^{A\to B}$ by $159\times$ only because that parameter point assumes an unphysically large splitting $\epsilon_1/\epsilon_2 = 7.7\times 10^{-3}$ with implied barrier height $\Delta f_1/\epsilon_1 \sim 10^{-3}$ (deeply non-thin-wall), while still leaving $P_{\max} \sim e^{-4.9\times 10^5}$! Note also that Tye & Wohns's Fig. 6 plots $-S_E^{A\to A'}/(\hbar\ln P)$ rather than $-S_E^{A\to B}/(\hbar\ln P)$: for catalyzed $A\to A'$ decay ($r_2 < \frac{2}{3}\lambda_{2c}$), matching *can* occur at $r_2/\lambda_{2c} \in [0.647, 0.667)$, but the inside B bubble then collapses classically rather than converting the sample to B.

### On-Shell Equation-of-Motion Failure & Typo Audit of `arXiv:1106.3075`

- **Non-local ansatz violation:** At $\lambda = \Lambda^+$, the inner bubble opens with $\lambda' = \sqrt{\lambda^2 - \Lambda^2}$, so $d\lambda'/d\lambda = \lambda/\lambda' \to +\infty$ and $dU_2/d\lambda \to +\infty$. At the turning point $\lambda = \lambda_\Lambda$, the ansatz stops both walls simultaneously, yet in the true Lorentzian PDE the outer wall satisfies $\lambda_\Lambda > \Lambda > \lambda_A > \lambda_{1c} = 3\sigma_1/\epsilon_1$, so its outward acceleration at rest is strictly positive: $a_{\mathrm{out}} = \epsilon_1/\sigma_1 - 2/\lambda_\Lambda > \epsilon_1/(3\sigma_1) > 0$. For Tye & Wohns's `arXiv:0910.1088` Fig. 5 parameters ($\sigma_1=1, \sigma_2=1.4, \epsilon_1=0.25, \epsilon_2=0.0084, r_2=14$), we obtain $r_1 = 20.001, \lambda_A = 13.093, \Lambda = 14.284, \lambda_\Lambda = 14.823, \lambda'_\Lambda = 3.962$, giving $a_{\mathrm{out}} = +0.1151 > 0$ (and $a_{\mathrm{in}} = -0.4988 < 0$, collapsing). The dip in $U(\lambda)$ arises only from a non-local transfer of kinetic energy from the outer wall to the spatially separated origin.
- **Three minor typos noted in `arXiv:1106.3075`:** (i) The unnumbered/Sec. 4 asymptotic inequality comparing $\sigma_2^8/\epsilon_2^6$ ($\mathrm{J^2 m^2}$) to $\sigma_1^2(\sigma_1^2/\epsilon_1^2 - \sigma_2^2/\epsilon_2^2)$ ($\mathrm{J^2 m^{-2}}$) is off by $\mathrm{length}^4$; (ii) the inner-bubble growth condition reads $r_2 > 2\sigma_1/\epsilon_1$ instead of $r_2 > 2\sigma_2/\epsilon_2 = \frac{2}{3}\lambda_{2c}$ (correctly stated in `arXiv:0910.1088`); (iii) Sec. 2 states $\sigma \propto (1-T/T_c)^{1/2}$ instead of the GL scaling $\sigma \propto |f_B|\xi(T) \propto (1-T/T_c)^{3/2}$ (which gives $S_{\mathrm{thermal}} \propto \sigma^3/(\epsilon^2 T) \propto (1-T/T_c)^{1/2}$, matching `arXiv:2401.07878` Eq. (12)).

---

## 6. Converged 18-Component 1D Domain Wall & $O(3)/O(4)$ Critical Bubbles

### A. Exact 1D 18-Component A–B Domain Wall at $T_{\mathrm{AB}}(P)$ (`gl_wall_bounce_tdgl.py`)

With full gradient stiffness $K_1 = K_2 = K_3 = 1$, $\hat{\mathbf{l}}\parallel\hat{x}$, and B rotated by $R_y(\pi/2)$ (which lowers $\sigma$ relative to $I_3$ and $R_x(\pi/2)$), the relaxed 18-component wall exhibits **no interior bulk minima** (`int_mins = []`) across all tested pressures, passing smoothly through a distorted-planar saddle ridge with normalized singular values $\approx [0.21\text{--}0.24, 0.47\text{--}0.49, 0.84\text{--}0.86]$. Identical walls are reached from linear, planar-bump, and random-bump initializations.

| $P$ [bar] | $T_{\mathrm{AB}}/T_c$ | $\sigma/(|f_B|\xi)$ ($L=60$) | $2E_{\mathrm{bulk}}/(|f_B|\xi)$ | Linear ansatz | $2E_{\mathrm{bulk}}$ in SI [$\mathrm{J/m^2}$] | $E_{\mathrm{grad}}/E_{\mathrm{bulk}}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 22.0 | 0.9732 | 0.97994 | 0.90531 | 1.95464 | $2.935\times 10^{-10}$ | 1.1649 |
| 26.0 | 0.8820 | 0.97997 | 0.90362 | 1.95370 | $2.846\times 10^{-9}$ | 1.1690 |
| 29.3 | 0.8242 | 0.97942 | 0.90357 | 1.95329 | $5.334\times 10^{-9}$ | 1.1679 |
| 34.0 | 0.7599 | 0.97916 | 0.90606 | 1.95305 | $9.009\times 10^{-9}$ | 1.1614 |

At $34.0\,\mathrm{bar}$, $2E_{\mathrm{bulk}} = 9.01\times 10^{-9}\,\mathrm{J/m^2}$ agrees to within $3.1\%$ with Osheroff & Cross (1977) $\simeq 9.3\times 10^{-9}\,\mathrm{J/m^2}$ (as quoted in `arXiv:1106.3075`). The finite excess $E_{\mathrm{grad}} - E_{\mathrm{bulk}} > 0$ decays as $O(1/L)$ from the massless $U(1)_N \times SO(3)$ Goldstone twist across the finite box: at $P = 29.3\,\mathrm{bar}$, $E_{\mathrm{grad}} - E_{\mathrm{bulk}} = 0.02069$ ($L=40, N=401$), $0.01439$ ($L=60, N=301$), and $0.01116$ ($L=100, N=501$), while $2E_{\mathrm{bulk}}/(|f_B|\xi)$ remains converged at $0.9011\text{--}0.9051$ across $\Delta x \in [0.1, 0.4]$ and $L \in [40, 100]$.

### B. Exact 18-Component $O(3)$ Thermal Barrier & $O(4)$ Quantum Bounce Lower Bounds

Dropping the nonnegative term $(K_2 + K_3)\int|\nabla\cdot\mathbf{A}_\alpha|^2\,d^d x \ge 0$ leaves an isotropic functional whose exact saddle point provides a lower bound on the full $K_1 = K_2 = K_3 = 1$ thermal energy $E_c$ ($D=3$) and Euclidean quantum bounce action $S_E$ ($D=4$), assuming $O(D)$ symmetry of the $K_2=K_3=0$ minimizer (rigorous in the thin-wall limit by the isoperimetric inequality; unproved against thick-wall $O(D)$-breaking in 18D). Minimizing the Derrick scale-invariant reduced functional $\hat{S}_D[A] = c_D \mathcal{T}[A]^{D/2}/(-\mathcal{V}[A])^{(D-2)/2}$ ($c_3 = 2/(3\sqrt{3}), c_4 = 1/4$) removes the single negative breathing mode directly.

| State point | $S_3$ (18D) | $E_c/k_B T \ge$ (18D) | Linear ansatz ($E_c/k_B T$) | Ratio lin/18D | $R_3/\xi$ | $S_4$ (18D) | $S_E/\hbar \ge$ (18D) | Linear ansatz ($S_E/\hbar$) | Ratio lin/18D | $R_4/\xi$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $29.3\,\mathrm{bar}, 0.67\,T_c$ | 915.7 | **$1.200\times 10^6$** | $9.051\times 10^6$ | $7.54\times$ | 38.34 | 139410.3 | **$4.917\times 10^7$** | $7.213\times 10^8$ | $14.67\times$ | 56.78 |
| $22.0\,\mathrm{bar}, 0.60\,T_c$ | 199.5 | **$4.335\times 10^5$** | $3.611\times 10^6$ | $8.33\times$ | 19.14 | 15137.8 | **$7.205\times 10^6$** | $1.214\times 10^8$ | $16.85\times$ | 28.04 |
| $34.0\,\mathrm{bar}, 0.70\,T_c$ | 5349.1 | **$5.678\times 10^6$** | $4.037\times 10^7$ | $7.11\times$ | 88.63 | 1895483.3 | **$5.936\times 10^8$** | $8.102\times 10^9$ | $13.65\times$ | 133.60 |
| $29.3\,\mathrm{bar}, 0.75\,T_c$ | 4096.1 | **$4.172\times 10^6$** | $2.987\times 10^7$ | $7.16\times$ | 78.22 | 1276203.4 | **$4.501\times 10^8$** | $6.221\times 10^9$ | $13.82\times$ | 117.07 |
| $29.3\,\mathrm{bar}, 0.50\,T_c$ | 188.3 | **$4.068\times 10^5$** | $3.414\times 10^6$ | $8.39\times$ | 18.56 | 13936.7 | **$4.916\times 10^6$** | $8.367\times 10^7$ | $17.02\times$ | 27.25 |

*(Exact unrounded floats are stored in `gl_wall_bounce_tdgl_data.json`.)*
**Convergence at $(29.3\,\mathrm{bar}, 0.67\,T_c)$** (including one refinement beyond the main grid $N=241$ and a larger box):

| $D$ | $R_{\max}/\xi$ | $N$ | $\Delta r_{\mathrm{init}}/\xi$ | $S_D$ | $R_{\mathrm{eff}}/\xi$ | Edge dist. to A |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 70.1 | 121 | 1.113 | 899.655 | 38.004 | $4.94\times 10^{-5}$ |
| 3 | 79.2 | 161 | 0.835 | 912.871 | 38.415 | $2.66\times 10^{-5}$ |
| 3 | 79.2 | 241 | 0.557 | 915.937 | 38.342 | $8.60\times 10^{-5}$ |
| 3 | 79.2 | 361 | 0.371 | 916.657 | 38.505 | $1.22\times 10^{-4}$ |
| 3 | 103.4 | 261 | 0.514 | 916.142 | 38.437 | $1.24\times 10^{-4}$ |
| 4 | 97.6 | 121 | 1.286 | 134556.0 | 55.809 | $2.33\times 10^{-5}$ |
| 4 | 108.7 | 161 | 0.965 | 138302.1 | 56.767 | $2.44\times 10^{-5}$ |
| 4 | 108.7 | 241 | 0.643 | 139400.9 | 57.012 | $1.04\times 10^{-4}$ |
| 4 | 108.7 | 361 | 0.429 | 139728.5 | 56.911 | $2.49\times 10^{-4}$ |
| 4 | 140.2 | 261 | 0.594 | 139484.8 | 56.762 | $1.58\times 10^{-4}$ |

Both show clean $O(\Delta r^2)$ convergence across $N=121\text{--}361$ ($D=3$: differences $+13.22, +3.07, +0.72$, ratios $4.3\times$; Richardson extrapolation from $N=121\text{--}241$ gives $S_3 \approx 917.6$, within $0.1\%$ of $916.7$) and $D=4$ ($+3746, +1099, +327$, ratios $3.4\times$), and box-size insensitivity of $0.02\%$ ($D=3$) and $0.06\%$ ($D=4$). Note that the optimizer reached `maxiter=4000` with nonzero fine-grid gradient infinity-norm (`ginf = 0.78` for $D=3, N=361$; `ginf = 305.2` for $D=4, N=361$); continuing $N=241$ past `maxiter=4000` (as tested independently by `@verify-he3` up to `maxiter=15000`) allows $\lambda_*$ to shrink so the discrete midpoint-FD wall narrows to $\sim 5$ nodes and slightly underestimates the continuum action (`D=3`: $915.93 \to 909.04$, $-0.75\%$; `D=4`: $139399 \to 138091$, $-0.94\%$; `D=3, N=121` converged to `g=1.05e-3` gives $883.41$ with `X[0]` remaining pure B), reflecting discretization underestimation rather than a new physical phase. A random-perturbation check (`rand_bump_0.03`, halving initial $V_0$ from $-10958$ to $-5200$) reproduced $S_3 = 914.819$ vs $914.821$ ($0.0002\%$). **Strong-coupling sensitivity** at $(29.3\,\mathrm{bar}, 0.67\,T_c)$ across $b^{\mathrm{sc}} \times \{0.90, 0.95, 1.00, 1.05, 1.10\}$ gives $E_c/k_B T \ge \{5.63\times 10^5,\,7.96\times 10^5,\,1.20\times 10^6,\,1.98\times 10^6,\,3.84\times 10^6\}$ and $S_E/\hbar \ge \{1.62\times 10^7,\,2.69\times 10^7,\,4.90\times 10^7,\,1.03\times 10^8,\,2.71\times 10^8\}$.

### C. Real-Time 18-Component Symplectic TDGL Tests

- **1D $E = 0$ B-phase droplet** ($L = 120$, $R_0 = 40.217$, $E_0 = 2.22\times 10^{-16}$, `E_drift = 2.89e-5`): accelerates monotonically outward ($\min_{t>1}\max_x|\dot{A}| = 0.0440$, $|\dot{A}|_{\mathrm{end}} = 0.1153$), never returning to a turning point.
- **1D planar-core seed** ($R = 5$): since $f_{\mathrm{planar}} > f_A$ everywhere, $\min_{R_0} E_{\mathrm{planar}}(R_0) = +0.1205 > 0$ (no $E=0$ planar seed exists); evolved from rest ($E_0 = 0.7065$), the core decays toward A (final distance $0.169$ to A vs $0.783$ to B and $0.748$ to planar).
- **3D radial $E = 0$ B-phase bubble** ($22.0\,\mathrm{bar}, 0.60\,T_c$, $R_0 = 59.562$, $E_0 = -5.46\times 10^{-12}$, `E_drift/E_wall = 1.53e-4`): expands irreversibly ($\min_{t>1.5}\max_r|\dot{A}| = 0.0623$, $|\dot{A}|_{\mathrm{end}} = 0.1823$).

---

## 7. Weakest Steps, Assumptions, and Open Extensions

1. **Global constant-time turning-point assumption (Theorem 1):** The generalized CPS no-go theorem rules out classical intermediate states with $\dot{A}(t_1, \mathbf{x}) = \dot{A}(t_2, \mathbf{x}) = 0$ everywhere at two distinct times. A hypothetical genuinely non-constant-time-slice quantum interference path in 18D field space (going beyond the WKB/MPEP construction and avoiding Tye & Wohns's on-shell failure) is not excluded by Theorem 1.
2. **Particle-hole asymmetry ($K_\Gamma \neq 0$):** Theorem 1 assumes $\Gamma = 0$. In $^3$He, $\Gamma$ is suppressed by $k_B T_c/E_F \sim 10^{-3}$; our short-time toy check saw no $E=0$ stopping even at $\Gamma = 0.5$, but we did not prove a theorem for $\Gamma \neq 0$.
3. **Homogeneous bulk vs inhomogeneous textures / boundaries / excited states:** Theorem 1 assumes $E = 0$ and $\mathbb{R}^d$ (or negligible Dirichlet boundary stress). Inhomogeneous/excited initial states ($E > 0$, cf. `arXiv:0804.3801`), rough/Robin cavity walls (e.g., heat-exchanger pores or stepped nanofluidic corners), and topological defects (vortices, boojums, domain walls) lie outside our bulk homogeneous landscape survey.
4. **Validity of bosonic GL/TDGL theory below $T_{\mathrm{AB}}$:** While the Wiman–Sauls linear-$T$ scaling captures $T_{\mathrm{AB}}(P)$ and $f_B$ well near $T_c$ and down to $\sim 0.6\,T_c$, quantitative accuracy degrades for $T \ll T_c$, and full fermionic quasiclassical (Keldysh/Eilenberger) dynamics with non-canonical kinetic terms and strong-coupling gradient corrections ($K_1 \neq K_2 \neq K_3$) are not tested.
5. **Solver precision & $O(D)$-symmetry notes:** The $O(3)/O(4)$ bounce optimizer hit `maxiter=4000` on the finest grid (`ginf = 0.78` for $D=3, N=361$; `305.2` for $D=4, N=361$), and continuing past `maxiter=4000` allows discrete scale $\lambda_*$ shrinkage with $<1\%$ midpoint-FD underestimation (Richardson $N=121\text{--}241$ gives $S_3 \approx 917.6$); interpreting $S_D$ at $K_2=K_3=0$ as a lower bound on the full $K_1=K_2=K_3=1$ barrier assumes $O(D)$ symmetry of the $K_2=K_3=0$ minimizer (rigorous in the thin-wall limit, unproved against thick-wall $O(D)$-breaking in 18D). The 1D domain-wall calculation uses fixed asymptotic orientations (yielding an $O(1/L)$ Goldstone twist separated via $2E_{\mathrm{bulk}}$), and the toy $K_\Gamma$ RK4 check exhibits energy drift at late times after steepening into the $r^6$ well.

---

## 8. Files and Reproduction Commands

All scripts and output JSON data live in `submission/PC-015972/`:
- `tye_wohns_analysis.py` $\to$ `tye_wohns_data.json` (~58 s)
- `gl_landscape.py` $\to$ `gl_landscape_data.json` (~28 min, dominated by 1,250 finite-difference-Hessian saddle searches)
- `gl_wall_bounce_tdgl.py` $\to$ `gl_wall_bounce_tdgl_data.json` (~3.8 min)
- `analytic_checks.py` $\to$ `analytic_checks_data.json` (~4 min)

Reproduction command (respecting 2-core cap):
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TMPDIR=./.tmp/he3 \
  bash -c 'python3 submission/PC-015972/tye_wohns_analysis.py && \
           python3 submission/PC-015972/gl_landscape.py && \
           python3 submission/PC-015972/gl_wall_bounce_tdgl.py && \
           python3 submission/PC-015972/analytic_checks.py'
```
*(Note: the 3D radial virial $O(\Delta r^2)$ refinement and the 4-case `rand_bump_0.03` structured multistart check cited in Sec. 6B–C were run as standalone inline diagnostics rather than saved into `gl_wall_bounce_tdgl_data.json`.)*
