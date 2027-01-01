# Thermal-to-Quantum Crossover of Neutron-Vortex Creep in Old Neutron Stars (PC-007188)

## 1. Executive Summary

We formulate and numerically solve the $(1+1)$-dimensional finite-temperature Euclidean bounce (instanton) and static sphaleron problem for a single quantized neutron superfluid vortex line of line tension $\epsilon_v = \rho_s \kappa^2 \Lambda / (4\pi)$ pinned to periodic nuclear-lattice potentials (attractive nuclear pinning `NP`, AB-stacked `BCC_NP`, repulsive interstitial gates `IP`, Woods-Saxon-like `WS_NP`, separable cosine `cos_sep`, and non-separable `cos_2d`) under a uniform Magnus driving force $f_M = \rho_s \kappa r_p \omega$, keeping the exact first-order (Berry-phase / gyroscopic) Magnus dynamics rather than replacing it by an ad hoc inertial mass.

**Main findings (exact scope stated in Section 8):**

1. **Resolution of the $2\times 10^6\text{ K}$ vs. $\text{few}\times 10^8\text{ K}$ discrepancy.** Across the realistic Negele–Vautherin inner-crust zones of Seveso et al. (2016, `arXiv:1408.4298`, Table 1) and the TDDFT benchmarks of Wlazlowski et al. (2016) as quoted in Link & Levin (2022, `arXiv:2208.11494`), the dimensionless pinning-to-tension (flexibility) ratio $\gamma \equiv |E_p| b_z / (\epsilon_v \xi_p^2)$ spans nearly seven decades ($5.6\times 10^{-6}$ to $59.5$), passing directly through the intermediate crossover $\gamma \sim 1$. Using the exact second-order bifurcation temperature $T_0 = \hbar\omega_b / (2\pi k_B)$ (where $\omega_b$ is the imaginary Kelvin-mode frequency of the critical bulge sphaleron) and the finite-$T$ bounce crossing $T_c$ (where $S_B(T_c) = S_{\rm th}(T_c)$):
   - **Tension-dominated / weak-pinning scaling ($\gamma \ll 1$, verified for $\gamma \in [0.003, 3]$):** The barrier-top frequency obeys $\omega_b \simeq c_{\rm geom}(\eta_f)\,|E_p|/(\pi\hbar n_s b_z \xi_p^2)$ ($c_{\rm geom} = 0.5050$ for uniform-$z$ Gaussian `NP`, $b_\perp/\xi_p = 4$, $\eta_f = 0.50$). Both the line tension $\epsilon_v$ and the logarithmic factor $\Lambda$ **cancel identically** (verified numerically for `NV-Z3-b3`, $\Lambda = 2\text{–}10$: $T_0(0.5) = 3.57\times 10^6\text{ K}$ constant to all reported digits), while $T_0 \propto n_s^{-1}$ (strong entrainment $n_s/n_{\rm free} = 0.25$ raises $T_0$ by $4\times$). For polarized ($\beta=3$) zones `NV-Z2-b3`, `NV-Z3-b3`, `NV-Z4-b3`, and unpolarized `NV-Z4-b1`, $T_0(0.5) = 1.30\times 10^6$, $3.57\times 10^6$, $2.01\times 10^5$, and $6.67\times 10^6\text{ K}$, respectively—matching Larson & Link (1999, `arXiv:astro-ph/9810441`) weak-pinning $T_q^{\rm weak}$ within a factor of $1.1\text{–}1.8$ (for isolated sites), and **684–23,500$\times$ lower** than the strong-pinning standing-Kelvin-wave estimate $T_q^{\rm F23} = \frac{\hbar}{2 k_B}\frac{\pi \kappa \Lambda}{4 R_{\rm WS}^2}$ used by Fujiwara et al. (2023, `arXiv:2308.16066`) and Nam & Sekizawa (2025, `arXiv:2511.13263`) (note that with our lattice-cell convention $b_z = 2 R_{\rm WS}$, $T_q^{\rm F23} = 4 T_K$).
   - **Pinning-dominated / strong-pinning scaling ($\gamma \gg 1$, verified for $\gamma \in [10, 100]$, $\sigma_z/b_z \in [0.08, 0.25]$):** The unstable barrier-top mode does **not** saturate at the pinned standing Kelvin wave $\pi^2 \Omega_K = \pi \kappa \Lambda/(4 b_z^2)$. Instead it localizes axially onto a single nucleus of width $\sigma_z$, giving $\omega_b \simeq c_{\rm loc}\,|E_p|/(\pi\hbar n_s \sigma_z \xi_p^2)$ with $c_{\rm loc} \approx 0.145\text{–}0.182$ at $\gamma = 100$ (so $\omega_b \sigma_z / (\gamma b_z)$ collapses across $\sigma_z/b_z = 0.08\text{–}0.25$). This yields $T_0(0.5) = 7.60\times 10^8\text{ K}$ for `NV-Z1-b1` ($\gamma = 59.5$, $-16\%$ to $6.4\times 10^8\text{ K}$ with core inertial mass $m_v = \pi\rho_s\xi^2$).
   - **Intermediate inner-crust regime ($\gamma \sim 1\text{–}8$):** Unpolarized `NV-Z3-b1` ($\gamma = 1.94$) gives $T_0(0.5) = 6.13\times 10^6\text{ K}$ ($T_c(0.5) = 1.02\times 10^7\text{ K}$, first-order) and self-consistent steady-state crossover $T_c^{\rm eq} = 8.84\times 10^6\text{ K}$ at $\eta_* = 0.9956$ (so `NV-Z3-b1` is **thermal** at $10^7\text{ K}$ and quantum below $8.8\times 10^6\text{ K}$). Repulsive TDDFT benchmarks give $T_0(0.5) = 4.84\times 10^7\text{ K}$ ($T_c(0.5) = 6.43\times 10^7\text{ K}$, first-order; $T_c^{\rm eq} = 6.52\times 10^7\text{ K}$ at $\eta_* = 0.9431$) for `DFT-0.02` ($\gamma = 7.68$) and $T_0(0.5) = 5.45\times 10^7\text{ K}$ ($T_c^{\rm eq} = 2.93\times 10^7\text{ K}$ at $\eta_* = 0.9799$) for `DFT-0.04` ($\gamma = 2.82$). Thus old neutron stars ($T \sim 10^6\text{–}10^8\text{ K}$) **do not sit uniformly in the quantum regime**: the $\beta=3$ polarized crust is predominantly **thermal** ($T_c^{\rm eq} = 3.44\times 10^5\text{ K}$ in `NV-Z2-b3` and $1.12\times 10^6\text{ K}$ in `NV-Z3-b3`), `NV-Z3-b1` crosses over just below $10^7\text{ K}$, TDDFT `DFT-0.04`/`DFT-0.02` transition at $2.9\text{–}6.5\times 10^7\text{ K}$, and `NV-Z1-b1` is deep quantum below $\sim 3\times 10^8\text{ K}$.

2. **First-order vs. second-order thermal-to-quantum crossover.** Using pseudo-arclength continuation of the periodic Euclidean bounce from the exact sphaleron bifurcation, we map a tricritical boundary separating smooth second-order crossovers ($T_c = T_0$, index-1 bounce) from **first-order crossovers** ($T_c > T_0$ or non-local turnaround $T_{\max} > T_0$, discontinuous jump in bounce energy $\Delta E_{\rm jump}/\Delta E_{\rm sp}$):
   - For the fiducial Gaussian `NP` lattice ($b_\perp/\xi_p = 4.0$, $\gamma = 0.1\text{–}3.0$), the crossover is **first-order** for $\eta_f \lesssim 0.82$ (e.g., $T_c/T_0 = 1.0390$, $T_{\max}/T_0 = 1.0532$, $\Delta E_{\rm jump}/\Delta E_{\rm sp} = 0.69$ at $\gamma = 1.0, \eta_f = 0.50$) and **second-order** for $\eta_f \gtrsim 0.82$ (cubic saddle-node limit). At $\gamma = 10, 30$ the first-order window narrows around $\eta_f \approx 0.50\text{–}0.65$.
   - The first-order strength depends strongly on **barrier flatness / geometry**: at $\gamma = 1.0, \eta_f = 0.50$, widening the well separation $b_\perp/\xi_p = 3 \to 4 \to 6$ drives the crossover from second-order ($T_c/T_0 = 1.000$) to first-order ($1.0395$, $1.6425$ at $M=28$; upper branch turning point $T_{\max}/T_0 = 1.9760$ verified at $M=52$), while a flat-bottom steep-wall Woods-Saxon potential (`WS_NP`, $b_\perp/\xi_p = 4$) gives $T_c/T_0 = 1.6041$, $T_{\max}/T_0 = 1.8593$, $\Delta E_{\rm jump}/\Delta E_{\rm sp} = 0.946$ ($M=56$, converging within $0.09\%$ of $M=40$). Non-separable `cos_2d` bends into a first-order upper branch ($T_{\max}/T_0 = 1.0085$), whereas separable `cos_sep` is second-order. Repulsive `IP` gates transition from first-order ($c_{\rm gap} = 1.2$, $T_c/T_0 = 1.0062$) to second-order ($c_{\rm gap} = 1.5, 2.0$), while `DFT-0.02` ($b_\perp/\xi_p = 13.5$, $c_{\rm gap}=1.5$) is first-order at $\eta_f = 0.30$ ($T_c/T_0 = 0.9414$, $T_{\max}/T_0 = 1.0006$, non-local turnaround) and $\eta_f = 0.50$ ($T_c/T_0 = 1.3275$, $T_{\max}/T_0 = 1.4527$), and second-order for $\eta_f \ge 0.70$.
   - **Morse index verification:** An exact real-symmetric Schur-complement audit on an odd-$N_t$ Fourier grid (no Nyquist mode; compact audit grid $L/2=4, N_z=24, M=14$) verifies `n_neg = 1` everywhere on the second-order branch (`NP`, $\gamma=1, \eta_f=0.90$) and the exact **index-2 $\to$ index-1 flip** across the turning point $T_{\max}/T_0 = 1.0953$ on the first-order branch (`NP`, $\gamma=1, \eta_f=0.50$; converged infinite-string value $T_{\max}/T_0 = 1.0532$ at $L/2 = 7\text{–}10$).
   - **Steady-state implication:** Because $\Lambda_Q = \pi n_s b_z \xi_p^2 \sim 49\text{–}911$ is large in Zones 2–4, steady-state creep at $C_{\rm ss} = \ln(4 v_0 t_{\rm age}/r_p) \simeq 30$ pushes $\eta_{\rm eq}(T)$ into $0.92\text{–}0.999$, where the crossover is **second-order** ($T_c^{\rm eq} = T_0^{\rm eq}$) and the flexible vortex string follows the $(1+1)$D asymptotic scalings $\Delta E_{\rm sp} \propto (1-\eta)^{5/4}$, $T_0 \propto (1-\eta)^{1/4}$, and $S_B(0)/\hbar \propto (1-\eta)^1$; first-order jumps appear mainly at lower lags ($\eta_f \sim 0.3\text{–}0.7$, e.g., immediately after a large glitch step or in low-$\Lambda_Q$ regions).

3. **Impact on post-glitch spin-relaxation time $\tau_{\rm relax}(\omega, T)$.** Propagating $v_{\rm cr}(\omega, T)$ directly at every equilibrium lag (verifying $S_{\rm eff}(\eta_{\rm eq}, T)/\hbar = C_{\rm ss}$ with centered local derivatives and no high-lag power-law extrapolation) into the two-component nonlinear-creep relaxation time $\tau_{\rm relax} = |\dot{\Omega}_0|^{-1} (-\partial \ln v_{\rm cr}/\partial \omega)^{-1}$ for an old isolated NS ($t_{\rm age} = 10^6\text{ yr}$, $|\dot{\Omega}_0| = 1.58\times 10^{-13}\text{ rad s}^{-2}$, $C_{\rm ss}=30$) and a Vela-like pulsar ($|\dot{\Omega}_0| = 10^{-10}\text{ rad s}^{-2}$, $C_{\rm ss}=25$):
   - In **`NV-Z2-b3`** ($T_c^{\rm eq} = 3.44\times 10^5\text{ K}$), creep is **thermal** for all $T \ge 5\times 10^5\text{ K}$: our $\tau_{\rm relax}$ equals Alpar-style thermal-only ($\tau_{\rm th}/\tau_{\rm ex} = 1.00$), while the `F23` formula gives $S_{\rm F23}(0.30) < 30$ (clamped to the grid floor $\eta_{\rm F23} = 0.30$, i.e., physically driving into the small-lag/linear regime $\eta_{\rm F23} < 0.30$), yielding grid-floor-clamped ratios $\tau_{\rm F23}/\tau_{\rm ex} = 254\times$ at $10^6\text{ K}$, $40.2\times$ at $10^7\text{ K}$, and $6.62\times$ at $10^8\text{ K}$.
   - In **`NV-Z3-b3`** ($T_c^{\rm eq} = 1.12\times 10^6\text{ K}$, genuine interior root $\eta_{\rm F23} = 0.5130$), creep is **thermal** for $T \ge 2\times 10^6\text{ K}$ and just inside the quantum regime at $10^6\text{ K}$ ($\eta_{\rm ex} = 0.99894$, $\tau_{\rm th}/\tau_{\rm ex} = 0.88$, rising to $0.48$ at $5\times 10^5\text{ K}$); `F23` overestimates $\tau_{\rm relax}$ by **$377\times$ at $10^6\text{ K}$** ($414\times$ against the original coarse-chord $\tau_{\rm F23}$) and **$68.1\times$ at $10^7\text{ K}$**, while Larson–Link `coth` with exact $\omega_0$ overestimates by $7.70\times$ at $10^6\text{ K}$.
   - In **`NV-Z3-b1`** ($T_c^{\rm eq} = 8.84\times 10^6\text{ K}$, genuine interior root $\eta_{\rm F23} = 0.6709$), creep is **thermal at $10^7\text{ K}$** ($\eta_{\rm ex} = \eta_{\rm th} = 0.99511$, $T_0^{\rm eq} = 9.03\times 10^6\text{ K}$, $\tau_{\rm th}/\tau_{\rm ex} = 1.00$, $\tau_{\rm F23}/\tau_{\rm ex} = 55.1\times$) and **quantum at $T \le 5\times 10^6\text{ K}$**: at $10^6\text{ K}$ ($\eta_{\rm ex} = 0.99608$), thermal-only underestimates $\tau_{\rm relax}$ by **$6.1\times$ ($\tau_{\rm th}/\tau_{\rm ex} = 0.16$)**, `F23` overestimates by **$56.3\times$** ($46.8\times$ against the original coarse-chord $\tau_{\rm F23}$), and `coth` with exact $\omega_0$ overestimates by **$6.49\times$**.
   - In **`DFT-0.04`** ($T_c^{\rm eq} = 2.93\times 10^7\text{ K}$) and **`DFT-0.02`** ($T_c^{\rm eq} = 6.52\times 10^7\text{ K}$), old NSs ($T \le 2\times 10^7\text{ K}$ for `DFT-0.04`, $T \le 5\times 10^7\text{ K}$ for `DFT-0.02`) sit in the genuine bounce-plateau quantum regime; thermal-only underestimates $\tau_{\rm relax}$ by **$16.3\times$ ($\tau_{\rm th}/\tau_{\rm ex} = 0.061$) at $10^6\text{ K}$ and $2.58\times$ ($0.39$) at $10^7\text{ K}$** in `DFT-0.04`, and by **$31.3\times$ ($0.032$) at $10^6\text{ K}$ and $4.91\times$ ($0.204$) at $10^7\text{ K}$** in `DFT-0.02`, while grid-floor-clamped `F23` ($\eta_{\rm F23}=0.30$) gives $\tau_{\rm F23}/\tau_{\rm ex} = 33.0\times$ (`DFT-0.04`) and $9.20\times$ (`DFT-0.02`) at $10^6\text{–}10^7\text{ K}$.

---

## 2. Literature Triage & Comparison to Opened Sources

Only papers directly opened during this work are quoted below. (Note: `ApJ 403, 285 (1993)` by Link, Epstein & Baym and `ApJ 409, 345 (1993)` by Alpar, Chau, Cheng & Pines were not directly opened behind publisher paywalls; their formulas are referenced strictly as reproduced in the opened arXiv sources below.)

| Opened source | What it states | Relation to this calculation |
|---|---|---|
| Link & Sedrakian (2026), `arXiv:2609.01022` | Reviews vortex EOM (Eq. `eom`), Kelvin dispersion $\omega_k = \epsilon_v k^2/(\rho_s\kappa)$, and quotes $T_{\rm eff} = (\hbar\omega_k / 2 k_B)\coth(\hbar\omega_k / 2 k_B T)$ with $\hbar\omega_k \lessapprox 1\text{ keV}$. Explicitly lists *"Quantum versus thermal creep"* as an **open question**: *"A systematic treatment of the crossover between thermal and quantum creep regimes, and its dependence on vortex tension, pinning geometry, and local temperature, is still lacking and could substantially affect predicted post-glitch relaxation timescales."* | Directly motivates our exact $(1+1)$D finite-$T$ Magnus bounce calculation and $\tau_{\rm relax}$ propagation. |
| Fujiwara, Hamaguchi, Nagata & Ramirez-Quezada (2023/2024), `arXiv:2308.16066` | Uses $\omega_0 \simeq \pi\kappa\Lambda / (4 R_{\rm WS}^2) \simeq 1.2\times 10^{20}\text{ s}^{-1}(R_{\rm WS}/50\text{ fm})^{-2}(\Lambda/2)$ and $T_q = \hbar\omega_0/(2 k_B) \simeq 3.8\times 10^8\text{ K}(\omega_0/10^{20}\text{ s}^{-1})$, stating vortex tension is negligible compared to pinning, and concludes old NSs ($T \lesssim 10^8\text{ K}$) are in quantum creep. | Note that $\pi\kappa\Lambda/(4 R_{\rm WS}^2) = \epsilon_v(\pi/R_{\rm WS})^2/(\rho_s\kappa)$ is the *free standing Kelvin wave* at $k = \pi/R_{\rm WS}$ (the $\gamma\to\infty, \sigma_z\to 0$ limit of the *pinned minimum* $\omega_0$, with $b_z = R_{\rm WS}$). It misses (i) the factor $\pi$ between $\hbar\omega_0/(2 k_B)$ and exact $T_0 = \hbar\omega_b/(2\pi k_B)$, (ii) the suppression $\propto \gamma$ for $\gamma \lesssim 2$, (iii) single-nucleus axial localization $\propto \sigma_z^{-1}$ for $\gamma \gg 1$, (iv) lag softening near $\omega_c$, and (v) first-order crossovers. |
| Nam & Sekizawa (2025), `arXiv:2511.13263` | Adopts the same $\omega_0$, $T_{\rm eff}$, and $T_Q \simeq 3.8\times 10^8\text{ K}$ expression from `2308.16066` to define a quantum-creep coverage fraction $f_Q(t)$ in $2.0\,M_\odot$ DUrca cooling simulations. | Same limitations on $T_Q$ as `2308.16066`; our zone table directly quantifies the shift in $T_c$ across $\rho = 1.5\times 10^{12}\text{–}1.3\times 10^{14}\text{ g cm}^{-3}$. |
| Larson & Link (1999), `arXiv:astro-ph/9810441` | Quotes both limits of Link, Epstein & Baym (1993): weak pinning $T_q \simeq 0.2(\Lambda/3)(l/50\text{ fm})^{-2}\text{ keV}$ ($\approx 2.3\times 10^6\text{ K}$) and strong pinning $T_q \simeq 60(\Lambda/3)(l/50\text{ fm})^{-2}\text{ keV}$ ($\approx 7.0\times 10^8\text{ K}$), steady-state condition $A(\omega_0)/T_{\rm eff} = \ln(4 v_0 t_{\rm age}/r_p) \simeq 30$, and $A(\omega) \to \beta/\omega$ (weak) or $U_0(1-\omega/\omega_c)^{3/2}$ (strong). | Our calculation continuously bridges both limits via $\gamma$, identifies the exact parameter canceling $\Lambda$ at $\gamma \ll 1$, and replaces the heuristic `coth` interpolation by the exact finite-$T$ bounce and Langer–Affleck rate. |
| Seveso, Pizzochero, Grill & Haskell (2016), `arXiv:1408.4298` | Table 1 (`tab:negele`): 5 Negele–Vautherin inner-crust zones ($\rho, R_{\rm WS}, R_N, \xi, E_p$) for unpolarized ($\beta=1$) and polarized ($\beta=3$) pairing gaps. | Supplies all realistic inner-crust parameters for `NV-Z1` through `NV-Z5`. |
| Link & Levin (2022), `arXiv:2208.11494` | Quotes Wlazlowski et al. (2016) 3D DFT result: repulsive vortex–nucleus interaction for $n_b = 0.02\text{–}0.04\text{ fm}^{-3}$ ($3\text{–}7\times 10^{13}\text{ g cm}^{-3}$), force $\sim 1\text{ MeV fm}^{-1}$ over range $\sim 4\text{ fm}$ ($E_p \sim +4\text{ MeV}$). | Supplies `DFT-0.02` and `DFT-0.04` benchmarks. |
| Kim & Shin (1998), `arXiv:cond-mat/9809284` | Path-integral 0D point-vortex tunneling with simultaneous Hall (Magnus) and Caldeira–Leggett Ohmic dissipative terms in a cubic potential for layered high-$T_c$ superconductors. | Confirms the exact complexified Berry-phase Euclidean action structure; we extend from a 0D point vortex in a cubic potential to a $(1+1)$D flexible vortex string in periodic non-separable nuclear lattices, including first-order crossovers, exact Morse audits, inner-crust mapping, and post-glitch relaxation. |

---

## 3. Exact First-Principles Formulation

### 3.1 Real-Time Magnus/Kelvin Dynamics and Euclidean Action

In the crust-corotating frame, the dissipationless equation of motion for a small-amplitude transverse displacement $\mathbf{u}(z,t) = (u_x(z,t), u_y(z,t))$ of a quantized vortex with circulation $\boldsymbol{\kappa} = \kappa\hat{\mathbf{z}}$ ($\kappa = h/(2 m_n) = \pi\hbar/m_n$) driven by an external superfluid flow $\mathbf{v}_s = v_s\hat{\mathbf{y}}$ (`2609.01022`, Eq. `eom`, with $\eta = 0$) is
$$\epsilon_v \partial_z^2 \mathbf{u} + \rho_s \boldsymbol{\kappa} \times (\partial_t \mathbf{u} - \mathbf{v}_s) - \nabla_\perp V(\mathbf{u}, z) = 0.$$
The outward Magnus force per unit length is $\mathbf{f}_M = -\rho_s\boldsymbol{\kappa}\times\mathbf{v}_s = +\rho_s \kappa v_s \hat{\mathbf{x}} = \rho_s \kappa r_p \omega \hat{\mathbf{x}} \equiv f_M \hat{\mathbf{x}}$. Defining the tilted potential $\mathcal{V}(\mathbf{u}, z) = V(\mathbf{u}, z) - f_M u_x$, this Euler–Lagrange equation follows from the first-order (Berry-phase) real-time Lagrangian
$$L[\mathbf{u}] = \int dz \left[\rho_s\kappa\, u_y \partial_t u_x - \frac{\epsilon_v}{2}\bigl((\partial_z u_x)^2 + (\partial_z u_y)^2\bigr) - \mathcal{V}(u_x, u_y, z)\right].$$
Thus $p_x = \rho_s\kappa u_y$ is the canonical momentum conjugate to $u_x$: $u_x$ and $u_y$ are canonically conjugate guiding-center coordinates obeying $[u_x(z), u_y(z')] = \frac{i\hbar}{\rho_s\kappa}\delta(z - z')$, and the Hamiltonian contains no inertial mass term in the clean hydrodynamic limit (we test finite vortex core mass $m_v$ and Ohmic drag $\eta$ explicitly in Sections 3.5 and 6.4).

Wick-rotating $t = -i\tau$ with $\tau \in [-\hbar\beta/2, \hbar\beta/2]$ ($\beta = 1/(k_B T)$) and periodic boundary conditions $\mathbf{u}(z, \tau+\hbar\beta) = \mathbf{u}(z, \tau)$ gives $i S = -S_E$ with
$$S_E[u_x, u_y] = \int_{-\hbar\beta/2}^{\hbar\beta/2} d\tau \int_{-L/2}^{L/2} dz \left[-i\rho_s\kappa\, u_y \partial_\tau u_x + \frac{\epsilon_v}{2}\bigl((\partial_z u_x)^2 + (\partial_z u_y)^2\bigr) + \mathcal{V}(u_x, u_y, z)\right].$$
Because the Berry term is purely imaginary, the nontrivial saddle-point (bounce) trajectory lies in the complexified plane $u_y(z,\tau) = i \tilde{u}_y(z,\tau)$ with real $(u_x, \tilde{u}_y)$ (for reflection-symmetric potentials $V(u_x, -u_y, z) = V(u_x, u_y, z)$, the continued potential $V(u_x, i\tilde{u}_y, z)$ is strictly real).

### 3.2 Exact Dimensionless Groups

Scaling $z = b_z \tilde{z}$, $u_x = \xi_p x$, $u_y = i\xi_p y$, and $\tau = \tilde{\tau}/\Omega_K$, we define the tension energy scale $E_*$, Kelvin frequency scale $\Omega_K$, flexibility ratio $\gamma$, dimensionless inverse Planck constant $\Lambda_Q$, and lag force $\tilde{f}$:
$$E_* \equiv \frac{\epsilon_v \xi_p^2}{b_z}, \qquad \Omega_K \equiv \frac{\epsilon_v}{\rho_s \kappa b_z^2} = \frac{\hbar\Lambda}{4 m_n b_z^2}, \qquad \gamma \equiv \frac{|E_p|}{E_*} = \frac{|E_p| b_z}{\epsilon_v \xi_p^2},$$
$$\Lambda_Q \equiv \frac{E_*}{\hbar\Omega_K} = \frac{\rho_s\kappa b_z \xi_p^2}{\hbar} = \pi n_s b_z \xi_p^2, \qquad \tilde{f} \equiv \frac{f_M b_z}{\epsilon_v \xi_p} = \gamma \frac{f_M}{|E_p|/(b_z \xi_p)}, \qquad \tilde{\beta} \equiv \frac{\hbar\Omega_K}{k_B T} = \frac{1}{\tilde{T}}.$$
Using $\epsilon_v = \rho_s\kappa^2\Lambda/(4\pi) = (\pi/2) n_s \Lambda (\hbar^2 / 2 m_n)$ and $\rho_s\kappa = \pi\hbar n_s$, the total Euclidean action is $S_E / \hbar = \Lambda_Q \tilde{S}_E[x, y]$, where
$$\tilde{S}_E[x, y] = \int_{-\tilde{\beta}/2}^{\tilde{\beta}/2} d\tilde{\tau} \int_{-L/(2 b_z)}^{L/(2 b_z)} d\tilde{z} \left[ y\,\partial_{\tilde{\tau}} x + \frac{1}{2}\bigl((\partial_{\tilde{z}} x)^2 - (\partial_{\tilde{z}} y)^2\bigr) + \tilde{V}(x, iy, \tilde{z}) - \tilde{f} x \right],$$
with $\tilde{V}(x, iy, \tilde{z}) = \gamma\,\tilde{v}_\perp(x, iy)\,\tilde{g}(\tilde{z})$ and period-1 normalized axial nuclear profile $\int_{-1/2}^{1/2}\tilde{g}(\tilde{z})\,d\tilde{z} = 1$ (a periodized Gaussian of width $\sigma_z/b_z$, or $\tilde{g} \equiv 1$ in the uniform-$z$ continuum limit). The Euler–Lagrange equations are
$$\partial_{\tilde{\tau}} y + \partial_{\tilde{z}}^2 x - \partial_x \tilde{V}(x, iy, \tilde{z}) + \tilde{f} = 0, \qquad \partial_{\tilde{\tau}} x + \partial_{\tilde{z}}^2 y + \partial_y \tilde{V}(x, iy, \tilde{z}) = 0.$$
Notice that the Hamiltonian $\tilde{H}[x, iy] = \int d\tilde{z}\bigl[\frac{1}{2}((\partial_{\tilde{z}} x)^2 - (\partial_{\tilde{z}} y)^2) + \tilde{V}(x, iy, \tilde{z}) - \tilde{f} x\bigr]$ is **exactly conserved** along every Euclidean solution ($d\tilde{H}/d\tilde{\tau} = 0$), providing a stringent diagnostic `H_spread / dE_sp`. We define the dimensionless lag ratio $\eta_f \equiv \tilde{f}/\tilde{f}_c = \omega/\omega_c \in (0, 1)$, where $\tilde{f}_c$ is the critical unpinning force at which the pinned minimum loses linear stability.

The subtracted bounce action is $\tilde{S}_B(\tilde{T}) = \tilde{S}_E[x_B, y_B] - \tilde{\beta}\tilde{H}_{\rm min} = \tilde{W} + \tilde{\beta}(\tilde{E} - \tilde{H}_{\rm min})$, where $\tilde{W} = \int d\tilde{\tau} d\tilde{z}\, y_B \partial_{\tilde{\tau}} x_B$, and the static sphaleron (thermal) action is $\tilde{S}_{\rm th}(\tilde{T}) = \tilde{\beta}\Delta\tilde{E}_{\rm sp} = \tilde{\beta}(\tilde{H}_{\rm sp} - \tilde{H}_{\rm min})$. Along the bounce family, $d\tilde{S}_B/d\tilde{\beta} = \tilde{E}(\tilde{T}) - \tilde{H}_{\rm min}$.

### 3.3 Exact Bifurcation Temperature $T_0$ and Langer–Affleck Rate Above $T_0$

Expanding around a static equilibrium $(x_0(\tilde{z}), 0)$ in Matsubara frequencies $\nu_n = 2\pi n / \tilde{\beta}$ yields the $n$-th block of the quadratic operator (in real-contour variables $(\delta x, \delta u_y)$ where $\tilde{V}_{x,y}(x_0, 0) \equiv 0$ by reflection symmetry):
$$\mathcal{M}_n = \begin{pmatrix} \hat{A}_x & -\nu_n \\ +\nu_n & \hat{A}_y \end{pmatrix}, \qquad \hat{A}_x = -\partial_{\tilde{z}}^2 + \partial_x^2 \tilde{V}(x_0, 0, \tilde{z}), \qquad \hat{A}_y = -\partial_{\tilde{z}}^2 + \partial_{u_y}^2 \tilde{V}(x_0, 0, \tilde{z}).$$
Whenever $\hat{A}_y > 0$ (strictly positive definite at all saddles studied below), the determinant factors identically as
$$\det \mathcal{M}_n = \det(\hat{A}_y)\,\det\!\bigl(\hat{A}_x + \nu_n^2 \hat{A}_y^{-1}\bigr) = \det\!\bigl(\hat{A}_y^{1/2}\hat{A}_x\hat{A}_y^{1/2} + \nu_n^2 I\bigr) = \prod_j (\mu_j + \nu_n^2).$$
At the pinned minimum all $\mu_{0,j} = \omega_{0,j}^2 > 0$. At the index-1 bulge sphaleron there is exactly one negative eigenvalue $\mu_{s,0} = -\omega_b^2 < 0$ and all remaining $\mu_{s,j} = \omega_{s,j}^2 > 0$ ($j \ge 1$). The $n = \pm 1$ bounce mode vanishes precisely when $\nu_1 = 2\pi/\tilde{\beta} = \omega_b$, giving the **exact second-order bifurcation temperature**
$$\tilde{T}_0 = \frac{\omega_b}{2\pi} \iff T_0 = \frac{\hbar \omega_b \Omega_K}{2\pi k_B}.$$
Notice the reference strong-pinning standing-Kelvin-wave temperature $T_K \equiv \frac{\hbar}{2 k_B}(\pi^2 \Omega_K) = \frac{\pi\hbar\kappa\Lambda}{8 k_B b_z^2}$ obeys $T_0 / T_K = \omega_b / \pi^3$ (a harmonic well with $\omega_0 = \omega_b$ has $T_q = \hbar\omega_0/(2 k_B) = \pi T_0$). Above $T_0$, the Matsubara products telescope exactly into the Langer–Affleck rate:
$$\frac{\Gamma_{\rm sp}(T)}{\Omega_K} = \frac{\omega_b}{2\pi}\,\frac{\prod_j \sinh(\tilde{\beta}\omega_{0,j}/2)}{\sin(\tilde{\beta}\omega_b/2)\prod_{j\ge 1}\sinh(\tilde{\beta}\omega_{s,j}/2)}\,e^{-\Lambda_Q \tilde{\beta}\Delta\tilde{E}_{\rm sp}}.$$
As a check, for $\tilde{\beta}\omega \ll 1$ this reduces to classical transition-state theory $\frac{1}{2\pi}\frac{\prod_j\omega_{0,j}}{\prod_{j\ge 1}\omega_{s,j}} e^{-\beta\Delta E_{\rm sp}}$. Because $\omega_{0,j} - \omega_{s,j} \to \text{const}$ at large $j$ for a first-order (Schrödinger) field, the bare exponent $\frac{\tilde{\beta}}{2}\sum_j(\omega_{0,j}-\omega_{s,j})$ equals the Kelvin zero-point Debye–Waller shift of the pinning potential $\frac{1}{2}\langle\delta\mathbf{u}_{\rm ZP}^2\rangle\int dz(\Delta V_{xx}+\Delta V_{yy})$ (cutoff at $k_{\max}\sim\pi/\xi$). We report both the normal-ordered dynamic prefactor shift (dividing out $e^{\frac{\tilde{\beta}}{2}\sum_j(\omega_{0,j}-\omega_{s,j})}$) and the raw unrenormalized shift in Section 6.5.

### 3.4 Pinning Potential Models

All potentials are evaluated with exact analytic continuation $u_y = i\xi_p y$:
- **`NP` (attractive Gaussian row):** $\tilde{v}_\perp = -\sum_m \exp\bigl[-((x - m b_\perp)^2 - y^2)/2\bigr]$ (optional transverse rows `y_rows`).
- **`BCC_NP` (AB-stacked BCC lattice rotated $45^\circ$ around $[001]$):** exact $y'=0$ reflection-symmetric hop between sublattice A at $(m\sqrt{2} b_\perp, 0, p)$ and sublattice B at $((m+\frac{1}{2})\sqrt{2} b_\perp, 0, p+\frac{1}{2})$, hop distance $b_{\rm hop} = b_\perp/\sqrt{2} = \sqrt{2} R_{\rm WS}$.
- **`IP` (repulsive Gaussian gate):** pairs of repulsive nuclei of strength $+|E_p|$ at $((m+\frac{1}{2})b_\perp, \pm c_{\rm gap})$ (fiducial $c_{\rm gap} = 1.5\xi_p$; sensitivity checked at $1.2, 2.0\xi_p$). The vortex sits at the interstitial minimum $(0,0)$ and squeezes through the gate at $(b_\perp/2, 0)$, where $V_{yy} \propto (c_{\rm gap}^2 - 1)e^{-c_{\rm gap}^2/2} > 0$ strictly for $c_{\rm gap} > 1$.
- **`WS_NP` (Woods-Saxon-like flat-bottom steep-wall row):** $\tilde{v}_\perp = -(1 + e^{-R^2/w^2})\sum_m \bigl[1 + \exp((dx_m^2 - y^2 - R^2)/w^2)\bigr]^{-1}$ with $R^2 = 1.0, w^2 = 0.6$.
- **`cos_sep` / `cos_2d` (smooth overlapping periodic lattices, used for $b_\perp/\xi_p < 2$):** $\tilde{v}_\perp = k^{-2}[(1 - \cos kx) + (1 - \cosh ky)]$ (`cos_sep`) and $(1.5 k^2)^{-1}[2.5 - \cos kx - \cosh ky - 0.5\cos kx\cosh ky]$ (`cos_2d`), both normalized to curvature $+1$ at $(0,0)$.
- **`cubic` (0D benchmark):** $\tilde{V} = \frac{1}{2}(x^2 - y^2) - \frac{1}{3} x^3$.

### 3.5 Inertial Mass and Ohmic Drag Extensions

Adding a vortex inertial mass $m_v$ ($\mu_m \equiv m_v \Omega_K / (\rho_s\kappa)$; for a core mass $m_v = \pi\rho_s\xi^2$, $\mu_m = \frac{\Lambda}{4}(\xi/b_z)^2$) and a Caldeira–Leggett Ohmic drag $\eta$ ($\alpha_d \equiv \eta / (\rho_s\kappa)$) modifies the $n=1$ Matsubara block to
$$\mathcal{M}_1(\nu_1) = \begin{pmatrix} \hat{A}_x + \alpha_d \nu_1 + \mu_m \nu_1^2 & -\nu_1 \\ +\nu_1 & \hat{A}_y + \alpha_d \nu_1 + \mu_m \nu_1^2 \end{pmatrix}.$$
The exact shifted bifurcation frequency $\nu_1$ satisfies the lowest eigenvalue of the Schur complement $\hat{A}_x + (\alpha_d\nu_1 + \mu_m\nu_1^2) I + \nu_1^2\bigl[\hat{A}_y + (\alpha_d\nu_1 + \mu_m\nu_1^2) I\bigr]^{-1}$ crossing zero.

---

## 4. Numerical Method

1. **Spatial discretization:** Even symmetry at $\tilde{z} = 0$ on a cell-centered uniform grid $\tilde{z}_i = (i + \frac{1}{2})\Delta z$ on $[0, L/2]$ with Neumann BC at $\tilde{z} = L/2$ (second-order finite-difference Laplacian $D_2$, exact discrete integration by parts for $\int (\partial_z x)^2 dz$). Static minima and index-1 sphalerons are solved by damped Newton–Raphson to $\|r\| < 10^{-10}$, verifying exactly one negative eigenvalue of $\hat{A}_x$ and strictly positive $\hat{A}_y$. Domain size is scaled with the exact bulge width near $\omega_c$, $L/2 \approx 6.0 / [\sqrt{\gamma}(1 - \eta_f)^{1/4}]$ (minimum $4\text{–}5$), and we record `xsp_end_diff = |x_sp(L/2) - x_min(L/2)|` on every run.
2. **Imaginary-time discretization & continuation:** Exploiting exact time-reversal symmetry $x(\tilde{z}, -\tilde{\tau}) = x(\tilde{z}, \tilde{\tau})$, $y(\tilde{z}, -\tilde{\tau}) = -y(\tilde{z}, \tilde{\tau})$ eliminates the $\tau$-translation zero mode automatically. We expand on the cosine/sine trigonometric collocation grid $\theta_k = \pi k / M$ ($x$ at $k=0\dots M$, $y$ at $k=1\dots M-1$; $2 N_z M$ unknowns), interleaved by $z$-node so the Newton Jacobian is **strictly block-tridiagonal** with block size $2M$. Sparse LU (`scipy.sparse.linalg.splu`) with Sherman–Morrison bordered pseudo-arclength continuation in $(\mathbf{X}, \Omega)$ ($\Omega = 2\pi/\tilde{\beta}$) starts from the exact bifurcation eigenvector at $\Omega = \omega_b$ and seamlessly follows both second-order ($\Omega < \omega_b$) and first-order ($\Omega$ initially $> \omega_b$, around the fold $T_{\max}$, and back through $S_B(T_c) = S_{\rm th}(T_c)$) branches.
3. **Exact Schur-complement Morse index & fluctuation-determinant audit:** Interpolating converged $(x_B, y_B)$ onto an **odd** periodic Fourier grid $N_t = 2 M + 1$ (eliminating Nyquist artifacts), the Hessian of $S_E[x, u_y]$ has exact Schur complement
   $$\mathcal{S}_B = \hat{A}_x + C^T \hat{A}_y^{-1} C, \qquad C = D_\tau + V_{xy}(x_B, i y_B),$$
   which is **strictly real symmetric** (since $(D_\tau - V_{xy})^T = -(D_\tau + V_{xy})$) and satisfies $\det\mathcal{H}_B = \det\hat{A}_y \det\mathcal{S}_B$ identically, with exact $\tau$-translation zero mode $\partial_\tau x_B$ (checked via `zm_res = ||S_B dxdt|| / ||dxdt||`). (Note: working directly on the non-normal $2\times 2$ matrix $\mathcal{H}_B$ mixes complex-conjugate pairs when $V_{xy}\neq 0$ and can count spurious real parts; $\mathcal{S}_B$ avoids that completely.)

---

## 5. Verification: Analytic Benchmarks & Convergence Tables

### 5.1 Analytic Benchmarks (`data/benchmarks_convergence.json`)

- **0D cubic Magnus bounce** ($\tilde{V} = \frac{1}{2}(x^2-y^2) - \frac{1}{3} x^3$, exact $\omega_b = 1$, $\tilde{T}_0 = 1/(2\pi) = 0.159154943092$, $\tilde{S}_B(0) = \frac{36}{5}\Delta\tilde{E} = 1.2$): at $M=48$, our solver gives $\omega_b = 1.000000000000$, second-order branch, $\tilde{S}_B(T=0.14 T_0) = 1.20000000$, $\max|S_B - S_{\rm exact}| = 1.18\times 10^{-10}$, $\max|P - P_{\rm exact}| = 7.94\times 10^{-10}$ (vs. Gauss/adaptive quadrature of the exact 1D elliptic integral), and thermodynamic identity $\max|dS_B/d\tilde{\beta} - (\tilde{E} - \tilde{E}_{\rm min})| = 7.12\times 10^{-3}$ (limited by finite-difference step in $\tilde{\beta}$).
  - *Pöschl–Teller $\ell = 3$ fluctuation determinant* ($\tilde{\beta} = 40$, exact eigenvalues $[-1.25, 0, +0.75]$, exact $\det_0/|\det'| = 60$, exact $K_0 = 6/\sqrt{\pi} = 3.385138$): using odd $N_t = 65, 129, 257$ with exact Fourier tail correction $\exp[-\int\delta V\,d\tau / (\pi K_{\max})]$ ($\int\delta V = -12$, $K_{\max} = 2\pi(N_t//2)/\tilde{\beta}$), the raw determinant converges as $28.3941 \to 41.1549 \to 49.6554$, and the UV-corrected determinant gives **$60.7090 \to 60.1774 \to 60.0444$** ($0.074\%$ error; $K_{\rm corr} = 3.386390$, eigenvalues $[-1.25000000000014, 4.95\times 10^{-14}, 0.749999975]$).
- **1D Kronig–Penney pinned band edge** ($2 k_0 \tan(k_0/2) = \gamma$ as $\sigma_z \to 0$, $b_\perp = 10$ to isolate the site): for $\gamma = 10$ ($\omega_{\rm KP} = 5.21873$), shrinking $\sigma_z = 0.06 \to 0.03 \to 0.015$ gives $\omega_0 = 6.22738 \to 5.69032 \to 5.44633$ (4.36% finite-width residual at $\sigma_z = 0.015$); across $\gamma = 0.01\text{–}100$ at $\sigma_z = 0.015$, relative deviations are $3.5\times 10^{-3}$ ($\gamma=0.1$) to $7.5\times 10^{-2}$ ($\gamma=100$, excluded-volume finite-width shift).
- **1D uniform-$z$ continuum scale invariance** ($\gamma \in [0.03, 30]$, fixed relative grid $L/2 = 8/\sqrt{\gamma}, N_z = 160$, $\eta_f = 0.50$): $\Delta\tilde{E}_{\rm sp}/\sqrt{\gamma} = 2.094633$ and $\omega_b/\gamma = 0.504964$ across all seven points (identical to all 6 decimal places).
- **0D inertial mass & Ohmic drag quartic** ($\gamma = 1.0, \eta_f = 0.50$, 6 pairs $(\mu_m, \alpha_d) \in \{0, 0.5, 2.0\}^2$): exact match to roots of $(\mu_m\nu^2+\alpha_d\nu-a)(\mu_m\nu^2+\alpha_d\nu+b)+\nu^2=0$ with maximum error $1.11\times 10^{-16}$.

### 5.2 Discretization, Box-Size, and Fourier Convergence Tables (`data/benchmarks_convergence.json`)

**Case A — `NP` $\gamma = 1.0, \eta_f = 0.90$ (second-order; highlights the bulge-width box-size requirement):**

| Sweep | $L/2$ | $n_z/\text{cell}$ | $M$ | $f_c/\gamma$ | $\Delta\tilde{E}/\gamma$ | $\tilde{T}_0$ | $\tilde{S}_B(0.6\,\tilde{T}_0)$ | max $H_{\rm spr}/\Delta\tilde{E}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $n_z$ | 5.0 | 8 | 20 | 0.575930 | 0.217077 | 0.068928 | 3.461999 | $1.8\times 10^{-4}$ |
| $n_z$ | 5.0 | 12 | 20 | 0.575935 | 0.217074 | 0.068931 | 3.461661 | $1.9\times 10^{-5}$ |
| $n_z$ | 5.0 | 16 | 20 | 0.575936 | 0.217074 | 0.068932 | 3.461596 | $1.9\times 10^{-5}$ |
| $n_z$ (extra) | 5.0 | 24 | 20 | 0.575937 | 0.217073 | 0.068932 | 3.461499 | $2.0\times 10^{-5}$ |
| $L/2$ | 3.0 | 12 | 20 | 0.575935 | 0.130245 | 0.068931 | 2.076949 | $1.7\times 10^{-5}$ |
| $L/2$ | 5.0 | 12 | 20 | 0.575935 | 0.217074 | 0.068931 | 3.461661 | $1.9\times 10^{-5}$ |
| $L/2$ | 7.0 | 12 | 20 | 0.575935 | 0.248318 | 0.074998 | 3.621631 | $2.6\times 10^{-4}$ |
| $L/2$ (extra) | 10.0 | 12 | 20 | 0.575935 | 0.250567 | 0.075247 | 3.636090 | $2.6\times 10^{-4}$ |
| $M$ | 5.0 | 12 | 10 | 0.575935 | 0.217074 | 0.068931 | 3.461551 | $4.4\times 10^{-1}$ |
| $M$ | 5.0 | 12 | 14 | 0.575935 | 0.217074 | 0.068931 | 3.461616 | $3.5\times 10^{-2}$ |
| $M$ | 5.0 | 12 | 20 | 0.575935 | 0.217074 | 0.068931 | 3.461661 | $1.9\times 10^{-5}$ |
| $M$ | 5.0 | 12 | 28 | 0.575935 | 0.217074 | 0.068931 | 3.461685 | $6.8\times 10^{-8}$ |
| $M$ (extra) | 5.0 | 12 | 40 | 0.575935 | 0.217074 | 0.068931 | 3.461727 | $5.1\times 10^{-10}$ |

*Key catch:* At $L/2 = 3, 5$ ($\eta_f = 0.90$), the critical bulge exceeds the box and collapses to the uniform 0D saddle ($\Delta\tilde{E} \propto L/2$, $\tilde{T}_0 = 0.06893$). Once $L/2 \ge 7$ (scaled as $6/[\sqrt{\gamma}(1-\eta_f)^{1/4}]$ in all production runs), the true localized bulge emerges ($\Delta\tilde{E}/\gamma = 0.2483 \to 0.2506$, $\tilde{T}_0 = 0.07500 \to 0.07525$, $0.33\%$ shift from $L/2 = 7$ to $10$).

**Case B — `NP` $\gamma = 1.0, \eta_f = 0.50$ (first-order crossover):**

| Sweep | $L/2$ | $n_z/\text{cell}$ | $M$ | $\Delta\tilde{E}/\gamma$ | $\tilde{T}_0$ | $T_c/T_0$ | $T_{\max}/T_0$ | $\tilde{S}_B(0.75\,\tilde{T}_0)$ | max $H_{\rm spr}/\Delta\tilde{E}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $n_z$ | 5.0 | 8 | 24 | 2.062481 | 0.080797 | 1.04340 | 1.05925 | 24.96684 | $5.4\times 10^{-2}$ |
| $n_z$ | 5.0 | 12 | 24 | 2.063134 | 0.080782 | 1.04352 | 1.05942 | 24.97395 | $5.1\times 10^{-2}$ |
| $n_z$ | 5.0 | 16 | 24 | 2.063360 | 0.080777 | 1.04358 | 1.05956 | 24.97643 | $4.9\times 10^{-2}$ |
| $n_z$ (extra) | 5.0 | 24 | 24 | 2.063520 | 0.080773 | 1.04360 | 1.05961 | 25.27034* | $1.2\times 10^{0}$* |
| $L/2$ | 3.0 | 12 | 24 | 1.493849 | 0.077204 | 1.08446 | 1.12323 | 18.02185 | $1.4\times 10^{0}$ |
| $L/2$ | 5.0 | 12 | 24 | 2.063134 | 0.080782 | 1.04352 | 1.05942 | 24.97395 | $5.1\times 10^{-2}$ |
| $L/2$ | 7.0 | 12 | 24 | 2.082988 | 0.080885 | 1.03912 | 1.05328 | 25.31260 | $3.8\times 10^{-2}$ |
| $L/2$ (extra) | 10.0 | 12 | 24 | 2.083501 | 0.080884 | 1.03905 | 1.05318 | 25.31778 | $3.8\times 10^{-2}$ |
| $M$ | 5.0 | 12 | 12 | 2.063134 | 0.080782 | 1.04356 | 1.05945 | 25.01734 | $1.3\times 10^{0}$ |
| $M$ | 5.0 | 12 | 16 | 2.063134 | 0.080782 | 1.04354 | 1.05944 | 25.10145 | $1.2\times 10^{0}$ |
| $M$ | 5.0 | 12 | 24 | 2.063134 | 0.080782 | 1.04352 | 1.05942 | 24.97395 | $5.1\times 10^{-2}$ |
| $M$ | 5.0 | 12 | 32 | 2.063134 | 0.080782 | 1.04351 | 1.05947 | 24.97401 | $3.8\times 10^{-2}$ |
| $M$ (extra) | 5.0 | 12 | 44 | 2.063134 | 0.080782 | 1.04351 | 1.05944 | 24.97402 | $8.5\times 10^{-4}$ |

*\*At `nzc=24, M=24`, the continuation took a larger step past $0.75\,T_0$ where $H_{\rm spr}$ grew; $T_c/T_0 = 1.04360$ and $T_{\max}/T_0 = 1.05961$ (near $T_0$) remain converged to 5 significant figures. Between $L/2 = 7$ and $10$, $T_c/T_0$ shifts by $0.007\%$ and $\tilde{S}_B(0.75\,\tilde{T}_0)$ by $0.020\%$*.

**Case C — Strong pinning `NP` $\gamma = 30.0, \eta_f = 0.50, L/2 = 4.0$ (localized axial mode) & high-$M$ first-order checks:**
- $n_z/\text{cell} = 12, 16, 24, 32, 48$ ($N_z = 48\dots 192$): $\tilde{T}_0 = 4.27869 \to 4.25628 \to 4.24076 \to 4.23542 \to 4.23163$ ($0.09\%$ change from $32$ to $48$); $f_c/\gamma = 0.53198 \to 0.53407$; $\omega_0 = 15.331 \to 15.483$; $\omega_b = 26.884 \to 26.588$.
- **`WS_NP` ($\gamma = 1, \eta_f = 0.50$):** $M=40$ gave $T_c/T_0 = 1.6027$, $T_{\max}/T_0 = 1.8589$, $E_j = 0.91$; $M=56$ (`patch_extra.json`) gives $\tilde{T}_0 = 0.07851$, $T_c/T_0 = 1.6041$, $T_{\max}/T_0 = 1.8593$, $E_j = 0.946$, $H_{\rm spr}(T_c)/\Delta\tilde{E} = 1.74\times 10^{-2}$ ($0.09\%$ shift in $T_c/T_0$).
- **`NP_b6` ($\gamma = 1, \eta_f = 0.50$):** $M=28$ reached $T_c/T_0 = 1.6425$, $T_{\max}/T_0 = 2.0896$ ($H_{\rm spr} = 0.35$); $M=52$ gives $\tilde{T}_0 = 0.02782$, $T_{\max}/T_0 = 1.9760$ with $H_{\rm spr} = 5.35\times 10^{-5}$ (stopped before reaching $S_B = S_{\rm th}$).

---

## 6. Main Results

### 6.1 Phase Diagram in $(\gamma, \eta_f)$: Order of Crossover & $T_0/T_K$ (`data/phase_diagram.json`)

For the fiducial `NP` Gaussian lattice ($b_\perp/\xi_p = 4.0$, $\sigma_z/b_z = 0.15$; continuum $\tilde{g} \equiv 1$ at $\gamma = 0.1$ and at $\gamma = 0.3, \eta_f \ge 0.50$, verified to agree within $<1\%$ in `NP_sig015` vs `NP_unif`):

| $\gamma$ | $\eta_f$ | $\tilde{T}_0$ | $T_0/T_K$ | Crossover | $T_c/T_0$ | $T_{\max}/T_0$ | $\Delta E_{\rm jump}/\Delta E_{\rm sp}$ | `xsp_end` |
|---:|---:|---:|---:|---|---:|---:|---:|---:|
| 0.1 | 0.35 | 0.00764 | 0.00155 | first-order | 1.0059 | 1.0078 | 0.36 | $3.3\times 10^{-2}$ |
| 0.1 | 0.50 | 0.00804 | 0.00163 | first-order | 1.0435 | 1.0594 | 0.71 | $2.6\times 10^{-2}$ |
| 0.1 | 0.65 | 0.00812 | 0.00165 | first-order | 1.0355 | 1.0492 | 0.70 | $1.8\times 10^{-2}$ |
| 0.1 | 0.80 | 0.00798 | 0.00162 | first-order | 1.0016 | 1.0022 | 0.25 | $1.1\times 10^{-2}$ |
| 0.1 | 0.92 | 0.00728 | 0.00147 | second-order | 1.0000 | 0.9992 | 0.00 | $2.1\times 10^{-2}$ |
| 0.3 | 0.50 | 0.02411 | 0.00489 | first-order | 1.0435 | 1.0594 | 0.71 | $1.8\times 10^{-2}$ |
| 0.3 | 0.80 | 0.02393 | 0.00485 | first-order | 1.0016 | 1.0022 | 0.24 | $9.7\times 10^{-3}$ |
| 0.3 | 0.92 | 0.02184 | 0.00442 | second-order | 1.0000 | 0.9992 | 0.00 | $6.1\times 10^{-3}$ |
| 1.0 | 0.35 | 0.07658 | 0.01552 | first-order | 1.0038 | 1.0053 | 0.33 | $3.1\times 10^{-2}$ |
| 1.0 | 0.50 | 0.08088 | 0.01639 | first-order | 1.0390 | 1.0532 | 0.69 | $1.3\times 10^{-2}$ |
| 1.0 | 0.65 | 0.08190 | 0.01660 | first-order | 1.0323 | 1.0447 | 0.68 | $1.7\times 10^{-2}$ |
| 1.0 | 0.80 | 0.08036 | 0.01628 | first-order | 1.0011 | 1.0015 | 0.20 | $1.2\times 10^{-2}$ |
| 1.0 | 0.92 | 0.07305 | 0.01480 | second-order | 1.0000 | 0.9993 | 0.00 | $4.5\times 10^{-3}$ |
| 3.0 | 0.50 | 0.24383 | 0.04941 | first-order | 1.0507 | 1.0717 | 0.71 | $7.4\times 10^{-3}$ |
| 3.0 | 0.80 | 0.24496 | 0.04964 | first-order | 1.0004 | 1.0005 | 0.12 | $4.2\times 10^{-3}$ |
| 3.0 | 0.92 | 0.22111 | 0.04481 | second-order | 1.0000 | 0.9993 | 0.00 | $4.1\times 10^{-3}$ |
| 10.0 | 0.35 | 0.76010 | 0.15403 | second-order | 1.0000 | 0.9985 | 0.00 | $5.8\times 10^{-4}$ |
| 10.0 | 0.50 | 1.00629 | 0.20392 | second-order* | 1.0000 | 1.0001 | 0.00 | $1.4\times 10^{-4}$ |
| 10.0 | 0.65 | 1.02146 | 0.20699 | first-order | 1.0044 | 1.0058 | 0.19 | $2.4\times 10^{-4}$ |
| 10.0 | 0.92 | 0.83501 | 0.16921 | second-order | 1.0000 | 0.9992 | 0.00 | $2.6\times 10^{-3}$ |
| 30.0 | 0.35 | 3.19030 | 0.64649 | second-order | 1.0000 | 0.9997 | 0.00 | $2.3\times 10^{-6}$ |
| 30.0 | 0.50 | 4.25628 | 0.86250 | first-order | 1.0151 | 1.0198 | 0.25 | $1.5\times 10^{-7}$ |
| 30.0 | 0.65 | 4.10216 | 0.83127 | second-order | 1.0000 | 1.0000 | 0.00 | $4.3\times 10^{-7}$ |
| 30.0 | 0.92 | 2.75487 | 0.55825 | second-order | 1.0000 | 0.9984 | 0.00 | $2.9\times 10^{-5}$ |

*\*At $\gamma=10, \eta_f=0.50$, the local bifurcation is very weakly first-order ($T_{\max}/T_0 = 1.0001$), indistinguishable from second-order at the $10^{-4}$ level.* All 30 $(\gamma, \eta_f)$ points are stored in `data/phase_diagram.json`.

### 6.2 Two Exact Limiting Scaling Laws (and Strong-Pinning Axial Localization)

1. **Tension-dominated / continuum limit ($\gamma \lesssim 3$):**
   For `NP` ($\eta_f = 0.50, b_\perp/\xi_p = 4.0$), $\omega_b/\gamma$ stays flat at $0.5050$ ($\gamma \le 3$) and $T_0/T_K \simeq 0.0163\,\gamma$ ($\Delta\tilde{E}_{\rm sp} \simeq 2.095\sqrt{\gamma}$). For `IP` ($c_{\rm gap} = 1.5$), $\omega_b/\gamma \simeq 0.607$ ($T_0/T_K \simeq 0.0196\,\gamma$). Translating to physical units gives
   $$T_0(\gamma \ll 1) \simeq \frac{c_{\rm geom}(\eta_f)}{2\pi k_B}\,\frac{|E_p|}{\pi n_s b_z \xi_p^2},$$
   completely independent of $\epsilon_v$ and $\Lambda$ (though $\omega_0(\gamma)$ at the pinned minimum scales the same way).
2. **Pinning-dominated / localized single-nucleus limit ($\gamma \gg 1$):**
   Instead of saturating at $T_0/T_K = 1/\pi$ (i.e., $\omega_b = \pi^2\Omega_K$), $\omega_b$ collapses onto the axial nucleus width $\sigma_z/b_z$:

   | $\gamma$ | $\sigma_z/b_z = 0.08$ | $0.12$ | $0.15$ | $0.20$ | $0.25$ | uniform ($\sigma_z=\text{None}$) |
   |---|---:|---:|---:|---:|---:|---:|
   | 10: $\omega_b\sigma_z/(\gamma b_z)$ | — | — | 0.0947 | 0.1130 | 0.1314 | 0.5049 |
   | 30: $\omega_b\sigma_z/(\gamma b_z)$ | 0.1061 | 0.1240 | 0.1332 | 0.1455 | 0.1578 | 0.5049 |
   | 100: $\omega_b\sigma_z/(\gamma b_z)$ | 0.1507 | 0.1512 | 0.1450 | 0.1773 | 0.1818 | 0.5048 |

   Thus at $\gamma = 100$, $\omega_b \simeq (0.145\text{–}0.182)\,\gamma b_z/\sigma_z \implies T_0 \simeq \frac{0.15}{2\pi k_B}\frac{|E_p|}{\pi n_s \sigma_z \xi_p^2}$ (again independent of $\epsilon_v, \Lambda, b_z$, and exceeding $T_K$ by $3.12\times$ at $\sigma_z/b_z = 0.15$, because the unstable mode sits on the single nucleus rather than between neighboring nuclei; this relies on the hydrodynamic filament approximation remaining valid down to $\sigma_z = \sqrt{\xi^2+R_N^2} \gtrsim \xi$).

### 6.3 Geometry & Potential-Shape Sensitivity ($\gamma = 1.0, \eta_f = 0.50$ unless noted)

| Model | $f_c/\gamma$ | $\Delta\tilde{E}/\gamma$ | $\tilde{T}_0$ | Crossover | $T_c/T_0$ | $T_{\max}/T_0$ | $E_j$ |
|---|---:|---:|---:|---|---:|---:|---:|
| `NP_b3` ($b_\perp/\xi_p=3$) | 0.3904 | 1.0926 | 0.1036 | second-order | 1.0000 | 0.9998 | 0.00 |
| `NP_b4` ($b_\perp/\xi_p=4$) | 0.5759 | 2.0803 | 0.0809 | first-order | 1.0395 | 1.0539 | 0.69 |
| `NP_b6` ($b_\perp/\xi_p=6$, $M=28$ / $M=52$) | 0.6065 | 3.3590 | 0.0260 / 0.0278 | first-order | 1.6425 / — | 2.0896 / 1.9760 | 1.00 / — |
| `NP_b10` ($b_\perp/\xi_p=10$, incomplete) | 0.6065 | 3.4455 | 0.0187 | first-order (inc.) | — | $\ge 1.7658$ | — |
| `NP_b4_eta85` ($\eta_f = 0.85$) | 0.5759 | 0.4211 | 0.0786 | second-order | 1.0000 | 0.9999 | 0.00 |
| `NP_unif_b4` (continuum $\tilde{g}=1$) | 0.5760 | 2.0913 | 0.0804 | first-order | 1.0440 | 1.0602 | 0.71 |
| `BCC_NP_b4` ($b_{\rm hop}=2.83$) | 0.3208 | 0.9066 | 0.1021 | second-order | 1.0000 | 0.9997 | 0.00 |
| `BCC_NP_b6` ($b_{\rm hop}=4.24$) | 0.5892 | 2.3106 | 0.0728 | first-order | 1.0759 | 1.1052 | 0.81 |
| `IP_c12` (gate half-width $1.2\xi_p$) | 0.5607 | 1.9441 | 0.0876 | first-order | 1.0062 | 1.0082 | 0.19 |
| `IP_c15` ($1.5\xi_p$) | 0.3740 | 1.5745 | 0.0926 | second-order | 1.0000 | 0.9998 | 0.00 |
| `IP_c20` ($2.0\xi_p$) | 0.1559 | 0.8086 | 0.0669 | second-order | 1.0000 | 0.9989 | 0.00 |
| `WS_NP_b4_eta50` ($M=56$) | 1.0608 | 1.5403 | 0.0785 | first-order | 1.6041 | 1.8593 | 0.946 |
| `WS_NP_b4_eta85` ($\eta_f = 0.85$) | 1.0608 | 0.2427 | 0.1667 | second-order | 1.0000 | 0.9988 | 0.00 |
| `cos_sep_b4` (separable) | 0.6365 | 2.1458 | 0.1362 | second-order | 1.0000 | 0.9998 | 0.00 |
| `cos_2d_b4` (non-sep., `ds=0.15` inc.) | 0.6365 | 2.1458 | 0.0952 | first-order (inc.) | — | $\ge 1.0085$ | — |

The AB-stacked `BCC_NP` lattice matches simple-cubic `NP` at the same effective hop distance $b_{\rm hop}/\xi_p$ (`BCC_NP_b4` with $b_{\rm hop}=2.83$ matches `NP_b3`: $\tilde{T}_0 = 0.1021$ vs $0.1036$, both second-order; `BCC_NP_b6` with $b_{\rm hop}=4.24$ matches `NP_b4`: $\tilde{T}_0 = 0.0728$ vs $0.0809$, both first-order).

### 6.4 Inertial Mass and Ohmic Drag Sensitivity (`data/phase_diagram.json`)

Ratios $T_0(\alpha_d, \mu_m)/T_0(0,0)$ for `NP` ($\sigma_z=0.15, b_\perp=4, \eta_f=0.50$):
- **Ohmic drag** $\alpha_d = \eta/(\rho_s\kappa)$: at $\alpha_d \le 0.01$, shifts are $<0.2\%$ across all $\gamma$. At $\alpha_d = 0.1$ ($1.0$), $T_0$ shifts by $+0.25\%$ to $+1.07\%$ ($-21.5\%$ to $-25.6\%$), and at $\alpha_d = 3.0$ it drops sharply (overdamped regime). (Small positive $\alpha_d$ slightly raises $T_0$ because $b < a$ at the Gaussian saddle!)
- **Inertial mass** $\mu_m = m_v\Omega_K/(\rho_s\kappa)$: for $\mu_m \le 0.05$, shifts are $<0.4\%$ across $\gamma = 0.3\text{–}10$. At $\mu_m = 0.3$ ($1.0$), $T_0/T_0(0)$ is $1.006$ ($1.011$) at $\gamma=0.3$, $1.003$ ($0.941$) at $\gamma=1$, $0.945$ ($0.713$) at $\gamma=3$, and $0.679$ ($0.407$) at $\gamma=10$. For realistic core mass $m_v = \pi\rho_s\xi^2$ in the inner crust (Section 7.1), $|T_0(m_v)/T_0(0) - 1| \le 0.75\%$ in every zone except `NV-Z1-b1` ($\gamma = 59.5$, where $T_0(m_v)/T_0(0) = 0.8384$, i.e., $-16\%$).

### 6.5 Exact Schur-Complement Morse Index & Langer–Affleck Prefactor Audit

From `data/schur_morse_audit.json` (`NP`, $\gamma=1.0$, compact audit grid $L/2=4, N_z=24, M=14$, odd $N_t=29$, strictly $\lambda_{\min}(\hat{A}_y) > 0.355$ everywhere; note the compact box yields $T_{\max}/T_0 = 1.0953$ vs. the converged infinite-string $1.0532$ at $L/2 = 7\text{–}10$):

| Branch | idx | $T/T_0$ | $\tilde{S}_B - \tilde{S}_{\rm th}$ | `n_neg` | Lowest eigenvalues of $\mathcal{S}_B$ | `zm_res` | $H_{\rm spr}/\Delta\tilde{E}$ |
|---|---:|---:|---:|---:|---|---:|---:|
| 2nd-order ($\eta_f=0.90$) | 0 | 0.9973 | $-0.00011$ | **1** | $[-0.38437, 0.00000, +0.00416, +0.22389]$ | $1.3\times 10^{-11}$ | $4.1\times 10^{-14}$ |
| 2nd-order ($\eta_f=0.90$) | 7 | 0.8871 | $-0.14596$ | **1** | $[-0.37221, 0.00000, +0.13960, +0.14984]$ | $7.8\times 10^{-7}$ | $3.4\times 10^{-9}$ |
| 2nd-order ($\eta_f=0.90$) | 13 | 0.4029 | $-3.48358$ | **1** | $[-0.37306, 0.00000, +0.13305, +0.28024]$ | $1.3\times 10^{-2}$ | $6.5\times 10^{-4}$ |
| 1st-order ($\eta_f=0.50$) | 0 | 1.0006 | $+0.00001$ | **2** | $[-0.63690, -0.00144, 0.00000, +0.21704]$ | $1.9\times 10^{-11}$ | $1.0\times 10^{-14}$ |
| 1st-order ($\eta_f=0.50$) | 7 | 1.0246 | $+0.02356$ | **2** | $[-0.62150, -0.05059, 0.00000, +0.23104]$ | $1.7\times 10^{-6}$ | $2.5\times 10^{-10}$ |
| 1st-order ($\eta_f=0.50$) | 15 | 1.0953 | $+0.40313$ | **1** | $[-0.46320, 0.00000, +0.00923, +0.30437]$ | $1.9\times 10^{-1}$ | $2.6\times 10^{-4}$ |
| 1st-order ($\eta_f=0.50$) | 17 | 1.0794 | $+0.17384$ | **1** | $[-0.43055, +0.00001, +0.11066, +0.32293]$ | $1.1\times 10^{-1}$ | $3.1\times 10^{-4}$ |

The exact Morse-index transition from `n_neg = 2` (upper unstable branch, negative radial amplitude mode) to `n_neg = 1` (lower stable bounce branch, positive radial mode) occurs cleanly at the turning point $T_{\max}/T_0 = 1.0953$ of this compact audit grid. (At `idx=30`, $T/T_0=0.667$, $M=14$ is too coarse: $H_{\rm spr} = 0.29$, `zm_res = 14`, so it is excluded from precision statements.)

Above $T_0$, the normal-ordered dynamic Langer–Affleck prefactor shift $\Delta\ln\Gamma_{\rm LA}^{\rm ren}$ for `NV-Z3-b1` ($\eta_f = 0.95\text{–}0.996$, `patch_extra.json`) is nearly constant at **$-0.50$ to $-0.54$** (a factor $\approx 0.58$, shifting $\eta_{\rm eq}$ by $<10^{-3}$ and $\tau_{\rm relax}$ by $<2\%$). The unrenormalized shift is $+34.6$ to $+41.6$ (at $3 T_0$, corresponding to $\Delta E_{\rm ZPE} \approx 77\text{ keV}$, matching our analytic Kelvin Debye–Waller estimate $\frac{1}{2}\langle\delta u_{\rm ZP}^2\rangle\int\Delta V'' \approx 78\text{ keV}$, i.e., a $\sim 1\%$ renormalization of $f_c$ absorbed into the bare pinning potential).

---

## 7. Realistic Inner-Crust Predictions & Post-Glitch Relaxation

### 7.1 All Inner-Crust Zones (`1408.4298` Table 1 & `2208.11494` TDDFT; `data/inner_crust_relaxation.json`)

Benchmark inputs: $\Lambda = 3.0$, $b_z = b_\perp = 2 R_{\rm WS}$ (so $T_q^{\rm F23} = 4 T_K$), $\xi_p = \sqrt{\xi^2 + R_N^2}$ (for `DFT`: $\xi_p = 4.0\text{ fm}$), $r_p = 10\text{ km}$, approximate free-neutron fractions $f_{\rm free} = 0.55, 0.85, 0.91, 0.93, 0.95$ (Zones 1–5) and $0.90, 0.93$ (`DFT-0.02`, `DFT-0.04`). For overlapping cores ($b_\perp/\xi_p < 2$, `NV-Z4-b3` and `NV-Z5-b1`), we use `cos_sep`. (`NV-Z5-b3` has $\xi = 116.4\text{ fm} \gg b_z = 27.6\text{ fm}$, $\gamma = 5.6\times 10^{-6}$, outside isolated-site pinning.) Here $T_{q0} \equiv \hbar\omega_0/(2 k_B)$ is evaluated at $\eta_f = 0.50$.

| Zone | Model | $b_\perp/\xi_p$ | $\gamma$ | $\Lambda_Q$ | $\omega_c$ [rad/s] | $T_0(0.5)$ [K] | $T_0(0.95)$ [K] | $T_{q0}$ [K] | $T_q^{\rm LL,w}$ [K] | $T_q^{\rm LL,s}$ [K] | $T_q^{\rm F23}$ [K] | $T_0(m_v)/T_0$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `NV-Z1-b1` | `IP` | 9.78 | 59.5 | 11.0 | $1.16\times 10^{2}$ | **$7.60\times 10^8$** | $3.35\times 10^8$$^\dagger$ | $1.69\times 10^8$ | $7.49\times 10^5$ | $2.25\times 10^8$ | $9.19\times 10^8$ | 0.8384 |
| `NV-Z1-b3` | `IP` | 4.21 | 0.881 | 59.4 | 4.29 | **$3.74\times 10^6$** | $2.68\times 10^6$ | $6.43\times 10^6$ | $7.49\times 10^5$ | $2.25\times 10^8$ | $9.19\times 10^8$ | 0.9925 |
| `NV-Z2-b1` | `IP` | 8.86 | 3.60 | 69.8 | 10.6 | **$2.22\times 10^7$** | $1.66\times 10^7$ | $2.36\times 10^7$ | $1.15\times 10^6$ | $3.45\times 10^8$ | $1.41\times 10^9$ | 0.9982 |
| `NV-Z2-b3` | `IP` | 4.85 | 0.202 | 232.4 | 1.09 | **$1.30\times 10^6$** | $9.37\times 10^5$ | $1.67\times 10^6$ | $1.15\times 10^6$ | $3.45\times 10^8$ | $1.41\times 10^9$ | 0.9989 |
| `NV-Z3-b1` | `NP` | 6.02 | 1.94 | 251.7 | 17.1 | **$6.13\times 10^6$** | $1.33\times 10^7$ | $1.05\times 10^8$ | $1.99\times 10^6$ | $5.97\times 10^8$ | $2.44\times 10^9$ | 1.0001 |
| `NV-Z3-b3` | `NP` | 3.17 | 0.282 | 910.2 | 3.42 | **$3.57\times 10^6$** | $2.78\times 10^6$ | $1.51\times 10^7$ | $1.99\times 10^6$ | $5.97\times 10^8$ | $2.44\times 10^9$ | 0.9983 |
| `NV-Z4-b1` | `NP` | 2.95 | 0.269 | 911.1 | 4.16 | **$6.67\times 10^6$** | $5.15\times 10^6$ | $2.69\times 10^7$ | $3.85\times 10^6$ | $1.16\times 10^9$ | $4.73\times 10^9$ | 0.9972 |
| `NV-Z4-b3` | `cos_sep` | 1.14 | 0.0057 | 6161.5 | 0.110 | **$2.01\times 10^5$** | $1.21\times 10^5$ | $6.31\times 10^5$ | $3.85\times 10^6$ | $1.16\times 10^9$ | $4.73\times 10^9$ | 0.9998 |
| `NV-Z5-b1` | `cos_sep` | 0.71 | 0.0009 | 9797.7 | 0.024 | **$6.14\times 10^4$** | $3.69\times 10^4$ | $1.93\times 10^5$ | $7.62\times 10^6$ | $2.29\times 10^9$ | $9.35\times 10^9$ | 0.9999 |
| `DFT-0.02` | `IP` | 13.50 | 7.68 | 48.9 | 19.6 | **$4.84\times 10^7$** | $4.84\times 10^7$$^*$ | $8.64\times 10^7$ | $1.99\times 10^6$ | $5.97\times 10^8$ | $2.44\times 10^9$ | 0.9926 |
| `DFT-0.04` | `IP` | 10.25 | 2.82 | 76.7 | 12.5 | **$5.45\times 10^7$** | $3.90\times 10^7$ | $5.65\times 10^7$ | $3.45\times 10^6$ | $1.04\times 10^9$ | $4.24\times 10^9$ | 0.9960 |

*$^\dagger$In `inner_crust_relaxation.json`, `NV-Z1-b1`'s static `etas` grid ends at $\eta_f = 0.90$ (no $\eta_f = 0.95$ point), so $3.35\times 10^8\text{ K}$ is $T_0(0.90)$. $^*$Similarly, `DFT-0.02`'s unseeded static table ended at $\eta_f = 0.50$, so $4.84\times 10^7\text{ K}$ in that column is $T_0(0.50)$; the complete gate-aware bounce surface (`patch_extra.json`) gives $T_0(\eta_f) = 6.54\times 10^7, 4.84\times 10^7, 9.55\times 10^7, 9.12\times 10^7, 7.04\times 10^7, 5.20\times 10^7\text{ K}$ at $\eta_f = 0.30, 0.50, 0.70, 0.85, 0.93, 0.97$ (first-order at $\eta_f=0.30$: $T_c = 6.16\times 10^7\text{ K}$, $T_c/T_0=0.9414$, $H_{\rm spr}(T_c)=1.7\times 10^{-5}$; first-order at $\eta_f=0.50$: $T_c = 6.43\times 10^7\text{ K}$, $T_c/T_0=1.3275$, $H_{\rm spr}(T_c)=8.1\times 10^{-6}$; second-order for $\eta_f \ge 0.70$).*
*`NV-Z3-b1` direct high-$\eta_f$ check (`patch_extra.json`): $\eta_f = 0.950, 0.970, 0.985, 0.993, 0.996$ give $\Delta E = 0.4890, 0.2546, 0.1058, 0.0405, 0.0200\text{ MeV}$ and $T_0 = 1.33\times 10^7, 1.26\times 10^7, 1.13\times 10^7, 9.73\times 10^6, 8.61\times 10^6\text{ K}$ (all second-order, `xsp_end` $\le 1.0\times 10^{-2}$). At $\eta_f = 0.50$, `NV-Z3-b1` is strongly first-order: $T_0 = 6.13\times 10^6\text{ K}$, $T_c = 1.02\times 10^7\text{ K}$ ($T_c/T_0 = 1.663$).*

**$\Lambda$ and entrainment sensitivity:** Varying $\Lambda \in \{2, 3, 6, 10\}$ leaves $T_0(0.5)$ unchanged at $3.57\times 10^6\text{ K}$ (`NV-Z3-b3`) and within $6.13\text{–}6.45\times 10^6\text{ K}$ (`NV-Z3-b1`), whereas $T_q^{\rm F23}$ scales linearly from $1.63\times 10^9$ to $8.14\times 10^9\text{ K}$. Reducing the superfluid fraction by entrainment ($n_s/n_{\rm free} = 1.0 \to 0.5 \to 0.25$) scales $\gamma \propto n_s^{-1}$, $\Lambda_Q \propto n_s$, and raises $T_0(0.5)$ inversely with $n_s$: `NV-Z3-b3`: $3.57\times 10^6 \to 7.14\times 10^6 \to 1.43\times 10^7\text{ K}$; `NV-Z3-b1`: $6.13\times 10^6 \to 1.16\times 10^7 \to 3.01\times 10^7\text{ K}$ (weak entrainment is favored by `2609.01022` footnote citing Almirante et al. 2024–2026).

### 7.2 Post-Glitch Spin-Relaxation Time $\tau_{\rm relax}(\omega, T)$

From vorticity conservation $\dot{\Omega}_s = -(2\Omega_s/r_p) v_{\rm cr}(\omega, T)$ (`2609.01022`; `astro-ph/9810441`), steady-state equilibrium requires $S_{\rm eff}(\eta_{\rm eq}, T)/\hbar = C_{\rm ss} \equiv \ln(2\Omega_s v_0 / r_p |\dot{\Omega}_0|) \simeq \ln(4 v_0 t_{\rm age}/r_p)$ ($\approx 30$ for $t_{\rm age}=10^6\text{ yr}$, $\approx 25$ for $t_{\rm age}=10^4\text{ yr}$), and the linear-response post-glitch relaxation time (matching the Alpar et al. 1984a/1993 nonlinear creep form $\tau_{\rm nl} = \frac{k_B T}{E_b}\frac{\omega_c}{|\dot{\Omega}_0|}$ in the thermal limit) is
$$\tau_{\rm relax}(T) = \frac{\omega_c}{|\dot{\Omega}_0|}\left(-\frac{\partial [S_{\rm eff}(\eta_f, T)/\hbar]}{\partial \eta_f}\right)^{-1}_{\eta_{\rm eq}(T)}, \qquad \tau_{\rm eff} = \frac{I_c}{I}\,\tau_{\rm relax}.$$
We compare: (i) **exact** finite-$T$ bounce/sphaleron $S_{\rm eff} = \min(S_{\rm th}, S_B)$, (ii) **thermal-only** (`th`, Alpar-style $S_{\rm th} = \Delta E_{\rm sp}/k_B T$), (iii) **`F23`** (`2308.16066`/`2511.13263` $T_{\rm eff} = T_q^{\rm F23}\coth(T_q^{\rm F23}/T)$ on the same $\Delta E_{\rm sp}(\eta_f)$ for an apples-to-apples comparison), and (iv) **`q0`** (`coth` with our exact pinned mode $T_{q0}$).

**High-$\eta_f$ flexible-string asymptotic scaling:** Near unpinning ($\epsilon \equiv 1 - \eta_f \ll 1$), a flexible $(1+1)$D vortex line has transverse bulge amplitude $x \sim \epsilon^{1/2}$ and axial bulge length $\ell_z \sim \epsilon^{-1/4}$, giving static barrier $\Delta E_{\rm sp} \sim \ell_z (x^2/\ell_z^2) \propto (1-\eta_f)^{5/4}$, bifurcation frequency $\omega_b \propto T_0 \propto (1-\eta_f)^{1/4}$, and low-temperature Euclidean bounce action $S_B(0)/\hbar \sim \Delta E_{\rm sp}/(\hbar\omega_b) \propto (1-\eta_f)^1$ (rather than the 0D rigid-vortex $(1-\eta_f)^{3/2}$ scaling). Direct solver checks across $\eta_f = 0.97\text{–}0.999$ (`high_eta_scaling` in `data/inner_crust_relaxation.json`) verify all three exponents ($\Delta E_{\rm sp}$: $1.248\text{–}1.254$; $T_0$: $0.23\text{–}0.27$; $S_B(0)$: $0.96\text{–}1.02$) and confirm that evaluating at the old $(1-\eta_f)^{3/2}$-extrapolated lags gives $S_{\rm eff}(0.997, 10^6\text{ K})/\hbar = 90.5$ (`NV-Z3-b3`) and $S_{\rm eff}(0.993, 10^6\text{ K})/\hbar = 54.6$ (`NV-Z3-b1`) instead of $C_{\rm ss}=30$. Therefore, every equilibrium lag $\eta_{\rm eq}(T)$ and local derivative $-\partial(S/\hbar)/\partial\eta_f$ below is computed **directly** by root-finding in $\ln(1-\eta_f)$ on the unclamped $(1+1)$D solver (cubic Hermite interpolation in $\tilde{\beta}$ using exact $d\tilde{S}_B/d\tilde{\beta} = \tilde{E} - \tilde{H}_{\min}$), verifying $|S_{\rm eff}(\eta_{\rm eq}, T)/\hbar - C_{\rm ss}| \le 1.4\times 10^{-3}$ on every reported interior row.

**Old isolated neutron star ($t_{\rm age} = 10^6\text{ yr}$, $|\dot{\Omega}_0| = 1.58\times 10^{-13}\text{ rad s}^{-2}$, $C_{\rm ss} = 30$; `data/inner_crust_relaxation.json`):**

| Zone ($T_c^{\rm eq}$) | $T$ [K] | Regime | $\eta_{\rm ex}$ | $T_0^{\rm eq}$ [K] | $\tau_{\rm ex}$ [d] | $\tau_{\rm th}$ [d] | $\tau_{\rm F23}$ [d] | $\tau_{\rm F23}/\tau_{\rm ex}$ | $\tau_{\rm th}/\tau_{\rm ex}$ | $\tau_{q0}/\tau_{\rm ex}$ |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `NV-Z2-b3` ($3.44\times 10^5$) | $5\times 10^5$ | thermal | 0.99777 | $3.73\times 10^5$ | $4.75\times 10^3$ | $4.75\times 10^3$ | $2.10\times 10^6$$^\ddagger$ | **442.1**$^\ddagger$ | 1.00 | 2.63 |
| `NV-Z2-b3` | $10^6$ | thermal | 0.99611 | $4.36\times 10^5$ | $8.27\times 10^3$ | $8.27\times 10^3$ | $2.10\times 10^6$$^\ddagger$ | **253.7**$^\ddagger$ | 1.00 | 1.60 |
| `NV-Z2-b3` | $10^7$ | thermal | 0.97540 | $7.53\times 10^5$ | $5.23\times 10^4$ | $5.23\times 10^4$ | $2.10\times 10^6$$^\ddagger$ | **40.2**$^\ddagger$ | 1.00 | 1.01 |
| `NV-Z2-b3` | $10^8$ | thermal | 0.84701 | $1.28\times 10^6$ | $3.17\times 10^5$ | $3.17\times 10^5$ | $2.10\times 10^6$$^\ddagger$ | **6.62**$^\ddagger$ | 1.00 | 1.00 |
| `NV-Z3-b3` ($1.12\times 10^6$) | $5\times 10^5$ | quantum | 0.99901 | $1.09\times 10^6$ | $8.25\times 10^3$ | $3.97\times 10^3$ | $2.96\times 10^6$ | **358.6** | 0.48 | 7.33 |
| `NV-Z3-b3` | $10^6$ | quantum | 0.99894 | $1.10\times 10^6$ | $7.85\times 10^3$ | $6.90\times 10^3$ | $2.96\times 10^6$ | **376.8** | 0.88 | 7.70 |
| `NV-Z3-b3` | $2\times 10^6$ | thermal | 0.99820 | $1.26\times 10^6$ | $1.20\times 10^4$ | $1.20\times 10^4$ | $2.96\times 10^6$ | **246.2** | 1.00 | 5.03 |
| `NV-Z3-b3` | $10^7$ | thermal | 0.99349 | $1.73\times 10^6$ | $4.35\times 10^4$ | $4.35\times 10^4$ | $2.96\times 10^6$ | **68.1** | 1.00 | 1.50 |
| `NV-Z3-b3` | $10^8$ | thermal | 0.95916 | $2.66\times 10^6$ | $2.71\times 10^5$ | $2.71\times 10^5$ | $2.96\times 10^6$ | **10.9** | 1.00 | 1.01 |
| `NV-Z3-b1` ($8.84\times 10^6$) | $10^6$ | quantum | 0.99608 | $8.60\times 10^6$ | $1.59\times 10^5$ | $2.60\times 10^4$ | $8.96\times 10^6$ | **56.3** | 0.16 | 6.49 |
| `NV-Z3-b1` | $5\times 10^6$ | quantum | 0.99607 | $8.60\times 10^6$ | $1.59\times 10^5$ | $9.38\times 10^4$ | $8.96\times 10^6$ | **56.4** | 0.59 | 6.50 |
| `NV-Z3-b1` | $10^7$ | thermal | 0.99511 | $9.03\times 10^6$ | $1.63\times 10^5$ | $1.63\times 10^5$ | $8.96\times 10^6$ | **55.1** | 1.00 | 6.35 |
| `NV-Z3-b1` | $5\times 10^7$ | thermal | 0.98243 | $1.16\times 10^7$ | $5.80\times 10^5$ | $5.80\times 10^5$ | $8.96\times 10^6$ | **15.4** | 1.00 | 1.82 |
| `NV-Z3-b1` | $10^8$ | thermal | 0.96964 | $1.26\times 10^7$ | $9.96\times 10^5$ | $9.96\times 10^5$ | $8.96\times 10^6$ | **8.99** | 1.00 | 1.25 |
| `DFT-0.04` ($2.93\times 10^7$) | $10^6$ | quantum | 0.98329 | $2.77\times 10^7$ | $5.33\times 10^5$ | $3.27\times 10^4$ | $1.76\times 10^7$$^\ddagger$ | **33.0**$^\ddagger$ | 0.061 | 1.55 |
| `DFT-0.04` | $10^7$ | quantum | 0.98329 | $2.77\times 10^7$ | $5.33\times 10^5$ | $2.07\times 10^5$ | $1.76\times 10^7$$^\ddagger$ | **33.0**$^\ddagger$ | 0.39 | 1.55 |
| `DFT-0.04` | $2\times 10^7$ | quantum | 0.98290 | $2.79\times 10^7$ | $5.24\times 10^5$ | $3.61\times 10^5$ | $1.76\times 10^7$$^\ddagger$ | **33.5**$^\ddagger$ | 0.69 | 1.59 |
| `DFT-0.04` | $5\times 10^7$ | thermal | 0.96926 | $3.35\times 10^7$ | $7.50\times 10^5$ | $7.50\times 10^5$ | $1.76\times 10^7$$^\ddagger$ | **23.4**$^\ddagger$ | 1.00 | 1.30 |
| `DFT-0.04` | $10^8$ | thermal | 0.94651 | $3.99\times 10^7$ | $1.30\times 10^6$ | $1.30\times 10^6$ | $1.76\times 10^7$$^\ddagger$ | **13.5**$^\ddagger$ | 1.00 | 1.08 |
| `DFT-0.02` ($6.52\times 10^7$) | $10^6$ | quantum | 0.95432 | $6.02\times 10^7$ | $2.38\times 10^6$ | $7.60\times 10^4$ | $2.19\times 10^7$$^\ddagger$ | **9.20**$^\ddagger$ | 0.032 | 1.16 |
| `DFT-0.02` | $10^7$ | quantum | 0.95432 | $6.02\times 10^7$ | $2.38\times 10^6$ | $4.83\times 10^5$ | $2.19\times 10^7$$^\ddagger$ | **9.20**$^\ddagger$ | 0.204 | 1.16 |
| `DFT-0.02` | $5\times 10^7$ | quantum | 0.95091 | $6.18\times 10^7$ | $2.30\times 10^6$ | $1.77\times 10^6$ | $2.19\times 10^7$$^\ddagger$ | **9.50**$^\ddagger$ | 0.768 | 1.26 |
| `DFT-0.02` | $10^8$ | thermal | 0.91961 | $7.42\times 10^7$ | $3.10\times 10^6$ | $3.10\times 10^6$ | $2.19\times 10^7$$^\ddagger$ | **7.05**$^\ddagger$ | 1.00 | 1.19 |

*$^\ddagger$Grid-floor clamp caveat: For `NV-Z2-b3`, `DFT-0.04`, and `DFT-0.02`, $T_q^{\rm F23}$ is so large that $S_{\rm F23}(0.30) < C_{\rm ss}$, so $\eta_{\rm F23}$ is clamped at $0.30$ (physically entering the small-lag/linear creep regime where backward hops matter) with centered local derivative at $\eta = 0.30$. Only `NV-Z3-b3` ($\eta_{\rm F23} = 0.5129$, $\tau_{\rm F23} = 2.96\times 10^6\text{ d}$ vs. coarse $[0.50,0.70]$-chord $3.25\times 10^6\text{ d}$) and `NV-Z3-b1` ($\eta_{\rm F23} = 0.6709$, $\tau_{\rm F23} = 8.96\times 10^6\text{ d}$ vs. coarse-chord $7.45\times 10^6\text{ d}$) have genuine interior `F23` roots; pairing our direct $\tau_{\rm ex}$ with the original coarse-chord $\tau_{\rm F23}$ gives $\tau_{\rm F23}/\tau_{\rm ex} = 414$ (`NV-Z3-b3`, $10^6\text{ K}$) and $46.8$ (`NV-Z3-b1`, $10^6\text{ K}$). Every interior row in `data/inner_crust_relaxation.json` (all 5 flagship zones, old NS $C_{\rm ss}=30$ and Vela $C_{\rm ss}=25$) is directly verified to satisfy $|S_{\rm eff}/\hbar - C_{\rm ss}| \le 1.4\times 10^{-3}$ (and agrees within $\le 0.06\%$ between $(M=18, N_z=72)$ and $(M=24, N_z=120)$). Note also the subtle $1\text{–}5\%$ dip in $\tau_{\rm ex}(T)$ just below $T_c^{\rm eq}$ (e.g., `NV-Z3-b3` $7.85\times 10^3\text{ d}$ at $10^6\text{ K}$ vs. $8.25\times 10^3\text{ d}$ at $5\times 10^5\text{ K}$), caused by the effective slope exponent stiffening from $p_{\rm eff} \approx 1.00$ (quantum bounce) toward $1.25$ (thermal sphaleron) near $T_0(\eta_{\rm eq})$.*
*(Vela-like younger pulsar, $|\dot{\Omega}_0| = 10^{-10}\text{ rad s}^{-2}$, $C_{\rm ss} = 25$, at $T = 10^7\text{ K}$: `NV-Z3-b3` is thermal with $\eta_{\rm ex}=0.99437$, $\tau_{\rm ex}=71.3\text{ d}$, $\tau_{\rm F23}=4989\text{ d}$ [interior $\eta_{\rm F23}=0.5739$, $\tau_{\rm F23}/\tau_{\rm ex}=70.0$]; `NV-Z3-b1` is **thermal** [$T_c^{\rm eq}=8.50\times 10^6\text{ K}$, $T_0^{\rm eq}=8.75\times 10^6\text{ K}$] with $\eta_{\rm ex}=0.99577$, $\tau_{\rm ex}=\tau_{\rm th}=266.8\text{ d}$, $\tau_{\rm F23}=15516\text{ d}$ [interior $\eta_{\rm F23}=0.7083$, $\tau_{\rm F23}/\tau_{\rm ex}=58.2$]; `DFT-0.02` is quantum [$T_c^{\rm eq}=6.05\times 10^7\text{ K}$] with $\eta_{\rm ex}=0.96255$, $\tau_{\rm ex}=3689\text{ d}$, $\tau_{\rm th}=791\text{ d}$ [$\tau_{\rm th}/\tau_{\rm ex}=0.215$], grid-floor-clamped $\tau_{\rm F23}=34536\text{ d}$ [$\tau_{\rm F23}/\tau_{\rm ex}=9.36$].)*

**Nonlinear two-component step-glitch recovery** ($I_s/I = 0.02$, $\Delta\omega_0/\omega_\infty = -10^{-2}$, $T = 10^7\text{ K}$, old NS; full curves for both $10^7\text{ K}$ and $10^6\text{ K}$ in `data/inner_crust_relaxation.json`): the waiting/recoupling time $t_0 = (I_c/I)\Delta\omega_0/|\dot{\Omega}_0|$ is **longer** in our exact creep law than in `F23` because $\eta_{\rm ex} > \eta_{\rm F23}$ (for genuine interior `F23` roots: `NV-Z3-b3`: $\eta_{\rm ex}=0.9935$ vs. $0.5129$, $t_0 = 2.44\times 10^6\text{ d}$ vs. $1.26\times 10^6\text{ d}$, $1.94\times$; `NV-Z3-b1`, now thermal at $10^7\text{ K}$: $\eta_{\rm ex}=0.9951$ vs. $0.6709$, $t_0 = 1.22\times 10^7\text{ d}$ vs. $8.23\times 10^6\text{ d}$, $1.48\times$; and against grid-floor-clamped $\eta_{\rm F23}=0.30$: `NV-Z2-b3`: $7.62\times 10^5\text{ d}$ vs. $2.34\times 10^5\text{ d}$, $3.25\times$; `DFT-0.04`: $8.81\times 10^6\text{ d}$ vs. $2.69\times 10^6\text{ d}$, $3.28\times$; `DFT-0.02`: $1.34\times 10^7\text{ d}$ vs. $4.21\times 10^6\text{ d}$, $3.18\times$), while the recovery-edge width $\tau_{\rm eff} = (I_c/I)\tau_{\rm relax}$ is much sharper than `F23` (`NV-Z3-b3`: $4.26\times 10^4\text{ d}$ vs. $2.90\times 10^6\text{ d}$; `NV-Z3-b1`: $1.59\times 10^5\text{ d}$ vs. $8.78\times 10^6\text{ d}$; `NV-Z2-b3`: $5.12\times 10^4\text{ d}$ vs. $2.06\times 10^6\text{ d}$; `DFT-0.04`: $5.22\times 10^5\text{ d}$ vs. $1.72\times 10^7\text{ d}$, vs. $2.03\times 10^5\text{ d}$ thermal-only; `DFT-0.02`: $2.33\times 10^6\text{ d}$ vs. $2.14\times 10^7\text{ d}$, vs. $4.74\times 10^5\text{ d}$ thermal-only). At $T = 10^6\text{ K}$, `NV-Z3-b3` ($t_0 = 2.46\times 10^6\text{ d}$, $\tau_{\rm eff}=7.70\times 10^3\text{ d}$ vs. $6.77\times 10^3\text{ d}$ thermal) and `NV-Z3-b1` ($t_0 = 1.22\times 10^7\text{ d}$, $\tau_{\rm eff}=1.56\times 10^5\text{ d}$ vs. $2.55\times 10^4\text{ d}$ thermal) both show the quantum broadening of $\tau_{\rm eff}$ relative to thermal-only creep.

---

## 8. Scope, Assumptions, Limitations, and Weakest Step

- **What is solved:** The $(1+1)$D finite-$T$ Euclidean bounce and static sphaleron of a single flexible vortex filament under exact first-order Magnus dynamics in periodic model nuclear lattices (`NP`, `BCC_NP`, `IP`, `WS_NP`, `cos_sep`, `cos_2d`), mapped onto the Negele–Vautherin Zones 1–5 ($\beta=1,3$) and Wlazlowski (2016) DFT benchmarks, with linear-response and two-component nonlinear-step post-glitch relaxation times.
- **Not included / limitations:**
  1. **Single-vortex filament approximation** (no microscopic 3D Bogoliubov–de Gennes / TDDFT core deformation, pairing-gap suppression during tunneling, or finite-range non-local vortex tension $\ln(L/\xi)$ variation with wavelength). This is most significant in the strong-pinning localized limit (`NV-Z1-b1`, $\gamma = 59.5$, where the unstable mode narrows to $\sigma_z = 9.0\text{ fm} \simeq 1.34\,\xi$).
  2. **Ideal periodic lattice with zero defects/avalanches:** Real inner crusts contain vacancies, dislocations, grain boundaries, polycrystalline orientation averaging, and collective vortex–vortex interactions/avalanches (`2208.11494`).
  3. **Fixed pinning geometry proxies:** In particular, the repulsive `IP` gate half-width is fixed at $c_{\rm gap} = 1.5\xi_p$ (sensitivity at $1.2, 2.0\xi_p$ shifts $\tilde{T}_0$ by $-28\%$ to $-5\%$ and switches first-order vs. second-order); `NV-Z4-b3` and `NV-Z5-b1` use `cos_sep` because $b_\perp/\xi_p < 2$; free-neutron fractions $f_{\rm free}$ are approximate estimates from $A, Z$ in `1408.4298` Table 1; $\xi_p = \sqrt{\xi^2 + R_N^2}$ is a phenomenological quadrature.
  4. **Zero-drag baseline and fixed-$T$ relaxation:** We omit coupled thermo-rotational feedback (`astro-ph/9810441`), nonlinear Kelvin-wave heating of moving segments, and strong drag ($\alpha_d \gtrsim 0.5$).
  5. **Low-$T$ action plateau, `F23` grid-floor clamp, and independent `nzc` checks:** In `compute_relaxation_direct`, temperatures below the lowest converged bounce point ($T_{\min} \approx 0.24\,T_0$) evaluate on the exponentially flat $T\to 0$ bounce plateau ($H_{\rm spr}/\Delta\tilde{E} \le 10^{-2}$ in the steady-state $\eta_{\rm eq} > 0.9$ regime). All equilibrium lags $\eta_{\rm eq}$ (including $\eta_{\rm eq} > 0.97$) are now solved directly with unclamped box lengths (`xsp_end_rel <= 0.01`), verifying $S_{\rm eff}/\hbar = C_{\rm ss}$ on every interior row without power-law extrapolation. For `NV-Z2-b3`, `DFT-0.04`, and `DFT-0.02`, `F23` gives $S_{\rm F23}(0.30) < C_{\rm ss}$, clamping $\eta_{\rm F23} = 0.30$ at the grid floor (only `NV-Z3-b3` and `NV-Z3-b1` yield interior `F23` roots). Independent `nzc=16 -> 48` refinement checks confirm $T_0(0.5)$ shifts of $-1.0\%$ (`NV-Z1-b1`: $7.60\times 10^8 \to 7.52\times 10^8\text{ K}$), $+0.14\%$ (`DFT-0.02`: $4.847\times 10^7 \to 4.854\times 10^7\text{ K}$), and $+0.01\%$ (`DFT-0.04`).
  6. **Incomplete upper-branch continuations:** `NP_b10` ($T_{\max}/T_0 \ge 1.77$), `NP_b6` at $M=52$ ($T_{\max}/T_0 = 1.976$), and `cos_2d_b4` ($T_{\max}/T_0 \ge 1.0085$) stopped before intersecting $S_{\rm th}$, so only lower bounds on $T_{\max}/T_0$ and the first-order bifurcation classification are claimed for those three sensitivity runs.
- **Weakest step:** Mapping the phenomenological 1D filament model onto realistic 3D repulsive (`IP`) and strongly localized (`NV-Z1-b1`) nuclear crusts—specifically the choice of `IP` gate half-width $c_{\rm gap} = 1.5\xi_p$, effective interaction range $\xi_p$, and the applicability of the local line-tension filament model when the unstable mode approaches $\sigma_z \sim \xi$—plus the lack of an exact microscopic prefactor for the full finite-$T$ bounce at $T \ll T_0$ (only verified at `idx=0..17` in the Schur audit and for the 0D Pöschl–Teller benchmark).

---

## 9. Reproduction

All scripts and compact JSON outputs live in `submission/PC-007188/`. Reproduce everything (single-threaded BLAS, $< 500\text{ MB}$ RAM, ~35 min total for the full suite; individual scripts run in seconds to ~17 min) via:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 bash submission/PC-007188/reproduce.sh
```

Files:
- `vortex_solver.py` — Sparse block-tridiagonal $(1+1)$D static/bounce/Langer–Affleck/mass-drag solver.
- `crust_params.py` — Inner-crust parameters from `1408.4298` and `2208.11494`.
- `run_benchmarks_and_convergence.py` $\to$ `data/benchmarks_convergence.json`
- `run_phase_diagram.py` $\to$ `data/phase_diagram.json`
- `run_inner_crust_and_relaxation.py` $\to$ `data/inner_crust_relaxation.json`
- `patch_extra.py` $\to$ `data/patch_extra.json`
- `run_schur_audit.py` $\to$ `data/schur_morse_audit.json`
