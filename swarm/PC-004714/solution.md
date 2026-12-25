# Fundamental Bandwidth Bounds for Transversely Inhomogeneous Volumetric Metalens–Spaceplate Devices (PC-004714)

## Executive Summary

We derive **rigorous, closed-form, continuum upper bounds** on the continuous fractional bandwidth $b \equiv \Delta\omega/\omega_c$ of passive, linear, reciprocal, lossless (possibly arbitrarily frequency-dispersive) dielectric devices occupying a planar volume of aperture $D$ (or periodic width $W$) and thickness $L$ in air, with arbitrary **transverse and longitudinal** permittivity variation $\varepsilon_r(\mathbf{r},\omega) \in [\varepsilon_{\min}, \varepsilon_{\max}]$ on $[\omega_1,\omega_2]$, implementing an ideal thin achromatic lens of focal length $F$ followed by free-space propagation over $RL$ ($R \ge 1$), up to an arbitrary common complex amplitude $\alpha(\omega)$ within operator-norm tolerance $\varepsilon$ and minimum transmitted power fraction $\eta$.

Our main contributions are:
1. **Lemma 1 (Amplitude, phase-tolerance, and feasibility bounds):** Exact bounds on $|\alpha(\omega)|$, phase error $\delta_\phi(\varepsilon,\eta) = \arcsin(\varepsilon/(\sqrt{\eta}-\varepsilon))$ for $\varepsilon < \sqrt{\eta}/2$, and the generalized Li–Hsu feasibility condition for $U_{\mathrm{ref}}(\omega) = P_{RL}(\omega) L_F(\omega)$.
2. **Lemma 2 (Exact reciprocal unitary determinant identity):** $\det S(\omega) = (-1)^{N_p} \det T_{RL}(\omega)/\det T_{RL}^\dagger(\omega)$, linking $\arg\det T_{RL}$ directly to $\frac{1}{2}\arg\det S$ with **no** assumption on reflection magnitude or $\eta$.
3. **Lemma 3 (Exact dispersive Dirichlet-to-Neumann / spectral-shift pole-count bound):** Zero-heuristic, non-asymptotic upper bound on the phase winding of $S(\omega)$ in 1D and 2D TM ($E_x$, arbitrary sign of $\varepsilon_{\min}$), and **asymptotic leading-order** bulk Weyl bound in 3D vector Maxwell (with $\varepsilon_{\min} > 0$; $O(\pi)$ boundary-trace/Wood-anomaly edge constant unquantified), valid for arbitrary transverse/longitudinal inhomogeneity and arbitrary causal lossless dispersion (e.g., Lorentz/Drude poles outside $[\omega_1,\omega_2]$), including degenerate and non-degenerate Wood anomalies in 2D TM. In 1D, it **rigorously proves Tucker's limit** (`arXiv:2605.24738` Eq. (224)) and matches the swept-permittivity dispersive slab example (`arXiv:2605.24738`, p. 143) asymptotically with factor **1.000** in the small-contrast limit $\eta_{\max} \ll 1$ (since $\sqrt{1+\eta_{\max}}-\sqrt{1-\eta_{\max}} = \eta_{\max} + O(\eta_{\max}^3)$; partially addressing OQ 18 for lossless passive slabs).
4. **Lemma 4 (Full-Maxwell causal chord-length bound on the common delay $\tau_0(\omega)$):** Exact lower bound on the common delay $\tau_0(\omega) = \arg\alpha'(\omega)$ at $\eta = 1$ from $u \ge |\mathbf{S}|/c$, $\nabla\cdot\mathbf{S} = 0$, and a Lipschitz-1 spatial cutoff on $\mathbb{R}^{d-1}\times[0,L]$ (using a one-sided ramp to suppress reflected-power bias in the large-$L$ limit), **plus** a sub-band partitioned Hilbert-transform causal chord-delay bound (`Lemma 4(5)`, $C_w = 1.3222$, half-step shifted $\sin^2$ partition of unity with $\sum w_m \equiv 1$ on the interior) closing the $\eta < 1$ $(1-\eta)\tau_R$ loophole completely without any assumption on reflection delay $\tau_R$ for $L \gg R\lambda_c/\cos^4\theta_{\max}$. Covers $RL < F$, $RL = F$, $RL > F$, $F < 0$, $F \to \infty$, and $R = 1$; recovers Presutti–Monticone (2020) Eq. (4) exactly at $R = 1$; and **proves strict monotonicity $\partial_R \tau_{\mathrm{dev,min}}(0) > 0$ for all $R \ge 1, F > 0$**, showing that the vanishing naive arrival-time spread at $RL = F$ is a causality mirage.
5. **Theorem 1 (Full-aperture volumetric bandwidth bound, $K = N_p$):** Exact, non-asymptotic, Wood-anomaly-safe in 1D and 2D TM (asymptotic leading-order in 3D vector Maxwell with $\varepsilon_{\min} > 0$), eliminating the periodic width $W$ completely (requiring continuous Bloch $k_y$ or a padded finite-aperture cell $W > D + 2RL\tan\theta_{\max}$ to invoke Lemma 4). For a pure spaceplate at $n_{\max}=2, n_{\min}=1, R=100, \eta=1, \varepsilon=0, L\gg\lambda_c$, it gives $\Delta\omega/\omega_c \le 0.0154$ (2D exact $\mathrm{NA}\to 1$; $0.0161$ at $\mathrm{NA}=0.999$) and $0.0244$ (3D exact $\mathrm{NA}\to 1$; $0.0259$ at $\mathrm{NA}=0.999$), compared to Shastri–Monticone's (2022) transversely invariant limits $0.0066$ ($v_{gx}\to c$) and $0.0076$ ($v_{gx}=c\sin\alpha$ at $\mathrm{NA}=0.5$; $0.0052$ at $\mathrm{NA}=0.8$).
6. **Lemma 5 & Theorem 2 (Universal Causal Reflection Delay Lemma & $K < N_p$ bound):** Proves a universal, pole-count-free lower bound on $\int_{\omega_1}^{\omega_2} \sin^2(\pi\frac{\omega-\omega_1}{\Delta\omega})\operatorname{Im}[r(\omega)^\dagger r'(\omega)]\,d\omega$ for any causal passive Schur vector $r \in H^\infty(\mathbb{C}_+; \mathbb{C}^{N_p})$ with $\|r\|_2 \le \sqrt{1-\eta}$ on $[\omega_1,\omega_2]$ ($I_{\mathrm{out}}/(2\pi) = 0.3880$, $C_{\mathrm{in}}^{\mathrm{vec}} \le 12\pi$ proved analytically, converged quadrature $0.4528$). This yields a rigorous $K < N_p$ bound on any Wood-anomaly-free band with $s_{\min}=s_{\max}=1$ and $\varepsilon < \sqrt{\eta}/2$, scaling as **`4(N_p/K)`** times Eq. (16)'s RHS for general $\eta < 1, \varepsilon > 0$ (left-incidence only, with exact total-variation term `-(2 + TV(|c_j|^2))*delta_phi` and exact treatment of orthogonal/direction-varying errors; sharpening to **`1(N_p/K)`** at exact $\eta = 1, \varepsilon = 0$ via orthonormal reciprocal right-incidence modes and $w \equiv 1$).
7. **Small-$K$ Counterexample:** Explicit construction showing why **no** $D$-independent $1/R$ bound can hold for $K = 2$ localized modes inside a wide aperture $D \gg RL\tan\theta_m$.
8. **Theorem 3 (Multi-frequency lifted convex SDP bound in 1D & 2D, $K = 2$ modes):** Exact lifted Kuang–Miller local-conservation SDP with free complex $\alpha(\omega_\ell)$, exact operator-norm tolerance $\varepsilon$, and power fraction $\eta$, covering both dispersionless real $\chi(\mathbf{r}) \in [0,\chi_{\max}]$ and lossy passive $|\chi(\mathbf{r},\omega)| \le \chi_{\max}, \operatorname{Im}\chi \ge 0$, together with explicit grid-convergence tables and `SCS` dual-infeasibility residuals (`res_infeas ~ 1e-9`).

> **Scope note:** All analytical proofs use exact continuum Maxwell equations (no ray-optics approximation, no Miller heuristic bit-slot recast $\Delta\omega\Delta t \approx 2$). We use the $e^{-i\omega t}$ time-harmonic convention throughout, so forward free-space propagation is $e^{+ik_z z}$ and causal response functions are analytic in $\mathbb{C}_+ = \{\operatorname{Im}\omega > 0\}$.

---

## 1. Prior Literature Check & Open Status

We opened and read the primary open-access sources:
- **Shastri, Reshef, Boyd, Lundeen, & Monticone**, *Optica* 9, 738–745 (2022), [`arXiv:2201.11340v2`](https://arxiv.org/abs/2201.11340): derives Eq. (2)–(3) for **transversely invariant** spaceplates via Miller's 1D limit (Eq. (225) below) and compares against Presutti–Monticone Eq. (4) in Sec. 4; Sec. 5 explicitly leaves bandwidth bounds for transversely inhomogeneous volumetric structures merging metalenses and spaceplates open.
- **Presutti & Monticone**, *Optica* 7, 624–631 (2020), [`arXiv:2001.10899`](https://arxiv.org/abs/2001.10899): derives the pure achromatic metalens delay $\Delta T_{\max} = \frac{F}{c}(\sqrt{1+(R_a/F)^2}-1)$ (Eq. (4)) and bandwidth bounds (Eqs. (6)–(12)) via 1D radial delay-line modeling, plus approximate Strehl (Eq. (13)) and Bode–Fano reflection (Eq. (14)) trade-offs.
- **Miller**, *Phys. Rev. Lett.* 99, 203903 (2007), [`arXiv:0710.3575`](https://arxiv.org/abs/0710.3575): derives the 1D slot bound $S_{\max} \le \frac{\pi}{2\sqrt{3}}\frac{L}{\lambda_c}\eta_{\max}$ and approximate delay-bandwidth recast $\Delta f \Delta T \le \frac{1}{2\sqrt{3}}\frac{L}{\lambda_c}\eta_{\max}$ (note: Eq. (1) in PRL omits the square root relative to JOSA B 24, A1 (2007)).
- **Li & Hsu**, *Laser Photonics Rev.* 2023, 2300201 ([`d-nb.info/1293024279/34`](https://d-nb.info/1293024279/34)): derives the singular-value passivity efficiency bound $\langle T\rangle \le N_{\mathrm{eff}}/N_{\mathrm{in}}$ (Eq. (4)) and optimal entrance aperture $D_{\mathrm{in}}^{\mathrm{th}} = D_{\mathrm{out}}\sqrt{1-\mathrm{NA}^2}$ (Eq. (5)), without frequency/bandwidth bounds.
- **Li, Arya, Roques-Carmes, Lin, Johnson, & Soljačić**, *Optics Express* 31, 24260–24272 (2023), [`arXiv:2302.01712v1`](https://arxiv.org/abs/2302.01712): end-to-end inverse design combining a single thin freeform structure with computational reconstruction (no bandwidth bound).
- **Monticone et al.**, *Opt. Mater. Express* 15, 1544 (2025), [`arXiv:2503.00519`](https://arxiv.org/abs/2503.00519): Roadmap on Nonlocality; restates theoretical tradeoffs between bandwidth, NA, compression ratio, and volumetric/multifunctional spaceplates as open.
- **Miller & Monticone** (2026), [`arXiv:2605.24738`](https://arxiv.org/abs/2605.24738): *Fundamental limits in photonics and electromagnetics: a tutorial*. Sec. 3.3.1 reviews Wigner–Smith time delay; Sec. 5.9 Eqs. (224)–(227) state Tucker's, Miller's, Presutti–Monticone's, and Shastri–Monticone's bounds separately; p. 143 explicitly notes that Miller's Eq. (225) can be exceeded by $2\sqrt{3}$ by a uniform dispersive slab swept from $1-\eta_{\max}$ to $1+\eta_{\max}$; **OQ 18** asks for rigorous causality/sum-rule derivations of delay-bandwidth limits for generic structures.
- Paywalled design papers noted only from metadata/abstracts (not quoted internally): Shao et al., *ACS Photonics* 11, 1753 (2024) (`doi:10.1021/acsphotonics.4c00086`, cited as Ref. [644] in `2503.00519`) and Shao et al., *Laser Photonics Rev.* (2026) (`doi:10.1002/lpor.202502414`).

**Conclusion:** No published work derives a rigorous bandwidth bound for transversely inhomogeneous volumetric metalens–spaceplate devices.

---

## 2. Mathematical Setup & Operator Inequalities

Consider a passive, linear, time-invariant, non-magnetic ($\mu = \mu_0$), reciprocal ($\boldsymbol{\varepsilon} = \boldsymbol{\varepsilon}^T$) dielectric device in air ($\varepsilon_0, \mu_0$) occupying $\Omega = [-D/2, D/2]^{d-1} \times [0, L]$ ($d=2$ scalar TM with $\mathbf{E} = E_x(y,z)\hat{\mathbf{x}}$; or $d=3$ vector Maxwell), with continuous operation band $[\omega_1, \omega_2]$, center frequency $\omega_c = (\omega_1+\omega_2)/2$, bandwidth $\Delta\omega = \omega_2 - \omega_1$, center wavelength $\lambda_c = 2\pi c/\omega_c$, and fractional bandwidth $b \equiv \Delta\omega/\omega_c \in (0, 2)$.

Let $\mathcal{V}_{\mathrm{in}}$ be the fixed $K$-dimensional subspace of flux-normalized accepted input modes (with isometric basis $V \in \mathbb{C}^{N_p \times K}$), and let $T(\omega) = T_{RL}(\omega) V : \mathcal{V}_{\mathrm{in}} \to \mathcal{H}_{\mathrm{out}}$ be the transmission operator to the output aperture. The exact non-paraxial reference operator is
$$U_{\mathrm{ref}}(\omega) = P_{RL}(\omega) L_F(\omega),$$
where in angular spectrum $P_{RL}(k_\perp; \omega) = \exp\!\left(+i RL\sqrt{(\omega/c)^2 - \|k_\perp\|^2}\right)$ and in position space
$$L_F(\mathbf{r}_\perp; \omega) = \exp\!\left(-i \frac{\omega}{c}\operatorname{sgn}(F)\left(\sqrt{F^2 + \|\mathbf{r}_\perp\|^2} - |F|\right)\right)$$
(with $L_\infty \equiv I$ for a pure spaceplate, and $F > 0$ converging, $F < 0$ diverging; the paraxial Fresnel limit replaces $\sqrt{F^2+r^2}-F \to r^2/(2F)$ and $\sqrt{k_0^2 - k_\perp^2} \to k_0 - k_\perp^2/(2k_0)$).

The performance specification requires that for every $\omega \in [\omega_1,\omega_2]$, there exists $\alpha(\omega) = |\alpha(\omega)|e^{i\phi_0(\omega)} \in \mathbb{C}$ such that:
$$\|T(\omega) - \alpha(\omega) U_{\mathrm{ref}}(\omega)\|_{\mathrm{op}} \le \varepsilon, \qquad \sigma_{\min}(T(\omega)) \ge \sqrt{\eta}. \tag{1}$$
Here $U_{\mathrm{ref}}$ denotes $U_{\mathrm{ref}}(\omega)|_{\mathcal{V}_{\mathrm{in}}}$, with singular values $s_{\min}(\omega) \le \sigma_j(U_{\mathrm{ref}}(\omega)) \le s_{\max}(\omega) \le 1$.

### Lemma 1 (Common-Amplitude Bounds, Phase Tolerance, and Generalized Li–Hsu Feasibility)
Assume (1) holds and $\|T(\omega)\|_{\mathrm{op}} \le 1$ (passivity). Then for every $\omega \in [\omega_1,\omega_2]$:
1. $|\alpha(\omega)|$ satisfies
   $$\frac{\sqrt{\eta} - \varepsilon}{s_{\max}(\omega)} \le |\alpha(\omega)| \le \frac{1 + \varepsilon}{s_{\min}(\omega)}, \tag{2}$$
   which yields the necessary monochromatic feasibility condition (generalizing Li & Hsu 2023 Eq. (4)):
   $$\sqrt{\eta} \le \frac{s_{\min}(\omega)}{s_{\max}(\omega)}(1 + \varepsilon) + \varepsilon. \tag{3}$$
2. If $s_{\min}(\omega) = s_{\max}(\omega) = 1$ (isometric reference on $\mathcal{V}_{\mathrm{in}}$, i.e., negligible vignetting and propagating exit angles) and $\varepsilon < \sqrt{\eta}/2$, write $T(\omega) = \alpha(\omega) U_{\mathrm{ref}}(\omega)(I + \Delta(\omega))$ with $\|\Delta(\omega)\|_{\mathrm{op}} \le \rho \equiv \varepsilon/(\sqrt{\eta}-\varepsilon) < 1$. Every eigenvalue $\lambda_j$ of $I+\Delta(\omega)$ satisfies $|\lambda_j - 1| \le \rho$, so $|\arg\lambda_j| \le \delta_\phi(\varepsilon,\eta) \equiv \arcsin\rho < \pi/2$, and hence
   $$\left|\arg\det T(\omega) - \left[K\phi_0(\omega) + \arg\det U_{\mathrm{ref}}(\omega)\right]\right| \le K\,\delta_\phi(\varepsilon,\eta). \tag{4}$$
   (When $s_{\min} < 1$, replace $\rho$ by $\varepsilon s_{\max}/[s_{\min}(\sqrt{\eta}-\varepsilon)]$ provided this ratio is $< 1$.)

**Proof.** For any unit $u \in \mathcal{V}_{\mathrm{in}}$, $\sqrt{\eta} \le \|Tu\| \le |\alpha|\|U_{\mathrm{ref}}u\| + \varepsilon \le |\alpha|s_{\max}+\varepsilon$ and $|\alpha|s_{\min} - \varepsilon \le \|Tu\| \le 1$, giving (2) and (3). For (4), $\Delta = \alpha^{-1} U_{\mathrm{ref}}^{-1}(T - \alpha U_{\mathrm{ref}})$ has $\|\Delta\|_{\mathrm{op}} \le \varepsilon/(|\alpha|s_{\min}) \le \varepsilon s_{\max}/[s_{\min}(\sqrt{\eta}-\varepsilon)]$. Every eigenvalue of $I+\Delta$ lies in the closed disk $\overline{B(1,\rho)}$ excluding $0$, whose maximal argument magnitude is $\arcsin\rho$; summing over $K$ eigenvalues gives (4). $\square$

*Unwrapped branch check:* Because $\delta_\phi < \pi/2$ and $T(\omega), U_{\mathrm{ref}}(\omega)$ are continuous on $[\omega_1,\omega_2]$, $\phi_0(\omega)$ can be chosen continuously so that (4) holds for the **unwrapped** continuous arguments (zero $2\pi$-wrapping ambiguity). Note that in the exact target limit $\varepsilon = 0$, $\delta_\phi = 0$.

---

## 3. Core Exact Lemmas (Reciprocity, Dispersive DtN Pole Count, Causality, and Reflection Delay)

### Lemma 2 (Exact Reciprocal Unitary Determinant Identity)
Let $S(\omega) = \begin{pmatrix} R_L & T_{LR} \\ T_{RL} & R_R \end{pmatrix} \in \mathbb{C}^{2N_p \times 2N_p}$ be any unitary ($S^\dagger S = I$) and reciprocal ($S = P S^T P$, where $P = \mathrm{diag}(P_0, P_0)$ flips transverse wavevector $k_\perp \mapsto -k_\perp$, $P_0^2 = I, P_0 = P_0^T$) scattering matrix. Then at every frequency where $\det T_{RL}(\omega) \ne 0$:
$$\det S(\omega) = (-1)^{N_p} \frac{\det T_{RL}(\omega)}{\det T_{RL}^\dagger(\omega)} = (-1)^{N_p} e^{2i\arg\det T_{RL}(\omega)}, \qquad \frac{d}{d\omega}\arg\det T_{RL}(\omega) = \frac{1}{2}\operatorname{Tr} Q(\omega), \tag{5}$$
where $Q(\omega) = -i S^\dagger(\omega) S'(\omega)$ is the Wigner–Smith time-delay matrix. Crucially, (5) holds **regardless** of $R_L, R_R$ and **regardless** of how small $\sigma_{\min}(T_{RL})$ is.

**Proof.** Let $\tilde{S} = P S$, so $\tilde{S}$ is symmetric unitary ($\tilde{S}^T = \tilde{S}$, $\tilde{S}^\dagger\tilde{S} = I$) and $\det\tilde{S} = (\det P)\det S = (\det P_0)^2\det S = \det S$ (with $P = \mathrm{diag}(P_0,P_0)$). Writing $\tilde{S} = \begin{pmatrix}\tilde{R}_L & \tilde{T}^T \\ \tilde{T} & \tilde{R}_R\end{pmatrix}$ where $\tilde{T} = P_0 T_{RL}$, unitarity gives $\tilde{R}_L^\dagger\tilde{R}_L + \tilde{T}^\dagger\tilde{T} = I$ and $\tilde{R}_L^\dagger\tilde{T}^T + \tilde{T}^\dagger\tilde{R}_R = 0$. Therefore:
$$\begin{pmatrix} I & 0 \\ \tilde{R}_L^\dagger & \tilde{T}^\dagger \end{pmatrix} \begin{pmatrix} \tilde{R}_L & \tilde{T}^T \\ \tilde{T} & \tilde{R}_R \end{pmatrix} = \begin{pmatrix} \tilde{R}_L & \tilde{T}^T \\ I & 0 \end{pmatrix}.$$
Taking determinants yields $\det(\tilde{T}^\dagger)\det\tilde{S} = (-1)^{N_p}\det(\tilde{T}^T) = (-1)^{N_p}\det\tilde{T}$. Since $\det\tilde{T} = \det(P_0)\det T_{RL}$ and $\det P_0 = \pm 1$ is real, $\det P_0/\det P_0^* = 1$, giving (5). Differentiating $\ln\det S = i\arg\det S$ yields $\operatorname{Tr}(Q) = -i\operatorname{Tr}(S^\dagger S') = -i\frac{d}{d\omega}\ln\det S = 2\frac{d}{d\omega}\arg\det T_{RL}$. $\square$

---

### Lemma 3 (Exact Dispersive DtN / Spectral-Shift Pole-Count Bound)
Consider a passive, reciprocal, lossless (on $[\omega_1,\omega_2]$), non-magnetic dielectric with $\varepsilon_r(\mathbf{r},\omega)$ real and satisfying $\varepsilon_{\min} \le \varepsilon_r(\mathbf{r},\omega) \le \varepsilon_{\max}$ for all $\mathbf{r} \in \Omega$ and $\omega \in [\omega_1,\omega_2]$, with causal high-frequency limit $\varepsilon_r(\mathbf{r},\omega)\to 1$ as $|\omega|\to\infty$ (allowing arbitrary Lorentz/Drude poles outside $[\omega_1,\omega_2]$). Assume periodic transverse boundary conditions on $[-W/2, W/2]^{d-1}$ with thickness $L$ along $z \in [0,L]$ and air outside. Let $P(\omega) = \{\mathbf{m}\in\mathbb{Z}^{d-1}: \|k_{\perp,\mathbf{m}}\| < \omega/c\}$ (cardinality $N_p(\omega)$ per side), $E(\omega) = \mathbb{Z}^{d-1}\setminus P(\omega)$, and $k_{z,\mathbf{m}} = \sqrt{(\omega/c)^2 - \|k_{\perp,\mathbf{m}}\|^2}$, $\kappa_{\mathbf{m}} = \sqrt{\|k_{\perp,\mathbf{m}}\|^2 - (\omega/c)^2}$.

**Part (a) — 2D TM ($E_x(y,z)$, arbitrary sign of $\varepsilon_{\min}$ allowed):**
Let $\Lambda(\omega)$ be the outward Dirichlet-to-Neumann (DtN) operator of $(-\nabla^2 - \frac{\omega^2}{c^2}\varepsilon_r(\mathbf{r},\omega))u = 0$ on $\Gamma = \{z=0\}\cup\{z=L\}$. Define $M(\omega) \equiv -\Lambda(\omega) - \Pi_E \mathcal{K}_E(\omega)\Pi_E$ and its Schur complement onto $P(\omega)$, $M_{\mathrm{eff}}(\omega) = M_{PP} - M_{PE} M_{EE}^{-1} M_{EP}$, and $H_{\mathrm{eff}}(\omega) = K_z^{-1/2} M_{\mathrm{eff}}(\omega) K_z^{-1/2}$. Then:
1. $S(\omega) = (I - i H_{\mathrm{eff}}(\omega))^{-1}(I + i H_{\mathrm{eff}}(\omega))$.
2. By Herglotz passivity, $\omega\varepsilon_r(\omega) = \omega - a_0/\omega + \int_0^\infty \frac{\omega}{\xi^2-\omega^2}\,d\mu(\xi)$ with $a_0 \ge 0, d\mu \ge 0$, so in any transparency window $[\omega_1,\omega_2]$:
   $$\frac{\partial(\omega\varepsilon_r)}{\partial\omega} \ge 1, \qquad \frac{\partial(\omega^2\varepsilon_r)}{\partial\omega} = \omega\varepsilon_r + \omega\frac{\partial(\omega\varepsilon_r)}{\partial\omega} \ge 2\omega > 0 \quad (\text{since } \frac{\partial}{\partial\omega}\frac{\omega^2}{\xi^2-\omega^2} = \frac{2\omega\xi^2}{(\xi^2-\omega^2)^2} > 0). \tag{6}$$
   Consequently, differentiating $(-\nabla^2 - k_0^2\varepsilon_r)u = 0$ at fixed boundary trace $g$ gives
   $$g^\dagger(-\Lambda'(\omega))g = \frac{1}{c^2}\int_\Omega \frac{\partial(\omega^2\varepsilon_r)}{\partial\omega}|u|^2\,dA \ge \frac{2\omega}{c^2}\int_\Omega |u|^2\,dA > 0. \tag{7}$$
   Combined with $\frac{d}{d\omega}(-\kappa_m) = +\frac{\omega}{c^2\kappa_m} > 0$, we have $M'(\omega) \succ 0$ and (by the Schur-complement derivative formula $M_{\mathrm{eff}}' = [I,-M_{PE}M_{EE}^{-1}] M' [I,-M_{PE}M_{EE}^{-1}]^\dagger$) $M_{\mathrm{eff}}'(\omega) \succ 0$ strictly between poles.
3. Every pole $\omega_m$ of $M_{\mathrm{eff}}(\omega)$ occurs when the self-adjoint evanescent-extended operator $A_{\mathrm{ext}}(\omega)$ with quadratic form
   $$q_\omega(u) = \int_\Omega \left(|\nabla u|^2 - \frac{\omega^2}{c^2}\varepsilon_r(\mathbf{r},\omega)|u|^2\right)dA + \sum_{m\in E(\omega)} \kappa_m(\omega)(|u_m(0)|^2 + |u_m(L)|^2) \quad (u|_P = 0)$$
   has an eigenvalue crossing $0$ downward ($\partial_\omega q_\omega(u) < 0$), yielding a **positive semidefinite** residue $(\omega_m-\omega)^{-1}R_m$ ($R_m \succeq 0$, rank $\le$ multiplicity).
4. Between consecutive Wood anomalies $\nu_r < \nu_{r+1}$, define the integer winding function $W(\omega) = \frac{1}{2\pi}\left(\sum_{j=1}^{2N_p}\tilde\theta_j(\omega) - \sum_{j=1}^{2N_p}2\arctan\tilde h_j(\omega)\right)$, where $e^{i\tilde\theta_j}$ and $\tilde h_j$ are eigenvalues of $S$ and $H_{\mathrm{eff}}$. Since $K_z \succ 0$, by Sylvester's law of inertia $H_{\mathrm{eff}}$ has the exact same pole multiplicities and positive residue signs as $M_{\mathrm{eff}}$; across each pole of rank $r_m$, $r_m$ eigenvalues $\tilde h_j$ jump from $+\infty$ to $-\infty$ while $\tilde\theta_j$ increases smoothly across $\pi$, so $W$ jumps by exactly $+r_m$ (and stays constant between poles, even if $\tilde h_j$ is non-monotone due to $K_z(\omega)$).
5. Across any Wood anomaly $\nu_r$ where $\Delta N_p$ modes (degenerate or non-degenerate; $2\Delta N_p$ port channels) transition from $E$ to $P$: adding the $2\Delta N_p$ Dirichlet constraints $u_m(0)=u_m(L)=0$ decreases $N_-(A_{\mathrm{ext}})$ by at most $2\Delta N_p$ (Cauchy interlacing); and $S_{11}(\nu_r^+)=S_{11}(\nu_r^-)$ continuously while the $2\Delta N_p$ new channels enter at $e^{i\theta} = \pm 1$ (contributing at most $+2\Delta N_p$ to $W$ when initialized in $(-\pi,\pi]$). Comparing $q_{\omega_2}(u) \ge \int_\Omega(|\nabla u|^2 - \frac{\omega_2^2\varepsilon_{\max}}{c^2}|u|^2)dA$ (Neumann on $z=0,L$) and restricting $q_{\omega_1}$ to $H_0^1(\Omega)$ (Dirichlet on $z=0,L$, killing all boundary terms) gives:
   $$\arg\det S(\omega_2) - \arg\det S(\omega_1) \le 2\pi\!\left[N_N\!\left(\frac{\omega_2\sqrt{\varepsilon_{\max}}}{c}\right) - N_D\!\left(\frac{\omega_1\sqrt{\max(0,\varepsilon_{\min})}}{c}\right) + 5N_p(\omega_2) - 3N_p(\omega_1)\right]. \tag{8}$$
   Here $N_D(k)$ and $N_N(k)$ are the exact empty-box periodic-transverse Dirichlet/Neumann eigenvalue counts of $\Omega$ with eigenvalues $(2\pi/W)^2\|\mathbf{m}\|^2 + (\pi p/L)^2 \le k^2$ ($p\ge 1$ for $N_D$, $p\ge 0$ for $N_N$; note $N_N(k)-N_D(k)=N_p(ck)$).

**Part (b) — Exact 1D Specialization (Proof of Tucker's Limit):**
For a 1D slab ($N_p = 1$, $E = \emptyset$, no Wood anomalies), $H(\omega) = -k_0^{-1}\Lambda(\omega)$ satisfies
$$g^\dagger H'(\omega) g = \frac{c}{\omega^2}\int_0^L |u'|^2\,dz + \frac{1}{c}\int_0^L \frac{\partial(\omega\varepsilon_r)}{\partial\omega}|u|^2\,dz > 0$$
strictly, $A_{\mathrm{ext}}$ is pure Dirichlet, and combining (5) with (8) (with $N_D$ instead of $N_N$ and $2$ instead of $5N_p-3N_p$) yields for **any** 1D passive lossless inhomogeneous, arbitrarily causal-dispersive slab on $[0,L]$:
$$\phi_t(\omega_2) - \phi_t(\omega_1) \le \pi\!\left[N_D\!\left(\frac{\omega_2 n_{\max}}{c}\right) - N_D\!\left(\frac{\omega_1 n_{\min}}{c}\right) + 2\right] \le \frac{L}{c}\left(n_{\max}\omega_2 - n_{\min}\omega_1\right) + 3\pi, \tag{9}$$
where $n_{\max} = \sqrt{\max(0,\varepsilon_{\max})}$, $n_{\min} = \sqrt{\max(0,\varepsilon_{\min})}$. This rigorously proves Tucker's limit (`arXiv:2605.24738` Eq. (224)) without group-velocity assumptions or heuristic bit-slot arguments, and matches the swept-permittivity dispersive slab example of `arXiv:2605.24738` p. 143 asymptotically to factor $1.000$ in the small-contrast limit $\eta_{\max} \ll 1$ (since $n_{\max}-n_{\min} = \sqrt{1+\eta_{\max}}-\sqrt{1-\eta_{\max}} = \eta_{\max} + O(\eta_{\max}^3)$). (At fixed oblique wavenumber $k_y$, replace $n_{\max}\omega_2$ by $\sqrt{n_{\max}^2\omega_2^2 - c^2 k_y^2}$ and $n_{\min}\omega_1$ by $\sqrt{\max(0, n_{\min}^2\omega_1^2 - c^2 k_y^2)}$.)

**Part (c) — 3D Vector Dielectric ($\varepsilon_{\min} > 0$, asymptotic leading-order):**
By Herglotz passivity (6), $\frac{\partial(\omega\varepsilon_r)}{\partial\omega} \ge 1$ and $\frac{\partial(\omega^2\varepsilon_r)}{\partial\omega} \ge 2\omega > 0$ pointwise on $[\omega_1,\omega_2]$ (so the stored-energy derivative of the Maxwell system remains strictly positive everywhere). For a positive dielectric $\varepsilon_r(\mathbf{r},\omega) \in [\varepsilon_{\min}, \varepsilon_{\max}]$ with $\varepsilon_{\min} > 0$, the curl-curl Rayleigh quotient on the $\varepsilon_r$-independent quotient space $H(\mathrm{curl};\Omega)/\nabla H^1(\Omega)$ satisfies
$$\omega_m^2(\varepsilon_{\max}) \le \omega_m^2(\varepsilon_r) \le \omega_m^2(\varepsilon_{\min})$$
for every positive resonant frequency ($m \ge 1$; note $\varepsilon_{\min} > 0$ is essential to exclude quasi-static surface plasmons at $\varepsilon_r < 0$, which do not occur in 2D TM because $\nabla\cdot(\varepsilon\mathbf{E})\equiv 0$). Both polarizations give $2N_p^{(3\mathrm{D})}(k) = \frac{k^2 W^2}{2\pi}(1+o(1))$ channels per side and $2N_D^{(3\mathrm{D})}(k) = \frac{k^3 W^2 L}{3\pi^2}(1+O(1/kL))$ interior modes, so the polarization factor of $2$ cancels in the bulk Weyl ratio $\pi N_D/N_p$ (exact leading constant $2/3$!) when both polarizations are controlled (if only one polarization is constrained and cross-polarization is unrestricted, the RHS picks up a factor of $2$). Note that unlike Parts (a)–(b), the 3D vector boundary-trace / Wood-anomaly edge constant is **not** explicitly bounded here and is written asymptotically as $O(\pi)$. $\square$

---

### Lemma 4 (Full-Maxwell Causal Chord-Length Bound on the Common Delay $\tau_0(\omega)$)
Consider any passive lossless reciprocal linear dielectric occupying $\Omega = [-D/2,D/2]^{d-1}\times[0,L]$ in infinite air $\mathbb{R}^{d-1}\times[0,L]$ (so side-wall flux at $|\mathbf{r}_\perp|\to\infty$ vanishes identically).

1. **Exact Wigner–Smith decomposition:** Differentiating $(-\nabla^2 - k_0^2\varepsilon_r)E = 0$ with respect to $\omega$ and integrating by parts over $\mathbb{R}^{d-1}\times[0,L]$ yields (for 2D TM; analogous vector identity in 3D):
   $$a^\dagger Q(\omega) a = \underbrace{\frac{1}{2c^2 P_{\mathrm{in}}}\int_{\mathbb{R}^{d-1}\times[0,L]} \frac{\partial(\omega^2\varepsilon_r)}{\partial\omega}|E|^2\,dA + \sum_{m\in E}\frac{\omega}{2c^2\kappa_m}|c_m|^2}_{=\,a^\dagger Q_+(\omega)a \;\ge\; 0} + \underbrace{\sum_{m\in P}\frac{\omega}{c^2 k_{z,m}^2}\operatorname{Im}(a_m b_m^*)}_{=\,a^\dagger Q_{\mathrm{bdry}}(\omega)a}, \tag{10}$$
   where $Q_{\mathrm{bdry}} = \frac{1}{2i}(S^\dagger \mathcal{D} - \mathcal{D} S)$ with $\mathcal{D} = \mathrm{diag}(\omega/(c^2 k_{z,m}^2))$, and the interior integral equals the total time-averaged stored energy $U_{\mathrm{slab}}/P_{\mathrm{in}}$ (in 3D: $\frac{1}{4}\int(\varepsilon_0\frac{\partial(\omega\varepsilon_r)}{\partial\omega}|\mathbf{E}|^2 + \mu_0|\mathbf{H}|^2)\,dV / P_{\mathrm{in}}$).
2. **Pointwise energy-velocity bound:** By Herglotz passivity ($\frac{\partial(\omega\varepsilon_r)}{\partial\omega}\ge 1$, $\mu=\mu_0$), AM–GM, and Lagrange's identity $|\mathbf{E}\times\mathbf{H}^*|\le|\mathbf{E}||\mathbf{H}|$:
   $$u(\mathbf{r},\omega) \ge \frac{1}{4}(\varepsilon_0|\mathbf{E}|^2 + \mu_0|\mathbf{H}|^2) \ge \frac{1}{2c}|\mathbf{E}||\mathbf{H}| \ge \frac{1}{c}\cdot\frac{1}{2}|\operatorname{Re}(\mathbf{E}\times\mathbf{H}^*)| = \frac{1}{c}|\mathbf{S}(\mathbf{r},\omega)|. \tag{11}$$
3. **Lipschitz-cutoff Poynting chord-length bound:** For a localized input wavepacket $a$ centered at $\mathbf{r}_{\perp,0}$ (shifted to the origin) with angle $\theta_{\mathrm{in}}$ whose reference output is centered at $\Delta\mathbf{r}_\perp = RL\tan\theta_{\mathrm{out}}\,\hat{\mathbf{e}}$ (where $\sin\theta_{\mathrm{out}} = \sin\theta_{\mathrm{in}} - \operatorname{sgn}(F)\frac{y_0}{\sqrt{F^2+y_0^2}}$ in 2D, and $\Delta r_\parallel = |\Delta\mathbf{r}_\perp| \ge 0$), let $f(\mathbf{r}_\perp)$ be a $C^1$-smoothed **one-sided ramp** version of $\min(\max(r_\parallel, 0), M_f)$ with $M_f \equiv |\Delta\mathbf{r}_\perp|$, $0 \le f \le M_f$, and $0 \le f' \le 1$ (smoothed at corners on scale $\ell_s = \sqrt{L\lambda_c}$). Since $\nabla\cdot\mathbf{S} = 0$:
   - $\int_{\mathbb{R}^{d-1}\times[0,L]} S_z\,dV = L\,P_{\mathrm{trans}} \ge \eta L P_{\mathrm{in}}$,
   - $\left|\int_{\mathbb{R}^{d-1}\times[0,L]} f' S_\parallel\,dV\right| = \left|\int_{z=L} f S_z - \int_{z=0} f S_z\right| \ge \eta P_{\mathrm{in}}\,|\Delta\mathbf{r}_\perp| - \delta_{\mathrm{err}}$.
   (Notice that because $f \ge 0$, the reflected-power term $-\int_{z=0} f S_z^{\mathrm{refl}}\,dS$ equals $\frac{1}{2\omega\mu_0}\big[\|\sqrt{f}\,\phi\|_2^2 + \operatorname{Re}\langle \phi, K_z^{-1/2}[f, K_z^{1/2}]\phi\rangle\big]$ where $\phi = K_z^{1/2} E_x^{\mathrm{refl}}$, and the symmetrized commutator $\frac{1}{2}(K_z^{-1/2} f K_z^{1/2} + K_z^{1/2} f K_z^{-1/2}) - f$ cancels $f'$ and leaves only $O(f''/(k_0^2\cos^4\theta_{\mathrm{refl}}))$, eliminating the naive $(2\eta-1)$ reflection penalty for reflected angles bounded away from grazing! Evaluating the front plane at $z = -\delta$ suppresses evanescent cross-terms exponentially at cost $\delta/c$.)
   By the vector triangle inequality in $\mathbb{R}^2$, $\int |\mathbf{S}|\,dV \ge \sqrt{(\int f' S_\parallel)^2 + (\int S_z)^2}$, so using $a^\dagger Q a = \eta \tau_T + (1-\eta)\tau_R$ and $a^\dagger Q_+ a = U_{\mathrm{slab}}/P_{\mathrm{in}}$:
   $$\eta\,\tau_T(y_0,\theta_{\mathrm{in}}) + (1-\eta)\,\tau_R(y_0,\theta_{\mathrm{in}}) \ge \frac{\eta L}{c}\sqrt{1 + R^2\tan^2\theta_{\mathrm{out}}} - \delta_\tau. \tag{12}$$
   In particular, **at $\eta = 1$** (for any $\varepsilon \in [0, 1/2)$), passivity forces $\|Tv\| = 1$ and $Rv = 0$ identically, so the $(1-\eta)\tau_R$ term vanishes identically and $\tau_T(y_0,\theta_{\mathrm{in}}) \ge \frac{L}{c}\sqrt{1 + R^2\tan^2\theta_{\mathrm{out}}} - O(1/(\omega\cos^2\theta_{\mathrm{in}}))$. *(Warning: for $\eta < 1$, (12) alone cannot lower-bound $\tau_T$ pointwise because $(1-\eta)\tau_R$ can absorb $U_{\mathrm{slab}}$ via a reflective cavity on a single grazing ray; Part 5 below closes the $\eta < 1$ case rigorously via band-integrated causality without involving $\tau_R$!)*
4. **Master lower bound on $\tau_0(\omega)$ ($\eta = 1$, pointwise in $\omega$):** The reference group delay of ray $(y_0,\theta_{\mathrm{in}})$ through $U_{\mathrm{ref}} = P_{RL} L_F$ is
   $$\tau_{\mathrm{ref}}(y_0,\theta_{\mathrm{in}}) = \frac{RL}{c\cos\theta_{\mathrm{out}}} - \operatorname{sgn}(F)\frac{\sqrt{F^2+y_0^2}-|F|}{c}. \tag{13}$$
   At $\eta = 1$, since $\tau_T = \tau_0(\omega) + \tau_{\mathrm{ref}}$ on accepted modes, maximizing over all accepted rays $(y_0,\theta_{\mathrm{in}})\in\mathcal{A}$ gives:
   $$\tau_0(\omega) \ge \max_{(y_0,\theta_{\mathrm{in}})\in\mathcal{A}} \left[\frac{L}{c}\sqrt{1 + R^2\tan^2\theta_{\mathrm{out}}} - \frac{RL}{c\cos\theta_{\mathrm{out}}} + \operatorname{sgn}(F)\frac{\sqrt{F^2+y_0^2}-|F|}{c}\right] - \delta_\tau. \tag{14}$$
5. **Sub-band band-integrated causal chord-delay bound for arbitrary $\eta \in (0, 1]$ (no $\tau_R$ loophole!):** For $L \gg R\lambda_c/\cos^4\theta_{\max}$ (with $\cos\theta_{\max} = \min(\cos\theta_{\mathrm{in}}, \cos\theta_{\mathrm{out}}) > 0$) and tolerance parameter $\delta \in (0, 1)$ satisfying $\varepsilon < \frac{1-\delta}{2-\delta}\sqrt{\eta}$, partition $[\omega_1,\omega_2]$ into $M_{\mathrm{sub}} = \max(2, \lceil 2b/\Delta b\rceil - 1)$ overlapping sub-bands of width $\Delta\omega_{\mathrm{sub}} = 2h = \Delta b\,\omega_c$ ($h = \Delta\omega/(M_{\mathrm{sub}}+1)$, centers $c_m = \omega_1 + mh$) with half-step shifted windows $w_m(\omega) = \cos^2(\frac{\pi(\omega-c_m)}{2h})\mathbf{1}_{|\omega-c_m|\le h}$: by $\sin^2+\cos^2=1$, $W_{\mathrm{tot}}(\omega) \equiv \sum_{m=1}^{M_{\mathrm{sub}}} w_m(\omega)$ satisfies $0 \le W_{\mathrm{tot}} \le 1$, $W_{\mathrm{tot}} \equiv 1$ on $[\omega_1+h, \omega_2-h]$, $\int W_{\mathrm{tot}}\,d\omega = \frac{M_{\mathrm{sub}}}{M_{\mathrm{sub}}+1}\Delta\omega$, and $\int |W_{\mathrm{tot}}'|\,d\omega = 2$ (independent of $M_{\mathrm{sub}}$!). On each sub-band $m$, choose $\Delta b = \frac{\delta}{2\pi}\cos^2\theta_{\max}\sqrt{\lambda_c/(RL)}$ and fix a localized, $\omega$-independent normalized input Gaussian wavepacket $v_m$ centered at $(y_0, z=0)$ with waist $w_0 = \sqrt{RL\lambda_m}$ (truncated at $4w_0$) and output wavepacket $u_{\mathrm{out},m} = U_{\mathrm{ref}}(c_m) v_m$ centered at $(y_0+\Delta r_\perp, z=L)$. Then:
   - Across every sub-band, the lateral walkoff drift and metalens tilt shift stay $\ll 1/w_0$, giving $|\langle u_{\mathrm{out},m}, U_{\mathrm{ref}}(\omega) v_m\rangle| \ge 1 - \delta$ (verified numerically to $0.999966\text{--}0.999997$ at $R=100, \delta=0.05$ for both pure spaceplate and metalens across $\sin\theta = 0.5, 0.9$ and $L/\lambda_c = 10^4, 10^6, 10^8$; note that a *single* full-band pair would collapse to overlap $0$ as $L$ grows!);
   - The minimum Euclidean separation between supports is $d_{\min,m} = \sqrt{L^2 + \max(0, |\Delta r_\perp| - 8w_0)^2} \ge L\sqrt{1+R^2\tan^2\theta_{\mathrm{out}}} - 8w_0$, with $8w_0/L \le 8\sqrt{R\lambda_1/L}$.
   By strict relativistic causality ($\varepsilon_r(\mathbf{r},\omega)\to 1$ as $|\omega|\to\infty$), $h_m(\omega) \equiv e^{-i\omega d_{\min,m}/c}\langle u_{\mathrm{out},m}, T_{RL}(\omega) v_m\rangle \in H^\infty(\mathbb{C}_+)$ satisfies $|h_m| \le 1$ on $\mathbb{R}$ and $|h_m| \ge h_{\min} \equiv (1-\delta)(\sqrt{\eta}-\varepsilon)-\varepsilon$ on $[c_m-h, c_m+h]$. Rescaling $[c_m-h, c_m+h]\mapsto[0,1]$, factoring $h_m = B S O$ with $u = \ln|h_m| \le 0$, splitting $u = u_{\mathrm{in}} + u_{\mathrm{out}}$ ($u_{\mathrm{in}} = u\mathbf{1}_{[0,1]} \in L^\infty\cap L^2$, $u_{\mathrm{out}} = u\mathbf{1}_{\mathbb{R}\setminus[0,1]} \le 0$), and integrating against $w_m$:
   - $\int w_m\,d\phi_{BS} \ge 0$;
   - $\int w_m(x)(H[u_{\mathrm{out}}])'(x)\,dx = \frac{1}{\pi}\int w_m(x)\int_{\mathbb{R}\setminus[0,1]}\frac{-u(y)}{(x-y)^2}\,dy\,dx \ge 0$;
   - $\int w_m(x)(H[u_{\mathrm{in}}])'(x)\,dx = -\langle w_m', H[u_{\mathrm{in}}]\rangle = \langle H[w_m'], u_{\mathrm{in}}\rangle \ge -\frac{C_w}{2}\ln(h_{\min}^{-2}) = -C_w\ln(1/h_{\min})$,
   where $C_w \equiv \int_0^1 \max(0, H[\sin^2(\pi\cdot)](y))\,dy = 1.322226$ (and $\int_0^1 H[\sin^2(\pi\cdot)] = I_{\mathrm{out}}/\pi = 0.77593$). Since $\arg h_m = -\omega d_{\min,m}/c + \phi_0 + \arg\langle u_{\mathrm{out},m}, U_{\mathrm{ref}} v_m\rangle + \phi_{\mathrm{err},h,m}$ with $|\phi_{\mathrm{err},h,m}| \le \delta_{\phi,h} \equiv \arcsin\!\big(\frac{\varepsilon}{(1-\delta)(\sqrt{\eta}-\varepsilon)}\big)$ (no $|h_m|^2$ weight, so **zero `TV` term**!), summing over $m=1,\dots,M_{\mathrm{sub}}$ yields for **all $\eta \in (0, 1]$** (zero $\tau_R$ assumption!):
   $$\int_{\omega_1}^{\omega_2} W_{\mathrm{tot}}(\omega)\,\phi_0'(\omega)\,d\omega \ge \int_{\omega_1}^{\omega_2} W_{\mathrm{tot}}(\omega)\!\left(\frac{L}{c}\sqrt{1+R^2\tan^2\theta_{\mathrm{out}}} - \tau_{\mathrm{ref}}(y_0,\theta_{\mathrm{in}}) - \frac{8w_0}{c}\right)d\omega - M_{\mathrm{sub}}\!\left(C_w\ln\frac{1}{h_{\min}} + 2\delta_{\phi,h}\right). \tag{14'}$$
   Because $M_{\mathrm{sub}} = O\big(\frac{b}{\delta}\cos^{-2}\theta_{\max}\sqrt{RL/\lambda_c}\big)$ while the bulk phase is $\Theta(b\,RL/\lambda_c)$, the summed sub-band penalty and the $8w_0/c$ margin both vanish relative to the bulk term as $O\big(\sqrt{\lambda_c/(RL)}\big) \to 0$ when $L \gg R\lambda_c/\cos^4\theta_{\max}$!

**Key Special Cases & Exact Monotonicity Theorem:**
- **Pure lens ($R = 1, F > 0, \theta_{\mathrm{in}} = 0$):** At $y_0 = R_a = D/2$, $\tan\theta_{\mathrm{out}} = -R_a/F$ and $\sec\theta_{\mathrm{out}} = \sqrt{F^2+R_a^2}/F$, so the $L/F$ terms cancel identically:
  $$\tau_{\mathrm{dev,min}}(0) - \frac{L}{c} = \frac{\sqrt{F^2+R_a^2}-F}{c} = \frac{F}{c}\left(\frac{1}{\sqrt{1-\mathrm{NA}^2}}-1\right),$$
  **reproducing Presutti & Monticone (2020) Eq. (4) exactly to all orders in NA**.
- **Pure spaceplate ($F \to \infty$, $|\sin\theta_{\mathrm{in}}|\le\mathrm{NA}$):**
  $$\tau_0(\omega) \ge \frac{L}{c}\left[\sqrt{1 + R^2\tan^2\theta_m} - R\sec\theta_m\right] \xrightarrow{R\gg 1} -\frac{RL}{c}\frac{\cos\theta_m}{1+\sin\theta_m},$$
  so even with completely free $\alpha(\omega)$, the normal-incidence ray must satisfy $\tau_{\mathrm{dev}}(0) \ge \frac{RL}{c}\frac{1+\sin\theta_m-\cos\theta_m}{1+\sin\theta_m}$ (e.g., $\ge \frac{2}{3}RL/c$ at $\mathrm{NA}=0.8$), matching Shastri–Monticone's $v_{gx}\le c$ constraint from first-principles Maxwell energy velocity without assuming transverse invariance!
- **Focus at exit face ($RL = F > 0, \theta_{\mathrm{in}} = 0$):** The naive delay spread $|\tau_{\mathrm{ref}}(R_a)-\tau_{\mathrm{ref}}(0)| = 0$, yet (14) gives $\tau_{\mathrm{dev,min}}(y) - \frac{L}{c} = \frac{\sqrt{L^2+R_a^2}-L}{c} \approx \frac{R_a}{c}$ (for ALL $y$!), which is $2/\mathrm{NA}$ times **larger** than the pure-lens delay!
- **Strict monotonicity in $R$ ($F > 0, \theta_{\mathrm{in}} = 0$):** For $g(R) \equiv \frac{c}{L}(\tau_{\mathrm{dev,min}}(0) - \frac{L}{c}) = \max_{t\in[0,R_a/F]}\big[\sqrt{1+R^2 t^2} - 1 + (\frac{F}{L}-R)(\sqrt{1+t^2}-1)\big]$, differentiating at fixed $t>0$ gives
  $$g_t'(1) = \frac{t^2}{\sqrt{1+t^2}} - (\sqrt{1+t^2}-1) = 1 - \frac{1}{\sqrt{1+t^2}} > 0, \qquad g_t''(R) = \frac{t^2}{(1+R^2 t^2)^{3/2}} > 0.$$
  Hence $g_t'(R) > 0$ for **all** $R \ge 1$ and $t > 0$: adding space compression $R > 1$ to a converging lens **strictly increases** the minimum causal excess delay across all regimes $RL < F$, $RL = F$, and $RL > F$. $\square$

---

### Lemma 5 (Universal Causal Reflection Delay Lower Bound)
Let $r(\omega) = (r_1(\omega),\dots,r_M(\omega))^T \in H^\infty(\mathbb{C}_+; \mathbb{C}^M)$ be any causal passive vector Schur function with $\|r(\omega)\|_2 \le 1$ on $\mathbb{R}$ and $\|r(\omega)\|_2 \le \sqrt{1-\eta}$ on $[\omega_1,\omega_2]$. Let $w(\omega) = \sin^2(\pi\frac{\omega-\omega_1}{\Delta\omega})\mathbf{1}_{[\omega_1,\omega_2]}(\omega) = \psi(\omega)^2$. Then (independent of $\Delta\omega$ and of the number of poles/zeros!):
$$\int_{\omega_1}^{\omega_2} w(\omega)\operatorname{Im}\!\left[r(\omega)^\dagger r'(\omega)\right]d\omega \ge -\frac{I_{\mathrm{out}}}{2\pi}\,(1-\eta)\ln\!\frac{M}{1-\eta} - C_{\mathrm{in}}^{\mathrm{vec}}\,(1-\eta) \quad (\text{replace }(1-\eta)\ln\tfrac{M}{1-\eta}\text{ by }\tfrac{M}{e}\text{ if }\tfrac{1-\eta}{M}>\tfrac{1}{e}), \tag{15}$$
where $I_{\mathrm{out}} = \int_0^1 \sin^2(\pi x)\!\left(\frac{1}{x}+\frac{1}{1-x}\right)dx = 2.43765339$ ($I_{\mathrm{out}}/(2\pi) = 0.38796459$), and
$$C_{\mathrm{in}}^{\mathrm{vec}} = \frac{1}{8\pi}\int_0^1\int_0^1 \left(\psi(x)^2+\psi(y)^2\right)\!\left(\frac{\ln(\psi(x)/\psi(y))}{x-y}\right)^2 dx\,dy \le 12\pi \quad (\text{converged value } 0.4528).$$

**Proof.** Rescale $[\omega_1,\omega_2] \mapsto [0,1]$ (the integral is scale-invariant). Factor each nonzero component via Beurling–Nevanlinna canonical factorization $r_m = B_m S_m O_m$ (evaluated at $x+i\delta$, $\delta\to 0^+$). Every Blaschke factor $B_m$ and singular inner factor $S_m(x) = \exp(i\tau_m x + i\int \frac{1+tx}{t-x}d\sigma_m(t))$ ($\tau_m \ge 0, d\sigma_m \ge 0$) satisfies $|B_m S_m|=1$ and $\phi'_{B_m S_m}(x) \ge 0$ pointwise (since $\frac{d}{dx}\frac{1+tx}{t-x} = \frac{1+t^2}{(t-x)^2} > 0$), so dropping them only decreases the integral. For the outer part $O_m = e^{u_m + i H[u_m]}$ ($u_m = \ln|r_m| \le 0$ on $\mathbb{R}$, $\sum_m e^{2u_m} \le 1-\eta$ on $[0,1]$), $\operatorname{Im}(O_m^* O_m') = e^{2u_m}(H[u_m])'$, with $(H[u])'(x) = \frac{1}{\pi}\mathrm{P.V.}\int_{-\infty}^\infty \frac{u(x)-u(y)}{(x-y)^2}\,dy$. Split $y$ into $\mathbb{R}\setminus[0,1]$ and $[0,1]$:
- *Outer part ($y\notin[0,1]$):* Since $u_m(y)\le 0$, $\sum_m e^{2u_m(x)}(u_m(x)-u_m(y)) \ge \frac{1}{2}\sum_m p_m\ln p_m$ ($p_m=e^{2u_m(x)}$, $\sum p_m \le 1-\eta$). By Jensen's inequality on the convex function $p\ln p$, this is $\ge -\frac{1-\eta}{2}\ln\frac{M}{1-\eta}$ (for $(1-\eta)/M \le 1/e$, else $\ge -M/(2e)$). Integrating $\int_{\mathbb{R}\setminus[0,1]} (x-y)^{-2}dy = x^{-1}+(1-x)^{-1}$ against $w(x)/\pi$ gives the first term of (15).
- *Inner part ($y\in[0,1]$):* Symmetrizing $(x,y)\leftrightarrow(y,x)$ gives $\frac{1}{2\pi}\sum_m\iint_{[0,1]^2} \frac{(v_{m,x}^2-v_{m,y}^2)(\ln v_{m,x}-\ln v_{m,y} - \ln(\psi_x/\psi_y))}{(x-y)^2}\,dx\,dy$ where $v_m = \psi e^{u_m}$. Using the elementary inequality $(a^2-b^2)\ln(a/b) \ge 2(a-b)^2$ for $a,b>0$ and completing the square yields
  $$(v_x^2-v_y^2)(\ln v_x - \ln v_y - \ln\tfrac{\psi_x}{\psi_y}) \ge -\frac{1}{8}(v_x+v_y)^2\left(\ln\tfrac{\psi_x}{\psi_y}\right)^2 \ge -\frac{1}{4}(v_x^2+v_y^2)\left(\ln\tfrac{\psi_x}{\psi_y}\right)^2.$$
  Summing $\sum_m e^{2u_m} \le 1-\eta$ yields $-C_{\mathrm{in}}^{\mathrm{vec}}(1-\eta)$.
- *Elementary finiteness proof:* For $a,b>0$, $|\ln(a/b)| \le 4|a^{1/4}-b^{1/4}|/\min(a,b)^{1/4} \le 4|a-b|/(\max(a,b)^{3/4}\min(a,b)^{1/4})$, so $a^2(\frac{\ln(a/b)}{a-b})^2 \le 16\max(1, \sqrt{a/b}) \le 16(1 + b^{-1/2})$. Since $|\psi(x)-\psi(y)|\le\pi|x-y|$ and $\int_0^1 \sin(\pi y)^{-1/2}dy \le 2\int_0^{1/2}(2y)^{-1/2}dy = 2$, we get $C_{\mathrm{in}}^{\mathrm{vec}} \le \frac{16\pi^2}{4\pi}(1+2) = 12\pi$. (Direct quadrature gives $C_{\mathrm{in}}^{\mathrm{vec}} = 0.4528$.) $\square$

*(Validated numerically on 100,000 random pairs: `min(lhs - rhs_vec) = +2.115e-14`; on a single notch $|r|=e^{-0.5}$, actual = $-0.1426$ vs outer bound $-0.1427$.)*

---

## 4. Main Analytical Theorems

### Theorem 1 (Full-Aperture Volumetric Bandwidth Bound, Arbitrary Spatial Inhomogeneity & Causal Dispersion)
Let a passive, linear, reciprocal, lossless (on $[\omega_1,\omega_2]$), non-magnetic dielectric device occupy a periodic planar volume of period $W$ and thickness $L$ in air, with $\varepsilon_{\min} \le \varepsilon_r(\mathbf{r},\omega) \le \varepsilon_{\max}$ on $[\omega_1,\omega_2]$ (with $\varepsilon_{\min}>0$ required in 3D vector Maxwell; arbitrary sign allowed in 2D TM). Suppose it satisfies (1) with $\varepsilon < \sqrt{\eta}/2$ on the **full** propagating mode set ($K = N_p(\omega_1)$ in 2D, or all $2N_p$ polarizations in 3D; for fixed single input polarization in 3D with unconstrained cross-polarization, multiply the RHS by $2$). **Periodic-box condition for Lemma 4:** invoking Lemma 4 on a periodic cell $W$ (so $W$ cancels) requires matching $P_{RL}(k_\perp)$ over **continuous** Bloch wavevector $k_\perp$ (or embedding a finite aperture $D$ inside a padded cell $W > D + 2RL\tan\theta_{\max}$ so the localized wavepacket sees infinite air without periodic wrapping) — NOT merely matching discrete modes $k_{y,m} = 2\pi m/W$ at $k_{y,\mathrm{Bloch}} = 0$, where independent angle-selective cavities could achieve $\tau(0.5) = 1 + R(\sec 30^\circ - 1) = 16.47 L/c \ll 57.74 L/c$ at $R = 100$.

Define $n_{\max} = \sqrt{\max(0,\varepsilon_{\max})}$, $n_{\min} = \sqrt{\max(0,\varepsilon_{\min})}$, $\delta_\phi = \arcsin(\varepsilon/(\sqrt{\eta}-\varepsilon))$, $k_c L = 2\pi L/\lambda_c$, and let $\bar{\tau}_{\mathrm{dev,min}}/(L/c)$ be the average over accepted modes of $\tau_0^{\min} + \tau_{\mathrm{ref}}$ from Lemma 4.

**(a) Exact $\eta = 1$, $\varepsilon \in [0, 1/2)$ (arbitrary Wood anomalies in 1D & 2D TM; asymptotic leading-order in 3D):**
$$\frac{\bar{\tau}_{\mathrm{dev,min}}}{L/c}\,k_c L\,b - 2\delta_\phi \le \begin{cases} k_c L\!\left[n_{\max}(1+\tfrac{b}{2}) - n_{\min}(1-\tfrac{b}{2})\right] + 3\pi & \text{(1D, fixed } k_y=0\text{; oblique } k_y\text{: Lemma 3b)}, \\[6pt] \dfrac{\pi}{4} k_c L\!\left[n_{\max}^2(1+\tfrac{b}{2})^2 - n_{\min}^2(1-\tfrac{b}{2})^2\right] + 5\pi(1+\tfrac{b}{2}) & \text{(2D TM, exact, Wood-anomaly-safe)}, \\[6pt] \dfrac{2}{3} k_c L\!\left[n_{\max}^3(1+\tfrac{b}{2})^3 - n_{\min}^3(1-\tfrac{b}{2})^3\right] + O(\pi) & \text{(3D asymp. leading-order, }\varepsilon_{\min}>0\text{; }\times 2\text{ if 1 pol.)}. \end{cases} \tag{16}$$

**(b) General $\eta \in (0, 1)$, $0 \le \varepsilon < \frac{1-\delta}{2-\delta}\sqrt{\eta}$ (Wood-anomaly-free band, $L \gg R\lambda_c/\cos^4\theta_{\max}$):**
Applying the half-step shifted partition of unity $W_{\mathrm{tot}}(\omega) = \sum_{m=1}^{M_{\mathrm{sub}}} w_m(\omega)$ from Lemma 4(5) to both Lemma 1 Eq. (4) ($\int |W_{\mathrm{tot}}'|=2$) and Eq. (14') ($\int W_{\mathrm{tot}} = \frac{M_{\mathrm{sub}}}{M_{\mathrm{sub}}+1}\Delta\omega$, $C_w = 1.322226$, $h_{\min} = (1-\delta)(\sqrt{\eta}-\varepsilon)-\varepsilon$, $\delta_{\phi,h} = \arcsin(\varepsilon/[(1-\delta)(\sqrt{\eta}-\varepsilon)])$), and bounding $\int W_{\mathrm{tot}}\operatorname{Tr}Q \le \int\operatorname{Tr}Q_+ + \int W_{\mathrm{tot}}\operatorname{Tr}Q_{\mathrm{bdry}} \le B_S(\omega_1,\omega_2) + 2\sum_{m\in P}\ln\frac{k_{z,m}(\omega_2)}{k_{z,m}(\omega_1)}$, yields:
$$\left(\frac{\bar{\tau}_{\mathrm{dev,min}}}{L/c} - 8\sqrt{\frac{R\lambda_1}{L}}\right)k_c L\,b - \frac{M_{\mathrm{sub}}+1}{M_{\mathrm{sub}}}\!\left[M_{\mathrm{sub}}\!\left(C_w\ln\frac{1}{h_{\min}} + 2\delta_{\phi,h}\right) + 2\delta_\phi\right] \le \frac{M_{\mathrm{sub}}+1}{M_{\mathrm{sub}}}\!\left[\mathrm{RHS}_{(16)} + \frac{1}{N_p}\sum_{m\in P}\ln\frac{k_{z,m}(\omega_2)}{k_{z,m}(\omega_1)}\right]. \tag{16b}$$
(Note: $\frac{M_{\mathrm{sub}}+1}{M_{\mathrm{sub}}}\to 1$ as $L/(R\lambda_c)\to\infty$ — no asymptotic factor of $2$! — and in 2D continuum, $\frac{1}{N_p}\sum_{m\in P}\ln\frac{k_{z,m}(\omega_2)}{k_{z,m}(\omega_1)} \to \int_0^1 \frac{1}{2}\ln\frac{r^2-s^2}{1-s^2}\,ds < \infty$ with $r = \frac{1+b/2}{1-b/2}$, vanishing as $O(1/k_c L)$ relative to the bulk term!)

**Proof.** In Part (a), combine Lemma 1 (Eq. (4) on the unwrapped $\arg\det T_{RL}$), Lemma 2 (Eq. (5)), Lemma 3 (Eq. (8) divided by $2N_p(\omega_c)$ using $N_D^{(2\mathrm{D})}(k) = \frac{k^2 WL}{4\pi}(1+o(1))$, $N_p^{(2\mathrm{D})}(\omega) = \frac{\omega W}{\pi c}(1+o(1))$, $N_D^{(3\mathrm{D})}(k) = \frac{k^3 W^2 L}{6\pi^2}(1+o(1))$, $N_p^{(3\mathrm{D})}(\omega) = \frac{\omega^2 W^2}{4\pi c^2}(1+o(1))$, noting $W$ cancels identically!), and Lemma 4(4) (Eq. (14), exact pointwise at $\eta = 1$). For any modes newly opening at Wood anomalies $\nu_m \in (\omega_1,\omega_2)$ in a pure spaceplate, their positive phase integral $\int_{\nu_m}^{\omega_2}(\tau_0+\tau_{\mathrm{ref},m})\,d\omega \ge 0$ is conservatively dropped on the LHS. In Part (b), multiply the derivative of Eq. (4) by $W_{\mathrm{tot}}(\omega)$ and integrate by parts ($\int |W_{\mathrm{tot}}'|=2$, giving $-2N_p\delta_\phi$); insert Lemma 4(5) Eq. (14') for $\int W_{\mathrm{tot}}\phi_0'$; upper-bound $\int W_{\mathrm{tot}}\operatorname{Tr}Q \le B_S + 2\sum_{m\in P}\ln\frac{k_{z,m}(\omega_2)}{k_{z,m}(\omega_1)}$ using $0\le W_{\mathrm{tot}}\le 1$, $Q_+ \succeq 0$, and $|(S_{jj})_{mm}|\le 1$; divide by $N_p$ and multiply by $\frac{M_{\mathrm{sub}}+1}{M_{\mathrm{sub}}}$. $\square$

*Asymptotic ($L/\lambda_c \to \infty$, $\varepsilon=0, \eta=1$) pure-spaceplate scaling:* As $R \gg 1$, $\bar{\tau}_{\mathrm{dev,min}}/(L/c) \propto R$, so
$$b_{\max} \sim \frac{\pi(n_{\max}^2 - n_{\min}^2)}{4\,c_{2\mathrm{D}}(\mathrm{NA})\,R} \;\text{ (2D)}, \qquad b_{\max} \sim \frac{2(n_{\max}^3 - n_{\min}^3)}{3\,c_{3\mathrm{D}}(\mathrm{NA})\,R} \;\text{ (3D)},$$
where $c_{2\mathrm{D}}(\mathrm{NA}) = \frac{\arcsin(\mathrm{NA})}{\mathrm{NA}} - \frac{\sqrt{1-\mathrm{NA}^2}}{1+\mathrm{NA}}$ and $c_{3\mathrm{D}}(\mathrm{NA}) = \frac{2(1-\sqrt{1-\mathrm{NA}^2})}{\mathrm{NA}^2} - \frac{\sqrt{1-\mathrm{NA}^2}}{1+\mathrm{NA}}$ (evaluated at $\mathrm{NA}\to 1$: $c_{2\mathrm{D}}(1)=\pi/2$, $c_{3\mathrm{D}}(1)=2$). Remarkably, in 2D at full NA, $\frac{\pi(n_{\max}^2-n_{\min}^2)}{4(\pi/2)R} = \frac{n_{\max}^2-n_{\min}^2}{2R}$, which scales identically as $\eta_{\max}/R$ with **no** heuristic factor!

### Theorem 2 (Proper Subset of Accepted Modes $K < N_p$, $s_{\min}=s_{\max}=1$, $\varepsilon < \sqrt{\eta}/2$, Wood-Anomaly-Free Band)
Let $\mathcal{V}_{\mathrm{in}}$ be any $K$-dimensional subspace ($1 \le K < N_p$) spanned by **frequency-independent** orthonormal modes $v_1,\dots,v_K \in \mathbb{C}^{N_p}$ supported on propagating angles $|\sin\theta(\omega_1)| \le \sin\theta_{\max,j}$, on a band $[\omega_1,\omega_2]$ containing no Wood anomalies ($k_{z,m}(\omega_1) > 0$ for all $m \in P$). Assume $s_{\min}(\omega) = s_{\max}(\omega) = 1$, $0 \le \varepsilon < \sqrt{\eta}/2$, and set $t_j(\omega) = T_{RL}(\omega) v_j$, $u_j(\omega) = U_{\mathrm{ref}}(\omega) v_j$, $c_j(\omega) = u_j(\omega)^\dagger t_j(\omega)$, and $e_j(\omega) = t_j(\omega) - c_j(\omega) u_j(\omega) \perp u_j(\omega)$. (Note $|c_j - \alpha| \le \varepsilon$, $\|e_j\|_2 \le \varepsilon$, $|c_j|^2 \ge \eta - \varepsilon^2$, and $|\phi_{\mathrm{err},j}| \equiv |\arg c_j - \phi_0| \le \delta_\phi = \arcsin(\varepsilon/(\sqrt{\eta}-\varepsilon))$.)

Using the **left-incidence** orthonormal vectors $a_j^{(L)} = (v_j, 0)^T$ ($j=1,\dots,K$) and the window $w(\omega) = \sin^2(\pi\frac{\omega-\omega_1}{\Delta\omega})$ ($\int w\,d\omega = \Delta\omega/2$, $\int |w'|\,d\omega = 2$), since $\sum_{j=1}^K (a_j^{(L)})^\dagger Q_+ a_j^{(L)} \le \operatorname{Tr} Q_+$ and $a_j^{(L)\dagger} Q_{\mathrm{bdry}} a_j^{(L)} \ge -\frac{\sqrt{1-\eta}}{\omega\cos^2\theta_{\max,j}}$:
$$\sum_{j=1}^K \int_{\omega_1}^{\omega_2} w(\omega)\operatorname{Im}\!\left[t_j^\dagger t_j'\right]d\omega \le B_+(\omega_1,\omega_2) + \sum_{j=1}^K\left(C_{\mathrm{refl}}(N_p,\eta) + \frac{\sqrt{1-\eta}\ln(\omega_2/\omega_1)}{\cos^2\theta_{\max,j}}\right), \tag{17}$$
where $B_+(\omega_1,\omega_2) \equiv B_S(\omega_1,\omega_2) + 2\sum_{m\in P}\ln\frac{k_{z,m}(\omega_2)}{k_{z,m}(\omega_1)}$ ($B_S$ from Lemma 3; $5N_p(\omega_2)-3N_p(\omega_1) = 2N_p$ in 2D TM on a Wood-anomaly-free band) and $C_{\mathrm{refl}}(N_p,\eta)$ is the RHS magnitude of (15).

For the LHS, differentiate $t_j = c_j u_j + e_j$ (using $u_j^\dagger e_j' = -u_j'^\dagger e_j$) to obtain the exact identity:
$$\operatorname{Im}[t_j^\dagger t_j'] = |c_j|^2\big(\phi_0' + \operatorname{Im}[u_j^\dagger u_j']\big) + |c_j|^2 \phi_{\mathrm{err},j}' + \operatorname{Im}[e_j^\dagger e_j'] + 2\operatorname{Im}[e_j^\dagger c_j u_j'].$$
Integrating the phase-error term by parts gives $\int_{\omega_1}^{\omega_2} w |c_j|^2 \phi_{\mathrm{err},j}'\,d\omega = -\int_{\omega_1}^{\omega_2}(w|c_j|^2)'\phi_{\mathrm{err},j}\,d\omega \ge -\big(2 + \mathrm{TV}_{[\omega_1,\omega_2]}(|c_j|^2)\big)\delta_\phi$ (since $0\le w\le 1$, $0\le |c_j|^2\le 1$, $\int |w'|=2$). *(Caution: the $\mathrm{TV}(|c_j|^2)\,\delta_\phi$ term **cannot** be dropped to just $2\delta_\phi$: e.g., at $\eta=0.6,\varepsilon=0.2$ ($\delta_\phi=0.3555$), the quadrature-modulated scalar $a(x)=0.5(1+\eta)+0.5(1-\eta)\sin(2\pi\cdot 40x)$, $\phi_{\mathrm{err}}(x)=0.9(\varepsilon/\sqrt{a})\cos(2\pi\cdot 40x)$ satisfies $|t-\alpha u|\le 0.180 < \varepsilon$ and $|t|^2\ge\eta$ pointwise yet gives $\int w a \phi_{\mathrm{err}}' = -2.5440$ vs $-2\delta_\phi = -0.7110$, a $3.58\times$ violation, whereas $-(2+\mathrm{TV})\delta_\phi = -12.0874$ holds!)*

Dividing (17) by $K(\Delta\omega/2)$ and multiplying by $\Delta\omega$ gives **`4(N_p/K)`** times Eq. (16)'s RHS (plus $2(N_p/K)\cdot\frac{1}{N_p}\sum_{m\in P}\ln\frac{k_{z,m}(\omega_2)}{k_{z,m}(\omega_1)}$, i.e. $4\times$ when $K = N_p$: a factor $2$ from using $K$ left ports against $2N_p$ total ports in $\operatorname{Tr}Q_+$ and a factor $2$ from $\int w = \Delta\omega/2$ vs $\Delta\omega$), and **`2` times** every additive error term:
- **Case (i) — Exact target ($\varepsilon = 0$, arbitrary $\eta \in (0,1]$, arbitrary $U_{\mathrm{ref}}$):** $e_j \equiv 0$, $\phi_{\mathrm{err},j} \equiv 0$, $|c_j|^2 = |\alpha|^2 \in [\eta, 1]$. For $\tau_{\mathrm{dev},j} \ge 0$ (or for constant $|\alpha|$ without any sign condition), applying the sub-band partition $W_{\mathrm{tot}} = \sum_{m=1}^{M_{\mathrm{sub}}} w_m$ from Lemma 4(5) (for $L \gg R\lambda_c/\cos^4\theta_{\max}$; note $\frac{M_{\mathrm{sub}}+1}{M_{\mathrm{sub}}}\le 2$ gives $\le 4(N_p/K)$ on the RHS, approaching $2(N_p/K)$ as $L/(R\lambda_c)\to\infty$, with $M_{\mathrm{sub}}C_{\mathrm{refl}}(N_p,\eta)$ and $\eta M_{\mathrm{sub}}C_w\ln(1/h_{\min})$ scaling as $O(\sqrt{\lambda_c/(RL)}\ln(N_p/(1-\eta)))\to 0$ relative to the bulk term!):
  $$\eta\!\left(\frac{\bar{\tau}_{\mathrm{dev,min}}}{L/c} - 8\sqrt{\frac{R\lambda_1}{L}}\right)k_c L\,b - 2\!\left(M_{\mathrm{sub}}\eta\,C_w\ln\frac{1}{h_{\min}} + M_{\mathrm{sub}}C_{\mathrm{refl}}(N_p,\eta) + \frac{\sqrt{1-\eta}\ln(\omega_2/\omega_1)}{\cos^2\theta_{\max}}\right) \le 4\frac{N_p}{K}\!\left[\mathrm{RHS}_{(16)} + \frac{1}{N_p}\sum_{m\in P}\ln\frac{k_{z,m}(\omega_2)}{k_{z,m}(\omega_1)}\right]. \tag{18}$$
  *(Single-band note: if $\tau_0(\omega)$ is known independently — e.g. at fixed $\eta=1$ — no sub-band partition is needed and $M_{\mathrm{sub}} \equiv 1$.)*
  **Sharpened $\eta = 1, \varepsilon = 0$ reciprocal corollary (`1(N_p/K)`):** When $\eta = 1, \varepsilon = 0$, we have $R_L v_j = 0$, $T_{RL}^\dagger u_j = \alpha^* v_j$, and (by reciprocity $S = P S^T P$) $T_{LR} P_0 u_j^* = \alpha P_0 v_j^*$ and $R_R P_0 u_j^* = 0$. Defining the $2K$ mutually orthonormal vectors $a_j^{(L)} = (v_j, 0)^T$ and $a_j^{(R)}(\omega) = (0, P_0 u_j^*(\omega))^T$ (note $(a_j^{(R)})^\dagger Q a_j^{(R)} = -i(S a_j^{(R)})^\dagger(S a_j^{(R)})' + i(a_j^{(R)})^\dagger(a_j^{(R)})' = \phi_0' + \operatorname{Im}[u_j^\dagger u_j'] = \tau_{\mathrm{dev},j}$ and $a_j^{(L,R)\dagger} Q_{\mathrm{bdry}} a_j^{(L,R)} = 0$ identically!) and setting $w \equiv 1$ gives $2\sum_{j=1}^K \int_{\omega_1}^{\omega_2}\tau_{\mathrm{dev},j}\,d\omega \le B_+(\omega_1,\omega_2)$, i.e.:
  $$\frac{\bar{\tau}_{\mathrm{dev,min}}}{L/c}\,k_c L\,b \le \frac{N_p}{K}\!\left[\mathrm{RHS}_{(16)} + \frac{1}{N_p}\sum_{m\in P}\ln\frac{k_{z,m}(\omega_2)}{k_{z,m}(\omega_1)}\right]. \tag{18b}$$
- **Case (ii) — Tolerant fixed-direction target ($0 < \varepsilon < \frac{1-\delta}{2-\delta}\sqrt{\eta}$, $u_j(\omega) = e^{i\psi_j(\omega)} u_{j,0}$ with constant $u_{j,0}$, e.g. pure spaceplate, $L \gg R\lambda_c/\cos^4\theta_{\max}$):** $e_j^\dagger u_j' = 0$ identically, and $e_j = (I - u_{j,0} u_{j,0}^\dagger) T_{RL} v_j \in H^\infty(\mathbb{C}_+; \mathbb{C}^{N_p-1})$ satisfies $\|e_j\|_2 \le \varepsilon$ on $[\omega_1,\omega_2]$, so Lemma 5 on each sub-band $w_m$ gives $\sum_m \int w_m\operatorname{Im}[e_j^\dagger e_j']\,d\omega \ge -M_{\mathrm{sub}}C_{\mathrm{refl}}(N_p-1, 1-\varepsilon^2)$ unconditionally, while summing $\int w_m|c_j|^2\phi_{\mathrm{err},j}' \ge -(2+\mathrm{TV}_m(|c_j|^2))\delta_\phi$ yields $\ge -(2M_{\mathrm{sub}}+2\mathrm{TV}(|c_j|^2))\delta_\phi$ (each point lies in at most 2 overlapping sub-bands). For $\tau_{\mathrm{dev},j} \ge 0$, replace $\eta$ by $\eta - \varepsilon^2$ on the LHS of (18) and add inside $2(\cdots)$ the terms $(2M_{\mathrm{sub}}+2\overline{\mathrm{TV}(|c_j|^2)})\delta_\phi + M_{\mathrm{sub}}C_{\mathrm{refl}}(N_p-1, 1-\varepsilon^2) + 2M_{\mathrm{sub}}(\eta-\varepsilon^2)\delta_{\phi,h}$.
- **Case (iii) — Tolerant varying-direction target ($0 < \varepsilon < \sqrt{\eta}/2$, metalens + spaceplate):** Additionally include inside $2(\cdots)$ the cross-term $2\varepsilon\,\frac{2}{\Delta\omega}\int_{\omega_1}^{\omega_2} w\,\sigma_{u,j}\,d\omega$ (where $\sigma_{u,j} = \sqrt{\|u_j'\|_2^2 - |u_j^\dagger u_j'|^2}$, shown physically sharp by the causal 2-port delay line $t_j = \frac{\sqrt{\eta}+\varepsilon}{\sqrt{2}}\hat{e}_1 + \frac{\sqrt{\eta}-\varepsilon}{\sqrt{2}}e^{i\omega\Delta\tau}\hat{e}_2$, which achieves $\|t_j - \sqrt{\eta}u_j\|=\varepsilon$ and reduces $\operatorname{Im}[t_j^\dagger t_j']$ from $\frac{1}{2}\eta\Delta\tau$ to $\frac{1}{2}(\sqrt{\eta}-\varepsilon)^2\Delta\tau$!) and the orthogonal-error term $-\frac{2}{\Delta\omega}\int_{\omega_1}^{\omega_2} w\operatorname{Im}[e_j^\dagger e_j']\,d\omega \le \frac{2\varepsilon}{\Delta\omega}\int_{\omega_1}^{\omega_2} w\|e_j'\|_2\,d\omega$ (which collapses to $C_{\mathrm{refl}}(N_p-1, 1-\varepsilon^2)$ in Case (ii) without any regularity requirement).

*(Note: for full-aperture accepted modes with $|\sin\theta_{\mathrm{in}}|\le\mathrm{NA}_{\mathrm{in}}$, $N_p/K \sim 1/\mathrm{NA}_{\mathrm{in}}$ in 2D and $1/\mathrm{NA}_{\mathrm{in}}^2$ in 3D, with $\mathrm{NA}_{\mathrm{in}} + \mathrm{NA}_{\mathrm{lens}} < 1$ required for non-evanescent exit rays.)*

*Remark (Explicit Small-$K$ Counterexample to Any $D$-Independent $1/R$ Bound):* Take $K = 2$ localized Gaussian beams of waist $w_0 = 20\lambda_c$ (Rayleigh range $z_R = 1256\lambda_c$) at $\theta_1 = 0, \theta_2 = 0.1$ entering a **transversely inhomogeneous** 2D slab of $L = 1\lambda_c$, $n_{\max} = 2$, and wide aperture $D = 1000\lambda_c$, with $F = \infty, R = 1000$ (walkoff $RL\tan\theta_2 \approx 100\lambda_c \ll D$, required $\Delta\tau \approx 5\lambda_c/c$). While Shastri–Monticone's 1D limit caps $\Delta\omega/\omega_c \le 8.7\times 10^{-4}$, a grating-separated pair of thin waveguides routing $\theta_1$ and $\theta_2$ laterally across $100\lambda_c$ within $L=1\lambda_c$ has coupler bandwidth $\sim \lambda_c/(n_g w_0) \approx 0.025$ (~29× higher!) and differential path delay $5\lambda_c/c$ easily accommodated in $D = 1000\lambda_c$. Thus the $N_p/K \propto D/(K\lambda_c)$ dependence at small $K$ in Theorem 2 is **physically genuine**, not merely a proof artifact!

---

## 5. Multi-Frequency Lifted Convex SDP Bound (Theorem 3, 1D & 2D, $K = 2$)

Following `entry_point`, we formulate an exact lifted Kuang–Miller local-conservation SDP on a discrete grid $\{\mathbf{r}_i\}_{i=1}^N \subset \Omega$ across frequencies $\{\omega_\ell\}_{\ell=1}^{N_f} \subset [\omega_1,\omega_2]$ using the 2D TM Lippmann–Schwinger equation $E_{m,\ell} = E_{\mathrm{inc},m,\ell} + G_\ell p_{m,\ell}$ ($p = \chi E$) with exact circular-cell-averaged Hankel self-term $G_{ii} = \frac{i\pi k_0 a}{2}H_1^{(1)}(k_0 a) - 1$ ($a=\sqrt{\Delta A/\pi}$), and output map $T_{m,\ell} = E_{\mathrm{vac},m,\ell} + C_\ell p_{m,\ell}$.

Lift $v = [1,\, p_{0,0},\dots,p_{N_f-1,K-1},\, \alpha_0,\dots,\alpha_{N_f-1}]^T$ and $X = vv^\dagger \succeq 0$ with $X_{00} = 1$. Writing $p_i = A_i v$ and $e_i = B_i v$ (stacking all $q = N_f K$ mode-frequency pairs at pixel $i$), define $\mathcal{E}_i = B_i X B_i^\dagger$, $H_i = B_i X A_i^\dagger$, $P_i = A_i X A_i^\dagger$:
- **Dispersionless lossless** ($\chi_i \in [0,\chi_{\max}]$ identically across all $\omega_\ell$): non-redundant Hermitian equality $H_i = H_i^\dagger$ (cross-mode AND cross-frequency!), $H_i \succeq 0$, $\chi_{\max} H_i - P_i \succeq 0$, $\chi_{\max}\mathcal{E}_i - H_i \succeq 0$.
- **Lossy passive** ($\operatorname{Im}\chi_{i,\ell} \ge 0$, $|\chi_{i,\ell}| \le \chi_{\max}$, arbitrary dispersion): for each $\ell$, $\frac{H_{i,\ell}^\dagger - H_{i,\ell}}{2i} \succeq 0$ and $\chi_{\max}^2 \mathcal{E}_{i,\ell} - P_{i,\ell} \succeq 0$.
- **Exact operator-norm tolerance & power** (with free complex $\alpha_\ell \in \mathbb{C}$): $M_\ell(X) \equiv \Delta_\ell^\dagger\Delta_\ell \preceq \varepsilon^2 I_K$ ($\Delta_\ell = T_\ell - \alpha_\ell U_{\mathrm{ref},\ell}$), $G_{T,\ell}(X) \equiv T_\ell^\dagger T_\ell \succeq \eta I_K$, and $X_{\alpha_\ell,\alpha_\ell} \ge (\max(0,\sqrt{\eta}-\varepsilon)/s_{\max}(\omega_\ell))^2$.

To prevent $2\pi$ phase-wrapping loopholes (dual-band aliasing), we sweep $b = \Delta\omega/\omega_c$ upward from $0$: infeasibility of ANY pair $\{\omega_c - \delta, \omega_c + \delta\}$ with $\delta \le \Delta\omega/2$ rigorously certifies infeasibility of the entire continuous band $[\omega_c-\Delta\omega/2, \omega_c+\Delta\omega/2]$.

*(Note: `CLARABEL` failed with `SolverError` on these lifted Hermitian SDPs; all certificates below come from `SCS` with explicit `res_infeas ~ 1e-9` dual-infeasibility residuals.)*

---

## 6. Numerical Validation, Convergence Tables, and Comparisons

### 6.1 Validation of Exact Lemmas & 2D RCWA Convergence (`theorem1_2_verify.py`)
1. **1D Causal Lorentz-Dispersive & Negative-$\varepsilon$ Slabs (Lemma 3b):**
   - Swept Lorentz slab ($\omega_p = 1.0, 3.0$, $f=2.0$, $\omega \in [1.9, 2.1]$, $\varepsilon \in [0.605, 0.849]$): at $L=10$, $\Delta\phi_t = 4.593 \le 14.001$ (ratio $0.3280$); at $L=100$, $\Delta\phi_t = 45.760 \le 55.189$ (ratio $0.8291$; excluding the $3\pi = 9.425$ constant, $\Delta\phi_t/[(n_2\omega_2-n_1\omega_1)L] = 0.9999$! Recall that relative to `arXiv:2605.24738` p. 143's $\eta_{\max}$, the match to factor $1.000$ holds for $\eta_{\max} \ll 1$, since $\sqrt{1+\eta_{\max}}-\sqrt{1-\eta_{\max}} = \eta_{\max}+O(\eta_{\max}^3)$).
   - Negative-$\varepsilon$ Lorentz slab ($\varepsilon \in [-0.162, 0.263]$, $L=1$): $\Delta\phi_t = 0.567 \le 10.501$.
   - Symmetric-pole sweep ($\omega_p = 1.7, 2.3$, $f=0.08$, $\varepsilon \in [0.937, 1.038]$, $L=100$): $\Delta\phi_t = 30.112 \le 39.537$ (ratio $0.7616$).
2. **Exact Wigner–Smith $Q_+ = Q - Q_{\mathrm{bdry}}$ Verification (PEC-Backed Air Gap $L_{\mathrm{gap}}=0.25$):**
   - $\sin\theta = 0.0$: $Q=0.500000, Q_b=0.420735, Q-Q_b=0.079265, U_{\mathrm{exact}}=0.079265$ (err $5.41\times 10^{-10}$).
   - $\sin\theta = 0.6$: $Q=0.625000, Q_b=0.560434, Q-Q_b=0.064566, U_{\mathrm{exact}}=0.064566$ (err $8.10\times 10^{-10}$).
   - $\sin\theta = 0.9$: $Q=1.147079, Q_b=1.111098, Q-Q_b=0.035981, U_{\mathrm{exact}}=0.035981$ (err $1.32\times 10^{-9}$).
   - On a 2D strongly inhomogeneous slab ($W=12, L=2.5, \varepsilon\in[1,5.38], \omega\in[1.4,2.8]$, 3 Wood anomalies): $\lambda_{\min}(Q) = -36.96$, while $\lambda_{\min}(Q_+) = +0.3714 > 0$ everywhere.
3. **2D RCWA Convergence Table ($W=12, L=2.5, \omega=2.2$, smooth inhomogeneous $\varepsilon\in[1,6]$, ref = $M_f=18, N_z=20$):**

| $M_f$ | $N_z$ | Unitarity err | Reciprocity err | $\det S$ id. err | $\|S - S_{\mathrm{ref}}\|_F$ |
|---:|---:|---:|---:|---:|---:|
| 6 | 4 | $2.20\times 10^{-14}$ | $2.63\times 10^{-14}$ | $5.80\times 10^{-15}$ | $2.70$ |
| 8 | 4 | $2.69\times 10^{-14}$ | $2.68\times 10^{-14}$ | $5.57\times 10^{-15}$ | $2.86$ |
| 10 | 8 | $3.99\times 10^{-12}$ | $4.20\times 10^{-12}$ | $5.39\times 10^{-13}$ | $3.93\times 10^{-1}$ |
| 12 | 8 | $3.19\times 10^{-12}$ | $2.70\times 10^{-12}$ | $1.18\times 10^{-12}$ | $1.57\times 10^{-1}$ |
| 14 | 12 | $3.45\times 10^{-14}$ | $3.38\times 10^{-14}$ | $8.50\times 10^{-15}$ | $5.15\times 10^{-2}$ |
| 16 | 16 | $5.19\times 10^{-14}$ | $5.82\times 10^{-14}$ | $2.64\times 10^{-15}$ | $1.61\times 10^{-2}$ |
| 18 | 20 | $4.81\times 10^{-14}$ | $4.71\times 10^{-14}$ | $2.97\times 10^{-14}$ | $0$ |

   - **2D Lorentz-dispersive inhomogeneous slab with 3 Wood anomalies** ($\varepsilon\in[0.811, 5.585]$, $N_p: 5\to 11$): $\max|\det S - (-1)^{N_p}\det T/\det T^*| = 4.98\times 10^{-12}$, and $\Delta\arg\det S/(2\pi) = 46.728 \le N_N - N_D = 117 \le 157.0$ (exact Eq. (8) bound).
4. **Lemma 5 & Lemma 4(5) Constant Quadrature Convergence (Cosine-Stretched Grid):**

| $n$ | $C_{\mathrm{in}}^{\mathrm{scalar}}$ | $C_{\mathrm{in}}^{\mathrm{vec}}$ |
|---:|---:|---:|
| 100 | 0.322019 | 0.453876 |
| 200 | 0.321662 | 0.453162 |
| 400 | 0.321538 | 0.452913 |
| 800 | 0.321497 | 0.452831 |
| 1200 | 0.321488 | 0.452812 |

   - Lemma 4(5) $H[w']$ causal chord-delay constant ($w(x) = \sin^2(\pi x)$): $C_w = \int_0^1 \max(0, H[w'](y))\,dy = 1.322226$ ($\int_0^1 H[w']\,dy = 0.775934$ vs $I_{\mathrm{out}}/\pi = 0.775929$).

### 6.2 Analytical Bandwidth Bounds vs. Shastri–Monticone (2022) & Presutti–Monticone (2020)
Parameters: $n_{\max} = 2$ ($\eta_{\max} = 3$), $n_{\min} = 1$, $\eta = 1, \varepsilon = 0, L \gg \lambda_c$; lens comparison at $F/L = 100, \mathrm{NA}_{\mathrm{lens}} = 0.5$ (pure lens Presutti–Monticone bound $= 0.0560$). `SP-1D` uses the **exact oblique** $k_y = 0.5\omega_c$ RHS $\sqrt{n_{\max}^2(1+b/2)^2 - 0.25} - \sqrt{\max(0, n_{\min}^2(1-b/2)^2 - 0.25)}$ from Lemma 3(b). `SP-2Df`/`SP-3Df` are evaluated at $\mathrm{NA}=0.999$; at $R=100$, exact $\mathrm{NA}\to 1$ gives $0.01539$ (2D, vs $0.01607$ at $\mathrm{NA}=0.999$) and $0.02444$ (3D, vs $0.02591$ at $\mathrm{NA}=0.999$).

| $R$ | $RL/F$ | SM ($\sin$) | Cascaded | SP-1D (oblique, NA=0.5) | SP-2D (Thm 1, NA=0.999) | SP-3D (asymp., NA=0.999) | $\bar\tau_{\mathrm{dev,min}}/(L/c)$ (lens, $\theta_{\mathrm{in}}=0$) | Cmb-2D gen. ($4N_p/K$) | Cmb-2D $\eta=1$ ($1N_p/K$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.01 | $\infty$ | 0.0560 | 2.0000 | 2.0000 | 2.0000 | 11.19 | 2.0000 | 2.0000 |
| 5 | 0.05 | 0.1875 | 0.0560 | 0.7820 | 0.7444 | 2.0000 | 12.69 | 2.0000 | 2.0000 |
| 10 | 0.10 | 0.0833 | 0.0560 | 0.2526 | 0.2142 | 2.0000 | 14.98 | 2.0000 | 2.0000 |
| 20 | 0.20 | 0.0395 | 0.0395 | 0.1073 | 0.0902 | 0.1652 | 19.70 | 2.0000 | 0.7442 |
| 40 | 0.40 | 0.0192 | 0.0192 | 0.0498 | 0.0419 | 0.0702 | 29.20 | 2.0000 | 0.2979 |
| 70 | 0.70 | 0.0109 | 0.0109 | 0.0276 | 0.0232 | 0.0378 | 43.47 | 2.0000 | 0.1601 |
| 100 | 1.00 | 0.0076 | 0.0076 | 0.0191 | 0.0161 | 0.0259 | 57.74 | 1.5351 | 0.1097 |
| 150 | 1.50 | 0.0050 | 0.0050 | 0.0126 | 0.0106 | 0.0170 | 81.54 | 0.4748 | 0.0720 |
| 200 | 2.00 | 0.0038 | 0.0038 | 0.0094 | 0.0079 | 0.0126 | 105.34 | 0.2995 | 0.0536 |
| 300 | 3.00 | 0.0025 | 0.0025 | 0.0062 | 0.0053 | 0.0084 | 152.93 | 0.1739 | 0.0355 |
| 500 | 5.00 | 0.0015 | 0.0015 | 0.0037 | 0.0031 | 0.0050 | 248.12 | 0.0950 | 0.0212 |
| 1000 | 10.00 | 0.0008 | 0.0008 | 0.0019 | 0.0016 | 0.0025 | 486.11 | 0.0446 | 0.0106 |

*(Note: `Cmb-2D gen.` uses the asymptotic scaling factor $4(N_p/K) = 4/\mathrm{NA}_{\mathrm{in}}$ from general Theorem 2 (left-incidence only, $w=\sin^2$); at $R=100$, the quadratic $b$-dependence amplifies $4\times$ above $0.44$ to $1.5351$, settling near $4\times$ by $R=1000$ ($0.0446$ vs $4\times 0.0106$). `Cmb-2D eta=1` uses the exact $\eta=1,\varepsilon=0$ reciprocal corollary Eq. (18b), factor $1(N_p/K) = 1/\mathrm{NA}_{\mathrm{in}}$, giving $0.1097$ at $R=100$. Full `SP-1D` at $R=100$: $0.01907$.)*

**Finite-$L$ and tolerance sensitivity** (2D Theorem 1(a) at $\eta=1, \mathrm{NA}=0.999, R=100, n_{\max}=2$; exact for all $L/\lambda_c$):

| $L/\lambda_c$ | $\eta=1,\varepsilon=0$ (1a) | $\eta=1,\varepsilon=0.1$ (1a) | $\eta=1,\varepsilon=0.2$ (1a) |
|---:|---:|---:|---:|
| 10 | 0.0178 | 0.0178 | 0.0178 |
| 50 | 0.0164 | 0.0164 | 0.0164 |
| 200 | 0.0162 | 0.0162 | 0.0162 |
| 1000 | 0.0161 | 0.0161 | 0.0161 |

**Sub-band Theorem 1(b) for $\eta < 1$** (2D, $R=100, \mathrm{NA}=0.9, n_{\max}=2, \delta=0.05$, requiring $L \gg R\lambda_c/\cos^4\theta_{\max} = 2.77\times 10^3\lambda_c$; includes exact $M_{\mathrm{sub}}$, $8\sqrt{R\lambda_1/L}$ support margin, $\frac{M_{\mathrm{sub}}+1}{M_{\mathrm{sub}}}$, and `bdry_avg`; asymptotic $\eta=1, L\to\infty$ limit at $\mathrm{NA}=0.9$ is **$0.02416$**):

| $L/\lambda_c$ | $\eta=0.9,\varepsilon=0.1$ (1b) | $M_{\mathrm{sub}}$ | $\eta=0.8,\varepsilon=0.2$ (1b) | $M_{\mathrm{sub}}$ |
|---:|---:|---:|---:|---:|
| $10^4$ | 0.02880 | 38100 | 0.03793 | 50179 |
| $10^5$ | 0.02545 | 106476 | 0.02729 | 114155 |
| $10^6$ | 0.02455 | 324774 | 0.02507 | 331577 |
| $10^8$ | 0.02420 | 3200533 | 0.02424 | 3207017 |

*(See [bounds_comparison.png](file://bounds_comparison.png): left panel compares Theorem 1 against Shastri–Monticone and Presutti–Monticone; right panel contrasts the strictly increasing causal delay $\tau_{\mathrm{dev,min}}$ against the naive delay spread plunging to zero at $RL = F$.)*

### 6.3 Multi-Frequency Convex SDP Results (`run_sdp_benchmarks.py`, `sdp_certify_check.py`)
1. **1D VIE Validation vs Exact TMM** ($L=1\lambda_c, \chi=3, \sin\theta=0.5$): $|t_{\mathrm{VIE}}-t_{\mathrm{exact}}| = 0.360, 0.109, 0.0288, 0.00731$ for $N=8,16,32,64$ (exact $O(\Delta z^2)$ convergence).
2. **1D Spaceplate SDP** ($L=2\lambda_c, \chi_{\max}=3, \sin\theta\in\{0,0.5\}, \varepsilon=0.15, \eta=0.70$, $N_f=2$):
   - At $R=5$, TMM inverse design at $b=0.05$ achieves $(\mathrm{err}=0.109, \eta=0.688)$, confirming near-feasibility.
   - Across $R=5,10,20$ and $N=8,12,16,20$, the $N_f=2$ dispersionless local-conservation SDP stays `optimal` up to $b=0.55\text{--}0.70$ (`infeasible_inaccurate` at $b=0.70$ for $R=5,10$), and the lossy SDP stays `optimal` at $b=0.70$. **Physical finding:** few-frequency local conservation without causality/spectral-shift constraints leaves a wide relaxation gap relative to the delay-bandwidth limits (consistent with `PC-003605` and OQ 18).
3. **2D Volumetric Metalens–Spaceplate SDP** ($D=3\lambda_c, L=0.5\lambda_c, \chi_{\max}=1.5, \varepsilon=0.15, \eta=0.60, K=2$ Gaussian beams at $y=0, +0.9\lambda_c$, free complex $\alpha(\omega_\ell)$):
   - **2D VIE Grid Validation at $\chi=1.5$ ($n=1.581$, $\lambda_{\mathrm{diel}}=0.632\lambda_c$):**

| Grid ($n_y\times n_z$) | $\Delta y/\lambda_c$ | $\Delta z/\lambda_c$ | $P_0$ | Rel. err vs $24\times 6$ | $\|T - T_{\mathrm{prev}}\|_F$ |
|---:|---:|---:|---:|---:|---:|
| $8\times 2$ | 0.375 | 0.250 | 0.6829 | $-10.78\%$ | — |
| $10\times 2$ | 0.300 | 0.250 | 0.6231 | $-18.59\%$ | 0.459 |
| $12\times 2$ | 0.250 | 0.250 | 0.4983 | $-34.90\%$ | 0.168 |
| $10\times 3$ | 0.300 | 0.167 | 0.7821 | $+2.18\%$ | 0.285 |
| $12\times 3$ | 0.250 | 0.167 | 0.7501 | $-2.01\%$ | 0.049 |
| $18\times 4$ | 0.167 | 0.125 | 0.7493 | $-2.12\%$ | 0.051 |
| $24\times 6$ | 0.125 | 0.083 | 0.7655 | $0.00\%$ | 0.041 |

   - **Coarse-grid false infeasibility caught by convergence check ($F=\infty, R=3.0$, `sdp_benchmarks.json`):** $(4\times 1)$ and $(6\times 2)$ returned `infeasible`, whereas refining to $(8\times 2)$ and $(10\times 2)$ returned **`optimal`** — demonstrating why grid refinement is mandatory before claiming continuum infeasibility from a discrete-pixel SDP!
   - **Flagship 2D Metalens–Spaceplate ($F=3.0\lambda_c, R=6.0$, so $RL=F$) & Pure-Lens Control ($R=1.0$):** Every row below is stored in `sdp_certify_results.json` (`SCS`, `eps=1e-4, max_iters=8000`; note `run_sdp_benchmarks.py` used default SCS tolerances and flagged `R=1.0, 8x2, b=0.20` as `infeasible`, whereas tightening to `eps=1e-4, max_iters=8000` resolves it cleanly as `optimal` with `res_pri=1.09e-5`!).
     - Pure lens ($F=3.0, R=1.0$, `disp-free`): $(8\times 2)$ and $(10\times 2)$ return **`optimal`** for both $b=0.00$ and $b=0.20$.
     - Combined ($F=3.0, R=6.0$, `disp-free`): $(10\times 2)$, $(12\times 2)$, and $(10\times 3)$ all return **`optimal`** at $b=0.00$, yet **`infeasible`** at $b=0.20$ (`res_infeas = 1.32e-09`, `2.65e-09`, `3.06e-08`; and $b=0.10$ at $12\times 2$: `res_infeas = 1.33e-09`). Notice that refining longitudinally from $10\times 2$ to $(10\times 3, \Delta z=0.167\lambda_c)$ reduces uniform-slab $P_0$ error vs $24\times 6$ from $-18.59\%$ to $+2.18\%$ and preserves `infeasible` at $b=0.20$! Meanwhile, `lossy` at $(12\times 2, b=0.20)$ returns **`optimal`** (`res_pri = 1.36e-08, res_dual = 4.06e-09`, `iter = 525`).
   - **Full certification summary table (`sdp_certify_check.py`, $F=3.0\lambda_c, \chi_{\max}=1.5, \varepsilon=0.15, \eta=0.60$, `SCS` `eps=1e-4, max_iters=8000`):**

| $R$ | Grid ($n_y\times n_z$) | $N$ | $\mathrm{dim}(X)$ | $b$ | Model | Status | Residual | Iters |
|---:|---:|---:|---:|---:|---|---|---:|---:|
| 1.0 | $8\times 2$ | 16 | 67 | 0.00 | disp-free | `optimal` | `res_pri = 1.35e-11` | 500 |
| 1.0 | $8\times 2$ | 16 | 67 | 0.20 | disp-free | `optimal` | `res_pri = 1.09e-05` | 425 |
| 1.0 | $10\times 2$ | 20 | 83 | 0.00 | disp-free | `optimal` | `res_pri = 1.10e-04` | 350 |
| 1.0 | $10\times 2$ | 20 | 83 | 0.20 | disp-free | `optimal` | `res_pri = 1.42e-08` | 400 |
| 6.0 | $10\times 2$ | 20 | 83 | 0.00 | disp-free | `optimal` | `res_pri = 9.81e-10` | 1125 |
| 6.0 | $10\times 2$ | 20 | 83 | 0.20 | disp-free | `infeasible` | `res_infeas = 1.32e-09` | 4475 |
| 6.0 | $12\times 2$ | 24 | 99 | 0.00 | disp-free | `optimal` | `res_pri = 1.62e-06` | 1525 |
| 6.0 | $12\times 2$ | 24 | 99 | 0.10 | disp-free | `infeasible` | `res_infeas = 1.33e-09` | 3125 |
| 6.0 | $12\times 2$ | 24 | 99 | 0.20 | disp-free | `infeasible` | `res_infeas = 2.65e-09` | 1575 |
| 6.0 | $12\times 2$ | 24 | 99 | 0.20 | lossy | `optimal` | `res_pri = 1.36e-08` | 525 |
| 6.0 | $10\times 3$ | 30 | 123 | 0.00 | disp-free | `optimal` | `res_pri = 9.87e-10` | 1250 |
| 6.0 | $10\times 3$ | 30 | 123 | 0.20 | disp-free | `infeasible` | `res_infeas = 3.06e-08` | 4725 |

---

## 7. Explicit Scope, Weakest Step, and Remaining Open Questions

- **Exact scope of proved continuum bounds:** Theorems 1–2 apply to passive, linear, reciprocal, non-magnetic, **lossless** (on $[\omega_1,\omega_2]$) dielectric devices with $\varepsilon_{\min} \le \varepsilon_r(\mathbf{r},\omega) \le \varepsilon_{\max}$ (allowing arbitrary causal Lorentz/Drude dispersion outside $[\omega_1,\omega_2]$; $\varepsilon_{\min} > 0$ required in 3D vector Maxwell to exclude quasi-static surface plasmons). Theorem 1 requires all propagating modes ($K = N_p$) and continuous Bloch $k_\perp$ (or padded finite aperture $W > D + 2RL\tan\theta_{\max}$); it is exact and non-asymptotic in 1D and 2D TM (Wood-anomaly-safe at $\eta=1$), and **asymptotic leading-order** in 3D vector Maxwell (bulk Weyl constant $2/3$ exact for $\varepsilon_{\min} > 0$, $O(\pi)$ boundary-trace/Wood-anomaly edge constant unquantified; factor 2 if only one polarization is constrained with free cross-polarization). Theorem 2 handles $K < N_p, s_{\min}=s_{\max}=1, \varepsilon < \sqrt{\eta}/2$ rigorously on Wood-anomaly-free bands with factor $4(N_p/K)$ (or $1(N_p/K)$ at exact $\eta=1, \varepsilon=0$ via reciprocal right incidence and $w\equiv 1$), explicitly accounting for $\mathrm{TV}(|c_j|^2)\delta_\phi$ and (for varying output directions) $\sigma_{u,j}$ and $e_j'$. Theorem 3's SDP bounds are **discrete-pixel** certificates for the stated VIE grids and `SCS` tolerances.
- **Weakest step:**
  1. In Theorem 2, extending the bound on $\int_{\omega_1}^{\omega_2}\operatorname{Tr}Q_+(\omega)\,d\omega$ across Wood anomalies (where $\int_{\nu_r}^{\omega_2}\frac{2\omega M_{mm}}{c^2 k_z(k_z^2+M_{mm}^2)}\,d\omega$ requires bounding how closely a finite-pole Herglotz function can mimic $\sqrt{\omega-\nu_r}$), and removing the $\mathrm{TV}(|c_j|^2)$ / varying-direction $e_j'$ terms at $\varepsilon > 0$.
  2. In Theorem 3, the 2D VIE discretization at $n_z = 2$ ($\Delta z = 0.25\lambda_c$) still has $-18.6\%$ to $-34.9\%$ forward $P_0$ error at $\chi=1.5$ relative to $24\times 6$; refining to $(10\times 3)$ ($\Delta z = 0.167\lambda_c$) brings uniform-slab $P_0$ within $+2.18\%$ of $24\times 6$ and preserves `infeasible` at $b=0.20$ (`res_infeas = 3.06e-08`), though $(12\times 3)$ or $(16\times 4)$ was not run and `CLARABEL` failed so verification relied solely on `SCS`. Note also that for `b=0.10` and `b=0.20` we checked pairs $\{0.95\omega_c,1.05\omega_c\}$ and $\{0.9\omega_c,1.1\omega_c\}$; verifying $b=0.05$ and finer sweeps would tighten the discrete transition bracket further.
  3. In Lemma 4(5), the sub-band partition of unity requires $L \gg R\lambda_c/\cos^4\theta_{\max}$ (so $O(\sqrt{\lambda_c/(RL)})$ sub-band penalties and support margins vanish, e.g. at $R=100, \mathrm{NA}=0.9$, $L/\lambda_c = 10^4\text{--}10^8$ converges down to $0.02416$); and Lemma 4(3)'s one-sided-ramp commutator bound assumes reflected angles remain bounded away from grazing.
- **Still open:**
  1. Analytical (non-SDP) bandwidth bounds for **lossy** passive volumetric metalens–spaceplates bounded only by $|\chi(\mathbf{r},\omega)|\le\chi_{\max}$ (removing the lossless transparency-window assumption).
  2. Bounding $\int_{\omega_1}^{\omega_2}\operatorname{Tr}Q_{\mathrm{bdry}}(\omega)\,d\omega$ across Wood anomalies for proper subsets $K < N_p$ (Theorem 2).
  3. Rigorous 3D full-vector boundary-trace Wood-anomaly proof and polarization-preserving tightening (removing the factor of 2 for single input polarization).
  4. Tightening the gap between $n_{\max}^d$ (Theorem 1) and $n_{\max}$ (transversely invariant 1D bound), and adding multi-frequency causality/Herglotz constraints into the 2D SDP to close the $N_f=2$ relaxation gap.

---

## 8. Reproduction Commands

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  <path> submission/PC-004714/theorem1_2_verify.py

OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  <path> submission/PC-004714/run_sdp_benchmarks.py

OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  <path> submission/PC-004714/sdp_certify_check.py
```

Outputs saved in `submission/PC-004714/`: `theorem1_2_results.json`, `bounds_comparison.png`, `sdp_benchmarks.json`, `sdp_certify_results.json`, plus source scripts `theorem1_2_verify.py`, `sdp_bound_1d.py`, `sdp_bound_2d.py`, `run_sdp_benchmarks.py`, and `sdp_certify_check.py`.
