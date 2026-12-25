# PC-012516: Bulk-Topology Diagnostics of Photonic Time Crystals with Dispersion, Loss and Imperfect Modulation

## 1. Executive Summary & Answers to Parts (i)–(iii)

We give partial answers to PC-012516 for a single-resonance Lorentz model with modulated resonance frequency, in a $4\times 4$ Maxwell–Lorentz transfer-matrix description that includes Lorentz damping $g = \gamma/\omega_p$, conductive loss $\sigma_c$, a finite cycle count $N$, modulation mismatch $\Delta m$ between the two crystals, and temporal disorder $W$. No bulk–boundary correspondence is established.

1. **Part (i), Zak phase with loss.** In a dispersionless crystal with uniform damping, a shift of the quasi-frequency contour by $-i\gamma/2$ restores time-inversion symmetry and the biorthogonal Zak phase stays at $0$ or $\pi$. With Lorentz dispersion and damping, the two polariton branches are damped at different rates and no such shift exists. The Zak phase then moves off $\{0,\pi\}$ at a rate proportional to $g$ (deviation $0.00642\pi$, $0.01614\pi$, $0.03298\pi$ at $g=0.02, 0.05, 0.10$ for band 1, $T=4$). Constant conductivity in a dispersionless crystal has the same effect ($0.01769\pi$ at $\sigma_c = 0.6$). The relative phase $\pi$ between crystals shifted by half a period is an identity of the coordinate origin and holds without any quantization.

2. **Part (ii), exit phase and temporal interface states.** Dixon et al. (`arXiv:2612.01973`) showed, with damping set to zero, that interface states in incomplete momentum gaps do not decay because of a propagating mode. Switching on damping acts differently on two kinds of incomplete gap:
   - **Photon-like gaps.** Damping removes the matter-like propagating mode and leaves the gap modes almost unchanged, so the interface state decays again. At $T=6$, $w=0.599$ with input $(1,1,1,1)$ and 20 cycles, the contrast rises from $2.32$ to $5.33$ and the floor falls from $0.432$ to $0.087$ between $g=0$ and $g=0.05$. At Dixon's gap ($T=16$, $w=0.222$) the gain for this input is small ($2.24 \to 2.28$); the larger gain ($4.15 \to 9.09$) is for a tuned input.
   - **Matter-like gap** ($T=4$, $w=0.622$). The propagating mode overtakes the gap mode at $g = 0.040$, well before the gap closes at $g = 0.1025$, and the exit phase can no longer be read. This example has no interface state even at $g=0$, so it shows loss of the phase readout, not destruction of an interface state.
   - **Gap sign.** The sign of the exit phase is a readout that can flip without gap closure (seen at $T=6$, $w=1.756$ between $g=0.36$ and $0.48$). It is not a topological invariant.

3. **Part (iii), finite cycles, mismatch and disorder.** One photon-like gap at one modulation was studied. At $N=16$ cycles the contrast exceeds 2 for $g=0.03$–$0.15$; the upper edge depends on cycle number and moves up with $N$, bounded by the loss of net growth at $g=1.8$. The zero at $g=0$ also depends on the cut. Under timing and frequency disorder the exit-phase sign is more robust than the interface contrast (Section 4.4B). For the disordered chiral model of Yang et al., the spectral-localizer average is 0.4–0.65 in the disorder-induced regime at 64 cells, so this test is inconclusive.

---

## 2. Unified $4\times 4$ Maxwell–Lorentz–Loss Model & Symmetries

For a spatially uniform, time-modulated dispersive lossy medium supporting plane waves $e^{-ikz}$ (matching Dixon et al. [4], Eq. (25)) with conserved wavevector $k$, Maxwell's equations coupled to a time-modulated damped Lorentz oscillator (extending Dixon et al. [4], Eqs. (24)–(26) to nonzero damping $g = \gamma/\omega_p \ge 0$ and conductivity $\sigma = \sigma_c/(\varepsilon_0 \omega_p) \ge 0$) take the exact first-order form in dimensionless time $\tau = \omega_p t$ (units $\omega_p = 1$), momentum $w = c k/\omega_p$, resonance $w_0(\tau) = \omega_0(t)/\omega_p$, and state vector $\Psi = (E,\; \tilde H := i\eta_0 H,\; \tilde P := \varepsilon_0^{-1} P,\; \Pi := \varepsilon_0^{-1}\partial_\tau P)^T$:
$$\frac{d\Psi}{d\tau} = \Gamma(\tau; w)\,\Psi, \qquad \Gamma(\tau; w) = \begin{pmatrix} -\sigma(\tau) & w & 0 & -1 \\ -w & 0 & 0 & 0 \\ 0 & 0 & 0 & 1 \\ 1 & 0 & -w_0^2(\tau) & -g(\tau) \end{pmatrix}. \tag{2.1}$$
Because $E, H, P, \dot P$ are continuous across abrupt temporal jumps of $w_0(\tau)$, the exact one-period monodromy matrix for a binary modulation $(w_{0,1}, \mathcal{T}_1; w_{0,2}, \mathcal{T}_2)$ ($\mathcal{T} = \mathcal{T}_1 + \mathcal{T}_2$) is $M(w) = e^{\Gamma_2 \mathcal{T}_2/2} e^{\Gamma_1 \mathcal{T}_1} e^{\Gamma_2 \mathcal{T}_2/2}$ (symmetric unit cell, `shift=0`) or $M_{\mathrm{shift}}(w) = e^{\Gamma_1 \mathcal{T}_1/2} e^{\Gamma_2 \mathcal{T}_2} e^{\Gamma_1 \mathcal{T}_1/2}$ (`shift=0.5`). Four structural identities follow:

1. **Exact Reality Symmetry (unbroken by ANY loss, dispersion, or disorder):** $\Gamma(\tau; w) \in \mathbb{R}^{4\times 4}$ (in the standing-wave field basis $E_c\cos kz$, $-\eta_0 H_s\sin kz$, $P_c\cos kz$, $\Pi_c\cos kz$), so $M(w) \in \mathbb{R}^{4\times 4}$ and any ordered disordered product $M_{\mathrm{tot}} = M_N \cdots M_1 \in \mathbb{R}^{4\times 4}$. Eigenvalues are always real or complex-conjugate pairs.
2. **Exact Liouville Dissipation Identity:** $\operatorname{tr}\Gamma(\tau; w) = -(\sigma(\tau) + g(\tau)) \implies \det M(w) = \exp\!\big(-\int_0^{\mathcal{T}}[\sigma(\tau)+g(\tau)]\,d\tau\big) \le 1$.
3. **Exact Lossless Symplectic Form:** At $\sigma = g = 0$ (in the $\omega_p = 1$ units of Eq. (2.1)), $\Gamma^T J(w) + J(w)\Gamma = 0$ identically for the constant skew-symmetric matrix
   $$J(w) = \begin{pmatrix} 0 & 1/w & 0 & 0 \\ -1/w & 0 & -1/w & 0 \\ 0 & 1/w & 0 & 1 \\ 0 & 0 & -1 & 0 \end{pmatrix} \implies M(w)^T J(w) M(w) = J(w) \in Sp(4, \mathbb{R}). \tag{2.2}$$
4. **Time-Inversion Symmetry Breaking Operator:** With $\Sigma_T := \operatorname{diag}(+1, -1, +1, -1)$ (under $t \mapsto -t$: $E, P$ even; $\tilde H, \Pi$ odd),
   $$\Sigma_T \Gamma(\tau; w) \Sigma_T = -\Gamma(\tau; w) - 2\,\Lambda_{\mathrm{loss}}(\tau), \qquad \Lambda_{\mathrm{loss}} := \operatorname{diag}(\sigma, 0, 0, g). \tag{2.3}$$
   At $\sigma = g = 0$ and symmetric $w_0(\mathcal{T} - \tau) = w_0(\tau)$, this yields $(\Sigma_T M(w))^2 = I_4$ (real-basis form of Dixon et al. [4], Eq. (33)).

In parallel, we analyze the **dispersionless lossy $2\times 2$ PTC** ($\partial_t(\varepsilon E) + (\gamma_{\mathrm{unif}}\varepsilon + \sigma_c)E = ik H$, $\partial_t H = ik E$) to isolate uniform damping ($\gamma_{\mathrm{unif}} > 0$) vs. non-uniform conductive damping ($\sigma_c > 0 \implies \gamma_j = \sigma_c/\varepsilon_j$) and reproduce both Xiong et al. [2] and Yang et al. [5].

---

## 3. Main Theorems & Proofs

### Theorem 1 (Zak-Phase Quantization with Loss and the Relative-Shift Identity)
*Consider a $T$-periodic time-inversion-symmetric modulation ($f(-t) = f(t)$) with Floquet–Bloch ansatz $E(t) = e^{-i\Omega t}\sum_{n=-M}^M e_n e^{-in\Omega_M t}$ ($\Omega_M = 2\pi/T$, $\hat D_\Omega = \operatorname{diag}(\Omega + n\Omega_M)$) yielding the exact periodic-in-$\Omega$ second-order eigenvalue problems (eliminating band-edge transfer-matrix Jordan blocks):*
- *Dispersionless:* $K_2(\Omega)\mathbf{d} = k^2(\Omega)\mathbf{d}$, $K_2(\Omega) = \hat\varepsilon\,\hat D_\Omega\big(\hat D_\Omega + i(\gamma_{\mathrm{unif}} I + \sigma_c \hat\varepsilon^{-1})\big)$.
- *Lorentz-dispersive:* $K_{2,L}(\Omega)\mathbf{e} = w^2(\Omega)\mathbf{e}$, $K_{2,L}(\Omega) = \hat D_\Omega\big(\hat D_\Omega\hat\varepsilon_{\mathrm{eff}}(\Omega) + i\sigma I\big)$, $\hat\varepsilon_{\mathrm{eff}}(\Omega) = I + \omega_p^2(\widehat{w_0^2} - \hat D_\Omega^2 - ig\hat D_\Omega)^{-1}$.

*Define the gauge-invariant biorthogonal Zak phase of an isolated momentum band $m$ along a horizontal temporal BZ contour $\mathcal{C}_\alpha = \{\tilde\Omega - i\alpha : \tilde\Omega \in [-\pi/T, \pi/T]\}$ by*
$$\theta_m^{\mathrm{Zak}}(\mathcal{C}_\alpha) := i\oint_{\mathcal{C}_\alpha} \langle u_m^L(\Omega) | \partial_\Omega | u_m^R(\Omega) \rangle\,d\Omega \equiv -\arg\!\left[\left(\prod_{j=0}^{N_\Omega-2}\langle u_m^L(\Omega_j)|u_m^R(\Omega_{j+1})\rangle\right)\langle u_m^L(\Omega_{N_\Omega-1})|U_{\mathrm{shift}}|u_m^R(\Omega_0)\rangle\right] \pmod{2\pi}.$$
*Then:*
1. *(Exact CBZ & Cauchy Protection for Dispersionless Uniform Loss)* When $\sigma_c = 0$ and $\gamma_{\mathrm{unif}} = \gamma \ge 0$, setting $\alpha = \gamma/2$ yields $\hat D_{\tilde\Omega - i\gamma/2}(\hat D_{\tilde\Omega - i\gamma/2} + i\gamma I) = \hat D_{\tilde\Omega}^2 + \frac{\gamma^2}{4} I$, which is real diagonal and commutes with harmonic parity $P: n \mapsto -n$ under $\tilde\Omega \mapsto -\tilde\Omega$. Hence $P K_2(\tilde\Omega - i\gamma/2) P = K_2(-\tilde\Omega - i\gamma/2)$, forcing **exact quantization $\theta_m^{\mathrm{Zak}}(\mathcal{C}_{\gamma/2}) \in \{0, \pi\} \pmod{2\pi}$ for all $\gamma \ge 0$**. Moreover, by Cauchy's integral theorem for the holomorphic biorthogonal connection, $\theta_m^{\mathrm{Zak}}(\mathcal{C}_0) = \theta_m^{\mathrm{Zak}}(\mathcal{C}_{\gamma/2}) \in \{0, \pi\}$ whenever no band-degeneracy EP lies in the strip $-\gamma/2 \le \operatorname{Im}\Omega \le 0$.
2. *(Irreducible Non-Quantization under Lossy Lorentz Dispersion or Non-Uniform Conductivity)* For a lossy Lorentz PTC ($g > 0$) or a constant-conductivity dispersionless PTC ($\sigma_c > 0, \varepsilon_1 \ne \varepsilon_2$), **no** scalar gauge shift $\Psi = e^{-\alpha \tau}\tilde\Psi$ or $k$-independent similarity transformation can restore time-inversion symmetry: (a) $\Sigma_T(\Gamma + \alpha I_4)\Sigma_T + (\Gamma + \alpha I_4) = 2\operatorname{diag}(\alpha - \sigma, \alpha, \alpha, \alpha - g)$ never vanishes for $g > 0$; (b) more fundamentally, on any passband of the lossy Lorentz PTC, the upper and lower polariton branches carry distinct Hopfield matter fractions
   $$f_{\mathrm{mat},+}(w) = \frac{w_+^2 - w^2}{w_+^2 - w_-^2} \;\neq\; f_{\mathrm{mat},-}(w) = \frac{w^2 - w_-^2}{w_+^2 - w_-^2}, \qquad f_{\mathrm{mat},+} + f_{\mathrm{mat},-} = 1, \tag{3.1}$$
   producing unequal damping rates $\Gamma_\pm(w) = \frac{g}{2} f_{\mathrm{mat},\pm}(w) + O(g^2)$ and distinct Floquet multiplier radii $r_+(w) \ne r_-(w)$, which makes $e^{\alpha \mathcal{T}} M(w) \sim (e^{\alpha \mathcal{T}} M(w))^{-1}$ spectrally impossible for any $\alpha \in \mathbb{C}$. Consequently, $\theta_m^{\mathrm{Zak}}(\mathcal{C}_\alpha)$ is **generically non-quantized**, drifting continuously off $\{0,\pi\}$ at $O(g)$ (and $O(\sigma_c)$) on both $\mathcal{C}_0$ and every $\mathcal{C}_\alpha$.
3. *(Exact Relative-Shift Gauge Artifact)* Translating *any* periodic modulation by $\Delta t$ acts on Fourier harmonics by the unitary matrix $U(\Delta t) = \operatorname{diag}(e^{i n \Omega_M \Delta t})$, which obeys the Weyl commutation relation $U(\Delta t)^\dagger U_{\mathrm{shift}} U(\Delta t) = e^{i\Omega_M \Delta t} U_{\mathrm{shift}}$. Therefore, for **every** lossy, dispersive, or even unmodulated periodic medium,
   $$\theta_m^{\mathrm{Zak}}(\text{shift }\Delta t) = \theta_m^{\mathrm{Zak}}(0) + \Omega_M \Delta t \pmod{2\pi}. \tag{3.2}$$
   In particular, $\Delta\theta_{\mathrm{Zak}} = \pi$ between half-period-shifted crystals holds identically even when absolute quantization is absent. $\square$

---

### Theorem 2 (Real-Time Readouts and the Localizer Index)
1. *(Exit-phase sign $\nu_{\mathrm{gap}}$)* Because $M(w) \in \mathbb{R}^{4\times 4}$ for arbitrary loss $g, \sigma \ge 0$, Lorentz dispersion, and asymmetric cycles, any non-degenerate real dominant Floquet eigenvector $|\psi_+(w)\rangle = (E_+, \tilde H_+, \tilde P_+, \Pi_+)^T \in \mathbb{R}^4$ inside a $k$-gap exits into static vacuum with time-refracted and time-reflected amplitudes $t_+ = \frac{1}{2}(E_+ - i\tilde H_+)$ and $r_+ = \frac{1}{2}(E_+ + i\tilde H_+) = t_+^*$. Hence $|r_+| = |t_+|$ identically and the relative phase is
   $$\varphi_\infty(w) := \arg(r_+/t_+) = 2\arctan\!\left(\frac{\tilde H_+}{E_+}\right) \in (-\pi, \pi], \qquad \nu_{\mathrm{gap}}(w) := \operatorname{sgn}(\sin\varphi_\infty(w)) = \operatorname{sgn}\!\left(\frac{\tilde H_+}{E_+}\right) \in \{\pm 1\}. \tag{3.3}$$
   At $g = \sigma = 0$ with time-inversion symmetry, $\tilde H_+/E_+$ cannot cross $0$ or $\infty$ inside a $k$-gap and $\nu_{\mathrm{gap}}$ reproduces Xiong et al.'s [2] Zak-phase formula $(-1)^{n+l}\exp(i\sum_{m<n}\theta_m^{\mathrm{Zak}})$. Under $g > 0$, $\nu_{\mathrm{gap}}$ stays discrete **except** across loss-induced zero/pole crossings of $\tilde H_+/E_+$ (non-Hermitian eigenvector rotation, observed in Section 4.3) or $k$-gap closure at $g_{\mathrm{EP}}$. It is therefore a readout that can flip without gap closure, not a topological invariant.
2. *(Finite-$N$ and disordered crystals)* For finite or disordered PTCs, two quantities can still be computed:
   - **Finite-time Lyapunov gap & exit-phase parity:** $\Delta\Lambda_N(w) = (\ln\sigma_1(M_{\mathrm{tot}}) - \ln\sigma_2(M_{\mathrm{tot}}))/N$ (computed via QR/Oseledets orthogonalization) together with $\chi_N(w) = \operatorname{sgn}(\sin\varphi_N(w))$.
   - **Loss-Centered Non-Hermitian 1D Temporal Spectral Localizer:** For a finite disordered temporal SSH/chiral PTC with effective temporal Hamiltonian $H_{\mathrm{temp}}$ (including loss $-i\gamma_{\mathrm{eff}}$ with mean loss line $E_0 = -i\bar\gamma := i\,\mathrm{mean}(\operatorname{Im}\operatorname{diag}(H_{\mathrm{temp}}))$ and chiral-breaking timing detuning) and sublattice operator $S_{\mathrm{ch}} = \operatorname{diag}(+1,-1,\dots)$, define at temporal bulk center $t_0$:
     $$M_{\mathrm{loc}}(t_0, E_0) := \big(\kappa(X - t_0 I) - i(H_{\mathrm{temp}} - E_0 I)\big) S_{\mathrm{ch}}, \qquad \mu_{\mathrm{loc}} := \min_j |\operatorname{Re}\lambda_j(M_{\mathrm{loc}})|, \qquad \nu_{\mathrm{loc}} := \frac{1}{2}\operatorname{Sig}_{\mathbb{R}}(M_{\mathrm{loc}}) \in \mathbb{Z}. \tag{3.4}$$
     Centering on $E_0 = -i\bar\gamma$ removes the trivial uniform-loss shift $t_0 \mapsto t_0 + \bar\gamma/\kappa$ (which would otherwise push the probe off the finite chain at large $\bar\gamma$). When $H_{\mathrm{temp}} - E_0 I$ is Hermitian chiral-symmetric, $M_{\mathrm{loc}}$ is strictly Hermitian and $|\nu_{\mathrm{loc}}|$ equals the bulk chiral winding; under non-uniform loss and chiral-breaking disorder it is still an integer for each realization, but only because a signature is an integer by construction. This does not by itself show that a topological phase survives (see Section 4.4C). $\square$

---

### Theorem 3 (Leading-Order Loss Thresholds for Photon-Like and Matter-Like Gaps)
*Consider an incomplete $k$-gap of a binary Lorentz PTC with lossless parametric growth exponent $\kappa_0(w) = \frac{1}{\mathcal{T}}\ln|\lambda_+(w; g=0)| > 0$, gap-branch Hopfield matter fraction $f_{\mathrm{mat,gap}}(w)$, and propagating-branch matter fraction $f_{\mathrm{mat,prop}}(w) = 1 - f_{\mathrm{mat,gap}}(w)$. To leading order in Lorentz damping $g > 0$, the Floquet multiplier moduli evolve as*
$$|\lambda_{\mathrm{gap},\pm}(w; g)| \approx \exp\!\left[\left(\pm\kappa_0 - \frac{g}{2}f_{\mathrm{mat,gap}}\right)\mathcal{T}\right], \qquad |\lambda_{\mathrm{prop}}(w; g)| \approx \exp\!\left[-\frac{g}{2}(1 - f_{\mathrm{mat,gap}})\mathcal{T}\right], \tag{3.5}$$
*defining three distinct operational thresholds:*
1. ***Net-growth threshold*** $g_{\mathrm{grow}}(w) \approx \dfrac{2\kappa_0(w)}{f_{\mathrm{mat,gap}}(w)}$ (where $|\lambda_{\mathrm{gap},+}| = 1$: above $g_{\mathrm{grow}}$, pre-interface amplification ceases).
2. ***Mode-dominance threshold*** $g_{\mathrm{dom}}(w) \approx \dfrac{2\kappa_0(w)}{2 f_{\mathrm{mat,gap}}(w) - 1}$ (where $|\lambda_{\mathrm{gap},+}| = |\lambda_{\mathrm{prop}}|$):
   - ***Matter-like incomplete gaps ($f_{\mathrm{mat,gap}} > \frac{1}{2}$):*** $g_{\mathrm{dom}} < g_{\mathrm{EP}}$ is finite and small. For $g > g_{\mathrm{dom}}$, the lightly damped photon-like propagating mode exponentially overwhelms the $k$-gap mode by $|\lambda_{\mathrm{prop}}/\lambda_{\mathrm{gap},+}|^N$, so $\varphi_N(w)$ can no longer be read even while the $k$-gap remains open.
   - ***Photon-like incomplete gaps ($f_{\mathrm{mat,gap}} < \frac{1}{2}$):*** The propagating mode damps *faster* than the $k$-gap mode ($\Gamma_{\mathrm{prop}} > \Gamma_{\mathrm{gap}}$), so the ratio $|\lambda_{\mathrm{prop}}/\lambda_{\mathrm{gap},+}| \approx \exp\big[-(\kappa_0 + \frac{g}{2}(1 - 2f_{\mathrm{mat,gap}}))\mathcal{T}\big]$ decreases with $g$. For $0 < g < g_{\mathrm{grow}}$, Lorentz damping suppresses the propagating channel that prevented post-interface decay in Dixon et al. [4] ($g = 0$), so the interface state decays again and $\varphi_N(w)$ converges faster.
3. ***Complete $k$-gaps (avoided crossings inside the BZ):*** Upper and lower polaritons hybridize roughly equally ($f_{\mathrm{mat}} \approx \frac{1}{2}$), so the complex-conjugate growing pair damps uniformly as $|\lambda_{1,2}| \approx \exp[(\kappa_0 - g/4)\mathcal{T}]$, retaining Dixon et al.'s input-vector fine-tuning fragility and losing net growth at $g_{\mathrm{grow}} \approx 4\kappa_0$. $\square$

---

### Theorem 4 (Finite-$N$ Exit-Phase Convergence & Biorthogonal Interface-State Regrowth Law)
*Order the Floquet multipliers of $M(w)$ by modulus $|\lambda_1| > |\lambda_2| \ge |\lambda_3| \ge |\lambda_4|$ with dominant real eigenvector $|\psi_1^R\rangle$ and generic input $|\psi_0\rangle$ having nonzero biorthogonal overlap $c_1 = \langle\psi_1^L|\psi_0\rangle \ne 0$. Then:*
1. *(Finite-$N$ convergence of $\varphi_N$)* After $N$ modulation cycles, $|\psi(NT)\rangle = c_1 \lambda_1^N\big[|\psi_1^R\rangle + O(|\lambda_2/\lambda_1|^N)\big]$, so the measured exit reflection–refraction phase obeys
   $$|\varphi_N(w) - \varphi_\infty(w)| = O\!\left(\left|\frac{\lambda_2(w)}{\lambda_1(w)}\right|^N\right) \implies N_{\min}(w, g; \delta) \sim \frac{\ln(1/\delta)}{\ln|\lambda_1(w)/\lambda_2(w)|}. \tag{3.6}$$
   Consequently, $N_{\min}$ diverges as $g \to g_{\mathrm{dom}}$ (matter-like gap) or $g \to g_{\mathrm{EP}}$, and **shrinks** with $g$ in photon-like incomplete gaps until $|\lambda_{\mathrm{prop}}|$ drops below $|\lambda_{\mathrm{gap},-}|$.
2. *(Temporal Interface Localization & Regrowth Horizon)* Across a temporal interface between $N_1$ cycles of PTC1 and $N_2$ cycles of PTC2 (possibly mismatched by $\Delta m$), temporal localization at $t_0 = N_1 T$ requires: (a) $|\lambda_1^{(1)}| > 1$ (pre-interface growth), (b) suppressed biorthogonal excitation $c_{\mathrm{grow}}^{(2)} := |\langle \psi_1^{L,(2)} | \psi_1^{R,(1)} \rangle| \ll 1$ of PTC2's growing mode (generalizing $\varphi_1 + \varphi_2 = 0$ to $4\times 4$ non-Hermitian dispersive PTCs), and (c) observation cycles within the finite **regrowth horizon** (extending Sheppard et al. [3] to 4-mode lossy dispersive media)
   $$N_{\mathrm{regrow}} \approx \frac{\ln\big(|\langle \psi_{\mathrm{dec}}^{L,(2)} | \psi_1^{R,(1)} \rangle| / c_{\mathrm{grow}}^{(2)}\big)}{\ln|\lambda_1^{(2)} / \lambda_{\mathrm{dec}}^{(2)}|}, \tag{3.7}$$
   beyond which residual $c_{\mathrm{grow}}^{(2)}$ triggers post-interface re-amplification. Increasing PTC2's modulation depth ($\Delta m > 0$) raises $|\lambda_1^{(2)}/\lambda_{\mathrm{dec}}^{(2)}|$, shortening $N_{\mathrm{regrow}}$ and causing asymmetric contrast collapse relative to $\Delta m < 0$. $\square$

---

## 4. Numerical Results

All results are generated by `solve_pc012516.py` (data exported to `results_pc012516.json`, `table_hopfield_dichotomy.csv`, `table_4x4_robustness_phase_diagram.csv`, and `table_temporal_tai_loss_disorder.csv`).

### 4.1 RK4 Cross-Check and Smooth Ramps (Benchmark 0)
Cross-checking exact matrix exponentials `expm` against a 4th-order Runge–Kutta (RK4) direct ODE integrator on the $4\times 4$ lossy Lorentz cell ($w=0.599, w_{0,1}=1.5, w_{0,2}=2.5, \mathcal{T}_1=\mathcal{T}_2=3.0, g=0.05$) shows $O(\Delta\tau^4)$ convergence and the Liouville determinant ($\det M = e^{-g\mathcal{T}}$):
- $N_{\mathrm{steps}} = 100$: rel. error $2.970\times 10^{-5}$, Liouville det err $6.43\times 10^{-6}$
- $N_{\mathrm{steps}} = 200$: rel. error $1.781\times 10^{-6}$ (factor $16.7\approx 2^4$), det err $8.13\times 10^{-8}$
- $N_{\mathrm{steps}} = 400$: rel. error $1.090\times 10^{-7}$ (factor $16.3\approx 2^4$), det err $4.94\times 10^{-9}$
- $N_{\mathrm{steps}} = 800$: rel. error $6.744\times 10^{-9}$ (factor $16.2\approx 2^4$), det err $6.22\times 10^{-10}$

Replacing step-function jumps by **smooth cosine ramps** of duration `ramp_frac` $\cdot \mathcal{T}$ changes the results only slightly: `ramp_frac = 0.00 -> 0.05 -> 0.15` shifts $|\lambda_+|$ smoothly ($1.1589 \to 1.1576 \to 1.1486$), keeps $|\lambda_{\mathrm{prop}}| = 0.864$, and preserves $\varphi_\infty = -1.5266 \to -1.5130 \to -1.4901$ ($\operatorname{sgn} = -1$ unchanged).

---

### 4.2 Part (i): Biorthogonal Zak Phase (Benchmark 1)

| Model & Contour ($M=14, N_\Omega=160$, band 1) | Loss | $\theta^{\mathrm{Zak}}/\pi$ (`shift=0`) | Deviation from $\{0,\pi\}$ | $\theta^{\mathrm{Zak}}/\pi$ (`shift=0.5`) | $|\Delta\theta|/\pi$ |
|---|---:|---:|---:|---:|---:|
| Dispersionless, lossless (real BZ) | 0 | $-0.0000000$ | $1.16\times 10^{-18}$ | $+1.0000000$ | $1.000000$ |
| Dispersionless, uniform $\gamma = 0.6$ (real BZ) | $\gamma=0.6$ | $-0.0000080$ | $8.00\times 10^{-6}$ | $+0.9999920$ | $1.000000$ |
| Dispersionless, uniform $\gamma = 0.6$ (**CBZ** $\alpha = \gamma/2$) | $\gamma=0.6$ | $+0.0000000$ | **$2.41\times 10^{-18}$** | $+1.0000000$ | $1.000000$ |
| Dispersionless, uniform $\gamma = 1.2$ (**CBZ** $\alpha = \gamma/2$) | $\gamma=1.2$ | $+0.0000000$ | **$2.15\times 10^{-18}$** | $+1.0000000$ | $1.000000$ |
| Dispersionless, const. $\sigma_c = 0.6$ (real BZ) | $\sigma_c=0.6$ | $-0.0176900$ | **$0.01769\,\pi$** | $+0.9823100$ | $1.000000$ |
| Dispersionless, const. $\sigma_c = 0.6$ (CBZ $\alpha=0.2$) | $\sigma_c=0.6$ | $-0.0176851$ | **$0.01769\,\pi$** | $+0.9823149$ | $1.000000$ |
| Dispersionless, const. $\sigma_c = 1.2$ (real BZ) | $\sigma_c=1.2$ | $-0.8370003$ | **$0.16300\,\pi$** | $+0.1629997$ | $1.000000$ |
| **Lorentz ($T=4, w_0=1.5/2.5$), $g = 0.00$** | $g=0.00$ | $+1.000000$ | **$0.00000\,\pi$** | $0.000000$ | $1.000000$ |
| **Lorentz ($T=4$), $g = 0.02$** (real BZ & CBZ $g/4$) | $g=0.02$ | $-0.993581$ | **$0.00642\,\pi$** | $+0.006419$ | $1.000000$ |
| **Lorentz ($T=4$), $g = 0.05$** (real BZ & CBZ $g/4$) | $g=0.05$ | $-0.983858$ | **$0.01614\,\pi$** | $+0.016142$ | $1.000000$ |
| **Lorentz ($T=4$), $g = 0.10$** (real BZ & CBZ $g/4$) | $g=0.10$ | $-0.967020$ | **$0.03298\,\pi$** | $+0.032980$ | $1.000000$ |
| **Lorentz ($T=4$), $g = 0.15$** (CBZ $g/4$; real BZ crosses EP at $0.1025$) | $g=0.15$ | $-0.948710$ | **$0.05129\,\pi$** | $+0.051290$ | $1.000000$ |
| **Lorentz ($T=4$), $g = 0.25$** (CBZ $g/4$) | $g=0.25$ | $-0.903159$ | **$0.09684\,\pi$** | $+0.096841$ | $1.000000$ |

*Convergence & gauge notes:* (a) The tiny $8.0\times 10^{-6}\pi$ deviation on `unif_g0.6_realBZ` is finite-$M$ harmonic truncation error (which vanishes as $M$ increases from $14 \to 32$, consistent with Cauchy's theorem). (b) At Lorentz $g = 0.05$, the reduced second-order operator $K_{2,L}(\Omega)$ converges across $(M, N_\Omega) = (8, 80) \to (12, 120) \to (16, 200)$ to $0.016158\pi \to 0.016145\pi \to 0.016110\pi$ ($\approx 0.32\,\pi g$), consistent with $O(g)$ non-quantization (while the full first-order $(E, \tilde H, \tilde P, \Pi)$ state-space Zak phase also shows $O(g)$ non-quantization, with a basis-dependent $O(g)$ slope).

---

### 4.3 Part (ii): Effect of Loss on Three Gap Types (Benchmark 2)

#### Loss Thresholds ($w_{0,1}=1.5, w_{0,2}=2.5, \omega_p=1$)

| Gap Case | Type & Static $f_{\mathrm{mat}}$ (gap / prop) | $g_{\mathrm{grow}}$ ($|\lambda_+|=1$) | $g_{\mathrm{dom}}$ ($|\lambda_+|=|\lambda_{\mathrm{prop}}|$) | $g_{\mathrm{EP}}$ (gap closes) | Qualitative Regime |
|---|---|---:|---:|---:|---|
| **Dixon Fig. 6b–c** ($T=16, w=0.222$) | Photon-like incomp. ($0.002 / 0.998$) | **5.33** | **11.02** | $>20$ | Loss suppresses the propagating mode ($0 < g < 5.3$) |
| **Clean Photon** ($T=6, w=0.599$) | Photon-like incomp. ($0.016 / 0.984$) | **1.81** | **3.58** | $>20$ | Loss suppresses the propagating mode ($0 < g < 1.8$) |
| **Hybrid Photon** ($T=6, w=1.756$) | Hybrid incomp. ($0.261 / 0.740$) | **0.12** | **1.72** | **0.5575** | Narrow window; phase sign flipped at $g=0.40 < g_{\mathrm{EP}}$ |
| **Matter Incomp.** ($T=4, w=0.622$) | Matter-like incomp. ($0.983 / 0.017$) | **0.035** | **0.040** | **0.1025** | Early loss of dominance ($g_{\mathrm{dom}} \ll g_{\mathrm{EP}}$); no interface state at $g=0$ |
| **Complete Gap** ($T=6, w=0.983$) | Complete avoided crossing ($\approx 0.50$) | **0.2125** | N/A | $>20$ | Fine-tuned input only ($C_{\mathrm{gen}}\approx 1.0$, $C_{\mathrm{ft}}\le 2.64$) |

#### Representative Loss Sweeps (Temporal Interface $N_1 = N_2 = 20$ for incomplete, $12$ for complete; generic input $\psi_0 = (1,1,1,1)^T$ vs. fine-tuned; `N/A` when dominant multiplier is a complex-conjugate pair)

| Gap Case | $g$ | $w_c$ | $|\lambda_{\mathrm{gap},\pm}|$ | $|\lambda_{\mathrm{prop}}|$ | Dom? | $\operatorname{sgn}(\varphi_1, \varphi_2)$ | $|\varphi_{20}-\varphi_\infty|$ | Gen. $C_{\mathrm{min}}$ / $C_{\mathrm{end}}$ (floor) | Fine-tuned $C_{\mathrm{min}}$ |
|---|---:|---:|---|---:|:---:|:---:|---:|---:|---:|
| **Dixon $T=16$** | 0.00 | 0.2235 | 1.113, 0.899 | **1.000** | Yes | $(-1,+1)$ | 0.455 | 2.24 / 2.11 (0.446) | 4.15 |
| ($w_{\mathrm{mid}}=0.222$) | 0.05 | 0.2235 | 1.114, 0.899 | **0.670** | Yes | $(-1,+1)$ | 0.178 | **2.28 / 2.28** (**0.262**) | **9.09** |
| | 0.10 | 0.2234 | 1.114, 0.899 | **0.449** | Yes | $(-1,+1)$ | 0.164 | **2.33 / 2.33** (**0.256**) | **9.10** |
| | 0.40 | 0.2229 | 1.107, 0.890 | **0.041** | Yes | $(-1,+1)$ | **0.125** | 1.98 / 1.98 (0.243) | 7.78 |
| **Clean Photon** | 0.00 | 0.5984 | 1.164, 0.859 | **1.000** | Yes | $(-1,+1)$ | 0.0603 | 2.32 / 1.16 (0.432) | 2.32 |
| ($T=6, w_{\mathrm{mid}}=0.599$) | 0.02 | 0.5984 | 1.162, 0.858 | **0.943** | Yes | $(-1,+1)$ | **0.0077** | **5.55** / 3.88 (0.154) | 6.88 |
| | 0.05 | 0.5984 | 1.159, 0.856 | **0.864** | Yes | $(-1,+1)$ | 0.0121 | **5.33 / 5.33** (**0.087**) | **19.07** |
| | 0.10 | 0.5984 | 1.154, 0.853 | **0.747** | Yes | $(-1,+1)$ | 0.0167 | **4.87 / 4.87** (**0.085**) | **17.51** |
| | 0.20 | 0.5984 | 1.144, 0.847 | **0.557** | Yes | $(-1,+1)$ | 0.0183 | 3.96 / 3.96 (0.080) | 14.60 |
| **Hybrid $T=6$** | 0.02 | 1.7062 | 1.152, 0.821 | 0.969 | Yes | $(+1,+1)$ | 0.0845 | 1.06 / 0.81 (0.887) | 1.33 |
| ($w_{\mathrm{mid}}=1.756$) | 0.15 | 1.7514 | 0.957, 0.687 | 0.786 | Yes | $(+1,+1)$ | 0.0253 | 0.07 / 0.07 (decay) | 0.40 |
| | **0.40** | 1.7888 | **0.662, 0.513** | 0.517 | Yes | **$(-1,+1)$*** | 2.15 | 0.00 / 0.00 (decay) | 0.00 |
| **Matter $T=4$** | 0.00 | 0.6400 | 1.059, 0.944 | 1.000 | Yes | $(-1,-1)$ | 0.894 | 1.02 / 0.08 (0.979) | 1.00 |
| ($w_{\mathrm{mid}}=0.622$) | 0.05 | 0.6400 | **0.967**, 0.876 | **0.983** | **No** | N/A (cplx) | N/A | 1.23 / 0.44 (decay) | 1.12 |
| | 0.10 | 0.6220 | 0.850, 0.843 | **0.967** | **No** | N/A (cplx) | N/A | 0.81 / 0.81 (decay) | 0.51 |
| **Complete $T=6$** | 0.00 | 0.9830 | (quartet) | 1.222 | Yes | N/A (cplx) | N/A | 1.06 / 0.14 (0.940) | 1.21 |
| ($w_{\mathrm{mid}}=0.983$) | 0.10 | 0.9830 | (quartet) | 1.084 | Yes | N/A (cplx) | N/A | **0.99** / 0.38 (1.011) | **2.64** |
| | 0.30 | 0.9830 | (quartet) | 0.953 | **No** | N/A (cplx) | N/A | 0.60 / 0.60 (decay) | 0.58 |

*\*Notes:* (i) In `Hybrid T=6` ($w=1.756$), $\operatorname{sgn}(\sin\varphi_\infty)$ actually double-flips before $g_{\mathrm{EP}} = 0.5575$ ($E_+ = 0$ crossing in $g \in (0.36, 0.38)$ flipping $+1 \to -1$, and $\tilde H_+ = 0$ crossing in $g \in (0.46, 0.48)$ flipping back $-1 \to +1$). (ii) In `Matter T=4`, $w \in [0.615, 0.640]$ has $\operatorname{sgn} = (-1,-1)$ and no interface state even at $g = 0$; it shows loss of the phase readout, not destruction of an interface state, at $g_{\mathrm{dom}} = 0.040 \ll g_{\mathrm{EP}} = 0.1025$. (iii) Whenever the dominant multiplier is a complex-conjugate pair (`Complete T=6`, `Matter T=4` at $g \ge 0.05$), $\varphi_\infty$ and $\operatorname{sgn}(\sin\varphi_\infty)$ are undefined (`N/A (cplx)`).

**Finite-$N$ convergence verification (Theorem 4, Clean Photon $T=6, w=0.599$):**
- $g = 0.00$: $|\lambda_2/\lambda_1| = 0.8594$, theoretical decay slope $\ln|\lambda_2/\lambda_1| = -0.1515$ vs. empirical fit $-0.1779$; $|\Delta\varphi_{20}| = 6.03\times 10^{-2}$.
- $g = 0.05$: $|\lambda_2/\lambda_1| = 0.7456$, theoretical slope **$-0.2936$** vs. empirical **$-0.2961$** (0.8% agreement); $|\Delta\varphi_{20}| = 1.21\times 10^{-2}$ ($5\times$ smaller than at $g=0$).
- $g = 0.15$: $|\lambda_2/\lambda_1| = 0.7400$, theoretical slope **$-0.3011$** vs. empirical **$-0.2993$** (0.6% agreement).

---

### 4.4 Part (iii): Mismatch and Disorder at One Photon-Like Gap (Benchmarks 3–5)

#### A. Inter-PTC Modulation Mismatch $\Delta m \times$ Loss $g$ ($T=6$, $N_1 = N_2 = 18$, generic input, resonant $w_c(\Delta m)$)
Short-time trough contrast $C_{\mathrm{min}}$ and end-of-window contrast $C_{\mathrm{end}}$ across $\Delta m \in \{-0.50, -0.30, -0.15, 0.00, +0.15, +0.30, +0.50\}$:
- $g = 0.00$: $C_{\mathrm{min}} = [1.63,\; 1.72,\; 1.76,\; 1.84,\; 1.81,\; 1.86,\; 1.82]$, $C_{\mathrm{end}} = [1.53,\; 1.46,\; 1.17,\; 0.81,\; 0.49,\; 0.28,\; 0.13]$ (undamped propagating floor + regrowth).
- $g = 0.08$: $C_{\mathrm{min}} = [2.56,\; 3.07,\; 3.45,\; 3.79,\; 4.09,\; 4.37,\; 4.64]$, **$C_{\mathrm{end}} = [2.56,\; 3.07,\; 3.45,\; \mathbf{3.79},\; 2.89,\; 1.73,\; \mathbf{0.78}]$** (regrowth is stronger for positive mismatch: while the matched overlap $|\langle L_2^+|R_1^+\rangle| \le 6.8\times 10^{-4}$ deepens the initial post-interface trough $C_{\mathrm{min}}$ smoothly at $w_c(\Delta m) \in [0.5937, 0.6021]$, increasing $\Delta m > 0$ raises $|\lambda_+^{(2)}|$ and pulls $N_{\mathrm{regrow}}$ below $N_2 = 18$, driving end-of-window regrowth $C_{\mathrm{end}} \to 0.78$ whereas $\Delta m \le 0$ keeps decaying with $C_{\mathrm{end}} = C_{\mathrm{min}} \ge 2.56$).
- $g = 0.15$: $C_{\mathrm{min}} = [2.23,\; 2.69,\; 3.02,\; 3.33,\; 3.61,\; 3.85,\; 4.09]$, $C_{\mathrm{end}} = [2.23,\; 2.69,\; 3.02,\; 3.33,\; 3.61,\; 2.14,\; 0.97]$.

#### B. Full $4\times 4$ Combined Lorentz Dispersion + Loss $g$ + Temporal Timing/Amplitude Disorder $W_{\mathrm{dis}}$ (200 realizations/point, $T=6, N_1=N_2=16$)

Each cell perturbs all four parameters independently: $w_{0,j}^{(n)} = w_{0,j}(1 + W_{\mathrm{dis}} u_{j,n})$, $\mathcal{T}_j^{(n)} = \mathcal{T}_j(1 + W_{\mathrm{dis}} v_{j,n})$ with $u, v \sim U[-0.5, 0.5]$ (simultaneously breaking periodicity and time-inversion symmetry):

| Loss $g$ | Metric | $W_{\mathrm{dis}} = 0.00$ | $W_{\mathrm{dis}} = 0.03$ | $W_{\mathrm{dis}} = 0.06$ | $W_{\mathrm{dis}} = 0.10$ | $W_{\mathrm{dis}} = 0.16$ | $W_{\mathrm{dis}} = 0.25$ |
|---:|---|---:|---:|---:|---:|---:|---:|
| **0.00** | Exit-phase sign fidelity | 1.00 | 1.00 | 1.00 | 0.99 | 0.96 | 0.92 |
| | Interface survival ($C_{\mathrm{min}} > 2$) / med $C_{\mathrm{min}}$ | 0.00 / 1.58 | 0.02 / 1.64 | 0.12 / 1.60 | 0.17 / 1.62 | 0.15 / 1.42 | 0.08 / 1.31 |
| **0.03** | Exit-phase sign fidelity | **1.00** | **1.00** | **1.00** | **1.00** | **0.99** | **0.95** |
| | Interface survival ($C_{\mathrm{min}} > 2$) / med $C_{\mathrm{min}}$ | **1.00 / 3.15** | **1.00 / 2.95** | **0.88 / 2.63** | **0.58 / 2.15** | 0.40 / 1.78 | 0.24 / 1.49 |
| **0.08** | Exit-phase sign fidelity | **1.00** | **1.00** | **1.00** | **1.00** | **0.98** | **0.98** |
| | Interface survival ($C_{\mathrm{min}} > 2$) / med $C_{\mathrm{min}}$ | **1.00 / 2.85** | **1.00 / 2.83** | **0.89 / 2.72** | **0.69 / 2.37** | 0.45 / 1.89 | 0.31 / 1.56 |
| **0.15** | Exit-phase sign fidelity | **1.00** | **1.00** | **1.00** | **1.00** | **0.98** | **0.98** |
| | Interface survival ($C_{\mathrm{min}} > 2$) / med $C_{\mathrm{min}}$ | **1.00 / 2.52** | **0.96 / 2.49** | **0.80 / 2.48** | **0.63 / 2.19** | 0.40 / 1.83 | 0.26 / 1.47 |
| **0.30** | Exit-phase sign fidelity | 1.00 | 1.00 | 1.00 | 1.00 | 0.97 | 0.94 |
| | Interface survival ($C_{\mathrm{min}} > 2$) / med $C_{\mathrm{min}}$ | 0.00 / 1.94 | 0.39 / 1.93 | 0.40 / 1.90 | 0.39 / 1.81 | 0.34 / 1.66 | 0.26 / 1.42 |

At this gap and modulation, the exit-phase sign keeps $\ge 92\%$ fidelity up to $W_{\mathrm{dis}} = 0.25$ for all $g \in [0, 0.30]$, while the interface contrast is much less robust ($58\%$–$69\%$ of realizations with $C_{\mathrm{min}} > 2$ at $W_{\mathrm{dis}} = 0.10$ for $g = 0.03$–$0.15$). The two diagnostics decouple under disorder. At $N=16$ cycles the clean contrast exceeds 2 for $g=0.03$–$0.15$; the upper edge depends on cycle number and moves up with $N$, bounded by the loss of net growth at $g=1.8$. The low values at $g=0$ and $g=0.30$ therefore depend on the cycle number and on the cut $C_{\mathrm{min}} > 2$, and do not mark a phase boundary. These data do not establish a bulk–boundary correspondence.

#### C. Disordered Chiral Model of Yang et al. [5] with Loss $\gamma$ and Timing Disorder $W_{\mathrm{time}}$ (Benchmark 4)
Reproducing Yang et al. (`arXiv:2612.23628`, $n_1=2, n_2=2.05, \bar t = 1$) gives critical disorder $W_0 = 1.770$ (vs. $1.758$ reported in [5]) with localization length $\xi(3.5) = 9.4$ cells on $N = 64$ cells (40 realizations/point; the dip is a median over realizations):

| $(\gamma, W_{\mathrm{time}})$ | Trivial ($W_{\mathrm{amp}} = 0$): $\nu_{\mathrm{chiral}}$, $\nu_{\mathrm{loc}}$, midgap dip | Disorder-induced regime ($W_{\mathrm{amp}} = 3.5$): $\nu_{\mathrm{chiral}}$, $\nu_{\mathrm{loc}}$, $\mu_{\mathrm{loc}}$, midgap dip |
|---|---|---|
| $(0.00, 0.00)$ (Yang et al. limit) | $\nu_{\mathrm{ch}} = 0.03$, $\nu_{\mathrm{loc}} = 0.00$, dip $= 16.63$ (amplified) | $\nu_{\mathrm{ch}} = 0.60 \pm 0.41$, $\nu_{\mathrm{loc}} = 0.65$, $\mu_{\mathrm{loc}} = 0.070$, dip $= 0.049$ |
| $(0.00, 0.30)$ (30% chiral-breaking jitter) | $\nu_{\mathrm{ch}} = 0.25$, $\nu_{\mathrm{loc}} = \mathbf{0.00}$, dip $= 6.37$ | $\nu_{\mathrm{ch}} = 0.59 \pm 0.14$, $\nu_{\mathrm{loc}} = 0.47$, $\mu_{\mathrm{loc}} = 0.077$, **dip $= 0.034$** |
| $(0.20, 0.00)$ (strong uniform loss) | $\nu_{\mathrm{ch}} = 0.03$, $\nu_{\mathrm{loc}} = 0.00$, dip $= 2.50$ | $\nu_{\mathrm{ch}} = 0.53 \pm 0.87$, $\nu_{\mathrm{loc}} = 0.42$, $\mu_{\mathrm{loc}} = 0.062$, **dip $= 0.003$** |
| $(0.20, 0.30)$ (combined loss + chiral breaking) | $\nu_{\mathrm{ch}} = 0.28$, $\nu_{\mathrm{loc}} = \mathbf{0.00}$, dip $= 2.90$ | $\nu_{\mathrm{ch}} = 0.57 \pm 0.18$, $\nu_{\mathrm{loc}} = 0.55$, $\mu_{\mathrm{loc}} = 0.074$, **dip $= 0.004$** |

In the trivial phase the localizer average stays at $0$ while the chiral winding drifts from $0.03$ to $0.25$–$0.28$ under timing disorder. In the disorder-induced regime the localizer average is 0.4–0.65 at 64 cells, far from the integer expected for a topological phase, even without loss, so this test is inconclusive. The dip is a median and does not describe the mean, which can be dominated by a few realizations.

---

## 5. Reproduction Command

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
  python3 solve_pc012516.py
```
Dependencies: `numpy`, `scipy`. Runs in ~2.1 min on 2 CPU cores and generates `results_pc012516.json`, `table_hopfield_dichotomy.csv`, `table_4x4_robustness_phase_diagram.csv`, and `table_temporal_tai_loss_disorder.csv`.

---

## 6. Scope, Weakest Step, and What Remains Open

### Scope
Applies to 1D spatially homogeneous, linear, time-modulated media described by Maxwell's equations coupled to a single Lorentz oscillator with damping $g \ge 0$, optional conductivity $\sigma_c \ge 0$, binary or smooth-ramp periodic modulation, finite cycle count $N$, inter-PTC modulation mismatch $\Delta m$, and per-cell temporal disorder (both chiral-preserving and chiral-breaking).

### Weakest Step
1. **Effective tight-binding mapping for the disordered temporal spectral localizer (Benchmark 4):** The temporal spectral localizer $M_{\mathrm{loc}}$ in Benchmark 4 is constructed on Yang et al.'s discretized temporal SSH Hamiltonian with leading-order timing-detuning and loss terms rather than directly from a continuous-time $4\times 4$ differential Floquet–Maxwell operator (which is infinite-dimensional in time). Furthermore, at $N = 64$ cells and $W_{\mathrm{amp}} = 3.5$ ($\xi = 9.4$ cells), the average $\langle\nu_{\mathrm{loc}}\rangle$ is only $0.42$–$0.65$, so the test is inconclusive.
2. **Single-resonance Lorentz dispersion & static-vacuum exit:** We analyzed single-pole Lorentz dispersion with time-modulated $\omega_0(t)$ and vacuum exit phase $\varphi$; multi-pole Drude–Lorentz dispersion (e.g., ENZ transparent conducting oxides with modulated plasma frequency $\omega_p(t)$ and carrier relaxation) introduces additional polariton branches and non-instantaneous relaxation kernels.
3. **Perturbative vs. exact $g_{\mathrm{dom}}, g_{\mathrm{grow}}$ formulas:** Theorem 3's analytical threshold formulas use leading-order Hopfield perturbation theory (valid for small $g$); the thresholds in Section 4.3 are computed from the full monodromy matrix.

### What Remains Open
- A bulk–boundary correspondence, or a quantized invariant, for the lossy dispersive crystal; disorder studies beyond one photon-like gap at one modulation.
- Constructing a direct continuous-time differential spectral localizer for finite $4\times 4$ dispersive Maxwell–Lorentz PTCs without reducing to a tight-binding temporal SSH approximation.
- Extending the loss analysis and exit-phase diagnostics to multi-resonance Drude–Lorentz media with modulated $\omega_p(t)$ (ITO/AZO optical PTCs), spatially finite slabs (coupling temporal and spatial boundaries), and nonlinear saturation / quantum noise effects.

---

## 7. References

1. Z. Dong, X. Chen, and L. Yuan, *Time-Varying Photonics: A Review of Theory, Phenomena, and Experimental Platforms*, `arXiv:2611.13764` (Nov 2026), Sec. 6 (*Conclusions and outlook*, p. 85).
2. J. Xiong, X. Zhang, L. Duan, J. Wang, Y. Long, H. Hou, L. Yu, L. Zou, and B. Zhang, *Observation of wave amplification and temporal topological state in a genuine/non-synthetic photonic time crystal*, `arXiv:2507.02223` / Nat. Commun. **16**, 11182 (2025), Sec. III & Fig. 4 (pp. 8–10).
3. T. Sheppard, C. B. B. Camacho, S. Weidemann, A. Szameit, J. Feis, F. Schindler, and H. M. Price, *Topological Localisation in Time from PT Symmetry*, `arXiv:2509.06679v3` (Jul 2026), Summary & Results (pp. 1–4).
4. B. Dixon, C. M. Hooper, I. R. Hooper, and S. A. R. Horsley, *Revisiting "edge states" in photonic time crystals: the role of dispersion*, `arXiv:2612.01973v1` (Dec 1, 2026), Sec. II–IV, Eqs. (24)–(42), Figs. 5–7 (pp. 7–12).
5. Y. Yang, Z. Li, L. Zou, Y. Liu, Y. Yang, F. J. Garcia-Vidal, Y. Luo, and H. Hu, *Disorder Induced Topological Phase Transition in Time Photonic Crystals*, `arXiv:2612.23628` (Dec 2026), Sec. 2, Eqs. (1)–(5), Figs. 1–4 (pp. 4–9).
6. X. Gao, X. Zhao, J. Wang, X. Ma, and T. Dong, *Topological invariant of non-Hermitian space-time modulated photonic crystals*, `arXiv:2412.20636` (Dec 2024), pp. 1–3.
7. J. Jiang et al., *Broadband temporal localization and delocalized temporal edge states in time photonic crystals*, `arXiv:2603.15115` (Mar 2026).
8. C. M. Hooper, *Partial Quantisation of Non-Hermitian Berry Phases in Time-Varying Media*, `arXiv:2605.10329` (May 2026).
9. T. F. Allard, J. E. Sustaeta-Osuna, F. J. García-Vidal, and P. A. Huidobro, *Broadband Dipole Absorption in Dispersive Photonic Time Crystals*, Phys. Rev. Lett. **136**, 106903 (2026), `arXiv:2508.04619`. (Loss and exceptional points in dispersive momentum gaps.)
