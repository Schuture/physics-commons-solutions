# Solution: PC-010110 — Free fall in the metric reconstructed from bulk entanglement

## Verdict and Exact Claim

**Verdict: `result` — Answer to the open question is NO in general** (with a sharp positive characterization of the restricted subclass in which spatial geodesics do match).

**Exact statement.** Let a background semiclassical state $|\Omega\rangle$ of a local quantum field theory (or lattice regularization thereof) be used to reconstruct a spatial geometry $h_{ij}^{\mathrm{ent}}(x)$ via any of the standard bulk-entanglement prescriptions:
- **(P1) CCM mutual-information distance** (Cao–Carroll–Michalakis, arXiv:1606.08444): $w(p,q)=\ell_{\mathrm{RC}}\Phi(I(A_p:A_q)/I_0)$ with shortest-path metric (and/or MDS embedding), using $\Phi(u)=-\log u$ for gapped states and $\Phi(u)=u^{-1/(2d)}$ for gapless free-fermion states;
- **(P2) Entanglement-area / Radon-transform metric** (Cao–Carroll, arXiv:1712.02803): $\mathcal{A}(\mathbf{B},\bar{\mathbf{B}})=\frac{1}{2\alpha}I(\mathbf{B}:\bar{\mathbf{B}})$;
- **(P3) Modular-Hamiltonian / entanglement-contour metric**: extracting a local velocity/metric from $K_A=-\log\rho_A$ (e.g. its curved-space Bisognano–Wichmann kernel).

Then a localized probe wave packet evolved by the underlying Hamiltonian $H$ does **not** in general approach a geodesic of the Lorentzian spacetime metric reconstructed independently from $|\Omega\rangle$'s entanglement in the semiclassical probe limit. We prove and verify numerically three independent obstructions, plus one positive control theorem:

1. **Theorem 1 (Lapse-blindness of massive free scalar and Dirac fields, all $d\ge 1$).** On any static curved spacetime $ds^2=-N(x)^2 dt^2 + h_{ij}(x)dx^i dx^j$ with smooth complete $(\Sigma,h)$, smooth positive lapse $0<N_{\min}\le N(x)\le N_{\max}<\infty$, and bounded $|W_N|=|\nabla_h^2(N^{1/2})/N^{1/2}|\le C_N<\infty$, the ground-state equal-time two-point functions of a minimally coupled massive scalar field of constant bare mass $m_0$ satisfy (for every $x\neq y$)
   $$\lim_{m_0\to\infty}\!\left(-\frac{1}{m_0}\ln\langle\phi(x)\phi(y)\rangle\right) = \lim_{m_0\to\infty}\!\left(-\frac{1}{m_0}\ln|\langle\pi(x)\pi(y)\rangle|\right) = d_h(x,y),$$
   **completely independent of $N(x)$** (even for $O(1)$ variations of $N$). For a minimally coupled massive Dirac field, $H_D = N(x)^{1/2}(D_h+m_0\beta)N(x)^{1/2}$ **exactly** (including spin connection), yielding the exact resolvent integral representation with the same $\omega/N(x)$ structure. Thus in the semiclassical limit $m_0 L_{\mathrm{curv}}\gg 1$, the CCM prescription (P1) (at fixed UV spacing $a$) rigorously recovers only $h_{ij}(x)$ (up to a constant factor) and is blind to $N(x)$ (with $O((m_0 L_{\mathrm{curv}})^{-2})$ error at fixed separation near a stationary point of $N$, and $O((m_0 L_{\mathrm{curv}})^{-1})$ prefactor error in radial decay ratios). For (P2) area-law entropy $S(B)$ and (P3) modular Hamiltonian $K_A$ in a gapped state, correlations across $\partial B$ are exponentially localized within $O(m_0^{-1})$ of $\partial B$, where $N(y)/N(x)\to 1$ cancels the $[N(x)N(y)]^{-1/2}$ prefactors (and constant $N_0$ cancels identically from $\rho_A$); this lapse-blindness of $S_{\mathrm{half}}$ and $K_{\mathrm{cut}}$ is verified numerically in Table 1A ($O((m_0 L_c)^{-2})$). Consequently:
   - With the canonical unit-lapse foliation metric $ds^2_{\mathrm{rec}}=-dt^2+h_{ij}^{\mathrm{ent}}(x)dx^i dx^j$, probe wave packets fail free fall at $O(1)$: bound orbits vs straight-line escape and Shapiro delay in (1+1)D, $O(1)$ gravitational lensing vs zero deflection in (2+1)D, and **half** the Einstein light-bending angle in the weak-field null limit $r_s/b\ll 1$ ($\Delta\theta_{\mathrm{ent}}\simeq -r_s/b$ vs $\Delta\theta_{\mathrm{dyn}}\simeq -2r_s/b$ in (2+1)D equatorial isotropic Schwarzschild; finite-window ratio `0.4930` at $b=10$, $r_s=0.16$).
   - Even if an arbitrary *unknown* lapse $N(x)$ is allowed on top of the reconstructed spatial slices $h_{ij}^{\mathrm{ent}}(x)$, the state's entanglement cannot identify $N(x)$: infinitely many distinct lapse profiles produce the same asymptotic entanglement metric yet completely different probe trajectories.

2. **Theorem 2 (Exact all-orders state-blindness for gapless CFTs — Möbius $\mathrm{SO}(2,d+1)$ deformation).** To rule out the loophole that long-range gapless entanglement (especially the modular Hamiltonian $K_A$) might recover $N(x)$:
   - On the continuum Lorentzian cylinder $\mathbb{R}_t\times S^d$ ($d\ge 1$), for any CFT, the strictly positive Möbius Hamiltonian $H_{\mathrm{M}}(\beta)=\int_{S^d}d\Omega\,[\cosh(2\beta)-\sinh(2\beta)\cos\theta]\,T_{00}(\Omega)$ is unitarily equivalent to $H_0$ via the $\mathrm{SO}(2,d+1)$ boost $U_\beta=e^{-2\beta J_{-1,d+1}}$ leaving the vacuum $|0\rangle$ invariant. Every entanglement functional — (P1), (P2), (P3), all Rényi entropies, and all reduced density matrices $\rho_A$ — is **identically** independent of $\beta$, while null wave packets follow $\tan(\theta(t)/2)=e^{-2\beta}\tan((\tilde{\theta}_0+t)/2)$ (speed ratio $e^{4\beta}$).
   - On the **finite** periodic 1+1D free-fermion Möbius chain ($L\ge 4$ even, APBC for $L\equiv 0\pmod 4$, PBC for $L\equiv 2\pmod 4$, strictly positive bonds $v_j(\beta)\ge e^{-2|\beta|}>0$, no open boundary), we prove $[H_{\mathrm{M}}(\beta), P_-(H_0)]=0$ and $\det h_{\mathrm{M}}(\beta)\neq 0$ for all $\beta\in\mathbb{R}$, so $|\Omega_{\mathrm{M}}(\beta)\rangle = |\Omega_0\rangle$ **identically at every finite $L$**. Numerically, `max|C(β)-C(0)| ~ 1e-15` and `max|I(β)-I(0)| ~ 2e-15` while the wave-packet trajectory diverges from the flat entanglement geodesic by `1.816 rad` ($\beta=0.5$, $v_{\max}/v_{\min}=7.39$) and `3.026 rad` ($\beta=1.0$, $v_{\max}/v_{\min}=54.60$).
   - **Caveat noted explicitly:** $ds^2_\beta=-N_\beta^2 dt^2 + d\Omega_d^2$ is conformally equivalent to the flat cylinder $-dt^2+d\Omega_d^2$, so Theorem 2 rules out state-only recovery of $N_\beta$ in the fixed $(t,\Omega)$ coordinates (including via $K_A$), while Theorem 1 covers non-conformally-flat lapses with nonzero curvature $R_{0i0j}=-\partial_i\partial_j\Phi$ and Schwarzschild lensing.

3. **Comparison with arXiv:2602.15524 and mass-barrier / two-species tests:**
   - For the **generic** inhomogeneous 1+1D massless XX chain (smooth Gaussian bump $v(x)$ and the exact Rindler-horizon profile Eq. (4) of arXiv:2602.15524), the equal-time correlator obeys $|C_{ij}|\simeq[\pi\sqrt{v(x_i)v(x_j)}|\tilde{x}(x_j)-\tilde{x}(x_i)|]^{-1}$ (with $\tilde{x}=\int dx/v(x)$, up to the OBC sine factor). Hence local CCM ($\Phi(u)=u^{-1/2}$, shortest path) gives the flat metric $h^{\mathrm{MI}}_{xx}=1$ (blind to $v(x)$ and to the Rindler horizons), macroscopic $d_{\mathrm{MI}}(i,j)=I(i:j)^{-1/2}$ violates path additivity by 61% (encoding the Schwarzian of $\tilde{x}$), while the unclipped **modular Hamiltonian** $K_A$ on a finite interval shows weak (~0.1–1%) non-trivial sensitivity to non-Möbius $v(x)$ matching the curved-space Bisognano–Wichmann prediction $\beta_{\mathrm{cft}}(\tilde{x})v(x)/\beta_{\mathrm{flat}}(x)$ (unlike Theorem 2, though the near-cut slope $2\pi d_{\mathrm{cut}}$ is universally independent of $v(x_{\mathrm{cut}})$).
   - For a **single-species** massive field with $N=1, h_{ij}=\delta_{ij}$ and spatially varying mass $m(x)$, (P1) recovers $h^{\mathrm{MI}}_{xx}=(2\ell_{\mathrm{RC}}m(x))^2$, which matches the spatial part of the Jacobi metric $ds^2_{\mathrm{dyn}}=m(x)^2(-dt^2+dx^2)$, yet unit-lapse reconstruction misses the mass-barrier bounce at $m(x_{\mathrm{turn}})=E$.
   - For a **two-species** free theory on flat space $ds^2=-dt^2+d\vec{x}^2$ containing a light field of spatially varying mass $m_1(x)$ and a heavier probe field $m_2>\max_x m_1(x)$, (P1) is dominated by the lighter field and yields $h^{\mathrm{MI}}_{ij}(x)=(2\ell_{\mathrm{RC}}m_1(x))^2\delta_{ij}$, whereas the $m_2$-probe moves in straight lines. **No** single lapse function $N(x)$ makes both massless and massive probes (or massive probes at two distinct speeds) travel on straight lines in $-N(x)^2 dt^2 + m_1(x)^2\delta_{ij}dx^i dx^j$ unless $m_1$ and $N$ are constant.

4. **Theorem 3 (Positive subclass & control).** When a single massive free relativistic field has **spatially constant** bare mass $m_0$ and **spatially constant** lapse $N(x)=N_0$ (zero shift) on a smooth complete spatial metric $h_{ij}(x)$, the CCM mutual-information distance (P1) with $\Phi(u)=-\log u$ recovers $h_{ij}(x)$ up to the global constant $(2m_0\ell_{\mathrm{RC}})^2$ in the limit $m_0 L_{\mathrm{curv}}\to\infty$ at fixed UV spacing $a$ (with $O((m_0 a)^2)$ lattice distortion), and probe wave packets of all energies (timelike and null) approach geodesics of $ds^2_{\mathrm{ent}}=-dt^2+c_{\mathrm{ent}}^{-2}h_{ij}^{\mathrm{MI}}(x)dx^i dx^j$ with constant speed calibration $c_{\mathrm{ent}}=2m_0\ell_{\mathrm{RC}}/N_0$. Verified numerically in (2+1)D (`spatial_only` control).

---

## Detailed Derivations

### 1. Proof of Theorem 1A (Massive Free Scalar Lapse-Blindness)

Consider a minimally coupled real scalar field of constant bare mass $m_0>0$ on $(M=\mathbb{R}_t\times\Sigma,\, ds^2=-N(x)^2 dt^2 + h_{ij}(x)dx^i dx^j)$ with $\mathcal{L}=-\frac{1}{2}\sqrt{-g}(g^{\mu\nu}\partial_\mu\phi\partial_\nu\phi+m_0^2\phi^2)$. Writing $\sqrt{-g}=N\sqrt{h}$, the canonical momentum is $\pi=(\sqrt{h}/N)\dot{\phi}$. Setting $\hat{\pi}=h^{-1/2}\pi$ (so $[\phi(x),\hat{\pi}(y)]=i\delta_h(x,y):=i\delta^d(x-y)/\sqrt{h(y)}$), the Hamiltonian on $L^2(\Sigma,\sqrt{h}\,d^d x)$ is
$$H = \frac{1}{2}\int_\Sigma d^d x\,\sqrt{h}\,\big[N\hat{\pi}^2 + \phi\,\mathcal{V}\,\phi\big], \qquad \mathcal{V} = -\frac{1}{\sqrt{h}}\partial_i(N\sqrt{h}\,h^{ij}\partial_j) + N m_0^2.$$
Here $T=N$ (positive multiplication operator) and $A=(T^{1/2}\mathcal{V}T^{1/2})^{1/2}>0$. The exact ground-state equal-time correlators are $\langle\phi\phi\rangle = \frac{1}{2}T^{1/2}A^{-1}T^{1/2}$ and $\langle\hat{\pi}\hat{\pi}\rangle = \frac{1}{2}T^{-1/2}AT^{-1/2}$. Using $\frac{1}{2}A^{-1}=\frac{1}{\pi}\int_0^\infty (\omega^2+A^2)^{-1}d\omega$ and $\frac{1}{2}A=\frac{1}{\pi}\int_0^\infty A^2(\omega^2+A^2)^{-1}d\omega = \frac{1}{\pi}\int_0^\infty [1-\omega^2(\omega^2+A^2)^{-1}]d\omega$:
$$T^{1/2}(\omega^2+T^{1/2}\mathcal{V}T^{1/2})^{-1}T^{1/2} = (\omega^2 N^{-1} + \mathcal{V})^{-1} =: \mathcal{L}_\omega^{-1}.$$
Conjugating $\mathcal{L}_\omega$ by $N^{-1/2}$ eliminates all first derivatives identically:
$$N^{-1/2}\mathcal{L}_\omega N^{-1/2} = -\nabla_h^2 + m_0^2 + W_N(x) + \frac{\omega^2}{N(x)^2}, \qquad W_N(x) := \frac{\nabla_h^2(N^{1/2})}{N^{1/2}} = \frac{\nabla_h^2 N}{2N} - \frac{|\nabla_h N|^2}{4N^2},$$
where $\nabla_h^2 = \frac{1}{\sqrt{h}}\partial_i(\sqrt{h}h^{ij}\partial_j)\le 0$ is the Laplace–Beltrami operator. (Sign check on 1D $N=e^{2x}$, $\psi=1$: $N^{-1/2}[-\partial_x(N\partial_x N^{-1/2})]=e^{-x}[-\partial_x(-e^x)]=+1$, matching $\nabla^2(N^{1/2})/N^{1/2}=\partial_x^2(e^x)/e^x=+1$.) Letting $G_\omega(x,y)$ be the integral kernel of $(-\nabla_h^2 + m_0^2 + W_N + \omega^2/N^2)^{-1}$ on $L^2(\Sigma,\sqrt{h}\,d^d x)$, we obtain the exact identities:
$$\langle\phi(x)\phi(y)\rangle = \frac{1}{\pi\sqrt{N(x)N(y)}}\int_0^\infty d\omega\, G_\omega(x,y),$$
$$\langle\pi(x)\pi(y)\rangle = -\frac{\sqrt{h(x)h(y)}}{\pi\,[N(x)N(y)]^{3/2}}\int_0^\infty d\omega\,\omega^2\,G_\omega(x,y) \qquad (x\neq y).$$
*(On a discrete lattice, $\langle\pi\pi\rangle = \frac{1}{\pi}\int_0^\infty d\omega\,\mathcal{V}(\omega^2 N^{-1}+\mathcal{V})^{-1}N^{-1}$ holds on the diagonal as well; verified against dense `eigh` to `1.11e-15` in Experiment 3.)*

**Exact non-perturbative bounds.** Assume $0<N_{\min}\le N(x)\le N_{\max}<\infty$ and $|W_N(x)|\le C_N<\infty$, and take $m_0^2>C_N$ with $m_\pm := \sqrt{m_0^2\pm C_N}$. By the Feynman–Kac representation $G_\omega(x,y) = \int_0^\infty dt\,\mathbb{E}_{x\to y}^t[\exp(-\int_0^t (m_0^2+W_N+\omega^2/N^2)\,ds)]\,p_h(t;x,y)$, where $p_h(t;x,y)>0$ is the strictly positive heat kernel of $e^{t\nabla_h^2}$, the pointwise bounds $m_-^2+\omega^2/N_{\max}^2 \le m_0^2+W_N+\omega^2/N^2 \le m_+^2+\omega^2/N_{\min}^2$ imply
$$\int_0^\infty dt\, e^{-t(m_+^2+\omega^2/N_{\min}^2)} p_h(t;x,y) \le G_\omega(x,y) \le \int_0^\infty dt\, e^{-t(m_-^2+\omega^2/N_{\max}^2)} p_h(t;x,y).$$
Integrating over $\omega\in(0,\infty)$ via Fubini–Tonelli (using $\int_0^\infty e^{-t\omega^2/N^2}d\omega=\frac{\sqrt{\pi}}{2}Nt^{-1/2}$ and $\int_0^\infty \omega^2 e^{-t\omega^2/N^2}d\omega=\frac{\sqrt{\pi}}{4}N^3 t^{-3/2}$) gives
$$\frac{N_{\min}}{2\sqrt{\pi N(x)N(y)}} F_{1/2}(m_+) \le \langle\phi(x)\phi(y)\rangle \le \frac{N_{\max}}{2\sqrt{\pi N(x)N(y)}} F_{1/2}(m_-),$$
$$\frac{\sqrt{h(x)h(y)}\,N_{\min}^3}{4\sqrt{\pi}\,[N(x)N(y)]^{3/2}} F_{3/2}(m_+) \le |\langle\pi(x)\pi(y)\rangle| \le \frac{\sqrt{h(x)h(y)}\,N_{\max}^3}{4\sqrt{\pi}\,[N(x)N(y)]^{3/2}} F_{3/2}(m_-),$$
where $F_\alpha(m):=\int_0^\infty t^{-\alpha}e^{-m^2 t}p_h(t;x,y)\,dt$.

**Varadhan asymptotics.** Fix $x\neq y$. By Varadhan's formula on a complete smooth Riemannian manifold, $\lim_{t\to 0^+}(-4t\ln p_h(t;x,y)) = d_h(x,y)^2$.
- *Upper bound on $-\frac{1}{m}\ln F_\alpha(m)$:* For any $\eta>0$, pick $t_0>0$ so $p_h(t;x,y)\ge e^{-(1+\eta)d_h^2/(4t)}$ on $(0,t_0]$. Restricting to $[t_*,2t_*]$ with $t_*=\frac{1}{2}\sqrt{1+\eta}\,d_h/m$ (in $(0,t_0]$ for large $m$) gives $F_\alpha(m)\ge t_*^{1-\alpha}2^{-\alpha}\exp(-\frac{3}{2}\sqrt{1+\eta}\,m d_h)$—more sharply, restricting to $[(1-\delta)t_*,(1+\delta)t_*]$ gives $\limsup_{m\to\infty}(-\frac{1}{m}\ln F_\alpha(m))\le (\frac{1+\delta}{2}+\frac{1}{2(1-\delta)})\sqrt{1+\eta}\,d_h$. Letting $\delta\to 0^+$ then $\eta\to 0^+$ yields $\le d_h(x,y)$.
- *Lower bound on $-\frac{1}{m}\ln F_\alpha(m)$:* For any $\eta,\epsilon\in(0,\frac{1}{2})$, choose $t_0>0$ so $p_h(t;x,y)\le e^{-(1-\eta)d_h^2/(4t)}$ on $(0,t_0]$. On $(0,t_0]$, $t^{-\alpha}e^{-\epsilon d_h^2/(4t)}\le M_{\alpha,\epsilon}$ is bounded independently of $m$, while by AM-GM $m^2 t + (1-\eta-\epsilon)d_h^2/(4t)\ge \sqrt{1-\eta-\epsilon}\,m d_h$, giving $\int_0^{t_0}\le M_{\alpha,\epsilon} t_0 e^{-\sqrt{1-\eta-\epsilon}\,m d_h}$. On $[t_0,\infty)$, Cauchy–Schwarz and spectral monotonicity of $t\mapsto p_h(t;x,x)$ yield $p_h(t;x,y)\le \sqrt{p_h(t_0;x,x)p_h(t_0;y,y)}=:C_0$, so $\int_{t_0}^\infty \le C_0 t_0^{-\alpha} m^{-2} e^{-m^2 t_0}$, which is subleading to $e^{-m d_h}$. Taking $-\frac{1}{m}\ln$ and letting $\eta,\epsilon\to 0^+$ yields $\liminf_{m\to\infty}(-\frac{1}{m}\ln F_\alpha(m))\ge d_h(x,y)$.

Since $m_\pm/m_0=\sqrt{1\pm C_N/m_0^2}\to 1$ and all prefactors are independent of $m_0$, we conclude
$$\lim_{m_0\to\infty}\!\left(-\frac{1}{m_0}\ln\langle\phi(x)\phi(y)\rangle\right) = \lim_{m_0\to\infty}\!\left(-\frac{1}{m_0}\ln|\langle\pi(x)\pi(y)\rangle|\right) = d_h(x,y). \qquad\square$$

**Remark on order of limits & mutual information.** Rescaling coordinates by $L_{\mathrm{curv}}$, $m_0\to\infty$ at fixed $(h,N)$ is equivalent to $m_0 L_{\mathrm{curv}}\to\infty$ at fixed $m_0$. In a lattice regularization at spacing $a$ with $m_0 a$ held fixed (so single-mode symplectic eigenvalues $\nu_x>1/2$ stay strictly bounded away from $1/2$ and the Gaussian mutual information obeys $I(x:y)=\Theta(\langle\phi_x\phi_y\rangle^2+\langle\pi_x\pi_y\rangle^2)$ as $d_h/a\to\infty$), the CCM distance $d_{\mathrm{MI}}(x,y)=-\ell_{\mathrm{RC}}\ln(I(x:y)/I_0)$ approaches $2m_0\ell_{\mathrm{RC}}\,d_h(x,y)$ up to $O(\text{arsinh}(m_0 a/2)/(m_0 a/2)-1)=O((m_0 a)^2)$ lattice distortion, completely independent of $N(x)$. Notice the prefactors $N(x)^{-1/2}N(y)^{-1/2}$ and $(\int_\gamma N^{-2}ds)^{-1/2}$ yield an $O((m_0 L_{\mathrm{curv}})^{-1})$ correction to the differential decay ratio $-\frac{1}{m_0}\partial_r\ln G_\phi$, and at fixed separation near a stationary point of $N$ an $O((m_0 L_{\mathrm{curv}})^{-2})$ correction (see Tables 1A and 3.1).

**Linearized perturbation formula (1D/general $d$ flat spatial metric, $N(x)=1+\varepsilon\Phi(x)$).** Expanding $T^{1/2}VT^{1/2}=(-\nabla^2+m_0^2)+\varepsilon[-\partial_i(2\Phi\partial_i)+2\Phi m_0^2-\frac{1}{2}\nabla^2\Phi]+O(\varepsilon^2)$ and solving $\Omega A_1+A_1\Omega = (T^{1/2}VT^{1/2})_1$ in momentum space ($\Omega=\sqrt{-\nabla^2+m_0^2}$) gives
$$\langle p|\,\delta\langle\phi\phi^T\rangle\,|k\rangle = \varepsilon\,\tilde{\Phi}(p-k)\,\frac{\omega_p\omega_k - p\cdot k - m_0^2}{2\omega_p\omega_k(\omega_p+\omega_k)} + O(\varepsilon^2).$$
Expanding for small $q=p-k$ with $P=(p+k)/2$, $\omega_p\omega_k-p\cdot k-m_0^2 = \frac{1}{2}(q^2-(P\cdot q)^2/\omega_P^2)+O(q^4)$, which vanishes at both $O(q^0)$ and $O(q^1)$ and is directly proportional to the linearized Riemann curvature $R_{0a0b}=-\partial_a\partial_b\Phi$. On a 1D periodic lattice, $p\cdot k\mapsto 4\sin(p/2)\sin(k/2)\cos((p-k)/2)$ and $\omega_k=\sqrt{4\sin^2(k/2)+m_0^2}$. Verified against exact diagonalization in Experiment 1 (`max|err_lat|=3.37e-7, 3.37e-9, 5.59e-11` for $\varepsilon=10^{-2},10^{-3},10^{-4}$).

### 2. Proof of Theorem 1B (Massive Free Dirac Exact Factorization)

In the static orthonormal frame $e^0=N dt$, $e^a=e^a_i dx^i$ ($\delta_{ab}e^a_i e^b_j=h_{ij}$, mostly-plus signature), the spin connection has $\omega_{0a}=-(\partial_a N)dt$ (i.e. $\omega^0{}_a=+(\partial_a N)dt$) and purely spatial $\omega_{iab}$. Multiplying $(i\gamma^0 N^{-1}(\partial_t+\frac{1}{2}(\partial_a N)\alpha^a)+i\gamma^a e_a^i(\partial_i+\omega_i)-m_0)\Psi=0$ by $N\gamma^0$ ($\alpha^a=\gamma^0\gamma^a$, $\beta=\gamma^0$) gives $i\partial_t\Psi=H_D\Psi$ with
$$H_D = \frac{1}{2}\{N(x), D_h\} + N(x)m_0\beta = N(x)^{1/2}\big(D_h + m_0\beta\big)N(x)^{1/2},$$
where $D_h=-i\alpha^a e_a^i(\partial_i+\omega_i)$ is the Hermitian spatial Dirac operator on $L^2(\Sigma,\sqrt{h}\,d^d x)$. The factorization is **exact** (check: $N^{1/2}(-i\alpha^a e_a^i\partial_i)(N^{1/2}\psi)=-iN\alpha^a e_a^i\partial_i\psi-\frac{i}{2}\alpha^a e_a^i(\partial_i N)\psi$). Using $P_-(H_D)=\frac{1}{2}(1-\mathrm{sgn}(H_D))$ and $\mathrm{sgn}(H_D)=\frac{1}{\pi}\int_{-\infty}^\infty (H_D-i\omega)^{-1}d\omega$:
$$C_D(x,y) = \frac{1}{2}\delta_h(x,y) - \frac{1}{2\pi\sqrt{N(x)N(y)}}\int_{-\infty}^\infty d\omega\,\langle x|\!\left(D_h + m_0\beta - \frac{i\omega}{N(x)}\right)^{\!-1}\!|y\rangle.$$
- At $m_0=0$ in $d=1$ ($D_h=-i\sigma_x\partial_x$), solving $(-i\partial_x-i\omega/N)G_\omega=\delta$ explicitly yields $|C_D(x,y)|=[2\pi\sqrt{N(x)N(y)}|\tilde{x}(y)-\tilde{x}(x)|]^{-1}$ per continuum Dirac component with $\tilde{x}=\int dx/N(x)$; summing the two chiralities in the single-site staggered XX chain (2-site unit cell) yields the factor of $2$, giving $|C_{ij}|\simeq[\pi\sqrt{v(x_i)v(x_j)}|\tilde{x}(x_j)-\tilde{x}(x_i)|]^{-1}$ for odd $i-j$, matching the inhomogeneous XX chain numerically to `<0.4%` at $L=400$.
- For $m_0>0$ in any $d\ge 1$, the operator $\mathcal{D}_\omega=D_h+m_0\beta-i\omega/N$ satisfies the Schrödinger–Lichnerowicz identity (using $[N^{-1},-i\alpha^a\partial_a]=+i\alpha^a\partial_a(N^{-1})$) $\mathcal{D}_\omega^\dagger\mathcal{D}_\omega = -\Delta_h+\frac{R_h}{4}+m_0^2+\frac{\omega^2}{N^2}-\omega\alpha^a\partial_a(N^{-1})\ge -\Delta_h+\frac{R_h}{4}-\frac{1}{4}|\nabla_h\ln N|^2+m_0^2$, whose $\omega=0$ saddle is completely independent of $N(x)$. Notice also for single-mode spinless fermions with $n_x=n_y=1/2$, $I(x:y)=2\sum_{k\ge 1}\frac{(2|C_{xy}|)^{2k}}{2k(2k-1)}=4|C_{xy}|^2+O(|C_{xy}|^4)$. Thus in the limit $m_0 L_{\mathrm{curv}}\to\infty$, $C_D(x,y)$ and all entanglement measures ($I(x:y)$, $S(A)$, $K_A$) lose dependence on $N(x)$ (verified numerically in Tables 1A and 1B).

### 3. Proof of Theorem 2 (Exact All-Orders State-Blindness: Möbius Deformation)

**Continuum $(d+1)$D CFT on $\mathbb{R}_t\times S^d$ ($d\ge 1$).** Embed the cylinder in $\mathbb{R}^{2,d+1}$ ($\eta=\mathrm{diag}(-1,-1,+1,\dots,+1)$) as $X^{-1}=\cos t$, $X^0=\sin t$, $X^i=\Omega^i$ ($\Omega^{d+1}=\cos\theta$). The conformal Killing generators $J_{-1,0}=X^{-1}\partial_0-X^0\partial_{-1}$ and $J_{0,d+1}=X^0\partial_{d+1}+X^{d+1}\partial_0$ satisfy $J_{-1,0}|_{t=0}=\partial_t$ and $J_{0,d+1}|_{t=0}=\cos\theta\,\partial_t$. Under the boost $J_{-1,d+1}=X^{-1}\partial_{d+1}+X^{d+1}\partial_{-1}$, we have $[J_{-1,d+1},J_{-1,0}]=J_{0,d+1}$ and $[J_{-1,d+1},J_{0,d+1}]=J_{-1,0}$, so
$$e^{-2\beta\,\mathrm{ad}_{J_{-1,d+1}}}(J_{-1,0}) = \cosh(2\beta)\,J_{-1,0} - \sinh(2\beta)\,J_{0,d+1} \;\xrightarrow{\;t=0\;}\; \underbrace{\big[\cosh(2\beta)-\sinh(2\beta)\cos\theta\big]}_{N_\beta(\theta)\,\ge\, e^{-2|\beta|}\,>\,0}\partial_t.$$
Therefore, for any CFT whose vacuum $|0\rangle$ on $S^d$ is $\mathrm{SO}(2,d+1)$-invariant, $H_{\mathrm{M}}(\beta)=\int_{S^d}d\Omega\,N_\beta(\theta)\,T_{00}(\Omega)$ equals $U_\beta (H_0-E_0)U_\beta^\dagger + E_0\cosh(2\beta)$ with unitary $U_\beta=e^{-2\beta J_{-1,d+1}}$ satisfying $U_\beta|0\rangle=|0\rangle$. Hence $|0\rangle$ is the **exact** unique ground state of $H_{\mathrm{M}}(\beta)$ for every $\beta\in\mathbb{R}$: all $\rho_A$, $S(A)$, $I(A:B)$, entanglement contours, and modular Hamiltonians $K_A$ are identically independent of $\beta$. Meanwhile, null wave packets evolve via $e^{-itH_{\mathrm{M}}(\beta)}=U_\beta e^{-itH_0}U_\beta^\dagger$, moving at speed $N_\beta(\theta)$ along the meridional curve
$$\tan\!\left(\frac{\theta(t)}{2}\right) = e^{-2\beta}\tan\!\left(\frac{\tilde{\theta}_0 + t}{2}\right)$$
(speed varies by $e^{4\beta}$ between $\theta=0$ and $\theta=\pi$; in $d\ge 2$, equatorial rays launched at $\theta=\pi/2$ bend toward $\theta=0$).

**Exact finite-$L$ 1+1D free-fermion Möbius chain.** Let $L=2M\ge 4$ be even and define
$$H_{\mathrm{M}}(\beta) = -\frac{1}{2}\sum_{j=0}^{L-1} v_j(\beta)\,(c_j^\dagger c_{j+1} + c_{j+1}^\dagger c_j), \qquad v_j(\beta)=\cosh(2\beta)-\sinh(2\beta)\cos\!\left(\frac{2\pi(j+\tfrac{1}{2})}{L}\right),$$
with boundary condition $c_L = s\,c_0$, where $s=-1$ (APBC) for $L\equiv 0\pmod 4$ and $s=+1$ (PBC) for $L\equiv 2\pmod 4$. Note $v_j(\beta)\ge e^{-2|\beta|}>0$ everywhere (no boundary, no vanishing bond).
1. **Exact commutation $[H_{\mathrm{M}}(\beta),P_-(H_0)]=0$:** In the momentum basis $c_j=L^{-1/2}\sum_k e^{ikj}c_k$, the allowed momenta are $k=\frac{2\pi}{L}(n+\delta)$ with $\delta=\frac{1}{2}$ (APBC, $L=4m$) or $\delta=0$ (PBC, $L=4m+2$). In both cases the two Fermi-surface straddling pairs are $k=\pm\frac{\pi}{2}-\frac{\pi}{L}$ and $k+q=\pm\frac{\pi}{2}+\frac{\pi}{L}$ ($q=2\pi/L$), with no zero modes. Writing $H_{\mathrm{M}}(\beta)=\cosh(2\beta)H_0 - \sinh(2\beta)D$, the deformation term is
   $$D = -\frac{1}{2}\sum_k \cos\!\left(k+\frac{\pi}{L}\right)\big(c_{k+q}^\dagger c_k + c_k^\dagger c_{k+q}\big).$$
   On both Fermi-crossing links $k=\pm\frac{\pi}{2}-\frac{\pi}{L}$, $\cos(k+\frac{\pi}{L})=\cos(\pm\frac{\pi}{2})=0$ **identically**. Thus $D$ is strictly block-diagonal between occupied ($|k|<\pi/2$) and unoccupied ($|k|>\pi/2$) subspaces of $H_0$, so $[H_{\mathrm{M}}(\beta),P_-(H_0)]=0$ for all $\beta\in\mathbb{R}$.
2. **No level crossing:** By chiral symmetry, the single-particle matrix has off-diagonal cyclic bidiagonal block $B$ ($M\times M$) with Laplace expansion $\det B = (-\frac{1}{2})^M[\prod_{m=0}^{M-1}v_{2m} + (-1)^{M-1}s\prod_{m=0}^{M-1}v_{2m+1}]$. Since $M$ is even when $s=-1$ and odd when $s=+1$, $(-1)^{M-1}s=+1$ in both cases, so
   $$\det h_{\mathrm{M}}(\beta) = (-1)^M 2^{-L}\!\left(\prod_{m=0}^{M-1}v_{2m}(\beta) + \prod_{m=0}^{M-1}v_{2m+1}(\beta)\right)^2 \neq 0 \qquad \forall\,\beta\in\mathbb{R}.$$
   By continuity from $\beta=0$, $P_-(h_{\mathrm{M}}(\beta))=P_-(h_0)$ identically, so $|\Omega_{\mathrm{M}}(\beta)\rangle = |\Omega_0\rangle$ at every finite even $L\ge 4$ and all $\beta\in\mathbb{R}$ (and in the rescaled SSD limit $\beta\to\infty$, since $2\sin^2\frac{\pi(j+1/2)}{L}>0$ for all $j$; cf. Katsura arXiv:1104.1721 for open-chain SSD and Okunishi arXiv:1603.09543 for Möbius quantization).

### 4. Two-Species Spatial-Metric No-Go (No Lapse Rescue)

Suppose on flat spacetime $ds^2=-dt^2+d\vec{x}^2$ ($d\ge 2$) the theory contains a light field of smooth spatially varying mass $m_1(x)$ and a probe field of constant mass $m_2>\max_x m_1(x)$ (e.g. $m_1(x)=m_0(1+\alpha e^{-r^2/2L_c^2})$ with $m_2=5m_0$). Then the asymptotic mutual information is dominated by the lighter field: $I(x:y)\sim \exp(-2\int_\gamma m_1 ds)$, so CCM (P1) reconstructs $h_{ij}^{\mathrm{MI}}(x)=(2\ell_{\mathrm{RC}}m_1(x))^2\delta_{ij}$. Could *any* lapse function $N(x)>0$ make free-fall trajectories of the $m_2$-probe match geodesics of $ds^2=-N(x)^2 dt^2 + m_1(x)^2\delta_{ij}dx^i dx^j$? The dispersion relation of a probe of mass $M$ in that metric is $E(x,p)=N(x)\sqrt{p^2/m_1(x)^2+M^2}$. For the $m_2$-probe's actual straight-line motion at constant speed ($p=\text{const}$), Hamilton's equation requires $\nabla_x E(x,p)=0$ for all $p$ (or even at two distinct speeds $p_1\neq p_2$, i.e. two values of $u_k=p_k^2/M^2$):
$$\frac{\nabla N}{N} = \frac{u_k}{m_1^2 + u_k}\,\frac{\nabla m_1}{m_1} \qquad (k=1,2).$$
Because $u\mapsto u/(m_1^2+u)$ is strictly injective on $[0,\infty)$, this forces $\nabla m_1 = 0$ and $\nabla N = 0$! Hence no single lapse $N(x)$ reproduces straight-line free fall for two distinct probe speeds in the entanglement-reconstructed metric.

---

## Numerical Results and Convergence Tables

All runs executed on 1 CPU thread (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`). Sparse 2D resolvent quadrature verified against dense `eigh` on an inhomogeneous $N=13$ grid: `max|err_Gphi| = 2.22e-16`, `max|err_Gpi| = 1.11e-15`.

### Table 1A — 1+1D Massive Dirac & Scalar with Gaussian Lapse Well ($N(x)=1-0.5\,e^{-(x-L/2)^2/(2L_c^2)}$, $h_{xx}=1$, $m_0 a=0.5$, $L_c=L/12$; true optical ratio $N(L/2)^{-1}=2.0000$)

| $L$ | $m_0 L_c$ | Dirac $\max\|\Delta C\|$ | Dirac $h_{\mathrm{MI}}$ ratio ($r=4,6$) | Dirac $\|\Delta S_{\mathrm{half}}\|$ | Dirac $K_{\mathrm{cut}}/K_0$ | Scalar $\max\|\Delta G_\phi\|$ | Scalar $h_{\mathrm{MI}}$ ratio ($r=4,6$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 120 | 5.0 | `2.940e-04` | `1.010373` | `6.061e-04` | `1.001306` | `1.172e-03` | `1.017329` |
| 240 | 10.0 | `7.521e-05` | `1.002646` | `1.565e-04` | `1.000310` | `3.006e-04` | `1.004630` |
| 480 | 20.0 | `1.892e-05` | `1.000665` | `3.945e-05` | `1.000076` | `7.567e-05` | `1.001178` |
| 960 | 40.0 | `4.736e-06` | `1.000166` | `9.885e-06` | `1.000019` | `1.895e-05` | `1.000296` |

The doubling ratios across Table 1A span `3.74–4.22` and converge monotonically to `4.00` (`3.994`, `3.996`, `3.991`, `4.018`, `3.993`, `3.982` at the finest step), confirming $O((m_0 L_c)^{-2})$ lapse-blindness. (Cross-checks at $r=5,7$ and $r=6,8$ behave identically; stored in `results_data.json`.)

### Table 1B — 1+1D Continuum Limit ($a\to 0$ at fixed physical $m_0 L_c=6.0$, $m_0=1.0$, $L_{\mathrm{phys}}=12 L_c$)

| $N_{\mathrm{lat}}$ | $m_0 a$ | Dirac $h_{\mathrm{MI}}$ ratio | Dirac $\Delta S_{\mathrm{half}}$ | Scalar rel $\|\Delta G_\phi(r=1.5)\|$ | Scalar $h_{\mathrm{MI}}$ ratio |
|---:|---:|---:|---:|---:|---:|
| 144 | 0.5000 | `1.003130` | `-4.274e-04` | `1.313e-02` | `1.007505` |
| 288 | 0.2500 | `1.003425` | `-4.488e-04` | `1.354e-02` | `1.008209` |
| 576 | 0.1250 | `1.003503` | `-4.515e-04` | `1.361e-02` | `1.008364` |

Converges smoothly to the continuum values (`1.00353`, `-4.52e-4`, `1.0084`), NOT to the optical ratio `2.0000`.

### Table 1C — 1+1D Dirac Probe Wave-Packet Free Fall in the Same Gaussian Lapse Well

| Case | $L$ | WP range / final $(x-x_c)/L_c$ | Lattice geodesic | Flat ent. geodesic | max err vs lat ($/L_c$) | max err vs ent ($/L_c$) |
|---|---:|---:|---:|---:|---:|---:|
| Bound ($m_0=0.5, q_0=0.45$) | 480 | `[-0.8118, 0.8807]` | `[-0.8873, 0.8873]` | `+9.37` (escapes) | `0.1034` | `9.91` |
| Bound ($m_0=0.5, q_0=0.45$) | 960 | `[-0.8657, 0.8851]` | `[-0.8873, 0.8873]` | `+9.37` (escapes) | `0.0508` | `9.89` |
| Traveling ($m_0=0.1, q_0=0.40$) | 480 | `+1.0934` | `+1.1685` | `+4.7611` | `0.0751` | `3.67` |
| Traveling ($m_0=0.1, q_0=0.40$) | 960 | `+1.1547` | `+1.1685` | `+4.7611` | `0.0138` | `3.61` |

*(The continuum turning point for the bound case is $\pm 0.9204\,L_c$ (i.e. `0.92037` in `results_data.json`); the difference from $\pm 0.8873\,L_c$ is the fixed-momentum lattice dispersion $\sin q_0$ vs $q_0$.)*

### Table 1D — Linearized 1D Scalar Perturbation Formula Verification ($L=128$, $m_0=0.5$, $\Phi=\cos(4\pi x/L)$)

| $\varepsilon$ | `max|err_lat|` | `rel_err_cont_lowk` |
|---:|---:|---:|
| `1e-2` | `3.369e-07` | `5.464e-02` |
| `1e-3` | `3.368e-09` | `5.456e-02` |
| `1e-4` | `5.588e-11` | `5.456e-02` |

Exact $O(\varepsilon^2)$ convergence to machine precision.

### Table 2A — Exact Periodic 1+1D Möbius Free-Fermion Chain State Invariance

| $L$ | BC | $\beta$ | $v_{\max}/v_{\min}$ | $\|[H_{\mathrm{M}},P_-]\|_F$ | $\max\|\Delta C\|$ | $\max\|\Delta I\|$ | $\|\Delta S_{\mathrm{half}}\|$ | $\max\|\Delta K_{\mathrm{cut}}\|$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 64 | APBC | 0.5 | 7.36 | `7.96e-15` | `8.33e-16` | `2.22e-15` | `3.38e-14` | `6.95e-05` |
| 128 | APBC | 0.5 | 7.38 | `1.26e-14` | `1.51e-15` | `3.11e-15` | `9.81e-14` | `9.55e-05` |
| 256 | APBC | 0.5 | 7.39 | `2.02e-14` | `1.78e-15` | `4.11e-15` | `2.09e-13` | `8.67e-05` |
| 512 | APBC | 0.5 | 7.39 | `3.61e-14` | `3.81e-15` | `2.44e-15` | `2.11e-13` | `3.66e-05` |
| 66 | PBC | 0.5 | 7.36 | `7.85e-15` | `9.44e-16` | `7.77e-16` | `6.44e-15` | `7.73e-05` |
| 130 | PBC | 0.5 | 7.38 | `1.48e-14` | `1.22e-15` | `1.11e-15` | `1.65e-13` | `1.85e-05` |
| 258 | PBC | 0.5 | 7.39 | `2.39e-14` | `1.41e-15` | `2.66e-15` | `5.68e-14` | `3.70e-05` |
| 128 | APBC | 1.0 | 54.15 | `3.31e-14` | `1.39e-15` | `2.00e-15` | `9.19e-14` | `9.07e-05` |
| 256 | APBC | 1.0 | 54.49 | `5.30e-14` | `2.33e-15` | `1.78e-15` | `1.84e-13` | `5.33e-05` |
| 512 | APBC | 1.0 | 54.57 | `9.50e-14` | `2.39e-15` | `2.89e-15` | `2.28e-13` | `2.23e-04` |

*(The `~1e-4` in `max|dK_cut|` reflects conditioning of `log((1-ev)/ev)` at eigenvalues clipped near `1e-13` in float64; `C` itself agrees to `~1e-15`, and `sign_det_Hb = (-1)^{L/2}` exactly: `+1` for all APBC $L\equiv 0\pmod 4$ rows and `-1` for all PBC $L\equiv 2\pmod 4$ rows.)*

### Table 2B — Möbius Ring Wave-Packet Trajectory vs Geodesics

| $\beta$ | $L$ | err vs Möbius (rad) | err vs flat ent. (rad) | WP $[v_{\min},v_{\max}]$ | Theory $[e^{-2\beta},e^{2\beta}]$ | $|\Delta S_{\mathrm{opp}}|$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.5 | 128 | `0.0829` | `1.8027` | `[0.312, 2.710]` | `[0.368, 2.718]` | `7.72e-03` |
| 0.5 | 256 | `0.0228` | `1.8134` | `[0.357, 2.718]` | `[0.368, 2.718]` | `7.72e-03` |
| 0.5 | 512 | `0.0106` | `1.8161` | `[0.367, 2.720]` | `[0.368, 2.718]` | `7.71e-03` |
| 1.0 | 256 | `0.1301` | `3.0228` | `[0.073, 7.804]` | `[0.135, 7.389]` | `1.88e-02` |
| 1.0 | 512 | `0.0819` | `3.0256` | `[0.100, 7.806]` | `[0.135, 7.389]` | `1.88e-02` |
| 1.0 | 1024 | `0.0822` | `3.0263` | `[0.127, 7.806]` | `[0.135, 7.389]` | `1.88e-02` |

At $\beta=1.0$, the wave packet disagrees with the flat entanglement-reconstructed geodesic by **`3.026 rad`** ($\approx \pi$, halfway around the entire circle!) while `max|dC| ~ 2e-15` and `max|dI| ~ 3e-15`. (At $\beta=1.0$, the $e^{4\beta}\approx 54.6$ Lorentz compression causes mild lattice dispersion near $\theta=0$, giving `err_mob ≈ 0.082 rad`.)

### Table 3A — 2+1D Massive Free Scalar CCM Spatial-Metric Reconstruction ($r_1=0.4\to r_2=0.8$, $L_c=1.0$; quadrature stability $n_\omega=24$ vs $36$ at $N=61$ in `results_data.json`: `1.52e-14`, `1.62e-14`, `1.47e-13`; rows from `refinements_data.json`)

| Geometry | $N$ | $m_0 L_c$ | $m_0 a$ | $\hat{\Omega}_{\mathrm{MI}}$ | $\hat{\Omega}_\phi$ | True $\Omega_{\mathrm{lat}}$ | True $\Omega_{\mathrm{cont}}$ | Optical $\Omega/N$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `lapse_only` ($\alpha=0.25$) | 61 | 4.0 | 0.40 | `1.00649` | `1.00633` | `1.00000` | `1.00000` | `1.26292` |
| `lapse_only` | 91 | 6.0 | 0.40 | `1.00421` | `1.00416` | `1.00000` | `1.00000` | `1.26292` |
| `lapse_only` | 121 | 8.0 | 0.40 | `1.00309` | `1.00307` | `1.00000` | `1.00000` | `1.26292` |
| `lapse_only` | 121 | 12.0 | 0.60 | — | `1.00199` | `1.00000` | `1.00000` | `1.26292` |
| `spatial_only` (control) | 61 | 4.0 | 0.40 | `1.17825` | `1.16006` | `1.25809` | `1.26292` | `1.26292` |
| `spatial_only` | 91 | 6.0 | 0.40 | `1.19953` | `1.18562` | `1.25809` | `1.26292` | `1.26292` |
| `spatial_only` | 121 | 8.0 | 0.40 | `1.21172` | `1.20059` | `1.25809` | `1.26292` | `1.26292` |
| `spatial_only` | 121 | 12.0 | 0.60 | — | `1.21255` | `1.25254` | `1.26292` | `1.26292` |
| `schwarzschild_iso` ($r_s=0.16, x=1.0$) | 71 | 4.0 | 0.40 | `1.03435` | `1.03100` | `1.04993` | `1.05064` | `1.10455` |
| `schwarzschild_iso` | 107 | 6.0 | 0.40 | `1.03870` | `1.03609` | `1.05042` | `1.05112` | `1.10558` |
| `schwarzschild_iso` | 141 | 8.0 | 0.40 | `1.04078` | `1.03871` | `1.04993` | `1.05064` | `1.10455` |
| `schwarzschild_iso` | 121 | 12.0 | 0.70 | — | `1.04084` | `1.04849` | `1.05052` | `1.10429` |

*(45-degree diagonal isotropy check at $N=91$, $m_0 L_c=6.0$: `lapse_only` gives `1.00415` vs `1.00416` along $\hat{x}$; `spatial_only` gives `1.18960` vs `1.18562` along $\hat{x}$. The residual $O((m_0 L_c)^{-1})$ offset in all three rows — e.g. `1.25254 - 1.21255 = 0.040` at $m_0=12$ vs `0.098` at $m_0=4$ — matches the exact heat-kernel prefactor correction $O((m_0 L_c)^{-1})$ derived above.)*

### Table 3B — 2+1D Massive Free Scalar Gravitational Lensing (Leapfrog, $|\Delta E|/E \le 1.2\times 10^{-5}$)

From `results_data.json`, `refinements_data.json`, and `diagnostics_data.json` (halving `dt` at smallest `N` shifts `dtheta_wp` by `0.00043`, `0.00043`, `0.00021 rad`, i.e. $\le 0.11\%$):

| Geometry | $N$ | $k_0$ | $\sigma$ | $k_0 a$ | WP $\Delta\theta_{\mathrm{mom}}$ | WP $\Delta\theta_{\mathrm{traj}}$ | Lattice ray | Cont. geodesic | Ent. spatial metric geodesic |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `lapse_only` ($b=1.0$) | 161 | 15 | 0.26 | 0.60 | `-0.38630` | `-0.35117` | `-0.43367` | `-0.43570` | **`0.00000`** |
| `lapse_only` ($b=1.0$) | 241 | 15 | 0.26 | 0.40 | `-0.37876` | `-0.35010` | `-0.43534` | `-0.43570` | **`0.00000`** |
| `lapse_only` ($b=1.0$) | 241 | 20 | 0.20 | 0.53 | `-0.39003` | `-0.35991` | `-0.43354` | `-0.43465` | **`0.00000`** |
| `lapse_only` ($b=1.0$) | 281 | 25 | 0.16 | 0.57 | `-0.39439` | `-0.36492` | `-0.43296` | `-0.43443` | **`0.00000`** |
| `spatial_only` (ctrl, $b=1.0$) | 241 | 15 | 0.26 | 0.40 | `-0.37722` | `-0.34867` | `-0.43273` | `-0.43309` | **`-0.43309`** |
| `schwarzschild_iso` ($b=1.2$) | 161 | 15 | 0.30 | 0.75 | `-0.38520` | `-0.34214` | `-0.28694` | `-0.27162` | **`-0.12343`** |
| `schwarzschild_iso` ($b=1.2$) | 201 | 15 | 0.30 | 0.60 | `-0.36838` | `-0.33648` | `-0.28129` | `-0.27162` | **`-0.12343`** |
| `schwarzschild_iso` ($b=1.2$) | 241 | 15 | 0.30 | 0.50 | `-0.35893` | `-0.33198` | `-0.27828` | `-0.27162` | **`-0.12343`** |
| `schwarzschild_iso` ($b=1.2$) | 241 | 20 | 0.24 | 0.67 | `-0.36998` | `-0.34006` | `-0.28283` | `-0.27083` | **`-0.12351`** |
| `schwarzschild_iso` ($b=1.2$) | 281 | 25 | 0.19 | 0.71 | `-0.37496` | `-0.34371` | `-0.28464` | `-0.27080` | **`-0.12351`** |
| `schwarzschild_iso` ($b=2.0$) | 201 | 12 | 0.35 | 0.60 | `-0.18984` | `-0.17541` | `-0.14661` | `-0.14339` | **`-0.06860`** |
| `schwarzschild_iso` ($b=2.0$) | 261 | 18 | 0.25 | 0.69 | `-0.18917` | `-0.17624` | `-0.14760` | `-0.14334` | **`-0.06860`** |

*(Systematic biases in $\Delta\theta_{\mathrm{mom}}$ and finite-beam checks, logged in `diagnostics_data.json`: (i) The central difference `dpx=(phi[i+1]-phi[i-1])/(2a)` in `measure()` divides `Px` by $\mathrm{sinc}(k_0 a)$, inflating $|\Delta\theta_{\mathrm{mom}}|$ relative to $|\Delta\theta_{\mathrm{traj}}|$ by $\sim 6\text{–}10\%$ at $k_0 a=0.60\text{–}0.75$ (flat-space tilt calibration at $k_0 a=0.60$: true `0.10000` $\to$ measured `0.10656`, formula `0.10609`). (ii) Raising $k_0$ at fixed $\sigma=0.35$ in a weak field ($r_s=0.04, b=2.0$) reduces the sinc-corrected relative error vs the lattice ray monotonically: `k0=12` (`err=0.240`), `k0=18` (`0.093`), `k0=24` (`0.063`). (iii) In the $1/r^2$ Schwarzschild field ($b=2.0, N=201$), decomposing into lapse-only and spatial-only parts gives `N_only: mom=-0.09228` (`sinc_corr=-0.08687, traj=-0.08729, lat=-0.07145, cont=-0.06999`), `O_only: mom=-0.08962` (`sinc_corr=-0.08436, traj=-0.08476, lat=-0.07001, cont=-0.06860`), and `both: mom=-0.18984` (`sinc_corr=-0.17890, traj=-0.17541, lat=-0.14661, cont=-0.14339`). For `N_only`, $\max|\Delta y|\le 0.0045$ through $t=4.2$, confirming the residual excess occurs only once the lower Rayleigh-diffraction tail reaches the $1/r^2$ core. (iv) The factor-of-2 ratio holds in the weak-field null limit $r_s/b\ll 1$: finite-window geodesic ratios $\Delta\theta_{\mathrm{ent}}/\Delta\theta_{\mathrm{full}}$ are `0.454` ($b=1.2$), `0.478` ($b=2.0$), and `0.4930` at asymptotic $b=10.0$ (`full=-0.032701` vs $-2r_s/b=-0.032000$, `ent=-0.016122` vs $-r_s/b=-0.016000$).)*

### Table 4A — Generic 1+1D XX Chain (Gaussian Bump & arXiv:2602.15524 Eq. (4) Rindler Profile)

- **Smooth bump** ($v_{\mathrm{mid}}=2.50, v_{\mathrm{edge}}=1.00$):
  - $L=100,200,400$: $|C_{\mathrm{long}}|/|C_{\mathrm{CFT}}| = 0.98693, 0.99339, 0.99667$ (vs $|C_{\mathrm{long}}|/|C_{\mathrm{flat}}|=1.275$).
  - Local CCM ($\Phi=u^{-1/2}$): $w_{\mathrm{mid}}/w_{\mathrm{edge}} = 1.0246, 0.9789, 1.0066$ (blind to $v(x)$!).
  - Macroscopic MI distance non-additivity: $d_{\mathrm{macro}}/d_{\mathrm{path}} = 0.3930, 0.3901, 0.3888$ (61% violation!).
  - **Non-circular, unclipped modular Hamiltonian $K_A$ test** (`diagnostics_data.json`, $L=100$, steep-slope interval $A=[20,31]$, zero eigenvalue clipping, minimum margin to $\{0,1\}$ is `6.21e-08`): comparing $K_{j,j+1}/K^0_{j,j+1}$ directly against the curved-CFT prediction $(\beta_{\mathrm{cft}}(\tilde{x})v_j)/\beta_{\mathrm{flat}}(x)$ gives `0.99856, 0.99704, 0.99544, 0.99294, 0.99415, 0.99271, 0.99047, 0.99043, 0.99197, 0.99515` vs predicted `0.99779, 0.99559, 0.99344, 0.99147, 0.98983, 0.98870, 0.98831, 0.98893, 0.99084, 0.99432` across bonds $j=20\dots 29$ (asymmetry $K_{29,30}/K_{20,21}=0.99544$ vs uniform `0.99885` and CFT `0.99797`, while $v_{29}/v_{20}=1.0841$). Thus, unlike the exact Möbius orbit of Theorem 2, $K_A$ exhibits weak (~0.1–1%) non-trivial sensitivity to generic non-Möbius $v(x)$ matching the curved-space Bisognano–Wichmann form, while the near-cut slope $2\pi d_{\mathrm{cut}}$ remains universally independent of $v(x_{\mathrm{cut}})$ because $v_j$ largely cancels against $\beta_{\mathrm{cft}}(\tilde{x})$ near the endpoints. *(Note: `run_refinements.py`'s older half-chain `v_rec` diagnostic is superseded by this unclipped non-circular test because feeding true $v(x)$ into $\beta_{\mathrm{cft}}(\tilde{x})$ was circular and `np.clip(..., 1e-13)` saturates $K_{j,j+1}$ past $d_{\mathrm{cut}}=5$.)*
- **arXiv:2602.15524 Eq. (4) Rindler profile** ($j_*=N/7$, $\Delta=0$):
  - $N=80,160,320$: $v_{\mathrm{mid}}/v_{\mathrm{hrz}} = 6.742, 12.038, 23.903$, whereas local CCM gives $w_{\mathrm{hrz}}/w_{\mathrm{mid}} = 1.0051, 1.0402, 1.0157$ (completely blind to the horizons!).
  - Wave packet ($N=160\to 320$): $x_{\mathrm{fin}}/N = 0.7431\to 0.7438$ vs null geodesic $0.7582\to 0.7571$ (`err/N = 0.0151 -> 0.0137`), vs local CCM flat metric $0.8636\to 0.8635$ (`err/N = 0.1205 -> 0.1197`, already past the horizon at `0.857`).

### Table 4B — 1+1D Single-Species Mass Barrier ($N=1, h_{xx}=1$, $m_0=0.25$, $m_{\max}=0.55$, true ratio `2.20`, lattice `arcsinh` ratio `2.1234`)

- CCM metric ratio $\hat{m}_{\mathrm{MI}}(L/2)/\hat{m}_{\mathrm{MI}}(L/6)$ (`refinements_data.json`, $r=10,12$): `1.9264` ($L=240$), `1.9542` ($L=480$), `1.9613` ($L=960$), converging toward `2.1234` (lattice) / `2.2000` (continuum).
- Wave-packet bounce ($E_{\mathrm{wp}}<m_{\max}$): $x_{\max}/L_c = -1.095$ ($L=240$), $-1.063$ ($L=480$) vs dynamical geodesic `-1.031`; $x_{\mathrm{fin}}/L_c = -2.405\to -2.646$ vs `-2.724` (bounces back!), whereas the unit-lapse entanglement metric $-dt^2+(h^{\mathrm{MI}}_{xx}/(2\ell_{\mathrm{RC}})^2)dx^2$ predicts monotone transmission to `+0.559` (no bounce!).

---

## Scope, Weakest Step, and Closest Prior Result

- **Scope:** Free relativistic scalar and Dirac fields (1+1D and 2+1D numerics; Theorem 1A in all $d\ge 1$), arbitrary $(d+1)$D CFTs on $\mathbb{R}\times S^d$ (Theorem 2, plus exact finite-$L$ 1+1D free-fermion lattice proof), and inhomogeneous 1+1D XX chains. We do **not** test interacting strongly coupled holographic CFTs with AdS bulk reconstruction (where boundary RT surfaces reconstruct the *emergent extra-dimensional bulk* metric rather than the bulk-entanglement metric of the same manifold as posed in arXiv:2103.09780 and CCM arXiv:1606.08444). We also do **not** rule out dynamical entanglement-stitching prescriptions that invoke the Hamiltonian $H$ explicitly (which would no longer be obtained *independently* from the state's entanglement alone) or non-static states carrying time-derivative/momentum entanglement signatures in higher-order terms.
- **Weakest step:** In Theorem 1A, the rigorous proof covers the two-point correlators $\langle\phi\phi\rangle$ and $\langle\pi\pi\rangle$ in the limit $m_0\to\infty$ at fixed smooth $(h,N)$ (using Varadhan's 1967 small-time heat-kernel formula under standard bounded-geometry conditions), while passing to mutual information $I(x:y)$ assumes a fixed UV spacing $a$ (Table 1B checks the continuum limit $a\to 0$ numerically at fixed $m_0 L_c=6.0$), and lapse-blindness of (P2) $S(B)$ and (P3) $K_A$ for gapped fields is supported by local prefactor cancellation and Table 1A numerics rather than a separate trace-norm proof. In Theorem 1B (Dirac), the exact factorization and Schrödinger–Lichnerowicz lower bound are proved, while the exact curved-manifold asymptotic equality $-\frac{1}{m_0}\ln\|C_D\|\to d_h$ relies on the flat-$h$ integral, $\omega=0$ saddle, and Table 1A/1B numerics rather than a full spinor heat-kernel lower bound. In Table 3B, `schwarzschild_iso` momentum deflection carries a $\sim 6\text{–}10\%$ $\mathrm{sinc}(k_0 a)$ finite-difference bias plus finite-beam diffraction around the $1/r^2$ core; both are diagnosed and quantified in `diagnostics_data.json`.
- **Closest prior results:**
  - **Carroll (arXiv:2103.09780)** explicitly poses whether test particles follow geodesics of the entanglement-derived metric.
  - **Cao–Carroll–Michalakis (arXiv:1606.08444)** and **Cao–Carroll (arXiv:1712.02803)** define the bulk-entanglement metric prescriptions (P1)–(P2) without testing free fall against them; **Jacobson (arXiv:1505.04753)** relates small-ball entanglement equilibrium to Einstein's equation on an existing Lorentzian spacetime.
  - **Rhyno et al. (arXiv:2602.15524)** show light-cone propagation follows null geodesics of the *Hamiltonian-engineered* $v(x)$ in an inhomogeneous XXZ chain, not a metric reconstructed from entanglement.
  - **Burman–Krishnan–Parajuli (arXiv:2604.05901)** prove geodesic motion on a *fixed* background metric (AdS$_3$).
  - **Cao et al. (arXiv:2606.10004)** build graph distances from the *Hamiltonian hopping matrix* $M_{xy}$, not state entanglement.
  - **Hikihara–Nishino (arXiv:1012.0472)**, **Katsura (arXiv:1104.1721, arXiv:1110.2459)**, **Ishibashi–Tada (arXiv:1602.01190)**, **Okunishi (arXiv:1603.09543)**, **Wen–Wu (arXiv:1805.00031)**, and **MacCormack–Liu–Nozaki–Ryu (arXiv:1812.10023)** establish open-chain SSD ground-state equivalence, dipolar/Möbius quantization, and holographic/Floquet aspects of CFT Möbius Hamiltonians.
  - **Dubail–Stéphan–Viti–Calabrese (arXiv:1606.04401)**, **Cardy–Tonni (arXiv:1608.01283)**, **Tonni–Rodríguez-Laguna–Sierra (arXiv:1712.03557)**, **Bonsignori–Eisler (arXiv:2403.14766)**, and **Bonsignori–Eisler–Scopa (arXiv:2612.29228)** develop curved-space CFT and Bisognano–Wichmann entanglement Hamiltonians for inhomogeneous 1D free fermions.
  - **What is new here:** Synthesizing and directly answering PC-010110: rigorous non-perturbative lapse-blindness theorems for massive scalar correlators (with exact $N^{-1/2}\mathcal{L}_\omega N^{-1/2}$ conjugation, linearized Riemann-curvature formula, and 2D equatorial isotropic Schwarzschild factor-of-2 weak-field lensing mismatch) and exact Dirac factorization $H_D=N^{1/2}(D_h+m_0\beta)N^{1/2}$; applying the Möbius vacuum invariance as a counterexample defeating even $K_A$ (with a self-contained finite-$L$ strictly positive **periodic** free-fermion proof — distinct from open-chain SSD with vanishing boundary bonds — and general-$d$ $\mathrm{SO}(2,d+1)$ argument); direct entanglement-metric vs wave-packet comparison on arXiv:2602.15524 Eq. (4); and the two-species no-lapse-rescue proof.

## Opened Sources

- `arXiv:2103.09780` — S. M. Carroll, *Reality as a Vector in Hilbert Space* (2021) [HTML]
- `arXiv:2602.15524` — B. Rhyno, B. Lapierre, S. Vishveshwara, K. Najafi, R. Chitra, *Observing quantum many-body dynamics in emergent curved spacetime using programmable quantum processors* (2026) [HTML]
- `arXiv:2604.05901` — V. Burman, C. Krishnan, L. Parajuli, *Geodesics from Quantum Field Theory: A Case Study in AdS* (2026) [HTML]
- `arXiv:2606.10004` — C. Cao, O. Friedrich, M. Girard, N. Loizeau, A. Singh, *Wave packets from the spectrum* (2026) [HTML]
- `arXiv:1606.08444` — C. Cao, S. M. Carroll, S. Michalakis, *Space from Hilbert Space: Recovering Geometry from Bulk Entanglement* (2016/2017) [HTML]
- `arXiv:1712.02803` — C. Cao, S. M. Carroll, *Bulk entanglement gravity without a boundary* (2018) [HTML]
- `arXiv:1505.04753` — T. Jacobson, *Entanglement Equilibrium and the Einstein Equation* (2015) [abstract]
- `arXiv:1012.0472` — T. Hikihara, T. Nishino, *Connecting distant ends of one-dimensional critical systems by a sine-square deformation* (2010) [abstract]
- `arXiv:1104.1721` — H. Katsura, *Exact ground state of the sine-square deformed XY spin chain* (2011) [abstract]
- `arXiv:1110.2459` — H. Katsura, *Sine-square deformation of solvable spin chains and conformal field theories* (2011) [abstract]
- `arXiv:1602.01190` — N. Ishibashi, T. Tada, *Dipolar quantization and the infinite circumference limit of two-dimensional conformal field theories* (2016) [abstract]
- `arXiv:1603.09543` — K. Okunishi, *Sine-square deformation and Möbius quantization of two-dimensional conformal field theory* (2016) [abstract]
- `arXiv:1606.04401` — J. Dubail, J.-M. Stéphan, J. Viti, P. Calabrese, *Conformal Field Theory for Inhomogeneous One-dimensional Quantum Systems: the Example of Non-Interacting Fermi Gases* (2016) [abstract]
- `arXiv:1608.01283` — J. Cardy, E. Tonni, *Entanglement hamiltonians in two-dimensional conformal field theory* (2016) [abstract]
- `arXiv:1712.03557` — E. Tonni, J. Rodríguez-Laguna, G. Sierra, *Entanglement hamiltonian and entanglement contour in inhomogeneous 1D critical systems* (2017) [abstract]
- `arXiv:1805.00031` — X. Wen, J.-Q. Wu, *Floquet conformal field theory* (2018) [abstract]
- `arXiv:1812.10023` — I. MacCormack, A. Liu, M. Nozaki, S. Ryu, *Holographic Duals of Inhomogeneous Systems: The Rainbow Chain and the Sine-Square Deformation Model* (2018) [abstract]
- `arXiv:2403.14766` — R. Bonsignori, V. Eisler, *Entanglement Hamiltonian for inhomogeneous free fermions* (2024) [abstract]
- `arXiv:2612.29228` — R. Bonsignori, V. Eisler, S. Scopa, *Out-of-equilibrium entanglement Hamiltonian for free fermions with self-similar dynamics* (Dec 2026) [abstract]
- `arXiv:2504.07016` — N. Jokela, T. Liimatainen, M. Sarkkinen, L. Tzou, *Bulk metric reconstruction from entanglement data via minimal surface area variations* (2025) [abstract]
- `arXiv:2608.16517` — H. Feng, T.-S. Chen, S.-F. Wu, *Metric Reconstruction from Timelike Entanglement Entropy* (2026) [abstract]
- `arXiv:2608.12245` — *A sharp bound on spacetime distance from quantum entanglement* (2026) [abstract]

## Reproduction Commands

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-010110/run_experiments.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-010110/run_refinements.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-010110/run_diagnostics.py
```

Total runtime: ~53 s + ~55 s + ~2 s on 1 CPU thread. Output files: `submission/PC-010110/results_data.json`, `submission/PC-010110/refinements_data.json`, and `submission/PC-010110/diagnostics_data.json`.
