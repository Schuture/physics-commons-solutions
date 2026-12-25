# Even–odd harmonic phase relations can reverse without a band inversion (PC-008436)

**Result.** For the stated tight-binding classes of noncentrosymmetric insulators, we rule out every gap-stable, global-phase-invariant relation that distinguishes even from odd harmonic orders, meaning one that changes when all even-order phases shift by $\pi$. The proof is an explicit change of the Hamiltonian that keeps the gap open, keeps the topological invariant fixed, never restores inversion symmetry in the 2D models, and shifts every even-order phase by exactly $\pi$ relative to the odd orders.

**Limits.** Relations within odd orders only, or within even orders only, are not excluded by the theorem; the numerics show that the differences $\varphi_2-\varphi_1$ and $\varphi_4-\varphi_3$ drift with drive strength and ellipticity. Qian et al. (PRX 12, 021030) already noted that the emission time also reverses when the staggered potential changes sign inside one topological phase; we extend this to paths that never restore inversion symmetry and to the trivial phase.

---

## 1. Statement and scope

Let $\varphi_n \equiv \arg E_{\mathrm{emit}}(n\omega) \pmod{2\pi}$ be the phase of the $n$-th harmonic ($E_{\mathrm{emit}}(n\omega) = -i n\omega J(n\omega)$) along a fixed detection polarization $\hat{\mathbf{e}}$, measured relative to the driving field $\mathbf{E}(t) = -\partial_t \mathbf{A}(t)$. We ask whether there exists a discrete relation (classifier) $F(\{\varphi_n\}_{n \in S}) \in \mathcal{L}$ on a finite set of orders $S \subset \mathbb{Z}_{\ge 1}$ (e.g., even and odd orders being in phase or in antiphase) that:
1. is invariant under continuous gap-preserving deformations of the Hamiltonian within a class $\mathcal{C}$,
2. is invariant under variations of the drive strength $E_0$ and ellipticity $\varepsilon$ (without closing the gap),
3. changes across a topological band inversion (to within the pulse-length phase resolution $\sim 2\pi/N_{\mathrm{cyc}}$), and nowhere else.

**Main Result (Theorem 1 & Corollary).** Let $\mathcal{C}$ be any of the following classes of clean, non-interacting tight-binding insulators in the physical orbital-position Bloch convention with uniform Peierls coupling $H(\mathbf{k}+\mathbf{A}(t))$ and instantaneous-eigenbasis (Houston-basis) optical Bloch relaxation $(T_1, T_2)$ (including unitary evolution $T_1 = T_2 = \infty$ and pure dephasing $T_1 = \infty, T_2 < \infty$):
- **Class $\mathcal{C}_1$ (1D noncentrosymmetric 2-band):** periodic two-orbital chains containing the Rice–Mele family with $r_A = -a/4, r_B = +a/4$. *(Note: 1D Rice–Mele has no symmetry-protected topological invariant distinguishing $m>0$ and $m<0$; it serves as a minimal example.)*
- **Class $\mathcal{C}_{\mathrm{A}}$ (2D class A noncentrosymmetric 2-band Chern insulators):** honeycomb tight-binding models containing the Haldane family with nearest-neighbor (NN) hoppings $(t_a, t_1, t_1)$, staggered sublattice potential $\pm\Delta$, sublattice-asymmetric real next-nearest-neighbor (NNN) hopping $\pm\gamma$, and Haldane phase $\phi = \pi/2$ — separately within the topological sector **$C = -1$** (where $C_3$ symmetry is preserved everywhere) and within the trivial sector **$C = 0$**.
- **Class $\mathcal{C}_{\mathrm{AII}}^{(s_z)}$ (2D class AII noncentrosymmetric 4-band $\mathbb{Z}_2$ insulators, $\lambda_R = 0$):** spinful Kane–Mele models with the same $\mathcal{T}$-preserving terms ($\pm\lambda_\nu, \pm\gamma$, $t_2 = \pm\lambda_{SO}$, $\phi = \pi/2$, exact parameters of Qian et al., `arXiv:2106.14263`) — separately within the topological sector **$\mathbb{Z}_2 = 1$** ($C_3$ and $\mathcal{T}$ preserved everywhere) and within the trivial sector **$\mathbb{Z}_2 = 0$** ($\mathcal{T}$ preserved everywhere).

Then:
1. **Gap-preserving, $\mathcal{I}$-never-restored parity reversal (Theorem 1).** In every sector listed above ($C = -1$, $C = 0$, $\mathbb{Z}_2 = 1$, $\mathbb{Z}_2 = 0$, and 1D Rice–Mele), there exists a continuous (and smoothly reparametrizable $C^\infty$) path $H_\theta \in \mathcal{C}$ ($\theta \in [0, 1]$) with an **explicit closed-form global direct- and indirect-gap lower bound** $E_g(\mathbf{k}, \theta) \ge E_{g,\min} > 0$ for all $\mathbf{k} \in \mathrm{BZ}$ and all $\theta \in [0,1]$, constant topological invariant along the entire path, and **strictly broken spatial inversion symmetry $\mathcal{I}$ at every single $\theta \in [0,1]$** (for all 2D paths), whose endpoints are exact inversion partners:
   $$H_1(\mathbf{k}) = \sigma_x H_0(-\mathbf{k}) \sigma_x.$$
   Under **any** half-cycle-antisymmetric periodic drive $\mathbf{A}(t + T/2) = -\mathbf{A}(t)$ (linear or elliptical, arbitrary intensity, arbitrary polarization angle), **any** fixed detection polarization $\hat{\mathbf{e}}$, and **any** relaxation times $(T_1, T_2)$ yielding a unique $T$-periodic steady state (or identically at all $t$ for a finite-pulse pair with carrier-envelope phase shifted by $\pi$, $\mathbf{A}_{\mathrm{CEP}+\pi}(t) = -\mathbf{A}_{\mathrm{CEP}}(t)$, including $T_1 = T_2 = \infty$), the emitted harmonic amplitudes satisfy
   $$E_{\mathrm{emit}, n}(H_1) = (-1)^{n+1} E_{\mathrm{emit}, n}(H_0) \quad \forall\, n \ge 1,$$
   i.e.,
   $$\varphi_n(H_1) \equiv \varphi_n(H_0) + (n+1)\pi \pmod{2\pi}.$$
   Every **odd** harmonic phase is strictly unchanged while every **even** harmonic phase shifts by **exactly $\pi$** — and the gauge-invariant interband shift vector reverses: $R_{cv}^\mu(\mathbf{k}; H_1) = -R_{cv}^\mu(-\mathbf{k}; H_0)$.
2. **Corollary.** A half-cycle delay $t \mapsto t + T/2$ shifts $\varphi_n \mapsto \varphi_n + n\pi \pmod{2\pi}$, whereas inversion shifts $\varphi_n \mapsto \varphi_n + (n+1)\pi = \varphi_n + n\pi + \pi \pmod{2\pi}$. They differ **only** by a global sign $E_{\mathrm{emit}} \mapsto -E_{\mathrm{emit}}$ ($\varphi_n \mapsto \varphi_n + \pi$). Therefore, for every global-phase-invariant inter-order relation $F(\{\varphi_n\}_{n \in S})$ (i.e., $F(\{\varphi_n + \phi_0\}) = F(\{\varphi_n\})$, covering all pairwise differences $\varphi_n - \varphi_m \bmod 2\pi$ and all linear combinations $\sum_{n \in S} c_n \varphi_n \bmod 2\pi$ with $\sum c_n = 0$), the gap-preserving path $H_\theta$ alters $F$ **identically** to a half-cycle delay. Consequently, **no** gap-preserving-invariant discrete function $F$ can satisfy $F(\{\varphi_n + (n+1)\pi\}) \neq F(\{\varphi_n\})$ (in particular, no even-vs-odd in-phase/antiphase classifier or $\sum c_n \varphi_n \bmod 2\pi$ with $\sum c_n$ even and $\sum n c_n$ odd can exist).
3. **Drive dependence at a fixed Hamiltonian (numerical).** With the Hamiltonian fixed in Qian et al.'s topological Kane–Mele phase ($\mathbb{Z}_2 = 1$, $\lambda_\nu = 0.8 \times 3\sqrt{3}\lambda_{SO}$), changing the peak field from 1.5 to 7.18 MV/cm ($\varepsilon = 0$) or the ellipticity from $0$ to $0.6$ (7.18 MV/cm) shifts $\varphi_2 - \varphi_1$ by $1.54$ and $1.94$ rad and $\varphi_4 - \varphi_3$ by $-0.40$ and $-1.32$ rad (values at $nk=96$, Sec. 3.4).
4. **Order-dependent shifts across a topological band inversion (numerical).** Crossing the $\mathbb{Z}_2: 0 \to 1$ band inversion in Qian et al.'s Kane–Mele model (both along $\lambda_\nu: 1.2 \to 0.8 \times 3\sqrt{3}\lambda_{SO}$ and at fixed $\lambda_\nu$ varying $\lambda_{SO}: 0.06t \to 0.10t$) yields order-dependent phase shifts $\Delta\varphi_n$ that lie close to $(n+1)\pi$ for $n = 1\text{–}8$ and depart from it at higher orders ($\Delta\varphi_{10} = -0.184\text{ rad}$, $\Delta\varphi_{12} = +0.618\text{ rad}$), in line with the order-dependent shifts found *ab initio* by Neufeld et al. (*Phys. Rev. X* **13**, 031011 (2023), `arXiv:2303.17300`).

**Relation to the closest earlier result (Qian et al., `arXiv:2106.14263`, Fig. 5).** Qian et al. already observed a sign reversal of their time-domain "HHG tropism" at $\lambda_\nu = 0$ inside the topological Kane–Mele phase, attributing it to crossing the spatial-inversion-symmetric point $\lambda_\nu = 0$. Neufeld et al. (`arXiv:2303.17300`) already describe such time delays as neither unique nor universal. Added here:
- (i) Avoiding $\mathcal{I}$ **at every single point** along a gap-preserving path via sublattice-asymmetric real NNN hopping $\gamma \sum_{i=1}^3 \cos(\mathbf{k}\cdot\mathbf{b}_i)\sigma_z$, preserving $C_3$, $\mathcal{T}$, and particle-hole symmetry ($\phi = \pi/2$, so indirect gap = direct gap) everywhere inside $C = -1$ and $\mathbb{Z}_2 = 1$;
- (ii) Connecting the **trivial** inversion partners ($C = 0$ / $\mathbb{Z}_2 = 0$, $|\lambda_\nu| > 3\sqrt{3}\lambda_{SO}$) — which Qian et al.'s 1D cut separates by two topological transitions — **within the trivial phase without ever closing the gap, entering the topological phase, or restoring $\mathcal{I}$**, via anisotropic NN hopping ($t_a: t_1 \to 4t_1 \to t_1$);
- (iii) An exact, closed-form **global** continuous-BZ band-gap lower bound via the cubic discriminant (Steiner deltoid) identity (no grid sampling);
- (iv) A proof covering **all** harmonic orders $n \ge 1$, arbitrary fixed detection polarization, arbitrary elliptical half-cycle-antisymmetric drives, arbitrary instantaneous-eigenbasis $(T_1, T_2)$ relaxation, and exact finite-pulse $\mathrm{CEP} \to \mathrm{CEP}+\pi$ symmetry;
- (v) The exclusion of every gap-stable, global-phase-invariant relation that distinguishes even from odd orders (one that changes when all even-order phases shift by $\pi$). Relations within odd orders only or even orders only are not excluded by the theorem. The numerics show drift with drive strength and ellipticity for $\varphi_2-\varphi_1$ and $\varphi_4-\varphi_3$.

---

## 2. Exact Models and Symmetry Proof (Theorem 1)

### 2.1 Physical Orbital-Position Bloch Hamiltonians

Let $\mathbf{R}$ index Bravais lattice sites and $\mathbf{r}_\alpha$ ($\alpha \in \{A, B\}$) be the intracell orbital positions, symmetric about the inversion center $\mathbf{r} = \mathbf{0}$. In the physical Bloch basis $|\psi_{\mathbf{k},\alpha}\rangle = \sum_{\mathbf{R}} e^{i\mathbf{k}\cdot(\mathbf{R}+\mathbf{r}_\alpha)} |\mathbf{R},\alpha\rangle$, uniform Peierls coupling replaces $\mathbf{k} \mapsto \mathbf{k}_c(t) = \mathbf{k} + \mathbf{A}(t)$ (matching exact real-space bond phases $e^{i\mathbf{A}(t)\cdot(\mathbf{r}_j - \mathbf{r}_i)}$), the current operator is $\mathbf{v}(\mathbf{k}) = \nabla_{\mathbf{k}} H(\mathbf{k})$, and reciprocal periodicity obeys $H(\mathbf{k}+\mathbf{G}) = D_{\mathbf{G}} H(\mathbf{k}) D_{\mathbf{G}}^\dagger$ with constant diagonal unitary $D_{\mathbf{G}} = \operatorname{diag}(e^{-i\mathbf{G}\cdot\mathbf{r}_A}, e^{-i\mathbf{G}\cdot\mathbf{r}_B})$ (check: with $H_{AB}(\mathbf{k}) = \sum_\alpha t_\alpha e^{+i\mathbf{k}\cdot\boldsymbol{\delta}_\alpha}$ and $\boldsymbol{\delta}_1 = \mathbf{r}_B - \mathbf{r}_A$, shifting $\mathbf{k}\mapsto\mathbf{k}+\mathbf{G}$ multiplies $H_{AB}$ by $e^{+i\mathbf{G}\cdot(\mathbf{r}_B-\mathbf{r}_A)} = e^{-i\mathbf{G}\cdot\mathbf{r}_A}e^{+i\mathbf{G}\cdot\mathbf{r}_B}$).

1. **1D Rice–Mele ($a = 1$, $r_A = -1/4$, $r_B = +1/4$):**
   $$H_{\mathrm{RM}}(k; t_1, t_2, m) = \mathbf{d}(k)\cdot\boldsymbol{\sigma}, \quad d_x = (t_1+t_2)\cos(k/2),\ d_y = -(t_1-t_2)\sin(k/2),\ d_z = m.$$
   (Here $H_{AB}(k) = t_1 e^{ik/2} + t_2 e^{-ik/2} = d_x - i d_y$.) Note that inversion $\mathcal{I}$ is broken **if and only if** both $t_1 \neq t_2$ and $m \neq 0$ (at $t_1 = t_2$, inversion about an atom site leaves $H$ invariant, forcing all even harmonics to vanish).

2. **2D Honeycomb Haldane with anisotropic $t_a$ and sublattice-asymmetric NNN hopping $\gamma$ ($a_0 = |\mathbf{a}_1| = |\mathbf{a}_2|$, $a_{cc} = a_0/\sqrt{3}$, $\mathbf{r}_A = (0, -a_{cc}/2)$, $\mathbf{r}_B = (0, +a_{cc}/2)$):**
   Lattice vectors $\mathbf{a}_1 = (\frac{1}{2}, \frac{\sqrt{3}}{2})a_0$, $\mathbf{a}_2 = (-\frac{1}{2}, \frac{\sqrt{3}}{2})a_0$; NN vectors $\boldsymbol{\delta}_1 = (0, a_{cc}) = \mathbf{r}_B - \mathbf{r}_A$, $\boldsymbol{\delta}_2 = \boldsymbol{\delta}_1 - \mathbf{a}_1$, $\boldsymbol{\delta}_3 = \boldsymbol{\delta}_1 - \mathbf{a}_2$; NNN vectors $\mathbf{b}_1 = \boldsymbol{\delta}_3 - \boldsymbol{\delta}_2 = \mathbf{a}_1 - \mathbf{a}_2$, $\mathbf{b}_2 = \boldsymbol{\delta}_2 - \boldsymbol{\delta}_1 = -\mathbf{a}_1$, $\mathbf{b}_3 = \boldsymbol{\delta}_1 - \boldsymbol{\delta}_3 = \mathbf{a}_2$ (satisfying $\mathbf{b}_1 + \mathbf{b}_2 + \mathbf{b}_3 = \mathbf{0}$). With $\phi = \pi/2$ (so $d_0(\mathbf{k}) \equiv 0$, exact particle-hole symmetry $\implies$ indirect gap = direct gap everywhere):
   $$H_{AB}(\mathbf{k}) = t_a e^{i\mathbf{k}\cdot\boldsymbol{\delta}_1} + t_1 e^{i\mathbf{k}\cdot\boldsymbol{\delta}_2} + t_1 e^{i\mathbf{k}\cdot\boldsymbol{\delta}_3} = d_x(\mathbf{k}) - i d_y(\mathbf{k}),$$
   $$d_z(\mathbf{k}; \Delta, \gamma, t_2) = \Delta + \gamma \sum_{i=1}^3 \cos(\mathbf{k}\cdot\mathbf{b}_i) - 2 t_2 \sum_{i=1}^3 \sin(\mathbf{k}\cdot\mathbf{b}_i).$$
   Check periodicity: $e^{i\mathbf{G}\cdot(\mathbf{r}_B - \mathbf{r}_A)} = e^{i\mathbf{G}\cdot\boldsymbol{\delta}_\alpha}$ for $\alpha=1,2,3$ since $\boldsymbol{\delta}_2 - \boldsymbol{\delta}_1 = -\mathbf{a}_1$ and $\boldsymbol{\delta}_3 - \boldsymbol{\delta}_1 = -\mathbf{a}_2$.

3. **2D Spinful Kane–Mele ($\lambda_R = 0$, matching `arXiv:2106.14263` Eq. (6)):**
   $$H_{\mathrm{KM}}(\mathbf{k}) = H_{\mathrm{Haldane}}(\mathbf{k}; t_a, t_1, \lambda_\nu, \gamma, +\lambda_{SO}) \oplus H_{\mathrm{Haldane}}(\mathbf{k}; t_a, t_1, \lambda_\nu, \gamma, -\lambda_{SO}).$$
   Setting $u = \frac{1}{2}a_0 k_x$ and $v = \frac{\sqrt{3}}{2}a_0 k_y$, we have $\sum_{i=1}^3 \sin(\mathbf{k}\cdot\mathbf{b}_i) = \sin(2u) - 2\sin u\cos v$, matching `arXiv:2106.14263` Eq. (6d) identically, and removing the diagonal basis phase $e^{ik_y a_{cc}}$ turns $H_{AB}$ into $t_1[(1 + 2\cos u\cos v) - 2i\cos u\sin v]$ (Eqs. (6a)–(6b) at $t_a = t_1$). Time-reversal $\mathcal{T} = (i s_y \otimes I_2)\mathcal{K}$ satisfies $\mathcal{T} H_{\mathrm{KM}}(-\mathbf{k}) \mathcal{T}^{-1} = H_{\mathrm{KM}}(\mathbf{k})$ because $t_2 \mapsto -t_2$ swaps spin blocks while $\sin(-\mathbf{k}\cdot\mathbf{b}_i) = -\sin(\mathbf{k}\cdot\mathbf{b}_i)$, and $\cos(-\mathbf{k}\cdot\mathbf{b}_i) = +\cos(\mathbf{k}\cdot\mathbf{b}_i)$ preserves $\gamma$ and $\lambda_\nu$.

### 2.2 Exact Inversion Transformation of $H$, $\mathbf{v}$, $\rho$, and $E_{\mathrm{emit},n}$

Let $R_x = \operatorname{diag}(1, -1, -1)$, corresponding to $\sigma_x (\mathbf{a}\cdot\boldsymbol{\sigma}) \sigma_x = (R_x \mathbf{a})\cdot\boldsymbol{\sigma}$ with $\det R_x = +1$. Denote $\lambda = (\Delta, \gamma)$ in 2D (or $m$ in 1D), and $-\lambda = (-\Delta, -\gamma)$ (or $-m$).

*Proof.* Under $\mathbf{k} \mapsto -\mathbf{k}$ and $\lambda \mapsto -\lambda$:
- $H_{AB}(-\mathbf{k})^* = \sum_\alpha t_\alpha e^{i\mathbf{k}\cdot\boldsymbol{\delta}_\alpha} = H_{AB}(\mathbf{k})$ (for real $t_a, t_1$), so $d_x(-\mathbf{k}) = +d_x(\mathbf{k})$ and $d_y(-\mathbf{k}) = -d_y(\mathbf{k})$.
- $d_z(-\mathbf{k}; -\lambda) = -\Delta - \gamma\sum_i \cos(-\mathbf{k}\cdot\mathbf{b}_i) - 2t_2\sum_i \sin(-\mathbf{k}\cdot\mathbf{b}_i) = -(\Delta + \gamma\sum_i \cos(\mathbf{k}\cdot\mathbf{b}_i) - 2t_2\sum_i \sin(\mathbf{k}\cdot\mathbf{b}_i)) = -d_z(\mathbf{k}; +\lambda)$.
Hence $\mathbf{d}(-\mathbf{k}; +\lambda) = R_x \mathbf{d}(\mathbf{k}; -\lambda)$, i.e., $\sigma_x H(-\mathbf{k}; +\lambda)\sigma_x = H(\mathbf{k}; -\lambda)$ (and identically for each spin block of $H_{\mathrm{KM}}$ with $U_{\mathcal{I}} = I_2 \otimes \sigma_x$, and for 1D Rice–Mele with $H_{AB}(-k)^* = H_{AB}(k)$).

Differentiating w.r.t. $\mathbf{k}$ gives $\mathbf{g}_\mu(-\mathbf{k}; +\lambda) = -R_x \mathbf{g}_\mu(\mathbf{k}; -\lambda)$ where $\mathbf{g}_\mu = \partial_{k_\mu}\mathbf{d}$.

Now evolve the Bloch vector $\rho(\mathbf{k}, t) = \frac{1}{2}(I + \mathbf{s}(\mathbf{k}, t)\cdot\boldsymbol{\sigma})$ under the gauge-free optical Bloch equation with instantaneous-eigenbasis relaxation $(T_1, T_2)$:
$$\frac{d\mathbf{s}}{dt} = 2\,\mathbf{d}(\mathbf{k}_c)\times\mathbf{s} - \frac{1}{T_1}\big(\mathbf{s}_\parallel + \hat{\mathbf{d}}(\mathbf{k}_c)\big) - \frac{1}{T_2}\mathbf{s}_\perp, \qquad \mathbf{k}_c = \mathbf{k} + \mathbf{A}(t),$$
where $\hat{\mathbf{d}} = \mathbf{d}/|\mathbf{d}|$, $\mathbf{s}_\parallel = (\mathbf{s}\cdot\hat{\mathbf{d}})\hat{\mathbf{d}}$, and $\mathbf{s}_\perp = \mathbf{s} - \mathbf{s}_\parallel$. (When $T_1 = \infty$, this equals the exact Houston-basis SBE pure-dephasing term used in `arXiv:2106.14263`.) Define $\tilde{\mathbf{s}}(\mathbf{k}, t) \equiv R_x \mathbf{s}(-\mathbf{k}, t; +\lambda, -\mathbf{A})$. Since $-\mathbf{k} - \mathbf{A}(t) = -(\mathbf{k} + \mathbf{A}(t))$, $\mathbf{d}(-\mathbf{k}_c; +\lambda) = R_x \mathbf{d}(\mathbf{k}_c; -\lambda)$, $R_x^T = R_x = R_x^{-1}$, and $\det R_x = +1$, we have:
- $R_x(\mathbf{d}(-\mathbf{k}_c; +\lambda) \times \mathbf{s}(-\mathbf{k}, t; +\lambda, -\mathbf{A})) = \mathbf{d}(\mathbf{k}_c; -\lambda) \times \tilde{\mathbf{s}}(\mathbf{k}, t)$,
- $\tilde{\mathbf{s}}_\parallel = R_x \mathbf{s}_\parallel$, $\tilde{\mathbf{s}}_\perp = R_x \mathbf{s}_\perp$, and $\hat{\mathbf{d}}(\mathbf{k}_c; -\lambda) = R_x \hat{\mathbf{d}}(-\mathbf{k}_c; +\lambda)$,
- equilibrium initial state $\mathbf{s}_{\mathrm{eq}}(\mathbf{k}_c(t_0); -\lambda) = -\hat{\mathbf{d}}(\mathbf{k}_c(t_0); -\lambda) = R_x \mathbf{s}_{\mathrm{eq}}(-\mathbf{k}_c(t_0); +\lambda)$.

Therefore $\tilde{\mathbf{s}}$ solves the exact ODE and initial condition for $(-\lambda, +\mathbf{A})$, so by uniqueness:
$$\mathbf{s}(\mathbf{k}, t; -\lambda, +\mathbf{A}) = R_x \mathbf{s}(-\mathbf{k}, t; +\lambda, -\mathbf{A}).$$
Moreover, $\mathbf{G}$-periodicity holds pointwise on $\operatorname{tr}[\rho \mathbf{v}]$ because $D_{\mathbf{G}}$ is independent of $\mathbf{k}, t$ and cancels by cyclicity, so the BZ average (and any symmetric uniform grid invariant under $\mathbf{k} \mapsto -\mathbf{k} \bmod \mathbf{G}$) yields:
$$j_\mu(t; -\lambda, +\mathbf{A}) = \langle \mathbf{s}(\mathbf{k}, t; -\lambda, +\mathbf{A})\cdot \mathbf{g}_\mu(\mathbf{k}_c; -\lambda)\rangle_{\mathbf{k}} = -\langle \mathbf{s}(-\mathbf{k}, t; +\lambda, -\mathbf{A})\cdot \mathbf{g}_\mu(-\mathbf{k}_c; +\lambda)\rangle_{\mathbf{k}} = -j_\mu(t; +\lambda, -\mathbf{A}).$$
*(For spinful $H_{\mathrm{KM}}$, this holds separately for both spin blocks $t_2 = \pm\lambda_{SO}$, hence for their sum.)*

- **CW / Floquet steady state:** The affine Poincaré map $\mathbf{s}(t_0+T) = L\mathbf{s}(t_0)+\mathbf{b}$ on $\mathbb{R}^3$ satisfies $\frac{d}{dt}|\Delta\mathbf{s}|^2 = -\frac{2}{T_1}|\Delta\mathbf{s}_\parallel|^2 - \frac{2}{T_2}|\Delta\mathbf{s}_\perp|^2 \le -2\min(1/T_1, 1/T_2)|\Delta\mathbf{s}|^2$ (since $\Delta\mathbf{s}\cdot(\mathbf{d}\times\Delta\mathbf{s})=0$ and $\Delta\mathbf{s}_\parallel\perp\Delta\mathbf{s}_\perp$), giving $\|L\|_2 \le e^{-T\min(1/T_1,1/T_2)} < 1$ and hence a unique globally attracting $T$-periodic steady state for any finite $T_1, T_2 > 0$ (and all runs here also obey the complete-positivity condition $T_2 \le 2T_1$). For any half-cycle-antisymmetric periodic drive $\mathbf{A}(t + T/2) = -\mathbf{A}(t)$ (linear, elliptical, or circular, arbitrary $E_0$), this unique steady state obeys $\mathbf{j}(t; +\lambda, -\mathbf{A}) = \mathbf{j}(t + T/2; +\lambda, +\mathbf{A})$. Hence
  $$j_\mu(t; -\lambda, +\mathbf{A}) = -j_\mu(t + T/2; +\lambda, +\mathbf{A}).$$
  Taking Fourier coefficients $J_n = \frac{1}{T}\int_0^T j_\mu(t) e^{in\omega t}\,dt$ and $E_{\mathrm{emit},n} = -in\omega J_n$ gives:
  $$E_{\mathrm{emit},n}(-\lambda) = -e^{-in\pi} E_{\mathrm{emit},n}(+\lambda) = (-1)^{n+1} E_{\mathrm{emit},n}(+\lambda) \quad \forall\, n \ge 1,$$
  so $\varphi_n(-\lambda) \equiv \varphi_n(+\lambda) + (n+1)\pi \pmod{2\pi}$ for every fixed detection polarization $\hat{\mathbf{e}}$ (any linear combination of $j_x, j_y$).
- **Finite symmetric pulses:** For any finite pulse pair satisfying $\mathbf{A}_{\mathrm{CEP}+\pi}(t) = -\mathbf{A}_{\mathrm{CEP}}(t)$ (including $T_1 = T_2 = \infty$), $\mathbf{j}(t; -\lambda, \mathbf{A}_{\mathrm{CEP}+\pi}) = -\mathbf{j}(t; +\lambda, \mathbf{A}_{\mathrm{CEP}})$ holds **identically at all $t$**. For a fixed-CEP multi-cycle pulse $\mathbf{A}(t) = f(t)\mathbf{a}_0(t)$ with smooth envelope $f(t)$ and $\mathbf{a}_0(t+T/2)=-\mathbf{a}_0(t)$, the relation holds asymptotically as the pulse length $N_{\mathrm{cyc}} \to \infty$ (up to envelope spectral-wing leakage between odd and even harmonics; see Sec. 4).
- **Shift-vector reversal:** In the local gauge $|u_n(\mathbf{k}; -\lambda)\rangle = \sigma_x |u_n(-\mathbf{k}; +\lambda)\rangle$, the Berry connections satisfy $A_{nn}^\mu(\mathbf{k}; -\lambda) = -A_{nn}^\mu(-\mathbf{k}; +\lambda)$ and the interband dipole satisfies $d_{cv}^\mu(\mathbf{k}; -\lambda) = -d_{cv}^\mu(-\mathbf{k}; +\lambda)$, so $\partial_{k_\mu}\arg d_{cv}^\mu(\mathbf{k}; -\lambda) = -\partial_{k_\mu}\arg d_{cv}^\mu(-\mathbf{k}; +\lambda)$ (the constant $\pi$ drops out upon differentiating). Hence the gauge-invariant shift vector satisfies $R_{cv}^\mu(\mathbf{k}; -\lambda) = -R_{cv}^\mu(-\mathbf{k}; +\lambda)$. $\square$

### 2.3 Exact Closed-Form Global Gap Lower Bounds Along the Paths

Every path below is piecewise smooth and can be reparametrized by the standard $C^\infty$ bump transition $\sigma(u) = e^{-1/u}/(e^{-1/u}+e^{-1/(1-u)})$ on each segment, visiting the exact same geometric image so the path is $C^\infty$ with the identical gap bound.

1. **1D Rice–Mele path** $(t_1, t_2, m) = (t_0 + R\sin\theta, t_0, R\cos\theta)$, $\theta \in [-\pi/4, 5\pi/4]$, $0 < R < t_0$:
   $$|H_{AB}(k)|^2 = (t_1 - t_2)^2 + 4t_1 t_2 \cos^2(k/2) \ge (t_1 - t_2)^2 = R^2\sin^2\theta,$$
   so $E_g(k, \theta) = 2\sqrt{|H_{AB}(k)|^2 + m^2} \ge 2R > 0$ globally for all $k, \theta$. Both endpoints $\theta = -\pi/4, 5\pi/4$ have $t_1 = t_0 - R/\sqrt{2} < t_2$ and $m = \pm R/\sqrt{2} \neq 0$, strictly breaking $\mathcal{I}$. *(Note: at the single midpoint $\theta = \pi/2$, $m = 0$ restores $\mathcal{I}$ briefly without closing the gap.)*

2. **2D Topological $C_3$-symmetric, $\mathcal{I}$-never-restored path** ($C = -1$ Haldane and $\mathbb{Z}_2 = 1$ Kane–Mele):
   Set $t_a = t_1$, $\phi = \pi/2$, and $(\Delta, \gamma) = (R\cos\theta, R'\sin\theta)$, $\theta \in [0, \pi]$, with $R, R' > 0$ and $\sqrt{R^2 + (3R'/2)^2} < 3\sqrt{3}|t_2|$.
   - Since $(\Delta, \gamma) \neq (0, 0)$ for all $\theta \in [0, \pi]$, **every** $\mathbf{k}$-independent unitary $U \in U(2)$ fails to satisfy $U H(-\mathbf{k}) U^\dagger = H(\mathbf{k})$: Fourier-harmonic separation between NN ($\pm\boldsymbol{\delta}_\alpha$) and NNN ($\pm\mathbf{b}_i$) terms restricts $U$ to either diagonal (ruled out since $t_2\neq 0$ makes $d_z(\mathbf{k})-d_z(-\mathbf{k})\not\equiv 0$) or anti-diagonal sublattice-swapping $U_\alpha = \bigl(\begin{smallmatrix}0 & e^{i\alpha}\\ e^{-i\alpha} & 0\end{smallmatrix}\bigr)$ (ruled out since $d_z(\mathbf{k})+d_z(-\mathbf{k}) = 2\Delta + 2\gamma\sum_i \cos(\mathbf{k}\cdot\mathbf{b}_i) \not\equiv 0$ unless $\Delta = \gamma = 0$). Thus **spatial inversion symmetry is strictly broken at every point along the path**.
   - $C_3$ symmetry, lattice translations, particle-hole symmetry ($d_0 \equiv 0$, so indirect gap = direct gap), and $\mathcal{T}$ (in Kane–Mele) hold at **every** point.
   - **Global analytic gap bound (Steiner deltoid lemma).** Let $z_i = e^{i\mathbf{k}\cdot\mathbf{b}_i}$ ($i = 1, 2, 3$). Since $\mathbf{b}_1 + \mathbf{b}_2 + \mathbf{b}_3 = \mathbf{0}$, $z_1 z_2 z_3 = 1$, and setting $Z = z_1 + z_2 + z_3 = c + is$ (with $c = \sum_i \cos(\mathbf{k}\cdot\mathbf{b}_i)$ and $s = \sum_i \sin(\mathbf{k}\cdot\mathbf{b}_i)$), we have $|H_{AB}(\mathbf{k})|^2 = t_1^2(3 + 2c) = 2t_1^2 x$ where $x \equiv c + \frac{3}{2} \ge 0$. The monic cubic $P(w) = (w - z_1)(w - z_2)(w - z_3) = w^3 - Z w^2 + \bar{Z} w - 1$ has discriminant
     $$\mathrm{Disc}(P) = |Z|^4 - 8\,\mathrm{Re}(Z^3) + 18|Z|^2 - 27 = -64 \prod_{1\le i < j \le 3} \sin^2\!\left(\frac{\mathbf{k}\cdot(\mathbf{b}_i - \mathbf{b}_j)}{2}\right) \le 0.$$
     Substituting $c = -\frac{3}{2} + x$ and $s^2 = \frac{27}{4} - \delta$ yields the exact polynomial identity:
     $$\mathrm{Disc}(P) = (\delta - 9x - x^2)^2 - 32 x^3 \le 0 \implies s(\mathbf{k})^2 \ge \frac{27}{4} - 9x - 4\sqrt{2}\,x^{3/2} - x^2.$$
     For any cutoff $x_{\mathrm{cut}} \in (0, 1]$:
     - If $x \ge x_{\mathrm{cut}}$, then $E_g(\mathbf{k}, \theta) \ge 2|H_{AB}(\mathbf{k})| \ge 2t_1\sqrt{2x_{\mathrm{cut}}}$.
     - If $0 \le x < x_{\mathrm{cut}}$, then $|c| = |x - \frac{3}{2}| \le \frac{3}{2}$, so $|\Delta + \gamma c| \le \sqrt{R^2 + (3R'/2)^2}$, and $|s| \ge s_{\min}(x_{\mathrm{cut}}) = \sqrt{\frac{27}{4} - 9x_{\mathrm{cut}} - 4\sqrt{2}\,x_{\mathrm{cut}}^{3/2} - x_{\mathrm{cut}}^2}$, giving $E_g(\mathbf{k}, \theta) \ge 2(2|t_2| s_{\min}(x_{\mathrm{cut}}) - \sqrt{R^2 + (3R'/2)^2})$.
     Plugging in our parameters:
     - **Haldane $C = -1$** ($t_1 = 1, t_2 = 0.15, R = 0.30, R' = 0.20, x_{\mathrm{cut}} = 0.08$): $2t_1\sqrt{0.16} = 0.80000$, $s_{\min} = 2.42809$, $2(0.30 s_{\min} - \sqrt{0.18}) = \mathbf{0.60832}$, so $E_g(\mathbf{k}, \theta) \ge \mathbf{0.60832} > 0$ globally (numerical minimum at $\mathbf{K}, \mathbf{K}'$: $0.71032$).
     - **Qian Kane–Mele $\mathbb{Z}_2 = 1$** ($t = 0.08, \lambda_{SO} = 0.0048, \lambda_{v,\mathrm{TP}} = 0.8\times 3\sqrt{3}\lambda_{SO} = 0.019953, \gamma_R = 0.25\times 3\sqrt{3}\lambda_{SO} = 0.006235, x_{\mathrm{cut}} = 0.01$): $2t\sqrt{0.02} = 0.02263\text{ a.u.}$, $s_{\min} = 2.57958$, giving $E_g(\mathbf{k}, \theta) \ge \mathbf{0.005455\text{ a.u.} = 0.1484\text{ eV}} > 0$ globally (numerical minimum: $0.005834\text{ a.u.} = 0.1587\text{ eV}$).
   - By homotopy invariance of the Chern / spin-Chern invariant (Fukui–Hatsugai–Suzuki sums on a $48 \times 48$ grid agree at every sampled $\theta$), $C(\theta) \equiv -1$ (Haldane) and $(C_\uparrow, C_\downarrow) \equiv (-1, +1)$, $\mathbb{Z}_2 \equiv 1$ (Kane–Mele) throughout.

3. **2D Trivial $\mathcal{I}$-never-restored detour path** ($C = 0$ Haldane and $\mathbb{Z}_2 = 0$ Kane–Mele):
   For $\Delta_0 > 3\sqrt{3}|t_2|$ and $R_{\mathrm{triv}} > 0$:
   - Segment 1 ($s \in [0, 1]$): $t_a: t_1 \to 4t_1$, $\Delta = +\Delta_0$, $\gamma = 0$. Since $\max_{\mathbf{k}} |\sum_i \sin(\mathbf{k}\cdot\mathbf{b}_i)| = 3\sqrt{3}/2$ (exact: critical points of $\sin u + \sin v - \sin(u+v)$ satisfy $\cos u = \cos v = \cos(u+v)$), $|d_z| \ge \Delta_0 - 3\sqrt{3}|t_2| > 0$ globally.
   - Segment 2 ($s \in [1, 2]$): $t_a = 4t_1$, $\Delta = \Delta_0\cos(\pi(s-1))$, $\gamma = R_{\mathrm{triv}}\sin(\pi(s-1))$. By the reverse triangle inequality, $|H_{AB}(\mathbf{k})| \ge 4t_1 - t_1 - t_1 = 2t_1 > 0$ globally, independent of $\Delta, \gamma, t_2$.
   - Segment 3 ($s \in [2, 3]$): $t_a: 4t_1 \to t_1$, $\Delta = -\Delta_0$, $\gamma = 0$, again $|d_z| \ge \Delta_0 - 3\sqrt{3}|t_2| > 0$.
   - Notice $(\Delta, \gamma) \neq (0, 0)$ at **every** $s \in [0, 3]$, so $\mathcal{I}$ is never restored; $d_0 \equiv 0$ so indirect gap = direct gap; and homotopy invariance gives $C(s) \equiv 0$, $\mathbb{Z}_2(s) \equiv 0$ everywhere.
   - Parameters: Haldane ($t_1 = 1, t_2 = 0.15, \Delta_0 = 1.2, R_{\mathrm{triv}} = 0.25$): analytic global bound $2(1.2 - 3\sqrt{3}\cdot 0.15) = \mathbf{0.84115}$ (numerical minimum $0.84115$). Kane–Mele NP ($t = 0.08, \lambda_{SO} = 0.0048, \lambda_{v,\mathrm{NP}} = 1.2\times 3\sqrt{3}\lambda_{SO} = 0.029930, \gamma_R = 0.5\times 3\sqrt{3}\lambda_{SO}$): analytic global bound $2(0.2\times 3\sqrt{3}\lambda_{SO}) = \mathbf{0.009977\text{ a.u.} = 0.2715\text{ eV}}$ (numerical minimum $0.2715\text{ eV}$).

*(Remark on global-phase-sensitive observables: if one drops global-phase invariance and includes $\varphi_1$ alone, $\mathcal{I}$ leaves $\varphi_1$ invariant and flips $\varphi_2$ by $\pi$, whereas a pure half-cycle time delay shifts $\varphi_1$ by $\pi$ and leaves $\varphi_2$ invariant. However, the question asks about a discrete relation **among the phases $\varphi_n$ of several orders**, such as even and odd orders being in phase or in antiphase, which is invariant under a common offset $\varphi_n \mapsto \varphi_n + \phi_0$ — and on all such relations, $\varphi_n + (n+1)\pi$ and $\varphi_n + n\pi$ have the same effect.)*

---

## 3. Numerical results

The runs are produced by `run_pc008436.py` with the solver `hhg_solver.py` and saved in `results_data.json`; the $nk=96$ and time-step data are in `convergence_spotcheck.json`.

### 3.1 Inversion identity at the end points of the gap-preserving paths

Let $\mathrm{err}_{\max} = \max_{n \in \{1..12\}\text{ or }\{1..15\},\, |E_n|>10^{-8}\max|E|} \big|\mathrm{wrap}_{(-\pi,\pi]}(\varphi_n(H_1) - \varphi_n(H_0) - (n+1)\pi)\big|$.

| Model & Sector | Path (Gap Lower Bound) | Drive & Detection | $\mathrm{err}_{\max}$ (rad) |
|---|---|---|---|
| **1D Rice–Mele** (`t0=1, R=0.4, ω=0.35, E0=0.45`) | $\theta \in [-\frac{\pi}{4}, \frac{5\pi}{4}]$ ($E_g \ge 0.80000$) | CW ($T_1=T, T_2=T/2$, $n_w=24$) | **$2.81 \times 10^{-10}$** |
| 1D Rice–Mele (shift vector, $\|d_{cv}\|>10^{-2}$) | endpoints $\pm m$ | $\max\|R_{cv}(k;+m)+R_{cv}(-k;-m)\|$ | **$3.09 \times 10^{-10}$** |
| 1D Rice–Mele (finite pulse, $T_1=\infty, T_2=T/2$) | $\mathrm{CEP}=0$ vs $\pi$, FWHM $6T$ | $\max\|J(t;+m,0)+J(t;-m,\pi)\|$ | **$4.30 \times 10^{-16}$** |
| **2D Haldane $C=-1$** (`t1=1, t2=0.15, R=0.3, R'=0.2`) | $C_3$, $\mathcal{I}$-broken ($E_g \ge 0.60832$; num. $0.71032$) | CW lin. $\hat{y}$, detect $\hat{y}$ | **$9.68 \times 10^{-11}$** |
| 2D Haldane $C=-1$ | same | CW lin. $\hat{y}$, detect $\hat{x}$ | **$4.97 \times 10^{-10}$** |
| 2D Haldane $C=-1$ | same | CW ellip. ($\varepsilon=0.3$), detect $\hat{y}$ | **$8.98 \times 10^{-11}$** |
| 2D Haldane $C=-1$ (shift vector) | endpoints $\pm\Delta$, $\|d_{cv}^y\|>10^{-2}$ | $\max\|R_{cv}^y(\mathbf{k};+\Delta)+R_{cv}^y(-\mathbf{k};-\Delta)\|$ | **$5.99 \times 10^{-11}$** |
| **2D Haldane $C=0$** (`d0=1.2, R_triv=0.25`) | $t_a:1\to 4\to 1$, $\mathcal{I}$-broken ($E_g \ge 0.84115$) | CW lin. $\hat{y}$, detect $\hat{y}$ / $\hat{x}$ | **$1.67 \times 10^{-10}$ / $3.04 \times 10^{-11}$** |
| **2D Kane–Mele TP $\mathbb{Z}_2=1$** (Qian params) | $C_3, \mathcal{T}, \mathcal{I}$-broken ($E_g \ge 0.1484\text{ eV}$; num. $0.1587\text{ eV}$) | CW lin. $\hat{y}$, detect $\hat{y}$ ($n\le 15$) | **$1.41 \times 10^{-9}$** |
| 2D Kane–Mele TP $\mathbb{Z}_2=1$ | same | CW ellip. ($\varepsilon=0.25$), detect $\hat{y}$ | **$1.54 \times 10^{-10}$** |
| 2D Kane–Mele TP $\mathbb{Z}_2=1$ (finite pulse, $T_1=\infty$) | $\mathrm{CEP}=0$ vs $\pi$, FWHM $160\text{ fs}$ | $\max\|J_y(t;+,0)+J_y(t;-,\pi)\|$ | **$5.90 \times 10^{-16}$** |
| **2D Kane–Mele NP $\mathbb{Z}_2=0$** (Qian params) | $t_a$ detour, $\mathcal{T}, \mathcal{I}$-broken ($E_g \ge 0.2715\text{ eV}$) | CW lin. $\hat{y}$, detect $\hat{y}$ ($n\le 15$) | **$8.34 \times 10^{-10}$** |

All 2D operator inversion checks satisfy $\max_{\mathbf{k}}|\sigma_x H(-\mathbf{k};+\Delta)\sigma_x - H(\mathbf{k};-\Delta)| = 0.0$ and identical $0.0$ velocity residuals. Sample 2D Haldane $C = -1$ (linear $\hat{y}$, detect $\hat{y}$) endpoint amplitudes and phase shifts: $n=1$: $|E_1|=1.473\times 10^{-3}, \Delta\varphi_1 = 0.0000$; $n=2$: $|E_2|=1.361\times 10^{-4}, \Delta\varphi_2 = +\pi$ ($\mathrm{err}=4.62\times 10^{-11}$); $n=3$: $|E_3|=1.181\times 10^{-3}, \Delta\varphi_3 = 0$; $n=4$: $|E_4|=2.210\times 10^{-4}, \Delta\varphi_4 = -\pi$ ($\mathrm{err}=5.87\times 10^{-11}$); $n=6$: $|E_6|=1.651\times 10^{-4}, \Delta\varphi_6 = -\pi$. Along the $C_3$-symmetric, $\mathcal{I}$-never-restored path $\theta \in [0, \pi]$, $\varphi_2 - \varphi_1$ moves smoothly from $+3.0831$ ($\theta=0$) $\to +0.8539$ ($\theta=\pi/2$, where $|E_{y2}| = 1.25\times 10^{-4}$ stays nonzero) $\to -0.0585$ ($\theta=\pi$, exact shift $-\pi$), and $\varphi_4 - \varphi_3$ moves from $-1.5601 \to +1.7927 \to +1.5815$ (exact shift $+\pi$).

### 3.2 Finite Gaussian Pulses (Same CEP, $T_1 = \infty$) and Spectral-Wing Leakage

| Model | FWHM | Cycles $N_{\mathrm{cyc}}$ | Pulse res. $2\pi/N_{\mathrm{cyc}}$ | $\mathrm{err}_{\max}$ (rad) |
|---|---|---|---|---|
| 1D Rice–Mele ($T_2=T/2$) | $6T$ | 6 | 1.047 | $1.799$ (wing leakage) |
| 1D Rice–Mele ($T_2=T/2$) | $12T$ | 12 | 0.524 | $4.35 \times 10^{-2}$ |
| 1D Rice–Mele ($T_2=T/2$) | $24T$ | 24 | 0.262 | $3.39 \times 10^{-4}$ |
| 2D Haldane $C=-1$ ($T_2=T/2$) | $6T$ | 6 | 1.047 | $2.82 \times 10^{-2}$ |
| 2D Haldane $C=-1$ ($T_2=T/2$) | $12T$ | 12 | 0.524 | $8.30 \times 10^{-4}$ |
| 2D Kane–Mele TP ($T_2=T/4$) | 160 fs | 7.16 | 0.878 | odd: $0.197$; even: $2.969$ |
| 2D Kane–Mele TP ($T_2=T/4$) | 320 fs | 14.32 | 0.439 | odd: $0.0229$; even: $1.527$ |

The contrast between Haldane (where $|E_2|/|E_1| \approx 0.092$, giving $\mathrm{err}_{\max}=8.3\times 10^{-4}$ at $N_{\mathrm{cyc}}=12$) and Qian Kane–Mele (where $|E_2|/|E_1| \approx 3.6\times 10^{-3}$, $25\times$ weaker relative even orders, so the wing of $n=1,3$ contaminates even-order bins in a 160–320 fs Gaussian pulse with $T_1=\infty$) explains the difference; switching $\mathrm{CEP}: 0 \to \pi$ eliminates it to $5.90\times 10^{-16}$.

### 3.3 Topological band inversion in Qian et al.'s Kane–Mele Model (`arXiv:2106.14263`)

Parameters matching `arXiv:2106.14263` ($t = 0.08\text{ a.u.}$, $\lambda_{SO} = 0.06t = 0.0048\text{ a.u.}$, $a_0 = 5.16\text{ a.u.}$, $\lambda = 6.7\ \mu\text{m}$ [$\omega = 0.006801\text{ a.u.}, T = 22.349\text{ fs}$], $E_0 = 7.18\text{ MV/cm}$ [$0.001396\text{ a.u.}$], linear $\hat{y}$ drive, $T_1 = T, T_2 = T/4$, $nk = 54, \mathrm{spc} = 280$). Fukui–Hatsugai–Suzuki spin-Chern numbers: NP ($\lambda_\nu = 1.2\times 3\sqrt{3}\lambda_{SO}$, exact $K$-point gap $E_g = 2\times 0.2\times 3\sqrt{3}\lambda_{SO} = 0.009977\text{ a.u.} = 0.2715\text{ eV}$): $(C_\uparrow, C_\downarrow) = (0, 0) \implies \mathbb{Z}_2 = 0$; TP ($\lambda_\nu = 0.8\times 3\sqrt{3}\lambda_{SO}$, exact $K$-point gap $E_g = 0.2715\text{ eV}$, matching `arXiv:2106.14263` Fig. 2 `"0.27 eV"`): $(C_\uparrow, C_\downarrow) = (-1, +1) \implies \mathbb{Z}_2 = 1$; TP2 (fixed $\lambda_\nu = \lambda_{v,\mathrm{NP}}$, $\lambda_{SO} = 0.10t$, exact $K$-point gap $E_g = 0.6334\text{ eV}$, `nk=48`): $(C_\uparrow, C_\downarrow) = (-1, +1) \implies \mathbb{Z}_2 = 1$. *(Note: `results_data.json`'s `NP_info`/`TP_info` fields evaluated `eg_direct_min` on `nk=64`, where $3\nmid 64$ misses $\mathbf{K}$, and therefore read $0.3695/0.3674\text{ eV}$; the exact $K$-point gaps are those quoted here, and `run_pc008436.py` uses `nk=66`.)*

| $n$ | $\Delta\varphi_n$ (NP $\to$ TP, rad) | dist from $n\pi$ | dist from $(n+1)\pi$ | $\Delta\varphi_n$ (fixed $\lambda_\nu$, NP $\to$ TP2) |
|---|---|---|---|---|
| 1 | $-0.0051$ | $3.1365$ | $0.0051$ | $-0.0319$ |
| 2 | $+2.7126$ | $2.7126$ | $0.4290$ | $+2.2589$ |
| 3 | $+0.0096$ | $3.1320$ | $0.0096$ | $+0.0088$ |
| 4 | $-3.1200$ | $3.1200$ | $0.0216$ | $+2.9257$ |
| 5 | $+0.1511$ | $2.9905$ | $0.1511$ | $-0.2150$ |
| 6 | $-3.1377$ | $3.1377$ | $0.0039$ | $+2.4789$ |
| 7 | $+0.1378$ | $3.0038$ | $0.1378$ | $-0.2408$ |
| 8 | $+3.1072$ | $3.1072$ | $0.0344$ | $+2.5244$ |
| 9 | $+0.2852$ | $2.8564$ | $0.2852$ | $-0.5418$ |
| 10 | **$-0.1840$** | **$0.1840$** | **$2.9575$** | **$-0.1428$** |
| 11 | $+0.2332$ | $2.9084$ | $0.2332$ | $-0.3747$ |
| 12 | **$+0.6176$** | **$0.6176$** | **$2.5240$** | **$+0.1919$** |

Across the topological transition of Qian et al.'s model, $\Delta\varphi_n$ is **not** a uniform half-cycle shift $n\pi$: orders $n=1\text{–}9, 11$ lie closer to $(n+1)\pi$ (even flipped, odd unshifted, with growing order-dependent deviations up to $0.88\text{ rad}$ at $n=2$ in NP$\to$TP2), while $n=10$ jumps back to near $0$ ($-0.184\text{ rad}$ / $-0.143\text{ rad}$) and $n=12$ lands at $+0.618\text{ rad}$ ($+0.192\text{ rad}$ in NP$\to$TP2). These values are at $nk=54$; no finer-grid check of orders $n\ge10$ is included.

*(Centrosymmetric control: Haldane at $\Delta = \gamma = 0$, $t_a = 3 \to 1$, $C = 0 \to -1$: even harmonics vanish to $1.16\times 10^{-14}$ in both phases, so even–odd phase relations are undefined; odd-order shifts vary smoothly between $-1.26$ and $+1.73\text{ rad}$.)*

### 3.4 Fixed-Hamiltonian Drive-Strength $E_0$ and Ellipticity $\varepsilon$ Dependence ($nk = 64$ and $96$)

Holding the topological Kane–Mele Hamiltonian strictly fixed ($\mathbb{Z}_2 = 1$, $\lambda_\nu = 0.8\times 3\sqrt{3}\lambda_{SO}$, $\gamma = 0$, $T_1 = T, T_2 = T/4$, detect $\hat{y}$), values at $nk = 64$ and $nk = 96$ (`convergence_spotcheck.json`, $\mathrm{spc}=240, n_w=18$):

| Drive ($E_0$ [MV/cm], $\varepsilon$) | $\varphi_2 - \varphi_1$ (`nk=64 / 96`) | $\varphi_4 - \varphi_3$ (`nk=64 / 96`) | $|E_4|$ (`nk=96`) |
|---|---|---|---|
| `(1.50, 0.0)` | $+2.586 / +2.560$ | $-1.030 / -1.129$ | $1.63\times 10^{-8}$ |
| `(7.18, 0.0)` | $-2.160 / -2.182$ | $-1.481 / -1.526$ | $8.01\times 10^{-8}$ |
| `(16.0, 0.0)` | $-2.724 / -2.710$ | $-1.542 / -1.525$ | $1.92\times 10^{-7}$ |
| `(7.18, 0.3)` | $-1.933 / -1.923$ | $-2.390 / -2.302$ | $2.09\times 10^{-7}$ |
| `(7.18, 0.6)` | $-0.233 / -0.243$ | $-2.890 / -2.841$ | $5.05\times 10^{-7}$ |

*(Note: $\varphi_6-\varphi_5$ and $\varphi_8-\varphi_7$ are not converged between $nk=64$ and $96$ and are not used. The 25-point `nk=36` sweeps in `results_data.json` are used only qualitatively.)* The two differences shown agree between $nk=64$ and $nk=96$ to $0.009\text{–}0.099\text{ rad}$. At $nk=96$:
- Varying $E_0$ from $1.50$ to $7.18\text{ MV/cm}$ shifts $\varphi_2 - \varphi_1$ by **$+1.541\text{ rad}$ ($88.3^\circ$)** (wrapped mod $2\pi$: $\mathrm{wrap}(-2.182 - 2.560) = +1.541$).
- Varying $\varepsilon$ from $0$ to $0.6$ shifts $\varphi_2 - \varphi_1$ by **$+1.939\text{ rad}$ ($111.1^\circ$)** and $\varphi_4 - \varphi_3$ by **$-1.316\text{ rad}$ ($75.4^\circ$)**.

A fixed threshold on either difference that falls inside its range of variation would therefore not be independent of the drive.

### 3.5 Integrator Validation and Numerical Convergence

- **RK4 compared with a Rodrigues midpoint-rotation integrator ($T_1 = T_2 = \infty$):**
  - 2D Haldane ($C = -1$, 1 cycle, `nk=16`): `spc=200` $\to 2.641\times 10^{-4}$; `spc=400` $\to 6.588\times 10^{-5}$; `spc=800` $\to 1.646\times 10^{-5}$ (ratios $4.008, 4.003$ as expected for a second-order midpoint rule).
  - 1D Rice–Mele (2 cycles, `nk=200, spc=400`): $\max|\Delta J| = 1.50\times 10^{-5}$.
- **Haldane CW phase convergence** (Exp 2A endpoint, $n \le 9, |E_n| > 10^{-6}$):
  - vs. `nk=96`: `nk=36` $\to 0.237\text{ rad}$, `nk=48` $\to 0.0730\text{ rad}$, `nk=64` $\to 0.0182\text{ rad}$.
  - vs. `spc=640`: `spc=160` $\to 8.17\times 10^{-3}\text{ rad}$, `spc=240` $\to 1.45\times 10^{-3}\text{ rad}$, `spc=320` $\to 4.17\times 10^{-4}\text{ rad}$.
- **Relaxation-time independence of the inversion identity** (2D Haldane endpoints, `nk=36, spc=240, nw=22`):
  - `T1=T, T2=T/4`: $3.48\times 10^{-10}$; `T1=T, T2=T/2`: $2.04\times 10^{-10}$; `T1=T, T2=T`: $6.87\times 10^{-9}$;
  - `T1=T2=inf` finite Gaussian pulse ($\mathrm{CEP}=0$ vs $\pi$, time domain): $7.35\times 10^{-16}$.

---

## 4. Limitations and what remains open

1. **Relations the theorem does not cover.** Relations within odd orders only or within even orders only; and global-phase-sensitive observables such as $\varphi_1$ alone, where inversion adds $(n+1)\pi$ and a half-cycle delay adds $n\pi$.
2. **Smaller classes:** If the class is restricted to a fixed sign of the sublattice potential $\Delta$, the end points of Theorem 1 cannot both be reached, and the theorem says nothing.
3. **Rashba SOC ($\lambda_R \neq 0$), multi-band *ab initio* DFT, and many-body interactions:** Extending the explicit $\mathcal{I}$-avoiding gap-preserving homotopy numerically to $\lambda_R \neq 0$ (which mixes $s_z$) or full *ab initio* Na$_3$Bi / BiTeI Hamiltonians with arbitrary intracell dipoles is not done here.
4. **Pure-dephasing CW limit ($T_1 = \infty, T_2 < \infty$):** Without $T_1$ relaxation, CW driving heats populations monotonically and retains turn-on memory at $t = 0$, breaking strict $T$-periodicity; finite $T_1$ (CW) or $\mathrm{CEP} = 0$ vs $\pi$ (finite pulse, including $T_1 = T_2 = \infty$) restores exact inversion symmetry.

---

## 5. Reproduction

Run in this folder (needs numpy, numba):
```bash
PC008436_WORKERS=3 NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 run_pc008436.py
```
This writes `results_data.json` (about 7 minutes on 3 cores). The $nk=96$ values in `convergence_spotcheck.json` come from additional runs of the same solver; no separate script for them is included. In the saved `results_data.json` the Kane–Mele gap bound is stored rounded as `0.00546`; the value is `0.0054548 a.u.`

---

## 6. References

- Riaz, Deng, Xiang, Zu, *J. Phys.: Condens. Matter* (2026), `https://iopscience.iop.org/article/10.1088/1361-648X/aea1b4`.
- Qian, Yu, Jiang, Zhang, Gao, Shi, Pi, Weng, Lu, *Phys. Rev. X* **12**, 021030 (2022), `https://arxiv.org/abs/2106.14263`.
- Neufeld, Tancogne-Dejean, Hübener, De Giovannini, Rubio, *Phys. Rev. X* **13**, 031011 (2023), `https://arxiv.org/abs/2303.17300`.
