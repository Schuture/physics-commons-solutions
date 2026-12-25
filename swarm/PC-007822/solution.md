# No-go results for reading the Chern number from harmonics of order two and higher (PC-007822)

## Summary

The question is whether harmonics with $n \ge 2$, recorded while at least two drive parameters are varied, can be converted into the Chern number $C$ of a gapped 2D insulator. The linear Hall response and pump–probe readout of the transverse current in time are excluded, and a proof that no such map exists for a stated class counts as an answer.

**Result.** No such map exists for classes that contain Landau levels, and no noise-tolerant map exists for lattice models with unbounded band number and bandwidth (and lattice constant going to zero). The reason is that filled Landau levels carry any Chern number but, by Kohn's theorem, respond exactly linearly to a uniform field, so they add to $C$ without emitting harmonics.

**Not covered.** The class with fixed band number, lattice constant, gap and bandwidth, with all harmonics and a continuous range of drives, stays open. For that class we give only a numerical example and a restricted symmetry statement (items 3a–3c).

1. **Theorem 1 (all harmonics, all uniform drives; classes that contain Landau levels).**
   Let $\mathcal{C}_{\mathrm{MB}}(g_0)$ be the class of clean 2D gapped insulators admitting periodic magnetic Bloch bands on a magnetic Brillouin zone torus $T^2$ with direct gap $g \ge g_0 > 0$ and arbitrary integer Chern number $C \in \mathbb{Z}$. For any $C^2$ periodic 2D gapped Bloch insulator $H_0(\mathbf{k})$ (e.g., the $|C_0| = 2$ slice of $\mathcal{H}_2$ in `arXiv:2612.36038`) and any $\nu \in \mathbb{Z}$, form the decoupled stack $H_\nu = H_0 \oplus H_{\mathrm{LL}}^{(\nu)}$ carrying total Chern number $C(H_\nu) = C_0 + \nu \in \mathbb{Z}$ and uniform direct gap $\ge \min(g(H_0), \hbar\omega_c) \ge g_0$. By Kohn's theorem (exact Heisenberg equations for kinetic velocity, valid even with arbitrary translation-invariant two-body interactions in the Landau-level sector), for **every** spatially uniform classical driving field $\mathbf{E}(t)$ with spectral support in $S \subset \mathbb{R}$,
   $$\mathbf{J}[H_\nu](\Omega) = \mathbf{J}[H_0](\Omega) \qquad \forall\, \Omega \notin S \cup (-S)$$
   **identically** (yield, polarization, ellipticity, helicity, and phase). In particular, under any monochromatic drive of arbitrary intensity, ellipticity, polarization orientation, phase, and frequency, **all harmonics $n \ge 2$** are identically independent of $C = C_0 + \nu \in \mathbb{Z}$ (while the excluded $n = 1$ Hall response recovers $\sigma_{yx}(0) = \nu e^2/h$). Under any two-color/pump–probe drive with spectral support in $\{\pm\omega_1, \pm\omega_2\}$ (arbitrary helicities, intensities, ellipticities, delays), all generated harmonic and wave-mixing frequencies outside $\{\pm\omega_1, \pm\omega_2\}$ are likewise identically independent of $\nu$.
   - **Corollary 1 (Noise-tolerant non-identifiability under generic non-parabolic periodic potentials):** Adding any smooth periodic scalar potential $\lambda V(\mathbf{r})$ ($|\lambda|\|V\|_\infty < \hbar\omega_c/2$) to $H_{\mathrm{LL}}^{(\nu)}$ preserves the direct gap $\ge \hbar\omega_c - 2|\lambda|\|V\|_\infty > 0$ and exact $C = \nu$, generates nonzero $n \ge 2$ harmonics for $\lambda \ne 0$, and obeys an exact uniform bound $\|\delta\mathbf{J}_{\nu,\lambda}(t)\| \le \frac{|\nu| e |\lambda|\|\nabla V\|_\infty}{2\pi \ell_B^2 m^*}(|\omega_c|^{-1} + t)$ on any finite pulse $[0, T]$. Thus no map tolerant to any fixed error $\epsilon > 0$ can distinguish any two Chern numbers $C_1, C_2 \in \mathbb{Z}$ even on strictly non-parabolic insulators with nonzero HHG.

2. **Theorem 2 (lattice limit with unbounded band number and bandwidth: Harper–Hofstadter sequence).**
   Within finite-band tight-binding periodic Bloch Hamiltonians $H^{(q)}(\mathbf{k}) \in \mathrm{Herm}(\mathbb{C}^q)$ with uniform Peierls coupling $H^{(q)}(\mathbf{k} + e\mathbf{A}(t)/\hbar)$ (flux $\Phi/\Phi_0 = \operatorname{sgn}(B)/q$, lattice constant $a_q = \ell_B\sqrt{2\pi/q}$, hopping $t_q = q\hbar|\omega_c|/(4\pi)$ at fixed physical $m^*, \omega_c, \ell_B$, giving direct gap $g_q \to \hbar|\omega_c|$ uniformly bounded below for $q \ge q_0(\nu_{\max})$ and exact Chern number $C = \nu$ for the lowest $|\nu|$ filled bands), we prove via the exact discrete Heisenberg equation and operator energy bounds that for any smooth finite driving field $\mathbf{E}(t)$ on $[0, T]$ and any $|\nu| \le \nu_{\max}$,
   $$\big\|\mathbf{J}_\nu^{(q)}(t) - \mathbf{J}_{\mathrm{LL},\nu}(t)\big\| \le \frac{C(\mathbf{E}, T, \nu, \omega_c)}{q} \xrightarrow{q \to \infty} 0.$$
   (Here the band count $d = q$ and bandwidth $W_q \le 8t_q \propto q$ grow unboundedly while the direct gap stays uniformly $\ge g_0 > 0$ and the carrier density $n_\nu = |\nu|/(2\pi\ell_B^2)$ and physical field $\mathbf{E}(t)$ stay fixed.) Thus within the class of all tight-binding models with uniform Peierls coupling and minimum gap $g_0 > 0$, with no bound on band number or bandwidth, no noise-tolerant map from any bounded-field collection of $n \ge 2$ harmonics can recover $C \in \mathbb{Z}$.

3. **Fixed band number, lattice constant, gap and bandwidth: examples only.**
   - **(a) One numerical example ($C = 0$ vs. $C = -2$).** A $C=0$ and a $|C|=2$ two-band model whose $n=2,3$ harmonics agree for four drives; it does not treat arbitrary finite drive sets. The 32 real observables (real and imaginary parts of $J_x(n\omega)$ and $J_y(n\omega)$ for $(\varepsilon, E_0) \in \{0.0, 0.6\} \times \{1.5, 2.5\}$, $\omega = 3.0$, $n_{\mathrm{cyc}} = 4$) agree to a relative residual of $1.26 \times 10^{-14}$ on the coarse grid used for the fit ($N_k = 24, N_t = 240$) and of $1.53 \times 10^{-3}$ for the same parameters on a finer grid ($N_k = 36, N_t = 480$). The $n = 1$ current still differs by $|\Delta J_y(1\omega)| = 0.0825$.
   - **(b) Longitudinal currents alone are not enough:** For any 2D Bloch Hamiltonian satisfying $H^*(k_x, k_y) = H(k_x, -k_y)$ (e.g., $\mathcal{H}_1$ with $C=-1$, or $\mathcal{H}_2$ with $C=-2$), the stacks $H_+ = H \oplus H$ ($C = 2C_0$) and $H_- = H \oplus H^*$ ($C = 0$) produce identical longitudinal currents $J_x(n\omega)$ for all $n \ge 1$ under every real $x$-polarized drive $A_x(t)$ (arbitrary pulse shape, intensity, frequency, chirp, or delay), while $J_y$ differs.
   - **(c) Proposed indicators change under gap-preserving deformations (numerical, $|C| = 0, 1, 2, 3$):** Using the exact 2D slices of $\mathcal{H}_1$ ($C = -1$), $\mathcal{H}_2$ ($C = -2$), and $\mathcal{H}_3$ ($C = -3$) from `arXiv:2612.36038` (up to $N_k = 64$–$128$), we find that gap-preserving energy scaling $(1 + \alpha\cos k_x)\mathcal{H}_2(\mathbf{k})$ (identical eigenstates and Berry curvature) and momentum diffeomorphisms $\mathbf{k} \mapsto \mathbf{k} + \beta\sin\mathbf{k}$ vary $I_{\mathrm{LP}}^{(5)}$ across a $58\times$–$73\times$ range at fixed $C = -2$ (straddling both $|C| = 1$ and $|C| = 3$), shrink $|\widetilde{\mathrm{CD}}_{\mathrm{tot}}^{(5)}|$ from $0.982$ to $0.632$ at $N_k = 64$ (below the values $0.826$ for one $|C| = 1$ model and $0.800$ for one $C = 0$ model), and reverse the signs of $\widetilde{\mathrm{CD}}_{\mathrm{tot}}^{(3)}$ and $\widetilde{\mathrm{CD}}_{\mathrm{tot}}^{(7)}$.

---

## 1. Conventions and Sign Checks

We use natural units $\hbar = e = 1$ (restoring $\hbar, e, m^*$ in theorem statements for clarity), with electron charge $-e$ ($e > 0$). Under a spatially uniform electric field $\mathbf{E}(t) = -\dot{\mathbf{A}}(t)$, minimal coupling enters the Bloch Hamiltonian as $H(\mathbf{K} + e\mathbf{A}(t)/\hbar)$ with conserved canonical crystal momentum $\mathbf{K}$, velocity operator $\mathbf{v} = \partial_{\mathbf{k}} H/\hbar$, and electric current density
$$\mathbf{J}(t) = -\frac{e}{A_{\mathrm{cell}}} \left\langle \operatorname{tr}\!\big(\rho(\mathbf{K}, t)\,\mathbf{v}(\mathbf{K} + e\mathbf{A}(t)/\hbar)\big) \right\rangle_{\mathbf{K}}.$$

We define the Berry connection, curvature, and Chern number via an occupied frame $U(\mathbf{k}) = (|u_1(\mathbf{k})\rangle, \dots, |u_r(\mathbf{k})\rangle)$ with projector $P = U U^\dagger$:
$$\mathcal{A}_j = i \sum_{a=1}^r \langle u_a | \partial_j u_a \rangle, \qquad \Omega = \partial_x \mathcal{A}_y - \partial_y \mathcal{A}_x = i \operatorname{tr}\!\big(P[\partial_x P, \partial_y P]\big), \qquad C = \frac{1}{2\pi} \int_{\mathrm{BZ}} \Omega(\mathbf{k})\, d^2k.$$
In our convention, for electron charge $-e$, the linear Kubo static Hall conductivity is $\sigma_{yx}(0) = +\frac{e^2}{h} C$ (and $\sigma_{xy}(0) = -\frac{e^2}{h} C$). Numerically, $C$ is computed via the gauge-invariant Fukui–Hatsugai–Suzuki (FHS) plaquette flux $-\operatorname{Im}\log(L_x(\mathbf{k}) L_y(\mathbf{k}+\Delta\mathbf{k}_x) L_x(\mathbf{k}+\Delta\mathbf{k}_y)^* L_y(\mathbf{k})^*)$, with the exact flat orbital-position gluing matrix $H(\mathbf{k} + \mathbf{b}_x) = D H(\mathbf{k}) D^\dagger$ for the Harper–Hofstadter model (`hhg_solver.py`).

---

## 2. Theorem 1: no-go for all harmonics and all uniform drives in $\mathcal{C}_{\mathrm{MB}}(g_0)$

### Definition of the class $\mathcal{C}_{\mathrm{MB}}(g_0)$

Fix $g_0 > 0$, $m^* > 0$, and $B_0 = m^* \omega_{c0}/e > 0$ with $\hbar\omega_{c0} \ge g_0$ and magnetic length $\ell_B = \sqrt{\hbar/(e B_0)}$. For each integer $\nu \in \mathbb{Z}$, define the clean gapped 2D Hamiltonian $H_{\mathrm{LL}}^{(\nu)}$:
- For $\nu \ne 0$: a single-particle 2D parabolic electron gas in uniform perpendicular magnetic field $B = \operatorname{sgn}(\nu) B_0$, with Landau gauge $\mathbf{A}_B(\mathbf{r}) = (0, B x)$,
  $$\hat{H}_{\mathrm{LL}}^{(\nu)} = \frac{\hat{p}_x^2 + (\hat{p}_y + e B \hat{x})^2}{2 m^*} - |\nu|\hbar\omega_{c0},$$
  with chemical potential $\mu = 0$ lying exactly at midgap between the $(|\nu|-1)$-th and $|\nu|$-th Landau levels (direct gap $g = \hbar\omega_{c0} \ge g_0$).
- For $\nu = 0$: the trivial two-band flat insulator $H_{\mathrm{LL}}^{(0)} = \operatorname{diag}(-\hbar\omega_{c0}/2, +\hbar\omega_{c0}/2)$ with $\mu = 0$ (rank 1 occupied, direct gap $\hbar\omega_{c0} \ge g_0$, $C = 0$, $\mathbf{v} = \mathbf{0}$).

Given any $C^2$ periodic 2D Bloch insulator $H_0(\mathbf{k})$ with direct gap $g(H_0) \ge g_0$, chemical potential $\mu = 0$, and Chern number $C_0 \in \mathbb{Z}$, define the decoupled direct sum
$$H_\nu = H_0 \oplus H_{\mathrm{LL}}^{(\nu)}.$$
(More generally, $\mathcal{C}_{\mathrm{MB}}(g_0)$ includes smooth periodic-potential deformations $H_{\mathrm{LL}}^{(\nu)} + \lambda V(\mathbf{r})$ with $|\lambda|\|V\|_\infty < \hbar\omega_{c0}/2$, and optional translation-invariant two-body interactions $V_{\mathrm{ee}}(\mathbf{r}_i - \mathbf{r}_j)$ within the Landau-level sector.)

### Proof of Theorem 1

**Step 1 (Magnetic Bloch bands, gap, and Chern number).**
Choose any rectangle $\mathbf{a}_1 = (a_1, 0)$, $\mathbf{a}_2 = (0, a_2)$ enclosing one flux quantum, $a_1 a_2 = 2\pi\ell_B^2$. Define magnetic translations
$$(T_1 f)(x, y) = e^{i \operatorname{sgn}(B)\frac{2\pi}{a_2} y} f(x + a_1, y), \qquad (T_2 f)(x, y) = f(x, y + a_2).$$
Using $e^{i\operatorname{sgn}(B)\frac{2\pi}{a_2}y} \hat{p}_y e^{-i\operatorname{sgn}(B)\frac{2\pi}{a_2}y} = \hat{p}_y - e B a_1$ (since $2\pi\hbar/a_2 = e B_0 a_1$), we verify $[T_1, \hat{H}_{\mathrm{LL}}^{(\nu)}] = [T_2, \hat{H}_{\mathrm{LL}}^{(\nu)}] = 0$ and $T_1 T_2 = e^{2\pi i \operatorname{sgn}(B)} T_2 T_1 = T_2 T_1$. Thus the spectrum forms smooth, flat, periodic magnetic Bloch bands $E_m(\mathbf{k}) = (m + \frac{1}{2} - |\nu|)\hbar\omega_{c0}$ ($m \in \mathbb{Z}_{\ge 0}$) over the magnetic Brillouin zone $[0, 2\pi/a_1) \times [0, 2\pi/a_2)$ of area $2\pi/\ell_B^2$, with direct gap $\hbar\omega_{c0} \ge g_0$ at $\mu = 0$.

Explicit orthonormal magnetic Bloch eigenstates are
$$\psi_{m,\mathbf{k}}(x, y) = \frac{1}{\sqrt{a_2}} \sum_{s \in \mathbb{Z}} e^{i k_x s \operatorname{sgn}(B) a_1} e^{i (k_y - s \operatorname{sgn}(B)\frac{2\pi}{a_2}) y} \phi_m\!\left(x + \frac{\hbar k_y}{e B} - s\operatorname{sgn}(B) a_1\right),$$
where $\phi_m$ is the real normalized $m$-th eigenfunction of $\frac{p^2}{2m^*} + \frac{1}{2}m^*\omega_{c0}^2 u^2$. (Check: $T_2\psi_{m,\mathbf{k}} = e^{ik_y a_2}\psi_{m,\mathbf{k}}$; for $T_1$, reindexing $s' = s - \operatorname{sgn}(B)$ yields $e^{i k_x a_1}\psi_{m,\mathbf{k}}$.) Writing $u_{m,\mathbf{k}} = e^{-i\mathbf{k}\cdot\mathbf{r}}\psi_{m,\mathbf{k}}$, the $y$-integral over $[0, a_2)$ enforces orthogonality across distinct $s$, yielding
$$\mathcal{A}_x(\mathbf{k}) = i\langle u_{m,\mathbf{k}} | \partial_{k_x} u_{m,\mathbf{k}} \rangle_{\mathrm{cell}} = \int_{-\infty}^\infty \left(u - \frac{\hbar k_y}{e B}\right)|\phi_m(u)|^2\, du = -\frac{\hbar k_y}{e B},$$
$$\mathcal{A}_y(\mathbf{k}) = i\langle u_{m,\mathbf{k}} | \partial_{k_y} u_{m,\mathbf{k}} \rangle_{\mathrm{cell}} = i\frac{\hbar}{eB}\int_{-\infty}^\infty \phi_m(u)\phi_m'(u)\, du = 0.$$
Hence $\Omega_m(\mathbf{k}) = \partial_{k_x}\mathcal{A}_y - \partial_{k_y}\mathcal{A}_x = \frac{\hbar}{e B} = \operatorname{sgn}(B)\ell_B^2$, and
$$C_m = \frac{1}{2\pi}\int_{\mathrm{MBZ}} \Omega_m(\mathbf{k})\, d^2k = \frac{1}{2\pi} \cdot \operatorname{sgn}(B)\ell_B^2 \cdot \frac{2\pi}{\ell_B^2} = \operatorname{sgn}(B).$$
Filling the lowest $|\nu|$ Landau levels gives total Chern number $\sum_{m=0}^{|\nu|-1} \operatorname{sgn}(\nu) = \nu$. By additivity under direct sums, $C(H_\nu) = C_0 + \nu$ spans all of $\mathbb{Z}$, and the gap is $\min(g(H_0), \hbar\omega_{c0}) \ge g_0$.

**Step 2 (Exact linearity via Kohn's theorem).**
Under any spatially uniform classical electric field $\mathbf{E}(t) = -\dot{\mathbf{A}}(t)$, the minimally coupled kinetic momentum $\hat{\bm{\pi}}(t) = \hat{\mathbf{p}} + e\mathbf{A}_B(\hat{\mathbf{r}}) + e\mathbf{A}(t)$ commutes with $T_1, T_2$ (preserving magnetic crystal momentum $\mathbf{k}$) and obeys $[\hat{\pi}_x, \hat{\pi}_y] = -i\hbar e B$. (If translation-invariant two-body interactions $\sum_{i<j} V_{\mathrm{ee}}(\hat{\mathbf{r}}_i - \hat{\mathbf{r}}_j)$ are included, they commute with the total kinetic momentum $\sum_i \hat{\bm{\pi}}_i$.) The kinetic velocity $\hat{\mathbf{v}} = \hat{\bm{\pi}}/m^*$ satisfies the exact Heisenberg equations
$$\frac{d\hat{v}_x}{dt} = -\frac{e}{m^*} E_x(t) - \omega_c \hat{v}_y, \qquad \frac{d\hat{v}_y}{dt} = -\frac{e}{m^*} E_y(t) + \omega_c \hat{v}_x, \qquad \omega_c = \frac{e B}{m^*}.$$
For carrier density $n_\nu = |\nu|/(2\pi\ell_B^2) = |\nu| e B_0 / (2\pi\hbar)$, the current density $\mathbf{J}_{\mathrm{LL},\nu}(t) = -e n_\nu \langle\hat{\mathbf{v}}(t)\rangle$ satisfies
$$\frac{d\mathbf{J}_{\mathrm{LL},\nu}}{dt} = \frac{n_\nu e^2}{m^*}\mathbf{E}(t) + \bm{\Omega}_c \mathbf{J}_{\mathrm{LL},\nu}(t), \qquad \bm{\Omega}_c = \begin{pmatrix} 0 & -\omega_c \\ \omega_c & 0 \end{pmatrix}. \tag{1}$$
For $\nu = 0$, $\mathbf{J}_{\mathrm{LL},0}(t) \equiv \mathbf{0}$ satisfies (1) identically. Starting from equilibrium ($\mathbf{J}_{\mathrm{LL},\nu}(-\infty) = \mathbf{0}$, zero equilibrium current in a filled band), the unique causal solution is strictly linear in $\mathbf{E}(t)$:
$$\mathbf{J}_{\mathrm{LL},\nu}(t) = \int_{-\infty}^t \frac{n_\nu e^2}{m^*} e^{\bm{\Omega}_c(t-s)} \mathbf{E}(s)\, ds,$$
with Fourier-domain conductivity ($\mathbf{E}(t) = \int \mathbf{E}(\Omega) e^{-i\Omega t} d\Omega/(2\pi)$)
$$\sigma_{xx}(\Omega) = \sigma_{yy}(\Omega) = \frac{|\nu| e^2}{h} \frac{-i\omega_{c0}(\Omega + i0^+)}{\omega_{c0}^2 - (\Omega + i0^+)^2}, \qquad \sigma_{xy}(\Omega) = -\sigma_{yx}(\Omega) = -\frac{\nu e^2}{h} \frac{\omega_{c0}^2}{\omega_{c0}^2 - (\Omega + i0^+)^2}. \tag{2}$$
(Check: $\frac{n_\nu e^2}{m^*\omega_c} = \frac{\nu e^2}{2\pi\hbar} = \nu e^2/h$; at $\Omega = 0$, $\sigma_{yx}(0) = +\nu e^2/h$; and $\operatorname{Re}\sigma_{xx}(\Omega) = \frac{|\nu|e^2}{h}\frac{\pi\omega_{c0}}{2}[\delta(\Omega - \omega_{c0}) + \delta(\Omega + \omega_{c0})] \ge 0$.)

**Step 3 (Exact non-identifiability).**
For any driving field $\mathbf{E}(t)$ whose Fourier transform $\mathbf{E}(\Omega)$ vanishes outside $S \cup (-S)$ (in particular, any monochromatic drive $S = \{\omega\}$ of arbitrary amplitude, ellipticity, orientation, and phase; any bichromatic/two-color drive $S = \{\omega_1, \omega_2\}$ with arbitrary helicities, intensities, ellipticities, and delay; or any band-limited multi-pulse sequence with $\operatorname{supp}\hat{\mathbf{E}} \subset (-1.5\omega, 1.5\omega)$), Eq. (2) gives $\mathbf{J}_{\mathrm{LL},\nu}(\Omega) = \mathbf{0}$ for all $\Omega \notin S \cup (-S)$. Since the two sectors of $H_\nu = H_0 \oplus H_{\mathrm{LL}}^{(\nu)}$ are decoupled, $\mathbf{J}[H_\nu](\Omega) = \mathbf{J}[H_0](\Omega)$ identically for every $\Omega \notin S \cup (-S)$ (including every harmonic $n \ge 2$ of a monochromatic drive, or every $n \ge 3$ of an $\omega + 2\omega$ drive), while $C(H_\nu) = C_0 + \nu$ takes every integer value in $\mathbb{Z}$. Moreover, deforming $H_0(\mathbf{k})$ without closing its gap preserves this exact equality identically. $\square$

*(Remark on finite-duration pulses.)* For a smooth $C^\infty$ or multi-cycle $\sin^2$-envelope pulse of duration $T = 2\pi n_{\mathrm{cyc}}/\omega$, $\mathbf{J}_{\mathrm{LL},\nu}(n\omega)$ is strictly linear in $\mathbf{E}$ and suppressed by the envelope's spectral tail at $n\omega$ (numerically $1.49 \times 10^{-6}$ at $n=3$ and $3.46 \times 10^{-9}$ at $n=5$ for a 10-cycle $\sin^2$ pulse at $\omega = 0.37\omega_c$, $E_0 = 1.0$, $\nu = 2$; Table 1).

### Proof of Corollary 1 (Periodic scalar potential perturbation)

Add any smooth magnetic-unit-cell-periodic potential $\lambda V(\mathbf{r})$ to $H_{\mathrm{LL}}^{(\nu)}$ ($\nu \ne 0$). Because $\|\lambda V\|_{\mathrm{op}} \le |\lambda|\|V\|_\infty$, Weyl's inequality guarantees a spectral gap $\ge \hbar\omega_{c0} - 2|\lambda|\|V\|_\infty > 0$ for all $|\lambda|\|V\|_\infty < \hbar\omega_{c0}/2$, so $C$ stays strictly equal to $\nu$ along the entire deformation from $\lambda = 0$. The exact Heisenberg equation becomes
$$\frac{d\langle\hat{\mathbf{v}}\rangle}{dt} = -\frac{e}{m^*}\mathbf{E}(t) - \frac{e}{m^*}\langle\hat{\mathbf{v}}\rangle \times \mathbf{B} - \frac{\lambda}{m^*}\langle\nabla V(\hat{\mathbf{r}})\rangle.$$
Letting $\delta\mathbf{v}(t) = \langle\hat{\mathbf{v}}(t)\rangle - \mathbf{v}_{\mathrm{cl}}(t)$, we have $\frac{d}{dt}\delta\mathbf{v} = \bm{\Omega}_c\delta\mathbf{v} - \frac{\lambda}{m^*}\langle\nabla V(\hat{\mathbf{r}}(t))\rangle$. In equilibrium ($t = 0$, $\mathbf{E} = \mathbf{0}$), stationarity gives $\bm{\Omega}_c\delta\mathbf{v}(0) = \frac{\lambda}{m^*}\langle\nabla V(\hat{\mathbf{r}}(0))\rangle$, so $\|\delta\mathbf{v}(0)\| \le \frac{|\lambda|\|\nabla V\|_\infty}{m^*\omega_{c0}}$. Because $e^{\bm{\Omega}_c(t-s)}$ is an orthogonal rotation ($\|e^{\bm{\Omega}_c(t-s)}\| = 1$) and $\|\nabla V(\hat{\mathbf{r}})\|_{\mathrm{op}} \le \|\nabla V\|_\infty$ for every state and every field strength $\mathbf{E}(t)$, Duhamel's formula gives
$$\|\delta\mathbf{J}_{\nu,\lambda}(t)\| = e n_\nu \|\delta\mathbf{v}(t)\| \le \frac{|\nu| e |\lambda|\|\nabla V\|_\infty}{2\pi \ell_B^2 m^*}\left(\frac{1}{\omega_{c0}} + t\right) \qquad \forall\, t \ge 0. \tag{3}$$
Thus for any fixed finite pulse set $[0, T]$, any finite maximum charge $\nu_{\max}$, and any noise/precision tolerance $\epsilon > 0$, choosing $\lambda \ne 0$ small enough makes $\|\mathbf{J}_{\nu,\lambda}(n\omega) - \mathbf{J}_{\mathrm{LL},\nu}(n\omega)\| < \epsilon$ simultaneously for all $|\nu| \le \nu_{\max}$ and all $n \ge 2$ (while generic inversion-breaking $V$ turns on nonzero $n = 2, 3, 4, \dots$ harmonics). $\square$

---

## 3. Theorem 2: lattice limit (Harper–Hofstadter sequence)

Fix $m^* > 0$, $\omega_{c0} = e B_0 / m^* > 0$, $\ell_B = \sqrt{\hbar/(e B_0)}$, and $\nu_{\max} \in \mathbb{Z}_{\ge 1}$. For each integer $q \ge 4$ and sign $s = \operatorname{sgn}(B) \in \{\pm 1\}$, define the square-lattice Harper–Hofstadter Hamiltonian with lattice spacing $a_q = \ell_B\sqrt{2\pi/q}$, nearest-neighbor hopping $t_q = \frac{\hbar^2}{2m^* a_q^2} = \frac{q\hbar\omega_{c0}}{4\pi}$, and flux $\phi_q = s\frac{2\pi}{q}$ per plaquette. On a magnetic unit cell $q a_q \times a_q$ (area $q a_q^2 = 2\pi\ell_B^2$, independent of $q$), the $q$-band Bloch Hamiltonian with uniform Peierls coupling $\hat{\bm{\pi}}(t) = \hat{\mathbf{p}} + e\mathbf{A}_B + e\mathbf{A}(t)$ is
$$\hat{H}^{(q)}(t) = -t_q\big(\hat{T}_x + \hat{T}_x^\dagger + \hat{T}_y + \hat{T}_y^\dagger - 4I\big) = \hat{A} + \hat{B},$$
where $\hat{T}_x = e^{i a_q \hat{\pi}_x/\hbar}$, $\hat{T}_y = e^{i a_q \hat{\pi}_y/\hbar}$ satisfy $\hat{T}_x\hat{T}_y = e^{i\phi_q}\hat{T}_y\hat{T}_x$, $\hat{C}_\mu = \frac{1}{2}(\hat{T}_\mu + \hat{T}_\mu^\dagger)$, $\hat{A} = 2t_q(I - \hat{C}_x) = t_q\hat{D}_x^\dagger\hat{D}_x \ge 0$, $\hat{B} = 2t_q(I - \hat{C}_y) = t_q\hat{D}_y^\dagger\hat{D}_y \ge 0$ ($\hat{D}_\mu = \hat{T}_\mu - I$), and the exact Peierls velocity is $\hat{v}_\mu^{(q)} = -\frac{i t_q a_q}{\hbar}(\hat{T}_\mu - \hat{T}_\mu^\dagger) = \frac{2t_q a_q}{\hbar}\sin(a_q\hat{\pi}_\mu/\hbar)$.

In the Landau gauge ($\hat{T}_x|m\rangle = e^{ik_x a_q}|m+1\bmod q\rangle$, $\hat{T}_y|m\rangle = e^{i(k_y a_q - m\phi_q)}|m\rangle$), $H^{(q)}(\mathbf{k} + \mathbf{b}_x) = D H^{(q)}(\mathbf{k}) D^\dagger$ with $D_m = e^{2\pi i m/q}$. For all $q \ge q_0(\nu_{\max})$ (verified numerically below for $q \ge 8$, $\nu_{\max} = 3$), the lowest $\nu_{\max}$ bands are isolated by direct gaps $g_q \ge \frac{1}{2}\hbar\omega_{c0}$ (approaching $\hbar\omega_{c0}$ as $q \to \infty$) and each carries Chern number $s = \operatorname{sgn}(B)$, so filling $|\nu|$ bands yields exact Chern number $C = \nu = s|\nu|$ and exact carrier density $n_\nu = |\nu|/(2\pi\ell_B^2)$ independent of $q$.

### Proof of the $O(1/q)$ convergence bound

Write $\omega_c = s\omega_{c0}$, and denote by $\langle\cdot\rangle = \frac{1}{|\nu|}\sum_{j=0}^{|\nu|-1} \langle\psi_{j,\mathbf{k}}(t)|\cdot|\psi_{j,\mathbf{k}}(t)\rangle_{\mathbf{k}}$ the normalized occupied-state expectation value (for $\nu = 0$, take $\mathbf{J}_0^{(q)} \equiv \mathbf{0}$).

**Step 1 (Exact discrete Heisenberg equation).**
From $\hat{T}_x\hat{T}_y - \hat{T}_y\hat{T}_x = (e^{i\phi_q} - 1)\hat{T}_y\hat{T}_x$ and $\frac{1}{2}(e^{i\phi_q}+1)\hat{T}_y\hat{T}_x = \cos(\phi_q/2)e^{i\phi_q/2}\hat{T}_y\hat{T}_x$,
$$\frac{1}{i\hbar}[\hat{T}_x, \hat{H}^{(q)}] = -\frac{t_q}{\hbar}\tan(\phi_q/2)\big(\{\hat{T}_x, \hat{T}_y\} - \{\hat{T}_x, \hat{T}_y^\dagger\}\big).$$
Together with $\left.\partial_t \hat{T}_\mu\right|_{\mathrm{exp}} = -\frac{i a_q e}{\hbar} E_\mu(t) \hat{T}_\mu$ and $\frac{2 t_q a_q^2}{\hbar^2} = \frac{1}{m^*}$, subtracting the adjoint and multiplying by $-\frac{i t_q a_q}{\hbar}$ yields the exact identity (numerical check: $1.10 \times 10^{-14}$ across $q = 6, 10, 16, 24$, $s = \pm 1$):
$$\frac{d\hat{v}_x^{(q)}}{dt} = -\frac{e}{m^*} E_x(t)\hat{C}_x - \omega_c \tau_q \cdot \frac{1}{2}\{\hat{C}_x, \hat{v}_y^{(q)}\}, \qquad \frac{d\hat{v}_y^{(q)}}{dt} = -\frac{e}{m^*} E_y(t)\hat{C}_y + \omega_c \tau_q \cdot \frac{1}{2}\{\hat{C}_y, \hat{v}_x^{(q)}\}, \tag{4}$$
where $\tau_q = \frac{\tan(\phi_q/2)}{\phi_q/2} = \frac{\tan(\pi/q)}{\pi/q}$ satisfies $0 \le \tau_q - 1 \le \frac{2\pi^2}{3q^2}$ for all $q \ge 4$.

**Step 2 (Uniform-in-$q$ energy and velocity-moment bounds).**
First, $\sin^2\theta \le 4\sin^2(\theta/2) = 2(1 - \cos\theta)$ gives $(\hat{v}_x^{(q)})^2 \le \frac{2}{m^*}\hat{A}$ and $(\hat{v}_y^{(q)})^2 \le \frac{2}{m^*}\hat{B}$, so $(\hat{v}_x^{(q)})^2 + (\hat{v}_y^{(q)})^2 \le \frac{2}{m^*}\hat{H}^{(q)}$. Since $\partial_t\hat{H}^{(q)}(t) = -e\mathbf{E}(t)\cdot\hat{\mathbf{v}}^{(q)}(t)$, setting $h(t) = \langle\hat{H}^{(q)}(t)\rangle \ge 0$ and $s_2(t) = \langle(\hat{H}^{(q)}(t))^2\rangle \ge 0$, Cauchy–Schwarz yields
$$h'(t) \le e\|\mathbf{E}(t)\|\sqrt{\frac{2}{m^*}h(t)}, \qquad s_2'(t) \le 2 e\|\mathbf{E}(t)\|\sqrt{s_2(t)}\sqrt{\frac{2}{m^*}h(t)}.$$
Integrating (via $\sqrt{h + \delta}$ and letting $\delta \to 0^+$) gives
$$\sqrt{h(t)} \le \sqrt{h(0)} + \frac{e}{\sqrt{2m^*}} I_E(t), \qquad \sqrt{s_2(t)} \le \sqrt{s_2(0)} + e\sqrt{\frac{2}{m^*}}\int_0^t \|\mathbf{E}(u)\|\sqrt{h(u)}\,du, \tag{5}$$
where $I_E(t) = \int_0^t \|\mathbf{E}(u)\|\,du$.

To bound $h(0)$ and $s_2(0)$ uniformly in $q$, sample the first $|\nu|$ orthonormal continuous harmonic-oscillator eigenfunctions $\phi_0, \dots, \phi_{|\nu|-1}$ on the lattice period $L_q = q a_q = \ell_B\sqrt{2\pi q}$ as $\tilde{\phi}_j(m) = \sqrt{a_q}\sum_{r\in\mathbb{Z}} e^{-ik_x r L_q}\phi_j(x_m + r L_q)$ with $x_m = m a_q - k_y \ell_B^2$. By Poisson summation and Schwartz decay of $\phi_j$, their Gram matrix is $I + O(e^{-c_\nu q})$. Using $4\sin^2(\theta/2) \le \theta^2$ in both position (for $\hat{B}$) and momentum (for $\hat{A}$) together with $t_q a_q^2 = \hbar^2/(2m^*)$, every unit vector $v$ in their span satisfies $\langle v|\hat{H}^{(q)}(0)|v\rangle \le (|\nu| - \frac{1}{2})\hbar\omega_{c0} + C_\nu e^{-c_\nu q}$. By Courant–Fischer min-max, $0 \le E_{|\nu|-1}^{(q)}(\mathbf{k}) \le |\nu|\hbar\omega_{c0}$ for all sufficiently large $q$, so $h(0) \le |\nu|\hbar\omega_{c0}$ and $s_2(0) \le (|\nu|\hbar\omega_{c0})^2$ uniformly in $q$. Hence (5) provides $q$-independent bounds $h(t) \le H_*(t)$ and $s_2(t) \le S_*(t)$ on $[0, T]$.

**Step 3 (Non-commuting operator bound on $\langle\hat{A}^2\rangle + \langle\hat{B}^2\rangle$).**
Expanding $(\hat{H}^{(q)})^2 = \hat{A}^2 + \hat{B}^2 + \hat{A}\hat{B} + \hat{B}\hat{A}$ and using
$$\hat{D}_x^\dagger \hat{D}_x \hat{D}_y^\dagger \hat{D}_y = (\hat{D}_y\hat{D}_x)^\dagger(\hat{D}_y\hat{D}_x) + (\hat{D}_y\hat{D}_x)^\dagger[\hat{D}_x, \hat{D}_y] + \hat{D}_x^\dagger[\hat{D}_x, \hat{D}_y^\dagger]\hat{D}_y,$$
we note $\|[\hat{D}_x, \hat{D}_y]\|_{\mathrm{op}} = \|[\hat{D}_x, \hat{D}_y^\dagger]\|_{\mathrm{op}} = |e^{i\phi_q} - 1| \le |\phi_q| = 2\pi/q$ and $t_q|\phi_q| = \hbar\omega_{c0}/2$. For any unit vector $|\psi\rangle$, Cauchy–Schwarz and AM–GM ($2ab \le 2a^2 + \frac{1}{2}b^2$ on the second term and $2ab \le a^2 + b^2$ on the third) give
$$\langle\hat{A}\hat{B} + \hat{B}\hat{A}\rangle \ge 2t_q^2\|\hat{D}_y\hat{D}_x\psi\|^2 - \left(2t_q^2\|\hat{D}_y\hat{D}_x\psi\|^2 + \frac{1}{2}t_q^2\phi_q^2\right) - t_q|\phi_q|\big(t_q\|\hat{D}_x\psi\|^2 + t_q\|\hat{D}_y\psi\|^2\big) = -\frac{\hbar\omega_{c0}}{2}\langle\hat{H}^{(q)}\rangle - \frac{(\hbar\omega_{c0})^2}{8}.$$
Hence (by convexity, also for the occupied density matrix)
$$\langle\hat{A}^2\rangle + \langle\hat{B}^2\rangle \le \langle(\hat{H}^{(q)})^2\rangle + \frac{\hbar\omega_{c0}}{2}\langle\hat{H}^{(q)}\rangle + \frac{(\hbar\omega_{c0})^2}{8} \le M_*(t)^2 = O(1). \tag{6}$$
Since $I - \hat{C}_x = \hat{A}/(2t_q)$ and $I - \hat{C}_y = \hat{B}/(2t_q)$ with $2t_q = q\hbar\omega_{c0}/(2\pi)$, this yields $\|(I - \hat{C}_\mu)\psi\| \le \frac{2\pi M_*(t)}{q\hbar\omega_{c0}} = O(1/q)$.

**Step 4 (Duhamel bound on current error).**
Rewriting (4) as $\frac{d}{dt}\langle\hat{\mathbf{v}}^{(q)}\rangle = -\frac{e}{m^*}\mathbf{E}(t) + \bm{\Omega}_c\langle\hat{\mathbf{v}}^{(q)}\rangle + \mathbf{r}^{(q)}(t)$, the remainder satisfies
$$|r_x^{(q)}(t)| \le \frac{e|E_x(t)|}{2 m^* t_q}h(t) + \omega_{c0}(\tau_q - 1)\sqrt{\frac{2h(t)}{m^*}} + \frac{\omega_{c0}\tau_q}{2t_q}\sqrt{\langle\hat{A}^2\rangle}\sqrt{\frac{2h(t)}{m^*}} \le \frac{K(\mathbf{E}, t, \nu, \omega_{c0})}{q},$$
and analogously for $|r_y^{(q)}(t)|$ (since $\langle I - \hat{C}_x\rangle \le h(t)/(2t_q)$ and $\frac{1}{2}|\langle\{I-\hat{C}_x, \hat{v}_y^{(q)}\}\rangle| \le \sqrt{\langle(I-\hat{C}_x)^2\rangle}\sqrt{\langle(\hat{v}_y^{(q)})^2\rangle}$ by Cauchy–Schwarz applied to the occupied-state trace). At $t = 0$, the filled bands obey $\langle\hat{\mathbf{v}}^{(q)}(0)\rangle = \frac{1}{|\nu|}\sum_{j=0}^{|\nu|-1}\langle\nabla_{\mathbf{k}} E_j^{(q)}(\mathbf{k})/\hbar\rangle_{\mathbf{k}} = \mathbf{0}$ by periodicity. Since $\|e^{\bm{\Omega}_c(t-s)}\| = 1$,
$$\|\mathbf{J}_\nu^{(q)}(t) - \mathbf{J}_{\mathrm{LL},\nu}(t)\| = e n_\nu \left\|\int_0^t e^{\bm{\Omega}_c(t-s)}\mathbf{r}^{(q)}(s)\,ds\right\| \le \frac{e n_\nu}{q}\int_0^t \sqrt{2} K(\mathbf{E}, s, \nu, \omega_{c0})\,ds = O\!\left(\frac{1}{q}\right). \tag{7}$$
Consequently, for any fixed Fourier window on $[0, T]$, $\|\mathbf{J}_\nu^{(q)}(n\omega) - \mathbf{J}_{\mathrm{LL},\nu}(n\omega)\| = O(1/q) \to 0$ uniformly over all $|\nu| \le \nu_{\max}$. Stacking $H_0 \oplus H_\nu^{(q)}$ yields rich nonzero $n \ge 2$ spectra whose differences across $C = C_0 + \nu$ vanish as $O(1/q)$. $\square$

---

## 4. Numerical checks of Theorems 1 and 2

Units: $\hbar = e = m^* = \omega_{c0} = \ell_B = 1$. Code and data: `hhg_solver.py`, `verify_theorem1_2.py` (`theorem1_2_data.json`), and `verify_theorem1_2_supp.py` (`theorem1_2_supp.json`).

### 4.1 Exact operator and Kohn ODE checks
- **Discrete Heisenberg identity (4):** Across $q \in \{6, 10, 16, 24\}$ and $s = \pm 1$, max error is $1.10 \times 10^{-14}$; $\min\lambda(2H - v_x^2 - v_y^2) \ge 0.0834 > 0$; $\min\lambda(H^2 + H + \frac{1}{4}I - A^2 - B^2) \ge 0.5828 > 0$ (stronger than the expectation-value bound (6)).
- **Kohn ODE vs. analytic Eq. (2):** Exact linearity in $E_0$ and $\nu$ has error $0.0$; damped steady-state check ($\omega = 0.5, \gamma = 0.05, T = 600$) agrees with Eq. (2) to $1.68 \times 10^{-11}$; static limit $\sigma_{yx}(0) = 0.318310 = 2/(2\pi)$ (exact). For a 10-cycle $\sin^2$ pulse ($\omega = 0.37, E_0 = 1.0, \varepsilon = 0.5, \nu = 2$), the Hann-windowed spectrum has $|J_1| = 1.83 \times 10^{-1}$, $|J_2| = 1.73 \times 10^{-7}$, $|J_3| = 1.49 \times 10^{-6}$, $|J_4| = 1.89 \times 10^{-8}$, $|J_5| = 3.46 \times 10^{-9}$, $|J_7| = 5.10 \times 10^{-10}$.

### 4.2 Harper–Hofstadter convergence to Kohn limit ($q \to \infty$)

**Strong-field pulse** ($\omega = 0.37, E_0 = 1.0, \varepsilon = 0.5, n_{\mathrm{cyc}} = 10$, peak $A_0 = E_0/\omega = 2.70$, $N_k = 6, N_t = 600$; Kohn $|J_1| = 0.183$ for $|\nu|=2$):

| $q$ | $\nu$ | $C_{\mathrm{FHS}}$ | Gap $g_q$ | $\max_t\|\mathbf{J}^{(q)} - \mathbf{J}_{\mathrm{LL}}\|$ | $H_1$ | $H_3$ | $H_5$ | $H_7$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | $+2$ | $+2.0000$ | 0.584 | $3.94 \times 10^{-1}$ | 0.0173 | $5.64 \times 10^{-3}$ | $7.06 \times 10^{-4}$ | $1.14 \times 10^{-4}$ |
| 16 | $+1$ | $+1.0000$ | 0.905 | $1.07 \times 10^{-1}$ | 0.0749 | $5.69 \times 10^{-3}$ | $9.54 \times 10^{-4}$ | $2.01 \times 10^{-4}$ |
| 16 | $+2$ | $+2.0000$ | 0.813 | $3.17 \times 10^{-1}$ | 0.0981 | $1.15 \times 10^{-2}$ | $1.76 \times 10^{-3}$ | $3.28 \times 10^{-4}$ |
| 16 | $+3$ | $+3.0000$ | 0.724 | $5.49 \times 10^{-1}$ | 0.1011 | $1.67 \times 10^{-2}$ | $2.44 \times 10^{-3}$ | $3.14 \times 10^{-4}$ |
| 16 | $-2$ | $-2.0000$ | 0.813 | $7.69 \times 10^{-2}$ | 0.1005 | $7.95 \times 10^{-3}$ | $6.87 \times 10^{-4}$ | $1.19 \times 10^{-4}$ |
| 24 | $+2$ | $+2.0000$ | 0.873 | $8.67 \times 10^{-2}$ | 0.1960 | $8.86 \times 10^{-3}$ | $5.33 \times 10^{-4}$ | $1.81 \times 10^{-4}$ |
| 24 | $-2$ | $-2.0000$ | 0.873 | $3.29 \times 10^{-2}$ | 0.1034 | $3.74 \times 10^{-3}$ | $6.08 \times 10^{-5}$ | $1.34 \times 10^{-6}$ |
| 32 | $+1$ | $+1.0000$ | 0.952 | $1.60 \times 10^{-2}$ | 0.0955 | $2.18 \times 10^{-3}$ | $5.11 \times 10^{-5}$ | $2.71 \times 10^{-6}$ |
| 32 | $+2$ | $+2.0000$ | 0.904 | $5.33 \times 10^{-2}$ | 0.1997 | $4.87 \times 10^{-3}$ | $1.90 \times 10^{-4}$ | $1.57 \times 10^{-5}$ |
| 32 | $+3$ | $+3.0000$ | 0.858 | $1.37 \times 10^{-1}$ | 0.3110 | $1.02 \times 10^{-2}$ | $9.56 \times 10^{-4}$ | $1.77 \times 10^{-4}$ |
| 32 | $-2$ | $-2.0000$ | 0.904 | $2.40 \times 10^{-2}$ | 0.1026 | $2.58 \times 10^{-3}$ | $4.23 \times 10^{-5}$ | $8.93 \times 10^{-7}$ |

(Note: at $q = 6, \nu = +3$, half-filling hits a Dirac node $g_6 = 0$, which is why $q \ge q_0(\nu_{\max})$ is required; for all $q \ge 8$ and $|\nu| \le 3$, the gap stays $\ge 0.460$ and rises monotonically toward $1$.) Time-step and $k$-grid convergence at $q = 16, \nu = 2$: $(N_k, N_t) = (6, 600)$ vs. $(10, 600)$ gives $H_1 = 0.0981$ vs. $0.0984$, $H_3 = 1.15 \times 10^{-2}$ vs. $1.09 \times 10^{-2}$, $H_5 = 1.76 \times 10^{-3}$ vs. $1.54 \times 10^{-3}$; $(6, 600)$ vs. $(6, 1200)$ gives $H_1 = 0.0981$ vs. $0.0980$, $H_3 = 1.150 \times 10^{-2}$ vs. $1.152 \times 10^{-2}$, $H_5 = 1.758 \times 10^{-3}$ vs. $1.761 \times 10^{-3}$.

**Asymptotic scaling check** ($\omega = 0.5, E_0 = 0.5, \varepsilon = 0.5, n_{\mathrm{cyc}} = 10, \nu = +2, N_k = 4, N_t = 600$; Kohn $H_1 = 0.1148, H_3 = 1.03 \times 10^{-8}, H_5 = 3.00 \times 10^{-10}$):

| $q$ | $a_q A_0$ | Gap $g_q$ | $\max_t\|\mathbf{J}^{(q)} - \mathbf{J}_{\mathrm{LL}}\|$ | $H_1$ | $H_3$ | $H_5$ |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 0.886 | 0.5842 | $2.64 \times 10^{-1}$ | 0.0217 | $2.12 \times 10^{-3}$ | $5.89 \times 10^{-4}$ |
| 12 | 0.724 | 0.7514 | $1.79 \times 10^{-1}$ | 0.0691 | $2.80 \times 10^{-3}$ | $6.14 \times 10^{-4}$ |
| 16 | 0.627 | 0.8128 | $1.26 \times 10^{-1}$ | 0.1041 | $3.79 \times 10^{-3}$ | $6.27 \times 10^{-4}$ |
| 24 | 0.512 | 0.8734 | $6.38 \times 10^{-2}$ | 0.1407 | $1.80 \times 10^{-3}$ | $9.59 \times 10^{-5}$ |
| 32 | 0.443 | 0.9043 | $3.93 \times 10^{-2}$ | 0.1311 | $7.83 \times 10^{-4}$ | $1.24 \times 10^{-5}$ |
| 48 | 0.362 | 0.9357 | $2.45 \times 10^{-2}$ | 0.1243 | $3.73 \times 10^{-4}$ | $2.30 \times 10^{-6}$ |

Log–log slopes for $q \ge 12$: time error $-1.48$, $H_3$ slope $-1.63$, $H_5$ slope $-4.37$ — all strictly faster than the proved $O(q^{-1})$ upper bound (7). (Note why $H_1$ is suppressed at small $q$: at $q = 8, E_0 = 1.0, \omega = 0.37$, the Peierls angle is $a_q A_0 = 2.39$ rad, causing strong lattice Bloch oscillations before converging to the Kohn value as $q \to \infty$.)

**Two-parameter scan** ($\varepsilon, E_0$) at $\nu = 2, \omega = 0.37$: across $(\varepsilon, E_0) \in \{(0, 1.0), (0, 1.5), (1, 1.0), (1, 1.5), (0.5, 1.5)\}$, $H_3$ at $q = 32$ lies in $[2.40 \times 10^{-3}, 2.24 \times 10^{-2}]$ while $H_1$ lies in $[0.158, 0.219]$ (at $E_0 = 1.5, q = 32$, $a_q A_0 = 1.80$ rad so larger $q$ is needed to enter the asymptotic $q^{-1}$ tail, whereas at $E_0 = 1.0, \varepsilon = 1.0$, time error drops $0.434 \to 0.297 \to 0.051$ across $q = 8, 16, 32$).

### 4.3 Decoupled stack with rich nonzero HHG ($H_0 = \mathcal{H}_2$ slice, $C_0 = -2$)

Stacking $H_0 = \mathcal{H}_2(k_x, k_y; k_z = 0, M_0 = 2.0, t = t_{xy} = 1)$ (`arXiv:2612.36038` Eq. 18; $C_0 = -2, g_0 = 1.299$, base harmonics $H_1 = 0.1004, H_3 = 7.22 \times 10^{-3}, H_5 = 4.16 \times 10^{-3}, H_7 = 2.19 \times 10^{-3}$) with $H_\nu^{(q)}$ ($\nu \in \{-2, 0, +1, +2, +3\}$, total $C \in \{-4, -2, -1, 0, +1\}$) at $q = 32$ gives relative differences $\|\Delta\mathbf{J}(n\omega)\|/\|\mathbf{J}_0(n\omega)\|$:

| $\nu$ | $C_{\mathrm{tot}}$ | $\Delta H_1/H_{0,1}$ | $\Delta H_3/H_{0,3}$ | $\Delta H_5/H_{0,5}$ | $\Delta H_7/H_{0,7}$ |
|---:|---:|---:|---:|---:|---:|
| $-2$ | $-4$ | $1.02$ | $3.57 \times 10^{-1}$ | $1.02 \times 10^{-2}$ | $4.07 \times 10^{-4}$ |
| $0$ | $-2$ | $0$ | $0$ | $0$ | $0$ |
| $+1$ | $-1$ | $9.51 \times 10^{-1}$ | $3.02 \times 10^{-1}$ | $1.23 \times 10^{-2}$ | $1.24 \times 10^{-3}$ |
| $+2$ | $0$ | $1.99$ | $6.75 \times 10^{-1}$ | $4.56 \times 10^{-2}$ | $7.18 \times 10^{-3}$ |
| $+3$ | $+1$ | $3.10$ | $1.42$ | $2.30 \times 10^{-1}$ | $8.08 \times 10^{-2}$ |

At $q = 32$ the lattice stacks are not yet close for the third harmonic, which still differs by $30\%$–$142\%$; $H_5$ and $H_7$ agree for $C \in \{-4, -2, -1, 0\}$ to $\le 4.6\%$ and $\le 0.72\%$. The fundamental differs by $95\%$–$310\%$. That the $n \ge 2$ differences vanish as $q \to \infty$ rests on the proof of Theorem 2, not on this table.

### 4.4 Periodic inversion-breaking scalar potential (Corollary 1)

At $q = 20, \nu = +2$ with $V_m = \lambda[\cos(2\pi m/q) + 0.5\sin(4\pi m/q)]$, subtracting $\mathbf{J}(\lambda = 0)$ isolates the potential-induced anharmonic emission (avoiding spectral leakage from the finite-pulse cyclotron transient at $\omega_c/0.37 = 2.70\omega$): for $\lambda = 0.005, 0.01, 0.02, 0.05, 0.10, 0.20$, the gap stays in $[0.800, 0.848]$, $C_{\mathrm{FHS}} = +2.0000$ at every value, and $\|\mathbf{J}_\lambda(2\omega) - \mathbf{J}_0(2\omega)\|$ grows roughly linearly for small $\lambda$: $4.65 \times 10^{-5}$ ($\Delta H_2/\lambda = 9.29 \times 10^{-3}$), $9.85 \times 10^{-5}$ ($9.85 \times 10^{-3}$), $2.18 \times 10^{-4}$ ($1.09 \times 10^{-2}$), $6.75 \times 10^{-4}$ ($1.35 \times 10^{-2}$), $1.71 \times 10^{-3}$ ($1.71 \times 10^{-2}$), $1.97 \times 10^{-3}$ ($9.84 \times 10^{-3}$). Small-$\lambda$ ($\le 0.05$) log–log slopes are $1.16$ ($\Delta H_2$) and $1.49$ ($\Delta H_3$), consistent with the exact $O(|\lambda|)$ bound (3).

---

## 5. Fixed band number, lattice constant, gap and bandwidth: examples

The Hofstadter sequence in Theorem 2 keeps $g_q \ge g_0 > 0$ fixed but sends $d = q \to \infty$ and $W_q \propto q \to \infty$. Inside the uniformly bounded class $\mathcal{C}(d, g, W)$ (fixed $d$, fixed lattice constant $a = 1$, direct gap $\ge g$, bandwidth $\le W$), we have only the following examples (data in `theorem3_data.json` and `theorem3a_exact.json`).

### 5.1 Example (a): one $C = 0$ and one $C = -2$ model with matching $n=2,3$ harmonics for four drives

Take the broken-inversion $|C| = 2$ target Hamiltonian $H_{\mathrm{tgt}}(\mathbf{k}) = \mathcal{H}_2(k_x, k_y; k_z = 0, M_0 = 2.0, t = t_{xy} = 1) + 0.35\sin(k_x)\sigma_z$ ($C = -2$, direct gap $1.011$, bandwidth $6.119$; breaking inversion makes even harmonics $n = 2$ strongly nonzero alongside $n = 3$). Start from the trivial base Hamiltonian $H_{\mathrm{base}}(\mathbf{k}) = \mathcal{H}_2(k_x, k_y; k_z = 0, M_0 = 4.0, t = t_{xy} = 1) + 0.35\sin(k_x)\sigma_z$ ($C = 0$, direct gap $1.884$, bandwidth $10.119$) and deform it smoothly by adding 72 real Fourier coefficients ($\cos$ and $\sin$ on the 12 low-order modes $1 \le |m_1| + |m_2| \le 3$ for $\sigma_x, \sigma_y, \sigma_z$; stored verbatim in `theorem3a_exact.json`).

Drive both Hamiltonians across the $2 \times 2$ parameter grid $(\varepsilon, E_0) \in \{(0.0, 1.5), (0.0, 2.5), (0.6, 1.5), (0.6, 2.5)\}$ with smooth 4-cycle $\sin^2$ pulses at $\omega = 3.0$ (right inside the interband spectrum $[1.011, 6.119]$, peak $A_0 = E_0/\omega \in \{0.50, 0.83\}$), and record the real and imaginary parts of both $J_x(n\omega)$ and $J_y(n\omega)$ (all yields, polarizations, and phases) for $n = 2, 3$: $4 \times 2 \times 2 \times 2 = 32$ real equations (`run_3a_polish.py`, Numba Rodrigues Bloch-vector solver cross-checked to $4.8 \times 10^{-17}$ against the complex $2 \times 2$ propagator in `hhg_solver.py`).

SVD-damped minimum-norm Gauss–Newton + central-difference Newton (`Nk = 24, Nt = 240`) converges in 8 iterations (`1.32e-4 -> 2.34e-6 -> 2.09e-10 -> 9.94e-17`):
- **Residual on the fitting grid ($N_k = 24, N_t = 240$):** $\|\mathbf{y}_{\mathrm{def}} - \mathbf{y}_{\mathrm{tgt}}\|_2 = 1.98 \times 10^{-16}$ (relative $1.26 \times 10^{-14}$; max entry $8.28 \times 10^{-17}$; initial residual $1.68 \times 10^{-2}$ vs. $\|\mathbf{y}_{\mathrm{tgt}}\|_2 = 1.57 \times 10^{-2}$).
- **Residual of the same parameters on finer grids:** $(N_k, N_t) = (24, 480)$ gives residual $2.77 \times 10^{-5}$; $(36, 240)$ gives $1.06 \times 10^{-5}$; $(36, 480)$ gives $2.41 \times 10^{-5}$ (relative $1.53 \times 10^{-3}$).
- **Topology, gap, and deformation size:** $C_{\mathrm{def}} = 0.0000$ ($-6.2 \times 10^{-17}$), direct gap $2.049$, bandwidth $10.554$, minimum gap along the entire linear path $\alpha\theta^*$ ($\alpha \in [0, 1]$) is $1.884$, $\|\theta^*\|_2 = 0.612$, $\|\theta^*\|_\infty = 0.192$.
- **Jacobian:** The $32 \times 72$ Jacobian at $\theta^*$ has numerical rank $32$ with $\sigma_{\max} = 0.173$ and $\sigma_{\min} = 9.83 \times 10^{-4}$ ($\kappa = 176$). This indicates a 40-parameter family of matching $C=0$ models on this grid and, since the residual shift under grid refinement ($2.4 \times 10^{-5}$) is much smaller than $\sigma_{\min}$, a matching model near $\theta^*$ in the continuum limit. It is not a proof: no bound on the second derivatives is given.
- **The linear response still differs:** At $(\varepsilon = 0, E_0 = 1.5)$, $J_y(1\omega)$ is $-0.0700 + 0.0060i$ for $C = -2$ vs. $+0.0105 - 0.0123i$ for $C = 0$ ($|\Delta J_y(1\omega)| = 0.0825$, $|\Delta J_x(1\omega)| = 0.0918$).

### 5.2 Statement (b): longitudinal currents alone do not determine $|C|$

For any 2D Bloch Hamiltonian satisfying $H^*(k_x, k_y) = H(k_x, -k_y)$ (which holds for both $\mathcal{H}_1$ and $\mathcal{H}_2$ slices of `arXiv:2612.36038`, where $H^*$ is the entrywise complex conjugate of $H$), differentiating with respect to $\mathbf{k}$ gives
$$v_x[H^*](k_x, k_y) = +v_x[H](k_x, -k_y), \qquad v_y[H^*](k_x, k_y) = -v_y[H](k_x, -k_y),$$
while the occupied projector satisfies $P_{H^*}(k_x, k_y) = P_H(k_x, -k_y)$, so $C[H^*] = -C[H]$. Moreover, under **any** real $x$-polarized driving field $\mathbf{A}(t) = (A_x(t), 0)$ (no time-symmetry $A_x(-t) = A_x(t)$ is needed), the time-dependent Hamiltonian satisfies
$$H^*(K_x + A_x(t), K_y) = H(K_x + A_x(t), -K_y)$$
identically at every $t$ and every $\mathbf{K}$. Therefore the forward-propagated state satisfies $\rho_{H^*}(K_x, K_y, t) = \rho_H(K_x, -K_y, t)$ exactly for all $t$. Changing the integration variable $K_y \to -K_y$ gives
$$J_x[H^*; A_x(t)\hat{x}](t) = +J_x[H; A_x(t)\hat{x}](t), \qquad J_y[H^*; A_x(t)\hat{x}](t) = -J_y[H; A_x(t)\hat{x}](t)$$
for all $t$ and every $x$-polarized waveform $A_x(t)$ (arbitrary intensity, frequency, pulse shape, chirp, two-color delay). Consequently, the decoupled stacks $H_+ = H \oplus H$ ($C = 2C_0$) and $H_- = H \oplus H^*$ ($C = 0$) have identical longitudinal currents $J_x(t)$ and identical longitudinal harmonics $J_x(n\omega)$ for all $n \ge 1$ and all $x$-polarized drives, while $J_y[H_-](t) \equiv 0 \ne 2J_y[H](t) = J_y[H_+](t)$.

*(Note: if instead $H$ only satisfies the weaker time-reversal-mirror form $U H^*(k_x, k_y) U^\dagger = H(k_x, -k_y)$ with unitary $U \ne I$, the same exact identity follows by conjugating $\rho$ by $U$.)*

- Numerical check ($N_k = 32, N_t = 400$, $\omega = 0.45, E_0 = 1.0, n_{\mathrm{cyc}} = 8$):
  - $\mathcal{H}_1 \oplus \mathcal{H}_1$ ($C = -2$) vs. $\mathcal{H}_1 \oplus \mathcal{H}_1^*$ ($C = 0$): $\max_t |J_x^+ - J_x^-| = 3.05 \times 10^{-16}$ (all $n = 1, 3, 5, 7, 9$ diffs $\le 5.6 \times 10^{-18}$), while $\max_t |J_y^+ - J_y^-| = 0.308$ ($J_y^- = 0$ to $5.7 \times 10^{-18}$).
  - $\mathcal{H}_2 \oplus \mathcal{H}_2$ ($C = -4$) vs. $\mathcal{H}_2 \oplus \mathcal{H}_2^*$ ($C = 0$): $\max_t |J_x^+ - J_x^-| = 1.67 \times 10^{-16}$ (all $n = 1, 3, 5, 7, 9$ diffs $\le 1.4 \times 10^{-17}$), while $\max_t |J_y^+ - J_y^-| = 0.478$ ($J_y^- = 0$ to $6.9 \times 10^{-18}$).
- $J_y$ distinguishes the pair; the statement concerns longitudinal detection only.

### 5.3 Observation (c): gap-preserving deformations on $|C| = 0, 1, 2, 3$ (`arXiv:2612.36038`)

We test the fixed-$k_z = 0$ 2D slices of $\mathcal{H}_1$ (Eq. 17, $t = 1$), $\mathcal{H}_2$ (Eq. 18, $t = t_{xy} = 1$), and $\mathcal{H}_3$ (Eq. 19, $t_0 = 1, t_1 = 0.25, t_2 = 0.5$, primitive triangular BZ spanned by $\mathbf{b}_1 = (2\pi, 2\pi/\sqrt{3})$, $\mathbf{b}_2 = (0, 4\pi/\sqrt{3})$) under smooth 8-cycle pulses ($\omega = 0.35, E_0 = 0.8, N_t = 480$, fine grid $N_k = 64$ for $\mathcal{H}_1, \mathcal{H}_2$ and $N_k = 72$ for $\mathcal{H}_3$; `run_3c_fine.py`, `theorem3c_fine.json`). Here $\widetilde{\mathrm{CD}}_{\mathrm{tot}}^{(n)} = (I_{\mathrm{RCP}}^{(n)} - I_{\mathrm{LCP}}^{(n)})/(I_{\mathrm{RCP}}^{(n)} + I_{\mathrm{LCP}}^{(n)})$ uses the total circular intensity $I_{\mathrm{RCP/LCP}}^{(n)} = |J_+^{(n)}|^2 + |J_-^{(n)}|^2$ (distinct from Eq. 16 of `arXiv:2612.36038`, which restricts to the co-rotating channel).

- **Exact scalar-dispersion invariance:** Adding $h_0(\mathbf{k}) I = 1.5(\cos k_x + 0.5\sin 2k_y + 0.3\cos(k_x+k_y))I$ to $\mathcal{H}_2$ ($C = -2$) changes $\mathbf{J}(t)$ by at most $4.10 \times 10^{-16}$ (`theorem3_data.json`; exact, since $\operatorname{tr}\rho(\mathbf{K}, t) = 1$ is conserved and $\langle\nabla h_0(\mathbf{K}+\mathbf{A}(t))\rangle_{\mathbf{K}} = 0$ by periodicity).

| Model / deformation ($N_k$) | $C_{\mathrm{FHS}}$ | Gap $g$ | $W$ | $\widetilde{\mathrm{CD}}_{\mathrm{tot}}^{(3)}$ | $\widetilde{\mathrm{CD}}_{\mathrm{tot}}^{(5)}$ | $\widetilde{\mathrm{CD}}_{\mathrm{tot}}^{(7)}$ | $I_{\mathrm{LP}}^{(3)}$ | $I_{\mathrm{LP}}^{(5)}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $\mathcal{H}_1$ trivial ($M_0 = 4.0$, 64) | $0$ | 2.000 | 10.00 | $+0.715$ | $-0.415$ | $+0.273$ | $9.53 \times 10^{-7}$ | $1.31 \times 10^{-7}$ |
| $\mathcal{H}_1$ topo ($M_0 = 2.0$, 64) | $-1$ | 2.000 | 6.00 | $-0.223$ | $-0.826$ | $+0.796$ | $1.63 \times 10^{-5}$ | $1.03 \times 10^{-6}$ |
| $\mathcal{H}_2$ trivial ($M_0 = 4.5$, 64) | $0$ | 3.000 | 11.00 | $+0.681$ | $+0.425$ | $+0.638$ | $1.38 \times 10^{-9}$ | $3.84 \times 10^{-10}$ |
| $\mathcal{H}_2$ topo ($\alpha = 0.0$, 64) | $-2$ | 1.299 | 6.00 | $-0.059$ | $-0.982$ | $-0.765$ | $6.12 \times 10^{-5}$ | $4.33 \times 10^{-5}$ |
| $\mathcal{H}_2$ scaled ($\alpha = +0.3$, 64) | $-2$ | 1.540 | 5.81 | $-0.183$ | $-0.864$ | $-0.975$ | $6.60 \times 10^{-6}$ | $2.50 \times 10^{-5}$ |
| $\mathcal{H}_2$ scaled ($\alpha = +0.6$, 64) | $-2$ | 1.697 | 7.16 | $-0.617$ | $-0.632$ | $+0.521$ | $1.52 \times 10^{-5}$ | $2.57 \times 10^{-5}$ |
| $\mathcal{H}_2$ scaled ($\alpha = -0.6$, 64) | $-2$ | 0.566 | 9.60 | $-0.846$ | $-0.912$ | $-0.750$ | $2.06 \times 10^{-4}$ | $3.40 \times 10^{-5}$ |
| $\mathcal{H}_2$ diffeo ($\beta = +0.4$, 64) | $-2$ | 1.301 | 6.00 | $-0.404$ | $-0.982$ | $-0.335$ | $1.01 \times 10^{-4}$ | $2.91 \times 10^{-5}$ |
| $\mathcal{H}_2$ diffeo ($\beta = -0.4$, 64) | $-2$ | 1.294 | 6.00 | $+0.266$ | $-0.653$ | $+0.923$ | $1.74 \times 10^{-5}$ | $5.96 \times 10^{-7}$ |
| $\mathcal{H}_3$ trivial ($M = 2.5$, 72) | $0$ | 1.667 | 8.78 | $+0.999$ | $+0.575$ | $+0.980$ | $3.53 \times 10^{-6}$ | $3.21 \times 10^{-8}$ |
| $\mathcal{H}_3$ topo ($M = 0.0$, 72) | $-3$ | 0.416$^\dagger$ | 3.78 | $-0.637$ | $-0.379$ | $+0.295$ | $2.25 \times 10^{-5}$ | $3.81 \times 10^{-6}$ |

*($^\dagger$Value from the $60 \times 60$ FHS mesh in `run_3c_fine.py`; on a finer $200 \times 200$ mesh the direct gap is $0.383640$, with exact bandwidth $W = 3.777778$.)*

**Higher-$N_k$ convergence check** ($N_k = 96$–$128$; the table above is at $N_k=64$–$72$):
- $\mathcal{H}_1$ trivial ($C = 0$): $\widetilde{\mathrm{CD}}_{\mathrm{tot}}^{(5)} = -0.8033$ ($N_k = 96$), $-0.8000$ ($N_k = 128$); $I_{\mathrm{LP}}^{(5)} = 1.131 \times 10^{-7}$ ($96$), $1.132 \times 10^{-7}$ ($128$). (Even the sign of $\widetilde{\mathrm{CD}}_{\mathrm{tot}}^{(5)}$ in this trivial model is negative, like that of the topological $\mathcal{H}_1$ model, $-0.826$.)
- $\mathcal{H}_2$ topo ($\alpha = 0, C = -2$): $\widetilde{\mathrm{CD}}_{\mathrm{tot}}^{(5)} = -0.9737$, $I_{\mathrm{LP}}^{(5)} = 4.257 \times 10^{-5}$ ($N_k = 96$).
- $\mathcal{H}_2$ diffeo ($\beta = -0.4, C = -2$): $\widetilde{\mathrm{CD}}_{\mathrm{tot}}^{(5)} = -0.6704$, $I_{\mathrm{LP}}^{(5)} = 7.284 \times 10^{-7}$ ($N_k = 96$).
- $\mathcal{H}_3$ topo ($C = -3$): $\widetilde{\mathrm{CD}}_{\mathrm{tot}}^{(5)} = -0.3657$, $I_{\mathrm{LP}}^{(5)} = 3.939 \times 10^{-6}$ ($N_k = 108$).

Across these gap-preserving deformations of $\mathcal{H}_2$ at fixed $C = -2$ (energy scaling $(1 + \alpha\cos k_x)\mathcal{H}_2(\mathbf{k})$ leaves eigenstates and Berry curvature strictly unchanged; diffeomorphism $(k_x + \beta\sin k_x, k_y + \beta\sin k_y)$ redistributes Berry curvature without changing $C$):
- At $N_k = 64$, $I_{\mathrm{LP}}^{(5)}$ varies by $72.6\times$ ($5.96 \times 10^{-7}$ to $4.33 \times 10^{-5}$; $58.4\times$ at $N_k = 96$), falling below both $|C| = 1$ ($1.03 \times 10^{-6}$) and $|C| = 3$ ($3.94 \times 10^{-6}$), while rising $11\times$ above $|C| = 3$.
- $I_{\mathrm{LP}}^{(3)}$ varies by $31.3\times$ ($6.60 \times 10^{-6}$ to $2.06 \times 10^{-4}$), also straddling $|C| = 1$ ($1.63 \times 10^{-5}$) and $|C| = 3$ ($2.25 \times 10^{-5}$).
- $|\widetilde{\mathrm{CD}}_{\mathrm{tot}}^{(5)}|$ varies between $0.632$ and $0.982$, falling below both $|C| = 1$ ($0.826$) and the $N_k = 96$–$128$ trivial $\mathcal{H}_1$ value ($0.800$), while $\widetilde{\mathrm{CD}}_{\mathrm{tot}}^{(3)}$ and $\widetilde{\mathrm{CD}}_{\mathrm{tot}}^{(7)}$ change sign under the same gap-preserving deformations. (Note: `H1_triv` illustrates that $\widetilde{\mathrm{CD}}_{\mathrm{tot}}^{(5)}$ converges slowly in $N_k$ at $\omega = 0.35$ with zero dephasing, shifting from $+0.255$ at $N_k = 36$ to $-0.415$ at $N_k = 64$ and to about $-0.80$ at $N_k = 96$–$128$.)

---

## 6. Relation to earlier work and what remains open

1. **W. Kohn, *Phys. Rev.* 123, 1242 (1961)** ([doi:10.1103/PhysRev.123.1242](https://doi.org/10.1103/PhysRev.123.1242)): the theorem used in Step 2 of Theorem 1.
2. **D. Kaplan, T. Holder and B. Yan, *General nonlinear Hall current in magnetic insulators beyond the quantum anomalous Hall effect*, Nat. Commun. (2023)** ([arXiv:2209.09531](https://arxiv.org/abs/2209.09531)): already states that the second-order Hall response vanishes for Landau levels. Theorem 1 uses the same silence at all orders and for all uniform drives, as an obstruction to reading $C$ from $n \ge 2$ harmonics.
3. **O. Neufeld, N. Tancogne-Dejean, H. Hübener, U. De Giovannini and A. Rubio, *Phys. Rev. X* 13, 031011 (2023)** ([arXiv:2303.17300](https://arxiv.org/abs/2303.17300)): ab initio calculations for BiH and Na$_3$Bi in which proposed harmonic signatures of topology are not universal.
4. **D. Titov, Physics Commons solution to PC-005271** ([proof](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/065f2a5978a3e4f91de2bf95cf13e93d7cbde537/pc-5271/proof.md)): recovers $C$ for bounded-band Bloch Hamiltonians from pump pulses and a weak-probe transverse-current readout in time, a route excluded by the present question.
5. **J. González et al., [arXiv:2612.36038](https://arxiv.org/abs/2612.36038) (2026)**: source of the models $\mathcal{H}_1, \mathcal{H}_2, \mathcal{H}_3$ (Eqs. 17–19).
6. **O. Sufyan and O. Neufeld, [arXiv:2604.21121](https://arxiv.org/abs/2604.21121) (2026)**: double circular dichroism gives the sign of $C$ in Haldane flakes, while its magnitude is not directly connected.

### What remains open
Theorems 1 and 2 answer the question negatively for classes that contain Landau levels and, for noise-tolerant maps, for lattice models with unbounded band number and bandwidth. These classes contain a part that emits no harmonics.

It remains open whether, with the number of orbitals per cell, the lattice constant, the gap and the bandwidth all bounded, all harmonics $n \ge 2$ recorded over a continuous range of drive parameters determine $C$. Example (a) of Sec. 5 gives one numerical example: a $C=0$ and a $|C|=2$ two-band model whose $n=2,3$ harmonics agree for four drives; it does not treat arbitrary finite drive sets.

---

## 7. Reproduction

Run in this folder (needs numpy, scipy, numba):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 verify_theorem1_2.py              # theorem1_2_data.json
python3 verify_theorem1_2_supp.py         # theorem1_2_supp.json
python3 verify_theorem3_deformations.py   # theorem3_data.json
python3 run_3a_polish.py                  # theorem3a_exact.json
python3 run_3c_fine.py                    # theorem3c_fine.json
```
The $N_k = 96$, $108$ and $128$ values in Sec. 5.3 come from additional runs of `hhg_solver.propagate_2band_current` (`omega=0.35, E0=0.8, n_cyc=8, Nt=480`); no separate script or data file for them is included. The label "theorem3" in file names refers to the examples of Sec. 5.
