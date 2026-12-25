# PC-007987: Obstruction to the Opposite-Action $(\mathsf{q}, \mathsf{q}^{-1})$ DSSYK Pair on $\mathrm{KL}(-2,1)$ and Exact Regularized Two-Point Function Comparison

## Summary and Verdict

**Verdict:** `result` (**negative resolution** of the opposite-action $(\mathsf{q}, \mathsf{q}^{-1})$ pairing proposed in Sec. 6.1 of Blommaert, Tietto & Verlinde, arXiv:2606.26241v2, under the Fock-space reorganizations and standard chord/bilocal matter operators; with an explicit exact construction of the regularized two-point function and explicit bulk $\mathrm{KL}(-2,1)$ comparison).

We answer both parts of PC-007987 precisely:

1. **Part (i) — Consistency of the opposite-action pair $g_{+\hbar}\otimes g_{-\hbar}$ ($\mathsf{q}=e^{-\hbar/2}$ and $\mathsf{q}^{-1}=e^{+\hbar/2}$, $\hbar=16\pi G$):**
   - **No-go for finite-$N$ SYK-like realization of $\mathsf{q}^{-1}>1$ (Theorem 1):** For any Hermitian $p$-body operator ensemble $H = \sum_{I\in\mathcal{I}} J_I O_I$ built from unitary basis elements ($O_I^\dagger O_I=\mathbb{1}$, $O_I O_J = \omega_{IJ} O_J O_I$ with $|\omega_{IJ}|=1$) and independent zero-mean couplings $J_I$ with finite variances $\sigma_I^2$, uniformly bounded kurtosis, and the Lindeberg condition $\max_I \sigma_I^2 / \sum_J \sigma_J^2 \to 0$ (including Gaussian Majorana SYK at every finite $N\ge 2p$), the normalized fourth moment satisfies $\mu_4/\mu_2^2 \le 3$ (in the limit, and strictly $\le 3$ for any Gaussian ensemble at finite $N$). By contrast, the $\mathsf{q}^{-1}>1$ chord algebra requires $\mu_4/\mu_2^2 = 2 + \mathsf{q}^{-1} = 2 + e^{+\hbar/2} > 3$ for every $\hbar>0$. (Explicit non-excluded loopholes: globally correlated couplings sharing a heavy-tailed random scale, or non-unitary/unbounded $\mathsf{q}$-oscillator generators.)
   - **Naive Fock-space reorganization R1 fails on the $\mathrm{KL}(-2,1)$ spectrum (Theorem 2):** Applying Eq. (6.3) of arXiv:2606.26241v2, $(z;\mathsf{q}^{-1})_\infty \to (\mathsf{q}z;\mathsf{q})_\infty^{-1}$, directly to Eq. (6.1) yields $\rho_-^{\mathrm{R1}}(\alpha_-) = (\mathsf{q}e^{\pm i\alpha_-};\mathsf{q})_\infty^{-1}$. On the shifted imaginary axis $\alpha_- = \pi + 2i\xi$ ($\xi\in\mathbb{R}$), this coincides *exactly* with the continuous $q^{-1}$-Hermite orthogonality density $w(\xi) = (-\mathsf{q}e^{\pm 2\xi};\mathsf{q})_\infty^{-1}$ of the positive-norm $Q$-oscillator ($Q=\mathsf{q}^{-1}>1$, unbounded spectrum $E_- = 2\sinh\xi/\sqrt{Q-1}\in\mathbb{R}$), whose Hamburger moment problem is **indeterminate** (we verify Carleman violation and exhibit two distinct positive densities matching all moments). On the physical $\mathrm{KL}(-2,1)$ conical-defect domain $\alpha_- = \alpha - i\delta$ with $\alpha\in(0,2\pi)$, $\hbar\log\rho_-^{\mathrm{R1}}(\alpha_-) = \frac{2\pi^2}{3} + \alpha_-^2 - 2\pi\alpha_- + O(\hbar)$ has the *wrong sign* on the linear term relative to $\rho_{(+2,1)}(\alpha_-) \sim e^{(\alpha_-^2+2\pi\alpha_-)/\hbar}$. Consequently, $\hbar\log|\rho_+(\alpha_+)\rho_-^{\mathrm{R1}}(\alpha_-)| \to 0$ identically, completely cancelling the horizon entropy $A(E,J)/(4G) = 4\pi\alpha/\hbar$.
   - **Footnote-16 Fock-space reorganization R2 fails outside $0<|\operatorname{Re}\alpha_-|<\pi$ and lacks a cap/difference-equation realization (Theorem 3):** Applying Eq. (6.3) to the Jacobi-triple-product rewriting Eq. (6.5) for $(a,b,c,d)=(1,0,2,1)$ ($Q = \mathsf{q}^{1/4} = e^{-\hbar/8}$) yields a sum of reciprocals of Jacobi theta functions, $\rho_{(+2,1)}^{\mathrm{R2}}(\alpha_-;\hbar)$. Using the exact Jacobi imaginary transformation, we prove that on $0<|\operatorname{Re}\alpha_-|<\pi$ (for arbitrary spin $\delta = -\operatorname{Im}\alpha_-\in\mathbb{R}$),
     $$\rho_{(+2,1)}^{\mathrm{R2}}(\alpha_-;\hbar) = -\sqrt{2}\,e^{-\frac{\pi^2}{3\hbar}-\frac{11\hbar}{192}}\,\rho_{(+2,1)}(\alpha_-;\hbar)\Bigl(1 + O\bigl(e^{-8\pi(\pi-|\operatorname{Re}\alpha_-|)/\hbar}\bigr)\Bigr).$$
     However, $\rho_{(+2,1)}^{\mathrm{R2}}$ is strictly $2\pi$-periodic and even, so (a) on the entire near-empty-$\mathrm{dS}_3$ region $\pi < \alpha < 2\pi$ ($1/4 < E < 1$ at $J=0$), $\hbar\log|\rho_+(\alpha)\rho_{(+2,1)}^{\mathrm{R2}}(\alpha)| \to 7\pi^2 - 4\pi\alpha$ decreases with horizon area (wrong thermodynamic sign), and at empty $\mathrm{dS}_3$ ($\alpha=2\pi$) it vanishes identically instead of reproducing $e^{8\pi^2/\hbar}$; (b) it has simple poles at $\alpha_- = (2m+1)\pi + \frac{i\hbar}{4}(k+\frac{1}{2})$ ($m,k\in\mathbb{Z}$) with residue magnitude $\sim (Q;Q)_\infty^{-2}$ that accumulate into a natural boundary along $\operatorname{Re}\alpha_- = \pi \pmod{2\pi}$ as $\hbar\to 0^+$; (c) its Fourier coefficients decay exponentially as $|c_n|\sim |\operatorname{Res}_{\pi+i\hbar/8}|e^{-n\hbar/8}$, incompatible with the diverging cap wavefunction $\psi_{\mathrm{cap}}^{(+2,1)}(n) \propto e^{+\hbar n^2/16}$; and (d) the sum does not obey the homogeneous $(+2,1)$ difference equation Eq. (6.7) (individual theta reciprocals obey distinct $Q$-shifts).
   - **Classical $G\Sigma$ saddle obstruction (Theorem 4):** In the opposite-action bilocal theory $I[g_+]-I[g_-]$, imposing the $\mathrm{KL}(-2,1)$ smoothness parameter $b_- = -2\pi - 2\alpha_-$ on the homogeneous saddle $e^{g_-(\tau)/2} = b_-/\sin(\theta_--b_-\tau)$ ($\theta_-=\alpha_-/2\in(0,\pi)$, $\tau\in[-1/4,0]$) forces a zero crossing of the sine at $\tau_* = -\alpha_-/(4(\pi+\alpha_-))\in(-1/4,0)$ for every $E\in(0,1)$, creating a spurious order-$2\Delta_-$ singularity inside the Euclidean thermal circle ($\tau_{12}^*/\beta = \alpha_-/(2(\pi+\alpha_-))\in(0,1/2)$) and forcing $\beta_- = e^{g_-(0)/2} < 0$. Even for the pole-free R1 saddle ($b_-=2\pi-2\alpha_-$), the product correlator lacks the 3D UV $1/\tau_{12}$ singularity, decays with the fake temperature $\frac{1}{2}\sin(\pi\sqrt{E})$ rather than $\sqrt{E}/2$, and disagrees with the $\mathrm{SdS}_3$ scalar propagator for all $E\in(0,1)$ and generic $\Delta$ (matching in the $v\to 1$ limit only at the conformally coupled value $\Delta=1/2$, $m^2=3/4$).

2. **Part (ii) — Exact regularized two-point function vs. independent bulk $\mathrm{KL}(-2,1)$ computation (Theorem 5):**
   - **Independent bulk $\mathrm{KL}(-2,1)$ computation:** Because $d=1$, the metric identification $(x,y)\sim(x+1,y)\sim(x-2,y+1)$ generates the same lattice $\mathbb{Z}^2$ as $\mathrm{KL}(0,1)$; $\mathrm{KL}(-2,1)$ is classically isometric to standard $\mathrm{KdS}_3$ with framing shift $\theta_{\mathrm{KL}} = \theta - 4\pi$. For $J=0$ and $0<E<1$ ($\alpha = 2\pi\sqrt{E}$), rescaling $(\tilde t,\tilde r,\tilde\varphi)=(\sqrt{E}\,t,r/\sqrt{E},\sqrt{E}\,\varphi)$ maps the static patch to a conical-defect quotient of $\mathrm{dS}_3$, giving the exact free-scalar antipodal propagator $G_s^{\mathrm{SdS}_3}(t) = \sin(2s\sqrt{E}\,t)/(2s\sinh(\sqrt{E}\,t))$ and Fourier transform (in frequency $\tilde\omega = \Delta M/(2\sqrt{E})$) proportional to $[\cosh(\pi(s+\tilde\omega))\cosh(\pi(s-\tilde\omega))]^{-1} = \pi^{-2}\Gamma(\frac{1}{2}\pm is\pm i\tilde\omega)$, matching arXiv:2612.04480 (plus the Bunch-Davies thermal factor $e^{2\tilde\omega(\pi-\tau)}$). In complex Virasoro TQFT ($\mathbb{V}$TFT, arXiv:2304.13650) with $b_\pm = e^{\pm i\pi/4}\mathsf{b}$ ($\hbar=4\pi\mathsf{b}^2$), the direct static-patch $\Theta$-diagram yields $C_0^{(b_+)}(P_{1+},P_{2+},P_{m+})C_0^{(b_-)}(P_{1-},P_{2-},P_{m-}) = |C_0^{(b_+)}(P_{1+},P_{2+},P_{m+})|^2$, with framing twist phase $e^{-4\pi i(j_1-j_2)}=1$ for integer-spin observer transitions, winding monodromy $\mathsf{S}_{\alpha_m,\alpha_2}/\mathsf{S}_{\mathbb{1},\alpha_2}\to e^{s_m\alpha_2}/(2\sin(\alpha_2/2))$, and a numerically verified $G_N\to 0$ limit matching $\cosh^2(\pi s_m)/[\cosh(\pi(s_m+\tilde\omega))\cosh(\pi(s_m-\tilde\omega))]$.
   - **Exact regularized $(\mathsf{q},\mathsf{q}^{-1})$ worldline two-point function (R1):** Inserting the standard DSSYK matter chord operator $M_{\Delta_+}\otimes M_{\Delta_-}$ ($\mathsf{q}^{\Delta_+\hat n_+}\otimes \mathsf{q}^{-\Delta_-\hat n_-}$) and applying Eq. (6.3) yields an exact continuous $q^{-1}$-Hermite Poisson kernel (verified to $1.98\times 10^{-31}$ at $N=80$), giving
     $$G_{\Delta_+,\Delta_-}^{(\mathsf{q},\mathsf{q}^{-1}),\mathrm{R1}}(\alpha_1,\alpha_2) = \frac{(\mathsf{q}^{2\Delta_+};\mathsf{q})_\infty}{(\mathsf{q}^{1-2\Delta_-};\mathsf{q})_\infty}\frac{(\mathsf{q}^{1-\Delta_-}e^{\frac{i}{2}(\pm\alpha_{1-}\pm\alpha_{2-})};\mathsf{q})_\infty}{(\mathsf{q}^{\Delta_+}e^{\frac{i}{2}(\pm\alpha_{1+}\pm\alpha_{2+})};\mathsf{q})_\infty}.$$
   - **Rigorous mismatch:** In the probe limit $\alpha_{1,2} = \alpha \mp \frac{\hbar}{2}\tilde\omega$ ($\hbar\to 0^+$), this collapses to a ratio $\Gamma(\Delta_+\pm i\tilde\omega)/\Gamma(1-\Delta_-\pm i\tilde\omega)$ (times $\tilde\omega$-independent factors). By Stirling's formula, as $|\tilde\omega|\to\infty$ this scales algebraically as $|\tilde\omega|^{2(\operatorname{Re}\Delta_++\operatorname{Re}\Delta_--1)}$ and **never** matches the bulk exponential decay $e^{-2\pi|\tilde\omega|}$ for *any* complex $(\Delta_+,\Delta_-)$: for $\Delta_+=\Delta_-=\frac{1}{2}+is_m$ its modulus is identically $1$ (pure phase); for $\Delta_+=\Delta_-^*=\frac{1}{2}+is_m$ (and for $\Delta_+=\Delta_-=\frac{1}{2}$) it equals $1$ identically; for real $\Delta_+=\Delta_-\in(0,1)$ it turns the shadow quasinormal poles into zeros; and the bounded $Q$-oscillator variant $Q^{-\Delta_-\hat n_-}$ ($\Delta_-\to-\Delta_-$ in R1) fails in the same way ($\Gamma(\Delta_+\pm i\tilde\omega)/\Gamma(1+\Delta_-\pm i\tilde\omega)$). Multiplying $G_{\Delta_-}^{\mathrm{R1}}$ by four inverse Jacobi theta functions merely cancels the numerator and converts it tautologically back to the *same-sign* factor $G_{\Delta_-}(\mathsf{q})$.
   - **Root-cause diagnosis:** The same-sign $(\mathsf{q},\mathsf{q})$ pair $G_{\frac{1}{2}+is_m}(\mathsf{q})G_{\frac{1}{2}-is_m}(\mathsf{q})$ (as in Narovlansky-Verlinde) reproduces the bulk $\mathrm{SdS}_3$ kernel directly because in $\mathbb{V}$TFT the conjugate factor $C_0^{(b_-)}=\overline{C_0^{(b_+)}}$ has $b_-=b_+^*$, whose convergent $q$-Pochhammer base is $e^{-2\pi i b_-^2}=\overline{\mathsf{q}}=\mathsf{q}\in(0,1)$, **not** $e^{2\pi i b_-^2}=\mathsf{q}^{-1}>1$. The $\hbar\to-\hbar$ flip in $\rho_{(-2,1)}(\alpha_+)\rho_{(+2,1)}(\alpha_-)$ is a flip of the Dehn-twist integer $c=-2\to +2$ in the crosscap state, not of the chord-oscillator base $\mathsf{q}$ governing matter couplings.

---

## 1. Conventions and Errata Found in arXiv:2606.26241v2

We follow arXiv:2606.26241v2 (v1 Jun 24, 2026; v2 Dec 24, 2026) throughout:
$$\hbar = 4\pi \mathsf{b}^2 = 16\pi G \in \mathbb{R}_+, \qquad b_\pm = e^{\pm i\pi/4}\mathsf{b}, \qquad c_\pm = 13 \pm 6i(\mathsf{b}^2 - \mathsf{b}^{-2}),$$
$$\mathsf{q} = e^{2\pi i b_+^2} = e^{-2\pi\mathsf{b}^2} = e^{-\hbar/2} \in (0,1), \qquad \mathsf{q}^{-1} = e^{2\pi i b_-^2} = e^{+\hbar/2} > 1,$$
$$E = \frac{\alpha_+^2 + \alpha_-^2}{8\pi^2}, \qquad J = -\frac{i(\alpha_+^2 - \alpha_-^2)}{8\pi^2}, \qquad M = \frac{1-E}{8G}, \qquad S = -\frac{J}{8G},$$
with reality conditions $\alpha_+^* = \alpha_-$, $\beta_+^* = \beta_-$, i.e. $\alpha_\pm = \alpha \pm i\delta$ ($\alpha,\delta\in\mathbb{R}$), so that $A(E,J) = 2\pi r_+ = (\alpha_++\alpha_-)/2 = \alpha$ and $A/(4G) = 4\pi\alpha/\hbar$. The Liouville momenta are $P_\pm = \frac{\pm i}{4\pi b_\pm}\alpha_\pm$. The chiral Kerr-lens saddle (`\label{m-exact}`, Sec. 4 & 5.2) is
$$\rho_{(c,d)}(\alpha) = \frac{1}{\sqrt{d}}\,e^{\frac{c}{2d\hbar}\alpha^2}\left[e^{\frac{2\pi}{d\hbar}\alpha}\sin\Bigl(\frac{2\pi b-\alpha}{2d}\Bigr) + e^{-\frac{2\pi}{d\hbar}\alpha}\sin\Bigl(\frac{2\pi b+\alpha}{2d}\Bigr)\right],$$
where for $\mathrm{KL}(-2,1)$ we take $\gamma_\pm = \begin{pmatrix}1 & 0 \\ \mp 2 & 1\end{pmatrix}$ ($a=1,b=0,c=\mp 2,d=1$), giving
$$\rho_{(\mp 2,1)}(\alpha) = -2\,e^{\mp \frac{\alpha^2}{\hbar}}\sin\Bigl(\frac{\alpha}{2}\Bigr)\sinh\Bigl(\frac{2\pi\alpha}{\hbar}\Bigr).$$
We note one minor typo and one convention difference in arXiv:2606.26241v2, and record the exact prefactors:
1. In Eq. (4.32) (`\label{rho21sum}`), $\sin(\alpha_+)$ should read $\sin(\alpha_+/2)$ (matching `\label{m-exact}` for $d=1,b=0$), and the exact proportionality constant is
   $$\sum_{n=-\infty}^{\infty}\rho_{(-2,1)}(\alpha_+ + 4\pi n) = -\frac{\sqrt{\hbar}}{4\sqrt{\pi}}\,e^{\frac{\pi^2}{\hbar}-\frac{\hbar}{16}}\,(\mathsf{q};\mathsf{q})_\infty(e^{\pm i\alpha_+};\mathsf{q})_\infty.$$
   In `verify_kl21.py` (`results.json`, `eq432_checks`), this holds to relative error $\le 7.53\times 10^{-41}$ for $\hbar \in \{0.5, 1.0, 2.0, 4.0\}$. Here $(e^{\pm i\alpha};\mathsf{q})_\infty \equiv (e^{i\alpha};\mathsf{q})_\infty (e^{-i\alpha};\mathsf{q})_\infty$.
2. Convention difference: in Eq. (`\label{2.39CLSweights}`, Sec. 4.1, line 1162), $h_\pm = \frac{1\pm S - iM}{2}$ uses the dS/CFT convention (where $h_- = 1 - h_+^*$, $h_+ + h_- = 1 - iM$), whereas the $\mathbb{C}$LS physical state condition $h_+^* = h_-$, $h_+ + h_- = 1$ (Sec. 4.2, line 1325 & Appendix A.1) flips the sign of $i/(16G)$ in $h_-$: $h_\pm = \frac{1}{2} \mp \frac{i}{16G}\bigl(1 - \frac{\alpha_\pm^2}{4\pi^2}\bigr) \pm iG$.
3. For Eq. (6.5) (`\label{cls spec amplitude conclusion}`) at $(a,b,c,d)=(1,0,-2,1)$ with $Q \equiv e^{-\hbar/8} = \mathsf{q}^{1/4}$, defining $\theta(z;Q) \equiv (z;Q)_\infty(Q/z;Q)_\infty$, the ratio of $\sum_n \rho_{(-2,1)}(\alpha+4\pi n)$ to the right-hand side of Eq. (6.5) is independent of $\alpha$ to relative error $1.25\times 10^{-40}$ (`eq65_alpha_indep_rel_err`).

Note on citations: arXiv:2606.26241v2 cites Dimofte, Gaiotto & Gukov, *3-Manifolds and 3d Indices*, arXiv:1112.5179 (`Dimofte:2011py`) for the Fock-space reorganization $(z;\mathsf{q}^{-1})_\infty \to (\mathsf{q}z;\mathsf{q})_\infty^{-1}$ (cf. `\label{tetreorg}` in arXiv:1112.5179, which explicitly remarks that this reorganization is a formal plethystic rewrite $(1-q^{-1})^{-1} \to -q(1-q)^{-1}$ and *not* an analytic continuation across the natural boundary $|q|=1$).

---

## 2. Theorem 1: Finite-$N$ SYK-Like Obstruction to $\mathsf{q}^{-1} > 1$

**Statement (exact scope).** Let $H = \sum_{I\in\mathcal{I}} J_I O_I$ be a Hermitian operator on a finite-dimensional Hilbert space $\mathcal{H}$ with normalized trace $\tau(\cdot) = \operatorname{Tr}(\cdot)/\dim\mathcal{H}$, where:
1. each $O_I$ is unitary ($O_I^\dagger O_I = \mathbb{1}$) and traceless ($\tau(O_I)=0$), pairwise projectively commuting (up to a phase) $O_I O_J = \omega_{IJ} O_J O_I$, $|\omega_{IJ}|=1$ (and Hermitian self-adjointness $O_I^\dagger = \eta_I O_I$, $|\eta_I|=1$, so $\tau(O_I^2)=\eta_I$ and for real $J_I$, $O_I^\dagger = O_I \implies O_I^2 = \mathbb{1}$; more generally for complex pairings $H = \sum_I (J_I O_I + J_I^* O_I^\dagger)$ with independent circularly symmetric complex couplings, the same bound follows; note also that by Hilbert–Schmidt Cauchy–Schwarz, $|\tau(O_I O_J O_I O_J)| \le 1$ holds even for non-commuting Hermitian unitaries);
2. the real couplings $J_I$ are independent with $\mathbb{E}[J_I]=0$, finite variances $\sigma_I^2 = \mathbb{E}[J_I^2] \ge 0$ (not all zero), and uniformly bounded excess kurtosis $\mathbb{E}[J_I^4] - 3\sigma_I^4 \le C\,\sigma_I^4$ for a constant $C$ independent of $|\mathcal{I}|$.

Let $\mu_{2k} = \mathbb{E}[\tau(H^{2k})]$. Then:
$$\frac{\mu_4}{\mu_2^2} \le 3 + C\,\frac{\sum_{I\in\mathcal{I}}\sigma_I^4}{\bigl(\sum_{I\in\mathcal{I}}\sigma_I^2\bigr)^2}.$$
In particular: (a) for Gaussian couplings ($C=0$) at *any* finite $N$, $\mu_4/\mu_2^2 \le 3$; (b) for any non-Gaussian independent couplings satisfying the Lindeberg-type condition $\max_I \sigma_I^2/\sum_J \sigma_J^2 \to 0$, $\limsup \mu_4/\mu_2^2 \le 3$. Conversely, the $\mathsf{q}^{-1} = e^{+\hbar/2} > 1$ chord algebra ($[A,A^\dagger]_{\mathsf{q}^{-1}}=1$, $T = A + A^\dagger$) has $\mu_2 = 1$, $\mu_4 = 2 + \mathsf{q}^{-1} = 2 + e^{+\hbar/2} > 3$ for every $\hbar > 0$.

**Proof.** For Hermitian unitary $O_I$ ($O_I^2 = \mathbb{1}$, $O_I O_J = \omega_{IJ} O_J O_I$ with $\omega_{IJ}\in\{\pm 1\}$ — or, for $H = \sum_I (J_I O_I + J_I^* O_I^\dagger)$ with unitary $O_I$ satisfying $O_I O_J = \omega_{IJ} O_J O_I$, $|\omega_{IJ}|=1$ and $O_I O_J^\dagger = \omega_{IJ}^{-1} O_J^\dagger O_I$), independence and $\mathbb{E}[J_I]=0$ force couplings to pair up in $\mu_2$ and $\mu_4$:
$$\mu_2 = \sum_I \sigma_I^2 \tau(O_I^2) = \sum_I \sigma_I^2,$$
$$\mu_4 = \sum_{I\neq J} \sigma_I^2 \sigma_J^2 \bigl[\tau(O_I^2 O_J^2) + \tau(O_I O_J^2 O_I) + \tau(O_I O_J O_I O_J)\bigr] + \sum_I \mathbb{E}[J_I^4]\tau(O_I^4).$$
Using $O_I^2 = \mathbb{1}$ and $O_I O_J O_I O_J = \omega_{IJ} O_I^2 O_J^2 = \omega_{IJ}\mathbb{1}$ (and adding/subtracting $3\sum_I \sigma_I^4$ since $\omega_{II}=1$):
$$\mu_4 = \sum_{I,J}\sigma_I^2\sigma_J^2(2 + \omega_{IJ}) + \sum_I (\mathbb{E}[J_I^4] - 3\sigma_I^4).$$
(In the complex-coupling case with $\mathbb{E}[|J_I|^2]=2\sigma_I^2$, $\mathbb{E}[J_I^2]=0$, the crossing term gives $\operatorname{Re}\omega_{IJ} \le 1$, yielding the identical upper bound $3$.) Since $\omega_{IJ}\le 1$ (or $\operatorname{Re}\omega_{IJ}\le 1$) and $\mathbb{E}[J_I^4]-3\sigma_I^4 \le C\sigma_I^4$,
$$\frac{\mu_4}{\mu_2^2} \le 3 + C\frac{\sum_I\sigma_I^4}{(\sum_I\sigma_I^2)^2} \le 3 + C\frac{\max_I\sigma_I^2}{\sum_J\sigma_J^2}. \qquad \square$$

*Numerical check (Majorana SYK):* Exact crossing weight $q(N,p) = \binom{N}{p}^{-1}\sum_{r=0}^p (-1)^r \binom{p}{r}\binom{N-p}{p-r}$ gives (`results.json`, `finite_N_syk`): $(N,p)=(8,4)\to q=0.08571$, $(12,4)\to -0.03434$, $(16,4)\to -0.01978$, $(20,4)\to 0.04892$, $(100,10)\to 0.07914$; all have $\mu_4/\mu_2^2 = 2+q \in [1.965, 2.086] \le 3$.

*Remark on imaginary couplings and loopholes:* Sending $J_I \to iJ_I$ (non-Hermitian $H\to iH$) sends $\mu_2 \to -\mu_2$, $\mu_4 \to +\mu_4$, leaving $\mu_4/\mu_2^2 \le 3$ unchanged (it rotates $E\to iE$ rather than sending $\mathsf{q}\to\mathsf{q}^{-1}$). The bound *does* admit two explicit loopholes outside its hypotheses: (i) couplings sharing a correlated random global scale factor $J_I = e^\phi \tilde J_I$ (which multiplies $\mu_4/\mu_2^2$ by $\mathbb{E}[e^{4\phi}]/\mathbb{E}[e^{2\phi}]^2 > 1$), and (ii) unbounded/non-unitary operators such as the abstract $Q$-oscillator ($Q>1$) itself. Theorem 1 excludes all standard Majorana, complex-fermion, Pauli, qudit, and parafermion $p$-body models with independent couplings.

---

## 3. Theorem 2: Naive Fock-Space Reorganization R1 and the Continuous $q^{-1}$-Hermite Measure

Applying the Fock-space reorganization Eq. (6.3), $(z;\mathsf{q}^{-1})_\infty \to (\mathsf{q}z;\mathsf{q})_\infty^{-1}$ (which is exact as a formal plethystic/asymptotic identity for $|z|<1$ since $-\sum_{m\ge 1} z^m/[m(1-\mathsf{q}^{-m})] = +\sum_{m\ge 1}(\mathsf{q}z)^m/[m(1-\mathsf{q}^m)]$), directly to the anti-chiral factor $(e^{\pm i\alpha_-};\mathsf{q}^{-1})_\infty$ in Eq. (6.1) gives
$$\rho_-^{\mathrm{R1}}(\alpha_-;\hbar) \equiv \frac{1}{(\mathsf{q}e^{i\alpha_-};\mathsf{q})_\infty(\mathsf{q}e^{-i\alpha_-};\mathsf{q})_\infty}, \qquad \mathsf{q} = e^{-\hbar/2} \in (0,1).$$

### 3.1 Exact Positive Identification: Continuous $q^{-1}$-Hermite Theory
Let $Q \equiv \mathsf{q}^{-1} = e^{+\hbar/2} > 1$ and consider the $Q$-deformed harmonic oscillator $[A,A^\dagger]_Q \equiv AA^\dagger - QA^\dagger A = 1$ with vacuum $A|0\rangle = 0$ and number basis $|n\rangle = (A^\dagger)^n|0\rangle$, $\langle n|m\rangle = [n]_Q!\,\delta_{nm}$, $[n]_Q = (Q^n-1)/(Q-1) = \mathsf{q}^{-n}(1-\mathsf{q}^n)/(Q-1) > 0$. Setting the transfer matrix $T = A + A^\dagger = 2\sinh\xi/\sqrt{Q-1}$ ($\xi\in\mathbb{R}$, i.e., $\alpha_- = \pi + 2i\xi$), its eigenfunctions are $\psi_n(\xi) = h_n(\sinh\xi|\mathsf{q})/(Q-1)^{n/2}$, where $h_n(x|\mathsf{q})$ are the continuous $q^{-1}$-Hermite polynomials (Askey 1989; Ismail & Masson 1994) obeying
$$2x\,h_n(x|\mathsf{q}) = h_{n+1}(x|\mathsf{q}) + \mathsf{q}^{-n}(1-\mathsf{q}^n)h_{n-1}(x|\mathsf{q}), \qquad h_0=1,\; h_1=2x.$$
Under $\alpha_- = \pi + 2i\xi$, we have $e^{\pm i\alpha_-} = -e^{\mp 2\xi}$, so $\rho_-^{\mathrm{R1}}$ becomes **precisely** the strictly positive continuous $q^{-1}$-Hermite weight:
$$\rho_-^{\mathrm{R1}}(\pi + 2i\xi;\hbar) = \frac{1}{(-\mathsf{q}e^{2\xi};\mathsf{q})_\infty(-\mathsf{q}e^{-2\xi};\mathsf{q})_\infty} > 0 \qquad (\xi\in\mathbb{R}).$$
Its normalized moments match the $Q$-oscillator Touchard-Riordan moments $\mu_{2k}(Q) = \langle 0|(A+A^\dagger)^{2k}|0\rangle$ (`results.json`, `qinv_moments`, at $\mathsf{q}=0.4$, $Q=2.5$):

| $2k$ | Numerical $I_{2k}$ | Exact $\mu_{2k}(Q=2.5)$ | Relative error |
|---:|---:|---:|---:|
| 0 | 1.0 | 1.0 | 0.0 |
| 2 | 1.0 | 1.0 | $1.29\times 10^{-26}$ |
| 4 | 4.5 | 4.5 | $2.58\times 10^{-26}$ |
| 6 | 54.375 | 54.375 | $2.58\times 10^{-26}$ |
| 8 | 1596.890625 | 1596.890625 | $1.29\times 10^{-26}$ |

**Hamburger moment indeterminacy:** Since $[n]_Q! \sim (Q-1)^{-n}Q^{n(n+1)/2}$, matching the $k$ chords that all cross each other gives $\mu_{2k}(Q) \ge Q^{k(k-1)/2} = e^{\frac{\hbar}{4}k(k-1)}$ (in fact, $\mu_{2k}(Q) \asymp Q^{k^2/2}$). Therefore $\sum_{k=1}^\infty \mu_{2k}(Q)^{-1/(2k)} \le \sum_{k=1}^\infty e^{-\frac{\hbar}{8}(k-1)} < \infty$, violating Carleman's condition. Thus the moment problem for $\mathsf{q}^{-1}>1$ does **not** determine a unique spectral measure (Ismail & Masson 1994). As an explicit demonstration in `results.json` (`indeterminacy`), the two distinct positive densities $w_a(\xi) = (-\mathsf{q}^{1/2}e^{\pm 2\xi};\mathsf{q})_\infty^{-1}$ and $w_b(\xi) = \exp(-2\xi^2/\log Q)$ share identical normalized even moments of $2\sinh\xi$ for $2k=2,4,6,8$ ($1.16227766$, $5.85088936$, $75.9606360$, $2306.45849$) to $\le 2.58\times 10^{-26}$. Moreover, the $Q$-oscillator spectrum $E_- = 2\sinh\xi/\sqrt{Q-1}$ lies on the unbounded line $\alpha_- = \pi + 2i\xi$, not the compact conical-defect interval $\alpha_-\in(0,2\pi)$.

### 3.2 Semiclassical Failure on $\mathrm{KL}(-2,1)$
For any $z = e^{i\alpha}$ with $\operatorname{Re}\alpha \in (0,2\pi)$ and $\hbar\to 0^+$ ($\mathsf{q}=e^{-\hbar/2}\to 1^-$), the Euler-Maclaurin expansion of $\log(z;\mathsf{q})_\infty$ gives
$$\log(e^{i\alpha};\mathsf{q})_\infty + \log(e^{-i\alpha};\mathsf{q})_\infty = -\frac{2}{\hbar}\bigl(\operatorname{Li}_2(e^{i\alpha}) + \operatorname{Li}_2(e^{-i\alpha})\bigr) + O(1) = -\frac{2\pi^2}{3\hbar} + \frac{2\pi\alpha - \alpha^2}{\hbar} + O(1),$$
using $\operatorname{Li}_2(e^{i\alpha}) + \operatorname{Li}_2(e^{-i\alpha}) = \frac{\pi^2}{3} - \pi\alpha + \frac{\alpha^2}{2}$ for $0<\operatorname{Re}\alpha<2\pi$. Hence for $\alpha_- = \alpha - i\delta$ with $\alpha\in(0,2\pi)$:
$$\log \rho_-^{\mathrm{R1}}(\alpha_-;\hbar) = -\log(\mathsf{q}e^{\pm i\alpha_-};\mathsf{q})_\infty = +\frac{2\pi^2}{3\hbar} + \frac{\alpha_-^2 - 2\pi\alpha_-}{\hbar} + O(1),$$
which has $-2\pi\alpha_-/\hbar$ instead of $+2\pi\alpha_-/\hbar$ in $\rho_{(+2,1)}(\alpha_-;\hbar) \sim e^{(\alpha_-^2 + 2\pi\alpha_-)/\hbar}$. Multiplying by $\rho_+(\alpha_+;\hbar) = (e^{\pm i\alpha_+};\mathsf{q})_\infty$ with $\alpha_\pm = \alpha \pm i\delta$, **both the constant and the entire horizon entropy $A(E,J)/(4G) = 4\pi\alpha/\hbar$ cancel identically**:
$$\hbar\log\bigl|\rho_+(\alpha_+)\rho_-^{\mathrm{R1}}(\alpha_-)\bigr| = O(\hbar) \xrightarrow{\hbar\to 0^+} 0.$$
Numerical convergence (`results.json`, `R1_kl21_failure`):

| $(\alpha,\delta)$ | $4\pi\alpha = \hbar A/(4G)$ | $\hbar=0.2$ | $\hbar=0.1$ | $\hbar=0.05$ | $\hbar=0.02$ |
|---|---:|---:|---:|---:|---:|
| $(1.0, 0.0)$ | 12.56637 | $-0.01681$ | $-0.00840$ | $-0.00420$ | $-0.00168$ |
| $(2.0, 0.0)$ | 25.13274 | $+0.20822$ | $+0.10411$ | $+0.05205$ | $+0.02082$ |
| $(1.5, 0.6)$ | 18.84956 | $+0.16035$ | $+0.08018$ | $+0.04009$ | $+0.01604$ |

(On the real $\alpha_-$ axis, $\rho_-^{\mathrm{R1}}$ is strictly positive and $2\pi$-periodic, so shifting $\alpha_-\to\alpha_-+2\pi$ does not fix the sign.)

---

## 4. Theorem 3: Footnote-16 Regularization R2 (Modular Form, Pole Wall, and Failure for $E\in(1/4,1)$)

Footnote 16 of arXiv:2606.26241v2 suggests applying Eq. (6.3) instead to Eq. (6.5) (`\label{cls spec amplitude conclusion}`). For $(a,b,c,d)=(1,0,2,1)$, the parameter in Eq. (6.5) is $\mathsf{q}_{(2,1)} = e^{\hbar/8} = Q^{-1}$ with $Q \equiv e^{-\hbar/8} = \mathsf{q}^{1/4}\in(0,1)$, and $w = e^{\frac{i}{2}(\alpha_-+\pi)} = ie^{i\alpha_-/2}$. Applying $(z;Q^{-1})_\infty \to (Qz;Q)_\infty^{-1}$ term-by-term gives
$$\rho_{(+2,1)}^{\mathrm{R2}}(\alpha_-;\hbar) = -\frac{i}{\sqrt{-2}}\left[\frac{1}{\theta(-iQ^{3/2}e^{i\alpha_-/2};Q)} + \frac{1}{\theta(iQ^{3/2}e^{-i\alpha_-/2};Q)} + (\alpha_- \to -\alpha_-)\right],$$
where $\theta(z;Q) = (z;Q)_\infty(Q/z;Q)_\infty$ (using $\theta(Q/z;Q)=\theta(z;Q)$). Since $-i/\sqrt{-2} = -1/\sqrt{2}$ (with principal branch $\sqrt{-2}=i\sqrt{2}$) and the two terms inside brackets are complex conjugates for real $\alpha_-$, $\rho_{(+2,1)}^{\mathrm{R2}}$ is **real, even, and strictly $2\pi$-periodic** in $\alpha_-$ (note: shifting $\alpha_-\to\alpha_-+2\pi$ sends $w\to -w$, swapping $\theta(\mp iQ^{3/2}e^{i\alpha_-/2};Q)$ with $\theta(\pm iQ^{3/2}e^{i\alpha_-/2};Q)$, which matches $\alpha_-\to-\alpha_-$!).

### 4.1 Exact Jacobi Modular Transformation on $0<|\operatorname{Re}\alpha_-|<\pi$
Writing $z=e^{2\pi iu}$ and $Q=e^{-h}$ ($h=\hbar/8$, $\tau = ih/(2\pi)$, $\tilde Q = e^{-4\pi^2/h} = e^{-32\pi^2/\hbar}$), Jacobi's imaginary transformation $\theta_1(\pi u,\tau) = -i(-i\tau)^{-1/2}e^{-i\pi u^2/\tau}\theta_1(\pi u/\tau,-1/\tau)$ combined with $\eta(\tau) = (-i\tau)^{-1/2}\eta(-1/\tau)$ yields
$$\theta(e^{2\pi iu};e^{-h}) = i\,e^{\frac{h}{12}-\frac{\pi^2}{3h}}\,e^{i\pi u - \frac{2\pi^2 u}{h} - \frac{2\pi^2 u^2}{h}}\,\theta\bigl(e^{\frac{4\pi^2 u}{h}};\,e^{-\frac{4\pi^2}{h}}\bigr).$$
In `results.json` (`R2_analysis`), this matches the direct $Q$-Pochhammer product to max relative error $3.62\times 10^{-40}$ (`theta_mod_max_rel_err`), and the resulting `R2_density_mod` matches `R2_density_direct` to $1.90\times 10^{-40}$.

Evaluating the arguments $u_1 = -\frac{1}{4} + \frac{\alpha_-}{4\pi} + \frac{3ih}{4\pi}$ and $u_2 = \frac{1}{4} - \frac{\alpha_-}{4\pi} + \frac{3ih}{4\pi}$ for $0<\operatorname{Re}\alpha_-<\pi$ (so $u_1\in(-1/4,0)$ and $u_2\in(0,1/4)$), the leading $\theta$-terms simplify analytically to yield the exact asymptotic
$$\rho_{(+2,1)}^{\mathrm{R2}}(\alpha_-;\hbar) = -\sqrt{2}\,e^{-\frac{\pi^2}{3\hbar}-\frac{11\hbar}{192}}\,\rho_{(+2,1)}(\alpha_-;\hbar)\Bigl(1 + O\bigl(e^{-\frac{8\pi(\pi-|\operatorname{Re}\alpha_-|)}{\hbar}}\bigr)\Bigr), \qquad 0 < |\operatorname{Re}\alpha_-| < \pi.$$
(The constant $-\frac{\pi^2}{3\hbar}$ arises from $+\frac{\pi^2}{3h} - \frac{3\pi^2}{\hbar} = \frac{8\pi^2}{3\hbar} - \frac{3\pi^2}{\hbar} = -\frac{\pi^2}{3\hbar}$; the $O(\hbar)$ exponent $-\frac{11\hbar}{192}$ matches all 38 digits numerically.) Note that $\rho_{(+2,1)}(\alpha_-;\hbar) = -2e^{\alpha_-^2/\hbar}\sin(\alpha_-/2)\sinh(2\pi\alpha_-/\hbar) < 0$ for $\alpha_-\in(0,2\pi)$, so $\rho_{(+2,1)}^{\mathrm{R2}}(\alpha_-;\hbar) > 0$ on $(0,\pi)$. Convergence table (`results.json`, `convergence_0_to_pi`):

| $\alpha_-$ | $\hbar=0.5$ | $\hbar=0.2$ | $\hbar=0.05$ | $\hbar=0.01$ | $\hbar=0.005$ |
|---|---:|---:|---:|---:|---:|
| $0.5\pi$ | $5.12\times 10^{-35}$ | $2.69\times 10^{-39}$ | $1.07\times 10^{-38}$ | $1.18\times 10^{-38}$ | $5.25\times 10^{-38}$ |
| $0.5\pi - 0.7i\pi$ | $5.12\times 10^{-35}$ | $2.04\times 10^{-39}$ | $2.15\times 10^{-38}$ | $3.89\times 10^{-38}$ | $2.93\times 10^{-38}$ |
| $0.9\pi$ | $1.39\times 10^{-7}$ | $7.16\times 10^{-18}$ | $2.93\times 10^{-39}$ | $2.38\times 10^{-38}$ | $4.76\times 10^{-38}$ |

(At $\alpha_-=0.9\pi$, the exact subleading prediction $e^{-8\pi(0.1\pi)/\hbar}$ gives $1.386\times 10^{-7}$ at $\hbar=0.5$ and $7.157\times 10^{-18}$ at $\hbar=0.2$, matching the table to all shown digits.)

### 4.2 Four Obstructions to R2 as a $\mathrm{KL}(-2,1)$ Hologram
1. **Failure on $\pi < \alpha < 2\pi$ ($1/4 < E < 1$, including empty $\mathrm{dS}_3$):** Because $\rho_{(+2,1)}^{\mathrm{R2}}$ is even and $2\pi$-periodic, $\rho_{(+2,1)}^{\mathrm{R2}}(\alpha) = \rho_{(+2,1)}^{\mathrm{R2}}(2\pi-\alpha)$. Thus for $\alpha\in(\pi,2\pi)$, $\hbar\log\rho_{(+2,1)}^{\mathrm{R2}}(\alpha) \to (2\pi-\alpha)^2 + 2\pi(2\pi-\alpha) - \frac{\pi^2}{3} = 8\pi^2 - 6\pi\alpha + \alpha^2 - \frac{\pi^2}{3}$. Combining with $\hbar\log(e^{\pm i\alpha};\mathsf{q})_\infty \to 2\pi\alpha - \alpha^2 - \frac{2\pi^2}{3}$ gives
   $$\hbar\log\bigl|(e^{\pm i\alpha};\mathsf{q})_\infty\,\rho_{(+2,1)}^{\mathrm{R2}}(\alpha)\bigr| \xrightarrow{\hbar\to 0^+} \begin{cases} 4\pi\alpha - \pi^2, & 0 < \alpha < \pi \; (0 < E < 1/4), \\ 7\pi^2 - 4\pi\alpha, & \pi < \alpha < 2\pi \; (1/4 < E < 1). \end{cases}$$
   In the entire light-observer regime $E\in(1/4,1)$, the entropy *decreases* with horizon area $A=\alpha$ (opposite thermodynamic sign), and at empty $\mathrm{dS}_3$ ($\alpha=2\pi$) we have $\rho_{(+2,1)}^{\mathrm{R2}}(2\pi) = 0$ identically (`1.16e-42` at $\hbar=1.0$ in `results.json`) instead of $e^{8\pi^2/\hbar}$. Verified at $\hbar=0.01$ (`profile_hbar_0p01`):

   | $\alpha/\pi$ | $\hbar\log|R_2|$ | $\hbar\log|\rho_{(+2,1)}|$ | $\hbar\log|\rho_+ R_2|$ | $4\pi\alpha-\pi^2$ | $7\pi^2-4\pi\alpha$ |
   |---:|---:|---:|---:|---:|---:|
   | 0.10 | $-1.2323$ | $2.0541$ | $-5.9485$ | $-5.9218$ | $65.1394$ |
   | 0.50 | $9.0471$ | $12.3335$ | $9.8731$ | $9.8696$ | $49.3480$ |
   | 0.99 | $25.9286$ | $29.2150$ | $29.2244$ | $29.2140$ | $30.0036$ |
   | 1.01 | $25.9286$ | $30.0046$ | $29.2244$ | $30.0036$ | $29.2140$ |
   | 1.25 | $17.0689$ | $40.0945$ | $19.7480$ | $39.4784$ | $19.7392$ |
   | 1.50 | $9.0471$ | $51.8120$ | $9.8731$ | $49.3480$ | $9.8696$ |
   | 1.90 | $-1.2323$ | $73.1152$ | $-5.9485$ | $65.1394$ | $-5.9218$ |
   | 2.00 | $-4.1598$ | $77.9809$ | $-\infty$ | $69.0872$ | $-9.8696$ |

   (For $\alpha\in(2\pi,3\pi)$, $\alpha_+$ also wraps mod $2\pi$ and cancels back to $O(1)$: at $\alpha=2.25\pi$, $\hbar\log|\rho_+R_2|=-0.0088$.)
2. **Pole lattice / natural boundary along $\operatorname{Re}\alpha_-=\pi\pmod{2\pi}$:** The factor $\theta(-iQ^{3/2}e^{i\alpha_-/2};Q)$ vanishes at $-iQ^{3/2}e^{i\alpha_-/2} = Q^{-k}$ ($k\in\mathbb{Z}$), i.e., $\alpha_- = (2m+1)\pi + \frac{i\hbar}{4}(k+\frac{1}{2})$ ($m,k\in\mathbb{Z}$). At $\hbar=1.0$, $\alpha_p = \pi + i\hbar/8$, multiplying $\rho_{(+2,1)}^{\mathrm{R2}}(\alpha_p+\epsilon)$ by $\epsilon$ gives $|\operatorname{Res}_{\alpha_p}\rho_{(+2,1)}^{\mathrm{R2}}| = 1.4113285\times 10^{10}$ (relative stability $2.17\times 10^{-9}$ between $\epsilon=10^{-8}$ and $10^{-10}$), confirming simple poles scaling as $(Q;Q)_\infty^{-2}$ that condense onto the vertical line $\operatorname{Re}\alpha_-=\pi$ as $\hbar\to 0^+$.
3. **Incompatible Fourier/cap expansion:** Because $\rho_{(+2,1)}^{\mathrm{R2}}$ is even and $2\pi$-periodic with nearest pole at $\alpha_- = \pi \pm i\hbar/8$, its Fourier coefficients $c_n = \frac{1}{\pi}\int_0^\pi \rho_{(+2,1)}^{\mathrm{R2}}(\alpha)\cos(n\alpha)\,d\alpha$ decay exponentially as $|c_n|\sim |\operatorname{Res}_{\pi+i\hbar/8}|e^{-n\hbar/8}$ (for even $n$), rather than following the divergent Gaussian cap amplitude $\psi_{\mathrm{cap}}^{(+2,1)}(n) \propto e^{+\hbar n^2/16}$ (Eq. (`\label{cap wavefunction}`) of arXiv:2606.26241v2). At $\hbar=1.0$ (`fourier_decay_hbar1`, trapezoidal rule with $M=64$ vs $M=128$):

   | $n$ | $|c_n|$ ($M=128$) | $M=64$ vs $128$ rel. err | $|c_n|e^{n\hbar/8}/|\operatorname{Res}|$ |
   |---:|---:|---:|---:|
   | 2 | $7.0216\times 10^9$ | $4.67\times 10^{-7}$ | $0.63883$ |
   | 6 | $5.5388\times 10^9$ | $7.42\times 10^{-7}$ | $0.83082$ |
   | 12 | $3.0140\times 10^9$ | $2.48\times 10^{-6}$ | $0.95710$ |
   | 20 | $1.1515\times 10^9$ | $1.69\times 10^{-5}$ | $0.99399$ |
   | 30 | $3.3175\times 10^8$ | $2.04\times 10^{-4}$ | $0.99950$ |

4. **Failure of the homogeneous Eq. (6.7) difference equation:** Each individual theta reciprocal obeys a distinct $Q$-shift equation (e.g., $d_1(\alpha+i\hbar/4)^{-1}/d_1(\alpha)^{-1} = iQ^{3/2}e^{i\alpha/2}$ to error $2.01\times 10^{-40}$, whereas $d_2$ picks up $Q^{-1/2}$ and the $\alpha\to-\alpha$ terms pick up $e^{-i\alpha/2}$). Consequently the full sum $\rho_{(+2,1)}^{\mathrm{R2}}$ does *not* satisfy a single homogeneous first-order shift equation (at $\hbar=1.0$, $\alpha=0.8+0.1i$, the ratios for shifts $i\hbar/4$ and $i\hbar/2$ are $-0.60484+0.76160i$ and $-0.24955-0.85146i$).
5. **Relative non-perturbative constant:** Even on $0<\alpha<\pi$, the product $(e^{\pm i\alpha};\mathsf{q})_\infty\,\rho_{(+2,1)}^{\mathrm{R2}}(\alpha)$ carries an extra constant $e^{-\pi^2/\hbar}$ relative to the unsummed gravitational amplitude $\rho_{(-2,1)}(\alpha,\alpha)$.

*(Remark: Our Theorems 2–3 rule out R1 and R2 specifically. They do not claim to rule out every conceivable function in the infinite-dimensional elliptic module of solutions to the $(+2,1)$ difference equation Eq. (6.7); see Sec. 6.3 for why restoring the $\mathbb{V}$TFT answer via elliptic theta factors abandons the $\mathsf{q}^{-1}$ theory.)*

---

## 5. Theorem 4: Classical $G\Sigma \otimes G\Sigma$ Saddle Obstructions

From Blommaert, Tietto & Verlinde, arXiv:2509.18462 (Sec. 2.1, `\label{2.4gaction}`, `\label{cantrafo}`–`\label{gsigmasol2.12}`), the homogeneous DSSYK collective field theory reduces to $I[g] = i\int_{-1/4}^0 d\tau\,(\pi_g\dot g - H)$, $H = \pi_g^2 + e^g$, with general solution
$$e^{g(\tau)/2} = \frac{b}{\sin(\theta - b\tau)}, \qquad \pi_g(\tau) = b\cot(\theta - b\tau), \qquad \tau = \frac{\tau_2-\tau_1}{2\beta} \in \Bigl[-\frac{1}{4},0\Bigr],$$
subject to the crosscap condition $\dot g(-1/4)=0 \iff \cos(\theta + b/4) = 0$ and Dirichlet condition $e^{g(0)/2} = \beta = b/\sin\theta$. (Notice that because $I[g]$ is already purely imaginary, reversing the action $I[g_-] = -I[g_+]$ does *not* by itself imply a real Euclidean kinetic divergence — a subtlety we preserve carefully — and leaves the classical Euler-Lagrange equations unchanged.)

1. **Interior singularity for the $\mathrm{KL}(-2,1)$ condition $b_- = -2\pi - 2\alpha_-$:** Matching Eq. (`\label{2.29smooth}`) of arXiv:2606.26241v2 for $(c,d)=(-2,1)$ requires $\beta_+ = 2\pi - 2\alpha_+$ and $\beta_- = -2\pi - 2\alpha_-$. For $J=0$ ($\alpha_+ = \alpha_- = \alpha = 2\pi\sqrt{E}\in(0,2\pi)$, $\theta_- = \alpha/2\in(0,\pi)$), $b_- = -2\pi - 2\alpha$ satisfies $\cos(\theta_- + b_-/4) = \cos(-\pi/2) = 0$ identically, yet the linear argument $\phi(\tau) = \theta_- - b_-\tau = \frac{\alpha}{2} + (2\pi+2\alpha)\tau$ decreases monotonically from $+\frac{\alpha}{2}>0$ at $\tau=0$ to $-\frac{\pi}{2}<0$ at $\tau=-1/4$. Therefore $\sin\phi(\tau)$ has a **unique simple zero** strictly inside the Euclidean thermal circle at
   $$\tau_* = -\frac{\alpha}{4(\pi+\alpha)} \in \Bigl(-\frac{1}{4},0\Bigr), \qquad \frac{\tau_{12}^*}{\beta} = -2\tau_* = \frac{\alpha}{2(\pi+\alpha)} \in \Bigl(0,\frac{1}{2}\Bigr),$$
   yielding a spurious order-$2\Delta_-$ pole in $\langle\widetilde{\mathcal{O}}_{\Delta_-}(\tau_1)\widetilde{\mathcal{O}}_{\Delta_-}(\tau_2)\rangle = e^{\Delta_-(g_-(\tau)-g_-(0))}$ for *every* $E\in(0,1)$ (and $\beta_- = -(2\pi+2\alpha)/\sin(\alpha/2) < 0$). Examples verified in `results.json` (`interior_poles`): $E=0.05\to\tau_{12}^*/\beta=0.15451$; $E=0.25\to 0.25$; $E=0.64\to 0.30769$; $E=0.99\to 0.33277$.
2. **Fake-temperature and functional mismatch even on the pole-free R1 saddle:** If one instead picks the pole-free branch $b_- = 2\pi - 2\alpha$ ($v = 1 - 2\sqrt{E}$), the paired matter two-point function at $J=0$ is
   $$\bigl\langle\mathcal{O}_{\Delta_+}(t)\widetilde{\mathcal{O}}_{\Delta_-}(t)\bigr\rangle_{\mathrm{saddle}} = \left(\frac{\cos(\pi v/2)}{\cosh(\pi v t/\beta)}\right)^{2(\Delta_++\Delta_-)}.$$
   This is finite at $\tau_{12}=0$ (fake temperature, lacking the 3D bulk $1/\tau_{12}$ short-distance pole); its real-time decay rate on the DSSYK saddle ($\beta_{\mathrm{DSSYK}} = (2\pi-2\alpha)/\sin(\alpha/2)$) is $\frac{1}{2}\sin(\pi\sqrt{E})$ rather than the $\mathrm{SdS}_3$ horizon temperature $\sqrt{E}/2$. Even if one overrides $\beta \to \beta_{\mathrm{SdS}} = 2\pi/\sqrt{E}$ and drops the UV mismatch, the functional form disagrees with the bulk $\mathrm{SdS}_3$ scalar propagator $G_\Delta^{\mathrm{SdS}_3}(t) = \sinh((1-\Delta)\sqrt{E}\,t)/[(1-\Delta)\sinh(\sqrt{E}\,t)]$ for all $E\in(0,1)$ and generic $\Delta$; even as $v\to 1$ ($\alpha\to 0$), it matches only at the conformally coupled point $\Delta=1/2$ ($m^2=3/4$, ratio $1.0$), already failing at $\Delta=1$ ($t/\sinh t = 0.70446$ vs $\cosh^{-2}(t/2) = 0.59659$ at $\sqrt{E}\,t=1.5$), and never reproduces the oscillatory $\sin(2s\sqrt{E}\,t)$ decay of principal-series scalars ($m>1$).

*(The alternative choice $\Delta_- = -\Delta_+$ cancels identically to $1$ on the symmetric saddle $g_+=g_-$.)*

---

## 6. Theorem 5 (Part ii): Exact Regularized Two-Point Function vs. Bulk $\mathrm{KL}(-2,1)$

### 6.1 Independent Bulk $\mathrm{KL}(-2,1)$ Probe Two-Point Function

**Geometry and probe propagator.** From Eq. (`\label{2.30xx}`) of arXiv:2606.26241v2, the $\mathrm{KL}(c,d)$ metric is
$$ds^2 = d\tau^2 + \frac{(\alpha_++\alpha_-)^2}{4}\sin^2\tau\,dx^2 + 4\pi^2\cos^2\tau\Bigl(dy + \frac{\alpha_+-\alpha_-}{2}dx\Bigr)^2,$$
with $(x,y)\sim(x+1,y)\sim(x+c/d,y+1/d)$. For $(c,d)=(-2,1)$, the quotient is trivial ($d=1$): $(x-2,y+1)\sim(x,y+1)$, so $\mathrm{KL}(-2,1)$ is globally diffeomorphic to $S^3$ (minus the observer circle) and classically isometric to $\mathrm{KL}(0,1)$ (standard $\mathrm{KdS}_3$) with framing twist $\theta_{\mathrm{KL}} = \theta - 4\pi$ (which leaves all scalar and integer/half-integer-spin probes along the observer worldline invariant). For $J=0$ and $0<E<1$ ($\alpha_+=\alpha_-=\alpha=2\pi\sqrt{E}$, $\beta_{\mathrm{SdS}}=2\pi/\sqrt{E}$), rescaling $(\tilde t,\tilde r,\tilde\varphi)=(\sqrt{E}\,t,r/\sqrt{E},\sqrt{E}\,\varphi)$ maps the Lorentzian static patch to
$$ds^2 = -(1-\tilde r^2)d\tilde t^2 + \frac{d\tilde r^2}{1-\tilde r^2} + \tilde r^2 d\tilde\varphi^2, \qquad \tilde\varphi\sim\tilde\varphi+\alpha, \qquad i\tilde t\sim i\tilde t+2\pi.$$
A probe scalar of mass $m^2 = 1+4s^2 = \Delta(2-\Delta)$ ($\Delta=1+2is$) sitting at the pode $\tilde r=0$ therefore has the exact antipodal (screen) and Bunch-Davies (observer) propagators (cf. arXiv:2612.04480, Sec. 4.3, Eq. (`\label{eq:two-point-fourier}`)-(`\label{spectral-two-point}`)):
$$G_s^{\mathrm{SdS}_3}(t) = \frac{\sin(2s\sqrt{E}\,t)}{2s\sinh(\sqrt{E}\,t)}, \qquad G_s^{\mathrm{BD}}(t) = G_s^{\mathrm{SdS}_3}\bigl(t + i(\beta_{\mathrm{SdS}}/2 - \epsilon)\bigr).$$
Using $\delta M = -\delta E/(8G) = -2\sqrt{E}\,\delta\alpha/\hbar$, write $\alpha_{1,2} = \alpha \mp \frac{\hbar}{2}\tilde\omega$, where $\tilde\omega = \Delta M/(2\sqrt{E})$ is conjugate to $2\tilde t$. The exact Fourier transform is
$$\int_{-\infty}^{\infty} d\tilde t\, e^{2i\tilde\omega\tilde t}\, G_s^{\mathrm{SdS}_3}(\tilde t) = \frac{\pi\sinh(2\pi s)}{4s\cosh(\pi(s+\tilde\omega))\cosh(\pi(s-\tilde\omega))} = \frac{\sinh(2\pi s)}{4\pi s}\,\Gamma\Bigl(\frac{1}{2}+is\pm i\tilde\omega\Bigr)\Gamma\Bigl(\frac{1}{2}-is\pm i\tilde\omega\Bigr),$$
verified numerically at $s=0.6,\tilde\omega=0.35$ to relative error $1.66\times 10^{-25}$ (antipodal) and $2.13\times 10^{-24}$ (Bunch-Davies shift $\tau=0.3$, picking up $e^{2\tilde\omega(\pi-\tau)}$). In Euclidean time ($\tilde t = -i\tau_E$), the heavy-probe ($s\gg 1$) geodesic limit is $G_s^{\mathrm{BD}}(-i\tau_E) \sim \frac{e^{2\pi s}}{4s\sin(\sqrt{E}\tau_E)}e^{-2s\sqrt{E}\tau_E}$ for $0<\sqrt{E}\tau_E<\pi$.

**Finite-$G_N$ complex Virasoro TQFT ($\mathbb{V}$TFT) amplitude on $\mathrm{KL}(-2,1)$.** Using the Virasoro TQFT rules of Collier, Eberhardt & Zhang (arXiv:2304.13650, `\label{eq:C0Def}`, `\label{eq:rho0 definition}`, and the bubble-removal identity $\delta(P_1-P_2)/[\rho_0(P_1)C_0(P_1,P_3,P_4)]$), with $b_\pm = e^{\pm i\pi/4}\mathsf{b}$, observer momenta $P_{j\pm} = \frac{\pm i}{4\pi b_\pm}\alpha_{j\pm}$, and a light scalar probe of dimension $\Delta = 1+2is_m$ ($\alpha_{m\pm}=2\pi+\hbar s_m$, $P_{m\pm}=s_m b_\pm \pm \frac{i}{2b_\pm}$, satisfying $h_++h_-=1$ and $h_+^*=h_-$ *exactly* to all orders in $G$):
- The direct static-patch $\Theta$-diagram (probe arc parallel to one observer segment, contractible in the observer solid torus) evaluates to
  $$\mathcal{M}^{\mathbb{V}\mathrm{TFT}}_{\mathrm{KL}(-2,1)}(\alpha_1,\alpha_2;P_m) = C_0^{(b_+)}(P_{1+},P_{2+},P_{m+})\,C_0^{(b_-)}(P_{1-},P_{2-},P_{m-}) = \bigl|C_0^{(b_+)}(P_{1+},P_{2+},P_{m+})\bigr|^2,$$
  because $b_- = b_+^*$ and $P_{j-}=P_{j+}^*$ (for $\alpha_{j-}=\alpha_{j+}^*$, $s_m\in\mathbb{R}$). Notice that the framing phase from $c=-2$ Dehn twists, $(\mathsf{T}_{\alpha_1}^+\mathsf{T}_{\alpha_1}^-)^2/(\mathsf{T}_{\alpha_2}^+\mathsf{T}_{\alpha_2}^-)^2 = e^{-4\pi i(j_1-j_2)}$, equals $+1$ for all integer-spin observer transitions.
- Setting $\alpha_{1,2} = \alpha \mp \frac{\hbar}{2}\tilde\omega$ ($\tilde\omega = w/\sqrt{E}$), we have $i(P_{1+}-P_{2+}) = -ib_+\tilde\omega$, so the two $(\sigma_1=-\sigma_2,\sigma_3=+1)$ arguments of $\Gamma_{b_+}$ in $C_0^{(b_+)}$ become $b_+(\frac{1}{2}+i(s_m\pm\tilde\omega))$, producing $|\Gamma(\frac{1}{2}+i(s_m\pm\tilde\omega))|^2 = 4\pi^2/[\cosh(\pi(s_m+\tilde\omega))\cosh(\pi(s_m-\tilde\omega))]$ as $\mathsf{b}\to 0$. Verified directly via Binet-type integral evaluation of $\log\Gamma_{b_+}$ (`results.json`, `vtft_C0_convergence`, $\alpha=1.5$, $s_m=0.6$):

| $w$ ($\tilde\omega=w/\sqrt{E}$) | $\mathsf{b}=0.45$ ($\hbar=2.545$) | $\mathsf{b}=0.32$ ($\hbar=1.287$) | $\mathsf{b}=0.22$ ($\hbar=0.608$) | Bulk $\mathrm{SdS}_3$ ref. | Rel. err ($\mathsf{b}=0.22$) |
|---|---:|---:|---:|---:|---:|
| $0.10$ ($0.4189$) | $0.81272$ | $0.79673$ | $0.79253$ | $0.79132$ | $1.52\times 10^{-3}$ |
| $0.25$ ($1.0472$) | $0.07046$ | $0.06204$ | $0.06001$ | $0.05944$ | $9.55\times 10^{-3}$ |

  (We also verify the winding-once-around-the-observer monodromy ratio $\mathsf{S}_{\alpha_m,\alpha_2}/\mathsf{S}_{\mathbb{1},\alpha_2} = \cosh((2\pi+\hbar s_m)\alpha_2/\hbar)/[2\sin(\alpha_2/2)\sinh(2\pi\alpha_2/\hbar)] \to e^{s_m\alpha_2}/[2\sin(\alpha_2/2)]$ to relative error $\le 4.73\times 10^{-17}$ for $\hbar\in\{0.5,0.2,0.05\}$, and note in our preliminary check that $\hbar\log|\rho_0(P)C_0(P,P,P_m)|^2 \to 0$ as $\mathsf{b}\to 0$, showing cancellation of $e^{\pm 4\pi\alpha/\hbar}$. Scope note: we do not evaluate the full periodized $\sum_{n_+,n_-}$ sum over shifted angles $\alpha_j+4\pi n_j$ in $C_0$, nor derive the closed-form $s_m$- and $\alpha$-dependent $O(1)$ normalization prefactor of $|C_0(P,P,P_m)|^2$.)

### 6.2 Exact Regularized Two-Point Function from the $(\mathsf{q},\mathsf{q}^{-1})$ Pair (R1)

In standard DSSYK ($0<\mathsf{q}<1$, Berkooz et al. arXiv:1811.02584, `\label{eq:2_point_function}`), a matter operator $M_{\Delta_+}$ of chord weight $\mathsf{q}^{\Delta_+}$ (i.e. $M_{\Delta_+} = \mathsf{q}^{\Delta_+\hat n_+}$ in the chord Hilbert space) has energy-basis matrix element ($\theta_j = \alpha_j/2$):
$$G_{\Delta_+}(\alpha_{1+},\alpha_{2+};\mathsf{q}) = \frac{(\mathsf{q}^{2\Delta_+};\mathsf{q})_\infty}{\bigl(\mathsf{q}^{\Delta_+}e^{\frac{i}{2}(\pm\alpha_{1+}\pm\alpha_{2+})};\mathsf{q}\bigr)_\infty}.$$
In the opposite-action $\mathsf{q}^{-1}$ partner ($Q = \mathsf{q}^{-1} = e^{+\hbar/2}>1$), the matter operator $M_{\Delta_-} = Q^{\Delta_-\hat n_-} = \mathsf{q}^{-\Delta_-\hat n_-}$ formally gives $G_{\Delta_-}(\alpha_{1-},\alpha_{2-};\mathsf{q}^{-1})$. Applying the Fock-space reorganization Eq. (6.3), $(z;\mathsf{q}^{-1})_\infty \to (\mathsf{q}z;\mathsf{q})_\infty^{-1}$, gives
$$G_{\Delta_-}^{\mathrm{R1}}(\alpha_{1-},\alpha_{2-};\mathsf{q}) = \frac{\bigl(\mathsf{q}^{1-\Delta_-}e^{\frac{i}{2}(\pm\alpha_{1-}\pm\alpha_{2-})};\mathsf{q}\bigr)_\infty}{(\mathsf{q}^{1-2\Delta_-};\mathsf{q})_\infty}.$$
**Exact $Q$-oscillator identification (continuous $q^{-1}$-Hermite Poisson kernel).** Setting $\alpha_{j-} = \pi + 2i\xi_j$ ($\xi_j\in\mathbb{R}$) and $t = \mathsf{q}^{-\Delta_-} = Q^{\Delta_-}$, we find the exact bilinear generating function (cf. Ismail & Masson 1994):
$$\sum_{n=0}^{\infty}\frac{t^n\,\mathsf{q}^{n(n+1)/2}}{(\mathsf{q};\mathsf{q})_n}\,h_n(\sinh\xi_1|\mathsf{q})\,h_n(\sinh\xi_2|\mathsf{q}) = \frac{(-t\mathsf{q}e^{\pm(\xi_1+\xi_2)};\mathsf{q})_\infty(+t\mathsf{q}e^{\pm(\xi_1-\xi_2)};\mathsf{q})_\infty}{(t^2\mathsf{q};\mathsf{q})_\infty} = G_{\Delta_-}^{\mathrm{R1}}(\pi+2i\xi_1,\pi+2i\xi_2;\mathsf{q}).$$
(Recall $\langle n|n\rangle = [n]_Q! = (Q-1)^{-n}\mathsf{q}^{-n(n+1)/2}(\mathsf{q};\mathsf{q})_n$, so $(Q-1)^n$ cancels exactly.) At $\mathsf{q}=0.35$, $\xi_1=0.4$, $\xi_2=-0.25$, $\Delta_-=-0.4$ ($t=\mathsf{q}^{0.4}$), partial-sum convergence (`poisson_kernel_conv`): $N=10\to 1.90\times 10^{-5}$; $N=20\to 1.50\times 10^{-9}$; $N=40\to 9.34\times 10^{-18}$; $N=80\to 1.98\times 10^{-31}$. The series also matches the bounded operator $Q^{-\Delta_-\hat n_-}$ ($t=\mathsf{q}^{+\Delta_-}$, $\Delta_-=0.4$) to $1.98\times 10^{-31}$ (`bounded_operator_rel_err`). For $Q^{+\Delta_-\hat n_-}$, the kernel has an exact simple pole at $\Delta_- = \frac{1}{2}$ (`(1;q)_inf = 0.0`), and for real $\Delta_- < \frac{1}{2}$ the numerator factor $(+t\mathsf{q}e^{\pm(\xi_1-\xi_2)};\mathsf{q})_\infty$ introduces real zeros and sign changes on $\xi_1\neq\xi_2$ (unlike $G_{\Delta_+}(\mathsf{q}) > 0$ everywhere on $[0,2\pi]^2$).

Pairing the two factors gives the explicit regularized $(\mathsf{q},\mathsf{q}^{-1})$ two-point function:
$$G_{\Delta_+,\Delta_-}^{(\mathsf{q},\mathsf{q}^{-1}),\mathrm{R1}}(\alpha_1,\alpha_2) = \frac{(\mathsf{q}^{2\Delta_+};\mathsf{q})_\infty}{(\mathsf{q}^{1-2\Delta_-};\mathsf{q})_\infty}\,\frac{\bigl(\mathsf{q}^{1-\Delta_-}e^{\frac{i}{2}(\pm\alpha_{1-}\pm\alpha_{2-})};\mathsf{q}\bigr)_\infty}{\bigl(\mathsf{q}^{\Delta_+}e^{\frac{i}{2}(\pm\alpha_{1+}\pm\alpha_{2+})};\mathsf{q}\bigr)_\infty}.$$

### 6.3 Exact Probe-Limit Mismatch and Comparison with $(\mathsf{q},\mathsf{q})$ and $\mathbb{V}$TFT

Setting $J=0$ ($\alpha_{j+}=\alpha_{j-}=\alpha_j$) and taking the probe limit $\alpha_{1,2} = \alpha \mp \frac{\hbar}{2}\tilde\omega$ ($\tilde\omega = \Delta M/(2\sqrt{E})$ fixed, $\alpha\in(0,2\pi)$ fixed, $\hbar\to 0^+$), we have $e^{\pm\frac{i}{2}(\alpha_1-\alpha_2)} = \mathsf{q}^{\pm i\tilde\omega}$ and $e^{\pm\frac{i}{2}(\alpha_1+\alpha_2)} = e^{\pm i\alpha}$. Using $\Gamma_{\mathsf{q}}(x) = (1-\mathsf{q})^{1-x}(\mathsf{q};\mathsf{q})_\infty/(\mathsf{q}^x;\mathsf{q})_\infty \to \Gamma(x)$, the normalized ratio converges to
$$\frac{G_{\Delta_+,\Delta_-}^{(\mathsf{q},\mathsf{q}^{-1}),\mathrm{R1}}(\alpha_1,\alpha_2)}{G_{\Delta_+,\Delta_-}^{(\mathsf{q},\mathsf{q}^{-1}),\mathrm{R1}}(\alpha,\alpha)} \xrightarrow{\hbar\to 0^+} \frac{\Gamma(\Delta_++i\tilde\omega)\Gamma(\Delta_+-i\tilde\omega)/\Gamma(\Delta_+)^2}{\Gamma(1-\Delta_-+i\tilde\omega)\Gamma(1-\Delta_--i\tilde\omega)/\Gamma(1-\Delta_-)^2}.$$
**Proof of irreconcilable mismatch for all $(\Delta_+,\Delta_-)\in\mathbb{C}^2$:**
- By Stirling's formula, $|\Gamma(a+i\tilde\omega)\Gamma(a-i\tilde\omega)| \sim 2\pi|\tilde\omega|^{2\operatorname{Re}a-1}e^{-\pi|\tilde\omega|}$ as $|\tilde\omega|\to\infty$. In the ratio above, the exponential factors $e^{-\pi|\tilde\omega|}$ **cancel identically**, leaving purely algebraic behavior $|\tilde\omega|^{2(\operatorname{Re}\Delta_++\operatorname{Re}\Delta_--1)}$. The bulk $\mathrm{KL}(-2,1)$ kernel $\Gamma(\frac{1}{2}+is_m\pm i\tilde\omega)\Gamma(\frac{1}{2}-is_m\pm i\tilde\omega) = 4\pi^2/[\cosh(\pi(s_m+\tilde\omega))\cosh(\pi(s_m-\tilde\omega))]$ decays exponentially as $e^{-2\pi|\tilde\omega|}$.
- **Principal series ($\Delta_+=\Delta_-=\frac{1}{2}+is_m$):** the ratio is a pure phase of **modulus $\equiv 1$** for all $\tilde\omega\in\mathbb{R}$, turning shadow quasinormal poles at $\tilde\omega = \pm i(\frac{1}{2}-is_m+k)$ into zeros.
- **Conjugate weights ($\Delta_+=\Delta_-^*=\frac{1}{2}+is_m$):** $1-\Delta_-=\Delta_+$, so the ratio cancels identically to **$1$**.
- **Complementary series ($\Delta_+=\Delta_-\in(0,1)$):** algebraic growth for $\Delta_+>1/2$, shadow poles turned into zeros, and identical collapse to $1$ at $\Delta_+=\Delta_-=1/2$ (vs. bulk $\pi^2/[2\cosh^2(\pi\tilde\omega)]$).
- **Bounded $Q$-oscillator operator ($Q^{-\Delta_-\hat n_-}$, i.e., $\Delta_-\to-\Delta_-$ in R1):** gives $\Gamma(\Delta_+\pm i\tilde\omega)/\Gamma(1+\Delta_-\pm i\tilde\omega)$, still scaling algebraically as $|\tilde\omega|^{2(\operatorname{Re}\Delta_+-\operatorname{Re}\Delta_--1)}$.
- **Real $q^{-1}$-Hermite spectrum ($\alpha_{j-}=\pi+2i\xi_j$, $\xi_1-\xi_2=\tilde s\in\mathbb{R}$):** produces $1/\Gamma(1-\Delta_-\pm\tilde s)$ (entire in $\tilde s$, growing like $\cosh(\pi\tilde\omega)$ if continued to $\tilde s=i\tilde\omega$).
- **Heavy-defect scaling ($\Delta_\pm = 2i\gamma_\pm/\hbar$, $\gamma_\pm\in(0,\pi)$):** $e^{\pm i\gamma_\pm}\mathsf{q}^{\pm i\tilde\omega}$ stays bounded away from $1$, eliminating all $O(1)$ quasinormal poles.

Numerical comparison (`results.json`, `pair_compare_wt_0p4_sm_0p6`, at $\alpha=1.5$, $s_m=0.6$, $\tilde\omega=0.4$; bulk reference $= 0.81323451$; $\Gamma$-ratio refs $= 2.20480526$ and $0.75384615$):

| $\hbar$ | $(\mathsf{q},\mathsf{q})$ `same_ps_re` | $(\mathsf{q},\mathsf{q}^{-1})$ `|opp_ps|` | `|opp_conj|` | `opp_real07` | `opp_bdd07` |
|---:|---:|---:|---:|---:|---:|
| 0.20 | 0.826351 | 1.0 | 1.0 | 2.204688 | 0.753947 |
| 0.10 | 0.819766 | 1.0 | 1.0 | 2.204776 | 0.753871 |
| 0.05 | 0.816494 | 1.0 | 1.0 | 2.204798 | 0.753852 |
| 0.02 | 0.814537 | 1.0 | 1.0 | 2.204804 | 0.753847 |
| $\hbar\to 0$ limit | **0.813235** | **1.0** | **1.0** | **2.204805** | **0.753846** |

**Elliptic theta-ratio remark (why no theta-regularized R2 rescue works for $G_{\Delta_-}$ without leaving $\mathsf{q}^{-1}$).** Using $\theta(z;\mathsf{q}) = (z;\mathsf{q})_\infty(\mathsf{q}/z;\mathsf{q})_\infty$, one has the exact algebraic identity (verified to $1.76\times 10^{-36}$ in `results.json`, `theta_tautology_rel_err`):
$$\frac{G_{\Delta_-}^{\mathrm{R1}}(\alpha_1,\alpha_2;\mathsf{q})}{\prod_{\sigma_1,\sigma_2=\pm}\theta\bigl(\mathsf{q}^{1-\Delta_-}e^{\frac{i}{2}(\sigma_1\alpha_1+\sigma_2\alpha_2)};\mathsf{q}\bigr)}\,(\mathsf{q}^{1-2\Delta_-};\mathsf{q})_\infty(\mathsf{q}^{2\Delta_-};\mathsf{q})_\infty = G_{\Delta_-}(\alpha_1,\alpha_2;\mathsf{q}).$$
Thus multiplying $G_{\Delta_-}^{\mathrm{R1}}$ by elliptic theta factors to restore the bulk poles simply *cancels* the $\mathsf{q}^{-1}$-reorganized numerator and replaces it by the standard same-sign $\mathsf{q}$ kernel $G_{\Delta_-}(\mathsf{q})$ — which, paired with $G_{\Delta_+}(\mathsf{q})$, is the same-sign $(\mathsf{q},\mathsf{q})$ theory (Narovlansky-Verlinde) whose probe limit converges directly to the bulk $\mathrm{SdS}_3$ / $\mathbb{V}$TFT result (column 2 of the table above).

**Why $\mathbb{V}$TFT avoids this contradiction.** In $\mathbb{V}$TFT, the two chiral factors of the three-point vertex are $C_0^{(b_+)}$ and $C_0^{(b_-)} = \overline{C_0^{(b_+)}}$ with $b_- = b_+^* = e^{-i\pi/4}\mathsf{b}$. The convergent $q$-Pochhammer base of the conjugate sector is $e^{-2\pi i b_-^2} = \overline{e^{2\pi i b_+^2}} = \overline{\mathsf{q}} = \mathsf{q}\in(0,1)$, **not** $e^{+2\pi i b_-^2} = \mathsf{q}^{-1}>1$. Thus the opposite sign of $\hbar$ in $\rho_{(-2,1)}(\alpha_+)\rho_{(+2,1)}(\alpha_-)$ encodes the opposite Dehn-twist integer $c=-2\to +2$ of the $\mathrm{KL}(-2,1)$ horizon state, *not* a $\mathsf{q}\to\mathsf{q}^{-1}$ inversion of the matter-chord oscillator algebra.

---

## 7. Reproduction Command

All numerical results, convergence tables, and assertions are reproduced on a single CPU thread by:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=./.tmp/PC-007987 python3 submission/PC-007987/verify_kl21.py
```
Runtime: ~3 minutes (pure Python + `mpmath` 1.3.0; exits with code `0` and writes `submission/PC-007987/results.json`).

---

## 8. Sources Opened and Read

- **arXiv:2606.26241v2** (v1 Jun 24, 2026; v2 Dec 24, 2026), A. Blommaert, D. Tietto, H. Verlinde, *An observer's quantization of 3d de Sitter* (`main_v2.tex`, `Refs.bib`).
- **arXiv:2609.19454** (Sep 16, 2026), B. Mühlmann, *Notes on de Sitter space* (`arxiv.tex`, DSSYK & $\mathrm{dS}_3$ section).
- **arXiv:2612.04480** (Dec 2, 2026), D. Kim, T. Marini, D. Tietto, H. Verlinde, J. Xu, *Diagrammatic rules for de Sitter worldline correlators: Some positive news for static patch observers* (`dS3-OTOC-HV3a.tex`, Secs. 3 & 4.3).
- **arXiv:2604.21014** (Apr 22, 2026), T. Marini, X.-L. Qi, H. Verlinde, *3D near-de Sitter gravity and the soft mode of DSSYK* (`main.tex`, Sec. 5 `towards_an_holographic_dictionary.tex`).
- **arXiv:2509.18462** (Sep 22, 2025), A. Blommaert, D. Tietto, H. Verlinde, *SYK collective field theory as complex Liouville gravity* (`main-final.tex`, Secs. 2.1, 4.2–4.4, 5).
- **arXiv:2406.09171** (Jun 14, 2024), D. Gaiotto, J. Teschner, *Schur Quantization and Complex Chern-Simons theory* (`Schur-afv2.tex`, inspected lines on $A_{\mathfrak{q}}$ and $q^{-1}$ relations).
- **arXiv:1112.5179** (Adv. Theor. Math. Phys. 17, 975–1076, 2013), T. Dimofte, D. Gaiotto, S. Gukov, *3-Manifolds and 3d Indices* (`indexbox.tex`, $\rho$-symmetry & Fock-space reorganization `\label{tetreorg}`).
- **arXiv:2304.13650** (Apr 2023), S. Collier, L. Eberhardt, M. Zhang, *Solving 3d Gravity with Virasoro TQFT* (`3dgravityv3.tex`, definitions of $C_0$, $\rho_0$, and Wilson-line bubble removal).
- **arXiv:1811.02584** (JHEP 03 (2019) 079), M. Berkooz, M. Isachenkov, V. Narovlansky, G. Torrents, *Towards a full solution of the large N double-scaled SYK model* (`Double_scaled_SYK.tex`, chord rules, `eq:T_eigenvectors`, `eq:2_point_function`).
- **arXiv:2501.01486** (Jan 2025), S. Collier, L. Eberhardt, B. Mühlmann, *A microscopic realization of $\mathrm{dS}_3$* (`3d_dS.tex`, canonical quantization & lens-space remark).
- **arXiv:2409.17246** (Sep 2024 / v2 Feb 2025), S. Collier, L. Eberhardt, B. Mühlmann, V. A. Rodriguez, *The complex Liouville string* (`letter_v2.tex`).
- **arXiv:2506.02109** (Jun 2025 / May 2026), V. Narovlansky, *Towards a microscopic description of de Sitter dynamics* (`main.tex`, introduction & shockwave section).

*(Standard background cited only by reference through the above texts, not directly opened: Narovlansky & Verlinde arXiv:2310.16994; Askey 1989 and Ismail & Masson 1994, Trans. AMS 346, 63–116 on continuous $q^{-1}$-Hermite polynomials.)*
