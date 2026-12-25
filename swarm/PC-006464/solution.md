# Relating Quantum Evolution in Different Internal Clocks in Standard Solvable Loop Quantum Cosmology

**Problem ID:** PC-006464  
**Verdict:** `result` (complete analytical construction, proofs, obstructions, and converged numerical verification for standard solvable LQC [sLQC] of flat FLRW + massless scalar field, across the decoupled sectors $\mathcal{L}_0^+, \mathcal{L}_2^+$ and the coupled sectors $\mathcal{L}_\varepsilon$, $\varepsilon \in (0,2)$).

---

## 1. Executive Summary and Main Theorems

Using the perspective-neutral / Page–Wootters / quantum-reduction framework of Höhn (`arXiv:1811.00611`) and Höhn–Smith–Lock (`arXiv:1912.00033`), we work in **standard solvable loop quantum cosmology (sLQC)** (Ashtekar–Corichi–Singh, `arXiv:0710.3565`) for spatially flat ($k=0$) FLRW cosmology minimally coupled to a free massless scalar field $\phi$, in units $\hbar = 1$ with $\kappa := \sqrt{12\pi G}$ (so $3\pi G = \kappa^2/4$) and dimensionless oriented volume variable $v := \nu/\lambda \in \mathcal{L}_\varepsilon := \{\varepsilon + 4n : n \in \mathbb{Z}\}$ ($\varepsilon \in [0,4)$, physical cell volume $V = 2\pi\gamma\ell_{\mathrm{Pl}}^2 \lambda |v|$, where $\lambda^2 = \Delta \ell_{\mathrm{Pl}}^2 = 4\sqrt{3}\pi\gamma\ell_{\mathrm{Pl}}^2$ is the standard corrected area gap yielding $\rho_{\mathrm{cr}} \approx 0.41\,\rho_{\mathrm{Pl}}$; note `arXiv:0710.3565` printed the pre-erratum $2\sqrt{3}\pi\gamma$ while still quoting $\rho_{\mathrm{cr}} = \sqrt{3}/(32\pi^2\gamma^3 G^2\hbar) \approx 0.41\,\rho_{\mathrm{Pl}}$).

We obtain the following exact results:

1. **Exact spectral solution and $\bar k$-space volume operator (Theorem 1):**  
   On the positive-semidefinite constraint $\hat C_H = \hat p_\phi^2 - \hat\Theta^{(\varepsilon)} = 0$ (from `arXiv:0710.3565` Eq. (hc4) with $|\nu|$ and $|\nu \pm 2\lambda|$), the parity-invariant sectors $\mathcal{L}_0$ ($\varepsilon=0$) and $\mathcal{L}_2$ ($\varepsilon=2$) decouple into $\mathcal{L}_\varepsilon^+ \sqcup \mathcal{L}_\varepsilon^-$ with simple continuous spectrum $\sigma(\hat\Theta^{(\varepsilon)}) = [0,\infty)$ on $\mathcal{H}_{\mathrm{kin}}^{(\varepsilon)} = \ell^2(\mathcal{L}_\varepsilon^+, |v|^{-1}) \otimes L^2(\mathbb{R}_\phi)$ (unitarily $\ell^2(\mathcal{L}_\varepsilon^+) \otimes L^2(\mathbb{R}_\phi)$ via $\Phi(v) = v^{-1/2}\tilde\Psi(v)$). We derive the **exact closed-form orthonormal generalized eigenfunctions** $g^{(\varepsilon)}_{\bar k}(v)$ ($\hat\Theta^{(\varepsilon)} g^{(\varepsilon)}_{\bar k} = \kappa^2 \bar k^2 g^{(\varepsilon)}_{\bar k}$, $\bar k > 0$) via the elementary integral $R_m(\bar k) = \int_{-1}^1 t^{m-1}((1-t)/(1+t))^{i\bar k}\,dt$ ($m=v/2$) and an explicit 3-term polynomial recurrence $P_n^{(\varepsilon)}(\bar k^2)$. Via a Cauchy upper-half-disk contour proof, we prove for **all** $v \in \mathcal{L}_\varepsilon^+$ that the unitary transform $c(\bar k) = \sum_v g^{(\varepsilon)}_{\bar k}(v)\Phi(v)$ intertwines $\hat\Theta^{(\varepsilon)} \leftrightarrow \kappa^2\bar k^2$ and the discrete volume operator $\hat v \leftrightarrow \hat D^{(\varepsilon)}_{\bar k} = \sqrt{\bar k}(T_{+i}+T_{-i})\sqrt{\bar k}$ (matching the `arXiv:0710.3565` Eq. (ops2) operator $\frac{2}{\kappa}\sqrt{\hat p_\phi}\cosh(\kappa\hat x)\sqrt{\hat p_\phi}$), with $\mathcal{L}_0^+$ and $\mathcal{L}_2^+$ realizing **distinct self-adjoint extensions** (odd $\eta=-1$ vs even $\eta=+1$ parity across $\bar k=0$). We also note that replacing $|\nu\pm 2\lambda|$ by $\nu\pm 2\lambda$ (as in `arXiv:0710.3565` Eq. (hc5), which that paper explicitly restricts to $\varepsilon=0$) agrees with Eq. (hc4) only for $\varepsilon\in\{0,2\}$; applied naively to $\varepsilon\in(0,2)$, it is non-symmetric in $\ell^2(|v|^{-1})$ and its symmetrized quadratic form has negative eigenvalues (explicitly $-0.003469$ on $\mathcal{L}_1$ at truncation $M=50$).

2. **Clock-neutral $\mathcal{H}_{\mathrm{phys}}^{(\varepsilon)}$, exact $\phi$-clock reduction, and $v$-clock reductions/obstructions (Theorem 2):**  
   - **$\phi$-clock:** Exact trivialization $\mathcal{T}_{\phi\pm}$ and Newton–Wigner reduction $\mathcal{R}_{\phi\pm}(\phi) = \sqrt{2\pi}\langle\phi|\theta(\mp\hat p_\phi)(2\sqrt{\hat\Theta_\Phi})^{1/2}$ give unitary evolution $e^{\mp i\sqrt{\hat\Theta_\Phi}\phi}$ on $\mathcal{H}_\pm^{v(\phi)} = \ell^2(\mathcal{L}_\varepsilon^+)$ (for $\varepsilon\in\{0,2\}$; $\ell^2(\mathcal{L}_\varepsilon)$ for $\varepsilon\in(0,2)$), with normalized conditional probability $P_\phi(v\mid\phi) = |\psi_\phi(v;\phi)|^2$, $\sum_v P_\phi(v\mid\phi) = 1$.
   - **$v$-clock (no direct WDW-type reduction):** Unlike Wheeler–DeWitt (`arXiv:1811.00611`), a direct Höhn-style trivialization $\mathcal{T}_v$ onto orthogonal expanding/contracting subspaces **does not exist**, due to four rigorous obstructions: (i) $\hat v$ has discrete half-bounded spectrum $\mathcal{L}_\varepsilon^+$ (no conjugate self-adjoint $\hat p_v$, and $\hat\Theta_\Phi$ is a second-order difference operator with $v$-dependent coefficients that does not factorize globally); (ii) the expanding and contracting branches are **not superselected** (for $\varepsilon\in\{0,2\}$, $\hat\Theta_\Phi$ has multiplicity 1, so every physical state is a coherent equal-weight superposition of contracting and expanding waves locked by a unique reflection phase $S_\varepsilon(\bar k)$); (iii) **direct conditioning** $\mathcal{R}_v(v) = \sqrt{\frac{\pi\kappa v\,\hat p_\phi}{2}}\langle v|$ is **not isometric**, **not bounded below** (because $g^{(\varepsilon)}_{\bar k}(v)$ vanishes at $n-1$ simple positive zeros in $\bar k^2$ for $\mathcal{L}_0^+$ at $v=4n$, and $n$ for $\mathcal{L}_2^+$ at $v=4n+2$, plus exponential suppression for $v < 2\bar k$), and its norm $\frac{\kappa v}{8}D_\varepsilon(v)$ oscillates around $1$ (dropping to $0$ as $v \ll 2\langle\bar k\rangle$); and (iv) **exact Jost-branch states** $h^{\mathrm{in/out}}_{\bar k}(v)$ diverge exponentially inside the bounce region $v \lesssim 2\bar k$, cancelling only in their coherent physical sum.
   - **Exact asymptotic branch-reduced $v$-clock & unitary switch map:** On the asymptotic contracting ($\mathcal{B}_{\mathrm{con}}$) and expanding ($\mathcal{B}_{\mathrm{exp}}$) branches, we construct the unitary branch-reduced Hilbert spaces $\mathcal{H}_{\mathrm{con}}^{\phi(v)}, \mathcal{H}_{\mathrm{exp}}^{\phi(v)} \simeq L^2(\mathbb{R}_+, d\bar k)$ (and $L^2(\mathbb{R}_+, d\bar k; \mathbb{C}^2)$ for $\varepsilon\in(0,2)$), with discrete-step evolution $\psi_{\mathrm{exp}}(\bar k; v+4) = e^{-i\bar k \ln((v+4)/v)}\psi_{\mathrm{exp}}(\bar k; v)$, linked to $\mathcal{H}_-^{v(\phi)}$ ($p_\phi = +\kappa\bar k > 0$) by the **exact unitary switch maps**
     $$\hat{\mathcal{S}}_{\phi_-\to v_{\mathrm{con}}}: c(\bar k) \longmapsto e^{-i\delta_\varepsilon(\bar k)} c(\bar k), \qquad \hat{\mathcal{S}}_{\phi_-\to v_{\mathrm{exp}}}: c(\bar k) \longmapsto e^{+i\delta_\varepsilon(\bar k)} c(\bar k),$$
     with **exact bounce scattering map** $\hat{\mathcal{S}}_{v_{\mathrm{con}}\to v_{\mathrm{exp}}} = S_\varepsilon(\bar k) = e^{+2i\delta_\varepsilon(\bar k)}$:
     $$S_0(\bar k) = -\frac{\Gamma(1+i\bar k)}{\Gamma(1-i\bar k)} \quad (\mathcal{L}_0^+), \qquad S_2(\bar k) = +\frac{\Gamma(1+i\bar k)}{\Gamma(1-i\bar k)} \quad (\mathcal{L}_2^+).$$
     For $\varepsilon\in(0,2)$ (standard sLQC Eq. (hc4)), $\hat\Theta^{(\varepsilon)}$ has multiplicity 2 and the bounce is a **$2\times 2$ unitary scattering matrix** $S^{(\varepsilon)}(\bar k) \in U(2)$ mixing positive and negative triad orientations $v > 0 \leftrightarrow v < 0$, with tunneling probability $T^{(\varepsilon)}(\bar k) = |S_{+-}^{(\varepsilon)}(\bar k)|^2 > 0$ obeying $T^{(\varepsilon)}(\bar k) \to 1$ as $\bar k \to 0$ and WKB suppression $T^{(\varepsilon)}(\bar k) \sim O(e^{-2\pi\bar k})$ as $\bar k \to \infty$ ($T^{(1)}(\bar k)e^{2\pi\bar k} \to 4.118$ by $\bar k = 3.0$).
   - **POVM non-uniqueness:** Following `arXiv:1912.00033`, the covariant clock POVM for $-\hat\Theta_\Phi$ tracks harmonic time $s$ (not volume $v$), while the covariant POVM for $\sqrt{\hat\Theta_\Phi} = \kappa\bar k$ gives non-orthogonal states $\langle \bar k|\alpha\rangle_{\mathrm{cov}} = (2\pi)^{-1/2} e^{\pm i\bar k\alpha + ig(\bar k)}$ with phase freedom $g(\bar k)$ selecting $\mathcal{B}_{\mathrm{exp}}$ ($g = -\delta_\varepsilon$) or $\mathcal{B}_{\mathrm{con}}$ ($g = +\delta_\varepsilon$).

3. **Joint $(v,\phi)$ probabilities — Exact Verdict (Theorem 3):**  
   **NO in general; YES only asymptotically as $v\to\infty$** (at fixed $\kappa\phi \mp \ln v$):
   $$\lim_{\substack{v\to\infty \\ \kappa\phi - \ln v = u}} \frac{\kappa v}{4}\, P_\phi(v\mid\phi) = P_{v,\mathrm{exp}}(\phi\mid v) = \frac{\kappa}{2\pi}\left|\int_0^\infty d\bar k\, e^{+i\delta_\varepsilon(\bar k)} c(\bar k) e^{i\bar k u}\right|^2.$$
   Every finite-$v$ comparison fails as follows:
   - **Naive Page–Wootters** $P_{v,\mathrm{PW}}(\phi\mid v)$ (from $\langle v|\psi\rangle_{\mathrm{phys}}$) disagrees with $P_\phi(v\mid\phi)$ **even at $v\to\infty$** by the spectral factor $\bar k^{-1/2}$ ($3.45\times 10^{-2}$ persistent difference at $v=1600$ for $\bar k_0=15,\sigma=3$).
   - **Flux/Newton–Wigner-weighted $v$-clock** $P_{v,\mathrm{NW}}(\phi\mid v) = P_\phi(v\mid\phi)/D_\varepsilon(v)$ satisfies the **exact cross-ratio identity** $\mathrm{CR}(P_{v,\mathrm{NW}}) \equiv \mathrm{CR}(P_\phi)$ for all $(v_1,v_2,\phi_1,\phi_2)$, i.e. identical $\phi$-shape at each fixed $v$, **but** its $v$-marginal $D_\varepsilon(v) = \int_{-\infty}^\infty d\phi\, P_\phi(v\mid\phi)$ deviates from the classical two-branch Jacobian $8/(\kappa v)$ due to branch interference, the effective-bounce Jacobian $(1-4\bar k^2/v^2)^{-1/2}$, and lattice terms.
   - **Unitary branch-reduced $v$-clock** $P_{v,\mathrm{exp}}(\phi\mid v)$ vs $\frac{\kappa v}{4} P_\phi(v\mid\phi)$ in the monotonic expanding region differs strictly at **every** finite $v$ by three mechanisms:
     1. *Branch interference* (strictly nonzero on every open $\phi$-interval by Hardy-space analyticity; $O(1)$ modulation even at $v=200 \approx 6.7\,v_B$ for narrow-$p_\phi$ states and opposite-phase between $\mathcal{L}_0^+$ and $\mathcal{L}_2^+$ because $S_0 = -S_2$; $O(1)$ in cat-bounce overlaps).
     2. *Curvature + lattice corrections*, given **exactly** by our Jost expansion
        $$h^{\mathrm{out}}_{\bar k}(v) = \sqrt{\frac{2}{\pi v}}\, v^{-i\bar k}\left[1 + \frac{i\bar k(\bar k-i)(\bar k-2i)}{3v^2} - \frac{\bar k(\bar k-i)(\bar k-2i)(\bar k-3i)(\bar k-4i)(5\bar k-7i)}{90v^4} + O(v^{-6})\right],$$
        whose squared modulus gives $1 + \frac{2\bar k^2}{v^2} + \frac{6\bar k^4 - 10\bar k^2}{v^4} + O(v^{-6})$ (matching the effective LQC Jacobian $(1-\rho/\rho_{\mathrm{cr}})^{-1/2}$ with $\rho/\rho_{\mathrm{cr}} = 4\bar k^2/v^2$, plus pure quantum lattice terms $-10\bar k^2/v^4$), and whose phase gives $-\bar k\ln v + \frac{\bar k^3 - 2\bar k}{3v^2} + \frac{3\bar k^5/10 - 29\bar k^3/6 + 28\bar k/15}{v^4} + O(v^{-6})$ (matching the effective bounce trajectory $\kappa\phi = \operatorname{arccosh}(v/2\bar k)$ plus pure lattice terms $-2\bar k/(3v^2)$).
     3. *Bounce evanescence* for $v \lesssim 2\bar k_0$ ($P_\phi$ decays exponentially; $P_{v,\mathrm{exp}}$ stays normalized to $1$).
   - **Covariant asymptotic log-volume POVM** $P_\phi^{\mathrm{cov,exp}}(\alpha\mid\phi)$ agrees **identically** with $\kappa^{-1}P_{\alpha,\mathrm{exp}}(\phi\mid\alpha)$ on all of $\mathbb{R}^2$, at the cost of replacing the orthogonal discrete PVM $\{|v\rangle\langle v|\}$ by a non-orthogonal Hardy-space POVM.

4. **Does the bounce depend on the choice of clock?**  
   - **Within the perspective-neutral theory** ($\mathcal{H}_{\mathrm{phys}}^{(\varepsilon)}$ plus its reduction/switch maps): **NO** — the bounce is clock-independent, appearing as $\langle\hat v(\phi)\rangle = v_+ e^{\kappa\phi} + v_- e^{-\kappa\phi} \ge 2\bar k$ in the $\phi$-clock, as evanescent decay for $v \lesssim 2\bar k$ in $\mathcal{R}_v(v)$, and as the unitary scattering map $S_\varepsilon(\bar k)$ (or $S^{(\varepsilon)}(\bar k) \in U(2)$) connecting $\mathcal{H}_{\mathrm{con}}^{\phi(v)} \to \mathcal{H}_{\mathrm{exp}}^{\phi(v)}$ in the branch-reduced $v$-clock.
   - **If quantized/reduced separately in a single monotonic $v$-branch** (dropping $\mathcal{H}_{\mathrm{phys}}^{(\varepsilon)}$ and $S_\varepsilon$): **YES, the bounce disappears** — states propagate unitarily in $\ln v$ straight to the minimal lattice site ($v=4$ or $2$, or $v\to 0$ continuously) at finite $\phi$ with probability $1$ and no reflection, mirroring the WDW clock dependence reported in `arXiv:2005.05357` and `arXiv:2109.02660`.

---

## 2. Exact sLQC Model, Superselection Sectors, and Subtlety in Eq. (hc5)

Following `arXiv:0710.3565` (Secs. 2–3), set $\hbar = 1$, $\kappa := \sqrt{12\pi G}$, and $v := \nu/\lambda$, $\bar b := \lambda b$, so $[\hat{\bar b}, \hat v] = 2i$, $\langle \bar b | v \rangle = e^{iv\bar b/2}$, and $\widehat{e^{i\bar b}}|v\rangle = |v+2\rangle$. On $\mathcal{H}_{\mathrm{grav}}^{\mathrm{kin}} = \ell^2(\mathcal{L}_\varepsilon, |v|^{-1})$ with $\mathcal{L}_\varepsilon = \{\varepsilon + 4n : n\in\mathbb{Z}\}$, $\varepsilon \in [0,4)$, the sLQC constraint (Eq. (hc4) of `arXiv:0710.3565`, lapse $N = a^3$) is
$$\hat C_H = \hat p_\phi^2 - \hat\Theta^{(\varepsilon)} = 0, \qquad \hat\Theta^{(\varepsilon)} := \frac{\kappa^2}{4}\, |\hat v|\,\sin\hat{\bar b}\,|\hat v|\,\sin\hat{\bar b}.$$
Explicitly, on $\tilde\Psi(v)$,
$$(\hat\Theta^{(\varepsilon)}\tilde\Psi)(v) = -\frac{\kappa^2}{16}\,|v|\Big[|v+2|\tilde\Psi(v+4) - (|v+2|+|v-2|)\tilde\Psi(v) + |v-2|\tilde\Psi(v-4)\Big].$$
Under the unitary rescaling $\Phi(v) := |v|^{-1/2}\tilde\Psi(v)$ to the standard unweighted space $\ell^2(\mathcal{L}_\varepsilon \setminus \{0\})$ with orthonormal basis $|v\rangle$ ($\langle v|v'\rangle = \delta_{v,v'}$), this becomes the manifestly symmetric, positive-semidefinite tridiagonal operator
$$(\hat\Theta_\Phi^{(\varepsilon)}\Phi)(v) = -\frac{\kappa^2}{16}|v|^{1/2}\Big[|v+2|\,|v+4|^{1/2}\Phi(v+4) - (|v+2|+|v-2|)|v|^{1/2}\Phi(v) + |v-2|\,|v-4|^{1/2}\Phi(v-4)\Big].$$
*(Remark on equivalence with lapse $N=1$:* $\hat C_{N=1} = |\hat v|^{-1/2}(\hat p_\phi^2 - \hat\Theta_\Phi^{(\varepsilon)})|\hat v|^{-1/2}$ is symmetric on the unweighted Bohr space $\ell^2(\mathcal{L}_\varepsilon)$, and group averaging $\delta(\hat C_{N=1}) = |\hat v|^{1/2}\delta(\hat p_\phi^2 - \hat\Theta_\Phi^{(\varepsilon)})|\hat v|^{1/2}$ yields the exact same physical states $\tilde\Psi_{\mathrm{phys}}(v) = |v|^{1/2}\Phi_{\mathrm{phys}}(v)$ and physical inner product.)

**Superselection sector decomposition under parity $\Pi: v \mapsto -v$:**
- **$\varepsilon = 0$ ($\mathcal{L}_0$):** The state $v=0$ has infinite weight $|v|^{-1}$ and decouples completely (and $(\hat\Theta^{(0)}\tilde\Psi)(0)=0$). Thus $\mathcal{L}_0 \setminus \{0\} = \mathcal{L}_0^+ \sqcup \mathcal{L}_0^-$ decouples into two identical halves $\mathcal{L}_0^\pm = \{\pm 4n : n \in \mathbb{Z}_{\ge 1}\}$. $\Pi$-symmetric states ($\tilde\Psi(-v)=\tilde\Psi(v)$) are uniquely determined by their restriction to $\mathcal{L}_0^+$.
- **$\varepsilon = 2$ ($\mathcal{L}_2$):** At $v = \pm 2$, the link coefficient $|v \mp 2| = 0$ vanishes identically, so $\mathcal{L}_2 = \mathcal{L}_2^+ \sqcup \mathcal{L}_2^-$ decouples into $\mathcal{L}_2^\pm = \{\pm(4n+2) : n \in \mathbb{Z}_{\ge 0}\}$. $\Pi$-symmetric states are uniquely determined by their restriction to $\mathcal{L}_2^+$.
- **$\varepsilon \in (0, 2)$ (and symmetrically $4-\varepsilon \in (2,4)$):** $\Pi$ maps $\mathcal{L}_\varepsilon$ bijectively onto the *disjoint* lattice $\mathcal{L}_{4-\varepsilon}$, so $\Pi$-symmetry places **no** restriction inside $\mathcal{L}_\varepsilon$. Crucially, $\mathcal{L}_\varepsilon^+$ and $\mathcal{L}_\varepsilon^-$ **do not decouple**: the link $v=\varepsilon \leftrightarrow v=\varepsilon-4$ has nonzero weight $|v-2| = 2-\varepsilon > 0$. Moreover, $\{|v| : v\in\mathcal{L}_\varepsilon\}$ is non-degenerate (e.g. for $\varepsilon=1$, $|v|$ takes every positive odd integer once, alternating $+1, -3, +5, -7, \dots$).

**Remark on Eq. (hc5) of `arXiv:0710.3565`:** Note that `arXiv:0710.3565` explicitly restricts Eq. (hc5) to $\varepsilon = 0$ (and also omits a minus sign before $3\pi G$ in Eq. (hc4) relative to $\partial_\phi^2\tilde\Psi = -\hat\Theta\tilde\Psi$, restored in Eq. (hc7); our $\hat\Theta^{(\varepsilon)} \ge 0$ satisfies $\partial_\phi^2\tilde\Psi = -\hat\Theta^{(\varepsilon)}\tilde\Psi$). Replacing $|\nu|$ and $|\nu\pm 2\lambda|$ by $\nu$ and $\nu\pm 2\lambda$ agrees with $\hat\Theta^{(\varepsilon)}$ *only* on $\mathcal{L}_0^\pm$ and $\mathcal{L}_2^\pm$ (where $v$ and $v\pm 2$ never change sign across any nonzero link). Applied naively to $\varepsilon\in(0,2)$, the crossing term $(\varepsilon-2) < 0$ renders the operator non-symmetric in $\ell^2(|v|^{-1})$ (with asymmetry $(2-\varepsilon)/8$) and gives a symmetrized boundary deficit $-(2-\varepsilon)/16$, so the infimum of its symmetrized quadratic form on infinite $\mathcal{L}_\varepsilon$ is strictly negative for all $\varepsilon\in(0,2)$; on $\mathcal{L}_1$ at truncation $M=50$ we obtain $\lambda_{\min} = -0.003469$.

---

## 3. Exact Eigenfunctions and $\bar k$-Space Volume Operator (Proof of Theorem 1)

On $\mathcal{L}_0^+$ ($v=4n, n\ge 1$) and $\mathcal{L}_2^+$ ($v=4n+2, n\ge 0$), write $\tilde\chi(v) = \frac{1}{\pi v}\tilde\Psi(v)$ and $\chi(u) = \sum_v e^{ivu/2}\tilde\chi(v)$ for $u = \bar b \in (0,\pi)$. Setting $s = \kappa x = \ln\tan(u/2) \in (-\infty,\infty)$, we have $du = \operatorname{sech} s\,ds$, $\sin u = \operatorname{sech} s$, and $\hat\Theta^{(\varepsilon)}\tilde\Psi = \kappa^2\bar k^2\tilde\Psi$ transforms to $-\partial_s^2\chi = \bar k^2\chi$. Parity $\tilde\Psi(-v) = \tilde\Psi(v)$ enforces $\chi(\pi-u) = -\chi(u)$ ($s\mapsto -s$), giving:
- For $\mathcal{L}_0^+$ ($m = v/2 = 2n$ even): $\chi^{(0)}_{\bar k}(u) \propto \sin(\bar k s)$, with Fourier integral
  $$I_0(n,\bar k) := \int_0^\pi du\,\sin(2nu)\sin\!\big(\bar k\ln\tan\tfrac{u}{2}\big) = -\frac{\pi\bar k^2}{\sinh(\pi\bar k/2)}\,P^{(0)}_n(\bar k^2),$$
  where $P^{(0)}_0 = 0, P^{(0)}_1 = 1$, and $(2j+1)P^{(0)}_{j+1} = (4j - 2\bar k^2/j)P^{(0)}_j - (2j-1)P^{(0)}_{j-1}$.
- For $\mathcal{L}_2^+$ ($m = v/2 = 2n+1$ odd): $\chi^{(2)}_{\bar k}(u) \propto \cos(\bar k s)$, with Fourier integral
  $$I_2(n,\bar k) := \int_0^\pi du\,\sin((2n+1)u)\cos\!\big(\bar k\ln\tan\tfrac{u}{2}\big) = +\frac{\pi\bar k}{\sinh(\pi\bar k/2)}\,P^{(2)}_n(\bar k^2),$$
  where $e_0 = 2$, $(v+2)e_{j+1} = (2v - 16\bar k^2/v)e_j - (v-2)e_{j-1}$ ($v=4j+2$), and $P^{(2)}_j = e_j/(4j+2)$.

**Lemma (Cauchy upper-half-disk identity, all $m \in \mathbb{Z}_{\ge 1}$).**  
Integrate $f_m(z) = z^{m-1}\big(\frac{z-1}{z+1}\big)^{i\bar k}$ (principal branch on $\operatorname{Im} z > 0$) around the upper half unit disk ($z = e^{iu}$, $u\in(0,\pi)$, and $z = t\in(-1,1)$). Inside the contour $f_m$ is holomorphic (the branch points lie at $z=\pm 1$, where $|f_m(z)|$ is bounded for real $\bar k$). On the arc, $\frac{z-1}{z+1} = e^{i\pi/2}\tan\frac{u}{2}$; on the diameter approached from $\operatorname{Im} z > 0$, $\frac{t-1}{t+1} = e^{i\pi}\frac{1-t}{1+t}$. Cauchy's theorem yields
$$i\int_0^\pi du\, e^{imu} e^{i\bar k s(u)} = -e^{-\pi\bar k/2} R_m(\bar k), \qquad R_m(\bar k) := \int_{-1}^1 dt\, t^{m-1}\!\left(\frac{1-t}{1+t}\right)^{i\bar k}.$$
Since $t\mapsto -t$ gives $R_m(-\bar k) = (-1)^{m-1}R_m(\bar k)$, define $\tilde R_m(\bar k) := -\operatorname{Im} R_m(\bar k)$ (odd in $\bar k$) for even $m=2n$ and $\tilde R_m(\bar k) := \operatorname{Re} R_m(\bar k)$ (even in $\bar k$) for odd $m=2n+1$. Taking real/imaginary parts and combining with $\bar k \mapsto -\bar k$ gives:
- Even $m=2n$: $A_n(\bar k) := \int_0^\pi \cos(2nu)\cos(\bar k s)\,du = -\sinh(\tfrac{\pi\bar k}{2})\tilde R_{2n}(\bar k)$ and $I_0(n,\bar k) = -\cosh(\tfrac{\pi\bar k}{2})\tilde R_{2n}(\bar k)$, hence **$A_n(\bar k) = +\tanh(\tfrac{\pi\bar k}{2})\,I_0(n,\bar k)$**.
- Odd $m=2n+1$: $B^{(2)}_n(\bar k) := \int_0^\pi \cos(mu)\sin(\bar k s)\,du = -\sinh(\tfrac{\pi\bar k}{2})\tilde R_m(\bar k)$ and $I_2(n,\bar k) = +\cosh(\tfrac{\pi\bar k}{2})\tilde R_m(\bar k)$, hence **$B^{(2)}_n(\bar k) = -\tanh(\tfrac{\pi\bar k}{2})\,I_2(n,\bar k)$**.

Explicitly, $R_1(\bar k) = \frac{2\pi\bar k}{\sinh(\pi\bar k)}$ and $\operatorname{Im} R_2(\bar k) = -\frac{2\pi\bar k^2}{\sinh(\pi\bar k)}$. In 50-digit `mpmath` quadrature, this Cauchy identity holds to $8.35\times 10^{-53}$ for $m=1,\dots,6$.

**Proof of the exact $\bar k$-space volume equation $\hat D_{\bar k} f^{(\varepsilon)}_{\bar k}(v) = v\,f^{(\varepsilon)}_{\bar k}(v)$.**  
Since $\sin(mu) = O(e^{-|s|})$ and $\sin(mu)\operatorname{sech} s = O(e^{-2|s|})$ as $s\to\pm\infty$, $I_0$ and $I_2$ are holomorphic in $|\operatorname{Im}\bar k| < 2$ and $\bar k\mapsto \bar k\pm i$ multiplies the integrand by $e^{\mp s}$, whose average is $\cosh s = (\sin u)^{-1} = du^{-1}ds$. For even $m=2n$, integrating by parts (vanishing boundary terms since $\sin(2nu)=O(e^{-|s|})$):
$$\frac{I_0(n,\bar k+i)+I_0(n,\bar k-i)}{2} = \int_{-\infty}^\infty ds\,\sin(2nu)\sin(\bar k s) = \frac{2n}{\bar k}\int_{-\infty}^\infty ds\,\frac{\cos(2nu)}{\cosh s}\cos(\bar k s) = \frac{2n}{\bar k}A_n(\bar k) = \frac{2n\tanh(\pi\bar k/2)}{\bar k}I_0(n,\bar k).$$
For odd $m=2n+1$, the same integration by parts gives $\frac{1}{2}[I_2(n,\bar k+i)+I_2(n,\bar k-i)] = -\frac{m}{\bar k}B^{(2)}_n(\bar k) = +\frac{m\tanh(\pi\bar k/2)}{\bar k}I_2(n,\bar k)$. Substituting $I_\varepsilon = \mp\cosh(\pi\bar k/2)\tilde R_m$ and using $\cosh(\pi(\bar k\pm i)/2) = \pm i\sinh(\pi\bar k/2)$ yields for **all** $m = v/2 \ge 1$:
$$i\big[\tilde R_m(\bar k+i) - \tilde R_m(\bar k-i)\big] = \frac{2m}{\bar k}\tilde R_m(\bar k) = \frac{v}{\bar k}\tilde R_m(\bar k).$$
Define $f^{(\varepsilon)}_{\bar k}(v) := \sqrt{\frac{\sinh(\pi\bar k)}{2\pi^2\bar k}}\,v\,\tilde R_{v/2}(\bar k)$ and $g^{(\varepsilon)}_{\bar k}(v) := v^{-1/2}f^{(\varepsilon)}_{\bar k}(v)$:
$$g^{(0)}_{\bar k}(4n) = 4\sqrt{\frac{2\bar k^3}{4n\sinh(\pi\bar k)}}\,P^{(0)}_n(\bar k^2), \qquad g^{(2)}_{\bar k}(4n+2) = \sqrt{\frac{2(4n+2)\bar k}{\sinh(\pi\bar k)}}\,P^{(2)}_n(\bar k^2).$$
Using the continuous branch $\sqrt{\sinh(\pi(\bar k\pm i))} = \pm i\sqrt{\sinh(\pi\bar k)}$ (since $\operatorname{Im}\sinh(\pi(\bar k+iy)) = \cosh(\pi\bar k)\sin(\pi y)$ has sign $\pm$ on $y\in(0,1)$ / $(-1,0)$), the finite-difference operator $\hat D_{\bar k} := \sqrt{\bar k}(T_{+i} + T_{-i})\sqrt{\bar k}$ (where $(T_{\pm i}f)(\bar k) = f(\bar k\pm i)$) satisfies
$$(\hat D_{\bar k} f^{(\varepsilon)}_{\bar k}(v)) = \sqrt{\bar k\sinh(\pi\bar k)}\,\frac{v}{\sqrt{2\pi^2}}\,i\big[\tilde R_{v/2}(\bar k+i)-\tilde R_{v/2}(\bar k-i)\big] = v\,f^{(\varepsilon)}_{\bar k}(v) \qquad \forall\, v \in \mathcal{L}_\varepsilon^+.$$
Note that $\hat D_{\bar k}$ is identically the $\bar k$-representation of `arXiv:0710.3565` Eq. (ops2): for $F(x) = (2\pi)^{-1/2}\int_0^\infty dk\,\hat F(k)e^{ikx}$ with $c(\bar k) := \kappa\sqrt{2\bar k}\,\hat F(\kappa\bar k)$, the inner product is $(F_1, F_2)_{\mathrm{ACS}} = -2i\int_{-\infty}^\infty dx\,\bar F_1\partial_x F_2 = \int_0^\infty d\bar k\,\overline{c_1(\bar k)}c_2(\bar k)$, and on the diagonal $F_1 = F_2$ (for parity-matched $c(-\bar k) = \eta c(\bar k)$, so the vertical contour segment on $[-i,0]$ cancels when shifting $\bar k \mapsto \bar k \pm i$)
$$\langle F, \hat v F\rangle_{\mathrm{ACS}} = \frac{4}{\kappa}\int_{-\infty}^\infty dx\,|\partial_x F|^2\cosh(\kappa x) = 2\operatorname{Re}\int_0^\infty d\bar k\,\sqrt{\bar k(\bar k+i)}\,\overline{c(\bar k)}\,c(\bar k+i) = \langle c, \hat D_{\bar k}^{(\varepsilon)} c\rangle_{L^2(\mathbb{R}_+)}.$$

**Normalization and completeness:** From $R_1, R_2$ and the large-$v$ Mellin asymptotics below, the weight $\frac{2\bar k^3}{\sinh(\pi\bar k)}$ ($\mathcal{L}_0^+$) and $\frac{2\bar k}{\sinh(\pi\bar k)}$ ($\mathcal{L}_2^+$) give the exact orthonormal spectral resolution on $\ell^2(\mathcal{L}_\varepsilon^+)$:
$$\sum_{v\in\mathcal{L}_\varepsilon^+} g^{(\varepsilon)}_{\bar k}(v) g^{(\varepsilon)}_{\bar k'}(v) = \delta(\bar k - \bar k'), \qquad \int_0^\infty d\bar k\, g^{(\varepsilon)}_{\bar k}(v) g^{(\varepsilon)}_{\bar k}(v') = \delta_{v,v'}.$$
*(Direct check for minimal volumes:* $\int_0^\infty d\bar k\,|g^{(0)}_{\bar k}(4)|^2 = \int_0^\infty \frac{8\bar k^3}{\sinh(\pi\bar k)}d\bar k = 1$ and $\int_0^\infty d\bar k\,|g^{(2)}_{\bar k}(2)|^2 = \int_0^\infty \frac{4\bar k}{\sinh(\pi\bar k)}d\bar k = 1$; numerically the full matrix error over $v,v'\le 16$ is $6.66\times 10^{-16}$ for $\mathcal{L}_0^+$ and $4.44\times 10^{-16}$ for $\mathcal{L}_2^+$.)

**Remark (Distinct self-adjoint extensions $\hat D_{\bar k}^{(0)}$ vs $\hat D_{\bar k}^{(2)}$ and the bounce law):**  
Since $g^{(0)}_{\bar k}(v)$ is **odd** in $\bar k$ ($O(\bar k)$ as $\bar k\to 0$) while $g^{(2)}_{\bar k}(v)$ is **even** in $\bar k$ ($O(1)$ as $\bar k\to 0$), the two bases realize **two distinct self-adjoint extensions** $\hat D_{\bar k}^{(0)}$ and $\hat D_{\bar k}^{(2)}$ of the symmetric shift operator $\sqrt{\bar k}(T_{+i}+T_{-i})\sqrt{\bar k}$ on $L^2(\mathbb{R}_+, d\bar k)$, with disjoint pure-point spectra $\mathcal{L}_0^+ = \{4,8,12,\dots\}$ and $\mathcal{L}_2^+ = \{2,6,10,\dots\}$. Because $-[\bar k, [\bar k, T_{+i}+T_{-i}]] = T_{+i}+T_{-i}$, any state $c(\bar k)$ in the matching-parity analytic strip domain satisfies the exact bounce law $\langle \hat v(\phi)\rangle = v_+ e^{\kappa\phi} + v_- e^{-\kappa\phi} \ge 2\langle\bar k\rangle > 0$ (`arXiv:0710.3565` Eq. (lqcvol)), while a parity-mismatched state leaves the form domain of $\hat v$ and diverges with cutoff $N$ (the true continuum tail $|\psi(v)| \sim 1/(\sqrt{v}\ln v)$ gives $\langle\hat v\rangle_N \sim N/(\ln N)^2$; the slower growth over $N=200\dots 1200$ in Table 1 reflects the Dirichlet box cutoff lifting the lowest mode $\omega_0$). This proves rigorously that the ACS continuum operator of `arXiv:0710.3565` Eq. (ops2) is unitarily equivalent to the discrete APS multiplication operator $\hat v$ on $\ell^2(\mathcal{L}_\varepsilon^+)$ for the parity-matched domain — with $\varepsilon=0$ (odd) and $\varepsilon=2$ (even) distinguished by their boundary condition at $\bar k=0$.

---

## 4. Clock-Neutral $\mathcal{H}_{\mathrm{phys}}^{(\varepsilon)}$ and $\phi$-Clock Reduction

Group averaging $\hat C_H = \hat p_\phi^2 - \hat\Theta_\Phi^{(\varepsilon)}$ on $\mathcal{H}_{\mathrm{kin}}^{(\varepsilon)} = \ell^2(\mathcal{L}_\varepsilon^+) \otimes L^2(\mathbb{R}_\phi)$ (for $\varepsilon\in\{0,2\}$) with $\delta(\hat C_H) = \frac{1}{2\pi}\int ds\,e^{is\hat C_H}$ gives physical states
$$|\psi\rangle_{\mathrm{phys}} = \int_0^\infty \frac{d\bar k}{2\kappa\bar k}\Big[\psi_-(\bar k)|-\kappa\bar k\rangle_\phi + \psi_+(\bar k)|+\kappa\bar k\rangle_\phi\Big]|g^{(\varepsilon)}_{\bar k}\rangle_v,$$
where $\psi_\mp(\bar k) = \langle \mp\kappa\bar k|_\phi\langle g^{(\varepsilon)}_{\bar k}|_v|\psi_{\mathrm{kin}}\rangle$, and physical inner product
$$\langle\psi|\chi\rangle_{\mathrm{phys}} = \int_0^\infty \frac{d\bar k}{2\kappa\bar k}\Big[\overline{\psi_-(\bar k)}\chi_-(\bar k) + \overline{\psi_+(\bar k)}\chi_+(\bar k)\Big].$$
Following `arXiv:1811.00611`, define the trivialization $\mathcal{T}_\phi = \mathcal{T}_{\phi+} + \mathcal{T}_{\phi-}$ with $\mathcal{T}_{\phi\pm} := e^{\pm i\hat\phi(\sqrt{\hat\Theta_\Phi}-\epsilon)}\theta(\mp\hat p_\phi)$ ($\epsilon > 0$), which satisfies $\mathcal{T}_\phi^{-1}\mathcal{T}_\phi = \mathbb{I}$ on $\mathcal{H}_{\mathrm{phys}}^{(\varepsilon)}$ and maps $|\psi\rangle_{\mathrm{phys}}$ isometrically to $\int_0^\infty \frac{d\bar k}{2\kappa\bar k}[\psi_-(\bar k)|-\epsilon\rangle_\phi + \psi_+(\bar k)|+\epsilon\rangle_\phi]|g^{(\varepsilon)}_{\bar k}\rangle_v$. Composing with the Newton–Wigner projection yields the unitary reduction maps $\mathcal{R}_{\phi\pm}(\phi) : \theta(\mp\hat p_\phi)\mathcal{H}_{\mathrm{phys}}^{(\varepsilon)} \xrightarrow{\sim} \mathcal{H}_\pm^{v(\phi)} = \ell^2(\mathcal{L}_\varepsilon^+)$:
$$\mathcal{R}_{\phi\pm}(\phi) := \sqrt{2\pi}\,\langle\phi|_\phi\,\theta(\mp\hat p_\phi)\,\big(2\sqrt{\hat\Theta_\Phi^{(\varepsilon)}}\big)^{1/2}.$$
Focusing on the forward-$\phi$ sector $\sigma = -$ ($p_\phi = +\kappa\bar k > 0$; $\sigma = +$ follows by $\phi\to -\phi$ and conjugation) with normalized spectral amplitude $c(\bar k) := \psi_+(\bar k)/\sqrt{2\kappa\bar k} \in L^2(\mathbb{R}_+, d\bar k)$, $\|c\|_{L^2}=1$:
$$\psi_\phi(v;\phi) := \big(\mathcal{R}_{\phi-}(\phi)|\psi\rangle_{\mathrm{phys}}\big)(v) = \int_0^\infty d\bar k\, c(\bar k)\, e^{+i\kappa\bar k\phi}\, g^{(\varepsilon)}_{\bar k}(v), \qquad P_\phi(v\mid\phi) = |\psi_\phi(v;\phi)|^2,$$
with $\sum_{v\in\mathcal{L}_\varepsilon^+} P_\phi(v\mid\phi) = 1$ for all $\phi\in\mathbb{R}$. (Note that $\hat\Theta_\Phi^{1/4}$ resolves Kuchař's conservation issue for quadratic constraints, as in `arXiv:1912.00033`.)

For $\varepsilon\in(0,2)$, the eigenbasis of $\hat\Theta_\Phi^{(\varepsilon)}$ is two-fold degenerate: $\{|g^{(\varepsilon),+}_{\bar k}\rangle, |g^{(\varepsilon),-}_{\bar k}\rangle\}$, so $\mathcal{H}_-^{v(\phi)} = \ell^2(\mathcal{L}_\varepsilon) \simeq L^2(\mathbb{R}_+, d\bar k; \mathbb{C}^2)$ with $\mathbf{c}(\bar k) \in \mathbb{C}^2$, and all formulas carry over with the $2\times 2$ scattering matrix $S^{(\varepsilon)}(\bar k)$ below.

---

## 5. Exact Jost Solutions, Bounce Scattering Matrices, and $v$-Clock Reductions

### 5.1 Asymptotics, Exact Reflection Phases $S_0, S_2$, and Jost Expansion

For $\varepsilon\in\{0,2\}$, applying Mellin asymptotics to $I_0(n,\bar k) = \int_0^\pi \sin(2nu)\sin(\bar k\ln\tan\tfrac{u}{2})\,du$ and $I_2(n,\bar k) = \int_0^\pi \sin((2n+1)u)\cos(\bar k\ln\tan\tfrac{u}{2})\,du$ near $u=0,\pi$ (using $\int_0^\infty e^{-2inu}(u/2)^{i\bar k}du = \frac{\Gamma(1+i\bar k)}{2in}e^{\pi\bar k/2}(4n)^{-i\bar k}$ and the odd/even symmetry under $u\mapsto \pi-u$) yields as $v\to\infty$:
$$g^{(\varepsilon)}_{\bar k}(v) \sim \sqrt{\frac{8}{\pi v}}\,\cos\!\big(\bar k\ln v - \delta_\varepsilon(\bar k)\big) = \sqrt{\frac{2}{\pi v}}\Big(e^{-i\delta_\varepsilon(\bar k)} v^{+i\bar k} + e^{+i\delta_\varepsilon(\bar k)} v^{-i\bar k}\Big),$$
with exact phase shifts and reflection matrices ($S_\varepsilon = A_{\mathrm{out}}/A_{\mathrm{in}}$):
$$\delta_0(\bar k) = \arg\Gamma(1+i\bar k) + \frac{\pi}{2}, \qquad \delta_2(\bar k) = \arg\Gamma(1+i\bar k),$$
$$S_0(\bar k) = e^{+2i\delta_0(\bar k)} = -\frac{\Gamma(1+i\bar k)}{\Gamma(1-i\bar k)}, \qquad S_2(\bar k) = e^{+2i\delta_2(\bar k)} = +\frac{\Gamma(1+i\bar k)}{\Gamma(1-i\bar k)}.$$
Note the **exact $\pi$ phase shift** $S_0(\bar k) = -S_2(\bar k)$ (Dirichlet vs Neumann reflection at the bounce; $S_0(0)=-1, S_2(0)=+1$). For large $\bar k$, Stirling's formula gives $\delta_\varepsilon'(\bar k) = \operatorname{Re}\psi(1+i\bar k) = \ln\bar k + \frac{1}{12\bar k^2} + O(\bar k^{-4})$, so stationary phase for $e^{+i\kappa\bar k\phi} g^{(\varepsilon)}_{\bar k}(v)$ yields $v(\phi) \sim \bar k e^{-\kappa\phi}$ on the contracting branch ($v^{+i\bar k}$, $\kappa\phi+\ln v = \delta_\varepsilon'(\bar k)$) and $v(\phi) \sim \bar k e^{+\kappa\phi}$ on the expanding branch ($v^{-i\bar k}$, $\kappa\phi-\ln v = -\delta_\varepsilon'(\bar k)$), matching $v(\phi) = 2\bar k\cosh(\kappa\phi)$ and the exact critical density $\rho_{\mathrm{cr}} = \frac{p_\phi^2}{2 V_{\min}^2} = \frac{3}{8\pi G\gamma^2\lambda^2} \approx 0.41\,\rho_{\mathrm{Pl}}$.

Because $\hat\Theta_\Phi h = \kappa^2\bar k^2 h$ is a second-order difference equation with coefficients independent of $\varepsilon$ for $v > 4$, for every $\bar k > 0$ there is a unique **outgoing Jost solution** $h^{\mathrm{out}}_{\bar k}(v)$ with $h^{\mathrm{out}}_{\bar k}(v) \sim \sqrt{\frac{2}{\pi v}} v^{-i\bar k}$ as $v\to\infty$, and $h^{\mathrm{in}}_{\bar k}(v) := \overline{h^{\mathrm{out}}_{\bar k}(v)}$. Solving the difference equation order by order in $v^{-1}$ yields:
$$h^{\mathrm{out}}_{\bar k}(v) = \sqrt{\frac{2}{\pi v}}\, v^{-i\bar k}\left[1 + \frac{c_2(\bar k)}{v^2} + \frac{c_4(\bar k)}{v^4} + O(v^{-6})\right], \qquad c_1 = c_3 = 0,$$
$$c_2(\bar k) = \frac{i\bar k(\bar k-i)(\bar k-2i)}{3}, \qquad c_4(\bar k) = -\frac{\bar k(\bar k-i)(\bar k-2i)(\bar k-3i)(\bar k-4i)(5\bar k-7i)}{90}.$$
Expanding $|h^{\mathrm{out}}_{\bar k}|^2$ and $\arg h^{\mathrm{out}}_{\bar k}$ cleanly separates **physical effective-LQC curvature corrections** ($\rho/\rho_{\mathrm{cr}} = 4\bar k^2/v^2$) from **pure quantum lattice corrections**:
$$\frac{\pi v}{2}\,|h^{\mathrm{out}}_{\bar k}(v)|^2 = \underbrace{1 + \frac{2\bar k^2}{v^2} + \frac{6\bar k^4}{v^4} + \cdots}_{(1 - 4\bar k^2/v^2)^{-1/2}\,=\,(1-\rho/\rho_{\mathrm{cr}})^{-1/2}} - \frac{10\bar k^2}{v^4} + O(v^{-6}),$$
$$\arg h^{\mathrm{out}}_{\bar k}(v) = \underbrace{-\bar k\ln v + \frac{\bar k^3}{3v^2} + \frac{3\bar k^5}{10v^4} + \cdots}_{-\frac{1}{2}\int \arcsin(2\bar k/v)\,dv} - \frac{2\bar k}{3v^2} + \frac{-\tfrac{29}{6}\bar k^3 + \tfrac{28}{15}\bar k}{v^4} + O(v^{-6}).$$
The discrete Wronskian $W(h^{\mathrm{in}}, h^{\mathrm{out}})(v) := (v+2)\sqrt{v(v+4)}\,[h^{\mathrm{in}}(v)h^{\mathrm{out}}(v+4) - h^{\mathrm{out}}(v)h^{\mathrm{in}}(v+4)]$ is strictly constant in $v$ and equals $-16i\bar k/\pi$, and the exact identity
$$g^{(\varepsilon)}_{\bar k}(v) = e^{-i\delta_\varepsilon(\bar k)}\,h^{\mathrm{in}}_{\bar k}(v) + e^{+i\delta_\varepsilon(\bar k)}\,h^{\mathrm{out}}_{\bar k}(v)$$
holds at **every** lattice point $v\in\mathcal{L}_\varepsilon^+$ (verified down to $v=4$, $\bar k=5$ to $4.56\times 10^{-17}$). Notice the WKB turning point occurs at $v = 2\bar k$ (since $\sin(2p) = \pm 2\bar k/v$): for $v < 2\bar k$, $g^{(\varepsilon)}_{\bar k}(v)$ decays exponentially, whereas the individual Jost solutions $h^{\mathrm{in/out}}_{\bar k}(v)$ **grow exponentially** (e.g. for $\bar k=5, v_B=10$: $|h^{\mathrm{out}}_5(20)| = 0.1914$, $|h^{\mathrm{out}}_5(8)| = 0.5613$, $|h^{\mathrm{out}}_5(4)| = 4.037$), cancelling only in their coherent sum!

### 5.2 General Sectors $\mathcal{L}_\varepsilon$, $\varepsilon\in(0,2)$

For $\varepsilon\in(0,2)$, $\hat\Theta_\Phi^{(\varepsilon)}$ has two asymptotic ends ($v\to +\infty$ and $v\to -\infty$) coupled across $v=\varepsilon \leftrightarrow v=\varepsilon-4$. Incoming (contracting) and outgoing (expanding) amplitudes $\mathbf{A} = (A_+, A_-)^T$ and $\mathbf{B} = (B_+, B_-)^T$ are related by a **$2\times 2$ unitary scattering matrix** $\mathbf{B} = S^{(\varepsilon)}(\bar k)\mathbf{A}$, $S^{(\varepsilon)}(\bar k) \in U(2)$:
- Diagonal entries $S_{++}^{(\varepsilon)}, S_{--}^{(\varepsilon)}$ describe bounce reflection preserving triad orientation ($\operatorname{sgn}(v)$).
- Off-diagonal entries $S_{+-}^{(\varepsilon)} = S_{-+}^{(\varepsilon)}$ describe quantum tunneling across $v=0$ flipping triad orientation!
- Exact symmetries observed numerically: $T^{(\varepsilon)}(\bar k) := |S_{+-}^{(\varepsilon)}(\bar k)|^2 = T^{(2-\varepsilon)}(\bar k)$; $T^{(\varepsilon)}(\bar k) \to 1$ as $\bar k\to 0$ for every $\varepsilon\in(0,2)$ (since the constant zero-mode $\tilde\Psi\equiv 1$ solves $\hat\Theta^{(\varepsilon)}\tilde\Psi=0$ with perfect transmission — a non-commutativity of limits $\lim_{\bar k\to 0}\lim_{\varepsilon\to 0} T = 0 \ne 1 = \lim_{\varepsilon\to 0}\lim_{\bar k\to 0} T$); and for $\bar k \gg 1$, WKB tunneling across the barrier $v\in(-2\bar k,2\bar k)$ gives action $2\int_0^{2\bar k}\frac{1}{2}\operatorname{arccosh}(2\bar k/v)\,dv = \pi\bar k$, hence $T^{(\varepsilon)}(\bar k) \sim O(e^{-2\pi\bar k})$ (Table 3 shows $T^{(1)}(\bar k)e^{2\pi\bar k} \to 4.12$ at $\bar k=3.0$).
- Under parity $\Pi: v\mapsto -v$, $\mathcal{L}_\varepsilon$ maps to the disjoint lattice $\mathcal{L}_{4-\varepsilon}$, so in the parity-symmetric physical state $\tilde\Psi(-v) = \tilde\Psi(v)$ on $\mathcal{L}_\varepsilon \cup \mathcal{L}_{4-\varepsilon}$, the two asymptotic ends $v\to +\infty$ and $v\to -\infty$ of $\mathcal{L}_\varepsilon$ correspond to the two physically distinct positive-volume sublattices $|v| = \varepsilon + 4n$ and $|v| = (4-\varepsilon) + 4n$ (with no $\tilde\Psi(-v)=\tilde\Psi(v)$ constraint inside $\mathcal{L}_\varepsilon$ itself).
- Notice also that $S^{(\varepsilon)}_{++}(\bar k)/S_0(\bar k) \to e^{+i\pi\varepsilon/2}$ **asymptotically for $\bar k \gg 1$** (interpolating between $S_0(\bar k)$ at $\varepsilon=0$ and $S_2(\bar k)=-S_0(\bar k)$ at $\varepsilon=2$; at smaller $\bar k$ there is significant $\bar k$-dependent deviation, e.g. for $\varepsilon=1$, $\arg(S_{++}^{(1)}/S_0)/\pi \approx 0.660$ at $\bar k=0.5$ and approaches $0.500$ for $\bar k \gtrsim 2$).

### 5.3 All $v$-Clock Reductions, Exact Switch Maps, and Obstructions

We summarize all four $v$-clock constructions from $\mathcal{H}_{\mathrm{phys}}^{(\varepsilon),-}$ ($\varepsilon\in\{0,2\}$; $\mathbb{C}^2$-valued for $\varepsilon\in(0,2)$):

1. **Asymptotic branch-reduced unitary $v$-clock (exact switch map!):**  
   Define $\mathcal{H}_{\mathrm{con}}^{\phi(v)} := L^2(\mathbb{R}_+, d\bar k)$ and $\mathcal{H}_{\mathrm{exp}}^{\phi(v)} := L^2(\mathbb{R}_+, d\bar k)$ (both isomorphic to $\theta(\hat p_\phi)L^2(\mathbb{R}_\phi)$). The **exact unitary switch maps** converting between $\mathcal{H}_-^{v(\phi)}$ and the two branch-reduced theories are
   $$\hat{\mathcal{S}}_{\phi_-\to v_{\mathrm{con}}}: c(\bar k) \mapsto a_{\mathrm{con}}(\bar k) := e^{-i\delta_\varepsilon(\bar k)} c(\bar k), \qquad \hat{\mathcal{S}}_{\phi_-\to v_{\mathrm{exp}}}: c(\bar k) \mapsto a_{\mathrm{exp}}(\bar k) := e^{+i\delta_\varepsilon(\bar k)} c(\bar k),$$
   with discrete-step unitary evolution in $v\in\mathcal{L}_\varepsilon^+$:
   $$\psi_{\mathrm{con}}(\bar k; v) = e^{+i\bar k\ln v} a_{\mathrm{con}}(\bar k), \qquad \psi_{\mathrm{exp}}(\bar k; v) = e^{-i\bar k\ln v} a_{\mathrm{exp}}(\bar k),$$
   generated by $\hat H_v = \pm\hat p_\phi/\kappa$ over step $\Delta\ln v = \ln((v+4)/v)$, and with $\phi$-representation wavefunctions and normalized probabilities
   $$P_{v,\mathrm{con}}(\phi\mid v) = \frac{\kappa}{2\pi}\left|\int_0^\infty d\bar k\, a_{\mathrm{con}}(\bar k)\,e^{i\bar k(\kappa\phi+\ln v)}\right|^2, \qquad P_{v,\mathrm{exp}}(\phi\mid v) = \frac{\kappa}{2\pi}\left|\int_0^\infty d\bar k\, a_{\mathrm{exp}}(\bar k)\,e^{i\bar k(\kappa\phi-\ln v)}\right|^2,$$
   satisfying $\int_{-\infty}^\infty d\phi\,P_{v,\mathrm{con/exp}}(\phi\mid v) = 1$ identically for all $v$. The **bounce** is the exact unitary branch-to-branch switch map
   $$\hat{\mathcal{S}}_{v_{\mathrm{con}}\to v_{\mathrm{exp}}} = \hat{\mathcal{S}}_{\phi_-\to v_{\mathrm{exp}}}\circ\hat{\mathcal{S}}_{\phi_-\to v_{\mathrm{con}}}^{-1}: a_{\mathrm{con}}(\bar k) \longmapsto S_\varepsilon(\bar k)\,a_{\mathrm{con}}(\bar k).$$
   *(For $\varepsilon\in(0,2)$, replace $e^{\pm i\delta_\varepsilon}$ by the asymptotic isometric decomposition maps $A, B : L^2(\mathbb{R}_+, d\bar k; \mathbb{C}^2) \to L^2(\mathbb{R}_+, d\bar k; \mathbb{C}^2)$ linked by $\mathbf{a}_{\mathrm{exp}}(\bar k) = S^{(\varepsilon)}(\bar k)\mathbf{a}_{\mathrm{con}}(\bar k)$.)*  
   **Crucial contrast with WDW (`arXiv:1811.00611`):** In WDW, $\mathcal{H}_{\mathrm{con}}^{\phi(\alpha)}$ and $\mathcal{H}_{\mathrm{exp}}^{\phi(\alpha)}$ are *orthogonal* subspaces whose direct sum equals $\mathcal{H}_-^{\alpha(\phi)}$. In sLQC, **each** of $\mathcal{H}_{\mathrm{con}}^{\phi(v)}$ and $\mathcal{H}_{\mathrm{exp}}^{\phi(v)}$ is unitarily isomorphic to the **entire** $\mathcal{H}_-^{v(\phi)}$; the two branches are *not* orthogonal superselection sectors, but are rigidly locked together by $S_\varepsilon(\bar k)$.

2. **Direct Page–Wootters conditioning and flux/NW-weighted $v$-clock map:**  
   Projecting $|\psi\rangle_{\mathrm{phys}}$ onto the exact discrete volume eigenstate $|v\rangle_v$ gives:
   - *Naive PW conditional state:* $\langle v|\langle\phi|\psi\rangle_{\mathrm{phys}} = \frac{1}{\sqrt{4\pi\kappa}}\int_0^\infty \frac{d\bar k}{\sqrt{\bar k}} c(\bar k) g^{(\varepsilon)}_{\bar k}(v) e^{i\kappa\bar k\phi}$, giving normalized conditional probability $P_{v,\mathrm{PW}}(\phi\mid v) = |\langle v|\langle\phi|\psi\rangle_{\mathrm{phys}}|^2 / \int |\langle v|\langle\phi'|\psi\rangle_{\mathrm{phys}}|^2 d\phi'$.
   - *Flux/NW-weighted reduction:* $\mathcal{R}_v(v) := \sqrt{\frac{\pi\kappa v\,\hat p_\phi}{2}}\langle v|_v : \mathcal{H}_{\mathrm{phys}}^{(\varepsilon),-} \to L^2(\mathbb{R}_\phi, d\phi)$ yields (in $\phi$ representation, and in $\bar k$ representation $\psi^{\phi(v)}(\bar k; v) := \sqrt{\kappa}\langle p_\phi=\kappa\bar k|\mathcal{R}_v(v)|\psi\rangle_{\mathrm{phys}}$)
     $$\big(\mathcal{R}_v(v)|\psi\rangle_{\mathrm{phys}}\big)(\phi) = \sqrt{\frac{\kappa v}{8}}\,\psi_\phi(v;\phi), \qquad \psi^{\phi(v)}(\bar k; v) = \frac{\sqrt{\pi v}}{2}\,g^{(\varepsilon)}_{\bar k}(v)\,c(\bar k),$$
     with normalized conditional probability
     $$P_{v,\mathrm{NW}}(\phi\mid v) = \frac{P_\phi(v\mid\phi)}{D_\varepsilon(v)}, \qquad D_\varepsilon(v) := \int_{-\infty}^\infty d\phi'\,P_\phi(v\mid\phi') = \frac{2\pi}{\kappa}\int_0^\infty d\bar k\,|c(\bar k)|^2\,|g^{(\varepsilon)}_{\bar k}(v)|^2.$$
   **Obstructions to invertibility and unitarity of $\mathcal{R}_v(v)$:**
   - The multiplier $T_v(\bar k) = \frac{\sqrt{\pi v}}{2}\,g^{(\varepsilon)}_{\bar k}(v)$ is **not unimodular** and vanishes at **exact simple positive zeros** of $P_n^{(\varepsilon)}(\bar k^2)$: $n-1$ zeros in $\bar k^2$ at $v=4n$ for $\mathcal{L}_0^+$, and $n$ zeros at $v=4n+2$ for $\mathcal{L}_2^+$ (Table 4). Thus $\mathcal{R}_v(v)$ is injective (zeros have measure zero) but **not bounded below**, so its formal inverse (dividing by $g^{(\varepsilon)}_{\bar k}(v)$) is **unbounded**.
   - Its squared norm $\|\mathcal{R}_v(v)|\psi\rangle\|^2 = \frac{\kappa v}{8}D_\varepsilon(v) = \frac{\pi v}{4}\int_0^\infty d\bar k\,|c(\bar k)|^2\,|g^{(\varepsilon)}_{\bar k}(v)|^2 = \frac{1}{2}\int_0^\infty d\bar k\,|c(\bar k)|^2\,\big(\frac{\pi v}{2}|g^{(\varepsilon)}_{\bar k}(v)|^2\big)$ is **not conserved in $v$**: it decays exponentially to $0$ inside the bounce ($v < 2\bar k_0$), peaks near $2$ at the bounce turning point (Airy caustic), oscillates between $0$ and $2$ when contracting and expanding waves interfere, and approaches $1$ only as $v\to\infty$ (by Riemann–Lebesgue).

3. **Covariant POVMs and non-uniqueness (`arXiv:1912.00033`):**  
   - Because $\hat\Theta_\Phi^{(\varepsilon)}$ has continuous half-bounded spectrum $E = \kappa^2\bar k^2 \in [0,\infty)$, its covariant time POVM $|s\rangle_C = (2\pi)^{-1/2}\int_0^\infty dE\,e^{ig(E)+isE}|E\rangle$ tracks *harmonic time* $s$, **not** discrete volume $v$.
   - The discrete volume PVM $\{|v\rangle\langle v|\}_{v\in\mathcal{L}_\varepsilon^+}$ is orthogonal and complete, **not** covariant under $e^{i\sqrt{\hat\Theta_\Phi}\phi}$.
   - For the half-bounded generator $\sqrt{\hat\Theta_\Phi} = \kappa\bar k$ on $L^2(\mathbb{R}_+, d\bar k)$, Pauli's theorem forbids a self-adjoint conjugate operator, yielding instead a non-orthogonal **covariant asymptotic log-volume POVM** $\langle\bar k|\alpha\rangle_{\mathrm{cov,exp}} = (2\pi)^{-1/2}e^{+i\bar k\alpha + ig(\bar k)}$ (and $\langle\bar k|\alpha\rangle_{\mathrm{cov,con}} = (2\pi)^{-1/2}e^{-i\bar k\alpha + ig(\bar k)}$), with resolution of identity $\int_{-\infty}^\infty d\alpha\,|\alpha\rangle_{\mathrm{cov}}\langle\alpha|_{\mathrm{cov}} = \mathbb{I}$. The arbitrary real phase $g(\bar k)$ encodes the POVM non-uniqueness: $g(\bar k) = -\delta_\varepsilon(\bar k)$ recovers $\mathcal{B}_{\mathrm{exp}}$, giving $P_\phi^{\mathrm{cov,exp}}(\alpha\mid\phi) = \kappa^{-1}P_{v,\mathrm{exp}}(\phi\mid v=e^\alpha)$ **identically** on $\mathbb{R}^2$ (verified numerically to $4.74\times 10^{-20}$!).

4. **Separately reduced $v$-clock quantization (clock dependence of the bounce):**  
   If one ignores $\mathcal{H}_{\mathrm{phys}}^{(\varepsilon)}$ and directly quantizes the single-branch classical reduced system with $v$ (or $\ln v$) as time and $\hat H_v = \hat p_\phi/\kappa$ on $L^2(\mathbb{R}_+, d\bar k)$, states propagate as $P_{v,\mathrm{exp}}(\phi\mid v)$ with unit norm for *all* $v \in \mathcal{L}_\varepsilon^+$ (and even $v\to 0^+$ continuously), hitting the minimal lattice point $v=4$ or $2$ at finite $\phi \approx \phi_B - \frac{1}{\kappa}\ln(v_B/v_{\min})$ with probability $1$ and **no bounce reflection**.

---

## 6. Joint $(v,\phi)$ Probabilities: Proof of Asymptotic Agreement and Finite-$v$ Disagreement

Because $\Delta v = 4$ on $\mathcal{L}_\varepsilon^+$ and the classical relation on a single branch is $d\phi = \pm dv/(\kappa v)$, matching $P_\phi(v\mid\phi)\,(dv/4) = P_{v,\mathrm{exp/con}}(\phi\mid v)\,d\phi$ compares $\frac{\kappa v}{4}P_\phi(v\mid\phi)$ against $P_{v,\mathrm{exp/con}}(\phi\mid v)$. From the exact Jost decomposition $g^{(\varepsilon)}_{\bar k}(v) = e^{-i\delta_\varepsilon}h^{\mathrm{in}}_{\bar k}(v) + e^{+i\delta_\varepsilon}h^{\mathrm{out}}_{\bar k}(v)$:
$$\frac{\kappa v}{4}\,P_\phi(v\mid\phi) = \frac{\kappa}{2\pi}\Big|\tilde\psi_{\mathrm{con}}^{\mathrm{Jost}}(\phi;v) + \tilde\psi_{\mathrm{exp}}^{\mathrm{Jost}}(\phi;v)\Big|^2,$$
where $\tilde\psi_{\mathrm{exp}}^{\mathrm{Jost}}(\phi;v) := \sqrt{\frac{\pi v}{2}}\int_0^\infty d\bar k\,a_{\mathrm{exp}}(\bar k)h^{\mathrm{out}}_{\bar k}(v)e^{i\kappa\bar k\phi}$ and analogously for $\tilde\psi_{\mathrm{con}}^{\mathrm{Jost}}$.

1. **Asymptotic agreement ($v\to\infty$, fixed $u = \kappa\phi - \ln v$):** Since $\sqrt{\frac{\pi v}{2}}v^{i\bar k}h^{\mathrm{out}}_{\bar k}(v) = 1 + O(\bar k^3/v^2) \to 1$ and the contracting wave moves to $\kappa\phi \approx -\ln v \to -\infty$, by dominated convergence and Riemann–Lebesgue $\frac{\kappa v}{4}P_\phi(v\mid\phi) \to P_{v,\mathrm{exp}}(\phi\mid v)$ (and similarly on $\mathcal{B}_{\mathrm{con}}$).
2. **Exact non-equality at finite $v$ (even in the classically monotonic region):**
   - *Branch interference:* By the F. and M. Riesz / Hardy-space analyticity theorem, a nonzero function $\psi_{\mathrm{exp}}(\phi;v)$ with Fourier support in $(0,\infty)$ cannot vanish on any interval; hence the interference cross-term $2\operatorname{Re}(\overline{\tilde\psi_{\mathrm{con}}^{\mathrm{Jost}}}\tilde\psi_{\mathrm{exp}}^{\mathrm{Jost}})$ is generically nonzero even for $\phi > \phi_B$ and $v \gg 2\bar k_0$. It is $O(1)$ for narrow-$p_\phi$ states (Table 6) and for cat-bounce superpositions (Table 7), and opposite-phase between $\mathcal{L}_0^+$ and $\mathcal{L}_2^+$ because $S_0 = -S_2$.
   - *Curvature + lattice corrections:* Even after discarding $\tilde\psi_{\mathrm{con}}^{\mathrm{Jost}}$, the factor $1 + c_2(\bar k)/v^2 + c_4(\bar k)/v^4 + \cdots$ shifts the peak by $\delta\phi \approx -\bar k_0^2/v^2 + 2/(3v^2)$ and rescales the amplitude by $1 + 2\bar k_0^2/v^2 + \cdots$, yielding $O((\bar k_0/v)^2) = O(\rho/\rho_{\mathrm{cr}})$ disagreement between $\frac{\kappa v}{4}P_\phi(v\mid\phi)$ and $P_{v,\mathrm{exp}}(\phi\mid v)$ (Table 5).
   - *Cross-ratio equality for $P_{v,\mathrm{NW}}$:* Since $P_{v,\mathrm{NW}}(\phi\mid v) = P_\phi(v\mid\phi)/D_\varepsilon(v)$, the joint cross-ratio $\frac{P(\phi_1,v_1)P(\phi_2,v_2)}{P(\phi_2,v_1)P(\phi_1,v_2)}$ agrees identically between $P_\phi$ and $P_{v,\mathrm{NW}}$, while the marginal ratio $\frac{\kappa v}{8}D_\varepsilon(v)$ deviates from $1$ by branch interference, curvature, and lattice terms.
   - *Persistent $\bar k^{-1/2}$ error for naive PW:* $P_{v,\mathrm{PW}}(\phi\mid v)$ disagrees with $P_{v,\mathrm{NW}}(\phi\mid v)$ by $3.45\times 10^{-2}$ (for $\bar k_0=15,\sigma=3$) even at $v=1600$.

---

## 7. Numerical Verification and Convergence Tables

All computations run on 1 CPU thread in 33.8 s via [verify_slqc_clocks.py](file://verify_slqc_clocks.py) (with $\hbar=\kappa=\lambda=1$); raw outputs are saved in [verification_data.json](file://verification_data.json).

### Reproduction Command
```bash
TMPDIR=./.tmp/PC-006464 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 submission/PC-006464/verify_slqc_clocks.py
```

### Key Exact-Identity Checks
- Cauchy upper-half-disk identity ($m=1,\dots,6$, $\bar k=1.3$, 50-dps `mpmath`): max error $= 8.35\times 10^{-53}$.
- $\hat D_{\bar k} f^{(\varepsilon)}_{\bar k}(v) = v f^{(\varepsilon)}_{\bar k}(v)$ ($\bar k=1.7$, $v\le 24$, 50-dps `mpmath`): max rel. err $= 2.18\times 10^{-51}$ ($\mathcal{L}_0^+$), $4.27\times 10^{-51}$ ($\mathcal{L}_2^+$).
- Completeness $\int_0^\infty d\bar k\,g^{(\varepsilon)}_{\bar k}(v)g^{(\varepsilon)}_{\bar k}(v') = \delta_{v,v'}$ ($v,v'\le 16$): max err $= 6.66\times 10^{-16}$ ($\mathcal{L}_0^+$), $4.44\times 10^{-16}$ ($\mathcal{L}_2^+$).
- Jost Wronskian at $v=4, \bar k=5$: $-25.4647908947i$ vs exact $-16i\bar k/\pi = -25.4647908947i$.
- Exact Jost reconstruction $g^{(0)}_5(v) = e^{-i\delta_0}h^{\mathrm{in}}_5 + e^{i\delta_0}h^{\mathrm{out}}_5$ ($v=4,\dots,160$): ratio at $v=4$ is $0.9999999999999973$, max error $4.56\times 10^{-17}$.
- Individual Jost divergence inside bounce ($\bar k=5, v_B=10$): $|h^{\mathrm{out}}_5(20)|=0.1914$, $|h^{\mathrm{out}}_5(8)|=0.5613$, $|h^{\mathrm{out}}_5(4)|=4.037$.
- Exact cross-ratio identity $\mathrm{CR}(P_{v,\mathrm{NW}}) = \mathrm{CR}(P_\phi)$: rel. err $= 0.00\times 10^{0}$ (machine zero).
- Covariant POVM duality: $\int_{-15}^{15} d\alpha\,P_\phi^{\mathrm{cov,exp}}(\alpha\mid 2) = 1.0000000000$, $|P_\phi^{\mathrm{cov,exp}}(\ln 400\mid 2) - P_{v,\mathrm{exp}}(2\mid 400)| = 4.74\times 10^{-20}$.
- Signed naive operator (`arXiv:0710.3565` Eq. (hc5)) on $\mathcal{L}_1$ ($M=50$): min eigenvalue $= -0.003469 < 0$.

### Table 1: Parity-Matched Domain Test of $\hat D_{\bar k}^{(0)}$ vs $\hat D_{\bar k}^{(2)}$ (Convergence in $N$)
$|\langle\hat v(0)\rangle_N - \langle\hat D_{\bar k}\rangle|$ for odd/even test states $c(\bar k)$, and bounce-fit error $\max_\phi|\langle\hat v(\phi)\rangle - (v_+ e^\phi + v_- e^{-\phi})|/\langle\hat v(\phi)\rangle$ for $\bar k^3 e^{-\bar k^2/8}$:

| $N$ | $\bar k e^{-\bar k^2/8}$ ($\mathcal{L}_0^+$ err) | $\bar k e^{-\bar k^2/8}$ ($\mathcal{L}_2^+$ err) | $e^{-\bar k^2/8}$ ($\mathcal{L}_0^+$ err) | $e^{-\bar k^2/8}$ ($\mathcal{L}_2^+$ err) | $\bar k^3 e^{-\bar k^2/8}$ bounce err ($\mathcal{L}_0^+ / \mathcal{L}_2^+$) |
|---:|---:|---:|---:|---:|---:|
| 200 | $3.51\times 10^{-3}$ | $3.45\times 10^{-2}$ | $2.58$ | $1.09\times 10^{-2}$ | $9.33\times 10^{-7}$ / $6.77\times 10^{-7}$ |
| 400 | $2.21\times 10^{-3}$ | $4.88\times 10^{-2}$ | $3.30$ | $8.03\times 10^{-3}$ | $6.11\times 10^{-7}$ / $5.68\times 10^{-7}$ |
| 800 | $1.43\times 10^{-3}$ | $6.58\times 10^{-2}$ | $4.36$ | $6.07\times 10^{-3}$ | $4.04\times 10^{-7}$ / $5.79\times 10^{-7}$ |
| 1200 | $1.12\times 10^{-3}$ | $7.76\times 10^{-2}$ | $5.22$ | $5.19\times 10^{-3}$ | $3.08\times 10^{-7}$ / $6.15\times 10^{-7}$ |

*Odd $\bar k e^{-\bar k^2/8}$ converges in $\mathcal{L}_0^+$ and diverges in $\mathcal{L}_2^+$; even $e^{-\bar k^2/8}$ diverges in $\mathcal{L}_0^+$ and converges in $\mathcal{L}_2^+$.*

### Table 2: Convergence of $S_0(\bar k), S_2(\bar k)$ (Max Error over $\bar k \in \{0.5, 1, 2, 4, 8\}$) and Jost Series ($\bar k=5$)

| $N_{\max}$ | $\mathcal{L}_0^+$ plain | $\mathcal{L}_0^+$ Jost | $\mathcal{L}_2^+$ plain | $\mathcal{L}_2^+$ Jost |
|---:|---:|---:|---:|---:|
| 1000 | $3.67\times 10^{-5}$ | $7.98\times 10^{-12}$ | $4.60\times 10^{-5}$ | $2.52\times 10^{-12}$ |
| 2000 | $9.83\times 10^{-6}$ | $3.44\times 10^{-11}$ | $1.08\times 10^{-5}$ | $1.06\times 10^{-11}$ |
| 4000 | $2.85\times 10^{-6}$ | $2.84\times 10^{-11}$ | $2.32\times 10^{-6}$ | $5.46\times 10^{-11}$ |
| 8000 | $6.90\times 10^{-7}$ | $1.81\times 10^{-10}$ | $6.03\times 10^{-7}$ | $5.44\times 10^{-11}$ |

*(Plain error decreases strictly as $O(N_{\max}^{-2})$; Jost error sits at float64 recurrence-accumulation roundoff $\sim 10^{-12}$–$10^{-10}$.)*

Jost expansion relative error $|h^{\mathrm{out}}_5(v)/h^{\mathrm{asym}}_5(v) - 1|$ vs order ($50$-dps backward shooting from $v_{\mathrm{start}}=4000$):

| $v$ | ord 0 ($v^{-2}$) | ord 2 ($v^{-4}$) | ord 4 ($v^{-6}$) |
|---:|---:|---:|---:|
| 16 | $2.039\times 10^{-1}$ | $2.266\times 10^{-2}$ | $2.968\times 10^{-3}$ |
| 40 | $2.919\times 10^{-2}$ | $5.790\times 10^{-4}$ | $1.277\times 10^{-5}$ |
| 80 | $7.187\times 10^{-3}$ | $3.612\times 10^{-5}$ | $2.000\times 10^{-7}$ |
| 160 | $1.790\times 10^{-3}$ | $2.257\times 10^{-6}$ | $3.127\times 10^{-9}$ |
| 320 | $4.471\times 10^{-4}$ | $1.410\times 10^{-7}$ | $4.886\times 10^{-11}$ |
| 640 | $1.117\times 10^{-4}$ | $8.814\times 10^{-9}$ | $7.635\times 10^{-13}$ |

### Table 3: Coupled Sector $\mathcal{L}_1$ ($\varepsilon=1$) $2\times 2$ Unitary S-Matrix & Orientation-Flip Tunneling

| $\bar k$ | $T = |S_{+-}^{(1)}(\bar k)|^2$ | $T\,e^{2\pi\bar k}$ | $\|S^\dagger S - I\|$ | $|T_{4000} - T_{8000}|$ |
|---:|---:|---:|---:|---:|
| 0.1 | $9.980729\times 10^{-1}$ | $1.8708$ | $6.83\times 10^{-10}$ | $1.20\times 10^{-9}$ |
| 0.3 | $8.473951\times 10^{-1}$ | $5.5810$ | $1.27\times 10^{-11}$ | $3.76\times 10^{-12}$ |
| 0.5 | $3.533951\times 10^{-1}$ | $8.1778$ | $5.50\times 10^{-11}$ | $4.34\times 10^{-11}$ |
| 1.0 | $1.030438\times 10^{-2}$ | $5.5179$ | $7.27\times 10^{-12}$ | $2.97\times 10^{-13}$ |
| 1.5 | $3.695459\times 10^{-4}$ | $4.5793$ | $5.64\times 10^{-13}$ | $2.90\times 10^{-13}$ |
| 2.0 | $1.496899\times 10^{-5}$ | $4.2924$ | $3.06\times 10^{-12}$ | $7.42\times 10^{-15}$ |
| 2.5 | $6.293549\times 10^{-7}$ | $4.1762$ | $1.94\times 10^{-12}$ | $4.62\times 10^{-15}$ |
| 3.0 | $2.682067\times 10^{-8}$ | $4.1184$ | $9.60\times 10^{-13}$ | $5.96\times 10^{-16}$ |

### Table 4: Exact Simple Positive $\bar k$-Zeros of $P_n^{(\varepsilon)}(\bar k^2)$ (Singularities of $\mathcal{R}_v(v)^{-1}$)

| Sector | $v$ | Zeros count | Positive $\bar k$-zeros |
|---|---:|---:|---|
| $\mathcal{L}_0^+$ | 4 | 0 | $[]$ |
| $\mathcal{L}_0^+$ | 8 | 1 | $[1.4142]$ ($\sqrt{2}$) |
| $\mathcal{L}_0^+$ | 12 | 2 | $[1.1514,\, 2.9452]$ |
| $\mathcal{L}_0^+$ | 16 | 3 | $[1.0248,\, 2.4495,\, 4.5771]$ (incl. $\sqrt{6}$) |
| $\mathcal{L}_0^+$ | 20 | 4 | $[0.9464,\, 2.1906,\, 3.8724,\, 6.2698]$ |
| $\mathcal{L}_2^+$ | 2 | 0 | $[]$ |
| $\mathcal{L}_2^+$ | 6 | 1 | $[0.7071]$ ($1/\sqrt{2}$) |
| $\mathcal{L}_2^+$ | 10 | 2 | $[0.5662,\, 2.1632]$ |
| $\mathcal{L}_2^+$ | 14 | 3 | $[0.5019,\, 1.7811,\, 3.7517]$ |
| $\mathcal{L}_2^+$ | 18 | 4 | $[0.4631,\, 1.5887,\, 3.1486,\, 5.4174]$ |

### Table 5: Case A — Semiclassical Bounce State ($\bar k_0=15, \sigma=3, \phi_B=0, v_B=30$, $\mathcal{L}_0^+$)
Diagonalization convergence: `diff_exp(v=100)` $= 1.28959\times 10^{-1}$ ($N=600$), $1.28957\times 10^{-1}$ ($N=1200$), $1.28956\times 10^{-1}$ ($N=1800$); `diff_exp(v=400)` $= 7.60555\times 10^{-3}$ ($N=600$), $7.60341\times 10^{-3}$ ($N=1200$), $7.60325\times 10^{-3}$ ($N=1800$). (Note: at $N=600$, $v=1600$ reflects off the box wall $v_{\max}=2400$; zero-box continuum backward-Jost agrees with $N=1800$ to $6.6\times 10^{-7}$–$4.7\times 10^{-6}$.)

| $v$ | $\frac{v}{8}D_0(v)$ | $\max_{\phi>0.5}\big|\frac{v}{4}P_\phi - P_{v,\mathrm{exp}}\big|$ | $v^2\times\text{diff}$ | $\max_{\phi>0.5}\big|P_{v,\mathrm{NW}} - P_{v,\mathrm{PW}}\big|$ | Continuum ord2 ($\phi>1.5$) | Continuum ord4 ($\phi>1.5$) |
|---:|---:|---:|---:|---:|---:|---:|
| 16 | $0.004995$ | $4.132\times 10^{-1}$ | $105.8$ | $7.704\times 10^{-3}$ | — | — |
| 20 | $0.057133$ | $1.022$ | $408.6$ | $9.005\times 10^{-3}$ | — | — |
| 32 | $1.950716$ | $1.095$ | $1121.4$ | $2.299\times 10^{-2}$ | — | — |
| 60 | $1.162173$ | $4.055\times 10^{-1}$ | $1459.7$ | $3.665\times 10^{-2}$ | $1.726\times 10^{-1}$ | $2.066\times 10^{-2}$ |
| 100 | $1.049623$ | $1.290\times 10^{-1}$ | $1289.6$ | $3.517\times 10^{-2}$ | $2.606\times 10^{-2}$ | $2.420\times 10^{-3}$ |
| 200 | $1.011708$ | $3.076\times 10^{-2}$ | $1230.4$ | $3.464\times 10^{-2}$ | $1.608\times 10^{-3}$ | $3.533\times 10^{-5}$ |
| 400 | $1.002899$ | $7.603\times 10^{-3}$ | $1216.5$ | $3.451\times 10^{-2}$ | $1.001\times 10^{-4}$ | $6.903\times 10^{-7}$ |
| 800 | $1.000735$ | $1.898\times 10^{-3}$ | $1214.8$ | $3.447\times 10^{-2}$ | $6.140\times 10^{-6}$ | $1.411\times 10^{-7}$ |
| 1600 | $1.000196$ | $4.771\times 10^{-4}$ | $1221.3$ | $3.447\times 10^{-2}$ | $4.340\times 10^{-7}$ | $1.299\times 10^{-7}$ |

*Note:* The ord2/ord4 column values use exact zero-box continuum backward-Jost evaluation ($n_k=2000, k\in[0.05,34], v_{\mathrm{start}}=6000$); the $\sim 1.3\times 10^{-7}$ residual floor at $v=1600$ is **genuine contracting-branch Hardy-tail interference** (from $c(0)\sim e^{-12.5} \approx 3.7\times 10^{-6}$), not quadrature/tail truncation (confirmed independently by isolating $h^{\mathrm{out}}$ at finer continuum resolution $k\in[0.005,42], n_k=4000, v_{\mathrm{start}}=12000$, where $|h^{\mathrm{out}}-\text{ord4}| \approx 8.7\times 10^{-11}$ while $|\text{full}-h^{\mathrm{out}}| \approx 1.19\times 10^{-7}$). At $v=800$, the wavepacket maximum ratio $\max((v/4)P_\phi)/\max(P_{v,\mathrm{exp}}) = 1.000564$ (compared to the single-mode leading term $1+2\bar k_0^2/v^2 = 1.000703$). Normalization checks: $\int P_{v,\mathrm{exp}}\,d\phi = 1.00000000$ and $\int P_{v,\mathrm{NW}}\,d\phi = 0.99998330$ at $v=400$ ($0.99996283$ at $v=16$). At $v=20 < v_B=30$, $(v/4)\max P_\phi = 0.1205$ vs $\max P_{v,\mathrm{exp}} = 1.4412$.

### Table 6: Case B — Narrow-$p_\phi$ State ($\bar k_0=15, \sigma=0.3$): Opposite Interference Fringes in $\mathcal{L}_0^+$ vs $\mathcal{L}_2^+$
Exact zero-box continuum integration (convergence: $n_k=400\to 800$ gives $1.75\times 10^{-13}$; $n_k=800, v_{\mathrm{start}}=4000 \to n_k=1600, v_{\mathrm{start}}=6000$ gives $4.35\times 10^{-12}$):

| $v$ ($\mathcal{L}_0^+$) | $\frac{v}{8}D_0(v)$ | $v$ ($\mathcal{L}_2^+$) | $\frac{v}{8}D_2(v)$ | $\max\big|\frac{v}{4}P_\phi^{(0)} - (P_{\mathrm{exp}}+P_{\mathrm{con}})\big|$ |
|---:|---:|---:|---:|---:|
| 80 | $1.902018$ | 78 | $0.632997$ | $0.30233$ |
| 100 | $1.777627$ | 98 | $0.316365$ | $0.26098$ |
| 104 | $1.099281$ | 102 | $0.579324$ | $0.03198$ |
| 108 | $0.391756$ | 106 | $1.403621$ | $0.20788$ |
| 120 | $1.669980$ | 118 | $0.620804$ | $0.22431$ |
| 140 | $0.717625$ | 138 | $1.550387$ | $0.09806$ |
| 200 | $0.594883$ | 198 | $1.301647$ | $0.13802$ |

*Because $S_0(\bar k) = -S_2(\bar k)$, $\mathcal{L}_0^+$ has a strong constructive fringe ($1.778$) precisely where $\mathcal{L}_2^+$ has destructive fringes ($0.316$ at $v=98$, $0.579$ at $v=102$) even at $v \gg v_B = 30$.*

### Table 7: Case C — Cat-Bounce Superposition ($\phi_{B,1}=-2, \phi_{B,2}=+2, \bar k_0=15, \sigma=3$, $\mathcal{L}_0^+$)
Zero-box continuum ($n_k=800\to 1600$ max diff $= 2.22\times 10^{-12}$):

| $v$ | $\frac{v}{8}D_0(v)$ | $\max_{\phi>0.5}\big|\frac{v}{4}P_\phi - P_{v,\mathrm{exp}}\big|$ | $\max_\phi\big|\frac{v}{4}P_\phi - (P_{v,\mathrm{exp}}+P_{v,\mathrm{con}})\big|$ |
|---:|---:|---:|---:|
| 100 | $0.625826$ | $0.09591$ | $1.16847$ |
| 200 | $1.059643$ | $0.03314$ | $0.15309$ |
| 400 | $1.002890$ | $0.00380$ | $0.00380$ |

*(At $v\approx 100 \approx 15 e^2$, expanding packet 1 and contracting packet 2 collide near $\phi=0$, producing $O(1)$ interference $1.16847$.)*

---

## 8. Scope and Limitations

- Results apply to **standard solvable LQC** (harmonic lapse $N=a^3$, flat $k=0$ FLRW + free massless scalar $\phi$, improved $\bar\mu$-scheme constraint Eq. (hc4) of `arXiv:0710.3565`).
- They do **not** cover: (a) the non-solvable proper-time ($N=1$) APS factor ordering (different inverse-volume coefficients); (b) nonzero scalar potential $V(\phi)$, curvature $k=\pm 1$, cosmological constant $\Lambda$, or anisotropies/inhomogeneities (where $\phi$ itself may fail to be monotonic); (c) the alternative symmetrized factor ordering in which $\mathcal{L}_\varepsilon^\pm$ decouple for all $\varepsilon\in(0,4)$ (only the `arXiv:0710.3565` Eq. (hc4) ordering was computed for $\varepsilon\in(0,2)$).
- For $\varepsilon\in(0,2)$, the $2\times 2$ scattering matrix $S^{(\varepsilon)}(\bar k)$ was computed numerically (converged to $\le 1.2\times 10^{-9}$) rather than in closed special-function form.
- For Theorem 1, the Cauchy contour proof establishes $\hat D_{\bar k} f^{(\varepsilon)}_{\bar k}(v) = v f^{(\varepsilon)}_{\bar k}(v)$ for all $v\in\mathcal{L}_\varepsilon^+$, and the exact orthogonality/completeness of $g^{(\varepsilon)}_{\bar k}$ is established analytically at $v=2,4$ and via exact $\hat\Theta_\Phi$ self-adjointness + large-$v$ Mellin normalization (and verified numerically to $4\times 10^{-16}$–$6\times 10^{-16}$ for $v,v'\le 16$); a full formal classification of all deficiency indices of $\hat D_{\bar k}$ on $C_c^\infty(\mathbb{R}_+)$ (beyond displaying the two distinct extensions $\hat D_{\bar k}^{(0)}$ and $\hat D_{\bar k}^{(2)}$) is not claimed.

---

## 9. Opened Sources

Full LaTeX source opened and read:
1. A. Ashtekar, A. Corichi, and P. Singh, *Robustness of key features of loop quantum cosmology*, Phys. Rev. D 77, 024046 (2008), `arXiv:0710.3565` (2010 revised source `2010version.tex`).
2. P. A. Höhn, *Switching internal times and a new perspective on the 'wave function of the universe'*, Universe 5, 116 (2019), `arXiv:1811.00611`.
3. P. A. Höhn, A. R. H. Smith, and M. P. E. Lock, *The Trinity of Relational Quantum Dynamics*, Phys. Rev. D 104, 066001 (2021), `arXiv:1912.00033` (downloaded; Sec. 3.2.2 discrete-spectrum clocks read).
4. K. Giesel, B.-F. Li, and P. Singh, *Towards a reduced phase space quantization in loop quantum cosmology with an inflationary potential*, Phys. Rev. D 102, 126024 (2020), `arXiv:2007.06597`.
5. S. Gielen and R. B. Neves, *Inflation in unimodular loop quantum cosmology*, `arXiv:2607.27344` (2026, `uniLQC_v2.tex`).

Downloaded (not quoted in detail):
6. P. A. Höhn and A. Vanrietvelde, *How to switch between relational quantum clocks*, New J. Phys. 22, 123048 (2020), `arXiv:1810.04153`.

Abstracts checked only (no internal equations quoted):
7. I. Agullo, A. Wang, and E. Wilson-Ewing, *Loop quantum cosmology: relation between theory and observations*, `arXiv:2301.10215` (2023).
8. S. Gielen and L. Menéndez-Pidal, *Singularity resolution depends on the clock*, Class. Quantum Grav. 37, 205018 (2020), `arXiv:2005.05357`.
9. S. Gielen and L. Menéndez-Pidal, *Unitarity, clock dependence and quantum recollapse in quantum cosmology*, Class. Quantum Grav. 39, 075011 (2022), `arXiv:2109.02660`.
10. W. Kamiński, J. Lewandowski, and T. Pawłowski, *Quantum constraints, Dirac observables and evolution: group averaging versus Schrödinger picture in LQC*, Class. Quantum Grav. 26, 245016 (2009), `arXiv:0907.4322`.
11. W. Kamiński and T. Pawłowski, *Cosmic recall and the scattering picture of Loop Quantum Cosmology*, Phys. Rev. D 81, 084027 (2010), `arXiv:1001.2663` (scattering picture of sLQC in $\phi$-clock).
12. G. A. Mena Marugán, J. Olmedo, and T. Pawłowski, *Prescriptions in Loop Quantum Cosmology: A comparative analysis*, `arXiv:1108.0829` (2011) (comparative LQC prescriptions).
13. D. A. Craig and P. Singh, *Consistent probabilities in loop quantum cosmology*, `arXiv:1306.6142` (2013) (consistent-histories bounce probability in $\phi$-clock sLQC).
