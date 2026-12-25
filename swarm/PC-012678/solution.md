# PC-012678: Uniqueness of the Euclidean AdS Data in the Holographic No-Boundary Proposal

## Verdict and Executive Summary

**Answer: NO in general.** Even for a fixed bulk Einstein–scalar theory, a fixed dual field theory, and a fixed renormalization prescription, the final real cosmological three-geometry and scalar field $(b, \chi)$ do **not** uniquely fix the Euclidean AdS (EAdS) cutoff data $(b_h, \chi_h)$ entering the semiclassical holographic no-boundary wave function
$$\Psi(b, b_h, \chi, \chi_h, \zeta) = \frac{1}{Z_{\rm QFT}(b_h, \chi_h, \zeta)} e^{\frac{i}{\hbar} S_{\rm ct}(b, \chi)}$$
(Eq. (5.24) / `\eqref{holonbwf}` in Lehners 2023, `arXiv:2303.08802`) without an additional choice of how to split the complex time contour (and, globally, a choice of saddle-point branch and contour homotopy class).

We establish a sharp **classification** combining exact analytic proofs (Cauchy homotopy, Fefferman–Graham expansions with and without logarithmic anomalies, exact hypergeometric connection formulas, and exact solutions of the top-down ABJM/$\cosh$ model) with arbitrary-precision `mpmath` Taylor-series complex ODE integration (up to order $p = 40$, 50-digit arithmetic, Hamiltonian constraint residual $2.4 \times 10^{-49}$, path independence $\sim 3 \times 10^{-30}$, cross-checked against `scipy` `DOP853` to $6 \times 10^{-15}$):

1. **Finite-cutoff non-uniqueness on a single saddle (Theorem 1 — exact, holds even in pure dS):** Cauchy's theorem leaves the total on-shell action $I_{\rm total}(b, \chi) = I_a + I_h + I_d$ invariant under moving the splitting point $\tau_a$ across any singularity-free open set in the asymptotic EAdS region. Consequently, $(b_h, \chi_h)$ sweeps out a continuous 2-real-parameter family (1-real-parameter along either the vertical line $x_a = x_r - \frac{\pi}{2H}$ or the real-3-metric EAdS locus $\Gamma_{\rm EAdS} = \{\operatorname{Re} a(\tau) = 0, \operatorname{Im} a(\tau) > 0\}$). Moreover:
   - The cutoff-rescaled datum $\tilde{\chi}_h = (b_h H)^{\lambda_-} \chi_h$ varies continuously with the split height $y_h$ as $\mathcal{O}(e^{-(\lambda_+ - \lambda_-)Hy_h})$, and the split-regulated action $I_a + I_{\rm ct}(\tau_a)$ differs from $\operatorname{Re} I_{\rm total}$ by a $y_h$-dependent remainder (exact in pure dS: $\frac{3\pi^2}{2H^3 b_h} - \frac{\pi^2}{4H^5 b_h^3} + \cdots$).
   - For any nonzero scalar with $m^2 \neq 2H^2$ (and even at $m^2 = 2H^2$ whenever $\beta \neq 0$), the straight vertical contour $x_a = x_r - \frac{\pi}{2H}$ fails to have a real negative-signature boundary 3-metric: $\operatorname{Re} a / \operatorname{Im} a \approx -\frac{1}{8}|\alpha|^2\sin(\pi\lambda_-)e^{-2\lambda_- Hy_h}$ (plus $-\frac{2}{9}\alpha_r\beta_r e^{-3Hy_h}$ at $m^2 = 2H^2$). Thus $\Gamma_{\rm EAdS} \neq \{x = x_a\}$.
   - Even if an external splitting rule (such as $b_h = b$ on $\Gamma_{\rm EAdS}$ or $y_h = y_f$) is fixed, $\tilde{\chi}_h$ differs from the local continuation $e^{-i\pi\lambda_-/2}(bH)^{\lambda_-}\chi$ by an interior-dependent, non-local VEV term proportional to $\beta(e^{-3iq\pi/2} - 1)(bH)^{-3q}$ (nonzero for every $0 < m^2 < \frac{9}{4}H^2$, where $q = \sqrt{1 - \frac{4m^2}{9H^2}} \in (0,1)$). Even in the exact linear test-field limit on rigid dS, $\phi_0$ tuned to enforce $\operatorname{Im}\phi(b) = 0$ induces a non-local dependence of $\chi_h(b_h; b, \chi)$ on the final radius $b$.

2. **Two homotopic EAdS legs on a single saddle (Theorem 2 — exact & verified to 29 digits):** For $m^2 = \frac{20}{9}H^2$ ($|\phi_0| = 0.8$, $y_f = 6.0$), *both* $x_a^- = x_r - \frac{\pi}{2H}$ and $x_a^+ = x_r + \frac{\pi}{2H}$ are reachable directly from the South Pole $\tau = 0$ without crossing any singularity (path difference $2.7 \times 10^{-29}$ in $a$, $2.2 \times 10^{-28}$ in $I$), giving negative-signature $S^3$ boundaries ($a^2 \to -b_h^2$) with **distinct** scalar sources $\tilde{\alpha}_h^\pm = e^{\pm i\pi\lambda_-/2}\tilde{\alpha}_{\rm dS}$ and distinct regulated actions ($I_{\rm reg}^- = -8.996 - 32.705i$ vs $I_{\rm reg}^+ = -10.412 - 41.204i$ at $y_h = 6$).

3. **Conditional UV asymptotic uniqueness — and sharp breakdowns (Theorem 3):**
   - **Positive case (fixed saddle branch, fixed homotopy class, fixed renormalization prescription, non-resonant $0 < m^2 < \frac{9}{4}H^2$):** As $y_h \to \infty$ with $\delta x(y_h) = \operatorname{Re}\tau_a - (x_r - \frac{\pi}{2H}) = o(1)$, the rescaled UV source $\tilde{\alpha}_h = \lim_{y_h\to\infty}(b_h H)^{\lambda_-}\chi_h = e^{-i\pi\lambda_-/2}\tilde{\alpha}_{\rm dS}$ is strictly independent of $y_h$, $\delta x(y_h)$, and the shape of the connecting contour $C_h$ inside the singularity-free asymptotic strip $|u| \ll 1$. (A fixed nonzero offset $\delta x \neq 0$ rotates $\tilde{\alpha}_h$ by $e^{i\lambda_- H\delta x}$ and rotates the boundary metric phase by $-2H\delta x$.)
   - **Finite-cutoff reality caveat for $2H^2 < m^2 < \frac{9}{4}H^2$:** Enforcing $\operatorname{Im}\phi(\tau_f) = 0$ at finite $y_f$ shifts $\theta_0$ and induces $\operatorname{Im}\alpha_r = \mathcal{O}(e^{-3qHy_f})$ because the subleading VEV $\beta$ is intrinsically complex (exact ${}_2F_1$ phase $e^{3iq\pi/2}$ in the linear limit). Verified numerically for $m^2 = \frac{20}{9}H^2$ across $y_f = 6, 8, 10, 12, 14$: $\operatorname{Im}\alpha_r$ halves every $\Delta y_f = 2$ ($e^{-2/3} = 0.5134$) while $\beta_r \to -11.03 - 7.67i$.
   - **Resonant masses in $0 < m^2 < 2H^2$ (log anomalies — refuting the unqualified claim in `1111.6090`):** Exact rational SymPy derivations show that at resonant masses where $n\lambda_- + 2\ell = 3$ ($n \ge 2, \ell \ge 0$), Fefferman–Graham expansions acquire logarithmic terms at $u^{\lambda_+}\ln u$ and $u^3 \ln u$ (verified for $m^2 = \frac{5}{4}H^2$, $m^2 = \frac{27}{16}H^2$, and $m^2 = 2H^2$ with $g_3\phi^3$). In particular, for pure quadratic $V = 3 + \frac{5}{8}\phi^2$ ($m^2 = \frac{5}{4}$, $\lambda_- = \frac{1}{2}$), $[a(a^2V - 3)]_{u^0} = \frac{1}{8}\alpha^2 c \neq 0$ (the $\alpha^6$ pieces cancel identically against the log coefficients!), so the horizontal contour $I_h$ yields a **nonzero finite real shift** $\operatorname{Re} I_h^{\rm fin} = \frac{\pi^3}{4}\alpha_r^2 c_r$ (predicted $4.04683$, measured $4.04760$ at $y_h = 6$) and $\operatorname{Im} I_a$ diverges as $4\pi^2(\frac{1}{8}\alpha_r^2 c_r) y_h = 2.57629\, y_h$ (measured $2.56166$ on $y_h \in [7,8]$).
   - **Exact BF bound ($m^2 = \frac{9}{4}H^2$):** $\lambda_- = \lambda_+ = \frac{3}{2}$ yields $\phi(u) \sim u^{3/2}(\alpha\ln u + \beta)$ and $[a(a^2V - 3)]_{u^0} = -\frac{1}{4}\alpha^2 c^3 \neq 0$. Thus $(b_h H)^{3/2}\chi_h$ diverges linearly in $y_h = \ln(b_h H)$ (verified across $y_h = 3 \to 10$) and acquires an anomaly shift $-\frac{i\pi}{2}\tilde{\alpha}_{\rm dS}$ across $C_h$.
   - **Above BF threshold ($m^2 > \frac{9}{4}H^2$):** $\lambda_\pm = \frac{3}{2} \pm i\nu$ ($\nu = \sqrt{m^2/H^2 - \frac{9}{4}}$). Under $x_r \to x_r - \frac{\pi}{2H}$, the two oscillatory modes acquire unequal real rescalings $e^{\mp \pi\nu/2}$ (ratio $e^{\pi\sqrt{3}/4} = 3.8976$ at $m^2 = 3H^2$), so $|(b_h H)^{3/2}\chi_h|$ oscillates persistently with $\mathcal{O}(1)$ amplitude across $y_h = 3 \to 9$ (`0.721, 0.099, 0.607, 0.874, 0.527, 0.197, 0.775`) and no UV source limit exists.

4. **Global branch non-uniqueness and non-dS models (Theorem 4):**
   - **ABJM/$\cosh$ model (`arXiv:2411.18396`):** The exact BPS family obeys the shift identity $\rho \to \rho + i\pi \implies (a_E, \varphi, z\tilde{z})_c \mapsto (-a_E, +\varphi, z\tilde{z})_{1/c}$ (verified to $51$ digits), crossing the metric-component pole $B$ at $\rho_B = 2i\arctan(c^{-1/2})$. The two branches $c$ and $1/c$ share the exact same asymptotic $\varphi_B$ and $\tilde{\alpha}_h$ (and dual sources), yet have opposite actions $I_{\rm reg}(1/c) = -I_{\rm reg}(c)$ (e.g., $\pm 23.6871$ at $c = 1/4, 4$) and **distinct** finite-cutoff $(b_h, \tilde{\chi}_h)$ at equal $\rho_h$ (`Im(tilde_chi_h) = 3.8329` vs `4.0051` at $\rho_h = 4.0$). We also verify the exact proper-time Ward identity $9c_3 - 2\bar{\alpha}\bar{\beta} = 0$ to $4.3 \times 10^{-47}$, note that `2411.18396` Eq. (2.6) truncates before the nonzero $e^{-3\rho}$ term (`c_3 = -4.096` at $c = 0.25$), and flag the typo in Eq. (2.17) ($c$ instead of $i\sqrt{c}$ in the $e^{-2t}$ term of $\varphi(t)$).
   - **Chaotic slow-roll inflation ($\Lambda = 0$, $V = \frac{1}{2}m^2\phi^2$):** There is no $y_h \to \infty$ EAdS limit; the real-3-metric locus $\Gamma_{\rm EAdS}$ curves continuously ($x_a - x_r = -1.070 \to -1.992$ over $y_h = 1.0 \to 3.2$, tracking $-\pi/(2H_{\rm eff}(y_h))$), and both $(b_h, \chi_h)$ and the split action mismatch $\operatorname{Re}(I_a + I_h) - \operatorname{Re} I_{\rm total}$ (`-0.715, -0.820, -0.769, -0.507, -0.079, 0`) drift continuously with $y_h$.
   - **Ekpyrotic contraction ($V = -V_0 e^{-c_e\phi}$, $c_e > \sqrt{6}$):** The scaling attractor $a(t) \propto (-t)^{2/c_e^2}$ has constant $\epsilon_H = c_e^2/2 > 3$ and diverging $|H(t)| = 2/(c_e^2 |t|) \to \infty$ at the crunch; no constant-curvature asymptotically EAdS region exists at all.

**Scope caveat:** Our analysis is strictly semiclassical (tree-level saddle points) and homogeneous/isotropic ($\mathcal{O}(4)$-invariant bulk, round $S^3$ boundary) in 4D Einstein–scalar gravity. We do not resolve non-perturbative QFT path-integral definitions, inhomogeneous/anisotropic saddles (beyond noting local FG scaling), or Picard–Lefschetz thimble selection of which saddles contribute to the Hartle–Hawking state.

---

## 1. Setup, Conventions, and Equations

We work in 4D Euclidean Einstein–scalar gravity with $8\pi G = 1$ (matching `2411.18396`; related to `1111.6090`'s $G = 1, \phi_{\rm HH} = \phi/\sqrt{6}$ by $I_E = 8\pi I_{\rm HH}$ and $V = 6 V_{\rm HH}$):
$$I_E = \int_M d^4x \sqrt{g}\left[-\frac{1}{2} R + \frac{1}{2}(\nabla\phi)^2 + V(\phi)\right] - \int_{\partial M} d^3x \sqrt{h}\, K,$$
with semiclassical wave function $\Psi \sim e^{-I_E/\hbar}$ (so $i S_L = -I_E$ matches `2303.08802`). For the complexified homogeneous isotropic ansatz $ds^2 = d\tau^2 + a(\tau)^2 d\Omega_3^2$, $\phi = \phi(\tau)$, $\tau \in \mathbb{C}$ (dots denote $d/d\tau$), the equations of motion are
$$\dot{a}^2 - 1 = \frac{a^2}{3}\left(\frac{1}{2}\dot{\phi}^2 - V(\phi)\right), \qquad \frac{\ddot{a}}{a} = -\frac{1}{3}\left(\dot{\phi}^2 + V(\phi)\right), \qquad \ddot{\phi} + 3\frac{\dot{a}}{a}\dot{\phi} - V'(\phi) = 0,$$
with South Pole (SP) regularity at $\tau = 0$: $a(0) = 0$, $\dot{a}(0) = 1$, $\phi(0) = \phi_0 \in \mathbb{C}$, $\dot{\phi}(0) = 0$. Using the Hamiltonian constraint, the on-shell action along any contour $C$ from $0$ to $\tau_f$ is
$$I_E[C] = 4\pi^2 \int_C d\tau \, a(\tau)\left[a(\tau)^2 V(\phi(\tau)) - 3\right].$$
For $V(\phi) = 3H^2 + \frac{1}{2}m^2\phi^2 + \cdots$ ($H > 0$), we set $H = 1$ without loss of generality and define the Fefferman–Graham (FG) variable $u \equiv e^{i\tau} = e^{-y + ix}$. The scalar characteristic exponents satisfy $\lambda^2 - 3\lambda + m^2 = 0$:
$$\lambda_\pm = \frac{3}{2}\left(1 \pm q\right), \qquad q = \sqrt{1 - \frac{4m^2}{9}}.$$
For non-resonant $0 < m^2 < \frac{9}{4}$, the general asymptotic solution is
$$a(u) = \frac{c}{u}\left(1 + \frac{u^2}{4c^2} - \frac{1}{8}\alpha^2 u^{2\lambda_-} + \cdots - \frac{m^2}{9}\alpha\beta\, u^3 + \cdots\right), \qquad \phi(u) = u^{\lambda_-}(\alpha + \cdots) + u^{\lambda_+}(\beta + \cdots),$$
where the Raychaudhuri/Hamiltonian constraint fixes $c_- = -\frac{1}{8}\alpha^2$ (matching `1111.6090`'s $-\frac{3}{4}\alpha_{\rm HH}^2$ under $\alpha^2 = 6\alpha_{\rm HH}^2$) and $c_3 = -\frac{m^2}{9}\alpha\beta$.

The minimal local counterterm matching $I_E$ (for non-resonant $m^2 \in (1, \frac{9}{4})$, i.e. $\lambda_- > 1$, plus pure dS) is
$$I_{\rm ct}(\tau) = -2\pi^2 i \left(2a^3 - 3a + \frac{\lambda_-}{2}a^3\phi^2\right).$$
Notice that on the dS line ($u = e^{-y + ix_r}$, $a = |c|e^{y} > 0$), $I_{\rm ct}$ cancels all divergences $u^{-3}, u^{-1}, u^{2\lambda_--3}$ in $I_a$ and leaves an explicit **finite, $u$-independent** term:
$$I_{\rm ct}\big|_{u^0} = -2\pi^2 i\left(\lambda_- - \frac{2m^2}{3}\right)c^3\alpha\beta = +2\pi^2 i\, q\lambda_-\, c^3\alpha\beta.$$
(For $m^2 = 2$, $q = \frac{1}{3}, \lambda_- = 1$: $+\frac{2\pi^2 i}{3}c^3\alpha\beta$ — note this enters identically in $I_{\rm ct}(\tau_a)$ and $I_{\rm ct}(\tau_r)$, so it cancels in $I_h$ while fixing the finite scheme offset between minimal subtraction and Legendre-shifted prescriptions such as $S_{\rm SUSY}$ in `2411.18396`.)

---

## 2. Analytical Proofs

### Theorem 1 (Finite-cutoff non-uniqueness of $(b_h, \chi_h)$ on a single saddle)

Fix $V(\phi) = 3 + \frac{1}{2}m^2\phi^2 + \mathcal{O}(\phi^3)$, a regular complex no-boundary saddle $(a, \phi)$ ending at $\tau_f = x_r + iy_f$ with $(a(\tau_f), \phi(\tau_f)) = (b, \chi) \in \mathbb{R}_+ \times \mathbb{R}$, and a fixed counterterm functional $I_{\rm ct}$. Let $C = C_a \cup C_h \cup C_d$ be any piecewise-smooth contour from $0$ to $\tau_f$ splitting at $\tau_a \in \mathcal{U}_{\rm EAdS}$, where $\mathcal{U}_{\rm EAdS}$ is a simply connected, singularity-free open neighborhood of the asymptotic EAdS strip $\{x = x_a = x_r - \frac{\pi}{2}, y \gg 1\}$.

1. **Continuous contour freedom:** Since $a(\tau)$ and $\phi(\tau)$ are holomorphic on $\mathcal{U}_{\rm EAdS}$ and satisfy the EOM identically, Cauchy's theorem gives $I_E[C_a \cup C_h \cup C_d] = I_E[C_0]$ independent of $\tau_a \in \mathcal{U}_{\rm EAdS}$ and of the joining point $\tau_b$. No equation from $(b, \chi)$ determines $\tau_a$; hence $(b_h, \chi_h) = (|a(\tau_a)|, \phi(\tau_a))$ sweeps out a continuous 2-real-parameter set (1-real-parameter on $\{x = x_a\}$ or on $\Gamma_{\rm EAdS} = \{\operatorname{Re} a(\tau) = 0, \operatorname{Im} a(\tau) > 0\}$).
   - *Pure dS ($a(\tau) = \sin\tau$, $\phi = 0$, $b = \cosh y_f$):* For any $y_h > 0$, $b_h = \sinh y_h$ satisfies $I_a + I_h + I_d = 4\pi^2(-1 + i\sinh^3 y_f)$ identically. Setting $y_h = y_f$ yields $b_h = \sqrt{b^2 - 1} < b$, while imposing $b_h = b$ forces $y_h = \operatorname{arsinh}(\cosh y_f) > y_f$. The exact Balasubramanian–Kraus-regulated EAdS action differs from $\operatorname{Re} I_{\rm total} = -4\pi^2$ by
     $$\Delta I_{\rm split}(b_h) = 4\pi^2\left[(1 + b_h^2)^{3/2} - b_h^3 - \frac{3}{2}b_h\right] = \frac{3\pi^2}{2 b_h} - \frac{\pi^2}{4 b_h^3} + \mathcal{O}(b_h^{-5}).$$

2. **Non-invariance of $\tilde{\chi}_h(y_h)$:** Along $x = x_a$ ($u_a = -i e^{-y_h + ix_r}$), writing $\alpha_r = \alpha e^{i\lambda_- x_r}$, $\beta_r = \beta e^{i\lambda_+ x_r}$, $c_r = c e^{-ix_r}$:
   $$\tilde{\chi}_h(y_h) \equiv |a(\tau_a)|^{\lambda_-}\phi(\tau_a) = c_r^{\lambda_-}\alpha_r e^{-i\pi\lambda_-/2} + c_r^{\lambda_+}\beta_r e^{-i\pi\lambda_+/2} e^{-3q y_h} + \mathcal{O}\!\left(e^{-2y_h}, e^{-2\lambda_- y_h}\right).$$
   Whenever $\beta_r \neq 0$ (generically forced by SP regularity), $\tilde{\chi}_h(y_h)$ varies continuously with $y_h$ at rate $e^{-3q y_h}$.

3. **Complex boundary 3-metric on the straight contour $x = x_a$:** Along $x = x_a$, $u_a^{2\lambda_-} = e^{-i\pi\lambda_-} e^{2i\lambda_- x_r} e^{-2\lambda_- y_h}$ and $u_a^3 = +i e^{3ix_r} e^{-3y_h}$. Therefore
   $$\frac{\operatorname{Re} a(x_a + iy_h)}{\operatorname{Im} a(x_a + iy_h)} = \operatorname{Im}\!\left(\frac{1}{8}\alpha_r^2 e^{-i\pi\lambda_-}\right) e^{-2\lambda_- y_h} + \operatorname{Re}\!\left(-\frac{m^2}{9}\alpha_r\beta_r\right) e^{-3y_h} + \cdots,$$
   which is nonzero whenever $\alpha_r \neq 0$ and $\lambda_- \notin \mathbb{Z}$ (e.g. all $2 < m^2 < \frac{9}{4}$), and still nonzero at $m^2 = 2$ ($\lambda_- = 1$) whenever $\operatorname{Re}(\alpha_r\beta_r) \neq 0$. Thus $\Gamma_{\rm EAdS}$ deviates from the straight vertical line $x = x_a$ by $\delta x_a(y_h) = -\operatorname{Re} a / \operatorname{Im} a + \cdots \neq 0$, producing distinct $(b_h, \chi_h)$ even at the same $y_h$.

4. **Non-locality even under a fixed splitting rule (e.g. $b_h = b$ or $y_h = y_f$):** Comparing $\tilde{\chi}_h$ at $b_h = b$ with the local asymptotic continuation $e^{-i\pi\lambda_-/2} b^{\lambda_-}\chi$ gives
   $$\tilde{\chi}_h - e^{-i\pi\lambda_-/2} b^{\lambda_-}\chi = c_r^{\lambda_+}\beta_r e^{-i\pi\lambda_-/2}\left(e^{-3iq\pi/2} - 1\right) e^{-3q y_f} + \mathcal{O}(e^{-2y_f}).$$
   Since $q \in (0,1)$ for all $0 < m^2 < \frac{9}{4}$, we have $\frac{3q\pi}{2} \in (0, \frac{3\pi}{2})$, so $e^{-3iq\pi/2} - 1 \neq 0$ everywhere inside the BF window. Because $\beta_r$ is determined globally by interior regularity at the SP, the finite-cutoff discrepancy cannot be removed by any local formula in $(b, \chi)$ alone.

5. **Exact linear test-field limit (rigid dS, ${}_2F_1$ proof):** On $a(\tau) = \sin\tau$, the unique SP-regular solution of $\ddot{\phi} + 3\cot\tau\,\dot{\phi} - m^2\phi = 0$ is
   $$\phi(\tau) = \phi_0\, {}_2F_1\!\left(\lambda_-, \lambda_+; 2; \sin^2\frac{\tau}{2}\right).$$
   - For $m^2 = 2$ ($\lambda_- = 1, \lambda_+ = 2$), ${}_2F_1(1, 2; 2; z) = (1-z)^{-1} = \frac{2}{1+\cos\tau}$, yielding the exact finite-cutoff map for all $b \ge 1, b_h \ge 0$:
     $$\chi_h(b_h; b, \chi) = \chi \frac{1 - i\sqrt{b^2 - 1}}{1 + \sqrt{1 + b_h^2}} \implies b_h \chi_h = -i(b\chi)\left(1 + \frac{i}{b} - \frac{1}{b_h} + \cdots\right).$$
     Both the split-cutoff term $-1/b_h$ and the non-local final-radius phase $+i/b$ appear explicitly.
   - For general $0 < m^2 < \frac{9}{4}$, the DLMF 15.8.2 connection formula at $z = \sin^2(\frac{\pi}{4} + \frac{iy}{2}) \sim \frac{i}{4}e^y$ gives
     $${}_2F_1(\lambda_-, \lambda_+; 2; z) \sim R_- e^{i\pi\lambda_-/2} (4e^{-y})^{\lambda_-} + R_+ e^{i\pi\lambda_+/2} (4e^{-y})^{\lambda_+}, \qquad R_\pm = \frac{\Gamma(\lambda_\mp - \lambda_\pm)}{\Gamma(\lambda_\mp)\Gamma(2-\lambda_\pm)} \in \mathbb{R}.$$
     Fixing the phase of $\phi_0$ to make the leading $e^{-\lambda_- y}$ coefficient real forces the subleading VEV to carry the intrinsically complex phase $e^{i\pi(\lambda_+ - \lambda_-)/2} = e^{3iq\pi/2}$. Enforcing $\operatorname{Im}\phi(y_f) = 0$ at finite $y_f$ therefore shifts $\arg\phi_0$ (and hence $\operatorname{Im}\alpha_r / \operatorname{Re}\alpha_r$) by $-\frac{R_+}{R_-}\sin(\frac{3q\pi}{2})(4e^{-y_f})^{3q}$.

### Theorem 2 (Multiple EAdS legs from $u \to \pm i u$)

For any saddle asymptotic to real dS along $x = x_r$, both shifts $x_a^\pm = x_r \pm \frac{\pi}{2}$ give $u_a^\pm = \pm i e^{-y + ix_r}$ and hence $a(u_a^\pm) \sim \mp i |c| e^y$, both producing a negative-signature $S^3$ metric $h_{ij} = a^2\gamma_{ij} \sim -b_h^2\gamma_{ij}$. However, the assigned scalar sources differ in phase: $\tilde{\alpha}_h^\pm = e^{\pm i\pi\lambda_-/2}\tilde{\alpha}_{\rm dS}$ (complex conjugates when $\tilde{\alpha}_{\rm dS} \in \mathbb{R}$). In pure dS ($\phi = 0$), both legs give the same $I_{\rm reg} = -4\pi^2$; with a scalar field, they assign distinct EAdS data (and in the ABJM/cosh model, shifting $\rho \to \rho + i\pi$ crosses the pole $B$ and switches $c \leftrightarrow 1/c$, mapping $I_{\rm reg} \mapsto -I_{\rm reg}$; in our quadratic model $m^2 = \frac{20}{9}$, both legs are directly homotopic to the SP without crossing any singularity!).

### Theorem 3 (Conditional UV uniqueness vs. resonant, BF, and heavy-scalar breakdowns)

1. **Uniqueness of the UV source on a fixed branch ($0 < m^2 < \frac{9}{4}$, non-resonant):** Suppose the saddle is fixed, $\tau_a(y_h) = x_a^- + \delta x(y_h) + iy_h$ stays in the singularity-free asymptotic strip $|u| \ll 1$ with $\delta x(y_h) \to 0$ as $y_h \to \infty$, and $C_h$ stays inside $|u| \ll 1$. Then $\lim_{y_h\to\infty} |a(\tau_a)|^{\lambda_-}\phi(\tau_a) = c_r^{\lambda_-}\alpha_r e^{-i\pi\lambda_-/2} = e^{-i\pi\lambda_-/2}\tilde{\alpha}_{\rm dS}$ exists and is independent of $y_h$, $\delta x(y_h)$, and $C_h$. A non-decaying offset $\delta x = \text{const} \neq 0$ rotates the limit by $e^{i\lambda_-\delta x}$ and rotates the boundary metric phase by $-2\delta x$, leaving $\delta x = 0$ uniquely selected by real negative-signature $h_{ij}$. For non-resonant masses (including all $2 < m^2 < \frac{9}{4}$ and even-$V$ $m^2 = 2$), $[a(a^2V - 3)]_{u^0} = 0$, there are no $\ln u$ terms, and $I_h$ gives zero finite contribution.

2. **Resonant masses in $0 < m^2 < 2$ (log anomalies):** Whenever $n\lambda_- + 2\ell = 3$ for symmetry-allowed integers $n \ge 2, \ell \ge 0$, compatibility of the FG equations forces logarithmic terms $b_{\rm log} u^{\lambda_+}\ln u$ in $\phi$ and $c_{\rm log} u^3\ln u$ in $a$. Exact rational SymPy verification (`fg_symbolic_proof.py`, Raychaudhuri residual identically $0$ in every case):

| Model ($H=1$, $V = 3 + \frac{1}{2}m^2\phi^2 + \frac{g_3}{3}\phi^3$) | $(\lambda_-, \lambda_+)$ | $b_{\rm log}$ ($u^{\lambda_+}\ln u$) | $c_{\rm log}$ ($u^3\ln u$) | $[a(a^2V - 3)]_{u^0}$ |
|---|---|---|---|---|
| $m^2 = \frac{20}{9}$, $g_3 = 0$ (non-resonant) | $(\frac{4}{3}, \frac{5}{3})$ | $0$ | $0$ | $0$ |
| $m^2 = 2$, $g_3 = 0$ or $g_4 = \frac{4}{9}$ | $(1, 2)$ | $0$ | $0$ | $0$ |
| $m^2 = 2$, $g_3 = 1$ (cubic resonance) | $(1, 2)$ | $-\alpha^2$ | $\frac{2}{9}\alpha^3$ | $0$ |
| $m^2 = \frac{27}{16}$, $g_3 = 0$ ($\phi^4$ resonance) | $(\frac{3}{4}, \frac{9}{4})$ | $\frac{9}{32}\alpha^3$ | $-\frac{27}{512}\alpha^4$ | $0$ |
| $m^2 = \frac{5}{4}$, $g_3 = 0$ ($\phi^6/R\phi^2$ resonance) | $(\frac{1}{2}, \frac{5}{2})$ | $-\frac{3\alpha(9\alpha^4 c^2 + 32)}{256 c^2}$ | $\frac{5\alpha^2(9\alpha^4 c^2 + 32)}{3072 c^2}$ | $+\frac{1}{8}\alpha^2 c$ |
| $m^2 = \frac{9}{4}$, $g_3 = 0$ (exact BF bound) | $(\frac{3}{2}, \frac{3}{2})$ | $\alpha$ (leading) | $-\frac{1}{8}\alpha^2 L^2 - \frac{1}{4}\alpha\beta L$ | $-\frac{1}{4}\alpha^2 c^3$ |

   Note that for $m^2 = \frac{5}{4}$, including $b_{\rm log}$ and $c_{\rm log}$ causes the $\alpha^6$ piece to cancel identically, leaving the pure curvature–scalar anomaly $C_{\rm anom} = \frac{1}{8}\alpha^2 c$. Integrating along $C_h$ ($\Delta x = \frac{\pi}{2}$) produces a **nonzero finite real contribution** $\operatorname{Re} I_h^{\rm fin} = 2\pi^3 C_{\rm anom} = \frac{\pi^3}{4}\alpha_r^2 c_r$, while $\operatorname{Im} I_a$ acquires a logarithmic divergence $+4\pi^2 C_{\rm anom} y_h$. This refutes the unqualified claim in `1111.6090` (Sec. 4.1, Sec. 6, App. A) that the analysis is unchanged for smaller positive masses and that $[I_h]_{\rm finite} = 0$ generally.

3. **BF bound ($m^2 = \frac{9}{4}$) and heavy scalars ($m^2 > \frac{9}{4}$):**
   - At $m^2 = \frac{9}{4}$, $\phi(u) \sim u^{3/2}(\alpha\ln u + \beta)$. Under $u \to -iu$, $\ln u \to \ln u - \frac{i\pi}{2}$, giving
     $$|a(\tau_a)|^{3/2}\phi(\tau_a) \sim c_r^{3/2}e^{-3i\pi/4}\left[\alpha_r\left(-y_h - \frac{i\pi}{2}\right) + \beta_r\right],$$
     which diverges linearly in $y_h = \ln(b_h)$ and carries a finite anomaly shift $-\frac{i\pi}{2}\alpha_r$ between $x_r$ and $x_a$.
   - For $m^2 > \frac{9}{4}$ ($\lambda_\pm = \frac{3}{2} \pm i\nu$, $\nu > 0$), $u_a^{\lambda_\pm} = e^{-3i\pi/4} e^{\pm \pi\nu/2} e^{-3y/2 \mp i\nu y}$. The two oscillatory modes suffer exponentially unequal real rescalings $e^{+\pi\nu/2}$ vs $e^{-\pi\nu/2}$, so $|a(\tau_a)|^{3/2}\phi(\tau_a)$ oscillates persistently with $\mathcal{O}(1)$ amplitude as $y_h \to \infty$ and no single UV source limit exists.

---

## 3. Numerical Results and Convergence

All computations run on 1 CPU thread (`OMP_NUM_THREADS=1`). Data files are stored in `submission/PC-012678/`.

### 3.1 Convergence and Verification (Model 3a: $m^2 = \frac{20}{9}$, $|\phi_0| = 0.8$, $\tau_a = x_a^- + 6i$)

`complex_ode_study.py` shoots in double precision (`scipy` `DOP853`, `rtol=atol=1e-13`), polishes in 42-digit `mpmath` Taylor integration, and evaluates the convergence table in 50-digit arithmetic (`p = 40` reference, one full order beyond the relied-on `p = 24`–`32`):

| Taylor order $p$ | tol ($10^{\text{exp}}$) | $|a - a_{40}|/|a_{40}|$ | $|\phi - \phi_{40}|/|\phi_{40}|$ | $|I - I_{40}|/|I_{40}|$ | Rel. constraint residual |
|---:|---:|---:|---:|---:|---:|
| 16 | $-18$ | $3.08\times 10^{-21}$ | $9.67\times 10^{-20}$ | $1.28\times 10^{-19}$ | $1.40\times 10^{-24}$ |
| 24 | $-26$ | $5.01\times 10^{-30}$ | $8.78\times 10^{-27}$ | $1.20\times 10^{-28}$ | $6.74\times 10^{-32}$ |
| 32 | $-36$ | $6.09\times 10^{-41}$ | $1.48\times 10^{-36}$ | $1.58\times 10^{-39}$ | $1.62\times 10^{-41}$ |
| 40 | $-44$ | $0$ (ref) | $0$ (ref) | $0$ (ref) | $2.37\times 10^{-49}$ |

Cross-checks at the shot endpoint ($\theta_0 = -2.1727536774909187$, $x_r = 1.63558516968434417$, $b = 196.4801641508879811$, $\chi = 0.0031322428041272312$, $\operatorname{Im} a / |a| = 3.36\times 10^{-28}$, $\operatorname{Im}\phi / |\phi| = 4.84\times 10^{-28}$):
- Independent `DOP853` vs `mpmath`: relative diffs $6.05\times 10^{-15}$ ($a$), $1.40\times 10^{-14}$ ($\phi$), $1.02\times 10^{-13}$ ($I$).
- 3-path Cauchy invariance of $I_{\rm total}$ (dS L-contour vs EAdS L-contour at $y_h = 4$ vs direct diagonal): $3.16\times 10^{-30}$ and $3.09\times 10^{-30}$.
- Linear test-field check ($|\phi_0| = 0.01$, $y_f = 6$) against exact ${}_2F_1(\frac{4}{3}, \frac{5}{3}; 2; \sin^2(\tau/2))$: relative diff $1.50\times 10^{-5}$ (pure $\mathcal{O}(\phi_0^2)$ backreaction).

### 3.2 Model 1: Pure de Sitter ($V = 3$, $y_f = 4.0$, $b = 27.3082328$, $\operatorname{Re} I_{\rm total} = -4\pi^2 = -39.4784176044$)

From `data_exact_models.json` (60-digit `mpmath`):

| Split choice | $y_h$ | $b_h = \sinh y_h$ | $b_h / b$ | $I_{\rm reg}^{\rm BK}(b_h)$ | $\Delta I_{\rm split} = I_{\rm reg}^{\rm BK} - \operatorname{Re} I_{\rm total}$ | 2-term asym. error |
|---|---:|---:|---:|---:|---:|---:|
| $y_h = 1.0$ | $1.0000$ | $1.1752$ | $0.0430$ | $-28.0946$ | $+11.3839$ | $3.07\times 10^{-1}$ |
| $y_h = 2.0$ | $2.0000$ | $3.6269$ | $0.1328$ | $-35.4468$ | $+4.0316$ | $1.42\times 10^{-3}$ |
| $y_h = y_f$ (horizontal) | $4.0000$ | $27.2899$ | $0.9993$ | $-38.9361$ | $+0.5424$ | $6.11\times 10^{-8}$ |
| $b_h = b$ (matched) | $4.0007$ | $27.3082$ | $1.0000$ | $-38.9364$ | $+0.5420$ | $6.09\times 10^{-8}$ |
| $y_h = 6.0$ (overshoot) | $6.0000$ | $201.7132$ | $7.3865$ | $-39.4050$ | $+0.0734$ | $2.77\times 10^{-12}$ |
| $y_h = 8.0$ (overshoot) | $8.0000$ | $1490.4788$ | $54.580$ | $-39.4685$ | $+0.0099$ | $1.26\times 10^{-16}$ |

### 3.3 Model 2: Exact ABJM / $\cosh$ Supergravity Model (`arXiv:2411.18396`, $L=1$, $m^2 = 2$)

From `data_exact_models.json` and `data_abjm_extra.json` (50–60 digits). For $c = 0.25$ and $1/c = 4.0$, both yield the identical asymptotic datum $\varphi_B = 3.919183588453$ and opposite actions $I_{\rm reg}^{\rm SUSY} = \pm 4\pi^2\frac{1-c}{1+c} = \pm 23.687050562$ ($I_{\rm reg}^{\rm non\text{-}SUSY} = \pm 4\pi^2(\frac{1-c}{1+c})^3 = \pm 8.527338203$):

| $\rho_h$ | $b_h$ ($c=0.25$) | $\operatorname{Im}\tilde{\chi}_h$ ($c=0.25$) | $\operatorname{Im}\tilde{\chi}_h$ ($c=4.0$) | $\Delta I_{\rm SUSY}$ ($c=0.25$) | $\Delta I_{\rm SUSY}$ ($c=4.0$) |
|---:|---:|---:|---:|---:|---:|
| $1.5$ | $2.2061$ | $2.8598$ | $4.9108$ | $+0.1974$ | $-21.2767$ |
| $2.5$ | $6.0928$ | $3.5303$ | $4.3009$ | $-0.6314$ | $-3.2972$ |
| $4.0$ | $27.3011$ | $3.8329$ | $4.0051$ | $-0.3049$ | $-0.4352$ |
| $6.0$ | $201.7147$ | $3.9075$ | $3.9308$ | $-0.0484$ | $-0.0508$ |
| $8.0$ | $1490.4790$ | $3.9176$ | $3.9208$ | $-0.0067$ | $-0.0067$ |

Key verified facts:
- Exact shift identity ($\rho = 3.5, c = 0.25$): $a_E(\rho + i\pi, c)/a_E(\rho, 1/c) = -1 - 1.01\times 10^{-51}i$, $|z\tilde{z}(\rho+i\pi, c) - z\tilde{z}(\rho, 1/c)| = 5.25\times 10^{-54}$, crossing the pole $B$ at $\rho_B = 2i\arctan(c^{-1/2}) = 2.2142974i$ ($c = 0.25$) or $0.9272952i$ ($c = 4.0$).
- Exact proper-time Ward identity $9c_3 - 2\bar{\alpha}\bar{\beta} = 0$ verified to $\le 8.1\times 10^{-47}$ for $c = 0.25, 0.5, 1, 2, 4$. Notably, in coordinate $\rho$ (and proper time $w$), the $e^{-3\rho}$ coefficient is **nonzero** for $c \neq 1$ (`F_u3 = -3.072, c3 = -4.096` at $c = 0.25$; opposite sign at $c = 4.0$; $0$ at $c = 1.0$) — `2411.18396` Eq. (2.6) writes $e^{-2\rho} + \cdots$ and thus truncates before this nonzero $e^{-3\rho}$ term. Along the straight dS line $\operatorname{Im}\rho = \frac{\pi}{2}$ at $b = 50$, $\operatorname{Im}\varphi = +4.703\times 10^{-4}$ ($c = 0.25$) and $-4.703\times 10^{-4}$ ($c = 4.0$), matching $\sqrt{6}\cdot\frac{8\sqrt{c}(1-c)}{(1+c)^2} e^{-2t}$ (flagging the typo in `2411.18396` Eq. (2.17), which writes $c$ instead of $i\sqrt{c}$ in the $e^{-2t}$ term of $\varphi(t)$).
- For complex $c = e^{i\theta}$ ($|\varphi_B| > 2\sqrt{6}$), $I_{\rm reg}^{\rm SUSY} = -4\pi^2 i \tan(\theta/2)$ is purely imaginary (`-22.7929i` at $\theta = \pi/3$, `-68.3786i` at $\theta = 2\pi/3$) and the interior metric $g_{\rho\rho}$ along real $\rho$ is complex, with the singularity $B$ displaced onto $\rho_B = 2\operatorname{atanh}(i e^{-i\theta/2}) = 0.5493 + 1.5708i$ ($\theta = \pi/3$) or $1.3170 + 1.5708i$ ($\theta = 2\pi/3$).

### 3.4 Model 3a: Non-Resonant Quadratic ($m^2 = \frac{20}{9}$, $\lambda_- = \frac{4}{3}$, $\lambda_+ = \frac{5}{3}$, $|\phi_0| = 0.8$, $y_f = 6.0$)

From `data_ode_models.json`. Asymptotic constants extracted at $y = 12$: $c_r = 0.487023 + 2.31\times 10^{-9}i$, $\alpha_r = 10.6648 + 1.1406i$, $\beta_r = -9.8094 - 8.4277i$, $\tilde{\alpha}_h^- = -1.6648 - 3.7575i$:

| Split | $\tau_a$ | $|a(\tau_a)|$ | $\operatorname{Re} a / \operatorname{Im} a$ | $\tilde{\chi}_h = |a(\tau_a)|^{4/3}\phi(\tau_a)$ | $|\tilde{\chi}_h - \tilde{\alpha}_h^-|$ | $\operatorname{Re} I_{\rm reg}$ | $\operatorname{Im} I_{\rm reg}$ |
|---|---|---:|---:|---|---:|---:|---:|
| S2 ($y_h=2$) | $x_a^- + 2i$ | $3.5514$ | $+1.03\times 10^{-2}$ | $-0.7987 - 1.4041i$ | $2.5077$ | $-25.875$ | $-15.147$ |
| S2 ($y_h=4$) | $x_a^- + 4i$ | $26.5838$ | $+1.25\times 10^{-4}$ | $-1.2321 - 2.5261i$ | $1.3052$ | $-15.128$ | $-27.394$ |
| S1 ($y_h=6$) | $x_a^- + 6i$ | $196.4780$ | $+8.64\times 10^{-7}$ | $-1.4427 - 3.1247i$ | $0.6706$ | $-8.996$ | $-32.705$ |
| S4 ($\Gamma_{\rm EAdS}, y=6$) | $(x_a^- - 8.64\times 10^{-7}) + 6i$ | $196.4780$ | $7.9\times 10^{-34}$ | $-1.4428 - 3.1247i$ | — | — | — |
| S3 ($\Gamma_{\rm EAdS}, b_h=b$) | $(x_a^- - 8.64\times 10^{-7}) + 6.000011i$ | $196.4802$ | $8.2\times 10^{-31}$ | $-1.4428 - 3.1247i$ | — | — | — |
| S2 ($y_h=8$) | $x_a^- + 8i$ | $1451.7952$ | $+1.85\times 10^{-10}$ | $-1.5508 - 3.4326i$ | $0.3443$ | $-5.779$ | $-35.333$ |
| S2 ($y_h=9$) | $x_a^- + 9i$ | $3946.3888$ | $-4.39\times 10^{-9}$ | $-1.5831 - 3.5247i$ | $0.2467$ | $-4.808$ | $-36.116$ |
| **Opposite leg $x_a^+$** | $x_r + \frac{\pi}{2} + 6i$ | $196.4780$ | $-1.17\times 10^{-6}$ | **$-1.7627 + 3.4447i$** | — | **$-10.412$** | **$-41.204$** |

Key checks:
- $|\tilde{\chi}_h - \tilde{\alpha}_h^-|$ decays by exact factor $e^{1/3} = 1.39561$ per unit $\Delta y_h$ (`0.9358/0.6706 = 1.3954`, `0.6706/0.4805 = 1.3956`, `0.4805/0.3443 = 1.3956`, `0.3443/0.2467 = 1.3956`).
- S3 ($b_h = b$ on $\Gamma_{\rm EAdS}$) differs from the naive local continuation $e^{-i\pi\lambda_-/2} b^{4/3}\chi$ by $0.3461 - 0.0263i$ (~10%), matching the leading non-local $\beta$ formula $0.2723 - 0.0206i$.
- Fixed angle offset $\delta x = 0.1$: $\tilde{\chi}_h / \tilde{\alpha}_h^- \to e^{i(4/3)(0.1)} = 0.9911 + 0.1329i$ (already $0.9099 + 0.1125i$ at $y_h = 8$) while $\arg(a)/\pi = 0.4682 \neq 0.5$; decaying offset $\delta x = 0.5 e^{-y_h}$ restores $\arg(a)/\pi \to 0.5$ and ratio $\to 1$.
- Finite-$y_f$ reality shift (`y_f = 6, 8, 10, 12, 14` from `DOP853`): $\operatorname{Im}\alpha_r = 1.1406, 0.5605, 0.2809, 0.1424, 0.0726$ (decaying as $e^{-y_f/3}$), while $\beta_r = (-9.81-8.43i) \to (-10.96-7.72i)$ stays intrinsically complex.
- Opposite leg $x_a^+$ is reached directly from the SP with zero branch cut crossed (`diff_SP_vs_dS_a_rel = 2.72e-29`, `diff_SP_vs_dS_I_rel = 2.21e-28`).
- Global scan at $y_f = 6.0$ over $|\phi_0| \in [0.1, 2.0]$ on the positive-$\phi_0$ HH branch: $\tilde{\alpha} \approx b^{4/3}\chi$ increases monotonically (`0.474 -> 24.362`), showing no fold bifurcation on that tested interval (contrast with `2411.18396`'s $c \leftrightarrow 1/c$ degeneracy and Model 3d).

### 3.5 Model 3b (Resonant $m^2 = \frac{5}{4}$), Model 3c (BF Bound $m^2 = \frac{9}{4}$), Model 3d ($m^2 = 3$), Model 4 ($\Lambda = 0$), and Model 5 (Ekpyrotic)

- **Model 3b ($m^2 = \frac{5}{4}$, $\lambda_- = \frac{1}{2}$, $|\phi_0| = 0.6$, $y_f = 6.0$):** After subtracting the power-law divergences $u^{-3}, u^{-2}, u^{-1}$ from $I_h$ (with $c_r, \alpha_r$ extracted at $y = 12$) using the corrected signs in `patch_checks.py` (which supersedes the sign-flipped `Re_Ih_finite_extracted` column in `data_ode_models.json`’s `model3b_m2_5_4_resonant` entry, e.g. `-6.54e8` at $y_h = 6$), at $y_h = 6$ we obtain $\operatorname{Re} I_h^{\rm fin} = 4.04760$, $\operatorname{Im} I_h^{\rm fin} = 0.000734$, matching the exact log-term SymPy prediction $2\pi^3(\frac{1}{8}\alpha_r^2 c_r) = 4.04683$ to relative error $2.5\times 10^{-4}$ (limited by $\mathcal{O}(e^{-24})$ extraction of $c_r$ at $y=12$ amplified by $e^{18}$), and $\Delta \operatorname{Im} I_a(7 \to 8) - \text{div} = 2.5617$ vs exact $4\pi^2(\frac{1}{8}\alpha_r^2 c_r) = 2.5763$ (relative error $0.57\%$). All values are saved in `data_patch_checks.json`.
- **Model 3c ($m^2 = \frac{9}{4}$, BF bound, $|\phi_0| = 0.6$, $y_f = 6.0$):** $\tilde{\chi}_h(y_h) = |a|^{3/2}\phi$ grows linearly across $y_h = 3, 4, 5, 6, 8, 10$: $(-1.273 - 2.156i), (-1.751 - 3.064i), (-2.228 - 3.977i), (-2.705 - 4.890i), (-3.660 - 6.718i), (-4.614 - 8.545i)$ (constant slope $-0.4773 - 0.9137i$ per $\Delta y_h = 1$).
- **Model 3d ($m^2 = 3$, $\nu = \frac{\sqrt{3}}{2}$, $|\phi_0| = 0.5$, $y_f = 6.0$):** $|a|^{3/2}|\phi|$ along $x = x_a^-$ oscillates persistently with $\mathcal{O}(1)$ amplitude across $y_h = 3 \to 9$: `0.721, 0.099, 0.607, 0.874, 0.527, 0.197, 0.775`. Also, along the dS line $x = x_r$ of `s1`, $\operatorname{Im}\phi$ vanishes at the tuned slice $y_f = 6.0$ (`-8.4e-19`) but becomes nonzero immediately afterward (`-5.93e-5` at $y = 7.5$, `-3.36e-6` at $y = 9.0$), reflecting the absence of a continuous 1-parameter family of classical real-scalar histories below the EAdS BF bound; in the 1D scan at $y_f = 6$ over $|\phi_0| \in [0.2, 2.2]$ no sign-change fold of $\chi$ was found (while $|\phi_0| \ge 2.4$ hits a negative-$a$ regime).
- **Model 4 ($\Lambda = 0$, $V = \frac{1}{2}\phi^2$, $|\phi_0| = 4.0$, $y_f = 3.2$, $b = 15.357$, $\chi = 1.813$, $\operatorname{Re} I_{\rm total} = -11.975$):** On $\Gamma_{\rm EAdS}$, $(x_a - x_r, b_h, \chi_h, \operatorname{Re}(I_a + I_h) - \operatorname{Re} I_{\rm total})$ varies continuously across slow roll:
  - $y_h = 1.0$: $(-1.070, 1.451, 3.489 - 0.893i, -0.715)$ ($\epsilon_{\rm SR} = 0.0083$, $-\pi/2H_{\rm eff} = -1.158$)
  - $y_h = 2.0$: $(-1.351, 6.262, 2.729 - 1.077i, -0.769)$ ($\epsilon_{\rm SR} = 0.0146$, $-\pi/2H_{\rm eff} = -1.359$)
  - $y_h = 3.0$: $(-1.846, 21.682, 1.927 - 1.442i, -0.079)$ ($\epsilon_{\rm SR} = 0.0287$, $-\pi/2H_{\rm eff} = -1.827$)
  - $y_h = 3.2$: $(-1.992, 27.686, 1.762 - 1.551i, 3.5\times 10^{-25})$ ($\epsilon_{\rm SR} = 0.0338$, $-\pi/2H_{\rm eff} = -1.960$).
  (Note: the naive instantaneous BK counterterm using only $H_{\rm loc} = |\dot{a}/a|$ omits the scalar counterterm and therefore diverges in `Re_Ia_plus_Ict_inst`; the key result is the continuous curvature of $\Gamma_{\rm EAdS}$ and absence of any $y_h \to \infty$ EAdS limit.)
- **Model 5 (ekpyrotic $V = -e^{-\sqrt{8}\phi}$):** Analytic scaling attractor $a(t) = (-t)^{1/4}$, $\phi(t) = \frac{1}{\sqrt{2}}\ln(-t) + \text{const}$ has constant $\epsilon_H = c_e^2/2 = 4 > 3$ and $|H(t)| = 1/(4|t|) \to \infty$ at the crunch, admitting no constant-curvature asymptotically EAdS regime at all.

---

## 4. Literature Comparison and Reproducibility

- **Opened sources:** Lehners (`arXiv:2303.08802`, Secs. 3.4 & 5.1, posing this exact question); Hertog, Pauwels, Venken (`arXiv:2411.18396`, exact ABJM/$\cosh$ 1-parameter family with $c \leftrightarrow 1/c$); Hertog & Hartle (`arXiv:1111.6090`, Secs. 3–7 & App. A); Hartle, Hawking, Hertog (`arXiv:1205.3807`, `arXiv:1207.6653`); Hertog & van der Woerd (`arXiv:1509.03291`, slow-roll curved AdS contour); Conti, Hertog, Vreys (`arXiv:1707.09663`, minimal holographic renormalization); Liu (`arXiv:1412.1819`, 3D Riemann-surface branch points & non-fundamental saddles); Honda & Shinmyo (`arXiv:2609.10677`, AdS/dS cutoff dictionary & Stokes phenomena in pure 3D gravity / Liouville); Hertog, Janssen, Karlsson (`arXiv:2408.02652`, abstract only — KSW constraints on anisotropy).
- **What is new here:** To our knowledge, no opened paper performs the systematic contour-splitting classification and numerical verification answering `2303.08802` Sec. 5.1 — namely: (i) proving finite-cutoff $(b_h, \chi_h)$ non-uniqueness, straight-line metric complexity ($\Gamma_{\rm EAdS} \neq \{x = x_a\}$), and non-locality of the $\beta(e^{-3iq\pi/2} - 1)$ term even under fixed splitting rules; (ii) demonstrating two directly SP-homotopic EAdS legs ($x_a^\pm = x_r \pm \frac{\pi}{2}$) assigning distinct EAdS data on a single quadratic-potential saddle; (iii) discovering the exact resonant-mass log-anomaly term $\operatorname{Re} I_h^{\rm fin} = \frac{\pi^3}{4}\alpha_r^2 c_r$ at $m^2 = \frac{5}{4}H^2$ (with $\alpha^6$ cancellation) and non-zero BF-bound term $-\frac{1}{4}\alpha^2 c^3$ at $m^2 = \frac{9}{4}H^2$, refuting the unqualified $[I_h]_{\rm finite} = 0$ claim of `1111.6090`; and (iv) quantifying the finite-$y_f$ reality shift $\operatorname{Im}\alpha_r \sim e^{-3qy_f}$, the exact linear $m^2 = 2$ finite-cutoff map, and the `2411.18396` shift identity / $e^{-3\rho}$ proper-time Ward check.

**Reproduction commands (from workspace root, 1 CPU thread):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-012678/exact_models.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-012678/abjm_extra.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-012678/fg_symbolic_proof.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-012678/complex_ode_study.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-012678/patch_checks.py
```
(Note: `complex_ode_study.py` imports `complex_ode_models.py` from the same folder and writes `data_ode_models.json` (~10 min on 1 CPU thread due to 42–50 digit `mpmath` integration). `patch_checks.py` writes `data_patch_checks.json`, reproducing the corrected Model 3b $y_h = 6$ anomaly extraction — superseding the sign-flipped `div_m3, div_m1` subtraction in `data_ode_models.json` — and Model 3a $y_f = 6\text{--}14$ scaling.)
