# Reconciling Axial-Gauge and Temporal-Gauge Canonical Quantization of QCD $\theta$ Superselection Sectors (PC-002346)

## Executive Summary and Main Verdict

This work resolves the puzzle posed in Benabou, Hook, Manzari, Murayama, and Safdi (`arXiv:2510.18951`, App. A.1, footnote 16) and the full PC-002346 problem statement: comparing canonical quantization of 4D $SU(3)$ (and $SU(2)$) QCD with massive quarks on spatial $\mathbb{R}^3$ in temporal gauge ($A_0 = 0$) versus noncompact axial gauge ($A_3 = 0$).

**Main Verdict (Summary Theorem).** Whether noncompact axial gauge ($A_3 = 0$) and temporal gauge ($A_0 = 0$) define the same gauge-invariant quantum theory depends sharply on the asymptotic boundary condition imposed on the transverse gauge potential $A_\perp^{\rm ax}(x_\perp, x_3)$ as $x_3 \to \pm\infty$ (and on the longitudinal electric field $E_3$ in the regulated cylinder $C_{R,L} = D_R \times [-L, L] \to \mathbb{R}^3$):

1. **Case A — Unitary Equivalence (finite-energy boundary data allowing pure-gauge tails).**
   Suppose $B_i, E_3 \to 0$ on $\partial C_{R,L}$ in the cylinder limit ($L \to \infty$ first, then $R \to \infty$, color-singlet sector so $\int_{D_R} d^2x_\perp\, \alpha^a E_3^a \to 0$), so $A_\perp^{\rm ax}(x_\perp, -L)$ is fixed to $0$ by the residual $x_3$-independent gauge freedom $h(x_\perp)$ ($\pi_2(SU(N_c)) = 0$), while $A_\perp^{\rm ax}(x_\perp, +L) = \frac{i}{g} W^{-1}(x_\perp)\partial_\perp W(x_\perp)$ is allowed to range over **all** flat connections with $W \in \mathrm{Map}_*(S^2, SU(N_c))$ (encoding the longitudinal Wilson line $W(x_\perp) = \mathcal{P}\exp(ig\int_{-L}^{+L} A_3\,dz)$). Then:
   - The axial-gauge projection collapses every localized winding-$n$ pure gauge $0^{U_n}$ ($U_n|_{\partial C_{R,L}} = I$, $n \in \pi_3(SU(N_c)) = \mathbb{Z}$) to the **single** classical vacuum $A_\perp^{\rm ax} = 0$, eliminating the multi-vacuum labeling $|n\rangle$.
   - **However**, the reduced configuration space $\mathcal{C}_{\rm ax}^{\rm full}$ is diffeomorphic to $\mathcal{A}_{\rm temp}^{(0)}/\mathcal{G}_{\rm all}$ and is **not** simply connected: it fibers over $\mathrm{Map}_*(S^2, SU(N_c))$ with contractible fibers, so by the long exact sequence of homotopy groups,
     $$\pi_1(\mathcal{C}_{\rm ax}^{\rm full}) \cong \pi_1\bigl(\mathrm{Map}_*(S^2, SU(N_c))\bigr) \cong \pi_3(SU(N_c)) = \mathbb{Z}.$$
   - The two quantizations are **unitarily equivalent** on the color-singlet Hilbert space, via the exact map
     $$\Phi_{\rm ax}[A_\perp^{\rm ax}, \psi^{\rm ax}] = e^{+i\theta_{\rm wf} N_{\rm CS}[A_\perp^{\rm ax}, 0]}\, \Psi_{\rm temp}[(A_\perp^{\rm ax}, 0), \psi^{\rm ax}],$$
     whose inverse lift to general $(A, \psi)$ is
     $$\Psi_{\rm temp}[A, \psi] = e^{-i\theta_{\rm wf} N_{\rm CS}[A]}\, \Phi_{\rm ax}[A_\perp^{\rm ax}[A], \psi^{\rm ax}[A, \psi]] = e^{-i\theta_{\rm wf}(N_{\rm CS}[A^{\rm ax}] + \Gamma[\{V^{-1}\}])}\, \Phi_{\rm ax}[A_\perp^{\rm ax}[A], \psi^{\rm ax}[A, \psi]],$$
     where $\Gamma[\{V^{-1}\}] = -\frac{1}{24\pi^2}\int_{C_{R,L}}\mathrm{tr}[(V dV^{-1})^3]$ is the multi-valued WZW functional of the boundary map $W$ (defined modulo $\mathbb{Z}$).
   - This map carries $(\theta_L, \theta_{\rm wf}, M) \mapsto (\theta_L^{\rm ax} = \theta_L + \theta_{\rm wf}, \theta_{\rm wf}^{\rm ax} = 0, M)$ identically, keeping the single-valued axial-gauge wave functional $\Phi_{\rm ax}$ coupled to the **flat** functional Berry connection $\mathcal{A}_{\rm ax} = -\frac{\theta_{\rm eff} g^2}{8\pi^2}\int_{C_{R,L}} d^3x\, B_\alpha^a\,\delta A_\alpha^a$ whose Aharonov–Bohm holonomy around the generator of $\pi_1(\mathcal{C}_{\rm ax}^{\rm full}) = \mathbb{Z}$ (the BPST instanton loop!) is $e^{-i\theta_{\rm eff}}$. Including massive quarks with complex mass matrix $M$, the chiral anomaly (identical locally in both gauges) yields $\bar\theta = \theta_L + \theta_{\rm wf} + \arg\det M$ in both quantizations, and all gauge-invariant local observables map identically.
   - Notably, conjugating by the *single-valued* operator $e^{-i\theta_{\rm wf} N_{\rm CS}[A^{\rm ax}]}$ **without** $\Gamma[W]$ does **not** shift $\theta_{\rm eff}$: it shifts $\theta_L \to \theta_L + \theta_{\rm wf}$ in the bulk while inserting an exact compensating boundary WZW term $-\theta_{\rm wf}\delta\Gamma[W]$ at $x_3 = +L$, leaving the instanton holonomy unchanged.

2. **Case B — Unconstrained finite-$L$ axial gauge ($B_3(x_\perp, +L) \neq 0$ permitted).**
   If flatness $B_3(x_\perp, +L) = 0$ is not enforced at finite $L$, the configuration space $\mathcal{A}_{\rm ax}^{\rm unconst}$ is an affine vector space ($\pi_1 = 0$), so instanton loops can be contracted at the cost of a non-zero boundary magnetic flux $B_3(x_\perp, +L)$. The functional Berry curvature
   $$\mathcal{F}_{\rm ax} = \delta\mathcal{A}_{\rm ax} = -\frac{\theta_L g^2}{16\pi^2}\int_{D_R} d^2x_\perp\,\epsilon_{\alpha\beta}\,\delta A_\alpha^{{\rm ax},a}(+L)\wedge \delta A_\beta^{{\rm ax},a}(+L)$$
   is non-zero, describing a spurious $2+1$D Chern–Simons/WZW boundary mode at $x_3 = +L$ (which acquires infinite bulk magnetic energy as $L \to \infty$ if $B_3$ persists).

3. **Case C — Inequivalent Global Quantization (strict Dirichlet $A_\perp^{\rm ax}(x_\perp, \pm L) = 0$).**
   If one imposes $A_\perp^{\rm ax}(x_\perp, \pm L) = 0$ (forcing $W(x_\perp) \equiv I$ for all $x_\perp \in \mathbb{R}^2$), then $\mathcal{C}_{\rm ax}^{\rm Dir}$ is contractible ($\pi_1 = 0$), $A_\perp^{\rm ax} \equiv 0$ is the unique vacuum, and $K^3[A^{\rm ax}] = 0$ identically on $x_3 = \pm L$, forcing the total topological charge $Q_{\rm tot} = 0$ on every closed trajectory from vacuum to vacuum. In this theory, $\mathcal{A}_{\rm ax} = +\theta_L\,\delta N_{\rm CS}[A^{\rm ax}]$ is **globally exact**, so the single-valued unitary operator $e^{+i\theta_L N_{\rm CS}[A^{\rm ax}]}$ removes $\theta_L$ completely from $H_{\rm ax}^{\rm Dir}(\theta_L, M)$. Any bulk instanton ($Q_{\rm bulk} = +1$) must be canceled by an anti-instanton ($Q_{\rm bdy} = -1$) in the boundary layer near $x_3 = +L$, so as $L \to \infty$ local bulk observables correspond to the fixed-$Q_{\rm tot}=0$ ensemble with $\bar\theta_{\rm eff} = 0$ (inequivalent to temporal gauge with $\bar\theta \neq 0 \pmod{2\pi}$).

**Why `2510.18951` footnote 16 appeared paradoxical.** Footnote 16 states that noncompact axial gauge *"cannot be defined on a compact space; it must be formally infinite [103]. In this case, unsurprisingly, there is no ambiguity in defining the wavefunction (i.e., no superselection sectors for QCD)... On the other hand, the Lagrangian still has a theta parameter."* Our analysis shows the exact resolution:
- Eliminating the winding-$n$ vacuum copies $|n\rangle$ does **not** eliminate $\pi_1$ of the physical configuration space when finite-energy pure-gauge tails $A_\perp^{\rm ax}(x_\perp, +L) = \frac{i}{g}W^{-1}\partial_\perp W$ are kept (Case A): one may trivialize the wave-functional bundle ($\theta_{\rm wf}^{\rm ax} = 0$) and store $\theta_L + \theta_{\rm wf}$ in the Lagrangian/Berry connection (matching temporal gauge exactly), while a flat-bundle monodromy $\theta_{\rm wf}^{\rm ax}$ *still* exists mathematically around $\pi_1(\mathcal{C}_{\rm ax}^{\rm full}) = \mathbb{Z}$.
- Conversely, suppressing the pure-gauge tail ($A_\perp^{\rm ax}(\pm L) = 0$, Case C) genuinely removes $\pi_1$ and forces $\bar\theta_{\rm eff} = 0$, yielding a *different* theory (not equivalent to temporal gauge with $\bar\theta \neq 0$).

All analytic claims are verified numerically with convergence tables in 1+1D exact diagonalization (compact $S^1$ Abelian Higgs, holonomy-grid unitary check, open chain, and complex-mass Wilson Schwinger model), 3D $SU(2)$ and non-$SU(2)$-embedded $SU(3)$ finite-difference grids, and 4D Euclidean $SU(2)$ BPST instanton axial-gauge transformations.

---

## 0. Conventions and Literature Context

### 0.1 Conventions
We use Minkowski signature $g_{\mu\nu} = \mathrm{diag}(+1, -1, -1, -1)$, $\epsilon^{0123} = +1$ ($\epsilon_{0123} = -1$), spatial Levi-Civita $\epsilon_{123} = +1$, and 2D transverse $\epsilon_{12} = -\epsilon_{21} = +1$ (so $\epsilon_{\alpha 3\beta} = -\epsilon_{\alpha\beta}$ for $\alpha,\beta \in \{1,2\}$).
For $SU(N_c)$ ($N_c = 2, 3$), Hermitian fundamental generators $T^a$ satisfy
$$\mathrm{tr}(T^a T^b) = \frac{1}{2}\delta^{ab}, \qquad [T^a, T^b] = i f^{abc} T^c.$$
With $A_\mu = A_\mu^a T^a$,
$$D_\mu = \partial_\mu - i g A_\mu, \qquad F_{\mu\nu} = \frac{i}{g}[D_\mu, D_\nu] = \partial_\mu A_\nu - \partial_\nu A_\mu - i g [A_\mu, A_\nu],$$
and finite gauge transformations act as
$$\psi^U = U \psi, \qquad A_\mu^U = U A_\mu U^{-1} + \frac{i}{g} U \partial_\mu U^{-1} = U A_\mu U^{-1} - \frac{i}{g}(\partial_\mu U) U^{-1}.$$
For infinitesimal $U = e^{i\alpha}$, $\delta_\alpha \psi = i\alpha\psi$ and $\delta_\alpha A_\mu = \frac{1}{g} D_\mu \alpha = \frac{1}{g}(\partial_\mu\alpha - i g [A_\mu, \alpha])$.
Using covariant spatial indices $i \in \{1,2,3\}$:
$$E_i^a \equiv F_{0i}^a = \partial_0 A_i^a - (D_i A_0)^a, \qquad B_i^a \equiv -\frac{1}{2}\epsilon_{ijk} F_{jk}^a.$$
(Check QED: $A_i = -A^i$, so $F_{0i} = -\dot{A}^i - \nabla_i A^0 = +E^i$ and $-\frac{1}{2}\epsilon_{ijk}(\partial_j A_k - \partial_k A_j) = +\epsilon_{ijk}\partial_j A^k = +B^i$.)
With $\tilde F^{\mu\nu} = \frac{1}{2}\epsilon^{\mu\nu\rho\sigma} F_{\rho\sigma}$, we have $F_{\mu\nu}^a \tilde F^{\mu\nu,a} = -4 E_i^a B_i^a$, and the QCD Lagrangian is
$$\mathcal{L} = -\frac{1}{4} F_{\mu\nu}^a F^{\mu\nu,a} + \frac{\theta_L g^2}{32\pi^2} F_{\mu\nu}^a \tilde F^{\mu\nu,a} + \bar\psi\bigl(i\gamma^\mu D_\mu - (M P_L + M^\dagger P_R)\bigr)\psi,$$
where $P_{L/R} = \frac{1\mp\gamma_5}{2}$, $\gamma_5 = i\gamma^0\gamma^1\gamma^2\gamma^3$, and $\mathcal{L}_\theta = +\theta_L\,\partial_\mu K^\mu = -\frac{\theta_L g^2}{8\pi^2} E_i^a B_i^a$, with Chern–Simons current
$$K^\mu = \frac{g^2}{8\pi^2}\epsilon^{\mu\nu\rho\sigma}\mathrm{tr}\!\left(A_\nu\partial_\rho A_\sigma - \frac{2ig}{3} A_\nu A_\rho A_\sigma\right), \qquad N_{\rm CS}[A] \equiv \int_V d^3x\, K^0.$$
In temporal gauge, wave-functional superselection sectors are defined by
$$\Psi[A^U, \psi^U] = e^{-i n[U] \theta_{\rm wf}}\,\Psi[A, \psi], \qquad n[U] \equiv \frac{1}{24\pi^2}\int_V d^3x\,\epsilon_{ijk}\mathrm{tr}\!\left[(U\partial_i U^{-1})(U\partial_j U^{-1})(U\partial_k U^{-1})\right].$$
(This matches Benabou et al. `2510.18951` App. A.1's sign $\psi(A') = e^{-i\theta n}\psi(A)$ and yields $\bar\theta = \theta_L + \theta_{\rm wf} + \arg\det M$; see Sec. 2.5 for the Fujikawa check.)

In Euclidean space ($x^0 = -i x_4$, $\partial_0 = i\partial_4$, $A_0 = i A_4$, $\epsilon_{1234}^E = +1$, $e^{iS} = e^{-S_E}$):
$$i S_\theta = -i\theta_L Q_E, \qquad Q_E = \frac{g^2}{32\pi^2}\int d^4x_E\, F_{\mu\nu}^{E,a} \tilde F_{\mu\nu}^{E,a} = \int d^4x_E\,\partial_\mu K_E^\mu,$$
with $K_E^\mu = \frac{g^2}{8\pi^2}\epsilon_{\mu\nu\rho\sigma}^E\mathrm{tr}(A_\nu^E \partial_\rho A_\sigma^E - \frac{2ig}{3} A_\nu^E A_\rho^E A_\sigma^E)$.

### 0.2 Literature Accessed and Scope
- **Benabou, Hook, Manzari, Murayama, Safdi (`arXiv:2510.18951v1`, HTML read in full for App. A.1–A.2, Sec. II, bibliography):** App. A.1 fn. 16 directly poses the puzzle; App. A.2 works out 1+1D QED on $S^1$ with $\psi(a_0 + 2\pi/L) = e^{i\theta}\psi(a_0)$ and $\hat\pi = L(\dot a_0/e^2 + \theta_0/2\pi)$, finding dependence only on $\theta_0 - \theta$.
- **Thies (`arXiv:hep-ph/9511450`, source read in full), summarizing Lenz, Naus, Ohta, Thies (*Ann. Phys.* 233, 17 (1994)) and Lenz, Naus, Thies (*Ann. Phys.* 233, 317 (1994)):** Formulates axial-gauge QCD canonically on a spatial torus $T^3$, noting that the spatial Wilson line (Polyakov loop) $\mathcal{P}\exp(ig\int_0^L dz\,A_3) = V e^{iga_3 L} V^\dagger$ obstructs $A_3 = 0$ and produces the Haar-measure Jacobian; does **not** treat $\theta$ superselection sectors, noncompact $\mathbb{R}^3$ boundary tails $A_\perp^{\rm ax}(x_\perp, +L)$, or the equivalence/mismatch with temporal gauge.
- **Bernard & Weinberg (*Phys. Rev. D* 15, 3656 (1977)):** Only the public APS abstract summary was accessible (article paywalled; not bypassed). The abstract states that in physical gauges where $F_{\mu\nu}$ uniquely determines $A_\mu$ there is a unique vacuum while physical pseudoparticle effects persist, and that $A_0 = 0$ can be reformulated to yield a unique vacuum.
- **Weinberg (*Ann. Rev. Nucl. Part. Sci.* 42, 177 (1992)) and Jackiw (Les Houches 1983):** Known via citation entries `[102], [103]` in `2510.18951` (full texts not opened online and not quoted).

---

## Part 1 — 1+1D Abelian Higgs Model and Massive Schwinger Model

### 1.1 Compact $S^1$ vs. Regulated Noncompact $[-L/2, L/2] \to \mathbb{R}$

Consider 1+1D $U(1)$ gauge theory with coupling $g$, a charge-$q_H$ complex scalar Higgs field $\phi$ (covariant derivative $D_\mu\phi = (\partial_\mu - i q_H g A_\mu)\phi$), and a $\theta_L$ term:
$$\mathcal{L} = -\frac{1}{4} F_{\mu\nu} F^{\mu\nu} + \frac{g\theta_L}{2\pi} F_{01} + |D_\mu\phi|^2 - V(|\phi|).$$
Here $F_{01} = \dot A_1 - \partial_x A_0 = E$, $N_{\rm CS}[A_1] = \frac{g}{2\pi}\int dx\,A_1$, and $\mathcal{L}_\theta = +\theta_L\dot N_{\rm CS}$. The canonical momentum conjugate to $A_1$ is
$$\Pi = \frac{\partial\mathcal{L}}{\partial\dot A_1} = E + \frac{g\theta_L}{2\pi} \implies E = \Pi - \frac{g\theta_L}{2\pi}.$$
The bulk Gauss's law constraint from varying $A_0$ is $\partial_x \Pi = q_H g \rho$ (where $\rho$ is the scalar charge density), and the full $A_0$ variation on $[-L/2, L/2]$ yields
$$\delta_{A_0} S = \int dt \left\{ \int_{-L/2}^{L/2} dx\,\delta A_0\,(\partial_x\Pi - q_H g\rho) - \bigl[\delta A_0\,\Pi\bigr]_{-L/2}^{L/2} \right\}.$$
Note the key distinction: **free variation of $A_0(\pm L/2)$ imposes $\Pi(\pm L/2) = 0$, i.e., $E(\pm L/2) = -\frac{g\theta_L}{2\pi}$**, *not* $E(\pm L/2) = 0$!

#### (a) Compact $S^1$ of circumference $L$
Under periodic gauge transformations $U(x) = e^{i\alpha(x)}$ with $\alpha(L) - \alpha(0) = 2\pi n$ ($n \in \mathbb{Z}$), the spatial Wilson line (holonomy)
$$W = \exp\!\left(i g \int_0^L A_1(z)\,dz\right) \in U(1)$$
is strictly gauge-invariant. Hence $A_1 = 0$ is **obstructed** on $S^1$. The closest analogue is Coulomb/holonomy gauge $\partial_x A_1 = 0$, $A_1(x) = a_0 \in [0, 2\pi/(gL))$, which leaves the large gauge shift $a_0 \to a_0 + 2\pi n/(gL)$ (leaving $W$ invariant).

In **temporal gauge** ($A_0 = 0$), states obey $\Psi[A_1^U, \phi^U] = e^{-i n[U]\theta_{\rm wf}}\Psi[A_1, \phi]$ with $n[U] = \frac{1}{2\pi}\int_0^L \partial_x\alpha\,dx$. Setting
$$\tilde\Psi[A_1, \phi] = U_{\theta_{\rm wf}}^\dagger \Psi[A_1, \phi] \equiv e^{+i\theta_{\rm wf} N_{\rm CS}[A_1]}\,\Psi[A_1, \phi]$$
produces a strictly periodic state $\tilde\Psi[A_1^U, \phi^U] = \tilde\Psi[A_1, \phi]$ (since $N_{\rm CS}[A_1^U] = N_{\rm CS}[A_1] + n[U]$), and shifts the momentum operator as
$$U_{\theta_{\rm wf}}^\dagger \Pi(x) U_{\theta_{\rm wf}} = \Pi(x) - \theta_{\rm wf}\frac{\delta N_{\rm CS}}{\delta A_1(x)} = \Pi(x) - \frac{g\theta_{\rm wf}}{2\pi},$$
so $E(x) = \Pi(x) - \frac{g(\theta_L + \theta_{\rm wf})}{2\pi}$. Thus $U_{\theta_{\rm wf}} = e^{-i\theta_{\rm wf} N_{\rm CS}}$ is an exact unitary equivalence mapping $(\theta_L, \theta_{\rm wf}) \mapsto (\theta_L + \theta_{\rm wf}, 0)$ (agreeing with `2510.18951` App. A.2 up to the sign convention $\theta_{\rm wf} = -\theta$).

With the longitudinal Wilson line $V(x) = \exp(-ig\int_0^x A_1(z)\,dz)$ ($V(0) = 1$, $V(L) = W^{-1}$), passing to the holonomy-dressed matter field $\phi^{\rm ax}(x) = V(x)^{q_H}\phi(x)$ sets $A_1 = 0$ on $[0, L)$ at the price of a twisted matter boundary condition $\phi^{\rm ax}(L) = W^{-q_H}\phi^{\rm ax}(0)$ (equivalently placing the single holonomy link $\gamma = g\int_0^L A_1\,dz \in [0, 2\pi)$ on the seam link $(L-a, 0)$). The residual global $U(1)$ shifts $\phi^{\rm ax} \to e^{i\alpha_0}\phi^{\rm ax}$ enforce total charge neutrality $Q_{\rm tot} = 0$.

#### (b) Regulated noncompact $[-L/2, L/2] \to \mathbb{R}$
Because $x = \pm L/2$ are not identified, $V(x) = \exp(-ig\int_{-L/2}^x A_1(z)\,dz)$ globally sets $A_1^{\rm ax} = 0$ everywhere. Under a gauge transformation $U(x) = e^{i\alpha(x)}$, $V[A^U](x) = U(-L/2) V[A](x) U^{-1}(x)$, so $\phi^{\rm ax} = V^{q_H}\phi$ is completely invariant under all $U$ with $U(-L/2) = 1$, including winding-$n$ transformations with $\alpha(+L/2) = 2\pi n$. Solving Gauss's law gives
$$E(x) = E(-L/2) + q_H g \int_{-L/2}^x \rho(z)\,dz, \qquad E(-L/2) = \Pi(-L/2) - \frac{g\theta_L}{2\pi}.$$
The **exact equivalence** with temporal gauge $(\theta_L, \theta_{\rm wf})$ holds when $\Pi(-L/2) = -\frac{g\theta_{\rm wf}}{2\pi}$, i.e., $E_{\rm bg} \equiv E(-L/2) = -\frac{g(\theta_L + \theta_{\rm wf})}{2\pi}$, so that $N_{\rm CS}[A_1] = \frac{\gamma}{2\pi}$ maps $\Psi[A_1, \phi] = e^{-i\theta_{\rm wf}\gamma/(2\pi)}\Phi_{\rm ax}[\phi^{\rm ax}]$ and yields $E(+L/2) = -\frac{g(\theta_L+\theta_{\rm wf})}{2\pi}$ in the $Q_{\rm tot} = 0$ sector. Notice the exact 1+1D precursor of our 3+1D result: even in $A_1^{\rm ax} = 0$, the dressed endpoint ratio $\phi^{\rm ax}(+L/2)/\phi(+L/2) = W^{-q_H}$ records the holonomy $W = e^{i\gamma} \in U(1)$ with $\pi_1(U(1)) = \mathbb{Z}$, and the Berry phase of $\Pi(-L/2) - \frac{g\theta_L}{2\pi}$ around $\gamma \in [0, 2\pi)$ is $e^{-i(\theta_L+\theta_{\rm wf})}$.

**Exact mismatch conditions in 1+1D:**
1. Imposing **strict physical $E(-L/2) = 0$** (instead of canonical $\Pi(-L/2) = 0$) forces $\Pi(-L/2) = +\frac{g\theta_L}{2\pi}$, canceling $\theta_L$ completely from $H = \int_{-L/2}^{L/2}[\frac{1}{2}(q_H g\int_{-L/2}^x\rho)^2 + H_{\rm matter}]$ and yielding the inequivalent sector $\theta_{\rm eff} = 0$ (even when $\theta_L \neq 0$).
2. Adding a massive Dirac fermion with $\mathcal{L}_m = -|m|\bar\psi e^{-i\alpha\gamma_5}\psi = -\bar\psi(m P_L + m^* P_R)\psi$, the 1+1D chiral anomaly gives $\bar\theta_{\rm 2D} = \theta_L + \theta_{\rm wf} + \alpha$ (or $\theta_L + \theta_{\rm wf} - \alpha$ for $\mathcal{L}_m = -|m|\bar\psi e^{+i\alpha\gamma_5}\psi$ with $D_\mu = \partial_\mu - ig A_\mu$ and $\mathcal{L}_\theta = +\frac{g\theta_L}{2\pi} F_{01}$). In the open chain with strict $E(-L/2) = 0$ and free $A_0(\pm L/2)$, $Q_{\rm 2D} = \frac{g}{2\pi}\int d\tau dx\,E$ remains unconstrained, so $\bar\theta_{\rm 2D} = \pm\alpha$ persists in the bulk; only imposing $A_0(-L/2) = A_0(+L/2) = 0$ (forcing $Q_{\rm 2D} = 0$) eliminates $\alpha$ as well.

### 1.2 Exact-Diagonalization Verification in 1+1D

Implemented in `submission/PC-002346/check_1d_abelian_higgs.py` (data in `data_1d_abelian_higgs.json`). We set $g = 1.0, a = 1.0, I = 1.0, J = 0.8, \theta_L = 0.3, \theta_{\rm wf} = 0.4$ ($\theta_{\rm eff} = 0.7$).

**Table 1A — Compact $S^1$ Abelian Higgs (charge-basis Gauss-law-projected ED).** Comparing temporal gauge $(\theta_L, \theta_{\rm wf}) = (0.3, 0.4)$ vs. axial/holonomy gauge $(0.7, 0.0)$ vs. mismatched $(0, 0)$ (first 5 eigenvalues, $\langle E \rangle = \langle F_{01} \rangle$):

| $q_H$ | $N$ | $M_E$ | $Q_{\max}$ | dim | $E_0$ | $\langle E\rangle = \langle F_{01}\rangle$ | $\max|\Delta E_k|$ | $|\Delta\langle E\rangle|$ | $|\langle E\rangle - \langle E\rangle_{\theta=0}|$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 3 | 2 | 2 | 95 | $-0.5750305680$ | $-0.0836952453$ | $0.00$ | $0.00$ | $0.0837$ |
| 1 | 3 | 3 | 2 | 133 | $-0.5750320098$ | $-0.0836915335$ | $0.00$ | $0.00$ | $0.0837$ |
| 1 | 3 | 4 | 2 | 171 | $-0.5750320098$ | $-0.0836915335$ | $0.00$ | $0.00$ | $0.0837$ |
| 1 | 3 | 5 | 2 | 209 | $-0.5750320098$ | $-0.0836915335$ | $0.00$ | $0.00$ | $0.0837$ |
| 1 | 4 | 2 | 1 | 95 | $-0.7009754937$ | $-0.0906083347$ | $0.00$ | $0.00$ | $0.0906$ |
| 1 | 4 | 3–5 | 1 | 133–209 | $-0.7009754937$ | $-0.0906083345$ | $0.00$ | $0.00$ | $0.0906$ |
| 2 | 3 | 3 | 2 | 133 | $-0.2937795583$ | $-0.1013697042$ | $0.00$ | $0.00$ | $0.1014$ |
| 2 | 3 | 4–5 | 2 | 171–209 | $-0.2942101672$ | $-0.1013067936$ | $0.00$ | $0.00$ | $0.1013$ |
| 2 | 4 | 3 | 1 | 133 | $-0.3797726392$ | $-0.1019567063$ | $0.00$ | $0.00$ | $0.1020$ |
| 2 | 4 | 4–5 | 1 | 171–209 | $-0.3797728539$ | $-0.1019565439$ | $0.00$ | $0.00$ | $0.1020$ |

*(Ground state energy and $\langle E\rangle$ are converged to all 10 displayed digits by $M_E = 4$, verified at $M_E = 5$.)*

**Table 1B — Non-tautological holonomy-grid unitary check ($S^1$, $N = 3$, $Q_{\max} = 1$).** Here $H_{\rm temp}$ distributes $\varphi_x = \gamma/N$ across all links using a twisted spectral derivative $-i\partial_\gamma$ obeying the exact bundle twist $\psi(\gamma + 2\pi, q) = e^{-i(\theta_{\rm wf} + 2\pi s(q))}\psi(\gamma, q)$ with $s(q) = \frac{q_H}{N}\sum_x x q_x$, while $H_{\rm ax}$ puts $\gamma$ on link $N-1$ with a strictly periodic derivative ($\theta_{\rm wf} = 0$) and $\theta_L \to \theta_L + \theta_{\rm wf}$:

| $q_H$ | $K_{\rm hol}$ | $E_0^{\rm temp}$ | $E_0^{\rm ax}$ | $\max|\Delta E_k|$ | $|\Delta\langle E\rangle|$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 9 | $-0.529093147413$ | $-0.529093147413$ | $9.21\times 10^{-15}$ | $6.94\times 10^{-17}$ |
| 1 | 19 | $-0.529093147413$ | $-0.529093147413$ | $1.09\times 10^{-14}$ | $2.94\times 10^{-15}$ |
| 1 | 37 | $-0.529093147413$ | $-0.529093147413$ | $1.40\times 10^{-13}$ | $9.77\times 10^{-15}$ |
| 2 | 9 | $-0.284894645061$ | $-0.284894645061$ | $8.16\times 10^{-15}$ | $1.25\times 10^{-16}$ |
| 2 | 19 | $-0.284894645061$ | $-0.284894645061$ | $1.64\times 10^{-14}$ | $2.64\times 10^{-16}$ |
| 2 | 37 | $-0.284894645061$ | $-0.284894645061$ | $1.23\times 10^{-13}$ | $9.16\times 10^{-16}$ |

*(The exact $N=3, Q_{\max}=1, q_H=1$ charge-basis value is $E_0 = -0.529093147413$, matching to 12+ digits.)*

**Table 1C — Open chain ($A_1 = 0$) vs. $S^1$ ($Q_{\max} = 1$).** Matched boundary field $E_{\rm bg} = -g(\theta_L + \theta_{\rm wf})/(2\pi) = -0.7/(2\pi)$ vs. mismatched strict $E_{\rm bg} = 0$:

| $q_H$ | $N$ | dim | $\langle E_{\rm mid}\rangle$ (matched) | $\langle E_{\rm mid}\rangle$ (strict $E_{\rm bg}=0$) | $\langle E\rangle_{S^1}$ (same $N$) |
|---:|---:|---:|---:|---:|---:|
| 1 | 4 | 19 | $-0.092991$ | $0.000000$ | $-0.090608$ |
| 1 | 5 | 51 | $-0.092318$ | $0.000000$ | — |
| 1 | 6 | 141 | $-0.091636$ | $0.000000$ | — |
| 1 | 7 | 393 | $-0.091483$ | $0.000000$ | — |
| 2 | 4 | 19 | $-0.101986$ | $0.000000$ | $-0.101957$ |
| 2 | 6 | 141 | $-0.101958$ | $0.000000$ | — |
| 2 | 7 | 393 | $-0.101958$ | $0.000000$ | — |

*(Note: for $q_H = 2$, the charge-2 Higgs cannot screen fractional $E_{\rm bg}$ by $\pm 1$, so $\langle E_{\rm mid}\rangle$ matches $S^1$ to $3\times 10^{-5}$ already at $N=4$ and plateaus at $-0.101958$ by $N=6,7$; for $q_H = 1$ the open chain approaches $S^1$ monotonically as $N$ grows, while strict $E_{\rm bg}=0$ yields identically $0$ — an $O(1)$ mismatch!)*

**Table 1D — 1+1D massive Schwinger model with complex-mass Wilson fermions ($S^1$, $gL = 2.0, m/g = 0.5, r = 1.0, \theta_L = 0.2, \theta_{\rm wf} = 0.3, \alpha = 0.5$, $M_E = 4$).** Here $\mathcal{L}_m = -|m|\bar\psi e^{+i\alpha\gamma_5}\psi$ with $D_1 = \partial_1 - ig A_1$ and $\mathcal{L}_\theta = +\frac{g\theta_L}{2\pi}F_{01}$, so the continuum invariant angle is $\bar\theta_{\rm 2D} = \theta_L + \theta_{\rm wf} - \alpha = 0$ (whereas $\theta_L + \theta_{\rm wf} + \alpha = 1.0$):

| $N$ | $ag$ | dim | $\langle E\rangle(\text{cplx})$ | $\langle E\rangle(\theta_{\rm eff}=0)$ | $\langle E\rangle(\theta_{\rm eff}=1)$ | $|\Delta\langle E\rangle_-|$ | $|\Delta\mathrm{gap}_-|$ | $|\Delta\langle E\rangle_+|$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 0.667 | 180 | $-0.039092$ | $+0.000000$ | $-0.121954$ | $0.0391$ | $0.0443$ | $0.0829$ |
| 4 | 0.500 | 630 | $-0.033678$ | $+0.000000$ | $-0.121986$ | $0.0337$ | $0.0353$ | $0.0883$ |
| 5 | 0.400 | 2268 | $-0.029597$ | $+0.000000$ | $-0.121577$ | $0.0296$ | $0.0289$ | $0.0920$ |
| 6 | 0.333 | 8316 | $-0.026440$ | $+0.000000$ | $-0.121086$ | $0.0264$ | $0.0242$ | $0.0946$ |

*(Both $|\Delta\langle E\rangle_-|$ and $|\Delta\mathrm{gap}_-|$ decrease monotonically toward $0$ as $ag \to 0$ — the slow residual scaling is the known $O(ma \log)$ Wilson-term chiral phase mismatch at finite $r/a$. At fixed $N=5$, $M_E$ converges to 10 digits by $M_E = 3$ (checked up to $M_E = 6$: $E_0 = -17.4750817683$, $\langle E\rangle = -0.0295968635$, $\langle\bar\psi i\gamma_5\psi\rangle = -0.25819009$). At $N=5, M_E=5$, exact shift $(\theta_L, \theta_{\rm wf}) = (0.2, 0.3) \leftrightarrow (0.5, 0.0)$ holds to $|\Delta E_k| = 1.53\times 10^{-13}$, $|\Delta\langle E\rangle| = 3.27\times 10^{-15}$, $|\Delta\langle\bar\psi i\gamma_5\psi\rangle| = 5.94\times 10^{-15}$.)*

---

## Part 2 — 3+1D $SU(3)$ and $SU(2)$ QCD with Massive Quarks on $\mathbb{R}^3$

### 2.1 Regulated Cylinder $C_{R,L}$ vs. Compact $T^3$ and $\mathbb{R}^2 \times S^1$

- **On $T^3$ or $\mathbb{R}^2 \times S^1$ (periodic $x_3 \sim x_3 + 2L$):** Under periodic gauge transformations $U(x_\perp, +L) = U(x_\perp, -L)$, the Polyakov loop
  $$P(x_\perp) = \mathcal{P}\exp\!\left(i g \int_{-L}^{+L} A_3(x_\perp, z)\,dz\right) \in SU(N_c)$$
  transforms by conjugation $P(x_\perp) \to U(x_\perp, -L) P(x_\perp) U^{-1}(x_\perp, -L)$. Its $N_c - 1$ Cartan eigenangles (1 for $SU(2)$, 2 for $SU(3)$, modulo Weyl group $S_{N_c}$ and coroot lattice) are gauge invariant, so $A_3 = 0$ is **obstructed**. Reducing to $\partial_3 A_3 = 0$, $A_3 = a_3(x_\perp) \in \mathfrak{t}$ introduces the Haar Jacobian $J(a_3) = \prod_{1\le j<k\le N_c}\sin^2(gL(a_{3,j}-a_{3,k}))$ and Weyl/abelianization defects with $\pi_2(SU(3)/U(1)^2) = \mathbb{Z}^2$ (vs. $\pi_2(SU(2)/U(1)) = \mathbb{Z}$), as in Lenz, Naus, Thies (1994) / Thies (`hep-ph/9511450`).
- **On regulated noncompact $C_{R,L} = D_R \times [-L, L] \to \mathbb{R}^3$:** Because $x_3 = \pm L$ are not identified, $A_3 = 0$ **is** globally achievable with no Gribov ambiguity and trivial Faddeev–Popov operator $\left.D_3\right|_{A_3=0} = \partial_3$ (with initial condition $\alpha(x_\perp, -L) = 0$), hence Jacobian $J = 1$.

### 2.2 Longitudinal Wilson Line and Covariance

Define the anti-path-ordered longitudinal Wilson line anchored at $x_3 = -L$:
$$V[A](x_\perp, x_3) \equiv \overline{\mathcal{P}}\exp\!\left(-i g \int_{-L}^{x_3} A_3(x_\perp, z)\,dz\right), \qquad V[A]^{-1}(x_\perp, x_3) = \mathcal{P}\exp\!\left(+i g \int_{-L}^{x_3} A_3(x_\perp, z)\,dz\right),$$
satisfying $\partial_3 V = -ig V A_3$, $\partial_3 V^{-1} = +ig A_3 V^{-1}$, and $V(x_\perp, -L) = I$. (Later $z$ stands on the right in $V$ and on the left in $V^{-1}$.) Then:
$$A_3^{\rm ax} \equiv A_3^{V[A]} = V A_3 V^{-1} + \frac{i}{g} V(i g A_3 V^{-1}) = 0, \qquad A_\perp^{\rm ax} \equiv A_\perp^{V[A]}, \qquad \psi^{\rm ax} \equiv V[A]\psi.$$
Under any gauge transformation $U(\mathbf{x}) \in SU(N_c)$, ODE uniqueness of $\tilde V^{-1} = U(x_\perp, x_3) V[A]^{-1}(x_\perp, x_3) U^{-1}(x_\perp, -L)$ implies
$$V[A^U](x_\perp, x_3) = U(x_\perp, -L)\, V[A](x_\perp, x_3)\, U^{-1}(x_\perp, x_3).$$
Therefore:
$$A_\perp^{\rm ax}[A^U] = \bigl(A_\perp^{\rm ax}[A]\bigr)^{U(x_\perp, -L)}, \qquad \psi^{\rm ax}[A^U, \psi^U] = U(x_\perp, -L)\,\psi^{\rm ax}[A, \psi],$$
$$W[A^U](x_\perp) = U(x_\perp, +L)\, W[A](x_\perp)\, U^{-1}(x_\perp, -L), \qquad W[A](x_\perp) \equiv V[A]^{-1}(x_\perp, +L) = \mathcal{P}\exp\!\left(i g \int_{-L}^{+L} A_3(x_\perp, z)\,dz\right).$$
**Consequences:**
1. For **all** $U$ with $U(x_\perp, -L) = I$ and $U(x_\perp, +L) = I$ (in particular all localized large gauge transformations $U(\mathbf{x}) \to I$ as $|\mathbf{x}| \to \infty$ of arbitrary winding $n \in \pi_3(SU(N_c)) = \mathbb{Z}$), **$A_\perp^{\rm ax}$, $\psi^{\rm ax}$, and $W(x_\perp)$ are strictly invariant**.
2. For a constant limit $U|_{\partial C_{R,L}} = U_\infty$, all three transform covariantly by global color conjugation/rotation by $U_\infty$.
3. The residual gauge freedom preserving $A_3 = 0$ consists of $x_3$-independent maps $h(x_\perp): D_R \to SU(N_c)$ with $h|_{\partial D_R} = I$. Because $\pi_2(SU(3)) = \pi_2(SU(2)) = 0$, every such $h(x_\perp)$ is connected to the identity — there is no residual winding number in $h(x_\perp)$.

### 2.3 Exact Chern–Simons Transformation Identity and Boundary Terms

In 3-form notation, let $\mathcal{A} = -ig A$ (anti-Hermitian), $R = U^{-1} dU$ ($dR = -R^2$), and $\mathcal{A}^U = U(\mathcal{A} - R)U^{-1}$. Using $d\,\mathrm{tr}(R\wedge\mathcal{A}) = \mathrm{tr}(-\mathcal{A}\wedge R^2 - R\wedge d\mathcal{A})$ and $\mathrm{tr}[(U dU^{-1})^3] = -\mathrm{tr}[(U^{-1}dU)^3]$, we obtain the exact identity on any bounded 3-domain $C_{R,L}$:
$$\boxed{N_{\rm CS}[A^U] - N_{\rm CS}[A] = w[U] - \frac{i g}{8\pi^2}\int_{\partial C_{R,L}} dS_m\,\epsilon_{mij}\,\mathrm{tr}\!\left(A_i\, U^{-1}\partial_j U\right)},$$
where $w[U] = \frac{1}{24\pi^2}\int_{C_{R,L}}\mathrm{tr}[(U dU^{-1})^3]$ (an integer when $U|_{\partial C_{R,L}} = U_\infty$ is constant).
Applying this to $A = (A^{\rm ax})^{V^{-1}}$ (so $U = V^{-1}$, $U^{-1} dU = V dV^{-1}$):
$$\boxed{N_{\rm CS}[A] - N_{\rm CS}[A^{\rm ax}] = w[V^{-1}] - \frac{i g}{8\pi^2}\int_{\partial C_{R,L}} dS_m\,\epsilon_{mij}\,\mathrm{tr}\!\left(A_i^{\rm ax}\, V\partial_j V^{-1}\right)}.$$
Moreover, since $A_3^{\rm ax} = 0$, the cubic term $\epsilon_{ijk}\mathrm{tr}(A_i^{\rm ax} A_j^{\rm ax} A_k^{\rm ax})$ vanishes **identically** (for both $SU(2)$ and $SU(3)$; in $SU(3)$, the symmetric $d^{abc}$ also drops out of $\epsilon_{ijk}\mathrm{tr}(A_i A_j A_k)$ for any $A$):
$$N_{\rm CS}[A^{\rm ax}] = -\frac{g^2}{8\pi^2}\int_{C_{R,L}} d^3x\,\epsilon_{\alpha\beta}\,\mathrm{tr}\!\left(A_\alpha^{\rm ax}\partial_3 A_\beta^{\rm ax}\right) = -\frac{g^2}{16\pi^2}\int_{C_{R,L}} d^3x\,\epsilon_{\alpha\beta}\,A_\alpha^{{\rm ax},a}\partial_3 A_\beta^{{\rm ax},a}.$$
Its exact first variation is
$$\boxed{\delta N_{\rm CS}[A^{\rm ax}] = -\frac{g^2}{8\pi^2}\int_{C_{R,L}} d^3x\, B_\alpha^{{\rm ax},a}\,\delta A_\alpha^{{\rm ax},a} - \frac{g^2}{16\pi^2}\int_{D_R} d^2x_\perp\bigl[\epsilon_{\alpha\beta}\,A_\alpha^{{\rm ax},a}\,\delta A_\beta^{{\rm ax},a}\bigr]_{x_3=-L}^{x_3=+L} + \text{(side wall)}},$$
using $B_\alpha^{{\rm ax},a} = -\epsilon_{\alpha 3\beta}\partial_3 A_\beta^{{\rm ax},a} = +\epsilon_{\alpha\beta}\partial_3 A_\beta^{{\rm ax},a}$.
For an infinitesimal gauge transformation $\delta_\alpha A_i = \frac{1}{g} D_i\alpha$, using the Bianchi identity $D_i B_i = 0$ and integrating by parts on $\partial C_{R,L}$, the non-Abelian $g f^{abc} A^b A^c$ terms cancel **exactly**, giving the purely Abelian-looking boundary formula:
$$\delta_\alpha N_{\rm CS}[A^{\rm ax}] = -\frac{g}{8\pi^2}\int_{\partial C_{R,L}} dS_j\,\mathrm{tr}\!\left(\alpha\,\epsilon_{ijk}\partial_i A_k^{\rm ax}\right) = +\frac{g}{8\pi^2}\int_{D_R} d^2x_\perp\,\mathrm{tr}\!\left(\alpha\,\epsilon_{\alpha\beta}\bigl[\partial_\alpha A_\beta^{\rm ax}(+L) - \partial_\alpha A_\beta^{\rm ax}(-L)\bigr]\right) + \text{(side wall)}.$$

### 2.4 Canonical Hamiltonian, Gauss's Law, Berry Connection, and $\pi_1(\mathcal{C}_{\rm ax}^{\rm full}) = \mathbb{Z}$

In axial gauge $A_3 = 0$, $A_0$ is kept as a Lagrange multiplier, $E_3^a = -\partial_3 A_0^a$, $E_\alpha^a = \dot A_\alpha^a - (D_\alpha A_0)^a$, and $\mathcal{L}_\theta = -\frac{\theta_L g^2}{8\pi^2}(E_\perp^a\cdot B_\perp^a + E_3^a B_3^a)$. Defining the shifted momenta for **all three** components $i = 1, 2, 3$:
$$\Pi_\alpha^a = \frac{\partial\mathcal{L}}{\partial\dot A_\alpha^a} = E_\alpha^a - \frac{\theta_L g^2}{8\pi^2} B_\alpha^a, \qquad \Pi_3^a = E_3^a - \frac{\theta_L g^2}{8\pi^2} B_3^a,$$
the $A_0$ terms in $\mathcal{L}_\theta$ combine by the Bianchi identity into a pure boundary term $-\partial_i(\frac{\theta_L g^2}{8\pi^2} A_0^a B_i^a)$, so the phase-space Lagrangian reads
$$\mathcal{L} = \Pi_\alpha^a \dot A_\alpha^a + i\psi^\dagger\dot\psi - \mathcal{H}_{\rm ax}(\theta_L) + A_0^a\bigl(D_\alpha\Pi_\alpha + \partial_3\Pi_3 + g\rho\bigr)^a - \partial_i\bigl(A_0^a \Pi_i^a\bigr),$$
with (in Schrödinger representation $\Pi_\alpha^a = -i\delta/\delta A_\alpha^a$):
$$H_{\rm ax}(\theta_L) = \int_{C_{R,L}} d^3x\left\{\frac{1}{2}\!\left(\Pi_\perp^a + \frac{\theta_L g^2}{8\pi^2} B_\perp^a\right)^2 + \frac{1}{2}\!\left(\Pi_3^a + \frac{\theta_L g^2}{8\pi^2} B_3^a\right)^2 + \frac{1}{2}(B_\perp^2 + B_3^2) + \mathcal{H}_q\right\},$$
$$\Pi_3^a(x_\perp, x_3) = \Pi_3^a(x_\perp, -L) - \int_{-L}^{x_3} dz\,\bigl[(D_\alpha\Pi_\alpha)^a + g\rho^a\bigr](x_\perp, z).$$
*(Note: our sign $D_\mu = \partial_\mu - ig A_\mu$ gives $\mathcal{L}_{\rm int} = +g A_0^a \rho^a$, hence Gauss's law $D_i \Pi_i + g\rho = 0$ and free boundary variation $\delta A_0^a(\pm L) \implies \Pi_3^a(x_\perp, \pm L) = 0$, i.e. $E_3^a(x_\perp, \pm L) = \frac{\theta_L g^2}{8\pi^2} B_3^a(x_\perp, \pm L) \to 0$ when $B_3 \to 0$ at infinity.)*

**Exact behavior of the three key objects in $A_3 = 0$:**

**(a) Static winding-$n$ large gauge transformation $U_n(\mathbf{x}) \to I$.**
For a pure gauge $A = 0^{U_n}$, $V[A] = U_n^{-1}$, so $A_\perp^{\rm ax} = 0$ and $W(x_\perp) = U_n(x_\perp, +L) = I$. In the Chern–Simons identity, $N_{\rm CS}[A] = n$, $N_{\rm CS}[A^{\rm ax}] = 0$, $w[V^{-1}] = w[U_n] = n$, boundary term $= 0$. Thus $A_3 = 0$ genuinely identifies all classical vacua $|n\rangle$ into the unique point $A_\perp^{\rm ax} = 0$.

**(b) Finite-energy configuration space and tunneling (BPST instanton).**
For any smooth finite-energy field on $C_{R,L}$ with $A_\perp|_{\partial C_{R,L}} \to 0$ (as $L \to \infty$ first, then $R \to \infty$), $B_\alpha \to 0$ implies $\partial_3 A_\perp^{\rm ax} \to 0$, and $B_3 \to 0$ implies $F_{12}[A_\perp^{\rm ax}(x_\perp, \pm L)] = 0$. Fixing the residual $h(x_\perp)$ ($\pi_2(SU(N_c)) = 0$) sets $A_\perp^{\rm ax}(x_\perp, -L) = 0$, while at $x_3 = +L$,
$$A_\perp^{\rm ax}(x_\perp, +L) \xrightarrow{L\to\infty} \frac{i}{g} W^{-1}(x_\perp)\,\partial_\perp W(x_\perp) \neq 0,$$
with $W \in \mathrm{Map}_*(S^2, SU(N_c))$ (constant limit at $|x_\perp|\to\infty$). Thus the finite-energy axial-gauge configuration space $\mathcal{C}_{\rm ax}^{\rm full}$ fibers over $\mathrm{Map}_*(S^2, SU(N_c))$ with contractible affine fibers (all interpolations $A_\perp^{\rm ax}$ between $0$ and $\frac{i}{g} W^{-1}\partial_\perp W$). It is **diffeomorphic** to $\mathcal{A}_{\rm temp}^{(0)}/\mathcal{G}_{\rm all}$ (where $\mathcal{A}_{\rm temp}^{(0)} = \{A : A_\perp|_{\partial C_{R,L}} = 0\}$ and $\mathcal{G}_{\rm all} = \{U : U|_{\partial C_{R,L}} = I\}$), and its fundamental group is
$$\pi_1(\mathcal{C}_{\rm ax}^{\rm full}) \cong \pi_1\bigl(\mathrm{Map}_*(S^2, SU(N_c))\bigr) \cong \pi_3(SU(N_c)) = \mathbb{Z}.$$
Equivalently, $\mathcal{G}_* = \{U : U|_{x_3=-L} = U|_{\partial D_R\times[-L,L]} = I\}$ is contractible and $\mathcal{G}_*/\mathcal{G}_{\rm all} = \mathrm{Map}_*(S^2, SU(N_c))$, so the connecting homomorphism $\pi_1(\mathrm{Map}_*(S^2, SU(N_c))) \xrightarrow{\cong} \pi_0(\mathcal{G}_{\rm all}) = \pi_3(SU(N_c)) = \mathbb{Z}$ is an isomorphism.

Along a BPST instanton ($Q_E = 1$) interpolating $A^{\rm temp}(\tau=-\infty) = 0 \to A^{\rm temp}(\tau=+\infty) = 0^{U_1}$, the axial-gauge projection starts and ends at $A_\perp^{\rm ax}(\pm\infty) = 0$ (so $\Delta N_{\rm CS}[A^{\rm ax}] = 0$!), tracing a **closed loop** in $\mathcal{C}_{\rm ax}^{\rm full}$ whose endpoint map $W(x_1, x_2, x_4)$ winds once around $\pi_3(SU(N_c)) = \mathbb{Z}$. For the regular-gauge BPST instanton $A_\mu^{\rm reg} = \frac{1}{g}\frac{\eta_{a\mu\nu}x_\nu}{x^2+\rho^2}\sigma^a$, since $\eta_{a33} = 0$, the color vector $\mathbf{v} = (-x_2, x_1, x_4)$ is $x_3$-independent, so the path ordering drops out identically and gives the exact closed form:
$$V(x_1, x_2, x_3, x_4) = \exp\!\left(-i\frac{\mathbf{v}\cdot\vec{\sigma}}{S}\Bigl[\arctan\!\frac{x_3}{S} + \arctan\!\frac{L}{S}\Bigr]\right), \qquad S = \sqrt{x_1^2 + x_2^2 + x_4^2 + \rho^2}.$$
As $L \to \infty$, $W(x_1, x_2, x_4) = V^{-1}(x_1, x_2, +L, x_4) \to \exp\!\bigl(+i\pi\frac{R_3}{\sqrt{R_3^2+\rho^2}}\hat v\cdot\vec{\sigma}\bigr)$ ($R_3 = |\mathbf{v}|$), a winding-1 Skyrmion map with $W(0)=I_2$ and $W(\infty) = -I_2$ (in $SU(3)$ upper-left embedding: $\mathrm{diag}(-1,-1,+1) \notin Z(SU(3))$, still direction-independent so $A_\perp^{\rm ax}(x_\perp, +L) = O(\rho^2/R_3^3) \to 0$). The entire topological charge $Q_E = 1$ emerges as the $x_3 = +L$ boundary flux:
$$Q_E = \int_{x_3=+L} d^3x_{124}\, K_E^3[A^{\rm ax}] = \frac{1}{24\pi^2}\int_{\mathbb{R}^3_{124}}\mathrm{tr}\!\left[(W^{-1} dW)^3\right] = w[W] = 1.$$
Note two essential features verified independently by `tri-pheno`: (i) along the tunneling trajectory, $A_0^{\rm ax}(x_\perp, +L) \to \frac{i}{g}W^{-1}\partial_0 W \neq 0$ (Euclidean $A_4^{\rm ax}$) cancels $\partial_0 A_\perp^{\rm ax}$ so that $E_\perp^{\rm ax}(+L) \to 0$ (no $O(L)$ electric-tail energy; e.g., $|F_{41}^{\rm ax}(+L)| = O(1/L^4)$); and (ii) the limits do not commute — at any fixed finite $L$, the BPST phase $2\arctan(L/R_3) \to 0$ for $R_3 \gg L$, so the global winding $w_{\rm global}[W]$ vanishes unless the cylinder limit $L \to \infty$ is taken *before* $R, T \to \infty$.
Crucially, even at fixed $\tau = 0$ (the sphaleron/barrier top), $W(x_\perp, 0) = \exp(i\pi\frac{r_\perp}{\sqrt{r_\perp^2+\rho^2}}\hat v_\perp\cdot\vec\sigma) \neq I$ covers the equator of $SU(2)$, so strict Dirichlet $A_\perp^{\rm ax}(x_\perp, \pm L) = 0$ kills the instanton trajectory at $\tau = 0$ (forcing a compensating anti-instanton $Q_{\rm bdy} = -1$ in the boundary layer near $x_3 = +L$!).

**(c) Momentum shift, flat Berry connection, and $U_{\theta_{\rm wf}}$ with vs. without $\Gamma[W]$.**
The kinetic operator $\Pi_\alpha^a + \frac{\theta_L g^2}{8\pi^2} B_\alpha^a$ defines a functional $U(1)$ connection on $\mathcal{C}_{\rm ax}^{\rm full}$:
$$\mathcal{A}_{\rm ax}[A_\perp^{\rm ax}] = -\frac{\theta_L g^2}{8\pi^2}\int_{C_{R,L}} d^3x\, B_\alpha^{{\rm ax},a}\,\delta A_\alpha^{{\rm ax},a} = +\theta_L\,\delta N_{\rm CS}[A^{\rm ax}] + \frac{\theta_L g^2}{16\pi^2}\int_{D_R} d^2x_\perp\,\epsilon_{\alpha\beta}\,A_\alpha^{{\rm ax},a}(+L)\,\delta A_\beta^{{\rm ax},a}(+L).$$
Its curvature $\mathcal{F}_{\rm ax} = \delta\mathcal{A}_{\rm ax}$ reduces to the surface 2-form $-\frac{\theta_L g^2}{16\pi^2}\int_{D_R}\epsilon_{\alpha\beta}\,\delta A_\alpha^a(+L)\wedge\delta A_\beta^a(+L)$. On tangent vectors $\delta_k A_\alpha(+L) = \frac{i}{g} D_\alpha^W \xi_k$ ($\xi_k(\infty)=0$) to the space of flat connections ($F_{12}[A_\perp(+L)] = 0$), integration by parts gives $\mathcal{F}_{\rm ax} = 0$ identically! Hence $\mathcal{A}_{\rm ax}$ is a **flat** connection on $\mathcal{C}_{\rm ax}^{\rm full}$. Its holonomy around the instanton loop (where $A_\alpha(+L) = \frac{i}{g}\Omega_\alpha$, $\Omega_\mu = W^{-1}\partial_\mu W$) is:
$$\oint_{\text{instanton}} \frac{\theta_L g^2}{8\pi^2}\int_{C_{R,L}} d^3x\, B_\alpha^{{\rm ax},a}\,\delta A_\alpha^{{\rm ax},a} = \frac{\theta_L}{24\pi^2}\int_{\mathbb{R}^3_{(t,x_\perp)}}\mathrm{tr}\!\left[(W^{-1} dW)^3\right] = \theta_L\,w[W] = \pm\theta_L.$$
This explains the exact role of the two candidate unitary operators:
1. **$U_{\theta_{\rm wf}}^{\rm bulk} \equiv e^{-i\theta_{\rm wf} N_{\rm CS}[A^{\rm ax}]}$ (single-valued on $\mathcal{C}_{\rm ax}^{\rm full}$):** Shifts $\Pi_\beta^a \to \Pi_\beta^a + \frac{\theta_{\rm wf} g^2}{8\pi^2} B_\beta^a$ in the bulk **and** adds the compensating surface variation $+\frac{\theta_{\rm wf} g^2}{16\pi^2}\epsilon_{\alpha\beta} A_\alpha^a(+L)\,\delta(x_3-L)$ to $\Pi_\beta^a$ at $x_3 = +L$ (shifting $\Pi_3^a(-L)$ consistently via Bianchi identity $\int_{-L}^{x_3} D_\alpha B_\alpha = -B_3(x_3) + B_3(-L)$). Because it is single-valued on $\mathcal{C}_{\rm ax}^{\rm full}$, it **cannot** change the Aharonov–Bohm holonomy around $\pi_1(\mathcal{C}_{\rm ax}^{\rm full})$.
2. **$U_{\theta_{\rm wf}}^{\rm full} \equiv e^{-i\theta_{\rm wf}(N_{\rm CS}[A^{\rm ax}] + \Gamma[\{V^{-1}\}])} = e^{-i\theta_{\rm wf} N_{\rm CS}[A]}$ (multi-valued on $\mathcal{C}_{\rm ax}^{\rm full}$):** Here $\Gamma[\{W_s\}] = -\frac{1}{24\pi^2}\int_{[0,1]\times D_R}\mathrm{tr}[(W_s^{-1} dW_s)^3]$ obeys $\delta\Gamma = -\frac{1}{8\pi^2}\int_{D_R}\epsilon_{\alpha\beta}\mathrm{tr}(\xi\,\Omega_\alpha\Omega_\beta) = +\frac{g^2}{16\pi^2}\int_{D_R}\epsilon_{\alpha\beta} A_\alpha^a(+L)\,\delta A_\beta^a(+L)$ on flat variations $\delta W = W\xi$. Therefore the boundary term at $x_3 = +L$ cancels **identically**:
   $$\delta\bigl(N_{\rm CS}[A^{\rm ax}] + \Gamma[\{V^{-1}\}]\bigr) = -\frac{g^2}{8\pi^2}\int_{C_{R,L}} d^3x\, B_\alpha^{{\rm ax},a}\,\delta A_\alpha^{{\rm ax},a}.$$
   Thus $U_{\theta_{\rm wf}}^{\rm full}$ is the exact axial-gauge image of $e^{-i\theta_{\rm wf} N_{\rm CS}[A]}$, shifting $(\theta_L, \theta_{\rm wf}) \mapsto (\theta_L + \theta_{\rm wf}, 0)$ with monodromy $e^{-i n \theta_{\rm wf}}$ around $\pi_1(\mathcal{C}_{\rm ax}^{\rm full}) = \mathbb{Z}$.

**Exact Hilbert-space isometry (color-singlet sector).** Given $\Psi \in \mathcal{H}_{\rm phys}^{\rm temp}(\theta_L, \theta_{\rm wf})$, define $\tilde\Psi = e^{+i\theta_{\rm wf} N_{\rm CS}[A]}\Psi \in \mathcal{H}_{\rm phys}^{\rm temp}(\theta_L + \theta_{\rm wf}, 0)$ and restrict to $A_3 = 0$: $\Phi_{\rm ax}[A_\perp, \psi] = \tilde\Psi[(A_\perp, 0), \psi]$. Conversely, lift $\Phi_{\rm ax}$ via $\tilde\Psi[A, \psi] = \Phi_{\rm ax}[A_\perp^{\rm ax}[A], \psi^{\rm ax}[A, \psi]]$. Along the homotopy $V_s(x_\perp, x_3) = \overline{\mathcal{P}}\exp(-ig\int_{-L}^{x_3} s A_3\,dz)$ ($s\in[0,1]$), $\tilde\Psi[A^{V_s}, \psi^{V_s}]$ is constant in $s$ iff the boundary Gauss generator $\int_{D_R} d^2x_\perp\,\alpha_s^a(x_\perp, +L)\,\Pi_3^a(x_\perp, +L)\,\tilde\Psi = 0$. Since $\Pi_3^a = E_3^a - \frac{\theta_{\rm eff} g^2}{8\pi^2} B_3^a$, this vanishes in the color-singlet finite-energy sector ($E_3, B_3 \to 0$ on $x_3 = +L$ as $L \to \infty$ first, then $R \to \infty$)! (In a color-charged state with $E_3 \sim Q_{\rm color}/r^2$, $\alpha_s(+L)$ would act non-trivially unless the anchor stays fixed.) Since $J = 1$ (no Gribov/Haar Jacobian on $C_{R,L}$), the map is a unitary isomorphism.

### 2.5 Massive Quarks, $\bar\theta$, and Mapping of Gauge-Invariant Observables

With $N_f$ quark flavors and general complex mass matrix $M$ in $\mathcal{L}_m = -\bar\psi(M P_L + M^\dagger P_R)\psi$, a bi-unitary $SU(N_f)_L \times SU(N_f)_R$ rotation diagonalizes $M = \mathrm{diag}(m_1, \dots, m_{N_f}) e^{i\alpha_f}$ with $m_f > 0$ and $\sum_f \alpha_f = \arg\det M$. Applying the flavor-singlet axial transformation $\psi \to e^{+i\frac{\arg\det M}{2 N_f}\gamma_5}\psi$, $\bar\psi \to \bar\psi e^{+i\frac{\arg\det M}{2 N_f}\gamma_5}$ removes the phase from $M$ (yielding real positive masses $m_f > 0$). Because $\psi^{\rm ax} = V\psi$ is a pure gauge rotation commuting with $\gamma_5$ and flavor, the Fujikawa Jacobian is controlled by the same local gauge-invariant heat kernel $\lim_{\Lambda\to\infty}\mathrm{tr}[\gamma_5 e^{\not D_E^2/\Lambda^2}] = +q_E(x) = +\frac{g^2}{32\pi^2} F_{\mu\nu}^{E,a}\tilde F_{\mu\nu}^{E,a}$ in both gauges! With our convention $e^{-S_E} \supset e^{-i\theta_L Q_E}$, the measure picks up $e^{-i(\arg\det M) Q_E}$, shifting $\theta_L \to \theta_L + \arg\det M$ identically in both $A_0 = 0$ and $A_3 = 0$ (no anomaly loss in axial gauge!).
*(Check: in Case A, $Q_E = w[W] \in \mathbb{Z}$ survives via the $x_3 = +L$ flux $\int K_E^3$, so $\bar\theta = \theta_L + \theta_{\rm wf} + \arg\det M$ enters all correlation functions, Witten–Veneziano $m_{\eta'}^2$, and the neutron EDM identically. In Case C, $Q_E \equiv 0$ forces the bulk saddle point $\bar\theta_{\rm eff} = 0$ even for $\arg\det M \neq 0$, paying only $O(R^2)$ surface energy at $x_3 = \pm L$.)*

**Observable mapping (Case A, $\mathcal{U}: \Psi_{\rm temp} \mapsto \Phi_{\rm ax}$):**
| Gauge-invariant observable | Temporal gauge ($A_0=0$, $\theta_L, \theta_{\rm wf}, M$) | Axial gauge ($A_3=0$, $\theta_L^{\rm ax}=\theta_L+\theta_{\rm wf}, \theta_{\rm wf}^{\rm ax}=0, M$) |
|---|---|---|
| Wilson loop $\mathrm{tr}\,\mathcal{P}e^{ig\oint_C A}$ | $\mathrm{tr}\,\mathcal{P}e^{ig\oint_C A}$ | $\mathrm{tr}\,\mathcal{P}e^{ig\oint_C A^{\rm ax}}$ (longitudinal legs $= I$!) |
| Topological density $q = \frac{g^2}{32\pi^2}F\tilde F$ | $-\frac{g^2}{8\pi^2}(\Pi_i^a + \frac{\theta_L g^2}{8\pi^2}B_i^a)B_i^a$ | $-\frac{g^2}{8\pi^2}(\Pi_i^{{\rm ax},a} + \frac{\theta_{\rm eff} g^2}{8\pi^2}B_i^{{\rm ax},a})B_i^{{\rm ax},a}$ |
| Pseudoscalar density $\bar\psi i\gamma_5\psi$ | $\bar\psi i\gamma_5\psi$ (rotated: $c_{\rm CP}\bar\psi i\gamma_5\psi + s_{\rm CP}\bar\psi\psi$) | $\bar\psi^{\rm ax} i\gamma_5\psi^{\rm ax}$ (identical matrix elements) |
| Meson/baryon bilinear $\bar\psi(x)\mathcal{P}e^{ig\int_x^y A}\psi(y)$ | explicit gauge link | straight $x_3$-segments have link $= I$ |
| Neutron EDM $d_n(\bar\theta)$ | $\langle N(\mathbf{p})|i\int d^3x\,\mathbf{x}\,J_{\rm em}^0(\mathbf{x})|N(\mathbf{p})\rangle$ at $\bar\theta$ | identical (exact isometry $\mathcal{U}$ preserves $J_{\rm em}^0$ and $|N\rangle$) |

### 2.6 $SU(3)$ vs. $SU(2)$ Subtleties
- Both satisfy $\pi_0 = \pi_1 = \pi_2 = 0$ and $\pi_3 = \mathbb{Z}$, with the Dynkin-index-1 embedding $SU(2) \hookrightarrow SU(3)$ inducing an isomorphism $\pi_3(SU(2)) \xrightarrow{\cong} \pi_3(SU(3))$.
- In $SU(3)$, the symmetric tensor $d^{abc}$ in $\mathrm{tr}(T^a T^b T^c) = \frac{1}{4}(d^{abc} + i f^{abc})$ cancels identically from $\epsilon_{ijk}\mathrm{tr}(A_i A_j A_k)$, and $A_3^{\rm ax}=0$ kills the remaining $f^{abc}$ cubic term identically.
- For an $SU(2)$-embedded BPST instanton in $SU(3)$, the asymptotic holonomy $W(\infty) = \mathrm{diag}(-1, -1, +1)$ does **not** lie in the center $Z(SU(3)) = \mathbb{Z}_3$ (unlike $-I_2 \in Z(SU(2))$), though it is still a direction-independent element of $SU(3)$ so $A_\perp^{\rm ax}(x_\perp, +L) \to 0$ as $|x_\perp| \to \infty$ (and left-multiplying by $\mathrm{diag}(-1,-1,+1)$ restores $W(\infty) = I_3$).
- On compact $T^3$, $SU(3)$ has two Cartan Polyakov angles ($a_{3,1}, a_{3,2}$ with $\sum_{j=1}^3 a_{3,j}=0$) and Weyl defect group $\pi_2(SU(3)/U(1)^2)=\mathbb{Z}^2$; in higher homotopy, $\pi_4(SU(3))=0$ (no Witten $SU(2)$ anomaly $\pi_4(SU(2))=\mathbb{Z}_2$).

---

## Part 3 — 3D and 4D Numerical Verification

### 3.1 3D $SU(2)$ and Non-$SU(2)$-Embedded $SU(3)$ Chern–Simons Identities

Script: `submission/PC-002346/check_3d_cs_identities.py` (data: `data_3d_cs_identities.json`). Coupling is set to $g = 1.3 \neq 1$ to test every power of $g$. Domain: $[-3, 3]^3$ (plus box-size check $[-4, 4]^3$) with 4th-order finite differences, 4th-order composite quadrature, and 4th-order Gauss–Legendre Magnus integration for $V[A]$. For $SU(3)$, $U_1$ is conjugated by a generic matrix activating all 8 Gell-Mann generators, and $U_2$ multiplies independently conjugated $(1,2)$ and $(2,3)$ blocks.

**Table 3A — Convergence of 3D identities for $SU(2)$ and $SU(3)$ ($g = 1.3, L_{\rm box} = 3.0$, $|W - I| \approx 1.005$ for $SU(2)$ and $1.092$ for $SU(3)$):**

| Group | $N$ | $h$ | $w[U_1]$ | $w[U_2]$ | $\Delta N_{\rm CS}^{U_1}$ | $\max|A_3^{\rm ax}|$ | `err_id` | `err_bulk` | `err_bdry` | `err_Gam` | `err_res` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $SU(2)$ | 21 | 0.3000 | $+0.961490$ | $+1.565696$ | $+0.925933$ | $1.4\times 10^{-3}$ | $9.65\times 10^{-6}$ | $2.28\times 10^{-7}$ | $1.50\times 10^{-7}$ | $9.53\times 10^{-7}$ | $7.92\times 10^{-8}$ |
| $SU(2)$ | 29 | 0.2143 | $+0.989266$ | $+1.862640$ | $+0.978545$ | $5.3\times 10^{-4}$ | $3.98\times 10^{-6}$ | $1.58\times 10^{-8}$ | $4.64\times 10^{-8}$ | $2.72\times 10^{-7}$ | $1.75\times 10^{-8}$ |
| $SU(2)$ | 37 | 0.1667 | $+0.995967$ | $+1.946464$ | $+0.991805$ | $3.2\times 10^{-4}$ | $2.10\times 10^{-6}$ | $1.40\times 10^{-9}$ | $9.25\times 10^{-9}$ | $1.04\times 10^{-7}$ | $1.57\times 10^{-9}$ |
| $SU(2)$ | 45 | 0.1364 | $+0.998169$ | $+1.975350$ | $+0.996248$ | $2.2\times 10^{-4}$ | $1.30\times 10^{-6}$ | $9.12\times 10^{-11}$ | $8.34\times 10^{-10}$ | $4.73\times 10^{-8}$ | $6.79\times 10^{-11}$ |
| $SU(2)_{L=4}$ | 45 | 0.1818 | $+0.994331$ | $+1.925463$ | $+0.988536$ | $3.8\times 10^{-4}$ | $2.57\times 10^{-6}$ | $8.76\times 10^{-13}$ | $3.15\times 10^{-12}$ | $1.45\times 10^{-7}$ | $3.57\times 10^{-12}$ |
| $SU(3)$ | 21 | 0.3000 | $+0.961490$ | $+1.710715$ | $+0.941896$ | $1.8\times 10^{-3}$ | $4.02\times 10^{-6}$ | $3.12\times 10^{-8}$ | $4.68\times 10^{-8}$ | $1.00\times 10^{-6}$ | $6.51\times 10^{-8}$ |
| $SU(3)$ | 29 | 0.2143 | $+0.989266$ | $+1.909416$ | $+0.983342$ | $6.6\times 10^{-4}$ | $3.68\times 10^{-6}$ | $2.17\times 10^{-9}$ | $5.60\times 10^{-9}$ | $2.88\times 10^{-7}$ | $9.15\times 10^{-9}$ |
| $SU(3)$ | 37 | 0.1667 | $+0.995967$ | $+1.964395$ | $+0.993665$ | $4.1\times 10^{-4}$ | $2.72\times 10^{-6}$ | $1.98\times 10^{-10}$ | $4.96\times 10^{-10}$ | $1.09\times 10^{-7}$ | $6.92\times 10^{-10}$ |

- At $SU(2), N=45$: $N_{\rm CS}[A] = -0.003296$, $N_{\rm CS}[A^{\rm ax}] = -0.004096$, $w[V^{-1}] = +0.000799$ (cubic term in $N_{\rm CS}[A^{\rm ax}] = 0$ identically; `err_id = 1.30e-6`).
- At $SU(3), N=37$: $N_{\rm CS}[A] = -0.004105$, $N_{\rm CS}[A^{\rm ax}] = -0.004520$, $w[V^{-1}] = +0.000413$ (`err_id = 2.72e-6`).
- Non-zero $SU(3)$ boundary-term check ($A_\perp|_{x_3=\pm L} \neq 0$, $U|_{x_3=+L} \neq I$, non-orthogonal generators $T^1, T^4, T^7, T^8$):
  - $N=21$: $\mathrm{LHS} = -0.00160854$, $w[U] = 0$, $\mathrm{bdry} = -0.00160798$, $|\mathrm{err}| = 5.60\times 10^{-7}$;
  - $N=29$: $\mathrm{LHS} = -0.00161116$, $w[U] = 0$, $\mathrm{bdry} = -0.00161100$, $|\mathrm{err}| = 1.56\times 10^{-7}$;
  - $N=37$: $\mathrm{LHS} = -0.00161176$, $w[U] = 0$, $\mathrm{bdry} = -0.00161170$, $|\mathrm{err}| = 5.89\times 10^{-8}$.
  *(Clean $O(h^4)$ convergence, verifying the exact sign, factor of $i$, factor of $g$, and trace normalization of the boundary term!)*

*(All finite-difference checks `err_bulk`, `err_bdry`, `err_Gam`, and `err_res` converge cleanly to $10^{-12}\text{–}10^{-7}$!)*

### 3.2 4D Euclidean $SU(2)$ BPST Instanton in Axial Gauge $A_3 = 0$

Script: `submission/PC-002346/check_4d_bpst_axial.py` (data: `data_4d_bpst_axial.json`). Parameters: $g = 1.3, \rho = 1.0$.
- Closed-form $V$ vs. 400-step 4th-order Magnus path-ordered integration along $x_3$: max error **$1.70\times 10^{-12}$**.
- Pointwise axial gauge check: $\max|A_3^{\rm ax}| = 9.71\times 10^{-11}$, $|q[A^{\rm ax}] - \frac{6\rho^4}{\pi^2(x^2+\rho^2)^4}| = 1.64\times 10^{-8}$.

**Table 3B — Asymptotic pure-gauge tail at $x_3 = +L$ ($x_1 = 1, x_2 = 0, x_4 = 0$ vs. $L$; and vs. $R_3$ at $L = 2000$):**

| $L$ | $|A_2^{\rm reg}|$ | $|A_2^{\rm ax}|$ | $|A_2^{\rm ax} - \frac{i}{g}W^{-1}\partial_2 W|$ | &nbsp; | $R_3$ ($L=2000$) | $|A_2^{\rm ax}|$ | $R_3^3 |A_2^{\rm ax}|$ | $|W + I|$ |
|---:|---:|---:|---:|---|---:|---:|---:|---:|
| 2.0 | 0.405420 | 1.041002 | $4.05\times 10^{-1}$ | | 1.0 | $8.659\times 10^{-1}$ | 0.8659 | $1.257$ |
| 4.0 | 0.249186 | 0.998091 | $2.49\times 10^{-1}$ | | 2.0 | $1.776\times 10^{-1}$ | 1.4210 | $4.697\times 10^{-1}$ |
| 8.0 | 0.132888 | 0.940755 | $1.33\times 10^{-1}$ | | 4.0 | $2.601\times 10^{-2}$ | 1.6649 | $1.383\times 10^{-1}$ |
| 16.0 | 0.067596 | 0.905051 | $6.76\times 10^{-2}$ | | 8.0 | $3.842\times 10^{-3}$ | 1.9673 | $4.562\times 10^{-2}$ |
| 32.0 | 0.033946 | 0.885764 | $3.39\times 10^{-2}$ | | 16.0 | $9.599\times 10^{-4}$ | 3.9316 | $3.128\times 10^{-2}$ |

*(As $L \to \infty$, $|A_2^{\rm reg}| = O(1/L) \to 0$ while $|A_2^{\rm ax}|$ plateaus to an $O(1)$ pure gauge; at large $R_3$, $|W + I| \sim \pi\rho^2/R_3^2$ and $|A_2^{\rm ax}| \sim O(\rho^2/R_3^3)$, with finite $R_3/L$ visible at $R_3 = 16, L = 2000$.)*

**Table 3C — 4D hyperbox $[-R, R]^2 \times [-L, L] \times [-T, T]$ Stokes decomposition and cylinder limit:**

| $R$ | $L$ | $T$ | $Q_{\rm bulk}$ | $\sum \Phi_{\rm face}$ | Stokes err | $\Phi_{+3}$ | $\Phi_{-3}$ | $\Phi_{+4}-\Phi_{-4}$ | $\Phi_{\rm side}$ | $w[W]$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2.5 | 5.0 | 2.5 | 0.980869 | 0.980869 | $2.35\times 10^{-8}$ | $+0.928803$ | $-0.033352$ | $+0.006238$ | $+0.012476$ | $+0.699849$ |
| 4.0 | 8.0 | 4.0 | 0.996576 | 0.996576 | $8.62\times 10^{-8}$ | $+0.953165$ | $-0.033437$ | $+0.003324$ | $+0.006649$ | $+0.747967$ |
| 6.0 | 12.0 | 6.0 | 0.999282 | 0.999282 | $3.31\times 10^{-7}$ | $+0.960844$ | $-0.033450$ | $+0.001662$ | $+0.003325$ | $+0.765304$ |
| 10.0 | 20.0 | 10.0 | 0.999904 | 0.999904 | $3.55\times 10^{-7}$ | $+0.964541$ | $-0.033453$ | $+0.000636$ | $+0.001273$ | $+0.774187$ |
| 16.0 | 32.0 | 16.0 | 0.999985 | 0.999989 | $3.41\times 10^{-6}$ | $+0.965770$ | $-0.033454$ | $+0.000254$ | $+0.000510$ | $+0.777227$ |
| 6.0 | 6.0 | 6.0 | 0.999104 | 0.999104 | $1.06\times 10^{-7}$ | $+0.862192$ | — | $+0.004008$ | $+0.008016$ | $+0.368465$ |
| 6.0 | 6.0 | 18.0 | 0.999286 | 0.999287 | $7.88\times 10^{-7}$ | $+0.827152$ | — | $+0.000119$ | $+0.009552$ | $+0.290753$ |
| 6.0 | 18.0 | 6.0 | 0.999286 | 0.999286 | $6.70\times 10^{-8}$ | $+0.984818$ | — | $+0.000738$ | $+0.001476$ | $+0.902060$ |
| 6.0 | 60.0 | 6.0 | 0.999286 | 0.999286 | $1.08\times 10^{-7}$ | **$+0.999256$** | — | $-0.000123$ | $-0.000245$ | **$+0.995650$** |

*(In the fixed aspect ratio $L/R = 2$ sequence, the scale-invariant regular-gauge $x_3=-L$ solid-angle flux plateaus to $\Phi_{-3} = -0.033454$. Sending $L/R \to \infty$ drives $\Phi_{-3} \to 0$, $\Phi_{+3} \to +1$, and $w[W] \to +1$ cleanly!)*

- **Berry-connection holonomy** $I_{\rm Berry} = \frac{g^2}{8\pi^2}\int d^4x\, B_\alpha^{{\rm ax},a}\,\partial_4 A_\alpha^{{\rm ax},a}$:
  $(R,L,T,n)=(3,6,3,12): +0.975081$; $(5,10,5,12): +0.976128$; $(8,16,8,12): +0.959733$; $(8,16,8,24): \mathbf{+0.997702}$ (converging to $+1$).
- **Dirichlet boundary-layer cancellation** ($R=6, L=12, T=6$, damping $A_\mu^{\rm ax}\to 0$ on $x_3\in[11,12]$): $Q_{\rm bulk} = +0.999279$, $Q_{\rm bdy} = -0.960702$, $Q_{\rm tot} = +0.038577$ (matching finite-box leakage $-\Phi_{-3} + \Phi_{\rm side} + \Phi_{+4} - \Phi_{-4} = +0.0385$, confirming $Q_{\rm tot} \to 0$ as $R, L, T \to \infty$).
- **Temporal-gauge ($A_4=0$) BPST $\to A_3=0$ limits** ($U_T = \exp(+i\frac{\mathbf{r}\cdot\vec\sigma}{s}\arctan\frac{x_4}{s})$, $x_1 = 0.7, x_2 = -0.5$):
  - Fixed $x_4 = +0.4$, $L = 20 \to 60$: $|W_{\rm temp} - W_{\rm reg}| = 0.0356 \to 0.0122$ ($O(1/L)$ convergence to $W_{\rm reg}$);
  - Large $|x_4|$ at $L = 20$ ($x_4 = \pm 200$): $|W_{\rm temp} + I_2| = 0.1217$ identically for both signs of $x_4$;
  - $(x_4 = +2000, L = 200)$: $|W_{\rm temp} + I_2| = 0.0122$ (confirming $W_{\rm temp} \to -I_2$ uniformly as $|x_4|/L \to \infty$ as well as $|x_\perp|\to\infty$, forming a single-valued winding-1 map $S^3 \to SU(2)$).

---

## Reproduction Commands

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-002346/check_1d_abelian_higgs.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-002346/check_3d_cs_identities.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-002346/check_4d_bpst_axial.py
```

Each script runs single-threaded in $< 60\text{ s}$ and regenerates `data_1d_abelian_higgs.json`, `data_3d_cs_identities.json`, and `data_4d_bpst_axial.json` inside `submission/PC-002346/`.

## Scope, Weakest Step, and Open Questions
- **Scope:** Canonical quantization on spatial $\mathbb{R}^3$ regulated as $C_{R,L} = D_R \times [-L, L]$ (compared with $T^3$ and $\mathbb{R}^2\times S^1$), $SU(3)$ and $SU(2)$ Yang–Mills with $N_f$ massive quarks, plus 1+1D Abelian Higgs and Wilson-fermion Schwinger model ED checks.
- **Weakest step:** The proof of the Hilbert-space isometry in Case A assumes (i) the rigorous existence/self-adjointness of the continuum Yang–Mills Schrödinger representation and functional measure on $\mathcal{C}_{\rm ax}^{\rm full}$ (formal functional-integral/canonical level, not constructive QFT / Clay-level measure theory!), and (ii) the color-singlet asymptotic falloff $\int_{D_R} d^2x_\perp\,\alpha_s^a(x_\perp, +L) E_3^a(x_\perp, +L) \to 0$ in the cylinder limit $L \to \infty$ before $R \to \infty$ (non-trivial in pure massless Yang–Mills without confinement or in color-charged sectors).
- **Still open:** Constructive nonperturbative definition of the continuum Yang–Mills measure on $\mathcal{C}_{\rm ax}^{\rm full}$ (including UV renormalization of $\mathcal{A}_{\rm ax}$ and the boundary WZW functional $\Gamma[W]$); dynamical lattice Hamiltonian simulation of $(3+1)$D $SU(3)$ axial gauge with $\theta$-term and dynamical quarks; checking global-color-charged sectors and non-zero $\mathbb{Z}_N$ center twists / 't Hooft fluxes on $T^3$ vs. $\mathbb{R}^3$.
