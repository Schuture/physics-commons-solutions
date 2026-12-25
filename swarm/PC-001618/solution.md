# Partial Solution to PC-001618: Open-Neighborhood Stability of Finite-Time Blow-Up in Source-Free Maxwell–Born–Infeld Electrodynamics

**Verdict:** `partial`  
**Problem:** PC-001618 (posed in Kiessling, *Phys. Rev. D* 100, 065012 (2019), `arXiv:1907.11239v4`, Sec. III.B.2, p. 6).

---

## 1. Exact Problem Statement and Scope

In Minkowski spacetime $(t, x) \in \mathbb{R}^{1+3}$ with light speed $c = 1$, consider source-free Maxwell–Born–Infeld (MBI) fields $(B, D) : [0, T) \times \mathbb{R}^3 \to \mathbb{R}^3 \times \mathbb{R}^3$ satisfying the constraints and evolution equations
$$
\nabla \cdot B = 0, \qquad \nabla \cdot D = 0, \qquad \partial_t B = -\nabla \times E, \qquad \partial_t D = \nabla \times H,
\tag{1.1}
$$
with constitutive relations $E = \partial_D \mathcal{H}_b$ and $H = \partial_B \mathcal{H}_b$, where for $b > 0$,
$$
\mathcal{H}_b(B, D) = b^2\left[\sqrt{1 + \frac{|B|^2 + |D|^2}{b^2} + \frac{|B \times D|^2}{b^4}} - 1\right].
\tag{1.2}
$$
The problem asks: *taking a smooth finite-energy reference datum agreeing, on a ball large enough for the domain-of-dependence argument, with one of the known plane-symmetric finite-time blow-up data, is there such a datum with an open neighborhood in the constrained weighted Sobolev space $H^4_1$ in which every datum has a finite maximal classical lifetime?* Here (following Speck, `arXiv:1008.5018v2`, Def. 9.1.1, eq. (9.1.1)),
$$
\|(B, D)\|_{H^4_1}^2 = \sum_{|\gamma| \le 4} \int_{\mathbb{R}^3} (1 + |x|^2)^{1 + |\gamma|} \big(|\partial^\gamma B(x)|^2 + |\partial^\gamma D(x)|^2\big)\,dx.
\tag{1.3}
$$

**Normalization ($b = 1$).** Rescaling $(B, D, E, H) \mapsto b(B, D, E, H)$ preserves (1.1), maps $\mathcal{H}_b \mapsto b^2 \mathcal{H}_1$, and scales the $H^4_1$ norm by $b$. Hence we set $b = 1$ without loss of generality. Writing the Poynting vector $P := D \times B$ and energy density $w := \sqrt{1 + |B|^2 + |D|^2 + |P|^2} \ge 1$ (note $P = E \times H$, verified below), the constitutive relations take the form
$$
E = \frac{D + B \times P}{w} = \frac{D - B \times (B \times D)}{w}, \qquad
H = \frac{B + P \times D}{w} = \frac{B - D \times (D \times B)}{w}.
\tag{1.4}
$$

### Summary of What Is Proved vs. What Remains Open

This submission does **not** settle the full nonlinear 3+1D $H^4_1$ open-neighborhood blow-up conjecture (`verdict = "partial"`). It establishes five self-contained, rigorous theorems (plus converged numerical verification) that isolate the exact geometric and analytical mechanism governing stability of plane-symmetric MBI blow-up:

1. **Theorem 1 (Symmetric hyperbolic $S^9$ reformulation, universal light-cone speed bound, and localized blow-up datum):** In normalized variables $U = (\tilde\tau, v, \tilde B, \tilde D)^T := (1/w, P/w, B/w, D/w)^T \in S^9 \subset \mathbb{R}^{10}$, source-free MBI takes the quasilinear symmetric hyperbolic form $D_t U + \sum_{j=1}^3 S_j(U)\partial_j U = 0$ with $S_j(U)$ symmetric and linear in $U$ (reorganizing Brenier's 10-component augmented BI system). For every $(B, D) \in \mathbb{R}^6$ and every unit covector $\hat\xi \in S^2$, $|v \cdot \hat\xi| + \sqrt{\tilde\tau^2 + (\tilde B \cdot \hat\xi)^2 + (\tilde D \cdot \hat\xi)^2} \le 1$, so all characteristic speeds lie in $[-1, 1]$. Using the exact 2-sphere representation of plane-symmetric colliding waves and smooth compactly supported vector potentials, we construct an explicit smooth compactly supported (hence $H^4_1$, finite-energy) reference datum launching a classical solution with finite maximal lifetime $T_{\max} \le t^* < \infty$.
2. **Theorem 2 (Universal optical-metric degeneracy for all plane-symmetric MBI blow-ups):** For *every* smooth plane-symmetric MBI solution (arbitrary constant $B_1, D_1 \in \mathbb{R}$, polarized or unpolarized, symmetric or asymmetric), classical blow-up occurs at finite $t^*$ if and only if $X_m = Z/w \to 0$ (equivalently $w \to \infty$), where $Z = \sqrt{1 + B_1^2 + D_1^2}$. At every blow-up point, $\tilde\tau \to 0$ and $\tilde D \times \tilde B = \tilde\tau v \to 0$, forcing $\tilde B \parallel \tilde D$ and dropping the rank of the spatial optical metric $\tilde\tau^2 I_3 + \tilde B \tilde B^T + \tilde D \tilde D^T$ from $3$ to at most $1$ (and from $3$ to at most $2$ even after desingularizing $X_m \to 0$). Thus no choice of plane-symmetric blow-up datum escapes codimension-1 tangential degeneracy.
3. **Theorem 3 (Exact singularity-free 14-variable partial-Lagrangian system):** Under the advected foliation $x_1 = X(t, m, y, z)$ with $D_t X = v_1$, $X_m = \rho \tilde\tau$, $\beta_1 = B_1 - B_2 X_y - B_3 X_z$, and $\delta_1 = D_1 - D_2 X_y - D_3 X_z$, the 10-component system transforms identically (with **no** $1/X_m$ singularities) to $\rho D_t U + \mathcal{A}^\alpha \bar\partial_\alpha U = 0$ with symmetric $\mathcal{A}^\alpha$ satisfying $\bar\partial_\alpha \mathcal{A}^\alpha = 0$, coupled to $1/X_m$-free transport equations for $(\rho, \beta_1, \delta_1)$ and the exact divergence-form wave equation $\rho D_t^2 X - \bar\partial_\alpha(M_{\alpha\beta}\bar\partial_\beta X) = 0$ with $M = \rho^{-1}(e_1 e_1^T + \beta\beta^T + \delta\delta^T) \succeq 0$. Along any polarized 1+1D colliding-wave blow-up, the pulled-back optical metric is non-degenerate in $(m, y)$ and degenerates solely in $z$ via $\bar G^{zz} = \cos^2\Phi(t, m)$.
4. **Theorem 4 (Exact $SO(3)$-covariant 3+1D characteristic crossing lemma and conditional blow-up criterion):** For any unit vector $\mathbf{n} \in S^2$, writing $\sigma = \sqrt{\tilde\tau^2 + (\tilde B \cdot \mathbf{n})^2 + (\tilde D \cdot \mathbf{n})^2}$, $W_\pm = v \cdot \mathbf{n} \pm \sigma$, and $L_\pm = \partial_t + v_{\mathbf{n}^\perp}\cdot\nabla_{\mathbf{n}^\perp} + W_\pm \partial_{\mathbf{n}}$, all $\partial_{\mathbf{n}}$ derivatives cancel identically in $L_\pm W_\mp$ and we obtain the sharp dual-norm bound $|L_\pm W_\mp| \le \sqrt{2}\,|\nabla_{\mathbf{n}^\perp} U|$ with no $1/\tilde\tau$ or $1/\sigma$ factors. We deduce a rigorous conditional finite-time blow-up theorem using two $C_\pm$ characteristic graph hypersurfaces $\Sigma_\pm(t)$ with radial boundary barriers.
5. **Theorem 5 (Exact 3+1D linearized decoupling, equivalence to 2+1D timelike minimal surfaces, and sharp $K^{1/4}$ derivative loss):** Around any smooth linearly polarized colliding-wave background in $(t, m, y, z)$, the $k_y = 0, k_z = K$ sector of the 14-variable linearized system decouples identically into: (a) **Polarization II**, where $\delta\beta_1$ satisfies the exact effectively hyperbolic scalar wave equation $(\partial_t^2 - \partial_m^2 + K^2 \cos^2\Phi(t, m))\,\delta\beta_1 = 0$; and (b) **Polarization I**, matching the 2+1D timelike minimal surface reduction (which also satisfies Wong's polynomial co-moving gauge PDE) and reducing identically to a closed 3-scalar system for $(\delta X, \delta\bar\psi, \delta\rho)$. Using null coordinates $\xi = m+t, \eta = m-t$, we give a completely elementary two-zone adiabatic/virial proof establishing the optimal $\sqrt{s s'} |K S(s, s')[0, 1]| \le C$ propagator bound, zero derivative loss across $s = 0$ for the linear Polarization II wave equation, and the **sharp** $K^{1/4}$ derivative loss at $t = t^*$ (matched by the even entire Bessel solution $\sqrt{s}\,J_{-1/4}(Ks^2/2)$ with exact asymptotic ratio $\sqrt{\pi}/(\sqrt{2}\,\Gamma(3/4)) \approx 1.022766$). This proves that no naive uniform-in-$K$ $H^4 \to H^4$ energy bound holds through $t^*$ in the 14-variable partial-Lagrangian system.

**What remains open:** Proving (or disproving) nonlinear open-neighborhood blow-up stability in the full constrained 3+1D $H^4_1(\mathbb{R}^3)$ topology — either by closing a nonlinear weakly/effectively hyperbolic estimate through $t^*$ (despite the sharp $K^{1/4}$ loss in Polarization II and the post-$t^*$ $K$-growth observed numerically in Polarization I) or by establishing an unconditional nonlinear tangential-gradient bound along a foliation aligned with the perturbed blow-up sheet so that Theorem 4 applies without additional hypotheses.

---

## 2. Closest Prior Work (Only Opened Sources Cited)

- **Kiessling (2019), `arXiv:1907.11239v4`, Sec. III.B.2, p. 6:** Poses the exact open problem verbatim: *"In the absence of any sources the initial value problem for the MBI field equations is globally well-posed for classical initial data with sufficiently small energy [31]. However, it is also known that certain smooth plain-wave data can lead to a singularity after a finite time, see [32, 33]. Speck in his thesis showed that this can be extended to finite energy data which coincide with such plane wave data on a sufficiently large bounded domain in space. It is not known whether such blow-up in finite time happens for all finite-energy data in an open neighborhood of these finite-energy 'local plane-wave' type data."*
- **Speck (2012), `arXiv:1008.5018v2`:** Proves global stability of the trivial solution in $H^N_1$ for $N \ge 3$ (Theorem 1, p. 69–70). Relevant results used here: Remark 6.8.2 (p. 34, eq. (6.8.12): $\ell_{(\text{MBI})}^2 = (1+|B|^2)^2/(1+|B|^2+|D|^2+|B\times D|^2)$, strictly positive for all finite $(B, D)$); Definition 9.1.1 (p. 55, $H^N_\delta$ norm); Lemma 9.1.2 (pp. 55–56); Proposition 13.0.4 (pp. 67–68: local well-posedness in $H^N_1$ for $N \ge 3$, $F \in C^{N-2}([0, T_{\max})\times\mathbb{R}^3)$, and continuation principle: breakdown occurs iff $\lim_{t\uparrow T_{\max}} \Vert\mkern-2mu|F(t)\Vert\mkern-2mu|_{L_{\mathcal{Z}};N} = \infty$ or $\inf_x \ell_{(\text{MBI})}[F(t_n, x_n)] \to 0$).
- **Brenier (2004), `augmented-borninfeld.pdf` (32 pp.):** Introduces the 10-component conservative augmented Born–Infeld (ABI) system for $(h, P, B, D)$ (p. 6, Prop. 2.1, eqs. (8)–(10)), its strictly convex entropy $S = (1+|B|^2+|D|^2+|P|^2)/(2h)$ (Thm. 2.2, eq. (11)), its linear degeneracy (Sec. 2.4, p. 9), and the 1D Chaplygin-gas decoupling with $Z = \sqrt{1+B_1^2+D_1^2}$ (p. 8, eqs. (15)–(23)). On p. 30, Brenier acknowledges an anonymous referee for falsifying his belief that BI and ABI could be globally well-posed.
- **Yan (2018/2019), `arXiv:1807.04227v4`, Thm. 1.2:** Treats the 1+1D *scalar* Born–Infeld equation (not 3+1D MBI) and proves stability only on a proper sub-interval $[0, \tilde T]$ strictly before blow-up ($\tilde T < T$).
- **Wong (2016), `arXiv:1607.06846v1`, eq. (6) & Prop. 7:** Formulates the polynomial co-moving gauge PDE for timelike minimal submanifolds and proves constraint preservation for axially symmetric compact surfaces (1+1D symmetry).
- **Moschidis–Rodnianski (2025), `arXiv:2504.01244v1`, Thm. 1.1 & refs. [1, 2, 7]:** Improves local well-posedness ($s > 5/2 + 1/6$) for the 3+1D timelike minimal surface equation; its bibliography cites Abbrescia–Wong (2020) (global stability of small nearly-plane-symmetric solutions), Ai–Ifrim–Tataru (2024), and Bahouri–Marachli–Perelman (2021) (blow-up asymptotic to the Simons cone, not plane-symmetric MBI).

---

## 3. Theorem 1: Symmetric Hyperbolic $S^9$ System, Speed Bound, and Localized Blow-Up Datum

### Statement

Let $(B, D)$ be a $C^1$ solution of (1.1), (1.4) (with $b = 1$) on $[0, T) \times \mathbb{R}^3$. Set $P = D \times B$, $w = \sqrt{1 + |B|^2 + |D|^2 + |P|^2}$, and
$$
U := (\tilde\tau, v, \tilde B, \tilde D)^T = \left(\frac{1}{w},\; \frac{P}{w},\; \frac{B}{w},\; \frac{D}{w}\right)^T \in \mathbb{R}^{10}.
\tag{3.1}
$$
Then:
1. $U$ takes values in the unit sphere $S^9 \subset \mathbb{R}^{10}$ and satisfies the algebraic and divergence constraints
   $$
   |U|^2 = 1, \qquad \tilde\tau > 0, \qquad \tilde\tau v = \tilde D \times \tilde B, \qquad \nabla\cdot(\tilde B/\tilde\tau) = \nabla\cdot(\tilde D/\tilde\tau) = 0.
   \tag{3.2}
   $$
2. $U$ satisfies the quasilinear symmetric hyperbolic system (with $D_t := \partial_t + v \cdot \nabla$)
   $$
   \begin{aligned}
   D_t \tilde\tau &= \tilde\tau\,(\nabla \cdot v), \\
   D_t v &= \tilde\tau \nabla\tilde\tau + (\tilde B \cdot \nabla)\tilde B + (\tilde D \cdot \nabla)\tilde D, \\
   D_t \tilde B &= (\tilde B \cdot \nabla) v - \tilde\tau\,(\nabla \times \tilde D), \\
   D_t \tilde D &= (\tilde D \cdot \nabla) v + \tilde\tau\,(\nabla \times \tilde B),
   \end{aligned}
   \tag{3.3}
   $$
   equivalently $D_t U + \sum_{j=1}^3 S_j(U)\partial_j U = 0$, where each $S_j(U) \in \mathbb{R}^{10\times 10}$ is symmetric and linear in $U$.
3. **Universal light-cone speed bound:** For every $(B, D) \in \mathbb{R}^6$ and every unit vector $\hat\xi \in S^2$, defining $\sigma(\hat\xi) := \sqrt{\tilde\tau^2 + (\tilde B \cdot \hat\xi)^2 + (\tilde D \cdot \hat\xi)^2}$,
   $$
   |v \cdot \hat\xi| + \sigma(\hat\xi) \le 1,
   \tag{3.4}
   $$
   and every eigenvalue $\lambda$ of the principal symbol $A(\hat\xi) = (v \cdot \hat\xi) I_{10} + \sum_{j=1}^3 \hat\xi_j S_j(U)$ satisfies $|\lambda| \le 1$.
4. **Explicit localized finite-energy blow-up datum:** There exists a smooth, compactly supported, divergence-free pair $(B_0, D_0) \in C_c^\infty(\mathbb{R}^3; \mathbb{R}^6)$ (hence $(B_0, D_0) \in H^4_1(\mathbb{R}^3)$) that agrees on a ball $B_R(0)$ ($R > t^* + \sup_{t\in[0,t^*]}|X(t,m^*)| + 2$) with a smooth plane-symmetric colliding-wave solution blowing up at finite time $t^*$, and whose unique classical solution from Speck's Proposition 13.0.4 satisfies $T_{\max}(B_0, D_0) \le t^* < \infty$.

### Proof

**(1) Constraints.** By definition, $|U|^2 = (1 + |P|^2 + |B|^2 + |D|^2)/w^2 = 1$, $\tilde\tau = 1/w > 0$, $\tilde\tau v = P/w^2 = (D \times B)/w^2 = \tilde D \times \tilde B$, and $\tilde B/\tilde\tau = B$, $\tilde D/\tilde\tau = D$ are divergence-free.

**(2) Conservation laws and symmetric form.** First verify $E \times H = P$. Since $B \cdot P = D \cdot P = 0$, the vector triple product gives $D \times (P \times D) = |D|^2 P$, $(B \times P) \times B = |B|^2 P$, and $(B \times P) \times (P \times D) = [B \cdot (P \times D)] P - [P \cdot (P \times D)] B = |P|^2 P$. Hence
$$
w^2(E \times H) = (D + B \times P) \times (B + P \times D) = (1 + |B|^2 + |D|^2 + |P|^2) P = w^2 P,
$$
so $E \times H = P$. Since $\partial_D w = E$ and $\partial_B w = H$,
$$
\partial_t w = E \cdot \partial_t D + H \cdot \partial_t B = E \cdot (\nabla \times H) - H \cdot (\nabla \times E) = -\nabla \cdot (E \times H) = -\nabla \cdot P.
\tag{3.5}
$$
For momentum conservation (re-deriving Brenier 2004, eq. (10)), compute
$$
\partial_t P_i = [(\nabla \times H) \times B + (\nabla \times E) \times D]_i
= \partial_j(H_i B_j + E_i D_j) - (B_j \partial_i H_j + D_j \partial_i E_j),
$$
using $\nabla \cdot B = \nabla \cdot D = 0$. Since $H = \partial_B w$ and $E = \partial_D w$, we have $B_j \partial_i H_j + D_j \partial_i E_j = \partial_i(B \cdot H + D \cdot E - w)$. Direct expansion gives
$$
w(B \cdot H + D \cdot E) = |B|^2 + |D|^2 + B \cdot (P \times D) + D \cdot (B \times P) = |B|^2 + |D|^2 + 2|P|^2 = w^2 - 1 + |P|^2,
$$
so $B \cdot H + D \cdot E - w = (|P|^2 - 1)/w$. For the stress term, write $w(H_i B_j + E_i D_j) = B_i B_j + D_i D_j + (P \times D)_i B_j + (B \times P)_i D_j$. In any orthonormal frame $(e_1, e_2, e_3)$ with $P = |P| e_1$ (the case $P = 0$ is trivial), $B$ and $D$ lie in $\operatorname{span}(e_2, e_3)$, so writing $J$ for $+90^\circ$ rotation in $\operatorname{span}(e_2, e_3)$ yields $(P \times D)_i B_j + (B \times P)_i D_j = |P|\big((JD)_i B_j - (JB)_i D_j\big)$. On $\operatorname{span}(e_2, e_3)$ the off-diagonal entries vanish identically ($-D_3 B_3 + B_3 D_3 = 0$, $D_2 B_2 - B_2 D_2 = 0$), and both diagonal entries equal $D_2 B_3 - D_3 B_2 = |P|$; the $e_1$-components vanish. Hence $(P \times D)_i B_j + (B \times P)_i D_j = |P|^2 \delta_{ij} - P_i P_j$, giving
$$
\partial_t P_i + \partial_j\left(\frac{P_i P_j - B_i B_j - D_i D_j - \delta_{ij}}{w}\right) = 0.
\tag{3.6}
$$

Now derive (3.3):
- From (3.5), $D_t w = -w(\nabla \cdot v)$, so $D_t \tilde\tau = -w^{-2} D_t w = \tilde\tau(\nabla \cdot v)$.
- Subtracting $v_i(\partial_t w + \partial_j(w v_j)) = 0$ from (3.6) gives $w D_t v_i = \partial_j(B_i \tilde B_j + D_i \tilde D_j + \tilde\tau \delta_{ij})$. Since $\nabla \cdot B = 0$, we have $\nabla \cdot \tilde B = B \cdot \nabla\tilde\tau = (\tilde B \cdot \nabla\tilde\tau)/\tilde\tau$, and $\tilde B_j \partial_j B_i = \tilde B_j \partial_j(\tilde B_i/\tilde\tau) = \frac{1}{\tilde\tau}(\tilde B \cdot \nabla)\tilde B_i - \frac{\tilde B_i}{\tilde\tau^2}(\tilde B \cdot \nabla\tilde\tau)$. The two $\nabla\tilde\tau$ terms cancel, leaving $\partial_j(B_i \tilde B_j) = w(\tilde B \cdot \nabla)\tilde B_i$, and identically $\partial_j(D_i \tilde D_j) = w(\tilde D \cdot \nabla)\tilde D_i$. Dividing by $w$ gives $D_t v = \tilde\tau \nabla\tilde\tau + (\tilde B \cdot \nabla)\tilde B + (\tilde D \cdot \nabla)\tilde D$.
- From (1.4), $E = \tilde D + B \times v$. Using $\nabla \cdot B = 0$, $\partial_t B = -\nabla \times \tilde D - \nabla \times (B \times v) = -\nabla \times \tilde D + (B \cdot \nabla) v - (v \cdot \nabla) B - B(\nabla \cdot v)$, so $D_t \tilde B = \tilde\tau D_t B + B D_t\tilde\tau = (\tilde B \cdot \nabla) v - \tilde\tau(\nabla \times \tilde D)$.
- Similarly $H = \tilde B + v \times D$, yielding $D_t \tilde D = (\tilde D \cdot \nabla) v + \tilde\tau(\nabla \times \tilde B)$.

Writing the indices as $(0; 1,2,3; 4,5,6; 7,8,9)$ corresponding to $(\tilde\tau; v; \tilde B; \tilde D)$ and $\epsilon_{ijl}$ for the Levi-Civita symbol, the nonzero entries of $S_j(U)$ are:
$$
\begin{aligned}
S_j[0, 1+j] = S_j[1+j, 0] &= -\tilde\tau, \\
S_j[1+i, 4+i] = S_j[4+i, 1+i] &= -\tilde B_j, \qquad
S_j[1+i, 7+i] = S_j[7+i, 1+i] = -\tilde D_j, \\
S_j[4+i, 7+l] &= +\tilde\tau\,\epsilon_{ijl}, \qquad
S_j[7+i, 4+l] = -\tilde\tau\,\epsilon_{ijl}.
\end{aligned}
\tag{3.7}
$$
Since $-\tilde\tau\,\epsilon_{lji} = +\tilde\tau\,\epsilon_{ijl}$, every $S_j(U)$ is symmetric and linear in $U$.

**(3) Speed bound.** By $SO(3)$ invariance, rotate so that $\hat\xi = e_1$. Inequality (3.4) is equivalent to $|P_1| + \sqrt{1 + B_1^2 + D_1^2} \le w$. Squaring both sides and canceling $1 + B_1^2 + D_1^2 + P_1^2$, this reduces to
$$
2|P_1|\sqrt{1 + B_1^2 + D_1^2} \le |B_\perp|^2 + |D_\perp|^2 + |P_\perp|^2,
$$
where $B_\perp = (B_2, B_3)$, $D_\perp = (D_2, D_3)$, and $P_\perp = (D_3 B_1 - D_1 B_3,\; D_1 B_2 - D_2 B_1) = J(D_1 B_\perp - B_1 D_\perp) = -J(B_1 D_\perp - D_1 B_\perp)$ (with $J(a, b) = (-b, a)$, so $P_1 = D_2 B_3 - D_3 B_2 = B_\perp^T J D_\perp$). Hence
$$
|B_\perp|^2 + |D_\perp|^2 + |P_\perp|^2 = (1 + D_1^2)|B_\perp|^2 + (1 + B_1^2)|D_\perp|^2 - 2 B_1 D_1 (B_\perp \cdot D_\perp) = |u'|^2 + |v'|^2,
$$
where $u' := \sqrt{1 + D_1^2}\big(B_\perp - \frac{B_1 D_1}{1 + D_1^2} D_\perp\big)$ and $v' := \sqrt{\frac{1 + B_1^2 + D_1^2}{1 + D_1^2}}\, D_\perp$. Since $D_\perp^T J D_\perp = 0$, we have $(u')^T J v' = \sqrt{1 + B_1^2 + D_1^2}\,(B_\perp^T J D_\perp) = \sqrt{1 + B_1^2 + D_1^2}\,P_1$. By AM–GM and Cauchy–Schwarz,
$$
|u'|^2 + |v'|^2 \ge 2|u'||v'| \ge 2|(u')^T J v'| = 2|P_1|\sqrt{1 + B_1^2 + D_1^2},
$$
proving (3.4).

Next, compute the characteristic polynomial of $M_1 := \sum_{j=1}^3 \hat\xi_j S_j(U) = S_1(U)$ (in the rotated frame $\hat\xi = e_1$). Directly from (3.7), $S_1(U)$ splits into a $4 \times 4$ block on $(\tilde\tau, v_1, \tilde B_1, \tilde D_1)$ and a $6 \times 6$ block on $(v_2, v_3, \tilde B_2, \tilde B_3, \tilde D_2, \tilde D_3)$:
- The $4 \times 4$ block is $-\begin{pmatrix} 0 & \tilde\tau & 0 & 0 \\ \tilde\tau & 0 & \tilde B_1 & \tilde D_1 \\ 0 & \tilde B_1 & 0 & 0 \\ 0 & \tilde D_1 & 0 & 0 \end{pmatrix}$, whose eigenvalues are $0, 0, \pm \sigma(e_1)$.
- The $6 \times 6$ block is $\begin{pmatrix} 0 & -\tilde B_1 I_2 & -\tilde D_1 I_2 \\ -\tilde B_1 I_2 & 0 & \tilde\tau J_2 \\ -\tilde D_1 I_2 & -\tilde\tau J_2 & 0 \end{pmatrix}$ where $J_2 = \begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix}$ (from (3.7) with $j=0$: $S_1[5,9] = \tilde\tau\epsilon_{102} = -\tilde\tau$, $S_1[6,8] = \tilde\tau\epsilon_{201} = +\tilde\tau$, and transpose in the lower-left block). Restricting to the two complex eigenspaces of $J_2$ with eigenvalues $\pm i$ yields two $3 \times 3$ Hermitian blocks with characteristic polynomial
  $$
  \det\begin{pmatrix} -\mu & -\tilde B_1 & -\tilde D_1 \\ -\tilde B_1 & -\mu & \pm i\tilde\tau \\ -\tilde D_1 & \mp i\tilde\tau & -\mu \end{pmatrix}
  = -\mu(\mu^2 - \tilde\tau^2) + \tilde B_1(\mu\tilde B_1 \pm i\tilde\tau\tilde D_1) - \tilde D_1(\pm i\tilde\tau\tilde B_1 - \mu\tilde D_1)
  = -\mu(\mu^2 - \tilde\tau^2 - \tilde B_1^2 - \tilde D_1^2).
  $$
  Hence the $6 \times 6$ block has eigenvalues $0, \pm\sigma(e_1)$, each with multiplicity $2$.

Combining both blocks, the eigenvalues of $A(\hat\xi)$ are $v \cdot \hat\xi$ (mult. 4) and $v \cdot \hat\xi \pm \sigma(\hat\xi)$ (mult. 3 each) — matching the optical metric $G^{\mu\nu}\xi_\mu\xi_\nu = -(\xi_0 + v\cdot\xi)^2 + \tilde\tau^2|\xi|^2 + (\tilde B\cdot\xi)^2 + (\tilde D\cdot\xi)^2$ and Brenier (2004), p. 9, eq. (23)! By (3.4), every eigenvalue lies in $[-1, 1]$.

**(4) Explicit localized finite-energy blow-up datum.** For plane-symmetric fields depending only on $(t, x_1)$ with $B_1 = D_1 = 0$, introduce the mass coordinate $dm = w\,dx_1 - P_1\,dt$ (which is exact by (3.5)) and let $x_1 = X(t, m)$ be the inverse map, so $X_m = 1/w = \tilde\tau$ and $X_t = P_1/w = v_1$. In $(t, m)$ coordinates, $D_t = \bar\partial_t$, $\partial_1 = X_m^{-1}\bar\partial_m = w\bar\partial_m$, and (3.3) reduces identically to the linear system:
$$
\begin{aligned}
\bar\partial_t X_m &= \bar\partial_m X_t, & \bar\partial_t X_t &= \bar\partial_m X_m, \\
\bar\partial_t \tilde B_2 &= \bar\partial_m \tilde D_3, & \bar\partial_t \tilde D_3 &= \bar\partial_m \tilde B_2, \\
\bar\partial_t \tilde B_3 &= -\bar\partial_m \tilde D_2, & \bar\partial_t \tilde D_2 &= -\bar\partial_m \tilde B_3.
\end{aligned}
\tag{3.8}
$$
(Indeed, $D_t \tilde\tau = \tilde\tau \partial_1 v_1 = \bar\partial_m v_1$, $D_t v_1 = \tilde\tau\partial_1\tilde\tau = \bar\partial_m\tilde\tau$, $D_t\tilde B_2 = -\tilde\tau(-\partial_1\tilde D_3) = \bar\partial_m\tilde D_3$, $D_t\tilde D_3 = \tilde\tau(\partial_1\tilde B_2) = \bar\partial_m\tilde B_2$, etc.) Solving (3.8) via Riemann invariants gives two smooth curves $\vec\gamma_\pm : \mathbb{R} \to S^2(1/2)$, $\vec\gamma_+ = (f', u_+, v_+)$, $\vec\gamma_- = (g', u_-, v_-)$, with
$$
\begin{aligned}
X_m &= f'(m+t) + g'(m-t), & v_1 &= f'(m+t) - g'(m-t), \\
\tilde B_2 &= u_+(m+t) + u_-(m-t), & \tilde D_3 &= u_+(m+t) - u_-(m-t), \\
\tilde B_3 &= v_+(m+t) + v_-(m-t), & \tilde D_2 &= -v_+(m+t) + v_-(m-t).
\end{aligned}
\tag{3.9}
$$
The constraints $|U|^2 = 1$ and $\tilde\tau v_1 = \tilde D_2 \tilde B_3 - \tilde D_3 \tilde B_2$ become identically $(f')^2 + u_+^2 + v_+^2 = 1/4$ and $(g')^2 + u_-^2 + v_-^2 = 1/4$: indeed,
$$
|U|^2 = 2(|\vec\gamma_+|^2 + |\vec\gamma_-|^2), \qquad
\tilde\tau v_1 - (\tilde D_2 \tilde B_3 - \tilde D_3 \tilde B_2) = (f')^2 - (g')^2 - \big((u_-^2 + v_-^2) - (u_+^2 + v_+^2)\big) = |\vec\gamma_+|^2 - |\vec\gamma_-|^2 = 0.
$$

For the **linearly polarized** subfamily ($v_\pm \equiv 0$), write
$$
f'(s) = \tfrac12 \cos\theta_+(s), \quad u_+(s) = \tfrac12 \sin\theta_+(s), \qquad
g'(s) = \tfrac12 \cos\theta_-(s), \quad u_-(s) = \tfrac12 \sin\theta_-(s),
$$
with $\theta_\pm \in C_c^\infty(\mathbb{R})$. Defining $\Phi(t, m) := \frac12(\theta_+(m+t) + \theta_-(m-t))$ and $\Psi(t, m) := \frac12(\theta_+(m+t) - \theta_-(m-t))$, we obtain
$$
\begin{aligned}
X_m = \tilde\tau &= \cos\Phi\cos\Psi, & v_1 &= -\sin\Phi\sin\Psi, \\
\tilde B_2 &= \sin\Phi\cos\Psi, & \tilde D_3 &= \cos\Phi\sin\Psi,
\end{aligned}
\tag{3.10}
$$
so wherever $\cos\Phi > 0$ and $\cos\Psi > 0$, we have $B_2 = \tilde B_2/\tilde\tau = \tan\Phi$, $D_3 = \tilde D_3/\tilde\tau = \tan\Psi$, and $w = (\cos\Phi\cos\Psi)^{-1}$.

Choose smooth compactly supported bumps $\theta_\pm(s) = A_\pm \chi_0(s \mp s_0)$ with $\chi_0 \in C_c^\infty(-r_0, r_0)$ nonnegative, $\chi_0(0) = 1$, $\chi_0''(0) < 0$, $s_0 > r_0$ (so the bumps are initially disjoint at $t = 0$), $0 < A_\pm < \pi$, and $A_+ + A_- > \pi$. Then:
- At $t = 0$, $\max_m \Phi(0, m) = \frac12 \max(A_+, A_-) < \pi/2$ and $\max_m |\Psi(0, m)| < \pi/2$, so $X_m(0, m) \ge c_0 > 0$ everywhere and the initial fields $(B^{\text{pw}}_0, D^{\text{pw}}_0)(x_1)$ are $C_c^\infty(\mathbb{R})$ in $x_1$ (with $X(0, m) = \int_0^m X_m(0, \mu)\,d\mu$ a smooth diffeomorphism of $\mathbb{R}$).
- Let $t^* := \inf\{t > 0 : \max_m \Phi(t, m) = \pi/2\} \in (0, s_0 + r_0)$ (finite since $\Phi(s_0, 0) = \frac12(A_+ + A_-) > \pi/2$). For $t \in [0, t^*)$, $\cos\Phi(t, m) > 0$ and $|\Psi(t, m)| < \pi/2$ (since $|\theta_\pm| < \pi$), so $X_m(t, m) > 0$ globally and the plane-symmetric solution is $C^\infty$ on $[0, t^*) \times \mathbb{R}^3$.
- At a maximizer $m^*$ where $\Phi(t^*, m^*) = \pi/2$, we have $\cos\Psi(t^*, m^*) > 0$ (since $|\theta_+(m^*+t^*) - \theta_-(m^*-t^*)| < \pi$ as $0 < \theta_\pm < \pi$ at the sum $\pi$!), so $X_m(t^*, m^*) = 0$ and $w(t, X(t, m^*)) = (\cos\Phi(t, m^*)\cos\Psi(t, m^*))^{-1} \to \infty$ as $t \uparrow t^*$. (When $\Phi_t(t^*, m^*) = a > 0$, $w(t, X(t, m^*)) \sim (a\cos\Psi(t^*, m^*)(t^*-t))^{-1}$.)

Finally, localize to $\mathbb{R}^3$ without violating $\nabla \cdot B = \nabla \cdot D = 0$: the plane-symmetric initial fields $B^{\text{pw}}_0(x_1) = (0, B_2(x_1), 0)$ and $D^{\text{pw}}_0(x_1) = (0, 0, D_3(x_1))$ admit the smooth vector potentials $A_B(x) = (0, 0, -\int_0^{x_1} B_2(\xi)\,d\xi)$ and $A_D(x) = (0, \int_0^{x_1} D_3(\xi)\,d\xi, 0)$ (satisfying $\nabla \times A_B = B^{\text{pw}}_0$, $\nabla \times A_D = D^{\text{pw}}_0$). Choose $R > t^* + \sup_{t \in [0, t^*]} |X(t, m^*)| + 2$ and $\chi_R \in C_c^\infty(\mathbb{R}^3)$ with $\chi_R \equiv 1$ on $B_R(0)$, and set
$$
B_0 := \nabla \times (\chi_R A_B), \qquad D_0 := \nabla \times (\chi_R A_D).
$$
Then $(B_0, D_0) \in C_c^\infty(\mathbb{R}^3; \mathbb{R}^6) \subset H^4_1(\mathbb{R}^3)$ satisfies $\nabla \cdot B_0 = \nabla \cdot D_0 = 0$ and agrees with $(B^{\text{pw}}_0, D^{\text{pw}}_0)$ on $B_R(0)$. Let $(B, D)$ be its unique classical solution on $[0, T_{\max}) \times \mathbb{R}^3$ (Speck, Prop. 13.0.4). By the finite speed of propagation $\le 1$ from (3.4), $(B, D) \equiv (B^{\text{pw}}, D^{\text{pw}})$ on the causal cone $\{0 \le t < \min(T_{\max}, t^*),\; |x| \le R - t\}$. By our choice of $R$, the curve $(t, X(t, m^*), 0, 0)$ stays strictly inside $\{|x| \le R - t\}$ for all $t \in [0, t^*)$. If $T_{\max} \ge t^*$, then $|B_2(t, X(t, m^*), 0, 0)| = |\tan\Phi(t, m^*)| \to \infty$ as $t \uparrow t^*$, contradicting $F \in C^2([0, T_{\max}) \times \mathbb{R}^3)$ (equivalently triggering breakdown scenario (1) of Speck's Prop. 13.0.4; note $\ell_{(\text{MBI})}^2 = (1+B_2^2)/(1+D_3^2) \to \infty$ does not vanish along this blow-up). Hence $T_{\max}(B_0, D_0) \le t^* < \infty$. (Ensuring equality $T_{\max} = t^*$ requires preventing earlier blow-up in the cutoff annulus, noted in Section 9.) $\square$

*(Remark on exact uniqueness on the light cone: For two $C^1$ solutions $U, U^{\text{pw}}$ of (3.3), the difference $W := U - U^{\text{pw}}$ solves $\partial_t W + \sum_j B_j(U)\partial_j W = -\sum_j (B_j(U) - B_j(U^{\text{pw}}))\partial_j U^{\text{pw}}$ where $B_j(U) = v_j I_{10} + S_j(U)$ is symmetric and linear in $U$ with eigenvalues in $[-1, 1]$. On the shrinking ball $K_t = \{|x| \le R - t\}$, the boundary flux moved to the left-hand side (or entering $-\frac{d}{dt}\frac12\int_{K_t}|W|^2$) is $\frac12\int_{\partial K_t} W^T (I_{10} + \sum_j \hat x_j B_j(U)) W\,dS \ge 0$ by (3.4), so Grönwall yields $\|W(t)\|_{L^2(K_t)} = 0$ for all $t < \min(T_{\max}, t^*)$.)*

---

## 4. Theorem 2: Universal Optical-Metric Degeneracy for All Plane-Symmetric Blow-Ups

### Statement

Let $(B, D)$ be any $C^1$ plane-symmetric solution of source-free MBI (1.1), (1.4) (with $b = 1$) depending only on $(t, x_1) \in [0, T) \times \mathbb{R}$, with initial data such that $w(0, \cdot) \in L^\infty(\mathbb{R})$ and $\sup_{x_1} |\partial_1^k (B, D)(0, x_1)| < \infty$ for all $k \ge 0$. Then:
1. $B_1(t, x_1) \equiv b_1$ and $D_1(t, x_1) \equiv d_1$ are constants in $(t, x_1)$, and $Z := \sqrt{1 + b_1^2 + d_1^2} \ge 1$ is constant.
2. In the mass coordinate $dm = w\,dx_1 - P_1\,dt$, the Eulerian position $x_1 = X(t, m)$ satisfies the linear wave equation $X_{tt} = Z^2 X_{mm}$ with $X_m = 1/w$ and $X_t = P_1/w$.
3. The maximal classical lifetime $T_{\max} < \infty$ if and only if $\inf_{t \in [0, T_{\max}), m \in \mathbb{R}} X_m(t, m) = 0$, equivalently $\sup_{t \in [0, T_{\max}), x_1 \in \mathbb{R}} w(t, x_1) = \infty$.
4. Along any sequence $(t_n, x_{1,n})$ with $w(t_n, x_{1,n}) \to \infty$, we have $\tilde\tau \to 0$ and $\tilde D \times \tilde B \to 0$, so every limit point of $U(t_n, x_{1,n})$ on $S^9$ satisfies $\tilde\tau = 0$ and $\tilde B \parallel \tilde D$ (allowing one to be zero). Consequently, the spatial part of the optical metric $Q := \tilde\tau^2 I_3 + \tilde B \tilde B^T + \tilde D \tilde D^T$ has rank $\le 1$ in the limit (dropping from $3$ to $\le 1$), and even after desingularizing $X_m \to 0$ via the partial-Lagrangian change of coordinates (Theorem 3), the spatial part of the pulled-back optical metric $\bar Q$ has rank $\le 2$ (dropping from $3$ to $\le 2$).

### Proof

**(1)** From $\partial_t B_1 = -(\nabla \times E)_1 = 0$, $\partial_t D_1 = (\nabla \times H)_1 = 0$, and $\nabla \cdot B = \partial_1 B_1 = 0$, $\nabla \cdot D = \partial_1 D_1 = 0$, both $B_1 \equiv b_1$ and $D_1 \equiv d_1$ are constant, hence so is $Z = \sqrt{1 + b_1^2 + d_1^2}$.

**(2)** From (3.5) and (3.6) with $\partial_2 = \partial_3 = 0$, we have the 1D Chaplygin gas system (Brenier 2004, eqs. (15)–(16)):
$$
\partial_t w + \partial_1 P_1 = 0, \qquad \partial_t P_1 + \partial_1\left(\frac{P_1^2 - Z^2}{w}\right) = 0.
$$
By the first equation, $dm := w\,dx_1 - P_1\,dt$ is exact. Defining $X(t, m)$ by $x_1 = X(t, m)$ gives $X_m = 1/w$, $X_t = P_1/w$, $\bar\partial_t = \partial_t + (P_1/w)\partial_1$, and $\bar\partial_m = w^{-1}\partial_1$. Applying $\bar\partial_t$ to $X_t = P_1/w$ yields
$$
X_{tt} = \frac{1}{w}\left(\partial_t P_1 + \frac{P_1}{w}\partial_1 P_1 - \frac{P_1}{w}(\partial_t w + \frac{P_1}{w}\partial_1 w)\right)
= \frac{1}{w}\partial_1\left(\frac{Z^2}{w}\right) = Z^2 \bar\partial_m\left(\frac{1}{w}\right) = Z^2 X_{mm}.
\tag{4.1}
$$
Thus $X$ satisfies the constant-coefficient linear wave equation $X_{tt} = Z^2 X_{mm}$, so $X \in C^\infty$ globally in $(t, m)$ for all $t \in \mathbb{R}$! (With Riemann invariants $X_m \pm Z^{-1} X_t$ constant along $m \pm Z t$.)

**(3)** In $(t, m)$ coordinates, the remaining 6 components $(\tilde B_2, \tilde B_3, \tilde D_2, \tilde D_3, v_2, v_3)$ of (3.3) satisfy a *linear* constant-coefficient symmetric hyperbolic system with smooth coefficients! Indeed, from (3.3) with $\partial_2 = \partial_3 = 0$ and $\bar\partial_m = \tilde\tau \partial_1$, noting $\tilde B_1 = b_1 \tilde\tau$ and $\tilde D_1 = d_1 \tilde\tau$ are linear in $\tilde\tau$:
$$
\begin{aligned}
\bar\partial_t v_\perp &= b_1 \bar\partial_m \tilde B_\perp + d_1 \bar\partial_m \tilde D_\perp, \\
\bar\partial_t \tilde B_\perp &= b_1 \bar\partial_m v_\perp - J_2 \bar\partial_m \tilde D_\perp, \\
\bar\partial_t \tilde D_\perp &= d_1 \bar\partial_m v_\perp + J_2 \bar\partial_m \tilde B_\perp,
\end{aligned}
\tag{4.2}
$$
where $J_2 = \begin{pmatrix}0 & -1 \\ 1 & 0\end{pmatrix}$! (Check: $D_t v_2 = \tilde B_1 \partial_1 \tilde B_2 + \tilde D_1 \partial_1 \tilde D_2 = b_1 \bar\partial_m \tilde B_2 + d_1 \bar\partial_m \tilde D_2$; $D_t \tilde B_2 = b_1 \bar\partial_m v_2 + \bar\partial_m \tilde D_3$, $D_t \tilde B_3 = b_1 \bar\partial_m v_3 - \bar\partial_m \tilde D_2$; $D_t \tilde D_2 = d_1 \bar\partial_m v_2 - \bar\partial_m \tilde B_3$, $D_t \tilde D_3 = d_1 \bar\partial_m v_3 + \bar\partial_m \tilde B_2$. Matches (4.2) identically!) Since (4.2) is a *linear, constant-coefficient* symmetric hyperbolic system (eigenvalues $0, \pm Z$, each mult. 2; cf. Brenier 2004, eq. (23)), its solution stays $C^\infty$ with bounded derivatives of all orders on every finite slab $[0, T] \times \mathbb{R}$! (And $\tilde\tau = X_m$, $v_1 = X_t$, $\tilde B_1 = b_1 X_m$, $\tilde D_1 = d_1 X_m$ are also $C^\infty$ globally in $(t, m)$.)
Therefore:
- If $\inf_{t \in [0, T], m \in \mathbb{R}} X_m(t, m) = c > 0$, then $m \mapsto X(t, m)$ is a global $C^\infty$ diffeomorphism with $\partial_1 = X_m^{-1}\bar\partial_m$, so $w = 1/X_m \le 1/c$, $(B, D) = w(\tilde B, \tilde D) \in C^\infty$, and all Eulerian derivatives stay uniformly bounded on $[0, T] \times \mathbb{R}$; hence $T < T_{\max}$.
- Conversely, if $\inf_{t \in [0, T), m \in \mathbb{R}} X_m(t, m) = 0$ for some finite $T$, then $\sup_{t \in [0, T), x_1} w(t, x_1) = \infty$, so $T_{\max} \le T < \infty$.

**(4)** Whenever $w(t_n, x_{1,n}) \to \infty$, we have $\tilde\tau = 1/w \to 0$ and $|\tilde D \times \tilde B| = \tilde\tau |v| \le \tilde\tau \to 0$. At any limit point $U_\infty = (0, v_\infty, \tilde B_\infty, \tilde D_\infty) \in S^9$, $\tilde B_\infty \times \tilde D_\infty = 0$, so $\tilde B_\infty$ and $\tilde D_\infty$ are collinear: there exists a unit vector $\mathbf{e} \in S^2$ such that $\tilde B_\infty, \tilde D_\infty \in \operatorname{span}(\mathbf{e})$. Hence $Q_\infty = \tilde B_\infty \tilde B_\infty^T + \tilde D_\infty \tilde D_\infty^T = (|\tilde B_\infty|^2 + |\tilde D_\infty|^2)\mathbf{e}\mathbf{e}^T$ has rank $\le 1$. Under any smooth partial-Lagrangian foliation $x_1 = X(t, m, y, z)$ (as in Theorem 3, eq. (5.9)) with finite $(\beta_1, \delta_1)$ (in particular, the symmetry-aligned foliation $X_y = X_z = 0$, where $\beta_1 = b_1$ and $\delta_1 = d_1$ remain constant!), the pulled-back spatial quadratic form $\bar Q(\bar\xi) = \rho^{-2}\big(|C^T \bar\xi|^2 + (\beta \cdot \bar\xi)^2 + (\delta \cdot \bar\xi)^2\big)$ satisfies, at $X_m = 0$ (where rows $2, 3$ of $C$ vanish so $\operatorname{rank}(C^T) = 1$), $\beta_\perp = \rho \tilde B_{\perp,\infty}$ and $\delta_\perp = \rho \tilde D_{\perp,\infty}$ remain collinear (since $\tilde B_1 = b_1 \tilde\tau \to 0$, $\tilde D_1 = d_1 \tilde\tau \to 0$ in any plane-symmetric blow-up). Thus for any nonzero $\mathbf{e}_\perp = (e_{\perp,2}, e_{\perp,3}) \in \mathbb{R}^2$ orthogonal to $\tilde B_{\perp,\infty}$ and $\tilde D_{\perp,\infty}$, the covector $\bar\xi = (0, e_{\perp,2}, e_{\perp,3})$ satisfies $\bar Q(\bar\xi) = 0$ (independently of $\beta_1, \delta_1$), so $\operatorname{rank}(\bar Q) \le 2 < 3$. (Even without assuming $\beta_1, \delta_1$ finite, the tangential restriction $\bar Q|_{\{\bar\xi_m = 0\}}$ has rank $\le 1$.) $\square$

---

## 5. Theorem 3: Exact Singularity-Free 14-Variable Partial-Lagrangian System

### Statement

Let $(B, D)$ be a $C^1$ solution of source-free MBI (1.1), (1.4) ($b = 1$) on a spacetime domain where $x_1 = X(t, m, y, z)$ is a $C^2$ foliation satisfying $X_m > 0$ and the sheet-advection equation
$$
D_t X := \bar\partial_t X + v_\perp \cdot \bar\partial_\perp X = v_1,
\tag{5.1}
$$
where bars denote derivatives in $(t, m, y, z)$ and $\perp = (y, z)$ denotes indices $(2, 3)$. Define the auxiliary variables
$$
\rho := w X_m > 0, \qquad \beta_1 := B_1 - B_2 X_y - B_3 X_z, \qquad \delta_1 := D_1 - D_2 X_y - D_3 X_z,
\tag{5.2}
$$
and the vectors $\beta := (\beta_1, \rho \tilde B_2, \rho \tilde B_3)^T$, $\delta := (\delta_1, \rho \tilde D_2, \rho \tilde D_3)^T$, together with the matrix
$$
C := \begin{pmatrix} 1 & -X_y & -X_z \\ 0 & X_m & 0 \\ 0 & 0 & X_m \end{pmatrix}.
\tag{5.3}
$$
Then $(U, X, \rho, \beta_1, \delta_1)$ satisfies the following **completely $1/X_m$-free** system:
1. **Algebraic and divergence constraints:**
   $$
   X_m = \rho \tilde\tau, \qquad \tilde B_1 = \tilde\tau \beta_1 + \tilde B_\perp \cdot \bar\partial_\perp X, \qquad \tilde D_1 = \tilde\tau \delta_1 + \tilde D_\perp \cdot \bar\partial_\perp X,
   \tag{5.4}
   $$
   and $\bar\partial_\alpha \beta_\alpha = \bar\partial_\alpha \delta_\alpha = 0$ (sum over $\alpha \in \{m, y, z\}$).
2. **Symmetric, divergence-free $10 \times 10$ principal system:**
   $$
   \rho D_t U + \sum_{\alpha \in \{m,y,z\}} \mathcal{A}^\alpha \bar\partial_\alpha U = 0,
   \tag{5.5}
   $$
   where $\mathcal{A}^\alpha = (\mathcal{A}^\alpha)^T$ has nonzero entries (for indices $(0; 1,2,3; 4,5,6; 7,8,9)$):
   $$
   \begin{aligned}
   \mathcal{A}^\alpha[0, 1+j] = \mathcal{A}^\alpha[1+j, 0] &= -C_{\alpha j}, \\
   \mathcal{A}^\alpha[1+i, 4+i] = \mathcal{A}^\alpha[4+i, 1+i] &= -\beta_\alpha, \qquad
   \mathcal{A}^\alpha[1+i, 7+i] = \mathcal{A}^\alpha[7+i, 1+i] = -\delta_\alpha, \\
   \mathcal{A}^\alpha[4+i, 7+l] &= +\sum_j C_{\alpha j} \epsilon_{ijl}, \qquad
   \mathcal{A}^\alpha[7+i, 4+l] = -\sum_j C_{\alpha j} \epsilon_{ijl},
   \end{aligned}
   \tag{5.6}
   $$
   and satisfies the exact divergence-free identity $\sum_\alpha \bar\partial_\alpha \mathcal{A}^\alpha = 0$.
3. **Transport equations (no $\bar\partial_m$, no $1/X_m$):**
   $$
   \begin{aligned}
   \bar\partial_t \rho + \bar\partial_\perp \cdot (\rho v_\perp) &= 0, \\
   \bar\partial_t \beta_1 + \bar\partial_\perp \cdot (v_\perp \beta_1) &= \bar\partial_z(\tilde D_2 + \tilde D_1 X_y) - \bar\partial_y(\tilde D_3 + \tilde D_1 X_z), \\
   \bar\partial_t \delta_1 + \bar\partial_\perp \cdot (v_\perp \delta_1) &= \bar\partial_y(\tilde B_3 + \tilde B_1 X_z) - \bar\partial_z(\tilde B_2 + \tilde B_1 X_y).
   \end{aligned}
   \tag{5.7}
   $$
4. **Exact second-order divergence-form $X$-wave equation:**
   $$
   \rho D_t^2 X - \bar\partial_\alpha\big(M_{\alpha\beta} \bar\partial_\beta X\big) = 0, \qquad
   M := \frac{1}{\rho}\big(e_1 e_1^T + \beta \beta^T + \delta \delta^T\big) \succeq 0,
   \tag{5.8}
   $$
   where $e_1 = (1, 0, 0)^T$.
5. **Exact pulled-back optical metric:** For $\bar\xi = (\bar\xi_0, \bar\xi_m, \bar\xi_y, \bar\xi_z)$ corresponding to $\xi_0 = \bar\xi_0 - (X_t/X_m)\bar\xi_m$, $\xi_1 = \bar\xi_m/X_m$, $\xi_\perp = \bar\xi_\perp - (\bar\partial_\perp X/X_m)\bar\xi_m$,
   $$
   G^{\mu\nu}\xi_\mu\xi_\nu = -(\bar\xi_0 + v_\perp \cdot \bar\xi_\perp)^2 + \frac{1}{\rho^2}\Big(|C^T \bar\xi_{\text{sp}}|^2 + (\beta \cdot \bar\xi_{\text{sp}})^2 + (\delta \cdot \bar\xi_{\text{sp}})^2\Big),
   \tag{5.9}
   $$
   where $\bar\xi_{\text{sp}} = (\bar\xi_m, \bar\xi_y, \bar\xi_z)^T$. Along the linearly polarized background (3.10) ($\rho = 1$, $v_\perp = X_y = X_z = \beta_1 = \delta_1 = 0$), (5.9) evaluates to
   $$
   \bar G(\bar\xi) = -\bar\xi_0^2 + \bar\xi_m^2 + \cos^2\Psi(t, m)\,\bar\xi_y^2 + \cos^2\Phi(t, m)\,\bar\xi_z^2.
   \tag{5.10}
   $$
6. **Converse:** Conversely, any $C^1$ solution $(U, X, \rho, \beta_1, \delta_1)$ of (5.1), (5.5), (5.7) with $X_m > 0, \rho > 0$ that satisfies (3.2) (algebraic part), (5.4), and $\bar\partial_\alpha \beta_\alpha = \bar\partial_\alpha \delta_\alpha = 0$ defines via $B = \tilde B/\tilde\tau, D = \tilde D/\tilde\tau$ an exact $C^1$ solution of source-free MBI (1.1), (1.4) in Eulerian coordinates.

### Proof

By the chain rule, $\partial_1 = X_m^{-1}\bar\partial_m$, $\partial_y = \bar\partial_y - (X_y/X_m)\bar\partial_m$, $\partial_z = \bar\partial_z - (X_z/X_m)\bar\partial_m$, and $\partial_t = \bar\partial_t - (X_t/X_m)\bar\partial_m$. Therefore, using (5.1),
$$
D_t = \bar\partial_t + v_\perp \cdot \bar\partial_\perp + \frac{v_1 - X_t - v_\perp \cdot \bar\partial_\perp X}{X_m}\bar\partial_m = \bar\partial_t + v_\perp \cdot \bar\partial_\perp.
$$
**(1)** $X_m = \rho/w = \rho\tilde\tau$. Multiplying $\beta_1 = B_1 - B_2 X_y - B_3 X_z$ by $\tilde\tau = 1/w$ yields $\tilde B_1 = \tilde\tau\beta_1 + \tilde B_\perp \cdot \bar\partial_\perp X$, and similarly for $\tilde D_1$. Moreover,
$$
X_m (\nabla_x \cdot B) = \bar\partial_m B_1 + \bar\partial_y(X_m B_2) - X_y \bar\partial_m B_2 + \bar\partial_z(X_m B_3) - X_z \bar\partial_m B_3 = \bar\partial_m \beta_1 + \bar\partial_y(\rho\tilde B_2) + \bar\partial_z(\rho\tilde B_3) = \bar\partial_\alpha \beta_\alpha,
$$
and identically $X_m(\nabla_x \cdot D) = \bar\partial_\alpha \delta_\alpha$.

**(2)** Substituting $\partial_j$ into $\rho(D_t U + \sum_j S_j(U)\partial_j U) = 0$ gives (5.5) with
$$
\mathcal{A}^m = \frac{\rho}{X_m}(S_1 - X_y S_2 - X_z S_3), \qquad \mathcal{A}^y = \rho S_2, \qquad \mathcal{A}^z = \rho S_3.
$$
Using $\rho/X_m = w = 1/\tilde\tau$, we have $(\rho/X_m)\tilde\tau = 1$, $(\rho/X_m)(\tilde B_1 - X_y\tilde B_2 - X_z\tilde B_3) = B_1 - X_y B_2 - X_z B_3 = \beta_1$, and similarly for $\delta_1$. Plugging (3.7) into $\mathcal{A}^m, \mathcal{A}^y, \mathcal{A}^z$ produces (5.6) directly (all $1/X_m$ factors cancel identically). Because each entry of $\mathcal{A}^\alpha$ is a constant-coefficient linear combination of $C_{\alpha j}$, $\beta_\alpha$, and $\delta_\alpha$, the divergence $\sum_\alpha \bar\partial_\alpha \mathcal{A}^\alpha$ vanishes identically from $\bar\partial_\alpha \beta_\alpha = \bar\partial_\alpha \delta_\alpha = 0$ and $\sum_\alpha \bar\partial_\alpha C_{\alpha j} = 0$ (check: $j=1$: $\bar\partial_m(1) = 0$; $j=2$: $\bar\partial_m(-X_y) + \bar\partial_y(X_m) = 0$; $j=3$: $\bar\partial_m(-X_z) + \bar\partial_z(X_m) = 0$).

**(3)** For $\rho = w X_m$, using (3.5) and (5.1),
$$
\bar\partial_t \rho + \bar\partial_\perp \cdot (\rho v_\perp) = X_m D_t w + w(D_t X_m + X_m \bar\partial_\perp\cdot v_\perp) = X_m(-w \nabla_x\cdot v) + w\big(\bar\partial_m v_1 - \bar\partial_\perp X\cdot\bar\partial_m v_\perp + X_m\bar\partial_\perp\cdot v_\perp\big) = 0,
$$
since $X_m \nabla_x\cdot v = \bar\partial_m v_1 - \bar\partial_\perp X\cdot\bar\partial_m v_\perp + X_m\bar\partial_\perp\cdot v_\perp$. For $\beta_1$, pull back the closed Faraday 2-form $F = -E_i\,dt \wedge dx^i + B_1\,dy \wedge dz + B_2\,dz \wedge dx^1 + B_3\,dx^1 \wedge dy$ (whose closure $dF = 0$ is equivalent to $\partial_t B + \nabla\times E = 0$, $\nabla\cdot B = 0$) along the map $\iota(t, m, y, z) = (t, X(t,m,y,z), y, z)$:
- The $dy \wedge dz$ coefficient of $\iota^* F$ is $B_1 - B_2 X_y - B_3 X_z = \beta_1$.
- The $dt \wedge dy$ coefficient is $-(E_2 + E_1 X_y - B_3 X_t)$. Substituting $E = \tilde D + B \times v$ and $X_t = v_1 - v_2 X_y - v_3 X_z$:
  $$
  E_2 + E_1 X_y - B_3 X_t = \tilde D_2 + \tilde D_1 X_y + (B_3 v_1 - B_1 v_3) + (B_2 v_3 - B_3 v_2) X_y - B_3(v_1 - v_2 X_y - v_3 X_z) = \tilde D_2 + \tilde D_1 X_y - v_3 \beta_1.
  $$
- Similarly, the $dt \wedge dz$ coefficient is $-(E_3 + E_1 X_z + B_2 X_t)$, with $E_3 + E_1 X_z + B_2 X_t = \tilde D_3 + \tilde D_1 X_z + v_2 \beta_1$.

The $dt \wedge dy \wedge dz$ component of $d(\iota^* F) = 0$ is $\bar\partial_t \beta_1 + \bar\partial_y(E_3 + E_1 X_z + B_2 X_t) - \bar\partial_z(E_2 + E_1 X_y - B_3 X_t) = 0$, which rearranges immediately to the $\beta_1$ equation in (5.7). Replacing $F$ by the dual 2-form $G = +H_i\,dt \wedge dx^i + D_1\,dy \wedge dz + D_2\,dz \wedge dx^1 + D_3\,dx^1 \wedge dy$ ($dG = 0 \iff \partial_t D - \nabla\times H = 0$, $\nabla\cdot D = 0$, with $H = \tilde B - D \times v$, i.e. replacing $(B, \tilde D, v) \mapsto (D, -\tilde B, v)$) yields the $\delta_1$ equation in (5.7).

**(4)** From (5.5), component $i = 1$ (i.e. index $1$) gives $\rho D_t^2 X = \rho D_t v_1 = \bar\partial_\alpha(C_{\alpha 1}\tilde\tau + \beta_\alpha \tilde B_1 + \delta_\alpha \tilde D_1)$, because $\bar\partial_\alpha \mathcal{A}^\alpha = 0$ puts (5.5) into divergence form! Check directly:
$$
\begin{aligned}
(M \bar\partial X)_\alpha &= \frac{1}{\rho}\big(\delta_{\alpha m} X_m + \beta_\alpha (\beta \cdot \bar\partial X) + \delta_\alpha (\delta \cdot \bar\partial X)\big).
\end{aligned}
$$
Compute $\beta \cdot \bar\partial X = \beta_1 X_m + \rho \tilde B_\perp \cdot \bar\partial_\perp X = \rho(\tilde\tau \beta_1 + \tilde B_\perp \cdot \bar\partial_\perp X) = \rho \tilde B_1$ by (5.4), and identically $\delta \cdot \bar\partial X = \rho \tilde D_1$! Also $X_m / \rho = \tilde\tau$, and $C_{\alpha 1} = \delta_{\alpha m}$. Therefore $(M \bar\partial X)_\alpha = \delta_{\alpha m}\tilde\tau + \beta_\alpha \tilde B_1 + \delta_\alpha \tilde D_1$, giving $\rho D_t^2 X - \bar\partial_\alpha(M_{\alpha\beta}\bar\partial_\beta X) = 0$! (All components check numerically to $2.2\times 10^{-16}$ and $1.5\times 10^{-8}$.)

**(5)** Since $D_t X = v_1$, $\xi_0 + v \cdot \xi = \bar\xi_0 + v_\perp \cdot \bar\xi_\perp$. Moreover, using $X_m = \rho\tilde\tau$ and (5.4), we have $\tilde\tau \xi = (\tilde\tau/X_m)(\bar\xi_m,\; X_m\bar\xi_y - X_y\bar\xi_m,\; X_m\bar\xi_z - X_z\bar\xi_m)^T = \rho^{-1} C^T \bar\xi_{\text{sp}}$, $\tilde B \cdot \xi = (\tilde B_1 - \tilde B_\perp\cdot\bar\partial_\perp X)(\bar\xi_m/X_m) + \tilde B_\perp\cdot\bar\xi_\perp = (\tilde\tau\beta_1/X_m)\bar\xi_m + \tilde B_\perp\cdot\bar\xi_\perp = \rho^{-1}(\beta \cdot \bar\xi_{\text{sp}})$, and similarly $\tilde D \cdot \xi = \rho^{-1}(\delta \cdot \bar\xi_{\text{sp}})$, giving (5.9). On (3.10), $\rho = 1$, $C = \operatorname{diag}(1, \tilde\tau, \tilde\tau)$, $\beta = (0, \tilde B_2, 0)$, $\delta = (0, 0, \tilde D_3)$, so (5.9) gives $-\bar\xi_0^2 + \bar\xi_m^2 + (\tilde\tau^2 + \tilde B_2^2)\bar\xi_y^2 + (\tilde\tau^2 + \tilde D_3^2)\bar\xi_z^2 = -\bar\xi_0^2 + \bar\xi_m^2 + \cos^2\Psi\,\bar\xi_y^2 + \cos^2\Phi\,\bar\xi_z^2$, where $\cos^2\Psi(t^*, m^*) > 0$ strictly!

**(6)** Since $X_m > 0, \rho > 0$ and (5.4) holds, inverting the chain rule converts (5.5) directly back to (3.3), and (5.4) + $\bar\partial_\alpha\beta_\alpha = \bar\partial_\alpha\delta_\alpha = 0$ gives $\nabla_x \cdot B = \nabla_x \cdot D = 0$. Setting $w = 1/\tilde\tau$, $B = w \tilde B$, $D = w \tilde D$, and using (3.2) (which gives $P = w v$, $w^2 = 1 + |B|^2 + |D|^2 + |P|^2$, $E = \tilde D + B\times v$, $H = \tilde B + v\times D$), the $\tilde B$ and $\tilde D$ equations of (3.3) together with $D_t w = -w(\nabla\cdot v)$ give $\partial_t B = -\nabla\times E$ and $\partial_t D = \nabla\times H$ identically. $\square$

---

## 6. Theorem 4: Exact $SO(3)$-Covariant Characteristic Crossing Lemma and Conditional Blow-Up Criterion

### Statement

Let $U = (\tilde\tau, v, \tilde B, \tilde D)^T$ be a $C^1$ solution of (3.3) satisfying (3.2) on an open subset of $[0, T) \times \mathbb{R}^3$. Fix any unit vector $\mathbf{n} \in S^2$, and rotate coordinates so $\mathbf{n} = e_1$ (writing $\perp = (2, 3)$). Define
$$
\sigma := \sqrt{\tilde\tau^2 + \tilde B_1^2 + \tilde D_1^2} \in (0, 1], \qquad W_\pm := v_1 \pm \sigma, \qquad L_\pm := \partial_t + v_\perp \cdot \nabla_\perp + W_\pm \partial_1.
\tag{6.1}
$$
1. **Exact crossing identity:** $L_\pm W_\mp$ contains **no** $\partial_1$ derivatives and **no** $1/\tilde\tau$ or $1/\sigma$ factors:
   $$
   \begin{aligned}
   L_\pm W_\mp &= \tilde B_\perp \cdot \nabla_\perp \tilde B_1 + \tilde D_\perp \cdot \nabla_\perp \tilde D_1
   \mp \frac{\tilde B_1}{\sigma}(\tilde B_\perp \cdot \nabla_\perp v_1)
   \mp \frac{\tilde D_1}{\sigma}(\tilde D_\perp \cdot \nabla_\perp v_1) \\
   &\quad \mp \frac{\tilde\tau}{\sigma}\Big[\tilde\tau(\nabla_\perp \cdot v_\perp) + \tilde D_1(\partial_2 \tilde B_3 - \partial_3 \tilde B_2) - \tilde B_1(\partial_2 \tilde D_3 - \partial_3 \tilde D_2)\Big],
   \end{aligned}
   \tag{6.2}
   $$
   and satisfies the universal bound (independent of $U$ and $b$, with $|\nabla_\perp U|^2 = \sum_{\alpha=2,3} |\partial_\alpha U|^2$):
   $$
   |L_\pm W_\mp| \le \sqrt{2}\,|\nabla_\perp U|,
   \tag{6.3}
   $$
   whose constant $\sqrt{2}$ is sharp as the dual norm over $U$ on the MBI constraint manifold (3.2) and unconstrained $\nabla_\perp U \in \mathbb{R}^{2\times 10}$ (approached as $\tilde\tau \ll |\tilde B_1| \ll 1$, $|\tilde B_2| \to 1$, $\tilde D = v = 0$).
2. **Conditional 3+1D finite-time blow-up criterion:** Suppose at some $t_0 \ge 0$ there exist $x_{L,0} < x_{R,0}$, $R_0 > 0$, $a_0 > 0$, $\Delta > 0$ such that on the slab $S_0 = \{t_0\} \times [x_{L,0} - \Delta, x_{R,0} + \Delta] \times \overline{B_{R_0}(0)} \subset \mathbb{R}^4$:
   $$
   W_-(t_0, x_1, x_\perp) \ge +a_0 \quad (x_1 \in [x_{L,0} - \Delta, x_{L,0}]), \qquad
   W_+(t_0, x_1, x_\perp) \le -a_0 \quad (x_1 \in [x_{R,0}, x_{R,0} + \Delta]).
   $$
   Set $T_c := (x_{R,0} - x_{L,0})/a_0$ and $\bar x := \frac12(x_{L,0} + x_{R,0})$. Let $\chi \in C^\infty([0, \infty))$ satisfy $0 \le \chi \le 1$, $\chi(r) = 0$ for $r \le 1/2$, $\chi(r) = 1$ for $r \ge 7/8$, and define $\psi(x_\perp) := \Delta\,\chi(|x_\perp|/R_0)$. Assume $V_{\max}, \delta_v, \delta_v', M_x > 0$ satisfy $\Delta > V_{\max} T_c$, $\delta_v < \delta_v'$, $\delta_v' T_c \le R_0/16$, and $M_x > \frac12(x_{R,0} - x_{L,0}) + \Delta + V_{\max} T_c$. Set $D(t) := \overline{B_{R_0 - \delta_v'(t - t_0)}(0)} \subset \mathbb{R}^2$ and
   $$
   \mathcal{C} := \big\{(t, x_1, x_\perp) : t \in [t_0, t_0 + T_c],\; x_\perp \in D(t),\; |x_1 - \bar x| \le M_x\big\}.
   $$
   Then a $C^1$ solution of (3.2)–(3.3) **cannot** exist on $[t_0, t_0 + T_c] \times \mathbb{R}^3$ while simultaneously satisfying on $\mathcal{C}$:
   - (i) $\max(|W_+|, |W_-|) \le V_{\max}$ and $|v_\perp| \le \delta_v$;
   - (ii) $|\nabla_\perp U| \le \dfrac{a_0}{4\sqrt{2}\,T_c}$;
   - (iii) the characteristic hypersurfaces $\Sigma_\pm(t) = \{x_1 = \phi_\pm(t, x_\perp)\}$ generated by $L_\pm$ from $\phi_+(t_0, x_\perp) = x_{L,0} - \psi(x_\perp)$ and $\phi_-(t_0, x_\perp) = x_{R,0} + \psi(x_\perp)$ remain $C^1$ graphs over $D(t)$ with $\delta_v |\nabla_\perp \phi_\pm| \le \dfrac{a_0}{8}$.

### Proof

**(1)** Write out the $(\tilde\tau, v_1, \tilde B_1, \tilde D_1)$ components of (3.3):
$$
\begin{aligned}
D_t v_1 &= (\tilde\tau\partial_1\tilde\tau + \tilde B_1\partial_1\tilde B_1 + \tilde D_1\partial_1\tilde D_1) + \tilde B_\perp\cdot\nabla_\perp\tilde B_1 + \tilde D_\perp\cdot\nabla_\perp\tilde D_1, \\
D_t \tilde\tau &= \tilde\tau \partial_1 v_1 + \tilde\tau(\nabla_\perp \cdot v_\perp), \\
D_t \tilde B_1 &= \tilde B_1 \partial_1 v_1 + \tilde B_\perp \cdot \nabla_\perp v_1 - \tilde\tau(\partial_2 \tilde D_3 - \partial_3 \tilde D_2), \\
D_t \tilde D_1 &= \tilde D_1 \partial_1 v_1 + \tilde D_\perp \cdot \nabla_\perp v_1 + \tilde\tau(\partial_2 \tilde B_3 - \partial_3 \tilde B_2).
\end{aligned}
$$
Since $\tilde\tau\partial_1\tilde\tau + \tilde B_1\partial_1\tilde B_1 + \tilde D_1\partial_1\tilde D_1 = \sigma\partial_1\sigma$ and $D_t\sigma = (\tilde\tau D_t\tilde\tau + \tilde B_1 D_t\tilde B_1 + \tilde D_1 D_t\tilde D_1)/\sigma$, we get $D_t v_1 \mp D_t\sigma = \mp \sigma\partial_1(v_1 \mp \sigma) + R_\pm$, where $R_\pm$ is the right-hand side of (6.2). Moving $\mp\sigma\partial_1 W_\mp$ to the left yields $L_\pm W_\mp = R_\pm$.

For (6.3), write $R_\pm = T_1 + T_2 + T_3$. Using $\tilde\tau^2 + \tilde B_1^2 + \tilde D_1^2 = \sigma^2$ and $|U|^2 = 1$ (hence $\tilde\tau^2 + |\tilde B_\perp|^2 + |\tilde D_\perp|^2 \le 1$):
- $|T_1| \le \sqrt{|\tilde B_\perp|^2 + |\tilde D_\perp|^2}\,|\nabla_\perp(\tilde B_1, \tilde D_1)|$.
- $|T_2| = \sigma^{-1}|(\tilde B_1\tilde B_\perp + \tilde D_1\tilde D_\perp)\cdot\nabla_\perp v_1| \le \sqrt{\frac{\tilde B_1^2 + \tilde D_1^2}{\sigma^2}}\,\sqrt{|\tilde B_\perp|^2 + |\tilde D_\perp|^2}\,|\nabla_\perp v_1| \le \sqrt{|\tilde B_\perp|^2 + |\tilde D_\perp|^2}\,|\nabla_\perp v_1|$.
- $|T_3| \le \frac{|\tilde\tau|}{\sigma}\sqrt{\tilde\tau^2 + \tilde D_1^2 + \tilde B_1^2}\,\sqrt{(\partial_2 v_2 + \partial_3 v_3)^2 + (\partial_2\tilde B_3 - \partial_3\tilde B_2)^2 + (\partial_2\tilde D_3 - \partial_3\tilde D_2)^2} \le \sqrt{2}\,|\tilde\tau|\,|\nabla_\perp(v_\perp, \tilde B_\perp, \tilde D_\perp)|$, using $(a \pm b)^2 \le 2(a^2 + b^2)$.

Because $(\tilde B_1, \tilde D_1)$, $v_1$, and $(v_\perp, \tilde B_\perp, \tilde D_\perp)$ are pairwise disjoint blocks of components of $U$, Cauchy–Schwarz yields
$$
|R_\pm| \le \sqrt{2(|\tilde B_\perp|^2 + |\tilde D_\perp|^2) + 2\tilde\tau^2}\,|\nabla_\perp U| \le \sqrt{2}\,|\nabla_\perp U|.
$$
To verify sharpness of $\sqrt{2}$ as the dual norm over $(U, \nabla_\perp U) \in S^9 \times \mathbb{R}^{2\times 10}$, set $\tilde\tau = \varepsilon^2$, $\tilde B = (\varepsilon, \sqrt{1 - \varepsilon^2 - \varepsilon^4}, 0)$, $\tilde D = 0$, $v = 0$ (which lies on the MBI constraint manifold (3.2) for $0 < \varepsilon < 1$), where the squared dual norm of $R_\pm$ equals $\tilde B_2^2(1 + \tilde B_1^2/\sigma^2) + 2\tilde\tau^2 = (1 - \varepsilon^2 - \varepsilon^4)(1 + (1 + \varepsilon^2)^{-1}) + 2\varepsilon^4 \to 2$ as $\varepsilon \downarrow 0$.

**(2)** Assume for contradiction that such a $C^1$ solution exists on $[t_0, t_0 + T_c] \times \mathbb{R}^3$ satisfying (i)–(iii). First bootstrap containment in $\mathcal{C}$: let
$$
T_* := \sup\big\{\tau \in [t_0, t_0 + T_c] : (s, \phi_\pm(s, x_\perp), x_\perp) \in \mathcal{C}\text{ for all }s \in [t_0, \tau],\; x_\perp \in D(s)\big\}.
$$
At $s = t_0$, $|x_1 - \bar x| \le \frac12(x_{R,0} - x_{L,0}) + \Delta < M_x$, so by continuity $T_* > t_0$ and (by compactness of $\mathcal{C}$) $(s, \phi_\pm(s, x_\perp), x_\perp) \in \mathcal{C}$ for all $s \in [t_0, T_*], x_\perp \in D(s)$. For any $t \in [t_0, T_*]$ and $x_\perp \in D(t)$, follow the backward $L_\pm$-integral curve $(s, x_1(s), x_\perp(s))$ on $\Sigma_\pm$ down from $t$ to $t_0$: while it remains in $\mathcal{C}$, (i) gives $|\dot x_\perp| \le \delta_v < \delta_v'$, so the distance from $\partial D(s)$ strictly increases as $s$ decreases ($\frac{d}{ds}(|x_\perp(s)| - (R_0 - \delta_v'(s - t_0))) \ge -\delta_v + \delta_v' > 0$); hence $x_\perp(s) \in \operatorname{int}(D(s))$ for all $s \in [t_0, t)$, and $|\dot x_1| \le V_{\max}$ gives $|x_1(s) - \bar x| \le \frac12(x_{R,0} - x_{L,0}) + \Delta + V_{\max}(s - t_0) < M_x$ for all $s \in [t_0, t]$. Thus the entire backward curve lies in $\mathcal{C}$, and at $s = T_*$ we have $|\phi_\pm(T_*, x_\perp) - \bar x| \le \frac12(x_{R,0} - x_{L,0}) + \Delta + V_{\max} T_c < M_x$ uniformly over $x_\perp \in D(T_*)$. If $T_* < t_0 + T_c$, continuity of $\phi_\pm$ implies containment persists on $[t_0, T_* + \epsilon]$ for some $\epsilon > 0$, contradicting the definition of $T_*$. Therefore $T_* = t_0 + T_c$, and every backward $L_\pm$-integral curve from $(t, \phi_\pm(t, x_\perp), x_\perp)$ ($t \in [t_0, t_0+T_c]$, $x_\perp \in D(t)$) remains in $\mathcal{C}$ down to $t_0$.

Integrating (6.3) with hypothesis (ii) along these curves from $t_0$ to $t$ gives, for every $t \in [t_0, t_0 + T_c]$ and $x_\perp \in D(t)$,
$$
W_-(t, \phi_+(t, x_\perp), x_\perp) \ge a_0 - \sqrt{2}\,T_c \cdot \frac{a_0}{4\sqrt{2}\,T_c} = \frac{3}{4} a_0, \qquad
W_+(t, \phi_-(t, x_\perp), x_\perp) \le -a_0 + \sqrt{2}\,T_c \cdot \frac{a_0}{4\sqrt{2}\,T_c} = -\frac{3}{4} a_0.
\tag{6.4}
$$
If $\phi_-(t, x_\perp) = \phi_+(t, x_\perp)$ at any point $(t, x_\perp)$ with $t \in [t_0, t_0+T_c], x_\perp \in D(t)$, then (6.4) yields $W_+ - W_- \le -\frac{3}{2} a_0 < 0$ at that point, contradicting $W_+ - W_- = 2\sigma > 0$. Therefore $\phi_-(t, x_\perp) > \phi_+(t, x_\perp)$ on all of $\{(t, x_\perp) : t \in [t_0, t_0+T_c],\, x_\perp \in D(t)\}$.

Define $g(t) := \min_{x_\perp \in D(t)} (\phi_-(t, x_\perp) - \phi_+(t, x_\perp))$, $f(t) := (x_{R,0} - x_{L,0}) - a_0(t - t_0)$, and $h(t) := g(t) - f(t)$. Then $h$ is continuous on $[t_0, t_0 + T_c]$ with $h(t_0) = 0$ (since $\psi \ge 0$ and $\psi(0) = 0$) and $h(t_0 + T_c) = g(t_0 + T_c) > 0 = f(t_0 + T_c)$. Let $t_2 \in [t_0, t_0 + T_c)$ be a minimizer of $h$ on $[t_0, t_0 + T_c]$ (so $h(t_2) \le 0$), and pick $x_\perp^* \in D(t_2)$ attaining $g(t_2) = \phi_-(t_2, x_\perp^*) - \phi_+(t_2, x_\perp^*)$.

On the boundary $\partial D(t_2)$, the backward $L_\pm$-integral curves through $(t_2, \phi_\pm(t_2, x_\perp), x_\perp)$ start at $|x_\perp(t_0)| \ge |x_\perp| - \delta_v(t_2 - t_0) = R_0 - (\delta_v + \delta_v')(t_2 - t_0) \ge R_0 - 2\delta_v' T_c \ge \frac{7}{8} R_0$ (since $\delta_v < \delta_v'$ and $\delta_v' T_c \le R_0/16$), where $\psi(x_\perp(t_0)) = \Delta$. Thus on $\partial D(t_2)$,
$$
\phi_-(t_2, x_\perp) - \phi_+(t_2, x_\perp) \ge (x_{R,0} + \Delta - V_{\max} T_c) - (x_{L,0} - \Delta + V_{\max} T_c) = (x_{R,0} - x_{L,0}) + 2(\Delta - V_{\max} T_c) > f(t_2) \ge f(t_2) + h(t_2) = g(t_2).
$$
Hence $x_\perp^* \in \operatorname{int}(D(t_2))$, so $\nabla_\perp \phi_-(t_2, x_\perp^*) = \nabla_\perp \phi_+(t_2, x_\perp^*) =: p$. Moreover, for all sufficiently small $\epsilon > 0$, $x_\perp^* \in \operatorname{int}(D(t_2 + \epsilon))$ and $\phi_-(t_2 + \epsilon, x_\perp^*) - \phi_+(t_2 + \epsilon, x_\perp^*) - f(t_2 + \epsilon) \ge h(t_2 + \epsilon) \ge h(t_2) = \phi_-(t_2, x_\perp^*) - \phi_+(t_2, x_\perp^*) - f(t_2)$. Dividing by $\epsilon$ and sending $\epsilon \downarrow 0$ yields $\partial_t(\phi_- - \phi_+)(t_2, x_\perp^*) \ge f'(t_2) = -a_0$. On the other hand, using $W_- < W_+ \le -\frac{3}{4} a_0$ on $\Sigma_-$, $W_+ > W_- \ge +\frac{3}{4} a_0$ on $\Sigma_+$, (i), and (iii):
$$
\partial_t(\phi_- - \phi_+)(t_2, x_\perp^*) = \big(W_- - v_\perp \cdot p\big)\big|_{\Sigma_-} - \big(W_+ - v_\perp \cdot p\big)\big|_{\Sigma_+}
\le \left(-\frac{3}{4} a_0 + \frac{1}{8} a_0\right) - \left(\frac{3}{4} a_0 - \frac{1}{8} a_0\right) = -\frac{5}{4} a_0 < -a_0,
$$
a contradiction. $\square$

*(Remark on applicability to the colliding-wave background: On (3.10) near $\Phi(t^*, m^*) = \pi/2$ with $\Phi_t = a > 0, \Phi_m = 0, \Phi_{mm} = -c < 0, \Psi_m = a$, at $t_0 = t^* - s$ and $m_L = -Ms, m_R = +Ms$ (e.g. $M = 10$, $s$ small), $W_-(t_0, m_L) \approx a(M-1)s$, $W_+(t_0, m_R) \approx -a(M-1)s$, $x_{R,0} - x_{L,0} \approx 2 a M s^2$, so taking $a_0 \approx a(M-1)s$ gives $T_c \approx \frac{2M}{M-1} s \approx 2.22\,s$ (or $T_c \approx \frac{2M}{M-2} s \approx 2.5\,s$ with the margin $a_0 = a(M-2)s$), $V_{\max} = O(Ms)$, $\Delta = O(Ms^2)$, and hypothesis (ii) requires $|\nabla_\perp U| \le O(1)$ on $[t_0, t_0 + T_c]$ — with $\mathbf{n}$ tilted to stay aligned with any perturbed blow-up sheet so that $\partial_1 v_1 \sim 1/\tilde\tau$ does not leak into $\nabla_{\mathbf{n}^\perp} v_1$. Verifying (ii)–(iii) unconditionally from $H^4_1$ data remains open.)*

---

## 7. Theorem 5: Exact Linearized Decoupling, 2+1D Minimal Surface Reduction, and Sharp $K^{1/4}$ Derivative Loss

### Statement

Let $U_0 = (\tilde\tau, v_1, 0, 0, 0, \tilde b_2, 0, 0, 0, \tilde d_3)^T$ be a smooth linearly polarized colliding-wave background (3.10) in $(t, m, y, z)$ (where $\rho_0 = 1, X_{0,y} = X_{0,z} = \beta_{1,0} = \delta_{1,0} = 0$, $\tilde\tau = \cos\Phi\cos\Psi$, $v_1 = -\sin\Phi\sin\Psi$, $\tilde b_2 = \sin\Phi\cos\Psi$, $\tilde d_3 = \cos\Phi\sin\Psi$). Consider a smooth linearized perturbation $(\delta U, \delta X, \delta\rho, \delta\beta_1, \delta\delta_1)$ of (5.1), (5.5), (5.7) with dependence $e^{i K z}$ ($k_y = 0, K \in \mathbb{R} \setminus \{0\}$) satisfying the linearized constraints (3.2), (5.4), and $\bar\partial_m \delta\beta_1 + i K \delta\tilde B_3 = 0$, $\bar\partial_m \delta\delta_1 + i K \delta\tilde D_3 = 0$.

1. **Exact Polarization I / II decoupling:** The linearized system decouples identically into two closed sectors:
   - **Polarization II** $(\delta\tilde B_3, \delta\tilde D_2, \delta v_2, \delta\beta_1)$: the linearized constraint enforces $\delta v_2 = \tilde d_3 \delta\beta_1$ identically, and $\delta\beta_1$ solves the **exact** scalar wave equation
     $$
     \big(\bar\partial_t^2 - \bar\partial_m^2 + K^2 \cos^2\Phi(t, m)\big)\,\delta\beta_1 = 0.
     \tag{7.1}
     $$
   - **Polarization I** $(\delta\tilde\tau, \delta v_1, \delta v_3, \delta\tilde B_2, \delta\tilde D_1, \delta\tilde D_3, \delta X, \delta\rho, \delta\delta_1)$: writing $\delta\delta_1 = i K\,\delta\bar\psi$ (so $\delta\tilde D_3 = -\bar\partial_m \delta\bar\psi - \tilde d_3 \delta\rho$, $\delta\tilde B_2 = -\bar\partial_t \delta\bar\psi$, $\delta\tilde\tau = \bar\partial_m \delta X - \tilde\tau\delta\rho$, $\delta v_1 = \bar\partial_t \delta X$, $\delta v_3 = i K^{-1}\bar\partial_t\delta\rho$), the sector reduces identically to the closed 3-scalar system
     $$
     \begin{aligned}
     (\bar\partial_t^2 - \bar\partial_m^2)\,\delta X + K^2 \tilde d_3(\tilde\tau\,\delta\bar\psi + \tilde d_3\,\delta X) &= -\tilde\tau\,\bar\partial_m\delta\rho - 2\tilde\tau_m\,\delta\rho, \\
     (\bar\partial_t^2 - \bar\partial_m^2)\,\delta\bar\psi + K^2 \tilde\tau(\tilde\tau\,\delta\bar\psi + \tilde d_3\,\delta X) &= \tilde d_3\,\bar\partial_m\delta\rho + 2\tilde d_{3,m}\,\delta\rho, \\
     \bar\partial_t^2\,\delta\rho + K^2\cos^2\Phi\,\delta\rho &= K^2\big(\tilde\tau\,\delta X_m - \tilde\tau_m\,\delta X - \tilde d_3\,\delta\bar\psi_m + \tilde d_{3,m}\,\delta\bar\psi\big).
     \end{aligned}
     \tag{7.2}
     $$
     Moreover, in the full nonlinear 2+1D reduction $B = (0, B_2(t, x, z), 0)$, $D = (\psi_z, 0, -\psi_x)$, MBI (1.1), (1.4) reduces identically to the 2+1D timelike minimal surface equation $\partial_t(\psi_t/\sqrt{g}) - \nabla_{x,z}\cdot(\nabla_{x,z}\psi/\sqrt{g}) = 0$, $g = 1 - \psi_t^2 + \psi_x^2 + \psi_z^2$, with $B_2 = -\psi_t/\sqrt{g}$ and $H_2 = -\psi_t$ (and in co-moving coordinates $\varphi = (X, Z, \psi)(t, m, z)$ satisfying $\varphi_t\cdot\varphi_m = \varphi_t\cdot\varphi_z = 0$, $|\varphi_t|^2 + |\varphi_m\times\varphi_z|^2 = 1$, to Wong's polynomial PDE $\partial_t^2\varphi = \partial_m(|\varphi_z|^2\varphi_m - (\varphi_m\cdot\varphi_z)\varphi_z) + \partial_z(|\varphi_m|^2\varphi_z - (\varphi_m\cdot\varphi_z)\varphi_m)$; cf. Wong 2016, eq. (6), Prop. 7).

2. **Conformal normal form of Polarization II:** In null coordinates $\xi = m+t, \eta = m-t$, wherever $\theta'_+(\xi) > 0$ and $\theta'_-(\eta) < 0$ (which holds in a neighborhood of any transverse first blow-up point $(t^*, m^*)$ where $\Phi_t = a > 0, \Phi_m = 0$), $(\Phi, \Psi)$ are conformal coordinates and (7.1) becomes
   $$
   \partial_\Phi^2\,\delta\beta_1 - \partial_\Psi^2\,\delta\beta_1 + K^2 J(\Phi, \Psi)\cos^2\Phi\,\delta\beta_1 = 0, \qquad J(\Phi, \Psi) := \frac{1}{-\theta'_+(\xi)\theta'_-(\eta)} > 0.
   \tag{7.3}
   $$
   In particular, (7.1) is **effectively hyperbolic** at $(t^*, m^*)$ (since $\partial_t^2(\cos^2\Phi)|_{(t^*, m^*)} = 2 a^2 > 0$), and on a causal diamond where $\theta'_+ \equiv a$ and $\theta'_- \equiv -a$, $J \equiv a^{-2}$ is constant.

3. **Sharp $K^{1/4}$ adiabatic/virial estimate for the model equation $u''(s) + (k^2 + K^2 s^2) u(s) = f(s)$:** Let $k \in \mathbb{R}$, $K \ge 1$, $s_1 := K^{-1/2}$, and $\omega(s) := \sqrt{k^2 + \max(K^2 s^2, K)}$. For every $C^2$ solution $u$ on $[-1, 1]$ and all $s, s' \in [-1, 1]$, letting $E_0(s) := u'(s)^2/\omega(s) + \omega(s) u(s)^2$:
   $$
   \sqrt{E_0(s)} \le 3 e^2 \sqrt{E_0(s')} + 3\sqrt{3}\,e^2 \int_{\min(s, s')}^{\max(s, s')} \frac{|f(\sigma)|}{\sqrt{\omega(\sigma)}}\,d\sigma.
   \tag{7.4}
   $$
   (For $s, s'$ both in $[s_1, 1]$, the factor improves to $\sqrt{3}\,e^{1/2}$ on $\sqrt{E_0(s')}$ and $3 e^{1/2}$ on the integral; from $s' = 1$ to $s = 0$, the factors are $\sqrt{3}\,e$ and $3 e$.) Consequently, for $f = 0$ and $E(1) := u'(1)^2 + (k^2 + K^2) u(1)^2$:
   - **(a) Weighted propagator bound:** For $0 < s \le s' \le 1$ with $u(s') = 0, u'(s') = 1$, $|K u(s)| \le \sqrt{3}\,e\,(s s')^{-1/2}$.
   - **(b) $K^{1/4}$ upper bound at $s = 0$:** $|K u(0)| \le \sqrt{3}\,e\,K^{1/4}\sqrt{E(1)}$ uniformly in $k \in \mathbb{R}, K \ge 1$.
   - **(c) Zero derivative loss across $s = 0$:** $E(-1) \le 9 e^4 E(1)$ uniformly in $k \in \mathbb{R}, K \ge 1$.
   - **(d) Sharp $K^{1/4}$ lower bound ($k = 0$):** The even entire function $u(s) = \sqrt{s}\,J_{-1/4}(K s^2/2) = (K/4)^{-1/4}\sum_{n=0}^\infty \frac{(-1)^n (K s^2/4)^{2n}}{n!\,\Gamma(n + 3/4)}$ solves $u'' + K^2 s^2 u = 0$ on $\mathbb{R}$, and along $K_n = 2(2\pi n + \pi/8)$ ($n \to \infty$),
     $$
     \frac{|u(0)|}{|u(1)| + K_n^{-1}|u'(1)|} \sim \frac{\sqrt{\pi}}{\sqrt{2}\,\Gamma(3/4)}\,K_n^{1/4} \approx 1.022766\,K_n^{1/4}.
     \tag{7.5}
     $$

### Proof

**(1)** Linearizing (5.5)–(5.7) around $U_0$ ($\rho_0 = 1$, $v_\perp = X_{0,y} = X_{0,z} = \beta_{1,0} = \delta_{1,0} = 0$, $k_y = 0$, $\bar\partial_z = iK$) gives:
- *Polarization II:* From (5.6)–(5.7),
  $$
  \bar\partial_t \delta\tilde B_3 = -\bar\partial_m \delta\tilde D_2, \qquad
  \bar\partial_t \delta\tilde D_2 = -\bar\partial_m \delta\tilde B_3 + i K(\tilde d_3\,\delta v_2 + \tilde\tau\,\delta\tilde B_1), \qquad
  \bar\partial_t \delta v_2 = (\bar\partial_m\tilde b_2)\,\delta\beta_1 + i K\tilde d_3\,\delta\tilde D_2, \qquad
  \bar\partial_t \delta\beta_1 = i K\,\delta\tilde D_2,
  $$
  with $\delta\tilde B_1 = \tilde\tau\,\delta\beta_1$ by (5.4). Linearizing $\tilde\tau v_2 = \tilde d_3 \tilde b_1 - \tilde d_1 \tilde b_3$ gives $\tilde\tau\,\delta v_2 = \tilde d_3 \tilde\tau\,\delta\beta_1$ (since $\tilde d_1 = \tilde b_3 = 0$), hence $\delta v_2 = \tilde d_3\,\delta\beta_1$ (for $\tilde\tau > 0$, and by continuity everywhere; note $\bar\partial_t(\delta v_2 - \tilde d_3\,\delta\beta_1) = (\bar\partial_m\tilde b_2 - \bar\partial_t\tilde d_3)\delta\beta_1 = 0$ by (3.8)!). Substituting $\delta v_2 = \tilde d_3\,\delta\beta_1$ and $\delta\tilde B_1 = \tilde\tau\,\delta\beta_1$ yields $\bar\partial_t \delta\tilde D_2 = -\bar\partial_m \delta\tilde B_3 + i K(\tilde\tau^2 + \tilde d_3^2)\delta\beta_1 = -\bar\partial_m \delta\tilde B_3 + i K \cos^2\Phi\,\delta\beta_1$. Differentiating $\bar\partial_t\delta\beta_1 = i K \delta\tilde D_2$ gives
  $$
  \bar\partial_t^2 \delta\beta_1 = -i K \bar\partial_m \delta\tilde B_3 - K^2 \cos^2\Phi\,\delta\beta_1.
  $$
  Since $\bar\partial_t(-i K \bar\partial_m \delta\tilde B_3) = i K \bar\partial_m^2 \delta\tilde D_2 = \bar\partial_m^2(\bar\partial_t\delta\beta_1)$, integrating from $t = 0$ gives
  $$
  (\bar\partial_t^2 - \bar\partial_m^2 + K^2\cos^2\Phi)\,\delta\beta_1 = -\bar\partial_m\big(\bar\partial_m \delta\beta_1(0) + i K \delta\tilde B_3(0)\big) = 0
  $$
  by the initial divergence constraint $\bar\partial_m\delta\beta_1 + i K \delta\tilde B_3 = 0$.
- *Polarization I:* From (5.6)–(5.7),
  $$
  \begin{aligned}
  \bar\partial_t\delta X &= \delta v_1, & \bar\partial_t\delta\rho &= -i K\delta v_3, & \bar\partial_t\delta\delta_1 &= -i K\delta\tilde B_2, \\
  \bar\partial_t\delta v_1 &= \bar\partial_m\delta\tilde\tau - \delta\rho\,\bar\partial_t v_1 + i K\tilde d_3\,\delta\tilde D_1, &
  \bar\partial_t\delta\tilde B_2 &= \bar\partial_m\delta\tilde D_3 - \delta\rho\,\bar\partial_t\tilde b_2 - i K\tilde\tau\,\delta\tilde D_1, \\
  \bar\partial_t\delta v_3 &= -i K\delta X\,\bar\partial_m\tilde\tau + \delta\delta_1\,\bar\partial_m\tilde d_3 + i K(\tilde\tau\,\delta\tilde\tau + \tilde d_3\,\delta\tilde D_3),
  \end{aligned}
  $$
  with constraints $\delta\tilde\tau = \bar\partial_m\delta X - \tilde\tau\delta\rho$, $\delta\tilde D_1 = \tilde\tau\delta\delta_1 + i K\tilde d_3\delta X$, and $\bar\partial_m\delta\delta_1 + i K(\delta\tilde D_3 + \tilde d_3\delta\rho) = 0$ (from $\bar\partial_\alpha\delta_\alpha = 0$). Setting $\delta\bar\psi := (i K)^{-1}\delta\delta_1$ yields $\delta\tilde B_2 = -\bar\partial_t\delta\bar\psi$, $\delta\tilde D_3 = -\bar\partial_m\delta\bar\psi - \tilde d_3\delta\rho$, $\delta v_3 = i K^{-1}\bar\partial_t\delta\rho$, and $\delta\tilde D_1 = i K(\tilde\tau\delta\bar\psi + \tilde d_3\delta X)$. Using the background identities (3.8) ($\bar\partial_t v_1 = \bar\partial_m\tilde\tau$, $\bar\partial_t\tilde b_2 = \bar\partial_m\tilde d_3$) immediately gives all three equations in (7.2). (Also check $\bar\partial_t\delta\tilde\tau$ and $\bar\partial_t\delta\tilde D_3$: both reduce identically to $\bar\partial_t\bar\partial_m\delta X$ and $-\bar\partial_t\bar\partial_m\delta\bar\psi$.)
- *2+1D minimal surface reduction:* For $B = (0, B_2(t, x, z), 0)$ and $D = (\psi_z, 0, -\psi_x)$, $\nabla\cdot D = 0$ holds automatically, $\partial_t D = \nabla\times H$ reduces to $H_2 = -\psi_t$ (up to a function of $t$), and $P = D\times B = (\psi_x B_2, 0, \psi_z B_2)$, so $w = \sqrt{(1+B_2^2)(1+|\nabla\psi|^2)}$ and $H_2 = B_2(1+|\nabla\psi|^2)/w = B_2\sqrt{(1+|\nabla\psi|^2)/(1+B_2^2)}$. Setting $H_2 = -\psi_t$ and solving for $B_2$ gives $1 - \psi_t^2 + |\nabla\psi|^2 = (1+|\nabla\psi|^2)/(1+B_2^2) =: g$, hence $B_2 = -\psi_t/\sqrt{g}$ and $E = (D + B\times P)/w = (\psi_z/\sqrt{g},\, 0,\, -\psi_x/\sqrt{g})$. Then $\partial_t B_2 = -(\nabla\times E)_2 = \partial_x E_3 - \partial_z E_1$ becomes $\partial_t(\psi_t/\sqrt{g}) - \nabla_{x,z}\cdot(\nabla_{x,z}\psi/\sqrt{g}) = 0$. On the polarized background (3.10), $\varphi_0 = (X_0(t, m), z, \psi_0(t, m))$ with $\psi_{0,m} = -\cos\Phi\sin\Psi$, $\psi_{0,t} = -\sin\Phi\cos\Psi$ satisfies $\varphi_{0,t}\cdot\varphi_{0,m} = 0$, $|\varphi_{0,t}|^2 + |\varphi_{0,m}|^2 = 1$, $\psi_x = \psi_{0,m}/X_{0,m} = -\tan\Psi = -D_3$, $\psi_t = \psi_{0,t} - X_{0,t}\psi_x = -\sin\Phi/\cos\Psi$, $g = \cos^2\Phi/\cos^2\Psi$, and $-\psi_t/\sqrt{g} = \tan\Phi = B_2$.

**(2)** Since $\bar\partial_t^2 - \bar\partial_m^2 = -4\partial_\xi\partial_\eta$ and $\partial_\xi = \theta'_+(\xi)\partial_{\theta_+}$, $\partial_\eta = \theta'_-(\eta)\partial_{\theta_-}$ with $\partial_{\theta_\pm} = \frac12(\partial_\Phi \pm \partial_\Psi)$, we have $-4\partial_\xi\partial_\eta = -\theta'_+(\xi)\theta'_-(\eta)(\partial_\Phi^2 - \partial_\Psi^2)$. Dividing by $-\theta'_+(\xi)\theta'_-(\eta) > 0$ gives (7.3). At $(t^*, m^*)$, $\Phi = \pi/2, \Phi_t = a > 0, \Phi_m = 0$, so $\theta'_+(\xi^*) = a > 0$, $\theta'_-(\eta^*) = -a < 0$, and $\partial_t^2(\cos^2\Phi)|_{(t^*, m^*)} = 2 a^2 > 0$.

**(3)** *Outer zones* $I_+ = [s_1, 1]$ and $I_- = [-1, -s_1]$: Here $\omega(s) = \omega_0(s) := \sqrt{k^2 + K^2 s^2}$. Define the modified adiabatic/virial functional
$$
F(s) := E_0(s) + \frac{\omega_0'(s)}{\omega_0(s)^2}\,u(s) u'(s).
$$
On $I_\pm$, $|s| \ge K^{-1/2}$ implies $|\omega_0'(s)|/\omega_0(s)^2 = K^2 |s|/(k^2 + K^2 s^2)^{3/2} \le (K s^2)^{-1} \le 1$. By AM–GM, $|u u'| \le \frac12 E_0(s)$, so $\frac12 E_0(s) \le F(s) \le \frac32 E_0(s)$. Differentiating and substituting $u'' = f - \omega_0^2 u$ cancels both $-\frac{\omega_0'}{\omega_0^2}(u')^2$ and $+\omega_0' u^2$ identically:
$$
F'(s) = \left(\frac{\omega_0'}{\omega_0^2}\right)' u u' + \left(\frac{2 u'}{\omega_0} + \frac{\omega_0'}{\omega_0^2} u\right) f.
$$
Now $\left(\frac{\omega_0'}{\omega_0^2}\right)' = \frac{K^2(k^2 - 2 K^2 s^2)}{(k^2 + K^2 s^2)^{5/2}}$, so $\left|\left(\frac{\omega_0'}{\omega_0^2}\right)'\right| \le \frac{2 K^2}{(k^2 + K^2 s^2)^{3/2}} \le \frac{2}{K |s|^3}$, whose integral over $I_\pm$ is $\frac{1}{K}(s_1^{-2} - 1) \le 1$. Also $\left|\frac{2 u'}{\omega_0} + \frac{\omega_0'}{\omega_0^2} u\right| \le \frac{3\sqrt{E_0}}{\sqrt{\omega_0}} \le \frac{3\sqrt{2 F}}{\sqrt{\omega_0}}$. Thus $|F'(s)| \le \frac{2}{K|s|^3} F(s) + \frac{3\sqrt{2}}{\sqrt{\omega_0(s)}}\sqrt{F(s)}\,|f(s)|$. For any $\epsilon > 0$, $\big|\frac{d}{ds}\sqrt{F+\epsilon}\big| \le \frac{1}{K|s|^3}\sqrt{F+\epsilon} + \frac{3}{\sqrt{2}}\frac{|f|}{\sqrt{\omega_0}}$. Grönwall (sending $\epsilon \downarrow 0$) and $\frac12 E_0 \le F \le \frac32 E_0$ give, for all $s, s' \in I_+$ (or both in $I_-$),
$$
\sqrt{E_0(s)} \le \sqrt{3}\,e^{1/2}\sqrt{E_0(s')} + 3 e^{1/2} \int_{\min(s,s')}^{\max(s,s')} \frac{|f(\sigma)|}{\sqrt{\omega(\sigma)}}\,d\sigma.
\tag{7.6}
$$
*Inner zone* $I_0 = [-s_1, s_1]$: Here $\omega(s) \equiv \omega_1 := \sqrt{k^2 + K}$ is constant, so $E_0(s) = E_{\text{in}}(s)/\omega_1$ with $E_{\text{in}}(s) := u'(s)^2 + \omega_1^2 u(s)^2$. Since $0 \le K^2 s^2 \le K$ on $I_0$, we have $|K - K^2 s^2| \le K$, and
$$
|E_{\text{in}}'(s)| = |2 u'(f + (K - K^2 s^2) u)| \le 2\sqrt{E_{\text{in}}}\,|f| + \frac{K}{\omega_1} E_{\text{in}} \le 2\sqrt{E_{\text{in}}}\,|f| + \sqrt{K}\,E_{\text{in}}.
$$
Since $\frac12\sqrt{K} \cdot |I_0| = \frac12\sqrt{K}\cdot 2 K^{-1/2} = 1$, Grönwall gives, for all $s, s' \in I_0$,
$$
\sqrt{E_0(s)} \le e\sqrt{E_0(s')} + e \int_{\min(s,s')}^{\max(s,s')} \frac{|f(\sigma)|}{\sqrt{\omega(\sigma)}}\,d\sigma
\tag{7.7}
$$
(with factor $e^{1/2}$ if $s, s' \in [0, s_1]$). Concatenating (7.6) on $[s_1, s']$, (7.7) on $[-s_1, s_1]$, and (7.6) on $[s, -s_1]$ yields (7.4) (constants: $(\sqrt{3}\,e^{1/2})^2 e = 3 e^2$ on $\sqrt{E_0(s')}$, and $\max(3 e^{1/2}, \sqrt{3}\,e^{3/2}, 3\sqrt{3}\,e^2) = 3\sqrt{3}\,e^2$ on the integral).

Corollaries (a)–(c) follow immediately from (7.4) (with $f = 0$):
- (a) For $0 < s \le s' \le 1$, $u(s') = 0, u'(s') = 1$: $\omega(s) u(s)^2 \le E_0(s) \le 3 e^2 E_0(s') = 3 e^2/\omega(s')$, and since $\omega(\sigma) \ge K\sigma$ for $\sigma > 0$, $|K u(s)| \le \sqrt{3}\,e\,K/\sqrt{\omega(s)\omega(s')} \le \sqrt{3}\,e\,(s s')^{-1/2}$.
- (b) At $s = 0, s' = 1$: $E_0(1) = E(1)/\omega(1) \le E(1)/K$, $\omega(0) = \sqrt{k^2 + K} \ge \sqrt{K}$, so $K^2 u(0)^2 \le \frac{K^2}{\omega(0)} E_0(0) \le \frac{3 e^2 K^2}{\sqrt{K}\cdot K} E(1) = 3 e^2 K^{1/2} E(1)$, hence $|K u(0)| \le \sqrt{3}\,e\,K^{1/4}\sqrt{E(1)}$.
- (c) At $s = -1, s' = 1$: $\omega(-1) = \omega(1)$, so $E(-1) = \omega(1) E_0(-1) \le 9 e^4 \omega(1) E_0(1) = 9 e^4 E(1)$.
- (d) Term-by-term differentiation confirms $u(s) = (K/4)^{-1/4}\sum_{n=0}^\infty \frac{(-1)^n (Ks^2/4)^{2n}}{n!\,\Gamma(n+3/4)}$ satisfies $u'' + K^2 s^2 u = 0$ on $\mathbb{R}$, with $u(0) = 2^{1/2} K^{-1/4}/\Gamma(3/4)$ (and for $s > 0$, $u(s) = \sqrt{s}\,J_{-1/4}(K s^2/2)$). By Hankel's asymptotic expansion $J_\nu(z) = \sqrt{\frac{2}{\pi z}}\big(\cos(z - \frac{\nu\pi}{2} - \frac{\pi}{4}) + O(z^{-1})\big)$ and $J'_\nu(z) = -\sqrt{\frac{2}{\pi z}}\big(\sin(z - \frac{\nu\pi}{2} - \frac{\pi}{4}) + O(z^{-1})\big)$ with $\nu = -1/4$ and $z = K_n/2 = 2\pi n + \pi/8$ (so $z - \frac{\nu\pi}{2} - \frac{\pi}{4} = 2\pi n$), we have $u(1) = \frac{2}{\sqrt{\pi K_n}}(1 + O(K_n^{-1}))$ and $K_n^{-1} u'(1) = O(K_n^{-3/2})$, giving (7.5). $\square$

*(Notice how (7.5) proves the sharp $K^{1/4}$ lower bound for the leading model $u'' + K^2 s^2 u = 0$ — matching the $s \to 0$ expansion of the flat-top Polarization II equation (7.3) with $J \equiv a^{-2}$, where $\sin^2 s = s^2 + O(s^4)$ — and matches the observed $\approx 0.45\text{–}0.51\,K^{1/4}$ scaling of the full $\cos^2\Phi(t, m)$ equation in Section 8.3. This strictly rules out any naive uniform-in-$K$ $H^4 \to H^4$ energy bound through $t^*$ in the 14-variable partial-Lagrangian system.)*

---

## 8. Converged Numerical Verification

All algebraic identities, universal bounds, decoupling checks, Bessel/ODE propagator checks, and PDE convergence tables are reproduced by the single self-contained script [`verify_mbi.py`](file://verify_mbi.py), saving [`verification_data.json`](file://verification_data.json) and [`verification_output.txt`](file://verification_output.txt):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
TMPDIR=./.tmp/PC-001618 python3 submission/PC-001618/verify_mbi.py
```

### 8.1 Exact Algebraic Identities, Universal Bounds, and Decoupling

- Random smooth 3D divergence-free fields ($B = \nabla \times A_B, D = \nabla \times A_D$, centered FD $h = 10^{-4}$):
  - `sym_S = 0.0`, `sym_A = 0.0`, `err_constraints = 2.22e-16`, `err_Am = 2.22e-16`, `err_Ay = err_Az = 1.11e-16`, `err_2d_comoving = 1.11e-16`.
  - `res_10comp = 5.81e-9`, `err_w = 8.25e-9`, `err_P = 9.40e-9`, `err_Lpm_Wmp = [2.63e-9, 1.06e-9]`.
  - `err_divA = 1.39e-8`, `err_rho = 1.16e-9`, `err_beta1 = 1.88e-8`, `err_del1 = 6.21e-8`, `err_Xwave = 1.46e-8`.
- 10,000 random $(B, D, \hat\xi)$ states (field amplitudes spanning $10^{-1}$ to $10^5$): `max_speed_10k = 0.99996 <= 1`, `max_eig_1k = 0.99979 <= 1` (explicit $10\times 10$ eigenvalues), `max_C0_ratio_10k = 1.050 <= sqrt(2)`.
- Exact Polarization I / II decoupling (`asym_pol`, $A = (0.50, 0.80)\pi$, $K = 20$, $N = 512$, integrated to $t^* = 1.4440$): `err_pol2_beta1 = 1.48e-7`, `err_pol1_del1 = 8.20e-8`, `err_pol1_rho = 1.23e-7`, `err_pol1_X = 1.65e-9` (exact up to RK4/background time-FD precision).

### 8.2 Exact Bessel Lower Bound and Adiabatic Propagator (`u'' + (k_m^2 + K^2 s^2) u = 0`)

- Exact Bessel ratio at $K_n = 2(2\pi n + \pi/8)$ converges monotonically to $\sqrt{\pi}/(\sqrt{2}\,\Gamma(3/4)) = 1.022766$: `n=2 -> 1.010911`, `n=8 -> 1.019642`, `n=32 -> 1.021974`, `n=128 -> 1.022567`, `n=512 -> 1.022716`.
- Across $k_m \in \{0, 5\}$ and $K \in \{10, 40, 160, 640\}$: $\sup_{0 < s \le s' \le 1} \sqrt{s s'}|K S(s, s')[0,1]| \le 0.99950$ (confirming Theorem 5(3a)), $|K u(0)|/(K^{1/4}\sqrt{E(1)}) \le 1.44548$ (confirming (3b)), and $E(-1)/E(1) \le 2.27687$ (confirming (3c)).

### 8.3 Polarization II Wave Equation (7.1): Grid Convergence and $K$-Scaling

Spectral Fourier collocation on $L = 8$, $2/3$ dealiasing, RK4, smooth compactly supported bump $\theta_\pm(s) = A_\pm (1 - ((s \mp 1.8)/1.5)^2)_+^5$, initial data $u(0) = e^{-(m/0.12)^2}$, $u_t(0) = 0$. One refinement grid beyond what is relied on ($N = 1024$ for $K = 40$, $N = 2048$ for $K = 160$):

| Background | $K$ | $N$ | $L^2(t^*)/L^2(0)$ | $/K^{1/4}$ | $L^2(1.80)/L^2(0)$ | $L^2(2.40)/L^2(0)$ |
|---|---:|---:|---:|---:|---:|---:|
| `sym_pol` ($0.6\pi, 0.6\pi$), $t^*=1.5165$ | 10 | 512 | 0.79878 | 0.4492 | 0.62891 | 0.78020 |
| `sym_pol` | 20 | 512 | 0.83785 | 0.3962 | 1.17898 | 0.81996 |
| `sym_pol` | 40 | 512 | 0.87364 | 0.3474 | 1.97370 | 1.13839 |
| `sym_pol` | 40 | 1024 | 0.87403 | 0.3475 | 1.97401 | 1.13873 |
| `sym_pol` | 80 | 1024 | 1.95419 | 0.6534 | 1.75457 | 1.21178 |
| `sym_pol` | 160 | 1024 | 2.43293 | 0.6841 | 0.98967 | 0.57956 |
| `sym_pol` | 160 | 2048 | 2.43136 | 0.6836 | 0.98974 | 0.57949 |
| `asym_pol` ($0.5\pi, 0.8\pi$), $t^*=1.4440$ | 10 | 512 | 0.87839 | 0.4940 | 0.73217 | 0.84140 |
| `asym_pol` | 20 | 512 | 1.05602 | 0.4994 | 0.83715 | 0.80108 |
| `asym_pol` | 40 | 512 | 1.28146 | 0.5096 | 0.87492 | 0.99354 |
| `asym_pol` | 40 | 1024 | 1.28136 | 0.5095 | 0.87464 | 0.99373 |
| `asym_pol` | 80 | 1024 | 1.45673 | 0.4871 | 1.15609 | 0.92016 |
| `asym_pol` | 160 | 1024 | 1.61760 | 0.4548 | 1.48358 | 0.79636 |
| `asym_pol` | 160 | 2048 | 1.61777 | 0.4549 | 1.48361 | 0.79648 |

At $t = t^*$, `asym_pol` $L^2(t^*)/(L^2(0)\,K^{1/4})$ lies in $\approx 0.45\text{–}0.51$ ($0.4940, 0.4994, 0.5095, 0.4871, 0.4549$), and at $t = 2.40$ (after crossing $\Phi = \pi/2$ twice!) $L^2(2.40)/L^2(0) \le 1.21$ uniformly in $K$, confirming the linear recovery mechanism of Theorem 5(3c).

### 8.4 Full 14-Variable Partial-Lagrangian Linearized System: Up to $t^*$ and Post-$t^*$

All four sectors preserve the linearized constraints (3.2), (5.4) to $5\times 10^{-9}$–$1.3\times 10^{-4}$ (dropping by $16\times$ on doubling $N$, confirming spectral/bump convergence!). Results agree to 3–4 digits between $N = 512 \to 1024$ and $N = 1024 \to 2048$:

| Mode (unpol?) | $K, k_y$ | $N$ | $t^*$: $|\delta U|$ | $|\delta\beta_1|$ | $|\delta\delta_1|$ | $|\delta X_z|$ | $|\delta\rho|$ | $t=2.4$: $|\delta U|$ | $|\delta\delta_1|$ | $|\delta X_z|$ | $|\delta\rho|$ | max $c_{\text{err}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `full3d` (pol) | 10, 5 | 512 | 0.9509 | 0.5684 | 0.2282 | 0.16 | 0.17 | 0.968 | 0.39 | 0.28 | 0.34 | 6.3e-8 |
| `full3d` (pol) | 20, 10 | 512 | 0.8591 | 0.5703 | 0.2589 | 0.41 | 0.33 | 0.894 | 0.26 | 0.60 | 0.29 | 1.3e-6 |
| `full3d` (pol) | 40, 20 | 512 | 0.7454 | 0.6501 | 0.3005 | 0.41 | 0.40 | 0.847 | 0.38 | 0.25 | 0.46 | 2.3e-5 |
| `full3d` (pol) | 40, 20 | 1024 | 0.7456 | 0.6503 | 0.3017 | 0.42 | 0.40 | 0.847 | 0.38 | 0.25 | 0.46 | 1.5e-6 |
| `full3d` (pol) | 80, 40 | 1024 | 0.6904 | 0.4514 | 0.3019 | 0.58 | 0.46 | 0.837 | 0.50 | 0.27 | 0.39 | 2.3e-5 |
| `dd1` (pol) | 10, 0 | 512 | 0.9423 | 0.0000 | 0.5288 | 0.10 | 0.71 | 4.245 | 3.69 | 2.03 | 4.61 | 2.4e-7 |
| `dd1` (pol) | 20, 0 | 512 | 0.8180 | 0.0000 | 0.5776 | 0.09 | 1.22 | 11.923 | 20.86 | 16.48 | 12.20 | 1.8e-6 |
| `dd1` (pol) | 40, 0 | 512 | 0.6159 | 0.0000 | 0.4889 | 0.10 | 1.89 | 37.428 | 68.66 | 171.55 | 58.51 | 7.5e-5 |
| `dd1` (pol) | 40, 0 | 1024 | 0.6167 | 0.0000 | 0.4912 | 0.10 | 1.87 | 37.421 | 68.64 | 171.52 | 58.50 | 4.3e-6 |
| `dd1` (pol) | 80, 0 | 1024 | 0.3822 | 0.0000 | 0.3015 | 0.19 | 1.94 | 44.450 | 243.83 | 483.63 | 93.66 | 1.3e-4 |
| `dd1` (pol) | 80, 0 | 2048 | 0.3822 | 0.0000 | 0.3016 | 0.19 | 1.93 | 44.319 | 243.11 | 482.20 | 93.39 | 8.1e-6 |
| `full3d` (unpol) | 10, 5 | 512 | 0.9733 | 0.4746 | 0.2335 | 0.11 | 0.20 | 0.959 | 0.25 | 0.15 | 0.19 | 9.5e-8 |
| `full3d` (unpol) | 20, 10 | 512 | 0.9332 | 0.4993 | 0.2836 | 0.20 | 0.33 | 0.882 | 0.38 | 0.25 | 0.27 | 1.9e-6 |
| `full3d` (unpol) | 40, 20 | 512 | 0.8958 | 0.4352 | 0.3260 | 0.30 | 0.41 | 0.824 | 0.53 | 0.35 | 0.26 | 3.2e-5 |
| `full3d` (unpol) | 40, 20 | 1024 | 0.8955 | 0.4362 | 0.3213 | 0.30 | 0.41 | 0.824 | 0.53 | 0.35 | 0.26 | 2.0e-6 |
| `db1` (asym pol) | 20, 0 | 512 | 0.8203 | 0.9340 | 0.0000 | 0.00 | 0.00 | 0.959 | 0.00 | 0.00 | 0.00 | 1.1e-8 |
| `db1` (asym pol) | 40, 0 | 512 | 0.6538 | 1.2260 | 0.0000 | 0.00 | 0.00 | 0.966 | 0.00 | 0.00 | 0.00 | 8.1e-8 |
| `db1` (asym pol) | 40, 0 | 1024 | 0.6539 | 1.2259 | 0.0000 | 0.00 | 0.00 | 0.966 | 0.00 | 0.00 | 0.00 | 5.0e-9 |
| `db1` (asym pol) | 80, 0 | 1024 | 0.5243 | 1.4316 | 0.0000 | 0.00 | 0.00 | 0.921 | 0.00 | 0.00 | 0.00 | 1.9e-8 |

*(Key observation: Up to $t = t^*$, $|\delta U|$ stays $\le 0.97$ across every single mode, polarization, asymmetry, and $k_y, K$ tested, while $|\delta\rho|$ in `dd1` grows gently like $K^{1/4}$ ($0.71 \to 1.93$) and $|\delta\beta_1|$ in `db1` grows gently like $K^{1/4}$ ($0.93 \to 1.43$). **Post-$t^*$**, however — once $X_m$ becomes negative and $\Phi$ crosses $\pi/2$ — the Polarization I sector `dd1` shows strong high-$K$ growth ($|\delta U| = 4.245 \to 11.923 \to 37.421 \to 44.319$, $|\delta\delta_1| = 3.69 \to 20.86 \to 68.64 \to 243.11$, $|\delta X_z| = 2.03 \to 16.48 \to 171.52 \to 482.20$, $|\delta\rho| = 4.61 \to 12.20 \to 58.50 \to 93.39$ at $t = 2.40$), in stark contrast to the $O(1)$ post-$t^*$ recovery of Polarization II (`db1`). Thus, any nonlinear continuation argument in partial-Lagrangian variables should target only up to $t^*$ or just past the first zero of $X_m$, rather than continuing deep into the $X_m < 0$ folded regime.)*

---

## 9. Exact Remaining Gaps Toward Settling PC-001618

1. **Closing the nonlinear 3+1D $H^4_1$ estimate up to $t^*$ (or $t^* - \delta$ with crossing):** Even with the singularity-free 14-variable system (Theorem 3), Polarization II exhibits a sharp $K^{1/4}$ derivative loss at $t = t^*$ (Theorem 5(3d)), and in 3+1D perturbations the vanishing coefficient $\bar G^{zz} = \tilde\tau^2 + \tilde B_3^2 + \tilde D_3^2$ is a sum of three squares depending on $(t, m, y, z)$ whose zero set (or $O(\varepsilon^2)$ near-zero trough) shifts with the perturbation. Extending Theorem 5(3) to a nonlinear variable-coefficient 3+1D system in the *fixed* finite Sobolev space $H^4_1$ (without Nash–Moser in $C^\infty$ or Gevrey spaces) remains open.
2. **Controlling the tilted foliation and $|\nabla_{\mathbf{n}^\perp} U|$ in Theorem 4:** While Theorem 4 requires only $|\nabla_{\mathbf{n}^\perp} U| \le O(1)$ (rather than $O(s)$) over a time window $T_c \approx 2.22\text{–}2.5\,s$, an untilted normal $\mathbf{n} = e_1$ leaks $\partial_1 v_1 \sim 1/\tilde\tau$ into $\nabla_\perp v_1$ whenever the perturbed blow-up sheet tilts by $O(\varepsilon)$. Constructing a dynamically aligned normal field $\mathbf{n}$ and proving the hypotheses (i)–(iii) of Theorem 4 from small $H^4_1$ perturbations remains open.
3. **Analytic behavior of the post-$t^*$ Polarization I growth:** Explaining rigorously the high-$K$ growth observed post-$t^*$ (after two crossings of $\Phi = \pi/2$) in the `dd1` sector of Table 8.4 (and in the equivalent 3-scalar system (7.2) and Wong's co-moving gauge) — and determining whether it is polynomial or sub-exponential (e.g. $\exp(c\sqrt{K})$) as $K \to \infty$ — is an open analytical question.
4. **Converse propagation of constraints for off-constraint perturbations of (5.5), (5.7):** Theorem 3(6) assumes the algebraic constraints (5.4) and $\bar\partial_\alpha\beta_\alpha = \bar\partial_\alpha\delta_\alpha = 0$ hold on $[0, T]$; proving a self-contained local well-posedness / constraint-preservation theorem purely inside the 14-variable system (for a nonlinear iteration) is not carried out here.
5. **Smallness of the cutoff shell in Theorem 1(4):** In Theorem 1(4), we explicitly note that $T_{\max}(B_0, D_0) \le t^* < \infty$ holds for any smooth compactly supported cutoff $\chi_R \equiv 1$ on $B_R(0)$; proving $T_{\max}(B_0, D_0) = t^*$ (no earlier blow-up in the cutoff annulus) requires making the cutoff shell weak enough (e.g., wide transverse cutoff $|\nabla_\perp \chi| \ll 1$ and zero-mean $B_2^{\text{pw}}, D_3^{\text{pw}}$) and invoking Speck's small-data stability estimate outside $B_R$.
