# PC-001618 — Open-neighborhood stability of finite-time blow-up in source-free Maxwell–Born–Infeld electrodynamics

**Verdict** — Partial result. The constrained $H^4_1$ neighborhood question remains open.

**Problem** — PC-001618, following the question in Kiessling, *Phys. Rev. D* 100, 065012 (2019), Sec. III.B.2.

---

## 1. Problem and scope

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

Consider smooth finite-energy reference data agreeing with plane blow-up data on a ball large enough for the domain-of-dependence argument. **Does some such reference datum have a constrained $H^4_1$ neighborhood in which every datum has finite maximal classical lifetime?** Throughout, the pair norm is the one specified in PC-001618 (compare Speck, Definition 9.1.1),

$$
\|(B, D)\|_{H^4_1}^2 = \sum_{|\gamma| \le 4} \int_{\mathbb{R}^3} (1 + |x|^2)^{1 + |\gamma|} \big(|\partial^\gamma B(x)|^2 + |\partial^\gamma D(x)|^2\big)\,dx.
\tag{1.3}
$$

**Normalization ($b = 1$).** If $(B,D,E,H)$ solves the equations at $b=1$, then $b(B,D,E,H)$ solves them at parameter $b$, since $\mathcal H_b(bB,bD)=b^2\mathcal H_1(B,D)$. This scales the initial $H^4_1$ norm by $b$. Hence we set $b = 1$ without loss of generality. Write $P:=D\times B$ (equal to $E\times H$ by Section 3) and use the shifted density $w:=1+\mathcal H_1=\sqrt{1+|B|^2+|D|^2+|P|^2}\ge1$. Finite energy means $\int_{\mathbb R^3}(w-1)\,dx<\infty$. The constitutive relations are

$$
E = \frac{D + B \times P}{w} = \frac{D - B \times (B \times D)}{w}, \qquad
H = \frac{B + P \times D}{w} = \frac{B - D \times (D \times B)}{w}.
\tag{1.4}
$$

### Scope of the results

We obtain a localized example with finite lifetime and a conditional criterion for nearby solutions. The criterion requires control during evolution that we have not derived from the initial $H^4_1$ distance. The linearized equations and the scalar model below describe different parts of this difficulty.

1. **Theorem 1.** The variables $U=(\tilde\tau,v,\tilde B,\tilde D)=(1,P,B,D)/w\in S^9$ satisfy a symmetric hyperbolic system with all characteristic speeds in $[-1,1]$. A compactly supported divergence-free localization of a plane collision has $T_{\max}\le t^*<\infty$, where $t^*$ is the plane blow-up time.
2. **Theorem 2.** For the smooth bounded plane data of Section 4, the mass coordinate has $X_m=1/w$ and $X_{tt}=Z^2X_{mm}$, $Z^2=1+B_1^2+D_1^2$. Loss of a positive lower bound on $X_m$ on a finite time interval corresponds to unbounded field energy density. Along sequences with $w\to\infty$ the limiting spatial optical form has rank at most one, and its mass-coordinate counterpart has rank at most two.
3. **Theorem 3.** The partial-Lagrangian equations for $(U,X,\rho,\beta_1,\delta_1)$ have no $1/X_m$ coefficients. The $U$ block has symmetric divergence-free principal matrices. For (3.10) at $\Phi=\pi/2$ with $\cos\Psi>0$, the pulled-back spatial form loses its $z$ direction. Equivalence to the Eulerian equations requires the constraints and $X_m>0$.
4. **Theorem 4.** For a fixed normal $\mathbf n$, the identity for $L_\pm W_\mp$ contains tangential derivatives only and gives $|L_\pm W_\mp|\le\sqrt2\,|\nabla_{\mathbf n^\perp}U|$. A crossing argument gives a conditional finite-lifetime criterion. The near-contact sign example in the original frame assumes $v_1^*=0$. Section 6 also describes a constant translation of the criterion.
5. **Theorem 5.** For the constrained linearization at a polarized plane wave with $k_y=0$ and $k_z=K\ne0$, Polarization I reduces to (7.2) and Polarization II gives $(\bar\partial_t^2-\bar\partial_m^2+K^2\cos^2\Phi)\,\delta\beta_1=0$. Part (3) treats the **model ODE** $u''+(k^2+K^2s^2)u=f$. In this model the homogeneous endpoint amplitude $|Ku(0)|/\sqrt{E(1)}$ is bounded by $C K^{1/4}$ and that order is attained for $k=0$ along the sequence in (7.5); this $K^{1/4}$ exponent is the classical Bessel / generalized Tricomi behavior for $\partial_s^2 - s^m\Delta$ at $m=2$ ([Ruan, Witt, and Yin, arXiv:1608.01826v1](https://arxiv.org/abs/1608.01826v1), eqs. (2.5) and (2.13) with $m=2$). The model also has a uniform energy comparison between $s=1$ and $s=-1$.

Theorem 5(3) alone does not decide a uniform-in-$K$ $H^4$ estimate for the PDE. **Section 7.1** (with full proof in [linearized_bound.md](linearized_bound.md)) gives an independent $K^{1/4}$ **lower bound** for the constrained linearized PDE using the exact $K^2\sin^2(2-t)$ coefficient, with explicit limits: it applies to one special plane background with first contact on an interval of mass labels ($|m|\le 1/2$ at $t^*=2$), uses an equal-order ordinary spatial $H^4$ norm on all 14 components including $\delta\beta_1$, is a lower bound only (no upper bound), and yields no conclusion for $\delta U$ alone, for the distinct isolated-contact bump profiles tested at finite frequencies in Section 8, or for the nonlinear stability question in the topology (1.3), which remains unresolved.

---

## 2. Relation to earlier work

- [Kiessling (2019), Sec. III.B.2](https://arxiv.org/abs/1907.11239v4) describes the localization of plane blow-up to finite energy and asks about an open neighborhood. PC-001618 specifies the constrained topology (1.3).
- Speck gives the [weighted Sobolev norms in Definition 9.1.1](https://arxiv.org/pdf/1008.5018v2#page=55), [local existence and continuation in Proposition 13.0.4](https://arxiv.org/pdf/1008.5018v2#page=67) and [small-data global stability in Theorem 1](https://arxiv.org/pdf/1008.5018v2#page=69). We use local existence and uniqueness for the smooth localized data.
- [Brenier (2004)](https://link.springer.com/article/10.1007/s00205-003-0291-4) develops the augmented system for $(w,P,B,D)$. In the preprint, [Proposition 2.1 and Theorem 2.2](https://www.cmls.polytechnique.fr/perso/brenier/pagesweb-cmls/augmented-borninfeld.pdf#page=6) give the momentum law and convex entropy. [Equations (15)–(23)](https://www.cmls.polytechnique.fr/perso/brenier/pagesweb-cmls/augmented-borninfeld.pdf#page=8) give the plane reduction and wave speeds.
- [Yan, Theorem 1.2](https://arxiv.org/abs/1807.04227v4) concerns a scalar Born–Infeld equation in one spatial dimension on a time interval ending strictly before the proposed blow-up time.
- [Wong, equation (6) and Proposition 7](https://arxiv.org/abs/1607.06846v1) discusses a co-moving gauge for timelike minimal surfaces and constraints in axial symmetry.
- [Moschidis and Rodnianski, Theorem 1.1](https://arxiv.org/abs/2504.01244v1) concerns local well-posedness for the timelike minimal surface equation. We use a scalar reduction only in a special symmetry class in Section 7.
- [Ruan, Witt, and Yin (2016), eqs. (2.5) and (2.13)](https://arxiv.org/abs/1608.01826v1) (*Pacific J. Math.* 296 (2018), 181–226) express the Fourier multipliers for the linear generalized Tricomi operator $\partial_t^2 - t^m\Delta$ via confluent hypergeometric functions and establish their symbol decay $(1+\varphi(t)|\xi|)^{-m/(2(m+2))}$. At $m=2$ ($\varphi(s)=s^2/2$, exponent $1/4$), the $k=0$ model ODE $u''+K^2s^2u=0$ in Theorem 5(3) is the single-frequency reduction, and its $K^{1/4}$ factor between $s=1$ and $s=0$ is this classical Bessel / generalized Tricomi behavior.

---

## 3. Theorem 1 — Symmetric system on $S^9$, speed bound and localized blow-up

### Statement

Let $(B, D)$ be a $C^1$ solution of (1.1), (1.4) (with $b = 1$) on $[0, T) \times \mathbb{R}^3$. Set $P = D \times B$, $w = \sqrt{1 + |B|^2 + |D|^2 + |P|^2}$, and

$$
U := (\tilde\tau, v, \tilde B, \tilde D)^T = \left(\frac{1}{w},\; \frac{P}{w},\; \frac{B}{w},\; \frac{D}{w}\right)^T \in \mathbb{R}^{10}.
\tag{3.1}
$$

The following properties hold.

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
3. **Speed bound.** For every $(B, D) \in \mathbb{R}^6$ and every unit vector $\hat\xi \in S^2$, defining $\sigma(\hat\xi) := \sqrt{\tilde\tau^2 + (\tilde B \cdot \hat\xi)^2 + (\tilde D \cdot \hat\xi)^2}$,

   $$
   |v \cdot \hat\xi| + \sigma(\hat\xi) \le 1,
   \tag{3.4}
   $$

   and every eigenvalue $\lambda$ of the principal symbol $A(\hat\xi) = (v \cdot \hat\xi) I_{10} + \sum_{j=1}^3 \hat\xi_j S_j(U)$ satisfies $|\lambda| \le 1$.
4. **Localization.** There exists a smooth, compactly supported, divergence-free pair $(B_0, D_0) \in C_c^\infty(\mathbb{R}^3; \mathbb{R}^6)$ (hence $(B_0, D_0) \in H^4_1(\mathbb{R}^3)$) that agrees on a ball $B_R(0)$ ($R > t^* + \sup_{t\in[0,t^*]}|X(t,m^*)| + 2$) with a smooth plane-symmetric colliding-wave solution blowing up at finite time $t^*$, and whose unique classical solution from Speck's Proposition 13.0.4 satisfies $T_{\max}(B_0, D_0) \le t^* < \infty$.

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

so $B \cdot H + D \cdot E - w = (|P|^2 - 1)/w$. For the stress term, write $w(H_i B_j + E_i D_j) = B_i B_j + D_i D_j + (P \times D)_i B_j + (B \times P)_i D_j$. In any positively oriented orthonormal frame $(e_1, e_2, e_3)$ with $P = |P| e_1$ (the case $P = 0$ is trivial), $B$ and $D$ lie in $\operatorname{span}(e_2, e_3)$, so writing $J$ for $+90^\circ$ rotation in $\operatorname{span}(e_2, e_3)$ yields $(P \times D)_i B_j + (B \times P)_i D_j = |P|\big((JD)_i B_j - (JB)_i D_j\big)$. On $\operatorname{span}(e_2, e_3)$ the off-diagonal entries vanish identically ($-D_3 B_3 + B_3 D_3 = 0$, $D_2 B_2 - B_2 D_2 = 0$), and both diagonal entries equal $D_2 B_3 - D_3 B_2 = |P|$. The $e_1$-components vanish. Hence $(P \times D)_i B_j + (B \times P)_i D_j = |P|^2 \delta_{ij} - P_i P_j$, giving

$$
\partial_t P_i + \partial_j\left(\frac{P_i P_j - B_i B_j - D_i D_j - \delta_{ij}}{w}\right) = 0.
\tag{3.6}
$$

To derive (3.3) we use the conservation laws as follows.

- From (3.5), $D_t w = -w(\nabla \cdot v)$, so $D_t \tilde\tau = -w^{-2} D_t w = \tilde\tau(\nabla \cdot v)$.
- Subtracting $v_i(\partial_t w + \partial_j(w v_j)) = 0$ from (3.6) gives $w D_t v_i = \partial_j(B_i \tilde B_j + D_i \tilde D_j + \tilde\tau \delta_{ij})$. Since $\nabla \cdot B = 0$, we have $\nabla \cdot \tilde B = B \cdot \nabla\tilde\tau = (\tilde B \cdot \nabla\tilde\tau)/\tilde\tau$, and $\tilde B_j \partial_j B_i = \tilde B_j \partial_j(\tilde B_i/\tilde\tau) = \frac{1}{\tilde\tau}(\tilde B \cdot \nabla)\tilde B_i - \frac{\tilde B_i}{\tilde\tau^2}(\tilde B \cdot \nabla\tilde\tau)$. The two $\nabla\tilde\tau$ terms cancel, leaving $\partial_j(B_i \tilde B_j) = w(\tilde B \cdot \nabla)\tilde B_i$, and identically $\partial_j(D_i \tilde D_j) = w(\tilde D \cdot \nabla)\tilde D_i$. Dividing by $w$ gives $D_t v = \tilde\tau \nabla\tilde\tau + (\tilde B \cdot \nabla)\tilde B + (\tilde D \cdot \nabla)\tilde D$.
- From (1.4), $E = \tilde D + B \times v$. Using $\nabla \cdot B = 0$, $\partial_t B = -\nabla \times \tilde D - \nabla \times (B \times v) = -\nabla \times \tilde D + (B \cdot \nabla) v - (v \cdot \nabla) B - B(\nabla \cdot v)$, so $D_t \tilde B = \tilde\tau D_t B + B D_t\tilde\tau = (\tilde B \cdot \nabla) v - \tilde\tau(\nabla \times \tilde D)$.
- Similarly $H = \tilde B + v \times D$, yielding $D_t \tilde D = (\tilde D \cdot \nabla) v + \tilde\tau(\nabla \times \tilde B)$.

Label the rows and columns of the ten-component system by $0,\ldots,9$, with $\tilde\tau$ at index $0$ and $v_i,\tilde B_i,\tilde D_i$ at $i,3+i,6+i$ for $i=1,2,3$. With this convention, and $i,j,l\in\{1,2,3\}$, the only possibly nonzero entries of $S_j(U)$ are

$$
\begin{aligned}
S_j[0, j] = S_j[j, 0] &= -\tilde\tau, \\
S_j[i, 3+i] = S_j[3+i, i] &= -\tilde B_j, \qquad
S_j[i, 6+i] = S_j[6+i, i] = -\tilde D_j, \\
S_j[3+i, 6+l] &= +\tilde\tau\,\epsilon_{ijl}, \qquad
S_j[6+i, 3+l] = -\tilde\tau\,\epsilon_{ijl}.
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
\begin{aligned}
|B_\perp|^2+|D_\perp|^2+|P_\perp|^2
 &= (1+D_1^2)|B_\perp|^2 + (1+B_1^2)|D_\perp|^2\\
 &\quad -2 B_1 D_1(B_\perp\cdot D_\perp)\\
 &= |u'|^2+|v'|^2,
\end{aligned}
$$

where $u' := \sqrt{1 + D_1^2}\big(B_\perp - \frac{B_1 D_1}{1 + D_1^2} D_\perp\big)$ and $v' := \sqrt{\frac{1 + B_1^2 + D_1^2}{1 + D_1^2}}\, D_\perp$. Since $D_\perp^T J D_\perp = 0$, we have $(u')^T J v' = \sqrt{1 + B_1^2 + D_1^2}\,(B_\perp^T J D_\perp) = \sqrt{1 + B_1^2 + D_1^2}\,P_1$. By AM–GM and Cauchy–Schwarz,

$$
|u'|^2 + |v'|^2 \ge 2|u'||v'| \ge 2|(u')^T J v'| = 2|P_1|\sqrt{1 + B_1^2 + D_1^2},
$$

proving (3.4).

Next, compute the characteristic polynomial of $M_1 := \sum_{j=1}^3 \hat\xi_j S_j(U) = S_1(U)$ (in the rotated frame $\hat\xi = e_1$). Directly from (3.7), $S_1(U)$ splits into a $4 \times 4$ block on $(\tilde\tau, v_1, \tilde B_1, \tilde D_1)$ and a $6 \times 6$ block on $(v_2,v_3,\tilde B_2,\tilde B_3,\tilde D_2,\tilde D_3)$.
- The $4 \times 4$ block is $-\begin{pmatrix} 0 & \tilde\tau & 0 & 0 \\ \tilde\tau & 0 & \tilde B_1 & \tilde D_1 \\ 0 & \tilde B_1 & 0 & 0 \\ 0 & \tilde D_1 & 0 & 0 \end{pmatrix}$, whose eigenvalues are $0, 0, \pm \sigma(e_1)$.
- The $6 \times 6$ block is $\begin{pmatrix} 0 & -\tilde B_1 I_2 & -\tilde D_1 I_2 \\ -\tilde B_1 I_2 & 0 & \tilde\tau J_2 \\ -\tilde D_1 I_2 & -\tilde\tau J_2 & 0 \end{pmatrix}$ where $J_2 = \begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix}$ (from (3.7) with $j=1$, $S_1[5,9] = \tilde\tau\epsilon_{213} = -\tilde\tau$, $S_1[6,8] = \tilde\tau\epsilon_{312} = +\tilde\tau$, and transpose in the lower-left block). Restricting to the two complex eigenspaces of $J_2$ with eigenvalues $\pm i$ yields two $3 \times 3$ Hermitian blocks with characteristic polynomial

  $$
  \det\begin{pmatrix}
  -\mu & -\tilde B_1 & -\tilde D_1 \\
  -\tilde B_1 & -\mu & \pm i\tilde\tau \\
  -\tilde D_1 & \mp i\tilde\tau & -\mu
  \end{pmatrix}
  =-\mu(\mu^2-\tilde\tau^2-\tilde B_1^2-\tilde D_1^2).
  $$

  Hence the $6 \times 6$ block has eigenvalues $0, \pm\sigma(e_1)$, each with multiplicity $2$.

Thus the eigenvalues of $A(\hat\xi)$ are $v\cdot\hat\xi$ with multiplicity four and $v\cdot\hat\xi\pm\sigma(\hat\xi)$ with multiplicity three each. The latter pair gives the optical form

$$
G^{\mu\nu}\xi_\mu\xi_\nu=-(\xi_0+v\cdot\xi)^2+\tilde\tau^2|\xi|^2+(\tilde B\cdot\xi)^2+(\tilde D\cdot\xi)^2.
$$

By (3.4) every eigenvalue lies in $[-1,1]$ on the physical states (3.2).

**(4) Explicit localized finite-energy blow-up datum.** For plane-symmetric fields depending only on $(t, x_1)$ with $B_1 = D_1 = 0$, introduce the mass coordinate $dm = w\,dx_1 - P_1\,dt$ (which is exact by (3.5)) and let $x_1 = X(t, m)$ be the inverse map, so $X_m = 1/w = \tilde\tau$ and $X_t = P_1/w = v_1$. In $(t, m)$ coordinates, $D_t = \bar\partial_t$, $\partial_1 = X_m^{-1}\bar\partial_m = w\bar\partial_m$, and (3.3) becomes

$$
\begin{aligned}
\bar\partial_t X_m &= \bar\partial_m X_t, & \bar\partial_t X_t &= \bar\partial_m X_m, \\
\bar\partial_t \tilde B_2 &= \bar\partial_m \tilde D_3, & \bar\partial_t \tilde D_3 &= \bar\partial_m \tilde B_2, \\
\bar\partial_t \tilde B_3 &= -\bar\partial_m \tilde D_2, & \bar\partial_t \tilde D_2 &= -\bar\partial_m \tilde B_3.
\end{aligned}
\tag{3.8}
$$

Here $\tilde\tau\partial_1=\bar\partial_m$, and $v_\perp=0$ since $B_1=D_1=0$. Solving (3.8) by Riemann invariants gives two smooth curves $\vec\gamma_\pm : \mathbb R\to S^2(1/2)$, $\vec\gamma_+=(f',u_+,v_+)$, $\vec\gamma_-=(g',u_-,v_-)$, with

$$
\begin{aligned}
X_m &= f'(m+t) + g'(m-t), & v_1 &= f'(m+t) - g'(m-t), \\
\tilde B_2 &= u_+(m+t) + u_-(m-t), & \tilde D_3 &= u_+(m+t) - u_-(m-t), \\
\tilde B_3 &= v_+(m+t) + v_-(m-t), & \tilde D_2 &= -v_+(m+t) + v_-(m-t).
\end{aligned}
\tag{3.9}
$$

The constraints $|U|^2 = 1$ and $\tilde\tau v_1 = \tilde D_2 \tilde B_3 - \tilde D_3 \tilde B_2$ become identically $(f')^2 + u_+^2 + v_+^2 = 1/4$ and $(g')^2 + u_-^2 + v_-^2 = 1/4$. Indeed,

$$
\begin{aligned}
|U|^2 &=2(|\vec\gamma_+|^2+|\vec\gamma_-|^2),\\
\tilde\tau v_1-(\tilde D_2\tilde B_3-\tilde D_3\tilde B_2)
 &=(f')^2-(g')^2+(u_+^2+v_+^2)-(u_-^2+v_-^2)\\
 &=|\vec\gamma_+|^2-|\vec\gamma_-|^2=0.
\end{aligned}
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

Choose smooth compactly supported bumps $\theta_\pm(s) = A_\pm \chi_0(s \mp s_0)$ with $\chi_0 \in C_c^\infty((-r_0, r_0))$, $0\le\chi_0\le1$, $\chi_0(0) = 1$, $\chi_0''(0) < 0$, $s_0 > r_0$ (so the bumps are initially disjoint at $t = 0$), $0 < A_\pm < \pi$, and $A_+ + A_- > \pi$. This gives the following evolution.
- At $t = 0$, $\max_m \Phi(0, m) = \frac12 \max(A_+, A_-) < \pi/2$ and $\max_m |\Psi(0, m)| < \pi/2$, so $X_m(0, m) \ge c_0 > 0$ everywhere and the initial fields $(B^{\text{pw}}_0, D^{\text{pw}}_0)(x_1)$ are $C_c^\infty(\mathbb{R})$ in $x_1$ (with $X(0, m) = \int_0^m X_m(0, \mu)\,d\mu$ a smooth diffeomorphism of $\mathbb{R}$).
- Let $t^* := \inf\{t > 0 : \max_m \Phi(t, m) = \pi/2\} \in (0, s_0 + r_0)$ (finite since $\Phi(s_0, 0) = \frac12(A_+ + A_-) > \pi/2$). For $t \in [0, t^*)$, $\cos\Phi(t, m) > 0$ and $|\Psi(t, m)| < \pi/2$ (since $0\le\theta_\pm < \pi$), so $X_m(t, m) > 0$ globally and the plane-symmetric solution is $C^\infty$ on $[0, t^*) \times \mathbb{R}^3$.
- At a maximizer $m^*$ where $\Phi(t^*, m^*) = \pi/2$, we have $\cos\Psi(t^*, m^*) > 0$ (since $|\theta_+(m^*+t^*) - \theta_-(m^*-t^*)| < \pi$ as $0 < \theta_\pm < \pi$ at the sum $\pi$), so $X_m(t^*, m^*) = 0$ and $w(t, X(t, m^*)) = (\cos\Phi(t, m^*)\cos\Psi(t, m^*))^{-1} \to \infty$ as $t \uparrow t^*$. (When $\Phi_t(t^*, m^*) = a > 0$, $w(t, X(t, m^*)) \sim (a\cos\Psi(t^*, m^*)(t^*-t))^{-1}$.)

To localize in $\mathbb R^3$ while preserving both divergences, use the fact that the plane-symmetric initial fields $B^{\text{pw}}_0(x_1) = (0, B_2(x_1), 0)$ and $D^{\text{pw}}_0(x_1) = (0, 0, D_3(x_1))$ admit the smooth vector potentials $A_B(x) = (0, 0, -\int_0^{x_1} B_2(\xi)\,d\xi)$ and $A_D(x) = (0, \int_0^{x_1} D_3(\xi)\,d\xi, 0)$ (satisfying $\nabla \times A_B = B^{\text{pw}}_0$, $\nabla \times A_D = D^{\text{pw}}_0$). Choose $R > t^* + \sup_{t \in [0, t^*]} |X(t, m^*)| + 2$ and $\chi_R \in C_c^\infty(\mathbb{R}^3)$ with $\chi_R \equiv 1$ on $B_R(0)$, and set

$$
B_0 := \nabla \times (\chi_R A_B), \qquad D_0 := \nabla \times (\chi_R A_D).
$$

Then $(B_0, D_0) \in C_c^\infty(\mathbb{R}^3; \mathbb{R}^6) \subset H^4_1(\mathbb{R}^3)$ satisfies $\nabla \cdot B_0 = \nabla \cdot D_0 = 0$ and agrees with $(B^{\text{pw}}_0, D^{\text{pw}}_0)$ on $B_R(0)$. Let $(B, D)$ be its unique classical solution on $[0, T_{\max}) \times \mathbb{R}^3$ (Speck, Prop. 13.0.4). By the finite speed of propagation $\le 1$ from (3.4), $(B, D) \equiv (B^{\text{pw}}, D^{\text{pw}})$ on the causal cone $\{0 \le t < \min(T_{\max}, t^*),\; |x| \le R - t\}$. By our choice of $R$, the curve $(t, X(t, m^*), 0, 0)$ stays strictly inside $\{|x| \le R - t\}$ for all $t \in [0, t^*)$. If $T_{\max}>t^*$, then the field would be continuous at $(t^*,X(t^*,m^*),0,0)$, whereas $|B_2(t,X(t,m^*),0,0)|=|\tan\Phi(t,m^*)|\to\infty$ as $t\uparrow t^*$. This proves $T_{\max}\le t^*<\infty$. Equality would require ruling out earlier breakdown outside the cone. $\square$

**Uniqueness in the cone.** For two $C^1$ solutions $U, U^{\text{pw}}$ of (3.3) satisfying (3.2), the difference $W := U - U^{\text{pw}}$ solves $\partial_t W + \sum_j B_j(U)\partial_j W = -\sum_j (B_j(U) - B_j(U^{\text{pw}}))\partial_j U^{\text{pw}}$ where $B_j(U) = v_j I_{10} + S_j(U)$ is symmetric and linear in $U$ with eigenvalues in $[-1, 1]$. On the shrinking ball $K_t = \{|x| \le R - t\}$, the boundary flux moved to the left-hand side (or entering $-\frac{d}{dt}\frac12\int_{K_t}|W|^2$) is $\frac12\int_{\partial K_t} W^T (I_{10} + \sum_j \hat x_j B_j(U)) W\,dS \ge 0$ by (3.4), so Grönwall yields $\|W(t)\|_{L^2(K_t)} = 0$ for all $t < \min(T_{\max}, t^*)$.

---

## 4. Theorem 2 — Plane-symmetric breakdown and optical degeneracy

### Statement

Let $(B, D)$ be any $C^1$ plane-symmetric solution of source-free MBI (1.1), (1.4) (with $b = 1$) depending only on $(t, x_1) \in [0, T) \times \mathbb{R}$, with initial data such that $w(0, \cdot) \in L^\infty(\mathbb{R})$ and $\sup_{x_1} |\partial_1^k (B, D)(0, x_1)| < \infty$ for all $k\ge0$. We have the following conclusions.
1. $B_1(t, x_1) \equiv b_1$ and $D_1(t, x_1) \equiv d_1$ are constants in $(t, x_1)$, and $Z := \sqrt{1 + b_1^2 + d_1^2} \ge 1$ is constant.
2. In the mass coordinate $dm = w\,dx_1 - P_1\,dt$, the Eulerian position $x_1 = X(t, m)$ satisfies the linear wave equation $X_{tt} = Z^2 X_{mm}$ with $X_m = 1/w$ and $X_t = P_1/w$.
3. On any finite time horizon $T$, the plane solution can be continued with uniformly bounded fields and derivatives through $T$ if the mass-coordinate continuation in (4.1) satisfies $\inf_{[0,T]\times\mathbb R}X_m>0$. On a classical interval $[0,T)$, $\inf_{[0,T)\times\mathbb R}X_m=0$ is equivalent to $\sup_{[0,T)\times\mathbb R} w=\infty$ and precludes such a bounded continuation. We use this bounded smooth class for the plane continuation statement. No condition at $T=\infty$ is asserted.
4. Along any sequence $(t_n, x_{1,n})$ with $w(t_n, x_{1,n}) \to \infty$, we have $\tilde\tau \to 0$ and $\tilde D \times \tilde B \to 0$, so every limit point of $U(t_n, x_{1,n})$ on $S^9$ satisfies $\tilde\tau = 0$ and $\tilde B \parallel \tilde D$ (allowing one to be zero). Consequently, the positive spatial form $Q := \tilde\tau^2 I_3 + \tilde B \tilde B^T + \tilde D \tilde D^T$ has rank at most one at each such limit. In the mass coordinates the corresponding form $\bar Q$ in (5.9) has rank at most two at each limit. Both forms are positive definite before degeneration.

### Proof

**(1)** From $\partial_t B_1 = -(\nabla \times E)_1 = 0$, $\partial_t D_1 = (\nabla \times H)_1 = 0$, and $\nabla \cdot B = \partial_1 B_1 = 0$, $\nabla \cdot D = \partial_1 D_1 = 0$, both $B_1 \equiv b_1$ and $D_1 \equiv d_1$ are constant, hence so is $Z = \sqrt{1 + b_1^2 + d_1^2}$.

**(2)** From (3.5) and (3.6) with $\partial_2 = \partial_3 = 0$, we have the one-dimensional Chaplygin equations (Brenier, equations (15)–(16))

$$
\partial_t w + \partial_1 P_1 = 0, \qquad \partial_t P_1 + \partial_1\left(\frac{P_1^2 - Z^2}{w}\right) = 0.
$$

By the first equation, $dm := w\,dx_1 - P_1\,dt$ is exact. Defining $X(t, m)$ by $x_1 = X(t, m)$ gives $X_m = 1/w$, $X_t = P_1/w$, $\bar\partial_t = \partial_t + (P_1/w)\partial_1$, and $\bar\partial_m = w^{-1}\partial_1$. Applying $\bar\partial_t$ to $X_t = P_1/w$ yields

$$
\begin{aligned}
X_{tt} &= \frac{1}{w}\left(\partial_t P_1 + \frac{P_1}{w}\partial_1 P_1
 -\frac{P_1}{w}\left(\partial_t w+\frac{P_1}{w}\partial_1 w\right)\right)\\
&= \frac{1}{w}\partial_1\left(\frac{Z^2}{w}\right)
= Z^2\bar\partial_m\left(\frac{1}{w}\right) = Z^2 X_{mm}.
\end{aligned}
\tag{4.1}
$$

The wave equation extends $X$ smoothly for all $(t,m)$, whether or not it continues to give a change of coordinates. Its Riemann invariants $X_m\pm Z^{-1}X_t$ are functions of $m\pm Zt$, respectively.

**(3)** The other six components of (3.3) satisfy a linear constant-coefficient system. Since $\tilde B_1=b_1\tilde\tau$, $\tilde D_1=d_1\tilde\tau$ and $\bar\partial_m=\tilde\tau\partial_1$, we get

$$
\begin{aligned}
\bar\partial_t v_\perp &= b_1 \bar\partial_m \tilde B_\perp + d_1 \bar\partial_m \tilde D_\perp, \\
\bar\partial_t \tilde B_\perp &= b_1 \bar\partial_m v_\perp - J_2 \bar\partial_m \tilde D_\perp, \\
\bar\partial_t \tilde D_\perp &= d_1 \bar\partial_m v_\perp + J_2 \bar\partial_m \tilde B_\perp,
\end{aligned}
\tag{4.2}
$$

where $J_2(a,b)=(-b,a)$. The coefficient matrix is symmetric and constant, so orthogonal diagonalization reduces the system to translations of the initial components. Since $w(0,\cdot)$ and the initial field derivatives are bounded, the initial $m$ derivatives are bounded as well. All derivatives of $U$ in $(t,m)$ stay bounded on each finite slab.

If $\inf_{[0,T]\times\mathbb R}X_m>0$, that holds for slightly longer by boundedness of $X_{mt}$. Each map $m\mapsto X(t,m)$ is then a global smooth diffeomorphism. Its inverse has bounded derivatives of positive order, by $\partial_1=X_m^{-1}\bar\partial_m$ and the analogous time derivative. The plane equations (4.1)–(4.2) give (3.3) in these coordinates with $\tilde\tau=X_m$ and $v_1=X_t$. The divergence constraints follow from the constant longitudinal fields. To see that the algebraic constraints persist, use the exact residual equations (H) in [the proof of Section 7.1](linearized_bound.md). For this smooth $U$ they form a homogeneous symmetrizable system in the residuals with bounded coefficients and a positive symmetrizer on the slab. Local uniqueness from zero initial data follows on shrinking intervals at any speed larger than the bounded symbol speeds there. Thus the fields reconstructed by division by $\tilde\tau$ give a smooth bounded continuation of the plane solution.

If instead $\inf_{[0,T)\times\mathbb R} X_m=0$ with $X_m>0$ before finite $T$, then $\sup_{[0,T)\times\mathbb R}w=\infty$ by $w=1/X_m$. A bounded extension is impossible. A zero reached at a finite mass label precludes even a continuous extension there since $X(t,m)$ stays finite at that label. The boundedness qualification matters for sequences of labels tending to infinity.

**(4)** Along any sequence with $w\to\infty$, pass to a convergent subsequence of $U$ on $S^9$. Then $\tilde\tau\to0$ and $|\tilde D\times\tilde B|=\tilde\tau |v|\to0$. The limits of $\tilde B$ and $\tilde D$ are collinear, so $Q$ has limiting rank at most one. In the mass coordinate, $X_y=X_z=0$, $\rho=1$, $\beta_1=b_1$, $\delta_1=d_1$. By (5.9), on covectors $(0,\eta)$ with $\eta\in\mathbb R^2$ the positive spatial form of the pullback is

$$
\tilde\tau^2|\eta|^2+(\tilde B_\perp\cdot\eta)^2+(\tilde D_\perp\cdot\eta)^2 .
$$

At the limit there is a nonzero $\eta$ orthogonal to both limiting transverse fields. Hence the positive semidefinite limiting form has a nontrivial kernel and rank at most two. This reasoning applies also to a partial-Lagrangian pullback whenever the whole positive spatial form has a finite limit, since its restriction above is unchanged. $\square$

---

## 5. Theorem 3 — Partial-Lagrangian equations without division by $X_m$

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

The following equations for $(U,X,\rho,\beta_1,\delta_1)$ contain no division by $X_m$.
1. **Algebraic and divergence constraints**

   $$
   X_m = \rho \tilde\tau, \qquad \tilde B_1 = \tilde\tau \beta_1 + \tilde B_\perp \cdot \bar\partial_\perp X, \qquad \tilde D_1 = \tilde\tau \delta_1 + \tilde D_\perp \cdot \bar\partial_\perp X,
   \tag{5.4}
   $$

   and $\bar\partial_\alpha \beta_\alpha = \bar\partial_\alpha \delta_\alpha = 0$ (sum over $\alpha \in \{m, y, z\}$).
2. **Symmetric $10 \times 10$ block with divergence-free coefficients**

   $$
   \rho D_t U + \sum_{\alpha \in \{m,y,z\}} \mathcal{A}^\alpha \bar\partial_\alpha U = 0,
   \tag{5.5}
   $$

   where $\mathcal{A}^\alpha = (\mathcal{A}^\alpha)^T$ has the following entries in the convention of (3.7), with all others zero,

   $$
   \begin{aligned}
   \mathcal{A}^\alpha[0, j] = \mathcal{A}^\alpha[j, 0] &= -C_{\alpha j}, \\
   \mathcal{A}^\alpha[i, 3+i] = \mathcal{A}^\alpha[3+i, i] &= -\beta_\alpha, \qquad
   \mathcal{A}^\alpha[i, 6+i] = \mathcal{A}^\alpha[6+i, i] = -\delta_\alpha, \\
   \mathcal{A}^\alpha[3+i, 6+l] &= +\sum_j C_{\alpha j} \epsilon_{ijl}, \qquad
   \mathcal{A}^\alpha[6+i, 3+l] = -\sum_j C_{\alpha j} \epsilon_{ijl},
   \end{aligned}
   \tag{5.6}
   $$

   and satisfies the exact divergence-free identity $\sum_\alpha \bar\partial_\alpha \mathcal{A}^\alpha = 0$.
3. **Transport equations**

   $$
   \begin{aligned}
   \bar\partial_t \rho + \bar\partial_\perp \cdot (\rho v_\perp) &= 0, \\
   \bar\partial_t \beta_1 + \bar\partial_\perp \cdot (v_\perp \beta_1) &= \bar\partial_z(\tilde D_2 + \tilde D_1 X_y) - \bar\partial_y(\tilde D_3 + \tilde D_1 X_z), \\
   \bar\partial_t \delta_1 + \bar\partial_\perp \cdot (v_\perp \delta_1) &= \bar\partial_y(\tilde B_3 + \tilde B_1 X_z) - \bar\partial_z(\tilde B_2 + \tilde B_1 X_y).
   \end{aligned}
   \tag{5.7}
   $$

4. **Divergence-form equation for $X$**

   $$
   \rho D_t^2 X - \bar\partial_\alpha\big(M_{\alpha\beta} \bar\partial_\beta X\big) = 0, \qquad
   M := \frac{1}{\rho}\big(e_1 e_1^T + \beta \beta^T + \delta \delta^T\big) \succeq 0,
   \tag{5.8}
   $$

   where $e_1 = (1, 0, 0)^T$.
5. **Pulled-back optical metric.** For $\bar\xi = (\bar\xi_0, \bar\xi_m, \bar\xi_y, \bar\xi_z)$ corresponding to $\xi_0 = \bar\xi_0 - (X_t/X_m)\bar\xi_m$, $\xi_1 = \bar\xi_m/X_m$, $\xi_\perp = \bar\xi_\perp - (\bar\partial_\perp X/X_m)\bar\xi_m$,

   $$
   G^{\mu\nu}\xi_\mu\xi_\nu = -(\bar\xi_0 + v_\perp \cdot \bar\xi_\perp)^2 + \frac{1}{\rho^2}\Big(|C^T \bar\xi_{\text{sp}}|^2 + (\beta \cdot \bar\xi_{\text{sp}})^2 + (\delta \cdot \bar\xi_{\text{sp}})^2\Big),
   \tag{5.9}
   $$

   where $\bar\xi_{\text{sp}} = (\bar\xi_m, \bar\xi_y, \bar\xi_z)^T$. Along the linearly polarized background (3.10) ($\rho = 1$, $v_\perp = X_y = X_z = \beta_1 = \delta_1 = 0$), (5.9) evaluates to

   $$
   \bar G(\bar\xi) = -\bar\xi_0^2 + \bar\xi_m^2 + \cos^2\Psi(t, m)\,\bar\xi_y^2 + \cos^2\Phi(t, m)\,\bar\xi_z^2.
   \tag{5.10}
   $$

6. **Converse.** Any $C^1$ solution $(U, X, \rho, \beta_1, \delta_1)$ of (5.1), (5.5), (5.7) with $X_m > 0, \rho > 0$ that satisfies (3.2) (algebraic part), (5.4), and $\bar\partial_\alpha \beta_\alpha = \bar\partial_\alpha \delta_\alpha = 0$ defines via $B = \tilde B/\tilde\tau, D = \tilde D/\tilde\tau$ a $C^1$ solution of source-free MBI (1.1), (1.4) in Eulerian coordinates on each region where the coordinate map is one-to-one.

### Proof

By the chain rule, $\partial_1 = X_m^{-1}\bar\partial_m$, $\partial_y = \bar\partial_y - (X_y/X_m)\bar\partial_m$, $\partial_z = \bar\partial_z - (X_z/X_m)\bar\partial_m$, and $\partial_t = \bar\partial_t - (X_t/X_m)\bar\partial_m$. Therefore, using (5.1),

$$
D_t = \bar\partial_t + v_\perp \cdot \bar\partial_\perp + \frac{v_1 - X_t - v_\perp \cdot \bar\partial_\perp X}{X_m}\bar\partial_m = \bar\partial_t + v_\perp \cdot \bar\partial_\perp.
$$

**(1)** $X_m = \rho/w = \rho\tilde\tau$. Multiplying $\beta_1 = B_1 - B_2 X_y - B_3 X_z$ by $\tilde\tau = 1/w$ yields $\tilde B_1 = \tilde\tau\beta_1 + \tilde B_\perp \cdot \bar\partial_\perp X$, and similarly for $\tilde D_1$. Moreover,

$$
\begin{aligned}
X_m (\nabla_x\cdot B)
 &= \bar\partial_m B_1+\sum_{j=y,z}(X_m\bar\partial_j B_j-X_j\bar\partial_m B_j) \\
 &= \bar\partial_m\Big(B_1-\sum_{j=y,z}X_jB_j\Big)+\sum_{j=y,z}\bar\partial_j(X_m B_j)
 = \bar\partial_\alpha\beta_\alpha ,
\end{aligned}
$$

where $B_y=B_2$, $B_z=B_3$ and the mixed derivatives $X_{mj}$ cancel. Identically $X_m(\nabla_x \cdot D) = \bar\partial_\alpha \delta_\alpha$.

**(2)** Substituting $\partial_j$ into $\rho(D_t U + \sum_j S_j(U)\partial_j U) = 0$ gives (5.5) with

$$
\mathcal{A}^m = \frac{\rho}{X_m}(S_1 - X_y S_2 - X_z S_3), \qquad \mathcal{A}^y = \rho S_2, \qquad \mathcal{A}^z = \rho S_3.
$$

Using $\rho/X_m = w = 1/\tilde\tau$, we have $(\rho/X_m)\tilde\tau = 1$, $(\rho/X_m)(\tilde B_1 - X_y\tilde B_2 - X_z\tilde B_3) = B_1 - X_y B_2 - X_z B_3 = \beta_1$, and similarly for $\delta_1$. Plugging (3.7) into $\mathcal{A}^m, \mathcal{A}^y, \mathcal{A}^z$ produces (5.6) directly (all $1/X_m$ factors cancel identically). Each entry is a constant linear combination of $C_{\alpha j},\beta_\alpha,\delta_\alpha$. Each column of $C$ has zero divergence by equality of mixed derivatives, and the other two divergences vanish by part (1). Hence $\sum_\alpha\bar\partial_\alpha\mathcal A^\alpha=0$.

**(3)** For $\rho = w X_m$, using (3.5) and (5.1),

$$
\begin{aligned}
\bar\partial_t\rho+\bar\partial_\perp\cdot(\rho v_\perp)
 &= X_mD_tw+w(D_tX_m+X_m\bar\partial_\perp\cdot v_\perp)\\
 &=-wX_m\nabla_x\cdot v+w\big(\bar\partial_m v_1-\bar\partial_\perp X\cdot\bar\partial_m v_\perp
 +X_m\bar\partial_\perp\cdot v_\perp\big)=0,
\end{aligned}
$$

since $X_m \nabla_x\cdot v = \bar\partial_m v_1 - \bar\partial_\perp X\cdot\bar\partial_m v_\perp + X_m\bar\partial_\perp\cdot v_\perp$. For $\beta_1$, pull back the closed Faraday 2-form $F = -E_i\,dt \wedge dx^i + B_1\,dy \wedge dz + B_2\,dz \wedge dx^1 + B_3\,dx^1 \wedge dy$ (whose closure $dF = 0$ is equivalent to $\partial_t B + \nabla\times E = 0$, $\nabla\cdot B = 0$) along $\iota(t,m,y,z)=(t,X(t,m,y,z),y,z)$.
- The $dy \wedge dz$ coefficient of $\iota^* F$ is $B_1 - B_2 X_y - B_3 X_z = \beta_1$.
- The $dt \wedge dy$ coefficient is $-(E_2 + E_1 X_y - B_3 X_t)$. Substituting $E = \tilde D + B \times v$ and $X_t = v_1 - v_2 X_y - v_3 X_z$ gives

  $$
  \begin{aligned}
  E_2 + E_1 X_y - B_3 X_t
  &= \tilde D_2 + \tilde D_1 X_y + B_3 v_1 - B_1 v_3\\
  &\quad + (B_2 v_3 - B_3 v_2)X_y-B_3(v_1-v_2 X_y-v_3 X_z)\\
  &= \tilde D_2 + \tilde D_1 X_y - v_3 \beta_1 .
  \end{aligned}
  $$

- Similarly, the $dt \wedge dz$ coefficient is $-(E_3 + E_1 X_z + B_2 X_t)$, with $E_3 + E_1 X_z + B_2 X_t = \tilde D_3 + \tilde D_1 X_z + v_2 \beta_1$.

The $dt \wedge dy \wedge dz$ component of $d(\iota^* F) = 0$ is $\bar\partial_t \beta_1 + \bar\partial_y(E_3 + E_1 X_z + B_2 X_t) - \bar\partial_z(E_2 + E_1 X_y - B_3 X_t) = 0$, which rearranges immediately to the $\beta_1$ equation in (5.7). Replacing $F$ by the dual 2-form $G = +H_i\,dt \wedge dx^i + D_1\,dy \wedge dz + D_2\,dz \wedge dx^1 + D_3\,dx^1 \wedge dy$ ($dG = 0 \iff \partial_t D - \nabla\times H = 0$, $\nabla\cdot D = 0$, with $H = \tilde B - D \times v$, i.e. replacing $(B, \tilde D, v) \mapsto (D, -\tilde B, v)$) yields the $\delta_1$ equation in (5.7).

**(4)** The $v_1$ equation in (5.5) and the divergence identity give

$$
\rho D_t^2 X=\bar\partial_\alpha\big(C_{\alpha 1}\tilde\tau+\beta_\alpha\tilde B_1+\delta_\alpha\tilde D_1\big).
$$

Here $C_{\alpha 1}=\delta_{\alpha m}$, $\tilde\tau=X_m/\rho$ and

$$
\beta\cdot\bar\partial X=\beta_1 X_m+\rho\tilde B_\perp\cdot\bar\partial_\perp X
 =\rho\tilde B_1,\qquad
\delta\cdot\bar\partial X=\rho\tilde D_1
$$

by (5.4). Substitution gives (5.8).

**(5)** Since $D_t X = v_1$, $\xi_0 + v \cdot \xi = \bar\xi_0 + v_\perp \cdot \bar\xi_\perp$. Moreover, using $X_m = \rho\tilde\tau$ and (5.4), we have $\tilde\tau \xi = (\tilde\tau/X_m)(\bar\xi_m,\; X_m\bar\xi_y - X_y\bar\xi_m,\; X_m\bar\xi_z - X_z\bar\xi_m)^T = \rho^{-1} C^T \bar\xi_{\text{sp}}$, $\tilde B \cdot \xi = (\tilde B_1 - \tilde B_\perp\cdot\bar\partial_\perp X)(\bar\xi_m/X_m) + \tilde B_\perp\cdot\bar\xi_\perp = (\tilde\tau\beta_1/X_m)\bar\xi_m + \tilde B_\perp\cdot\bar\xi_\perp = \rho^{-1}(\beta \cdot \bar\xi_{\text{sp}})$, and similarly $\tilde D \cdot \xi = \rho^{-1}(\delta \cdot \bar\xi_{\text{sp}})$, giving (5.9). On (3.10), $\rho = 1$, $C = \operatorname{diag}(1, \tilde\tau, \tilde\tau)$, $\beta = (0, \tilde B_2, 0)$, $\delta = (0, 0, \tilde D_3)$, so (5.9) gives $-\bar\xi_0^2 + \bar\xi_m^2 + (\tilde\tau^2 + \tilde B_2^2)\bar\xi_y^2 + (\tilde\tau^2 + \tilde D_3^2)\bar\xi_z^2 = -\bar\xi_0^2 + \bar\xi_m^2 + \cos^2\Psi\,\bar\xi_y^2 + \cos^2\Phi\,\bar\xi_z^2$, with $\cos^2\Psi(t^*,m^*)>0$ for the pulses of Section 3.

**(6)** Since $X_m > 0, \rho > 0$ and (5.4) holds, inverting the chain rule converts (5.5) directly back to (3.3), and (5.4) + $\bar\partial_\alpha\beta_\alpha = \bar\partial_\alpha\delta_\alpha = 0$ gives $\nabla_x \cdot B = \nabla_x \cdot D = 0$. With $X$ only $C^1$, the divergence identity in part (1) follows first in distributions by smoothing $X$ in the product-rule calculation and passing to the limit in $C^1$ locally. The Eulerian divergences are continuous, so the identity holds pointwise. Setting $w = 1/\tilde\tau$, $B = w \tilde B$, $D = w \tilde D$, and using (3.2) (which gives $P = w v$, $w^2 = 1 + |B|^2 + |D|^2 + |P|^2$, $E = \tilde D + B\times v$, $H = \tilde B + v\times D$), the $\tilde B$ and $\tilde D$ equations of (3.3) together with $D_t w = -w(\nabla\cdot v)$ give $\partial_t B = -\nabla\times E$ and $\partial_t D = \nabla\times H$ identically. $\square$

---

## 6. Theorem 4 — Characteristic crossing and conditional blow-up

### Statement

Let $U = (\tilde\tau, v, \tilde B, \tilde D)^T$ be a $C^1$ solution of (3.3) satisfying (3.2) on an open subset of $[0, T) \times \mathbb{R}^3$. Fix any unit vector $\mathbf{n} \in S^2$, and rotate coordinates so $\mathbf{n} = e_1$ (writing $\perp = (2, 3)$). Define

$$
\sigma := \sqrt{\tilde\tau^2 + \tilde B_1^2 + \tilde D_1^2} \in (0, 1], \qquad W_\pm := v_1 \pm \sigma, \qquad L_\pm := \partial_t + v_\perp \cdot \nabla_\perp + W_\pm \partial_1.
\tag{6.1}
$$

1. **Crossing identity.** $L_\pm W_\mp$ contains no $\partial_1$ derivatives. Each division by $\sigma$ occurs in a bounded ratio.

   $$
   \begin{aligned}
   L_\pm W_\mp &= \tilde B_\perp \cdot \nabla_\perp \tilde B_1 + \tilde D_\perp \cdot \nabla_\perp \tilde D_1
   \mp \frac{\tilde B_1}{\sigma}(\tilde B_\perp \cdot \nabla_\perp v_1)
   \mp \frac{\tilde D_1}{\sigma}(\tilde D_\perp \cdot \nabla_\perp v_1) \\
   &\quad \mp \frac{\tilde\tau}{\sigma}\Big[\tilde\tau(\nabla_\perp \cdot v_\perp) + \tilde D_1(\partial_2 \tilde B_3 - \partial_3 \tilde B_2) - \tilde B_1(\partial_2 \tilde D_3 - \partial_3 \tilde D_2)\Big].
   \end{aligned}
   \tag{6.2}
   $$

   With $|\nabla_\perp U|^2=\sum_{\alpha=2,3}|\partial_\alpha U|^2$, this yields

   $$
   |L_\pm W_\mp| \le \sqrt{2}\,|\nabla_\perp U|.
   \tag{6.3}
   $$

   The constant is sharp for the dual norm of the right-hand side of (6.2) over physical states $U$ and **unconstrained** arrays $\nabla_\perp U\in\mathbb R^{2\times10}$.
2. **Conditional finite-time criterion.** Suppose at some $t_0 \ge 0$ there exist $x_{L,0} < x_{R,0}$, $R_0 > 0$, $a_0 > 0$, $\Delta > 0$ such that on the slab $S_0 = \{t_0\} \times [x_{L,0} - \Delta, x_{R,0} + \Delta] \times \overline{B_{R_0}(0)} \subset \mathbb{R}^4$ we have for every $x_\perp$ in the disk

   $$
   \begin{aligned}
   W_-(t_0,x_1,x_\perp)&\ge +a_0 &&(x_1\in[x_{L,0}-\Delta,x_{L,0}]),\\
   W_+(t_0,x_1,x_\perp)&\le -a_0 &&(x_1\in[x_{R,0},x_{R,0}+\Delta]).
   \end{aligned}
   $$

   Set $T_c := (x_{R,0} - x_{L,0})/a_0$ and $\bar x := \frac12(x_{L,0} + x_{R,0})$. Let $\chi \in C^\infty([0, \infty))$ satisfy $0 \le \chi \le 1$, $\chi(r) = 0$ for $r \le 1/2$, $\chi(r) = 1$ for $r \ge 7/8$, and define $\psi(x_\perp) := \Delta\,\chi(|x_\perp|/R_0)$. Assume $V_{\max}, \delta_v, \delta_v', M_x > 0$ satisfy $\Delta > V_{\max} T_c$, $\delta_v < \delta_v'$, $\delta_v' T_c \le R_0/16$, and $M_x > \frac12(x_{R,0} - x_{L,0}) + \Delta + V_{\max} T_c$. Set $D(t) := \overline{B_{R_0 - \delta_v'(t - t_0)}(0)} \subset \mathbb{R}^2$ and

   $$
   \mathcal{C} := \big\{(t, x_1, x_\perp) : t \in [t_0, t_0 + T_c],\; x_\perp \in D(t),\; |x_1 - \bar x| \le M_x\big\}.
   $$

   A $C^1$ solution of (3.2)–(3.3) on $[t_0,t_0+T_c]\times\mathbb R^3$ cannot simultaneously satisfy the following conditions on $\mathcal C$.
   - (i) $\max(|W_+|, |W_-|) \le V_{\max}$ and $|v_\perp| \le \delta_v$.
   - (ii) $|\nabla_\perp U| \le \dfrac{a_0}{4\sqrt{2}\,T_c}$.
   - (iii) the surfaces $\Sigma_\pm(t) = \{x_1 = \phi_\pm(t, x_\perp)\}$ generated by integral curves of $L_\pm$ from $\phi_+(t_0, x_\perp) = x_{L,0} - \psi(x_\perp)$ and $\phi_-(t_0, x_\perp) = x_{R,0} + \psi(x_\perp)$ remain $C^1$ graphs over $D(t)$ with $\delta_v |\nabla_\perp \phi_\pm| \le \dfrac{a_0}{8}$.

Here the characteristics generating the graphs are those of the transport operators for the **fixed** direction in (6.1). Their graph equations are $\partial_t\phi_\pm+v_\perp\cdot\nabla_\perp\phi_\pm=W_\pm$ with the coefficients evaluated on the respective graphs. The criterion uses no eikonal equation for a varying normal.

### Proof

**(1)** The four equations needed from (3.3) are

$$
\begin{aligned}
D_t v_1 &= (\tilde\tau\partial_1\tilde\tau + \tilde B_1\partial_1\tilde B_1 + \tilde D_1\partial_1\tilde D_1) + \tilde B_\perp\cdot\nabla_\perp\tilde B_1 + \tilde D_\perp\cdot\nabla_\perp\tilde D_1, \\
D_t \tilde\tau &= \tilde\tau \partial_1 v_1 + \tilde\tau(\nabla_\perp \cdot v_\perp), \\
D_t \tilde B_1 &= \tilde B_1 \partial_1 v_1 + \tilde B_\perp \cdot \nabla_\perp v_1 - \tilde\tau(\partial_2 \tilde D_3 - \partial_3 \tilde D_2), \\
D_t \tilde D_1 &= \tilde D_1 \partial_1 v_1 + \tilde D_\perp \cdot \nabla_\perp v_1 + \tilde\tau(\partial_2 \tilde B_3 - \partial_3 \tilde B_2).
\end{aligned}
$$

Since $\tilde\tau\partial_1\tilde\tau + \tilde B_1\partial_1\tilde B_1 + \tilde D_1\partial_1\tilde D_1 = \sigma\partial_1\sigma$ and $D_t\sigma = (\tilde\tau D_t\tilde\tau + \tilde B_1 D_t\tilde B_1 + \tilde D_1 D_t\tilde D_1)/\sigma$, we get $D_t v_1 \mp D_t\sigma = \mp \sigma\partial_1(v_1 \mp \sigma) + R_\pm$, where $R_\pm$ is the right-hand side of (6.2). Moving $\mp\sigma\partial_1 W_\mp$ to the left yields $L_\pm W_\mp = R_\pm$.

For (6.3), write $R_\pm = T_1 + T_2 + T_3$. Using $\tilde\tau^2 + \tilde B_1^2 + \tilde D_1^2 = \sigma^2$ and $|U|^2=1$ gives the following bounds for the three groups of terms.
- $|T_1| \le \sqrt{|\tilde B_\perp|^2 + |\tilde D_\perp|^2}\,|\nabla_\perp(\tilde B_1, \tilde D_1)|$.
- $|T_2| = \sigma^{-1}|(\tilde B_1\tilde B_\perp + \tilde D_1\tilde D_\perp)\cdot\nabla_\perp v_1| \le \sqrt{\frac{\tilde B_1^2 + \tilde D_1^2}{\sigma^2}}\,\sqrt{|\tilde B_\perp|^2 + |\tilde D_\perp|^2}\,|\nabla_\perp v_1| \le \sqrt{|\tilde B_\perp|^2 + |\tilde D_\perp|^2}\,|\nabla_\perp v_1|$.
- $|T_3| \le \frac{|\tilde\tau|}{\sigma}\sqrt{\tilde\tau^2 + \tilde D_1^2 + \tilde B_1^2}\,\sqrt{(\partial_2 v_2 + \partial_3 v_3)^2 + (\partial_2\tilde B_3 - \partial_3\tilde B_2)^2 + (\partial_2\tilde D_3 - \partial_3\tilde D_2)^2} \le \sqrt{2}\,|\tilde\tau|\,|\nabla_\perp(v_\perp, \tilde B_\perp, \tilde D_\perp)|$, using $(a \pm b)^2 \le 2(a^2 + b^2)$.

Because $(\tilde B_1, \tilde D_1)$, $v_1$, and $(v_\perp, \tilde B_\perp, \tilde D_\perp)$ are pairwise disjoint blocks of components of $U$, Cauchy–Schwarz yields

$$
|R_\pm| \le \sqrt{2(|\tilde B_\perp|^2 + |\tilde D_\perp|^2) + 2\tilde\tau^2}\,|\nabla_\perp U| \le \sqrt{2}\,|\nabla_\perp U|.
$$

For sharpness in the stated dual norm, take the vacuum state $\tilde\tau=1$, $v=\tilde B=\tilde D=0$. Then $R_\pm=\mp(\partial_2 v_2+\partial_3 v_3)$ has dual norm $\sqrt 2$ on unrestricted arrays. We make no sharpness claim for gradients satisfying the differentiated constraints.

**(2)** Assume for contradiction that such a $C^1$ solution exists on $[t_0, t_0 + T_c] \times \mathbb{R}^3$ satisfying (i)–(iii). First establish containment in $\mathcal C$ by defining

$$
T_* := \sup\big\{\tau \in [t_0, t_0 + T_c] : (s, \phi_\pm(s, x_\perp), x_\perp) \in \mathcal{C}\text{ for all }s \in [t_0, \tau],\; x_\perp \in D(s)\big\}.
$$

At $t_0$ we have $|\phi_\pm-\bar x|\le (x_{R,0}-x_{L,0})/2+\Delta<M_x$ uniformly. By continuity and compactness $T_*>t_0$ and the graphs stay in $\mathcal C$ up to and including $T_*$. From any point on a graph at $t\le T_*$ follow its generating curve backwards. For as long as its projection lies in $D(s)$, containment and (i) give

$$
|x_\perp(s)|\le|x_\perp(t)|+\delta_v(t-s)
\le R_0-\delta_v'(s-t_0)-(\delta_v'-\delta_v)(t-s).
$$

For a point starting on the disk boundary at time $t$, the derivative of $|x_\perp|-(R_0-\delta_v'(t-t_0))$ along the forward field is at least $\delta_v'-\delta_v>0$. Thus the backward trajectory immediately enters the disk. The displayed strict margin for $s<t$ and graph regularity allow continuation down to $t_0$. Integrating the longitudinal speed from that initial point gives

$$
|\phi_\pm(t,x_\perp)-\bar x|\le (x_{R,0}-x_{L,0})/2+\Delta+V_{\max}T_c<M_x .
$$

If $T_*<t_0+T_c$, the uniform margin would extend containment for a further time by continuity. Hence $T_*=t_0+T_c$.

Integrating (6.3) with hypothesis (ii) along these curves from $t_0$ to $t$ gives, for every $t \in [t_0, t_0 + T_c]$ and $x_\perp \in D(t)$,

$$
\begin{aligned}
W_-(t,\phi_+(t,x_\perp),x_\perp)
 &\ge a_0-\sqrt{2}\,T_c\frac{a_0}{4\sqrt{2}\,T_c}=\frac34 a_0,\\
W_+(t,\phi_-(t,x_\perp),x_\perp)
 &\le -a_0+\sqrt{2}\,T_c\frac{a_0}{4\sqrt{2}\,T_c}=-\frac34 a_0 .
\end{aligned}
\tag{6.4}
$$

If the two graphs met, (6.4) would give $W_+-W_-\le-3a_0/2$ at the meeting point, contradicting $W_+-W_-=2\sigma>0$. As they are initially ordered and the disks shrink, their gap $g(t,x_\perp):=\phi_-(t,x_\perp)-\phi_+(t,x_\perp)$ stays positive. Put

$$
d_0=x_{R,0}-x_{L,0},\qquad f(t)=d_0-a_0(t-t_0),\qquad
h(t,x_\perp)=g(t,x_\perp)-f(t).
$$

At $t_0$, $h=2\psi\ge0$, with equality at the center. At $t_0+T_c$, $h=g>0$.

If $x_\perp\in\partial D(t)$, the backward generating curves for both graphs start at transverse radii at least

$$
R_0-(\delta_v+\delta_v')(t-t_0)\ \ge\ R_0-2\delta_v' T_c\ \ge\ 7R_0/8 .
$$

At those initial points $\psi=\Delta$. Thus on the lateral boundary

$$
g(t,x_\perp)\ge d_0+2\Delta-2V_{\max}T_c>d_0\ge f(t).
$$

By compactness $h$ attains a nonpositive minimum at some $(t_2,x_\perp^*)$ with $t_2<t_0+T_c$ and $x_\perp^*\in\operatorname{int}D(t_2)$. The spatial gradients of the two graph heights there coincide, say with value $p$. Since $x_\perp^*$ remains in $D(t)$ for a short time to the right of $t_2$, the right derivative of $h$ at fixed $x_\perp^*$ is nonnegative, even if $t_2=t_0$. Hence $\partial_t g(t_2,x_\perp^*)\ge-a_0$.

On each graph $\partial_t\phi_\pm+v_\perp\cdot\nabla_\perp\phi_\pm=W_\pm$. Using $W_-<W_+$, (6.4), (i) and (iii) at the two graph points over $(t_2,x_\perp^*)$ gives

$$
\begin{aligned}
\partial_t g
 &= \big(W_- - v_\perp\cdot p\big)\big|_{\Sigma_-}
    -\big(W_+ - v_\perp\cdot p\big)\big|_{\Sigma_+}\\
 &\le \left(-\frac34+\frac18\right)a_0-\left(\frac34-\frac18\right)a_0
  =-\frac54 a_0<-a_0.
\end{aligned}
$$

This contradiction proves the criterion. $\square$

### Colliding waves and the choice of frame

Use (3.10) with $\mathbf n=e_1$, $B_1=D_1=0$ on the regular side $X_m>0$. The computations here require only $C^2$ angles near contact. Since $\sigma=\tilde\tau=X_m$, the exact speeds at $x_1=X(t,m)$ are

$$
W_+=\cos\theta_+(m+t),\qquad W_-=-\cos\theta_-(m-t).
\tag{6.5}
$$

Suppose $\Phi(t^*,m^*)=\pi/2$, $\Phi_t^*=a>0$, $\Phi_m^*=0$, and $|\Psi^*|<\pi/2$, where a star denotes evaluation at this point. Both speeds tend to $c_*=v_1^*=-\sin\Psi^*$. Thus for pairs of points tending to this same $(t^*,m^*)$ in mass coordinates, the two opposite strict signs in Theorem 4(2) require **$v_1^*=0$, equivalently $\Psi^*=0$**, in the stated frame. In particular the numerical profile `asym_pol` in Section 8 has $A_+=\pi/2$ and $0\le\theta_+\le\pi/2$. Equation (6.5) gives $W_+\ge0$ everywhere before contact. Its required right-hand inequality $W_+\le-a_0<0$ fails for every $a_0>0$.

For the size of the sign margins, set $t_0=t^*-s$, $m_L=m^*-Ms$, $m_R=m^*+Ms$, $x_{L,0}=X(t_0,m_L)$, $x_{R,0}=X(t_0,m_R)$, with $M>2$ fixed and $s\downarrow0$. Since $\theta_+'(m^*+t^*)=a$ and $\theta_-'(m^*-t^*)=-a$, Taylor expansion of (6.5) gives, with $A=a\cos\Psi^*>0$,

$$
\begin{aligned}
W_-(t_0,x_{L,0})&=c_*+A(M-1)s+O(s^2),\\
W_+(t_0,x_{R,0})&=c_*-A(M-1)s+O(s^2),\\
x_{R,0}-x_{L,0}&=2AMs^2+O(s^3).
\end{aligned}
\tag{6.6}
$$

The last line integrates $X_m=As+O(s^2)$ uniformly for $|m-m^*|\le Ms$. **When $c_*=0$**, the left and right signs hold at the two endpoints with slack for $a_0=a(M-2)s$. Then $T_c=2Ms/(M-2)+O(s^2)$, e.g. $2.5s+O(s^2)$ at $M=10$. The threshold in (ii) tends to a positive constant. Endpoint expansions alone do not control the width of the sign intervals.

**Constant translation of Theorem 4(2).** Let $c$ be a constant longitudinal translation speed in units of the speed of light. Put $q=x_1-c(t-t_0)$ and $F(t,q,x_\perp)=(t,q+c(t-t_0),x_\perp)$. Define

$$
\widehat W_\pm=W_\pm\circ F-c,\qquad
\widehat L_\pm=\partial_t|_q+(v_\perp\circ F)\cdot\nabla_\perp+\widehat W_\pm\partial_q .
$$

The same criterion holds with the initial sign tests and the longitudinal speed bound imposed on $\widehat W_\pm$. Use the cylinder $|q-\bar x|\le M_x$ over the same transverse disks $D(t)$ and impose (ii) on $U\circ F$. In (iii) take the graphs generated by $\widehat L_\pm$ from the same initial heights in $q$. Require the same transverse velocity and slope bounds on this translated region.

Indeed the chain rule gives

$$
\widehat L_\pm\widehat W_\mp=(L_\pm W_\mp)\circ F,\qquad
\widehat W_+-\widehat W_-=2\sigma\circ F>0.
$$

Tangential derivatives are unchanged, so (6.3) and (6.4) hold for the translated quantities. The heights $\widehat\phi_\pm=\phi_\pm-c(t-t_0)$ have the same slopes and obey $\partial_t\widehat\phi_\pm+(v_\perp\circ F)\cdot\nabla_\perp\widehat\phi_\pm=\widehat W_\pm$ on their graphs. Thus the containment argument uses the bound on $|\widehat W_\pm|$, and the same minimum argument gives the contradiction. The proof only changes coordinates in the crossing argument. It uses no boost invariance of (3.3).

Since $X_t(t,m^*)\to c_*$ as $t\uparrow t^*$, the choice $c=c_*$ follows the limiting speed of this contact label. With this choice (6.6) gives the two **relative** endpoint signs with $a_0=A(M-2)s$ and again $T_c=2Ms/(M-2)+O(s^2)$.

**Width for an isolated plane contact.** In addition assume $X_m(t^*,m)>0$ for $0<|m-m^*|\le\varepsilon$ for some $\varepsilon>0$. This holds for both angle profiles in Section 8.3 by uniqueness of their maximizers. Use the translating frame $c=c_*$, which is the original frame if $v_1^*=0$. Both functions in (6.5), regarded as functions of $m$, have derivative $-a\cos\Psi^*=-A<0$ at contact. Decrease $\varepsilon$ if necessary. At $t_0$ for all sufficiently small $s>0$ they are decreasing on $[m^*-\varepsilon,m^*+\varepsilon]$. The left inequality for $W_--c_*$ therefore holds from $m^*-\varepsilon$ to $m_L$, and the right inequality for $W_+-c_*$ holds from $m_R$ to $m^*+\varepsilon$. The physical widths of these intervals are

$$
\int_{m^*-\varepsilon}^{m_L} X_m(t_0,m)\,dm,\qquad
\int_{m_R}^{m^*+\varepsilon} X_m(t_0,m)\,dm .
$$

Each has a strictly positive limit as $s\downarrow0$, by continuity and the isolation assumption. By (3.4) we can use $V_{\max}=1+|c_*|$ for the relative longitudinal speeds. Thus for small enough $s$ both widths exceed $\Delta=2V_{\max}T_c$, which meets the strict width requirement. This argument is for the initial sign slabs of the plane wave. It does not establish the hypotheses of Theorem 4 for perturbations, or apply to the interval of contact used in Section 7.1.

---

## 7. Theorem 5 — Linearized sectors, scalar reduction and model ODE

### Statement

Let $U_0 = (\tilde\tau, v_1, 0, 0, 0, \tilde b_2, 0, 0, 0, \tilde d_3)^T$ be a smooth linearly polarized colliding-wave background (3.10) in $(t, m, y, z)$ (where $\rho_0 = 1, X_{0,y} = X_{0,z} = \beta_{1,0} = \delta_{1,0} = 0$, $\tilde\tau = \cos\Phi\cos\Psi$, $v_1 = -\sin\Phi\sin\Psi$, $\tilde b_2 = \sin\Phi\cos\Psi$, $\tilde d_3 = \cos\Phi\sin\Psi$). Consider a smooth linearized perturbation $(\delta U, \delta X, \delta\rho, \delta\beta_1, \delta\delta_1)$ of (5.1), (5.5), (5.7) with dependence $e^{i K z}$ ($k_y = 0, K \in \mathbb{R} \setminus \{0\}$) satisfying the linearized algebraic constraints of (3.2), the linearized relations (5.4), and both divergence constraints $\bar\partial_m \delta\beta_1 + i K \delta\tilde B_3 = 0$, $\bar\partial_m \delta\delta_1 + i K (\delta\tilde D_3+\tilde d_3\,\delta\rho) = 0$.

1. **Decoupling.** On the regular side $\tilde\tau>0$, and by continuity up to first contact for smooth pulled-back variables, the system splits into two sectors.
   - **Polarization II.** The amplitudes are $\delta\tilde B_1,\delta\tilde B_3,\delta\tilde D_2,\delta v_2,\delta\beta_1$. The constraints give $\delta\tilde B_1=\tilde\tau\,\delta\beta_1$ and $\delta v_2=\tilde d_3\,\delta\beta_1$. The magnetic flux obeys the exact scalar wave equation

     $$
     \big(\bar\partial_t^2-\bar\partial_m^2+K^2\cos^2\Phi(t,m)\big)\,\delta\beta_1=0.
     \tag{7.1}
     $$

   - **Polarization I.** The remaining nine amplitudes are $\delta\tilde\tau,\delta v_1,\delta v_3,\delta\tilde B_2,\delta\tilde D_1,\delta\tilde D_3,\delta X,\delta\rho,\delta\delta_1$. Define $\delta\bar\psi$ by $\delta\delta_1=iK\,\delta\bar\psi$. The resulting equations for the three scalars $\delta X,\delta\bar\psi,\delta\rho$ are

     $$
     \begin{aligned}
     (\bar\partial_t^2 - \bar\partial_m^2)\,\delta X + K^2 \tilde d_3(\tilde\tau\,\delta\bar\psi + \tilde d_3\,\delta X) &= -\tilde\tau\,\bar\partial_m\delta\rho - 2\tilde\tau_m\,\delta\rho, \\
     (\bar\partial_t^2 - \bar\partial_m^2)\,\delta\bar\psi + K^2 \tilde\tau(\tilde\tau\,\delta\bar\psi + \tilde d_3\,\delta X) &= \tilde d_3\,\bar\partial_m\delta\rho + 2\tilde d_{3,m}\,\delta\rho, \\
     \bar\partial_t^2\,\delta\rho + K^2\cos^2\Phi\,\delta\rho &= K^2\big(\tilde\tau\,\delta X_m - \tilde\tau_m\,\delta X - \tilde d_3\,\delta\bar\psi_m + \tilde d_{3,m}\,\delta\bar\psi\big).
     \end{aligned}
     \tag{7.2}
     $$

     This reduction retains the linearized constraints. In particular the three scalar data and their time derivatives cannot be prescribed independently. The corresponding nonlinear symmetry class $B=(0,B_2(t,x,z),0)$, $D=(\psi_z,0,-\psi_x)$ gives the timelike minimal surface equation

     $$
     \partial_t(\psi_t/\sqrt g)-\nabla_{x,z}\cdot(\nabla_{x,z}\psi/\sqrt g)=0,\qquad
     g=1-\psi_t^2+\psi_x^2+\psi_z^2>0,
     $$

     with $B_2=-\psi_t/\sqrt g$, $H_2=-\psi_t$ after fixing the additive time function in $\psi$.

2. **Conformal normal form of Polarization II.** In null coordinates $\xi = m+t, \eta = m-t$, wherever $\theta'_+(\xi) > 0$ and $\theta'_-(\eta) < 0$ (which holds in a neighborhood of any transverse first blow-up point $(t^*, m^*)$ where $\Phi_t = a > 0, \Phi_m = 0$), $(\Phi, \Psi)$ are conformal coordinates and (7.1) becomes

   $$
   \partial_\Phi^2\,\delta\beta_1 - \partial_\Psi^2\,\delta\beta_1 + K^2 J(\Phi, \Psi)\cos^2\Phi\,\delta\beta_1 = 0, \qquad J(\Phi, \Psi) := \frac{1}{-\theta'_+(\xi)\theta'_-(\eta)} > 0.
   \tag{7.3}
   $$

   In particular, $\partial_t^2(\cos^2\Phi)|_{(t^*, m^*)} = 2 a^2 > 0$, and on a characteristic diamond where $\theta'_+ \equiv a$ and $\theta'_- \equiv -a$, $J \equiv a^{-2}$ is constant.

3. **Model equation.** Independently of (7.1)–(7.3), consider

   $$
   u''(s)+(k^2+K^2 s^2)u(s)=f(s).
   $$

   Let $k \in \mathbb{R}$, $K \ge 1$, $s_1 := K^{-1/2}$, and $\omega(s) := \sqrt{k^2 + \max(K^2 s^2, K)}$. For every real $C^2$ solution $u$ on $[-1, 1]$ and all $s, s' \in [-1, 1]$, set $E_0(s) := u'(s)^2/\omega(s) + \omega(s) u(s)^2$. Then

   $$
   \sqrt{E_0(s)} \le 3 e^2 \sqrt{E_0(s')} + 3\sqrt{3}\,e^2 \int_{\min(s, s')}^{\max(s, s')} \frac{|f(\sigma)|}{\sqrt{\omega(\sigma)}}\,d\sigma.
   \tag{7.4}
   $$

   For $s,s'$ both in $[s_1,1]$, the factors improve to $\sqrt{3}\,e^{1/2}$ on $\sqrt{E_0(s')}$ and $3 e^{1/2}$ on the integral. From $s'=1$ to $s=0$, they are $\sqrt 3\,e$ and $3e$. For $f=0$ write $E(\pm1):=u'(\pm1)^2+(k^2+K^2)u(\pm1)^2$. We obtain the following consequences.

   - **(a) Weighted propagator bound.** For $0 < s \le s' \le 1$ with $u(s') = 0, u'(s') = 1$, $|K u(s)| \le \sqrt{3}\,e\,(s s')^{-1/2}$.
   - **(b) $K^{1/4}$ upper bound at $s=0$.** $|K u(0)| \le \sqrt{3}\,e\,K^{1/4}\sqrt{E(1)}$ uniformly in $k \in \mathbb{R}, K \ge 1$.
   - **(c) Model energy comparison across $s=0$.** $E(-1) \le 9 e^4 E(1)$ uniformly in $k \in \mathbb{R}, K \ge 1$.
   - **(d) Sharp $K^{1/4}$ lower bound for the model at $k=0$ (classical Bessel / generalized Tricomi behavior).** The even entire extension from $s>0$ of $\sqrt{s}\,J_{-1/4}(K s^2/2)$, given by $u(s)=(K/4)^{-1/4}\sum_{n=0}^\infty \frac{(-1)^n (K s^2/4)^{2n}}{n!\,\Gamma(n + 3/4)}$, solves $u'' + K^2 s^2 u = 0$ on $\mathbb{R}$, and along $K_n = 2(2\pi n + \pi/8)$ ($n \to \infty$),

     $$
     \frac{|u(0)|}{|u(1)| + K_n^{-1}|u'(1)|} \sim \frac{\sqrt{\pi}}{\sqrt{2}\,\Gamma(3/4)}\,K_n^{1/4} \approx 1.022766\,K_n^{1/4}.
     \tag{7.5}
     $$

     This $K^{1/4}$ exponent is the classical Bessel / generalized Tricomi behavior for $\partial_s^2 - s^m\Delta$ at $m=2$ ([Ruan, Witt, and Yin, arXiv:1608.01826v1](https://arxiv.org/abs/1608.01826v1), eqs. (2.5) and (2.13) with $m=2$).

### Proof

**(1)** We linearize (5.5)–(5.7) at $U_0$ with $\bar\partial_y=0$ and $\bar\partial_z=iK$.

- *Polarization II.* The equations from (5.6)–(5.7) include

  $$
  \begin{aligned}
  \bar\partial_t \delta\tilde B_3 &= -\bar\partial_m \delta\tilde D_2, \\
  \bar\partial_t \delta\tilde D_2 &= -\bar\partial_m \delta\tilde B_3 + i K(\tilde d_3\,\delta v_2 + \tilde\tau\,\delta\tilde B_1), \\
  \bar\partial_t \delta v_2 &= (\bar\partial_m\tilde b_2)\,\delta\beta_1 + i K\tilde d_3\,\delta\tilde D_2, \\
  \bar\partial_t \delta\beta_1 &= i K\,\delta\tilde D_2.
  \end{aligned}
  $$

  By (5.4), $\delta\tilde B_1=\tilde\tau\,\delta\beta_1$. The second component of the linearized momentum constraint gives $\tilde\tau\,\delta v_2=\tilde d_3\,\tilde\tau\,\delta\beta_1$. On the regular side this gives $\delta v_2=\tilde d_3\,\delta\beta_1$. This relation persists for the smooth linearized evolution because $\bar\partial_t(\delta v_2-\tilde d_3\delta\beta_1)=(\bar\partial_m\tilde b_2-\bar\partial_t\tilde d_3)\delta\beta_1=0$ by (3.8). Differentiating the flux equation and using the magnetic divergence constraint gives

  $$
  \bar\partial_t^2\delta\beta_1=-iK\bar\partial_m\delta\tilde B_3
  -K^2(\tilde\tau^2+\tilde d_3^2)\delta\beta_1
  =\bar\partial_m^2\delta\beta_1-K^2\cos^2\Phi\,\delta\beta_1 .
  $$

  The remaining equation $(\delta\tilde B_1)_t=(v_1)_m\delta\beta_1+iK\tilde\tau\,\delta\tilde D_2$ follows by differentiating the reconstruction.

- *Polarization I.* Equations (5.6)–(5.7) give

  $$
  \begin{aligned}
  \bar\partial_t\delta X &= \delta v_1, & \bar\partial_t\delta\rho &= -i K\delta v_3, & \bar\partial_t\delta\delta_1 &= -i K\delta\tilde B_2,
  \end{aligned}
  $$

  $$
  \begin{aligned}
  \bar\partial_t\delta v_1 &= \bar\partial_m\delta\tilde\tau - \delta\rho\,\bar\partial_t v_1 + i K\tilde d_3\,\delta\tilde D_1, \\
  \bar\partial_t\delta\tilde B_2 &= \bar\partial_m\delta\tilde D_3 - \delta\rho\,\bar\partial_t\tilde b_2 - i K\tilde\tau\,\delta\tilde D_1, \\
  \bar\partial_t\delta v_3 &= -i K\delta X\,\bar\partial_m\tilde\tau + \delta\delta_1\,\bar\partial_m\tilde d_3 + i K(\tilde\tau\,\delta\tilde\tau + \tilde d_3\,\delta\tilde D_3).
  \end{aligned}
  $$

  The relation $\delta\delta_1=iK\,\delta\bar\psi$, together with (5.4) and the electric divergence equation, gives

  $$
  \begin{aligned}
  \delta\tilde\tau&=\bar\partial_m\delta X-\tilde\tau\delta\rho,&
  \delta\tilde D_1&=iK(\tilde\tau\delta\bar\psi+\tilde d_3\delta X),\\
  \delta\tilde D_3&=-\bar\partial_m\delta\bar\psi-\tilde d_3\delta\rho,&
  \delta\tilde B_2&=-\bar\partial_t\delta\bar\psi,\\
  \delta v_1&=\bar\partial_t\delta X,&
  \delta v_3&=iK^{-1}\bar\partial_t\delta\rho .
  \end{aligned}
  $$

  In particular the $\tilde d_3\delta\rho$ term is present because the third electric flux in Section 5 is $\rho\tilde D_3$. Substitution and $\bar\partial_t v_1=\bar\partial_m\tilde\tau$, $\bar\partial_t\tilde b_2=\bar\partial_m\tilde d_3$ give (7.2). Differentiating the three reconstructions for $\delta\tilde\tau,\delta\tilde D_1,\delta\tilde D_3$ recovers their evolution equations using (3.8). In both sectors the first-order and divergence identities can also be checked by [verify_identities.py](verify_identities.py).

- *Timelike minimal surface reduction.* For $B = (0, B_2(t, x, z), 0)$ and $D = (\psi_z, 0, -\psi_x)$, $\nabla\cdot D = 0$ holds automatically, $\partial_t D = \nabla\times H$ reduces to $H_2 = -\psi_t$ (up to a function of $t$), and $P = D\times B = (\psi_x B_2, 0, \psi_z B_2)$, so $w = \sqrt{(1+B_2^2)(1+|\nabla\psi|^2)}$ and $H_2 = B_2(1+|\nabla\psi|^2)/w = B_2\sqrt{(1+|\nabla\psi|^2)/(1+B_2^2)}$. Setting $H_2 = -\psi_t$ and solving for $B_2$ gives $1 - \psi_t^2 + |\nabla\psi|^2 = (1+|\nabla\psi|^2)/(1+B_2^2) =: g$, hence $B_2 = -\psi_t/\sqrt{g}$ and $E = (D + B\times P)/w = (\psi_z/\sqrt{g},\, 0,\, -\psi_x/\sqrt{g})$. Then $\partial_t B_2 = -(\nabla\times E)_2 = \partial_x E_3 - \partial_z E_1$ becomes $\partial_t(\psi_t/\sqrt{g}) - \nabla_{x,z}\cdot(\nabla_{x,z}\psi/\sqrt{g}) = 0$. On the polarized background (3.10), $\varphi_0 = (X_0(t, m), z, \psi_0(t, m))$ with $\psi_{0,m} = -\cos\Phi\sin\Psi$, $\psi_{0,t} = -\sin\Phi\cos\Psi$ satisfies $\varphi_{0,t}\cdot\varphi_{0,m} = 0$, $|\varphi_{0,t}|^2 + |\varphi_{0,m}|^2 = 1$, $\psi_x = \psi_{0,m}/X_{0,m} = -\tan\Psi = -D_3$, $\psi_t = \psi_{0,t} - X_{0,t}\psi_x = -\sin\Phi/\cos\Psi$, $g = \cos^2\Phi/\cos^2\Psi$, and $-\psi_t/\sqrt{g} = \tan\Phi = B_2$.

  For the co-moving form used by Wong, suppose $\varphi(t,m,\zeta)$ parametrizes the spatial graph in coordinates satisfying $\varphi_t\cdot\varphi_m=\varphi_t\cdot\varphi_\zeta=0$ and $|\varphi_t|^2+|\varphi_m\times\varphi_\zeta|^2=1$. Let $h$ be the spatial Gram matrix of $\varphi_m,\varphi_\zeta$. The induced spacetime metric is block diagonal with entries $-\det h$ and $h$. Thus its volume factor is $\det h$, and the minimal surface equation in divergence form becomes

  $$
  \partial_t^2\varphi
  =\partial_m\big(|\varphi_\zeta|^2\varphi_m-(\varphi_m\cdot\varphi_\zeta)\varphi_\zeta\big)
   +\partial_\zeta\big(|\varphi_m|^2\varphi_\zeta-(\varphi_m\cdot\varphi_\zeta)\varphi_m\big),
  $$

  since the spatial coefficient matrix is $(\det h)h^{-1}$. This computation presumes a regular parametrization in this gauge.

**(2)** Since $\bar\partial_t^2 - \bar\partial_m^2 = -4\partial_\xi\partial_\eta$ and $\partial_\xi = \theta'_+(\xi)\partial_{\theta_+}$, $\partial_\eta = \theta'_-(\eta)\partial_{\theta_-}$ with $\partial_{\theta_\pm} = \frac12(\partial_\Phi \pm \partial_\Psi)$, we have $-4\partial_\xi\partial_\eta = -\theta'_+(\xi)\theta'_-(\eta)(\partial_\Phi^2 - \partial_\Psi^2)$. Dividing by $-\theta'_+(\xi)\theta'_-(\eta) > 0$ gives (7.3). At $(t^*, m^*)$, $\Phi = \pi/2, \Phi_t = a > 0, \Phi_m = 0$, so $\theta'_+(\xi^*) = a > 0$, $\theta'_-(\eta^*) = -a < 0$, and $\partial_t^2(\cos^2\Phi)|_{(t^*, m^*)} = 2 a^2 > 0$.

**(3) Outer zones.** On $I_+=[s_1,1]$ and $I_-=[-1,-s_1]$ we have $\omega(s)=\omega_0(s):=\sqrt{k^2+K^2s^2}$. Define the modified energy

$$
F(s) := E_0(s) + \frac{\omega_0'(s)}{\omega_0(s)^2}\,u(s) u'(s).
$$

On $I_\pm$, $|s| \ge K^{-1/2}$ implies $|\omega_0'(s)|/\omega_0(s)^2 = K^2 |s|/(k^2 + K^2 s^2)^{3/2} \le (K s^2)^{-1} \le 1$. By AM–GM, $|u u'| \le \frac12 E_0(s)$, so $\frac12 E_0(s) \le F(s) \le \frac32 E_0(s)$. On differentiating, use $u''=f-\omega_0^2 u$. The terms $-\omega_0'(u')^2/\omega_0^2$ and $\omega_0' u^2$ in $E_0'$ cancel against the derivative of the correction, leaving

$$
F'(s) = \left(\frac{\omega_0'}{\omega_0^2}\right)' u u' + \left(\frac{2 u'}{\omega_0} + \frac{\omega_0'}{\omega_0^2} u\right) f.
$$

Now $\left(\frac{\omega_0'}{\omega_0^2}\right)' = \frac{K^2(k^2 - 2 K^2 s^2)}{(k^2 + K^2 s^2)^{5/2}}$, so $\left|\left(\frac{\omega_0'}{\omega_0^2}\right)'\right| \le \frac{2 K^2}{(k^2 + K^2 s^2)^{3/2}} \le \frac{2}{K |s|^3}$, whose integral over $I_\pm$ is $\frac{1}{K}(s_1^{-2} - 1) \le 1$. Also $\left|\frac{2 u'}{\omega_0} + \frac{\omega_0'}{\omega_0^2} u\right| \le \frac{3\sqrt{E_0}}{\sqrt{\omega_0}} \le \frac{3\sqrt{2 F}}{\sqrt{\omega_0}}$. Thus $|F'(s)| \le \frac{2}{K|s|^3} F(s) + \frac{3\sqrt{2}}{\sqrt{\omega_0(s)}}\sqrt{F(s)}\,|f(s)|$. For any $\epsilon > 0$, $\big|\frac{d}{ds}\sqrt{F+\epsilon}\big| \le \frac{1}{K|s|^3}\sqrt{F+\epsilon} + \frac{3}{\sqrt{2}}\frac{|f|}{\sqrt{\omega_0}}$. Grönwall (sending $\epsilon \downarrow 0$) and $\frac12 E_0 \le F \le \frac32 E_0$ give, for all $s, s' \in I_+$ (or both in $I_-$),

$$
\sqrt{E_0(s)} \le \sqrt{3}\,e^{1/2}\sqrt{E_0(s')} + 3 e^{1/2} \int_{\min(s,s')}^{\max(s,s')} \frac{|f(\sigma)|}{\sqrt{\omega(\sigma)}}\,d\sigma.
\tag{7.6}
$$

**Inner zone.** On $I_0=[-s_1,s_1]$ the weight $\omega(s)\equiv\omega_1:=\sqrt{k^2+K}$ is constant, so $E_0(s) = E_{\text{in}}(s)/\omega_1$ with $E_{\text{in}}(s) := u'(s)^2 + \omega_1^2 u(s)^2$. Since $0 \le K^2 s^2 \le K$ on $I_0$, we have $|K - K^2 s^2| \le K$, and

$$
|E_{\text{in}}'(s)| = |2 u'(f + (K - K^2 s^2) u)| \le 2\sqrt{E_{\text{in}}}\,|f| + \frac{K}{\omega_1} E_{\text{in}} \le 2\sqrt{E_{\text{in}}}\,|f| + \sqrt{K}\,E_{\text{in}}.
$$

Since $\frac12\sqrt{K} \cdot |I_0| = \frac12\sqrt{K}\cdot 2 K^{-1/2} = 1$, Grönwall gives, for all $s, s' \in I_0$,

$$
\sqrt{E_0(s)} \le e\sqrt{E_0(s')} + e \int_{\min(s,s')}^{\max(s,s')} \frac{|f(\sigma)|}{\sqrt{\omega(\sigma)}}\,d\sigma
\tag{7.7}
$$

with factor $e^{1/2}$ in place of $e$ if $s,s'\in[0,s_1]$.

**Combining the zones.** For any $s,s'$ split the interval between them at the intervening endpoints $\pm s_1$. The weight $\omega$ is continuous there. Applying (7.6) and (7.7) in order along the interval incurs at most two outer factors and one inner factor. The product on the initial term is at most $(\sqrt{3}\,e^{1/2})^2 e=3e^2$. On each part of the forcing integral the coefficient is at most $3\sqrt{3}\,e^2$, attained in the estimate by an outer forcing factor $3e^{1/2}$ followed by an inner factor $e$ and an outer factor $\sqrt3\,e^{1/2}$. This proves (7.4). When $0\le s\le s'\le1$ the two factors in (7.4) improve to $\sqrt3\,e$ and $3e$.

For the homogeneous equation $f=0$ the conclusions follow as below.

- **(a)** For $0<s\le s'\le1$ with $u(s')=0,u'(s')=1$, we have $E_0(s')=1/\omega(s')$. Since $\omega(\sigma)\ge K\sigma$ for $\sigma>0$,

  $$
  |K u(s)| \le K\sqrt{\frac{E_0(s)}{\omega(s)}}
  \le \frac{\sqrt3\,eK}{\sqrt{\omega(s)\omega(s')}}
  \le \frac{\sqrt3\,e}{\sqrt{ss'}}.
  $$

- **(b)** We have $E_0(1)=E(1)/\omega(1)\le E(1)/K$ and $\omega(0)=\sqrt{k^2+K}\ge\sqrt K$. Thus

  $$
  K^2 u(0)^2\le\frac{K^2 E_0(0)}{\omega(0)}
  \le 3 e^2 K^{1/2}E(1).
  $$

- **(c)** Since $\omega(-1)=\omega(1)$, (7.4) gives $E(-1)=\omega(1)E_0(-1)\le9e^4E(1)$.

- **(d)** In the series in part (3d) the coefficient $c_n$ of $s^{4n}$ satisfies $4n(4n-1)c_n=-K^2 c_{n-1}$ for $n\ge1$. The ratio test and termwise differentiation therefore give an even entire solution with $u(0)=\sqrt{2}\,K^{-1/4}/\Gamma(3/4)$. The defining Bessel series gives $u(s)=\sqrt{s}\,J_{-1/4}(Ks^2/2)$ for $s>0$.

  Use [Hankel's expansions of the Bessel function and its derivative](https://dlmf.nist.gov/10.17). With $\nu=-1/4$ and $\alpha=z-\nu\pi/2-\pi/4$, they give as $z\to+\infty$

  $$
  \begin{aligned}
  J_\nu(z) &= \sqrt{\frac{2}{\pi z}}\big(\cos\alpha+O(z^{-1})\big),\\
  J'_\nu(z) &= \sqrt{\frac{2}{\pi z}}\big(-\sin\alpha+O(z^{-1})\big).
  \end{aligned}
  $$

  At $z=K_n/2=2\pi n+\pi/8$ we have $\alpha=2\pi n$. Thus

  $$
  u(1)=\frac{2}{\sqrt{\pi K_n}}(1+O(K_n^{-1})),\qquad
  \frac{u'(1)}{K_n}=\frac{J_\nu(z)}{2K_n}+J'_\nu(z)=O(K_n^{-3/2}).
  $$

  This gives (7.5). At $k=0$ the denominator there is asymptotic along this sequence to $\sqrt{E(1)}/K_n$, so the example also attains the order in part (3b).

  *Classical Bessel / generalized Tricomi identification.* The ODE $u''(s)+K^2s^2u(s)=0$ is the single-frequency ($|\xi|=K$) reduction of the linear generalized Tricomi equation $\partial_s^2 u - s^m\Delta u = 0$ at $m=2$. With $\varphi(s)=\frac{2}{m+2}s^{(m+2)/2}=s^2/2$ (so $2i\varphi(s)K=iKs^2$), Kummer's Bessel identity ([NIST DLMF 13.6.9](https://dlmf.nist.gov/13.6#E9) at $\nu=-1/4$ with $I_\nu(iy)=e^{i\pi\nu/2}J_\nu(y)$) identifies the normalized even solution $u(s)/u(0)=\Gamma(3/4)(K/4)^{1/4}\sqrt{s}\,J_{-1/4}(Ks^2/2)$ with the Fourier multiplier

  $$
  V_0(s,K)=e^{-iKs^2/2}\,\Phi\!\left(\frac14,\frac12;\,iKs^2\right)
  $$

  in [eq. (2.5) of Ruan, Witt, and Yin](https://arxiv.org/pdf/1608.01826v1#page=7) for $m=2$. In [eq. (2.13)](https://arxiv.org/pdf/1608.01826v1#page=8) of the same reference, the oscillatory symbol amplitudes of $V_0$ obey the decay $(1+\varphi(s)K)^{-m/(2(m+2))}=(1+Ks^2/2)^{-1/4}$ from $s=0$ to $s=1$; reversing direction from $s=1$ to $s=0$ yields the reciprocal $K^{1/4}$ factor attained along $K_n$ in (7.5). $\square$

### Scope of the model estimate

Equation (7.5) exhibits this classical Bessel / generalized Tricomi ($m=2$) scaling for the model ODE with coefficient $K^2s^2$. Even when $J=a^{-2}$ is constant, $s=\pi/2-\Phi$ gives $(K/a)^2\sin^2s$ in (7.3). The error in replacing it by $(K/a)^2s^2$ is $O(K^2s^4)$ for fixed $a$. A Taylor expansion alone gives no uniform control of the propagator on a fixed interval. In general $J$ also depends on $\Psi$. Thus (7.4)–(7.5) neither establish nor exclude a uniform $H^4\to H^4$ estimate for the 14-variable system, and they give no PDE recovery theorem after $t^*$. Section 8 measures selected $L^2$ amplitudes for finite $K$ on two bump profiles.

### 7.1 A separate lower bound for one specified plane background

The model estimate just proved is independent of the following example. In this example the first zero of $X_m$ occupies an interval of mass labels. This feature lets us turn a local scalar amplitude into a spatial $L^2$ lower bound. The example has different angles from the numerical profiles in Section 8.

**Proposition.** Fix $0\le\chi\le1$ in $C_c^\infty((-1,1))$, equal to one on $[-1/2,1/2]$. In (3.10) take

$$
p(r)=\chi(r)(\pi/2+r),\qquad
\theta_+(\xi)=p(\xi-2),\qquad\theta_-(\eta)=p(-\eta-2).
$$

For the constrained linearization about this plane wave with $t^*=2$, write $V=(\delta U,\delta X,\delta\rho,\delta\beta_1,\delta\delta_1)$ and give all 14 components the ordinary spatial $H^4_{m,y,z}$ norm in square sum. There are smooth perturbations with $\delta X(0)=0$ and, for arbitrarily large integers $K$,

$$
\|V(0)\|_{H^4}\le C K^{15/4},\qquad
\|\partial_z^4\delta\beta_1(2-1/K)\|_2\ge c K^4,
\qquad c,C>0\ \text{independent of }K.
\tag{7.8}
$$

This holds for single modes $e^{iKz}$ on $\mathbb R_m\times\mathbb T^2_{y,z}$ and, after localization, for compactly supported initial perturbations on $\mathbb R^3_{m,y,z}$. Thus on **this background** the operator bound $\sup_{0\le t<t^*}\|V(t)\|_{H^4}\le C_0\|V(0)\|_{H^4}$ fails. The obstruction here is in $\delta\beta_1$.

**Proof outline.** Put $s=2-t$. The sum of the angles when both are active is at most $\pi-2s$, and a single angle is below $\pi$. On $|m|+s\le1/2$, $s\ge0$, one has exactly $\Phi=\pi/2-s$, $\Psi=m$, so $t^*=2$. Solve $u''+K^2\sin^2s\,u=0$ with $u(0)=1,\ u'(0)=0$. The inner rescaling $x=\sqrt K s$ and the modified energy with $\omega=K\sin s$ on $[2/\sqrt K,1/8]$ give $|u(1/8)|+|u'(1/8)|/K\le C K^{-1/4}$.

At $t_0=2-1/8$ cut off the scalar data $(u(1/8),-u'(1/8))$ in $m$, keeping them unchanged for $|m|\le1/4$. Finite propagation in (7.1) gives the amplitude $q=u(2-t)$ for $|m|\le1/8$, $t_0\le t\le2$. The lift has $\delta\beta_1=q$, $\delta\tilde B_1=\tilde\tau q$, $\delta\tilde B_3=-q_m/(iK)$, $\delta\tilde D_2=q_t/(iK)$, $\delta v_2=\tilde d_3 q$, and all other amplitudes zero. On $[0,t_0]$ the coefficient $\cos^2\Phi$ is bounded away from zero. A backwards energy estimate for the scaled derivatives $K^{-j}\partial_m^j q$ controls the initial norm in (7.8). Taking curls of transversely cut off initial potentials then preserves the divergence constraints and the central solution up to $t_K=2-1/K$.

The [full proof](linearized_bound.md) checks the lift, the exact sine estimate, the backwards derivative bounds and localization, including propagation of the Eulerian linearized constraints on each regular slab. Its limits are explicit: it applies to **one special plane background** whose first contact occupies an interval of mass labels ($|m|\le1/2$ at $t^*=2$), uses an **equal-order spatial $H^4_{m,y,z}$ norm on all 14 components including $\delta\beta_1$**, gives a **lower bound only** (with no upper bound), and yields **no conclusion for $\delta U$ alone** (in fact $\delta\tilde B_1=\tilde\tau q$ and $\delta v_2=\tilde d_3 q$ with $\tilde\tau=\sin s\cos m$ and $\tilde d_3=\sin s\sin m$ on the comparison region, so the flux amplitude does not transfer directly to these normalized components near contact), **no conclusion for the distinct isolated-contact bump profiles in Section 8**, and **no conclusion for the nonlinear $H^4_1$ stability question**.

---

## 8. Numerical checks

**Scope.** The computations concern finite frequencies, selected initial states and discrete norms. They neither measure an $H^4$ operator norm nor establish an asymptotic exponent. The two numerical bump profiles differ from the affine-angle example in Section 7.1. For $t>t^*$ the code evolves the linearized equations in $(m,y,z)$ after the coordinate map has lost invertibility. Results at those times do not describe a classical Eulerian continuation.

From this folder with Python 3, NumPy and SciPy, run

~~~bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -B verify_mbi.py
python3 -B verify_mbi.py --refine-ratio > ratio_refinement.json
~~~

The first Python command regenerates [verification_data.json](verification_data.json) and [verification_output.txt](verification_output.txt). The second uses those data to complete the [half-step comparison](ratio_refinement.json) in Section 8.4.

For quick checks using the saved data, run `python3 -B verify_mbi.py --review-only` to recompute the contacts, signs and endpoint comparisons, and `python3 -B verify_tables.py` to verify the tables, the contact coordinates and the speeds. The optional `python3 -B verify_identities.py` uses SymPy to check algebra in Sections 6–7 and [the separate PDE proof](linearized_bound.md). The optional [verify_patch.py](verify_patch.py) compares (7.1) with the exact-coefficient ODE on the triangle in Section 7.1. Its [sampled errors](patch_output.txt) play no role in the proof.

### 8.1 Equation checks

For a trigonometric test field generated from vector potentials (seed `20261225`), centered differences of step $10^{-4}$ give maximum component residuals $5.81\times10^{-9}$ in (3.3), $2.63\times10^{-9}$ and $1.06\times10^{-9}$ for the two signs of (6.2), and $1.46\times10^{-8}$ for the flux calculation in (5.8). The matrix symmetry residuals are zero. The sampled maximum of $|v\cdot\hat\xi|+\sigma(\hat\xi)$ is $0.99996$ over $10\,000$ random states and directions. The proofs of the identities and bounds are in Sections 3–6.

For `asym_pol` at $K=20$, $k_y=0$, $N=512$, we compare the full linearized evolution to independent integrations of (7.1) and (7.2) with corresponding initial data. At the computed contact time of Section 8.3 the absolute $L^2_m$ differences are $1.50\times10^{-7}$ for $\delta\beta_1$ in (7.1) and $8.30\times10^{-8},1.24\times10^{-7},1.67\times10^{-9}$ for $\delta\delta_1,\delta\rho,\delta X$ in (7.2). The (7.1) comparison sets the initial flux velocity to zero.

An optional check in [verify_linearization.py](verify_linearization.py) differentiates the physical initial data map by the complex-step method and checks the linearized evolution by centered differences of the nonlinear right-hand side with the dense matrices (5.6). It covers the initializations of Section 8.4, including the rotation. These checks concern implementation of the equations and give no error bound for the time evolution.

### 8.2 ODE checks

At $n=2,8,32,128,512$ the Bessel ratios in (7.5), divided by $K_n^{1/4}$, are $1.010911,1.019642,1.021974,1.022567,1.022716$ respectively. The limiting coefficient is approximately $1.022766$.

For $k\in\{0,5\}$ and $K\in\{10,40,160,640\}$, the largest sampled $\sqrt{s s'}|K u(s)|$ for the data of Theorem 5(3a) was $0.99950$. We used $s'\in\{1,0.5,0.25,0.1,0.03\}$ with $120$ logarithmically spaced $s$ values from $10^{-4}$ to each $s'$. For the two initial vectors $(u(1),u'(1))=((k^2+K^2)^{-1/2},0)$ and $(0,1)$, the largest sampled $|Ku(0)|/K^{1/4}$ and $\sqrt{E(-1)/E(1)}$ were $1.44548$ and $2.27687$. These runs use DOP853 with relative tolerance $10^{-9}$ and absolute tolerance $10^{-11}$.

### 8.3 Polarization II wave equation and contact times

The numerical angles are

$$
\theta_\pm(r)=A_\pm\left(1-\left(\frac{r\mp1.8}{1.5}\right)^2\right)_+^5
$$

with $(A_+,A_-)=(0.6,0.6)\pi$ for `sym_pol` and $(0.5,0.8)\pi$ for `asym_pol`. They are $C^4$ at the support edges. To compute the first contact, put $d=1.8-t$ and $R=1.5$. By radial monotonicity a maximum of $\Phi$ occurs in $[-d,d]$ before the pulse centers meet. For $m=\lambda d$, $|\lambda|\le1$, the sum of the two pulses is nonincreasing in $d$. For $0<d<R/3$ both pulses are active throughout that interval and the sum decreases strictly in $d$ at fixed $\lambda$.

For an independent check of the maximization, put $x=d-m$, $y=d+m$ and $f(r)=r(1-r^2/R^2)^4$. On $-d<m<d$, $\Phi_m$ has the sign of $A_+f(x)-A_- f(y)$. With $y=2d-x$,

$$
\frac{d}{dx}\log\frac{f(x)}{f(y)}
=\frac{(x+y)\big[(R^2-3xy)^2-4R^2d^2\big]}{xy(R^2-x^2)(R^2-y^2)}>0
\qquad (0<d<R/3).
$$

Indeed $xy\le d^2$, so the bracket is at least $(R^2-d^2)(R^2-9d^2)>0$. The ratio ranges from zero to infinity as $x$ increases from $0$ to $2d$. Hence $\Phi$ has a unique maximum, interior to $[-d,d]$. There $\theta_+'>0$ and $\theta_-'<0$, so $\Phi_t>0$ as required in (6.6). In the symmetric case it lies at $m=0$, so $\Psi^*=0$. In the asymmetric case $x>0$ there, hence $\theta_+^*<\pi/2$ and $v_1^*=\cos\theta_+^*>0$.

The main solver evaluates the endpoints and real stationary points of the polynomial on $[-d,d]$ and solves $\max_m\Phi=\pi/2$ by Brent's method on $0\le d\le0.5$. Separately, [verify_tables.py](verify_tables.py) uses rational bounds on the angles divided by $\pi$. It brackets the maximum by bisection in $m$ on both sides of each reported contact time, then brackets the sign change of $\Phi_m$ over the whole time enclosure. This checks the eight displayed decimal places of $t^*,m^*$.

For the other columns the script encloses $\pi/4=\arctan(1/2)+\arctan(1/3)$ by alternating series. It bounds each cosine by a Taylor polynomial of degree $25$ with error at most $|x|^{26}/26!$ at a rational center $x$, plus the angular uncertainty since cosine is $1$-Lipschitz. This checks the six displayed decimal places and the signs. The endpoint speeds use $M=10$ and $s=0.001$ in (6.6).

| Profile | $t^*$ | $m^*$ | $\Psi^*$ | $v_1^*$ | $W_-(L)$ | $W_+(R)$ |
|---|---:|---:|---:|---:|---:|---:|
| `sym_pol` | 1.51615697 | 0.00000000 | 0.000000 | 0.000000 | 0.018287 | -0.018287 |
| `asym_pol` | 1.44350015 | -0.14511070 | -0.702626 | 0.646224 | 0.660801 | 0.631134 |

For `asym_pol` both endpoint speeds are positive. Subtracting $v_1^*$ before rounding gives $0.014577$ on the left and $-0.015090$ on the right. Both clear the required margin $a_0=A(M-2)s\simeq0.013304$ in Section 6. To check the margin the script uses $A=\theta_+'(m^*+t^*)\cos\Psi^*$ from (6.6), with the derivative bounded directly from the polynomial. The exact obstruction to the unshifted criterion is the angle bound in Section 6.

We use a periodic Fourier grid in $m$ of length $8$, filter the right-hand side to frequencies below two thirds of Nyquist, and integrate by RK4. Unless otherwise indicated, the time step is $2.4/\lceil 2.4/h\rceil$, $h=\min(0.3\cdot8/N,0.2/K)$ for the listed $k_y,K$. At a target between time steps we take a separate shorter RK4 step from the preceding grid time. We use analytic background derivatives. The initial data for (7.1) are $q(0,m)=g(m)=e^{-(m/0.12)^2}$, $q_t(0,m)=0$, where $q=\delta\beta_1$. We report $Q(t)=\|q(t)\|_{2,m}/\|g\|_{2,m}$. Here and in Section 8.4 the discrete norm for any scalar or vector amplitude $F$ is

$$
\|F\|_{2,m}^2=\frac{8}{N}\sum_{j=0}^{N-1}\sum_{\ell}|F_\ell(m_j)|^2,
\qquad m_j=-4+8j/N.
$$

| Profile | $K$ | $N$ | $Q(t^*)$ | $Q(t^*)/K^{1/4}$ | $Q(1.80)$ | $Q(2.40)$ |
|---|---:|---:|---:|---:|---:|---:|
| `sym_pol` | 10 | 512 | 0.80041 | 0.4501 | 0.62891 | 0.78020 |
| `sym_pol` | 20 | 512 | 0.84225 | 0.3983 | 1.17898 | 0.81996 |
| `sym_pol` | 40 | 512 | 0.87396 | 0.3475 | 1.97370 | 1.13839 |
| `sym_pol` | 40 | 1024 | 0.87408 | 0.3476 | 1.97401 | 1.13873 |
| `sym_pol` | 80 | 1024 | 1.94928 | 0.6518 | 1.75457 | 1.21178 |
| `sym_pol` | 160 | 1024 | 2.43337 | 0.6842 | 0.98967 | 0.57956 |
| `sym_pol` | 160 | 2048 | 2.43253 | 0.6840 | 0.98974 | 0.57949 |
| `asym_pol` | 10 | 512 | 0.87846 | 0.4940 | 0.73217 | 0.84140 |
| `asym_pol` | 20 | 512 | 1.05613 | 0.4994 | 0.83715 | 0.80108 |
| `asym_pol` | 40 | 512 | 1.28167 | 0.5096 | 0.87492 | 0.99354 |
| `asym_pol` | 40 | 1024 | 1.28158 | 0.5096 | 0.87464 | 0.99373 |
| `asym_pol` | 80 | 1024 | 1.45674 | 0.4871 | 1.15609 | 0.92016 |
| `asym_pol` | 160 | 1024 | 1.61620 | 0.4544 | 1.48358 | 0.79636 |
| `asym_pol` | 160 | 2048 | 1.61637 | 0.4545 | 1.48361 | 0.79648 |

At the finest listed $N$ for each $K$, $Q(t^*)/K^{1/4}$ ranges from $0.4545$ to $0.5096$ for `asym_pol` and from $0.3476$ to $0.6840$ for `sym_pol`. This normalization compares finite data to the model. The samples at $t=2.40$ do not establish a uniform recovery estimate for (7.1).

### 8.4 The 14-variable linearized system

**Initialization.** Use the same Gaussian $g$, $h=g/K$, $\delta X(0)=0$, and transverse factor $e^{i(k_y y+Kz)}$. Write $F_B,F_D$ for the initial variations of the two divergence-free flux vectors $\beta,\delta$ of Section 5. A prime denotes a spectral $m$ derivative.

- `dd1` uses `sym_pol` with $F_B=0$, $F_D=(-ig,0,h')$.
- `db1` uses `asym_pol` with $F_B=(-ig,0,h')$, $F_D=(0,-h',0)$. Its initial $\bar\partial_t\delta\beta_1$ is nonzero, so its initial state differs from Section 8.3.
- `full3d` uses the `sym_pol` angles, $F_B=(-ig,0,h')$, $F_D=(ik_y h,-h',0)$. In the rotated runs we rotate $(u_-,v_-)$ in (3.9) by $0.8$ radians, which leaves $X_m$ unchanged.

The Gaussian has tails outside the vacuum region. To enforce the constraints there too, convert each flux to a physical field variation by dividing its transverse components by the initial $X_m$. Differentiate (3.1) and (5.2) to obtain the initial 14 variables. In particular $\delta\rho=X_m\delta w$ with $\delta w=E\cdot\delta D+H\cdot\delta B$.

**Normalization.** Each component column denotes the discrete $L^2_m$ norm of its variation divided by $\|\delta U(0)\|_{2,m}$. The star denotes evaluation at the computed $t^*$, and $R(t)=\|\delta\rho(t)\|_{2,m}/\|\delta U(0)\|_{2,m}$. For example, $U_*=\|\delta U(t^*)\|_{2,m}/\|\delta U(0)\|_{2,m}$. For $c(t)$ we take the largest absolute component over the grid of the residuals of the linearized unit and momentum constraints, (5.4) and both flux divergences, divided by the same initial norm. The last column is the maximum at $t^*,1.80,2.40$ only. The largest initial $c(0)$ over these runs is $9.12\times 10^{-14}$.

| Mode | $K,k_y$ | $N$ | $U_*$ | $\beta_{1*}$ | $\delta_{1*}$ | $X_{z*}$ | $R_*$ | $U(2.40)$ | $c_{\max}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `dd1` | 10, 0 | 512 | 0.9421 | 0.0000 | 0.5285 | 0.0960 | 0.7031 | 4.2455 | 2.31e-07 |
| `dd1` | 20, 0 | 512 | 0.8179 | 0.0000 | 0.5779 | 0.0897 | 1.2102 | 11.9233 | 3.85e-06 |
| `dd1` | 40, 0 | 512 | 0.6168 | 0.0000 | 0.4915 | 0.0976 | 1.8678 | 37.4279 | 8.52e-05 |
| `dd1` | 40, 0 | 1024 | 0.6168 | 0.0000 | 0.4914 | 0.0977 | 1.8679 | 37.4213 | 5.73e-06 |
| `dd1` | 80, 0 | 1024 | 0.3825 | 0.0000 | 0.3021 | 0.1907 | 1.9360 | 44.4495 | 1.28e-04 |
| `dd1` | 80, 0 | 2048 | 0.3825 | 0.0000 | 0.3022 | 0.1909 | 1.9349 | 44.3188 | 8.11e-06 |
| `db1` | 20, 0 | 512 | 0.8203 | 0.9340 | 0.0000 | 0.0000 | 0.0000 | 0.9594 | 1.14e-08 |
| `db1` | 40, 0 | 512 | 0.6538 | 1.2261 | 0.0000 | 0.0000 | 0.0000 | 0.9662 | 8.07e-08 |
| `db1` | 40, 0 | 1024 | 0.6539 | 1.2260 | 0.0000 | 0.0000 | 0.0000 | 0.9663 | 5.05e-09 |
| `db1` | 80, 0 | 1024 | 0.5243 | 1.4314 | 0.0000 | 0.0000 | 0.0000 | 0.9210 | 1.86e-08 |
| `full3d` | 10, 5 | 512 | 0.9509 | 0.5669 | 0.2281 | 0.1588 | 0.1746 | 0.9682 | 6.32e-08 |
| `full3d` | 20, 10 | 512 | 0.8588 | 0.5712 | 0.2578 | 0.4065 | 0.3295 | 0.8945 | 1.25e-06 |
| `full3d` | 40, 20 | 512 | 0.7454 | 0.6502 | 0.3019 | 0.4175 | 0.3978 | 0.8467 | 2.28e-05 |
| `full3d` | 40, 20 | 1024 | 0.7456 | 0.6503 | 0.3019 | 0.4174 | 0.3979 | 0.8469 | 1.51e-06 |
| `full3d` | 80, 40 | 1024 | 0.6904 | 0.4518 | 0.3018 | 0.5792 | 0.4620 | 0.8366 | 2.34e-05 |
| `full3d` rotated | 10, 5 | 512 | 0.9731 | 0.4745 | 0.2340 | 0.1079 | 0.2047 | 0.9594 | 9.48e-08 |
| `full3d` rotated | 20, 10 | 512 | 0.9327 | 0.5001 | 0.2850 | 0.2011 | 0.3313 | 0.8825 | 1.85e-06 |
| `full3d` rotated | 40, 20 | 512 | 0.8953 | 0.4362 | 0.3208 | 0.2952 | 0.4120 | 0.8240 | 3.20e-05 |
| `full3d` rotated | 40, 20 | 1024 | 0.8954 | 0.4363 | 0.3209 | 0.2953 | 0.4121 | 0.8242 | 2.02e-06 |

**Comparison with the posted table.** For `dd1` choose the largest listed $N$ for each $K$. The posted calculation used the nearest RK4 step to the first threshold on a $1024$-point spatial grid with time mesh $0.0005$. For these four runs that threshold was $1.5165$. The replay keeps the posted initialization and background differencing. The next column changes only the sampling time to the refined $t^*$. The final column includes the revised initialization and analytic derivatives.

| $K$ | $N$ | Posted sample time | Posted $R$ | Timing change only | Revised $R_*$ |
|---|---:|---:|---:|---:|---:|
| 10 | 512 | 1.51875000 | 0.7089 | 0.7031260 | 0.7031260 |
| 20 | 512 | 1.51875000 | 1.2237 | 1.2102064 | 1.2102064 |
| 40 | 1024 | 1.51640625 | 1.8700 | 1.8678693 | 1.8678693 |
| 80 | 2048 | 1.51640625 | 1.9349 | 1.9349293 | 1.9349293 |

For these four rows the largest absolute change from aligning the time is $1.35\times 10^{-2}$. The largest further change from the initialization and background derivatives together is $4.56\times 10^{-9}$.

The displayed two-decimal endpoints in the original table give $1.93/0.71\simeq2.72$. The original JSON gives $1.9349/0.7089\simeq2.7294$. The revised factor is **$2.7519$**. A constant multiple of $K^{1/4}$ would instead give $(80/10)^{1/4}\simeq1.6818$. Even within the revised data the last doubling changes $R_*$ by a factor of only $1.0359$. In addition, $\delta\rho$ at $k_y=0$ belongs to Polarization I, whereas (7.1) describes Polarization II. The input fluxes themselves depend on $K$ through $h=g/K$. These ratios for individual normalized inputs give no operator norm. We infer no power law for $\delta\rho$ or for the three sampled `db1` frequencies.

**Resolution check.** At $K=80$ in `dd1` we separate a change of spatial resolution from a change of time step by evaluating all rows at the same $t^*$.

| $N$ | $\Delta t$ | $R_*$ | $c(t^*)$ |
|---|---:|---:|---:|
| 1024 | 0.0011718750 | 1.934929282 | 9.05e-07 |
| 2048 | 0.0011718750 | 1.934929282 | 9.05e-07 |
| 2048 | 0.0005859375 | 1.934853927 | 5.68e-08 |

Doubling $N$ at fixed $\Delta t$ changes $R_*$ by less than $10^{-10}$. Halving $\Delta t$ at fixed $N=2048$ changes it by about $7.54\times 10^{-5}$.

Halving $\Delta t$ on **all four** main spatial grids gives $R_*=0.703126,1.210210,1.867870,1.934854$ for $K=10,20,40,80$. The endpoint factor changes from $2.75190$ to $2.75179$. This check uses the same contact time and initialization for each pair of runs.

These differences measure sensitivity to discretization. We have no certified bound for the PDE discretization error. Extra snapshots and component residuals are in [verification_data.json](verification_data.json). At $t=2.40$ some `dd1` amplitudes are large, but their asymptotic behavior as $K\to\infty$ is undetermined.

---

## 9. What remains open for PC-001618

1. **Nonlinear estimate in the stated topology.** Theorem 5(3d) gives only the classical Bessel / generalized Tricomi ($m=2$) scaling for the model ODE. The separate estimate (7.8) is a lower bound only and obstructs an equal-order spatial $H^4$ estimate including $\delta\beta_1$ on one special plane background with simultaneous contact on an interval, yielding no conclusion for $\delta U$ alone. For the profiles of Section 8 the $K$ dependence of the PDE at $t^*$ is only a finite-frequency observation. The experiments do not decide the uniform $H^4$ estimate on those backgrounds. In the nonlinear problem the coefficient of $\bar\xi_z^2$ in the positive spatial part of (5.9) is $\bar Q^{zz}=\tilde\tau^2+\tilde B_3^2+\tilde D_3^2$. Its small-value region moves with the solution. The full metric coefficient is $\bar G^{zz}=\bar Q^{zz}-v_3^2$. We lack estimates from constrained $H^4_1$ data up to contact or to a time from which crossing can be forced.
2. **Crossing hypotheses.** Section 6 gives the near-contact signs in the original frame for $v_1^*=0$, or relative signs in a frame translating at $v_1^*$. For an isolated plane contact, the sign intervals have sufficient width at $t_0$ when $s$ is small. We have no derivation of the full criterion, including the tangential-gradient and graph bounds, from an $H^4_1$ neighborhood. The normal in (6.2) is fixed. Allowing it to depend on spacetime would introduce derivatives of the normal.
3. **Behavior beyond first contact.** Section 8.4 shows large amplitudes in some `dd1` runs at $t=2.40$. Their high-frequency asymptotics are undetermined. Evolving the regularized linearized equations beyond $X_m=0$ gives no classical Eulerian continuation.
4. **Constraint propagation.** Theorem 3(6) assumes the algebraic and divergence constraints throughout the interval. The Eulerian linearized calculation in the proof of (7.8) uses $X_m>0$ on each regular slab. A nonlinear iteration in the partial-Lagrangian equations would need to ensure the constraints there.
5. **Localization.** Theorem 1(4) gives $T_{\max}\le t^*$. We have no lower bound preventing earlier breakdown in the cutoff region. Equality is unnecessary for finite lifetime of the reference datum. The missing statement is finite lifetime for **every** datum in some constrained $H^4_1$ neighborhood.
