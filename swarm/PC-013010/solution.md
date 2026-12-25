# Homogeneous Cone Obstruction for Toric ALF Gravitational Instantons: General Nonexistence Theorem, Certified Exclusion Through Eight Turning Points, and Ten-Turning-Point Counterexamples to the Converse

## 1. Overview, Scope, and Exact Statements

### 1.1 Setting and assumptions

Throughout, a *gravitational instanton* is a smooth, connected, complete, noncompact, oriented Ricci-flat Riemannian four-manifold $(M, g)$ with quadratic curvature decay $|\mathrm{Rm}_g| = O(\mathfrak{r}^{-2})$, where $\mathfrak{r}$ is distance from a base point (equivalently finite curvature energy $\int_M |\mathrm{Rm}_g|^2\,d\mathrm{vol}_g < \infty$ in the toric setting). It is *toric* if it carries an effective isometric action of $T^2$. We assume throughout that:

1. $M$ is **simply connected** (which implies all stabilizers are connected by [ADN2, Lemma 2.1] and ensures global Weyl coordinates by [ADN1, Lemma 3.5]),
2. the $T^2$-action has **finitely many fixed points**, $n \ge 2$ of them, and
3. the end of $(M, g)$ is **ALF** in the finite-cover sense of [LS2, Appendix A], [ADN1, Definition 2.10], and [Aks, Appendix B] (i.e., the two semi-infinite rod vectors $v_0, v_n$ are linearly independent, so the end is modeled up to a finite cover on Taub–NUT, with cross-section a lens space $S^3/\mathbb{Z}_{|\det(v_0,v_n)|}$ and a primitive bounded circle $f_\infty$ at infinity whose action may have exceptional orbits).

A metric $(M, g)$ is *non-hyperkähler* if it is hyperkähler for neither orientation of $M$. By [LS2, Lemma A.20], every finite rod sphere of a non-hyperkähler simply connected toric gravitational instanton has self-intersection $d_j \in \{-1, 0, 1\}$, and by [ADN2, Theorem A], $n \ge 4$.

### 1.2 Relation to the frontier literature and what is new

In [Aks, Appendix B] (arXiv:2611.03750, November 2026), Aksteiner enumerated all 65 admissible ternary ALF rod-word classes with $4 \le n \le 8$ turning points, found interval-certified isolated regular balance roots for 49 words (52 rows in `Table tab:ALF-points` — 24 `ALF^-` and 28 `ALF^+` in the ADN sign convention, whose $M$-reversals give `ALF^-`, all having negative homogeneous invariant $\mu(W) < 0$), and listed 16 remaining candidate words (`Table tab:ALF-other`: `ALF6-003` through `ALF8-029`, all having certified positive homogeneous invariant $\mu(W) > 0$). Aksteiner states explicitly three times ([Aks, Appendix B, pp. 42–44]) that *"the general implication from the homogeneous sign to finite ALF balance remains open"*, and notes that his 16 positive-invariant words are not certified nonexistence statements and that his 52 roots are certified locally isolated rather than globally unique. Meanwhile, [ADN2, Section 7] (arXiv:2611.05333) announces unpublished work in preparation (`[ADNprep]`, not on arXiv as of 25 December 2026) proving convexity for general $n$ and treating the 52 instantons and 16 exclusions via interval arithmetic.

This work resolves **both directions** of the open implication in [Aks, Appendix B] unconditionally and self-containedly (without relying on unpublished `[ADNprep]`):

- **Theorem A (General-$(n, r)$ dictionary, local invertibility, and strict convexity of the ALF cone potential).** Extends [ADN2, Appendix B] from $(n, r) = (4, 2)$ to all $n \ge 2$, all reduced degree indices $1 \le r \le n-1$, and all $\alpha \in (0, \infty]$ (including $\alpha = \infty$, the homogeneous/ALE limit $\varsigma = 1/\alpha = 0$, and including rods parallel to the asymptotic circle where $x_j = 0$). Yields a global real-analytic diffeomorphism from positive normalized weights $\mathcal{A}$ onto the open convex cell $C_r$ for every $\varsigma \in [0, \infty)$, strict convexity of the ALF cone potential $\mathfrak{F}_\alpha : \mathbb{R}^{n-1}_{>0} \to \mathbb{R}$ with $\nabla \mathfrak{F}_\alpha = \mathfrak{b}(\cdot, \alpha)$, scaling invariance $\mathfrak{b}(cL, c\alpha) = \mathfrak{b}(L, \alpha)$, and **global uniqueness** (up to scale) for fixed rod word, degree index $r$, and asymptotic parameter $\alpha$.
- **Theorem B (Unconditional homogeneous-sign nonexistence theorem — settles the forward direction of [Aks, Appendix B] for all $n, r$).** For every $n \ge 2$, every $1 \le r \le n-1$, every admissible nonparallel rod word $W$ of degree index $r$, every $L \in \mathbb{R}^{n-1}_{>0}$, and every $\alpha > 0$,
  $$L \cdot \mathfrak{b}(L, \alpha) > \Psi_{W,r}(L) \ge \mu(W, r) \sum_{j=1}^{n-1} L_j,$$
  where $\Psi_{W,r}(L) = L \cdot \mathfrak{b}^{\mathrm{hom}}(L)$ is the homogeneous (ALE) cone potential and $\mu(W,r) = \inf_{L>0,\,\sum L_j = 1} \Psi_{W,r}(L)$. Consequently:
  1. If $\mu(W, r) \ge 0$ (including $\mu(W, r) = 0$), **no smooth simply connected toric $\mathrm{ALF}^-$ gravitational instanton exists with chain $W$ and degree index $r$**, at any scale.
  2. (Positive-trial form, independent of $\mu$ optimization and properness) If there exists a single positive, separated, direction-matched homogeneous configuration $(L_0, a_0)$ for $(W, r)$ with $b_j^{\mathrm{hom}}(L_0) \ge 0$ for all $j$ and $b^{\mathrm{hom}}(L_0) \ne 0$, then no $\mathrm{ALF}^-$ instanton exists with $(W, r)$, and every positive direction-matched ALF configuration $(L, \alpha)$ obeys the uniform lower bound
     $$\max_{1 \le j \le n-1} |\mathfrak{b}_j(L, \alpha)| \ge \min_{1 \le j \le n-1} b_j^{\mathrm{hom}}(L_0).$$
  3. (Proper-block boundary obstruction) If a word $W$ contains a proper consecutive nonparallel block whose collapsed limit yields a positive, separated background matching all surviving rods and having invertible surviving direction Jacobian, with cluster error $c_* > 0$, then no $\mathrm{ALF}^-$ instanton exists with $(W, r)$, with an explicit pointwise lower bound on $\max_j |\mathfrak{b}_j(L, \alpha)|$.
- **Theorem C (Certified nonexistence for all 16 open words in [Aks, Table `tab:ALF-other`], and unconditional ALF census completion for $4 \le n \le 8$).** Using exact integer enumeration and outward-rounded `mpmath.iv` Krawczyk interval certificates (14 interior common-cone roots and 2 positive fixed-node rational trial configurations for the boundary-minimization words `ALF8-009` and `ALF8-014`, plus explicit certification of all 16 orientation-reversed $-W^R$ counterparts), Theorem B(2) proves unconditionally that **none of the 16 words in [Aks, Table `tab:ALF-other`] admits a smooth simply connected toric ALF gravitational instanton** in either orientation of $M$ or $T^2$, at any scale. Combined with the 52 interval-certified isolated roots in [Aks, Table `tab:ALF-points`] and the global uniqueness from Theorem A, this determines the classification of non-hyperkähler simply connected toric ALF gravitational instantons with $4 \le n \le 8$ turning points (up to the exhaustiveness and 52 existence certificates imported from [Aks]).
- **Theorem D (Disproof of the converse: two ten-turning-point ALF words with $\mu(W) \le -\log 2 < 0$ carrying no ALF instanton).** Let
  $$W_1 = (E, -1, C) = (-1, 0, -1, 1, -1, -1, -1, 1, -1), \qquad W_2' = (-E^R, 0, C) = (1, -1, 1, 0, 1, 0, -1, 1, -1),$$
  where $E = (-1, 0, -1, 1, -1)$ is the six-nut word `ALF6-003` and $C = (-1, 1, -1)$ is the four-nut word `ALF4-001` (in Aksteiner's sign convention). Both $W_1$ and $W_2'$ are fully admissible 10-turning-point ternary ALF words satisfying all block determinant bounds, nonparallel exteriors, strict angular bounds $|x_j| \le \frac{1}{2} < 1$, and unique $\mathrm{ALF}^-$ degree index ($k = 4, h = 2, \beta = -\frac{1}{2}, f_\infty = (-1,2), \tau = -1, \det Q = -4$ for $W_1$; $k = 5, h = 0, \beta = +\frac{1}{2}, f_\infty = (-1,-2), \tau = +1, \det Q = +4$ for $W_2'$). Both are non-spin, distinct as plumbed four-manifolds (even up to orientation reversal), and have diamond invariant $D(W_1) = D(W_2') = 2$, so $\mu(W_1, 4) \le -\log 2 < 0$ and $\mu(W_2', 5) \le -\log 2 < 0$ (further confirmed by explicit positive uniform-node homogeneous models with $\Psi/\sum L \le -0.2587$ and $\le -0.2801$). Yet by Theorem B(3) and `mpmath.iv` Krawczyk certification of their collapsed-cluster backgrounds and block-triangular $9 \times 9$ Jacobians, **neither $W_1$ nor $W_2'$ carries a smooth simply connected toric ALF gravitational instanton** in either orientation of $M$ or $T^2$, at any scale. Thus $\mu(W, r) < 0$ does **not** in general imply ALF existence.

*Scope note on what is NOT claimed:* We do not prove that $\mu(W, r) < 0$ *together with* $\mu(C) < 0$ for all proper nonparallel blocks $C$ suffices for ALF existence (the analogue of [Aks, Theorem 5.2] without comparison hypotheses remains open). We do not treat non-simply-connected ALF manifolds, infinitely many fixed points, AF endpoint degenerations as $\beta \to \partial I_W$, or the toric Bando–Kasue–Nakajima conjecture for $|\Gamma| \notin \{1,2,3,4,6\}$. In Theorem C, the 52 positive realizations for $4 \le n \le 8$ are cited from [Aks, Table `tab:ALF-points`], not independently re-certified here.

---

## 2. Conventions and Dictionary Across Sources

We fix Aksteiner's integer rod-word convention [Aks, eq. (4.3)] so that every word identifier matches [Aks, Appendix B] verbatim:

- A word $W = (d_1, \dots, d_{n-1}) \in \mathbb{Z}^{n-1}$ defines primitive lattice vectors $v_0, \dots, v_n \in \mathbb{Z}^2$ by
  $$v_0 = (1, 0), \qquad v_1 = (0, 1), \qquad v_{j+1} = -v_{j-1} - d_j v_j \quad (1 \le j \le n-1),$$
  so $\det(v_{j-1}, v_j) = 1$ for all $1 \le j \le n$, and $d_j$ is the self-intersection number of the sphere $S_j$ over the $j$-th finite rod. (In [ADN2], the chain is $\kappa_j = -d_j$, with $v_{j+1} + v_{j-1} = \kappa_j v_j$ in a negatively oriented basis; for instance, `ALF4-001` is $\kappa = (-1, 1, -1)$ in [ADN2] and $d = (1, -1, 1)$ in $\mathrm{ALF}^-$ here.)
- Write $v_n = (p_n, q_n)$ with $q_n \ne 0$ (ALF end). For a degree index $r \in \{1, \dots, n-1\}$, set $\sigma = (-1)^r$. Define the unique linear map $F_\alpha : \mathbb{R}^2 \to \mathbb{R}^2$ ($\alpha > 0$) by
  $$F_\alpha(v_0) = \bigl(1, \tfrac{\alpha}{2}\bigr), \qquad F_\alpha(v_n) = \sigma\bigl(1, -\tfrac{\alpha}{2}\bigr).$$
  Explicitly, writing $v_j = (p_j, q_j)$ and $\beta = (p_n - \sigma)/q_n$, $\beta' = (p_n + \sigma)/q_n$,
  $$\ell_j(\alpha) := F_\alpha(v_j) = \bigl(x_j,\; \tfrac{\alpha}{2} y_j\bigr), \qquad x_j = p_j - q_j \beta, \qquad y_j = p_j - q_j \beta',$$
  and $\tilde\ell_j := D_\alpha \ell_j(\alpha) = (x_j, y_j)$ (with $D_\alpha = \operatorname{diag}(1, 2/\alpha)$) is **independent of $\alpha$**, with $\tilde\ell_0 = (1, 1)$ and $\tilde\ell_n = \sigma(1, -1)$.
- Since $\det F_\alpha = -\sigma\alpha / q_n$ and $\det(v_{j-1}, v_j) = 1$, we have $\det(\ell_{j-1}(\alpha), \ell_j(\alpha)) < 0$ for all $j$ (clockwise turning, corresponding to $\mathrm{ALF}^-$ in [ADN1, Proposition 8.9 and Lemma 3.10]) if and only if $\sigma q_n > 0$. The case $\sigma q_n < 0$ is counter-clockwise ($\mathrm{ALF}^+$ in this orientation); reversing the orientation of $M$ replaces $(W, r, \mathrm{ALF}^+)$ by $(-W^R, n - r, \mathrm{ALF}^-)$, where $W^R = (d_{n-1}, \dots, d_1)$.
- Note on the cone-error sign convention: both [Aks, eq. (4.2) (`eq:cone-definition`)] and [ADN2, eq. (B.4), (B.45)] define the cone error as $\mathfrak{b}_j = \log(2\pi/\theta_j)$ (so the cone angle is $\theta_j = 2\pi e^{-\mathfrak{b}_j}$, and $\tilde v_j = \pm e^{\mathfrak{b}_j}\ell_j$). Thus $\mathfrak{b}_j > 0$ means $\theta_j < 2\pi$ (deficit). (In [ADN2, Section 7, item (iii)], the prose writes "$-\log c_*$ with $c_* \approx 1.094$, so that all cone angles are $2\pi c_*$" for the word `ALF6-003`; in the convention of [ADN2, (B.45)] and [Aks, `eq:exception-positive-error`], the multiplier is $\lambda_* \approx 1.09420876 > 1$, so the common cone error is $+\log\lambda_* \approx +0.09003151 > 0$ and the cone angles are $2\pi/\lambda_* < 2\pi$. Our `mpmath.iv` certificate reproduces $\lambda_* = 1.09420875801306906\ldots$ and $c_* = \log\lambda_* = 0.09003150664870304\ldots$ from [Aks, `eq:exception-positive-error`] (Appendix A.7) to all printed digits.)

---

## 3. Proof of Theorem A (General-$(n, r)$ Dictionary, Local Invertibility, and Strict Convexity)

Fix integers $n \ge 2$ and $1 \le r \le n-1$. Let $w = (w_1, \dots, w_n)$ satisfy $w_1 < \dots < w_n$, let $a = (a_1, \dots, a_n) \in \mathbb{R}^n_{>0}$, write $\omega = \sum_{k=1}^n a_k \delta_{w_k}$, and let $\gamma > 0$. For a signed measure $\tilde\omega$ on $w$ with moments $h_q(\tilde\omega) = \sum_{k=1}^n \tilde a_k w_k^q$, let $M_s(\tilde\omega) = (h_{i+l}(\tilde\omega))_{i,l=0}^{s-1}$ and $H_s(\tilde\omega) = \det M_s(\tilde\omega)$ ($H_0 = 1$). Let $\Sigma_r(\tilde\omega) = \det M_r^{(r)}(\tilde\omega)$, where $M_r^{(r)}(\tilde\omega)$ is obtained from $M_r(\tilde\omega)$ by replacing its last column $(h_{r-1}, \dots, h_{2r-2})^T$ with $(h_r, \dots, h_{2r-1})^T$. By Cauchy–Binet, $\Sigma_r(\tilde\omega) = \sum_{|S|=r} \tilde a_S \Delta_S^2 e_1(w_S)$ (since the Schur polynomial of $(1, 0, \dots, 0)$ is $e_1$). Put $\omega_{(j)} = \sum_{k=1}^n \varepsilon_k^{[j]} a_k \delta_{w_k}$ with $\varepsilon_k^{[j]} = -1$ for $k \le j$ and $+1$ for $k > j$, and put
$$H_{r+1}^{(\gamma)}(\tilde\omega) = H_{r+1}(\tilde\omega) - 2\gamma\Sigma_r(\tilde\omega) - \gamma^2 H_{r-1}(\tilde\omega).$$
Write $H_s = H_s(\omega)$, $\Sigma_r = \Sigma_r(\omega)$, and (as in [ADN1, (8.36)])
$$\alpha(\omega, \gamma) = \frac{2\bigl(H_{r+1} - \gamma^2 H_{r-1}\bigr)}{\gamma H_r} \iff H_{r-1}\gamma^2 + \frac{\alpha}{2} H_r \gamma - H_{r+1} = 0.$$
Since $1 \le r \le n-1$, the matrices $M_{r-1}, M_r, M_{r+1}$ are positive definite, so $H_{r-1}, H_r, H_{r+1} > 0$, and for every $\alpha \in \mathbb{R}$ there is a unique positive root $\gamma_\alpha(\omega) > 0$, real-analytic in $(w, a, \alpha)$. Define the normalized rod vectors ([ADN1, (8.42)])
$$\mathbf{n}_j(\omega, \gamma) = \Bigl(x_j,\; \frac{\hat Y_j}{\gamma H_r}\Bigr), \qquad x_j = \frac{H_r(\omega_{(j)})}{H_r}, \qquad \hat Y_j = H_{r+1}^{(\gamma)}(\omega_{(j)}) + 2\gamma\Sigma_r x_j, \qquad 0 \le j \le n,$$
and for $\alpha > 0$ put $\tilde{\mathbf{n}}_j(\omega, \alpha) := D_\alpha \mathbf{n}_j(\omega, \gamma_\alpha(\omega)) = (x_j, \tilde y_j)$. Note $\mathbf{n}_0 = (1, \frac{\alpha}{2})$, $\mathbf{n}_n = (-1)^r(1, -\frac{\alpha}{2})$, and $\det(\mathbf{n}_{j-1}, \mathbf{n}_j) < 0$ for $1 \le j \le n$ by [ADN1, Proposition 5.8(i)]. Setting $\varsigma = 1/\alpha$, the equation $2\varsigma H_{r-1}\gamma^2 + H_r\gamma - 2\varsigma H_{r+1} = 0$ defines $\gamma = 2\varsigma H_{r+1}/H_r + O(\varsigma^3)$ real-analytically near $\varsigma = 0$ (consistent with [ADN1, Proposition 9.8]), and
$$\tilde{\mathbf{n}}_j(\omega, 1/\varsigma) \xrightarrow{\varsigma \to 0^+} \tilde{\mathbf{n}}_j^{\mathrm{hom}}(\omega) := \Bigl(\frac{H_r(\omega_{(j)})}{H_r},\; \frac{H_{r+1}(\omega_{(j)})}{H_{r+1}}\Bigr),$$
which is the normalized ALE (homogeneous) family $(n, r)$ of [ADN1, (5.16)].

### Lemma A.1 (General-$(n, r)$ interpolation identities and Aksteiner dictionary)

Let $\mathsf{w}_b = (a_k^{1/2} w_k^b)_{k=1}^n \in \mathbb{R}^n$, $\mathsf{W} = [\mathsf{w}_0, \dots, \mathsf{w}_{r-1}] \in \mathbb{R}^{n \times r}$, $\mathsf{W}' = [\mathsf{W}, \mathsf{w}_r] \in \mathbb{R}^{n \times (r+1)}$, $\mathsf{Z} = \operatorname{diag}(w_1, \dots, w_n)$, and let $\mathbf{e}_0, \dots, \mathbf{e}_r$ be the standard basis of $\mathbb{R}^{r+1}$ (with $\mathbf{e}_0, \dots, \mathbf{e}_{r-1}$ for $\mathbb{R}^r$). Define
$$\Pi = \mathsf{W} M_r^{-1} \mathsf{W}^T, \quad T = 2\Pi - I, \quad \mathsf{a} = \mathsf{W} M_r^{-1}\mathbf{e}_{r-1}, \quad \mathsf{c} = (I - \Pi)\mathsf{w}_r,$$
$$\mathbf{u} = \gamma^{1/2}\mathsf{a} + \gamma^{-1/2}\mathsf{c}, \quad \mathbf{v} = \gamma^{1/2}\mathsf{a} - \gamma^{-1/2}\mathsf{c}, \quad \mathbf{q}_j = (-1)^j\bigl(\det T_j,\; 2\mathbf{v}_{[j]}^T\operatorname{adj}(T_j)\mathbf{v}_{[j]}\bigr),$$
where $T_j$ is the leading $j \times j$ block of $T$ and $\mathbf{v}_{[j]}$ consists of the first $j$ entries of $\mathbf{v}$ (with $\mathbf{q}_0 = (1, 0)$). Then:

1. $\Pi$ is the orthogonal projection onto $\mathcal{W} = \operatorname{range}(\mathsf{W})$ of dimension $r$, $\mathsf{a} \in \mathcal{W}$ satisfies $\mathsf{w}_b^T \mathsf{a} = \delta_{b, r-1}$ ($0 \le b \le r-1$), $\mathsf{c} \perp \mathcal{W}$, and
   $$\|\mathsf{a}\|^2 = \frac{H_{r-1}}{H_r}, \qquad \mathsf{w}_r^T\mathsf{a} = \frac{\Sigma_r}{H_r}, \qquad \|\mathsf{c}\|^2 = \mathsf{w}_r^T\mathsf{c} = \frac{H_{r+1}}{H_r}, \qquad \|\mathbf{v}\|^2 = \frac{H_{r+1} + \gamma^2 H_{r-1}}{\gamma H_r}.$$
2. $T$ is symmetric with $T^2 = I$, $T\mathbf{v} = \mathbf{u}$, $[\mathsf{Z}, T] = 2(\mathsf{c}\mathsf{a}^T - \mathsf{a}\mathsf{c}^T)$, and $[\mathsf{Z} + \mathbf{v}\mathbf{v}^T, T] = 0$.
3. (Dictionary) With $\alpha = \alpha(\omega, \gamma)$ and $B_\alpha = \begin{pmatrix} 1 & 0 \\ \alpha/2 & 1 \end{pmatrix}$, we have $-2\mathbf{u}^T\mathbf{v} = \alpha$ and $\mathbf{n}_j(\omega, \gamma) = B_\alpha \mathbf{q}_j$ for all $0 \le j \le n$.
4. (Invariance and scaling) Translating $w_k \mapsto w_k + \mu$ ($\mu \in \mathbb{R}$) leaves $\Pi, T, \mathbf{u}, \mathbf{v}, \alpha, \mathbf{n}_j$ invariant. Scaling $(\omega, \gamma) \mapsto (c\omega, c\gamma)$ ($c > 0$) leaves $\Pi, T, \mathbf{u}, \mathbf{v}, \alpha, \mathbf{n}_j$ invariant. Dilating $(w_k, \gamma) \mapsto (cw_k, c^{2r-1}\gamma)$ ($c > 0$) sends $(\alpha, \mathbf{n}_j) \mapsto (c\alpha, \operatorname{diag}(1, c)\mathbf{n}_j)$, hence leaves $\tilde{\mathbf{n}}_j$ invariant.

*Proof.* (1) Since $M_r = \mathsf{W}^T\mathsf{W}$ is positive definite, $\mathsf{W}$ has rank $r$ and $\Pi^2 = \Pi = \Pi^T$. From $\mathsf{W}^T\mathsf{a} = \mathbf{e}_{r-1}$, we get $\mathsf{w}_b^T\mathsf{a} = \delta_{b, r-1}$, $\|\mathsf{a}\|^2 = \mathbf{e}_{r-1}^T M_r^{-1}\mathbf{e}_{r-1} = H_{r-1}/H_r$ (the $(r-1,r-1)$-minor of $M_r$ is $H_{r-1}$), and $\mathsf{w}_r^T\mathsf{a} = \mathbf{e}_{r-1}^T M_r^{-1}(\mathsf{W}^T\mathsf{w}_r) = \Sigma_r/H_r$ by Cramer's rule. Since $\mathsf{c} = (I - \Pi)\mathsf{w}_r \perp \mathcal{W}$, $\|\mathsf{c}\|^2 = \mathsf{w}_r^T\mathsf{c} = h_{2r} - (\mathsf{W}^T\mathsf{w}_r)^T M_r^{-1}(\mathsf{W}^T\mathsf{w}_r)$, which is the Schur complement of $M_r$ in $M_{r+1}$, i.e., $H_{r+1}/H_r$. Orthogonality $\mathsf{a} \perp \mathsf{c}$ gives $\|\mathbf{v}\|^2 = \gamma\|\mathsf{a}\|^2 + \gamma^{-1}\|\mathsf{c}\|^2$ and $-2\mathbf{u}^T\mathbf{v} = 2(\gamma^{-1}\|\mathsf{c}\|^2 - \gamma\|\mathsf{a}\|^2) = \alpha$.

(2) $T^2 = 4\Pi^2 - 4\Pi + I = I$, $T\mathsf{a} = \mathsf{a}$, and $T\mathsf{c} = -\mathsf{c}$ give $T\mathbf{v} = \mathbf{u}$. For $x = \sum_{b=0}^{r-1} y_b \mathsf{w}_b \in \mathcal{W}$, $\mathsf{Z}x = \sum_{b=0}^{r-2} y_b \mathsf{w}_{b+1} + y_{r-1}\mathsf{w}_r$, so $(I - \Pi)\mathsf{Z}x = y_{r-1}\mathsf{c} = (\mathsf{a}^T x)\mathsf{c}$. Thus $(I - \Pi)\mathsf{Z}\Pi = \mathsf{c}\mathsf{a}^T$ and by transposition $\Pi\mathsf{Z}(I - \Pi) = \mathsf{a}\mathsf{c}^T$, giving $[\mathsf{Z}, T] = 2[\mathsf{Z}, \Pi] = 2(\mathsf{c}\mathsf{a}^T - \mathsf{a}\mathsf{c}^T)$. Since $[\mathbf{v}\mathbf{v}^T, T] = \mathbf{v}\mathbf{u}^T - \mathbf{u}\mathbf{v}^T = 2(\mathsf{a}\mathsf{c}^T - \mathsf{c}\mathsf{a}^T)$, we obtain $[\mathsf{Z} + \mathbf{v}\mathbf{v}^T, T] = 0$.

(3) With $E_j = \operatorname{diag}(\underbrace{1,\dots,1}_j, 0,\dots,0)$ and any symmetric $n \times n$ matrix $S$, comparing rows gives $\det(I - 2E_j S) = (-1)^j \det((2S - I)_j)$. Since $M_r(\omega_{(j)}) = \mathsf{W}^T(I - 2E_j)\mathsf{W}$, Sylvester's identity yields
$$x_j = \frac{\det(M_r - 2\mathsf{W}^T E_j \mathsf{W})}{\det M_r} = \det(I - 2E_j\Pi) = (-1)^j \det T_j.$$
For the second component, let $\Pi_{\mathbf{v}} = \Pi + \mathbf{v}\mathbf{v}^T$ (so $2\Pi_{\mathbf{v}} - I = T + 2\mathbf{v}\mathbf{v}^T$) and $\mathcal{W}' = \operatorname{range}(\mathsf{W}') = \mathcal{W} \oplus \mathbb{R}\mathsf{c}$, which has dimension $r + 1$ since $\det M_{r+1} = H_{r+1} > 0$. Set
$$\Pi_{\mathbf{v}}^+ = \Pi + \frac{\gamma}{\|\mathsf{c}\|^2}(\mathsf{a}\mathsf{c}^T + \mathsf{c}\mathsf{a}^T) + \frac{\gamma(1 + \gamma\|\mathsf{a}\|^2)}{\|\mathsf{c}\|^4}\mathsf{c}\mathsf{c}^T.$$
Using $\Pi\mathsf{a} = \mathsf{a}$, $\Pi\mathsf{c} = 0$, $\mathsf{a} \perp \mathsf{c}$, we compute $\mathbf{v}^T\Pi_{\mathbf{v}}^+ = -\gamma^{1/2}\|\mathsf{c}\|^{-2}\mathsf{c}^T$ and hence $\Pi_{\mathbf{v}}\Pi_{\mathbf{v}}^+ = \Pi + \|\mathsf{c}\|^{-2}\mathsf{c}\mathsf{c}^T = P_{\mathcal{W}'}$. Thus $\Pi_{\mathbf{v}}^+$ is the Moore–Penrose inverse of $\Pi_{\mathbf{v}}$ on $\mathcal{W}'$, and $\Gamma := \mathsf{W}'^T \Pi_{\mathbf{v}}^+ \mathsf{W}'$ is positive definite with $\Pi_{\mathbf{v}} = \mathsf{W}'\Gamma^{-1}\mathsf{W}'^T$. Using $\mathsf{W}'^T\mathsf{a} = \mathbf{e}_{r-1} + (\Sigma_r/H_r)\mathbf{e}_r$, $\mathsf{W}'^T\mathsf{c} = \|\mathsf{c}\|^2\mathbf{e}_r$, and $\mathsf{W}'^T\Pi\mathsf{W}' = M_{r+1} - \|\mathsf{c}\|^2\mathbf{e}_r\mathbf{e}_r^T$, we find
$$\Gamma = M_{r+1} + \gamma(\mathbf{e}_{r-1}\mathbf{e}_r^T + \mathbf{e}_r\mathbf{e}_{r-1}^T) + \varkappa\mathbf{e}_r\mathbf{e}_r^T, \qquad \varkappa = \gamma + \frac{2\gamma\Sigma_r}{H_r} + \gamma^2\|\mathsf{a}\|^2 - \|\mathsf{c}\|^2 = \gamma\Bigl(1 + \frac{2\Sigma_r}{H_r} - \frac{\alpha}{2}\Bigr).$$
In $\Gamma - 2\mathsf{W}'^T E_j \mathsf{W}' = M_{r+1}(\omega_{(j)}) + \gamma(\mathbf{e}_{r-1}\mathbf{e}_r^T + \mathbf{e}_r\mathbf{e}_{r-1}^T) + \varkappa\mathbf{e}_r\mathbf{e}_r^T$, expanding in the entries $(r-1, r), (r, r-1), (r, r)$ gives cofactors $-\Sigma_r(\omega_{(j)})$, $-\Sigma_r(\omega_{(j)})$, $+H_r(\omega_{(j)})$, and the $\gamma^2$ term has cofactor $-H_{r-1}(\omega_{(j)})$; hence
$$\det(\Gamma - 2\mathsf{W}'^T E_j \mathsf{W}') = H_{r+1}^{(\gamma)}(\omega_{(j)}) + \varkappa H_r(\omega_{(j)}).$$
At $j = 0$, $\det\Gamma = H_{r+1} - \gamma^2 H_{r-1} + \gamma(1 - \frac{\alpha}{2})H_r = \gamma H_r$. By Sylvester's identity and the matrix determinant lemma $\det(T_j + 2\mathbf{v}_{[j]}\mathbf{v}_{[j]}^T) = \det T_j + 2\mathbf{v}_{[j]}^T\operatorname{adj}(T_j)\mathbf{v}_{[j]}$,
$$(-1)^j\det\bigl((T + 2\mathbf{v}\mathbf{v}^T)_j\bigr) = \frac{\det(\Gamma - 2\mathsf{W}'^T E_j \mathsf{W}')}{\det\Gamma} = \frac{\hat Y_j}{\gamma H_r} + \Bigl(1 - \frac{\alpha}{2}\Bigr)x_j,$$
subtracting $x_j = (-1)^j\det T_j$ yields $(-1)^j 2\mathbf{v}_{[j]}^T\operatorname{adj}(T_j)\mathbf{v}_{[j]} = \hat Y_j/(\gamma H_r) - \frac{\alpha}{2} x_j$, which is $\mathbf{n}_j = B_\alpha\mathbf{q}_j$.

(4) Translation preserves $\mathcal{W}$, the conditions $\mathsf{w}_b^T\mathsf{a} = \delta_{b, r-1}$ ($b \le r-1$), and $(I-\Pi)\mathsf{w}_r$. Scaling $(\omega, \gamma) \mapsto (c\omega, c\gamma)$ sends $(\mathsf{w}_b, \mathsf{a}, \mathsf{c}) \mapsto (c^{1/2}\mathsf{w}_b, c^{-1/2}\mathsf{a}, c^{1/2}\mathsf{c})$. Dilation $(w_k, \gamma) \mapsto (cw_k, c^{2r-1}\gamma)$ sends $(\mathsf{w}_b, \mathsf{a}, \mathsf{c}) \mapsto (c^b\mathsf{w}_b, c^{-(r-1)}\mathsf{a}, c^r\mathsf{c})$, hence $(\mathbf{u}, \mathbf{v}) \mapsto c^{1/2}(\mathbf{u}, \mathbf{v})$, $\alpha \mapsto c\alpha$, $\mathbf{q}_j \mapsto \operatorname{diag}(1, c)\mathbf{q}_j$, and since $B_{c\alpha}\operatorname{diag}(1, c) = \operatorname{diag}(1, c)B_\alpha$, we get $\mathbf{n}_j \mapsto \operatorname{diag}(1, c)\mathbf{n}_j$ and $\tilde{\mathbf{n}}_j = D_\alpha\mathbf{n}_j$ is unchanged. $\square$

*(Numerical cross-check: `verify_all.py` Part 4 verifies all identities of Lemma A.1 for 10 pairs $(n, r) \in \{(4,1),(4,2),(4,3),(5,2),(6,2),(6,3),(7,3),(8,3),(8,4),(10,4)\}$ with maximum error $9.59 \times 10^{-13}$.)*

### Lemma A.2 (General-$(n, r)$ irreducibility)

Let $\Pi$ be the orthogonal projection onto $\mathcal{W} = \operatorname{span}(\mathsf{w}_0, \dots, \mathsf{w}_{r-1}) \subset \mathbb{R}^n$ with $1 \le r \le n-1$, $a_k > 0$, and distinct $w_1 < \dots < w_n$.

1. Every diagonal $n \times n$ matrix commuting with $\Pi$ is a scalar multiple of $I$.
2. If a differentiable variation with $\delta w = 0$ has $\delta\Pi = 0$, then $\delta a_k / a_k$ is independent of $k$.

*Proof.* (1) If a diagonal matrix with $\ge 2$ distinct entries commutes with $\Pi$, so does the coordinate projection onto a nonempty proper subset $J' \subset \{1, \dots, n\}$; let $J'' = \{1, \dots, n\}\setminus J'$. Then $\mathcal{W} = (\mathcal{W}\cap\mathbb{R}^{J'}) \oplus (\mathcal{W}\cap\mathbb{R}^{J''})$. An element $(a_k^{1/2} p(w_k))_k \in \mathcal{W}$ ($\deg p \le r-1$) vanishing on $J''$ has $p$ divisible by $\prod_{l \in J''}(x - w_l)$, so $\dim(\mathcal{W}\cap\mathbb{R}^{J'}) = \max(0, r - |J''|)$. Since $|J'| + |J''| = n$ and $1 \le r \le n-1$: if $|J'|, |J''| < r$, the sum is $2r - n < r$; if one is $\ge r$ and the other $< r$, the sum is $< r$; if both are $\ge r$, the sum is $0 < r$. Contradiction.

(2) Put $\upsilon_k = \delta a_k/(2a_k)$, so $\delta\mathsf{w}_b = \operatorname{diag}(\upsilon_k)\mathsf{w}_b$. Differentiating $\Pi\mathsf{w}_b = \mathsf{w}_b$ gives $(I - \Pi)\delta\mathsf{w}_b = \delta\Pi\,\mathsf{w}_b = 0$ for all $0 \le b \le r-1$. Hence there exist polynomials $p_0, \dots, p_{r-1}$ of degree $\le r-1$ such that $\upsilon_k w_k^b = p_b(w_k)$ for all $k$. Thus $p_0(x)x^b - p_b(x)$ has $n$ distinct zeros. Starting from $b = 1$: $\deg(p_0(x)x - p_1(x)) \le r < n$ forces $p_0(x)x \equiv p_1(x)$, hence $\deg p_0 \le r-2$. Inductively, $\deg p_0 \le r-1-b$ forces $\deg(p_0(x)x^b - p_b(x)) \le r-1 < n$, so $p_0(x)x^b \equiv p_b(x)$ and $\deg p_0 \le r-1-(b+1)$. Setting $b = r-1$ gives $\deg p_0 \le 0$, so $p_0$, hence $\upsilon_k = p_0(w_k)$, is constant. $\square$

### Lemma A.3 (Pencil transport, first law, and sum of squares for $\alpha > 0$ and $\varsigma = 0$)

The transport lemma [ADN2, Lemma B.3] and pencil transport lemma [ADN2, Lemma B.4] hold verbatim for $n \times n$ matrices (replacing $4$ by $n$): if $T$ is a real symmetric $n \times n$ matrix, $\mathbf{x} \in \mathbb{R}^n$, $T^\lambda = T + 2\lambda\mathbf{x}\mathbf{x}^T$, $m_j(\lambda) = \det T_j^\lambda$, $\hat m_j = (m_j(0), m_j(1))$, and $\det(\hat m_{j-1}, \hat m_j) \ne 0$ for $1 \le j \le n$, then along any differentiable variation $(T(s), \mathbf{x}(s))$ preserving all lines $[\hat m_j]$ to first order, there is a unique lower triangular $n \times n$ matrix $\mathcal{K}$ with
$$\delta T = \mathcal{K}T + T\mathcal{K}^T, \qquad \delta\mathbf{x} = \mathcal{K}\mathbf{x},$$
and it satisfies $\delta m_j(\lambda) = 2\operatorname{tr}(\mathcal{K}_j)\,m_j(\lambda)$ for all $0 \le j \le n$ and all $\lambda \in \mathbb{R}$, where $\mathcal{K}_j$ is the leading $j \times j$ block.

Applying this to our two regimes (putting $Q = \mathcal{K} + \mathcal{K}^T$ and $L_j = w_{j+1} - w_j$):

1. **(ALF regime, $\alpha > 0$ constant).** Set $\mathbf{x} = \mathbf{v}$. Since $\mathbf{n}_j = B_\alpha \mathbf{q}_j$ with $B_\alpha$ constant and $\det B_\alpha = 1$, we have $\det(\hat m_{j-1}, \hat m_j) = -\det(\mathbf{n}_{j-1}, \mathbf{n}_j) > 0$ for all $1 \le j \le n$. Along a variation with constant $\alpha$ preserving $[\mathbf{n}_j]$ for $1 \le j \le n-1$ (and $[\mathbf{n}_n]$ automatically since $\mathbf{n}_n$ is constant), the exact proof of [ADN2, Lemmas B.5–B.6] (replacing $4$ by $n$) yields $QT + TQ = 0$, $\operatorname{tr}\mathcal{K} = 0$, $\delta\mathbf{n}_j = 2\operatorname{tr}(\mathcal{K}_j)\mathbf{n}_j$, and
   $$\sum_{j=1}^{n-1} L_j \cdot 2\operatorname{tr}(\mathcal{K}_j) = \delta\|\mathbf{v}\|^2, \qquad \sum_{j=1}^{n-1} \delta L_j \cdot 2\operatorname{tr}(\mathcal{K}_j) = \sum_{i > l} (w_i - w_l)\mathcal{K}_{il}^2 + \|Q\mathbf{v}\|^2.$$
2. **(Homogeneous/ALE regime, $\varsigma = 0$).** Let $P_r = \Pi$, $P_{r+1} = \mathsf{W}' M_{r+1}^{-1}\mathsf{W}'^T = P_r + \mathbf{q}\mathbf{q}^T$ with $\mathbf{q} = \mathsf{c}/\|\mathsf{c}\|$ ($\|\mathbf{q}\| = 1$), $T_- = 2P_r - I$, and $T_+ = 2P_{r+1} - I = T_- + 2\mathbf{q}\mathbf{q}^T$. By Sylvester's identity, $\tilde{\mathbf{n}}_j^{\mathrm{hom}}(\omega) = (-1)^j(\det T_{-,j}, \det T_{+,j}) = (-1)^j\hat m_j$ (for $T = T_-$, $\mathbf{x} = \mathbf{q}$), and $\det(\hat m_{j-1}, \hat m_j) = -\det(\tilde{\mathbf{n}}_{j-1}^{\mathrm{hom}}, \tilde{\mathbf{n}}_j^{\mathrm{hom}}) > 0$ by [ADN1, Proposition 5.3]. Along a variation preserving $[\tilde{\mathbf{n}}_j^{\mathrm{hom}}]$ for $1 \le j \le n$, pencil transport yields a unique lower triangular $\mathcal{K}$ with $\delta T_\pm = \mathcal{K}T_\pm + T_\pm\mathcal{K}^T$, $\delta\mathbf{q} = \mathcal{K}\mathbf{q}$, and $\delta\tilde{\mathbf{n}}_j^{\mathrm{hom}} = 2\operatorname{tr}(\mathcal{K}_j)\tilde{\mathbf{n}}_j^{\mathrm{hom}}$. Differentiating $T_\pm^2 = I$ gives $QT_\pm + T_\pm Q = 0$ and $\operatorname{tr}\mathcal{K} = 0$; differentiating $\|\mathbf{q}\|^2 = 1$ gives $\mathbf{q}^T Q\mathbf{q} = 0$. Subtracting $QT_- + T_-Q = 0$ from $QT_+ + T_+Q = 0$ yields $Q\mathbf{q}\mathbf{q}^T + \mathbf{q}\mathbf{q}^T Q = 0$; applying this to $\mathbf{q}$ gives **$Q\mathbf{q} = 0$**. Consequently,
   $$Q = P_r Q(I - P_r) + (I - P_r)QP_r = P_r Q(I - P_{r+1}) + (I - P_{r+1})QP_r.$$
   Since multiplication by $z$ sends polynomials of degree $< r$ into polynomials of degree $< r + 1$, we have $P_r\mathsf{Z}(I - P_{r+1}) = 0$. Therefore:
   - $\operatorname{tr}(\mathsf{Z}Q) = 2\operatorname{tr}\bigl(P_r\mathsf{Z}(I - P_{r+1})Q\bigr) = 0$, so by summation by parts ([ADN2, (B.36)]), $\sum_{j=1}^{n-1} L_j \cdot 2\operatorname{tr}(\mathcal{K}_j) = -\operatorname{tr}(\mathsf{Z}Q) = 0$.
   - Writing $\delta P_s = \frac{1}{2}(\mathcal{K}T_s + T_s\mathcal{K}^T) = \mathcal{K}P_s + P_s\mathcal{K}^T - \frac{1}{2}Q$ ($s \in \{r, r+1\}$) and differentiating $P_r\mathsf{Z}(I - P_{r+1}) = 0$, then multiplying on the left by $P_r$ and on the right by $(I - P_{r+1})$ (using $P_r\mathsf{Z}(I - P_{r+1}) = 0$), yields
     $$P_r\bigl(\delta\mathsf{Z} + \tfrac{1}{2}[\mathcal{K}^T - \mathcal{K},\, \mathsf{Z}]\bigr)(I - P_{r+1}) = 0.$$
     Since $\mathcal{S} := \delta\mathsf{Z} + \frac{1}{2}[\mathcal{K}^T - \mathcal{K}, \mathsf{Z}]$ is symmetric, taking the trace with $Q = P_r Q(I - P_{r+1}) + (I - P_{r+1})QP_r$ gives
     $$0 = \operatorname{tr}(\mathcal{S}Q) = \operatorname{tr}(\delta\mathsf{Z}\,Q) + \tfrac{1}{2}\operatorname{tr}([\mathcal{K}^T - \mathcal{K}, \mathsf{Z}]Q) = \operatorname{tr}(\delta\mathsf{Z}\,Q) + \operatorname{tr}([\mathsf{Z}, \mathcal{K}]Q),$$
     using $\operatorname{tr}([\mathcal{K}^T, \mathsf{Z}]Q) = \operatorname{tr}(Q[\mathsf{Z}, \mathcal{K}])$. Expanding $\operatorname{tr}([\mathsf{Z}, \mathcal{K}]Q) = \operatorname{tr}(\mathsf{Z}\mathcal{K}\mathcal{K}^T - \mathcal{K}\mathsf{Z}\mathcal{K}^T) = \sum_{i>l}(w_i - w_l)\mathcal{K}_{il}^2$ (as $\mathcal{K}$ is lower triangular) and applying summation by parts yields
     $$\sum_{j=1}^{n-1} L_j \cdot 2\operatorname{tr}(\mathcal{K}_j) = 0, \qquad \sum_{j=1}^{n-1} \delta L_j \cdot 2\operatorname{tr}(\mathcal{K}_j) = \sum_{i > l}(w_i - w_l)\mathcal{K}_{il}^2 \ge 0. \qquad \square$$

### Proof of Theorem A (Local invertibility, diffeomorphism onto $C_r$, strict convexity, and uniqueness)

Let $\mathcal{A} = \{a \in \mathbb{R}^n_{>0} : a_1 = 1\}$ and let $C_r = \{(s_1, \dots, s_n) \in (0, \pi)^n : \sum_j s_j = (r + \frac{1}{2})\pi\}$ be the open convex cell of [ADN1, (3.11)]. For fixed $w_1 < \dots < w_n$ and $\varsigma \in [0, \infty)$, let $\Psi_w(\cdot, \varsigma) : \mathcal{A} \to C_r$ send $a$ to the clockwise steps of $\tilde{\mathbf{n}}_j(\omega_a, 1/\varsigma)$ (or $\tilde{\mathbf{n}}_j^{\mathrm{hom}}(\omega_a)$ at $\varsigma = 0$).

1. **Local invertibility for every $\varsigma \in [0, \infty)$.** If $\dot a \in \ker d_a\Psi_w(\cdot, \varsigma)$, then $\delta w = 0$, $\delta a_1 = 0$, and all lines $[\tilde{\mathbf{n}}_j]$ are preserved to first order. By Lemma A.3, $\sum_{i>l}(w_i - w_l)\mathcal{K}_{il}^2 = 0$ (plus $\|Q\mathbf{v}\|^2 = 0$ when $\varsigma > 0$). Since $w_i > w_l$ for $i > l$, $\mathcal{K}$ is diagonal, so $Q = 2\mathcal{K}$, hence $\delta T = \mathcal{K}T + T\mathcal{K} = 0$ (for $\varsigma > 0$) or $\delta T_- = 0$ (for $\varsigma = 0$). Either way $\delta\Pi = 0$, so by Lemma A.2(2) $\delta a_k/a_k$ is independent of $k$; since $\delta a_1 = 0$, we obtain $\dot a = 0$. As $\dim\mathcal{A} = \dim C_r = n - 1$, $d_a\Psi_w(\cdot, \varsigma)$ is invertible everywhere.
2. **Global real-analytic diffeomorphism onto $C_r$.** Fix any $\alpha_0 > 0$. By [ADN1, Proposition 9.8], $\Psi_w : \mathcal{A} \times [0, 1/\alpha_0] \to C_r \times [0, 1/\alpha_0]$ is real-analytic and proper. By (1), for every $\varsigma \in [0, 1/\alpha_0]$ the slice map $\Psi_w(\cdot, \varsigma) : \mathcal{A} \to C_r$ is a proper local diffeomorphism from a connected manifold onto a simply connected convex open set, hence a global real-analytic diffeomorphism (covering-space theorem). Thus, for any fixed admissible rod vectors $\tilde\ell_0 = (1, 1), \tilde\ell_1, \dots, \tilde\ell_{n-1}, \tilde\ell_n = (-1)^r(1, -1)$ with $\det(\tilde\ell_{j-1}, \tilde\ell_j) < 0$ ($1 \le j \le n$) — whose clockwise steps lie in $C_r$ by [ADN1, Lemma 3.10(ii)] — there is a **unique** $a(L, \varsigma) \in \mathcal{A}$ matching all rod lines $[\tilde\ell_j]$ on $w(L) = (0, L_1, L_1 + L_2, \dots, \sum_{j=1}^{n-1} L_j)$, and $(L, \varsigma) \mapsto a(L, \varsigma)$ is **real-analytic on all of $\mathbb{R}^{n-1}_{>0} \times [0, \infty)$** by the real-analytic implicit function theorem.
3. **Sign property and cone errors.** Writing $\tilde{\mathbf{n}}_j = \lambda_j \tilde\ell_j$, we have $\lambda_0 = 1$ and $\lambda_{j-1}\lambda_j\det(\tilde\ell_{j-1}, \tilde\ell_j) = \det(\tilde{\mathbf{n}}_{j-1}, \tilde{\mathbf{n}}_j) < 0$, so $\lambda_j > 0$ for all $0 \le j \le n$ and $\lambda_n = 1$ (exact proof of [ADN2, Lemma B.1] for general $n$). Define $\mathfrak{b}_j(L, 1/\varsigma) := \log\lambda_j$ ($1 \le j \le n-1$), with $\mathfrak{b}_j^{\mathrm{hom}}(L) := \mathfrak{b}_j(L, \infty) = \lim_{\varsigma \to 0^+} \mathfrak{b}_j(L, 1/\varsigma)$. Then $\mathfrak{b}(L, 1/\varsigma)$ is real-analytic on $\mathbb{R}^{n-1}_{>0} \times [0, \infty)$, and by [ADN1, Propositions 8.7–8.9] and uniqueness of the canonical harmonic map (exact proof of [ADN2, Proposition B.2(ii)] with $H_r$ in place of $H_2$, $\mathfrak{c} = 1/(\gamma H_r^2)$), $\mathfrak{b}_j(L, \alpha) = \log(2\pi/\theta_j)$ are the exact cone errors of the canonical ALF$^-$ metric for $(L, \alpha)$. Notice that vanishing of $x_j = \tilde\ell_j^{(1)}$ (rods parallel to the asymptotic circle) causes no difficulty anywhere because pencil transport is used.
4. **Strict convexity of $\mathfrak{F}_\alpha$ and convexity of $\Psi_{W,r}$.** At fixed $\alpha > 0$, Lemma A.3(1) gives $\delta\mathfrak{b}_j = 2\operatorname{tr}(\mathcal{K}_j)$, $d_L(\sum_j L_j \mathfrak{b}_j - \|\mathbf{v}\|^2) = \sum_j \mathfrak{b}_j\,dL_j$ (so $D_L\mathfrak{b}$ is symmetric), and
   $$\dot L^T D_L\mathfrak{b}(L, \alpha)\,\dot L = \sum_{i>l}(w_i - w_l)\mathcal{K}_{il}^2 + \|Q\mathbf{v}\|^2 \ge 0.$$
   If the right-hand side vanishes, $\mathcal{K}$ is diagonal with $Q = 2\mathcal{K}$, $Q\mathbf{v} = 0$ (hence $\delta\mathbf{v} = \mathcal{K}\mathbf{v} = 0$), and $\delta T = \mathcal{K}T + T\mathcal{K} = 0$. Differentiating $[\mathsf{Z} + \mathbf{v}\mathbf{v}^T, T] = 0$ yields $[\delta\mathsf{Z}, T] = 0$, so by Lemma A.2(1) $\delta w_k$ is constant; as $w_1(L) = 0$, we get $\dot L = 0$. Hence $D_L\mathfrak{b}(L, \alpha) \succ 0$ everywhere on $\mathbb{R}^{n-1}_{>0}$, so $\mathfrak{b}(\cdot, \alpha) = \nabla\mathfrak{F}_\alpha$ for a strictly convex real-analytic potential $\mathfrak{F}_\alpha$ on $\mathbb{R}^{n-1}_{>0}$. Similarly, at $\varsigma = 0$, Lemma A.3(2) gives $\delta\mathfrak{b}_j^{\mathrm{hom}} = 2\operatorname{tr}(\mathcal{K}_j)$, $d_L\Psi_{W,r} = \sum_j \mathfrak{b}_j^{\mathrm{hom}}\,dL_j$ where $\Psi_{W,r}(L) := \sum_j L_j \mathfrak{b}_j^{\mathrm{hom}}(L)$, and $D_L^2\Psi_{W,r}(L) = D_L\mathfrak{b}^{\mathrm{hom}}(L) \succeq 0$.
5. **Scaling invariance and global uniqueness.** By Lemma A.1(4), dilating $w_k \mapsto c w_k$ and $\gamma \mapsto c^{2r-1}\gamma$ ($c > 0$) sends $\alpha \mapsto c\alpha$ and leaves $\tilde{\mathbf{n}}_j$ unchanged; hence $\mathfrak{b}(cL, c\alpha) = \mathfrak{b}(L, \alpha)$ for all $c > 0$, $L \in \mathbb{R}^{n-1}_{>0}$, $\alpha \in (0, \infty]$ (in particular $\Psi_{W,r}$ is positively homogeneous of degree $1$). If $(L, \alpha)$ and $(L', \alpha')$ are both balanced ($\mathfrak{b} = 0$), then setting $c = \alpha'/\alpha$ gives $\mathfrak{b}(cL, \alpha') = \mathfrak{b}(L, \alpha) = 0 = \mathfrak{b}(L', \alpha')$; strict convexity of $\mathfrak{F}_{\alpha'}$ forces $L' = cL$, so $(L', \alpha') = c(L, \alpha)$. By uniqueness of the canonical harmonic map with prescribed rod structure and asymptotic model ([ADN1, Lemma 3.1]), the two instantons are isometric up to scale. $\square$

---

## 4. Proof of Theorem B (General Homogeneous-Sign Obstruction and Proper-Block Obstruction)

### Theorem B (Main general theorem)

Let $W = (d_1, \dots, d_{n-1})$ ($n \ge 2$) have nonparallel outer vectors $v_0 = (1,0)$, $v_n = (p_n, q_n)$ ($q_n \ne 0$), and let $r \in \{1, \dots, n-1\}$ be the **degree index** of $(\tilde\ell_j)$ as in Section 2 (so $(-1)^r q_n > 0$ gives the $\mathrm{ALF}^-$ orientation, and the clockwise turning steps of $(\tilde\ell_j)$ sum to $(r + \frac{1}{2})\pi$, equivalently $\mathrm{sc}(X) = r$ and $\mathrm{sc}(Y) = r + 1$). Put $\mu(W, r) := \inf_{L \in \mathbb{R}^{n-1}_{>0},\, \sum_{j=1}^{n-1} L_j = 1} \Psi_{W,r}(L) \in [-\infty, +\infty)$.

1. **(Global monotonicity inequality.)** For every $L \in \mathbb{R}^{n-1}_{>0}$ and every $\alpha > 0$,
   $$L \cdot \mathfrak{b}(L, \alpha) > \Psi_{W,r}(L) \ge \mu(W, r) \sum_{j=1}^{n-1} L_j.$$
   In particular, if $\mu(W, r) \ge 0$ (including $\mu(W, r) = 0$), then $\mathfrak{b}(L, \alpha) \ne 0$ for all $(L, \alpha) \in \mathbb{R}^{n-1}_{>0} \times (0, \infty)$, so **no smooth simply connected toric $\mathrm{ALF}^-$ gravitational instanton exists with chain $W$ and degree index $r$**, at any scale.
2. **(Positive-trial uniform bound.)** If there exists a single $L_0 \in \mathbb{R}^{n-1}_{>0}$ with $\mathfrak{b}_j^{\mathrm{hom}}(L_0) \ge 0$ for all $1 \le j \le n-1$ and $\mathfrak{b}^{\mathrm{hom}}(L_0) \ne 0$, then no $\mathrm{ALF}^-$ instanton exists with $(W, r)$. Moreover, for every $(L, \alpha) \in \mathbb{R}^{n-1}_{>0} \times (0, \infty)$,
   $$\mathfrak{b}(L, \alpha) \cdot L \ge \mathfrak{b}^{\mathrm{hom}}(L_0) \cdot L, \qquad \max_{1 \le j \le n-1} |\mathfrak{b}_j(L, \alpha)| \ge \min_{1 \le j \le n-1} \mathfrak{b}_j^{\mathrm{hom}}(L_0).$$
   (Note: Part (2) avoids global properness at $\varsigma = 0$; it uses only the local implicit function theorem at $(L_0, a_0, \varsigma = 0)$ together with global existence and convexity of $\mathfrak{F}_\alpha$ on $\mathbb{R}^{n-1}_{>0}$ for $\alpha > 0$ from Theorem A(2)–(4) / [ADN1, Proposition 9.8].)
3. **(Diamond bound.)** Let $D(W) := \max_{1 \le j \le n-1} \max(|x_j|, |y_j|) = \max_{1 \le j \le n-1}\bigl(|\det(v_0, v_j)| + |\det(v_j, v_n)|\bigr)/|\det(v_0, v_n)|$. If $D(W) > 1$, then at any maximizer $j_*$ every $L \in \mathbb{R}^{n-1}_{>0}$ satisfies $\mathfrak{b}_{j_*}^{\mathrm{hom}}(L) \le -\log D(W) < 0$ (strictly $< -\log D(W)$ whenever $1 \le r \le n-2$), and $\mu(W, r) \le -\log D(W) < 0$.

*Proof.* (1) Fix $L \in \mathbb{R}^{n-1}_{>0}$ and $\alpha > 0$, and define $f(t) := \mathfrak{F}_\alpha(tL)$ for $t > 0$. By Theorem A, $f$ is real-analytic with $f'(t) = L \cdot \mathfrak{b}(tL, \alpha) = L \cdot \mathfrak{b}(L, \alpha/t)$ (by scaling invariance) and $f''(t) = L^T D_L\mathfrak{b}(tL, \alpha)\,L > 0$ for all $t > 0$. Since $(L, \varsigma) \mapsto \mathfrak{b}(L, 1/\varsigma)$ is continuous up to $\varsigma = 0$ (Theorem A(2)–(3)),
$$\lim_{t \to 0^+} f'(t) = \lim_{\varsigma \to 0^+} L \cdot \mathfrak{b}(L, 1/\varsigma) = L \cdot \mathfrak{b}^{\mathrm{hom}}(L) = \Psi_{W,r}(L).$$
Strict monotonicity of $f'$ gives $L \cdot \mathfrak{b}(L, \alpha) = f'(1) > \lim_{t \to 0^+} f'(t) = \Psi_{W,r}(L)$. By $1$-homogeneity of $\Psi_{W,r}$, $\Psi_{W,r}(L) \ge \mu(W, r)\sum_{j=1}^{n-1} L_j$. If $\mu(W, r) \ge 0$, then $L \cdot \mathfrak{b}(L, \alpha) > 0$, so $\mathfrak{b}(L, \alpha) \ne 0$. Any smooth simply connected toric $\mathrm{ALF}^-$ instanton with chain $W$ and degree index $r$ has positive soliton data $(w(L_*), \omega_*, \gamma_*)$ with $\alpha_* = \alpha(\omega_*, \gamma_*) > 0$ and $\mathfrak{b}(L_*, \alpha_*) = 0$ by [ADN1, Theorem 10.1] and Theorem A(3), a contradiction.

(2) For any fixed $(L, \alpha) \in \mathbb{R}^{n-1}_{>0} \times (0, \infty)$ and any $\varepsilon > 0$, put $q_\varepsilon := \varepsilon L_0$. By scaling invariance, $\mathfrak{b}(q_\varepsilon, \alpha) = \mathfrak{b}(L_0, \alpha/\varepsilon) \to \mathfrak{b}^{\mathrm{hom}}(L_0)$ componentwise as $\varepsilon \to 0^+$ (by the real-analytic implicit function theorem at $(L_0, a_0, \varsigma = 0)$, whose Jacobian is invertible by Theorem A(1)). By convexity of $\mathfrak{F}_\alpha$, gradient monotonicity gives
$$\bigl(\mathfrak{b}(q_\varepsilon, \alpha) - \mathfrak{b}(L, \alpha)\bigr) \cdot (q_\varepsilon - L) \ge 0.$$
Letting $\varepsilon \to 0^+$ yields $\bigl(\mathfrak{b}^{\mathrm{hom}}(L_0) - \mathfrak{b}(L, \alpha)\bigr) \cdot (-L) \ge 0$, i.e., $\mathfrak{b}(L, \alpha) \cdot L \ge \mathfrak{b}^{\mathrm{hom}}(L_0) \cdot L$. Hölder's inequality gives $\|\mathfrak{b}(L, \alpha)\|_\infty \|L\|_1 \ge \mathfrak{b}(L, \alpha) \cdot L \ge (\min_j \mathfrak{b}_j^{\mathrm{hom}}(L_0))\|L\|_1$. In particular, if $\mathfrak{b}^{\mathrm{hom}}(L_0) \ge 0$ and $\mathfrak{b}^{\mathrm{hom}}(L_0) \ne 0$, then $\mathfrak{b}^{\mathrm{hom}}(L_0) \cdot L > 0$ for every $L \in \mathbb{R}^{n-1}_{>0}$, so $\mathfrak{b}(L, \alpha) \ne 0$.

(3) Write $v_j = c_j v_0 + e_j v_n$; then $x_j = c_j + \sigma e_j$ and $y_j = c_j - \sigma e_j$, so $\max(|x_j|, |y_j|) = |c_j| + |e_j| = (|\det(v_0, v_j)| + |\det(v_j, v_n)|)/|\det(v_0, v_n)|$. For every positive measure $\omega$ on $n$ nodes and every $s \in \{1, \dots, n-1\}$, Heine's formula expresses $H_s(\omega_{(j)})/H_s(\omega)$ as a weighted average of $\pm 1$ with strictly positive weights $\Delta_S^2 \prod_{k \in S} a_k$ in which both signs occur (since $1 \le j \le n-1$ and $1 \le s \le n-1$); hence $|H_s(\omega_{(j)})/H_s(\omega)| < 1$ strictly. When $r = n-1$ and $s = r + 1 = n$, there is a single $n$-subset $S = \{1, \dots, n\}$, so $|H_n(\omega_{(j)})/H_n(\omega)| = |(-1)^j| = 1$. Therefore, for every $1 \le j \le n-1$ and every $L \in \mathbb{R}^{n-1}_{>0}$,
$$e^{\mathfrak{b}_j^{\mathrm{hom}}(L)} \max(|x_j|, |y_j|) = \max\Bigl(\Bigl|\frac{H_r(\omega_{(j)})}{H_r(\omega)}\Bigr|,\; \Bigl|\frac{H_{r+1}(\omega_{(j)})}{H_{r+1}(\omega)}\Bigr|\Bigr) \le 1,$$
with strict inequality $< 1$ whenever $1 \le r \le n-2$. Thus $\mathfrak{b}_j^{\mathrm{hom}}(L) \le -\log\max(|x_j|, |y_j|)$ (strict for $1 \le r \le n-2$), so $\mathfrak{b}_j^{\mathrm{hom}}(L)$ is uniformly bounded above for all $j$ (as $(x_j, y_j) \ne (0,0)$), and $\mathfrak{b}_{j_*}^{\mathrm{hom}}(L) \le -\log D(W)$. Letting $L_{j_*} = 1$ and $L_j = \delta \to 0^+$ for $j \ne j_*$ gives $\limsup_{\delta \to 0^+} \Psi_{W,r}(L)/\sum_j L_j \le -\log D(W)$, so $\mu(W, r) \le -\log D(W) < 0$. (Sharpness at $r = n - 1$: for Taub–bolt $W = (1)$ with $n = 2, r = 1, v_2 = (-1, -1), x_1 = 0, y_1 = -2, D = 2$, an admissible $\mathrm{ALF}^-$ word, one has $|H_2(\omega_{(1)})/H_2(\omega)| = 1$ and $\mathfrak{b}_1^{\mathrm{hom}}(L) = -\log 2 = -\log D(W)$ identically.) $\square$

### Corollary B.1 (Proper-block boundary gradient obstruction for ALF)

If for some $\alpha_{\mathrm{bg}} > 0$ there exists a family of positive, separated, direction-matched configurations $(q_\varepsilon, \alpha_{\mathrm{bg}})$ ($\varepsilon \in (0, \varepsilon_0)$) such that $q_\varepsilon \to q_0 \in \mathbb{R}^{n-1}_{\ge 0}$ and $\mathfrak{b}(q_\varepsilon, \alpha_{\mathrm{bg}}) \to g \in \mathbb{R}^{n-1}$ with $g \ge 0$, $g \ne 0$, and $g \cdot q_0 = 0$, then no smooth simply connected toric $\mathrm{ALF}^-$ gravitational instanton exists with $(W, r)$, and for every $(L, \alpha) \in \mathbb{R}^{n-1}_{>0} \times (0, \infty)$ (setting $L' := (\alpha_{\mathrm{bg}}/\alpha) L$),
$$\mathfrak{b}(L, \alpha) \cdot (L' - q_0) \ge g \cdot L' > 0, \qquad \max_{1 \le j \le n-1} |\mathfrak{b}_j(L, \alpha)| \ge \frac{g \cdot L'}{\|L' - q_0\|_1} > 0.$$

*Proof.* By scaling invariance, $\mathfrak{b}(L', \alpha_{\mathrm{bg}}) = \mathfrak{b}(L, \alpha)$. Gradient monotonicity of $\mathfrak{F}_{\alpha_{\mathrm{bg}}}$ gives $(\mathfrak{b}(q_\varepsilon, \alpha_{\mathrm{bg}}) - \mathfrak{b}(L', \alpha_{\mathrm{bg}})) \cdot (q_\varepsilon - L') \ge 0$. Letting $\varepsilon \to 0^+$ and using $g \cdot q_0 = 0$ gives $\mathfrak{b}(L', \alpha_{\mathrm{bg}}) \cdot (L' - q_0) \ge g \cdot L' > 0$; in particular $\mathfrak{b}(L, \alpha) = 0$ is impossible, and Hölder's inequality yields the quantitative bound. $\square$

*(Remark: Note that if $\mu(W, r) = 0$ is attained at a positive $L_0$, Theorem B(1) still excludes balance because $f''(t) > 0$ gives strict inequality $L_0 \cdot \mathfrak{b}(L_0, \alpha) > \Psi_{W,r}(L_0) = 0$.)*

---

## 5. Proof of Theorem C (Certified Exclusion of All 16 Words in [Aks, Table `tab:ALF-other`])

### 5.1 Exact census and all-orientations sector audit

Running exact integer arithmetic (`verify_all.py`, Part 1), we enumerate all ternary words $W \in \{-1, 0, 1\}^{n-1}$ for $4 \le n \le 8$ satisfying: (a) all block determinant bounds $|\det(v_a, v_b)| < b - a$ for $0 \le a < b \le n$, $b - a \ge 2$ (necessary for non-hyperkähler instantons by [Aks, Theorem 4.1] and [ADN2, eq. (7.2)]), (b) nonparallel exteriors $q_n \ne 0$, (c) strict angular bounds $|x_j| < 1$ for $1 \le j \le n-1$ at $\beta = (p_n - (-1)^k)/q_n$ for some $1 \le k \le n-1$, and (d) exact total turning (verified purely in integer arithmetic by counting sign changes of nonzero scaled $X_j, Y_j$: $\mathrm{sc}(X) = k$ and $\mathrm{sc}(Y) = k + 1$ for $\mathrm{ALF}^-$ where $(-1)^k q_n > 0$, or $\mathrm{sc}(Y) = k - 1$ for $\mathrm{ALF}^+$ where $(-1)^k q_n < 0$). Modulo $\{W, W^R, -W, -W^R\}$, the exact counts are:

| $n$ | Admissible candidate words | Certified in [Aks, Table `tab:ALF-points`] | Remaining (`tab:ALF-other`) | Excluded here |
|---|---|---|---|---|
| 4 | 1 | 1 | 0 | 0 |
| 5 | 2 | 2 | 0 | 0 |
| 6 | 6 | 5 | 1 | **1** |
| 7 | 16 | 11 | 5 | **5** |
| 8 | 40 | 30 | 10 | **10** |
| Total | **65** | **49** (52 rows: 24 `ALF^-`, 28 `ALF^+`) | **16** | **16** |

In [Aks, Table `tab:ALF-points`] (ADN sign convention), 24 rows are `ALF^-` and 28 rows are `ALF^+` (whose $M$-reversals yield `ALF^-`), covering all 49 words with zero uncertified `ALF^-` sectors; specifically, `ALF8-019`, `ALF8-025`, and `ALF8-028` each appear twice (at $k = 3$ as `ALF^-` and at $k = 4$ as `ALF^+`), so they are certified in both $M$-orientations as `ALF^-`.

For **every** word $W$ among the 16 in `tab:ALF-other`, the exact audit finds:
- $D(W) \in \{4/5, 6/7\} < 1$ (all interior rod vectors lie strictly inside the open diamond),
- the admissible sectors on $W$ (and $W^R$) are exactly $(k_0, \mathrm{ALF}^-)$ and $(k_0 + 1, \mathrm{ALF}^+)$, where $k_0 = 2$ for $n = 6$ and $k_0 = 3$ for $n \in \{7, 8\}$, and
- the admissible sectors on $-W$ and $-W^R$ are exactly $(n - k_0 - 1, \mathrm{ALF}^-)$ and $(n - k_0, \mathrm{ALF}^+)$.

To rule out an instanton with chain $W$ in *either* orientation of $M$ or $T^2$, it suffices to rule out both $(W, k_0)$ and $(-W^R, n - k_0 - 1)$ in $\mathrm{ALF}^-$. (For odd $n$, $n - k_0 - 1 = k_0$; for even $n$, $n - k_0 - 1 = k_0 + 1$, which is the exact particle–hole dual of $(W, k_0)$.)

### 5.2 Outward-rounded `mpmath.iv` Krawczyk interval certificates

We formulate the homogeneous equations in Vandermonde occupation sums (which avoid all Hankel ill-conditioning and factor out a common positive factor $\Delta(z)$ from every determinant):
$$Z_s^{[j]}(z, \zeta) := \sum_{|I|=s} (-1)^{|I \cap \{1,\dots,j\}|} \Delta(z_I)\Delta(z_{I^c}) \prod_{i \in I} \zeta_i, \qquad \zeta_i = w_i \prod_{a \ne i} |z_i - z_a| > 0,$$
where each Vandermonde product uses positive differences in increasing index order, so $H_s(\omega_{(j)})/H_s(\omega) = Z_s^{[j]}/Z_s^{[0]}$ identically.

For 14 of the 16 words, we solve the $(2n - 2)$-variable interior common-cone system $F(x) = 0$ with $z_1 = -1, z_n = 1, \zeta_n = 1$, unknowns $x = (z_2, \dots, z_{n-1}, \log\zeta_1, \dots, \log\zeta_{n-1}, \log\lambda)$, and equations $Z_{k_0}^{[j]}/Z_{k_0}^{[0]} - \lambda x_j = 0$, $Z_{k_0+1}^{[j]}/Z_{k_0+1}^{[0]} - \lambda y_j = 0$ ($1 \le j \le n-1$). We polish a center $\hat x$ in 90-digit `mpmath`, evaluate $F(\hat x)$ and the exact forward-mode automatic-differentiation Jacobian $DF(\mathbf{X})$ over $\mathbf{X} = \hat x + [-10^{-25}, 10^{-25}]^{2n-2}$ in 105-digit outward-rounded `mpmath.iv` (and write JSON interval endpoints using exact dyadic-to-`Decimal` directed outward rounding, `ROUND_FLOOR`/`ROUND_CEILING`, verified against the raw `_mpi_` endpoints), check strict node ordering $z_1 < \dots < z_n$ and strict positivity $Z_{k_0}^{[0]}, Z_{k_0+1}^{[0]} > 0$ on all of $\mathbf{X}$, and verify the Krawczyk condition:
$$\|I - A\,DF(\mathbf{X})\|_\infty < 1, \qquad \|A\,F(\hat x)\|_\infty + \|I - A\,DF(\mathbf{X})\|_\infty \cdot R < R.$$
By Brouwer's fixed-point theorem and contraction, $\mathbf{X}$ contains a unique exact root $x^*$ with $c_* = \log\lambda^* > 0$, strictly positive weights $\omega_i^* > 0$, and strictly separated nodes.

For the 2 boundary-minimization words `ALF8-009` and `ALF8-014` (whose $\Psi_W$ minimizes on a collision face, matching [Aks, Appendix B.4]), Theorem B(2) needs only a **single** strictly positive interior trial configuration with all $b_j^{\mathrm{hom}} > 0$. We fix explicit exact rational nodes:
- `ALF8-009`: $z = (-1,\, -\frac{4}{5},\, -\frac{1}{20},\, \frac{1}{20},\, \frac{1}{4},\, \frac{2}{5},\, \frac{3}{4},\, 1)$,
- `ALF8-014`: $z = (-1,\, -\frac{3}{4},\, -\frac{1}{3},\, \frac{1}{4},\, \frac{3}{10},\, \frac{3}{8},\, \frac{6}{7},\, 1)$,

and Krawczyk-certify the $7 \times 7$ fixed-node direction system $(Z_3^{[j]}/Z_3^{[0]})y_j - (Z_4^{[j]}/Z_4^{[0]})x_j = 0$ ($1 \le j \le 7$) in `mpmath.iv`, enclosing all 7 cone errors $b_j^{\mathrm{hom}}$ on the tightened Krawczyk box and verifying $\min_j b_j^{\mathrm{hom}} > 0$.

| ID | Word $W$ | $n$ | $k_0$ | $v_n$ | $D(W)$ | Cert. type | Certified lower bound on $\min_j b_j^{\mathrm{hom}}$ | Krawczyk contr. | Hankel crosscheck |
|---|---|---|---|---|---|---|---|---|---|
| `ALF6-003` | `(-1,0,-1,1,-1)` | 6 | 2 | `(-2,5)` | $4/5$ | common cone | $c_* \ge 0.09003150664870$ | $3.23 \times 10^{-21}$ | $1.96 \times 10^{-90}$ |
| `ALF7-005` | `(-1,0,-1,1,0,1)` | 7 | 3 | `(2,-5)` | $4/5$ | common cone | $c_* \ge 0.05067947024549$ | $4.38 \times 10^{-21}$ | $1.41 \times 10^{-90}$ |
| `ALF7-008` | `(-1,0,0,1,-1,1)` | 7 | 3 | `(3,-5)` | $4/5$ | common cone | $c_* \ge 0.02739798046198$ | $1.28 \times 10^{-20}$ | $7.29 \times 10^{-89}$ |
| `ALF7-012` | `(-1,1,0,0,-1,1)` | 7 | 3 | `(3,-5)` | $4/5$ | common cone | $c_* \ge 0.06415027603456$ | $2.58 \times 10^{-21}$ | $7.98 \times 10^{-91}$ |
| `ALF7-014` | `(-1,1,0,1,1,-1)` | 7 | 3 | `(3,-5)` | $4/5$ | common cone | $c_* \ge 0.05561826575069$ | $4.31 \times 10^{-21}$ | $1.10 \times 10^{-90}$ |
| `ALF7-015` | `(-1,1,1,-1,-1,1)` | 7 | 3 | `(2,-5)` | $4/5$ | common cone | $c_* \ge 0.04744649953500$ | $3.80 \times 10^{-21}$ | $8.59 \times 10^{-91}$ |
| `ALF8-002` | `(-1,0,-1,-1,0,-1,1)` | 8 | 3 | `(3,-5)` | $4/5$ | common cone | $c_* \ge 0.00580080725312$ | $1.00 \times 10^{-20}$ | $1.69 \times 10^{-89}$ |
| `ALF8-006` | `(-1,0,-1,-1,1,1,-1)` | 8 | 3 | `(3,-5)` | $4/5$ | common cone | $c_* \ge 0.00167291306764$ | $9.67 \times 10^{-21}$ | $5.89 \times 10^{-90}$ |
| `ALF8-007` | `(-1,0,-1,0,-1,-1,1)` | 8 | 3 | `(2,-5)` | $4/5$ | common cone | $c_* \ge 0.01892396835222$ | $9.83 \times 10^{-21}$ | $1.78 \times 10^{-90}$ |
| `ALF8-009` | `(-1,0,-1,0,-1,1,-1)` | 8 | 3 | `(2,-7)` | $6/7$ | fixed-node trial | $\min b_j \ge 0.061514791004$ | $5.72 \times 10^{-23}$ | $2.45 \times 10^{-91}$ |
| `ALF8-012` | `(-1,0,-1,0,0,1,-1)` | 8 | 3 | `(2,-5)` | $4/5$ | common cone | $c_* \ge 0.02346715025844$ | $7.94 \times 10^{-21}$ | $2.45 \times 10^{-90}$ |
| `ALF8-014` | `(-1,0,-1,1,-1,-1,1)` | 8 | 3 | `(3,-7)` | $6/7$ | fixed-node trial | $\min b_j \ge 0.021882248683$ | $4.11 \times 10^{-23}$ | $7.19 \times 10^{-90}$ |
| `ALF8-015` | `(-1,0,-1,1,0,0,-1)` | 8 | 3 | `(2,-5)` | $4/5$ | common cone | $c_* \ge 0.00397476463845$ | $9.73 \times 10^{-21}$ | $5.40 \times 10^{-90}$ |
| `ALF8-016` | `(-1,0,-1,1,0,1,-1)` | 8 | 3 | `(3,-7)` | $6/7$ | common cone | $c_* \ge 0.14717419484400$ | $8.68 \times 10^{-20}$ | $2.35 \times 10^{-87}$ |
| `ALF8-027` | `(-1,1,-1,-1,0,-1,1)` | 8 | 3 | `(5,-7)` | $6/7$ | common cone | $c_* \ge 0.15070563596769$ | $1.55 \times 10^{-19}$ | $1.31 \times 10^{-86}$ |
| `ALF8-029` | `(-1,1,-1,-1,1,1,-1)` | 8 | 3 | `(5,-7)` | $6/7$ | common cone | $c_* \ge 0.14580319250982$ | $6.15 \times 10^{-20}$ | $3.77 \times 10^{-88}$ |

All 16 orientation-reversed counterparts $-W^R$ in their unique $\mathrm{ALF}^-$ sectors $(n - k_0 - 1)$ are also explicitly Krawczyk-certified in `verify_all.py` (agreeing with the table above to $> 20$ digits for all 14 common-cone words via particle–hole duality, and giving positive $\min b_j^{\mathrm{hom}}$ on reversed rational nodes for `ALF8-009` and `ALF8-014`). Note that `ALF6-003` matches [Aks, `eq:exception-positive-error`] ($0.09003150664870304 < c_* < 0.09003150664870305$) to all 17 printed digits, and `ALF8-006` has a remarkably small positive lower bound $c_* \approx 0.00167291$, still certified with 90-digit center / 105-digit `mpmath.iv` precision and contraction $< 10^{-20}$. By Theorem B(2), **none of the 16 words admits a smooth simply connected toric ALF gravitational instanton** in either orientation of $M$ or $T^2$, at any scale, and indeed every conical ALF metric with one of these chains satisfies $\max_j |\mathfrak{b}_j(L, \alpha)|$ bounded below by the listed value. $\square$

---

## 6. Proof of Theorem D (Two Ten-Turning-Point Counterexamples to the Converse)

Consider the two 10-turning-point ternary words formed by joining $E = (-1, 0, -1, 1, -1)$ (or $-E^R = (1, -1, 1, 0, 1)$) to $C = (-1, 1, -1)$:
$$W_1 = (E, -1, C) = (-1, 0, -1, 1, -1, -1, -1, 1, -1), \qquad W_2' = (-E^R, 0, C) = (1, -1, 1, 0, 1, 0, -1, 1, -1).$$

### 6.1 Exact admissibility, topology, and strictly negative $\mu(W, k)$

Exact integer verification (`verify_all.py`, Part 3) establishes:

| Property | $W_1 = (E, -1, C)$ | $W_2' = (-E^R, 0, C)$ |
|---|---|---|
| Turning points $n = \chi(M)$ | $10$ | $10$ |
| Intersection form $(\tau, \det Q, \text{spin})$ | $(-1, -4, \text{non-spin})$ | $(+1, +4, \text{non-spin})$ |
| Block determinant bounds $|\det(v_a, v_b)| < b - a$ | All hold ($0 \le a < b \le 10$, $b-a \ge 2$) | All hold |
| Outer rod vectors $(v_0, v_{10})$ | $((1,0), (-1, 4))$ | $((1,0), (-3, -4))$ |
| Admissible sectors on $W, W^R$ | Unique: $(k=4, \mathrm{ALF}^-)$, $h = 2$ | Unique: $(k=5, \mathrm{ALF}^-)$, $h = 0$ |
| Admissible sectors on $-W, -W^R$ | Unique: $(k=6, \mathrm{ALF}^+)$ | Unique: $(k=5, \mathrm{ALF}^+)$ |
| Twist $\beta$ and bounded fibre $f_\infty$ | $\beta = -\frac{1}{2}$, $f_\infty = (-1, 2)$ | $\beta = +\frac{1}{2}$, $f_\infty = (-1, -2)$ |
| Interior $|x_j|$ ($1 \le j \le 9$) | All in $\{0, \pm \frac{1}{2}\} \subset (-1, 1)$ | All in $\{0, \pm \frac{1}{2}\} \subset (-1, 1)$ |
| Diamond max at $j = 6$ | $v_6 = (-2, 5)$, $D(W_1) = 2$ | $v_6 = (-3, -5)$, $D(W_2') = 2$ |
| Rigorous upper bound on $\mu(W, k)$ | $\le -\log 2 \approx -0.693147$ | $\le -\log 2 \approx -0.693147$ |
| Uniform-node `mpmath.iv` Krawczyk-certified hom. model $\Psi/\sum L$ | $\le -0.258767139486383427$ (contr. $9.09 \times 10^{-23}$, Hankel res. $1.90 \times 10^{-90}$) | $\le -0.280118025711721298$ (contr. $1.15 \times 10^{-22}$, Hankel res. $9.57 \times 10^{-90}$) |

Note that $W_1$ and $W_2'$ are distinct even up to orientation reversal ($-W_1^R = (1,-1,1,1,1,-1,1,0,1) \ne W_2'$), and $W_2'$ even has **zero phantom slots** ($h = 0$). Both also match the ALF degree $k$ with their homogeneous (ALE) degree in the displayed orientation ($r_{\mathrm{ALE}}(W_1) = 4$ with $\mathrm{sc}(X)=4, \mathrm{sc}(Y)=5$, and $r_{\mathrm{ALE}}(W_2') = 5$ matching $k = 5$ with $\mathrm{sc}(X)=5, \mathrm{sc}(Y)=6$; while $4 = 10 - 1 - 5$ is the degree of the opposite-orientation/reversed dual $-W_2'^R$, which shares the same $\mu$). Their asymptotic cross-sections are finite-cover $\mathrm{ALF}^-$ ends with $|\det(v_0, v_{10})| = 4$ and $|\det(f_\infty, v_0)| = 2$ (base $\mathbb{R}^3/\mathbb{Z}_2$), the same end type as `ALF6-005` through `ALF8-039` in [Aks, Table `tab:ALF-points`].

By Theorem B(3), since $v_6 = (-2, 5) = -\frac{3}{4} v_0 + \frac{5}{4} v_{10}$ (for $W_1$, with $y_6 = -2$ and $\det(v_0, v_6) = 5$) and $v_6 = (-3, -5) = \frac{3}{4} v_0 + \frac{5}{4} v_{10}$ (for $W_2'$, with $y_6 = +2$ and $\det(v_0, v_6) = -5$), both satisfy $|c_6| + |e_6| = \frac{3}{4} + \frac{5}{4} = 2$, so $\mu(W_1, 4) \le -\log 2 < 0$ and $\mu(W_2', 5) \le -\log 2 < 0$.

### 6.2 Rigorous collapsed-cluster limit and real-analytic implicit function theorem

Write $r_E = 2, c_{\mathrm{exp}} = +1, e_{\min} = 9$ for $W_1$ (cluster $E$), and $r_E = 3, c_{\mathrm{exp}} = -1, e_{\min} = 3$ for $W_2'$ (cluster $-E^R$). Fix the cluster nodes $\xi_1^* = -1 < \xi_2^* < \dots < \xi_5^* < \xi_6^* = 1$ and positive weights $\zeta_E^* = (\zeta_{E,1}^*, \dots, \zeta_{E,5}^*, 1)$ from the certified common-cone root of Section 5.2 (both $E$ at $r_E = 2$ and $-E^R$ at $r_E = 3$ have certified $c_* = \log\lambda_* \in [0.09003150664870, 0.09003150664871]$).

For $\varepsilon > 0$ small, fix the 10 nodes
$$z(\varepsilon) = \bigl(-1 + \varepsilon(\xi_1^* + 1),\, \dots,\, -1 + \varepsilon(\xi_6^* + 1),\; z_{R,1},\, z_{R,2},\, z_{R,3},\, 1\bigr)$$
with $-1 < z_{R,1} < z_{R,2} < z_{R,3} < z_{R,4} := 1$, and parameterize the 10 positive occupation weights via $u_E = (\log\zeta_{E,1}, \dots, \log\zeta_{E,5}) \in \mathbb{R}^5$ ($\zeta_{E,6} := 1$) and $u_R = (\log h, \log\zeta_{R,1}, \log\zeta_{R,2}, \log\zeta_{R,3}) \in \mathbb{R}^4$ ($\zeta_{R,4} := 1$) by
$$\zeta_{1..6} = \varepsilon^{c_{\mathrm{exp}}} A\,\zeta_E, \qquad A := h\,\frac{X_{r_E}(\zeta_E)}{Y_{r_E+1}(\zeta_E)}, \qquad \zeta_{7..10} = \zeta_R,$$
where $X_a(\zeta_E) := Z_a^{[0]}(\xi^*, \zeta_E) > 0$ and $Y_b(\zeta_E) := Z_b^{[0]}(\xi^*, \zeta_E) > 0$ are the cluster occupation sums.

In any term $I = I_E \sqcup I_R$ ($|I_E| = a \in \{0,\dots,6\}$, $|I_R| = b = s - a \in \{0,\dots,4\}$) of $Z_s^{[j]}(z(\varepsilon), \zeta(\varepsilon))$:
- the intra-cluster Vandermonde product $\Delta(z_{I_E})\Delta(z_{I_E^c})$ carries exponent $\binom{a}{2} + \binom{6-a}{2} = 15 - 6a + a^2$,
- the factor $\prod_{i \in I_E}\zeta_i$ carries $\varepsilon^{c_{\mathrm{exp}} a} A^a$, so the total exponent of $\varepsilon$ is $e(a) = 15 + (c_{\mathrm{exp}} - 6)a + a^2$, which equals:
  - for $W_1$ ($c_{\mathrm{exp}} = 1$): $(15, 11, \mathbf{9}, \mathbf{9}, 11, 15, 21)$, uniquely minimized at $a \in \{2, 3\}$ with $e_{\min} = 9$;
  - for $W_2'$ ($c_{\mathrm{exp}} = -1$): $(15, 9, 5, \mathbf{3}, \mathbf{3}, 5, 9)$, uniquely minimized at $a \in \{3, 4\}$ with $e_{\min} = 3$;
  - in both cases, all non-minimal terms are $O(\varepsilon^2)$ and polynomial in $\varepsilon$.
- the cross-cluster Vandermonde product is polynomial in $\varepsilon$, and at $\varepsilon = 0$ equals
  $$\prod_{i \in I_R} (z_{R,i} + 1)^a \prod_{i \in I_R^c} (z_{R,i} + 1)^{6-a} = P^2 \cdot \begin{cases} \prod_{i \in I_R^c}(z_{R,i}+1)^2 & (a = 2), \\ P & (a = 3), \\ \prod_{i \in I_R}(z_{R,i}+1)^2 & (a = 4), \end{cases} \qquad P := \prod_{i=1}^4 (z_{R,i}+1) > 0.$$
- the shift factor in $\Sigma_k^{[j]}$ is $e_1(z_I) = -a + e_1(z_{I_R}) + O(\varepsilon)$, polynomial in $\varepsilon$.

Dividing $Z_s^{[j]}(z(\varepsilon), \zeta(\varepsilon))$ (and its shifted sum) by the strictly positive common factor $\varepsilon^{e_{\min}} A^{r_E} X_{r_E}(\zeta_E) P^2$ produces **polynomials in $\varepsilon$** whose $\varepsilon = 0$ limits are
$$\tilde Z_s^{[j]}(0) = \sum_{a \in \{r_E,\, r_E+1\}} \eta_a^{[j_E]}(u_E) \sum_{|I_R| = s-a} (-1)^{|I_R \cap \{1,\dots,j_R\}|} \Delta(z_{I_R})\Delta(z_{I_R^c}) C_a(I_R) \prod_{i \in I_R}\zeta_{R,i},$$
where $j_E = \min(j, 6)$, $j_R = \max(0, j - 6)$, $\eta_{r_E}^{[j_E]} = Z_{r_E}^{[j_E]}(\xi^*, \zeta_E)/Z_{r_E}^{[0]}(\xi^*, \zeta_E)$, $\eta_{r_E+1}^{[j_E]} = h\,Z_{r_E+1}^{[j_E]}(\xi^*, \zeta_E)/Z_{r_E+1}^{[0]}(\xi^*, \zeta_E)$, and $C_a(I_R)$ is the cross factor above. (For the shifted sum, an extra factor $(-a + e_1(z_{I_R}))$ multiplies each summand.)

Crucially, note two exact algebraic facts at $\varepsilon = 0$:

1. For $j \in \{0, 6, 7, 8, 9, 10\}$, we have $j_E \in \{0, 6\}$, so $\eta_{r_E}^{[0]} = 1, \eta_{r_E+1}^{[0]} = h$ and $\eta_{r_E}^{[6]} = (-1)^{r_E}, \eta_{r_E+1}^{[6]} = (-1)^{r_E+1} h$ are **independent of $u_E$**.
2. For $j \in \{0, 1, \dots, 6\}$, we have $j_R = 0$, so $\tilde Z_s^{[j]}(0)$ (and the shifted sum) is **strictly homogeneous linear** in $(\eta_{r_E}^{[j]}, \eta_{r_E+1}^{[j]}/h)$. Consequently, the limiting normalized rod vector $\tilde{\mathbf{n}}_j(0; u_E, u_R)$ equals $\mathbf{M}(u_R)\bigl(Z_{r_E}^{[j]}/Z_{r_E}^{[0]},\; Z_{r_E+1}^{[j]}/Z_{r_E+1}^{[0]}\bigr)^T$ for a $2 \times 2$ matrix $\mathbf{M}(u_R)$ independent of $u_E$ and $j$.

### 6.3 Certified collapsed background and block-triangular $9 \times 9$ IFT

We solve and Krawczyk-certify in 110-digit `mpmath.iv` the $8 \times 8$ surviving background balance system $\tilde{\mathbf{n}}_j(0; u_R, \alpha_{\mathrm{bg}}) = \tilde\ell_j$ ($j = 6, 7, 8, 9$) in the 8 unknowns $(z_{R,1}, z_{R,2}, z_{R,3}, \log h, \log\zeta_{R,1}, \log\zeta_{R,2}, \log\zeta_{R,3}, \log\alpha_{\mathrm{bg}})$ on a hypercube box of radius $R = 10^{-25}$ (verifying strict ordering $-1 < z_{R,1} < z_{R,2} < z_{R,3} < 1$, strict positivity $\tilde Z_{k-1}^{[0]}, \tilde Z_k^{[0]}, \tilde Z_{k+1}^{[0]} > 0$, and $\gamma_{\mathrm{bg}} > 0$ across the entire box):

| Certificate quantity | $W_1 = (E, -1, C)$ ($k=4$) | $W_2' = (-E^R, 0, C)$ ($k=5$) |
|---|---|---|
| Background box radius $R$ | $10^{-25}$ | $10^{-25}$ |
| $8 \times 8$ Krawczyk contraction | $2.06 \times 10^{-19}$ | $2.52 \times 10^{-19}$ |
| $\alpha_{\mathrm{bg}}$ | $4.084235713660432629992\ldots$ | $4.084235713660432629992\ldots$ |
| $\gamma_{\mathrm{bg}}$ | $2.831228858898462062397\ldots$ | $11.32491543559384824959\ldots$ |
| $h_{\mathrm{bg}}$ | $8.826852409424394099943\ldots$ | $35.30740963769757639977\ldots$ |
| $z_R$ | $(0.87022946,\; 0.92034215,\; 0.94929608,\; 1)$ | $(0.87022946,\; 0.92034215,\; 0.94929608,\; 1)$ |
| $\zeta_R$ | $(0.95030352,\; 2.91940920,\; 2.97493957,\; 1)$ | $(1.08675724,\; 3.16663302,\; 3.13171708,\; 1)$ |
| $4 \times 4$ block $J_4$ contraction | $1.08 \times 10^{-21}$ | $1.45 \times 10^{-21}$ |
| $5 \times 5$ block $J_5$ contraction | $1.40 \times 10^{-22}$ | $1.69 \times 10^{-22}$ |
| Cluster rod linearity error $\max_{1\le j \le 5} |\tilde{\mathbf{n}}_j(0) - \lambda_*\tilde\ell_j|$ | $5.65 \times 10^{-91}$ | $3.66 \times 10^{-91}$ |

*(The exact identity $\alpha_{\mathrm{bg}}(W_2') = \alpha_{\mathrm{bg}}(W_1)$, $z_R(W_2') = z_R(W_1)$, $\gamma_{\mathrm{bg}}(W_2') = 4\gamma_{\mathrm{bg}}(W_1)$, $h_{\mathrm{bg}}(W_2') = 4 h_{\mathrm{bg}}(W_1)$ reflects the exact particle–hole relation mapping the degree-4 $W_1$ collapsed background to the degree-5 $W_2'$ collapsed background, with the factor $4 = (1 - (-1))^2$ coming from the collapsed node position; nevertheless $W_1$ and $W_2'$ are distinct 10-turning-point manifolds.)*

At the certified point $(u_E^*, u_R^*, \alpha_{\mathrm{bg}}^*)$ and $\varepsilon = 0$, the matrix $\mathbf{M}(u_R^*)$ maps $(1, 1)^T \mapsto \tilde\ell_0$ and $((-1)^{r_E}, (-1)^{r_E+1})^T \mapsto \tilde\ell_6$. Since $\det(v_0, v_6) = \pm 5 \ne 0$, $\tilde\ell_0$ and $\tilde\ell_6$ are linearly independent, so $\mathbf{M}(u_R^*)$ is the unique invertible linear frame map of the cluster (sending $\tilde\ell_{E,j} \mapsto \tilde\ell_j$ for all $0 \le j \le 6$). Thus, defining $F_j(\varepsilon; u_E, u_R) := \det(\tilde{\mathbf{n}}_j(\varepsilon; u_E, u_R, \alpha_{\mathrm{bg}}^*), \tilde\ell_j)$ for $1 \le j \le 9$:
- $F_j(0; u_E^*, u_R^*) = 0$ for all $1 \le j \le 9$,
- $\frac{\partial F_{6..9}}{\partial u_E}(0; u_E^*, u_R^*) = 0$ identically (fact 1 above),
- $\frac{\partial F_{6..9}}{\partial u_R}(0; u_E^*, u_R^*) = J_4$, certified invertible in `mpmath.iv` (contraction $\le 1.45 \times 10^{-21}$),
- $\frac{\partial F_{1..5}}{\partial u_E}(0; u_E^*, u_R^*) = (\det\mathbf{M}(u_R^*))\,J_5$, invertible both analytically (Theorem A(1) at $\varsigma = 0$) and certified in `mpmath.iv` (contraction $\le 1.69 \times 10^{-22}$).

Hence the $9 \times 9$ Jacobian $D_{(u_E, u_R)} F(0; u_E^*, u_R^*)$ is block upper triangular with invertible diagonal blocks, hence invertible. By the real-analytic implicit function theorem, there exist $\varepsilon_0 > 0$ and a real-analytic curve $(u_E(\varepsilon), u_R(\varepsilon))$ for $|\varepsilon| < \varepsilon_0$ solving $F(\varepsilon; u_E(\varepsilon), u_R(\varepsilon)) = 0$. For every $\varepsilon \in (0, \varepsilon_0)$, all 10 nodes are strictly ordered, all 10 weights $\omega_i(\varepsilon) = \zeta_i(\varepsilon)/\prod_{a\ne i}|z_i(\varepsilon) - z_a(\varepsilon)|$ and $\gamma(\varepsilon)$ are strictly positive, and $\alpha(\omega(\varepsilon), \gamma(\varepsilon)) = \alpha_{\mathrm{bg}}^*$. By Theorem A(3), the rod-length vector $q_\varepsilon \in \mathbb{R}^9_{>0}$ of $z(\varepsilon)$ satisfies
$$q_\varepsilon \longrightarrow q_0 = \bigl(0, 0, 0, 0, 0,\; z_{R,1}^* + 1,\; z_{R,2}^* - z_{R,1}^*,\; z_{R,3}^* - z_{R,2}^*,\; 1 - z_{R,3}^*\bigr),$$
$$\mathfrak{b}(q_\varepsilon, \alpha_{\mathrm{bg}}^*) \longrightarrow g = c_*\,(1, 1, 1, 1, 1,\; 0, 0, 0, 0),$$
with $c_* = \log\lambda_* > 0.09003150664870 > 0$. Thus $g \ge 0$, $g \ne 0$, and $g \cdot q_0 = 0$. By Corollary B.1, **neither $W_1$ nor $W_2'$ admits a smooth simply connected toric ALF gravitational instanton** in either orientation of $M$ or $T^2$, at any scale, and every conical $\mathrm{ALF}^-$ metric with either chain obeys the quantitative lower bound of Corollary B.1 with $c_* > 9/100$. $\square$

### 6.4 Independent full 10-node convergence verification

Independently solving the full 10-node $9 \times 9$ direction-matching system in float64 along $z(\varepsilon)$ at fixed $\alpha_{\mathrm{bg}}^*$ confirms exact $O(\varepsilon)$ convergence of $\mathfrak{b}(q_\varepsilon, \alpha_{\mathrm{bg}}^*)$ to $g = c_*(1,1,1,1,1,0,0,0,0)$:

| $\varepsilon$ | $W_1$: $\max|\text{dir. res.}|$ | $W_1$: $\max_j |\mathfrak{b}_j - g_j|$ | $W_2'$: $\max|\text{dir. res.}|$ | $W_2'$: $\max_j |\mathfrak{b}_j - g_j|$ |
|---|---|---|---|---|
| $10^{-2}$ | $4.44 \times 10^{-16}$ | $2.761 \times 10^{-3}$ | $1.44 \times 10^{-15}$ | $2.543 \times 10^{-3}$ |
| $5 \times 10^{-3}$ | $1.40 \times 10^{-16}$ | $1.378 \times 10^{-3}$ | $5.55 \times 10^{-16}$ | $1.272 \times 10^{-3}$ |
| $10^{-3}$ | $2.22 \times 10^{-16}$ | $2.750 \times 10^{-4}$ | $1.37 \times 10^{-16}$ | $2.544 \times 10^{-4}$ |
| $5 \times 10^{-4}$ | $1.11 \times 10^{-16}$ | $1.375 \times 10^{-4}$ | $4.44 \times 10^{-16}$ | $1.272 \times 10^{-4}$ |
| $10^{-4}$ | $2.22 \times 10^{-16}$ | $2.749 \times 10^{-5}$ | $5.55 \times 10^{-16}$ | $2.544 \times 10^{-5}$ |

---

## 7. Limiting-Case and Consistency Checks

1. **Exact `ALF4-001` metric ([ADN2, (2.21)]):** Plugging the exact radical soliton data $w = (0, 1, \frac{1}{2}\sqrt{10}, 1+\frac{1}{2}\sqrt{10})$, $a = (1, A, A, 1)$ with $A = \frac{1}{9}(7 + 2\sqrt{10})$, and $\gamma_{\mathrm{ALF}} = \frac{1}{82}(40\sqrt{2} + 36\sqrt{5} - 19\sqrt{10} - 65)$ into our general-$(n, r)$ normalized rod formula gives $\alpha_{\mathrm{ALF}} = 40.75900118648178445063\ldots$ and matches all five rod vectors of $d = (1, -1, 1)$ ($k = 2$, $\mathrm{ALF}^-$) to $3.21 \times 10^{-50}$.
2. **Direct numerical test of Theorem B(1) on `ALF6-003` ($E$, $k = 2$):** At $E$'s certified common-cone rod lengths $L_0$, solving the ALF direction-matched system across $\alpha \in [0.2, 10^5]$ gives $L_0 \cdot \mathfrak{b}(L_0, \alpha)/\|L_0\|_1$ strictly decreasing as $\alpha$ increases:
   - $\alpha = 0.2 \mapsto +0.68525756$, $\alpha = 0.5 \mapsto +0.62385497$, $\alpha = 1 \mapsto +0.54756777$, $\alpha = 2 \mapsto +0.44357108$, $\alpha = 5 \mapsto +0.29272946$, $\alpha = 10 \mapsto +0.20571375$, $\alpha = 20 \mapsto +0.15173396$, $\alpha = 100 \mapsto +0.10299678$, $\alpha = 10^3 \mapsto +0.09134199$, $\alpha = 10^5 \mapsto +0.09004463$, approaching $c_* = +0.09003151$ from above, exactly as Theorem B(1) predicts.
3. **General-$(n, r)$ Aksteiner dictionary:** Tested numerically across 10 pairs $(n, r)$ from $(4, 1)$ to $(10, 4)$, maximum error $9.59 \times 10^{-13}$ (float64 roundoff).

---

## 8. Reproduction Command and Files

In `./submission/PC-013010/`:
- `verify_all.py`: self-contained single-threaded verification and `mpmath.iv` Krawczyk certification script.
- `certificates.json`: complete machine-readable output (census counts, sector audit, all 16 Krawczyk certificates + 16 `-W^R` checks + `-E^R`, both 10-nut counterexample certificates + convergence tables, and Part 4 consistency checks).
- `solution.md`: this document.

To reproduce from scratch (runtime ~50 s on 1 CPU thread; requires `numpy`, `scipy`, `mpmath`):

```bash
TMPDIR=./.tmp/PC-013010 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 ./submission/PC-013010/verify_all.py
```

---

## 9. Weakest Step and Open Questions

- **Weakest step:** In Theorem A, the global properness and real-analyticity up to $\varsigma = 0$ of $\Psi_w : \mathcal{A} \times [0, 1/\alpha_0] \to C_r \times [0, 1/\alpha_0]$ and the identification of $\mathfrak{b}_j(L, \alpha)$ with the canonical cone errors rely directly on [ADN1, Propositions 8.7–8.9, 9.8, and Theorem 10.1] (which we read and checked, but did not reprove from scratch). Likewise, in Theorem C, the completeness of the 52 positive realizations for $4 \le n \le 8$ is cited from [Aks, Table `tab:ALF-points`]; our *nonexistence* proofs for all 16 words in `tab:ALF-other` and for $W_1, W_2'$ depend only on Theorem A, Theorem B, Corollary B.1, and our own `mpmath.iv` Krawczyk certificates. Note also that our Krawczyk certificates are executed in Python `mpmath.iv` (not formally verified in Lean/Coq or cross-checked in a second independent interval library like Arb/FLINT, though all 16 roots are independently cross-checked by direct Hankel determinant evaluation to $\le 1.31 \times 10^{-86}$).
- **Still open:** (i) Whether $\mu(W, r) < 0$ *together with* $\mu(C) < 0$ for all proper nonparallel consecutive blocks $C$ is sufficient for existence of a non-hyperkähler toric ALF instanton (and whether a counterexample with $D(W) < 1$ or $n = 9$ exists); (ii) global classification of toric ALF instantons for $n \ge 9$, toric AF instantons for $n \ge 13$ and their endpoint degenerations as $\beta \to \partial I_W$, and the toric Bando–Kasue–Nakajima conjecture for $|\Gamma| \notin \{1,2,3,4,6\}$ (starting with $|\Gamma| = 5$, $L(5, 2)$); (iii) dropping simple connectivity or finiteness of the fixed set.

---

## 10. Opened and Cited Sources

All papers listed below were downloaded and inspected in full or in the cited sections from arXiv source tarballs:

- **[ADN1]** L. Andersson, M. Dahl, and G. Nilsson, *On the Geroch conjecture for toric gravitational instantons*, arXiv:2610.41875 (30 Oct 2026). (Read: `sec1-intro`, `sec3-uniqueness` Lem. 3.5/3.6 & Lem. 3.10/3.11, `sec5-hankel` Prop. 5.3/5.4/5.8, `sec8-farnode` Prop. 8.7–8.9 & Rem. 8.10, `sec9-surjectivity` Lem. 9.1, Prop. 9.2/9.3/9.8, Thm. 9.9/9.10, Prop. 9.11, `sec10-proofs` Thm. 10.1 & Prop. 10.2.)
- **[ADN2]** L. Andersson, M. Dahl, and G. Nilsson, *Toric gravitational instantons with four fixed points*, arXiv:2611.05333 (4 Nov 2026). (Read: Abstract, Sec. 1, Sec. 2.5 Thm. A/2.5, Sec. 7 "The way forward", App. B "Uniqueness by convexity" Lem. B.1–B.7, Prop. B.2, B.8, B.10.)
- **[ADN3]** L. Andersson, M. Dahl, and G. Nilsson, *On the toric Bando–Kasue–Nakajima conjecture*, arXiv:2611.21430 (16 Nov 2026). (Read: Abstract, Sec. 1, Sec. 3.4 diamond inequality, Sec. 4 lattice lemma and main theorem.)
- **[Aks]** S. Aksteiner, *Pure Spinor Factorization of Belinski–Zakharov Solitons and Regular Gravitational Instantons*, arXiv:2611.03750 (2 Nov 2026). (Read: Abstract, Sec. 3.5, Sec. 4, Sec. 5, Sec. 6.2–6.3, Sec. 7, App. A.7 `app:exceptional`, App. B `app:ALF-system` Tables `tab:ALF-census`, `tab:ALF-points`, `tab:ALF-other`, App. C `app:homogeneous-model`, `app:collision-proof`, `app:negative-tests`.)
- **[LS1]** M. Li, *Geometry of gravitational instantons*, arXiv:2606.10443 (10 Jun 2026). (Read: Abstract, Sec. 7.1 open questions.)
- **[LS2]** M. Li (and S. Sun), *Compact toric Einstein four-manifolds*, arXiv:2610.10425 (rev. 4 Nov 2026). (Read: Abstract, App. A Def. A.1–A.2, Thm. A.4, Subsec. A.7 Lem. A.20, Prop. A.21.)
- **[DMT]** M. Dunajski, L. Mason, and P. Tod, *The twistor construction of toric gravitational instantons*, arXiv:2610.41867 (30 Oct 2026). (Read: Abstract, Sec. 9 Conclusions.)
- **[Jon]** A. Jones, *A new toric ALF gravitational instanton*, arXiv:2611.03221 (rev. 25 Nov 2026). (Read: Abstract, Sec. 1–2.)
- **[Teo]** E. Teo, *New asymptotically flat gravitational instanton*, Phys. Rev. D 114, L021506 (2026), arXiv:2605.28542. (Read: Abstract.)
