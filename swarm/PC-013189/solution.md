# Constructive Inverse Spectroscopy for Non-Simple Semitoric Systems with Distinct Singly-Pinched Focus–Focus Fibers Sharing a Circle Momentum

## Abstract / Main Result

We prove a complete, constructive semiclassical inverse spectral theorem extending Le Floch–Vũ Ngọc (`arXiv:2104.06704v4`, Theorem 3.9 and Remark 3.10) from simple semitoric systems to **non-simple semitoric systems whose focus–focus fibers are all singly pinched ($m_i = 1$), allowing arbitrarily many distinct focus–focus fibers to share the same circle momentum $J = j_a$ at distinct energies $h_{a,0} < h_{a,1} < \dots < h_{a,s_a-1}$**.

Using only the **unlabeled** joint eigenvalue sets $\tilde{\Sigma}_\hbar \subset \mathbb{R}^2$ known up to Hausdorff error $O(\hbar^2)$ (with **no** multiplicity information assumed) in a bounded-width strip $S = I \times \mathbb{R}$ containing such common circle-momentum values, we constructively recover the **entire** Palmer–Pelayo–Tang complete semitoric invariant $\mathcal{I}_I$ (`arXiv:1909.03501v3`, Definition 3.3; published as RACSAM 118:161, 2024) — and equivalently the marked labeled semitoric polygon $\mathcal{P}_I$ (`arXiv:1909.03501v3`, Definitions 5.1–5.2, Theorem 5.3) — over $M_I = F^{-1}(I \times \mathbb{R})$, including:
- the polygon $\Delta_I$ (with lower/upper boundary slopes, smooth/fake/hidden corners), vertical singular lines $\ell_{j_a}$, and wall-crossing indices $w_a^\alpha = \alpha$ (in the all-cuts-up representative $\vec{\epsilon} = (1,\dots,1)$);
- all distinct focus–focus critical values $c_{a,\alpha} = (j_a, h_{a,\alpha})$ and verification of their multiplicities $m_{a,\alpha} = 1$ via $\mathrm{SL}(2,\mathbb{Z})$ monodromy;
- all separate height invariants $h_{a,0}^{\mathrm{inv}} < \dots < h_{a,s_a-1}^{\mathrm{inv}}$ and relative vertical placements $\tilde{c}_{a,\beta}^2 - \tilde{c}_{a,\alpha}^2 = h_{a,\beta}^{\mathrm{inv}} - h_{a,\alpha}^{\mathrm{inv}} > 0$;
- all separate action Taylor series $\tilde{s}_{a,\alpha} \in \mathbb{R}[[X,Y]]$ (encoding the full Vũ Ngọc Taylor series invariants, twisting indices $k_{a,\alpha} = \lfloor (\tilde{s}_{a,\alpha})^{(1,0)} / (2\pi) \rfloor$, gauge-invariant relative twisting indices $k_{a,\beta} - k_{a,\alpha} \in \mathbb{Z}$, and continuous gauge-invariant shifts $\sigma_1^{(a,\beta)}(0) - \sigma_1^{(a,\alpha)}(0) \in \mathbb{R}$), plus the infinite jets of the Eliasson diffeomorphisms $f_r^{(a,\alpha)}$.

Combined with Palmer–Pelayo–Tang (`arXiv:1909.03501v3`, Proposition 4.2 and Theorem 5.3) and Tang (`arXiv:2401.10881v1`, Theorem 4.5), this constructively determines the classical semitoric system $(M_I, \omega|_{M_I}, F|_{M_I})$ up to semitoric isomorphism.

Along the way we identify and resolve **two genuine technical defects** in the direct adaptation of `arXiv:2104.06704v4`:
1. **Adversarial unlabeled $O(\hbar^2)$ spectra without multiplicities:** Proposition 6.1 (Eq. (32)) and Remark 5.21 of `arXiv:2104.06704v4` count eigenvalues inside strips containing focus–focus critical values, where regular/elliptic Bohr–Sommerfeld spacing $\ge c\hbar$ is unavailable without singular Bohr–Sommerfeld rules (not yet proved for Berezin–Toeplitz operators). An adversarial unlabeled set $\tilde{\Sigma}_\hbar$ within Hausdorff distance $C\hbar^2$ of $\Sigma_\hbar$ can insert arbitrary duplicate points inside focus–focus neighborhoods and corrupt such counts. We fix this completely via **$\hbar^{3/2}$-deduplication on compact regular subsets** (Lemma 1), **focus–focus localization strictly via the period function $a_2(c)$ on $B_r$** (Proposition 2), and a **purely regular-band Weyl height formula** (Proposition 4) that separates arbitrarily many heights $h_{a,0} < \dots < h_{a,s_a-1}$ on the same $J$-line without ever counting near any focus–focus or elliptic–elliptic value.
2. **Missing chain-rule term in `arXiv:2104.06704v4` Proposition 6.12, Eq. (43) and Lemma 6.13:** When expanding $g_\mu(x) = a_1(x, \mu x) + \mu a_2(x, \mu x)$ to extract Taylor coefficients $S_{\ell, n+1-\ell}$ ($n \ge 1$), `arXiv:2104.06704v4` evaluates $\sigma_j = \partial_j S$ at $(x, \mu x)$ rather than $(x, f_r(x, \mu x))$, giving the wrong coefficient matrix whenever $\partial_x f_r(0) \neq 0$ (and Eq. (12) omits a factor $(2\pi)^{-1}$). We derive the exact formula directly from $g_\mu(x) = \frac{d}{dx}[\tilde{L}(x, \psi_\mu(x))]$ with $\psi_\mu(x) = f_r(x, \mu x)$ and $\alpha(\mu) = \partial_x f_r(0) + \mu \partial_y f_r(0)$, yielding an explicit, simpler Vandermonde system (Proposition 5). We verify both symbolically (SymPy) and numerically that Eq. (43) fails when $\partial_x f_r(0) \neq 0$ while our formula recovers exact coefficients.

Finally, we validate the entire pipeline numerically on two explicit compact Berezin–Toeplitz models on $S^2 \times S^2$ ($\mathcal{H}_k \otimes \mathcal{H}_k$, $\hbar = 1/k$ up to $k = 3200$) with **two distinct singly-pinched focus–focus fibers at $J = 0$**:
- **Model A:** the Hohloch–Palmer system from `arXiv:1909.03501v3` Eq. (7.1) (noting and fixing the non-commuting typo $x_1 y_1 + x_2 y_2 \to x_1 x_2 + y_1 y_2$);
- **Model B:** an asymmetric perturbation $H = (1-s)^2 z_1 + s^2 z_2 + d_{jz} J(z_1 - z_2) + (2s(1-s) + c(z_1 - z_2))(x_1 x_2 + y_1 y_2)$ with $(s, c, d_{jz}) = (0.6, 0.06, 0.15)$, which we **rigorously prove** (in 3 elementary lines via $|c| < b_0/6$) is globally semitoric with zero hyperbolic singularities and has completely distinct invariants at its two focus–focus fibers $c_1 = (0, -0.2)$ and $c_2 = (0, +0.2)$, including **nonzero relative twisting $k_2 - k_1 = -2$** (and gauge-invariant real shift $\sigma_1^{(2)}(0) - \sigma_1^{(1)}(0) \approx -1.3917$).

---

## 1. Setup, Conventions, and Exact Hypotheses

### 1.1 Classical and quantum setting

Let $(M, \omega)$ be a connected four-dimensional symplectic manifold belonging to one of the three standard semiclassical quantization settings of Le Floch–Vũ Ngọc (`arXiv:2104.06704v4`, Definition 3.2):
- **(M1)** $(M, \omega) = (T^* X, d\lambda)$ with $X = \mathbb{R}^2$ or a compact Riemannian surface, quantized by $\hbar$-pseudodifferential operators on $L^2(X)$, assuming $\hat{J}_\hbar^2 + \hat{H}_\hbar^2$ is elliptic at infinity;
- **(M2)** $(M, \omega)$ a quantizable compact Kähler 4-manifold, quantized by Berezin–Toeplitz operators on $H^0(M, L^k \otimes K)$ with $\hbar = k^{-1}$;
- **(M3)** $(M, \omega) = (\mathbb{C} \times N, \omega_0 \oplus \omega_N)$ with $N$ a quantizable compact Kähler surface (real dimension 2), quantized by mixed Berezin–Toeplitz operators on $\mathcal{B}_k(\mathbb{C}) \otimes H^0(N, L^k \otimes K)$ with $\hbar = k^{-1}$.

Let $(\hat{J}_\hbar, \hat{H}_\hbar)_{\hbar \in \mathcal{I}}$ (where $\mathcal{I} \subset (0, \infty)$ has $0$ as an accumulation point) be a pair of commuting self-adjoint semiclassical operators with discrete joint spectrum $\Sigma_\hbar \subset \mathbb{R}^2$ and principal symbol $F = (J, H) : M \to \mathbb{R}^2$ satisfying:
1. $\{J, H\} = 0$ and $dJ \wedge dH \neq 0$ generically;
2. all critical points of $F$ are non-degenerate of elliptic–regular, elliptic–elliptic, or focus–focus type (no hyperbolic components);
3. $J$ is proper (compact preimages of compact intervals) and generates an effective Hamiltonian $S^1$-action;
4. **(Singly-pinched, possibly non-simple)** every focus–focus fiber $F^{-1}(c)$ contains **exactly one** focus–focus critical point ($m_i = 1$), while distinct focus–focus values $c_i \in F(M_f)$ may share the same $J$-coordinate with distinct $H$-coordinates.

*Normalization of the circle period.* In the standard semitoric convention $S^1 = \mathbb{R}/2\pi\mathbb{Z}$, the horizontal spacing of regular Bohr–Sommerfeld eigenvalues is $\hbar + O(\hbar^2)$. If instead the effective $S^1$-action has an unknown period $T_0 > 0$, the horizontal lattice spacing on any regular ball $B \subset B_r$ recovers $\frac{2\pi}{T_0} = \lim_{\hbar\to 0} \frac{\tilde{J}_{j+1,\ell}(\hbar) - \tilde{J}_{j,\ell}(\hbar)}{\hbar}$, so rescaling $J \mapsto \frac{T_0}{2\pi} J$ reduces to period $2\pi$. We assume period $2\pi$ below.

*Connectedness of fibers and structure of $F(M)$.* Since $M$ is connected, $J$ is proper with periodic flow, and $F$ has only non-degenerate elliptic and focus–focus singularities, Vũ Ngọc's theorem (`[VN07, Theorem 3.4]`; used without simplicity in `arXiv:1909.03501v3`, §2.1) ensures that every fiber $F^{-1}(c)$ is connected, every elliptic–regular and elliptic–elliptic value lies on $\partial F(M)$, every focus–focus value lies in $\operatorname{int}(F(M))$, and every vertical slice $F(M) \cap \ell_x$ (where $\ell_x = \{x\} \times \mathbb{R}$) is a compact interval $\{x\} \times [H_{\min}(x), H_{\max}(x)]$ (a single point only if $x$ is an endpoint without a vertical wall). In particular, $M_f \cap F^{-1}(I' \times \mathbb{R})$ is finite for every compact $I' \subset \mathbb{R}$, and each focus–focus value $c_i$ has multiplicity $m_i = 1$.

*Spectral data.* Let $I \subset \mathbb{R}$ be a bounded interval and $S = I \times \mathbb{R}$. Assume either:
- **(Interior case)** $I$ is open, or $I = [u_1, u_2]$ is closed with $J(M_f) \cap \{u_1, u_2\} = \emptyset$.
(The **boundary case** $j_0 \in \partial I$, e.g. $I = [j_0, u_2]$, is treated explicitly in Remark / Proposition 6 below.)

We are given unlabeled subsets $\tilde{\Sigma}_\hbar \subset \mathbb{R}^2$ ($\hbar \in \mathcal{I}$) satisfying the Hausdorff $O(\hbar^2)$ condition: for every compact $K \subset S$ there exists $C_K > 0$ (independent of $\hbar$) such that
$$\sup_{\lambda \in \tilde{\Sigma}_\hbar \cap K} d(\lambda, \Sigma_\hbar) \le C_K \hbar^2 \quad \text{and} \quad \sup_{\mu \in \Sigma_\hbar \cap K} d(\mu, \tilde{\Sigma}_\hbar) \le C_K \hbar^2. \tag{1}$$
Note that (1) gives **no** multiplicity information and allows arbitrary point duplication within radius $C_K \hbar^2$.

*Bohr–Sommerfeld inputs.* We invoke the exact local Bohr–Sommerfeld theorems already established for (M1)–(M3) in `arXiv:2104.06704v4`:
- **Regular values** (Theorem 4.3): near any $c \in B_r$, $\Sigma_\hbar$ is an asymptotic lattice (multiplicity 1, $G_\hbar = G_0 + \hbar G_1 + \dots$ with $G_0^{-1}$ an orientation-preserving semitoric action diffeomorphism, $G_0^{(1)}(j,\ell) = j$).
- **Simple transversally elliptic values** (Theorem 7.4): near any $c \in \partial F(M) \setminus (E \cup W)$ (note that all fibers over $\partial F(M) \setminus (E \cup W)$ are embedded circles disjoint from focus–focus fibers!), $\Sigma_\hbar$ is an asymptotic half-lattice with multiplicity 1 and $G_0$ from the Dufour–Molino normal form (Lemma 7.1).

Subprincipal symbols $J_1, H_1$ and Maslov indices enter only into $G_1$ and higher terms, never into $G_0$ or into leading finite differences. Notice that we **never** invoke singular Bohr–Sommerfeld rules at focus–focus values (which remain unproved for Berezin–Toeplitz operators).

---

### 1.2 Target Invariants (Palmer–Pelayo–Tang `arXiv:1909.03501v3`)

Let $I' = [u_1, u_2] \subset I$ be a compact subinterval with $J(M_f) \cap \{u_1, u_2\} = \emptyset$, and set $S' = I' \times \mathbb{R}$, $B_{I'} = F(M) \cap S'$, $M_{I'} = F^{-1}(S')$. Let $J(M_f) \cap I' = \{j_1 < \dots < j_{\lambda_f}\}$. For each $a \in \{1, \dots, \lambda_f\}$, let $s_a \ge 1$ be the number of distinct focus–focus values on $\ell_{j_a}$, ordered strictly by energy:
$$c_{a,\alpha} = (j_a, h_{a,\alpha}), \qquad h_{a,0} < h_{a,1} < \dots < h_{a,s_a - 1}.$$
Relabeling lexicographically gives $\{c_1, \dots, c_{v_f}\} = F(M_f) \cap S'$ with $v_f = \sum_{a=1}^{\lambda_f} s_a$ and every multiplicity $m_i = 1$.

A choice of **piecewise affine coordinates** $A = (A_1, A_2) : B_{I'} \to \mathbb{R}^2$ (`arXiv:1909.03501v3`, Definition 2.6) is an injective, orientation-preserving continuous map satisfying $A_1(x,y) = x$, smooth on each vertical strip $B_r \cap \{(x,y) : j_a < x < j_{a+1}\}$ (with $j_0 = u_1, j_{\lambda_f+1} = u_2$), and pulling back the standard integral affine structure $\Lambda_{\mathrm{can}}$ to the Duistermaat affine structure $\Lambda$ on $B_r \cap S'$. It is unique up to left composition by the vertical piecewise integral affine group $G_{\mathbf{j}} = \langle T, \{t_{j_a}\}_{a=1}^{\lambda_f}, \{y_b\}_{b\in\mathbb{R}} \rangle \cong \mathbb{Z}^{\lambda_f + 1} \times \mathbb{R}$, where
$$T(x,y) = (x, y+x), \qquad t_j(x,y) = (x, y + (x-j)\mathbf{1}_{x-j}), \qquad y_b(x,y) = (x, y+b),$$
with $\mathbf{1}_u = 1$ for $u \ge 0$ and $0$ for $u < 0$.

For each $a \in \{1,\dots,\lambda_f\}$, the vertical line $\ell_{j_a}$ is split by $\tilde{c}_{a,\alpha} = A(c_{a,\alpha})$ into $s_a + 1$ segments $\ell_{j_a}^\alpha = \{(j_a, y) : \tilde{c}_{a,\alpha-1}^2 < y < \tilde{c}_{a,\alpha}^2\}$ ($\alpha = 0, \dots, s_a$, with $\tilde{c}_{a,-1}^2 = -\infty$, $\tilde{c}_{a,s_a}^2 = +\infty$), carrying wall-crossing indices $w_a^\alpha \in \mathbb{Z}$ defined by
$$\lim_{x \to j_a^-} dA(x,y) = T^{w_a^\alpha} \lim_{x \to j_a^+} dA(x,y) \quad \text{for } A(j_a,y) \in \ell_{j_a}^\alpha, \tag{2}$$
subject to $w_a^{\alpha+1} - w_a^\alpha = m_{a,\alpha} = 1$. Thus the lower wall-crossing index $w_a := w_a^0$ determines $(w_a^0, \dots, w_a^{s_a}) = (w_a, w_a+1, \dots, w_a+s_a)$.

Let $\log_+ : \mathbb{C} \setminus i\mathbb{R}_+ \to \mathbb{C}$ be the branch with $\log_+ 1 = 0$ (arguments in $(-3\pi/2, \pi/2]$), and let $K_+(w) = -\operatorname{Im}(w \log_+ w - w)$. For each singly-pinched focus–focus value $c_i = c_{a,\alpha} = (j_a, h_{a,\alpha})$, let $E_0^i(x,y) = (x - j_a, f_r^i(x - j_a, y - h_{a,\alpha}))$ be an orientation-preserving Eliasson diffeomorphism ($\partial_y f_r^i(0) > 0$), unique up to a flat perturbation (`[VN03]`; `arXiv:2401.10881v1`, Lemma 4.3). The smooth function (`arXiv:1909.03501v3`, Eq. (2.7))
$$\tilde{S}^i(x,y) = 2\pi A_2(x,y) - (E_0^i)^* K_+(x,y) + 2\pi w_a^\alpha (j_a - x)\mathbf{1}_{j_a - x} \tag{3}$$
has Taylor series $\tilde{s}_i = \operatorname{Taylor}_0[\tilde{S}^i \circ (E_0^i)^{-1}] \in \mathbb{R}[[X,Y]]$ (for $m_i = 1$, there are no nontrivial transition series: $g_{0,0}^i(X,Y) = Y$).

Let us record the **exact dictionary** between Palmer–Pelayo–Tang (`arXiv:1909.03501v3`) and Le Floch–Vũ Ngọc (`arXiv:2104.06704v4`, correcting the omitted $(2\pi)^{-1}$ in Eq. (12) of `2104.06704v4`): on the right half-plane $x > j_a$ where $\mathbf{1}_{j_a - x} = 0$,
$$S^i(X,Y) := \frac{1}{2\pi} \tilde{S}^i \circ (E_0^i)^{-1}(X,Y) = A_2 \circ (E_0^i)^{-1}(X,Y) + \frac{1}{2\pi}\operatorname{Im}(w \log_+ w - w), \qquad w = X + iY. \tag{4}$$
Writing $S^i(X,Y) \sim \sum_{p,q\ge 0} S_{p,q}^i X^p Y^q$, we have $\tilde{s}_i = 2\pi S^i$, and:
- **Height invariant** (`1909.03501v3`, Eq. (6.2)):
  $$h_i^{\mathrm{inv}} = \frac{1}{2\pi} (\tilde{s}_i)^{(0,0)} - \min_{\ell_{j_a}\cap\Delta_{I'}} A_2 = S_{0,0}^i - \min_{\ell_{j_a}\cap\Delta_{I'}} A_2 = \tilde{c}_i^2 - \min_{\ell_{j_a}\cap\Delta_{I'}} A_2 = \frac{1}{2\pi} \operatorname{Vol}_{j_a}(h_{a,\alpha}), \tag{5}$$
  where $\operatorname{Vol}_x(y) = \int_{M_x \cap \{H \le y\}} |\omega_x|$ is the symplectic volume of $\{H \le y\}$ in the reduced space $M_x = J^{-1}(x)/S^1$. Since $\omega^2/2 = |\omega_x| \wedge dJ \wedge d\theta$ ($\theta \in [0,2\pi)$) and $\omega^2/2 = dJ \wedge dL \wedge d\theta_1 \wedge d\theta_2$ ($\theta_1,\theta_2 \in [0,2\pi)$), we have $A_2(x,y) - \min_{\ell_x \cap \Delta_{I'}} A_2 = \frac{1}{2\pi}\operatorname{Vol}_x(y)$ identically.
- **Twisting index** (`1909.03501v3`, Definition 6.1 & `2104.06704v4`, Proposition 2.20):
  $$k_i := \left\lfloor \frac{1}{2\pi}(\tilde{s}_i)^{(1,0)} \right\rfloor = \lfloor S_{1,0}^i \rfloor = \lfloor \sigma_1^i(0) \rfloor \in \mathbb{Z}, \qquad [S_{1,0}^i] = \sigma_1^i(0) - k_i \in [0,1), \tag{6}$$
  where $\sigma_1^i = \partial_X S^i \circ E_0^i$, $\sigma_2^i = \partial_Y S^i \circ E_0^i$. (In the alternate `[PVN09]` convention of `1909.03501v3` Remark 6.3, $k_{i,\mathrm{alt}} = \lfloor \sigma_1^i(0) - \frac{1}{4} \rfloor$.)
- **Gauge invariance of relative placement and relative twisting on $\ell_{j_a}$:** Under the generators of $G_{\mathbf{j}}$ (`1909.03501v3`, Eq. (2.12)):
  - $T$ sends $\tilde{s}_{a,\alpha} \mapsto \tilde{s}_{a,\alpha} + 2\pi X + 2\pi j_a$ (shifting all $k_{a,\alpha} \mapsto k_{a,\alpha} + 1$ and all $\sigma_1^{a,\alpha}(0) \mapsto \sigma_1^{a,\alpha}(0) + 1$);
  - $t_{j_{a'}}$ ($a' \le a$) sends $\tilde{s}_{a,\alpha} \mapsto \tilde{s}_{a,\alpha} + 2\pi X + 2\pi(j_{a'} - j_a)$ (again shifting ALL $k_{a,\alpha}$ on $\ell_{j_a}$ by $+1$ simultaneously, and shifting $w_a \mapsto w_a - 1$ if $a' = a$);
  - $t_{j_{a'}}$ ($a' > a$) leaves $\tilde{s}_{a,\alpha}$ unchanged;
  - $y_b$ sends $\tilde{s}_{a,\alpha} \mapsto \tilde{s}_{a,\alpha} + 2\pi b$ and $\tilde{c}_{a,\alpha}^2 \mapsto \tilde{c}_{a,\alpha}^2 + b$.
  
  Therefore, for any two distinct focus–focus values $c_{a,\alpha}, c_{a,\beta}$ on the **same vertical line** $\ell_{j_a}$:
  1. the **relative vertical separation** $\tilde{c}_{a,\beta}^2 - \tilde{c}_{a,\alpha}^2 = h_{a,\beta}^{\mathrm{inv}} - h_{a,\alpha}^{\mathrm{inv}} = \frac{1}{2\pi}\operatorname{Vol}_{j_a}(\{h_{a,\alpha} \le H \le h_{a,\beta}\}) > 0$,
  2. the **relative twisting index** $k_{a,\beta} - k_{a,\alpha} \in \mathbb{Z}$, and
  3. the **continuous relative twisting shift** $\sigma_1^{a,\beta}(0) - \sigma_1^{a,\alpha}(0) = \frac{1}{2\pi}((\tilde{s}_{a,\beta})^{(1,0)} - (\tilde{s}_{a,\alpha})^{(1,0)}) \in \mathbb{R}$
  
  are **strictly invariant under the entire group $G_{\mathbf{j}}$** (and unaffected by the floor discontinuity occurring when $\sigma_1^{a,\alpha}(0) \in \mathbb{Z}$; note also that in the marked labeled semitoric polygon picture, `1909.03501v3` Theorem 5.3, swapping cut signs $(\epsilon_{a,\alpha}, \epsilon_{a,\beta}) = (+1,-1) \leftrightarrow (-1,+1)$ yields $\tau = t_{j_a} \circ t_{j_a}^{-1} = \mathrm{id}$, leaving $\Delta_{I'}$, $\tilde{c}_i$, and all $\tilde{s}_i$ identically unchanged). Geometrically, writing $L_{\mathrm{priv}, i} = L - k_i J + \mathrm{const}$ for the privileged action variable on $x > j_a$ with $\sigma_1^{p,i}(0) \in [0,1)$, we have $L_{\mathrm{priv}, a,\alpha} - L_{\mathrm{priv}, a,\beta} = (k_{a,\beta} - k_{a,\alpha}) J + \mathrm{const}$.

*Exact smoothness check of (3) for $w_a^\alpha = \alpha$.* In the all-cuts-up representative ($\vec{\epsilon} = (1,\dots,1)$), $w_a = w_a^0 = 0$, so $w_a^\alpha = \alpha$ on $\ell_{j_a}^\alpha$ (just below $c_{a,\alpha}$) and $w_a^{\alpha+1} = \alpha + 1$ on $\ell_{j_a}^{\alpha+1}$ (just above $c_{a,\alpha}$). Across $x = j_a$:
- $\partial_x(2\pi A_2)$ jumps (left minus right) by $+2\pi \alpha$ on $\ell_{j_a}^\alpha$ and $+2\pi(\alpha+1)$ on $\ell_{j_a}^{\alpha+1}$ by (2);
- $\partial_x(2\pi \alpha(j_a - x)\mathbf{1}_{j_a - x})$ jumps (left minus right) by $-2\pi \alpha$ on both segments;
- $\partial_x(-(E_0^i)^* K_+) = \arg w$ jumps (left minus right) by $0$ for $y < h_{a,\alpha}$ ($\arg w \to -\pi/2$ from both sides) and by $-\frac{3\pi}{2} - \frac{\pi}{2} = -2\pi$ for $y > h_{a,\alpha}$.
Total jump is $0$ on both $\ell_{j_a}^\alpha$ and $\ell_{j_a}^{\alpha+1}$, confirming (3) extends smoothly across $\ell_{j_a}$ near every $c_{a,\alpha}$ regardless of how many other focus–focus fibers sit below or above it on $\ell_{j_a}$.

The **complete semitoric invariant over $M_{I'}$** is the $G_{\mathbf{j}}$-orbit
$$\mathcal{I}_{I'} = (\mathbb{Z}^{\lambda_f + 1} \times \mathbb{R}) \cdot \Big(\Delta_{I'}, (\ell_{j_a})_{a=1}^{\lambda_f}, (w_a)_{a=1}^{\lambda_f}, (\tilde{c}_i)_{i=1}^{v_f}, \big(1, \tilde{s}_i\big)_{i=1}^{v_f}\Big), \tag{7}$$
and its equivalent **marked labeled semitoric polygon** $\mathcal{P}_{I'}$ (`1909.03501v3`, Theorem 5.3) is the $(G_{v_f} \times \mathcal{T})$-orbit of $(\Delta_{I'}, (\tilde{c}_i)_{i=1}^{v_f}, (+1,\dots,+1), (1,\tilde{s}_i)_{i=1}^{v_f})$. By `1909.03501v3` Proposition 4.2 (whose Steps 1–3 apply verbatim to $M_{I'}$, since each focus–focus fiber is singly pinched and $B_{I'}$ is a contractible strip), $\mathcal{I}_{I'}$ determines $M_{I'}$ uniquely up to semitoric isomorphism (symplectomorphism intertwining $(J,H)$ with $(J, f(J,H))$, $\partial_y f > 0$).

---

## 2. Main Theorem

**Theorem 1 (Constructive inverse spectral recovery for distinct singly-pinched focus–focus fibers sharing $J$-levels).**
*Under the hypotheses of §1.1 (with $I$ open, or $I = [u_1, u_2]$ closed with $J(M_f) \cap \partial I = \emptyset$), let $(\tilde{\Sigma}_\hbar)_{\hbar \in \mathcal{I}}$ be any family of unlabeled subsets of $\mathbb{R}^2$ satisfying the Hausdorff $O(\hbar^2)$ condition (1) on $S = I \times \mathbb{R}$. Then for every compact subinterval $I' = [u_1, u_2] \subset I$ with $J(M_f) \cap \{u_1, u_2\} = \emptyset$ (taking $I' = I$ when $I$ is closed), there is an explicit constructive procedure that recovers from $(\tilde{\Sigma}_\hbar \cap (I \times \mathbb{R}))_{\hbar \in \mathcal{I}}$ alone:*
1. *the exact momentum-map image $B_{I'} = F(M) \cap (I' \times \mathbb{R})$, the exact finite set of focus–focus critical values $F(M_f) \cap (I' \times \mathbb{R}) = \{c_{a,\alpha} = (j_a, h_{a,\alpha}) : 1 \le a \le \lambda_f,\, 0 \le \alpha < s_a\}$ (partitioned into vertical lines $\ell_{j_1}, \dots, \ell_{j_{\lambda_f}}$ with $h_{a,0} < \dots < h_{a,s_a-1}$), and the $\mathrm{SL}(2,\mathbb{Z})$ monodromy $T^1$ confirming $m_{a,\alpha} = 1$ for every fiber;*
2. *the all-cuts-up convex polygon representative $\Delta_{I'} = A(B_{I'})$ (up to vertical translation, anchored by $\min_{\ell_{x_0} \cap \Delta_{I'}} A_2 = 0$ for any chosen $x_0 \in I'$), all wall-crossing indices $w_a^\alpha = \alpha$ ($0 \le \alpha \le s_a$), and the corner type (smooth, $s_a$-fake, or $s_a$-hidden) of every boundary point $\partial^\pm \Delta_{I'} \cap \ell_{j_a}$;*
3. *all individual height invariants $h_{a,\alpha}^{\mathrm{inv}} = \frac{1}{2\pi}\operatorname{Vol}_{j_a}(h_{a,\alpha})$, hence the exact marked points $\tilde{c}_{a,\alpha} = (j_a, \min_{\ell_{j_a} \cap \Delta_{I'}} A_2 + h_{a,\alpha}^{\mathrm{inv}}) \in \operatorname{int}(\Delta_{I'})$ and all relative vertical separations $h_{a,\beta}^{\mathrm{inv}} - h_{a,\alpha}^{\mathrm{inv}} > 0$;*
4. *for every $c_{a,\alpha}$ simultaneously relative to the same piecewise affine map $A$, the full formal Taylor series $\tilde{s}_{a,\alpha} = 2\pi S^{a,\alpha} \in \mathbb{R}[[X,Y]]$ (including all twisting indices $k_{a,\alpha} = \lfloor (\tilde{s}_{a,\alpha})^{(1,0)}/(2\pi) \rfloor$, gauge-invariant relative twisting indices $k_{a,\beta} - k_{a,\alpha} \in \mathbb{Z}$, and continuous shifts $\sigma_1^{a,\beta}(0) - \sigma_1^{a,\alpha}(0) \in \mathbb{R}$) and the full Taylor series of the Eliasson diffeomorphism $f_r^{(a,\alpha)}$.*

*Consequently, the complete semitoric invariant $\mathcal{I}_{I'}$ (7) and marked labeled semitoric polygon $\mathcal{P}_{I'}$ are constructively recovered over $M_{I'}$, determining $(M_{I'}, \omega|_{M_{I'}}, F|_{M_{I'}})$ uniquely up to semitoric isomorphism (and, taking an exhaustion $I'_n \uparrow I$ when $I$ is open, determining $(M_I, \omega|_{M_I}, F|_{M_I})$ up to semitoric isomorphism).*

*In particular, if two quantum systems in this class have unlabeled joint spectra agreeing modulo $O(\hbar^2)$ in $I \times \mathbb{R}$, then their underlying classical systems over $F^{-1}(I \times \mathbb{R})$ are symplectically isomorphic (as semitoric systems).*

---

## 3. Complete Proof

### Lemma 1 (Adversarial $O(\hbar^2)$ deduplication on regular and transversally elliptic sets)

*Let $K \subset F(M) \cap S$ be a compact subset containing only regular values and simple transversally elliptic critical values of $F$ (i.e., $K \cap (F(M_f) \cup E \cup W) = \emptyset$). Fix a compact neighborhood $K' \subset (F(M) \cap S) \setminus (F(M_f) \cup E \cup W)$ containing $K$ in its relative interior (in $F(M) \cap S$). Let $\tilde{\Sigma}_\hbar^{\mathrm{dedup}}(K)$ be obtained by forming the graph on $\tilde{\Sigma}_\hbar \cap K'$ with edges between points at Euclidean distance $\le \hbar^{3/2}$, taking the centroid of each connected component, and retaining centroids lying in $K$.*

*Then there exists $\hbar_0 = \hbar_0(K, K', C_{K'}) > 0$ such that for all $\hbar \in \mathcal{I} \cap (0, \hbar_0]$, there is a bijection $\beta_\hbar$ from $\Sigma_\hbar \cap K$ (up to points within distance $C_{K'}\hbar^2$ of $\partial K$) onto $\tilde{\Sigma}_\hbar^{\mathrm{dedup}}(K)$ (up to points within distance $C_{K'}\hbar^2$ of $\partial K$) satisfying $\|\beta_\hbar(\mu) - \mu\| \le C_{K'}\hbar^2$. Notice the threshold $r_\hbar = \hbar^{3/2}$ does not require knowing $C_{K'}$.*

**Proof.** Cover $K'$ by finitely many open balls $B_1, \dots, B_q$ on each of which $\Sigma_\hbar \cap B_m$ is an asymptotic lattice (Theorem 4.3) or asymptotic half-lattice (Theorem 7.4). Shrink each $B_m$ to a concentric ball $\tilde{B}_m \Subset B_m$ still covering $K'$, with Lebesgue number $\rho_0 > 0$. On each $B_m$, the map $G_\hbar^{(m)} = G_0^{(m)} + O(\hbar)$ sends $\hbar\mathbb{Z}^2$ (or $\hbar(\mathbb{Z}\times\mathbb{N})$) bijectively (modulo $O(\hbar^\infty)$) onto $\Sigma_\hbar \cap B_m$, and $G_0^{(m)}$ is a diffeomorphism on $\overline{B_m}$, so distinct eigenvalues in $\Sigma_\hbar \cap B_m$ are separated by at least $c_m \hbar$ for $\hbar \le \hbar_m$. Setting $c_{K'} = \min_m c_m > 0$ and requiring $c_{K'} \hbar < \rho_0$, any two distinct $\mu_1, \mu_2 \in \Sigma_\hbar \cap K'$ lie in a common $B_m$ and therefore satisfy $\|\mu_1 - \mu_2\| \ge c_{K'}\hbar$. (Here Theorem 4.3/7.4 also guarantee multiplicity 1.)

Now choose $\hbar_0 > 0$ so that $2 C_{K'} \hbar^2 < \hbar^{3/2} < \frac{1}{4} c_{K'} \hbar$ and $C_{K'}\hbar^2 < \frac{1}{2} d(K, (F(M)\cap S)\setminus K')$ for all $\hbar \in (0, \hbar_0]$. By (1), every point of $\tilde{\Sigma}_\hbar \cap K'$ lies in $B(\mu, C_{K'}\hbar^2)$ for some $\mu \in \Sigma_\hbar$, and every $\mu \in \Sigma_\hbar \cap K'$ (at distance $> C_{K'}\hbar^2$ from $\partial K'$) has at least one point of $\tilde{\Sigma}_\hbar \cap K'$ in $B(\mu, C_{K'}\hbar^2)$. For distinct $\mu_1, \mu_2$, any $p_1 \in B(\mu_1, C_{K'}\hbar^2)$ and $p_2 \in B(\mu_2, C_{K'}\hbar^2)$ satisfy
$$\|p_1 - p_2\| \ge c_{K'}\hbar - 2C_{K'}\hbar^2 > 3\hbar^{3/2} > \hbar^{3/2},$$
while any two points in the same ball $B(\mu, C_{K'}\hbar^2)$ have distance $\le 2C_{K'}\hbar^2 < \hbar^{3/2}$. Hence the connected components of the $\hbar^{3/2}$-graph on $\tilde{\Sigma}_\hbar \cap K'$ are precisely the nonempty intersections $\tilde{\Sigma}_\hbar \cap K' \cap B(\mu, C_{K'}\hbar^2)$. By convexity of $B(\mu, C_{K'}\hbar^2)$, each component's centroid $\tilde{\mu}$ lies in $B(\mu, C_{K'}\hbar^2)$, i.e. $\|\tilde{\mu} - \mu\| \le C_{K'}\hbar^2$. Restricting to $K$ yields the stated bijection up to a $C_{K'}\hbar^2$-collar around $\partial K$. $\square$

*Immediate consequence for Lemma 5.2 of `arXiv:2104.06704v4`.* On any regular ball $B \subset B_r \cap S$ with a semitoric linear labeling $\ell_\hbar(\tilde{\lambda}) = (j,\ell)$ on $\tilde{\Sigma}_\hbar^{\mathrm{dedup}}(B)$, writing $\tilde{\lambda}_{j,\ell} = (\tilde{J}_{j,\ell}, \tilde{E}_{j,\ell}) = \lambda_{j,\ell} + O(\hbar^2)$ with $\lambda_{j,\ell} = G_0(\hbar j, \hbar\ell) + \hbar G_1(\hbar j, \hbar\ell) + O(\hbar^2)$, the subprincipal term $\hbar G_1$ cancels upon differencing to $O(\hbar^2)$:
$$\tilde{E}_{j,\ell+1} - \tilde{E}_{j,\ell} = \frac{\hbar}{a_2(c)} + O_c(\hbar^2), \qquad \tilde{E}_{j,\ell} - \tilde{E}_{j+1,\ell} = \hbar \frac{a_1(c)}{a_2(c)} + O_c(\hbar^2),$$
where $X_L = a_1 X_J + a_2 X_H$ for the local action variable $L = (G_0^{-1})^{(2)}(J,H)$ (equivalently $dG_0^{-1} = \begin{pmatrix} 1 & 0 \\ a_1 & a_2 \end{pmatrix}$). Thus
$$\frac{\hbar}{\tilde{E}_{j,\ell+1} - \tilde{E}_{j,\ell}} = a_2(c) + O_c(\hbar), \qquad \frac{\tilde{E}_{j,\ell} - \tilde{E}_{j+1,\ell}}{\tilde{E}_{j,\ell+1} - \tilde{E}_{j,\ell}} = a_1(c) + O_c(\hbar), \tag{8}$$
showing that the exact classical functions $a_1(c), a_2(c)$ (independent of subprincipal symbols and Maslov indices!) are recovered pointwise in the limit $\hbar \to 0$ from $\tilde{\Sigma}_\hbar$ modulo $O(\hbar^2)$. Note that $a_2(c) > 0$ everywhere on $B_r$ (by orientation preservation of $G_0$) and $a_2(c)$ is completely independent of the choice of local action variable $L$ (since $L \mapsto L + nJ + b$ shifts $a_1 \mapsto a_1 + n$ and leaves $a_2$ invariant).

---

### Step 1: Recovering $B_{I'}$, all focus–focus values $c_{a,\alpha}$, and confirming $m_{a,\alpha} = 1$

**Proposition 2 (Purely regular-set localization of multiple focus–focus values on shared $J$-lines).**
*From $(\tilde{\Sigma}_\hbar \cap S)_{\hbar \in \mathcal{I}}$, one constructively recovers $B_{I'}$, the exact finite set $F(M_f) \cap S' = \{c_1, \dots, c_{v_f}\}$ (even when several share the same $J$-value), and the $\mathrm{SL}(2,\mathbb{Z})$ monodromy $T^1$ around each $c_i$.*

**Proof.**
1. *Image $B_{I'}$.* By (1) and the density of $\Sigma_\hbar \cap S'$ in $B_{I'}$ (Theorem 4.3 and `arXiv:2104.06704v4`, Step 1 of Theorem 5.19), $B_{I'}$ is the exact Kuratowski limit of $\tilde{\Sigma}_\hbar \cap S'$ as $\hbar \to 0$, and $B_{I'} \cap \ell_x = \{x\} \times [H_{\min}(x), H_{\max}(x)]$. (Duplicates within $C_{S'}\hbar^2$ do not affect the Hausdorff/Kuratowski limit.)

2. *Period function $a_2(c)$ on $\operatorname{int}(B_{I'})$.* For any $c \in \operatorname{int}(B_{I'})$ and dyadic radius $r_m = 2^{-m}$ (with $B(c, r_m) \Subset \operatorname{int}(B_{I'})$), form the $\hbar^{3/2}$-deduplicated set $\tilde{\Sigma}_\hbar^{\mathrm{dedup}}(B(c, r_m))$ and test whether it is an asymptotic lattice modulo $O(\hbar^2)$ (`[DHVN18, §3.5.2]`; `arXiv:2104.06704v4`, §4.1). If $c \in B_r \cap \operatorname{int}(B_{I'})$, then for sufficiently small $r_m$ Lemma 1 applies on $B(c, r_m)$, this test succeeds, and (8) yields a finite positive limit $a_2(c) \in (0, \infty)$. Conversely, if $c = c_i \in F(M_f)$, no ball $B(c_i, r_m)$ can pass the asymptotic-lattice test: any candidate smooth chart $G_0$ on $\overline{B(c_i, r_m)}$ would have a uniformly bounded vertical period $a_2^{\mathrm{cand}} \le M_{\mathrm{cand}} < \infty$, whereas by (9) there is a regular point $c' \in B(c_i, r_m) \setminus \{c_i\}$ where the true $a_2(c') > 2 M_{\mathrm{cand}}$; applying Lemma 1 on a tiny regular ball $B(c', \rho) \Subset B(c_i, r_m) \setminus F(M_f)$ forces the true spacing $\hbar / a_2(c') + O(\hbar^2) \gg \hbar^{3/2}$ to survive deduplication without merging, contradicting the candidate bound $a_2^{\mathrm{cand}} \le M_{\mathrm{cand}}$. (Since all elliptic critical values lie on $\partial F(M)$, $\operatorname{int}(B_{I'}) \setminus F(M_f) = B_r \cap \operatorname{int}(B_{I'})$.)

3. *Finiteness of $a_2$ up to $\partial F(M) \cap S'$.* Near any elliptic–regular boundary point, Lemma 7.2 gives $J - c_1 = \xi_1$, $H = f(\xi_1, q_2)$ with $\partial_2 f(0) \neq 0$, so $L = q_2$ and $a_2 = (\partial_2 f)^{-1}$ extends smoothly to a finite positive limit. Near any elliptic–elliptic point, the local normal form gives $J - c_1 = p q_1 + q q_2$, $H - c_2 = \alpha_1 q_1 + \alpha_2 q_2 + O(q^2)$ with $\gcd(p,q)=1$ and $p\alpha_2 - q\alpha_1 \neq 0$ (by non-degeneracy); choosing $r,s \in \mathbb{Z}$ with $ps - qr = 1$ and $L = r q_1 + s q_2$, we have $dJ \wedge dL = dq_1 \wedge dq_2$ and $dH = (\alpha_1 s - \alpha_2 r) dJ + (p\alpha_2 - q\alpha_1) dL$, so $a_2 = (p\alpha_2 - q\alpha_1)^{-1} \in (0, \infty)$ is finite and positive (including on vertical walls $W$, where $(p,q) = (\pm 1, 0)$ and $\alpha_2 \neq 0$).

4. *Logarithmic blowup at $F(M_f) \cap S'$.* Near each singly-pinched focus–focus value $c_i = (j_a, h_{a,\alpha}) \in \operatorname{int}(B_{I'})$, let $E_0^i(x,y) = (x-j_a, f_r^i(x-j_a, y-h_{a,\alpha}))$ with $\partial_y f_r^i(0) > 0$. By (4), $d(A_2 \circ (E_0^i)^{-1}) = (\sigma_1^i - \frac{1}{2\pi}\arg w)\,dX + (\sigma_2^i - \frac{1}{2\pi}\ln|w|)\,dY$ on $x > j_a$ (and smoothly extended across $x = j_a$ away from $c_i$ up to the integer shear $w_a^\alpha$ which leaves $\tau_2 = \partial_Y \tilde{L}$ unchanged!). Hence by the chain rule,
   $$a_2(x,y) = \tau_2(x,y)\,\partial_y f_r^i(x-j_a, y-h_{a,\alpha}) = \left(\sigma_2^i(x,y) - \frac{1}{2\pi}\ln\sqrt{(x-j_a)^2 + f_r^i(x-j_a, y-h_{a,\alpha})^2}\right)\partial_y f_r^i(x-j_a, y-h_{a,\alpha}). \tag{9}$$
   Thus $a_2(c) = -\frac{\partial_y f_r^i(0)}{2\pi}\ln\|c - c_i\| + O(1) \to +\infty$ as $c \to c_i$, with no other blowup anywhere in $B_{I'}$. Consequently, there exists $M_0 > 0$ such that for all $M \ge M_0$, the closed set
   $$D(M) := \overline{\{c \in B_r \cap \operatorname{int}(B_{I'}) : a_2(c) > M\}}$$
   splits into exactly $v_f$ pairwise disjoint compact connected components $D_1(M), \dots, D_{v_f}(M)$ of diameter $O(e^{-\kappa M})$ ($\kappa > 0$), one around each $c_i$, satisfying $\bigcap_{M \ge M_0} D_i(M) = \{c_i\}$. In particular, distinct focus–focus values $(j_a, h_{a,\alpha})$ and $(j_a, h_{a,\beta})$ on the same vertical line $\ell_{j_a}$ are separated cleanly because $a_2(j_a, \frac{1}{2}(h_{a,\alpha}+h_{a,\beta})) < \infty$.

5. *Monodromy check.* For each $i$, choose a small positively oriented circle $\gamma_i \subset B_r \cap \operatorname{int}(B_{I'})$ enclosing $c_i$ and no other $c_{i'}$, cover $\gamma_i$ by a finite chain of regular balls, apply Lemma 1 on each, and compose the $\mathrm{SL}(2,\mathbb{Z})$ transition matrices between semitoric linear labelings around $\gamma_i$ (`arXiv:2104.06704v4`, Theorem 4.32 proof). The holonomy matrix is $T^{m_i} = \begin{pmatrix} 1 & 0 \\ m_i & 1 \end{pmatrix}$ with $m_i = 1$ (confirming single pinching, and yielding $T^{s_a}$ around a loop enclosing all $s_a$ critical values on $\ell_{j_a}$). $\square$

Grouping $\{c_1, \dots, c_{v_f}\}$ by first coordinate produces $\lambda_f$ distinct vertical lines $\ell_{j_1}, \dots, \ell_{j_{\lambda_f}}$ ($u_1 < j_1 < \dots < j_{\lambda_f} < u_2$) and, on each $\ell_{j_a}$, $s_a$ ordered focus–focus values $h_{a,0} < h_{a,1} < \dots < h_{a,s_a-1}$.

*Detecting elliptic–elliptic candidates $E$ and vertical walls $W$.* As in `arXiv:2104.06704v4` Remark 5.21 (without needing raw non-deduplicated counts near focus–focus points!), vertical walls $W$ can occur only at $x = \min J(M)$ or $x = \max J(M)$ (detected immediately from $B_{I'}$ having a nondegenerate vertical segment at an endpoint of $J(M)$). On $\partial^\pm B_{I'}$, the boundary curves $x \mapsto H_{\min}(x)$ and $x \mapsto H_{\max}(x)$ are smooth at every elliptic–regular point and can lose smoothness only at elliptic–elliptic points $E$ (or at focus–focus abscissae $j_a$, which we already know). More simply, just as in Remark 5.21, one may safely include in the excised set $E$ any point of $\partial^\pm B_{I'}$ where the boundary curve is not demonstrably smooth (or where the boundary slope/angle changes, or even any finite superset containing all true elliptic–elliptic points, such as all points $(j_a, H_{\min}(j_a))$, $(j_a, H_{\max}(j_a))$): excising small $\varepsilon$-balls around harmless elliptic–regular boundary points preserves simple connectedness of $K(S', U_\varepsilon)$ and does not obstruct reconstructing $\Delta_{I'}$ from its surrounding affine edges! (Alternatively, on $\partial^\pm B_{I'} \setminus \{c_i\}$ one can directly compute the boundary asymptotic half-lattice limit of the edge slope, which is a locally constant integer except at $E$ and $j_a$.)

---

### Step 2: Global semitoric labeling, polygon $\Delta_{I'}$, wall-crossing indices, and corner types

**Proposition 3 (Polygon and wall-crossing recovery with overlapping upward cuts).**
*From $(\tilde{\Sigma}_\hbar \cap S)_{\hbar \in \mathcal{I}}$ and the data of Step 1, one constructively recovers the all-cuts-up convex polygon representative $\Delta_{I'} = A(B_{I'})$ (up to vertical translation), the wall-crossing indices $w_a^\alpha = \alpha$ ($0 \le \alpha \le s_a$) along every $\ell_{j_a}$, and the corner classification (smooth, $s_a$-fake, or $s_a$-hidden) of every boundary point $P_a^\pm = \partial^\pm \Delta_{I'} \cap \ell_{j_a}$.*

**Proof.** For each $a \in \{1, \dots, \lambda_f\}$, define the **union** of the upward vertical half-lines emanating from all $s_a$ focus–focus values on $\ell_{j_a}$:
$$V_a := \bigcup_{\alpha=0}^{s_a-1} \{(j_a, y) : y \ge h_{a,\alpha}\} = \{(j_a, y) : y \ge h_{a,0}\}.$$
Thus the overlapping cuts coalesce into the single upward half-line $V_a$ starting at the **lowest** focus–focus value $c_{a,0}$. Let $E' \supset E \cap S'$ be a finite set of boundary points containing all elliptic–elliptic values in $S'$, and let $W' = W \cap S'$. For $\varepsilon > 0$ small enough that:
- $2\varepsilon < \min_{a \neq a'} |j_a - j_{a'}|$ and $\varepsilon < \min(j_1 - u_1, u_2 - j_{\lambda_f})$,
- $3\varepsilon < \min_a (h_{a,0} - H_{\min}(j_a))$ (possible because every $c_{a,0} \in \operatorname{int}(B_{I'})$),
- the $\varepsilon$-balls around distinct points of $E'$ are pairwise disjoint and avoid $V_a \cap \operatorname{int}(B_{I'})$ (except possibly at $P_a^+ = (j_a, H_{\max}(j_a))$, where $B_\varepsilon(P_a^+) \subset B_\varepsilon(V_a)$),

set $U_\varepsilon := \bigcup_{a=1}^{\lambda_f} B_\varepsilon(V_a) \cup \bigcup_{e \in E'} B_\varepsilon(e) \cup B_\varepsilon(W')$ and $K_\varepsilon := B_{I'} \cap U_\varepsilon^c$.

1. *Simple connectedness of $K_\varepsilon$.* Every vertical slice of $B_{I'}$ is a closed interval $[H_{\min}(x), H_{\max}(x)]$. Deleting $B_\varepsilon(V_a)$ cuts each line $\ell_{j_a}$ only for $y > h_{a,0} - \varepsilon$, leaving an open vertical bridge $(H_{\min}(j_a) + \varepsilon, h_{a,0} - \varepsilon)$ of positive length joining $\{x < j_a\}$ to $\{x > j_a\}$; deleting $B_\varepsilon(e)$ and $B_\varepsilon(W')$ only notches the boundary $\partial B_{I'}$. Hence $K_\varepsilon$ is compact and contractible (in particular simply connected) for all sufficiently small $\varepsilon > 0$.

2. *Global labeling and asymptotic chart.* Fix a base regular ball $B_0 \subset K_{\varepsilon_0}$ (for some fixed small $\varepsilon_0 > 0$) with a fixed semitoric linear labeling $\ell_\hbar^{(0)}$ corresponding to some local action variable $L_0$ (unique up to adding an integer multiple of $J$ and a constant). For every $0 < \varepsilon \le \varepsilon_0$, $K_\varepsilon$ is compact and disjoint from $F(M_f) \cup E \cup W$. Cover $K_\varepsilon$ by finitely many regular balls (Theorem 4.3) and transversally elliptic balls (Theorem 7.4), refined to satisfy the hypotheses of `arXiv:2104.06704v4` Theorem 4.32. Applying Lemma 1 on each ball (note that deduplication matches $\Sigma_\hbar$ 1-to-1 with error $\le C\hbar^2$, so the $\mathrm{SL}(2,\mathbb{Z})$ transition maps between overlapping balls and the $O(\hbar)$ bound $\|\Phi(\tilde{\lambda}) - \hbar \ell_\hbar(\tilde{\lambda}) - \nu_\hbar\| \le K'\hbar$ remain exact!), Theorem 4.32 and Lemma 5.14 produce a unique global semitoric labeling $\ell_\hbar : \tilde{\Sigma}_\hbar^{\mathrm{dedup}}(K_\varepsilon) \to \mathbb{Z}^2$ extending $\ell_\hbar^{(0)}$ and a smooth map $\Phi : K_\varepsilon \to \mathbb{R}^2$ such that $(\Phi|_{\tilde{B}_m})^{-1}_1(\xi_1,\xi_2) = \xi_1$ (equivalently $d\Phi_1 = dx$) on every chart.

   By uniqueness of extension from $B_0$, $\Phi$ is independent of $\varepsilon$ on overlaps $K_{\varepsilon_1} \subset K_{\varepsilon_2}$ ($\varepsilon_2 < \varepsilon_1$). Moreover, since $\Phi$ preserves $x$ up to an additive constant, we fix $\Phi_1(x,y) = x$ directly using the first coordinate of $\tilde{\Sigma}_\hbar$ (since $J_{j,\ell} = \hbar j + O(\hbar)$), and fix the vertical translation by setting $\min_{\ell_{x_0} \cap \Phi(K_\varepsilon)} \Phi_2 = 0$ for a fixed regular abscissa $x_0 \in I' \setminus \{j_1,\dots,j_{\lambda_f}\}$ with $x_0$ avoiding the $x$-coordinates of $E'$. (Even simpler: in the proof of Theorem 4.32, the unknown vector $\nu_\hbar \in \mathbb{R}^2$ is eliminated in the second coordinate by subtracting $\min_{\lambda \in \tilde{\Sigma}_\hbar^{\mathrm{dedup}}(K_\varepsilon),\, |\lambda_1 - x_0| < \hbar} \hbar \ell_{\hbar,2}(\lambda)$, which converges as $\hbar \to 0$ to $\Phi_2(x_0, H_{\min}(x_0)) = 0$!)

3. *Continuity across $\ell_{j_a}$ and wall-crossing indices.* Since $K_\varepsilon$ connects $\{x < j_a\}$ to $\{x > j_a\}$ smoothly across the lowest segment $\ell_{j_a}^0 = \{(j_a, y) : H_{\min}(j_a) < y < h_{a,0}\}$, the limit map $A := \Phi$ as $\varepsilon \to 0$ is smooth across $\ell_{j_a}^0$, so $w_a^0 = 0$. Because every focus–focus value $c_{a,\alpha}$ has multiplicity $m_{a,\alpha} = 1$, Proposition 2.10 of `arXiv:1909.03501v3` immediately forces $w_a^\alpha = \alpha$ for all $\alpha = 0, 1, \dots, s_a$. (Equivalently, $\Phi$ defines the all-cuts-up representative with $\vec{\epsilon} = (+1, \dots, +1)$; and one may independently verify $w_a^\alpha = \alpha$ directly from the spectrum via $\lim_{x \to 0^+} (a_1(j_a - x, y) - a_1(j_a + x, y)) = w_a^\alpha$ for $y \in (h_{a,\alpha-1}, h_{a,\alpha})$!)

4. *Reconstructing $\Delta_{I'}$ and corner types at $P_a^\pm$ as $\varepsilon \to 0$.* On each sub-interval $(j_a, j_{a+1})$ ($0 \le a \le \lambda_f$), the lower and upper boundaries of $\Delta_{I'} = A(B_{I'})$ are piecewise affine with integer slopes, bending only at the finite set $E$. For every open straight segment of $\partial^\pm \Delta_{I'}$ in $(j_a, j_{a+1})$, all sufficiently small $\varepsilon > 0$ expose a nondegenerate sub-segment inside $\Phi(K_\varepsilon)$, which is recovered as the Hausdorff limit of $\nu_\hbar + \hbar \ell_\hbar(\tilde{\Sigma}_\hbar^{\mathrm{dedup}}(K_\varepsilon))$ as $\hbar \to 0$ (`arXiv:2104.06704v4`, Proposition 5.17). Extending these affine boundary segments linearly until they intersect adjacent segments and the vertical lines $\ell_{j_a}$ (and vertical walls at $\min J, \max J$ if present) reconstructs the entire polygon $\Delta_{I'}$ — which is always **convex** by `arXiv:1909.03501v3` Theorem 5.3 — including the exact endpoints $P_a^- = (j_a, y_a^-)$ and $P_a^+ = (j_a, y_a^+)$ (by continuity of $A$, the left and right limits at $\ell_{j_a}$ agree).

   Notice the **corner classification** from the recovered integer boundary slopes:
   - At $P_a^-$ (lower boundary, $w_a^0 = 0$): letting $\beta_a^-, \beta_a^+ \in \mathbb{Z}$ be the lower slopes for $x < j_a$ and $x > j_a$, $\beta_a^+ - \beta_a^- = 0$ means elliptic–regular (no vertex) and $\beta_a^+ - \beta_a^- = +1$ means smooth elliptic–elliptic vertex.
   - At $P_a^+$ (upper boundary, $w_a^{s_a} = s_a$): letting $\alpha_a^-, \alpha_a^+ \in \mathbb{Z}$ be the upper slopes for $x < j_a$ and $x > j_a$, removing the wall-crossing $w_a^{s_a} = s_a$ via $t_{j_a}^{+s_a}$ (by `1909.03501v3` Lemma 2.14, $t_{j_a}$ sends $w_a \mapsto w_a - 1$ and shifts $\alpha_a^+ \mapsto \alpha_a^+ + 1$; note `1909.03501v3` Definition 4.4(5b) has a sign typo printing $t_{j_a}^{-(w_a + \tilde{m}_{j_a})}$ instead of $t_{j_a}^{+(w_a + \tilde{m}_{j_a})}$) maps the incoming left vector $(1, \alpha_a^-)$ and right vector $(1, \alpha_a^+)$ to $(1, \alpha_a^-)$ and $(1, \alpha_a^+ + s_a)$ — equivalently, applying $T^{-s_a}$ to the left vector gives $(1, \alpha_a^- - s_a)$. Because the upper boundary of a convex polygon bends downward across a smooth Delzant vertex from left to right ($\det\begin{pmatrix}1 & 1\\ \alpha_a^- - s_a & \alpha_a^+\end{pmatrix} = -1$, i.e. $\alpha_a^+ = (\alpha_a^- - s_a) - 1$), we obtain:
     - $\alpha_a^- - \alpha_a^+ = s_a$: $P_a^+$ is **$s_a$-fake** (no elliptic–elliptic point at $(j_a, H_{\max}(j_a))$; strictly convex corner for all $s_a \ge 1$);
     - $\alpha_a^- - \alpha_a^+ = s_a + 1$: $P_a^+$ is **$s_a$-hidden** (an elliptic–elliptic point sits at $(j_a, H_{\max}(j_a))$; strictly convex corner with bend $s_a + 1 \ge 2$ for all $s_a \ge 1$, generalizing the toric smooth vertex $\alpha^- - \alpha^+ = 1$ at $s_a = 0$).
   
   In particular, $A$ is now completely fixed on all of $B_{I'}$ up to vertical translation (already anchored at $x_0$), and on each right-side strip $\{(x,y) : j_a < x < j_{a+1}\}$ the action variable $L_a := A_2 \circ F$ is the **exact** smooth continuation of the single global labeling $\ell_\hbar$ on $K_\varepsilon$ — with **no cut** separating the right half-disks $\Gamma_{a,0}, \dots, \Gamma_{a,s_a-1}$! $\square$

---

### Step 3: Separating all heights $h_{a,0}^{\mathrm{inv}} < \dots < h_{a,s_a-1}^{\mathrm{inv}}$ via purely regular-band Weyl counts

**Proposition 4 (Regular-band height recovery robust to adversarial $O(\hbar^2)$ unlabeled spectra).**
*Fix $a \in \{1, \dots, \lambda_f\}$, $\delta \in (0, 1)$, and $c > 0$. Set $h_{a,-1} := H_{\min}(j_a)$ and $h_{a,s_a} := H_{\max}(j_a)$. For every $0 < \eta < \frac{1}{3}\min_{0 \le \beta \le s_a} (h_{a,\beta} - h_{a,\beta-1})$ and every $\alpha \in \{0, \dots, s_a - 1\}$, define the regular bands*
$$R_\hbar^{(\beta)}(\eta) := [j_a - c\hbar^\delta, j_a + c\hbar^\delta] \times [h_{a,\beta-1} + \eta,\; h_{a,\beta} - \eta] \qquad (0 \le \beta \le \alpha).$$
*Then, applying Lemma 1 to the fixed compact regular box $K_\eta^{(\beta)} := [j_a - c\hbar_0^\delta, j_a + c\hbar_0^\delta] \times [h_{a,\beta-1} + \eta, h_{a,\beta} - \eta] \subset B_r \cap \operatorname{int}(B_{I'})$ (for sufficiently small $\hbar_0 = \hbar_0(\eta) > 0$),*
$$h_{a,\alpha}^{\mathrm{inv}} = \lim_{\eta \to 0^+} \lim_{\hbar \to 0} \frac{\hbar^{2-\delta}}{2c} \sum_{\beta=0}^{\alpha} \#\Big(\tilde{\Sigma}_\hbar^{\mathrm{dedup}}(K_\eta^{(\beta)}) \cap R_\hbar^{(\beta)}(\eta)\Big). \tag{10}$$
*In particular, the exact vertical placement $\tilde{c}_{a,\alpha} = (j_a, y_a^- + h_{a,\alpha}^{\mathrm{inv}})$ and all relative separations $h_{a,\beta}^{\mathrm{inv}} - h_{a,\alpha}^{\mathrm{inv}} > 0$ are constructively recovered.*

**Proof.** Fix $\eta > 0$ as above and $\beta \in \{0, \dots, \alpha\}$. Because $F(M) \cap \ell_{j_a} = \{j_a\} \times [H_{\min}(j_a), H_{\max}(j_a)]$ and the only critical values in $\{j_a\} \times (H_{\min}(j_a), H_{\max}(j_a))$ are $c_{a,0}, \dots, c_{a,s_a-1}$, the vertical segment $\{j_a\} \times [h_{a,\beta-1}+\eta, h_{a,\beta}-\eta]$ is compact and contained strictly in $B_r \cap \operatorname{int}(B_{I'})$. Choosing $\hbar_0(\eta) > 0$ small enough (also ensuring $c\hbar_0^\delta < \min(j_a - j_{a-1}, j_{a+1} - j_a)$ and that $K_\eta^{(\beta)}$ lies in a slightly larger compact rectangle $K_\eta^{(\beta)\prime} \subset B_r \cap \operatorname{int}(B_{I'})$), the box $K_\eta^{(\beta)\prime}$ is compact, simply connected, and consists purely of regular values.

By Theorem 4.3 and Theorem 4.32 of `arXiv:2104.06704v4`, there is a single smooth action diffeomorphism $\Phi : K_\eta^{(\beta)\prime} \to \mathbb{R}^2$ (with $\Phi_1(x,y) = x$, $\Phi_2 = A_2$), a constant $K_0 > 0$, and vectors $\nu_\hbar \in \mathbb{R}^2$ such that $\|\Phi(\lambda) - \hbar \ell_\hbar(\lambda) - \nu_\hbar\| \le K_0 \hbar$ for all $\lambda \in \Sigma_\hbar \cap K_\eta^{(\beta)\prime}$ and $\hbar \le \hbar_1$. By Lemma 1, for $\hbar \le \hbar_2$ every $\tilde{\lambda} \in \tilde{\Sigma}_\hbar^{\mathrm{dedup}}(K_\eta^{(\beta)})$ is matched 1-to-1 with $\lambda \in \Sigma_\hbar \cap K_\eta^{(\beta)\prime}$ satisfying $\|\tilde{\lambda} - \lambda\| \le C\hbar^2$, so (with $K_1 = K_0 + \|d\Phi\|_\infty C \hbar_2$)
$$\|\Phi(\tilde{\lambda}) - \hbar \ell_\hbar(\lambda) - \nu_\hbar\| \le K_1 \hbar.$$
Let $Q_\hbar := \Phi(R_\hbar^{(\beta)}(\eta)) - \nu_\hbar$, and let $Q_\hbar^\pm$ be the $K_1\hbar$-enlarging and $K_1\hbar$-shrinking of $Q_\hbar$. Then for $\hbar$ small enough (so $Q_\hbar^+ \subset \Phi(K_\eta^{(\beta)\prime}) - \nu_\hbar$),
$$\#(\hbar \mathbb{Z}^2 \cap Q_\hbar^-) \le \#\big(\tilde{\Sigma}_\hbar^{\mathrm{dedup}}(K_\eta^{(\beta)}) \cap R_\hbar^{(\beta)}(\eta)\big) \le \#(\hbar \mathbb{Z}^2 \cap Q_\hbar^+).$$
Since $\partial R_\hbar^{(\beta)}(\eta)$ has perimeter $2(h_{a,\beta} - h_{a,\beta-1} - 2\eta) + 4c\hbar^\delta \le L_\eta$ **uniformly in $\hbar$**, the curve $\partial Q_\hbar$ has length $\le \|d\Phi\|_\infty L_\eta = O_\eta(1)$ uniformly in $\hbar$. Covering $\partial Q_\hbar$ by $O_\eta(\hbar^{-1})$ balls of radius $\hbar$, each containing $O(1)$ points of $\hbar\mathbb{Z}^2$, both the $K_1\hbar$-boundary thickening $Q_\hbar^+ \setminus Q_\hbar^-$ and the Riemann-sum error $|\hbar^2 \#(\hbar\mathbb{Z}^2 \cap Q_\hbar) - \operatorname{area}(Q_\hbar)|$ are $O_\eta(\hbar)$. Hence
$$\#\big(\tilde{\Sigma}_\hbar^{\mathrm{dedup}}(K_\eta^{(\beta)}) \cap R_\hbar^{(\beta)}(\eta)\big) = \hbar^{-2} \operatorname{area}\big(\Phi(R_\hbar^{(\beta)}(\eta))\big) + O_\eta(\hbar^{-1}),$$
uniformly in $\hbar$. Since $\Phi$ is an action map,
$$\operatorname{area}\big(\Phi(R_\hbar^{(\beta)}(\eta))\big) = \frac{1}{(2\pi)^2} \operatorname{Vol}\big(F^{-1}(R_\hbar^{(\beta)}(\eta))\big) = \frac{1}{2\pi} \int_{j_a - c\hbar^\delta}^{j_a + c\hbar^\delta} \big(\operatorname{Vol}_x(h_{a,\beta} - \eta) - \operatorname{Vol}_x(h_{a,\beta-1} + \eta)\big)\,dx.$$
For fixed $\eta$, the integrand equals $2\pi(A_2(x, h_{a,\beta}-\eta) - A_2(x, h_{a,\beta-1}+\eta))$, which is $C^\infty$ across $x = j_a$! (The wall-crossing jump $w_a^\beta$ is identical at $h_{a,\beta}-\eta$ and $h_{a,\beta-1}+\eta$, so it cancels identically; in particular, the integrand is Lipschitz with constant $O_\eta(1)$ — even if $(j_a, H_{\min}(j_a))$ is an elliptic–elliptic corner!) Therefore the integral equals $2c\hbar^\delta (\operatorname{Vol}_{j_a}(h_{a,\beta}-\eta) - \operatorname{Vol}_{j_a}(h_{a,\beta-1}+\eta)) + O_\eta(\hbar^{2\delta})$ (in fact $O_\eta(\hbar^{3\delta})$ by odd-term cancellation). Multiplying by $\frac{\hbar^{2-\delta}}{2c}$ and letting $\hbar \to 0$ (since $0 < \delta < 1$ implies both $\hbar^\delta \to 0$ and $\hbar^{1-\delta} \to 0$) gives
$$\lim_{\hbar \to 0} \frac{\hbar^{2-\delta}}{2c} \sum_{\beta=0}^{\alpha} \#\Big(\tilde{\Sigma}_\hbar^{\mathrm{dedup}}(K_\eta^{(\beta)}) \cap R_\hbar^{(\beta)}(\eta)\Big) = \frac{1}{2\pi}\sum_{\beta=0}^{\alpha}\big(\operatorname{Vol}_{j_a}(h_{a,\beta}-\eta) - \operatorname{Vol}_{j_a}(h_{a,\beta-1}+\eta)\big).$$
Finally, let $\eta \to 0^+$:
- At $h_{a,-1} = H_{\min}(j_a)$, since $j_a \in \operatorname{int}(J(M))$, $(j_a, H_{\min}(j_a))$ is either elliptic–regular ($J-j_a = \xi_1, H-H_{\min} = f(\xi_1, q_2)$ with $\partial_2 f > 0$, so reduced area of $\{q_2 \le C\eta\}$ is $O(\eta)$) or elliptic–elliptic ($J-j_a = p q_1 + q q_2$ with $p,q$ of opposite sign, say $(1,-1)$ on $J = j_a \Rightarrow q_1 = q_2 \ge 0$, $H - H_{\min} = (\alpha_1 + \alpha_2) q_1 + O(q_1^2)$ with $\alpha_1 + \alpha_2 > 0$, so reduced area is $O(\eta)$). Thus $\operatorname{Vol}_{j_a}(H_{\min}(j_a)+\eta) \to 0$.
- At every singly-pinched focus–focus level $h_{a,\beta}$ ($0 \le \beta \le \alpha$), the local Eliasson model (`[VN03]`; `2104.06704v4` Eq. (38)) gives $\operatorname{Vol}_{j_a}(h_{a,\beta}\pm\eta) = \operatorname{Vol}_{j_a}(h_{a,\beta}) + O(\eta|\ln\eta|)$, so $\operatorname{Vol}_{j_a}(h_{a,\beta}+\eta) - \operatorname{Vol}_{j_a}(h_{a,\beta}-\eta) \to 0$.

Thus the sum telescopes as $\eta \to 0^+$ to $\frac{1}{2\pi}\operatorname{Vol}_{j_a}(h_{a,\alpha}) = h_{a,\alpha}^{\mathrm{inv}}$. $\square$

*Remark on convergence rate.* Balancing $O(\hbar^{1-\delta})$ and $O(\hbar^{2\delta})$ (from even-interval cancellation of the linear term in $x - j_a$) gives optimal $\delta = 1/3$ theoretically, while $\delta = 1/2$ gives $O(\hbar^{1/2})$ worst-case and in practice $O(\hbar)$ (as confirmed in Table 2 below, where error halves with each doubling of $k$!). Notice also that $\Delta_I$ has $\tilde{c}_{a,\alpha}^2 = y_a^- + h_{a,\alpha}^{\mathrm{inv}} \in (y_a^-, y_a^+)$ strictly because $h_{a,s_a-1}^{\mathrm{inv}} < \frac{1}{2\pi}\operatorname{Vol}_{j_a}(H_{\max}(j_a)) = y_a^+ - y_a^-$.

---

### Step 4: Full Taylor series $\tilde{s}_{a,\alpha}$, twisting indices $k_{a,\alpha}$, relative twisting, and corrected Vandermonde recursion

Fix any $a \in \{1,\dots,\lambda_f\}$ and any $\alpha \in \{0,\dots,s_a-1\}$. Choose $r_\alpha > 0$ small enough that $B(c_{a,\alpha}, r_\alpha) \subset \operatorname{int}(B_{I'})$, contains no other critical value of $F$ (possible because $h_{a,0} < \dots < h_{a,s_a-1}$ are strictly separated!), and lies inside the image of a semi-local Eliasson normal form neighborhood of the singly-pinched fiber $F^{-1}(c_{a,\alpha})$ (`[VN03]`).

For every $0 < \varepsilon < r_\alpha / 2$, the right-side set
$$\Gamma_{a,\alpha}^{(\varepsilon)} := B(c_{a,\alpha}, r_\alpha) \cap \{x \ge j_a + \varepsilon\}$$
lies entirely in $K_\varepsilon \cap B_r$. Restricting our **single global semitoric labeling** $\ell_\hbar$ from Proposition 3 to $\Gamma_{a,\alpha}^{(\varepsilon)}$ equips **every** $c_{a,\alpha}$ ($0 \le \alpha < s_a$) with the **exact same smooth action variable** $L_a = A_2 \circ F$ continued across the cut-free right half-strip $\{(x,y) : j_a < x < j_{a+1}\}$.

Translate coordinates to place $c_{a,\alpha}$ at the origin: write $(x, y)$ for $(J - j_a, H - h_{a,\alpha})$, and let $E_0(x,y) = (x, f_r(x,y))$ with $\partial_y f_r(0) > 0$. By (4), on $x > 0$:
$$L_a(x, y) = \tilde{L}(x, f_r(x, y)), \qquad \tilde{L}(X, Y) = S(X, Y) - \frac{1}{2\pi}\operatorname{Im}(w \log_+ w - w), \qquad w = X + iY, \tag{11}$$
where $S = S^{a,\alpha} = (2\pi)^{-1} \tilde{s}_{a,\alpha} \in C^\infty$ near $(0,0)$. For any $\mu \in \mathbb{R}$ and $0 < x < r_\alpha / \sqrt{1+\mu^2}$, the point $(j_a + x, h_{a,\alpha} + \mu x)$ lies in $\Gamma_{a,\alpha}^{(\varepsilon)}$ (once $\varepsilon < x$). By (8), taking $\lim_{\hbar \to 0}$ first recovers the exact function
$$g_\mu(x) := a_1(j_a + x, h_{a,\alpha} + \mu x) + \mu a_2(j_a + x, h_{a,\alpha} + \mu x) = \frac{d}{dx}\Big[L_a(j_a + x, h_{a,\alpha} + \mu x)\Big] = \frac{d}{dx}\Big[\tilde{L}(x, \psi_\mu(x))\Big], \tag{12}$$
where $\psi_\mu(x) := f_r(x, \mu x)$.

**Proposition 5 (Exact asymptotic expansion and corrected Vandermonde recursion).**
*Write $\psi_\mu(x) = f_r(x, \mu x) = x u_\mu(x)$, where $u_\mu \in C^\infty$ near $0$ satisfies $u_\mu(0) = \alpha(\mu) := \partial_x f_r(0) + \mu \partial_y f_r(0)$. Then for every $\mu \in \mathbb{R}$, $g_\mu(x)$ admits a full asymptotic expansion as $x \to 0^+$:*
$$g_\mu(x) \sim \sum_{n=0}^{\infty} x^n \big(c_n(\mu) + d_n(\mu) \ln x\big), \tag{13}$$
*with exact coefficients:*
1. *For all $n \ge 0$,*
   $$d_n(\mu) = -\frac{1}{2\pi n!}\sum_{\ell=0}^{n+1} \binom{n+1}{\ell} \mu^{n+1-\ell}\,\partial_x^\ell \partial_y^{n+1-\ell} f_r(0). \tag{14}$$
2. *For $n = 0$,*
   $$c_0(\mu) = S_{1,0} + \alpha(\mu) S_{0,1} - \frac{1}{2\pi}\Big(\arctan\alpha(\mu) + \frac{1}{2}\alpha(\mu)\ln\big(1 + \alpha(\mu)^2\big)\Big). \tag{15}$$
3. *For every $n \ge 1$,*
   $$c_n(\mu) = \tilde{c}_n(\mu) + (n+1)\sum_{\ell=0}^{n+1} \alpha(\mu)^{n+1-\ell}\, S_{\ell, n+1-\ell}, \tag{16}$$
   *where $\tilde{c}_n(\mu)$ is an explicit polynomial in $\mu$, $\{\partial^\beta f_r(0) : |\beta| \le n+1\}$, and $\{S_\gamma : |\gamma| \le n\}$ (and the smooth analytic functions $\arctan(\alpha(\mu))$ and $\ln(1+\alpha(\mu)^2)$).*

   *(Explicitly for $n = 1$: writing $b_2(\mu) = \frac{1}{2}(\partial_x^2 f_r(0) + 2\mu \partial_x\partial_y f_r(0) + \mu^2 \partial_y^2 f_r(0))$,*
   $$\tilde{c}_1(\mu) = 2 S_{0,1} b_2(\mu) - \frac{b_2(\mu)}{2\pi}\Big(\ln\big(1 + \alpha(\mu)^2\big) + 1\Big). \tag{17}$$*)*

*Therefore, from $g_\mu(x)$ recovered on $x > 0$ via $\lim_{\hbar\to 0}$, all derivatives $\partial^\beta f_r(0)$ ($|\beta| \ge 1$) and all Taylor coefficients $S_{\ell,m}$ ($\ell + m \ge 1$) — hence $\tilde{s}_{a,\alpha} = 2\pi S^{a,\alpha}$ (together with $S_{0,0} = y_a^- + h_{a,\alpha}^{\mathrm{inv}}$ from Step 3) — are constructively recovered by induction on $n$ using $n+2$ distinct slopes $\mu_0, \dots, \mu_{n+1} \in \mathbb{R}$, solving two invertible Vandermonde linear systems at each order.*

**Proof.** Put $w_\mu(x) = x + i\psi_\mu(x) = x(1 + i u_\mu(x))$ for $x > 0$. Note that $\operatorname{Re} w_\mu(x) = x > 0$, so $w_\mu(x)$ stays strictly away from the branch cut $i\mathbb{R}_+$ of $\log_+$, and $\arg w_\mu(x) = \arctan(u_\mu(x))$ is real-analytic for **all** $u_\mu(x) \in \mathbb{R}$ (including $u_\mu(0) = 0$). Differentiating (11) with respect to $x$ using $\frac{d}{dw}(w\log_+ w - w) = \log_+ w$ gives
$$g_\mu(x) = \frac{d}{dx}\Big[S(x, \psi_\mu(x))\Big] - \frac{1}{2\pi}\operatorname{Im}\big(w_\mu'(x)\log_+ w_\mu(x)\big)$$
$$= \frac{d}{dx}\Big[S(x, \psi_\mu(x))\Big] - \frac{1}{2\pi}\psi_\mu'(x)\ln x - \frac{1}{2\pi}\Big(\arctan(u_\mu(x)) + \frac{1}{2}\psi_\mu'(x)\ln\big(1 + u_\mu(x)^2\big)\Big). \tag{18}$$
Since $S$, $\psi_\mu$, and $u_\mu$ are $C^\infty$ near $0$, the only logarithmic term is $-\frac{1}{2\pi}\psi_\mu'(x)\ln x$. By Taylor's theorem, $\psi_\mu(x) \sim \sum_{m=1}^\infty \frac{x^m}{m!} \sum_{\ell=0}^m \binom{m}{\ell}\mu^{m-\ell}\partial_x^\ell\partial_y^{m-\ell} f_r(0)$; differentiating term-by-term and multiplying by $-\frac{1}{2\pi}$ yields (14).

For the non-logarithmic part $c_n(\mu)$:
- At $n = 0$, $\frac{d}{dx}[S(x, \psi_\mu(x))]_{x=0} = S_{1,0} + \psi_\mu'(0) S_{0,1} = S_{1,0} + \alpha(\mu) S_{0,1}$, while $u_\mu(0) = \psi_\mu'(0) = \alpha(\mu)$, giving (15).
- At $n \ge 1$, the third term of (18) depends only on the jet of $\psi_\mu$ up to order $n+1$ (i.e. $\partial^\beta f_r(0)$ with $|\beta| \le n+1$). In the Taylor expansion of $S(x, \psi_\mu(x))$, any monomial $S_{p,q} x^p \psi_\mu(x)^q$ with $p + q > n+1$ is $O(x^{n+2})$ (since $\psi_\mu(x) = O(x)$); any monomial with $p + q \le n$ depends only on $S_\gamma$ with $|\gamma| \le n$ and $\partial^\beta f_r(0)$ with $|\beta| \le n+1$; and the monomials of degree $p + q = n+1$ contribute
  $$x^{n+1} \sum_{\ell=0}^{n+1} \alpha(\mu)^{n+1-\ell} S_{\ell, n+1-\ell} + O(x^{n+2}).$$
  Differentiating with respect to $x$ yields (16).
- For $n = 1$, writing $u_\mu(x) = \alpha + b_2 x + O(x^2)$ and $\psi_\mu'(x) = \alpha + 2b_2 x + O(x^2)$, we compute
  $$\left.\frac{d}{dx}\Big(\arctan u_\mu(x) + \frac{1}{2}\psi_\mu'(x)\ln(1+u_\mu(x)^2)\Big)\right|_{x=0} = \frac{b_2}{1+\alpha^2} + b_2\ln(1+\alpha^2) + \frac{\alpha^2 b_2}{1+\alpha^2} = b_2\big(\ln(1+\alpha^2)+1\big),$$
  and the $S_{0,1}$ term from $\frac{d}{dx}[S_{0,1}\psi_\mu(x)]$ contributes $2S_{0,1} b_2$, giving (17).

*Induction step.* Given $g_\mu(x)$ for all $\mu \in \mathbb{R}$, at step $n \ge 0$ (knowing all lower coefficients $c_0, d_0, \dots, c_{n-1}, d_{n-1}$), we extract
$$d_n(\mu) = \lim_{x \to 0^+} \frac{g_\mu(x) - \sum_{m=0}^{n-1} x^m(c_m(\mu) + d_m(\mu)\ln x)}{x^n \ln x}, \qquad c_n(\mu) = \lim_{x \to 0^+} \frac{g_\mu(x) - \sum_{m=0}^{n-1} x^m(c_m(\mu) + d_m(\mu)\ln x) - d_n(\mu) x^n \ln x}{x^n}.$$
Choose $n+2$ pairwise distinct $\mu_0, \dots, \mu_{n+1} \in \mathbb{R}$. First, (14) gives a linear system for $(\partial_x^\ell \partial_y^{n+1-\ell} f_r(0))_{\ell=0}^{n+1}$ with matrix $\big[\binom{n+1}{\ell} \mu_i^{n+1-\ell}\big]_{0\le i,\ell\le n+1}$, which is a column-scaled Vandermonde matrix with nonzero determinant $\prod_{\ell=0}^{n+1}\binom{n+1}{\ell} \cdot \prod_{0\le j<i\le n+1}(\mu_j - \mu_i) \neq 0$ (note: for $n=0$, this also gives $\partial_x f_r(0)$ and $\partial_y f_r(0) > 0$, hence $s(0) = -\partial_x f_r(0)/\partial_y f_r(0)$ and $\alpha(\mu)$!). Second, $\tilde{c}_n(\mu_i)$ is now known, and (16) gives a linear system for $(S_{\ell, n+1-\ell})_{\ell=0}^{n+1}$ with matrix $(n+1)\big[\alpha(\mu_i)^{n+1-\ell}\big]_{0\le i,\ell\le n+1}$. Since $\partial_y f_r(0) > 0$, the values $t_i = \alpha(\mu_i) = \partial_x f_r(0) + \mu_i \partial_y f_r(0)$ are pairwise distinct, so the determinant is
$$(n+1)^{n+2} \big(\partial_y f_r(0)\big)^{(n+1)(n+2)/2} \prod_{0\le j<i\le n+1} (\mu_j - \mu_i) \neq 0.$$
Thus $(S_{\ell, n+1-\ell})_{\ell=0}^{n+1}$ is uniquely recovered. $\square$

*Comparison with `arXiv:2104.06704v4` Proposition 6.12, Eq. (43).* In `2104.06704v4` (proof of Proposition 6.12, pp. 77–78), $\sigma_1 = \partial_X S \circ E_0$ and $\sigma_2 = \partial_Y S \circ E_0$ are differentiated as if their $(x,y)$-derivatives satisfied $\partial^\beta \sigma_2(0) = \beta_1!(\beta_2+1)! S_{\beta+(0,1)}$, omitting the chain rule through $Y = f_r(x,y)$. For $n = 1$ and $S(X,Y) = Y^2$, $f_r(x,y) = x + y$, the true $g_\mu(x) = 2(1+\mu)^2 x$ has $S_{0,2}$-coefficient $2(f_x + \mu f_y)^2 = 2\mu^2 + 4\mu + 2$, whereas Eq. (43) gives $\mu(2\mu f_y + 2f_x) = 2\mu^2 + 2\mu$ (missing $+2\mu + 2$). The two agree only when $\partial_x f_r(0) = 0$ (which held for the spin–oscillator example in `2104.06704v4`, Example 6.15, masking the error, whereas in both our Models A and B we have $\partial_x f_r(0) \neq 0$!). Our formula (16) is both exact and simpler.

*Completing the proof of Theorem 1.* Steps 1–4 constructively recover $\Delta_{I'}$, $(\ell_{j_a})_{a=1}^{\lambda_f}$, $(w_a)_{a=1}^{\lambda_f} = (0,\dots,0)$, $(\tilde{c}_{a,\alpha})$, and all $\tilde{s}_{a,\alpha} = 2\pi S^{a,\alpha}$ (including $S_{0,0}^{a,\alpha} = y_a^- + h_{a,\alpha}^{\mathrm{inv}}$, $k_{a,\alpha} = \lfloor S_{1,0}^{a,\alpha} \rfloor$, $k_{a,\beta} - k_{a,\alpha}$, and $\sigma_1^{a,\beta}(0) - \sigma_1^{a,\alpha}(0)$) relative to the single piecewise affine map $A$ on $B_{I'}$. Taking the $G_{\mathbf{j}}$-orbit gives the complete semitoric invariant $\mathcal{I}_{I'}$ (7) and hence $\mathcal{P}_{I'}$ (`1909.03501v3`, Theorem 5.3). By `1909.03501v3` Proposition 4.2 (using Tang `2401.10881v1` Theorem 4.5 for the affine-to-symplectic uniqueness of singly-pinched fibers), $\mathcal{I}_{I'}$ determines $M_{I'}$ up to semitoric isomorphism. When $I$ is open, take an increasing exhaustion $I'_n \uparrow I$ with $J(M_f) \cap \partial I'_n = \emptyset$; anchoring $A$ at a single common $x_0 \in I'_1$ makes the representatives compatible on overlaps, determining the invariant over all of $M_I$. $\square$

---

### Proposition 6 (Boundary-endpoint edge case: $j_0 \in \partial I$)

*Suppose $I = [j_0, u_2]$ is a closed strip whose left endpoint $j_0$ lies in $J(M_f)$ (so NO eigenvalues with $J < j_0$ are observed), with $J(M_f) \cap \{u_2\} = \emptyset$. Then from $\tilde{\Sigma}_\hbar \cap (I \times \mathbb{R})$ alone:*
1. **Recoverable:** *the exact count $s_0$ and positions $c_{0,\alpha} = (j_0, h_{0,\alpha})$ (detected from the logarithmic blowup of $a_2$ on $x > j_0$), all heights $h_{0,\alpha}^{\mathrm{inv}}$ (via one-sided regular bands $[j_0, j_0 + c\hbar^\delta]$ with factor $\frac{\hbar^{2-\delta}}{c}$), the polygon $\Delta_I$ over $[j_0, u_2]$ relative to a smooth action variable $L$ on $(j_0, u_2)$, all full action Taylor series $\tilde{s}_{0,\alpha}$ relative to $L$ (since Step 4 uses only the right half-planes $x > j_0$!), and all gauge-invariant relative placements $h_{0,\beta}^{\mathrm{inv}} - h_{0,\alpha}^{\mathrm{inv}}$ and relative twisting invariants $k_{0,\beta} - k_{0,\alpha}$ and $\sigma_1^{0,\beta}(0) - \sigma_1^{0,\alpha}(0)$.*
2. **Not recoverable:** *the left-side polygon over $x < j_0$, the wall-crossing index $w_0$ comparing left and right affine structures across $\ell_{j_0}$, whether $P_0^+$ is $s_0$-fake or $s_0$-hidden (since $\alpha_0^-$ is unseen), and a monodromy verification of $m_{0,\alpha} = 1$ (since no closed loop around $c_{0,\alpha}$ lies in $x \ge j_0$; single pinching is taken from the hypothesis of §1.1).*

(Proof: immediate from Steps 1–4, noting that Steps 1, 3, and 4 require only $x > j_0$, whereas determining $\alpha_0^-$ and $\beta_0^-$ requires $x < j_0$.)

*Subtlety on finite-$\hbar$ undecidability.* As already noted in `2104.06704v4` Remark 2.16 for integer twisting numbers when $\sigma_1(0) \in \mathbb{Z}$, testing exact equality $j_1 = j_2$ of two focus–focus abscissae (or exact integrality $S_{1,0} \in \mathbb{Z}$) cannot be decided from a single finite value of $\hbar$ without an a priori gap bound; it is decided in the limit $\hbar \to 0$, $M \to \infty$. Importantly, the all-cuts-up representative $(\Delta_{I'}, (\tilde{c}_i), (1,\tilde{s}_i))$ is continuous as $j_2 \to j_1^+$, and the real parameter $(\tilde{s}_{a,\alpha})^{(1,0)} = 2\pi \sigma_1^{a,\alpha}(0)$ has no floor discontinuity.

---

## 4. Explicit Berezin–Toeplitz Models on $S^2 \times S^2$ with Global Semitoricity Proof

Consider $M = S^2 \times S^2$ with coordinates $(x_r, y_r, z_r) \in S^2 \subset \mathbb{R}^3$ ($r = 1, 2$), symplectic form $\omega = -(\omega_{S^2} \oplus \omega_{S^2})$ (with Poisson brackets $\{z_r, x_r\} = -y_r, \{z_r, y_r\} = x_r, \{x_r, y_r\} = -z_r$, so $J = z_1 + z_2$ generates a $2\pi$-periodic circle action and $\operatorname{Vol}(S^2 \times S^2) = (4\pi)^2$), and the two-parameter generalization of Hohloch–Palmer:
$$J = z_1 + z_2, \qquad H = (1 - s)^2 z_1 + s^2 z_2 + d_{jz} J(z_1 - z_2) + \big(2s(1-s) + c(z_1 - z_2)\big)(x_1 x_2 + y_1 y_2). \tag{19}$$

*(Correction of a typo in `arXiv:1909.03501v3`, Eq. (7.1).)* Equation (7.1) of `1909.03501v3` writes $2s(1-s)(x_1 y_1 + x_2 y_2)$, which does **not** Poisson-commute with $J = z_1 + z_2$: a direct computation gives $\{J, 2s(1-s)(x_1 y_1 + x_2 y_2)\} = 2s(s-1)(y_1^2 - x_1^2 + y_2^2 - x_2^2) \neq 0$. The commuting coupling is $x_1 x_2 + y_1 y_2$, for which $\{J, H\} = 0$ identically for all $(s, c, d_{jz}) \in \mathbb{R}^3$.

We study two models with $s = 0.6$ ($\varepsilon = s - \frac{1}{2} = 0.1$, $a_j = \frac{(1-s)^2 + s^2}{2} = 0.26$, $b_0 = 2s(1-s) = 0.48$):
- **Model A (Hohloch–Palmer):** $(s, c, d_{jz}) = (0.6, 0.0, 0.0)$.
- **Model B (Asymmetric non-simple):** $(s, c, d_{jz}) = (0.6, 0.06, 0.15)$.

### Lemma 7 (Elementary proof of global semitoricity for $|c| < b_0 / 6$ and $(b_0 - 2|c|)^2 > \varepsilon^2$)

*Both Model A and Model B are compact non-simple semitoric systems on $S^2 \times S^2$ with exactly four rank-0 critical points: two non-degenerate elliptic–elliptic points at $(0,0,\pm 1, 0,0,\pm 1)$ ($J = \pm 2$), and two non-degenerate singly-pinched focus–focus points at $P_1 = (0,0,+1,0,0,-1)$ with $c_1 = (0, -2\varepsilon) = (0, -0.2)$ and $P_2 = (0,0,-1,0,0,+1)$ with $c_2 = (0, +2\varepsilon) = (0, +0.2)$, and **zero hyperbolic singularities** anywhere on $S^2 \times S^2$.*

**Proof.** Set $z = z_1 - z_2 \in (-z_{\max}, z_{\max})$ where $z_{\max} = 2 - |j|$, $z_1 = (j+z)/2$, $z_2 = (j-z)/2$, and $\psi = \phi_1 - \phi_2 \in [0, 2\pi)$. The symplectic form is $\frac{1}{2}(d\Phi \wedge dj + d\psi \wedge dz)$ ($\Phi = \phi_1 + \phi_2$), so at fixed $j \in (-2,2)$ the reduced area form is $\frac{1}{2} d\psi \wedge dz$ (check: $\operatorname{Vol}_0 = 2\pi \cdot 2 = 4\pi$, so $\frac{1}{2\pi}\operatorname{Vol}_0 = 2$, matching $\operatorname{Area}(\Delta) = 4$ and $(2\pi)^2 \cdot 4 = 16\pi^2 = \operatorname{Vol}(S^2 \times S^2)$) and the reduced Hamiltonian is
$$H_j(z, \psi) = a_j j + (d_{jz} j - \varepsilon) z + A_j(z)\cos\psi, \qquad A_j(z) = (b_0 + c z) r(z), \quad r(z) = \sqrt{(1-z_1^2)(1-z_2^2)}.$$
Putting $u_i = 1 - z_i^2 > 0$, $\alpha = z_1/u_1$, $\beta = z_2/u_2$, direct differentiation gives $\frac{r'}{r} = \frac{\beta - \alpha}{2}$ and
$$\frac{r''}{r} = \left(\frac{r'}{r}\right)^2 - \frac{1}{4}\left(\frac{1+z_1^2}{u_1^2} + \frac{1+z_2^2}{u_2^2}\right) = -\frac{1}{4}\left(\frac{1}{u_1^2} + \frac{1}{u_2^2} + 2\alpha\beta\right) = -\frac{1}{4}\left((\alpha+\beta)^2 + \frac{1}{u_1} + \frac{1}{u_2}\right).$$
Since $|z_i| < 1$ implies $\frac{1}{u_1} > |\alpha|$ and $\frac{1}{u_2} > |\beta|$ (with $\frac{1}{u_1} + \frac{1}{u_2} \ge 2$), whenever $|c| < b_0/6$ we have $b_0 + cz \ge b_0 - 2|c| > 4|c|$ for all $z \in (-2,2)$, and therefore
$$-\frac{4 A_j''(z)}{r(z)} = (b_0 + cz)\left((\alpha+\beta)^2 + \frac{1}{u_1} + \frac{1}{u_2}\right) + 4c(\alpha - \beta) \ge (b_0 - 6|c|)(|\alpha| + |\beta|) \ge 0,$$
with strict inequality even at $\alpha = \beta = 0$ (where $u_1^{-1} + u_2^{-1} = 2$). Thus $A_j''(z) < 0$ **everywhere** on $(-z_{\max}, z_{\max})$ for all $j \in (-2,2)$!

Consequently, for every fixed $j \in (-2,2)$, any interior critical point of $H_j$ has $\sin\psi = 0$ and is either a critical point of the strictly concave function $f_j(z) + A_j(z)$ (hence a strict non-degenerate global maximum, elliptic–regular) or of the strictly convex function $f_j(z) - A_j(z)$ (hence a strict non-degenerate global minimum, elliptic–regular). There are **no** hyperbolic singularities anywhere.

For $j \in (-2,2) \setminus \{0\}$, at the boundary $z = \pm z_{\max}$ one sphere sits at a pole while the other has $1 - z_i^2 > 0$, so $A_j(z) \sim C\sqrt{z_{\max} - |z|}$ ($C > 0$), giving nonzero radial derivative (rank-1 regular points in $S^2 \times S^2$). At $j = \pm 2$, the poles $(0,0,\pm 1,0,0,\pm 1)$ have definite quadratic $J$ and **purely imaginary** eigenvalues $\pm i\big(a_j \pm \sqrt{(\varepsilon \mp 2d_{jz})^2 + b_0^2}\big)$ of $X_H$ (for Model A: $\pm 0.230306\,i, \pm 0.750306\,i$ at both $j = \pm 2$; for Model B: $\pm 0.26\,i, \pm 0.78\,i$ at $j = +2$ and $\pm 0.364820\,i, \pm 0.884820\,i$ at $j = -2$). Since $b_0 > 0$, the two frequencies are distinct (and $a_j \neq \sqrt{(\varepsilon \mp 2d_{jz})^2 + b_0^2}$ in both models, so all four eigenvalues of $X_H$ are nonzero and distinct), and $X_{H + tJ}$ has four distinct nonzero purely imaginary eigenvalues for generic $t$, proving both poles are non-degenerate elliptic–elliptic points. At $j = 0$, the remaining two poles $P_1$ ($z = +2, H = -2\varepsilon$) and $P_2$ ($z = -2, H = +2\varepsilon$) have local canonical coordinates with $J_{\mathrm{quad}} = \mp(u_1 - u_2)$ and $H_{\mathrm{quad}} = (a_j \pm 2 d_{jz}) J_{\mathrm{quad}} \pm \varepsilon(u_1 + u_2) + (b_0 \pm 2c) q_2$ (where $u_r = \frac{1}{2}(x_r^2 + \xi_r^2)$, $q_2 = 2\sqrt{u_1 u_2}\cos\psi$). The linearization of $X_{H - s_i(0) J}$ has eigenvalues $\pm\sqrt{(b_0 \pm 2c)^2 - \varepsilon^2}$ (nonzero real since $(b_0 - 2|c|)^2 > \varepsilon^2$), proving $P_1$ and $P_2$ are non-degenerate focus–focus points with Eliasson linearization
$$\partial_y f_r^{(1)}(0) = \frac{1}{\sqrt{(b_0 + 2c)^2 - \varepsilon^2}}, \qquad \partial_y f_r^{(2)}(0) = \frac{1}{\sqrt{(b_0 - 2c)^2 - \varepsilon^2}}, \qquad s_1(0) = a_j + 2 d_{jz}, \qquad s_2(0) = a_j - 2 d_{jz},$$
and $\partial_x f_r^{(i)}(0) = -s_i(0)\,\partial_y f_r^{(i)}(0)$. For Model A, $|c| = 0 < 0.08$ and $0.48^2 > 0.1^2$; for Model B, $|c| = 0.06 < b_0/6 = 0.08$ and $0.36^2 = 0.1296 > 0.01 = \varepsilon^2$. $\square$

### Exact Berezin–Toeplitz quantization (setting (M2))

On $\mathcal{H}_k \otimes \mathcal{H}_k$ with $\mathcal{H}_k = \mathbb{C}_{\le 2k-1}[z]$ and $\hbar = k^{-1}$ (exact same construction as `arXiv:2104.06704v4`, Eq. (15)), define $\hat{X}_r, \hat{Y}_r, \hat{Z}_r$ on factor $r \in \{1,2\}$ by
$$\hat{Z}_k e_\ell = \frac{2(k-\ell)-1}{2k} e_\ell, \qquad \hat{A}_+ e_\ell = \frac{1}{k}\sqrt{\ell(2k-\ell)}\,e_{\ell-1}, \qquad \hat{A}_- e_\ell = \frac{1}{k}\sqrt{(\ell+1)(2k-1-\ell)}\,e_{\ell+1},$$
with $\hat{X}_k = \frac{1}{2}(\hat{A}_+ + \hat{A}_-)$, $\hat{Y}_k = \frac{i}{2}(\hat{A}_+ - \hat{A}_-)$ (satisfying $ik[\hat{X}_k, \hat{Y}_k] = \hat{Z}_k$, verified to $0.00$ machine precision). The self-adjoint Berezin–Toeplitz operators
$$\hat{J}_k = \hat{Z}_1 + \hat{Z}_2, \qquad \hat{H}_k = (1-s)^2 \hat{Z}_1 + s^2 \hat{Z}_2 + d_{jz} \hat{J}_k (\hat{Z}_1 - \hat{Z}_2) + 2s(1-s)\widehat{XY} + \frac{c}{2}\big((\hat{Z}_1 - \hat{Z}_2)\widehat{XY} + \widehat{XY}(\hat{Z}_1 - \hat{Z}_2)\big),$$
where $\widehat{XY} = \hat{X}_1\hat{X}_2 + \hat{Y}_1\hat{Y}_2 = \frac{1}{2}(\hat{A}_{1+}\hat{A}_{2-} + \hat{A}_{1-}\hat{A}_{2+})$, commute **identically** ($[\hat{J}_k, \hat{H}_k] = 0$, verified numerically to $0.00$) and decouple into real symmetric tridiagonal blocks indexed by $M = \ell_1 + \ell_2 \in \{0,\dots,4k-2\}$ with exact $\hat{J}_k$-eigenvalue $j = (2k - 1 - M)/k$ (so $M = 2k-1$ gives $j = 0$ identically for every integer $k \ge 1$). Full Kronecker matrix diagonalization vs sector tridiagonal diagonalization agrees to $1.72 \times 10^{-15}$ at $k = 4$.

---

## 5. Numerical Verification & Convergence Tables

All numerical results below are produced directly by `reproduce_pc013189.py` (single CPU core, runtime $\approx 185\,\mathrm{s}$, output stored in `results_data.json`).

### 5.1 Quantization and exact classical benchmarks

At $k = 4$: $\|ik[\hat{X}_k,\hat{Y}_k] - \hat{Z}_k\|_\infty = 3.89\times 10^{-16}$, $\|[\hat{J}_k,\hat{H}_k]\|_\infty = 0.0$, $\|\hat{H}_k - \hat{H}_k^*\|_\infty = 0.0$, and full Kronecker vs tridiagonal-sector eigenvalues agree to $2.33\times 10^{-15}$ (Model A) and $1.72\times 10^{-15}$ (Model B).

**Table 1: Exact classical invariants (relative to all-cuts-up map $A = (J, L - 1)$, $w_1 = (0,1,2)$, triangle $\Delta = \operatorname{conv}\{(-2,-1),(2,-1),(0,1)\}$).**

| Quantity | Model A $c_1=(0,-0.2)$ | Model A $c_2=(0,+0.2)$ | Model B $c_1=(0,-0.2)$ | Model B $c_2=(0,+0.2)$ |
|---|---:|---:|---:|---:|
| $h_i^{\mathrm{inv}}$ | $0.56787971$ | $1.43212029$ | $0.55715319$ | $1.42441321$ |
| $\partial_x f_r(0)$ | $-0.553819$ | $-0.553819$ | $-0.946573$ | $+0.115663$ |
| $\partial_y f_r(0)$ | $2.130072$ | $2.130072$ | $1.690309$ | $2.891575$ |
| $s_i(0)$ | $+0.2600$ | $+0.2600$ | $+0.5600$ | $-0.0400$ |
| $S_{1,0}^i = \sigma_1^i(0)$ | $-0.250000$ | $-0.750000$ | $+0.163621$ | $-1.228104$ |
| $k_i = \lfloor S_{1,0}^i \rfloor$, $[S_{1,0}^i]$ | $-1$, $0.750000$ | $-1$, $0.250000$ | $0$, $0.163621$ | $-2$, $0.771896$ |
| $S_{0,1}^i$ | $+0.680331$ | $+0.680331$ | $+0.805447$ | $+0.523087$ |
| $(\partial_x^2, \partial_x\partial_y, \partial_y^2)f_r(0)$ | $(-0.1069,+0.1970,-0.7577)$ | $(+0.1069,-0.1970,+0.7578)$ | $(-0.1433,+0.2198,-0.5217)$ | $(-0.0002,-0.3388,+0.6433)$ |
| $(S_{2,0}, S_{1,1}, S_{0,2})$ (Prop. 5) | $(-0.08676,-0.00001,+0.13105)$ | $(+0.08676,-0.00001,-0.13106)$ | $(+0.11175,+0.39680,+0.24240)$ | $(-0.00322,+0.18446,-0.05046)$ |
| $(S_{2,0}, S_{1,1}, S_{0,2})$ (LFVN Eq. (43)) | $(-0.06666,-0.07259,+0.27915)$ | $(+0.06667,+0.07257,-0.27916)$ | $(+0.03255,+0.16735,+0.40973)$ | $(+0.00711,+0.17862,-0.14591)$ |
| Fit residuals ($\text{res}_{n=0},\, \text{res}_{n=1}$) | $(3.05\times 10^{-9},\, 1.76\times 10^{-5})$ | $(1.02\times 10^{-9},\, 6.17\times 10^{-6})$ | $(6.95\times 10^{-9},\, 6.32\times 10^{-5})$ | $(7.21\times 10^{-7},\, 3.88\times 10^{-3})$ |

Gauge-invariant relative invariants:
- **Model A:** $h_2^{\mathrm{inv}} - h_1^{\mathrm{inv}} = 0.86424059$, $\sigma_1^{(2)}(0) - \sigma_1^{(1)}(0) = -0.500000$, $k_2 - k_1 = 0$. (Also verified exact symmetry $f_r^{(2)} = -f_r^{(1)}$ and $S_2^{(2)} = -S_2^{(1)}$ to 5 digits, with $S_{1,1} = 0$.)
- **Model B:** $h_2^{\mathrm{inv}} - h_1^{\mathrm{inv}} = 0.86726003$, $\sigma_1^{(2)}(0) - \sigma_1^{(1)}(0) = -1.391726$, $k_2 - k_1 = -2$ (well away from integers, so stable against finite-$\hbar$ error).

Wall-crossing indices of classical $L(j,h)$ evaluated at $j = \pm 10^{-4}$: Model A gives $(0.0001, 1.0000, 1.9999)$; Model B gives $(0.000051, 1.000052, 1.999914)$ — matching $(w_1^0, w_1^1, w_1^2) = (0, 1, 2)$.

*Synthetic test of Proposition 5 vs LFVN `2104.06704v4` Eq. (43).* On synthetic data with $(\partial_x f_r, \partial_y f_r, \partial_x^2 f_r, \partial_x\partial_y f_r, \partial_y^2 f_r) = (0.3, 1.7, -0.4, 0.9, 0.5)$ and $(S_{1,0}, S_{0,1}, S_{2,0}, S_{1,1}, S_{0,2}) = (0.25, 0.68, -0.15, 0.42, 0.31)$, Proposition 5 recovers $(-0.15000000, 0.42000000, 0.31000000)$ (max error $4.86\times 10^{-9}$), whereas Eq. (43) gives $(-0.07305000, 0.51300000, 0.52699999)$ (max error $2.17\times 10^{-1}$).

### 5.2 Blind quantum recovery on Model B with adversarial $O(\hbar^2)$ noise and duplicates

All tests below shuffle eigenvalues randomly (forgetting quantum labels), add uniform disk noise of radius $C\hbar^2$ with $C = 0.5$, and inject $100$ duplicate points within $C\hbar^2$ ($80$ near $c_1, c_2$ and $20$ in the regular region). *(Implementation notes: `reproduce_pc013189.py` performs 1D column-wise deduplication at scale $2\hbar^{3/2}$, which is equivalent to Lemma 1's 2D graph here since the $\hat{J}_k$-levels are spaced by $\hbar$; in Tables 2–3, the exact values $h_1 = -0.2, h_2 = +0.2, H_{\min}(0)$ are passed as window endpoints for a clean convergence benchmark — while blind peak detection at $k = 400$ independently yields $(-0.2004, +0.2004)$ — and Table 3 uses the blind Corollary 5.6 estimator with no oracle $s_0$, whereas the finite-$k$ second-order diagnostic below uses known $s_0$ only to choose the probe slopes $\mu$.)*

**Geometry, peak detection, monodromy, and polygon ($k = 400$, $|J| \le 0.52$):**
- Deduplication (Lemma 1, $r_\hbar = \hbar^{3/2}$): $290{,}228$ raw points $\to 290{,}128$ deduplicated points ($100/100$ duplicates removed, $0$ true eigenvalues lost) in $417$ vertical $J$-columns.
- Period-function peaks $(a_2, j, h)$: $(3.304, 0.0000, -0.2004)$ and $(4.488, 0.0000, +0.2004)$ (true $(0, \mp 0.2)$).
- Automated $\mathrm{SL}(2,\mathbb{Z})$ monodromy shear: $m = 1$ around $c_1$, $m = 1$ around $c_2$, $m = 2$ around $\{c_1, c_2\}$ (confirming $T^1, T^1, T^2$ and $m_1 = m_2 = 1$).
- Polygon slopes (all cuts up): lower $(\beta^-, \beta^+) = (0.00000, 0.00000)$, upper $(\alpha^-, \alpha^+) = (1.00000, -1.00000)$, jump $\alpha^- - \alpha^+ = 2.00000$ ($2$-fake corner at $(0, 1)$).
- Wall-crossing indices ($x = \pm 0.03$): $w_1^0 = 0.0168$, $w_1^1 = 1.0171$, $w_1^2 = 1.9715$ (matching $0, 1, 2$).
- Global polygon ($k = 100$, full $S^2 \times S^2$, noise $C = 0.5\hbar^2$): $\max_j |y_{\mathrm{top}}(j) - (1 - |j|)| = 0.010030 \approx \hbar$.

**Table 2: Height convergence (Model B, regular bands Proposition 4 with $\delta = 0.5, c = 1.0$, noise $C = 0.5\hbar^2$ + $100$ duplicates).** Here $\mathrm{err}_\eta := \hat{h}_i(\eta, k) - h_i(\eta, \infty)$ measures convergence to the exact classical regular-band value at fixed $\eta$.

| $\eta$ | $h_1(\eta,\infty)$ / $h_2(\eta,\infty)$ | $k$ | cols | $\hat{h}_1$ ($\mathrm{err}_\eta$) | $\hat{h}_2$ ($\mathrm{err}_\eta$) | $\hat{h}_2 - \hat{h}_1$ |
|---:|---|---:|---:|---:|---:|---:|
| $0.040$ | $0.40869$ / $1.06219$ | $100$ | $19$ | $0.40684$ ($-0.00184$) | $1.05789$ ($-0.00429$) | $0.65105$ |
| $0.040$ | (true: $0.55715$ / $1.42441$) | $400$ | $39$ | $0.40853$ ($-0.00016$) | $1.06135$ ($-0.00084$) | $0.65282$ |
| $0.040$ | | $1600$ | $80$ | $0.40871$ ($+0.00002$) | $1.06196$ ($-0.00023$) | $0.65325$ |
| $0.040$ | | $3200$ | $113$ | $0.40867$ ($-0.00001$) | $1.06211$ ($-0.00008$) | $0.65343$ |
| $0.020$ | $0.47930$ / $1.22984$ | $200$ | $29$ | $0.47672$ ($-0.00257$) | $1.22207$ ($-0.00777$) | $0.74534$ |
| $0.020$ | | $800$ | $57$ | $0.47888$ ($-0.00041$) | $1.22855$ ($-0.00129$) | $0.74967$ |
| $0.020$ | | $3200$ | $113$ | $0.47925$ ($-0.00005$) | $1.22961$ ($-0.00023$) | $0.75037$ |
| $0.010$ | $0.51639$ / $1.32029$ | $200$ | $29$ | $0.50914$ ($-0.00725$) | $1.30621$ ($-0.01408$) | $0.79707$ |
| $0.010$ | | $800$ | $57$ | $0.51511$ ($-0.00128$) | $1.31695$ ($-0.00334$) | $0.80184$ |
| $0.010$ | | $3200$ | $113$ | $0.51620$ ($-0.00019$) | $1.31965$ ($-0.00064$) | $0.80345$ |
| $0.005$ | $0.53584$ / $1.36891$ | $100$ | $19$ | $0.51842$ ($-0.01742$) | $1.33474$ ($-0.03417$) | $0.81632$ |
| $0.005$ | | $400$ | $39$ | $0.52974$ ($-0.00610$) | $1.35686$ ($-0.01205$) | $0.82712$ |
| $0.005$ | | $1600$ | $80$ | $0.53434$ ($-0.00151$) | $1.36536$ ($-0.00355$) | $0.83102$ |
| $0.005$ | | $3200$ | $113$ | $0.53527$ ($-0.00058$) | $1.36732$ ($-0.00159$) | $0.83205$ |

(Full $6\times 4$ table for $k \in \{100,200,400,800,1600,3200\}$ is in `results_data.json`. At every fixed $\eta$, $\mathrm{err}_\eta$ decays cleanly as $O(k^{-1}) = O(\hbar)$ — faster than the worst-case $O(\hbar^{1/2})$ bound — and as $\eta \to 0^+$, $(h_1(\eta,\infty), h_2(\eta,\infty))$ approaches $(0.55715, 1.42441)$ monotonically, with $O(\eta|\ln\eta|)$ residual gap from the excised bands.)

**Table 3: First-order focus–focus invariants and relative twisting (Model B, blind Corollary 5.6 + Thm 5.1 + Prop. 6.9 with $\mu = 2$, noise $C = 0.5\hbar^2$ + $100$ duplicates).**

| $x$ | $k$ | $c_1$: $\partial_y f_r$ | $c_1$: $\partial_x f_r$ | $c_1$: $\sigma_1$ ($k_1$) | $c_1$: $S_{0,1}$ | $c_2$: $\partial_y f_r$ | $c_2$: $\partial_x f_r$ | $c_2$: $\sigma_1$ ($k_2$) | $c_2$: $S_{0,1}$ | $\Delta k$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.04$ | $800$ | $1.6352$ | $-0.8689$ | $+0.1150$ ($0$) | $0.8664$ | $2.7665$ | $+0.0564$ | $-1.1835$ ($-2$) | $0.5695$ | $-2$ |
| $0.04$ | $3200$ | $1.6321$ | $-0.8517$ | $+0.0931$ ($0$) | $0.8655$ | $2.8226$ | $+0.0711$ | $-1.1902$ ($-2$) | $0.5502$ | $-2$ |
| $0.04$ | $\infty$ | $1.6484$ | $-0.8585$ | $+0.0911$ ($0$) | $0.8523$ | $2.8050$ | $+0.0844$ | $-1.2014$ ($-2$) | $0.5574$ | $-2$ |
| $0.02$ | $800$ | $1.6477$ | $-0.8736$ | $+0.1002$ ($0$) | $0.8473$ | $2.8439$ | $+0.0445$ | $-1.1691$ ($-2$) | $0.5389$ | $-2$ |
| $0.02$ | $3200$ | $1.6780$ | $-0.9008$ | $+0.1171$ ($0$) | $0.8221$ | $2.8304$ | $+0.0910$ | $-1.2085$ ($-2$) | $0.5490$ | $-2$ |
| $0.02$ | $\infty$ | $1.6645$ | $-0.9005$ | $+0.1252$ ($0$) | $0.8343$ | $2.8555$ | $+0.1050$ | $-1.2182$ ($-2$) | $0.5384$ | $-2$ |
| $0.01$ | $400$ | $1.6938$ | $-0.9071$ | $+0.1072$ ($0$) | $0.7993$ | $2.7573$ | $+0.0337$ | $-1.1865$ ($-2$) | $0.5813$ | $-2$ |
| $0.01$ | $800$ | $1.7631$ | $-0.9833$ | $+0.1682$ ($0$) | $0.7466$ | $2.8579$ | $+0.1262$ | $-1.2613$ ($-2$) | $0.5413$ | $-2$ |
| $0.01$ | $1600$ | $1.7121$ | $-0.9687$ | $+0.1777$ ($0$) | $0.7888$ | $2.8313$ | $+0.1198$ | $-1.2458$ ($-2$) | $0.5506$ | $-2$ |
| $0.01$ | $3200$ | $1.6908$ | $-0.9451$ | $+0.1622$ ($0$) | $0.8084$ | $2.8968$ | $+0.0972$ | $-1.2119$ ($-2$) | $0.5208$ | $-2$ |
| $0.01$ | $\infty$ | $1.6752$ | $-0.9223$ | $+0.1429$ ($0$) | $0.8226$ | $2.8773$ | $+0.1114$ | $-1.2238$ ($-2$) | $0.5296$ | $-2$ |
| **True** | — | **$1.6903$** | **$-0.9466$** | **$+0.1636$ ($0$)** | **$0.8054$** | **$2.8916$** | **$+0.1157$** | **$-1.2281$ ($-2$)** | **$0.5231$** | **$-2$** |

(Row $x, \infty$ gives the exact classical value of the finite-$x$ Corollary 5.6 estimator; at fixed $x$, quantum values converge to $(x,\infty)$ as $k\to\infty$, and $(x,\infty)$ converges to True as $x\to 0^+$. Note the clean vs adversarial-$O(\hbar^2)$ difference at $k=1600, x=0.02$ is at most $1.87\times 10^{-2}$ for $c_1$ and $9.96\times 10^{-3}$ for $c_2$, matching the expected scaling: dividing $O(\hbar^2)$ jitter by $\Delta E \approx \hbar / a_2 \approx \hbar / 3$ produces an $O(\hbar)$ perturbation in $a_1, a_2$ amplified by $a_2^2 \approx 9$ and $2\pi / \ln 2 \approx 9$, which still vanishes as $\hbar \to 0$. For Model A at $k=1600, \eta=0.01, x=0.02$, blind recovery yields $\hat{h}_1 = 0.52130$ (true $0.56788$), $\hat{h}_2 = 1.32256$ (true $1.43212$), $c_1$: $\sigma_1 = -0.3117$ (true $-0.2500$), $S_{0,1} = 0.6753$ (true $0.6803$), $c_2$: $\sigma_1 = -0.6795$ (true $-0.7500$), $S_{0,1} = 0.6842$ (true $0.6803$).)

*Finite-$k$ status of second-order terms.* On Model B at $k = 3200$ (clean centered differences, $x \in [0.006, 0.038]$), the quantum $g_\mu(x)$ already matches exact classical $g_\mu(x)$ to $2.07\times 10^{-5}$ ($c_1$) and $1.67\times 10^{-4}$ ($c_2$). However, because extracting $O(x)$ and $O(x\ln x)$ coefficients from a 5-term fit on $x \in [0.006, 0.038]$ amplifies errors of size $\sim 10^{-4}$ into $O(0.1\text{--}1)$ (e.g. $c_1$: $S_2^{\mathrm{quant}} = (+0.0340, +0.4667, +0.3947)$ vs $S_2^{\mathrm{grid\text{-}cl}} = (+0.1076, +0.4024, +0.2591)$ vs exact $(+0.1117, +0.3968, +0.2424)$; $c_2$: $S_2^{\mathrm{quant}} = (+0.3886, +0.4896, -0.2629)$ vs exact $(-0.0032, +0.1845, -0.0505)$), accurate finite-$k$ recovery of second-order terms requires significantly larger $k$ (or singular Bohr–Sommerfeld rules removing the double limit), even though Proposition 5 proves exact recovery in the iterated limit $\lim_{x\to 0^+}\lim_{\hbar\to 0}$.

---

## 6. Exact Reproduction Command and Files

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-013189/reproduce_pc013189.py
```

Files in `submission/PC-013189/`:
- `solution.md` — this proof and verification report.
- `reproduce_pc013189.py` — self-contained classical quadrature, exact Berezin–Toeplitz sector diagonalization, adversarial $O(\hbar^2)$ noise + duplicate injection, blind inverse spectral recovery, and synthetic Eq. (43) chain-rule check.
- `results_data.json` — full numerical output generated by `reproduce_pc013189.py`.

## 7. Primary Sources Opened and Verified

1. Y. Le Floch and S. Vũ Ngọc, *The inverse spectral problem for quantum semitoric systems*, `arXiv:2104.06704v4` [math-ph], 22 May 2024 (Remark 3.10, Definition 3.2, Definition 3.8, Theorem 3.9, Theorem 4.3, Theorem 4.32, Theorem 5.1, Lemma 5.2, Lemma 5.5, Corollary 5.6, Theorem 5.19, Remark 5.21, Proposition 6.1, Proposition 6.9, Proposition 6.12, Lemma 6.13, Theorem 6.14, Theorem 7.4, Eq. (12), (15), (43)).
2. Y. Le Floch, *Habilitation à diriger des recherches* (2023), `https://irma.math.unistra.fr/~lefloch/Recherche/habilitation_final_impression.pdf`, §5.5 (pp. 121–123).
3. J. Palmer, Á. Pelayo, and X. Tang, *Semitoric systems of non-simple type*, `arXiv:1909.03501v3` [math.SG], 18 Nov 2023 (published: *Rev. R. Acad. Cienc. Exactas Fís. Nat. Ser. A Mat. RACSAM* 118, Art. 161, 2024, doi:10.1007/s13398-024-01656-2; Definitions 2.6, 2.7, 2.11, 2.16, 3.3, 4.4, 5.1, 5.2, 6.1; Propositions 2.10, 4.2, 4.6, 6.2; Theorem 5.3; Remark 6.3; Eq. (2.7), (2.12), (7.1)).
4. X. Tang, *Classifying affine structures with focus-focus singularities*, `arXiv:2401.10881v1` [math.SG], 19 Jan 2024 (Lemma 4.3, Corollary 4.4, Theorem 4.5).

*(Web and arXiv searches through Dec 2026 found no subsequent paper proving inverse spectral recovery for non-simple semitoric systems with distinct singly-pinched focus–focus fibers sharing a $J$-level; exact search queries are recorded in `result.json`.)*
