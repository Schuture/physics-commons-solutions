# PC-014931: Fracton Topological Holography for Translation-Invariant $\mathbb{Z}_N$ Pauli Stabilizer Fracton Models and a Gauged Non-Abelian Fracton Example

## 1. Summary and Scope of Results

The open problem posed in Pace, Schäfer-Nameki, and Zhang ([arXiv:2611.21715](https://arxiv.org/abs/2611.21715), Sec. 4, p. 22) asks whether *every* fracton lattice model admitting a gapped boundary can serve as the bulk SymTFT (sandwich) of an exotic lower-dimensional lattice symmetry, generalizing the two qubit translation-invariant CSS stabilizer examples (X-cube and Haah's cubic code) constructed in Hu, Zhang, and Ye ([arXiv:2606.03582](https://arxiv.org/abs/2606.03582), v2, 23 Nov 2026).

This work does **not** settle the full conjecture for arbitrary (non-translation-invariant, non-stabilizer, chiral, or general intrinsically non-Abelian) fracton models. Instead, it establishes a **rigorous general Fracton Topological Holography (FTH) sandwich theorem** covering translation-invariant $\mathbb{Z}_N$ CSS and non-CSS Pauli stabilizer fracton models (prime and non-prime $N$) together with explicit obstructions/subtleties, and verifies **five concrete new fracton FTH sandwiches** going beyond qubit X-cube and qubit Haah's code:

1. **General FTH Theorems (Section 2):**
   - **Lemma 1 (Bulk-to-Boundary Exactness & Nondegeneracy):** For *any* $N \ge 2$ (prime or non-prime), CSS or non-CSS, and *any* finite stabilizer range, infinite-lattice bulk exactness $\ker \epsilon = \operatorname{im} \sigma$ implies that $\epsilon^{\mathrm{bot}}: \mathcal{O}_{(T)} \to E^{\mathrm{bot}}$ is injective and the induced symplectic pairing $\Omega$ on $\mathcal{O}_{(T)} = S_{(T)}^\Omega / S_{(T)}$ is nondegenerate whenever the top boundary satisfies a checkable local-completeness criterion.
   - **Lemma 2 (Finite Transport-Operator Generation):** By Noetherianity of $R_\partial = \mathbb{Z}_N[x^{\pm 1}, y^{\pm 1}]$, $\mathcal{O}_{(T)}$ is finitely generated over $R_\partial$; hence $G^{\mathrm{bot}}$ plus finitely many finite-support $z$-transport operators generate all finite-support low-energy-preserving operators at every fixed slab thickness $L_z$.
   - **Theorem 1 (Prime-$p$ CSS FTH Sandwich Theorem):** For *every* prime $p$ and *every* 3D translation-invariant $\mathbb{Z}_p$ CSS stabilizer fracton model with a locally complete translation-invariant CSS gapped top boundary, the dual $L := \mathcal{O}_Z^*$ is a finitely generated projective $R_\partial$-module (since $\operatorname{gldim}(\mathbb{F}_p[x^{\pm 1}, y^{\pm 1}]) = 2$), hence stably free ($L \oplus R_\partial^s \cong R_\partial^{r+s}$ via $K_0(\mathbb{F}_p[x^{\pm 1}, y^{\pm 1}]) = \mathbb{Z}$), giving an **exact, faithful, commutation-preserving** local 2D $\mathbb{Z}_p$-qudit embedding $\Phi_X \oplus \Phi_Z : \mathcal{O}_X \oplus \mathcal{O}_Z \hookrightarrow R_\partial^{r+s} \tilde{Z} \oplus R_\partial^{r+s} \tilde{X}$. The exotic (subsystem/fractal) symmetries of the identified 2D Hamiltonian $\tilde{H}_{(T)}$ are canonically the Pontryagin duals $\operatorname{Hom}_{\mathbb{F}_p}(L / \Phi_X(G_X^{\mathrm{bot}}), \mathbb{F}_p)$ and $\operatorname{Hom}_{\mathbb{F}_p}(L^* / \Phi_Z(G_Z^{\mathrm{bot}}), \mathbb{F}_p)$.
   - **Theorem 1' (General $\mathbb{Z}_N$, CSS or Non-CSS, Gauss-Law Embedding):** For *arbitrary* $N \ge 2$ (including non-prime $N$ with zero divisors) and non-CSS codes, the skew-Hermitian Gram matrix $\Gamma_{ij} = \Omega(e_i, e_j)$ on any finite generating set $\{e_1, \dots, e_s\}$ of $\mathcal{O}_{(T)}$ splits as $\Gamma = A - A^\dagger$ over $R_\partial$, yielding an exact symplectic $R_\partial$-module isomorphism $\overline{\Psi}_0 : \mathcal{O}_{(T)} \xrightarrow{\sim} \Psi_0(R_\partial^s) / \Psi_0(K) \subset \Psi_0(K)^\Omega / \Psi_0(K)$ acting on a 2D $\mathbb{Z}_N$-qudit lattice ($s$ qudits/site) subject to the local commuting Gauss-law constraints $\Psi_0(K)$. (We also explicitly state the even-$N$ phase-lifting caveat.)

2. **Five Verified New Fracton FTH Sandwiches (Sections 3–7):**
   - **Example 1 ($\mathbb{Z}_3$ X-cube):** Prime qudit type-I model with `(ee)`, `(mm)`, `(em)` boundaries, exact $\log_3 \mathrm{GSD}(T^3) = 2L_x + 2L_y + 2L_z - 3$, and exact $\mathbb{Z}_3$ non-invertible plaquette-Ising duality $D_\square^{(3)}$ verified to $\le 4\times 10^{-15}$ on $2\times 2, 2\times 3, 3\times 2, 3\times 3$.
   - **Example 2 ($\mathbb{Z}_4$ X-cube with mixed-order $(e^2 m^2)$ boundary):** Non-prime qudit type-I model realizing a genuinely new $(e^2 m^2)$ gapped top boundary impossible for $\mathbb{Z}_2$ or $\mathbb{Z}_3$, with $\dim \mathcal{H}_{\mathrm{low}} = \frac{1}{2}\cdot 4^{L_x L_y + 2L_z}$ and an exact isomorphism (verified on 6 slab sizes up to $4\times 3\times 2$, $|\mathcal{O}/S| = 17{,}592{,}186{,}044{,}416$) to the **2D $\mathbb{Z}_2$-gauged $\mathbb{Z}_4$ plaquette Ising model** with local Gauss law $X_v^2 \sigma^x_{x,y} \sigma^x_{x-1,y} = 1$, a maximal commuting (Abelian) subsystem symmetry subgroup of order $4^{L_x + L_y - 1}$, and full non-Abelian Pauli symmetry group of order $2\cdot 4^{L_x + L_y - 1}$ (including the anticommuting pair $(\prod_y \sigma^x_{0,y},\, \prod_x \sigma^z_{x,y})$).
   - **Example 3 ($\mathbb{Z}_3$ and $\mathbb{Z}_4$ Haah's cubic codes):** Prime and non-prime type-II fractal models with bulk exactness proved for all $N$, an **all-$v \in \mathbb{Z}^3 \setminus \{0\}$ smooth-conic proof** that $\mathbb{Z}_3$ Haah's code has no string logical operators (even for composite excitations), fluctuating $T^3$ GSD, explicit $L_z$-dependent transport operator $T_{e_Z,z} = \sum_{k=0}^{L_z-1} z^k (-A)^{L_z-1-k} X_1$, exact `ker(eps_bot) = log_3|Sym|` on $T^2$, exact $\mathbb{Z}_3$ duality $D_{\mathrm{Haah}}^{(3)}$ (non-invertible on $2\times 2, 2\times 3, 3\times 2$; invertible unitary on $3\times 3$), and mixed-order $\mathbb{Z}_4$ fractal symmetry groups ($\mathbb{Z}_2^2 \times \mathbb{Z}_4$ at $L=3$, $\mathbb{Z}_2^2 \times \mathbb{Z}_4^5$ at $L=4$).
   - **Example 4 (Chamon's non-CSS stabilizer fracton model):** Two mutually anticommuting gapped top boundaries (`trunc_z` and `z_pin`) on a single-copy FCC Chamon slab, with $\log_2 \dim \mathcal{H}_{\mathrm{low}} = L_x L_y / 2$ independent of $L_z$, $\ker(\epsilon^{\mathrm{bot}}) = 2\gcd(L_x/2, L_y/2)$ on $T^2$, exact closed-form **Chebyshev-triangle** transport operators $T_{yz}$ (pure $X$, weight $L_z(L_z+1)/2$) and $T_{xz}$ (pure $Y$) whose mutual commutation **toggles with $L_z \bmod 4$**: $[T_{yz}, T_{xz}] = (-1)^{L_z/2}$ under `trunc_z` and $(-1)^{L_z/2 - 1}$ under `z_pin`, plus explicit $\Gamma = A - A^\dagger$ splitting.
   - **Example 5 ($\mathbb{Z}_2^{\mathrm{swap}}$-gauged bilayer X-cube non-Abelian fracton model, following [arXiv:1905.05771](https://arxiv.org/abs/1905.05771)):** Exact $T^3$ GSD summed over all 8 flat $\mathbb{Z}_2^{\mathrm{swap}}$ flux sectors (e.g., $147456 = 9\cdot 2^{14}$ on $2^3$, $540278784 = 16488\cdot 2^{15}$ on $3^3$ — non-power-of-2 GSD confirming non-Abelian fracton order), fracton fusion rule $F \otimes F = 1^+ \oplus 1^- \oplus (f_1 f_2)^+ \oplus (f_1 f_2)^-$ ($d_F = 2$), and FTH sandwich switching `(ee, ee) + Dir` $\leftrightarrow$ `(mm, mm) + Neu`: Dirichlet yields a bilayer TFPIM with non-Abelian subsystem symmetry group $G_{L_x,L_y} = (\mathbb{Z}_2^{\mathrm{sub},(1)} \times \mathbb{Z}_2^{\mathrm{sub},(2)}) \rtimes \mathbb{Z}_2^{\mathrm{swap}}$ of order $2^{2L_x+2L_y-1}$ (containing $D_4$ subgroups); Neumann yields non-invertible $\mathrm{Rep}(G_{L_x,L_y})$ operators $\mathcal{D}_r = S_r^{(1)} + S_r^{(2)}$ satisfying $\mathcal{D}_r^2 = 2(1 + \eta_r)$ with $\dim\ker\mathcal{D}_r = D^2/4$ ($D = 2^{L_x L_y}$); and the duality operator $D = \sqrt{2}\, V_{\mathrm{Neu}}^\top (D_\square \otimes D_\square)$ satisfies $D^\dagger D = |G_{L_x,L_y}|\, \Pi_{G\text{-inv}}$ to machine precision on $2\times 2, 2\times 3, 3\times 2$.

---

## 2. General FTH Sandwich Theorem for Translation-Invariant $\mathbb{Z}_N$ Pauli Stabilizer Models

### 2.1 Setup and Notation

Following the Laurent-polynomial formalism of [arXiv:2606.03582](https://arxiv.org/abs/2606.03582) (App. F, generalized to arbitrary $N \ge 2$):

- Let $R = \mathbb{Z}_N[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$ and $R_\partial = \mathbb{Z}_N[x^{\pm 1}, y^{\pm 1}]$, with involution $\overline{x^a y^b z^c} = x^{-a} y^{-b} z^{-c}$ and $M^\dagger = \overline{M}^T$.
- A single $N$-dimensional qudit obeys $X|j\rangle = |j+1 \bmod N\rangle$, $Z|j\rangle = \omega^j |j\rangle$, $\omega = e^{2\pi i/N}$, $ZX = \omega XZ$.
- On $\mathbb{Z}^3$ with $q$ qudits per unit cell, finite-support Pauli operators modulo phases form $P = R^{2q}$, with Hermitian-skew symplectic pairing $\Omega(u, v) = u^\dagger \lambda_q v \in R$, $\lambda_q = \begin{pmatrix} 0 & I_q \\ -I_q & 0 \end{pmatrix}$, so $p(u)p(v) = \omega^{-\Omega(u,v)_0} p(v)p(u)$, where $w_0$ is the constant coefficient of $w$. Note $\Omega(u, mv) = m\,\Omega(u,v)$, $\Omega(mu, v) = \bar{m}\,\Omega(u,v)$, $\Omega(v, u) = -\overline{\Omega(u, v)}$, and $\Omega(u, u)_0 = 0 \pmod N$.
- A translation-invariant stabilizer code is given by a finite-range matrix $\sigma: G = R^m \to P = R^{2q}$ with $\sigma^\dagger \lambda_q \sigma = 0$ and syndrome map $\epsilon = \sigma^\dagger \lambda_q : P \to E = R^m$. We assume the **bulk topological-order condition** (infinite-volume exactness):
  $$\ker \epsilon = \operatorname{im} \sigma \quad \text{in } P.$$
- Truncate $\mathbb{Z}^3$ to a slab $z \in [0, L_z - 1]$ with $x, y \in \mathbb{Z}$ infinite, so the slab Pauli module is $\pi P \cong R_\partial^{2q L_z}$ (viewed as a submodule of $P$ by zero-padding outside $[0, L_z - 1]$). Let:
  - $S_{\mathrm{full}} := \operatorname{im}(\sigma) \cap \pi P$ (all finite-support bulk stabilizers whose support lies inside the slab; this automatically includes purely planar stabilizers inside $z = 0$ or $z = L_z - 1$, such as $B_{v,xy}$ at $z = 0$ in X-cube, and any cancellation combinations of truncated stabilizers).
  - $G^{\mathrm{bot}} = \{ \pi \sigma(s) : s \in G,\, \operatorname{supp}(\sigma(s)) \text{ meets both } z < 0 \text{ and } [0, L_z - 1] \}$ (generated over $R_\partial$ by finitely many truncated bottom stabilizers $\sigma^{\mathrm{bot}}: R_\partial^{k_{\mathrm{bot}}} \to \pi P$), with bottom syndrome map $\epsilon^{\mathrm{bot}} = (\sigma^{\mathrm{bot}})^\dagger \lambda_{q L_z} : \pi P \to E^{\mathrm{bot}} = R_\partial^{k_{\mathrm{bot}}}$.
  - $G^{\mathrm{top}}$ defined symmetrically for stabilizers meeting both $z \ge L_z$ and $[0, L_z - 1]$, with top syndrome map $\epsilon^{\mathrm{top}}$.
  - A translation-invariant **top boundary stabilizer module** $S^{\mathrm{top}} \subset \pi P$ supported within finite depth $w$ of $z = L_z - 1$ such that $S_{(T)} := S_{\mathrm{full}} + S^{\mathrm{top}}$ is isotropic ($S_{(T)} \subset S_{(T)}^\Omega$).
- Define the **low-energy-preserving operator module** $\mathcal{O}_{(T)} := S_{(T)}^\Omega / S_{(T)}$ (equipped with the induced pairing $\Omega$), where $S_{(T)}^\Omega = \{ O \in \pi P : \Omega(s, O) = 0 \;\forall s \in S_{(T)} \}$. Note that $\epsilon^{\mathrm{bot}}$ descends to $\mathcal{O}_{(T)} \to E^{\mathrm{bot}}$ provided $G^{\mathrm{bot}}$ commutes with $S^{\mathrm{top}}$ (automatic when $L_z > r_z + w$, where $r_z$ is the finite bulk stabilizer $z$-range and $w$ is the top-boundary depth).

**Definition (Local Top-Boundary Completeness).** We say $S^{\mathrm{top}}$ is *locally complete* if every finite-support $O \in S_{(T)}^\Omega$ with $\epsilon^{\mathrm{bot}}(O) = 0$ satisfies $\epsilon^{\mathrm{top}}(O) \in \epsilon^{\mathrm{top}}(S^{\mathrm{top}})$. (Physically: every finite-support configuration of condensed top-boundary excitations compatible with zero bulk and bottom syndrome is already produced by top stabilizers.) *Note:* Local completeness on the infinite plane $\mathbb{Z}^2$ is taken as a hypothesis in Lemma 1 and verified numerically on finite slabs in Sections 3–6 (not separately proved on $\mathbb{Z}^2$ for Examples 2–4).

### 2.2 Lemma 1 (Bulk-to-Boundary Injectivity and Nondegeneracy)

**Lemma 1.** *Let $N \ge 2$ be arbitrary (prime or non-prime), CSS or non-CSS, with $\ker \epsilon = \operatorname{im} \sigma$ on $\mathbb{Z}^3$, and let $r_z$ be the finite bulk stabilizer $z$-range. Assume $L_z > r_z$ (and $L_z > r_z + w$ to guarantee $G^{\mathrm{bot}} \subset S_{(T)}^\Omega$). If $S^{\mathrm{top}}$ is locally complete and $G^{\mathrm{bot}} \subset S_{(T)}^\Omega$, then:*
1. *$\epsilon^{\mathrm{bot}} : \mathcal{O}_{(T)} \to E^{\mathrm{bot}}$ is injective.*
2. *The induced Hermitian-skew pairing $\Omega$ on $\mathcal{O}_{(T)}$ is nondegenerate: $\operatorname{rad}(\Omega) = \{ O \in \mathcal{O}_{(T)} : \Omega(O, O') = 0 \;\forall O' \in \mathcal{O}_{(T)} \} = 0$.*

*Proof.*
(1) Let $O \in S_{(T)}^\Omega$ satisfy $\epsilon^{\mathrm{bot}}(O) = 0$. By local completeness, there exists $s_{\mathrm{top}} \in S^{\mathrm{top}}$ such that $\epsilon^{\mathrm{top}}(O) = \epsilon^{\mathrm{top}}(s_{\mathrm{top}})$. Set $O' := O - s_{\mathrm{top}} \in \pi P$. Because $s_{\mathrm{top}} \in S^{\mathrm{top}} \subset S_{(T)}$ and $G^{\mathrm{bot}} \subset S_{(T)}^\Omega$, we have $\epsilon_{\mathrm{full}}(O') = 0$, $\epsilon^{\mathrm{bot}}(O') = 0$, and $\epsilon^{\mathrm{top}}(O') = 0$. View $O'$ in $P$ by zero-padding outside $[0, L_z - 1]$. Because $L_z > r_z$, no bulk stabilizer translate $\sigma(s) \in \operatorname{im}(\sigma)$ crosses both boundaries, so:
- if $\operatorname{supp}(\sigma(s)) \cap [0, L_z - 1] = \varnothing$, then $\Omega(\sigma(s), O') = 0$ trivially;
- if $\operatorname{supp}(\sigma(s)) \subset [0, L_z - 1]$, then $\sigma(s) \in S_{\mathrm{full}}$, so $\Omega(\sigma(s), O') = 0$;
- if $\operatorname{supp}(\sigma(s))$ crosses $z = 0$ (resp. $z = L_z - 1$), then $\Omega(\sigma(s), O') = \Omega(\pi \sigma(s), O') = 0$ because $\epsilon^{\mathrm{bot}}(O') = 0$ (resp. $\epsilon^{\mathrm{top}}(O') = 0$).

Hence $\epsilon(O') = 0$ in $P$. By bulk exactness $\ker \epsilon = \operatorname{im} \sigma$, $O' \in \operatorname{im}(\sigma) \cap \pi P = S_{\mathrm{full}}$. Thus $O = O' + s_{\mathrm{top}} \in S_{\mathrm{full}} + S^{\mathrm{top}} = S_{(T)}$, so $[O] = 0$ in $\mathcal{O}_{(T)}$.

(2) If $[O] \in \operatorname{rad}(\Omega)$, then in particular $\Omega(g, O) = 0$ for all $g \in G^{\mathrm{bot}} \subset S_{(T)}^\Omega$, i.e., $\epsilon^{\mathrm{bot}}(O) = 0$. By (1), $[O] = 0$. $\square$

*(Remark: This 6-line argument generalizes Lemma H.1 of [arXiv:2606.03582](https://arxiv.org/abs/2606.03582) to all $N$, all stabilizer ranges, and non-CSS codes. Note the exact failure mode on a finite periodic torus $T^2_{L_x, L_y}$: non-contractible operators that wrap $x$ or $y$ are absent from $\pi P$ on infinite $\mathbb{Z}^2$ but appear in $\ker(\epsilon^{\mathrm{bot}}|_{\mathcal{O}_{(T)}^{\mathrm{torus}}})$ — these are precisely the symmetry indicators, twist indicators, and horizontal bulk planon/lineon logicals!)*

### 2.3 Lemma 2 (Finite Generation by Bottom Gauge and Transport Operators)

**Lemma 2.** *Under the hypotheses of Lemma 1, $\mathcal{O}_{(T)}$ is a finitely generated $R_\partial$-module. Consequently, for each fixed $L_z$, there exist finitely many finite-support $z$-transport operators $T_1, \dots, T_t \in S_{(T)}^\Omega$ such that the images of $G^{\mathrm{bot}}$ and $\{T_1, \dots, T_t\}$ generate all of $\mathcal{O}_{(T)}$ over $R_\partial$.*

*Proof.* Since $\mathbb{Z}_N$ is Noetherian, Hilbert's basis theorem implies $\mathbb{Z}_N[x, y]$ is Noetherian, and hence its localization $R_\partial = \mathbb{Z}_N[x^{\pm 1}, y^{\pm 1}]$ is Noetherian. By Lemma 1(1), $\mathcal{O}_{(T)}$ embeds as an $R_\partial$-submodule of the finitely generated free module $E^{\mathrm{bot}} \cong R_\partial^{k_{\mathrm{bot}}}$. Every submodule of a finitely generated module over a Noetherian ring is finitely generated. Choosing any finite generating set and adding $G^{\mathrm{bot}}$ yields the claim. $\square$

### 2.4 Theorem 1 (Prime-$p$ CSS FTH Sandwich Theorem)

**Theorem 1.** *Let $p$ be prime, and let a 3D translation-invariant $\mathbb{Z}_p$ CSS stabilizer code with bulk exactness $\ker \epsilon = \operatorname{im} \sigma$ be placed on a slab $z \in [0, L_z - 1]$ (with $L_z > r_z + w$) with a locally complete translation-invariant CSS top boundary $S^{\mathrm{top}}$ and $G^{\mathrm{bot}} \subset S_{(T)}^\Omega$. Write $\mathcal{O}_{(T)} = \mathcal{O}_X \oplus \mathcal{O}_Z$ ($X$-type and $Z$-type submodules). Let $L := \mathcal{O}_Z^* = \operatorname{Hom}_{R_\partial}(\mathcal{O}_Z, R_\partial)$. Then:*
1. *$L$ is a finitely generated projective $R_\partial$-module of finite rank $r$, and is stably free: there exists $s \ge 0$ such that $L \oplus R_\partial^s \cong R_\partial^{r+s}$ (and canonically $L^* \oplus R_\partial^s \cong R_\partial^{r+s}$).*
2. *There exist injective $R_\partial$-linear maps*
   $$\Phi_X : \mathcal{O}_X \hookrightarrow L \oplus R_\partial^s \cong R_\partial^{r+s} \tilde{X}, \qquad \Phi_Z : \mathcal{O}_Z \hookrightarrow L^* \oplus R_\partial^s \cong R_\partial^{r+s} \tilde{Z}$$
   *preserving all $R_\partial$-relations and all commutation phases:*
   $$\Omega(\Phi_X(O_X), \Phi_Z(O_Z)) = \Phi_X(O_X)^\dagger \Phi_Z(O_Z) = \Omega(O_X, O_Z) \quad \forall O_X \in \mathcal{O}_X, O_Z \in \mathcal{O}_Z,$$
   *with $\Omega(\Phi_X, \Phi_X) = \Omega(\Phi_Z, \Phi_Z) = 0$.*
3. *Under $\Phi = \Phi_X \oplus \Phi_Z$, any translation-invariant bottom Hamiltonian $H_{\mathrm{bot}} = -\sum_m m \big(\sum_i g_i G_{X,i}^{\mathrm{bot}} + \sum_j h_j G_{Z,j}^{\mathrm{bot}} + \text{h.c.}\big)$ maps faithfully to a local 2D $\mathbb{Z}_p$-qudit Hamiltonian $\tilde{H}_{(T)}$ on $r+s$ qudits/site (with the abstract direct summand $0 \oplus R_\partial^s$ yielding $s$ decoupled local Pauli constraints when $s > 0$).*
4. *Let $\widehat{R_\partial} = \operatorname{Hom}_{\mathbb{F}_p}(R_\partial, \mathbb{F}_p)$ be the Pontryagin dual (all formal doubly-infinite configurations $\sum_{(i,j)\in\mathbb{Z}^2} u_{i,j} x^i y^j$, $u_{i,j} \in \mathbb{F}_p$, paired by $\langle u, f \rangle = (u\bar{f})_0$). Writing $M_X: R_\partial^{k_X} \to L$ and $M_Z: R_\partial^{k_Z} \to L^*$ for the restrictions of $\Phi_X, \Phi_Z$ to $G_X^{\mathrm{bot}}, G_Z^{\mathrm{bot}}$, the (possibly infinite-support) Pauli symmetry indicators of $\tilde{H}_{(T)}$ on the $L$-sector are canonically*
   $$\operatorname{Sym}_Z(\tilde{H}_{(T)}) \cong \operatorname{Hom}_{\mathbb{F}_p}(\operatorname{coker} M_X, \mathbb{F}_p), \qquad \operatorname{Sym}_X(\tilde{H}_{(T)}) \cong \operatorname{Hom}_{\mathbb{F}_p}(\operatorname{coker} M_Z, \mathbb{F}_p).$$
   *In particular, if $G^{\mathrm{bot}}$ does not generate all of $\mathcal{O}_{(T)}$ (i.e., there exists a nontrivial transport operator $T \notin \langle G^{\mathrm{bot}} \rangle$), then at least one of $\operatorname{Sym}_X$ or $\operatorname{Sym}_Z$ is guaranteed nonzero (and acts nontrivially on $T$); and if $M_X$ (resp. $M_Z$) is non-surjective with $\operatorname{coker} M_X$ infinite-dimensional over $\mathbb{F}_p$ (e.g., Krull dimension $\ge 1$, as in subsystem and fractal models), the symmetry group is infinite with subsystem or fractal support.*

*Proof.*
(1) By Lemma 2, $\mathcal{O}_Z$ is finitely generated over the Noetherian ring $R_\partial = \mathbb{F}_p[x^{\pm 1}, y^{\pm 1}]$, so it admits a finite free presentation $R_\partial^a \xrightarrow{\alpha} R_\partial^b \to \mathcal{O}_Z \to 0$. Applying $\operatorname{Hom}_{R_\partial}(-, R_\partial)$ yields an exact sequence
$$0 \longrightarrow L \longrightarrow R_\partial^b \xrightarrow{\alpha^T} R_\partial^a \longrightarrow \operatorname{coker}(\alpha^T) \longrightarrow 0.$$
Because $\mathbb{F}_p[x, y]$ has global dimension $2$ (Hilbert's syzygy theorem) and localization cannot increase global dimension, $\operatorname{gldim}(R_\partial) \le 2$. Hence $\operatorname{projdim}(\operatorname{coker}(\alpha^T)) \le 2$. By dimension shifting along the exact sequence above, $\operatorname{projdim}(L) = 0$, so $L$ is finitely generated projective.

To see $L$ is stably free, recall that for any regular Noetherian ring $A$, $K_0(A) \cong G_0(A)$, $\mathbb{A}^1$-invariance gives $G_0(A[t]) \cong G_0(A)$, and in the localization exact sequence $G_0(A) \xrightarrow{i_*} G_0(A[t]) \xrightarrow{j^*} G_0(A[t, t^{-1}]) \to 0$ the pushforward $i_*([M]) = [M[t]/(t)] = [M[t]] - [t M[t]] = 0$ vanishes, so $K_0(A[t, t^{-1}]) \cong K_0(A)$. Applying this twice to $A = \mathbb{F}_p$ yields $K_0(R_\partial) \cong K_0(\mathbb{F}_p) \cong \mathbb{Z}$, so $[L] = r[R_\partial]$ for $r = \operatorname{rank}(L)$, i.e., $L \oplus R_\partial^s \cong R_\partial^{r+s}$ for some $s \ge 0$. Dualizing preserves direct sums, giving $L^* \oplus R_\partial^s \cong R_\partial^{r+s}$. (Note: in all concrete examples tested here, $s = 0$ holds directly.)

(2) Fix dual bases $\{e_1, \dots, e_{r+s}\}$ of $L \oplus R_\partial^s$ and $\{e^1, \dots, e^{r+s}\}$ of $L^* \oplus R_\partial^s$ with $e^j(e_i) = \delta_{ij}$ (note that when $s > 0$ and $L$ is merely stably free rather than free, this basis does not in general split into a basis of $L$ and a basis of $R_\partial^s$, so we expand over all $r+s$ coordinates). For $O_Z \in \mathcal{O}_Z$, embed via the canonical evaluation map $\operatorname{ev}: \mathcal{O}_Z \to L^* = \mathcal{O}_Z^{**}$ and expand $(\operatorname{ev}(O_Z), 0) = \sum_{i=1}^{r+s} c_i e^i$ to define $\Phi_Z(O_Z) := (c_1, \dots, c_{r+s})^T \in R_\partial^{r+s}\tilde{Z}$ (manifestly $R_\partial$-linear). For $O_X \in \mathcal{O}_X$, define $f_{O_X} \in L = \mathcal{O}_Z^*$ by $f_{O_X}(O_Z) := \Omega(O_X, O_Z)$ (which is $R_\partial$-linear in $O_Z$ and conjugate-linear in $O_X$), and expand $(f_{O_X}, 0) = \sum_{i=1}^{r+s} \bar{a}_i e_i$ to define $\Phi_X(O_X) := (a_1, \dots, a_{r+s})^T \in R_\partial^{r+s}\tilde{X}$, which is strictly $R_\partial$-linear in $O_X$ since $f_{m O_X} = \bar{m} f_{O_X} = \sum_{i=1}^{r+s} \overline{m a_i} e_i$. Using $\lambda_{r+s} = \begin{pmatrix} 0 & I_{r+s} \\ -I_{r+s} & 0 \end{pmatrix}$ and the canonical pairing between $L \oplus R_\partial^s$ and $L^* \oplus R_\partial^s$,
$$\Omega(\Phi_X(O_X), \Phi_Z(O_Z)) = \Phi_X(O_X)^\dagger \Phi_Z(O_Z) = \sum_{i=1}^{r+s} \bar{a}_i c_i = (f_{O_X}, 0)\big((\operatorname{ev}(O_Z), 0)\big) = f_{O_X}(O_Z) = \Omega(O_X, O_Z),$$
matching the slab symplectic pairing identically, while $\Omega(\Phi_X, \Phi_X) = \Omega(\Phi_Z, \Phi_Z) = 0$. If $\Phi_X(O_X) = 0$, then $\Omega(O_X, O_Z) = 0$ for all $O_Z \in \mathcal{O}_Z$, so $O_X \in \operatorname{rad}(\Omega) = 0$ by Lemma 1(2). If $\Phi_Z(O_Z) = 0$, then $(\operatorname{ev}(O_Z), 0) = 0$, so $f_{O_X}(O_Z) = \Omega(O_X, O_Z) = 0$ for all $O_X \in \mathcal{O}_X$, hence $O_Z \in \operatorname{rad}(\Omega) = 0$ by Lemma 1(2).

(3) Immediate from (2), since $\Phi_X(G_{X,i}^{\mathrm{bot}})$ and $\Phi_Z(G_{Z,j}^{\mathrm{bot}})$ are finite Laurent-polynomial vectors (local 2D Pauli terms), and the $s$ generators of the abstract direct summand $0 \oplus R_\partial^s \subset L^* \oplus R_\partial^s$ (resp. $0 \oplus R_\partial^s \subset L \oplus R_\partial^s$) yield $s$ decoupled local Pauli constraints annihilating $\operatorname{im}\Phi_X$ and $\operatorname{im}\Phi_Z$ (not necessarily supported on the last $s$ coordinate qudits when $L$ is not free).

(4) A Pauli operator $\tilde{Z}(v)$ with $v \in \widehat{R_\partial}^r$ (or $v \in \widehat{R_\partial}^{r+s}$ annihilating the $s$ ancilla constraints) commutes with all $\Phi_Z(G_Z^{\mathrm{bot}})$ trivially and with all translates of $\Phi_X(G_X^{\mathrm{bot}}) = \operatorname{im}(M_X)$ iff $\langle v, m M_X w \rangle = 0$ for all $m \in R_\partial$ and $w \in R_\partial^{k_X}$, i.e., $v$ vanishes on $\operatorname{im}(M_X) \subset L$, i.e., $v \in \operatorname{Hom}_{\mathbb{F}_p}(L / \operatorname{im}(M_X), \mathbb{F}_p)$. Symmetrically, $\tilde{X}(u)$ commutes with $\tilde{H}_{(T)}$ iff $u \in \operatorname{Hom}_{\mathbb{F}_p}(L^* / \operatorname{im}(M_Z), \mathbb{F}_p)$. Because $\mathbb{F}_p$ is a field, $\operatorname{Hom}_{\mathbb{F}_p}(M, \mathbb{F}_p) \neq 0 \iff M \neq 0$. If $G_X^{\mathrm{bot}} \subsetneq \mathcal{O}_X \subset L$, then $\operatorname{im}(M_X) \subsetneq L$, so $\operatorname{coker} M_X \neq 0$ and $\operatorname{Sym}_Z \neq 0$ (and identically for $Z \leftrightarrow X$). Furthermore, since $\operatorname{coker} M_X$ surjects onto $\mathcal{O}_X / \operatorname{im}(M_X)$, any $T \in \mathcal{O}_X \setminus \operatorname{im}(M_X)$ is detected (charged) by at least one symmetry $v \in \operatorname{Sym}_Z$! $\square$

*(Checks on [arXiv:2606.03582](https://arxiv.org/abs/2606.03582): For Haah `(Z)`, $\mathcal{O}_Z = R_\partial \cdot 1$ and $\mathcal{O}_X = (A_{L_z}, F)$, so $L = \mathcal{O}_Z^* = R_\partial$, $r=1, s=0$, $\Phi_X(G_1^{\mathrm{bot}}) = \bar{x}\bar{y}F\tilde{X}$, $\Phi_X(T_{e_Z,z}) = A_{L_z}\tilde{X}$, $\Phi_Z(G_2^{\mathrm{bot}}) = \tilde{Z}$, and $\operatorname{Sym}_Z = \operatorname{Hom}_{\mathbb{F}_2}(R_\partial/(F), \mathbb{F}_2) = \operatorname{ann}_{\widehat{R_\partial}}(\bar{F})$ (equivalent to the $\tilde{X}/\tilde{Z}$ convention of [arXiv:2606.03582] up to a global Hadamard). For X-cube `(ee)`, `(mm)`, and `(em)`, $\mathcal{O}_X \cong \mathcal{O}_Z \cong R_\partial$, $L = R_\partial$, $r=1, s=0$, recovering Eq. (11), Fig. 5, Fig. 6, and Fig. 9 of [arXiv:2606.03582] verbatim.)*

### 2.5 Theorem 1' (General $\mathbb{Z}_N$ CSS or Non-CSS Gauss-Law Embedding)

Over non-prime $\mathbb{Z}_N$ (e.g., $\mathbb{Z}_4$), $R_\partial = \mathbb{Z}_N[x^{\pm 1}, y^{\pm 1}]$ has zero divisors and infinite global dimension, so Theorem 1(1) fails in general (and mixed-order transport operators appear, as in Example 2!). Nevertheless, we obtain an exact embedding into a **local Gauss-law-constrained** 2D $\mathbb{Z}_N$-qudit system:

**Theorem 1'.** *Under the hypotheses of Lemma 1 for arbitrary $N \ge 2$ (prime or non-prime, CSS or non-CSS), let $\{e_1, \dots, e_s\}$ be any finite generating set of $\mathcal{O}_{(T)}$ over $R_\partial$ (Lemma 2), let $K := \ker(\pi_e: R_\partial^s \twoheadrightarrow \mathcal{O}_{(T)})$, and let $\Gamma \in R_\partial^{s \times s}$ be the Gram matrix $\Gamma_{ij} = \Omega(e_i, e_j)$. Then:*
1. *$\Gamma$ decomposes as $\Gamma = A - A^\dagger$ for a matrix $A \in R_\partial^{s \times s}$: take $A_{ij} = \Gamma_{ij}$ for $i < j$, $A_{ij} = 0$ for $i > j$, and for each diagonal entry $\Gamma_{ii}$ (which satisfies $\Gamma_{ii,0} = 0$ and $\Gamma_{ii,-m} = -\Gamma_{ii,m}$), set $A_{ii,m} = \Gamma_{ii,m}$ for $m \in H$ (the lexicographic positive half-plane of $\mathbb{Z}^2$) and $0$ otherwise.*
2. *The $R_\partial$-linear map $\Psi_0 = \begin{pmatrix} I_s \\ A \end{pmatrix} : R_\partial^s \to R_\partial^{2s}$ (i.e., $\Psi_0(e_j) = \tilde{X}_j + \sum_i A_{ij}\tilde{Z}_i$) is injective, satisfies $\Psi_0^\dagger \lambda_s \Psi_0 = \Gamma$, and maps $K$ onto a finitely generated isotropic (mutually commuting) stabilizer module $\Psi_0(K) \subset \Psi_0(R_\partial^s)^\Omega \subset R_\partial^{2s}$.*
3. *Therefore $\Psi_0$ descends to an exact injective symplectic $R_\partial$-module isomorphism*
   $$\overline{\Psi}_0 : \mathcal{O}_{(T)} \xrightarrow{\;\sim\;} \Psi_0(R_\partial^s) / \Psi_0(K) \;\subset\; \Psi_0(K)^\Omega / \Psi_0(K).$$
   *For CSS codes (where $A$ can be chosen block-off-diagonal so every element of $\Psi_0(K)$ is pure $X$ or pure $Z$, hence has canonical eigenvalue $+1$ with zero phase ambiguity), $\overline{\Psi}_0(H_{\mathrm{bot}})$ is realized faithfully on the constrained 2D $\mathbb{Z}_N$-qudit Hilbert space $\mathcal{H}_{\mathrm{phys}} = \{|\psi\rangle : p(\Psi_0(u))|\psi\rangle = |\psi\rangle \;\forall u \in K\}$. (For non-CSS codes over even $N$, one lifts generators of $K$ with the exact phases inherited from $S_{(T)}$ using a consistent generator ordering so that the phase lift $\tilde{s}: K \to \langle \hat{q}_i \rangle$ is a translation-invariant homomorphism and $-I$ does not lie in the generated stabilizer group.)*
4. *For any bottom gauge generator matrix $M_{\mathrm{bot}}: R_\partial^{k_{\mathrm{bot}}} \to R_\partial^s$ (so $\Psi_0(G^{\mathrm{bot}}) = \Psi_0 M_{\mathrm{bot}}$), any infinite-support Pauli $(u, v) \in \widehat{R_\partial}^{2s}$ satisfying $M_{\mathrm{bot}}^\dagger(v - A^\dagger u) = 0$ and $K^\dagger(v - A^\dagger u) = 0$ commutes with both $\overline{\Psi}_0(H_{\mathrm{bot}})$ and all Gauss-law constraints $\Psi_0(K)$.*

*Proof.* (1) For $i < j$, $(A - A^\dagger)_{ij} = \Gamma_{ij}$; for $i > j$, $(A - A^\dagger)_{ij} = -\Gamma_{ji}^\dagger = \Gamma_{ij}$; for $i = j$, $(A - A^\dagger)_{ii,m}$ equals $\Gamma_{ii,m}$ for $m \in H$, $-\Gamma_{ii,-m} = \Gamma_{ii,m}$ for $m \in -H$, and $0 = \Gamma_{ii,0}$ for $m = 0$. (2) $\Psi_0$ is injective because its top $s \times s$ block is $I_s$. Direct block multiplication gives $\lambda_s \Psi_0 = (A, -I_s)^T$ and $\Psi_0^\dagger \lambda_s \Psi_0 = (I_s, A^\dagger)(A, -I_s)^T = A - A^\dagger = \Gamma$. For any $u \in K$ and $v \in R_\partial^s$, $\Omega(\Psi_0(u), \Psi_0(v)) = u^\dagger \Gamma v = \Omega(\pi_e(u), \pi_e(v)) = 0$; in particular $\Psi_0(K)$ is isotropic. Noetherianity of $R_\partial$ implies $K$ (and hence $\Psi_0(K)$) is finitely generated. (3) $\Psi_0(v) \in \Psi_0(K) \iff v \in K$ by injectivity of $\Psi_0$. (4) Immediate from $\Omega(\Psi_0(w), (u, v)) = w^\dagger(v - A^\dagger u)$. $\square$

### 2.6 Summary of Exact Obstructions / Subtle Failures Revealed by Theorems 1–1'

1. **Failure of Local Top-Boundary Completeness:** Deleting a line of top stabilizers (as in the twist-DOF enlargement of [arXiv:2606.03582](https://arxiv.org/abs/2606.03582)) or choosing a boundary with uncondensed local logicals (cf. [arXiv:2308.00138](https://arxiv.org/abs/2308.00138)) violates Lemma 1(1).
2. **Non-free / Mixed-Order Modules over Non-Prime $\mathbb{Z}_N$:** As shown in Example 2 ($\mathbb{Z}_4$ X-cube $(e^2 m^2)$), $\mathcal{O}_{(T)}$ cannot be embedded into a single unconstrained $\mathbb{Z}_4$ qudit per site; the minimal faithful realization is a $\mathbb{Z}_2$-gauged $\mathbb{Z}_4$ model carrying an exact local Gauss law.
3. **Slab-Thickness ($L_z$) Dependence of Transport & Commutation:** In type-II Haah's code ($A_{L_z}$, Example 3) and non-CSS Chamon's model (Chebyshev triangles $U_{L_z}$ with $[T_{yz}, T_{xz}] = (-1)^{L_z/2}$, Example 4), the minimal bottom syndrome and even mutual commutation of finite-support transport operators depend explicitly on $L_z$.
4. **Finite-Torus Artifacts vs Infinite-Plane Exactness:** On periodic $T^2_{L_x, L_y}$, $\ker(\epsilon^{\mathrm{bot}})$ is nonzero and equals the torus symmetry/twist/bulk-planon sector (e.g., $\ker_{R_{L,L}}(\bar{F}_3)$ for $\mathbb{Z}_3$ Haah and $2\gcd(L_x/2, L_y/2)$ for Chamon). Similarly, on small $L_y = 4$ Chamon slabs, a weight-4 diamond operator appears by periodic wraparound ($0+2 \equiv 0-2 \pmod 4$) that does *not* survive on $L_y \ge 6$.
5. **What Remains Open Relative to the Full Conjecture:** Non-translation-invariant fracton codes, non-stabilizer Abelian/non-Abelian models (e.g., non-solvable cage-nets), chiral fracton models (if any admit gapped boundaries), and proving that the emergent symmetry $\operatorname{Sym}$ is always nontrivial (beyond the stabilizer setting or when $\operatorname{coker} M_X = \operatorname{coker} M_Z = 0$, though in a nontrivial stabilizer fracton code with nontrivial boundary excitations $\operatorname{coker}(\eta^{\mathrm{bot}}) \neq 0$, which rules out $M_X$ and $M_Z$ both being isomorphisms onto $L, L^*$).

---

## 3. Example 1: $\mathbb{Z}_3$ X-Cube Model (Prime Qudit Type-I)

### 3.1 Model and Bulk Fracton Verification

Put one $\mathbb{Z}_3$ qutrit on each edge of the 3D cubic lattice, with $d_x = x-1, d_y = y-1, d_z = z-1$ over $\mathbb{F}_3[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$:
- Cube operator $A_c$ ($X$-type): $(d_y d_z,\; d_z d_x,\; d_x d_y)$ on $(x, y, z)$-edges.
- Cross operators $B_{v,l}$ ($Z$-type): $B_{v,xy} = (\bar{d}_x, -\bar{d}_y, 0)$, $B_{v,yz} = (0, \bar{d}_y, -\bar{d}_z)$, $B_{v,zx} = (-\bar{d}_x, 0, \bar{d}_z)$, where $\bar{d}_\alpha = \alpha^{-1} - 1$. They obey $B_{v,xy} B_{v,yz} B_{v,zx} = 1$ and commute identically with all $A_c$ for every $N \ge 2$.

Verified on $T^3_{L_x, L_y, L_z}$ (`verify_stabilizer_fth.py`, exact $\mathbb{F}_3$ rank):

| $T^3$ Size | $\log_3 \mathrm{GSD}(T^3)$ | $2L_x+2L_y+2L_z-3$ |
|---|---|---|
| $2\times 2\times 2$ | 9 | 9 |
| $2\times 3\times 2$ | 11 | 11 |
| $3\times 2\times 2$ | 11 | 11 |
| $3\times 3\times 2$ | 13 | 13 |
| $3\times 3\times 3$ | 15 | 15 |

### 3.2 Slabs and Top Boundaries `(ee)`, `(mm)`, `(em)`

On a smooth-bottom slab ($z \in [0, L_z]$ vertices; `ee` rough top removes $z=L_z$ horizontal edges leaving 8-edge $A_c^{\mathrm{top}}$; `mm` smooth top keeps $z=L_z$ horizontal edges with 3-leg $B_{v,yz}^{\mathrm{top}}, B_{v,zx}^{\mathrm{top}}$; `em` keeps $x$-edges and removes $y$-edges at $z=L_z$ with 10-edge $A_c^{\mathrm{top}}$ and 3-leg $B_{v,zx}^{\mathrm{top}}$):

| Size | `(ee)` $\log_3\dim\mathcal{H}_{\mathrm{low}}$ | `(ee)` $\log_3|\ker\epsilon^{\mathrm{bot}}|$ | `(mm)` $\log_3\dim\mathcal{H}_{\mathrm{low}}$ | `(em)` $\log_3\dim\mathcal{H}_{\mathrm{low}}$ |
|---|---|---|---|---|
| $2\times 2\times 2$ | 8 | 11 | 9 | 8 |
| $2\times 3\times 2$ | 10 | 12 | 11 | 10 |
| $3\times 2\times 2$ | 10 | 12 | 11 | 10 |
| $3\times 3\times 2$ | 13 | 13 | 14 | 13 |
| $3\times 3\times 3$ | 15 | 17 | 16 | 15 |
| $4\times 2\times 2$ | 12 | 13 | 13 | 12 |

Here $\log_3 \dim \mathcal{H}_{\mathrm{low}} = L_x L_y + 2L_z$ for `(ee)` and `(em)` (and $L_x L_y + 2L_z + 1$ for `(mm)`), where the $2L_z$ term comes from the $L_z$ horizontal planes of $T^2$ non-contractible bulk loops (notice $\log_3|\ker\epsilon^{\mathrm{bot}}|$ increases by $2\times 2 = 4$ when $L_z: 2\to 3$, while $\operatorname{rank}(G^{\mathrm{bot}}/S)$ is strictly independent of $L_z$: for `(ee)` it equals $2L_x L_y - (L_x + L_y - 1) = 5, 8, 8, 13, 13, 11$, and for `(mm)` and `(em)` it equals $2L_x L_y - (L_x + L_y) = 4, 7, 7, 12, 12, 10$ on the six sizes listed above).

Under `(ee)` and `(mm)`, Theorem 1 yields $L = R_\partial$ ($r=1, s=0$), mapping $H_{\mathrm{bot}} = -\sum_m m(A_c^{\mathrm{bot}} + g B_v^{\mathrm{bot}} + \text{h.c.})$ to the **$\mathbb{Z}_3$ transverse-field plaquette Ising model (TFPIM)** with oriented incidence matrix $M_{p,v}$ giving $\tilde{Z}_{x,y} \tilde{Z}_{x+1,y}^{-1} \tilde{Z}_{x,y+1}^{-1} \tilde{Z}_{x+1,y+1}$ and $\tilde{X}_v$, and dual model with $M^\top$.

### 3.3 Explicit Non-Invertible $\mathbb{Z}_3$ Duality Operator $D_\square^{(3)}$

Define $D_\square^{(3)} = 3^{-|V|/2} \sum_{s,t \in \mathbb{Z}_3^{|V|}} \omega^{-t^\top M s} |t\rangle\langle s|$. It intertwines $D_\square^{(3)} Z_p = X'_p D_\square^{(3)}$ and $D_\square^{(3)} X_v = Z'_v D_\square^{(3)}$, absorbs all $3^{L_x+L_y-1}$ $\mathbb{Z}_3$ line-like subsystem symmetries $X(u)$ ($u \in \ker_{\mathbb{F}_3} M$), and satisfies $(D_\square^{(3)})^\dagger D_\square^{(3)} = 3^{L_x+L_y-1} \Pi_{\mathrm{sym}=+1}$:

| Grid | Mode | $\dim$ | $\dim_{\mathbb{F}_3}\ker M$ | $\max\|D^\dagger D - E\|$ | $\max\|\Pi^2-\Pi\|$ | Intertwine err ($Z$/$X$) | Sym absorb err |
|---|---|---|---|---|---|---|---|
| $2\times 2$ | exact dense | 81 | 3 | $2.33\times 10^{-15}$ | $8.33\times 10^{-17}$ | $7.76\times 10^{-17}$ / $7.96\times 10^{-17}$ | $0.0$ |
| $2\times 3$ | exact dense | 729 | 4 | $4.00\times 10^{-15}$ | $4.68\times 10^{-17}$ | $2.53\times 10^{-17}$ / $2.53\times 10^{-17}$ | $0.0$ |
| $3\times 2$ | exact dense | 729 | 4 | $4.00\times 10^{-15}$ | $4.68\times 10^{-17}$ | $2.53\times 10^{-17}$ / $2.53\times 10^{-17}$ | $0.0$ |
| $3\times 3$ | matrix-free sampled | 19683 | 5 | $1.11\times 10^{-16}$ | — | $0.0$ / $0.0$ | $0.0$ |

*(For $3\times 3$, $\dim_{\mathbb{F}_3}\ker M = 5 = L_x + L_y - 1$ is exact; `D^dag D` was checked on 10 random columns against matching and non-matching `Ms` rows, intertwining on 40 random $(t,s)$ pairs per site, and absorption on 20 kernel vectors.)*

---

## 4. Example 2: $\mathbb{Z}_4$ X-Cube with Mixed-Order $(e^2 m^2)$ Top Boundary (Non-Prime Qudit Type-I)

Using the exact same oriented X-cube generators over $\mathbb{Z}_4$ (verified via exact Howell normal form over $\mathbb{Z}_4$, unit-tested against both brute-force enumeration and `sympy` integer Smith normal form):
- Bulk $T^3$ GSD: $4^{2L_x+2L_y+2L_z-3}$ verified for $(2,2,2), (2,3,2), (3,2,2), (3,3,2), (3,3,3)$ ($4^9, 4^{11}, 4^{11}, 4^{13}, 4^{15}$).
- **New mixed-order gapped top boundary $(e^2 m^2)$:** On the rough-top lattice ($3 L_x L_y L_z$ $\mathbb{Z}_4$-qudits), replace the order-4 cube stabilizer $A_c^{\mathrm{top}}$ by **two order-2 stabilizers per unit cell**:
  $$(A_c^{\mathrm{top}})^2 \quad \text{and} \quad (B_{v,yz}^{\mathrm{top}})^2 = (B_{v,zx}^{\mathrm{top}})^2 = Z_{(x,y,L_z-1),\hat{z}}^2$$
  (holding directly on the rough-top lattice). They commute because $Z^2 X^2 = i^4 X^2 Z^2 = X^2 Z^2$, and generate order $2\times 2 = 4$ per cell (matching `(ee)`'s $A_c^{\mathrm{top}}$), condensing the **order-2** lineon $l_z^2$ and **order-2** fracton dipole $f^2$!
- **Transport operators (both order 2):**
  $$T_{l_z^2, z}(x,y) = \prod_{z=0}^{L_z-1} X_{(x,y,z),\hat{z}}^2, \qquad T_{f^2, z}(x,y) = \prod_{z=0}^{L_z-1} Z_{(x,y,z),\hat{x}}^2.$$
  They mutually commute ($2\cdot 2 \equiv 0 \pmod 4$) and commute with all bulk and $(e^2 m^2)$ top stabilizers.
- **Exact isomorphism to 2D $\mathbb{Z}_2$-gauged $\mathbb{Z}_4$ plaquette Ising model (Theorem 1' realization):**
  On each 2D cell $(x,y)$ place one $\mathbb{Z}_4$ qudit $(X_v, Z_v)$ at vertex $v=(x,y)$ and one $\mathbb{Z}_2$ gauge qubit $(\sigma^x, \sigma^z)$ embedded in $\mathbb{Z}_4$ as $(2\sigma^x, \sigma^z)$ with stabilizer $2\sigma^z = 0$ (so $\dim\mathcal{H}_{\mathrm{phys}} = 4^{L_x L_y}$), subject to the exact local Gauss-law stabilizer (corresponding to the slab relation $B_v^{\mathrm{bot}\,2} = T_{f^2,z}(x,y)\, T_{f^2,z}(x-1,y) \bmod S_{(e^2 m^2)}$):
  $$G_v = X_v^2 \, \sigma^x_{x,y} \, \sigma^x_{x-1,y} = 1.$$
  The exact symplectic isomorphism maps:
  $$B_v^{\mathrm{bot}} \mapsto X_v, \quad A_p^{\mathrm{bot}} \mapsto Z_{x,y} Z_{x+1,y}^{-1} Z_{x,y+1}^{-1} Z_{x+1,y+1} \, \sigma^z_{x,y} \sigma^z_{x,y+1}, \quad T_{l_z^2,z}(v) \mapsto Z_v^2, \quad T_{f^2,z}(x,y) \mapsto \sigma^x_{x,y}.$$
  Because $\sum_x G_{x,y} = 2\sum_x X_{x,y} = 0$, the **row** $\mathbb{Z}_4$ symmetries $\prod_x X_{x,y}$ collapse to **order 2**, while column symmetries $\prod_y X_{x,y}$ retain **order 4**, alongside dual $\mathbb{Z}_2$ row symmetries $\prod_x \sigma^z_{x,y}$ — these form a **maximal commuting (Abelian) subgroup** of order $4^{L_x+L_y-1}$. In addition, the order-2 column operator $\prod_y \sigma^x_{0,y}$ (all columns agree modulo $(\prod_y X_{x,y})^2$ and $\prod_y G_{x,y}$; in the 3D slab, the $Z^2$ planar membrane $\prod_{y,z} Z_{(0,y,z),\hat x}^2$) commutes with all $A_p, B_v, G_v, 2\sigma^z$ and **anticommutes** with $\prod_x \sigma^z_{x,y}$, so the **full Pauli symmetry group** is non-Abelian of order $2\cdot 4^{L_x+L_y-1}$ (verified by exact `sympy` SNF nullspace of the symplectic constraint matrix on $2\times 2$, $3\times 2$, and $2\times 3$: `128`, `512`, `512` vs Abelian `64`, `256`, `256`).

| Slab Size | $\dim\mathcal{H}_{\mathrm{low}}^{(ee)}$ | $\dim\mathcal{H}_{\mathrm{low}}^{(mm)}$ | $\dim\mathcal{H}_{\mathrm{low}}^{(e^2m^2)}$ | $|\mathcal{O}_{\mathrm{gen}}/S_{(e^2m^2)}| = |\mathcal{O}_{2\mathrm{D}}/G|$ | $|\mathrm{Sym}_{\mathrm{ab}}/G|$ | $|\mathrm{Sym}_{\mathrm{full}}/G|$ |
|---|---|---|---|---|---|---|
| $2\times 2\times 2$ | $2^{16}$ | $2^{18}$ | $2^{15}$ ($=4^{7.5}$) | $16{,}384$ | $64$ | $128$ |
| $2\times 2\times 3$ | — | — | $2^{19}$ ($=4^{9.5}$) | $16{,}384$ | $64$ | $128$ |
| $3\times 2\times 2$ | $2^{20}$ | $2^{22}$ | $2^{19}$ ($=4^{9.5}$) | $2{,}097{,}152$ | $256$ | $512$ |
| $3\times 2\times 3$ | — | — | $2^{23}$ ($=4^{11.5}$) | $2{,}097{,}152$ | $256$ | $512$ |
| $3\times 3\times 2$ | $2^{26}$ | $2^{28}$ | $2^{25}$ ($=4^{12.5}$) | $8{,}589{,}934{,}592$ | $1{,}024$ | $2{,}048$ |
| $4\times 3\times 2$ | — | — | $2^{31}$ ($=4^{15.5}$) | $17{,}592{,}186{,}044{,}416$ | $4{,}096$ | $8{,}192$ |

*(Note: Full `sympy` SNF nullspace exhaustiveness is checked on $2\times 2, 3\times 2, 2\times 3$; at $3\times 3$ and $4\times 3$, `2048` and `8192` are the orders of the subgroup generated by the Abelian rows/cols plus $\prod_y \sigma^x_{0,y}$, matching $2\cdot 4^{L_x+L_y-1}$. Note the half-integer power of 4, $\dim\mathcal{H}_{\mathrm{low}}^{(e^2m^2)} = \frac{1}{2}\cdot 4^{L_x L_y + 2L_z}$, a direct signature of the mixed-order $\mathbb{Z}_2$ constraint impossible for unconstrained $\mathbb{Z}_4$-qudit models, exact $L_z$-independence of $|\mathcal{O}_{\mathrm{gen}}/S|$ between $L_z=2$ and $L_z=3$, and exact slab relation $2B_v^{\mathrm{bot}} + (1+x^{-1})T_{f^2,z} \in S_{(e^2m^2)}$ verified at every size.)*

---

## 5. Example 3: $\mathbb{Z}_3$ and $\mathbb{Z}_4$ Haah's Cubic Codes (Type-II Fractal Models)

### 5.1 Construction, Bulk Exactness, and Proof of No String Operators for $\mathbb{Z}_3$

Define two qudits per vertex over $R = \mathbb{Z}_N[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$ with
$$a = 1 + xy + xz + yz, \quad b = 1 + x + y + z, \quad c = -\bar{b}\,xyz = -(xy + xz + yz + xyz), \quad d = \bar{a}\,xyz = x + y + z + xyz,$$
and CSS stabilizer map $\sigma_X = (a, b)^T$, $\sigma_Z = (c, d)^T$. Then $\sigma_X^\dagger \sigma_Z = \bar{a}c + \bar{b}d = 0$ identically over $\mathbb{Z}_N$ for *every* $N \ge 2$!

- **Bulk exactness ($\ker\epsilon = \operatorname{im}\sigma$):** In `sympy`, $\gcd(a, b) = 1$ in $\mathbb{F}_2[x,y,z]$, $\mathbb{F}_3[x,y,z]$, and $\mathbb{Z}[x,y,z]$. Over the UFDs $\mathbb{F}_2[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$ and $\mathbb{F}_3[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$, coprimality immediately yields exactness of the Koszul sequence (e.g., $\bar{a}u + \bar{b}w = 0 \implies (u,w) = (-\bar{b}, \bar{a})q \in \operatorname{im}\sigma_Z$). Over $\mathbb{Z}_4$, lifting mod 2 gives $au + bw \equiv 0 \pmod 4 \implies (u,w) = (-b,a)q_0 + 2(u_1, w_1) \implies a u_1 + b w_1 \equiv 0 \pmod 2 \implies (u_1, w_1) \equiv (-b,a)q_1 \pmod 2$, so $(u,w) = (-b,a)(q_0 + 2q_1) \in \operatorname{im}\sigma_Z$ (and similarly for $\sigma_X$).
- **Rigorous All-$v \in \mathbb{Z}^3 \setminus \{0\}$ No-String Proof for $\mathbb{Z}_3$ Haah's Code:**
  Eliminating $x$ from $a = b = 0$ over $\mathbb{F}_3$ gives the Gröbner basis `[x + y + z + 1, y^2 + yz + y + z^2 + z - 1]`. Homogenizing with $w$ and writing $Q_{\mathrm{neg}}(y,z,w) = y^2 + yz + z^2 + yw + zw - w^2$, its symmetric matrix over $\mathbb{F}_3$ is $M_Q = \begin{pmatrix} 1 & 2 & 2 \\ 2 & 1 & 2 \\ 2 & 2 & 2 \end{pmatrix}$ with $\det(M_Q) \equiv 2 \not\equiv 0 \pmod 3$. Thus $\overline{C}: Q_{\mathrm{neg}} = 0$ is a **smooth (hence absolutely irreducible) projective conic** in $\mathbb{P}^2(\overline{\mathbb{F}_3})$, so $(a, b)$ is a **prime ideal** of $\mathbb{F}_3[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$ (and likewise $(\bar{a}, \bar{b})$ by inversion). A string operator along $v = (v_1, v_2, v_3) \in \mathbb{Z}^3 \setminus \{0\}$ moving any nonzero (elementary or composite) excitation requires $x^{v_1} y^{v_2} z^{v_3} - 1$ to be a zero-divisor mod $(a,b)$, hence in $(a,b)$ by primality, i.e., $x^{v_1} y^{v_2} z^{v_3} \equiv 1$ on $\overline{C}$. Setting $s = y - z, t = y + z$ gives $Q_{\mathrm{neg}}(s,t,w) = s^2 + tw - w^2 \pmod 3$ (verified in `sympy`). At infinity ($w=0$), $s=0$, giving a unique point $P_\infty = [1:1:0]$ with $\operatorname{ord}_{P_\infty}(s)=1$, $\operatorname{ord}_{P_\infty}(w)=2$, so $x/w, y/w, z/w$ each have a double pole at $P_\infty$. Their finite zero loci are pairwise disjoint (`sympy` Gröbner bases: $(x=y=0) \to [z+w, w^2]$, $(y=z=0) \to [x+w, w^2]$, $(x=z=0) \to [y+w, w^2]$), each consisting of two distinct points in $\overline{\mathbb{F}_3}$ (e.g., $y=0 \implies z^2+z-1=0$ has discriminant $5 \equiv 2 \pmod 3$). Hence
  $$\operatorname{div}(x) = P_{x,1}+P_{x,2}-2P_\infty, \quad \operatorname{div}(y) = P_{y,1}+P_{y,2}-2P_\infty, \quad \operatorname{div}(z) = P_{z,1}+P_{z,2}-2P_\infty$$
  have disjoint positive parts, so $\operatorname{div}(x^{v_1} y^{v_2} z^{v_3}) = 0 \implies v_1 = v_2 = v_3 = 0$. Therefore $\mathbb{Z}_3$ Haah's code admits **no** string logical operators in any direction!

### 5.2 Fluctuating $T^3$ GSD, Boundary Polynomial $F_N$, Transport Operators, and Fractal Symmetries

Splitting $a = B + zD$, $b = A + z$ with $A = 1+x+y$, $B = 1+xy$, $D = x+y$, the boundary symplectic matrix $\eta^{\mathrm{bot}} = \eta^{\mathrm{top}\dagger}$ is governed by
$$F_N(x, y) := AD - B = -1 + x + y + x^2 + xy + y^2 \pmod N,$$
satisfying Freshman's Dream $F_3(x,y)^3 \equiv F_3(x^3, y^3) \pmod 3$. For the $(Z)$ top boundary ($S_X^{\mathrm{top}}$ kept), the explicit $X$-type transport operator
$$T_{e_Z, z} = \sum_{k=0}^{L_z - 1} z^k (-A)^{L_z - 1 - k} X_1$$
commutes with all bulk and top stabilizers and produces bottom syndrome $x^{-1}y^{-1}(-A)^{L_z} S_Z^{\mathrm{bot}}$ (verified exactly for $L_z = 2, 3, 4, 5$ on $(5^2\times 2, 7^2\times 3, 9^2\times 4, 11^2\times 5)$ with $6, 3, 9, 18$ nonzero bottom-syndrome terms — at $L_z=3$, Freshman's Dream collapses $(-A)^3$ to just 3 terms!).

**Bulk $T^3$ GSD ($\log_N \mathrm{GSD}(T^3_{L,L,L})$):**

| $L$ | $\mathbb{Z}_2$ Haah (cross-check) | $\mathbb{Z}_3$ Haah | $\mathbb{Z}_4$ Haah |
|---|---|---|---|
| 2 | 6 | 6 | 6 |
| 3 | 2 | 0 | 2 |
| 4 | 14 | 6 | 12 |
| 5 | 2 | 0 | — |
| 6 | 6 | 18 | — |

**Fractal symmetry count ($\log_N |\ker_{R_{L,L}}(\bar{F}_N)|$):**

| $L$ | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $\mathbb{Z}_2$ | 3 | 3 | 7 | 1 | 7 | — | 15 | 3 | 3 | — | 15 | — | — | — |
| $\mathbb{Z}_3$ | 3 | 0 | 3 | 0 | 9 | 0 | 5 | 0 | 3 | 0 | 9 | 6 | 3 | 0 |
| $\mathbb{Z}_4$ | 3 | 2 | 6 | 1 | 6 | — | 12 | — | — | — | — | — | — | — |

- **$\mathbb{Z}_4$ mixed-order fractal symmetry groups** (via `sympy` SNF of $[M^\top \mid 4I]$): $L=2$: $\mathbb{Z}_4^3$; $L=3$: $\mathbb{Z}_2^2 \times \mathbb{Z}_4$; $L=4$: $\mathbb{Z}_2^2 \times \mathbb{Z}_4^5$.
- **Exact torus match for $\mathbb{Z}_3$ Haah `(Z)`:** $\log_3|\ker(\epsilon^{\mathrm{bot}})| = \log_3|\mathrm{Sym}|$ holds identically at $(L, L_z) = (3,2), (3,3) \mapsto 0$; $(4,2), (4,3) \mapsto 3$; $(5,2), (5,3) \mapsto 0$; $(6,2), (6,3) \mapsto 9$. Also $\log_3\dim\mathcal{H}_{\mathrm{low}} = L^2$ for all tested $(L, L_z)$ in $\mathbb{Z}_3$ Haah `(Z)` and `(X)`, whereas $\mathbb{Z}_2$ Haah `(Z)` exhibits $40 > 36$ at $6\times 6\times 2$ and $\mathbb{Z}_4$ Haah `(Z)` exhibits $4^{10} > 4^9$ at $3\times 3\times 2$.
- **Explicit $\mathbb{Z}_3$ Haah duality operator $D_{\mathrm{Haah}}^{(3)}$:** Verified against exact projectors and intertwining on $2\times 2$ ($\text{sym\_dim}=3$, $\|D^\dagger D - E\|_\infty = 2.33\times 10^{-15}$, intertwine $7.76\times 10^{-17}$), $2\times 3$ and $3\times 2$ ($\text{sym\_dim}=1$, $\|D^\dagger D - E\|_\infty \le 5.11\times 10^{-15}$, intertwine $2.53\times 10^{-17}$), and $3\times 3$ ($\text{sym\_dim}=0$, $F_3$ is a **unit** in $R_{3,3}$, giving an **invertible unitary** duality; sampled orthogonality err $1.11\times 10^{-16}$).

*(Note: For $\mathbb{Z}_3$ Haah's code, the slab thicknesses $L_z = 2, 3, 4, 5$ verified $T_{e_Z, z}$ and `ker(eps_bot)` matches `sym_dim` at $L=3..6$; a full derivation of the $\mathbb{Z}_3$ analogue of the ideal $I_{L_z} = (F_3, A_{L_z})$ and verification of $\mathbb{Z}_4$ Haah's no-string property via mod-2/non-prime analysis remain clean follow-ups.)*

---

## 6. Example 4: Chamon's Non-CSS Stabilizer Fracton Model

Take the single-copy FCC Chamon model on even $L_x, L_y, L_z$: one qubit per odd-parity vertex $(x+y+z \equiv 1 \pmod 2)$, and one non-CSS stabilizer $S_v = X_{v+\hat{x}} X_{v-\hat{x}} Y_{v+\hat{y}} Y_{v-\hat{y}} Z_{v+\hat{z}} Z_{v-\hat{z}}$ per even-parity vertex. Bulk $T^3$ GSD matches $4\gcd(L_x/2, L_y/2, L_z/2)$ on all 7 tested sizes: $(2,2,2)\to 4$, $(4,2,2)\to 4$, $(4,4,2)\to 4$, $(4,4,4)\to 8$, $(6,4,4)\to 4$, $(4,4,6)\to 4$, $(6,6,4)\to 4$.

On a slab $z \in [0, L_z - 1]$ (even $L_z \ge 4$), bulk stabilizers sit at even vertices $z \in [1, L_z - 2]$, bottom boundary gauge operators are $S_v^{\mathrm{bot}} = X_{x\pm 1} Y_{y\pm 1} Z_{z=1}$ (even $z=0$) and $Z_w^{\mathrm{bot}} = Z_{x,y,0}$ (odd $z=0$). There are **two mutually anticommuting translation-invariant gapped top boundaries**:
- **`(trunc_z)`:** truncated 5-qubit $S_v^{\mathrm{top}} = X_{x\pm 1} Y_{y\pm 1} Z_{L_z-2}$ at even $z = L_z - 1$.
- **`(z_pin)`:** truncated 1-qubit $Z_{x,y,L_z-1}$ at odd $z = L_z - 1$. (By contrast, $X$-pin and $Y$-pin at $z = L_z - 1$ fail to commute with bulk $S_v$ at $z = L_z - 2$.)

Key verified properties (`verify_stabilizer_fth.py` and `verify_chamon_haah_details.py`):
- **Boundary Hilbert space and symmetry count:** On all 9 tested sizes $(4,4,4)$, $(4,4,6)$, $(6,4,4)$, $(6,4,6)$, $(6,6,4)$, $(8,4,4)$, $(8,6,4)$, $(8,8,4)$, $(8,8,6)$, **both** `(trunc_z)` and `(z_pin)` give
  $$\log_2 \dim \mathcal{H}_{\mathrm{low}} = \frac{L_x L_y}{2}, \qquad \log_2 |\ker \epsilon^{\mathrm{bot}}| = 2\gcd(L_x/2, L_y/2),$$
  completely independent of $L_z$.
- **Exact dual swap between `(trunc_z)` and `(z_pin)`:** On $6\times 4\times 6$ ($\mathrm{rk}\,S = 60$, 12 $S_v^{\mathrm{bot}}$ and 12 $Z_w^{\mathrm{bot}}$):
  - Under `(trunc_z)`: $\operatorname{rk}(S + S^{\mathrm{bot}}) - \operatorname{rk}(S) = 12/12$, $\operatorname{rk}(S + Z^{\mathrm{bot}}) - \operatorname{rk}(S) = 10/12$ (2 diagonal subsystem relations!); a single-$S^{\mathrm{bot}}$ operator exists while a single-$Z^{\mathrm{bot}}$ operator does not.
  - Under `(z_pin)`: **exactly swapped** — $S^{\mathrm{bot}}$ has $10/12$ (2 relations), $Z^{\mathrm{bot}}$ has $12/12$, and a single-$Z^{\mathrm{bot}}$ operator exists while a single-$S^{\mathrm{bot}}$ operator does not.
- **Exact infinite-plane Chebyshev-triangle transport operators (with $L_z \bmod 4$ commutation toggle!):**
  In the $x=0$ plane, a pure-$X$ operator $f(y,z)$ commutes with all bulk $S_v$ iff $f(y-1,z) + f(y+1,z) + f(y,z-1) + f(y,z+1) \equiv 0 \pmod 2$. Solving downwards from $f_0(y) = 1$ yields the $\mathbb{F}_2$ Chebyshev polynomials of the 2nd kind $U_k((y+y^{-1})/2) = \sum_{j=0}^k y^{2j-k}$:
  - Under `(trunc_z)`: $T_{yz} = \prod_{k=0}^{L_z-1} \prod_{y \in \mathrm{supp}(U_k)} X_{0, y, L_z-1-k}$ (weight $L_z(L_z+1)/2$, bottom syndromes $U_{L_z}(y)$ on $S^{\mathrm{bot}}$ and $U_{L_z-1}(y)$ on $Z^{\mathrm{bot}}$), and its $x\leftrightarrow y$ pure-$Y$ partner $T_{xz}$ at $y=0$. They intersect along $\{(0,0,1), (0,0,3), \dots, (0,0,L_z-1)\}$ ($L_z/2$ sites, $X$ vs $Y$), so
    $$[T_{yz}, T_{xz}] \;\text{ gives phase }\; (-1)^{L_z/2}.$$
  - Under `(z_pin)`: $T'_{yz} = \prod_{k=0}^{L_z-2} \prod_{y \in \mathrm{supp}(U_k)} X_{1, y, L_z-2-k}$ (weight $L_z(L_z-1)/2$, bottom syndromes $U_{L_z-1}(y)$ on $S^{\mathrm{bot}}$ and $U_{L_z-2}(y)$ on $Z^{\mathrm{bot}}$) and pure-$Y$ $T'_{xz}$, giving phase $(-1)^{L_z/2 - 1}$ — **opposite** $L_z \bmod 4$ parity!
  - Verified with zero bulk/top violations on zero-wraparound lattices for $L_z = 4, 6, 8, 10$ (weights `10, 21, 36, 55` and `6, 15, 28, 45`; overlaps `2, 3, 4, 5` and `1, 2, 3, 4`).
- **Bottom-boundary Gram splitting (Theorem 1'):** In the tilted lattice basis $u=(1,1), v=(1,-1)$, $\eta_{11} = 0$ (all $S_v^{\mathrm{bot}}$ commute mutually!), $\eta_{12} = (1+u)(1+v)$, $\eta_{22} = 0$, verifying $\Gamma = A - A^\dagger$ over $\mathbb{F}_2$. *(Watch-out documented: on $L_y=4$ wraparound, a spurious weight-4 diamond operator creates a single $S^{\mathrm{bot}}$ syndrome, failing on $L_y \ge 6$ where the true transport operators are the Chebyshev triangles above!)*

---

## 7. Example 5: Non-Abelian Fracton FTH — $\mathbb{Z}_2^{\mathrm{swap}}$-Gauged Bilayer X-Cube

Following Bulmash & Barkeshli ([arXiv:1905.05771](https://arxiv.org/abs/1905.05771)), start with two copies of the $\mathbb{Z}_2$ X-cube model ($\mathrm{XC}^{(1)} \boxtimes \mathrm{XC}^{(2)}$) and gauge the global $\mathbb{Z}_2^{\mathrm{swap}}$ symmetry exchanging layers $1 \leftrightarrow 2$.

### 7.1 Verification of Genuine Non-Abelian Fracton Order

- **Non-Abelian immobile fracton:** The single-layer fracton orbit $F = [f_1, f_2]$ transforms as the 2-dimensional irreducible representation of $D_4 = (\mathbb{Z}_2^{(1)} \times \mathbb{Z}_2^{(2)}) \rtimes \mathbb{Z}_2^{\mathrm{swap}}$ (quantum dimension $d_F = 2$). Its character identity (verified across all 8 elements of $D_4$ in `verify_nonabelian_fth.py`) gives the non-Abelian fusion rule
  $$F \otimes F = 1^+ \oplus 1^- \oplus (f_1 f_2)^+ \oplus (f_1 f_2)^-,$$
  where $1^- = e_{\mathrm{swap}}$ is the mobile $\mathbb{Z}_2^{\mathrm{swap}}$ gauge charge. Because $f_1$ and $f_2$ are individually immobile in their X-cube layers and $\mathbb{Z}_2^{\mathrm{swap}}$ acts onsite without translating positions, $F$ is immobile.
- **Exact $T^3$ GSD (summed over all 8 flat $\mathbb{Z}_2^{\mathrm{swap}}$ flux sectors $f \in \mathbb{Z}_2^3$):**
  For each flux sector $f$, bilayer X-cube with $\mathrm{SWAP}$-twisted boundary conditions is a CSS code invariant under $U_{\mathrm{swap}}$. In the logical $Z$-basis, $\operatorname{Tr}_{\mathcal{H}_f}(U_{\mathrm{swap}}) = |\ker((I + U_{\mathrm{swap}})|_{H_X})| = 2^{k_f - \operatorname{rk}_2([A,\, (I+U_{\mathrm{swap}})\ker B]) + \operatorname{rk}_2(A)}$, giving $\dim \mathcal{H}_f^+ = (\dim \mathcal{H}_f + \operatorname{Tr}_{\mathcal{H}_f}(U_{\mathrm{swap}}))/2$:

| $T^3$ Size | $k_{000}$ ($\dim\mathcal{H}_{000}^+$) | $k_{100}$ ($\dim\mathcal{H}_{100}^+$) | $k_{110}$ ($\dim\mathcal{H}_{110}^+$) | $k_{111}$ ($\dim\mathcal{H}_{111}^+$) | Total $\mathrm{GSD}(T^3)$ | Power of 2? |
|---|---|---|---|---|---|---|
| $2\times 2\times 2$ | 18 (131,328) | 13 (4,352) | 10 (768) | 10 (768) | **147,456** ($=9\cdot 2^{14}$) | **No** |
| $2\times 3\times 2$ | 22 (2,098,176) | 15 (17,408) | 12 (3,072) | 12 (3,072) | **2,211,840** | **No** |
| $3\times 2\times 2$ | 22 (2,098,176) | 17 (66,560) | 12 (3,072) | 12 (3,072) | **2,211,840** | **No** |
| $2\times 2\times 3$ | 22 (2,098,176) | 15 (17,408) | 12 (3,072) | 12 (3,072) | **2,211,840** | **No** |
| $3\times 3\times 2$ | 26 (33,558,528) | 19 (266,240) | 14 (12,288) | 14 (12,288) | **34,209,792** | **No** |
| $3\times 3\times 3$ | 30 (536,887,296) | 21 (1,064,960) | 16 (49,152) | 16 (49,152) | **540,278,784** | **No** |

Notice exact cubic symmetry restored across $(2,3,2), (3,2,2), (2,2,3)$ (even though the individual $k_{100}$ sectors differ: $15$ vs $17$!), and non-power-of-2 GSD at every size.

### 7.2 FTH Sandwich: `Dir + (ee, ee)` $\longleftrightarrow$ `Neu + (ee, ee)` $\longleftrightarrow$ `Neu + (mm, mm)`

Combine the X-cube top boundaries `(ee, ee)` / `(mm, mm)` with the $\mathbb{Z}_2^{\mathrm{swap}}$ top boundary `Dir` (condensing $e_{\mathrm{swap}}$) / `Neu` (condensing $m_{\mathrm{swap}}$ flux loops):

- **`Dir + (ee, ee)`:** Identified 2D bottom boundary model is the bilayer $\mathbb{Z}_2$ TFPIM, $\tilde{H}_{\mathrm{Dir}(ee)} = H_{\mathrm{TFPIM}}^{(1)} + H_{\mathrm{TFPIM}}^{(2)}$, with **non-Abelian** subsystem symmetry group
  $$G_{L_x, L_y} = \big(\mathbb{Z}_2^{\mathrm{sub},(1)} \times \mathbb{Z}_2^{\mathrm{sub},(2)}\big) \rtimes \mathbb{Z}_2^{\mathrm{swap}}, \qquad |G_{L_x, L_y}| = 2^{2L_x + 2L_y - 1},$$
  satisfying $S_r^{(1)} U_{\mathrm{swap}} = U_{\mathrm{swap}} S_r^{(2)}$ ($S_r^{(1)} \neq S_r^{(2)}$), containing $D_4$ subgroups for every line generator $r$.
- **`Neu + (ee, ee)` (untwisted $\mathbb{Z}_2^{\mathrm{swap}}$ sector):** Global $\mathbb{Z}_2^{\mathrm{swap}}$ is gauged, projecting onto the symmetric subspace $\mathcal{H}_{\mathrm{Neu}} = V_{\mathrm{Neu}}^\top \mathcal{H}_{\mathrm{Dir}}$ ($\dim = D(D+1)/2$, where $D = 2^{L_x L_y}$). The orbit-sum operators $\mathcal{D}_r := V_{\mathrm{Neu}}^\top (S_r^{(1)} + S_r^{(2)}) V_{\mathrm{Neu}}$ commute with $\tilde{H}_{\mathrm{Neu}(ee)}$ and obey the **non-invertible fusion rule of $\mathrm{Rep}(G_{L_x, L_y})$**:
  $$\mathcal{D}_r^2 = 2(1 + \eta_r), \qquad \eta_r := V_{\mathrm{Neu}}^\top S_r^{(1)} S_r^{(2)} V_{\mathrm{Neu}}, \qquad \dim \ker \mathcal{D}_r = \frac{D^2}{4}$$
  (matching the $\mathbf{2} \otimes \mathbf{2}$ fusion structure of the non-Abelian bulk fracton $F$ and lineon $L_z = [l_{z,1}, l_{z,2}]$).
- **`Dir + (ee, ee)` $\to$ `Neu + (mm, mm)` duality:** The composite top-boundary-switch operator $D := \sqrt{2}\, V_{\mathrm{Neu}}^\top (D_\square^{(2)} \otimes D_\square^{(2)})$ intertwines $D \tilde{H}_{\mathrm{Dir}(ee)} = \tilde{H}_{\mathrm{Neu}(mm)} D$, absorbs all generators of $G_{L_x, L_y}$, and satisfies the **exact non-Abelian Reynolds projector identity**:
  $$D^\dagger D = |G_{L_x, L_y}|\, \Pi_{G_{L_x, L_y}\text{-inv}}, \qquad \Pi_{G\text{-inv}} = \frac{1}{|G_{L_x, L_y}|} \sum_{g \in G_{L_x, L_y}} U(g).$$

Verified numerically (`verify_nonabelian_fth.py`, $g = 0.7$):

| Grid | Mode | $\dim_{\mathrm{Dir}}$ / $\dim_{\mathrm{Neu}}$ | $\|G_{L_x,L_y}\|$ | $\mathcal{D}_r$ comm err | $\mathcal{D}_r^2 = 2(1+\eta_r)$ err | $\ker \mathcal{D}_r / \dim_{\mathrm{Neu}}$ | Intertwine err | $\|D^\dagger D - \|G\|\Pi_G\|_\infty$ | $\operatorname{Tr}\Pi_G$ (Burnside) |
|---|---|---|---|---|---|---|---|---|---|
| $2\times 2$ | exact dense | 256 / 136 | 128 | $1.78\times 10^{-15}$ | $8.88\times 10^{-16}$ | 64 / 136 | $4.44\times 10^{-16}$ | $2.80\times 10^{-18}$ | 3 |
| $2\times 3$ | exact Kron sampled | 4096 / 2080 | 512 | $3.55\times 10^{-15}$ | $8.88\times 10^{-16}$ | 1024 / 2080 | $1.95\times 10^{-14}$ | $1.71\times 10^{-13}$ | 10 |
| $3\times 2$ | exact Kron sampled | 4096 / 2080 | 512 | $3.55\times 10^{-15}$ | $8.88\times 10^{-16}$ | 1024 / 2080 | $2.49\times 10^{-14}$ | $1.67\times 10^{-13}$ | 10 |

*(Exact proof of $\dim\ker\mathcal{D}_r = D^2/4$: on the symmetric basis $\{|s,s\rangle\} \cup \{|\{s_1,s_2\}\rangle\}$, $\eta_r$ fixes precisely the $D/2$ pairs $\{s, s\oplus u_r\}$ (since $u_r \neq 0$), so $\operatorname{Tr}(\eta_r) = D/2$, hence $\#(\eta_r=-1) = (\dim_{\mathrm{Neu}} - D/2)/2 = D^2/4$ and $\#(\eta_r=+1) = D^2/4 + D/2$, matching $64/136$ ($D=16$) and $1024/2080$ ($D=64$) identically.)*

---

## 8. Closest Prior Results, Weakest Step, and Reproduction Commands

- **Closest prior results (all directly opened and inspected):**
  - Hu, Zhang, & Ye, *"Fracton Topological Holography"*, [arXiv:2606.03582](https://arxiv.org/abs/2606.03582) (v2, 23 Nov 2026) — constructs FTH for qubit X-cube and qubit Haah's cubic code only; explicitly leaves $\mathbb{Z}_N$ qudit, general stabilizer, and non-Abelian FTH open (Sec. V, p. 16).
  - Pace, Schäfer-Nameki, & Zhang, *"The SymTFT and Quantum Phases of Matter"*, [arXiv:2611.21715](https://arxiv.org/abs/2611.21715) (16 Nov 2026, *Annual Review of Condensed Matter Physics*) — poses the open question verbatim (Sec. 4, p. 22).
  - Bulmash & Barkeshli, *"Gauging fractons: immobile non-Abelian quasiparticles, fractals, and position-dependent degeneracies"*, *Phys. Rev. B* **100**, 155146 (2019), [arXiv:1905.05771](https://arxiv.org/abs/1905.05771) (`abs.html` opened) — introduces the $\mathbb{Z}_2^{\mathrm{swap}}$-gauged bilayer X-cube bulk model used in Example 5; no FTH sandwich duality was studied there.
  - Aitchison, Bulmash, Dua, Doherty, & Williamson, *"No Strings Attached: Boundaries and Defects in the Cubic Code"*, *Phys. Rev. B* **109**, 205125 (2024), [arXiv:2308.00138](https://arxiv.org/abs/2308.00138) (`abs.html` opened) — analyzes open boundaries and defects in qubit Haah's code.
  - Liang, Yang, Iosue, & Chen, *"Operator algebra and algorithmic construction of boundaries and defects in (2+1)D topological Pauli stabilizer codes"*, [arXiv:2410.11942](https://arxiv.org/abs/2410.11942) (`abs.html` opened) — algorithmic $\mathbb{Z}_d$ stabilizer boundary construction in $(2+1)$D.
  - Kim, *"3D local qupit quantum code without string logical operator"*, [arXiv:1202.0052](https://arxiv.org/abs/1202.0052) (2012) — constructs 1-qupit-per-site cubic codes (one stabilizer generator per cube) with a no-string proof for prime $d \ge 5$ satisfying its Theorem 1 constraints (and numerical evidence up to width $w=20$ for $d=3$ where the third constraint fails); distinct from the 2-qutrit-per-site $\mathbb{Z}_3$ Haah cubic code analyzed in Section 5, whose all-$v$ no-string property is proved here via the smooth projective conic.
  - *What is new here:* Lemma 1–2 and Theorems 1 & 1' (general $\mathbb{Z}_p$ CSS faithful local embedding via $\operatorname{gldim}=2$ and $K_0=\mathbb{Z}$, plus general $\mathbb{Z}_N$/non-CSS $\Gamma = A - A^\dagger$ Gauss-law embedding), and the 5 verified fracton FTH examples ($\mathbb{Z}_3$ X-cube, $\mathbb{Z}_4$ X-cube $(e^2 m^2)$ mixed-order boundary, $\mathbb{Z}_3$/$\mathbb{Z}_4$ Haah codes with all-$v$ smooth-conic no-string proof for $\mathbb{Z}_3$, non-CSS Chamon's model with Chebyshev-triangle transport and $L_z \bmod 4$ toggling commutation, and $\mathbb{Z}_2^{\mathrm{swap}}$-gauged bilayer X-cube non-Abelian FTH duality).

- **Weakest steps / caveats:**
  1. In Example 5, the 2D Neumann sandwich verification projects onto the **untwisted** $\mathbb{Z}_2^{\mathrm{swap}}$ flux sector ($V_{\mathrm{Neu}}$, flat trivial holonomy) rather than simulating the full 3D gauged lattice Hamiltonian (72+ qubits at $2^3$) with all 4 flat-flux sectors on $T^2$ explicitly included.
  2. In Theorem 1'(3), for non-CSS codes over even $N$, the sign/phase lift of the Gauss-law generators $\Psi_0(K)$ (ensuring $-I$ is not generated) is specified abstractly from the slab phases rather than reduced to a closed-form algebraic criterion.
  3. In Theorem 1(4), proving that a *nontrivial* fracton bulk with a locally complete gapped top boundary can *never* have $\operatorname{coker} M_X = \operatorname{coker} M_Z = 0$ simultaneously (guaranteed nontrivial symmetry even without invoking a transport operator outside $G^{\mathrm{bot}}$) is noted as a remark rather than proved in full generality.
  4. For $\mathbb{Z}_4$ Haah's code, we verified bulk exactness and fluctuating $T^3$ GSD / mixed-order fractal symmetries, but did not prove the all-$v$ no-string property over $\mathbb{Z}_4$.

- **Exact reproduction commands** (run from repo root; single-threaded, completes in <15 s total):
  ```bash
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-014931/verify_stabilizer_fth.py
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-014931/verify_chamon_haah_details.py
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-014931/verify_nonabelian_fth.py
  ```
  Outputs are written to `submission/PC-014931/stabilizer_fth_data.json`, `submission/PC-014931/chamon_haah_details.json`, and `submission/PC-014931/nonabelian_fth_data.json`.
