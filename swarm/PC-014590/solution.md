# Global Geometric Formulation of Compact $U(1)$ Scalar-Charge Rank-Two Tensor Gauge Fields

## Summary and Main Result

We construct the global geometric object underlying compact $U(1)$ scalar-charge rank-two symmetric tensor gauge fields $(A_\tau, A_{ij})$ in $d \ge 2$ spatial dimensions, answering requirements **(a)**, **(b)**, and **(c)** of problem PC-014590.

Whereas an ordinary $U(1)$ gauge field is a connection on a principal $U(1)$-bundle—classified by degree-$2$ Deligne–Beilinson hypercohomology $\mathbb{H}^2(M, [2\pi\mathbb{Z} \hookrightarrow \mathcal{C}^\infty_\mathbb{R} \xrightarrow{d} \Omega^1])$—a compact scalar-charge rank-two tensor gauge field is a **class in generalized Hessian–Codazzi Deligne–Beilinson hypercohomology**
$$
\widehat{H}^2_{\mathrm{dip},\mathcal{L}}(\Sigma)
:= \mathbb{H}^2\!\Big(\Sigma,\;\big[\,\underbrace{\mathcal{L}}_{\deg 0} \hookrightarrow \underbrace{\mathcal{C}^\infty_\mathbb{R}}_{\deg 1} \xrightarrow{\;\nabla^2\;} \underbrace{\mathcal{S}^2 T^*\Sigma}_{\deg 2}\,\big]\Big)
$$
(at fixed time on an allowed spatial manifold $\Sigma$), and on a product or mapping-torus spacetime $M$ with spatial fiber $\Sigma$,
$$
\widehat{H}^2_{\mathrm{dip},\mathcal{L}}(M)
:= \mathbb{H}^2\!\Big(M,\;\big[\,\underbrace{\mathrm{pr}_2^{-1}\mathcal{L}}_{\deg 0} \hookrightarrow \underbrace{\mathcal{C}^\infty_M}_{\deg 1} \xrightarrow{\;(\partial_\tau,\,\nabla^2)\;} \underbrace{\Omega^1_\tau \oplus \mathcal{S}^2 T^*\Sigma}_{\deg 2}\,\big]\Big),
$$
where $\mathcal{A}\mathrm{ff}_\mathbb{R} := \ker(\nabla^2 : \mathcal{C}^\infty_\mathbb{R} \to \mathcal{S}^2 T^*\Sigma)$ is the locally constant sheaf of locally affine functions (on flat $\Sigma$), and $\mathcal{L} \subset \mathcal{A}\mathrm{ff}_\mathbb{R}$ is a $\pi_1(\Sigma)$-invariant **period subsheaf** encoding the compactification data.

The central structural results are:

1. **Requirement (a) — Allowed spatial manifolds and geometric structure (Theorem 1):**
   - Assuming a metric-compatible connection ($\nabla_k h_{ij} = 0$), for any nontrivial **traceful** scalar-charge magnetic energy $\mathcal{L}_{\mathrm{mag}} = -\sqrt{h}(\frac{h_1}{4} F_{ijk}F^{ijk} + \frac{h_2}{2} F_{ij}{}^j F^{ik}{}_k)$ with $h_1 \neq 0$ and $h_1 + (d-1)h_2 \neq 0$ (including the standard energy $h_1 = 1, h_2 = 0$), gauge invariance of the action (even up to total derivatives) holds **if and only if** the connection is torsion-free and **flat** ($T^l{}_{ij} = 0$, $R_{ijkl} = 0$) for all $d \ge 2$ (including $d \ge 4$, where the Weyl tensor must also vanish).
   - For the **traceless** magnetic ratio $h_1 = -(d-1)h_2$ ($h_1 \neq 0$), which requires $d \ge 3$ (since $\mathcal{L}_{\mathrm{mag}} \equiv 0$ identically for $d = 2$), gauge invariance holds **if and only if** the metric-compatible connection is torsion-free and $\Sigma$ has **constant sectional curvature** $R_{ijkl} = K(h_{ik}h_{jl} - h_{il}h_{jk})$, $K = \mathrm{const}$. In the fully traceless theory ($\delta A_{ij} = \nabla_i \nabla_j \alpha - \frac{1}{d}h_{ij}\Delta\alpha$), the kernel sheaf $\mathcal{A}\mathrm{ff}^{\mathrm{tf}}_\mathbb{R}$ has rank $d + 2$ and equals the restriction of ambient affine functions on $\mathbb{R}^{d+1}$ (for $S^d(r)$, $K = 1/r^2$) or $\mathbb{R}^{1,d}$ (for $\mathbb{H}^d(r)$, $K = -1/r^2$), fitting into an elliptic, self-dual complex in $d = 3$.
   - For the degenerate case $h_1 = 0, h_2 \neq 0$ with the Levi-Civita connection ($\nabla h = 0$, $T = 0$), gauge invariance holds **if and only if** $\Sigma$ is Ricci-flat ($R_{ij} = 0$, allowing the 10-component Weyl tensor in $d = 4$; if torsion is allowed, totally antisymmetric torsion $T_{(ij)k} = 0$, $T_{ik}{}^k = 0$ leaves the $\nabla^2\alpha$ variation of $F_{ij}{}^j$ identically zero, as on $S^3 = SU(2)$ with the flat Cartan–Schouten connection). The $d = 2$ Chern–Simons-like theory requires constant Gaussian curvature $R = \mathrm{const}$, and the pure electric theory ($h_1 = h_2 = 0$) requires no curvature restriction. Alternative constructions adding auxiliary fields or using Aristotelian dipole Chern–Simons actions are outside the pure rank-two setup and are separated explicitly in Section 2.
   - To define finite-volume compactification data with quantized fluxes and finite $\mathrm{GSD}$ on flat $\Sigma$, a flat Riemannian metric $(\Sigma, h)$ alone is insufficient (continuous rescaling connects distinct $(L_x, L_y)$ and $\int_{T^2} B_i\,d^2x$ has mass dimension $+1$). The required extra geometric structure is a **$\Lambda$-integral affine structure**: a parallel full-rank lattice $\Lambda \subset T\Sigma$ (dual $\Lambda^* \subset T^*\Sigma$) with atlas transitions in $\mathrm{GL}(d, \mathbb{Z}) \ltimes \Lambda$ (metric-compatible: $(O(d) \cap \mathrm{GL}(d, \mathbb{Z})) \ltimes \Lambda$; or $\mathrm{GL}(d, \mathbb{Z}) \ltimes \mathbb{R}^d$ for the $\tilde A$-theory where only slopes are quantized).

2. **Requirement (b) — Transition functions, overlap cocycles, and large gauge transformations (Section 3):**
   On a good open cover $\{U_\alpha\}$, a configuration is specified by local potentials $A^{(\alpha)}_{ij} \in \Gamma(U_\alpha, \mathcal{S}^2 T^*\Sigma)$, transition functions $\gamma_{\alpha\beta} \in C^\infty(U_{\alpha\beta}, \mathbb{R})$, and triple-overlap locally affine cocycles $n_{\alpha\beta\gamma} \in \mathcal{L}(U_{\alpha\beta\gamma}) \subset \mathcal{A}\mathrm{ff}_\mathbb{R}(U_{\alpha\beta\gamma})$ obeying the double-, triple-, and quadruple-overlap conditions
   $$
   A^{(\beta)}_{ij} - A^{(\alpha)}_{ij} = \nabla_i\nabla_j \gamma_{\alpha\beta},\qquad
   \gamma_{\beta\gamma} - \gamma_{\alpha\gamma} + \gamma_{\alpha\beta} = n_{\alpha\beta\gamma} \in \mathcal{L}(U_{\alpha\beta\gamma}),\qquad
   (\check\delta n)_{\alpha\beta\gamma\delta} = 0,
   $$
   together with chart-transition covariance $(m^{(0)}, m) \mapsto (m^{(0)} + \langle m, b_{\beta\alpha}\rangle, M_{\beta\alpha}^T m)$ when $\mathcal{L} = 2\pi\mathcal{A}\mathrm{ff}_{\Lambda^*}$ and $x^{(\beta)} = M_{\beta\alpha} x^{(\alpha)} + b_{\beta\alpha} \in \mathrm{GL}(d,\mathbb{Z}) \ltimes \Lambda$. All large gauge transformations (shifts by $\lambda_\alpha$ with $\check\delta \lambda \in \check C^1(\mathcal{L})$ and shifts $\gamma_{\alpha\beta} \mapsto \gamma_{\alpha\beta} + k_{\alpha\beta}$, $k \in \check C^1(\mathcal{L})$) are built in canonically.

3. **Requirement (c) — Gauge equivalence, classifying exact sequences, and invariants (Theorem 2):**
   Two configurations are gauge equivalent iff they differ by a Čech–Deligne coboundary $D(\lambda, k) = (\nabla^2 \lambda, \check\delta\lambda + k, \check\delta k)$ (and agree after passing to a common refinement of the good cover). Inequivalence classes fit into the three exact sequences generalizing Cheeger–Simons differential cohomology (with $\mathcal{K}_\mathcal{L} := \mathcal{A}\mathrm{ff}_\mathbb{R}/\mathcal{L}$):
   $$
   \begin{aligned}
   &0 \to H^1(\Sigma, \mathcal{K}_\mathcal{L}) \to \widehat{H}^2_{\mathrm{dip},\mathcal{L}}(\Sigma) \xrightarrow{\;B\;} \mathcal{Z}^2_{\mathrm{alg,cl},\mathcal{L}}(T^*\Sigma)(\Sigma) \to 0,\\
   &0 \to \frac{\Gamma(\Sigma, \mathcal{S}^2 T^*\Sigma)}{\mathcal{S}^2_{\mathrm{flat},\mathcal{L}}(\Sigma)} \to \widehat{H}^2_{\mathrm{dip},\mathcal{L}}(\Sigma) \xrightarrow{\;c^{\mathrm{dip}}\;} H^2(\Sigma, \mathcal{L}) \to 0,\\
   &0 \to \frac{H^1(\Sigma, \mathcal{A}\mathrm{ff}_\mathbb{R})}{\mathrm{im}\,H^1(\Sigma, \mathcal{L})} \to H^1(\Sigma, \mathcal{K}_\mathcal{L}) \xrightarrow{\;\beta\;} \ker\!\big(H^2(\Sigma,\mathcal{L}) \to H^2(\Sigma,\mathcal{A}\mathrm{ff}_\mathbb{R})\big) \to 0.
   \end{aligned}
   $$
   In particular, topological sectors are labeled by $c^{\mathrm{dip}} \in H^2(\Sigma, \mathcal{L})$, magnetic curvature is $B_{ijk} = \nabla_i A_{jk} - \nabla_j A_{ik} \in \mathcal{Z}^2_{\mathrm{alg,cl},\mathcal{L}}(T^*\Sigma)(\Sigma)$, and flat configurations form $\mathcal{M}_{\mathrm{flat}}(\Sigma) = H^1(\Sigma, \mathcal{K}_\mathcal{L})$.

4. **Discrete–continuum equivalence and reproduction of known compactifications (Theorems 3–4, Section 5):**
   - Choosing $\mathcal{L} = 0$, $2\pi\mathbb{Z}_\Sigma$, $\underline{\mathbb{R}}_\Sigma + 2\pi\Lambda^*_\Sigma$, and $2\pi\mathcal{A}\mathrm{ff}_{\Lambda^*}$ reproduces, respectively, the noncompact $\hat A$-theory, continuum dipole $A$-theory, continuum dipole $\tilde A$-theory, and lattice compactification of Gorantla–Lam–Seiberg–Shao (`arXiv:2201.10589`, `arXiv:2209.10030`) with exact agreement in every global symmetry, flux group, defect quantization, and ground-state degeneracy.
   - Using an explicit mapping-cone quasi-isomorphism $\iota : \mathcal{C}^\bullet_{\mathrm{Villain}}(\Sigma_{\mathrm{lat}}) \xrightarrow{\sim} \mathcal{M}^\bullet(\Sigma_{\mathrm{lat}})$, we prove for **every** crystallographic flat manifold $\Sigma = \mathbb{R}^d/\Gamma$ with $\Gamma \subset B_d \ltimes \mathbb{Z}^d$ acting freely ($B_d$ the hyperoctahedral group of signed permutations) that the modified Villain integer cochain complex computes the sheaf cohomology $H^p(\Sigma, \mathcal{A}\mathrm{ff}_{\Lambda^*})$ in **every degree $p \ge 0$**.
   - On the rectangular $L_x \times L_y$ torus $T^2$:
     $$
     H^0 = \mathbb{Z},\qquad H^1 = \mathbb{Z}^3 \oplus \mathbb{Z}_{L_x} \oplus \mathbb{Z}_{L_y},\qquad H^2 = \mathbb{Z}^2 \oplus \mathbb{Z}_{\gcd(L_x,L_y)},
     $$
     $$
     H^0(T^2, \mathcal{K}_\Lambda) = U(1) \times \mathbb{Z}_{L_x} \times \mathbb{Z}_{L_y},\qquad H^1(T^2, \mathcal{K}_\Lambda) = U(1)^3 \times \mathbb{Z}_{\gcd(L_x, L_y)},
     $$
     giving **$\mathrm{GSD} = |\mathrm{Tors}\,H^2(T^2, \mathcal{A}\mathrm{ff}_{\Lambda^*})| = \gcd(L_x, L_y)$** (with the torsion class realized explicitly as $t = \sum_{x,y}(x n_y - y n_x) \bmod \gcd(L_x, L_y)$, and the non-commuting $\mathbb{Z}_{\gcd(L_x,L_y)}$ electric/magnetic dipole symmetries acting as shift and clock operators on $\mathrm{Tors}\,H^2$).
   - **New predictions beyond the rectangular 2-torus:**
     - Slanted 2-torus $\mathbb{Z}^2/\Gamma$ where $\Gamma \subset \mathbb{Z}^2$ has Smith normal form $\mathrm{diag}(d_1, d_2)$ ($d_1 \mid d_2$): $H^2 = \mathbb{Z}^2 \oplus \mathbb{Z}_{d_1}$, $\mathrm{GSD} = d_1$ (recovering $\mathrm{GSD} = 1$ and $\mathbb{Z}_{L_x}$ dipole flux for the `arXiv:2201.10589` slanted torus $(L_x,0),(1,-1)$).
     - $d$-torus $T^d$ with lengths $L_1, \dots, L_d$: $H^2(T^d, \mathcal{A}\mathrm{ff}_{\Lambda^*}) = \mathbb{Z}^{d(d^2-1)/3} \oplus \bigoplus_{1 \le i < j \le d} \mathbb{Z}_{\gcd(L_i, L_j)}$, giving $\mathrm{GSD} = \prod_{1\le i < j \le d} \gcd(L_i, L_j)$ (in $d = 3$: $\gcd(L_x,L_y)\gcd(L_y,L_z)\gcd(L_z,L_x)$), and $H^3(T^3, \mathcal{A}\mathrm{ff}_{\Lambda^*}) = \mathbb{Z}^3 \oplus \mathbb{Z}_{\gcd(L_x,L_y,L_z)}$.
     - **Glide-axis centering sensitivity on the Klein bottle $K(L_x, L_y)$:** for the site-centered glide reflection $(x+L_x, -y)$, $\mathrm{Tors}\,H^2$ is $\mathbb{Z}_2^2$ ($L_x, L_y$ even), $\mathbb{Z}_4$ ($L_x$ odd, $L_y$ even), or $\mathbb{Z}_2$ ($L_y$ odd), giving $\mathrm{GSD} = 4$ ($L_y$ even) or $2$ ($L_y$ odd); shifting the glide axis by half a lattice spacing to the bond-centered identification $(x+L_x, -y-1)$ changes $\mathrm{Tors}\,H^2$ to $\mathbb{Z}_2$ for **all** $(L_x, L_y)$ ($\mathrm{GSD} = 2$) and merges $\mathbb{Z}_{L_x} \oplus \mathbb{Z}_2$ into $\mathbb{Z}_{2L_x}$ in $H^1$ for even $L_x, L_y$.
     - 3D Bieberbach half-turn screw manifold $G_2$ ($L_x = 2h_x$ even) and constant-curvature spherical manifolds ($S^2, S^3, \mathbb{R}P^3, L(p,1)$).

---

## 1. Relation to Prior Literature and Scope

We checked the eight source references listed in `problems.json` (plus `arXiv:2501.05104` and `arXiv:2512.22114`):

- **Gorantla, Lam, Seiberg, Shao**, *Phys. Rev. B* **106**, 045112 (2022) [`arXiv:2201.10589`]: Poses the question of the geometric setup, allowed transition functions, nontrivial bundles, and holonomies in the Introduction, and analyzes 1+1d modified Villain dipole gauge theory and its continuum limits ($A$-, $\tilde A$-, and $\hat A$-theories; Sec. 3.2.4, Sec. 3.3, Table IV [`\label{tbl:dipA-lat-cont}`]).
- **Gorantla, Lam, Seiberg, Shao**, *Phys. Rev. B* **108**, 075106 (2023) [`arXiv:2209.10030`]: Constructs the 2+1d modified Villain scalar-charge gauge theory on an $L_x \times L_y$ square lattice torus (Sec. 3.2, App. A.2), finding $U(1)^3 \times \mathbb{Z}_{\gcd(L_x,L_y)}$ electric, $U(1)^2 \times \mathbb{Z}_{\gcd(L_x,L_y)}$ magnetic, and $U(1) \times \mathbb{Z}_{L_x} \times \mathbb{Z}_{L_y}$ time-like electric symmetries, with $\mathrm{GSD} = \gcd(L_x, L_y)$. Does not give a global sheaf/hypercohomology bundle formulation on general manifolds.
- **Slagle, Prem, Pretko**, *Ann. Phys.* **410**, 167910 (2019) [`arXiv:1807.00827`]: Shows that the traceless scalar-charge theory maintains local gauge invariance on Einstein manifolds in $d \le 3$ (constant curvature), whereas traceful scalar-charge theory breaks down on curved spaces. Does not treat compact transition functions or global sectors.
- **Bidussi, Hartong, Have, Musaeus, Prohazka**, *SciPost Phys.* **12**, 205 (2022) [`arXiv:2111.03668`]: Couples scalar-charge gauge theories to curved torsion-free Aristotelian spacetimes (Sec. 7, Table 1), identifying flat space for traceful magnetic energy ($h_1 + (d-1)h_2 \neq 0$), constant sectional curvature for traceless magnetic energy ($h_1 = -(d-1)h_2$, $d \ge 3$) and $d=2$ CS-like theory, and noting the Lagrange-multiplier extension for non-Einstein 3-manifolds. Does not treat compact transition functions, triple overlaps, or topological invariants.
- **Jain, Jensen**, *SciPost Phys.* **12**, 142 (2022) [`arXiv:2111.03973`]: Develops Aristotelian background couplings and dipole/multipole algebras for curved-space fracton matter and scalar-charge theories. No compact bundle/cocycle classification.
- **Hartong, Palumbo, Pekar, Pérez, Prohazka** [`arXiv:2409.04525`]: Constructs 2+1d dipole Chern–Simons theory on general Aristotelian backgrounds via a second-order formulation. Does not treat compact rank-two bundle equivalence classes.
- **Afxonidis, Caddeo, Hoyos, Musso**, *Phys. Rev. D* (`arXiv:2503.08621`): Couples dipole-symmetric matter and symmetric tensor gauge fields covariantly to curved backgrounds using ordinary one-form gauge fields (Discussion, Sec. 5). Does not classify compact rank-two patch data.
- **Furukawa**, *JHEP* **07** (2026) 055 [`arXiv:2604.07293`]: Defines patch/overlap cocycle data for the 2+1d compact XY-plaquette scalar field $\phi$ on $T^3$ (Sec. 2.1, piecewise-constant integer jumps $m^x(x) + m^y(y)$). Specific to the subsystem-symmetric scalar $\phi$-theory, not the rank-two scalar-charge gauge field.
- **Gromov, Radzihovsky**, *Rev. Mod. Phys.* **96**, 011001 (2024) [`arXiv:2211.05130`]: Abstract/bibliographic record consulted; reviews fracton matter and fracton-elasticity duality without resolving the global compact bundle problem.
- **Manzoni** [`arXiv:2501.05104`]: Uses sheaf-theoretic generalized de Rham complexes for noncompact mixed-symmetry tensor asymptotic charges (no compact transition functions, no $\mathcal{L}$-period subsheaf, no $\gcd(L_x,L_y)$).
- **Borsten, Kim**, *SIGMA* (2026) [`arXiv:2512.22114`]: Studies discrete approximations to ordinary $U(1)$ principal bundles (1-form Maxwell, not rank-two dipole).
- **Additional related works (abstracts consulted; none solves PC-014590):** **Rudelius, Seiberg, Shao**, *Phys. Rev. B* **103**, 195113 (2021) [`arXiv:2012.11592`] (twisted boundary conditions for subsystem/X-cube fracton models on slanted 3-tori); **Peña-Benítez** [`arXiv:2107.13884`] (curved-space geometry for fracton gauge fields); **Hu, Lin, Shi** [`arXiv:2311.16077`] and **Huang** [`arXiv:2508.01238`] (finite-element 3D conformal Hessian/BGG complexes; no compact $U(1)$ bundles).

**Scope boundary:** This solution treats the **pure** compact $U(1)$ scalar-charge rank-two gauge theory (no dynamical charged matter and no dynamical monopole operators; in particular, in the pure gauge theory the torsion class $t \in \mathrm{Tors}\,H^2$ is strictly conserved). We work in smooth category on $\Sigma$ for the Deligne–Beilinson formulation (and do not analyze discontinuous field configurations of the type that occur in the subsystem-symmetric $\phi$-theory), and we restrict spacetime to torsion-free Aristotelian product manifolds $M = S^1_\tau \times \Sigma$ (or $\mathbb{R}_t \times \Sigma$, or mapping tori $M_f$ with $f \in \mathrm{Aut}(\Sigma, h, \mathcal{L})$) with time-independent spatial metric $\partial_t h_{ij} = 0$.

---

## 2. Requirement (a): Allowed Spatial Manifolds and Geometric Structure

### 2.1 Necessary and sufficient curvature conditions

Let $\Sigma$ be a smooth, connected $d$-dimensional manifold ($d \ge 2$) endowed with a Riemannian metric $h_{ij}$ and a **metric-compatible** affine connection $\nabla$ ($\nabla_k h_{ij} = 0$, excluding non-metricity) with torsion $T^l{}_{ij} = \Gamma^l_{ij} - \Gamma^l_{ji}$ and curvature $[\nabla_i, \nabla_j] V_k = -R^l{}_{kij} V_l - T^l{}_{ij}\nabla_l V_k$. Because $\nabla_j\nabla_k\alpha - \nabla_k\nabla_j\alpha = -T^l{}_{jk}\nabla_l\alpha$, the symmetrized second derivative is $\nabla_{(j}\nabla_{k)}\alpha = \nabla_j\nabla_k\alpha + \frac{1}{2}T^l{}_{jk}\nabla_l\alpha$. For a symmetric tensor potential $A_{ij} = A_{ji}$ shifting as $\delta_\alpha A_{ij} = \nabla_{(i}\nabla_{j)}\alpha$, the first-derivative magnetic field strength $F_{ijk} := \nabla_i A_{jk} - \nabla_j A_{ik}$ transforms as
$$
\delta_\alpha F_{ijk} = -R^l{}_{kij}\nabla_l \alpha - T^l{}_{ij}\nabla_l\nabla_k\alpha + \frac{1}{2}\nabla_i\!\left(T^l{}_{jk}\nabla_l\alpha\right) - \frac{1}{2}\nabla_j\!\left(T^l{}_{ik}\nabla_l\alpha\right).
$$
Its second-derivative part is $(\delta_\alpha F_{ijk})|_{\nabla^2\alpha} = -T^l{}_{ij}\nabla_l\nabla_k\alpha + \frac{1}{2}T^l{}_{jk}\nabla_i\nabla_l\alpha - \frac{1}{2}T^l{}_{ik}\nabla_j\nabla_l\alpha$ (which vanishes identically for $T = 0$, leaving $\delta_\alpha F_{ijk} = R_{ijkl}\nabla^l\alpha$ via $R_{lkij} = R_{ijlk} = -R_{ijkl}$). In the trace,
$$
h^{jk}(\delta_\alpha F_{ijk})|_{\nabla^2\alpha} = +\frac{3}{2}T^{(lk)}{}_i\,\nabla_l\nabla_k\alpha + \frac{1}{2}T^{lk}{}_k\,\nabla_i\nabla_l\alpha,
$$
so totally antisymmetric torsion ($T_{ijk} = T_{[ijk]}$) cancels identically in the $\nabla^2\alpha$ variation of $F_{ij}{}^j$ (e.g., on $S^3 = SU(2)$ with the flat metric-compatible Cartan–Schouten connection $R = 0$, $T_{ijk} \propto \epsilon_{ijk}$). For all nontrivial actions with $h_1 \neq 0$, pointwise vanishing of the $\nabla^2\alpha$ variation forces $T^l{}_{ij} = 0$ (verified algebraically in $d = 2, 3$: pointwise nullspace $\dim = 0$ for $(1,0)$, $(1,\tfrac{1}{3})$, and $d=3$ traceless, versus $\dim = 1$ for $d=3$ degenerate $(0,1)$ corresponding to $T_{ijk} \propto \epsilon_{ijk}$; after IBP, the top-derivative $\partial^3 A$ term in $d = 3$ still annihilates totally antisymmetric $T_{ijk} = f(x)\epsilon_{ijk}$ because $\epsilon_{lij}\partial_l\partial_i = 0$ and $\epsilon_{ljk}A_{jk} = 0$, while lower-order commutator terms eliminate it—as independently verified by `ver-spin` on Cartan–Schouten $S^3$, where full PBW-reduced IBP leaves nonzero terms for $(1,0)$, $(0,1)$, and $(2,-1)$). In Theorem 1 below we therefore take $\nabla$ to be the Levi-Civita connection ($\nabla h = 0$, $T^l{}_{ij} = 0$).

Consider the most general quadratic, parity-even magnetic energy built from first derivatives $F_{ijk}$:
$$
\mathcal{L}_{\mathrm{mag}} = -\sqrt{h}\left(\frac{h_1}{4} F_{ijk}F^{ijk} + \frac{h_2}{2} F_{ij}{}^j F^{ik}{}_k\right).
$$
(In $d = 2$, $F_{ijk} = \epsilon_{ij} B_k$ with $B_k = \frac{1}{2}\epsilon^{ij} F_{ijk}$, and $\frac{h_1}{4}F_{ijk}F^{ijk} + \frac{h_2}{2}F_{ij}{}^j F^{ik}{}_k = \frac{h_1 + h_2}{2} h^{kl} B_k B_l$.)

**Theorem 1 (Curvature classification for all $d \ge 2$).** *Let $(\Sigma, h)$ be a connected $d$-dimensional Riemannian manifold ($d \ge 2$) with Levi-Civita connection $\nabla$. The magnetic action $\int_\Sigma \mathcal{L}_{\mathrm{mag}}$ is invariant under all compactly supported gauge transformations $\delta_\alpha A_{ij} = \nabla_i\nabla_j\alpha$ (even up to total derivatives) if and only if:*
1. *(Traceful case: $h_1 \neq 0$ and $h_1 + (d-1)h_2 \neq 0$.) $(\Sigma, h)$ is **flat**: $R_{ijkl} = 0$.*
2. *(Traceless magnetic case: $h_1 = -(d-1)h_2 \neq 0$.) For $d \ge 3$, $(\Sigma, h)$ has **constant sectional curvature**: $R_{ijkl} = K(h_{ik}h_{jl} - h_{il}h_{jk})$ with constant $K \in \mathbb{R}$. For $d = 2$, $\mathcal{L}_{\mathrm{mag}} \equiv 0$ identically.*
3. *(Degenerate case: $h_1 = 0, h_2 \neq 0$.) $(\Sigma, h)$ is **Ricci-flat**: $R_{ij} = 0$ (which implies flat in $d = 2, 3$, but allows the 10-component Weyl tensor in $d = 4$; this action has flat-space magnetic zero modes).*

*Proof.* Under $\delta_\alpha F_{lmn} = R_{lmna}\nabla^a\alpha$ (with $\mathrm{Ric}_{la} := R^k{}_{lka} = -R_{lkka}$ in an orthonormal frame),
$$
\delta_\alpha \mathcal{L}_{\mathrm{mag}} = -\sqrt{h}\, T_{[lm]na} F^{lmn} \nabla^a\alpha,
\qquad
T_{[lm]na} := \frac{h_1}{2} R_{lmna} - \frac{h_2}{2}\big(\delta_{mn}\mathrm{Ric}_{la} - \delta_{ln}\mathrm{Ric}_{ma}\big).
$$
*Sufficiency:* If $R_{lmna} = 0$, then $T_{[lm]na} = 0$ identically. If $R_{lmna} = K(\delta_{ln}\delta_{ma} - \delta_{la}\delta_{mn})$, then $\mathrm{Ric}_{la} = K(d-1)\delta_{la}$, so $T_{[lm]na} = \frac{K}{2}\big(h_1 + (d-1)h_2\big)(\delta_{ln}\delta_{ma} - \delta_{la}\delta_{mn})$, which vanishes identically when $h_1 + (d-1)h_2 = 0$. If $h_1 = 0$ and $\mathrm{Ric}_{la} = 0$, then $T_{[lm]na} = 0$ identically. (In all three cases even the density $\mathcal{L}_{\mathrm{mag}}$ is strictly invariant.)

*Necessity (even modulo total derivatives):* Integrating by parts gives $\int_\Sigma \delta_\alpha \mathcal{L}_{\mathrm{mag}} = \int_\Sigma \sqrt{h}\,\alpha\,\nabla^a(T_{[lm]na} F^{lmn}) = 0$ for all $\alpha \in C^\infty_c(\Sigma)$, hence $\nabla^a(T_{[lm]na} F^{lmn}) = 0$ identically for all smooth symmetric $A_{mn}$. At any point $x \in \Sigma$, choose $A$ with $A(x) = 0$, $\nabla A(x) = 0$, and arbitrary second-derivative tensor $S_{al,mn} := \nabla_a\nabla_l A_{mn}(x)$ (symmetric in $a \leftrightarrow l$ and in $m \leftrightarrow n$, since $T = 0$ and lower-order curvature commutators vanish when $A(x) = \nabla A(x) = 0$). Then $T_{[lm]na} \nabla^a F^{lmn} = 2 T_{[lm]na} S_{al,mn} = 0$, so the symmetrization of $T_{[lm]na}$ in $(a, l)$ and $(m, n)$ vanishes:
$$
T_{[lm]na} + T_{[am]nl} + T_{[ln]ma} + T_{[an]ml} = 0.
$$
Setting $a = l$ and $m = n$ (no sum, with $l \neq m$ in an arbitrary orthonormal frame $\{e_i\}$ at $x$) yields $4 T_{[lm]ml} = 0$, i.e.,
$$
\frac{h_1}{2} R_{lmml} - \frac{h_2}{2} \mathrm{Ric}_{ll} = 0 \qquad (\forall\, l \neq m).
$$
Summing over all $m \neq l$ (using $\sum_{m \neq l} R_{lmml} = -\mathrm{Ric}_{ll}$) yields
$$
-\frac{h_1 + (d-1)h_2}{2}\,\mathrm{Ric}_{ll} = 0 \qquad \forall\, \text{unit } e_l \in T_x\Sigma.
$$
- If $h_1 + (d-1)h_2 \neq 0$, then $\mathrm{Ric}_{ll} = 0$ for all unit $e_l$, hence $\mathrm{Ric} = 0$ by polarization. (This proves (3) when $h_1 = 0$.) If $h_1 \neq 0$, then $R_{lmml} = 0$ for all orthonormal pairs $e_l \perp e_m$, so all sectional curvatures vanish and therefore $R_{ijkl} = 0$ identically (proving (1)).
- If $h_1 + (d-1)h_2 = 0$ and $h_1 \neq 0$, then the sectional curvature $K(e_l, e_m) = -R_{lmml} = \frac{1}{d-1}\mathrm{Ric}_{ll}$ depends only on $e_l$, not on $e_m \perp e_l$. For $d \ge 3$, any two orthonormal 2-planes in $T_x\Sigma$ are connected by a sequence of 2-planes sharing a line (e.g. $K(e_1,e_2) = K(e_1,e_3) = K(e_3,e_1) = K(e_3,e_2)$), so $K(e_l, e_m) = K(x)$ is isotropic at every $x \in \Sigma$; hence $R_{ijkl} = K(x)(h_{ik}h_{jl} - h_{il}h_{jk})$. By Schur's lemma (twice-contracted Bianchi $\nabla^i G_{ij} = -\frac{d-2}{2d}\nabla_j R = 0$ for $d \ge 3$), $K$ is constant on connected $\Sigma$. For $d = 2$, $h_1 = -h_2$ gives $\frac{h_1 + h_2}{2} B_k B^k \equiv 0$. $\square$

*(Exact check: `verify_curved_and_complex.py` verifies Theorem 1 symbolically in $d = 2, 3, 4$, confirming $\dim\ker = 0$ for $(h_1, h_2) = (1, 0)$ and $(1, \tfrac{1}{3})$, $\dim\ker = 1$ spanned by constant curvature for $h_1 = -(d-1)h_2$, $\mathcal{L}_{\mathrm{mag}} \equiv 0$ for $d=2, h_1=-h_2$, and $\dim\ker = 10$ [Weyl tensor] for $d=4, h_1=0, h_2=1$.)*

### 2.2 Summary of action choices and allowed backgrounds

| Theory (pure, no added fields unless noted) | Magnetic term / extra term | Gauge shift of $A_{ij}$ | Allowed spatial $(\Sigma, h)$ |
|---|---|---|---|
| **Traceful scalar-charge** | $h_1 \neq 0$, $h_1 + (d-1)h_2 \neq 0$ (incl. $h_1=1, h_2=0$) | $\nabla_i\nabla_j\alpha$ | Flat ($T = 0, R_{ijkl} = 0$), $d \ge 2$ |
| **Fully traceless scalar-charge** | $h_1 = -(d-1)h_2 \neq 0$, $\tilde E_{ij}$ traceless | $\nabla_i\nabla_j\alpha - \frac{1}{d}h_{ij}\Delta\alpha$ | Constant sectional curvature $K$, $d \ge 3$ |
| **Hybrid (traceful $E$, traceless $B$)** | $h_1 = -(d-1)h_2 \neq 0$, traceful $E_{ij}$ | $\nabla_i\nabla_j\alpha$ | Constant sectional curvature $K$, $d \ge 3$ |
| **Degenerate trace-divergence** | $h_1 = 0, h_2 \neq 0$ | $\nabla_i\nabla_j\alpha$ | Ricci-flat ($R_{ij} = 0$), $d \ge 2$ |
| **$d=2$ CS-like theory** (`2111.03668`, Sec. 7.1.4) | $\frac{k}{4\pi}\epsilon^{ij}h^{kl}(A_{ik}\dot A_{jl} + A_0 \nabla_k F_{ijl})$ | $\nabla_i\nabla_j\alpha$ | Constant Gaussian curvature $R$, $d = 2$ |
| **Pure electric theory** | $h_1 = h_2 = 0$ (traceful or traceless) | $\nabla_i\nabla_j\alpha$ (or traceless) | Arbitrary Riemannian $(\Sigma, h)$, $d \ge 2$ |

*Alternative actions going beyond the pure rank-two setup (explicitly excluded from our main construction):*
- Adding a traceless symmetric Lagrange multiplier $\mathcal{X}_{mn}$ in $d=3$ (`arXiv:2111.03668`) enforces the Einstein condition dynamically.
- Reformulating dipole gauge theory via conventional one-form fields $(a_\mu, b_{\mu a})$ with background $V_\mu^a$ (`arXiv:2503.08621`) preserves gauge invariance on general curved backgrounds at the cost of extra fields and explicit breaking of global dipole symmetry on generic metrics.
- The 2+1d dipole Chern–Simons theory of `arXiv:2409.04525` couples a different (first-order/second-order dipole CS) action to general 2+1d Aristotelian geometries.

### 2.3 Why compactification requires a period subsheaf $\mathcal{L}$ (and $\Lambda$-integral affine structure)

On a flat Riemannian manifold $\Sigma \cong \mathbb{R}^d / \Gamma$ ($\Gamma \subset O(d) \ltimes \mathbb{R}^d$ discrete and torsion-free), the local gauge parameter $\alpha$ has mass dimension $0$, so $[A_{ij}] = M^2$ and $[B_{ijk}] = M^3$. Consequently, the integrated magnetic flux $\int_{T^2} B_i\,d^2x$ has mass dimension $+1$ and **cannot** be quantized in units of $2\pi$ without an inverse-length scale $1/a_i$. Likewise, on a smooth flat torus $T^2 = \mathbb{R}^2/(\ell_x\mathbb{Z}e_1 \oplus \ell_y\mathbb{Z}e_2)$, continuous deformations of $\ell_x/\ell_y$ interpolate between $(L_x, L_y) = (6, 6)$ and $(6, 5)$, so **no** smooth-Riemannian invariant of $T^2$ alone can produce $\gcd(L_x, L_y)$.

This is resolved intrinsically—without tying the theory to a single lattice regularization—by specifying a **$\pi_1(\Sigma)$-invariant period subsheaf $\mathcal{L} \subset \mathcal{A}\mathrm{ff}_\mathbb{R}$** of the locally constant sheaf $\mathcal{A}\mathrm{ff}_\mathbb{R} = \ker(\nabla^2)$. In local flat coordinates $x = (x^1, \dots, x^d)$, $\mathcal{A}\mathrm{ff}_\mathbb{R}$ fits into the short exact sequence of sheaves
$$
0 \longrightarrow \underline{\mathbb{R}}_\Sigma \longrightarrow \mathcal{A}\mathrm{ff}_\mathbb{R} \xrightarrow{\;\;d\;\;} \mathcal{L}\mathrm{in}(T^*\Sigma) \longrightarrow 0,
$$
where $\mathcal{L}\mathrm{in}(T^*\Sigma)$ is the local system of parallel covectors. The four canonical compactifications correspond to:

1. **$\mathcal{L} = 0$** (noncompact $\hat A$-theory of `2201.10589`): $\Sigma$ is any flat Riemannian manifold (atlas in $O(d) \ltimes \mathbb{R}^d$).
2. **$\mathcal{L} = 2\pi\mathbb{Z}_\Sigma$** (pure continuum dipole $A$-theory of `2201.10589`): $\Sigma$ is any flat Riemannian manifold (no lattice needed; $e^{i\alpha}$ exists, $e^{i a_i \partial_i\alpha}$ does not).
3. **$\mathcal{L} = \mathcal{L}_{\tilde A}$** (continuum dipole $\tilde A$-theory of `2201.10589`), sitting in $0 \to \underline{\mathbb{R}}_\Sigma \to \mathcal{L}_{\tilde A} \xrightarrow{d} 2\pi\Lambda^*_\Sigma \to 0$ (local sections $c_0 + 2\pi\langle m, x\rangle$ with $c_0 \in \mathbb{R}$ and $m \in \Lambda^*$): $\Sigma$ carries a flat metric and a parallel full-rank covector lattice $\Lambda^* \subset T^*\Sigma$ (transition maps in $\mathrm{GL}(d,\mathbb{Z}) \ltimes \mathbb{R}^d$, metric-compatible in $(O(d) \cap \mathrm{GL}(d,\mathbb{Z})) \ltimes \mathbb{R}^d$; only the linear part must preserve $\Lambda^*$).
4. **$\mathcal{L} = 2\pi\mathcal{A}\mathrm{ff}_{\Lambda^*}$** (lattice / integral-affine compactification, reproducing `2201.10589` and `2209.10030`): $\Sigma$ carries a flat metric and a **$\Lambda$-integral affine structure**, i.e., an atlas of flat charts with transition functions
   $$
   x^{(\beta)} = M_{\beta\alpha} x^{(\alpha)} + b_{\beta\alpha}, \qquad M_{\beta\alpha} \in \mathrm{GL}(d, \mathbb{Z}),\quad b_{\beta\alpha} \in \Lambda
   $$
   (metric-compatible: $M_{\beta\alpha} \in O(d) \cap \mathrm{GL}(d,\mathbb{Z})$; for a rectangular metric with arbitrary spacings $(a_1, \dots, a_d)$, $\Lambda = \bigoplus_i a_i \mathbb{Z} e_i$ and $\Lambda^* = \bigoplus_i a_i^{-1}\mathbb{Z} dx^i$, which is compatible with any anisotropy and with any Bravais lattice such as $A_2$). Check that $2\pi\mathcal{A}\mathrm{ff}_{\Lambda^*}$ is intrinsically well-defined under such transitions: if $f(x^{(\beta)}) = 2\pi(m^{(0)} + \langle m, x^{(\beta)}\rangle)$ with $m^{(0)} \in \mathbb{Z}$ and $m \in \Lambda^*$, then
   $$
   f(x^{(\beta)}(x^{(\alpha)})) = 2\pi\Big(\underbrace{m^{(0)} + \langle m, b_{\beta\alpha}\rangle}_{\in \mathbb{Z}} + \langle \underbrace{M_{\beta\alpha}^T m}_{\in \Lambda^*},\, x^{(\alpha)}\rangle\Big).
   $$
   *(Remark on chart origin / centering:)* Shifting all coordinates by a constant $v \in \mathbb{R}^d$ preserves $2\pi\mathcal{A}\mathrm{ff}_{\Lambda^*}$ on a torus $T^d$ (it is an automorphism of $T^d$), but on a non-orientable or screw manifold such as the Klein bottle $a(x,y) = (x+L_x, -y)$, shifting $y \mapsto y + v_y$ produces $a'(x,y) = (x+L_x, -y - 2v_y)$, which preserves $\Lambda = \mathbb{Z}^2$ for both $v_y = 0$ (site-centered) and $v_y = \frac{1}{2}$ (bond-centered)—giving **distinct** integral-affine structures and distinct cohomology groups (Section 5.3)!

**Spacetime extension:** Take a torsion-free Aristotelian spacetime $M = S^1_\tau \times \Sigma$ (or $\mathbb{R}_t \times \Sigma$, or a mapping torus $M_f = ([0,\ell_\tau]\times\Sigma)/((0,x)\sim(\ell_\tau, f(x)))$ with $f \in \mathrm{Aut}(\Sigma, h, \mathcal{L})$), with clock form $d\tau$, zero shift, and $\partial_\tau h_{ij} = 0$. Pull back $\mathcal{L}$ along the spatial projection $\mathrm{pr}_2 : M \to \Sigma$.

---

## 3. Requirement (b): Local Resolution, Transition Functions, Overlap Cocycles, and Large Gauge Transformations

### 3.1 The Hessian–Codazzi resolution on flat manifolds

For $p \ge 1$, define the sheaf of algebraically Bianchi-closed cotangent-valued $p$-forms on flat $\Sigma$:
$$
\mathcal{Z}^p_{\mathrm{alg}}(T^*\Sigma) := \ker\!\big(\wedge : \Omega^p(\Sigma, T^*\Sigma) \to \Omega^{p+1}(\Sigma)\big),
$$
where $(\wedge B)_{j_1\dots j_{p+1}} = \sum_{r=1}^{p+1} (-1)^{p+1-r} B_{j_1\dots\widehat{j_r}\dots j_{p+1},\, j_r}$. Note:
- For $p = 1$, $\mathcal{Z}^1_{\mathrm{alg}}(T^*\Sigma) = \mathcal{S}^2 T^*\Sigma$ (symmetric 2-tensors, rank $\frac{d(d+1)}{2}$).
- For $p \ge 2$, $\wedge$ is surjective, so $\mathrm{rk}\,\mathcal{Z}^p_{\mathrm{alg}}(T^*\Sigma) = d\binom{d}{p} - \binom{d}{p+1}$. For $p = 2$: rank $2$ in $d=2$ (the vector $B_x, B_y$ since $\Omega^3 = 0$), rank $8$ in $d=3$ (the traceless tensor $\tilde B^{ij} = \frac{1}{2}\epsilon^{iab} B_{ab}{}^j$), and rank $\frac{d(d^2-1)}{3}$ in general $d$.

Define $d^\nabla : \Omega^p(T^*\Sigma) \to \Omega^{p+1}(T^*\Sigma)$ by applying the flat Levi-Civita exterior derivative to the form indices while holding the covector index parallel: in flat coordinates, $(d^\nabla B)_{i_0\dots i_p,\, k} = \sum_{s=0}^p (-1)^s \partial_{i_s} B_{i_0\dots\widehat{i_s}\dots i_p,\, k}$. Then $\wedge \circ d^\nabla = d \circ \wedge$ (checked explicitly below), so $d^\nabla$ restricts to $\mathcal{Z}^p_{\mathrm{alg}}(T^*\Sigma) \to \mathcal{Z}^{p+1}_{\mathrm{alg}}(T^*\Sigma)$.

**Lemma 1 (Local Hessian–Codazzi Poincaré lemma).** *On any flat manifold $\Sigma$, the sequence of sheaves*
$$
0 \longrightarrow \mathcal{A}\mathrm{ff}_\mathbb{R} \hookrightarrow \mathcal{C}^\infty_\mathbb{R} \xrightarrow{\;\nabla^2\;} \mathcal{S}^2 T^*\Sigma \xrightarrow{\;d^\nabla\;} \mathcal{Z}^2_{\mathrm{alg}}(T^*\Sigma) \xrightarrow{\;d^\nabla\;} \cdots \xrightarrow{\;d^\nabla\;} \mathcal{Z}^d_{\mathrm{alg}}(T^*\Sigma) \longrightarrow 0
$$
*is exact.*

*Proof.* Work on a contractible (convex) flat coordinate chart $U \subset \mathbb{R}^d$.
- First check $\wedge \circ d^\nabla = d \circ \wedge$ on $B \in \Omega^p(U, T^*U)$:
  $$
  (\wedge d^\nabla B)_{j_0\dots j_{p+1}}
  = \sum_{r=0}^{p+1} (-1)^{p+1-r} \sum_{s \neq r} \mathrm{sgn}(s;\widehat r)\,\partial_{j_s} B_{j_0\dots\widehat{j_r}\dots\widehat{j_s}\dots j_{p+1},\, j_r}.
  $$
  For $s < r$, $(-1)^{p+1-r}\mathrm{sgn}(s;\widehat r) = (-1)^{p+1-r}(-1)^s = (-1)^s (-1)^{p-(r-1)}$; for $s > r$, $(-1)^{p+1-r}\mathrm{sgn}(s;\widehat r) = (-1)^{p+1-r}(-1)^{s-1} = (-1)^s (-1)^{p-r}$. In both cases this is $(-1)^s (-1)^{p-\mathrm{pos}_s(r)}$, so swapping the sums gives $\sum_{s=0}^{p+1} (-1)^s \partial_{j_s}(\wedge B)_{j_0\dots\widehat{j_s}\dots j_{p+1}} = (d(\wedge B))_{j_0\dots j_{p+1}}$.
- At $\mathcal{C}^\infty_\mathbb{R}$: $\partial_i\partial_j \alpha = 0$ on convex $U$ iff $\alpha(x) = c_0 + c_i x^i \in \mathcal{A}\mathrm{ff}_\mathbb{R}(U)$.
- At $\mathcal{S}^2 T^*\Sigma$: if $d^\nabla A = 0$, then for each $k$ the 1-form $A_{jk} dx^j$ is closed, so $A_{jk} = \partial_j u_k$. Symmetry $A_{jk} = A_{kj}$ gives $du = 0$, so $u_k = \partial_k \alpha$ and $A_{jk} = \partial_j\partial_k \alpha$.
- At $\mathcal{Z}^p_{\mathrm{alg}}(T^*\Sigma)$ ($p \ge 2$): if $d^\nabla B = 0$, by the ordinary Poincaré lemma on each $k$-component there exists $C \in \Omega^{p-1}(U, T^*U)$ with $d^\nabla C = B$. Then $d(\wedge C) = \wedge(d^\nabla C) = \wedge B = 0$, so $\wedge C = d\eta$ for some $\eta \in \Omega^{p-1}(U)$. Define $E \in \Omega^{p-2}(U, T^*U)$ by $E_{i_1\dots i_{p-2},\, k} := \eta_{i_1\dots i_{p-2} k}$ (for $p=2$, $E = \eta \in \Omega^0(U, T^*U) = \Omega^1(U)$). Using 1-indexed $r, s \in \{1,\dots,p\}$ on $(j_1,\dots,j_p)$,
  $$
  (\wedge d^\nabla E)_{j_1\dots j_p} = \sum_{r=1}^p \sum_{s\neq r} (-1)^{p-r}\,\mathrm{sgn}(s;\widehat r)\,\partial_{j_s} \eta_{j_1\dots\widehat{j_r}\dots\widehat{j_s}\dots j_p,\, j_r}.
  $$
  Moving $j_r$ past the $(p - 1) - \mathrm{pos}_s(r)$ trailing indices into its natural slot in $(j_1,\dots,\widehat{j_s},\dots,j_p)$ produces $(-1)^{p-1-\mathrm{pos}_s(r)}$. For $s < r$ we have $\mathrm{sgn}(s;\widehat r) = (-1)^{s-1}$ and $\mathrm{pos}_s(r) = r - 1$, giving total sign $(-1)^{2p-2r+s-1} = (-1)^{s-1}$; for $s > r$ we have $\mathrm{sgn}(s;\widehat r) = (-1)^{s-2}$ and $\mathrm{pos}_s(r) = r$, giving total sign $(-1)^{2p-2r+s-3} = (-1)^{s-1}$. Summing over the $p - 1$ choices of $r \neq s$ yields $\wedge(d^\nabla E) = (p - 1)\,d\eta$ (also verified combinatorially for $p = 2, 3, 4, 5$). Setting $\tilde C := C - \frac{1}{p-1} d^\nabla E$ (valid over $\mathbb{R}$ since $p \ge 2$) gives $d^\nabla \tilde C = d^\nabla C = B$ and $\wedge \tilde C = \wedge C - d\eta = 0$, so $\tilde C \in \mathcal{Z}^{p-1}_{\mathrm{alg}}(T^*\Sigma)(U)$. $\square$

*(Exact check: the alternating sum of bundle ranks equals $\sum_{p=0}^d (-1)^p \mathrm{rk} = d(1-1)^d + (1-1)^d = 0 = (d+1)\chi(T^d)$ for all $d \ge 2$, matching $\sum_{p=0}^d (-1)^p \dim H^p(T^d, \mathcal{A}\mathrm{ff}_\mathbb{R}) = 0$; verified in `verify_curved_and_complex.py` for $d = 2, \dots, 6$.)*

**Spacetime complex:** Let $\mathcal{F}^0_M = \mathcal{C}^\infty_M$, $\mathcal{F}^1_M = \Omega^1_\tau \oplus \mathcal{S}^2 T^*\Sigma$, and $\mathcal{F}^p_M = (\Omega^1_\tau \otimes \mathcal{Z}^{p-1}_{\mathrm{alg}}(T^*\Sigma)) \oplus \mathcal{Z}^p_{\mathrm{alg}}(T^*\Sigma)$ for $p \ge 2$ (with $\mathcal{Z}^1_{\mathrm{alg}} = \mathcal{S}^2 T^*\Sigma$). With
$$
d_{\mathrm{sp}}(\alpha) = (\partial_\tau\alpha,\, \nabla^2\alpha),\qquad
d_{\mathrm{sp}}(A_\tau, A) = (\partial_\tau A - \nabla^2 A_\tau,\, d^\nabla A),\qquad
d_{\mathrm{sp}}(E^{(p-1)}, B^{(p)}) = (\partial_\tau B^{(p)} - d^\nabla E^{(p-1)},\, d^\nabla B^{(p)}),
$$
we have $d_{\mathrm{sp}}^2 = 0$ identically (encoding the Faraday/Bianchi identities $\partial_\tau B_{ijk} = \nabla_i E_{jk} - \nabla_j E_{ik}$ and $\nabla_{[l}B_{ij]k} = 0$). On any product $I_\tau \times U$ with $I_\tau$ an interval and $U \subset \Sigma$ convex, this is exact in degrees $p \ge 1$ (by Lemma 1 plus the 1D Poincaré lemma in $\tau$, with $\tau$-parameter dependence) and has $\ker d_{\mathrm{sp}} = \mathrm{pr}_2^{-1}\mathcal{A}\mathrm{ff}_\mathbb{R}$.

### 3.2 Definition of the global object via Čech–Deligne hypercohomology

Fix a good open cover $\mathcal{U} = \{U_\alpha\}$ of flat $\Sigma$ (all finite nonempty intersections $U_{\alpha_0\dots\alpha_p} := U_{\alpha_0} \cap \dots \cap U_{\alpha_p}$ are geodesically convex, hence contractible, inside flat charts compatible with $\mathcal{L}$). Define the degree-$2$ generalized Deligne–Beilinson complex of sheaves
$$
\mathcal{D}^\bullet_{\mathrm{dip},\mathcal{L}}(2) := \Big[\,\underbrace{\mathcal{L}}_{\deg 0} \hookrightarrow \underbrace{\mathcal{C}^\infty_\mathbb{R}}_{\deg 1} \xrightarrow{\;\nabla^2\;} \underbrace{\mathcal{S}^2 T^*\Sigma}_{\deg 2}\,\Big].
$$
On the Čech–Deligne total complex $\check C^k(\mathcal{U}, \mathcal{D}^\bullet_{\mathrm{dip},\mathcal{L}}(2)) = \bigoplus_{p+q=k} \check C^p(\mathcal{U}, \mathcal{D}^q)$, take the total differential $D$:
- On a 1-cochain $(\lambda, k) \in \check C^0(\mathcal{C}^\infty_\mathbb{R}) \oplus \check C^1(\mathcal{L})$:
  $$
  D(\lambda, k) := \big(\{\nabla^2\lambda_\alpha\},\; \{(\check\delta\lambda)_{\alpha\beta} + k_{\alpha\beta}\},\; \{(\check\delta k)_{\alpha\beta\gamma}\}\big).
  $$
- On a 2-cochain $(A, \gamma, n) \in \check C^0(\mathcal{S}^2 T^*\Sigma) \oplus \check C^1(\mathcal{C}^\infty_\mathbb{R}) \oplus \check C^2(\mathcal{L})$:
  $$
  D(A, \gamma, n) := \big(\{(\check\delta A)_{\alpha\beta} - \nabla^2\gamma_{\alpha\beta}\},\; \{(\check\delta\gamma)_{\alpha\beta\gamma} - n_{\alpha\beta\gamma}\},\; \{(\check\delta n)_{\alpha\beta\gamma\delta}\}\big),
  $$
where $(\check\delta s)_{\alpha_0\dots\alpha_{p+1}} = \sum_{r=0}^{p+1} (-1)^r s_{\alpha_0\dots\widehat{\alpha_r}\dots\alpha_{p+1}}|_{U_{\alpha_0\dots\alpha_{p+1}}}$.
Check $D^2 = 0$: $D(D(\lambda, k)) = (\check\delta\nabla^2\lambda - \nabla^2(\check\delta\lambda + k),\, \check\delta(\check\delta\lambda + k) - \check\delta k,\, \check\delta^2 k) = (0, 0, 0)$ because $\mathcal{L} \subset \ker(\nabla^2)$.

Thus a **spatial compact scalar-charge tensor gauge field** on $(\Sigma, \mathcal{L})$ consists of:
1. **Local potentials** $A^{(\alpha)}_{ij} \in \Gamma(U_\alpha, \mathcal{S}^2 T^*\Sigma)$ on each patch.
2. **Transition functions** $\gamma_{\alpha\beta} \in C^\infty(U_{\alpha\beta}, \mathbb{R})$ on each double overlap (equivalently $g_{\alpha\beta} := \gamma_{\alpha\beta} \bmod \mathcal{L} \in (\mathcal{C}^\infty_\mathbb{R}/\mathcal{L})(U_{\alpha\beta})$), satisfying
   $$
   A^{(\beta)}_{ij} - A^{(\alpha)}_{ij} = \nabla_i\nabla_j \gamma_{\alpha\beta} \qquad \text{on } U_{\alpha\beta}.
   $$
   Notice that $\gamma_{\alpha\beta}$ is fixed by $A^{(\beta)} - A^{(\alpha)}$ only up to adding a locally affine function in $\mathcal{A}\mathrm{ff}_\mathbb{R}(U_{\alpha\beta})$, and that $B^{(\alpha)}_{ijk} = \nabla_i A^{(\alpha)}_{jk} - \nabla_j A^{(\alpha)}_{ik}$ agrees on overlaps ($B^{(\beta)} = B^{(\alpha)}$) to form a global closed curvature $B \in \Gamma(\Sigma, \mathcal{Z}^2_{\mathrm{alg}}(T^*\Sigma))$.
3. **Triple-overlap locally affine cocycles** $n_{\alpha\beta\gamma} \in \mathcal{L}(U_{\alpha\beta\gamma}) \subset \mathcal{A}\mathrm{ff}_\mathbb{R}(U_{\alpha\beta\gamma})$:
   $$
   \gamma_{\beta\gamma} - \gamma_{\alpha\gamma} + \gamma_{\alpha\beta} = n_{\alpha\beta\gamma} \in \mathcal{L}(U_{\alpha\beta\gamma}) \qquad \text{on } U_{\alpha\beta\gamma}.
   $$
   Applying $\nabla^2$ gives $\nabla^2 n_{\alpha\beta\gamma} = 0$ identically (consistent with $\check\delta^2 A = 0$). Equivalently, $g_{\alpha\beta} = \gamma_{\alpha\beta} \bmod \mathcal{L}$ satisfies the strict cocycle condition $g_{\beta\gamma} - g_{\alpha\gamma} + g_{\alpha\beta} = 0$ in $\mathcal{C}^\infty_\mathbb{R}/\mathcal{L}$.
   - For $\mathcal{L} = 2\pi\mathbb{Z}_\Sigma$: $n_{\alpha\beta\gamma} \in 2\pi\mathbb{Z}$, so $e^{i\gamma_{\alpha\beta}}$ is an ordinary principal $U(1)$-bundle transition function obeying $e^{i\gamma_{\beta\gamma}} e^{-i\gamma_{\alpha\gamma}} e^{i\gamma_{\alpha\beta}} = 1$, and $A_{ij}$ is a symmetric rank-two connection on that line bundle! (Remarkably, a nontrivial $U(1)$ bundle with $c_1 \neq 0$ on $T^2$ admits the flat connection $A_{ij} = 0$ via smooth affine transition functions $e^{-2\pi i k y/\ell_y}$!)
   - For $\mathcal{L} = 2\pi\mathcal{A}\mathrm{ff}_{\Lambda^*}$: $n_{\alpha\beta\gamma}(x^{(\alpha)}) = 2\pi(m^{(0)}_{\alpha\beta\gamma} + \langle m_{\alpha\beta\gamma}, x^{(\alpha)}\rangle)$ with $m^{(0)}_{\alpha\beta\gamma} \in \mathbb{Z}$ and $m_{\alpha\beta\gamma} \in \Lambda^*$. This defines a principal $\Lambda^*$-bundle (in $H^2(\Sigma, \Lambda^*)$) coupled with a $\mathbb{Z}$-gerbe-like affine shift whose triple-overlap integer $m^{(0)}$ mixes with $m$ under lattice translations $b \in \Lambda$.
4. **Quadruple-overlap cocycle condition:**
   $$
   n_{\beta\gamma\delta} - n_{\alpha\gamma\delta} + n_{\alpha\beta\delta} - n_{\alpha\beta\gamma} = 0 \qquad \text{on } U_{\alpha\beta\gamma\delta}
   $$
   (evaluated in a single common chart on $U_{\alpha\beta\gamma\delta}$; for $\mathcal{L} = 2\pi\mathcal{A}\mathrm{ff}_{\Lambda^*}$ with $x^{(\beta)} = M_{\beta\alpha} x^{(\alpha)} + b_{\beta\alpha}$, the pullback of $n_{\beta\gamma\delta}$ is $2\pi(m^{(0)}_{\beta\gamma\delta} + \langle m_{\beta\gamma\delta}, b_{\beta\alpha}\rangle + \langle M_{\beta\alpha}^T m_{\beta\gamma\delta}, x^{(\alpha)}\rangle)$).

5. **Spacetime data on $M = S^1_\tau \times \Sigma$ (or mapping torus $M_f$):** Add local scalar potentials $A^{(\alpha)}_\tau \in \Omega^1_\tau(U_\alpha)$ obeying $A^{(\beta)}_\tau - A^{(\alpha)}_\tau = \partial_\tau \gamma_{\alpha\beta}\,d\tau$ on $U_{\alpha\beta}$, with $\gamma_{\alpha\beta} \in C^\infty(U_{\alpha\beta}, \mathbb{R})$ and $n_{\alpha\beta\gamma} \in (\mathrm{pr}_2^{-1}\mathcal{L})(U_{\alpha\beta\gamma})$ (hence $\partial_\tau n_{\alpha\beta\gamma} = 0$!). The gauge-invariant electric field $E^{(\alpha)}_{ij} = \partial_\tau A^{(\alpha)}_{ij} - \nabla_i\nabla_j A^{(\alpha)}_\tau$ glues globally across all patches.

6. **Large gauge transformations:** Gauge transformations are pairs $(\lambda_\alpha, k_{\alpha\beta}) \in \check C^0(\mathcal{C}^\infty_\mathbb{R}) \oplus \check C^1(\mathcal{L})$:
   $$
   A'^{(\alpha)}_{ij} = A^{(\alpha)}_{ij} + \nabla_i\nabla_j \lambda_\alpha,\qquad
   \gamma'_{\alpha\beta} = \gamma_{\alpha\beta} + \lambda_\beta - \lambda_\alpha + k_{\alpha\beta},\qquad
   n'_{\alpha\beta\gamma} = n_{\alpha\beta\gamma} + (\check\delta k)_{\alpha\beta\gamma}.
   $$
   (In spacetime, also $A'^{(\alpha)}_\tau = A^{(\alpha)}_\tau + \partial_\tau\lambda_\alpha$.) Three distinct classes of large gauge transformations emerge:
   - *Pure transition-relabeling:* $\lambda_\alpha = 0$, $k_{\alpha\beta} \in \mathcal{L}(U_{\alpha\beta})$ (changes the lift $\gamma_{\alpha\beta}$ and shifts $n$ by a coboundary $\check\delta k$).
   - *Winding / flat-connection large gauge transformations:* $\lambda_\alpha$ chosen on a fundamental domain so that $\check\delta\lambda \in \check C^1(\mathcal{L})$ and $\nabla^2\lambda_\alpha$ is globally defined and flat (classifying $\mathrm{im}(H^1(\Sigma, \mathcal{L}) \to H^1(\Sigma, \mathcal{A}\mathrm{ff}_\mathbb{R}))$); e.g., for $\mathcal{L} = 2\pi\mathcal{A}\mathrm{ff}_{\Lambda^*}$ on $T^2$, $\lambda = \frac{\pi x(x-L_x)}{L_x}$ shifts $A_{xx} \mapsto A_{xx} + \frac{2\pi}{L_x}$, $\lambda = \frac{\pi y(y-L_y)}{L_y}$ shifts $A_{yy} \mapsto A_{yy} + \frac{2\pi}{L_y}$, and $\lambda = \frac{2\pi xy}{\gcd(L_x,L_y)}$ shifts $A_{xy} \mapsto A_{xy} + \frac{2\pi}{\gcd(L_x,L_y)}$ (verified explicitly on a 9-patch cover in `verify_cohomology_and_gsd.py`).
   - *Global gauge automorphisms (0-cocycles):* $(\lambda, k)$ with $D(\lambda, k) = 0$, i.e. $\lambda \bmod \mathcal{L} \in H^0(\Sigma, \mathcal{K}_\mathcal{L})$ where $\mathcal{K}_\mathcal{L} := \mathcal{A}\mathrm{ff}_\mathbb{R}/\mathcal{L}$ (e.g. $U(1) \times \mathbb{Z}_{L_x} \times \mathbb{Z}_{L_y}$ on $T^2$ for $\mathcal{L} = 2\pi\mathcal{A}\mathrm{ff}_{\Lambda^*}$).

*(Refinement independence:)* If $\mathcal{V} = \{V_a\}$ refines $\mathcal{U} = \{U_\alpha\}$ via $\rho : a \mapsto \alpha(a)$, pulling back $(A, \gamma, n)$ defines a canonical map on equivalence classes independent of $\rho$ (two refinement maps yield cohomologous cocycles via the standard Čech prism homotopy), and because every good open cover has acyclic finite intersections for $\mathcal{C}^\infty_\mathbb{R}$, $\mathcal{S}^2 T^*\Sigma$, and the locally constant sheaf $\mathcal{L}$ (contractible open sets have trivial higher cohomology for any local system), the Čech hypercohomology agrees canonically with the sheaf hypercohomology $\widehat{H}^2_{\mathrm{dip},\mathcal{L}}(\Sigma) = \mathbb{H}^2(\Sigma, \mathcal{D}^\bullet_{\mathrm{dip},\mathcal{L}}(2))$.

### 3.3 The constant-curvature traceless case ($d \ge 3$)

On a constant-sectional-curvature manifold $(\Sigma, h)$ ($R_{ijkl} = K(h_{ik}h_{jl} - h_{il}h_{jk})$, $K \neq 0$, $d \ge 3$), the local gauge operator is the trace-free Hessian
$$
(D_0\alpha)_{ij} := \nabla_i\nabla_j\alpha - \frac{1}{d}h_{ij}\Delta\alpha \in \Gamma(U, \mathcal{S}^2_{\mathrm{tf}} T^*\Sigma).
$$
**Proposition 1 (Kernel of $D_0$ on constant-curvature spaces).** *On a connected open set $U \subset \Sigma$ with $R_{ijkl} = K(h_{ik}h_{jl} - h_{il}h_{jk})$, $K \neq 0$, $d \ge 2$, a smooth function $\alpha$ obeys $D_0\alpha = 0$ if and only if $\nabla_i\nabla_j\alpha + K h_{ij}\alpha = c_0 h_{ij}$ for some constant $c_0 \in \mathbb{R}$. Equivalently, $\tilde\alpha = \alpha - c_0/K$ obeys the Obata equation $\nabla_i\nabla_j\tilde\alpha + K h_{ij}\tilde\alpha = 0$. Therefore, $\mathcal{A}\mathrm{ff}^{\mathrm{tf}}_\mathbb{R} := \ker(D_0)$ is a locally constant sheaf of rank $d + 2$:*
- *For $K = +1/r^2 > 0$ ($\Sigma = S^d(r)/\Gamma$, $\Gamma \subset O(d+1)$): locally, $\alpha(X) = c_0 + \sum_{A=0}^d c_A X^A$, the restriction of $\mathrm{Aff}(\mathbb{R}^{d+1})$ to $S^d(r) \subset \mathbb{R}^{d+1}$.*
- *For $K = -1/r^2 < 0$ ($\Sigma = \mathbb{H}^d(r)/\Gamma$, $\Gamma \subset O^+(1,d)$): locally, $\alpha(X) = c_0 + \sum_{A=0}^d c_A X^A$, the restriction of $\mathrm{Aff}(\mathbb{R}^{1,d})$ to $\mathbb{H}^d(r) \subset \mathbb{R}^{1,d}$.*

*Proof.* Write $\nabla_i\nabla_j\alpha = \psi h_{ij}$ ($\psi = \frac{1}{d}\Delta\alpha$). Commuting derivatives yields
$$
(\nabla_k\psi)h_{ij} - (\nabla_i\psi)h_{jk} = [\nabla_k, \nabla_i]\nabla_j\alpha = -R^l{}_{jki}\nabla_l\alpha = -K(h_{ij}\nabla_k\alpha - h_{jk}\nabla_i\alpha).
$$
Contracting with $h^{ij}$ gives $(d-1)\nabla_k(\psi + K\alpha) = 0$. Since $d \ge 2$, $\psi = -K\alpha + c_0$ for a constant $c_0 \in \mathbb{R}$, hence $\nabla_i\nabla_j\alpha + K h_{ij}\alpha = c_0 h_{ij}$. On $S^d(r) \subset \mathbb{R}^{d+1}$ (resp. $\mathbb{H}^d(r) \subset \mathbb{R}^{1,d}$), the ambient coordinates $X^A$ satisfy $\nabla_i\nabla_j X^A = -K h_{ij} X^A$ (since the second fundamental form of $S^d(r)$ is $-\frac{1}{r} h_{ij}\hat n$ with $\hat n = X/r$, and similarly for $\mathbb{H}^d(r)$ with Lorentzian metric), so $\{1, X^0, \dots, X^d\}$ spans $d + 2$ linearly independent solutions. Uniqueness follows because the first-order system for $(\tilde\alpha, \nabla_i\tilde\alpha, \psi)$ has fixed value determined at one point, bounding $\dim\ker(D_0) \le d + 2$. $\square$

*(Limit $K = 1/r^2 \to 0$: expanding $X^0 = \sqrt{r^2 - |x|^2} = r - \frac{|x|^2}{2r} + O(r^{-3})$ recovers the flat-space pure-trace quadrupole mode $|x|^2$ alongside $1, x^i$!)*

In $d = 3$, the traceless scalar-charge differential complex is
$$
0 \longrightarrow \mathcal{A}\mathrm{ff}^{\mathrm{tf}}_\mathbb{R} \hookrightarrow \mathcal{C}^\infty_\mathbb{R} \xrightarrow{\;D_0\;} \mathcal{S}^2_{\mathrm{tf}} T^*\Sigma \xrightarrow{\;D_1\;} \mathcal{S}^2_{\mathrm{tf}} T^*\Sigma \xrightarrow{\;D_2\;} \mathcal{C}^\infty_\mathbb{R} \longrightarrow 0,
$$
where $(D_1 A)^{ij} = \frac{1}{2}(h^{jc}\epsilon^{iab}\nabla_a A_{bc} + h^{ic}\epsilon^{jab}\nabla_a A_{bc})$ (symmetric traceless magnetic tensor) and $D_2 B = \nabla_i\nabla_j B^{ij} = D_0^* B$ (2nd-order formal adjoint of $D_0$, NOT the 1st-order divergence $\nabla_j B^{ij}$!). This complex is elliptic (symbol ranks $1 \xrightarrow{1} 5 \xrightarrow{4} 5 \xrightarrow{1} 1$ at every $\xi \neq 0$) and self-dual: **$D_1^* = +D_1$** (formally self-adjoint, since integration by parts gives $-1$ and swapping $(i,b)$ in $\epsilon^{iab} = -\epsilon^{bai}$ gives $-1$, yielding $+1$) and $D_2 = D_0^*$. We verified $D_0(1) = D_0(X^A) = 0$, Obata's equation, $D_1 D_0 = 0$, $\mathrm{tr}(D_1 A) = 0$, $D_2 D_1 = 0$, and $\nabla_j(D_1 A)^{ij} \neq 0$ symbolically on both round $S^3(r)$ and hyperbolic $\mathbb{H}^3(r)$ in `verify_curved_and_complex.py`. *(Note: `ver-spin` also verified $\langle C, D_1 A\rangle = \langle D_1 C, A\rangle$ numerically on $S^3(r=2)$ with smooth bump-supported traceless $A, C$.)*

The global traceless bundle with connection is defined identically by $\widehat{H}^2_{\mathrm{tf},\mathcal{L}^{\mathrm{tf}}}(\Sigma) := \mathbb{H}^2(\Sigma, [\mathcal{L}^{\mathrm{tf}} \hookrightarrow \mathcal{C}^\infty_\mathbb{R} \xrightarrow{D_0} \mathcal{S}^2_{\mathrm{tf}} T^*\Sigma])$ with $\mathcal{L}^{\mathrm{tf}} \subset \mathcal{A}\mathrm{ff}^{\mathrm{tf}}_\mathbb{R}$ (naturally $\mathcal{L}^{\mathrm{tf}} = 2\pi\mathbb{Z}_\Sigma$).
- In the **Stückelberg / Lagrange-multiplier formulation** of `arXiv:1807.00827` ($A_{ij}$ symmetric traceful with $\delta A_{ij} = \nabla_i\nabla_j\alpha + h_{ij}\mu$, $\delta A_0 = \partial_t\alpha$, $\delta\theta = \partial_t\mu$), gauging away $\mathrm{tr}(A)$ fixes $\mu = -\frac{1}{d}\Delta\alpha$, reducing the transition data to $(\gamma_{\alpha\beta}, \sigma_{\alpha\beta})$ with $\sigma_{\beta\gamma} - \sigma_{\alpha\gamma} + \sigma_{\alpha\beta} = -\frac{1}{d}\Delta n_{\alpha\beta\gamma} = K n_{\alpha\beta\gamma} - c_{0,\alpha\beta\gamma}$ (for real-valued $\mu$; if $\mu$ were separately made compact, an extra $U(1)$ bundle $c_1(\theta) \in H^2(\Sigma,\mathbb{Z})$ would accompany it).
- In the **hybrid theory** (traceful $E_{ij}$, traceless $B$, no $\mu$-shift, `arXiv:2111.03668`, Sec. 7.1.5), $\nabla_i\nabla_j\alpha = 0$ on $K \neq 0$ gives $\psi = 0 \implies -K\alpha + c_0 = 0 \implies \alpha = c_0/K$, so $\ker(\nabla^2) = \underline{\mathbb{R}}$ (constants only; no dipole modes survive for $K \neq 0$!).

---

## 4. Requirement (c): Gauge Equivalence, Exact Sequences, and Complete Invariants

Two Čech–Deligne 2-cocycles $(A, \gamma, n)$ and $(A', \gamma', n')$ on $(\Sigma, \mathcal{L})$ are **gauge equivalent** iff (after passing to a common refinement of their good open covers) there exist $\lambda_\alpha \in C^\infty(U_\alpha, \mathbb{R})$ and $k_{\alpha\beta} \in \mathcal{L}(U_{\alpha\beta})$ such that $(A', \gamma', n') - (A, \gamma, n) = D(\lambda, k)$. The set of equivalence classes forms an abelian group $\widehat{H}^2_{\mathrm{dip},\mathcal{L}}(\Sigma)$ (under pointwise addition of potentials, transition functions, and cocycles).

Set $\mathcal{K}_\mathcal{L} := \mathcal{A}\mathrm{ff}_\mathbb{R}/\mathcal{L}$, and define the flux-quantized closed curvatures and $\mathcal{L}$-period flat potentials by
$$
\mathcal{Z}^2_{\mathrm{alg,cl},\mathcal{L}}(T^*\Sigma)(\Sigma) := \big\{B \in \Gamma(\Sigma, \mathcal{Z}^2_{\mathrm{alg}}(T^*\Sigma)) : d^\nabla B = 0,\; [B] \in \mathrm{im}\big(H^2(\Sigma,\mathcal{L}) \to H^2(\Sigma,\mathcal{A}\mathrm{ff}_\mathbb{R})\big)\big\},
$$
$$
\mathcal{S}^2_{\mathrm{flat},\mathcal{L}}(\Sigma) := \big\{A \in \Gamma(\Sigma, \mathcal{S}^2 T^*\Sigma) : d^\nabla A = 0,\; [A] \in \mathrm{im}\big(H^1(\Sigma,\mathcal{L}) \to H^1(\Sigma,\mathcal{A}\mathrm{ff}_\mathbb{R})\big)\big\},
$$
where the maps to $H^p(\Sigma, \mathcal{A}\mathrm{ff}_\mathbb{R})$ use the abstract de Rham isomorphism of Lemma 1 (since $\mathcal{C}^\infty_\mathbb{R}$, $\mathcal{S}^2 T^*\Sigma$, and $\mathcal{Z}^p_{\mathrm{alg}}(T^*\Sigma)$ are fine sheaves).

**Theorem 2 (Classifying exact sequences).** *For any flat manifold $\Sigma$ and any period subsheaf $\mathcal{L} \subset \mathcal{A}\mathrm{ff}_\mathbb{R}$, the group $\widehat{H}^2_{\mathrm{dip},\mathcal{L}}(\Sigma)$ fits into the three canonical short exact sequences:*
$$
\begin{aligned}
\mathrm{(I)}\quad & 0 \longrightarrow H^1(\Sigma, \mathcal{K}_\mathcal{L}) \longrightarrow \widehat{H}^2_{\mathrm{dip},\mathcal{L}}(\Sigma) \xrightarrow{\;\;B\;\;} \mathcal{Z}^2_{\mathrm{alg,cl},\mathcal{L}}(T^*\Sigma)(\Sigma) \longrightarrow 0,\\
\mathrm{(II)}\quad & 0 \longrightarrow \frac{\Gamma(\Sigma, \mathcal{S}^2 T^*\Sigma)}{\mathcal{S}^2_{\mathrm{flat},\mathcal{L}}(\Sigma)} \longrightarrow \widehat{H}^2_{\mathrm{dip},\mathcal{L}}(\Sigma) \xrightarrow{\;\;c^{\mathrm{dip}}\;\;} H^2(\Sigma, \mathcal{L}) \longrightarrow 0,\\
\mathrm{(III)}\quad & 0 \longrightarrow \frac{H^1(\Sigma, \mathcal{A}\mathrm{ff}_\mathbb{R})}{\mathrm{im}\,H^1(\Sigma, \mathcal{L})} \longrightarrow H^1(\Sigma, \mathcal{K}_\mathcal{L}) \xrightarrow{\;\;\beta\;\;} \ker\!\big(H^2(\Sigma,\mathcal{L}) \to H^2(\Sigma,\mathcal{A}\mathrm{ff}_\mathbb{R})\big) \longrightarrow 0.
\end{aligned}
$$
*Moreover, the pair $(B, c^{\mathrm{dip}})$ surjects onto the fiber product $\mathcal{Z}^2_{\mathrm{alg,cl},\mathcal{L}}(T^*\Sigma)(\Sigma) \times_{H^2(\Sigma,\mathcal{A}\mathrm{ff}_\mathbb{R})} H^2(\Sigma,\mathcal{L})$ with kernel $H^1(\Sigma,\mathcal{A}\mathrm{ff}_\mathbb{R})/\mathrm{im}\,H^1(\Sigma,\mathcal{L})$.*

*Proof.*
- **(I):** Consider the short exact sequence of sheaf complexes
  $$
  0 \to \big[\underbrace{\mathcal{L}}_{\deg 0} \hookrightarrow \underbrace{\mathcal{A}\mathrm{ff}_\mathbb{R}}_{\deg 1} \to 0\big]
  \to \mathcal{D}^\bullet_{\mathrm{dip},\mathcal{L}}(2)
  \to \big[0 \to \underbrace{\mathcal{C}^\infty_\mathbb{R}/\mathcal{A}\mathrm{ff}_\mathbb{R}}_{\deg 1} \xrightarrow{\nabla^2} \underbrace{\mathcal{S}^2 T^*\Sigma}_{\deg 2}\big] \to 0.
  $$
  Since $\mathcal{L} \hookrightarrow \mathcal{A}\mathrm{ff}_\mathbb{R}$ is injective, the left complex is quasi-isomorphic to $\mathcal{K}_\mathcal{L}[-1]$, giving $\mathbb{H}^k = H^{k-1}(\Sigma, \mathcal{K}_\mathcal{L})$. By Lemma 1, $\nabla^2$ is injective on $\mathcal{C}^\infty_\mathbb{R}/\mathcal{A}\mathrm{ff}_\mathbb{R}$ with cokernel $\mathcal{Z}^2_{\mathrm{alg,cl}}(T^*\Sigma)$ (the kernel of $d^\nabla : \mathcal{Z}^2_{\mathrm{alg}}(T^*\Sigma) \to \mathcal{Z}^3_{\mathrm{alg}}(T^*\Sigma)$), so the right complex is quasi-isomorphic to $\mathcal{Z}^2_{\mathrm{alg,cl}}(T^*\Sigma)[-2]$, giving $\mathbb{H}^1 = 0$ and $\mathbb{H}^2 = \mathcal{Z}^2_{\mathrm{alg,cl}}(T^*\Sigma)(\Sigma)$. The long exact sequence yields
  $$
  0 \to H^1(\Sigma,\mathcal{K}_\mathcal{L}) \to \widehat{H}^2_{\mathrm{dip},\mathcal{L}}(\Sigma) \xrightarrow{B} \mathcal{Z}^2_{\mathrm{alg,cl}}(T^*\Sigma)(\Sigma) \xrightarrow{\delta} H^2(\Sigma,\mathcal{K}_\mathcal{L}).
  $$
  By a Čech chase, $\delta(B)$ is obtained by writing $B = d^\nabla A^{(\alpha)}$ locally, $A^{(\beta)} - A^{(\alpha)} = \nabla^2\gamma_{\alpha\beta}$, and taking $[\check\delta\gamma \bmod \mathcal{L}] \in H^2(\Sigma, \mathcal{K}_\mathcal{L})$; thus $\delta$ factors through $\mathcal{Z}^2_{\mathrm{alg,cl}}(T^*\Sigma)(\Sigma) \xrightarrow{[\cdot]} H^2(\Sigma,\mathcal{A}\mathrm{ff}_\mathbb{R}) \to H^2(\Sigma,\mathcal{K}_\mathcal{L})$. By exactness of $H^2(\Sigma,\mathcal{L}) \to H^2(\Sigma,\mathcal{A}\mathrm{ff}_\mathbb{R}) \to H^2(\Sigma,\mathcal{K}_\mathcal{L})$, $\ker\delta = \mathcal{Z}^2_{\mathrm{alg,cl},\mathcal{L}}(T^*\Sigma)(\Sigma)$, proving (I).
- **(II):** Consider the short exact sequence of complexes
  $$
  0 \to F^\bullet \to \mathcal{D}^\bullet_{\mathrm{dip},\mathcal{L}}(2) \to \mathcal{L}[0] \to 0,
  \qquad F^\bullet := \big[0 \to \underbrace{\mathcal{C}^\infty_\mathbb{R}}_{\deg 1} \xrightarrow{\nabla^2} \underbrace{\mathcal{S}^2 T^*\Sigma}_{\deg 2}\big].
  $$
  Because $\mathcal{C}^\infty_\mathbb{R}$ and $\mathcal{S}^2 T^*\Sigma$ are fine sheaves, $\mathbb{H}^k(\Sigma, F^\bullet)$ is the cohomology of global sections: $\mathbb{H}^1 = H^0(\Sigma,\mathcal{A}\mathrm{ff}_\mathbb{R})$, $\mathbb{H}^2 = \Gamma(\Sigma,\mathcal{S}^2 T^*\Sigma)/\nabla^2 C^\infty(\Sigma)$, and $\mathbb{H}^3 = 0$. The connecting map $H^1(\Sigma,\mathcal{L}) \to \mathbb{H}^2(\Sigma, F^\bullet)$ splits a 1-cocycle $k_{\alpha\beta} = \lambda_\beta - \lambda_\alpha$ via a smooth partition of unity and outputs $[\nabla^2\lambda_\alpha] \in H^1(\Sigma,\mathcal{A}\mathrm{ff}_\mathbb{R}) \subset \Gamma(\Sigma,\mathcal{S}^2 T^*\Sigma)/\nabla^2 C^\infty(\Sigma)$, whose image is $\mathcal{S}^2_{\mathrm{flat},\mathcal{L}}(\Sigma)/\nabla^2 C^\infty(\Sigma)$. Taking the cokernel gives (II).
- **(III):** Directly from the long exact cohomology sequence of $0 \to \mathcal{L} \to \mathcal{A}\mathrm{ff}_\mathbb{R} \to \mathcal{K}_\mathcal{L} \to 0$.
- **Fiber product:** Given compatible $(B, c)$ with $[B] = \iota_*(c) \in H^2(\Sigma, \mathcal{A}\mathrm{ff}_\mathbb{R})$, lift $c$ via (II) to a class $x_0$ with curvature $B_0$ satisfying $[B - B_0] = 0 \in H^2(\Sigma,\mathcal{A}\mathrm{ff}_\mathbb{R})$. Thus $B - B_0 = d^\nabla \eta$ for $\eta \in \Gamma(\Sigma,\mathcal{S}^2 T^*\Sigma)$, and shifting $x_0$ by $\eta$ (in the kernel of $c^{\mathrm{dip}}$) produces a class with both curvature $B$ and characteristic class $c$; any two such classes differ by an element of $\ker B \cap \ker c^{\mathrm{dip}} = \ker\beta = H^1(\Sigma,\mathcal{A}\mathrm{ff}_\mathbb{R})/\mathrm{im}\,H^1(\Sigma,\mathcal{L})$. $\square$

*(Remark:)* Notice that when $\Sigma$ is compact (or of finite type) and $\mathcal{L} = 2\pi\mathcal{A}\mathrm{ff}_{\Lambda^*}$, we have $\mathcal{A}\mathrm{ff}_\mathbb{R} \cong \mathcal{L} \otimes_\mathbb{Z} \mathbb{R}$ and hence $H^2(\Sigma,\mathcal{A}\mathrm{ff}_\mathbb{R}) \cong H^2(\Sigma,\mathcal{L}) \otimes_\mathbb{Z} \mathbb{R}$, so $\ker(H^2(\Sigma,\mathcal{L}) \to H^2(\Sigma,\mathcal{A}\mathrm{ff}_\mathbb{R})) = \mathrm{Tors}\,H^2(\Sigma,\mathcal{L})$ literally! And the exact same proof holds verbatim for the **spacetime** group $\widehat{H}^2_{\mathrm{dip},\mathcal{L}}(M)$ (with $B$ replaced by $(E, B)$ and $\mathcal{L}$ by $\mathrm{pr}_2^{-1}\mathcal{L}$), and for the **3D constant-curvature traceless** group $\widehat{H}^2_{\mathrm{tf},\mathcal{L}^{\mathrm{tf}}}(\Sigma)$ (assuming the local exactness of $D_0 \to D_1 \to D_2$ on balls in $S^3/\mathbb{H}^3$).

**Physical meaning of the complete invariants and ground-state degeneracy:**
1. **Discrete topological sector:** $c^{\mathrm{dip}} \in H^2(\Sigma, \mathcal{L})$ (magnetic fluxes plus torsion dipole classes; in spacetime, electric fluxes and electric dipole fluxes too).
2. **Local gauge-invariant field strength:** $B_{ijk}$ (and $E_{ij}$ in spacetime), subject to the flux-quantization condition $[B] \in \mathrm{im}\,H^2(\Sigma, \mathcal{L})$.
3. **Flat holonomies (Aharonov–Bohm/dipole Wilson observables):** Within each sector $(B, c^{\mathrm{dip}})$, inequivalent configurations form a torsor over the abelian group $H^1(\Sigma,\mathcal{A}\mathrm{ff}_\mathbb{R})/\mathrm{im}\,H^1(\Sigma,\mathcal{L})$ (e.g. a compact torus $U(1)^r$ for $\mathcal{L} = 2\pi\mathcal{A}\mathrm{ff}_{\Lambda^*}$).
4. **Ground-state degeneracy of the pure gauge theory (for compact $\Sigma$, $\mathcal{L} = 2\pi\mathcal{A}\mathrm{ff}_{\Lambda^*}$, positive-definite magnetic energy $h_1 > 0$ and $h_1 + (d-1)h_2 > 0$, no $\theta$-terms):** In temporal gauge $A_0 = 0$, the classical zero-energy moduli space ($E = 0, B = 0$) is
   $$
   \mathcal{M}_{\mathrm{flat}}(\Sigma) = H^1(\Sigma, \mathcal{K}_\Lambda),
   $$
   which by (III) is a disjoint union of $|\mathrm{Tors}\,H^2(\Sigma, \mathcal{A}\mathrm{ff}_{\Lambda^*})|$ copies of the compact torus $T^r = H^1(\Sigma,\mathcal{A}\mathrm{ff}_\mathbb{R})/\mathrm{im}\,H^1(\Sigma,2\pi\mathcal{A}\mathrm{ff}_{\Lambda^*})$ ($r = \dim H^1(\Sigma,\mathcal{A}\mathrm{ff}_\mathbb{R})$). On each connected component $t \in \mathrm{Tors}\,H^2(\Sigma, \mathcal{A}\mathrm{ff}_{\Lambda^*})$ (which cannot tunnel to $t' \neq t$ in the pure gauge theory because they lie in distinct components of $\widehat{H}^2_{\mathrm{dip},\mathcal{L}}(\Sigma)$), the finite-momentum modes ($\mathbf{k} \neq 0$) are gapped harmonic oscillators with unique Fock vacuum (for $T^2$, $2$ modes with $\omega(\mathbf{k}) \propto |\mathbf{k}| > 0$), while the zero modes form a free quantum particle on $T^r$ with positive-definite metric $G_{ab} > 0$ (no $\theta$-terms) and integer conjugate momenta $\Pi_a \in \mathbb{Z}$, yielding a unique ground state $\Pi_1 = \dots = \Pi_r = 0$ per component! Hence
   $$
   \mathrm{GSD}(\Sigma, \Lambda) = \big|\mathrm{Tors}\,H^2(\Sigma, \mathcal{A}\mathrm{ff}_{\Lambda^*})\big|.
   $$
   Furthermore, the global electric dipole symmetry $\mathrm{Tors}\,H^2(\Sigma,\mathcal{A}\mathrm{ff}_{\Lambda^*})$ acts freely and transitively on the connected components of $\mathcal{M}_{\mathrm{flat}}(\Sigma)$, while the Pontryagin-dual magnetic dipole symmetry $\mathrm{Hom}(\mathrm{Tors}\,H^2(\Sigma,\mathcal{A}\mathrm{ff}_{\Lambda^*}), U(1))$ evaluates the phase $\chi(t)$, realizing the exact mixed anomaly $U_m \hat U_{\hat m} = \chi(m)^{\hat m} \hat U_{\hat m} U_m$ on the entire Hilbert space!

---

## 5. Exact Equivalence with Lattice Formulations and Reproduction of Known Compactifications

### 5.1 Mapping-cone quasi-isomorphism between modified Villain lattices and $H^p(\Sigma, \mathcal{A}\mathrm{ff}_{\Lambda^*})$

Let $\Sigma = \mathbb{R}^d / \Gamma$ be a closed crystallographic flat manifold with $\Gamma \subset B_d \ltimes \mathbb{Z}^d$ acting freely on $\mathbb{R}^d$ (where $B_d = O(d) \cap \mathrm{GL}(d, \mathbb{Z})$ is the hyperoctahedral group of signed permutation matrices; this includes all rectangular and slanted tori $\Gamma \subset \mathbb{Z}^d$, the site- and bond-centered Klein bottles, and all $\mathbb{Z}^d$-compatible Bieberbach manifolds).

On the cubulation $\mathbb{Z}^d$ of $\mathbb{R}^d$, define the **shifted discrete de Rham complex** $\Omega^\bullet_{\mathrm{lat}}(\mathbb{Z}^d, \Lambda^*) := \bigoplus_{k=1}^d \Omega^\bullet_{\mathrm{lat}}(\mathbb{Z}^d + \frac{1}{2}e_k)$, where the $k$-th copy places $0$-cochains $u_k$ on $k$-links $x + \frac{1}{2}e_k$, $1$-cochains $k_{i,k}$ on $(i,k)$-plaquettes (if $i \neq k$) or sites $x$ (if $i = k$), etc. For every $p$-cell of the $k$-th copy with $k \notin \{i_1,\dots,i_p\}$, the cell is a $(p+1)$-cell $c = x + \frac{1}{2}(e_{i_1}+\dots+e_{i_p}+e_k)$ of the unshifted cubulation $\Omega^{p+1}_{\mathrm{lat}}(\mathbb{Z}^d)$! Thus the algebraic antisymmetrization
$$
(\wedge_{\mathrm{lat}} B)_{j_1\dots j_{p+1}}(c) := \sum_{r=1}^{p+1} (-1)^{p+1-r} B_{j_1\dots\widehat{j_r}\dots j_{p+1},\, j_r}(c)
$$
is **strictly ultralocal**, $\Gamma$-equivariant, split-surjective over $\mathbb{Z}$ (set a single component equal to $\omega_{j_1\dots j_{p+1}}(c)$), and satisfies $\wedge_{\mathrm{lat}} \circ d^\nabla_{\mathrm{lat}} = d_{\mathrm{lat}} \circ \wedge_{\mathrm{lat}}$ (same sign calculation as Lemma 1). Its degree-$p$ kernel for $p \ge 1$ is precisely the $p$-th group of the integer modified Villain scalar-charge cochain complex $\mathcal{C}^\bullet_{\mathrm{Villain}}(\Sigma_{\mathrm{lat}})$:
- $C^0 = \Omega^0_{\mathrm{lat}}(\Sigma_{\mathrm{lat}})$ (integer gauge parameters $k$ on sites),
- $C^1 = \ker(\wedge_{\mathrm{lat}} : \Omega^1_{\mathrm{lat}}(\Lambda^*) \to \Omega^2_{\mathrm{lat}})$ (symmetric $k_{ij}$: $k_{ii}$ on sites, $k_{ij}$ on $ij$-plaquettes—matching Table V [`\label{tbl:2dAloc}`] of `arXiv:2209.10030`!),
- $C^p = \ker(\wedge_{\mathrm{lat}} : \Omega^p_{\mathrm{lat}}(\Lambda^*) \to \Omega^{p+1}_{\mathrm{lat}})$ for $p \ge 2$ (e.g., in $d=2$, $n_x$ on $x$-links and $n_y$ on $y$-links; in $d=3$, 8 components of $n_{[ij]k}$ satisfying $n_{xy,z}+n_{yz,x}+n_{zx,y}=0$ on cubes).

**Theorem 3 (Discrete–continuum isomorphism).** *For every $\Gamma \subset B_d \ltimes \mathbb{Z}^d$ acting freely on $\mathbb{R}^d$, with $\Sigma = \mathbb{R}^d/\Gamma$ and $\mathcal{L} = 2\pi\mathcal{A}\mathrm{ff}_{\Lambda^*}$,*
$$
H^p\!\big(\mathcal{C}^\bullet_{\mathrm{Villain}}(\Sigma_{\mathrm{lat}})\big) \;\cong\; H^p\!\big(\Sigma,\, \mathcal{A}\mathrm{ff}_{\Lambda^*}\big) \qquad \forall\, p \ge 0.
$$

*Proof.* Consider the shifted mapping-cone complex $\mathcal{M}^\bullet(\Sigma_{\mathrm{lat}})$ with $\mathcal{M}^p = \Omega^p_{\mathrm{lat}}(\Sigma_{\mathrm{lat}}, \Lambda^*) \oplus \Omega^p_{\mathrm{lat}}(\Sigma_{\mathrm{lat}})$ and differential $D(B, \eta) := (d^\nabla_{\mathrm{lat}} B,\, \wedge_{\mathrm{lat}} B - d_{\mathrm{lat}}\eta)$ (so $D^2 = 0$ because $\wedge_{\mathrm{lat}} d^\nabla_{\mathrm{lat}} = d_{\mathrm{lat}} \wedge_{\mathrm{lat}}$).
1. By definition, $\mathcal{M}^\bullet(\mathbb{Z}^d) = \mathrm{Cone}\!\big(\wedge_{\mathrm{lat}} : \Omega^\bullet_{\mathrm{lat}}(\mathbb{Z}^d,\Lambda^*) \to \Omega^\bullet_{\mathrm{lat}}(\mathbb{Z}^d)[1]\big)[-1]$. On the universal cover $\mathbb{Z}^d$, the ordinary and shifted cubical complexes compute $H^0 = \mathbb{Z}$ (resp. $\Lambda^*$) and $H^{\ge 1} = 0$, so the long exact sequence shows $H^0(\mathcal{M}^\bullet(\mathbb{Z}^d)) = \{(u, f) : d^\nabla_{\mathrm{lat}} u = 0,\, d_{\mathrm{lat}} f = \wedge_{\mathrm{lat}} u\} = \mathcal{A}\mathrm{ff}_{\Lambda^*}(\mathbb{Z}^d)$ and $H^p(\mathcal{M}^\bullet(\mathbb{Z}^d)) = 0$ for all $p \ge 1$. Note that $\wedge_{\mathrm{lat}}$ is strictly $\mathbb{Z}$-equivariant under all signed permutations $M_\gamma \in B_d$ and lattice translations $b_\gamma \in \Lambda$ (since reflections reverse both the oriented cell direction and the dual covector component, canceling the sign; verified numerically on the Klein bottle and $G_2$). Moreover, because $\Gamma$ acts freely on $\mathbb{R}^d$, it acts freely on the cells of both $\mathbb{Z}^d$ and $\mathbb{Z}^d + \frac{1}{2}e_k$ (preserving a cell would fix its barycenter). Thus each term of $\mathcal{M}^\bullet(\mathbb{Z}^d)$ is a finite direct sum of coinduced $\mathbb{Z}[\Gamma]$-modules $\mathrm{Coind}_1^\Gamma(\mathbb{Z}) = \mathrm{Hom}_\mathbb{Z}(\mathbb{Z}[\Gamma], \mathbb{Z})$ (cochains on free $\Gamma$-orbits; since $\Gamma$ acts freely and properly discontinuously with compact quotient $\Sigma = \mathbb{R}^d/\Gamma$, there are finitely many $\Gamma$-orbits of cells in each degree). By Shapiro's lemma, $\mathrm{Coind}_1^\Gamma(\mathbb{Z})$ is $\Gamma$-acyclic ($H^k(\Gamma, \mathrm{Coind}_1^\Gamma(\mathbb{Z})) = 0$ for all $k \ge 1$). Therefore $\mathcal{M}^\bullet(\mathbb{Z}^d)$ is a bounded $\Gamma$-acyclic resolution of the $\mathbb{Z}[\Gamma]$-module $\mathcal{A}\mathrm{ff}_{\Lambda^*}(\mathbb{Z}^d)$, so taking $\Gamma$-invariants immediately computes group cohomology:
   $$
   H^p\!\big(\mathcal{M}^\bullet(\Sigma_{\mathrm{lat}})\big) = H^p\!\big(\mathcal{M}^\bullet(\mathbb{Z}^d)^\Gamma\big) \;\cong\; H^p\!\big(\Gamma,\, \mathcal{A}\mathrm{ff}_{\Lambda^*}\big) \;\cong\; H^p\!\big(\Sigma,\, \mathcal{A}\mathrm{ff}_{\Lambda^*}\big) \qquad \forall\, p \ge 0,
   $$
   where the last isomorphism holds because $\Sigma = \mathbb{R}^d/\Gamma$ is a $K(\Gamma, 1)$ (and the connecting morphism $(\wedge_{\mathrm{lat}})_*$ recovers the tautological translation 1-cocycle $\gamma \mapsto b_\gamma$ of $0 \to \mathbb{Z} \to \mathcal{A}\mathrm{ff}_{\Lambda^*} \to \Lambda^* \to 0$).
2. Define the inclusion $\iota : \mathcal{C}^\bullet_{\mathrm{Villain}}(\Sigma_{\mathrm{lat}}) \hookrightarrow \mathcal{M}^\bullet(\Sigma_{\mathrm{lat}})$ by $\iota_0(f) = (d_{\mathrm{lat}} f,\, f)$ and $\iota_p(B) = (B, 0)$ for $p \ge 1$. Check $\iota$ is a chain map: $D_0(d_{\mathrm{lat}} f, f) = (d^\nabla_{\mathrm{lat}} d_{\mathrm{lat}} f, \wedge_{\mathrm{lat}}(d_{\mathrm{lat}} f) - d_{\mathrm{lat}} f) = (\Delta^2 f, 0) = \iota_1(\Delta^2 f)$, and $D_p(B, 0) = (d^\nabla_{\mathrm{lat}} B, \wedge_{\mathrm{lat}} B) = (d^\nabla_{\mathrm{lat}} B, 0) = \iota_{p+1}(d^\nabla_{\mathrm{lat}} B)$ since $B \in \ker\wedge_{\mathrm{lat}}$.
3. Because $\wedge_{\mathrm{lat}}$ is split-surjective over $\mathbb{Z}$, the quotient complex $\mathcal{Q}^\bullet := \mathcal{M}^\bullet / \iota(\mathcal{C}^\bullet_{\mathrm{Villain}})$ is isomorphic to
   - $\mathcal{Q}^0 \cong \Omega^1_{\mathrm{lat}}$ via $(u, f) \mapsto u - d_{\mathrm{lat}} f$,
   - $\mathcal{Q}^p \cong \Omega^{p+1}_{\mathrm{lat}} \oplus \Omega^p_{\mathrm{lat}}$ via $(B, \eta) \mapsto (\wedge_{\mathrm{lat}} B,\, \eta)$ ($p \ge 1$),
   with induced differentials $\bar D_0(v) = (d_{\mathrm{lat}} v, v)$ and $\bar D_p(\alpha, \eta) = (d_{\mathrm{lat}}\alpha, \alpha - d_{\mathrm{lat}}\eta)$ ($p \ge 1$). This is $\mathrm{Cone}(\mathrm{id} : \Omega^{\bullet+1}_{\mathrm{lat}} \to \Omega^{\bullet+1}_{\mathrm{lat}})$, which is **contractible over $\mathbb{Z}$** via the explicit homotopy $s_1(\alpha, \eta) = \eta$ and $s_{p+1}(\alpha', \eta') = (\eta', 0)$ ($p \ge 1$):
   $$
   s_1 \bar D_0(v) = v,\qquad (\bar D_0 s_1 + s_2 \bar D_1)(\alpha, \eta) = (d_{\mathrm{lat}}\eta, \eta) + (\alpha - d_{\mathrm{lat}}\eta, 0) = (\alpha, \eta),
   $$
   and identically $\bar D_{p-1} s_p + s_{p+1} \bar D_p = \mathrm{id}$ for all $p \ge 2$. Therefore $H^p(\mathcal{Q}^\bullet) = 0$ for all $p \ge 0$, so $\iota$ is a quasi-isomorphism! $\square$

*(Exact check: `verify_cohomology_and_gsd.py` constructs the matrices $\iota, D_{\mathcal{M}}, \bar D_{\mathcal{Q}}, s$ explicitly on $T^2(2,3), T^2(2,4), T^2(3,6), T^2(4,4)$ and verifies $D_{\mathcal{M}}\iota = \iota d_V$, $\wedge_1\iota_1 = 0$, $s\bar D + \bar D s = I$, and $H^p(\mathcal{C}^\bullet_{\mathrm{Villain}}) = H^p(\mathcal{M}^\bullet) = H^p(T^2, \mathcal{A}\mathrm{ff}_{\Lambda^*})$.)*

### 5.2 Complete match to Gorantla–Lam–Seiberg–Shao (`arXiv:2201.10589` and `arXiv:2209.10030`)

#### (i) 1+1d scalar-charge (dipole) theory on $S^1_\tau \times S^1_x$ (`arXiv:2201.10589`, Sec. 3.3, Table IV [`\label{tbl:dipA-lat-cont}`])

Use $0 \to \mathcal{L} \to \mathcal{A}\mathrm{ff}_\mathbb{R} \to \mathcal{K}_\mathcal{L} \to 0$ on $S^1_x$ (length $\ell_x = a L_x$) and Künneth on $S^1_\tau \times S^1_x$ with $\mathrm{pr}_2^{-1}\mathcal{L}$:

| Period subsheaf $\mathcal{L}$ | $H^0(S^1_x, \mathcal{K}_\mathcal{L})$ (time-like) | $H^1(S^1_x, \mathcal{K}_\mathcal{L})$ (space-like) | $H^2(S^1_\tau\times S^1_x, \mathrm{pr}_2^{-1}\mathcal{L})$ (fluxes) | $\mathrm{im}(H^1(S^1_\tau, \mathcal{L})\to H^1(S^1_\tau, \mathcal{A}\mathrm{ff}_\mathbb{R}))$ | Match in `2201.10589` Table IV |
|---|---|---|---|---|---|
| $0$ | $\mathbb{R} \times \mathbb{R}$ | $\mathbb{R}$ | $0$ | $0$ (keeps $\mathbb{R}$ time-like) | $\hat A$-theory (all noncompact) |
| $2\pi\mathbb{Z}$ | $U(1) \times \mathbb{Z}$ | $\mathbb{R}$ | $\mathbb{Z}$ (dipole flux) | $2\pi\mathbb{Z} \subset \mathbb{R}$ (keeps $U(1)$ time-like, fracton $e^{in\oint A_\tau}$) | Dipole $A$-theory (exact) |
| $\mathcal{L}_{\tilde A}$ ($0\to\underline{\mathbb{R}}\to\mathcal{L}_{\tilde A}\to 2\pi\Lambda^*\to 0$) | $U(1)$ dipole | $U(1)$ | $\mathbb{Z} \oplus (\mathbb{R}/2\pi\ell_x\mathbb{Z})$ | $\mathbb{R} \subset \mathbb{R}$ (kills $\oint \tilde A_\tau$, no fractons!) | Dipole $\tilde A$-theory (exact) |
| $2\pi\mathcal{A}\mathrm{ff}_{\Lambda^*}$ | $U(1) \times \mathbb{Z}_{L_x}$ | $U(1)$ | $\mathbb{Z} \oplus \mathbb{Z}_{L_x}$ | $2\pi\mathbb{Z} \subset \mathbb{R}$ (keeps $U(1)$ time-like, fracton $e^{in\sum\mathcal{A}_\tau}$) | Lattice Villain theory (exact) |

*Defect quantization directly from $\mathcal{L}$:* A static time-like line defect $\exp(iq\oint_{S^1_\tau} A_\tau\,d\tau)$ at fixed $x_0$ is invariant under the time-like large gauge transformation $\alpha(\tau, x) = \frac{c\tau}{\ell_\tau}$ (whose $\tau$-period $c$ lies in $\mathcal{L} \cap \underline{\mathbb{R}}$) iff $q c \in 2\pi\mathbb{Z}$ for all $c \in \mathcal{L} \cap \underline{\mathbb{R}}$: for $\mathcal{L} = 0$, $q \in \mathbb{R}$ is unquantized (so $\oint A_\tau$ needs no exponentiation); for $\mathcal{L} = 2\pi\mathbb{Z}$ and $2\pi\mathcal{A}\mathrm{ff}_{\Lambda^*}$, $c \in 2\pi\mathbb{Z}$ forces $q \in \mathbb{Z}$ (fracton defects $e^{in\oint A_\tau}$, $n \in \mathbb{Z}$); and for $\mathcal{L} = \mathcal{L}_{\tilde A}$, $c \in \mathbb{R}$ is arbitrary, forcing $q = 0$ (no fracton defects exist, while mobile dipole defects $\exp(in\oint[\partial_x \tilde A_\tau d\tau + \tilde A_{xx}dx])$ have $n \in \mathbb{Z}$ quantized by $\tilde\alpha = 2\pi m x \tau/\ell_\tau$ since $2\pi m x \in 2\pi\Lambda^*$). Note that $\mathbb{R}/2\pi\ell_x\mathbb{Z}$ is written with unit lattice spacing $a_x = 1$ (so $\ell_x = L_x$); in general units it is $\mathbb{R}/(2\pi\ell_x/a_x)\mathbb{Z} = \mathbb{R}/2\pi L_x\mathbb{Z}$.

*(In the last row, the cocycle condition on $\gamma_T, \gamma_X$ around $T^2_{\tau,x}$ is literally $\gamma_T(\tau, x+L_x) - \gamma_T(\tau, x) - \gamma_X(\tau+L_\tau, x) + \gamma_X(\tau, x) = 2\pi n x + 2\pi p \in 2\pi\mathcal{A}\mathrm{ff}_{\Lambda^*}$ with $p \sim p + L_x$, reproducing `arXiv:2201.10589`, Sec. 3.2.4, `\label{eq:cocycle_condtion}`.)*

#### (ii) 2+1d scalar-charge theory on rectangular $L_x \times L_y$ torus $T^2$ (`arXiv:2209.10030`, Sec. 3.2.2)

For $\Gamma = L_x\mathbb{Z}e_1 \oplus L_y\mathbb{Z}e_2 \subset \Lambda = \mathbb{Z}^2$, the Koszul complex of $\pi_1(T^2) = \mathbb{Z}^2$ acting on $V = \mathbb{Z}\langle 1, x, y\rangle$ via $D_x(m_0, m_x, m_y) = (-L_x m_x, 0, 0)$ and $D_y(m_0, m_x, m_y) = (-L_y m_y, 0, 0)$ gives analytically:
- $H^0(T^2, \mathcal{A}\mathrm{ff}_{\Lambda^*}) = \ker D_x \cap \ker D_y = \mathbb{Z}$.
- $H^1(T^2, \mathcal{A}\mathrm{ff}_{\Lambda^*}) = \{(u,v) : L_x v_x = L_y u_y\}/\{(D_x w, D_y w)\} \cong \mathbb{Z}^3 \oplus \mathbb{Z}_{L_x} \oplus \mathbb{Z}_{L_y}$ (with $\mathbb{Z}^3$ spanned by $e_{xx} = ((0,1,0),(0,0,0))$, $e_{yy} = ((0,0,0),(0,0,1))$, and $e_{xy} = ((0,0,L_x/g),(0,L_y/g,0))$, where $g = \gcd(L_x, L_y)$).
- $H^2(T^2, \mathcal{A}\mathrm{ff}_{\Lambda^*}) = V / (\mathrm{im}\,D_x + \mathrm{im}\,D_y) = (\mathbb{Z}/(L_x\mathbb{Z} + L_y\mathbb{Z})) \oplus \mathbb{Z}^2 \cong \mathbb{Z}^2 \oplus \mathbb{Z}_{\gcd(L_x, L_y)}$.

Substituting into the exact sequence $0 \to 2\pi\mathcal{A}\mathrm{ff}_{\Lambda^*} \to \mathcal{A}\mathrm{ff}_\mathbb{R} \to \mathcal{K}_\Lambda \to 0$ (where $H^\bullet(T^2, \mathcal{A}\mathrm{ff}_\mathbb{R}) = (\mathbb{R}, \mathbb{R}^3, \mathbb{R}^2)$) yields:
- **Time-like electric symmetry:** $H^0(T^2, \mathcal{K}_\Lambda) \cong U(1) \times \mathbb{Z}_{L_x} \times \mathbb{Z}_{L_y}$.
- **Space-like electric symmetry & flat moduli:** $H^1(T^2, \mathcal{K}_\Lambda) \cong U(1)^3 \times \mathbb{Z}_{\gcd(L_x, L_y)}$, where the $U(1)^3$ periods of $(A_{xx}, A_{yy}, A_{xy})$ are $(\frac{2\pi}{L_x}, \frac{2\pi}{L_y}, \frac{2\pi}{\gcd(L_x,L_y)})$ (coming directly from the basis $e_{xx}, e_{yy}, e_{xy}$ above!).
- **Magnetic symmetry (Pontryagin dual of topological sectors):** $\mathrm{Hom}(H^2(T^2,\mathcal{A}\mathrm{ff}_{\Lambda^*}), U(1)) \cong U(1)^2 \times \mathbb{Z}_{\gcd(L_x, L_y)}$.
- **Spacetime fluxes on $S^1_\tau \times T^2$:** By Künneth, $H^2(S^1_\tau \times T^2, \mathrm{pr}_2^{-1}\mathcal{A}\mathrm{ff}_{\Lambda^*}) \cong \mathbb{Z}^5 \oplus \mathbb{Z}_{L_x} \oplus \mathbb{Z}_{L_y} \oplus \mathbb{Z}_{\gcd(L_x, L_y)}$ (2 magnetic fluxes, 3 electric fluxes, 2 electric dipole fluxes, 1 spatial torsion dipole class).
- **Explicit torsion class and electric/magnetic dipole generators:** Choosing Bézout integers $\tilde L_x L_x + \tilde L_y L_y = g = \gcd(L_x, L_y)$, the generator of $\mathbb{Z}_g \subset H^1(T^2, \mathcal{K}_\Lambda)$ is the flat $\mathcal{K}_\Lambda$-cocycle $u_y = -\frac{2\pi m\tilde L_y}{g}$, $v_x = \frac{2\pi m\tilde L_x}{g}$ (whose coboundary $-D_y u + D_x v = 2\pi m \in 2\pi\mathbb{Z}$ maps to $m \bmod g \in \mathrm{Tors}\,H^2(T^2, \mathcal{A}\mathrm{ff}_{\Lambda^*})$). On the lattice this matches `\label{2ddipA-elecgcd}` of `arXiv:2209.10030` (Sec. 3.2.2) term for term, and the torsion invariant
  $$
  t := \sum_{x=0}^{L_x-1}\sum_{y=0}^{L_y-1} (x n_y - y n_x) \bmod \gcd(L_x, L_y)
  $$
  is strictly gauge invariant (under $k_{ij}$), strictly $\tau$-independent (on flat $n$), origin-independent when $Q_x = Q_y = 0$ (shifting by $a Q_y - b Q_x \bmod g$ under translation $(a,b)$), and evaluates to $t = m_{xy} \bmod g$ on the electric dipole transformation `\label{2ddipA-elecgcd}` of `arXiv:2209.10030` (Sec. 3.2.2)—reproducing the exact commutation phase $U_{m_{xy}} \hat U_{\hat m_{xy}} = e^{-2\pi i m_{xy}\hat m_{xy}/g}\hat U_{\hat m_{xy}} U_{m_{xy}}$ (`\label{Anoncommute}`, App. A.2) and
  $$
  \mathrm{GSD}(T^2_{L_x, L_y}) = \big|\mathrm{Tors}\,H^2(T^2, \mathcal{A}\mathrm{ff}_{\Lambda^*})\big| = \gcd(L_x, L_y).
  $$

*(Also compare the continuum dipole $A$-theory $\mathcal{L} = 2\pi\mathbb{Z}$ on $T^2$:* $H^0 = U(1)\times\mathbb{Z}^2$, $H^1 = \mathbb{R}^3 \times \mathbb{Z}$, $H^2 = \mathbb{R}^2$: noncompact $\mathbb{R}^3$ space-like symmetry, no quantized magnetic flux, and $\mathbb{Z}$-indexed flat bundles giving infinite GSD—the exact $L_x, L_y \to \infty$ limit! And for the $\tilde A$-theory $\mathcal{L} = \mathcal{L}_{\tilde A}$ on $T^2$ with $L_x = \ell_x/a_x, L_y = \ell_y/a_y$ and rational ratio $L_x/L_y \in \mathbb{Q}$ (so $L_x\mathbb{Z} + L_y\mathbb{Z} = g\mathbb{Z}$): $H^2(T^2, \mathcal{L}_{\tilde A}) = \mathbb{Z}^2 \oplus (\mathbb{R}/2\pi g\mathbb{Z})$ and $H^1(T^2, \mathcal{K}_{\tilde A}) = U(1)^4$; if $L_x/L_y \notin \mathbb{Q}$, $L_x\mathbb{Z} + L_y\mathbb{Z}$ is dense in $\mathbb{R}$ and $\ker(\delta_1) \cong \mathbb{Z}^2$ leaves the $A_{xy}$ mode noncompact.)

### 5.3 Higher dimensions, slanted tori, non-orientable flat manifolds, and constant-curvature examples

1. **Slanted 2-torus** $T^2 = \mathbb{R}^2/\Gamma$ with $\Gamma = \mathbb{Z} v_1 + \mathbb{Z} v_2 \subset \mathbb{Z}^2$ having Smith normal form $\mathrm{diag}(d_1, d_2)$ ($d_1 \mid d_2$):
   $$
   H^1 = \mathbb{Z}^3 \oplus \mathbb{Z}_{d_1} \oplus \mathbb{Z}_{d_2},\qquad
   H^2 = \mathbb{Z}^2 \oplus \mathbb{Z}_{d_1},\qquad
   \mathrm{GSD} = d_1.
   $$
   For the slanted torus $(L_x, 0), (1, -1)$ of `arXiv:2201.10589`, $(d_1, d_2) = (1, L_x)$, giving $\mathrm{GSD} = 1$ and $\mathbb{Z}_{L_x}$ electric dipole flux.

2. **$d$-torus** $T^d$ with $\Gamma = \bigoplus_{i=1}^d L_i \mathbb{Z} e_i \subset \Lambda = \mathbb{Z}^d$: the connecting map $\delta_k : H^k(T^d, \Lambda^*) \to H^{k+1}(T^d, \mathbb{Z})$ sends $e^i \otimes dx^I \mapsto L_i\,dx^i \wedge dx^I$, yielding
   $$
   H^1(T^d, \mathcal{A}\mathrm{ff}_{\Lambda^*}) \cong \mathbb{Z}^{\frac{d(d+1)}{2}} \oplus \bigoplus_{i=1}^d \mathbb{Z}_{L_i},\qquad
   H^2(T^d, \mathcal{A}\mathrm{ff}_{\Lambda^*}) \cong \mathbb{Z}^{\frac{d(d^2-1)}{3}} \oplus \bigoplus_{1\le i < j \le d} \mathbb{Z}_{\gcd(L_i, L_j)},
   $$
   and hence $\mathrm{GSD}(T^d) = \prod_{1\le i < j \le d} \gcd(L_i, L_j)$ (e.g., $\gcd(L_x,L_y)\gcd(L_y,L_z)\gcd(L_z,L_x)$ in $d = 3$, with $H^3(T^3, \mathcal{A}\mathrm{ff}_{\Lambda^*}) = \mathbb{Z}^3 \oplus \mathbb{Z}_{\gcd(L_x,L_y,L_z)}$).

3. **Klein bottle $K(L_x, L_y)$ — glide-axis centering sensitivity:** With generators $a(x,y) = (x+L_x, -y - s_y)$ ($s_y \in \{0, 1\}$) and $b(x,y) = (x, y + L_y)$ obeying $aba^{-1}b = 1$, the Fox-derivative complex for $V = \mathbb{Z}\langle 1, x, y\rangle$ has $d^0 = (a - I, b - I)$ and $d^1 = (I - b^{-1}, a + b^{-1})$, where
   $$
   I - b^{-1} = \begin{pmatrix}0&0&-L_y\\0&0&0\\0&0&0\end{pmatrix},\qquad
   a + b^{-1} = \begin{pmatrix}2&-L_x&L_y - s_y\\0&2&0\\0&0&0\end{pmatrix}.
   $$
   Evaluating $\mathrm{coker}\,d^1$ gives
   $$
   H^2(K_{s_y}(L_x, L_y), \mathcal{A}\mathrm{ff}_{\Lambda^*}) \cong
   \begin{cases}
   \mathbb{Z} \oplus \mathbb{Z}_2 \oplus \mathbb{Z}_2, & s_y = 0,\ L_x \text{ even},\ L_y \text{ even}\quad (\mathrm{GSD}=4),\\
   \mathbb{Z} \oplus \mathbb{Z}_4, & s_y = 0,\ L_x \text{ odd},\ L_y \text{ even}\quad (\mathrm{GSD}=4),\\
   \mathbb{Z} \oplus \mathbb{Z}_2, & s_y = 0,\ L_y \text{ odd}\quad (\mathrm{GSD}=2),\\
   \mathbb{Z} \oplus \mathbb{Z}_2, & s_y = 1,\ \text{all } L_x, L_y\quad (\mathrm{GSD}=2).
   \end{cases}
   $$
   *Wait—check $s_y = 1, L_y$ odd!* When $s_y = 1$ and $L_y$ is odd, $L_y - s_y = L_y - 1$ is **even**, while $L_y$ in $I - b^{-1}$ is **odd**, so $\gcd(2, L_y, L_y - 1) = \gcd(2, 1) = 1$, leaving $\mathrm{coker}\,d^1 \cong \mathbb{Z} \oplus \mathbb{Z}_2$! When $s_y = 1$ and $L_y$ is even, $L_y - 1$ is **odd**, so $\gcd(2, L_y, L_y - 1) = 1$ again, leaving $\mathbb{Z} \oplus \mathbb{Z}_2$! **In every parity case, $s_y = 1$ gives $H^2 \cong \mathbb{Z} \oplus \mathbb{Z}_2$ ($\mathrm{GSD} = 2$)!** Shifting the glide axis by half a lattice spacing—invisible in ordinary $U(1)$ gauge theory and Riemannian geometry—cuts the GSD from $4$ to $2$ for even $L_y$ (and turns $H^1$'s torsion from $\mathbb{Z}_2 \oplus \mathbb{Z}_{L_x}$ to $\mathbb{Z}_{2L_x}$ for even $L_x, L_y$), as confirmed by exact integer SNF on the discrete Villain complex!

4. **3D Bieberbach half-turn screw manifold $G_2$** ($s(x,y,z) = (x+h_x, -y, -z)$, $L_x = 2h_x$ even): Computed in our script via the exact cellular group-cohomology resolution of $\pi_1(G_2)$ (Section 6); e.g. $G_2(L_x=2, L_y=2, L_z=2)$ has $H^2 = \mathbb{Z}^4 \oplus \mathbb{Z}_2 \oplus \mathbb{Z}_4 \oplus \mathbb{Z}_4$ ($|\mathrm{Tors}\,H^2| = 32$) and $G_2(L_x=2, L_y=3, L_z=3)$ has $H^2 = \mathbb{Z}^4 \oplus \mathbb{Z}_2 \oplus \mathbb{Z}_6$ ($|\mathrm{Tors}\,H^2| = 12$). Theorem 3 predicts exact equality with the 3D discrete Villain complex, and independent verifier `ver-spin` confirmed direct 3D Villain complex = mapping cone = group cohomology on $G_2(h_x=1, L_y=2, L_z=2)$, $(1,2,3)$, $(1,3,3)$, $(2,2,2)$, and shifted screw axes $(1,2,2,s_y=1,s_z=0)$ and $(1,2,2,s_y=1,s_z=1)$ (which reduce $|\mathrm{Tors}\,H^2|$ from $32$ to $8$).

5. **Constant-curvature spherical manifolds ($\mathcal{L}^{\mathrm{tf}} = 2\pi\mathbb{Z}$):**
   - $S^2$ ($d=2$, pure electric or CS-like): $\mathcal{A}\mathrm{ff}^{\mathrm{tf}}_\mathbb{R} = \underline{\mathbb{R}}^4$ is constant, so $H^2(S^2, 2\pi\mathbb{Z}) \hookrightarrow H^2(S^2, \underline{\mathbb{R}}^4)$ is injective; hence $H^0(S^2, \mathcal{K}^{\mathrm{tf}}) = U(1) \times \mathbb{R}^3$ and $H^1(S^2, \mathcal{K}^{\mathrm{tf}}) = 0$ (nontrivial $c_1 \in \mathbb{Z}$ bundles exist in $\widehat{H}^2$, but none admits $A_{ij} = 0$!).
   - $S^3$ ($d=3$, traceless): $H^0(S^3, \mathcal{K}^{\mathrm{tf}}) = U(1) \times \mathbb{R}^4$, $H^1 = 0$, $H^2(\mathcal{L}^{\mathrm{tf}}) = 0$.
   - Lens spaces $L(p, 1) = S^3/\mathbb{Z}_p$ ($p \ge 2$, including $\mathbb{R}P^3 = L(2, 1)$): the generator acts on $\mathbb{R}^4 = \mathbb{C}^2$ by $\mathrm{diag}(e^{2\pi i/p}, e^{2\pi i/p})$, so $H^k(L(p,1), \mathbb{R}^4_{\mathrm{tw}}) = 0$ for all $k \ge 0$; thus $H^0(L(p,1), \mathcal{K}^{\mathrm{tf}}) = U(1)$ (global dipole symmetries broken by the quotient!), and $H^1(L(p,1), \mathcal{K}^{\mathrm{tf}}) = \mathrm{Tors}\,H^2(L(p,1), \mathbb{Z}) = \mathbb{Z}_p$ (giving $p$ flat traceless bundles).

---

## 6. Reproducible Computational Verification

Two self-contained scripts using exact integer arithmetic (SymPy Smith normal form) and exact symbolic differential geometry are included in `submission/PC-014590/`:

- [verify_cohomology_and_gsd.py](file://verify_cohomology_and_gsd.py) — output saved in [verification_output.txt](file://verification_output.txt)
- [verify_curved_and_complex.py](file://verify_curved_and_complex.py) — output saved in [verification_curved_output.txt](file://verification_curved_output.txt)

Exact reproduction command:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  TMPDIR=./.tmp/PC-014590 python3 submission/PC-014590/verify_cohomology_and_gsd.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  TMPDIR=./.tmp/PC-014590 python3 submission/PC-014590/verify_curved_and_complex.py
```

Key verified outputs from `verification_output.txt`:
- **12 rectangular $T^2(L_x, L_y)$ lattices** from $(1,1)$ through $(6,6)$: exact equality $H^p(\mathcal{C}^\bullet_{\mathrm{Villain}}) = H^p(T^2, \mathcal{A}\mathrm{ff}_{\Lambda^*})$ in all degrees $p = 0, 1, 2$, with $\mathrm{GSD} = \gcd(L_x, L_y)$.
- **Mapping-cone quasi-isomorphism** on $T^2(2,3), (2,4), (3,6), (4,4)$: chain map, $\wedge_1\iota_1 = 0$, $H(\mathcal{M}^\bullet) = H(\mathcal{C}^\bullet_{\mathrm{Villain}}) = H(\mathcal{A}\mathrm{ff}_{\Lambda^*})$, and contracting homotopy $s\bar D + \bar D s = I$.
- **7 slanted 2-tori** (including $(3,0),(1,-1)$; $(4,0),(1,-1)$; $(6,0),(1,-1)$; and non-coprime sublattices up to $(6,3),(0,6)$ with SNF $[3,12]$): exact match $H^2 = \mathbb{Z}^2 \oplus \mathbb{Z}_{d_1}$.
- **14 Klein bottles** ($s_y = 0$ and $s_y = 1$ for 7 $(L_x, L_y)$ pairs): exact match between Villain SNF and Fox-derivative group cohomology, confirming the half-lattice-spacing glide-axis shift cuts $\mathrm{GSD}$ from $4$ to $2$ on even $L_y$ (and turns $K(3,4)$'s $\mathbb{Z}_4$ into $\mathbb{Z}_2$, $K(4,4)$'s $H^1$ torsion from $\mathbb{Z}_2\oplus\mathbb{Z}_4$ into $\mathbb{Z}_8$).
- **5 3-tori $T^3$** ($(1,2,3), (2,2,2), (2,2,3), (2,3,3), (2,2,4)$): exact match in all 4 degrees $p = 0, 1, 2, 3$.
- **5 3D Bieberbach $G_2$ manifolds**: exact group-cohomology results (equality with the direct 3D discrete Villain complex follows from Theorem 3 and was independently verified by `ver-spin` on 6 $G_2$ cases including shifted screw axes).
- **4 full 2+1d spacetime lattices $S^1_2 \times T^2$**: exact Künneth match + gauge invariance and $\tau$-independence of $t = \sum(x n_y - y n_x) \bmod \gcd(L_x, L_y)$.
- **Explicit 9-patch good cover of $T^2$** for $(2,2), (2,3), (4,6), (6,9)$: all $2025$ quadruple overlaps verified for magnetic flux $Q_x = 1$, torsion class $m = 1, g$, and flat constant modes $A_{xx} = 2\pi/L_x$, $A_{xy} = 2\pi/g$.

Key verified outputs from `verification_curved_output.txt`:
- **Curvature classification (Theorem 1) in $d = 2, 3, 4$:** $\dim(\mathcal{Z}^2_{\mathrm{alg}}) = 2, 8, 20$, $\dim(\mathrm{Riem}) = 1, 6, 20$; $(h_1, h_2) = (1, 0)$ and $(1, \tfrac{1}{3})$ force $R_{ijkl} = 0$ ($\dim = 0$); traceless $h_1 = -(d-1)h_2$ gives $\dim = 1$ (constant sectional curvature, with $\mathcal{L}_{\mathrm{mag}} \equiv 0$ in $d = 2$); degenerate $(h_1, h_2) = (0, 1)$ forces Ricci-flat ($\dim = 0$ in $d = 2, 3$, $\dim = 10$ [Weyl tensor] in $d = 4$).
- **$d = 2$ CS-like variation:** $\epsilon^{ij}h^{kl}\nabla_k(\delta_\alpha F_{ijl}) = +\epsilon^{ij}\partial_i R\,\partial_j\alpha$ in general conformal coordinates (vanishing iff $R = \mathrm{const}$).
- **3D traceless scalar-charge complex on $S^3(r)$ and $\mathbb{H}^3(r)$:** all 5 ambient affine functions $\{1, X^0, X^1, X^2, X^3\}$ obey the Obata equation and $D_0 = 0$; $D_1 D_0 = 0$, $\mathrm{tr}(D_1 A) = 0$, $D_2 D_1 = 0$, and 1st-order $\nabla_j(D_1 A)^{ij} \neq 0$.
- **GLSS `arXiv:2209.10030` electric dipole shift `\label{2ddipA-elecgcd}`:** verified $\mathcal{B}_x, \mathcal{B}_y$ invariance and $t = m_{xy} \bmod \gcd(L_x, L_y)$ across 6 lattice sizes up to $(10, 15)$.
- **Hessian–Codazzi bundle ranks ($d = 2\text{--}6$):** $[1,3,2]$, $[1,6,8,3]$, $[1,10,20,15,4]$, $[1,15,40,45,24,5]$, $[1,21,70,105,84,35,6]$, all with alternating sum $0 = (d+1)\chi(T^d)$.
- **Spherical quotient eigenvalues ($L(p,1)$, $p = 2\text{--}5$):** verified $e^{2\pi i/p} \neq 1$, confirming $H^k(L(p,1), \mathbb{R}^4_{\mathrm{tw}}) = 0$ and hence $H^1(L(p,1), \mathcal{K}^{\mathrm{tf}}) = \mathbb{Z}_p$ via the long exact sequence.

Note on Lemma 1 sign check: an inline Python combinatorial check also confirmed $\wedge(d^\nabla E) = (p - 1)\,d\eta$ with ratio $+(p-1)$ for $p = 2, 3, 4, 5$.

Runtime: `verify_cohomology_and_gsd.py` runs in ~15–20 seconds and `verify_curved_and_complex.py` runs in ~28 seconds (single-threaded, RAM < 100 MB).
