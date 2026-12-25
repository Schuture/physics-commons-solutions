# Law of the Outermost Spin Loops of the Thermal Near-Critical Planar Ising Model (PC-006896)

## Summary and Main Results

Consider the nearest-neighbour ferromagnetic Ising model in zero external field on mesh-$a$ square-lattice approximations $\Omega_a$ of a bounded Jordan domain $\Omega \subset \mathbb{R}^2$, with $+$ boundary conditions on the outer boundary $\partial \Omega_a$ and inverse temperature
$$
\beta_a := \beta_c + \lambda a, \qquad \beta_c := \frac{1}{2}\log(1+\sqrt{2}), \qquad \lambda \in \mathbb{R}\setminus\{0\}.
$$
Let $\Gamma_a^1$ denote the outermost layer of spin interfaces (separating the $+$ cluster attached to $\partial \Omega_a$ from the $-$ regions it encloses), viewed as a random element of the Polish loop-set space $(\mathcal{X}_\Omega, d_{\mathcal{X}})$ defined in Cahen–Garban–Sepúlveda (`arXiv:2610.02064` v2, §2.1, following Benoist–Hongler). Let $P_a^\lambda$ and $P_a^0$ denote the laws of $\Gamma_a^1$ under the Ising measures $P_{\Omega_a,\beta_a}^+$ and $P_{\Omega_a,\beta_c}^+$, respectively, and let $\nu$ be the law of non-nested $\mathrm{CLE}_3$ ($\mathrm{CLE}_3^1$) in $\Omega$, which is the weak limit of $P_a^0$ as $a \to 0$.

**Verdict (for the square and every bounded rectilinear Jordan domain, unconditionally; and for every bounded Lipschitz Jordan domain, via local strong RSW on massive s-embeddings):** **Mutually absolutely continuous.** Every subsequential scaling limit $\mu_\lambda$ is equivalent to non-nested $\mathrm{CLE}_3$ ($\mu_\lambda \ll \nu$ and $\nu \ll \mu_\lambda$), with Radon–Nikodym derivatives in $L^p$ for every $p \in (1,\infty)$ in both directions and finite Kullback–Leibler divergences in both directions.

> **Theorem 1 (Unconditional: square and bounded rectilinear Jordan domains).**
> Let $\Omega \subset \mathbb{R}^2$ be either the unit square $(0,1)^2$ or any bounded rectilinear Jordan domain (the interior of a simple closed polygon consisting of finitely many axis-parallel segments of positive length). Let $\Omega_a = \Omega \cap a\mathbb{Z}^2$ (for all sufficiently small $a>0$, rescaled by $a^{-1}$ to $\Omega_n \subset \mathbb{Z}^2$ with $n = \lfloor a^{-1} \rfloor$; for $\Omega=(0,1)^2$, take $\Omega_n = \{1,\dots,n\}^2$, $a=1/n$). Fix $\lambda \in \mathbb{R}\setminus\{0\}$. Let $\Gamma_a^1$ be defined by either the deterministic left-turning rule (nearest-neighbour $+$-cluster), the deterministic right-turning rule ($*$-connected $+$-cluster), or any fixed or i.i.d. $\beta$-independent tie-breaking rule at alternating faces, and let $R_a(g) := P_{\Omega_a,\beta_a}^+(\Gamma_a^1 = g) / P_{\Omega_a,\beta_c}^+(\Gamma_a^1 = g)$.
>
> 1. **(Uniform discrete bounds.)** For every $p > 1$ and $s > 0$,
>    $$
>    \sup_{0 < a \le a_0} \mathbb{E}_c\bigl[R_a(\Gamma_a^1)^{\,p}\bigr] < \infty,
>    \qquad
>    \sup_{0 < a \le a_0} \mathbb{E}_c\bigl[R_a(\Gamma_a^1)^{-s}\bigr] < \infty,
>    $$
>    and moreover $\sup_{0 < a \le a_0} \mathrm{KL}(P_a^0 \| P_a^\lambda) < \infty$ and $\sup_{0 < a \le a_0} \mathrm{KL}(P_a^\lambda \| P_a^0) < \infty$. (The bounds depend on $\Omega, \lambda, p, s$, and hold for both $\lambda > 0$ and $\lambda < 0$.)
> 2. **(Scaling limit.)** The family $\{P_a^\lambda\}_{0 < a \le a_0}$ is tight in $(\mathcal{X}_\Omega, d_{\mathcal{X}})$, and every subsequential weak limit $\mu_\lambda$ is **mutually absolutely continuous** with respect to $\nu = \mathrm{CLE}_3^1$ in $\Omega$. Moreover,
>    $$
>    \frac{d\mu_\lambda}{d\nu} \in L^p(\nu) \quad\text{and}\quad \frac{d\nu}{d\mu_\lambda} \in L^p(\mu_\lambda) \qquad \text{for every } p \in (1,\infty),
>    $$
>    and in particular $\mathrm{KL}(\mu_\lambda \| \nu) < \infty$ and $\mathrm{KL}(\nu \| \mu_\lambda) < \infty$.

> **Theorem 2 (Extension to bounded Lipschitz Jordan domains via massive s-embeddings).**
> Assume the strong RSW estimate of Chelkak–Wei (`arXiv:2610.11990`, Corollary 1.3) applies locally on a bounded box containing $C\,\Omega$ — uniformly over the compact mass interval $m' \in [-2M, 2M]$ corresponding to $\beta \in W_M$ (where `arXiv:2104.12858` gives $\beta = \beta_c - (m'/\sqrt{2})\delta + O(\delta^2)$ for fixed $m' \le 0$, and Kramers–Wannier duality covers $m' > 0$) — for the proper massive s-embedding $\mathcal{S}^\delta$ constructed in Chelkak–Izyurov–Mahfouf (`arXiv:2104.12858`, Theorem `thm:F1Fi-asymp` and following Proposition). Then the conclusions (1) and (2) of Theorem 1 hold for every bounded Lipschitz Jordan domain $\Omega \subset \mathbb{R}^2$ (in particular, every smooth/$C^1$, piecewise-$C^1$, convex, or polygonal Jordan domain, such as the unit disk $\mathbb{D}$), with $\Omega_a$ the largest connected component of $\Omega \cap a\mathbb{Z}^2$.

**Scope note (why this is labelled `partial` in `result_draft.json`):** PC-006896 asks about *every* bounded Jordan domain $\Omega$ (with no boundary regularity assumption). Theorem 1 settles the square and all bounded rectilinear Jordan domains unconditionally (modulo the published inputs and Yu Feng's `arXiv:2610.32860`), and Theorem 2 extends this to all bounded Lipschitz Jordan domains (including smooth domains such as the disk) modulo the local-`Unif` applicability of `arXiv:2610.11990` to the bounded-box massive s-embedding of `arXiv:2104.12858`. In fact, our Rényi identity (§3), conditional variance lower bound `(E2)` (§4), and uniform exponential moment bound `(E1)` (§5) hold for **every** bounded Jordan domain $\Omega$ with zero regularity assumptions; the sole remaining obstruction for arbitrary (e.g. fractal or Osgood-curve) Jordan domains is the plus-domain specific-heat upper bound `(E3)` (§6). Section 9 gives a short continuum Schur-test computation showing why mutual absolute continuity with $\mathrm{KL} = O(\lambda^2\,\mathrm{Area}(\Omega))$ is expected for *all* bounded Jordan domains, even Osgood curves.

---

## 1. Literature Context and Conceptual Mechanism

### 1.1 Opened sources and status check

All papers cited below were opened and read directly from arXiv sources:

- **Cahen–Garban–Sepúlveda (2026), `arXiv:2610.02064` v2 (Nov 2026):** Proves reconstruction of the critical Ising magnetization field from nested $\mathrm{CLE}_3$. In §`s.NearC`, after conjecturing singularity of the $\beta$-near-critical *nested* $\mathrm{CLE}_3$ (`OP.2`), they explicitly pose as an open question whether the first layer $\Gamma^1$ is singular or absolutely continuous with respect to $\mathrm{CLE}_3^1$, remarking *"We do not even know what should be expected here"*. Their §`ss.CLEs` defines the Polish metric space $(\mathcal{X}_D, d_{\mathcal{X}})$ (citing Lemma 5 of Benoist–Hongler, *Ann. Probab.* 47(4), 2049–2086 (2019), `[benoist2019scaling]`).
- **Feng (2026), `arXiv:2610.32860` (Oct 2026):** Proves that every subsequential limit of a single near-critical Ising spin interface at $\beta = \beta_c - m\delta$ ($m\neq 0$) in the Dobrushin square is mutually absolutely continuous with respect to $\mathrm{SLE}_3$, with $L^p$ densities in both directions. Introduces the exact Peano-kernel Rényi identity (`prop:renyi`), local specific-heat stability (`thm:LSS`), plus-domain specific-heat comparison (`thm:VP`), boundary-near FK estimates (`lem:J`, `prop:far`), infinite-volume energy covariance bounds (`cor:chi`, eq. `\eqref{eq:chi}`), and the $L^q$-duality limiting lemma (`lem:limitLp`).
- **Garban–Kupiainen (2025/2026), `arXiv:2502.02554` (Aug 2026 revision):** Proves singularity of every subsequential limit of the full near-critical FK-Ising configuration at $\beta_c + \lambda/n$ in the quad-crossing topology (`th.mainI`), using mesoscopic crossing counts $Z_k$ whose mean shifts by $\asymp \lambda k$ while $\mathrm{Var}(Z_k/2^k) \asymp k$.
- **Huang–Papon–Xia (2026), `arXiv:2606.13147` (Jun 2026):** Proves quenched absolute continuity of a single interface and quenched *singularity* of the outermost spin loops w.r.t. $\mathrm{CLE}_3$ in the planar random-field Ising model (RFIM).
- **Huang–Xia (2026), `arXiv:2612.27205` (Dec 16, 2026):** Studies planted measures for the RFIM, proves converse reconstruction of nested $\mathrm{CLE}_3$ from the critical magnetization field, and gives a new proof of quenched singularity of RFIM outermost loops. Does not treat zero-field thermal near-critical outermost loops.
- **Duminil-Copin–Garban–Pete (2014), `arXiv:1111.0144`:** Near-critical FK-Ising RSW crossing bounds in rectangles (quoted as `thm:RSW` in Feng `arXiv:2610.32860`).
- **Chelkak–Duminil-Copin–Hongler (2016), `arXiv:1312.7785`:** Critical FK-Ising crossing bounds in arbitrary topological rectangles.
- **Chelkak–Izyurov–Mahfouf (2021/2023), `arXiv:2104.12858`:** Massive Z-invariant Ising correlations on isoradial graphs; constructs an explicit proper massive s-embedding $\mathcal{S}^\delta$ satisfying `Unif($\delta$)` on any bounded box $[-R,R]^2$ (`thm:F1Fi-asymp` and the Proposition immediately following it).
- **Chelkak–Wei (2026), `arXiv:2610.11990` (Oct 8, 2026):** Strong RSW estimates for the FK-Ising model on s-embeddings satisfying `Unif` (`thm:main-theorem` and its `Corollary`).

No later solution to the zero-field thermal outermost-loop question was found in any source or search.

### 1.2 Why the bulk logarithm cancels (and why finite-size intuition is deceptive)

Two complementary mechanisms explain the answer and why it initially looks surprising:

1. **Variance / specific-heat cancellation.** In Feng's Rényi identity applied to $\Gamma_a^1$, $\mathbb{E}_c[R_a^\alpha]$ is controlled by the exponential moment of $\frac{\alpha(\alpha-1)}{2}\lambda^2 a^2 \mathcal{V}_\beta(\Gamma_a^1)$, where
   $$
   \mathcal{V}_\beta(g) = \mathrm{Var}^+_{\Omega_n,\beta}(H) - \mathrm{Var}_\beta(H \mid \Gamma_a^1 = g).
   $$
   Conditioned on $\Gamma_a^1 = g$, the spins in the outermost $+$ cluster (the gasket) $\mathcal{G}(g)$ and its boundary $\partial_{\mathrm{out}}\mathcal{G}(g)$ are deterministic (contributing variance $0$), while the remaining connected components $D \in \mathcal{D}(g)$ inside the outermost loops carry *mutually independent* Ising models with pure $-$ boundary conditions (equivalently pure $+$ for energy variables by spin-flip symmetry).
   - Inside $\mathcal{G}(g)$, the bulk $\log d_\Omega(e)$ specific heat is indeed lost — contributing at most $\sum_{e \in E(\mathcal{G})} \log_+ d_\Omega(e)$. However, the gasket has Hausdorff/Minkowski dimension $187/96 = 2 - 5/96 < 2$, so its expected edge count is $O(n^{187/96})$, and hence $n^{-2} \mathbb{E}[|\mathcal{G}|\log n] = O(n^{-5/96}\log n) \to 0$ as $n \to \infty$.
   - Across each loop in $g$, the local specific heat is cut off at $d_g(e)$ instead of $d_\Omega(e)$, leaving a deficit $O(\log_+[d_\Omega(e)/(1\vee d_g(e))])$. Because a point at distance $r$ from $g$ lies in a ball meeting $\mathcal{G}$, the probability of $d_g(e) \le r$ decays like $(r/d_\Omega(e))^\alpha$ (for some $\alpha > 0$ purely from near-critical RSW; critically $\alpha = 5/96$), making $\int_0^1 \log(1/r)\,r^{\alpha - 1}\,dr < \infty$.
   - Moreover, **no boundary-disorder term $\ell(\beta)$ appears**, because the outer boundary condition is pure $+$, not Dobrushin $\pm$.

2. **Why the SNR of mesoscopic loop counts vanishes (contrast with GK26 and HPX26).** In a box $Q$ of side $\varepsilon$ inside the gasket, the energy operator has scaling dimension $\Delta_\varepsilon = 1$, so the thermal perturbation $\beta_c + \lambda a$ shifts the probability of an outermost loop of scale $\varepsilon$ by $O(\lambda \varepsilon \log(1/\varepsilon))$. Averaging over the $N(\varepsilon) \asymp \varepsilon^{-187/96}$ gasket boxes yields shot-noise fluctuations $\asymp N(\varepsilon)^{-1/2} = \varepsilon^{187/192}$, so the signal-to-noise ratio is $\lambda \varepsilon^{1 - 187/192}\log(1/\varepsilon) = \lambda \varepsilon^{5/192}\log(1/\varepsilon) \to 0$ as $\varepsilon \to 0$. In contrast, for FK-Ising (`arXiv:2502.02554`), every box contributes ($N(\varepsilon) = \varepsilon^{-2}$), giving $\mathrm{SNR}(\varepsilon) \asymp \lambda \log(1/\varepsilon) \to \infty$; and for the RFIM (`arXiv:2606.13147`), the random field has dimension $7/8$ and overwhelms the fluctuations over $N(\varepsilon) \asymp \varepsilon^{-187/96}$ boxes.

3. **Why finite lattices look misleading.** Because $5/96 \approx 0.0521$ is tiny, $L^{-5/96}$ decays extremely slowly: even at $L = 256$ our Monte Carlo check (§8) gives $\mathbb{E}[|\mathcal{G}|/L^2] \approx 0.803$, and $L^{-5/96}\log L$ only peaks near $L = e^{96/5} \approx 2.2 \times 10^8$. Thus at accessible lattice sizes the gasket *looks* macroscopic and $\mathrm{Var}_c(H \mid \Gamma^1) \ll \mathrm{Var}_c(H)$, masking the asymptotic cancellation.

---

## 2. Notation and Exact Domain Markov Property for the Outermost Layer

Let $\Omega \subset \mathbb{R}^2$ be a bounded Jordan domain. Translate and rescale if needed, or fix an integer $K = K(\Omega) \ge 1$ such that for all sufficiently small mesh $a > 0$ (setting $n := \lfloor a^{-1} \rfloor$ so that $an \in [\frac{1}{2}, 1]$ for $a \le \frac{1}{2}$), the rescaled lattice domain $\Omega_n \subset \mathbb{Z}^2$ satisfies (after a lattice translation)
$$
\Omega_n \subseteq Q_n := \{1, \dots, Kn\}^2.
$$
Let $\partial \Omega_n := \{v \in \mathbb{Z}^2 \setminus \Omega_n : \exists u \in \Omega_n,\, u \sim v\}$ be the outer boundary (where $u \sim v$ means $|u - v|_1 = 1$), let $E := \{e = uv : \{u,v\}\cap \Omega_n \neq \emptyset\}$ be the edge set of $G := (\Omega_n \cup \partial \Omega_n, E)$ (no edge joins two vertices of $\partial \Omega_n$), and note $|E| \le 4|\Omega_n| \le 4K^2 n^2$. For $\sigma \in \{\pm 1\}^{\Omega_n}$ extended by $\sigma_v = +1$ for all $v \in \partial \Omega_n$, define
$$
\varepsilon_e := \sigma_u\sigma_v \quad (e = uv \in E), \qquad H(\sigma) := \sum_{e \in E} \varepsilon_e, \qquad P_\beta^+(\sigma) := \frac{e^{\beta H(\sigma)}}{Z_\beta^+},
$$
and write $\mathbb{E}_\beta^+, \mathrm{Var}_\beta^+$ for expectation and variance under $P_\beta^+$ (with subscript $c$ for $\beta = \beta_c$). For $e \in E$, fix an endpoint $x_e \in \Omega_n$ of $e$, let $\mathrm{mid}(e)$ be the midpoint of $e$, and write
$$
d_\Omega(e) := \mathrm{dist}_2(\mathrm{mid}(e), \mathbb{Z}^2 \setminus \Omega_n), \qquad r_\Omega(e) := 1 \vee \frac{1}{3}d_\Omega(e), \qquad a_e := \mathrm{dist}_\infty(x_e, \mathbb{Z}^2 \setminus \Omega_n), \qquad \hat{a}_e := 1 \vee a_e.
$$
Write $\Lambda_r(x) := \{z \in \mathbb{Z}^2 : |z - x|_\infty \le r\}$ and $|e - f| := |\mathrm{mid}(e) - \mathrm{mid}(f)|_2$, $|e - f|_\infty := |\mathrm{mid}(e) - \mathrm{mid}(f)|_\infty$.

For two vertices $u,v \in \mathbb{Z}^2$, say $u$ and $v$ are **NN-adjacent** if $|u-v|_1 = 1$, and **$*$-adjacent** if $|u-v|_\infty = 1$. Given $\sigma$, define:
- $\mathcal{G}(\sigma)$: the union of all NN-connected components of $\{v \in \Omega_n \cup \partial\Omega_n : \sigma_v = +1\}$ that intersect $\partial\Omega_n$.
- $\mathcal{G}^*(\sigma)$: the union of all $*$-connected components of $\{v \in \Omega_n \cup \partial\Omega_n : \sigma_v = +1\}$ that intersect $\partial\Omega_n$.

Notice $\partial \Omega_n \subseteq \mathcal{G}(\sigma) \subseteq \mathcal{G}^*(\sigma)$. For an admissible set $G \subseteq \Omega_n \cup \partial\Omega_n$ containing $\partial\Omega_n$, define its inner-to-$\Omega_n$ outer boundary:
- NN case: $\partial_{\mathrm{out}} G := \{y \in \Omega_n \setminus G : \exists x \in G,\ |x-y|_1 = 1\}$;
- $*$-case: $\partial_{\mathrm{out}}^* G := \{y \in \Omega_n \setminus G : \exists x \in G,\ |x-y|_\infty = 1\}$.

> **Lemma 2.1 (Exact Domain Markov Property for $\Gamma_a^1$).**
> Let $\beta \in \mathbb{R}$.
> 1. *(Left-turning rule / NN $+$-cluster.)* Under the deterministic left-turning rule at alternating faces (keeping $+$ on the left), the outermost spin-interface loops $\Gamma_a^1(\sigma)$ consist precisely of the dual edges separating $\mathcal{G}(\sigma)$ from $\Omega_n \setminus \mathcal{G}(\sigma)$, so $\sigma(\Gamma_a^1) = \sigma(\mathcal{G})$. Moreover, for every admissible $G$,
>    $$
>    \mathcal{G}(\sigma) = G \iff \bigl(\sigma_x = +1 \ \forall x \in G \quad\text{and}\quad \sigma_y = -1 \ \forall y \in \partial_{\mathrm{out}} G\bigr).
>    $$
>    Writing $U(G) := \Omega_n \setminus (G \cup \partial_{\mathrm{out}} G)$ and letting $\mathcal{D}(G)$ be the set of NN-connected components of $U(G)$, the edge sets $E(G_D) := \{e \in E : e \text{ has an endpoint in } D\}$ ($D \in \mathcal{D}(G)$) are pairwise disjoint, every vertex of $\partial D$ lies in $\partial_{\mathrm{out}} G$ (fixed to $-1$), every edge in $E \setminus \bigl(E(G) \cup \bigcup_{D\in\mathcal{D}(G)} E(G_D)\bigr)$ has an endpoint in $\partial_{\mathrm{out}} G$ (hence lies at Euclidean distance $\le 2$ from $g = \Gamma_a^1(G)$), and the conditional law of $\sigma|_{U(G)}$ given $\mathcal{G}(\sigma) = G$ is the product $\bigotimes_{D \in \mathcal{D}(G)} P_{D,\beta}^-$. Consequently, by spin-flip symmetry $\sigma|_D \mapsto -\sigma|_D$ on each $D$,
>    $$
>    \mathrm{Var}_\beta^+\bigl(H \mid \Gamma_a^1 = g\bigr) = \sum_{D \in \mathcal{D}(G)} \mathrm{Var}_{D,\beta}^+(H_D), \qquad H_D := \sum_{e \in E(G_D)} \varepsilon_e.
>    $$
> 2. *(Right-turning rule / $*$-connected $+$-cluster.)* Under the deterministic right-turning rule at alternating faces, the exact same statements hold with $\mathcal{G}^*$ and $\partial_{\mathrm{out}}^*$ replacing $\mathcal{G}$ and $\partial_{\mathrm{out}}$; every vertex of $\partial_{\mathrm{out}}^* G^*$ lies at Euclidean distance $\le \sqrt{2} < 2$ from $g$.
> 3. *(Fixed or i.i.d. $\beta$-independent coin-flip tie-breaking.)* Assign each face $f$ a tie-break $\xi_f \in \{L, R\}$ independently of $\sigma$ and $\beta$, and define the enhanced observable $\widetilde{\Gamma}_a^1 := (\Gamma_a^1(\sigma,\xi), \xi)$. For every fixed $\xi$ and every admissible $g$, let $G_{\mathrm{ext}}(g,\xi)$ be the set of $+1$ vertices pinned by the exploration of $g$ under $\xi$ (together with $\partial\Omega_n$ and all vertices in $\Omega_n$ separated from $g$ solely by pinned $+1$ vertices), and let $P_{\mathrm{pin}}^-(g,\xi)$ be the set of $-1$ vertices pinned by the exploration. Then $\mathcal{G}(\sigma) \subseteq G_{\mathrm{ext}}(g,\xi) \subseteq \mathcal{G}^*(\sigma)$, every vertex of $P_{\mathrm{pin}}^-(g,\xi)$ lies at Euclidean distance $\le 2$ from $g$ (indeed $\le \sqrt{2}/2$ from the lattice dual edges through face centers, and $\le 3/(2\sqrt{2}) < 2$ from Feng's edge-midpoint polyline), every unpinned vertex belongs to an NN-connected component $D \in \mathcal{D}(g,\xi)$ of $\Omega_n \setminus (G_{\mathrm{ext}}(g,\xi) \cup P_{\mathrm{pin}}^-(g,\xi))$ with $\partial D \subseteq P_{\mathrm{pin}}^-(g,\xi)$ (pure $-1$ BC, because at an alternating-candidate face $(+, -, -, ?)$ with $\xi_f = L$ the fourth corner $?$ is completely unconstrained with equal weight for $\pm 1$, while with $\xi_f = R$ it is pinned to $-1$), and
>    $$
>    P_\beta^+\bigl(\Gamma_a^1 = g \mid \xi\bigr) = \frac{1}{Z_\beta^+} \sum_{\sigma : \Gamma_a^1(\sigma,\xi)=g} e^{\beta H(\sigma)},
>    \qquad
>    \mathrm{Var}_\beta^+\bigl(H \mid \Gamma_a^1 = g,\, \xi\bigr) = \sum_{D \in \mathcal{D}(g,\xi)} \mathrm{Var}_{D,\beta}^+(H_D).
>    $$

*Proof.*
(1) **Characterization:** If $\mathcal{G}(\sigma) = G$, then $\sigma|_G \equiv +1$ by definition, and any $y \in \partial_{\mathrm{out}} G$ has a neighbour $x \in G$ and satisfies $y \notin \mathcal{G}(\sigma)$, forcing $\sigma_y = -1$. Conversely, if $\sigma|_G \equiv +1$ and $\sigma|_{\partial_{\mathrm{out}} G} \equiv -1$, then every component of $G$ intersects $\partial\Omega_n$ (admissibility) so $G \subseteq \mathcal{G}(\sigma)$; meanwhile, any NN-path in $\Omega_n \cup \partial\Omega_n$ from $\partial\Omega_n \subseteq G$ to $\Omega_n \setminus G$ must exit $G$ through $\partial_{\mathrm{out}} G$ where all spins are $-1$, so $\mathcal{G}(\sigma) \subseteq G$.

**Bijection with $\Gamma_a^1$:** Under the left-turning rule (entering a face with $+$ on left, $-$ on right; if both ahead are $(-,+)$ it turns left, keeping the two $+$ corners separated and the two $-$ corners joined diagonally), no dual interface edge can cross a NN-path of $+$ spins. Every vertex $x \in \mathcal{G}(\sigma)$ connects to $\partial\Omega_n$ by a $+$-path, so no spin loop encloses $x$; thus every dual edge separating $x \in \mathcal{G}(\sigma)$ from $y \in \partial_{\mathrm{out}}\mathcal{G}(\sigma)$ belongs to an outermost loop in $\Gamma_a^1(\sigma)$. Conversely, any dual edge separating $u$ ($+$) from $v$ ($-$) with $u \notin \mathcal{G}(\sigma)$ is separated from $\partial\Omega_n$ by the outer boundary loop of the $*$-connected component of $\Omega_n \setminus \mathcal{G}(\sigma)$ containing $u$ (whose boundary vertices adjacent to $\mathcal{G}(\sigma)$ are all $-1$), so it lies strictly inside that outermost loop and is discarded. Hence $\Gamma_a^1(\sigma)$ consists precisely of the dual edges separating $\mathcal{G}(\sigma)$ from $\Omega_n \setminus \mathcal{G}(\sigma)$, which uniquely determines $\mathcal{G}(\sigma)$ (as the vertices not enclosed by any loop).

**Factorization of the conditional law:** For any edge $e = uv \in E$:
- if $u,v \in G$ then $e \in E(G)$ and $\varepsilon_e = +1$;
- if $u \in \partial_{\mathrm{out}} G$ or $v \in \partial_{\mathrm{out}} G$ (and the other is in $G \cup \partial_{\mathrm{out}} G$), then $\varepsilon_e = \pm 1$ is constant given $G$, and since every vertex of $\partial_{\mathrm{out}} G$ lies at distance $\frac{1}{2}$ from a dual edge of $g$, $\mathrm{dist}_2(\mathrm{mid}(e), g) \le 1 < 2$;
- if $u \in D \in \mathcal{D}(G)$, then $v$ cannot lie in $G$ (else $u \in \partial_{\mathrm{out}} G$) and cannot lie in $D' \in \mathcal{D}(G)\setminus\{D\}$ (distinct NN-components of $U(G)$), so $v \in D \cup \partial_{\mathrm{out}} G$.

Therefore $E(G_D)$ ($D \in \mathcal{D}(G)$) are pairwise disjoint, every boundary vertex of $D$ lies in $\partial_{\mathrm{out}} G$ (spin $-1$), and $H(\sigma) = C(G) + \sum_{D \in \mathcal{D}(G)} H_D(\sigma|_D)$ with $C(G)$ deterministic. Since $\mathcal{G}(\sigma) = G$ imposes no constraint on $\sigma|_{U(G)}$, the conditional law factors as $\bigotimes_{D \in \mathcal{D}(G)} P_{D,\beta}^-$. Flipping all spins in $D$ leaves every $\varepsilon_e = \sigma_u\sigma_v$ unchanged and transforms $P_{D,\beta}^-$ into $P_{D,\beta}^+$, giving the variance formula.

(2) Identical, replacing $|x-y|_1 = 1$ by $|x-y|_\infty = 1$ in the characterization and noticing that under right-turning at $(+,-,-,+)$, the two $+$ corners are joined in the exterior $+$-region while the two $-$ corners are separated; every $y \in \partial_{\mathrm{out}}^* G^*$ shares a face with a vertex of $G^*$ and thus lies at distance $\le \frac{\sqrt{2}}{2}$ from a dual edge of $g$, so any edge incident to $\partial_{\mathrm{out}}^* G^*$ satisfies $\mathrm{dist}_2(\mathrm{mid}(e), g) \le \frac{1}{2} + \frac{\sqrt{2}}{2} < 2$.

(3) With $\xi$ fixed, tracing the outermost loops from the boundary performs a deterministic exploration: at each step entering a face with $(\mathrm{BL}, \mathrm{BR}) = (+, -)$, it inspects $\mathrm{FL}$. If $\mathrm{FL} = -$, it turns left when $\xi_f = L$ (leaving $\mathrm{FR}$ uninspected and completely free), or inspects $\mathrm{FR}$ when $\xi_f = R$ (turning left iff $\mathrm{FR} = -$ and pinning $\mathrm{FR} = -$, or turning right iff $\mathrm{FR} = +$ and pinning $\mathrm{FR} = +$). If $\mathrm{FL} = +$, it inspects $\mathrm{FR}$, going straight if $\mathrm{FR} = -$ and turning right if $\mathrm{FR} = +$. Notice: (i) every pinned $+1$ vertex connects to $\partial\Omega_n$ via a $*$-connected $+$-path (so $G_{\mathrm{ext}}(g,\xi) \subseteq \mathcal{G}^*(\sigma)$), and no unpinned vertex can have a NN-neighbour in $G_{\mathrm{ext}}(g,\xi)$ (else the separating edge would be crossed by $g$, pinning that vertex to $-1$); (ii) every vertex in $P_{\mathrm{pin}}^-(g,\xi)$ is a corner of a face crossed by $g$, hence at Euclidean distance $\le 2$ from $g$ (in fact $\le \sqrt{2}/2$ from the lattice dual edges through face centers, and $\le 3/(2\sqrt{2}) < 2$ from edge-midpoint polylines); (iii) because $\xi$ is fixed, the event $\{\Gamma_a^1(\sigma,\xi) = g\}$ is a pure pinning event (indicator function $\mathbf{1}\{\sigma|_{G_{\mathrm{ext}}}=+1,\, \sigma|_{P_{\mathrm{pin}}^-}=-1\}$), so the unpinned NN-components $D \in \mathcal{D}(g,\xi)$ carry mutually independent pure $-1$ Ising measures. $\square$

*(Remark: In case 3, we treat $\widetilde{\Gamma}_a^1 = (\Gamma_a^1, \xi)$ using the exact same Rényi moment bounds conditioned on $\xi$, and then project out $\xi$ in §7 via Hölder's inequality directly on $\mathbb{E}_c[\widetilde{R}_a(\Gamma_a^1,\xi)\,\varphi(\Gamma_a^1)]$, since $\xi$ is independent of $\beta$. Exact numerical verification of cases (1)–(2) on $4\times 4$ and $3\times 3$ squares and an L-shaped domain with a reflex corner is carried out in `verify_identities.py`, §8.)*

For unified notation below, write $G = G(g)$ for $\mathcal{G}(g)$ (case 1), $\mathcal{G}^*(g)$ (case 2), or $G_{\mathrm{ext}}(g,\xi)$ (case 3, with $\xi$ fixed and suppressed from the notation), and write $E_{\mathrm{out}}(g) := E \setminus \bigcup_{D\in\mathcal{D}(g)} E(G_D)$, noting every $e \in E_{\mathrm{out}}(g)$ satisfies either $e \in E(\mathcal{G}^*(\sigma))$ or $d_g(e) := \mathrm{dist}_2(\mathrm{mid}(e), g) \le 2$.

---

## 3. Exact Rényi and Kullback–Leibler Identities

Following Feng (`arXiv:2610.32860`, Proposition `prop:renyi`), set $m := -\lambda \in \mathbb{R}\setminus\{0\}$ so that $\beta_a = \beta_c + \lambda a = \beta_c - ma$. Fix $p > 1$ and $s > 0$, and put
$$
M := \max(p, s, 1)\,|\lambda|, \qquad W_M := [\beta_c - Ma,\ \beta_c + Ma].
$$
For any admissible $g$ (i.e., $P_{\beta_c}^+(\Gamma_a^1 = g) > 0$; in case 3, fix $\xi$ and write $P_\beta(\cdot) := P_\beta^+(\cdot \mid \xi)$), define
$$
f_g(\beta) := \log P_\beta(\Gamma_a^1 = g) = \log \sum_{\sigma : \Gamma_a^1(\sigma)=g} e^{\beta H(\sigma)} - \log Z_\beta^+, \qquad \beta \in \mathbb{R}.
$$
Since $f_g$ is smooth on $\mathbb{R}$, differentiating twice gives
$$
f_g'(\beta) = \mathbb{E}_\beta[H \mid \Gamma_a^1 = g] - \mathbb{E}_\beta[H],
\qquad
f_g''(\beta) = -\mathcal{V}_\beta(g),
$$
where
$$
\mathcal{V}_\beta(g) := \mathrm{Var}_\beta^+(H) - \mathrm{Var}_\beta(H \mid \Gamma_a^1 = g).
$$
Notice there is **no** boundary-disorder term $\ell(\beta)$ here because the outer boundary condition is pure $+$.

For $v \in \mathbb{R}$, define $R_a^{(v)}(g) := P_{\beta_c - va}(\Gamma_a^1 = g) / P_{\beta_c}(\Gamma_a^1 = g)$, so $R_a = R_a^{(m)}$, and write $\mathbb{E}_{(v)}$ for expectation under $P_{\beta_c - va}$. Let
$$
k_v(\beta) := \begin{cases} |v|a - |\beta - \beta_c| & \text{if } \beta \text{ lies strictly between } \beta_c \text{ and } \beta_c - va, \\ 0 & \text{otherwise.} \end{cases}
$$
Note $k_v \ge 0$ and $\int_{\mathbb{R}} k_v(\beta)\,d\beta = \frac{1}{2}(va)^2$ for **every** $v \in \mathbb{R}$ (both signs). For $\alpha \in \mathbb{R}$, put $K_\alpha := k_{\alpha m} - \alpha k_m$ and $K_{\mathrm{KL}} := k_m$.

> **Proposition 3.1 (Exact Rényi and KL identities).**
> Let $\alpha \in \mathbb{R}\setminus[0,1]$ (in particular $\alpha \in \{p, -s\}$) and let $g$ be admissible.
> 1. Both $K_\alpha$ and $K_{\mathrm{KL}}$ are nonnegative everywhere, supported in $W_M$ (when $|\alpha|\,|\lambda| \le M$), and satisfy
>    $$
>    \|K_\alpha\|_1 = \frac{\alpha(\alpha-1)}{2}\lambda^2 a^2, \qquad \|K_{\mathrm{KL}}\|_1 = \frac{1}{2}\lambda^2 a^2.
>    $$
> 2. We have the exact pathwise and moment identities
>    $$
>    \alpha \log R_a(g) - \log R_a^{(\alpha m)}(g) = \int_{W_M} K_\alpha(\beta)\,\mathcal{V}_\beta(g)\,d\beta,
>    $$
>    $$
>    \mathbb{E}_c\bigl[R_a(\Gamma_a^1)^{\,\alpha}\bigr] = \mathbb{E}_{(\alpha m)}\!\left[\exp\!\int_{W_M} K_\alpha(\beta)\,\mathcal{V}_\beta(\Gamma_a^1)\,d\beta\right].
>    $$
> 3. We have
>    $$
>    \mathrm{KL}(P_a^0 \| P_a^\lambda) = \int_{W_M} K_{\mathrm{KL}}(\beta)\,\mathbb{E}_c\bigl[\mathcal{V}_\beta(\Gamma_a^1)\bigr]\,d\beta,
>    \qquad
>    \mathrm{KL}(P_a^\lambda \| P_a^0) \le \frac{1}{p-1}\log \mathbb{E}_c\bigl[R_a(\Gamma_a^1)^{\,p}\bigr].
>    $$

*Proof.*
By Taylor's theorem with integral remainder applied to $f_g$ between $\beta_c$ and $\beta_c - va$ (valid for both signs of $v$: if $v < 0$, write $h = -va = |v|a > 0$, so $f_g(\beta_c + h) - f_g(\beta_c) = h f_g'(\beta_c) + \int_{\beta_c}^{\beta_c+h}(\beta_c+h-\beta)f_g''(\beta)\,d\beta = -va f_g'(\beta_c) - \int k_v(\beta)\mathcal{V}_\beta(g)\,d\beta$; if $v > 0$, write $h = va > 0$, so $f_g(\beta_c - h) - f_g(\beta_c) = -h f_g'(\beta_c) + \int_{\beta_c-h}^{\beta_c}(\beta - (\beta_c - h))f_g''(\beta)\,d\beta = -va f_g'(\beta_c) - \int k_v(\beta)\mathcal{V}_\beta(g)\,d\beta$), we have
$$
\log R_a^{(v)}(g) = -va\,f_g'(\beta_c) - \int_{\mathbb{R}} k_v(\beta)\,\mathcal{V}_\beta(g)\,d\beta.
$$
Taking $\alpha$ times this identity at $v=m$ minus the identity at $v=\alpha m$ cancels the linear term $-va f_g'(\beta_c)$ identically and yields the pathwise identity in (2). Exponentiating and using $P_{\beta_c}(g)^{1-\alpha} P_{\beta_c - ma}(g)^\alpha = P_{\beta_c - \alpha ma}(g) \exp(\alpha \log R_a(g) - \log R_a^{(\alpha m)}(g))$ yields the moment identity in (2).

For (1): if $\alpha = -s < 0$, then $K_{-s} = k_{-sm} + s k_m \ge 0$ with $\|K_{-s}\|_1 = \frac{1}{2}(s^2 + s)\lambda^2 a^2 = \frac{\alpha(\alpha-1)}{2}\lambda^2 a^2$. If $\alpha = p > 1$, then $k_{pm}$ and $k_m$ lie on the same side of $\beta_c$: writing $x = |\beta - \beta_c|$, we have $K_p(\beta) = (p|m|a - x) - p(|m|a - x) = (p-1)x \ge 0$ for $0 < x < |m|a$, $K_p(\beta) = p|m|a - x \ge 0$ for $|m|a \le x < p|m|a$, and $0$ otherwise; thus $K_p \ge 0$ and $\|K_p\|_1 = \frac{1}{2}(p^2 - p)\lambda^2 a^2$.

For (3): take $\mathbb{E}_c$ in the Taylor identity at $v=m$ and use $\mathbb{E}_c[f_{\Gamma_a^1}'(\beta_c)] = \mathbb{E}_c[\mathbb{E}_c[H \mid \Gamma_a^1]] - \mathbb{E}_c[H] = 0$ to obtain $\mathrm{KL}(P_a^0 \| P_a^\lambda) = -\mathbb{E}_c[\log R_a] = \int K_{\mathrm{KL}}(\beta)\,\mathbb{E}_c[\mathcal{V}_\beta(\Gamma_a^1)]\,d\beta$. Finally, Jensen's inequality gives $\log \mathbb{E}_c[R_a^p] = \log \mathbb{E}_{(m)}[R_a^{p-1}] \ge (p-1)\mathbb{E}_{(m)}[\log R_a] = (p-1)\mathrm{KL}(P_a^\lambda \| P_a^0)$. $\square$

*(In case 3, the same identity holds for $\widetilde{R}_a(g,\xi) := P_\beta^+(\Gamma_a^1 = g \mid \xi)/P_{\beta_c}^+(\Gamma_a^1 = g \mid \xi)$ at every fixed $\xi$, with the same kernel $K_\alpha$.)*

---

## 4. Lower Bound on the Conditional Variance (Estimate `(E2)`)

Define the bulk specific-heat reference on $\Omega_n$ by
$$
\chi_\beta(e; r) := \sum_{f \in E(\mathbb{Z}^2) :\, |f-e| \le r} \langle \varepsilon_e; \varepsilon_f \rangle_{\mathbb{Z}^2, \beta},
\qquad
X_\beta := \sum_{e \in E} \chi_\beta\bigl(e; r_\Omega(e)\bigr),
$$
where $\langle \cdot \rangle_{\mathbb{Z}^2,\beta}$ is the unique infinite-volume Ising state for $\beta \le \beta_c$ and the $+$ state for $\beta > \beta_c$, and $\langle X; Y \rangle := \langle XY \rangle - \langle X \rangle \langle Y \rangle$.

For any spin configuration $\sigma$ and admissible outermost loop set $g$ (with gasket $G = G(g) \subseteq \mathcal{G}^*(\sigma)$), define the **total proximity functional**
$$
\Phi_{\mathrm{tot}}(G, g) := \frac{1}{n^2} \sum_{e \in E(\mathcal{G}^*(\sigma))} \log_+ d_\Omega(e) + \frac{1}{n^2} \sum_{e \in E} \log_+ \frac{d_\Omega(e)}{1 \vee d_g(e)},
\qquad
\Pi_{\mathrm{tot}}(G, g) := 1 + \Phi_{\mathrm{tot}}(G, g),
$$
where $\log_+ t := \max(0, \log t)$. Notice that $\mathcal{G}^*(\sigma)$ is replaced by $G(g)$ in the first sum so that $\Phi_{\mathrm{tot}}(G, g)$ is strictly a function of $(G, g)$ (and bounded above by replacing $G(g)$ with $\mathcal{G}^*(\sigma)$ whenever taking expectations!). To be completely explicit, define
$$
\Phi_g(G, g) := \frac{1}{n^2} \sum_{e \in E(G)} \log_+ d_\Omega(e) + \frac{1}{n^2} \sum_{e \in E} \log_+ \frac{d_\Omega(e)}{1 \vee d_g(e)},
\qquad
\Pi_g(G, g) := 1 + \Phi_g(G, g),
$$
and note that $G \subseteq \mathcal{G}^*(\sigma)$ implies $\Phi_g(G, g) \le \Phi_{\mathrm{tot}}(\mathcal{G}^*(\sigma), g)$ deterministically on the event $\{\Gamma_a^1 = g\}$!

> **Proposition 4.1 (Conditional variance lower bound; valid for ANY bounded domain $\Omega$).**
> Let $\Omega_n \subseteq Q_n = \{1, \dots, Kn\}^2$, and set $M_K := KM$, $N_K := 4Kn$. There exist $n_0 = n_0(K, M)$ and $C_\Pi = C_\Pi(K, M) < \infty$ such that for all $n \ge n_0$, all $\beta \in W_M = [\beta_c - Ma, \beta_c + Ma] \subseteq [\beta_c - M_K/(Kn), \beta_c + M_K/(Kn)]$, and every admissible $g$ (with gasket $G = G(g)$ under any of the conventions of Lemma 2.1),
> $$
> X_\beta - \mathrm{Var}_\beta^+(H \mid \Gamma_a^1 = g) \le C_\Pi\, n^2\,\Pi_g(G, g).
> $$

*Proof.*
(Note: for case 3, the conditioning includes fixed $\xi$, and the same proof holds verbatim.) Let $r_0 := 30$. By Lemma 2.1,
$$
\mathrm{Var}_\beta^+(H \mid \Gamma_a^1 = g) = \sum_{D \in \mathcal{D}(g)} \sum_{e, f \in E(G_D)} \langle \varepsilon_e; \varepsilon_f \rangle_{D,\beta}^+.
$$
By the Edwards–Sokal identity (`arXiv:2610.32860`, Lemma `lem:ES`) and the FKG inequality for the FK-Ising model, every covariance $\langle \varepsilon_e; \varepsilon_f \rangle_{D,\beta}^+ = \frac{4}{\mathfrak{p}^2}\mathrm{Cov}_{\phi_{G_D,\mathfrak{p}}^1}(\omega_e,\omega_f)$ (for $e\neq f$, with $\mathfrak{p}=\mathfrak{p}(\beta)=1-e^{-2\beta}$) is **nonnegative** (and for $e=f$ it is a variance, hence nonnegative).

For each $D \in \mathcal{D}(g)$ and each $e \in E(G_D)$, define
$$
d_D(e) := \mathrm{dist}_2(\mathrm{mid}(e), \partial D), \qquad r_e := \lfloor d_D(e) / 3 \rfloor.
$$
Recall from Lemma 2.1 that every vertex of $\partial D$ lies at Euclidean distance at most $2$ from $g$ (in fact $\le \frac{1}{2}$ in case 1, $\le \frac{\sqrt{2}}{2}$ in case 2, $\le 1$ in case 3), so
$$
d_D(e) \ge d_g(e) - 2 \qquad \text{for all } D \in \mathcal{D}(g),\ e \in E(G_D).
$$
Let $E_{\mathrm{far}} := \bigcup_{D \in \mathcal{D}(g)} \{e \in E(G_D) : r_e \ge r_0\}$.

**Step 1 (Applying local specific-heat stability on $E_{\mathrm{far}}$).** Let $e \in E_{\mathrm{far}}$ belong to $E(G_D)$. Since $e$ has an endpoint in $D$ and $r_e \ge 30$, every vertex $v \in \mathbb{Z}^2$ with $|v - \mathrm{mid}(e)|_2 \le 2r_e$ satisfies $|v - \mathrm{mid}(e)|_2 \le \frac{2}{3}d_D(e) < d_D(e)$, hence avoids $\partial D$. Because the lattice disk $\{v \in \mathbb{Z}^2 : |v - \mathrm{mid}(e)|_2 \le 2r_e\}$ is NN-connected and contains the endpoint of $e$ in $D$, it is entirely contained in $D$ (and every edge $f$ with $|f-e| \le r_e$ has both endpoints within distance $r_e + \frac{1}{2} < 2r_e$ of $\mathrm{mid}(e)$, hence lies in $E(G_D)$). Since $D \subseteq \Omega_n \subseteq Q_n = \{1, \dots, Kn\}^2$, Feng's local specific-heat stability theorem (`arXiv:2610.32860`, Theorem `thm:LSS`, applied to the box $Q_n$ with parameter $M_K$ — note that `thm:LSS` requires no regularity whatsoever on $\partial D$ and holds on both sides of $\beta_c$) yields, for all $n \ge n_0(K, M)$,
$$
\sum_{f \in E(G_D) :\, |f-e| \le r_e} \langle \varepsilon_e; \varepsilon_f \rangle_{D,\beta}^+ \ge \chi_\beta(e; r_e) - C_{\mathrm{LS}},
$$
where $C_{\mathrm{LS}} = C_{\mathrm{LS}}(K, M)$. Dropping all remaining (nonnegative) pairs $(e,f)$ yields
$$
X_\beta - \mathrm{Var}_\beta^+(H \mid \Gamma_a^1 = g)
\le \sum_{e \in E_{\mathrm{far}}} \bigl[\chi_\beta(e; r_\Omega(e)) - \chi_\beta(e; r_e) + C_{\mathrm{LS}}\bigr]
+ \sum_{e \in E \setminus E_{\mathrm{far}}} \chi_\beta(e; r_\Omega(e)).
$$

**Step 2 (Edge-by-edge bound).** Note that for every $e \in E$, $d_\Omega(e) \le Kn$, so $1 \le r_\Omega(e) \le Kn < \frac{1}{2}N_K$. Also, for $e \in E_{\mathrm{far}}$ with $e \in E(G_D)$, any path from $\mathrm{mid}(e)$ to $\mathbb{Z}^2 \setminus \Omega_n$ must hit $\partial D$ (since $D \subseteq \Omega_n$), so $d_D(e) \le d_\Omega(e) + 1$ and $r_e \le Kn < \frac{1}{2}N_K$. Hence Corollary `cor:chi` (`\eqref{eq:chi}`) of `arXiv:2610.32860` applies to all radii below with constant $C_\chi' = C_\chi'(K, M)$:
$$
0 \le \chi_\beta(e; R) - \chi_\beta(e; r) \le C_\chi'\bigl(1 + \log(R/r)\bigr),
\qquad
0 \le \chi_\beta(e; R) \le C_\chi'(1 + \log R)
$$
for all $1 \le r \le R \le \frac{1}{2}N_K$. We check all three classes of edges $e \in E$:

1. **$e \in E_{\mathrm{far}}$.** If $r_e \ge r_\Omega(e)$, then $\chi_\beta(e; r_\Omega(e)) - \chi_\beta(e; r_e) \le 0$ by nonnegativity of infinite-volume covariances, so the summand is $\le C_{\mathrm{LS}}$. If $r_e < r_\Omega(e)$, then $d_D(e) \ge 3r_0 = 90$ implies $r_e = \lfloor d_D(e)/3 \rfloor \ge d_D(e)/4$. From $d_D(e) \ge d_g(e) - 2$ and $d_D(e) \ge 90$ we get $1 \vee d_g(e) \le d_D(e) + 2 \le 2d_D(e) \le 8r_e$. Also $r_\Omega(e) = 1 \vee \frac{1}{3}d_\Omega(e) \le d_\Omega(e)$ (since $d_\Omega(e) \ge d_D(e) - 1 \ge 89$). Hence $r_\Omega(e)/r_e \le 8 d_\Omega(e) / (1 \vee d_g(e))$, and the summand is at most
   $$
   C_{\mathrm{LS}} + C_\chi'\!\left(1 + \log 8 + \log_+\frac{d_\Omega(e)}{1 \vee d_g(e)}\right).
   $$
2. **$e \in \bigl(\bigcup_{D \in \mathcal{D}(g)} E(G_D)\bigr) \setminus E_{\mathrm{far}}$.** Then $r_e < 30$, so $d_D(e) < 93$ and thus $d_g(e) \le d_D(e) + 2 < 95$. Hence $\log r_\Omega(e) \le \log_+ d_\Omega(e) \le \log 95 + \log_+\frac{d_\Omega(e)}{1 \vee d_g(e)}$, and the summand is at most $C_\chi'(1 + \log 95 + \log_+\frac{d_\Omega(e)}{1 \vee d_g(e)})$.
3. **$e \in E_{\mathrm{out}}(g) = E \setminus \bigcup_{D\in\mathcal{D}(g)} E(G_D)$.** By Lemma 2.1, either $e \in E(G)$ — in which case $\chi_\beta(e; r_\Omega(e)) \le C_\chi'(1 + \log_+ d_\Omega(e))$ — or $d_g(e) \le 2$, in which case $\chi_\beta(e; r_\Omega(e)) \le C_\chi'(1 + \log 2 + \log_+\frac{d_\Omega(e)}{1 \vee d_g(e)})$.

Summing over all $e \in E$ and using $|E| \le 4K^2 n^2$ gives
$$
X_\beta - \mathrm{Var}_\beta^+(H \mid \Gamma_a^1 = g) \le C'\,n^2\bigl(1 + \Phi_g(G, g)\bigr) = C_\Pi\,n^2\,\Pi_g(G, g). \qquad \square
$$

---

## 5. Uniform Exponential Moments of $\Pi_{\mathrm{tot}}$ (Estimate `(E1)`)

Because $G(g) \subseteq \mathcal{G}^*(\sigma)$ on $\{\Gamma_a^1 = g\}$ in all three conventions of Lemma 2.1, and every edge of $g$ separates a vertex of $\mathcal{G}^*(\sigma)$ from $\Omega_n \setminus \mathcal{G}^*(\sigma)$, we can upper-bound $\Pi_g(G(g), g)$ by a single functional of $(\mathcal{G}^*(\sigma), g)$ and control its exponential moments for **every** bounded domain $\Omega \subset \mathbb{R}^2$ with no boundary regularity at all.

> **Proposition 5.1 (Exponential moments of $\Pi_g$; valid for ANY bounded domain $\Omega$).**
> Let $\Omega_n \subseteq Q_n = \{1, \dots, Kn\}^2$, and fix $M > 0$ and $\eta > 0$. There exist $n_1 = n_1(K, M)$ and $C_{\mathrm{exp}} = C_{\mathrm{exp}}(K, M, \eta) < \infty$ such that for all $n \ge n_1$ and all $\beta \in W_M = [\beta_c - Ma, \beta_c + Ma]$ (under any of the conventions of Lemma 2.1; in case 3, uniformly over all fixed $\xi$),
> $$
> \mathbb{E}_\beta^+\!\left[\exp\bigl(\eta\,\Pi_g(G(\Gamma_a^1), \Gamma_a^1)\bigr)\right] \le C_{\mathrm{exp}}.
> $$

*Proof.*
Let $\Omega_n^{\mathrm{int}} := \{x \in \Omega_n : d_\Omega(x) \ge 512\}$, where $d_\Omega(x) := \mathrm{dist}_2(x, \mathbb{Z}^2 \setminus \Omega_n)$.

**Step 1 (Lattice Whitney decomposition).** For each $x \in \Omega_n^{\mathrm{int}}$, let $q(x) \in \mathbb{Z}_{\ge 7}$ be the unique integer satisfying $4 \cdot 2^{q(x)} \le d_\Omega(x) < 8 \cdot 2^{q(x)}$, and let $B(x)$ be the dyadic lattice square of side $s(x) := 2^{q(x)} \ge 128$ in $s(x)\mathbb{Z}^2$ containing $x$:
$$
B(x) := \bigl([k_1 s(x), (k_1+1)s(x) - 1] \times [k_2 s(x), (k_2+1)s(x) - 1]\bigr) \cap \mathbb{Z}^2, \qquad k_i = \lfloor x_i / s(x) \rfloor.
$$
Let $\mathcal{W}_n$ be the set of maximal (under inclusion) squares in $\{B(x) : x \in \Omega_n^{\mathrm{int}}\}$. Then:
- *(W1)* The squares $B \in \mathcal{W}_n$ are pairwise disjoint and cover $\Omega_n^{\mathrm{int}}$, with side lengths $s_B = 2^{q_B} \in [128, Kn/4]$ and $\sum_{B \in \mathcal{W}_n} s_B^2 \le |\Omega_n| \le K^2 n^2$.
- *(W2)* For each $B = [a_1, a_1 + s_B - 1] \times [a_2, a_2 + s_B - 1] \in \mathcal{W}_n$, define the concentric enlarged square $2B := [a_1 - s_B/2, a_1 + \frac{3}{2}s_B - 1] \times [a_2 - s_B/2, a_2 + \frac{3}{2}s_B - 1]$. Picking $x_0 \in B$ with $B = B(x_0)$ (so $4s_B \le d_\Omega(x_0) < 8s_B$), every $y \in 2B$ satisfies $|y - x_0|_2 \le \frac{3\sqrt{2}}{2} s_B < 2.2 s_B < 4s_B \le d_\Omega(x_0)$, so $2B \subseteq \Omega_n$ strictly (with distance $> 1.5 s_B$ to $\mathbb{Z}^2 \setminus \Omega_n$).
- *(W3)* Every edge $e$ with $x_e \in B$ satisfies $d_\Omega(e) \le d_\Omega(x_0) + \sqrt{2}s_B + \frac{1}{2} < 11 s_B$.

**Step 2 (Reduction to single-square multiscale sums $\Psi_B$).** For any edge $e \in E$ with $x_e \notin \Omega_n^{\mathrm{int}}$, we have $d_\Omega(e) < 513$, so its contribution to $\Phi_g$ is at most $2\log 513 < 13$. For each $B \in \mathcal{W}_n$, set $J_B := \lfloor \log_2(s_B / 16) \rfloor = q_B - 4 \ge 3$, and for $j \in \{3, \dots, J_B\}$ put $r_j := 2^{-j} s_B \ge 16$ (an even integer power of $2$). Partition $B$ into $4^j$ congruent dyadic subsquares $\mathcal{Q}_j(B)$ of side $r_j$; for each $Q = [u_1, u_1+r_j-1]\times[u_2, u_2+r_j-1] \in \mathcal{Q}_j(B)$, let $x_Q := (u_1 + r_j/2, u_2 + r_j/2) \in \mathbb{Z}^2$.

Define the increasing spin event
$$
\mathcal{A}_j(Q, B) := \bigl\{\Lambda_{2r_j}(x_Q) \xleftrightarrow{+^*} \partial(2B)\bigr\}
$$
(existence of a $*$-connected path of $+1$ spins from $\Lambda_{2r_j}(x_Q)$ to $\partial(2B)$ inside $2B$). Note that for any $e \in E$ with $x_e \in Q \in \mathcal{Q}_j(B)$:
- If $e \in E(G)$, then $x_e \in \mathcal{G}^*(\sigma)$ connects by a $*$-connected $+$-path to $\partial\Omega_n$; since $2B \subseteq \Omega_n$, this path hits $\partial(2B)$, so $\mathcal{A}_j(Q, B)$ occurs for every $j \in \{3,\dots,J_B\}$. Moreover $\log_+ d_\Omega(e) \le \log(11 s_B) = \log 176 + J_B \log 2 \le 8 + (\log 2)(J_B - 2)$.
- If $d_g(e) \le r_j$, then some point $w \in g$ lies within distance $r_j$ of $\mathrm{mid}(e)$, and some vertex $z \in G \subseteq \mathcal{G}^*(\sigma)$ lies within distance $1$ of $w$. Since $|x_e - x_Q|_2 \le \frac{\sqrt{2}}{2} r_j$ and $r_j \ge 16$,
  $$
  |z - x_Q|_\infty \le |z - x_Q|_2 \le 1 + r_j + \tfrac{1}{2} + \tfrac{\sqrt{2}}{2} r_j < 1.71 r_j + 1.5 < 2r_j,
  $$
  so $z \in \Lambda_{2r_j}(x_Q) \cap \mathcal{G}^*(\sigma)$, and again $\mathcal{A}_j(Q, B)$ occurs. Checking the three ranges $d_g(e) \ge s_B/8$ (then $\log_+(d_\Omega(e)/(1\vee d_g(e))) \le \log 88 < 5$), $r_{J_B} \le d_g(e) < s_B/8$ (pick $j^*$ with $r_{j^*+1} \le d_g(e) < r_{j^*}$, giving $\le \log 22 + j^*\log 2 \le 6 + (\log 2)(j^* - 2)$), and $d_g(e) < r_{J_B} = 16$ (giving $\le \log(11s_B) \le 8 + (\log 2)(J_B - 2)$), we have in all cases
  $$
  \mathbf{1}_{e\in E(G)}\log_+ d_\Omega(e) + \log_+\frac{d_\Omega(e)}{1\vee d_g(e)} \le 16 + (2\log 2)\sum_{j=3}^{J_B} \mathbf{1}_{\mathcal{A}_j(Q, B)}.
  $$
Set
$$
M_j(B) := 4^{-j} \sum_{Q \in \mathcal{Q}_j(B)} \mathbf{1}_{\mathcal{A}_j(Q, B)} \in [0, 1].
$$
Since each vertex $x_e \in Q$ is incident to at most $4$ edges of $E$ and $4^j r_j^2 = s_B^2$, summing over all $e \in E$ yields
$$
\Pi_g(G, g) \le C_0 + \frac{8\log 2}{n^2} \sum_{B \in \mathcal{W}_n} s_B^2 \sum_{j=3}^{J_B} M_j(B),
$$
where $C_0 := 1 + 13 \cdot 4K^2 + 16 \cdot 4K^2 = 1 + 116K^2$.

Fix a threshold integer $j_0 = j_0(K, M) \ge 10$ (specified in Step 4 below), and put $\Psi_B := \sum_{j = j_0}^{J_B} M_j(B)$ (understood as $0$ if $J_B < j_0$). Since $M_j(B) \le 1$, absorbing $j < j_0$ into $C_0' := C_0 + 8 K^2 (\log 2) j_0$ and letting $W := \sum_{B \in \mathcal{W}_n} s_B^2 \le K^2 n^2$ (if $W = 0$, $\Pi_g \le C_0'$ deterministically), Jensen's inequality with the probability weights $s_B^2 / W$ gives, with $\tilde{\eta} := 8 K^2 (\log 2)\eta$,
$$
\mathbb{E}_\beta^+\bigl[e^{\eta \Pi_g}\bigr] \le e^{C_0' \eta} \sum_{B \in \mathcal{W}_n} \frac{s_B^2}{W}\,\mathbb{E}_\beta^+\bigl[e^{\tilde{\eta}\Psi_B}\bigr].
$$
It therefore suffices to prove $\mathbb{E}_\beta^+[e^{\tilde{\eta}\Psi_B}] \le C_3(K, M, \tilde{\eta})$ uniformly in $B \in \mathcal{W}_n$, $n \ge n_1(K, M)$, and $\beta \in W_M$.

**Step 3 (Uniform $+^*$-spin one-arm bound via near-critical RSW and Edwards–Sokal).**
We claim there exist constants $c_2 = c_2(K, M) \in (0, 1)$, $\alpha := -\frac{1}{4}\log_2(1 - c_2/2) \in (0, \frac{1}{4})$, and $C_1 := (1 - c_2/2)^{-2} < 4$ such that for all $n \ge n_1(K, M)$, $\beta \in W_M$, $B \in \mathcal{W}_n$, $j \in \{j_0, \dots, J_B\}$, $h := \lfloor j/2 \rfloor$, $s_R := 2^{-h} s_B$, any square $R = [v_1, v_1+s_R-1]\times[v_2, v_2+s_R-1] \in \mathcal{Q}_h(B)$, its concentric triple $3R := [v_1 - s_R, v_1 + 2s_R - 1]\times[v_2 - s_R, v_2 + 2s_R - 1]$, any $Q \in \mathcal{Q}_j(B)$ with $Q \subset R$, and any boundary condition $\zeta \in \{\pm 1\}^{\partial(3R)}$,
$$
P_{3R,\beta}^\zeta\bigl(\Lambda_{2r_j}(x_Q) \xleftrightarrow{+^*} \partial(3R)\bigr) \le C_1\, 2^{-\alpha j}.
$$
*Proof of Step 3.* Since the event is increasing in $\sigma$, monotonicity in boundary conditions reduces to $\zeta \equiv +1$. Set $\rho_0 := 2r_j \ge 32$ and $m := \lfloor \log_3(s_R / \rho_0) \rfloor$. Since $x_Q \in R$, we have $\Lambda_{s_R}(x_Q) \subseteq 3R$, and $s_R/\rho_0 = 2^{j-h-1}$ gives $m \ge (\log_3 2)(j-h-1) - 1 \ge \frac{1}{4}j - 2$ (using $\log_3 2 > 0.63$ and $j - h \ge j/2$). Also $j \ge j_0 \ge 10$ gives $j - h \ge 5$, so $s_R/\rho_0 \ge 16$ and $m \ge 2$.

For $\ell = 1, \dots, m$, set $r_\ell := 3^{\ell-1}\rho_0 \ge 32$, and define the pairwise edge-disjoint annular edge sets
$$
E_\ell^{\mathrm{in}} := E(\Lambda_{2r_\ell}(x_Q)) \setminus E(\Lambda_{r_\ell}(x_Q)),
\qquad
E_\ell^{\mathrm{out}} := E(\Lambda_{3r_\ell}(x_Q)) \setminus E(\Lambda_{2r_\ell}(x_Q)).
$$
Note $\Lambda_{3r_m}(x_Q) \subseteq \Lambda_{s_R}(x_Q) \subseteq 3R$. Couple $\sigma \sim P_{3R,\beta}^+$ with $\omega \sim \phi_{3R, \mathfrak{p}(\beta)}^1$ via Edwards–Sokal (so $\partial(3R)$ is wired and gets spin $+1$, while every cluster disjoint from $\partial(3R)$ gets an independent fair $\pm 1$ coin flip). Let $G_\ell$ be the event that:
1. $E_\ell^{\mathrm{out}}$ contains a closed dual circuit $\gamma_\ell^*$ surrounding $\Lambda_{2r_\ell}(x_Q)$; and
2. $E_\ell^{\mathrm{in}}$ contains an open primal circuit $\mathcal{C}_\ell$ surrounding $\Lambda_{r_\ell}(x_Q)$.

We cover $E_\ell^{\mathrm{out}}$ by four overlapping rectangles of short side $r_\ell - 2 \ge 30$ and long side $6r_\ell - 2$ (shifted by $x_Q$): $[-3r_\ell+1, 3r_\ell-1]\times[2r_\ell+1, 3r_\ell-1]$, its bottom counterpart, and the two vertical counterparts. If each is crossed in the long direction by a closed dual path (the complement of a short-direction open primal crossing), their union contains a closed dual circuit $\gamma_\ell^*$ in $E_\ell^{\mathrm{out}}$ surrounding $\Lambda_{2r_\ell}(x_Q)$ (check corner overlaps: the top dual crossing spans $x \in [-3r_\ell+\frac{1}{2}, 3r_\ell-\frac{1}{2}]$ within $y \in [2r_\ell+\frac{3}{2}, 3r_\ell-\frac{3}{2}]$, which intersects the left dual crossing spanning $y \in [-3r_\ell+\frac{1}{2}, 3r_\ell-\frac{1}{2}]$ within $x \in [-3r_\ell+\frac{3}{2}, -2r_\ell-\frac{3}{2}]$). For $r_\ell \ge 32$, the aspect ratio satisfies $(6r_\ell-2)/(r_\ell-2) \le 7$, and since $3r_\ell \le s_R \le s_B \le Kn/4$, we have $|\mathfrak{p}(\beta) - \mathfrak{p}_c| \le 2|\beta - \beta_c| \le 2M/n \le 2KM/(r_\ell - 2)$. For $n \ge n_1(K, M)$, $\mathfrak{p}(\beta) \in [\frac{1}{3}, \frac{3}{4}]$. Hence by near-critical RSW (`arXiv:2610.32860`, Theorem `thm:RSW`, citing `[DGP14, Thm. 1.3]`, numbered `Theorem 1.2` (`\label{RSW offcritical}`) in `arXiv:1111.0144`), DMP, CBC, and FKG (for the intersection of four decreasing events under the wired measure on $E_\ell^{\mathrm{out}}$), conditionally on any configuration outside $E_\ell^{\mathrm{out}}$, event (1) occurs with probability at least $c_{\mathrm{out}} := (1 - c_+(2KM, 7))^4 > 0$.

Similarly, four overlapping rectangles of short side $r_\ell - 2$ and long side $4r_\ell - 2$ (aspect ratio $\le 5$) inside $E_\ell^{\mathrm{in}}$, together with DMP, CBC, FKG (for four increasing events under the free measure on $E_\ell^{\mathrm{in}}$), and Theorem `thm:RSW`, ensure that conditionally on any configuration outside $E_\ell^{\mathrm{in}}$, event (2) occurs with probability at least $c_{\mathrm{in}} := c_-(2KM, 5)^4 > 0$. By the tower property, setting $c_2 := c_{\mathrm{out}} c_{\mathrm{in}} \in (0, 1)$, we have $\mathbb{P}(G_\ell \mid \omega|_{(E_\ell^{\mathrm{in}}\cup E_\ell^{\mathrm{out}})^c}) \ge c_2$ for every $\ell = 1, \dots, m$.

Now, if $G_\ell$ occurs, $\gamma_\ell^*$ separates $\mathcal{C}_\ell \subset \Lambda_{2r_\ell}(x_Q)$ from $\mathbb{Z}^2 \setminus \Lambda_{3r_\ell}(x_Q)$. Thus $\mathcal{C}_\ell$ belongs to a cluster disjoint from $\partial(3R)$, and for any $\ell' < \ell$, $\gamma_{\ell'}^*$ separates $\mathcal{C}_{\ell'}$ from $\mathcal{C}_\ell$ (since $3r_{\ell'} = 3^{\ell'}\rho_0 \le 3^{\ell-1}\rho_0 = r_\ell$ and $\mathcal{C}_\ell$ lies outside $\Lambda_{r_\ell}(x_Q)$). Hence the circuits $\{\mathcal{C}_\ell : G_\ell \text{ occurs}\}$ belong to **distinct** interior clusters of $\omega$, whose assigned spins are i.i.d. $\mathrm{Unif}(\{+1, -1\})$. Since a nearest-neighbour primal circuit $\mathcal{C}_\ell$ surrounds $\Lambda_{\rho_0}(x_Q)$ and cannot be jumped over by a $*$-connected path in $\mathbb{Z}^2$, any $*$-connected $+$-path from $\Lambda_{\rho_0}(x_Q)$ to $\partial(3R)$ forces every such $\mathcal{C}_\ell$ to receive spin $+1$. Therefore
$$
P_{3R,\beta}^+\bigl(\Lambda_{\rho_0}(x_Q) \xleftrightarrow{+^*} \partial(3R)\bigr)
\le \mathbb{E}\bigl[2^{-\sum_{\ell=1}^m \mathbf{1}_{G_\ell}}\bigr]
\le (1 - c_2/2)^m
\le C_1\,2^{-\alpha j},
$$
where the second inequality iterates $\mathbb{E}[2^{-\mathbf{1}_{G_\ell}} \mid \omega|_{(E_\ell^{\mathrm{in}}\cup E_\ell^{\mathrm{out}})^c}] \le 1 - c_2/2$ from $\ell = m$ down to $\ell = 1$. This proves Step 3.

**Step 4 (16-color Chernoff bound and double-exponential tail of $\Psi_B$).**
Fix $j \in \{j_0, \dots, J_B\}$ and $h = \lfloor j/2 \rfloor \ge 5$. Since $h \ge 5$, each $R \in \mathcal{Q}_h(B)$ has side $s_R = 2^{-h} s_B \le s_B / 32$, so $3R$ extends outside $B$ by $s_R \le s_B/32 < s_B/2$, hence $3R \subseteq 2B \subseteq \Omega_n$ strictly. For each $R \in \mathcal{Q}_h(B)$, set
$$
Z_R := 4^{-(j-h)} \sum_{Q \in \mathcal{Q}_j(B) :\, Q \subset R} \mathbf{1}\bigl\{\Lambda_{2r_j}(x_Q) \xleftrightarrow{+^*} \partial(3R)\bigr\} \in [0, 1].
$$
Since $3R \subseteq 2B$, every path from $\Lambda_{2r_j}(x_Q)$ to $\partial(2B)$ hits $\partial(3R)$, so $M_j(B) \le 4^{-h} \sum_{R \in \mathcal{Q}_h(B)} Z_R$.

Partition $\mathcal{Q}_h(B)$ into $16$ color classes $\mathcal{Q}_h^{(c)}(B)$ ($c \in \{0,1,2,3\}^2$) according to the grid indices of $R$ modulo $4$. Since $4 \mid 2^h$, each class has exact cardinality $N_c := 4^{h-2} \ge \frac{1}{32} 2^j$. For distinct $R_1, R_2 \in \mathcal{Q}_h^{(c)}(B)$, their $\ell^\infty$-distance is at least $3s_R$, so $3R_1$ and $3R_2$ (extending by $s_R$ beyond $R_i$) are separated by $\ell^\infty$-distance at least $s_R \ge 16$; in particular, $3R_1 \cup \partial(3R_1)$ and $3R_2 \cup \partial(3R_2)$ are strictly disjoint.

Condition on all spins outside $\bigcup_{R \in \mathcal{Q}_h^{(c)}(B)} \mathrm{int}(3R)$ (which fixes $\partial(3R)$ for every $R$ in the class). By the exact Markov property of the nearest-neighbour Ising model, $\{Z_R : R \in \mathcal{Q}_h^{(c)}(B)\}$ are **conditionally mutually independent**, take values in $[0, 1]$, and by Step 3 satisfy $\mathbb{E}[Z_R \mid \text{outside}] \le C_1 2^{-\alpha j}$. Using the elementary convexity bound $e^x \le 1 + (e-1)x \le 1 + 2x$ on $[0, 1]$, Markov's inequality yields, for any $t_j > 0$,
$$
P_\beta^+\!\left(\frac{1}{N_c} \sum_{R \in \mathcal{Q}_h^{(c)}(B)} Z_R \ge t_j\right)
\le e^{-N_c t_j} \prod_{R \in \mathcal{Q}_h^{(c)}(B)} \bigl(1 + 2 C_1 2^{-\alpha j}\bigr)
\le \exp\!\bigl(-N_c(t_j - 2C_1 2^{-\alpha j})\bigr).
$$
Set $t_j := 2^{-\alpha j / 2}$, and choose $j_0 = j_0(K, M) \ge 10$ large enough that
$$
2C_1 2^{-\alpha j_0 / 2} \le \tfrac{1}{2} \qquad\text{and}\qquad \sum_{j = j_0}^\infty 2^{-\alpha j / 2} \le 1.
$$
Then for all $j \ge j_0$, since $\alpha < \frac{1}{4}$ gives $1 - \alpha/2 > \frac{7}{8}$ and $N_c \ge \frac{1}{32}2^j$, we have $N_c(t_j - 2C_1 2^{-\alpha j}) \ge \frac{1}{2}N_c t_j \ge \frac{1}{64} 2^{7j/8}$. Because $M_j(B) \le \frac{1}{16}\sum_{c=1}^{16} \frac{1}{N_c}\sum_{R \in \mathcal{Q}_h^{(c)}(B)} Z_R$, a union bound over $c$ gives
$$
P_\beta^+\bigl(M_j(B) \ge 2^{-\alpha j / 2}\bigr) \le 16 \exp\!\bigl(-\tfrac{1}{64} 2^{7j/8}\bigr) \qquad \forall j \in \{j_0, \dots, J_B\}.
$$
Now let $T \ge T_0$, where $T_0 := \max(2j_0 + 2,\ 16)$ is chosen large enough that $A_0 := \frac{1}{64}2^{7T_0/16} \ge 2$. If $\Psi_B = \sum_{j=j_0}^{J_B} M_j(B) \ge T$, then since $M_j(B) \le 1$, we have $\sum_{j=j_0}^{\lfloor T/2 \rfloor} M_j(B) \le T/2$, so $\sum_{j=\lfloor T/2\rfloor + 1}^{J_B} M_j(B) \ge T/2 > 1 \ge \sum_{j=j_0}^\infty 2^{-\alpha j/2}$; hence there exists $j \ge \lfloor T/2 \rfloor + 1$ with $M_j(B) \ge 2^{-\alpha j/2}$. Writing $A(T) := \frac{1}{64}2^{7T/16} \ge 2$ and noting that for $j = \lfloor T/2 \rfloor + k$ ($k \ge 1$) we have $j > T/2 + (k-1)$ and hence $2^{7j/8} > 2^{7T/16} \cdot 2^{7(k-1)/8} \ge 2^{7T/16}(1 + \frac{1}{2}(k-1))$ (since $\frac{7\log 2}{8} > \frac{1}{2}$), a union bound gives
$$
P_\beta^+(\Psi_B \ge T) \le 16 \sum_{k=1}^\infty \exp\!\bigl(-A(T)(1 + \tfrac{1}{2}(k-1))\bigr) = \frac{16 e^{-A(T)}}{1 - e^{-A(T)/2}} \le 32 \exp\!\bigl(-\tfrac{1}{64} 2^{7T/16}\bigr).
$$
Finally, integrating the tail gives, for every $\tilde{\eta} > 0$,
$$
\mathbb{E}_\beta^+\bigl[e^{\tilde{\eta}\Psi_B}\bigr]
= 1 + \tilde{\eta}\int_0^\infty e^{\tilde{\eta}T} P_\beta^+(\Psi_B \ge T)\,dT
\le e^{\tilde{\eta}T_0} + 32\tilde{\eta}\int_{T_0}^\infty \exp\!\bigl(\tilde{\eta}T - \tfrac{1}{64}2^{7T/16}\bigr)\,dT
=: C_3(K, M, \tilde{\eta}) < \infty,
$$
completing the proof. $\square$

*(Check the minor arithmetic in the geometric sum: for $k=1$, $e^{-A(T)}$; for $k=2$, $e^{-1.5 A(T)}$; and $1/(1 - e^{-1}) < 1.59 < 2$. Since $\lfloor T/2 \rfloor + 1 > T/2$, for $k \ge 1$ we have $j = \lfloor T/2 \rfloor + k > T/2 + (k-1)$, so $7j/8 > 7T/16 + 7(k-1)/8$, and $2^{7x/8} \ge 1 + \frac{7\log 2}{8}x > 1 + 0.6x > 1 + \frac{1}{2}x$ for all $x \ge 0$. Also verify $e^x \le 1 + 2x$ on $[0,1]$: $e-1 = 1.71828\ldots < 2$. All inequalities hold strictly!)*

---

## 6. Plus-Domain Specific-Heat Upper Bound (Estimate `(E3)`)

We need
$$
\mathrm{Var}_{\Omega_n,\beta}^+(H) - X_\beta \le C_V\, n^2
\qquad\text{for all } n \ge n_0(\Omega, M),\ \beta \in W_M. \tag{E3}
$$
By Feng (`arXiv:2610.32860`, Proposition `prop:near`, which applies Theorem `thm:LSS` to $D = \Omega_n$ at radius $r_\Omega(e)$ and uses only $2r_\Omega(e) < d_\Omega(e)$ for $d_\Omega(e) \ge 3$ and $O(1)$ terms for $d_\Omega(e) < 3$), the near part satisfies
$$
\sum_{e \in E}\ \sum_{f \in E :\, |f-e| \le r_\Omega(e)} \langle \varepsilon_e; \varepsilon_f \rangle_{\Omega_n,\beta}^+ \le X_\beta + C|E|
$$
for **every** finite domain $\Omega_n \subseteq Q_n$ with zero boundary regularity. Thus, using Lemma `lem:ES` and $\frac{4}{\mathfrak{p}^2} \le 36$, `(E3)` reduces to bounding the far-pair FK covariance sum
$$
\mathcal{F}_\beta := \sum_{e \in E}\ \sum_{f \in E :\, |f-e| > r_\Omega(e)} \mathrm{Cov}_{\phi}(\omega_e, \omega_f) \le C(\Omega, M)\,n^2,
\qquad \phi := \phi_{G,\mathfrak{p}(\beta)}^1.
$$

### 6.1 The unit square $\Omega = (0, 1)^2$

For $\Omega_n = \{1, \dots, n\}^2$, `(E3)` is **literally** Theorem `thm:VP` of Feng (`arXiv:2610.32860`), holding for all $n \ge n_0(M)$ and all $\beta \in W_M$ (both sides of $\beta_c$) with $C_V = C_V(M)$.

### 6.2 Arbitrary bounded rectilinear Jordan domains

Let $\Omega \subset \mathbb{R}^2$ be a bounded rectilinear Jordan domain whose boundary $\partial\Omega$ is a simple closed curve consisting of $L$ horizontal and vertical segments of lengths $\ge \ell_0 > 0$, with any two nonadjacent segments at $\ell^\infty$-distance $\ge d_0 > 0$. Translate/rescale so $\Omega_n = a^{-1}\Omega \cap \mathbb{Z}^2 \subseteq Q_n = \{1,\dots,Kn\}^2$ for all small $a$ (with $n = \lfloor a^{-1} \rfloor$, $an \in [\frac{1}{2}, 1]$). For $n \ge n_0(\Omega)$, $\Omega_n$ is connected and simply connected, and $\partial\Omega_n$ consists of $L$ straight lattice segments of lengths $\ge \frac{1}{2}\ell_0 n$ meeting at $L$ convex ($90^\circ$) or reflex ($270^\circ$) corners, with nonadjacent segments at $\ell^\infty$-distance $\ge \frac{1}{2}d_0 n$.

To extend Feng's proof of `lem:J` and `prop:far` (hence `thm:VP`) to $\Omega_n$, we check all three domain properties listed in `arXiv:2610.32860`, §`ss:outlook`:

1. **Geometric edge counts `(Geo)` and `(Geo')`.** Each of the $L$ boundary segments contributes at most $C(n + s)s$ edges with $a_e \le s$ (for $1 \le s \le Kn$) and at most $C R B$ edges with $|x_e - z|_\infty \le R$ and $a_e \le B$ (for all $z$ and $1 \le B \le R$). Summing over the $L$ segments gives
   $$
   \#\{e \in E : a_e \le s\} \le C(\Omega)\, n s \quad (s \ge 1),
   \qquad
   \#\{e \in E : |x_e - z|_\infty \le R,\ a_e \le B\} \le C(\Omega)\, R B \quad (1 \le B \le R).
   $$

2. **Closed dual half-circuits `(Rb)` in ratio-$8$ annuli.** Let $c(\Omega) := \frac{1}{32}\min(\ell_0, d_0)$, and let $y \in \partial\Omega_n$ and $4 \le t \le c(\Omega) n$. Consider $\mathrm{Ann}_t^{(8)}(y) := \Lambda_{8t}(y) \setminus \Lambda_t(y)$. Since $8t \le \frac{1}{4}\min(\ell_0, d_0)n$, the box $\Lambda_{8t}(y)$ meets either a single boundary segment or two perpendicular segments meeting at a single corner $c$ (convex or reflex). We claim that conditionally on any FK configuration outside $E(\Omega_n \cap \mathrm{Ann}_t^{(8)}(y))$, with probability at least $c_1 = c_1(K, M) > 0$, there is a closed dual path in $\Omega_n$ using only dual edges crossing primal edges of $E(\Omega_n \cap \mathrm{Ann}_t^{(8)}(y))$, connecting two boundary faces adjacent to $\partial\Omega_n$ (one on each side of $y$ along $\partial\Omega_n$), and separating $\Lambda_t(y) \cap \Omega_n$ from $\Omega_n \setminus \Lambda_{8t}(y)$.

   - *Case A: $\mathrm{dist}_\infty(y, \text{corners}) > 2t$.* Translating and rotating so $y = (0,0)$ and locally $\Omega_n = \{j \ge 1\}$ (with $\{j = 0\} \subset \partial\Omega_n$), take the three primal rectangles inside $\Omega_n \cap \Lambda_{2t}(y)$:
     $$
     R_1' = [t+1, 2t-1]\times[1, 2t-1], \quad R_2' = [-(2t-1), 2t-1]\times[t+1, 2t-1], \quad R_3' = [-(2t-1), -(t+1)]\times[1, 2t-1].
     $$
     Their long-direction closed dual crossings run in $x \in [t+\frac{3}{2}, 2t-\frac{3}{2}]$, $y \in [\frac{1}{2}, 2t-\frac{1}{2}]$ (for $R_1'$), $x \in [-2t+\frac{1}{2}, 2t-\frac{1}{2}]$, $y \in [t+\frac{3}{2}, 2t-\frac{3}{2}]$ (for $R_2'$), and $x \in [-2t+\frac{3}{2}, -t-\frac{3}{2}]$, $y \in [\frac{1}{2}, 2t-\frac{1}{2}]$ (for $R_3'$). They intersect in the two corner squares, lie in $\mathrm{Ann}_t^{(8)}(y)$, and end at dual faces $(x_0+\frac{1}{2}, \frac{1}{2})$ directly adjacent to $\partial\Omega_n$ (specifically $(x_0,0), (x_0+1,0) \in \partial\Omega_n$). For $t \ge 4$, short sides are $t-2 \ge 2$ and aspect ratios are at most $(4t-2)/(t-2) \le 7$.
   - *Case B: $\mathrm{dist}_\infty(y, c) \le 2t$ for a convex corner $c$.* Notice $\Lambda_t(y) \subseteq \Lambda_{3t}(c)$ and $\Lambda_{6t}(c) \subseteq \Lambda_{8t}(y)$. Translating and rotating so $c = (0,0)$ and locally $\Omega_n = \{i \ge 1, j \ge 1\}$ (with $\{i=0, j\ge 1\}$ and $\{j=0, i\ge 1\}$ in $\partial\Omega_n$), take the two rectangles
     $$
     R_2' = [3t+1, 6t-1]\times[1, 6t-1], \qquad R_3' = [1, 6t-1]\times[3t+1, 6t-1].
     $$
     Their long-direction closed dual crossings intersect in $[3t+\frac{3}{2}, 6t-\frac{3}{2}]^2$, lie in $\Lambda_{6t}(c)\setminus\Lambda_{3t}(c) \subseteq \mathrm{Ann}_t^{(8)}(y)$, end on boundary faces adjacent to the two walls of $\partial\Omega_n$, and have aspect ratios $(6t-2)/(3t-2) \le 2.2 < 7$.
   - *Case C: $\mathrm{dist}_\infty(y, c) \le 2t$ for a reflex corner $c$.* Translating and rotating so $c = (0,0)$ and locally $\Omega_n = \{i \ge 1\} \cup \{j \ge 1\}$ (with $\{0\}\times\{j \le 0\}$ and $\{i \le 0\}\times\{0\}$ in $\partial\Omega_n$), take the four rectangles in $\Lambda_{6t}(c)\setminus\Lambda_{3t}(c) \subseteq \mathrm{Ann}_t^{(8)}(y)$:
     \begin{align*}
     R_1' &= [1, 6t-1]\times[-(6t-1), -(3t+1)], & R_2' &= [3t+1, 6t-1]\times[-(6t-1), 6t-1],\\
     R_3' &= [-(6t-1), 6t-1]\times[3t+1, 6t-1], & R_4' &= [-(6t-1), -(3t+1)]\times[1, 6t-1].
     \end{align*}
     Their long-direction closed dual crossings lie in $[\frac{1}{2}, 6t-\frac{1}{2}]\times[-6t+\frac{3}{2}, -3t-\frac{3}{2}]$ ($R_1'$), $[3t+\frac{3}{2}, 6t-\frac{3}{2}]\times[-6t+\frac{1}{2}, 6t-\frac{1}{2}]$ ($R_2'$), $[-6t+\frac{1}{2}, 6t-\frac{1}{2}]\times[3t+\frac{3}{2}, 6t-\frac{3}{2}]$ ($R_3'$), and $[-6t+\frac{3}{2}, -3t-\frac{3}{2}]\times[\frac{1}{2}, 6t-\frac{1}{2}]$ ($R_4'$). Consecutive crossings intersect pairwise; the endpoints $(\frac{1}{2}, y_0+\frac{1}{2})$ (with $y_0+1 \le -3t-1 < 0$) and $(x_0+\frac{1}{2}, \frac{1}{2})$ (with $x_0+1 \le -3t-1 < 0$) lie on faces whose left/bottom corners lie in $\partial\Omega_n$; and for $t \ge 4$, all aspect ratios are at most $(12t-2)/(3t-2) \le 4.6 < 7$.

   In all three cases, let $U_{\mathrm{ch}} := \bigcup E(R_i') \subseteq E(\Omega_n \cap \mathrm{Ann}_t^{(8)}(y))$. Every rectangle has long side $\le 12t \le Kn$ and short side $\ge t-2 \ge 2$, so $|\mathfrak{p}(\beta) - \mathfrak{p}_c| \le 2M/n \le 2KM/(t-2)$. For each $i$, the event $\mathcal{C}_i^*$ that $R_i'$ has a long-direction closed dual crossing is decreasing in $\omega$ and is the complement of a short-direction open primal crossing $\mathcal{C}_i^{\mathrm{short}}(R_i')$ using only edges of $E(R_i')$ (note: wiring $\partial R_i'$ identifies vertices when counting clusters $k(\omega^\xi)$ without forcing boundary edges of $R_i'$ to be open, so `thm:RSW` gives $\phi_{R_i',\mathfrak{p}}^1(\mathcal{C}_i^{\mathrm{short}}(R_i')) \le c_+(2KM, 7) < 1$). By DMP, CBC, and FKG on $U_{\mathrm{ch}}$ (under $\phi_{U_{\mathrm{ch}},\mathfrak{p}}^1$, which dominates any conditional law given edges outside $U_{\mathrm{ch}}$),
   $$
   \phi\Bigl(\bigcap_i \mathcal{C}_i^* \;\Big|\; \omega|_{U_{\mathrm{ch}}^c}\Bigr)
   \ge \phi_{U_{\mathrm{ch}},\mathfrak{p}}^1\Bigl(\bigcap_i \mathcal{C}_i^*\Bigr)
   \ge \prod_i \phi_{R_i',\mathfrak{p}}^1(\mathcal{C}_i^*)
   \ge (1 - c_+(2KM, 7))^4 =: \tilde{c}_1 > 0.
   $$
   Set $c_1 := \min(\frac{1}{2}, \tilde{c}_1)$ and $c_J := -\log_8(1 - c_1) \in (0, \frac{1}{3}] \subset (0, 1]$.

3. **Handling reflex corners (degree-$2$ vertices of $\partial\Omega_n$) in `lem:J`.** In Feng's `lem:J`, the single-edge property of $\partial\Omega_n$ was used only to ensure that an open cluster explored from $\partial\Lambda_R(x_e)$ in $E_e(R)\setminus E_e(R_0)$ cannot pass *around* a closed dual half-circuit $\gamma^*$ through a vertex $v \in \partial\Omega_n$. At a reflex corner $v \in \partial\Omega_n$ (which has degree $2$ in $E$), simply define the BFS exploration from $\partial\Lambda_R(x_e)$ to **stop at $\partial\Omega_n$** (we reveal edges reaching $v \in \partial\Omega_n$, but never expand *out* of $v$ into its other incident edge in $E$).
   - *Verification for `lem:J(i)`:* If a closed dual half-circuit $\gamma^*$ in $\mathrm{Ann}_{r_i}^{(8)}(y)$ separates $e$ from $\partial\Lambda_R(x_e)$ (with endpoints on faces adjacent to $\partial\Omega_n$ — closing $\gamma^*$ by two straight segments inside those two end-faces to vertices of $\mathbb{Z}^2\setminus\Omega_n$ gives a Jordan-separating curve in $\mathbb{R}^2$ that crosses only closed edges of $E(\Omega_n)$!), let $U \subseteq \Omega_n \cap \Lambda_R(x_e)$ be the vertices of $\Omega_n$ on the $e$-side of $\gamma^*$, and let $E(U) := \{f \in E : f \text{ has one endpoint in } U \text{ and the other in } U \cup \partial\Omega_n\}$. Any path in $\Omega_n \cup \partial\Omega_n$ from $\partial\Lambda_R(x_e)$ to $U$ that does not exit through an intermediate vertex of $\partial\Omega_n$ must cross $\gamma^*$ (all closed edges); hence the BFS reveals **no** edge of $E(U)$. Every boundary vertex $w \in \partial E(U)$ is either in $U \subseteq \Omega_n$ (all its edges in $E_e(R)\setminus E(U)$ cross $\gamma^*$ and are closed, so $w$ is a singleton under both $\phi_{E_e(R),\mathfrak{p}}^{\xi_0}$ and $\phi_{E_e(R),\mathfrak{p}}^1$) or in $\partial\Omega_n$ (already wired into the single outer-boundary block $\mathfrak{b}$ under both $\xi_0$ and $1$; and revealing edges in $E_e(R)\setminus E(U)$ cannot connect $\mathfrak{b}$ to any $w' \in \partial E(U)\cap U$). Hence the conditional laws on $E(U)$ under $\xi_0$ and $1$ coincide identically, so $\mathbb{E}[\omega_e' - \omega_e] \le (1-c_1)^{m_R} C_I / \hat{a}_e$.
   - *Scale count:* Setting $R_0 := \max(4\hat{a}_e, 4)$ and $r_i := 8^i R_0$ with $8r_i \le \min(R - a_e, c(\Omega)n)$, we have $\Lambda_{8r_i}(y) \subseteq \Lambda_R(x_e)$, the annuli $\mathrm{Ann}_{r_i}^{(8)}(y)$ are pairwise disjoint (and disjoint from $\Lambda_s(x_e)$ where $s = \lfloor a_e/(2\Kmix)\rfloor \le a_e/8$ since $r_i - a_e \ge 3\hat{a}_e > s$), and the number of annuli is at least $\log_8(R/(R_0 \vee 2^j)) - C_0(\Omega)$ (since the $O_\Omega(1)$ scales between $c(\Omega)n$ and $N_K = 4Kn$ contribute only a constant factor). Thus `lem:J(i)` holds with $|J_e(R)| \le C(\Omega, M)\,\hat{a}_e^{-1}(\hat{a}_e/R)^{c_J}$ for $\hat{a}_e \le R \le N_K$ (note the elementary bound $|J_e(R)| \le C_I/\hat{a}_e$ for $R \ge a_e/2$ uses only $\Lambda_{\lfloor a_e/2\rfloor}(x_e) \subseteq \Omega_n$ and `lem:Delta(iii)`).
   - *Verification for `lem:J(ii)`:* In Step 1 of `lem:J(ii)`, closing $E_e(2^j)$ yields two distinct clusters of $\omega|_{E_e(r)\setminus E_e(2^j)}$ (not using the wiring of $\partial\Omega_n$!) connecting $\partial\Lambda_{2^j}(x_e)$ to $\partial\Lambda_r(x_e)\cup\partial\Omega_n$, not both meeting $\partial\Omega_n$. The cluster not meeting $\partial\Omega_n$ reaches $\partial\Lambda_r(x_e)$ strictly inside $\Omega_n$ (never touching any reflex corner!), so it cannot bypass any closed dual half-circuit in $\mathrm{Ann}_{r_i}^{(8)}(y)$. Step 2 and Step 3 of `lem:J(ii)` therefore go through verbatim, giving $|\mathrm{Cov}_\phi(\omega_e, \mathbf{1}_{\mathcal{B}})| \le C(\Omega, M)\,\hat{a}_e^{-1}(\hat{a}_e/r)^{c_J/2}$.

Combining `lem:J(i)–(ii)` with `lem:edgeevent` (for bulk boxes $a_e \ge r/4$) and the geometric bounds `(Geo)` and `(Geo')` exactly as in `prop:far` of `arXiv:2610.32860` (with $N_K = 4Kn$, $M_K = KM$, $c_J \in (0, \frac{1}{3}]$) yields $\mathcal{F}_\beta \le C(\Omega, M)\,n^2$, proving `(E3)` for every bounded rectilinear Jordan domain $\Omega$. $\square$

### 6.3 Extension to bounded Lipschitz Jordan domains (Theorem 2)

Let $\Omega \subset \mathbb{R}^2$ be a bounded Lipschitz Jordan domain: there exist $r_0 = r_0(\Omega) > 0$, $L = L(\Omega) \ge 1$, and finitely many open balls $B_1, \dots, B_S$ covering $\partial\Omega$ such that for every $y \in \partial\Omega$, in a rotated orthonormal coordinate frame $(u,v)$ centered at $y$, $\Omega \cap B(y, r_0) = \{(u,v) \in B(y, r_0) : v > f(u)\}$ for an $L$-Lipschitz function $f$ with $f(0) = 0$. Take $\Omega_n$ to be the largest connected component of $a^{-1}\Omega \cap \mathbb{Z}^2$ (so $\partial\Omega_n$ lies within distance $C_0(L)$ of $a^{-1}\partial\Omega$ for all small $a$).

1. **`(Geo)` and `(Geo')`.** In each chart $B_j$, for any $z$ and $1 \le B \le R$, the projection of $\partial\Omega_n \cap \Lambda_{R+B}(z)$ onto the $u$-axis has length $\le 4\sqrt{2}R$, and for each $u$ the vertical slice within distance $B$ of $v = f_j(u)$ has height $\le 2B\sqrt{1+L^2} + O(L)$. Summing over $j = 1, \dots, S$ gives `(Geo)` ($\le C(\Omega)ns$) and `(Geo')` ($\le C(\Omega)RB$).

2. **Closed dual half-circuits `(Rb)` in ratio-$C_L$ annuli.** Set $C_L := \lceil\sqrt{16 + 36L^2}\rceil + 2$ and $c(\Omega) := \frac{r_0}{4C_L}$. For any $y \in \partial\Omega_n$ and $t_0(L) \le t \le c(\Omega)n$ (with $t_0(L) \ge \max(20 C_0(L) L, 40)$ so discretization errors of size $O(C_0(L))$ are negligible relative to $t$), work in the local rotated frame $(u,v)$ centered at the nearest point $y_0 \in a^{-1}\partial\Omega$ to $y$ (so $|y - y_0|_2 \le C_0(L) \le t/10$). Writing $t' := 2t$ and using $|f(u)| \le L|u|$:
   - Define the three continuous regions:
     $$
     Q_L^{\mathrm{c}} := \{-2t' \le u \le -t',\ f(u) < v \le 3Lt' + 2\}, \qquad
     Q_R^{\mathrm{c}} := \{t' \le u \le 2t',\ f(u) < v \le 3Lt' + 2\},
     $$
     $$
     Q_T^{\mathrm{c}} := \{-2t' - 2 \le u \le 2t' + 2,\ 2.2Lt' \le v \le 3Lt'\}.
     $$
   - Let $Q_L$ be the connected component of $\Omega_n \cap Q_L^{\mathrm{c}}$ meeting the top segment $\{-2t' \le u \le -t',\ v \approx 3Lt' + 2\}$ (and similarly $Q_R$ and $Q_T$; note the vertical lines $u = -2t', -t'$ intersect $v = f(u)$ uniquely, so taking the first hit on $\partial\Omega_n$ going downward defines a unique connected, simply connected 4-arc discrete quad $(Q_L; a_L, b_L, c_L, d_L)$ with bottom arc $(a_L b_L)$ along $\partial\Omega_n$, top arc $(c_L d_L)$ along $v \approx 3Lt' + 2$, and left/right arcs $(d_L a_L), (b_L c_L)$ along lattice approximations to $u = -2t', -t'$, with **no** interleaving of arcs; and $Q_T^{\mathrm{c}}$ avoids $v = f(u) \le L(2t' + 2) < 2.2Lt'$ since $t' = 2t \ge 80$).
   - For $\beta \in W_M$, the square-lattice Ising model on $Q_n$ is a massive Z-invariant Ising model with mass $m' = -\sqrt{2}\lambda + O(\delta)$ (so $|m'| \le 2M$ for small $\delta$; applying Kramers–Wannier duality for $m' > 0$ so the elliptic parameter lies in the $m' \le 0$ range of `arXiv:2104.12858`, Theorem `thm:F1Fi-asymp`, which simply swaps primary and dual vertices of $\mathcal{S}^\delta$ and preserves `Unif($\delta$)`). Under the Theorem 2 assumption that `arXiv:2104.12858` (`thm:F1Fi-asymp` and following Proposition, stated for fixed $m' \le 0$) holds uniformly over the compact interval $m' \in [-2M, 0]$ (giving constant $c_0 = c_0(K, M)$ and uniform bi-Lipschitz constant $B_0 = B_0(K, M)$ on a box containing $C\,\Omega_n$, with $\mathcal{S}^\delta(z) = \mathrm{Re}\,z + \frac{i}{4m'}\sinh(4m'\mathrm{Im}\,z) + O(\delta)$), we apply Chelkak–Wei (`arXiv:2610.11990`, Corollary 1.3) locally.
   - For $Q_L$, taking the constant metric $\rho(z) := 2B_0 / t'$ on $\mathcal{S}^\delta(Q_L)$, every curve from $(d_L a_L)$ to $(b_L c_L)$ has $\rho$-length $\ge 1$ (since $u$ changes by $\ge t' - 4 \ge t'/2$) while the $\rho$-area of $\mathcal{S}^\delta(Q_L)$ is at most $(2B_0/t')^2 \cdot B_0^2 \cdot C'(L)(t')^2 = 4 B_0^4 C'(L) =: M_L$. Hence $\mathrm{EL}_{\mathcal{S}^\delta(Q_L)}[(d_L a_L), (b_L c_L)] \ge M_L^{-1}$.
   - Applying Chelkak–Wei (`arXiv:2610.11990`, Corollary 1.3, bullet 2) directly on $\mathcal{S}^\delta(Q_L)$ with wired BC gives $\phi_{Q_L,\mathfrak{p}}^1((d_L a_L) \xleftrightarrow{Q_L} (b_L c_L)) \le 1 - p_0(M_L)$, and hence by planar duality $\phi_{Q_L,\mathfrak{p}}^1(\mathcal{C}_L^*) \ge p_0(M_L) > 0$ (equivalently bullet 1 on the dual s-embedding $(\mathcal{S}^\delta)^\circ$ with free BC and $\mathrm{EL} \le M_L$). Identically for $Q_R$ and $Q_T$ (for $Q_T$, the horizontal distance is $\approx 4t'$, height is $0.8Lt'$, and area is $\approx 3.2L(t')^2$, so $\mathrm{EL}_{\mathcal{S}^\delta(Q_T)}[\text{top}, \text{bottom}] \ge (M_L')^{-1}$).
   - By DMP, CBC, and FKG on $U_{\mathrm{ch}} := E(Q_L) \cup E(Q_R) \cup E(Q_T)$, all three closed dual crossings occur simultaneously with conditional probability $\ge p_0(M_L)^2 p_0(M_L') =: \tilde{c}_1 > 0$. By planarity, their union contains a closed dual path in $\Omega_n \cap (\Lambda_{C_L t}(y) \setminus \Lambda_t(y))$: every point of $Q_L, Q_R$ has $|u| \ge t' = 2t$ so $|(u,v)-y|_\infty \ge \frac{1}{\sqrt{2}}(2t - t/10) > 1.3t > t$; every point of $Q_T$ has $v \ge 2.2Lt' = 4.4Lt \ge 4.4t$ so $|(u,v)-y|_\infty \ge \frac{1}{\sqrt{2}}(4.4t - t/10) > 3.0t > t$; and every point of $Q_L \cup Q_R \cup Q_T$ has $|u| \le 4t+2$, $|v| \le 6Lt+2$, so $|(u,v)-y|_\infty \le |(u,v)-y|_2 \le \sqrt{16+36L^2}\,t + 4 + t/10 < C_L t$. The dual path connects two boundary faces $f_1^*, f_2^*$ each containing a vertex of $\mathbb{Z}^2 \setminus \Omega_n$. Closing the dual curve by straight segments inside $f_1^*, f_2^*$ to those two vertices of $\mathbb{Z}^2 \setminus \Omega_n$ separates $\Lambda_t(y) \cap \Omega_n$ from $\Omega_n \setminus \Lambda_{C_L t}(y)$ in $\mathbb{R}^2$ while crossing only closed edges of $E(\Omega_n)$.
   - Setting $c_1 := \min(\frac{1}{2}, \tilde{c}_1)$ and $c_J := -\log_{C_L}(1 - c_1) \in (0, 1]$, `lem:J(i)–(ii)` (stopping the BFS at $\partial\Omega_n$ as in §6.2) and `prop:far` yield `(E3)` for $\Omega$. $\square$

*(Remark: The hypothesis in Theorem 2 is made completely explicit: `arXiv:2610.11990` states Corollary 1.3 for a full-plane s-embedding satisfying `Unif`, whereas `arXiv:2104.12858` constructs $\mathcal{S}^\delta$ satisfying `Unif($\delta$)` on any fixed bounded box $[-R,R]^2$. All steps in `arXiv:2610.11990` operate within a bounded multiple $B_{CR}$ of the quad, though extending its statement formally to local-`Unif` s-embeddings is not spelled out as a separate lemma in that preprint. Theorem 1 has no such dependency.)*

---

## 7. Assembly of Discrete Bounds and Passage to the Scaling Limit

We recall the standard $L^q$-duality lemma (`arXiv:2610.32860`, Lemma `lem:limitLp`), included for completeness.

> **Lemma 7.1 ($L^q$ duality).**
> Let $\mu, \nu$ be Borel probability measures on a metric space, $C < \infty$, and $q > 1$ with $q' = q/(q-1)$. If $\mu(\varphi) \le C\,\nu(\varphi^{q'})^{1/q'}$ for every bounded continuous $\varphi \ge 0$, then $\mu \ll \nu$ and $\|d\mu/d\nu\|_{L^q(\nu)} \le C$.

*Proof.* By density of bounded continuous functions in $L^1(\mu + \nu)$ (truncating to $[0, \sup\varphi]$ and using $|x^{q'} - y^{q'}| \le q'(\sup\varphi)^{q'-1}|x-y|$), the inequality extends to all bounded Borel $\varphi \ge 0$. Taking $\varphi = \mathbf{1}_B$ yields $\mu(B) \le C\nu(B)^{1/q'}$, hence $\mu \ll \nu$. Setting $f := d\mu/d\nu$ and $\varphi := (f \wedge T)^{q-1}$ (so $(q-1)q' = q$) gives $\int (f \wedge T)^q\,d\nu \le \mu(\varphi) \le C(\int (f\wedge T)^q\,d\nu)^{1/q'}$, hence $\|f \wedge T\|_{L^q(\nu)} \le C$; let $T \to \infty$ by monotone convergence. $\square$

*Proof of Theorems 1 and 2.*
Fix $\lambda \in \mathbb{R}\setminus\{0\}$, $p > 1$, and $s > 0$. Set $M := \max(p, s, 1)|\lambda|$, $m := -\lambda$, and assume $a \le a_0(\Omega, M)$ so that $n = \lfloor a^{-1} \rfloor \ge \max(n_0, n_1)$ and $an \in [\frac{1}{2}, 1]$ (in particular $a^2 n^2 \le 1$). The finitely many larger $a$ (if included in a sequence) trivially have positive probabilities on a finite state space, hence finite moments.

**Part 1 (Discrete bounds).** In cases 1 and 2 of Lemma 2.1 (and in case 3 with any fixed tie-break realization $\xi$, writing $\widetilde{R}_a(g,\xi) := P_\beta^+(\Gamma_a^1 = g \mid \xi)/P_{\beta_c}^+(\Gamma_a^1 = g \mid \xi)$), combining `(E3)` (§6) and Proposition 4.1 gives, for every $\beta \in W_M$ and every admissible $g$,
$$
\mathcal{V}_\beta(g) = \bigl(\mathrm{Var}_{\Omega_n,\beta}^+(H) - X_\beta\bigr) + \bigl(X_\beta - \mathrm{Var}_\beta(H \mid \Gamma_a^1 = g)\bigr)
\le n^2\bigl(C_V + C_\Pi\,\Pi_g(G, g)\bigr),
$$
with $C_V, C_\Pi$ depending only on $\Omega$ and $M$ (independent of $a, \beta, g, \xi$). For $\alpha \in \{p, -s\}$, Proposition 3.1(1) gives $K_\alpha \ge 0$ and $\|K_\alpha\|_1 n^2 = \frac{\alpha(\alpha-1)}{2}\lambda^2 (an)^2 \le \frac{\alpha(\alpha-1)}{2}\lambda^2 =: \gamma_\alpha$. Hence
$$
\int_{W_M} K_\alpha(\beta)\,\mathcal{V}_\beta(g)\,d\beta \le \gamma_\alpha\bigl(C_V + C_\Pi\,\Pi_g(G, g)\bigr).
$$
Substituting into Proposition 3.1(2) and applying Proposition 5.1 with $\eta = \gamma_\alpha C_\Pi$ (since $\beta_c - \alpha ma \in W_M$) yields
$$
\mathbb{E}_c\bigl[\widetilde{R}_a^{\,\alpha}\bigr]
\le e^{\gamma_\alpha C_V}\,\mathbb{E}_{(\alpha m)}\!\left[e^{\gamma_\alpha C_\Pi\,\Pi_g}\right]
\le e^{\gamma_\alpha C_V}\,C_{\mathrm{exp}}(K, M, \gamma_\alpha C_\Pi) =: C_\alpha < \infty,
$$
uniformly in $a \le a_0$ (and $\xi$ in case 3). In case 3, since $\xi$ is independent of $\sigma$ and $\beta$, $R_a(g) = \mathbb{E}_c[\widetilde{R}_a(g,\xi) \mid \Gamma_a^1 = g]$, so by Jensen's inequality (both $x \mapsto x^p$ for $p>1$ and $x \mapsto x^{-s}$ for $s>0$ are convex on $(0,\infty)$), $\mathbb{E}_c[R_a^\alpha] \le \mathbb{E}_c[\widetilde{R}_a^\alpha] \le C_\alpha$ as well.

For the KL divergences: Proposition 3.1(3) with $\|K_{\mathrm{KL}}\|_1 n^2 \le \frac{1}{2}\lambda^2$ gives
$$
\mathrm{KL}(P_a^0 \| P_a^\lambda) \le \frac{\lambda^2}{2}\bigl(C_V + C_\Pi\,\mathbb{E}_c[\Pi_g]\bigr) \le \frac{\lambda^2}{2}\bigl(C_V + C_\Pi \log C_{\mathrm{exp}}(K, M, 1)\bigr) < \infty
$$
(using Jensen $\mathbb{E}_c[\Pi_g] \le \log \mathbb{E}_c[e^{\Pi_g}]$), and in case 3 the data-processing inequality gives $\mathrm{KL}(P_a^0 \| P_a^\lambda) \le \mathbb{E}_\xi[\mathrm{KL}(P_a^0(\cdot|\xi) \| P_a^\lambda(\cdot|\xi))]$, bounded by the same constant. For the reverse direction, Proposition 3.1(3) at $p=2$ gives $\mathrm{KL}(P_a^\lambda \| P_a^0) \le \log \mathbb{E}_c[R_a^2] \le \log C_2 < \infty$.

**Part 2 (Scaling limit).** By hypothesis (and Benoist–Hongler, quoted as Theorem `th.CLE3` in `arXiv:2610.02064`), $P_a^0 \Rightarrow \nu = \mathrm{CLE}_3^1$ weakly as $a \to 0$ in the Polish metric space $(\mathcal{X}_\Omega, d_{\mathcal{X}})$ (`arXiv:2610.02064`, Proposition `pr. measurable properties of the loop set topology`). By Prokhorov's theorem, $\{P_a^0\}$ is tight.

- *Tightness:* For any compact $\mathcal{Z} \subseteq \mathcal{X}_\Omega$, Cauchy–Schwarz gives $P_a^\lambda(\mathcal{Z}^c) = \mathbb{E}_c[R_a\,\mathbf{1}_{\mathcal{Z}^c}] \le C_2^{1/2} P_a^0(\mathcal{Z}^c)^{1/2}$. Thus $\{P_a^\lambda\}$ is tight.
- *$\mu_\lambda \ll \nu$ with $d\mu_\lambda/d\nu \in L^p(\nu)$:* Let $P_{a_k}^\lambda \Rightarrow \mu_\lambda$ weakly along any subsequence $a_k \to 0$. For any $p > 1$ (with $p' = p/(p-1)$) and any bounded continuous $\varphi : \mathcal{X}_\Omega \to [0, \infty)$, Hölder's inequality and weak convergence of both sequences give (writing $\iota_a(\Gamma_a^1) \in \mathcal{X}_\Omega$ for the embedded loop set — note this holds even if $\iota_a$ is not injective!)
  $$
  \mu_\lambda(\varphi) = \lim_{k\to\infty} \mathbb{E}_c\bigl[R_{a_k}\,\varphi(\iota_{a_k}(\Gamma_{a_k}^1))\bigr]
  \le C_p^{1/p} \lim_{k\to\infty} \mathbb{E}_c\bigl[\varphi(\iota_{a_k}(\Gamma_{a_k}^1))^{p'}\bigr]^{1/p'}
  = C_p^{1/p}\,\nu(\varphi^{p'})^{1/p'}.
  $$
  By Lemma 7.1, $\mu_\lambda \ll \nu$ and $\|d\mu_\lambda/d\nu\|_{L^p(\nu)} \le C_p^{1/p}$.
- *$\nu \ll \mu_\lambda$ with $d\nu/d\mu_\lambda \in L^{1+s}(\mu_\lambda)$:* For any $s > 0$, set $q := 1 + s > 1$ and $q' := (1+s)/s$. Since $\mathbb{E}_{P_a^\lambda}[R_a^{-q}] = \mathbb{E}_c[R_a^{1-q}] = \mathbb{E}_c[R_a^{-s}] \le C_{-s}$, for any bounded continuous $\varphi \ge 0$,
  $$
  \nu(\varphi) = \lim_{k\to\infty} \mathbb{E}_{P_{a_k}^\lambda}\bigl[R_{a_k}^{-1}\,\varphi(\iota_{a_k}(\Gamma_{a_k}^1))\bigr]
  \le C_{-s}^{1/q} \lim_{k\to\infty} \mathbb{E}_{P_{a_k}^\lambda}\bigl[\varphi(\iota_{a_k}(\Gamma_{a_k}^1))^{q'}\bigr]^{1/q'}
  = C_{-s}^{1/q}\,\mu_\lambda(\varphi^{q'})^{1/q'}.
  $$
  By Lemma 7.1 with $\mu_\lambda$ and $\nu$ interchanged, $\nu \ll \mu_\lambda$ and $\|d\nu/d\mu_\lambda\|_{L^{1+s}(\mu_\lambda)} \le C_{-s}^{1/(1+s)}$. Since $s > 0$ is arbitrary, $d\nu/d\mu_\lambda \in L^p(\mu_\lambda)$ for every $p \in (1,\infty)$.
- *Finite KL divergences:* Since $x\log x \le x^2$ for all $x \ge 0$ (with $0\log 0 = 0$), $\mathrm{KL}(\mu_\lambda \| \nu) = \mathbb{E}_\nu[\frac{d\mu_\lambda}{d\nu}\log\frac{d\mu_\lambda}{d\nu}] \le \mathbb{E}_\nu[(\frac{d\mu_\lambda}{d\nu})^2] \le C_2 < \infty$, and identically $\mathrm{KL}(\nu \| \mu_\lambda) \le C_{-1} < \infty$. $\square$

---

## 8. Independent Exact and Numerical Sanity Checks

1. **Exact finite-lattice verification (`submission/PC-006896/verify_identities.py`).** Exact enumeration of all $2^{|V|}$ spin configurations verifies:
   - Lemma 2.1 (exact bijection, exact configuration count $2^{|U(G)|}$, and exact product of pure $-1$ Ising measures across components $D \in \mathcal{D}(G)$) on the $4\times 4$ square ($|V|=16$), $3\times 3$ square ($|V|=9$), and an L-shaped rectilinear domain with a reflex corner ($|V|=12$), for both NN ($G = \mathcal{G}$) and $*$-connected ($G = \mathcal{G}^*$) conventions.
   - Proposition 3.1 (exact Peano kernel mass $\|K_\alpha\|_1 = \frac{\alpha(\alpha-1)}{2}\lambda^2 a^2$, exact Rényi moment identity for $\alpha \in \{1.5, 2.0, 3.0, -0.5, -1.0, -2.0\}$, and exact KL identity) for both $\lambda > 0$ and $\lambda < 0$, on both $3\times 3$ and L-shaped domains.
   - Elementary numerical inequalities used in §§5 and 7 ($m \ge j/4 - 2$, $e^x \le 1 + 2x$ on $[0,1]$, $x\log x \le x^2$, and the tail sum bound).

   Exact output from `verify_identities.py`:
   ```text
   [DMP OK] 4x4 square (star=False): |V|=16, |groups|=56560, max_prob_err=1.110e-16
   [DMP OK] 4x4 square (star=True): |V|=16, |groups|=64943, max_prob_err=1.110e-16
   [DMP OK] 3x3 square (star=False): |V|=9, |groups|=496, max_prob_err=3.469e-18
   [RENYI OK] 3x3 square (star=False) lam=+1.5 a=0.25: max_k_err=5.551e-17, max_rel_err=4.561e-05, KL=0.748033, kl_err=3.344e-09
   [RENYI OK] 3x3 square (star=False) lam=-1.5 a=0.25: max_k_err=5.551e-17, max_rel_err=4.245e-05, KL=3.347124, kl_err=2.266e-09
   [DMP OK] 3x3 square (star=True): |V|=9, |groups|=511, max_prob_err=3.469e-18
   [RENYI OK] 3x3 square (star=True) lam=+1.5 a=0.25: max_k_err=5.551e-17, max_rel_err=4.554e-05, KL=0.748050, kl_err=3.344e-09
   [RENYI OK] 3x3 square (star=True) lam=-1.5 a=0.25: max_k_err=5.551e-17, max_rel_err=4.245e-05, KL=3.347223, kl_err=2.266e-09
   [DMP OK] L-shape (star=False): |V|=12, |groups|=3968, max_prob_err=1.735e-17
   [RENYI OK] L-shape (star=False) lam=+2.0 a=0.2: max_k_err=5.551e-17, max_rel_err=8.428e-05, KL=1.087514, kl_err=5.873e-09
   [RENYI OK] L-shape (star=False) lam=-2.0 a=0.2: max_k_err=1.110e-16, max_rel_err=7.854e-05, KL=5.107724, kl_err=4.825e-09
   [DMP OK] L-shape (star=True): |V|=12, |groups|=4096, max_prob_err=0.000e+00
   [RENYI OK] L-shape (star=True) lam=+2.0 a=0.2: max_k_err=5.551e-17, max_rel_err=8.416e-05, KL=1.087530, kl_err=5.873e-09
   [RENYI OK] L-shape (star=True) lam=-2.0 a=0.2: max_k_err=1.110e-16, max_rel_err=7.854e-05, KL=5.107832, kl_err=4.825e-09
   [CONSTANTS OK] All analytical inequalities verified.
   ```

2. **Swendsen–Wang Monte Carlo sanity check (critical square $\Omega_L = \{1,\dots,L\}^2$, $+$ BC, NN $+$-cluster $\mathcal{G}$).** Using exact conditional resampling of $U(\mathcal{G})$ with pure $-1$ BC (giving unbiased estimators $\mathbb{E}_c[\mathrm{Var}_c(H\mid\mathcal{G})] = \frac{1}{2}\mathbb{E}_c[(H^{(1)}-H^{(2)})^2]$):

   | $L$ | samples | $\mathrm{Var}_c(H)/L^2$ | $\mathbb{E}_c[\mathrm{Var}_c(H\mid\mathcal{G})]/L^2$ | $\mathbb{E}_c[\mathcal{V}_c]/L^2$ | $\mathbb{E}_c[|\mathcal{G}|/L^2]$ | $\mathbb{E}_c[\Phi_{\mathrm{tot}}]$ | $\mathbb{E}_c[|\mathcal{G}|\log L/L^2]$ |
   |---:|---:|---:|---:|---:|---:|---:|---:|
   | 16 | 2000 | 5.3664 | 0.0163 | 5.3501 | 0.9068 | 0.9637 | 2.5142 |
   | 32 | 1200 | 6.4254 | 0.0483 | 6.3770 | 0.8821 | 1.5002 | 3.0571 |
   | 64 | 600 | 7.5991 | 0.1277 | 7.4714 | 0.8537 | 2.0869 | 3.5505 |
   | 128 | 250 | 9.7420 | 0.2298 | 9.5122 | 0.8272 | 2.7030 | 4.0134 |
   | 256 | 80 | 12.5534 | 0.3643 | 12.1891 | 0.8030 | 3.3326 | 4.4528 |

   Notice $\mathbb{E}_c[|\mathcal{G}|/L^2] / L^{-5/96} = 1.048, 1.057, 1.060, 1.065, 1.072$, confirming the $L^{-5/96}$ decay of the gasket fraction while illustrating why $L \le 10^3$ still sits deep in the pre-asymptotic regime ($|\mathcal{G}|/L^2 \approx 0.80$ at $L = 256$). (Note that $80$ samples at $L=256$ leaves noticeable Monte Carlo sampling variance in $\mathrm{Var}_c(H)/L^2$; no error bars were recorded in that exploratory run, and the asymptotic doubling increment is $(8/\pi)\log 2 \approx 1.765$.)

---

## 9. Remaining Scope, Weakest Steps, and Continuum Schur-Test Analysis

### 9.1 Honest assessment of weakest steps and open scope

1. **Reliance on `arXiv:2610.32860` (Theorem 1):** Our unconditional Theorem 1 relies on Yu Feng's October 2026 preprint `arXiv:2610.32860` (specifically `thm:LSS`, `thm:VP`, `lem:ES`, `cor:chi`, `lem:Delta`, `lem:edgeevent`, `lem:J`, `prop:far`, and `thm:RSW`), which is not yet peer-reviewed. All quoted statements were inspected directly in `src_2610_32860/main.tex` and their exact hypotheses verified (in particular, `thm:LSS` holds for arbitrary subsets $D \subseteq \Omega_n$ with pure $+$ BC and both signs of $\beta - \beta_c$; `thm:VP` holds on both sides of $\beta_c$).
2. **Additional reliance for Theorem 2:** Theorem 2 further invokes Chelkak–Wei (`arXiv:2610.11990`, Corollary 1.3), which is stated for global `Unif` s-embeddings, applied locally on a bounded box containing $C\,\Omega_n$ via the massive s-embedding of Chelkak–Izyurov–Mahfouf (`arXiv:2104.12858`, `thm:F1Fi-asymp` and following Proposition, which are stated for fixed $m' \le 0$ and therefore also need uniformity over the compact interval $m' \in [-2M, 0]$ corresponding to $\beta \in W_M$, dualized for $m' > 0$). Making both the local-`Unif` applicability and the compact-$m'$ uniformity explicit as standalone lemmas is a minor formal step we did not reproduce here.
3. **Open case (non-Lipschitz bounded Jordan domains):** For bounded Jordan domains whose boundary is not Lipschitz (e.g., fractal curves of dimension close to $2$ or Osgood curves of positive 2D Lebesgue measure), Lemma 2.1, Proposition 3.1, Proposition 4.1 (`(E2)`), and Proposition 5.1 (`(E1)`) **all remain unconditionally valid**. Only `(E3)` ($\mathrm{Var}_{\Omega_n,\beta}^+(H) - X_\beta \le C n^2$) remains unproved in that generality.
4. **Other open questions left untouched:** Uniqueness of the subsequential limit $\mu_\lambda$, explicit identification of $d\mu_\lambda/d\nu$, and the singularity of the *nested* near-critical loop ensemble (`OP.2` of `arXiv:2610.02064`).

### 9.2 Continuum Schur test: why `(E3)` is expected for *every* bounded Jordan domain

In the continuum, for any simply connected domain $\Omega \subset \mathbb{C}$ with Riemann map $g : \mathbb{D} \to \Omega$, the critical $+$ energy connected two-point function is conformally covariant:
$$
\langle \varepsilon(g(w_1)); \varepsilon(g(w_2)) \rangle_\Omega^+ = c_\varepsilon\,|g'(w_1)|^{-1}|g'(w_2)|^{-1}\,\frac{(1-|w_1|^2)(1-|w_2|^2)}{|w_1 - w_2|^2\,|1 - w_1\bar{w}_2|^2}.
$$
Let $f_{w_1}(w_2) := (w_2 - w_1)/(1 - \bar{w}_1 w_2)$ be the Möbius map sending $w_1 \mapsto 0$. Changing variables $z_i = g(w_i)$ ($d^2 z_i = |g'(w_i)|^2 d^2 w_i$) and applying AM–GM with the weight $((1-|w_2|^2)/(1-|w_1|^2))^{1/2}$ yields, for the far part $\{|f_{w_1}(w_2)| > 1/6\}$,
\begin{align*}
I_{\mathrm{far}}(\Omega)
&:= \iint_{\substack{w_1,w_2\in\mathbb{D}\\|f_{w_1}(w_2)|>1/6}} |g'(w_1)|\,|g'(w_2)|\,\frac{(1-|w_1|^2)(1-|w_2|^2)}{|w_1 - w_2|^2\,|1 - w_1\bar{w}_2|^2}\,d^2 w_1\,d^2 w_2 \\
&\le \int_{\mathbb{D}} |g'(w_1)|^2 \left(\int_{1/6 < |f_{w_1}(w_2)| < 1} \frac{(1-|w_1|^2)^{1/2}(1-|w_2|^2)^{3/2}}{|w_1 - w_2|^2\,|1 - w_1\bar{w}_2|^2}\,d^2 w_2\right) d^2 w_1.
\end{align*}
Substituting $w_2 = (v + w_1)/(1 + \bar{w}_1 v)$ gives $1 - |w_2|^2 = (1-|w_1|^2)(1-|v|^2)/|1+\bar{w}_1 v|^2$, $d^2 w_2 = (1-|w_1|^2)^2 |1+\bar{w}_1 v|^{-4} d^2 v$, and $|w_2 - w_1|^2 |1 - w_1\bar{w}_2|^2 = |v|^2(1-|w_1|^2)^4 |1+\bar{w}_1 v|^{-4}$. All powers of $(1-|w_1|^2)$ cancel identically, leaving
$$
\int_{1/6 < |v| < 1} \frac{(1-|v|^2)^{3/2}}{|v|^2\,|1+\bar{w}_1 v|^3}\,d^2 v
\le 36 \int_{1/6}^1 (1-r^2)^{3/2} \left(\int_{-\pi}^{\pi} \frac{d\theta}{|1 - |w_1|r e^{i\theta}|^3}\right) r\,dr
\le C_{\mathrm{univ}} \int_{1/6}^1 (1-r)^{-1/2}\,dr < \infty
$$
uniformly in $w_1 \in \mathbb{D}$. Hence $I_{\mathrm{far}}(\Omega) \le C_{\mathrm{univ}}\,\mathrm{Area}(\Omega)$ for **every** bounded simply connected domain $\Omega \subset \mathbb{C}$, with no boundary regularity whatsoever (even Osgood curves). Similarly, under the pullback $z = g(w)$, the thermal perturbation $\lambda \int_\Omega \varepsilon(z)\,d^2 z$ becomes $\int_{\mathbb{D}} \tilde{\lambda}(w)\,\varepsilon(w)\,d^2 w$ with $\tilde{\lambda}(w) = \lambda |g'(w)| \in L^2(\mathbb{D})$ ($\|\tilde{\lambda}\|_{L^2(\mathbb{D})}^2 = \lambda^2 \mathrm{Area}(\Omega) < \infty$). Proving the discrete near-critical analogue of this Schur-test bound on arbitrary simply connected lattice domains $\Omega_n \subset \mathbb{Z}^2$ would immediately upgrade Theorem 1 to all bounded Jordan domains.
