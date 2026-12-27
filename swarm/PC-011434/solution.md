# Transfer operators and projective cones for dispersing billiards in dimension $d\ge3$

**PC-011434 · Revised partial result**

We treat **only the unweighted collision operator at $t=1$**. On the space in §5, Theorem 6.1 gives a conditional bound on the essential spectral radius strictly below one. With ordinary mixing of the collision measure it gives a spectral gap. Theorem 7.1 gives contraction for sufficiently long blocks near a mixing reference map, subject to additional uniform assumptions. The norm comparison is in §8.

The main new estimate is (5.6). It charges a cut due to an arbitrary test set $D$ to its perimeter **once**, after summing with the leaf Jacobians. Equation (5.7) handles the fact that the two preimages of $D$ in a comparison can differ. Neither estimate counts components of $D$.

These results require the graph and full-ball hypotheses **(A)** and **(G3+)** in §4 in addition to the table geometry **(G1)**. They include extension, overlap, matching and summability requirements. We have not deduced them from the former complexity assumptions or verified them on a billiard table. The numerical examples in §9 concern the geometry and finite samples only. The weighted part of the problem remains open here.

## 1. Relation to the problem and earlier work

[Demers and Liverani, Problem 8.12](https://arxiv.org/pdf/2606.10155#page=42) ask for transfer-operator spaces and cones in higher dimensions. The planar constructions of [Baladi and Demers](https://arxiv.org/abs/2009.10936) and [Demers and Liverani](https://arxiv.org/abs/2104.06947) motivate the tests along stable graphs and their comparison across graphs. The present question includes estimates for nonconstant thermodynamic weights. We address the reference operator and the sequential question conditionally.

In higher dimensions [Bálint, Chernov, Szász and Tóth, §3.1](https://www.numdam.org/article/AST_2003__286__119_0.pdf) describe curvature blow-up for second singularities. [Bálint and Tóth](https://doi.org/10.1007/s00023-008-0389-1) obtain statistical results by a different method under a complexity condition. [Nándori and Tóth, §1.2 and Table 1](https://arxiv.org/pdf/2612.15017) discuss the difficulty of checking sub-expansion complexity and give explicit tables satisfying the basic geometric requirements. We keep mixing separate from the estimates on the new space. In particular we do not infer mixing, bounded extension overlap, or matching of full graphs from finite itinerary counts.

## 2. Collision map and the weight

Let $m=d-1\ge2$. In a torus with disjoint smooth convex scatterers removed, write $q$ for the collision point, $v$ for the outgoing unit velocity, $n(q)$ for the normal into the free region and $c(q,v)=\langle v,n(q)\rangle$. The phase space $M$ has $c\ge0$. The next collision is the first forward hit followed by specular reflection. As usual, discard the grazing sets and their iterates when defining the dynamics almost everywhere. The invariant collision probability is
$$
 d\mu=\frac{c(q,v)}{\omega_m\,\operatorname{vol}_m(\partial Q)}
             \,d\operatorname{vol}_{\partial Q}(q)\,d\sigma(v),
 \qquad \omega_m=|B_1^m|.
$$
Indeed the flux of the unit-speed free flow through the boundary has density $c$ on the outgoing section, reflection preserves absolute flux, and orthogonal projection of a hemisphere onto the unit tangent ball has Jacobian $c$.

For densities relative to $\mu$, put $\mathcal L=\mathcal L_1$, $\mathcal L f=f\circ T^{-1}$. On a regular piece $V$ of a preimage of a cone-stable graph $W$ let $J_VT^n$ be the positive Jacobian between the induced leaf volume measures. Then
$$
 \int_W \mathcal L^n f\,\psi\,dm_W
   =\sum_V\int_V f\,(\psi\circ T^n)\,J_VT^n\,dm_V . \tag{2.1}
$$
All leaf integrals are restricted to the physical part in $M$. Section 4 specifies the pieces, including the null sets that may be discarded.

**Reason for the restriction.** For the previously proposed operator with weight $|J^sT|^{t-1}$, the factor at $y\in V$ would instead be
$$
 J_VT^n(y)\prod_{i=0}^{n-1}|J^sT(T^iy)|^{t-1}. \tag{2.2}
$$
Here $J^s$ uses the actual invariant stable bundle. Even writing (2.2) on an arbitrary graph requires suitable traces. Tangency to a stable cone does not identify its tangent planes with that bundle. Replacing (2.2) by $(J_VT^n)^t$ on these graphs was unjustified.

For a direct check, use the local stable and unstable coordinates of the linear example in §3.6. There $T(s,u)=(\lambda^{-1}s,\lambda u)$, $\lambda>1$. On $V=\{u=Hs\}$ the Euclidean area ratio is
$$
 J_VT=\lambda^{-m}
       \sqrt{\frac{\det(I+\lambda^4 H^\top H)}{\det(I+H^\top H)}}.
$$
Indeed the two parametrizations have derivatives $(I,H)$ and $(\lambda^{-1} I,\lambda H)$ in block-column notation. For any nonzero $H$ the displayed ratio exceeds the stable Jacobian $\lambda^{-m}$, even when $H$ is small enough for both graphs to lie in a prescribed open stable cone. Thus the distinction already occurs in smooth linear dynamics.

A size bound alone gives neither a Sobolev multiplier bound nor preservation of the completion in §5. We withdraw the weighted Lasota–Yorke, perturbation, spectral and measure conclusions. Every application of (2.1) below uses exponent one.

## 3. What can go wrong with a direct planar argument

The examples below have different scopes. The local optics and the model folds illustrate estimates one would need to check. The last example concerns a different dynamical system and a different norm.

### 3.1. Obstacles and components (O1)

**Example 3.1.** Put unit balls at $(1,0,1),(-1,0,2),(0,0,4),(0,0,-1)$ in $\mathbb R^3$. The minimum center distance is $\sqrt5>2$. Launch parallel vertical rays downwards from the lower cap of the third ball, with base $(x,y)$ near $(0,0)$. To reach the fourth with no intervening contact requires
$$
 (x-1)^2+y^2>1,\qquad (x+1)^2+y^2>1,
 \quad\text{or equivalently}\quad y^2>2|x|-x^2.
$$
The positive and negative $y$ portions cannot be joined inside a small disk satisfying this condition. Both hit the fourth ball with incidence cosine tending to one. This is a local visibility example. It cautions against counting connected components by counting target lifts. It does not specify a finite-horizon table or prove that these parallel rays belong to a prescribed class of invariant fronts.

**Lemma 3.2 (counting lifts).** For a fixed table as in (G1), a sufficiently short family of backward rays meets only a bounded number of possible first obstacle lifts. Given any fixed positive incidence threshold, at most one lift can be a first hit above the threshold, provided the family has sufficiently small diameter in phase space.

*Proof.* Work near a fixed lift of the starting point. Only finitely many copies meet the bounded flight region, by periodicity and finite horizon. Otherwise take families of diameter tending to zero with distinct first hits above the threshold. Pass to a common limiting ray, two fixed lifts and limiting hit times. These times are positive, are distinct by disjointness, and correspond to transverse entries by the positive threshold. The limiting ray passes through the interior of the earlier obstacle before the later time. All sufficiently close rays do so too, a contradiction. Compactness gives the assertion uniformly for this table. This argument says nothing about the number of components for the one lift. $\square$

### 3.2. A determinant estimate (O2)

**Lemma 3.3.** In the wavefront coordinates of [Bálint et al., §2](https://www.numdam.org/article/AST_2003__286__119_0.pdf), let $V:v^\perp\to T_q\partial Q$ be projection along $v$, with $c=\langle v,n\rangle>0$. Its singular values are $c^{-1},1,\ldots,1$, by projecting back orthogonally onto $v^\perp$. For a symmetric $B^-\succeq0$, shape operator $\mathcal K\succeq K_* I$ and $\tau\ge\tau_*>0$, set $B^+=B^-+2cV^*\mathcal K V$. Then
$$
 \det(I+\tau B^+)\ge (1+2\tau_*K_*/c)(1+2\tau_*K_*c)^{m-1},
 \qquad \frac{|\det V|}{\det(I+\tau B^+)}\le\frac1{c+2\tau_*K_*}.
$$
This follows by monotonicity of the determinant on positive definite matrices applied to $I+2\tau_*K_*cV^*V$. This algebraic cancellation gives no comparison between an invariant-bundle weight and a graph Jacobian.

### 3.3. Compactness of domains (O3)

**Example 3.4.** In the unit square unite a bottom band of height $1/100$ with the left halves of the $2^j$ equal vertical columns, taking the interior of the union of closed rectangles. These connected combs have perimeter tending to infinity. For different $j$ the indicators differ on area $(99/100)/2$ by the dyadic subdivision above the band. Connectedness alone gives no $L^1$ precompactness. This motivates the perimeter bound in the weak and transverse tests.

### 3.4. Oscillating pullbacks (O4)

**Example 3.5.** For the model $F(u,y)=(u^2/2,y)$, take the layer $a=(k+1)^{-2}<u<b=k^{-2}$, $0<y<1$. Over $y$ draw a triangular wave making $k^5$ up-down cycles, between $a^2/2$ and $b^2/2$. Take $D$ below the wave in the unit square. Its graph has length
$$
 L_k=\sqrt{1+[k^5(b^2-a^2)]^2}\le\sqrt{17}.
$$
The remaining boundary has bounded length. The inverse graph has total variation $V_k=2k^5(b-a)$ in the $u$ coordinate, so its length $L'_k$ obeys
$$
 V_k\le L'_k\le 1+V_k,\qquad V_k\sim 4k^2,\qquad
 (\sup J_F)L'_k\le b(1+V_k)\le 5. \tag{3.1}
$$
The last two upper bounds follow from the mean value theorem for $x^{-4}$ and $x^{-2}$. The graph length can therefore grow even though both the target perimeter and the **Jacobian-weighted** inverse length stay bounded. This is the $q=2$ version of the $k^q$ effect. Taking products with a fixed box gives the same growth in higher leaf dimension. Section 5 proves a summed estimate for general domains, including the cuts made by the original partition.

### 3.5. Subdivision near grazing (O5)

For the same fold with layer endpoints $(k+1)^{-q},k^{-q}$, $q>1$, inverse lengths are of order $k^{-q-1}$. At target scale $\delta$ the elementary subdivision cost at exponent one is of order
$$
 \sum_{k\gtrsim\delta^{-1/(2q)}}(1+\delta^{-1}k^{-q-1})k^{-q}
 \asymp \delta^{(q-1)/(2q)}+1 .
$$
This follows by comparison with the corresponding integrals. One cannot discard the second term as a small error. Section 4 accounts for all layers in its sums, including arbitrarily small Jacobians.

### 3.6. The volume penalty (O6)

**Example 3.6.** For $M$ disjoint balls of radius $r=\delta M^{-1/(m-1)}$ in $B_\delta^m$, total perimeter is $m\omega_m\delta^{m-1}$ while total volume is $\omega_m\delta^m M^{-1/(m-1)}$. Such balls fit on a grid for large $M$. A test allowance proportional to inverse volume to the power $1/p$ can thus become arbitrarily large with fixed perimeter. The separate [product Anosov example](ANOSOV.md) explains the spectral obstruction for a precisely specified version of that norm. Our strong stable test uses the entire ball with no such volume penalty.

## 4. Precise hypotheses

**(G1) Table.** Let $Q=\mathbb T^d\setminus\bigcup_i\operatorname{int} B_i$ with finitely many scatterers whose lifts are pairwise disjoint compact strictly convex bodies with $C^3$ boundaries. Assume no corners, principal curvatures in $[K_*,K_*^{-1}]$, bounded $C^3$ charts and regular flight lengths in $[\tau_*,\tau_*^{-1}]$ for positive $K_*,\tau_*$. We use the collision dynamics and probability of §2.

**Parameters.** Fix
$$
 2\le p<\infty,\quad 0<\beta<1/p,\quad
 \beta<\beta'<\alpha\le 1/3,\quad 0<\xi\le1,\qquad
 0<\gamma\le \xi\min\{\alpha-\beta',\,1/p-\beta\}.
 \tag{4.1}
$$
For example $(p,\beta,\beta',\alpha,\xi,\gamma)=(4,1/5,1/4,1/3,4/5,1/25)$ works. Write $1/p'=1-1/p$. All perimeters are **total** Euclidean perimeters of sets in base coordinates, extending their indicators by zero. Use
$$
 v(E)=|E|/\delta^m,\qquad P(E)=\operatorname{Per}(E)/\delta^{m-1},
 \qquad C_P\ge\max\{4\omega_{m-1},m\omega_m,1\}.
$$

### 4.1. Graphs and the one-step map

**(A) Test atlas and singular tubes.** At scale $0<\delta\le1$ fix a finite cover by coordinate base balls $B$ of radius $\delta$ on the scatterers, with velocity charts. Within each chart use a family of full $C^2$ graphs $G(x)=(x,\varphi(x))$ on $\overline B$ tangent to the chosen stable cones on the physical part. By a stable cone field we mean tangent cones containing $m$-planes with $DT^{-1}_z\mathcal C^s_z\subseteq\mathcal C^s_{T^{-1}z}$ at regular inverse collisions. The tangent planes of the test graphs may vary within these cones. They may continue past $c=0$. Use induced leaf density $j_G\,dx=dm_G$. Assume the following.

* Charts, slopes, second derivatives, $j_G$ and $1/j_G$ are uniformly bounded, and $|j_{G_1}-j_{G_2}|\le C\|\varphi_1-\varphi_2\|_{C^1}$ on a common base. Full graphs in smooth foliation boxes cover $M$ with a finite subordinate partition of unity. Each test graph belongs to a local $C^2$ foliation by admissible graphs over the same base, with nonsingular transverse coordinates, or is a $C^1$ limit of such graphs. These richness conditions are used for the distribution interpretation. We assume the graph families and their limits have $|\{x\in B:|c(Gx)|<r\}|\le C_\delta r$ for small $r$.
* For a closed singular set $\Sigma\supset\partial M$ of the one-step inverse, assume
  $$
  |\{x\in B:Gx\in M,\ \operatorname{dist}(Gx,\Sigma)<r\}|\le C_\delta r,
  \qquad
  \|DT^{-1}(z)\|\le C_\delta/r\quad
       (\operatorname{dist}(z,\Sigma)\ge r).
  \tag{4.2}
  $$
  The inverse is $C^1$ off $\Sigma$. Constants may depend on the fixed scale. The layer around $\partial M$ in the first bullet includes the exterior side.

Use $0<\varepsilon_0\le\delta^{5/2}$ for graph comparisons. Only graphs over the same member of the finite base cover and in the same chart are compared. This convention avoids using a finite net with an exactly prescribed center varying over a continuum. In particular, the existence of extensions to graphs on the chosen bases is part of the following assumptions.

### 4.2. Full-ball cuts, including near grazing

**What changes from (G2) and (G3).** The former (G2) concerns subexponential local forward and backward component counts $K_n^\pm$ for the singularity sets. The former (G3) bounds slices, perimeters and a weighted covering of light boundary cubes for full-ball pieces. Neither supplies a count for a further intersection with an arbitrary $D$. We replace their use in the estimates by the following explicit **(G3+)** package. It includes additional geometric requirements, and we claim no implication from the former conditions. There is no special exemption for two-dimensional leaves. No assumption below is imposed on how many pieces or slices $D$ itself has.

The estimates below distinguish between the **actual images** of the cells, which partition the target, and the **extended images** used to estimate a fractional Sobolev seminorm. Only the latter need the overlap hypothesis (4.5). The cost of imposing $D$ is computed using the former.

We state the checks for a block $S=T^n$ or, in §7, a composition of $n$ maps. All conditions apply before choosing $D$ or a test function. All bounds are uniform over the tested graphs.

**(G3+ a) Single-graph partition.** For every target $G:B\to W$ there is an at most countable list of nonempty open cells $A_j\subset B_j$ of finite perimeter, admissible full source graphs $G_j$ over $B_j$, and one-to-one $C^1$ branch diffeomorphisms $F_j:A_j\to F_j(A_j)\subset B$. We require
$$
 G_j(A_j)\subset M,\quad S G_j=G F_j,\qquad
 J_j=\frac{j_G\circ F_j}{j_{G_j}}|\det DF_j|.
 \tag{4.3}
$$
The images $F_j(A_j)$ are disjoint up to null sets and cover $\{x\in B:Gx\in M\}$ up to null sets, with the indicated regular inverse on each. A cell may be disconnected. Assume
$$
 \operatorname{Lip}(F_j|_{A_j})\le \ell_n,\qquad
 |\det DF_j|\ge w_j/C_*,\qquad
 \|J_j\|_{C^\alpha(A_j)}\le H_n w_j,\qquad
 \sum_j w_j(1+P(A_j))\le R_n .
 \tag{4.4}
$$
Here $w_j=\sup_{A_j}J_j>0$, $C_*\ge1$ is a uniform distortion and chart constant, and Hölder and Lipschitz bounds compare **all** points in the indicated set. The sums include every regular piece needed at grazing, even when infinitely many layers are used.

**(G3+ b) Extensions for the strong stable estimate.** For the single-graph partition, $F_j$ extends to a $C^1$ diffeomorphism $\widehat F_j$ of $B_j$ onto its image in $\mathbb R^m$ with $\|D\widehat F_j\|\le\ell_n$ and $|\det D\widehat F_j|\ge w_j/C_*$. The extension need not be a physical branch outside $A_j$. Split the indices into at most countably many groups $I$. For each group fix finite $N_I,M_I\ge1$. Almost every line parallel to each coordinate axis meets each $A_j$ in at most $N_I$ intervals up to null sets, and the images $\widehat F_j(B_j)$ have overlap at most $M_I$ almost everywhere. Require
$$
 S_n^{\rm ext}:=\sum_I (N_I M_I)^{1/p}
                 \left(\sum_{j\in I}w_j\right)^{1/p'}\le R_n .
 \tag{4.5}
$$
The disjointness in (a) concerns the actual images only. It does not give (4.5) for extensions. Grouping permits a separate sum for thin layers.

**(G3+ c) Matching two full graphs.** For $G^1,G^2$ on $B$ with $\|\varphi^1-\varphi^2\|_{C^1}\le\varepsilon\le\varepsilon_0$, assume a partition for each as in (a), possibly different from the single-graph one, with matched indices $j$ sharing the same source chart, base $B_j$ and cell $A_j$ and with remaining single indices on each side. For a matched index use $w_j=\max_i\sup J_j^i$ in (4.4) for **both** maps, including the lower determinant bound. Count both lists in the sum, increasing $R_n$ if necessary. The following are required, with $D_{n,\delta}<\infty$ independent of the pair and of $\varepsilon$:
$$
\begin{aligned}
 \|\varphi_j^1-\varphi_j^2\|_{C^1(B_j)}
    &\le b_n\varepsilon &&\text{for each matched pair of full source graphs},\\
 \|F_j^1-F_j^2\|_{\infty,A_j}
    &\le D_{n,\delta}\varepsilon^\xi &&\text{on each matched cell},\\
 \sum_{\rm matched}\|J_j^1-J_j^2\|_{\infty,A_j}
    &\le D_{n,\delta}\varepsilon^{\xi\alpha},\\
 \sum_{\rm single} w_j v(A_j)&\le D_{n,\delta}\varepsilon^\xi .
\end{aligned} \tag{4.6}
$$
Singles include all losses to singularities, overhangs, the physical boundary and unmatched layers. There is no slice or branch extension requirement (b) for this comparison partition. In particular a bound on true stable holonomy alone would not establish the first line on the **full** source balls.

**(G3+ d) Scale and growth quantifiers.** There is an unbounded set of block lengths $n$ with a choice of scale $\delta=\delta_n$, atlas and $\varepsilon_0$ for each, such that (A) and (a)–(c) hold for that block and for one step on the **same** atlas. Along these block lengths, for some $\Lambda>1$,
$$
 R_n,H_n\ge1,\qquad \log(R_n H_n)=o(n),\qquad
 0<\ell_n,b_n\le R_n\Lambda^{-n}. \tag{4.7}
$$
The chart bounds in the first bullet of (A) and $C_*$ are uniform along these block lengths, except for the explicitly scale-dependent tube constants. At a chosen scale take positive finite one-step bounds, with no growth restriction as the scale changes. No growth control on $D_{n,\delta}$ or $C_\delta$ is needed. We will choose one block and then keep its scale and space fixed. These are geometric sums and comparisons, with no assumed inequality on transfer operators.

**(Mix)** For simplicity of the peripheral spectrum we additionally assume ordinary mixing of $\mu$ for the reference table, meaning convergence of correlations to the product of integrals for smooth observables. No quantitative rate is assumed. One sufficient source of this input is [Bálint–Tóth, Assumptions 1.1–1.3 and Theorem 1.6](https://www.renyi.hu/~bp/pub/hdedc070207.pdf#page=4) when their full assumptions, including subexponential complexity, hold. Their [Definition 2.7](https://www.renyi.hu/~bp/pub/hdedc070207.pdf#page=15) counts ambient continuity components meeting a set. It does not count components **of the intersection** with that set. We use no such count after imposing $D$. Conditions for nearby sequences are in §7.

## 5. The space and estimates for sets

### 5.1. Tests

Write
$$
\begin{aligned}
 [h]_{\beta,p;U}^p&=\iint_{U\times U}
       \frac{|h(x)-h(y)|^p}{|x-y|^{m+\beta p}}\,dx\,dy,\\
 \|h\|_{\beta,p;U,\delta}
 &=\delta^{-m/p}\|h\|_{L^p(U)}
      +\delta^{\beta-m/p}[h]_{\beta,p;U}.
\end{aligned}
$$
When $U$ is a base ball we abbreviate the norm by $\|h\|_{\beta,p;\delta}$. Work in base coordinates throughout. Set
$$
 I_G(f,h)=\int_{\{x\in B:Gx\in M\}} f(Gx)h(x)j_G(x)\,dx .
$$
For $f\in C^1(M)$ take the three suprema
$$
\begin{aligned}
 |f|_w &=\sup_{G,D,\psi}|I_G(f,\mathbf1_D\psi)|,\\
 \|f\|_s&=\sup_{G,\ \|h\|_{\beta,p;\delta}\le1}|I_G(f,h)|,\\
 \|f\|_u&=\sup_{\varepsilon,G^1,G^2,D,\psi}\varepsilon^{-\gamma}
       |I_{G^1}(f,\mathbf1_D\psi)-I_{G^2}(f,\mathbf1_D\psi)|.
\end{aligned} \tag{5.1}
$$
The stable test is a function on the full base ball. Using base coordinates for the tests keeps the common-test requirement explicit. On each graph the parametrization and its inverse are uniformly Lipschitz, with bounded volume density and reciprocal. Thus on the chosen graph family the base and induced graph Hölder and fractional norms are comparable by change of variables in their definitions. The unstable seminorm compares evaluations on nearby graphs in the transverse velocity coordinate. In the first and third lines $D\subset B$ is **any open set** with $P(D)\le C_P$, and $\|\psi\|_{C^\alpha(D)}\le1$ (supremum plus Hölder seminorm). Sets are considered up to null sets in the integrals. There is no restriction on connectedness or the number of slices. In the third line $0<\varepsilon\le\varepsilon_0$, the graphs are as in (4.6), and $D$ and the base-coordinate test $\psi$ are identical on the two graphs. The test may be extended to $B$ by the Hölder extension formula in the metric $|x-y|^\alpha$ and truncation, componentwise for complex tests, with norm $\le C$. Write $\mathcal B_w,\mathcal B=\mathcal B_{\rm Sob}$ for the respective completions under $|\cdot|_w$ and
$$
 \|f\|_{\mathcal B}=\|f\|_s+c_u\|f\|_u,\qquad c_u>0 .
$$
Use the complexification for spectra and the real space for cones.

### 5.2. Three analytic tools

**Lemma 5.1 (bisection).** Any open finite-perimeter $E\subset B$ can be partitioned up to a null set into at most $4(1+P(E)/C_P)$ disjoint open sets of normalized perimeter at most $C_P$. Identical cuts work on a pair of identical base sets.

*Proof.* The boundary variation measure $|D\mathbf1_E|$ is finite and atomless since $m\ge2$ and it is surface measure on the reduced boundary. For almost every direction its projection on the corresponding line is atomless. Indeed, integrate over directions the product measure of pairs having equal projection. The diagonal has measure zero, and for two distinct points the exceptional directions have spherical measure zero. Cut at a median of such a projection. Each side has at most half the old perimeter plus the area of the section of $B$, at most $\omega_{m-1}\delta^{m-1}$. This last bound also follows by approximating the half-space indicator by a linear ramp, using the product rule for variation and lower semicontinuity. After $l$ successive levels the bound is $2^{-l}P(E)+2\omega_{m-1}$ in normalized units. Use $l=\lceil\log_2(2\max(1,P(E)/C_P))\rceil$. The cuts are made on the set as a whole, never separately on its connected components. $\square$

**Measurable domains.** One can also allow all Lebesgue measurable $D\subset B$ with $P(D)\le C_P$ in the two domain suprema of (5.1), with equivalent norms. Here is a way to see why the open-set convention loses no estimate. Mollify the zero-extended indicator to $u_r$. Then $\int |\nabla u_r|\le\operatorname{Per}(D)$, so by coarea some $t_r\in(1/4,3/4)$ gives $\operatorname{Per}(\{u_r>t_r\})\le 2\operatorname{Per}(D)$. Intersecting with $B$ gives an open set $D_r$ with $P(D_r)\le 3 C_P$ and $|D_r\triangle D|\le4\|u_r-\mathbf1_D\|_1\to0$. Use Lemma 5.1 and the **same** partition on a pair of graphs, testing with a Hölder extension of the original base test. This controls the evaluations for $D_r$ by a fixed multiple of the open-set norms, including after division by $\varepsilon^\gamma$. For smooth input pass to the limit for each fixed pair and $\varepsilon>0$ before taking the supremum. Density extends the comparison to the completions. Conversely open tests are included among measurable ones. For measurable sets the bisection argument itself gives measurable pieces, so one may just use that convention throughout (1a) and (1c).

**Lemma 5.2 (indicator estimates).** For a measurable $E\subset B$ of finite perimeter and $h\in C^\eta(B)$, $\beta<\eta\le1$,
$$
 \|\mathbf1_E h\|_{\beta,p;\delta}\le
 C\|h\|_{C^\eta}\big[v(E)^{1/p}+v(E)^{1/p-\beta}P(E)^\beta\big]. \tag{5.2}
$$
In particular $|f|_w\le C(1+C_P^\beta)\|f\|_s$. If almost every line in each coordinate direction meets $A\subset B$ in at most $N\ge1$ intervals modulo null sets, then
$$
 \|\mathbf1_A h\|_{\beta,p;\delta}
       \le C N^{1/p}\|h\|_{\beta,p;\delta},\qquad h\in W^{\beta,p}(B).
 \tag{5.3}
$$
The second estimate is only used for the **full-ball** cells of (4.5).

*Proof.* The translation estimate
$\|\mathbf1_E(\cdot+z)-\mathbf1_E\|_1\le\min(2|E|,|z|\operatorname{Per}(E))$
follows by smoothing the indicator and integrating the derivative along segments. With $0<\beta p<1$, splitting its integral against $|z|^{-m-\beta p}$ at $2|E|/\operatorname{Per}(E)$ gives
$$
 [\mathbf1_E]_{\beta,p;\mathbb R^m}^p
    \le C |E|^{1-\beta p}\operatorname{Per}(E)^{\beta p}.
$$
The zero-volume case is immediate. The other term in the difference of $\mathbf1_E h$ is bounded in $p$-th power by $C[h]_{C^\eta}^p |E|\delta^{(\eta-\beta)p}$ by radial integration. This proves (5.2). A test initially defined on a subset may be extended with a fixed Hölder constant first.

Here are details of (5.3). On the line, for smooth compactly supported $u$, bound $|u(s)|$ by the averages of $|u(s)-u(t)|$ and $|u(t)|$ over $s<t<2s$, $s>0$. After multiplication by $s^{-\beta}$ the $L^p$ norm of the first average is at most $2^{-1/p}[u]_{\beta,p;(0,\infty)}$ by Jensen and $t-s\le s$. The second is at most
$\int_1^2 \lambda^{\beta-1/p}d\lambda\,\|s^{-\beta}u\|_p$
by Minkowski. The coefficient is strictly below one. Absorption and density give the fractional Hardy estimate at any endpoint by translation and reflection. For each interval $(a,b)$ the cross integral against its complement costs at most
$$
 \frac{2}{\beta p}\int_a^b |u(s)|^p
 \big((s-a)^{-\beta p}+(b-s)^{-\beta p}\big)\,ds .
$$
Summing the Hardy bound at the endpoints gives the multiplier estimate with $C N^{1/p}$ on the line.

The whole-space seminorm to the $p$-th power is equivalent to the sum of the integrated coordinate-line seminorms. For the upper bound telescope a translation by $z$ into coordinate translations and integrate the other coordinates in the kernel. For the reverse bound write $\Delta_z h=h(\cdot+z)-h$. Average
$\|\Delta_{te_i}h\|_p^p\le 2^{p-1}(\|\Delta_z h\|_p^p+\|\Delta_{te_i-z}h\|_p^p)$
over $|z|<|t|$ and integrate against $|t|^{-1-\beta p}dt$. Both terms are bounded by the whole-space seminorm to the $p$-th power since the inner kernel integral is bounded by $C\int_{|z|/2}^\infty t^{-1-m-\beta p}dt$ after relabeling. This proves the assertion by slicing. For a ball, first use a bounded extension to the whole space, scaled from the unit ball, then restrict the result. One such extension reflects the radial coordinate $r$ to $2-r$ on $1<r<3/2$ and multiplies by a smooth cutoff equal to one through $r=1$ and supported in $r<3/2$. The reflection is bi-Lipschitz on the annulus and for an interior $x$ and an exterior $y$ one has $|x-y^{\rm refl}|\le|x-y|$. Splitting interior, exterior and cross pairs thus bounds the fractional seminorm, with the Lipschitz cutoff costing only the $L^p$ term at unit scale. $\square$

**Lemma 5.3 (summed composition on extended balls).** For a group $I$ of (4.5), $u\in W^{\beta,p}(\mathbb R^m)$, and $u_j=u\circ\widehat F_j$,
$$
\begin{aligned}
 \sum_{j\in I} w_j \|u_j\|_{L^p(B_j)}^p
       &\le C_*M_I\|u\|_p^p,\\
 \sum_{j\in I} w_j [u_j]_{\beta,p;B_j}^p
       &\le C M_I\ell_n^{\beta p}[u]_{\beta,p;\mathbb R^m}^p .
\end{aligned} \tag{5.4}
$$
There is no bound on the condition number of $D\widehat F_j$ in this estimate.

*Proof.* The first inequality is change of variables. For a convex ball $U$ put
$K_U(s,h)=\inf_{h=a+b}(\|a\|_{L^p(U)}+s\|\nabla b\|_{L^p(U)})$
with $b\in W^{1,p}(U)$. On $U\cap(U-z)$ the $L^p$ norm of $\Delta_z h$ is at most $2\|a\|_p+|z|\|\nabla b\|_p$ by convexity. Hence
$[h]_{\beta,p;U}^p\le C\int_0^\infty K_U(s,h)^p s^{-1-\beta p}ds$.
For the reverse inequality on $\mathbb R^m$, take $b=\rho_s*h$ with a smooth probability mollifier supported in $B_s$ and $a=h-b$. By cancellation of $\nabla\rho_s$ and Jensen,
$$
 K_{\mathbb R^m}(s,h)^p\le C s^{-m}
              \int_{|z|\le s}\|\Delta_z h\|_p^p\,dz .
$$
Integration in $s$ gives the reverse bound by Fubini. Now pull a **single** decomposition of $u$ back to all $B_j$ in a group, use the chain rule, the first change of variables and the overlap bound, then take the infimum. This gives
$$
 \sum_{j\in I} w_j K_{B_j}(s,u_j)^p
      \le C M_I K_{\mathbb R^m}(s\ell_n,u)^p .
$$
Integration and the substitution $s\ell_n$ give (5.4). The chain rule can first be applied to smooth approximations, using the lower determinant bound for convergence. $\square$

### 5.3. Cutting by an arbitrary test domain

The following calculation is the main point of the revision. It applies separately to a single-graph partition and to each side of a comparison partition. Fix **any** allowed $D$ in the target base. Set
$$
 E_j=A_j\cap F_j^{-1}D .
 \tag{5.5}
$$
Each $E_j$ is treated as **one set**, however many components it contains.

**Weighted perimeter.** For the disjoint actual images of §4.2 under (4.3)–(4.4),
$$
 \boxed{\displaystyle
 \sum_j w_j P(E_j)\le\sum_j w_j P(A_j)+C_*\ell_n P(D).}
 \tag{5.6}
$$
For the proof extend $\mathbf1_D$ by zero on $\mathbb R^m$ and let $u_r=\rho_r*\mathbf1_D$. Then $0\le u_r\le1$, $u_r\to\mathbf1_D$ in $L^1$, and $\int|\nabla u_r|\le\operatorname{Per}(D)$. The variation on $\mathbb R^m$ of $\mathbf1_{A_j}(u_r\circ F_j)$ is bounded by
$$
 \operatorname{Per}(A_j)+\ell_n\int_{A_j}|\nabla u_r|(F_j(y))\,dy .
$$
Indeed $u_r\circ F_j$ is Lipschitz on $A_j$ by (4.4). Extend it as a Lipschitz function with values in $[0,1]$ and use the product rule for a Lipschitz function times a $BV$ indicator. The contribution along the old cell boundary is at most its total perimeter. For the other part,
$$
 \sum_j w_j\int_{A_j}|\nabla u_r|(F_j(y))\,dy
 \le C_*\sum_j\int_{F_j(A_j)}|\nabla u_r|(x)\,dx
 \le C_*\operatorname{Per}(D).
$$
The first inequality uses the **lower** determinant bound and the second uses disjointness. For each $j$ the same change of variables gives $L^1$ convergence on $A_j$ to the pulled-back indicator. Lower semicontinuity of variation and Fatou for the countable sum, followed by division by $\delta^{m-1}$, prove (5.6). Even if $w_j$ tends to zero, every nonempty cell has $w_j>0$ and each $E_j$ has finite perimeter. No unweighted uniform bound on those perimeters has been used.

**Moving the domain in a matched pair.** Write $E_j^i=A_j\cap(F_j^i)^{-1}D$ and $h=\sup_{\rm matched}\|F_j^1-F_j^2\|_\infty$, taking $h=0$ for an empty list. Then
$$
 \boxed{\displaystyle
 \sum_{\rm matched} w_j v(E_j^1\triangle E_j^2)
             \le C C_* (h/\delta) P(D).}
 \tag{5.7}
$$
For $h=0$ this is immediate. For $h>0$ the pushforward of $\sum_j w_j\,dy|_{A_j}$ on the disjoint union of the matched cells by **either** family of maps has Lebesgue density at most $C_*$. Replace the two indicators in the difference by $u_h$ as above. The two errors before volume normalization are bounded together by $2C_*\|u_h-\mathbf1_D\|_1\le C C_* h\operatorname{Per}(D)$ by the translation estimate. For $|x-z|\le h$,
$$
 |u_h(x)-u_h(z)|\le h\sup_{B_h(x)}|\nabla u_h|
   \le C h^{1-m}|D\mathbf1_D|(B_{2h}(x)).
$$
Here $|D\mathbf1_D|$ denotes the variation measure. Integrate with $x=F_j^1(y)$, $z=F_j^2(y)$, use the first marginal bound, and apply Fubini. The integral of $|D\mathbf1_D|(B_{2h}(x))$ in $x$ is $\omega_m(2h)^m\operatorname{Per}(D)$. This proves (5.7). In particular we never assume a tube-volume estimate for the topological boundary of $D$.

**Small pieces.** For a family $Z_j\subset A_j$ of finite-perimeter sets, let $V=\sum w_j v(Z_j)$, $P=\sum w_j P(Z_j)$ and $W_0=\sum w_j$. If $\|h_j\|_{C^\alpha(A_j)}\le H w_j$, extend from $A_j$ to $B_j$. By (5.2) and Hölder's inequality for the weighted sum,
$$
 \sum_j\|\mathbf1_{Z_j}h_j\|_{\beta,p;\delta}
 \le C H W_0^{1-1/p}\left(V^{1/p}+V^{1/p-\beta}P^\beta\right).
 \tag{5.8}
$$
The exponents on $v(Z_j),P(Z_j)$ and $1$ in the last sum are $1/p-\beta,\beta,1-1/p$. In particular, for $Z_j=E_j^1\setminus E_j^2$ or the reverse difference, (5.6) bounds $P$ by the sum for the two sides by the $BV$ intersection and difference inequalities. Equation (5.7) bounds $V$. For the unmatched cells use $Z_j=E_j$ and $v(E_j)\le v(A_j)$. This covers sets that are merely measurable in the auxiliary error terms. With the open-set convention in (5.1), the pieces used for the weak and paired unstable tests in §6 are open.

**An infinite grazing sum in Example 3.5.** Take $\delta=1$ and split $(0,1)^2$ into the cells $A_k=((k+1)^{-2},k^{-2})\times(0,1)$, $k\ge1$. For $F(u,y)=(u^2/2,y)$, $\ell=1$, $w_k=k^{-2}$, $w_k/4\le J_F\le w_k$ on $A_k$, and $\operatorname{Per}(A_k)\le4$. Their actual images are disjoint. Since $\sum_{k\ge1}k^{-2}\le2$, (5.6) gives, for **any** finite-perimeter $D$ in the base ball,
$$
 \sum_{k\ge1} k^{-2}\operatorname{Per}(A_k\cap F^{-1}D)
       \le 8+4\operatorname{Per}(D).
$$
For the translated map $F_h=F+(h,0)$ the weighted sum of the symmetric-difference areas is at most $4|h|\operatorname{Per}(D)$, directly by change of variables and the translation estimate. The constants are uniform over all truncations. This is compatible with (3.1), which concerned a single **unweighted** inverse length.

One can also check the local test estimates in this model. On $A_k$, $[J_F]_{C^{1/3}}\le(k^{-2}-(k+1)^{-2})^{2/3}\le2^{2/3}w_k$. Continue the first coordinate linearly with the tangent slopes outside the layer endpoints to obtain an extension to the full source ball with derivative norm at most one and determinant at least $w_k/4$. In singleton groups (4.5) costs $\sum k^{-2/p'}$, finite for $p>2$, which includes the sample parameters. These calculations concern a single model fold. They do not check the block or graph hypotheses for a billiard.

**A check with many components.** In $A=(0,1)^2\subset B_1((1/2,1/2))$, let $D_J$ be the union of the first $J$ open squares with lower left corners $(2^{-j},0)$ and sides $s_j=2^{-j-2}$, $j\ge1$. Then $\operatorname{Per}(D_J)=4\sum s_j=1-2^{-J}$. The infinite union has perimeter one by lower semicontinuity and by summing the separate boundary measures away from the accumulation point. For every $J$, all lines of height $0<y<s_J$ see at least $J$ intervals in the infinite union. There is no uniform almost-everywhere slice bound.

Take $F_1(x,y)=(3x/4,y)$ and $F_2(x,y)=(3x/4+h_J,y)$, $h_J=2^{-J-3}$. The squares and their translates by $-h_J$ are within the first image and do not overlap other columns. With $w=3/4$ and $E_i=A\cap F_i^{-1}D_J$, each inverse rectangle has sides $s_j/w,s_j$ and the symmetric difference for this column has area $2h_Js_j/w$. Thus
$$
 \frac{w\operatorname{Per}(E_i)}{\operatorname{Per}(D_J)}=\frac78,\qquad
 \frac{w|E_1\triangle E_2|}{h_J\operatorname{Per}(D_J)}=\frac12 .
$$
[The exact-arithmetic check](verify_estimates.py) computes these ratios for $J=1,8,32,128$ from rectangle intersections and verifies the bounds of (3.1) at four layer indices. These are tests of the two calculations, independent of (G3+).

### 5.4. Completion, compactness and the unweighted operator

**Theorem 5.4.** Under (G1) and (A), the inclusions $C^1(M)\to\mathcal B\to\mathcal B_w$ are continuous and injective, $\mathcal B\to\mathcal B_w$ is compact, and the pairing with $\mu$ gives a continuous map $\mathcal B_w\to(C^\alpha(M))^*$ which separates points of $\mathcal B$ already on $C^1(M)$ observables. Moreover $\mathcal L(C^1(M))\subset\mathcal B$.

*Proof.* The strong stable norm on $C^1$ is at most $C\delta^m\|f\|_\infty$. In a transverse comparison the integrands on the common physical base portion differ by $O(\|f\|_{C^1}\varepsilon)$ for identical tests, including the leaf densities. The base portions where just one graph belongs to $M$ have volume $O_\delta(\varepsilon)$ by (A). Thus $C^1\to\mathcal B$ is continuous. Inequality (5.2) gives the weak bound. Pairings in (5.1) extend continuously to the completions where bounded, and their suprema still define the norms there, since convergence in a supremum norm is uniform on its defining tests.

Use the foliation cover and a partition of unity in (A) to integrate a global test against $f\,d\mu$, first along full graphs and then in the transverse coordinates. The density of $\mu$, the coordinate determinant, partition functions and $1/j_G$ give uniformly $C^\alpha$ factors on these finitely many boxes at fixed $\delta$. As $D=B$ is admissible, this gives
$|\int f a\,d\mu|\le C_\delta |f|_w\|a\|_{C^\alpha}$.
It also proves injectivity on smooth densities. A strong element mapping to zero in $\mathcal B_w$ has zero full-ball evaluations on smooth tests. These are dense in $W^{\beta,p}(B)$ by extension and smoothing. Its unstable evaluations are differences of weak evaluations at each fixed $\varepsilon$, hence also vanish. This proves strong-to-weak injectivity.

For separation by global observables, suppose a strong element annihilates $C^1(M)$. On a foliated graph take a smooth base test compactly supported inside $B$ and in the physical interior. In foliation coordinates $(x,z)$ multiply this test by a smooth transverse bump near the graph and by $j_{G_z}$ divided by the local density of $\mu$ in $(x,z)$. With support in the interior this gives a $C^1$ global test after extension by zero. The resulting transverse integral of the leaf evaluations vanishes for all such bumps. The evaluations depend continuously on $z$ by (5.1), so they vanish on the graph. This passes to limiting graphs by the same continuity. For a smooth test on the whole ball remove collars of thickness $r$ at $\partial B$ and $|c\circ G|\le r$ by smooth cutoffs. The removed function has support of volume $O_\delta(r)$ on the base, bounded supremum and Lipschitz constant $O_\delta(1/r)$. Its normalized Sobolev norm is $O_\delta(r^{1/p-\beta})$ by integrating $\min(1,|x-y|/r)^p$ in the seminorm with one point in the support. The part supported strictly outside $M$ has zero evaluation by density. Letting $r\downarrow0$ now gives zero on all smooth full-ball tests. Density gives zero stable norm, then (5.2) and injectivity give the claim.

For compactness work on each of the finitely many bases. Graphs are totally bounded in $C^1$ by the $C^2$ bounds, extended tests in $C^{\beta'}$ by the $C^\alpha$ bound, and indicators in $L^1$ by bounded variation and bounded support. For the last fact one can smooth at a small fixed scale using the translation estimate and apply Arzelà–Ascoli to the smoothed family. Use finite nets with representatives in the families. Replacing a graph costs $O(\varepsilon^\gamma\|f\|_u)$ at $C^1$ distance $\varepsilon\le\varepsilon_0$, keeping the same $D$ and base test. Replacing a test costs $O(\|\psi-\psi'\|_{C^{\beta'}}\|f\|_s)$ by (5.2). Replacing $D$ by $D'$ costs
$C(v(D\triangle D')^{1/p}+v(D\triangle D')^{1/p-\beta})\|f\|_s$
by applying (5.2) separately to the two set differences. The errors tend uniformly to zero on the strong unit ball. The evaluations at the finite net are a bounded subset of a finite-dimensional space. This proves total boundedness in the weak norm.

Finally let $g=f\circ T^{-1}$ for $f\in C^1(M)$, with zero values assigned on $\Sigma$. Choose a smooth cutoff zero within distance $r$ of $\Sigma$ and one beyond $3r$, with derivative $O(1/r)$, obtained by smoothing a distance cutoff in charts. Its product $g_r$ with $g$ lies in $C^1(M)$ and $\|g_r\|_{C^1}\le C_\delta r^{-1}\|f\|_{C^1}$ by (4.2). The support of $g-g_r$ on each physical graph has volume $O_\delta(r)$, so $\|g-g_r\|_s\le C_\delta r^{1/p'}\|f\|_{C^1}$. Before dividing by $\varepsilon^\gamma$, the transverse difference for $g$ is
$O_\delta(\|f\|_{C^1}\sqrt\varepsilon)$. To see this, replace $g$ by $g_{\sqrt\varepsilon}$, paying the tube volume for the two errors and the derivative bound for the smooth part. For $g-g_r$ use the $O_\delta(r)$ volume bound if $\varepsilon\ge r^2$, and the two bounds $O_\delta(\sqrt\varepsilon)$ and $O_\delta(\varepsilon/r)$ if $\varepsilon<r^2$, in units of $\|f\|_{C^1}$. Both give
$\|g-g_r\|_u\le C_\delta r^{1-2\gamma}\|f\|_{C^1}$.
Since $\gamma<1/2$, the cutoff approximations converge in the defining tests. This proves the assertion for $\mathcal L$ on smooth inputs. Boundedness on the completion needs the next estimates. $\square$

## 6. Unweighted Lasota–Yorke estimates and spectrum

**Theorem 6.1 ($t=1$ only).** Assume (G1), (A), (G3+), and (4.1). For any
$\max\{\Lambda^{-\beta},\Lambda^{-\gamma}\}<\sigma<1$
one can select a block length $N$, its atlas and scales, and $c_u>0$ so that $\mathcal L$ acts boundedly on $\mathcal B$ and $\mathcal B_w$. For constants at these fixed choices, $M_0\ge1$, $k\ge0$, we have
$$
 |\mathcal L^k f|_w\le M_0^k |f|_w,\qquad
 \|\mathcal L^k f\|_{\mathcal B}\le C\sigma^k\|f\|_{\mathcal B}
                                  +C M_0^k|f|_w, \tag{6.1}
$$
$$
 \|\mathcal L^N f\|_s\le \tfrac12\sigma^N\|f\|_s+B_N |f|_w, \tag{6.2}
$$
$$
 \|\mathcal L^N f\|_u\le \tfrac12\sigma^N\|f\|_u+B'_N\|f\|_s . \tag{6.3}
$$
The spectral radius on $\mathcal B$ is one and the essential spectral radius is at most $\sigma$. Under (Mix), $1$ is simple, with projection $f\mapsto\mu(f)\mathbf1$, and the rest of the spectrum is in a strictly smaller disk. This implies exponential decay of correlations for Hölder observables.

### (1a) Weak norm for arbitrary $D$

We first bound the pullback formula for a block $S$ satisfying §4, including the one-step block. Denote its action on functions by $P_S f=f\circ S^{-1}$. Later we identify its extension with the product of the one-step operators. For $f$ smooth, an admissible $G,D,\psi$ and the cells of (4.3), change variables **in the full-ball partition**, obtaining
$$
 I_G(P_S f,\mathbf1_D\psi)=
       \sum_j I_{G_j}(f,\mathbf1_{E_j}h_j),\qquad
 h_j=(\widetilde\psi\circ F_j)J_j,\quad E_j=A_j\cap F_j^{-1}D .
$$
Here $\widetilde\psi$ is one extension in the target base. By (4.4),
$\|h_j\|_{C^\alpha(A_j)}\le Q_n w_j$ with $Q_n=C(H_n+\ell_n^\alpha)$.
For **each** $j$ apply Lemma 5.1 directly to $E_j$. These open sets have finite perimeter by (5.6). The total cost for this test is at most
$$
\begin{aligned}
 4Q_n |f|_w\sum_j w_j(1+P(E_j)/C_P)
 &\le 4 Q_n |f|_w
 \left[\sum_j w_j(1+P(A_j)/C_P)+ C_*\ell_n P(D)/C_P\right]\\
 &\le 4 Q_n (R_n+C_*\ell_n)|f|_w .
\end{aligned} \tag{6.4}
$$
The right side also bounds the sum of the absolute contributions. For one step take $M_0=\max\{1,4 Q_1(R_1+C_*\ell_1)\}$ and iterate after extension. In particular, **no** factor counting the connected components of a preimage of $G(D)$ occurs in (6.4).

### (1b) Strong stable norm on the full ball

A smoothing split makes it unnecessary to bound each local mean of a Sobolev test by its global normalized $L^p$ norm. Let $\|\psi\|_{\beta,p;\delta}\le1$ on $B$, and use the extension in Lemma 5.2 to obtain $u$ on $\mathbb R^m$ with $\|u\|_{\beta,p;\mathbb R^m,\delta}\le C$. Set $a=\rho_r*u$ and $v=u-a$, where
$r=\delta\min(1,\ell_n)$. Translation averaging as in Lemma 5.3 gives
$$
 \|v\|_{L^p}\le C r^\beta[u]_{\beta,p;\mathbb R^m},\qquad
 [v]_{\beta,p;\mathbb R^m}\le2[u]_{\beta,p;\mathbb R^m}.
$$
Thus $\delta^{-m/p}\|v\|_p\le C\ell_n^\beta$. The restriction of $a$ has $C^\alpha$ norm at most a finite $C_{n,\delta}$ by convolution, so the term with $a$ costs $C_{n,\delta}|f|_w$ by (6.4) with $D=B$.

Put $v_j=v\circ\widehat F_j$. Extend $J_j$ from $A_j$ with $C^\alpha$ norm $\le C H_n w_j$. Multiplication by this extension on $W^{\beta,p}(B_j)$ costs at most $C H_n w_j$, by the product difference estimate and $\delta^{\alpha-\beta}$ radial integration before normalization. For $j\in I$ use (5.3) for $A_j$ to obtain
$$
 \|\mathbf1_{A_j} J_j v_j\|_{\beta,p;\delta}
       \le C N_I^{1/p} H_n w_j\|v_j\|_{\beta,p;\delta}.
$$
Hölder's inequality with weights $w_j$ and both parts of (5.4) yield
$$
\begin{aligned}
 \sum_{j\in I} w_j\|v_j\|_{\beta,p;\delta}
 &\le \left(\sum_{j\in I}w_j\right)^{1/p'}
     C M_I^{1/p}
       \left(\delta^{-m/p}\|v\|_p
                 +\delta^{\beta-m/p}\ell_n^\beta[v]_{\beta,p;\mathbb R^m}\right)\\
 &\le C M_I^{1/p}\left(\sum_{j\in I}w_j\right)^{1/p'}\ell_n^\beta .
\end{aligned}
$$
Sum over $I$ using (4.5) and test against $\|f\|_s$. We have shown
$$
 \|P_S f\|_s
 \le C H_n R_n\ell_n^\beta\|f\|_s+C_{n,\delta}|f|_w .
 \tag{6.5}
$$
All groups are included. The weak coefficient can be large because the smoothing scale depends on the block. The strong coefficient uses only $H_n,R_n,\ell_n$ and constants uniform in scale and block length. No indicator of a further test domain occurs in this step.

### (1c) Strong unstable norm for arbitrary $D$

Take two graphs, $D,\psi$ and $\varepsilon$ as in (5.1). Match the **full** graphs by (4.6), then impose the domain restrictions. For a matched pair write
$$
 E_j^i=A_j\cap(F_j^i)^{-1}D,\qquad
 h_j^i=J_j^i(\widetilde\psi\circ F_j^i),\quad i=1,2,
 \qquad E_j=E_j^1\cap E_j^2.
$$
There is a common extension $\widetilde\psi$ since the base tests agree on $D$. The difference of the two integrals equals the sum of the following contributions.

* On $E_j$, **Term I** is $I_{G_j^1}(f,\mathbf1_{E_j}(h_j^1-h_j^2))$.
* On $E_j$, **Term II** is $I_{G_j^1}(f,\mathbf1_{E_j}h_j^2)-I_{G_j^2}(f,\mathbf1_{E_j}h_j^2)$.
* The remaining terms are the signed individual integrals with $h_j^i$ on $E_j^i\setminus E_j^{3-i}$ and, for the full-graph singles, on $E_j^i$ itself.

This is an exact decomposition. In particular a matched pair before cutting need not have the same pulled-back domain. By (5.6) applied to the two lists and the perimeter inequality for intersections,
$$
 \sum_{\rm matched}w_j P(E_j)
 \le R_n+2C_*\ell_n C_P .
 \tag{6.6}
$$
The same upper bound holds for each list of one-sided differences.

**Term I.** Let $a_j=\|h_j^1-h_j^2\|_{\infty,A_j}$. The weight comparison in (4.6), the Hölder bound on $\widetilde\psi$ and the displacement of $F_j^i$ give
$$
 \sum_j a_j
 \le C\sum_j\|J_j^1-J_j^2\|_\infty
        +C\sum_j w_j(D_{n,\delta}\varepsilon^\xi)^\alpha
 \le C_{n,\delta}\varepsilon^{\xi\alpha}.
$$
Both tests have $C^\alpha(A_j)$ norm $\le Q_n w_j$. With $\theta=1-\beta'/\alpha$, interpolation gives
$$
 \|h_j^1-h_j^2\|_{C^{\beta'}(A_j)}
 \le C a_j^\theta (Q_n w_j)^{1-\theta}
$$
by taking the smaller of twice the supremum and the Hölder difference bound. Extend the difference with this norm and apply (5.2). The sum of the absolute values of Term I is bounded by
$$
 C Q_n^{1-\theta}\|f\|_s
 \left(\sum_j a_j\right)^\theta
 \left(\sum_j w_j(1+P(E_j)^\beta)^{1/(1-\theta)}\right)^{1-\theta}
 \le C_{n,\delta}\varepsilon^{\xi(\alpha-\beta')}\|f\|_s .
 \tag{6.7}
$$
Indeed $\beta/(1-\theta)=\beta\alpha/\beta'<1$, so (6.6) suffices.

**Term II.** Suppose first $b_n\varepsilon\le\varepsilon_0$. Bisect the common open set $E_j$ by Lemma 5.1 with exactly the same cuts on both source graphs. Each resulting base test is the restriction of the *same* $h_j^2$. The sum of the absolute values is at most
$$
\begin{aligned}
 4 Q_n (b_n\varepsilon)^\gamma\|f\|_u
       \sum_j w_j(1+P(E_j)/C_P)
 &\le C Q_n (R_n+C_*\ell_n)b_n^\gamma\varepsilon^\gamma\|f\|_u .
\end{aligned} \tag{6.8}
$$
This uses full-source-graph closeness in (4.6), not just closeness on the pieces surviving the cuts. If $b_n\varepsilon>\varepsilon_0$, bound the original two integrals by (6.4) and use $\varepsilon^{-\gamma}\le (b_n/\varepsilon_0)^\gamma$ and $|f|_w\le C\|f\|_s$. This costs a finite coefficient of $\|f\|_s$ only.

**Different domains and singles.** For the two mismatch lists, (5.7) bounds $\sum w_j v(E_j^i\setminus E_j^{3-i})$ by
$C C_* C_P D_{n,\delta}\delta^{-1}\varepsilon^\xi$.
For full-graph singles the last line of (4.6) bounds the corresponding sum by $D_{n,\delta}\varepsilon^\xi$, since $E_j^i\subset A_j$. Their perimeter sums are bounded by (5.6) and (6.6), also at arbitrarily small grazing scales. Use (5.8) on each list with $H=Q_n$. The total absolute contribution is at most
$$
 C_{n,\delta}\left(\varepsilon^{\xi/p}
             +\varepsilon^{\xi(1/p-\beta)}\right)\|f\|_s .
 \tag{6.9}
$$
Only the full-ball cells in (1b) require a multiplier for arbitrary Sobolev tests. Here the factors on the small sets are Hölder tests, so (5.2) suffices even for unbounded slice counts.

Divide by $\varepsilon^\gamma$. By (4.1) both (6.7) and (6.9) have nonnegative remaining powers of $\varepsilon$. Thus
$$
 \|P_S f\|_u\le C Q_n(R_n+C_*\ell_n)b_n^\gamma\|f\|_u
                       + C_{n,\delta,\varepsilon_0}\|f\|_s .
 \tag{6.10}
$$
All sums are absolutely bounded after the indicated pairing or subtraction. No bound here contains the number of components of $D$, of its inverse, or of a matching error set.

### Closing the estimates on the completion

At one step Theorem 5.4 gives membership of $P_T f$ for every smooth $f$. Equations (6.4), (6.5) and (6.10), with finite one-step constants, therefore give bounded extensions on both completions, agreeing under the injection. This proves the weak inequality in (6.1). For measurable domains one may use the equivalent norms of §5.2, or use measurable bisection directly in (6.4) and (6.8). Equations (5.6)–(5.8) already hold for measurable sets.

There is a small identification issue when applying the block estimates. For every fixed weak test, the right side of the one-step formula in (1a) extends to $\mathcal B$ as an absolutely convergent series by (6.4) and bisection. Consequently if an input in $\mathcal B$ has the same weak evaluations as a bounded function on the graphs, the output has the weak evaluations given by the geometric pullback of that function. Indeed each summand is a finite sum of allowed evaluations after bisection and the countable sum agrees with change of variables. Starting with smooth $f$ proves this for all powers or products by induction. Null parts of a previous graph stay null under its regular image. For full-ball Sobolev evaluations pass from smooth tests by density, since a bounded function defines a continuous functional there. Thus the block estimates just obtained apply to actual products, including when intermediate densities have jumps.

The two leading coefficients in (6.5) and (6.10) are respectively at most
$e^{o(n)}\Lambda^{-\beta n}$ and $e^{o(n)}\Lambda^{-\gamma n}$
by (4.7). Select a sufficiently large available $N$ that both are at most $\sigma^N/2$, then retain its atlas and scales. This gives (6.2) and (6.3). Choose $c_u>0$ small enough that $c_u B'_N\le\sigma^N/4$. We obtain
$$
 \|\mathcal L^N f\|_{\mathcal B}\le a\|f\|_{\mathcal B}+B_N|f|_w,
       \qquad a=3\sigma^N/4<1. \tag{6.11}
$$
Iteration uses $\sum_{i=0}^{r-1}a^{r-1-i}M_0^{iN}\le M_0^{rN}/(1-a)$ for $r$ blocks. The finitely many shorter remainders are bounded by the one-step norm. This proves (6.1).

### (2) Spectral consequences

By Theorem 5.4 and (6.1), the [two-norm theorem of Hennion](https://ems.press/content/serial-article-files/51142#page=42) gives $r_{\rm ess}(\mathcal L|\mathcal B)\le\sigma$. In detail, the image of the strong unit ball is relatively compact in the weak norm, and the coefficients of the strong and weak norms in the bound for the $k$th iterate are $C\sigma^k$ and $C M_0^k$. The former has $k$th root tending to $\sigma$. Constants are fixed by $\mathcal L$, and $\mu$ is invariant as a functional by continuity.

For a smooth input, $|\mathcal L^k f|_w\le C\delta^m\|f\|_\infty$ for all $k$ by the geometric identification. Applying (6.11) successively gives a bounded **strong** orbit for each such $f$. On any finite-dimensional spectral subspace outside the essential disk, the projection of smooth inputs is the entire subspace by density. Its commutation with $\mathcal L$ shows that every orbit in that subspace is bounded. Thus no eigenvalue has modulus greater than one and there are no Jordan blocks on the unit circle. Since $\mathcal L\mathbf1=\mathbf1$, the spectral radius is one.

Under (Mix), let $\Pi_z$ be the spectral projection for $|z|=1$. By quasi-compactness and semisimplicity just proved, for smooth $f,b$,
$$
 \langle \Pi_z f,b\rangle
 =\lim_{r\to\infty}\frac1r\sum_{k=0}^{r-1}z^{-k}
       \int f\,(b\circ T^k)\,d\mu
 =\begin{cases}\mu(f)\mu(b),&z=1,\\0,&z\ne1.\end{cases}
$$
Separation in Theorem 5.4 and density give the stated rank-one projection and exclude every other peripheral eigenvalue. The remaining spectral radius is strictly below one. Hence there are $C<\infty$ and $0<\rho<1$ with
$\|\mathcal L^k f-\mu(f)\mathbf1\|_{\mathcal B}\le C\rho^k\|f\|_{\mathcal B}$.
For smooth observables use Theorem 5.4 on both sides of the pairing. For observables of Hölder exponent $\zeta\in(0,1]$ approximate both by chart mollifications at scale $h$ with supremum errors $O(h^\zeta)$ and $C^1$ norms $O(h^{-1})$ for unit Hölder norm. The correlation error is $O(h^\zeta+\rho^k h^{-2})$. Taking $h=\rho^{k/3}$ gives exponential decay. $\square$

## 7. A projective cone for nearby sequences at $t=1$

Work on the fixed real space of Theorem 6.1. We describe the additional hypotheses and give a block argument. This replaces the earlier appeal to an unspecified higher-dimensional box-mixing lemma.

### 7.1. Definition and assumptions

Write $e=\mathbf1$, and set
$$
 X(g)=\delta^{-m}\|g\|_s+\delta^{\gamma-m}\|g\|_u .
$$
This is equivalent to $\|\cdot\|_{\mathcal B}$ at the chosen scale. For fixed $a_0>0$ let
$\mathcal D_\eta(D)$ consist of positive functions with
$|\log\psi(x)-\log\psi(y)|\le a_0|x-y|^\eta$ on $D$. Let $l_-(g),l_+(g)$ be the infimum and supremum over the averages
$$
 \mu(g),\qquad
 \frac{I_G(g,\psi)}{\int_B\psi j_G\,dx}
 \quad(G(B)\subset M,\ \psi\in\mathcal D_{\beta'}(B)).
$$
Including the common invariant mass as an average is a change to the original cone. It gives a shared normalization for a block of maps. For the pairs and nonempty $D$ of (5.1), take identical $\psi\in\mathcal D_\alpha(D)$ and put
$$
 \overline\psi_i=\frac{\int_D\psi j_{G^i}\,dx}{\int_D j_{G^i}\,dx},
 \qquad U(g)=\sup\varepsilon^{-\gamma}
 \left|\frac{I_{G^1}(g,\mathbf1_D\psi)}{\overline\psi_1}
        -\frac{I_{G^2}(g,\mathbf1_D\psi)}{\overline\psi_2}\right|.
$$
The denominators use all of $D$ even for graphs crossing the physical boundary. For $L>1$ and $A,c_0>0$, define the closed cone $\mathcal C$ by
$$
 l_+\le L l_-,\qquad
 \delta^{-m}\|g\|_s\le A l_-,\qquad
 \delta^{\gamma-m}U(g)\le c_0 A l_- . \tag{7.1}
$$
Choose $A>\delta^{-m}\|e\|_s$ and $c_0 A>\delta^{\gamma-m} U(e)$ strictly. All quantities are finite by §8. This cone in the distribution space tests positivity of averages. It contains a neighborhood of the constant density and can contain signed elements. The projective distance below uses its order, including when applied to nonnegative densities.

**(Seq) Uniform geometry and continuity.** Take a family satisfying (G1) on a common collision space with the **same** invariant probability $\mu$. Fix $T$ in this family satisfying (Mix). For the unbounded set of lengths in (G3+ d), require a common atlas and scales at each length and uniform (A), (4.3)–(4.7) for the single maps and the mixed blocks. Thus at each listed $n$ the full-ball hypotheses for the $n$-step map must hold for every word of length $n$ from the family, with constants independent of the word. It does not suffice to check powers of the individual maps. Select $N$ jointly by §6 and keep its atlas and norms. This yields (6.11) with common $a<1,B_N$ for every length-$N$ block. Require inverse maps to approach the reference in the following sense as $S$ approaches $T$ in the family:
$$
 \sup_G\int_{\{x:Gx\in M\}}
 \operatorname{dist}\big(S^{-1}Gx,T^{-1}Gx\big)j_G(x)\,dx
       \longrightarrow 0 . \tag{7.2}
$$
Use a bounded metric on the common compact space. For instance, uniform convergence off each fixed singular tube of $T^{-1}$ suffices by (4.2), first keeping that tube fixed, then shrinking it. We make no assertion that a given table variation satisfies (Seq).

### 7.2. Contraction

**Theorem 7.1.** Under (Seq), there is a neighborhood of $T$ in the family and a block length $k_*$ such that every product of $k_*$ operators from that neighborhood maps $\mathcal C\setminus\{0\}$ into a subset of projective diameter at most $\log 9$ in $\mathcal C$, with contraction factor at most $1/2$. Sequences made of such blocks have exponential loss of memory for equal-mass densities in $\mathcal B$, tested against $C^\alpha$ observables. The cone assertion is at block times.

*Proof.* By §8, for some $0<r<R$,
$$
 \mathcal K_r\subset\mathcal C\subset\mathcal K_R,\qquad
 \mathcal K_s=\{g:\mu(g)\ge0,\ X(g-\mu(g)e)\le s\mu(g)\}.
 \tag{7.3}
$$
We first prove that a long nearby product contracts $\ker\mu$ in the strong norm as much as needed.

Let $\mathcal L_S$ denote the one-step operator for $S$. Equation (7.2) gives
$|(\mathcal L_S-\mathcal L)f|_w\to0$ for smooth $f$, uniformly over the weak tests by their supremum bound. The uniform weak bound and density extend this convergence to each fixed weak element. Theorem 5.4 gives finite nets in the weak norm for the strong unit ball. The uniform weak bound applied to the net errors gives
$$
 \sup_{\|f\|_{\mathcal B}\le1}|(\mathcal L_S-\mathcal L)f|_w\longrightarrow 0 .
$$
For any fixed integer $j$, the same convergence holds for all nearby products $P_j=\mathcal L_{S_j}\cdots\mathcal L_{S_1}$ relative to $\mathcal L^j$. Telescope the difference with the factors after a changed map bounded on the weak space and earlier reference powers bounded on the strong space.

Let $P_0=I$. For $\mu(f)=0$ iteration of (6.11) on mixed blocks gives
$$
 \|P_{sN} f\|_{\mathcal B}
 \le a^s\|f\|_{\mathcal B}
       + B_N\sum_{i=0}^{s-1}a^{s-1-i}|P_{iN} f|_w .
$$
With reference powers the right side divided by $\|f\|_{\mathcal B}$ tends to zero, since $|\mathcal L^{iN} f|_w\le C\rho^{iN}\|f\|_{\mathcal B}$. First take $s$ large and then shrink the neighborhood for the finitely many $iN$ above. Norm equivalence at the fixed scale gives
$$
 X(P_{k_*} f)\le \frac{r}{2R}X(f)\quad(\mu(f)=0),\qquad k_*=sN. \tag{7.4}
$$
Since every factor preserves $\mu$ and fixes $e$, (7.3)–(7.4) send $\mathcal C$ into $\mathcal K_{r/2}$. For unit-mass $g,h\in\mathcal K_{r/2}$ we have $\mu(3h-g)=2$ and
$X((3h-g)-2e)\le2r$. Thus $3h-g,3g-h\in\mathcal K_r\subset\mathcal C$. Every nonzero cone element has positive mass by (7.3). Writing
$M(g/h)=\inf\{b>0:bh-g\in\mathcal C\}$,
the Hilbert distance $\log(M(g/h)M(h/g))$ is therefore at most $\log9$ on the nonzero image. The [Birkhoff contraction theorem](https://arxiv.org/pdf/1304.7921#page=9) gives the factor $\tanh((\log9)/4)=1/2$ for pairs at finite distance. The first block brings even initially incomparable nonzero elements to finite distance.

For equal-mass $g,h$, iterate (7.4) on $g-h$ and bound a remaining product shorter than $k_*$ by the uniform one-step bound. For any admissible prefix and test $b$ this gives
$$
 |\langle P_k(g-h),b\rangle|\le
      C(r/(2R))^{\lfloor k/k_*\rfloor} X(g-h)\|b\|_{C^\alpha}.
$$
For smooth input densities the left side is the difference of expectations of $b\circ S_k\circ\cdots\circ S_1$ by invariance and §6. For example, $e+u$ with $\mu(u)=0$ and sufficiently small $\|u\|_{C^1}$ is a positive probability density in $\mathcal K_r$ by Theorem 5.4. Its geometric images stay nonnegative, with the cone inclusion at block times. The distance is computed in the order (7.1). This argument does not require projective contraction by a single collision. $\square$

## 8. Cone norm and the two anisotropic tests

**Theorem 8.1.** With the strict choices in §7, (7.3) holds and the order-unit norm
$$
 \|g\|_*=\inf\{\lambda>0:\lambda e+g,\lambda e-g\in\mathcal C\}
$$
is equivalent to $X(g)$ at the fixed scale. We do not assert uniformity as the scale tends to zero.

*Proof.* A positive log-Hölder test rescaled to have average one on its domain has supremum bounded by $\exp(a_0(2\delta)^\eta)$ and Hölder seminorm bounded by a constant depending on $a_0,\eta,\delta$. This follows by the log bound and the mean value theorem for the exponential. Thus $\beta'>\beta$, (5.2) and the density bounds give uniform continuity of the full-ball averages in $X$. The additional functional $\mu$ is continuous by Theorem 5.4.

For the paired tests rescale so $\overline\psi_1=1$. Since $|j_{G^1}-j_{G^2}|\le C\varepsilon$ and both densities are bounded below, one has $|\overline\psi_2-1|+|1/\overline\psi_2-1|\le C\varepsilon$ uniformly even for small $|D|$. Indeed the numerator differences and the denominator differences are both $O(\varepsilon |D|)$ before division. The common test comparison in (5.1) and (5.2) for the normalization error imply
$$
 U(g)\le C\big(\|g\|_u+\varepsilon_0^{1-\gamma}\|g\|_s\big).
$$
Conversely a real $C^\alpha(D)$ unit test is the difference of $\psi+2+a_0^{-1}$ and $2+a_0^{-1}$, both in $\mathcal D_\alpha(D)$ by the lower bound and the Lipschitz constant of the logarithm on their ranges. Their averages are uniformly bounded, and undoing the normalizations costs the same $O(\varepsilon)$ relative error. Thus
$\|g\|_u\le C(U(g)+\varepsilon_0^{1-\gamma}\|g\|_s)$.

The inequalities (7.1) define a closed convex cone by subadditivity on the left and superadditivity of $l_-$. The second inequality gives $l_-\ge0$, and $l_-\le\mu(g)$. The bounds just proved imply $X(g)\le C\mu(g)$ on $\mathcal C$, so it is pointed and contained in $\mathcal K_R$ for large $R$. Every defining average equals one on $e$. The strict inequalities at $e$ and the uniform continuity bounds put an $X$-ball about $e$ inside $\mathcal C$, which by scaling gives the other inclusion of (7.3). The same ball gives $\|g\|_*\le C X(g)$. Finally if $\lambda e\pm g\in\mathcal C$, then
$2 X(g)\le X(\lambda e+g)+X(\lambda e-g)\le 2C\lambda$.
Taking the infimum proves the reverse bound. $\square$

## 9. Reproducible checks and numerical context

[verify_estimates.py](verify_estimates.py) checks the exponents in (6.7) and (6.9), the model examples and the cone diameter calculation. For the parameters of (4.1), the two gains before division by $\varepsilon^\gamma$ are $1/15$ and $1/25$ respectively, with $\gamma=1/25$. In (3.1) the lower bounds $V_k$ on the inverse lengths at $k=4,16,64,128$ are $46.080000$, $935.418685$, $16007.846627$, $64775.922601$. The corresponding upper bounds $b(1+V_k)$ on the weighted lengths are $2.942500$, $3.657885$, $3.908410$, $3.953670$. These are bounds from the model, not measurements of billiard singularities.

The following numerical context from the original submission is retained. [probe_3d_billiard.py](probe_3d_billiard.py) uses the [Nándori–Tóth configurations, Table 1](https://arxiv.org/pdf/2612.15017#page=11). Their geometric results supply the finite-horizon examples. A finite orbit cannot certify finite horizon, much less (A), (G3+) or (Seq). [probe_results.json](probe_results.json) was reproduced byte for byte in a single-core rerun. [probe_tables.py](probe_tables.py) generates and checks these tables. See [README.md](README.md) for commands.

### Table 1. Orbit summaries

There are 20,000 recorded collisions per configuration after 200 warmup steps, with seed 42. The closest-pair search uses center shifts in $\{-1,0,1\}^3$ including nontrivial self-copies. Indices start at zero. All displayed gaps are rounded floating-point values. The expansion statistics are computed from $I+\tau B^+$ in the code. The naive spread is the standard deviation of the log determinants divided by the square root of the sample length, without a correction for temporal dependence. The comparison factor $1+2\tau_{\min}K_{\min}$ is a normal-incidence benchmark. Its power exceeding 16 gives no certified block length for Theorem 6.1.

| Metric | 7balls_T3 | 8equal_T3 |
|---|---:|---:|
| Spheres | 7 | 8 |
| Closest gap, pair and shift | 1.473170e-04 [1, 5, [-1, 0, 0]] | 2.034433e-03 [1, 7, [1, 0, -1]] |
| Curvature range | [2.0008, 4.9164] | [3.7879, 3.7879] |
| Flight time, min / mean / max | 0.00064 / 0.16345 / 1.38469 | 0.00250 / 0.21745 / 1.74384 |
| Smallest incidence cosine | 0.00573 | 0.00873 |
| Log determinant, mean / naive spread | 1.9346 / 0.0076 | 2.3037 / 0.0086 |
| Small eigenvalue, min / percentile 1 / median | 1.0121 / 1.0831 / 1.9758 | 1.0410 / 1.1074 / 2.3178 |
| Comparison factor | 1.0005895 | 1.0154124 |
| First power exceeding 16 | 4705 | 182 |
| Near misses, maxima at 0.001 / 0.01 | 2 / 4 | 2 / 3 |

The ray search uses a finite box of copies, with no recorded orbit fallback beyond radius two. A near miss in this statistic requires the perpendicular projection of the center to lie strictly inside the flight segment. A change in floating-point implementation may change long individual trajectories.

### Table 2. Labels from 16 local disks per table

For a grid of side 61 and disk seed 100 each entry is the maximum and mean number of distinct sampled labels, followed in parentheses by the maximum edge statistic. Labels encode the sequence of obstacle indices and shifts in the simulation, whose positions are wrapped into the unit cube after each collision. The edge statistic is the largest four-neighbor edge count of any one label on a disk, multiplied by the mesh size and $\pi/4$ and divided by the disk radius. The grid orientation can bias this statistic.

| Table | Radius | 1 hit | 2 hits | 3 hits | 4 hits |
|---|---:|---:|---:|---:|---:|
| 7balls_T3 | 0.02 | 5 / 1.31 (6.388) | 17 / 4.69 (6.597) | 57 / 23.00 (6.388) | 238 / 110.88 (6.021) |
| 7balls_T3 | 0.005 | 2 / 1.12 (6.388) | 4 / 1.50 (6.388) | 9 / 2.88 (6.388) | 34 / 10.25 (6.388) |
| 7balls_T3 | 0.001 | 1 / 1.00 (6.388) | 2 / 1.06 (6.388) | 3 / 1.19 (6.388) | 8 / 2.12 (6.388) |
| 7balls_T3 | 0.0002 | 1 / 1.00 (6.388) | 1 / 1.00 (6.388) | 1 / 1.00 (6.388) | 2 / 1.12 (6.388) |
| 8equal_T3 | 0.02 | 4 / 1.94 (6.388) | 27 / 9.38 (6.388) | 166 / 65.69 (5.550) | 703 / 362.00 (4.346) |
| 8equal_T3 | 0.005 | 2 / 1.12 (6.388) | 8 / 2.25 (6.388) | 47 / 10.94 (6.388) | 322 / 73.56 (5.760) |
| 8equal_T3 | 0.001 | 1 / 1.00 (6.388) | 2 / 1.12 (6.388) | 4 / 1.81 (6.388) | 20 / 5.69 (6.388) |
| 8equal_T3 | 0.0002 | 1 / 1.00 (6.388) | 1 / 1.00 (6.388) | 1 / 1.00 (6.388) | 7 / 1.75 (6.388) |

### Table 3. Grid sensitivity on the first four disks

Radius $0.005$, four collisions. The mean edge statistic uses each disk's maximum rounded to three decimals as stored in the JSON.

| Table | Grid | Labels, max | Labels, mean | Edge statistic, max | Edge statistic, mean |
|---|---:|---:|---:|---:|---:|
| 7balls_T3 | 41 | 13 | 6.75 | 6.440 | 5.871 |
| 7balls_T3 | 81 | 16 | 7.50 | 6.362 | 5.841 |
| 7balls_T3 | 121 | 17 | 7.75 | 6.336 | 5.825 |
| 8equal_T3 | 41 | 85 | 38.75 | 5.576 | 4.280 |
| 8equal_T3 | 81 | 116 | 51.25 | 5.537 | 4.300 |
| 8equal_T3 | 121 | 132 | 57.25 | 5.524 | 4.339 |

The maximum label count for the eight-ball table changes from 85 to 132. Sampling can miss narrow pieces, a label can occur on disconnected pieces, and shifts can change at a coordinate seam. Membership of these test disks in the admissible cone family has not been checked. We infer neither upper nor lower bounds on the local topological complexity or the perimeter sums of §4 from these data.

### Table 4. Sum of widths removed in successive planar cuts

Starting from an inscribed regular 1024-gon, the program rotates the cut normal by $\pi(3-\sqrt5)$ per step and shaves the specified fraction of the current directional width. Columns give the numbers of cuts.

| Shave fraction | 50 | 200 | 500 | 2000 |
|---:|---:|---:|---:|---:|
| 0.05 | 4.4253 | 12.0383 | 16.5141 | 17.4472 |
| 0.01 | 0.9903 | 3.8151 | 8.8651 | 25.3064 |

These finite sums illustrate subdivision costs. They make no assertion about an infinite sequence.

## 10. What remains open in this submission

* The central geometric question is whether a multidimensional table admits the test atlas and **simultaneous** full-ball estimates of (4.2)–(4.7). In particular, one must control extension overlap, distortion, the weighted perimeter sum of the original cells and the matching losses. Equation (5.6) controls the additional cost of an arbitrary domain once those data are available. Neither the regularity of a single obstacle nor the former count $K_n^\pm$ verifies the package here.
* A spectral gap uses (Mix). The sequential statement further requires (Seq), a common measure and uniform bounds for mixed products near a reference. We have not established those hypotheses for a changing family of multidimensional tables or proved a higher-dimensional box-mixing theorem.
* Nonconstant thermodynamic weights remain outside the result. In particular the true bundle Jacobian on test graphs, its multiplier estimates, preservation of the strong completion, a weighted spectral interval, pressure and equilibrium states remain unresolved here. There is no conclusion about maximal entropy, flows or hard-ball gases.

## References

* V. Baladi and M. F. Demers, [Thermodynamic formalism for dispersing billiards](https://arxiv.org/abs/2009.10936), *J. Mod. Dyn.* 18 (2022), 415–493.
* P. Bálint, N. Chernov, D. Szász and I. P. Tóth, [Geometry of multi-dimensional dispersing billiards](https://www.numdam.org/article/AST_2003__286__119_0.pdf), *Astérisque* 286 (2003), 119–150.
* P. Bálint and I. P. Tóth, [Exponential decay of correlations in multi-dimensional dispersing billiards](https://doi.org/10.1007/s00023-008-0389-1), *Ann. Henri Poincaré* 9 (2008), 1309–1369.
* M. F. Demers and C. Liverani, [Projective cones for sequential dispersing billiards](https://arxiv.org/abs/2104.06947), *Commun. Math. Phys.* 401 (2023), 841–923, and [Recent Progress in the Application of Transfer Operators to Dispersing Billiards](https://arxiv.org/abs/2606.10155), Problem 8.12.
* P. Nándori and I. P. Tóth, [Explicit examples of dispersing billiards on the torus with finite horizon and no corner points](https://arxiv.org/abs/2612.15017), §1.2, Theorems 4.2–4.3 and Table 1.
* F. Maggi, *Sets of Finite Perimeter and Geometric Variational Problems*, Cambridge University Press (2012), for $BV$ variation, reduced boundaries and elementary perimeter inequalities.
* H. Hennion, [Sur un théorème spectral et son application aux noyaux lipchitziens](https://doi.org/10.1090/S0002-9939-1993-1129880-8), Proc. Amer. Math. Soc. 118 (1993), 627–634, in the [two-norm formulation of Lee and Sun, Theorem 7.3](https://ems.press/content/serial-article-files/51142#page=42).
* G. Birkhoff, *Extensions of Jentzsch's theorem*, Trans. Amer. Math. Soc. 85 (1957), 219–227, for Hilbert-metric contraction.
