# D. Relative comparison on growing classical squares

**Proved.** This is the integrated argument of [C3, Proposition 7.1, Lemmas 7.2–7.4, (7.12)–(7.15), Lemma 13.2] for (C.3). We include the support and integration details because the cutoff radius and the cap on the covering list are different here. Only a positive **ordinary** reference law is used. No inference of positivity from the signs of individual covering activities is needed.

Write \(V\) for the number of sites in the terminal torus, \(p=p_0,\ t=t_0=p/\sqrt H\), and \(R=R_0\) the terminal mesh. We use sufficiently large squares, with side a multiple of \(2B_T\), where \(B_T\) will be a fixed dyadic integer determined by \(H\). All requirements on \(H\) precede the lower bounds on the periods. We prove that the two integrals with volume scalars removed obey
\[
 \left|\log\frac{\int e^{X_2}\Xi_2\,dq}{\int e^{X_1}\Xi_1\,dq}\right|
                  \le C_H V\varepsilon_K
 \quad\text{when }C_H V\varepsilon_K\text{ is sufficiently small}.
                                                               \tag{D.1}
\]
Here \(dq\) denotes product normalized area. Recall that the actual observed densities on the ordinary side are strictly positive, hence so are both complete covering sums.

## D.1 Integration of kinetic rows

Use \(e^X\Xi=e^{X_1}\Xi_1\) as base density, with integral \(Z\) and normalized law \(\mu\). It is reflection positive across any link seam of the terminal square. Indeed in the microscopic measure each bond across a reflecting boundary has kernel \(e^{b_N x\cdot y}\), positive semidefinite by its convergent expansion in tensor powers. The weights on either half are reflections of each other. Expanding all crossing factors therefore gives nonnegative sums of squared half-integrals for a test and its reflected conjugate. The seam between blocks lifts to a seam at each earlier layer. Conditional on the input the observation kernels in the two halves are independent and related by the same reflection, including the tag rule. Averaging a half test over its observations on that half thus proves the assertion successively. The scalar factors removed from the law are immaterial.

Let \(Y_e\ge0\) be the direct and second-channel kinetic contributions in (IV.2) times \(b_0\), grouped by unoriented edge. They have a common stencil radius \(D_1\le C_L R\), including all mask reads. The exponent satisfies
\[
  X=-\sum_e Y_e+X_{\rm rem},\qquad |X_{\rm rem}|\le C_L V,\qquad
  |X_{\rm rem}(q)-X_{\rm rem}(q')|\le C_L n                   \tag{D.2}
\]
when only \(n\) sites are changed. The polynomial size on a mask per anchor is bounded by \(C_L(Ht^4+t^2)\) including the higher slots by (IV.4). Converting to a sum of all absolute suprema of terms reading a site costs fixed powers of \(R\), using the path and load margins. These products tend to zero and the same holds for the regular cap. A changed mask was counted among the reads, so (D.2) holds without differentiating an indicator. Also \(|\Xi|\le e^V\) by the covering cap, and
\[
                              Z\ge e^{-C_L V\log H}.
\]
For the latter restrict every spin to one cap of chordal radius \(c/\sqrt H\) about a fixed pole. Its area is at least \(c'/H\), all masks are on, \(\Xi=1\), and the kinetic cost is \(O_L(V)\).

For any set \(I\) of rows we have
\[
 \mathbb E_\mu e^{\vartheta\sum_{e\in I}Y_e}
    \le e^{C_L |I| B_T^2\log H},\qquad
              \vartheta=1-C_L D_1/B_T .                       \tag{D.3}
\]
To prove the tile bound used here, tile the torus by \(B_T\)-squares, placing each test in coordinates reflected alternately along each axis. For a nonnegative test on one tile use as its size the expectation of its product over all tiles in these coordinates, raised to the reciprocal of the tile count. The expectation of a product of individual tests is at most the product of their sizes. For a proof take first strictly positive bounded tests and divide each by its size. Among arrays using this finite collection of normalized tests choose one maximizing the expectation. Reflection positivity and Cauchy–Schwarz across any seam bound its expectation by the geometric mean of those for the two reflected halves. Both must be maximizers. In one direction treat transverse rows of tests as letters. Reflect a half containing a longest run of equal letters and with a seam at an end of the run if it has at most half the cyclic length. This increases the run unless the cycle is already constant. If the run has more than half the length reflect a half contained in it. Make the array constant along that direction, then along the other without losing the first constancy. Both tile counts are even, so the placement conventions agree under reflection. The resulting expectation is one. Removing positive regularizations proves the bound for nonnegative tests.

Keep those \(e\in I\) whose complete stencils are in the interior of a tile, with margin \(D_1\). On each occupied tile use the exponential of the sum of its kept rows. Copying that test throughout gives the exponential of a subset of the \(Y_e\)'s without repetition by reflection covariance. Removing any such subset from the action costs at most \(e^{C_L V\log H}\) in expectation by (D.2) and the two normalization bounds. The tile size is therefore at most \(e^{C_L B_T^2\log H}\). There are at most \(|I|\) occupied tiles. Average over the \(B_T^2\) translated grids and use Hölder. Every row is kept for a fraction at least \(\vartheta\) of the translations. This proves (D.3).

## D.2 Replacing regions

Use maximum distance between sites. Choose \(d\) a sufficiently large fixed multiple of \(D_1+1\), increasing \(D_1\) to be comparable with \(R\) if necessary. Define
\[
 f(x)=\max_{e\ni x}|d_e q|,\qquad a=\epsilon t
\]
for a small constant \(\epsilon>0\). Mark all sites of each square of integer radius at most a quarter of the period, including zero, on which the average of \(f\) exceeds \(a\). Let \(U\) be the union of these squares. Dilate \(U\) by \(d\) and take connected components for maximum-distance-one adjacency. Retain those components \(E_C\) which contain a bad edge. Every bad edge is in exactly one of them, with a collar, and distinct components are nonadjacent. Denote the resulting partition of the original bad edges by \(D_C\).

There is a measurable spherical extension of the values on \(U^c\) to all sites with chords at most \(C a\) between neighbors. Here are the details. At each exterior point every allowed square containing it has average gradient at most \(a\). On a square of radius \(r\) the average distance to the vector average of the spins is at most \(C r\) times the average \(f\), by summing horizontal-then-vertical paths for all ordered pairs. For two nested such squares with radii in ratio at most two this also bounds the difference of their averages using the larger square. Starting at each point use doubled radii up to their separation, and compare the two resulting squares via an enclosing square of comparable radius. The geometric sum gives
\[
              |q_x-q_y|\le C a\,{\rm dist}(x,y)
                            \quad (x,y\in U^c).
\]
If a required radius is beyond the allowed maximum, use the bounded diameter of the sphere and the lower period bound \(C/a\).

Extend each Euclidean component to the continuous flat torus by the infimum of distance cones of that Lipschitz constant anchored at the prescribed values. Normalize the vector where distance to the exterior data is at most \(c/a\), choosing \(c\) to keep its length at least \(1/2\). Use a square mesh of width comparable to \(c'/a\), with \(c'\) sufficiently smaller than \(c\), rounding the number of intervals on the torus. Keep the normalized map on every closed box meeting the prescribed data. Give unassigned vertices one fixed direction and join unassigned edges by measurably chosen shortest arcs. After rescaling each remaining square to unit size, its boundary map has bounded Lipschitz constant. The antipodal image of that boundary can be covered by \(C/\eta\) spherical caps of radius \(\eta\), of total area at most \(C\eta\). Thus, for small fixed \(\eta\), some point \(p_*\) of a fixed finite fine net stays at distance at least \(\eta\) from that image. On a disk with boundary map \(g(\theta)\) fill by normalizing \((1-r)p_*+r g(\theta)\). Its denominator is uniformly positive and its angular Lipschitz bound is \(O(r)\), giving a bounded Lipschitz constant. Use the radial bi-Lipschitz map between the unit disk and square obtained by rescaling by the inverse maximum norm of the radial unit vector. The choices agree on edges, and ordering the net makes the construction measurable. When there are no prescribed sites use a constant extension. This proves the extension estimate.

On the sites of each \(E_C\) independently sample spins in caps of radius \(c''t\) centered on this extension. For \(\epsilon,c''\) small enough this makes all changed chords less than \(t\). Boundary chords use the unchanged data in the collar. Replacing any subfamily therefore removes exactly its bad edges and produces no new ones. The joint sampling density for \(n\) changed sites is at most \(e^{C n\log H}\) relative to product area.

For a union \(E\) of replaced components, \(|E|=n\), let \(I_E\) comprise all rows at distance at most \(2D_1+2\) from \(E\). All changed rows belong to \(I_E\), its count is \(\le C d^2 n\), and all its stencils are within \(d/2\) of \(E\). If \(q'\) is the result of the replacements, then
\[
       \sum_{e\in I_E}Y_e(q)\ge c p^2 n/d^2,\qquad
       \sum_{e\in I_E}Y_e(q')\le C_L d^2 p^2 n .               \tag{D.4}
\]
For the first bound greedily take disjoint generating squares of \(U\) in these components, largest first. The triples of the chosen squares with a one-site margin cover all the generating squares. After dilation the volume is at most \(C d^2\) times the total chosen area, also for radius zero. In each chosen square the sum of \(f\) exceeds \(a\) times its area. If at least half the sum comes from \(f>t\), the direct linear energy gives at least \(c H a^2\) per site on average. Otherwise use Cauchy–Schwarz on the quadratic branch for the same bound. Each incident edge is used at most twice. For the second bound every chord read in these stencils after replacement is small. Other components' marked sites are at distance at least \(d\), the unchanged exterior has small gradients and the replacements obey the stated bound. Each row costs at most \(C_L Ht^2\) by exponential summability. This proves (D.4).

Choose \(B_T\) dyadic comparable with \(d^6\) with sufficiently large multiplier. Then \((1-\vartheta)C_L d^2<c/(4d^2)\) for large \(H\). Choose \(P_0\) large enough that \(p^2/d^2\) dominates \(d^2 B_T^2\log H\) with ratio tending to infinity. The powers here are fixed before this choice. For any measurable set \(\mathcal Q\) of original configurations allowing a specified family of regions with union \(E\), (D.2)–(D.4) imply
\[
 \frac1Z\int_{\mathcal Q} e^{X(q)}
              \mathbb E_{\rm fill|q}\Xi(q')\,dq
                         \le e^{-c' p^2 n/d^2}.                \tag{D.5}
\]
Indeed \(X(q)-X(q')\le C_L n-3cp^2 n/(4d^2)+\vartheta\sum_{I_E}Y_e(q')\). Bound the fill density by \(e^{C n\log H}\). The complete \(\Xi(q')\) is nonnegative, so drop all remaining restrictions on \(q'_E,q_{E^c}\) and integrate the old \(q_E\) with measure of total mass one. The result uses (D.3) at the new configuration. The choice of \(p\) pays this cost. This argument requires no inverse to the replacement map.

## D.3 Exact expansion and summation

Keep the regions and their inventories fixed at the **original** configuration throughout the following recursion. Let \(\mathcal I\) index the retained regions and \(q(I)\), \(I\subseteq\mathcal I\), be the configuration with exactly the regions outside \(I\) filled as above. Its bad edges are \(\bigsqcup_{C\in I}D_C\). In a covering family at \(q(I)\) join labels if they meet the same active \(E_C\), \(C\in I\). Each connected group \(U\) then covers all bad edges of every active region it meets. Enlarge its support \(S_U\) to include those entire regions and put \(W_i(U;I)=\prod_{\ell\in U} k_{i,\ell}(q(I))\). Group supports are disjoint. Conversely the possible groups can be enumerated as internally compatible connected lists satisfying these inventory requirements, and compatible groups covering all active regions reconstruct a full family. This uses the fact that any label carrying an inventory meets its region on the support of that edge.

For the base law write \(\Xi(I;S)\) for the complete sum over groups avoiding a set \(S\) disjoint from the active regions. Write \(\Xi_i(I)=\Xi_i(q(I))\). For a compatible subfamily \(B\) of groups put \(S_B=\bigcup_{U\in B}S_U\), and denote its covered regions by \(C_B\). Then
\[
 \begin{split}
 \Xi(I;S)&=
  \sum_{\substack{B\ {\rm compatible}\\ S_U\cap S\ne\varnothing\ (U\in B)}}
   (-1)^{|B|}\prod_{U\in B}W_1(U;I)\,
                          \Xi(I\setminus C_B;S_B),\\
 \Xi_2(I)-\Xi_1(I)&=
  \sum_{\substack{B\ {\rm compatible}\\ B\ne\varnothing}}
    \prod_{U\in B}\big(W_2(U;I)-W_1(U;I)\big)\,
                          \Xi(I\setminus C_B;S_B).
 \end{split}                                                  \tag{D.6}
\]
The empty \(B\) in the first line gives the unrestricted base sum. Expand the avoidance product by inclusion-exclusion for the first identity and the change of weights in a full family for the second. Once the marked groups are chosen, the remaining family avoids \(S_B\). Filling \(C_B\) changes no argument, eligibility test or inventory of that remaining family. Conversely reinserting the groups at the original spins gives the original family. This proves (D.6), including the restriction on the next forbidden set. These manipulations of countable lists are absolutely convergent by (IV.9) for each period. In particular no signed restricted sum appears in a denominator.

Start with the second identity for \(I=\mathcal I\) and apply the first to each remaining restriction, until all terms end in a complete base \(\Xi(q')\). Each nonempty generation consumes an active region, so this is finite in depth. Put
\[
 d_\ell=\|k_{2,\ell}-k_{1,\ell}\|_\infty,\qquad
 z_\ell=\|k_{2,\ell}\|_\infty+\|k_{1,\ell}\|_\infty .
\]
Telescope each first-generation group difference. Mark the changed label of that group, with cost \(d_\ell\), and use cost \(z_\ell\) on every other label. The term ends in a positive complete covering sum. Record the consumed regions by their exact site sets. Each possible collection of labels, groups, marks and region sets has a measurable domain \(\mathcal Q\) of original configurations. All labels, even those evaluating to zero, are enumerated with the same support and inventory, keeping eligibility inside the weight. Thus the combinatorial choices depend only on the original regions and inventories, before sampling filled values. Bound the marked and ordinary weights by their suprema, average over the samples and use (D.5). It assigns cost \(e^{-c' p^2 |E_C|/d^2}\) to each consumed region.

For clarity about counting, use a forest on the original labels and the consumed region sets. Inside each group use one deterministic spanning tree of its label-to-region incidences. Connect each group of a later generation by one edge to a group of the previous generation whose enlarged support it meets, using a fixed choice of intersecting constituents. Distinguish the two types of edges. Root the forest at the first-generation marked labels. No consumed region occurs twice. No label occurs twice since its nonempty fixed inventory loses its active region at first use. Contracting the internal edges recovers all groups and their generation by distance from the roots. Thus the records distinguish the terms to be integrated. The still active regions are determined by the original configuration and need no further count.

A label has size \(s_\ell\) and support at most \(C_L R^2 s_\ell\). A region has size its cardinality and is a connected animal in a bounded-degree lattice. The number with \(j\) sites containing a fixed site is at most \(C^j\) by a traversal of a spanning tree. The sum per site of both types of unmarked cost times \(e^{2\,{\rm size}}\) is at most \(1/(16 C_L R^2)\) for \(H\) large, by (IV.9) and the region price in (D.5). Thus, given a root of size \(s\), summing one intersecting child including either edge type and the allowance for its descendants costs at most \(s/4\). Induction using the exponential for unordered children as in II.1 bounds the total descendant sum by \(e^s\). Dropping disjointness after taking these absolute bounds and summing over nonempty unordered distinct roots gives
\[
     Z^{-1}\int e^X|\Xi_2-\Xi_1|\,dq
                \le \exp\left(\sum_\ell e^{2s_\ell}d_\ell\right)-1 .
                                                               \tag{D.7}
\]
By (C.3) the exponent on the right is at most \(C_H V\varepsilon_K\). Finally \(e^{X_2-X_1}\) is between \(e^{\pm C_H V\varepsilon_K}\), and \(\Xi_2\) is positive. Applying (D.7) before taking the logarithm gives (D.1).
