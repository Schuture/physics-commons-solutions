# 18. Bounding the graphs and obtaining the linewidth

**Proved.** We establish (17.5). The estimates below are for the full sum at orders growing as a large multiple of $|\log\kappa|$. A bound for each fixed order would not suffice for the inverse in (17.6).

## 18.1 An elementary shell bound

Keep the definitions of Section 17. Set
$$
   b(q)=\eta |r(q)|\,\mathbf1_{\{|q|\le3\kappa\}},\qquad
   v=\kappa^d\delta=\eta\kappa^{d-2}=h\kappa^{2d+4},\qquad
   \mathscr L=1+|\log\kappa|.
$$
This use of $b$ is local to the graph bounds. In the estimates here Lebesgue integration can include or omit $(2\pi)^{-d}$ at a cost of fixed constant factors. By the radial estimates of Section 17.1,
$$
       \|b\|_\infty\le C,\qquad
       \int b\le C v\mathscr L,\qquad
       \int b^2\le C v .
 \tag{18.1}
$$
Along each radial direction the corresponding integrals of $b(\kappa x)$ in the scalar radius on $[0,3]$ are bounded by $C\delta\mathscr L$ and $C\delta$ respectively. Indeed near the root use the radial real variable for $S=0$ with absolute inverse bound $C/(|s|+\delta)$ and a factor $\delta$ for the normalized multiplier. Away from the root use $O(\delta)$. Here $|\log\delta|\le C\mathscr L$.

For arbitrary signs the following strict gain holds in $d=2,3$:
$$
 \sup_a\iint b(q)b(q')b(a\pm q\pm q')\,dq\,dq'
                              \le C v^2\kappa^{1/8}.
 \tag{18.2}
$$
Rescale by $\kappa$. Outside $\big||x|-1\big|\le\kappa$ we have $b(\kappa x)\le C\delta/\kappa$, since the real denominator in (17.2) differs from $|x|^2-1$ by $O(\kappa^2)$ on the support. If any one factor is outside that annulus, bound it by this supremum and integrate the other two by (18.1), using the two corresponding arguments as variables. This costs $C v^2\mathscr L^2\delta/\kappa$ before rescaling back the target bound, i.e. in the original $dq\,dq'$ integral.

If all three are within the annuli, the two angular directions $\omega,\omega'$ satisfy
$$
           \big||a/\kappa\pm\omega\pm\omega'|-1\big|\le3\kappa.
$$
Their product surface measure on this set is $O(\kappa^{1/4})$ uniformly. Where $|a/\kappa\pm\omega|\le\sqrt\kappa$ the first direction is confined to a cap of surface measure $O(\kappa^{(d-1)/2})$ by its diameter. Else square the displayed condition. The projection of the second direction on a fixed unit vector for that first direction lies in an interval of length at most $C\sqrt\kappa$. On the circle any such band has length at most a constant times the square root of the interval length by the cosine parametrization. On the two-sphere use uniform height. Now integrate the first two radial factors using the uniform radial bounds and the third by its supremum. The result is $\le C v^2\mathscr L^2\kappa^{1/4}$. Since $\delta=h\kappa^{d+4}$ with $h$ large **fixed**, these two contributions prove (18.2). The fourth-factor version, for integration of three free arguments and the fourth given by a signed sum plus a fixed offset, is at most $C v^3\kappa^{1/16}$ by integrating one more factor in $L^1$. All estimates are uniform in the offset. These angular bounds explain the restriction to dimension at least two.

## 18.2 The graph parameters and counting

For a surviving partition in Section 17 of a path of $l$ positions, let $V_0$ be the number of blocks and
$$
       E=l-2V_0=\sum_{B'}(|B'|-2)\ge0 .
$$
This $E$ counts excess positions, not physical energy. Form the undirected simple graph by forgetting the path orientations, dropping self-loops and identifying parallel edges. It is connected. Put $D_0$ equal to the number of simple vertices of degree at least three (i.e. the number of vertices with at least three distinct neighbors).

A block of size $s$ has multigraph degree $2s$ minus the number of path endpoints it contains, with loops counted twice. Blocks of size at least three contain at most $3E$ positions in total, since $s\le3(s-2)$ for $s\ge3$. They are incident to at most $6E$ edges counted with multiplicity. Pair vertices have degree four except at the two path endpoints. The only possible self-loop on a pair vertex is at the middle of a squared norm, by Section 17.4. The following bounds with numerical constants will be useful.

* There are $O(E+1)$ loops. The simple graph has $O(D_0+E+1)$ edges outside any spanning tree by summing simple degrees and using the bound $4D_0+6E$ on the degree sum of branching vertices. Bundles of parallel edges have multiplicity at most four unless incident to larger blocks, whose total degree already has the indicated bound.
* The number of partitions with given $l,D_0,E$ is at most
$$
                     C^l l^{C(D_0+E+1)} .
 \tag{18.3}
$$
To see this, mark as special all non-degree-two vertices of the simple graph, also all larger blocks, the two endpoint vertices and any vertex with a loop. There are $O(D_0+E+1)$ special vertices, with total simple degree of this same order. Indeed the number of degree-one vertices is at most two plus the sum of the positive excesses above degree two, by connectedness, and the one-vertex case is immediate. Compress chains of the remaining vertices of degree two. The compressed graph may have loops and parallel edges. There is at least one special vertex because of the endpoints. Number its special vertices and list the chain endpoints and chain lengths. There are at most $l$ possible choices per index or length up to fixed factors, and $O(D_0+E+1)$ such choices. This overcounts all simple graphs, allowing a chain returning to its starting vertex. Reinsert edge multiplicities using at most $4^l$ choices except on the $O(E)$ edges incident to larger blocks, where $l$ choices suffice per edge. The counts of loops can be specified on the special vertices. Given the multigraph and an initial vertex, the walk is specified by the ordering of incident edges used on departure at each vertex (one may order all incident half-edges and skip those already used). The number of these orderings is at most $C^l (2l)^{6E}$ by the multigraph degree bounds. The unlabeled partition is recovered from the walk by equality of vertices. Thus no additional factorial for naming the ordinary pair vertices is needed. This proves (18.3).
* If $V_0\ge2$, choose a spanning tree with as many leaves as possible. With $L$ its number of leaves,
$$
                   D_0\le C(L+E).
 \tag{18.4}
$$
In the tree the vertices of degree at least three are at most $L-2$ in number and their tree degrees sum to at most $3L$. Thus only $O(L)$ vertices are leaves, branching in the tree, or adjacent in the tree to such vertices. For a remaining simple branching vertex $x$, both its tree neighbors have tree degree two, and some non-tree simple edge joins it to $y$. If $y$ were not a leaf, add this edge and remove the first tree edge on the old path from $x$ to $y$. Its other end is a degree-two tree neighbor of $x$ distinct from $y$. That neighbor becomes a new leaf and none are lost, a contradiction. Hence $x$ is a simple neighbor of a leaf. The total simple degree of leaves is at most $4L+6E$, proving (18.4).

Remove from the leaves the vertices of larger blocks and the vertices of endpoints and loops. By greedy selection among the others we have a set of $J$ leaves, pairwise nonadjacent even in the simple graph, each a loop-free pair vertex of multigraph degree four, with
$$
                  J\ge c D_0-C(E+1) .
 \tag{18.5}
$$
Indeed each greedy step removes at most five eligible vertices. For a one-vertex graph take $J=0$. In a **mean** word with $E=0$ and $l\ge2$, we may in addition require $J\ge1$, allowing one selected vertex of degree three if needed. To check this, $l=2$ would give the excluded adjacent pair. At $l\ge4$ there are at least two leaves and there are no loops. Only one vertex can have both endpoints, so at least one leaf has multigraph degree three or four. If the preceding selection was empty use this one. The mean word of length one has zero expectation.

## 18.3 Integration on the graph

Take absolute values after applying rules 1–3 of Section 17. Bound the factors (17.7) by $C^l l^{CE}$ in total, using (16.10) and the bound on positions in larger blocks. After extracting $\eta^{-l}$ from the resolvents we have one $b$ per internal edge and an additional uniformly bounded factor from either the middle edge or the final $p$. We claim that the remaining integral of the edge bounds, subject to the vertex conservation laws, is at most
$$
          C^l v^{l-V_0}\,\mathscr L^{C(D_0+E+1)}\ \kappa^{J/16}.
 \tag{18.6}
$$

To prove this, take the simple spanning tree above and choose one edge per tree bundle as dependent. All other edges are free. Group the parallel edges on each simple link, with net flow equal to the signed sum of their momenta using either orientation for the link. The net flows on tree links are determined by the fixed endpoint currents and the non-tree links by successively solving at leaves. In particular they do not involve the internal free variables of the tree bundles. The transformation has absolute Jacobian one, coordinate by coordinate.

First integrate the internal free variables of each tree bundle not incident to a selected leaf. For multiplicity $m$ this integrates $m-1$ variables with one signed sum fixed. The bound is $C^m v^{m-1}$ for $m=1,2,3,4$. Use supremum for one, Cauchy–Schwarz and (18.1) for two, then (18.2) and its fourth-factor version. For $m>4$ use the crude $C^m(v\mathscr L)^{m-1}$ by a supremum on the dependent edge. Such extra logarithms occur at most $O(E)$ times in total. The estimates are uniform in the specified net flows.

For a selected leaf, its one tree-link flow is determined by the incident non-tree edges and the prescribed endpoints at that leaf alone. All its incident edges except the one dependent representative are free. Integrate the whole group together, using (18.2) or its fourth-factor version since there are three or four edges and no loops. This gains a factor $\kappa^{1/16}$ in addition to $C$ times a factor $v$ per free edge. The groups are disjoint by nonadjacency. No other dependent factors obstruct these integrations since we already used uniform bounds for all other tree bundles.

Finally each unused non-tree edge, including any loop, integrates at cost at most $C v\mathscr L$. There are $O(D_0+E+1)$ of these counting multiplicities by Section 18.2. The number of free edges over all groups is $l-V_0$. This proves (18.6).

### Summing up to logarithmic order

Multiply by the extracted factors. The exact power relation is
$$
        (t/\eta)^l v^{l-V_0} = h^{-l/2} v^{E/2}.
 \tag{18.7}
$$
For small enough $\kappa$, $v^{1/2}=\sqrt h\kappa^{d+2}\le\kappa^3$. By (18.5), $D_0\le C(J+E+1)$. Consequently there exist constants $C_2,c_2>0$ so that
$$
 v^{E/2}\kappa^{J/16}
       \le \kappa^{c_2\max(0,D_0+E-C_2)}
                \begin{cases}
                    \kappa^{1/32}&\text{mean},\\
                    1&\text{norm squared}.
                \end{cases}
$$
Use half of each gain for the first factor and the remaining half for the mean, since there $E+J\ge1$ on surviving partitions. For $l\le 2A_1|\log\kappa|$, the factor from (18.3), the cumulants and the logarithms in (18.6) apart from $C^l$ is at most
$\mathscr L^{C_3(D_0+E+1)}$ for sufficiently small $\kappa$ depending on $A_1$. The sum over $D_0,E$ is therefore bounded by a fixed power of $\mathscr L$ times the additional mean gain, by a geometric series beyond the fixed threshold $C_2$. This proves (17.5). The constants raised to $l$ are independent of $A_1$ and of large $h_0$ as stipulated. We have thus proved the scaled resolvent limit on the open set of Section 17.

## 18.4 Spectral measures and the physical signal

In weighted space let $\mu_0$ be the spectral measure of $1$ for $H_p$, and $\mu_g$ that of $g=w^{-1}$. The identity $H_p1=\kappa^2 g$ implies
$$
 d\mu_g(E)=(E/\kappa^2)^2d\mu_0(E),\qquad
 d\mu_{g,1}(E)=(E/\kappa^2)d\mu_0(E).
 \tag{18.8}
$$
In particular even the cross measure on the right is positive, with total mass one. The scalar $G_p$ is the Stieltjes transform of $\mu_g$, in the convention $(E-z)^{-1}$. Its scaled version in (16.2) is the same transform for the image under $x=(E-E_*)/\Gamma$.

These images have uniformly bounded total mass $\mathbb E w^{-1}$. On every sequence tending to zero we can take a vaguely convergent subsequence of these positive measures, e.g. by compactifying the line and selecting distribution functions. The transforms converge to that of the vague limit throughout the upper half-plane since the kernel is continuous and vanishes at infinity. By (16.2) on the open set and analyticity, the limit must have transform $-1/(m^2\zeta+i c_*)$ everywhere upstairs. This proves (16.2) generally and identifies the limit as $1/m^2$ times the centered Cauchy probability law of scale $a_*=c_*/m^2$. Indeed taking the imaginary part at height $\epsilon$ and dividing by $\pi$ convolves the measure with the probability density $\epsilon/(\pi(x^2+\epsilon^2))$. These densities form an approximate identity by tail integration, so the boundary limit gives the unique measure with that transform.

On every compact set of scaled $x$, $E/\kappa^2\to1/m^2$ uniformly. By (18.8) the scaled cross measures and the scaled probability measures $\mu_0/m^2$ both converge vaguely to the **full** Cauchy probability law $a_*/(\pi(x^2+a_*^2))\,dx$. Equality of total masses then gives weak convergence without escape of weight, by testing cutoffs on increasing compact sets. This step is needed since some of the weight of $\mu_g$ can be far away from the peak.

In $A_p(s)$ integrate $e^{-is\sqrt E}$ against the cross measure. At the times in (16.3),
$$
       s(\sqrt E-\sqrt{E_*})
                  =T x\,\frac{2\sqrt{E_*}}{\sqrt E+\sqrt{E_*}}
                         \longrightarrow T x
$$
uniformly on compact $x,T$ sets. Tightness and weak convergence now give (16.3) by the Fourier transform of the Cauchy density, obtained for instance by integrating $e^{-a_*|T|}$ first and using Fourier inversion. Uniformity on compact $T$ follows by the same cutoffs and a finite net there. This proves the asserted decay and (16.4).

**Numerical.** [The graph tests](../data/check_resolvent.txt) include exhaustive surviving mixed-block words up to length ten (even lengths in the test) and pairings of length twelve, integration bounds for a radial model and a directional cap check. The estimates in this proof apply to all lengths in the specified growing range and do not depend on enumeration.
