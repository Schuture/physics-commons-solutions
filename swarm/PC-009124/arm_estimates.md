# Arm estimates for the tip and the stopping circle

This appendix to [the solution](solution.md) supplies the estimates used in §§7–8. The inputs from the solution are the graph representation in §1.2, the mesh bounds in §2, and the boundary observable estimate of §4. In particular, nothing here uses driving convergence or convergence of curves.

## A. Boundary estimates in conformal coordinates

Work in the initial hexagon domain $U$, uniformized at a point of conformal radius bounded below by $r_*>0$. Its diameter is bounded above. Use a Möbius chart of the disk onto $\mathbb H$ sending the disk center to $i$. Work over a bounded real interval, in a bounded neighborhood of it. There is a fixed finite cover of the circle by such charts with bounded distortion of ordinary distances on slightly enlarged patches. Write $\Phi:U\to\mathbb H$ for this coordinate. In a patch the images of all the cells meeting it have diameter $m\le C_{r_*}h^{1/4}$ by Lemma 2.1. The colors on the cells of $U$ in sections A and B are independent, with no wiring.

Let $A^+(x;s,R)=\{s<|z-x|<R,\ \Im z>0\}$, $x\in\mathbb R$. An arm is a crossing between the radial ends by a chain of cells of one color. Use paths in the colored cells, with connections across common edges. Distinct arms must be site-disjoint. Denote the probabilities of one prescribed color, of two different colors and of three arms using both colors by $\pi_1,\pi_2,\pi_3$, respectively. In this appendix $s\ge h^{\beta/1000}$, with $\beta$ from (4.1), and $R$ is at most a fixed patch radius. Fixed constant multiples of the lower cutoff are allowed. In particular $m/s\to0$.

Here and below a cell crossing may be represented by a continuous curve, taking it inside the union of its cells except for end contacts. Conversely the cells traversed by a continuous monochromatic curve give a chain, since at a vertex of the hexagonal lattice any two incident faces share an edge. Use the interior of a color region for tracing, with the shared edges of same-color neighbors included. If necessary one can trim radial ends by $2m$ when turning a closed-set crossing into such a curve. All the extractions below have fixed-factor radial buffers. They also ensure that the events on which independence is used depend on disjoint cells.

### A.1 One arm in a band of fixed ratio

For every fixed sufficiently large $K$ and all sufficiently small $h$ (the threshold can depend on $K$) we have, uniformly in $s$ and $x$,
\[
\pi_1(x;s,Ks)\le C K^{-1/3}.
\tag{A.1}
\]
The constant $C$ need not grow with $K$. We detail this point because the ratio will be fixed **after** choosing numerical losses in the exponents.

Take the union of cells meeting $\Phi^{-1} A^+(x;2s,Ks/2)$, with holes filled, calling its interior $V$. It is a simply connected hexagon domain. In the chart it contains this band and lies between radii $2s-O(m)$ and $Ks/2+O(m)$. Filling cannot go farther because the two omitted regions reach the original boundary on open intervals. On either real wall in the open band the boundary of $V$ agrees with the old boundary. Choose four boundary mid-edges on the two walls within $O(m)$ of $x\pm 3s$ and $x\pm Ks/3$. Mark the end arcs between the two inner and the two outer points, respectively. A crossing of the full band gives a crossing of $V$ between these end arcs. Indeed a trace entering the smaller band from the inner hole and leaving toward the exterior must enter $V$ at its inner end and leave at its outer end. More explicitly, the two boundary portions over $3s<|z-x|<Ks/3$ are just the real walls. The rest of the perimeter splits into the inner and outer end arcs, each confined on its own side by those walls and the inclusion of the open band. A cell path may be followed in the interior of $U$ and then restricted between the last such entry and first exit. Contacts at the chosen ends are separated from the marks by a fixed buffer.

In the chart based at $w=\Phi^{-1}(x+i\sqrt K s)$ the four arcs have harmonic measures in $V$ bounded below by a positive number depending on $K$. For each arc choose an open real subinterval strictly inside the open band that belongs to that arc, for instance on the right at radial distances $(2.2s,2.6s)$ for the inner end and $(0.38Ks,0.42Ks)$ for the outer end. The probability of hitting each subinterval before leaving the open band is positive and scale independent from this pole. The analogous subintervals between the marks handle the lateral arcs. Koebe distortion at the original disk center and the quarter theorem applied in a ball of radius $c_K s$ about $x+i\sqrt K s$ give $\operatorname{crad}_{w}(V)\ge c_{r_*,K}s^2$. Indeed the derivative of the inverse chart there has modulus at least $c_{r_*,K}s$.

The proof of Theorem 4.4 applies at this radius. To check uniformity, allow its lower radius $r$ to be $h^{\beta/100}$, which is smaller than $c_{r_*,K}s^2$ for small $h$. In Lemma 4.3 the mesh bound is still $o(h^{\beta/100})$ and the physical depth is bounded below by a constant times $h^{8\beta/100}$, which exceeds $h^{\beta/8}$ for small $h$. These are the only uses of $r$ in the proof for the hexagon domain itself. The resulting absolute error tends to zero uniformly for fixed $K$. For the crossing-event convention in KhS, Lemma 2, marks split boundary edges. A face at a split counts if it is incident to the specified arc. Our crossing lies away from these splits.

The extremal length $M$ between the ends is at least $\log(K/16)/\pi$, by applying the radial metric $1/|z-x|$ just between radii $4s$ and $Ks/4$ in the chart. Cardy's value for this crossing is at most $C e^{-\pi M/3}$. For example, with prevertices $0,u,1,\infty$ and crossing from $[0,u]$ to $[1,\infty)$, the Schwarz–Christoffel side integrals give
\[
M=
\frac{\displaystyle\int_u^1 (t(t-u)(1-t))^{-1/2}\,dt}
     {\displaystyle\int_0^u(t(u-t)(1-t))^{-1/2}\,dt}
\le\frac{\log(1/u)+C}{\pi}.
\]
For $u<1/4$ the denominator is at least $\pi$, and splitting the numerator at $2u$ and $1/2$ gives the bound by integrating $1/t+O(u/t^2+1)$ on the middle piece. The remaining range is bounded. To see the normalization in the crossing probability, label $0,u,1,\infty$ as $A,B,C,D$ in order. With $A,B,C$ mapped to the three triangle vertices, the required pairing in KhS, Lemma 2, is $D$ with $A$. Its probability is the distance of the fourth observable from the vertex $C$ divided by the side length. For the continuum map the corresponding fraction is
\[
\frac{\int_0^u [t(1-t)]^{-2/3}\,dt}{\int_0^1 [t(1-t)]^{-2/3}\,dt}
\le C u^{1/3}.
\]
Indeed $(1-u)z/(z-u)$ places $A,B,C$ at $0,\infty,1$ and $D$ at $1-u$, so the fraction follows by Schwarz–Christoffel along $[0,1]$ and the substitution $t\mapsto1-t$. Combining the estimates and taking $h$ small enough for the fixed $K$ gives (A.1).

Using disjoint subbands of ratio $K$ with gaps of ratio $2$, (A.1) implies
\[
\pi_1(x;s,R)\le C_1 (s/R)^{1/3-1/100}.
\tag{A.2}
\]
Indeed $K$ can be fixed so large that $CK^{-1/3}\le (2K)^{-1/3+1/100}$. Keep this bound fixed. The large fixed ratio used in the next argument can be chosen independently. We use the BK–Reimer inequality for disjoint site witnesses, as stated in [Du–Gao–Li–Zhuang](https://arxiv.org/abs/2205.15901v1) (DGLZ), Lemma 2.3. For a band of **fixed** ratio $K/c$, where $c$ is a fixed numerical constant, (A.1) and this inequality give
\[
\pi_3(x;s,Ks/c)\le C_c/K.
\tag{A.3}
\]
There are only finitely many choices of colors. We will need a sum over the possible centers, for which (A.3) alone would lose too much.

### A.2 A sum over boundary centers

For any $s$-separated set $\mathcal X$ in an interval of length at most $R$,
\[
\sum_{x\in\mathcal X}\pi_2(x;s,R)\le C (R/s)^{1/100},\qquad
\sum_{x\in\mathcal X}\pi_3(x;s,R)\le C(s/R)^{3/10}.
\tag{A.4}
\]
Changing the separation by a fixed factor just partitions the set into a bounded number of such sets. We prove the two-arm estimate first.

Split the interval into a bounded number of pieces $I$ of length $\le c_0 R$ for a small fixed $c_0$. Use a common outer semicircle $J$ of radius $R/2$ about the midpoint of $I$. Write $E(x,s)$ for a blue and a yellow arm from distance $s$ from $x$ to $J$ inside the half-disk, restricted to the exterior of the inner half-disk at $x$. For $s<c_0R$, the event defining $\pi_2$ implies $E(x,s)$ by restriction. Let $F(s)$ be the supremum over $s$-separated sets in $I$ of the sum of $\mathbb P(E(x,s))$. For scales comparable with $R$, the trivial count suffices. We show that for $L=8K$, as long as $Ls\le c_0 R$,
\[
F(s)\le C_2 K+C_3 F(Ls)
\tag{A.5}
\]
with $C_2,C_3$ independent of the fixed large $K$.

**Boundary contacts.** Let $G(x,s)$ mean that a blue and a yellow path both go from the real interval $[x-2Ks,x+2Ks]$ to $J$ inside the half-disk. The sum of the probabilities of $G(x,s)$ is at most $C K$. To see this, partition the centers into at most $C K$ groups in which these intervals have gaps at least $Ks$. In a single group, if $j$ intervals succeed, choose paths of alternating colors in order along the boundary, one from each successful interval. Between two chosen blue paths there is a yellow path from the boundary to $J$ separating them. Hence the blue paths provide at least $\lfloor j/2\rfloor$ disjoint blue crossings of the common band from radius $4c_0R$ to $R/4$ about the midpoint of $I$. For this separation one may stop paths on first reaching $J$ and take them off the real wall except at their starts. A connecting blue cell in the common band could not go around the separating path's far end since its diameter is $o(s)$, and it cannot pass its start on the real wall. Boundary contacts use interiors of boundary edges. Choose $c_0$ small so a single crossing has probability at most $1/2$, by (A.2). The BK bound gives a summable geometric tail in $j$, uniformly in the group. This proves the sum bound for $G$.

**When a contact is missing.** We claim that $E(x,s)\setminus G(x,s)$ requires three disjoint arms with both colors between radii $3s$ and $Ks/3$. Choose simple blue and yellow crossings from $s$ to $J$. At least one of them, say blue, cannot be joined along blue cells to the wall inside radius $Ks$, since such joins for both would imply $G$. Use subarcs crossing the half-band between radii $2s$ and $Ks/2$, in the order prescribed by planarity. The blue arc misses both real walls in this band. On the side of the blue arc **opposite** the yellow subarc, take the quadrilateral bounded by the blue arc, the corresponding wall and the two semicircles. A blue connection from the blue arc to the wall would give the missing join. Planar duality therefore gives a yellow crossing between the semicircles in this quadrilateral. This is the third arm.

For precision, the blue arc can be taken in the interior of the blue region. In the quadrilateral clipped by it and the circles, use the closed blue and yellow cell pieces as a two-color cover. The elementary rectangle crossing lemma gives a connected set of blue pieces from arc to wall or a connected set of yellow pieces between the other sides. One proof triangulates the rectangle ever more finely, colors vertices by a covering set containing them, then uses the finite hex lemma and a convergent subsequence of compact crossings. The limit is connected and belongs to the corresponding closed set. Here there are finitely many cells, so one obtains a chain by taking the cells met. A join to a wall vertex can be extended to an incident boundary edge of the same cell, at cost at most $m$. For the yellow crossing, after trimming to $[3s,Ks/3]$ the cells cannot be shared with the original yellow subarc across the interior blue separator. A shared cell would connect the two sides inside the larger band without meeting that separator. These observations justify site-disjointness with the stated buffers.

**Recursion.** Cover the fine centers by coarse centers $y$ in $I$ at spacing $Ls/4$, with each $|x-y|\le Ls/4$. There are at most $C L$ fine centers assigned to each $y$. Each $E(x,s)$ forces $E(y,Ls)$ by restriction, and the latter event uses cells disjoint from the three-arm event just found inside radius $Ks/3$ about $x$. Thus for $E(x,s)\setminus G(x,s)$ the probability is at most $(C/K)\mathbb P(E(y,Ls))$ by (A.3). Sum, partitioning the coarse centers into a bounded number of $Ls$-separated groups. Since $L/K=8$, this proves (A.5). Take the fixed $K$ large enough that $C_3+1\le L^{1/100}$. Iterating from $s$ until $Ls>c_0R$, where at most $O(K)$ centers fit, yields the first bound of (A.4).

Finally three arms with both colors supply disjoint witnesses for a two-color pair and one more arm. By Reimer and (A.2) their summed probability is bounded by
\[
C(s/R)^{1/3-1/100}(R/s)^{1/100}\le C(s/R)^{3/10}.
\]
This proves (A.4). In both (A.2) and (A.4), for ratios near one the bounds follow by increasing the constants.


## B. Applying color bounds to the radial path

We use the **unconditional** path law. For every deterministic region being tested, the path $P$ in the symmetric-difference representation of §1.2 can be chosen anew before sampling. In particular it can avoid an interior disk separated from both terminals when a slightly larger disk is also available. To do so, connect the terminals outside the larger disk and follow edges of the cells meeting the connection, erasing loops. In a small disk-coordinate neighborhood of the outer boundary, take $P$ along the perimeter from the starting incidence to a remote point, then to the target outside the neighborhood. Thus every interface edge between two internal hexagons in that neighborhood separates ordinary independent colors. This remains true if the neighborhood includes the start. The exterior color may then change along the perimeter. In a physical compact disk away from both terminals use the first construction. Each probability is estimated under the resulting representation for its own deterministic test region. All arms whose probabilities are multiplied for a single test must be realized using the **same** $P$.

### B.1 Extracting arms

The following elementary rule will be useful. Work at radii much larger than the cell image diameters. For a simple lattice path with several distinct crossings of a band, take disjoint subarcs crossing between the radial ends, using the last exit and first arrival for each passage. A small trimming of the two radii keeps the closed arcs disjoint. Inside the band each arc has a chain of one color on each side where both sides are internal and the path separates the colors. This follows one edge at a time since two consecutive faces on the same side coincide or meet along an edge. Restrict to a smaller band with inner radius doubled and outer radius halved. The chains can be taken in their respective strips, since a connected face cannot cross an interface edge and is too small to go around its end outside the larger band. Equivalently, trace a curve arbitrarily close to the arc on the required side inside the adjacent faces, then retain just the cells on the portion crossing the smaller band. Opposite-color arms in a common strip are automatically site-disjoint. Chains in different strips cannot share a cell, by the same separation and trimming. If the ratio of radii is bounded, we may always use a constant instead of a power estimate.

* In a full annulus, six disjoint interface crossings give six disjoint alternating arms. In cyclic order list the colors on both sides of each of the six arcs. Within each pair the colors differ. At a gap between pairs with equal colors retain just one of the two chains. There are at least six changes around the list. Keep six consecutive runs, which alternate also between the last and the first.
* In a half-annulus there are walls on the real line. Four disjoint crossings, possibly touching the walls, give three site-disjoint arms with both colors in **internal** faces. Indeed the middle two arcs in the order of crossings are separated from the walls by the two outer arcs. Use the two pairs of colors of the middle arcs, retaining just one chain if the two inward colors agree. Three crossings suffice for one internal arm by using the middle crossing. The ordering can also be seen by moving wall portions slightly inward, preserving the disjoint simple arcs. Only the outermost arcs can meet a wall between the radial ends. Indeed, after an arbitrarily small inward perturbation a point that had touched a wall can still be joined to that wall in a ball missing all the other arcs, by compactness and disjointness. A separating outer arc would forbid this.
* If both sides of **every** crossing carry internal colors, two disjoint crossings of a half-annulus give three arms of both colors by the same two-pair rule. Here all adjacent cells must be inside the auxiliary domain used for the half-annulus. This is the case with the buffer in §8.

This argument uses colors only in the band. No assertion that the exploration always has the original blue face on its right after a renewal is needed.

### B.2 Interior crossings in disk coordinates

Let $p_U$ be as in §1. For deterministic $z$ at disk boundary distance $d$, consider a disk annulus of inner radius $s$ and outer radius $D\le d/4$ missing the target by a positive margin on the scale $D$. Assume $s\gg h^{1/4}$, and that the reference path avoids the annulus. In independent colors the probability of six alternating arms there is bounded by
\[
C (s/D)^{5/2}.
\tag{B.1}
\]
Indeed for $f=p_U^{-1}$ the images of the two circles under $f$ lie respectively within $C|f'(z)|s$ and outside $c|f'(z)|D$ by Koebe distortion. Also $|f'(z)|\ge c_{r_*}d$ so the smaller Euclidean radius is much larger than $h$. Thus the arms cross an ordinary concentric physical annulus with comparable ratio, absorbing bounded ratios into the constant.

For the plane estimate, [DGLZ](https://arxiv.org/abs/2205.15901v1), (1.4) and (1.6), give comparability with $N^{-35/12}$ for alternating six arms from a fixed admissible inner radius to $N$ in lattice units. [Nolin](https://arxiv.org/abs/0711.4948v1), Propositions 15–16, gives extension by fixed factors and quasi-multiplicativity for the prescribed sequence of colors. Dividing the fixed-inner-radius estimate at the outer scale by that at the inner scale therefore gives an upper bound $C(s/D)^{35/12}$. Rounding the center to a site and changing circles to comparable lattice boxes only costs fixed factors. We weakened the exponent to $5/2$ in (B.1). For use together with a boundary event we test the six arms **in the disk annulus itself** and use the physical annulus only to bound its probability.

## C. A tip estimate on a fixed capacity interval

Let $\Gamma=p_D(\gamma^n)$ include the entrance segment. It is simple, starts at $-1$, stays in the open disk thereafter, and continues all the way to $0$. Write $\eta_{\rm tip}(s)$ for the radial tip structure modulus on $[0,T]$ of [Johansson Viklund](https://arxiv.org/abs/1205.5734v2), §3.1. In particular, for a crosscut of the slit disk of diameter at most $s$ separating the tip from $0$, it measures the diameter of the terminal part back to the last meeting of the closed crosscut with the trace, or of the whole trace if it has no such meeting. Include $s$ in the maximum.

> **Proposition C.1.** For fixed $T$ and $h^{\beta/1000}\le s\ll_T1$,
> \[
> \mathbb P\{\eta_{\rm tip}(s)>s^{1/32}\}\le C(T,r_*,R_1)s^{1/128}.
> \]
> Fixed constant multiples of the lower cutoff are permitted for sufficiently small $h$.

**The deterministic passages.** Put $b_0=s^{1/32}$ and $L=s^{1/16}$. Up to $T$ the trace stays outside $B(0,e^{-T}/4)$ by the quarter theorem. A crosscut witnessing the event lies in a disk of radius $s$ about one endpoint $z$, and is far from $0$. Write $t$ for the time and $v$ for its last contact time on $\Gamma[0,t]$. If neither endpoint is on the path then the crosscut cuts off a small disk cap containing the entire trace to the tip, or does not separate the tip from $0$. The former cannot witness this event. If the ends have the same support, a closed loop there has diameter at most $s$ and cannot cut off the required large excursion. Thus we may take $z=\Gamma(v)$, with the other endpoint either on the outer circle or at some $\Gamma(u)$, $u<v$.

The arc $\Gamma[v,t]$ has diameter $>b_0$, so goes out to distance at least $b_0/2$ from $z$. The continuation to $0$ must come back through the crosscut and then go out to the target. This gives an outward, an inward and another outward passage. For two path endpoints, $\Gamma[u,v]$ also has diameter at least $b_0-s$. Indeed this subarc and the crosscut bound a Jordan loop. The future from $v$ up to the tip and the target are on opposite sides of it. If the target is inside, the loop must reach a fixed positive size. Otherwise it contains the large terminal excursion. To see the side assertion, in the slit disk before extending from $v$, the crosscut together with the subarc encloses one of the two sides. An earlier part of the simple trace attached to that subarc does not split the other side, and the slit from $v$ to the tip stays on one side without meeting the crosscut. Equivalently the simple closed curve has opposite local sides along the open crosscut, and each component of the final slit disk minus that crosscut is on one side. Consequently there are two further passages from $u$ to $v$. If the center has positive distance $d$ from the unit circle there is also the approach to $u$ from the start over scales below $d$.

In particular the following passages occur, with arbitrary fixed small reductions of the outer radii and enlargements of the inner ones.

1. If $|z+1|\le L$, there are three passages from scale $O(L)$ to scale $c b_0$ about $-1$, counting the return and continuation.
2. If $|z+1|>L$, there are at least four passages from scale $O(s)$ to scale $cL$ about $z$. These use the approach to $v$, the large excursion and the return to the target side.
3. For $d=1-|z|\gg s$ the other endpoint is on the path and there are six passages from scale $O(s)$ to scale $c\min\{d,L\}$, by the preceding Jordan argument.

All statements can use the full continuation beyond $T$ in counting passages, since the **unconditional** law of the entire simple path is available. By (2.1) the same disjoint crossings, on modestly trimmed bands, can be tested in $p_U$ coordinates. Indeed the change at any point of the lattice path is $O_{r_*}(h^{1/8})=o(s)$, and the entrance segment is $o(s)$ in the disk. Disk-coordinate cell diameters are $o(s)$ as well. Moving centers by $O(s)$ and flattening fixed circle patches only changes the fixed factors in the bands.

**Counting possible locations.** We give the estimates with a constant $c>0$ sufficiently small in the radii. Constants in the following bounds are uniform over centers. After the first case restrict to $|z+1|>L$, so that four passages are available even for centers next to the circle.

* The first alternative above is a single boundary test in a chart about $-1$. By B.1 and (A.2) its probability is at most $C(L/b_0)^{3/10}$.
* For $d\ge cL$, cover by $O(s^{-2})$ disks of radius $s$. Six crossings and (B.1) give a total bound $C s^{-2}(s/L)^{5/2}$.
* For $d\le C_0 s$, use a boundary net at scale $s$. Take $C_0$ a large fixed number. Four passages give three internal arms from scale $O(s)$ to $cL$. Apply (A.4) on $O(L^{-1})$ intervals of length comparable to $L$ to obtain $C L^{-1}(s/L)^{3/10}$.
* In between take dyadic layers $D\le d<2D$. Cover each by boundary patches of length $D$, each with $O((D/s)^2)$ candidate centers at resolution $s$. For each such center require the six arms out to $c_1D$ and for its patch the three boundary arms from $C_1D$ to $c_2L$. Choose $c_1$ small and $C_1$ large so their sets of cells are disjoint. Both tests use the same independent colors by the choice of $P$ along the perimeter and outside the patch. The probability for the interior event is at most $C(s/D)^{5/2}$. Sum the other probability over patches by (A.4). Thus the layer costs at most
\[
 C L^{-1}(s/D)^{1/2}(D/L)^{3/10}.
\]
When one ratio is bounded the corresponding factor is replaced by a constant, giving the same estimate after changing the prefactor. In particular if $D$ is comparable to $L$ one can just use the interior estimate. Summing the geometric series costs at most $C L^{-1}(s/L)^{3/10}$.

The three powers of $s$ are $3/320,\ 11/32,\ 7/32$, each larger than $1/128$. This proves Proposition C.1.
