# From the bond response to susceptibility and length

**Proved as a lattice implication.** With the inputs A1–A4 in [lattice-inputs.md](lattice-inputs.md), for a sufficiently small fixed $\epsilon>0$, as $r\to\infty$ through powers of two,
\[
 \boxed{\quad
 t=\epsilon/v_r,\qquad
 \chi(\beta_c-t)\asymp U_r,\qquad
 \xi(\beta_c-t)\asymp \xi_2(\beta_c-t)\asymp r .
 \quad} \tag{C1}
\]
The assertion holds for every smaller fixed positive $\epsilon$, with possibly different constants. Here $U_r=r^3 g_r$ and $v_r=r^3 d_r$ use the *critical* pair and the critical gain at a bond. We prove (C1) without identifying the growth rate of either profile.

The disordered exponents were claimed in [Goel, Theorem 1.1](https://hexagonmath.org/pdf/2612.03280v1). In particular the idea of a cut retaining a deleted graph is in his §6.2. The device of perturbing a periodic array while reserving critical regions, the transmission result, and movement of probes go back to the [NERV-WMY proof of the ordered exponent](https://github.com/NERV-WMY/ising-cubic-critical-lean/tree/74685f88775d08567d51a38a58a4c99a93553831), especially the reading archive, directories `HeatTorus`, `Lower`, `Physics` and `Collar`. The argument below uses a size-biased FK cluster and sums a three-point bound before estimating a second cluster. This gives a differential inequality without logarithmic losses and keeps the comparison up to constant factors.

Here is how the size factors work. Normalize the squared susceptibility per site by $X^2$. If $X/U$ is large, (C6) makes the row and square-row bounds satisfy
\[
         \frac{\sqrt{b B/A}}{X}\le C(U/X)^{1/4}
                      \quad(q_-=1).
\]
The sum in (K4) will put the whole factor $\sqrt{b B/A}$ outside an expectation over a cluster in the original graph. The sum left inside that expectation counts a second cluster **in the remaining graph**. Keeping that deletion turns the two hitting probabilities into a gain under pinning. The cost of a gain is paid by changing the couplings, with a factor $1/v$ by (C10)–(C11). It is the positive power $1/4$ above that lets one integrate starting with an unbounded initial $X/U$.

## C1. Uniform finite-volume conventions

Use the discrete torus of side $N$ and volume $n=N^3$, with unit edge interactions at inverse temperature $\beta_c$ except for reductions explicitly indicated. Distances are shortest max-norm distances. All the cubes used as charts have radii less than $N/4$. Denote the resulting graph by $F$ and use (K1)–(K6) from [fk.md](fk.md). We will take $N\to\infty$ at each fixed $r$ along sufficiently large multiples of an integer depending on $r$.

With $g_0=1$, every such graph satisfies
\[
 G_F(i,y)\le C g_{\operatorname{dist}(i,y)},\qquad
 \phi_F(i\leftrightarrow\partial Q_s(i))\le C\sqrt{g_s}
               \quad(1\le s<N/4). \tag{C2}
\]
For the second inequality increase the couplings to critical and wire the shell, then use (A2) with the plus assignment. For the first increase to critical, take $s=\lfloor\operatorname{dist}(i,y)/4\rfloor$ for distance at least four, and condition on the spins outside the strict interiors of the two $s$-cubes. The two centres are conditionally independent with means bounded in absolute value by $C\sqrt{g_s}$ by (A2). Use (A1), or the trivial bound at bounded distances. All subsequent constants may depend on fixed geometric multiples of $r$ and on the constants of A1–A4, never on $N,r$ or the interpolation parameter. In particular
\[
 \sum_{u\in Q_L(i)}G_F(i,u)\le C L^3 g_L \quad(L\ge1). \tag{C3}
\]
This follows by geometric summation using $q_+<2$, also if $L$ is larger than the torus radius. We take fixed multiples of $r$ to integer radii by rounding, except for the exact dyadic radii in (A3).

## C2. A lower bound for the homogeneous model

Write $A=g_r$, $U=U_r$, $v=v_r$. First vary *only* the couplings internal to $Q_r(0)$ from $\beta_c$ to $\beta_c-\tau$, $0\le\tau\le\epsilon/v$. Take $i=0$, $y=(\lfloor a r\rfloor,0,0)$ with a small fixed $a\in(0,1/8)$. We claim
\[
   0\le-\partial_\tau G_F(i,y)
      =\sum_{e\subset Q_r(0)}\operatorname{Cov}_F(\sigma_i\sigma_y,B_e)
      \le C_a A v . \tag{C4}
\]
For the upper bound, group bonds by dyadic distance $l$ from the nearer mark, using distance plus one and either endpoint of the bond. There are $O(l^3)$ bonds in such a group. When $l$ is a sufficiently large multiple of one, take disjoint cubes around that mark, the bond and the other mark, of respective radii comparable to $\min(l,ar)$, $\min(l,ar)$ and $ar$, using a small constant of proportionality. To check disjointness, the two marks are at distance $\lfloor ar\rfloor$, the farther one's distance from the selected bond endpoint is at least $\lfloor ar\rfloor/2$, and the nearer one's distance is comparable to $l$. Condition on the exterior of the strict interiors. The three observables are independent given those spins. By (A2) the conditional mean of their spin product at $i,y$ is bounded by $C_a\sqrt{g_l g_r}$, and the conditional mean of $B_e$ has oscillation at most $C_a d_l$. The covariance is therefore bounded by their product up to a constant. At bounded $l$ condition just on the complement of the farther mark's cube. Both the pair mean and the mean with the additional bond cost $O_a(\sqrt{g_r})$, sufficient since $g_l,d_l$ stay positive. Thus the sum is at most
\[
 C_a\sqrt{g_r}\sum_{l\lesssim r} \sqrt{g_l}v_l\le C'_a A v ,
\]
using $\ell>1>q_+/2$ in A1. The equality and sign in (C4) are differentiation and Griffiths. The altered array can be lifted periodically to the lattice for (A2).

At $\tau=0$ the pair tends to $g_{\lfloor ar\rfloor}$ as $N\to\infty$ by critical uniqueness. Indeed any subsequential local limit satisfies the same finite-set Gibbs specifications. At the other end compare with the pair in the free strict interior of $Q_r(0)$ at homogeneous $\beta_c-\epsilon/v$. The pair in $F$ exceeds that free pair by at most $C A$: condition on the shell, use DSS Corollary 1.3 to bound the truncated pair by its free value, and bound both conditional means by $C\sqrt A$ using smaller cubes about the sites and (A2). The latter constant is uniform for $0<a<1/8$. Taking $N\to\infty$ and using Griffiths to enlarge the free cube gives
\[
 G_{\beta_c-\epsilon/v}(i,y)\ge g_{\lfloor ar\rfloor}-(C+C_a\epsilon)A .
\]
First choose $a$ small using (A1), then $\epsilon$ small. This shows a lower bound $c A$. Axial comparison on the inner $\ell^1$ ball gives
\[
                  \chi_r(\beta_c-\epsilon/v)\ge c U . \tag{C5}
\]
Also $\xi\ge c r$. Indeed the axial correlation is a moment of a probability on $[0,1]$ by the same positive contraction as in [layers.md](layers.md). The supremum of the support is $e^{-1/\xi}$. Between $\lfloor ar/2\rfloor$ and $\lfloor ar\rfloor$ the ratio of correlations is at most this supremum to the power of the distance difference. The shorter correlation is at most $g_{\lfloor ar/2\rfloor}\le C_a A$.

## C3. A periodic array for the upper bound

Use the integers $e,f$ of (A3) and common $K$ of (A4). Choose
\[
       L=2^{f+7},\qquad D=2^{f+10}L,\qquad M=100 D .
\]
Use $N$ a multiple of $Dr$ with $N>100M r$. Call the points of $(D r)\mathbb Z^3$ on this torus the centres. For every centre $o$ reduce the couplings of the bonds internal to $Q_{r/16}(o)$ by $\tau\in[0,\epsilon/v]$, leaving all others critical. We take $r$ large enough that $r/16$ is an integer. Each of these small cubes is called a core. Thus $F=F_\tau$ dominates the homogeneous model with all couplings reduced by $\tau$. Let
\[
 X=n^{-1}\sum_{i,a}G_F(i,a),\quad
 \chi_i=\sum_aG_F(i,a),\quad b=\max_i\chi_i,\quad
 B=\max_i\sum_{a:\operatorname{dist}(i,a)\ge r} G_F(i,a)^2,\quad H=\max(1,X/U).
\]
We record
\[
 b\le C UH,\qquad B\le C U A H^\theta,\qquad
 \theta=\frac{3-2q_-}{3-q_-}<1. \tag{C6}
\]

Here and below take $s=\lfloor r/(1000(K+1))\rfloor$, so $s$ is comparable to $r$ with fixed constants. A patch $P_z$ is $Q_s(z)$. For $z$ at distance at least $r/4$ from every centre the cube $Q_{Ks}(z)$ is intact at criticality. For $y$ at distance at least $r/8$ from $z$, (A4) gives
\[
 m_F(y\mid P_z)\le C G_F(y,z)/\sqrt A,\qquad
 G_F(y,z)\le C |P_z|^{-1}\sum_{u\in P_z}G_F(y,u). \tag{C7}
\]
The same holds in any vertex-deleted graph with the requisite cube intact and the marks present. The second inequality and (C3) imply $\chi_z\le C(U+X)$ by periodicity. The sum of $\chi_u$ on any translated fundamental $Dr$-box is $(Dr)^3 X$. For $i$ closer than $r/4$ to a centre, use the separator at radius $r/2$ around that centre and cover it by boundedly many patches centred on its faces. Each first hit probability from $i$ in (K5) is at most $C\sqrt A$ by (C2). Use $C=\{i\}$ as deleted set in (K5), increase the residual pin mean to the full one by wiring comparison, and apply (C7) for $y$ outside radius $2r$. Summing over $y$, using (C3) inside, proves the first part of (C6). For the second split the square sum at $h=\lceil r H^{1/(3-q_-)}\rceil$. The part at distances $r\le t\le h$ costs at most
$C r^3 A^2(h/r)^{3-2q_-}$ by (C2) and (A1), summing $C t^3 A^2(t/r)^{-2q_-}$ over dyadic shells. Here $q_-=1$ suffices. The lower cutoff in $B$ is important. The rest is bounded by $C g_h b$. Both are of the claimed order or smaller by (A1).

One further consequence will be useful. For any $z$ and any $P\subset Q_{12r}(z)$,
\[
 \sum_{u:\operatorname{dist}(u,z)>20r}\phi_F(u\leftrightarrow P)
                  \le C b/\sqrt A. \tag{C8}
\]
To see this, take the nearest point of the $r$-grid as centre of a cube of radius $14r+r/2$. Its boundary separates the two sets and all its sites are at distance at least $r/2$ from any core centre. Cover it by boundedly many patches and use (K1) and (C7). The same upper bound holds for free FK connections in any vertex-deleted subgraph. For sites at distance at least $r/2$ from the target there is also the individual upper bound $C\sqrt A$ by (C2).


## C4. Transfer from a large pinned shell to the cooled bonds

For each centre $o$ and each bond $b'$ in its core, (A3)'s **inner** gain at the annulus based on $l=r$ or $l=4Lr$ satisfies
\[
             D_{b'}\ge c\,d_r. \tag{C9}
\]
First take $\tau=0$. Pinning the shell at radius $2^e l$ about $o$ gives a bond expectation at least as large as pinning only the shell of radius $2^e l+r$ about the initial point of $b'$. Indeed pin both sets, using monotonicity of even expectations on increasing a positive field, then use separation by the nearer complete shell. Monotonicity follows by adding one ghost vertex and applying Griffiths. The latter, more distant pin gives precisely the infinite critical bond expectation plus $d_{2^e l+r}$. The unpinned torus expectation approaches the infinite one as $N\to\infty$, uniformly over bonds by symmetry. For each fixed $r$ take $N$ sufficiently large. This gives (C9) at zero by A1.

Next change just this core. Condition on the shell of radius $j=r/2$ around the initial point of $b'$. Both laws (pinned far away or unpinned) have the same conditional law inside for a given assignment on this shell. The derivative in $\tau$ of the gain is a signed sum, over bonds $b''$ of the core, of differences of covariances of $B_{b'},B_{b''}$ in the two laws. For each covariance use the sum of the expected conditional covariance and the covariance of the conditional means. The whole core lies in the inner half of the conditioning cube. For the first terms use the last line of (A2), integrating the sum against the product of the two shell laws. Their contribution is at most $C d_j v_j$. For the second terms the conditional means each have oscillation at most $C d_r$ by applying (A2) in a cube of radius $r/4$ about the relevant bond and taking mixtures. Hence the derivative costs at most
\[
 C(d_jv_j+r^3d_r^2)\le C' d_r v_r.
\]
Decrease the fixed $\epsilon$ if needed to preserve (C9) for $0\le\tau\le\epsilon/v$. Finally reducing all other cores as well leaves the pinned expectation unchanged and can only lower the unpinned one. The choices in this paragraph work for both values of $l$ and do not depend on $N$ once its critical finite-size error is small enough. No uniform rate for that error is used.

We claim that for every $z$, for $S=\partial Q_{8r}(z)$ or $\partial Q_{12r}(z)$ and $p,q$ each at distance greater than $Mr$ from $z$, a nearest centre $o$ gives
\[
 T_F(p,q;S)\le \frac C{v}
       \sum_{b'\text{ in core at }o}
                    \operatorname{Cov}_F(\sigma_p\sigma_q,B_{b'}). \tag{C10}
\]
If $\operatorname{dist}(z,o)\le Lr$, use the annulus centred at $o$ of inner radius $4Lr$. Its open annulus is critical because $D>4L2^f+2$. The outer-pair pin layer of (A3) encloses $S$. By pinning both and then discarding the inner pins using the Gibbs property, its gain dominates the one on $S$. Apply (A3) and (C9) for each $b'$ and average over the $\asymp r^3$ choices.

If $\operatorname{dist}(z,o)>Lr$, the annulus centred at $z$ of inner radius $16r$ is critical. The same pin comparison and the second line of (A3) bound the left side by
\[
        (C/A)\operatorname{Cov}_F(\sigma_p\sigma_q,B_{b_*(z,16r)}),
 \qquad
 b_*(u,l)=\{u-(w,w,w),u+(w,w,w)\},\quad w=2^{f-e-2}l .
\]
Replace this diagonal by $b_*(o,r)$ at bounded multiplicative cost by (A4), as justified below. By (A3) at $o$ with inner radius $r$ this bounds the result by a constant times the outer-pair gain for that annulus. Use the first line of (A3), (C9), and the same average over $b'$.

**Details of the replacement.** Work in a lift centred at $o$ with $z$ in its closed fundamental cube of radius $Dr/2$. All four probe sites are in the cube of radius $3Dr/4$ about $o$. The two old sites are more than $Lr/2$ from any centre, since $2^{f-e-2}16<L/2$. The two new sites are between $4r$ and $Lr/4$ from $o$ by the restrictions on $e,f$. In particular the four sites are mutually at distance at least $4r$. Move the first old site to its new position while holding the other old one fixed, then move the second with the first new one fixed. For either move take a coordinate path between the endpoints, replacing any passages through the interiors of the two radius-$r$ cubes about $o$ and the stationary mark by paths on their lattice boundaries. These cubes are disjoint, lie in the radius-$7Dr/8$ cube and do not meet another core. One can replace the segment between first and last visits to a cube by a boundary path of length at most $24r$ (walk along faces via edges). Detours introduce no visits to the other cube. This gives paths of length $O(Dr)$ staying at least $r$ from both obstacles and at distance greater than $r$ from all other centres. Both exterior marks stay outside the chart used for every step by $M=100D$. Divide each path into pieces of length at most $s$. The critical cube of radius $Ks$ at the start of each piece excludes the stationary mark and all exceptional bonds. The last estimate of (A4) therefore applies a bounded number of times. This proves (C10), also when a covariance is zero.

For any list $\mathcal P$ of patch centres having at most a fixed number per $r$-grid cell, (C10) implies
\[
 \sum_{z\in\mathcal P}\ \sum_{h\in\{8,12\}}
  \sum_{\substack{p,q:\\\operatorname{dist}(p,z),\,\operatorname{dist}(q,z)>Mr}}
 T_F(p,q;\partial Q_{hr}(z)) \le C n\,(-X'(\tau))/v. \tag{C11}
\]
Indeed the number of patches assigned to one core is bounded by a constant depending on $D$ and the list density. After enlarging all sums on $p,q$ by nonnegativity, the sum of covariances over ordered pairs and over cooled bonds is exactly $-n X'(\tau)$.


## C5. Summing over two endpoints

We prove the susceptibility inequality
\[
 X^2 \le C X U+
       C\sqrt{b B/A}\left(b+\frac{-X'(\tau)}{v}\right). \tag{C12}
\]
Start from $nX^2\le\sum_i\chi_i^2$ and write the right side as
\[
 \sum_{i,a,y}\mathbb E_F[1_{\{i\leftrightarrow a\}}G_F(i,y)].
\]
Use $C_i$ from this sample. We may omit $\operatorname{dist}(i,a)\le 100r$ at cost at most $C n X U$ by (C3).

**When $y$ is close to the cluster.** For $\operatorname{dist}(y,C_i)\le20r$, cover by the $r$-grid. It suffices to sum over grid points $z$ with $C_i$ hitting $Q_{2r}(z)$ and $y\in Q_{22r}(z)$. Write
\[
       w_i(z)=\sum_{y\in Q_{22r}(z)}G_F(i,y)\le C U.
\]
The inequality follows from (C3) for nearby $i$ and (C2) for more distant $i$. If $i$ or $a$ lies within $30r$ of $z$, discard the hit event, use this uniform bound and sum. The bounded overlap costs at most $C n X U$. For both farther, (K4) with $J=F$, $S=Q_{2r}(z)$ and (C8) bound the contribution at $z$ by
\[
 2\left(b\sum_{i:\operatorname{dist}(i,z)>30r} w_i(z)^2\right)^{1/2}\frac{C b}{\sqrt A}
     \le C r^3 b\sqrt{bB/A}.
\]
Here the restricted sum of $w_i(z)^2$ is at most $C r^6 B$ by Cauchy–Schwarz and the column square-sum bound, since all distances from the retained $i$ to the sites in $Q_{22r}(z)$ exceed $r$. There are $n/r^3$ grid points.

**When $y$ is far from the cluster.** For each realization $C=C_i$, surround it by a separator as follows. Use cells $Q_{r/2}(x)$ centred at $r$-grid points $x$, sharing their faces. Select all cells meeting $C$ and also all cells with centres within $2r$ of a selected original centre. Take the faces between the resulting union and cells left out. They separate $C$ and $y$ when $\operatorname{dist}(y,C)>20r$. Indeed the union lies within $3r$ of $C$, and a nearest-neighbour exit must visit such a face, also at edges or corners. Every site on an exposed face is between $2r$ and $3r$ from $C$. For the lower bound the outside cell centre is at least $3r$ from every original centre. Cover every possible face in advance by a bounded number of patches $P_z$ centred on it. This gives a list as in (C11). The larger cubes $Q_{Ks}(z)$ of the used patches have no cooled bonds and do not meet $C$. In particular they are intact in $F-C$.

Apply (K5) at the realized $C$ and then (K6), with its hypotheses supplied by (C7), (C3) and deletion. For a patch in the list put
\[
       p_i=1_{\{\operatorname{dist}(i,z)\ge r\}}\phi_F(i\leftrightarrow P_z).
\]
These weights capture every use of this patch, and $\sum_i p_i^2\le C B/A$ by (K1) and (C7), since the support of $p_i$ respects the same lower distance cutoff as $B$. The contribution charged to this patch is bounded by a constant times
\[
 \sum_{i,a,y} p_i\,
  \mathbb E_F\!\left[1_{\{i\leftrightarrow a,\ C_i\cap Q_{4r}(z)\ne\varnothing\}}
               \phi_{F-C_i}(y\leftrightarrow P_z)\right], \tag{C13}
\]
where $\operatorname{dist}(i,a)>100r$ and $\operatorname{dist}(y,z)\ge r$. The latter holds for every original term. We have dropped other conditions, including the requirement that the patch was actually used, **after** applying (K6). No comparison of rows on a damaged cube is needed.

In (C13), first combine the two clusters by (K2) and then reveal $D'=C_y$ first. The outer weight for $y$ is a cluster in $F$ hitting $P_z$. The inner sum over $i,a$ now uses the graph $J=F-D'$ and retains the condition that their common cluster hits $Q_{4r}(z)$. Explicitly, for $Q=Q_{4r}(z)$ the expectation in (C13) equals
\[
 \begin{aligned}
 &\phi_F(i\leftrightarrow a,\ i\leftrightarrow Q,\ y\leftrightarrow P_z,\ C_i\ne C_y)\\
 &=\mathbb E_F\left[
    1_{\{y\leftrightarrow P_z\}}\,
     \phi_{F-C_y}(i\leftrightarrow a,\ i\leftrightarrow Q)
                  \right].
 \end{aligned}
\]
These steps are equalities for the indicated events, since in either order the second cluster must be disjoint from the first. One endpoint is outside $Q_{12r}(z)$, so their common cluster meets each $S_h=\partial Q_{hr}(z)$, $h\in\{8,12\}$. For at least one of these shells both endpoints belong to
\[
                  I_h=\{u:\operatorname{dist}(u,S_h)\ge r\}.
\]
Indeed at most one endpoint is in $Q_{13r}(z)$ and the two open $r$-neighbourhoods are disjoint. Use the sum of these two bounds. By (K4) the contribution for each shell, conditionally on $D'$, has inner sum bounded by
\[
 C\sqrt{b B/A}\sum_{u\in I_h}\phi_{F-D'}(u\leftrightarrow S_h).
\]
Integrating $D'$ and summing in $y$ shows that (C13) is bounded by the sum over $h$ of
\[
 C\sqrt{b B/A}\!
 \sum_{\substack{y:\operatorname{dist}(y,z)\ge r\\ u\in I_h}}
   \phi_F(y\leftrightarrow P_z,\ u\leftrightarrow S_h,\ C_y\ne C_u).
 \tag{C14}
\]

If either $y$ or $u$ is within $Mr$ of $z$, the probability sum in (C14) costs at most $C r^3 b$. To check this use (K2) and the separate upper bounds. The restricted sum of either hit probability on this neighbourhood is at most $C r^3\sqrt A$, by the distance restrictions and (C2). Its sum over the full allowed set is at most $C(r^3\sqrt A+b/\sqrt A)$ by (C8). In the regime $X\ge U$ this is at most $C b/\sqrt A$. In the regime $X<U$ inequality (C12) is already immediate from its first term. This explains the lower distance cutoff in the definition of $I_h$.

If both are farther than $Mr$, a connection to $P_z$ first meets $S_h$. By (K1) the probability in (C14) is at most $T_F(y,u;S_h)$. The number of potential patches is at most $C n/r^3$. Summing (C14) over the list and applying (C11) bounds this far-from-cluster case by
\[
 C\sqrt{b B/A}\left(\frac{n}{r^3}r^3 b+
                                  \frac{n(-X'(\tau))}{v}\right).
\]
Divide by $n$ and add the near contributions to obtain (C12). In particular the factor $r^{-3}$ counting patches per site applies to the near cost $r^3 b$. In the term involving $-X'$ the average over all bonds of each core was already done in (C10), giving $v^{-1}$.

## C6. Integration

Put $\alpha=(1-\theta)/2>0$. For $H=X/U$ sufficiently large, (C6) gives $b\le C X$ and
\[
               \sqrt{b B/A}\le C X H^{-\alpha}.
\]
The terms of (C12) without a derivative can then be absorbed into half the left side. It follows that
\[
                   -X'(\tau)\ge c v X(\tau)\,(X(\tau)/U)^\alpha .
 \tag{C15}
\]
Since $X$ is nonincreasing, either $X(\epsilon/v)\le C U$ already or this inequality holds throughout $[0,\epsilon/v]$. In the latter case $(U/X)^\alpha$ increases at rate at least $c\alpha v$. Thus $X(\epsilon/v)\le C_\epsilon U$ in both cases. This uses no bound on the critical torus susceptibility at the initial end of the interval.

Griffiths bounds the average susceptibility on the uniformly reduced torus by the same number. By translation invariance on that torus the average equals a single row sum. Every fixed free cube centred at the origin embeds for $N$ large and has a central row sum at most the torus value by Griffiths. Enlarge the free cube to obtain $\chi(\beta_c-\epsilon/v)\le C_\epsilon U$. Together with (C5) the susceptibility comparison in (C1) follows. Now (W3) gives
\[
       c/r\le \frac{\chi_r}{r\chi}\le (2+1/r)\frac{H_{\rm plane}(0)}{\chi}
               \le C/\xi,
\]
where $H_{\rm plane}$ is the plane sum in [layers.md](layers.md), and all quantities here are at the uniformly reduced coupling. This and C2 of the present file prove the length bound. Equation (W4) gives the same comparison for $\xi_2$.

**Computer-assisted (certified, small examples only).** See [FK checks](tests/fk.py) with [output](tests/fk.txt) and [tube checks](tests/heat.py) with [output](tests/heat.txt). The latter exercise conditional covariance decomposition and the effects of localized cooling using integer transfer matrices. The ratios printed in the tube experiment are **numerical** and carry no uniformity claim.


**Computer-assisted (certified for the finite cases).** [Geometry checks](tests/geometry.py), [output](tests/geometry.txt), test the exposed faces on three-dimensional tori, including paths winding around the torus, and the probe clearances. [Weighted two-cluster sum](tests/reverse.py), [output](tests/reverse.txt), computes the two orders in (C13) by summing exact FK connected-set weights and checks the two-shell bound in (C14) separately for every resulting deleted graph. The path example has terms lost if one uses only a single prescribed shell.

