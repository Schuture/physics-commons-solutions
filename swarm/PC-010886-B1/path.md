# A polynomial prefactor for the two-point function

**Proved.** With the definitions and hypotheses of [directional.md](directional.md), uniformly for $\|x\|_\infty\ge R$,
\[
     \boxed{\displaystyle
        \frac{c}{(1+|x|/R)^2}
         \ \le\ \frac{G_\beta(x)}{g_R e^{-\rho_\beta(x)}}\ \le C .}     \tag{N12}
\]
Here $\beta=\beta_c-t,\ t>0$ small and $R=R(t)$ from I1. The bound improves the error in (N7) from a squared logarithm to a single logarithm. [Campanino, Ioffe and Velenik, Theorem A, (2.1)–(2.4)](https://arxiv.org/pdf/math/0111274) prove the much more precise Ornstein–Zernike asymptotics at **fixed** subcritical temperature and give the random-line cutting method. We use that representation, with cuts in small cubes in a prescribed order. The normalization at such a cut and the control of the sum over possible cuts are both important for uniformity. We use [the convolution estimate (BR2)](curvature.md), whose proof uses only the earlier directional estimates.

Write $A=g_R$ and $F(x)=\min(1,G_\beta(x)/A)$. Then $G_\beta(x)\asymp A F(x)$ when $\|x\|_\infty\ge aR$ for any fixed $a>0$. Also $F(x)/F(y)$ is bounded above and below if $\|x-y\|_\infty\le C_0 R$, with constants depending on $C_0$, by (N9) and I2. Below use max distances.

## N10. An intact disordered cube in an arbitrary graph

Suppose a finite zero-field ferromagnetic graph $H$ contains the ordinary disordered cube $Q_{Mr}(z)$ with internal coupling $\beta$, with exterior attachments only at its boundary. Here $M$ is a sufficiently large fixed integer, $Mr\le R$, and $r$ is large. For sites $p,q$ outside this cube, $u\in Q_r(z)$ and $P=Q_{\lfloor\delta r\rfloor}(z)$ with $\delta>0$ sufficiently small fixed, we claim
\[
 \begin{split}
 G_H(p,u)&\asymp G_H(p,z),\\
 m_H(p\mid P)&\le C G_H(p,z)/\sqrt{g_r},\\
 G_H(p,z)G_H(q,z)&\le C g_r G_H(p,q).
 \end{split}                                                         \tag{N13}
\]
We only need $r$ a fixed multiple of $R$, rounded. These bounds also permit zero rows. They are a disordered version of the spin bounds of item 107 of [the checked statements](cert/README.md).

Within $Q_{4r}(z)$ the rows are comparable to $g_l$ at distance $l$, with $g_0=1$ and constants uniform for $M$ large. The upper bound follows by conditioning in disjoint cubes and (A2). For the lower, the infinite disordered row is comparable to $g_l$ by I2. Deletion down to the intact cube costs at most $C g_{Mr}$ by the pin bound of (PZ2) and (A2), conditioning on a separating layer at radius $Mr$. For large $M$ this loss is smaller than half the lower bound by (A1). The finite intact cube is dominated by $H$. Use [PZ1–PZ3](perforated.md) with these local row estimates. The projection and two-visit bounds hold on general finite graphs.

Put $b=G_H(p,V)$, with $V$ uniform on $Q_{2r}(z)$. For $u$ as above, (PZ3) with endpoints $p,u$ and test $V$ gives
\[
             c\,g_r^2 b^2\le C G_H(p,u)g_r^2 b .
\]
Indeed for each $w$ in the cube the average over $v$ there of $G_H(w,v)G_H(v,u)$ is at most $C g_r^2$ by Cauchy–Schwarz and (PZ1). This proves the lower comparison to $b$.

For the upper, maximize $d^3G_H(p,w)$ over $w\in Q_{2r}(z)$, where $d$ is distance to the complement. Denote the maximizing row value by $a$. At bounded $d$ the maximum is at most $C r^3 b$ by summation. Otherwise take $W$ uniform on $Q_{\lfloor d/2\rfloor}(w)$ and $S$ the layer of radius $\lfloor d/3\rfloor$ about $w$. Every row from $p$ on $S$ is at most $8a$. On $S$ the row from $W$ is comparable to $g_d$. For any positive predictor $\pi$ on $S$ apply (PZ3) with endpoints $p,W$ to get
\[
  c\, g_d^2 G_H(p,\pi)^2
       \le C G_H(p,W)\,a\,g_d\,G_H(\pi,\pi).
\]
Thus $p_S(p)^2\le C a G_H(p,W)/g_d$. Since $p_S(w)^2\le C g_d$ by the conditional spin bound, cutting on $S$ with (PZ2) gives $a^2\le C a G_H(p,W)$. But $G_H(p,W)\le C(r/d)^3 b$. This proves the upper bound, and the first line of (N13) follows. With both rows now comparable, apply (PZ3) on the inner cube with endpoints $p,q$ to obtain the last line of (N13).

For the middle line add a ghost wiring $P$, using the limit of increasing couplings. Write $m_v=m_H(v\mid P)$. On the shell $S$ of radius $r$ about $z$,
\[
 m_v\le C g_r/\sqrt{g_{\lfloor\delta r\rfloor}}+C\sqrt{g_{Mr}}
                       \le \epsilon\sqrt{g_r}.
\]
Indeed put all plus on the exterior boundary. By (I2) the increase due to pinning $P$ is no larger than with no exterior pin, and the latter pin response is bounded by the critical single-site version of (G5). Use (A2) around $v$ for the exterior pin alone. Choose $M$ large and then $\delta$ small by (A1). The row from $p$ to $v$ in the enlarged graph is at most $C G_H(p,z)+m_p m_v$ by (K1) and the first line of (N13). Each probability on $S$ has energy at least $c g_r$ by the local lower bound. Thus (PZ2), cutting between $p$ and the ghost on $S$, gives
\[
       m_p\le (C/g_r)\big(G_H(p,z)+m_p\epsilon\sqrt{g_r}\big)
                                      \epsilon\sqrt{g_r}.
\]
All constants in this last inequality are independent of $\epsilon$ by the uniform estimates above. Absorb for sufficiently small $\epsilon$. This proves (N13).

In particular adding a ghost wiring $P$ increases correlations of exterior sites by at most a bounded factor by (K1) and (N13). If there are several such cubes with disjoint enlargements, the same holds for each addition, even when an exterior mark is another ghost.


## N11. Ordered visits in the high-temperature expansion

Take a finite free box initially. For a graph $H$ with edge set $E$ and weights $t_e=\tanh K_e$, let $Z_0(H)$ be the sum of $\prod_{e\in D}t_e$ over even edge sets $D\subseteq E$. For boundary $x,y$ in place of the empty boundary the sum is $Z_0(H)G_H(x,y)$ by expanding the spin weights. Use the measure with this boundary and with denominator $Z_0(H)$, of mass $G_H(x,y)$. Its random edge set has the parity distribution of a current of sources $xy$ after normalization. In particular an upper bound for the mass of any walk from $x$ to $y$ along its edges visiting a set $P$ is
\[
                        m_H(x\mid P)m_H(y\mid P).                      \tag{N14}
\]
This is the bound for the **event** that such a walk exists. Add a vacuum and use (BR7), which holds on any finite graph.

Order edges at each vertex. Starting at $x$, query untested incident edges in order, proceeding on the first found in $D$. Stop at $y$. Untested edges in $D$ have boundary given by the current vertex and $y$, so there is no premature stop. For a legal prefix $\gamma$ ending in $w$ let $\Delta$ be the set of all tested edges. The mass of that prefix is
\[
   q_H(\gamma) G_{H-\Delta}(w,y),\qquad
   q_H(\gamma)=\left(\prod_{e\ \mathrm{taken}}t_e\right)
                       Z_0(H-\Delta)/Z_0(H).                           \tag{N15}
\]
Conditional on the prefix, the continuation uses the untested edges with the two new marks. Here $H-\Delta$ deletes **edges**, retaining all sites. The formula follows by factoring the weight on tested edges, including weight one for edges tested absent. It applies to prefixes cut on first reaching a specified set.

Take up to three small cubes $P_i=Q_h(z_i)$ in the original lattice, with centres mutually and from $x,y$ at distances at least $R/2$, with $h=\lfloor\delta r\rfloor$, $r=\lfloor R/(32M)\rfloor$ as in (N13). Use a free box containing the enlarged cubes. Prescribe that the path visits $P_1,\ldots,P_k$ in this order, using the first hit of each successive cube. Require that through each such hit the whole prefix stays outside the cubes of radius $\lfloor R/4\rfloor$ about **all later** centres. With $z_0=x,z_{k+1}=y$, the mass satisfying this prescription is at most
\[
                       C A\prod_{i=1}^{k+1} F(z_i-z_{i-1}).             \tag{N16}
\]
For $k=0$ we require $\|x-y\|_\infty\ge R/2$.

To see this, allow a new vertex $g_i$ wiring each of some later cubes by a star, and choose the original query orders unchanged with new edges last. Wiring can use $t_e=1$ on these stars by a finite-graph limit. When removing the last visit from a prescription the following two facts apply.

* For a prefix through the preceding visit, adding the new star at the last cube $P_i$ changes $q_H(\gamma)$ by at most a bounded factor. Indeed no tested edge is near that cube. If $H^+$ is the graph with that star, $q_H/q_{H^+}$ is the ratio of the expectations in $H$ and $H-\Delta$ of $\cosh(L\sum_{P_i}\sigma_z)$, with $L$ the new coupling before passing to the limit. This follows by adding the ghost to the spin partition function, as all hyperbolic cosine factors from single edges cancel. Conditional on the shell at radius $\lfloor R/8\rfloor$ about $z_i$, both interior laws are identical. Under any two such assignments the probabilities of each spin pattern on $P_i$ are within a bounded ratio. Apply the log cross ratio proof following (G5) in [ghost.md](ghost.md) on this cube. Its wired pair between $P_i$ and the shell is at most $1/2$ by (G5) and (A1), choosing $\delta$ smaller if necessary. The ratio bound holds also for the positive function above and any mixtures of the shell laws.
* The mean at the current terminal $q$ when $P_i$ is pinned in $H$ is at most $C\sqrt A F(y-z_i)$ if $q=y$, and $C F(z_{i+1}-z_i)$ if $q=g_{i+1}$. Indeed remove the other, unused stars at bounded multiplicative cost for the pair between $g_i$ and $q$ by the consequence of (N13). Apply (N13) once, or once at each of the two stars, and bound the ordinary pair by the full disordered row. We used $g_r\asymp A$.

For precision, when cuts $1,\ldots,i$ remain, $H$ has the stars with indices above $i$, and the terminal is $y$ or $g_{i+1}$ as appropriate. Stop at the first prescribed hit of $P_{i-1}$ (empty prefix for $i=1$). For each admissible prefix ending at $w$ the residual mass from $w$ to $q$ with the last visit required is at most
\[
          m_{H-\Delta}(w\mid P_i)\,m_H(q\mid P_i)
          =G_{H^+-\Delta}(w,g_i)\,m_H(q\mid P_i)
\]
by (N14) and Griffiths. Multiply by $q_H(\gamma)$ and apply the two facts just proved. The resulting prefix masses in $H^+$ with terminal $g_i$ sum to at most the mass with the first $i-1$ cuts required. In fact the prefixes are disjoint first-hit specifications also in this new path problem. They have tested no edge incident to $g_i$ or to the sites on which its star is based. Dropping the avoidance condition for $P_i$ only enlarges the result. Iterate and finally bound the pair between $x$ and $g_1$ by $C\sqrt A F(z_1-x)$ as above. This proves (N16).


## N12. Dividing a path in half

We show for $\|x\|_\infty\ge100R$ that
\[
             F(2x)\le C (|x|/R)^2 F(x)^2.                              \tag{N17}
\]
Extract a path from $0$ to $2x$ as above. Use a large free box, first restricting the path to its concentric half so all cubes to be used are intact. The discarded mass tends to zero by (F7) with the endpoints fixed.

Select vertices in reverse chronological order. Start with $2x$. Given a selected point, if its distance to the origin exceeds $R$, select the vertex just before the **first** entrance into its closed $R$-cube along the path. Stop when a selected point lies within $R$ of the origin. Discard this last point and place the origin first in the forward order. The remaining ordered points have successive distances at most $2R+1$, and each pair has distance greater than $R$. In fact the entire original prefix through any earlier one stays outside the $R$-cube of any later one. This is why the construction used first entrance while proceeding backwards.

Connect the selected points, including the endpoints, by a continuous polygonal path $P:[0,1]\to\mathbb R^3$. There are three cuts, in order with repetitions and endpoints allowed, at which the positions $u_1,u_2,u_3$ satisfy
\[
                             u_1-u_2+u_3=x .
\]
Here is the elementary antipodal argument for completeness. For $a\in S^3\subset\mathbb R^4$ split $[0,1]$ into four intervals of lengths $a_i^2$ in order. Sum the displacement of $P$ on each interval with sign $\operatorname{sgn} a_i$. This is a continuous odd map to $\mathbb R^3$. It has a zero. Indeed otherwise use a fine antipodally symmetric triangulation of $S^3$ respecting the successive coordinate hemispheres (radially project iterated barycentric subdivisions of the boundary of the four-dimensional cross polytope). Label each vertex by the signed coordinate vector of the largest absolute output coordinate, breaking ties by first index. By compactness and a positive minimum norm no small simplex contains opposite labels. Thus there is an antipodal simplicial map to the octahedron boundary. Over $\mathbb F_2$ take the image chains $c_j$ of the positive hemispheres of the nested spheres $S^j$, $0\le j\le3$, and write $a_*$ for the antipodal operation on chains. Each interior face occurs twice and each boundary face once, giving
$\partial c_{j+1}=(1+a_*)c_j$, with $c_0$ one vertex. The simplicial map sends collapsed simplices to zero in their original dimension, which commutes with boundary since the possible surviving faces in a collapse occur twice. Now $c_3=0$. Since simplices of the octahedron boundary come in free antipodal pairs, $\ker(1+a_*)=\operatorname{im}(1+a_*)$ in each chain group. Successively
\[
 c_2=(1+a_*)b_2,\qquad
 c_1+\partial b_2=(1+a_*)b_1,\qquad
 c_0+\partial b_1=(1+a_*)b_0,
\]
contradicting the odd total coefficient of the last left side. This proves the zero assertion. Join adjacent intervals with the same sign. The displacements in each of the two classes sum to $x$. This gives the displayed cut rule, padding with cuts at the end if necessary.

Round each cut back to a selected vertex by rounding the time down to the preceding mesh point. Approximate each distinct interior vertex so obtained by a nearest $h\mathbb Z^3$ point, using the same choice for repeats and leaving endpoints unchanged. Call the resulting ordered list $z_1,z_2,z_3$. We have
\[
             \|z_1-z_2+z_3-x\|_\infty\le 10R .
\]
The distinct interior centres are at distances at least $R/2$ from one another and both endpoints. The path visits their $h$-cubes as prescribed in (N16) since its prefix avoids later enlarged cubes. Repetitions and endpoint cuts simply give factors $F(0)=1$.

Thus we can bound the mass by summing (N16) over all triples satisfying the last displacement bound. Put $z_0=0,z_4=2x$, $w_i=z_i-z_{i-1}$. Each $w_i$ is in $h\mathbb Z^3$ or a translate by one of $0,\pm 2x$. There are a bounded number of choices for $w_1+w_3$ since it is within $10R$ of $x$ on these meshes. Then $w_2+w_4$ is fixed and also within $10R$ of $x$. On any of the meshes
\[
 \sum_w F(w)F(x-w)
   \le C R^{-3}\sum_{u\in\mathbb Z^3} F(u)F(x-u)
   \le \frac{C}{R^3 A^2}\sum_u G_\beta(u)G_\beta(x-u)
   \le C (|x|/R) F(x).
\]
For the first inequality average over cubes of side $h\asymp R$, using local comparability of $F$, and for the last use (BR2). We may shift $x$ inside the second factor by a distance at most $10R$ at constant cost. Apply this sum separately to the odd and even increments, dropping any ordering restrictions, and pass to free exhaustion. This proves (N17).

In the notation of N9, this gives $d(x)\le d(2x)/2+\log(|x|/R)+C$. Iterating with weights $2^{-j}$ gives $d(x)\le \rho_\beta(x)+2\log(|x|/R)+C'$. Use I2 for bounded $|x|/R$ and the original upper bound of (N7) to conclude (N12).

**Computer-assisted (certified, finite tests).** [spine.py](tests/spine.py) and [output](tests/spine.txt) check (N14)–(N15) at the cuts and the prefix change and induction by enumerating all parity configurations on a graph with three two-site targets. They also check the reverse selection, prefix clearance and the approximate three-cut equation on deterministic seeded examples with loops. The proof of existence of exact cuts on polygonal paths is independent of those tests.

