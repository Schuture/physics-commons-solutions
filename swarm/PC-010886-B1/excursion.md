# An obstruction to comparing changes in mirror hitting

**Refuted on finite induced subgraphs.** For the two-vacuum excursion bound (F7) one might try to compare the **loss** of hitting probability under deletion with the loss of the reflected spin pair. Even allowing a constant depending on the strength of the interaction, the following construction refutes this in the geometry of one larger half used in (F7). It is an obstruction to a proposed step for improving [the upper bound on $p$](mirror.md). It does not contradict (F7) or any assertion about the undepleted critical lattice.

Take $P$ the plane of first coordinate zero, $\theta$ its reflection, $x$ a site in the positive half, $F$ a finite induced lattice graph at a fixed $0<K<\infty$, and write
\[
 g(F)=G_F(x,\theta x),\quad
 q(F)=\Pr_F^{\varnothing,\varnothing}(C_x\cap P\ne\varnothing).
\]
Here $C_x$ is the component in the sum as in (F1). The negative half contains the reflection of the positive half. Even if $D$ is a single pair of mirror-image sites off the plane, disjoint from $x,\theta x$, the ratio
\[
                 \frac{q(F)-q(F-D)}{g(F)-g(F-D)}                       \tag{H1}
\]
is unbounded above, with both differences positive. The same holds if the denominator is computed on the larger symmetric graph obtained by restoring the missing reflected vertices of the positive half. The constant two in (F7) therefore cannot simply be replaced by a larger constant to perform such a subtraction.

### Why consider (H1)?

**Proved.** In [Y1](mirror.md) there is a Cauchy–Schwarz loss in retaining only the escape event. For marks $a,b$ there is the more precise equality
\[
 \mathbb E_F^{0,0}
  [1_{\{C_x\cap P\ne\varnothing\}}(G_F-G_{F-C_x})(a,b)]
 = G_F(a,b)\,\mathbb E_F^{ab,0}[q(F)-q(F-C_{ab})].                      \tag{H2}
\]
Use zero probability for a missing starting site. Indeed the second terms on both sides count the mass with sources $ab,\varnothing$ where the component of $x$ misses the marked component and meets $P$. Expose these two components in either order as in (V10). The same argument works with any target set. For a singleton target $v$ the right side is
$G_F(a,b)\mathbb E^{ab,0}[G_F(x,v)^2-G_{F-C_{ab}}(x,v)^2]$ by (F1). It is at most $2G_F(x,v)J(x,v,a,b)$. A uniform comparison of the numerator of (H1) for arbitrary deletions with the corresponding difference of the pair in the same graph would give a bound by $C J(x,\theta x,a,b)$ for (H2). The obstruction here is to this deterministic route. A comparison after averaging over a marked cluster remains a different question.

## H1. Two-terminal calculations

**Proved.** Suppose that every path between two terminals $x,\theta x$ meets $P$. Two such networks, otherwise disjoint and with the terminals identified in parallel, have parameters
\[
 (g,q)=\left(\frac{g_1+g_2}{1+g_1g_2},
       1-\frac{(1-q_1)(1-q_2)}{(1+g_1g_2)^2}\right).                  \tag{H3}
\]
For a vacuum on the union, the parities induced on the two terminals by either network must be the same for both networks, empty or the two terminals. The weights relative to the two vacuum partition functions are $1,g_1g_2$. For sources at the terminals the two possibilities have weights $g_1,g_2$. This proves the first coordinate. In two vacua a miss forces both parities to be empty in each network, since a nonempty parity would connect the terminals. Conditional on that choice both components from $x$ must miss. On separate misses the union misses too, since neither can reach the other terminal. This gives the second coordinate.

Extending both ends by pendant paths of common length $d$, on their respective sides with new endpoints as terminals, multiplies **both** entries by $t^{2d}$ where $t=\tanh K$. The pair follows by summing leaf spins. All new counts in a vacuum are even. A given pendant edge is occupied in at least one of the vacua with probability $1-1/\cosh^2 K=t^2$, independently. The near path must be fully occupied for a hit.

For a network formed by just two paths, one from each terminal, joined at a single $p\in P$, the entries are $g=ab,\ q=a^2$ for respective endpoint-to-$p$ correlations $a,b$. This remains true if each path is replaced by a network on its own side, since each vacuum restricts independently to both networks by parity at $p$, and (F1) with the singleton $p$ gives the square. Finite hanging branches touching a rest graph in just one vertex and containing no relevant site away from that vertex can be discarded for the same reason.

## H2. The graphs

**Proved.** Use heights $h\ge2$, set $t=\tanh K$ and write
\[
 a=t^{2h+3},\qquad b=t\frac{t^2+t^{2h+2}}{1+t^{2h+4}},
 \qquad s=ab,\quad r=a^2,\quad \lambda=t^6 .
\]
Here $t^3\le b<1$ and $s\asymp_t a$. In a symmetric graph use levels $i=0,\ldots,n$ with terminals $x_i=(3,3i,0)$ and their reflections. Join successive terminals by straight length-three paths on each side. At level $i$ place $y_i=(1,3i,0)$, joined to $p_i=(0,3i,0)$. Between $x_i,y_i$ include both the straight length-two path and a path going up $h$ steps in the third coordinate, across two steps and down $h$ steps. Reflect this entire construction. In the resulting graph $F^*$ remove all $(2,3i,0)$, only on the positive side, to obtain $F$. All the stated graphs are induced on their listed sites. Distinct levels are spaced three apart with only the connecting straight paths between them. In a level the two vertical columns are two apart and their horizontal bridges are separated by at least two. Thus nearest-neighbour adjacency introduces no extra edges.

At each level in $F$ the network through $p_i$ has parameters $(s,r)$ by H1. The short and long paths on the negative side enter in parallel, giving $b$ as above after the last step. The final marks are $x=x_n$ and its reflection. Delete $D=\{(3,0,1),(-3,0,1)\}$. This breaks the two long paths at level zero. In $F-D$ the initial entries become $(0,0)$, since the positive terminal cannot reach the mirror in level zero. Use $(g_i,q_i)$ and $(u_i,v_i)$ for the entries after including levels through $i$ with marks at $x_i,\theta x_i$, for $F$ and $F-D$ respectively. The starting pairs are $(s,r)$ and $(0,0)$. Each step first extends the terminals and then combines with a **new** network in parallel. Thus the update of either pair is
\[
            (g,q)\longmapsto
 \left(\frac{s+\lambda g}{1+s\lambda g},
        1-\frac{(1-r)(1-\lambda q)}{(1+s\lambda g)^2}\right).           \tag{H4}
\]
Equivalently one may extend the *last* terminals as well as every other pair, and start both recursions with a first extension. This multiplies the two final differences by the same $\lambda$. The tests use both conventions.

## H3. Divergence

**Proved.** Uniformly in $i$, $g_i\le s/(1-\lambda)$ and $q_i\le (r+2s^2/(1-\lambda))/(1-\lambda)$, by (H4) and $1-(1+x)^{-2}\le 2x$ for $x\ge0$. The smaller graph satisfies the same bounds. Both differences stay strictly positive by (H4). Put $z_i=(q_i-v_i)/(g_i-u_i)$, $x'=\lambda g_i,\ u'=\lambda u_i,\ v'=\lambda v_i$. Subtract (H4) at equal parameters to obtain
\[
\begin{split}
 g_{i+1}-u_{i+1}&=\frac{\lambda(1-s^2)}{(1+s x')(1+s u')}(g_i-u_i),\\
 z_{i+1}&=\frac{1-r}{1-s^2}\frac{1+s u'}{1+s x'}z_i+
 \frac{(1-r)(1-v')s[2+s(x'+u')]}{(1-s^2)(1+s x')(1+s u')}.
\end{split}                                                          \tag{H5}
\]
The multiplier of $z_i$ is at least $1-C_t a^2$. The additive term is at least $s/8$ for $h$ sufficiently large since $r,v'\le1/2$ then. Take $n=\lfloor a^{-2}\rfloor$. Iteration gives $z_n\ge c_t n s\ge c'_t/a$, because $(1-C_t a^2)^n$ is bounded below by a positive constant as $h\to\infty$. This proves the assertion for (H1).

For $F^*$ the same first recursion has branch pair $b^2\ge t^6$ instead of $s$. The first coordinate gap is initially strictly positive, since breaking the long path lowers the parallel pair for $0<t<1$. It is initially at most one. Hence the final gap in $F^*$ is at most $[\lambda(1-t^{12})]^n$. In $F$ the first line of (H5) gives $g_n-u_n\ge c_t s\lambda^n$. Thus the ratio with this replacement of the denominator also goes to infinity. All estimates concern one fixed positive finite coupling, which may in particular be the cubic critical coupling.

## H4. A lower bound on the constant in the symmetric case

**Proved for finite graphs with arbitrary strengths.** Even the original (F7) for identical halves needs a constant at least $\sqrt2$ over general graphs with this reflection structure. Start with a path of two edges through one mirror vertex with $g=q$ any small positive number. Put two copies in parallel, then extend both ends with edges of strength having squared hyperbolic tangent $(1+g^2)/2$. This restores $g$. By (H3) the ratio $z=q/g$ changes by
\[
                    z_{\rm new}-z=
          \frac{g(2-z^2-2gz+g^2)}{2(1+g^2)} .
\]
Starting at one, the iterates increase to $\sqrt{2+2g^2}-g$ for small $g$. Indeed the update is increasing on $[1,\sqrt2]$ for $g$ sufficiently small and its fixed point there has that value. Let $g\downarrow0$. This argument does not locate the best constant on cubic lattice subgraphs.

**Computer-assisted (certified for the tested cases).** [excursion.py](tests/excursion.py), [output](tests/excursion.txt), checks the series and parallel calculations against independent spin and connected-set sums, then checks the difference recurrence by rational arithmetic. Its last binary iterates are rounded down after each step. [Finite tests for (H2)](tests/mixed.py) and [output](tests/mixed.txt) use the two orders of deleting components. **Numerical.** [escape.py](tests/explore/escape.py), [output](tests/explore/escape.txt), suggested the failure of a loss comparison with constant two. It uses general graphs and includes raw ratios even on subgraphs where the mirror dominance hypothesis fails. [fold.py](tests/explore/fold.py) and [output](tests/explore/fold.txt) explore the folded counting problem. I have no upper improvement to the universal factor two of (F7).

## H5. Signed tests and a comparison which does hold

**Proved identities.** Fix sites $i,l$, $g=G(i,l)>0$. Define a matrix on the sites of the graph by
\[
 R_{ab}=g J(i,l,a,b)-\mathbb E^{0,0}[D_l(i,a)D_l(i,b)].
\]
With (F1) and the identity in the proof of (F2) this is
\[
 R_{ab}=G(a,b)\mathbb E^{ab,0}
                 [(g-G'(i,l))G'(i,l)]\ \ge0
\]
entrywise, where the prime denotes deletion of $C_{ab}$. It also has a useful representation
\[
 R_{ab}=g^2\left(\mathbb E^{il,0}G_{-C}(a,b)
                     -\mathbb E^{il,il}G_{-C}(a,b)\right),             \tag{H6}
\]
where $C$ is the union component at $i$ containing $l$. In the first term after expansion, $G(a,b)\mathbb E^{ab,0}G'(i,l)$ is the mass of disjoint marked components in the experiment $ab,il$. Expose the component of $i$ first. In the second, $G(a,b)\mathbb E^{ab,0}G'(i,l)^2$ requires $i,l$ to be together off the marked component in $ab,0$. Expose this unmarked component first, switch both colours on a path between $i,l$ inside it, then use the exterior $ab$ mass. This proves (H6), with the same conventions for repeated marks as in (F1).

**Heuristic, open in this submission.** Is $R$ positive semidefinite? This would extend the intermediate site bound of (F2) to a signed vector in the two slots $a,b$. One sufficient condition follows by conditioning in (H6) on the vertex set $T$ of the component of $i$ in the **first** current. Its law is identical in the two terms. Outside it the first current is a vacuum on $F-T$. The second is on $F$, with sources respectively empty or $il$. Thus a sufficient condition is positive semidefiniteness of the difference of the expected remaining Gram matrices after erasure at any fixed such $T$. Entrywise comparison by itself is insufficient for this. For example to compute that difference, sum over all nonempty $A$ disjoint from $T$, weighting the connected $ab,0$ mass on $A$ before normalization by
\[
  \frac{Z_{F-T-A} Z_{F-A}}{Z_{F-T} Z_F}
       \left(1-\frac{G_{F-A}(i,l)}g\right).
\]
Indeed the marked exterior component must miss $T$, and on $A$ both currents have identical interactions. On the rest of the graph the only change is the source pair $il$ in the second current. The connected mass on a fixed vertex set need not itself be a positive semidefinite matrix. For two vertices joined by one bond the off-diagonal connected mass divided by the squared partition function is $\tanh K$, the diagonal $\tanh^2 K$.

**Proved for gluing instead.** Take two identical full spin systems with equal couplings in each, and impose agreement of site spins between the copies on an increasing set of sites. The variance of $W=\sigma(f)-\sigma'(f)$ decreases weakly under this operation for every signed $f$. Indeed insert any agreement constraint as a limit of a ferromagnetic coupling $k$ between the corresponding sites $j,j'$. At finite couplings the derivative of the variance with respect to $k$ is
\[
     2G(j,W)G(j',W)-2J(j,j',W,W)\le0.
\]
The two factors in the product are negatives of one another by exchange symmetry. The second term has the indicated sign by the signed-field argument in [F2](finite.md). Taking limits gives the claim. This proof uses two symmetric copies. It does not settle the comparison with unequal graphs after conditioning in (H6).

**Computer-assisted (certified on the stated examples).** [mixed.py](tests/mixed.py), [output](tests/mixed.txt), checks the identities in both representations, the principal minors of $R$ and the gluing inequality in small instances. **Numerical.** [signed.py](tests/explore/signed.py), [output](tests/explore/signed.txt), tests the matrix using the last line of (F1) for joint visits. [fixed.py](tests/explore/fixed.py), [output](tests/explore/fixed.txt), tests the sufficient condition with the displayed weight multiplied by $g$. The cutoff on negative eigenvalues in both searches is $-10^{-10}$. These questions play no role in (MIR).

