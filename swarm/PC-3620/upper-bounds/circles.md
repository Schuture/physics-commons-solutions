# Counting two successive transfers in 3D

**Proved.** For either 3D problem I improve (Pf14) of [parity.md](parity.md) to
\[
                    w\le 2^{160} K e^{15/8}.                    \tag{Ci1}
\]
The hypotheses are exactly the same. In the normalization of (1), \(0<e\le 2^{-400}\), \(W=eV=A+B\), with the slow transfers in \(A\) of length at most \(e\) and those in \(B\) of length in \([2-e,2+e]\). For some \(K\ge1\) the total absolute coefficient mass of \(B\) in any spherical cap of chord radius \(a\ge\sqrt e\) is at most \(K\sqrt e\,a^2\). This permits separated directions, and also clusters of very close directions. No additional assumption on the slow transfers is made. This is a conditional estimate, with the same unrestricted lattice shapes as in the question.

All statements in §§1–4 are **proved**. I use the parity test and its notation, particularly (Pf1), (Pf4)–(Pf7), the angular bound in §3, and (Pf16)–(Pf17). I give the elementary graph argument for incidences here.

## 1. A planar incidence bound

Let \(0<s\le2^{-30}\). Take two finite planar sets of points \(x\) and \(y\), each set separately \(s\)-separated in Euclidean distance. Restrict to
\[
  1/8\le|x|\le1,\qquad 1/16\le|y|\le4.
\]
Then the number of pairs satisfying
\[
              |F(x,y)|\le 16s^2,\qquad
             F(x,y)=3|x|^2+|y|^2-4x\cdot y                    \tag{Ci2}
\]
is at most \(2^{64}s^{-8/3}\).

For fixed \(y\) the zero set is the circle with center \(2y/3\) and radius \(|y|/3\). The distance of an incident \(x\) to it is at most \(16s^2/|y|\le256s^2\), by the difference of squares. Draw disjoint disks of a common radius between \(256s^2\) and \(512s^2\) about the \(x\)'s. Avoid the finitely many choices producing contacts of tangency with the circles or having any circle intersection on a disk boundary. Count all visits of circles to disks, including any extra visits. Each visit implies
\[
                   |F(x,y)|\le 2^{15}s^2,                     \tag{Ci3}
\]
using the gradient bound \(28\) on the intervening segment in \(x\).

**Multiplicity.** Two different disks receive joint visits from at most \(2^{50}\) circles. To see this take their centers \(x,z\), put \(d=|x-z|\ge s\), and write \(y-2x=(u,v)\) in orthonormal coordinates with first direction from \(x\) toward \(z\). Since \(F(x,y)=|y-2x|^2-|x|^2\), apply (Ci3) twice and subtract to obtain
\[
 |u-u_0|\le 2^{14}s^2/d,\quad
 u_0=d+\frac{|x|^2-|z|^2}{4d},\qquad
 |u^2+v^2-|x|^2|\le2^{15}s^2.                                \tag{Ci4}
\]
If \(d\le 1/64\), then \(|u_0|\le |x|/2+5d/4\le .66|x|\) and
\[
      \big|v^2-(|x|^2-u_0^2)\big|\le2^{17}s .
\]
Thus \(v\) is within \(2^{22}s\) of one of the two signed square roots of \(|x|^2-u_0^2\), using \(\sqrt{|x|^2-u_0^2}\ge1/16\). If \(d>1/64\), then \(|u-u_0|\le2^{20}s^2\) and \(\big|v^2-(|x|^2-u_0^2)\big|\le 2^{25}s^2\), since \(|u|\le6\), \(|u_0|\le7\). Take square roots with the negative part of \(|x|^2-u_0^2\) replaced by zero. In both cases \(y\) is in the union of two disks of radius \(2^{23}s\). Disjoint open disks of radius \(s/2\) about the \(y\)'s give the stated multiplicity by area comparison.

**Graph argument.** If there are \(N\) disks, \(M\) circles and \(I\) visits, join the centers of successively visited disks in the circular order of each circle, omitting the closing edge. Each visited disk cuts out one connected arc, since its radius is smaller than the circle radius. Draw the edges on the remaining arcs and use radial segments inside the disks. This yields at least \(I-M\) edges with no loops, and each pair of circles supplies at most two intersections of the drawn arcs outside the disks. Radial pieces have distinct directions at a vertex by the choice of disk radius. Tangencies and multiple intersections can be separated locally with at most one crossing per intersecting pair at each intersection, by reconnecting their ends by chords in a sufficiently small disk and perturbing slightly. Retain one edge from each family between the same two vertices. This gives a simple graph with
\[
       (I-M)/2^{50}\le E',\qquad
       \text{at most } M^2\text{ crossings in this drawing}.
\]

For clarity the graph bound we use is \(E'\le6N+8(NM)^{2/3}\). Here are details. A simple graph drawn in the plane without crossings has at most \(3N\) edges. One elementary proof is component by component. On a connected component with \(v\ge3\) vertices and \(a\) edges the number of complementary regions is at least \(a-v+2\). Start with a tree on its vertices in the graph, chosen by adding edges to previously unreached vertices. Each remaining edge splits at least one region, since its interior before insertion is in one region and it completes a simple cycle. Points on opposite sides near an interior regular point of this edge have winding numbers differing by one about that cycle, so are separated after insertion. For the latter fact one can take polygonal drawings. Along a straight subsegment containing the point the two changes of argument tend to opposite values \(\pi,-\pi\) as the two points approach it, and the rest has the same limit on both sides. Use the winding facts in [winding.md](winding.md) §2. The piecewise smooth drawings here may be polygonalized by subdivision, keeping the cyclic order in small disks at the vertices and crossings and using disjoint narrow neighborhoods of the remaining simple arcs. Each region uses at least three edge sides, counting both sides of a bridge if used twice. Indeed the next directed side around the region at each vertex is determined by the cyclic order. Every region meets a side and contains at least one such boundary walk along its closure. A walk of length one would be a loop and one of length two would require parallel edges or a single isolated edge component. Thus \(3(a-v+2)\le2a\). Components with fewer vertices satisfy the bound directly.

Take a drawing with the minimum number of crossings among drawings with finitely many ordinary double crossings, allowing piecewise linear arcs. No adjacent edges cross there. If they did, swap their portions from the common endpoint to a crossing and smooth the two new turns at that crossing. This eliminates that crossing without adding any, since all other portions are simply reassigned. Any self-loops along the resulting paths can be erased, with turns smoothed locally. Likewise one may take all individual edges simple. Hence each crossing requires four distinct vertices. Keep vertices independently with probability \(p\) and take their induced drawing. Removing at most one edge per retained crossing makes it planar. By expectation,
\[
             p^2 E'\le 3pN+p^4 M^2 .
\]
If \(E'>6N\), setting \(p=6N/E'\) gives \((E')^3\le72N^2 M^2\), proving the bound. Finally \(N\le 2^4s^{-2}, M\le2^7s^{-2}\) by disjoint disks. Substitution proves the incidence bound of (Ci2).

## 2. Stereographic coordinates for the two transfers

Use the radial projections \(Q_b,Q_c\) in parity.md §4.1 with \(b\ge c\ge e\), on the groups for \(|E(p)|=\big||p|^2-1\big|\). In particular \(Q_e\) uses \(|E|\le e\), the groups above that use \(b/2<|E|\le b\), and the last group, of width parameter in \([1,2)\), has no upper cutoff. The main new estimate is
\[
             \|Q_b B Q_c\|\le 2^{45}K
                       \min\{e,\sqrt e\, b^{2/3}c^{1/3}\}.       \tag{Ci5}
\]
The direct bound \(28e\) is in parity.md. For \(b\ge1/16\) this suffices since \(c\ge e\) and \(e\le2^{-400}\). For \(b/c\le2^{60}\) use the first line of (Pf16), with \(\sqrt c+(eb)^{1/4}\le2\sqrt b\), and \(b\le2^{20} b^{2/3}c^{1/3}\). Thus we may take \(b<1/16,\ s=\sqrt{c/b}\le2^{-30}\).

Fix a momentum \(p\) of the \(c\) group. Consider two transfers \(q,q'\) from \(B\), with
\[
                p+q\text{ in }Q_b,\qquad
                p+q-q'\text{ in }Q_c.                           \tag{Ci6}
\]
Write \(n=p/|p|\), \(m=q/|q|\), \(m'=q'/|q'|\), \(h=n+2m\). Replacing \(p,q,q'\) by \(n,2m,2m'\) perturbs each by at most \(c\). Consequently
\[
 b/3\le |h|^2-1\le2b,\qquad
       \big||h-2m'|^2-1\big|\le32c .
\]
Indeed the squared lengths change by at most \(16c,30c\), respectively, by the difference of squares, and \(|h|^2-1=4(1+n\cdot m)\ge0\). Thus \(h\cdot m'\ge1\), so \(|h-m'|^2\le2b\) and \(|h+n|^2=2(|h|^2-1)\le4b\). In particular both \(m,m'\) are within \(4\sqrt b\) of \(-n\).

Take \(n\) as the last coordinate direction. Write
\[
     m=m(x)=\frac{(2\sqrt b\,x,\, b|x|^2-1)}{1+b|x|^2},
           \qquad m'=m(y),\qquad x,y\in\mathbb R^2 .
\]
The inverse is \(x=m_\perp/(\sqrt b(1-n\cdot m))\), and analogously for \(y\). Thus \(|y|\le4\) and \(1/8\le |x|\le1\) by \(|h|^2-1=8b|x|^2/(1+b|x|^2)\). Direct expansion gives
\[
       |h-2m'|^2-1=
               \frac{8b F(x,y)}{(1+b|x|^2)(1+b|y|^2)} .         \tag{Ci7}
\]
This implies (Ci2). Also \(|y|\ge1/16\) since \(|y-2x|^2\le|x|^2+16s^2\) and \(|x|\ge1/8\).

## 3. Weighted counting and the operator norm

On the \(x\)-plane use half-open squares of side \(s\) and color them by the pair of coordinate indices modulo three, giving nine classes. Do the same on the \(y\)-plane. The total mass of the \(|B_q|\) in a square is at most \(16K\sqrt e\,c\), by (Pf13), since
\[
              |m(x)-m(z)|\le2\sqrt b\,|x-z|
\]
by the formula for stereographic coordinates, so a cap of chord radius \(4\sqrt c\) suffices. Keep only the indicated ranges of \(|x|,|y|\). In each nonempty square of positive mass pick one label, with probability proportional to its absolute coefficient. Use independent selections in the two planes even for the same square. Each color then gives an \(s\)-separated set. By §1 at most \(2^{64}s^{-8/3}\) selected pairs per pair of colors satisfy (Ci2). Multiply by the two maximal square masses and take expectations. This proves
\[
     \sum_{\text{(Ci6)}}|B_q|\,|B_{q'}|
        \le 81\cdot 2^{64}(16K\sqrt e\,c)^2 s^{-8/3}
        \le 2^{79} K^2 e\, b^{4/3} c^{2/3}.                    \tag{Ci8}
\]
In particular this counts pairs of coincident directions and allows arbitrary radial multiplicities. The reciprocal lattice has finitely many labels in the bounded shell.

On every fibre the column sum of absolute entries of
\((Q_b B Q_c)^*Q_b B Q_c\) at input \(p\) is bounded by (Ci8), by expanding the intermediate label. The same is true of the row sums by self-adjointness. Cauchy–Schwarz with the absolute entries as weights gives (Ci5). In this step any cancellation was discarded. It is important to count the pairs before taking maxima over \(p\).

## 4. From the norm bound to gaps

On the transfer support between these groups the even angular function \(U=U_{ij}\) of parity.md changes by at most \(32\sqrt b\) as in (Pf16). Therefore by the angular block argument there,
\[
    \|Q_b[B,U]Q_c\|
         \le 2^{55}K\sqrt b
                    \min\{e,\sqrt e\, b^{2/3}c^{1/3}\}.           \tag{Ci9}
\]
Use the vectors satisfying (Pf7) with \(0<l\le2^{19} e\). With \(z_b=\|Q_b f\|\), by (Pf17) and geometric sums,
\[
      b z_b\le 2^{23}e,\quad
      \sum z_b\le 2^{24},\quad
      \sum b^{1/3} z_b\le2^{26}e^{1/3}.
\]
These estimates include individual components in the transverse test. The same holds for \(f'\). Also
\[
   \sum_b\min\{e/\sqrt b, e^{5/6}b^{1/6}\}\le16 e^{7/8},
\]
by summing the two geometric series meeting at \(b=e^{1/4}\), since \(1/(1-2^{-1/6})+1/(1-2^{-1/2})<16\). For \(b\ge c\) use (Ci9) with \(b z_b\), then sum in \(c\) with either the zeroth or one-third moment and take the smaller result. Include the reversed order by taking adjoints, as \(B\) is real by its symmetric support selection. The slow part costs at most \(2^{13}e^2\) in operator norm by parity.md §5. We obtain
\[
       |\langle f,[W,U] f'\rangle|\le 2^{112} K e^{15/8}.          \tag{Ci10}
\]

If \(g_s>2^{140}K e^{15/8}\), in (Pf4) take \(l=g_s+|y|\) and use (Ci10) divided by \(l^2\) on \(|y|\le2^{18}e\). On the remainder use \(2e/y^2\). Since \(\int_0^\infty(g_s+y)^{-2}\,dy=1/g_s\), (Pf4) is bounded by \(2^{-28}+2^{-17}<2^{-12}\), contradicting (Pf1). Thus \(g_s\le2^{140}K e^{15/8}\), also valid when there is no scalar gap. In the transverse problem if \(g_T>2g_s\), (Pf6) with its replacement of the singular multiplier and \(l=g_T\) gives, after letting the residual tolerance tend to zero,
\[
          g_T/6\le 64e^2+3\cdot2^{112}K e^{15/8}.
\]
By (Pf5) and (1) this proves (Ci1) in both cases.

## 5. Checks and limitation

**Numerical.** The script check_circle_pairs.py tests the radial errors, stereographic equation, near tangencies in the two-circle calculation, integer grids of incidences, graph estimates, independent weighted representatives, the two-step operator bound and dyadic sums. The tested scales for the exact identity include ones larger than in the proof to avoid roundoff dominating the small residual.

**Heuristic / failed route.** Bounding the two absolute sums separately led to (Pf14). The estimate here improves the exponent, but the general circle count still costs a factor \(s^{-2/3}\) over the scale \(s^{-2}\) that would be suggested by typical rows. I have no bound of that latter strength here. The cap hypothesis is much stronger than an unweighted Fourier square sum.
