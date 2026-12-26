# Several prescribed gaps in a single medium

**Proved, computer assisted through the polygon estimate.** Fix any finite list \(0<k_1<\cdots<k_t\). For all sufficiently small \(\delta>0\), one admissible trigonometric polynomial gives distinct gaps containing all the \(k_j^2\), with relative widths
\[
          w_j\ \ge\ .030\,H^{-2(t-j)}\,\delta^{4/3},
        \qquad H=10^9 k_t/k_1 .                                    \tag{M1}
\]
One common square period has side \(O_{k_1,\ldots,k_t}(\delta^{-4/3})\) in the wavelengths of any of the gaps. We give the cell explicitly below. One can also prescribe its lattice shape. The contrast threshold in this supplement depends on the list and is **not quantified**. The main explicit single-gap bound in [NOTES.md](NOTES.md) is independent of this supplement.

The construction uses a finer angular spacing at lower energies. A polygon for a higher energy has vanishing weighted effect at a lower energy. In the other direction the effect can stay large at individual crossings. We make it small by the choice of spacings. For the terms of degree at least three in the bounded product, a separate difficulty occurs at frequency ratio exactly 2. A single shift can then take momenta close to zero into the target annulus in every direction. We use a congruence on the number of vertices and, at some degrees, retain four shifts in the moment proof.

## 1. Setup and two estimates (proved below)

Use the notation of [polygon.md](polygon.md) and [bounded_product.md](bounded_product.md), with \(N\equiv1\bmod 12,\ h=\pi/N,\ L=\log N\), letting \(N\) go to infinity. Here we permit any reciprocal lattice with a basis of lengths \(O(h^2)\) and fundamental area \(\gtrsim h^4\), provided we round each ideal vertex with error at most \(10^{-6}h^2\), using the same antipodal convention. Constants in the lattice comparisons can be arbitrarily large or small but fixed as \(N\) grows. The physical periods are dual with the \(2\pi\) convention. The proof of (B2) is unchanged. Indeed §§2–5 of [polygon.md](polygon.md) use the lattice through the rounding error, the inclusion of the vertices in the lattice, and the partition into translates, which can use a half-open parallelogram.

For a fixed radius \(\rho>0\), let
\[
 J_{\rho,D}(p)=1+\frac{\big||p|^2-\rho^2\big|}{Dh^2},
 \qquad J_\rho=J_{\rho,1}.
\]
The parameter \(D\) may vary in a fixed compact subinterval of \((0,\infty)\). All estimates can depend on that interval and \(\rho\) and are uniform over reciprocal fibers. Use \(P\) of (B6) and \(Q\) of §4 of the bounded product proof with \(T_0=64\). Use \(\mathcal T_F\) for convolution by Fourier coefficients.

* **Product estimate.** For any finite set of radii there is one phase choice for which \(\|Q\|_\infty\le .38\sqrt N\) and simultaneously
\[
         \|J_{\rho,D}^{-1/2}\mathcal T_{Q-P}J_{\rho,D}^{-1/2}\|
                     =o(1).                                       \tag{M2}
\]
* **Linear terms at another radius.** Let \(\Pi_\rho\) project onto \(\rho/2\le |p|\le 2\rho\). For every phase choice,
\[
  \|\Pi_\rho J_{\rho,D}^{-1/2}\mathcal T_P J_{\rho,D}^{-1/2}\Pi_\rho\|
        \le \begin{cases}
          o(1) & \rho<1,\\
          6\sqrt D+o(1) & \rho>1,\ D\ge\rho^2 .
                     \end{cases}                                 \tag{M3}
\]
Consequently the same bounds hold for \(Q\) on the full fiber with the phases of (M2). Replacing \(P\) by \(Q\) on the annulus costs \(o(1)\), and on terms outside it one weight costs \(O(h)\) while \(\|\mathcal T_Q\|=O(\sqrt N)\).

## 2. Superposition and common periods (proved)

For \(1\le i\le t\) take
\[
  N_i=\min\{N\equiv1\bmod12:N\ge H^{t-i}(4/\delta)^{2/3}\},
 \quad h_i=\pi/N_i,\qquad
                    \gamma=10^{-6}\min_i k_i h_i^2.
\]
Use the common physical reciprocal lattice \(\Gamma=\gamma\mathbb Z^2\), rounding in \(\Gamma/k_i\) for polygon \(i\). Thus the hypotheses of §1 hold for every \(i\), since the ratios \(h_j/h_i\) tend to positive finite numbers for this list. Choose \(Q_i\) to satisfy (M2) at all \(\rho=k_j/k_i\), including 1. Put
\[
                 -\delta V(X)=\sum_i h_i^2 Q_i(k_i X).
\]
This has modulus at most
\[
         .38\pi^2\sum_i N_i^{-3/2}
           \le\frac{.38\pi^2}{4(1-H^{-3/2})}\delta <\delta .
\]

Dilate to \(x=k_j X\) at target \(j\), so the desired normalized energy is 1. The ordinary operator there is \(-\Delta_x-\delta V(x/k_j)\). Use the weighted estimate (B2) with \(h_j\) for the diagonal and the \(j\)-th term. Its lower norm is still at least \(10^{-5}-o(1)\) by (M2). The \(i\)-th contribution to this weighted operator, \(i\ne j\), has prefactor \(h_i^2/h_j^2\). Reindexing the momenta by \(p_i=(k_j/k_i)p_j\) gives exactly the weight \(J_{\rho,D}\) in coordinates of \(i\), with
\[
               \rho=k_j/k_i,\qquad D=\rho^2 h_j^2/h_i^2 .
\]
For \(i>j\) the resulting norm is \(o(1)\) by (M3) and the consequence following it, since the prefactor remains bounded for the fixed list. For \(i<j\) we have \(\rho>1,\ D\ge\rho^2\), and the norm after including the prefactor is at most \(6\rho h_i/h_j+o(1)\). Here \(h_i/h_j\le 2H^{i-j}\) for sufficiently small \(\delta\). The sum costs at most
\[
                   12(k_t/k_1)/(H-1)+o(1)<10^{-6}.
\]
This proves a uniform positive lower norm on the entire \(-.003\le E\le.017\) interval of (B2). The conversion of §5.2 of [polygon.md](polygon.md), applied to the whole \(V\) in these coordinates, gives \(w_j\ge .01999 h_j^2\). Since \(N_j\le1.01 H^{t-j}(4/\delta)^{2/3}\), this proves (M1). By the plane-wave test in §1.1 of [NOTES.md](NOTES.md), the gap about each \(k_j^2\) has midpoint between \(k_j^2/(1+\delta)\) and \(k_j^2/(1-\delta)\). These intervals are disjoint for sufficiently small \(\delta\). The square has side \(\sqrt{\lambda_{{\rm mid},j}}/\gamma\) in the wavelengths of gap \(j\).

**Prescribed shape.** For a given physical lattice \(\Lambda\) with reciprocal basis \(u_1,u_2\), use the period lattice \(s\Lambda\), where \(s=100(|u_1|+|u_2|)/\gamma\). Its period vectors in wavelengths are multiplied from those of \(\Lambda\) by \(s\sqrt{\lambda_{{\rm mid},j}}/(2\pi)\). To get \(\Gamma\) for the proof, round the two vectors \(.8\gamma e_1,.8\gamma e_2\) in the Cartesian axes to the reciprocal lattice of \(s\Lambda\). Rounding in basis coordinates costs at most \(.005\gamma\) in length. The resulting basis generates a sublattice \(\Gamma\) with area at least \(.6\gamma^2\) and sum of basis lengths at most \(2\gamma\). This gives the required vertex accuracy and comparability in §1. All frequencies lie in the desired reciprocal lattice. We make no assertion of primitivity.

## 3. Proof of (M3)

Write \(M=N^{.01},\ J=J_{\rho,D}\). At \(\rho/2\le |p|\le 2\rho\), the absolute sum of coefficients of \(P\) leading to \(p'=p-q_{j,l}\) with \(J(p')\le T\) is \(O(L\sqrt T)\), \(T\ge1\), including the constant shift if applicable. In fact let
\[
      \beta=lh/2,\quad r_l=2r\cos\beta,\quad r^2=1+.259h^2,\quad
      \alpha=(j+l/2)h-\arg p ,
\]
where \(1\le l<N\) is odd and \(0\le j<2N\) (including the negatives). For fixed lag the cosine of \(\alpha\) belongs to an interval of length \(O(Th^2/r_l)\) by squaring the distance with the ideal shift and using the rounding bound. The cosine argument of (P6) gives \(O(1+\sqrt{T/r_l})\) choices. Sum with \(|g_l|\le .3/l\), using \(r_l\gtrsim1\) for \(l\le N/2\) and \(r_l\gtrsim(N-l)/N\) otherwise. Integrating as in (P7) and using (P8) gives a cost \(O(L M^{-1/4})=o(1)\) to discard \(J>M\) at either end. Indeed in the absolute sums weighted by \(1/J(p')\) the forward bound with \(J(p')>M\) is \(O(L/\sqrt M)\) and the reverse bound is \(O(L)\).

For the remaining hits \(J(p),J(p')\le M\), the constant costs \(O(1/N)\) and
\[
             \cos\alpha=\cos\beta/\rho+O(h^{1.99}/\cos\beta).    \tag{M4}
\]
We work with \(\rho\ne1\) throughout. The lags with \(\cos\beta\le h^{.04}\) or \(|\rho-\cos\beta|\le h^{.04}\) have absolute sum \(o(1)\). Each set has cardinality \(O(N h^{.04})\), and \(l\gtrsim N\) there, with constants allowed to depend on \(\rho\). The first set costs \(O(h^{.04}+\sqrt M h^{.02})\) by summing the fixed-lag estimate with \(r_l\gtrsim(N-l)/N\). The second costs \(O(h^{.04}\sqrt M)\).

For the other hits we have \(\cos\beta<\rho\) and \(\alpha\) is within \(O(h^{1.93})\) modulo \(2\pi\) of a graph
\[
 F(\beta)=\pm\arccos(\cos\beta/\rho),\qquad
       h^{.04}\lesssim |F''|=\frac{|\rho^2-1|\cos\beta}
                       {(\rho^2-\cos^2\beta)^{3/2}}\lesssim h^{-.06}.
\]
In fact (M4) now has error \(O(h^{1.95})\), and the arccosine derivative costs \(O(h^{-.02})\). Consider a dyadic range \(d\le l<2d,\ d\ge N^{.1}\), starting at \(N^{.1}\). Use \(O(1+d h^{.3})\) pieces of length at most \(h^{.7}\) in \(\beta\), staying in the retained domain, which has a bounded number of intervals. After lifting the angles, every triangle of hits on one piece near one graph has area
\(O(h^{2.1-.06}+h^{.7+1.93})=o(h^2)\)
by subtraction of the tangent. The grid has steps at least \(h/2\) in the sense that both coordinates are translates of multiples of \(h/2\). Hence these hits are collinear. Over each \(\beta\) a lift near one graph is unique. The midpoint argument of §3 in [triples.md](triples.md) bounds the number on each piece by
\[
               O(1+h^{-1}h^{(1.93-.04)/2})=O(h^{-.055}).
\]
Indeed after subtracting a line, a function with second derivative bounded below by \(c h^{.04}\) can have modulus \(O(h^{1.93})\) only on at most two intervals of the indicated length, by strict convexity and comparison at their midpoints. Negate for the other curvature sign. The cost per dyadic range is \(O((1/d+h^{.3})h^{-.055})\), summing to \(o(1)\).

For \(l<N^{.1}\) there are no hits when \(\rho<1\). For \(\rho>1\) all midpoints giving hits lie within \(O(h^{1.8})\) of one of the two directions \(\arg p\pm\arccos(1/\rho)\). By odd parity their angles use the same grid of step \(h\), hence for each direction at most one midpoint angle can occur across all these lags. With this angle fixed, put \(s=l^2,\ c=|p|\cos\alpha\) and form the ideal energy
\[
 b(s)=\frac{|p|^2-\rho^2+4r\cos\beta(r\cos\beta-c)}{h^2},
 \qquad
 b'(s)=-\frac{r\sin\beta}{2\beta}(2r\cos\beta-c).
\]
This tends in derivative uniformly to \(-1/2\), since \(c=1+O(h^{1.8})\). Choose a hitting lag \(l_0\) minimizing \(|b(l^2)|\) at this angle if any. For another hit the triangle inequality gives \(|b(l^2)|\ge .24|l^2-l_0^2|\). Rounding changes \(b\) by less than \(10^{-5}(1+\rho)\) at hits, since the rounded output has length \(\rho+o(1)\) and the shift error is at most \(2\cdot10^{-6}h^2\). This error is smaller than \(D\), so
\[
         J(p')^{-1}\le\min(1,5D/|l-l_0|^2)
\]
with value 1 in the majorant at \(l_0\). Summing over all integers by integral comparison gives at most \(1+4\sqrt{5D}\le10\sqrt D\). For two angles with coefficients at most .3 this costs at most \(6\sqrt D\). The weighted row bound just obtained and symmetry give (M3) by (P8).


## 4. Shift counts for the product (proved)

Here \(J=J_\rho,\ M=N^{.01}\). For \(1\le d\le4\), take independently fixed odd lags \(l_b\le 2L^3\) and set
\[
 S_d(z)=\sum_{j_1,\ldots,j_d} J\Big(z+\sum_{b=1}^d q_{j_b,l_b}\Big)^{-1}
                        \qquad (0\le j_b<2N).
\]
We prove the following bounds uniformly in \(z\in\mathbb R^2\) and the indicated lags.
\[
 \begin{aligned}
 S_1(z)&\lesssim\min(N,1+|z|^{-1/2}),&
 S_2(z)&\lesssim N,\\
 S_3(z)&\lesssim N^2,& S_4(z)&\lesssim N^3/M,\\
 S_3(z)&\lesssim N^2/M && (|z|\ge h^{.01}).                   \tag{M5}
 \end{aligned}
\]
In addition, on \(|z|\le .01h\), we have \(S_1(z)=O(1)\) if \(\rho\ne2\), and \(S_2(z)=O(L)\) if \(\rho=2\).

### 4.1 One and two shifts

A shift in these sums has ideal length \(2+O(h^2 L^6)\), and its angle before rounding runs over a grid of spacing \(h\). For bounded \(z\), the one-shift count with \(J\le T\) is \(O(\min(N,1+\sqrt{T/|z|}))\) for \(T\ge1\), with the trivial count at zero, by the cosine argument as in §3. If \(|z|\ge\rho+4\), the count vanishes unless \(Th^2\gtrsim 1\), when \(2N\lesssim\sqrt T\) suffices. Thus for \(U\ge1\) the part of \(S_1\) with \(J\ge U^2\) is
\[
          O\big(\min(N/U^2,(1+|z|^{-1/2})/U)\big)
\]
by summation over dyadic intervals in \(J\). To sum this over one more shift, the points \(z+q_{j,l}\) are at pairwise distance at least \(c h\) for some absolute \(c>0\) and the count in a disk of radius \(v\) is \(O(1+Nv)\) by the chord formula. Thus except for the point nearest zero the sum of the inverse square roots of their lengths is \(O(N)\), by a dyadic sum for lengths between \(ch/2\) and 1. The nearest point contributes \(O(N/U^2)\) to the tail of \(S_2\). This proves the bound \(O(N/U)\) for that tail, hence the first row of (M5) and the \(O(N^2)\) estimate for \(S_3\).

For \(|z|\le.01h\), the special one-shift bound if \(\rho\ne2\) follows from the fixed length separation. If \(\rho=2\), replace both shifts by vectors of length 2 at their ideal angles and omit \(z\) for a moment. Let \(\alpha\in[0,\pi]\) be their angular distance. Their squared sum length minus 4 is \(4+8\cos\alpha\), of modulus at least \(2|\alpha-2\pi/3|\) by the cosine difference formula. The angles differ by a multiple of \(h\) since the lags are odd, and \(3\nmid N\). Hence \(|\alpha-2\pi/3|\ge h/3\). Restoring both shifts and \(z\) costs at most \(.1h\) in squared length for large \(N\). For each first angle, sum \(O(h^2/|\alpha-2\pi/3|)\) over second angles to get \(O(h L)\). This proves the special \(S_2\) bound.

### 4.2 Three and four shifts

Take \(|z|\ge h^{.01}\) for \(S_3\). The part with \(J\ge M^2\) costs \(O(N^2/M)\) by the \(S_2\) tail. For the rest, fix the first index \(i\), writing \(u=z+q_{i,l_1},\ a=|u|\). For a hit \(J<M^2\), both \(a\) and \(|z|\) are bounded in terms of \(\rho\). Exclude
\[
                a<h^{.04}\quad\text{or}\quad |a^2-\rho^2|<h^{.04}.
\]
The disk count and the cosine count give at most \(O(N/M)\) excluded \(i\)'s. For the second set use \(1+N\sqrt{h^{.04}/|z|}=O(Nh^{.015})\). They cost \(O(N^2/M)\) by \(S_2\).

For each other \(i\) use the half-sum and half-difference angles \(\theta,\phi\) of the remaining two ideal directions as in (T3) of [triples.md](triples.md). Both use a grid of step \(h/2\). Each grid pair determines the two directions. Set \(X=\cos\phi,\ \omega=\arg u\). Replacing the last two vectors by ones of length 2 costs \(O(h^2 L^6)=o(h^{1.98})\) in squared length at a hit. Thus
\[
       |a^2+16X^2+8aX\cos(\theta-\omega)-\rho^2|=O(h^{1.98}),
                       \qquad |X|\gtrsim h^{.04}.                 \tag{M6}
\]
The last inequality uses the exclusion on \(a^2\). For fixed \(\phi\) the number of \(\theta\)'s is \(O(1+h^{-1}\sqrt{h^{1.98}/(a|X|)})=O(h^{-.05})\).

Here are the curvature details for general radii. Put \(d_0=a^2-\rho^2,\ Y=X^2\), and
\[
 \begin{aligned}
  F&=(\rho^2-a^2-16X^2)/(8aX),\\
  P_*&=(8aX)^2(1-F^2)=-256Y^2+32(a^2+\rho^2)Y-d_0^2,\\
  Q_*&=1024(\rho^2-4)Y^3+64d_0(\rho^2+12)Y^2\\
       &\hspace{20mm}{}-16d_0(3a^2+5\rho^2)Y+d_0^3 .
 \end{aligned}
\]
As in (T5), the graphs \(G(\phi)=\omega\pm\arccos F\) satisfy
\[
                   |G''|=|Q_*|/(X^2 P_*^{3/2})
\]
where \(P_*>0\). This follows by differentiation, with the same expression for the numerator in terms of \(F,F',F''\) as in §2 of the three-shift proof.

The set \(|P_*|\le h^{.4}\) has length \(O(h^{.1})\) in \(\phi\) on a bounded number of intervals. The set \(|Q_*|\le h^{.4}\) has length \(O(h^{.06})\) with the same convention. Indeed a degree \(n\) polynomial in \(Y\) with leading coefficient of magnitude \(b\) has sublevel set at threshold \(v\) covered by \(n\) intervals of length \(O_n((v/b)^{1/n})\), by leading-coefficient interpolation as in (T3a). The preimage under \(\cos^2\phi\) costs a square root in length there. For \(Q_*\) use degree three if \(\rho\ne2\), with fixed nonzero leading coefficient. For \(\rho=2\) use degree two and \(b=1024|d_0|\gtrsim h^{.04}\). The small-\(P_*\) part therefore costs \(O(Nh^{.1}h^{-.05})\) pairs.

On the rest at a hit, \(P_*>h^{.4}\) and \(\theta\) has a lift within \(O(h^{1.78})\) of one graph. Indeed, on the cosine segment from \(F\) to \(\cos(\theta-\omega)\), the quantity defining \(P_*\) changes by only \(O(h^{1.98})\) by (M6). The arccosine derivative costs \(O(|8aX|/\sqrt{P_*})\), canceling the denominator in the cosine error. There are at most two choices per \(\phi\), so small \(Q_*\) now costs \(O(Nh^{.06})\).

For the remaining hits subdivide where \(P_*>h^{.4},\ |Q_*|>h^{.4}\) and \(|X|\gtrsim h^{.04}\) by dyadic levels \(K\le|G''|\le2K\), with
\[
                   h^{.4}\lesssim K\lesssim h^{-.68}.
\]
Each level has a bounded number of intervals and singletons by squaring the polynomial comparison for the curvature (an identical equality creates no cuts). Divide each interval into pieces of length at most \(b=.01 h^{2/3}K^{-1/3}\). On one piece for one graph, a triangle of lifted hits has area at most
\[
              2b(2K b^2+O(h^{1.78}))<(h/2)^2/2
\]
for sufficiently small \(h\), since \(b=O(h^{(2-.4)/3})\). Thus the collinearity and midpoint test from §3 gives the count per level
\[
      O\big((1+h^{-2/3}K^{1/3})(1+h^{-.11}K^{-1/2})\big)
                   =O(h^{-.90}).
\]
For example the mixed term is \(O(h^{-2/3-.11-.4/6})\). Including \(O(L)\) levels this is \(O(N/M)\), as are all the previous pair counts for each retained \(i\). This proves the improved \(S_3\) estimate in (M5).

Finally \(S_4\) is the sum of \(S_3\) over first shifts. At most \(O(Nh^{.01})=O(N/M)\) of those shifts end at length \(<h^{.01}\) by the disk count. Use the crude \(S_3\) estimate there and the improved estimate elsewhere. This proves all of (M5).


## 5. Proof of (M2)

Take the bounded product argument through (B12). Its physical probability estimates (B7) and (B8) apply for all sufficiently large \(N\) here. The physical parallelogram fits in a square of side \(O(h^{-2})\) by the lattice assumptions, so a mesh of spacing at most \(N^{-3}\) with at most \(N^{12}\) points suffices. Use the same block length \(B=\lceil L^2\rceil\) and \(S_B=.0901N\). In the weighted matrix argument take \(W(p)=\mathbf1_{\{|p|\le N\}}J_\rho(p)^{-1/2}\) on the untranslated lattice. The rank bound \(N^{10}\) in (B11) still applies by covering a disk of radius \(4N\) with the cells, each of area \(\gtrsim h^4\) and diameter \(O(h^2)\).

For clarity, write \(\mathcal C(U)\) for the block column with norm \(\mathcal N(U)\) in (B11). For \(d=|U|\le4\) and projection \(R\) onto a set of intermediate momenta, (B13)'s Cauchy–Schwarz proof gives
\[
           \|\mathcal C(U)R\|^2
              \le D_B^d\sup_{z\in R,\ l_1,\ldots,l_d} S_d(z)
                  \qquad(d\ge1)
\]
where \(D_B=.08B(\log B)^2\) and \(z\in R\) means in that set. Indeed restrict \(v\) in that argument to the set and sum over each lag only after the angular count. For \(U=\varnothing\) the column is \(W\).

For the two possible forms of the split \(U,V\) at degree 3, factor the matrix as \(\mathcal C(U)\mathcal C(V)^*\), inserting complementary projections between the columns. All bounds in the following list may be multiplied by \(C L^c\) for fixed constants \(C,c\) independent of degree.

* If one part is empty, separate \(|z|<h^{.01}\) in the intermediate space. There the empty column costs \(O(h)\) by its weight, while the other costs \(O(N)\) apart from powers of \(L\). Elsewhere use the improved \(S_3\) bound. Together the norm is \(O(N/\sqrt M)\) up to those powers.
* If the parts have sizes 1 and 2, separate \(|z|\le.01h\). There use \(S_1\lesssim N,\ S_2\lesssim L\) at \(\rho=2\), or \(S_1\lesssim1,\ S_2\lesssim N\) otherwise. Elsewhere \(S_1\lesssim\sqrt N\) and \(S_2\lesssim N\). This gives \(O(N^{3/4})\) up to powers of \(L\).

For \(m\ge5\), if a side has at least four classes, retain four on that side and remove **all** the others by (B12) applied once on each side as necessary. The retained cost is \(O(N^{3/2}/\sqrt M)\) by \(S_4\), up to the same kind of factor. In the remaining case the parts have sizes 2 and 3. Retain two on each side, costing \(O(N)\) by \(S_2\), and remove the last class. Thus with \(k=3\) for degree three, \(k=4\) otherwise, we have
\[
      \|A_{U,V}\|\le C L^c N^{(k-1)/2} M^{-1/2}
                    (2S_B/(m-k))^{(m-k)/2},
\]
using the same convexity as in (B14) and the empty-product convention. After multiplication by \(S_B^{-(m-1)/2}\) only \(M^{-1/2}\), powers of \(L\), constants and the degree factor \((2/(m-k))^{(m-k)/2}\) remain. Now use §4.2 of the bounded product proof with \(m^2\) in place of \(m^{3/2}\) in the bound by a constant times \(1.25^m\). The degree-independent constant can change. By (B5), (B10) and the summation following (B15), the conditional expectation of the norm on (B8) is bounded by
\[
                  C' L^{c'}\exp(-.005L+960\sqrt L)=o(1).
\]
This uses the bound \(64^{m-1}\) for the remaining degree coefficient and the moment choices there.

The simultaneous choice follows as in §5 of that proof. Use Markov at the square root of this last bound, a union bound over the fixed finite set of radii, and (B7) and (B8), which give the claimed amplitude by the averaging estimate. Removing the cutoff costs \(O(L/N)\) since \(\|Q-P\|_\infty=O(NL)\). On shifting lattice points by \(O(h^2)\) the two weights \(J_\rho\) are comparable, by the same difference bound as in that section with constants depending on \(\rho\) and the lattice comparisons. Also \(J_{\rho,D}\) is uniformly comparable to \(J_\rho\). Diagonal weight ratios now prove (M2) on all fibers.

## 6. Two material values (proved)

For the square period we can require the geometry in [disks.md](disks.md), with \(.030\) in (M1) replaced by \(.00187\), again for all sufficiently small \(\delta\) depending on the list. Take \(V_0\) given by §2 at contrast \(\delta_0=\delta/8\) with mean \(b\). In the normalized weighted estimate for any target \(j\) the cost of subtracting the mean is
\[
                   \delta_0 |b|/h_j^2=o(1).
\]
Indeed each \(P_i\) has mean \(.3/N_i\) and each \(Q_i-P_i\) has mean \(o(1)\) by testing (M2) on one vertex at radius 1. The ratios \(h_i/h_j\) stay bounded for the fixed list. In particular \(|b|=o(1)\).

Use \(y=k_t X\), so the square has side \(P=2\pi k_t/\gamma\) in \(y\) coordinates. Apply (D2) with density \(1+(V_0(y/k_t)-b)/8\), with \(m=\lceil500P\rceil,\ a=P/m\). In original \(X\) coordinates take \(V\) equal to 1 on the resulting disks of radius \(a/(k_t\sqrt{2\pi})\) and \(-1\) off them. Thus the mean is zero, boundary separations are at least \(.007a/k_t\) and \(V-(V_0-b)/8\) has zero Fourier coefficients on \(|q|\le2.1 k_t\). At every \(j\) the normalized cutoff for these vanishing coefficients is at least \(2.1\), so the remaining cost in the weighted estimate is bounded by \(14\delta/h_j=o(1)\) as in §2 of the disk proof. The gap conversion now applies with \(\delta\) and the width factor is \(.030/16>.00187\). The cell in wavelengths is as in §2 here with \(\gamma\) computed at \(\delta_0\). The radius and separation in wavelengths use the factor \(\sqrt{\lambda_{{\rm mid},j}}/(2\pi)\) on original lengths.

**Numerical.** [multiple.py](scripts/multiple.py) checks the two graph curvatures, the polynomial coefficients, sublevel and determinant estimates, one- through four-shift counts, the special radius 2, weighted rows and tails, small-lag slope and summation, split exponents, reciprocal basis, width constants and the disk scaling. See [output](output/multiple.txt). These tests support the inequalities. No finite experiment verifies a gap claim for the full range.
