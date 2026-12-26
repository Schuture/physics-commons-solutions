# Three shifts near a circle

**Proved.** We give a uniform power saving in the counting lemma needed to control the terms of degree at least three in [bounded_product.md](bounded_product.md). The proof keeps the actual polygon radii in a first count near the exceptional directions. To use curvature away from those directions we subdivide according to two polynomial values. The lengths of the intervals at each subdivision compensate for the ranges of curvature.

Use the notation of [polygon.md](polygon.md), with \(L=\log N\ge225\) and
\[
            M=N^{1/3},\qquad N=M^3,\qquad M\ge e^{75}.
\]
For fixed odd \(1\le l\le 2L^3\), write \(q_{j,l}=v_j+v_{j+l}\), \(0\le j<2N\), and
\[
  J(z)=1+\frac{\big||z|^2-1\big|}{h^2},\qquad h=\pi/N .
\]
With \(l_1,l_2,l_3\) independently fixed in this range, for every \(z\in\mathbb R^2\),
\[
\begin{split}
 \sum_j J(z+q_{j,l})^{-1}&\le 1000,\\
 \sum_{i,j,k} J(z+q_{i,l_1}+q_{j,l_2}+q_{k,l_3})^{-1}
                &\le 10^{12} L^4 N^2/M.
 \end{split}                                      \tag{T1}
\]
Repetitions are allowed. In all absorptions of numerical constants into powers of \(M\) we have, for instance, \(10^{24}<M\) and \(1000 L^6<M\), by taking logs at \(L=225\) and then using monotonicity.

## 1. First reductions (proved)

At fixed \(l\), the ideal radii are \(r_l=2r\cos(lh/2)\) and the directions have spacing \(h\). For \(T\ge1\) the count with \(J\le T\) is at most \(100\sqrt T\). Indeed for \(Th^2\ge .01\) this follows by the full count \(2N\). Otherwise \(|z|\ge1/2\) if there are any hits and (P6) applies with \(r_l>1.9\). Thus dyadic summation on \(2^kT\le J<2^{k+1}T\) gives
\[
        \sum_{j:J(z+q_{j,l})\ge T} J(z+q_{j,l})^{-1}
                        \le1000/\sqrt T .                       \tag{T2}
\]
This proves the first line and bounds the contribution in the second line from \(J\ge M^2\) by \(4000 N^2/M\).

Fix \(i\) and write \(u=z+q_{i,l_1},\ a=|u|\). Exclude for now
\[
             a<M^{-1} \quad\text{or}\quad |1-a^2|< M^{-2}.
\]
There are at most \(200N/M\) such indices. For the second condition use the one-shift count with \(T=1+M^{-2}/h^2\). For the first, more generally, for \(M^{-1}\le t\le1\) the count with \(a\le t\) is at most \(10Nt\). In fact the corresponding ideal vectors of radius \(>1\) lie in a disk of radius \(2t\) about \(-z\). By the chord formula their angular distance from any one of them is \(\le 2\pi t\) (use the whole circle if needed). This proves the count. It implies also
\[
                  \sum_{i:a\ge M^{-1}} a^{-1/2}\le 60 N,
\]
by splitting at 1 and using \(2^{-j-1}<a\le2^{-j}\) for the smaller values. For the excluded \(i\), summing over \(k\) by (T2), then over \(j\), costs at most \(4\cdot10^5 N^2/M\). In particular this takes care of the case \(a=1\) where the last two shifts can cancel identically on a line of angular pairs.

For each remaining \(i\) consider pairs \(j,k\) with \(J<M^2\), called hits. When there is a hit, \(a\le6\). Group these hits by \(T\le J<2T\) with \(T\) running over powers of two from 1 to \(M^2\). Set
\[
                 S=1000(T+L^6)\le 2000 M^2 .
\]
Replace the last two shifts by vectors of radius 2 with their ideal angles. Each displacement is at most \(100 L^6/N^2\), by the cosine formula, \(|r-1|\le h^2\) and the rounding bound. The angles of these two vectors are \((j+l_2/2)h,(k+l_3/2)h\). Write their half-sum and half-difference as \(\theta,\phi\), respectively, taken modulo \(2\pi\). They lie on the grid of step \(h/2\) since both lags are odd. They recover the two angles by addition and subtraction, so a grid pair occurs at most once. Put \(\omega=\arg u,\ X=\cos\phi\). A hit in this group satisfies
\[
   |a^2+16 X^2+8aX\cos(\theta-\omega)-1|\le S/N^2.               \tag{T3}
\]
Indeed the squared-radius tolerance before changing the vectors is at most \(2\pi^2 T/N^2\), and the length of the vector at a hit is at most 2. Since \(|1-a^2|\ge M^{-2}\), (T3) gives \(|X|\ge .01 M^{-2}\), using \(16 X^2+8a|X|\le64|X|\). Define
\[
                 F(X)=\frac{1-a^2}{8aX}-\frac{2X}{a},\qquad
                 P(X)=(8a)^2 X^2(1-F^2).
\]

## 2. Exceptional directions (proved)

For the angle as a function of \(\phi\) use the curvature numerator
\[
 Q(X)=(8a)^3 X^5\big[(1-F^2)((1-X^2)F''-XF')
                                   +(1-X^2)F(F')^2\big].
\]
By multiplication these are polynomials, with
\[
 \begin{split}
 P(X)&=-256 X^4+32(a^2+1)X^2-(1-a^2)^2,\\
 Q(X)&=-3072 X^6+832(a^2-1)X^4+(-48a^4-32a^2+80)X^2+(a^2-1)^3 .
 \end{split}
\]
Measure lengths in \(\phi\) on a full circle. For \(p,q>0\) we will use
\[
 \begin{array}{lll}
 |P|\le p &\text{total length }\le 100\sqrt p,
                      &\text{at most 8 intervals for a cover},\\
 |Q|\le q &\text{total length }\le 30 q^{1/6},
                      &\text{at most 12 intervals for a cover}.
 \end{array}                                                     \tag{T3a}
\]
We include the length of the entire cover in each bound, working on the four quarter circles. In the variable \(Y=X^2=\cos^2\phi\),
\[
  P=-256\big(Y-(a+1)^2/16\big)\big(Y-(a-1)^2/16\big),
\]
and \(Q\) is a cubic in \(Y\) with leading coefficient \(-3072\). The preimage of an interval of length \(u\) in \(Y\) has length \(\le(\pi/2)\sqrt u\) on each quarter circle. For angular distance \(v\) within a quarter the difference of the \(Y\) values has magnitude at least \(\sin^2 v\) by the product formula.

For the first bound take \(p<.01\), the other case being immediate. If \(a\ge.25\) the two roots in \(Y\) are separated by at least \(1/16\), so \(Y\) must be within \(p/8\) of one of them. Use the preimage bound. For \(a<.25\) use distance \(\sqrt p/16\) to one of the roots, and \(|dY/d\phi|>1/4\) in those neighborhoods since \(.028<Y<.105\). These prove the first bound. For the second, four \(Y\)'s with \(|Q|\le q\) and mutual distances \(\ge q^{1/3}\) would imply by interpolation that the leading coefficient has modulus at most \(4q/(q^{1/3})^3=4\). Greedily select separated points to cover by at most three intervals of radius \(q^{1/3}\) and use the preimage bound.

For a fixed \(\phi\) at which a hit from the group \(T\) is possible, the number of hits from this group over \(\theta\) is bounded by
\[
                            150\sqrt{T/(a|X|)}.                    \tag{T4}
\]
For this estimate, before rounding, use the true ideal radii of the last two shifts. Their sum is \(e^{\mathrm i\theta}(r_{l_2}e^{\mathrm i\phi}+r_{l_3}e^{-\mathrm i\phi})\) in complex notation. This rotates with radius at least \((r_{l_2}+r_{l_3})|X|\ge2|X|\). Rounding affects its length as a vector difference by at most \(4\gamma\), so for \(J\le T,\ T\ge1\), the squared-radius error about 1 for the ideal sum with \(u\) is at most \(2Th^2\), using \(a\le6\). Hence the cosine of a translate of \(\theta\) belongs to an interval of length at most \(Th^2/(a|X|)\). The cosine interval argument of (P6) with grid spacing \(h/2\) gives at most \(100\sqrt{T/(a|X|)}\) possibilities (including the additive endpoint counts since \(a|X|\le6\)). Use this with \(2T\) to obtain (T4). Using radius 2 here instead would cost a power of \(L\) in the bound.

Set \(p_0=10^4 S^2/N^2\). The region \(|P|\le p_0\) has at most \(10^4 S\) grid angles \(\phi\) by (T3a) with spacing \(\pi/(2N)\). At any such angle with hits we know \(|X|\ge .01 M^{-2}\), so (T4) is at most \(1500 M\sqrt{T/a}\). Weight by \(1/T\) and sum the groups using
\[
       \sum_T S/\sqrt T\le1000\big(4M+4L^6\big)\le10^4 M .
\]
Using \(60N\) for the sum of \(a^{-1/2}\) over \(i\), this part costs at most \(10^{13} N M^2=10^{13} N^{5/3}\).

## 3. The rest of the angular grid (proved)

Fix \(i,T\) as above. By (T3), the displacement in cosine from \(\cos(\theta-\omega)\) to \(F\) is at most \(S/(N^2|8aX|)\). The change of the expression \((8aX)^2(1-F^2)\) along this displacement is at most \(100 S/N^2<p_0/2\), since \(|8aX|\le48\). Thus remaining hits have \(P>p_0\). There are two graphs
\[
      H(\phi)=\omega\pm\arccos(F(\cos\phi)).
\]
Where \(P\ge p\ge p_0\), a hit has a lift of \(\theta\) within
\[
             \rho=\frac{2S}{N^2\sqrt p}\le .02/N
\]
of one graph, since the arccosine derivative along the cosine displacement has modulus at most \(\sqrt2 |8aX|/\sqrt P\). The lift remains on the same grid. Thus there are at most two \(\theta\)'s per \(\phi\). Put
\[
            q_0=S^3/N^2 .
\]
The part with \(|Q|\le q_0\) has at most
\(100\sqrt S\,N^{2/3}\)
hits by (T3a), since \(N q_0^{1/6}=\sqrt S N^{2/3}\).

For the remaining pairs, differentiating each graph gives
\[
        |H''(\phi)|=\frac{|Q(X)|}{|X|^2 P(X)^{3/2}}.             \tag{T5}
\]
Subdivide by powers of two in the ranges of the three quantities, starting at the lower thresholds
\[
  p_0\le P\le48^2,\qquad q_0\le|Q|\le10^6,\qquad
                .01 M^{-2}\le|X|\le1 .
\]
The bound on \(Q\) uses \(a\le6\). Cut also at the quarter circles and wherever \(Y=.99\). At most \(400 L\) intervals or singletons suffice. Indeed there are fewer than \(4 L\) levels per quantity by the displayed thresholds and \(L\ge225\). Each level cuts the circle in at most \(8,24,4\) points respectively, counting polynomial roots and then using the cosine. Include the cut points separately if needed. We use a piece of this subdivision on which
\[
     p\le P\le 2p,\quad q\le|Q|\le 2q,\quad v\le|X|\le2v,
         \qquad K=\frac{q}{v^2 p^{3/2}} .
\]
Then \(|H''|\) lies between \(K/12\) and \(2K\), with constant sign for \(H''\). Its interval length \(b_0\) and the parameters satisfy
\[
             b_0\le\min(150\sqrt p,40q^{1/6},40q^{1/4}/\sqrt v),\qquad q\le10^7v^3 .
                                                                  \tag{T6}
\]
The first two length bounds follow from (T3a). Since \(P>0\), \(|1-a^2|\le16X^2+8a|X|\le64|X|\). In \(Q\) the coefficient of \(X^2\) is \(-16(a^2-1)(3a^2+5)\), so substitution gives \(|Q|\le 5\cdot10^5|X|^3\), proving the other estimate.

We detail the third length bound. In \(Y\le .99\), the derivative of \(Y\) with respect to \(\phi\) has modulus at least \(.2v\), while the derivative of \(|X|\) has modulus at least \(.1\). Use the three intervals in \(Y\) of radius \((2q)^{1/3}\) from the proof of (T3a). Thus \(b_0\le 40 q^{1/3}/v\), and also \(b_0\le10v\). Taking the powers \(3/4,1/4\) of these bounds and multiplying proves the claim.

For \(.99\le Y\le1\), write \(d=a^2-1\) and take derivatives of the polynomial in \(Y\). At \(Y=1\) its first and second derivatives are
\[
        -48(d-24)(d-8),\qquad 128(13d-144)
\]
respectively, and its third derivative is \(-18432\). If \(10\le d\le12\), the first derivative has magnitude at least \(1000\) on this interval. The set with \(|Q|\le2q\) has length at most \(4q/1000\) in \(Y\). Otherwise the second derivative has magnitude at least \(1300\) there. The same set can be covered by two intervals in \(Y\) of radius \(\sqrt q\), since three points separated by at least \(\sqrt q\) would have a second divided difference of modulus at most 6. Twice that divided difference is a value of the second derivative by two applications of Rolle's theorem to the error in quadratic interpolation. In both cases the quarter-circle preimage bound in (T3a) yields \(b_0\le40q^{1/4}\) for \(q\le1\). For larger \(q\) the claim is immediate.

Use at most \(1+b_0/b\) pieces of length at most \(b=.1N^{-2/3}K^{-1/3}\), taking one for a singleton. On any one piece and one graph, every triangle of lifted grid points within the stated tolerance has area at most
\[
       2b(2K b^2+\rho)\le .404/N^2 < (h/2)^2/2 .
\]
Indeed subtract the tangent line at an interior point, preserving areas, and bound the vertical range by Taylor's inequality. For the error term use
\(2b\rho=.4S v^{2/3}/(N^{8/3} q^{1/3})\le .4/N^2\)
by \(q\ge q_0\). A nondegenerate grid triangle has area at least \((h/2)^2/2\) by its integer determinant. Thus the grid points are collinear.

There is at most one point per vertical line since \(2\rho<h/2\). From the graph subtract any nonvertical affine line containing the points and change the overall sign if necessary. The result has second derivative at least \(K/12\). The set where its modulus is at most \(\rho\) consists of at most two intervals, each of length at most \(4\sqrt{12\rho/K}\) by comparing the midpoint value to the mean of the endpoint values. Thus the count per piece is at most
\[
             2+8\sqrt{12\rho/K}\cdot 2N/\pi
                  \le 2+100\sqrt S\,v\sqrt p/\sqrt q.
\]
This also holds if there were at most two points to start with. Multiply by \(1+b_0/b\). Also, the count on the given subdivision interval and graph is at most \(1+N b_0\) by the grid spacing and uniqueness over each \(\phi\). Thus the total there is at most
\[
 \begin{split}
 & 2+\min\big(N b_0,100\sqrt S\,v\sqrt p/\sqrt q\big)\\
 &\quad+20 N^{2/3} b_0\frac{q^{1/3}}{v^{2/3}\sqrt p}
   +1000\sqrt S\, N^{2/3} b_0\frac{v^{1/3}}{q^{1/6}}
                    \le 10^6\sqrt S\,N^{2/3}.
 \end{split}
\]
In the minimum take powers \(2/3,1/3\) of the respective entries and multiply. Using the third length bound of (T6) and \(\sqrt p\le48\) gives at most
\((40^2\cdot100\cdot48)^{1/3}N^{2/3} S^{1/6}\).
For the last two terms use the first two length bounds of (T6) respectively, with \(q\le10^7v^3\) and \(v\le1\).

After counting both graphs and all subdivision intervals and adding the part with \(|Q|\le q_0\), there are at most \(10^9 L\sqrt S\,N^{2/3}\) hits in this group with \(P>p_0\). Weight them by at most \(1/T\). The dyadic sum of \(\sqrt S/T\) is at most \(\sqrt{1000}(4+2L^3)\le100 L^3\). Thus summing over \(i\) gives at most \(2\cdot10^{11}L^4 N^{5/3}\). Restoring the small-\(P\) contribution, excluded \(i\)'s and large-\(J\) tail proves (T1).

**Numerical.** [triple_count.py](scripts/triple_count.py) expands both polynomials, checks graph curvatures by differences and samples the angular sum including near exceptional offsets. At \(N=17\) the sampled ratio of the triple sum to \(N^2\) exceeds 2, so a constant-one shortcut at small sizes would fail. See [output](output/triple_count.txt). [refinement.py](scripts/refinement.py) tests the weighted count in \(\theta\), the exclusions, the error in the graph approximation and the original triangle cutoffs, with [output](output/refinement.txt). [power.py](scripts/power.py) tests the improved estimates (T3a) and (T6), the curvature ranges, and the area and point counts with the new scales. See its [output](output/power.txt). [third.py](scripts/third.py) checks the sharper sublevel, graph count and dyadic estimates for the exponent \(5/3\), with [output](output/third.txt).
