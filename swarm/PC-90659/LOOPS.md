# Estimates on finite coefficients of the determinant

**Proved (written proof).** This part bounds finite Taylor coefficients and their Gaussian averages, using [L1–L4](LOWER.md) and [T1–T6](THERMAL.md). The number of terms retained can be any fixed finite number. No bound on the convergence of a diagram expansion as the volume tends to infinity is assumed. This is important because the estimates here may depend on the finite Taylor order.

## D1. Polynomials and normalizations

Use \(P_0=g^{-.69}\) as the spatial momentum cutoff in the fermion lines in this file. Using this cutoff in the free quadratic subtracted from the log is understood here. Changing to the large cutoff in terms of bounded Taylor degree, when needed, will be justified by the exponential high-energy estimate of T5.1. For an even integer \(M\ge4\) let \(R_M(\phi)\) consist of the terms through degree \(M\) in
\[
 2\operatorname{Re}\sum_{n\ge1}
 \frac{(-1)^{n+1}}{n}\operatorname{Tr}[G(y^2 c+i y M(\phi))]^n
 + y^2\langle\phi,\chi\phi\rangle/2 ,
 \tag{D1}
\]
evaluated at \(y=1\). The operator \(M(\phi)\) is multiplication and compression as in L4. The coefficients are even in the number of imaginary insertions by conjugation in the real basis, and the pure quadratic in \(\phi\) has canceled exactly. Write \(\xi\) for the Gaussian of covariance \(w_h\) in (T11). Use \(\nabla_h\) for the gradient in the range of \(w_h\) and \(\|\ell\|_{w_h}^2=\langle\ell,w_h\ell\rangle\) for the squared dual norm, with the space-time scalar product of L4. Let \(\eta\) be any independent real soft field of mean zero with covariance at most \(C{\bf1}_{r<g^b}v_q\) as a quadratic form, without a Gaussian assumption.

We prove, for each fixed \(M\),
\[
 \begin{split}
 {\cal V}^{-1}\mathbb E R_M(\xi)&=
 2{\cal V}^{-1}\operatorname{Tr} Gc
  -\tfrac12 {\cal L}_4(w_h,w_h)+O_M(g^3),\\
 {\cal V}^{-1}|\mathbb E R_M''(\xi)[\eta,\eta]|&\lesssim_M g^3,\\
 {\cal V}^{-1}\mathbb E\big(\|\nabla_h R_M(\xi)\|_{w_h}^2+
 \|\nabla_h R_M'(\xi)[\eta]\|_{w_h}^2\big)&\lesssim_M g^3 .
 \end{split} \tag{D2}
\]
Here the last gradient differentiates the scalar derivative \(R_M'(\xi)[\eta]\) once more in the hard variables. We will use the stronger feature of the second line that the diagonal Fourier multiplier of \(\mathbb E_\xi R_M''(\xi)\) has absolutely integrable soft cost with weight \(v\).

We explain the finite sums explicitly. In normalized Fourier bases a multiplication entry is \(\widehat\phi(P-P')/\sqrt{\cal V}\), with \(\mathbb E\widehat\xi(Q)\widehat\xi(K)=w_h(Q){\bf1}_{K=-Q}\). A trace word is a directed circle of occurrences of \(c\) or field insertions with \(G\) on each segment. An insertion changes the flowing momentum-frequency by its transfer, zero for \(c\). A Gaussian pairing identifies two field transfers as opposites, giving a factor \(w_h\). These rules follow by multiplying the matrices and differentiating the finite-dimensional Gaussian moment generating function. In particular each pairing contributes \({\cal V}^{-1}\) and one free transfer, and each trace has one base label.

For the first line all insertions are internal. For the second line leave two marked occurrences unpaired, with transfer \(Q\) and \(-Q\). Their quadratic coefficient is a translation-invariant multiplier. For the last line use two copies of the circle. In the expectation of a squared gradient, identify the two differentiated labels with opposite transfers and weight \(w_h\). Contract remaining Gaussian fields on the two circles by Wick's formula. In the term with \(\eta\), first bound its second moment by the stated covariance and contract the two designated soft occurrences with that weight. There are \(k\) paired links between the two circles, including the prescribed links. The integer \(k\) is even and at least two. Each circle has an even number of field occurrences, and every internal pairing removes two. The sum of the crossing transfers with signs on one circle is zero. For \(k=2\) the hard and prescribed soft link, when both present, are incompatible. Reversing a conjugate circle or negating its frequency variables has no effect on absolute bounds. The normalized integration rule for a pair of circles is two free base labels, all internal transfers, and \(k-1\) independent crossing transfers, with all \(k\) weights retained. Indeed the division by \({\cal V}\) in (D2) gives precisely the additional \({\cal V}^{-1}\) for the second base sum. These descriptions hold for time frequencies modulo \(2\pi/\Delta\), with the indicated parity on each label.

A contraction between consecutive occurrences in one circle, including across the cyclic origin, combines with a \(c\) at that location to give the scalar
\(d(P)=c(p)+\int_Q w_h(Q)G(P+Q)\)
with \(P\) the momentum-frequency before the insertion, unchanged across it. This holds *before* taking absolute values. The two imaginary factors and the extra minus sign from the log series give the plus. To see the counting, give any external occurrences distinct labels and sum over their positions as in differentiation. A cyclic word with marked pairs has \(n\) choices of origin divided by the order of its group of rotations preserving the markings. \(1/n\) in the log cancels the former. After a consecutive pair is replaced by a single marked position, decorating each such position either by \(c\) or by the two consecutive contracted occurrences therefore gives exactly the expanded product of \(d\)'s. Equivalently one can first sum over all decorations of a rooted reduced word and divide by the rotation group of the reduced word. This accounts even for multiple identical adjacent pairs. The exception of a circle containing just two contracted fields is absent by the quadratic subtraction. A single \(c\) stands on its own as the first term of (D2). The grouping preserves the degree \(M\) since \(c\) has degree two. In the grouped words a segment with \(j\) such scalar insertions has factor \(G(P)(d(P)G(P))^j\). The scalar-only circles are considered separately. Pairings that become adjacent **after** this step have nonempty marked interiors and are not collapsed a second time by the same rule.

**Proved, with the labelled sum computer-assisted (certified).** Here is an alternative count of these terms, making explicit the possibility that the trace origin splits a pair. At degree greater than two, in each rooted Wick word collapse *all* originally adjacent internal pairs simultaneously. When one is present, its first member in circular order is unique, since the two-field exceptional circle is absent. Each collapsed pair and each counterterm gives one marked slot. All ordinary slots retain their field type and links. If there are \(r\) total slots in the resulting circle, give them distinct labels in \(r!\) ways and include weight \(1/r!\). In the two-circle calculation do this independently on each circle. This factor is constant over the different expansions of that labelled circle. A two-field circle with two external labels, if kept before the quadratic cancellation, has no internal pair.

Fix such a labelled **cyclic** order with \(m\) marks and \(o=r-m\) ordinary slots. For a subset \(s\) of marks expand those in \(s\) into paired consecutive fields, leaving all others as counterterms. No ordinary pair can have become adjacent, since every slot occupies at least one place. The resulting word has a free choice of \(o+m+|s|\) origins, one per slot and one extra per expanded slot. They are distinct in this labelled enumeration since the slot labels are distinct and the two parts of a paired slot are distinguished by the direction of traversal. Reading from any origin and retaining the labels is inverse to the collapse and labelling just described. At fixed momenta of the reduced segments, restore the factor of the internal \(G\) and sum its transfer. The local weight is \(-\Sigma_i=-\int_Q w_h(Q)G(P_i+Q)\) at an expanded mark and \(c_i=c(p_i)\) otherwise. There is no restriction on that summed variable from other pairs, since it has net zero transfer. This gives the exact sum
\[
 \sum_{s\subseteq M}\sum_{\rm origins}
 \frac{(-1)^{o+m+|s|+1}}{o+m+|s|}
 \prod_{i\in s}(-\Sigma_i)\prod_{i\notin s}c_i
 =(-1)^{o+m+1}\prod_{i\in M}(\Sigma_i+c_i),
 \qquad |M|=m .
\]
The global factors, including the propagator at every reduced segment, the weights from ordinary slots and \(1/r!\), are common. This proves the count independently of any cyclic symmetry. For complex conjugation one can negate all flowing frequencies on that circle or conjugate these weights. The finite sum and its product for two circles are checked in [WickRoots.lean](lean/WickRoots.lean), `collapse` and `product_collapse`. The identification of the labellings and the Gaussian contraction rule are written arguments. [adjacent.py](audit/adjacent.py) and [contractions.py](audit/contractions.py) test the rooted and orbit counts.

At degree four the three contributions, per \({\cal V}\), are
\[
 -\int_P G(P)^2c(p)^2,\quad
 -2\int_P G(P)^2 c(p)\Sigma(P),\quad
 -\int_P G(P)^2\Sigma(P)^2-\tfrac12{\cal L}_4(w_h,w_h),
 \qquad \Sigma=d-c ,
 \tag{D3}
\]
taking real parts. This also verifies the multiplicity of the crossed term in (D2). The sum of the first three scalar products is \(O(g^3)\) by (T12).

## D2. Integration by the ranks of the edge variables

We give the estimates on flows used in the proof. Identify each internally paired pair of occurrences as a vertex. The incoming and outgoing momenta then obey conservation there. The connecting segments are edges of a multigraph. When there are two circles the crossing pairs are also identified. A prescribed external occurrence of a **fixed** transfer remains a vertex of degree two. A contiguous open word with paired internal labels has two fixed end momenta instead of a closing segment. The orientation is inherited from traversal of the words. Scalar insertions are counted on segments as just described. All graphs at this step are connected.

At fixed external labels the allowed variations of the segment labels form the cycle space, namely the kernel of the oriented incidence matrix of the graph. Indeed on a circle the consecutive differences recover the transfer variables, with opposite values at paired locations. On two circles there is just the one relation on crossing transfers. For an open word the initial momentum is fixed. Conversely the base labels and independent transfers reconstruct every flow by addition, so this also holds on the discrete groups. With \(e\) edges and \(v'\) vertices the rank of the free variables is \(e-v'+1\), by solving on a spanning tree. For a set \(A\) of edges, the rank of the list of corresponding momentum variables is
\[
 r(A)=|A|-c(A^c)+1,
 \tag{D4}
\]
where \(c\) counts connected components on all vertices, including isolated ones. To verify this subtract the dimension \(|A^c|-v'+c(A^c)\) of the cycle space with those edges set to zero. These ranks are ordinary real linear ranks. The integration bounds below also explain their use for the frequency lattice.

Assign to each edge \(i\) a dyadic scale \(d_i\asymp\max(\vartheta,\delta_{p_i})\), where \(\delta_p=||p|^2-1|/2\). Use a lowest band at the floor. In products including a bounded number of factors \(d(P)G(P)\), first bound them by constants unless otherwise indicated. Select a maximal independent set \(I\) of edge rows greedily from small to large \(d_i\). For any lower threshold set \(A\) all its selected edges number \(r(A)\). The frequency sums of the selected \(G\)'s cost \(O_M(z^C)\), using (T6). All unselected ones are bounded by \(C/d_i\). A nonsingular square integer matrix of fixed size on the cyclic frequency lattice has at most a fixed number of preimages, by its adjugate and its nonzero determinant. Half-odd lattice shifts just translate these equations. Thus the selection incurs no factor of the mesh. The corresponding spatial change has at most one preimage. None of these arguments require independent variation beyond the original integration domains, since the estimates are upper bounds after taking absolute values.

In each closed circle use an edge of smallest scale as a free base, chosen first at ties. The two such rows for two circles can both be selected, as the base of each makes its rows independent of the other circle at the first appearance. A base has spatial volume at most \(C d_i\) below scale one and \(C d_i^{3/2}\) above. At fixed bases the other selected edges give nonsingular coordinates for the independent transfer variables. For the moment suppose that all their weights are at most \(C g/|q|^2\) and supported on \(|q|\ge g\). This holds by T1. In the two-circle case first solve out a crossing transfer of largest spatial radius \(R\) among the crossing transfers. Use a dyadic shell for that radius and bound its weight by \(C g/R^2\). There are at most \(M\) choices.

The estimate for every other selected edge, with **one** independent transfer weight assigned to it, is \(C_M g d_i\) below one, \(C_M g\sqrt{d_i}\) above, up to logs. We justify the assignment in the presence of linear combinations. Write all independent transfers as affine functions of the selected nonbase edge variables at fixed bases, put each transfer into a dyadic ball annulus of radius \(l\), and eliminate rows of this invertible matrix in order of increasing \(l\). In the first row choose a nonzero pivot column. The first ball condition bounds that column to a translated ball of radius \(C_M l\) at fixed remaining columns. Subtract multiples of this row from all later rows. In the resulting ball constraints the radii increase by at most fixed factors, since all later radii are at least as large. Continue the elimination, then integrate the first pivot at fixed remaining columns, and so on. The nonzero coefficients and their reciprocals have fixed bounds because there are only finitely many matrices at fixed order. The lattice edge variables may be extended to their entire individual lattices in this upper estimate. By (T9) the bound for a low row is
\[
 C_M (g/l^2)\min(l^3,d_i l^2,d_i)
 \le C_M g d_i\min(1,l/d_i).
\]
For a high row, intersect a ball of radius \(C\sqrt{d_i}\) with the translated ball instead, giving
\[
 C_M(g/l^2)\min(l^3,d_i^{3/2})
 \le C_M g\sqrt{d_i}\min(1,l/\sqrt{d_i}).
\]
There are \(O(z)\) possible radii in the projection \(P_0\). More precisely summing the low bound costs at most \(C_M g d_i(1+|\log d_i|)\) and the high bound costs \(C_M g\sqrt{d_i}\), using the original minima. If the assignment changes with order of the radii, sum over the finitely many permutations before summing radii. For the \(k-1\) independent crossing variables we may retain the gains with \(l\) replaced by \(R\). This proves the claimed bounds for simultaneous transfers.

In summary, apart from \(O_M(z^C)\), one factor \(g\) for every pair and the extra \(1/R^2\) for the dependent transfer when applicable, the estimate at assigned scales is
\[
 \prod_i d_i^{-1}
 \prod_{i\in I,\, d_i\le1}d_i^2
 \prod_{i\in I,\, d_i>1}d_i^{3/2}
 \prod_{\text{bases }i,\,d_i>1} d_i\ .
 \tag{D5}
\]
Thus for a lower set \(A\) cut by a threshold below one the exponent available for decay downwards is \(2r(A)-|A|\). For an upper set \(B'\) cut by a threshold above one, its number of selected rows is
\[
 |B'|-v'+c(B'),
\]
by (D4), so the exponent for growth upwards before counting free bases is
\[
 \tfrac32(|B'|-v'+c(B'))-|B'|.
 \tag{D6}
\]
These rules follow by factoring each power into a product across the dyadic thresholds that it passes. In particular a nonpositive upper exponent or nonnegative lower exponent costs at most logarithms after summation. Below, a connected component of \(B'\) with \(s\) edges on \(j\) nonisolated vertices contributes \(s/2-3(j-1)/2\) in (D6).

We describe a refinement for a closed single circle with no insertions when a bound free of logarithms is needed. By the time-circle argument of T5.1 remove the term with all spatial momenta outside radius 4 **before** taking absolute values. On the rest choose a marked bounded spatial edge. Now use scales \(d_i\asymp\max(\vartheta,\delta_{p_i},|t_i|)\), so each selected time sum costs only its length \(C d_i\) paired with \(C/d_i\) from its propagator. The spatial and temporal choices of independent sets need only coincide below scale one. For spatial selection, if all scales exceed one, select the marked bounded edge first, treating its spatial scale as one. If some scale is at most one, a lowest-scale edge is already spatially bounded. At high thresholds the number of selected high spatial rows can only decrease when the marked row is moved down, by the rank rule. These rows have cost \(C_M g\sqrt{d_i}\), and the free base has bounded volume, so the last product in (D5) is absent. For the low rows the explicit \(1+|\log d_i|\) from the transfer sums is allowed. No other logs occur. Whenever the exponent below one is strictly positive on nonempty lower sets and (D6) is strictly negative on nonempty upper sets, the sums are absolutely bounded by constants, since the smallest and largest scales then give geometric decay, and all intermediate choices and remaining logs have at most polynomial growth in their logarithms. This version also works when multiplying the answer by a bounded function of any one external **transfer** before integration because the high-only time sum at fixed transfers is unchanged in its decay.



### D2.1 A common rank and cut proof of the exponents

**Computer-assisted (certified) for graphs with the following hypotheses.** This is a second way of verifying the scale exponents used in D3–D6. The boundary assumptions on the words are justified in writing below. Allow arbitrary finite directed multigraphs. Write \(v'\ge2\) for the number of vertices, \(e=2v'-\delta\) for the number of edges, \(0\le\delta\le2\) integral. Give each vertex a nonnegative integer \(d(v)\), with sum \(2\delta\), such that for every nonempty proper vertex subset \(S\)
\[
  |\partial S|+\sum_{v\in S}d(v)\ \ge\ 4 .
\]
Here \(\partial S\) consists of all edges joining the two sides. If \(A\) is a set of \(s\) deleted edges and \(c\) is the number of remaining components, then either \(c=1\) or \(2c\le s+\delta\). Indeed sum this inequality for the components, observing that each edge counted is deleted and is counted twice. In particular the original graph is connected. The lower exponent of \(A\) is \(s+2-2c\) by (D4), at least \(\min(s,2-\delta)\). For \(h=e-s\), twice the upper exponent for the remaining edges is \(h-3(v'-c)\). If \(s>0\), this is at most \(2-\delta-v'\) when \(c=1\), and at most \(-h/2\) otherwise since \(h\le2(v'-c)\). If \(s=0\), it is exactly \(3-\delta-v'\).

* For a primitive closed circle in D4, or a pair of circles after the removals in D6, take \(\delta=0\), all \(d=0\). The four-edge condition is proved by the interval test in D3 and D6. For the two circles, \(v'\ge4\) and either entire circle has at least four edges. Thus the upper exponent of a proper high set containing an entire circle is at most \(-1\), paying for one free base as used in D6.
* For an open paired interval in D3 with at least two pairs and no proper paired interval, take \(\delta=1\). Remove the closing edge from its primitive circle, giving one unit to each endpoint. This replaces any lost boundary edge. Now the lower exponent is positive for every nonempty low set and all upper exponents are nonpositive.
* For D5 with \(m\ge1\), use \(\delta=2,\ v'=m+2\) and assign two units at each of the distinct prescribed locations. A set including neither prescribed vertex has boundary at least four by the fused graph. A set containing at least one has boundary at least two by the closed traversal. Thus the low exponents are nonnegative and the full upper exponent is at most \(-1\), as required before counting the base.

[FlowRank.lean](lean/FlowRank.lean) proves (D4) for restrictions of the actual real incidence kernel. It identifies potentials constant across edges with functions on the quotient by the edge pairs, then uses rank-nullity and extension by zero from the graph with edges deleted. [FlowCut.lean](lean/FlowCut.lean) and [FlowPower.lean](lean/FlowPower.lean) check the cut sum and scale implications above. See the [replay log](audit/flow_lean.out). The kernel proofs do not need a bound on the number of vertices. The analytic estimates and their assembly below are written proofs.

## D3. Pure subintervals

An interval is called paired if it is nonempty in field occurrences, has no prescribed or crossing occurrence, and contains both ends of every internal pair it meets. Ignore \(d\)-marks when deciding this property. In a circle made entirely of internal pairs call the pairing primitive if there is no proper paired cyclic interval. A primitive circle with \(m\ge2\) pairs has no self-loops and every nontrivial vertex cut has at least four edges in its boundary. Indeed a boundary is crossed an even number of times by the directed circle. A boundary of size two would give a proper paired interval. The same holds upon closing an open, internally paired word with no proper paired interval. If an interval across the join were paired, so would its nonempty complement away from the join.

For paired intervals considered as open words, omit the two exterior propagators and hold the incoming label \(P\) fixed. The outgoing label is then also \(P\). Denote the value by \(S(P)\), including the weights on all pairs. This convention puts a factor \(G S\) on the segment where we remove such a word. An end mark can be kept on the exterior segment as \(G d\), or included in the word with this same factor. We only encounter one-pair intervals with a nonempty interior of marks, since bare adjacent contractions were already combined in D1. We claim, uniformly in the choice of a word at fixed order,
\[
 |S(P)|\le C_z g^2,\qquad
 |S(P)|\le C_z(g^2/|p|+g^{5/2})\quad (|p|>4),
 \tag{D7}
\]
where here and below \(C_z\le C_M z^{C_M}\). Such an insertion obeys \(\sup|G S|\le C_z g^{1/2}\). A mark will now mean either \(d\) or such an \(S\).

To prove (D7) use induction on the number of pairs. If a proper paired interval exists remove it and put its value on the segment as a mark. To apply the induction to the shorter word, allow any further marks obeying (D7) with constants appropriate to previously removed words, and prove the estimate for words with a fixed bound on the total number of constituents. If this deletion makes a new consecutive pair, the new mark is inside it. All end marks have bounded factors \(Gd\) or \(GS\). The argument therefore reduces to the case with no proper paired interval.

A single pair with an interior mark costs at most \(C_z g^{5/2}\), since a mark has supremum at most \(C_z g^{3/2}\) and
\[
 \sup_P\int_Q v_q |G(P+Q)|^2\le C_z g .
 \tag{D8}
\]
Indeed integrate in time first to get \(C/\max(\vartheta,\delta_{p+q})\), then use (T9) and the large-momentum bound used in (T10). Further marks have bounded factors.

In the remaining case with \(m\ge2\) pairs and \(2m-1\) segments, apply D2 with no free base. If a nonempty lower set of \(s\) edges leaves \(a\ge2\) components on deletion, then \(s+1\ge2a\) by counting the boundaries in the closed graph, including the closing edge among deleted edges. Hence \(2r-s\ge1\) by (D4). With one component the exponent is \(s\). For upper sets each nonempty connected component on \(j\) vertices has \(j\ge2\) and at most \(2j-1\) edges (the whole graph also has one edge missing). Thus (D6) gives at most \(1-j/2\le0\). We obtain \(C_z g^m\), which proves both bounds except for the refinement at \(m=2\).

For \(m=2\) the reduced word has to alternate, with internal labels \(P_1=P+Q,\ P_2=P+Q+K,\ P_3=P+K\). Any two are independent. When at least one is spatially bounded by 4, the largest spatial radius is at least \(|p|/3\) by the relation \(P=P_1+P_3-P_2\) on spatial coordinates. On the scales ordered \(d_1\le d_2\le d_3\) (relabeling), the smallest is bounded. D2 therefore costs at most \(C_z g^2\max(1,\sqrt{d_2})/d_3\), giving the improvement for large \(|p|\). If all three are outside radius 4 and there is an internal mark, its factor gains at least \(g^{3/2}\) up to logs. Otherwise replace both weights by \(v\). To bound the error for one changed weight by \(C_z g^{5/2}\), integrate first in the other transfer using Cauchy–Schwarz and (D8) on the two propagators it touches. The remaining propagator has time norm \(O(z)\) in \(L^1\), and \(\int_q\sup_s|u(Q)|\lesssim g^{3/2}\) by T5.1. With both weights \(v\), fix \(K\) and apply the two-propagator bound of T5.1 in the frequency of \(P+Q\). The frequency of \(P+Q+K\) is its translate by the time component of \(K\), and \(G(P+K)\) is constant in this sum. Thus we gain an exponential, even including the remaining polynomial costs. This proves (D7).

Two further estimates, with \(D\) any mark, are
\[
 \int_P |G(P)|^2 |D(P)|\le C_z g^{3/2},
 \qquad
 \int_P |G(P)|^2\lesssim z+P_0 .
 \tag{D9}
\]
For spatial radii at most 4 use (T6) in dyadic shells. For larger radii the time integral is \(O(|p|^{-2})\). The integrated bound for a mark is at most
\(C_z[(g/B^2)P_0+g^2(1+\log P_0)+g^{5/2}P_0]\)
by (T12) and (D7), proving (D9).

## D4. The one-circle estimate

Circles consisting only of \(d\)-marks of length at least two cost \(O_M(g^3)\) by (T12). If there is one pair left with \(d\)-marks, there must be marks in both gaps by D1. Use (D8) and the supremum of an interior mark in one gap, and (D9) in the other, giving at most \(C_z g^4\). A nonprimitive circle with at least two pairs can be cut into two nonempty paired intervals. By (D7) and (D9) they cost at most \(C_z g^4(z+P_0)\), including the two connecting \(G\)'s. If a cut passes marks they can be kept on the connecting segments. A one-pair interval in this procedure has an interior mark, as required in D3.

For a primitive circle with \(m\ge2\), its lower exponents for \(s\ge1\) edges are at least \(\min(s,2)\), since leaving \(a\ge2\) components requires \(s\ge2a\). For a proper connected component on \(j<m\) nonisolated vertices the number of edges is at most \(2j-2\) by the boundary bound. Thus (D6) is at most \((1-j)/2<0\). For a connected upper set spanning all vertices but missing at least one edge the exponent is at most \(1-m/2\). For all edges it is \(3/2-m/2\), before any base factor.

If \(m\ge3\) and there are no marks, use the final refinement of D2. Strict negativity at the full upper sets, even at \(m=3\), follows because at any threshold above a fixed constant with all edges above it in time-energy scale, at least the marked spatial row is selected at bounded spatial scale, saving an additional \(1/2\) in the exponent. At other upper sets the strict inequality was just checked. Thus these circles cost \(O_M(g^m)\) **without** a logarithm. This argument permits a multiplier of absolute value at most one on a transfer and pair weights bounded by \(C v\).

With at least one mark (now also allowing \(S\)-marks), use (D5) on spatial scales, counting one mark by its supremum and an extra \(1/d_i\) on its edge. The others have bounded factors. Lower exponents remain nonnegative. For proper upper sets the exponent is nonpositive. For the full upper set the extra inverse power cancels the free base power. If \(m\ge3\) this proves a bound \(C_z g^{m+3/2}\). If \(m=2\) the exponent at full upper sets is \(1/2\), costing at most \(C P_0\). When some spatial label is bounded by 4 this cost is bounded by a constant. Otherwise the chosen mark costs only \(C_z g^2\) by (T12) and (D7). Both choices give \(o(g^3)\). The only remaining primitive term is the unmarked crossing at \(m=2\), with the sign and coefficient in (D3). This proves the first assertion in (D2).


## D5. Two prescribed occurrences

Let \(H(Q)\) denote a resulting multiplier in \(\mathbb E_\xi R_M''(\xi)\), including the two \(G\)'s just before the prescribed occurrences and using the normalized base sum. It suffices to prove
\[
 \int_{r<g^b}\int_s v_q |H(Q)|\lesssim_M g^3,\qquad
 \int_Q w_h(Q)^2 |H(Q)|^2\lesssim_M g^3.
 \tag{D10}
\]
Indeed the first bound dominates the contraction with the covariance of \(\eta\), by taking diagonal entries in the Fourier basis. The second handles all \(k=2\) terms of the last line of (D2) by Cauchy–Schwarz. In the two-circle description with just two crossing links, assigning the second link amounts to marking the second derivative on each circle, so summing over its positions gives exactly the same two-prescription estimate. There is no extra multiplicity from Wick's formula.

Remove paired intervals until none remain as in D3, keeping the marks on segments. Suppose \(m\ge1\) internal pairs are left. Identifying the prescribed locations gives a primitive circle of \(m+1\) pairs because a proper paired interval containing both locations would have a nonempty paired complement containing neither, and an interval containing just one cannot be paired after the identification. At **fixed** \(Q\), keep them separate. D2 in this graph yields
\[
 \sup_Q |H(Q)|\le C_z g^m . \tag{D11}
\]
For details, deleting \(s\) edges to leave \(a\ge2\) components requires \(s\ge2a-2\). Among the components, each with no prescribed vertex has boundary at least four by the fused graph. A component containing a prescribed vertex has boundary at least two, since every boundary is crossed an even number of times. Thus (D4) gives a nonnegative lower exponent. There are no self-loops. In any component on \(j\ge2\) vertices at most \(2j-1\) edges can occur, since either a prescribed vertex is present or there is a nonempty boundary. The high exponent in (D6) is therefore nonpositive. With all edges high, count \(2m+2\) edges on \(m+2\) vertices and one free base to get the exponent \(1-(m+1)/2\le0\). This proves (D11).

When \(m\ge2\) or there is at least one mark, D4 on the fused graph proves \(\int_Q v_q |H(Q)|\lesssim_M g^3\). In fact for the unmarked graphs one can insert the phase of the conjugate of \(H\) on the prescribed transfer, as allowed in D4. Marked graphs were bounded absolutely. This proves the first bound in (D10) for such terms and gives the second by (D11) and \(w_h^2\lesssim g^{1-2b}v\).

For \(m=1\) with no marks, replace the internal weight \(w_h\) by \(v\). By the two independent sums (T3) as in (T19) the new multiplier is the **projected lattice version** of \(V_1(Q)\) up to a sign and fixed constants, with negligible time-mesh error in both \(\sup_s\) and \(\int_s|\cdot|\) by the product bounds in T1. Use (T10) with the positive majorant \(v_{p-j}|B_p B_j|\). In this majorant the conditions \(|p|,|p+q|,|j|,|j+q|\le P_0\) may be enlarged to the whole lattice. To apply the proof of (T10) on the mesh, note that (T9) bounds the shell or translated ball, and the remaining absolute \(B\) integral is dominated by the thermal static sum estimated in T2. For \(r>2P_0\) the projected term is zero. There is no assertion of pointwise agreement with an unprojected response near the boundary of the projection. The change of multiplier has
\[
 \int_s |H_{\rm change}(q,s)|\le C_z g^{3/2}.
\]
Indeed remove the all-high term as in T5.1, then use a bounded spatial label, integrate the three independent frequencies by the \(L^1\) bounds and the remaining denominator in that spatial label. This costs \(C z^4\) times \(\int_k\sup_t |u(k,t)|\), uniformly in the designated external momentum. The supremum of the whole multiplier in \(s\) is at most \(C_z g\) by (D11). Now (T10) gives soft cost at most \(C_z(g^{2+2b}+g^{5/2+b})\). The hard squared cost is at most
\[
 C_z g^3\left(\int_{g^b}^1 (gr+g^{3/2})\frac{dr}{r^2}
                        +\int_1^\infty g\frac{dr}{r^2}\right)
 \le C_z(g^4+g^{9/2-b}) .
\]
Here and below radial bounds on nonnegative lattice sums mean the corresponding dyadic estimates, using the count of a thickened shell.

Finally, if \(m=0\), there is at least one mark on one of the two segments by the exact quadratic subtraction. Count one mark explicitly. By (D9) and (T6),
\[
 \int_s |H(q,s)|\le C_z g^{3/2},\qquad
 |H(q,s)|\le C_z g^{3/2}(1+1/r).
\]
For the integral, the unmarked \(G\) has \(L^1\) time norm \(O(z)\). For the supremum use \(\int_P |G(P)|^2 |G(P+Q)|\le C_z(1+1/r)\). When both spatial arguments are bounded, dyadically restrict the two energy distances with floor \(\vartheta\) to widths \(d,d'\). The intersection has spatial volume at most \(C d d'/r\), by using the two squared radii as coordinates in the longitudinal and squared transverse variables, with Jacobian proportional to \(r\). Equivalently slice in the plane of these two variables and use a thickening by mesh cubes as in T5.1. Integrate the squared factor in time and bound the other by \(C/d'\). With one radius above 4 and the other bounded, use the constant upper bound on the high factor and integrate the low one on the bounded spatial set, using (T6) and (D9). For both large use \(C|p|^{-2}|p+q|^{-2}\) after time integration and apply Cauchy–Schwarz in space. This proves the asserted estimates. The soft cost is \(C_z g^{5/2+b}\). The hard cost is at most \(C_z g^5(g^{-b}+g^{-2b})\). All the bounds in (D10) follow.

## D6. At least four crossing links

It remains to treat \(k\ge4\) in the squared gradients of (D2). Remove all paired intervals on either circle by D3. Write \(n\ge k\) for the total number of remaining pairs, including the crossing links. The connected graph is 4-regular with no self-loops and all vertex boundaries of nonempty proper subsets have size at least four. Indeed each circle crosses a boundary evenly. A boundary of size two would leave the second circle entirely on one side, including all crossing vertices. The part on the other side of the first circle would be a paired interval.

Use (D5) and write \(d_1\le d_2\le\cdots\) for the ordered spatial scales. The lower exponents are at least \(\min(2,s)\) as in D4, hence give the product \(\min(1,d_1)\min(1,d_2)\). Each component of a proper upper set has nonpositive exponent as in D4. If a base contributes its power at this threshold, an entire circle is present and the component containing it has at least \(k\ge4\) vertices. Its exponent is at most \(-1\), since with \(j\) vertices it has at most \(2j-1\) edges. This pays for the base. Both bases contribute only at full upper sets. Their combined exponent with (D6) is then \(7/2-n/2\le3/2\). Thus high scales cost at most \(C\max(1,d_1)^{3/2}\) up to logs.

Let \(\ell_i=\min(d_i,\sqrt{d_i})\). Of the \(k-1\ge3\) pivots assigned to the independent crossing transfers, at least two have \(\ell_i\ge\ell_2\). Using the gains from D2, the extra \(R^{-2}\) from the dependent transfer costs at most
\(C R^{-2}\min(1,R/\ell_2)^2\le C/\ell_2^2\).
With the preceding low and high estimates this leaves at most \(C\max(1,d_1)^{1/2}\le C(1+P_0)\). Including the weights, the result is at most \(C_z g^n(1+P_0)=o(g^3)\). All marks removed in reaching this count have bounded \(G\)-times-mark factors by (D7) and (T12). Together with D5 and D4 this proves (D2).

