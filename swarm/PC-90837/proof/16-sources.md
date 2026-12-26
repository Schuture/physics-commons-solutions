# XVI. A check on the scale via two local spin insertions

**Proved.** Sections XVI–XVII are independent of XIII–XV. They use I–XII and D. They give the upper bound matching (XII.6) up to a constant. This is additional information about the lower bound, and is not used to infer any gap. The source argument follows [C3, Proposition 9.1, §9.1] with two changes. We keep single-site insertions, and use no comparison of their normalization constants between models. We need only two marked points separated even on the last grid.

Choose \(d=\lceil C_L R_0\rceil\) with sufficiently large constant independent of \(H\), and require \(m>8d\) in E. Enlarge \(L,P_0,H\) as needed in I–XII, in the same order, to include the finitely many estimates here. Let \(n=m' L^N,\ T=M\tau n/S\), where \(m'\) is an integer multiple of \(m\) and we impose the divisibility in D on \(m\). Write
\[
 X=\frac{S_0^z}{S+1},\quad r_*=\frac{M\tau d L^N}{S},\qquad
 C(n,T;r)=\frac{\operatorname{Tr}(Xe^{-rH_n}Xe^{-(T-r)H_n})}
                        {Z(n,T)} .
\]
The site 0 is even. We will prove that for the fixed-point parameters of XI, for \(a=1,2\),
\[
 C(n,T;a r_*)=c_*^2(1/3+\theta_a),\qquad
        |c_*|\ge e^{-N},\qquad |\theta_a|\le1/12             \tag{XVI.1}
\]
when \(N\) is large and \(m'\le C_m(1+N)^2\), for any fixed \(C_m\). Here \(c_*\) can depend on the history but is the same for both separations. Absolute values suffice for complex coefficients.

## XVI.1 Sources at the input

In the spin-coherent resolution of I, multiplying the integrand at an even site by \(q^z\) inserts \(X\). In fact the azimuth integral is diagonal, and at occupation \(j\) of down spins the radial integral, with \(u=(1-q^z)/2\), is
\[
 (n_s+1)\binom{n_s}j \int_0^1 (1-2u) u^j(1-u)^{n_s-j}\,du
   =(n_s-2j)/(n_s+2),\qquad n_s=2S ,
\]
by integration by parts or the elementary beta integral. Thus the numerator uses this insertion twice, with the two times separated by \(a d M L^N\) slices. Under the contour change it becomes the product of the corresponding \((q^c)^z\)'s, by the polynomial argument in I.

Use two vector indeterminates \(u,v\) with multiplication by any two components of the **same** indeterminate zero. This is a finite-dimensional commutative algebra. We use the sum of absolute coefficient norms, which is submultiplicative. A source factor at a point is \(\exp(u\cdot q^c)\), and similarly for \(v\). The desired numerator is the coefficient of \(u^z v^z\). Zero-degree data and choices will never change. The two points \(i_1,i_2\) are at coordinates \(0,(0,a d L^j)\) at layer \(j<N\), and have the above extra time factor \(M\) at the input. Both input points are centers of their rectangular blocks. For each ordinary step choose the origin of the partition so that the center of block zero has displacement \((1/2,1/2)\) from site zero. Thus both marked sites have the same displacement from their respective block centers and neither is tied. These are precisely translates of the partitions of VI.1. Take the same partitions in the comparison.

At layer \(j\), in addition to the zero-degree representation retain in the exponent
\[
               u\cdot q_{i_1}+v\cdot q_{i_2}
                         +\sum_X1_X G_X(u,v;q) .             \tag{XVI.2}
\]
The \(G_X\) have positive degree, and are measured by (IV.3) in the coefficient norm with cap \(b_{\rm src}=H_j^{-1/10}\). Anchor each at its unique source site in degree one, at the first mark in mixed degree. Include all source sites of a monomial in the record and its graph. Bulk degree-one terms and their short partners vanish at alignment. The coefficients are covariant tensors under simultaneous proper rotations, meaning that the polynomial is invariant if the indeterminates also rotate. No alignment condition is imposed on mixed or winding terms. Allow also positive-degree covering terms, retaining the complete inventory condition and the source reads, with cap \(w_j\) in (IV.9) in coefficient norm for this additional list.

These conditions hold at the input. Indeed keep \(q_i^c-q_i\) in a graph about \(i\) including the reads of III and all intervening paths, of load \(O(1)\). On the smooth enlarged domain the switch is one, and this difference with its eight normalized derivatives is \(O_L(t\,{\rm poly}(R))\) by the row sum zero and the exponential moment in III. It vanishes at alignment. The complementary off-mask term is bounded by a constant at each of the two points even on unrestricted spins. Open its exponential minus one and join it to an inventory label in V.3. Its connected products contain a bad edge and have the full initial exceptional bound with room to pay the two bounded multipliers, their fixed loads, and counting positions in the two read neighborhoods. This proves the input assertion.

## XVI.2 Step and normalization

In an admitted step with these sources we obtain the primed bounds after substituting \(u\mapsto u/c_j,\ v\mapsto v/c_j\) in its unnormalized output. The scalar satisfies
\[
                           |c_j-1|\le C_L H_j^{-1/10}.        \tag{XVI.3}
\]
It is determined by the bulk response to **one** insertion, hence is independent of both the period and the separation. The same scalar applies at both marks by translation, since their displacements agree and their initial spatial parities agree. Here and below bulk for a marked term means that it is computed on the lift with its marks in place. To find the coefficient linear in one source the other can be set to zero throughout.

We give the details of the step. First subtract the new leading exponent \(u\cdot V_{[i_1]}+v\cdot V_{[i_2]}\). For an old leading spin this leaves \(q_i-V_{[i]}\). On the full nonfrozen angular restrictions this is \(O_L(t)\) where its reference is \(V_{[i]}\). More generally the reference in VIII may use a tied pair, in which case their difference is \(O_L(t)\) on the outgoing good graph. Within \(12D\) of any primary include this bounded difference and its exponential in the compulsory core if a marked point lies there. Multiple incidences are in the same core. Include angular protectors as in IX.1. On new smooth graph domains the assigned term has the derivative bounds of IX.2–3 with at most fixed polynomial losses paid by the core reserve. At other points open the protected difference by (IX.1). Its derivatives through order eight and joint estimates have cost \(C_L g\,{\rm poly}(R,p)\), using the small chart, the map bounds of VIII and \(t\asymp gp\). In particular a constant term from \(V_{[i]}\) is subtracted **before** estimating its value.

The \(G_X\)'s are prepared as old errors in IX.1 including the hard-use rule. Their cost in the hit estimates of IX.2 is \(C_L\,{\rm poly}(R,p)b_{\rm src}\) by (IV.11). No affine condition is used by those estimates. The positive-degree covering labels are prepared as old covering labels. All decorations have at most two source factors. A connected marked record is charged to the indicated mark, so the hit estimate applies there. Reanchoring its differentiated subfactors costs fixed powers of \(R\) and the summed load. The joint derivative estimate on a hard use still holds by (IX.3) with the old physical spin fixed. These arguments can all be carried out in the coefficient norm, since integration and absolute upper bounds use only finitely many monomials and the product bound.

Use IX.4 with these decorated factors. The identities for disjointness, logarithms and changes of masks hold in this algebra, either by their absolutely majorized expansions or by extracting degrees in their formal identities. At degree zero carry out exactly the unmarked operations, including the prescribed canonical and affine subtractions. At positive degrees keep every regular contribution at its source with no scalar subtraction. Retain the positive-degree terms generated by applying the zero-degree mask changes to a decorated covering family. A term involving an output inventory has a primary reserve even after such a change, and its positive-degree hit sum, at all the needed prices, is \(o(w_{j-1})\). A term using an input covering label likewise uses a primary. By the product estimates of IX and IV.4 all regular terms other than the **isolated** linear-in-an-old-label expectations cost in sum at most
\[
             C_L\,{\rm poly}(R,p)(g+b_{\rm src}^2)
                                      =o(b_{\rm src}) .       \tag{XVI.4}
\]
Indeed a term using the leading-spin difference gives the \(g\) bound or a core. Two old positive-degree factors give \(b_{\rm src}^2\). One old factor accompanied by a correction of degree zero from the step gains at least \(g\), or a failure or exceptional bound. The same cases apply to repeated labels in the logarithm. To take the sums with the indicated orders, reserve the one or two marked factor bounds in (IV.10), using the fixed extra prices and paying position counts by powers of \(R\), exactly as in IX.2. In particular no factor per unit of volume is used for a source. The only remaining regular expectations are those of (X.1) with \(G_X\) in place of \(f_X\).

For a short old load \(s_X\le L^{1/4}\) a mixed source record is impossible. Its two sites have distance at least \(d L^j\) and \(R_j\le 2^j R_0\), so \(C R_j s_X<d L^j\) by the choice of \(d\). Take the same margin for a winding record to be long. For a large load use the final, absolute composition bound of X.4 before summing the old price, which needs no cancellation, even in degree two in the sources. It gives a transfer multiplier \(C e^{-c L^{1/4}}+o_H(1)\) after the spare support exponential. There are only two possible anchors.

For a short single mark, use the guard, charts and relative spin map in X.4. If \(F\) is the vector coefficient, it is rotated along with its arguments under the moving rotation that brings the old anchor back to the fixed pole. By the mean-value bound from alignment, (X.6) gives a multiplier \(C/L+o_H(1)\) for its deterministic value. With the Gaussian perturbation the additional expected normalized size is at most
\(C_L R^D/p\)
for a fixed power \(D\), by bounding the maximum over the reads by the sum of their expected absolute values and using \(g/t\le C/p\). The guarded interpolation stays inside the graph domain as in X.4. The first relative jet has norm \(C/L+o_H(1)\) and higher jets are \(o_H(1)\) on the guard by that same proof. A derivative on the rotating frame costs an extra \(t'{\rm poly}(R)\), so even the undiminished input supremum suffices there. This gives the \(C/L+o_H(1)\) bound through order eight by the chain rule, including the guard-tail estimate of X.4 and the fixed projected price. No anchor count \(L^2\) occurs because a mark is a specified point.

Finally, a bulk output degree-one regular vector \(F_X\) at alignment is \(a_X V_{[i]}\) for a scalar \(a_X\in\mathbb C\), by rotations about the aligned spin and transitivity. Use
\[
  1_X F_X=a_X V_{[i]}+1_X(F_X-a_X V_{[i]})
                              -(1-1_X)a_X V_{[i]} .
\]
This costs a fixed factor on regular terms and gives an off-mask correction with small hit sum \(C_L{\rm poly}(R,p)b_{\rm src}\) joined into the covering family. Its output inventory supplies the reserve as in IX.4. Actual windings are left untouched and any missing bulk extractions receive their opposite winding correction, as in X.5. The total \(1+\sum_X a_X\) for the single mark is \(c_j\). The two isolated estimates and (XVI.4) give (XVI.3). Substitution divides coefficients by at most \(|c_j|^{-2}\) when \(|c_j|\le1\), uniformly \(1+o_H(1)\). The previous fixed factors and the \(C/L\) gain therefore renew the regular cap, and the inventory reserve renews the gas cap, by the stated order of choices. This proves the step.

## XVI.3 Endpoint

Set \(c_*=\prod_{j=1}^N c_j\), with \(|c_*|\ge e^{-N}\) by (XVI.3) at large \(H\). For the endpoint comparison use the ordinary representation of XI.2 at the same \(b_0\). The proof of (D.2) applies to it also, since the exponent bounds are weaker than a constant per hit and the integrated law is identical. By (XI.7) and VI the regular exponent difference at degree zero is bounded by \(C_H V\rho^N\) on volume \(V=(m')^2\). In (D.7) use the coefficient norm on the changed gas, with no sources in the base. The proof goes through unchanged, since the terminal complete base sum in (D.6) is a positive scalar and every other use of a weight was by the triangle inequality and the product bound. The exponent on the right of (D.7) is at most
\[
                       C_H V\rho^N+2w_0 .
\]
In fact every additional label has a complete-support hit at one of the two marks. The zeroth-order differences have the comparison estimate of XI. The sum of additional regular exponent terms in (XVI.2) beyond the two leading terms is bounded by \(2H^{-1/10}\) on the whole field domain, by the source anchor bound and the masks. The exponential of the two leading terms has bounded coefficient norm. Multiplying out, using (D.7) and dividing by the zeroth-order ratio \(1+O_H(V\rho^N)\), the coefficient for the two marks after the successive normalizations differs from
\(\mathbb E_\mu[V^z_{i_1}V^z_{i_2}]\)
by at most \(C(H^{-1/10}+w_0)+O_H(V\rho^N)\). Here \(\mu\) is the observed ordinary law, and \(V\) in the expectation denotes the field. No source comparison over the full history was required.

For this law, \(\mathbb E_\mu\sum_e Y_e\le C_L V\log H\) by (D.2). For instance the expectation of \(\exp(\sum Y_e)\) is at most \(e^{C_L V\log H}\) by the stated normalization bounds. By translation invariance and the direct linear branch in (IV.2) this gives
\[
       \mathbb E_\mu |d_e V|\le t_0+C_L\log H/(H t_0).
\]
Rotational symmetry gives \(\mathbb E_\mu[(V^z_{i_1})^2]=1/3\). Along the path of length at most \(2d\) the total expected chord is \(o_H(1)\) since \(d=O_L(R_0)\). Thus the indicated expectation is within \(o_H(1)\) of \(1/3\), uniformly in the period. First choose \(H\), then take \(N\) sufficiently large for the above errors. Undoing the two source normalizations multiplies by \(c_*^2\), proving (XVI.1).

