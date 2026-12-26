# V. Initialization and the staggered triangle identity

**Proved.** The assertion is a representation of the whole integrand including its exceptional configurations. We use a real scalar lift (IV.1) for \(K_{\tau_0}\) as constructed in Section VI. No high-spin approximation of the partition function in a growing volume is made.

Fix bounded real \(z,\ b_*-b\) and take
\[
 \tau=\tau_0+z/b_*,\qquad \tau_0=1/(2M).
\]
Use the contour prescription of Section III at the actual \(\tau\) in this compact interval about \(\tau_0\), with its cutoffs chosen once, and range \(a=r\) of IV.1. All estimates there are uniform on the interval. A fixed number of derivatives of the kernels with respect to \(\tau\) obey the same exponential bounds by differentiation on a smaller strip. For the Jacobian this also follows by differentiating the summable block paths in III.2. Use the representation (IV.7) for the angle-integrated density, including \((n+1)^{\ell w}\). The initial coefficient \(P_4\) can be chosen independent of \(S,b,z\). For a fixed real vector \(a_{\rm uv}\) independent of these parameters,
\[
 a=(b_*-b)(1,1)+z(2M,-2M)+a_{\rm uv}+o(1).                   \tag{V.1}
\]
The error is uniform on each bounded parameter set as \(b_*\to\infty\), and all bulk rules are continuous in \(b,z\) with fixed geometric thresholds. This includes the covering weights in the norm (IV.9). In (V.1) \((2M,-2M)\) is the derivative of the two coefficients in (II.7) in the units of IV.3.

## V.1 Local subtraction of quadratic terms

Subtract the constant at alignment of every bulk term in the negative logarithm. All these constants are included in \(v\). By II.1 and III.2 the result has the form
\[
 b_* A_{\tau_0}+z\,\partial_\tau A_{\tau_0}+G_{\tau_0}
                     +O_{\rm loc}(b_*^{-1}),                 \tag{V.2}
\]
where \(A\) is the leading deformed action, and \(G\) includes the negative log Jacobian. Use the range \(r\) in both. Here \(O_{\rm loc}\) denotes the exponentially summable record estimate of III.2, including the values everywhere and the fixed-order derivative estimates on regular charts. Taylor in \(\tau\) is valid also at exceptional inputs. Indeed the choices of angles and of bad vertical links are independent of \(\tau\), the scalar logarithm at a bad vertical link does not change, and the normalized heat factors have the bounds of II.1. The plaquette arguments are independent of \(\tau\). Values of the leading action at a completely aligned field are understood with no auxiliary angles. Winding corrections including missing constants retain their exponential record price. In particular the \(O_{\rm loc}\) in (V.2) does not denote a volume-uniform error on the trace.

We explain a needed point about localizing the quadratic form. Knowing the Hessian of the **sum** on closed tori does not in general permit treating the density as a real kinetic energy plus terms starting at fourth order on each small chart. An oriented area contribution can be invisible to the periodic Hessian. In the present case it is essential that the area coefficients are staggered.

Take the Taylor coefficients of \(A_{\tau_0}\) at alignment. They may first be taken on the infinite lattice with the full \(T\) and then used in the finite range prescription. The errors are exponentially small in \(r\), by III.2. For exactness with arbitrary inputs use only the quadratic coefficients of terms with length at most \(r\) in the following subtraction. This changes the complete bulk quadratic coefficients by \(O(e^{-cr})\) with a smaller exponential weight. Enforce the symmetries on the terms by averaging the lifted lists over reflections and the two translation parities, with conjugations where appropriate. This only requires equality of the sums on the regular charts. Alternatively use the natural centered assignment of the interval, row, plaquette and trace rules. Bounded branch choices far from alignment are kept on each original support. The real part is single-valued.

In relative coordinates at a local anchor \(o\), the real quadratic Taylor form is a sum of dot products. Represent each by the corresponding linear combination of squared chords, using
\[
 (q_i-q_o)\cdot(q_j-q_o)=
       \tfrac12(|q_i-q_o|^2+|q_j-q_o|^2-|q_i-q_j|^2).
\]
The imaginary quadratic form is a sum of oriented area terms. These assertions use inversion of spins acting by conjugation, and invariance under proper rotations. At a fixed pole the first symmetry, composed with a proper rotation, acts on the tangent plane by a reflection. A quadratic tensor even under this reflection is a metric contraction and an odd tensor is an area contraction. Represent each area term by
\[
 [o i j](q)= q_o\cdot(q_i\times q_j).
\]
All the replacements agree through degree three since tangent inversion is a proper rotation. Denote their sum on a term by \(Q_X\). The local remainder \(A_X-Q_X\) thus starts at degree four. These are exact subtractions of globally defined polynomials, including off the regular charts.

The sum of the **real** chord terms is
\[
 \tfrac12\sum_e |(Xq)_e|^2
\]
up to a sum of chord terms of exponentially small coefficient norm \(O(e^{-cr})\). Here the notation for the row includes both channels of (IV.1). Indeed the coefficients of distinct unordered pairs in a chord sum are read off from the off-diagonal Hessian at alignment. Both expressions have the same Hessian by (II.6) up to the range error just described. This reasoning applies componentwise on the lifted lattice, with the winding costs for the finite torus. To express the rows of \(|Xq|^2\) in chords, use that each linear row has sum zero. The expansion has exponentially summable coefficients with all fixed displacement moments. Thus, if the original anchors carry weights \(\lambda\) as in (III.2), replacing the weighted chord sum by the similarly weighted row sum costs at most
\[
 C R^{-1}\sum_{e\subset U} r_e^2+
 C e^{-cr}|\operatorname{supp}\lambda| ,                     \tag{V.3}
\]
where \(R\) is the mesh scale of IV.1, \(r=\sqrt R\), and \(U\) can be enlarged by a fixed multiple of \(R\). To verify this, move the weights from the original anchors to one endpoint of each pair and back to the row anchors. Each move costs the Lipschitz constant times the displacement. Bound the squared pair chord by path length times the sum of edge squares on that path and use the exponential moments. Displacements beyond the neighborhood have the volume tail shown.

For the **imaginary** terms form the oriented two-chain \(C\) of their coefficients with real weights. This is a locally summable chain on the full simplex of lattice vertices. A term of degree two in the expansion of \([o i j]\) at a common pole is the sum of the oriented forms on the edges of its boundary \([i j]-[o j]+[o i]\). Thus \(\partial C\) is exactly the area coefficient array of the total quadratic form, exponentially small in \(r\) with exponential displacement moments by (II.6). Let \(U_x\) be the translation by one lattice site in space. We have \(U_x C=-C\). Define the prism on ordered simplices by
\[
 P[v_0,\ldots,v_k]=
 \sum_{j=0}^k(-1)^j[v_0,\ldots,v_j,U_xv_j,\ldots,U_xv_k].
\]
Order the lifted vertices lexicographically before applying the formula, with the orientation sign. The order is translation invariant, so this prescription descends after summation to periodic fields. Repeated vertices give zero. Expanding the alternating boundaries cancels internal faces in pairs and gives \(\partial P+P\partial=U_x-1\). Consequently
\[
 C=-\tfrac12\partial PC-\tfrac12 P\partial C .                \tag{V.4}
\]
The second term is exponentially small in the same coefficient sense. Each tetrahedron in the first term contributes, up to its coefficient,
\[
 (q_j-q_i)\cdot((q_k-q_i)\times(q_l-q_i)).
\]
It starts at order four because the three linear terms lie in a two-dimensional tangent plane. The prism enlarges a path by at most a fixed multiple plus one step. This proves a **local fourth-order** replacement for the imaginary part of the leading quadratic subtraction, valid on the whole configuration space. Bulk identities can be folded termwise since the sums with one marked vertex converge absolutely. If needed average the prism construction with its reflected version for spatial reflection covariance. This is one place where a zero integrated Hessian alone would be insufficient.

## V.2 Taylor labels

Take out \(b\) times the *unclipped* quadratic row energy with the prescribed lift at \(\tau_0\). For now truncate the rows at \(r\) as in (IV.2), assigning the exponentially small tails to local terms. The factor \(b_*-b\) times the unclipped energy is an order-one interaction. Equations (V.2)–(V.4) leave, in addition to this energy,

1. terms of size \(b_*\) locally starting in degree four, including the tetrahedral terms,
2. order-one local terms vanishing at alignment,
3. a local \(O(b_*^{-1})\) list vanishing at alignment and \(O(b_* e^{-cr})\) tails with a smaller record exponent.

A term with a bad-link angle is evaluated only where the corresponding choice of bad link is made. The good-chart formula has no such angle. On a short graph with all edges \(<4t\) every point is in the common small chart of its anchor, since \(R^D t\to0\) for every fixed \(D\). Extract the quartic Taylor coefficients of the first list with \(b_*\) replaced by \(b\), using their untruncated bulk versions, and the quadratic coefficients of the second. The difference from replacing \(b_*\) by \(b\) in the quartic coefficients is of size \(O_L(1)\) times a quartic and is retained. An exponential moment of the coefficients in (IV.4) follows directly from III.2 and the finite number of arguments in each derivative. To be precise, record each original term's Taylor tensor on paths to its arguments. For the untruncated tensor subtract the truncated version at the **same sites**. Its change and all positional moments are \(O(e^{-cr})\). Restore the difference in the regular list on the common stronger mask and with the off-mask correction of IV.4. This gives a fixed \(P_4\), independent of \(b,z,S\).

Use the small-graph mask on these regular formulas. Terms of record length exceeding \(r\) can be kept as errors on their own masks without Taylor expansion, with their formal Taylor contributions restored and subtracted using the same convention. On those masks the bounds on individual analytic link and plaquette formulas, or the bounded smooth Jacobian derivatives in III.2, suffice even if there is no common chart of the whole graph. For the short Taylor remainders, with up to eight normalized derivatives, the costs are bounded by
\[
 C_L\,{\rm poly}(R,p)\big(b t^6+t^4+b^{-1}t^2+b e^{-cr}\big)
 =o(g^3).
\]
In this inequality the harmless powers of \(p\) and \(R\) are fixed. Taylor expansion through degree five is available for the first list, and through degree three for the second. For derivatives beyond the Taylor order use the actual derivative bounds and the scale \(t\) on each direction. Odd jets vanish by the stabilizer rotation. All changes of masks between the displayed formulas are supported at bad edges. The same smallness bound holds in (IV.3) by the record estimates including the \(C(1+u/R)\) cover. Normalize the constant and affine Hessian of each nonwinding regular error by sending them to \(v\) and \(a\). By (IV.5) the extraction costs at most \(C t^{-2}[f]_8\) for the affine coefficients, and hence a bounded multiplier for resetting the regular norm. A strengthened mask for (IV.6) keeps the subtraction on a common graph. The affine contribution from the errors tends to zero.

The total affine coefficients in the order-one list are computed using the Hessian for the derivative in (V.2). This is justified also for area terms as follows. For the real part, the affine Hessian per anchor of a translation-invariant sum is the second momentum jet of its scalar Hessian. This follows by the chord identity above, testing the field with slope \(U\), or expanding \(2-2\cos(k\cdot u)\) for each displacement \(u\). For the imaginary part the mixed affine term vanishes by spatial reflection at each anchor after orbit grouping, and pure-direction area terms are zero. Thus (II.7) gives the first two terms in (V.1). The last fixed vector is the aligned affine part of \(G_{\tau_0}\). The Jacobian is included here. All bounds are on common masks independent of \(b,z\), and the absolutely summable constructions give the stated continuity.

## V.3 The covering factor

We give the large-gradient estimate explicitly. In this paragraph a short term includes all its reads within distance \(C R\) of its anchor. Use short terms of record length at most a fixed multiple of \(r\), and truncate exponentially localized quadratic rows as above. The remaining long terms have hit sums at most \(C b e^{-c r}\) with any fixed mesh price after reducing the exponential range constant. Keep their off-mask differences as optional factors as explained at the end of this section. This convention also applies to period discrepancies. Include all short mask reads in the fixed balls of radius \(C R\).

For a given set of bad edges \(D=D(q)\), the off-mask contributions are the exact terms omitted from the regular exponent and the difference between the unclipped and clipped energies. In particular the direct real contribution from each bad edge to this difference is
\[
 b(c_0 r_e^2/2-d_0 t r_e)\ \ge\ (c_0/2-d_0)b r_e^2,
\]
and deleted square rows give nonnegative contributions. Weight this difference and the short omitted terms with their actual anchors. Group bad edges with intersecting sufficiently large \(C_1 R\) balls into components, using a radius greater than all the neighborhoods below. Support tests read only the corresponding balls, with fixed enlargement as necessary. For one component \(J\subset D\) we prove that the real negative log of its correction is at least
\[
                       c b\sum_{e\in J} r_e^2 .                 \tag{V.5}
\]
All estimates are uniform in bad-link angles. The order-one lists, shifts and compensation terms can cost \(C_L R^D |J|\) here, with a fixed exponent \(D\), by the hit bounds and cardinalities. Such a loss is negligible compared with \(bt^2|J|\asymp p^2|J|\) on choosing \(P_0\) sufficiently large. For the leading terms use their actual local differences \(A_X-Q_X\), with the tetrahedral replacements. Off a mask no Taylor approximation of those functions is used.

Call an edge large if \(r_e>u_*=b^{-1/3}\) and let \(J_*\) be this subset of \(J\). Define \(\lambda\) equal to one within \(C_2R\) of \(J_*\), decreasing linearly to zero at \(2C_2R\), with \(C_2\) exceeding all short read radii in mesh units. For an empty subset take \(\lambda=0\). On the part with weight \(1-\lambda\), all short omitted leading remainders read only chords at most \(u_*\). The Taylor bound costs \(C_L b\,{\rm poly}(R) u_*^4 |J|\), negligible by the same argument. The direct bad-edge square contribution with this weight is retained.

On the part with weight \(\lambda\), restore all short leading remainders, including the ones on good masks. The latter cost at most \(C_L b\,{\rm poly}(R)t^4|J|\). By (V.3) the sum of the real quadratic subtractions cancels the weighted unclipped energy, up to the error there and the bounded \(b_*-b\) shift. The tetrahedron terms are purely imaginary. Apply (III.2) to the resulting original deformed action, with neighborhood \(U\) contained in the ball union about \(J_*\). For the remaining negative of the weighted **clipped** energy, active rows and good direct terms cost at most \(C b t^2\) per site by (IV.2). At a bad edge use \(d_0 t r_e\le \epsilon_2 r_e^2+C_{\epsilon_2}t^2\). Here and in (III.2) take the small constants less than a fixed small fraction of both \(c_0/2-d_0\) and the positive constant in that estimate. All residual square losses on bad edges can then be absorbed in the combined positive terms with weights \(\lambda,1-\lambda\). Good edges in \(U\) cost at most a constant times \(b t^2 R^2 |J_*|\), which is \(o(bu_*^2|J_*|)\). This also pays for the active rows and the volume tails in (V.3) and (III.2). These costs vanish if \(J_*\) is empty. This proves (V.5). In this proof the direct-edge and weighted-anchor conventions can differ by a bounded displacement, costing only \(O(R^{-1})\) of the corresponding local square sum. The choice of \(c_0\) is made from the lift of the uncut symbol before choosing the small error in (III.2).

For explicit reassembly, use balls about each bad edge of fixed radius \(C_1 R\) larger than twice every required short read and assignment distance. Define a label for each connected set \(J\) of such balls with inventory \(J\), taking the product of the corrections assigned to it. A short off-mask term is assigned to the component of any bad edge that caused its omission. All its witnesses belong to that component and the choice can be made by equal splitting of the exponent. When evaluating a label test the actual bad status on the inner read neighborhoods, setting the weight to zero if a required bad edge there is absent from \(J\). Under a complete disjoint cover this test is automatic. The connected components of the balls for the whole \(D\) give the unique permitted decomposition. A support hit with \(|J|=k\) has at most \((C_L R^D)^k\) choices by tracing a spanning tree in the graph of nearby edges, and load \(O(k)\). Thus (V.5) gives the covering bound with a reserve \(e^{-cp^2 k}\) at any fixed mesh price. The selected long off-mask terms \(h\) from the beginning of this section are joined by the \(e^h-1\) procedure of IV.4, including their complete read paths and tests. Their hit sums are \(O(b e^{-cr})\) before imposing any bad-edge requirement. Each connected component of this operation has at least one of the short covering labels, hence retains the reserve needed for (IV.9). The independent auxiliary angles are integrated after joining all reads, retaining disjoint factorization. The whole argument is an equality of weights with an absolute bound, not a probability estimate under a complex measure.

This proves (IV.7)–(IV.9) and (V.1) at the quantum input. At the ordinary nearest-neighbor input \(K=d^*d\) one may take \(\ell_K=\sqrt{1-c_0}\,1\). Take the polynomial and remainder inputs to be zero. The ordinary Boltzmann weight has the exact covering construction just used, from the nonnegative removed square rows and direct bad-edge difference alone.

## V.4 Details on masks and parameter dependence

Here is one more precise ordering of the operations in V.2–3. It avoids taking an absolute smallness estimate on the change caused by omitting a short \(O(b)\) term where a spin chord is large.

* Before any masks let the energy be \(b E_{\rm unc}+\sum_X A_X^{\rm rem}\), apart from the scalar. Here \(E_{\rm unc}=\tfrac12\|X_s q\|^2\) with the truncated second channel, and the \(A_X^{\rm rem}\) use the exact polynomial subtractions of V.1, including their signs and coefficient tails. Keep all zero indicators separately. For the short terms retain the parent anchor of a quadratic subtraction so the weighted cancellation (V.3) applies. The real part of a replacement by tetrahedra is zero. The difference between the *full* coefficient of the short real chords and the coefficients of \(E_{\rm unc}\), with short chords grouped by endpoints, has exponential norm \(O(e^{-cr})\) after division by \(b\), apart from the displayed order-one shift. It is included as a tail. This follows by (V.1)–(V.3), (II.6) and the Taylor norm estimate in III.2.
* Use \(b E+\sum_X 1_X A_X^{\rm rem}\) as the preliminary regular exponent in negative-log units. The exact correction in the same units is \(b(E_{\rm unc}-E)+\sum_X(1-1_X)A_X^{\rm rem}\). For short records one may take the **entire** fixed \(C R\)-ball about their anchor, including the reflected reads and connecting paths, as mask graph. Its mesh price is fixed. The bound (V.5) is on these corrections **grouped** before exponentiation, with long tails kept separately. Thus a large individual term on \(1-1_X\) is never required to be small. At a point with an excluded vertical link or plaquette, the component's multiplier is just zero.
* Only now Taylor expand the masked terms for the canonical description. A monomial moved from one mask to another has its off-mask difference taken where at least one of the masks is on. Ensure both graphs include paths from its anchor to every argument. At a path of length \(l\), on either such mask every relative variable has norm \(\le l t\). Thus the change of a quartic or quadratic label, summed over a site hit and with the required price, is bounded by \(C_L\,{\rm poly}(R)(bt^4+t^2)\), tending to zero, by (IV.4). When moving the constant or affine subtraction use (X.8), or the identical estimate on the initial layer in its rectangular units. An unexpanded regular function can be moved to a stronger mask with the cost of its masked norm. All these corrections are supported at some bad edge and can be opened and joined to the existing inventory by IV.4. All terms longer than the short cutoff in the original expansion use the small bound \(C b e^{-cr}\) at a hit, **also off their masks**, before this Taylor operation. Mask graphs of coefficient tails in the subsequent canonical representation need only the paths to the actual arguments. Each difference between masks includes the union of the two graphs in the correction record. These rules also cover missing period terms by IVa.

The weight of a short inventory \(J\) is a bounded exponential times the indicators just described. At fixed \(S,H_N\), all predicates in that weight are independent of \(b,z\). In particular \(J_*\) was only used to **estimate** it. Differentiating its exponent in the parameters, away from the zero indicators, costs at most \(C_{L,S,H_N}|J|\) from bounded derivatives at a hit, with the real-part reserve intact. On a zero indicator the weight stays zero. Traced and angle terms obey the same continuity estimates as their unmasked coefficients because their branch tests are fixed, and the logarithms on the bad vertical edges are independent of the parameters. The convergence with spare prices just proved makes continuity valid in the summed supremum norms. This gives the input continuity needed in X.5 even though no continuity in the spin arguments of a covering label was required.

