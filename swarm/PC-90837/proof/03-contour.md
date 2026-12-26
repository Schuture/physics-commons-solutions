# III. A contour with a uniform cost for large gradients

**Proved.** Here we construct a real integration cycle in the complexified product on which the leading quadratic form is (II.5), up to exponentially small range errors, and prove a localized real-part estimate. An estimate on the unchanged contour would give too little stiffness in the time direction.

Fix \(\tau_0>0\) sufficiently small for Section II. Throughout this section write \(\tau_0\) for the point of evaluation of the operators. The bounds and the fixed cutoffs can be chosen uniformly on a sufficiently small closed interval about this point in \((0,\infty)\), by II.1 and II.4. Thus when varying \(\tau=\tau_0+O(1/b_*)\) in V we evaluate the operators at the varying \(\tau\) with the cutoffs fixed. The resulting change of the leading action can be put in the order-one terms there. Constants in this section may depend on the chosen interval. In particular a small constant may be chosen after fixing the lower bound in (II.3).

## III.1 Construction and estimates on derivatives

Put \(T=WP\) with \(P,W\) as in (II.4)–(II.5), acting on each ambient component. It has zero row sums, is odd in time displacement, has exponentially decreasing entries, and \(\|T\|_{2\to2}<1\). In this section \(T^{[a]}\) means restriction to displacements of maximum norm at most \(a\), done before folding on a torus. It still has zero row sums. The interaction range \(a\) is taken sufficiently large. All estimates are uniform in such \(a\), also for the periodized operators. We will take \(a\) growing like the cube of the logarithm of the coupling \(b_*\).

We require a smooth scalar cutoff \(\chi_i\in[0,1]\), the same rule at every site, invariant under rotations and coordinate reflections. For every large fixed radius \(D_0\), small \(\delta>0\), and arbitrarily small \(\eta>0\), we can arrange the following properties.

1. It reads a fixed finite ball. It is one if the gradients there are sufficiently small. Wherever it is nonzero all gradients at distance at most \(D_0\) have size below \(\delta\).
2. Neighbors have cutoff values differing by at most \(C\eta\).
3. \(\sup_{\chi_i\ne0}|(T^{[a]}q)_i|\le C\delta+C e^{-cD_0}\), and the derivative matrix with rows \((T^{[a]}q)_i\,d\chi_i\) has operator norm at most \(C\eta\).

Here the last two constants are independent of \(\eta,\delta,D_0\). To verify the assertions choose a small exponential rate \(\rho>0\), less than one fourth the off-diagonal decay rate of \(T\), and form
\[
 f_i=\epsilon+\sum_{e:\,d(i,e)\le D_1}e^{-\rho d(i,e)}r_e^2 .
\]
We use lattice distance to the nearer endpoint and periodize the sum. Take \(\chi_i\) a smooth function of \(\log f_i\), equal to zero for \(f_i\ge e^{-\rho D_0}\delta^2\), equal to one below a smaller threshold, of derivative bounded by \(\eta\) in the log variable. Choose \(\epsilon\) less than half the latter threshold and then \(D_1\) so large that all omitted tails, also after shifting one site, are at most \(\epsilon\). The ratios of neighboring \(f_i\)'s are then bounded by fixed constants. Telescoping differences of spins along shortest paths and summing exponentially decreasing kernels shows \(|(T^{[a]}q)_i|\le C\sqrt{f_i}\). Indeed a chord on a path inside the window is bounded by \(e^{\rho d/2}\sqrt{f_i}\), and the outer tail is bounded by \(C\sqrt\epsilon\). Further, \(|\partial_{q_j} f_i|\le C\sqrt{f_i}e^{-\rho d(i,j)/2}\), summing images in the periodic case. Thus the last derivative matrix has row and column sums at most \(C\eta\), as asserted. The estimate in 3 on the support follows by the same path bound in the inner ball.

Use the contour of I.1 with
\[
 V_i=-\chi_i\,q_i\times(T^{[a]}q)_i.                         \tag{III.1}
\]
The smallness and vanishing requirements of I.3 hold. At an aligned field the tangent of \(q^c\) is \(1-iJ_0 T^{[a]}\). The tangent operator of \(V\), using ambient projections on the input and output, has norm at most
\[
 \|T\|+C(e^{-ca}+\eta+\delta+e^{-cD_0}).
\]
This follows by differentiating the three factors of (III.1) and using the preceding estimates. Choose the parameters in the order needed to leave a strict margin below one.

To measure the Jacobian without choosing frames, identify the new tangent plane with the old by the inverse of the complex rotation
\(\exp(i[(q_i\times V_i)\times])\), where \([a\times]\) denotes cross product by \(a\). This sends the complex point back to \(q_i\) after inversion and has determinant one in the ambient space. Extend the pulled-back differential on tangents by the identity on each real normal. It has the form \(1+E\), where
\[
 E=i\Pi\,dV\,\Pi+O(\|V\|_\infty(1+\|dV\|)),\qquad
 \Pi_i=1-q_iq_i^T .
\]
This follows by differentiating the formula for \(q_i^c\) and applying the inverse rotation, whose deviation from the identity is \(O(|V_i|)\). Thus \(\|E\|_{2\to2}\le\theta<1\) uniformly. The area Jacobian equals \(\det(1+E)\), since the complex rotation transports the area form and the extension on the normal contributes one.

## III.2 Locality of the Jacobian

We describe the locality in some detail because the logarithm of the determinant is extensive. A local expression will be indexed by an anchor and a record of length \(u\ge1\). Its spin arguments and all tests lie in a connected union of balls along a walk. The sum of the lengths of the walk and the radii used as additional reads is at most \(C u\), counting repetitions. A segment of length \(r\) thickened by a ball of radius \(a_1\) can be recorded at cost \(C(r+a_1+1)\). The thicknesses here are at most \(C(a+1)\). In particular the number of spin arguments is at most \(C(1+u)^2\), and on a mesh of side \(R\ge a\) the walk and its thickening have a connected cover by \(C(1+u/R)\) mesh balls, with a fixed enlargement. For a sequence of disks of varying radii \(\le C(a+1)\) along the walk, cover the entire walk by mesh balls and enlarge them by the fixed multiple. We use an exponential bound on the sum of suprema at an anchor with factor \(e^{c u}\). By reducing \(c\) this also controls the sum at a specified site of the suprema of all terms reading it. The same convention is used on tori, with lifted paths. A term failing the bulk formula because of a period is charged at least a constant times the shortest period in its length.

The logarithm \(\operatorname{Tr}\log(1+E)\) is such a sum, with uniform bounds through any fixed number of derivatives, in smooth ambient charts. To see this, the entries of \(E\) decrease exponentially in the distance by the construction, with constants that can now depend on the fixed cutoff. The same estimates hold when \(T^{[a]}\) is replaced by \(T^{[p]}\), \(p_0\le p\le a\), for a large fixed \(p_0\). The changes on increasing \(p\) by one have exponentially weighted row and column sums \(O(e^{-cp})\), also with the stated derivatives. This follows from (III.1) and the fixed range of \(\chi\). The operator norm bound \(\theta<1\) applies simultaneously. Conjugating by the diagonal weight \(\exp(\lambda d(i,\cdot))\) changes the operator norm by at most \(C|\lambda|\) for small real \(\lambda\), by the row and column bounds. Hence the entries of the \(k\)-th power have the uniform bound \(\theta_1^k e^{-c d(i,j)}\), \(\theta<\theta_1<1\). Telescoping one power yields the same bound with \(Ck\theta_1^{k-1}e^{-cp}\) in place of \(\theta_1^k\) for a range difference. The estimates can be made on the lifted lattice with periodic arguments, then folded. The tilted estimate on the lifted lattice uses bounded truncations of the distance and passage to the limit.

Choose \(k_0\) fixed and large. Split each trace power into successive blocks of \(k_0\) and one shorter block. In each matrix entry of such a block telescope the range \(p\) from \(p_0\) up to \(a\). That entry reads a ball of radius at most \(C k_0(p+D_1+1)\) and connects its endpoints. The sum over the next position and range of the suprema of the full-block entries, still with a sufficiently small exponential price in the displacement and read radius, is below \(1/2\). Indeed first choose \(k_0\) using the preceding geometric bound without the price and then the price small. Differentiating at most a fixed number of blocks costs a fixed polynomial in the number of blocks and finite constants on the differentiated ones. For derivatives of a range difference use the differentiated telescoping formula. The series for \(\log(1+E)\) is therefore absolutely summable in the asserted local norm after summing over all block paths. Closing at an image different from the starting point has the claimed period price. In particular an entrywise smallness assumption on \(E\) is unnecessary.

The other terms of the deformed action have the same exponential locality. For the heat expansion, at order \(r\) in II.1 thicken the spatial interval by the range read by (III.1), telescoping that range in \(p\) as above. A difference costs \(C^r e^{-cp}\) including derivatives on the regular domains, by (II.1) and the range difference of \(T^{[p]}\). At bad vertical links both deformations are zero. The scalar logarithms on good links use the continuation from \(V=0\). On bad links the only needed bound for the logarithm is the bound on its real part and a bounded choice of argument. Plaquette phases have fixed range. This proves the locality assertions with \(u\) proportional to the interval length plus the range. In particular the only angle dependence comes from actual bad links. At configurations sufficiently near alignment on the recorded graph the formulas are analytic, and the cutoff is constant. The statements about derivatives on this domain include arbitrary fixed finite derivatives with respect to independent spins on the graph. Polynomial factors in the number of arguments can be absorbed by decreasing the exponent.

There is also a bulk expansion of the aligned Taylor coefficients with \(T\) untruncated. They differ from those with \(T^{[a]}\) by \(O(e^{-ca})\) in exponential moment norms with a smaller exponent. This follows by summing the same range differences past \(a\). In this assertion only Taylor coefficients with a fixed number of spin positions are retained, so their records can be shortest paths to those positions. The symmetries in II.2 persist. In particular reversal of time or translation by one interchanges the complex conjugate contours since \(T\) is odd under either operation. Spatial reflection through a site preserves \(T\).

## III.3 Local real-part bound

We state the version used in the initialization. In the leading action at \(\tau_0\) remove constants at alignment term by term. Retain bulk terms of length at most \(a_2\), with \(a_2\) a fixed multiple of \(a\) or \(a\) itself. Denote these terms by \(A_i\), summing all terms anchored at \(i\). The tails are kept separately in the exact density. Below \(R\) tends to infinity and \(a,a_2\) are comparable to \(\sqrt R\). The radius \(R\) controls the weights. Write \(a_{\min}=\min(a,a_2)\). Work on periods longer than a sufficiently large fixed multiple of \(R\). For \(0\le\lambda_i\le1\) with nearest-neighbor differences at most \(C_*/R\), let \(U\) be the \(C R\)-neighborhood of its support, \(C\) sufficiently large. For any prescribed small \(\varepsilon>0\) the fixed contour parameters can be chosen so that, for large \(R\),
\[
 \sum_i\lambda_i\Re A_i
 \ \ge\ c\sum_{i,\mu}\lambda_i |q_{i+\hat\mu}-q_i|^2
       -\varepsilon\sum_{e\subset U}r_e^2
       -C e^{-c'a_{\min}}|\operatorname{supp}\lambda|.               \tag{III.2}
\]
The positive constant \(c\) can be fixed using (II.3) before \(\varepsilon\) is specified. The application uses just these truncated bounds. Tails past \(a_{\min}\) have the displayed exponential price by III.2, and a fixed number of spatial convolutions with displacements cut at a fixed multiple of \(R\) have even smaller tails.

Here is a verification. Use \(G_U=\sum_{e\subset U}r_e^2\). The following bookkeeping facts will be useful.

* For a fixed exponentially decreasing convolution acting on differences, summing its squared outputs over a set is bounded by \(C G_U\) with an exponentially small volume error for displacements exceeding \(c_3 R\). This is Cauchy–Schwarz with the summable kernel. A zero-sum operator on spins is handled by writing \(q_y-q_x\) as a sum on a shortest path. Polynomial losses in path lengths preserve exponential decrease.
* Moving \(\lambda\) across a local quadratic expression of this type costs \(O(C_*/R)G_U\), plus the same tail. For square roots of \(\lambda\) the cost is \(O((C_*/R)^{1/2})G_U\). This uses \(|\lambda_i-\lambda_j|\le C_*d(i,j)/R\) and the path estimate. All nonnegative sums with kernels of finite exponential moments obey these rules. With finitely many operator products one may truncate each displacement at a small multiple of \(R\) and increase \(U\) once. For the commutator with \(\chi\) the bound is \(C\eta\) by III.1.

Use first (II.3) with the weights. Each negative remainder there is bounded by the displayed local sums over its footprint, so moving weights to the edges costs \(O(C_*/R)G_U\). This gives (III.2) at \(V=0\) with an arbitrarily small loss. Now put
\[
 Y_i=q_i\times(Pq)_i .
\]
The change of the weighted real action from the deformation is
\[
 -\sum_i\lambda_i Y_i\cdot V_i
 -\tfrac12\sum_i\lambda_i V_i\cdot(DV)_i
 +{\cal E},\qquad
 |{\cal E}|\le\varepsilon_1 G_U+
                 C e^{-c'a_{\min}}|\operatorname{supp}\lambda|.      \tag{III.3}
\]
Here \(\varepsilon_1\) can be arbitrarily small. We detail the local Taylor argument behind (III.3).

For these estimates truncate the **undeformed** leading expansion first to range \(d_0\), a sufficiently large fixed number. Removed terms of range \(>d_0\) have local real and imaginary variations in the sum bounded by \(C e^{-c d_0}G_U\) plus the volume tail. Indeed an order-\(r\) interaction is bounded by \(C_1(C_2\tau_0)^r\). Near alignment its variation under the deformation is at most this majorant times a polynomial in \(r\) times the sum of \(r_e^2+|V_y|^2\) on its footprint. This follows by Taylor at common alignment and the vanishing first derivative. If the chart condition fails the same estimate follows from boundedness and the path inequality, including at an angle variable. The estimates on \(V\) follow from the zero row sum bound. Taking a short record cutoff after telescoping the range of \(T\) makes only the \(O(e^{-c'a_{\min}})\) per-site error in (III.3).

For ranges at most \(d_0\) a term is unchanged if all its \(V\)'s vanish. Otherwise \(D_0\) and \(\delta\) can be chosen so that every spin it reads is in a common arbitrarily small chart. This uses \(D_0\gg d_0\). In that chart the real part of the change through degree two is the cross term of the imaginary Hessian with sign minus and the square of the real Hessian with sign minus one half, evaluated on the first-order imaginary tilt. Indeed the total action there is the holomorphic continuation of the real-parameter formula in spin coordinates. One can verify this locally in (I.4). The normalized rank-one transition matrices are the continued normalized dyads. The only frame factors occur in the vertical overlaps. In a common chart replacing the real-frame times deformation convention by analytic frames introduces differences of endpoint logarithms that cancel around each vertical circle. Equivalently use the continued plaquette holonomies obtained by taking the four directed overlaps divided by the square roots of the corresponding two-projector traces. The extra horizontal factors cancel in the full sum, and the vertical normalization is the logarithm of that square root. In a weighted sum the endpoint or plaquette redistribution must be controlled. We spell out a frame-independent way to do so.

For a vertical edge \(i\to j\), compare its deformed scalar with the real scalar in the frames of (I.3), with no angle variable on the small chart. Its logarithmic change is
\[
 \log\frac{\langle h_j,D_j^{-1} D_i h_i\rangle}
                {\langle h_j,h_i\rangle}.
\]
This expression is rotation invariant as a function of its endpoint pairs \((q,V)\). There is an explicit check of its contribution. Let \(a_i=q_i\times V_i,\ a_j=q_j\times V_j\), and let \(h=|q_i-q_j|+|V_i|+|V_j|\) in this paragraph. The real part of that logarithm times \(-4\) is
\[
 -s_x (a_i+a_j)\cdot(q_j-q_i)-\tfrac12 |V_j-V_i|^2+O(h^3).
\]
Indeed the normalized matrix element of \(\boldsymbol\sigma\) between the two spinors is
\((s_x(q_i+q_j)+i q_i\times q_j)/(1+q_i\cdot q_j)\), by taking a trace with the two projectors. The linear matrix term in \(D_j^{-1}D_i\) is \((a_i-a_j)\cdot\boldsymbol\sigma/2\). Its normalized expectation is \(O(h^2)\), with real part \((a_i+a_j)\cdot(q_j-q_i)/4\) times \(s_x\) to the indicated order. The quadratic scalar is \(|a_i-a_j|^2/8\), differing from \(|V_i-V_j|^2/8\) by \(O(h^3)\). The remaining quadratic term is imaginary times a real linear combination of Pauli matrices, contributing \(O(h^3)\) to the real part. The mixed terms collected at \(V_i\) thus give \(-V_i\cdot[q_i\times s_x(T_--T_+)q]_i\), as required for the zero-time part of (II.4). Moving a weight by one site costs a local sum of squares times \(C_*/R\).

The heat terms separately have vanishing first derivatives at alignment. Thus all changes can be expanded in endpoint differences and \(V\), with no unconstrained one-field term. On summing the quadratic coefficients the mixed derivative is the derivative of the full original action multiplied by \(i\) in the tilt slot, and the pure tilt Hessian is its negative. This follows by the projector identity of I.1 with independent tangent tilts, and the vanishing first derivative of the original action. These coefficient identities hold separately for the finite range truncation of the heat terms, since those terms are normalized and independent of frames. The vertical overlaps use the full vertical circle, with their phases as in I.2.

More explicitly, collect each mixed term at the site \(i\) of its tilt \(V_i\), moving its weight there. In the tangent plane at \(q_i\) the other arguments may be taken to be \(\Pi_i(q_j-q_i)\). The errors from changing chart centers or replacing tangent projections in the pure tilt pairs are bounded by \(C(d_0)\) times the maximum local deviation times the sum of local squares. This follows by Taylor to degree two in a compact family of rotated charts. Equivariance under the tangent rotations means the two bilinear forms are the dot product and \(q_i\cdot(u\times v)\). Their summed coefficients are exactly the Hessian coefficients just computed at a common north pole, now rotated to \(q_i\). Formula (II.4) gives \(Y_i\) for the imaginary mixed coefficient and \(D\) for the pure real one. Restoring the discarded Hessian coefficients costs \(C e^{-c d_0}G_U\) by zero sums and exponential moments. Weight changes at the fixed range cost \(C(d_0)C_*G_U/R\). The third and higher remainders have the same small factor of maximum local deviation. This proves (III.3) by choosing \(d_0\) first, then \(D_0,\delta\), and then \(R\). No smallness of a logarithm on a large plaquette has been used.

Finally let \(C_W=W^{1/2}\), which has an exponentially decreasing real kernel. In the two terms of (III.3) \(V\) can be replaced by \(-\chi W Y\) with arbitrary small error of the indicated type. Indeed the difference, apart from truncation, is
\[
 -\chi_i\sum_j W_{ij}(q_i-q_j)\times(Pq)_j.
\]
On its support the first factor in the cross product is at most \(C d(i,j)\delta\) to distance \(D_0\) and bounded by two thereafter. Apply the summation bounds above. Truncation contributes \(O(e^{-ca})\) per site. The choices of the cutoff radius \(D_1\) and the smoothing parameters are fixed before increasing \(a,a_2,R\), even if \(D_1\) must be very large. Transport the weight, commute \(C_W\) past \(\chi\), and use \(\|D^{1/2} C_W\|\le1\). The two terms in (III.3) together are bounded below, up to the arbitrarily small errors, by
\[
 \sum_i \chi_i |(C_W\sqrt{\lambda}\,Y)_i|^2
 -\tfrac12\|\chi C_W\sqrt{\lambda}\,Y\|_2^2\ \ge\ 0 .
\]
For the second term one first moves the weight into both factors of \(V\), then uses \(\sqrt\lambda V=-C_W\chi C_W\sqrt\lambda\,Y\) up to the same commutators. The square root of \(D\) is used only in the operator norm inequality. The small parameter in the cutoff slope can be chosen after \(D_0,\delta\). Combining these estimates proves (III.2).

## III.4 Symmetries of labeled terms

We detail why the symmetries used below apply before summing a whole torus. Under a proper spin rotation the pair \((q_i,V_i)\) rotates, hence all projector contractions are invariant. Under spin inversion the pair changes to \((-q_i,V_i)\). Under a one-site spatial translation or a time reflection the shift changes sign after transporting the indices, since \(T^{[a]}\) is staggered and time-odd. Reflection of the spatial variable about a site preserves it. The cutoffs have all the corresponding scalar symmetries. Thus under inversion or a one-site translation the matrices \(D\) are replaced, at the transported indices, by \(D^{-1}\), and the physical spinors are time-reversed up to phases. The single-spin antiunitary in I.1 changes \(D\) to \(D^{-1}\). The phases cancel in \(A_i\), because the real-frame overlap phase was removed. Conjugate the independent angles in I.3 along with these transformations. Normalized matrices are thereby conjugated by the antiunitary and the logarithms in I.4 are conjugated. Under time reflection the vertical endpoints interchange and \(D\) changes to \(D^{-1}\). Thus \(A_i\) is sent to its adjoint, and the same holds for the normalized matrix after conjugating its angle. The order of the letters of a heat word can be reversed in this case, preserving its connected support. The real swap words are unchanged under simultaneous antiunitary conjugation. Consequently each connected-support coefficient obeys the required covariance, including after taking the expansion in \(1/n\). The spatial site reflection gives ordinary equality. For the plaquette, reversal of an axis reverses the orientation. Only in the spatial reversal is there also a parity change at the base of the reversed plaquette. Branches in I.4 have the required conjugations wherever the corresponding indicator is nonzero.

The determinant terms have the same transformations. The map \(q\mapsto q^c\) changes to minus its conjugate under spin inversion, and to the conjugate after transporting the indices in a one-site translation or time reflection. In the tangent identifications of III.1 the differential and the normal extension transform by conjugation with the real index and spin maps, with complex conjugation as just specified. This also follows by differentiating the defining \(\cosh,\sinh\) formulas and using the inverse complex rotation. Thus the traced matrix products, including each range difference, have the symmetry on transporting the entire record. In particular all the real local terms have period one in space, and the imaginary ones are staggered on the regular domain, even after the finite-range changes. We may keep the full finite orbits of reflected paths, or split a coefficient equally among its possible reflected assignments using the same complete graph. No averaging of unequal exponential weights on different global contours is involved.
