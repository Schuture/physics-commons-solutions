# Upper bound on the thermal pressure

**Proved (written proof).** This part uses the finite systems and notation of [L1–L4](LOWER.md), the sums of [T1–T6](THERMAL.md), and [D1–D6](LOOPS.md). It proves (T22). All operators in the proof are finite matrices. In particular the high orders of a Taylor polynomial used below are fixed **after** fixing the powers in the cutoffs. We use neither a uniform analytic expansion in the thermodynamic limit nor a lower bound on the characteristic determinant at all values of the random field.

The idea is to compare the tilted field to a screened Gaussian in the hard transfers, using entropy. The Gaussian has operator norm estimates that apply to products with specified contractions subtracted. They are needed because a matrix which changes the energy scale can have a large norm in one direction between scales. Two triangular multiplications of determinant one remove those terms. The soft transfers, whose covariance would give too expensive an entropy metric, are treated by an independent expansion to third order in that field. Their law need not be Gaussian.

## P1. The coupling and the estimates to prove

Let \(\phi\) have the law \(\nu\) in L4 and let \(\gamma_w\) be as in T1. Both are supported on the same real subspace of field variables. We have
\[
 \log\mathbb E_{\gamma_w} e^R
   =\mathbb E_\nu R-{\rm Ent}(\nu\mid\gamma_w).
 \tag{P1}
\]
All integrals exist for each fixed system. The density of \(\nu\) relative to \(\gamma_v\) is a nonzero polynomial which is nonnegative, and \(x|\log x|\) is bounded near zero. The logarithm of the Gaussian density ratio is a quadratic plus a constant. Entropy means the integral of the logarithm of the probability density ratio under the first law.

We couple \(\phi=\eta+\xi+\psi\), with
\[
 \begin{gathered}
 \eta={\bf1}_{r<g^b}\phi,\qquad
 \xi\sim\gamma_{w_h}\ \text{ independent of }\eta,\qquad
 \psi\ \text{hard},\\
 \mathbb E\|\psi\|_{w_h^{-1}}^2\le 2\,{\rm Ent}(\nu\mid\gamma_w),
 \qquad
 \|\psi\|_2\lesssim g^{-.01}\|\psi\|_{w_h^{-1}} .
 \tag{P2}
 \end{gathered}
\]
The inverse in this norm is on the range, and the ordinary field norm is the \(L^2\) norm in L4. The second inequality follows from \(w_h\lesssim g^{1-2b}\), \(b=.51\).

Here is a proof of the coupling. Condition on the soft coordinates and transform the hard variables by \(w_h^{-1/2}\), so their reference is standard real Gaussian. Successively transport independent standard normals to the conditional scalar laws, given the previously transported coordinates, by increasing quantile maps \(T\). These laws have densities equal to nonnegative polynomials times Gaussian densities with possibly changed mean and variance, after normalization, by integrating the density for the other coordinates. For a standard normal \(X\), changing variables and integrating by parts gives the conditional one-coordinate entropy
\[
 \mathbb E[(T(X)^2-X^2)/2-\log T'(X)]
 = \tfrac12\mathbb E|T(X)-X|^2+\mathbb E[T'(X)-1-\log T'(X)] .
\]
Local absolute continuity of \(T\) follows because at each of the finitely many zeros of order \(j\) of the target density the inverse distribution function has derivative of order at most \(C|x-x_0|^{-j/(j+1)}\) in the probability coordinate. The tails of a polynomial times a Gaussian give at most linear growth for \(T\) by comparing logarithms of the two tail probabilities, so the boundary terms vanish. These facts also justify the formula by restriction to finite intervals avoiding the zeros and then passage to the limit. Sum conditional entropies by factoring the joint density into its successive conditional densities and use nonnegativity of the entropy of the soft marginal. This proves (P2). The reference inputs, transformed back, give \(\xi\). The coupling need not make \(\psi\) independent of either field.

In estimates below a **typical event** will have complement of probability \(O(g^A)\) for every fixed \(A>0\). All bounds denoted by \(C_z\) use at most a fixed power of \(z=1+|\log g|\). Its value and exponent may change. On a typical event we will prove
\[
 R(\phi)\le F(\xi,\eta)+\ell(\xi,\eta)[\psi]+
             C_z g^{.05}\|\psi\|_2^2+O(g^{10}), \tag{P3}
\]
where, for some fixed even \(M\) as in D1,
\[
 \begin{split}
 F(\xi,\eta)&=\sum_{j=0}^3\frac1{j!}R_M^{(j)}(\xi)[\eta^{\otimes j}]
                          +O({\cal V}g^3),\\
 \ell(\xi,\eta)[\psi]&=R_M'(\xi)[\psi]+R_M''(\xi)[\eta,\psi]
            + O(\sqrt{\cal V} g^{3/2})\|\psi\|_{w_h^{-1}}.
 \end{split} \tag{P4}
\]
The symbol \(F\) in this part is local to the determinant argument. Estimates for the linear form are uniform in hard directions on this event. In bounding the quadratic remainder we will use the typical bounds for the actual \(\psi\) of (P2).

To see that this suffices, all the polynomials displayed in (P4), including the dual norms of their gradients, have moments of each fixed order bounded by polynomials in \(1/g\). Indeed dimensions, ordinary matrix entries in the free resolvent, and all variances are polynomially bounded, and (L16) supplies the needed scalar moment bounds. The same is true of \(R^+\), since \(\log^+|\det(I+D)|\le\dim(D)\|D\|\). Thus omitted events in the upper estimate and in taking the means of the scalar polynomials cost \(O(g^{10})\) by Cauchy–Schwarz. In the linear estimates use the dual norm and (P2) directly. Odd \(j\) in the scalar mean vanish by the symmetry of \(\xi\) and its independence of \(\eta\). By (L16) the covariance bound of D1 applies to \(\eta\). Therefore (D2), (P2) and the elementary square inequality imply
\[
 \mathbb E_\nu R
 \le 2\operatorname{Tr} Gc-{\cal V}{\cal L}_4(w_h,w_h)/2+
       C{\cal V}g^3+\tfrac14\mathbb E\|\psi\|_{w_h^{-1}}^2 .
\]
For example use \(1/8\) of the squared displacement to pay for the linear terms, and \(C_z g^{.05-.02}<1/8\) for the quadratic remainder. Changing the trace of \(Gc\) from \(P_0\) to the full cutoff costs less than any power by (T3). Now (P1) proves (T22). It remains to prove (P3)–(P4).

## P2. Matrix estimates and the meaning of typical bounds

Use the square root \(J=G^{1/2}\) diagonal in the Fourier basis, with conjugate values on opposite labels, so it is real in real bases. Define
\[
 A(f)=J i M(f)J,\qquad C=Gc.
\]
The determinant in (L15) is \(\det(I+C+A(\phi))\). On matrices, subscripts on a norm denote Schatten norms and \(\|\cdot\|\) without subscript denotes the operator norm. We use the following spatial and time bands on the fermionic labels.

* Low spatial labels \(|p|\le4\) are divided into dyadic bands \(d\in[\vartheta,1]\) by \(\max(\vartheta,\delta_p,|t|)\), with \(\vartheta=g^{3/2}\) and **all** remaining labels grouped into the top band 1. Allow comparable endpoints at the floor. Frequencies are the cyclic representatives of T1.
* High spatial labels are divided by \(|p|\asymp R>1\) on dyadic bands starting at 4, with **all** their frequencies. Here \(R\) in an index or a band estimate denotes a spatial radius.
* Write \(a_i=d,\ m_i=d\) on a low band and \(a_i=R^2,\ m_i=\min(R,B)\) on a high band. Low and high spaces collectively have indices \(l,H\). Band indices in subscripts on a matrix denote restriction to that row and column space.

We have \(|G_i|\le C_*/a_i\), \(\int_t |G_i|\le C_z\) at each momentum, and
\[
 \int_{p,t}|G_d(p,t)|\le C_z d,\qquad
 \sup_{p'}\int_q v_q{\bf1}_{\{p'+q\in\operatorname{supp}_{p}G_i\}}
                 \le C_z g m_i .
 \tag{P5}
\]
Here and below an operator or symbol with a band subscript is zero off that band. The first bounds follow from (T6), and the second integral from (T9) for low bands. On high bands use the mass \(O(g B)\) of the potential and the integral over a translated ball of radius \(O(R)\), bounded by \(C_*g R\) by splitting at transfer radius \(R\).

We recall explicitly the probabilistic estimates used below.

1. For \(\phi,\eta\), every *linear* matrix or vector norm moment may be bounded by the corresponding Gaussian moment with covariance a universal constant times \(v\), restricted to the soft space for \(\eta\). This follows from (L16) and [Song and Talagrand, Theorem 0.1](https://arxiv.org/pdf/2610.07876), applied on the range after rescaling by \((2v)^{-1/2}\) to the convex function given by a power of a norm composed with a linear map. For estimates linear in \(\eta\) with coefficients depending on \(\xi\), first condition on \(\xi\). For \(\psi\) in linear norm estimates use the triangle inequality on \({\bf1}_{\rm hard}\phi-\xi\). See P2.0 for a slightly weaker, sufficient proof from (L16) alone. No multivariate polynomial comparison is used for \(\phi\) or \(\eta\).
2. For a Gaussian linear matrix, (U12) on the Hermitian dilation, checked in [U3.3](UPPER.md), gives the maximum of the two variance square-root norms as an operator norm bound, up to \(C_z\), typically and in moments up to order \(2\lceil z^2\rceil\). Indeed the dimension factor to the inverse moment power is bounded at that order, since every dimension is polynomial. Use Markov at that order with twice the resulting bound. This yields \(\exp(-c z^2)\) probability of exception. The argument also works for a rectangular or vector-valued Gaussian and with the comparison of step 1.
3. For a Wick polynomial of any fixed degree \(n\) with Gaussian indices, view its coefficient as a tensor with the two matrix indices and \(n\) standard Gaussian indices. Its operator norm obeys the same type of bound, up to \(C_z\), by the largest operator norm obtained by joining each Gaussian index either to the output or to the input index. To verify this first replace the \(n\) Gaussian factors by independent copies. Condition on all but one and apply (U12). The two variance square-root norms are exactly the two operator norms obtained by adjoining the corresponding coefficient index to one side or the other. Iterate the moment bound with the remaining copies. The finite number of dimension factors is harmless. For the Wick product, condition the independent copies \(X_1,\ldots,X_n\) on \(X=\sum X_j/\sqrt n\). Their product, one entry from each, has conditional expectation \(n^{-n/2}\) times the Wick product of those entries of \(X\). Indeed each conditional mean is \(X/\sqrt n\) and each cross covariance is \(-I/n\), giving exactly the subtractions in the Wick product. Jensen proves the assertion. Complex Fourier indices just apply unitary changes to the real Gaussian coefficient indices, with conjugation as appropriate. For a product with one independent soft field after step 1 use one additional Gaussian index. The scalar factor from the field covariance is included in each tensor.
4. In a Hilbert space, a vector-valued polynomial of fixed degree in Gaussian variables has \(L^{2\lceil z^2\rceil}\) norm at most \(C_z\) times its \(L^2\) norm. For completeness expand in Wick products by multiplying the scalar generating functions \(\exp(uX-u^2/2)\) for the independent normals. Distinct homogeneous Wick degrees are orthogonal and a symmetric coefficient of degree \(j\) has squared \(L^2\) norm \(j!\) times the sum of its squared entry norms, by multiplying generating functions and taking expectation. Condition on the normalized sum as in step 3. For independent copies iterate the Gaussian vector moment bound in the Hilbert space of coefficient arrays, using the sum of squared norms for the variance at each stage. This gives the stated estimate by the triangle inequality over degrees. It applies after step 1 to polynomials linear in an independent soft field with the \(L^2\) norm evaluated at its Gaussian comparison.

All uses of typical bounds may be intersected for polynomially many indices, locations or conditions. In particular one may estimate the kernel column at every space-time point \(x\) of a translation-equivariant polynomial matrix \(Y\) in \(\xi\), possibly linear in \(\eta\) as in step 4, by
\[
 \sup_x \|Y(\,\cdot\,,x)\|_2
    \le C_z {\cal V}^{-1/2}(\mathbb E_G\|Y\|_2^2)^{1/2}.
 \tag{P6}
\]
The Gaussian comparison law is invariant under translations. Hence the second moment at each point equals its spatial and temporal average by Parseval. The antiperiodic sign under time translation disappears in the squared norm. Use step 4 and a union bound on the finite time set and a polynomial grid in space. For interpolation in space one can bound each vector Fourier coefficient by the maximum column norm with the Fourier normalization, so the Lipschitz bound is this maximum times the number of spatial Fourier labels times the largest spatial frequency. Take the grid fine enough to lose at most a factor two. The row version follows by the adjoint. In (P6), the column norm uses the space-time measure, so multiplication by any field \(f\) next to this column gives
\(\|Y M(f)\|_2\le\sup_x\|Y(\cdot,x)\|_2\|f\|_2\)
with compression only decreasing this bound.


### P2.0 An elementary alternative for the subgaussian comparison

**Proved.** For the linear uses of step 1 it suffices to lose a power of the logarithm of the input dimension. We give a proof here, so one may also use P2 without the convex-order theorem. Suppose \(X\) in \(\mathbb R^D\), \(D\ge1\), satisfies
\(\mathbb E e^{\langle t,X\rangle}\le e^{|t|^2/2}\) for every real \(t\). Let \(G_0\) be standard normal, \(N\) a seminorm, \(M=\mathbb E N(G_0)\). Then
\[
 \|N(X)\|_{L^p}\le 100\big(1+\log(1+D)+\sqrt p\big)M,\qquad p\ge2 .
 \tag{P6a}
\]
We can write \(N(x)=\max_{t\in T}|\langle x,t\rangle|\) for a compact symmetric set \(T\) containing zero. Indeed take the dual ball of the norm on the quotient by its kernel and use linear functionals supporting the unit ball. Put \(R=\max_T|t|\). If \(R=0\) we are done. Otherwise \(M\ge R\sqrt{2/\pi}\) by the mean absolute value of one Gaussian coordinate.

For the local estimate put \(B=\{N\le2M\}\), of Gaussian probability at least \(1/2\). Suppose \(t_1,\ldots,t_m\in T\) are within distance \(2r\) of \(t_0\) and pairwise at least \(r>0\) apart. Then
\[
 m\le 2\exp(162 M^2/r^2).                                      \tag{P6b}
\]
Indeed set \(v_i=(9M/r^2)(t_i-t_0)\). The sets \(B+v_i\) are disjoint, as are the sets \(B-v_i\). For \(i\ne j\) we have \(\langle v_i-v_j,t_i-t_j\rangle\ge9M\), whereas any difference of points of \(B\) pairs to at most \(8M\) in absolute value with \(t_i-t_j\). For the Gaussian weight \(w(x)=e^{-|x|^2/2}\),
\[
 w(x+v_i)+w(x-v_i)\ \ge\ 2w(x)e^{-|v_i|^2/2}\ \ge\ 2w(x)e^{-162M^2/r^2}.
\]
Integrate over \(B\) and sum the two disjoint families to get (P6b).

Start with center zero and radius \(R\). With \(r_j=R2^{-j}\), at each step cover the portion assigned to a center of radius \(r_{j-1}\) by balls of radius \(r_j\) about points in that portion. A maximal \(r_j\)-separated subset suffices and is finite by (P6b). Assign each point to a covering ball. The number \(n_j\) of centers at level \(j\) satisfies
\[
 \log n_j\le j\log 2+162\sum_{i=1}^j M^2/r_i^2\le220 M^2/r_j^2
\]
since \(R\le2M\). Every displacement from a parent has length at most \(2r_j\).

For the maximum \(Z\) of \(n\ge1\) absolute linear forms on \(X\) of Euclidean coefficient norm at most \(\sigma>0\), use \(a=p+\log(2n)\), \(u=\sqrt a/\sigma\). The bounds \(\mathbb E e^{uZ}\le 2n e^{a/2}\) and \(Z^a e^{-uZ}\le(a/(eu))^a\) give \(\|Z\|_{L^p}\le\|Z\|_{L^a}\le\sqrt e\,\sigma\sqrt a\). Stop at \(J=\lceil\log_2(D)/2\rceil\). Telescope the linear form at any point of \(T\) over its centers and bound the residual by \(r_J|X|\). Taking the maximum and the \(L^p\) norm now costs at most
\[
 \sum_{j=1}^J 2\sqrt e\,r_j
          \big(\sqrt{p+\log 2}+\sqrt{220}\,M/r_j\big)
       + r_J\sqrt{eD}\sqrt{p+\log 2}.
\]
For the last term apply the one-form estimate to the coordinates and use the triangle inequality in \(L^{p/2}\) on their squares. This proves (P6a) since \(r_J\sqrt D\le R\), \(\sum_{j\ge1}r_j=R\) and \(J\le1+\log D\).

After whitening as in step 1, \(D\) is polynomial in \(1/g\) and \(p\le2\lceil z^2\rceil\), so (P6a) loses at most \(C_z\). Its right side can be enlarged to use a Gaussian \(L^p\) norm by Jensen, including conditionally on the hard field when the maps are linear in the soft field. This suffices in (P6) and the applications of (P7)–(P11). Covariances in D1 use directly the scalar moment generating function at zero. No factor depending on \(D\) is needed there. The variance estimate (U10) used in the trial proof is separate.

**Computer-assisted (certified) for (P6b).** [PackWeight.lean](lean/PackWeight.lean), `MatrixMoment.local_packing`, checks the Gaussian integrals and packing bound for any measurable set with at least half the standard Gaussian mass satisfying the stated slab bounds at \(t_i\). It uses the unnormalized Gaussian of U3.3. See the [replay log](audit/pack_lean.out). The covering iteration and passage to (P6a) are written proofs. [pack.py](audit/pack.py) gives small tests.

### P2.1 Linear and short product bounds

Put \(A=A(\xi)\) and \(\tau=g^{(1+b)/2}=g^{.755}\). For \(A\), or \(A(\phi),A(\psi)\), we have typically
\[
 \|A_{ij}\|\le C_z\sqrt g\max\{\sqrt{m_i/a_j},\sqrt{m_j/a_i}\}.
 \tag{P7}
\]
Indeed the two Gaussian variance matrices are diagonal and the entry at an endpoint is bounded by \(|G|\) there times the sum of the absolute \(|G|\) at the other endpoint against a translated covariance, giving (P7) by (P5). For \(A(\eta)\) use instead
\[
 \|A(\eta)_{ij}\|\le C_z\tau/\sqrt{\min(a_i,a_j)},
 \tag{P8}
\]
since the soft spatial mass is \(O(g^{1+b})\). A soft edge between high spatial bands requires comparable radii, and one from low to high requires low band 1 and bounded high radius. In particular the high-to-high block norm in (P7) is at most \(C_z\sqrt{gB}=C_z g^{.16}\) and in (P8) at most \(C_z\tau\), summing the logarithmically many bands. For a low endpoint \(d\) we also have
\[
 \begin{split}
 \|A_{di}\|_2&\le C_z\sqrt{{\cal V}g d m_i},\\
 \|A(\eta)_{di}\|_2&\le C_z\sqrt{{\cal V}d}\,\tau.
 \end{split} \tag{P9}
\]
These follow by summing the variances in (P5) and taking vector moments. The transposed block estimates hold as well.

Here is the product estimate for \(n=2,3\) normalized \(A\)-edges on bands \(i_0,\ldots,i_n\). For the Wick product, in which the ordinary pair contractions are subtracted, the squared operator norm is bounded typically by
\[
 C_z g^n m_{i_0}m_{i_n}
       \left(\prod_{j=1}^{n-1}\frac{m_{i_j}}{a_{i_j}}\right)
       \max_{0\le j\le n}\frac1{a_{i_j}m_{i_j}}.
 \tag{P10}
\]
We give the proof to keep track of losses in the small bands. In any grouping of Gaussian indices in step 3 let \(O\) be the subset on the output side. Write \(P_0',\ldots,P_n'\) for the successive labels and \(Q_j=P_{j-1}'-P_j'\). A matrix element is block diagonal in the common quantity
\[
 K=P_0'-\sum_{j\in O}Q_j=P_n'+\sum_{j\notin O}Q_j .
\]
At fixed \(K\) bound the squared operator norm by the squared Hilbert–Schmidt norm of that block. Each tuple of the \(Q_j\) determines the endpoint labels. Thus the resulting normalized sum is over \(n\) transfers with weights \(w_h\), endpoint factors \(|G|\) and interior factors \(|G|^2\). The \({\cal V}^{-1}\) for each transfer comes from the multiplication entries. The following direct summation proves the bound in all the needed cases. Number the edges from 1 and the rows from 0. Let \(e_j\) be 1 on \(O\) and 0 otherwise. The row factors \(F_i\) are evaluated at
\[
 P_i'=K-\sum_{j\le i,\,e_j=0}Q_j+\sum_{j>i,\,e_j=1}Q_j .
\]
By (P5) and \(0\le w_h\le 2v\), for any translate and either sign
\[
 \int_Q w_h(Q) F_i(K'\pm Q)\le L_i,\qquad
 \sup F_i\le D L_i,\qquad
 D=\max_i (g a_i m_i)^{-1}.
\]
Here \(L_i=C_z g m_i\) for an endpoint \((F_i=|G_i|)\) and \(L_i=C_z g m_i/a_i\) for an interior row \((F_i=|G_i|^2)\), using the time \(L^1\) bound and \(\sup |G_i|\lesssim 1/a_i\). Constants are enlarged if necessary. In these formulas \(a_i,m_i\) refer to the band of row \(i\). The use of \(m_i=\min(R,B)\) at high momenta is automatic in (P5).

The sum is at most \(D\prod_i L_i\). If \(e_1=1\) then \(Q_1\) occurs only in row 0, so integrate it against \(F_0\) and delete that row and edge. If \(e_n=0\) apply the same step at the right end. At length zero use the supremum for the last row. The remaining cases have the following orders. Omit the indicated row by using its supremum, then use the displayed pairs (transfer index, row index) from left to right. Each time the transfer occurs only in its designated remaining row.

| \(e_1\cdots e_n\) | omitted row | order |
|---|---|---|
| 01 | 2 | (1,1), (2,0) |
| 001 | 2 | (2,3), (1,1), (3,0) |
| 011 | 1 | (2,0), (3,2), (1,3) |

Substitution of the \(L_i\)'s gives (P10). This proof also allows zero covariances and any shape of the band supports.

**Computer-assisted (certified).** The deterministic implications here are checked separately. The [block estimate](lean/Grouping.lean) bounds the squared output norm times the reciprocal squared input norm by the maximum squared Hilbert–Schmidt norm at fixed \(K\), for nonzero inputs. The [two-edge](lean/PathTwo.lean) and [three-edge](lean/PathThree.lean) estimates prove the \(D\prod_iL_i\) bound for all groupings with any finite transfer set mapping into an abelian group and nonnegative weights. The shifts identify the half-odd frequency coset with this group by choosing an origin. The four mixed costs used next are also checked for arbitrary convolution and supremum bounds in `path2_mixed`. See the [replay log](audit/paths_lean.out). The application to Gaussian Wick products uses the written moment argument of P2.

One mixed product used below is, for low bands \(d<a\) and any low \(f\),
\[
 \|A_{da}A(\eta)_{af}\|\le C_z \sqrt g\,\tau/\sqrt{\min(d,f)} .
 \tag{P11}
\]
To check the asymmetry of the weights use the same grouping, replacing \(\eta\) by the Gaussian comparison. When \(O\) is empty \(P_0'\) is fixed. Sum in the soft \(Q_2\) first at cost \(C_z\tau^2\), then the hard \(Q_1\) against the squared middle \(G\) at cost \(C_z g\), and bound \(|G_0|\) by \(C_*/d\). When \(O\) is full \(P_2'\) is fixed, and summation in \(Q_1\) then \(Q_2\) costs at most \(C_z g d\,\tau^2/(a f)\). For \(O=\{1\}\) the middle label is fixed so the bound is \(C_z g d\,\tau^2/a^2\). For \(O=\{2\}\) bound \(|G_2|\) by \(C_*/f\), sum in \(Q_1\) on the middle row, then \(Q_2\) on the first row, giving \(C_z g\tau^2/f\). These four bounds prove (P11). Reading the path in reverse gives the other orientation.

### P2.2 Reducing the spatial cutoff

From now on use the spatial cutoff \(P_0=g^{-.69}\) of D1 in the matrix estimates, while the law \(\nu\) and the covariance \(w\) still use the original cutoff \(\mathcal P\). We explain this step precisely. For any field \(f\) put
\[
 K_f=(I+C_H+A(f)_{HH})^{-1},\qquad
 S_f=I+C_l+A(f)_{ll}-A(f)_{lH}K_f A(f)_{Hl}.
 \tag{P12}
\]
These are the inverse high block and the low Schur complement. Here \(C_l,C_H\) are diagonal blocks. For \(f=\phi,\xi,\xi+\eta\) the high inverse exists typically by (P7)–(P8) at either spatial cutoff. The log determinant of the high block is negligible to any fixed power accuracy on typical events. Indeed expand its log about identity. A remainder beyond a sufficiently large fixed order costs at most a polynomial (including the dimension) times \((C_z g^{.16})^{\text{order}}\), since \(\|C_H\|\lesssim g\). Each retained trace is negligible by T5.1 at fixed transfers, using polynomially bounded field entries. The high-only log and its derivatives of any fixed finite orders at the reference fields obey the same assertion, for unit ordinary field directions. The derivative of a fixed trace still satisfies T5.1, and differentiating the tail loses only fixed factors polynomial in the dimension and cutoff and polynomial in the order, by the product rule. All statements with prescribed power accuracy in this proof use a finite choice of the truncation order. They also hold when \(A(f)\) is multiplied by \(y\), \(C\) by \(y^2\), uniformly for \(|y|\le g^{-.0001}\) by using a slightly smaller exponent than .16.

Similarly expand just the inverse high block in \(S_\phi\) to any required power accuracy. A path starting in the low space and reaching the complement of \(P_0\) at fixed length has a transfer of radius at least \(c P_0\) for some fixed \(c>0\). Every such field coefficient is negligible by the Gaussian spatial tail in (P5), \(P_0/B=g^{-.01}\), and the scalar bounds of (L16), with a union bound over the polynomial number of coordinates. Thus the two \(S_\phi\)'s differ by less than any prescribed power in norm, on a typical event depending on that power. The constants implied by the numbers of fixed paths are polynomial in \(1/g\) at fixed length. The free quadratic \(\langle\phi,\chi\phi\rangle\) can likewise be computed at \(P_0\), using T5.1 when both labels are high. **We only compare the Schur matrices here.** There is no inference that the logarithms of their determinants are close for arbitrary \(\phi\). The small additive matrix error will be kept in the upper estimate in P6.


## P3. The screened Gaussian as a reference matrix

Decompose \(A_{ll}=L+Z+U\) for \(A=A(\xi)\), where \(L_{da}=A_{da}\) for \(d<a\), \(U_{af}=A_{af}\) for \(a>f\), and \(Z\) is block diagonal. Thus \(\det(I-yL)=\det(I-yU)=1\). Define
\[
 {\cal S}(y)=(I-yL)
  [I+y^2 C_l+y A_{ll}-y^2 A_{lH}(I+y A_{HH}+y^2 C_H)^{-1}A_{Hl}]
 (I-yU).
\]
With \(d(P)\) as in (T11) and \(G\) using the smaller spatial cutoff, we will prove
\[
 {\cal S}(y)=I+y^2\,\operatorname{diag}_{l}(G(P)d(P))+D_y,\qquad
 \sup_{|y|\le g^{-.0001}}\|D_y\|\le C_z g^{.1}.
 \tag{P13}
\]
It holds on a typical event. In particular the left side is invertible on this disk by (T12). The small diagonal term will be treated separately in applying the inverse.

We prove (P13) by expanding just the two triangular products and the high inverse. All estimates for coefficients below are given before the factors \(y\). We note the margin for those factors at the end. For the low part without \(C_l\) the terms after subtracting identity, in successive degrees, are
\[
 Z,\qquad -L^2-LU-U^2-LZ-ZU,\qquad L^2U+LU^2+LZU .
 \tag{P14}
\]
The \(C_l\) terms are \(C_l,-L C_l-C_l U,L C_l U\) in degrees \(2,3,4\). By (P7) the first term \(Z\) costs \(C_z\sqrt g\). The monotone two-factor terms other than \(LU\) cost \(C_z g/\sqrt\vartheta\), by multiplying the ratios of their band sizes. The term \(L C_l U\) is bounded by \(C_z g^2/\vartheta\) since the factor on their common band \(a\) is at most \(C_*g/a\).

For degree two include the term \(-A_{lH}A_{Hl}\). Subtract the ordinary contractions in this product and in \(-LU\). Their Wick parts cost \(C_z g/\sqrt\vartheta\) by (P10). Indeed for low endpoints \(d,f\) and interior bands no smaller than \(\min(d,f)\), the product of interior ratios \(m_i/a_i\) is at most one, and the endpoint and missing-row factors together are at most \(\max(d,f)/\min(d,f)\). The contractions, added to \(C_l\), give precisely the diagonal of (P13) except for the omitted internal low bands \(a\le d\) at external band \(d\). The error from those bands is at most \(C_z g\), by \(|G(P)|\lesssim1/d\), (P5) and the \(O(z)\) time \(L^1\) bound. In this computation the expectation of two imaginary factors has a minus sign, canceled by the minus in (P14) or the high Schur term. Thus the internal sum has exactly the sign of (T11).

The additional degree-three terms from the high block are
\[
 L A_{lH}A_{Hl}+A_{lH}A_{Hl} U + A_{lH} A_{HH} A_{Hl}.
\]
Together with the last group in (P14), the Wick parts of these terms cost \(C_z g^{3/2}/\sqrt\vartheta\) by (P10) with the same lower bound on interior bands. Contraction between the first and third factors, when present, leaves a Gaussian multiplication entry on the two endpoints times a deterministic multiplier bounded by \(C_z g\). In fact the two interior labels equal the two endpoints translated by the same transfer, so (D8) and Cauchy–Schwarz apply. The linear moment argument for (P7) works with this extra multiplier, since each entry still uses only the Gaussian at the endpoint difference. These contractions cost at most \(C_z g^{3/2}/\sqrt\vartheta\).

For adjacent contractions the two labels on either side of the contracted pair must coincide. The only possibilities are therefore the last two factors of \(L^2U, L A_{lH}A_{Hl}\) and the first two of \(LU^2,A_{lH}A_{Hl}U\). Combining with \(-LC_l,-C_l U\) gives the same diagonal as in degree two multiplied on the left by \(-L\) or on the right by \(-U\), with the same omissions. The error costs \(C_z g^{3/2}/\sqrt\vartheta\). For the full diagonal use \(|G(P)d(P)|\le C_*g^{3/2}/a\) on band \(a\) in these products. The factor from \(L\) at \(d<a\) is at most \(C_z\sqrt{ga/d}\). The cost is thus \(C_z g^2/\vartheta\), and likewise on the other side.

**Computer-assisted (certified) for the finite Wick identities.** We give a second check combining the low and high paths. Give every high label the same last rank, strictly greater than the ranks of all the low bands, whose ranks are in order of increasing size. Let \(\mathsf L,\mathsf U\) denote the two strict triangular restrictions of the matrix \(A=A(\xi)\) in this joint ordering. For example \(\mathsf L_{ik}=A_{ik}{\bf1}_{r_i<r_k}\), where \(r\) is rank. Restrict the endpoints to low labels after multiplication. Then \(-\mathsf L\mathsf U\) accounts for \(-LU-A_{lH}A_{Hl}\). Also \(\mathsf L A\mathsf U\) accounts for **all** the cubic paths in (P14) and the three extra high paths because the four choices of low or high on the two middle labels give \(L A_{ll}U,\ L A_{lH}A_{Hl},\ A_{lH}A_{Hl}U,\ A_{lH}A_{HH}A_{Hl}\).

Write \(p_i\) for the full momentum-frequency of label \(i\), \(q_{ik}=p_i-p_k\), \(w(q)=w_h(q)/{\cal V}\) in this paragraph. Thus \(A_{ik}=i_{\mathbb C}J_i f(q_{ik})J_k\) with \(f=\widehat\xi/\sqrt{\cal V}\). Use the real standard Gaussian coordinates of \(f\), with complex Fourier coefficient functions \(t_\alpha\), so \(\sum_\alpha t_\alpha(q)t_\alpha(q')={\bf1}_{q=-q'} w(q)\). Put subscripts \(\alpha\) on matrices for substitution of \(t_\alpha\) for \(f\). Then
\[
 \sum_\alpha\mathsf L_\alpha\mathsf U_\alpha
 =\sum_\alpha\mathsf L_\alpha A_\alpha
 =\sum_\alpha A_\alpha\mathsf U_\alpha
 =-\operatorname{diag}_i\left(G_i\sum_{r_k>r_i} w(q_{ik})G_k\right).
\]
This follows from \(q_{ik}=-q_{kj}\) exactly when \(i=j\), and \(J_k^2=G_k\). With \(D=C-\sum_\alpha\mathsf L_\alpha\mathsf U_\alpha\) and colons here denoting Gaussian Wick products, the two identities are
\[
 \begin{split}
 C-\mathsf L\mathsf U&=D-{:}\mathsf L\mathsf U{:},\\
 \mathsf L A\mathsf U-\mathsf L C-C\mathsf U
   &={:}\mathsf L A\mathsf U{:}
       +\sum_\alpha\mathsf L_\alpha A\mathsf U_\alpha
       -\mathsf L D-D\mathsf U .
 \end{split}
\]
Thus the same partially summed diagonal appears in both. The nonadjacent contraction has \(ij\) entry
\[
 -A_{ij}\sum_{\substack{r_k>r_i,\ r_l>r_j\\q_{ik}=q_{jl}}}
             w(q_{ik})G_k G_l .
\]
For fixed \(i,j\) either \(k\) or \(l\) fixes the other. Hence twice the modulus of the sum multiplying \(-A_{ij}\) is bounded by \(\sum_k |w(q_{ik})||G_k|^2+\sum_l |w(q_{jl})||G_l|^2\). This explains precisely the use of (D8). [WickDiagonal.lean](lean/WickDiagonal.lean) checks these formulas for arbitrary finite labels injected into an abelian group (translate the fermionic coset first), arbitrary rank assignments, and all coefficient families with the stated pair covariance. The theorems are `adjacent`, `reference`, `corner_factor` and `corner_bound`. See the [replay](audit/paths_lean.out) and the separate [numerical test](audit/adjacent.out).

### P3.1 Longer paths in the high block

We give the higher-order details. Put \(m_R=\min(R,B)\). From (P7) and (P10), for high \(Q,R\),
\[
 \begin{split}
 \|A_{dR}\|&\le C_z\sqrt{g m_R/d},
 \quad
 \|A_{QR}\|\le C_z\sqrt{g m_{\max(Q,R)}}/\min(Q,R),\\
 \|A_{dQ}A_{QR}\|&\le
 \begin{cases} C_z g/\sqrt d,& Q\ge R,\\
 C_z g\sqrt{m_R/d},& Q<R .
 \end{cases}
 \end{split} \tag{P15}
\]
For \(Q\ge R\) the contraction is zero between low and high endpoints, and \(m_R m_Q/Q^2\le1\) gives the first product bound. For \(Q<R\) multiply the linear estimates and use \(\sqrt{m_Q}/Q\le1\). The reversed path has the same estimates. We shall also use
\[
 \|A_{QP}A_{PR}\|\le C_z g/\min(Q,R)
       \quad(P\ge\max(Q,R),\ Q,R\ \text{high}).
 \tag{P16}
\]
For the centered product use (P10) and \(m_{\max(Q,R)}m_P/P^2\le1\). For the diagonal contraction \(Q=R\), sum the part with \(v\) over the internal time frequency at fixed high spatial band \(P\). It is negligible by (T3) since **all time frequencies** are included at each such spatial momentum. The difference of weights costs at most \(C_z g^{3/2}/Q^2\) by (T13), \(\int_q\sup_s |u(Q')|\lesssim g^{3/2}\) with \(Q'=(q,s)\), the \(L^1\) time bound and the external \(|G|\). This proves (P16).

First use the high inverse without \(C_H\). Consider paths starting at low \(d\), then visiting only high bands until returning to low \(f\), of length \(n\) in \(A\)'s. Initially omit the outer \(L,U\).

* For \(n=4\) the interior bands are \(Q,P,R\). If \(Q\ge P\) or \(R\ge P\), combine the estimates on the first two and last two factors in (P15) to obtain \(C_z g^2\sqrt B/\sqrt{df}\). Otherwise use (P16) in the middle and (P15) at the ends. The same result follows since \(\sqrt{m_Qm_R}/\min(Q,R)\le\sqrt B\).
* For \(n=5\) use the two end products (P15) and the middle high edge between radii \(Q,R\). This costs \(C_z g^{5/2}B/\sqrt{df}\), since
\(\sqrt{m_Q m_R m_{\max(Q,R)}}/\min(Q,R)\le B\).
* For \(n\ge6\) the two end products cost at most \(C_z g^2 B/\sqrt{df}\), and the intervening edges cost at most \((C_z g^{.16})^{n-4}\). One may sum whole blocks at each step, allowing the logarithmic number of bands in \(C_z\).

These estimates at the worst \(d,f\) start with powers \(g^{.16},g^{.32},g^{.14}\), respectively. Each additional outer triangular factor to the left or right multiplies a bound with \(1/\sqrt{df}\) by at most \(C_z\sqrt g\) with \(d,f\) now the new endpoints, by (P7).

For a path of length three in the high excursion with at least one extra outer triangular factor, one of the two high radii is the larger. Use the first product bound in (P15) on that side, and the one-edge estimate on the other. This costs \(C_z g^{3/2}\sqrt B/\sqrt{df}\) before the extra factor, hence at most \(C_z g^{.16}\) after it. For a high excursion of length two with both outer factors use the Wick bound \(C_z g/\sqrt{\min(d,f)}\) on the excursion and the diagonal mean bound \(C_z g^{3/2}/d\) by the argument of (P16). Both fit \(C_z g/\sqrt{df}\), giving \(C_z g^2/\vartheta\) with the two extra factors.

### P3.2 Restoring the high counterterm

For either high inverse \(K(y)\), with or without \(y^2 C_H\), define the row of blocks
\(Y(y)=(I-y L)y A_{lH} K(y)\).
Then
\[
 \|(Y(y)-y A_{lH})_{dH}\|\le C_z g^{.66- .001}/\sqrt d
 \quad (|y|\le g^{-.0001}).
 \tag{P17}
\]
Indeed \(K(y)-I=-(y A_{HH}+y^2 C_H)K(y)\) when the counterterm is present, and \(\|K(y)\|\le2\). The product \(A_{dH}A_{HH}\) costs \(C_z g\sqrt B/\sqrt d\) by (P15), while \(A_{dH}C_H\) costs at most \(C_z g^{1.16}/\sqrt d\). The \(L\) product with \(A_{lH}\) also costs at most \(C_z g\sqrt B/\sqrt d\) before \(K(y)\). The same proof applies to the column \(K(y)y A_{Hl}(I-yU)\). At \(y=1\) one may use .66 with no loss.

By the inverse difference identity the change in the Schur term is \(Y\) for one choice times \(y^2 C_H\) times the matching column for the other. With the two leading terms, \(\|C_R\|\lesssim g/R^2\) gives at most \(C_z g^2/\sqrt{df}\) before the powers of \(y\). With either remainder, the bound before those powers is at most \(C_z g^{.66+.16+1}/\sqrt{df}\). This proves the needed estimate. In all the preceding terms of degree at most eight the loss from \(y\) is at most .0008 in the exponent. In the infinite high path tail the ratio is at most \(C_z g^{.16-.0001}\). The displayed bounds, summed over bands, prove (P13).


## P4. Perturbations of the reference

In the remainder of the proof the triangular factors are fixed at \(\xi\) and \(y=1\). Put \(D(f)=iM(f)\) in this part, and define, at a background field \(e\),
\[
 \begin{array}{ll}
 Y_e=(I-L)A(e)_{lH} K_e,& X_e=K_e A(e)_{Hl}(I-U),\\
 T_e=[\,I-L,\ -Y_e\,]J,&
 T'_e=J\binom{I-U}{-X_e},\\
 {\cal S}_e=(I-L)S_e(I-U),&\Omega_e={\cal S}_e^{-1}.
 \end{array}
\]
Write \(T,T'\) for \(e=\xi\), and \(T^0,T^{\prime0}\) for the low part of \(J\) with no triangular or high corrections. Denote row and column restrictions to \(d\) by subscripts or by a band projection. The block \(J_H\) used as a row or column includes projection or inclusion as appropriate. The full normalized matrix at \(\xi+f\) is transformed by the left and right matrices
\[
 \begin{pmatrix} I-L &-Y_\xi\\0&I\end{pmatrix},
 \qquad
 \begin{pmatrix} I-U&0\\-X_\xi&I\end{pmatrix}
\]
of determinant one. It becomes
\[
 \begin{pmatrix}{\cal S}_\xi&0\\0&K_\xi^{-1}\end{pmatrix}
     +{\cal A}(f),\qquad
 {\cal A}(f)=\binom{T}{J_H}D(f)[\,T', J_H\,] .
 \tag{P18}
\]
This is ordinary block multiplication. Both diagonal inverse blocks are \(I+O_z(g^{.01})\) in norm, by (P13), (T12) and (P7).

Below a difference from the bare matrix means the difference obtained on replacing \(T,T'\) by \(T^0,T^{\prime0}\). We give the needed estimates also for such differences. All fixed margins below are chosen for the scales (L1), with no optimization.

### P4.1 Columns at the reference

The rows \(T_d\), and analogously the columns of \(T'\), obey
\[
 \begin{split}
  \|T_d\|\le C_z/\sqrt d,\qquad
  \|T_d\|_2\le C_z\sqrt{{\cal V}d},\qquad
  \sup_x\|T_d(\cdot,x)\|_2\le C_z\sqrt d .
 \end{split} \tag{P19}
\]
The differences from the bare terms gain \(g^{.16}\) in these bounds. Indeed \(L_{da}J_a\) for \(a>d\) costs \(C_z\sqrt{g/d}\) in norm and \(C_z\sqrt{{\cal V}gd}\) in Hilbert–Schmidt norm by (P7),(P9). For the high part use \(\|J_H\|\lesssim1\), (P15),(P17) and
\[
 \|(Y_\xi)_{dH}\|_2\le C_z\sqrt{{\cal V}d}\,g^{.16}.
 \tag{P20}
\]
The latter follows by (P9) and \(\|K_\xi\|\le2\), with \(L_{da}\) estimated in Hilbert–Schmidt norm and \(A_{aH}\) in operator norm, costing \(C_z\sqrt{{\cal V} g d a}\,g^{.16}/\sqrt a\) for this product. The bare term satisfies (P19) by (P5).

For clarity on (P6) when an inverse appears, truncate the high inverse by its geometric series at an arbitrarily large fixed length. In the estimates for this polynomial the norm and Hilbert–Schmidt bounds just given hold typically from the same linear and fixed product estimates, since its geometric partial sum has bounded norm. They also hold in second moment at the Gaussian law, since on the complement of the typical event the polynomial has crude fourth moment bounded by a polynomial in \(1/g\), by dimension and Gaussian moments. Apply (P6) to the finite expression. The difference in the column costs less than any prescribed power on the typical event if the length was sufficiently large, since the kernel evaluation operator has only polynomial norm. The same argument will be used for the fixed expressions linear in the independent soft field below. In applying it, (P7)–(P11) also hold at the Gaussian comparison of that soft field.

### P4.2 A single soft field

For the blocks of \({\cal A}(\eta)\) in (P18), put \(d_H=1\) and index low bands by their own sizes. We claim, for a block with at least one low endpoint,
\[
 \begin{split}
 \|{\cal A}(\eta)_{df}\|&\le C_z\tau/\sqrt{\min(d,f)},\\
 \|{\cal A}(\eta)_{df}\|_2&\le C_z\sqrt{\cal V}\,\tau\sqrt{\min(d,f)},\\
 \|{\cal A}(\eta)_{df}\|_4&\le C_z{\cal V}^{1/4}\tau .
 \end{split}\tag{P21}
\]
Here one endpoint may mean \(H\), with the size convention just stated. All three bounds gain \(g^{.06}\) on differences from bare. The high-high block is unchanged, of norm at most \(C_z\tau\). To prove the first estimate expand the rows and columns as in (P18). We give details of the products, since using the full norm of \(L\) twice without the band sizes would treat the low off-diagonal blocks incorrectly.

* The bare assertion follows by (P8). For one extra \(L\) or \(U\) against a low-to-low edge use (P11). With both, (P7)–(P8) cost at most
\(C_z g\tau\sqrt{aa'}/\sqrt{df\min(a,a')}\le C_z g\tau/\sqrt{df}\)
where \(a>d,\ a'>f\). The loss of \(1/\sqrt{\max(d,f)}\) relative to the desired denominator is at most \(g^{-.75}\).
* A high row factor \(Y_{\xi,dH}\) has leading block \(A_{dR}\) of norm \(C_z\sqrt{g m_R/d}\). The remainder has norm \(C_z g^{.66}/\sqrt d\) by (P17). Similarly for \(X_\xi\). A soft edge between this high part and a low band has \(R\) bounded and the low band equal to 1. Its norm costs \(C_z\tau\). This gives the asserted gain at once, including with another low triangular factor of norm \(C_z\sqrt{g/f}\) on the other side, since \(m_R\) is bounded here.
* Between two high parts the leading factors flank a soft edge on comparable radii of norm \(C_z\tau/R\), so the cost is \(C_z g\tau/\sqrt{df}\). If either high factor is a remainder, use \(C_z\tau\) for the soft edge and \(C_z g^{.16}/\sqrt f\) for the other high factor. The result costs \(C_z g^{.82}\tau/\sqrt{df}\), leaving a gain \(g^{.07}\) even at the smallest band.
* If the other endpoint in (P18) is itself \(H\), a low triangular factor against the soft edge requires the latter to start at band 1. A high row factor against a high soft edge costs at most \(C_z g^{.16}\tau/\sqrt d\). These give the asserted estimates when summed over the bands.

For the second bound in (P21), if the smaller low band \(d<1\), its rank is at most \(C_*{\cal V}d^2\) by the spatial count and frequency width. Multiply the operator bound by the square root of this rank. When both sizes are 1, use (P9) on bare edges. No triangular factor arises from the top low band in a row or into it in a column. Each high correction can be bounded by (P20) in Hilbert–Schmidt norm and the remaining factors by their operator norms, with \(\|A(\eta)_{1H}\|,\|A(\eta)_{HH}\|\le C_z\tau\). Finally \(\|B'\|_4^2\le\|B'\|\|B'\|_2\) proves the last bound.

For the first variation we also have
\[
 \begin{split}
 Y_d^{(1)}&=T_d D(\eta) J_H K_\xi J_H,\qquad
 \|Y_d^{(1)}\|\le C_z\tau/\sqrt d,\\
 \sup_x\|Y_d^{(1)}(\cdot,x)\|_2&\le C_z\tau\sqrt d .
 \end{split} \tag{P22}
\]
The corresponding transposed-order estimate holds, and differences from \(T^0_d D(\eta)J_H^2\) gain \(g^{.06}\). Indeed use (P21) on the low-high block, \(\|K_\xi-I\|\le C_z g^{.16}\) and (P6) as justified after (P20). We will also use directly
\[
 \sup_x\|(J_d D(\eta)G_a)(\cdot,x)\|_2
       \le C_z\tau\sqrt{d/a}\qquad(d,a\ \text{low}). \tag{P23}
\]
The Gaussian mean squared Hilbert–Schmidt norm is bounded by \(C_z{\cal V}\,\tau^2 d/a\) by (P9) and \(\|J_a\|\le C_*/\sqrt a\). Apply (P6).

### P4.3 The soft background

Write \(e=\xi+\eta\). The Schur complement of (P18) gives the exact formulas
\[
 \begin{split}
 {\cal S}_e&={\cal S}_\xi+{\cal A}(\eta)_{ll}
     -{\cal A}(\eta)_{lH} K_e {\cal A}(\eta)_{Hl},\\
 T_e&=T-T D(\eta)J_H K_e J_H ,\\
 T'_e&=T'-J_H K_e J_H D(\eta)T' .
 \end{split}\tag{P24}
\]
In particular \(\|{\cal S}_e-I\|\le C_z g^{.005}\), since \(\tau/\sqrt\vartheta=g^{.005}\), so \(\|\Omega_e\|\le2\). In the second formula we can write
\(T_e=T-Y^{(1)}+Y^{(2)}\), with
\[
  (Y^{(2)})_d=\mathcal A(\eta)_{dH} K_\xi A(\eta)_{HH} K_e J_H .
 \tag{P25}
\]
The factor preceding \(J_H\) has norm at most \(C_z\tau^2/\sqrt d\). A corresponding formula holds for \(T'_e\). This split uses (P6) only in degree at most one in \(\eta\).


## P5. Arbitrary hard directions

We need estimates proportional to the ordinary norm of a hard direction \(f\). Throughout P5 constants \(C_z\) are independent of \(f\). Certain additional operator norm estimates will be used only at \(f=\psi\).

Put \(A^0=A(f)_{ll}\) and \(B^0=A(f)_{lH}\), \(\widetilde B^0=A(f)_{Hl}\), in this section. From (P5) and the plane waves, or the bare column bound of (P19), we have
\[
 \begin{split}
 \|A^0_{da}\|_2
     &\le C_z\sqrt{\min(d,a)/\max(d,a)}\|f\|_2,\quad
 \|B^0_{dH}\|_2+\|\widetilde B^0_{Hd}\|_2\le C_z\sqrt d\,\|f\|_2,\\
 \|A(f)_{HH}\|_2&\le C_z g^{-.345}\|f\|_2 .
 \end{split} \tag{P26}
\]
For the last inequality the squared norm uses \(\int_P |G_H(P) G_H(P+Q)|\) at each field frequency, at most \(C_*P_0\) by (T6) and Cauchy–Schwarz in \(P\).

For the low block with \(\min(d,a)\le g^{.9}\) we improve this to
\[
 \|A^0_{da}\|_2\le C_z g^{.195}\|f\|_2 . \tag{P27}
\]
If \(\max(d,a)=1\), (P26) suffices. Otherwise the two spatial shells at each shift of radius \(r\ge g^b\) intersect in volume at most \(C_*\min(d,a,da/r)\), by the squared-radii argument in D5. Their time sets have intersection length at most \(C_*\min(d,a)\) on the cyclic lattice. Thus the squared bound at fixed transfer, including the \(1/(da)\) from the propagators, is at most \(C_* \min(d,a)/r\), proving (P27). This is the use of the hard threshold in the quadratic estimate.

Let
\[
 A_e(f)=T_e D(f) T'_e,\quad B_e(f)=T_e D(f)J_H,\quad
 \widetilde B_e(f)=J_H D(f) T'_e.
\]
We have for \(e=\xi+\eta\)
\[
 \begin{split}
 \|A_e(f)-A^0\|_2+\|B_e(f)-B^0\|_2+
        \|\widetilde B_e(f)-\widetilde B^0\|_2
       &\le C_z g^{.16}\|f\|_2,\\
 \|(\Omega_e-I)A^0\|_2+\|(\Omega_e-I) B^0\|_2
       &\le C_z g^{.06}\|f\|_2 .
 \end{split}\tag{P28}
\]
The first line also holds for \(e=\xi\). To prove it, for the terms \(T-Y^{(1)}\) and the corresponding column use (P19),(P22). They have operator norms \(C_z/\sqrt d\) and kernel column norms \(C_z\sqrt d\), with gains \(g^{.16}\) on differences from bare. Thus sandwiching \(D(f)\) between two such bands gives the first estimate of (P26), by using the column estimate on the side with smaller band and the operator norm on the other. A high \(J_H\) on the opposite side gives the second estimate there. With one \(Y^{(2)}\) and the other side low of the preceding type, use its operator norm \(C_z\tau^2/\sqrt\vartheta\) and the other column estimate. For \(Y^{(2)}\) against \(J_H\), or against the corresponding second-order term, use the high-high Hilbert–Schmidt bound of (P26) between the factors preceding or following \(J_H\) in (P25). This costs at most
\[
 C_z g^{-.345}\big(\tau^2/\sqrt\vartheta+
                         \tau^4/\vartheta\big)\|f\|_2,
\]
with first exponent .415. This proves the first line of (P28).

For the second line one can replace \(\Omega_e-I\) by \({\cal S}_e-I\) since \(\Omega_e-I=-\Omega_e({\cal S}_e-I)\). For \({\cal S}_\xi-I\) the remainder in (P13) suffices. On bands \(a\ge g^{.9}\) the diagonal term is bounded by \(C_* g^{1.5-.9}\). On the other bands use (P27) or the \(\sqrt a\) bound on \(B^0\). In (P24) replace \({\cal A}(\eta)_{ll}\) by the bare matrix at a cost \(C_z g^{.065}\) in operator norm by (P21). For the resulting \(A(\eta)_{da} A^0_{aj}\) product, (P27) again suffices if the band size \(a\) or \(j\) is smaller than \(g^{.9}\). If \(d,a,j\ge g^{.9}\), (P8) gives \(C_z g^{.305}\) in norm on the first factor. For \(d<g^{.9}\) and \(a,j\ge g^{.9}\) instead use (P23), giving
\[
 \|A(\eta)_{da} A^0_{aj}\|_2
       \le C_z\tau\sqrt{d/(aj)}\|f\|_2
       \le C_z g^{.305}\|f\|_2.
\]
For \(A(\eta)_{da}B^0_{aH}\) use the same estimate with \(j=1\) for \(a\ge g^{.9}\), and (P26) for smaller \(a\). Finally in the quadratic term of (P24) one factor has norm \(C_z g^{.005}\), the high inverse is bounded, and
\[
 \|{\cal A}(\eta)_{Ha} A^0_{aj}\|_2+
 \|{\cal A}(\eta)_{Ha} B^0_{aH}\|_2
       \le C_z g^{.195}\|f\|_2
\]
by (P27),(P26) for \(a<g^{.9}\), and by (P21) otherwise. This proves the second line. Using the small norm of the entire inverse error alone here would give only exponent .005.

For \(f=\psi\), put
\[
 Q_e=-B_e(\psi)K_\phi \widetilde B_e(\psi),\qquad
 Q^0=-B^0\widetilde B^0
\]
with the bare symbols again evaluated at \(\psi\). Then
\[
 \|Q_e\|_2\le C_z g^{.16}\|\psi\|_2,\qquad
 |\operatorname{tr}(\Omega_e Q_e-Q^0)|\le C_z g^{.06}\|\psi\|_2^2 .
 \tag{P29}
\]
For the trace apply (P28) to the differences and \(\|K_\phi-I\|\le C_z g^{.16}\) in between, using Hilbert–Schmidt for the two end factors. For the norm, the parts of \(B_e(\psi)_{dH}\) from \(T-Y^{(1)}\) have operator bounds \(C_z g^{.16}/\sqrt d\). Indeed (P7) gives this on the bare edge. A preceding triangular \(L_{da}\) costs \(C_z\sqrt{ga/d}\), which preserves the stated estimate on summing the bands. In the remaining terms a high-high \(A(\psi)\) has norm \(C_z g^{.16}\) and the preceding factor has norm at most \(C_z(g^{.16}+\tau)/\sqrt d\) by (P17),(P21). Those parts have Hilbert–Schmidt bound \(C_z\sqrt d\,\|\psi\|_2\) as shown in the proof of (P28). Use this last bound on the end with smaller band size and the operator bound on the other end. If the term from \(Y^{(2)}\) occurs at either end, use its operator bound \(C_z g^{.16}\tau^2/\sqrt\vartheta\) there by (P25),(P7), and the full Hilbert–Schmidt bound from (P28) on the opposite side. This proves (P29). We will also need
\[
 \|(A^0)^2\|_2\le C_z \sqrt g\,\|\psi\|_2 \quad(f=\psi).
 \tag{P30}
\]
For each product of two blocks use (P7), which costs \(C_z\sqrt g\) times the square root of the larger-to-smaller band ratio, on the block with smaller such ratio. Estimate the other by (P26), which gains the reciprocal square root of its ratio.


## P6. Upper Taylor inequality along the hard displacement

For arbitrary complex square matrices \(J_0=A_0+E_0\),
\[
 \log|\det(I+J_0)|\le
 \operatorname{Re}\operatorname{tr}(J_0-A_0^2/2)
 +C_*\big(\|A_0^2\|_2+\|E_0\|_2\big)
                    \big(\|A_0\|_2+\|E_0\|_2\big).
 \tag{P31}
\]
Indeed
\(\log|1+x|\le\operatorname{Re}(x-x^2/2)+C_*|x|^2\min(1,|x|)\)
by the Taylor series for \(|x|<1/2\) and \(\log(1+|x|)\le |x|\) otherwise. Unitarily triangularize \(J_0\), writing \(x_i\) for its diagonal entries. The diagonal of \(J_0^2\) is \(x_i^2\). For the remainder sum use
\[
 \sum_i \min(1,|x_i|)|x_i|^2
 \le \|J_0\|_2\|A_0^2\|_2+\|J_0^2-A_0^2\|_1 .
\]
This follows by Cauchy–Schwarz on the diagonal of \(A_0^2\) and the trace norm bound on the sum of absolute diagonal entries. Use
\(\|J_0^2-A_0^2\|_1\le(\|J_0\|_2+\|A_0\|_2)\|E_0\|_2\)
both here and for the quadratic trace difference. The inequality includes the case of a singular \(I+J_0\), with log modulus \(-\infty\).

**Computer-assisted (certified).** One may take \(C_*=6\) in (P31). [LogDet.lean](lean/LogDet.lean) gives the Lean proofs `Pressure.log_det_upper` for an invertible \(I+J_0\) and `Pressure.det_upper` in exponentiated form for every \(A_0,E_0\). In these statements `‖·‖` on matrices is the Frobenius norm. The proof includes unitary triangularization in [SchurUnitary.lean](lean/SchurUnitary.lean). For \(1+x\ne0\) it uses
\[
 \log|1+x|\le\operatorname{Re}(x-y/2)+2|x||y|+3|x^2-y|
\]
from [ScalarLog.lean](lean/ScalarLog.lean), with \(y\) the corresponding diagonal entry of \(A_0^2\) in the triangularizing basis. To see the constants, at \(|x|<1/2\) the scalar Taylor remainder is at most \(|x|^3\). Else use \(2\log|1+x|\le |1+x|^2-1\). The resulting bound on the remainder is \(2\min(1,|x|)|x|^2\), so \(|x|^2\le |y|+|x^2-y|\) suffices. The last diagonal error in the sum is bounded by expanding \(J_0^2-A_0^2=E_0 J_0+A_0 E_0\) and applying Cauchy–Schwarz to the entries of each product. This gives the same bound without introducing the trace norm.

With the projection \(P_0\) understood, let
\[
 \overline R(f)=2\log|\det S_f|+\tfrac12\langle f,\chi f\rangle .
\]
By (P24) it is smooth near \(e\). We take \(F(\xi,\eta)=\overline R(e)\) and
\(\ell(\xi,\eta)[f]=\overline R'(e)[f]\) in (P3). Indeed the Schur complement identity, with the same triangular multipliers as at the reference, gives
\[
 {\cal S}_\phi={\cal S}_e+A_e(\psi)+Q_e.
\]
It follows either by multiplying blocks as in (P18) at \(e\), or by the inverse difference identity. The actual Schur matrix for the full cutoff on the left incurs an additive error \(E_*\) of arbitrarily high fixed power accuracy by P2.2. Multiplying by the triangular factors loses at most a fixed polynomial. In the determinant quotient relative to \({\cal S}_e\) use (P31) with
\[
 J_0=\Omega_e(A_e(\psi)+Q_e+E_*),\qquad A_0=A(\psi)_{ll}.
\]
Then \(\|J_0-A_0\|_2\le C_z g^{.06}\|\psi\|_2+\|\Omega_e E_*\|_2\) by (P28)–(P29). Use (P26),(P30) for the other factors of (P31). All terms containing \(E_*\), including its trace, can cost \(O(g^{10})\), because \(\|\psi\|_2\) and all dimensions are polynomially bounded on a typical event. Thus the upper estimate for the change in twice the log modulus is
\[
 2\operatorname{Re}\operatorname{tr}(\Omega_e A_e(\psi))
    +2\operatorname{Re}\operatorname{tr}(Q^0-A_0^2/2)
    +C_z g^{.06}\|\psi\|_2^2+O(g^{10}).
\]
The first term is the exact differential at \(e\). The second term is
\(-\operatorname{Re}\operatorname{tr} A(\psi)^2\) up to the high-only quadratic trace. This trace is negligible by T5.1. With the free quadratic term of \(\overline R\) the quadratic contributions cancel by T1. The large-cutoff high log and the quadratic cutoff change cost \(O(g^{10})\) by P2.2. This proves (P3), using the slightly weakened exponent there.


## P7. Scalar and linear remainders at the soft background

For (P4) first expand \(\overline R(\xi+\eta)\) in \(\eta\) and its first differential in an arbitrary hard direction \(f\) likewise. Put
\(\mathcal D=\operatorname{diag}(\Omega_\xi,K_\xi)\).
By (P18), in twice the log modulus the terms of degree \(j\ge1\) in \(\eta\) are
\[
 \frac{2(-1)^{j+1}}j\operatorname{Re}
             \operatorname{tr}[(\mathcal D{\cal A}(\eta))^j]
 \tag{P32}
\]
with the high-only term subtracted. Indeed the latter term is exactly the change in the high log divided into degrees. In the differential, at degree \(j\ge0\), they are
\[
 2(-1)^j\operatorname{Re}\operatorname{tr}
 [\mathcal D{\cal A}(f)(\mathcal D{\cal A}(\eta))^j]
 \tag{P33}
\]
again subtracting the high-only term. Convergence follows because the operator norm of \(\mathcal D{\cal A}(\eta)\) is at most \(C_z g^{.005}\) by (P21). The missing free quadratic in (P32)–(P33) is included separately in all coefficients through the required degrees.

### P7.1 Higher powers of the soft field

In (P32) keep all degrees through three. In any remaining trace word in the low and high spaces at least one block touches the low space. If at least four do so, take four of them in Schatten norm 4 by (P21), and bound the rest by operator norms. This costs \(C_z{\cal V}\tau^4(C_z g^{.005})^{j-4}\), with changes in the constants allowed. If just three touch the low space, take exponents \(2,4,4\) and one high-high block at cost \(C_z\tau\). If just two touch it, take both in Hilbert–Schmidt norm and two high-high blocks in operator norm. A visit to the low space involves both an incoming and an outgoing block, which are distinct occurrences for words of length at least two. These estimates follow from Schatten Hölder. The bounded inverse blocks are placed in operator norm. Summing over the at most \(2^j\) words and the degrees, the remainder is \(O_z({\cal V}\tau^4)=O({\cal V} g^3)\).

For (P33) keep degrees zero and one. We show that for all \(j\ge2\) the bound on a non-high-only term, before an extra gain at \(j=2\), is at most
\[
 C_z\sqrt{\cal V}\,\tau^2\|f\|_2 (C_z g^{.005})^{j-2}.
 \tag{P34}
\]
If \(\mathcal A(f)\) touches the low space, its Hilbert–Schmidt norm is at most \(C_z\|f\|_2\) by (P26),(P28) at \(\xi\). Use two low-touching \(\eta\) blocks in Schatten norm 4 if available, otherwise one in Hilbert–Schmidt norm and another high-high block in operator norm. At least one \(\eta\) block touches the low space. This gives (P34).

If \(\mathcal A(f)\) is high-high there are at least two low-touching \(\eta\) blocks. When another \(\eta\) block is high-high, (P26) and these two Schatten 4 bounds suffice because the factor \(g^{-.345}\tau\) from the high factors is \(g^{.410}\), better than the required \(g^{.005}\) at that slot. In the remaining case the block immediately preceding the high \(f\) edge in the cyclic trace is low-to-high. Use
\[
 \|T D(\eta)J_H K_\xi J_H D(f)J_H\|_2
                   \le C_z\tau\|f\|_2
 \tag{P35}
\]
by (P22) on the kernel column and \(\|J_H\|\lesssim1\). The next \(\eta\) edge can be taken in Hilbert–Schmidt norm, giving (P34).

At \(j=2\), replacing \(\mathcal D\) by identity and \(T,T'\) by the bare maps gives a trace with zero real part term by term. In real bases all free factors and projections are real, and there are three factors \(i\). Subtract this zero term by changing one factor at a time. In (P34) each such difference gains at least \(g^{.01}\) up to logs. Indeed the inverse difference is \(O_z(g^{.01})\) by (P13), (P7), (T12). The \(\eta\) differences gain \(g^{.06}\) by (P21), and the \(f\) differences on a low-touching block gain \(g^{.16}\) by (P28). For a high-high \(f\) block at this degree use (P35) as a unit, with difference gaining \(g^{.06}\) by (P22). The high-only term was already removed. Summing the degrees now gives at most
\[
 C_z\sqrt{\cal V}\,\tau^2 g^{.005}\|f\|_2
      \le C_*\sqrt{\cal V}\,g^{3/2}\|f\|_{w_h^{-1}}
\]
by (P2) and \(2(.755)+.005-.01>1.5\). Thus the orders kept in the two expansions suffice with the errors in (P4).

### P7.2 Finite polynomials suffice for the retained orders

We finish by justifying the use of D1 at these orders, despite the fact that the original matrix \(C+A\) need not have small norm. For the scalar and the retained derivatives at \(\xi\), scale every field including directions by \(y\), and \(c\) by \(y^2\). In the small projection determinant take the analytic logarithm which is zero at \(y=0\), and take twice its real part only **after** coefficient estimation. For the quadratic term use \(y^2\langle f,\chi f\rangle/2\) at field argument \(f\). One can include the high determinant here because its log and the required derivatives at \(y=1\) are negligible by P2.2. In particular the high-only subtraction in (P32)–(P33) causes no change of relevant size in these retained coefficients.

The scaled log at the reference is analytic on \(|y|\le g^{-.0001}\) by (P13) and the small norm of the high block perturbation. Both logs are given there by their small-perturbation series **after** the two triangular multiplications and high elimination, whose determinant factors are exact. The absolute value is bounded by a polynomial in \(1/g\), since the dimension is polynomial. Its directional derivatives through order three in the field argument at \(\xi\) are analytic in \(y\) there and are also bounded by polynomials for unit ordinary directions or for \(\eta\) on a typical event. Block elimination gives two bounded inverse diagonal blocks, and the remaining triangular factors, off-diagonal blocks and normalization matrices all have polynomial norms on that disk. The differentiated log uses traces of their products with at most three inserted direction matrices, by differentiation of the determinant. The powers in these polynomial bounds are fixed before the Taylor order is chosen. The choice of analytic log for the derivatives is immaterial since one differentiates locally at an invertible matrix.

Cauchy's estimate on this disk therefore gives an error \(O(g^{10})\), also for each of these multilinear evaluations and uniformly per unit hard direction, by truncating at some sufficiently large **fixed** even \(M\). Near zero the Taylor coefficients equal those of the original trace series (D1), with \(J^2=G\), by cyclicity, and differentiation in the directions commutes with coefficient extraction there. In particular the retained orders of (P32)–(P33), including the scalar value at \(\xi\), become precisely the polynomials in (P4) after adding the free quadratic. The high inverse expansions used to obtain typical events can be chosen first to the accuracies required in P2–P6. The Cauchy bound does not involve differentiating those approximations to order \(M\). All estimates on the finite polynomials in D1–D6 then apply at this fixed order. This proves (P4), completing the proof of (T22) by P1.

## P8. Conclusion of the pressure argument

**Proved, written argument.** Substitute (T22) with the \(O(g^3)\) error just obtained into (T2) and (L15). The sign in the Gaussian pressure is minus one half the log. The terms from (T16),(T17),(T18) thus give
\[
 p_\beta\le -\langle F,{\cal H}F\rangle/V
 -\rho_*g^2(e_{\rm ring}+X+\mathcal I_g(P))+O(g^3)
\]
where \(F\) again denotes the filled sea. By L3 this is the lower bound on the physical ground-state energy after taking the thermodynamic limit. All polynomial and boundary costs in L3 were \(O(Vg^3)\) or smaller for the cell, or \(O(g^3)\) per particle after taking that limit, with the initial pressure error now also of this size. Hence the resulting lower error in Hartrees per electron is \(O(g)=O(r_s)\).


## P9. Explicit constants and independent finite checks

**Computer-assisted (certified), with the displayed hypotheses.** The following versions specify the interface between the determinant algebra and the bounds on typical events. They are checked by [SchurTransfer.lean](lean/SchurTransfer.lean), [Displacement.lean](lean/Displacement.lean) and [EntropyCost.lean](lean/EntropyCost.lean) in [this build](audit/variation_lean.out). The distributional inputs and estimates used in verifying the hypotheses remain written proofs. [variation.py](audit/variation.py) gives separate numerical tests.

### P9.1 Change of the normalized determinant

Use a reference block matrix \(\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)\) with \(k=d^{-1}\). Write \(\ell,u\) for the left and right low multipliers temporarily, and \(S=\ell(a-bkc)u\). In the application these multipliers are \(I-L,I-U\) in a listing by increasing band size, of determinant one. The certified identities include (P14) with the counterterm (absorb \(y\) in the matrices), the determinant factorization, and (P18). Write
\[
 B=\begin{pmatrix}e&f\\j&h\end{pmatrix}
\]
for a perturbation, \(q=(d+h)^{-1}, y=\ell b k,\ x=kcu\). Define \(f'=\ell f-yh,\ j'=ju-hx,\ e'=(\ell e-yj)u-f'x\). Thus \(e',f',j'\) are the three low-touching blocks after the transformation in (P18). Adding the perturbation to the reference changes \(y,x\) to \(y+f'q,x+qj'\). The perturbed \(S\), using the same multipliers, is exactly
\[
 S'=S+e'-f'qj'.
\]
These are (P24) for the soft perturbation, and the corresponding identities for the hard perturbation. In particular the term containing \(q\) has the **new** high inverse.

Take the hard perturbation in P6, so \(S={\cal S}_{\xi+\eta}, B=A(\psi)\), now using the letter \(e\) only for the bare low block. Write
\(t=S^{-1}e', v'=-S^{-1}f'qj', w'=S^{-1}E_*\).
The theorem `Pressure.Block.schur_displacement` uses \(0\le\delta\le1,\ r,\epsilon\ge0\) with
\[
 \begin{gathered}
 \|e\|_2\le r,\qquad
 \|e^2\|_2,\ \|t-e\|_2,\ \|v'\|_2\le\delta r,\qquad
 \Re\operatorname{tr}(v'+fj)\le\delta r^2,\\
 \|w'\|_2,\ \Re\operatorname{tr} w'\le\epsilon .
 \end{gathered}
\]
It gives the estimate even at a zero of the determinant,
\[
 |\det(S'+E_*)|^2 e^{\Re\operatorname{tr}B^2}
 \le |\det S|^2
 \exp\left(2\Re\operatorname{tr} t+\Re\operatorname{tr} h^2+
      110\delta r^2+\epsilon(2+72r+12\epsilon)\right).
\]
Here \(e\) in exponents denotes the base of the natural logarithm. Indeed (P31) uses the error \(t-e+v'+w'\), and its contribution after doubling the logarithm is at most \(12(3\delta r+\epsilon)(3r+\epsilon)\). Add \(2\delta r^2+2\epsilon\) and use \(\delta\le1\). The trace of the free square has the exact cross term \(2\operatorname{tr}(fj)\). In P6, (P26),(P28)–(P30) give these hypotheses with \(r=C_z\|\psi\|_2,\ \delta=g^{.06}\), enlarging the logarithmic prefactor in \(r\). This uses \(\|\Omega_e\|\le2\) in the notation of P5 and the identity \(t-e=S^{-1}(e'-e)+(S^{-1}-I)e\) here. For the \(\epsilon\) terms use the arbitrary power accuracy in P2.2, including a dimension factor for trace. Thus the estimate is sufficient for (P3).

### P9.2 Conditional entropy cost

`Pressure.Cost.pressure_bound` uses an arbitrary probability space carrying the coupling of P1. Use whitened coordinates \(X_i,Y_i\) for the hard Gaussian input and transported output and \(J_i\) for the derivative in coordinate \(i\) of the successive increasing transports. Put
\[
 d^2=\sum_i(Y_i-X_i)^2,\quad
 C_{\rm tr}=\sum_i\{X_i(Y_i-X_i)-J_i+1\}.
\]
The inputs are \(J_i>0\) almost surely, the density and integration-by-parts identities
\[
 R-Z=H+\sum_i ((Y_i^2-X_i^2)/2-\log J_i),\qquad
 \mathbb E C_{\rm tr}=0,\quad \mathbb E H\ge0,
\]
and an upper bound \(R\le F_0+b_0d+d^2/8+E_0\) almost surely, with \(H,C_{\rm tr},d^2,F_0,b_0^2,E_0\) integrable. The conclusion is
\[
 Z+\tfrac14\mathbb E d^2\le\mathbb E F_0+2\mathbb E b_0^2+\mathbb E E_0 .
\]
The proof uses \(J_i-1-\log J_i\ge0\) pointwise and \((d-4b_0)^2\ge0\).

**Proved (application).** Here \(Z=\log\mathbb E_{\gamma_w}e^R\), and \(H\) is the log density ratio for the soft marginal. The above identities follow from P1 and the chain of scalar changes of variables. Integrability of the derivatives in \(C_{\rm tr}\) follows also by their positivity and conditional integration by parts, since \(X_iY_i\) is integrable by the marginal second moments. Take \(F_0\) to be the scalar polynomial in (P4) and \(b_0\) the dual norm of its indicated linear comparison in (P4), plus \(C\sqrt{\cal V}g^{3/2}\). Put the scalar error \(C{\cal V}g^3\) into \(E_0\), adding \((R^++|F_0|)\) there on the exceptional event only. The integrability, the exceptional cost and the coefficient \(1/8\) for \(d^2\) follow from P1. The mean estimates in (D2) now give (T22), as in P1. This version also bounds the mean squared displacement if a lower estimate on \(Z\) is available.

