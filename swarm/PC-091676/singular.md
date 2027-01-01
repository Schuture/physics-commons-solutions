# A necessary and sufficient law for arbitrarily close simple poles

**Status. Proof.** The exception in [pairs.md](pairs.md) can be handled without any model for the clusters. Replace individual log magnitudes in the inverse theorem by log **singular values** within small spectral boxes. The prescription then characterizes success even for arbitrarily close poles. The computation is on the global scattering data alone. The output being characterized is ordinary window spectroscopy of the physical field. We give an ordered-limit theorem in exact arithmetic, a [single-grid implementation](#6-one-grid-per-list), and an [extension to multiple roots](#7-pole-multiplicities). Near coincidences may make the matrices very ill-conditioned.

## 1. Statement

Use the bounded subcritical target of [transfer.md](transfer.md), the energy upper bound of [prefix.md](prefix.md) and the notation \(m,V=Gm,\Phi_U=G F_0(U)\). For any sequence of full-line \(L^2\) launches select distinct simple eigenvalues \(z_i\) in a fixed compact \(D\Subset\mathbb H\), with
\[
                 L^{-1}\sum_i\delta_{z_i}\Longrightarrow m\,dA.
\]
Use their nonzero normings \(b_i\) in the convention of [inverse.md](inverse.md). No logarithmic bound such as (I1) is assumed.

Take a grid of half-open squares \(Q\) of side \(h\) parallel to the coordinate axes. Use e.g. \(h=2^{-k}\) and corners in \(h\mathbb Z^2\). For each nonempty box let \(z_Q\) be its center with height \(\eta_Q\). Use sufficiently small \(h\) that occupied boxes are strictly inside \(\mathbb H\). Form the Hermitian matrix and the diagonal multiplication operator on that box
\[
         C_{ij}=\frac{i}{z_i-\bar z_j},\qquad
         M_b=\operatorname{diag}(b_i)_{z_i\in Q}.
\]
In the numerator of \(C\), \(i=\sqrt{-1}\). This matrix is positive definite by the Gram integral of the distinct decaying exponentials. Equip the value vectors with norm \((u^*C^{-1}u)^{1/2}\) and take the singular values \(\sigma_j\) of \(M_b\) in this norm. Equivalently they are the ordinary singular values of \(C^{-1/2}M_b C^{1/2}\). Define
\[
       \nu_{L,h}=\frac1L\sum_Q\sum_{j=1}^{n_Q}
          \delta_{(z_Q,\log\sigma_j/(2\eta_Q L))},\qquad
                  n_Q=\#\{i:z_i\in Q\}.                               \tag{S1}
\]
The mark may be very large. Use the compactification \([-\infty,\infty]\) with topology given by \(\arctan\), and a common compact rectangle containing the occupied boxes. Write \(d_{\rm w}\) for any distance metrizing weak convergence of finite measures there, for example the bounded Lipschitz metric.

**Theorem.** The following three statements are equivalent.

* The scalar launch scan (Y1) of [prefix.md](prefix.md) succeeds.
* The macroscopic launch and propagated measurements for all windows are as in (R3)–(R4) of [transfer.md](transfer.md).
* With \(h_U(z)=U-(\Phi_U(z)-V(z)/2)/\eta\) and
\[
         \nu_*=[(z,U)\mapsto(z,h_U(z))]_\#
                     (f_0(U,z)\,dA(z)\,dU),
\]
the following global-data test holds:
\[
             \boxed{\quad\lim_{h\downarrow0}
               \limsup_{L\to\infty}d_{\rm w}(\nu_{L,h},\nu_*)=0.\quad} \tag{S2}
\]

Here \(h\downarrow0\) can be taken along the indicated dyadic sequence. The first two assertions are equivalent by the scan theorem. In particular the new criterion is intrinsic to the launch and independent of any given joint sampling law. The centered collision correction in \(\nu_*\) is unchanged.

## 2. Elementary matrix estimates

For functions with values at the nodes use \(M_g=\operatorname{diag}(g(z_i))\) on a single box. All these operators commute. For \(\beta_a(z)=(z-a)/(z-\bar a)\), \(a\in\mathbb H\), the direct identity
\[
 (C-M_{\beta_a} C M_{\beta_a}^*)_{ij}
       =\frac{2\Im a}{(z_i-\bar a)(\bar z_j-a)}
\]
uses the ordinary conjugate transpose in the displayed coordinates. Thus \(C^{-1/2}M_{\beta_a}C^{1/2}\) is a contraction and all but at most one singular value equal one. The last singular value is \(\prod_i|\beta_a(z_i)|\) by the absolute determinant. The product of \(j\) such operators is an isometry on a subspace of codimension at most \(j\), by imposing at most one linear constraint before each successive multiplication.

Fix \(0<\epsilon<1/4\). Write \(Q_c\) for the closed square enlarged outward on each side by \(c h\). For a function analytic on a neighborhood of \(Q_\epsilon\), Cauchy's formula and the preceding estimate give
\[
  \|M_g\|\le C_0(C_0/(\epsilon h))^{n_Q}
                      \sup_{\partial Q_\epsilon}|g|.                   \tag{S3}
\]
Indeed the diagonal resolvent with entries \(1/(u-z_i)\) equals \((I-M_{\beta_u}^{-1})/(u-\bar u)\) for \(u\) on this contour. Its norm is bounded using the product formula and \(|u-z_i|\ge\epsilon h\), with all heights uniformly bounded away from zero. Integrate the resolvent around the contour. The constant \(C_0\) is uniform on a fixed compact enlargement of \(D\). In particular, for fixed \(h\), the limiting upper cost in \(L^{-1}\log\) in (S3) is at most \(C_1 h^2\log(C_0/(\epsilon h))\) because \(n_Q/L\to\int_Q m\,dA\). The same bound works for the reciprocal of any analytic function free of zeros on that square.

## 3. A local inequality for any joint limit

Fix a launch cut \(U\). Pass to a subsequence in \(L\) along which
\[
             -L^{-1}\log\|l(LU)\|\to P,\qquad
             -L^{-1}\log\|r(LU)\|\to R
\]
in local area \(L^1\). Here \(P,R\) are nonnegative superharmonic and \(P+R\le V\) a.e., by compactness and the determinant. Indeed the energy and full-transmission limits follow from the selected global spectra alone as in [inverse.md §2](inverse.md), first paragraph, without the row condition. Write \(\lambda_P=-\Delta P/(2\pi),\lambda_R=-\Delta R/(2\pi)\). We may choose unit linear functionals of the two columns, constant in the spectral variable but allowed to depend on \(L,U\), for which the resulting analytic scalar functions have the same log limits as the norms. For instance for a uniform complex unit functional the squared projected modulus divided by squared norm is uniform on \([0,1]\), by normalizing two independent circular Gaussians. The expected additional negative scaled log integrated on a compact rectangle enclosing \(D\) is thus its area divided by \(2L\). Choose projections with integrated loss at most twice this value. It suffices to work on a slightly enlarged rectangle in what follows. In particular the scaled scalar zero measures converge there to the respective \(\lambda\)'s by distributional differentiation.

Suppose also that the measures (S1) converge for each fixed mesh on a sequence \(h\downarrow0\), to \(\nu_h\), and \(\nu_h\to\nu\). Such limits exist after extractions, by compactness and countability. The first marginal of \(\nu\) is \(m\,dA\), by testing with functions of the spectral variable alone. Denote the disintegration in the second coordinate by \(\nu_z(dy)dA(z)\), with total conditional mass \(m(z)\).

**Local bound.** At almost every \(z\) in the rectangle, writing
\[
                      a_U(z)=U+\frac{R(z)-P(z)}{2\eta},
\]
the absolutely continuous densities of the two Riesz measures satisfy
\[
 \frac{d\lambda_P^{\rm ac}}{dA}(z)\ge\nu_z([-\infty,a_U(z))),\qquad
 \frac{d\lambda_R^{\rm ac}}{dA}(z)\ge\nu_z((a_U(z),+\infty]).           \tag{S4}
\]
No upper bound on clustering has entered the estimates.

### 3.1. Singular directions versus zeros on a box

We detail the first inequality. At a Lebesgue point \(z_0\) of both log limits use \(P_0=P(z_0), R_0=R(z_0), \eta_0=\Im z_0\). Fix a finite \(y<a_U(z_0)\), so
\[
                 2\eta_0(y-U)-R_0<-P_0 .
\]
Fix \(\tau>0\) smaller than one tenth of the gap. Restrict to a small neighborhood of \(z_0\) where replacing \(\eta_0\) by any heights of a center and a contour point in the two terms \(2\eta_0 y-2\eta_0 U\) costs at most \(\tau\). Use the scalar projection \(g\) chosen for \(l\) and the **same** projection \(f\) applied to \(r\), so \(|f|\le\|r\|\). At each node
\[
                   M_g=-M_b M_{\exp(2izLU)} M_f .                    \tag{S5}
\]

Call a box good if
\[
  \int_{Q_{2\epsilon}}\big(|P-P_0|+|R-R_0|\big)\,dA
                       < \tfrac18 \tau\epsilon^2 h^2 .                \tag{S6}
\]
Use \(L\to\infty\) first for each fixed mesh. On a good box, the supremum of \(|f|\) on \(\partial Q_\epsilon\) is at most \(\exp[L(-R_0+\tau)]\) for all sufficiently large \(L\). Indeed apply the submean inequality to the log of the right column norm on disks of radius \(\epsilon h/2\) and use (S6) and local \(L^1\) convergence. For the left function divide \(g\) by all Blaschke factors of its zeros in \(Q_{2\epsilon}\), with multiplicities. Call the quotient \(g_0\). It has modulus at most one everywhere upstairs, and its negative scaled log is harmonic on the interior of that square, bounded a.e. from above by that of \(g\). The same disk means give
\[
            \sup_{\partial Q_\epsilon}|1/g_0|
                          \le\exp[L(P_0+\tau)] .
\]
These estimates are simultaneous for the finitely many boxes of each fixed mesh in the compact.

For sufficiently small \(h\) the cost of each (S3) in scaled logs is at most \(\tau\) eventually. On the subspace of right singular vectors of \(M_b\) with marks at most \(y\), use commutation to apply \(M_b\) first in (S5). The scaled log of the maximum amplification there is at most
\[
       2\eta_0(y-U)-R_0+4\tau < -P_0-2\tau .
\]
The costs include changing heights, the upper bound for \(f\) and two applications of (S3). But multiplication by the removed Blaschke product preserves norm on a subspace of codimension at most the number of zeros removed. On this latter subspace \(\|M_g u\|\ge e^{-L(P_0+2\tau)}\|u\|\), by the inverse estimate on \(M_{g_0}\). The two subspaces have trivial intersection. Thus the number of singular marks at most \(y\) on the box is at most the number of scalar zeros in \(Q_{2\epsilon}\).

For the other direction of (S4) take the chosen scalar projection of \(r\) and the same projection on \(l\). Interchange sides in (S5), using \(M_b^{-1}\) and \(\exp(-2izLU)\). Its small singular values are the reciprocals of the large singular values of \(M_b\). For \(y>a_U(z_0)\) we have \(2\eta_0(U-y)-P_0<-R_0\). This gives the analogous count bound for marks at least \(y\).

### 3.2. Removing the enlargement

For precision we pass from these box inequalities to densities. Use points \(z_0\) also satisfying measure differentiation for both Riesz measures, including zero density of their singular parts, Lebesgue differentiation of their absolutely continuous densities, and differentiation of the \(\nu\) marginals restricted to \(Y<y\) or \(Y>y\) for all rational \(y\). These requirements exclude only a null set.

Fix rational \(y<a_U(z_0)\) and a small open disk \(B_r\) centered there. Sum over boxes with centers in this disk. The bad boxes contribute in the \(L\to\infty\) upper limit at most
\[
    \frac{C}{\tau\epsilon^2}\int_{B_{2r}}
                (|P-P_0|+|R-R_0|)\,dA =o_{r\downarrow0}(r^2)
\]
for each fixed \(\epsilon,\tau\) and \(h\ll r\). Indeed their total limiting mass is at most \(\|m\|_\infty\) times their area, and the enlarged squares have bounded overlap. For good boxes use the zero count bound and take upper limits on the **closed** squares, getting a sum of \(\lambda_P(Q_{2\epsilon})\). By the same finite overlap the contribution of the singular part is \(o_r(r^2)\). The absolute error made by replacing the ac density on all such squares by its value \(\lambda'_P(z_0)\) is \(o_r(r^2)\) as well. The main sum is bounded by
\[
             (1+4\epsilon)^2\lambda'_P(z_0)\, |B_{r+2h}|.
\]
All errors are uniform for \(h\ll r\) after the \(L\)-limit. By the open-set inequality of weak convergence first in \(L\), then in \(h\), these upper bounds apply to \(\nu(B_r\times[-\infty,y))\) with the main term using \(r\) in place of \(r+2h\). Divide by \(|B_r|\), send \(r\downarrow0\), then \(\epsilon\downarrow0\), then rational \(y\uparrow a_U(z_0)\). This proves the first half of (S4). The other follows with \(Y>y\) and \(y\downarrow a_U(z_0)\).



## 4. Proof of the equivalence

**Sufficiency.** Suppose (S2) holds. At any rational cut take an arbitrary subsequence with the two column limits, then further subsequences with the joint limits in §3. The outer limit of (S1) must be \(\nu_*\). This measure has bounded density in its second coordinate conditionally in the sense \((\nu_*)_z(dy)=H_y(y,z)dy\), where \(H\) is the centered launch cumulative of the paper. There are no ties. Thus (S4) gives
\[
       \lambda_P\ge H(a_U(z),z)dA,\qquad
       \lambda_R\ge[m(z)-H(a_U(z),z)]dA .
\]
Each nonnegative superharmonic limit dominates the Green potential of its Riesz measure. These two bounds exhaust \(P+R\le V=Gm\). Therefore \(P=G[H(a_U,\cdot)]\), \(R=V-P\) a.e., using the pointwise argument \(a_U(z)\) inside the density. This gives continuous representatives and the equation becomes
\[
       a_U= U-K[H(a_U,\cdot)-m/2].
\]
Uniqueness by the Green energy argument in [the paper](paper/main.tex) gives \(a_U=h_U\), \(P=\Phi_U\), \(R=V-\Phi_U\). Every subsequence has the same limits, giving (R2) and thus the full measured transport conclusion.

**Necessity.** Suppose the launch scan succeeds. The limits at all rational \(U\) are then \(\Phi_U,V-\Phi_U\) by (R3), along the full sequence. If (S2) fails, choose a sequence of meshes decreasing to zero and at each fixed mesh a cluster point \(\nu_h\) in the \(L\)-limit staying a fixed positive weak distance from \(\nu_*\). Take a convergent subsequence of these cluster points as \(h\downarrow0\), with limit \(\nu\). The subsequences of \(L\) used to realize \(\nu_h\) may differ for different meshes. This is allowed in (S4) because all the column limits are the same and the box argument first passes to the limit at each **fixed** mesh. Hence for all rational \(U\), simultaneously at a.e. \(z\),
\[
      \nu_z([-\infty,h_U(z)))\le F_0(U,z)
                          \le\nu_z([-\infty,h_U(z)]).
\]
By approaching each real \(U\) from both sides through rationals and using continuity and strict increase of \(h_U\) in space, the two cumulatives agree with \(F_0\). Sending \(U\to\pm\infty\) also excludes infinite marks. Thus \(\nu=\nu_*\), a contradiction. This finishes the proof.

## 5. How to interpret the singular values

**Regular lists.** The simple formula in [inverse.md](inverse.md) is recovered at the level of the joint measures under (I1). Here is a direct comparison. For fixed mesh and all sufficiently large \(L\), discard the \(o(L)\) exceptional rows chosen as in (I3), and work on each box. The smaller problem after deleting \(r\) nodes is a quotient of the original value space by the coordinate subspace supported on those nodes. Indeed the minimum of \(u^*C^{-1}u\) under prescribed values on the retained indices is the inverse-Gram form for that principal submatrix, by completing the square or Lagrange multipliers. Since multiplication preserves the discarded subspace, the quotient operator is the compression to its orthogonal complement. At any positive threshold the number of singular values greater than the threshold falls by between zero and \(2r\). This follows from the maximal dimension of a subspace on which gain is strictly greater than the threshold. For the lower bound intersect it with the retained orthogonal complement and its inverse image, losing at most \(2r\) dimensions.

On the retained list, the Cauchy determinant, or orthogonal projection of one kernel away from the rest, gives
\[
      (C^{-1})_{ii}=2\eta_i
                \exp\left(2\sum_{j\in Q,\ j\ne i}G(z_i,z_j)\right).
\]
Indeed the determinant is \(\prod_i(2\eta_i)^{-1}\prod_{i<j}|\beta_j(z_i)|^2\) by the Cauchy identity, so take a principal minor divided by this determinant. Bound both \(\|C\|_2\) and \(\|C^{-1}\|_2\) by their traces. By (I3)–(I4) on these finitely many original boxes the maximum of the row sums in this display, divided by \(L\), has limsup \(O(h^2(1+|\log h|))\) by bounded limiting density. Deletion only decreases this bound. Thus the logarithm of the condition number of \(C^{1/2}\) divided by \(L\) has the same upper bound in the limit. The singular values of \(C^{-1/2}M_b C^{1/2}\) differ from the sorted \(|b_i|\) by factors between this condition number and its reciprocal, by the singular-value min-max characterization. Changing \(z_i\) to \(z_Q\) and \(\eta_i\) to \(\eta_Q\) in the resulting marks costs \(O(h)\) in the compactified metric, uniformly even for large log positions. The deletion cost in cumulative measures summed over all boxes is \(o(1)\), hence also negligible on continuous tests by uniform approximation with step functions in the compactified mark. This proves the comparison.

**One nearly coincident pair.** For the pair (P1) of [pairs.md](pairs.md) in a box by itself, remove the common norming factor. The squared singular values have product one and sum
\[
            2+\frac{4\eta^2}{\alpha^2}|1-e^{i\theta}|^2 .
\]
Compute the trace of \(C^{-1}M C M^*\) with \(M=\operatorname{diag}(1,e^{i\theta})\) to verify this identity. The two log shifts at height \(\eta\), divided by \(2\eta L\), tend to \(\pm(d-k)_+\). The full many-pair conclusion was proved separately by the residue argument there. In a general gas one should use the entire box matrix in (S1).

**Scope.** Neither endpoint measurement of the field requires computing these singular values. The role of (S2) is to characterize discrete-data synthesis and precisely locate the limitation of individual log coordinates. Taking the box size to zero at fixed \(L\) first would put distinct poles in different boxes and would give a false criterion by the close-pair example. The extension to actual multiple roots needs higher scattering data as explained in §7. Loss of leading energy into radiation and a common finite tolerance on highly clustered data are outside this result.


## 6. One grid per list

**Proved refinement.** The order of limits in (S2) can be implemented by a single data-dependent grid for each finite list. This also shows that a special alignment of clusters with grid lines is unnecessary. Fix any \(A>\|m\|_\infty\). For each \(L\) choose the largest integer \(k\ge1\) for which **every** half-open dyadic square of side \(2^{-2k}\) contains at most \(A L\,2^{-4k}\) selected poles. For a nonempty list the search terminates because this bound eventually falls below one. The condition holds at all coarser scales if it holds at a finer scale. Every fixed \(k\) eventually passes by weak convergence and null-area boundaries, so this choice exists eventually and \(k\to\infty\). Use \(h_L=2^{-k}\) in (S1). Thus the **test for choosing** the boxes counts poles at side \(h_L^2\), while the **singular values** use boxes of side \(h_L\).

Then the three equivalent conditions of §1 are also equivalent to
\[
                         \nu_{L,h_L}\Longrightarrow \nu_* .            \tag{S7}
\]
This does not assert that there is an \(L\)-independent numerical tolerance for computing the singular values.

**Proof.** We prove (S4) for every simultaneous subsequential limit of the marked measures and the two column log functions. This suffices by §4, using ordinary subsequences instead of the two extractions. Write \(h=h_L\). Each box has at most \(A Lh^2\) nodes. For a fixed \(0<\epsilon<1/8\), discard in each box the nodes within \(2\epsilon h\) of its edges. At most \(C A L h^2(\epsilon+h)\) nodes are discarded per box by covering the strips by the smaller squares of side \(h^2\). The number of singular marks below any given threshold on the whole box exceeds that on the retained nodes by at most twice the number removed, and likewise above a threshold. This follows from the quotient argument of §5, applied also to the inverse for small singular values, with the **same** center used for the mark. Bounds with weak inequalities follow by limits of thresholds. 

In §3.1 use as contour the square at distance \(\epsilon h\) **inside** the original box. For the retained nodes (S3) still holds by the same contour argument. Its scaled log cost vanishes uniformly since \(h^2\log(C_0/(\epsilon h))\to0\). For the left scalar divide by the factors of all zeros in the **open original box**, which has the contour in its interior. In (S6) use the original box and the *finite* scaled negative log of \(|g|\) in place of \(P\), and that of \(\|r\|\) in place of \(R\). The disk estimates on the contour then hold directly. This gives the same dimension comparison on the retained nodes in each good box. The other inequality uses the opposite choice of projections.

For all the boxes centered in \(B_r\), the cost of discarded strips in scaled counts is \(O(A(r+h)^2(\epsilon+h))\). The cost of bad boxes in the upper limit as \(L\to\infty\) is bounded by
\[
       \frac{C A}{\tau\epsilon^2}
         \int_{B_{2r}}(|P-P_0|+|R-R_0|)\,dA
\]
by local \(L^1\) convergence and the uniform bound on box masses. Now the open squares used for zero counting are disjoint. For every \(\rho>0\) eventually they are contained in the closed disk of radius \(r+\rho\) about \(z_0\). Take the upper limit on that disk using convergence of the scalar zero measures, then let \(\rho\downarrow0\). Differentiate at \(z_0\) as in §3.2 using closed disks for the upper bound and open disks for the lower one. The only additional term in the density inequality is at most \(C A\epsilon\). Let \(\epsilon\downarrow0\). This proves (S4) and the asserted single-grid criterion.

## 7. Pole multiplicities

**Proved extension.** The spectral-box theorems (S2) and (S7) also admit higher multiplicities if one includes the corresponding Taylor coefficients. For any zero of order at least \(r\) one can select its first \(r\) orders. Count with those multiplicities in the hypotheses, in the mesh choice, and in (S1). At the point \(z_i\), use as coordinates the Taylor coefficients of degrees \(0,\ldots,r_i-1\) of an analytic function. Write \(J\) for the map taking these coefficients over the box. Use the Gram matrix
\[
 C_{(i,a),(j,b)}=\left.
   \frac{\partial_z^a\partial_{\bar w}^b}{a!\,b!}
          \frac{i}{z-\bar w}\right|_{z=z_i,w=z_j}
\]
and replace diagonal multiplication by the lower triangular blocks of multiplication of Taylor series truncated to the selected orders. The data for \(M_b\) are the Taylor coefficients at each point of the unique proportionality germ modulo \((z-z_i)^{r_i}\) satisfying \(l=-b e^{2izx}r\) to these orders at launch. These are obtained by taking the ratio in any component where \(r\) is nonzero. The determinant vanishing to order at least \(r_i\) gives the other component equation. The constant coefficient is nonzero and the germ does not depend on \(x\), by the common invertible spatial transfer of the unnormalized columns.

For verification of the proof, \(C\) is the Gram matrix of the decaying exponentials times monomials, with the stated Taylor factors. Independence follows for example by taking Laplace transforms, which give distinct principal parts. Applying the same derivatives to the two-variable Blaschke identity of §2 shows \(C-M_{\beta} C M_{\beta}^*\) still has rank one, since differentiation in the two variables gives the outer product of the two derivative lists. The determinant of the multiplier is the product of the constant coefficients with the selected multiplicities. The contour argument is unchanged because integration of the jets of \(1/(u-z)\) gives the Taylor coefficients in Cauchy's formula. Equation (S5) holds as an equality of the truncated series multipliers. For §6 the discarded nodes are removed in whole blocks, so the quotient proof applies. Finally the full determinant log bound in [inverse.md §2](inverse.md) divides out factors with multiplicity. All subsequent arguments depend only on these identities, yielding both criteria. This extension requires genuine higher discrete data. Repeating the constant \(b_i\) as a diagonal entry would in general omit information.

