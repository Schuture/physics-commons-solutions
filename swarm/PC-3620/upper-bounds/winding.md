# A winding obstruction for scalar gratings in the plane

**Proved.** In dimension two, Fourier support confined to very short transfers and near or beyond backscattering gives a power better than \(4/3\), without assuming any angular distribution. A quantitative angular condition on a narrow ring of backscattering vectors gives a square upper bound up to one logarithm in the equally spaced grating regime. In particular, the simplest 2D coverage argument by superposing backscattering sinusoids with comparable amplitudes and spacings cannot attain the guessed \(4/3\) power. This result uses a determinant winding of the whole subspace below the gap. It is independent of the other upper bounds except for the normalization and basic Fourier facts of [NOTES.md](NOTES.md).

## 1. Statements [proved]

Use the centered coordinates of (1) there, \(W=\delta V\), and write \(w\) for the width of this gap. Take \(0\le s,d\le1\). If
\[
              W_q=0\quad\text{unless}\quad
                       |q|\le s\quad\text{or}\quad |q|\ge2-d ,
\]
then
\[
                w\le2^{30}\delta\left(s+\sqrt{d+\delta}\right).
                                                                    \tag{V1}
\]
In particular \(s=\sqrt\delta,\ d=\delta\) give power \(3/2\). The result applies to arbitrary very high frequencies, including infinitely many.

Here is a second version. For \(0<r\le1/4\), assume
\[
 \begin{split}
 &|W_0|\le r^2,\qquad
    W_q=0\ \text{for }q\ne0\ \text{unless}\ \big||q|-2\big|\le r^2 ,\\
 &\sum_{\substack{q\ne0\\ q/|q|\in I}} |W_q|
                  \le r h
       \quad\text{for every arc } I\text{ of length } r\le h\le1 .
 \end{split}                                                     \tag{V2}
\]
Here \(h\) is in radians. Then
\[
                w\le 2^{160}r^3\log_2(2/r).                     \tag{V3}
\]
For example, take \(N\) gratings and suppose the \(2N\) signed vectors have mutual angular spacings at least \(c_1/N\), distances in radius from 2 at most \(C_1/N^2\), and coefficients in \(W\) of size at most \(C_1/N^2\), with zero mean and no other frequencies. Then \(r=C_2/N\) works for sufficiently large \(N\), for a constant \(C_2\) depending only on \(c_1,C_1\). Indeed an arc contains at most \(1+Nh/c_1\) points. The width is at most \(C_3 N^{-3}\ln(2N)\). In terms of contrast, this includes \(N\) comparable to \(\delta^{-2/3}\) with Fourier coefficients of \(V\) of size \(O(N^{-1/2})\). No condition on their phases or on the reciprocal mesh is needed. For both versions all support and angle conditions concern the actual normalized medium at the given gap.

All assertions in §§2–5 are **proved**.

## 2. A necessary change of direction in the occupied subspace

For reciprocal lattice \(\Gamma\), work on \(\ell^2(\Gamma)\), with
\[
   H(k)=H_0(k)-W,\quad H_0(k)_{nn}=|k+n|^2-1,\qquad
   P(k)={\bf1}_{(-\infty,0)}(H(k)).
\]
The \(W\) here is the convolution matrix. Write \(g=\operatorname{dist}(0,\sigma(H))>0\) in the full space, so \(g\le\delta\), \(w\le4g\) by (1). In fact \(g\le\|W\|\) by the same packet test. On **every** fibre \(\|H(k)v\|\ge g\|v\|\), by the integrated inequality on all finite rational vectors times indicators of measurable sets, continuity in \(k\) on these vectors, then graph density. The common diagonal domain, self-adjointness and compact resolvent follow from the diagonal by bounded perturbation and the resolvent identity. The projections \(P(k)\) are finite rank and norm continuous. Indeed \(H(k')-H(k)\) times a fixed resolvent of \(H(k)\) is \(O_k(|k'-k|)\) locally, by the diagonal formula and bounded perturbation. Thus resolvents vary continuously on a fixed contour enclosing the negative spectrum, which is uniformly bounded below, and integration on it gives the projection by spectral calculus. Its rank is locally constant, since projections at distance less than one map injectively from the range of either to that of the other by projection.

In complex notation on the plane let
\[
   u(p)=\frac{(p_1+i p_2)^2}{|p|^2},\qquad
               U(k)_{nn}=u(k+n),\qquad k\notin\Gamma .
\]
It is important that \(u(-p)=u(p)\). We have the following obstruction for \(\delta\le1/64\):
\[
               \sup_{k\notin\Gamma}\|[P(k),U(k)]\|>1/2 .         \tag{V4}
\]
Suppose the supremum is at most \(1/2\). Then
\[
                    D(k)=\det(I-P(k)+P(k)U(k)P(k))
\]
is nonzero. This is the finite determinant on the range of \(P\) with identity on the orthogonal complement. On that range the norm of the component of \(Uv\) outside the range is at most \(\|v\|/2\), so the least singular value of the operator in the determinant is at least \(\sqrt3/2\). The determinant is continuous off \(\Gamma\), by local norm continuity of \(U\) there and a continuous choice of basis obtained by projecting and orthonormalizing a fixed basis locally. Translation by \(\Gamma\) relabels the matrices, so the determinant is periodic.

We spell out the winding argument. A nonvanishing continuous complex function along a closed path has integer winding, computed by adding increments of argument on a subdivision fine enough that the image of each piece is contained in a disk of radius less than its center's modulus. On such a disk one takes a continuous argument, for instance after rotation into the right half-plane. Refinement gives the same sum and the sum is a multiple of \(2\pi\) by closure. The integer is locally constant under uniform perturbations through nonvanishing functions, by using the same subdivision and disks for sufficiently small changes. Thus it is invariant throughout continuous deformations on a compact parameter interval. On the boundary of the centered reciprocal parallelogram the winding of \(D\) is zero, since opposite sides traverse identical values in opposite order. Radial interpolation of that boundary to a sufficiently small positively oriented circle about the origin avoids every lattice point. The winding on the circle must therefore be zero.

Let \(b\) denote the unit vector at the zero index. We have \(\|(1-P(0))b\|\le\delta\) since \(\|(H(0)+1)b\|\le\delta\). Replace \(P(0)\) by \(P_*\) with \(P(0)b/\|P(0)b\|\) replaced in its range by \(b\), preserving the orthogonal remainder of the range. This changes the projection in norm by at most \(2\delta\), by the two-vector formula for rank-one projections, or by diagonalizing on their span. On the small circle replace \(P(k)\) by this constant \(P_*\), and \(U(k)\) by \(U_*(k)\) with entries \(u(n)\) for \(n\ne0\) and \(u(k)\) at zero. The change in the matrix in the determinant is at most
\[
             3\|P(k)-P_*\|+\|U(k)-U_*(k)\|\le 6\delta+o(1)
\]
as the radius tends to zero. Here the nonzero lattice vectors are bounded away from zero. Linear interpolation of the two matrices thus stays invertible. Determinants on this interpolation are unambiguous since the matrices differ from identity by uniformly bounded rank. For instance for rank \(\le m\) perturbations \(X\), one can compute \(\det(I+X)\) on any finite subspace containing the ranges of \(X,X^*\). For continuity compare any two perturbations on a common such subspace of dimension at most \(4m\), using ordinary continuity of determinants with bounded entries there. The new determinant splits off the factor \(u(k)\) on \(b\), with a constant nonzero complementary determinant. Its winding is two. This contradiction proves (V4).

## 3. Resolvents and the first bound

Write \(R_y=(H(k)-iy)^{-1}\). We have
\[
           [P,U]=\frac1{2\pi}\int_{\mathbb R}
                            R_y[H,U]R_y\,dy .                    \tag{V5}
\]
Indeed integrating the resolvent itself symmetrically and dividing by \(\pi\) converges strongly to \(\operatorname{sgn} H\) by the scalar integral and bounded convergence. Use \(P=(1-\operatorname{sgn}H)/2\) and the inverse commutator identity. The integral in (V5) converges in norm since \([H,U]=-[W,U]\) and \(\|R_y\|\le(g^2+y^2)^{-1/2}\).

We use radial groups with bottom width \(v\in(0,1]\). Let \(b\) run through \(v,2v,4v,\ldots\) up to the first value at least one. The projections \(Q_b\) group the free energies by \(|H_0|\le v\) at the bottom and \(b/2<|H_0|\le b\) next, omitting the upper bound for the last group. If \(v=1\) take the whole space as one group. For \(|y|\le1\), put
\[
 z=(g+|y|) R_y f,\qquad \|f\|\le1 .
\]
Then \(\|z\|\le\sqrt2,\ \|H z\|\le g+|y|\). For (V1) take \(v=\max(\delta,|y|)\). We have \(\|Q_b z\|\le 8v/b\), by \(\|H_0 z\|\le g+|y|+\sqrt2\delta\) on the nonbottom groups.

For \(b,c\) in this partition, the support condition of (V1) implies
\[
             \|Q_b [W,U] Q_c\|
              \le 2^{12}\delta(s+\sqrt d+\sqrt b+\sqrt c).       \tag{V6}
\]
Indeed if \(\max(b,c)\ge1/8\) the bound \(2\delta\) suffices. Otherwise for a nonzero entry at momenta \(p,p'\) within these bands, either \(|p-p'|\le s\), or
\[
         |p+p'|^2=2|p|^2+2|p'|^2-|p-p'|^2
                          \le 2b+2c+4d .
\]
Since both radii are at least \(1/2\), and \(u\) is even, the chord distance of the phases \(u(p),u(p')\) is at most \(\rho=16(s+\sqrt d+\sqrt b+\sqrt c)\). To pass from this support property to operator norm, if \(\rho<1\) partition the **phase circle** into equal arcs of length between \(\rho\) and \(2\rho\). Each row or column arc meets at most seven others across the mask, since chord distance at most \(\rho\) implies arc distance at most \(2\rho\). On such a pair subtract a common phase from both occurrences of \(U\) in the commutator, costing at most \(12\rho\|W\|\) in block norm. Summing by Cauchy–Schwarz over the at most seven neighbors costs a further factor at most seven. For \(\rho\ge1\) use the direct bound. This proves (V6) even for infinite support.

Since \(\sum_b v/b\le2\) and \(\sum_b\sqrt b\, v/b\le4\sqrt v\), the two resolvents in (V5) give
\[
              \|R_y[H,U]R_y\|\le
               \frac{2^{23}\delta(s+\sqrt d+\sqrt v)}{(g+|y|)^2}.
\]
Here use \(R_y^*=R_{-y}\) for the test on the left. For \(|y|\ge1\) use \(2\delta/y^2\). Splitting at \(\delta\) and using \(g\le\delta\) gives
\(\int_0^1\sqrt{\max(\delta,y)}(g+y)^{-2}dy\le3\sqrt\delta/g\).
Thus (V4)–(V5) and \(w\le4g\) prove (V1) with room. For \(\delta>1/64\) it already follows from \(w\le4\delta\).

## 4. Angular mass on a ring

Assume (V2). The total mass of coefficients is at most \(8r\), by seven arcs of length 1 and the mean. Thus \(\|W\|\le8r,\ w\le32r\), proving (V3) at once for \(r\ge 2^{-75}\). For smaller \(r\), (V4) applies even if the specified \(\delta>1/64\), since its proof only needs \(\|W\|\le1/64\).

For radial widths with bottom \(v\ge r^2\), we have
\[
 \begin{split}
       \|Q_b W Q_c\|&\le 2^7 r (bc)^{1/4},\\
       \|Q_b [W,U] Q_c\|&\le
          2^{12} r (bc)^{1/4}(\sqrt b+\sqrt c).                  \tag{V7}
 \end{split}
\]
To see the row bound, fix \(p\) and sum over transfers with \(p-q\) in the \(c\) band. At \(c\ge1/8\) use the total mass. Otherwise any contributing nonzero transfer requires \(1/2\le|p|\le4\), by the triangle inequality. For the angle \(\theta\) of \(q\) relative to \(p\),
\[
     \left|\cos\theta-\frac{|p|^2+3}{4|p|}\right|\le 8 c
\]
by \(\big||q|-2\big|\le r^2\le c\), since
\(\big||p|^2+3-4|p|\cos\theta\big|\le c+(4+r^2)c+2|p|c\).
On \([0,\pi]\) two angles at distance \(a'\) have cosines differing by at least \(2\sin^2(a'/2)\ge 2(a')^2/\pi^2\), by the cosine difference formula and concavity of sine. The admissible angles on the circle are thus in at most two arcs of length \(12\sqrt c\). When this length exceeds 1 use the total mass, otherwise apply (V2) to these arcs, enlarging them as needed to length \(12\sqrt c\). Including \(q=0\) gives row sum at most \(2^7 r\sqrt c\). The column bound is \(2^7 r\sqrt b\) by symmetry. Taking the square root of their product by weighted Cauchy–Schwarz proves the first bound. For the second multiply both sum estimates by a bound for the phase difference. It is at most \(32(\sqrt b+\sqrt c)\) by the geometry of §3 with \(d=r^2\), and the zero transfer gives zero difference.

## 5. The improved graph estimate

Put
\[
        m=2^{60} r^2,\qquad a=\max(m,g),\qquad
        v=\max(a,|y|),\quad |y|\le1,\qquad \ell_r=\log_2(2/r).
\]
Now \(a\le1\) since \(g\le8r\). For \(z\) from §3 put \(z_b=\|Q_b z\|\) and \(S_j=\sum_b b^{j/4}z_b\), \(j=1,3\). The first estimate in (V7) and \(H_0=H+W\) give for \(b>v\)
\[
      z_b\le 4 v/b+2^8 r b^{-3/4} S_1 .
\]
Multiply by \(b^{1/4}\) and sum, using \(z_v\le\sqrt2\). Since \(\sum b^{-3/4}\le3v^{-3/4}\) and \(\sum b^{-1/2}\le4v^{-1/2}\), we get
\[
         S_1\le 16 v^{1/4}+2^{10}r v^{-1/2}S_1
                      \le16v^{1/4}+\tfrac12 S_1 .
\]
Hence \(S_1\le32v^{1/4}\). Similarly \(\sum b^{-1/4}\le7v^{-1/4}\), and there are at most \(4\ell_r\) groups, so
\[
                  S_3\le32 v^{3/4}+2^{16} r\ell_r\, v^{1/4}.
\]
Using the second bound of (V7) and these estimates for both resolvents yields
\[
 \|R_y[H,U]R_y\|\le
         2^{36}\frac{r v+r^2\ell_r\sqrt v}{(g+|y|)^2}.
\]
For \(y\ge1\) use \(16r/y^2\), and likewise for negative \(y\) of this size. On \(0\le y\le1\) the integrals of \(v,\sqrt v\) against \(dy/(g+y)^2\) are bounded by \(a/g+\ln(1/a)\), \(3\sqrt a/g\), respectively, by splitting at \(a\). Since \(r\le\sqrt a,\ \ln(1/a)\le2\ell_r\), (V5) implies
\[
                        \|[P,U]\|\le2^{42}r\ell_r\,a/g .
\]
Now \(2^{42}r\ell_r<1/2\), so (V4) forces \(g<m\), and then \(g\le2^{43}r\ell_r m\). This proves (V3).

## 6. Checks and scope

**Numerical.** See check_winding.py and its output. The checks include the determinant on a puncture, the sum of degrees on a torus, inverse and projection identities, arc geometry and block estimates, the dyadic weights and the resolvent integrals.

**Heuristic / limitation.** The support condition in (V1) leaves out intermediate transfers. Such a transfer can connect directions with very different doubled angles. A norm estimate on the commutator can be sensitive even to one such resonant pair. The argument does not currently improve the unrestricted 2D power. It also does not rule out a larger 2D gap made with extra Fourier components.

**Sources.** This uses the operator prerequisites listed in NOTES.md. The winding and graph arguments are proved here. No external index theorem or seed statement is needed.
