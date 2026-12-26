# A parity test for 3D gaps

**Proved.** This gives another route to stronger bounds in subclasses with slow Fourier components. A two-dimensional slice of the three-dimensional reciprocal cell carries an obstruction to preserving the unoriented momentum direction. It works for an arbitrary real scalar medium, including media without inversion symmetry. In particular I obtain a square upper bound for some mixtures of low frequencies and gratings in a spherical shell, and an \(11/6\) upper power under just a separation condition on those gratings with amplitude bounds. Both estimates also apply to Maxwell. The [two-transfer argument](circles.md) improves (Pf14) to power \(15/8\) with the same assumptions. These results use different hypotheses from the Fourier square sums in [frequency.md](frequency.md) and [transport.md](transport.md).

All results in §§1–6 are **proved**. This argument needs only the reduction and Fourier conventions of [NOTES.md](NOTES.md), the elementary winding facts of [winding.md](winding.md) and the spectral calculus used there. It does not depend on the long upper-bound proof.

## 1. The determinant sign

Here work in the scalar Fourier problem with the notation of (1), in three dimensions,
\[
 H_s=E-W,\qquad E(p)=|p|^2-1,\qquad W=e V,\qquad
 g_s=\operatorname{dist}(0,\sigma(H_s)).
\]
For now suppose \(g_s>0\). Write \(p=k+n\) with \(n\) a reciprocal lattice label. Use the occupied projection \(P(k)={\bf1}_{(-\infty,0)}(H_s(k))\). It is continuous, finite rank and covariant under reciprocal translations, as in §2 of the planar winding proof. In particular the full gap holds in every fibre, by continuity on fixed test vectors of finite support. The antilinear isometry \(T\) which conjugates the entries and changes label \(n\) to \(-n\) sends the fibre at \(k\) to that at \(-k\), intertwining the two \(P\)'s, since \(W\) is real. Its square is the identity. In using a fundamental domain we always identify its opposite faces by the label translations. In particular \(T\) gives an antilinear involution on a fibre fixed by inversion modulo the lattice.

Let \(N_i\) denote the real diagonal multiplier \(p_i/|p|\), \(1\le i\le3\), and use also
\[
                  U_{ij}(p)=p_i p_j/\max(1/2,|p|)^2 .
\]
Then
\[
 \max_{i,j}\ \sup_k \|[P(k),U_{ij}]\|> 2^{-12}
                          \qquad (e\le2^{-20}).                   \tag{Pf1}
\]
The same assertion holds with the supremum restricted to the two-torus spanned by the first two vectors of **any** reciprocal basis.

To prove it we may first take \(k\) off the reciprocal lattice. On \(|p|\le1/2\), \(\|(1-P){\bf1}_{|p|\le1/2}\|\le 2e\). Indeed, writing \(Q={\bf1}_{|p|\le1/2}\), the operator \((1-P)Q\) solves
\(H_{s,+} X-X E|_Q=-(1-P)WQ\) between the indicated spaces, with \(H_{s,+}\ge0,\ E|_Q\le-3/4\). Integrate the derivative of \(\exp(-uH_{s,+})X\exp(uE|_Q)\) on \([0,\infty)\), with the range of \(X\) in the operator domain, to get the estimate. Hence replacing \(U_{ij}\) by \(N_iN_j\) costs at most \(4e\) in the commutator.

Use slice coordinates \((x,y)\) of period one. We can arrange that the projection is exactly split at the zero label in a small neighborhood of the puncture \((0,0)\). In detail, with \(b\) the unit vector at this label, \(\|(1-P)b\|\le 2e\) there. Set \(f=Pb/\|Pb\|\). In the range of \(P\), replace this unit vector by the normalization of \((1-\chi) f+\chi b\), leaving its perpendicular complement fixed. Here \(\chi\) is a continuous radial function of the slice coordinates equal to one near zero and zero outside a small disk inside a centered cell. This complement is perpendicular to both \(b\) and \(f\). The change in projection norm is at most \(16 e\), since \(\|b-f\|\le4e\), and the replacement is continuous and respects \(T\). Carry it to equivalent disks by relabeling and call the projection \(P'\). If (Pf1) fails on this slice, then
\[
             \epsilon_*=\sup_{k\ne0,\ i,j}\|[P',N_iN_j]\|
                                        \le2^{-10}
\]
there, with \(k\ne0\) understood modulo the lattice.

Use the three matrices
\[
 \sigma_1=\begin{pmatrix}0&1\\1&0\end{pmatrix},\quad
 \sigma_2=\begin{pmatrix}0&-i\\i&0\end{pmatrix},\quad
 \sigma_3=\begin{pmatrix}1&0\\0&-1\end{pmatrix}.
\]
They are Hermitian involutions which anticommute in distinct pairs. Put
\[
              D_*=\sum_i N_i\otimes\sigma_i,\qquad
              Z=\sum_i N_i P' N_i .
\]
Thus \(D_*\) is a Hermitian involution and \(0\le Z\le1\). The field \(Z\) is continuous across the puncture, with value one on \(b\), because \(P'\) is split there. Away from the puncture the direction multipliers are locally norm continuous, since locally the lengths of all momenta are bounded below. We have
\[
    \|D_*(P'\otimes I_2)D_* - Z\otimes I_2\|
                                      \le 12\epsilon_* .          \tag{Pf2}
\]
In fact the terms for \(i\ne j\) group into three differences \(N_i P'N_j-N_jP'N_i\). Insert \(\sum_l N_l^2=1\) on the left, move the inner \(N_lN_i\) or \(N_lN_j\) past \(P'\), and the moved terms cancel. In each of the six remainders the row of \(N_l\)'s has norm one and the column of commutators norm at most \(\sqrt3\epsilon_*\).

Since the first operator in (Pf2) is a projection, the spectrum of \(Z\) is within \(12\epsilon_*\) of \(\{0,1\}\), by the resolvent series, also at zero by continuity. Let \(F={\bf1}_{[1/2,1]}(Z)\), a continuous finite-rank projection, split at \(b\) near zero, and intertwining with \(T\). Then
\[
        \|D_*(P'\otimes I_2)D_* - F\otimes I_2\|\le24\epsilon_*.
\]
In particular the two underlying ranks agree, including at zero by continuity. Off zero the map
\[
      (F\otimes I_2)D_*:\operatorname{ran}(P')\otimes\mathbb C^2
                       \longrightarrow\operatorname{ran}(F)\otimes\mathbb C^2
                                                                    \tag{Pf3}
\]
is an isomorphism with least singular value at least
\(\sqrt{1-(24\epsilon_*)^2}\).

### 1.1. Circles and signs

Take continuous orthonormal bases for \(P'\) and \(F\) over the cylinder \(0\le y\le1/2\), periodic in \(x\) using the label identifications. Here and below bases are for the underlying ranges **before** taking the tensor product. To see existence, start along \(y=0\) on the cut interval \(0\le x\le1\), by projecting and orthonormalizing along subintervals on which the projections vary by less than \(1/2\). A mismatch of the two end bases is corrected by multiplying the frame by a continuous path of unitary matrices, obtained by diagonalizing the end mismatch and interpolating its arguments. Continue to \(y=1/2\) in finitely many strips by the same projection and orthonormalization from their bottom edges. Uniform continuity on a compact rectangle suffices, and the procedure respects the fixed label identifications.

The determinant of (Pf3) in these tensor product bases extends to a continuous nonzero function on the whole cylinder. In a neighborhood of zero choose local bases with \(b\) first and the rest continuous in its complement. On the first label the matrix is \(\sum_i (k_i/|k|)\sigma_i\), with determinant \(-1\) in every direction, by the square and trace. The complementary matrix extends continuously with the same lower singular bound. On returning to the original bases the determinant is multiplied by the square of a nonvanishing continuous phase, since every basis change is tensored with \(I_2\). It follows from continuity that the windings of this determinant on the two boundary circles, both traversed with increasing \(x\), coincide.

We now compute their **parities**. On each boundary circle we can change the two underlying bases to satisfy \(f_a(-x)=T f_a(x)\) for every basis vector, using the identification of \(y\) with \(-y\) on these circles. Choose real bases for the involutions at \(x=0,1/2\), interpolate on the intervening interval as above and reflect. A real orthonormal basis for an antilinear involutive isometry exists since each vector is a sum of two fixed vectors with coefficients 1 and \(i\), by taking its real and imaginary parts relative to this involution, and inner products on the fixed space are real. On the lower circle these bases may be chosen with \(b\) first near zero, doing the construction there separately on its complement. Changing bases on a circle shifts the winding by an even integer by the square factor.

In the resulting frames write \(d_*(x)\) for the determinant. Then \(d_*(-x)=\overline{d_*(x)}\), and at each fixed point other than the puncture \(d_*>0\). Indeed \(J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\) satisfies \(J\overline{\sigma_i}J^{-1}=-\sigma_i\), while \(T\) reverses each \(N_i\). Thus the matrix at \(-x\) is the conjugated matrix at \(x\) with spin factors conjugated by \(J\). At a fixed point the matrix commutes with the antilinear isometry given by entrywise conjugation followed by \(I\otimes J\), whose square is \(-I\). Nonreal eigenvalues occur with conjugate multiplicities by mapping generalized eigenspaces. Each generalized eigenspace of a real eigenvalue is even dimensional, since a unit vector and its antilinear image are orthogonal and the orthogonal complement of their span there is invariant. The nonzero determinant is positive. At the puncture the complementary block has this same property, and the first block contributes \(-1\), so the extended determinant is **negative**.

For a nonvanishing function on a circle satisfying this conjugation relation, the parity of the winding is odd exactly when the real signs at the two fixed points differ. Indeed the change of argument on the second half is equal to that on the first half by conjugation and reversal, and the first change is an integer multiple of \(\pi\) of the indicated parity. This gives different parities on the two circles, a contradiction. This proves (Pf1), including the slice assertion.

## 2. From scalar to vector estimates

Here are two uses of angular commutator bounds. First, with \(R_y=(H_s-iy)^{-1}\), (V5) of the planar proof applies to each \(U=U_{ij}\), giving
\[
 \|[P,U]\|\le\frac1{2\pi}\int_{\mathbb R}
                               \|R_y[W,U]R_y\|\,dy.              \tag{Pf4}
\]
Uniform estimates on the whole Fourier space imply the same bounds for the continuous fields \([P(k),U(k)]\) on every fibre, by testing on finite vectors and then using continuity. In using (Pf4) we can bound the integrand by \(2e/y^2\) at any nonzero \(y\).

Second, put \(\Pi=I-(N_iN_j)_{ij}\) on three-component fields in the full Fourier space and
\[
                   H_T=\Pi(H_s\otimes I_3)\Pi
\]
on the transverse fields, with the restricted diagonal domain. Write \(g_T=\operatorname{dist}(0,\sigma(H_T))\). As in (1), \(g_s,g_T\le e\), without needing a scalar gap. In Maxwell's problem the longitudinal compression of the electric operator \(H\) of (1) has inverse norm at most \(1/(1-e)\), and each coupling has norm at most \(e\). Thus by the correction on the complementary space used in (S3), or by applying this inverse to cancel the longitudinal residual,
\[
                             g\le g_T+2e^2 .                     \tag{Pf5}
\]
In these formulas the scalar \(W\) for testing Maxwell is precisely its own normalized mass perturbation.

Suppose \(g_T>2g_s\). By spectral calculus take a scalar unit vector \(x\) with \(\|H_s x\|\le g_s+\epsilon\) for \(0<\epsilon<g_T/2\). We may take \(\epsilon\) arbitrarily small. There is a standard unit vector \(a\in\mathbb R^3\) with
\(\|\Pi(x\otimes a)\|^2\ge2/3\), by summation over the three choices. Let
\(z=g_T H_T^{-1}\Pi(x\otimes a)\), so \(\|z\|\le1,\ \|H_T z\|\le g_T\). Pair \(z\) with \(H_T\Pi(x\otimes a)\) and commute through \(\Pi\). The result is
\[
 \frac23 g_T\le g_s+\epsilon
       +\left|\langle z,[\Pi,W\otimes I_3]\,(x\otimes a)\rangle\right| .
                                                                    \tag{Pf6}
\]
We can replace \(N_iN_j\) by \(U_{ij}\) in this commutator at a total cost at most \(64 e^2\). Indeed on \(|p|<1/2\) the norms of the restrictions of \(x,z\) are at most \(4e\), by the two equations, since \(|E|\ge3/4\) and the compressed potentials have norm at most \(e\). The difference multiplier on three components has norm at most one and is supported there. This proves the claim by placing it on each vector in turn. In (Pf6) it is therefore enough to control up to three pairings of \([W,U_{ij}]\) between \(x\) and components of \(z\).

Both uses require estimates on \(\langle f,[W,U]f'\rangle\), with either scalar or vector inputs, using individual components when needed. We will work with the common conditions
\[
    \|f\|\le2,\qquad \|H_* f\|\le 2l,\qquad H_*=H_s\text{ or }H_T, \tag{Pf7}
\]
and likewise for \(f'\), allowing different choices of \(H_*\). In (Pf4) take \(l=g_s+|y|\) and \(f,f'\) obtained by applying \(l R_{\mp y}\) to unit vectors. Divide the resulting pairing estimate by \(l^2\). In (Pf6) use \(l=g_T\), with no division.

## 3. A weighted estimate for slow frequencies

Write \(\|X\|_D=\|D^{-1/2} X D^{-1/2}\|\) with \(D=|E|+h\) in the full Fourier space. Suppose
\[
 0<r\le2^{-400},\quad r^2\le h\le r,\quad e\le\sqrt r,\qquad
         0\le m\le r^{1/4},\qquad L=\log_2(2/r).
\]
Assume a splitting \(W=A+B+C\) into bounded multiplication operators, with the following conditions on transfers and norms.
\[
 \begin{array}{lll}
 A\colon |q|\le r, &\|A\|_D\le 1/8,\\
 B\colon |q|\ge2-r, &\|B\|_D\le m,\\
 C\colon\text{unrestricted}, &\|C\|_D\le m^2+r .
 \end{array}                                                       \tag{Pf8}
\]
Then
\[
 \begin{split}
           g_s&\le2^{50} h(r L+m^2),\\
             w&\le2^{60}\big(h(rL+m^2)+e^2\big)
                              \quad\text{in either 3D problem}.
 \end{split}                                                       \tag{Pf9}
\]
In the scalar case the \(e^2\) is unnecessary. In particular taking \(r=e^{2/3}\), \(h\) of order \(r^2\) and \(m\) of order \(\sqrt r\), allowing logarithmic losses in \(h\) and \(m\), gives a square width bound up to logarithms. The smallness test on \(A\) in (Pf8) is at a scale larger than the resulting width bound. It concerns the whole slow matrix and can also be tested by row sums as below.

**Graph estimates.** Under (Pf7),
\[
       X=\|D^{1/2}f\|\le 8\sqrt{h+l},\qquad
       X_{\rm out}=\|{\bf1}_{|E|>16 Lr}D^{1/2}f\|
                 \le4l/\sqrt r+8(m+r)X.                           \tag{Pf10}
\]
Indeed \(\|W\|_D\le1/4\), also for the transverse compression since \(D\) commutes with \(\Pi\). First use \(D'=D+l\), for which the relative norm can only decrease. By the triangle inequality
\[
 \|(D')^{1/2}f\|\le 2l/\sqrt{h+l}+\tfrac14\|(D')^{1/2}f\|
                                                +2\sqrt{h+l}
\]
from \(E f=H_* f+W_* f\), with \(W_*\) the corresponding potential. For the second estimate write \(X_j\) for the restriction defining \(X_{\rm out}\) with threshold \((8+4j)r\) instead. For \(1\le j\le\lceil L\rceil\), a transfer in \(A\) from \(|E|\le(8+4(j-1))r\) changes \(E\) by at most \(4r\), by expanding the square. On the output of \(X_j\), \(D/|E|\le2\). Thus
\[
      X_j\le2l/\sqrt r+\tfrac14 X_{j-1}+2(m+2r)X .
\]
Here the first term uses \(\|H_* f\|\le 2l\) and \(D\ge8r\). Iterate the inequality, using \(X_0\le X\), to obtain (Pf10).

**Angular bounds.** If \(Y\) has entries supported on pairs with \(|U(p)-U(p')|\le d'\), then \(\|[Y,U]\|\le 20d'\|Y\|\). Indeed use intervals of length \(d'\) in the range of the real multiplier \(U\). Each interval couples to at most five others, and subtracting the midpoint from both copies of \(U\) on each block costs at most \(4d'\). Sum by Cauchy–Schwarz. The bound for \(d'=0\) follows by taking smaller positive \(d'\). It applies to \(D^{-1/2}Y D^{-1/2}\) and its radial restrictions, with the corresponding operator norms. The function \(U_{ij}\) is Lipschitz with constant 8 by the normalized vector formula. Hence \(\|[A,U]\|_D\le 20r\). On two momenta in the inner region \(|E|\le16Lr\), a \(B\) transfer implies
\[
         |p+p'|^2\le 4+64Lr-(2-r)^2\le 68Lr.
\]
By evenness this costs at most \(2^{11}\sqrt{Lr}\,m\) for the relative norm of the inner commutator. If either end is outer, apply the direct \(2m\) norm bound and (Pf10). For \(C\) use \(2(m^2+r)\). We conclude with \(a_0=r L+m^2\) that
\[
 \begin{split}
 |\langle f,[W,U] f'\rangle|
       &\le 2^{20}\big(a_0(h+l)+m l\sqrt{(h+l)/r}\big),\\
 |\langle f,[W,U] f'\rangle|
       &\le 2^{14}(m+r)(h+l).
 \end{split}                                                       \tag{Pf11}
\]
The notation includes pairings of components as in (Pf7). For the first bound use \(2m\sqrt{Lr}\le a_0\). For the second apply \(2m\) on the whole \(B\) term.

Suppose \(g_s>2^{50}h a_0\). Then \(g_s>r^3\). On \(0\le y\le r\), the integrals of \((h+l)/l^2\) and \(\sqrt{(h+l)/r}/l\) are at most \(h/g_s+3L\) and \(3L+2\), respectively, using \(\ln(1+r/g_s)\le3L\) and \(h\le r\). Apply the first bound of (Pf11) there, then the second for \(r\le y\le1\), where the integral of \((h+l)/l^2\) is at most \(2L\). Beyond 1 use \(2e/y^2\). These give in (Pf4), including negative \(y\), at most
\[
 2^{20}\big(a_0 h/g_s+3L a_0+(3L+2)m\big)+2^{15}L(m+r)+2e
                                                       <2^{-12}
\]
since \(L r^{1/4}\le401\cdot 2^{-100}\) by monotonicity. This contradicts (Pf1). For the transverse problem, if \(g_T>2g_s\), apply (Pf11) in (Pf6). When \(l=g_T\le r\) the first bound costs at most
\(2^{20}(a_0 h+(a_0+2m)g_T)\) per term. When \(g_T>r\) the second costs at most \(2^{15}(m+r)g_T\). Send \(\epsilon\) to zero and absorb the terms in \(g_T\). Together with (Pf5), (1) and the scalar bound, this gives (Pf9).

**A sufficient test for the hypotheses.** Suppose for one of \(A,B,C\), called \(Y\), its coefficients satisfy for every momentum \(p\) and \(h\le b\le1\)
\[
 \sum_{\{q:\ |E(p+q)|\le b\}} |Y_q|\le d_0 b,\qquad
                        \sum_q |Y_q|\le d_0 ,                     \tag{Pf12}
\]
where the first bound is also required with \(p-q\). For real \(Y\) that follows by symmetry. Then \(\|Y\|_D\le16L d_0\). Indeed split by widths \(b=h,2h,\ldots\) through the first at least 1. The bottom is \(|E|\le h\), the others \(b/2<|E|\le b\), with no upper cutoff in the last. On the \(b,c\) block use the square root of the product of the maximal row and column sums, by Cauchy–Schwarz. This costs \(d_0\sqrt{bc}\), hence \(2d_0\) after weights. There are at most \(4L\) groups. For example one may impose (Pf12) with \(d_0=1/(128L)\) on \(A\) and \(d_0=\sqrt r\) on \(B\), with \(C=0\). These are sufficient conditions only.

## 4. A thin spherical shell

Here is a different application of the parity test. Take \(0<e\le2^{-400}\), \(K\ge1\). Suppose only two sets of transfers occur, with \(W=A+B\) supported respectively on
\[
                   |q|\le e,\qquad ||q|-2|\le e .
\]
There is no further assumption on \(A\). For each spherical cap of chord radius \(a\), \(\sqrt e\le a\le 2\), suppose
\[
       \sum_{q/|q|\text{ in the cap}}|B_q|\le K\sqrt e\,a^2 .
                                                                    \tag{Pf13}
\]
Only \(B\) transfers are included. Then in both 3D problems
\[
                         w\le 2^{160}K^2 e^{11/6}.              \tag{Pf14}
\]
For instance (Pf13) follows with fixed \(K\) from separation of the signed grating directions by at least \(c_1\sqrt e\) and \(|B_q|\le C_1 e^{3/2}\), with positive fixed \(c_1,C_1\). For the count take disjoint caps of radius \(\min(1,c_1)\sqrt e/4\) about these directions and use area \(\pi s^2\) for a cap of chord radius \(s\le2\), by polar integration. They fit inside the enlarged cap and the stated bound follows. The estimate is uniform in the lattice, including any further refinement needed to realize those frequencies.

A different assumption on \(B\) gives the **square** estimate
\[
                          w\le 2^{160} K^2 e^2.                  \tag{Pf15}
\]
For (Pf15) assume (Pf12) for \(Y=B,\ h=e,\ d_0=K\sqrt e\) in place of (Pf13). This bounds the mass in thin annuli as well as the total. I do not infer this condition from point separation.

### 4.1. Geometry and block estimates

Both \(\|A\|\le27e\) and \(\|B\|\le28e\) hold automatically. In each coordinate use the multiplier \(2F_{2e}-F_e\) with \(F_c(u)=(1-|u|/c)_+\). It is one on \([-e,e]\), zero from \(2e\) outwards, and has norm at most three on bounded functions since \(F_c\) is the Fourier transform of a nonnegative probability density. Indeed it is the normalized autocorrelation of an interval of length \(c\), so the density is the squared Fourier transform of its indicator divided by the length, by Parseval in unitary convention. The averaging uses translations in just one coordinate, whether or not periodic along that coordinate. The product selects \(A\) exactly.

Use the groups in the proof of (Pf12), with \(h=e\) and projections \(Q_b\). Write \(L_e=\log_2(2/e)\). There are at most \(2L_e\) groups. Let \(b\ge c\) be two widths. I claim under (Pf13) that
\[
 \begin{split}
   \|Q_b B Q_c\|&\le 2^{20}K
       \min\{e,\sqrt e\sqrt b(\sqrt c+(eb)^{1/4})\},\\
   \|Q_b[B,U]Q_c\|&\le 2^{27}K
       \min\{e\sqrt b,\sqrt e\, b(\sqrt c+(eb)^{1/4})\}.
 \end{split}                                                       \tag{Pf16}
\]
For (Pf15) the same holds **omitting** \((eb)^{1/4}\) in both lines, by (Pf12) and the commutator argument below.

To verify this under (Pf13), first consider absolute column sums for a momentum in the \(c\) group. If \(b\ge1/8\) use total mass at most \(4K\sqrt e\). For smaller \(b\), input \(p\) and output \(p'\) have \(|p+p'|\le \sqrt{8b}\) by the parallelogram identity. Thus all directions of \(q=p'-p\) fall in a cap of radius \(8\sqrt b\) about \(-p/|p|\), or use total mass if this radius exceeds two. This gives a column bound \(2^8 K\sqrt e b\).

For a row, fix a momentum \(p\) of the \(b\) group and ask for \(|E(p-q)|\le c\). Take \(c<1/8\) since otherwise total mass suffices. If there are any such transfers then \(1/2\le|p|\le4\). For \(v=q/|q|,\ n=p/|p|\) we have
\[
             \left|n\cdot v-\frac{|p|^2+3}{4|p|}\right|\le 6c,
\]
by expanding the square and using \(\big||q|-2\big|\le e\le c\). Furthermore \(|v-n|\le 8\sqrt b\) if \(b<1/8\), by the same near-opposite estimate. The \(\sqrt e\)-neighborhood of this set on the sphere lies in the belt from the displayed inequality enlarged on either side in the scalar \(n\cdot v\) by \(16\sqrt{eb}\). Indeed the first-order change is bounded by \(|n-v|\sqrt e\), the remaining change by \(e/2\) from the unit-vector identity. If \(b\ge1/8\) simply use \(2\) instead of \(8\sqrt b\). Hence the neighborhood has area at most \(2\pi(12c+32\sqrt{eb})\). A maximal \(\sqrt e\)-separated set in the original set has size at most \(2^{10}(c+\sqrt{eb})/e\), by disjoint caps of radius \(\sqrt e/2\). Greedily add points until the set is covered. Apply (Pf13) to the covering caps of radius \(\sqrt e\). The row bound is at most \(2^{10}K\sqrt e(c+\sqrt{eb})\). Together with the column bound, Cauchy–Schwarz and the direct operator estimate, this proves the first line of (Pf16).

For the second, the angular multiplier changes by at most \(32\sqrt b\) on the support, using its evenness and Lipschitz bound when \(b<1/8\) and the bound two otherwise. Use the block observation of §3 with cost \(20\cdot32\sqrt b\) on the first line, retaining the row and column constants just proved (their geometric mean before this factor is at most \(2^{10}\)). This also proves the variant using (Pf12).

## 5. Summation and gap bounds

In (Pf7) take \(0<l\le 2^{19}e\). Write \(z_b=\|Q_b f\|\), including all components if needed. We have \(z_e\le 2\) and
\[
         z_b\le 2^{23} e/b,\quad
         \sum z_b\le 2^{24},\quad
         \sum \sqrt b\, z_b\le2^{25}\sqrt e .                    \tag{Pf17}
\]
Use \(\|E f\|\le 2(l+e)\) off the bottom, and the two geometric sums bounded by 2 and 4 after extracting the first term. Each estimate also holds for \(f'\). The slow commutator has operator norm at most \(2^{13} e^2\) by the Lipschitz bound, the block observation of §3 and \(\|A\|\le27e\).

Under (Pf13), apply the second line of (Pf16). After removing the constant \(2^{27}K\), for \(b\ge c\) use the upper bound
\[
       b\left(\sqrt e\sqrt c+
                  \min\{e/\sqrt b,e^{3/4} b^{1/4}\}\right).
\]
The minimum summed in \(b\) costs at most \(16 e^{5/6}\), by two geometric sums meeting at \(e^{1/3}\), since \(1/(1-2^{-1/4})+1/(1-2^{-1/2})<11\). Use \(b z_b\le2^{23}e\) and sum in \(c\) by (Pf17), also allowing the two widths in reverse order. Including the slow term gives
\[
  |\langle f,[W,U] f'\rangle|
      \le 2^{86} K \left(e^2 L_e+e^{11/6}\right)
      \le 2^{90} K e^{11/6} .                                    \tag{Pf18}
\]
Here \(L_e e^{1/6}\le 8\) by elementary maximization.

For the hypothesis of (Pf15), use a refinement at the high widths. The first moment satisfies
\[
                      \sum b z_b\le 2^{54}(L_e l+K e).           \tag{Pf19}
\]
The bottom costs \(2e\), and on other groups use
\(b z_b\le4l+2\|Q_b W_* f\|\). In the sum for \(A\) each given input group can meet at most 16 output groups. To see this, for input width \(c<1\) the energy changes by at most \(4e\) when \(|q|\le e\). If \(c\le16e\), all output energies have absolute value at most \(20e\). Otherwise the absolute values are between \(c/4\) and \(2c\). On the final group the input has \(|E|\ge1/2\). If \(|p|\le 3\), output has \(|E|\ge1/4\), and if \(|p|>3\) it is still in the final group. Thus (Pf17) and \(\|A\|\le27 e\) suffice for this sum. For \(B\) use the first line of (Pf16) with the extra term omitted. By symmetry its bound \(2^{20} K\sqrt e\sqrt{bc}\) works for both orders. Use \(\sum\sqrt b\le 6\) and the last bound of (Pf17). The transverse projections can be retained since they commute with \(Q_b\). This proves (Pf19).

Now (Pf16) without the extra term gives, using (Pf17) on the smaller width and (Pf19) on the larger, and including \(A\),
\[
           |\langle f,[W,U] f'\rangle|
                \le 2^{112} K e\,(K e+L_e l).                    \tag{Pf20}
\]

In the two cases let \(\alpha=11/6,2\), respectively. If \(g_s>2^{140}K^2 e^\alpha\), then \(K<e^{-1/2}\) since \(g_s\le e\). Use (Pf4) with (Pf18) or (Pf20) for \(0\le |y|\le2^{18}e\), and \(2e/y^2\) thereafter. On the first interval the integrals over positive \(y\) of \(1/l^2\) and \(1/l\) are bounded by \(1/g_s\) and \(2L_e\), since \(g_s>e^2\). The bound on (Pf4) is thus at most
\[
           2^{-28}+2^{113}\sqrt e\,L_e^2+2^{-17}<2^{-12}.
\]
This contradicts (Pf1). For (Pf6), we may again assume \(K<e^{-1/2}\) since (1) suffices otherwise. When \(g_T>2g_s\) apply the same two pairing estimates with \(l=g_T\). In (Pf20) the factor of \(g_T\) after summing three terms is at most \(3\cdot2^{112}\sqrt e L_e<1/4\). Thus (Pf5), (Pf6) and (1) give (Pf14) and (Pf15) with room in the constants. This concludes the estimates on a spherical shell.

## 6. Scope and checks

**Proved / limitation.** The parity obstruction is unconditional for a real scalar perturbation with small norm. Passing from the obstruction to (Pf9) or (Pf14)–(Pf15) uses the indicated extra assumptions. The proof gives no gain from (Pf1) alone for unrestricted media. In particular a transfer joining two directions well away from both parallel and antiparallel can give an angular commutator of full size even on narrow radial bands. The Maxwell conclusion uses projection of an approximately scalar mode. Applying the fixed-point sign calculation to an even number of identical copies would square away the sign at the puncture.

**Numerical.** The scripts check_parity.py and check_parity_bounds.py test spin matrices, compression to a doubled range, real structures at fixed fibres, frame changes, signs and winding, transverse projection, graph norms and the geometric estimates for spherical belts and dyadic sums. An initial test of the sum of the minimum after including the \(c\) sum used the constant 16 for both sums together. It exceeded that bound. The single \(b\) sum costs at most 16 as used above, and the \(c\) weights cost up to another factor two. The tests include this distinction. They use small finite systems and geometric models, independently of the determinant obstruction on the whole slice.
