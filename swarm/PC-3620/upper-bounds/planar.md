# Two axial directions and a transverse partition

**Proved.** This part of the proof gives, uniformly in the lattice and medium, for \(0<\delta\le1/2\),
\[
 W_2(\delta)\le 2^{36}\delta^{4/3}\log_2^{8/3}(2/\delta)
 \ \le\ 2^{51}\delta^{13/10}.                                      \tag{P1}
\]
I retain both signs of the forward operator from NOTES.md. The comparison operator separates intervals of transverse momentum. For the coupling between opposite signs I translate the partition, taking advantage of the difference of transverse velocities except very near tangency. For coupling within one sign I compare two time evolutions. The estimates use the mean square of a free time integral and the trace norm of commutators of two such integrals. The latter allows large phases from slow modes.

All arguments in §§1–9 below are **proved**. Numerical checks, sources and limitations are in §10. This is a companion to NOTES.md, using its (1), (3) and Fourier conventions, now in dimension two.

## 1. Parameters and operators

Write \(e=\delta\), \(\ell=\log_2(2/e)\), \(t=2^{26} e^{4/3}\ell^{8/3}\), \(r=\sqrt t\).
If \(t>e\), (1) gives \(w\le4e<4t\). From now on \(t\le e\), so \(e\le2^{-32}\), \(\ell\ge32\), \(r\le 2^{-16}\), \(e\le r^{3/2}\). We write \(\xi=(p,z)\) in momentum, \(q=(u,v)\) for a reciprocal vector. Define
\[
 d(p)=\sqrt{1-p^2},\qquad G(p)=(2d(p))^{-1/2}\qquad(|p|\le3/4).
\]
Both have norm at most one. Choose an integer \(m\) uniformly among \(1/4\le mr\le1/3\) and, independently, \(h\) uniformly in \([-r/2,r/2]\). Partition
\[
 D=[-mr+h,mr+h)
\]
into \(2m\) intervals of length \(r\), denoted \(D_i\). Let \(P\) be restriction to \(D\) in \(p\), with no restriction on \(z\), and \(P_i\) the corresponding projections. We identify restricted operators with their zero extensions when convenient.

On this strip put \(B=PGVGP\). Write \(B^d=\sum_i P_i B P_i\) and \(B^o=B-B^d\). In the direct sum of two copies of the strip, labeled by \(\sigma=\pm1\), use
\[
 A_\sigma=\sigma z-d(p),\quad L_\sigma=A_\sigma-eB^d,\quad
 L=L_+\oplus L_-,\qquad
 \widetilde L=L-e W,\quad W=\begin{pmatrix}B^o&B\\ B&B^o\end{pmatrix}.
                                                               \tag{P2}
\]
In particular \(\|W\|\le3\). More precisely, with \(A=A_+\oplus A_-\) one has \(\|\widetilde L-A\|\le 2e\). Each fibre has compact resolvent. Indeed the free diagonal has only finitely many entries in any bounded interval since both \(p,z\) would be bounded. Bounded self-adjoint perturbations preserve the domain and the resolvent identity preserves compactness. Equivalently bounded graph-norm balls have uniformly small tails beyond finite coordinate sets, so bounded spectral intervals have finite rank. Measurability follows as for the cylinder in NOTES.md, including the random parameters. Denote the full integrated trace by \(\mathcal T\).

We will prove
\[
 \mathbb E\,\mathcal T\big({\bf1}_{(-4t,4t)}(\widetilde L)\big)\ge t. \tag{P3}
\]
Then we transfer this mass back to the plane. One needs a rank estimate for (P3) because a mean square estimate alone would overcharge the interaction of slow modes.

## 2. Two traces and translated spectra

We give details in order to deal with an arbitrary slanted lattice. The following conventions apply also on the larger strip \(D_*=[-3/4,3/4]\). Consider bounded covariant matrices \(X\) independent of the common axial momentum \(z\). Thus, at the base point \((p,z)\), the entry from label zero to label \(q\) is \(X_q(p)\), with support at \(p\) in the source strip and \(p+u\) in the target strip. The entry from a general label \(q'\) to \(q'+q\) is \(X_q(p+q'_1)\). For square matrices use the finite trace
\[
 \tau(X)=\int X_{00}(p)\,dp,\qquad
 \|X\|_2^2=\tau(X^*X)=\int\sum_q |X_q(p)|^2\,dp,\qquad
 \|X\|_1=\tau(|X|).
\]
We use matrix subscripts \(00\) for the diagonal entry, so \(X_{00}(p)=X_0(p)\). Zero extensions are understood. Changing \(p\) to \(p+u\) in the sum proves \(\tau(X^*X)=\tau(XX^*)\), hence cyclicity by polarization. Functional calculus preserves the covariance. In particular the polar factor is the strong limit of \(X(|X|+1/n)^{-1}\) (on the kernel take zero), a contraction, as follows from the spectral theorem for \(|X|\) and \(\|Xy\|=\||X|y\|\). This gives
\[
 \|X\|_1=\sup_{\|C\|\le1}|\tau(CX)|,\quad
 \|XY\|_1\le\|X\|_2\|Y\|_2,\quad
 \|X\|_2^2\le\|X\|\|X\|_1.                                   \tag{P4}
\]
For the upper estimate in the supremum use the polar factor, split \(|X|\) into two square roots and apply Cauchy–Schwarz. These proofs give the ideal inequalities for a bounded factor and unitary invariance. Block pinching \(X\mapsto\sum_iP_i X P_i\) contracts both norms, being an average of conjugations by diagonal signs. The full trace norms \(\|\cdot\|_{\mathcal T,j}\) use the same conventions with the ordinary fibre traces integrated over a reciprocal cell, and the same inequalities when finite, by taking sums of squares and Cauchy–Schwarz. In particular, estimates of products of two Hilbert–Schmidt matrices follow by testing finite matrix sums. When using trace-norm limits in the full trace one can take a subsequence with summable differences and use the fibrewise trace-norm limits almost everywhere.

Put
\[
 H_\sigma=\sigma L_\sigma=z-\sigma(d+eB^d)
\]
for use in this planar proof. These symbols denote auxiliary operators. Write \(E_\sigma(I)={\bf1}_I(H_\sigma)\) and \(P^\sigma_a=E_\sigma([-a,a])\). As in (4) of NOTES.md, the scalar shift in \(z\) gives, for a bounded \(Z\) independent of \(z\) as above and a bounded function \(f\) supported in a bounded interval \(I\),
\[
 \mathcal T\big(E_\sigma(I) Z f(H_\sigma) E_\sigma(I)\big)
       =\tau(Z)\int_I f(y)\,dy.                                  \tag{P5}
\]
For \(Z=C^*C\) and \(f\) an interval indicator this follows by taking the trace with \(C,C^*\) outside, unfolding and integrating \(z\) against the spectral measure of the vector \(C^*\mathbf e_0\) at each \(p\). Extend by linearity and bounded convergence. In particular \(\mathcal T({\bf1}_{(-t,t)}(L))=4t|D|\ge2t\). Also, for \(X\) from sign \(\rho\) to sign \(\sigma\),
\[
 \|P^\sigma_a X P^\rho_b\|_{\mathcal T,2}^2\le2\min(a,b)\|X\|_2^2,\qquad
 \|P^\sigma_a X P^\rho_b\|_{\mathcal T,1}\le2\sqrt{ab}\|X\|_1.        \tag{P6}
\]
The first follows by dropping one projection. For the second split \(X\) at the two square roots of \(|X|\) and use (P5) on each side. These upper bounds still apply with smaller spectral projections.

Here is a useful refinement for opposite signs. On the Hilbert space of kernels with norm \(\|\cdot\|_2\) (the direct sum of the indicated \(L^2(dp)\) spaces for the labels \(q\)), define
\[
 \begin{split}
 (\mathcal D_0 X)_q(p)&=(v-\sigma d(p+u)+\rho d(p)) X_q(p),\\
 \mathcal D X&=\mathcal D_0 X-e\sigma B^d X+e\rho X B^d .
 \end{split}                                                      \tag{P7}
\]
The restrictions \(p\in D_i,p+u\in D_j\) for a fixed pair are reducing. Left and right multiplication have norm at most one and are self-adjoint in this Hilbert space, by (P4) or the square sums. Finite-label bounded kernels are dense and give bounded covariant matrices, so these multiplications extend. Thus \(\mathcal D\) is self-adjoint on the domain of \(\mathcal D_0\).

For any such bounded \(X\), the matrix \(Y_s=\exp(isH_\sigma)X\exp(-isH_\rho)\) is independent of the common \(z\). Its kernel equals \(\exp(is\mathcal D)X\). This is immediate for the free diagonals. For a bounded perturbation, expanding in the integral equation about the free evolution proves it term by term. In detail, the integral equation has the free term \(\exp(is\mathcal D_0)X\) and adds
\[
 i\int_0^s \exp(i(s-u')\mathcal D_0)(-e\sigma B^d Y_{u'}+e\rho Y_{u'} B^d)\,du'.
\]
It follows by differentiating the product with the free groups removed, first on domain vectors. The kernel identity follows in \(L^2\) by the finite trace and boundedness. Iteration has remainder bounded by the exponential-series tail with parameter \(2e|s|\), proving uniqueness.

Denote by \(\langle\, ,\,\rangle_\tau\) the kernel inner product, linear in the second argument. We have
\[
 \|P^\sigma_a X P^\rho_b\|_{\mathcal T,2}^2
 \le 2\min(a,b)
 \langle X,{\bf1}_{[-a-b,a+b]}(\mathcal D) X\rangle_\tau.           \tag{P8}
\]
In fact the finite measure \(\mathcal T(P^\rho_b X^* E_\sigma(dy)X P^\rho_b)\) has Fourier transform at \(s\), with positive sign, given by
\(\tau(X^*Y_s)\int_{-b}^b\exp(isy)\,dy\) by (P5). This identifies it with the convolution of the spectral measure of \(\mathcal D\) at \(X\) and Lebesgue measure on \([-b,b]\). Uniqueness here follows, for instance, by testing against smooth compactly supported functions using their integrable Fourier transforms and Fourier inversion. The length of the intersection of two translated windows is at most \(2\min(a,b)\), and vanishes for displacements larger than \(a+b\). This proves (P8).

## 3. Opposite axial directions

We show that for \(a,b\ge t\),
\[
 \mathbb E\|P^\sigma_a B P^{-\sigma}_b\|_{\mathcal T,2}^2
   \le 2^9\,\ell\,ab/r.                                        \tag{P9}
\]
Fix \(m\) and work on a pair \(D_i,D_j\). Denote their centers at \(h=0\) by \(c_i,c_j\) and put \(\phi=|c_i+c_j|\). Identify the kernel spaces for different \(h\) by translation, so that \(p,p+u\) refer to the cells at \(h=0\). Then
\[
 X_q(h;p)=G(p+u+h)V_q G(p+h),\quad
 M_{ij}=\int_{p\in D_i(0)}\sum_{q:p+u\in D_j(0)}|V_q|^2\,dp .
\]
All shifts of \(B^d\) in (P7) now have the same interval restrictions with only the two \(G\)'s varying. The norm of \(X(h)\) in the kernel Hilbert space is at most \(\sqrt{M_{ij}}\). For \(\phi<64r\) sum (P6) directly, using
\(\sum_{\phi<64r}M_{ij}\le65r\). Indeed for each \(q\) we have \(|2p+u|<65r\), a set of \(p\)-length \(65r\). The squared norms add across cell pairs by orthogonality.

Suppose \(\phi\ge64r\). We give a contour argument for the average in \(h\). Write
\[
 C(h)=\sigma\operatorname{sgn}(c_i+c_j)\mathcal D(h)
\]
on this pair. Continue the functions \(G,d\) analytically using the branches positive on the real interval. For \(|h|\le r\), all their arguments have modulus less than \(1/2\). Here \(|G|\le1\), \(|G'|\le1\), \(|d''|\le3\) by differentiation. The unbounded part of \(C\) is the fixed diagonal in \(v\). All remaining terms are bounded holomorphic operator families, including the two multiplications on the kernel space, by norm-convergent power series. The derivative of the free part at zero is bounded below by \(\phi-r\), since the odd function \(x/d(x)\) has derivative at least one. Its change from zero is at most \(6r\). The derivative of the perturbation costs at most \(4e\). Hence
\[
 \operatorname{Re} C'(h)\ge(\phi/2)I,\quad
 \operatorname{Im} C(h)\ge(\phi/2)(\operatorname{Im}h)I
       \quad (|h|\le r,\ \operatorname{Im}h\ge0).
\]
For the second inequality integrate vertically from the real axis. For \(s=a+b\) the inverse of \(C(h)+is\) has norm at most \((s+(\phi/2)\operatorname{Im}h)^{-1}\). The imaginary part bounds this operator from below before inversion, and the adjoint has the opposite imaginary part, giving closed dense range. The resolvent identity gives holomorphy, also in neighborhoods of the real diameter because \(s>0\).

Apply the contour integral on the upper half disk to the holomorphic function
\[
 (1-h^2/r^2)\langle X(\overline h),(C(h)+is)^{-1}X(h)\rangle_\tau.
\]
For clarity, the integral around the boundary is zero by the Cauchy–Riemann equations and integration of the two partial derivatives over the half disk. On the arc its absolute integral is bounded by \(4\pi M_{ij}/\phi\), using \(|1-\exp(2i\theta)|=2\sin\theta\). On the diameter the negative imaginary part is nonnegative. For \(|h|\le r/2\) it is at least
\[
 (3/(8s))\langle X(h),{\bf1}_{[-s,s]}(\mathcal D(h))X(h)\rangle_\tau
\]
by the real spectral calculus. Consequently the mean of this last kernel quadratic form, without the factor \(3/(8s)\), is at most \(32\pi s M_{ij}/(3r\phi)\). We have
\[
 \sum_{\phi\ge64r} M_{ij}/\phi\le 2\log(2/r).
\]
Indeed \(\big||2p+u|-\phi\big|\le r\), so bound \(1/\phi\) by \(2/|2p+u|\), with \(63r\le |2p+u|\le2\), and integrate in \(p\) for each \(q\). Combine these estimates with (P8), \(r^2=t\le\max(a,b)\) and \(\log(2/r)\le\ell\) to get (P9).

## 4. Free time integrals and commutators

Fix a sign. On \(D_*\) use \(H_f=z-\sigma d(p)\). For an interval \(I\) define
\[
 B_I=\int_I \exp(isH_f) (G V G) \exp(-isH_f)\,ds,\qquad
 B_I^d=\sum_i P_i B_I P_i,\quad B_I^o=P B_I P-B_I^d.
\]
Here \(G V G\) is restricted on both sides to \(D_*\). Integrals of strongly continuous operator families are strong integrals. The integrands are independent of the common \(z\), since its scalar phases cancel. For intervals inside any common interval of length \(1\le T\le1/t\), we prove
\[
 \begin{split}
 \mathbb E\|B_I^o\|_2^2 &\le 2^8 T/r,\\
 \mathbb E\|[B_I^d,B_J^d]\|_1,\quad
 \mathbb E\|[B_I^d,B_J^o]\|_1 &\le 2^{19}\ell\,T/r .
 \end{split}                                                      \tag{P10}
\]
The first estimate holds also for \(T<1\), by the trivial norm bound. A common translation in time is removed by unitary conjugation, which acts on entries by phases from the diagonal, commutes with the projections and preserves the norms. Take \(I,J\subset[0,T]\). We may first suppose \(V\) is a trigonometric polynomial. At the end pass to the bounded Fejér approximations from NOTES.md. The free integrals converge in \(\|\cdot\|_2\) since the kernel difference is bounded entrywise by \(T\) times the Fourier coefficient difference in modulus, with a bounded \(p\)-range. Thus all commutators converge in \(\|\cdot\|_1\) by (P4), uniformly in the partition.

### 4.1. A dyadic decomposition

Group the transfers into \(|u|\le 1/T\), and \(Q/2<|u|\le Q\) for \(Q=2^j/T\), \(j\ge1\), ending at the first \(Q\ge3/2\). Use \(Q=1/T\) for the first group. There are at most \(2\ell\) groups since \(T\le1/t\le e^{-4/3}\). Put \(\nu_Q^2=\sum_{q\text{ in group}}|V_q|^2\). The entries of the group \(X_Q\) of \(B_I\), on \(p,p+u\in D_*\), are
\[
 a_q(p)= V_q G(p+u)G(p)\int_I\exp(is\Delta_q(p))\,ds,\qquad
 \Delta_q(p)=v-\sigma(d(p+u)-d(p)).
\]
The entry is zero off this support. For all \(k\ge0\), writing \(X_Q^{[k]}\) for the matrix with entries \(a_q^{(k)}(p)/k!\) on the same support (derivatives of the formula only), we have
\[
 \|X_Q^{[k]}\|_2\le 10 (64TQ)^k\sqrt{T/Q}\,\nu_Q .                   \tag{P11}
\]
Indeed for a complex displacement \(|w|\le (64TQ)^{-1}\), the arguments of \(G,d\) have modulus \(\le 3/4+1/64\). There \(|G|\le1,\ |d''|\le5\). Thus \(|\Delta_q(p+w)-\Delta_q(p)|\le5/(64T)\). The integral is bounded by \(2T\) and, if \(|\Delta_q(p)|>1/T\), by \(3/|\Delta_q(p)|\), using its endpoint formula. The first group uses the trivial bound on an interval of length at most \(3/2\). In the others \(\Delta_q\) is monotone with \(|\Delta_q'|\ge |u|>Q/2\) on the real interval, since \(-d''\ge1\). Integration in \(\Delta_q\) bounds the squared integral in \(p\) by
\((2/Q)(8T+18T)\). This proves (P11) by the power series coefficient bound on the circle (integrate against the \(k\)-th Fourier character).

For a fixed \(p\), a segment of length \(|u|\) crosses the randomly translated grid with probability at most \(\min(1,|u|/r)\). Thus (P11) for \(k=0\), summed in squares on disjoint transfer groups, proves the first estimate in (P10).

### 4.2. Cancellation in the full commutator

For \(X=X_Q\) and \(Y\) the group of \(B_J\) at scale \(R\), we claim
\[
 \|P[X,Y]P\|_1\le 2^{15}T^{3/2}\nu_Q\nu_R.                        \tag{P12}
\]
If \(TQR\ge1/128\), use (P4), (P11) and \(200T/\sqrt{QR}\le 200\sqrt{128}\,T^{3/2}\). Otherwise \(Q,R\le 1/128\), because each is at least \(1/T\). In a product with input and output in \(D\) all intermediate points and both possible transfer orders are in \(D_*\). For a transfer \((u,v)\) of \(X\) and one \((u',v')\) of \(Y\), write their entries as \(a(p)\), \(b(p)\). The corresponding difference is
\[
 a(p+u')b(p)-b(p+u)a(p)
 =[a(p+u')-a(p)]b(p)-[b(p+u)-b(p)]a(p).
\]
In the first bracket expand \(a(p)\) *at* \(p+u'\), and in the other expand \(b(p)\) at \(p+u\). Thus the compressed commutator is the sum for \(k\ge1\) of
\[
 (-1)^{k+1}P\left(X^{[k]} \operatorname{ad}_p^k Y-
                       Y^{[k]} \operatorname{ad}_p^k X\right)P ,
\]
where \(\operatorname{ad}_p Y=[p,Y]\) multiplies each entry by its transverse transfer. For a finite Fourier polynomial these identities follow entrywise and the Taylor series converge uniformly on each allowed pair. In particular no regularity of the sharp strip edges was used. The trace-norm sum is bounded by
\[
 200(T/\sqrt{QR})\,\nu_Q\nu_R
 \sum_{k\ge1}(64TQR)^k
 \le 25600\, T^{3/2}\nu_Q\nu_R
\]
by (P4), (P11) and \(TQR<1/128\). This proves (P12).

### 4.3. Projection errors at the grid

Write \(X^d=\sum_iP_i X P_i\), \(Y^o=PYP-Y^d\). For \(Q\le R\) the diagonal and the off-diagonal blocks of \(P[X^d,Y]P\) are respectively \([X^d,Y^d]\) and \([X^d,Y^o]\). To replace \(X^d\) by \(X\) consider, for instance, \(P(X-X^d) Y P\). The intermediate momentum lies within \(Q\) of a grid point. Indeed the \(X\)-entry crosses a boundary, including the case of an input outside \(D\). For the projection \(S_Q\) on this neighborhood of the infinite grid we have
\[
 \|P(X-X^d) Y P\|_1\le \|X S_Q\|_2\|S_Q Y\|_2 .
\]
This follows by inserting \(S_Q\) and deleting some entries in the first square sum. Similarly the other order is bounded by \(\|Y S_Q\|_2\|S_Q X\|_2\). Each expected squared norm with \(S_Q\) is at most \(\min(1,2Q/r)\) times the corresponding full squared norm, since the unrestricted \(X,Y\) do not depend on the grid. Cauchy–Schwarz in the grid shift gives at most
\[
 400(T/r)\sqrt{Q/R}\,\nu_Q\nu_R
\]
for the sum of both errors. For \(Q>R\), exchange \(X,Y\) for the diagonal commutator. For \([X^d,Y^o]\) use the two products directly with \(S_R\) inserted next to \(Y^o\), since this factor crosses a grid boundary. The bound for these two products is then \(400(T/r)\sqrt{R/Q}\,\nu_Q\nu_R\).

Pinching costs one and taking the off-diagonal part at most two. Use \(T^{3/2}\le T/r\) in (P12), which holds since \(T\le 1/t=1/r^2\). The estimate per pair is thus at most \(2^{17}(T/r)\nu_Q\nu_R\). Since \((\sum\nu_Q)^2\le2\ell\), summing proves (P10).

## 5. Conjugation by the actual one-sign evolution

Keep the sign fixed. With \(H_\sigma=H_f-\sigma e B^d\) on \(D\), let
\[
 Y_T=\int_0^T \exp(is H_\sigma)B^o\exp(-is H_\sigma)\,ds.
\]
The crucial replacement, valid for \(0<T\le1/t\), is
\[
 \mathbb E\|Y_T-B_{[0,T]}^o\|_1
             \le 2^{22}e\ell^2 T/r.                               \tag{P13}
\]
Here and below these matrices are independent of the common axial variable. We prove this without a smallness assumption on \(eT\).

Let \(B^d(s),B^o(s)\) denote the free conjugates, whose integrals are \(B_I^d,B_I^o\). Set \(U(s)=\exp(isH_f)\exp(-isH_\sigma)\), so \(U'=i\sigma e B^d(s)U\). This derivative identity holds strongly from the integral equation, since the perturbation is bounded. For \(I=[l,h']\) define
\[
 U_I=U(h')U(l)^*,\quad Z_I=\exp(i\sigma e B_I^d),\quad
 Y_I=\int_I (U(s)U(l)^*)^* B^o(s)(U(s)U(l)^*)\,ds .
\]
Thus \(Y_{[0,T]}=Y_T\). For the left and right halves, labeled \(1,2\), we have
\[
 U_I=U_2 U_1,\qquad Y_I=Y_1+U_1^*Y_2U_1 .
\]
All strong integrals here can also be taken in \(\|\cdot\|_2\) and \(\|\cdot\|_1\) by boundedness, strong continuity on the fibres and the finite transverse trace.

For bounded self-adjoint \(C,D'\) one has
\(\|e^{iC}e^{iD'}-e^{i(C+D')}\|_1\le\|[C,D']\|_1/2\). Indeed differentiate \(e^{-is(C+D')}e^{isC}e^{isD'}\) and use
\(\|[e^{isC},D']\|_1\le s\|[C,D']\|_1\) for \(0\le s\le1\), itself obtained by integrating the derivative of the conjugation of \(D'\). Hence
\[
 \|U_I-Z_I\|_1
 \le\sum_{j=1,2}\|U_j-Z_j\|_1
       +(e^2/2)\|[B_2^d,B_1^d]\|_1.
\]
For intervals of length \(s\le1\) the direct bound \(e^2s^2\) suffices. Both \(U_I,Z_I\) differ from \(I_{\rm id}+i\sigma e B_I^d\) by at most \(e^2s^2/2\) in operator norm by one integration of the first-order difference, and \(\tau(P)\le1\). Subdivide down to length at most one. There are at most \(2\ell\) splitting levels, each with total length \(|I|\). By (P10),
\[
 \mathbb E\|U_I-Z_I\|_1\le 2^{20}e^2\ell^2 |I|/r,\qquad
 \mathbb E\|U_I-Z_I\|_2^2\le 2^{21}e^2\ell^2 |I|/r,                \tag{P14}
\]
the latter by (P4) and unitarity.

Next \(\|Y_I-B_I^o\|_1\) is bounded by the sum of its two child errors and
\[
 \|[U_1,B_2^o]\|_1\le e\|[B_1^d,B_2^o]\|_1
                   +2\|U_1-Z_1\|_2\|B_2^o\|_2 .
\]
For \(|I|\ge1\), (P10), (P14) and Cauchy–Schwarz bound the expectation of the right side by \(2^{20}e\ell |I|/r\). For \(|I|\le1\), direct integration using \(\|B^o\|\le2\) and \(\|U(s)U(l)^*-I_{\rm id}\|\le e(s-l)\) gives \(\|Y_I-B_I^o\|_1\le 2e |I|^2\). Subdividing once again proves (P13).

## 6. Spectral blocks within one sign

Take spectral intervals or unions for \(H_\sigma\) within \([-a,a]\), \([-b,b]\), where \(a,b\ge t\), with projections \(E_a,E_b\) respectively. Put \(T=1/(4\max(a,b))\). On rectangular matrices between these subspaces the map
\[
 \mathcal M(X)=T^{-1}\int_0^T \exp(is H_\sigma)X\exp(-is H_\sigma)\,ds
\]
differs from the identity in either full trace ideal norm by at most \((a+b)T/2\le1/2\) times the norm of \(X\). This uses \(\|(\exp(isH_\sigma)-1)E_a\|\le sa\), and the analogous estimate on the right. Hence the inverse given by the geometric series has norm at most two in each ideal. The two inverses agree on their intersection, since the series also converges fibrewise in the same way.

Now \(\mathcal M(E_a B^o E_b)=E_a Y_T E_b/T\). Apply the inverse separately to \(E_a B_{[0,T]}^o E_b/T\) and the remaining error. The resulting splitting \(E_a B^o E_b=X_2+X_1\) obeys
\[
 \begin{split}
 \mathbb E\|X_2\|_{\mathcal T,2}^2
      &\le 8\min(a,b)\,2^8/(r T),\\
 \mathbb E\|X_1\|_{\mathcal T,1}
      &\le 4\sqrt{ab}\,2^{22}e\ell^2/r .
 \end{split}                                                     \tag{P15}
\]
This follows at once from (P6), (P10) and (P13). The first estimate treats the free interaction in mean square. For the second, the use of the trace norm is essential to the power of \(e\) obtained here.

## 7. Rank and spectral counting

Put \(D_t=|L|+t\) and \(K=-eD_t^{-1/2}W D_t^{-1/2}\). We show
\[
 \mathbb E\,\mathcal T({\bf1}_{(1/8,\infty)}(|K|))
           \le 2^{34}\ell^4 e^2/r\le t/32.                     \tag{P16}
\]
In each sign use the window \(|L_\sigma|<t\), followed by \(a/2\le|L_\sigma|<a\) for \(a=2^j t,\ j=1,2,\ldots\), up to and including the first \(a\ge1\). The first window is assigned \(a=t\). Thus there are at most \(2\ell\) windows per sign, with \(\|D_t^{-1/2}\|\le\sqrt{2/a}\) on each. The total of the blocks in \(K\) having one or both sides beyond this list has norm at most \(6e/\sqrt t\le1/32\), by using the high projection on the left first and then the remaining terms with high projection on the right.

On each remaining pair with widths \(a,b\) the two weights and \(e\) together cost at most \(2e/\sqrt{ab}\). Use (P9) for opposite signs and (P15) for equal signs. This gives
\[
 K=K_\infty+K_2+K_1,\quad
 \|K_\infty\|\le 1/32,\quad
 \mathbb E\|K_2\|_{\mathcal T,2}^2\le2^{19}\ell^3 e^2/r,\quad
 \mathbb E\|K_1\|_{\mathcal T,1}\le2^{28}\ell^4 e^2/r.
\]
In detail, the squared second-ideal cost per pair is at most \(2^{15}\ell e^2/r\) since \(\min(a,b)/T=4ab\), and these squared norms add on the at most \(16\ell^2\) matrix blocks. The first-ideal cost per equal-sign pair is at most \(2^{25}e^2\ell^2/r\), summed over at most \(8\ell^2\) pairs. On each fibre discard the right singular subspaces of \(K_2,K_1\) with singular values \(>1/32\). On the common complement the norm of \(K\) is at most \(3/32\). Its singular count above \(1/8\) is thus bounded by the sum of the two discarded dimensions, bounded in integrated mean by \(32^2\mathbb E\|K_2\|_{\mathcal T,2}^2+32\mathbb E\|K_1\|_{\mathcal T,1}\). This gives (P16) since \(t^{3/2}=2^{39}e^2\ell^4\).

Here is the counting argument for these operators unbounded in both directions. On each fibre,
\[
 \operatorname{rank}{\bf1}_{(-4t,4t)}(\widetilde L)
 \ \ge\ \operatorname{rank}{\bf1}_{(-t,t)}(L)
          -\operatorname{rank}{\bf1}_{(1/8,\infty)}(|K|).         \tag{P17}
\]
Otherwise choose a unit \(x\) in the small \(L\) window orthogonal to the indicated \(\widetilde L\) window and such that \(D_t^{1/2} y\) avoids the large singular subspace, where \(y\) is the inverse of \(\widetilde L\) applied to \(x\) on the complement of its window. These are linear constraints of the two stated codimensions at most. We have \(\|y\|\le1/(4t)\), \(y\in D(L)\), and
\[
 \begin{split}
 \|D_t^{1/2} y\|
 &\le \|D_t^{-1/2} L y\|+t\|D_t^{-1/2}y\|\\
 &\le 5/(4\sqrt t)+(1/8)\|D_t^{1/2}y\|
 \end{split}
\]
by \(\widetilde L y=x\). This gives \(\|D_t^{1/2}y\|\le 2/\sqrt t\). But then
\[
 1=|\langle x,\widetilde L y\rangle|
 \le \|Lx\|\|y\|+(1/8)\|D_t^{1/2}x\|\|D_t^{1/2}y\|
 \le 1/4+\sqrt2/4<1 .
\]
This contradiction proves (P17) without counting all negative eigenvalues. Now (P5), (P16) prove (P3).

## 8. From the two signs to the scalar operator

Let \(\widetilde P={\bf1}_{(-4t,4t)}(\widetilde L)\). For a pair \(y=(y_+,y_-)\) put \(S y=G(y_++y_-)\), extended by zero outside \(D\). Let \(\Xi\) be the diagonal projection selecting the plus copy on \(z\ge0\) and the minus copy on \(z<0\). Set \(J=S\Xi\). We have \(\widetilde L=A-e S^*V S\). For \(y=\widetilde P y\),
\[
 \|Ay\|\le6e\|y\|,\quad
 \|(1-\Xi)y\|\le12 e\|y\|,\qquad \|Jy\|\ge\tfrac12\|y\| .        \tag{P18}
\]
Indeed on an inactive copy \(|A_\sigma|\ge1/2\), and on the two disjoint active regions \(G\ge1/\sqrt2\). Also \(\widetilde P\le2 f_{6e}(A)\) as in (10) of NOTES.md by bounding \(f_{6e}(A)^{-1/2}\widetilde P\). Its full trace is finite by the axial integral of the free weight.

Write \(E(\xi)=|\xi|^2-1\), \(F=f_{2e}(E)\) as before. On the active copies the free symbol is \(E=2d A_\sigma+A_\sigma^2\), so \(H=E-eV\) obeys
\[
 P H J y= (G^{-1},G^{-1})\Xi\,\widetilde L y
            +J A^2 y + e PV (S-J)y.                            \tag{P19}
\]
Here \((G^{-1},G^{-1})\Xi S^*=P\). We use (P19) after multiplication by \(F^{1/2}\). On the active copies \(F^{1/2}|A_\sigma|\le4e\) since \(|z|+d\ge1/2\), so the middle term then has norm at most \(24 e^2\|y\|\). The last costs at most \(12\sqrt2\,e^2\|y\|\). The first costs at most \(4\sqrt2\,t\|y\|\). Thus the filtered interior residual has norm at most \(50t\|y\|\). These formulas hold for \(y\in D(A)\) after filtering, interpreted as bounded multipliers where appropriate. Indeed \(F^{1/2}H\) itself extends to a bounded operator, so inequality (3) in NOTES.md extends from the dense domain to all \(L^2\). No second axial derivative of the evolved state is assumed.

We need the following estimate on escaping the strip:
\[
 \mathbb E\| F^{1/2}(1-P)VJ\widetilde P\|_{\mathcal T,2}^2
 \le 2^{26} e^2 .                                                \tag{P20}
\]
Use \(\widetilde P\le 2f_{6e}(A)\) and unfold the trace as for (11) of NOTES.md. At each input momentum in the strip only one sign is active. Thus we have the bound
\[
 2\sum_q |V_q|^2 \int_{\mathbb R^2}
 \mathbb E\left[
 {\bf1}_{p\in D,\ p+u\notin D} G(p)^2 f_{6e}(|z|-d(p))\right]
 F(\xi+q)\,d\xi.                                                 \tag{P21}
\]
On \(|z|>2\) the axial weight is at most \(144 e^2/z^2\), so the integral there costs at most \(144 e^2\) since \(|D|\le1\). On \(|z|\le2\) it is bounded by \(f_b(E(\xi))\) with \(b=24e\). We can also enlarge \(F(\xi+q)\) to \(f_b(E(\xi+q))\).

The two random strip endpoints each have a density bounded by 16. Indeed the allowed integers number at least \(1/(16r)\), and for each endpoint their shift intervals are disjoint up to endpoints. The event in (P21) forces the distance of \(p\) to a strip endpoint to be at most
\[
 |p+u-h|-|p-h|\ \le\ \min(|u|,|2p+u|+r).
\]
Consequently its probability is at most \(64\min(|q|,|2\xi+q|+r)\).

For convenience we verify the needed two-dimensional integral. For \(Q=|q|>0\) take coordinates \(\xi=(x,y)\) with the first along \(q\). Write \(E=|\xi|^2-1\), \(E'=|\xi+q|^2-1\), \(f=f_b(E)\), \(f'=f_b(E')\). We claim
\[
 \int f f'\min(Q,|2\xi+q|+r)\,d\xi\le200 b^2.                   \tag{P22}
\]
Use \(\int f\le\pi^2 b\) from polar integration, \(|E|f\le b/2\) and the same with primes. Thus \(\int ff'(|E|+|E'|)\le\pi^2 b^2\). The change to \(E,E'\) has absolute Jacobian \(4Q|y|\) and at most two preimages off the axis, so \(\int ff' 2Q|y|\le\pi^2 b^2\). For \(Q<1\) this suffices where \(|y|\ge1/2\). Otherwise \(Q\le4(|E|+|E'|)\), since either \(|E|\ge1/4\) or \(|x|\ge1/\sqrt2\) and \(|E'-E|=Q|2x+Q|\).

For \(Q\ge1\), use \(|2\xi+q|\le |E'-E|/Q+2|y|\). To handle \(r\le\sqrt b\), note
\[
 f f'\le4 f_b(E'-E)(f+f'),\qquad
 \int_{\mathbb R} f_b(y^2-c)\,dy\le10\sqrt b
\]
for every real \(c\). The first follows from \((E'-E)^2\le2(E^2+(E')^2)\). For the second, \(|y^2-c|\le s\) has length at most \(2\sqrt{2s}\). Use \(s=b\) and the successive layers \(2^j b<|y^2-c|\le2^{j+1}b\), \(j\ge0\), summing \(2\sqrt{2b}+4\sqrt b\sum_{j\ge0}2^{-3j/2}<10\sqrt b\). Since \(E'-E=2Qx+Q^2\), integrating first in \(y\) gives \(\int ff'\le40\pi b^{3/2}/Q\). This proves (P22). The zero transfer never leaves the strip. Substitution in (P21) gives (P20), since \(2(64\cdot200\cdot24^2+144)<2^{26}\).

## 9. Conclusion and explicit powers

Let \(N=\mathbb E\,\mathcal T(\widetilde P)\ge t\). Apply (3) of NOTES.md to the columns of \(J\widetilde P\) and take the integrated root mean square including the random grid. By (P18)–(P20),
\[
 \frac{g}{2\sqrt2}\sqrt N\le 50t\sqrt N+2^{13}e^2.
\]
The last term divided by \(\sqrt N\) is at most \(t\), since \(t^{3/2}=2^{39}e^2\ell^4\). Thus \(g\le 2^8 t\), and (1) gives \(w\le 2^{10} t\). This is the first inequality in (P1). The second follows by maximizing \(e^{1/30}\log_2^{8/3}(2/e)\) for the contrast variable \(e\). With \(x=\log(2/e)\) the maximum occurs at \(x=80\) and is less than \(2^{15}\). More generally this gives every power below \(4/3\) with an explicit constant.

## 10. Checks, provenance and limitations

**Numerical.** The scripts are in the submission's scripts directory and the recorded runs are in output. The programs use dense finite matrices, sampled Fourier transfers and quadrature. None supplies a proof.

* check_pairs.py tests the two-window spectral convolution, (P6)–(P8), the inverse of the short average, analytic continuation and the tangent and complementary estimates for (P9).
* check_evolution.py checks the complex displacement bound, the product expansion in (P12), the random boundary factors and projection identities, and the two unitary recursions including the commutator error. Rationalizing the difference of two square roots avoids spurious loss of precision in the Taylor check.
* check_assembly.py checks (P17) on 1,500 random indefinite matrices, the inverse-vector and singular-count bounds, the signed synthesis, (P18)–(P22), and the larger constants.
* check_forward.py includes the mass and preconditioning checks used in both dimensions.

**Proved here / sources.** This uses the operator facts opened and listed in NOTES.md, with elementary Fourier, complex-variable and Hilbert-space arguments given above. The use of a weighted singular count was suggested by the supplied attempt C, §1. Its semiboundedness hypothesis is absent from (P17), whose proof is given here. The auxiliary dispersion was inspired by attempt B, §5b. No theorem from a seed is assumed.

**Heuristic / unsuccessful approaches.** A single free filtering width of order \(e\) at backscattering only gives the \(5/4\) exponent. Replacing all interactions by their absolute norms in a long time integral can introduce a factor \(eT\), which is unbounded at the desired resolution. The two recursions above use unitarity to circumvent that problem. The logarithms in (P1) include sums over energy windows and time subdivisions. I do not know if they occur in the optimal upper bound. This result does not prove a matching construction.
