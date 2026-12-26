# The uniform bounds

**Proved.** For the full range \(0<\delta\le1/2\), with arbitrary cells and measurable media as in the question,
\[
 W_3(\delta),\,W_{\rm M}(\delta)\le 2^{410}\delta^{5/3},\qquad
 W_2(\delta)\le 2^{410}\delta^{4/3}.                           \tag{R1}
\]
This is the main proof. Labels (P4)–(P7) and (P17) are shared with [the planar proof](planar.md) for the same auxiliary facts. Every such fact needed here is proved again below. The constants leave considerable slack. [The planar variant](planar_sharp.md) gives a smaller constant for \(W_2\). For this proof the only prerequisites from [NOTES.md](NOTES.md) are the reduction (1), the Fourier conventions in §2 and the measurability observation in §3. The calculation is for spectral parameter \(\lambda\), with no passage to frequency. Equations have individual identifiers so that optional refinements can cite them.

## Guide to the proof

Every claim in §§1–11 is **proved**. The last section records the numerical tests and open issues.

1. Divide the sphere into sectors. For **each pair separately** one can parametrize both sectors well by the same transverse momentum \(p\). An auxiliary first-order operator on each cylinder has exactly constant integrated density of states, even with the full potential in its diagonal sector. We need to control interactions between *different* sectors. We estimate singular values after weighting by the two absolute energies plus \(t\), where \(t\) is the proposed gap scale.
2. On a pair of spectral windows, it suffices to integrate the interaction along two evolutions for a short enough time \(T\). The resulting matrix is independent of the common axial momentum. A square-sum estimate is good for its main part. **For its error we estimate the trace norm**, which charges a large singular value only linearly.
3. In the same axial sign, crossing a sector edge reduces the squared mass of nearly parallel transfers. Near opposite directions there is a different gain. On the band \(|p+p'|\lesssim\phi\), each transfer \(p'-p\) restricts \(p\) to volume \(O(\phi^{d-1})\). For greater separations or nonparallel transfers we exploit the separation of velocities. We extend the dynamics on small patches in a way that keeps those velocities separated on the whole space. This gives a square-sum estimate by an integral over translations of the patches.
4. For the error in this replacement, compare each evolution with the exponential of its integrated free perturbation. Large slow phases are allowed. Commutators of time integrals have an extra small factor for two small transverse transfers. A dyadic time subdivision then bounds the cost of changing evolutions. A second use of subdivision improves the error at large angular separations and allows the use of longer averaging times there.
5. The natural comparison time is \(T_0=e^{-4/3}\), where the cost \(e^2T^{3/2}\) of the commutators is of order one. In three dimensions the two main costs at this time, with constants omitted, are \(e^2/(tT_0)\) and \(e^2 T_0^{1/4}\). Both are at most order \(t\) for \(t\ge e^{5/3}\). In two dimensions the square-sum estimate carries an extra factor at most \(\sqrt{T_0}\), the trace-norm estimate at most \(T_0^{1/4}\), and one takes \(t\ge e^{4/3}\).
6. A comparison of spectral weights transfers the bounds back to the physical sectors. A counting argument for operators unbounded in both directions then leaves a positive integrated count within \(O(t)\) of zero. The transfer includes the errors at sector boundaries and the Maxwell longitudinal fields.

## 1. Sectors and cylinders

Let \(n=d-1\) be the transverse dimension. Reserve \(d(p)\) for the function below. With the normalized contrast \(e\) in (1) put
\[
 \ell=\log_2(2/e),\qquad r=e^{2/3},\qquad
 \zeta=e^{(n+3)/3},\qquad t=2^{400}\zeta .
\]
If \(t\ge e\), (1) suffices. Thus \(e<2^{-600}\), and \(\ell^{16}e^{1/3}\le1\) by monotonicity for \(\ell\ge601\). Any list \(t,2t,\ldots\) through the first term at least one has at most \(2\ell\) members. These and \(e/\sqrt t\le 2^{-200} e^{1/6}\) will be used below.

Let \(P_0\) denote restriction to \(|E|\le2^{-8}\), \(E(\xi)=|\xi|^2-1\), with only the transverse fields retained for Maxwell. Let \(C=P_0 H P_0\) on this range. Then for every vector \(x\) of the range,
\[
 g\|x\|\le \|Cx\|+512e^2\|x\|.                                    \tag{S3}
\]
On the complement the free operator has inverse of norm at most 256, also on longitudinal components. After perturbation the inverse of the compression has norm at most 512 by a geometric series. Add to \(x\) the negative of this inverse applied to \((1-P_0)Hx\). This costs norm at most \(512e\|x\|\), kills the complementary residual and feeds back at most \(512e^2\|x\|\), proving (S3).

In three dimensions partition the unit sphere by the half-open cubes of a Cartesian grid of side \(1/128\), translated uniformly over a cell centered at zero. Each cube labels a sector of \(P_0\) by the direction \(\omega=\xi/|\xi|\). Keep a fixed finite list of all possibly active labels, at most \(2^{27}\), since 260 choices per coordinate suffice. Denote the angular sets by \(\Omega_i\). They may be empty. Each has a fixed reference direction \(w_i\), the normalized untranslated cube center, satisfying \(|w_i-\omega|\le2\sqrt3/128<.03\) for any of its directions. Let \(C_i\) be the diagonal compression of \(C\) to this sector, and \(C_{ij}\) its off-diagonal blocks, mapping \(j\) to \(i\).

In two dimensions use 1024 equal arcs with common rotation uniform over one arc length about zero and fixed reference midpoints before rotation. The same reference accuracy holds.

For each pair separately use a fixed axial direction proportional to \(w_i\pm w_j\), with sign chosen for larger length. For a single sector use its reference direction. The absolute axial cosines in the sectors are at least \(1/\sqrt2-.03>.66\), with fixed signs \(\sigma=\pm1\). In the resulting coordinates \(\xi=(p,z)\), \(p\in\mathbb R^n\), every relevant angular set is a graph
\[
 \omega_\sigma(p)=(p,\sigma d(p)),\qquad d(p)=\sqrt{1-|p|^2},
 \qquad p\in I_i\subset\{|p|\le.76\}.
\]
Likewise the physical annular sector itself has \(|p|\le.76\). Within one sign the sets \(I_i\) are disjoint.

We record two elementary bounds on edges. For a fixed transverse point, the probability that it is within distance \(b\) of a relevant sector edge is at most \(2^{14} b\), also for the union of the edges of two relevant sectors. Indeed for \(b<2^{-14}\) the graph is Lipschitz with constant 2 there, so some coordinate of its direction is within \(2b\) of a translated grid plane. Use the three uniform translations, for each of the two signs if needed. For larger \(b\) use probability one. For a *fixed* grid the transverse area near an edge of one sector is bounded by \(2^{14}b\) in the unit disk. Indeed a spherical slab of coordinate width \(s\) has area at most \(2\pi s\) by polar integration, and orthogonal projection decreases area. Use the six faces and widths \(4b\) for \(b\le .01\), and use the area of the disk for larger \(b\).

For arcs the same bounds hold, with transverse measure now length. A motion by \(b<2^{-14}\) in the transverse coordinate changes the angle by at most \(2b\). Use the density \(1024/(2\pi)\) of the rotation for each endpoint. For a fixed arc there are just two endpoints. A displacement in chord length at most \(2b\) can change membership only within arc distance at most \(4b\) from one of them. In both dimensions, the fixed-sector bound \(2^{14}b\) also holds for the transverse set whose graph directions are within chord distance \(2b\) of an edge, by these same slab and arc arguments.

Write \(k=1\) for the number of polarizations in the scalar case, \(k=2\) for Maxwell. For the scalar case put \(R_\sigma(p)=1\). For Maxwell use the real \(3\times 2\) isometry
\[
 R_\sigma(p)=
 \begin{pmatrix} I_2-pp^T/(1+d(p))\\ -\sigma p^T\end{pmatrix}.
\]
Multiplication verifies \(R_\sigma^T R_\sigma=I_2\) and \(\omega_\sigma^T R_\sigma=0\). Use
\[
 G=(2d)^{-1/2},\qquad M_\sigma=G R_\sigma,\qquad M_i={\bf1}_{I_i} M_\sigma.
\]
On the cylinder \(|p|\le.8,\ z\in\mathbb R\) with \(k\) components put
\[
 A_i=\sigma z-d(p),\quad L_i=A_i-eM_i^* V M_i,\quad
 D_i(a)=|L_i|+a,\quad D_i=D_i(t).
\]
We retain the free complement \(p\notin I_i\) for later comparisons. The interactions have norm at most one before the factor \(e\). Each fibre has compact resolvent. Indeed bounded free spectral intervals have only finitely many labels, since both \(p,z\) would be bounded. A bounded self-adjoint perturbation preserves the domain, with equivalent graph norm, so bounded graph-norm balls still have uniformly small tails outside finite subsets. Measurability, including in the auxiliary parameters below, follows as in NOTES.md §3.

In time integrals we use the *signed* generators
\[
 H_i=\sigma L_i=z-\sigma d-\sigma e M_i^*VM_i,\qquad
 H_{f,\sigma}=z-\sigma d .
\]
Both signs then have coefficient one on \(z\). For a pair denote the output sign by \(\sigma\) and the input sign by \(\rho\). Use \(P_i\) for the transverse indicator of \(I_i\). It commutes with \(H_i\), so when both ends of an interaction include \(M_i\) and \(M_j\) we may work on the indicated sets. For a reciprocal transfer \(q=(u,v)\), input transverse momentum \(p\), output \(p'=p+u\), write
\[
                   \Delta=v-\sigma d(p')+\rho d(p).             \tag{S4}
\]
This is the free energy difference in the signed evolution.

## 2. Trace and counting tools

Write \(\mathcal T\) for the full trace of NOTES.md, integrating over the reciprocal cell with no normalizing factor. Its norms are \(\|\cdot\|_{\mathcal T,j}\) for \(j=1,2\). A second trace \(\tau\) applies to matrices independent of the common axial momentum. Such a matrix has entries \(X_q(p)\) from label zero to label \(q\) in the fibre at \((p,z)\). At a general input label \(q'=(u',v')\) and output label \(q'+q\) the same entry is \(X_q(p+u')\). All restrictions are applied at the momentum of the corresponding label. On zero-extended matrices, possibly with several components or copies, set
\[
 \tau(Z)=\int \operatorname{tr} Z_0(p)\,dp,\qquad
 \|X\|_2^2=\tau(X^*X)=\int\sum_q |X_q(p)|_F^2\,dp,\qquad
 \|X\|_1=\tau(|X|),
\]
where \(|\cdot|_F\) is the Frobenius norm. We take the sum over copies in these formulas. The trace is finite on the identity when there are finitely many components and the transverse sets have finite measure. Common momentum translations in all factors preserve the full-space square sums, including when the projections of the lattice are dense.

Changing \(p\) to \(p+u\) in the sum proves \(\tau(X^*X)=\tau(XX^*)\), hence cyclicity by polarization. Functional calculus preserves the covariance. In particular the polar factor is the strong limit of \(X(|X|+1/n)^{-1}\) (on the kernel take zero), a contraction, as follows from the spectral theorem for \(|X|\) and \(\|Xy\|=\||X|y\|\). This gives
\[
 \|X\|_1=\sup_{\|C\|\le1}|\tau(CX)|,\quad
 \|XY\|_1\le\|X\|_2\|Y\|_2,\quad
 \|X\|_2^2\le\|X\|\|X\|_1.                                   \tag{P4}
\]
For the upper estimate in the supremum use the polar factor, split \(|X|\) into two square roots and apply Cauchy–Schwarz. These proofs give the ideal inequalities for a bounded factor and unitary invariance. Block pinching \(X\mapsto\sum_iP_i X P_i\) contracts both norms, being an average of conjugations by diagonal signs. The full trace norms \(\|\cdot\|_{\mathcal T,j}\) use the same conventions with the ordinary fibre traces integrated over a reciprocal cell, and the same inequalities when finite, by taking sums of squares and Cauchy–Schwarz. In particular, estimates of products of two Hilbert–Schmidt matrices follow by testing finite matrix sums. When using trace-norm limits in the full trace one can take a subsequence with summable differences and use the fibrewise trace-norm limits almost everywhere.

We will also use the transverse trace with unbounded transverse sets. The proof of cyclicity for squares still holds by nonnegative summation. In particular for two bounded operators of finite square sum the product inequality in (P4) follows as follows. With \(XY=U|XY|\), the diagonal of \(U^*XY\) is absolutely summable and integrable by Cauchy–Schwarz on the entries of \(X^*U,Y\). This also gives the corresponding inequality for rectangular factors and finite sums. For measurability of the families we use pointwise limits on the countable coordinate basis. For the time integrals, diagonal entries of strongly measurable bounded operator families are measurable and have the usual scalar integrals. We will use the strong integral of bounded operators, or the integral in the kernel Hilbert space below. The estimates in both trace norms pass to limits of strongly convergent operators and their adjoints by lower semicontinuity. For example, for a uniformly bounded sequence of matrices use polynomial approximation to the square root on a common compact interval and then the nonnegative diagonal sums.

**The axial shift.** Write \(E_i(I)={\bf1}_I(H_i)\) and \(P^i_a=E_i([-a,a])\). As in (4) of NOTES.md, the scalar shift in \(z\) gives, for a bounded \(Z\) independent of \(z\) as above and a bounded function \(f\) supported in a bounded interval \(I\),
\[
 \mathcal T\big(E_i(I) Z f(H_i) E_i(I)\big)
       =\tau(Z)\int_I f(y)\,dy.                                  \tag{P5}
\]
For \(Z=C^*C\) and \(f\) an interval indicator this follows by taking the trace with \(C,C^*\) outside, unfolding and integrating \(z\) against the spectral measure of the vector \(C^*\mathbf e_0\) at each \(p\). Extend by linearity and bounded convergence. Thus any interval of length \(2t\) in \(L_i\), restricted to \(P_i\), has integrated count \(2tk|I_i|\), including either choice of endpoints. For \(X\) from sector \(j\) to sector \(i\),
\[
 \|P^i_a X P^j_b\|_{\mathcal T,2}^2\le2\min(a,b)\|X\|_2^2,\qquad
 \|P^i_a X P^j_b\|_{\mathcal T,1}\le2\sqrt{ab}\|X\|_1.        \tag{P6}
\]
The first follows by dropping one projection. For the second split \(X\) at the two square roots of \(|X|\) and use (P5) on each side. These upper bounds still apply with smaller spectral projections.

**Kernel representation.** On the Hilbert space of kernels with the transverse square norm, use
\[
 (\mathcal D_0 X)_q(p)=\Delta X_q(p),\qquad
 \mathcal D X=\mathcal D_0 X-e\sigma B_i X+e\rho X B_j,\qquad
 B_i=M_i^*VM_i .                                               \tag{P7}
\]
Left and right multiplication here are self-adjoint of norm at most one. This follows by (P4) or its square-sum proof, first on kernels bounded and supported on a finite list of labels and bounded transverse sets. These give bounded covariant matrices, and are dense in the kernel Hilbert space. Thus \(\mathcal D\) is self-adjoint on the real diagonal domain of \(\mathcal D_0\). For a bounded \(X\) of finite square sum, the kernel of
\(\exp(isH_i) X\exp(-isH_j)\) equals \(\exp(is\mathcal D)X\).
The free groups just multiply by \(\exp(is\Delta)\). For the rest expand the two groups about their free groups by iterating the integral equation for a bounded perturbation. Indeed, differentiation with the free group removed is valid first on domain vectors and then the integral identity holds by density. Products of the two series coincide with the series for \(\mathcal D\), by ordering the left and right times together. The tails are bounded by those of the exponential series with parameter \(2e|s|\) times the initial norm, both in operator norm and in square sum by the ideal inequalities. The identification follows by taking entries, using a subsequence if needed. This argument also applies on unrestricted transverse spaces and with different bounded self-adjoint perturbations on the two sides.

**A graph estimate for counting.** For a self-adjoint \(L\) and bounded self-adjoint \(W\) on a fibre let \(\widetilde L=L+W,\ D_t=|L|+t,\ K=D_t^{-1/2}W D_t^{-1/2}\). Use this with finite-rank bounded windows. We have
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
This contradiction proves (P17) without counting all negative eigenvalues. It continues to hold with an arbitrary subspace of the trial window and with only the constraints from the target window that can act on that subspace. The singular count of a compact operator \(K\) above \(\eta>0\) is at most \(r'\) if \(K\) is a sum of norm at most \(\eta\) and rank at most \(r'\), by intersecting with the kernel of the rank part. Throughout we can truncate \(K\) at \(\eta\) by its right singular projection, paying integrated rank bounded by \(\eta^{-j}\|K\|_{\mathcal T,j}^j\) for \(j=1,2\). Such projections are measurable by spectral calculus. All rank arguments are fibrewise before integrating.

## 3. Weighted interaction and time scales

For each pair \(i\ne j\) we will prove
\[
 eD_i^{-1/2} M_i^* V M_j D_j^{-1/2}=K_\infty+K_2+K_1,\qquad
 \begin{cases}
  \|K_\infty\|\le4e/\sqrt t,\\
  \mathbb E\|K_2\|_{\mathcal T,2}^2\le2^{220}\zeta,\\
  \mathbb E\|K_1\|_{\mathcal T,1}\le2^{260}\zeta .
 \end{cases}                                                     \tag{R2}
\]
Expectations include the angular partition and any auxiliary independent translations. One can work throughout with bounded families. For example the terms in a decomposition obtained by spectral window projection, time integration and the inverse short average below are bounded, even if the estimates will only be used in a trace norm.

**Spectral windows.** Split \(|L_i|,|L_j|\) into windows indexed by \(a,b=t,2t,\ldots\) through the first width at least one. Each is the interval from half that width to the width, except the first which starts at zero. Include the lower and exclude the upper endpoint. Denote the maximum of \(a,b\) by \(\lambda_0\), and put \(m=\lambda_0/t\). The spectral tails after the list give \(K_\infty\), by taking first all interactions with the left high projection, then the remaining ones with the right high projection. The high weight is at most one and the other at most \(1/\sqrt t\).

For clarity, for any part \(X\) of \(M_i^*VM_j\) independent of \(z\), and any \(0<T\le1/(4\lambda_0)\), set
\[
          Y(T)=\int_0^T\exp(is H_i)X\exp(-isH_j)\,ds .
\]
If \(Y=Y_2+Y_1\), both independent of \(z\), the corresponding weighted spectral block has a splitting with squared and first costs at most
\[
      \frac{32e^2}{\lambda_0T^2}\,\mathbb E\|Y_2\|_2^2,\qquad
      \frac{8e}{T}\,\mathbb E\|Y_1\|_1.                           \tag{R4}
\]
Indeed on rectangular maps between the two window subspaces the average by the two groups differs from the identity by norm at most \((a+b)T/2\) in either full ideal. Use \(\|\exp(is H_i)-1\|\le sa\) on the left window and the analogous bound on the right. The average has inverse of norm at most two by the geometric series, which also works in operator norm and fibrewise. Thus compress each term in the splitting to these windows by (P6), divide by \(T\), and apply this inverse. The weights cost at most \(2e/\sqrt{ab}\) together. This proves (R4), and the time is free to vary between terms.

**Angular bands.** Write
\[
 T_*=\min(r^{-2}m^{-1/2},\,1/(4\lambda_0)).
\]
If \(T_*<1\), then \(\lambda_0>1/4\), since \(r^{-2}\sqrt{t/2}>1\). Use the original interaction in \(K_2\), with squared cost at most \(2^{10}e^2\) by (P6) and \(\|M_i^*VM_j\|_2^2\le 8\). For \(T_*\ge1\), write \(D_{\sigma\rho}=|p'-\sigma\rho p|\) and divide the entries into a bottom and dyadic bands, with
\[
 \begin{split}
 \phi_0&=T_*^{-1/2}\quad(\sigma=-\rho),\qquad
 \phi_0=T_*^{-1/4}\quad(\sigma=\rho),\\
 \phi&=x\phi_0,\quad x=2^j,\quad j=0,1,2,\ldots,\quad
 T=\min(r^{-2}x^{1/12}m^{-1/2},\,1/(4\lambda_0)).
 \end{split}                                                     \tag{R3}
\]
The bottom uses \(T_*\). Stop at the first \(\phi\ge2\). In particular \(r\le\phi_0,\ \phi\le4,\ T\ge T_*,\ \phi\sqrt T\ge x\). In equal signs \(e^2 T\le r x^{1/12}\le\phi^2\). In one transverse dimension \(T=T_*=1/(4\lambda_0)\) since \(t\ge r^2\).

Take a smooth nonincreasing function \(\psi\) equal to one through 1, zero from 2 onwards with derivative bounded by 4, for instance a linear ramp over \([5/4,7/4]\) smoothed by a positive kernel of radius \(1/8\). The bottom multiplier is \(\psi(D_{\sigma\rho}/\phi_0)\), and for \(j\ge1\) use
\[
 \chi_\phi(p',p)=\psi(D_{\sigma\rho}/\phi)-\psi(2D_{\sigma\rho}/\phi).
\]
Their sum is one. Each such entry multiplication preserves boundedness. Indeed the corresponding function of \(p'-\sigma\rho p\) has integrable Fourier transform by smoothness and compact support. Fourier inversion expresses the multiplication as an integral of left and right unitary diagonal factors against integrable coefficients. In §§4–9 the word signal refers to the part \(X\) selected by one such multiplier, including any explicitly stated additional restrictions.

## 4. The time recursion and bottom bands

Consider a free diagonal generator \(H_f=z-\sigma d\) and a perturbed one \(H_d=H_f-\sigma e B\), \(\|B\|\le1\), both on a common momentum set, with \(B\) independent of common \(z\). The same formulas apply to the extensions in §5. Put
\[
 B(s)=\exp(isH_f)B\exp(-isH_f),\quad B_I=\int_I B(s)\,ds,\quad
 U(s)=\exp(isH_f)\exp(-isH_d),\quad U_I=U(l+S)U(l)^*
\]
for \(I=[l,l+S]\). Then \(U'=i\sigma e B(s)U\) strongly, and for the left and right halves \(1,2\) of \(I\) we have \(U_I=U_2 U_1\). If \(Z_I=\exp(i\sigma e B_I)\), then
\[
 \|U_I-Z_I\|_1\le
 \sum_{j=1,2}\|U_j-Z_j\|_1+(e^2/2)\|[B_2,B_1]\|_1 .
\]
Indeed \(\|e^{iC}e^{iD'}-e^{i(C+D')}\|_1\le\|[C,D']\|_1/2\) for bounded self-adjoint \(C,D'\). Differentiate \(e^{-is(C+D')}e^{isC}e^{isD'}\) and use
\(\|[e^{isC},D']\|_1\le s\|[C,D']\|_1\) on \([0,1]\), itself obtained by integrating the derivative of a conjugation. Also \(\|U_I-Z_I\|\le e^2S^2\), by comparing each with the identity plus \(i\sigma e B_I\) using one integration of the first-order error.

With two such evolutions, use subscripts \(i,j\). Write \(X(s)\) for \(X\) conjugated on the two sides by the respective free groups as in the formula for \(Y(T)\). For any interval put
\[
 Y_I[X]=\int_I (U_i(s)U_i(l)^*)^* X(s)(U_j(s)U_j(l)^*)\,ds,
 \qquad Y_I=Y_{1}+U_{i,1}^*Y_{2}U_{j,1} .                       \tag{S14}
\]
Here the subscripts 1 and 2 mean time halves in the recursion. By cancellation of free groups \(Y_I\) is \(Y(S)\) with additional free groups on its two sides at time \(l\), which do not change the norms. These are all matrices independent of the common axial momentum.

### 4.1. Free time integrals

For each sign on a given pair, partition a transverse disk of radius uniform in \([.80,.82]\), independently of the angular grid, into the relevant one or two sectors and the rest. Write \(P\) for restriction to this disk, and use superscripts \(d,o\) for the block diagonal and off-diagonal parts on the disk. For a fixed transverse point the probability of lying within \(Q\) of any partition edge including the outer edge is at most \(2^{16}Q\), by §1. Use the free potential \(B=M_\sigma^* V M_\sigma\) on the larger disk \(|p|\le.90\). In this section \(B_I^d\) is the block diagonal of \(P B_I P\). Also use \(F\), the same potential with entries multiplied by the equal-sign bottom cutoff, thus supported on transfers of transverse length at most \(2T_*^{-1/4}\). Write \(F_I^o\) for the off-diagonal part after free integration and restriction by \(P\).

For intervals \(I,K\) contained in an interval of length \(S\ge1\) we claim
\[
 \begin{split}
 \mathbb E\|[B_I^d,B_K^d]\|_1&\le2^{90} S^{3/2},\\
 \mathbb E\|F_I^o\|_2^2&\le2^{56} S,\qquad
 \mathbb E\|[B_I^d,F_K^o]\|_1\le2^{90} S^{5/4}
                           \quad (S\le T_*).
 \end{split}                                                     \tag{R5}
\]

Translate the common time interval to \([0,S]\) by conjugating by free groups, which preserves all norms used here. Group transverse transfer lengths by dyadic upper ends \(Q\) from \(1/S\) through the first \(Q\ge1.8\), the bottom group including all shorter lengths. Write \(\nu_Q^2=\sum_{q\text{ in group}} |V_q|^2\). The group \(X_Q\) of \(B_I\) has entries
\[
 a_q(p)=M_\sigma(p')^* V_q M_\sigma(p)
                      \int_I \exp(is\Delta)\,ds .
\]
Use \(X_Q^{[\alpha]}\) for the same entries with Taylor coefficients of multi-index \(\alpha\) in \(p\), without differentiating the restrictions. These estimates allow an additional transfer multiplier of modulus at most one, as for \(F\).
\[
 \|X_Q^{[\alpha]}\|_2\le 2^{16} (2^{12}S Q)^{|\alpha|}
                              \sqrt{S/Q}\,\nu_Q .                \tag{S8}
\]
Indeed, along the direction \(u/|u|\) the derivative of the phase difference in (S4) for equal signs has magnitude at least \(|u|\), with constant sign. This follows from \(-d''\ge I_n\) on the real disk. Slice by that direction, with transverse length at most two. Translate both \(p,p+u\) by complex displacements of modulus \((2^{12}S Q)^{-1}\) in each coordinate. On this polydisk all arguments have Euclidean norm less than .92. Use \(d(z)=\sqrt{1-z^T z}\), with positive real part, and transpose in the real frame formulas continued to complex arguments. There
\[
 |d(z)|\ge\sqrt{1-.92^2},\quad \|d''(z)\|\le32,\quad
 \|M_\sigma(z)\|\le8,\quad \|M_\sigma'(z)\|\le128 .
\]
These follow from the displayed frame, \(|1+d|\ge1\), \(d'=-z^T/d\), \(d''=-I/d-zz^T/d^3\), \(G'=-Gd'/(2d)\). The change in the phase difference is at most \(32\sqrt2/(2^{12} S)<1/(16 S)\). For the time integral use \(2S\) and \(3/|\Delta|\) with the *unshifted* real detuning. The second bound when \(|\Delta|\ge1/S\) follows by integrating the exponential explicitly, and otherwise the first suffices. For \(Q>1/S\) the integral of the squared minimum along the slice is at most \(24 S/|u|\le48 S/Q\). For \(Q=1/S\) use the length of the slice and \(2S\). Include the squared Frobenius norm bound \(2\cdot 8^4\) on the frame product. Extracting coefficients on the coordinate circles proves (S8), also with scalar amplitudes \(G(p+u)G(p) I_k\). For \(\alpha=0\) and real arguments the same estimate holds with \(2^8\) in place of \(2^{16}\), since \(\|M\|\le2\) there.

The squared norm of a group crossing partition edges gets an additional factor \(2^{16}Q\) in expectation. This follows entry by entry from the crossing probability, since the unrestricted entries do not depend on the random partition. Summing with \(\sum_Q\nu_Q^2\le1\) proves the squared estimate in (R5).

### 4.2. Free commutators

Write \(X_Q,Y_R\) for two groups on the larger disk. First,
\[
      \|P[X_Q,Y_R]P\|_1
          \le 2^{60}\frac S{\sqrt{QR}}\min(1,SQR)\nu_Q\nu_R.    \tag{R6}
\]
For \(SQR\ge2^{-14}\), two product bounds (P4), (S8) suffice. Otherwise \(Q,R\le2^{-14}\) and the intermediate momenta for either order, with endpoints in the random disk, stay in the larger disk.

For the scalar amplitude, fix transfers \(q,q'=(u',v')\) for the first and second groups with respective entries \(a(p),b(p)\). Their contribution to the commutator is
\[
 [a(p+u')-a(p)]b(p)-[b(p+u)-b(p)]a(p).
\]
Expand the first difference at \(p+u'\) in powers of \(-u'\). Each term of positive order is an ordinary product of \(X_Q^{[\alpha]}\) with the \(R\)-group multiplied entrywise by a signed power of \(u'\), of modulus at most \(R^{|\alpha|}\). There are at most \(j+1\) terms of order \(j\). Use (S8), (P4) and \(\sum_{j\ge1}(j+1)x^j\le4x\) for \(0\le x=2^{12}SQR\le1/4\). Including the reverse product gives a bound \(2^{47} S(SQR)\nu_Q\nu_R/\sqrt{QR}\). For Maxwell replace the frame product in each entry by \(G(p')G(p) I_k\). The amplitude difference has norm at most \(2^{10}|u|\), by orthonormality and differentiation. Its group has norm at most \(2^{16}Q\sqrt{S/Q}\,\nu_Q\) by the real integral estimate, so the correction costs at most \(2^{34}(Q+R)S\nu_Q\nu_R/\sqrt{QR}\). Here \(Q+R\le2SQR\). These computations prove (R6). They can first be made for finite Fourier polynomials. Approximation by the bounded Fejér means in NOTES.md passes to the limit in the square sums, and in the products by (P4).

To estimate \([X_Q^d,Y_R^d]\), take the block diagonal of \(P[X_Q,Y_R]P\). The difference is the pinched sum with signs of products passing through a different partition piece or outside the random disk. At the intermediate momentum one can insert the projection on the \(\min(Q,R)\)-neighborhood of the edges, since both transfers cross. More explicitly, for an endpoint piece \(P_l\) the error product is \(P_l X_Q(1-P_l)Y_RP_l\). On summing its trace-norm bound over \(l\), Cauchy–Schwarz bounds it by the product of the square norms of \(X_Q,Y_R\) restricted on their intermediate sides to this neighborhood. Indeed the outer restrictions \(P_l\) are orthogonal and the other restrictions only delete entries in a square sum. Both squared norms gain \(2^{16}\min(Q,R)\) in expectation. Hence the total error is at most
\[
                    2^{60} S \sqrt{\min(Q,R)/\max(Q,R)}\,\nu_Q\nu_R.
\]

For \([X_Q^d,Y_R^o]\), where \(Y_R\) includes the cutoff for \(F\), use just this last bound when \(Q\ge R\). It holds directly for the two products since \(Y_R^o\) crosses an edge. For \(Q<R\) take the off-diagonal part of \(P[X_Q,Y_R]P\). Replacing \(X_Q\) by its block diagonal inside this compression costs the same error bound, now with the \(Q\)-neighborhood. Indeed in the first product the deleted factor on the left is \(P X_Q-X_Q^d\), supported at intermediate momenta within \(Q\) of the edges. Its square sum is bounded by that of \(X_Q\) with this intermediate restriction. In the other product use \(X_Q P-X_Q^d\). Taking the off-diagonal part costs at most two and after the replacement gives the desired commutator exactly. These factors are allowed for in \(2^{60}\).

For the off-diagonal part of the full commutator when \(Q<R\), the proof of (R6) gains a factor \(2^{19}R\) in expectation. In every product of that proof, including in the Taylor expansion, the two steps have lengths at most \(Q,R\). Different endpoint pieces force the intermediate point within \(2R\) of an edge. Inserting this projection before taking the off-diagonal part preserves the result. The squared norms in (P4) each gain \(2^{16}\cdot 2R\) in expectation, and taking the off-diagonal part costs at most two. As \(Q<R\), the signal group is not the first, so \(R\le4T_*^{-1/4}\le4S^{-1/4}\).

For \(Q=2^i/S,\ R=2^j/S\), after removing \(S^{3/2}\) in (R6) and \(S\) in the edge estimates the numerical kernels are \(2^{-|i+j-\log_2 S|/2}\) and \(2^{-|i-j|/2}\), respectively. Their row and column sums are at most 8. Use \(2\nu_Q\nu_R\le\nu_Q^2+\nu_R^2\) and sum. Together with the extra factor above this proves (R5).

### 4.3. Consequences for the bottom bands

Use \(U_I,Z_I\) of §4 with the block diagonal potential \(B^d\). The first bound of (R5) gives
\[
       \mathbb E\|U_I-Z_I\|_1\le 2^{95} e^2 S^{3/2}.               \tag{R7}
\]
Indeed subdivide down to intervals of length at most one. The sum of commutator costs has geometric ratio \(2^{-1/2}\) and on short intervals use \(8 e^2 S^2\) by the trace mass. The squared norm costs at most twice (R7). This holds also on any one of the sectors.

For (S14) with \(X=F^o\), both sides in this same sign, subtract the integrated free conjugate \(F_I^o\). The first norm of the difference is bounded by the sum of the two child differences and
\[
 \|[U_1,F_2^o]\|_1\le e\|[B_1^d,F_2^o]\|_1
                   +2\|U_1-Z_1\|_2\|F_2^o\|_2 ,
\]
by the exponential commutator estimate of §4. Here 1 and 2 denote time halves. For \(1\le S\le T_*\) the expectation of this bound is at most \(2^{91}eS^{5/4}\) by (R5), (R7), and Cauchy–Schwarz, using \(\|F_2^o\|_2\le 8 S\) for short halves if needed. On intervals of length \(S\le1\) the difference directly costs at most \(2^{10}e S^2\), using \(\|U(s)U(l)^*-1\|\le e(s-l)\), \(\|F^o\|_2\le 8\) and the finite trace. Sum with geometric ratio \(2^{-1/4}\), then compress to the two sectors in question. Taking the integrated free conjugate in \(Y_2\), the bottom therefore satisfies
\[
     \mathbb E\|Y_2\|_2^2\le2^{56} T_* f_{\phi_0}^2,\qquad
     \mathbb E\|Y_1\|_1\le 2^{100} e T_*^{5/4},\qquad
     f_\phi=\begin{cases}\phi^{(n-2)/2}&\sigma=-\rho,\\1&\sigma=\rho.\end{cases}
                                                                    \tag{R8}
\]
For opposite signs take the whole integral in \(Y_2\). For each transfer the support \(|2p+u|\le2\phi_0\) has transverse volume at most \(\pi\phi_0^n\). By unitarity the squared norm is at most \(2\pi T_*^2\phi_0^n=2\pi T_* f_{\phi_0}^2\), as claimed.

## 5. Whole-space extensions and the two translations

Fix a nonbottom band. We will use
\[
 h=2^{-24}\phi,\quad \alpha\in h\mathbb Z^n+\theta,\quad
 |\alpha|\le .78,\qquad c_\alpha=\alpha+\eta .
\]
The vectors \(\theta,\eta\) are independent and uniform in the cube \([-h/2,h/2]^n\), also independent of the coarse grid. Each point \(\alpha\) indexes a copy of the transverse space with all reciprocal labels. Write \(\chi(w)=\prod_{l=1}^n {\bf1}_{|w_l|\le1}\cos(\pi w_l/2)\). The map
\[
             (J_i y)_\alpha(p)=\chi((p-c_\alpha)/h)y(p)
\]
is an isometry from \(I_i\), since the sum of squared windows is one there. As usual momentum multipliers on general labels use the momentum of that label. Write \(J_j\) for the corresponding map on the other side.

Use the even cutoff \(\beta\), one through radius 2, zero from 3 on and \(1-10x^3+15x^4-6x^5\) at \(x=|w|-2\in[0,1]\) in between. Define \(b(w)\) componentwise by \(w_l\beta(w_l)\) for \(-4\le w_l\le4\), extended with period 8. Put
\[
 \begin{split}
 p_\alpha&= c_\alpha+h b((p-c_\alpha)/h),\\
 d_\alpha(p)&=d(p_\alpha)+\nabla d(\alpha)\cdot(p-p_\alpha),
       \qquad M_{\sigma,\alpha}(p)=M_\sigma(p_\alpha),\\
 H_\sigma^{\alpha}&=z-\sigma d_\alpha-\sigma e M_{\sigma,\alpha}^* V M_{\sigma,\alpha}.
 \end{split}                                                     \tag{R9}
\]
The generator is self-adjoint on the real diagonal domain. On the doubled support \(|p-c_\alpha|_\infty\le 2h\) all coefficients are the original ones. In particular \(J_i\) intertwines the free groups and their extensions. Subtracting the affine function \(\nabla d(\alpha)\cdot p\) leaves a periodic dispersion, and the frame is periodic, with periods \(8h\). The use of two translations allows us to vary the slope with \(\theta\) while keeping it fixed under variation of \(\eta\).

Here are bounds for (R9). The function \(b\) has norm at most 5, first and second derivatives of norms at most 7 and 24, and third weak derivatives bounded by 256. This follows by differentiating the quintic on its transition interval, with the first three derivative bounds \(2,6,60\). It is \(C^2\) also at the joins. On the real disk of radius .82 use \(\|\nabla^2 d\|\le 32\), \(\|\nabla^3 d\|\le2^{10}\), \(\|M_\sigma\|\le1,\ \|M_\sigma'\|\le128,\ \|M_\sigma''\|\le2^{16}\). The first derivative and Hessian estimates follow from (S8), and differentiating the Hessian formula there gives at most \(3|p|/d^3+3|p|^3/d^5\) for the third derivative. For \(M_\sigma''\) use the first derivative bound of (S8) on complex disks of radius \(1/32\) in a unit direction and extract the linear coefficient. Consequently
\[
 \begin{split}
 \|d_\alpha''\|&\le 2^{14},\quad
 \|d_\alpha'''\|\le 2^{22}/h,\qquad
 \|M_{\sigma,\alpha}'\|\le2^{10},\quad
 \|M_{\sigma,\alpha}''\|\le 2^{24}/h .
 \end{split}                                                     \tag{R10}
\]
For example, all occurrences of the first derivative of \(d\) in these higher derivatives have the difference \(\nabla d(p_\alpha)-\nabla d(\alpha)\) of size at most \(192h\). The second derivative costs \(32\cdot7^2+192\cdot24\). The third costs at most \(2^{10}7^3+3\cdot32\cdot7\cdot24/h+192\cdot256/h\). The third derivative bound is also a Lipschitz bound on the Hessian.

For an integrated free conjugate on the extension, let \(w=(p-c_\alpha)/h\). Its detuning is \(\Delta=v-\sigma(d_\alpha(p+u)-d_\alpha(p))\). Holding \(w,\eta\) fixed, the derivative in \(\alpha\) of the dispersion difference equals
\[
 \nabla d(q_1)-\nabla d(q_0)+\nabla^2 d(\alpha)(u-q_1+q_0),\qquad
 q_1=(p+u)_\alpha,\quad q_0=p_\alpha .
\]
The error from \(\nabla^2d(\alpha)u\) is bounded by \(2^{10}6h\cdot7|u|\le |u|/2\). Thus the slope along \(u/|u|\) has constant sign and magnitude at least \(|u|/2\) for \(u\ne0\).

### 5.1. Periodic traces and the extended free integrals

First, on each extended copy take the transverse trace per period, by integrating the zero-index diagonal over a cube of side \(8h\). This applies to free conjugates of the potential and the interaction representation, since the affine part cancels in the detuning upon a common shift by a period. The perturbation series, or the integral equation for these unitaries, preserves periodicity. Sum this trace over the copies. Its mass is at most \(2^{10}\), since there are at most \((2/h)^n\) centers and at most two polarizations. Cyclicity follows by the same change of variable as for (P4), now using periodicity. Denote its norms by \(\|\cdot\|_{j,\rm per}\), sometimes including the expectations in the trace. The symbol \(\mathcal B_I\) denotes the direct sum of extended free integrated conjugates of \(M_{\sigma,\alpha}^* V M_{\sigma,\alpha}\) on \(I\). We claim for \(I,K\) in a common interval of length \(S\ge1\)
\[
       \mathbb E\|[\mathcal B_I,\mathcal B_K]\|_{1,\rm per}
                           \le 2^{160}S^{3/2}.                  \tag{R11}
\]

Translate the common time interval to \([0,S]\) by conjugation. For groups with transverse lengths starting at \(Q=1/S\), doubling through the first \(Q\ge1\), let \(X_Q\) be the group of \(\mathcal B_I\). The first group includes smaller lengths. The identity
\[
 \mathbb E_\theta\sum_\alpha\int_{c_\alpha+[-4h,4h]^n} dp
       =\int_{|\alpha|\le.78} d\alpha\int_{[-4,4]^n}dw
\]
means the change of variables holding \(w,\eta\) fixed. Use the slope just proved, slicing the disk along \(u\) for each transfer. In the periodic \(2\)-norm including expectation we have
\[
 \begin{split}
 \|X_Q\|_{2,\rm per}&\le 2^{10}\sqrt{S/Q}\,\nu_Q,\\
 \|\partial X_Q\|_{2,\rm per}&\le 2^{32}SQ\sqrt{S/Q}\,\nu_Q,\\
 \|\partial^2 X_Q\|_{2,\rm per}
   &\le 2^{60}\big((SQ)^2+SQ/h\big)\sqrt{S/Q}\,\nu_Q.             \tag{R12}
 \end{split}
\]
Derivatives are of entries in \(p\), along any unit directions. For clarity, the time integral with factor \(s^j,\ j=0,1,2\) is bounded by \(S^j\min(S,2/|\Delta|)\) by integration by parts. The integral of the square of the minimum along a line of \(\alpha\) is at most \(16S/|u|\) by the slope. In the bottom group simply use \(S\) times the square root of the integration volume. Include the perpendicular length at most two, the \(w\) volume at most 64 and at most two polarizations. Differentiation introduces the detuning derivatives bounded by \(2^{14}Q,\,2^{22}Q/h\) by (R10), and the frame derivative bounds there, with \(SQ\ge1\). These prove (R12). In the same way the whole part with \(|u|>1\) has squared norm at most \(2^{20}S\), and the total integral has norm at most \(2^5 S\) in the second ideal by the trace mass. Thus commutators involving transfers past the list, taken together, cost at most \(2^{20}S^{3/2}\).

More precisely one splits off all groups beyond the last \(Q\), which are a subset of \(|u|>1\), using the norm bounds also for either restricted sum.

For the remaining groups we prove (R6) with \(2^{140}\) replacing \(2^{60}\), in the expected per-period first norm. The direct product bound covers \(SQR\ge1\). In the other case first replace the matrix factors by \(G((p+u)_\alpha)G(p_\alpha)I_k\). The error in the entry amplitude is at most \(2^{12}|u|\) by (R10) and the frame isometry. It gives an extra factor \(2^{12}Q\) on the first line of (R12), which suffices as \(Q+R\le2SQR\). For the scalar factors (R12) holds with the same constants.

For one product difference in the scalar commutator let \(a(y)\) be an entry of the \(Q\) group. The required difference is \(a(y)-a(y-u')\) with \(u'\) the \(R\)-group transfer and \(y=p+u'\). If \(R<h\), expand in a Fourier series on \([-2,2]^n\)
\[
       \gamma(x)\,[a(y)-a(y-Rx)] ,
\]
where \(\gamma\) is a product of one-dimensional cutoffs, one on \([-1,1]\), zero at and beyond \(\pm2\), with transition \(1-3s^2+2s^3\) on \(0\le s=|x|-1\le1\). If \(R\ge h\), use instead \(a(y)-a(y-hx)\) on \([-4,4]^n\), periodic by construction. Write \(H=\min(R,h)\). For the Fourier coefficients \(A_j(y)\) assembled entrywise,
\[
      \sum_{j\in\mathbb Z^n}\|A_j\|_{2,\rm per}
        \le 2^{20}\Big(H\sup\|\partial X_Q\|_{2,\rm per}
                    + H^2\sup\|\partial^2 X_Q\|_{2,\rm per}\Big)
        \le 2^{84} SQR\sqrt{S/Q}\,\nu_Q.                         \tag{R13}
\]
Indeed periodic translation in \(y\) preserves the square sum. The difference costs at most \(6H\sup\|\partial X_Q\|_{2,\rm per}\). Each of the first two orders of derivatives in \(x\) has norm at most \(2^{10}\) times the parenthesis, by the product rule and the bounds \(2,6\) on cutoff derivatives in one variable. Apply Parseval to these functions with normalized measure in \(x\), and Cauchy–Schwarz with \(\sum_{j\in\mathbb Z^n}(1+|j|^2)^{-2}\le32\), obtained by shells in the maximum norm. The least fundamental frequency is \(2\pi/8\). Use \(H\le h,\ SQH\le SQR<1\) for the last inequality.

Evaluate at \(x=u'/H\), using periodicity if needed. This gives a sum of ordinary products of \(A_j\) and the \(R\) group with unit phases on its transfers. Its trace norm is controlled by (R13) times the first line of (R12) for that group. As in §4.2, the two products represent the entrywise scalar difference with no intermediate cutoffs. The reverse product difference has the same estimate with the groups exchanged. This proves the claimed version of (R6). One can first use finite Fourier polynomials for \(V\), with absolute Fourier convergence in the auxiliary variable for each entry by the same two-derivative test. Fejér approximation passes to the limit in the integrated square sums by (R12) or the elementary time bound, and in the products by Cauchy–Schwarz. The row and column sums of §4.2 give (R11).

With \(\mathcal U_I\) the extended interaction-representation increment, the first recursion of §4 therefore gives
\[
 \mathbb E\|\mathcal U_I-\exp(i\sigma e\mathcal B_I)\|_{1,\rm per}
       \le 2^{166}e^2S^{3/2}\quad(S=|I|>0).                      \tag{R14}
\]
Here the short-interval bound for \(S\le1\) is \(2^{10}e^2 S^2\) by the total trace mass. As before, the squared norm in the second ideal is at most twice the first norm.

## 6. Comparing the unitaries over long times

Let \(U_I\) be the actual increment on \(I_i\). Use the squared norm with full transverse momentum on the extended output, and put
\[
 D(S)=\left(\mathbb E\|\mathcal U_I J_i-J_i U_I\|_2^2\right)^{1/2},
   \qquad S=|I|,\qquad A_S=e S^{3/4},\quad X_S=\phi\sqrt S .
\]
The same notation will be used for the other side. We claim
\[
 D(S)\le 2^{110}
 \begin{cases}
        e\sqrt{S/\phi}, & X_S\le1,\\
        A_S X_S^{-1/6}, & X_S\ge1 .
 \end{cases}                                                     \tag{R15}
\]
The two expressions agree for \(X_S=1\).

**A window restriction.** If \(\mathcal F\) acts separately on the extended copies and has periodic entries in the common transverse momentum, then
\[
               \|\mathcal F J_i\|_2^2
                         \le\|\mathcal F\|_{2,\rm per}^2 .        \tag{R16}
\]
Indeed the zero-label column square on the left, integrated over the full \(p\)-space, is the sum over \(\alpha\) of the column squares on copy \(\alpha\) weighted by
\({\bf1}_{I_i}(p)\chi((p-c_\alpha)/h)^2\). Each weight is at most one and is supported inside the one period centered at \(c_\alpha\). This proves (R16) for any lattice. We will use it only in the second norm.

**The free integrals.** In the full transverse norm we have
\[
       \mathbb E\|\mathcal B_I J_i-J_i B_I^d\|_2^2
                   \le 2^{90}S/\phi,                            \tag{R17}
\]
where \(B_I^d\) is taken on \(I_i\). One can translate time to \([0,S]\) since the free groups intertwine across \(J_i\). For \(S\le1\) use the total mass and norm bound \(S\) on both free integrals. For \(|u|>h,\ S\ge1\), the first term alone costs at most \(2^{20}S/h\) in expected squared norm by (R16) and the slope proof of (R12), integrating directly over transfers in this set. For the second term use the real-variable bound from (S8), or slice along \(u\) using slope at least \(|u|\) and the actual frame norm at most one. This gives the same bound on the actual sector.

For \(|u|\le h\) take \(p\in I_i\). In every copy with a nonzero window at \(p\) or \(p'\), both points lie in the doubled support. Hence the phase factors and matrix amplitudes agree. If \(p'\in I_i\) the difference costs only the window difference, whose squared sum is bounded by \(2^8 |u|^2/h^2\) by the Lipschitz bound and at most eight nonzero windows. If \(p'\notin I_i\), use the crossing probability at most \(2^{16}|u|\) from §4.1. The unrestricted dispersion and frame do not depend on this random partition. Slice the free squared time integral along \(u\), obtaining at most \(2^6 S/|u|\) after the perpendicular integration for \(u\ne0\). The zero transverse transfer gives no difference. Sum with weights \(|V_q|^2\) and use \(h=2^{-24}\phi\) to conclude (R17).

**Products over the full interval.** Divide \(I\) into \(N\) equal subintervals. Let \(Z\) be the product of the \(N\) exponentials of the corresponding integrated free perturbations \(i\sigma e B_{I_k}^d\), later times on the left. Write \(\mathcal Z\) for the analogous product on the extended copies. The unitary product law and telescoping in the first norm give, by (R7) and (R14),
\[
  \mathbb E\|U_I-Z\|_1+
       \mathbb E\|\mathcal U_I-\mathcal Z\|_{1,\rm per}
                  \le 2^{167} e^2 S^{3/2}/\sqrt N .
\]
Both differences have operator norm at most two, so their squared second norms are bounded by twice the corresponding first norms. Apply (R16) to the **whole difference** \(\mathcal U_I-\mathcal Z\), which still acts separately and periodically. For the middle term \(\mathcal Z J_i-J_i Z\), telescope the \(N\) factors across \(J_i\) in the full second norm. The single-step estimate
\(\|\exp(iF)J_i-J_i\exp(iG')\|_2\le\|FJ_i-J_iG'\|_2\)
for bounded self-adjoint \(F,G'\) follows by differentiation and unitary invariance. Thus (R17) and the triangle inequality including expectation yield
\[
  D(S)\le 2^{86}e S^{3/4} N^{-1/4}
                        +2^{45}e\sqrt{N S/\phi}.                \tag{R18}
\]
Here \(J_i\) is isometric, and the first term bounds both product errors. No estimate of a full transverse trace norm by a trace norm per period is needed. Use \(N=1\) for \(X_S\le1\) and \(N=\lceil X_S^{2/3}\rceil\) for \(X_S\ge1\) to prove (R15).

## 7. Time integrals on the extensions

On the copies for a nonbottom band use the extended signal
\[
 \mathcal X_{\alpha\gamma,q}(p)=
  \chi((p'-c_\alpha)/h)\chi((p-c_\gamma)/h)\,
  \chi_\phi(p',p)\,M_\sigma(p')^* V_q M_\rho(p).                 \tag{R19}
\]
Only keep centers which could have windows meeting \(I_i\) or \(I_j\), respectively, for some \(\eta\) in the translation cube. This decision is made at fixed \(\theta\), before choosing \(\eta\). The signal contains no sharp sector indicators. The windows restrict all arguments to \(|p|<.79\) on the appropriate side. The matrix is bounded by Fourier inversion for the cutoff and boundedness of the window maps. In particular \(J_i^*\mathcal X J_j=X\).

Let \(\mathcal H_\sigma\) have the blocks \(H_\sigma^\alpha\). In this section use the transverse square sum with full momentum, summing all copies. We claim for \(0<S\le T\)
\[
  \mathcal Y(S)=\int_0^S \exp(is\mathcal H_\sigma)\mathcal X
                          \exp(-is\mathcal H_\rho)\,ds,\qquad
 \mathbb E\|\mathcal Y(S)\|_2^2\le 2^{120}
 \begin{cases}
      \phi^{n-2}\min(S,S^2\phi^2),&\sigma=-\rho,\\
      \min(S,S^2),&\sigma=\rho .
 \end{cases}                                                     \tag{R20}
\]
The direct \(S^2\) bounds follow by unitary invariance, the sum of squares of the windows, and in opposite signs the volume at most \(\pi\phi^n\) where \(|2p+u|\le 2\phi\). The calculation (P7) for each copy pair is valid with full transverse momentum. Indeed free conjugation acts by phases on the kernel space and bounded perturbations act by left and right multiplication, by the square-sum ideal property. The integral equation series then converges in square sum with the exponential-series bound, as in §2.

### 7.1. Averaging a translated pair

On a fixed possible copy pair \(\alpha,\gamma\), translate the momentum variable along with the common second translation \(\eta\). Thus the windows are fixed and both clipped momenta in (R9) change by \(\eta\) from their values at zero. In particular this holds on the *entire* kernel space for the two copies. Also the unbounded affine terms in \(d_\alpha,d_\gamma\) have fixed slopes. The derivative in \(\eta\) of \(d_\alpha(p'+\eta)\), with \(p'\) now the untranslated momentum, is just \(\nabla d\) at its clipped point, since the affine correction in (R9) is unchanged. The derivative for the second copy is analogous. More explicitly, if \(p_{\alpha,0}\) is the clipped point at translation zero, then
\[
   d_{\alpha,\eta}(p+\eta)=d(p_{\alpha,0}+\eta)
                          +\nabla d(\alpha)\cdot(p-p_{\alpha,0}).
\]
For the other endpoint apply this identity to \(p+u\). The unbounded diagonal part of the resulting detuning is independent of \(\eta\), even if the slopes of the two copies differ and \(u,v\) are unbounded. The slope variation under the *first* translation in §5 was only used for scalar free phases and is not used in this operator differentiation.

For a pair which can meet the band,
\[
        \phi/3\le|\alpha-\sigma\rho\gamma|\le3\phi .
\]
The velocity vector at the centers is \(\sigma\alpha/d(\alpha)-\rho\gamma/d(\gamma)\), of magnitude at least \(\phi/3\). Use the unit direction of this vector for one coordinate of \(\eta\), denoted by \(s'\), keeping the perpendicular coordinate, if present, in \([-h,h]\). For \(|s'|\le2h\), complex, both clipped points are within \(8h\) of their respective centers. Their fixed dependence on the untranslated momentum only enters as a real offset in this analytic continuation. By the complex derivative bounds in (S8), the change from the center in the derivative of the free kernel generator is at most \(32\cdot16h\). The extra derivative from the perturbation has norm at most \(2^{13}e\), using transpose in place of the real adjoint in continuing the frame. The operators for potential multiplication are bounded on the kernel space for complex parameters too, by the ideal inequality. Since \(\phi\ge r\), the real part of the derivative of the full kernel generator is at least \(\phi/8\). The unbounded diagonal part is fixed throughout.

For completeness, here is the averaging argument. Write \(z'\) for complex \(s'\) and \(\mathcal D(z')\) for the kernel generator after translation, with the potential retained, and suppress the other real parameters. The dependence is analytic with fixed domain and bounded analytic differences. Indeed the free detuning changes by a uniformly bounded analytic diagonal and the frame factors are uniformly analytic bounded multipliers. For real \(s'\) it is self-adjoint. By integrating the derivative up a vertical segment,
\[
 \operatorname{Im}\mathcal D(z')\ge (\phi/8)\operatorname{Im}z'
\]
in the upper half disk. It follows that
\[
 \|(\mathcal D(z')+i/S)^{-1}\|\le
           (1/S+(\phi/8)\operatorname{Im}z')^{-1}.
\]
In fact the same lower norm bound for the operator and its adjoint gives closed and dense range. Analyticity of the resolvent follows by the geometric series locally.

For any fixed kernel vector \(Z\), integrate its resolvent quadratic form (inner product linear in the second slot) with weight \(1-(z'/(2h))^2\) over the boundary of the upper half disk. The integral is zero. On the arc the weight has absolute value \(2\sin(\arg z')\), so the arc costs at most \(16\pi\|Z\|_2^2/\phi\). On the diameter the negative imaginary part before weighting is nonnegative, and the weight on \([-h,h]\) is at least \(3/4\). For real \(y\)
\[
 \left|\int_0^S\exp(iu'y)\,du'\right|^2
       \le \frac{8S^2}{1+S^2 y^2}
       =8S\big(-\operatorname{Im}(y+i/S)^{-1}\big).
\]
Consequently the integral over \([-h,h]\) of the squared time-integral norm with this fixed \(Z\) is at most \(2^{11} S\|Z\|_2^2/\phi\).

Let \(\mu_{\alpha\gamma}\) be the integral of \(\sum |V_q|^2\) over untranslated \(p,q\) with \(|p'-\alpha|_\infty,|p-\gamma|_\infty\le h\), with any additional fixed zero-one mask on these variables. In that case apply the same mask to the translated source in the untranslated variables, leaving the generator unchanged. For the translated source \(\mathcal X_{\alpha\gamma}(s')\) the norm and derivative bounds are \(2^5\sqrt{\mu_{\alpha\gamma}}\) and \(2^{12}\sqrt{\mu_{\alpha\gamma}}/\phi\) by (R19), the frame bounds and the derivative bound for \(\psi\). The windows in (R19) are fixed in this derivative. Express the moving source as its value at zero plus the integral of its derivative from zero to \(s'\). Apply the fixed-vector estimate to the value at zero and to each derivative vector, with Cauchy–Schwarz in the latter integral. This replaces \(\|Z\|_2^2\) by at most
\[
 2\|\mathcal X_{\alpha\gamma}(0)\|_2^2+
    2h\int_{-h}^h \|\mathcal X_{\alpha\gamma}'(v')\|_2^2\,dv'.
\]
Enlarge the translation cube to the corresponding coordinate rectangle, integrate over the perpendicular coordinate if present, and divide by \(h^n\). The result for the pair, conditional on the coarse partition and \(\theta\), is
\[
   \mathbb E_{\eta}\|\mathcal Y_{\alpha\gamma}(S)\|_2^2
        \le 2^{54}\frac S{h\phi}\,\mu_{\alpha\gamma}.              \tag{R21}
\]
In using the enclosing rectangle one may continue the single-pair formulas throughout it. The set of candidate pairs was fixed before \(\eta\). All translations are in the kernel \(L^2(dp)\) space with labels \(q\). They do not require any special lattice directions.

### 7.2. Summing the pair estimates

Each untranslated pair of momenta belongs to at most 16 window pairs outside null boundaries. For opposite signs their union for fixed \(q\) has \(|2p+u|\le4\phi\), of volume at most \(4\pi\phi^n\). Thus (R21) summed over the orthogonal matrix blocks proves (R20) for that case.

For equal signs keep only transfers in \([\phi/2,2\phi]\) in transverse length. A candidate pair for distinct sectors forces the untranslated input within \(4\phi\) of a coarse edge by the support conditions. Indeed the centers are within \(3h\) of their respective sectors and \(|p'-p|\le2\phi\). For each fixed \(p,q\) the probability is bounded by \(2^{18}\phi\) by §4.1. The unshifted \(\Delta_0=v-\sigma d(p')+\rho d(p)\) has slope of magnitude at least \(\phi/2\) along \(u\) on the windows, by §4.1. Slice on the entire disk of validity, using perpendicular length at most two. Including multiplicity 16 and summing with weights \(|V_q|^2\) gives
\[
 \mathbb E\sum\mu_{\alpha\gamma}\{|\Delta_0|\le b'\}\le 2^{28} b',
 \qquad
 \mathbb E\sum\int_{|\Delta_0|>b'} \sum_q |V_q|^2/\Delta_0^2\,dp
                         \le 2^{30}/b' .
\]
The inner condition and integration in the second expression are per transfer and restricted to the same window pairs. Here \(\Delta_0=v-\sigma d(p')+\rho d(p)\) on the untranslated windows. On those windows and on their translates the extended kinetics are exact. With \(b'=64\max(\phi^2,1/S)\), apply (R21) on the first mask if \(\phi^2\ge1/S\), and the direct \(S^2\) estimate otherwise. On the second mask the translated detuning \(\Delta\) satisfies \(|\Delta|\ge|\Delta_0|/2\), since the gradient under the common shift is at most \(32|u|\). Writing \(Z\) for the masked source divided by \(\Delta\), use \(\mathcal D_0 Z=\mathcal D Z-(\mathcal D-\mathcal D_0)Z\). The time integral of \(\mathcal D_0 Z\) under \(\exp(is\mathcal D)\) has norm at most \((2+2e S)\|Z\|_2\), by integrating the derivative of the group and bounding the perturbation by \(2e\). This costs at most \(2^{40} S\) in squared norm, by \(e^2 S\le e^2T\le\phi^2\) and \(1/b'\le S\). Combining the masks and using \(h=2^{-24}\phi\) proves (R20).

## 8. The comparison for a signal

For a nonbottom band put \(X_T=\phi\sqrt T,\ A_T=eT^{3/4}\), as in (R15). Now \(X_T\ge1\). Set \(Y_2=J_i^*\mathcal Y(T)J_j,\ Y_1=Y(T)-Y_2\). We claim
\[
 \begin{split}
  \mathbb E\|Y_2\|_2^2&\le 2^{120}T f_\phi^2,\\
  \mathbb E\|Y_1\|_1&\le 2^{200}\left[
        f_\phi\sqrt{T}\,A_T X_T^{-1/6}
     +{\bf1}_{\sigma=\rho}\frac{eT}{\sqrt\phi}
                         (1+\log_2^+(1/\phi))\right].
 \end{split}                                                     \tag{R22}
\]
Here \(\log_2^+(z)=\max(0,\log_2 z)\).

The first estimate follows from (R20). For the second, use the recursion (S14) with \(J_i,J_j\) inserted at the endpoints of the extended integral. The left half gives one child error. For the right half use the other child error with the actual unitaries on both sides. Then change the two endpoint factors \(J U\) to \(\mathcal U J\), one at a time with the extended middle integral. This costs at most the sum of the two errors of (R15), before averaging, times the second norm of the extended right integral. Its square bound is again (R20), since the free groups at the left endpoint intertwine and preserve the square sums. The norms for this product are the full transverse norms, with (R16) used only to estimate the squared endpoint errors. We have used the first-ideal product bound with two rectangular square-summable factors, proved in §2. More explicitly, with left and right subscripts understood, the right-half difference after removing the child error has first norm bounded by
\[
    \left(\|J_i U_{i,1}-\mathcal U_{i,1}J_i\|_2+
            \|J_j U_{j,1}-\mathcal U_{j,1}J_j\|_2\right)\|\mathcal Y_{2}\|_2,\tag{S15}
\]
where the last subscript denotes the right time half. On intervals tending to zero the direct error is bounded by \(2^{10}e S^2\) in first norm, by the integral equation and bounded mass of the actual sectors. Thus the sum at the leaves tends to zero.

At each level with half-length \(S\) there are at most \(T/S\) comparisons. For \(X_S\ge1\), by Cauchy–Schwarz in all random variables the total of that level costs at most
\[
       2^{171}(T/S)f_\phi\sqrt{S}\,A_S X_S^{-1/6}.
\]
After the factor \(T\), the power of \(S\) is \(1/4-1/12=1/6\). The dyadic sum is bounded by \(2^{176}f_\phi\sqrt{T}\,A_T X_T^{-1/6}\). For \(X_S<1\) in opposite signs use the \(S\phi f_\phi\) bound on the second norm of the signal in (R20), with its prefactor \(2^{60}\). The level costs at most \(2^{171} e T f_\phi\sqrt{S\phi}\). The sum is at most \(2^{174}e T f_\phi/\sqrt\phi\), covered by the first term of (R22) since \(X_T\ge1\). For equal signs use the minimum of \(\sqrt S,S\) with the same prefactor. The level costs at most \(2^{171} eT\min(1,\sqrt S)/\sqrt\phi\). For \(1\le S\le1/\phi^2\) there are at most \(1+2\log_2^+(1/\phi)\) levels, and below one use the geometric sum. This proves (R22).

## 9. Window and band summation

Apply (R4), (R8) and (R22), treating the bottom as \(x=1\). The expected squared cost of the second-norm term per band and pair of windows for \(n=2\) or equal signs is at most
\[
  2^{125} e^2/(\lambda_0 T)
   \le 2^{127}\left( \zeta m^{-1/2}x^{-1/12}+e^2\right).        \tag{R23}
\]
Here \(T=T_*\) on the bottom, and \(e^2 r^2/t\le e^{5/3}\le\zeta\). For opposite signs when \(n=1\), use instead
\[
    2^{125}e^2/(\lambda_0 T\phi)\le 2^{126} \zeta m^{-1/2}x^{-1},
\]
since \(T=1/(4\lambda_0),\ \phi=2x\sqrt{\lambda_0}\) and \(t\ge e^{4/3}\).

For the main first-norm term on nonbottom bands set \(y=Tr^2\le x^{1/12}m^{-1/2}\). Then
\[
 \begin{split}
  \frac e{\sqrt T} A_T X_T^{-1/6}
   &= e^{5/3} y^{1/6}
                                        (\phi/r)^{-1/6}\\
   &\le 2e^{5/3}m^{-1/12}x^{-1/8}.
 \end{split}
\]
In applying this display include also \(f_\phi\), for which \(e^{5/3} f_\phi\le\zeta\) since \(\phi\ge r\). The second line uses \(\phi/r\ge x\) and \(1/6-1/72\ge1/8\). The extra term in equal signs after multiplication by \(e/T\) is at most
\[
 \frac{e^2}{\sqrt\phi}(1+\log_2^+(1/\phi))
   \le 16e^2 x^{-1/2}T_*^{1/4}
   \le 16 e^{5/3}x^{-1/2}m^{-1/8},
\]
since \(\phi=xT_*^{-1/4}\), \(T_*\ge1\) and
\(1+\frac14\log_2 T_*\le16 T_*^{1/8}\) by differentiation. The bottom in (R8) costs at most \(2^{103}e^2 T_*^{1/4}\). Thus every first-norm term has expectation at most
\[
                         2^{210}\zeta m^{-1/12}x^{-1/8}.       \tag{R24}
\]

For \(m=2^i\) there are at most \(2i+1\) pairs, and \(x=2^j,\ j\ge0\). Sum (R24) directly and sum the square roots of (R23) by the triangle inequality including the random parameters. For exponents \(s\ge1/48\) the sums of \(2^{-sj}\), \((2i+1)2^{-si}\) are bounded by \(2^7,2^{15}\), respectively, by geometric series. The total number of terms is at most \((4\ell)^3\) and \((4\ell)^3 e^{1/6}\le1\) since \(\ell\ge601\). Thus the \(e^2\) term in (R23) and the shortest windows with \(T_*<1\) are also covered. The auxiliary shifts in each term may be chosen independently, with the coarse grid the same throughout. This proves (R2).

## 10. Changing charts at sector edges

We relate the cylindrical models to the physical sectors. In a given chart let \(J_i\) denote the physical sector in the annulus, expressed as a momentum subset with coordinates \((p,z)\). For Maxwell use the actual direction \(\omega=\xi/|\xi|\) and let \(R_{\rm act}=R_\sigma(\omega_{\rm trans})\), with \(\omega_{\rm trans}\) its transverse coordinates. For the scalar case put \(R_{\rm act}=1\). On the cylinder write
\[
 W_i={\bf1}_{J_i}(\sigma z+d)^{-1/2}R_{\rm act},\qquad
 Z_i x=(\sigma z+d)^{1/2}R_{\rm act}^* x\quad(x\text{ on sector }i),
 \qquad C_i^\sharp=A_i-eW_i^* V W_i .
\]
The factors with fractional powers are evaluated only on the sector. The map \(Z_i\) is onto the \(k\)-component functions supported in \(J_i\), with inverse \(W_i\) there. Both norms are at most two. We have
\[
 Z_i^* C_i^\sharp Z_i=C_i,\qquad C_i^\sharp Z_i=W_i^* C_i,\qquad
 C_{ij}=-e Z_i^* W_i^* V W_j Z_j\quad(i\ne j).                    \tag{S17}
\]
Indeed \(E=(\sigma z+d)(\sigma z-d)\) and \(W_iZ_i x=x\) on the physical transverse space. The operator \(C_i^\sharp\) is free off \(J_i\).

For any \(i,j\) in their common chart, including \(i=j\), we need
\[
 eD_i^{-1/2}(W_i^* V W_j-M_i^* V M_j)D_j^{-1/2}
       =N_\infty+N_2+N_{\rm rank},                              \tag{S18}
\]
where
\[
 \|N_\infty\|\le 2^{24}e/\sqrt t,\qquad
 \|N_2\|_{\mathcal T,2}^2+\mathcal T(\operatorname{rank}N_{\rm rank})
         \le2^{100}\ell^{10}e^2 .
\]
Here \(\mathcal T(\operatorname{rank}X)\) is short for the integral of fibre ranks, i.e. the trace of the range projection. These bounds are deterministic.

**Matching and mismatching momenta.** Put \(F_i=W_i-M_i\). Split it as a smooth-factor error plus edge terms. On the set where both indicators agree we have the bound \(2^{12}\min(1,|A_i|)\) in norm, by the frame derivative and
\[
 |\omega-\omega_\sigma(p)|\le2|\xi-\omega_\sigma(p)|=2|A_i|.
\]
Use this same bound everywhere \(|A_i|\ge2^{-11}\), taking these points also into the first term. Indeed \(\|M_i\|\le1\) and \(\|W_i\|\le1\) since on the physical sector \(\sigma z\ge .66\sqrt{1-2^{-8}}\) and \(d\ge .6\). Thus \(\|F_i\|\le2\), which is at most \(2^{12}\cdot 2^{-11}\). This is a pointwise bound and no differentiability of the indicators is used. On the remaining points the axial sign is correct, and \(|E|\le 3\cdot 2^{-11}<2^{-8}\). Thus a mismatch requires the graph direction to lie within a coordinate width \(2|A_i|\) of one of the six angular cube faces, or to lie within a chord distance \(2|A_i|\) of an arc endpoint in two dimensions. Group these errors as \(F_{i,m'}\) on dyadic widths \(m'\) for \(|A_i|\), with first group \(|A_i|<t,\ m'=t\), and later groups \(m'/2\le|A_i|<m'\). Each is supported in a transverse set \(S_{i,m'}\) of measure at most \(2^{14}m'\) by §1. The definition may include only part of the last group.

For the first term \(F_{i,\rm sm}\) one has \(\|F_{i,\rm sm} D_i^{-1/2}\|\le 2^{19}\). Indeed, on a window of \(|L_i|\) of width \(a\) as in §3, \(\|A_i E_a\|\le a+e\), where \(E_a\) is its projection. Sum the bounds \(2^{12}\sqrt{2/a}(a+e)\) by two geometric series for \(t\le a<2\), using \(e/\sqrt t\le1\), and add the bounded high tail. Thus every term with such a smooth-factor error is acceptable in \(N_\infty\), using norm at most three for the other unweighted factor. For instance split \(W_i\) first as the smooth error plus the rest, then \(W_j\) in the term involving that rest. This uses two such estimates and the rest has pointwise norm at most one (it equals either \(M_i\) or \(W_i\)). Terms with either \(|L_i|\) or \(|L_j|\) in the high tail are acceptable there as well, by the same high projection argument as in §3.

For the edge terms use
\[
 X_{i,m',a}=\sqrt{m'} F_{i,m'} D_i^{-1/2} E_a .
\]
We give two estimates
\[
 \|X_{i,m',a}\|_{\mathcal T,2}^2\le 2^{22}(m')^2,\qquad
 X_{i,m',a}=X_{\rm good}+X_{\rm bad},\quad
 \|X_{\rm good}\|\le 32,\quad
 \mathcal T(\operatorname{rank}X_{\rm bad})\le 2^{30}e^2 .          \tag{S19}
\]
For the first estimate, drop the axial restriction and use that the transverse projection \(S=S_{i,m'}\) has \(\|S E_a\|_{\mathcal T,2}^2\le 2a k |S|\) by (P5). The same bound holds for \(S B_i E_a\) with \(B_i=M_i^* V M_i\), by (P5), cyclicity of the transverse trace and \(\|B_i\|\le1\). For the second estimate, \(m'\le a\) is immediate. For \(m'>a\) use the lower cutoff \(m'/2\) on \(|A_i|\), and \(\|A_i E_a\|\le a+e\). If \(a\ge e\) this gives norm at most \(12\sqrt{2a/m'}\). If \(a<e\), use the integrated bound
\[
 \|S A_i E_a\|_{\mathcal T,2}
 \le a\|S E_a\|_{\mathcal T,2}
       +e\|S B_i E_a\|_{\mathcal T,2}
 \le 2e\sqrt{2ak|S|}.
\]
After the lower cutoff this gives \(\|X_{i,m',a}\|_{\mathcal T,2}^2\le 2^{30}e^2\), so these terms can be split at singular value 32. Always use singular truncation, so the first estimate holds also for the good term and the left support remains in \(S\).

In (S18), expand with \(W=M+F\). Discard terms using a bad factor from (S19), at the indicated rank cost. With one edge and one model factor use, by (P5) and the transverse trace on the common axis,
\[
 \|(m')^{-1/2} S V M_j D_j^{-1/2} E_b\|_{\mathcal T,2}^2
 \le 2^{20}.
\]
Indeed the squared norm is at most \(4\,\tau(S)/(m')\), using \(E_b\) for the spectral projection in the other sector and \(\|V M_j\|\le1\). For \(S\) on the three-component output \(\tau(S)\le3|S|\). One can evaluate this trace by restricting the output to \(S\). With two edge factors of widths \(m',n'\), bound the one of smaller width in the first norm of (S19) and the other by 32. After division by \(\sqrt{m'n'}\) the squared cost is at most \(2^{32}\min(m',n')/\max(m',n')\). Include the factor \(e\). There are at most \(3(2\ell)^4\) block terms, so even squaring their total number for the squared-norm bound gives (S18). These estimates account for the discrepancy between fixed transverse strips and angular sectors on the actual annulus.

## 11. Physical counts and conclusion

Put
\[
             \eta_1=2^{-20}\ell^{-1},\qquad \eta_2=2^{-55}.
\]
For the diagonal error \(D_i^{-1/2}(C_i^\sharp-L_i)D_i^{-1/2}\) the singular count above \(\eta_1\) has integrated size at most
\[
                  2^{150}\zeta/\ell.                             \tag{R25}
\]
Indeed truncate (S18) at \(\eta_1/2\) after removing the rank part, using \(2^{24}e/\sqrt t\le\eta_1/2\). The rank cost is at most \(2^{143}\ell^{12} e^2\), covered by (R25). For \(i\ne j\), the cross operator \(e D_i^{-1/2}W_i^* V W_j D_j^{-1/2}\) is a sum of norm at most \(\eta_2\) and expected integrated rank at most
\[
                                2^{338}\zeta .                   \tag{R26}
\]
Use (R2) and (S18). The two small operator norms total less than \(\eta_2/2\). Truncate each of the two squared-norm terms and the first-norm term at \(\eta_2/8\), with multipliers \(64\eta_2^{-2},8\eta_2^{-1}\) on the respective costs. The remaining rank term in (S18) is included in (R26).

**Counting within one sector.** Use a chart for \(i\) alone. Apply the argument of (P17) to \(C_i^\sharp\) relative to \(L_i\) with the exceptional subspace in (R25). Take only trial vectors from the \(L_i\) window \((-t,t)\) supported on \(I_i\). In the \((-4t,4t)\) window for \(C_i^\sharp\), the vectors on the free complement of \(J_i\) supported outside \(I_i\) are automatically orthogonal to those trial vectors. The other free vectors to be avoided have \(p\in I_i,\ \xi\notin J_i,\ |A_i|<4t\). Their integrated dimension is at most \(2^{22}t^2\), by the mismatch bound of §10 and axial length \(8t\). The physical part of the \(C_i^\sharp\) window has dimension no greater than the count of \(C_i\) in \((-16t,16t)\). Indeed \(Z_i^{-1}\) maps this part to a subspace on which \(\|C_i x\|<16t\|x\|\) for nonzero \(x\), by (S17) and \(\|Z_i\|\le2\). This forces the count by intersection with the orthogonal complement of the window.

The integrated number in the trial space is \(2tk |I_i|\) by (P5). Summing over \(i\) uses \(\sum_i |I_i|\ge .66\cdot|\mathbb S^{n}|\), where \(|\mathbb S^n|\ge 2\pi\) is the sphere measure. Indeed projecting the graph to the transverse space multiplies surface measure by \(|\omega_z|\ge.66\). In particular, for \(C_{\rm diag}=\bigoplus_i C_i\), taking the expectation,
\[
 \mathbb E\,\mathcal T\big({\bf1}_{(-16t,16t)}(C_{\rm diag})\big)
 \ge 2tk\cdot .66\cdot|\mathbb S^{n}|
       -2^{27}\big(2^{22}t^2+2^{150}\zeta/\ell\big)
 \ge 2t.                                                        \tag{S21}
\]

Here \(2^{27}(2^{22}t^2+2^{150}\zeta/\ell)\le t\).

**Changing the spectral weights on a pair.** In a pair chart let \(D_i^p=|C_i|+t\),
\[
                     T_i=D_i^{1/2}Z_i(D_i^p)^{-1/2}.
\]
These maps are well defined since the momenta in the physical sector are bounded. On each dyadic spectral window of \(C_i\) of width \(a\) require that
\[
                D_i^{1/2} Z_i v,\qquad v=(D_i^p)^{-1/2}x
\]
avoid the large right singular space in (R25), meaning that the vector is orthogonal to it. This costs at most the exceptional dimension per window. On this subspace,
\[
 \begin{split}
  \|D_i^{-1/2}(L_i-C_i^\sharp)Z_i v\|&\le\eta_1\|T_i x\|,\\
  \|D_i(a)^{1/2}Z_i v\|
       &\le\|D_i(a)^{-1/2}L_i Z_i v\|+\sqrt a\|Z_i v\|\\
       &\le4\sqrt a\|v\|+\eta_1\|T_i x\|,
 \end{split}
\]
using (S17), \(C_i^\sharp Z_i=W_i^* C_i\) and \(D_i(a)^{-1/2}D_i^{1/2}\) a contraction. Since \(\|T_i x\|\le\|D_i(a)^{1/2}Z_i v\|\), this gives at most \(6\sqrt a\|v\|\) for the latter and \(\|T_i x\|\le9\|x\|\) on the individual window.

On the target of \(T_i\), split into the absolute spectral windows \(b\) of \(L_i\) through the first \(b\ge1\), writing \(E_b\) for the projection. Include all higher values in this last window, whose lower edge is \(b/2\). On the physical side \(\|C_i\|<1\) already. For \(b<a\) we have directly \(\|E_b T_i x\|\le4\sqrt{b/a}\|x\|\), using \(\|Z_i\|\le2\). For \(b\ge a\) use
\[
 L_i Z_i v=W_i^* C_i v+(L_i-C_i^\sharp)Z_i v .
\]
On the window \(b\), \(D_i^{1/2} L_i^{-1}\) has norm at most \(\sqrt{6/b}\) and \(D_i L_i^{-1}\) has norm at most three, provided \(b>t\). Therefore
\[
       \|E_b T_i x\|\le32(\sqrt{a/b}+\eta_1)\|x\|.
\]
For \(b=a=t\) use the individual-window bound. The same estimate is valid on the unbounded last window by its lower cutoff. Combining both cases gives a matrix majorant \(32(\sqrt{\min(a,b)/\max(a,b)}+\eta_1)\), with row and column sums at most \(2^{10}\). Cauchy–Schwarz with these nonnegative weights gives norm at most \(2^{10}\) on the direct sum of the good physical subspaces. The codimension removed is at most the sum of (R25) over the \(2\ell\) input windows, with integrated cost at most \(2^{151}\zeta\). Equivalently one may take the singular truncation of \(T_i\) at \(2^{10}\), whose rank cost is no larger by dimension comparison.

By (S17), the physical weighted cross interaction \((D_i^p)^{-1/2} C_{ij}(D_j^p)^{-1/2}\) is the negative of the cylindrical one in (R26) sandwiched by \(T_i^*,T_j\). Replace each factor by its norm part, one at a time. Each replacement costs at most the rank of the discarded part. The remaining operator on this pair has norm at most \(2^{20}\eta_2\). All such operators now act on the original physical sectors. The matrix of these norms has each row and column sum at most \(2^{27}2^{20}\eta_2=2^{-8}\), so the operator norm of the block matrix is at most \(2^{-8}\) by Cauchy–Schwarz. Over at most \(2^{54}\) ordered pairs the expected integrated rank cost is at most \(2^{54}(2^{338}+2^{152})\zeta\le t/8\). The same bounds hold with \(t\) increased to \(16t\) in the weight alone, by multiplying by contractions.

By (P17) with parameter \(16t\), (S21) leaves positive integrated count for the annular operator \(C\) in \((-64t,64t)\). Its count is independent of the auxiliary parameters. A nonzero vector in the full annular space satisfying \(\|Cx\|\le64t\|x\|\) results by applying the fibre projections to the countable coordinate columns. Now (S3) gives \(g\le64t+512e^2\le 2^8t\). Equation (1) gives \(w\le2^{10}t\), proving (R1) since \(e\le\delta\).

## 12. Checks and limitations

**Numerical.** The main checks are in check_unified.py, check_charts.py, check_evolution.py, check_pairs.py, check_extensions.py, check_windows.py, check_scales.py, check_cells.py and check_assembly.py with corresponding output files. They include off-axis finite Fourier models, axial integration, sorting of signed spectral intervals, complex velocity estimates, the two translations in (R9), the restriction and telescoping inequalities in (R16)–(R18), the two-variable Fourier expansions, the time recursions, dyadic sums and the change of graph weights. The scripts include tests made for preliminary forms of the estimates. The earlier check_loss.py tests the geometry and some less efficient constant and power choices. In particular check_unified.py uses the two common bottom scales and the constants in the present proof.

The additional check_contour.py puts (R19)–(R21) together on a single finite matrix model. It takes both signs in each position, one and two transverse variables, and scalar and two-polarization frames. Some momenta are far outside the clipping window. It uses the coordinate \(z'/h\), a kernel generator divided by \(h\phi\), and times in units of \(1/(h\phi)\). It checks the frozen affine part, the imaginary part and resolvent, the cancellation of the diameter and arc integrals by quadrature, and the fixed and moving input bounds. The interaction in this small model is made large enough to see its effects. The output ratios for equalities compare the errors with tolerances.

**Heuristic / failed routes.** Using only a squared-norm estimate for the error of changing the evolutions loses the power needed here. Using a single maximum averaging time on all angular bands in three dimensions leaves a logarithmic loss in the summation of (R23). Estimating the two full product errors before window restriction gives the factor \(X_S^{-1/6}\) in (R15), which pays for the longer times in (R3). At angular scale \(r=e^{2/3}\) and time \(r^{-2}\) this factor need not be small. The [packet example](obstruction.md) explains a limitation of the weighted singular count itself. Neither that example nor the upper bound decides whether a 3D square law holds.

**Sources.** The operator prerequisites and seed influences are given in NOTES.md §6. The weighted counting approach was suggested by the discussion of singular counts in the supplied material. The proof uses no seed assertion or external periodic spectral or dispersive estimate.
