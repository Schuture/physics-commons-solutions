# The scalar strip count

**Proved.** This appendix proves Lemma U of [NOTES.md](NOTES.md). It reconstructs the one-strip argument of the supplied seed2/wg2-upper, in particular planar_sharp.md and parts of planar.md. The count uses the exact dynamics for each axial sign. We first reduce to an estimate on a time integral. For a band of pairs of transverse momenta we compare to affine dispersions with periodic corrections, retaining the entire potential on each extension with constant amplitude. A commutator estimate compares these evolutions to the original ones. A different, positive commutator controls the time integral on the extensions. The status label applies to all the mathematical claims through §7.

## 1. Two traces

Keep the notation of §§2,4 of NOTES.md, including the scalar strip \(D=[-b,b]\) in the transverse variable \(p\), the axial variable \(z\), and the unnormalized integrated trace \(\mathcal T\). All sums of fiber spaces use reciprocal labels \(q=(u,v)\in\Gamma\). On the two copies set
\[
 \begin{split}
  H_\sigma^0&= z-\sigma d(p),\qquad H_\sigma=H_\sigma^0-\sigma\epsilon B,
       \qquad L_\sigma=\sigma H_\sigma,\qquad L=L_+\oplus L_-,\\
  W&=\begin{pmatrix}0&B\\B&0\end{pmatrix},\qquad
          \widetilde L=L-\epsilon W,\qquad B=PGVGP .
 \end{split}
\]
Here \(H_\sigma\) is auxiliary, distinct from the physical \(H\). All potentials on the strip have bounded operator norm, with \(\|B\|\le1\) and \(\|W\|\le1\). The real diagonal operators use their maximal domains and bounded self-adjoint perturbations preserve self-adjointness there. Each bounded spectral interval of \(H_\sigma,L,\widetilde L\) has finite rank on each fiber. In its range a unit vector has bounded norm after multiplication by \(z\), so projection to a sufficiently large bounded axial interval is injective there. The remaining set of frequency labels is finite by discreteness of \(\Gamma\).

Families used below are measurable, including in the auxiliary shifts and strip width. For instance extend restricted operators by a decoupled zero block, then compress the desired functions back. A diagonal resolvent is measurable. For a bounded perturbation expand the perturbed resolvent in norm for large imaginary part, then continue by convergent resolvent series locally in each half-plane. Integrating \(\pi^{-1}\operatorname{Im}(H-x-i\eta)^{-1}\) over an interval and sending \(\eta\downarrow0\) gives the spectral projection with half weights at the endpoints by the scalar integral in the spectral representation. Exhaust the open interval from within to remove the half weights. This yields measurable projections and then measurable bounded functions of the operators by limits. The same reasoning, or the integral expansions below, applies to the extended evolutions.

A covariant matrix independent of the common \(z\) has entries specified by \(X_q(p)\), from momentum \((p,z)\) to \((p+u,z+v)\). Thus the matrix from label \(r\) to \(r+q\) at base \((p,z)\) uses \(X_q(p+r_1)\). Extend such entries by zero when either label is outside the respective space. Use the transverse trace and norms
\[
  \tau(X)=\int X_0(p)\,dp,\qquad
  \|X\|_2^2=\tau(X^*X)=\int\sum_q |X_q(p)|^2\,dp,\qquad
  \|X\|_1=\tau(|X|),
\]
with sums over copy labels also, using diagonal entries for a trace. These are different from the full norms \(\|X\|_{\mathcal T,j}\) associated with \(\mathcal T\). We use the transverse trace on the strip, on the line, and for rectangular operators between such spaces. For periodic matrices on the line we will also use it over one period, only for operations preserving this periodicity.

Here are elementary facts about these traces. Changing \(p\) to \(p+u\) in the nonnegative sum gives \(\tau(X^*X)=\tau(XX^*)\) including the period version by translation of a period. This is valid without any discreteness of the transverse projection of \(\Gamma\). Polarization gives cyclicity for products of two factors of finite square sum. For bounded operators, functional calculus and polar factors preserve the relevant covariance and periodicity. For example the polar factor \(U\) of \(X\) is the strong limit of \(X(|X|+1/n)^{-1}\), a contraction. We use
\[
 \|XY\|_1\le\|X\|_2\|Y\|_2,\quad
 \|X\|_2^2\le\|X\|\,\|X\|_1,\quad
 \|C X D'\|_j\le\|C\|\|D'\|\,\|X\|_j\quad(j=1,2).
                                                                    \tag{U1}
\]
The ideal bound for the square norm follows from the column sum and the adjoint equality. To bound \(\tau(|XY|)\), insert the adjoint of the polar factor on the left of \(XY\) and use entrywise Cauchy–Schwarz on the two factors, justified also on the line by absolute summability. Splitting \(|X|\) into two square roots gives the ideal bound for the trace norm. The trace norm equals the supremum of the absolute trace after multiplying by a contraction, by this same splitting and the polar factor. This proves the triangle inequality. The middle inequality in (U1) follows by order. These arguments work as well for direct sums, averages, and the integrated ordinary fiber traces. We use strong time integrals of bounded, strongly continuous families on each fiber. Square-norm estimates on them follow by the entry formula and the integral triangle inequality. In finite transverse trace, bounded strong continuity gives continuity also in both norms by dominated convergence and (U1).

When using \(e^{isH_\sigma}\) as a transverse unitary we remove its factor \(e^{isz}\) for the base axial coordinate. The remaining matrix is independent of the base \(z\) and acquires reciprocal scalar phases under relabeling. Products below cancel these phases. Equivalently all square-norm and ideal assertions for these unitaries follow directly from the column sum with the zero base axial coordinate, and the adjoint formula, which only uses absolute squares. For a product with noncanceling scalar phase and a trace-norm estimate, the same polar-factor argument works since taking the modulus removes the phase. More explicitly, a matrix acquiring \(e^{isv}\) or \(e^{-isv}\) under a common shift by \((u,v)\) can be multiplied by the inverse axial diagonal phase to give a covariant one, preserving its singular-value norms. In particular conjugation between evolutions of the same duration on two spaces preserves the square norm.

Write \(P^\sigma_a={\bf1}_{[-a,a]}(H_\sigma)\). For a bounded \(X\) independent of the common \(z\) as above,
\[
 \begin{split}
 \mathcal T({\bf1}_{(-t,t)}(L))&=4t|D|,\\
 \|P^\sigma_a X P^\rho_c\|_{\mathcal T,2}^2
    &\le 2\min(a,c)\|X\|_2^2,\qquad
 \|P^\sigma_a X P^\rho_c\|_{\mathcal T,1}
    \le 2\sqrt{ac}\,\|X\|_1 .                                     \tag{U2}
 \end{split}
\]
In fact \(\|P^\sigma_a X\|_{\mathcal T,2}^2=2a\|X\|_2^2\). Unfold the full trace of \(X^*P^\sigma_a X\) and hold \(p\) fixed. On the same allowed labels \(H_\sigma(p,z)=H_\sigma(p,0)+zI\), so integration in \(z\) against the spectral measure of the column \(X\mathbf e_0\) just gives the window length times its squared norm. This works with any interval, giving the first two statements, the second by dropping either projection. For the last one split \(X=U|X|^{1/2}|X|^{1/2}\) and use the one-sided equalities on both factors. All upper bounds hold for smaller spectral projections.

## 2. From time integrals to spectral mass

We will prove the following statement in §§3–7. For each \(T>0\) there is a splitting into bounded covariant matrices independent of the common \(z\),
\[
 \begin{split}
  Y(T)&=\int_0^T e^{isH_+} B e^{-isH_-}\,ds=Y_2+Y_1,\\
  \mathbb E\|Y_2\|_2^2&\le 2^{80}T^{3/2},\qquad
  \mathbb E\|Y_1\|_1\le 2^{90}\epsilon T^{3/2}.                    \tag{U3}
 \end{split}
\]
The expectation is over \(b\) and auxiliary random shifts. The reverse sign order uses adjoints.

We first give the deduction of (8) of NOTES.md. Let \(D_t=|L|+t\) and \(K=-\epsilon D_t^{-1/2} W D_t^{-1/2}\). We claim
\[
         \mathbb E_b\mathcal T({\bf1}_{(1/8,\infty)}(|K|))
               \le 2^{120}\epsilon^2/\sqrt t \le t/32 .            \tag{U4}
\]
In each sign take windows \(|L_\sigma|<t\) (assigned width \(a=t\)), then \(a/2\le|L_\sigma|<a\) at \(a=2^j t,\ j\ge1\) up to and including the first \(a\ge1\). Terms in \(K\) beyond the list on either side have combined norm at most \(2\epsilon/\sqrt t\le1/32\), by first taking the high projection on the left and then the remaining terms with it on the right.

Consider an opposite-sign block with widths \(a,c\) and projections \(E_a,E_c\). Take \(M=\max(a,c)\), \(T=1/(4M)\). For the indicated sign order, on rectangular matrices between these subspaces the average map
\[
       X\longmapsto T^{-1}\int_0^T e^{isH_+} X e^{-isH_-}\,ds
\]
differs from the identity by at most \((a+c)T/2\le1/2\) in either full ideal norm as an operator on that ideal. Indeed \(\|(e^{isH_+}-1)E_a\|\le sa\) and likewise on the right. The geometric series gives an inverse of norm at most two in both ideals, also fiberwise on these finite-dimensional blocks. The average of \(E_a B E_c\) equals \(E_a Y(T) E_c/T\). Apply this inverse separately to the two parts from (U3), then insert the weights and \(-\epsilon\) at combined cost at most \(2\epsilon/\sqrt{ac}\). By (U2), in expectation the squared full 2-norm of the first resulting block and the full 1-norm of the second are bounded respectively by
\[
 \begin{split}
  &\frac{4\epsilon^2}{ac}\cdot4\cdot2\min(a,c)
                   \cdot 2^{80}T^{-1/2}\le 2^{90}\epsilon^2/\sqrt M,\\
  &\frac{2\epsilon}{\sqrt{ac}}\cdot2\cdot2\sqrt{ac}
                    \cdot2^{90}\epsilon T^{1/2}\le 2^{96}\epsilon^2/\sqrt M.
 \end{split}
\]
The auxiliary shifts may be sampled separately for the finitely many blocks.

Write these pieces summed over the list as \(K_2,K_1\). The squared norms add over orthogonal blocks for \(K_2\), and for \(K_1\) use the triangle inequality. Summing \(1/\sqrt M\) over both sign orders costs less than \(64/\sqrt t\), by \(\sum_{j\ge0}(2j+1)2^{-j/2}<32\). On each fiber discard the right singular subspaces of \(K_2,K_1\) above \(1/32\). On the common complement \(K\) has norm at most \(3/32\). Thus its singular count above \(1/8\) is bounded by the discarded dimensions. In expectation after integration this costs at most \(32^2\mathbb E\|K_2\|_{\mathcal T,2}^2+32\mathbb E\|K_1\|_{\mathcal T,1}\). This proves (U4) using \(t^{3/2}=2^{240}\epsilon^2\).

For the possibly indefinite unbounded \(L\) we have the fiberwise inequality
\[
  \operatorname{rank}\mathcal P
   \ \ge\ \operatorname{rank}{\bf1}_{(-t,t)}(L)
       -\operatorname{rank}{\bf1}_{(1/8,\infty)}(|K|).             \tag{U5}
\]
Otherwise there is a unit \(x\) in the small \(L\) window orthogonal to the range of \(\mathcal P\) such that \(D_t^{1/2} y\) avoids the indicated right singular subspace of \(K\), where \(y\) is obtained by inverting \(\widetilde L\) on the complement of \(\mathcal P\) on \(x\). Indeed these impose at most the two stated codimensions in linear constraints. Here \(y\in D(L)\) and \(\|y\|\le1/(4t)\). Since \(\widetilde L y=x\),
\[
 \|D_t^{1/2} y\|\le \|D_t^{-1/2}L y\|+t\|D_t^{-1/2}y\|
           \le 5/(4\sqrt t)+\tfrac18\|D_t^{1/2} y\|.
\]
Thus \(\|D_t^{1/2} y\|\le2/\sqrt t\). But then
\[
  1=|\langle x,\widetilde L y\rangle|
     \le\|Lx\|\|y\|+\tfrac18\|D_t^{1/2}x\|\|D_t^{1/2}y\|
     \le1/4+\sqrt2/4<1 .
\]
This proves (U5). Integration using (U2), (U4) and \(|D|\ge1/2\) gives (8). It remains to prove (U3).


## 3. Splitting by angle and extending the dispersions

For \(0<T\le1\) take \(Y_2=Y(T)\), using \(\|B\|_2^2\le|D|\le1\) and \(T^2\le T^{3/2}\). Fix \(T>1\). With input \(p\), output \(p'=p+u\), decompose the entries of \(B\) using a cutoff \(\psi(s)\) on the nonnegative line equal to 1 on \([0,1]\), zero from 2 onwards, nonincreasing with \(|\psi'|\le4\). One can use a linear transition. Take the first piece \(\psi(|p+p'|\sqrt T)\) and the differences
\[
 m_\phi(p',p)=\psi(|p+p'|/\phi)-\psi(2|p+p'|/\phi),
   \qquad \phi=2^j/\sqrt T,\quad j=1,2,\ldots,
\]
ending at the first \(\phi\ge1\). They sum to 1 on the strip pairs. These entry multiplications preserve boundedness. For example extend the cutoff of \(p+p'\) from a fixed compact interval containing all the relevant sums to a Lipschitz periodic function, interpolating outside. Its Fourier series is absolutely summable by Parseval applied also to its derivative and Cauchy–Schwarz with weights \(1+n^2\). Each mode just gives left and right multiplication by diagonal phases. For the first piece the input support for each transfer has length at most \(2/\sqrt T\), so its whole time integral has squared 2-norm at most \(2T^{3/2}\), by (U1) and \(\sum_q|V_q|^2\le1\).

Fix one of the remaining bands, so \(0<\phi\le2\) and \(\phi/2\le|p+p'|\le2\phi\) on the support. Put
\[
         h=2^{-24}\phi,\qquad \alpha=jh+\theta,\qquad
         |\alpha|\le.4,\quad j\in\mathbb Z,
\]
with \(\theta\) uniform in \([0,h]\), independent of \(b\). For this finite set of centers define
\[
   \chi_\alpha(p)={\bf1}_{|p-\alpha|\le h}\cos(\pi(p-\alpha)/(2h)),
              \qquad J y=(\chi_\alpha P y)_\alpha .
\]
Here \(J\) is local notation for an isometry from a strip to a direct sum of copies of the line. At most two windows are nonzero at any point, their squares sum to 1 on \(D\) and at most 1 everywhere, and their Lipschitz constants are at most \(2/h\).

We extend the free dispersion and use a constant amplitude separately at each center. On \([-4,4]\) put
\[
 k_\alpha(w)=\beta(w)
     \frac{d(\alpha+hw)-d(\alpha)-hw d'(\alpha)}{h^2}
\]
and extend with period 8. The even cutoff \(\beta\) is 1 for \(|w|\le2\), zero for \(|w|\ge3\), and \(1-10x^3+15x^4-6x^5\) with \(x=|w|-2\) in between. Define on the full transverse line
\[
 \begin{split}
 d_\alpha(p)&=d(\alpha)+d'(\alpha)(p-\alpha)
                              +h^2k_\alpha((p-\alpha)/h),\\
 H^0_{\sigma,\alpha}&=z-\sigma d_\alpha(p),\qquad
 H_{\sigma,\alpha}=H^0_{\sigma,\alpha}-\sigma\epsilon G(\alpha)^2 V .
 \end{split}                                                       \tag{U6}
\]
Use \(\mathcal H^0_\sigma,\mathcal H_\sigma\) for the direct sums. The free groups intertwine exactly with \(J\) since \(d_\alpha=d\) within \(2h\) of the center. For later use,
\[
 \|k'_\alpha\|_\infty\le32,\quad \|k''_\alpha\|_\infty\le128,\quad
 \|\partial_\alpha k'_\alpha\|_\infty\le128,\quad
 \sum_n n^2|\widehat k_\alpha(n)|\le 2^{14}.                        \tag{U7}
\]
Indeed on \([-.42,.42]\) one has \(|d''|\le2,\ |d'''|\le4\). For \(|w|\le3\) the normalized Taylor remainder before cutoff has size at most 9, first two derivative bounds 6 and 2, and after \(\partial_\alpha\) its size and first derivative are bounded by 18 and 12. The first three derivatives of the cutoff are bounded by \(2,6,60\) almost everywhere, with continuous second derivative. The product rule gives the asserted supremum bounds and third weak derivative of norm at most 2048 in normalized \(L^2\). Thus the last bound follows by Parseval with frequencies \(2\pi n/8\) and Cauchy–Schwarz using \(\sum_{n\ne0} n^{-2}\le4\).

The free conjugates of \(G(\alpha)^2 V\) on an extension are periodic in \(p\) with period \(8h\), because a common shift by this amount changes the free generator by a scalar. This applies also to the evolution after removal of the free group. For block diagonal operators of this type, use the sum of the per-period transverse traces, averaged in \(\theta\), denoted by \(\tau_{\rm per}\). Its mass is at most 8, since
\[
 \mathbb E_\theta\sum_\alpha\int_{\alpha-4h}^{\alpha+4h} f(\alpha,p)\,dp
          =\int_{-.4}^{.4}\int_{-4}^4 f(\alpha,\alpha+hw)\,dw\,d\alpha.       \tag{U8}
\]
This follows by integrating the translated grid. In contrast, estimates on rectangular operators and on pairs of different copies will use full transverse integration on the line.

## 4. Commutators of the free time integrals

Fix a sign. Write \(B_I\) for the integral over a time interval \(I\) of \(e^{isH_\sigma^0} B e^{-isH_\sigma^0}\), or for the analogous integral on the extensions with potential \(G(\alpha)^2 V\). In this section use the transverse trace averaged over \(b\) for the strip and \(\tau_{\rm per}\) for the extensions, with the expectation included in \(\|\cdot\|_j\). We claim
\[
               \|[B_I,B_K]\|_1\le 2^{44} S^{3/2}                  \tag{U9}
\]
if \(I,K\) lie in any common interval of length \(S\ge1\). A common time shift acts by unitary conjugation, so suppose the interval is \([0,S]\). We may first take \(V\) a trigonometric polynomial. The bounded approximations of NOTES.md §2 converge in square sum in these integrals, since each entry difference is bounded by \(S\) times the Fourier coefficient difference in modulus on a space of trace mass at most 8. Thus (U1) passes the commutator bound to all \(V\).

To handle the strip without differentiating a sharp cutoff, use an auxiliary full-line integral with amplitudes
\[
           g_*(p)=(3-6|p|)_{[0,1]}G(p)
\]
where the subscript truncates the value to \([0,1]\), and \(g_*\) is zero for \(|p|\ge1/2\). This is Lipschitz with bound 8 and equals \(G\) on \(D\). Continue \(d\) outside \([-1/2,1/2]\) by its tangent line at the nearer endpoint. All detuning estimates for this auxiliary integral need only hold on the common support of the two amplitude factors. Compression by \(P\) recovers the actual strip integral. We first work with this auxiliary integral using full transverse integration, or with the extension integral using \(\tau_{\rm per}\). Denote their entries by
\[
 a_q(p)=V_q\,g(p+u)g(p)\int_I e^{is\Delta_q(p)}\,ds,\quad
   \Delta_q(p)=v-\sigma(\mathfrak d(p+u)-\mathfrak d(p)),
\]
where \((g,\mathfrak d)=(g_*,d)\) or \((G(\alpha),d_\alpha)\).

Group the transfers by \(|u|\le1/S\) and then \(Q/2<|u|\le Q\) for \(Q=2^j/S,\ j\ge1\), ending at the first \(Q\ge1\). The first group has \(Q=1/S\). Let \(\nu_Q^2=\sum_{\rm group}|V_q|^2\), \(X_Q\) the group matrix, \(\partial_p X_Q\) its entry derivative with \(q\) fixed. We have
\[
  \|X_Q\|_2\le2^8\sqrt{S/Q}\,\nu_Q,\qquad
  \|\partial_p X_Q\|_2\le2^{18} SQ\sqrt{S/Q}\,\nu_Q.                \tag{U10}
\]
For the auxiliary strip integral \(|\Delta_q'|\ge |u|\) on the common support interval when \(u\ne0\), by \(-d''\ge1\). For the extensions use (U8) at fixed \(w\). The derivative of \(\Delta_q(\alpha+hw)\) in \(\alpha\) has absolute value at least \(|u|/2\), since the affine term contributes magnitude \(|d''(\alpha)u|\) and the correction at most \(128h|u|\) by (U7), including when \(u/h\) crosses many periods. In either case the detuning is monotone in the integration variable. The time integral has modulus at most \(\min(S,2/|\Delta_q|)\), whose square integrates to \(8S\) on the entire detuning line. For \(Q=1/S\) use the length bound alone. For the derivative in (U10), at fixed center one has \(|\partial_p\Delta_q|\le128|u|\) in both cases, and the integral with an extra \(s\) is bounded by \(S\min(S,2/|\Delta_q|)\) by integration by parts. The product of amplitudes has derivative bounded by 16 and \(SQ\ge1\), giving (U10). The remaining transfers above the last group together have norm \(\le 2^8\sqrt S\) in square sum by the same slope estimate. Their commutators with all groups together including each other cost at most \(2^{14}S^{3/2}\) by (U1), since the full integrated norm in square sum is at most \(\sqrt8 S\). These bounds also survive compression.

Let \(Y_R\) be a group for \(K\). We have on the line before any compression, or on the extensions,
\[
 \|[X_Q,Y_R]\|_1
       \le 2^{36}\frac{S}{\sqrt{QR}}\min(1,SQR)\,\nu_Q\nu_R.        \tag{U11}
\]
The bound with 1 follows from (U1), (U10). To get the other bound write the entry difference for transfers \(q,q'\) of transverse components \(u,u'\), with entries \(a(p),b'(p)\), as
\[
       [a(p+u')-a(p)]b'(p)-[b'(p+u)-b'(p)]a(p).
\]
For the first bracket form the period-4 Fourier series in \(x\in[-2,2]\) of
\[
             \min(1,2-|x|)\big(a(y)-a(y-Rx)\big).
\]
Assemble its coefficients entrywise into \(A_n(y)\). Translation in \(y\) preserves the full-line or period integral. Hence at each \(x\) the norm in square sum of this expression is at most \(2R\|\partial_p X_Q\|_2\), and for its \(x\)-derivative at most \(3R\|\partial_p X_Q\|_2\). Parseval applied in \(x\) to both and Cauchy–Schwarz with \(\sum_n(1+n^2)^{-1}\le5\) give
\[
                  \sum_n\|A_n\|_2\le32R\|\partial_p X_Q\|_2 .
\]
For each entry and \(y\) the series represents the continuous expression by the same absolute convergence argument. At \(y=p+u'\), \(x=u'/R\), the first product difference is thus a sum of operator products of \(A_n\) with \(Y_R\) multiplied entrywise by \(\exp(i\pi n u'/(2R))\), leaving the latter square norm unchanged. This step is why the expansion is about \(p+u'\). Apply (U1) and repeat with \(Q,R\) exchanged for the second term. This proves (U11), since \(2\cdot32\cdot2^{18}2^8\le2^{36}\). For the finite Fourier polynomials used here, the product identities can also be taken as limits for each of the finitely many pairs of labels, with trace bound by the summed products. For example, pass to the limit by lower semicontinuity of the trace of the modulus, using pointwise strong convergence with adjoints from the uniformly bounded scalar Fourier sums for each fixed group.

For the strip we still need to commute after compression. The difference from \(P[X_Q,Y_R]P\) involves \(PX_Q(1-P)Y_RP\) and the reversed order. In either product the intermediate momentum lies within \(\min(Q,R)\) of a strip endpoint, since it is outside and both other points are inside. Insert the projection to this neighborhood. At any momentum the probability of being in it is at most \(24\min(Q,R)\) by the density of \(b\). Both unrestricted factors are independent of \(b\), so this factor bounds the loss in each squared norm with the neighborhood inserted. By (U1) and Cauchy–Schwarz in \(b\) the two terms cost at most
\[
                2^{24} S\sqrt{\min(Q,R)/\max(Q,R)}\,\nu_Q\nu_R .
\]
Finally in (U11) after dividing out \(S^{3/2}\) the numerical kernel on \(Q=2^i/S,\ R=2^j/S\) is \(2^{-|i+j-\log_2 S|/2}\), apart from the constant. It and the boundary kernel \(2^{-|i-j|/2}\) have row and column sums at most 8 by the geometric series. Apply \(2\nu_Q\nu_R\le\nu_Q^2+\nu_R^2\) and \(\sum_Q\nu_Q^2\le1\), and include the high transfers. This proves (U9).


## 5. Intertwining for long times

For \(I=[l,r]\) of length \(S>0\) put
\[
 U_I=e^{irH^0_\sigma}e^{-iS H_\sigma}e^{-ilH^0_\sigma},
                  \qquad Z_I=\exp(i\sigma\epsilon B_I).
\]
Use the same definitions for the extensions. With the averaged trace of (U9) in each case,
\[
                 \|U_I-Z_I\|_2^2\le 2^{50}\epsilon^2 S^{3/2}.      \tag{U12}
\]
In fact \(U_{[l,s]}\) solves the evolution with derivative
\(i\sigma\epsilon e^{isH_\sigma^0}B e^{-isH_\sigma^0} U_{[l,s]}\), replacing \(B\) on an extension by its respective potential. This follows by differentiation on domain vectors then by the bounded integral equation. Thus for \(S\le1\), \(U_I\) and \(Z_I\) each differ in operator norm from \(1+i\sigma\epsilon B_I\) by at most \(\epsilon^2 S^2/2\), using one integration of the first-order error. The trace mass is at most 8.

For longer intervals split into consecutive halves \(I_1,I_2\). Then \(U_I=U_{I_2}U_{I_1}\), and
\[
 \|U_I-Z_I\|_1
   \le\sum_{j=1}^2\|U_{I_j}-Z_{I_j}\|_1
                  +(\epsilon^2/2)\|[B_{I_2},B_{I_1}]\|_1.
\]
Indeed for bounded self-adjoint \(C,D'\) the distance in trace norm of \(e^{iC} e^{iD'}\) from \(e^{i(C+D')}\) is at most \(\|[C,D']\|_1/2\). Differentiate \(e^{-is(C+D')}e^{isC}e^{isD'}\), and use \(\|[e^{isC},D']\|_1\le s\|[C,D']\|_1\) by integrating the conjugation of \(D'\) for \(0\le s\le1\). The costs by (U9) at successive levels sum with ratio \(2^{-1/2}\) down to unit length. Leaf costs sum to at most \(8\epsilon^2 S\) when \(S>1\). Using \(\|U_I-Z_I\|\le2\) gives (U12). This estimate allows \(\epsilon S\) arbitrarily large.

Return to the ordinary transverse integration on rectangular matrices, with expectations displayed explicitly. We need
\[
 \left(\mathbb E\|e^{-iS\mathcal H_\sigma}J
                     -J e^{-iS H_\sigma}\|_2^2\right)^{1/2}
          \le 2^{32}\epsilon\big(S^{3/4}+\sqrt{S/\phi}+\phi S\big).
                                                                    \tag{U13}
\]
Remove the common free evolution on the left, using exact intertwining with \(J\). Then replace the two \(U_{[0,S]}\)'s by the corresponding \(Z_{[0,S]}\)'s. On the strip the cost is bounded by (U12) since \(J\) is isometric. On the extensions the squared norm of a block diagonal difference applied to \(J\) sums the column squares in the copies with factors \({\bf1}_D(p)\chi_\alpha(p)^2\). Each is bounded by integration on one period in that copy. Thus (U12) gives the same estimate. For the two exponentials the remaining cost is bounded, before averaging, by
\(\epsilon\|\mathcal B_I J-J B_I\|_2\) for \(I=[0,S]\), by differentiating \(e^{i(1-s)\sigma\epsilon\mathcal B_I}J e^{is\sigma\epsilon B_I}\) in \(s\in[0,1]\). Here \(\mathcal B_I\) denotes the direct sum of extended free integrals.

In detail, we have
\[
       \mathbb E\|\mathcal B_I J-J B_I\|_2^2
                  \le 2^{26}(S/h+h^2 S^2).                        \tag{U14}
\]
For \(S\le1\) each term in norm is at most \(S\|J\|_2\le S\). For \(S\ge1\), transfers with \(|u|>h\) cost in squared norm at most \(2^{16} S/h\) on each side. Indeed integrate the time factor in the detuning as in (U10) without grouping, including the bound by a full period on the extension side. The estimates are entrywise and sum in squares on disjoint labels. For \(|u|\le h\), any contributing pair on either side has both points within \(2h\) of the center of that copy. Thus the free time factors agree. Inside \(D\) the amplitude difference apart from \(V_q\) is
\[
         G(\alpha)^2\chi_\alpha(p)
                    -\chi_\alpha(p+u)G(p+u)G(p).
\]
Its squared sum over centers is at most \(256(h^2+u^2/h^2)\) by the four possible centers, \(|G|,|G'|\le1\) there and the window Lipschitz bound. Use \(S^2\) for the squared time factor on the first term, and the bound \(8S/|u|\) upon integration in \(p\) on the second, by \(-d''\ge1\) as above. For \(u=0\) that term vanishes. A transfer out of \(D\) leaves only the extended term. Its squared amplitude summed over the centers is at most 1 before \(V_q\), and it occurs with probability at most \(12|u|\). The same integrated time bound applies in the fixed range \(|p|,|p+u|\le.42\). Sum against \(|V_q|^2\) to obtain (U14). Using \(h=2^{-24}\phi\) gives (U13).

## 6. The integral between extended copies

Let \(X\) map minus copies to plus copies on the full transverse lines by entries
\[
  X_{\alpha\lambda,q}(p)=
       \chi_\alpha(p+u)\chi_\lambda(p)m_\phi(p+u,p)
                     G(p+u)G(p)V_q .
\]
The indices \(\alpha,\lambda\) are output and input centers. The \(G\)'s are needed only on the supports. There is no strip indicator. This is bounded for fixed \(\phi\) by the Fourier-series argument of §3. The band of \(B\) is exactly \(J^*XJ\). For the ordinary full-line transverse square sum,
\[
         \|X\|_2^2\le2\phi,\qquad
         \|X\|_2^2+h^2\|\partial_p X\|_2^2\le2^{16}\phi .          \tag{U15}
\]
For each transfer the support has \(p\)-length at most \(2\phi\). The squared windows sum to at most one on each side, and there are at most four nonzero pairs. In the entry derivative with label fixed the band derivative costs at most \(24/\phi\), window derivatives at most \(2/h\) each, and the \(G\)'s have derivative at most one on this range.

Write
\[
   \mathcal Y(S)=\int_0^S e^{is\mathcal H_+} X e^{-is\mathcal H_-}\,ds .
\]
Uniformly in the shifts,
\[
                \|\mathcal Y(S)\|_2^2
                       \le2^{50}\min(S^2\phi,S/\phi).              \tag{U16}
\]
The first estimate follows from (U15). For the second, treat a fixed pair of copies. Work in the Hilbert space of kernels \((Z_q(p))_{q\in\Gamma}\) with square sum \(\int\sum_q|Z_q(p)|^2\,dp\). Conjugation between these two evolutions acts as \(e^{is\mathcal D}\) there, with
\[
 \begin{split}
  (\mathcal D Z)_q(p)
    &=\big(v-d_\alpha(p+u)-d_\lambda(p)\big)Z_q(p)
        -\epsilon G(\alpha)^2 (V Z)_q(p)
        -\epsilon G(\lambda)^2 (Z V)_q(p),\\
   (V Z)_q(p)&=\sum_{r\in\Gamma} V_r Z_{q-r}(p),\qquad
   (Z V)_q(p)=\sum_{r\in\Gamma} Z_{q-r}(p+r_1)V_r .
 \end{split}                                                       \tag{U17}
\]
Both potential actions are self-adjoint contractions. This follows by the square-sum ideal bound and adjoints on the dense space of bounded kernels of finite label and bounded \(p\)-support, or directly by translation in the right action. In particular both commute with common translations in \(p\). The sums specify bounded operators by extension from the dense kernels. For clarity, the bounded trigonometric approximations \(V^{(n)}\) of NOTES.md §2 also converge strongly in both actions on the kernel space. On a kernel supported at just one label, the squared error for either action is the squared kernel norm times \(\sum_r |V^{(n)}_r-V_r|^2\), by translation in the integral for the right action. Use finite sums and then the uniform norm bound. This also allows commuting the actions with a bounded scalar Fourier multiplier in \(p\) by first doing so for finite sums of translations.

To justify the group identity, the free conjugation acts by the phase from the diagonal of (U17). The two bounded perturbations add the integral of this free group at \(s-s'\) acting on \(i\) times the potential terms applied to the evolved matrix at \(s'\), integrated over \(0\le s'\le s\). This is obtained by differentiating after removal of the free factors, on domain test vectors on the two sides, and then using boundedness. Iteration converges in operator norm of the matrices with the exponential-series bound, with \(j\)-th term at most \((2\epsilon |s|)^j/j!\) times the initial norm. The same series on the kernel space converges with this bound in square norm by (U1). The integrals in the two expansions agree on entries, which can be seen by testing individual labels against functions of \(p\) of bounded support. These tests pass to both limits and identify them. The kernel series is the corresponding integral expansion for the self-adjoint diagonal plus bounded perturbation (U17). This argument does not require finite total trace on the line.

Write the real diagonal in (U17) as
\[
        cp+K_q+E_q(p),\qquad c=-d'(\alpha)-d'(\lambda),
\]
where \(K_q\) contains the constants in \(p\) from the affine pieces and \(v\), and \(E_q\) is minus the two periodic corrections in (U6). A nonzero copy pair has \(|\alpha+\lambda|\ge\phi/2-2h\), hence \(|c|\ge\phi/4\) by oddness of \(-d'\) and its derivative bound from below by one.

Use the unitary Fourier transform in \(p\) with dual variable \(x\), so \(p=i\partial_x\). Set
\[
       M=-\operatorname{sgn}(c)\arctan(hx),\qquad
       F_h=(1+h^2x^2)^{-1}.
\]
We claim the form inequality
\[
                      i[\mathcal D,M]\ge (\phi h/8) F_h .         \tag{U18}
\]
The linear term gives \(|c|hF_h\). The constants \(K_q\) commute with \(M\), as do the potentials since in the Fourier variable each translation in (U17) is a scalar phase and the label sums commute with \(M\). A Fourier mode \(n\) of either periodic correction shifts \(hx\) by \(\pi n/4\), with a possible label-dependent phase. Use
\[
  \sqrt{1+a^2}\sqrt{1+b^2}\,|\arctan a-\arctan b|
                       \le\pi(1+(a-b)^2).
\]
Indeed for \(ab\ge-1\) the angle has magnitude at most \(\pi/2\), so it is bounded by \(\pi/2\) times its absolute sine. Otherwise \(a,b\) have opposite signs and \(\sqrt{(1+a^2)(1+b^2)}\le1+(a-b)^2\). By (U7), ignoring the constant modes, summing the estimates on these shifts yields
\[
    \|F_h^{-1/2}[E,M]F_h^{-1/2}\|
            \le 2\pi(1+(\pi/4)^2) 2^{14} h^2 \le 2^{18}h^2 .
\]
This denotes the bounded extension of the weighted form. Since \(h=2^{-24}\phi\), this proves (U18). For the domain, smooth compactly supported functions of \(p\) with finitely many labels form a core for \(cp+K_q\) by truncation and smoothing. On these, \(M\) preserves the diagonal domain by the bounded derivative in \(x\), with bounded commutator. Closure in graph norm and boundedness of the remaining terms give the assertion on \(D(\mathcal D)\).

Now differentiate \(\langle e^{-is\mathcal D}Z, M e^{-is\mathcal D}Z\rangle\) for domain vectors and extend the integrated inequality by density. By (U18) and \(\|M\|\le\pi/2\),
\[
    \int_0^S\|F_h^{1/2}e^{-is\mathcal D}Z\|_2^2\,ds
                           \le\frac{8\pi}{\phi h}\|Z\|_2^2 .
\]
Pair the integral of \(e^{is\mathcal D} X_{\alpha\lambda}\) with \(Z\), inserting \(F_h^{1/2}\) on the evolved test vector and \(F_h^{-1/2}\) on the kernel. By Cauchy–Schwarz in time, Parseval and summing copy pairs in squares this bounds \(\|\mathcal Y(S)\|_2^2\) by
\[
       \frac{8\pi S}{\phi h}
                 \big(\|X\|_2^2+h^2\|\partial_p X\|_2^2\big).
\]
Together with (U15) this gives (U16).


## 7. Summing the comparisons

Use the band contribution
\[
       Y_\phi(S)=\int_0^S e^{isH_+}J^*XJ e^{-isH_-}\,ds,\qquad
       A(S)=Y_\phi(S)-J^*\mathcal Y(S)J .
\]
For \(S=2s\), \(Y_\phi(S)=Y_\phi(s)+e^{isH_+}Y_\phi(s)e^{-isH_-}\), and similarly for \(\mathcal Y\). In the second half replace \(Y_\phi(s)\) by \(J^*\mathcal Y(s)J\) and then change the two outside factors one at a time. The remaining difference is bounded in trace norm by the sum over the two signs of
\(\|e^{-is\mathcal H_\sigma}J-J e^{-isH_\sigma}\|_2\|\mathcal Y(s)\|_2\)
by (U1). Thus (U13), (U16) imply
\[
 \mathbb E\|A(S)\|_1
 \le 2\mathbb E\|A(S/2)\|_1+
   2^{60}\epsilon
     \big(S^{3/4}+\sqrt{S/\phi}+\phi S\big)
                    \min(S\sqrt\phi,\sqrt{S/\phi}).                \tag{U19}
\]
We can iterate indefinitely. Indeed exact free intertwining and the bound on the potentials give operator norm at most \(2\epsilon s\) for the intertwining difference at time \(s\), by integrating the bounded perturbations. Thus \(\|A(s)\|_2\le4\epsilon s^2\|X\|_2\) by changing factors directly in the integral. This also bounds its trace norm since both strip traces have mass at most one. The sum of terminal errors therefore tends to zero at each fixed band.

At \(S=T2^{-k}\) there are \(T/S\) contributions. For \(S\le\phi^{-2}\) the second term in (U19) times this multiplicity, divided by \(2^{60}\epsilon\), is bounded by
\[
         T(\sqrt\phi S^{3/4}+\sqrt S+\phi^{3/2}S).
\]
Its sum on these levels is at most \(16T(1/\phi+1/\sqrt\phi)\) by geometric series. For larger \(S\) the bound is
\[
          T(S^{1/4}/\sqrt\phi+1/\phi+\sqrt{\phi S}),
\]
summing to at most \(T(8T^{1/4}/\sqrt\phi+(1+\log_2(T\phi^2))/\phi+4\sqrt{\phi T})\). Over \(\phi=2^j/\sqrt T\) through the first \(\phi\ge1\), use
\[
      \sum_{j\ge1}2^{-j/2}<3,\qquad
      \sum_{j\ge1}(1+2j)2^{-j}=5,\qquad
      \sum_\phi\sqrt\phi<5.
\]
This gives less than \(512 T^{3/2}\) for the combined sum before \(2^{60}\epsilon\). In particular we can take the sum of the \(A(T)\)'s for \(Y_1\) in (U3).

For \(Y_2\) take the sum of the compressed extended integrals and the first cutoff piece of §3. By the triangle inequality in mean square and (U16) this costs in root mean square at most
\[
        \sqrt2\, T^{3/4}+2^{25}\sum_\phi\sqrt{T/\phi}
                          \le 2^{28}T^{3/4}.
\]
This proves (U3), hence Lemma U by §2.

## 8. Numerical tests

**Numerical.** [strip_mix.py](scripts/strip_mix.py) tests the smooth strip cutoff and the extension, free time integrals and derivatives, commutator and boundary estimates on sampled lattices, the direct comparison for two different sign generators, the time and angle sums and the constant arithmetic. See [its output](output/strip_mix.txt).

Additional tests selected from the supplied seed2/wg2-upper cover the spectral window, propagation and rank estimates. [strip_pairs.py](scripts/strip_pairs.py) tests the translated trace and short averages ([output](output/strip_pairs.txt)). [strip_assembly.py](scripts/strip_assembly.py) tests (U5), the weighted inverse bound, the rank split and scalar synthesis ([output](output/strip_assembly.txt)). [strip_evolution.py](scripts/strip_evolution.py) tests the unitary recursion and trace inequalities ([output](output/strip_evolution.txt)). [strip_planar_sharp.py](scripts/strip_planar_sharp.py) tests Fourier exchange, the periodic extensions, the weighted commutator, integral, window and dyadic bounds ([output](output/strip_planar_sharp.txt)). These diagnostics supply no mathematical input to the proof.

