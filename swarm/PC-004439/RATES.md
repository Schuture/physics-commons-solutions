# Quantitative averaging and a local inverse of the difference equation

**Proved.** In the two-layer model of [CURVATURE](CURVATURE.md) the autocorrelation mean at any site differs from its limit by at most a sample-dependent constant divided by the number of periods. This holds almost surely even though no minimum spacing is assumed or extracted in this theorem. The estimate on the operator mean loses a subpower. We also give a difference-equation result, including the endpoint exponent for all local observables in the complete phases of [BOOTSTRAP](BOOTSTRAP.md), [INDEPENDENT](INDEPENDENT.md) and [SMOOTH](SMOOTH.md), and under the polynomial spectral test of [LONG_TIME](LONG_TIME.md).

Throughout \(\alpha\) denotes one Heisenberg step, \(S_N(A)=N^{-1}\sum_{l=0}^{N-1}\alpha^l(A)\), and \(E(A)=\lim_N S_N(A)\) where this norm limit is available. The final inequality for scalar correlations below uses the ordinary one-sided mean starting at zero.

## 1. A bound on unnormalized partial sums in a finite system — **proved**

For \(U(h)=V\exp(-ih A)\) in dimension \(D\) assume \(V\) unitary and \(A=A^*\), \(A^2=w^2 1\), \(0<w\le 1\). Use a law of \(h\) with density at most \(M\) on \([-H,H]\), independent of \(V\). Then
\[
     \mathbb E_h\sup_{N\ge1}N\|S_N(A)-E(A)\|_{\rm tr}
                           \le C_{H,M} D^2.                         \tag{Q1}
\]
Here \(\|\cdot\|_{\rm tr}\) is the **unnormalized** trace norm, the sum of singular values. It dominates the Hilbert–Schmidt and operator norms. The exponent of \(N\) in this estimate for a first moment comes from total variation of eigenprojections. It uses the scaled involution hypothesis on the generator of the varied coordinate.

First suppose the spectrum is simple except at finitely many values of \(h\). Denote the simple eigenvalues by \(z_i\), their projections by \(P_i\). Derivatives and integrals over branches below concern the open simple intervals. Local analytic branches exist by the resolvent integral, and continue on such an interval by simplicity. For each fixed Hermitian matrix \(B\), set \(d_i=\operatorname{Tr}(B P_i)\in\mathbb R\). Then
\[
               \int_{-H}^H\sum_i \mathbf1_{\{|d_i|\le1\}}|d_i'|\,dh
                               \le C_H D(D-1).                     \tag{Q2}
\]
To prove it form the polynomials
\[
  P(z)=\det(z\mathbf 1-U),\quad G(z)=P'(z),\quad
                  Q(z)=\operatorname{Tr}\big(B\,\operatorname{adj}(z\mathbf 1-U)\big) ,
\]
where the prime in \(P'\) is the derivative in \(z\). Then \(Q(z_i)=G(z_i)d_i\), by diagonalizing \(U\). For \(a\in[-1,1]\) put
\[
              R_a(h)=\det\big(Q(U)-aG(U)\big).
\]
Each entry of \(U\) is a Laurent polynomial of degree at most one in \(e^{iwh}\). The coefficient of \(z^k\) in \(Q\) or \(G\) has Laurent degree at most \(D-1-k\), so \(R_a\) has Laurent degree at most \(D(D-1)\). It is nonzero at any preselected simple parameter except for at most \(D\) choices of \(a\). Moreover at a simple parameter,
\[
                R_a(h)=\prod_i G(z_i)(d_i-a).
\]
Thus for almost every \(a\) the total number of preimages of \(a\), summed over branches on all the simple intervals, is at most \(C_H D(D-1)\). Each coincidence contributes to the multiplicity of a zero of \(R_a\), and the parameter covers a bounded number of turns. A nonzero Laurent polynomial of degree \(d\) has at most \(2d\) zeros counting multiplicities per turn, by clearing negative powers. On the open subsets \(d_i'\ne0\) integrate by substitution on each monotone component, summing nonnegative integrals. Only the target interval \([-1,1]\) is integrated, so this gives (Q2) uniformly in \(B\). The case \(D=1\) is immediate.

Average (Q2) over \(B\) sampled as a vector of independent standard real Gaussians in any orthonormal basis of Hermitian matrices for \(\operatorname{Tr}(A B)\). A derivative \(P_i'\) has at most two nonzero eigenvalues, of the form \(\pm\|P_i'\|\), since by differentiating \(P_i^2=P_i\) it has entries only between a line and its orthogonal complement. Thus \(\operatorname{Tr}(P_i P_i')=0\) and \(\operatorname{Tr}((P_i')^2)=2\|P_i'\|^2\). The projections of the Gaussian vector onto these orthogonal directions are independent by rotation invariance of its density. In particular \(d_i\) is a standard normal variable independent of \(d_i'\), whose standard deviation is \(\sqrt2\|P_i'\|\). The assertion includes zero derivative by direct evaluation. Hence the expected value of each summand in (Q2) at a fixed parameter is \(c\|P_i'\|\), where \(c=2\Pr\{|\mathcal N(0,1)|\le1\}/\sqrt\pi>0\). Integrating in the opposite order yields
\[
                   \int_{-H}^H\sum_i\|P_i'\|\,dh\le C_H D^2 .       \tag{Q3}
\]

On the simple set, in an orthonormal eigenbasis let
\[
      K_{ji}=\frac{A_{ji}}{1-z_i/z_j}\ (j\ne i),\qquad K_{ii}=0 .
\]
Then \((1-\alpha)K=A-E(A)\) and the norm of column \(i\) of \(K\) equals \(\|P_i'\|\). For the latter statement the orthogonal component of the derivative of eigenvector \(i\) has entries \(i_{\rm imag} K_{ji}\), by the eigenvector differentiation in (P6), where \(i_{\rm imag}=\sqrt{-1}\). These entries give exactly the off-diagonal column of \(P_i'\). Hence
\[
       N\|S_N(A)-E(A)\|_{\rm tr}
             =\|K-\alpha^N(K)\|_{\rm tr}
             \le 2\|K\|_{\rm tr}\le 2\sum_i\|P_i'\|.
\]
The last inequality is the triangle inequality for the decomposition into single columns. Each is rank at most one so its trace norm equals its Euclidean column norm. This proves (Q1) in this case. For general \(V\) approximate by unitaries simple at zero, for which analyticity of the discriminant gives the case just proved. To pass the estimate take finite maxima of
\[
               N\|S_N(A)-S_{N'}(A)\|_{\rm tr},\qquad N'\ge N .
\]
Their expectations obey twice the bound in (Q1) and each maximum is continuous in \(V\). Take increasing finite sets exhausting these pairs, use monotone convergence, then let \(N'\) tend to infinity at any fixed \(N\), using finite-dimensional geometric averaging. This proves (Q1) with a changed constant. A left-generator version follows by replacing the period with its adjoint and changing sign, since the first \(N\) negative-time iterates have the same mean up to an overall unitary conjugation as the first \(N\) positive-time iterates.

**Check on the curvature method.** On the simple set the same projection estimate also gives
\[
  \sum_{i\ne j}\frac{|A_{ji}|^2}{|z_i-z_j|}
       =\sum_{i\ne j}|A_{ji}K_{ji}|
       \le \sum_i\|A\|\,\|P_i'\|
\]
by Cauchy–Schwarz on each column. Thus (Q3) gives the order \(C_HD^2\) in (P8) by an independent method in the scaled involution case, without having to analyze jumps. Likewise (Q1) implies the operator estimate of (P5) for these generators. Use \(\|S_N-S_{N'}\|\le 2\) and the triangle inequality. In particular this is a second proof of the averaging input to Theorem P in the physical model of (Z1) in PARAMETERS. CURVATURE also applies to general Hermitian contractions, where the Laurent degree argument need not hold.

## 2. The weak-link family — **proved**

Assume Theorem P, with its exponent \(b>1\) from (P1). At each site, almost surely and simultaneously, there is a finite constant \(C_j\) such that for \(A=Z_j\) and \(X=A-E(A)\),
\[
 \begin{split}
  \|S_N(X)\|&\le C_j N^{-1}\exp\big(C(\log(2N))^{1/b}\big),\\
  \left|N^{-1}\sum_{l=0}^{N-1}\tau(A\alpha^l(A))-\mathcal M_j\right|
                               &\le C_j/N .                        \tag{Q4}
 \end{split}
\]
These are sample bounds. The constant is not claimed integrable. Both statements apply also to the individual bond probes \(Z_j Z_{j+1}\) of (M2) in [RANK](RANK.md), replacing \(\mathcal M_j\) by the corresponding mean. For \(0<s<1\), \(X\) has a fractional inverse \(Y_s\) in the completed local algebra, in the sense
\[
        X=(1-\alpha)^s Y_s,\qquad
        Y_s\text{ approximable within distance }r
        \text{ of the probe to error } C_{j,s}e^{-c_s r^b}.         \tag{Q5}
\]
The positive power means its absolutely summable binomial series in the isometry \(\alpha\).

Here is the proof. On the length event for the scale \(R\) component in (P11), apply (Q1) in each of at most four sectors, conditionally on the other disorder. A frozen wall gives zero error. By Markov's inequality, outside events summable over dyadic \(R\), the first line of (Q4) for the cut version holds with numerator \(e^{C R}\) in place of the full numerator, for every \(N\). Choose for example \(C>2\log 2+1\). The same reasoning for the bond uses the conditioning on the density and suppression of the cut at that one edge detailed in RANK §3. The operator means of that version are the original cut means for all sufficiently large \(R\). Equation (P12) compares to the thermodynamic means with error \(2e_{2R}\) simultaneously for finite and infinite \(N\), where \(e_u=e^{-u^b/10}\). Take the first dyadic \(R\ge (20\log(2N))^{1/b}\). Almost surely the tests used above succeed for all large \(N\). Since the remaining errors are at most \(4e_{2R}\), this proves the first line of (Q4), absorbing any finite initial range in \(C_j\).

For the inverse define
\[
      a_0=1,\qquad a_n=\prod_{j=1}^n(1-(1-s)/j),\qquad
                 Y_s=\sum_{n\ge0} a_n\alpha^n(X).
\]
The coefficients satisfy \(a_n\le(n+1)^{s-1}\) by the logarithmic bound and the harmonic sum. For each \(\epsilon>0\), the first estimate in (Q4) bounds partial sums of \(\alpha^n(X)\) by \(C_{j,\epsilon}N^\epsilon\). On a dyadic range beginning at \(N\), summation by parts with decreasing \(a_n\) bounds every partial block by \(C'_{j,\epsilon}N^{s-1+\epsilon}\), by subtracting two initial partial sums. Take \(0<\epsilon<1-s\) and sum the geometric tail. This proves norm convergence. The Taylor series for \((1-z)^s\) has constant one and all subsequent coefficients negative, summing absolutely to one after omission of the constant by taking \(z\uparrow1\). The series for \((1-z)^{-s}\) has coefficients \(a_n\), as is also seen by the differential equation \((1-z)F'=sF\). At \(z=\rho\alpha\), \(0<\rho<1\), the two series multiply absolutely to the identity. The inverse series applied to \(X\) tends to \(Y_s\) as \(\rho\uparrow1\) by summation by parts or geometric averaging of its converging partial sums. This proves the equation in (Q5).

To see the spatial bound, truncate this series at \(N=\lfloor e^{R^b/100}\rfloor\) terms and in the truncation replace \(\alpha^n X\) by \(\alpha_R^n A-E_R(A)\), where \(E_R\) uses the cut period. The difference of each partial sum up to \(l\le N\) costs at most \(4 l e_{2R}\) by (P12), so the weighted sum costs at most \(4N e_{2R}\) by monotonicity of the coefficients. The discarded tail costs \(C_{j,\epsilon,s}N^{s-1+\epsilon}\). The cut expression is on the component including its walls, within distance \(R+1\) when the length test holds. Taking \(R\) the largest dyadic scale \(\le r-1\) proves (Q5).

Finally use \(s=1/2\). In the tracial Hilbert space the norm of a Laurent polynomial in \(\alpha\) is at most its maximum modulus on the unit circle. One elementary proof multiplies \(\sum_{k=0}^{m-1} z^k\alpha^{-k}v\) by the polynomial, integrates the squared Hilbert norm over the circle with normalized arclength and uses orthogonality of characters. All but a bounded number of the \(m\) coefficients are then of norm \(\|P(\alpha)v\|\) for the polynomial \(P\). Divide by \(m\) and let it tend to infinity. The same inequality follows for absolutely convergent Laurent series. In
\(\langle X,\sum_{l<N}\alpha^l X\rangle\) move the first square root to the second factor by its adjoint. The resulting multiplier on \(Y_{1/2}\) has symbol
\[
                       |1-z|\sum_{l<N}z^l
\]
of modulus at most two. The absolute value of the pairing is therefore at most \(2\|Y_{1/2}\|_{2,\tau}^2\). Since the invariant part is orthogonal to the range of \(1-\alpha\) and its closure, this proves the second line of (Q4).

## 3. Integer inverse under the interval estimates — **proved**

In Theorems B, J, G, and in parts 1–2 of [ENSEMBLES](ENSEMBLES.md), for every strictly local observable \(O\) there is an exponentially quasi-local \(Y\) with
\[
      O-E(O)=(1-\alpha)^k Y,\quad k=1,\ldots,12.                    \tag{Q6}
\]
There is one \(Y\) for each \(k\). For \(k=1\) this gives the operator-norm bound \(\|S_N(O)-E(O)\|\le 2\|Y\|/N\). These are simultaneous assertions at the sufficiently small \(\gamma\) of the corresponding theorems, decreased as necessary. They also hold for the two-layer theorem under the sufficient polynomial test on every open interval \(m_*(B)\) in LONG_TIME §1, including under (I2). In this last case the norm limit \(E\) on all observables equals \(\mathcal W\mathcal D\mathcal W^{-1}\), as in (B2).

Indeed the only inputs needed are the conclusions just before (B30) in BOOTSTRAP, used also in [RESPONSE §2](RESPONSE.md). In centered dyadic boxes of radius \(r,2r\), for all sufficiently large \(r\), the two spectra have minimum chord spacing at least \(\xi_r=\gamma^{p(4r+1)}\). Put \(L=T/(10^4 K)\) as in that appendix. The orbits of any local contraction on \([-r/10,r/10]\) differ in norm by at most \(e^{-10 Lr}\) up to \(\lceil e^{Lr}\rceil\) steps. Also
\[
                       500\cdot 2^{4r+1}\xi_r^{-2}\le e^{Lr/1000}
\]
by (Y4). For ENSEMBLES these inputs follow deterministically from the minimum-spacing exclusion in §2 there and the propagation proof of (D13), with its choice of \(p\) as small as specified there. For the conditional version use the polynomial test on both boxes, summable on dyadic radii. The proof of (B30) applies by (T7)–(T8), with the surviving nearest-neighbor terms confined to a unit buffer as in (T11). Nontermination and half coverage estimates there hold eventually by (L2) and summability, increasing \(T\) if necessary. This gives the same comparison, and the extraction and density argument in BOOTSTRAP §8.2 proves the assertion about \(E\).

In finite volume let \(Y_r\) be defined in the eigenbasis of the period by multiplying each off-diagonal entry of \(O\) by \((1-z)^{-k}\), where \(z\) is the ratio for the Heisenberg action on that entry. Set the diagonal entries to zero. To compare on consecutive dyadic boxes set
\[
  m=\lceil e^{Lr/(k+1)}\rceil,\qquad
  s_m(z)=m^{-1}\sum_{j=0}^{m-1} z^j,\quad
  B_m(z)=\frac{1-s_m(z)}{1-z}
         =\sum_{j=0}^{m-1}\left(1-\frac{j+1}{m}\right)z^j.
\]
Apply \(P(z)=B_m(z)^k(1-s_m(z))\) to the finite Heisenberg step in each box, acting on the same contraction \(O\). At \(z=1\) it vanishes. For \(|1-z|\ge\xi_r\) on the unit circle the error from the desired multiplier is bounded by
\[
              \frac{(k+1)2^{k+1}}{m\,\xi_r^{k+1}},
\]
since \(|s_m|\le2/(m\xi_r)\), \(|1-s_m|\le2\), and the numerator of the multiplier difference uses \((1-s_m)^{k+1}-1\). Multiply by \(2^{4r+1}\) to bound the error in operator norm, using the dimension times the maximum entry. This is at most \(e^{-Lr/25}\) eventually, since \(1/(k+1)-(k+1)/1000>1/25\) in the displayed range. The polynomial has degree below \((k+1)m\), within the available orbit times, and coefficient sum in absolute value at most \(2m^k\). Thus its two applications differ by at most \(2m^k e^{-10 Lr}\). Consequently \(Y_r\) converges in norm with exponentially small tails to \(Y\), and the equations pass to the limit by fixed-time locality, contraction and (B30). The estimates hold for the whole local unit ball on any fixed interval as soon as it is inside the indicated central range.

The cutoff 12 is just convenient. For any prescribed **fixed** \(k\) one can take \(p\) sufficiently small and then \(\gamma_0\) sufficiently small in the corresponding constructions or test, replacing \(1/1000\) by a constant less than \(1/(2(k+1)^2)\) in the last argument. This does not assert infinitely many bounds at one fixed disorder strength.

**Numerical.** verify_rates.py and its saved output test projection and adjugate identities, variation and derivative estimates, the Gaussian averaging formula and an alternative rank-two Haar check, avoided crossings, fractional coefficients, scalar and integer filters, and the exponent budgets. These examples give no bound on random onset lengths.

## 4. Sharp stability of the finite averages under a change of period — **proved**

Under the hypotheses of (Q1), compare two periods \(U=V e^{-ih A}\), \(\widetilde U=\widetilde V e^{-ih A}\) and assume \(\|V-\widetilde V\|\le\delta\le1\), with both independent of \(h\). Write \(\widetilde S_N\) for the second mean. Then
\[
   \mathbb E_h\sup_{1\le N\le\infty}
      \|\widetilde S_N(A)-S_N(A)\|_{\rm tr}
                     \le C_{H,M}D^2\delta\log(e/\delta).           \tag{Q7}
\]
This improves the dependence on a small perturbation in (P9) for these generators, at a different dimension cost. The logarithm is necessary in general, even for a two-dimensional space.

Suppose first \(V\) is simple at \(h=0\). Join \(V\) to \(\widetilde V\) by a path \(V(t)=e^{-it B_0}V\), \(0\le t\le1\), with \(\|B_0\|\le(\pi/2)\delta\). Such a Hermitian \(B_0\) is obtained from principal angles of \(\widetilde V V^*\) by the circle chord inequality. For almost every \(t\) the period is simple except at finitely many \(h\), first using analyticity of the discriminant at \(h=0\) as a function of \(t\), then analyticity along \(h\). Take such a \(t\), writing \(\alpha\) for the instantaneous Heisenberg step and \(B=U(t)^* B_0 U(t)\), \(U(t)=V(t)e^{-ihA}\). Then \(\dot\alpha(O)=i[B,\alpha(O)]\), of norm as a map on trace norm at most \(2\|B_0\|\). Dots here denote derivatives in \(t\). At a simple point we estimate
\[
 \big(\partial_t s_N(\alpha)\big) A
       =\big(\partial_t s_N(\alpha)\big)(1-\alpha)K+
                          \big(\partial_t s_N(\alpha)\big)E(A)
\]
using \(K\) from §1 and \(s_N\) from §3. The derivative on the right in each term acts only on the polynomial in the step.

For the first term differentiate \(s_N(\alpha)(1-\alpha)=(1-\alpha^N)/N\). This gives
\[
  \big(\partial_t s_N(\alpha)\big)(1-\alpha)K
                   =-N^{-1}(\partial_t\alpha^N)K
                                  +s_N(\alpha)\dot\alpha K .
\]
Its trace norm is at most \(4\|B_0\|\|K\|_{\rm tr}\), uniformly in \(N\), by summing the \(N\) terms of the power derivative. Thus (Q3) bounds the integral in \(h\) of this supremum by \(C_H D^2\|B_0\|\).

For the second term write \(a_i=\langle i|A|i\rangle=\partial_h\phi_i\) for \(z_i=e^{-i\phi_i}\) in the instantaneous basis, and \(\omega_{ij}=z_j/z_i\). Differentiating the powers in \(s_N\) applied to the invariant \(E(A)\) gives diagonal entries zero and off-diagonal entries
\[
                i B_{ij}(a_j-a_i)\frac{s_N(\omega_{ij})-1}
                                            {\omega_{ij}-1}.
\]
Indeed the derivative of \(\alpha\) first acts on \(E(A)\), giving the commutator with \(B\), and any power applied after this derivative multiplies by the corresponding power of \(\omega_{ij}\). For \(N\le n\) the quotient has modulus at most \(\min(n,2/|1-\omega_{ij}|)\), using geometric summation. Bound trace norm by the sum of absolute entries and each \(|B_{ij}|\) by \(\|B_0\|\).

Here the integral over \(h\) of the sum with weights \(|a_j-a_i|\) is at most \(C_H D^2\log(en)\). To see the dimension factor, repeat the argument of (B25) with multiplicities counted at the zeros, as in (Q2). For almost every target \(z\) on the circle,
\[
        \det(U(t)\otimes\overline{U(t)}-z\mathbf 1)
\]
is a nonzero Laurent polynomial in \(e^{iwh}\) of degree at most \(2D^2\), where \(1\) denotes the identity in dimension \(D^2\). Each ordered ratio attaining \(z\) on a simple interval contributes at least one to the zero multiplicity. This bounds the number of preimages over all pairs and branches by \(C_H D^2\). The weight \(|a_j-a_i|\) is the absolute derivative of the ratio angle. Substitute on each open monotone piece with nonzero derivative, splitting into arcs if necessary. On the target circle
\[
       \int_{-\pi}^{\pi}\min\{n,2/|1-e^{ix}|\}\,dx
                               \le 2\pi(1+\log n)
\]
by \(2/|1-e^{ix}|\le\pi/|x|\). This proves the claimed integral bound.

Both bounds are independent of the chosen \(t\) off a null set. The finite averages themselves are smooth everywhere on the path. Integrating in \(t\), taking the finite maximum and using the density bound proves (Q7) through \(n=\lceil1/\delta\rceil\) for \(0<\delta\le1\). The difference for all larger \(N\), including infinity, is bounded by the difference at \(n\) plus the two deviations from that time, with expected cost \(O(D^2/n)\) by (Q1). The same finite maximum estimates hold for arbitrary \(V\) by approximation and continuity at finite times, followed by monotone convergence, or by applying the approximation only through \(n\). The case \(\delta=0\) is equality with zero.

**Sharpness of the order in \(\delta\).** Take \(A=Z\), \(V=1\), \(\widetilde V=e^{-ig X}\), \(0<g<1/4\), and uniform \(h\) on the circle. The first infinite mean is \(Z\). The second is the projection of this Pauli vector onto the rotation axis of \(e^{-ig X}e^{-ih Z}\), by diagonalizing a Pauli matrix. Its difference from \(Z\) has operator norm
\[
           \frac{\sin g}{\sqrt{\sin^2g+\cos^2g\sin^2h}} .
\]
Indeed the longitudinal component of the unnormalized axis is \(\cos g\sin h\), and its transverse length is \(\sin g\) by direct multiplication. On \(g\le h\le1\) this error is at least \(c g/h\). The norm of the period difference is \(2\sin(g/2)\), comparable to \(g\). This gives the required lower bound by integration. This example concerns the operator error, independently of the smaller error possible for a scalar comparison.

**Numerical.** verify_susceptibility.py tests both derivative identities, the trace norm and coarea estimates, perturbations of finite means as well as the limiting one, and the one-spin logarithm.
