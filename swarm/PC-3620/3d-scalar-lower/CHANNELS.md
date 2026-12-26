# One arbitrary periodic plane and one periodic line

**Summary [proved].** The quadratic obstruction persists with only one separation. If \(V(x,y)=v(x)+U(y)\) in an orthogonal splitting \(\mathbb R\oplus\mathbb R^2\), with real bounded measurable periodic summands, the relative gap widths are at most \(10^7\delta^2\). The planar medium can have an arbitrary lattice and need not separate. The main estimate is an integrated bound for distance to the spectrum of a weak periodic Schrödinger operator in two or three dimensions. Its proof uses a matrix transfer equation after truncating only the transverse Fourier series. Sums of the smallest growth rates are controlled by averaging a transverse energy threshold. The weight for this average is chosen so that the total growth term can be computed at a negative energy.

## 1. A matrix estimate [proved]

Let \(N\ge1\) be finite, \(1\le b_1\le\dots\le b_N\le12\), \(B=\operatorname{diag}b_j\), and let \(X(x)\) be a measurable Hermitian matrix function on \(\mathbb R\) with
\[
 X(x+\ell)=S X(x) S^*,\quad S\text{ diagonal unitary},\quad
 \|X(x)\|\le\eta\le1/4,\quad \overline{X_{jj}}=0 .                        \tag{D1}
\]
Here \(\ell>0\) and a bar on functions denotes the average over \([0,\ell]\). Assume \(\eta>0\). Consider
\[
                      -u''+(B+X)u=k^2 u .                               \tag{D2}
\]
The monodromy matrix \(M(k)\) is the transfer of \((u,u')\) from 0 to \(\ell\), followed by \(\operatorname{diag}(S^*,S^*)\). Write \(\Gamma_m(k)\) for the sum of the largest \(m\) logarithms of moduli of eigenvalues of \(M(k)\), divided by \(\ell\), counting algebraic multiplicity, \(0\le m\le N\). For real \(k\) denote the largest \(N\) individual rates in **increasing** order by
\[
               0\le\gamma_1(k)\le\cdots\le\gamma_N(k).
\]
The nonnegativity will be justified shortly. The estimate is
\[
 \boxed{\quad
 \int_{\mathbb R}\sum_{j=1}^N
   \left(\frac1{1+b_j}-\frac1{1+k^2}\right)_+\gamma_j(k)\,dk
                     \le30N\eta^2 .\quad}                               \tag{D3}
\]
In particular the integral gives a bound on the smallest rate at energies where a fixed fraction of the \(b_j\) are strictly below \(k^2\).

### 1.1 Growth rates and Poisson integrals

The transfer is entire in \(k\) by iteration of its integral equation, and invertible. At real \(k\), preservation of the form \(u^*v'-u'^*v\) between solutions shows \(M^* J M=J\) for the constant invertible matrix of that form. Thus eigenvalues occur with their reciprocal conjugates, with multiplicities, proving the asserted nonnegativity. For \(\operatorname{Im} k>0\), there is no eigenvalue of modulus 1. Otherwise integrating against the corresponding solution over a period would give a positive real \(k^2\) by (D1) and cancellation of the boundary term. This is impossible. There are exactly \(N\) eigenvalues of modulus greater than 1 in the upper half-plane. This follows by continuity from the case \(X=0\), scaling \(X\) by a parameter from 0 to 1. Thus \(\Gamma_N\) is harmonic there. For instance locally separate the outside eigenvalues by contours and sum their logarithms using the logarithmic derivative of the characteristic polynomial, choosing local branches around disjoint clusters. Taking real parts gives the assertion even at multiplicities.

All \(\Gamma_m\) are continuous, and subharmonic in the upper half-plane. Indeed \(\ell\Gamma_m\) is the log spectral radius of the \(m\)-th exterior power of \(M\), as is seen by triangularizing. For an invertible holomorphic matrix \(A\), \(j^{-1}\log\|A^j\|\) satisfies the submean inequality by taking a scalar matrix element attaining the norm at the center and using the scalar logarithmic submean inequality. The latter follows by factoring out the zeros in a disk and using the mean value property on the zero-free factor. These functions are locally bounded above and below uniformly in \(j\) by bounds on \(A,A^{-1}\). They converge pointwise to log spectral radius by Jordan form, so the submean inequality passes to the limit.

In the variables \((u,u'/k)\), \(k\ne0\), the coefficient matrix is \(k\left(\begin{smallmatrix}0&I\\-I&0\end{smallmatrix}\right)\) plus the single block \((B+X)/k\) in the lower left. The Hermitian part is bounded above by \((\operatorname{Im} k+13/(2|k|))I\) for \(\operatorname{Im}k\ge0\). The twist preserves the norm. It follows by integration that
\[
           0\le\Gamma_m(k)\le m(\operatorname{Im} k+13/(2|k|)).
\]
In particular the real boundary values are bounded and tend to zero at infinity. With \(\mathcal P\) denoting the Poisson integral in the upper half-plane as in (S5) of SEPARABLE.md, we have
\[
 \Gamma_m(x+iy)\le m y+\mathcal P[\Gamma_m](x+iy),\qquad
 \Gamma_N(x+iy)=Ny+\mathcal P[\Gamma_N](x+iy).                            \tag{D4}
\]
The inequality follows by the maximum principle on large half-disks. The equality follows as in the proof of (S5), by odd reflection of the difference from the Poisson integral and linear growth, with the slope determined by the calculation at \(k=iR\) below.

### 1.2 Negative energies

We need two consequences of the behavior at negative energies,
\[
 \begin{split}
  0\le\sum_j\sqrt{1+b_j}-\Gamma_N(i)&\le N\eta^2,\\
 \limsup_{R\to\infty} R\big(\Gamma_N(iR)-\Gamma_{N-n}(iR)-nR\big)
                  &\le \tfrac12\sum_{j=1}^n b_j,\qquad 0\le n\le N,
 \end{split}                                                            \tag{D5}
\]
with equality in the second line for \(n=N\).

For \(R\ge1\), let \(P=(R^2 I+B)^{1/2}\). There is a Hermitian twisted-periodic solution \(Y(x)\) of
\[
       Y'=X-PY-YP-Y^2,\qquad \|Y\|_\infty\le\eta/R .
\]
Iterate the map
\[
       Y\longmapsto\int_0^\infty e^{-sP}(X-Y^2)(x-s)e^{-sP}\,ds .
\]
It maps the indicated closed ball in \(L^\infty\) into itself since \((\eta+\eta^2/R^2)/(2R)\le\eta/R\). Its Lipschitz constant is at most \(\eta/R^2<1\), and the limit has an absolutely continuous representative. Conjugation by \(S\) commutes with this construction. The graph \(u'=(P+Y)u\) is a space of solutions of (D2) and is invariant after the twisted transfer. All its multipliers have modulus greater than 1 by the pointwise lower bound \(P+Y\ge(R-\eta/R)I\). It therefore accounts for precisely the \(N\) outside multipliers. The determinant of this evolution has log modulus \(\int_0^\ell\operatorname{tr}(P+Y)\,dx\), by differentiation of the determinant. Hence
\[
            \Gamma_N(iR)=\operatorname{tr} P+\sum_j\overline{Y_{jj}},
            \quad 2 P_{jj}\overline{Y_{jj}}=-\overline{(Y^2)_{jj}} .
\]
Here diagonal entries are periodic. This proves the first bound and the asserted equality for \(n=N\), and gives the slope in (D4).

For the partial sums, put \(T=P+Y-RI\). It is \(O(1/R)\) uniformly and satisfies \(T'=B+X-2RT-T^2\). Integrate this equation and expand the evolution for \(u'=(RI+T)u\) by its integral equation. On the graph the twisted monodromy in the initial \(u\) coordinates is
\[
          e^{R\ell} S^*\left(I+\frac{\ell}{2R}(B+\overline X)+O(R^{-2})\right).
\]
The constants may depend on the fixed length and matrix size in this limit. For a diagonal unitary \(D\) and Hermitian \(A\), the log moduli of eigenvalues of \(D(I+tA+O(t^2))\), divided by \(t\to0^+\), converge as a multiset to the eigenvalues of \(A\) compressed separately to equal-eigenvalue blocks of \(D\). In detail, the eigenvalues are within \(O(t)\) of those of \(D\) by its diagonal resolvent bound, with counts preserved for small \(t\). Near an eigenvalue \(\zeta\) of multiplicity \(d\), substitute \(\zeta(1+t z)\) into the characteristic polynomial, dividing by \((\zeta t)^d\). The leading determinant is a nonzero constant times \(\det(zI-A_{\zeta})\) by block expansion, where \(A_\zeta\) denotes that compression. Comparing the polynomial products along any convergent subsequence of the bounded scaled roots proves the multiset claim. The log moduli have the same first-order coefficients because the limiting roots are real.

The sum of the smallest \(n\) eigenvalues of this block-diagonal part of \(B+\overline X\) is at most the sum of its first \(n\) diagonal entries. Indeed for any rank-\(n\) orthogonal projection the trace against the matrix is a sum of its eigenvalues with weights in \([0,1]\) adding to \(n\). Those diagonal entries are \(b_j\) by (D1). This proves (D5).

### 1.3 Partial sum rule

Subtract the inequality in (D4) for \(m=N-n\) from the equality for \(N\) at \(iR\), multiply the excess over \(nR\) by \(R\), and use (D5). By nonnegativity on the real line and monotone convergence,
\[
             \int_{\mathbb R}\sum_{j=1}^n\gamma_j(k)\,dk
                      \le\frac\pi2\sum_{j=1}^n b_j .                    \tag{D6}
\]
For \(X=0\) this is an equality for every \(n\), since the growth rates are
\(y_j(k)=\sqrt{(b_j-k^2)_+}\), independently of the unitary twist. Use a superscript 0 for the corresponding sums \(\Gamma_m^0\). We also have
\[
             \int_{\mathbb R}\frac{\Gamma_N^0-\Gamma_N}{1+k^2}\,dk
               =\pi\big(\Gamma_N^0(i)-\Gamma_N(i)\big)\le\pi N\eta^2     \tag{D7}
\]
by (D4) and (D5).

## 2. Averaging the threshold [proved]

Take a threshold \(A\ge0\), \(n=\#\{j:b_j\le A\}\), \(m=N-n\). Write \(E=k^2\) for real \(k\). For \(E\ge A\) the first \(n\) unperturbed rates vanish. Therefore (D6) gives
\[
 \int_{E\ge A}\sum_{j=1}^n\gamma_j(k)\,dk
 \le \int_{E<A}(\Gamma_m-\Gamma_m^0)\,dk
           +\int_{E<A}(\Gamma_N^0-\Gamma_N)\,dk.                           \tag{D8}
\]
Integrate in \(A\) with probability density \((1+A)^{-2}\) on \([0,\infty)\). The left side gives the left of (D3). The last term on the right becomes (D7). These interchanges are legitimate by (D6) for the full sums.

### 2.1 Bounding the other term

For \(E<A\), write
\[
 c=\sqrt{A-E},\qquad w_j=\sqrt{\max\{\eta,|b_j-E|\}},\quad
 l_j=\frac12\left(w_j+\frac{b_j-E}{w_j}\right).
\]
We have \(0\le y_j\le l_j\le w_j\), with \(l_j=y_j\) unless \(|b_j-E|<\eta\). The Hermitian part of the first-order coefficient matrix in variables \((w^{1/2}u,w^{-1/2}u')\), with \(w=\operatorname{diag}w_j\), is
\[
 H=H_0+K,\qquad
 H_0=\begin{pmatrix}0&l\\l&0\end{pmatrix},\qquad
 K=\tfrac12\begin{pmatrix}0&w^{-1/2}X w^{-1/2}\\ w^{-1/2}X w^{-1/2}&0\end{pmatrix},
 \quad l=\operatorname{diag}l_j .
\]
The twist preserves this metric. Thus
\[
 \Gamma_m\le m c+\overline{\operatorname{tr}(H-c)_+},\qquad
 \Gamma_m^0=m c+\sum_j (y_j-c)_+ .                                        \tag{D9}
\]
For the inequality take the \(m\)-th exterior power of the evolution. Its coefficient is the sum of the actions of the original coefficient on one factor at a time. The Hermitian part is the same sum for \(H\), with top eigenvalue equal to the sum of the \(m\) largest eigenvalues of \(H\) by diagonalization. The derivative of the squared norm is bounded using that eigenvalue. Integration and the spectral radius bound give the claimed inequality, since each of the \(m\) largest eigenvalues contributes at most \(c\) plus its positive excess. The equality follows since \(b_j>A\) exactly when \(y_j>c\).

The difference on the right of (D9) is nonnegative. Indeed \(\operatorname{tr}(H-c)_+\) is the maximum of \(\operatorname{tr} Z(H-c)\) over orthogonal projections \(Z\). Take the positive projection of \(H_0-c\). Its pairing with \(K\) has zero average by (D1), since it is supported in separate two-coordinate blocks for each \(j\). Then use \(l_j\ge y_j\). This lets us bound the integral in \(A>E\) of that difference with density \((1+A)^{-2}\) by its integral with density 1. Using \(dA=2c\,dc\) gives
\[
                \tfrac13\overline{\operatorname{tr} H_+^3}
                        -\tfrac13\sum_j y_j^3 .                           \tag{D10}
\]

### 2.2 The cubic trace

Put \(f(x)=x_+^3/3\). By scalar Taylor expansion,
\[
 0\le f(y)-f(x)-f'(x)(y-x)\le (|x|+|y|)(y-x)^2 .
\]
Apply this to the eigenvalues of \(H_0,H\) in each pair of orthonormal eigenbases, multiplying by the squared inner products of those vectors. Summing gives
\[
 0\le\operatorname{tr}\big(f(H)-f(H_0)-f'(H_0)K\big)
     \le\operatorname{tr}((|H_0|+|H|)K^2).
\]
For the upper bound use that the difference of the paired eigenvalues times the inner product is the matrix element of \(K\). Since \(\|K\|\le\sqrt\eta/2\), we have
\[
      |H|\le\sqrt2\,(|H_0|+\|K\| I),\qquad
      |H_0|+|H|\le5\operatorname{diag}(w,w).
\]
Indeed \(H^2\le2(H_0^2+\|K\|^2 I)\) by squared norms. The square root is order preserving by the formula \(\sqrt x=(2/\pi)\int_0^\infty x/(x+t^2)\,dt\) and the reverse order of inverses of positive definite matrices (by congruence). Then use \(w_j\ge\sqrt\eta\). Consequently the upper bound is at most
\[
           5\operatorname{tr}(\operatorname{diag}(w,w)K^2)
            =\tfrac52\sum_{i,j}|X_{ij}|^2/w_j
            \le \tfrac52\eta^2\sum_j 1/w_j .
\]
The linear term has zero average as for (D9). All of (D10) vanishes for \(|k|\ge4\) except possibly the perturbed term \(\overline{\operatorname{tr}H_+^3}/3\). In integrating, restrict first to \(|k|\le4\). For \(|k|>4\), \(E>A\) or \(m=0\) whenever \(A>E\), so the original term \(\Gamma_m-\Gamma_m^0\) in (D8) for \(E<A\) is zero and needs no bound.

On \([-4,4]\) each integral of \(1/w_j\) is at most
\(\int_{-4}^4 |k^2-b_j|^{-1/2}dk\le\pi+2\log 8<8\), by the circular and hyperbolic substitutions and \(b_j\ge1\). Also
\[
       \tfrac13\int_{-4}^4(l_j^3-y_j^3)dk\le\tfrac43\eta^{5/2}
\]
since the exceptional set has length at most \(4\eta\) by rationalizing \(2(\sqrt{b_j+\eta}-\sqrt{b_j-\eta})\). Thus the averaged first term on the right of (D8) is at most \(22 N\eta^2\). Including (D7) proves (D3).

## 3. Distance to a periodic spectrum [proved]

Let \(d=2\) or \(3\), \(H=-\Delta+q\) in \(L^2(\mathbb R^d)\), with real measurable periodic \(q\), \(\|q\|_\infty\le\delta\le1/32\). Then
\[
      \int_{1/2}^{5/4} \operatorname{dist}(e,\sigma(H))\,de
                         \le 40000\cdot 25^{d-1}\delta^2 .                \tag{D11}
\]
This is for a fixed ordinary Schrödinger operator, with no spectral parameter in its potential.

### 3.1 Transverse restriction

Use \(d-1\) vectors of a basis of the period lattice to generate a lattice in their span. Take coordinates \((x,y)\in\mathbb R\oplus\mathbb R^{d-1}\) normal and parallel to that span. The last period vector has the form \((\ell,c)\) for \(\ell>0\), choosing the sign of the normal. Use transverse Fourier modes \(e^{ip\cdot y}\) on the transverse torus normalized by cell average, with \(p\) in its reciprocal lattice. Translation \(y\mapsto y-c\) acts by \(S_{pp}=e^{-ip\cdot c}\). Since \(q(x+\ell,y)=q(x,y-c)\), the matrix of multiplication by \(q\) transforms at \(x+\ell\) by conjugation with \(S\).

Keep transverse momenta \(|p|\le3\), giving \(N\) indices, and compress the operator to these modes. After adding 2, the compressed equation is (D2) with
\[
       b_p=2+|p|^2+\overline q,\qquad
       X=\text{compression of multiplication by }q-\overline q .
\]
Here \(\overline q\) is the full cell average. One can average first on the transverse torus and then in \(x\in[0,\ell]\), since the shear of the cell only translates the transverse sections. Thus (D1) holds with \(\eta=2\delta\). Order the momenta by length. Write \(n\) for the number with \(|p|\le1/4\), so
\[
                  n\ge1,\qquad N\le25^{d-1} n.
\]
Indeed take a maximal subset of the retained momenta with mutual distances greater than \(1/4\). Balls of radius \(1/8\) about its members are disjoint in a ball of radius \(3+1/8\). The balls of radius \(1/4\) cover the retained momenta, with at most \(n\) in any such ball by lattice translation.

For \(e\in[1/2,5/4]\), put \(k=\sqrt{2+e}\). The first \(n\) values of \(b_j\) are at most \(2+1/16+1/32<2.125\). Thus the corresponding weights in (D3) are at least
\[
                 1/3.125-1/3.5>1/30.
\]
The integrand of (D3) is even, and \(de=2k\,dk\le4\,dk\) on the positive interval in use. We get
\[
            \int_{1/2}^{5/4}\gamma_1(\sqrt{2+e})\,de
                        \le1800(N/n)\eta^2.                             \tag{D12}
\]

### 3.2 Returning to the full space

At each such \(e\) write \(g=\gamma_1(k)\). We claim
\[
                        \operatorname{dist}(e,\sigma(H))\le5g+\delta^2.  \tag{D13}
\]
For \(g>1\) this follows already by using free approximate eigenvectors, giving distance at most \(\delta\). For \(0\le g\le1\), choose a multiplier \(e^{-g\ell+i\theta}\) by the reciprocal conjugate property, and a nonzero vector solution \(u\) with that multiplier. Then \(f=e^{gx}u\) satisfies
\[
     f(x+\ell)=e^{i\theta} S f(x),\qquad
     (H_{\rm low}-e)f=g^2 f-2g f',
\]
where \(H_{\rm low}\) is the transverse compression without the shift by 2. The derivative has the same twisted boundary condition. Regard this as a function on one period cell with the phase \(e^{i\theta}\) across \((\ell,c)\), and invariant under the other generators. In cell-average norms the real part of the pairing with \(f'\) vanishes against \(f\). Integration by parts gives
\[
             \|f'\|^2\le(e+\delta+g^2)\|f\|^2,
             \qquad \|(H_{\rm low}-e)f\|\le5g\|f\|,
\]
since \(g^2+2g\sqrt{5/4+1/32+g^2}\le5g\). The transverse kinetic term is nonnegative.

For precision, the full cell operator with that phase uses the free diagonal on the Fourier modes
\[
             e^{ip\cdot y+i(2\pi j+\theta-p\cdot c)x/\ell},\quad j\in\mathbb Z,
\]
plus multiplication by \(q\), a bounded operator. These modes give the usual Fourier basis after multiplication by a linear phase and a linear coordinate change. On the omitted transverse modes the free diagonal is at least 9. Thus the complementary block of \(H-e\) has inverse of norm at most 1 by a convergent geometric series, with range in its diagonal domain. Extend \(f\) by the negative of this inverse applied to the high component of \(q f\). This makes the complementary residual zero, and adds at most \(\delta^2\|f\|\) to the low residual. The norm of the extended vector is at least \(\|f\|\).

For a vector in this cell domain the residual ratio is an upper bound for distance to the spectrum on the full space. First approximate the vector by finite Fourier sums in the diagonal graph norm. Multiply each quasiperiodic sum by a smooth compactly supported cutoff on an expanding scale. The averages of the squared norms of the function and of its residual converge after volume normalization to their cell averages times the same cutoff integral, by periodicity of the squared moduli. Terms from differentiated cutoffs vanish in the normalized norm. The full-space spectral bound and then graph-norm convergence give the claim. This proves (D13). Now (D12), \(\eta=2\delta\), and the estimate on \(N/n\) prove (D11).

## 4. The partially separated pencil [proved]

Suppose \(V(x,y)=v(x)+U(y)\) with real bounded measurable periodic summands in an orthogonal splitting into dimensions 1 and 2. Each one may be centered at the midpoint of its own essential range, putting
\[
 V=c+v_0(x)+U_0(y),\qquad |c|\le1,\quad
                        \|v_0\|_\infty+\|U_0\|_\infty\le1 .
\]
This follows since the variables are independent. Normalize the gap midpoint to 1 by dilation. For \(b\) the relative width and \(G=(1-\delta)b/2\), equation (S8) of SEPARABLE.md holds. Use the distance functions \(d_1,d_2\) of the operators
\[
              -\partial_x^2-\delta v_0(x),\qquad -\Delta_y-\delta U_0(y)
\]
and set \(F=1+\delta c\). Products of approximate eigenvectors and (S8) give
\[
                          G\le d_1(F-e)+d_2(e) .
\]
For \(0<\delta\le1/32\), integrate over \(1/2\le e\le3/4\). The second term integrates to at most \(10^6\delta^2\) by (D11). For the first add \(\delta\) to both energy and potential. The shifted potential lies in \([0,2\delta]\), and the shifted energy \(F-e+\delta\ge1/4\ge2\delta\). By (S2) that term integrates to at most \((\pi\sqrt{21}/16)4\delta^2<4\delta^2\). Consequently
\[
              \boxed{\quad b\le10^7\delta^2\qquad(0<\delta\le1/2).\quad} \tag{D14}
\]
For the larger contrasts the bound is immediate from \(b<2\). This rules out any exponent strictly below 2 for this entire class, which contains all the lower-bound constructions.

## 5. Audit

**Numerical.** Programs scripts/channel_sum.py and scripts/channel_pencil.py test the matrix transfer calculation on examples with three to five modes, including a repeated energy, twists and noncommuting Hermitian layers. They test the Poisson and partial sum bounds, negative-energy asymptotics, the integrated threshold estimate, the cubic trace bound and the matrix square-root comparison, the twisted Riccati equation, the high-mode extension and the final constants. See the matching .out files. The truncated quadratures of the full mass identity have errors of a few parts per million. They are checks, with no rigorous error bound claimed for the quadrature. In particular the threshold comparison uses \(b_j<2.125\) for the selected inner disk. Using only \(b_j\le2.25\) would not give the constant \(1/30\).

**Dependencies [proved as used].** Spectral theorem uses are as in NOTES.md. The transfer step uses the elementary harmonic argument of SEPARABLE.md §1.1 and the submean and matrix calculations here. The use of an exponential factor on a multiplier solution is the idea from attempt-B Appendix A.1 Lemma R used also in SEPARABLE.md. No trace formula for a matrix Hill operator, regularity theorem for Lyapunov exponents, or assertion identifying the spectrum with a union of fibers is assumed.

**Limits [heuristic].** The estimate (D11) integrates in physical energy with a fixed potential. The single separation makes that an available independent variable at the midpoint of a pencil gap. A general three-dimensional medium need not have such a separation, so (D11) does not by itself give a quadratic bound for the unrestricted pencil.
