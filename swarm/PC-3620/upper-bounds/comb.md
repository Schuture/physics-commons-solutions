# Nearly square scalar gaps from a periodic approximation to a finite-gap flow

**Proved.** In both scalar dimensions there are smooth separable periodic media with
\[
 W_d(\delta)\ \ge\ 2^{-22}\frac{\delta^2}{\ln(2/\delta)},
         \qquad 0<\delta\le1/2,\qquad d=2,3 .                    \tag{B1}
\]
The cell side is at most \((2^{19}\delta^{-2}\ln(2/\delta))^{12}\) in midgap wavelengths here, improved to \(2^{74}\delta^{-2}\ln(2/\delta)\) in [periods.md](periods.md) by an alternative to §§4–5. This shows that a uniform upper power *greater* than 2 is impossible for the scalar problems. Together with [the separable upper bound](separable.md), it locates the best power for separable potentials at 2. It does not refute an upper bound of order \(\delta^2\), nor does it give the guessed larger 2D width of order \(\delta^{4/3}\).

Here and below a period cell is allowed to be nonprimitive. The construction starts with \(N\) one-dimensional gaps in prescribed positions, covering three quarters of every interval of a fine grid. The trace formula alone gives a bound of order one on the potential. We prove concentration about zero at a random point in angle coordinates. To keep the bound on **all** of the real line, round the velocities in linear angle coordinates to a common polynomial period. The potential with rounded velocities is locally close enough to an exact one to preserve most of each gap. The proof of this last fact uses a localized approximate eigenvector, so the linear flow needs to be accurate only over a length of order \(N\). This is the reason the method can avoid an arbitrarily long recurrence time.

All statements in §§1–6 are **proved**. The calculations are independent of the uniform upper bounds. The operator conventions are those of [NOTES.md](NOTES.md).

## 1. The exact auxiliary potentials

Take an odd integer \(N\ge2^{16}\), \(h=2/N\), \(g_0=3h/4\). For \(j=1,\ldots,N\) let
\[
 c_j=(j-1/2)h,\quad l_j=c_j-g_0/2,\quad u_j=c_j+g_0/2,\qquad
 \mu_j=c_j+(g_0/2)\cos\phi_j .
\]
Thus the intervals \([l_j,u_j]\) in \((0,2)\) are disjoint. The angles \(\phi_j\) are taken modulo \(2\pi\). Define
\[
 \begin{split}
  a_j(y)&=\sqrt y\prod_{k\ne j}\sqrt{(y-l_k)(y-u_k)}
                     \qquad (l_j\le y\le u_j),\\
  \Psi_j(\phi)&=\frac{2a_j(\mu_j)}{\prod_{k\ne j}|\mu_j-\mu_k|},
   \qquad W(\phi)=-g_0\sum_j\cos\phi_j .
 \end{split}                                                      \tag{B2}
\]
For any solution \(\phi(x)\) of \(\phi'=\Psi(\phi)\), put \(W_0(x)=W(\phi(x))\). We give explicit global solutions in §2. The equation has a smooth vector field on the torus, and all derivatives of each \(W_0\) are bounded, with bounds allowed to depend on \(N\). We claim
\[
  \sigma(-\partial_x^2+W_0)
       \ \subset\ \mathcal E=[0,\infty)\setminus
                        \bigcup_{j=1}^N(l_j,u_j).                  \tag{B3}
\]
We give details, including an algebraic proof of the spectral exclusion.

With derivatives in \(x\), write
\[
 R(z)=z\prod_j(z-l_j)(z-u_j),\qquad F(z,x)=\prod_j(z-\mu_j(x)).
\]
From (B2), \(F_x(\mu_j,x)^2/4=-R(\mu_j)\). Indeed
\((\mu_j-l_j)(u_j-\mu_j)=g_0^2\sin^2\phi_j/4\).
Consequently \(R+F_x^2/4=FQ\) with \(Q\) monic in \(z\) of degree \(N+1\) and smooth in \(x\). Differentiating gives
\(F_x(F_{xx}/2-Q)=FQ_x\).
Except at isolated points all \(F_x(\mu_j,x)\) are nonzero, since the angles have strictly positive speeds. Thus \(F\) divides \(F_{xx}/2-Q\) there. Comparing the two leading coefficients and using continuity gives
\[
 R=\tfrac12 F F_{xx}-\tfrac14 F_x^2+(z-W_0)F^2,\qquad
 W_0=\sum_j(l_j+u_j-2\mu_j).                                    \tag{B4}
\]

Write \(H=-\partial_x^2+W_0\), \(F=\sum_{b=0}^N f_b(x)z^b\), and form the differential expression
\[
                    A=\sum_{b=0}^N (f_b\partial_x-f_b'/2)H^b .
\]
On any local solution \(H\psi=z\psi\), \(A\psi=F\psi'-F_x\psi/2\) is again a solution. Indeed differentiating (B4) gives \(F_{xxx}/2+2(z-W_0)F_x-W_0'F=0\), which verifies the assertion after two differentiations of \(A\psi\). Applying the same formula once more gives
\[
       A^2\psi=\big(F^2(W_0-z)-F F_{xx}/2+F_x^2/4\big)\psi=-R(z)\psi .
\]
This implies the identity of differential expressions \(A^2=-R(H)\). To see it, write the difference as a sum \(\sum_b (a_b\partial_x+b_b)H^b\) by eliminating successive highest orders. At any point local solutions can have arbitrary two initial data, by the convergent iteration of the two-component integral equation with continuous coefficients on a compact interval. Hence the two polynomials in \(z\) from those coefficients vanish identically at every point.

The formal adjoint \(A^*\) has opposite leading coefficient, since \(A\) has order \(2N+1\) and real constant leading coefficient. Its square is also \(-R(H)\). If \(D=A+A^*\) were nonzero, \(A D-D A^*=A^2-(A^*)^2=0\) would have nonzero top coefficient, twice the product of the leading coefficients of \(A,D\). Therefore \(D=0\) and \(R(H)=A^* A\) on compactly supported smooth functions.

For clarity, the form inequality \(R(H)\ge0\) on these tests suffices. The maximal \(H\) has domain \(H^2(\mathbb R)\) by bounded perturbation. For integer \(m\ge1\), \(D(H^m)=H^{2m}(\mathbb R)\). Induct using membership of \(Hf\) and \(f\) in \(H^{2m-2}\), the identity \(-f''=Hf-W_0 f\) and the bounded derivatives of \(W_0\). Compactly supported smooth functions approximate in these Sobolev norms by cutoff and mollification, hence also in the graph norm of \(R(H)\). If the spectrum met the open set \(R<0\), a bounded closed subinterval of it with nonzero spectral projection would supply a vector in this domain with negative expectation, a contradiction. The set \(R\ge0\) is precisely \(\mathcal E\), proving (B3).

## 2. Linear angles and a polynomial derivative bound

For \(m(y)=(1,y,\ldots,y^{N-1})^T\), let \(Q_j\) here denote the column
\[
 Q_j(s)=(-1)^{N-j}\,m(c_j+(g_0/2)\cos s)/a_j(c_j+(g_0/2)\cos s).
\]
Let \(Q(\phi)\) consist of these columns \(Q_j(\phi_j)\), and let \(T\) have the columns obtained by averaging each over its circle with normalized measure. The determinant of \(Q\) has constant nonzero sign by the Vandermonde formula and the ordering of the intervals. Indeed the determinant of the monomial columns is alternating, with factors \(y_k-y_j\) for \(j<k\), and comparison of degrees and the term \(\prod y_j^{j-1}\) gives the formula. The same sign holds after averaging each column independently, including averaging over a subinterval, by multilinearity.

Define a change of coordinates on the lift \(\mathbb R^N\) of the torus by
\[
             \alpha=\mathcal A(\phi)
                   =T^{-1}\sum_{j=1}^N\int_0^{\phi_j}Q_j(s)\,ds .
                                                                    \tag{B5}
\]
Its derivative is \(T^{-1}Q(\phi)\). The difference at two points is this matrix with each column of \(Q\) replaced by its interval average, applied to the difference of the points, with the point value for a degenerate interval. Hence the map is injective. It commutes with shifts by \(2\pi\) in any coordinate, so its difference from the identity is bounded. Its image is closed by this bound and open by invertibility of its derivative, hence the entire space. For the local inverse fact here one can subtract the linearization at the point and apply contraction iteration on a sufficiently small closed ball, since the remainder after applying the inverse derivative has Lipschitz constant less than \(1/2\) there. The derivative of the inverse follows by taking differences, and higher smoothness follows by differentiating it. Thus \(\mathcal A\) is a smooth change of coordinates also on the torus.

The equation in (B2) becomes \(\alpha'=\omega=2T^{-1}{\bf e}_N\), with \({\bf e}_N\) the last coordinate vector. Indeed
\[
       Q(\phi)\Psi(\phi)=2\sum_j
             \frac{m(\mu_j)}{\prod_{k\ne j}(\mu_j-\mu_k)}
                          =2{\bf e}_N .
\]
The last equality follows by interpolating each monomial of degree \(\le N-1\) on the distinct \(\mu_j\)'s and reading off its top coefficient. This gives global exact solutions for all initial angles by inverting the straight lines.

Here are the bounds in the maximum norm which will allow us to round the velocity. Write \(\mathscr W=W\circ\mathcal A^{-1}\). Then
\[
 \|\Psi\|_\infty\le24N^2,\quad
 \|(D\mathcal A)^{-1}\|_{\infty\to\infty}\le2^{10}N^6,\quad
               \operatorname{Lip}_\infty\mathscr W\le2^{11}N^6 . \tag{B6}
\]
For \(y\) in interval \(j\) and \(\mu_k\) in a different interval \(k\), with \(m'=|j-k|\),
\[
 \frac{\sqrt{(y-l_k)(y-u_k)}}{|y-\mu_k|}
 \quad\text{and its reciprocal are at most}\quad
 \sqrt{\frac{m'+3/4}{m'-3/4}}\le\exp(1/m').
\]
Indeed the ratio of the farther to nearer endpoint distances is at most \(m'/(m'-3/4)\), which suffices. For the last bound use the positive series of \(\operatorname{arctanh}(s)\) on \([0,3/4]\) and \(\operatorname{arctanh}(3/4)<1\). Either product over the other intervals is therefore at most \(\exp(2+2\ln N)<8N^2\). This gives the first estimate in (B6).

The \(jk\) entry of \(Q(\phi)^{-1}Q(\vartheta)\), in modulus, with \(y=c_k+(g_0/2)\cos\vartheta_k\), equals
\[
       \frac{a_j(\mu_j)}{a_k(y)}
          \prod_{l\ne j}\frac{|y-\mu_l|}{|\mu_j-\mu_l|}.
\]
This is the same monomial interpolation formula. The two products just bounded, one at \(\mu_j\), one at \(y\) with reciprocal ratios, account for everything except \(\sqrt{\mu_j/y}\le\sqrt{8N}\) and, if \(j\ne k\), the factor \(|y-\mu_k|/|y-\mu_j|\le3\). The entry is thus at most \(2^{10}N^5\). Average over \(\vartheta\) and sum a row to get the middle bound of (B6) since the inverse derivative is \(Q(\phi)^{-1}T\). The last bound follows since \(N g_0=3/2\).

## 3. Concentration of the potential under uniform linear angles

Let \(\alpha\) be uniform on the torus, and put \(\phi=\mathcal A^{-1}(\alpha)\). We prove for \(a>0\)
\[
       \mathbb P\{|\mathscr W(\alpha)|\ge a\}
                  \le16N\exp(-Na^2/72).                          \tag{B7}
\]
By change of variables the density of \(\phi\) relative to product uniform measure is proportional to
\[
              \prod_j \mu_j^{-1/2}\ \rho(\phi),\qquad
 \rho(\phi)=
   \prod_{j<k}(\mu_k-\mu_j)
   \prod_j\prod_{k\ne j}\big((\mu_j-l_k)(\mu_j-u_k)\big)^{-1/2}.    \tag{B8}
\]
This follows by the determinant of \(T^{-1}Q\). Under the probability with density proportional to \(\rho\) alone, \(W\) has mean zero. The transformation \(\phi_j\mapsto\pi-\phi_{N+1-j}\) replaces \(\mu_j\) by \(2-\mu_{N+1-j}\), preserving \(\rho\) and negating \(W\). The omitted product has max-to-min ratio at most
\[
       \sqrt7\prod_{j=1}^{N-1}\left(1+\frac{3/4}{j+1/8}\right)^{1/2}
             \le \sqrt7\exp\big((3/8)(1+\ln N)\big)\le8N .
\]
Thus it suffices to prove the two-sided tail estimate \(2\exp(-Na^2/72)\) under \(\rho\).

Here is the dependence estimate needed for doing so. All conditional densities with specified coordinates fixed are positive and continuous. Consider the law of one coordinate \(i\) with all others fixed. On changing just coordinate \(j\ne i\), its total variation distance from the original law is at most
\[
       C_{ij}=\tfrac14\log\frac{m'^2}{m'^2-(3/4)^2},\qquad
                         m'=|i-j|,\qquad C_{ii}=0.
\]
In fact the only varying nonconstant factor in this conditional density before normalization is \(|\mu_i-\mu_j|\). The log of the ratio between the two choices has oscillation at most four times \(C_{ij}\), by taking the two most separated choices of \(\mu_j\) and the two endpoints for \(\mu_i\). This follows directly from monotonicity of the ratio of the two affine functions. Interpolate the densities by multiplying the initial one by the exponential of \(s\) times this log ratio and renormalizing, \(0\le s\le1\). The derivative of the probability of any event is its indicator's covariance with the log ratio, bounded by one quarter of the oscillation by Cauchy–Schwarz. Here a real variable in an interval of length \(b\) has variance at most \(b^2/4\) by comparison with the midpoint. This proves the distance bound. The matrix \(C\) is symmetric and the row and column sums are at most \(3/4\), since
\[
 \tfrac12\left(\log(16/7)
   +\frac{(3/4)^2}{1-(3/4)^2/4}\sum_{m'\ge2}\frac1{(m')^2}\right)<3/4,
\]
using \(\log(16/7)<.84\) and the series bounded by \(1/4+\int_2^\infty x^{-2}dx\).

Expose coordinates in order. Holding the first \(i-1\) fixed, the conditional expectation of \(W\) after observing coordinate \(i\) has range at most \(12/N\). To verify this, compare the two conditional laws on the \(b=N-i\) remaining coordinates for two choices of coordinate \(i\). For \(b>0\) start with an independent sample from each law. At each step select the same uniformly random remaining coordinate \(j\), and resample each of its two values conditionally on all the others in its own sample. Couple these updates so that the probability of disagreement is the total variation distance. Indeed sample the common minimum density with its total mass as probability, otherwise use the two residual densities normalized. This procedure keeps each marginal law unchanged by conditional integration. For a given pair of old samples the update probability of disagreement at \(j\) is at most
\(C_{ji}+\sum_{k>i} C_{jk}{\bf1}_{\phi_k\ne\widetilde\phi_k}\)
by changing coordinates successively. Thus the expected number \(D\) of disagreements among remaining coordinates satisfies
\[
        D_{\rm new}\le(1-1/(4b))D+3/(4b).
\]
Its limsup is at most 3. The two expectations of \(W\) differ by at most \(2g_0(1+D)\) at each step, since the exposed coordinate may also differ. This proves the claimed range \(8g_0=12/N\). For \(b=0\) it is immediate.

Write \(W\) as the sum of the successive increments in conditional expectation, starting at its mean zero. Each increment conditional on its past is centered and lies in an interval of length at most \(12/N\). For such a centered \(Y\) with range length \(b'\),
\(\mathbb E\exp(sY)\le\exp(s^2(b')^2/8)\). Indeed the second derivative of the log expectation is the variance under exponential weighting, at most \((b')^2/4\). By iteration the moment bound for \(W\) is \(\exp(18s^2/N)\). Applying it to each sign at \(s=aN/36\) gives the desired bound, hence (B7).

## 4. Rounding the flow

Set \(P=N^{12}\). Round each component of \(\omega\) to the nearest multiple of \(2\pi/P\), writing \(\widetilde\omega\) for the result. Define the smooth \(P\)-periodic function
\[
                U(x)=\mathscr W(\alpha_0+x\widetilde\omega).
\]
Uniformly in \(\alpha_0\), its derivative is bounded by \(64N^2\) since the exact velocity differentiates \(\mathscr W\) to a quantity bounded by \(N g_0\cdot24N^2\) and the error is at most \(2^{11}N^6\pi/P\) by (B6).

Choose \(\alpha_0\) uniformly. At each of the \(N^{16}\) points of spacing \(N^{-4}\) in the period, the linear angle vector is uniform. By (B7) the probability that any of the values exceeds \(40\sqrt{\ln N/N}\) in modulus is at most
\[
                  16N^{17}\exp(-(1600/72)\ln N)<1.
\]
No independence between the sampled points is needed. The derivative bound interpolates from them with error at most \(64N^{-2}\), so we can fix \(\alpha_0\) giving
\[
                    \|U\|_\infty\le 41\sqrt{\ln N/N}.             \tag{B9}
\]

At every \(y\) the exact flow \(W_y(x)=\mathscr W(\alpha_0+y\widetilde\omega+(x-y)\omega)\) has (B3). With \(L=2^{16}N\),
\[
    \sup_{|x-y|\le L}|U(x)-W_y(x)|
        \le 2^{11} N^6\pi L/P\le h/128 .                        \tag{B10}
\]
In particular, the construction never requires the exact flow to keep \(W_y\) small on the full line.

## 5. Persistence of the gaps

Assume the right side of (B9) is at most one. For \(E\le 3/2\) in \(\sigma(-\partial_x^2+U)\) take unit vectors \(v\) with residual \(r=(-\partial_x^2+U-E)v\) arbitrarily small. These follow from spectral projections in neighborhoods of \(E\). Then \(\|v'\|\le2\) by taking the inner product with \(v\). Set \(\chi(s)=(1-s^2)_+^2,\ \chi_y(x)=\chi((x-y)/L)\). This cutoff is \(C^1\) with bounded weak second derivative, \(\|\chi'\|_2\le4\|\chi\|_2,\ \|\chi''\|_2\le8\|\chi\|_2\) by polynomial integration. In the joint \(L^2(dx\,dy)\) norm the product rule and (B10) give
\[
  \frac{\|(-\partial_x^2+W_y-E)(\chi_y v)\|_{x,y}}
       {\|\chi_y v\|_{x,y}}
      \le \|r\|+\frac{16}{L}+\frac{8}{L^2}+\frac h{128}.
\]
Indeed the denominator is \(\sqrt L\|\chi\|_2\), and the two commutator terms are \(-2(\partial_x\chi_y)v'\) and \(-(\partial_x^2\chi_y)v\). By (B3) the left side is at least \(\operatorname{dist}(E,\mathcal E)\), since the inequality holds before integrating over \(y\). Letting the residual tend to zero gives distance at most \(h/64\). The part of \(\mathcal E\) below 2 lies within \(h/8\) of \(h\mathbb Z\). We conclude
\[
     E\le3/2,\quad E\in\sigma(-\partial_x^2+U)
             \quad\Longrightarrow\quad
                 \operatorname{dist}(E,h\mathbb Z)\le9h/64 .     \tag{B11}
\]

## 6. Sums and the original mass problem

Take \(N\) to be the first odd integer at least \(2^{18}\delta^{-2}\ln(2/\delta)\). Then \(N\ge2^{16}\), \(N\le2^{19}\delta^{-2}\ln(2/\delta)\) and \(\ln N\le14\ln(2/\delta)\), using \(\ln(2/\delta)\ge\ln 4\). Consequently \(3\cdot41\sqrt{\ln N/N}\le\delta\). Put
\[
                V(x)=-\delta^{-1}\sum_{j=1}^d U(x_j).
\]
This has \(|V|\le1\) and periods \(P\) in each axis. At \(\lambda=1\), \(H=-\Delta-1-\delta V\) is the sum of the \(d\) copies of \(-\partial_x^2+U\) in distinct variables, minus one. A sum of \(d\) spectral points of the one-dimensional operator differs from 1 by at least \(5h/64\). Indeed if one point exceeds \(3/2\), the others are at least \(-\delta/3\), and the sum exceeds \(1+1/6\). Otherwise the sum is within \(27h/64\) of \(h\mathbb Z\) by (B11), while 1 has distance \(h/2\) to this grid by oddness of \(N\).

Here is a direct justification for using sums of spectral points. For each factor take finitely many disjoint spectral windows partitioning \([-K,K]\) up to endpoint conventions, of length at most \(\varepsilon\). Their tensor-product projections are orthogonal and preserve the full domain, commuting with the sum. To check this last assertion first use finite sums of products of \(H^2\) functions, then take graph limits. The product span is a core since the full domain is \(H^2\) and one can truncate its Fourier transform to a box and approximate by step functions on rectangles there. On each nonzero product projection the sum differs in norm by at most \(d\varepsilon\) from a sum of spectral points, one from the closure of each window. Thus \(\|Hv\|\ge(5h/64-d\varepsilon)\|v\|\) on the direct sum of these projections. First let \(\varepsilon\) tend to zero with \(K\) fixed covering the same interval, then let \(K\) grow. The sum projection tends strongly to the identity by spectral calculus on each factor and density of finite tensor sums. This proves
\(\operatorname{dist}(0,\sigma(H))\ge5h/64\).

With \(M=1+\delta V\), \(H-(\lambda-1)M\) is invertible for \(|\lambda-1|<s=(5h/64)/(1+\delta)\), by the geometric series. By the mass conjugation in (1) this interval misses the spectrum in the question. It lies in a genuine bounded gap with positive lower endpoint. Indeed \(0\) is in the spectrum by trials at arbitrarily small free momentum with the mass conjugation, and is nonisolated because the kernel is zero by the Fourier multiplier formula. There are therefore positive spectral points below the excluded interval. To bound the upper endpoint, the same calculation in (B9) gives
\[
    \|\delta V\|_\infty\le (3\cdot41\sqrt{14}/512)\delta<.9\delta\le .45.
\]
On vectors \(M^{1/2}v\) with \(\|v\|=1\) and Fourier support of \(v\) approaching \(|\xi|^2=6\), the conjugated operator \(M^{-1/2}(-\Delta)M^{-1/2}\) has residual at 6 divided by input norm at most \(6\cdot.45/.55+o(1)\). This is less than 5 for a suitable trial, so there is a spectral point in \((1,11)\). Thus the containing gap has midpoint \(\lambda_c\le6\), giving cell side \(P\sqrt{\lambda_c}/(2\pi)\le P\) in the units of the question.

The relative width of the containing gap is at least \(2s\), by monotonicity in the two endpoints. Since \(2s\ge5h/48>h/16\), this proves (B1).

## 7. Checks, sources and limits

**Numerical.** See check_comb.py with its text output. I tested (B2)–(B6) for small numbers of gaps, including the differential square on a basis of solutions, the determinant and inverse interpolation formulas, the flow and rounding, and the change of basis to Chebyshev polynomials. Discrete approximations to (B8) test the conditional variation, martingale range and exponential moment. The remaining tests include interpolation, cutoff norms, the Minkowski-sum margin and the constants on the logarithmic range of contrasts. In check_comb_bands.py I also integrated rounded three- and five-gap flows and computed Bloch compressions at nine phases. These use much shorter periods and much larger amplitudes than the existence proof. The observed normalized deviations in (B11) were 0.12746 and 0.13184. The examples illustrate the method and are not gap certificates.

**Proved here / seed use.** I used attempt B, Lemma F, for the idea of prescribing gaps and the formulas (B2), (B4), rederived above. The exclusion by a skew differential expression, the derivative bound for the linearized flow, the concentration argument, the rounding and the equally spaced construction are proved here. I use none of the existence or width conclusions of the seed. Beyond the basic operator results in NOTES.md §6 the proof uses elementary integration, calculus, probability and linear algebra with the estimates supplied above.

**Heuristic / limitations.** A random phase in the exact unrounded flow need not yield a bounded-by-contrast sample on an entire orbit. The union bound on a polynomial-length rounded orbit costs a logarithm in (B1). The construction is scalar. The magnetic operator with scalar dielectric has no corresponding separation into these independent coordinate operators in this proof.
