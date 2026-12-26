# Width limits for separation and comparison with polarization rotations

**Proved by hand.** The first result bounds the distance from 1 to the sum of three periodic spectra. In the scalar additive case it is at most a constant times the squared potential size. In the first-order factorization used for Maxwell, a distance \(d\) forces power of order \(d\) at oblique axial reflections, up to a fourth-order error. The second result deals with reproducing this exclusion by electric media. It gives \(d\le10^{60}\eta^4\) if the two low-frequency Schur complements match to within \(d\) in operator norm after a change of variables within \(\eta\) of a momentumwise unitary preserving the free operator, and the anisotropic part of the electric perturbation is at most \(\eta^2\). The first-order profiles and the full electric perturbation must be bounded by \(\eta\). This obstruction allows the changes of variables to depend arbitrarily on the fiber, with no smoothness in momentum. In these specific strategies, the lower bounds in [NOTES.md](NOTES.md) are thus sharp in power up to the iterated logarithm of [FLATTEN.md](FLATTEN.md).

This is **not a general upper bound for Maxwell gaps**. In particular the comparison with a separated system specified here is a significant hypothesis. The scalar upper bound also has a separation hypothesis. All claims through §4 are **proved**, with numerical checks listed separately. This is a supplement. The main construction does not depend on it. I use the background on operators and min–max specified in §1 of `NOTES.md`, elementary complex analysis, Fourier series and ODEs. I give the one-dimensional integral and perturbation arguments here. Throughout, \(\langle\cdot\rangle\) denotes period average, and Fourier coefficients and Fourier bases use mean normalization.

## 1. Two estimates for sums of spectra [proved]

Let \(\sigma_j\) denote the union of the cell spectra over all quasi-periodic multipliers of modulus one in direction \(j\). Periods are arbitrary and can differ. Put
\[
 d=\operatorname{dist}(1,\sigma_1+\sigma_2+\sigma_3).
\]
All coefficients in this supplement can be taken real smooth periodic. The scalar and first-order estimates below are for \(0<\eta\le10^{-4}\).

**Scalar estimate.** For \(\sigma_j\) of \(-\partial_j^2+V_j(x_j)\), \(|V_j|\le\eta\),
\[
                             d\le10^4\eta^2.                         \tag{O1}
\]
For example, a scalar dielectric with density \(1-\sum_j V_j\), with a gap centered at 1, has relative width at most \(4\cdot10^4\eta^2\). Indeed, at parameter 1 the unweighted spectral distance is \(d\). A fiber eigenfunction with eigenvalue of modulus close to \(d\) for this unweighted difference is a trial vector for the weighted spectral distance with residual ratio at most \(d/(1-3\eta)\) in the limit, by dividing by the density. Use the eigenbasis and the full-spectrum interpretation from §9.1 of the notes.

**First-order estimate.** For \(\sigma_j\) of \(D_j^*D_j\), \(D_j=\partial_j-w_j(x_j)\), \(|w_j|\le\eta\), we have
\[
 d\le 10^7\eta^4+
        1000\max_{j=1,2,3}\sum_{.4\le g\le.8}|\widehat{w_j}(g)|^2 .   \tag{O2}
\]
Here \(g\) ranges over reciprocal frequencies in the axial variable. The profiles may differ from each other and need no particular spacing of their spectral bands. For example, in the main construction each of the three profiles is the same, \(d\ge q/25\), and \(\eta=10^5\sqrt q\,B^{3/2}\) makes \(10^7\eta^4<10^{-80}q\) for \(N\ge10^{140}\). Thus (O2) implies
\[
             \sum_{.4\le g\le.8}|\widehat{w'_0}(g)|^2>4\cdot10^{-6}q ,
\]
strengthening (P1) of [POLARIZATION.md](POLARIZATION.md). That file gives an independent proof of a weaker constant and discusses the mismatch of the two reflection amplitudes.

### 1.1 A one-dimensional integral

First consider a single direction. In the scalar case shift the potential to \(W=V+\eta\ge0\). In the first-order case use \(W=w'+w^2\). In either case \(-\partial_x^2+W\) is nonnegative in every fiber. For \(\operatorname{Im}k>0\), its real-space equation at squared momentum \(k^2\) has transfer over a period \(L\) of determinant one with no eigenvalue on the unit circle. Indeed \(k^2\notin[0,\infty)\). The eigenvalue \(\mu\) of modulus \(<1\) is nonzero and analytic by simplicity. Set
\[
 U(k)=-L^{-1}\log|\mu(k)|,\qquad v(u)=U(u+\mathrm i0).
\]
The positive harmonic function \(U\) extends continuously to the closed half-plane by the quadratic equation for the multipliers. The boundary function \(v\) is nonnegative, even and zero exactly on allowed momenta. For real \(u\) it is \(L^{-1}\operatorname{arcosh}\max(1,|\operatorname{tr}M(u)|/2)\) in terms of the monodromy matrix \(M\).

For growth bounds in the first-order case use
\[
 f'=w f+\mathrm i k g,\qquad g'=-w g+\mathrm i k f,
\]
equivalent at \(k\ne0\) since \(g=D f/(\mathrm i k)\). With \(A=(f+g)/2,\ B=(f-g)/2\) this becomes
\[
       A'=\mathrm i k A+w B,\qquad B'=-\mathrm i k B+w A.             \tag{O3}
\]
Thus \(U\le\operatorname{Im}k+\eta\) by bounding the growth of the squared norm of the pair. In the scalar case use \(g=f'/(\mathrm i k)\). The analogous matrix differs from the diagonal free one by a matrix of norm \(\le2\eta/|k|\), by the same unitary change up to scaling. Hence \(v\) is bounded and \(U\) has at most linear growth in both cases.

The half-plane representation is
\[
 U(k)=\operatorname{Im}k+
   \frac1\pi\int_{\mathbb R}\frac{\operatorname{Im}k}{|u-k|^2}\,v(u)\,du . \tag{O4}
\]
To see this, subtract the integral, a bounded harmonic function with boundary data \(v\) by the approximate identity formula. The remaining harmonic function has zero boundary values. It extends harmonically by odd reflection (locally use the disk Poisson formula on odd boundary data and uniqueness in the half-disk). An entire harmonic function of at most linear growth is affine, by differentiating the disk Poisson formula twice with radius tending to infinity. Thus the remainder is a constant times \(\operatorname{Im}k\). The constant is 1 by the large \(s\) formulas at \(k=\mathrm i s\) just below.

In the scalar case for large real \(s\) solve
\[
 b=R_s(W-b^2),\qquad R_s=(\partial_x+2s)^{-1}.
\]
Here \(R_s\) is convolution with \({\bf1}_{x>0}e^{-2s x}\) on the periodic extension, of operator norm at most \(1/(2\operatorname{Re}s)\) on bounded functions for \(\operatorname{Re}s>0\). For large positive \(s\) this is a contraction for \(b\) on the ball of sup radius \(\|W\|_\infty/s\), by direct substitution. A function with logarithmic derivative \(s+b\) gives a growing solution by differentiation. Consequently \(U(\mathrm i s)=s+\langle b\rangle\), and
\[
 2s\langle b\rangle=\langle W\rangle-\langle b^2\rangle,\qquad
                        2s b\to W
\]
uniformly by the approximate identity \(2sR_s\).

For (O3), put \(k=\mathrm i s\) and solve for the ratio \(r=A/B\),
\[
                 r=R_s\big(w(1-r^2)\big).
\]
If \(a=\operatorname{Re}s>2\eta\), this preserves the sup ball of radius \(\eta/a\) and is a contraction of factor at most \(\eta^2/a^2\). Iterating from zero gives a solution analytic in that half-plane by locally uniform convergence. The pair with \(B'/B=s+wr\), \(A=rB\) is a solution. In particular for real \(s>2\eta\),
\[
 U(\mathrm i s)=s+\langle wr\rangle,\qquad
                          2s r\to w
\]
uniformly as \(s\to+\infty\).

Using (O4) at \(\mathrm i s\) and monotone convergence of \(s^2/(s^2+u^2)\) we obtain
\[
 \begin{array}{ll}
 \displaystyle\int v=\tfrac\pi2\langle W\rangle,\qquad
 \displaystyle\int u^2v(u)\,du=\tfrac\pi8\langle W^2\rangle
                     &\text{(scalar)},\\[2mm]
 \displaystyle\int v=\tfrac\pi2\langle w^2\rangle &\text{(first order)} .
 \end{array}                                                        \tag{O5}
\]
For the second moment in the first line, after using the mass identity subtract the expressions for \(2s\langle b\rangle\) above and in (O4). This gives \(\langle b^2\rangle=(2/\pi)\int u^2v(u)/(s^2+u^2)\,du\). Multiply by \(s^2\) and take the limit.

### 1.2 What a missing sum forces

If \((l,r)\) is any open interval of missing real momenta then
\[
                    v(u)\ge\sqrt{(u-l)(r-u)}\qquad(l<u<r).            \tag{O6}
\]
Compare (O4) with the same formula for \(\operatorname{Im}\sqrt{(k-l)(k-r)}\), taking the root asymptotic to \(k\), whose boundary value is the semicircle inside and zero elsewhere. At any interior point of the interval, the normal derivatives of the two harmonic functions vanish. For \(U\) this follows because the small multiplier is simple, nonzero and real on that real interval, with real logarithmic derivative there. For the root it follows since the real part is constant on the interval. If the difference of boundary values \(F\) had a negative minimum at \(u\), that point would be interior. The derivative of its Poisson integral would be \(\pi^{-1}\int(F(x)-F(u))/(x-u)^2\,dx>0\), by subtracting the constant and dominated convergence using \(F'(u)=0\) and smoothness there. This contradiction proves (O6).

Return to three axes and the original **unshifted** energies. Each free energy \(e\) occurs in some fiber. By min–max, in the scalar case some energy in that fiber is within \(\eta\) of \(e\). In the first-order case some square root is within \(\eta\) of \(\sqrt e\), by the triangle inequality in the min–max formula for \(\|D f\|/\|f\|\). Hence \(d\le4\eta\) by taking \(e=1/3\) in each direction. Also one can fix \(e_3\in\sigma_3\cap[.819,.821]\) using \(e=.82\).

Assume \(d>0\). For every \(e\in[.08,.10]\), at least one of the following holds,
\[
       \operatorname{dist}(e,\sigma_1)\ge d/2,\qquad
       \operatorname{dist}(1-e_3-e,\sigma_2)\ge d/2 .
\]
Thus for one axis the set of energies in \([.079,.101]\) at such distance has length at least \(.01\), since reflection and translation preserve length. Add \(\eta\) in the scalar case, then take square roots. This gives a set of momenta inside \([.26,.33]\) of length at least \(.01\), as the derivative of squaring is at most one here. For each such momentum the whole open interval of radius \(d/2\) consists of missing momenta, using \(d\le4\eta\). By (O6) we have \(v\ge d/2\) on this set, so
\[
                      \int_{.26}^{.33}v(u)\,du\ge.005d.               \tag{O7}
\]
In the scalar case (O5) and \(\|W\|_\infty\le2\eta\) give (O1) immediately.

### 1.3 A fourth-order error for the oblique frequency range

In the first-order case let \(\zeta=x+\mathrm i y,\ y>0,\ s=-\mathrm i\zeta/2\), and define
\[
 H(\zeta)=\frac{2}{\mathrm i\pi}\int\frac{v(u)}{2u-\zeta}\,du,\qquad
 H_0(\zeta)=\sum_g\frac{|\widehat w(g)|^2}{\mathrm i(g-\zeta)} .
\]
From (O4), evenness and the equation for \(r\), \(H(\zeta)=\langle w r\rangle\) for \(y>4\eta\), first on the imaginary axis and then by analyticity. Also \(H_0=\langle w R_s w\rangle\) by Fourier series. Hence
\[
 |H|,|H_0|\le\eta^2/y,\qquad
                |H-H_0|\le4\eta^4/y^3\quad(y>4\eta).
\]
The individual bounds hold throughout \(y>0\) by (O5) and Parseval. The difference uses \(\|r\|_\infty\le2\eta/y\), since \(r-R_s w=-R_s(wr^2)\).

Integrate with polynomial weight
\(P(\zeta)=(1-((\zeta-.6)/.2)^2)^3\)
on the upper semicircle \(\Gamma\) of diameter \([.4,.8]\) from left to right. There \(|P|=(10y)^3\). The two bounds just proved give \(|P(H-H_0)|\le32000\eta^4\) on the arc, splitting at \(y=4\eta\). Moreover
\[
 \operatorname{Re}\int_\Gamma P H\,d\zeta
      =\int_{.4}^{.8}P(x)v(x/2)\,dx,\qquad
 \operatorname{Re}\int_\Gamma P H_0\,d\zeta
      =\pi\sum_{.4\le g\le.8}P(g)|\widehat w(g)|^2 .                 \tag{O8}
\]
Indeed integrate \(P(z)H(z+\mathrm i\epsilon)\) first, deforming to the segment, and similarly for \(H_0\). Dominated convergence on the arc follows from the individual bounds. On the segment use the Poisson kernels in the real part and the continuous function \(P\) extended by zero off the segment. This argument includes atoms at the endpoints where the weight vanishes. The weight is between zero and one on the segment and at least \(1/2\) on \([.52,.66]\). Applying (O7) and using arc length \(<1\) gives
\[
              .005d\le\pi\sum_{.4\le g\le.8}|\widehat w(g)|^2
                                      +32000\eta^4 ,
\]
which implies (O2).



## 2. The class of Maxwell comparisons [proved]

Take rectangular periods and \(w(x)=(w_1(x_1),w_2(x_2),w_3(x_3))\) as in (O2). Use \(C=\operatorname{curl}\), \(T=C^2-I\), \(U\) the projection onto \(|p|\le2\), and \(S\) the Schur complement eliminating \(|p|>2\) at squared frequency 1, as in §7.1 of `NOTES.md`. Here \(p\) is physical Fourier momentum in the fiber. Write
\[
 L_W=(C+w\times)(C-w\times)-I,\qquad L_E=T+M ,
\]
with \(M\) multiplication by a real symmetric periodic matrix (electric tensor \(I-M\)). Let
\[
 0<\eta\le10^{-150},\qquad
 \max_j\|w_j\|_\infty,\ \|M\|_\infty\le\eta,\qquad
                 M=m I+R,\quad \|R\|_\infty\le\eta^2.                \tag{O9}
\]
No derivative bounds on the profiles or regularity of \(M\) beyond measurability are required in the comparison. The \(w_j\) may as before be taken smooth. In particular \(M\) could come from a scalar dielectric directly, or include quadratic anisotropy and the fast oscillations.

**Theorem.** Suppose in every fiber there is a matrix \(B\) on \(U\) and a unitary \(\mathcal U\) on \(U\), block diagonal by momentum and commuting with \(T_0\), such that
\[
        \|B-\mathcal U\|\le\eta,\qquad
        \|S(L_E)-B^* S(L_W) B\|\le d,                               \tag{O10}
\]
where \(d\) is the distance in (O2). The unitary may rotate the two polarizations differently at every momentum. No regularity of either matrix as the fiber varies is assumed. The norms are the operator norms in cell \(L^2\). Then
\[
                              d\le 10^{60}\eta^4 .                  \tag{O11}
\]
The tiny range is chosen for simple error margins. In particular a strategy proving a width comparable with \(d\) by (O9)–(O10), with \(\eta=O(\delta)\), cannot yield an exponent below 4. The construction in the main notes satisfies these hypotheses for small \(\delta\), with \(\eta=\delta\), \(M=I-\mathcal E\), \(B=B_1Q,\ \mathcal U=I_U\) and \(d\ge q/25\). See (32),(38),(47) and §8.3 there. The theorem limits the width scale certified by such a comparison. It does not assert that the actual Maxwell gap in a given medium is no larger.

Here is the difficulty with just using linearization. A norm error of order \(\eta^2\) in one fiber need not have that order in square sum when one takes a different fiber for each of a large number of transfers. We use two properties of (O10). First it controls both linear terms individually when restricted to a neighborhood of the unit sphere away from the axes. This uses the mismatch of the two polarizations. Second, on a narrower neighborhood it gives a comparison through second order in which the arbitrary \(B\) no longer appears. We can sum the second-order contributions over the oblique transfers by estimating them at each scale of intermediate momentum.

### 2.1 Linear terms near the unit sphere

Assume \(d>0\) and put
\[
                r=\max(\eta,10^{12}\sqrt d)\le2\cdot10^{-63}
\]
by \(d\le4\eta\). Subscript 0 denotes compression to \(U\). For \(X=E,W\) write \(L_X=T+F_X+V_X\), where
\[
 \begin{split}
 F_E&=M,\qquad V_E=0,\\
 F_W&=w\times C-C(w\times),\qquad V_W=|w|^2 I-ww^{\mathsf T}.
 \end{split}
\]
In this notation \(C(w\times)\) acts on the whole product. Put \(f_X=(F_X)_0\), \(Z_X=(V_X-F_X G F_X)_0\), with \(G\) the high inverse from (35) in the main notes. That argument gives
\[
 S(L_X)=T_0+f_X+Z_X+O(10^5 r^3),\qquad
 \|f_X\|\le20r,\quad\|Z_X\|\le200r^2.                              \tag{O12}
\]
All explicit \(O(b)\) hereafter denote norm at most \(b\). Indeed \(F_X\) has form norm at most \(4r\) on \(H_{\rm curl}\), \(V_X\) has multiplier norm at most \(3r^2\), the low embeddings have norm at most \(\sqrt5\) and \(G\) has norm at most 2 from form dual to form domain. Use (35) and bound the additional products with at least one \(V_X\) by \(5\cdot 2(24r^3+9r^4)\).

From now on in low-space formulas conjugate \(S(L_W)\), \(f_W\), \(Z_W\), and later \(Z_W^{(r)}\) by \(\mathcal U\), writing the same letters for the resulting operators \(\mathcal U^*(\cdot)\mathcal U\). Leave \(F_W\) and \(V_W\) on the full space unchanged. All scalar weights and restricted transverse projections used below commute with \(\mathcal U\). In particular norms of restricted operators are unchanged by this conjugation.

Let \(A=\mathcal U^*B-I_U\) in this proof. Expanding (O10),(O12) gives
\[
 f_E-f_W=T_0A+A^*T_0+D,\qquad \|D\|\le10^3 r^2.                       \tag{O13}
\]
Here \(\|T_0\|\le3\), and \(d\le r^2\). Let \(\tau(p)=|p|^2-1\). For \(s\le1/4\) let \(\Pi_s\) be transverse projection restricted to \(|\tau|\le s\). Let \(\Pi_s^b\) be its further restriction to momenta whose perpendicular distance from **each** coordinate axis is at least \(1/2\) and for which every \(|p_j|\ge.15\). Define the scalar weight \(D_s=(s+|\tau|)^{-1}\). For \(r\le s\le1/4\), since \(T_0=\tau\) on the transverse space, (O13) implies
\[
 \|D_s\Pi_{1/4}(f_E-f_W)\Pi_s\|\le2000r .
\]
We need the individual estimates
\[
              \|D_s\Pi_{1/4} f_X\Pi_s^b\|\le10^6 r
                         \qquad(X=E,W).                            \tag{O14}
\]

We now prove (O14). The part with \(|\tau(p')|>10^{-4}\) at the output costs at most \(2\cdot10^5 r\) per operator by the unweighted bound on \(f_X\), as does the whole estimate if \(s\ge10^{-4}\). In the remaining argument assume \(s<10^{-4}\) and \(|\tau(p')|\le10^{-4}\).

Fix \(j\) and restrict the difference to inputs and outputs on the same momentum line parallel to \({\bf e}_j\). Before the unitary changes, the transverse-to-transverse entries of \(F_W\) are those of multiplication by \((\operatorname{div}w)I-2\operatorname{diag}(w'_i)\) by (36) of the main notes. The gradient terms vanish by transversality, regardless of \(\tau\). Hence the matrix at a pair \(p,p'\) on the line comes from
\[
                  b_{p'p}(I-2{\bf e}_j{\bf e}_j^{\mathsf T}),\qquad
     b_{p'p}=\mathrm i(p'_j-p_j)\widehat w_j(p'_j-p_j).
\]
The other axial terms vanish, including at zero transfer. After subtracting \(R\) in the electric term, the matrix there comes from \(m_{p'p} I\), \(m_{p'p}=\widehat m(p'-p)\). Subtraction adds at most \(r^2/s\) to the weighted norm.

Use separate blocks according to the signs of \(p_j,p'_j\) on the line. Let \(a\) be the length of the perpendicular part of the momentum, which is common to the line. We need only lines with an allowed input, so \(a\ge1/2\) and \(a^2\le1+10^{-4}-.15^2\). In particular neither axial component can vanish. Let \(n\) be the unit direction of the common perpendicular part. Use the polarization perpendicular to both \({\bf e}_j,n\), and
\[
          u(p)=c(p){\bf e}_j-b_0(p)n,\qquad
        c(p)=a/|p|,\qquad b_0(p)=p_j/|p| .
\]
Use the corresponding basis at \(p'\). Write \(b\) and \(m_{\rm ax}\) for the scalar matrices with entries \(D_s(p') b_{p'p}\) and \(D_s(p')m_{p'p}\) on a sign block. In these bases the two weighted operators before the unitaries are
\[
 \begin{array}{ll}
 \text{axial part of }W:&
       b_{\,\rm entry}\,\operatorname{diag}(1,-c(p')c(p)+b_0(p')b_0(p)),\\
 \text{scalar part of }E:&
       (m_{\rm ax})_{\rm entry}\,\operatorname{diag}(1,c(p')c(p)+b_0(p')b_0(p)).
 \end{array}                                                         \tag{O15}
\]
Both have norm equal to that of their scalar matrix. The first polarization gives the lower bound and the upper bound follows by compressing the scalar matrix tensored with a fixed orthogonal matrix to the momentum-dependent transverse planes. The \(W\) matrix is further multiplied by unitaries on its two sides. They are block diagonal in momentum. Let \(\varepsilon\) be the norm of the difference after these multiplications, so \(\varepsilon\le2001r\) and \(\|m_{\rm ax}\|\le\|b\|+\varepsilon\).

For **equal signs** we have \(\|b\|\le14r\) without the comparison. Indeed \(p'_j-p_j=(\tau(p')-\tau(p))/(p'_j+p_j)\), and before this factor and the weight the convolution by \(\widehat w_j\) has norm at most \(r\). Multiplication entrywise by \(1/(p'_j+p_j)\) costs at most \(1/.15\) in operator norm. Up to a common sign, write it as the integral for \(t>0\) of the row and column factors \(e^{-t|p'_j|}e^{-t|p_j|}\), using \(|p_j|\ge.15\). Each of the two numerator terms combined with \(D_s\) costs at most one.

For **opposite signs** we show
\[
                              \|b\|\le120\varepsilon .               \tag{O15a}
\]
Here it is important to retain both polarizations. Let \(b_*=\sqrt{1-a^2}\). Then \(b_*\ge.149\), and at each input and output \(|c-a|\le.0001\), \(||b_0|-b_*|\le.00035\). Indeed \(|b_0|^2=1-a^2/(1+\tau)\) and both \(|b_0|\) and \(b_*\) exceed .148. We may replace the polarization matrices in (O15) by \(\operatorname{diag}(1,-1)\) and \(\operatorname{diag}(1,\gamma)\), respectively, with \(\gamma=2a^2-1\), \(|\gamma|\le.956\). The operator errors are at most \(.001\|b\|\) and \(.001\|m_{\rm ax}\|\), since each product is a row times a column multiplier with the indicated variations.

Take a unit right singular vector \(x\) for the norm of \(b\), tensor it with the two polarization basis vectors, and undo the input unitary on these two test vectors. On this pair the approximated axial operator has root mean square output \(\|b\|\). For the approximated electric operator the root mean square is at most \(\sqrt{(1+\gamma^2)/2}\|m_{\rm ax}\|\). In fact at each momentum the two modified input vectors contribute a total squared modulus \(|x_p|^2\) to each polarization by unitarity, and the two constant polarization factors are 1 and \(\gamma\). By the triangle inequality
\[
 \|b\|\le .981\|m_{\rm ax}\|+\varepsilon+.001(\|b\|+\|m_{\rm ax}\|).
\]
Using \(\|m_{\rm ax}\|\le\|b\|+\varepsilon\) gives (O15a).

For a given line the two opposite-sign blocks have disjoint inputs and outputs, and likewise for the two equal-sign blocks. The lines form an orthogonal sum for the \(j\)-th term. Thus the near-region bound for \(W\) is at most \(3(120\cdot2001+14)r\) by summing over axes. Including the far region and adding the original difference bound for \(E\) gives (O14).


### 2.2 Eliminating the change of variables to quadratic order

Define \(\chi(z)=\max(0,\min(1,2-|z|))\) and denote the transverse and longitudinal projections at \(p\ne0\) by \(P_T,P_L\). For \(0<s<1/4\) define the Fourier multiplier
\[
      G_s(p)=-P_L(p)+\frac{1-\chi(\tau(p)/s)}{\tau(p)}P_T(p),
\]
with the transverse coefficient zero at \(\tau=0\) and \(G_s(0)=-I\) by continuity. Thus \(G_r=G+J\) with \(J\) supported in \(U\), and \(I_U-JT_0=\chi(\tau/r)P_T\) on \(U\). Set \(\Pi=\Pi_{r^2}^b\). Then
\[
      \|J f_X\Pi\|\le10^7 r,\qquad
      \|(I_U-JT_0)f_X\Pi\|\le10^7 r^2 .                             \tag{O16}
\]
For the first use (O14) with \(s=r\), \(|(1-\chi(\tau/r))/\tau|\le 2/(r+|\tau|)\), and the unweighted bound on \(f_X\) away from this transverse region. For the second use the support \(|\tau|\le2r\) of the transverse multiplier.

Define \(Z_X^{(r)}=(V_X-F_X G_r F_X)_0\), again with the outer unitary conjugation for \(W\). This equals \(Z_X-f_X J f_X\) since \(J\) commutes with \(\mathcal U\). We claim
\[
 \left\|\Pi\left(f_E-f_W+Z_E^{(r)}-Z_W^{(r)}\right)\Pi\right\|
                           \le d+10^{12}r^3 .                         \tag{O17}
\]
Indeed expansion through quadratic order in (O10) gives
\[
 f_E-f_W+Z_E-Z_W
 = T_0 A+A^* T_0 + A^* T_0 A +f_W A+A^* f_W +O(d+10^6 r^3) .
\]
Here the first two terms cost at most \(2r^3\) between \(\Pi\)'s. In the same compression we must subtract
\[
 f_E J f_E-f_W J f_W=(f_E-f_W)J f_E+f_W J(f_E-f_W).
\]
Use (O13) in both differences. The terms with \(D\) cost at most \(2\cdot10^{10}r^3\) by (O16). The terms with \(T_0\) on the outside cost at most \(2r^2 r\cdot10^7 r\). In what remains, replacing \(T_0 J=J T_0\) by \(I_U\) costs at most \(2\cdot10^7 r^3\) by (O16). This leaves \(A^* f_E+f_W A\). By (O13) once more, between the two projections \(A^* f_E=A^* f_W+A^*T_0 A+O(2000r^3)\). All quadratic terms cancel, proving (O17).


## 3. Summing the oblique entries [proved]

We show how to use (O17) without a factor depending on the period. Fix an axis \(j\), and let \(n\) be the sum of the other two coordinate vectors divided by \(\sqrt2\). Use the momentum curve
\[
              p(z)=-\tfrac z2{\bf e}_j+\sqrt{1-z^2/4}\, n,
                     \qquad .4\le z\le.8 .
\]
For any positive axial reciprocal transfer \(g\in[.4,.8]\), use the output \(p'(z,g)=p(z)+g{\bf e}_j\) in the same fiber. We identify Fourier coefficient spaces along the curve by taking the input as the zero reciprocal index, so a general index \(\xi\) has physical momentum \(p(z)+\xi\). The input and all these outputs lie in \(U\). Indeed
\[
       |p(z)|=1,\qquad \tau(p'(z,g))=g(g-z).
\]
All the perpendicular distances from the axes are at least \(\sqrt{1-.8^2/4}/\sqrt2>1/2\). Use the two polarizations of (O15) on this line, at the input and separately at each output. The momentum derivatives with respect to \(z\) have norm at most 1 and the unit polarization derivatives at most 4, by the explicit formulas.

Divide \([.4,.8]\) into equal dyadic subintervals of length \(\le r^2\), with the fewest such intervals. Assign shared endpoints consistently. For each \(g\) use \(z=z_g\) equal to the midpoint of its subinterval. Here \(|p_j|,|p^{\prime}_j|\ge.19\), since \(|g-z_g|\le r^2\). For each of the four polarization pairs, the vector of selected entries of the operator in (O17), one entry for each \(g\), has Euclidean norm at most
\[
                            d/r+10^{12}r^2 .                        \tag{O18}
\]
Indeed for each subinterval all those entries come from one unit input, with orthonormal outputs in the support of \(\Pi\), and the number of subintervals is at most \(1/r^2\). No regularity of \(B\) was used.

### 3.1 Controlling the quadratic terms

For each polarization pair we claim that the selected entries of \(Z_X^{(r)}\) have Euclidean norm at most
\[
                              10^{20} r^2 .                         \tag{O19}
\]
First bound all four entries **before** the outer unitary conjugation. This suffices up to a factor 2 in norm, since the Frobenius norm of the transverse matrix at each pair of momenta is unchanged by these two unitaries. The only operators in the unrotated quadratic return are two factors of \(F_X\) and free Fourier multipliers. They have regular dependence on the curve. In particular no discontinuous cutoff at \(|p|=2\) occurs between the factors.

We will use the following simple observation. For an interval \(I\) and a finite vector \(b(z)\) with absolutely continuous components indexed by \(g\), one has
\[
 \big\|(b_g(z_g))_g\big\|_{\ell^2}
 \le \|b(\inf I)\|_{\ell^2}+\int_I\|b'(z)\|_{\ell^2}\,dz
                     \qquad(z_g\in I).
\]
Integrate componentwise, using indicators of the subintervals ending at \(z_g\), and apply the triangle inequality. All the derivatives below are understood almost everywhere. One may also use uniform Lipschitz constants in this inequality.

Decompose the multiplier as
\[
             G_r=G_{s_m}+\sum_{s=r,2r,\ldots,s_m/2}(G_s-G_{2s}),
            \qquad 1/128\le s_m<1/64.
\]
For the term \(G_{s_m}\), its value and derivative along the curve have norm \(\le10^{10}\) as maps from form dual to form domain. To check this, where \(|\tau|\ge2s_m\) it is the free inverse. Its norm between these spaces is at most \(1+2/|\tau|\), using the transverse weight \(1+|p|^2\). Its derivative is \(-T^{-1}T' T^{-1}\) at that frequency, and \(T'\) has form norm at most 2 by differentiation of the two curls. This includes a neighborhood of zero momentum using the regular inverse there. In the remaining region the formula for \(G_{s_m}\) consists of projections with derivatives of norm at most 4, coefficients bounded by \(1/s_m\), and coefficient derivatives bounded by \(10/s_m^2\), using \(|\tau'|\le3\). The form weights there are at most 3.

In the same identification \(F_X\) and its derivative have form norms at most \(4r\) by the formulas for \(F_X\) in §2.1. The derivative of the curl symbol has norm \(\le1\). The unit input and the map from output coefficients to all the chosen polarized waves at one \(z\) have norms \(\le3\) into the form domain, and their derivatives have norms \(\le12\) there, by orthogonality of the reciprocal indices. Thus for the column of entries of \(V_X-F_X G_{s_m} F_X\), the value and derivative have Euclidean norm at most \(10^{15}r^2\) by the product rule. These operator differentiations can equivalently be made on finite Fourier sets of intermediate indices. All bounds are uniform and the pairings converge by Fourier truncation of elements of the form domain and dual. The selection bound gives at most \(10^{16} r^2\) for this contribution.

For a smaller scale \(s\), the symbol \(\Delta_s=G_s-G_{2s}\) is supported in \(|\tau|\le4s\) and has the form \(a_s P_T\). Its norm is at most \(2/s\). Its derivative is the sum of \(a'_sP_T\), with \(|a'_s|\le100/s^2\), and \(a_s P_T'\). The latter has only mixed transverse-longitudinal blocks and norm at most \(100/s\), by differentiating \(P_T^2=P_T\). Now use the equal dyadic subintervals \(I\) of length \(\le s\), again with the fewest such intervals. Each is a union of the fine subintervals, so \(g\) and \(z_g\) are assigned to the same \(I\). At each \(z\in I\) use all outputs for \(g\in I\). The polarized inputs and outputs are in \(\Pi_{4s}^b\), by \(|\tau(p'(z,g))|\le s\) and \(|g-z/2|\ge.2-s/2>.15\). Equation (O14) gives
\[
                       \|\Pi_{4s} f_X \Pi_{4s}^b\|
                                \le 8\cdot10^6 r s .
\]
Consequently the vector of entries in this subinterval for \(F_X\Delta_s F_X\) has norm at most \(10^{15} r^2 s\), bounding the two sides by \(8\cdot10^6 r s\) each. The derivative vector has norm at most \(10^{17}r^2\). Indeed the \(a'_s P_T\) contribution costs at most \(100(8\cdot10^6)^2 r^2\). Each of the two mixed terms uses just one improved transverse bound, the other side costing at most \(20r\) on \(U\). When differentiating a side consisting of \(F_X\) and the input or output map, use \(200r\) for that side on the intermediate region, \(2/s\) for the multiplier and \(8\cdot10^6 r s\) for the other side. These bounds prove the stated derivative estimate by addition. The projections defining the restrictions in (O14) are used only for pointwise bounds and are never differentiated.

By selection on \(I\) the vector there has norm at most \(2\cdot10^{17}r^2 s\). There are at most \(1/s\) subintervals. Summing squares over them, the bound on this scale is \(2\cdot10^{17}r^2\sqrt{s}\). Summing the geometric series and including the first contribution gives at most \(10^{19} r^2\), leaving room for the factor 2 in (O19).

### 3.2 Conclusion

The selected entries of \(R\) from (O9) have Euclidean norm at most \(\sqrt{3}\eta^2\) for either polarization by Parseval with matrix Frobenius norms. Thus by (O17)–(O19), each of the four selected entries of the linear difference of (O15) after the unitary changes and without the weight has Euclidean norm over \(g\) at most \(d/r+10^{21}r^2\). Use (O15a) at each pair of momenta separately. It applies also without the weight by homogeneity. In fact the axial components have opposite signs and the same angle bounds hold here. The operator norm of each \(2\times2\) error matrix is at most its Frobenius norm. Since \(g\ge.4\), this gives for every axis \(j\)
\[
      \left(\sum_{.4\le g\le.8}|\widehat{w_j}(g)|^2\right)^{1/2}
                             \le 10^3 d/r+10^{24}r^2 .
\]
Consequently by (O2)
\[
                   \sqrt d\le 10^5 d/r+10^{27} r^2 .
\]
Use \(r\ge10^{12}\sqrt d\) and \(r^2\le\eta^2+10^{24}d\). As \(d\le4\eta\le4\cdot10^{-150}\), the terms \(10^{-7}\sqrt d+10^{51}d\) are at most \(\tfrac12\sqrt d\). Hence \(d\le4\cdot10^{54}\eta^4\), proving (O11). \(\square\)

## 4. Scope and limitations [proved, with open directions identified]

The hypothesis of matching the Schur complements permits arbitrary high-frequency content of the dielectric, including a large scalar component of order \(\eta\), and arbitrary periods. For equal scales in (O9),(O10) it suffices to take \(\eta\) any fixed large multiple of the physical contrast and then use sufficiently small contrast. The power four arises because an axial contribution is constrained linearly by both polarizations, and the oblique power needed in (O2) is then accessible only at quadratic amplitude or through the tolerated comparison error. Near-resonant intermediate modes are included in this argument. The matched width scale \(d\) is exactly the distance in a three-axis sum, a necessary feature of the auxiliary operator, and the proof uses no particular recipe for realizing a tensor.

**Open.** A different angular mechanism, an auxiliary problem without a separated sum or a comparison allowing large changes that mix momenta may evade this theorem. I draw no conclusion here about the optimal unrestricted Maxwell exponent.

## 5. Small tests [numerical]

* `scripts/test_obstruction.py` tests the momentum and Poisson identities and height comparison on solvable two-layer systems, the fourth-order comparison and arc integral, the cover by two axial sets and the polarization formulas. Truncating the real momentum calculation after a small number of gaps captures part of the mass, as shown in `output/test_obstruction.txt`. In the arc tests the real and contour values agree within \(10^{-8}\).
* `scripts/test_congruence.py` tests the second-order reduction for arbitrary finite-dimensional changes, the two projected matrix identities (including the original curl expressions), resolvent derivative bounds, selection and constant arithmetic. The weighted line inversion agrees to within \(10^{-12}\) in the sampled matrices. See `output/test_congruence.txt`.
* `scripts/test_rotations.py` checks (O15)–(O15a) including random independent unitaries on the two sides of the weighted matrices, the same-sign bound and the numerical margins. See `output/test_rotations.txt`.
* The tests in [NOTES.md](NOTES.md) include direct checks of the curl Schur complement expansion used in (O12). None of the tests is a premise of the estimates here.

