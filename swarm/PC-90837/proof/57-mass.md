# LVII. The matching constant and a ratio of masses

**Proved as a further consequence of the large-spin argument.** Define an ordinary classical mass using the *full* row transfer of the square lattice model in XI.1. At width \(n\) and precision \(b\), write \(\mu_n(b)\) for the minus log of the second-to-first eigenvalue ratio in this transfer, with half the horizontal interaction on either end. Equivalently use the limit of the finite-rank prescriptions in LVI.1. Put
\[
 \mu(b)=\lim_{n\to\infty,\ n\ {\rm even}}\mu_n(b),\qquad
 C_{\rm sq}=\lim_{b\to\infty}\frac{e^{2\pi b}}{b}\mu(b).
\]
Only sufficiently large \(b\) is needed. These limits exist and are positive and finite. With the conventions in XXXI,
\[
 \boxed{\quad \bar A=\frac12+\frac{\log 2}{4\pi},\qquad
 C_{\rm Haldane}=\frac{e^{-\pi}}{\sqrt2}\,C_{\rm sq}.\quad}     \tag{LVII.1}
\]
In particular the offset in the isotropic coupling in (XXXI.8) is explicit. This is independent of a determination of the absolute mass scale of either model. We do not equate the above transfer mass with a decay rate of a particular local field. The following calculation is supplementary. Even an error in the value of the shift would not affect the use of its existence in XI or XXXI.

## LVII.1 A fixed-volume way to measure the shift

Let \(n\ge4\) be even, \(B=n/2\), and take the log of
\[
 Z^{\rm q}_S(n)=\operatorname{Tr}\exp[-B(H_n+n S^2)/S].
\]
Write \(A^{\rm q}(n)\) for the coefficient of \(1/b_*=2/S\) in that log as \(S\to\infty\) at **fixed** \(n\), and \(A^{\rm c}(n)=A(n)\) as in (B.3). Use \(D_n A=4A(n)-A(2n)\). We claim that, with \(m=2d^2\),
\[
      \lim_{d\to\infty}\frac13 D_{m L^d}(A^{\rm q}-A^{\rm c})
                           =\bar A .                         \tag{LVII.2}
\]

Here are details about the existence of the coefficients and their use in this identity. Insert \(Mn\) exact slices in the quantum trace. With the value at alignment subtracted on the actual torus, the estimate (II.3) applies without an additive period error. Indeed the proof there by local chord paths applies also to the intervals that close, subtracting their actual aligned constants. At fixed periods the complement of a neighborhood of alignment can thus be dropped with exponentially small relative scale compared with the Gaussian term. One can first work with the original real spins. In the leading Hessian the real part \(D\) of (II.4) is strictly positive except at zero. Rotate out the common direction as in B.1 or fix one spin. The Gaussian has nonzero integral, by diagonalizing the imaginary part relative to the real one. Ordinary finite-dimensional Laplace expansion with the same truncation as in B.1 is valid. Only even total degrees survive by the simultaneous tangent half-turn. For the scalar term of order \(1/b_*\) use also the coefficient of \(n_{\rm strand}^{-2}\) in (II.1), where \(n_{\rm strand}=2S\). The interpolation proof there works with three derivatives in place of two, since differentiating three factors also costs at most exponential in the degree. Thus the aligned scalar at this order has a per-site bulk value and an exponentially small period tail per site.

For matching to V one may use the full contour tangent in (II.6) and the corresponding nonlinear deformation of III near alignment. At fixed size the germ at alignment suffices. Indeed along the deformation with multiplier \(u\in[0,1]\) the real Hessian is \(D+m_{\rm f}^2 u W(2-u W D')\), with \(m_{\rm f}^2\) the frequency symbol called \(m^2\) in II.4. It dominates \(D\). A sufficiently small fixed tube thus has exponential suppression on its lateral boundary throughout the deformation, by Taylor expansion transverse to alignment and compactness. Apply I.1 on that tube, or use a smooth cutoff of the deformation inside it. Here the untruncated exponentially decaying maps are folded onto the torus. Their first finitely many derivatives have the same period estimates as the limiting bulk coefficients in III and V. In particular the Jacobian uses the inverse of the linear tangent with analytic symbol on a strip by (II.6) and the strict norm bound of II.4. Winding products at the required degrees have exponentially small total weight times a polynomial in the side, as in B.3. The leading Hessian itself folds exactly by II.3. Consequently after dropping per-site scalars, the coefficient of interest is given, up to \(O_L((1+n)^C e^{-c_L n})\), by the Laplace calculation with the initial full \(K,P_4,I_2,a_{\rm uv}\) of V, at \(z=0,b=b_*\). Terms needed are the leading action through fourth degree and the order-one action through second degree. In particular there is no need for the large-field prescription to have a power series in \(1/b_*\).

Now run the **polynomial** calculations of X on both sides with fixed precision \(b\), so \(d_b=0\) in the step. There are no actual error lists in this finite Laplace calculation. The affine term at step \(h\) starts at \(a_{\rm uv}\) or zero and is advanced by \(\alpha_h\), with no reset of \(b\). Its size is \(O_L(1+h)\), and the same holds for \(I_2\) by the triangular map with strict diagonal contraction in X.3. The free and quartic differences after \(h\ge1\) are \(O_L(r_0^h)\), and the affine difference tends to \(A_{\rm in}\) by (XI.4).

Apply the single-step identity of B.3 through order \(b^{-1}\) only, now leaving the affine part in the output polynomial. The \(3\alpha_h\) in (B.6) is absent since the Gaussian scale stays \(b\). The proof there works also on the first rectangular input, with \(M\) times as many sites, and with complex polynomials, since the leading Gaussian is real after the contour. The one-step error on output side \(l\) is bounded by \(C_L(1+h+l)^C e^{-c_L l}\) by the same connected lift and pinned covariance estimates. The extra polynomial in \(h\) pays the just noted growth of the two quadratic lists. At all steps use the full unmasked coefficients. Summing for \(d\) steps with \(l\ge m=2d^2\) gives \(o(1)\). This is an iteration of identities of coefficients with errors, without iterating an approximation of measures.

At the terminal side \(m\) replace the quantum kinetic and quartic data by the ordinary ones. The change of the coefficient is \(O_L((1+m+d)^C r_0^d)\) by the pinned Gaussian calculation of B.3, differencing the inverse by the resolvent identity. The only remaining difference is minus the Gaussian expectation of the two quadratic differences. To evaluate it, use mean-zero tangent fields. The expectation is unchanged by pinning because the quadratics use only differences. Write \(K\) for the terminal ordinary symbol, invariant under coordinate exchange, and \(D_\mu=4\sin^2(p_\mu/2)\). For two colors the affine part contributes to the log coefficient
\[
        -\sum_{p\ne0}\frac{\delta a_1 D_1+\delta a_2 D_2}{K(p)}
        =-\operatorname{av}(\delta a)\sum_{p\ne0}\frac{D_1+D_2}{K(p)}.
\]
Oriented contractions have zero Gaussian expectation. The scalar symbol of a compensated quadratic, summed over translates, has zero jet through degree three by IV.3 and evenness. Hence its quotient by \(K\), extended by zero at the origin, has derivatives of order \(j\) away from zero bounded near zero by \(C_{L,j}(1+d)|p|^{2-j}\). The same holds for \((D_1+D_2)/K-1\), since \(K\) has unit jet. For either quotient the error of the **sum** from area times the continuum average is \(O_L((1+d)m^{-2})\). Indeed the annular Fourier estimate of B.2 gives \(C_{L,J}(1+d)s^4(1+s|x|)^{-J}\) on radius \(s\), and summing nonzero images as there costs \(O_L((1+d)m^{-4})\) in the average. Bulk terms cancel under \(D_m\). The constant 1 on the nonzero modes contributes \(4(m^2-1)-(4m^2-1)=-3\). This proves (LVII.2), including its sign.


## LVII.2 A finite pinned Gaussian calculation

We next evaluate \(A^{\rm q}(n)\). We include the details of the regulator because counting both zero modes as ordinary oscillators would change the final answer. Keep \(B=n/2\), put \(N_i=S-(-1)^i S_i^z\), and insert \(e^{-h\sum N_i}\) at one time in the trace, \(h>0\). For now we compute the log coefficient of **\(1/S\)**, denoted \(a(h)\). All limiting operations in this subsection are at fixed \(n\). Write \(a_i,a_i^\dagger\) as in II.3, with \(N_i=a_i^\dagger a_i\) on the occupation columns. The generator through first correction is \(Q+S^{-1}V\) with \(Q\) from II.3 and
\[
 V=\sum_{i,\ j=i+1}\left\{-N_iN_j+
 \tfrac14[a_i^\dagger a_j^\dagger(N_i+N_j)+(N_i+N_j)a_i a_j]\right\}.
                                                               \tag{LVII.3}
\]
This follows by expanding the two factors \(\sqrt{1-r/(2S)}\) of the creation amplitude and transposing for annihilation.

Use brackets for the normalized Gaussian trace with ordered weight \(e^{-h\sum N_i}e^{-BQ}\), with the insertion at the right. We have
\[
          a(h)=-\int_0^B\langle V(u)\rangle\,du,\qquad
           A(u)=e^{uQ}A e^{-uQ}.                              \tag{LVII.4}
\]
In this notation the exponentials in the definition of \(A(u)\) mean evolving each linear generator by its linear commutator equation and multiplying in order. We justify (LVII.4) by finite Gaussian integrals, to avoid assumptions about a spin expansion on highly occupied states.

Use unnormalized coherent variables \(z\), with stereographic parameter \(z/\sqrt{2S}\) in the local spin frames, conjugated on odd sites as in II.3. The resolution of identity now uses the planar measure
\[
    (1+1/(2S))(1+|z|^2/(2S))^{-2S-2}\,d^2z/\pi.
\]
On one row the field multiplies each occupation by \(e^{-hr}\), or equivalently scales both arguments there by \(e^{-h/2}\). After changing that row variable the additional factor in the original normalized resolution, per spin, is
\[
           e^h\{1+d_h(1-q_i^z)\}^{-2S-2},\qquad
                  d_h=(e^h-1)/2 .                            \tag{LVII.5}
\]
This follows by taking the ratio of the two planar densities with the Jacobian, using \(1-q_i^z=2|z|^2/(2S+|z|^2)\). Thus for fixed \(h>0\) only alignment at the north pole contributes to the expansion, by (II.3). Its Hessian has strictly positive real part, since the field pins the two remaining directions. Rescaled integrals have Gaussian tails for the finite Laplace calculation, as in LVII.1.

For each short slice the unnormalized leading kernel in independent bra and ket variables \(y,z\) is the Gaussian of II.3. In its \(1/S\) coefficient there are the following corrections.

* At each endpoint on occupation \(r\), the coherent vector has relative coefficient \(-r(r-1)/8\), by the square root of the falling factorial divided by \((2S)^{r/2}\).
* The interior correction is a single insertion of \(-V\) integrated over the slice, by differentiating the formal exponential at \(Q\).

To check these prescriptions first compare the coefficients of fixed powers of the arguments and of slice time. Only finitely many occupations enter, so (LVII.3) proves them, including the time integral by the binomial expansion of the derivative. They identify the actual expansion. In fact the analytic estimates of II.1 with three interpolation derivatives, applied near alignment to normalized dyads and including the elementary unnormalizing factors, give the log coefficients analytic in short time. The leading term is quadratic plus a scalar, the correction a polynomial through degree four, by Taylor in the rescaled fields and the half-turn symmetry. The aligned term of order \(S\) vanishes, as is also seen at each time order on the two vacuum columns in II.3. The formal correction on the Gaussian side is analytic there too. A normally ordered insertion is multiplication and differentiation in the coherent variables, and commuting it to the end of a heat factor uses an exponential of a finite linear commutator matrix. Thus it gives a polynomial times the leading Gaussian with analytic coefficients, integrated over the short time. These operations have a common small time radius by the bounded spatial adjacency, or directly by the denominators in II.3. This proves the prescriptions at the chosen slice times.

In a resolution integral the measure correction in units \(1/S\) is \((1-2|z|^2+|z|^4/2)/2\). Its relative moment on \(|z|^{2r}\) against \(e^{-|z|^2}\) is \(r(r-1)/4\), canceling both endpoint corrections. Equivalently integrate by parts twice in the complex Gaussian, with the endpoint operator \(z^2\partial_z^2\) or its conjugate. This proof applies also on the scaled row and to the full product of slice kernels. Only Gaussian integrals with polynomial factors occur, with positive real precision as above.

Here are more details of the trace rules used with these integrals. In a kernel \(K(y,z)\), \(a^\dagger,a\) acting on the left are \(y,\partial_y\), and acting on the right are \(\partial_z,z\). Integrating by parts at a joined variable moves these operators to the adjoining kernel in the appropriate order. The trace therefore permits moving insertions around the circle, transporting across heat factors by the commutator equation, which follows as an analytic kernel identity by the short-time series. This proves (LVII.4) by adding the slices. The leading integral is nonzero since it is a Gaussian with strictly positive real part and nonzero scalar factors. Ordered moments satisfy the Gaussian pairing rule. For example insert a product of exponentials of linear forms with independent scalar parameters at a join. The multiplication and differentiation rules, or the identity \(e^{v\partial_y}f(y)=f(y+v)\) with the scalar commutator correction for a sum, give after integration an exponential of a quadratic in the parameters, with zero linear term by parity. Differentiating once in each parameter gives the pairings in their original order. These arguments use only finitely many sites and joins.

To compute the pairs, use real orthogonal normal coordinates of the spatial adjacency, one oscillator for each eigenvalue \(c=2\cos k,\ k=2\pi j/n\), counted with multiplicity. In each let \(X=(x,p)^T\), \(a=(x+ip)/\sqrt2\), \([x,p]=i\). Then
\[
 Q_k=\tfrac12(\alpha p^2+\delta x^2)-1,\qquad
       \alpha=2+c,\quad\delta=2-c .
\]
If \(G=\langle XX^T\rangle\), define
\[
 T=\exp\left(B\begin{pmatrix}0&i\alpha\\-i\delta&0\end{pmatrix}\right)
      \exp\left(h\begin{pmatrix}0&i\\-i&0\end{pmatrix}\right),\qquad
 J=\begin{pmatrix}0&1\\-1&0\end{pmatrix}.
\]
Here each exponential has the scalar \(B\) or \(h\) multiplying the matrix in its argument. Moving the first variable around the trace gives \(G=T G^T\), and \(G-G^T=iJ\). Thus \(G=(T-1)^{-1}T iJ\). The determinant of \(T\) is one and its trace is larger than two, by expanding the two exponentials in hyperbolic functions, including the shear if \(\alpha\delta=0\). Different modes are independent by the factorization of the kernels.

For \(s_k=|\sin k|>0\), sending \(h\downarrow0\) gives
\[
 \langle x^2\rangle=\frac{\alpha}{4s_k}\coth(Bs_k),\qquad
 \langle p^2\rangle=\frac{\delta}{4s_k}\coth(Bs_k),\qquad
             \langle xp+px\rangle=0
\]
in the limit. They are stationary under evolution by \(Q\) in that limit. At \(k=0\), \(Q_0=2p^2-1\) and
\[
 \langle p^2\rangle=
 \frac{\sinh h}{2(\cosh h-1)+4B\sinh h}\longrightarrow\frac1{4B}.
\]
The mode at \(\pi\) is identical after \((x,p)\mapsto(p,-x)\). In a free mode \(x(u)=x-4iu p\), so the occupation expectation has second derivative \(-16\langle p^2\rangle\). Its two endpoint values coincide by commutation of the occupation with the pinning field and cyclicity. Thus the derivative at \(u\) is \(8(B-2u)\langle p^2\rangle\) per free mode.

By translation and reflection let
\[
 N(u)=\langle N_i(u)\rangle,\quad
 P(u)=\langle(a_i a_{i+1})(u)\rangle,\quad
 R(u)=\langle(a_i^\dagger a_{i+1}^\dagger)(u)\rangle.
\]
The staggered phase \(a_i\mapsto e^{i(-1)^i t}a_i\) preserves both Gaussian factors. Hence the normal pair across a bond and the on-site anomalous pair vanish. Pairing (LVII.3) gives per bond
\[
       -N^2-PR+N(P+R)=-(N-(P+R)/2)^2+((P-R)/2)^2.
\]
In the first square \(N-(P+R)/2=\langle Q\rangle/(2n)\). In the second \(N'=2(R-P)\) by commutation. Consequently, with primes on momentum sums excluding \(0,\pi\),
\[
 \begin{split}
 D&=\lim_{h\downarrow0}\frac{\langle Q\rangle}{2n}
   =\frac12\left(-1+\frac1{nB}+
                \frac1n\sum_k' s_k\coth(Bs_k)\right),\\
 \lim_{h\downarrow0}N'(u)&=\frac4n(1-2u/B),\\
 \lim_{h\downarrow0}a(h)&=nB\left(D^2-\frac1{3n^2}\right).
 \end{split}                                                  \tag{LVII.6}
\]
All limits in the integrand after taking these combinations are uniform on the fixed interval, by the displayed mode formulas. The two soft modes together contribute \(1/B\) in the energy above the scalar \(-n\).


## LVII.3 Removing the field

An extra correction is required since the unpinned integral has an orbit of minima. At zero field take the common direction to be the direction of the mean of the spins on the distinguished row. In coordinates at this direction write the row spins
\((u_i/\sqrt S,\sqrt{1-|u_i|^2/S})\), with \(u_i\in\mathbb R^2,\ \sum u_i=0\). Use the same chart without that constraint on the other rows. The orbit factor is obtained as in B.1, using just the distinguished row for the constraint and Jacobian. The leading shape Gaussian is nondegenerate on the constrained subspace by (II.4). Denote its normalized expectation by \(\mathbb E_0\). These are Gaussian integrals possibly with complex precision, on the original real variables. The action, measure and determinant in the moving frame are independent of the common direction by rotations. We can average the field axis over the sphere relative to this frame before any expansion, by simultaneous rotation invariance.

For fixed \(h>0\), the relevant field axis has coordinates \((z/\sqrt S,\sqrt{1-|z|^2/S})\) near the pole. In (LVII.5) replace \(q_i^z\) by the scalar product with this axis. Write \(d=d_h\) just in the next calculation. After the fixed prefactor \(e^{nh}/(4\pi S)\) is removed, the axis integral has leading density
\[
              e^{-d\sum_i |u_i|^2-nd|z|^2}\,d^2z .
\]
The term of order \(1/S\) in the log of this integrand is
\[
 L=\tfrac12 |z|^2-d\sum_i|u_i-z|^2
       -\tfrac d4\sum_i(|u_i|^2-|z|^2)^2
       +\tfrac{d^2}4\sum_i |u_i-z|^4 .                      \tag{LVII.7}
\]
Indeed the area factor contributes the first term, and one minus the scalar product has terms \(|u_i-z|^2/(2S)\) and \((|u_i|^2-|z|^2)^2/(8S^2)\). This computation is for fixed \(h\), so a small cap suffices and the complements are exponentially small by the pin and (II.3).

In the leading axis Gaussian, \(\mathbb E |z|^2=1/(nd)\) and \(\mathbb E |z|^4=2/(nd)^2\). The two singular terms in the expectation of \(L\) cancel. As \(h\downarrow0\) the resulting polynomial in the \(u_i\) tends coefficientwise to
\[
              -1+\frac1{2n}+\frac1{2n}\sum_i |u_i|^2 .
\]
The shape Gaussian tilted by \(e^{-d\sum|u_i|^2}\) tends with all its moments to the original shape Gaussian, by strict transverse coercivity. No \(S\)-dependent limit of \(h\) has been taken. There are no first odd terms in the shape integrand by rotation through \(\pi\). Its own log coefficient of \(1/S\) tends after averaging to \(2 A^{\rm q}(n)\). The prefactor just removed contributes no inverse powers to the log. We conclude that
\[
  2 A^{\rm q}(n)=\lim_{h\downarrow0}a(h)+1-\frac1{2n}-V_0,\qquad
              V_0=\frac1{2n}\mathbb E_0\sum |u_i|^2 .         \tag{LVII.8}
\]

One can evaluate \(V_0\) directly at **zero field**, bypassing any limiting measurement at the pin. Keep the distinguished row fixed and integrate the leading Gaussian over all the other rows. In a real orthogonal spatial mode write \(\mathfrak a_t,\mathfrak b_t\) for \(A,B\) of II.3 at time \(t\), so
\[
 \mathfrak b_t=(\cosh(2s_k t)+2\sinh(2s_k t)/(2s_k))^{-1},
 \qquad
 \mathfrak a_t=c\,\mathfrak b_t \sinh(2s_k t)/(2s_k)
\]
including the removable values. The open kernel after the other rows have been integrated is proportional to
\(\exp[\mathfrak a_B(y^2+z^2)/2+\mathfrak b_B yz]\).
Indeed two kernels at times \(t,w\) compose across \(v\) with measure \(e^{-|v|^2}d^2v/\pi\). The real quadratic part of the integrating exponent is strictly negative since \(|\mathfrak a_t|,|\mathfrak a_w|<1\). Completing the two real squares gives the cross coefficient
\(\mathfrak b_t\mathfrak b_w/(1-\mathfrak a_t\mathfrak a_w)\)
and first diagonal coefficient
\(\mathfrak a_t+\mathfrak b_t^2\mathfrak a_w/(1-\mathfrak a_t\mathfrak a_w)\),
with \(t,w\) interchanged for the other. The hyperbolic addition formulas give exactly the data at \(t+w\). This proves the kernel formula by the finite number of compositions. Absolute integrability of the full open Gaussian follows also from (II.4) with one row fixed.

Close with \(y=\bar z\) and the remaining Gaussian resolution. In the coordinates \(\sqrt2\,\Re z,\sqrt2\,\Im z\) the two precisions are \(1-\mathfrak b_B-\mathfrak a_B\) and \(1-\mathfrak b_B+\mathfrak a_B\). In real space the physical variables \(u_i\) are these two coordinates with the second multiplied by \((-1)^i\), by the spinor frames of II.3. Thus the row constraint removes precisely the first coordinate at \(k=0\) and the second at \(k=\pi\), which are the zero precisions. The leading Jacobian on this subspace is constant. For \(s_k>0\) the two reciprocal precisions are
\[
        \frac12+\frac{2+c}{4s_k}\coth(Bs_k),\qquad
        \frac12+\frac{2-c}{4s_k}\coth(Bs_k),
\]
by substitution using \(4s_k^2=4-c^2\). For either retained coordinate at \(0,\pi\) the reciprocal precision is \((1+2B)/(4B)\). Hence
\[
 V_0=\frac1{2n}\left(
       \sum_k'\{1+s_k^{-1}\coth(Bs_k)\}+1+\frac1{2B}\right).
\]

Combining (LVII.6)–(LVII.8), with \(B=n/2\), proves
\[
 \begin{split}
 U_n&=\frac2{n^2}+\frac1n\sum_k' s_k\coth(n s_k/2),\qquad
 T_n=\frac1n\sum_k' s_k^{-1}\coth(n s_k/2),\\
 A^{\rm q}(n)&=\frac{n^2}{16}(U_n-1)^2+\frac16
                         -\frac1{4n^2}-\frac14 T_n .          \tag{LVII.9}
 \end{split}
\]

## LVII.4 The sums at large side

Set \(x_j=\sin(\pi j/n)\). For the mean-zero square Green function \(G_n\) at zero in (B.3),
\[
 \begin{split}
 G_n&=(1-n^{-2})/12+
   \frac1{4n}\sum_{j=1}^{n-1}
          \frac{\coth(n\operatorname{asinh} x_j)}{x_j\sqrt{1+x_j^2}},\\
 \frac1n\sum_{j=1}^{n-1}
          \frac{x_j\coth(n\operatorname{asinh} x_j)}{\sqrt{1+x_j^2}}
                 &=(1-n^{-2})/2 .                           \tag{LVII.10}
 \end{split}
\]
Indeed sum \(1/(4(x^2+\sin^2(\pi j/n)))\) in the second momentum and divide by \(n\). Expanding the two geometric series with ratio \(e^{-2\operatorname{asinh} x}\) gives \(\coth(n\operatorname{asinh} x)/(4x\sqrt{1+x^2})\) for \(x>0\). For \(x=0\) subtract \(1/(4nx^2)\) first and take the limit. The second line follows by inserting \(4x^2\) in the numerator and using axis symmetry.

We need
\[
     U_n=2/\pi+o(n^{-2}),\qquad
     G_n-T_n/4\longrightarrow 1/12+\frac{\log2}{4\pi}.       \tag{LVII.11}
\]
For the first limit compare the second line of (LVII.10) to the sum with the same mesh prescription at side \(r=n/2\), but with \(x_j/\sqrt{1+x_j^2}\) replaced by \(\sin(\pi j/r)\), and \(\operatorname{asinh} x_j\) by \(\sin(\pi j/r)\). The latter sum is \(U_n-2/n^2\). For either choice, writing \(l\) for its side, the difference between the sum with \(\coth\) replaced by one and the corresponding integral, times \(l^2\), tends to \(-2\pi/12\). This follows by integrating the difference of the linear interpolant and the smooth function on each interval, whose leading integral is \(f''/(12l^3)\), and using the endpoint slopes \(\pi,-\pi\). The two integrals are \(1/2,2/\pi\), respectively, by direct integration. For either choice the remaining \(\coth-1\) correction times \(l^2\) has the same limit. Each fixed distance \(j\) from either endpoint contributes \(\pi j(\coth(\pi j)-1)\), dominated by \(C j e^{-c j}\) by the lower linear bound on the sine up to the midpoint. Thus by (LVII.10) the combined correction in side units tends to \(-1/2\), giving the first limit in (LVII.11) since \(2/n^2=1/(2r^2)\).

For the second limit use sides \(n,r\) again. The terms with \(\coth-1\) now have the same limit without rescaling, by the same argument with bound \(C j^{-1} e^{-c j}\). The remaining sums are \(1/(4l)\) times the interior sums of
\[
 f_c(t)=\frac1{\sin(\pi t)\sqrt{1+\sin^2(\pi t)}},
       \qquad f_q(t)=\frac1{\sin(\pi t)}
\]
on the respective grids. Subtract \((1/t+1/(1-t))/\pi\) from both. The regular differences integrate by Riemann sums, and the harmonic sum difference contributes \((\log 2)/(2\pi)\) with the factor \(1/4\). By the primitives \(-\operatorname{asinh}(\cot x/\sqrt2)\) and \(-\operatorname{asinh}(\cot x)\) in the variable \(x=\pi t\), the integral of \(f_c-f_q\) is \(-\log 2/\pi\). This proves the second limit.

By (B.3), \(A^{\rm c}(n)=n^2/8-1/4+1/(8n^2)-G_n\). Hence (LVII.9)–(LVII.11) give
\[
 A^{\rm q}(n)-A^{\rm c}(n)
       =n^2\left(\frac{(2/\pi-1)^2}{16}-\frac18\right)
                           +\frac12+\frac{\log 2}{4\pi}+o(1).
\]
Apply (LVII.2) to obtain the shift in (LVII.1).


## LVII.5 From the shift to the mass ratio

For clarity the transfer limits can be defined entirely by the eigenvalues of finite matrices and the defects. The finite Taylor kernels of LVI.1 converge uniformly at fixed width and precision, hence in operator norm by Cauchy–Schwarz. The first two eigenvalues are Cauchy by the variational characterization on the joint span of two finite approximations. This characterization for index \(i\) takes the maximum over \(i\)-dimensional subspaces of the minimum quadratic form on their unit sphere, as seen by intersection with the complement of the first \(i-1\) eigenvectors. The second eigenvalue is positive uniformly for sufficiently high orders, since even the constant and a single coordinate feature multiplied by the half-row weight give a rank-two positive lower operator by the tensor expansion. The ratio stays below one by the oscillation estimate of LVI.1. These are also the first two eigenvalues of the limit operator. Indeed the images of unit balls are approximable in norm by bounded subsets of finite-dimensional spaces. Thus along a subsequence the two unit eigenvectors converge, using their eigenvalue equations and the positive lower bounds. Higher Rayleigh values outside those limits are excluded by the same variational inequality. At every fixed even height, (XII.1) and (XX.5) hold in this limit, the latter when the normalized deleted sum at the earlier height is at most one. For instance \(p<1/4\) there suffices by (XII.1). Spatial estimates work by exchanging axes.

Take any \(b\to\infty\), choose the nearest \(\vartheta_N\), write \(s=b-\vartheta_N\), and take \(a=m L^N\) as in XI.1 and XVIIa. Thus \(|s|\le\gamma/2+o(1)\). At dyadic \(R=2^k\), \(k\ge1\),
\[
                 \log 2\le a\mu_{Ra}(b)\le m\log 8 .
\]
The lower bound follows by (XII.4) with both seed dimensions \(a\). For the upper bound take \(w\to\infty\) even in (XVIIa.1), using the temporal power upper bound (XX.5) at this width. Now apply (XVIIa.3) and the two inequalities that follow it with seed times in units of \(a\), and \(g_R=a\mu_{Ra}(b)\). All times used here are even integers for large \(k\). The error \(C(1+k)/R\) between adjacent dyadics is summable. The dyadic limit is also the even-width limit. Indeed for \(Ra\le n\le2Ra\) even, compare \(p^{\rm cl}(n,va)\) with \(n/(Ra)\) times \(p^{\rm cl}(Ra,va)\), where \(v=\theta R\) as in XVIIa.2. The error is \(O(2^{-R/2})\) by subtracting the linear slopes at heights \(va,2va\) as in XII.2 and using the spatial estimates of (XVIIa.3). This is less than half the lower bound for the reference defect for large \(k\). The two log defects thus differ by \(O(1)\) after taking a further log of \(p^{\rm cl}\). At either width (XX.5) holds from the earlier height \(ua\) of XVIIa.2 by the interpolation there. These bounds first give bounded \(a\mu_n\), then an error \(O((1+k)/R)\) between \(a\mu_n\) and \(a\mu_{Ra}\). In particular
\[
       \left|a\mu(b)+\frac{\log p^{\rm cl}(Ra,\theta R a)}{\theta R}\right|
                          \le C(1+k)/R                       \tag{LVII.12}
\]
uniformly in this family. We may decrease \(\theta\) to work for (XXXI.2) as well.

Along any subsequence with real offset tending to \(s_0\), choose integer spins tending to infinity whose offsets in (XXXI.8) tend to \(s_0\), possible by XXXI.3 including the endpoint selection. Use \(N',a',t'_0\) for the parameters of those spins. At each sufficiently large **fixed** \(k\), the classical defect in (LVII.12) and the quantum defect in (XXXI.2) now approach the same positive number by (XXXI.5), (XXXI.9) and (XVIIa.1). Therefore \(a\mu(b)-t'_0\Delta(S)\to0\), by sending \(k\) to infinity after this comparison. By (XXXI.11) the common limit is \(G_L(s_0)\). Finally (XI.1) gives
\[
             \frac{e^{2\pi b}}{b a}
               \longrightarrow\frac{e^{2\pi(H+s_0)}}{H m}.
\]
Comparing with (XXXI.11) shows that the limit defining \(C_{\rm sq}\) is \(e^{2\pi\bar A} C_{\rm Haldane}\), independently of the offset. Every sequence has a subsequence with converging offset, proving the assertion and (LVII.1).

**Numerical.** `diagnostics/mass_ratio.py` checks the sums, the cancellation in \(U_n\), the shift and the four-site calculation with and without field. For four sites, retain the sublattice spins \(2S-i,2S-j\) and sum the levels in XII.2. At zero field the leading shifted partition function is \(S e^4/(1-e^{-4})^2\), as one also obtains by the leading Riemann integral over \(j_{\rm total}/\sqrt S\) in that sum. With a field the script exponentiates the tridiagonal two-spin Hamiltonian at fixed total weight and uses the diagonal field in the product basis. The two free oscillators give one factor each of \(e^B(1-e^{-h})^{-1}(1+2B\coth(h/2))^{-1/2}\) by the \(p\) variance of LVII.2, integrating the derivative of the log in \(B\) from zero. The other two oscillators have \(Q_k=2N_k\). The first correction uses (LVII.4) with the displayed covariance at positive \(h\). The angular sums for these diagnostics are truncated for numerical work only. An initial test counting the zero-frequency energy twice gave an incorrect coefficient on four sites. The corrected \(1/(nB)\) in (LVII.6) is important even in the large-side limit. The finite transfer estimates use the tests of XVIIa and XXXI.

