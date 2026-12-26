# An improvement of the scalar lower bound

**Proved.** For each of the scalar dimensions, there are separable examples with
\[
 W_d(\delta)\ \ge\
        c\,\frac{\delta^2}{1+\ln\ln(2/\delta)},\qquad
     0<\delta\le 1/2,                                             \tag{Dg1}
\]
and cell sides at most \(C\delta^{-2}(1+\ln\ln(2/\delta))\) midgap wavelengths. The constants \(c>0,C<\infty\) here are existential. For explicit constants with a single log use [periods.md](periods.md). This is an additional lower result independent of the main upper bounds.

The idea is to trim unusually high peaks of the periodic potential in [periods.md](periods.md). To do so we need more than the one-point concentration used there. We show that the derivative from the straightened angles to the potential, in the Euclidean and mean-square norms, has operator norm at most the gap size times a power of a logarithm with high probability. This will give estimates for the Fourier coefficients of the trimmed part. The key analytic step controls phase accumulation on an interval using a derivative in the energy variable. In that estimate the leading integrand is **quadratic** in an error of a product formula. We also need a separate argument near the bottom of the spectrum.

All mathematical assertions in the proof sections below are **proved**. This proof uses [comb.md](comb.md) and [periods.md](periods.md) as indicated and no inverse theory beyond the arguments there.

## 1. The data and a deterministic estimate

Take exactly the curve obtained at the end of §4 of [periods.md](periods.md) with \(L=2^{55}N\), \(h=2/N\), \(N\) odd and tending to infinity. Keep the notation there, in particular the bottom \(E_0\), centers \(c_j\), widths \(w_j\), divisor coordinates \(\mu_j\), functions \(P,D,p,F=F(z,x)\) and \(R=D^2\). Use the exact potential \(U(x)=\mathscr W(\alpha+\omega x)\) of period \(L\), where the initial straightened angles \(\alpha\) are uniform on the \(N\)-torus. In the proof, \(b=\ln N\). Write \(X\lesssim Y\) for \(X\le C Y\) and \(X\preceq Y\) for \(X\le C b^C Y\), with fixed finite positive constants independent of \(N\), index, phase and all varying arguments in the specified ranges. All such estimates are for \(N\) sufficiently large. We distinguish estimates with a constant from those allowing a power of \(b\).

Put \(\mathfrak p(k)=p(E_0+k^2)\) for \(k\) in the first quadrant, and extend to the second quadrant by \(-\overline{\mathfrak p(-\bar k)}\). The two formulas join analytically across the positive imaginary axis since \(p\) is purely imaginary on the negative tail below \(E_0\) and extends analytically there from above. This also follows by its Taylor series there, and at zero by the expansion in square roots. Let \(V_0(s)=\Im\mathfrak p(s+i0)\). It is nonnegative, continuous, supported on the real slits \(E_0+s^2\in[l_j,u_j]\), positive inside them. We have
\[
 \mathfrak p(k)= k+\frac1\pi\int\frac{V_0(s)}{s-k}\,ds,\qquad
     V_0(s)\lesssim\sqrt h,\qquad
                 |s| V_0(s)\lesssim h\ln N.                      \tag{Dg2}
\]
The representation follows by the Cauchy integral for \(\mathfrak p-k\) and subtracting the reflected conjugate integral in the lower half-plane. Use (K3) at infinity and continuity at the edges.

Here are details of the two bounds. At an interior slit point \(s>0\), take the real part of the derivative in (Dg2). It vanishes there by the constant real part property on a gap. Thus
\[
            \operatorname{pv}\int_{\mathbb R}
                     \frac{V_0(s)-V_0(t)}{(s-t)^2}\,dt=\pi .
\]
To justify this, subtract \(V_0(s)\) from the numerator of the differentiated integral before taking the limit. The integral of the constant over the squared complex denominator is zero. On a symmetric small interval about \(s\) the linear Taylor term has vanishing real part in the integral by oddness and the quadratic remainder gives dominated convergence. All slit interiors are smooth. Immediately to the right of any positive slit is a segment of zero height of length \(\gtrsim h/s\), within distance \(O(h/s)\) of \(s\). Indeed use the edge spacings in §1 of the period proof, \(s\asymp\sqrt{jh}\) throughout slit \(j\) and rationalize the differences of square roots. This holds at the last slit too. At a point maximizing \(V_0\) the integrand is nonnegative, so \(s V_0(s)\lesssim h\) there, proving the unweighted bound.

Now take \(s>0\) maximizing \(|s| V_0(s)\). For \(s^2\le C_0 h\ln N\) the unweighted bound suffices, with \(C_0\) a fixed large constant. Otherwise on \([s/2,3s/2]\) replace \(V_0(t)\) by \(sV_0(s)/t\) for a lower bound on the integral. This comparison gives a contribution at least \(-C V_0(s)/s\) by Taylor expansion of \(s/t\) and oddness. We also gain at least \(c V_0(s)s/h\) by using the actual zero values on the indicated band inside that interval. Outside the interval the negative contribution has modulus bounded by \(C V_0(s)(\ln N)/s\), using \(V_0(t)\le sV_0(s)/|t|\) and support in \(\sqrt{.12h}\le|t|\le2\). With \(C_0\) sufficiently large this proves (Dg2).

In particular (K3) gives \(|M-E_0|\lesssim h b^2\) by integrating the height. For
\[
      -2\le\Re z\le 12,\qquad 0<\eta=\Im z\le 4,\qquad
                       k=\sqrt{z-E_0},
\]
we have
\[
 \left|\frac{P(z)k}{D(z)}-1\right|
      =|\mathfrak p'(k)-1|\lesssim h b^2/\eta .                 \tag{Dg3}
\]
Indeed on \(|s|\ge |k|/2\) use the weighted estimate and \(\int |s-k|^{-2}ds=\pi/\Im k\), with \(|k|\Im k\ge\eta/2\). On the complement use the total height integral and \(|k|^2\ge\eta\).

## 2. Product and initial-data bounds

We will use events of probability at least \(1-\exp(-b^3)\). The estimates constructing such events below give failure probabilities \(O(\exp(-2b^3))\) or smaller, allowing finite intersections. Define
\[
 g(z,x)=\frac{k F(z,x)}{D(z)},\qquad u(z,x)=\frac{F_x(z,x)}{2 F(z,x)} .
\]
Then simultaneously for all real \(x\) and for \(z\) in (Dg3) with \(\eta\ge h b^{20}\), on such an event
\[
            |g-1|\lesssim b^3\sqrt{h/\eta},\qquad
                |u|\preceq |k|\sqrt{h/\eta}.                    \tag{Dg4}
\]
Also, with
\[
 a_j(z)=\sqrt{z-E_0}\prod_{i\ne j}\sqrt{(z-l_i)(z-u_i)}
\]
using local analytic branches positive on gap \(j\), and \(K_j=\sqrt{jh}\), we have on the same event
\[
 \begin{split}
     |u(E_0,x)| &\preceq \sqrt h, \qquad
                        \|U\|_\infty\preceq\sqrt h,\\
 \frac1{h|a_j(z)|}\left(
        K_j |F|+|F_x|+K_j^{-1}
              \left|\frac{R+F_x^2/4}{F}\right|\right)
       &\preceq 1,\qquad |z-c_j|\le .45h .                      \tag{Dg5}
 \end{split}
\]
The last quotient is the polynomial from the proof of (B4), including at a zero of \(F\).

To prove this, at fixed \(x\) the law of the physical angles \(\phi\) is the full density of §4 of the period proof. If a real function of these angles has oscillations bounded by \(a_i^*\) on changing just coordinate \(i\), its centered exponential moment at \(s\) is at most
\[
                        \exp(2s^2\textstyle\sum_i (a_i^*)^2).
\]
Indeed the conditional comparison argument of §3 of the comb proof gives ranges of the successive conditional expectations bounded coordinatewise by \((I-C)^{-1}a^*\), with \(C\) the symmetric influence matrix for .76 in the period proof. To check this, on the remaining coordinates \(J\) after fixing coordinate \(i\), the vector of disagreement probabilities in that coupling is updated with upper bound
\[
 (I-(I-C_{JJ})/|J|)D+C_{Ji}/|J|.
\]
The iterated upper bound tends to \((I-C_{JJ})^{-1}C_{Ji}\), since the row sums of \(C\) are at most \(3/4\). Weight the vector by the corresponding oscillations and add \(a_i^*\). The nonnegative power series for the inverses gives the stated bound, including \(J\) empty. The Euclidean operator norm of the inverse is at most 4 by the row and column sums. Now use the scalar conditional moment bound of the comb proof.

Apply this to the real and imaginary parts of the log of \(g\), defined by summing the differences of logs of individual factors using upper-half-plane arguments. The coordinate oscillations are at most \(C h/|z-c_j|\) since \(\eta\ge h\), so the sum of squares is \(\lesssim h/\eta\) by the spacing. For instance sum first over \(|\Re z-c_j|\le\eta\), then over dyadic multiples. If \(B\) is this log minus its mean, we get tails \(4\exp(-c s^2\eta/h)\) for \(|B|>s\) by exponential Markov bounds. Also \(|\mathbb E\exp B-1|\lesssim h/\eta\) by integrating the tail against the bound \(|B|^2\exp|B|\) for the exponential remainder. But \(\mathbb E g=kP(z)/D(z)\) by the alternant identity in (K4). Thus
\[
                  g=\frac{kP(z)}{D(z)}
                             \frac{\exp B}{\mathbb E\exp B}.
\]
This proves the first estimate of (Dg4), except on probability \(4\exp(-c b^6)\) at a fixed point. The bound for \(U\) follows from §4 of the period proof, now with \(|M|\lesssim hb^2\).

We spell out the remaining steps since a deterministic bound polynomial in \(N\) would be insufficient. On the event of this product estimate, for \(|z-c_j|\le .45h\),
\[
             b^{-C}\lesssim
 \frac{\prod_{i\ne j}|z-\mu_i|}{\prod_{i\ne j}|(z-l_i)(z-u_i)|^{1/2}}
                           \lesssim b^C .                       \tag{Dg6}
\]
Compare with \(z_*=c_j+i h b^{20}\) where \(g\) is close to 1, and remove factor \(j\), which is bounded above and below there. For \(1\le |i-j|\le 4 b^{20}\) each log modulus ratio has magnitude at most \(C/|i-j|\) at either point, using the separation and \(.45+.38<1\) with the small shifts of centers. The sum is \(O(\ln b)\). For the rest, the log ratio changes by at most \(C b^{20}/|i-j|^2\) by differentiation along the segment, with sum \(O(1)\). This proves (Dg6). Consequently the angular speeds in (B2) are bounded by \(C b^C K_i\).

Conditional on all the \(\mu_i\) at a fixed \(x\), the signs of \(\sin\phi_i\) are independent fair signs by the density formula. The values \(\mu_i'\) thus have independent signs and absolute values at most \(C b^C h K_i\) when (Dg6) holds there for all \(i\). For the complex sum
\[
                       2u=-\sum_i\frac{\mu_i'}{z-\mu_i}
\]
use the same elementary exponential moment argument for independent signs, in real and imaginary parts. In the region of (Dg4) the sum of squares of the bounds for the terms is
\[
           \preceq\sum_i \frac{h^2 i h}{|z-c_i|^2}
                            \preceq |k|^2 h/\eta .
\]
For this, \(ih\lesssim |k|^2+|z-c_i|+h\) and \(\sum |z-c_i|^{-1}\lesssim b/h\). On the circle \(|z-c_j|=.45h\), the corresponding sum is \(\preceq K_j^2\) using distances \(\gtrsim h(1+|i-j|)\) to the divisor points. At \(E_0\) it is \(\preceq h\). Take \(b^3\) times the square root in each case, giving tails \(O(\exp(-c b^6))\) for violation with the size bounds in force. Here one conditions only at a single point, without conditioning the signs on any event involving the rest of the trajectory.

All pointwise estimates just made are simultaneous with probability as specified. For clarity, take meshes of spacing at most \(N^{-100}\) in one period and in the indicated rectangles or circles, including their boundaries. The number of mesh points is polynomial. Interpolation of \(\log g\) on the rectangle, and the estimate for \(U\), follow from the global polynomial speed bound in §4 of the period proof and the distances to the real factors. Apply (Dg6) at every \(x\) thereafter. For \(u\) the unconditional Lipschitz constants on the indicated sets are also at most \(N^{30}\) for large \(N\). In fact \(|\Psi_i|\le24N^2\), each partial derivative of \(\log\Psi_i\) is \(O(N^2)\) by differentiating (B2) using distances \(\gtrsim h\) for other gaps and to the bottom, and \(|\mu_i''|=O(N^8)\) follows. On the circles centered at \(c_j\), (Dg6) gives both upper and lower bounds within powers of \(b\) for \(|K_j F/(h a_j)|\) since \(|z-\mu_j|\asymp h\). Use \(F_x=2uF\), \(|R|\lesssim h^2 |a_j|^2\) there. The maximum modulus bound applied to each analytic quotient extends the estimates into the disk and proves (Dg5). The maximum modulus bound follows also by the local mean identity from the Taylor series.

## 3. Accumulated phase

For any interval \(I\) of length \(r\), use \([f]_I\) for its right minus left endpoint values. We first have on the event above
\[
             \left|\int_I (U-E_0)\right|\preceq \sqrt h+r h.    \tag{Dg7}
\]
Indeed \(u(E_0,x)\) is real and solves \(u_x+u^2=U-E_0\) by (B4), so (Dg5) gives (Dg7). In the upper half-plane define
\[
      s=i k/g,\qquad m_\pm=u\pm s,\qquad
                         q(z)=\int_I(s-i k)\,dx .
\]
By (B4) and \(s_x=-2us\) these satisfy \((m_\pm)_x+m_\pm^2=U-z\). For \(z=E+i\eta,\ E_0\le E\le 6,\ 4 h b^{20}\le\eta\le1\) we claim
\[
     |q(z)|+\left|\int_I u(z,x)\,dx\right|
                   \preceq\sqrt{h/\eta}+\frac{r h}{|k|}.         \tag{Dg8}
\]
For \(u\) this follows from taking the small log of \(g\), since \(2u=g_x/g\). At \(\eta=1\) apply the integrated Riccati equation to \(v=m_+-ik\). We have
\[
                2ik\int_I v=\int_I (U-E_0)-[v]_I-\int_I v^2 .
\]
By (Dg4) and (Dg7) the right side is \(\preceq\sqrt h+r h\), proving the initial bound for \(q\).

For the continuation, write a dot for the analytic derivative in energy. Direct differentiation gives
\[
       \left(\frac{\dot m_\pm}{2s}\right)_x
                       =-\frac1{2s}\mp\dot m_\pm.
\]
Subtracting the resulting integral formulas for \(\dot m_\pm\) and dividing by two gives
\[
 \dot q= \frac{i}{2k}\int_I(g-1)\,dx
                          -\left[\frac{\dot u}{2s}\right]_I ,
 \qquad
 \frac{d}{dz}(k q)
       =\frac i2\int_I\frac{(g-1)^2}{g}\,dx
                         - k\left[\frac{\dot u}{2s}\right]_I .   \tag{Dg9}
\]
For the last equality use \(q=ik\int_I(g^{-1}-1)\). The integral on the right is \(\preceq r h/\eta\). The boundary term is \(\preceq |k|\sqrt{h/\eta}/\eta\) by the Cauchy derivative formula for \(u\) on a circle of radius \(\eta/2\) and (Dg4). Integrate vertically from height 1 down to \(\eta\). The endpoint error integrates to at most a power of \(b\) times
\(\sqrt{E-E_0}\sqrt{h/\eta}+\sqrt h\), using \(|\sqrt{E-E_0+i y}|\lesssim\sqrt{E-E_0}+\sqrt y\). Divide by \(|k|\) to obtain (Dg8).

## 4. Real transfer matrices and a Fourier estimate

Let \(E=E_0+K^2\) with \(0<K\le2\). In the coordinates \((\psi,\psi'/K)\) write \(T_E(y,x)\) for the transfer matrix of \(-\psi''+U\psi=E\psi\), and \(T_E^0\) for the same with \(U=E_0\) constant. The latter is a rotation with angle \(-K(y-x)\). For some fixed sufficiently large \(C_1\), on the above event, whenever
\[
         r\ge 4/K,\qquad h r/K\le b^{-C_1},\qquad
                             |y-x|\le r ,
\]
we have
\[
                 \|T_E(y,x)-T_E^0(y,x)\|
                            \preceq\sqrt{h r/K}.                 \tag{Dg10}
\]
In particular the error can be made \(o(1)\) in this range by fixing \(C_1\) large enough.

To see this, take \(z=E+i\eta,\ \eta=K/(2r)\), so \(\eta\le1\) and \(|k|\asymp K\) for \(k=\sqrt{z-E_0}\). For complex energies keep the **same real** coordinate scale \(K\). The solutions with data \((1,m_\pm(z,x)/K)\) at \(x\) have data at \(y\) equal to
\[
              (1,m_\pm(z,y)/K)\exp\!\left(\int_x^y m_\pm\right)
\]
by the Riccati equation. The two columns without the exponentials at either endpoint differ from \((1,\pm ik/K)\) by \(\preceq\sqrt{h r/K}\) by (Dg4). Their inverses as two-column matrices are uniformly bounded by the choice of \(C_1\). By (Dg8) the exponent differs from \(\pm ik(y-x)\) by \(\preceq\sqrt{hr/K}\), since \(hr/K\le1\). The real parts of the free exponents are bounded absolutely by \(\eta r/K\). This proves the estimate for \(T_z-T_z^0\) on every subinterval, and both complex transfers are bounded by an absolute constant. The choice of \(C_1\) here depends only on previous fixed estimates.

Use variation of constants to change energy by \(-i\eta\), a perturbation of the first-order generator of norm \(\eta/K\). For \(y\ge x\) the transfer is \(T_z\) plus the integral from \(x\) to \(y\) of \(T_z(y,t)\) times this perturbation times \(T_E(t,x)\). The series obtained by insertion has the factorial bounds from integrating over ordered times. Compare the two series for the actual and constant potentials by telescoping products of \(j+1\) factors \(T_z\) or \(T_z^0\) in the term of degree \(j\). This costs the supremum of the complex transfer difference times
\(\sum_{j\ge0}(j+1)(C\eta r/K)^j/j!\), a bounded factor. Decreasing times work identically. This proves (Dg10).

We record a consequence of a local estimate that permits a single global Fourier bound. Suppose \(v\) is periodic, or periodic up to a constant phase of modulus one, with period \(L\). Use the mean-square norm on that interval (integrals normalized by \(1/L\)), with orthonormal frequencies \(\xi=(2\pi m+\theta)/L\) according to the phase. If on **each** interval of length \(2/\Delta\) it differs in supremum norm by at most \(B\) from some linear combination of \(\exp(\pm i a x)\), then
\[
       \sum_{\min(|\xi-a|,|\xi+a|)\ge\Delta}
                            |\widehat v(\xi)|^2\lesssim B^2 .    \tag{Dg11}
\]
For \(0\le y\le1/\Delta\) use \(v(x+2y)-2\cos(ay)v(x+y)+v(x)\), of modulus at most \(4B\). By Parseval the squared Fourier multiplier equals
\[
        |e^{i(\xi-a)y}-1|^2 |e^{i(\xi+a)y}-1|^2 .
\]
Its mean in \(y\) on this interval is bounded below by an absolute positive constant in the indicated region. For \(|q|\ge1\) the fraction of \([0,1]\) with \(|e^{iqs}-1|<.02\) is at most \(1/5\), by counting intervals of radius \(.04\) about multiples of \(2\pi\) in the argument interval of length \(|q|\). Apply this twice and integrate, proving (Dg11).

## 5. Derivative in straightened angles

Write \(D_\alpha U\) for the derivative of the entire potential as a function of its initial straightened angles. Then
\[
 \mathbb P\left\{\|D_\alpha U\|_{\ell^2_N\to L^2(dx/L)}
                                      \le C b^C h\right\}
                                 \ge1-\exp(-b^3) .                \tag{Dg12}
\]
At arbitrary phases the norm is at most \(N^{20}\) for large \(N\). The last bound follows from the inverse interpolation formula in §2 of the comb proof, with the enclosing intervals of width \(.76h\) and \(\mu_i-E_0\ge .12h\) as in §4 of the period proof.

Here are the details giving the much smaller bound on the event of §§2–3. Let \(v_j=h^{-1}\partial_{\alpha_j} U\). The identity
\[
              v_j(x)=(-1)^{N-j}\int_{l_j}^{u_j}
                      \frac{F_x(t,x)}{h a_j(t)}
                         \frac{dt}{\pi Y_j(t)}                  \tag{Dg13}
\]
follows by polynomial interpolation. Indeed \(\partial_{\phi_i} W=w_i\sin\phi_i\) and \(F_x(\mu_i,x)=(-1)^{N-i} w_i\sin\phi_i\, a_i(\mu_i)\) by (B2). Thus the row of coefficients of the polynomial \(F_x\) multiplied by the matrix \(Q(\phi)\) of (B5) is the derivative row of \(W\). Right multiplication by \(Q^{-1}T\), the inverse angle derivative, proves the identity.

For fixed real \(t\) in gap \(j\) the symmetric matrix
\[
    S(t,x)=
     \begin{pmatrix}F&F_x/2\\ F_x/2&(R+F_x^2/4)/F\end{pmatrix}
\]
satisfies \(S_x=A S+S A^t\) for \(A=\left(\begin{smallmatrix}0&1\\ U-t&0\end{smallmatrix}\right)\) by (B4) and its derivative, including at removable zeros. With \(K=\sqrt{t-E_0}\asymp K_j\), conjugate on both sides by \(\operatorname{diag}(\sqrt K,1/\sqrt K)\) and divide by \(h a_j(t)\). The resulting matrix has norm \(\preceq1\) by (Dg5). It evolves by \(T_t\) on the left and its transpose on the right, by the equation or uniqueness of the initial value problem. For a rotation with angle \(-K(y-x)\) the off-diagonal entry of this evolution is a linear combination of the sine and cosine at \(2K\), with coefficients bounded by twice the initial norm.

Consequently, on any interval of length \(2/\Delta\) with \(0<\Delta\le K_j\), \(v_j\) is approximated by a linear combination at frequencies \(\pm a_j^*\), \(a_j^*=2\sqrt{c_j-E_0}\), with uniform error
\[
                               \preceq\sqrt{h/(K_j\Delta)}.
\]
Indeed use \(r=C/\Delta\) for a fixed large constant in (Dg10). When the smallness condition fails the claimed error covers the trivial bound from (Dg5), by increasing the logarithmic exponent. Otherwise the change of frequency from \(2K\) to \(a_j^*\) costs an additional \(O(h/(K_j\Delta))\) times the size bound, since \(|t-c_j|\le h\). Measure the phase from the start of the interval and integrate the resulting coefficients in (Dg13).

To prove (Dg12), group \(K_j\) dyadically in \([K_0,2K_0)\). The number in the group is \(\lesssim K_0^2/h\) for nonempty groups. The \(a_j^*\) there are spaced by \(\gtrsim h/K_0\) by the edge estimates. Arrange the Fourier coefficients of \(v_j\) as the columns of a matrix. For the entries at distance less than \(h/K_0\) to the two frequencies, each row has a bounded number of entries, and each column has Euclidean norm \(\preceq1\) by (Dg5), (Dg13). At dyadic distances \([\Delta,2\Delta)\) from \(h/K_0\) up to \(K_0\), there are at most \(C K_0\Delta/h\) entries per row, and each column there has norm \(\preceq\sqrt{h/(K_0\Delta)}\) by (Dg11). The same estimates with \(\Delta=K_0\) cover all remaining larger distances by counting the whole group. If \(h/K_0>K_0\), use the bounded group size throughout. For a matrix with at most \(m\) entries per row the operator norm is at most \(\sqrt m\) times the largest column norm by Cauchy–Schwarz in each row and summation. Thus each piece has norm bounded by a power of \(b\), and the \(O(b^2)\) pieces prove (Dg12).

## 6. Trimming estimates

For a periodic function of \(x\), \(\|\cdot\|_2\) in the rest of this proof uses \(dx/L\), and Fourier coefficients use that normalization. Use two small frequency thresholds
\[
                     B=b^{-D_1},\qquad T=b^{-D_2},
              \qquad 1\ll D_1\ll D_2 .
\]
We choose fixed powers in this order. A third fixed power \(D_3\) can then be arbitrarily large. We show there is a phase satisfying the preceding estimates and a smooth real periodic correction \(Z\) for which
\[
 \begin{split}
     \|U+Z\|_\infty &\lesssim_{D_3} \sqrt{h\ln b},\qquad
                    \|Z\|_\infty\preceq\sqrt h,\\
     \widehat Z(\xi)&=0\quad (|\xi|\le B),\qquad
                \sup_{|\xi|\le 12}|\widehat Z(\xi)|\le h b^{-D_3},
             \qquad \|Z\|_2\le \sqrt h\,b^{-D_3},\\
     \sup_{a\in\mathbb R}
        \left(T\int_a^{a+1/T}|Z|^2\,dx\right)^{1/2}
                             &\le \sqrt h\, b^{-4D_1}.          \tag{Dg14}
 \end{split}
\]
The exponent in \(\|Z\|_\infty\preceq\sqrt h\) can be fixed before choosing the \(D_i\). We will need \(D_1\) larger than that exponent.

We use an elementary moment inequality for real smooth functions on the product Haar torus of straightened angles,
\[
             \|f-\mathbb E f\|_{L^p}
                   \le 2p\ \big\|\,|\nabla_\alpha f|\,\big\|_{L^p},
                 \qquad p=2^j,\quad j\ge1 .                     \tag{Dg15}
\]
At \(p=2\), Parseval gives constant 1 since nonzero lattice frequencies have length at least one. For centered \(f\) apply this variance inequality to \(|f|^{p/2}\) at \(p\ge4\). The \(p\)-th moment of \(f\) is at most
\(\|f\|_{p/2}^p+(p/2)^2\|f\|_p^{p-2}\||\nabla f|\|_p^2\) by Hölder. Dividing by \(\|f\|_p^{p-2}\) when nonzero proves (Dg15) by induction and monotonicity of norms. Apply to real and imaginary parts in the complex case. For the norm functions used below one may first replace a square root of \(v\ge0\) by \(\sqrt{v+\epsilon}\) and take a limit with unchanged gradient estimates.

Let \(a=A\sqrt{h\ln b}\) with \(A\) a sufficiently large fixed constant depending on \(D_3\). Write \(\chi_a\) for a smooth real cutoff of the values, equal to the identity on \([-a,a]\), bounded by \(2a\), with \(0\le\chi_a'\le1\) and constant on the two tails beyond \(2a\) and \(-2a\). Integrating a smooth even function with values between zero and one, equal to one up to radius \(a\) and zero from radius \(2a\), suffices. Define \(J=\chi_a(U)-U\) and \(J_0=\chi_{a/4}(U)-U\). By the centered one-point bound in §4 of the period proof and \(|M|\lesssim h b^2\), we can ensure
\[
        \mathbb E |J(x)|^2+\mathbb E |J_0(x)|^2
                                  \le h b^{-10D_3}
\]
uniformly by increasing \(A\). For instance integrate the tail of \(|U|\) above \(a/4\) and use \(|J|,|J_0|\le |U|\) there. The \(L^2(dx/L)\) norms of either \(J\) or \(J_0\), as scalar functions of \(\alpha\), have gradient bounded by the operator norm in (Dg12). This follows by the chain rule and \(|\chi'_a-1|\le1\). With \(p\) dyadic in \([b^{7/4},2b^{7/4}]\), the \(L^p\) norm of these gradient bounds is \(\preceq h\). The exceptional event contributes at most \(N^{20}\exp(-b^3/p)\). By (Dg15) and Markov's inequality, except on probability \(O(\exp(-c b^{11/4}))\),
\[
               \|J\|_2+\|J_0\|_2\le \sqrt h\, b^{-3D_3}.
\]
Indeed their means are at most \(\sqrt h b^{-5D_3}\) and the centered moment norms are bounded by \(h\) times a fixed power of \(b\). At this event the fraction of the period with \(|U|\ge a\) is at most \(4\|J_0\|_2^2/a^2\le b^{-6D_3}\), since \(|J_0|\ge a/2\) there.

For each Fourier coefficient of \(J\) the Euclidean gradient bound therefore improves to \(\preceq h b^{-3D_3}\) by Cauchy–Schwarz on the support of \(\chi_a'(U)-1\) and (Dg12). Here the hidden exponent is that of (Dg12), independent of \(D_3\). The same bound holds in \(L^p\) for \(p\) dyadic in \([b^{3/2},2 b^{3/2}]\), since \(N^{20}\exp(-c b^{11/4}/p)\) is smaller than every fixed power of \(1/N\). Every nonzero coefficient has mean zero by translation invariance of the law. Formula (Dg15) and Markov's inequality give
\[
                |\widehat J(\xi)|\le h b^{-2D_3}
                     \qquad(0<|\xi|\le12)
\]
simultaneously with probability tending to one. In fact taking \(e\) times the moment bound for each real and imaginary part costs failure probability at most \(2e^{-p}\) per coefficient, and there are \(O(N)\) of them.

We remove small frequencies from the correction. Let \(\mathcal K_B\) be the Fourier multiplier \(m(\xi/B)\) with a fixed smooth real even function \(0\le m\le1\), equal to 1 on \([-1,1]\), zero outside \([-2,2]\). The convolution kernel in normalized measure has \(L^2\) norm \(O(\sqrt{LB})\) and \(L^1\) norm \(O(1)\). The former follows by Parseval. For the latter the kernel at \(x\in[-L/2,L/2]\) is bounded by \(C LB/(1+B^2 x^2)\), by counting terms and using two summations by parts. Indeed the sum of absolute second differences of the multiplier is \(O(1/(LB))\) by the bounded second derivative, giving this bound away from the origin after division by \(|1-e^{2\pi i x/L}|^2\).

At each \(x\), the phase gradient of \(\mathcal K_B J(x)\) has \(L^p\) norm \(\preceq h\sqrt{LB}\) for \(p\) as above, by this \(L^2\) estimate and (Dg12) without any support gain. Its mean as a function of the phases is \(\mathbb E J(x)\), bounded by \(\sqrt h b^{-5D_3}\). The local root mean square \((T\int_x^{x+1/T}|J|^2)^{1/2}\) has gradient bound of \(L^p\) norm \(\preceq h\sqrt{LT}\) by restricting the mean-square estimate to the interval. The mean of this local quantity is also at most \(\sqrt h b^{-5D_3}\). Apply (Dg15) to both estimates. The hidden powers of \(b\) in the centered estimates are independent of all three chosen exponents. First choose \(D_1\) sufficiently large, then \(D_2\) sufficiently large given \(D_1\), then \(D_3\) sufficiently large given both. We get, with probability tending to one,
\[
 \|\mathcal K_B J\|_\infty\le\sqrt h,\qquad
 \sup_x \left(T\int_x^{x+1/T}|J|^2\right)^{1/2}
                         \le\sqrt h\, b^{-5D_1}.
\]
For uniformity use the \(e^{-p}\) tail on a mesh of size \(N^{-10}\) in one period. Both quantities are Lipschitz in \(x\) with constant \(O(N^2)\) by the derivative bound of §4 of the period proof, translation under the kernel and triangle inequality on the interval. These estimates have room for interpolation by increasing the exponents in the stated order.

Take \(Z=J-\mathcal K_B J\). The local bound persists up to an absolute factor by the kernel \(L^1\) bound and triangle inequality. The other claims of (Dg14) now follow from \(U+Z=\chi_a(U)-\mathcal K_B J\), the multiplier and the estimates above. In particular the exponent needed for the crude supremum bound on \(Z\) is determined by (Dg5) and the absolute kernel bound. Fix one phase realizing all these estimates, including (Dg10).

## 7. Stability of the spectral grid

Let \(\mathcal E\) denote the closed allowed set for the tuned curve, with bottom \(E_0\) and open gaps \((l_j,u_j)\) removed above it. For \(E\le3/2\) with \(\operatorname{dist}(E,\mathcal E)\ge h/100\), we show
\[
                       E\notin\sigma(-\partial_x^2+U+Z).         \tag{Dg16}
\]
On every Bloch fibre, the untrimmed operator \(H_U=-\partial_x^2+U\) has inverse at \(E\) of norm at most \(100/h\) by (B3) for the variable curve and continuity of the fibres on finite Fourier vectors, as in §2 of [winding.md](winding.md). Equivalently, (B4) and the skew-expression proof work with quasiperiodic boundary conditions, with matching derivatives of all orders for the smooth eigenfunctions. The fibre operators have compact resolvent since the free diagonal does and the perturbation is bounded. We prove invertibility with bounds uniform in the Floquet angle, which suffices by the Fourier decomposition in NOTES.md.

### Low energies

Suppose \(E\le T^2/10\). In the decomposition into free frequencies of modulus at most \(T\) and above \(T\), the high part of \(-\partial_x^2-E\) is bounded below by \(9T^2/10\). With either potential \(U\) or \(U+Z\) this block remains invertible with norm of the inverse at most \(2/T^2\) for large \(N\), by (Dg5) and (Dg14). In the Schur complement on the low subspace, the linear change is zero because \(B>2T\). Expand the high inverse through its free term. For either potential the remainder in the complement is bounded by
\[
              C(\|U\|_\infty+\|Z\|_\infty)^3 T^{-4}=o(h)
\]
by the resolvent identity. For the quadratic difference, \(Z\) maps the low subspace into frequencies of modulus at least \(B-T\), so the free inverse there has norm \(O(B^{-2})\). Moreover, with \(\Pi\) the low projection,
\[
         \|Z\Pi\|\lesssim\sqrt h\, b^{-4D_1}.
\]
Indeed partition a period into intervals of lengths between \(1/(2T)\) and \(1/T\). On each such interval the squared maximum of a low function \(f\) is bounded by \(C(T\int |f|^2+T^{-1}\int|f'|^2)\) with the integrals on that interval, by comparison with a point below the root mean square and integration of \(f'\). Multiply by the local integral of \(|Z|^2\) from (Dg14), sum and use \(\|f'\|_2\le T\|f\|_2\). Thus the difference at quadratic order has norm at most
\[
          C B^{-2}\|Z\Pi\| (2\|U\|_\infty+\|Z\|_\infty)=o(h)
\]
by the choice of \(D_1\). The old Schur complement has inverse of norm at most \(100/h\) because that inverse is the compression of \((H_U-E)^{-1}\), as one sees by solving first for the high component. The new complement stays invertible by a geometric series. Back substitution gives uniform invertibility on the full fibre. The case of an empty low block is included.

### Remaining energies

For \(T^2/10\le E\le3/2\), use instead the exact eigenbasis of the fibre of \(H_U\). We give the needed bounds on its vectors \(f_\nu\), normalized in \(L^2(dx/L)\), with eigenvalues \(\lambda_\nu\) in \(I=[T^2/20,4]\). In this entire argument the powers implicit in \(\preceq\) can depend on \(D_2\) but are independent of \(D_3\). We have
\[
  \|f_\nu\|_\infty+\sum_{|\xi|\le5}|\widehat f_\nu(\xi)|
                     \preceq1,\qquad
       \left(\sum_{|\xi|>5}|\widehat f_\nu(\xi)|^2\right)^{1/2}
                     \preceq\sqrt h,\qquad
          \sum_{\lambda_\nu\in I}\frac1{|\lambda_\nu-E|}
                     \preceq 1/h .                              \tag{Dg17}
\]
For the transfer estimate when \(\lambda_\nu\) is at 4 and \(E_0<0\), one may use the proof of (Dg10) for \(K\le 2.1\), still within the ranges in (Dg3)–(Dg9) and with \(\eta<1\).

First \(K=\sqrt{\lambda_\nu-E_0}\gtrsim T\). Take \(r_0=1/(h b^{C_2})\) with \(C_2\) sufficiently large given \(C_1,D_2\). Then (Dg10) holds with error \(o(1)\) on all intervals of length at most \(r_0\). At any \(x\), the Euclidean norm of \((f_\nu,f_\nu'/K)(x)\) is bounded by \(C\sqrt{L/r_0}\). In fact the first component of the freely rotated vector has integral of its modulus squared over \([x,x+r_0]\) at least \(r_0/3\) times the squared norm of the initial vector, by integrating sine and cosine and using \(r_0 K\to\infty\). The actual first component has the same lower bound with \(1/4\) by the uniform error estimate. Its integral is at most \(L\), since \(r_0\le L\) and the modulus is periodic. This proves the supremum estimate.

By (Dg10) on intervals of length \(2/\Delta\), for \(0<\Delta\le K\), and (Dg11), the \(\ell^2\) Fourier tail at distance at least \(\Delta\) from \(\pm K\) is \(\preceq\sqrt{h/(K\Delta)}\), using \(r=4/\Delta\) and the trivial norm bound when the smallness condition fails. Frequencies at distance less than \(h\) have bounded count since \(Lh=2^{56}\). At dyadic distances \([\Delta,2\Delta)\) from \(h\) through \(K\) there are at most \(C L\Delta\) frequencies. By Cauchy–Schwarz their \(\ell^1\) contribution per distance group is \(\preceq1\). For the rest up to modulus 5 use the tail at \(K\) and the bound \(O(L)\) on their count. This proves the finite Fourier sum estimate. Above 5 the free equation with right side \(-Uf_\nu\) gives the squared-sum estimate directly.

For the last claim, every subinterval of \(I\) of length at most \(h\) contains at most \(C L/r_0\) eigenvalues with multiplicity. Partition the period into at most \(2L/r_0\) intervals of length at most \(r_0\). On the indicated spectral space record the two Cauchy data at each left endpoint. If all vanish for \(f\), solve the inhomogeneous equation at one energy \(\lambda\) of the subinterval with forcing \((H_U-\lambda)f\). Variation of constants on each interval and (Dg10) bound its \(L^2\) norm there by \(C r_0/T\) times the norm there of the forcing, since the second coordinate is scaled by \(1/K\). Summing squared estimates gives
\[
              \|f\|_2\le (C r_0 h/T)\|f\|_2,
\]
so \(f=0\). This proves the count by injectivity. Sum the reciprocals using this count, the distance \(h/100\) from \(E\), and the harmonic series up to \(O(1/h)\) to finish (Dg17).

For \(\lambda_\nu,\lambda_\mu\in I\),
\[
           |\langle f_\nu,Z f_\mu\rangle|
                             \le C b^{C-D_3} h .                 \tag{Dg18}
\]
For the pieces of both vectors with frequency at most 5 use the \(\ell^1\) bounds and the Fourier estimate of (Dg14). For a remaining term pair a high tail of one vector with \(Z\) times either a full vector or the low-frequency part of the other. Use \(\|Z\|_2\) from (Dg14) and the supremum bound for that other factor from (Dg17), also valid for the low part by its \(\ell^1\) bound. This proves (Dg18).

Eliminate the complementary spectral space outside \(I\) in the perturbed operator. Its inverse at \(E\) has norm at most \(40/T^2\) because of the separation and \(\|Z\|_\infty=o(T^2)\). The new Schur term between each pair costs at most
\[
                 (40/T^2)\|Z f_\nu\|_2\|Z f_\mu\|_2
                                \le C b^{C-2D_3}h
\]
by (Dg14) and (Dg17). Weight the resulting complement on \(I\) on each side by \(|\lambda_\nu-E|^{-1/2}\). The unperturbed term is a diagonal sign matrix, and the perturbation has norm at most \(C b^{C-D_3} h\sum_{\lambda_\nu\in I}|\lambda_\nu-E|^{-1}=o(1)\). The norm estimate follows by Cauchy–Schwarz, and \(D_3\) is taken larger than the fixed exponents. This proves uniform invertibility by back substitution and finishes (Dg16).

## 8. Conclusion

All one-dimensional spectral points up to \(3/2\) for \(U+Z\) are within \(h(1/8+1/512+1/100)<9h/64\) of \(h\mathbb Z\) by (Dg16). The norm bound in (Dg14) allows us to take \(N\) the first odd integer at least
\[
                     C_3\delta^{-2}(1+\ln\ln(2/\delta))
\]
for a sufficiently large fixed \(C_3\) and all sufficiently small \(\delta>0\). Indeed \(\ln\ln N=O(1+\ln\ln(2/\delta))\) with an absolute comparison constant for sufficiently small \(\delta\) after fixing \(C_3\). This ensures \(3\|U+Z\|_\infty\le .9\delta\). Now §6 of the comb proof gives a scalar gap with relative width at least \(h/16\) and sides at most \(L\) in midgap wavelengths. This proves (Dg1) and the claimed length bound for small contrasts. The remaining compact range follows from the explicit logarithmic bounds of the period proof by adjusting the two existential constants.

## 9. Checks and limitations

**Numerical.** The following small tests have corresponding files in output.

- check_divisor.py tests the slit representation and height bounds, finite Gibbs law and moment bounds, symmetric-matrix evolution, derivative formula for the angles, endpoint Riccati identity and the phase derivative cancellation. Low-order quadrature was insufficient for the complex derivative at a height of .05. I increased the order, and also the time quadrature for (Dg9).
- check_modulation.py tests complex and real transfer comparisons, the Fourier multiplier argument, the dyadic estimates and the actual matrix of angle derivatives in short periodic models. For \(N=2,3,5,9\) the observed operator norm divided by \(h\) ranged from .64 to .83. These periods are much shorter than those of the proof.
- check_clipping.py tests the moment recursion, trimming gradients, Fourier support and local means, low and high Schur complement estimates and sampled Bloch matrix elements. In these small examples the tests use a continuously differentiable cutoff and fixed thresholds. They check estimates, with no claim that the asymptotic smallness required to preserve a gap holds for those parameters.

**Heuristic / limits.** To reach a lower bound with no logarithmic loss by trimming, one would need to control the effect of a correction supported on a small but fixed fraction of the period. The absolute sums over the exact basis in §7 and the simultaneous concentration bounds in §6 presently use arbitrarily high fixed powers of the logarithm in the smallness estimates. This is why the cutoff height retains a factor of \(\sqrt{\ln\ln N}\). No square-order lower bound is deduced here.
