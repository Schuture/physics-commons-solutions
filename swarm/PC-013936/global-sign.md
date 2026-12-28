# The sign of the discrepancy at arbitrary real fields

**Status.** Proved for the same Euler prescriptions. In addition to (25), for every finite real \(\lambda\ne0\),
\[
 \boxed{\qquad g<f_{\rm dyn},\qquad g<f_{\rm fixed}.\qquad}             \tag{G1}
\]
There is no all-order cancellation or later return to equality. The following proof also gives a monotone bound for the flow that does not involve its moving zero.

We use the notation of [thermodynamics.md](thermodynamics.md), [interval.md](interval.md) and [stationary.md](stationary.md). It suffices to consider \(\lambda>0\). Reflection in rapidity, exchange of \(L,R\) and reversal of both counting fields maps the negative case to the positive case with \(d\) changed to \(d e^\lambda\). This leaves the integrated current in (22) unchanged (both current and integration orientation reverse), likewise the fixed-sign expression. Equation (21) is symmetric under the exchange.

## 1. Global control of the flow

For any filling \(m\) under a common decaying envelope with finite first moment the LL velocity \(u=w_m/h_m\) is strictly increasing. In fact
\[
 h_m(k)u'(k)=2+\big\langle \partial_k K(k,q)\,m(q)h_m(q)[u(q)-u(k)]\big\rangle_q.
\]
The integral is nonnegative whenever \(u\) is nondecreasing, by the sign of \(\partial_kK\). Continue from filling zero to \(m\) along \(t m\). The functions \(u'\) depend continuously in sup norm on \(t\) and tend to 2 at large \(|k|\), uniformly in \(t\). To see the tail assertion use the convolution formulas for \(h,w-v\) and their derivatives. In the term \(k h'(k)\) write \(k=q+(k-q)\) inside the integral and use that \(K'\) and \(xK'(x)\) are bounded and vanish at infinity, with \(m h\) and \(q m h\) integrable uniformly. Thus a first loss of monotonicity is impossible since the displayed equation gives \(u'\ge2/\|h_m\|_\infty\) at any putative first point. This proof needs no smoothness of the input filling. In particular there is one simple zero of the numerator.

Use the actual field \(b\in[0,\lambda]\) for time along the flow in this file. Write \(l_b,m_b,H_b,W_b,\kappa_b\) for the log odds, filling, dressed 1, velocity numerator and its zero. The initial numerator solves
\[
 W_0=v+K[n_L(W_0)_+ + n_R\min(W_0,0)] .
\]
This contracts on bounded corrections to \(v\) since \(n_L\le n_R\). Also
\(W_0-w=R[(n_R-n_L)\min(W_0,0)]<0\) everywhere, so \(\kappa_0>0\).

For clarity, the flow starting here is globally well posed on any finite field interval. In each fixed sup ball of log-odds shifts from \(\ell\), use the distance
\[
 d_1(l,l')=\langle n(k)(1+|k|)|l(k)-l'(k)|\rangle .
\]
This ball is complete in the indicated metric up to equality almost everywhere. Dressing maps into \(H_b,W_b-v\) are Lipschitz from this metric to sup norm by the dressing difference identity and the common envelope bounds. So is the zero, by the velocity derivative bound just proved. The right side \(\operatorname{sgn}(W_b)H_b\) is bounded and Lipschitz into the same weighted \(L^1\) metric, since a change of sign only costs the length swept by the zero times a uniform constant. The integral equation therefore contracts on short time intervals using the uniform-in-time \(d_1\) distance on paths in a slightly larger ball. Its solution has a representative Lipschitz in the field in sup norm by boundedness of the integrand.

There is no blowup: the log odds are bounded above by the homogeneous log odds at density \(d_R e^{b/2}\). The latter start above \(l_0\) and solve \(\partial_b l= h_{N(l)}\) by (3). Dressing of 1 is order preserving, so the sup of the positive part of the difference is bounded by a constant times its time integral (compare first with the pointwise maximum in a bounded ball). Gronwall gives the upper bound. This bounds \(H_b\), hence also the magnitude of the log-odds change from below. The same argument works for any predetermined signs of magnitude at most one.

As in §2 of [stationary.md](stationary.md), \(\partial_b W_b=R_{m_b}[m_b(1-m_b)H_b|W_b|]>0\) for the flowing sign. Consequently \(\kappa_b\) is continuous and strictly decreasing. Each rapidity can switch at most once, from negative to positive.

## 2. Freezing the signs partway through the flow

Set \(A_b(k)=\int_0^b H_u(k)\,du\). This parameter is strictly increasing. For a freezing field \(t\in[0,\lambda]\), use the ordinary BFT path until \(t\), then continue to \(\lambda\) with the **sign** frozen at \(\operatorname{sgn}(k-\kappa_t)\) and the dressed charge still evolving. Let \(A^t\) be the final integrated dressed charge of this path. Its current log generator \(J(t)\) satisfies
\[
 A^t=\lambda+K C_t(A^t),\qquad J(t)=\langle v C_t(A^t)\rangle .          \tag{G2}
\]
Here \(C_t\) acts separately at each rapidity. As a function of the nonnegative integrated charge \(a\),
\[
 C_{t,k}(a)=\int_0^a N\!\left(l_0(k)+\int_0^z \omega_{t,k}(y)\,dy\right)dz .
\]
For \(k>\kappa_0\) take \(\omega=+1\), for \(k<\kappa_t\) take \(-1\), and in between switch from \(-1\) to \(+1\) at \(y=A_{\tau(k)}(k)\), where \(\kappa_{\tau(k)}=k\). Up to the switch the frozen and actual paths coincide. These formulas follow by changing the integration variable from the tilt to its integrated dressed charge in (22), then integrating the dressing equation. The scalar derivatives \(C'_{t,k}\) at \(A^t\) are the final fillings. On the relevant bounded interval in \(a\) they are all bounded by a common envelope \(N(\ell+C)\), so all secant inversions below are strict contractions after applying \(K\).

We claim \(J(0)<J(\lambda)=f_{\rm dyn}\). For \(t'>t\) we have \(C_{t'}\ge C_t\) and their difference is supported in \(\kappa_{t'}<k<\kappa_t\). At the old final arguments \(A^t\) this difference is strictly positive inside the strip. Indeed the old path agrees up to \(t\), and for \(t'\) close enough to \(t<\lambda\) the switch occurs before \(A^t\) because the remaining integrated charge is at least \(\lambda-t\). Strict positivity here and below ignores the point \(k=0\). Taking the secant \(m_{\rm sec}\) of \(C_{t'}\) between the two final arguments and transposing as in (28) gives
\[
 J(t')-J(t)=\left\langle w_{m_{\rm sec}}
                  \big[C_{t'}(A^t)-C_t(A^t)\big]\right\rangle .          \tag{G3}
\]
The numerator in (G3) tends uniformly to the one dressed by the final filling \(m^t=C_t'(A^t)\) of the frozen path as \(t'\downarrow t\). Indeed the difference of the integrated charges is \(O(|\kappa_t-\kappa_{t'}|)\) in sup norm by (G2), convolution of the bounded strip source and contraction. Outside the strip the secant thus differs from \(m^t\) by at most a constant times \(n|\kappa_t-\kappa_{t'}|\), and on the strip it is bounded. Apply the dressing difference identity. These estimates also prove continuity of \(J\).

At the freezing point the velocity numerator of the continued path obeys
\[
 w_{m^t}-W_t=R_{m^t}[(m^t-m_t)W_t]>0\quad(t<\lambda)
\]
because the frozen tilt increases occupations at positive \(W_t\) and decreases them at negative \(W_t\). Thus \(w_{m^t}(\kappa_t)>0\), and (G3) is strictly positive for sufficiently close \(t'>t\). The estimate is uniform on compact subintervals of \(0\le t<\lambda\), by the same continuity bounds. This proves the claim by subdivision and continuity at \(\lambda\).

## 3. Even the initially frozen flow is above the paired answer

Write \(a,b_{\rm pair}\) for the paired solution in (20), so \(a_\pm\ge\lambda\) and \(a_+\le a_-\) by the invariant set of (15). Write \(A=A^0\) in (G2). For \(k>0\),
\[
 C_{0,+}(u)=
 \begin{cases}
 -\Phi_R(-u),&0<k<\kappa_0,\\
 \Phi_L(u),&k>\kappa_0 ,
 \end{cases}
 \qquad C_{0,-}(u)=-\Phi_R(-u) .
\]
Here \(\Phi_j\) is defined in [memory.md](memory.md). The residual \(r=C_0(a)-b_{\rm pair}\) is zero except on \(0<k<\kappa_0\), where it is strictly positive. Indeed for \(0<z<a_+\), \(\ell_R-z>\ell_L+z\) since \(\delta=a_++a_-\ge2a_+\). Integrate the resulting inequality of fillings. With \(m_{\rm sec}\) the secant of \(C_0\) between \(a,A\) this gives
\[
 A-a=(1-Km_{\rm sec})^{-1}Kr\ge0,\qquad J(0)-g=\langle w_{m_{\rm sec}}r\rangle.
 \tag{G4}
\]

We verify positivity of the last weight on the strip. First \(0\le A\le\delta\), since iteration of (G2) at \(t=0\) preserves this interval: \(C_0(\delta)=\Phi_L(\delta)\), so the updated upper bound is \(\delta-\lambda\). Uniqueness among bounded solutions follows by the secant estimate. Also \(A_+\le A_-\). Indeed on \(0\le u\le\delta\),
\[
 \Phi_L(u)\le-\Phi_R(-u)
\]
by convexity of \(p\) between \(\ell_L,\ell_R\). Thus \(C_{0,+}(u)\le C_{0,-}(u)\), and the positive odd kernel preserves the ordering in the iteration. On the strip both \(C_0\)'s have derivative \(N(\ell_R-u)\), so the ordering of the arguments at both ends of the secant implies \(m_{\rm sec}(k)\ge m_{\rm sec}(-k)\). Outside the strip this inequality follows from \(A\ge a\), since the positive-side derivative is at least \(N(\ell_L+a_+)\), the negative-side derivative at most \(N(\ell_R-a_-)\), and those two numbers agree. Compare \(m_{\rm sec}\) with the even filling \(\tilde m(k)=m_{\rm sec}(-|k|)\). The dressing difference
\[
 w_{m_{\rm sec}}-w_{\tilde m}=R_{m_{\rm sec}}[(m_{\rm sec}-\tilde m)w_{\tilde m}]\ge0
\]
uses \(w_{\tilde m}>0\) on the positive half-line. This proves strict positivity in (G4) and completes the proof for BFT.

For \(f_{\rm fixed}\) replace \(C_{0,+}\) on the strip by \(\Phi_R(u)\). The residual at \(a\) is again positive on exactly that strip since \(n_R>n_L\). Thus \(A\ge a\) for this comparison as well. Now the positive-side secant is at least \(N(\ell_L+a_+)\) **everywhere** and the negative-side one at most \(N(\ell_R-a_-)\). The same argument proves the other inequality in (G1).
