# A single cutoff and the order of limits for cumulants

**Status.** Proved for (7). These results strengthen (16) and justify taking any fixed number of counting-field derivatives of (19). In particular the answer predicts individual cumulant slopes even if one differentiates the **finite-aspect-ratio** Euler functional first.

## 1. The only possible order patterns

For \(X,T>0\) let \(L=X/(4T)\), \(i_q(k)={\bf1}_{k>q}\) on the positive axis. Use \(a^q,b^q\) from (13), (15) with this choice, including \(q=0,\infty\). To avoid ambiguity \(q=\infty\) is the all-overlap choice, denoted by a superscript 0 in §5 of [interval.md](interval.md), and \(q=0\) is the all-gap choice. Then
\[
 \boxed{\qquad \frac{{\cal F}}{4T}=\max_{0\le q\le\infty} J(q),\qquad
 J(q)=\big\langle(L+k)b^q(k)\big\rangle .\qquad}                         \tag{D1}
\]
For a nonzero real field every maximizer is interior.

The key observation concerns **any** trial profile, even before optimizing. Define
\[
 D(k)=B(-k)-A(k),\qquad
 m(k)=\frac{H_k(B(-k))-H_k(A(k))}{D(k)}
\]
with \(m=0\) if the denominator vanishes. This is a true average in \([0,1]\) because of the shared pair field. Reflect the equation for \(B\) in (9) and subtract the equation for \(A\). The result is
\[
 D=X+2Tv+K(mD)=h_m(X+2T w_m/h_m).
\]
Even in the relaxation in §2 of [interval.md](interval.md), \(m\) has finite first absolute moment. Indeed \(D=X+2Tv+O(1)\), so for large \(|k|\) the entropy estimate applied on the interval between the arguments gives \(m\le\Phi_k(1)+e(k)/|D(k)|\). The estimates of [global-sign.md](global-sign.md) apply since \(Km\) tends to zero by integrability and is pointwise less than one. Use \(m\) itself as the common envelope along \(t m\) in that proof. Hence \(w_m/h_m\) strictly increases from \(-\infty\) to \(+\infty\), and \(D(0)>0\) by (10). There is just one zero \(-q<0\). Thus \(A_->B_+\) precisely for \(k>q\). The upper bound for (16) uses only these patterns, and its lower bound works for each such \(q\).

The maximum exists since the fixed points vary continuously in sup norm with \(q\), including \(q\to\infty\). Indeed subtract the equations, isolating the change of order evaluated at the old solution. This is a source bounded by \(C\lambda^2\chi\) on the changed strip in (13), and zero elsewhere. After convolution it tends to zero in sup norm. The uniformly bounded secant inverse in §4 of [interval.md](interval.md) gives the assertion. Use the integrable first-moment bound for continuity of \(J\).

For each maximizing \(q\), the construction in the lower bound for (16) produces a saturating profile. Its actual order must agree with \(i_q\) almost everywhere. Otherwise the strict gain \(\Delta |A_--B_+|\) on the wrong set contradicts maximality. Here \(\Delta>0\) at every finite \(k>0\) since \(a_-^q\) has magnitude at least \(|\lambda|>0\) and \(p\) is strictly convex. Thus \(q\) is positive and finite. Conversely any maximizing profile must saturate (12) with its own cutoff. The cutoff does not assert that the preimages on the two signs straddle zero.

## 2. An equation for the cutoff

Write \(P_q\) for the two-by-two Jacobian of (13) at the solution, with branches selected by \(i_q\), and put
\[
 d_q=L+k+K P_q^* d_q .
\]
Here the star is matrix transpose in the pair variable, and the last coordinate argument \(k\) of the inhomogeneous term is signed. Then
\[
 J'(q)=\frac{1}{2\pi}\Delta_q(q)\,d_q(-q),\qquad
 d_q(k)=L+k+O\big((1+L)/(1+k^2)\big) .                                 \tag{D2}
\]
The tail bound is uniform in \(q\) and on compact field intervals. In the equation defining \(d_q\), \(P_q^*(L+k)\) is integrable with norm \(O(1+L)\). On \(L^1\), \(1-P_q^* K\) is invertible by transposing the product estimates for \(1-KP_q\) on \(L^\infty\). Consequently \(d_q-(L+k)=K(1-P_q^* K)^{-1}P_q^*(L+k)\) is bounded by \(C(1+L)\), and another application of the equation gives the stated tail. The same argument bounds the inverse of \(1-KP_q^*\) on bounded functions. Differentiation of the split integral equation for \(a^q\) gives a direct source \(K(\cdot,-q)\Delta_q(q)/(2\pi)\) in addition to \(KP_q\partial_q a^q\). Differentiating \(J\) and transposing the inverse gives (D2). Analytic dependence used here is detailed below.

This equation has a check directly at the saddle. At the saturating profile of §1,
\[
 \binom{\int_{A_+}^{B_-} f_k\,du}{\int_{A_-}^{B_+} f_k\,du}
 = P_q^*\binom{B_--A_+}{B_+-A_-}.
\]
Indeed differentiate the integrated pressure (14) with respect to the two \(a\)'s, holding endpoints fixed. Thus \(D=4T d_q\) there. In particular the putative optimizer can be tested by the same velocity ordering as in §1.

### Regularity details for split integrals

Here and in the next section, analytic means real analytic with a local complex continuation. Both \(a^q,d_q\) are analytic in the real evaluation rapidity by convolution. For the integral over input rapidities write the order-one expression integrated on the whole half-line plus the branch difference on \((0,q)\). To vary a base \(q_0\ge0\) add the signed integral along the short segment from \(q_0\) to \(q\) using the analytic evaluation of both components. This is valid for the logarithmic pressures on either branch, since the singularity of \(\ell\) is removed by using \(\Phi\), and \(n\) has a bounded analytic continuation to a narrow uniform strip. The latter follows from (2) and (5) on compacts and the series at infinity. In a sufficiently narrow strip \(|n(z)|\le C(1+|\Re z|)^{-4}\). Use the branch of each pressure continuous from real data.

For more detail take bounded holomorphic functions on \(|\Im k|<\delta<c/4\) for the shifts of the bare inputs. The real base solutions extend with bounds \(C\) for \(a^q\) and \(C(1+L)\) for \(d_q-(L+k)\) by the real convolution formulas. There is one such strip for all \(q_0\) and all real fields in a given compact interval, shrinking it if needed so the logarithms extend near these base solutions. At the base point the integrals are along the real line. Each of the two linearized inverses is bounded on the strip by solving first on the real line, then extending the integral equation by the bounded kernel, which decays quadratically in the real difference. The extended solution is the unique analytic one by restriction. The added segment gives an analytic perturbation in \(q\) for \(|q-q_0|<\delta/2\) by Cauchy bounds. For the \(d_q\) equation divide the unknown correction and input by \(1+L\). All maps so normalized have bounded first and second derivatives on fixed small neighborhoods, uniformly in \(q_0,L\). In particular a rapidly growing bare argument is always multiplied under the integral by a decaying filling or derivative. Solve first for \(a^q\), then \(d_q\), using the preconditioned iteration of §4 of [interval.md](interval.md). This proves local analyticity with uniform neighborhood sizes in \(q,\lambda\), including a continuation through \(q_0=0\). The tail bound in (D2) holds for complex parameters there too, with \(k^2\) in the bound replaced by \(|\Re k|^2\), by the same split integral. Differentiating (D2) with respect to \(q\) is now justified, including when the evaluation point varies.

## 3. Moving the derivatives through the two limits

First take \(L\) large and real \(\lambda\) in a compact interval, excluding zero for cutoff selection. Every maximizing \(q\) has the sign pattern of §1 for \(d_q\). In particular \(q>L/2\) for large \(L\) by (D2) at \(k=-L/2\). At its zero it must satisfy
\[
 q=L+O(L^{-1}).
\]
On a small fixed complex disk about \(q=L\) the analytic remainder \(d_q(-q)-(L-q)\) is \(O(L^{-1})\) by (D2), uniformly also for fields in a small complex neighborhood of any real base field. Its \(q\)-derivative on half this disk is \(O(L^{-1})\) by Cauchy's estimate. The equation \(d_q(-q)=0\) therefore gives a unique maximizing cutoff, analytic in the field including the continuation through zero. At field zero every cutoff gives the same value, and we use this analytic selection.

Compare \(J(q)\) with \(J(L)\) using (D2) along the short segment. The improvement is \(O(|\lambda|^2 L^{-6})\) since \(\Delta_q(q)=O(|\lambda|^2 L^{-4})\) and \(d_q(-q)=O(L^{-1})\) there. For the **fixed** cutoff \(L\), (17) gives (19) directly by integration on \(k>L\), with a bound \(O(|\lambda|^2 T L^{-4})\) on the error, also on the same small complex field neighborhood. Indeed the triangular inverses in (17) stay bounded by a common small perturbation of the real estimates, and the tail expansions there use only analytic identities with uniform bounds. No comparison of complex values by inequalities is needed for the fixed cutoff. Thus (19) has a holomorphic remainder bounded in this way. For every integer \(j\ge0\) and fixed real \(\lambda\), Cauchy's estimate gives
\[
 \begin{split}
 \partial_\lambda^j\left[
 \frac{{\cal F}(X,T;\lambda)-Xd(e^\lambda-1)}{2T}\right]
 &=g^{(j)}(\lambda)+\frac{8}{3\pi}(dc)^2
    \partial_\lambda^j\big[(e^\lambda-1)^2\big]\,(T/X)^2\\
 &\quad+O_{c,d,\lambda,j}((T/X)^4).
 \end{split}                                                           \tag{D3}
\]
The control is uniform on compact real field intervals for each fixed \(j\). This result pertains to Euler theory throughout.

For completeness the cutoff is also unique at sufficiently small nonzero \(|\lambda|\) **uniformly for all** \(L>0\). It remains to treat a bounded interval of \(L\)'s. At \(\lambda=0\),
\[
 d_q(-q)=Lh(q)-w(q)/2
\]
has a unique root, with \(q=0\) for \(L=0\), and its derivative at the root is at most \(-1\) by the velocity bound in [global-sign.md](global-sign.md). At \(L=0\) and arbitrary real field, \(d_0\) is \(w/2\) since the all-gap choice has \(r=0\) and \(P_0^*\) maps odd vectors to odd vectors multiplied by \(n\). Thus the continued zero at \(L=0\) stays at zero. The implicit function theorem, compactness and (D2) at infinity now establish uniqueness of the maximizing root for small fields. The selected root is analytic in \(L,\lambda\) locally at every \(L\ge0,\lambda=0\).

## 4. The short-interval end

One can likewise differentiate the late-time formula (L) of [interval.md](interval.md). In (L)'s proof the bound \(\langle E_i\rangle_+=O((X/T)^3)\) for a maximizer improves to \(O(\lambda^2 (X/T)^3)\) uniformly on compact field intervals, by retaining the factor \(\lambda^2\) in the second difference. On \(k<q\) one has \(\Delta\ge C\lambda^2\chi\) with \(C>0\) on such an interval, by the invariant bounds on \(a_-\) and the formula for \(\Phi''\). Thus \(q=O(L)\) by (5), for nonzero \(\lambda\). At \(L=q=0\) the derivative of \(d_q(-q)\) with respect to \(q\) is \(-M/2\). Indeed differentiating the integral limits contributes zero to both equations at \(q=0\) since \(\Delta\) and its field gradient vanish at \(k=0\). Also \(\partial_L d_0(0)=H_\infty\), by the all-gap triangular inverse used in (L). Hence at small \(L\) the maximizing cutoff is again unique and jointly analytic, with
\[
 q=2 L H_\infty/M+O(L^2).
\]
At fixed \(T\), (D1) on this branch is jointly analytic through \(L=0\). Its real Taylor coefficients through fourth degree in \(L\) are given in (L), so that expansion can be differentiated in \(\lambda\) to every fixed order with the same order of error in \(L\).

At intermediate ratios and large real fields (D1) requires a global maximum. No uniqueness assumption in that regime is used.
