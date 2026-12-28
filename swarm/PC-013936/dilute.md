# A reversal between the two stationary rules

**Status.** Proved for the three Euler prescriptions at fixed \(c,d>0\). In addition to the sixth-order distinction, there is a qualitative difference at the opposite end of the real counting-field axis. Put \(\lambda=-B\) and take \(B\to+\infty\) **after** computing the slope. Then
\[
 \boxed{\begin{split}
 g(-B)&\longrightarrow -\langle v p(\ell)\rangle_+\in(-\infty,0),\\
 \liminf_{B\to\infty}\frac{f_{\rm fixed}(-B)}{B}&>0,\qquad
 \liminf_{B\to\infty}
       \frac{f_{\rm dyn}(-B)-f_{\rm fixed}(-B)}{B}>0 .
 \end{split}}                                                         \tag{V1}
\]
Thus at least one negative counting field has \(f_{\rm dyn}=f_{\rm fixed}\), with their order reversed on the far negative side compared with the neighborhood of zero in (25). Both then give the wrong **sign** of the paired answer. Here the functions pertain to the same field-dependent splice as (22) and (33). This is a real-field limit of those formulas. No claim about taking a strict microscopic emptiness projection before the large-space and large-time limits is needed.

## 1. The paired and fixed answers

By reflection and reservoir exchange work with positive field \(B\), left density \(d e^{-B}\) and right density \(d\). The answers in these coordinates are exactly the original ones at \(-B\). Write \(\ell_R=\ell\) for the fixed reservoir. In (21), \(0\le Z\le\Pi\le p(\ell)\), \(\Pi\to p(\ell)/2\) and \(\ell_m\to-\infty\) at fixed \(k>0\). Since \(K^- Z\ge0\), dominated convergence gives the first line of (V1).

Write \(\kappa_b^B\) for the zero along the dynamical path at tilt \(b\in[0,B]\), and \(W_b^B\) for its dressed numerator. As \(B\to\infty\) the initial spliced solution converges to the one with empty left reservoir,
\[
 W_0^\infty=v+K[n_R\min(W_0^\infty,0)],\qquad
 \kappa=\kappa_0^\infty>0.                                            \tag{V2}
\]
Indeed the map for the numerator contracts uniformly with the \(n_R\) envelope, and the disappearing term \(K[n_L\max(W_0^\infty,0)]\) tends to zero in sup norm by dominated convergence. The zero is simple by the velocity monotonicity proof in [global-sign.md](global-sign.md). The negative integral in (V2) makes the numerator negative at zero.

Let \(a_F=B+K C_F(a_F)\) be the solution for (33), where \(C_F(u)=S\Phi_0(Su)\) in [unpaired.md](unpaired.md). Then \(a_F\ge B\), and at \(0<k<\kappa_0^B\)
\[
 C_F(a_F)=\Phi_R(a_F)\ge B+\log n_R .
\]
Positive rapidities give no negative contribution to the current. On negative rapidities \(0\le C_F(a_F)\le p(\ell_R)\), which has finite first absolute moment. Integrating on any fixed nonempty subinterval strictly inside \((0,\kappa)\) proves the fixed-rule lower bound. In fact the liminf is at least \(\kappa^2/(2\pi)\) by exhaustion.

## 2. The velocity zero passes zero at bounded tilt

We will use the limiting BFT flow from (V2) only up to a fixed finite tilt. It exists and \(\kappa_b^B\to\kappa_b^\infty\) uniformly on compact \(b\)-intervals. Here is a justification allowing the initial zeros of the filling. Use the equation for \(m_b\) itself,
\[
 \partial_b m_b=m_b(1-m_b)H_b\operatorname{sgn}W_b,\qquad
 H_b=(1-Km_b)^{-1}1,\quad W_b=(1-Km_b)^{-1}v .
\]
The bounds by the homogeneous filling at \(d e^{b/2}\) in [global-sign.md](global-sign.md) are independent of \(B\). On a bounded tilt interval, the right hand side is Lipschitz in the norm \(\int(1+|k|)|dm|\,dk\) for differences of fillings under this envelope. Use the sup dressing estimates and the length between the two simple zeros as in the proof there. The initial fillings converge in this norm by (V2). Gronwall gives the limit of the paths in this metric and uniform convergence of the dressed corrections and zeros. Passing to the integral equation gives the claimed flow. In particular
\(\partial_b W_b^\infty=R_{m_b^\infty}[m_b^\infty(1-m_b^\infty)H_b^\infty|W_b^\infty|]>0\).
It is strict at all finite tilts since a positive-measure set of initially interior occupations stays interior.

The limiting zero decreases **past** zero in finite tilt. Otherwise fix \(b_1>0\) and a closed interval of positive length strictly between \(\kappa_{b_1}^\infty\) and \(\kappa\). There \(W_b^\infty\ge W_{b_1}^\infty>0\) and \(m_b^\infty\ge m_{b_1}^\infty>0\) for \(b\ge b_1\). This gives a positive contribution bounded away from zero to \(W_b^\infty(0)\). Wherever \(W_b^\infty<0\) the sign has stayed negative, so \(m_b^\infty\le N(\ell_R-b)\) since \(H_b^\infty\ge1\). The magnitude of the entire negative contribution tends to zero by domination with \(n_R|\min(W_0^\infty,0)|\). Hence \(W_b^\infty(0)>0\) eventually, contradicting the assumed nonnegative zero.

## 3. Freezing just after the crossing

Choose a small \(\delta>0\) and a finite \(b_*\) at which \(\kappa_{b_*}^\infty=-\delta\). Here \(b_*\) is a tilt local to this section. For all sufficiently large \(B\),
\[
 -2\delta<\kappa_{b_*}^B<-\delta/2,\qquad
 3\kappa/4<\kappa_0^B<2\kappa .
\]
Use (G2) with this freezing point. Write \(a_*=B+K C_*(a_*)\) for its final integrated charge and \(J_*(B)=\langle v C_*(a_*)\rangle\). Up to the freeze the integrated charge is bounded by \(L_*<\infty\) independently of \(B\), by the uniform finite-tilt bound. Thus, at each switched rapidity, \(C_*(u)\) integrates the filling at initial log odds \(\ell_R\) with sign negative up to accumulated charge \(u_s\le L_*\), then positive. In particular the integrand for \(C_*(u)\) at \(y\in[0,u]\) lies between \(N(\ell_R+y-2L_*)\) and \(N(\ell_R+y)\), and is also at least \(N(\ell_R-y)\).

Put \(D=C_*(a_F)-C_F(a_F)\). It vanishes outside \((\kappa_{b_*}^B,\kappa_0^B)\). On the positive part of this interval \(-2L_*\le D\le0\), by integrating the difference of two translates of the increasing logistic function. On its negative part \(D\ge0\), and on \(I_-=[-\delta/3,-\delta/4]\),
\[
 D\ge B-C_*'
\]
with a finite \(B\)-independent constant, since \(a_F\ge B\), the positive-going integral is at least \(a_F+\log N(\ell_R-2L_*)\), and \(-\Phi_R(-a_F)\le p(\ell_R)\) there. Both final charges are at least \(B\). Transposing with the secant \(m\) of \(C_*\) between \(a_F,a_*\) yields
\[
 f_{\rm dyn}(-B)-f_{\rm fixed}(-B)
       \ \ge\ J_*(B)-f_{\rm fixed}(-B)=\langle w_m D\rangle ,           \tag{V3}
\]
where the inequality uses (G3).

It remains to control the sign and size of the weight without a uniform dressing assumption at infinite bias. From the above integrands the secant satisfies
\[
 m\ge 1/2\quad\text{on }I_+=[\kappa/4,\kappa/2],\qquad
 m\le N(\ell_R-B)\quad\text{on }k<-2\delta
\]
for all sufficiently large \(B\). Use a comparison filling \(\tilde m\) equal to \(m\) on the negative axis and to \({\bf1}_{I_+}/2\) on the positive axis. Its negative part has first-moment norm \(O(\delta)+o_{B\to\infty}(1)\), including its mass. For the positive interval alone the dressed numerator is strictly positive at zero by the dressing equation and positivity on \(I_+\) (iterate from \(v\) on that interval). It is positive on the nonnegative axis by monotonicity of the effective velocity. Choose \(\delta\) sufficiently small first. By stability of dressing, \(w_{\tilde m}\) is then bounded above and bounded away from zero on the compact interval \(J=[-2\delta,2\kappa]\) uniformly for large \(B\), and is positive on the entire positive axis. The stability estimate follows, for example, by a small sup-operator perturbation of \(K{\bf1}_{I_+}/2\) and the weighted \(L^1\) bound for its action on \(v\).

Now
\[
 w_m=w_{\tilde m}+R_m[(m-\tilde m)w_{\tilde m}] .
\]
The last source is nonnegative. On the compact \(J\) the supremum of \(w_m\) is at most a fixed multiple of its infimum, even if its absolute size were to grow with \(B\). Indeed for \(k,k'\in J\), \(K(k,q)\le C_J K(k',q)\) for every real \(q\) by the Lorentzian form. The same comparison holds for \(R_m\) by applying it to the first kernel in the positive series. Together with the uniform bounds for \(w_{\tilde m}\) this proves the ratio bound and a positive lower bound on the infimum.

The positive term in (V3) on \(I_-\) therefore exceeds a constant times \(B\) times \(\inf_J w_m\), up to an \(O(\inf_J w_m)\) term. The entire negative term is \(O(\inf_J w_m)\). This proves the last assertion of (V1). Continuity at every finite field follows from the bounded-interval flow estimates in §1 of [global-sign.md](global-sign.md), including continuity of the initial splice in the weighted norm, and from the fixed-sign contraction. The existence of a crossing now follows from (25) by the intermediate value theorem.

## 4. Exact growth rates in a range including \(c/d=3\)

The lower bounds in (V1) suffice for the reversal at every coupling. A stronger characterization is possible under an explicit sufficient condition. Write \(I(l,r)={\bf1}_{l<k<r}\) and use this indicator as a zero-temperature filling. With \(\kappa\) from (V2) there is a unique \(l_*\in(-\kappa,0)\) satisfying
\[
 w_{I(l_*,\kappa)}(l_*)=0 .
\]
Define
\[
 j(l)=\langle v I(l,\kappa) h_{I(l,\kappa)}\rangle .
\]
If \(\kappa-l_*<2c\), in particular if \(c/d\ge3\), then
\[
 \boxed{\qquad \lim_{B\to\infty}\frac{f_{\rm dyn}(-B)}{B}=j(l_*)
        > \lim_{B\to\infty}\frac{f_{\rm fixed}(-B)}{B}=j(0)>0 .\qquad}  \tag{V4}
\]
The two intervals of filled rapidities in this formula arise at positive fractions of the full counting tilt. They are not the physical stationary state of the quench.

**The extremal interval.** For any \(r>0\) consider \(w_{I(l,r)}(l)\) as a function of \(l\). It is negative at \(-r\) by oddness and positive at zero by interaction with the positive interval. Its derivative at any root is strictly positive. Indeed differentiating the dressing at fixed \(k\) gives
\[
 \partial_l w_{I(l,r)}(k)
     =-R_{I(l,r)}(k,l)w_{I(l,r)}(l)/(2\pi),
\]
by the integral limit derivative and inversion, so the total derivative at a root is the positive spatial derivative in rapidity there. This proves uniqueness, and the root \(l(r)\) is continuous in \(r\). The numerator for \(I(l(r),r)\) dominates that of **any** filling supported below \(r\): the difference of the latter filling from this indicator, multiplied by the interval's numerator, is nonpositive everywhere, so apply the dressing difference identity. Hence in the limiting vacuum-left flow \(\kappa_b^\infty\ge l_*=l(\kappa)\). The decreasing zeros have a limit \(l_0\). For \(k<l_0\) the occupation tends to zero at least as fast as \(N(\ell_R-b)\), and at \(l_0<k<\kappa\) it tends to 1 since the sign has switched at finite tilt and \(H_b\ge1\). Above \(\kappa\) the occupation stays zero. The common envelope equal to one on \([l_*,\kappa]\), \(n_R\) below and zero above is integrable with finite first absolute moment. Thus \(w_{I(l_0,\kappa)}(l_0)=0\) by dominated convergence and dressing, so \(l_0=l_*\).

**Control over an increasing tilt interval.** Choose \(l'<l_*\), \(\epsilon>0\) so that \(r'=\kappa+\epsilon\), \(l(r')>l'\) and \(r'-l'<2c\). The operator with filling \(I(l',r')\) then has norm on bounded functions
\[
 (2/\pi)\arctan((r'-l')/(2c))<1/2,
\]
so its dressed 1 has sup norm strictly below 2. Choose a small \(\delta>0\) with this norm below \(2-3\delta\) for the dressed 1.

For sufficiently large \(B\), on the entire interval \(0\le b\le B\) we claim
\[
 \kappa_b^B>l',\qquad
 \Big\|\int_0^b H_u^B\,du\Big\|_\infty <(2-\delta)B .                   \tag{V5}
\]
Both hold initially. While the corresponding non-strict inequalities hold we have the envelope, up to null sets,
\[
 m_b^B(k)\le
 \begin{cases}
 N(\ell_R-b),& k< l',\\
 1,& l'\le k\le r',\\
 C e^{-\delta B}(1+|k|)^{-4},& k>r'.
 \end{cases}
\]
Indeed \(k>r'\) starts on the left with odds bounded by \(C e^{-2B}(1+|k|)^{-4}\) by (2), and \(k<l'\) retains the negative sign. This envelope gives uniformly bounded dressing. Once \(b\) exceeds a fixed constant and \(B\) is large, \(H_b^B\) has norm below \(2-2\delta\) by the interval bound and the small mass outside. Thus the second bound in (V5) is strict throughout that time range, including its initial bounded portion by increasing \(B\). Also the dominance of the extremal numerator with upper endpoint \(r'\) gives
\(W_b^B(l')\le w_{I(l(r'),r')}(l')+O(e^{-\delta B})<0\)
by the same difference formula, with the only possible positive contribution above \(r'\). This makes the first bound strict. Continuity proves (V5). For the path with sign \(S\) fixed, the second bound follows in the same way without needing the first, as \(k<l'\) always has negative tilt sign.

For each \(t\in(0,1]\) it follows that \(m_{tB}^B\to I(l_*,\kappa)\) almost everywhere. Take \(l',r'\) arbitrarily close to \(l_*,\kappa\) to handle the exterior. For \(l_*<k<\kappa\), the limiting flow has passed \(k\) by some fixed finite tilt, and convergence on compact tilt intervals guarantees the same for large \(B\). The log odds are bounded below there at the switch for fixed \(k\), and then grow with slope at least one. For the fixed rule the limit is \(I(0,\kappa)\) by the same estimates and the explicit sign. The envelopes justify integration of the current at each tilt fraction and dominated convergence in \(t\), proving the two limits. Finally differentiating the current gives \(j'(l)=-h_{I(l,\kappa)}(l)w_{I(l,\kappa)}(l)/(2\pi)<0\) for \(l_*<l\le0\), by the same endpoint calculation and transposition. This proves strictness.

**Sufficient coupling range.** In the dimensionless conventions of [coupling.md](coupling.md) put \(\tau=d/c\). The absolute numerator in (V2) is dominated by the dressing of \(2|x|\) with the full \(n_R\). Its correction to \(2|x|\) is at most
\((2/\pi)(1+2\tau)\int |y|n_R(y)dy\)
by the sup bound on the dressing inverse and the kernel maximum. Consequently, by evaluating (V2) at the zero or using the same bound on its correction,
\[
 \kappa/c\le\frac{1+2\tau}{\pi}\big(1+\tau^2 e^{4\tau}\big)<1
 \quad\text{for } \tau\le1/3.
\]
Use \(n_R\le1\) up to \(|y|=1\) and \(n_R(y)\le\tau^2 e^{4\tau}y^{-4}\) outside by (2). Since \(l_*>-\kappa\), this implies the length condition in (V4).

## 5. Control and the fixed-rule coefficient at arbitrary coupling

There is an all-coupling version of the bounds on growth. Both stationary prescriptions, and their difference in (V1), are of **linear order** in \(B\) as \(B\to\infty\), for every fixed finite \(c,d>0\). For the fixed rule an exact equivalent is available without the length condition in §4.

For any \(l<p\), define a function \(U_{l,p}\) by
\[
 U=1+K C_{l,p}(U),\qquad
 C_{l,p}(U)(k)={\bf1}_{l<k<p} U(k)+{\bf1}_{k>p}[U(k)-2]_+ .
 \tag{V6}
\]
Use the bounded solution tending to one at infinity. Then
\[
 \lim_{B\to\infty}\frac{f_{\rm fixed}(-B)}B
     =\langle v C_{0,\kappa}(U_{0,\kappa})\rangle .                     \tag{V7}
\]
The possible extension above \(\kappa\) accounts for occupation of modes that started in the nearly empty reservoir.

**Construction.** Write \(s(k)=1\) below \(p\) and \(-1\) above. For \(p\le q\le 2p-l\) dress it by \(m=I(l,q)\), giving \(s^{\rm dr}\). The ratio \(s^{\rm dr}/h_m\) is nonincreasing. To see this, first take smooth decreasing drives with derivative at most \(-\epsilon<0\), exactly linear with that slope sufficiently far out. The continuation argument for velocity monotonicity in [global-sign.md](global-sign.md) applies with the inequalities reversed and the bare derivative in place of 2. Approximate the step by such drives as \(\epsilon\downarrow0\) and pass to the limit away from its jump, using compact support of \(m\) and dominated convergence in the dressing correction. In fact the ratio decreases strictly on each open side. Its derivative equation there has strictly negative integral because \(\partial_k K\) has the sign of \(y-k\) at input \(y\), and the dressed ratio has different values on a set of positive filling measure when \(q>p\). For \(q=p\) only the exterior side is needed, where \(s^{\rm dr}=h_m-2\) and \(h_m\) decreases strictly for \(k\ge p\) by direct differentiation.

At \(q=p\) take the right value \(s^{\rm dr}(p+)=h_{I(l,p)}(p)-2\). If nonpositive choose \(q=p\). Otherwise increase \(q\) until \(s^{\rm dr}(q)=0\). Such a point exists by continuity since at \(2p-l\) the dressed step is antisymmetric around \(p\), negative on the right by positive odd-sector dressing in the centered interval. In both cases \(U=1+K(I(l,q)s^{\rm dr})\) solves (V6), since \(s^{\rm dr}=U\) below \(p\) and \(U-2\) above it. Also \(U\ge1\), the source is supported on \([l,q]\), and \(U\) is strictly below 2 on \(k>q\). Uniqueness follows by a secant contraction, as the secant has compact support for two functions tending to one.

**A uniform barrier for both flows.** Choose \(p>\kappa\). There is a finite \(D>p\) such that for \(l=p-D,\ r=p+D\) one has \(w_{I(l,r)}(l)<0\). To check this write \(h_D\) for the dressing of 1 with the centered interval \((-D,D)\), and \(N_D=\int_{-D}^D h_D(k)dk\). Then
\[
 N_D\le 2D/[1-(2/\pi)\arctan(D/c)]=O(D^2),\qquad
 \partial_D N_D=2 h_D(D)^2 .
\]
The second follows by differentiating the endpoints and transposing the symmetric resolvent as in §4. Moreover \(h_D(D)\) increases with \(D\) by translating to the interval \((-2D,0)\). Integrating the derivative from \(D\) to \(2D\) gives \(h_D(D)=O(\sqrt D)\). In the centered interval \(w(D)\ge2D\) by odd dressing. Translating back, the velocity at the lower edge is at most \(2p-2D/h_D(D)<0\) for large \(D\). This proves the assertion and gives \(l<l(r)\).

While \(\kappa_b^B\ge l\), the integrated charge \(A_b=\int_0^b H_u^B du\) satisfies the pointwise upper bound
\[
 A_b\le B+K\left[
 {\bf1}_{k<l}p(\ell_R)+{\bf1}_{l<k<p} A_b+
 {\bf1}_{k>p}\Phi_L(A_b)\right] .                                     \tag{V8}
\]
Here \(p(\ell_R)\) denotes the log pressure, distinct from the constant threshold \(p\). This follows by changing from tilt to integrated charge, using persistent negative sign on the left and the largest possible positive increase from the left reservoir at \(k>p\). The same bound holds for the fixed-sign rule unconditionally. For all large \(B\), \(\kappa_0^B<p\), and on \(k>p\) the initial odds are at most \(C e^{-2B}(1+k)^{-4}\) by (2).

Let \(U=U_{l,p}\). On substituting \(B U\) in the right side of (V8) the excess over \(B U\) is bounded above by a constant \(C_0\), independent of \(B\). This follows from (V6), integrability of \(p(\ell_R)\), and
\(\Phi_L(B U)\le B[U-2]_++\log(1+C)\) above \(p\).
On \(k\ge r=2p-l\) one has \(U\le2-2\delta\) for some \(\delta>0\), since the constructed \(q\) is strictly below \(r\). Use the filling envelope
\(\nu=I(l,r)+{\bf1}_{k>r}(1+k)^{-4}\).
For large \(B\) on the segment between \(B U\) and \(B U+(C_0+1)h_\nu\) the derivative of the bracket in (V8) is bounded by \(\nu\), by the exponential gap above \(r\). Hence this latter function is a supersolution by its dressing equation. Comparing by a positive secant gives \(A_b\le B U+(C_0+1)h_\nu\). Indeed even outside that segment the secant between the supersolution and the actual bounded \(A_b\) has a decaying filling envelope for each finite \(B\), sufficient for this inequality.

This proves an exponentially small occupation bound \(C e^{-\delta B}(1+k)^{-4}\) for \(k>r\). Below \(l\) the filling is at most \(n_R\). The entire path therefore has a common envelope giving uniformly bounded dressing and currents. By the comparison with the extremal interval ending at \(r\), \(W_b^B(l)\le w_{I(l(r),r)}(l)+O(e^{-\delta B})<0\). Thus the zero cannot pass \(l\), closing the continuation from \(b=0\) to \(B\). Uniform boundedness of both currents proves the linear upper bounds.

**Limit for the fixed rule.** For this path \(A_B/B\) is bounded, at least one, and equicontinuous by its integral equation. The scaled source \(C_F(A_B)/B\) is bounded by the integrable pressure \(p(\ell_R)\) on negative rapidities for \(B\ge1\), uniformly bounded on compact positive intervals and exponentially small with fourth-power decay above \(r\) by the barrier. The convolution thus gives compactness in uniform norm, with limit one at infinity. For any convergent subsequence with limit \(U_0\), the scaled source tends to zero on negative rapidities, to \(U_0\) for \(0<k<\kappa\), and to \([U_0-2]_+\) for \(k>\kappa\) by the initial log odds \(-2B+O_k(1)\) there. Dominated convergence and uniqueness in (V6) give \(U_0=U_{0,\kappa}\) and (V7). No general expression for the BFT coefficient outside the sufficient regime of (V4) is needed in the slope comparison.
