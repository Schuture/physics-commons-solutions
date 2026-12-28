# The entire counting-field dependence at weak and strong repulsion

**Status.** Proved limits of the paired prediction (21), with the real field held fixed. The derivation is independent of any stationary-current prescription. It uses [the positive thermodynamic series](coupling.md) and the odd Poisson kernel. In particular the leading weak-coupling law involves a new boundary in rapidity space.

## 1. Result

Let \(\gamma=c/d,\ r=e^\lambda,\ a=\min(1,\sqrt r),\ b=\max(1,\sqrt r)\). For \(a<b\) take the unique \(R\in(a,b)\) such that \(\int_0^\infty p_R(t)\,dt=0\), where
\[
 p_R(t)=
 \begin{cases}
 2\sqrt{(R^2-t^2)/(t^2-a^2)},&a<t<R,\\
 -2\sqrt{(t^2-R^2)/(b^2-t^2)},&R<t<b,\\
 0,&\text{otherwise on the positive axis}.
 \end{cases}
\]
This use of \(p_R\) and \(R\) is local to this file. The integral increases strictly and continuously from negative to positive by comparison of the integrands, with integrable endpoint majorants. Then
\[
 \boxed{\begin{aligned}
 \frac{g(\lambda)}{d^2}
    &=\frac{8\sqrt{\gamma}}{3\pi}\int_a^b (t^2-R^2)p_R(t)\,dt
                +o_\lambda(\sqrt\gamma)
                &&(\gamma\downarrow0),\\
 \frac{g(\lambda)}{d^2}
    &=-\frac2\pi\left[(r-1)^2(1+2\log(\gamma/4))-2r(r-1)\log r\right]
       +O_\lambda\!\left(\gamma^{-1}\log\gamma\right)
                &&(\gamma\uparrow\infty).
 \end{aligned}}                                                       \tag{S1}
\]
At zero field both sides vanish identically with the integral taken as zero. The weak coefficient is strictly negative at any other field. Under exchange of the reservoirs it scales with the cube of the common rapidity scale, as required by the symmetry below (21). These results take the large-interval limit first. In particular the large-\(\gamma\) divergence is compatible with a well-defined answer for every finite \(\gamma\).

Throughout use \(x=k/c,\ \tau=d/c,\ D=2\sqrt\tau\) and \(P_\epsilon(s)=\epsilon/(\pi(s^2+\epsilon^2))\). The full kernel on \(x\) is \(P_1\) integrated in \(dx\). Superscript minus denotes its odd projection on the positive half-line. We write thermodynamic quantities as functions of \(x\), so
\[
 g/d^2=-\frac{2}{\pi\tau^2}\int_0^\infty x Z(x)\,dx.
 \tag{S2}
\]

## 2. Weak coupling. The limiting equation

Take \(D\to\infty,\ \epsilon=1/D\). A reservoir with density multiplied by \(j^2\) has filling \(n_j\) and dressed charge \(h_j\) in this section. Define
\[
 \begin{split}
 z_D(s)&=Z(Ds)/D,\qquad B_D(s)=\Pi(Ds)/D,\\
 V_D(s)&=-\tfrac12\log(n_a(Ds)n_b(Ds)),\quad
 L_\epsilon=(1-P_\epsilon^-)/\epsilon .
 \end{split}
\]
By (21), \(0\le z_D\le B_D\) and
\[
 L_\epsilon z_D=V_D+\log\!\big(1-e^{-(B_D-z_D)/\epsilon}\big)
              =V_D+\log n_* ,
 \quad n_*=N(\ell_m-P_1^- Z)\ \text{at }x=Ds .                         \tag{S3}
\]
For verification, \(1-n_*=\exp(-\Pi+Z)\). Also \(\ell_m=\Pi+\tfrac12\log(n_a n_b)\). The second term on the right of (S3) is nonpositive and uniformly bounded below on any finite \(s\)-interval for \(D\ge1\). Indeed \(Z\le\Pi\) and \(0\le P_1^-\le P_1^+\) on the half-line, so \(\ell_m-P_1^- Z\) is bounded below by the mean bare log odds
\(-\log[16s^2(s^2+1/(4D^2))/(a b)^2]\).

For almost every \(s>0\), the limits are
\[
 B(s)=\tfrac12\sum_{j=a,b}4\left[\sqrt{j^2-s^2}
                      -s\arccos(s/j)\right]{\bf1}_{s<j},\qquad
 V(s)=2\sum_{j=a,b}{\bf1}_{s>j}\operatorname{arcosh}(s/j).
 \tag{S4}
\]
Terms are evaluated only on the indicated domains. For \(V\), use the series in §3 of [coupling.md](coupling.md). Inside each reservoir's occupied range the filling tends to 1. At \(s>j\) the series for its odds converges by geometric domination to
\(\sum_{m\ge1}\binom{2m}{m-1}v^{m+1}\), \(v=j^2/(4s^2)\).
By the binomial series this is
\(v[(1-4v)^{-1/2}-(1-\sqrt{1-4v})/(2v)]\), giving
\[
 n_j(Ds)\longrightarrow
 \left(\frac{1-\sqrt{1-j^2/s^2}}{1+\sqrt{1-j^2/s^2}}\right)^2
 =e^{-4\operatorname{arcosh}(s/j)}.
\]
For \(B\), differentiate each pressure in \(j\) by (3) and integrate from zero. The rescaled integrand \(4n_j(Ds)h_j(Ds)/(jD)\) tends to \(4\sqrt{j^2-s^2}\,{\bf1}_{j>s}/j\) by (C5) with \(D\) replaced by \(jD\). On \(0<j<s/2\) the series bounds \(n_j\) by \(C(j/s)^4\) and \(h_j\) by a constant. On the rest use \(h_j\le C(1+jD)\) from (C4) and continuity. Integration gives (S4). These estimates, and the first positive term for the lower bound on \(n_j\), give
\[
 B_D(s)\le
 \begin{cases}C(1+|\log s|),&s\le 2b,\\ C s^{-4},&s>2b,\end{cases}
 \qquad
 0\le V_D(s)\le C(1+\log_+ s).
 \tag{S5}
\]

Let \({\cal H}\) be the Hilbert transform with kernel \({\rm pv}\,1/(\pi s)\). On sufficiently smooth functions with odd extension, \(L_\epsilon\to{\cal L}=\partial_s{\cal H}\). The limiting conditions on \(s>0\) are
\[
 z\le B,\qquad {\cal L}z\le V,\qquad {\cal L}z=V\quad\text{where }z<B .
 \tag{S6}
\]
Here \(z\) is extended **oddly** across zero to calculate \({\cal L}\). We construct a compactly supported \(C^{1,1/2}\) odd solution, and prove convergence to it directly in §4. Thus (S6) needs no assumed interchange of a singular limit and a nonlinear map.

## 3. Solving the limiting boundary problem

Extend \(p_R\) evenly to the whole real line. Put \(Q_j(\zeta)=\sqrt{\zeta^2-j^2}\), with \(Q_j\sim\zeta\) at infinity and cut \([-j,j]\). For \(\Im\zeta>0\) set
\[
 P(\zeta)=\frac1\pi\int_{\mathbb R}\frac{p_R(t)}{t-\zeta}\,dt,\qquad
 F(\zeta)=P(\zeta)/Q_R(\zeta),\qquad m(s)=-\Im F(s+i0).
 \tag{S7}
\]
The following identity is useful both for checking signs and for handling the singularities on the real axis. For positive real part of \(\zeta\) above the axis,
\[
 P(\zeta)=2\frac{Q_R(\zeta)}{Q_a(\zeta)}
             +2\frac{Q_R(\zeta)}{Q_b(\zeta)}-C(\zeta),\qquad
 C(\zeta)=4+\frac{2}{\pi}\int_a^b\frac{p_R(t)}{t+\zeta}\,dt .
 \tag{S8}
\]
Indeed the two ratios with prefactors 2 sum to 4 at infinity and have upper boundary imaginary part \(\operatorname{sgn}(s)p_R(s)\). Integrate the difference from 4 around their cuts to recover the Cauchy integral of that odd density divided by \(\pi\), with denominator \(t-\zeta\). Subtracting it from \(P\) gives (S8) using the negative axis. In particular \(C(s)>4\) for \(s>0\), since \(p_R\) has zero total integral on the half-line with the positive part to the left of the negative part and the weight decreases strictly.

Thus \(F\) has at most inverse square-root singularities near the six nonzero ends, by (S8) and reflection. It has no singularity at zero from the upper or lower side, and \(m\) is odd and supported on \([-b,b]\). By the choice of \(R\) and evenness of \(p_R\), \(F=O(\zeta^{-4})\) at infinity. Integrate around the cut as above, using the lower half-plane continuation by conjugation, to obtain
\[
 F(\zeta)=\frac1\pi\int_{-b}^b\frac{m(t)}{\zeta-t}\,dt,\qquad
 \int t^j m(t)\,dt=0\ (0\le j\le2),\qquad
 \int t^3 m(t)\,dt=-\int t^2 p_R(t)\,dt .
 \tag{S9}
\]
The moment identities follow by expansion at infinity. Integrals without limits in (S9) are on the full line. Now take
\[
 z(s)=\int_s^\infty(t-s)m(t)\,dt .
\]
This is odd, supported on \([-b,b]\) and \(C^{1,1/2}\) by the moment identities and the singularity bounds. Moreover \(z''=m\) and \(({\cal L}z)'={\cal H}m=\Re F(s+i0)\) in distributions. The real-part identity follows by testing the real part of the Cauchy kernel on smooth test functions and taking the principal value limit. The explicit square-root bounds in (S8) ensure the boundary values are locally integrable without extra point terms. In particular \({\cal L}z\) is continuous and odd.

For \(s>0\) the upper boundary of \(Q_j\) is positive real when \(s>j\), and \(i\sqrt{j^2-s^2}\) below \(j\). Equation (S8) therefore gives
\[
 \begin{array}{lll}
 s>R:& m=B'', & V'-({\cal L}z)'=C(s)/\sqrt{s^2-R^2},\\
 0<s<R:& B''-m=C(s)/\sqrt{R^2-s^2}, &({\cal L}z)'=V'.
 \end{array}
\]
Here \(B''=2\sum_{j=a,b}{\bf1}_{s<j}/\sqrt{j^2-s^2}\) and
\(V'=2\sum_{j=a,b}{\bf1}_{s>j}/\sqrt{s^2-j^2}\) on the positive axis. Integrate from infinity to get \(z=B\) for \(s\ge R\). Then \(B-z\) and its derivative vanish at \(R\), so the positive second derivative to the left gives \(z<B\) throughout \(0<s<R\). Integrating from zero gives \({\cal L}z=V\) up to \(R\), and the positive derivative difference to the right gives \({\cal L}z<V\) beyond. This proves (S6). Two integrations by parts in (S9) give
\[
 \int_0^\infty s z(s)\,ds=-\frac16\int_a^b t^2p_R(t)\,dt.               \tag{S10}
\]

## 4. Convergence and the moment

For the compact \(C^{1,1/2}\) odd function just constructed, \(L_\epsilon z\to{\cal L}z\) uniformly. Indeed use symmetric second differences bounded by \(C\min(|t|^{3/2},1)\) in the argument for (C7), integrating the limit by parts. Write \(e=z_D-z\) on the positive axis, and use the ordinary real \(L^2(ds)\) pairing \((\ ,\ )\). Symmetry, positivity of the odd kernel and its row mass give, for \(0<\epsilon\le1\),
\[
 (e,L_\epsilon e)\ge
 \int_0^\infty e(s)^2\frac{2}{\pi\epsilon}\arctan(\epsilon/s)\,ds
 \ge c_0\int_0^\infty\frac{e(s)^2}{1+s}\,ds
\]
for an absolute \(c_0>0\). Use (S3) to write the left hand side as
\[
 (e,V_D-L_\epsilon z)+(e,\log n_*).
\]
In the first term we may replace \(V_D-L_\epsilon z\) by \(V-{\cal L}z\) to error \(o(1)\) by (S5), \(0\le z_D\le B_D\), and dominated convergence. The replacement is nonnegative, supported on \(z=B\). There \(e\le B_D-B\). Thus the first term is bounded above by \(o(1)\). For the second term a positive contribution is possible only where \(z_D<z\), hence \(s<b\). There
\[
 z-z_D\le (B-B_D)_+ + (B_D-z_D).
\]
The first summand times \(-\log n_*\) has integral \(o(1)\) by the uniform bound after (S3). The second gives \(O(\epsilon)\) by taking \(t=(B_D-z_D)/\epsilon\) and using \(\sup_{t>0}[-t\log(1-e^{-t})]<\infty\). This proves convergence in the indicated weighted norm. It implies \(z\ge0\) as well. The moment \(\int s z_D\,ds\) converges by Cauchy–Schwarz on compact intervals and the uniform tails (S5). Equations (S2), (S10) and \(D^3/\tau^2=8\sqrt{\gamma}\) prove the weak limit in (S1).

As a check, take \(b-a=\delta\downarrow0\) after the weak limit. Write \(R=a+\theta\delta,\ t=a+y\delta\). The weight tends along convergent subsequences of \(\theta\) to \(2\sqrt{(\theta-y)/y}\) below \(\theta\) and \(-2\sqrt{(y-\theta)/(1-y)}\) above. The common bound \(C/\sqrt{y(1-y)}\) is integrable. Balance gives \(\pi\theta-\pi(1-\theta)=0\) in the limit. Then
\[
 \delta^{-2}\int_a^b(t^2-R^2)p_R(t)\,dt\to
 -4\,\frac{3\pi}{8}\big[(1/2)^2+(1/2)^2\big]=-3\pi/4,
\]
using \(a,b\to1\). Thus the limiting coefficient of \(\sqrt\gamma\) starts with \(-\lambda^2/2\). Directly at zero field \(g''(0)/d^2\sim-\sqrt\gamma\): in \(g''(0)=-\langle |w/h|\chi h^3\rangle\) the measure \(\chi h^3\,dk/(2\pi)\) has mass \(d/2\) by (3) and its derivative, and concentrates at \(|k|/(cD)=1\) by the interior exponential bound and exterior estimates in §3 of [coupling.md](coupling.md). The latter bound the exterior weighted mass including \(1+|k|/(cD)\) by \(O(cD)=o(d)\). Use (C6) at the edge. This separate check needs no uniformity of higher counting-field derivatives in the weak limit.

## 5. Strong coupling

Let \(\tau\downarrow0\) at fixed \(r=e^\lambda\), and use the envelope \(n_0(x)=\tau^2/[x^2(x^2+1/4)+\tau^2]\). Uniformly on the real line both reservoir fillings and \(N(\ell_m)\) are bounded by \(C_r n_0\) by (2), and \(\int n_0=O(\tau)\). The inhomogeneous term \(Z_0=\Pi-p(\ell_m)\) is \(O_r(n_0)\) by the bounded difference of the log odds. From (21),
\[
 0\le Z-Z_0\le C_r n_0 P_1^- Z .
\]
Thus \(Z\) is bounded in sup norm by a constant, \(Z=O_r(n_0)\), and one more convolution gives \(Z-Z_0=O_r(\tau n_0)\). Replacing each reservoir's log odds by its bare drive changes \(Z_0\) by at most \(C_r\tau n_0\), since \(\log|U(2+2ix)|^2=O_r(\tau)\). As \(\int_0^\infty x n_0(x)dx=O(\tau^2\log(1/\tau))\), this gives the error in (S1).

The remaining integral in (S2) is
\[
 \tfrac12 I(\tau)+\tfrac12 I(r\tau)- I(\sqrt r\,\tau),\qquad
 I(t)=\int_0^\infty x\log\left(1+\frac{t^2}{x^2(x^2+1/4)}\right)dx .
\]
With \(y=x^2\), factor the numerator as \((y+u)(y+v)\), \(u+v=1/4,\ uv=t^2,\ u\sim4t^2\). Direct integration gives
\[
 I(t)=\tfrac12[(1/4)\log(1/4)-u\log u-v\log v]
     =2t^2(1-\log(16t^2))+O(t^4\log(1/t)).
\]
This proves the second line of (S1).
