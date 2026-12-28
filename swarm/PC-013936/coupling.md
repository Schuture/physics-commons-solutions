# Weak and strong repulsion

**Status.** Proved for the coefficient in (25). With \(\tau=d/c\), the scaled sixth-order deficit has the limits
\[
 \boxed{\quad
 \frac{\mathcal C}{d^2}\ \sim\
 \begin{cases}
 \displaystyle\frac{1024}{\pi^5}\tau^4 \log^4(1/\tau),&\tau\downarrow0,\\
 \displaystyle 2\tau\,e^{-8\sqrt\tau},&\tau\uparrow\infty .
 \end{cases}\quad}                                                     \tag{C1}
\]
Multiply by \(-300\) for the sixth derivative of \(g-f_{\rm dyn}\). Both limits concern the coefficient taken **first** at fixed positive coupling. They do not assert a uniform expansion in the counting field. Even when this coefficient vanishes, other terms common to the two predictions can diverge.

## 1. Rescaling

In this file the rapidity variable is \(x=k/c\). Write \(n,h,\chi\) as functions of \(x\), set \(W(x)=w(cx)/c\), and use ordinary \(dx\) integration. The kernel is convolution by \(P(x)=1/[\pi(1+x^2)]\). Write \(r(x)\) for the row at zero of \((1-Pn)^{-1}P\), \(H=h(0)\), \(G=\Gamma/c\). Then
\[
 M=W'(0),\quad G=\int r\chi h|W|\,dx,\quad
 \frac{\mathcal C}{d^2}=\frac{\alpha_x H^2 G^4}{2\pi \tau^2 M^3},
 \qquad \alpha_x=c^2\alpha=\frac{1}{4\tau^2 U(2)^2}.                  \tag{C2}
\]
Here \(U\) is as in (2) at \(z=4\tau\). We have
\[
 \int nh\,dx=2\pi\tau,\quad
 P\le r\le H/\pi,\quad \int rn\,dx=H-1,\quad
 \int r\,dx=H,\quad\int r(1-n)\,dx=1.
\]
Indeed use (3), \(h=1+Rn\) for the rescaled resolvent \(R\), and \(R=P+RnP\).

The functions \(n,h\) decrease on the positive axis. Iterate (1) from the bare drive, then the dressing equation for \(h\) from 1. Each iteration preserves evenness and monotonicity, since convolution of symmetric decreasing nonnegative functions has that property by superposition of centered intervals. Convergence for (1) follows by the upper bound from the exact solution and contraction on the bounded corrections between it and the drive. In particular \(1\le h\le H\le1+2\tau\). Also
\[
 2x\le W(x)\le 2x h(x)\quad(x>0).                                     \tag{C3}
\]
For the upper bound apply \(1-Pn\) to \(2x h-W\). This gives \(2\int (x-q)P(x-q)n(q)h(q)\,dq\), nonnegative at positive \(x\) by pairing \(q=x\pm z\). Invert with the positive odd-sector kernel. The lower bound was proved after (5).

## 2. Strong repulsion

As \(\tau\downarrow0\), (C3) gives \(M\to2\), \(H\to1\). The series in (2) gives \(\alpha_x\sim1/(4\tau^2)\) and
\[
 \chi=(1+O(\tau))\frac{a_0}{(1+a_0)^2},\qquad
 a_0=\frac{\tau^2}{x^2(x^2+1/4)}
\]
uniformly, since \(|(2+2ix)_j|\ge (2)_j\). Hence
\(\int_0^\infty x\chi(x)\,dx=4\tau^2\log(1/\tau)+O(\tau^2)\).
Indeed, on \(\tau<x<1\) the relative error in replacing \(\chi\) by \(4\tau^2/x^2\) is \(O(\tau+x^2+\tau^2/x^2)\), and the other two ranges each give \(O(\tau^2)\). Including a factor \(1/(1+x^2)\) gives the same leading term. By the bounds on \(r,h,W\) we obtain \(G\sim(16/\pi)\tau^2\log(1/\tau)\). Equation (C2) gives the first line of (C1).

## 3. Weak repulsion and the occupied rapidity range

Put \(D=2\sqrt\tau,\ \epsilon=1/D\). By the defining Bessel series, \(U(2)=I_1(2D)/D\), where \(I_j(2D)=\pi^{-1}\int_0^\pi e^{2D\cos\theta}\cos(j\theta)\,d\theta\) for integers \(j\ge0\) (expand \(e^{D e^{i\theta}} e^{D e^{-i\theta}}\)). Thus
\[
 \alpha_x\sim\frac{16\pi}{D}e^{-4D},\qquad
 H=D\frac{I_0(2D)}{I_1(2D)}\sim D,\qquad
 \frac{\tau}{2}\partial_\tau H\sim D/4 .                              \tag{C4}
\]
For the second identity use (5) and \(\partial_D[D I_1(2D)]=2D I_0(2D)\) from the series. For the asymptotics, scale \(\theta\) by \(D^{-1/2}\) and use \(1-\cos\theta\ge 2\theta^2/\pi^2\). This yields \(I_j(2D)\sim e^{2D}/\sqrt{4\pi D}\) for fixed \(j\). The derivative of \(I_1/I_0\) with respect to \(D\) is twice the variance of \(\cos\theta\) in this integral, \(O(D^{-2})\) by the same bound on the second moment of \(1-\cos\theta\). This justifies the last equivalent.

By (2) we have the positive series of [De Nardis et al., (28)](https://arxiv.org/pdf/1308.4310)
\[
 a(x)=\sum_{m\ge1}\binom{2m}{m-1}
        \prod_{j=0}^m\frac{\tau}{x^2+(j/2)^2}.
\]
For verification, the coefficient of \(z^j\) in \(U(b)U(b')\) is \((b+b'+j-1)_j/[j!(b)_j(b')_j]\). Multiply the series by \((b)_j(b')_j\) coefficientwise and use the binomial convolution for falling factorials of \(b+j-1,b'+j-1\). Take \(b,b'=2\pm 2ix\) and include the prefactor in (2). By (3), \(h\) is the weighted average of \((m+1)/2\) in this series.

At \(x=Ds\) the ratio of consecutive terms (from \(m\) to \(m+1\)) is
\[
 \frac{(2m+2)(2m+1)}{4m(m+2)}
 \frac{1}{s^2+((m+1)/(2D))^2}.
\]
The first factor is at most one and tends to one. At \(0<|s|<1\) the distribution of \(m/(2D)\) concentrates at \(F(s)=\sqrt{1-s^2}\). Indeed away from any fixed neighborhood of \(F\), the ratios are bounded above by \(1-\delta\) to the right, and below by \(1+\delta\) to the left after a fixed initial number of terms. The initial terms have bounded ratios and inverses for fixed nonzero \(s\). Using these bounds also for the neighborhood of half the width gives exponentially small relative tails including their first moments. The growing stretch implies \(1-n(Ds)\) is exponentially small, uniformly on \(|s|\le1-\delta'\) for every fixed \(\delta'>0\) by monotonicity. At \(|s|\ge1+\delta'\), geometric summation gives \(h(Ds)=O_{\delta'}(1)\) and \(n(Ds)=O_{\delta'}(|s|^{-4})\). Consequently, extending \(F\) by zero,
\[
 F_D(s)=n(Ds)h(Ds)/D\longrightarrow F(s)
 \quad\text{a.e. and in } L^1(\mathbb R).                             \tag{C5}
\]
Indeed both integrals equal \(\pi/2\), so apply dominated convergence to \(\min(F_D,F)\). The \(F_D\) are uniformly bounded for large \(D\) by (C4).

## 4. The velocity, including at the edge

We need the velocity where the weight contributing to \(G\) concentrates. Set
\[
 U_D(s)=\frac{W(Ds)}{D h(Ds)},\quad g_D=F_D U_D,\qquad
 P_b(s)=b/[\pi(b^2+s^2)].
\]
We will prove local uniform convergence
\[
 U_D(s)\longrightarrow
 \begin{cases}s,&|s|\le1,\\ 2s-1/s,&|s|>1.\end{cases}                 \tag{C6}
\]
The functions \(U_D\) are increasing by [the monotonicity proof](global-sign.md), odd, and bounded by \(2|s|\) in absolute value by (C3). From any sequence take a subsequence converging at almost every point to a monotone \(U_*\), by diagonal selection on the rationals. Then \(g_D\to g_*=F U_*\) locally in \(L^1\), with tails bounded in \(L^1(ds/(1+s^2))\) beyond \(B\) by \(\pi/B\).

Write \({\cal H}\) for the Hilbert transform with kernel \({\rm pv}\,1/(\pi s)\). The dressing equations read
\[
 \frac{F_D-P_\epsilon*F_D}{\epsilon}=1-B_D,\qquad
 \frac{g_D-P_\epsilon*g_D}{\epsilon}=2s-B_D U_D,\qquad
 B_D=(1-n(Ds))h(Ds).                                                   \tag{C7}
\]
On test functions \(\varphi\) smooth with compact support,
\((\varphi-P_\epsilon*\varphi)/\epsilon\to({\cal H}\varphi)'\)
uniformly, with bound \(C_\varphi/(1+s^2)\). Indeed symmetrize the difference quotient in the convolution, use a second difference bounded by \(C\min(t^2,1)\), then integrate the limit by parts. Away from the support use the kernel bound directly. Transposition in (C7) shows that on \((-1,1)\), \(({\cal H} g_*)'=2s\), since \(B_D\) vanishes exponentially on interior compact sets.

This equation with \(|g_*|\le 2|s|F\) and oddness has the unique solution \(sF(s)\). To verify this, \({\cal H}F=s\) inside and \(s-\sqrt{s^2-1}\) for \(s>1\). In the Cauchy integral substitute \(y=\cos\theta\), divide \(1-\cos^2\theta\) by \(z-\cos\theta\) and use \(\int_0^\pi (z-\cos\theta)^{-1}d\theta=\pi/\sqrt{z^2-1}\) by the half-angle substitution for \(z>1\). Continue from the upper half-plane and take real parts. Then \({\cal H}(sF)=s{\cal H}F-1/2\). For uniqueness, \(b=g_*-sF\) has constant Hilbert transform on the open interval. Use the Chebyshev polynomials \(T_j(\cos\theta)=\cos(j\theta)\), \(V_j(\cos\theta)=\sin((j+1)\theta)/\sin\theta\). The three-term recurrence gives \({\cal H}(F V_j)=T_{j+1}\) inside, since \(\int F V_j=0\) for \(j\ge1\). Skew-adjointness on \(L^2\) (Fourier multiplier \(-i\operatorname{sgn}\xi\)) yields \(\int b T_{j+1}=0\) for \(j\ge1\). Also \(\int b=0\). By orthogonality and polynomial density the measure \(b\,ds\) must then be a constant multiple of \(s\,ds/\sqrt{1-s^2}\) on the interval. Its bound by \(3|s|F\) forces that multiple to vanish.

For \(s>1\), (C7) gives distributional limits
\[
 B_D\to 1-({\cal H} F)'=\frac{s}{\sqrt{s^2-1}},\qquad
 B_D U_D\to 2s-({\cal H}(sF))'=\frac{2s^2-1}{\sqrt{s^2-1}}.
\]
Divide the integrals against a nonnegative test function supported just to the left of \(s\), and likewise to its right. These ratios squeeze \(U_D(s)\) by monotonicity. Shrinking the two supports yields \(2s-1/s\). Reflection, monotonicity and continuity of the proposed limit give pointwise convergence also at the two edges and throughout the interior. The limit is the same for every subsequence. A partition of any compact interval into subintervals on which the limit varies by at most an arbitrary tolerance gives local uniform convergence. This proves (C6).

## 5. The derivative at zero and the crossing response

We prove \(M/D\to1\), which would not follow simply by differentiating (C6). By dressing,
\[
 W(Ds)/D^2=2\epsilon s+P_\epsilon*g_D .
\]
Choose \(0<\sigma<1/4\), \(N=\lfloor\sigma/\epsilon\rfloor\ge1\). The Poisson semigroup identity (Fourier multiplier \(e^{-b|\xi|}\)) yields
\[
 P_\epsilon*g_D=P_{N\epsilon}*g_D+
 \sum_{j=1}^{N-1}P_{j\epsilon}*(g_D-P_\epsilon*g_D).
\]
The derivative at zero of the sum is \(O(\sigma+\sigma^2)\) uniformly for small \(\epsilon\). To see this, differentiate the kernels first and use (C7). The linear term contributes \(2\epsilon\) per summand by integration by parts. For the other term use \(|U_D|\le2|s|\). On \(|s|\le1/2\), \(B_D\) is exponentially small and \(\int |s P_b'(s)|ds=1\). On \(|s|>1/2\), \(|sP_b'(s)|\le C b P_1(s)\) for \(0<b<1/4\), and
\[
 \int P_1 B_D=1+\int\frac{P_{1+\epsilon}-P_1}{\epsilon}F_D=O(1)
\]
by (C7) and (C5). Hence the latter contribution sums to \(O(\epsilon\sum j\epsilon)=O(\sigma^2)\). For fixed \(\sigma\) the derivative of the first term tends to \((P_\sigma*(sF))'(0)\) by local convergence and the weighted tail bound. As \(\sigma\downarrow0\) this converges to 1, by smoothness near zero and the vanishing kernel derivative away from zero. This proves the claimed limit for \(M/D\).

Finally, by differentiating the dressing of 1 and using (3),
\[
 \int r\chi h^2\,dx=\frac{\tau}{2}\partial_\tau H\sim D/4.
\]
This positive measure concentrates at \(|x|/D=1\) in relative mass, also when weighted by \(|U_D(x/D)|\). On \(|x|/D\le1-\delta\) use the exponential bound on holes, \(h\le H=O(D)\) and \(\int r=H\). On \(|x|/D\ge1+\delta\) use the uniform bound on \(nh^2(1+|x|/D)\) from §3 and \(\int r(1-n)=1\). On the remaining two neighborhoods \(|U_D|\) approaches 1 in the successive limits \(D\to\infty,\ \delta\downarrow0\), by (C6). It follows that
\[
 G=D\int r\chi h^2 |U_D(x/D)|\,dx\sim D^2/4 .
\]
Substitution in (C2) together with (C4) and \(M\sim D\) proves the second line of (C1).
