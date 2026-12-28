# When does a fourth-order term return?

**Status.** Proved for a class of paired Euler initial laws that includes the condensate. This gives a second derivation of the coefficient in (25). It distinguishes exact equality on a field interval from a difference smaller than every power. The variations of the filling below are mathematical tests of the mechanism. No additional microscopic preparation is postulated for the condensate.

## 1. A relative bound that does not require a power law

Keep the LL kernel, \(v=2k\), final number observable, pair constraint and cost on the right of (6). Allow the reference \(n\) to be any measurable even filling in \([0,1]\), with \(n\le C/(1+k^4)\) and \(\chi=n(1-n)\) nonzero on a set of positive measure. At \(n=0,1\) the cost forces the filling to equal \(n\). Use \(\Phi(u)=\log(1-n+n e^u)\), \(N_n(u)=\Phi'(u)\) for all shifts. Use the biased reservoir \(n_R=N_n(\delta)\) with
\[
 \delta=2\lambda+K\Phi(\delta).
\]
For these other laws the initial pressure per length is \(\langle\Phi(\delta)\rangle/2\), generally different from that of a condensate. Interpret the three slopes \(g,f_{\rm dyn},f_{\rm fixed}\) as in (20), (22), (33) with these data. For \(g\), this follows from the same variational argument. The shift equation has a unique small solution by contraction near zero. On every branch of (13) the linearization of (15) at zero is \(Kn\), so (15) also contracts on a small ball uniformly in the branch. The cost inequality (12) is valid at a forced occupation for the unique admissible value. Equations (9)–(18) now apply, using just the upper tail estimate. This proves (20) after subtracting the indicated initial pressure. In particular the paired slope is still analytic in the field. The Poisson identity (3) is unnecessary here.

Compute \(H_0,M,\Gamma,b_*=\Gamma/M\) by (23) for this \(n\). They are positive by the same dressing estimates. Write \(\epsilon=|\lambda|\), \(\sigma=\operatorname{sgn}\lambda\), and \(b=\sigma\kappa(0)>0\), the **actual** initial zero in oriented coordinates. In particular \(b=b_*\epsilon+O(\epsilon^2)\). Define
\[
 I_j(b)=\int_0^b k^j\chi(k)\,dk,\qquad
 A_0=\frac{H_0^2 M}{2\pi}.
\]
Then for all sufficiently small nonzero real fields,
\[
 \boxed{\begin{aligned}
 f_{\rm dyn}-g
    &= A_0\epsilon^2\big[I_1(b)+I_3(b)/b^2+O(\epsilon I_1(b))\big],\\
 f_{\rm fixed}-g
    &= A_0\epsilon^2\big[2I_1(b)+O(\epsilon I_1(b))\big].
 \end{aligned}}                                                        \tag{Y1}
\]
The errors are **relative** even if the mass is extremely small or sharply localized. Each difference vanishes exactly if and only if \(\chi=0\) almost everywhere in \(0<k<b\). Constants are uniform for a common filling envelope of the specified form, capped by 1, and a common positive lower bound on \(\Gamma\), with \(c\) fixed.

### Proof

Use shifts from \(n\) throughout, so no infinite log odds are differentiated. The small path in (22) exists uniquely by the metric argument of §1 of [global-sign.md](global-sign.md). One may use the strictly positive weight \((1+|k|)/(1+k^4)\) in the metric on shifts since this times a constant dominates \((1+|k|)n\). The initial zero is obtained from the contraction for \(W_0\) there, with the larger of the two fillings as envelope. The derivative in field time follows from dominated convergence, as in §5 of [stationary.md](stationary.md), also for measurable \(n\). All smoothed outputs have bounded rapidity derivatives after removing the bare terms. Thus (26) and its first time derivative hold with the stated uniformity. In particular \(d(t)=\sigma\kappa(t)\) decreases strictly and
\[
 d(t)=b(1-t)+O(\epsilon^2),\qquad D=|d(1)|=O(\epsilon^2).
\]

We retain the true endpoint \(b\) in the residual (27). Write \(y=\sigma k\), and use \(r(k)\) for that residual. For \(0<y<b\), the oriented initial mismatch is \(2\epsilon H_0+O(\epsilon^2)\) in log-odds shifts. Since \(-d'(t)=\epsilon b_*+O(\epsilon^2)\), the duration of the opposite tilt up to time \(t\) is \(\min(t,1-y/b)+O(\epsilon)\) uniformly, including when a switch would fall just outside the path. Thus the difference of the two shifts in (27) equals
\[
 2\epsilon H_0\max(y/b,1-t)+O(\epsilon^2).
\]
Taking the filling difference multiplies this by \(\chi(y)(1+O(\epsilon))\) by the exact derivative \(N_n'(s)=\chi e^s/(1-n+n e^s)^2\). With \(h_t=H_0+O(\epsilon)\) in this strip we get
\[
 \sigma r(\sigma y)
  =\epsilon^2 H_0^2\chi(y)[1+(y/b)^2+O(\epsilon)]\qquad(0<y<b).         \tag{Y2}
\]
For the fixed tilt the bracket is \(2+O(\epsilon)\). In the flowing case only the extra strip \(-D<y<0\) could also contribute, with \(|r|\le C\epsilon^2\chi\). The fixed case has no extra strip and in estimates for it set \(D=0\).

An absolute \(O(\epsilon^2)\) error in the zero or the transposed velocity would be too large for (Y1). Let \(a\) be the paired integrated charge, \(A_1\) that of the comparison path. Put \(I=I_0(b)\). From (27)–(28),
\[
 \|A_1-a\|_\infty\le C\epsilon^2(I+D).
\]
Write \(m_e=P'(a)\) in the notation of (27). This is **even**, hence \(w_e=w_{m_e}\) is odd, \(|w_e(k)|\le C|k|\), and \(w_e(k)=(M+O(\epsilon))k\) on the strips. For the actual final filling \(m_1\) of the flowing path, the integrated charge bound and the log-odds mismatch give
\[
 |m_1-m_e|\le C\chi\big[\epsilon\,{\bf1}_{-D<\sigma k<b}
                                      +\epsilon^2(I+D)\big].
\]
Use \(W_1-w_e=R_{m_1}[(m_1-m_e)w_e]\) and \(|w_e(\kappa(1))|\ge2D\). This proves
\[
 D\le C\big[\epsilon(b I+D^2)+\epsilon^2(I+D)\big],
 \qquad D\le C'\epsilon^2 I.                                          \tag{Y3}
\]
The second inequality follows by absorption since \(b=O(\epsilon)\) and \(D\) is small. The secant in (28) differs from \(m_e\) by at most \(C\chi\epsilon^2 I\) everywhere. Hence \(\|\bar W-w_e\|_\infty\le C\epsilon^2 I\).

Finally \(I^2=2\int_0^b\chi(y)\int_0^y\chi(z)\,dz\,dy\le 2\|\chi\|_\infty I_1(b)\). Replacing \(\bar W\) by \(w_e\) in (28) costs at most \(C\epsilon^4 I^2\). The extra strip with \(w_e\) costs at most \(C\epsilon^2 D^2\). Both are \(O(\epsilon^4 I_1(b))\). Integrating (Y2) against \(w_e\) gives (Y1), with the same proof for the fixed tilt. In particular if \(I_1=0\) then \(D=0\) in (Y3) and the residual vanishes identically.

## 2. Fourth, sixth and other onsets

If \(\chi(k)\sim a_* |k|^p\), \(a_*>0,\ p\ge0\), (Y1) gives
\[
 \begin{aligned}
 f_{\rm dyn}-g&\sim
 A_0 a_* b_*^{p+2}\left(\frac{1}{p+2}+\frac{1}{p+4}\right)
             |\lambda|^{p+4},\\
 f_{\rm fixed}-g&\sim
 A_0 a_* b_*^{p+2}\frac{2}{p+2}|\lambda|^{p+4}.                         \tag{Y4}
 \end{aligned}
\]
This is a statement of leading behavior. For even analytic \(n\) with the strip and tail bounds of §5 of [stationary.md](stationary.md) the analytic split there proves ordinary derivatives through the displayed order. For \(p=0\) the first coefficient is \(3A_0 a_* b_*^2/4\), giving a fourth-order onset. For the condensate \(p=2,\ a_*=\alpha\), recovering \(5{\cal C}/12\). The weights in (Y4) come from the biased partitioning path. The homogeneous current calculation (U3) with no preparation bias has different weights.

A uniform crossover test is to replace \(n\) in (1) by \(n_\zeta=(1-\zeta)n,\ 0\le\zeta\ll1\), in the *reference cost* and use its corresponding two reservoirs. In (Y5) \(A_0,b_*,\alpha\) without subscripts refer to the original condensate. Then, uniformly for any relative rate of \(\epsilon,\zeta\to0\),
\[
 f_{{\rm dyn},\zeta}-g_\zeta
 = A_0\left[\tfrac34 b_*^2\zeta\epsilon^4+
            \tfrac5{12}\alpha b_*^4\epsilon^6\right]
 + O\!\left((\epsilon+\zeta)(\zeta\epsilon^4+\epsilon^6)\right).         \tag{Y5}
\]
Indeed \(\chi_\zeta=\zeta+\alpha k^2+O(\zeta^2+\zeta k^2+k^4)\) near zero. Dressing and its first rapidity derivative change by \(O(\zeta)\), by the difference identity, and \(b=(b_*+O(\epsilon+\zeta))\epsilon\). Insert these expansions in (Y1). This controlled change to the initial law illustrates why attributing a small constant susceptibility to the actual condensate would change the answer. The exact hole coefficient (5) excludes that constant.

## 3. A converse and two kinds of cancellation

There is also a converse that only uses integrated data. Suppose \(I_1(b)>0\) for all small \(b>0\). If the ratio
\[
 \frac{f_{\rm dyn}-g}{f_{\rm fixed}-g}\longrightarrow r_*<1 ,
\]
then necessarily \(3/4\le r_*<1\), and \(I_1\) is regularly varying at zero with index \(s=(1-r_*)^{-1}-2\). This means \(I_1(tb)/I_1(b)\to t^s\) for each \(t>0\). Conversely if \(I_1\) is regularly varying with finite index \(s\) then the ratio tends to \((s+1)/(s+2)\). For the condensate \(s=4\), giving \(5/6\).

To prove it, \(b\) is continuous in the positive field by the initial contraction for \(W_0\) and simplicity of the zero. Thus it takes all small positive values. Integration by parts in (Y1) shows the ratio equals
\[
 1-\frac{D_0(b)}{b^2 I_1(b)}+O(\epsilon),\qquad
 D_0(b)=\int_0^b y I_1(y)\,dy .
\]
Consequently \(bD_0'(b)/D_0(b)\to(1-r_*)^{-1}\). Integrate its logarithmic derivative between \(b\) and \(tb\) and use \(D_0(b)\sim(1-r_*)b^2 I_1(b)\) to get the asserted index. Since \(I_1(b)\le b^2/8\), an index \(s<2\) would make \(I_1(b)/b^2\) increase by a factor bounded away from one under repeated halving for sufficiently small \(b\), which is impossible. Conversely integrate \(t I_1(tb)/I_1(b)\) on \([0,1]\) by dominated convergence. The limiting ratio 1 occurs exactly when \(I_1(tb)/I_1(b)\to0\) for every \(0<t<1\), by monotonicity and the same integral.

In particular a fully frozen band, \(\chi=0\) on \((0,b_0)\), gives **exact cancellation** for sufficiently small fields. By (Y1) this is necessary, up to null sets, for cancellation on a field neighborhood. A different case is a positive susceptibility smaller than every power there. For example take \(n(k)=1-e^{-a^2/k^2}\) near zero with \(a>0\), set \(n(0)=1\), and interpolate smoothly and evenly to \(1/(1+k^4)\) away from zero. Then
\[
 I_1(b)\sim\frac{b^4}{2a^2}e^{-a^2/b^2},\qquad
 f_{\rm dyn}-g\sim f_{\rm fixed}-g
      \sim \frac{A_0}{a^2}\epsilon^2 b^4 e^{-a^2/b^2}.                  \tag{Y6}
\]
Use \(u=a^2/k^2\) and integrate the exponential tail once by parts. The ratio tends to one by the preceding integral test. In this formula replacing the actual \(b\) by its first-order approximation in the exponential would be unjustified. Both differences are strictly positive and smaller than every power. In this example all derivatives at zero do agree. To check smoothness use the real implicit function theorem in the split system of §5 of [stationary.md](stationary.md) at each finite differentiability order. Only the evaluation of \(n\) at a real shifted input changes from the analytic proof. All its derivatives of any fixed order are bounded with the same integrable tail bound as \(n\), and the biased shift is smooth by convolution. The unknowns \(h_t,W_t-v\) still admit holomorphic output strips by the kernel. Work on the real subspace of functions real on the real line. Differentiating the split integrals to any fixed order uses dominated convergence with these bounds, and the linearization at zero is unchanged. Thus the one-sided derivatives exist to all orders and match by (Y6) and the analyticity of \(g\). Neither type of cancellation applies to (1).
