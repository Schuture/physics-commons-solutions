# Certificate for the number-sharp junction

**Status.** Computer-assisted interval bounds for (R2)–(R3) in [junction.md](../junction.md). Use the dependencies of [certification.md](certification.md) and run

    python3 variance.py 185 31

to generate [variance.txt](variance.txt). For a quick check use cutoff 38 and order 27, which separates the gaps but has wider bounds on the absolute variances. The program uses \(t_L=d_L/c\in\{1/3,0\}\), \(t_R=d_R/c=1\). The vacuum filling is zero. Throughout \(x=k/c\), the bare velocity input is \(2x\), and the full-line kernel is \(P(x-y)=1/[\pi(1+(x-y)^2)]\) integrated in \(dy\). Thus the zero is in units of \(c\) and the variances are in units of \(c^2\).

## 1. A trial position for the splice

Use the positive input \(b\) printed as cut in the code, treated as a rational decimal via Arb. Let \(m_b\) splice the right filling on \(x<b\) with the left above \(b\), and define
\[
 W_b=(1-Pm_b)^{-1}2x,\qquad H_b=(1-Pm_b)^{-1}1 .
\]
For all such inputs and the true solution, \(m_b\le n_R\), \(H_b\le H=1+2t_R\) by (3). In the notation \(A_t(z)=t^2e^{4t/z}\) use
\[
 B=\frac{2H}{\pi}\left(16+\frac{A_{t_R}(4)}{16}\right),\qquad
 |W_b(x)-2x|\le B,\qquad \int m_b |W_b|\,dx\le\pi B.
\]
For the last bound dominate by \(n_R(1-Pn_R)^{-1}2|x|\), transpose the inverse and apply \(h_R\le H\). The pointwise bound follows by convolution.

Composite Gauss quadrature splits the positive axis at \(b,8,L\) with \(2,32,2(L-8)/3\) equal panels on the three pieces, and reflects it to cover the other half. For the first two pieces the disk radii (half a panel) are at most \(1/8\). Use analytic continuation of each separate integrand from the appropriate side of \(b\). For both nonempty reservoirs the strip test in [certify.py](certify.py) verifies \(|n|\le4\), and the last piece uses the far-disk test there. Thus for all disks we may use
\[
 C=16/7,\quad |P|\le C/\pi,\quad |H_b|\le CH,\qquad
 |W_b|\le 2(L+1)+CB=W_{\max}.
\]
As in [certification.md](certification.md), the Gauss error factor per half-axis before the integrand bound is \(E=L2^{2m}/[(2m+1)\binom{2m}{m}^2]\), \(m\) the order. Use \(\rho=2\arctan(\pi t_R)/\pi+2E(C/\pi)4\) for the positive discrete row bound by [finite.md](finite.md), since the splice is dominated by \(n_R\).

Compute the discrete full-line defects of both proposed solutions with interval arithmetic. For efficiency the script performs the sums with even and odd kernels acting on half-sums and half-differences of the inputs, then reconstructs both signed outputs. To the resulting sup defects add \(2E(C/\pi)4\) times the respective complex bound. For inputs beyond \(L\) use \(t_W=A_{t_R}(L)(2L+B)/L^4\) and \(t_H=A_{t_R}(L)H/L^4\). As in [certification.md](certification.md), a corrected defect \(e\) with tail \(t\) gives the pointwise error bound
\[
 (e+t\omega_1)/(1-\rho)+t\Omega(x),
 \quad \Omega(x)=1-\frac{\arctan(L-x)+\arctan(L+x)}{\pi},\quad
 \omega_1=\frac4{\pi L}+\frac{16A_{t_R}(L/2)}{L^4}.
\]
Both \(\rho<1\) and the row estimate for \(\Omega\) are checked. This also bounds the error in the one-step evaluation of \(W_b(b)\) from the proposed nodes. Indeed at \(b\) use the same row bounds on those errors and add the quadrature error and \(t_W\Omega(b)\), with no discrete defect there. The script takes \(\epsilon\) equal to the absolute candidate value at \(b\) plus this bound. The label “reference error at cut” includes the candidate magnitude.

## 2. The actual splice

Write \(W,H_{\rm sp},\kappa\) for the true spliced functions and zero in these units. By §1 of [global-sign.md](../global-sign.md) the derivative of any velocity ratio is at least \(2/H\). Hence the zero of \(W_b\) is within \(H\epsilon/2\) of \(b\). Between the two positions \(|W_b|\le H\epsilon\) by monotonicity of the ratio. In the equation
\(W=2x+P[n_L W_++n_R\min(W,0)]\), where here \(W_+=\max(W,0)\), the residual of \(W_b\) thus has magnitude at most \(H^2\epsilon^2/(2\pi)\). Secants are dominated by \(n_R\), so
\[
 \|W-W_b\|_\infty\le \delta_W=H^3\epsilon^2/(2\pi),\quad
 |\kappa-b|\le \Delta=H(\epsilon+\delta_W)/2,\quad
 \|H_{\rm sp}-H_b\|_\infty\le H^2\Delta/\pi .
\]
The last inequality uses the support of the difference of the two fillings and the positive dressing bound. These errors are added to the node enclosures for the final scalar integrals.

Compute the base integral for \(V_{\rm B}/c^2\) using the signs and the susceptibility at the trial split, with \(W,H_{\rm sp}\) enclosed as above. In (R3) integrate up to the trial split. The error in each gap before the factor \(1/\pi\) is at most
\(\Delta H^3(\epsilon+\delta_W)/4\) from the changed endpoint, since on this interval \(|W|\le H(\epsilon+\delta_W)\). The base integral before \(1/(2\pi)\) may use twice this bound by the triangle inequality. The Gauss error in each half-line scalar integral is at most \(E W_{\max}\,20(CH)^2\) before the prefactors, using \(|n(1-n)|\le20\).

## 3. Tails

Only the base variance needs tails. For \(|x|\ge L\), \(A=A_{t_R}(L/2)\), use
\[
 H_{\rm sp}-1\le d_0/x^2,\quad |W-2x|\le w_0/x^2,\quad
 d_0=8t_R+16HA/L^2,\quad w_0=4B+16A(L+B)/L^2 .
\]
Split the convolution at \(|y|=|x|/2\). For the inner part of \(W-2x\) use the first-moment bound in §1. For the outer use \(|y|^{-4} A(2|y|+B)\) as envelope. The charge estimate is the one proved in [certification.md](certification.md). On the appropriate reservoir tail the susceptibility differs from \(t^2/x^4\) by at most \((R_t+2A_t(L)^2/L^2)/x^6\), using the odds estimate in [finite.md](finite.md) and \(0\le u-u/(1+u)^2\le2u^2\) for \(u\ge0\). The scalar absolute integrand \(|W|\chi_0 H_{\rm sp}^2\) differs from \(2t^2/|x|^3\) by at most
\[
 |x|^{-5}\left[
 2(R_t+2A_t(L)^2/L^2)+
 A_t(L)\left(\frac{w_0}{L}(1+d_0/L^2)^2+2d_0(2+d_0/L^2)\right)
 \right].
\]
This gives the tail correction \(t^2/L^2\) with error bounded by the bracket divided by \(4L^4\), for each side before the measure factor. The zero reservoir contributes exactly zero. The program checks that the gap enclosures are strictly ordered.
