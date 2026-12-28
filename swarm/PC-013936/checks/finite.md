# Finite-field certificate

**Status.** Computer-assisted enclosures for \(g/d^2\) and one-sided lower bounds on \((f_{\rm dyn}-g)/d^2\), using the strict comparison [proved here](../global-sign.md). To reproduce [the output](finite.txt) use the dependencies of [the coefficient certificate](certification.md) and run in this directory

    python3 finite.py 3 2 170 31
    python3 finite.py 3 3 170 31
    python3 finite.py 4 3 170 31
    python3 finite.py 6 3 170 31

The first two inputs are \(c/d\) and \(r=\exp\lambda\), both rational. The code uses Arb intervals, including interval verification of the defects of all NumPy solutions. No time stepping or sixth-order extrapolation enters these bounds.

## Quantities to bound

Use \(x=k/c\), \(\tau=d/c\), \(t_R=r\tau\), \(P(x)=1/[\pi(1+x^2)]\) as in [certification.md](certification.md), and \(n_L,n_R\) in these variables. Let \(B=K^-Z\). A form of (21) without singular arguments is
\[
 Z(x)=-\log\left[\sqrt{(1-n_L)(1-n_R)}+
                            e^{-B(x)}\sqrt{n_Ln_R}\right].
\]
For \(B\ge0\) its derivative with respect to \(B\) lies between zero and \(n_R\). Also, for the exact solution \(0\le Z\le[p(\ell_R)-p(\ell_L)]/2\) by (20)–(21) and \(a_+\ge\lambda>0\). Compute
\(g/d^2=-2(\pi\tau^2)^{-1}\int_0^\infty xZ(x)\,dx\).

For the velocity zero in (G4), put \(m_S=n_L\) on \(x>0\) and \(n_R\) on \(x<0\). Verify negativity of the numerator
\(W_{\rm sp}=2x+P*(m_S W_{\rm sp})\) at a positive test \(\xi\) chosen from a preliminary float solution. The actual numerator \(W_0/c\) is bounded above by \(W_{\rm sp}\), since its signed input is the pointwise **minimum** of the two reservoir fillings times the numerator, and inversion with \(m_S\) preserves positivity. Therefore \(0<\xi<\kappa_0/c\).

On \(0<x<\xi\), use (G4) with the transposed weight at least \(2x\) in these units. Its positive pressure residual
\(-\Phi_R(-a_+)-\Phi_L(a_+)\) is increasing in \(a_+\) up to \(\delta/2\), and \(a_+\in[\lambda,\delta/2]\). Thus
\[
 \frac{f_{\rm dyn}-g}{d^2}\ \ge\
 \frac{1}{\pi\tau^2}\int_0^\xi x\,
 \left[-\log(1+n_R(1/r-1))-\log(1+n_L(r-1))\right]dx .               \tag{F1}
\]
The bracket is nonnegative. Both fillings are decreasing for \(x\ge0\). For example iterate (1) from \(-\mu\) up to the solution, bounded by (2); the gap contracts using \(Kn\) after the first step. The iterates are even and nonincreasing on the positive axis because convolution preserves this property for nonnegative even decreasing inputs, as is seen by writing them as superpositions of symmetric intervals. Hence the code uses the right endpoint for \(n_R\), the left for \(n_L\) on each subinterval, drops negative lower estimates, and integrates \(x\) exactly.

## Analytic and quadrature bounds

Use the same Gauss estimates and positive inverse argument as in [certification.md](certification.md). Write \(E_Q=L2^{2m}/[(2m+1)\binom{2m}{m}^2]\), and \(A(t,b)=t^2 e^{4t/b}\). On real \(x\ge b>0\), (2) gives \(e^{\ell_t}\le A(t,b)x^{-4}\). For near panels of radius \(1/16\) define for complex \(q\)
\[
 p_0=q^2(q^2+1/4),\qquad D_t=t^2 U_t(2+2iq)U_t(2-2iq)
\]
where the series \(U_t\) has argument \(4t\). On real \(x\) we can write
\[
 Z=\tfrac12\log(p_0+D_\tau)+\tfrac12\log(p_0+D_{t_R})
                      -\log(p_0+D_\tau e^{a_+}).
\]
Here \(a_+(q)\) is the analytic continuation of (20) from the positive half-line by its convolution formula. On the real line
\(0\le a-\lambda\le D=4\tau(r-1)\), using \(0\le b_{\rm pair}\le p(\ell_R)-p(\ell_L)\), (4), and \(P\le1/\pi\). At imaginary height \(|y|\le u=1/16\), its change has modulus at most \(Du/(1-u)^2\) by partial fractions for \(P'\). The recursive boxes in the code verify that the three log arguments have real parts above \(10^{-6}\) and moduli below \(10^9\) on \(0\le\Re q\le9,\ 0\le\Im q\le u\), with this enclosure for \(a_+\). Reflection in the real axis covers the lower half-strip. For near disks extending to \(\Re q<0\), the same bounds apply by evenness of the \(D_t,p_0\) and use of a common complex box for \(a_+\) on the full real line. Series tails after term 27 are added with geometric ratio \(4t/28^2\). This gives \(|Z|<50\) on all near disks. The boxes also verify \(|n_R|<8\). The bound \(|n_L|<8\) is checked in the same pass.

On far disks, \(\Re q\ge 7,\ |\Im q|\le 3/4\). Put \(C=16/7\). Splitting the convolution at input modulus \(7/2\) bounds
\[
 |a_+|\le\lambda+C\left[D/(1+49/4)+16 A(t_R,7/2)/7^4\right].
\]
This uses \(|P(x+iy)|\le CP(x)\) and the real bound on \(b_{\rm pair}\) by the pressure difference. The code checks that \(A(t_R,7)e^{|a_+|}/7^4<1/2\) using this upper estimate. Dividing the three log arguments by \(p_0\) then gives disks of radius below \(1/2\) centered at 1, so the same bounds for \(Z\) and the fillings hold. For \(W_{\rm sp}\) use the absolute bound \(W_{\max}\) of [certification.md](certification.md) with \(t_R\) in place of \(\tau\), by domination with \(n_R\).

Both discrete integral maps have sup Lipschitz constant at most
\[
 \rho=\frac{2}{\pi}\arctan(\pi t_R)+2 E_Q (C/\pi)8 <1 .
\]
Indeed \(\int n_R dx\le 2\pi t_R\) on the full line by (3), and \(0\le n_R\le1\). Thus its convolution with \(P\) is bounded by the integral of \(P\) over the centered interval of length \(2\pi t_R\), by moving mass inward. The second term covers the row quadrature error for the two half-lines. For the signed velocity equation the solver uses the even and odd parts but bounds the defect in the original full-line norm by summing the two errors.

The nodal errors are bounded by the discrete defects plus quadrature and tail terms, divided by \(1-\rho\). For \(B\) these extra terms are \(2E_Q(C/\pi)50\) and \(A(t_R,L)/(2L^4)\). For \(W_{\rm sp}\) they are \(2E_Q(C/\pi)8W_{\max}\) and \(A(t_R,L)(2L+B_W)/L^4\), where \(B_W\) is the real bound on the correction to \(2x\) from [certification.md](certification.md) with \(t_R\). At the test point multiply the nodal error by \(\rho\) and add the latter two terms. In the final scalar integral multiply the \(B\) error by the discrete positive sum of \(x n_R\), and add \(50(L+1)E_Q\) and the final tail estimate below.

## Scalar tail

For \(x\ge L\),
\[
 \big|e^{\ell_t}-t^2 x^{-4}\big|\le R_t x^{-6},\qquad
 R_t=t^2[1/4+4t+4t^2(e^{2t/L}+e^{4t/L})].
\]
Indeed for \(U_t(2+2ix)\) separate the constant and linear terms, use \(2\Re[4t/(2+2ix)]=4t/(1+x^2)\), and bound the remaining exponential series by \((2t/x)^2 e^{2t/x}/2\). The quadratic \(|U_t-1|^2\) contributes at most \((2t/x)^2e^{4t/x}\). On this same tail
\[
 0\le a_+-\lambda\le B_a/x^2,\qquad
 B_a=16\tau(r-1)+16 A(t_R,L/2)/L^2
\]
by splitting the convolution at \(x/2\). Write \(E=e^{B_a/L^2}\). Applying \(0\le y-\log(1+y)\le y^2/2\) to the three logs after division by \(p_0\) shows that
\[
 \left|Z-\frac{\tau^2(r-1)^2}{2x^4}\right|\le R/x^6,\quad
 R=\tfrac12(R_\tau+R_{t_R})+
 \frac{A(\tau,L)^2+A(t_R,L)^2}{4L^2}
 +rE(R_\tau+\tau^2 B_a)+\frac{[r E A(\tau,L)]^2}{2L^2}.
\]
Thus the tail of the integral of \(xZ\) is \(\tau^2(r-1)^2/(4L^2)\) with absolute error at most \(R/(4L^4)\).
