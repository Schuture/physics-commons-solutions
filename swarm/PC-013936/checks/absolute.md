# Certificate for the absolute cumulant slopes at \(c/d=3\)

**Status.** Computer-assisted interval calculation. This is a direct calculation from (21) for comparison with measurement of the time-linear cumulants. It does not use the BFT coefficient to infer the paired slope. Use the dependencies in [certification.md](certification.md). From this directory run

    python3 absolute.py 260 41

to reproduce [absolute.txt](absolute.txt). For a coarser check try cutoff 80, order 36. The two inputs are the cutoff in \(k/c\) and the composite Gauss order. The coupling for this certificate is fixed in the script. As for the other certificates the NumPy solve is used only to propose candidate values which are then checked with Arb.

## 1. Recursion without differencing

Use dimensionless rapidity \(x=k/c,\ \tau=d/c=1/3\) as in [certification.md](certification.md), and write \(P^\pm\) for the kernels \(P(x-y)\pm P(x+y)\) integrated on the positive half-line in \(dy\), \(P(x)=1/[\pi(1+x^2)]\). Set
\[
 D=\ell_R-\ell_L,\qquad B=P^- Z,\qquad
 \Phi(Y)=\log(1+n(e^Y-1)).
\]
Taylor subscripts on these functions here denote the coefficient **before** multiplication by the factorial. The equations are
\[
 D=2\lambda+P^+\Phi(D),\qquad Z=\tfrac12\Phi(D)-\Phi(D/2-B).
\]
Let \(F_j(Y,k)=[\lambda^j]\sum_{m=2}^j k_m Y^m/m!\) for a series of zero constant term and a list of weights \(k_m\). For the Bernoulli cumulants divided by \(n\) use
\[
 k_2=1-n,\quad k_3=k_2(1-2n),\quad k_4=k_2(1-6\chi),\quad
 k_5=k_3(1-12\chi),\quad k_6=k_2(1-30\chi+120\chi^2).
\]
These follow by differentiating \(\Phi\). Each has modulus at most 1 for real \(0\le n\le1\) (for \(k_5\) use \(|t(3t^2-2)|\le1,\ t=1-2n\)). Now \(B_1=0\) and for \(j\ge2\)
\[
 S_j=\tfrac12 F_j(D,k)-F_j(D/2-B,k),\qquad
 Z_j=n(B_j+S_j),\qquad B_j=P^-[n(B_j+S_j)].
\]
For the final scalar integral transpose the dressing. With \(V=(1-P^- n)^{-1}x\),
\[
 \frac{g^{(j)}(0)}{d^2}=-\frac{2j!}{\pi\tau^2}\int_0^\infty V n S_j\,dx .
 \tag{J1}
\]
Thus \(V,B_2,\ldots,B_5\) suffice. The \(D_j\) through \(j=5\) are enclosed directly at every real node by (2). More explicitly write \(U(z)={}_0F_1(;2+2ix;z),\ z=4\tau\) here. Use
\(D=2\lambda+2\Re\log[U(ze^\lambda)/U(z)]\) for real \(\lambda\). The derivatives of \(U(ze^\lambda)\) use the powers of \(z\partial_z\), expanded by Stirling numbers of the second kind, and \(\partial_z^m U={}_0F_1(;2+2ix+m;z)/(2+2ix)_m\). The log coefficients follow by equating the derivative of a function to the function times its logarithmic derivative.

## 2. Exact-integrand bounds

Use \(H=1+2\tau,\ C=16/7,\ A(b)=\tau^2\exp(4\tau/b)\) as in the coefficient certificate. Use \(F_j(Y)\) with omitted list to mean \(k_m=1\). Define nonnegative scalar lists \(d,b,r,G\) recursively, starting from \(d_1=2H,\ b_1=G_1=0,\ r_1=2\):
\[
 r_j=F_j(d),\qquad G_j=\tfrac12 F_j(d)+F_j(d/2+b),\qquad
 d_j=(H-1)r_j,\quad b_j=(H-1)G_j .
\]
In the script the lists \(r,G\) are named direct and g. For real arguments
\[
 |S_j|\le G_j,\quad |D_j-2{\bf1}_{j=1}|\le (h-1)r_j,\quad
 |B_j|\le (h-1)G_j,\quad |Z_j|\le n h G_j .
\]
Indeed use \(|k_m|\le1\), dominate the odd kernel by the even one, and use
\((1-P^+ n)^{-1}P^+ n\,1=h-1\). These inequalities follow together by induction since \(F_j\) uses only the previous orders.

On the Gauss disks of [certification.md](certification.md), \(|D_j|\le C d_j\) and \(|B_j|\le C b_j\) by the convolution equations evaluated on complex output rapidities with the same positive real majorants under the integrals. Bound \(|n S_j|\) there by \(G_j^z\) computed as for \(G_j\) but with arguments \(C d,C b\) and weights bounding the actual Bernoulli cumulants, namely
\[
 20,\quad 20\cdot9,\quad 20(1+6\cdot20),\quad
 20\cdot9(1+12\cdot20),\quad 20(1+30\cdot20+120\cdot400).
\]
These use \(|n|\le4,\ |\chi|\le20,\ |1-2n|\le9\). Thus for checking the integral equation for \(B_j\) use Gauss bound \(E_Q\,2(C/\pi)(4 C b_j+G_j^z)\), with \(E_Q\) as in [finite.md](finite.md). Beyond the cutoff \(L\) its input is bounded by \(t_j=H A(L)G_j/L^4\). For \(V\) halve the bounds on \(W\) in [certification.md](certification.md). Denote the complex bound on \(V\) by \(V_{\max}\).

## 3. Carrying uncertainty from one order to the next

The discrete defects are calculated with Arb using the candidate values (hats) at every node, including lower orders used in \(S_j\). As in [finite.md](finite.md) and [certification.md](certification.md), \(T_h^+\), the positive discrete kernel including \(n\), has maximum row sum at most
\(\rho=2\arctan(\pi\tau)/\pi+2 E_Q(C/\pi)4<1\), and \(T_h^+\Omega\le\omega_1\), with
\[
 \Omega(x)=1-(\arctan(L-x)+\arctan(L+x))/\pi,\qquad
 \omega_1=4/(\pi L)+16A(L/2)/L^4 .
\]
Both conditions are checked by the code. If the uniform perturbation to an equation is at most \(e\) plus a tail \(t\Omega\), its error after inversion is bounded pointwise by
\[
 (e+t\omega_1)/(1-\rho)+t\Omega .
\]
This follows by the Neumann series and positivity of the majorant. Use this directly for \(V\) with the sum of discrete defect and quadrature bound for \(e\).

Suppose the preceding \(B_i\) errors are bounded by \(e_i+t_i\Omega\), \(e_1=t_1=0\). For \(1\le i<j\) set \(u_i=d_i/2+{\bf1}_{i\ge2}\), which bounds \(|D_i/2-\hat B_i|\) by the script's test on candidate values. In the discrete integral equation the extra error due to the lower orders is at most
\[
 \rho\,[F_j(u+e)-F_j(u)]+\omega_1 [F_j(u+e+t)-F_j(u+e)] .
\]
To see it expand each monomial with one or more perturbations, replace all weights by 1 and all factors by the indicated absolute bounds. Terms containing \(\Omega\) can use \(\Omega^k\le\Omega\) for \(k\ge1\). Apply the two row estimates. Add this to the discrete defect and quadrature error, and invert with tail \(t_j\Omega\) as above to produce \(e_j\). The final node evaluations in (J1) use these enclosures directly in the polynomial for \(S_j\). Their additional scalar Gauss error before the prefactor is \(E_Q V_{\max} G_j^z\).

## 4. Scalar tails

For \(x\ge L\) use \(h-1\le d_0/x^2\), \(d_0=8\tau+16H A(L/2)/L^2\) by [certification.md](certification.md). Also \(x\le V\le xh\) by (C3). With \(A=A(L)\), \(|n-\tau^2 x^{-4}|\le U_n x^{-6}\), where \(U_n=R_\tau+A^2/L^2\) for \(R_\tau\) of [finite.md](finite.md), since the difference of odds and filling is at most the squared odds.

Put \(d_i^t=2{\bf1}_{i=1}+d_0 r_i/L^2,\ u_i^t=d_i^t/2+d_0 G_i/L^2\). Then \(|S_j|\le F_*=\tfrac12 F_j(d^t)+F_j(u^t)\). The leading terms in the two arguments are \(2\lambda,\lambda\). Thus
\[
 \begin{split}
 a_j&=(2^{j-1}-1)/j!,\qquad
 B_e=L^2(F_*-(2^{j-1}+1)/j!),\\
 |S_j-a_j|&\le B_e/x^2+1200 F_* A/x^4 .
 \end{split}
\]
Indeed the change of the arguments away from their leading terms is bounded by the stated lists of errors at \(L\), times \(L^2/x^2\). In the absolute expansion every error monomial contains at least one such factor. Also \(|k_m-1|\le1200n\) by expanding the five weight polynomials. Finally
\[
 |V n S_j-\tau^2 a_j/x^3|\le
 [A(B_e+1200 F_* A/L^2)+U_n a_j+d_0 A F_*]/x^5 .
\]
This proves the last enclosure in the code by elementary integration. As in the other certificates all operations used in the bounds, including the addition of errors to the proposed candidates, are interval operations.
