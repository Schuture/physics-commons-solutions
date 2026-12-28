# Numerical calculator

**Status.** Numerical with resolution checks. The separate exact proofs and Arb certificates use no estimates from this script. Run [predict.py](predict.py) from this directory with NumPy and SciPy. The first two inputs are the dimensionless coupling \(\gamma=c/d\) and the field \(\lambda\) itself. The optional third input is the highest cumulant requested, default 6. The following commands reproduce [predict.txt](predict.txt).

    python3 predict.py 3 1.0986122886681098 8
    python3 predict.py 1 -1.0986122886681098 6
    python3 predict.py 3 1.0986122886681098 8 --cut 64

The row g is \(g(\lambda)/d^2\), gap6 is \((g-f_{\rm dyn})^{(6)}(0)/d^2\) and gj is \(g^{(j)}(0)/d^2\). The field affects only the first result and the choice of grid. The default double-precision example takes \(0.05\le\gamma\le100,\ |\lambda|\le3,\ 1\le j\le16\). These are intended example ranges, with no implication that arbitrary inputs in these ranges give a target accuracy. The formula and its Taylor recursion have no such restrictions. For high orders monitor the last three columns. Increasing the starting cutoff uses dense matrices with quadratic storage and cubic factorization time.

## How it works

Use \(x=k/c\), the odd and even kernels \(P^-,P^+\), and Taylor **coefficients** as in [absolute.md](absolute.md). Compute the two log odds by the positive series described in [scaling.md](scaling.md). For \(B=P^-Z\), set \(a=-\log(\sqrt{n_L n_R}+\sqrt{(1-n_L)(1-n_R)})\). Iterate
\[
 Z=a-\log[1+N(\ell_m)(e^{-B}-1)],\qquad B\gets P^- Z .
\]
For close reservoirs compute the affinity entering \(a\) as one minus half the squared distance of the two unit vectors of square roots. For large \(B\) or small affinity use logarithmic summation. In exact arithmetic the discrete iteration contribution to the error in g is bounded by the printed estimate, using the sup defect divided by \(1-\max P^- N(\ell_m)\) and propagating this through the final scalar integral. This diagnostic does not bound floating-point or mesh errors.

For the derivatives let \(D=\ell_R-\ell_L,\ Y=D/2-B\). For either shift \(A=D,Y\) write \(m=N(\ell_L+A),\ \chi_A=m(1-m)\), \(A_0=0\). The nonlinear part of coefficient \(j\) of the pressure increment is
\[
 F_j(A)=\frac1j\sum_{i=1}^{j-1}i A_i m_{j-i},\qquad
 m_j=\frac1j\sum_{i=1}^j i A_i(\chi_A)_{j-i}.
\]
These are the chain rule and series multiplication. Thus the two factored dressing matrices give all the remaining Taylor orders by
\[
 \begin{split}
 D_j&=(1-P^+ n)^{-1}(2{\bf1}_{j=1}+P^+ F_j(D)),\\
 S_j&=F_j(D)/2-F_j(Y),\qquad
 B_j=(1-P^- n)^{-1}P^- S_j,\qquad Z_j=n B_j+S_j .
 \end{split}
\]
Here \(S_j\) includes the local factor \(n\), which was pulled out in (J1). Integrate \(Z_j\) directly against \(-2j!\,x/(\pi\tau^2)\) with \(\tau=1/\gamma\). The sixth discrepancy is evaluated separately by (C2). The coefficient \(\alpha_x\) uses the exponentially scaled modified Bessel function via (C4).

The outputs include the leading tail correction \(-(e^\lambda-1)^2/(2\pi L^2)\) at cutoff \(L\) in \(x\), and its derivatives \(-(2^j-2)/(2\pi L^2)\) for \(j\ge1\). This follows from \(Z\sim\tau^2(e^\lambda-1)^2/(2x^4)\) at fixed nonzero field by (20)–(21), with \(O(x^{-6})\) error also for each derivative by local analyticity and the convolution tail estimates. The correction addresses the final scalar integral only.

## Resolution checks

The four runs at any inputs use composite Gauss orders \(8,13,13,15\), at cutoffs \(L,L,2L,3L\), refining near zero at strong coupling. The last columns give signed changes between consecutive runs. The two default examples at opposite fields give g values in the ratio nine to the shown accuracy, as required by exchanging \(d_L,d_R\) and changing the density units. At starting cutoff 64 the example with \(\gamma=3\) gives the six Taylor derivatives, discrepancy and finite value inside the corresponding [absolute](absolute.txt), [coefficient](certified.txt) and [finite-field](finite.txt) enclosures to displayed precision. At the last refinement the change of the absolute sixth is below \(2.1\,10^{-7}\) and that of the discrepancy below \(6.1\,10^{-10}\). These figures assess convergence of this particular example.
