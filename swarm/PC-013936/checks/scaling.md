# Independent tests of the full-field coupling limits

**Status.** Numerical checks with refinement and residual estimates. [The proof of the limiting formulas](../scaling.md) does not use this script. To reproduce [the output](scaling.txt) from this directory with NumPy and SciPy run

    python3 scaling.py > scaling.txt

The test takes \(d=1,\ e^\lambda=4\). To compute the limiting weak coefficient we integrate both sides of the scalar balance in (S1), with \(t^2=j^2+(R^2-j^2)\sin^2\theta\), \(j=a,b\) respectively. This removes both endpoint singularities. A bracketed scalar solve and Gauss–Legendre integration with 16, 32 and 64 points agree to the printed digits, \(R\simeq1.456635483\), coefficient \(-3.010998871\).

For comparison we solve (21) at finite coupling by
\[
 Z=-\log(e^{-B}+e^{-V-K^-Z}),\quad
 B=\Pi,\quad V=-\tfrac12\log(n_Ln_R).
\]
Compute the log odds for each reservoir by positive summation in log coordinates as in §3 of [coupling.md](../coupling.md). With \(D_j=2\sqrt{d_j/c}\) the ratio from term \(m\) to \(m+1\) is bounded by \(D_j^2/(x^2+(m+1)^2/4)\). The retained terms stop on a tail of grid points only when this bound is below \(1/1.01\) and the current term divided by the sum is below \(e^{-48}\), so the geometric remainder is negligible.

* For weak coupling take \(D=2/\sqrt\gamma\) up to 1024, uniform mesh in \(x=k/c\), and zero-padded FFT convolution of the odd extension. The zero-grid value is exactly zero. Use Newton updates starting from \(B\). If \(e\) is the fixed-point defect and \(s^2=\operatorname{logistic}(B-V-K^-Z)\), solve for the update \(e+s(1-sK^-s)^{-1}sK^-e\) by conjugate gradients. The discrete integral operator is symmetric and entrywise nonnegative with maximum row sum \(\theta<1\) on these grids. The last column estimates the scalar integral error due to unfinished iteration by the sup defect divided by \(1-\theta\), times the total absolute quadrature weight in the scaled output. At \(D=1024\) halving the spacing at cutoff \(8D\) changes the scaled slope by \(2.2\,10^{-8}\) or less. Doubling that cutoff to \(16D\) at the finer spacing changes it by \(8.7\,10^{-6}\) or less. The resulting \(g/(d^2\sqrt\gamma)\) is about \(-3.0110685\), compared with \(-3.0111380\) at \(D=512\) with the same cutoff ratio. No tail correction was added in the weak runs.
* For strong coupling use composite Gaussian panels with geometric spacing near \(x=O(1/\gamma)\). Iterate the right hand side for \(Y=K^-Z\) with pressure \(Z\) as above. On \(Y\ge0\) its scalar derivative is at most \(\operatorname{logistic}(B-V)\). Use the norm of the discrete kernel times this derivative envelope for the residual estimate. Add the leading tail \(-9/(2\pi\,{\rm cut}^2)\) from \(Z\sim9/(2\gamma^2 x^4)\). At \(\gamma=16384\) the last two resolutions differ by less than \(10^{-8}\) in \(g/d^2\). The differences from the logarithm **including its constant in (S1)** at \(\gamma=1024,4096,16384\) are about \(-0.8400,-0.2838,-0.0900\), respectively.

The residual estimates address iteration of the discretizations only, in exact arithmetic applied to their computed defects. Floating-point, mesh and tail errors are monitored by refinement here. The separate Arb certificates concern the moderate-coupling benchmarks.
