# A finite test invisible to every freely propagated intensity measurement

**Status.** The matching identities are exact. The downstream separation at the stated finite spectral radii and time is computer-assisted, using [verify.py](verify.py), [trial.gz](trial.gz) and [bounds.txt](bounds.txt). The check uses no measured fields. This is a separate test of the mechanism of [hidden.md](../hidden.md), without taking the spectral radius to zero.

## Profiles

Use centers \(iH\), \(H=1,2\), and \(z=iH+a r e^{i\theta}\), \(a=3/10\). Each center has an inner patch \(0\le r\le2/5\) and an outer patch \(3/5\le r\le1\), numbered in order of center, then inner before outer, starting at zero. Their probability laws \(g_j\,dA\) have uniform angle and radius densities
\[
 w_0(r)=\frac{6r}{.16}(1-r^2/.16)^2,\qquad
 w_1(r)=\frac{60r}{.64}u^2(1-u)^2,\quad u=(r^2-.36)/.64,
\]
on the respective intervals. The subscript on \(w\) is the patch index modulo two. Equivalently the squared radii use scaled beta laws with shapes \((1,3)\), \((3,3)\). Write \(B_d\) for the even spatial cap equal to 1 up to distance \(d\), falling as \(1-10t^3+15t^4-6t^5\) over the next half unit (\(t\) is the fractional distance) and zero beyond. Set
\[
 E=B_{2.25},\qquad d(X)=B_{.25}(X)-[B_{.25}(X-1.5)+B_{.25}(X+1.5)]/2,
\]
\[
 b=(.0975,.0975,.0525,.0525),\qquad c=.094(-1,1,.5,-.5),\qquad
 \rho_j=b_j E\pm c_j d,\qquad f_0=\sum_j g_j\rho_j .
\]
Use the upper sign for A and the lower sign for B. All decimal parameters are exact. Each \(\rho_j\) is nonnegative, bounded by \(r_j^*=b_j+|c_j|\), and has derivative bounded by \(3.75r_j^*\). The varying caps have disjoint interiors within the plateau. The integrals are \(m_j=5b_j\) with total \(M=1.5\). Denote the primitives from the left by \(R_j\). Both velocity populations occupy the same region with different mixtures of narrow and broad velocities.

The global spectrum and the local spectral mass at each height agree between signs. Every local harmonic spectral moment agrees by the circular mean property. At each fixed \(\xi=\Re z\) the two outer-minus-inner differences give identical contributions to the projected intensity after multiplying the second by \(1/2\), since the odd part of \(\eta-H\) integrates to zero. Thus **all** free intensity profiles agree, for all \(X,T\). This proves the cancellations directly as in (4) of [hidden.md](../hidden.md). The gradients in this example are linked by design. The [three-stream test](../certificate/README.md) separately addresses independent gradients.

## Signal

At \(T=3/2\) take mean intensity in \([-1/2,1/2]\) for A less that for B, and the population of patch 0 in the same cell for B less that for A. This time was selected by a target-only scan before the two-height field runs. With \(z^\#=-\bar z\), uniqueness of (3) of the proof gives \(F(-X,T,z^\#)=m(z)-F(X,T,z)\), since both profiles are even in space and invariant under spectral reflection, \(v\) is odd under the reflection and the kernel is invariant. Thus only \(X=1/2\) needs checking. The first signal is eight times the A-minus-B difference in \(\int\eta F\,dA\), the second twice the B-minus-A difference in \(\int_{\mathrm{patch}\,0} F\,dA\).

## Residual test

We use the maximum-principle error estimate proved in the [primary certificate](../certificate/README.md). For each patch take arbitrary trial functions \(U,P\), write \(\widehat F=g_jP\) on the patch, and put
\[
 Q=\eta(U-6\xi-1/2)+G\widehat F-\sum_k Gg_k\,R_k(U).
\]
For \(z\) on patch \(j\), let \(\kappa\) bound \(K f_0(z)\) at every position. With the original pushforward cumulative \(H\), let \(e=\widehat F-H(1/2-K(\widehat F-m/2)-vT,\cdot)\). Then
\[
 \eta |e|\le g_j\left(\eta |P-R_j(U)|+\frac{r_j^*}{1-\kappa}|Q|\right).
\]
Indeed \(Q\) is \(\eta\) times the displacement of the argument of \(H\) from the trial point, up to sign. The error in \(\int\eta\widehat F\) is at most \(\int\eta |e|\). For the integral restricted to patch 0 with weight one it is at most \(\int\eta |e|/.7\), using the spectral test argument of the primary certificate and \(\eta\ge.7\).

For physical radii in \([x,y]\) from height \(H\), the two normalized patch potentials at that height are at most \(\log(2H+y)-L_{\rm in}(x)\), where \(L_{\rm in}\) is the direct inner log potential (1) in the primary certificate with radius .12 and argument distance \(x\). Indeed the direct angular log mean is increasing in both radius arguments, and the image log mean is that of the center. For the other height use \(\log((3+y)/(1-y))\). Since the sum of the two populations at each height equals the sum of their \(b\)'s times \(E\), dividing the sum of these upper potentials weighted by \(b\) by \(H-y\) gives an upper bound \(\kappa\). The code checks this is less than .9 on every radial panel, covering the full occupied set. This proves admissibility, and the tighter individual bounds are used in the residual.

## Exact radial and angular integration of the trial

In each radial panel the trial functions are linear interpolants of the knot coefficients in
\[
 P(r,\theta)=\Re\sum_{m=0}^{M_*}p_m(r)e^{im\theta},
\]
and similarly for \(U\). Constants are real. Nonconstant modes vanish at the origin. The file is a gzip text file with integer header giving panel count, last mode and common divisor for the coefficients. The remaining integers are in A,B order, then patch order, then \(U,P\), ascending radial knots, ascending modes and real, imaginary parts. The trial was produced by interpolating a numerical solution, using [fit.py](fit.py), but **only these integers** are used in the proof.

For one source patch write \(w\) for its radial density. Its complex moments of \((r e^{i\theta})^m\) are \(M_0=\int w p_0\), \(M_m=\int w t^m\bar p_m(t)\,dt/2\) for \(m>0\). Its weighted CDF contribution is \(H M_0+a\Im M_1\). For a receiving point at the same height the direct log potential has coefficients
\[
 L_0=M_0\log a+\int w(t)p_0(t)\log\max(r,t)\,dt,\qquad
 L_m=-\frac{A_m+B_m}{2m}\quad(m>0),
\]
\[
 A_m=\int_{t<r}w(t)p_m(t)(t/r)^m\,dt,\qquad
 B_m=\int_{t>r}w(t)p_m(t)(r/t)^m\,dt.
\]
These follow by expanding \(\log|1-z|\) in a Fourier series in the smaller over the larger radius and integrating angles. The equal-radius logarithm is integrable, and a single source radius has zero radial probability. The resulting integrals at each knot use only powers of \(t\), \(1/t\) and powers times \(\log t\) on each spline panel. At zero the vanishing modes are used directly. Negative moments with divergent lower endpoint are never needed. This explains the prefix and suffix integrals in the code.

For an image or a different height, put \(b_0\) equal to the receiving center minus the source center and \(\Delta=b_0+a r e^{i\theta}\). The log potential is
\[
 M_0\log|\Delta|-\Re\sum_{m=1}^{M_*}\frac{M_m}{m}(a/\Delta)^m
\]
with moments conjugated for an image. The sum is exact, since there are no higher angular modes in the trial density. The code evaluates the Taylor series in \(r e^{i\theta}\) up to order \(J=36\) using the binomial expansion of \((1+x)^{-m}\) and the log series. For a source point, \(a r\) divided by its distance to the receiving center is at most \(3/7\). Thus the discarded log series is bounded by
\[
 \frac{(3/7)^{J+1}}{(J+1)(1-3/7)}\sum_m \max_t |p_m(t)|.
\]
The code adds this bound per source. Green potentials use image minus direct log. Uniform \(Gg_j\) values at knots require only the circular mean of a log and the constant-mode radial integrals above.

## Between the knots

For a twice differentiable function on a rectangle with sides \(h,k\), the error of bilinear interpolation is at most \((h^2\sup |F_{rr}|+k^2\sup|F_{\theta\theta}|)/8\). Apply one-dimensional linear interpolation twice and use that the interpolation operator has norm one. One-sided derivatives at panel boundaries suffice. For each residual, the angular average of the absolute value of the bilinear interpolant is at most the larger of the two averages of absolute corner values on the bounding radial rows, by convexity and periodicity. The verifier adds the interpolation remainders and integrates the normalized radial weight exactly in each panel.

Here are the derivative bounds used by `derivative_cost`, including behavior near the origin.

* Sup bounds for a spline Fourier series and its first two angular derivatives are sums of the coefficient moduli weighted by \(1,m,m^2\), maximized over the two rows. Its radial derivative uses the row difference divided by \(h\), and the second radial derivative vanishes within the panel. With \(U_1,U_2\) denoting derivative bounds in the coordinate being tested, the first two derivatives of \(R_j(U)\) are bounded by \(r_j^* U_1\) and \(r_j^*(U_2+3.75 U_1^2)\).
* Denote by \(L,L_2\) the bounds \(a,0\) on the first two derivatives of the receiving point for the radial calculation and \(a r_{\max},a r_{\max}\) for the angular one. A log distance with minimum distance \(v>0\) has bounds \(L/v\), \(L_2/v+(L/v)^2\). For uniform exterior potentials one may use distance to the source center. For a trial exterior potential subtract also the source radius from the minimum center distance and multiply by the sum of the maximal coefficient moduli.
* For a same-height direct log let \(W\) bound \(w(t)/t\), namely \(6/.16\) or \(60/(16\cdot.64)\). Then the constant mode of a unit density has radial derivative bounded by \(\min(1/r,Wr/2)\le\sqrt{W/2}\) and second derivative bounded by \(3W/2\). For a variable constant coefficient multiply the latter bound by \(\max|p_0|\). Nonzero modes have angular second derivative contribution bounded by \(m\max|p_m|/2\). In the radial direction,
\[
 L_m''=w(r)p_m(r)/r-
       \big((m+1)A_m+(m-1)B_m\big)/(2r^2).
\]
Hence an absolute bound is
\[
 W\max|p_m|+\frac{m+1}2\int \frac{w(t)|p_m(t)|}{t^2}\,dt.
\]
For \(t<r\) use \((t/r)^m/r^2\le1/t^2\), and for \(t>r\) use \((r/t)^m/r^2\le1/t^2\) when \(m\ge2\). For \(m=1\) the latter coefficient vanishes. On the first panel at the origin \(p_m(t)=p_m(h)t/h\), so the integral there is at most \(W |p_m(h)|\). These estimates extend the interpolation bounds to a first panel touching zero.
* The remaining bounds follow by the ordinary product rule for \(Q\) and \(P-R_j(U)\). For example the second derivative of \(Gg_k R_k(U)\) is bounded by \(m_k |(Gg_k)''|+2|(Gg_k)'| r_k^* U_1+|Gg_k| r_k^*(U_2+3.75 U_1^2)\), with each factor bounded as above.

## Check

From the run root with Python and python-flint 0.9.0, run

~~~sh
python3 submission/shell-cert/verify.py > .tmp/shell-bounds
diff -u submission/shell-cert/bounds.txt .tmp/shell-bounds
~~~

All quantities used in inequalities are integers or real and complex Arb balls at 144-bit precision. The code checks outward-rounded integer endpoints before printing them. The last inequalities give conservative pass thresholds, and the printed endpoints provide the actual enclosures. Regeneration of the trial is optional. For it, use the software in the main numerical guide and direct the output elsewhere with the option below, since different numerical libraries may change the last integer digits.

~~~sh
python3 submission/shell-cert/fit.py --out .tmp/alternative.gz
python3 submission/shell-cert/verify.py --table .tmp/alternative.gz
~~~
