# Sharper constants from the adjoint tilt

**Summary [proved].** Under the hypotheses of the scalar problem, the construction in [ENERGY.md](ENERGY.md) can also give the following choices. On \(0<\delta\le.134\) this improves the coefficient there from .004 to .005. Two uniform choices give larger coefficients than the corresponding rows in that paper. I use a bilinear identity for oppositely tilted laws and an integral over time in place of sampling on a mesh.

## 1. Bounds [proved]

Write \(L=\log(2/\delta)\), \(n=\lceil A L/\delta^2\rceil\) and \(P=Cn\). The cubic cell has side between \(P/8\) and \(P/4\) actual midpoint wavelengths. Each row gives \(W_3(\delta)\ge c\delta^2/L\) for \(0<\delta\le d_0\).

| \(d_0\) | \(c\) | \(A\) | \(C\) | \(r_0\) | \(\sigma\) | \(v\) |
|---:|---:|---:|---:|---:|---:|---:|
| .134 | .005 | 105 | 6500 | .87 | .002 | .66 |
| .5 | .00227 | 175 | 6500 | .87 | .002 | .66 |
| .5 | .00115 | 127 | 500 | .79 | .025 | .564 |

Use the notation and grid of ENERGY.md §§1–5, with \(r=r_0+2\sigma\). The constant \(v\) bounds \(-4\log\cos(\pi r/2)/\pi^2\) as in (E6). All period estimates apply as stated except that in the last row we only have \(n\ge700\) instead of 800. For this row repeat the table at (E8). In its six ranges in order the last column can be replaced by
\[
             .64,\quad .27,\quad .265,\quad .42,\quad .69,\quad 1.04 .
\]
Evaluate the same endpoints at 700, including \(j=n\) using the decreasing expression there. The loss column stays the same. All six bounds are smaller than .68 times 1.60 minus .68 times the corresponding loss, as required for this row.

## 2. A bilinear identity [proved]

Write \(\mathbb E_s\) for reference expectation tilted by \(e^{sX}\), \(X=\sum_i x_i\) as in (E2). Use \(v_s\) of ENERGY.md and the pole construction \(h_s,v_s^*\) of [RAMP.md](RAMP.md) §3, (D6), which works for any such disjoint positive gaps. On their union \(D\) we have
\[
 K_y(v_{-s}'-s v_{-s})\to1,\qquad
 K_y((v_s^*)'+s v_s^*)\to h_s/x .
\]
Test the first equation with \(v_s^*\) and the second with \(v_{-s}\), and subtract. The derivative terms cancel in the limit by symmetry of the energy form (E4). The other two terms cancel already for each \(y>0\), by skew symmetry. Thus
\[
           \frac1{h_s}\int_D v_s^*=\int_D v_{-s}(x)\frac{dx}x,\qquad
           h_s^{-1}=1-\frac s\pi\int_D v_{-s}(x)\frac{dx}x.               \tag{P10}
\]
The second identity uses (D6). Endpoint estimates for taking the limits are the ones in (E4), with the pole separated from \(D\).

For a function supported on \(D\),
\(\mathcal E(f,f)\ge .39\|f\|_2^2\). As in the unweighted row estimate of ENERGY.md §4, integrate the kernel from a gap to the empty intervals on the extended grid of enclosing width .876. Even the nearest 40 pairs contribute at least \(1.23\), using convexity and centering the wider enclosing gaps at the actual enclosing centers. There are two orders of the cross terms in the form, giving \(1.23/\pi>.39\). By (E4)–(E6),
\[
 \|v_{-s}\|_2^2\le \frac{\pi n v}{4\cdot .39},\qquad
 h_s^{-1}\le 1+\frac{|s|}\pi\sqrt{\frac{\pi n v}{4\cdot.39\cdot .126}},
\]
using \(\int_D x^{-2}dx\le1/.126\).

Put \(H=1+.75/(.126\pi)\). The Cauchy and Jensen estimate in RAMP.md §3 and (E5) give
\[
 \frac{\mathbb E_s \prod_i x_i^{-1/2}}{\mathbb E_0 \prod_i x_i^{-1/2}}
               \le \sqrt{H/h_s}.
\]
For \(s\ge0\) we may instead use the bound 1. Indeed the derivative of the log ratio is the difference of the two means of \(X\), the first one with the extra weight \(\prod_i x_i^{-1/2}\). The order argument for the roots of the two monic polynomials in ENERGY.md §4 works unchanged with the factor \(e^{st}\) in both single-variable measures. Thus the first mean, equal to the sum of the first set of roots, is no larger than the second for every \(s\).

## 3. Integrating around an extremum [proved]

Let \(L_0=\log(2/d_0), m=A L_0/d_0^2\), \(y=(1-.5/m)/3\), \(u=y\delta\), and \(t=nu/v\). We have \(m\le n\le (A+.2)L/\delta^2\). Since \(W=\sum_i(A_i+B_i-2x_i)/n\), (E6) and the preceding estimates at \(s=\pm 2u/v\) give
\[
 \mathbb E_{\rm inv}\big(e^{tW}+e^{-tW}\big)\le R(L)e^{v t^2/(2n)},\qquad
 R(L)=1+\sqrt{H\left(1+\frac2{3v\pi}
                  \sqrt{\frac{(A+.2)L v\pi}{4\cdot.39\cdot .126}}\right)}.
\]
If \(\sup |q|\ge u\), at a maximizing point of the appropriate sign use the deterministic curvature bound \(|q''|\le3.6\) of ENERGY.md §5. Then
\[
       \int_0^P(e^{tq}+e^{-tq})dx
             \ge e^{tu}\int_{-P/2}^{P/2} e^{-3.6t x^2/2}dx
             \ge \frac{e^{tu}}{1.001}\sqrt{\frac{2\pi}{3.6t}}.
\]
For the Gaussian tail, \(P\sqrt t/2\ge10\) since \(n\delta\ge A L_0/d_0\). Integrating the expectation and using invariance now bounds the probability of failure by
\[
 1.001 P \sqrt{3.6t/(2\pi)}\,R(L)e^{-nu^2/(2v)}
 \le
 1.001\,\frac{C(A+.2)L}4\sqrt{\frac{3.6(A+.2)L}{12\pi v}}\,
        R(L)\exp\big((2.5-A y^2/(2v))L\big)<1.                            \tag{P11}
\]
In table order the logs of the last upper bound at \(L_0\) are below \(-.107,-.179,-.097\). The logarithmic derivatives are at most \(2.5+1.75/L_0-A y^2/(2v)<0\) in each case, since \(R'/R\le1/(4L)\). The same elementary series checks as in ENERGY.md suffice for the rounded constants.

A successful orbit has \(\|q\|_\infty\le\delta\Lambda/3\) with \(\Lambda=1-(3r_0-2)/(2n)\). Apply the construction of ENERGY.md §5, obtaining coefficient at least
\[
            (3r_0-2-6\sigma)/((1+d_0)(A+.2)).
\]
These values exceed respectively .005012, .002275 and .001153.

**Numerical.** scripts/pole.py and scripts/pole.out include independent principal-value quadrature for the two sides of (P10) at 1, 2, 5 and 10 gaps. The errors were below \(10^{-12}\). The script tests the tilt comparison, shorter period coefficients, integrated extremum inequality and the arithmetic of (P11). The pilot lines compare several parameter choices using a different estimate on the pole. No conclusion relies on that pilot.

**Dependencies [proved as used].** The proof uses just the results specified above from ENERGY.md and RAMP.md and their dependencies. The Gaussian integral follows by squaring the integral and using polar coordinates.
