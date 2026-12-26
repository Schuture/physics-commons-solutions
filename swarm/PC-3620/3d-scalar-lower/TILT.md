# A sharper constant from a tilted polynomial

**Summary [proved].** The construction of PERIOD.md gives
\[
 W_3(\delta)\ge 0.00052\,\frac{\delta^2}{\log(2/\delta)},\qquad
 n=\left\lceil280\,\frac{\log(2/\delta)}{\delta^2}\right\rceil,\qquad
 P=2\cdot10^7 n
 \quad (0<\delta\le1/2).                                                   \tag{T1}
\]
The cubic cell side is between \(P/8\) and \(P/4\) wavelengths at the actual gap midpoint. This note improves the constants by replacing the concentration argument and the estimate for the mean. It uses only NOTES.md §§1–3 and 6, the density formula (8), and PERIOD.md §§1–3. The two other lower bounds can be read independently of this note.

## 1. A polynomial for each real tilt [proved]

Use the adjusted gaps of PERIOD.md, equation (P1), and the notation there. For clarity each gap \(I_i\) lies inside a closed interval of length \(r h\), where
\[
                 h=1/n,\qquad r=.76 ,
\]
and these **enclosing** intervals have centers exactly \(h\) apart. The actual gap widths are \(g_i\).

Use the uniform linear phase distribution in NOTES.md. Let \(X=\sum_i\mu_i\) and \(W=\sum_i(a_i+b_i)-2X\). For a real parameter \(s\), write \(\mathbb E_s\) for expectation with the density multiplied by \(e^{sX}\) and renormalized. The induced measure on the \(t_i=\mu_i\) has density proportional to
\[
 \prod_{i<j}(t_j-t_i)\ \prod_i\frac{e^{s t_i}}{\sqrt{-R(t_i)}}\qquad (t_i\in I_i) .        \tag{T2}
\]
This follows by changing variables in (8), combining the two inverse images on each circle. Define the monic polynomial
\[
 C_s(z)=\mathbb E_s\prod_i(z-\mu_i).
\]
It satisfies \(L_i(e^{s z}C_s)=0\) for each \(i\), using the real integral defining \(L_i\) in PERIOD.md. In fact inserting the additional variable \(z\) converts the product of differences into a Vandermonde in \(n+1\) variables. Interchanging \(z\) and \(t_i\) reverses its sign while preserving every integration domain and weight. Thus \(C_s\) has one simple zero \(z_i=z_i(s)\) inside each gap, and \(C_0=C\) by uniqueness. Differentiation in \(s\) is legitimate by compactness and integrability, and the roots depend smoothly on \(s\) by simplicity. Comparing coefficients of degree \(n-1\) yields
\[
   \mathbb E_s X=\sum_i z_i,\qquad
   \operatorname{Var}_s X=\sum_i z_i'.                                    \tag{T3}
\]

For each \(i\) define a probability measure \(\nu_i\) on \(I_i\) with density proportional to
\[
 \frac{G_{i,s}(t)}{\sqrt{(t-a_i)(b_i-t)}},\qquad
 G_{i,s}(t)=\frac{e^{st}}{\sqrt t}
      \prod_{j\ne i}\frac{|t-z_j|}{\sqrt{(t-a_j)(t-b_j)}} .
\]
Use \(E_i\) for expectation under this measure. Its mean is \(z_i\) by the orthogonality just proved. This auxiliary measure is introduced for the root equations. Write
\[
 R_i=(z_i-a_i)(b_i-z_i),\qquad v_i=E_i[(t-z_i)^2]/R_i .
\]
Here \(v_i\) is a normalized variance, distinct from the slit height used in PERIOD.md. We claim that \(v_i\le .62\) uniformly in the tilt.

### 1.1 One-variable inequality [proved]

Throughout \(I_i\) the second derivative in \(t\) of \(\log G_{i,s}\) satisfies
\[
 (\log G_{i,s})''(t)\le \tfrac12\big((t-a_i+.24h)^{-2}+(b_i+.24h-t)^{-2}\big).
\]
Indeed each factor in the product contributes at most half the absolute difference of the inverse squares of the distances to the two endpoints. This half-difference is \(\int_{a_j}^{b_j}|t-x|^{-3}dx\). The contribution from \(1/\sqrt t\) is the same integral on \(( -\infty,0]\). Enlarge this disjoint union to the two exterior rays at distance \(.24h\) from \(I_i\).

Pass to \(t=(a_i+b_i+g_i u)/2\), \(-1<u<1\). The upper bound for the second derivative in \(u\) becomes
\[
 \sigma^2\frac{1+\sigma^2u^2}{(1-\sigma^2u^2)^2}
 \le .38\frac{1+u^2}{(1-u^2)^2},\qquad
 \sigma=\frac{g_i}{g_i+.48h}\le\frac{.76}{1.24}.
\]
It follows that the ratio of the density in \(u\) to the density proportional to
\(e^{a u}(1-u^2)^{-.69}\) has concave logarithm for **any** real \(a\). Choose \(a\) to match the means. Such a value exists, since the latter mean \(m_a\) has derivative equal to a positive variance and limits \(\pm1\) by exponential concentration at the endpoints as \(a\to\pm\infty\). The ratio is at least one on an interval and at most one outside. If the laws are different, take the two ends \(l,b\) of the interval. Integrating \((u-l)(u-b)\) against the first law minus the second gives a nonpositive value. Equal means and masses thus give a variance bounded by the variance of the second law.

For the comparison law let \(d=1.62\). Integrating the derivative of \(e^{a u}(1-u^2)^{.31}\) gives for \(a>0\)
\[
 m_a'=1-m_a^2-(d-1)m_a/a .
\]
The positive root \(b_a\) of \(1-b_a^2=d b_a/a\) is \(2a/(d+\sqrt{d^2+4a^2})\). It satisfies \(b_a'<b_a/a\). Whenever \(m_a\le b_a\), we have \(m_a'\ge b_a/a\), since \(m_a\ge0\) and the right side of the differential equation decreases with the mean. Starting at zero this rules out \(m_a<b_a\) on any interval. Hence
\[
 m_a'\le (1-m_a^2)/d ,
\]
also at \(a=0\) and for negative \(a\) by continuity and symmetry. The normalized variance in the original variables is variance in \(u\) divided by one minus the square of its mean. This proves \(v_i\le 1/d<.62\).

### 1.2 Coupled derivatives [proved]

Differentiate the mean relation \(z_i=E_i t\) using the logarithmic derivative of the weight, \(t-\sum_{j\ne i}z_j'/(t-z_j)\), up to the normalizing constant. Put \(y_i=z_i'/R_i\). We obtain
\[
 y_i=v_i+\sum_{j\ne i}T_{ij}y_j,\qquad
 T_{ij}=-\frac{R_j}{R_i} E_i\frac{t-z_i}{t-z_j}\ge0.                       \tag{T4}
\]
For the sign, subtract \(1/(z_i-z_j)\) from \(1/(t-z_j)\) in the expectation. Equivalently
\[
 T_{ij}=\frac{R_j}{(z_j-a_i)(z_j-b_i)}
 \left(1-E_i\left[\frac{(t-a_i)(b_i-t)}{R_i}\frac{z_j-z_i}{z_j-t}\right]\right).
                                                                            \tag{T5}
\]
This follows by clearing denominators and using \(E_i t=z_i\). In particular the parenthesis is nonnegative. The same sign holds for any choice of \(z_j\) outside \(I_i\) in this parenthesis with \(\nu_i\) fixed.

For \(d=|i-j|\) the prefactor in (T5) is at most
\[
 C_d=\frac{d-\sqrt{d^2-r^2}}{d+\sqrt{d^2-r^2}}
     =\tanh\left(-\tfrac14\log(1-r^2/d^2)\right).
\]
Enlarge both intervals to the enclosing ones, increasing the numerator and decreasing the denominator. In units of \(h\), set the enclosing center for \(i\) to zero and take the other center to be \(d\) by reflection if needed. The ratio \(((r/2)^2-(z-d)^2)/(z^2-(r/2)^2)\) attains its maximum at \((d+\sqrt{d^2-r^2})/2\).

After replacing the prefactors by \(C_d\), pair the contributions to the row from left and right at distance \(d\). An absent neighbor can be added with any point in its fictitious enclosing interval, since its contribution is nonnegative. In the same units, for any \(x,t\in[-r/2,r/2]\) and \(z_\pm\in\pm d+[-r/2,r/2]\), we have
\[
 \frac12\left(\frac{z_+-x}{z_+-t}+\frac{z_--x}{z_--t}\right)\ge .82 .          \tag{T6}
\]
Indeed for \(t\ge x\) both fractions are minimized at the right endpoints. The average there is
\(1-(t-x)(r/2-t)/(d^2-(r/2-t)^2)\). The largest possible loss is at most
\(\max_{0\le u\le r}(r-u)u/(d^2-u^2)=(1-\sqrt{1-r^2/d^2})/2<.18\), by differentiation. Reflection handles \(t<x\).

Apply (T6) with \(x=z_i\), translating and scaling the coordinates. Since
\(E_i[(t-a_i)(b_i-t)]/R_i=1-v_i\), we conclude
\[
 \sum_{j\ne i} T_{ij}
 \le (1-.82(1-v_i))\,2\sum_{d\ge1}C_d
 \le (1-.82(1-.62))\cdot.656 .
\]
For the last bound use \(\tanh u\le u\) and
\[
 2\sum_{d\ge1} C_d\le\tfrac12\left(-\log(1-r^2)
                    +\tfrac23\frac{r^2}{1-r^2/4}\right)<.656 ,
\]
as in NOTES.md §4. Thus (T4), the maximum norm and \(4R_i\le g_i^2\) give
\[
 \operatorname{Var}_s W=4\sum_i R_i y_i
 \le\frac{.76^2\cdot .62}{1-.656(1-.82(1-.62))}\,\frac1n
 <\frac{.66}{n}.                                                          \tag{T7}
\]
This holds for every real \(s\). Write \(m=\mathbb E_0 W\). The second derivative of \(\log\mathbb E_0 e^{u(W-m)}\) equals \(\operatorname{Var}_{-2u} W\). Integrating (T7) twice and applying the exponential bound with \(u=\pm nt/.66\) proves
\[
                  \mathbb P(|W-m|\ge t)\le2e^{-nt^2/1.32}\qquad(t>0).        \tag{T8}
\]

## 2. A bound on the mean [proved]

Use the analytic function \(k\), its imaginary boundary value \(v\), the intervals \(J_i\) and lengths \(l_i=(ni)^{-1/2}\) of PERIOD.md §2. Put \(\Omega=\bigcup_i(J_i\cup(-J_i))\). We have
\[
                  0\le m=\frac{2}{\pi}\int_{\mathbb R}v(p)\,dp
                   \le\frac{1+\log n}{n}.                                 \tag{T9}
\]
Indeed \(C_0=C\) and (T3) give \(m=\sum_i(a_i+b_i-2\zeta_i)\). Comparing coefficients in \(k'\) gives \(k(p)=p-m/(2p)+O(p^{-3})\). In the Poisson representation for \(\operatorname{Im} k\), put \(p=i_{\mathbb C}Y\), subtract \(Y\), multiply by \(Y\), and let \(Y\to\infty\). This gives the equality.

For the upper bound, for \(y>0\) the same representation gives
\[
 \pi\int v(p)\left(1-\frac{\operatorname{Im} k(p+i_{\mathbb C} y)-v(p)}{y}\right) dp
 =\tfrac12\iint\frac{(v(p)-v(t))^2}{(p-t)^2+y^2}\,dp\,dt .
\]
Use the total mass of the Poisson kernel and interchange \(p,t\) in one copy of the integral. As \(y\downarrow0\) the left side tends to \(\pi\int v\). In fact \(\operatorname{Re}k'\) vanishes on the interior of \(\Omega\) at the boundary. For fixed \(n\) the vertical difference quotient there is bounded by \(C_n(1+\operatorname{dist}(p,\partial\Omega)^{-1/2})\) for \(0<y<1\), using the square-root singularities of \(k'\). This is integrable on \(\Omega\), and \(v=0\) elsewhere.

Use monotone convergence on the right and keep only pairs with exactly one argument in \(\Omega\). For \(p\in\pm J_i\) put \(l(p)=l_i\). The two adjacent zero intervals of length \(.11l_i\) used in PERIOD.md §2 give an integral of \((p-t)^{-2}\) of at least \(2.28/l_i\), by convexity and \(|J_i|\le.52l_i\). Thus
\[
 2.28\int_\Omega v^2/l\le \pi\int v,\qquad
 (\int v)^2\le\int_\Omega v^2/l\ \int_\Omega l,\qquad
 \int_\Omega l\le 1.04\sum_i l_i^2 .
\]
Since \(2\cdot1.04/2.28<1\), this proves (T9).

## 3. The full period and the scalar pencil [proved]

Take the edges obtained in PERIOD.md §3 with \(P,n\) of (T1) and choose the initial linear phase uniformly. Each time marginal of \(q(x)=W(\phi(x))\) has the distribution used in (T8). A useful pointwise curvature bound is
\[
 q''=2\left(q^2-\sum_i(a_i^2+b_i^2-2\mu_i^2)\right),\qquad |q''|<4.3 .       \tag{T10}
\]
To check the identity expand \(R/F^2\) in (6) of NOTES.md at infinity. On the left the coefficient of \(z^{-1}\) is \(\big(q^2-\sum_i(a_i^2+b_i^2-2\mu_i^2)\big)/2\), by the expansion of the product or its logarithm after division by \(z\). On the right it is \(-\sum\mu_i''/2=q''/4\). Bound each summand in absolute value by \(b_i^2-a_i^2\le2.01g_i\) and use \(|q|\le .76\).

Use a uniform grid of \(N=\lceil5P n^{1/4}\rceil\) points on the period circle. The chance of exceeding \(.32\delta\) in absolute deviation from \(m\) at some grid point is at most
\[
 2.01\cdot10^8 n^{5/4}\exp(-.32^2 n\delta^2/1.32)<1 .
\]
For the arithmetic, let \(L=\log(2/\delta)\ge\log4\). Replace \(n\) in the prefactor by \(281L e^{2L}/4\), and \(n\delta^2\) in the exponent by \(280L\). The result is below \(.17\) at \(L=\log4\) and its logarithmic derivative is negative since \((5/4)(2+1/\log4)<280\cdot.32^2/1.32\). Choose a successful phase. At an extremum the derivative vanishes, so Taylor's estimate to the nearest grid point gives
\[
 \|q-m\|_\infty\le .32\delta+\frac{4.3\cdot.2^2}{8\sqrt n}<.322\delta .
\]
From (T9), \(n\ge1552\) and \(\Lambda=1-h/8\), it follows that
\[
 .97<\lambda_*:=\Lambda-3m\le1,\qquad
 \rho(x)=1-\frac{\sum_{j=1}^3(q(x_j)-m)}{\lambda_*},
 \qquad \|\rho-1\|_\infty\le\delta .
\]
The medium \(V=(\rho-1)/\delta\) is admissible. The one-dimensional spectrum is contained in the adjusted set by NOTES.md §2. Each point in that set is within \(.005h\) of the original allowed set. The tensor argument in NOTES.md §6 thus gives distance at least \(.11h\) from zero to the spectrum of
\[
 -\Delta-\lambda_*\rho=-\Delta+\sum_{j=1}^3q(x_j)-\Lambda .
\]
Hence the pencil spectrum misses the open interval of radius \(.11h/(1+\delta)\) about \(\lambda_*\). Its containing gap has relative width at least
\[
 \frac{.22h}{(1+\delta)\lambda_*}\ge .22/(1.5n)
       \ge .00052\,\delta^2/L ,
\]
using \(n\le281 L/\delta^2\).

For completeness, to locate the gap ends let \(u\) be unit free approximate eigenvectors at energy \(e(1-\delta^2)\) for any \(e>0\). Testing \(T-e\) with \(\rho^{1/2}u\) gives distance at most \(e\delta\) to the spectrum of \(T\), since \(|(1-\delta^2)/\rho-1|\le\delta\) pointwise and \(\rho\ge1-\delta\). Take \(e\) just below \(\lambda_* /(1+\delta)\) and just above \(\lambda_* /(1-\delta)\). In the limit the gap's lower endpoint is at least \(\lambda_*(1-\delta)/(1+\delta)>0\) and its upper endpoint at most \(\lambda_*(1+\delta)/(1-\delta)\). Average each bound with \(\lambda_*\) on the other side to get
\[
 \frac{\lambda_*}{1+\delta}\le\lambda_{\rm mid}\le\frac{\lambda_*}{1-\delta}.
\]
The side \(P\sqrt{\lambda_{\rm mid}}/(2\pi)\) lies in \([P/8,P/4]\) as claimed.

## 4. Checks and dependencies

**Numerical.** The script scripts/tilt.py and output scripts/tilt.out check the one-variable comparison, the log curvature bound, the pair and prefactor inequalities, tilted zeros and their derivatives, the normalized variance and row estimates, the mass formula by an independent integral, the one-dimensional flux and curvature bounds, and the final constants. In the tested grids up to 100 gaps the largest \(n\operatorname{Var}_s W\) was below .387, and finite differences in (T3) agreed with the computed derivatives to below \(2\cdot10^{-9}\) in the indicated scaled units. These tests use floating point.

**Dependencies [proved as used].** All spectral inputs are as in NOTES.md. This note uses elementary integration, calculus of polynomials, and the explicitly derived harmonic representation in PERIOD.md. No external theorem about tilted polynomial ensembles or concentration is used.
