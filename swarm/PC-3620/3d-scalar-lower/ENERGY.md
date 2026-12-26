# A comparison law on the energy grid

**Summary [proved].** An auxiliary distribution of the moving roots gives a sharper uniform concentration bound. Its exponential tilt introduces a skew term in a one-dimensional Dirichlet problem. The term cancels when testing against the solution. This gives an exact variance proxy for all real tilt parameters and also improves the period estimate. In particular, for \(0<\delta\le .15\) the bound is \(W_3\ge .004\,\delta^2/\log(2/\delta)\). On the full range it is \(.002\,\delta^2/\log(2/\delta)\). A shorter-period version gives \(.001\,\delta^2/\log(2/\delta)\) on the full range with \(P=500 n\). All constructions here are smooth.

## 1. Parameters and conclusions [proved]

Set \(L=\log(2/\delta)\), \(n=\lceil A L/\delta^2\rceil\), \(P=C n\). The cell is cubic of side between \(P/8\) and \(P/4\) actual midpoint wavelengths. Each row gives a relative width at least \(c\,\delta^2/L\).

| upper limit on \(\delta\) | \(c\) | \(A\) | \(C\) | \(r_0\) | \(\sigma\) | \(r=r_0+2\sigma\) | \(V_*\) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| .5 | .002 | 196 | 6500 | .87 | .002 | .874 | .66 |
| .15 | .004 | 127 | 6500 | .87 | .002 | .874 | .66 |
| .5 | .001 | 146 | 500 | .79 | .025 | .84 | .564 |

Our gaps obey
\[
 |a_i-(i-r_0)/n|,\ |b_i-i/n|\le\sigma/n .
\]
Thus in energy units multiplied by \(n\), the gaps \(I_i=(A_i,B_i)=(na_i,nb_i)\) lie in enclosing intervals of length \(r\) with centers \(i-r_0/2\). Let \(D=\bigcup I_i\). All the arguments through §4 also allow \(r_0=.8742\), \(0<\sigma\le .0005\), with \(C=16/\sigma\). In §6 we use this to prove
\[
 \liminf_{\delta\downarrow0} L W_3(\delta)/\delta^2
 \ge\frac{(3r_0-2)\pi^2}{-144\log\cos(\pi r_0/2)}>.02621157,
                   \qquad r_0=.8742.                                   \tag{E1}
\]

Use the one-dimensional construction of NOTES.md §§2–3, with the general gap edges of PERIOD.md. The calculations here require just the polynomial and density argument (T2)–(T3) and curvature identity (T10) from TILT.md, the elementary periodic comparison function (Q6) of ASYMPTOTIC.md, and the period formulas and positivity specified in §4. No estimates on higher cumulants are needed.

## 2. Reference distribution and its tilted roots [proved]

Put \(x_i=n\mu_i\), \(X=\sum x_i\), and \(W=(\sum_i(A_i+B_i)-2X)/n\). Write \(R_*(z)=\prod_i(z-A_i)(z-B_i)\). Consider the **reference** probability on \(\prod_i I_i\) of density proportional to
\[
                  \prod_{i<j}(x_j-x_i)\prod_i\frac{1}{\sqrt{-R_*(x_i)}}. \tag{E2}
\]
By (8) of NOTES.md or (T2), the true invariant distribution of the \(x_i\) has Radon-Nikodym derivative
\[
                Y=\frac{\prod_i x_i^{-1/2}}{\mathbb E\prod_i x_i^{-1/2}}
\]
relative to (E2). Here \(\mathbb E\) denotes reference expectation. Write \(\mathbb E_s\) for its normalized tilt by \(e^{sX}\).

The polynomial \(C_s(z)=\mathbb E_s\prod_i(z-x_i)\) has one simple root \(c_i(s)\) in each \(I_i\), with
\[
 \int_{I_i}\frac{e^{st} C_s(t)}{\sqrt{-R_*(t)}}dt=0,\qquad
 \mathbb E_s X=\sum_i c_i(s).
\]
Indeed (T2)–(T3)'s Vandermonde interchange works with any common positive factor in the weight. The monic polynomial with those integrals zero is unique since a difference of degree less than \(n\) would have to change sign in every gap.

Off \(\overline D\) take
\[
 H_s(z)=\frac{C_s(z)}{\sqrt{R_*(z)}},\qquad H_s(\infty)=1,
 \quad g_s(x)=\operatorname{Im}H_s(x+\mathrm i0).
\]
The square root is a product of roots asymptotic to \(z\) for the individual quadratic factors, with cuts on the respective gaps. The upper boundary value is purely imaginary on each gap. Its imaginary part is positive to the left of \(c_i(s)\) and negative to the right. Off the gaps it is zero. By integration around the cuts,
\[
 H_s(z)=1+\frac1\pi\int_D\frac{g_s(t)}{t-z}\,dt .
\]
The formula follows by applying Cauchy's formula to \(H_s-1\), since the jump is \(2\mathrm i g_s\) and the endpoint singularities are integrable.

On \(I_i\) set
\[
 v_s(x)=e^{-sx}\int_{A_i}^x e^{st} g_s(t)\,dt ,
\]
and set it to zero elsewhere. Orthogonality gives zero also at the right end, so \(v_s\) is continuous and nonnegative. Near endpoints it is \(O(\sqrt{d})\) with derivative \(O(1/\sqrt d)\) at distance \(d\), for fixed edges and \(s\). Write \(J(s)=\int v_s\). Then \(g_s=v_s'+s v_s\) almost everywhere. Expanding at infinity gives
\[
      \mathbb E_s X-\tfrac12\sum_i(A_i+B_i)=\frac1\pi\int g_s
                          =\frac s\pi J(s) .                            \tag{E3}
\]

### 2.1 Energy identity

For \(y>0\) write \(K_y\) for convolution with \(t/(\pi(t^2+y^2))\), and \({\cal P}_y\) for the Poisson kernel convolution as in (Q5). On \(D\),
\[
 K_y v_s'+s K_y v_s=1-\operatorname{Re}H_s(x+\mathrm i y)\to1.
\]
The convergence can be integrated on \(D\) against a bounded test function, using the integrable bound by a constant times \(1+\operatorname{dist}(x,\partial D)^{-1/2}\) for \(0<y<1\).

Use the nonnegative symmetric quadratic form given by
\[
 {\cal E}(f,h)=\frac1{2\pi}\iint_{\mathbb R^2}
       \frac{(f(x)-f(t))(h(x)-h(t))}{(x-t)^2}\,dx\,dt .
\]
For \(f,h\) among the \(v_s\), this is finite. Near an endpoint on its interior side the squared difference quotient is bounded by a constant times \((\sqrt{d_x}+\sqrt{d_t})^{-2}\), integrable in the two distances. With one point outside, integrate the kernel in that point, giving at most \(1/d_x\) against the squared function at the interior point. Away from the endpoints use smoothness in the interior and compact support. For these functions
\[
                  \lim_{y\downarrow0}\int f K_y h'={\cal E}(f,h).
\]
In fact integration by parts differentiates the kernel, whose derivative is \((y^2-t^2)/(\pi(t^2+y^2)^2)\), even with integral zero. Symmetrization gives minus half this derivative times the two differences. Dominated convergence gives the formula. Also \(\int v_s K_y v_s=0\) by antisymmetry. Testing the two equations for parameters \(s\) and 0 with \(v_s\) yields
\[
       J(s)={\cal E}(v_s,v_s)={\cal E}(v_s,v_0)\le\sqrt{J(s) J(0)},
                 \qquad J(s)\le J(0).                                    \tag{E4}
\]

### 2.2 Bounding the comparison integral

Let \(F\) be the 1-periodic function of (Q6), here with \(R_0=r\) and translation \(r_0/2\). In particular,
\[
 F(x)=\pi^{-1}\operatorname{arcosh}\max\{1,|\cos(\pi(x+r_0/2))|/
                                      \cos(\pi r/2)\},\quad
 G:=\int_0^1F=-\pi^{-1}\log\cos(\pi r/2).
\]
It solves \((F-{\cal P}_y F)/y\to1\) on \(D\) by the harmonic calculation there, and \(F\le .75\) since \(r\le .876\). On \(D\) we have \(-\partial_y {\cal P}_y v_0=K_y v_0'\to1\) by the calculation above, hence also \((v_0-{\cal P}_y v_0)/y\to1\). Consequently \(v_0\le F\). A positive maximum of \(v_0-F\) would be inside \(D\), and there the difference quotient would have positive liminf by integrating just over an exterior interval where \(v_0-F\le0\), a contradiction. It follows that
\[
 J(0)\le nG,\qquad
 H_0(-u)=1+\frac1\pi\int_D\frac{v_0(t)}{(u+t)^2}\,dt
            \le1+\frac{.75}{\pi(1-r+u)}\quad(u\ge0).                    \tag{E5}
\]
For the first inequality each enclosing interval contributes \(G\). The second uses the Cauchy formula and integration by parts.

By (E3) and (E4), integrate the log moment derivative between 0 and \(s\), in either order according to sign. With \(V(r)=-4\log\cos(\pi r/2)/\pi^2=4G/\pi\) this gives
\[
 \log\mathbb E e^{s(X-\sum_i(A_i+B_i)/2)}\le nG s^2/(2\pi),\qquad
 \log\mathbb E e^{t W}\le V(r)t^2/(2n).                                \tag{E6}
\]

## 3. Returning to the invariant law [proved]

By Jensen's inequality for \(u^{-1/2}\) and evaluation of \(C_0(0)\),
\[
 Y\le\sqrt{\mathbb E\prod x_i/\prod A_i}
    =H_0(0)^{1/2}\prod_i(B_i/A_i)^{1/4}
    \le\left(1+\frac{.75}{\pi(1-r)}\right)^{1/2}
              \left(\frac{1.025 n}{1-r}\right)^{1/4}=:D_r n^{1/4}.
\]
Indeed \(B_i/A_i\le i/(i-1)\) for \(i>1\). With (E6) this proves for invariant probability
\[
          \mathbb P_{\rm inv}(|W|\ge u)
              \le2D_r n^{1/4}\exp(-n u^2/(2V(r))) .                      \tag{E7}
\]
Section 6 removes the power of \(n\) from the leading asymptotic price.

## 4. Period control [proved]

Use the frequency derivative (P3), the matrices \(B,M\), coefficients \(K_e\) and positive inverse argument of PERIOD.md §3, and the equality in (H2) of SHORT.md. All of these formulas use the original unscaled energy coordinates. The period function \(k(p)\) uses the zeros \(\zeta_i\) for the true law. We claim
\[
                         n\zeta_i\le c_i(0).
\]
To see this, consider the equations for roots as single-variable means as in (T4) before differentiation. In scaled variables the true density in each mean has one more factor \(t^{-1/2}\) than the reference one. Removing it increases the mean, since the covariance of \(t\) with an increasing function is nonnegative by averaging over two copies. Each of the other roots enters by the factor \(|t-z_j|\), and increasing that root increases the mean, since the new factor divided by the old is increasing in \(t\). Start the reference iteration at all the true roots and repeatedly replace all coordinates by their reference means. They increase weakly, stay in the closed intervals and hence have limits. By continuity the resulting polynomial satisfies the reference equations, so uniqueness proves the claim.

Thus by (E5)
\[
 k'(\mathrm i y)=\prod_i\frac{y^2+\zeta_i}{\sqrt{(y^2+a_i)(y^2+b_i)}}
             \le H_0(-ny^2)\le1+\frac{.75}{\pi(1-r+ny^2)}.
\]
Insert this in (H2), using \(Z_j=n\zeta_j\). Partial fractions give
\[
  (B{\bf1})_j\le\frac1{\sqrt{\zeta_j}}
       \left(1+\frac{.75}{\pi\sqrt{1-r}(\sqrt{1-r}+\sqrt{Z_j})}\right).    \tag{E8}
\]

For \(n\ge800\) we prove \(B{\bf1}\le b M w\) with \(w_i=1/(i+3)\), \(b=.89\), and with \(b=.68\) when \(r_0=.79\). First \(\zeta_j-a_j\ge .2(b_j-a_j)\). Indeed by (P5)'s proof with spacing \((1-r)/n\) the ratio of maximum to minimum of the mean weight relative to the arcsine law is at most \(1/(1-r)\). In arcsine coordinates on \([-1,1]\), normalize this weight \(f\) to minimum 1. Then
\[
 E[(x-.6)f(x)]\le-.6+(1/.124-1)(.8-.6\arccos(.6))/\pi<0
\]
by integrating the positive part, and use reflection for the lower bound. These inequalities imply in every grid above
\[
 Z_j\ge j-.705,\qquad
 -M_{ji}\le\frac{.876 n}{(d-.71)(d+.09)}\quad (i<j,\ d=j-i).
\]
For the two denominators use \(Z_j\ge j-r_0-\sigma+.2(r_0-2\sigma)\), and subtract the upper bounds for \(B_i,A_i\) respectively.

The complement integral of PERIOD.md §3 gives \((M{\bf1})_j/n>1.23\), improved to 1.60 for \(r_0=.79\). Retain 40 pairs of allowed intervals between successive enclosing gaps on the continued grid about the enclosing center for \(j\). Convexity as in SHORT.md gives the lower bound \(\sum_{k=0}^{39}2(1-r)/((k+r/2)(k+1-r/2))\), evaluated at \(.876,.84\) respectively. Only \(i<j\) can lower \((Mw)_j/(nw_j)\) from that row sum. The loss is at most
\[
 .876\sum_{d=1}^{j-1}\frac{d}{(d-.71)(d+.09)(j-d+3)}
 \le .876\left(\frac{1.68}{j+2}+2.98\frac{1+\log j}{j}\right)
\]
for \(j\ge2\), using \(d^2/((d-.71)(d+.09))\le3.17\) at 1 and \(\le1.49\) thereafter. From (E8), with \(x=\sqrt{j-.705}\),
\[
 \frac{(B{\bf1})_j}{n w_j}
 \le \frac{x+3.705/x+.68(1+3.705/x^2)}{\sqrt n}.
\]
For ease of checking, the following bounds suffice.

| \(j\) | loss at most | last ratio at most |
|---|---:|---:|
| 1 | 0 | .59 |
| 2 to 10 | .72 | .25 |
| 11 to 30 | .921 | .244 |
| 31 to 100 | .42 | .392 |
| 101 to 300 | .16 | .645 |
| 301 to \(n\) | .064 | 1.03 |

For the loss use the finite sum through 10, then the decreasing bound. For the ratio evaluate the two endpoints since the numerator is convex in \(\log x\). Use \(n=800\) in all bounds including the endpoint \(j=n\), where before dropping \(\sqrt n\) the expression is \((1+3/n)(1-.705/n)^{-1/2}(1+.68/\sqrt{n-.705})\), decreasing. Comparing with \(b\) times the corresponding lower bound for \((Mw)_j/(nw_j)\) proves the row estimate.

By (P7) we have \(K_e\ge k_0/i\) on gap \(i\), with \(k_0=.216\) in the wider grids and \(.180\) for \(r_0=.79\), using \((r_0-2\sigma)/(4(1+\sigma))\). Positivity of \(M^{-1}\) and \(M^{-1}B\) now gives in the ODE of PERIOD.md §3 an absolute speed of either endpoint at most \(\pi b/(P k_0)\). This is strictly less than \(\sigma/n\) at each of the stated periods. The ODE stays in the box until time one and yields frequencies in \((2\pi/P)\mathbb Z^n\). Every choice of initial phase therefore gives an exact periodic trajectory.

## 5. The three explicit bounds [proved]

In each row of §1 let \(d_0\) be the upper limit on \(\delta\), \(L_0=\log(2/d_0)\) and \(m_0=A L_0/d_0^2\). Thus \(n\ge m_0>800\). Set
\[
 \Lambda=1-(3r_0-2)/(2n),\qquad
 u_*=\frac{1-.5/m_0}3-\frac{.45\cdot.35^2}{\sqrt{A L_0}} .
\]
Along every exact trajectory \(q(x)=W(\phi(x))\) we have \(|q''|<3.6\) by (T10), since \(|q|\le r\) and \(\sum_i(b_i^2-a_i^2)\le b_n^2\le1.001^2\). Use a grid of \(\lceil P n^{1/4}/.35\rceil\) equally spaced points on the period circle. By invariance and (E7) the probability of a violation of \(|q|<u_*\delta\) on the grid is bounded by
\[
   (2.001 C/.35) D_r n^{3/2}\exp\{-n u_*^2\delta^2/(2V_*)\}<1.
\]
To verify, \(V(r)<V_*\) in each row. In front use \(n\le(A+.2)L e^{2L}/4\), since \(\delta^2/L<.2\), and in the exponential use \(n\delta^2\ge A L\). At \(L=L_0\) the log of the resulting bound is less than \(-.32,-1.21,-.52\) respectively. It is decreasing because \(3+1.5/L_0<A u_*^2/(2V_*)\). The constants in these and (E1)'s elementary function evaluations can be checked with the series in ASYMPTOTIC.md §3. For logs of larger numbers first extract powers of 2. For the arcsine estimate in §4, \(\arccos(.6)>.92\) by the cosine series is sufficient.

Choose a successful phase. Taylor's bound at a maximum and a minimum gives
\[
                 \|q\|_\infty\le u_*\delta+.45\cdot.35^2/\sqrt n
                             \le\delta\Lambda/3 .
\]
Take \(\rho=1-\sum_{j=1}^3q(x_j)/\Lambda\). For the one-dimensional operator at any spectral point below \(b_n\), the energy multiplied by \(n\) lies between \(j-\sigma\) and \(j+1-r_0+\sigma\) for some \(0\le j<n\), and is nonnegative by (4) of NOTES.md. Three such energies with index sum at most \(n-1\) add to at most \((n-1+3(1-r_0)+3\sigma)/n\). All other sums are at least \((n-3\sigma)/n\), including the case that one energy is at least \(b_n\). Thus the distance from the sum spectrum to \(\Lambda\) is at least \((3r_0-2-6\sigma)/(2n)\).

The one-energy tensor and inverse calculation in NOTES.md §6 and the endpoint bounds of TILT.md §3 apply directly, with center \(\Lambda\), giving the claimed cell and relative width at least
\[
          \frac{3r_0-2-6\sigma}{(1+\delta)n\Lambda}
               \ge\frac{3r_0-2-6\sigma}{(1+d_0)(A+.2)}\frac{\delta^2}L .
\]
This proves the table.

## 6. The limiting coefficient [proved]

Use the extra parameter choice in §1. Under the reference law put \(Z=-\tfrac12\sum_i\log x_i\). Then
\[
                      \log\mathbb E Y^p\le300p^2\qquad (p\ge1).            \tag{E9}
\]
Here are details. The conditional influences are the same as in NOTES.md §4 for enclosing gaps of length \(r\), since the factors that differ between the laws are single-site factors. The symmetric bound matrix \(C_{ij}\) there has row and column sums below .97 by SHORT.md §3 at \(r=.876\). Each site changes \(Z\) by at most \(l_i=\tfrac12\log(B_i/A_i)\), and \(\sum l_i^2<2\) using \(B_i/A_i\le i/(i-1)\) after the first site and \(\sum_{j\ge1}j^{-2}\le1+2/3\).

For the conditional mean martingale in that proof the vector of range bounds can be taken to be \((I-C)^{-1}l\). Indeed in the coupling after changing site \(j\), let \(p\) be the vector of disagreement probabilities on the remaining \(k>0\) sites. One random update gives componentwise upper bound
\[
               (1-1/k)p+(C_{\rm rem} p+C_{\rm rem,j})/k.
\]
The matrix on \(p\) has norm below 1 in the maximum norm. Iterating gives componentwise limsup at most \((I-C_{\rm rem})^{-1} C_{\rm rem,j}\). Weight this by the \(l_i\) of the remaining sites and add \(l_j\). Symmetry and the nonnegative geometric series give the asserted range bound at \(j\), also when \(k=0\). As \(\|C\|_{2\to2}\le .97\) by symmetry and the row sum, the sum of squared ranges is at most \(2/.03^2\). The elementary martingale bound of NOTES.md §4 and \(\log\mathbb E e^Z\ge\mathbb E Z\) give (E9).

Consequently Hölder's inequality and (E6) give, for any fixed \(p>1\),
\[
       \mathbb P_{\rm inv}(|W|\ge u)\le e^{300p}
                 \left(2e^{-nu^2/(2V(r))}\right)^{1-1/p}.                 \tag{E10}
\]
Fix \(\sigma>0\) as in §1 and \(A>36V(r)\). Take \(p\) sufficiently large and \(0<b<1/3\) sufficiently close to \(1/3\) so that
\((1-1/p) A b^2/(2V(r))>2\). With \(n=\lceil A L/\delta^2\rceil\), any sampling grid of fixed spacing bound \(1/M\) using \(\lceil MP\rceil\) points, for a fixed integer \(M\), has log cardinality \(2L+O(\log L)\). By (E10) the failure probability at threshold \(b\delta\) tends to zero.

To obtain a curvature bound linear in \(\delta\), use the second grid argument of ASYMPTOTIC.md §3. We give the details here to avoid needing its second-moment calculation. Apply the conditional martingale estimate under the true law to \(W\) and \(T_2=\sum_i(a_i^2+b_i^2-2\mu_i^2)\). Both have single-site oscillations at most \(3.6/n\), hence a tail \(2\exp(-nt^2/7200)\) about their means. The mean of \(W\) is \(O(1/\sqrt n)\) by integrating (E10) at fixed \(p=2\), and that of \(T_2\) is \(\mathbb E_{\rm inv} W^2=O(1/n)\) by (T10) and invariance. In particular both are \(o(\delta)\). At threshold \(80\delta\) around the means, \(\lceil P n^2\rceil\) equally spaced samples have failure probability tending to zero since \(A>23\) and \(80^2 A/7200>6\). On every trajectory the physical derivatives of both functions are bounded by \(32n\) as in ASYMPTOTIC.md §3, by the enclosing interval bound on (3). Thus with probability tending to one both are bounded by \(81\delta\) everywhere. By (T10) we get \(|q''|\le164\delta\) for sufficiently small \(\delta\).

Choose \(M\) above so that \(b+164/(8M^2)<1/3\). There is then a phase passing both tests, with \(\|q\|_\infty\le\delta\Lambda/3\) by Taylor's bound for all sufficiently small \(\delta\). Section 5 gives the limiting lower bound \((3r_0-2-6\sigma)/A\) on \(L W_3/\delta^2\). First let \(A\downarrow36 V(r)\), then \(\sigma\downarrow0\), giving (E1).

## 7. Checks and dependencies

**Numerical.** scripts/energy_tilt.py tests the reference tilted equations and log moment generating function for widths from .79 to .91 and sizes up to 90. It also computes the Cauchy boundary values by principal-value integration with arcsine subtraction for up to six gaps. The energy and skew identities in those tests have errors below \(10^{-10}\). Additional checks with a full inverse power of the product in the density are exploratory. scripts/energy_grid.py tests the change of law directly for up to four gaps, the row estimates and inverse velocities up to 800 gaps, the telescope at the first gap, the three scalar parameter choices, the sum endpoints and the limiting constant. Matching outputs are in the .out files. Compare also torus_checks.py and elementary_checks.py for the conditional coupling and exponential bounds.

**Dependencies [proved as used].** The ingredients used from the other proofs are specified above. In particular (E4) is derived from Cauchy's integral formula and integration by parts. No singular integral estimate or external theorem on polynomial ensembles is needed.

**Limit [heuristic].** The reference energy problem controls the marginal distribution and its exponential moments. The maximum over times still uses a union bound. The resulting coefficient in (E1) does not bound what is possible with deliberate phase choices.
