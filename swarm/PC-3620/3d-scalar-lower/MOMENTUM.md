# A short period and an exponential bound in momentum

**Summary [proved].** A smooth medium gives \(W_3\ge .0064\delta^2/\log(2/\delta)\) up to contrast .133, with \(P=300\lceil81\log(2/\delta)/\delta^2\rceil\). On the full range \(0<\delta\le1/2\), I get .0027 in place of .0064 using 145 in place of 81. Shorter periods are available, down to \(40\lceil107\log(2/\delta)/\delta^2\rceil\) at coefficient .0015 on the full range. I use the exact period adjustment of ACTION.md. A moment estimate directly in the momentum variable controls exponential tilts under the invariant distribution. Keeping the momentum areas fixed controls the cost of the adjusted gaps, even when they have moved considerably. A bound on variation of an exponential along an orbit then replaces the earlier sampling estimates.

## 1. Explicit conclusions [proved]

Take \(0<\delta\le d_0,\ L=\log(2/\delta)\). For **each** row of the following table one can take
\[
 n=\lceil A L/\delta^2\rceil,\quad P=Cn,\quad
 W_3(\delta)\ge b\,\delta^2/L .
\]
The medium is smooth, additive, and periodic on a cubic cell with side between \(P/8\) and \(P/4\) in actual midpoint wavelengths.

| \(d_0\) | \(r\) | \(C\) | \(A\) | \(b\) |
|---:|---:|---:|---:|---:|
| .133 | .875 | 300 | 81 | .0064 |
| .5 | .875 | 300 | 145 | .0027 |
| .5 | .84 | 40 | 107 | .0015 |
| .133 | .84 | 40 | 61 | .0035 |
| .5 | .875 | 60 | 128 | .0023 |
| .05 | .875 | 300 | 66 | .00845 |
| .01 | .875 | 300 | 54 | .0107 |
| \(2e^{-8}\) | .875 | 300 | 44 | .0133 |
| \(2e^{-32}\) | .875 | 1000 | 30 | .02 |

Use the exact orbits of NOTES.md §§2–3 with edges initially \(a_i=(i-r)/n, b_i=i/n\), adjusted as in ACTION.md §3 at period \(P\). We will work with arbitrary positive disjoint gaps first. Only §5 uses the parameters in this table.

## 2. The moment inequality [proved]

Use the unscaled energy variable of NOTES.md. Put
\[
  W=\sum_i(a_i+b_i-2\mu_i),\qquad m=\mathbb E W ,
\]
where probability is uniform in linear phase. As in (T2) in TILT.md the density in the roots \(x_i=\mu_i\), each in its own gap, is proportional to
\[
 \prod_{i<j}(x_j-x_i)\prod_i\frac1{\sqrt{-x_i R_*(x_i)}} ,
 \qquad R_*(z)=\prod_i(z-a_i)(z-b_i).
\]
Write \(\mathbb E_t\) for this law tilted by \(e^{tW}\), with real \(t\). The reference law omits the factor \(\prod x_i^{-1/2}\) and renormalizes. Use \(u\) for its untilted function \(v_0\) in ENERGY.md §2, now on the **unscaled** union of energy gaps \(D_E\). Write
\[
                  I=\tfrac12\int u,\qquad V=8I/\pi.
\]
The letter \(V\) within this calculation denotes a variance bound. I claim for \(t\ge0\)
\[
 \begin{split}
     0\le m,\qquad &\mathbb E_t W\le m+Vt,\qquad \mathbb E_{-t} W\ge -Vt,\\
     &\mathbb E e^{tW}\le e^{mt+Vt^2/2},\qquad
                            \mathbb E e^{-tW}\le e^{Vt^2/2}.              \tag{M1}
 \end{split}
\]
The exponential estimates follow by integrating the tilted means.

### 2.1 Energy form in momentum

Use \(D,v,k\) of ACTION.md and \({\cal E},K_y\) of ENERGY.md (E4), acting in the momentum coordinate on functions supported on \(\overline D\). Namely
\[
 {\cal E}(w,f)=\frac1{2\pi}\iint_{\mathbb R^2}
   \frac{(w(p)-w(q))(f(p)-f(q))}{(p-q)^2}\,dp\,dq,\qquad
 K_y F(p)=\frac1\pi\int\frac{(p-q)F(q)}{(p-q)^2+y^2}\,dq.
\]
All tests below are smooth in the open gaps, with a square root of the interior distance times a smooth function at each endpoint, extended by zero. They have finite energy, and
\(\lim_{y\downarrow0}\int w K_y f'={\cal E}(w,f)\) by (E4). Put
\[
                 f(p)=\tfrac12\operatorname{sgn}(p) u(p^2).
\]
For any such test \(w\),
\[
        {\cal E}(w,v)=\int w,\qquad {\cal E}(w,f)=\int p w(p)\,dp ,
        \qquad {\cal E}(f,f)= I.                                      \tag{M2}
\]
Indeed the first identity follows from the inward derivative in ACTION.md, using \(K_y v'=-\partial_y {\cal P}_y v\) and the integrable inverse-square-root majorant at the endpoints from \(k'\). For the second, for \(z=p+\mathrm i y\) we have
\[
 \frac1\pi\int_D\frac{f'(q)}{z-q}dq
   =\frac z\pi\int_{D_E}\frac{u'(x)}{z^2-x}dx
   = z(1-H_0(z^2))
\]
where \(H_0\) is the unscaled reference function of (E3). The first equality pairs reflected gaps and substitutes \(x=q^2\), and the second uses the Cauchy representation in ENERGY.md. On \(D\) the real part of the right side tends to \(p\), with the same type of integrable bound. Take real parts and pass to the limit. Substituting \(w=f\) and changing variables gives the last identity.

Write
\[
                      M=\int v,\qquad J=\int p^2v(p)\,dp.
\]
The first comparison needed is
\[
                I\le J\le I+M^2/(2\pi).                               \tag{M3}
\]
For the lower bound, \(f^2/v\) extended by zero is an admissible test by (J4) and the endpoint behavior of \(u\). The square inequality
\[
  (a-b)^2\ge (c-d)(a^2/c-b^2/d)\qquad(c,d>0)
\]
follows by completing a square and extends to a zero denominator when its matching numerator vanishes, using quotient zero there. Apply it to differences of \(f,v\). It yields
\(\int f^2/v={\cal E}(f^2/v,v)\le{\cal E}(f,f)=I\).
By Cauchy, \(I^2=(\int p f)^2\le J I\). For the other direction use
\[
    {\cal E}(p w,p w)={\cal E}(p^2 w,w)+\frac1{2\pi}\Big(\int w\Big)^2   \tag{M4}
\]
by expanding the differences. With \(w=v\) this gives
\(J^2={\cal E}(p v,f)^2\le I(J+M^2/(2\pi))\), proving (M3).

### 2.2 Tilting in momentum

For \(t\ge0\), put
\[
 G_t(z)=\frac{\mathbb E_t\prod_i(z^2-x_i)}{\sqrt{R_*(z^2)}},\qquad
 g_t(p)=\operatorname{Im}G_t(p+\mathrm i0).
\]
By (T2)–(T3), the monic numerator as a polynomial of \(z^2\) has zero integral on each energy gap against \(e^{-2t x}/\sqrt{-xR_*(x)}\). This follows by swapping the integration variable with the root in that gap in the Vandermonde product. The polynomial therefore has a simple zero inside each gap, and the sum of its zeros is \(\mathbb E_t\sum_i x_i\) by coefficients. Thus on each component \((a,b)\) of \(D\), \(g_t\) changes sign once from positive to negative, with
\(\int_a^b e^{-2t q^2}g_t(q)\,dq=0\) by the substitution \(x=q^2\). For negative gaps also use the oddness of \(g_t\).

Define the even nonnegative function
\[
        w_t(p)=e^{2t p^2}\int_a^p e^{-2t q^2}g_t(q)\,dq
                     \quad(a<p<b)
\]
on each component, zero outside. This is in the test class of §2.1. It satisfies
\[
 g_t=w_t'-4t p w_t,\qquad
 G_t(z)=1+\frac1\pi\int_D\frac{g_t(q)}{q-z}\,dq ,
\]
the latter by the same Cauchy contour as in (E3). At \(t=0\) one has \(G_0=k'\) and \(w_0=v\). Write \(M_t=\int w_t,\ J_t=\int p^2 w_t(p)\,dp\). Comparing the coefficient of \(1/z^2\) in \(G_t\) gives
\[
               \mathbb E_t W=\frac2\pi (M_t+4t J_t),\qquad m=2M/\pi.     \tag{M5}
\]
Indeed this coefficient is \(-\pi^{-1}\int q g_t(q)dq\), and the expansion of the quotient gives \(\mathbb E_t W/2\).

On \(D\), \(K_y g_t\to 1\) as \(y\downarrow0\) by the Cauchy formula and the vanishing real part, again with an integrable inverse-square-root majorant. Test against \(w_t\), then \(p^2 w_t\). For the extra terms the following symmetrizations hold, writing \(w=w_t\):
\[
 \begin{split}
   \lim_{y\downarrow0}\int w K_y(p w)&=-M_t^2/(2\pi),\\
   \lim_{y\downarrow0}\int p^2w K_y(p w)&=(\int p w)^2/(2\pi)=0 .
 \end{split}
\]
In the first integral the numerator after swapping and averaging gives
\(-(p-q)^2w(p)w(q)/2\), in the second it gives
\(pq(p-q)^2 w(p)w(q)/2\). Both limits follow by dominated convergence. Using (M4),
\[
    {\cal E}(w_t,w_t)=M_t-2tM_t^2/\pi,\qquad
    {\cal E}(p w_t,p w_t)=J_t+M_t^2/(2\pi).                            \tag{M6}
\]
Cauchy with \(v\) in the first identity and \(f\) in the second, by (M2), gives
\[
  M_t\le M/(1+2tM/\pi),\qquad J_t\le I+M_t^2/(2\pi).
\]
In the latter use \(J_t^2\le I(J_t+M_t^2/(2\pi))\) and distinguish \(J_t\le I\) from \(J_t>I\). Since \(M_t+2tM_t^2/\pi\le M\), (M5) proves the positive-tilt bound of (M1).

For \(\mathbb E_{-t}\), the reference law with the same tilt has mean of \(W\) at least \(-Vt\) by (E3)–(E4) with parameter \(2t\). Restoring the factors \(x_i^{-1/2}\) can only increase that mean. For example, use the order argument in ENERGY.md §4 with the same exponential tilt in both single-variable means. Equivalently use §4 below. This proves (M1).

## 3. Bounds after closing the orbit [proved]

Use the nominal grid of §1 with \(0<r<1\) and \(P=Cn\) satisfying \(2\pi/C<\min(r,1-r)\). Put
\[
 \kappa=\frac{2}{\pi^2}\operatorname{arcosh}\frac1{\cos(\pi r/2)},\qquad
 U=-\frac4{\pi^2}\log\cos(\pi r/2),\qquad h=\frac\pi{2Cn}.
\]
After closing by (J5), the following estimates hold:
\[
 m\le\frac{\kappa}n\log\frac{n}{1-r},\qquad
             V\le U/n+m^2+4(2h+h^2)m.                                 \tag{M7}
\]
On the nominal grid \(V\le U/n\) by (E5), since \(u\) is \(1/n\) times the corresponding function in the scaled energy coordinate, and \(V=4\int u/\pi\).

For the mean on the nominal grid, compare the invariant law with the reference law weighted by \(\prod x_i^{-1}\). The latter favors smaller roots and has a larger or equal mean of \(W\), by the ordering argument used at the end of §2.2. Use \(H_0^*, h_0, v_0^*\) of RAMP.md §3 in the present unscaled energy variable. By (D6) with parameter zero, \(h_0=1\). The coefficient of \(z^{-2}\) in \(H_0^*(z)\) is half this new mean, and by (D6) it equals \(\pi^{-1}\int v_0^*\) by integration by parts. Since the functions \(u\) and \(v_0^*\) on \(D_E\) have right sides 1 and \(1/x\) respectively for the energy form, symmetry gives
\(\int v_0^*=\int u(x)/x\,dx\), also (P10) of POLE.md at zero tilt. By comparison with the periodic solution in (E5),
\[0\le u(x)\le\frac{1}{\pi n}\operatorname{arcosh}(1/\cos(\pi r/2)).\]
Integration between \((1-r)/n\) and 1 proves the mean bound. The mean is unchanged by (J5), by (M5) and the fixed integrals \(I_i\).

Finally along the ODE of ACTION.md, (J5)'s primitive satisfies \(|w|\le h v\). With time denoted by \(s\) this yields
\[
       |dJ/ds|=\left|\int p^2\dot v(p)\,dp\right|
          =\left|-2\int p w(p)\,dp\right|\le 2h(1+sh)M .
\]
The endpoint terms vanish, and the last bound uses the momentum motion from initial magnitudes at most 1. Thus the final \(J\) is at most the initial \(J\) plus \((2h+h^2)M\). Apply (M3) initially and finally, multiply by \(8/\pi\) and recall (M5) to obtain (M7).

## 4. Variation of an exponential [proved]

Suppose \(b_n+\sum_i(b_i-a_i)\le2\). For either sign and \(t>0\),
\[
         \mathbb E_{\pm t}(q')^2\le 8(V+m/t).                           \tag{M8}
\]
Here \(q=W\) evaluated along the exact orbit, and the derivative is spatial. I include the elementary correlation fact needed for the proof. Any measure with density proportional to
\(\prod_{i<j}(x_j-x_i)\prod_i w_i(x_i)\) on the ordered product of disjoint intervals, with positive integrable individual weights, has nonnegative covariance for any two bounded coordinatewise increasing functions. In one dimension compare two independent copies. In higher dimension condition on the last coordinate. By induction the conditional covariance is nonnegative. Conditional expectations of increasing functions also increase in that last coordinate. In fact changing its value from \(a\) to \(b>a\) multiplies the conditional density, up to a constant, by \(\prod_{i<n}(b-x_i)/(a-x_i)\), which increases in each of the other coordinates. Apply the conditional covariance property first for that ratio, then the pointwise order for the function being averaged. The total covariance now has the asserted sign by conditioning and the one-dimensional case. Negating both functions gives the same assertion for decreasing functions. The applications here have separated closed intervals, so the ratios are bounded.

By (T10) in TILT.md,
\[
  q''=-2F,\qquad F=\sum_i(a_i^2+b_i^2-2x_i^2)-W^2 .
\]
Both \(4W+F\) and \(4W-F\) decrease in each \(x_i\), since \(\partial_i F=4(W-x_i)\), \(\partial_i W=-2\) and \(|W-x_i|\le 2\). Invariance gives \(\mathbb E F=0\). For real \(s\), comparing the invariant and tilted laws by the covariance property with \(e^{sW}\) shows
\[
                 |\mathbb E_s F|\le4|\mathbb E_s W-m|.
\]
For negative \(s\) the direction reverses in both order comparisons. On every orbit the derivative of \(q'e^{sq}\) has mean zero under invariant initial phase, by translation. Thus \(s\mathbb E_s(q')^2=2\mathbb E_s F\). Now (M1) and the ordering of the means under tilting give (M8).

For a continuously differentiable real function on a period circle of length \(P\), its maximum is at most its average plus half its total variation, since following the circle from a minimum to a maximum and back costs at least twice their difference. Apply this to \(e^{\pm t(q-m/2)}\). By invariance, Cauchy-Schwarz under the tilted law, (M1) and (M8), for every \(u>0\)
\[
 \mathbb P\{\|q-m/2\|_\infty\ge u+m/2\}\le
       2\left(1+P\sqrt{2t(Vt+m)}\right)
                           \exp(-tu+Vt^2/2).                           \tag{M9}
\]
Indeed multiply the mean by the indicated factor from the total variation and use the two exponential moment bounds after the shift by \(m/2\). This proof uses a single initial phase over the entire period.

## 5. Calculation for the table [proved]

Use the parameters in §1. Define
\[
 \begin{split}
 L_0&=\log(2/d_0),\quad N=A L_0/d_0^2,\quad B=A+d_0^2/L_0,\quad
 \bar m=\kappa\log(N/(1-r))/N,\quad R=\bar m/d_0,\\
 v_*&=U+N\bar m^2+4\left(\pi/C+\pi^2/(4 C^2 N)\right)\bar m,\\
 y&=(1-(3r-2)/(2N))/3- (1+d_0)R/2,\\
 \gamma&=3r-2-2\sqrt3\pi/C-3\pi^2/(2 C^2 N).
 \end{split}
\]
Here \(A L/\delta^2\le n\le B L/\delta^2\) and \(N>500\). The period condition follows from \(2\pi/C<1-r\). By (J7),
\[
 b_n+\sum_i(b_i-a_i)\le (1+\pi/(2CN))^2+r+2\pi/C+\pi^2/(2C^2N)<2 .
\]
Equation (M7) gives \(m/\delta\le R,\ n V\le v_*\). For the first estimate use decrease of \(\log(x/(1-r))/x\) at \(x\ge N\) and then of
\[
      \frac{2e^{-L}}{A}\left(2+\frac{\log(A L/(4(1-r)))}{L}\right).
\]
For the second use decrease also of \(\log^2(x/(1-r))/x\).

Choose \(u=y\delta, t=nu/v_*\) in (M9). Its right side is at most
\[
  2.002\,\frac{C B L}{4}
        \sqrt{2 B L y(y+R)/v_*}\,
           \exp((2-Ay^2/(2v_*))L)<1 .                                  \tag{M10}
\]
To replace the additive 1, first use \(n\le B L/\delta^2\) and \(m\le R\delta\) in the prefactor. The upper bound on the term after the 1 is at least 1000, since \(C\ge40,N>500, y>.32,v_*<.69\). The log of (M10)'s expression has derivative \(2+1.5/L-Ay^2/(2v_*)\), negative in the stated ranges. The following are outward bounds at \(L=L_0\) in row order. For convenience the last column bounds the ratio used below from **below**.
 
| row | log upper | derivative upper | \(\gamma/((1+d_0)B)\) lower |
|---:|---:|---:|---:|
|1| −.17 | −4.14 | .006414 |
|2| −.40 | −8.15 | .002703 |
|3| −.55 | −6.53 | .001542 |
|4| −.40 | −3.35 | .003586 |
|5| −.24 | −6.73 | .002307 |
|6| −.23 | −3.10 | .00849 |
|7| −.42 | −2.24 | .01079 |
|8| −.26 | −1.50 | .01337 |
|9| −.55 | −.46 | .02047 |

The same substitutions give \(.32<y<1/3,\ R<.02,\ .56<v_*<.69\). These elementary bounds may be checked using the series of ASYMPTOTIC.md §3, extracting powers of two for logarithms. For example, use the cosine through indices 10 and 11 and \(\operatorname{arcosh} x=\log(x+\sqrt{x^2-1})\), with bounds on square roots by squaring. For the two exponential endpoints one can take the alternating series for \(e^{-1}\) through indices 18 and 19 and raise to the indicated power. Alternatively the looser log upper \(-.1\) and derivative upper \(-.4\) in every row suffice.

Since (M10) is less than 1, a phase exists with
\[
 \|q-m/2\|_\infty \le y\delta+m/2\le
                  \delta(\Lambda-3m/2)/3,\quad
                  \Lambda=1-(3r-2)/(2n).
\]
Indeed \(m\le R\delta\). Use
\[
 \lambda_*=\Lambda-3m/2,\qquad
          \rho=1-\frac{\sum_{i=1}^3(q(x_i)-m/2)}{\lambda_*}.
\]
Then \(.98<\lambda_*\le1\), \(\|\rho-1\|_\infty\le\delta\), and
\(-\Delta-\lambda_*\rho=-\Delta+\sum q(x_i)-\Lambda\).
By (J8), NOTES.md §6 and the endpoint test of TILT.md §3, we have a gap with cubic side in \([P/8,P/4]\) midpoint wavelengths and relative width at least
\[
          \gamma/(n\lambda_*(1+\delta))\ge
             \frac{\gamma}{(1+d_0)B}\frac{\delta^2}{L}.
\]
For the side bound one can also use \(\lambda_*/(1+\delta)\le\lambda_{\rm mid}\le\lambda_*/(1-\delta)\) from example/CERTIFICATE.md §4. This completes the proof of the table.

## 6. Checks and dependencies

**Numerical.** scripts/tilt_momentum.py tests both moment expansions, the Hilbert transforms and symmetrizations, (M2)–(M7), the tilted derivative and covariance bounds, and the threefold exclusion. Sampled momentum identity errors were below \(5\cdot10^{-12}\) for up to 16 gaps. scripts/area_bounds.py tests variation on numerical orbits, the prefactors and all parameter inequalities. The exploratory constant search is in scripts/exploration/area_opt.py. The corresponding outputs are included. The calculations use smaller examples than the final analytic bounds.

**Dependencies [proved as used].** Use NOTES.md §§2–3 and §6, ACTION.md, TILT.md (T2), (T3), (T10), ENERGY.md §2 in unscaled variables, and RAMP.md (D6) with parameter zero. The order and covariance property, the momentum estimates and the control under motion are derived here. No external concentration or correlation result is required.

**Limitations [heuristic].** The small-(n) tests of fixed **heights** in the slit plane would not justify (J5). The area constraint is essential in the primitive argument. In (M3) the square of the mean contributes an error when comparing the two energy forms. Ignoring that contribution can reverse the required inequality. Variation of an exponential still costs a factor proportional to the period, so this route alone retains a logarithm.
