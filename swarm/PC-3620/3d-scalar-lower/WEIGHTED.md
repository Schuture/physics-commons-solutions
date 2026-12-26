# A common spacing inequality for additive spectra

**Summary [proved].** For \(V=v_1(x_1)+v_2(x_2)+v_3(x_3)\) as in SEPARABLE.md I obtain
\[
              b\le .102\,\delta^2,\qquad 0<\delta\le 2^{-10^{17}} .         \tag{W1}
\]
The earlier constants in SEPARABLE.md, CAPACITY.md and TRIPLE.md apply on larger ranges. By distributing the enlargement of the three spectral sets in different proportions, at each triple of positive energies one obtains the same cost inequality as if all three spectra locally used a common grid spacing. The proof makes no regularity assumption on that spacing. A weighted integral over 19 line segments in the energy triangle gives the bound above. The explicit range comes from choosing a scale on which many moving averages change very little.

## 1. Local budgets with variable enlargements [proved]

Use \(H=(1-\delta)b,\ S_i, E,w_i,I, J_x, X_i(x),\tau\) of TRIPLE.md §1 and \(A\) of CAPACITY.md. Thus \(\sum_i w_i\le 2\delta\), \(|E-1|\le\delta\), \(I=[3\tau,1-3\tau]\), \(\tau=10^{-6}\). Each \(S_i\) is \(2\delta\)-dense on the nonnegative axis and the distance from \(E\) to \(S_1+S_2+S_3\) is at least \(H/2\). Assume the conclusion in (W1) fails, so that \(.1\delta^2<H\le4\delta\). At any scale \(\delta^{1/3}\le T\le10^{-12}\),
\[
 J_x=[x-T/2,x+T/2],\quad X_i(x)^2=\mu_i[J_x]/T,\qquad
       \int_I A(x)X_i(x)^2\,dx\le .25002w_i^2                              \tag{W2}
\]
by (G2). Put
\[
 e=10^{-6},\quad c= .9999\cdot4/\pi^2,\qquad
 Y_i(x)=X_i(x)/\sqrt H+e,\quad D(\lambda)=-\log\sin(\pi\lambda/2)
\]
on \(0<\lambda\le1\). For \(r\in[0,1]\) set
\[
 R(r)=(1-8e)e\lceil r/e\rceil+e,
 \quad F_i(r)= S_i+[-R(r)H/2,R(r)H/2],\qquad
 d_i(x,r)=|F_i(r)\cap J_x|/T .
\]
If \(r_i\ge0\) sum to 1, the \(R(r_i)\) sum to less than 1. Thus \(E\notin F_1(r_1)+F_2(r_2)+F_3(r_3)\).

For every \(x\in I\),
\[
 d_i(x,r)\ge \inf_{0<\lambda\le1}
       \left(\lambda+\frac{crD(\lambda)}{Y_i(x)^2}\right)-2e .             \tag{W3}
\]
Indeed append padding \(H\) to \(J_x\) as in TRIPLE.md §1.1. Thicken \(S_i\cap J_x\) by \(R(r)H/2\) on this circle. The result omits part of the padding and has \(N\ge1\) components. Shorten each component by \((R(r)-e)H/2\) at either end to obtain allowed arcs still covering \(S_i\cap J_x\), each of length at least \(eH\). Write \(B=T+H, a=B/N\), and let \(\lambda\) be the allowed fraction of the circle. Counting length before shortening gives
\[
      d_i(x,r)\ge\lambda+(R(r)-e)H/a-H/T .
\]
If \(\lambda\ge1-e\), use the trial value 1 in (W3). Otherwise, by the density argument of (C11), \((1-\lambda)B\le8\delta N+H\), so
\[
       a\le 12\cdot10^6\delta,\qquad \lambda\ge eH/a\ge10^{-15}\delta .
\]
We can use (C10) with .99992 in place of .999 for these parameters. Here are the localization details for the enlarged range. In (C9) one has \(10^{-13}<G=D(\lambda)/\pi\le 20+\log(1/\delta)\), by \(D(\lambda)\ge \pi^2(1-\lambda)^2/8\) and \(\sin(\pi\lambda/2)\ge\lambda\). Hence \(\max H_0\le 10^{13} aG\). Use the same cutoff with \(\eta=10^{-20}\) and the square inequality with parameter \(10^{-5}\). Its trace integral is at least
\[
 [1-10^{13}(2\eta+4\delta/T)] BaG\ge(1-10^{-5})BaG.
\]
The extra energy term divided by \(BaG\) is at most
\(2(1+10^5)10^{26} aG/(\eta^2 T)<10^{-5}\).
Indeed \(aG/T\le12\cdot10^6(20+\log(1/\delta))\delta^{2/3}<10^{-100}\)
by (W1)'s range. Also \((x_0/x_1)^{3/2}\ge .99999\) for the ends of \(J_x\). Thus (C8) gives the asserted .99992 factor. It follows that
\(H/a\ge .99992(4/\pi^2)D(\lambda)/Y_i(x)^2\).
Use \(R(r)-e\ge (1-8e)r\) to conclude (W3).

## 2. The moving-average errors [proved]

Write \(N_0=10^{16}\), and consider \(T=2^{-40-j},\ 0\le j<N_0\). These are in the range of (W2). There is a common \(T\) for which, whenever \(x_i\in I\), \(\sum_i x_i=E\) and \(r_i\ge0\), \(\sum_i r_i=1\), one has
\[
       \sum_i d_i(x_i,r_i)\le1+3e+R_*(x_3),\qquad
                            \|R_*\|_{L^2(\mathbb R)}\le10^{-5}.           \tag{W4}
\]
For each \(T\), apply TRIPLE.md §2 to the three sets with these enlargements and with \(u=eT\). The proof works verbatim with the minimum thickness \(eH\) for the interval used in the geometric decrease. Indeed \(u>2\delta+H\), and the density near every point used there holds as before. In (G5), take \(R_*\) to be the maximum of the indicated moving-average oscillations over all third sets \(F_3(r_3)\cap[0,2]\).

To check the norm, denote those oscillations of a function \(f\) by \(R_T(f)\). The proof of TRIPLE.md §3 gives
\[
      \left(\sum_T\|R_T(f)\|_2^2\right)^{1/2}
                       \le (28/\sqrt2)\|f\|_2 .
\]
The indicator functions of the third sets are nested and take at most \(10^6+1\) different forms. Write them as prefix sums of disjoint indicators, padding the list of increments with zero to length \(2^{20}\). Each prefix is the sum of at most one aligned dyadic block of each length \(2^j,0\le j\le20\). At each level take the maximum of the oscillations of all the blocks at that level. Its squared joint norm over \(x,T\) is at most the sum of the squared norms for these blocks, at most \(28^2\) by disjointness on \([0,2]\). By subadditivity of oscillation and the triangle inequality, the joint norm of the maximum over prefixes is at most \(21\cdot28\). Some scale therefore gives (W4). No smoothness assumption in \(r\) is used.

## 3. A common parameter at each triple [proved]

Fix a triple \(x_i\) as in (W4), suppress it in \(Y_i\), and put \(a_i=Y_i^2/c>0\). By (W3) and (W4), for **every** probability vector \(r\),
\[
 \sum_i\inf_{0<\lambda\le1}\left(\lambda+r_i D(\lambda)/a_i\right)
       \le 1+10e+R_*(x_3).
\]
Define
\[
        \lambda_i(s)=\frac2\pi\arcsin(\exp(-a_i s)),\qquad s\ge0 .
\]
These decreasing functions are convex, with derivative \(-(2a_i/\pi)/\sqrt{\exp(2a_i s)-1}\) on \(s>0\). Choose \(s>0\) so that \(-\sum_i\lambda_i'(s)=1\), possible by continuity and the two limiting values. Take \(r_i=-\lambda_i'(s)\). After the substitution \(\lambda=\lambda_i(v)\), the corresponding infimum is attained at \(v=s\), by convexity. Consequently, with \(\lambda_i=\lambda_i(s)\),
\[
         s+\sum_i\lambda_i\le1+10e+R_*(x_3),\qquad
               Y_i=\sqrt{c D(\lambda_i)/s}.                             \tag{W5}
\]
This is the promised inequality with a single local parameter. For a grid one would interpret \(s\) as \(H\) divided by the grid spacing.

Put, for \(t\in[0,1]\),
\[
 y(t)=.0355+.312t,\quad v(t)=\pi y(t)/2,\quad
 g(t)=\tfrac2\pi D(y(t))\tan v(t),\quad
 f(t)=\tfrac4\pi\sqrt{D(y(t))}\tan v(t),\qquad z=1-3\cdot.0355-.312 .
\]
For \(t_i=x_i/E\), define
\[
 B(t_1,t_2,t_3)=2\sqrt{c(2\sum_i g(t_i)-z)} .
\]
The function \(g\) is concave. The sign of its second derivative is the sign of \(2D(y)\tan^2 v-1\le0\), by \(\log u\le u-1\) with \(u=1/\sin^2 v\). Thus the inner factor \(2\sum_i g(t_i)-z\) on the triangle \(\sum t_i=1\) is minimized at a vertex and exceeds .33, by the arithmetic below. Also \(0<f<1\) by the same log bound, and \(B<2\) since \(g\le (2/\pi)\sqrt{D/2}<.79\) alone can be sharpened using concavity at the mean. Explicitly \(\sum_i g(t_i)\le 3g(1/3)<1\), using \(v(1/3)<.22, D(y(1/3))<1.6,\tan v(1/3)<.23\).

As in (C12), \(\sqrt D\) is convex. The tangent at \(y(t_i)\) gives
\[
     f(t_i)\sqrt{D(\lambda_i)}\ge2g(t_i)+y(t_i)-\lambda_i .
\]
Multiply by \(\sqrt{c/s}\), sum and use (W5). The result is at least
\[
  2\sqrt{c\,(2\sum_i g(t_i)-z-10e-R_*(x_3))_+},
\]
by the arithmetic-geometric mean inequality when the expression in the positive part is positive, and by nonnegativity otherwise. Since
\(\sqrt u-\sqrt{(u-v)_+}\le v/\sqrt u\) for \(u>0,v\ge0\), we obtain
\[
      \sum_i f(t_i)Y_i\ge B(t_1,t_2,t_3)-2.5(10e+R_*(x_3)).              \tag{W6}
\]

## 4. Integrating with a nonuniform marginal [proved]

Choose one of the following triples \((i,j,w)\) with probability proportional to its third entry.
```
(0, 0,115301)  (0, 9, 60061)  (0,10, 46365)  (0,11, 68081)
(0,12, 27668)  (0,18,  4023)  (1, 1,132012)  (1,14, 27815)
(1,16,  4680)  (2, 2,106955)  (2,15, 22285)  (3, 3, 92236)
(3,12, 20244)  (4, 4, 66735)  (4,13, 41233)  (5, 5, 11813)
(5, 7, 51894)  (5, 8, 66857)  (6, 6, 33741)
```
With \(u\) uniform on \([0,1]\), take \((t_1,t_2,t_3)\) a uniform permutation of
\[
               (i+u,j+u,20-i-j-2u)/20 .
\]
Then \(\sum_i t_i=1\). The common marginal density \(p(t)\) is constant on each of the 20 equal bins, indexed from 0. Each row contributes \(20w/(6\cdot999999)\) in each bin of the list \(i,i,j,j,18-i-j,19-i-j\), counting multiplicity. We use
\[
       p<3,\qquad \mathbb E B>.9692,\qquad
                     \int_0^1\frac{p(t)^2 f(t)^2}{A(t)}dt<.09566.         \tag{W7}
\]
These are finite arithmetic bounds detailed in §5. The choice of segments was based on numerical optimization. Optimality is not claimed.

Apply (W6) with \(x_i=Et_i\) whenever all three are in \(I\). The probability of omitting a triple is at most \(9(6\tau+\delta)/E<55e\). Also \(\mathbb E R_*(Et_3)\le \sqrt{3/E}\|R_*\|_2\le 2\cdot10^{-5}\), by \(p^2\le3p\) and Cauchy. Subtract the contribution of the \(e\) terms in \(Y_i\) using \(f<1\), and then enlarge the domains of the nonnegative integrals on the left. The conclusion is
\[
 \sum_i\int_{Et\in I,\ 0\le t\le1} p(t) f(t) X_i(Et)\,dt
   \ge \sqrt H\big(.9692-2\cdot55e-2.5\cdot30e-3e\big)
   \ge .9689\sqrt H .
\]
For each integral apply Cauchy with weight \(A(Et)\), using
\(A(Et)\ge(1-5\delta)A(t)\) from (C13) and \(|A'|\le4\). By (W2) and (W7),
\[
      .9689\sqrt H \le
       \sqrt{\frac{.09566\cdot.25002}{E(1-5\delta)}}\sum_i w_i .
\]
Hence \(b/\delta^2\le .09566\cdot1.000081/.9689^2<.102\), a contradiction proving (W1).

## 5. Arithmetic and audit

**Rational checks [proved].** Here are details to verify (W7), with executable integer and rational arithmetic in `trig` and `exact` in scripts/weighted_triple.py. All computations in these two functions up to the stated rational bounds are independent of numerical special functions. Floats are used for displaying results.

Use \(p_-=314159265/10^8,\ p_+=p_-+10^{-8}\) to bracket \(\pi\), as in CAPACITY.md §4. At any required rational \(t\), bound \(\sin v,\cos v\) by alternating series through indices 5 and 6, starting at index 0. Evaluate these at the appropriate ends of \([p_- y(t)/2,p_+ y(t)/2]\) by monotonicity of sine and cosine. Write \(r=(1-\sin v)/(1+\sin v)\), in \((0,.9)\). Use
\[
 2\sum_{i=0}^{120}\frac{r^{2i+1}}{2i+1}\le D(y(t))\le
 2\sum_{i=0}^{120}\frac{r^{2i+1}}{2i+1}+\frac{2r^{243}}{243(1-r^2)} .
\]
The function `trig` rounds outward to multiples of \(10^{-15}\) at \(r\), its square, each successive odd power by multiplication by the square, each series summand and the final bounds for \(g\) and \(f^2\).

First check \(2(2g(0)+g(1))-z>.33\). To bound \(\mathbb E B\), use the lower bounds for \(g\) at \(t=k/160,\ 0\le k\le160\), and \(.9999\cdot 4/p_+^2\) for \(c\) from below. On each segment use the mean of the eight chords of \(B\) in variable \(u\), on the equal subdivisions. This bounds the integral from below since the nonnegative square root is concave increasing and its argument is concave. Round each endpoint value of \(B\) down to units \(10^{-15}\) by integer square root. Multiplying by \(w\) and dividing the sum by \(999999\) gives a number greater than .96924.

For the last integral in (W7) use \(N=4000\) midpoint rectangles with endpoints aligned with the 20 bins. The finite sum
\[
 \frac1N\sum_{k=0}^{N-1} \frac{p(t_k)^2 f(t_k)^2}{P(t_k)-10^{-7}},
 \qquad t_k=(k+1/2)/N,
\]
with \(P\) from CAPACITY.md (C13), is less than .095636 even using the stated upper bounds on \(f^2\) and rounding each summand before the factor \(1/N\) up to units \(10^{-15}\).

For the quadrature error use \(|(f^2/A)''|<400\). Indeed \(v'\le.5\), \(.055<v<.55\), \(\sin v>.055\), \(D(y)\le3\), \(\tan v<.62\). The first two derivatives in \(t\) of \(D(y(t))\) have magnitudes at most 10 and 84 respectively, those of \(\tan v\) at most .7 and .45. From \(f^2=(16/\pi^2)D(y)\tan^2 v\) its first two derivatives therefore have magnitudes below 12 and 100. Also \(|A''|\le4\) by differentiating its integral and using \(|\sin u-u\cos u|\le |u|^3/3\), which bounds the second derivative of \(\cos(s\sqrt t)\) in \(t\) by \(s^4/12\). Together with \(A>.98, |A'|\le4\) this proves the asserted second derivative bound. Taylor's formula about the midpoints and \(\int p^2\le3\) give an error at most \(3\cdot400/(24 N^2)\). This proves (W7).

**Numerical.** scripts/weighted_triple.py and its output include tests of the radius rounding, the optimal choice of the common parameter, tangent and geometric-mean bounds, dyadic decomposition, localization constants, marginal integration and the chord calculation. scripts/exploration/triopt.py and lines.py with their outputs are numerical searches for the weights. Only the finite table and rational checks enter the proof.

**Dependencies [proved as used].** This note uses CAPACITY.md §§1–2 and the convexity calculation in §3, TRIPLE.md (G2) and its §§2–3, with the dependencies specified there. All additional arguments are included above.

**Limitations [heuristic].** The tangent for the square root of \(D\) can be used after obtaining (W5). An attempt to use just the tangent for \(D^{1/3}\) in (G4) at all points of a ramp fails near the top of that ramp. Its line can take a strictly positive value at 1. The lower construction exhibits a gap between phase-space average estimates and peak estimates. This obstruction controls the average cost and does not show whether the extra double logarithm is necessary.
