# A shorter cell and a larger uniform lower bound

**Summary [proved].** Put \(L=\log(2/\delta)\). For the full range \(0<\delta\le1/2\),
\[
 \boxed{\displaystyle
 n=\left\lceil225L/\delta^2\right\rceil,\qquad P=2000n,\qquad
 W_3(\delta)\ge\frac{.34}{1.5n}\ge .001\frac{\delta^2}{L}.}                 \tag{H1}
\]
The cubic period cell has side in \([P/8,P/4]\) midpoint wavelengths. The main change is an integral on the negative cut of the polynomial square root. It bounds a sum of entries of the frequency derivative inverse much more efficiently. This also gives a tuning estimate for the wider gaps used in the asymptotic calculation.

## 1. Two grids [proved]

Write \(h=1/n\). In the notation of PERIOD.md allow
\[
 |a_i-(i-r_0)h|,\ |b_i-ih|\le\sigma h
 \qquad(1\le i\le n).
\]
Use either row of the following table. The parameter \(r\) bounds \(r_0+2\sigma\). Thus each gap lies in an enclosing interval of length \(rh\) with center \((i-r_0/2)h\).

| grid | \(r_0\) | \(\sigma\) | \(r\) | minimum \(n\) | sufficient \(P\) |
|---|---:|---:|---:|---:|---:|
| I | .79 | .005 | .8 | 1200 | \(2000n\) |
| II | .875 | \(0<\sigma\le.0005\) | .876 | \(e^{50}\) | \(25n/\sigma\) |

We claim that in either box the edges can be chosen to give **exact** closure at the stated period, or any larger period. Use PERIOD.md §1, the slit function construction in its §2 through (P7), the definitions of \(B,M,D\) in §3 and its proof of positivity of \(M^{-1},M^{-1}B\). These arguments apply to any disjoint strictly positive ordered gaps. Only the strict positivity of the row sums of \(M\) is needed there, by the complement integral. The numerical estimates in that file will be replaced here.

Let \(m=\mathbb E W\) in uniform linear phase, \(l_i=(ni)^{-1/2}\). The following table gives auxiliary bounds. The second column means \(K_e\ge k/i\) at both edges of gap \(i\), the third means \(|J_i|\le u l_i\) in momentum. On **each** side of \(J_i\) there is an interval of length \(v_*l_i\) where \(v=0\).

| grid | \(k\) | \(u\) | \(v_*\) | \(A\) in \(0\le m\le A(1+\log n)/n\) |
|---|---:|---:|---:|---:|
| I | .19 | .55 | .093 | 1.2 |
| II | .20 | .66 | .055 | 4 |

Indeed (P7) gives \(k\) since \(i g_i/(4b_i)\ge(r_0-2\sigma)/(4(1+\sigma))\). For the lengths use
\[
 |J_i|/l_i\le\sqrt{1+\sigma}-\sqrt{1-r_0-\sigma},\qquad
 (\sqrt{a_{i+1}}-\sqrt{b_i})/l_i\ge
 \frac{1-r}{\sqrt{1+\sigma}+\sqrt{2-r_0+\sigma}} .
\]
For the first bound rationalize the difference, giving denominator
\(\sqrt{1+\sigma/i}+\sqrt{1-(r_0+\sigma)/i}\) smallest at \(i=1\). The first left spacing and final right spacing suffice as well. For \(m\), the proof of (T9) in TILT.md §2 now gives
\[
 m=\frac2\pi\int v,\qquad
 m\le\frac{4u}{2v_*/((u/2)(u/2+v_*))}\sum_i l_i^2.
\]
This proves the table, with all bounds valid throughout each box.

## 2. The row integral and periodic closure [proved]

For \({\bf1}\) the vector of ones,
\[
 (B{\bf1})_j=\frac2\pi\int_0^\infty\frac{k'(\mathrm i y)}{y^2+\zeta_j}\,dy
 \le \frac1{\sqrt{\zeta_j}}\left(1+\frac{m}{2\zeta_j}\right).               \tag{H2}
\]
Here \(k(p)\) is the function of PERIOD.md §2. The left side is the sum of the normalized counterclockwise contour integrals around the positive cuts of
\[
 \frac{C(z)}{(z-\zeta_j)\sqrt{R(z)}}.
\]
The apparent pole is canceled by a zero of \(C\). The integral at infinity vanishes since the integrand is \(O(|z|^{-3/2})\). The negative cut thus gives the opposite of this sum. At \(z=-s\), \(s>0\), the upper boundary value of the integrand is \(\mathrm i k'(\mathrm i\sqrt{s})/(\sqrt s(s+\zeta_j))\), the lower value its negative. The counterclockwise loop traverses the upper side toward \(-\infty\). Set \(s=y^2\) to obtain (H2)'s equality. For the inequality integrate by parts, using \(\frac d{dy}\operatorname{Im} k(\mathrm i y)=k'(\mathrm i y)\), \(k(0)=0\) and
\(\operatorname{Im} k(\mathrm i y)\le y+m/(2y)\) by the Poisson representation and the mass formula. The two integrals are elementary by \(y=\sqrt{\zeta_j}\tan t\).

**Grid I.** Use \(w_i=1/(i+.5)\). We prove
\[
                       B{\bf1}\le .6 M w.                                 \tag{H3}
\]
First \(\zeta_j\ge(j-.655)h\). In fact (P5)'s argument with spacing \(.2h\) bounds \(\max G_j/\min G_j\le5\). Relative to the arcsine law in the normalized coordinate \(t\in[-1,1]\), the weighted mean of \(t\) has absolute value at most \(4/\sqrt{40}\). To see it, the likelihood ratio has mean one and variance at most \((5-1)^2/(4\cdot5)\) by the chord for the square function. More explicitly, if it takes values in \([a,5a]\) that variance is at most \((1-a)(5a-1)\). Use Cauchy with the centered coordinate of variance \(1/2\). Thus
\(\zeta_j-a_j\ge.78h(1-4/\sqrt{40})/2>.14h\).

Each unweighted row sum \((M{\bf1})_j\) is at least \(2.02n\). In the complement integral keep the first 25 pairs of intervals between consecutive **enclosing** gaps on the infinite continued grid. In units of \(h\), relative to the enclosing center for \(j\), these intervals are \([k+.4,k+.6]\) and their reflections for \(0\le k<25\). The paired integral is minimized at the center by convexity. The sum there in these units is \(\sum_{k=0}^{24}.4/((k+.4)(k+.6))>2.02\).

Only \(i<j\) can reduce \((Mw)_j/w_j\) from the unweighted row sum. Put \(d=j-i\). Then
\[
 -M_{ji}\le \frac{.8 n}{(d-.66)(d+.13)},\qquad
 w_i/w_j-1=d/(i+.5).
\]
Indeed \(\zeta_j-b_i\ge(d-.66)h\), \(\zeta_j-a_i\ge(d+.13)h\). The ratio \(d^2/((d-.66)(d+.13))\) is bounded by 2.61 at 1 and by 1.41 for \(d\ge2\). For \(j\ge2\) the reduction divided by \(n\) is at most
\[
 .8\left(\frac{2.61}{j-.5}+1.41\sum_{i=1}^{j-2}\frac1{(i+.5)(j-i)}\right)
 \le .8\left(\frac{2.61}{j-.5}+2.82\frac{1+\log j}{j}\right).
\]
The first expression is at most 1.392 for \(2\le j\le6\) by substitution. The second is below 1.4 for \(j\ge7\) and below .15 for \(j\ge100\).

By (H2) and the table,
\[
 \frac{(B{\bf1})_j}{nw_j}\le
 \frac{j+.5}{\sqrt{n(j-.655)}}
 \left(1+\frac{1.2(1+\log n)}{2(j-.655)}\right).
\]
The right side is below 1.12 at \(j=1\), below .31 on \([2,100]\), and below 1.01 on \([100,n]\). For these evaluations it suffices to substitute \(n=1200\) at each endpoint (including \(j=n\)). Indeed at fixed \(n\) the function of \(\log(j-.655)\) is a positive sum of exponentials and thus convex. Each endpoint bound decreases with \(n\), also at \(j=n\) by factoring out \((1+.5/n)/\sqrt{1-.655/n}\). Comparing with .6 times the three lower bounds \(2.02,2.02-1.4,2.02-.15\) proves (H3).

**Grid II.** Use \(w_i=1/\max(i,100)\). We claim
\[
                       B{\bf1}\le1.5 Mw.                                   \tag{H4}
\]
The unweighted row sums are at least \(2\cdot.124 n/(.438\cdot.562)>n\) from the adjacent intervals. For \(j>100\) the possible reduction in \((Mw)_j/(nw_j)\) is bounded by
\[
 .876\sum_{i<j}\frac{d}{i(d-.876)(d-.001)}
 \le .876\left(3.6\frac{1+\log j}{j}+\frac{6.35}{j-1}\right)<.24 .
\]
Use \(\zeta_j\ge a_j\), \(d=j-i\), and bound \(d^2/((d-.876)(d-.001))\) by 8.15 at 1 and 1.8 thereafter. There is no reduction for \(j\le100\). By (H2),
\[
 \frac{(B{\bf1})_j}{nw_j}\le
 \frac{\max(j,100)}{\sqrt{n(j-.876)}}
 \left(1+\frac{4(1+\log n)}{2(j-.876)}\right)<1.1.
\]
It suffices to evaluate at \(j=1,100,n\) and \(n=e^{50}\) by the same convexity and monotonicity. This proves (H4).

**Closing.** With \(u\) now the target frequency displacement, \(\|u\|_\infty\le\pi/P\), use the ODE of PERIOD.md §3 with \(D=M^{-1}Bu\). By the two positivities, (H3) and (H4) bound \(|D_i|\) by \(.6w_i\pi/P\) or \(1.5w_i\pi/P\). The absolute endpoint speeds are therefore at most \(.6\pi/(.19P)\) or \(1.5\pi/(.20P)\), respectively, since \(iw_i\le1\). Both are strictly below \(\sigma h\) at the periods specified. Starting from the nominal grid, the ODE reaches time one, and (P3) gives the desired closure.

## 3. Concentration for the two grids [proved]

Use (T2)–(T5) in TILT.md with the actual endpoints. The estimates (T6)–(T7) can be parameterized as follows. If \(C_d=(d-\sqrt{d^2-r^2})/(d+\sqrt{d^2-r^2})\), write
\[
 v_*=\frac1{2-(r/(2-r))^2},\qquad c_*=\frac{1+\sqrt{1-r^2}}2,\qquad
 \kappa=2\sum_{d\ge1} C_d .
\]
Here \(v_*\) is a variance bound, independent of the spacing table. Then
\[
 v_i\le v_*,\qquad
 \sum_{j\ne i}T_{ij}\le\kappa(1-c_*(1-v_*)),\qquad
 n\operatorname{Var}_s W\le\frac{r^2 v_*}{1-\kappa(1-c_*(1-v_*))}.          \tag{H5}
\]
Indeed, in TILT.md §1.1 the curvature parameter is at most \(r/(2-r)\) since the clear spacing is at least \((1-r)h\). Take comparison density
\(e^{au}(1-u^2)^{-(1+(r/(2-r))^2)/2}\) up to normalization, and \(d=2-(r/(2-r))^2>1\) there. The minimum in (T6) is at least \(c_*\) by the same differentiation. This gives (H5) by (T4), (T5). One convenient bound is
\[
 \kappa\le 2\sum_{d=1}^5 C_d+\frac{r^2}{11(1-(r/6)^2)}
 <\begin{cases}.717 &\text{I},\\ .97&\text{II} .\end{cases}
\]
Use \(\tanh x\le x\), \(-\log(1-x)\le x/(1-x)\), and \(\sum_{d\ge6}1/d^2\le1/5.5\). The first five terms can be bounded by rounding the square roots down to six places (check by squaring). For grid I, \(v_*=9/14\), \(c_*=.8\), so \(n\operatorname{Var}_s W<.85\). For II, \(v_*<.72\), \(c_*>.74\), the row bound is below .77 and \(n\operatorname{Var}_s W<2.5\). These bounds hold for every real tilt.

## 4. Scalar gap for grid I [proved]

Use \(n,P\) in (H1), for which \(n>1200\). Put \(\Lambda=1-.185h\). With initial linear phase uniform, grid I gives
\[
 \mathbb P(|W-m|\ge t)\le2e^{-nt^2/1.7}
\]
as in (T8). By (T10), \(|q''|\le2(.8^2+1.005^2)<3.31\), using
\(\sum_i(b_i^2-a_i^2)\le b_n^2\) by disjointness. At \(\lceil5P n^{1/4}\rceil\) equally spaced points on the period circle the chance of some failure with \(t=.322\delta\) is bounded by
\[
             20100 n^{5/4}\exp(-.322^2 n\delta^2/1.7)<1 .
\]
Indeed substitute \(226L e^{2L}/4\) for \(n\) in front, \(225L\) for \(n\delta^2\) in the exponential. The result is below .83 at \(L=\log4\) and decreasing, by \(1.25(2+1/\log4)<.322^2\cdot225/1.7\). Taylor's inequality at extrema gives a phase with
\[
 \|q-m\|_\infty\le .322\delta+\frac{3.31\cdot.04}{8\sqrt n}<.323\delta .
\]
Use \(\lambda_*=\Lambda-3m\). By §1, \(.97<\lambda_*\le1\), and
\[
 \rho=1-\frac{\sum_{i=1}^3(q(x_i)-m)}{\lambda_*}
 \quad\text{satisfies}\quad |\rho-1|\le\delta .
\]
The allowed one-dimensional set below \(b_n\) lies in the intervals
\([jh-.005h,(j+.21)h+.005h]\), \(0\le j<n\), and its bottom is zero. Hence the spectrum of the tensor sum has no point between \(1-.37h+.015h\) and \(1-.015h\), by addition of the indices as in NOTES.md. The distance to \(\Lambda\) is at least \(.17h\), since it is the midpoint of these boundaries. In particular
\[
 -\Delta-\lambda_*\rho=-\Delta+\sum_{i=1}^3 q(x_i)-\Lambda
\]
has inverse norm at most \(1/(.17h)\). As in NOTES.md §6 and TILT.md §3 this gives relative gap width at least
\(.34h/((1+\delta)\lambda_*)\), with a positive finite lower endpoint, a finite upper endpoint, and the side in wavelengths in \([P/8,P/4]\). Since \(n\le226 L/\delta^2\), this proves (H1).

## 5. Audit

**Numerical.** The script scripts/short_period.py checks the negative-cut integral against the contour sums via independent quadratures. It tests edge velocities, the weighted rows, the two boxes, tilted variances, and the scalar constants. The gap at the tensor step is checked by endpoint enumeration. The maximum relative quadrature disagreement is below \(4\cdot10^{-13}\) in the cases tested, including 1200 gaps for I. For II the small grids test the matrix estimates and integral directly. The numerical values of the ratio in (H4) can exceed 1.5 there, as the hypothesis \(n\ge e^{50}\) fails. The proof of (H4) uses that hypothesis in the explicit scalar bound after (H4).

**Sources [proved as used].** This note uses the ingredients of NOTES.md, PERIOD.md and TILT.md as identified above. No further external theorem is required.
