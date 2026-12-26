# Local densities of three separated spectra

**Summary [proved].** In the additive class of SEPARABLE.md, every relative gap width satisfies
\[
                b\le .115\,\delta^2,\qquad 0<\delta\le 2^{-10^{11}}.       \tag{G1}
\]
The much less restrictive .122 bound of CAPACITY.md remains available. Here I also use samples with all three one-dimensional energies positive. At a suitable common observation scale, on average over the triangle of energies summing to the test energy, the densities of three slightly thickened spectra have sum at most \(1+O(10^{-3})\). I prove this by transferring measure between two sets and estimating oscillations of sliding averages of the third. The choice of scale accounts for the very small range in (G1).

## 1. Budgets in moving intervals [proved]

Keep \(H_i,E,w_i\) of SEPARABLE.md §2, \(A,\tau,\mu_i\) of CAPACITY.md, and put \(H=(1-\delta)b\), \(S_i=\sigma(H_i)\). Assume \(b>.115\delta^2\) for contradiction. As in CAPACITY.md, \(.1\delta^2<H\le 4\delta\), \(|E-1|\le\delta\), each \(S_i\) is \(2\delta\)-dense on the positive axis, and all sums of points of the three spectra have distance at least \(H/2\) from \(E\).

Write \(I=[3\tau,1-3\tau]\), \(J_x=[x-T/2,x+T/2]\), and throughout allow any
\[
                       \delta^{1/3}\le T\le 10^{-12}.
\]
For \(x\in I\) put
\[
 X_i(x)=\sqrt{\mu_i[J_x]/T},\qquad F_i=S_i+[-.3333 H/2,.3333 H/2],
 \qquad d_i(x)=|F_i\cap J_x|/T .
\]
Vertical bars on sets denote length. We have \(E\notin F_1+F_2+F_3\). By (C4), \(|A'|\le4\), nonnegativity and \(\mu_i(\mathbb R)\le w_i^2\), interchanging integrals gives
\[
                  \int_I A(x)X_i(x)^2dx\le.25002 w_i^2.                  \tag{G2}
\]
The estimates (C10), (C12) hold throughout the present range of \(T\), allowing \(a\le50\delta\) in (C10). Indeed \(50\delta(1+\log(1/\delta))/T<10^{-100}\) by the range of \(\delta\), so the losses at the cutoff and padding in CAPACITY.md §2.2 satisfy the same bounds.

For each pair \(i,j\), fix the third energy at the minimum and put \(F=E-\min S_k\), \(k\ne i,j\). Apply (C12) to \(J_x,F-J_x\) for centers \(4\tau\le x\le1-4\tau\). Both centers are in \(I\), since \(|F-1|\le3\delta\). Thus \(X_i(x)+X_j(F-x)\ge 2\cdot.8814\sqrt H\). Integrating and summing over the three pairs gives
\[
                \sum_i\int_I X_i(x)dx\ge3\cdot.8813\sqrt H.              \tag{G3}
\]

### 1.1 A single-set bound [proved]

For any index, suppress it in the notation. We claim
\[
          X(x)/\sqrt H\ \ge\ 1.854-2.478\,d(x)-.000003.                   \tag{G4}
\]
Make a circle from \(J_x\) with padding of length \(H\), circumference \(B=T+H\). Thicken \(S\cap J_x\) on this circle by radius \(.3333 H/2\). Padding ensures the circle is not filled. There are \(N\ge1\) resulting closed arcs of positive length separated by open gaps. Shorten each of these arcs by \(.3332 H/2\) at either end. The remaining arcs still cover \(S\cap J_x\), have length at least \(.0001 H\) each and are the allowed arcs used in (C10). Put \(a=B/N\) and let \(\lambda\) be their total length divided by \(B\). By counting the length before shortening and allowing for the padding,
\[
                   d(x)\ge\lambda+.3332 H/a-H/T .
\]
If \(\lambda\ge.75\), (G4) already follows. Otherwise the total complementary length is at most \(8\delta N+H\) by density as in (C11). Consequently \(a\le4(8\delta+H/N)\le48\delta\), \(\lambda\ge.0001 H/a\ge10^{-7}\delta\). Put \(D(\lambda)=-\log\sin(\pi\lambda/2)\). By (C10), with \(t=a/H\), we have
\[
 X/\sqrt H+2.478\big(d+H/T-\lambda\big)
 \ \ge\ \sqrt{.999\,(4/\pi^2)tD(\lambda)}+2.478\cdot .3332/t .
\]
Minimizing in \(t>0\) gives cube at least \(27\cdot.999\cdot 2.478\cdot .3332\,D(\lambda)/\pi^2\). It suffices to check
\[
     D(\lambda)^{1/3}\ge .76242(1.854-2.478\lambda)_+,
\]
since \(.76242^3>\pi^2/(27\cdot.999\cdot2.478\cdot.3332)\) and \(2.478H/T<.000003\).

On \((0,.4]\), the left side is convex. The second derivative has the sign of \(-\log s-(2/3)(1-s^2)\) at \(s=\sin(\pi\lambda/2)\), positive since this expression is decreasing up to \(\sin(\pi/5)\) where it exceeds .09. The tangent at .126 has value between \(1.1760116\) and \(1.1760117\) there and derivative between \(-1.8879\) and \(-1.8877\). These bounds follow by the series of CAPACITY.md §4 using sine and cosine through indices 5 and 6 and the log series through 40 with a geometric tail. Rational arithmetic is also given in the function `exact` of `scripts/triple.py`. This tangent suffices by its slope and intercept. On \([.4,1)\) use \(D(\lambda)\ge\pi^2(1-\lambda)^2/8\), by integrating \(\tan t\ge t\). The resulting inequality holds at .4 and persists since \((1.854-2.478\lambda)_+^3/(1-\lambda)^2\) is nonincreasing there. This proves (G4).

## 2. Transferring measure between two sets [proved]

Fix \(x,y,z\in I\) with \(x+y+z=E\). Write \(J=[-T/2,T/2]\),
\[
       U_0=(F_1-x)\cap J,\qquad V_0=(F_2-y)\cap J,\qquad C=F_3-z .
\]
Start with \(U=U_0,\ V=V_0\), and put \(u=10^{-6}T\). For \(|s|\le u\) make the simultaneous replacement
\[
       U'=U\cup(V+s),\qquad V'=V\cap(U-s).
\]
It preserves \(|U|+|V|\) and \(U'+V'\subset U+V\). For the latter, a new point from \(V+s\) adds to one in \(V'\) by shifting \(s\) onto the second point to put it in \(U\). Thus \(0\notin U+V+C\) is preserved. Also \(V\subset J\) and \(U_0\subset U\subset J+[-u,u]\) always.

We may reach \(0<|V|\le u\) in finitely many steps. The sets at each step are finite unions of intervals and possibly points, so \(g(s)=|V\cap(U-s)|\) is continuous by continuity of translated interval lengths. When \(|V|>u\), its average over \([-u,u]\) is positive since for each \(b\in V\), the interval \(b+[-u,u]\) intersects \(U_0\) in positive measure by the \(2\delta\)-density and thickening (also near the ends of \(J\)). On the other hand, fixing any \(b_0\in V\) shows that \(U\) avoids \(-b_0-C\). This complement contains an interval of length \(.3333H\) within each \(b+[-u,u]\), \(b\in V\), by the same density near \(z-b_0-b>0\), since \(u>2\delta+.3333H/2\). Hence by integrating over \(b\) the average of \(g\) is at most \((1-.3333H/(2u))|V|\). Some \(s\) realizes this positive average, yielding finite termination by geometric decrease.

At termination use any \(b\in V\). Since \(U\) avoids \(-b-C\),
\[
         |U_0|+|V_0|\le T+3u-|C\cap(J-b)|.
\]
Let \(f\) be the indicator of \(F_3\cap[0,2]\), \(f_T\) its centered moving average at length \(T\), and define
\[
          R_T(z)=\sup_{|b|\le T/2}|f_T(z-b)-f_T(z)|.
\]
The clipping at 0 and 2 has no effect for these windows. Therefore
\[
              d_1(x)+d_2(y)+d_3(z)\le 1+3\cdot10^{-6}+R_T(z).             \tag{G5}
\]
The use of the thickening here permits arbitrarily small but strictly positive reductions in the transfer argument. No lower bound on the original spectral band lengths is needed.

## 3. Finding a common scale [proved]

For the \(N=10^{10}\) choices \(T=2^{-40-j}\), \(0\le j<N\), all in the permitted range, we have
\[
                       \sum_T\|R_T\|_{L^2(\mathbb R)}^2<28^2 .
\]
Here is an elementary proof. On \([z-T,z+T]\) let \(g_k\) be the step function given by the means of \(f\) on \(2^k\) equal intervals, and put
\[
         e_k(z,T)=\frac1{2T}\int_{z-T}^{z+T}|g_{k+1}-g_k|^2.
\]
Integrating in \(z\) gives exactly
\[
          \int e_k(z,T)\,dz=\|f_{T/2^k}\|_2^2-\|f_{2T/2^k}\|_2^2
\]
by the mean property on each parent interval and translation invariance. The sum over the stated \(T\) telescopes to at most \(\|f\|_2^2\le2\). For any subinterval of length \(T\), the integral of \(g_{k+1}-g_k\) only sees at most two partially covered parents, of combined length at most \(4T/2^k\). Dividing by \(T\), Cauchy bounds this contribution by \(\sqrt8\,2^{-k/2}\sqrt{e_k(z,T)}\). The averages of \(g_k\) on the subinterval converge to that of \(f\), as the two partial parents have vanishing length and the functions are bounded. Comparing two length-\(T\) subintervals and summing over \(k\), the triangle inequality in the joint \(L^2\) norm in \(z,T\) gives
\[
         \left(\sum_T\|R_T\|_2^2\right)^{1/2}
              \le 2\sqrt8\sum_{k\ge0}2^{-k/2}\sqrt2<28 .
\]
Fix a scale with \(\|R_T\|_2\le .0003\).

## 4. Integration on the triangle [proved]

Take normalized uniform measure on the triangle \(x+y+z=E,\ x,y,z\ge0\). Each coordinate has density \(p_E(t)=2(E-t)/E^2\) on \([0,E]\), of \(L^2\) norm less than 1.2. The chance that some coordinate lies off \(I\) is below .00004, by summing marginal lengths at most \(6\tau+\delta\) times \(2/E\). Integrate (G4) summed over the three coordinates on the event all are in \(I\), using (G5) and Cauchy for \(R_T\). By nonnegativity we may enlarge the domains on the left. Thus
\[
 \frac1{3\sqrt H}\sum_i\int_I p_E(t)X_i(t)\,dt
 \ge (1.028-.000003)(1-.00004)
           -(2.478/3)(.000003+.0004).
\]
Since \(p_E(t)\le(1+10^{-6})\,2(1-t)\) on \(I\), it follows that
\[
               \sum_i\int_I 2(1-t)X_i(t)\,dt\ge3\cdot1.027\sqrt H.
\]
Mix this inequality with (G3), in proportions .4 and .6. Put \(p(t)=1.4-.8t\), \(K=.4\cdot1.027+.6\cdot.8813=.93958\). By (G2) and Cauchy,
\[
  3K\sqrt H\le\sum_i\int_I pX_i\le
       \left(\int_0^1 p^2/A\right)^{1/2}\sqrt{.25002}\sum_i w_i
         \le \sqrt{.912\cdot.25002}\,2\delta .
\]
To check the integral, take the rational polynomial \(P\) from (C13), with \(.99<P<1.3,\ |A-P|<10^{-7}\). Then \(r=1-7P/8\) satisfies \(|r|<.14\), so
\[
  1/A\le (7/8)\sum_{j=0}^5 r^j+10^{-5}.
\]
The integral of \(p^2\) times the polynomial part is below .9117 by rational expansion, multiplying polynomials and replacing \(t^i\) by \(1/(i+1)\) as in `scripts/triple.py`. This proves the stated integral bound. Finally \(.912\cdot.25002\cdot4/(9K^2(1-\delta))<.115\), contradicting the assumption in §1 and proving (G1).

## 5. Checks and dependencies

**Numerical.** `scripts/triple.py` and `scripts/triple.out` include discrete tests of transfers and measure preservation, padded circles, the squared-oscillation estimate on moving averages, the single-set lower bound and the integration constants. The script also includes the two finite rational calculations. The integer shifts in the discrete transfer tests can miss some positive values attained by continuous shifts. The argument in §2 uses continuity.

**Sources [proved as used].** The dependence on CAPACITY.md is specified above. The elementary union-intersection transformation is included in full. No sumset theorem or quantitative differentiation theorem is invoked.

**Limitation [heuristic].** Uniformity of the third density at a chosen scale is expensive in the explicit range. This argument also loses the information that a single spectrum must have many consistent local gap spacings.
