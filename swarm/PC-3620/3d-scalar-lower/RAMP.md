# Allowing wider bands at higher energies

**Summary [proved].** Set \(L=\log(2/\delta)\) and take \(T=L+20\) for \(8\le L<4000\), \(T=L\) for \(L\ge4000\). There is a smooth additive medium with a cubic period cell of side in \([P/8,P/4]\) actual midpoint wavelengths giving
\[
 \boxed{\quad n=\left\lceil20.25\,T/\delta^2\right\rceil,\qquad
 P=12\cdot10^6 n,\qquad W_3(\delta)\ge .029\,\delta^2/T .\quad}          \tag{D1}
\]
Also \(\liminf_{\delta\downarrow0} L W_3(\delta)/\delta^2>.029239\). The allowed bands grow linearly in length along the grid. The constraint on their threefold sums uses just one copy of the slope. For concentration I use the energy argument of ENERGY.md and a second such argument with a pole, which controls the change of measure directly under the tilt. No small influence assumption is needed at these wider gaps.

## 1. Grid [proved]

Use the exact finite-gap construction of NOTES.md §§2–3, as in PERIOD.md, with \(n\) energy gaps \((a_i,b_i)\). In units of \(1/n\) write \(I_i=(A_i,B_i)=(na_i,nb_i)\),
\(x_i=n\mu_i\), \(D=\bigcup I_i\), and require
\[
 \begin{split}
 |A_i-(i-1+\ell_i)|&\le\sigma,\qquad |B_i-i|\le\sigma,\\
 \ell_i&=\alpha+\beta(i-1)/n,\qquad \alpha=.042,\quad\beta=.286 .
 \end{split}                                                             \tag{D2}
\]
Take \(\sigma=10^{-5}\) in (D1). We allow \(0<\sigma\le10^{-5}\) throughout, with \(P=120n/\sigma\) in the period adjustment. The gaps have lengths between .67 and .96 in scaled units and lie inside the intervals \([i-.958-\sigma,i+\sigma]\). These enclosing intervals may all be widened concentrically to length .96. In particular \(A_1>.04\), and the separations exceed .04.

Put \(\Gamma=1-3\alpha-\beta=.588\), \(\Lambda=1-\Gamma/(2n)\).
By (4) of NOTES.md a one-dimensional spectral energy multiplied by \(n\) is either at least \(B_n\), or lies in \([j-\sigma,j+\ell_{j+1}+\sigma]\) for some \(0\le j<n\), and is nonnegative. Three such points with index sum at most \(n-1\) have sum at most
\(n-1+3\alpha+\beta+3\sigma\). All other sums are at least \(n-3\sigma\). As in ENERGY.md §5, it therefore suffices to find a period-\(P\) trajectory with
\[
     q(x)=W(\phi(x)),\qquad \|q\|_\infty\le\delta\Lambda/3.
\]
Then take \(\rho=1-\sum_{j=1}^3q(x_j)/\Lambda\). This gives relative width at least
\[
                    \frac{\Gamma-6\sigma}{(1+\delta)n\Lambda}             \tag{D3}
\]
by the tensor argument in NOTES.md §6, and the claimed cell bounds by the endpoint test of TILT.md §3. Here \(n\ge1.25\cdot10^9\) in (D1), since \(20.25\cdot28e^{16}/4>1.25\cdot10^9\).

## 2. The energy of the variable grid [proved]

Use the reference density (E2) of ENERGY.md, its exponential tilt by \(e^{sX}\), \(X=\sum_i x_i\), and the functions \(v_s\) and form \({\cal E}\) there. In particular
\[
 W=\sum_i(A_i+B_i-2x_i)/n,\quad
 J=\int v_0,\qquad
 \log\mathbb E e^{s(X-\sum_i(A_i+B_i)/2)}\le Js^2/(2\pi).
\]
The last assertion follows from (E3)–(E4) for any finite disjoint positive gaps. Write
\[
     U(t)=-4\pi^{-2}\log\sin(\pi t/2),\qquad
     V_\sigma=\int_0^1 U(\alpha+\beta x-2\sigma)\,dx.
\]
We will use
\[
 \frac{4J}{\pi n}\le V_\sigma+
              1.2\frac m n +\frac{4(3+1.2\log n)}{\pi m}<.5591,
          \qquad m=\lceil 6\sqrt n\rceil,\quad n\ge1.25\cdot10^9.           \tag{D4}
\]

First \(0\le v_0\le1.2\) by comparison with the periodic function of ENERGY.md §2.2, since the enclosing intervals have length .96 and
\(\operatorname{arcosh}(1/\cos(.96\pi/2))/\pi<1.2\). Split the ordered gaps into consecutive blocks of at most \(m\) gaps, all but possibly the last of length \(m\) in indices. For a block \(Q\), restrict \(v_0\) to its gaps, extending by zero, and call the result \(f_Q\). Let \(v^Q\) be the reference solution \(v_0\) for that block alone, \(J_Q=\int v^Q\). The bilinear argument of (E4) gives
\({\cal E}(f_Q,v^Q)=\int f_Q\). All functions have finite energy by the same endpoint estimates, since cuts are made between gaps. Thus
\[
 2\int f_Q-{\cal E}(f_Q,f_Q)\le J_Q .
\]
Sum this, using \({\cal E}(v_0,v_0)=J\). For gaps in distinct blocks the off-diagonal term of the form has negative sign, giving
\[
 J\le\sum_Q J_Q+
       \frac{2(1.2)^2}\pi\sum_{\substack{i<j\\\text{distinct blocks}}}
                   \int_{I_i}\int_{I_j}\frac{dx\,dt}{(x-t)^2}.
\]
At index distance \(d\) the double integral is at most
\(-\log(1-.96^2/d^2)\) by integrating over the enlarged intervals. This is below 3 at 1 and at most \(1.2/d^2\) thereafter, by \(-\log(1-z)\le z/(1-z)\). Across a given boundary there are at most \(d\) such pairs at distance \(d\). There are at most \(n/m\) boundaries and \(2(1.2)^2/\pi<1\).

For a block starting at index \(i\), the gaps in it are also enclosed in translates by integers of \([i-1+\ell_i-\sigma,i+\sigma]\). The periodic comparison of ENERGY.md gives
\(4J_Q/\pi\le |Q| U(\ell_i-2\sigma)\), where \(|Q|\) counts indices. The left sums differ from the integral by at most \(1.2m/n\), since the integrand is decreasing and \(U(.04)<1.2\). This proves the first inequality of (D4).

For the arithmetic,
\[
                 V_{10^{-5}}<.558668,\qquad V_0<.558612.                   \tag{D5}
\]
Indeed for \(0<t\le.52\), \(\sin t/t\ge1-t^2/6+.0082t^4\) by the series through degree six for the quotient. Use \(-\log(1-z)\le z+z^2/(2(1-z))\) to give
\(-\log\sin t\le-\log t+t^2/6+.007t^4\), since \(1/(72(1-.52^2/6))-.0082<.007\). Evaluate the upper bound
\[
 \frac4{\pi^2}\frac{f(b)-f(a)}{b-a},\quad
 a=\pi(\alpha-2\sigma)/2,\quad b=a+\pi\beta/2,\quad
 f(t)=t-t\log t+t^3/18+.007t^5/5 .
\]
At the two choices in (D5) it is below .5586675 and .5586105 respectively. For numerical constants here and below one may use the rational series in ASYMPTOTIC.md §3, extracting powers of 2 for logarithms. For the remaining terms in (D4) use \(m/n\le6/\sqrt n+1/n\), \(m\ge6\sqrt n\). The resulting upper bounds are decreasing with \(n\) on the stated range and at its lower endpoint sum to less than .000374.

## 3. A second tilted polynomial [proved]

The invariant law equals the reference law weighted by \(\prod_i x_i^{-1/2}\) and normalized. Write \(R_*(z)=\prod_i(z-A_i)(z-B_i)\). For the tilted reference expectation \(\mathbb E_s\) define
\[
 C_s^*(z)=\frac{\mathbb E_s[(\prod x_i^{-1})\prod_i(z-x_i)]}
                        {\mathbb E_s\prod x_i^{-1}},
 \qquad H_s^*(z)=\frac{C_s^*(z)}{z\sqrt{R_*(z)}},
 \qquad h_s=\frac{1}{(\prod_i A_iB_i)^{1/2}\,\mathbb E_s\prod_i x_i^{-1}} .
\]
In these formulas all products are over the grid. With the branch used in (E3), \(h_s>0\) is the residue of \(H_s^*\) at zero, by evaluation of \(C_s^*\). The extra \(1/t\) in the positive integration weight gives
\[
                 \int_{I_i} e^{st}\frac{C_s^*(t)}{t\sqrt{-R_*(t)}}dt=0
\]
by the same Vandermonde interchange as in (T2)–(T3). The polynomial has one simple zero in each gap. Define \(g_s^*(x)=\operatorname{Im} H_s^*(x+\mathrm i0)\) on \(D\), extended by zero, and
\(v_s^*(x)=e^{-sx}\int_{A_i}^x e^{st}g_s^*(t)\,dt\) on \(I_i\), zero elsewhere. The same signs and endpoint properties as for \(v_s\) hold, and
\[
 H_s^*(z)=\frac{h_s}z+\frac1\pi\int_D\frac{g_s^*(t)}{t-z}\,dt,
 \qquad
               1=h_s-\frac s\pi\int v_s^*.                              \tag{D6}
\]
The second equation follows at infinity since \(H_s^*\sim 1/z\).

On \(D\), with \(K_y\) as in (E4),
\(K_y((v_s^*)'+sv_s^*)\to h_s/x\) because the real boundary part of \(H_s^*\) is zero. The pole is separated from the gaps. The same dominated convergence, symmetrization and skew cancellation as in (E4) give
\[
                 {\cal E}(v_s^*,v_s^*)=h_s\int_D v_s^*(x)\,dx/x .
\]
For functions supported on \(D\), \({\cal E}(f,f)\ge .1\|f\|_2^2\). Indeed for \(x\) in a gap the adjacent empty intervals of length .04 give a total integral of \((x-t)^{-2}\) in \(t\) of at least \(2\cdot.04/(.48\cdot.52)\), by convexity in the distance from \(x\) to the closer end of each empty interval. Divide by \(\pi\) for the two cross terms of the form. Since \(\int_D x^{-2}dx\le25\),
\[
    \|v_s^*\|_2\le50 h_s,\qquad
    h_s^{-1}\le 1+(50/\pi)|s|\sqrt n .                                   \tag{D7}
\]
For the second estimate use (D6), Cauchy and \(|D|\le n\).

The original reference polynomial of ENERGY.md gives
\(\mathbb E\prod_i x_i=H_0(0)\sqrt{\prod_i A_i B_i}\), where
\(H_0(0)\le1+1.2/(.04\pi)<11\) by (E5) with the present maximum bound. Apply Cauchy in the numerator and Jensen in the denominator to obtain
\[
 \frac{\mathbb E_s\prod_i x_i^{-1/2}}{\mathbb E\prod_i x_i^{-1/2}}
 \le\sqrt{\mathbb E_s(\prod_i x_i^{-1})\,\mathbb E\prod_i x_i}
 \le\sqrt{11(1+(50/\pi)|s|\sqrt n)} .
\]
This comparison at the actual tilt removes the \(n^{1/4}\) factor of (E7). From (D4), at \(v=.5591\), \(s=\pm 2u/v\), the exponential bound gives
\[
   \mathbb P_{\rm inv}(|W|\ge u)\le
     2\sqrt{11(1+100u\sqrt n/(\pi v))}\,\exp(-nu^2/(2v)).                 \tag{D8}
\]

## 4. Period adjustment [proved]

Use the derivative (P3), positivity of \(M^{-1},M^{-1}B\) and edge estimate (P7) of PERIOD.md, and the equality in (H2) of SHORT.md. Here \(B\) denotes the derivative matrix as in those formulas, with energy units **before** multiplication by \(n\). We have \(K_e\ge .16/i\) by (P7). With \(Z_j=n\zeta_j\), the same monotonic comparison of roots as in ENERGY.md §4 gives
\[
 k'(\mathrm i y)\le H_0(-ny^2)\le1+\frac{1.2}{\pi(.04+ny^2)},\quad
 (B{\bf1})_j\le \frac{1+1.91/\sqrt{Z_j}}{\sqrt{\zeta_j}}.
\]
The last inequality follows as in (E8), using \(1.2/(\pi\sqrt{.04})<1.91\).

Take \(w_i=1/(i+500)\). The unweighted row sums of \(M/n\) are at least \(2\cdot.04/(.48\cdot.52)\) by the two adjacent intervals. For \(i<j,\ d=j-i\), we have
\[
       -M_{ji}/n\le 1/((d-.96)(d-.29))
\]
from \(Z_j-B_i\ge d-.96,\ Z_j-A_i\ge d-.29\). After multiplication by \(d^2\) the last upper bound is at most 36 for \(d=1\) and 2.25 thereafter. Only \(i<j\) can decrease \((Mw)_j/(nw_j)\) relative to the row sum. As \(w_i/w_j-1=d/(i+500)\), this loss is bounded by
\[
 \frac{36}{500}+4.5\frac{1+\log(j+500)}{j+500}<.137.
\]
Here one may enlarge the sum of \(1/(d(j+500-d))\) to \(1\le d<j+500\). Consequently \((Mw)_j/(nw_j)>.18\). Also, with \(x=\sqrt{j-.96}\),
\[
 \frac{(B{\bf1})_j}{nw_j}\le
       \frac{x+500.96/x+1.91(1+500.96/x^2)}{\sqrt n}<1.01 .
\]
Check \(x=.2,\sqrt n\) by convexity in \(\log x\), using \(n\ge1.25\cdot10^9\). The ODE in PERIOD.md §3 with initial frequency correction of norm at most \(\pi/P\) has speed at either endpoint of gap \(i\) at most
\[
          \frac{1.01\,\pi i w_i}{.18\cdot.16 P}<120/P=\sigma/n .
\]
Thus it closes the flow at the stated period with (D2) preserved.

## 5. Controlling curvature using prefixes [proved]

Write \(S_k=\sum_{i=1}^k(A_i+B_i-2x_i)\). The conditional law under invariant phase of the first \(k\) coordinates given the rest is absolutely continuous with respect to the reference law (E2) on just the first \(k\) gaps, with density at most \(50(k+1)\). To verify this, the ratio up to normalization is
\[
             \prod_{i\le k} x_i^{-1/2}
             \prod_{i\le k<j}\frac{x_j-x_i}{\sqrt{(A_j-x_i)(B_j-x_i)}}.
\]
The log oscillation of the first factor is at most \(\frac12\log((k+1)/.04)\) by disjointness. In the second factor the absolute log derivative of one quotient in \(x_i=t\) is bounded by \(\frac12\int_{A_j}^{B_j} (y-t)^{-2}\,dy\) as in (P5). Thus the total log oscillation is at most
\(\frac12\int_0^{B_k}\int_{A_{k+1}}^\infty(y-t)^{-2}\,dy\,dt\le\frac12\log((k+1)/.04)\) when \(k<n\), and zero for this factor when \(k=n\). This proves the density bound. On the prefix the reference comparison with the .96 grid gives variance proxy \(1.2k\) for \(S_k\) by (E6). Therefore
\[
           \mathbb P_{\rm inv}(|S_k|\ge z)\le100(k+1)e^{-z^2/(2.4k)}.
\]

Let \(T_2=\sum_i(a_i^2+b_i^2-2\mu_i^2)\). By expanding the scaled squares at \(i\),
\[
          |T_2|\le 4\max_k |S_k|/n+2/n .
\]
Indeed the linear contributions sum to \(2(n S_n-\sum_{k<n}S_k)\), and the absolute remainder is at most \(2n\), before division by \(n^2\). Along every trajectory we have
\(|q'|\le53n,\ |T_2'|\le107n\). In fact in (3) of NOTES.md each product is bounded by \(n/.04\) by the enclosing-interval argument there, with factors at distance \(d\) at most \(\sqrt{d/(d-.96)}\) and the factors for \(d>1\) bounded by \(\sqrt{d/(d-1)}\). Multiply by \(2\sqrt{b_n}\) and use \(\sum (b_i-a_i)<1\) in the derivatives.

Take \(\lceil Pn^2\rceil\) equally spaced samples of the periodic trajectory. By invariance, the probability that any prefix at any sample has \(|S_k|\ge 2n\delta\) is at most
\[
              400(12\cdot10^6)n^5 \exp(-20.25\cdot 2T/1.2)<e^{-100}.
\]
Indeed \(n\le21Te^{2L}/4\), \(\log n\le2.7L\) for \(L\ge8\). Outside this failure event the sample bounds are \(|q|\le2\delta,\ |T_2|\le8\delta+2/n\). The derivative bounds give everywhere \(|q|\le2.1\delta,\ |T_2|\le8.1\delta\), since \(n\delta>2000\). Thus \(|q''|\le20\delta\) by (T10) and \(\delta\le2e^{-8}\).

## 6. Final sampling and limiting coefficient [proved]

Use a second grid of \(\lceil500P\rceil\) equally spaced points. By (D8), the chance of exceeding \(u=.3333\delta\) in absolute value anywhere on this grid is at most
\[
  2000(12\cdot10^6)\frac{21T}4\sqrt{11(1+21\sqrt{21T})}\,
                                 \exp(2L-2.0117 T) <e^{-5}.
\]
Here \(20.25\cdot .3333^2/(2\cdot .5591)>2.0117\).
For the last inequality replace \(1+21\sqrt{21T}\) by \((1+21\sqrt{21})\sqrt T\). In the log, maximize \(1.25\log T-.0117T\) at \(1.25/.0117\) for the \(L+20\) choice, and at 4000 for the \(L\) choice, retaining \(2(L-T)\). The resulting bounds are below \(-6,-7\), respectively.

Both grids can therefore pass. At an extremum Taylor's estimate gives
\[
                  \|q\|_\infty\le(.3333+20/(8\cdot500^2))\delta
                                \le\delta\Lambda/3 .
\]
Equation (D3) gives (D1) as \(n\le20.251 T/\delta^2\) and
\(.58794/((1+2e^{-8})20.251)>.029\).

Finally, fix any \(0<\sigma\le10^{-5}\) and \(A>36 V_\sigma\), set \(n=\lceil A L/\delta^2\rceil\), \(P=120 n/\sigma\). As \(\delta\downarrow0\), (D4) gives \(4J/(\pi n)\le V_\sigma+o(1)\). The coarse grid still succeeds with probability tending to one by the same estimates, since \(A>20\) (use (D5)'s integral with \(\sin t\le t\) and the next correction, or the lower estimate below). In (D8) use any \(v>V_\sigma\) sufficiently close to it and \(u=b\delta\) with \(b<1/3\) close enough that \(A b^2/(2v)>2\). Use \(\lceil MP\rceil\) samples for fixed \(M\) with \(b+20/(8M^2)<1/3\). The log of the probability bound is \((2-A b^2/(2v))L+O(\log L)\), hence tends to \(-\infty\). This proves the lower limiting coefficient \((\Gamma-6\sigma)/A\). Send \(A\downarrow36V_\sigma\), then \(\sigma\downarrow0\), to get
\[
       \liminf_{\delta\downarrow0} LW_3(\delta)/\delta^2
                     \ge .588/(36V_0)>.029239 .
\]
For the coarse-grid check, \(-\log(\sin t/t)\ge t^2/6-t^4/120\) on \(0<t\le .52\) from the sine series. Using the same elementary integral as in (D5) gives \(V_\sigma\ge V_0>.558\).

## 7. Checks and dependencies

**Numerical.** See `scripts/ramp.py` and `scripts/ramp.out`. The tests include a search over \((\alpha,\beta)\), the scaled polynomial and its analogue with a pole, principal-value quadrature and (D6), the tilted moments, the energy cost of splitting into blocks, the change of measure on prefixes, derivatives, closing the flow, enumeration of triple sums and the scalar constants. The largest tested principal-value discrepancy for the pole was below \(6\cdot10^{-11}\). These tests use floating point. An initial plan to apply the influence bound from ENERGY.md §6 here fails at width .96. Sections 3 and 5 avoid it entirely.

**Sources [proved as used].** The earlier arguments needed are identified above. The pole computation and the block and prefix comparisons are derived here. No further published theorem is used.

**Limitation [heuristic].** Linear growth of the band lengths is convenient because the threefold constraint involves their sum. The numerical search only optimizes that two-parameter family and does not establish optimality even in that family.
