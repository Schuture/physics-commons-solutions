# A linear period by moving the band edges

**Summary [proved].** The energy grid in NOTES.md can be realized by an exact periodic finite-gap trajectory with each gap endpoint displaced by at most \(0.005/n\), at any specified period \(P\ge 2\cdot10^7 n\). I prove this by constructing a uniformly bounded right inverse for the derivative of the frequency map. As a consequence, taking \(L=\log(2/\delta)\), \(n=\lceil2\cdot10^4 L/\delta^2\rceil\), \(P=2\cdot10^7n\), one obtains \(W_3(\delta)\ge 7.9\cdot10^{-6}\delta^2/L\) for \(0<\delta\le1/2\) and a cubic cell with side between \(P/10\) and \(P/4\) wavelengths. The linear-period lemma is independent of the concentration step.

## 1. Period map and first variation [proved]

Throughout this note \(h=1/n\), \(n\ge1\). Allow endpoints in the closed box
\[
 |a_i-(i-3/4)h|\le.005h,\qquad |b_i-ih|\le.005h
 \qquad(1\le i\le n).                                                     \tag{P1}
\]
Write \(I_i=[a_i,b_i]\), \(g_i=b_i-a_i\), \(s_i=(-1)^{n-i}\) and
\(R(z)=z\prod_i(z-a_i)(z-b_i)\). Thus \(.74h\le g_i\le.76h\); consecutive gaps are separated by at least \(.24h\), and \(a_1\ge.245h\).
All the identities of NOTES.md §§2–3 through the exact frequency formula hold with \(rh\) replaced by \(g_i\) in each coordinate. In particular
\(\mu_i=(a_i+b_i+g_i\cos\phi_i)/2\), \(W=-\sum_i g_i\cos\phi_i\).

For polynomials \(p\) put
\[
 L_i(p)=\frac{s_i}{\pi}\int_{a_i}^{b_i}\frac{p(t)}{\sqrt{-R(t)}}\,dt.
\]
This is the angular average of \(s_i p(\mu_i)/w_i(\mu_i)\), by substitution. On degree \(<n\) the \(L_i\) are independent by the determinant argument of NOTES.md §3. Write \([z^k]p\) for a coefficient. The vector of angular frequencies \(\omega\) satisfies
\[
 {\cal L}(p):=\sum_i\omega_i L_i(p)=2[z^{n-1}]p,\qquad \deg p<n.              \tag{P2}
\]
Let \(C\) be the unique monic polynomial of degree \(n\) such that \(L_i(C)=0\) for every \(i\). It has one simple root \(\zeta_i\) in each open gap by sign change. Everything here is smooth as a function of the edges as long as gaps are disjoint and to the right of zero. This follows from the angular integral, invertibility, and simplicity of the roots.

**First variation.** For any variation of the edges \(e\in\{a_i,b_i\}\),
\[
 \sum_i \dot\omega_i L_i(p)
    =\sum_e\frac{C(e)p(e)}{R'(e)}\dot e
             \qquad(\deg p<n).                                             \tag{P3}
\]
Here is a derivation which handles the moving square-root singularities. Take the branch of \(\sqrt R\) with cuts the \(I_i\) and the negative real axis, positive to the right of \(b_n\). The upper boundary on \(I_i\) is \(i_{\mathbb C}s_i\sqrt{-R}\), with \(i_{\mathbb C}\) the imaginary unit. Thus \(L_i\) equals \(1/(2\pi i_{\mathbb C})\) times the counterclockwise integral of \(p(z)/\sqrt{R(z)}\) on a small loop enclosing that cut. All such loops may be fixed under small variations. Use the same contour definition in \({\cal L}\) for integrands meromorphic inside the loops, and let \(U(t)={\cal L}(1/(z-t))\) when \(t\) is strictly inside one loop. It is holomorphic throughout that interior, even at cut endpoints. Differentiating \(L_i(p)\) with respect to one edge inserts \(1/(2(z-e))\) in the contour integral. In the weighted sum with coefficients \(\omega_i\) the polynomial \((p(z)-p(e))/(z-e)\) drops out by (P2), leaving \(p(e)U(e)/2\).

To compute \(U(e)\), integrate the derivative in \(z\) of \(\sqrt{R(z)}/(z-t)\) on the same loops. Division gives
\[
 R(t)U'(t)+\tfrac12 R'(t)U(t)=J(t),
\]
\[
 J(t)={\cal L}\left(
 \frac{R'(z)-R'(t)}{2(z-t)}
 -\frac{R(z)-R(t)-R'(t)(z-t)}{(z-t)^2}
 \right).
\]
This polynomial has degree \(n\) and leading coefficient \(-1\). The expression inside has total degree \(2n-1\), powers of \(z\) below \(n-1\) are annihilated, and the coefficient of \(z^{n-1}t^n\) from \(z^{2n+1}\) is \((2n+1)/2-(n+1)=-1/2\). On a smaller loop around each cut the quotient \(J/\sqrt R\) is the derivative of \(U\sqrt R\), so \(L_i(J)=0\) by shrinking the original contour for the polynomial \(J\). This gives \(J=-C\), whence \(U(e)=-2C(e)/R'(e)\). Differentiation of (P2) with \(p\) fixed now proves (P3).

## 2. Uniform estimates on the normalizing polynomial [proved]

Use the positive functions on \(I_i\)
\[
 G_i(t)=\frac{1}{\sqrt t}\prod_{j\ne i}
  \frac{|t-\zeta_j|}{\sqrt{(t-a_j)(t-b_j)}}.
\]
The two bounds needed are
\[
 \boxed{\quad G_i(t)\le600\sqrt{n/i},\qquad
 K_e:=\frac{C(e)^2}{|R'(e)|}\ge .18/i\quad(e=a_i,b_i).\quad}                \tag{P4}
\]

**Local variation of the product.** For \(x<y\) in \(I_i\), each factor in the product has log derivative bounded in absolute value by
\(\frac12\int_{a_j}^{b_j}(t-s)^{-2}ds\), since \(1/(t-\zeta_j)\) lies between the two endpoint values. The term \(t^{-1/2}\) has absolute log derivative \(\frac12\int_{-\infty}^0(t-s)^{-2}ds\). By disjointness all the integrals together are bounded by the integral over \(s\le a_i-.24h\) and \(s\ge b_i+.24h\). Integrating in \(t\) from \(x\) to \(y\) gives
\[
 \max_{I_i}G_i/\min_{I_i}G_i\le 1+g_i/(.24h)\le25/6.                       \tag{P5}
\]

**Auxiliary harmonic function.** Work in the upper half-plane of a momentum variable \(p\). Define an analytic function \(k\) by
\[
 k'(p)=\frac{C(p^2)}{\prod_i\sqrt{(p^2-a_i)(p^2-b_i)}},\qquad
 k(p)=p+O(1/p)\quad (|p|\to\infty).
\]
Each square root is the function of \(z=p^2\) cut on \(I_i\) and asymptotic to \(z\). The normalization is possible since \(k'=1+O(1/p^2)\) at infinity. The square-root singularities of the derivative are integrable, so \(k\) is continuous up to the line. It satisfies \(k(-\overline p)=-\overline{k(p)}\) by symmetry and normalization.

Write \(A_i=\sqrt{a_i}\), \(B_i=\sqrt{b_i}\), \(J_i=[A_i,B_i]\), and \(v(t)=\operatorname{Im}k(t+i_{\mathbb C}0)\). This is even and zero outside the \(J_i\) and their negatives. Indeed \(k'\) is real between these intervals, and across \(J_i\) the imaginary part returns to zero since \(L_i(C)=0\). More explicitly,
\[
 \frac{d}{dt}v(\sqrt t)=-\frac{(t-\zeta_i)G_i(t)}{2\sqrt{(t-a_i)(b_i-t)}}
              \quad(a_i<t<b_i).
\]
Thus \(v\) is nonnegative, and on \(J_i\) it has maximum \(v_i=v(\sqrt{\zeta_i})\). The real part of \(k'\) is zero there in the interior.

For use at these intervals, \(\operatorname{Im}k(x+i_{\mathbb C}y)\) is \(y\) plus the upper half-plane Poisson integral of \(v\). This follows as in SEPARABLE.md §1.1, or by the maximum principle on large half-disks since \(v\) has compact support and \(k-p\) decays. At an interior point \(p\) of a \(J_i\) with \(v'(p)=0\), the zero normal derivative gives
\[
 \pi=\int_{\mathbb R}\frac{v(p)-v(s)}{(p-s)^2}\,ds .                       \tag{P6}
\]
To justify it, subtract the boundary value, divide by \(y\), and pass to the limit. The numerator is \(O((p-s)^2)\) at \(p\). The same identity holds on a single interval \(J_i\) for \(v_0(p)=\sqrt{(p-A_i)(B_i-p)}\) on it and zero elsewhere, from the imaginary part of \(\sqrt{(p-A_i)(p-B_i)}\) asymptotic to \(p\) up to a real constant. In particular
\[
 v\ge v_0 .
\]
In fact a negative minimum of \(v-v_0\) would be in the interior of \(J_i\). There its derivative vanishes, and the integral in (P6) applied to the difference must be zero by the equation for the difference, whereas it is strictly negative. The argument uses stationarity only of the difference at that point. As \(t\downarrow a_i\) inside the gap, \(v(\sqrt t)/\sqrt{t-a_i}\) tends to \((\zeta_i-a_i)G_i(a_i)/\sqrt{g_i}=\sqrt{K_{a_i}}\). The analogous limit at \(b_i\) is \(\sqrt{K_{b_i}}\). Comparison with \(v_0\) gives
\[
 K_e\ge\frac{B_i-A_i}{2\sqrt e}\ge \frac{g_i}{4b_i}\ge .18/i .            \tag{P7}
\]

**Weighted maximum for the upper bound.** Let
\[
 l_i=(ni)^{-1/2},\qquad \beta_i=\sqrt{n/\max(i,100)}.
\]
Then \(B_i-A_i\le .52l_i\) by (P1), and on each side of \(J_i\) there is an adjacent interval of length \(.11l_i\) where \(v=0\). For instance the right spacing is at least \(.24l_i/(\sqrt{1.255}+\sqrt{1.005})\), and at the first left end \(A_1\ge\sqrt{.245h}\).

Choose \(i\) maximizing \(v_i/\beta_i\), and take \(p=\sqrt{\zeta_i}\) in (P6). The two adjacent intervals contribute at least
\[
 \frac{v_i}{l_i}\frac{2\cdot.11}{.26(.26+.11)}>2.28\,v_i/l_i .
\]
Here the integral of the inverse square over length \(u\) at distance \(d\) is \(u/(d(d+u))\), convex in \(d>0\). The only possible negative contributions are from \(J_j,-J_j\) with \(j<i\), and only when \(i>100\). For \(d=i-j\), the integral of \((p-s)^{-2}\) over both is at most
\[
 \frac{4.3\sqrt{i/j}}{l_i(d-.76)(d-.01)}.
\]
Indeed the negative interval costs at most the positive one, and the latter integral equals \((B_j-A_j)/((p-A_j)(p-B_j))\). Use \(p-B_j\ge(d-.76)l_i/2.01\), \(p-A_j\ge(d-.01)l_i/2.01\) by rationalizing the differences. Also \(v_j\le v_i\beta_j/\beta_i\) and
\(\sqrt{i/j}(\beta_j/\beta_i-1)\le d/j\).
For \(i>100\),
\[
 \sum_{j<i}\frac{d}{j(d-.76)(d-.01)}
 \le 1.63\,\frac{2(1+\log i)}{i}+\frac{2.58}{i-1}<.215 .                \tag{P8}
\]
Indeed \(d^2/((d-.76)(d-.01))\) is at most 4.21 for \(d=1\) and 1.63 for \(d\ge2\), and \(\sum_{j<i}1/(jd)=2\sum_{j<i}j^{-1}/i\). Thus (P6) gives \(\pi\ge(2.28-.93)v_i/l_i\), so \(v_i\le2.5l_i\) at this maximizing index. As \(1\le l_i/(h\beta_i)\le10\), it follows that \(v_j\le25l_j\) at every index.

Finally integration of the expression for \(d v(\sqrt t)/dt\) on the two sides of its maximum gives
\[
 v_i=\frac14\int_{a_i}^{b_i}
 \frac{|t-\zeta_i|G_i(t)}{\sqrt{(t-a_i)(b_i-t)}}dt
 \ge \frac{g_i}{4}\min_{I_i}G_i .
\]
The integral omitting \(G_i\) is minimized by symmetry and convexity at the midpoint and equals \(g_i\) there. Now (P5) and \(v_i\le25l_i\) give the first part of (P4).

## 3. A positive right inverse and exact closing [proved]

Let \(p_j(z)=C(z)/(z-\zeta_j)\), a basis of degree \(<n\), and define two matrices with row \(j\), column \(i\),
\[
 B_{ji}=L_i(p_j),\qquad
 M_{ji}=\frac1{b_i-\zeta_j}-\frac1{a_i-\zeta_j}.
\]
In (P3) we may use \(p_j\) at the current point, holding it fixed when taking the differential. Prescribe endpoint velocities by
\[
 \dot a_i=D_i/K_{a_i},\qquad \dot b_i=D_i/K_{b_i}.
\]
Since \(R'(a_i)<0<R'(b_i)\), equation (P3) becomes \(B\dot\omega=MD\). The matrix \(B\) is invertible by (P2)'s independence argument. We prove that \(M\) is invertible with
\[
 M^{-1}B\ge0\ {\rm entrywise},\qquad
 |(M^{-1}B u)_i|\le3400 h\beta_i\|u\|_\infty .                            \tag{P9}
\]

First \(M_{ii}>0\) and \(M_{ji}<0\) off the diagonal. The row sum in row \(j\) is the integral of \((t-\zeta_j)^{-2}\) over the complement of all gaps in \(\mathbb R\), since \(M_{jj}\) integrates over the complement of its own gap and each other term removes one gap. The two adjacent portions each of length \(.24h\) therefore give at least \(2\cdot.24/(.38(.38+.24)h)>2/h\). Thus \(M\) is invertible with nonnegative inverse. In fact if a real vector has a negative minimum, the corresponding entry of its image is strictly negative. Moreover
\[
 (M\beta)_j\ge 1.8\beta_j/h .
\]
To check this, only columns \(i<j\) with \(j>100\) can cost anything compared to the unweighted row estimate. For \(d=j-i\) these have
\[
 |M_{ji}|\le\frac{.76}{h(d-.76)(d-.01)},\qquad \beta_i/\beta_j-1\le d/i.
\]
The denominators follow from \(\zeta_j\ge a_j\). Apply (P8) with the index names exchanged.

Next \(B_{ii}\) is the arcsine average of \(G_i(t)\) on \(I_i\), so \(0<B_{ii}\le600\sqrt{n/i}\le6000\beta_i\). With respect to the probability measure given by this weighted average, normalized by \(B_{ii}\), the mean of \(t\) is \(\zeta_i\) by \(L_i(C)=0\). For \(j\ne i\), the ratio \(B_{ji}/B_{ii}\) is the average of
\(f(t)=(t-\zeta_i)/(t-\zeta_j)\). This function is concave on \(I_i\), as follows by differentiating twice and using \(\zeta_j\notin I_i\). The tangent and chord at the mean (the latter joining the two endpoint values) give
\[
 0\ge B_{ji}/B_{ii}\ge
 -\frac{(\zeta_i-a_i)(b_i-\zeta_i)}
       {(a_i-\zeta_j)(b_i-\zeta_j)}
 =M_{ji}/M_{ii}.
\]
Together the columns give \(B\ge M\operatorname{diag}(B_{ii}/M_{ii})\) entrywise. Multiplication by \(M^{-1}\) proves the positivity in (P9). If \({\bf 1}\) is the all-ones vector, \(B{\bf 1}\le6000\beta\). Thus
\(M^{-1}B{\bf 1}\le(6000/1.8)h\beta\), giving (P9).

Starting from the unperturbed grid, let \(u\) be the difference between the componentwise nearest multiple of \(2\pi/P\) and the initial \(\omega\). Along the endpoint ODE above take \(D=M^{-1}Bu\) at the **current** edges. Then \(\dot\omega=u\) identically. Within (P1) the smooth ODE satisfies
\[
 \max_i\max(|\dot a_i|,|\dot b_i|)
 \le(3400/.18)\max_i(hi\beta_i)\|u\|_\infty
 \le19000\pi/P<.005h
\]
for \(P\ge2\cdot10^7 n\), by (P7), (P9) and \(hi\beta_i\le1\). Thus the solution cannot reach the boundary by time one and extends there by compactness. At time one the vector \(\omega\) has every component in \((2\pi/P)\mathbb Z\). By the torus diffeomorphism in NOTES.md §3 this gives a \(P\)-periodic exact trajectory for every choice of initial phase. This proves the period assertion.

## 4. Improved scalar bound [proved]

Take \(n,P\) as in the summary of this note. We have \(n\ge10^5\) and \(\log n\le9L\), by \(n\le20001L/\delta^2\) and \(\log(20001/4)+\log L\le7L\) for \(L\ge\log4\). For the adjusted edges, the dependence argument of NOTES.md §4 applies with \(r\) replaced in the cross ratio by \(.76\), since each gap lies in the concentric expanded nominal gap of that width in units of \(h\). The row and column sums are still at most
\[
 \tfrac12\big(-\log(1-.76^2)+\tfrac23\, .76^2/(1-.76^2/4)\big)<2/3 .
\]
Thus the conditional range is at most \(4.56/n\), giving a tail \(2\exp(-2nt^2/4.56^2)\). The speed in physical space is bounded by \(\max|\Psi_i|\le 8.4n\). Indeed in the product estimate of NOTES.md §3, enclosing the two gaps by the expanded nominal intervals gives factors at most \(\sqrt{d/(d-.76)}\): the first factor on each side now gives \(1/\sqrt{.24}\), and \(\mu_i\le1.005\). Hence \(|dW/dx|\le7n\).

Write \(q(x)\) for the potential on a trajectory, \(m\) for the uniform linear-coordinate mean of \(W\). On the period circle use a grid of step \(1/n^2\) and the tail bound with \(t=7.5\sqrt{\log n/n}\). Failure probability is at most
\(4\cdot10^7 n^{3-2(7.5)^2/4.56^2}<1\).
Choose a successful trajectory. Then
\[
 \|q-m\|_\infty\le B_*:=7.5\sqrt{\log n/n}+7h\le.16\delta .
\]
Here \(7.5\sqrt{9/20000}+7/(40000\log4)<.16\).
On every trajectory the spectral bottom is zero by (4) of NOTES.md, using a cutoff of the positive bounded solution bounded away from zero. Thus the spatial average is nonnegative by testing on approximate constants. Averaging that assertion over the initial linear phase, which is translated by the flow, gives \(m\ge0\). For the chosen trajectory \(m\le B_*\), again by the bottom and comparison with a constant.

The adjusted spectral set is within \(h/200\) of the original allowed set \(S\) on the side needed in (2). This holds since the interior core \((a_i^{\rm original}+.005h,b_i^{\rm original}-.005h)\) of every original gap remains excluded. Put
\[
 \lambda_* =1-h/8-3m,\qquad
 \rho(x)=1-\frac{\sum_{j=1}^3(q(x_j)-m)}{\lambda_*}.
\]
Then \(3/4<\lambda_*\le1-h/8\) and \(\|\rho-1\|_\infty\le3B_*/\lambda_*\le2\delta/3\).
We have
\[
 -\Delta-\lambda_*\rho=-\Delta+\sum_{j=1}^3q(x_j)-(1-h/8).
\]
The tensor-sum exclusion and inverse estimate of NOTES.md §6 apply unchanged. The scalar gap contains \((\lambda_*-0.08h,\lambda_*+0.08h)\), giving relative width at least \(0.16/n\ge7.9\cdot10^{-6}\delta^2/L\). Applying the endpoint test there with \(e=\lambda_*/2,5\lambda_*/2\) puts the physical midpoint in \([5\lambda_*/8,19\lambda_*/8]\). The side in midpoint wavelengths is therefore in \([P/10,P/4]\), as claimed.

## 5. Audit

**Sources [proved as used].** The finite-gap and spectral inputs are proved or cited in NOTES.md. The first variation, product estimate and period adjustment are derived here, using elementary contour integration, harmonic functions, finite-dimensional linear algebra and ODE calculus. In particular no surjectivity or regularity theorem for a period map is required.

**Numerical.** Run the scripts period_tuning.py and tuning_checks.py in the scripts subdirectory from submission using Python 3 and one BLAS thread. Outputs are in the matching .out files. The former implements (P2) in a nodal polynomial basis, checks (P3) by differences (relative errors below \(2.4\cdot10^{-9}\) in the tested directions), tests (P9), and numerically integrates the endpoint ODE for much shorter periods than used in the proof. The latter tests (P4)–(P9), including the comparison on momentum intervals, on randomly perturbed and alternating extremal grids of up to 224 gaps, and tests final constants. The estimate using concentric enclosing gaps matters. Using both their maximal widths and independently shortened center distances would give the cruder 0.6754 in that output, insufficient for the quoted conditional range. The actual bound using the enclosing intervals is below 0.656.

**Limitations [heuristic].** The linear-period argument introduces more algebra than rounding the velocities, notably the differentiation at moving cut endpoints. It uses no differentiation of an improper integral at a moving limit. The period constant is deliberately conservative. The numerics do not establish uniform tuning at a smaller period. Concentration plus a maximum over a period still costs a logarithm.
