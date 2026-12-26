# An obstruction for all additively separable scalar media

**Summary [proved].** For an admissible medium in three dimensions of the form
\(V(x)=v_1(x_1)+v_2(x_2)+v_3(x_3)\) in any orthonormal frame, with real bounded measurable one-dimensional periodic summands of arbitrary periods, every relative gap width \(b\) satisfies
\[
 \boxed{\quad b\le \frac{\pi\sqrt{21}}{8(1-\delta)^2}\,\delta^2.\quad}     \tag{S1}
\]
In particular this entire class cannot attain a uniform lower bound \(c\delta^p\) with \(c>0,\ p<2\). This includes the media in the lower bound. The proof integrates the distance to a one-dimensional spectrum over energy. It does not constrain general nonseparable media.

## 1. Integrated distance estimate [proved]

Let \(q\) be real and periodic of period \(\ell\), with \(0\le q\le w\). Put
\(H=-\partial^2+q\) in \(L^2(\mathbb R)\) and \(d(t)=\operatorname{dist}(t,\sigma(H))\). We prove
\[
 \int_w^\infty d(t)\,dt\le \frac{\pi\sqrt{21}}{16} w^2 .                  \tag{S2}
\]
The case \(w=0\) is immediate. All the following arguments allow bounded measurable coefficients. The first-order integral equations for solutions and their derivatives have convergent successive approximations on compact intervals, by the exponential series estimate for the iterated integrals.

For the equation \(-f''+qf=k^2 f\) write \(M(k)\) for the transfer matrix over a period on \((f,f')\). It is entire in \(k\) by the same locally uniform series and has determinant 1 by constancy of the Wronskian. Define
\[
 \gamma(k)=\ell^{-1}\log\max\{|z|:\ z\text{ an eigenvalue of }M(k)\}.
\]
This is nonnegative and continuous, and for real \(k\) it is even. It is harmonic for \(\operatorname{Im} k>0\). Indeed, a multiplier of modulus 1 gives a nonzero solution with \((f,f')(x+\ell)=z(f,f')(x)\). Pairing with \(f\) over a period would imply \(k^2\) real and nonnegative, which is excluded. Thus in the open upper half-plane the larger-modulus multiplier is a simple, locally holomorphic nonzero root.

For \(k\ne0\) in the closed upper half-plane,
\[
 0\le\gamma(k)\le \operatorname{Im}k+\frac{w}{2|k|}.                        \tag{S3}
\]
In the variables \((f,f'/k)\) the coefficient matrix is \(k\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\) plus a single lower left entry \(q/k\). The largest eigenvalue of the Hermitian part is at most the right side of (S3), by bounding each term. Integrate the derivative of the squared norm on a multiplier solution.

### 1.1 An elementary moment bound [proved]

With \(\overline{u}\) denoting a period average, for sufficiently large real \(R\) there is a real periodic function \(f_R\) satisfying
\[
 f_R'=q-2R f_R-f_R^2,\qquad \|f_R\|_\infty\le w/(2R).
\]
Indeed the map \(f\mapsto \int_0^\infty e^{-2Rs}(q-f^2)(x-s)\,ds\) preserves the closed ball of this radius in periodic \(L^\infty\) when \(R^2>w\), since \(0\le f^2\le w\). Its Lipschitz constant is at most \(w/(2R^2)<1\), so iteration converges. The integral yields the absolutely continuous representative and the equation. Exponentiating the integral of \(R+f_R\) gives a growing multiplier solution at \(k=iR\). Hence
\[
 \gamma(iR)=R+\overline{f_R},\qquad
 R(\gamma(iR)-R)=\tfrac12(\overline q-\overline{f_R^2}).                   \tag{S4}
\]

For clarity the needed harmonic representation is
\[
 \gamma(x+iy)=y+\frac1\pi\int_{\mathbb R}
   \frac{y\gamma(t)}{(x-t)^2+y^2}\,dt\qquad(y>0).                          \tag{S5}
\]
Indeed, the boundary function is continuous and bounded by (S3) and continuity at 0. The integral is a bounded harmonic function with that boundary data, by differentiation locally and the unit mass and concentration of the kernel divided by \(\pi\). Subtract it from \(\gamma\). The difference is zero on the line and grows at most linearly. Its odd reflection is entire harmonic. One direct justification is to solve in a disk centered on the line with the odd boundary data by the circle Poisson integral. The solution is odd and agrees in the upper half-disk by the maximum principle. Here the circle kernel in radius fraction \(s<1\) is \((1-s^2)/(1-2s\cos\theta+s^2)=1+2\sum_{j\ge1}s^j\cos(j\theta)\), with normalized angular measure. This expansion proves harmonicity, and positivity and concentration give continuous boundary values. In disks of radius \(A\) centered at 0, the order \(j\) coefficients of the reflected function in physical radius are \(O((1+A)A^{-j})\). Letting \(A\to\infty\) leaves only a linear function proportional to \(y\). Its coefficient is 1 by (S4) and boundedness of the integral. This proves (S5).

At \(x=0,y=R\), multiply (S5) after subtraction of \(R\) by \(R\). By (S4) and monotone convergence,
\[
 \frac1\pi\int_{\mathbb R}\gamma(t)\,dt=\overline q/2 .
\]
Subtract the identity at finite \(R\) from this limit and multiply by \(R^2\). This gives
\[
 \frac1\pi\int_{\mathbb R} \frac{R^2t^2}{R^2+t^2}\gamma(t)\,dt
   =\tfrac12R^2\overline{f_R^2}\le w^2/8.
\]
Another monotone limit proves
\[
 \int_{\mathbb R}t^2\gamma(t)\,dt\le \pi w^2/8.                            \tag{S6}
\]

### 1.2 From multiplier growth to distance [proved]

Fix real \(t\ge w\), \(g=\gamma(\sqrt t)\). When \(g=0\), a solution with unit modulus multiplier gives \(d(t)=0\) by cutting it off on expanding intervals. In detail, its function and derivative have periodic squared magnitudes with positive mean for the function. A smooth scale-\(A\) cutoff equal to one on \([-A,A]\) and zero outside \([-2A,2A]\) thus gives a norm \(\gtrsim\sqrt A\) and an error \(O(A^{-1/2})\).

When \(g>0\) the real monodromy matrix has a real multiplier \(\pm e^{-g\ell}\). Take a real corresponding solution \(f\) and set \(u=e^{gx}f\), periodic or antiperiodic. Then
\[
 (H-t)u=g^2u-2g u',\qquad
 \|u'\|_{\rm per}^2\le(t+g^2)\|u\|_{\rm per}^2 ,
\]
by integration against \(u\) over one period and \(q\ge0\). The cross term between \(u\) and \(u'\) vanishes. Consequently
\[
 d(t)\le g\sqrt{4t+5g^2}\le (\sqrt{21}/2)\sqrt t\, g .                      \tag{S7}
\]
For the first inequality the period residual ratio bounds the distance on the line. To verify this, cut off as above. The commutator terms divided by the norm vanish, and the squared norms of cutoff times \(u\) and cutoff times its residual, divided by \(A\), tend to their respective period means of squares times the same cutoff integral, by summing over periods. Apply the spectral residual bound. For the second inequality use (S3) and \(w\le t\). Finally,
\[
 \int_0^\infty \sqrt t\,\gamma(\sqrt t)\,dt
   =\int_{\mathbb R}k^2\gamma(k)\,dk.
\]
This and (S6) prove (S2).

## 2. Applying the estimate to a relative gap [proved]

Dilate so that the gap has center 1, preserving separability and its relative width \(b\). Put \(\rho=1+\delta V\). Then
\[
 K=-\Delta-\rho=\rho^{1/2}(T-1)\rho^{1/2},\qquad
 \operatorname{dist}(0,\sigma(K))\ge(1-\delta)b/2=:G .                    \tag{S8}
\]
Indeed \(\|(T-1)^{-1}\|=2/b\), and multiplying that inverse on either side by \(\rho^{-1/2}\) gives the inverse of \(K\). For merely measurable weights take \(T=\rho^{-1/2}(-\Delta)\rho^{-1/2}\) with domain \(\{u:\rho^{-1/2}u\in H^2\}\). It is self-adjoint since the bounded outer factor is invertible, as is seen directly by the adjoint definition. This domain makes the factorization valid.

Define \(m_j=\operatorname{ess\,sup}v_j\), \(q_j=\delta(m_j-v_j)\),
\(w_j=\operatorname{ess\,sup} q_j\), and \(E=1+\delta\sum_j m_j\). Since the coordinates are independent, the supremum and infimum of the sum are the sums of the corresponding essential extrema. Thus
\[
 \sum_j w_j\le2\delta,\qquad E-\sum_jw_j\ge1-\delta.
\]
Reorder so \(w_1\le w_2\le w_3\). Then \(w_1^2+w_2^2\le\delta^2\). Indeed \(w_1+2w_2\le2\delta\), and \(w_1^2+(\delta-w_1/2)^2\) has maximum \(\delta^2\) on \([0,2\delta/3]\).

Let \(H_j=-\partial^2+q_j\), \(d_j(t)=\operatorname{dist}(t,\sigma(H_j))\).
Every sum of spectral points from the three operators minus \(E\) lies in \(\sigma(K)\), by taking products of unit approximate eigenvectors. Take \(s_3=\inf\sigma(H_3)\in[0,w_3]\) and \(F=E-s_3\). For every \(t\),
\[
 d_1(t)+d_2(F-t)\ge G,
\]
since choosing nearest spectral points in both coordinates would otherwise contradict (S8). The interval \([w_1,F-w_2]\) has length at least \(1-\delta\). Integrating over it and applying (S2) gives
\[
 (1-\delta)G\le\frac{\pi\sqrt{21}}{16}(w_1^2+w_2^2)
              \le\frac{\pi\sqrt{21}}{16}\delta^2.
\]
Substitution of \(G\) proves (S1).

## Checks and sources

**Numerical.** The script `scripts/separable_checks.py` and output `scripts/separable_checks.out` test (S2)–(S7) for three layered examples, by direct transfer matrices, an independent Riccati solution and numerical integration up to a finite frequency cutoff. In the sampled gaps the maximum ratio in the last bound of (S7) was below 0.873. The final distance and square-sum inequalities were tested in 1000 finite sum models. These checks do not certify the inequalities.

**Dependencies [proved as used].** I used the elementary exponentially weighted multiplier idea of attempt-B, Appendix A.1 Lemma R. The residual computation here is given in full with a squared-norm refinement. The moment argument is included to avoid assuming any periodic trace identity. The spectral inputs are exactly the ones listed in NOTES.md, in particular K. Pankrashkin, [Spectral theory of differential operators (2022)](https://uol.de/f/5/inst/mathe/personen/konstantin.pankrashkin/spec22/spectral-2022-lectures.pdf), Theorems 3.8 and 4.14, Proposition 3.16 and Corollary 3.17. Basic one-variable complex and harmonic function calculus is used in §1.

## 3. A necessary length for every axis [proved]

For the same additive class, any gap at all requires **each** one-dimensional period to be at least
\[
                       10^{-3}\delta^{-2}
\]
midpoint wavelengths when \(0<\delta\le1/40\). This applies even to a gap much narrower than the one in NOTES.md. The linear-period construction of PERIOD.md thus has the necessary power of \(\delta\) up to a logarithm. A constant summand, which would admit arbitrarily small periods, is also ruled out in this range.

Work in the same units with midpoint 1. Fix any index \(i\) and denote the others \(j,k\); no ordering of widths is needed. Write
\[
 A=\pi\sqrt{21}/16,\qquad a=(1-\delta)/2,\qquad I=[w_i,w_i+a].
\]
For any \(x\in I\), let \(F=E-x\). Then \(F-w_j-w_k\ge a\). The triangle inequality and the integration argument in §2 give
\[
 \operatorname{dist}(F,\sigma(H_j)+\sigma(H_k))
      \le A(w_j^2+w_k^2)/a\le4A\delta^2/a=:D .
\]
Thus no interval in \(I\cap\sigma(H_i)\) can have length greater than \(2D\). Otherwise use its midpoint as \(x\), and a sum of spectral points within strictly less than half its length of \(F\). Subtracting that sum from \(E\) gives a point of the interval, contradicting (S8).

We give the band count explicitly. If \(\ell\) is the period of this axis, the number \(N\) of intervals in \(I\setminus\sigma(H_i)\) is at most
\[
                            1+(1+w_i)\ell/\pi.
\]
Use the real transfer matrix on \((u,u')\) over \(\ell\). Modulus-one multipliers give spectrum by §1.2, and hyperbolic transfer gives the resolvent by the Green kernel proof in [example/CERTIFICATE.md](example/CERTIFICATE.md), §2. These arguments work for bounded measurable summands. On hyperbolic intervals assign the integer \(m\) for which the lifted angle has a direction advancing by \(m\pi\). Its uniqueness and the fact that two hyperbolic energies with the same \(m\) have only hyperbolic energies between them are proved there directly from the positive energy derivative of the angle. The derivative proof is unchanged for measurable potentials by differentiating the integral equation. Therefore different intervals require different integers. For \(t\in I\subset[0,1]\) the angle differential equation at energy \(t\) is
\(\theta'=\cos^2\theta+(t-q_i)\sin^2\theta\), so \(-w_i\ell\le m\pi\le\ell\), yielding the stated count.

Each gap piece of length \(l\) contributes at least \(l^2/4\) to the integral of \(d_i\) over \(I\), even if truncated, since distance to the spectrum is bounded below by the distance to its two endpoints. Cauchy-Schwarz and (S2) bound the sum of those lengths by \(2\sqrt{AN} w_i\). The remaining at most \(N+1\) intervals contribute length at most \(2D(N+1)\). It follows that
\[
 a\le4\sqrt{AN}\delta+8A\delta^2(N+1)/a.
\]
Since \(4\sqrt A/6+8A/36<1\), this implies
\[
 N+1>a^2/(36\delta^2),\qquad
 \frac{\ell}{2\pi}>
 \frac14\left(\frac{(1-\delta)^2}{144\delta^2}-2\right)
 \ge10^{-3}\delta^{-2}.
\]
Here \(w_i\le2\delta\le1\) was used in the count. The normalized length \(\ell/(2\pi)\) is the side in actual midpoint wavelengths.

**Numerical.** The script period_obstruction.py in scripts/ tests the count and area inequality with three layered examples, the energy ranges with 500 random splits, and the constants. See period_obstruction.out.
