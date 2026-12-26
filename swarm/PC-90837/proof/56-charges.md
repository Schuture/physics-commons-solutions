# LVI. A size scaling law at each fixed magnetization

**Proved.** With \(A_S=e^{\pi S}/S,\ T_S=A_S/(2S)\) as in LIII, take integer spins tending to infinity and arbitrary even \(n\ge4\). For each fixed positive integer \(m\), let \(\delta_n(m)\) be as in LV. Then
\[
\begin{array}{lll}
 n/A_S\to0
   &\Longrightarrow&
    \displaystyle\frac{n\,\delta_n(m)}{2\pi S}
                    \log\frac{A_S}{n}\longrightarrow m(m+1),\\[2mm]
 n/A_S\to x\in(0,\infty)
   &\Longrightarrow& T_S\delta_n(m)\longrightarrow h_m(x),\\
 n/A_S\to\infty
   &\Longrightarrow& T_S\delta_n(m)\longrightarrow m C_{\rm Haldane}/2 .
\end{array}                                                   \tag{LVI.1}
\]
The functions \(h_m\) are continuous and finite, \(h_1=g_1\), and \(h_m\ge m h_1>0\). The asymptotes of the functions themselves are
\[
   x\log(1/x) h_m(x)\to\pi m(m+1)\quad(x\downarrow0),
        \qquad h_m(x)\to m C_{\rm Haldane}/2\quad(x\to\infty).
\]
The finite positive width limit also has a continuous normalized partition function with a temporal spin rotation. The distinction between the **fixed-index** statement (LIII.8) and the **fixed-magnetization** statement here matters. At large widths increasingly many levels can lie below the lowest one in a given sector.

## LVI.1 Rotation of the time period

Use
\[
   Z_\theta(n,t)=\operatorname{Tr}(e^{-t H_n}e^{i\theta J_z}),\qquad
   B_\theta(n,t)=Z_\theta(n,t)/Z(n,t).
\]
The normalized coefficient of frequency \(m\) of \(B_\theta\) means the Fourier coefficient with measure \(d\theta/(2\pi)\). It is the fraction of the thermal trace in magnetization \(m\). It is nonnegative. In addition \(0\le B_\theta\le1\) pointwise, since the proof of XIII.2 works with any real angle, with the lower bound there replaced by zero. In particular on even sizes \(Z_\theta\) has a spatial moment representation of type (XII.1) and is log convex in the multiplicative sense, allowing zero values.

The comparisons of XIV hold for a time period rotated by **any** angle about the third axis, uniformly in the angle. Here are details beyond the half-turn check there. The quantum bra or ket convention can reverse the rotation. This has no effect since the trace is even by spin reversal. Horizontal phases are periodic for the transported frames, also on the real undeformed parameters of I. All lifted short products are invariant under a common proper rotation. The ambient Gram matrix in XIV.1 now acts on a real periodic third component and a real pair rotated together at the seam. In the complexification the two components of that pair have conjugate phases \(e^{\pm i\theta}\). Use the corresponding shifted frequencies throughout, or fold on the real pair with the orthogonal rotations. Ellipticity and all bounds for the finite operator polynomials are unchanged. In (XIV.1) take the three ambient determinant contributions with these three phases \(1,e^{i\theta},e^{-i\theta}\); their short diagonal entries are unchanged and a long path has end rotation of norm one. The extra normal variable stays periodic. For (IX.3) take the principal covariance with all three components of a designated site kept together. The real matrix spectral bounds are unchanged. Short local symmetries hold in the common lift and no winding term needs those symmetries. In the tile comparison the unitarity argument of XIV.2 holds for each angle. Use its representative in \([-\pi,\pi]\) for undoing the twist by a row rotation in the filling argument. Thus (XIV.3), (XIV.5) and (XIV.6) apply with the same constants and the same untwisted denominator.

We record a convenient finite-dimensional approximation for the classical row transfer at fixed width and coupling \(b\). Keep both half-row horizontal weights and replace the vertical kernel
\(\exp(b\sum q_i\cdot q'_i)\) by its Taylor polynomial of degree \(r\) in the exponent. This has finite rank and is positive semidefinite by the tensor-power formula. It has strictly positive kernel for large \(r\), bounded above and below by positive constants depending on the model, uniformly for such \(r\). It converges uniformly including under a final rotation of one end. The associated integral map on the probability space of a row acts by a symmetric matrix on the span of the finitely many features and vanishes on its orthogonal complement. Its leading unit vector \(e\) is strictly positive and unique by the absolute-value test of XII.2, applied to the integral form. Rotation invariance implies that \(e\) is invariant. Normalize its eigenvalue to one. The bounds of LIII.2 giving convergence of long powers to the leading projection uniformly in the approximation apply verbatim with row weights replaced by product area. In particular the density of the stochastic kernel dominates \((c/C)^2\) against area if \(c,C\) are lower and upper bounds on the unnormalized kernel. Eigenfunctions of nonzero eigenvalue are continuous, so the oscillation test applies, and the sum of squares is bounded by \((C/c)^2\) by integrating the squared normalized kernel.

The finite row operator commutes with simultaneous rotations. Each eigenline basis may be chosen complex so that rotations around the third axis act by integer frequencies, by diagonalizing that generator and using the \(2\pi\) period. For positive integer powers the traces with such a rotation are thus sums of eigenvalue powers times their characters \(e^{ik\theta}\). These traces are exactly the rotated integrals by finite rank and kernel composition. The ratios and Fourier coefficients converge on every fixed torus by uniform convergence of the original kernels before rescaling. The classical defect \(p^{\rm cl}(l,w)\) at width \(l\), height \(w\), bounds the log of the normalized power sum as in XII.1. In particular if \(\lambda\) is the largest eigenvalue in charge \(m\) after normalization and \(p_r\) is this defect in the finite approximation, the fraction of the trace in that charge is at least \(\lambda^w e^{-p_r}\). All occurrences of a charge bound proved using these approximations are passed to the limit on the corresponding **fixed** periods. Auxiliary long periods used to estimate \(\lambda\) need not occur in the final ratio.

## LVI.2 Short widths

The part \(\log n=O(\log S)\) is covered by LV. As in (LV.2) we may suppose \(\log n/\log S\to\infty\). Take the \(j,J,k,z,u,t,t_0,r,l,w,b\) of LIV.3–4 with \(j\) a layer index. Write \(c_m=m(m+1)/2\). We prove that the fraction of the trace in charge \(m\), at length \(n\) and time \(t\), lies between \(\exp[-(c_m+o(1))z]\) and \(\exp[-(c_m-o(1))z]\).

First consider the short ordinary model at \(l,w,b\). It has \(w/(bl)\sim z\), \(\log l=o(\sqrt b)\). The upper bound on the coefficient follows from (LIV.3)–(LIV.5) by starting the sum at spin \(m\). Indeed the dependence of the convolution on the rotation of angle \(\theta\) (including its conjugation by the first row frame) in the spin-\(s\) term has only frequencies from \(-s\) to \(s\). Its modulus is bounded by \((2s+1)^2(1+s(s+1)/(bl))^{-w/2}\). Dividing the tail starting at \(s=m\) by the \(m\)-th power factor and using the same inequality as in (LIV.4), now with \(bl+m(m+1)\), gives a bounded sum depending on \(m\). The untwisted convolution in the denominator is at least \(1/2\) uniformly for large parameters by (LIV.4). This proves the desired upper estimate by positive averaging of row shapes. The same calculation starting at 1 gives \(B_\theta^{\rm cl}=1+o(1)\) uniformly.

For the lower bound use the mean \(M_i\) of the classical row at height \(i\) as in LIV.2, and \(U_i=M_i/|M_i|\) off zero. At zero one can use the zero vector with all degree-\(m\) tests zero. This event has zero area by conditioning on one site. The estimates (LIV.8) and (LIV.9) on an arbitrarily tall auxiliary torus give
\[
     \mathbb E |U_l-U_0|^2\le(2+o(1))/b,\qquad
     \mathbb E |U_l-U_0|^4=O(b^{-2}).
\]
For the first, \(\|U_i-M_i\|_{L^2}=O((1+\log l)/b)=o(b^{-1/2})\). For the second use the order-four bound for this difference from (LIV.8) and the sub-Gaussian bound for \(M_l-M_0\). Thus
\[
              \mathbb E P_m(U_l\cdot U_0)
                     \ge 1-(c_m+o(1))/b                       \tag{LVI.2}
\]
by the derivative at 1 in LV.2 and the squared chord identity.

Use as test on a row the weight-\(m\) component of the spin-\(m\) axial vector with axis \(U_i\), multiplied by \(\sqrt{2m+1}\). The axial vector is the rotated unit weight-zero vector, independent of rotation about its axis. Choose conjugation to give the desired frequency. The mean squared modulus is one and the mean product with conjugation at the two rows is the expectation in (LVI.2). Indeed averaging the two axial vectors' outer product over common rotations gives their inner product times identity divided by \(2m+1\), as in LIV.1. In the finite rank approximation the matrix of this multiplication between transfers takes \(e\) into charge \(m\). Use an auxiliary height first so large that replacing the long return power by \(ee^*\) has error \(<b^{-3}\) for both products. Next let the approximation be sufficiently accurate at that fixed height. This is possible also for bounded measurable functions by uniform convergence of kernels. The norm of the test times \(e\) is one by rotation invariance. Consequently (LVI.2) gives
\[
                  \lambda^l\ge1-(c_m+o(1))/b .
\]
At height \(w\), the defect \(p^{\rm cl}(l,w)\) is \(O_L(\log J)=o(z)\) by (LIV.13), (LIV.11) and XII.2, using \(u\in[r,2r]\) and \(p(u,t)\le2p(u,t_0)\). The power bound in LVI.1 proves the required lower estimate.

By (LIV.13) uniformly in angle the change of the charge fraction on passage to the quantum ring at \(u,t\) is \(O(e^{-c_L k})\). To replace \(u\) by \(n\), we give the extra details needed because an absolute error of order \(1-B_\theta\) could exceed the desired coefficient. Write \(F_\theta=\log Z_\theta\) at this time. We know \(B_\theta(u,t)=1+o(1)\) uniformly. With \(\alpha=(u-n)/(u-r)\), multiplicative convexity at \(r,n,u\) and \(n,u,2u\) yields
\[
 (2-n/u)F_\theta(u)- (1-n/u)F(2u)
       \le F_\theta(n)\le(1-\alpha)F_\theta(u)+\alpha F(r).
\]
The first inequality forces positivity of \(Z_\theta(n)\) when needed, by using the multiplicative form before logs. In the untwisted log \(F\), subtract the common linear slope \(F(u)/u\). At \(r,n,2u\) the resulting absolute values are bounded by \(C q(r,t)\), by the power norm residuals of XII.1. At \(n\) the improved bound \(\alpha q(r,t)\) follows from (XIII.2)'s convexity proof and monotonicity of \(F(n)/n\). Thus
\[
        |\log B_\theta(n,t)-\log B_\theta(u,t)|
                   \le C\alpha(1+q(r,t))\le C_L e^{-c'_L k}
\]
by the size rounding in LIV.4 and \(q(r,t)\le C_L z J\log J\). For \(u=n\) this replacement is unnecessary. Since \(z=o(k)\), all these absolute errors are negligible for fixed \(m\). This proves the two-sided estimate of the fraction at \(n,t\).

Finally that fraction lies between \(e^{-t\delta_n(m)-4P}\) and \(e^{4P-(t-t_0)\delta_n(m)}\) by retaining a lowest state or damping from time \(t_0\), as at the end of LIV. Here \(P=C_L\log J=o(z)\). Therefore \(t\delta_n(m)\sim c_m z\). Formula (LIV.10) gives the first line of (LVI.1).


## LVI.3 Fixed positive scaled widths

Along the sequences of LIII.1 with both scaled coordinates in the positive quadrant, \(B_\theta(n,t)\) converges to a function \(\mathcal B_\theta(x,y)\) jointly continuous in angle and positive scaled coordinates. We give the modifications to that proof.

On each limiting grid (LIII.4) at fixed offset the numerator after removal of the volume scalar converges by the same absolute comparison as for the denominator. More precisely, (XIV.5) applies on each fixed terminal rectangle and with rotation by LVI.1. On the ordinary side use (XXXI.7) on these same periods, just as in LIII.1. Its proof uses the bulk coupling differences and the actual period estimates of A for the regular and covering differences, which hold with the rotated period as in XIV.1. The change in the integral with the volume scalar removed is bounded by \(C_{d,i,j}(|s-s'|+o_K(1))\), by the finite-volume comparison of XI.4, including powers of the scalar coupling in the exponent. Errors are uniform over real angles. No log of the rotated numerator is needed. The ordinary denominator is bounded below by the small-cap argument at fixed terminal volume. Scalars cancel in each ratio, and both classical and quantum ratios are continuous for every finite system. Hence the grid limits are continuous in angle.

Here are useful bounds to leave the grids. For scaled lengths and times in a compact positive rectangle choose even \(b\) comparable to half the smallest length, and \(u\) comparable to half the smallest time, as in LIII.1. For any fixed \(t\) in that range use
\[
           Z_\theta(n,t)\exp[-(n/b)F(b,t)]
\]
as a function of even \(n\) on the spatial interval enlarged down to \(b\) and up to twice its right endpoint. This function is nonnegative and convex by the spatial power representation, and bounded above by one by comparison with the untwisted power norm. Thus its slopes in the original interval are bounded in modulus by \(C/b\), by secants to the two exterior ends. At angle zero it is bounded below there by \(\exp[-(n/b)q(b,t)]\) using the residuals in XII.1, uniformly away from zero by LIII.1. Division gives a uniform Lipschitz bound for \(B_\theta\) in scaled length. In time multiply both traces by \(e^{t E_0(n)}\). They are bounded in modulus by \(e^{p(n,u)}\), their derivatives in \(t\) by \(e^{p(n,u)}/(t-u)\), using \(z e^{-(t-u)z}\le1/(t-u)\) for \(z\ge0\), and the denominator is at least one. This gives the other Lipschitz bound. The dense grids, interlacing and two choices \(L,3L\) in LIII.1 now give the asserted convergence and continuity, uniformly over angles on each compact rectangle.

Every fixed charge has a **positive** limiting fraction at each \(x>0,\ y>0\). Fix an interior limiting offset and integer \(i=x\lambda L^d\) at sufficiently large fixed \(d\), exactly as in LIII.2. Use the observed spins there, and replace the test at an observed spin \(V\) by the bounded continuous weight-\(m\) component of its axial vector times \(\sqrt{2m+1}\), as in LVI.2. The unrotated correlation on a two-edge path with conjugation on one test is at least \(1/2\) for sufficiently large fixed \(d\), by uniformity of a single spin and the mean edge bound from (XVIIa.2). This holds uniformly over the arbitrarily large auxiliary heights of LIII.2. In the notation there let \(B=L^{N-d}\). Use the approximation of LVI.1 and a conditional mean on the \(B\) rows as in XVIIa. The conditional mean carries charge \(m\) under simultaneous axial rotations by covariance of every observation. Its insertion \(U\) in the normalized transfer to power \(B\) has norm \(\le\sqrt{2m+1}\) by pointwise domination of kernels. In the product of two insertions, take the one on the right with charge \(m\). Replacing the long return by the leading line and then taking sufficiently accurate approximations as in LIII.2 gives
\[
              (2m+1)\lambda_m^B\ge 1/4
\]
for the largest normalized charge-\(m\) eigenvalue, since the middle \(B\)-step power acts on that charge. This argument does not require the two insertions to be adjoint operators. At the grid height \(w=jB\), with any one fixed admissible \(j\), \(p^{\rm cl}(iB,jB)\) stays bounded by the fixed-grid comparison. The last estimate of LVI.1 therefore gives a positive lower bound on the classical charge fraction independent of \(S\) at such a height. Taking the comparison limit gives positivity at that \(x\) for at least one \(y>0\).

To pass to individual energies, the ground-normalized trace in charge \(m\) converges to \(e^{r(x,y)}\) times the corresponding Fourier coefficient of \(\mathcal B_\theta(x,y)\). This is continuous at every positive \(x,y\). Take a diagonal subsequence of the scaled levels in that charge, padding with infinities. The tail and count bounds in LIII.2 use the full trace and still hold. Thus this limiting function is exactly the sum of exponential weights on the subsequential list and determines the list uniquely. Positivity at one \(y\) proves that the lowest member is finite, giving positivity for all \(y>0\) at this \(x\). The same argument for sequences of \(x\)'s converging to a positive point proves continuity of the lowest member \(h_m(x)\), by uniform bounds on the full limiting traces. This proves the middle line of (LVI.1). The claims \(h_1=g_1,\ h_m\ge m h_1\) follow from XIII.1, XLV and LIII.

## LVI.4 Large scaled widths

The error in XLVI.2 is inconvenient when \(S\) varies. We instead compare **powers of the characteristic function** \(B_\theta\), keeping exponentially small spatial errors.

Use the seeds \(a,t_0\) of LIII.3, set \(R=n/a\to\infty,\ g=t_0\Delta(S)\), and choose a dyadic \(D\in[\sqrt R,2\sqrt R)\). Put \(v=R^{1/4},\ t=v t_0\), and let \(u\) be the smallest dyadic \(\ge4\log_2 R\). Then \(g\) is bounded above and bounded away from zero, \(u=o(v)\). At each length \(b=n,Da,2Da\), or any fixed integer multiple of \(Da\), we have
\[
   s_b(u t_0)\le1,\qquad t_0\gamma_b=g+o(1),\qquad
                  s_b(t)\le \exp[-(g-o(1))v],
\]
in the notation of LIII.3. For the first estimate interpolate from \(u a\) by (XII.3), and for the second use (LIII.7). The last estimate is by spectral damping. All errors here and below tend to zero as \(R\to\infty\), uniformly over the large-spin family. In particular \(B_\theta(b,t)=1+O(e^{-(g-o(1))v})\) uniformly in \(\theta\).

Consider \(q_\theta(b)=2\log Z_\theta(b,t)-\log Z_\theta(2b,t)\). At \(b=Da\), the preceding bounds and (XX.4) give
\[
               0\le q_\theta(Da)\le e^{-(g-o(1))v}.
\]
Take a fixed dyadic \(h>2m+2\). Spatial doubling in XII.1 now gives \(q_\theta(hDa)\le e^{-(g-o(1))hv}\). At the length \(b=hDa\) apply the even-power bound
\[
  \left|\log Z_\theta(n,t)-(n/b)\log Z_\theta(b,t)\right|
                             \le (1+n/b)q_\theta(b).
\]
This follows by subtracting the two linear terms in the finite power lists as in XII.2 and passing to the limit. All traces in the formula are positive here. Subtract the angle-zero version as well. Since both original log ratios are nonpositive we get
\[
       \sup_\theta | B_\theta(n,t)- B_\theta(b,t)^{p}|
                \le e^{-(g-o(1))hv},\qquad p=n/b\to\infty .  \tag{LVI.3}
\]
Here the polynomial factors in \(R\) cost \(e^{o(v)}\).

Write \(B_\theta(b,t)=P_0+U_\theta\), with \(P_0\) the charge-zero probability. Then \(1-P_0\le e^{-(g-o(1))v}\), and \(U\) has nonnegative Fourier coefficients summing to \(1-P_0\). Its coefficient \(P_1\) at frequency one is at least \(e^{-(g+o(1))v}\), by retaining the triplet of XIII.1. In the Taylor expansion of \((P_0+U)^p\) through degree \(m\), all scalar coefficients are nonnegative for large \(R\). In particular the Fourier coefficient at \(m\) gets at least
\[
                {p\choose m} P_0^{p-m} P_1^m
                            \ge e^{-(g+o(1))mv}.
\]
The uniform remainder is \(\le p^{m+1}(1-P_0)^{m+1}\) by real Taylor expansion, since \(U_\theta\) is real and the segment lies in \([0,1]\) with \(p>m+1\). Both this error and (LVI.3) are negligible relative to the lower bound, since \(g\) is bounded away from zero. This deals with the possibly nonintegral power \(p\).

The charge fraction at \(n\) is therefore at least \(e^{-(g+o(1))mv}\). It is at most \(\exp[-(v-u)t_0\delta_n(m)]\) by damping that excited charge from \(u t_0\). Thus \(t_0\delta_n(m)\le m g+o(1)\). The opposite bound up to \(o(1)\) follows from XLV and (LIII.7). Use (XXXI.1) and the two-sided bounds on \(T_S/t_0\) to prove the last line of (LVI.1). The two limits of \(h_m(x)\) follow by the fixed-width diagonal selections used in LIV.4 and LIII.3. This finishes the proof.

**Numerical.** `diagnostics/charged_scaling.py` checks spatial secants with temporal rotations on small quantum systems, a finite-rank rotation-covariant row calculation on an axial quadrature, the harmonic coefficients in (LVI.2), the power estimate and spatial amplification. In the discretized row test the smallest Fourier coefficients are below floating-point resolution. The reported trace coefficient for charge three at \(b=0.9\) is negative by less than \(10^{-16}\), within the absolute tolerance. Its sign in the argument follows from the spectral formula. The other controls used here have the tests in LIV and LV.

