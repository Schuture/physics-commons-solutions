# A construction with fewer Fourier modes

**Proved, computer assisted through the polygon bound.** For \(0<\delta\le10^{-20}\), there is a real trigonometric polynomial medium with at most \(10^{34}N(\log N)^3\) nonzero Fourier coefficients and
\[
        w\ge .009\,
             \delta^{4/3}/(\log(1/\delta))^{2/3}.                \tag{R1}
\]
Here \(w\) is an actual relative gap width. Put \(\ell=\log(1/\delta)\) and use the first \(N\equiv1\bmod4\) at least \((k_0\sqrt\ell/\delta)^{2/3}\), where \(k_0=8.5,8,7.8\) on the three intervals starting at \(20\log10,56,76\) respectively, with the same period \(10^6(N/\pi)^2\sqrt{\lambda_{\rm mid}}\) wavelengths on a side as in [polygon.md](polygon.md). For \(\ell\ge56\) the coefficient in (R1) may be increased to .0098 and for \(\ell\ge76\) to .0127. In particular the mode count is \(O(\delta^{-2/3}\ell^{10/3})\). The width and the mode count come within logarithms of the joint scale suggested by [complexity.md](complexity.md). The latter gives a necessary condition for widths bounded below by a *fixed* multiple of \(\delta^{4/3}\). It does not impose this condition at the smaller width (R1).

**Additional range (proved).** For \(10^{-20}<\delta\le10^{-17}\) the bound with .0044 in place of .009 follows directly from [the range extension](range17.md), with \(k_0=8.5\). The full polynomial there already has at most \(N(N-1)+1\le N^2<10^{30}\) modes since \(L<34\). No sampling is needed in this finite range.

## 1. Independent sampling (proved)

Use the phases giving (P4) or its replacement in §6 of the same file or in [annulus.md](annulus.md), and the polynomial \(P\) in (P3) of [polygon.md](polygon.md), written as in (B6) of [bounded_product.md](bounded_product.md). In this file \(h=\pi/N,\ L=\log N\ge33.4\). Set \(M=10^{32}\). Independently retain each phase-shifted cosine indexed by \(i=(j,l)\) in (B6) with probability
\[
                    p_i=\min(1,M L^2/l).
\]
Divide each retained coefficient by \(p_i\). Keep the constant unchanged and denote the resulting real polynomial by \(P+\Delta\). No higher degrees from the product construction are used. Let \(e_i\) be the indicator for keeping the term and \(\zeta_i=e_i/p_i-1\). The expected number of retained cosines is at most \(2 M N L^3\) by summing \(1/l\). It suffices to control the two errors
\[
   \|\Delta\|_\infty\le .01\sqrt N,\qquad
   \|W\mathcal T_\Delta W\|\le 10^{-9}.                         \tag{R2}
\]
Here \(\mathcal T\) denotes the reciprocal lattice convolution, at \(k=0\), and \(W=\mathbf1_{\{|p|\le N\}}/\sqrt{J(p)}\) as in §4 of [bounded_product.md](bounded_product.md). These definitions make sense at all \(L\ge33.4\). The number of lattice points in the cutoff is at most \(N^{10}\) since \(\gamma=10^{-6} h^2\).

We use the following elementary consequence of the Hermitian sign estimate of §2 of [bounded_product.md](bounded_product.md). For independent mean zero Hermitian matrices \(X_i\) of size at most \(d\), and a positive integer \(k\),
\[
 \mathbb E\left\|\sum X_i\right\|\le
       2d^{1/(2k)}\sqrt{2k}\,
                  \left(\mathbb E\left\|\sum X_i^2\right\|\right)^{1/2}.
                                                               \tag{R3}
\]
Subtract independent copies inside the sum by convexity. Their differences with the originals are symmetric in law, so one can insert independent signs on the differences. Separating the two sums gives twice the mean of the norm of the signed sum of the originals. Condition on those matrices, apply the sign estimate, bounding the \(2k\)-power of the norm by the trace of the \(2k\)-power, and use Cauchy–Schwarz to obtain (R3). We take \(k=\lceil L\rceil\) with \(d\le N^{12}\), so the first three factors on the right are bounded by \(2e^6\sqrt{4L}\).

## 2. The two errors (proved)

For the physical maximum, take the uniform grid with \(\lceil2\pi N^3/\gamma\rceil\) subdivisions per side on the physical square, with at most \(N^{12}\) points. Use in (R3) real diagonal matrices of the changes of the individual cosines evaluated on the grid. Then
\[
      \mathbb E\left\|\sum X_i^2\right\|
       \le 4\sum_{i:p_i<1}|g_l|^2/p_i
       \le \frac{4A N}{M L^2}\sum_{1\le l<N}|g_l|
       \le \frac{N}{M L}.
\]
We used \(A=.30,\ |g_l|\le A/l\) and \(\mathbb E\zeta_i^2\le1/p_i\). Thus the expected grid maximum is \(\le 2e^6\sqrt{4N/M}\). Interpolation costs at most \(10/N\), since there are fewer than \(N^2\) cosines, the changed coefficients are bounded by \(2A/(M L^2)\) on the sampled part, and the frequencies have length at most 3. Markov gives the first bound of (R2) with probability \(>.99\).

For the second use the Hermitian matrices \(X_i\) of \(W\mathcal T_{\Delta_i}W\) for the individual changes \(\Delta_i\). Each is the sum of two weighted shifts by \(\pm q_{j,l}\). The sum of their squares is bounded above in quadratic form by the diagonal
\[
 Z(p)=\sum_{i:p_i<1} 2 |g_l|^2\zeta_i^2 W(p)^2
                \big(W(p+q_{j,l})^2+W(p-q_{j,l})^2\big)
\]
by the square inequality on each pair of shifts. This holds with coincidences of frequencies as well. Each independent summand at a fixed \(p\) is between 0 and \(u=4A^2/(M L^2)^2\). Its expectation uses \(\mathbb E\zeta_i^2\le1/p_i\) as before. Since \(|g_l|/p_i\le A/(M L^2)\) here, (P7) at \(S=1\) gives
\[
              \mathbb E Z(p)\le \frac{2A}{M L^2}\,100 L
                                   =\frac{60}{M L} .
\]
By the exponential chord bound on \([0,u]\),
\(\mathbb E e^{Z(p)/u}\le \exp((e-1)\mathbb E Z(p)/u)\).
Sum over \(p\) in the cutoff and use Jensen to obtain
\[
           \mathbb E\max_p Z(p)\le 10u L+(e-1)60/(M L)\le200/(M L).
\]
Hence (R3) bounds the expected weighted norm by
\(2e^6\sqrt{4\cdot200/M}<3\cdot10^{-12}\).
Markov gives the second bound of (R2) with probability \(>.99\).

Thus both hold for a choice with at most \(8 M N L^3\) retained cosines by Markov and a union bound. Counting two modes per cosine and the constant satisfies the stated bound. Take the first such mask in lexicographic order, for instance.

## 3. Gap (proved)

Use \(V=-h^2(P+\Delta)/\delta\). The new amplitude for \(\ell\ge76\) is at most \(.93\sqrt{NL}\), sufficient in (P4) since \(.93\pi^2\sqrt{.71}<7.8\). For \(56\le\ell<76\) it is at most \(.953\sqrt{NL}\), sufficient in the argument for (P16). For \(\ell<56\) it is bounded by \(.97\sqrt{NL}\), sufficient for (H1). Removing the large momentum cutoff in (R2) and passing to every \(k\) gives a bound \(2(10^{-9}+100L/N)<10^{-8}\) for the full weighted perturbation as in §5 of [bounded_product.md](bounded_product.md). Only \(\|\Delta\|_\infty\le5NL\) and the elementary weight comparison there are needed. Hence the last weighted bound \(10^{-5}\) of [polygon.md](polygon.md) or \(10^{-4}\) of [annulus.md](annulus.md) still implies a strictly positive lower bound for \(-.001\le E\le.015\) if \(\ell<76\) and \(-.003\le E\le.017\) otherwise. The rest of its proof yields (R1) with the same period and midpoint estimates. The separation-1 frequencies are kept and distinct, so the medium is genuinely coupled.

**Numerical.** The tests of symmetrization, the diagonal variance bound, and the constants are in [complexity.py](scripts/complexity.py), with [output](output/complexity.txt). The new range is also tested in [annulus.py](scripts/annulus.py) with [output](output/annulus.txt).
