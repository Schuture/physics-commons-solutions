# XXXI. A limit for the prefactor

**Proved, as a further consequence of I–XII, A–G, XVIIa and XX.** The ratio in the two-sided estimate (XVII.4) has a limit. The alternative route XVI–XVII also gives the input used from XVIIa. There exists a real number \(C_{\rm Haldane}\) satisfying
\[
        \boxed{\displaystyle
   \lim_{\substack{S\to\infty\\ S\in\mathbb Z}}
       \frac{\Delta(S)e^{\pi S}}{S^2}=C_{\rm Haldane}
                             \in(0,\infty).}                  \tag{XXXI.1}
\]
No value of the constant is claimed. For numerical work on this ratio see [NTS, (1), §3.3]. The mechanism of using incommensurable periods to remove the offset is from [C3, §15, in particular (15.1)–(15.3)]. Here we use two choices of block size and the integer sequence of microscopic spins. We first have to show that the *spectral* quantity can be approximated on tori of fixed scaled size with a uniform error. Convergence of local fields alone need not ensure this.

## XXXI.1 Measuring the mass on a fixed torus

Suppose a family of chains, with parameters \(a,t_0\) possibly depending on the chain, satisfies
\[
       D(a,t_0)\le1/200,\quad a\ge4\ \text{even},\qquad
                    t_0\Delta\le C_* .
\]
We show that a fixed dyadic fraction \(\theta>0\), depending only on \(C_*\), gives for all sufficiently large \(k\), \(R=2^k\),
\[
  \left|t_0\Delta+\frac{\log p(Ra,\theta R t_0)}{\theta R}\right|
              \le C(C_*)\frac{1+k}{R}.                       \tag{XXXI.2}
\]
The minimum \(k\) here does not depend on the seed length, the seed temperature or an onset size for (XX.2). Indeed fix \(G=C_*+1\), take \(\theta=2^{-d}\) with \(2\theta\le1\) and \(\theta G<(\log 2)/8\). Write \(g_R=t_0\gamma_{Ra}\), \(v=\theta R\), and \(u\) the smallest power of two at least \(4k\), so \(u\le8k\le v/2\) eventually. At both \(m=Ra,2Ra\), \(p(m,u t_0)\le1/4\) for large \(k\), by spatial interpolation from \(r=ua\), using (XII.3) and the estimate
\[
                p(m,u t_0)\le (m/r+2)D(r,u t_0).
\]
This is the inequality of XII.2 before restricting \(m/r\) to be at most two, using \(p(r,t)+q(r,2t)\le D(r,t)\), \(q(r,t)\le D(r,t)/2\). In particular \(s_{u t_0}(m)\le1\). Hence by (XX.5),
\[
       \tfrac12 e^{-v g_{m/a}}\le p(m,v t_0)
                        \le2e^{-(v-u)g_{m/a}} .               \tag{XXXI.3}
\]
Also by (XX.4) at both times \(v t_0,2v t_0\),
\[
     |p(2Ra,v t_0)-2p(Ra,v t_0)|\le (3/2) 2^{-R/2} .         \tag{XXXI.4}
\]
This follows by writing the left side as the modulus of the difference of two spatial defects with coefficients \(1,-2\).

Suppose \(g_{2R}\le G\). By (XXXI.3) at the larger size and the choice of \(\theta\), the right side of (XXXI.4) is at most half the larger-size purity defect for all sufficiently large \(k\). Thus \(p(Ra,v t_0)/p(2Ra,v t_0)\) lies in \([1/4,1]\), and
\[
 (v-u)g_R\le v g_{2R}+\log 16,\qquad
       v g_R\ge(v-u)g_{2R}-\log 4.
\]
It follows that \(|g_R-g_{2R}|\le C_G(1+k)2^{-k}\).

Use this implication **backwards**. For each single chain \(g_{2^j}\to t_0\Delta\) by XX. Start at arbitrarily large \(j\) where \(g_{2^j}\le C_*+1/2\). Choose the minimum \(k\) above so large that the sum of all comparison errors from \(k\) to infinity is below \(1/2\), keeping the hypothesis valid at every backward step. Sending \(j\) to infinity gives \(|g_R-t_0\Delta|\le C'_G(1+k)2^{-k}\). Use (XXXI.3) once more to prove (XXXI.2). In particular for fixed such \(k\), \(p(Ra,\theta R t_0)\) is bounded away from zero uniformly in the family.

## XXXI.2 Continuity at fixed scaled size in the ordinary model

Use the self-contained square calibration in A–G. For any fixed sufficiently large integers \(r_1,r_2\) the quantities
\[
 p^{\rm cl}_{N}(s)=
  2\log Z_{\vartheta_N+s}^{\rm cl}(r_1 L^N,r_2 L^N)
    -\log Z_{\vartheta_N+s}^{\rm cl}(r_1 L^N,2r_2 L^N)         \tag{XXXI.5}
\]
converge uniformly to a continuous function of \(s\) in the interval of XI.1. The ordinary observations respect these rectangles. Bulk coefficients are those on the square lift. Period-dependent corrections are estimated with the shorter period, as also in XIV for the identity seam. Here \(r_i\) remain fixed while taking the limit, so no relative estimate at growing terminal volume is needed.

We give the comparison in detail. Allow offsets \(s,s'\) and depths \(N\ge K\), \(J=\lfloor K/2\rfloor\). For the coupling difference \(\lambda_j\) of C,
\[
                  |\lambda_J|\le |s-s'|+o_{K\to\infty}(1) .   \tag{XXXI.6}
\]
Indeed in summing the estimate preceding (C.2) down to the layer \(J\), the tail of the summable errors is \(o(1)\) uniformly by (C.2), and the terms with \(\theta_1^{N-j}/H_j\), for \(\theta_1<1\) there, sum to \(O(1/H_J)\), likewise with \(K\). The partial sums of \(\alpha_h+\gamma\) differ by \(O_L(\theta_1^{K-J})\).

On the common layers \(1\le j\le J\) compare by (A.3), keeping the more precise estimate for the scalar from (A.2), (A.9). Write \(w(j)=C_L(1+\log H_j)^C\), increasing the constants as needed. Then, with \(u_j\) as in C and a fixed \(\theta_2<1\) enlarged from the free and coefficient convergence rates,
\[
 \begin{split}
  u_{j-1}&\le q u_j+w(j)(\theta_2^{K-j}+|\lambda_j|/H_j),\\
  |\lambda_{j-1}-\lambda_j|
     &\le C_L H_j^{-2}|\lambda_j|+
               w(j)\theta_2^{K-j}
             +w(j)H_j^{-5/4}(u_j+|\lambda_j|/H_j).
 \end{split}                                                  \tag{XXXI.7}
\]
In the second inequality use that the two deterministic increments \(\alpha_h,\kappa_h\) are evaluated along the ordinary orbits of lengths \(N-j,K-j\), which have differences bounded exponentially by (B.1) independently of the offsets. The term \(C_L H_j^{-2}|\lambda_j|\) is from differencing \(1/b\). All other dependence is estimated by (A.9). This avoids summing a possibly nonsummable first-order relative variation of the coupling.

In particular \(\Lambda=\max_{0\le j\le J}|\lambda_j|\) is uniformly bounded by (C.2). Iterating the first inequality gives
\[
       u_j\le C_L q^{J-j} + o_K(1)
                      +(1-q)^{-1}\sup_{i\ge1}(w(i)/H_i)\,\Lambda ,
\]
uniformly, by the individual caps and exponential decay of \(w(j)\theta_2^{K-j}\) for \(j\le J\). Substitute in the sum of the second inequality. The \(q^{J-j}\) contribution tends to zero by summability of \(w(j)H_j^{-5/4}\). All terms with \(\Lambda\) as a factor sum to at most \(\Lambda/2\) by choosing \(H\) large, because the sums of \(C_L H_j^{-2}\) and \(w(j)H_j^{-5/4}\) tend to zero. Hence
\[
            |\lambda_0|+u_0\le C_L|s-s'|+o_K(1) .
\]
All estimates are uniform for \(N\ge K\). For the fixed terminal volumes this proves (XXXI.5) converges uniformly, by the same absolute exponent and covering comparison and cap lower bound as in XI.4, including the additional \(O_{H,r_1,r_2}(|\lambda_0|)\) exponent change for powers of the coupling. The bulk constants cancel. Continuity follows also from continuity at each finite \(N\).


## XXXI.3 Integer spins and two descriptions

Use
\[
       a=mL^N,\qquad t_0=mM\tau L^N/S,\qquad
                     \bar A=\operatorname{av}(A_{\rm in})
\]
from XI. By (XI.10), XII and XVIIa the family of all sufficiently large integer spins meets the hypotheses in XXXI.1 with a finite \(C_*\) independent of \(S\). Let \(s_S\) denote the offset of the fixed point (XI.8), choosing any such point. For fixed \(H,L\),
\[
                s_S=S/2-\vartheta_N+\bar A+o(1).             \tag{XXXI.8}
\]
Indeed \(\xi_0=o(1)\), the tail of (XI.4) tends to zero, and in the residual sum of (XI.8) each fixed \(h\) gives a term tending to zero by the positive powers in (X.9), since \(j=N-h\to\infty\). The uniform majorant \(C_L\rho^h\) from (XI.7) is summable. This proves (XXXI.8), using no smaller value of \(H\) at any stage.

For each fixed sufficiently large \(k\), use the rectangles \(r_1=mR,\ r_2=m\theta R\) in (XXXI.5), with \(R=2^k\). They have integer sides by the dyadic choice of \(\theta\). The trace comparison of XI.4 with these rectangles gives
\[
             p(Ra,\theta R t_0)=p_N^{\rm cl}(s_S)+o(1).
                                                               \tag{XXXI.9}
\]
Indeed no step in the absolute comparison uses equality of the two terminal sides. The microscopic number of quantum slices is \(Mr_2L^N\) or twice this number. All bulk scalars cancel, and both sides have positive original traces. Neither the fixed point nor the step parameters depend on the terminal sides.

Consequently on any sequence \(S\to\infty\) with \(s_S\to s\), the number \(t_0\Delta(S)\) has a limit \(G_L(s)\) depending only on \(s\) and the fixed blocking prescription. In fact for each \(k\) above, (XXXI.9), XXXI.2 and the uniform positive lower bound following (XXXI.4) give a common limit for \(-\log p(Ra,\theta R t_0)/(\theta R)\). By (XXXI.2) the discrepancy from that approximant can be made uniformly as small as desired by increasing \(k\). The same proof applies to a sequence interlacing any two sequences with the same limiting offset. By XII and XVIIa the limit is positive finite.

Define \(x_S=\pi S-\log S\). Since \(H_N/S\to1/2\), formula (XXXI.8) gives
\[
 2\pi s_S=x_S-N\log L+2\pi(\bar A-H)+\log(2H)+o(1).
                                                               \tag{XXXI.10}
\]
The choice of the nearest \(\vartheta_N\) gives \(|s_S|\le\gamma/2+o(1)\), where \(\gamma=(\log L)/(2\pi)\). In particular, for any prescribed \(s\in(-\gamma/2,\gamma/2)\), convergence of the right side of (XXXI.10) **modulo** \(\log L\) to \(2\pi s\) implies \(s_S\to s\). At such a limiting offset,
\[
  \frac{\Delta(S)e^{\pi S}}{S^2}
       \longrightarrow
      G_L(s)\,\frac{\exp(2\pi(H-\bar A+s))}{Hm}.             \tag{XXXI.11}
\]
Use \(M\tau\to1/2\) and solve (XXXI.10) for \(x_S-N\log L\). The same formula holds at an endpoint if the real offsets converge to it.

For this argument we may use either a sufficiently large power \(L\) of two or \(3L\) as the blocking width, fixing all subsequent parameters separately. To check divisibilities, I–V need even spatial width in the first step. All ordinary centres may be at half lattice spacings, with the fixed source choice in XVI obtainable by translating each partition. The sums over aliases and the interpolation in VI use the integral widths, with no power-of-two identity. VII–X and A use the same integer translations and symmetry through the ordinary centres. The Green functions in B use full Fourier grids of the specified integer sides. The tiles of D are dyadic, with their periods imposed by divisibility on the **terminal** side \(m\) in E. Every seam between reflected cells lifts between cells for either width. The dicing of squares in F is internal to the classical bound, which is applied to arbitrary even microscopic sides. The doublings in XII, XVIIa and XX are doublings of \(m\) or \(a\), independent of \(L\). This uses the full proof A–G. We are not extending any imported statement restricted to dyadic \(L\).

For clarity, the pair
\[
             x_S w\bmod\mathbb Z^2,\qquad
            w=\left(\frac1{\log L},\frac1{\log(3L)}\right)
\]
visits every open set of the two-torus at arbitrarily large **integer** \(S\). First the ray \(-t w\), \(t>0\), does so. The slope is irrational since equality of positive powers of \(L\) and \(3L\) is impossible by divisibility by three. To hit a given first coordinate exactly one can therefore move the second by an irrational step. Its multiples form a dense set even after deleting any finite prefix. Indeed the pigeonhole principle applied to the multiples modulo one gives a positive multiple with nonzero distance to an integer arbitrarily small, and successive multiples of this small signed step go around the circle with arbitrarily fine mesh. Next, for any \(\epsilon>0\) there is a finite list \(0\le j\le B_\epsilon\) with \(\pi j w\) forming an \(\epsilon\)-net of the positive integer orbit \(\pi m w\) on the torus. This follows by subdividing into small cubes and choosing one hit per visited cube. With \(m=\lfloor e^t\rfloor\), choose such a \(j\) close to \(\pi m w\) and put \(S=m-j\). Thus \(\pi S w\) is within \(\epsilon\) of zero while \(\log S=t+o(1)\) as \(t\to\infty\) at fixed \(\epsilon\). This proves the assertion.

Arbitrary **interior** offsets for the two prescriptions can now be approached simultaneously, by (XXXI.10) and this density, with the two individual constant shifts included. The two limits in (XXXI.11) must agree since the left side is identical. Holding one offset fixed while varying the other proves constancy throughout both open intervals. For a subsequence approaching an endpoint in one prescription, the real-offset limit from (XXXI.9)–(XXXI.11) agrees with that same constant. Indeed choose interior offsets tending to that endpoint. For each, choose an arbitrarily large integer spin whose offset and scaled gap are within a vanishing tolerance of that interior offset and the constant, respectively. This new sequence approaches the endpoint and has the same limit as any other sequence there. Finally every sequence has a subsequence of converging real offsets by boundedness. This proves (XXXI.1).

**Numerical.** `diagnostics/prefactor_checks.py` tests the backward estimates on a diagonal chain and on scalar envelopes, coupling sensitivity in a model recursion, and the two-offset formulas. The proof does not infer density or existence of a limit from sampling.

