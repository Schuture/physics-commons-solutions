# Double logarithm with a period near the grid counting limit

**Summary [proved].** The near-minimal grid period in DENSE.md is compatible with the double-logarithmic loss. For each fixed tolerance we get smooth coefficients with width at least a positive constant times \(\delta^2/\log\log(2/\delta)\) and with width times side in wavelengths arbitrarily close to 1. Both the constant and the starting contrast deteriorate severely with the tolerance. The main point is to preserve enough regularity of an irregular grid to apply the phase estimates of PARTNER.md. A local estimate of the Dirichlet integral, using the conserved slit areas, bounds the smallest spacing left by the period adjustment. The spectrum after clipping is compared in both directions.

## 1. Statement [proved]

Use \(K,\eta,J,R,\ell,D,B_0\) of [DENSE.md](DENSE.md) §1, so \(K\ge10^6\) is an integer, \(\eta=1/K,\ R=\exp(K^{400})\). Set
\[
 A=\exp(100R),\qquad C=\exp(A^{100}),\qquad
 d=\log(2/\delta)\ge\exp(C^{20}),\qquad
 n=\left\lceil 40000 R\log d/\delta^2\right\rceil,\qquad L=\log n .
\]
The period and auxiliary grid size are
\[
 P=2\pi(1+10\eta)n,\qquad N=\lceil(1+\eta)n\rceil .
\]
For a smooth real cubic medium I obtain a gap with relative width \(b\) and side \(s\) in actual midpoint wavelengths satisfying
\[
 |bn-1|\le100\eta,\qquad |s/n-1|\le100\eta,\qquad
 b\ge\frac{\delta^2}{41000 R\log d}.                                   \tag{F1}
\]
The necessary period (G3) in DENSE.md applies to the one-dimensional input even after clipping. Its proof uses only the indicated grid requirements and the bounds on \(n,\delta\). This gives a statement about the period required for this grid. I do not know a comparable lower bound on the period for general three-dimensional media at this width.

Useful margins throughout are
\[
 2d\le L\le 3d,\quad L^{200}\le\sqrt n,\quad
 10^{20}\exp(C^{10})\le L^{.01},\qquad A^{1000}<n^{.001}.
\]
They follow by taking logarithms, using the formula for \(n\) and \(\log L\ge C^{20}\). Use DENSE.md §§2–6 unchanged and its §7 through the estimates of \(m,V\). These use \(n\) only through the size margins following (G3), \(P,N\) as above and \(R\log n/n\ll\delta\) for the mean. More explicitly \(\log(2N/\ell)\le2L\) and \(4R\log(2N/\ell)/(\pi n)\le L^2/n<.001\delta\) here. Write \((a_i,b_i)\) for the **final** energy gaps before clipping, \(1\le i\le N\), and \(\mathscr S=[0,\infty)\setminus\bigcup_i(a_i,b_i)\). By DENSE.md §7 the spectrum of each resulting \(-\partial^2+q\) equals \(\mathscr S\), and
\[
 |na_i-(i-1)|,\ |nb_i-i|\le7\eta\quad(i\le n),\qquad
        m\le L^2/n,\quad V\le10R/n.                                   \tag{F2}
\]

## 2. Uniform separation after moving the slits [proved]

We claim
\[
 b_N<1.1,\qquad
 n a_1,\ n(a_{i+1}-b_i),\ n(b_i-a_i)\ge C^{-1},\qquad
 n(b_i-a_i)\le C,\quad i/C\le n a_i\le n b_i\le Ci .                   \tag{F3}
\]
Only defined subscripts are used. Recall the nominal momentum intervals with endpoints
\[
 A_i=\sqrt{(i-1+\ell/2)/n},\qquad B_i=\sqrt{(i-\ell/2)/n}.
\]
Each endpoint of such an interval moves by at most \((1+B_0)/n\) in momentum. This gives the upper bounds. For a nominal endpoint \(p\le 10/A\), the energy change is at most
\((2p+(1+B_0)/n)(1+B_0)/n<\ell/(10n)\).
Thus all lower interval lengths are clear if both original endpoints are this low. All other intervals under consideration have both final momentum endpoints above \(8/A\), since the original lengths are at most \(1/\sqrt n\). The bound for \(a_i\) follows by summation once we prove the length bounds.

As in DENSE.md, \(v\) is the boundary imaginary part of \(k\), \(M=\int v\le n^{-.9}\), \(I_i\) is the mass on the \(i\)-th positive cut in momentum. Each such mass is unchanged by the motion. For the original intervals,
\[
 I_i\ge \frac1{100n^2},\qquad
 I_i\le A^{12}/n^2\quad\text{if }A_i\ge1/(4A).                         \tag{F4}
\]
For the first comparison use the semicircle on each single interval as in DENSE.md §2, now as a lower solution, with integral \(\pi(B_i-A_i)^2/8\) and \(B_i-A_i\ge1/(5n)\). For the second use §3.3 there with the local parameter \(K\) replaced by \(A\) in the comparison barrier only. Indeed \(nm\le L^2\), so \(1/(2\sqrt x)+nm/(4x^{3/2})\le A^2/\sqrt n\) for \(x\ge n/(32A^2)\). The same infinite comparison function \(F\le2R\) gives the bound \(2A^8R/n\) on the original \(v\) at \(p\ge1/(4A)\), and the interval length there is at most \(2A/n\).

Let \(p_0\in[4/A,2]\), and now take the final data. For \(1\le l\le n/A\),
\[
              \int_{|t-p_0|\le l/n}v(t)\,dt\le A^{15}l/n^2.           \tag{F5}
\]
Every meeting cut has original \(A_i\ge1/(4A)\). Enlarge the interval by \((1+B_0)/n\) on each side and map by \(p\mapsto np^2\). Its image meets at most \(20(l+1+B_0)\) unit cells. Apply (F4).

There is a useful monotonicity here. For fixed \(x\), \(\operatorname{Im}k(x+\mathrm i y)\) is nondecreasing in \(y\ge0\). Indeed \(H=\operatorname{Re}k(\cdot+\mathrm i0)\) is nondecreasing as in DENSE.md §2, with locally integrable derivative, \(H'-1\) integrable on the line. The real part of \(k-z\) is the Poisson integral of \(H(x)-x\) by continuity and decay, or by the Cauchy formula. Differentiating and integrating by parts gives
\(\partial_y\operatorname{Im}k=\partial_x\operatorname{Re}k=\mathcal P_y H'\ge0\).
For \(p_0\in[6/A,1.5]\), \(|x-p_0|\le4/n,\ 0\le y\le4/n\), this yields
\[
 0\le U(x,y)=\operatorname{Im}(k(x+\mathrm i y)-(x+\mathrm i y))
      \le 4/n+\mathcal P_{4/n}v(x)\le A^{17}/n .                       \tag{F6}
\]
For the last inequality use (F5) centered at \(x\) up to radius \(4/n\), then the rings of radii \(2^j(4/n)\) to \(2^{j+1}(4/n)\) while the outer radius is at most \(1/A\). The inner contribution and ring contributions are bounded respectively by \(A^{15}/n\) and \(2^{1-j}A^{15}/n\). The remaining distances are at least \(1/(2A)\) and contribute at most \(16A^2 M/n\).

Every final momentum gap with endpoints above \(7/A\) thus has length at least \(A^{-18}/n\) by (F4). For a band between such gaps let \(p_0\) be its center. Use a radial cutoff \(\chi\) about \(p_0\), equal to 1 up to \(2/n\), zero beyond \(4/n\), linear between. Integration by parts in the upper half-plane gives
\[
  \int\chi^2|\nabla U|^2
       \le 2\int\chi(x,0)^2 v(x)\,dx + 4\int U^2|\nabla\chi|^2
       \le A^{36}/n^2 .
\]
Indeed \(\partial_\nu U=1\) on the cuts, \(U=0\) elsewhere on the boundary, and one absorbs half the left side from the cross term. As in DENSE.md §2 the square-root expansions allow endpoint excision. The last estimate uses (F6). The same bound holds with the real part in place of \(U\) in the left side, by the Cauchy-Riemann equations.

Write \(2e\) for the band length in momentum. On semicircles with \(e<r<A^{-18}/n\), the real part of \(k-z\) has boundary difference of magnitude at least
\(\pi/P-2r\ge1/(4n)\), by the final integer spacing. The angular estimate in DENSE.md §2 now gives
\[
         \log\frac{A^{-18}}{ne}\le16\pi A^{36}
\]
if the range is nonempty. Thus \(e\ge A^{-18}\exp(-16\pi A^{36})/n\) in either case. The neighboring gaps of bands with both endpoints above \(8/A\) have both endpoints above \(7/A\), by the motion bound. Changing from momentum to energy multiplies lengths by the sum of the endpoints. This proves (F3).

## 3. Starting estimates on the irregular grid [proved]

Use [PARTNER.md](PARTNER.md) §§1–2 with \(N\) roots and \(n\) still the scaling factor in \(f_i,j_i,d_i\) and in the gradient identities (B4). In particular \(m_i=(a_i+b_i)/2,\ g_i=b_i-a_i,\ k_i=\sqrt{m_i}\), \(q=B'+B^2\), and the half-turn of the phases gives the roots of \(G\) with the same law. We write \(H\) for the interpolation matrix hereafter. From (F3),
\[
 \|\operatorname{diag}(k_i) H\|\le L^{1.3},\qquad
              \sum_i k_i^{-2}\le nL^{1.1}.                             \tag{F7}
\]
Indeed with \(t\in[a_j,b_j]\) and \(i\ne j\), \(r_i=g_i/(2|t-m_i|)\) is at most \(\min(1-C^{-2},C^2/|i-j|)\). Hence
\(\prod_{i\ne j}(1-r_i^2)^{-1/2}\le\exp(4C^6)\)
by \(-\log(1-x)\le x/(1-x)\). Use §2.1 there, with the extra ratio \(|t-m_j|/|t-m_i|\le C^2/|i-j|\) off the diagonal and \(k_i/\sqrt t\le C\sqrt{i/j}\). This gives the entry bound \(e^{C^8}\sqrt{i/j}/(1+|i-j|)\). As there, the part \(i\le2j\) has absolute row and column sums at most \(10e^{C^8} L\) and the rest has sum of squares at most \(20e^{2C^8}L^2\). The reciprocal estimate is immediate from (F3).

At every phase the products
\[
       \prod_{l\ne i}
       \frac{|t-\mu_l|}{\sqrt{(t-a_l)(t-b_l)}},\qquad a_i\le t\le b_i
                                                                         \tag{F8}
\]
and their inverses are bounded by \(4C^2 n\). More generally keeping only distances \(1\le |l-i|\le h\) gives the bound \(4 C^2(h+1)\). For the latter use also \(n(a_{j+1}-b_j)\le C\) by the motion bound. On one side each factor or inverse is at most the square root of the ratio of greater to smaller endpoint distance. These telescope to at most the square root of the largest distance divided by the smallest, by disjointness. The upper bound works also with \(|t-m_l|\) as denominator by arithmetic-geometric means. In particular (3) in NOTES.md gives \(|\mu_i'|\le n\) and the partner roots satisfy the same estimate. Also \(|q|\le2,\ |q'|\le4n^2,\ |B|\le n^3,\ |B'|\le n^7\) everywhere, directly from the formulas and (F3).

On a consecutive set of \(j\) indices use the reference law in [ENERGY.md](ENERGY.md) §2 in energies multiplied by \(n\). At a maximum of its function \(v_0\), one has \(\mathcal A v_0=1\). Keeping just the integral over an adjacent exterior interval of length \(1/C\), at distances at most \(2C\), shows \(\max v_0\le4\pi C^3\). Hence \(J(0)\le4\pi C^4 j\). By (E3)–(E4), for the sum of \(n(\mu_i-m_i)\) on that block the two-sided reference tail at \(s>0\) is at most \(2\exp(-s^2/(8C^4j))\). As in PARTNER.md §3 the true conditional density ratio costs at most \(\exp(10 C^4 L)\). Indeed the square-root weights cost at most \((2n C)^{1/2}\) by disjointness. For crossing pairs at distance \(a\) the log oscillation is at most \(C^4/a^2\) by integrating half the difference of the endpoint reciprocals, using separation \(a/C\) in the scaled coordinate. Count at most \(2a\) such pairs.

Take \(s=C^6\sqrt{Lj}\) and a mesh of spacing at most \(n^{-10}\) on the circle. A union bound over at most \(n^{12}\) mesh points, all consecutive sets and both systems of roots, then the derivative bound above, give
\[
  \left|\sum_{i\ \mathrm{in\ block}} n(\mu_i-m_i)\right|
                  \le2C^6\sqrt{Lj}                                     \tag{F9}
\]
everywhere for both systems, with failure probability below \(n^{-550}\). This implies \(\|q\|_\infty\le L/\sqrt n\).

For distances \(a\ge h=\lceil L^2\rceil\) the logarithm in (F8) differs from \(-(\mu_l-m_l)/(t-m_l)\) by at most \(4C^4/a^2\), also for the midpoint denominator. On each side the absolute coefficients \(1/(n|t-m_l|)\) decrease and are at most \(C/a\). As in the summation by parts following (B7), (F9) bounds the far log sum in absolute value by \(12C^7\sqrt{L/h}+16 C^4/h<1\). The nearer factors cost at most \(4C^2(h+1)\) as just proved. Hence (F8) and its inverse are bounded by \(L^{2.1}\). It follows by (B3)–(B5) that \(|f_i|,|j_i|\le L^{2.2}\) and \(|U_i|+|Z_i|\le S_0=L^3\), since \(d_i^2\le |f_i j_i|+C^2\).

At a fixed mesh point, condition only on the original cosines as in PARTNER.md §3. When they satisfy their version of (F9) there, independent fair signs in \(B\) multiply terms bounded by \(C^{3/2}L^{2.1}/\sqrt{ni}\) each. The squared bounds sum to at most \(L^{5.3}/n\). The chance of exceeding \(L^4/(2\sqrt n)\) is at most \(2\exp(-L^{2.7}/8)\) by the same hyperbolic cosine argument. A union bound and \(|B'|\le n^7\) prove, except with probability \(n^{-500}\),
\[
 \|q\|_\infty\le L/\sqrt n,\quad \|B\|_\infty\le L^4/\sqrt n,\quad
 |f_i|,|j_i|\le L^{2.2},\qquad |U_i|+|Z_i|\le L^3 .                     \tag{F10}
\]

## 4. Phase derivatives on the two scales [proved]

Here we specify changes to the proofs in PARTNER.md §§4–6, retaining (B3)–(B5), the Gaussian paths and the dyadic integration argument. Write
\[
 X(k,I)=\sqrt{nk/h}\int_I B(x)e^{2\mathrm i kx}\,dx,\qquad
 F_0=\max(L^4,\sup|X|),\qquad
  0<k\le2,\quad 1/k\le h=|I|\le nk/L^{20}.
\]
We will use the following bounds together with (F10), with failure probability at most \(n^{-400}\),
\[
 F_0\le L^7,\qquad
 \mathcal D_I=\|D_\alpha q\|_{\ell^2\to L^2(I)}\le
 \begin{cases}
 L^5/\sqrt n& (|I|\le L^{75}),\\
 L^{16}/\sqrt n& (|I|\le P).
 \end{cases}                                                           \tag{F11}
\]
The Gaussian comparison (B8)–(B9) is unchanged. With \(N\le2n\) coordinates the velocity length has mean at most \(\sqrt{2n}\) and the tail at \(n\) is at most \(4n e^{-n/4}\) by the coordinate union bound. Thus the bound \(n^{22-b}\) on bad speeds integrated in expectation and all later bounds in that argument hold verbatim. The parameter net of §5.2 there has fewer than \(n^{50}\) points with error below 1 as there, since \(P<7n\), \(k\ge n^{-1/2}\), \(h\ge1/2\), and the parameter derivatives are at most \(n^9\) using \(|B|\le n^3\). For crude phase derivatives one has \(|f_i|,|j_i|,|d_i|\le n^2\) by (F8) and (B3), \(k_i^{-1}\le\sqrt{nC}\). Thus (B4)–(B5), (F7) give \(|\nabla B|,|\nabla q|\le n^8\), sufficing for \(n^{20}\) crude bounds on magnitudes and gradients of the net tests and those below.

On (F10) use (B11) with \(A\) replaced by \(F_0\) and \(18\) by \(20\) in the exponent on \(L\). Its proof is unchanged by the lower threshold \(L^4\) because \(\sqrt n\|B\|_\infty\le L^4\). For (B12) the scale \(nk_i\) is between 1 and \(2n\). Consequently the increment estimate (B13) reads
\[
 |Z_i(x+h)-Z_i(x)|\le160 L F_0 S_0 \sqrt{h/(n k_i)}
                 \qquad(0<h\le4n k_i/L^{20}).
\]
When \(F_0\le L^7\), the coefficient can be reduced to \(8 F_0 S_0\) as there, since \(80 L^{1+7-10}<1/2\).

For clarity the gradient in (B14) here is at most
\[
                    \|\nabla X\|\le L^{5.5}+L^{-3}F_0.                 \tag{F12}
\]
Indeed its multiplier in §5.1 there is at most \(L^{1.3}\sqrt{k/(nh)}/2\) by (F7). Outside \(k/2\le k_i\le2k\), integration by parts and (F7) give at most
\[
       L^{1.3+.55} S_0\big(2/\sqrt{kh}+2L^4\sqrt{h/(nk)}\big).
\]
Inside this range the spacing is at least \(1/(4Cnk)\) by (F3). The sums over \(u_i=\min(h,1/|k\pm k_i|)\) now obey \(\sum u_i^2\le100Cnkh,\ \sum u_i\le100CnkL\), using \(h\) for the nearest and \(\min(h,8Cnk/(j-1))\) at rank \(j\ge2\). The full-period cancellation for the detuning in §5.1 there gives, before dividing by \(k_i\), the same integral bound
\(S_0(\pi u_i+160\sqrt{2\pi}\,L F_0 h\sqrt{u_i/(nk)})\).
After division and multiplication the contribution is at most
\[
         10^5\sqrt C L^{1.3} S_0 (1+L^{1.5-10}F_0).
\]
These prove (F12). With the maximum test displacement \(Y_*\) in (B8), \(b=500\), on a successful path from \(\alpha\) we thus have
\[
 Y_*\le300\sqrt L\big(L^{5.5}+L^{-3}(F_0(\alpha)+1+Y_*)\big)+n^{-12}
            \le .01(L^7+F_0(\alpha)+Y_*).
\]
Integrate the independent endpoint as in §5.2 there. The mean of \(X\) is zero since \(B\) is a periodic logarithmic derivative under stationary phases. Hence off a set of probability \(n^{-410}\),
\(F_0\le L^4+1+.02(L^7+F_0)+n^{-10}\), giving \(F_0\le L^7\).

For the synthesis argument of §6 there, the second term in \(f_i'/k_i\) costs at most \(2L^{4+2.2+.55}\sqrt{|I|}\) before the factor \(L^{1.3}/n\), by (F7) and (F10). For the first term the Gram estimate for exponentials gives norm at most \(100C\sqrt T\) on lengths at most \(T=nu\) for \(u\le k_i<2u\), or \(T=n\) over all indices. Indeed the spacing of the frequencies \(2k_i\) is at least \(1/(4CT)\), so the same triangular weight gives row sum below \(10^4 C^2 T\). For \(|I|\le L^{75}\) the initial amplitude and its integrated derivative therefore cost at most
\[
             100C\sqrt n\,S_0(1+2 L^{4+75}/\sqrt n).
\]
This implies the short estimate of (F11) after multiplying by \(L^{1.3}/n\).

For the full bound use at most \(2L\) dyadic bands starting at \(u=1/\sqrt{nC}\). On each subinterval of length at most \(T/L^{20}\), use the successive bisections of PARTNER.md §6. At each of \(\lceil12L\rceil\) steps, after adding the squares over the pieces, the increment costs at most
\(100C\sqrt T S_0\cdot8 L^{7-10}\)
by the improved bound above. The final error is less than 1 since the amplitude derivative is at most \(2L^4 S_0/\sqrt n\), the final mesh length at most \(2n\,2^{-\lceil12L\rceil}\), and summing column errors costs at most \(\sqrt{2nP}\) times the uniform error. Thus the norm per subinterval is at most \(200C\sqrt T S_0\). There are at most \(9 L^{20}/u\) subintervals per band. Add squares in space and apply Cauchy-Schwarz in the bands. The bound before \(L^{1.3}/n\) is \(600C\sqrt n L^{10} S_0\sqrt{2L}\). This gives (F11).

## 5. Clipping and comparison [proved]

Take
\[
 S=\sqrt{R\log L/n},\qquad b_0=60,\qquad M_0=L^{18},\qquad M_*=L^{75}.
\]
Reuse \(Y,D_c,D_I,\theta\) from PARTNER.md §7 with these \(S,b_0\), and its kernel with \(M=M_0\). By (M1) and (F2), \(m\le S\) and
\(\Pr(|q|>60S)\le 2L^{-59^2/20}\le L^{-170}\).
Apply (B9) as in the proof of (B17) with \(b=400\), and the same mesh \(n^{-12}\) in interval starts. For \(\sqrt{D_I+n^{-40}}\) the mean is at most \(L^{-85}+n^{-20}\), the gradient at most \(20\sqrt{n/|I|}\,\mathcal D_I\). The bounds for \(\sqrt{D_I}\), including the mesh error, are therefore at most
\[
 L^{-85}+3n^{-6}+6000\sqrt L
        \begin{cases}
        L^{5-9}& |I|=M_0,\\
        L^{5-37.5}& |I|=M_*,\\
        L^{16}/\sqrt n& |I|=P .
        \end{cases}
\]
These are below \(L^{-3},L^{-31},L^{-74}\), respectively, with the three bounds and (F10)–(F11) simultaneous except with probability at most \(n^{-300}\). On that event the nonconstant Fourier coefficients of \(Y\) have phase gradients at most \(L^{16-74}/n\). They have zero mean. Apply (B9) with \(b=300\) through \(|l|\le n^{10}\) to get \(|\widehat Y_l|\le L^{-55}/n\) for \(l\ne0\), for some phase satisfying all these conditions. The crude gradient bounds used in (B9) follow as in §4 and the inequalities for the gradients just displayed before inserting (F11). For larger \(|l|\) integrate by parts using \(|Y'|\le4n^2\).

With the same \(\Delta=K_{\rm ker}*Y-Y,\ Q=q+\Delta\) as in (B18), we obtain
\[
\begin{split}
 \|Q\|_\infty&\le60.21S\le .333\delta,\qquad
 \|\Delta\|_\infty\le4 L/\sqrt n,\qquad
 \sup_{|I|=M_*}\big(M_*^{-1}\int_I|\Delta|^2\big)^{1/2}\le L^{-29}/\sqrt n,\\
 |\widehat\Delta_l|&\le L^{-55}/n,\qquad
 \widehat\Delta_l=0\quad (|2\pi l/P|\le1/M_0),\qquad
 \Delta=A_0',\quad \|A_0\|_\infty\le10 M_0 L/\sqrt n .
\end{split}                                                            \tag{F13}
\]
Indeed \(|q-Y|\le60.2 S\) and the kernel convolution costs at most \(100 L^{1-6}/\sqrt n\) by the first interval average. For the contrast use \(60.21\sqrt{(1+\log3/\log d)/40000}<.333\). The second interval average costs at most \(4L^{1-31}/\sqrt n\) by (B18)'s proof. The primitive is (B19). The resulting \(Q\) is smooth and periodic.

**Both spectral inclusions.** For either of the two line spectra \(\sigma(-\partial^2+q),\sigma(-\partial^2+Q)\), every point \(E\le2\) is within \(\eta/n\) of the other spectrum. Otherwise choose \(u\) an approximate eigenvector of norm 1 for the first operator in the offending ordering, residual at most \(.1\eta/n\), and \(v\) the resolvent of the other operator at \(E\) applied to \(\eta u/n\). Thus \(\|v\|_2\le1\), its residual has norm \(\eta/n\), and
\[
                       |\langle v,\Delta u\rangle|\ge .9\eta/n         \tag{F14}
\]
as in (B20), regardless of order.

For \(E\le1/(100M_0^2)\), use (B21) for \(w=u,v\) with \(R_0=L^{20}/\sqrt n\), since \(B,B+A_0\) are bounded by \(R_0\). With \(k=\sqrt{\max(0,E)}\) the bounds \(1000k+4000R_0,\ 20000R_0\) there apply since only the residual and norm bounds are used. In (B22) we now have \(20000 M_* R_0\le1\) and (F13), giving \(\|\Delta w\|_2\le L^{-28}/\sqrt n\) (use \(\|w\|_2\le1\)). For the part \(w_b\) on frequencies of magnitude above \(1/(4M_0)\), (B23)'s calculation gives, with \(b_*=L^4/\sqrt n\),
\[
 \|w_b\|_2\le 5000 M_0 b_*+
 20 M_0^2(1/n+L^{-28}/\sqrt n + b_*(1000k+4000R_0)+1000 b_*^2)
             \le L^{23}/\sqrt n .
\]
Since the low-low pairing vanishes, the right side of the absolute pairing estimate after (B23) is at most
\((2L^{-5}+4L^{47}/\sqrt n)/n<.1\eta/n\).

For \(1/(100M_0^2)\le E\le2\) use PARTNER.md §9 with its scale \(N\) there denoted by \(N_k=nk\). For functions supported on an interval of length \(P\), keep \(a,s,H\) of that argument, where \(s\) locally denotes the absolute sum of the Fourier coefficients. With \(h\le N_k/L^{20}\), the matrix term in (B25) contributes at most \(4L^7 a+20 L^{-2}H\) to the normalized increment by (B12) and (F11), the residual contributes \(2a\sqrt{h/N_k}\), and the product term contributes \(2P L^{-55}s/\sqrt{N_k}\) by Parseval as there. For longer increments use \(4L^{10}a\). Absorption and the identical Fourier shell argument give
\[
 H\le5L^{10}a+3P L^{-55}s/\sqrt{N_k},\qquad
 s\le100L(a+H)/\sqrt{N_k},\qquad
 s\le L^{12}a/\sqrt{N_k}.
\]
Indeed \(P/N_k\le70 L^{18}\) and the coefficient \(300 L^{1-55}P/N_k<.01\). For the cutoffs of §9.2 there we still have \(\sum_j a(w_j)^2\le10^{10}\) by the displayed bounds there with \(P>6n\) and \(1/k\le10L^{18}\). Consequently the pairing in (F14) is at most
\(10^{10}(P/N_k)L^{24-55}/n<.1\eta/n\).
Both cases contradict (F14).

## 6. Width and tests

**Proof of (F1).** Below \(1-8\eta/n\) the clipped one-dimensional spectrum is contained within \(8\eta/n\) of grid points \(j/n,\ 0\le j<n\). Indeed all original bands up to \(a_n\) satisfy the \(7\eta/n\) bound in (F2), and \(b_n\ge1-7\eta/n\). Each grid neighborhood through \(j=n\) meets the spectrum, by the reverse inclusion applied to \(0,b_1,\ldots,b_n\). The bottom is at least \(-\eta/n\). Thus all triple sums have distance at least \((.5-24\eta)/n\) from \(\lambda_*=1-.5/n\). If any term is at least \(1-8\eta/n\), the sum is at least \(1-10\eta/n\).

Use \(\rho=1-\sum Q(x_i)/\lambda_*\) as in DENSE.md §7. This gives \(|\rho-1|\le\delta\) by (F13), and a gap of radius at least \((.5-24\eta)/(n(1+\delta))\) about \(\lambda_*\). Spectral points of the tensor sum within \(10\eta/n\) of \(1-1/n\) and of 1 follow by adding two points within \(\eta/n\) of zero. The test for spectral distance for the pencil in DENSE.md §7 gives spectral points on opposite sides within \((.5+11\eta)/n\) of \(\lambda_*\), since \(\delta<\eta^2\). Thus the actual midpoint lies in \([1-2/n,1+1/n]\). Divide the length bounds by that midpoint and use \(s=P\sqrt{\lambda_{\rm mid}}/(2\pi)\) to obtain (F1), including the last bound since \(n\le40001 R\log d/\delta^2\).

**Numerical.** scripts/packed.py and scripts/packed.out test small rounded systems with 4, 8 and 15 gaps, at more moderate initial band sizes. Tests include preservation of masses, single-interval comparison, angular energy, vertical monotonicity, local gradient bounds, consecutive conditional references, partial products and the power margins. These supplement the component tests in DENSE.md and PARTNER.md, especially scripts/partner_stability.py for the spectral comparison. No numerical extrapolation is used in (F1).

**Limitation [proved parameter dependence].** The coefficient in (F1) is much smaller than in UNIFORM.md. This construction economizes period at fixed grid size and makes the gap occupy almost the full grid step. Its number of steps at a given contrast is exceptionally large.
