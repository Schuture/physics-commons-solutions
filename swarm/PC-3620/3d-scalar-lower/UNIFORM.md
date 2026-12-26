# A larger uniform double-logarithm constant

**Summary [proved].** For all \(0<\delta\le1/2\), smooth additive media give
\(W_3(\delta)\ge .0005\,\delta^2/\log\log(2/\delta)\). The proof uses a constant grid and a grid with linearly increasing band lengths up to \(d=\log(2/\delta)=303\). From there on it uses the partner and clipping argument with \(n=\lceil1030\log d/\delta^2\rceil\), \(P=300n\). This improves the uniform constant .0003 of PARTNER.md. We estimate the matrix for interpolation at the midpoints by separating a discrete Hilbert transform. We also bound local mean squares of interpolation values. In the clipping step it is enough to estimate the expected maximum over a finite list of phase tests. This avoids requiring a very small exceptional probability for the average of the cutoff over a full period.

## 1. Scales [proved]

Use [PARTNER.md](PARTNER.md), with its equation labels (B1)–(B26). We give all changes to the estimates for
\[
 d=\log(2/\delta)\ge303,\qquad n=\left\lceil 1030\log d/\delta^2\right\rceil,
 \quad L=\log n,\quad P=300n .
\]
We have
\[
       L\ge613,\qquad 2d\le L\le2.03d,\qquad L^{47.74}\le\sqrt n,          \tag{U1}
\]
by \(2d+\log(1030\log d/4)\le L\le2d+\log(1031\log d/4)\), checking the endpoints and derivatives. Use the closed trajectory of PARTNER.md §§1–2, now with nominal gaps \(((i-.853)/n,i/n)\). The momentum-area adjustment of [ACTION.md](ACTION.md) (J5)–(J7) gives period \(P=300n\), with errors in each energy endpoint at most \(.0105/n\), since \(2\pi/300<.147\) and \(\pi/300+\pi^2/(4\cdot300^2 n)<.0105\). Thus in scaled energy the enclosing intervals are again a unit grid of length .874, now centered at \(i-.4265\). We keep **arithmetic midpoints** \(m_i\) as interpolation nodes, and use (B3)–(B5). For the one-point tail as at (B16), now
\[
       m\le L/n,\qquad n V\le.598 .
\]
Indeed with \(r=.853,\ C=300\), (M7) of [MOMENTUM.md](MOMENTUM.md) has \(\kappa<.5,\ U<.5977\) and extra terms in \(nV\) at most \((L^2+L)/n<.0001\).

Write
\[
             H_*=\|\operatorname{diag}(k_i) H\|,\qquad k_i=\sqrt{m_i},
                      \quad S_i=|U_i|+|Z_i|.
\]
Here \(H_{ij}=L_j(h_i)\) is as in (B4). The logarithm of \(n\) is large, yet constants in passing to powers of \(L\) matter.

## 2. Midpoint interpolation [proved]

We show
\[
                              H_*\le .63 L .                              \tag{U2}
\]
Use \(p_j=nm_j\in[j-.437,j-.416]\), \(r_j=ng_j/2\in[.416,.437]\). For the normalized arcsine measure of \(u\in[-r_j,r_j]\) put
\[
 W_j(u)=\left(1+\frac{u}{p_j}\right)^{-1/2}
           \prod_{l\ne j}\left(1-\frac{r_l^2}{(p_j+u-p_l)^2}\right)^{-1/2},
                  \quad A_j=\int u W_j(u).
\]
The diagonal entry \(k_j H_{jj}\) is \(\int W_j\), and in \(k_i H_{ij}\) for \(i\ne j\) the extra factor in the integral is \(\sqrt{p_i/p_j}\,u/(p_j-p_i+u)\), by (J1). We have \(W_j<8.9\) from the factor 4.2 in PARTNER.md §2.1 and \(\sqrt{.584/.136}<8.9/4.2\). In detail, \(r_l+|p_l-(l-.4265)|\le .437\) by enclosure. For \(a=|j-l|\), this gives \(r_l/|p_j+u-p_l|\le .437/(a-.437)\le.781/a\), so the product estimate there applies. In particular \(|A_j|\le8.9\cdot.437\cdot2/\pi<2.5\).

Here is a bound using both sides of the midpoint,
\[
 \left|\log\frac{W_j(u)}{W_j(-u)}\right|
        \le .52+1.1/j+.7/\min(j,n+1-j).
\]
The square-root factor outside the product costs at most \(\frac12\log((j+.0105)/(j-.8635))\le1.1/j\) by checking \(j=1\) and using \(\log(1+x)\le x\) thereafter. For paired indices \(j\pm a\), compare \(-\frac12\log(1-r^2/x^2)\) for the two radii and the two absolute distances at reflected arguments. Their changes are at most .021 and .042, respectively, and \(x\ge a-.458\). The derivative bounds in \(r,x\) are \(4.26,3.43\) at \(a=1\), and \(.8/a^2,.46/a^3\) thereafter, by differentiating. Counting each pair twice, this costs less than
\[
 2(.021\cdot4.26+.042\cdot3.43)
        +2(.021\cdot.8+.042\cdot.46)\cdot 2/3<.52.
\]
For unpaired indices the log factor is between zero and .53 at \(a=1\), and between zero and \(.18/a^2\) thereafter. Sum from \(a=\min(j,n+1-j)\), using \(\sum_{a\ge b}a^{-2}\le b^{-1}+b^{-2}\) for \(b\ge2\), to get the last term. By reflection, in bounding \(A_j\) we can multiply the bound on \(\int |u| W_j\) by the hyperbolic tangent of half the log bound. For \(j\ge2\) that integral is at most \(4.2\sqrt{1.584/1.126}\cdot .437\cdot2/\pi<1.4\). Using also \(|A_1|<2.5\), we obtain
\[
                     |A_j|\le .37+2.2/j+.49/(n+1-j).
\]

In the off-diagonal terms take the linear part \(\sqrt{p_i/p_j} A_j/(p_j-p_i)\). The absolute remainder is bounded by \(2.2\sqrt{1+a}/a^2,\ a=|i-j|\), since the integral of \(u^2\) is \(r_j^2/2\), the two denominator bounds are \(.979a,.542a\), and \(\sqrt{p_i/p_j}\le\sqrt{(1+a)/.563}\). Its norm is at most 19 by row and column sums. Split the linear part as
\[
            \frac{A_j}{p_j-p_i} -
                \frac{A_j}{\sqrt{p_j}(\sqrt{p_j}+\sqrt{p_i})}.
\]
In the first term the matrix with off-diagonal entries \(1/(p_j-p_i)\), zero diagonal, has norm at most \(\pi+.072\). Indeed the error from \(1/(j-i)\) costs at most \(2(.021/.979)\sum_{a\ge1}a^{-2}<.072\). For that latter matrix use compression to the first \(n\) Fourier modes on \([0,2\pi]\) of multiplication by \(\mathrm i(t-\pi)\) or its negative, by integration by parts.

For the last term take absolute values and bound by \(|A_j|/\sqrt{p_i p_j}\). Since \(\sum 1/p_j\le L+3\), its norm is at most
\[
      \sqrt{L+3}\big(.37\sqrt{L+3}+4.6\big).
\]
For the estimate on \(\|(A_j/\sqrt{p_j})\|_2\) use \(p_j\ge .563j\), \(\sum j^{-3}\le1.5\), \(\sum j^{-2}<1.65\). The two fractions cost at most \(2.2\sqrt{1.5/.563}+.49\sqrt{1.65/.563}<4.6\). Thus the full norm is at most \(36+.37(L+3)+4.6\sqrt{L+3}\le .63 L\), proving (U2).

## 3. Initial bounds and sums of squares [proved]

Except with probability \(n^{-500}\) or less the following hold everywhere on the period:
\[
 \begin{split}
 &|q|\le 2 L/\sqrt n,\qquad |B|\le b_*:= L^{4.15}/\sqrt n,\qquad
                   \max_i S_i\le S_0,\qquad H_* S_0\le L^{3.45},\\
 &\sum_{i\in J} S_i^2\le6500^2 |J|\qquad
                      (J\text{ consecutive},\ |J|\ge L^{10}).            \tag{U3}
 \end{split}
\]
Use (B7), with the same proof. In that proof the first failure probability is below \(n^{-550}\) also under (U1). At a mesh point the tail exponent \(2\cdot14^2/.66>593\) pays for the density ratio \(\exp(6(1+L))\), mesh of at most \(n^{12}\) points and all sets and both systems of roots. The passage off the mesh uses only \(|\mu_i'|\le10\). Thus the bound on \(q\) follows by \(30\sqrt L\le2L\).

Put \(D_0=\lceil3600L\rceil\le3601L\). Use the product estimates in PARTNER.md §3, retaining the constants there. We have
\[
 S_0=7\cdot .437\exp(.894(1+\log(3601 L))+1.06),\qquad
             R=8(3601 L)^{.874}\exp(1.06).
\]
For the far terms in that proof the denominator in grid units is now at least \(a-.458\) at distance \(a\), which changes none of the constants for \(a\ge D_0\). For the nearer factors of \(f_i,j_i\) use \(1+.447/a\) since \(.437/.979<.447\), and for \(B\) keep the enclosing-grid bound. Then \(S_i\) is at most \(3(|f_i|+|j_i|)+.874\) by (B3), and either amplitude is at most \(S_0/7\). The product bound \(R\) for \(B\) gives a conditional sum of squared sign coefficients at most \(1.3^2 R^2(1+L)/n\) there. Thus the threshold \(35\sqrt L\) times the square root of that bound has failure probability at most \(2e^{-35^2 L/2}\) given the current good cosines. As in that proof use the mesh and the deterministic derivative bound on \(B\) to extend this with 36 replacing 35. The two comparisons
\[
      36\sqrt{L(1+L)}\,1.3R\le L^{4.15},\qquad .63 L S_0\le L^{3.45}
\]
hold at \(L=613\) and persist by the powers.

### 3.1 A conditional estimate

We prove the second line of (U3). Use the conditional moment argument of [GROUPS.md](GROUPS.md) §3.1, with the following sharper estimate of the constants. That argument for conditional moments of prefixes uses (E6) with the same enclosing width .874. It requires no asymptotic lower bound on \(L\). For \(z_l=n(\mu_l-m_l)\), any consecutive set of \(r\) indices and \(X_r=\sum z_l/\sqrt r\) on it,
\[
 \mathbb E[e^{s X_r}\mid\text{all exterior roots}]
                       \le e^8(r+1)^3 \exp(.66s^2/8).
\]
This follows from the density bound proved there by counting the crossing pairs. Define
\[
 Y_i^*=\sum_{20<|l-i|\le D_0} z_l/(l-i),\qquad T_i=\exp(2|Y_i^*|).
\]
Conditional on the exterior of \(|l-i|\le D_0\), the moment estimates still apply by averaging. On each side use the prefixes of length \(r\) starting at distance 21, with their sign chosen appropriately. By partial summation on a side of length \(m\) the weights multiplying \(X_r\) are
\[
 w_r=\frac{\sqrt r}{(20+r)(21+r)}\quad(1\le r<m),
 \qquad w_m=\sqrt m/(20+m).
\]
Their sum is \(\sum_{r=1}^m(\sqrt r-\sqrt{r-1})/(20+r)\le\int_0^\infty (20+x)^{-1}d\sqrt{x}=\pi/(2\sqrt{20})<.355\). Also \(\sum w_r(1+r)^{3/8}\le13\) by bounding with \(2^{3/8}(1+\sum r^{-9/8})\). Empty sums are zero.

Apply Jensen with these weights from both sides divided by .71 and missing mass at zero. For either sign of \(2Y_i^*\) this uses the moment at \(s=\pm1.42\). Estimate that moment by taking the eighth root of the moment at \(8s\), giving at most \(e^{1+.66\cdot1.42^2}(r+1)^{3/8}\). Hence
\[
 \mathbb E[T_i\mid\text{exterior}]\le
       2(1+ e^{1+.66\cdot1.42^2}\cdot26/.71)<800,\qquad
              T_i\le M_0:=(181 L)^{1.748}.
\]
For the deterministic bound use \(|z_l|\le.437\) and \(\sum_{a=21}^{D_0}a^{-1}\le\log(D_0/20)\).

Divide each \(J\) of size at least \(L^{10}\) into residue classes modulo \(2D_0+1\), with disjoint neighborhoods within each class. A class has \(m\ge L^9/15000\) indices. The chord inequality \(e^{.1x}\le1+.106x\) on \([0,1]\) and successive conditioning show that the exponential moment of its sum of \(T_i\) at \(.1/M_0\) is at most \(\exp(.106\cdot800m/M_0)\). Thus the probability of a class average above 1000 is at most \(e^{-15m/M_0}\le n^{-1000}\). Union over classes, consecutive sets, mesh and both root systems, as for (W6). By \(|(Y_i^*)'|\le20n(1+L)\), passage off the mesh gives an average of \(T_i\) at most 1100 throughout every such \(J\). The partners use their own \(T_i\).

### 3.2 Application to products

The magnitude of \(f_i\) is the product of \(|z_i|\) with
\(\prod_{l\ne i}(1+z_l/(p_l-p_i))\).
For \(a=|l-i|\le20\) each factor is at most \(1+.447/a\). For \(20<a\le D_0\) its log is at most \(z_l/(l-i)+.010/a^2\), by \(\log(1+x)\le x\) and \(|p_l-p_i-(l-i)|\le.021\). Beyond \(D_0\) the log sum is at most 1.06 by (B7) and its partial summation estimate. Thus
\[
       |f_i|\le .437\exp\big(.894\sum_{a=1}^{20}1/a+1.06+.002\big)
                                     \sqrt{T_i}\le32\sqrt{T_i}.
\]
For the far estimate, starting at \(D_0+1\) only decreases the majorant used for \(D_0\). The same estimate applies separately to \(j_i\). Now \(6\cdot32\sqrt{1100}+.874<6500\) proves (U3), using the triangle inequality for root mean squares.

## 4. Phase derivatives [proved]

In the definition of the short Fourier integral bound \(A\) in PARTNER.md §5 replace \(L^{4.1}\) by \(L^{4.15}\) and \(L^{18}\) by \(L^{2a}\), with
\[
                    a=7.95,\qquad b=5.7.
\]
Then outside probability at most \(n^{-400}\) we have (U3) and
\[
  A\le L^b,\qquad
  \mathcal D_I\le
    \begin{cases}
     L^{2.7}/\sqrt n &(|I|\le L^{37.1}),\\
     L^{12.95}/\sqrt n &(|I|\le P),
    \end{cases}                                                          \tag{U4}
\]
where \(\mathcal D_I\) is the norm of \(D_\alpha q\) into \(L^2(I)\).

The proofs of (B11)–(B13) apply with these parameters and \(S_0\) from (U3). Indeed the bisection remainder in (B12) uses just \(n\sqrt{2n P}\,2^{-\lceil12L\rceil/2}\le1\). On (U3) the gradient in (B14) has upper bound
\[
                H_*S_0\big(4\sqrt L+5000 L^{1.5-a} A\big).
\]
This follows line by line there using \(\sum k_i^{-2}\le4n L\), the spacing \(.2/(nk)\) on \(k/2\le k_i\le2k\) by \(.979/4>.2\), the estimate \(10\cdot160\sqrt{2\pi}<5000\) for the increment term, (U3) and \(2+2L^{4.15-a}+10\pi/\sqrt L\le4\). For the closure, the proof of (B8) applies with (U1) since it only requires the displayed bounds on powers of \(n\) and \(L\ge613\). On the same parameter net the maximum displacement \(Y_*\) on a successful path satisfies
\[
 Y_*\le .41 L^b+.18(A(\alpha_0)+1+Y_*)+n^{-12}.
\]
Here \(300\cdot4 L^{3.45+1-b}<.41,\ 300\cdot5000 L^{3.45+2-a}<.18\), and we used the same net error of 1. Thus \(Y_*\le.51 L^b+.22 A(\alpha_0)\). Integrating the other endpoint as in §5.2 there gives \(A\le L^{4.15}+1+.51 L^b+.22 A+n^{-10}\) except with probability \(n^{-410}\) or less. This yields \(A\le L^b\). Also \(80 L^{1+b-a}<.03\), so the sharpened (B13) with \(8 A S_0\) holds.

For the full-period bound use the band calculation of (B15) with \(a\) in place of 9. In the approximation by successive left endpoints the synthesis norm multiplier is bounded by \(14(1+8\cdot13 L^{1+b-a})<16\), before the final error of at most 1. Thus with the factor \(H_*/n\) the oscillatory columns cost at most
\[
            20\sqrt{602}\, L^{3.45+a+.5}/\sqrt n<.65 L^{12.95}/\sqrt n .
\]
The columns \(2B f_i/k_i\) cost at most \(4 H_* S_0 L^{4.15+.5}\sqrt{|I|}/n\). At \(|I|\le P\) this is below \(.05 L^{12.95}/\sqrt n\), and at \(|I|\le L^{37.1}\) it is below \(.05 L^{2.7}/\sqrt n\).

For the short interval of length \(l\le L^{37.1}\) we use the synthesis inequality in GROUPS.md §5 with constant 4. In detail, bin frequencies \(k_i\) with width \(1/l\). If the coefficients in each bin have Euclidean norm at most \(M_1\), the synthesis norm of the columns \(z_i e^{-2\mathrm i k_i x}\) is at most \(4\sqrt l\,M_1\). Majorize the interval by a translate of \(2(1-|x|/l)_+\). Its Fourier transform is bounded in modulus by \(\min(2l,8/(l\xi^2))\). For bins of distance \(j\) the Gram block norm is at most \(2l M_1^2\) for \(j\le1\), and \(2l M_1^2/(j-1)^2\) thereafter, by Cauchy as in the cited proof. The row and column sums are bounded by \((6+4\pi^2/6)l M_1^2<16l M_1^2\).

A bin contains at most \(4n/l\) indices by the spacing \(.48/n\). One can extend it to a consecutive set of size at least \(L^{10}\) within that bound, since \(n/l\ge L^{10}+1\). By (U3) use \(M_1=6500\sqrt{4n/l}\) for \(Z_i\), and \(2 b_* M_1\) for \(Z_i'\) by (B5). Freeze at the left endpoint and integrate the bound for the derivatives over the remaining intervals, taking the synthesis bound on the full interval before restriction. This costs at most \(4\sqrt l\,M_1(1+2b_* l)\). Conjugation has the same bound. Since \(2 b_* l<.01\), after the factor \(H_*/n\) the cost is below \(.7 L^{2.7}/\sqrt n\). This proves (U4).

## 5. Clipping using an expected maximum [proved]

Use
\[
          M=L^{8.4},\qquad M_*=L^{37.1},\qquad S=\sqrt{\log L/n}.
\]
In PARTNER.md §7 take \(b_0=10\) and change 10 in the two cutoffs to 200,
\[
 Y=\int_0^q\theta(200(|t|/S-b_0)-1)\,dt,\qquad
 D_c=\theta(200(|q|/S-b_0))^2 .
\]
In particular \(|q-Y|\le10.01 S\), the squared scalar derivative of \(Y\) is at most \(D_c\), and \(|Y|\le(|q|-10 S)_+\). By the one-point estimate of §1 with \(m\le .001 S\),
\[
       \mathbb E D_c\le L^{-83.2},\qquad \mathbb E Y^2\le L^{-83.2}/n.         \tag{U5}
\]
Indeed \(\Pr(|q|\ge10S+t)\le 2\exp(-n((9.999S)^2+t^2)/1.196)\) for \(t\ge0\), and \(2.392 L^{83.2-9.999^2/1.196}<1\). Use \(t=0\) for the first claim and integrate with \(2t\,dt\) for the second.

For \(J\le n^{14}\) smooth real or complex tests \(X_j\) on the phase torus we will use
\[
 \mathbb E\max_j |X_j-\mathbb E X_j|
                  \le 32\sqrt L\, \mathbb E\max_j\|\nabla X_j\|.          \tag{U6}
\]
To prove this, use the two endpoints of the Gaussian path of PARTNER.md §4 and Jensen in the second endpoint, then integrate the expected maximum speed. At each time, conditional on the phase, the real and imaginary velocities are centered Gaussian with standard deviations at most \(\sqrt{2\pi}\max_j\|\nabla X_j\|\). For the absolute maximum over those \(2J\) real variables use both signs and the moment generating function to bound its expectation by that standard deviation bound times \(\sqrt{2\log(4J)}\). Indeed the exponential of the maximum at a positive tilt is bounded by the sum of exponentials, and one minimizes the resulting log bound divided by the tilt. Multiply by \(\sqrt2\) for the complex modulus, then by \(\pi/2\) for the path length. This gives (U6), with no requirement on the gradient at intermediate times beyond its expectation.

Use the kernel \(K\) of PARTNER.md §7.1 at scale \(M\). Consider three separate lists of tests,
\[
 \begin{split}
    &K*Y(x),\\
    &\left(n^{-40}+M_*^{-1}\int_x^{x+M_*}Y(t)^2\,dt\right)^{1/2},\\
    &\widehat Y_l,\qquad 0<|l|\le n^{10}.
 \end{split}
\]
Use mesh spacing at most \(n^{-12}\) in \(x\) on the period, with at most \(n^{14}\) points. Everywhere the tests and gradient lengths are bounded by \(n^{20}\), as for (B17). In detail (B4)–(B5) and the deterministic product bounds give \(|f_i|,|j_i|\le8n,\ |B|\le n^3\), sufficient for a bound \(n^{10}\) on \(\|\nabla q\|\). Taking the derivative of the root mean square uses Cauchy so the regularization adds no loss. The contribution to the expected maximum gradient from failure of (U3) or (U4) is at most \(n^{-380}\).

The three bounds needed on the event in (U4) are, respectively,
\[
        .7\,\frac{L^{2.7}}{\sqrt{nM}},\qquad
             \frac{L^{2.7}}{\sqrt{n M_*}},\qquad
      \frac{L^{12.95}}{\sqrt{nP}}
                    \left(P^{-1}\int_0^P D_c\right)^{1/2}.
\]
For the first one use \(\|K\|_2=\sqrt{4/(3\pi M)}\) by Plancherel on its tapered multiplier, and the short bound of (U4) on the interval of length \(2ML\) centered at \(x\). For each tail use intervals of length \(ML\) starting at distances \(j ML,\ j\ge1\), and \(|K(t)|\le 4M^{-1}(1+|t|/M)^{-2}\). Thus the sum of the kernel norms used costs at most \((\sqrt{4/(3\pi)}+14 L^{-1.5})/\sqrt M\). These intervals have length at most \(M_*\). For the second test use Cauchy on the derivative of the root mean square. For the third use the Cauchy estimate at (B17), with the full-period bound of (U4).

In (U6) the expected gradient of the last list is bounded by \(L^{12.95-41.6}/(\sqrt{300}\, n)+n^{-380}\), by (U5) and stationarity. The means of these Fourier tests are zero. The means of the first and second lists have magnitudes at most \(3 L^{-41.6}/\sqrt n,\ L^{-41.6}/\sqrt n+n^{-20}\), respectively, by (U5) and \(\|K\|_1\le3\). By Markov's inequality, with probability of failure at most \(32/120\) for each list, its maximum deviation is bounded by \(120\sqrt L\) times the corresponding upper bound on expected maximum gradient. The three estimates therefore hold together with (U4) for some phase, since \(3\cdot32/120+n^{-400}<1\).

The first list extends off the mesh with error at most \(60n^{-11}\) by \(|Y'|\le20n\). The second extends with error at most \(2n^{-6}\) by \(|Y|\le1\) and the square-root inequality. For \(|l|>n^{10}\) use integration by parts with \(|Y'|\le20 n\). Take \(\Delta=K*Y-Y,\ Q=q+\Delta\). Together the bounds give
\[
 \begin{split}
 &\|K*Y\|_\infty\le .065 S,\quad \|Q\|_\infty\le10.075 S\le .333\delta,\\
 &\|\Delta\|_\infty\le8 L/\sqrt n,\qquad
     \sup_{|I|=M_*}\left(M_*^{-1}\int_I |\Delta|^2\right)^{1/2}
                                          \le L^{-14.35}/\sqrt n,\\
 &|\widehat\Delta_l|\le L^{-27.8}/n\quad(\text{all }l),\qquad
       \widehat\Delta_l=0\quad(|2\pi l/P|\le1/M).
 \end{split}                                                          \tag{U7}
\]
For clarity, \(120\cdot .7 L^{.5+2.7-4.2}<.06\sqrt{\log L}\), and
\(10.075\sqrt{\log(2.03d)/(1030\log d)}<.333\). For the second line use \(4\cdot130 L^{2.7+.5-18.55}\le .86 L^{-14.35}\), taking translated norms and \(1+\|K\|_1\le4\). For the third, \(125L^{.5+12.95-41.6}/\sqrt{300}\le .8 L^{-27.8}\). The multiplier for \(\Delta\) has magnitude at most 1. The primitive estimate (B19) becomes \(20 M L/\sqrt n\) using (U3).

## 6. Spectral estimates [proved]

Suppose the spectral part of (B2) fails at energy \(E\). Use \(u\) as in (B20) and normalize \(v=.001(H_q-E)^{-1}u/n\). Thus
\[
    |\langle v,\Delta u\rangle|\ge .0009/n,\qquad
    \|w\|_2\le1,\qquad \|r\|_2\le.001/n,                                 \tag{U8}
\]
where \(w=u,v\) and \(r=(H_V-E)w\) as in PARTNER.md §8. Put \(k=\sqrt{\max(E,0)}\). With \(V=C'+B^2\) we have \(\|C\|_\infty,\|B\|_\infty\le R_0:=L^{9.9}/\sqrt n\) since \(21 L^{9.4}<L^{9.9}\).

### 6.1 Low energies

For \(E\le1/(100M^2)\), (B21) with the normalizations (U8) gives
\[
          \|w'\|_2\le k+4 R_0,\qquad
              \|(|\partial|-k)w\|_2\le20 R_0 .
\]
These inequalities follow by dividing the bounds there for \(1000w\) by 1000. Now \(20 M_* R_0\le.2\). Using the mean-square interval estimate of (B22) with (U7),
\(\|\Delta w\|_2\le 3 L^{-14.35}/\sqrt n\).
For the projection \(w_b\) onto \(|\xi|>1/(4M)\), (B23) gives
\[
 \|w_b\|_2\le5 M b_*+20 M^2\big(.001/n+3L^{-14.35}/\sqrt n+
                  b_*(k+4R_0)+b_*^2\big)\le10 M b_* .
\]
Here \(k\le1/(10M)\) and (U1) absorbs the lower-order terms. The low parts pair to zero through \(\Delta\) by (U7). Thus as in PARTNER.md §8
\[
 |\langle v,\Delta u\rangle|\le
        60 L^{8.4+4.15-14.35}/n+
         800 L^{2(8.4+4.15)+1}/n^{3/2}<.0007/n,
\]
contradicting (U8).

### 6.2 Higher energies

For \(1/(100 M^2)\le E\le2\) use the one-period argument of PARTNER.md §9.1. For a function on one supporting interval write \(A_0=\|w\|_2+\|w'\|_2/k+n\|r\|_2,\ s=\sum_l|\widehat w_l|,\ N=nk\), and use (B25). The norm of \(z\) is still at most \(2A_0\) since \(b_*/k\le10 M b_*\). As in GROUPS.md §7.2 restrict \(H\) from (B26) to \(h\le N/L^{2a}\). With \(A\le L^b\) and (U7), (B12) gives
\[
 H\le4 L^b A_0+20L^{1+b-a} H+2 L^{-a} A_0
                          +2P L^{-27.8}s/\sqrt N .
\]
The term with \(s\) follows from the exact translated Parseval identity \(\sum_l|M_l(h)|^2=Ph\) in that section of PARTNER.md. Hence \(H\le7 L^b A_0+3P L^{-27.8}s/\sqrt N\).

For each sign, take the central shifted indices below \(P L^{2a}/N\) in magnitude as in (W14). Their absolute sum is at most \(4 L^a A_0/\sqrt N\) by Cauchy. Starting at that threshold, each dyadic shell up to index \(n^5\) costs at most \(H/\sqrt N\) by the difference multiplier at translation \(P/(4b_1)\) for shell lower bound \(b_1\). This uses \(b_1\ge1\) and the count at most \(4b_1\) on the two sides. There are at most \(10 L\) shells per sign. The remaining tail for \(w\) costs at most \(2\sqrt P A_0 n^{-5/2}\) as at (B26). Since each coefficient of \(w\) is the average of the two corresponding coefficients, we have
\[
 s\le(5L^a A_0+10 L H)/\sqrt N
                  \le 6 L^a A_0/\sqrt N .                              \tag{U9}
\]
For the last step substitute the bound on \(H\), using \(70 L^{1+b-a}<.1\) and \(30(P/N)L^{1-27.8}\le30\cdot3000 L^{1-27.8+8.4}<.01\).

Return to \(u,v\) on the line and use the cutoffs of PARTNER.md §9.2. The square-sum norm of \(A_0\) of the pieces is at most 4 for each function. Indeed \(\|w'\|_2/k\le2\) by the completed square, so the three square-sum bounds there are now
\[
      1,\quad 2+10\sqrt2/(kP),\quad
      .001+40\sqrt2\,kn/P+100\sqrt2\, n/P^2 .
\]
Then (U7), (U9) and the same pairing calculation give
\[
  |\langle v,\Delta u\rangle|\le
        \frac{3000\cdot36\cdot16}n L^{8.4-27.8+2a}<.0004/n .
\]
This too contradicts (U8). We have obtained (B2).

## 7. Combining contrasts [proved]

### 7.1 The clipped construction for \(d\ge303\)

Use \(\Lambda=1-.559/(2n)\). Before clipping, the one-dimensional spectrum lies in the allowed bands by (4). On the nominal grid the sums with index total \(n-1\) have upper endpoints summing to \(1-.559/n\), since \(3(1-.853)=.441\), and for total \(n\) the lower endpoints sum to 1. By (J7), after closing the motion the change in either sum is bounded by
\[
            \frac{\sqrt 3\pi}{300n}+\frac{3\pi^2}{4\cdot300^2 n^2}.
\]
Indeed the sum of the three square roots of nominal endpoints is at most \(\sqrt3\) by Cauchy. The bounds extend to the corresponding lower and higher index totals by monotonicity. After clipping, every spectral point up through 2 lies within \(.001/n\) of the closed adjusted allowed set, by §6. The bottom is at least \(-.001/n\), so a sum using an energy above 2 is harmless. Thus the threefold spectral sum has distance from \(\Lambda\) at least
\[
     \frac1{2n}\left(.559-\frac{2\sqrt3\pi}{300}
                         -\frac{3\pi^2}{2\cdot 300^2 n}-.006\right)
                    >\frac{.5167}{2n}.
\]
Now use \(\rho=1-\sum Q(x_i)/\Lambda\) as in PARTNER.md §10. By (U7), \(\|\rho-1\|_\infty\le .999\delta/\Lambda<\delta\). The tensor and endpoint arguments give width at least
\[
              .516/n\ge .0005\,\delta^2/\log d
\]
since \(n\le1031\log d/\delta^2\).

### 7.2 The ramp for \(d\ge8\)

This step also gives a shorter period for the middle range compared to RAMP.md. For \(d\ge8\) put
\[
 T=d+8,\qquad n=\lceil20.25 T/\delta^2\rceil,\qquad P=300n .
\]
Use the centered ramp and adjustment of [RICE.md](RICE.md) §1 and the moment bounds (I3)–(I4) from §2 there. This proof does not require its characteristic-function estimates. Set \(v=.5587,\ y=.3332\). Then
\[
 n>7\cdot10^8,\quad n\le20.251 T/\delta^2,\qquad
                  m/\delta\le .00004,\qquad n V\le v .
\]
For instance substitute the lower bound \(20.25 T e^{2d}/4\) for \(n\) in the mean bound of (I4). After dividing by \(\delta\), the result decreases for \(d\ge8\), since it is a constant times \(e^{-d}(2d+\log(20.25 T/.084))/T\). At the left endpoint it is below .000035. For \(nV\) use \(n m^2\le.695^2\log^2(n/.021)/n\), decreasing on the range, giving an upper bound on \(nV\) below .558613.

Apply (M9) in MOMENTUM.md with \(u=y\delta,\ t=nu/v\). Its hypothesis holds since \(b_n\le1.001\) and the total length of the adjusted gaps is at most \(.958+.021=.979\). We have
\[
 \sqrt{2 t(Vt+m)}\le\sqrt{2\cdot20.251\,y(y+.00004)T/v}<2.84\sqrt T .
\]
The probability of \(\|q-m/2\|_\infty\ge y\delta+m/2\) is thus bounded by
\[
       6 P\sqrt T\,e^{-2.0119 T}
             \le \frac{6\cdot300\cdot20.251}{4}
                         T^{3/2}e^{-16-.0119 T}<1,
\]
using \(20.25 y^2/(2v)>2.0119\) and maximizing at \(T=1.5/.0119\).

Put \(\Lambda=1-1/(2n),\ \lambda_*=\Lambda-3m/2\). On success \(3\|q-m/2\|_\infty\le\delta\lambda_*\), and \(.98<\lambda_*\le1\). As in RICE.md §5, use \(\rho=1-\sum(q(x_i)-m/2)/\lambda_*\) and (I2). This gives width at least
\[
        \frac{.588-2\sqrt3\pi/300-15/(300^2 n)}
             {n(1+2e^{-8})}\ge .02722\,\frac{\delta^2}{d+8}.
\]

### 7.3 Endpoints

Use §7.2 for \(8\le d<303\). For \(\log4\le d<8\), use MOMENTUM.md with \(n=\lceil145d/\delta^2\rceil,\ P=300n\). As in PARTNER.md §10, the minimum of \((\log d)/(d+c)\) for \(c\ge0\) on either interval is attained at an endpoint of its closure, by the derivative sign. Take the minimum of
\[
    \frac{.02722\log 303}{311},\quad\frac{.02722\log 8}{16},\quad
    \frac{.0027\log 8}{8},\quad \frac{.0027\log(\log 4)}{\log4},
\]
all above .0005. The first is between .00050008 and .00050010. Throughout, \(P=300n\) and the cubic side is in \([P/8,P/4]\) actual gap midpoint wavelengths.

## 8. Checks and scope

**Numerical.** The new tests in scripts/uniform.py and scripts/uniform.out include the skew matrix and remainder, reflected weights, far products, Jensen and synthesis inequalities, the kernel and a Gaussian path comparison, and the scalar margins of §§1–7. The matrix norm of the remainder was below .60 through 256 gaps in the displayed trials. Tests of the inputs and spectral comparisons are in scripts/partner.py, scripts/partner_bounds.py, scripts/partner_stability.py and scripts/groups.py. None of the sampling establishes a bound for all parameters. Scalar comparisons in the proof are powers, geometric bounds and elementary functions, with the series bounds in ASYMPTOTIC.md §3 sufficient to check the rounded numbers.

**Dependencies [proved as used].** The proof uses PARTNER.md, RICE.md §§1–2, MOMENTUM.md, the conditional estimate and synthesis and shifted-index arguments of GROUPS.md, and the stated elementary inputs there. The calculations used from GROUPS.md are supplied with their adjusted constants. In particular the much larger lower cutoff on \(d\) in the main theorem of GROUPS.md plays no role in this proof. No new external theorem is needed.

**Limits [heuristic].** An expected maximum suffices because all clipping tests are taken at the same phase, and the earlier phase derivative bounds fail on a set of very small probability. A pointwise estimate at one spatial position alone would not control the maximum over the Fourier coefficients. The residual loss in the width is still \(\log d\).
