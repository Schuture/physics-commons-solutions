# Sums of squared amplitudes in the clipping argument

**Summary [proved].** For \(0<\delta\le 2\exp(-10^{100000})\) I obtain \(W_3(\delta)\ge .0025\delta^2/\log\log(2/\delta)\), with \(P=3200\lceil240\log\log(2/\delta)/\delta^2\rceil\). The cutoff for this improvement is extremely conservative. The uniform result with .0003 is in [PARTNER.md](PARTNER.md). This proof interpolates at the zeros of the quasimomentum derivative. An orthogonality relation eliminates the leading term in the interaction of distant indices. Bounds on sums of squares over groups of indices improve the estimate for the phase gradient and reduce the threshold for clipping. The proof retains the double logarithm.

## 1. Notation [proved]

Use [PARTNER.md](PARTNER.md) with
\[
 d=\log(2/\delta)\ge10^{100000},\qquad
 n=\lceil240\log d /\delta^2\rceil,\quad L=\log n,\quad P=3200 n.
\]
We have \(2d\le L\le2.02d\) as in (B1), and will use \(10^{100}\le L^{.001}\), \(L^{1000}\le\sqrt n\) throughout. Take the same nominal gaps of length \(.872/n\), with the same period adjustment and endpoint errors as in §1 there. Thus \(a_i\ge .127 i/n,\ b_i\le 1.001 i/n\), \(.87\le n g_i\le .874\), and \(g_i=b_i-a_i\). The midpoints \(m_i\) still denote the arithmetic midpoints.

Use the polynomials \(F,G,D\) of (B3), the phase shift in PARTNER.md §2 and the equation \(q=B'+B^2\). The estimates here replace (B4) and (B6)–(B18), using the same Gaussian path comparison (B8)–(B9) and integral estimate (B12). We give the changes needed in the spectral comparison of PARTNER.md §§8–9 at the end. The one-point input is still (M1), (M7) with \(nV\le.66,\ m\le L/n\) as there.

## 2. Interpolation at the critical points [proved]

Let \(C(z)=\prod_{i=1}^n(z-\zeta_i)\) denote the polynomial in (J1) of [ACTION.md](ACTION.md), so \(L_j(C)=0\). Use the following changes in §2.1 of PARTNER.md,
\[
 k_i=\sqrt{\zeta_i},\quad h_i(z)=C(z)/(z-\zeta_i),\quad H_{ij}=L_j(h_i),
 \qquad (f_i,j_i,d_i)=\frac n{h_i(\zeta_i)}
      \left(F(\zeta_i),G(\zeta_i),D(\zeta_i)/k_i\right).
\]
The two identities in (B4) and all of (B5) hold with these choices, since only the interpolation nodes and the values of the polynomials there have changed. The oscillating quantities are thus
\[
 U_i=f_i+j_i,\qquad Z_i=(f_i-j_i+2\mathrm i d_i)e^{2\mathrm i k_i x}.
\]

### 2.1 Normalization

In the notation of [PERIOD.md](PERIOD.md) §2, write
\[
 G_i(t)=\frac1{\sqrt t}\prod_{l\ne i}\frac{|t-\zeta_l|}{\sqrt{(t-a_l)(t-b_l)}}
 \quad (a_i\le t\le b_i),\qquad l_i=(ni)^{-1/2}.
\]
We need
\[
 .001\sqrt{n/i}\le G_i(t)\le 2\cdot10^6\sqrt{n/i}.                        \tag{W1}
\]
The ratio of largest to smallest is at most 100. The log oscillation from the factor for index \(l\) at distance \(a=|i-l|\) is bounded by \(-\tfrac12\log(1-.874^2/a^2)\) as in PARTNER.md §3. Thus the total log oscillation is at most
\[
 \tfrac12\log(1.001/.127)-\log(1-.874^2)
                 +\tfrac23\frac{.874^2}{1-.874^2/4}<\log100.
\]

Here is the weighted maximum argument of (P6)–(P8) with bounds for the present lengths. Write \(J_i=(\sqrt{a_i},\sqrt{b_i})\) and \(v_i=v(\sqrt{\zeta_i})\) for the maximum of the slit trace. Its interval has length between \(.43l_i\) and \(l_i\), with adjacent intervals of zeros of lengths at least \(.04l_i\), by rationalizing differences and the .001 endpoint error. For instance on the right use \(.126/(\sqrt{1.13}+\sqrt{1.001})>.04\), and the left spacing is larger than this bound. At the first left endpoint use the interval down to zero.

Choose \(i\) maximizing \(v_i\sqrt{\max(i,10^5)}\). In (P6), the two adjacent intervals of zeros contribute at least \(2\cdot.04/(.5\cdot.54)\) times \(v_i/l_i\) by convexity. Only indices \(j<i\) can contribute negatively and only for \(i>10^5\). For \(a=i-j\) the integral of the inverse squared distance over \(J_j\) and its reflection is at most
\[
     \frac{2\cdot2.01^2\sqrt{i/j}}{l_i(a-.874)(a-.002)}
            \le \frac{80\sqrt{i/j}}{l_i a^2}.
\]
Indeed the integral on \(J_j\) equals its length divided by the product of the distances to its endpoints. Rationalizing gives lower bounds \((a-.874)l_i/2.01\) and \((a-.002)l_i/2.01\) on those distances. With \(v_j/v_i\le\sqrt{i/j}\), the total loss in units \(v_i/l_i\) is at most \(80\sum_{j<i}1/(j(i-j))\le160(1+\log i)/i<.021\). It follows that \(v_i/l_i\le\pi/(.29-.021)\) at the maximizing index, and therefore \(v_j/l_j\le4000\) throughout. Also \(v_i/l_i\ge.21\) for every index by the single-interval comparison preceding (P7). The integral formula following (P8) bounds \(v_i\) below by \(g_i\min G_i/4\) and above by \(\pi g_i\max G_i/4\). These facts and the oscillation estimate prove (W1). In particular
\[
 \frac{|h_i(\zeta_i)|}{\prod_{l\ne i}\sqrt{(\zeta_i-a_l)(\zeta_i-b_l)}}
                      = k_i G_i(\zeta_i)\ge10^{-4}.                    \tag{W2}
\]

### 2.2 Matrix bound

The diagonal entry \(H_{jj}\) is the arcsine average of \(G_j\). For \(i\ne j\) we instead average the product of \(G_j(t)\) with
\[
       \frac{t-\zeta_j}{t-\zeta_i}
        -\frac{t-\zeta_j}{\zeta_j-\zeta_i}
      =-\frac{(t-\zeta_j)^2}{(t-\zeta_i)(\zeta_j-\zeta_i)} .
\]
The subtracted term has zero weighted average by \(L_j(C)=0\). With \(a=|i-j|\), both denominator factors in absolute value are at least \(.126a/n\), and so
\[
 k_i |H_{ij}|\le 10^{10}(1+a)^{-3/2},\qquad
                      \|\operatorname{diag}(k_i)H\|\le10^{11}.          \tag{W3}
\]
Here use \(\sqrt{i/j}\le\sqrt{1+a}\), then the row and column sums. This uniform estimate is useful for indices far apart in the grid.

## 3. Groups of indices [proved]

Write \(S_i=|f_i|+|j_i|+|U_i|+|Z_i|\). Apart from probability at most \(n^{-500}\), everywhere on the period one has
\[
 \begin{split}
 & |q|\le L/\sqrt n,\qquad |B|\le L^{1.39}/\sqrt n,\qquad
              \max_i S_i\le L^{.88},\\
 & \sum_{i\in J}S_i^2\le10^{100}(|J|+L^4)
                          \quad\text{for every consecutive index set }J,\\
 &             \sum_i S_i^2/k_i^2\le n L^{1.77}.                        \tag{W4}
 \end{split}
\]
We prove this using the same mesh of at most \(n^{12}\) spatial points and (B7) of PARTNER.md, including the partner roots. The latter estimate uses the midpoints \(m_i\) even though our interpolation uses the \(\zeta_i\).

### 3.1 Conditional moments

At a fixed point use the original roots and write \(z_l=n(\mu_l-m_l)\). For a consecutive set of \(r\) indices, conditional on **all** roots outside, the density relative to the reference law (E2) on that set is bounded by \(e^8(r+1)^3\). Indeed the factor involving \(\mu^{-1/2}\) has oscillation ratio at most \((8(r+1))^{1/2}\) by telescoping the endpoint ratios. Crossing pairs at distance \(a\) are at most \(2\min(a,r)\) and each costs log oscillation at most \(1/a^2\) as in (B7)'s proof. The total cost from the pairs is at most \(4+2\log r\). Thus with \(X_r=\sum_l z_l/\sqrt r\) on this set and \(s\) real, the conditional exponential moment is bounded by
\[
                  e^8(r+1)^3\exp(.66 s^2/8),
\]
using (E6) on the enclosing grid of length .874. This is a bound on \(\mathbb E e^{s X_r}\) without subtracting an additional conditional mean.

Put \(D_0=\lceil3600 L\rceil\) and
\[
 Y_i=\sum_{1\le|l-i|\le D_0}\frac{z_l}{l-i},\qquad T_i=e^{2|Y_i|}.
\]
Each one-sided sum, up to sign, is a sum of normalized prefixes \(X_r\) with weights \(w_r=\sqrt r(1/r-1/(r+1))\) for \(1\le r<m\), and \(w_m=1/\sqrt m\) for the last prefix of length \(m\le D_0\). The total weight is at most 2 by summation by parts, or comparison of \(\sum r^{-3/2}\) after the first term in the difference of square roots. More explicitly it is \(1+\sum_{r=2}^m(\sqrt r-\sqrt{r-1})/r\), whose tail is at most \(\int_1^m dt/(2t^{3/2})\). We also have \(\sum w_r(r+1)^{3/16}\le10\) by comparing with \(2^{3/16}\sum r^{-21/16}\) and including the last term separately.

Condition now only on the exterior of the neighborhood \(|l-i|\le D_0\). The prefix bounds persist by averaging. Using the moment at \(s=\pm128\) and taking the sixteenth root gives \(\mathbb E e^{\pm8 X_r}\le e^{86}(r+1)^{3/16}\). Jensen with the two sets of weights divided by 4 and missing mass at zero, for either sign of \(2Y_i\), yields
\[
   \mathbb E[T_i\mid\text{exterior}]\le10^{40},\qquad
   1\le T_i\le 10^{10} L^{1.748}=:M_0 .                                 \tag{W5}
\]
The last bound uses \(|z_l|\le.437\) and the harmonic sum. Empty sides cause no difficulty.

For a set \(J\), divide into \(2D_0+1\) residue classes. Within each class the neighborhoods are disjoint. The chord bound for \(e^{T_i/M_0}\) and successive conditioning in (W5) give, for \(m\) terms of one class,
\[
  \mathbb E\exp\left(\sum T_i/M_0\right)\le\exp(2\cdot10^{40}m/M_0).
\]
For \(|J|\ge L^4\), every class has at least \(L^3/15000\) terms, so the probability its sum exceeds \(10^{41}m\) is below \(n^{-1000}\). This uses \(L^{3-1.748}=L^{1.252}\). Union over all classes, sets, mesh points and both root systems. Smaller sets can be enlarged to \(\lceil L^4\rceil\). Thus, except with probability at most \(n^{-900}\),
\[
                      \sum_{i\in J}T_i\le10^{42}(|J|+L^4)              \tag{W6}
\]
at all points, for either system. For passage off the mesh use \(|\mu_l'|\le10\) from PARTNER.md §3, so \(|Y_i'|\le20 n(1+L)\) and a factor of two covers the change in \(T_i\).

### 3.2 Products and consequences

For \(a=|l-i|\ge1\), \(t\in[a_i,b_i]\), the logarithm of
\[
       \frac{|t-\mu_l|}{\sqrt{(t-a_l)(t-b_l)}}
\]
differs from \(z_l/(l-i)\) by at most \(4/a^2\). In fact for \(a=1\) use the endpoint ratio in (7) with .874. For \(a\ge2\) expand each log of distance divided by \(a/n\) at 1, with argument within \(.874/a\) of 1. The linear terms give the stated signed expression and the remainders cost at most \((.874/a)^2/(1-.874/a)\). For distances through \(D_0\) the total error is below 14. For the remaining distances the log sum has magnitude at most 1.06 by (B7) and the partial summation in PARTNER.md §3. Hence on (B7) both the full product and its reciprocal are at most
\[
                           e^{16}\sqrt{T_i} .                             \tag{W7}
\]
The same holds with the partner roots and their own \(T_i\).

In particular (W2) bounds \(|f_i|\le10^4e^{16}\sqrt{T_i}\), with the partner version for \(|j_i|\). By (B3), \(d_i^2\le|f_i j_i|+10^8\) since \(n^2|R_*(\zeta_i)|/h_i(\zeta_i)^2\le10^8\) by (W2). This proves the first amplitude and group bounds of (W4) by (W5)–(W6). The weighted estimate follows by \(k_i^2\ge .127 i/n\). For \(i\le 2L^4\) bound the harmonic sum by \(2+4\log L\) times \(L^{1.76}\), and on subsequent dyadic pieces use the group bound. The sum in units of \(n\) is at most \(8(2+4\log L)L^{1.76}+10^{103}L\le L^{1.77}\). The same calculation gives \(e^{32}\sum_i T_i/i\le .01 L^{1.77}\), using the smaller exponent 1.748 in (W5).

For \(B\) condition at each mesh point on the original cosines there. When they satisfy (B7) and (W6), the summands have independent symmetric signs and magnitudes at most \(1.3e^{16}\sqrt{T_i/(ni)}\) by (3) and (W7). The sum of squares is below \(L^{1.77}/n\). For the desired bound on \(B\) with an extra factor \(1/2\), the conditional failure probability is at most \(2\exp(-L^{2.78-1.77}/8)< n^{-900}\) by the same hyperbolic cosine estimate as in (B6). We impose only the conditions on the current cosines in this application, before taking the union bound. The mesh extension for \(B\) and the estimate for \(q\) follow as in PARTNER.md §3. Together with the probability for (B7), this proves (W4).

## 4. Fourier integrals [proved]

Use the constants
\[
                a=2.43,\qquad b=1.40,\qquad \nu=2a=4.86 .
\]
In §5 of PARTNER.md change the definition of \(A\) to
\[
 A=\max\left\{ L^{1.39},\sup_{k,I}\left|
               \sqrt{nk/h}\int_I B(x)e^{2\mathrm i k x}dx\right|\right\},
 \qquad 0<k\le2,\quad 1/k\le h=|I|\le nk/L^\nu .
\]
We prove, except with probability at most \(n^{-400}\),
\[
                         \text{(W4) holds and } A\le L^b .               \tag{W8}
\]
Equation (B11) holds on (W4) with \(\nu\) replacing 18 by exactly its subdivision proof. For indices in a consecutive set \(J\) with \(k/2\le k_i\le2k\), let \(S_J=10^{50}\sqrt{|J|+L^4}\), \(T=nk\). We have
\[
 \left(\sum_{i\in J}|Z_i(x+l)-Z_i(x)|^2\right)^{1/2}
    \le 300 L A S_J\sqrt{l/T}\qquad (0<l\le T/L^\nu).                   \tag{W9}
\]
In fact use (B12) on the direct sum of systems (B5) with \(N=T\), \(K=6A\), since the integral of each block has norm at most \(4A\sqrt{l/(n k_i)}\) by (B11). The vector of pairs \((U_i,Z_i)\) has norm at most \(S_J\). As for (B13), for lengths at most \(T/(20LK)^2\) absorb half the increment seminorm, obtaining \(2KS_J\), and use \(2S_J\) for the increment at longer lengths. If (W8) holds then the entire range allows absorption since \(60 L^{1+b-a}<1/2\), so the coefficient in (W9) improves from \(300 L A\) to \(12 A\).

### 4.1 Gradient and closure

For each normalized integral defining \(A\), the gradient norm on (W4) is at most
\[
                      10^{90}(L^{.885}+L^{1.5-a}A).                     \tag{W10}
\]
Use (B4) and (W3). For either exponential in (B5), we have to bound the vector of integrals of \(Z_i\) or its conjugate modulated by \(2(k\pm k_i)\) and divided by \(k_i\), with multiplier at most \(10^{11}\sqrt{k/(nh)}\) on its Euclidean norm. Outside \(k/2\le k_i\le2k\), integration by parts as in (B14) bounds the contribution by
\[
  10^{11}\sqrt{\frac{k}{nh}}\cdot
             \frac{2\sqrt n L^{.885}}k(1+hL^{1.39}/\sqrt n)
       \le 10^{12} L^{.885}.
\]
Here we used (W4) at the two ends and on the derivative vector under the integral, with \(Z_i'\) given by (B5).

Inside this range the \(k_i\) have spacing at least \(.03/T\) since the squared values have spacing at least \(.126/n\). Sort by absolute detuning \(|k\pm k_i|\). The central group below \(1/h\) has at most \(100T/h\) elements. At levels \([v/h,2v/h)\), \(v=1,2,4,\ldots\), take the at most two consecutive groups, each with size at most \(100Tv/h\). There are at most \(10 L\) nonempty groups since \(h\le 2n\). As \(T/h\ge L^\nu\), (W4) bounds the central vector of integrals **before** division by \(k_i\) by \(10^{52}\sqrt{Th}\).

For each remaining group take the same displacement \(l=h/(2v)\) for all its integrals. The multiplier \(e^{2\mathrm i(k\pm k_i)l}-1\) has magnitude at least \(2\sin(1/2)>.95\). Compare the translated integrals with the originals by changing variables. The two ends each cost at most \(l S_J\), and changing the amplitude under the integral costs \(300 L A h S_J\sqrt{l/T}\) by (W9). Thus the Euclidean norm in the group is at most
\[
               10^{56}\left(\sqrt{Th/v}+L A h\right).
\]
Adding squared norms and taking a root gives at most \(10^{58}(\sqrt{Th}+L^{1.5} A h)\). Now divide by \(k_i\ge k/2\), multiply by \(10^{11}\sqrt{k/(nh)}\), and use \(h/T\le L^{-2a}\). This proves (W10).

Use the parameter net and (B8) with \(b\) there equal to 500. The net and crude bounds in PARTNER.md §5.2 apply since \(|B|\le n^3\), \(h\ge1/2,\ k\ge n^{-1/2}\), and the deterministic full product in (W7) before using (B7) is bounded by \(8n\) directly by the telescoping estimate of PARTNER.md §3. In particular (W2) allows the same \(n^{20}\) bound on gradients. For the good paths the displacement \(Y_*\) of those tests satisfies
\[
 Y_*\le 300\sqrt L\,10^{90}
       \left(L^{.885}+L^{1.5-a}(A(\alpha_0)+1+Y_*)\right)+n^{-12}.
\]
Indeed all intermediate values of \(A\) are bounded by \(A(\alpha_0)+1+Y_*\), including the net error. The coefficient of \(Y_*\) on the right is below .01, since \(a>2\), and the constant part is below \(.02 L^b\). Thus \(Y_*\le .03 L^b+.011 A(\alpha_0)\). All normalized integrals have mean zero by stationarity and \(\mathbb E B=0\). Integrating the second endpoint, with error \(n^{-10}\) for rejected paths as in (B9), gives \(A\le L^{1.39}+1+.03 L^b+.011 A+n^{-10}\) off a set of probability \(\le n^{-410}\). This proves (W8) together with (W4).

## 5. Two phase derivative estimates [proved]

Let \(\mathcal D_I\) be the norm of the map from Euclidean phase increments to \(L^2(I)\) variations in \(q\). We claim on (W8)
\[
         \mathcal D_I\le\begin{cases}
         10^{90}/\sqrt n &(|I|\le L^{61}),\\
         L^{2.95}/\sqrt n &(|I|\le P).
         \end{cases}                                                   \tag{W11}
\]
As in the proof of (B15) the required columns are
\(\operatorname{Im}(e^{-2\mathrm i k_i x}Z_i)+2B f_i/k_i\), followed by the factor \(10^{11}/n\) from (W3). The second terms cost at most \(2 L^{1.39+.885}\sqrt{|I|}\) before the factor, by (W4), fitting either bound with room.

**A synthesis inequality.** For an interval of length \(l>0\), divide the frequency variable \(k_i\) into bins of width \(1/l\). If the Euclidean norm of coefficients \((z_i)\) in each bin is at most \(M\), the operator with columns \(z_i e^{-2\mathrm i k_i x}\), from Euclidean space to \(L^2\) of the interval, has norm at most \(20 M\sqrt l\). To see this, majorize the interval by a translate of \(2(1-|x|/l)_+\) as in (B15). The weighted Gram entries between bins of distance \(j\) are at most
\[
                 |z_i z_{i'}|\, 20l/(1+j)^2
\]
by the bound \(\min(2l,8/(l\xi^2))\) on the triangular transform, since for \(j\ge2\) one has \(|\xi|\ge2(j-1)/l\). Each block thus has norm at most \(20l M^2/(1+j)^2\) by Cauchy. Take the row and column sums of these bounds, then a square root. The estimate holds for either sign in the exponential.

For \(l=|I|\le L^{61}\), the full set of frequencies has spacing at least \(.06/n\). Each bin has at most \(20 n/l\) elements, with \(n/l\ge L^4\). Apply the synthesis inequality to the amplitudes \(Z_i\) at the initial point and then to their derivatives at each point, integrating the latter bound on the remainder of the interval as in (B15). In the latter application take the norm on the full interval before restricting to its remainder. By (W4) the two bin bounds are \(10^{52}\sqrt{n/l}\) and \(2\|B\|_\infty\) times this number. This gives synthesis norm at most \(10^{55}\sqrt n\), proving the first estimate.

For the other estimate use dyadic bands \(k\le k_i<2k\) starting at \(1/(3\sqrt n)\), at most \(2L\) bands. In a band put \(T=nk\). Work on an interval of length \(l\le T/L^\nu\), so every bin of width \(1/l\) has at most \(100T/l\) elements. Frozen initial amplitudes have synthesis norm at most \(10^{55}\sqrt T\). As in (B15), update the amplitudes by successive left-endpoint approximations, bisecting each time. At step \(j\ge1\) on intervals of length \(l'=2^{-j}l\), take bins of width \(1/l'\). The changed amplitudes in each bin have Euclidean norm at most
\[
        12 A\cdot 10^{50}\sqrt{100T/l'+L^4}\sqrt{l'/T}
                          \le 10^{53} A
\]
by the improved (W9), since the endpoint displacement is either 0 or \(l'\). Each updated interval costs \(20\cdot10^{53}A\sqrt{l'}\). Adding squares across intervals, each step costs at most \(10^{55}A\sqrt l\), and \(\lceil12L\rceil\) steps together cost at most \(10^{57} L^{1+b-a}\sqrt T\). The final error is less than 1 by the same derivative bound as in (B15), now using \(\|Z_i'\|_\infty\le2\|B\|_\infty L^{.88}\). Thus the norm in a band on such an interval is at most \(10^{58}\sqrt T\).

There are at most \(3202 L^\nu/k\) such intervals needed to cover the period. Sum squares in the intervals and apply Cauchy over bands to get at most \(10^{61}L^{a+.5}\sqrt n\) for this synthesis norm, also for conjugate columns. Since \(a+.5=2.93\), (W11) follows.

## 6. Clipping [proved]

Use the cutoffs of PARTNER.md §7 with
\[
 S=\sqrt{\log L/n},\quad b_0=5.12,\qquad M=L^{1.10},\qquad M_*=L^{19}.
\]
In the two arguments of \(\theta\) replace 10 by 100. Thus
\[
 Y=\int_0^q\theta(100(|t|/S-b_0)-1)dt,
 \qquad D_c=\theta(100(|q|/S-b_0))^2,\qquad |q-Y|\le5.14 S .
\]
The squared derivative of the scalar function defining \(Y\) is at most \(D_c\). As in (B16), \(m\le .001 S\) and \(5.119^2/1.32>19.8\), giving
\[
           \mathbb E D_c\le L^{-19.8},\qquad
                          \mathbb E Y^2\le L^{-19.8}/n .
\]
For the latter use \(|Y|\le(|q|-b_0 S)_+\) and integrate the bound
\(2\exp(-n((5.119 S)^2+t^2)/1.32)\) on \(\Pr(|Y|>t)\) with \(2t\,dt\). The strict excess over 19.8 absorbs the constant in both estimates.

Apply (B9) on (W8) to
\[
 \left(n^{-40}+|I|^{-1}\int_I Y^2\right)^{1/2},\qquad |I|=M,M_*.
\]
Its gradient length is bounded by \(\mathcal D_I/\sqrt{|I|}\) by Cauchy. Use the mesh of spacing \(n^{-12}\) in the starting point as in (B17), with \(|Y|\le1\) deterministically. The mean is at most \(L^{-9.9}/\sqrt n+n^{-20}\). Thus outside the exceptional set, the root mean square is bounded by
\[
     L^{-9.9}/\sqrt n+4n^{-6}+300\cdot10^{90}\sqrt{L/(n|I|)}
      \le\begin{cases} L^{-.04}/\sqrt n,&|I|=M,\\
                       L^{-8.95}/\sqrt n,&|I|=M_* .
          \end{cases}                                                 \tag{W12}
\]
For \((n^{-40}+P^{-1}\int_0^P D_c)^{1/2}\) use the gradient bound \(200\mathcal D_{[0,P]}/(S\sqrt P)\). By (W11), (B9) and the mean bound, the square root is at most \(L^{-9.85}\). All three conclusions and (W8) thus hold together outside a set of probability at most \(n^{-300}\).

Now for \(0<|l|\le n^{10}\), the Fourier coefficient \(\widehat Y_l\) has zero mean. The gradient on this event is bounded by \(L^{2.95-9.85}/(\sqrt{3200}n)\) as for (B17). Applying (B9) once more gives a phase satisfying all the preceding good events with \(|\widehat Y_l|\le L^{-6.36}/n\) for every nonzero index. Here the exponent before absorbing constants is \(2.95-9.85+.5=-6.4\). For the remaining tail use \(|Y'|\le20n\) and integration by parts. The crude gradient and magnitude bounds in (B8) for the tests above follow as for (B17), also using (W2), (W3) and the bound \(8n\) on the products.

Use exactly the kernel \(K\) of §7.1 there at scale \(M\), with \(\Delta=K*Y-Y,\ Q=q+\Delta\). Equations (W12) and the kernel bounds in that section give
\[
 \begin{split}
 &\|K*Y\|_\infty\le100 L^{-.04}/\sqrt n\le .01 S,qquad
                   \|Q\|_\infty\le5.15 S\le .333\delta,\\
 &\|\Delta\|_\infty\le4 L/\sqrt n,\qquad
 \sup_{|I|=M_*}\left(M_*^{-1}\int_I|\Delta|^2\right)^{1/2}
                                             \le L^{-8.9}/\sqrt n,\\
 &\sup_l |\widehat\Delta_l|\le L^{-6.36}/n,\qquad
              \widehat\Delta_l=0\quad (|2\pi l/P|\le1/M).
 \end{split}                                                           \tag{W13}
\]
For the supremum bound use Cauchy on each interval of length \(M\), then sum the pointwise kernel bound over those intervals. For the second line bound translated \(L^2\) norms using \(1+\|K\|_1\le4\). The contrast check is \(5.15\sqrt{\log(2.02d)/(240\log d)}<.333\). The periodic primitive of \(\Delta\) obeys (B19).

## 7. Spectral comparison [proved]

Take \(u,v,w,V,r,k\) as in PARTNER.md §8 and assume failure of the spectral part of (B2). Thus (B20) holds and \(\|w\|_2\le1000,\ \|r\|_2\le1/n\).

### 7.1 Lower energies

For \(E\le1/(100M^2)\) the same proof of (B21) applies, keeping the upper bound \(R_0=L^{17}/\sqrt n\) for the primitive terms. Since \(20000 M_* R_0\le1\), (B22) with (W13) gives \(\|\Delta w\|_2\le L^{-8.7}/\sqrt n\). In (B23) use \(b_*=L^{1.39}/\sqrt n\), replacing \(L^{-21.7}\) by \(L^{-8.7}\). The estimate on \(w_b\) in frequencies \(|\xi|>1/(4M)\) becomes
\[
                \|w_b\|_2\le30000 M b_*\le L^{2.6}/\sqrt n.
\]
Indeed \(k\le1/(10M)\), and even after multiplying the \(L^{-8.7}/\sqrt n\) term by \(20M^2\) it is less than \(M b_*\). The same low-frequency support cancellation then bounds \(|\langle v,\Delta u\rangle|\) by
\(2 L^{2.6-8.7}/n+4L^{6.2}/n^{3/2}<.1/n\), contradicting (B20).

### 7.2 Higher energies

Assume \(1/(100M^2)\le E\le2\). Use the one-period comparison of PARTNER.md §9.1 with \(N=n k\), writing \(A_0\) for the size \(\|w\|_2+\|w'\|_2/k+n\|r\|_2\) on a supporting interval of length \(P\). As there, put \(s=\sum_l|\widehat w_l|\), and use (B25) to define the system \(z=(z_+,z_-)\). We claim
\[
                              s\le L^{2.47} A_0/\sqrt N .                \tag{W14}
\]
Use the increment quantity \(H\) of (B26) **restricted to** \(0<h\le N/L^{2a}\). We still have \(\|z\|_2\le2 A_0\). Applying (B12) within this restricted range with \(K=2L^b\) from (W8), and using the translated Fourier calculation at (B26) with (W13), gives
\[
 H\le 4 L^b A_0+20 L^{1+b-a}H+
            2 A_0 L^{-a}+2P L^{-6.36}s/\sqrt N .
\]
Here the third term bounds the residual and the last term uses \(\sum_l|M_l(h)|^2=Ph\) just as there. Since \(1+b-a=-.03\), this implies
\[
                   H\le6 L^b A_0+3P L^{-6.36}s/\sqrt N.                \tag{W15}
\]

For each sign use directly the squared sum of all coefficients of \(z_\sigma\) at shifted index magnitudes \(|l+\sigma kP/(2\pi)|\) below \(P L^{2a}/N\). There are at most \(3P L^{2a}/N\) such indices, and the squared sum is at most \(4 A_0^2/P\). Hence their absolute sum is at most \(4L^a A_0/\sqrt N\). For larger shifted index magnitudes use dyadic shells starting at \(P L^{2a}/N\) with translation by \(P/(4b_1)\) for shell lower end \(b_1\). This is within the restricted length range. Each shell contains at most \(4b_1\) indices and costs at most \(H/\sqrt N\) in absolute sum, by the difference argument following (B26). There are at most \(10L\) shells per sign needed for \(|l|\le n^5\). For the tail of \(\widehat w\) use the same derivative estimate as at (B26). Consequently
\[
                       s\le100(L^a A_0+L H)/\sqrt N.
\]
Insert (W15). The coefficient of \(s\) is bounded by \(300\cdot32000 L^{1-6.36+1.10}<.01\) since \(k\ge1/(10M)\). This proves (W14) by \(1+b<a\).

Finally use the cutoffs and summation of PARTNER.md §9.2. The estimate \(\sum_j A_0(w_j)^2\le10^{10}\) there uses just the same completed square and the lower bound on \(k\), which has increased. From (W13) and (W14) we get
\[
 |\langle v,\Delta u\rangle|
    \le P\frac{L^{-6.36}}n\frac{L^{4.94}}{N}10^{10}
    \le 32000\cdot10^{10} L^{-6.36+4.94+1.10}/n<.1/n.
\]
This contradicts (B20). We have proved (B2).

## 8. Width and audit

**Conclusion [proved].** PARTNER.md §10 now applies with precisely the same endpoint and spectral errors. With \(\Lambda=1-.308/n\) use \(\rho=1-\sum_{j=1}^3 Q(x_j)/\Lambda\). The width is at least
\[
          .603/n\ge .0025\,\delta^2/\log d,
             \qquad n\le241\log d/\delta^2.
\]
The cubic side is between \(P/8\) and \(P/4\) actual gap midpoint wavelengths. In particular the large-\(d\) coefficient improves by a factor greater than eight and the side parameter decreases by the same factor.

**Numerical checks.** scripts/groups.py and scripts/groups.out test the weighted maximum bounds, interpolation at the critical points, the matrices after subtraction, the amplitude products, conditional moments, synthesis in bins, shifts within detuning groups, the low and high shell estimates, and the scalar inequalities at the lower limit. In small tests up to 23 gaps the gradients agreed with numerical differences within \(2\cdot10^{-10}\). Matrix tests go up to 270 gaps. The support, derivative and stability steps also have the tests in scripts/partner_stability.py.

**Dependencies and limits [proved inputs and heuristic assessment].** All inputs are identified above and in PARTNER.md. The proof of (W6) needs disjoint neighborhoods after removing the distant factors. It uses no independence among the roots. The estimates on sums of squares do not directly improve the largest low-index term in the weighted norm in (W4). The suprema over Fourier coefficients and short integrals still cost powers of \(L\), so this calculation does not suffice for clipping at a constant times \(n^{-1/2}\).
