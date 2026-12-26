# Direct integration of the phase derivatives

**Summary [proved].** For \(d=\log(2/\delta)\ge228\), take \(n=\lceil963\log d/\delta^2\rceil\) and \(P=3200 n\). Smooth additive scalar densities on the cube of side \(P\) give a relative width at least \(.603/n\), with side in \([P/8,P/4]\) actual gap midpoint wavelengths. Combined with the two smaller-\(d\) ranges of [UNIFORM.md](UNIFORM.md) this gives \(W_3\ge.000625\,\delta^2/\log d\) for every \(0<\delta\le1/2\). The main change is to integrate the derivatives in the individual gaps using **the same arcsine parameter** in all the gaps. This keeps the frequencies well separated and removes the norm of a polynomial interpolation matrix. Sharper conditional moments and a product estimate using both sides of each gap make this work starting at \(d=228\).

## 1. Orbits and normalization [proved]

Use the notation and equations of [PARTNER.md](PARTNER.md), with changed estimates as follows. Set
\[
       L=\log n,\qquad L\ge463,\qquad 2d\le L\le2.04d,
                      \qquad \sqrt n\ge L^{37.7}.                        \tag{R1}
\]
Indeed \(L-2d\) lies between \(\log(963\log d/4)\) and \(\log(964\log d/4)\), giving the comparisons at 228 and thereafter by differentiation. For the last inequality use increase of \(L/\log L\). Take nominal gaps \(((i-.872)/n,i/n)\). The period adjustment of [ACTION.md](ACTION.md) (J5)–(J7) applies with \(2\pi/3200<.128\). The errors on either endpoint in scaled energy are at most \(\pi/3200+\pi^2/(4\cdot3200^2 n)<.001\). For the adjusted gaps this gives
\[
           [na_i,nb_i]\subset[i-.873,i+.001],\qquad
             n a_i\ge .127 i,\qquad ng_i=n(b_i-a_i)\le .874 .
\]
With \(m_i=(a_i+b_i)/2\), take the closed trajectory and the half-turn partner of PARTNER.md §2, with polynomials \(F,G,D\) as in (B3), roots \(\mu_i,\nu_i\) of \(F,G\) respectively, trace potential \(q\) and ground logarithmic derivative \(B\). We use uniform linear phase \(\alpha\). In (M1), (M7) of [MOMENTUM.md](MOMENTUM.md) we have
\[
            m\le L/n,\qquad nV\le .653 .                                \tag{R2}
\]
In fact \(r=.872\) gives \(\kappa<.5\), \(U<.6529\). The extra terms in \(nV\) are at most \((L^2+L)/n\).

For \(-1\le s\le1\) put
\[
 \begin{split}
      &t_i=m_i+s g_i/2,\qquad k_i=\sqrt{t_i},\qquad
        h_i=(-1)^{n-i}\prod_{l\ne i}\sqrt{(t_i-a_l)(t_i-b_l)},\\
      &(f_i,j_i,d_i)=\frac n{h_i}(F(t_i),G(t_i),D(t_i)/k_i).
 \end{split}
\]
Define \(U_i=f_i+j_i,\ Z_i=(f_i-j_i+2\mathrm i d_i)e^{2\mathrm i k_i x}\) as in (B5). That system applies at each \(s\), since it follows directly from (B3). With \(d\tau(s)=ds/(\pi\sqrt{1-s^2})\),
\[
 \partial_{\alpha_i}q=\frac1n\int\frac{f_i'}{k_i}d\tau,
       \qquad
 \partial_{\alpha_i}B=\frac1{2n}\int\frac{f_i-j_i}{k_i}d\tau .            \tag{R3}
\]
Here and below primes on the amplitudes denote differentiation in \(x\). Indeed \(\nabla_\alpha q\cdot T_0^{-1}v(z)=F_x(z)\) by the proof of (B4). Applying \(L_i\) of (J1) to both sides and changing the integral variable to \(s\) gives the first formula. The second follows by applying \(\partial_x+2B\) to both sides, using \((\partial_x+2B)(f_i-j_i)=2 f_i'\) and \(q=B'+B^2\). Both sides have spatial mean zero by periodicity of the logarithm defining \(B\) and by \(d_i'=k_i(j_i-f_i)\). Any nonzero solution of the homogeneous scalar equation has constant strict sign. This proves (R3).

We will estimate norms at fixed \(s\) and integrate by the triangle inequality. Since the consecutive left endpoints and the consecutive right endpoints are each separated by at least \(.998/n\), the **common** choice of \(s\) gives \(t_{i+1}-t_i\ge.998/n\). In particular spacing of the \(k_i\) is at least \(.49/n\) globally, and at least \(.24/(nk)\) among indices in \([k/2,2k]\), by rationalizing the differences. Also
\[
 \sum_i k_i^{-2}\le4nL,\qquad
 S_i:=|U_i|+|Z_i|\le3(|f_i|+|j_i|)+.874 .
\]
For the sum use \(n t_i\ge i-.873\) and harmonic summation. For the other estimate use \(d_i^2=f_i j_i-n^2(t_i-a_i)(t_i-b_i)\) by (B3).

## 2. Starting bounds [proved]

Off a phase set of measure \(\le n^{-200}\), throughout the spatial period and simultaneously for all \(s\),
\[
 \begin{split}
  &|q|\le L/\sqrt n,\quad |B|\le b_*:=L^{3.8}/\sqrt n,\quad
                        S_i\le S_0:=L^{2.54},\\
  &\left(\sum_{i\in J} S_i^2\right)^{1/2}\le 1650\sqrt{|J|}
      \quad(J\text{ consecutive},\ |J|\ge L^{11}).                     \tag{R4}
 \end{split}
\]
We include details to track the powers at the lower cutoff in (R1).

### 2.1 Conditional comparison

In scaled energy units write \(z_i=n(\mu_i-m_i)\). For \(r\) consecutive indices, the conditional normalized density given all exterior roots, relative to the unweighted reference law of ENERGY.md (E2) on those \(r\) gaps, is at most
\[
                           1+8r .                                      \tag{R5}
\]
Here the reference includes the interactions within the set. By the crossing-pair calculation in PARTNER.md §3, the log oscillation due to a fixed exterior root in gap \(I_j=[na_j,nb_j]\), acting on a variable in \(I_i\), is at most
\[
                 \int_{I_i}\int_{I_j}\frac{dy\,dx}{2(x-y)^2} .
\]
The extra weight \(x^{-1/2}\) has the same bound with \(I_j\) replaced by the negative half-line, since \(\int_{-\infty}^0(x-y)^{-2}dy=1/x\). Enlarge the union of the interior intervals to its span, of length at most \(r\), and the exterior intervals together with the negative half-line to both exterior half-lines at distance .126 from that span. This is allowed also at the left end, since \(na_1\ge.127\). Integrating gives a total log oscillation at most \(\log(1+r/.126)\), implying (R5) after normalization.

For the reference law use (E6) on the enclosing grid of width .874 as in the proof of (B7), since \(-4\log\cos(.874\pi/2)/\pi^2<.66\). Thus for \(X_r=r^{-1/2}\sum_{i\in J}z_i\),
\[
       \mathbb E[e^{u X_r}\mid\text{exterior}]\le
                     9r\exp(.66 u^2/8) \qquad (u\in\mathbb R).
\]
The partner roots have the same law by the half-turn. At a mesh of spacing at most \(n^{-10}\) with at most \(n^{12}\) points use the two-sided tail \(18r\exp(-2\cdot9^2 L/.66)\) at \(9\sqrt L\), from optimizing \(u\). Union over sets and both root systems. By the deterministic bounds in PARTNER.md §3, \(|\mu_i'|,|\nu_i'|\le10\), so with failure probability below \(n^{-220}\) one has
\[
                  \left|\sum_{i\in J}z_i\right|\le9.5\sqrt{L|J|}        \tag{R6}
\]
everywhere, also for the partners. In particular \(|q|\le19\sqrt{L/n}\le L/\sqrt n\).

### 2.2 Products at a gap

For any \(t\in[a_i,b_i]\) consider
\[
        p_l(t)=\frac{|t-\mu_l|}{\sqrt{(t-a_l)(t-b_l)}}\qquad(l\ne i).
\]
The following estimates also apply to \(\nu\). At distance \(a\) from \(i\), the product of the two factors, or its reciprocal, is at most
\(\sqrt{(a+.874)/(a-.874)}\). Indeed bound each by the square root of the ratio of the larger to smaller distances from \(t\) to that gap's endpoints, enlarging each gap to its enclosing interval, inserting a missing factor with this majorant if necessary. With \(u=nt-(i-.436)\), the squared bound is
\[
                 \frac{(a+.437)^2-u^2}{(a-.437)^2-u^2},
\]
largest at \(|u|=.437\). Thus through distance 12 the cost is at most 26. Through distance \(D\ge10\) the cost is at most \(3.2D^{.874}\). For the latter, the first ten factors give less than 22. For \(a\ge11\), \(\operatorname{artanh}(.874/a)\le .874/a+1/a^3\) by its series. Sum to get at most \(.874\log(D/10)+.005\) beyond the first ten in the logarithm.

For \(a=|l-i|\ge13\),
\[
      \left|\log p_l(t)-z_l/(l-i)\right|\le .6/a^2 .                     \tag{R7}
\]
Indeed with \(v=n(m_l-t)\) we have \(|v-(l-i)|\le.438\), and the log equals
\(\log(1+z_l/v)-\tfrac12\log(1-(ng_l/(2v))^2)\).
By the log series, after multiplying by \(a^2\) the error is at most
\[
  \frac{.437\cdot.438}{1-.438/13}
         +\frac{(.437/(1-.438/13))^2}{1-.437/(13-.438)}<.6 .
\]
Summing for \(a>D\ge12\) and using (R6) and partial summation on each side as in PARTNER.md §3 gives
\[
        \left|\sum_{|l-i|>D}\log p_l(t)\right|
                \le9.5\cdot4.2\sqrt{L/D}+1.2/D .
\]
For instance on one side the weights of the successive prefix sums divided by square roots of their lengths sum, in the normalized-prefix representation, to \(\sum_{r\ge1}(\sqrt r-\sqrt{r-1})/(D+r)\le\pi/(2\sqrt D)\) by integration, less than \(2.1/\sqrt D\).

Take \(D=\lceil490L\rceil\). The product and reciprocal over all other gaps are bounded by
\[
                    R=3.2(491L)^{.874}e^{1.82}.
\]
Thus \(|f_i|,|j_i|\le.874 R\), so \(S_i\le6R\le L^{2.54}\). At each mesh point condition on the cosines of the original system satisfying (R6) there. The independent fair sine signs in the formula for \(B\) have coefficients bounded by \(1.3R/\sqrt{ni}\) as in PARTNER.md §3. The probability of exceeding \(21\sqrt L\) times the upper bound \(1.3 R\sqrt{(1+L)/n}\) for the Euclidean norm is at most \(2e^{-21^2 L/2}\), by the exponential moment of the signs. Use the mesh union bound and \(|B'|\le n^7\) as there. Since \(22\cdot1.3 R\sqrt{L(1+L)}\le L^{3.8}\), this gives the first line of (R4) with total failure probability below \(n^{-205}\).

### 2.3 Groups of indices

For the second line of (R4), put \(D_0=\lceil22500L\rceil\) and
\[
  Y_i^*=\sum_{12<|l-i|\le D_0}\frac{z_l}{l-i},\qquad
             T_i=e^{2|Y_i^*|},\qquad M_0=(1876L)^{1.748}.
\]
Then
\[
  T_i\le M_0,\qquad
       \mathbb E[T_i\mid\text{exterior of } |l-i|\le D_0]\le45 .
\]
The first uses \(|z_l|\le.437\) and \(\sum_{a=13}^{D_0}1/a\le\log(D_0/12)\). For the second use the partial sums on each side starting at distance 13. On a side of length \(m_1\) the weights multiplying the signed variables \(X_r\) are
\[
      w_r=\frac{\sqrt r}{(12+r)(13+r)}\ (r<m_1),\qquad
                      w_{m_1}=\sqrt{m_1}/(12+m_1).
\]
An empty side contributes nothing. Summation by parts bounds \(\sum w_r r^\beta\) by \(\int_0^\infty(12+x)^{-1}d(x^{.5+\beta})\) for \(\beta=0,.2\). At zero this is \(\pi/(2\sqrt{12})\). For .2 split the integral at 12 to get at most \((1+.7/.3)12^{-.3}<1.59\).

Use Jensen with the weights of both sides divided by .91 and the missing weight at zero. For either sign of \(2Y_i^*\) it suffices to bound the moment at \(u=\pm1.82\). Condition first on the exterior of the given prefix. Taking the fifth root of the bound at \(5u\) in §2.1 gives at most \((9r)^{.2}\exp(.66\cdot5u^2/8)\). Average to condition only on the exterior of the neighborhood. Thus the two signs together cost at most
\[
            2(1+e^{1.37}9^{.2}\cdot 3.18/.91)<45 .
\]

For \(|J|\ge L^{11}\), divide the indices into residue classes modulo \(2D_0+1\). Each class has size \(m_2\ge L^{10}/100000\), and its neighborhoods are disjoint. As in UNIFORM.md §3.1, using \(e^{.1x}\le1+.106x\) on \([0,1]\) and conditioning successively gives an exponential moment of the sum at \(.1/M_0\) at most \(\exp(.106\cdot45 m_2/M_0)\). The probability of a class average above 60 is at most \(\exp(-m_2/M_0)\le n^{-1000}\). Take a union over classes (fewer than \(n\)), consecutive sets, mesh and both root systems. Since \(|(Y_i^*)'|\le20n(1+L)\), off the mesh the average of \(T_i\) is at most 64 on any such \(J\), except with failure probability at most \(n^{-950}\).

For the products through distance 12 use 26. From 13 through \(D_0\) use (R7) with total error at most .1. Beyond \(D_0\) the log sum is bounded in magnitude by .27 from §2.2. Thus
\[
                  |f_i|\le .874\cdot26 e^{.37}\sqrt{T_i},
\]
and likewise for \(j_i\) with its own variables. Since \(6\cdot.874\cdot26 e^{.37}\cdot8+.874<1650\), the triangle inequality gives the second line of (R4). This completes the probability estimate, with no net in \(s\).

## 3. Phase derivatives [proved]

Take the short Fourier integrals of PARTNER.md §5 with parameters
\[
 a=6.8,\quad b=4.8,\quad
 A=\max\left\{L^{3.8},\sup_{k,I}|X(k,I)|\right\},\quad
 X(k,I)=\sqrt{nk/h}\int_I B(x)e^{2\mathrm i kx}dx ,
\]
where \(0<k\le2\) and \(1/k\le h=|I|\le nk/L^{2a}\). As there, let \(\mathcal D_I\) denote the norm of the phase derivative of \(q\) from Euclidean space into \(L^2(I)\). Off a phase set of measure at most \(n^{-100}\), (R4) holds and
\[
 A\le L^b,\qquad
 \mathcal D_I\le\begin{cases}
             13000/\sqrt n & (|I|\le L^{29.6}),\\
             40000 L^{a+.5}\sqrt P/n & (|I|\le P).
               \end{cases}                                             \tag{R8}
\]

### 3.1 Short integrals and closure

On (R4), (B11) holds with \(2a\) replacing 18 by the same subdivision. Fix \(s\). For consecutive \(J\) with \(k_i\in[k/2,2k]\) put
\[
 T=nk,\qquad S_J=1650\sqrt{\max(|J|,\lceil L^{11}\rceil)} .
\]
This bounds the norm of the vector of pairs \((U_i,Z_i)_{i\in J}\), extending the set in (R4) if necessary. The direct sum estimate of [GROUPS.md](GROUPS.md) (W9) gives
\[
 \left(\sum_{i\in J}|Z_i(x+l)-Z_i(x)|^2\right)^{1/2}
         \le 300 L A S_J\sqrt{l/T}\qquad (0<l\le T/L^{2a}).             \tag{R9}
\]
For clarity, the coefficient matrices of (B5) have norms \(\le2|B|\), and integral norms \(\le4 A\sqrt{l/(n k_i)}\) by (B11). Apply (B12) with \(N=T,K=6A\) to their direct sum. The use here has \(T\ge1\) whenever \(J\ne\varnothing\), and \(T\le2n\). The final bisection error estimate only requires \(n\sqrt{2nP}\,2^{-\lceil12L\rceil/2}\le1\). Up to length \(T/(20LK)^2\) this absorbs half the increment seminorm and bounds it by \(2K S_J\), and above that length use \(2S_J\) for the increments. Once \(A\le L^b\), the full range absorbs since \(60 L^{1+b-a}<.14\), so \(300 L A\) improves to \(12 A\).

We claim
\[
          \|\nabla X\|\le2.1 L^{2.54+.5}
                          +1650(12+1200 L^{1.5-a} A).                  \tag{R10}
\]
By (R3) and (B5), for either sign, bound the vector of integrals of \(Z_i\) or its conjugate modulated by \(2(k\pm k_i)\) and divided by \(k_i\), with multiplier \(\frac12\sqrt{k/(nh)}\). Take the average of the two bounds and integrate in \(s\). Outside \([k/2,2k]\) the detunings are at least \(k/2\), so integration by parts as at (B14) costs at most
\[
        2 S_0\sqrt L\left((kh)^{-1/2}+L^{3.8}\sqrt{h/(nk)}\right)
                          \le2.1 L^{2.54+.5}.
\]
This uses \(|Z_i'|\le2b_* S_0\) and the sum of \(k_i^{-2}\) from §1.

Inside, group the indices by detuning \(|k\pm k_i|\). The central group below \(1/h\) has size at most \(12T/h\), and each level \([v/h,2v/h)\) for \(v=1,2,4,\ldots\) consists of at most two consecutive groups with total size at most \(12Tv/h\). These same bounds allow each size to be increased to at least \(\lceil L^{11}\rceil\), since the spacing is at least \(.24/T\) and \(T/h\ge L^{13.6}\). More explicitly, use \(2Tv/(.24 h)+2+2\lceil L^{11}\rceil\) at a level, and the same with \(v=1\) at the center. There are at most \(2L\) nonempty dyadic levels since \(h\le2n\) and the detuning is below 4.

Before dividing by \(k_i\), the central vector costs at most \(1650\sqrt{12Th}\) by integration of (R4). At a level take \(l=h/(2v)\). Translation by \(l\) gives a multiplier \(e^{2\mathrm i(k\pm k_i)l}-1\) of modulus at least \(2\sin(.5)>.95\). Subtract the original integral, bounding the two end intervals and the amplitude difference separately as in (W10). For a group this costs \((2l+300L A h\sqrt{l/T})S_J/.95\). Take the square sum over groups and levels. The vector before division is bounded by
\[
  1650\left(\sqrt{12Th}+\frac{\sqrt{24Th}}{.95}
                        +\frac{300\sqrt{12}}{.95}L^{1.5} A h\right)
\]
using \(\sum_v 1/v=2\). Now divide by \(k_i\ge k/2\) and take the multiplier, proving (R10).

Use the net of PARTNER.md §5.2 and the Gaussian path estimate (B8) with exponent 200. Its hypotheses hold by (R4) and (R1). In detail, for deterministic estimates the product bound \(8n\) in §3 there gives \(|f_i|,|j_i|\le8n\), \(|B|\le n^3\). Thus (R3)–(B5) imply bounds of \(n^{20}\) on the tests and their gradients. The parameter net of mesh \(n^{-12}\) on starting point, length and frequency has at most \(n^{50}\) tests with error below 1, by the same parameter derivative estimates there. The path displacement \(Y_*\) on a successful path satisfies
\[
 Y_*\le.28 L^b+.001(A(\alpha_0)+1+Y_*)+n^{-12},
\]
since \(300(2.1L^{3.54}+12\cdot1650\sqrt L)<.28 L^b\) and \(300\cdot1200\cdot1650 L^{2-a}<.001\). Hence \(Y_*\le.29L^b+.002 A(\alpha_0)\). Integrating the other endpoint, using zero mean and error \(n^{-10}\) for rejected paths as for (B9), gives
\[
       A\le L^{3.8}+1+.29 L^b+.002 A+n^{-10}\le L^b
\]
where the last conclusion follows by moving the \(A\) term to the left first. This holds except on a set of measure at most \(n^{-110}\). Include also the exceptional set of (R4).

### 3.2 Synthesis

With (R4) and \(A\le L^b\) established, estimate the columns \(f_i'/k_i\) of (R3) at each \(s\), then average and divide by \(n\). By (B5) the term \(2 B f_i/k_i\) costs at most \(4 L^{3.8+2.54+.5}\sqrt{|I|}\) before division, using \(|f_i|\le S_0\) and the sum of \(k_i^{-2}\). This costs below \(\sqrt n\) at the short length and below \(4 L^{a+.5}\sqrt P\) at the full length.

For the modulated \(Z_i\) and their conjugates use the synthesis estimate in UNIFORM.md §4. On an interval of length \(l\), columns with constant coefficients of Euclidean norm at most \(M_1\) in each bin of width \(1/l\) have synthesis norm at most \(4\sqrt l M_1\). For \(l\le L^{29.6}\) bins have size at most \(3.1 n/l\) with room for the minimum size in (R4). Freeze at the initial point and integrate derivatives as there, using (B5). This costs at most
\[
               4\cdot1650\sqrt{3.1 n}\,(1+2 b_* l)<12500\sqrt n
\]
since \(2 L^{3.8+29.6-37.7}<.01\). This gives the short estimate in (R8).

For the full length split into dyadic bands \(k\le k_i<2k\) starting at \(1/(3\sqrt n)\), with at most \(2L\) bands. In each band work on intervals of length \(l\le T/L^{2a}\). Bins of width \(1/l\) have size at most \(6T/l\) including enlargement as above. Thus the frozen cost is at most \(4\cdot1650\sqrt{6T}\). Apply the bisections of GROUPS.md §5. On a new interval of length \(l'=l/2^j\), use bins of width \(1/l'\) and the sharpened (R9). The bin norm of the changed amplitudes is at most
\[
               12 A\cdot1650\sqrt{6T/l'}\sqrt{l'/T}.
\]
Apply the synthesis inequality and sum squares across the new intervals, so the step costs at most \(4\cdot1650\sqrt6\cdot12 A\sqrt l\). After \(\lceil12L\rceil\) steps the final error is at most \(2 b_* S_0 l\,2^{-\lceil12L\rceil}\sqrt{nl}<1\) by the derivative bound. The cost on this interval is thus at most
\[
           \left[4\cdot1650\sqrt6\,(1+156 L^{1+b-a})+1\right]\sqrt T .
\]
Cover the period by at most \(3202 L^{2a}/k\) such intervals and add squares, then apply Cauchy across bands. The bracket times \(\sqrt{2\cdot3202/3200}\) is below 31000. This proves the longer estimate in (R8), including the other term and (R3).

## 4. Clipping [proved]

Use the two smooth cutoffs of UNIFORM.md §5, replacing 10 there by \(b_0=9.56\) and keeping 200. Thus with
\[
     S=\sqrt{\log L/n},\quad M=L^6,\quad M_*=L^{29.6},
\]
the part \(Y\) to be removed has \(|Y|\le(|q|-9.56 S)_+\), \(|q-Y|\le9.57 S\), and its squared derivative with respect to \(q\) is bounded by \(D_c\le\mathbf 1_{\{|q|\ge9.56 S\}}\). By (R2), \(m\le.001S\). As in (U5),
\[
                \mathbb E D_c,\quad n\mathbb E Y^2\ \le L^{-69.6}.
\]
Indeed apply \(2\exp(-n((9.559 S)^2+t^2)/1.306)\) at \(t=0\) and integrate it against \(2t\,dt\), using \(2.612 L^{69.6-9.559^2/1.306}<1\).

Use the multiplier kernel \(K\) of PARTNER.md §7.1 with the new \(M\), and put \(\Delta=K*Y-Y,\ Q=q+\Delta\). For some phase satisfying (R4) and (R8),
\[
 \begin{split}
 &\|K*Y\|_\infty\le .11 S,\quad \|Q\|_\infty\le9.68 S\le .333\delta,\\
 &\|\Delta\|_\infty\le4 L/\sqrt n,\quad
     \sup_{|I|=M_*}\left(M_*^{-1}\int_I|\Delta|^2\right)^{1/2}
                                       \le 5 L^{-12}/\sqrt n,\\
 &|\widehat\Delta_l|\le L^{-24}/n,\qquad
                  \widehat\Delta_l=0\quad(|2\pi l/P|\le1/M).            \tag{R11}
 \end{split}
\]
Here the coefficients use the period average as in PARTNER.md. The proof uses (U6) on the three lists of UNIFORM.md §5, namely \(K*Y\), the regularized root mean square of \(Y\) on intervals of length \(M_*\), and \(\widehat Y_l\) for \(0<|l|\le n^{10}\). For the first two take mesh spacing at most \(n^{-12}\), with at most \(n^{14}\) tests per list. The gradient bounds in expectation for their respective maxima, meaning \(\mathbb E\max_j\|\nabla X_j\|\), are
\[
 \frac{.7\cdot13000}{\sqrt{n M}},\qquad
 \frac{13000}{\sqrt{n M_*}},\qquad
 \frac{40000 L^{a+.5-34.8}}{n},
\]
each with an additional error at most \(n^{-80}\). In detail, the first uses \(\sqrt{4/(3\pi)}+14 L^{-1.5}<.7\) for the kernel estimate as in (U7), with \(2 ML\le M_*\). For the second differentiate the square root after adding \(n^{-40}\) to the average, applying Cauchy and (R8). For the third take the long bound in (R8) times \(P^{-1/2}\) times the square root of the period average of \(D_c\). Its last factor has expectation at most \(L^{-34.8}\) by stationarity and Jensen. Off (R4), (R8) use the deterministic bound \(n^{20}\) on gradients, by (R3) and the bounds after (R10).

By (U6) the maximal deviations from the respective means are at most \(120\sqrt L\) times these expected gradient bounds, with failure probability at most \(32/120\) per list. The sum of the three probabilities plus \(n^{-100}\) is below one. The means are at most \(3 L^{-34.8}/\sqrt n,\ L^{-34.8}/\sqrt n+n^{-20},\ 0\) in magnitude, using the same stationarity and \(\|K\|_1\le3\). The two spatial errors off the mesh are at most \(60n^{-11},2n^{-6}\) by \(|Y'|\le20n,\ |Y|\le1\). For the high Fourier tail use \(|\widehat Y_l|\le20n P/(2\pi |l|)\) for \(|l|>n^{10}\). The multiplier of \(\Delta\) on \(Y\) has modulus at most 1, vanishing on the stated interval. For the root mean square of \(\Delta\) use translated norms and \(1+\|K\|_1\le4\). The numerical comparisons for (R11) are
\[
 \begin{split}
    &120\cdot.7\cdot13000 L^{-2.5}<.10\sqrt{\log L},\qquad
         9.68\sqrt{\log(2.04d)/(963\log d)}<.333,\\
    &4\cdot125\cdot13000 L^{.5-14.8}<4.9 L^{-12},\qquad
         125\cdot40000 L^{a+1-34.8}<.9 L^{-24}.
 \end{split}
\]
The primitive \(A_0\) of \(\Delta\) from (B19) is bounded by \(10 M L/\sqrt n\). Thus \(V=q\) or \(Q\) has the form \(C'+B^2\) with \(C=B\) or \(B+A_0\), and
\[
          \|C\|_\infty,\|B\|_\infty\le R_0=L^{7.4}/\sqrt n
\]
by \(11 L^7\le L^{7.4}\).

## 5. Preserving the spectral exclusion [proved]

As in UNIFORM.md §6, if the spectral part of (B2) fails, choose \(E\le2\) in \(\sigma(H_Q)\) at distance greater than \(.001/n\) from the closed allowed set of adjusted edges. With \(u\) a unit approximate eigenvector of residual at most \(.0001/n\) and \(v=.001(H_q-E)^{-1}u/n\) as in (U8), we have
\[
   |\langle v,\Delta u\rangle|\ge.0009/n,\qquad
     \|w\|_2\le1,\qquad \|r\|_2\le.001/n
\]
for \(w=u,v\) and \(r=(H_V-E)w\), respectively. Set \(k=\sqrt{\max(0,E)}\). By (B21) with these normalizations,
\[
             \|w'\|_2\le k+4 R_0,\qquad
                       \|(|\partial|-k)w\|_2\le20 R_0.
\]

### 5.1 Low energies

If \(k\le1/(10 M)\), then \(20 M_* R_0\le .28\) by (R1). Apply (B22) with (R11), so
\[
    \|\Delta w\|_2\le2\sqrt{1+.28^2}\cdot5 L^{-12}/\sqrt n
                          \le15 L^{-12}/\sqrt n.
\]
The projection \(w_b\) onto \(|\xi|>1/(4M)\) satisfies as in (B23)
\[
   \|w_b\|_2\le5M b_*+20M^2\big(.001/n+15L^{-12}/\sqrt n
                            +b_*(k+4R_0)+b_*^2\big)\le10 M b_* .
\]
For the last inequality divide by \(M b_*\), use \(20 M k\le2\) and \(\sqrt n\ge L^{37.7}\). The low projections pair to zero through \(\Delta\), by the vanished coefficients. By the pairing estimate in PARTNER.md §8 the absolute value is bounded by
\[
  \frac{300 L^{6+3.8-12}}n+\frac{400 L^{2(6+3.8)+1}}{n^{3/2}}
                                   <.0005/n,
\]
a contradiction.

### 5.2 Higher energies

For \(1/(10 M)\le k\le\sqrt2\) use the single-interval proof of UNIFORM.md §6.2 with (R8), (R11). Here are the changes explicitly. On a supporting interval of length \(P\) write
\[
   a_0=\|w\|_2+\|w'\|_2/k+n\|r\|_2,\qquad
   s_0=\sum_l|\widehat w_l|,\qquad N=nk.
\]
The norm of the two components together in (B25) is at most \(2a_0\) since \(b_*/k\le10M b_*\). Form the increment seminorm \(H\) of (B26) for lengths \(h\le N/L^{2a}\). As in the proof of (U9), (B12) on the matrix term with \(K=2L^b\), the residual estimate, and the translated Parseval formula \(\sum_l|M_l(h)|^2=Ph\) for the \(\Delta w\) term respectively give
\[
     H\le4L^b a_0+20 L^{1+b-a}H+2 L^{-a}a_0+
                   2P L^{-24}s_0/\sqrt N
\]
and therefore \(H\le7 L^b a_0+3P L^{-24}s_0/\sqrt N\). Indeed each coefficient of \(\Delta w\) has magnitude at most \(L^{-24}s_0/n\), and \(20/L<.05\). The shifted-index argument of (U9) only uses \(P L^{2a}/N\ge1\), the lengths permitted in \(H\), the derivative bound for the tail, and the number of dyadic shells up to \(n^5\). It gives
\[
     s_0\le (5 L^a a_0+10 L H)/\sqrt N\le 6 L^a a_0/\sqrt N,
\]
since \(70 L^{1+b-a}<.16\) and \(30(P/N)L^{1-24}\le30\cdot32000 L^{-17}<.01\). In particular the central shifted indices have absolute sum at most \(4L^a a_0/\sqrt N\) per sign, and each shell costs at most \(H/\sqrt N\) per sign. The two signs are averaged.

The localization of PARTNER.md §9.2 costs a square-sum norm at most 4 in \(a_0\) for each function, by the three estimates following (U9), since \(\|w'\|_2/k\le2\) and \(P=3200n\). The pairing calculation there now gives
\[
   |\langle v,\Delta u\rangle|\le
              \frac{32000\cdot36\cdot16}n L^{6-24+2a}<.0001/n.
\]
Again a contradiction, proving the spectral assertion in (B2).

## 6. Width and range [proved]

Use \(\Lambda=1-.616/(2n)\). The nominal upper endpoints of triples with index sum \(n-1\) sum to \(1-.616/n\), while the nominal lower endpoints at sum \(n\) give 1. As in UNIFORM.md §7.1, (J7) and Cauchy bound the displacement of either sum by \(\sqrt3\pi/(3200n)+3\pi^2/(4\cdot3200^2 n^2)\). The bounds extend to all lower and higher totals by monotonicity. By §5 the clipped line spectrum up through 2 lies within \(.001/n\) of the adjusted allowed set and its bottom is at least \(-.001/n\). Thus the tensor sum stays at distance at least
\[
      \left(.616-\frac{2\sqrt3\pi}{3200}
                  -\frac{3\pi^2}{2\cdot3200^2 n}-.006\right)/(2n)
                        >.606/(2n)
\]
from \(\Lambda\). For \(\rho=1-\sum_{i=1}^3 Q(x_i)/\Lambda\) we have \(\|\rho-1\|_\infty\le.999\delta/\Lambda<\delta\). The pencil and endpoint arguments of PARTNER.md §10 give side in \([P/8,P/4]\) actual midpoint wavelengths and relative width at least
\[
          .603/n\ge (.603/964)\,\delta^2/\log d
                     > .000625\,\delta^2/\log d.
\]
Here \(\delta\le2e^{-228}\) absorbs the pencil factor \(1+\delta\).

For smaller \(d\), use UNIFORM.md §§7.2–7.3 up to 228. The lower constants
\[
  \frac{.02722\log228}{236},\quad\frac{.02722\log8}{16},\quad
  \frac{.0027\log8}{8},\quad \frac{.0027\log(\log4)}{\log4}
\]
are all above .000625, and the minima are at endpoints as proved there. This gives the claimed full range.

## 7. Tests and scope

**Numerical.** scripts/arcs.py and scripts/arcs.out test the two derivative identities by independent inversion of the Abel map, the common spacing, partner identity, product bounds, conditional log oscillation for all consecutive blocks on small grids, partial summation weights, and the comparisons at the parameter thresholds. The largest difference in the derivative of \(B\) versus a centered finite difference through 39 gaps was below \(6\cdot10^{-10}\). A trial bound \(3.2 D^{.874}\) down to \(D=1\) fails at that length, where the paired bound is \(\sqrt{1.874/.126}\). The proof uses it only at \(D\ge10\). For the underlying synthesis, clipping and spectral estimates see the tests of UNIFORM.md, PARTNER.md and GROUPS.md. The rounded scalar comparisons are elementary, with series bounds as in ASYMPTOTIC.md §3, and persist above \(L=463\) by the displayed powers.

**Dependencies [proved as used].** The direct derivative identity here replaces the midpoint interpolation estimate. The conditional comparison uses ENERGY.md §2 and the root distribution in NOTES.md. We use the closure and one-point estimates of ACTION.md and MOMENTUM.md, the partner calculation, path bound and spectral arguments of PARTNER.md, and the specified arguments of GROUPS.md and UNIFORM.md with the constants checked here. No new external result is required.

**Limits [heuristic].** The upper tail of the one-point distribution still has to pay for a power of \(L\). This proof improves the coefficient and keeps the double logarithm. The coefficient .0005 in UNIFORM.md allows the smaller period multiplier 300 throughout.
