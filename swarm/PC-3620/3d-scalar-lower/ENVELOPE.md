# Weighted estimates for the direct phase derivatives

**Summary [proved].** For \(d=\log(2/\delta)\ge10^{6000}\) there are smooth additive media giving
\[
 W_3(\delta)\ge.00375\,\frac{\delta^2}{\log d},
  \qquad n=\left\lceil160\log d/\delta^2\right\rceil,\qquad P=3200 n.
\]
The side of the cubic cell lies in \([400n,800n]\) actual midpoint wavelengths. I use the direct integration argument of [ARCS.md](ARCS.md), a deterministic power estimate by partial fractions, and a bound on short Fourier integrals that depends on the length. In the proof of the gradient bound it matters that the largest translation lengths are summed by a geometric progression. This improves the coefficient .0025 and the threshold of GROUPS.md. The new threshold is still extremely conservative.

## 1. Setup and a local inequality [proved]

Use (R1)–(R3) in ARCS.md, with the new \(n\) above, the same nominal gaps \(((i-.872)/n,i/n)\), and \(L=\log n\). Indeed now \(L-2d\) lies between \(\log(160\log d/4)\) and \(\log(160.1\log d/4)\). We have
\[
         2d\le L\le2.04d,\qquad 10^{30}\le L^{.005},
                        \qquad L^{1000}\le\sqrt n.                     \tag{N1}
\]
Use the definitions and the half-turn partner of ARCS.md. The following proof retains (R6) and its exceptional probability, with all the product comparisons of §2.2 there. Write \(z_i=n(\mu_i-m_i)\) and allow the same notation for the partner as appropriate.

First let \(J\) be any interval of \(m\ge1\) integers and let \(|z_l|\le.437\) there. Put
\[
 H_i(J)=\sum_{l\in J,\,l\ne i}\frac{z_l}{l-i}.
\]
Then
\[
                \sum_{i\in J}\exp(2|H_i(J)|)\le10^{13} m^{1.8}.          \tag{N2}
\]
Pad the interval by \(m\) indices on each side with \(z_l=0\), calling the enlarged set \(J'\). For each sign put \(\theta_l=.5\pm z_l/.90\), so \(.014<\theta_l<.986\). We have
\[
  Q_i=\theta_i\prod_{l\in J',\,l\ne i}\left(1+\frac{\theta_l}{l-i}\right)>0,
    \qquad \sum_{i\in J'}Q_i=\sum_{l\in J'}\theta_l\le3m .
\]
This is the partial fraction expansion of \(\prod_{l\in J'}(1+\theta_l/(l-x))\), comparing coefficients of \(-1/x\) at infinity. For \(i\in J\),
\[
              \log Q_i\ge \pm H_i(J)/.90-14.
\]
Indeed \(\log\theta_i\ge-4.3\), and the half harmonic sums to the two sides differ by less than 1, by the padding. At distance one the negative argument costs at most 4.3 in bounding \(\log(1+x)-x\) from below, and the positive one costs at most 1. For distances \(a\ge2\) the cost is at most \(1/a^2\) on either side by the series. Summing gives the indicated 14. Hence \(\sum_{i\in J}e^{|H_i|/.9}\le6m e^{14}\). Raising the sum to power 1.8 proves (N2).

## 2. A smaller group scale and the bottom of the grid [proved]

Except on a phase set of measure at most \(n^{-200}\), the following hold for all \(x,s\):
\[
 \begin{split}
 &|q|\le L/\sqrt n,\qquad |B|\le b_*:=10^7 L/\sqrt n,\qquad
                         S_i\le L^{2.54},\\
 &\sum_{i\in J} S_i^2\le 10^8 |J|\qquad
                  (J\text{ consecutive},\ |J|\ge L^3),\qquad
                 \sum_i S_i^2/k_i^2\le10^{11}n L.                      \tag{N3}
 \end{split}
\]
Take \(D=\lceil22500 L\rceil\), with \(Y_i^*,T_i\) as in ARCS.md §2.3 with \(D_0=D\). For each root system write
\[
 R_i=\sup_{a_i\le t\le b_i}\max\left(\prod_{l\ne i}p_l(t),
                                           \prod_{l\ne i}p_l(t)^{-1}\right)
\]
with the \(p_l\) of ARCS.md §2.2. On (R6), \(R_i\le40\sqrt{T_i}\) by the same product estimates, which apply in both directions. If \(\widetilde R_i\) refers to the partners then
\[
             S_i\le E_i:=4(R_i+\widetilde R_i)
\]
since \(|f_i|\le.874 R_i\), \(|j_i|\le.874\widetilde R_i\), and both products are at least 1 in our max convention.

### 2.1 Block averages

For any consecutive block \(K\) of at most \(D\) indices enlarge it by \(D\) indices on either side, allowing zeros beyond the original system, to make an interval \(J\). The difference between \(Y_i^*\) and \(H_i(J)\) for \(i\in K\) is at most
\[
                  .874\left(\sum_{j=1}^{12}1/j+\log2\right).
\]
This accounts for the first 12 distances and any additional terms at distances from \(D+1\) to \(2D\). Twice this quantity is less than \(\log(1000)\), so (N2) gives
\[
                      \sum_{i\in K} T_i\le10^{18}D^{1.8}.
                                                                         \tag{N4}
\]
The estimate is deterministic, while the conditional expectation of each \(T_i\) given all roots outside the enlargement is at most 45, by the prefix proof in ARCS.md §2.3.

Partition any consecutive set of size \(m\ge L^3\) into full blocks of size \(D\) and possibly one remainder. Group the full blocks according to their position modulo three, so the enlarged blocks in a group are disjoint. For a full block the average of its \(T_i\) is bounded by \(M=10^{18}D^{.8}\) and its conditional mean is at most 45. Every group has \(l\ge m/(5D)\) blocks. By the successive conditioning and chord calculation of ARCS.md §2.3 the probability of a group average above 60 is bounded by
\[
             \exp(-l/M)\le n^{-1000},
\]
since \(m/(5\cdot10^{18} D^{1.8})\ge1000 L\) by (N1). The remainder contributes at most \(10^{18}D^{1.8}/m<1\) to the full average by (N4). Union over groups, mesh, sets and both systems of roots. The mesh extension as in that section gives an average at most 64 on every such set for both systems, with failure probability at most \(n^{-950}\). This gives the middle assertion of (N3) even for \(E_i\) in place of \(S_i\), since \(8\cdot40\sqrt{64}<10^4\).

### 2.2 The weight near zero

For either system we claim
\[
                        \sum_{i=1}^n T_i/i\le 10^4 L                    \tag{N5}
\]
on the average event just proved. Above \(m_0=\lceil L^3\rceil\), divide the indices starting at \(m_0\) into dyadic blocks with left ends \(m_0,2m_0,4m_0,\ldots\), at most \(2L\) of them. Extend a shortened last block, if needed, to have length at least \(m_0\) within the original system. Each contributes at most 64 since the length used is no greater than the original left end. On \(D<i<m_0\), use blocks of length \(D\) and a final shorter block. By (N4) the total is at most \(10^{18}D^{.8}(1+\log m_0)<L\).

For \(i\le D\) use \(r\le i<2r\) with dyadic \(r\le D\), keeping only \(i\le D\). In the sum over all \(1\le |l-i|\le D\) replace the set of indices by \([1,4r]\) excluding \(i\). The additional or omitted terms are on the right. Their absolute sum is at most \(.437\log(D/r)+2\). Indeed omitted distances are at least \(2r\), while additional distances go only from \(D+1\) to \(4r\). Account also for the first 12 distances to obtain
\[
       T_i\le10^5(D/r)^{.874}\exp(2|H_i([1,4r])|).
\]
Hence this block contributes at most
\[
           10^5(D/r)^{.874}\,10^{13}(4r)^{1.8}/r
                     \le10^{20} D^{.874}.
\]
There are at most \(3\log D\) such blocks, for a total below \(L\) by (N1). These comparisons use \(D\le22501 L\) and \(\log L\le L^{.01}\). This proves (N5).

As \(E_i^2\le32\cdot40^2(T_i+\widetilde T_i)\), we get \(\sum_i E_i^2/i\le10^{10}L\). Use \(t_i\ge .127i/n\) to prove the last assertion of (N3). At a mesh point satisfying the required cosine conditions for the **original system alone**, the independent sine sign estimate of ARCS.md §2.2 applies with the individual coefficients bounded by \(1.3 R_i/\sqrt{ni}\). Their squared sum is at most \(1.3^2\cdot40^2\cdot10^4 L/n\), by (N5) for the original system. Use the threshold \(21\sqrt L\) times this norm bound and extend off the mesh with 22. This is below \(b_*\). The initial uniform bound on \(S_i\) and the estimate for \(q\) are unchanged from ARCS.md, so with the same union bounds we have (N3).

## 3. A length-dependent estimate [proved]

Use
\[
  a=1.53,\qquad b=.51,\qquad
  D_k(h)=1+\sqrt L\min\{\sqrt{kh},1/\sqrt{kh}\},
\]
and define
\[
 A=\max\left(L^b,
   \sup_{0<k\le2,\,1/k\le h=|I|\le nk/L^{2a}}
        \left|\sqrt{nk/h}\int_I B(x)e^{2\mathrm i k x}dx\right|/D_k(h)\right).
\]
For any decreasing geometric progression of lengths of ratio \(1/2\) and at most \(\lceil12L\rceil\) terms,
\[
        \sum_h D_k(h)\le20L,\qquad \sum_h D_k(h)^2\le40L .               \tag{N6}
\]
Indeed the sum of the minima is at most \(2/(1-1/\sqrt2)<7\), and the sum of their squares at most 4. Off an event of measure at most \(n^{-100}\) we have (N3) and
\[
                        A\le 2 L^b .                                   \tag{N7}
\]

First work on (N3). For \(h<1/k\), the normalized test inside the supremum is bounded by \(10^7 L\sqrt{kh}/D_k(h)\le L^b\) by (N1), so we can include those lengths in estimates. Fix the arcsine parameter in (R3), put \(T=nk\), and consider any consecutive group \(J\) with \(k/2\le k_i\le2k\). For \(h\le T/L^{2a}\) the integral of the coefficient matrix of (B5), on the direct sum over \(J\), has norm at most
\[
                         10 A D_k(h)\sqrt{h/T}.                         \tag{N8}
\]
Indeed if necessary bisect the interval to apply the estimate at \(k_i\). Use \(D_{k_i}(h/2)\le2D_k(h)\), \(n k_i\ge T/2\), and the factor 2 in the matrix integral. All \(k_i\) lie below 2.

### 3.1 Increments

Write \(S_J=10^4\sqrt{\max(|J|,\lceil L^3\rceil)}\). This bounds the Euclidean norm of the vector of pairs \((U_i,Z_i)\) by (N3). Up to lengths
\[
         l\le \min\{T/L^{2a},\ T/(1000 L A)^2\}
\]
the vector of increments satisfies
\[
       \left(\sum_{i\in J}|Z_i(x+l)-Z_i(x)|^2\right)^{1/2}
                    \le20 A S_J D_k(l)\sqrt{l/T}.                       \tag{N9}
\]
Here is the integration estimate, also used below for solutions of the perturbed spectral equation. Denote by \(H\) the supremum of the increment norm of the whole vector divided by \(D_k(l)\sqrt{l/T}\) over the length range. This is finite for a smooth bounded solution with bounded derivative. In (B12) with (N8), replacing the vector by its initial value costs \(10 A S_J D_k(l)\sqrt{l/T}\) for the integral, and each bisection step of new length \(l'\) adds at most \(10 A H D_k(l')^2 l/T\) since the change on a right half is the increment over the left half. For \(\lceil12L\rceil\) steps the sum with the **half** from the number of right halves is at most \(200 A H L l/T\) by (N6). The final error is at most \(H l/T\) since
\[
            n\sqrt{2nP}\,(1+\sqrt L)2^{-\lceil12L\rceil/2}<1
\]
and the matrix norm is below \(n\). Thus the last two contributions together are at most \(300 A H L l/T\). This proof works also in the norm of translates over a period, as for (B12). After normalization the coefficient of \(H\) is at most .3. Absorb and retain the \(Z\) components to prove (N9). On (N7) it holds throughout \(l\le T/L^{2a}\) since \(2000 L^{1+b-a}<1\).

### 3.2 Gradient of the normalized test

Before assuming (N7) we claim on (N3) the following bound on the gradient of each complex test defining \(A\), including division by \(D_k(h)\):
\[
                    10^9\big(1+L^{1-a} A\big).                         \tag{N10}
\]
As in (R10) apply (R3) and handle the two signs in (B5) separately. Outside \(k/2\le k_i\le2k\), integration by parts with the last bound in (N3) at the endpoints and for the derivative vector gives at most
\[
      \frac{10^6\sqrt L}{D_k(h)}
          \left(\frac1{\sqrt{kh}}+10^7 L\sqrt{h/(nk)}\right)
                    \le2\cdot10^6
\]
by \(kh\ge1\), \(\sqrt{h/(nk)}\le L^{-a}\), and (N1).

Inside the range, group the detunings as at (R10). The same count, including enlargement to size \(\lceil L^3\rceil\), gives size at most \(12T/h\) for the center and \(12Tv/h\) for each level \([v/h,2v/h)\) in at most two consecutive pieces. Indeed \(T/h\ge L^{3.06}\). The center costs at most \(10^4\sqrt{12Th}\) before division by \(k_i\). At a level use \(l=h/(2v)\).

* If \(l\le T/(1000 L A)^2\), use the common translation and multiplier bound .95 at (R10) and (N9). Before division by \(k_i\), the level costs at most
\[
       \frac{10^4\sqrt{12Tv/h}}{.95}
                  \left(2l+20 A h D_k(l)\sqrt{l/T}\right).
\]
The square sum over these levels, followed by a square root, is at most \(10^5\sqrt{Th}+10^7 A h\sqrt L\), since \(\sum 1/v\le2\) and (N6) applies to the dyadic lengths.
* If \(l>T/(1000 L A)^2\), integrate using just the vector supremum, at cost \(10^4\sqrt{12Thv}\). The sum of the dyadic \(v\) in this case is at most \((1000 L A)^2 h/T\). The total after taking the square root of the sum of squares is therefore at most \(4\cdot10^7 L A h\).

Divide by \(k_i\ge k/2\), multiply by \(\frac12\sqrt{k/(nh)}/D_k(h)\), and use \(\sqrt{h/T}\le L^{-a}\). This proves (N10) after integration over the common arcsine parameter. The geometric sum in the second case avoids a factor \(\sqrt L\) on the largest term.

Use the net of (R10) and the path inequality (B8) with exponent 200. The new divisor is at least 1, and on the test range its first partial derivatives are bounded by \(n^2\) since \(k\ge n^{-1/2},h\ge1/2,kh\ge1\). Thus the same mesh and error of 1 suffice, by the bounds for the unnormalized tests there (their magnitudes are at most \(n^6\)). As in the proof after (R10), on a good path the maximum displacement satisfies
\[
      Y_*\le .01L^b+.001(A(\alpha_0)+1+Y_*)+n^{-12},
\]
since \(300\cdot10^9\sqrt L<.01 L^b\) and \(300\cdot10^9 L^{1.5-a}<.001\). Integrating the other endpoint as there proves (N7), with the asserted probability. The parameter normalization does not affect zero means.

## 4. Phase derivatives and cutoff [proved]

On (N3), (N7), with \(\mathcal D_I\) of (R8), we have
\[
  \mathcal D_I\le
   \begin{cases}
    10^6/\sqrt n &(|I|\le L^{20}),\\
    10^7 L^{a+.5}\sqrt P/n &(|I|\le P).
   \end{cases}                                                         \tag{N11}
\]
In (R3)–(B5) the term \(2 B f_i/k_i\) costs in synthesis norm at most \(10^{13}L^{1.5}\sqrt{|I|}\) before division by \(n\), by (N3) since \(|f_i|\le S_i\). This follows from \(2 f_i=U_i+\operatorname{Re}(Z_i e^{-2\mathrm i k_i x})\). This cost fits within one tenth of both bounds in (N11) after division, by (N1).

For the modulated amplitudes in (B5), repeat the proof of ARCS.md §3.2. The short cost before division is at most \(4\cdot10^4\sqrt{3.1n}\,(1+2b_* L^{20})\) by the same bin bound, proving the first estimate. In a band \(k\le k_i<2k\) on intervals of length \(l\le T/L^{2a}\), the bins of width \(1/l\) again have at most \(6T/l\) elements allowing for enlargement to the minimum length in (N3), since \(T/l\ge L^{3.06}\). For the bisection step of length \(l'=2^{-j}l\), the bin norm of the change is at most
\[
           20 A D_k(l')\cdot 10^4\sqrt{6T/l'}\sqrt{l'/T}
\]
by (N9). As at (R8), the synthesis inequality on the subintervals and sum of squares across them give a total cost including the frozen term and the final error, after \(\lceil12L\rceil\) bisections, of at most
\[
        4\cdot10^4\sqrt{6T}\,(1+400 A L^{1-a})+1\le 2\cdot10^5\sqrt T.
\]
Use (N6), (N7) and the same derivative bound for the final error. Now sum squares on the at most \(3202 L^{2a}/k\) intervals per band, then use Cauchy over at most \(2L\) bands and divide by \(n\), which proves (N11) by (R3).

### 4.1 Removing the highest values

Use (R11) with the following changes. Take
\[
 S=\sqrt{\log L/n},\qquad b_0=4.19,\quad M=L^{1.03},\quad M_*=L^{20},
\]
using 1000 in place of 200 in both cutoffs of UNIFORM.md §5. In particular \(|q-Y|\le4.192 S\). The pointwise estimates are now
\[
                 \mathbb E D_c,\quad n\mathbb E Y^2\ \le L^{-13.4},
\]
since \(2.612 L^{13.4-4.189^2/1.306}<1\) by (R2), (N1) and the tail integration of ARCS.md §4. For some phase satisfying (N3), (N7),
\[
 \begin{split}
  &\|K*Y\|_\infty\le .005 S,\qquad \|Q\|_\infty\le4.20 S\le.333\delta,\\
  &\|\Delta\|_\infty\le4L/\sqrt n,\qquad
   \sup_{|I|=M_*}\left(M_*^{-1}\int_I|\Delta|^2\right)^{1/2}\le L^{-6.6}/\sqrt n,\\
  &|\widehat\Delta_l|\le L^{-4.15}/n,\qquad
             \widehat\Delta_l=0\quad(|2\pi l/P|\le 1/M).
 \end{split}                                                          \tag{N12}
\]
Use exactly the three lists in ARCS.md §4 with these scales, replacing the short coefficient by \(10^6\), the long one by \(10^7\) in the same normalization, and the mean square root factor \(L^{-34.8}\) by \(L^{-6.7}\). The probability costs are unchanged. The three comparisons for the centered tests, including slack for the mesh, high Fourier tail and exceptional set, are
\[
  10^8 L^{.5-1.03/2}<.004,\quad
  4\cdot125\cdot10^6 L^{.5-10}<.5L^{-9},\quad
  125\cdot10^7 L^{a+1-6.7}<.5L^{-4.15}.
\]
The mean of the regularized root mean square test is at most \(L^{-6.7}/\sqrt n+n^{-20}\). It is important to include this term. For the translated norms of \(\Delta\), incorporating the factor \(1+\|K\|_1\le4\), we use \(4 L^{-6.7}+.5 L^{-9}+4n^{-19.5}<L^{-6.6}\). The other two means cost at most \(3 L^{-6.7}/\sqrt n\) and 0 respectively. The contrast uses \(4.20\sqrt{\log(2.04d)/(160\log d)}<.333\). The primitive estimate of (B19) is unchanged with the new \(M\).

## 5. Spectral error [proved]

We give the changes to ARCS.md §5, using the same normalization of \(u,v\), the residuals, and the lower bound \(.0009/n\) required of the absolute pairing. The coefficient in the completed square can be bounded by \(R_0=L^{2.1}/\sqrt n\), since \(b_*+10 M L/\sqrt n\le R_0\). Thus \(20 M_* R_0<.1\). For \(k\le1/(10M)\), (B22) with (N12) gives \(\|\Delta w\|_2\le3 L^{-6.6}/\sqrt n\). The corresponding projection bound from (B23) is
\[
 \|w_b\|_2\le5 M b_*+20 M^2(.001/n+3 L^{-6.6}/\sqrt n
                       +b_*(k+4 R_0)+b_*^2)\le10 M b_*
\]
by (N1). The low parts pair to zero by (N12). Since \(b_*\le L^{1.01}/\sqrt n\), the pairing has magnitude at most
\[
       60 L^{1.03+1.01-6.6}/n+400 L^{2(1.03+1.01)+1}/n^{3/2}
                                              <.0001/n .
\]

For \(1/(10M)\le k\le\sqrt2\), use \(N=nk,a_0,s_0\) of ARCS.md §5.2. The two-component vector of (B25) has norm at most \(2 a_0\) as there. For translations of length \(h\le N/L^{2a}\), divide increment norms over a period by \(D_k(h)\sqrt{h/N}\) and take their supremum \(H\). Apply §3.1 here with \(T=N\), since the matrix integral in (B25) has norm at most \(A D_k(h)\sqrt{h/N}\). That integration estimate, the residual and the translated Parseval bound in the proof of (U9) give
\[
    H\le20 A a_0+300 A L^{1-a} H+2 L^{-a}a_0
                                    +2P L^{-4.15}s_0/\sqrt N.
\]
The last two terms only use \(D_k(h)\ge1\) in the normalization. Consequently
\[
             H\le 100 L^b a_0+4P L^{-4.15}s_0/\sqrt N
\]
by (N7), (N1).

Apply the same shell argument as for (U9). On the central shifted indices use the same Cauchy bound. For shells of lower bound \(b_1\) and corresponding length \(h=P/(4b_1)\), the cost is now \(H D_k(h)/\sqrt N\). For each sign there are at most \(10 L\) shells, with dyadic lengths, so their sum is at most \(20 L H/\sqrt N\) by (N6). The tail above \(n^5\) is treated as there. Thus
\[
   s_0\le (5 L^a a_0+20 L H)/\sqrt N\le6 L^a a_0/\sqrt N,
\]
since \(2000 L^{1+b-a}<.1\) and \(80(P/N)L^{1-4.15}\le80\cdot32000 L^{1.03+1-4.15}<.01\). Localization with the same square-sum norm bound 4 as in (U9) applies because \(\|w'\|_2/k\le2\). Therefore by (N12) the absolute pairing costs at most
\[
              \frac{32000\cdot36\cdot16}n L^{1.03-4.15+2a}
                              <.0001/n .
\]
This completes the contradiction in both energy ranges. The line spectrum through 2 remains within \(.001/n\) of the adjusted allowed set of energies.

The threefold exclusion of ARCS.md §6 applies with no change to the grid or to the spectral tolerance. Hence the cubic side is in \([P/8,P/4]\) actual midpoint wavelengths and the relative width is at least
\[
               .603/n\ge (.603/160.1)\,\delta^2/\log d
                                  >.00375\,\delta^2/\log d .
\]

## 6. Checks and limitations

**Numerical.** scripts/envelope.py and scripts/envelope.out test the partial fractions, the block and weighted estimates, the dyadic weights on both sides of their peak, the translation split, and an exact stepwise evolution for the two-amplitude system. They include the comparisons in logarithmic scale. The other tests of ARCS.md apply to the unchanged estimates. As throughout these notes, checks on finite examples have no role in the proof.

**Dependencies [proved as used].** The analytic inputs are those of ARCS.md, with the new partial fraction and integration bounds proved here. No additional published theorem is needed.

**Limitations [heuristic].** A trial root mean square target of \(L^{-9}/\sqrt n\) controlled only the centered deviations. The mean bound requires the weaker estimate in (N12). The estimate of the largest products by their absolute value at every index would lose the advantage of (N2). Even with weighted sums, the derivative argument still needs powers of \(L\) to bound the maximum of the modulated integrals and the effect of their increments. This gives no log-free estimate.
