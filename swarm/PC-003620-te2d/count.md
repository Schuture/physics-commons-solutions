# A global inverse-cube bound up to logarithms of the width threshold

**Proved.** For one medium the number of gaps of relative width at least \(\lambda_*\epsilon^{4/3}\) is \(O(\lambda_*^{-3}\log^6(2/\lambda_*))\), uniformly at small contrast in the range below. This improves the power \(18/5\) of [energies.md](energies.md) and avoids the logarithms of contrast in [blocks.md](blocks.md) when \(\lambda_*\) is fixed. The new input is the transmission estimate in [transmission.md](transmission.md). It lets us keep the full same-sign propagation in a strip and localize only the interaction between the two signs. Gradual damping outside each angular interval makes a positive spectral average possible. All assertions in §§1–6 are **proved**.

## 1. The statement and parameters

Use \(a=1+\delta/2,\ \epsilon=\delta/(2+\delta)\), \(\ell=\log_2(2/\epsilon)\), and write \(N(w)\) for the number of gaps of relative width at least \(w\) in a single fixed medium, on the entire positive axis. Choose any one of TE, TM or the union.

**Theorem G.** If \(0<\epsilon\le2^{-2000000}\) and \(2^{214}\sqrt{\ell}\,\epsilon^{1/6}\le\lambda_*\le1\), then, with \(A=\log_2(2/\lambda_*)\),
\[
                  N(\lambda_* \epsilon^{4/3})
                             \le 2^{2200} A^6\lambda_*^{-3}.       \tag{G1}
\]
Theorem K in [sectors.md](sectors.md) extends this bound down to \(2^{1214}\ell^2\epsilon^{2/3}\). When \(\lambda_*\le\epsilon^{1/40}\), (B1) in blocks.md gives this since \(\ell\le41 A\). In the rest of the proof assume \(\lambda_*\ge\epsilon^{1/40}\) and take
\[
       t=2^{-14}\lambda_*\epsilon^{4/3},\quad
       \rho=\epsilon^{1/4},\quad F=2^{2000}A^4\epsilon^2/t,\qquad
       J=\lceil1000+4A\rceil .
\]
The following size bounds will be used:
\[
 \epsilon^2<t<\epsilon,\quad t^2>2^{100}\ell\epsilon^{11/4},\quad
 F<2^{-100}\rho,\quad 1+\log_2(1+F^2/t)\le2^{14} A,\quad J\le2^{10} A .
                                                                    \tag{G2}
\]
Use \(\lambda_*\ge\epsilon^{1/40}\) in the first three, so for example \(t^2/\epsilon^{11/4}\ge2^{-28}\epsilon^{-1/30}\). For the fourth use \(F^2/t=2^{4042} A^8\lambda_*^{-3}\).

Group midpoints into intervals \(E_0\le\lambda_{\rm mid}<(1+1/32)E_0\), with \(E_0=(1+1/32)^l,\ l\in\mathbb Z\). As in (B3) of blocks.md, write \(s=\lambda_{\rm mid}/E_0-1\), use coordinates of [NOTES.md](NOTES.md) §2 scaled at \(E_0\), and define
\[
              m_l=\sum_{q=(u,v):\, .3\le|u|\le.6}|V_q|^2,
                         \qquad \sum_l m_l\le64 .                 \tag{G3}
\]
Fix the axes across all groups. The superscript or subscript \(l\) on a quantity referring to the group is usually suppressed below.

## 2. A necessary count on slightly displaced strips

Choose \(a_c=.2+c\), with \(c\) uniform on \([-.01,.01]\), and independently choose \(d\) uniform on \([-\rho,\rho]\). Use strips with transverse intervals
\[
        I_\sigma=\sigma a_c+d+[-.01,.01],\qquad \sigma=\pm1 .
\]
Thus the two intervals have opposite shifts from \(c\) and the same shift from \(d\). Let \(P_\sigma\) be their projections. In these coordinates use the **full** same-sign interaction:
\[
 \begin{split}
    d_s(p)&=\sqrt{1+s-p^2},\quad G_s(p)=(2d_s(p))^{-1/2},\\
    B_{\sigma\tau}&=(1+s)P_\sigma G_s V G_s P_\tau,\qquad
    H_\sigma=z-\sigma d_s-\sigma\epsilon B_{\sigma\sigma},\\
    L&=H_+\oplus(-H_-),\quad
    W=\begin{pmatrix}0&B_{+-}\\B_{-+}&0\end{pmatrix},\quad
    \widetilde L=L-\epsilon W,\\
    D_t&=|L|+t,\qquad K=-\epsilon D_t^{-1/2}W D_t^{-1/2}.
 \end{split}
\]
On each strip \((1+s)G_s^2\le1\). The full integrated trace \(\mathcal T\) and the transverse norms are those of [strip.md](strip.md) §1. At any midpoint counted in (G1) we have
\[
        n(s)=\mathbb E_{c,d}\mathcal T({\bf1}_{(1/8,\infty)}(|K|))
                       \ge2^{-8}t.                              \tag{G4}
\]

Here are the details of this variation of (D5) in [directional.md](directional.md). Pass first to midpoint coordinates by dividing momenta and \(L,\widetilde L,W,t\) by \(\sqrt{1+s}\). Then \(K\) is unchanged, the full trace divides by \(1+s\), and the new window unit is \(t'=t/\sqrt{1+s}\). This gives the normalization of that proof exactly as in blocks.md §2. The intervals lie in \([-.3,.3]\), each of length at least .019. We show that (D8) in these coordinates holds with right side \(2^{64}\ell\epsilon^{3/4}\).

In the discrepancy estimate (D10), for a fixed active input of sign \(\sigma\) the probability of an exit is bounded by
\[
       200\big(8D_q+2\rho\,{\bf1}_{\{\operatorname{sgn} z'\ne\sigma\}}\big)
\]
when the two energy errors sum to less than \(1/2\). Indeed after orienting transverse momenta, both interval centers are translated by \(c/\sqrt{1+s}\), with a difference between the two shifts from \(d\) of at most \(2\rho\) for opposite signs and zero for equal signs. Integrate in \(c\) conditional on \(d\), using the oriented transverse change of at most \(8D_q\) from (D10). Thus the bound required in directional.md §3 for either of its two maps holds with
\[
                    2^{16}(D_q+\rho\,{\bf1}_{zz'\le0}).
\]
The angular unit-vector part and the case of larger energies are unchanged.

For the extra term in the broad-window argument of that section, with its width parameter \(l'=s'+\epsilon\) for a window \(s'\ge\epsilon\), the integral needed on active inputs with \(|z|\le2\) is at most
\[
 \int_{\substack{|p|\le .3\\ zz'\le0}}
         f_{3l'}(|\xi|^2-1)\, f_{2\epsilon}(|\xi+q|^2-1)\,d\xi
                       \le 2^{16} l'\sqrt\epsilon .              \tag{G5}
\]
Here \(f_r(x)=r^2/(x^2+r^2)\) and \(z'=z+q_2\). Where \(||\xi|^2-1|\ge1/2\), use \(36(l')^2\) on the first factor and \(2\pi^2\epsilon\) for the integral of the second. Otherwise \(|\xi|\ge1/\sqrt2\), \(|z|\ge.6\) and \(|q|\ge.6\). At fixed radius the set \(||\xi+q|^2-1|\le b\) has angular length \(\le 20\sqrt b\) by the cosine sublevel estimate of lower.md §2. Split at \(b=2\epsilon\), then double and sum with the decreasing weights \(2^{-2j}\) for the dyadic shells starting at \(2^j(2\epsilon)\). The angular integral is \(\le 200\sqrt\epsilon\). The remaining radial integral of \(f_{3l'}\) with measure \(r\,dr\) is at most \(3\pi l'/2\), proving (G5).

Thus the broad-window bound for either map is at most \(2^{38}s'(\epsilon+\rho\sqrt\epsilon)\), by (G5), the \(D_q\) integral in directional.md §3.1 and its unchanged inactive and large-\(|z|\) estimates. The translation in §3.2 there requires only intervals independent of \(z\) within \([-.3,.3]\). It gives at most \(2^{46}s'(\epsilon+\rho\sqrt\epsilon)\) for a narrow window. Summing as for (D8) proves the asserted \(2^{64}\ell\epsilon^{3/4}\) bound.

If (G4) failed, after the two exclusions of (D7) the mean integrated dimension would be \(\ge.05t'\) by the lengths of the intervals and (U2). The synthesis estimate there gives \(\epsilon\|Cy\|\ge t'\|y\|\) since the width is at least \(2^{14}t\). Applying (D7) and the new (D8) now gives
\[
                    .05(t')^3\le36t'\cdot2^{64}\ell\epsilon^{11/4},
\]
contrary to (G2). This proves (G4).

## 3. The spectral and angular divisions

### 3.1. Only a bounded number of spectral scales

Use the spectral windows of strip.md §2 of widths \(t,2t,\ldots\) on each sign, through the first width at least 1. By (U4)'s tail argument the part past this list on either side has total norm at most \(2\epsilon/\sqrt t<1/64\).

Put \(P={\bf1}_{\{|L|<2^J t\}}\). We claim that \(K-PKP\) has norm at most \(1/16\) on a subspace of mean integrated codimension at most
\[
     2^{210}\epsilon^2\left(\frac{1+J}{\sqrt{2^J t}}
                                      +\frac{\ell^4}{\rho}\right). \tag{G5a}
\]
This holds for any integer \(J\ge0\) with \(2^Jt<1\). We include the case of the entire \(K\) by also allowing \(P=0\) in the claim at \(J=0\). For our choice \(J=\lceil1000+4A\rceil\) we have \(2^Jt<1\) and the cost is \(<2^{-40}t\). Indeed \(\epsilon^2/t^{3/2}=2^{21}\lambda_*^{-3/2}\) and \(\epsilon^2/(t\rho)\le 2^{14}\epsilon^{5/12-1/40}\). The claim is proved below in §5.1 after developing estimates for a single angular band which apply to both the high windows and the rest.

It will therefore suffice to estimate \(PKP\) on at most \(2(J+1)^2\) ordered pairs of windows, including both sign orders. Below, paying a dimension means imposing linear constraints on the input, with codimension bounded by the stated amount after integration.

### 3.2. Bands that move with both strips

For input \(p\in I_-\) and output \(p'=p+u\in I_+\), split \(B_{+-}\) into bands at
\[
             \phi=F,2F,\ldots
                      \quad\text{through the first }\phi\ge.04 .
\]
For each \(\phi\) divide \([-\rho,\rho]\) into the fewest **dyadic** equal subintervals of length \(\le\phi/512\), meaning that their number is a power of two. Let \(d_\phi\) be the center of the one containing \(d\). These partitions are nested. With \(\psi\) the linear cutoff from strip.md §3, put
\[
      \psi_\phi=\psi\big(|p+p'-2(d-d_\phi)|/\phi\big).
\]
Use first \(\psi_F\), then the differences \(\psi_\phi-\psi_{\phi/2}\). The last cutoff equals one since \(|p+p'|\le.02+2\rho\). For a difference, write \(w=p+p'-2(d-d_\phi)\). On its support
\[
                  \phi/3\le |w|\le 2\phi .
\]
Indeed the two arguments before taking moduli and dividing by the widths differ by \(2(d_\phi-d_{\phi/2})\) of magnitude \(\le\phi/512\). Split each difference by the sign \(\eta\) of \(w\). Each multiplier is Lipschitz in \(p+p'\) for fixed shifts, including the split at zero where the difference vanishes in a neighborhood. Thus all signals are bounded by the Fourier-series argument of strip.md §3. Use adjoints for the other sign order.

Crucially, on each subinterval for \(\phi/2\), both \(d_{\phi}\) and \(d_{\phi/2}\) are fixed. Translating \(p,p'\) with \(d\) there leaves the multiplier unchanged. This is how the following spectral averaging will be used. The length \(2L_0\) of such a subinterval satisfies
\[
         2^{-11}\min(\phi,\rho)\le 2L_0\le\phi/1024 .
\]
This follows by minimality of the dyadic subdivision, including the case of a single subinterval.


## 4. Damped evolution for a noninitial band

Fix a difference band \(\phi\) and sign \(\eta\). Subdivide each strip into consecutive intervals of length \(\phi/128\), clipping the last one. Write \(P_{\sigma j}\) for the interval projections, \(J_\sigma f=(P_{\sigma j} f)_j\) for the isometry to these copies of the **whole** strip, and \(X\) for the matrix between copies with entries
\[
  X_{jk}=P_{+j} B_{+-}^{\rm band} P_{-k}.
\]
Here the superscript includes the choice of sign. Then \(J_+^* X J_-=B_{+-}^{\rm band}\). At any transfer the total length of the input support is at most \(3\phi\) by the restriction on \(w\), since \(p'=p+u\). Each entry belongs to just one rectangle of copies, so \(\|X\|_2^2\le 3\phi\).

In either strip and copy use the damping of transmission.md §4 with \(\nu=\eta\), thus
\[
 \Lambda_{\sigma j}(p)=\phi[\eta(b_{\sigma j}-p)]_+ ,
\]
where \(b_{\sigma j}\) is the lower endpoint of the interval if \(\eta=1\), and the upper endpoint if \(\eta=-1\). Put
\[
      U_\sigma(S)=e^{-i\eta S H_\sigma},\qquad
      \mathcal U_\sigma(S)=
                \bigoplus_j\exp(S(-i\eta H_\sigma-\Lambda_{\sigma j})).
\]
The estimate (T7) applies for the comparison of these evolutions with the \(J_\sigma\)'s. In fact conditional on \(d\), the partition is translated as a whole by \(\sigma c\), with at most \(2^{10}/\phi\) pieces and the required bounds on untranslated momenta.

### 4.1. A squared norm estimate

Set \(\mu=\min(\phi,\rho)\) and
\[
  \mathcal Y(S)=\int_0^S \mathcal U_+(r)^* X\mathcal U_-(r)\,dr .
\]
Then
\[
       \mathbb E\|\mathcal Y(S)\|_2^2
                    \le 2^{40}\min(S^2\phi,S/\mu) .              \tag{G6}
\]
The first bound follows from contractions. For the second, at fixed \(c\) and fixed subinterval of the shift \(d\) from §3.2, use the transverse Hilbert space of kernels from blocks.md §3, here with the full two strips and all the copies. The conjugation in the integral acts by \(e^{ir\mathcal A}\) with
\[
  (\mathcal A Z)_{jk}=
        \eta(H_+ Z_{jk}-Z_{jk} H_-)
                  +i(\Lambda_{+j} Z_{jk}+Z_{jk}\Lambda_{-k}).
\]
Indeed the proof of (U17) in strip.md §6 applies with the interval projections inserted and with the two extra bounded multipliers. This follows by the same convergent series after removing the free factors, including for contractions instead of unitaries. For real parameters the group at \(r\ge0\) is contractive also on this Hilbert space, by bounded perturbation of the free group and differentiation of the squared norm, or by (U1). Discard copy pairs whose signal is identically zero. Each remaining pair has the following property for **every** \(p'\) in its indicated output interval and \(p\) in its indicated input interval, at the midpoint \(d_{\phi/2}\) of the subinterval:
\[
                           \eta(p+p')\ge\phi/4 .
\]
Indeed a signal entry gives \(\eta w\ge\phi/3\), translation to the midpoint costs at most \(\phi/512\) in the sum relative to \(w\), and the total length of the two intervals is at most \(2\phi/128\).

Identify the kernel spaces by translation in \(p\) and \(p'\) as \(d\) varies. The transfer labels, convolution actions, band cutoffs and damping entries are then fixed. On the disk \(|d-d_{\phi/2}|\le2L_0\), \(\mathcal A\) is a fixed self-adjoint multiplication by \(\eta v\) plus bounded analytic terms. The signal \(X\) is analytic there, since only the multipliers \(G_s\) change, and \(\|X(d)\|_2^2\le 2^{10}\phi\) throughout by the length bound and the multiplier bounds of blocks.md §4. In particular conjugate multipliers in a right action at real arguments are continued by their analytic real-axis formulas. We claim that
\[
            \operatorname{Im}\mathcal A(x+iy)
                        \ge y(\phi/16) I\qquad (y\ge0) .          \tag{G7}
\]
In the notation of blocks.md §4 the derivative of the free diagonal in this complex shift is \(\eta(f_s(p')+f_s(p))\), with arguments translated by the shift. For each fixed imaginary part the real part of \(f_s\) is odd in the real part with derivative between \(1/2\) and 3. For a momentum on the **whole** output strip set \(d_+=[\eta(b_{+j}-p')]_+\) in untranslated real coordinates, and use \(d_-\) on the whole input strip similarly. If both distances are zero, the signed sum of the two real coordinates after translation is at least \(\phi/4-4L_0\). The same lower bound applies on replacing an exterior point by its corresponding endpoint. Thus the real part of the free derivative at general momenta is at least
\[
                        \phi/10-3(d_++d_-).
\]
Here \(|p|,|p'|\le.30\) on the complex disk, so all the derivative bounds apply. The change of the bounded potential terms costs at most \(128\epsilon y\) in imaginary part. Integrate the free bound vertically, add the damping \(\phi(d_++d_-)\), and use \(y\le\phi/1024,\ 128\epsilon\le\phi/100\) from (G2) and \(F\ge2^{2000}\epsilon^2/t\). This proves (G7).

The spectral integral (B2) of blocks.md §1.1 also holds if the real-axis self-adjointness assumption on the total operator is replaced by nonnegative imaginary part there. In the proof the negative imaginary part of the scalar resolvent pairing on the diameter is then **at least** \(M\|(\mathcal A+iM)^{-1}X\|_2^2\), by substituting \((\mathcal A+iM)^{-1}X\) in the quadratic form. The inverse argument and upper arc bounds are unchanged. Apply it with \(M=1/S\) and \(D=(\phi/16) I\). For real \(d\),
\[
             \|\mathcal Y(S)\|_2\le 3\|(\mathcal A+i/S)^{-1}X\|_2 .
\]
Indeed insert \(X=(\mathcal A+i/S)Y\), differentiate the evolution on \(Y\) for the first term, and use contraction on the remaining integral. Thus the mean squared norm in \(d\) on this subinterval is at most
\[
        \frac{9S}{2L_0}\,16\cdot(16/\phi)\cdot 2^{10}\phi
                      \le 2^{40}S/\mu .
\]
Averaging in the other parameters proves (G6).

### 4.2. A trace norm estimate for the difference

Let \(Y(S)\) be the analogous integral between the true undamped groups with signal \(J_+^*XJ_-\). Then
\[
 \mathbb E\|Y(T)-J_+^*\mathcal Y(T)J_-\|_1
       \le 2^{100}\epsilon T\,
                   \frac{(1+\log_2(1+T\phi^2))^{3/2}}{\sqrt{\phi\mu}} .
                                                                    \tag{G8}
\]
In the doubling identity at \(2S\), bound the two copies of the difference at \(S\) by their trace norms, and in the second copy change the two outside evolutions of the compressed integral one at a time. This is (U19) of strip.md using contractions. For the changes, take (T7) and (G6) and Cauchy–Schwarz. Thus the left side is at most \(2^{82}\epsilon\) times
\[
 \sum_{S=T,T/2,\ldots}\frac{T}{S}
      \sqrt{\frac S\phi(1+\log_2(1+S\phi^2))}
                 \min(S\sqrt\phi,\sqrt{S/\mu}).
\]
There is no terminal error. The free parts intertwine exactly, all other generator differences on the isometries are bounded at fixed \(\phi\), and their integrated cost at time \(S\) is \(O_\phi(S^2)\) in trace norm by (U1) and the finite trace on the strip. Thus multiplication of the last error by \(T/S\) gives a vanishing result. In the sum through \(S\le1/\phi^2\) use the first choice in the minimum and sum the geometric series in \(\sqrt S\), costing at most \(8T/\phi\). The remaining levels cost at most \(2T(1+\log_2(1+T\phi^2))^{3/2}/\sqrt{\phi\mu}\), proving (G8).

## 5. Summing over angles and energies

### 5.1. Cost of the noninitial bands

On any spectral rectangle within the full window list write \(a',c'\) for the two widths, \(M=\max(a',c')\), \(T=1/(4M)\). For each band and sign use the inverse of the short average from strip.md §2 at this \(T\), applied separately to the two parts in (G8). The time sign \(\eta\) changes neither the inverse bound two nor the estimates on the two projections. For the reversed order of the two strips take adjoints. With both spectral weights and \(\epsilon\), (U2), (G6), (G8) give squared full 2-norm and full 1-norm costs in expectation bounded respectively by
\[
       2^{50}\epsilon^2/\mu,\qquad
       2^{110}\epsilon^2
          \frac{(1+\log_2(1+T\phi^2))^{3/2}}{\sqrt{\phi\mu}} .    \tag{G9}
\]
For instance the first uses
\(4\epsilon^2/(a'c')\cdot4\cdot 2\min(a',c')\cdot 2^{40}/(T\mu)\),
and the other uses \(2\epsilon/\sqrt{a'c'}\cdot2\cdot2\sqrt{a'c'}/T\) times (G8).

**Proof of (G5a).** Apply (G9) separately on each rectangle in the claim, starting the angular band division of §3.2 at \(F_M=\sqrt M\) in place of \(F\). If \(F_M\ge.04\) use just the initial band, with multiplier one. The arguments for (G6)–(G9) require only \(\phi\le.08,\ 128\epsilon\le\phi/100\) on the noninitial bands, and hold also when \(F_M\ge\rho\). For the initial band the transverse squared 2-norm of the signal is at most \(3F_M\), by the length restriction per transfer, also when this is the whole signal. Its weighted squared full 2-norm is at most \(24\epsilon^2/\sqrt M\) by (U2). Include this in the first sum.

Add the first pieces in root mean square within the rectangle and the second in mean trace norm. For \(\phi=2^j\sqrt M\le\rho\) use \(\mu=\phi\) and \(1+\log_2(1+T\phi^2)\le 2+2j\). The series in \(\sqrt{F_M/\phi}\) sums to less than 4 and \(\sum_{j\ge0}(1+j)^2 2^{-j}=12\). For the bands with \(\phi>\rho\), use \(\mu=\rho\), at most \(4\ell\) bands, \(1+\log_2(1+T\phi^2)\le4\ell\) and \(\sum_{\phi>\rho}\sqrt{\rho/\phi}\le4\). This bounds the sum of the expected squared full 2-norm of the first operator and expected full 1-norm of the second on the rectangle by
\[
               2^{180}\epsilon^2(1/\sqrt M+\ell^2/\rho),
\]
including both choices of \(\eta\). The squared 2-norms add across these rectangles and we use the triangle inequality for the 1-norms. There are at most \(32\ell^2\) rectangles. The sum of \(1/\sqrt M\) including both sign orders is bounded by
\[
          \frac2{\sqrt t}\sum_{j\ge J}(2j+1)2^{-j/2}
                             \le\frac{64(1+J)}{\sqrt{2^Jt}} .
\]
Discarding the two right singular spaces above \(1/64\) costs at most \(2^{12}\) times the sum of the two norm estimates. Together with the tail past the list, the remaining operator has norm at most \(3/64\). This proves (G5a) without using the evolution estimates (U6)–(U19) of strip.md.

**Returning to \(PKP\).** Use the original \(F\). Add in root mean square for the first pieces on one rectangle and in mean trace norm for the second pieces. For \(\phi=2^j F\le\rho\), use \(\mu=\phi\) and
\(1+\log_2(1+\phi^2/t)\le 2^{14}A+2j\). For \(\phi>\rho\) use \(\mu=\rho\), at most \(4\ell\) bands and \(1+\log_2(1+\phi^2/t)\le4\ell\). In this last range the square-root costs for the first pieces can be summed with the number of bands, while the second pieces use \(\sum_{\phi>\rho}\sqrt{\rho/\phi}\le4\). Thus the squared 2-norm cost of the first sum plus the 1-norm cost of the second, in expectation per rectangle, is at most
\[
              2^{180}\epsilon^2
                 \left(\frac{A^{3/2}}F+\frac{\ell^2}{\rho}\right).
\]
The geometric sums here use \(\sum_{j\ge0}(1+j)^2 2^{-j}=12\), and both choices of \(\eta\) are included.

Over rectangles the squared 2-norms add, and for the second pieces sum the trace norms. Discard the two right singular spaces above \(1/64\) of the resulting sums. The total mean dimension cost is at most
\[
        2^{320}\epsilon^2 A^2
                   \left(A^{3/2}/F+\ell^2/\rho\right)<2^{-40}t .   \tag{G10}
\]
Indeed \(2(J+1)^2\le2^{23} A^2\). For the first term use the definition of \(F\). For the other, \(\epsilon^2/(t\rho)\le2^{14}\epsilon^{5/12-1/40}\), and \(A\le\ell\). Taking logarithms at \(\log_2(1/\epsilon)=2000000\) and increasing that parameter gives the result.

### 5.2. The initial band and the final count

The remaining signal is the initial cutoff \(\psi_F B_{+-}\) in each spectral rectangle, with the reverse for the other sign order. Its contribution to \(PKP\) has expected squared full 2-norm at least \(2^{-22}t\) for each gap midpoint. Indeed cut its right singular space at \(1/64\) as well. Together with the two exclusions in (G10) and those for the high windows in §3.1, the remaining norm is at most \(1/16+3/64<1/8\). The mean dimension cost of this last exclusion is bounded by \(2^{12}\) times the indicated squared norm. Now apply (G4).

We sum that squared norm over gap midpoints in the group using the same \(c,d\) throughout. Apply (B6) of blocks.md §3 with a single block on each of the two strips, with the initial cutoff in the signal \(X(s)\). Write
\[
             B_0=\int\sum_q |V_q|^2\,
          {\bf1}_{\{p\in I_-,\ p'=p+u\in I_+,\ |p+p'|\le3F\}}\,dp
                         \le 3F m_l .
\]
Indeed the cutoff support has this restriction by its definition, and \(.3\le |u|\le .6\). The signal satisfies the same analytic and derivative estimates in \(s\) as in blocks.md §4, since the extra multiplier is bounded by one and independent of \(s\). In particular (B6) bounds the squared norm by \(40\epsilon^2 P_M(s)\) for the difference generator on kernels, with \(M\) the larger width. By the spectral average in blocks.md §4.3,
\[
                            \sum_i P_M(s_i)\le2^{21}B_0/t
\]
over the midpoints of this group. That estimate precedes the geometric restriction to nearby indices there. It uses only the energy derivative \(1/(2d_s(p'))+1/(2d_s(p))\) up to sign, \(|p|,|p'|\le.30\), the bounded analytic derivatives and \(t\)-separation. Separation holds by disjointness of the gaps and their half-widths. Thus summing over the rectangles, sign orders and taking the expectation,
\[
       2^{-22}t\,\#\{\text{midpoints in group }l\}
                            \le 2^{55}\epsilon^2 A^2 F m_l/t .    \tag{G11}
\]
Use (G3) and \(F=2^{2000}A^4\epsilon^2/t\) to obtain (G1). These bounds apply first to any finite selection of gaps, so there is no finiteness assumption on the number of spectral gaps.

## 6. Another proof of the sharp upper exponent

**Proved.** Use (G5a) for the whole operator, \(P=0,\ J=0\), with \(t=2^{156}\epsilon^{4/3}\), at \(0<\epsilon\le 2^{-2000000}\). There is no need for \(F\) or a count over energy groups in this application. Take \(s=0\), scaling at a single gap midpoint. All bounds for (G4) and (G5a) apply. Indeed \(\epsilon^2<t<\epsilon,\ 128\epsilon\le \sqrt t/100,\ t^2>2^{100}\ell\epsilon^{11/4}\), and the proof of (G4) needs only gap width at least \(2^{14}t\) in addition. But
\[
      2^{210}\epsilon^2(t^{-1/2}+\ell^4/\rho)<2^{-8}t ,
\]
since \(t^{3/2}=2^{234}\epsilon^2\). Thus (G5a) contradicts (G4) if the width is at least \(2^{14}t=2^{170}\epsilon^{4/3}\). The bound \(w\le\delta\) suffices for the exponent on the remaining compact range, for instance with constant \(2^{1000000}\) multiplying \(\delta^{4/3}\). This alternative uses the two traces, the rank argument and short averaging of strip.md §§1–2, the oriented synthesis, (D7)–(D10), the analytic spectral integral and the transmission estimate. It bypasses the comparison to periodic extensions in strip.md §§3–7.

## 7. Tests and remaining issue

**Numerical.** [count.py](scripts/count.py) tests the tangency integral, displaced apertures, nested division and endpoints, imaginary part, semigroup and spectral integral for the damped conjugations, dyadic series and threshold choices ([output](output/count.txt)). This includes the high-window estimate and the scales in §6. [transmission.py](scripts/transmission.py) tests the underlying one-sign comparison separately. The strip synthesis and energy averaging have additional tests in directional.md and blocks.md.

**Open.** The dependence on \(\lambda_*\) need not be optimal. The proof loses logarithms through the spectral rectangles up to \(J\), the comparison (T7) and summation in (G8). It gives no bound on the total number of arbitrarily small gaps.

