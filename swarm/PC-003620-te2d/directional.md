# Necessary Fourier mass in backscattering directions

**Proved.** A gap of order \(\delta^{4/3}\) forces a distribution of Fourier energy along the entire backscattering circle. There is a quantitative bound on a sum of reciprocals of the masses of many short arcs, with a radial weight on scale \(\delta\) and no logarithm. In particular a limiting distribution supported on countably many directions cannot suffice, even with the directions dense. The same bound groups all gaps of this order in an octave into a bounded number of energy intervals of relative size \(O(\delta)\). We give the argument for either polarization. The result is additional to (1) of [NOTES.md](NOTES.md). Theorem D′ in §8 allows unequal arc lengths, improves the worst-direction resolution to \(O_{\lambda_*}(\epsilon^{1/6})\), and gives a bound on underexcited directions simultaneously over scales.

## 1. The distribution estimate (proved)

Use the normalization in NOTES.md §2 at a gap midpoint, so \(a=1+\delta/2,\ \epsilon=\delta/(2+\delta)\), the mass is \(1+\epsilon V\), and \(q\) below is a reciprocal vector in the scaled coordinates. In particular the original reciprocal vector is \(\sqrt{a\lambda_{\rm mid}}\,q\). Use **any** orthogonal coordinates \(q=(u,v)\). Put \(d(p)=\sqrt{1-p^2}\) and, for \(|u|\le1\),
\[
       D(q)=\max\{\epsilon,\min(1,|v-2d(u/2)|)\}.
\]

**Theorem D.** Suppose a gap in TM, TE or their union has relative width \(w\), with
\[
       w\ge\lambda_* \epsilon^{4/3},\qquad
       0<\lambda_*\le1,\qquad
       0<\epsilon\le(2^{-1000}\lambda_*)^{200}.                   \tag{D1}
\]
Here \(\lambda_*\) is a dimensionless threshold. Let \(\epsilon^{1/8}\le r\le1/100\) and take any centers \(p_i\in[-1/4,1/4]\) spaced at least \(5r\) apart. Define
\[
       M_i=\sum_{|u-2p_i|\le8r}|V_q|^2
                           \left(\frac{\epsilon}{D(q)}\right)^{1/8}.
\]
Then
\[
                       \sum_i\frac{r^2}{M_i}
                            \le 2^{600}\lambda_*^{-3}.           \tag{D2}
\]
In particular every \(M_i>0\). The scale and angle in this inequality are independent of lattice geometry. Since \(\sum_i M_i\le2\) by the spacing and Parseval, (D2) forces significant mass in many different directions at once.

The supplied `wg2-upper/index_2d.md` (Ls3) treats the scalar problem by a global annular mass bound with logarithmic factors. We use the related idea of splitting the opposite-sign interaction by the free detuning. Here we keep the loss at **each** arc, and obtain (D2) by a squared sum across arcs. The proof below uses [strip.md](strip.md), including its positive commutator and time subdivision, and the axial translation idea in the supplied `wg2-upper/NOTES.md` §5. We include all further estimates. No period or frequency theorem from the seed is assumed.

### 1.1. Consequences (proved)

First, take any sequence as \(\epsilon\downarrow0\) with fixed \(\lambda_*\). For any continuous \(f\) supported in a compact subinterval of \((-1/4,1/4)\),
\[
 \left|\int f(x)\,dx\right|^2
  \le 2^{610}\lambda_*^{-3}
     \liminf_{\epsilon\downarrow0}\sum_{|u|\le1}|V_q|^2
           |f(u/2)|^2 \left(\frac{\epsilon}{D(q)}\right)^{1/8}.   \tag{D3}
\]
Use \(r=\epsilon^{1/8}\) and the centers \(5rj\) in the indicated interval of centers. Apply Cauchy–Schwarz to \(\sum_i 5r f(p_i)\) with weights \(M_i\), then (D2). In \(\sum_i |f(p_i)|^2 M_i\) a transfer occurs at most twice and the squared values can be replaced by \(|f(u/2)|^2\) with total error \(o(1)\) by uniform continuity.

If the measures \(\sum_q |V_q|^2\delta_q\) converge against continuous compactly supported tests to a measure \(\mu\), the last weighted sum in (D3) can be replaced in that inequality by
\[
          \int_{\{(u,v): |u|\le1,\ v=2d(u/2)\}}
                          |f(u/2)|^2\,d\mu(u,v).
\]
Indeed outside any fixed neighborhood of the arc the weight tends uniformly to zero. Use continuous cutoffs equal to one near the relevant compact arc, supported in shrinking neighborhoods, then bounded convergence. This also works on subsequences. In particular if a compact subset of this open arc has zero \(\mu\)-mass it has zero arclength, by taking continuous functions between zero and one equal to one on its \(u/2\) projection and supported in shrinking neighborhoods of that projection. The arclength density in \(u/2\) is bounded above and below there. By inner regularity of length and rotation, arclength on the entire circle of radius two is absolutely continuous with respect to the restriction of \(\mu\). This rules out purely atomic limits on that circle.

Second, put \(\eta=2^{-640}\lambda_*^3,\ h_*=\eta^{-8}\epsilon<.01\). With one center zero and \(r=1/100\), (D2) implies
\[
                \sum_{||q|-2|\le h_*}|V_q|^2\ge\eta,              \tag{D4}
\]
since \(M_i\ge2\eta\), \(||q|-2|\le|v-2d(u/2)|\), and the total contribution from outside is at most \(\eta\). For a **fixed medium** the coefficients \(V_q\) in original coordinates are common to all midpoints. Take any octave \([E,2E]\). For two midpoints there separated by more than \(8h_* E\) the two annuli of (D4) in original coordinates are disjoint. Indeed their central radii differ by more than \(8h_* E\sqrt a/\sqrt{2E}\) while their half-widths are at most \(h_*\sqrt{2aE}\). Thus a maximal such separated set has at most \(\eta^{-1}\) points. Every midpoint satisfying (D1) lies within \(8h_* E\) of that set. This covering works even when the polarizations are pooled. For any of the three spectra individually, the number of these gaps in the octave is at most
\[
               \eta^{-1}\big(1+16\eta^{-8}\epsilon^{-1/3}/\lambda_*\big)
\]
because distinct midpoints are separated by at least \(E\lambda_*\epsilon^{4/3}\) by disjointness. By (1) of NOTES.md the sum of their relative widths is \(O_{\lambda_*}(\epsilon)\), with constant at most \(2^{174}\eta^{-1}(1+16\eta^{-8}/\lambda_*)\).


For a stronger count at fixed threshold and small contrast, see [energies.md](energies.md), where the number is bounded independently of contrast over the whole positive axis. For a stronger angular resolution outside a small exceptional set, see [arcs.md](arcs.md).

## 2. Paired strips and the required singular count (proved)

Put
\[
       t=2^{-14}\lambda_* \epsilon^{4/3},\qquad
       \ell=\log_2(2/\epsilon),\qquad
                   \epsilon^2<t<\epsilon .
\]
Use the strip construction of NOTES.md §4 and strip.md §§1–2 with \(b\) uniform in \([r,2r]\) and now two **different** intervals per center,
\[
             D_{\sigma i}=\{p:|\sigma p-p_i|\le b\},\qquad
                                 \sigma=\pm1 .
\]
We can use the same \(b\) for all centers. For each sign the intervals are disjoint, and all lie inside \([-.3,.3]\). Work separately at each \(i\), suppressing that subscript where possible. Use \(P_\sigma\) for the transverse interval projection, \(G=(2d)^{-1/2}\),
\[
 \begin{split}
  B_{\sigma\rho}&=P_\sigma G V G P_\rho,\qquad
  H_\sigma=z-\sigma d-\sigma\epsilon B_{\sigma\sigma},\\
  L&=H_+\oplus(-H_-),\qquad
  W=\begin{pmatrix}0&B_{+-}\\B_{-+}&0\end{pmatrix},\qquad
  \widetilde L=L-\epsilon W,\\
  \mathcal P&={\bf1}_{(-4t,4t)}(\widetilde L),\qquad
  D_t=|L|+t,\qquad K=-\epsilon D_t^{-1/2} W D_t^{-1/2}.
 \end{split}
\]
The two-copy spaces and all these operators refer to the chosen pair. The strip operators are self-adjoint where appropriate, and the trace, measurability and finite-rank assertions of strip.md §1 apply verbatim since the intervals are still bounded and independent of \(z\). Let
\[
             n_i=\mathbb E_b\mathcal T({\bf1}_{(1/8,\infty)}(|K|)).
\]
We will prove
\[
             n_i\ge rt ,                                          \tag{D5}
\]
\[
 \begin{split}
             n_i&\le 2^{220}\frac{\epsilon^2}{\sqrt t}
                  (M_i+\rho_i\sqrt{M_i})+
                      2^{200}\epsilon^{3/2}\ell^3,\\
             &\qquad \rho_i\ge0,\quad\sum_i\rho_i^2\le1 .         \tag{D6}
 \end{split}
\]
The first inequality is a necessity from the physical gap. The second one uses only the strip interaction. To see the conclusion, (D1) implies \(2^{200}\epsilon^{3/2}\ell^3\le rt/2\), using \(r\ge\epsilon^{1/8}\). Thus \(r/\sqrt{M_i}\le2^{242}\lambda_*^{-3/2}(\sqrt{M_i}+\rho_i)\). Square and sum to prove (D2).

### 2.1. A weighted selection of strip vectors

Use (U5) in strip.md, whose argument needs no equality of the two intervals. Intersect the range of \(\mathcal P\) with the condition that \(D_t^{1/2}y\) avoid the right singular space of \(K\) above \(1/8\). Let \(\mathcal Q\) be the orthogonal projection onto this intersection. It is measurable, for example by taking the kernel projection of the constraint on the finite spectral space, where \(D_t^{1/2}\mathcal P\) is the strong limit of the spectral truncations on the left. Since the integrated count of \(|L|<t\) is \(2t(|D_{+i}|+|D_{-i}|)=8tb\) by (U2), we have
\[
       \mathbb E_b\mathcal T(\mathcal Q)\ge8rt-2n_i .
\]
Moreover on the intersection
\[
   \|D_t^{1/2}y\|\le \|D_t^{-1/2}L y\|+t\|D_t^{-1/2}y\|
        \le5\sqrt t\|y\|+\tfrac18\|D_t^{1/2}y\|.
\]
Thus \(D_t^{1/2}\mathcal Q\) has norm at most \(6\sqrt t\), so by taking its product with its adjoint and conjugating with \(D_t^{-1/2}\),
\[
                             \mathcal Q\le 36t D_t^{-1}.           \tag{D7}
\]
The second exclusion gives extra information on the angular error at a cost of just one more copy of the singular count.

### 2.2. Synthesis and the trace estimate needed

Use \(R(\xi)\) from (11) in NOTES.md for TE and 1 for TM. Write \(\operatorname{sgn}(0)=1\). For \(\xi=(p,z)\) let \(P_a(\xi)\) be the indicator \(p\in D_{\operatorname{sgn}z,i}\), and put \(F(\xi)=f_{2\epsilon}(|\xi|^2-1)\) as in NOTES.md. The subscript on \(P_a\) denotes active output. Define \(S\) by summing the zero extensions of the two components times \(G\), and \(J=S\Xi\) with only the component of sign \(\operatorname{sgn} z\) retained.

The calculation (9)–(12) of NOTES.md holds with \(P_a\) on the output in place of \(P\). In detail \(\widetilde L=\mathbb A-\epsilon S^*VS\) as before, \(\|S\|\le\sqrt2\), and \((G^{-1},G^{-1})\Xi\) on the two intervals times \(S^*\) is \(P_a\). On the range of \(\mathcal P\) the norm of \(\mathbb A\) applied to a unit vector is \(\le6\epsilon\), giving \(\|Jy\|\ge\|y\|/2\) there. Only the active component occurs in \(J\). Using the same free filter and the perpendicular bound in TE, (6) there gives
\[
   \frac{g}{2\sqrt2}\|y\|\le52 t\|y\|+\epsilon\|C y\|,\qquad
             C=F^{1/2}(R^*VR-P_a V)J,\qquad y=\mathcal P y .
\]
By (3) there \(g\ge\lambda_*\epsilon^{4/3}/3\), also for either problem at the center of a gap of the union. In particular \(\epsilon\|Cy\|\ge t\|y\|\). We show next that
\[
              \mathbb E_b\|C D_t^{-1/2}\|_{\mathcal T,2}^2
                                    \le2^{40}\epsilon\ell/r.     \tag{D8}
\]
If \(n_i<rt\), apply the last residual inequality on \(\mathcal Q\), sum and integrate, and use (D7),(D8). The result
\[
         6rt^3\le36\cdot2^{40} t\epsilon^3\ell/r
\]
contradicts (D1), since \(r^2 t^2/\epsilon^3\ge 2^{-28}\lambda_*^2\epsilon^{-1/12}\). This proves (D5) subject to (D8). Both uses of (D1) here are checked by taking logarithms at \(\log_2(1/\epsilon)=200(1000+\log_2(1/\lambda_*))\) and increasing \(\log_2(1/\epsilon)\).


## 3. Axial averaging of the synthesis error (proved)

Let \(P^\sigma_s={\bf1}_{[-s,s]}(H_\sigma)\), and \(C_\sigma\) denote \(C\) on that input. We prove
\[
             \mathbb E_b\|C_\sigma P^\sigma_s\|_{\mathcal T,2}^2
                          \le 2^{32}s\epsilon/r
                                     \qquad(0<s\le2).             \tag{D9}
\]
For \(\eta=\xi+q=(p',z')\), set
\[
      D_q=||\xi|^2-1|+||\eta|^2-1|+|\det(\xi,\eta)| .
\]
On input \(\sigma=\operatorname{sgn}z\), the following averaged discrepancy estimate applies, including to TE vectors:
\[
   \mathbb E_b\,{\bf1}_{D_{\sigma i}}(p)
              |R(\xi)-P_a(\eta)R(\eta)|^2\le128D_q/r .          \tag{D10}
\]
When the sum of the two energy errors is at least \(1/2\), this is immediate. Otherwise the two lengths are at least \(1/\sqrt2\). For potentially contributing inputs \(|p|\le.3\), the two **oriented** momenta have angle at most \(2\pi/3\) since both point into the same axial half-plane and the oriented input unit vector has transverse component of modulus \(<1/2\). The distance between their unit vectors is at most twice the sine of this angle, hence at most \(4|\det(\xi,\eta)|\). The distance between the oriented momenta themselves is at most \(8D_q\) using also the radial difference. Thus the probability of starting inside and exiting is bounded by
\[
     r^{-1}\big||\sigma p-p_i|-|\operatorname{sgn}(z')p'-p_i|\big|
                                \le 8D_q/r .
\]
For an inside-to-inside transfer use the unit vector bound, with squared distance at most twice the distance. This proves (D10).

For later use define an auxiliary vector map on component \(\sigma\) with entries
\[
  (C'_\sigma)_{\eta,\xi}
      = F(\eta)^{1/2}\left(R^0_\sigma(p)-P_a(\eta)R(\eta)\right)
                                     V_q G(p),\qquad p\in D_{\sigma i},
\]
where \(R^0_\sigma(p)=R(p,\sigma d(p))\). This map includes **all** axial inputs on that interval. With \(R^0_\sigma\) in (D10), still at active inputs, the bound holds with \(512\) in place of \(128\), since \(|z-\sigma d(p)|\le 2||\xi|^2-1|\) and normalizing a vector whose length is \(\ge1/\sqrt2\) is Lipschitz on that set with constant 3. At inactive inputs we will use the trivial squared bound four.

### 3.1. Broad windows

With \(A_\sigma=\sigma z-d(p)\) and \(l=s+\epsilon\), the norm bound on \(A_\sigma P^\sigma_s\) gives \(P^\sigma_s\le2 f_l(A_\sigma)\), as in (9) of NOTES.md. For \(s\in[\epsilon,2]\) use this order before unfolding the squared norm in (D9), for either \(C_\sigma\) or \(C'_\sigma\). At active input with \(|z|\le2\) we have \(f_l(A_\sigma)\le f_{3l}(|\xi|^2-1)\). The integral (15) there with **different** widths \(l_1,l_2\) is bounded by \(2\pi^2 l_1l_2\). Indeed the two error terms use the corresponding \(l_j/2\) for the weighted energy and \(\pi^2 l_{3-j}\) for the other integral. The determinant term uses \(\pi l_1\pi l_2/2\).

The active coefficient for \(C_\sigma\) uses the inner product of \(R(\eta)\) with the vector difference in (D10). Consequently the active, \(|z|\le2\) integral per transfer, omitting \(|V_q|^2\), costs at most
\(2(512/r)2\pi^2(3l)(2\epsilon)\) after averaging. At inactive inputs or \(|z|>2\), \(f_l(A_\sigma)\le 2l^2\), and \(\int F(\eta)\,d\xi\le2\pi^2\epsilon\). Including the crude squared coefficient four, summing against \(|V_q|^2\) gives in either case the bound \(2^{22}s\epsilon/r\). This proves (D9) for the broad windows, and the same estimate for \(C'_\sigma\).

### 3.2. Narrow windows

Now let \(s\le\epsilon\). On \(P^\sigma_s\) we may replace \(C_\sigma\) by \(R^* C'_\sigma\) at operator cost at most \(50\epsilon\). In fact the inactive input has norm at most \(4\epsilon\) on that spectral space since \(\|A_\sigma P^\sigma_s\|\le2\epsilon\). For the active input replacing \(R(\xi)\) by \(R^0_\sigma(p)\) costs at most \(4|A_\sigma|\) pointwise, by comparison with the unit vector at \(z=\sigma d(p)\) and the triangle inequality, including the arbitrary choice at zero.

Translate the base axial coordinate by \(x\) with \(|x|\le\epsilon\), leaving the labels unchanged. Denote the translated family by an argument \(k+x e_z\), where \(e_z\) is the axial unit vector. With output diagonal
\[
             \Phi_x(\eta)=F(\eta)^{1/2}/F(\eta+x e_z)^{1/2}
\]
we have
\[
  \|\Phi_x\|\le4,\qquad
  \| C'_\sigma(k)-\Phi_x C'_\sigma(k+x e_z)\|\le 100\epsilon .
\]
The ratio is bounded by \(1+(2\epsilon|\eta|+\epsilon^2)/
\sqrt{(|\eta|^2-1)^2+4\epsilon^2}\), using \(|\eta|\le2\) and its complement separately. Inside the parentheses of the map, the input factor is independent of the axial coordinate. The output term only varies for \(|p'|\le.3\). There, for \(|z'|\ge.4\) the sign stays fixed and the unit vector varies by at most \(10\epsilon\). For \(|z'|<.4\) the output filter \(F(\eta)^{1/2}\) is at most \(4\epsilon\). This bounds the multiplier difference before the contraction \(VG\).

Consequently the squared norm in (D9), before averaging in \(b\), is bounded by
\[
     2^{16}\epsilon^2\mathcal T(P^\sigma_s)+
      32\,\mathop{\rm Avg}_{|x|\le\epsilon}
                \| C'_\sigma(k+x e_z) P^\sigma_s(k)\|_{\mathcal T,2}^2 .
\]
Translate the integration variable on the reciprocal cell to move the shift onto the projection, with opposite sign. The trace of the product is periodic. The average of that translated projection is at most \((s/\epsilon)P^\sigma_{2\epsilon}\), by \(H_\sigma(k-xe_z)=H_\sigma(k)-x I\) and the scalar interval lengths in the spectral representation. Apply the broad estimate for \(C'_\sigma\) at \(2\epsilon\) and use \(\mathcal T(P^\sigma_s)=2s|D_{\sigma i}|\). This proves (D9).

Finally \(\|C_\sigma\|_{\mathcal T,2}^2\le8\pi^2\epsilon\) by dropping the input restrictions in the integral with \(F\). Bound \(D_t^{-1}\) on each component by identity plus the sum of \(2P^\sigma_s/s\) for \(s=t,2t,\ldots\) ending at the first \(s\ge1\). There are at most \(4\ell\) terms. Sum (D9) to prove (D8).


## 4. Refining the opposite-sign time estimate (proved)

We now prove the upper bound on \(n_i\). All norms in §§4–5 with subscripts \(1,2\), without \(\mathcal T\), are the transverse norms of strip.md §1. For \(T>0\) put
\[
               Y_i(T)=\int_0^T e^{isH_+} B_{+-} e^{-isH_-}\,ds .
\]
We will give a splitting into two bounded operators independent of the common \(z\), with
\[
 \begin{split}
  Y_i(T)&=Y_{2i}+Y_{1i},\\
  (\mathbb E\|Y_{2i}\|_2^2)^{1/2}
                   &\le 2^{60}T^{3/4}m_i,\\
  \mathbb E\|Y_{1i}\|_1
                   &\le 2^{120}\epsilon T^{3/2}m_i\, l_T\, a_i,
                   \qquad a_i\ge0,\qquad \sum_i a_i^2\le1 .       \tag{D11}
 \end{split}
\]
Here \(m_i=\sqrt{M_i},\ l_T=1\) if \(T\ge1/\epsilon\), and \(m_i=1,\ l_T=\sqrt\ell\) for shorter times. The numbers \(a_i\) can depend on \(T\). The expectation includes \(b\) and auxiliary grids as in strip.md. For \(T\le1\) the direct estimate \(T\) in square norm suffices.

For \(T>1\) split the signal \(B_{+-}\) first in transfers \(q=(u,v)\). In the long-time case use the groups
\[
          D_0\le D(q)<2D_0,\qquad D_0=2^d\epsilon,\quad d=0,1,\ldots,
\]
through the group containing 1. Write \(\nu_{i,d}\) for the root squared Fourier mass in the group with \(|u-2p_i|\le8r\). The transfer in the signal already satisfies this transverse restriction. When \(T<1/\epsilon\) use a single group of all transfers, with the mass bounded by 1. In both cases write \(\nu_i\) for the chosen bound at fixed group.

Also split by \(|p+p'|\) as in strip.md §3, \(p\) the input and \(p'=p+u\) the output. Here \(|p+p'|\le4r\) in the actual strips, so use the bottom cutoff at \(\phi=T^{-1/2}\) and then the successive differences at \(\phi=2^j/\sqrt T\) through the first \(\phi\ge4r\), using just the bottom if it suffices. Use \(R_0=\sqrt T\phi\) for the dyadic parameter. All these signals are bounded. Except in the last transfer group the allowed nonzero entries involve finitely many transfers by boundedness of \(u,v\). The last group uses the full bounded operator minus finite transfers. Smooth angular cutoffs, including in the extensions below, act by the Fourier series argument of strip.md §3. The bound on \(|u-2p_i|\) is automatic also on the supports of those extensions.

### 4.1. Small angles away from resonance

When \(T\ge1/\epsilon\), on a band including possibly the bottom with
\[
                     R_0\le (D_0/\epsilon)^{1/2}/32
\]
we put the entire band integral in \(Y_{2i}\). Its norm in square sum is at most
\[
          16(1+\epsilon T)\nu_i\sqrt\phi/D_0
                       \le32 T^{3/4}\nu_i(\epsilon/D_0)^{3/4}.     \tag{D12}
\]
Indeed \(D_0>\epsilon\) here. The free detuning is \(\Delta=v-d(p')-d(p)\). Taylor expansion about \(u/2\) using evenness and \(|d''|\le2\) on the input range gives
\[
        |d(p')+d(p)-2d(u/2)|\le2\phi^2\le D_0/2
\]
since \(|p+p'|\le 2\phi\). Thus \(|\Delta|\ge D_0/2\). Divide the band matrix \(X\) entrywise by \(\Delta\) to get \(Z\), with \(\|Z\|_2\le2\sqrt{2\phi}\nu_i/D_0\) by the transverse length per transfer. Then \(H_+Z-ZH_-=X-\epsilon B_{++}Z-\epsilon ZB_{--}\). Differentiating the conjugated \(Z\) gives the endpoint cost \(2\|Z\|_2\) plus \(2\epsilon T\|Z\|_2\). One may first take finitely many transfers in \(X\) and then pass to the square-norm limit by (U1) since the generators are fixed. The last bound in (D12) follows from \(T^{-1}\le\epsilon\). Within these bands the first bound increases geometrically in \(\sqrt{R_0}\), so summing costs at most four times the stated last bound. On the bottom band whenever this argument is unused, put the whole integral in \(Y_{2i}\) by the direct estimate \(T\sqrt{2\phi}\nu_i\).

### 4.2. Narrower extensions at larger angles

For each nonbottom band still to be treated, \(R_0\ge2,\ \phi\le8r\), use the windows of strip.md §3 with
\[
                  h=2^{-24}\phi R_0^{-1/2} .                     \tag{D13}
\]
Keep this \(h\) throughout time subdivision at this band. It is smaller than the width used in (U6). With the same random grid shift \(\theta\) for all centers, keep extension centers \(\alpha=jh+\theta\) satisfying \(|\alpha-\sigma p_i|\le2r+h\), for sign \(\sigma\) at center \(i\). For each sign these lists are disjoint as \(5r>4r+2h\). All centers have \(|\alpha|\le.4\). Let \(J_{\sigma i}\) be the corresponding isometries to the extension spaces using the windows \(\chi_\alpha\). The isometry property holds since all window supports intersecting the interval are included. Denote the direct sums (U6) by \(\mathcal H_{\sigma i}\).

For the maps \(X_i\) of strip.md §6 between these extended copies use the band and transfer group just chosen. The actual signal of the band is \(J_{+i}^*X_iJ_{-i}\). Even on the extended supports, \(|u-2p_i|\le4r+4h\le8r\). Define \(\mathcal Y_i(S)\) as in (U16) between the two extended evolutions. For any \(S>0\),
\[
           \|\mathcal Y_i(S)\|_2
                \le2^{16}\nu_i\min(S\sqrt\phi,\sqrt{S/h}).        \tag{D14}
\]
In fact the bound (U15) becomes \(2^{16}\phi\nu_i^2\) for the sum of the squared norm and \(h^2\) times the squared derivative norm. The band has the same derivative bound, and we used only \(h\le\phi\) for it. The row of copy pairs at any two arguments uses at most two nonzero windows per side. The absolute slope estimate \(\ge\phi/4\) and (U18) use only \(h\le2^{-24}\phi\). Thus the second squared bound follows by multiplying the new (U15) by \(8\pi S/(\phi h)\) as there. The first follows by direct integration.


## 5. Joint control of the errors (proved)

For either sign and \(0<S\le T\), the comparison of the two evolutions satisfies
\[
 \begin{split}
 \left(\mathbb E\sum_i
       \|e^{-iS\mathcal H_{\sigma i}}J_{\sigma i}
                  -J_{\sigma i}e^{-iS H_\sigma}\|_2^2\right)^{1/2}
   \le 2^{40}\epsilon\,l_T
             \left(S^{3/4}+\sqrt{S/h}+h S\right).                 \tag{D15}
 \end{split}
\]
On the left \(H_\sigma\) acts on the strip of the index \(i\). Crucially, the sum of **squares** is over every center at once.

### 5.1. Comparison with exponentials

We specify changes to the proofs of (U9)–(U14) in strip.md. For the extension copies, the per-period estimates apply to the whole list at once. In (U8) for each sign and each \(\alpha\) there is at most one copy. The estimates (U7),(U10),(U11) are unchanged since \(h\) is smaller. In particular for the commutator bound (U9), compute over the full range \(|\alpha|\le.4\) before restricting the nonnegative traces to the selected copies.

For the actual strips of a fixed sign, take the auxiliary full-line integrals in (U10) as before. The sum of the trace norms of disjoint diagonal compressions of one commutator is at most its trace norm. This follows by testing against the direct sum of contractions in the trace duality of (U1). For the boundary terms with groups \(Q,R\) as in (U11), at any transverse momentum the **sum** of the probabilities of being within \(l=\min(Q,R)\) of a strip endpoint is at most \(20l/r\). Indeed for \(l\le r\) there are at most two centers within \(3r\), and for each the allowed \(b\)-set has length at most \(4l\). For \(l>r\) bound by the total number of centers within \(2r+l\) by spacing. Thus the two factors with inserted boundary neighborhoods in strip.md §4 still have the same bounds on mean squared norms, summed over \(i\), at cost \(1/r\). Apply Cauchy–Schwarz in both \(b\) and \(i\). The dyadic sums there now give
\[
          \mathbb E\sum_i\|[B_I,B_K]\|_1
                          \le2^{46}(S^{3/2}+S/r)
\]
for time intervals inside a common interval of length \(S\ge1\). Here \(B_I,B_K\) have the meaning in (U9), using each respective strip.

Consequently (U12), summed over the strips, holds with right side
\[
        2^{54}\epsilon^2
             \big(S^{3/2}+(S/r)\log_2(2+S)\big).
\]
Indeed in its trace-norm recursion each time level contributes at most a constant times \(\epsilon^2 S/r\) from the new term. At and below unit length the total strip trace is at most one by disjointness. The extension version needs just its original right side. Applying the extension difference to \(J_{\sigma i}\) instead of using per-period trace obeys this same bound, since the input lies within one period of each selected copy.

### 5.2. Difference of the free integrals

For (U14) with \(S\ge1\), transfers \(|u|>h\) use the integrated detuning bound \(8S/|u|\) with the same constants as there. On the strip side we only sum over disjoint transverse sets. On the extension side the bound by per-period integrals is again for a sublist of the full translated grid. Thus the squared cost remains at most \(2^{18} S/h\). For \(|u|\le h\), the inside-to-inside estimate with squared amplitude difference at most \(256(h^2+u^2/h^2)\) holds at most once at any input \(p\) since the strips are disjoint. For exits the sum of probabilities is \(\le20|u|/r\) by §5.1, and the detuning is still given by the exact dispersion \(d\) on both window points. This gives \(160 S/r\) for those terms after integration. For \(S<1\) the crude bound in (U14) uses \(\sum_i\|J_{\sigma i}\|_2^2\le1\). Together these yield the upper bound
\[
                     2^{30}(S/h+h^2 S^2)
\]
for the sum of the mean squared differences in (U14), since \(h\le r\).

Apply the proof of (U13), before substituting for \(h\), and sum in squares as just justified. For \(T<1/\epsilon\) one can use \(\log_2(2+S)\le2\ell\) in the error from §5.1. For \(T\ge1/\epsilon\),
\[
     h/r \le 2^{-24}\sqrt{8}\,(r\sqrt T)^{-1/2}
              \le 2^{-22}T^{-3/16},
\]
since \(r\ge\epsilon^{1/8}\ge T^{-1/8}\). Hence \((h/r)\log_2(2+S)\le 1\). This proves (D15).

### 5.3. Summing the time subdivisions

Let \(Y_{\phi,i}(S)\) use the actual strip evolution for the selected band and group. Split this band at time \(T\) into the compression \(J_{+i}^*\mathcal Y_i(T)J_{-i}\) and the remainder
\[
           A_i(T)=Y_{\phi,i}(T)-J_{+i}^*\mathcal Y_i(T)J_{-i}.
\]
Assign the compression to \(Y_{2i}\). By (D13)–(D14) it costs at most \(2^{28}\nu_i T^{3/4}R_0^{-1/4}\) in square norm. Assign \(A_i(T)\) to \(Y_{1i}\). We have
\[
   \left(\sum_{i:\nu_i>0}
     \left(\frac{\mathbb E\|A_i(T)\|_1}{\nu_i}\right)^2\right)^{1/2}
                  \le 2^{100}\epsilon l_T T^{3/2} R_0^{-1/4}.    \tag{D16}
\]
An index with \(\nu_i=0\) contributes zero throughout. In the recursion (U19), on changing the two factors of the compressed integral, use (D14) and (D15). After the division by \(\nu_i\), take the Euclidean norm in \(i\), using the triangle inequality across levels. As in (U19) there is no terminal error, since the factor change at short times costs \(O(\epsilon S^2\|X_i\|_2)\), with \(\|X_i\|_2\le\sqrt{2\phi}\nu_i\) and finitely many \(i\). This proves that the left side of (D16) is bounded by \(2^{60}\epsilon l_T\) times
\[
    \sum_{S=T,\,T/2,\ldots}\frac{T}{S}
        \big(S^{3/4}+\sqrt{S/h}+hS\big)
                                    \min(S\sqrt\phi,\sqrt{S/h}).
\]
Use the second choice of the minimum for the first and third terms to get \(8T^{5/4}/\sqrt h+4T^{3/2}\sqrt h\). For the middle term use the first choice at \(S\le1/(\phi h)\), costing at most \(4T/h\) by geometric summation. The other levels of that term cost at most \(T(1+\log_2(1+T\phi h))/h\). Divide by \(T^{3/2}\) and use \(h\sqrt T=2^{-24}R_0^{1/2},\ \phi\le1\), and \(\log_2(1+R_0^{3/2})\le16 R_0^{1/4}\) for \(R_0\ge1\). The result is at most \(2^{36}R_0^{-1/4}\), proving (D16).

### 5.4. Completion of (D11)

For \(T<1/\epsilon\) just sum over the bands since \(\sum_{j\ge1}2^{-j/4}<8\), including the separate bottom estimate. For \(T\ge1/\epsilon\), in a group at \(D_0=2^d\epsilon\) the above extension bounds are used only at \(R_0>2^{d/2}/32\). Thus summing \(R_0^{-1/4}\) costs at most \(32\cdot 2^{-d/8}\). Include (D12), and if the direct bottom estimate is used then \(2^{d/2}<32\), so that estimate also fits at this cost. Consequently the square-norm bounds add to at most
\[
            2^{36}T^{3/4}\sum_d 2^{-d/8}\nu_{i,d}.
\]
The sum is at most \(8\sqrt{M_i}\) by Cauchy–Schwarz since
\(\sum_d 2^{-d/8}\nu_{i,d}^2\le 2^{1/8} M_i\). For the trace-norm bounds divided by \(\sqrt{M_i}\), omit zero masses and use \(\nu_{i,d}/\sqrt{M_i}\le2^{(d+1)/16}\) in (D16). The Euclidean norm across \(i\) of the resulting sum is at most
\[
          2^{106}\epsilon T^{3/2}\sum_{d\ge0}2^{-d/16}
                           \le2^{120}\epsilon T^{3/2}.
\]
Taking \(a_i\) to be the normalized bounds gives (D11).


## 6. Summing spectral windows (proved)

Use the windows of strip.md §2, starting at \(t\) and doubling the width through the first width at least 1. In \(K\) the remainder on either side costs at most \(2\epsilon/\sqrt t\le1/32\) together by (D1). For each opposite-sign pair of windows of widths \(a,c\), take \(M=\max(a,c),\ T=1/(4M)\), and apply the inverse of the short conjugation average as in the proof of (U4) to (D11). The reverse order uses the adjoint and the same estimates. This gives a splitting with expected squared full 2-norm and expected full 1-norm bounded, respectively, by
\[
 \begin{split}
    &\frac{4\epsilon^2}{ac}\,4\cdot 2\min(a,c)\,
                   2^{120}T^{-1/2} m_i^2
                    \le 2^{126} \epsilon^2 m_i^2/\sqrt M ,\\
    &\frac{2\epsilon}{\sqrt{ac}}\,2\cdot 2\sqrt{ac}\,
             2^{120}\epsilon T^{1/2}m_i l_T a_i
                    \le 2^{124} \epsilon^2 m_i l_T a_i/\sqrt M .
 \end{split}
\]
These use (U2) on the two different intervals, which only needs the common \(z\) translation of each signed generator. As in (U4), sum in squares over orthogonal rectangular blocks for the first piece and by the triangle inequality for the second. Cut their right singular spaces at \(1/32\) separately. Thus the sum of these two bounds per pair, multiplied by \(2^{10}\), suffices for an upper bound on \(n_i\).

For \(T\ge1/\epsilon\) use the sum of \(1/\sqrt M\) over ordered windows and sign choices, at most \(64/\sqrt t\) by strip.md §2. For the terms with \(a_i\) varying with the windows, the same bound holds on the Euclidean norm of the sum of the vectors \((a_i/\sqrt M)_i\). This gives the first term of (D6) with some \(\rho_i\) as there. For \(T<1/\epsilon\) we have \(1/\sqrt M\le2/\sqrt\epsilon,\ m_i=1,\ l_T=\sqrt\ell\). At most \(2(4\ell)^2\) pairs occur since \(t>\epsilon^2\). Bounding \(a_i\) by 1 gives the second term of (D6). This finishes the proof of Theorem D.

## 7. Checks and limitations

**Numerical.** [directional.py](scripts/directional.py) tests the two rank exclusions, shifted-strip synthesis, free comparison after translating a narrow window, detuning, time integration by parts, the sums at the smaller extension width, and the mass and exponent calculations ([output](output/directional.txt)). The comparisons used unchanged from strip.md are also tested by the scripts in its §8.

**Open.** The weight in (D2) uses radial scale \(\epsilon\). We have no necessity here for scale \(\epsilon^{4/3}\) at every direction, or for a pointwise lower bound on a limiting angular density. A count of Fourier transfers in this region by itself is insufficient to verify a gap in our lower proof. One has to control the coupled angular matrices and the other chords.

## 8. A stronger estimate on arbitrary families of arcs (proved)

The following improvement controls variable lengths in the same sum, removes a logarithm in the boundary estimate and gives the reciprocal inequality on smaller scales. The new step is to weight the selected vectors more heavily at high energies than in (D7). We can afford to do this because the spectral rectangles in §6 have a summable power of their larger width.

Use the gap normalization of §1. For any interval \(I\subset[-.30,.30]\) put
\[
     m(I)=\sum_{q:\ u/2\in I}|V_q|^2(\epsilon/D(q))^{1/8}.
\]
For this statement allow the entire contrast range \(0<\delta\le1/2\) and any \(0<\lambda_*\le1\) with \(w\ge\lambda_*\epsilon^{4/3}\).

**Theorem D′.** Take any finite family of closed intervals \(I_i=[p_i-R_i,p_i+R_i]\) with disjoint interiors, \(|p_i|\le1/4\) and \(0<R_i\le.04\). They can be split into two lists \(G,B\) such that \(m(I_i)>0\) on \(G\) and
\[
              \sum_{i\in G}\frac{R_i^2}{m(I_i)}
                       \le2^{600}\lambda_*^{-3},\qquad
              \sum_{i\in B}R_i^2
                       \le2^{180}\lambda_*^{-2}\epsilon^{1/3}.
                                                                    \tag{D17}
\]
In particular if all \(R_i>2^{90}\epsilon^{1/6}/\lambda_*\), the first bound holds for the whole family. For a single arc this gives mass at least \(2^{-600}\lambda_*^3 R_i^2\). In contrast with (F1) of [arcs.md](arcs.md), on these scales it applies even to a worst direction. For smaller widths it gives a bound simultaneous over scales, as follows.

For \(0<R\le.04,\ b_0>0\), the set of \(x\in[-1/4,1/4]\) where
\[
    m([x-R',x+R'])\le b_0 R'
                    \quad\text{for some }R\le R'\le .04
\]
has outer length at most
\[
            2^{604}\lambda_*^{-3} b_0+
                         2^{184}\lambda_*^{-2}\epsilon^{1/3}/R .   \tag{D18}
\]
Indeed select from the witnessing intervals one of radius at least half the current supremum and remove it and all intervals it meets. Repeat until exhausted. This terminates since selected interiors are disjoint and radii are bounded below. Enlarging the chosen intervals by factor five covers all the centers. In (D17) the chosen radii in \(G\) sum to at most \(2^{600}\lambda_*^{-3} b_0\) by their defining property, and those in \(B\) sum to at most \(2^{180}\lambda_*^{-2}\epsilon^{1/3}/R\). This proves (D18).

### 8.1. Stronger weight on the selected vectors

If \(2^{180}\lambda_*^{-2}\epsilon^{1/3}\ge 1\) put all intervals in \(B\), using \(\sum R_i\le 1\). Henceforth assume the strict reverse inequality. Then with \(t\) as in §2 we have
\[
       \epsilon<2^{-540},\qquad 2^{76}\epsilon^{3/2}<t<\epsilon .
\]
Put \(r_i=R_i/4\). We may also put all intervals with \(r_i<\epsilon^{1/3}\) in \(B\) at cost at most \(4\epsilon^{1/3}\) in the sum of their \(R_i^2\). Use §§2–3 on each remaining interval with \(r=r_i\), with its own \(b\) uniform on \([r_i,2r_i]\). The arguments for (D7)–(D10) did not need (D1) except for the final contradiction in §2.2.

Write \(\alpha=1/64\) and
\[
    Z=(D_t/t)^\alpha,\qquad K'=ZKZ^{-1}
        =-\epsilon D_t^{-1/2+\alpha} W D_t^{-1/2-\alpha}.
\]
This is a bounded compact operator on each fiber by the finite-window property. Let \(n'_i\) denote the same singular count as \(n_i\) for \(K'\). Put in \(B\) any index with \(n_i+n'_i<r_i t\). We now show that these indices satisfy the second bound in (D17).

Retain (U5) using \(K\) and intersect the range of \(\mathcal P\) with the condition that \(Z D_t^{1/2}y\) avoid the right singular space of \(K'\) above \(1/8\). This costs the second singular count. The product \(Z D_t^{1/2}\mathcal P\) is bounded on every fiber since \(1/2+\alpha<1\). The projection \(\mathcal Q'\) on the intersection satisfies
\[
   \mathbb E\mathcal T(\mathcal Q')\ge 8r_i t-n_i-n'_i,\qquad
                  \mathcal Q'\le36t D_t^{-1}Z^{-2}.               \tag{D19}
\]
Indeed in the proof of (D7), applying \(Z\) to the weighted equation changes the first two costs to at most \(4\sqrt t,\sqrt t\) since \(Z D_t^{-1/2}\) still has norm at most \(1/\sqrt t\). The last cost is now \(\le\|Z D_t^{1/2}y\|/8\) by construction.

In the notation for the discrepancy of §2.2 we have
\[
         \sum_i r_i\,\mathbb E
             \|C_i D_t^{-1/2} Z^{-1}\|_{\mathcal T,2}^2
                                         \le2^{50}\epsilon .     \tag{D20}
\]
Here and below the operators on an individual space use its own intervals, even when indices are suppressed. To check (D20), first use §3 to get
\[
        \sum_i r_i\,\mathbb E\|C_{\sigma i} P^\sigma_s\|_{\mathcal T,2}^2
                                  \le 2^{34}s\epsilon
                                      \quad (0<s\le2).
\]
In the broad estimate for a fixed active input the possible interval index is unique by disjointness, so multiplying (D10) and its variant for \(C'_\sigma\) by \(r_i\) and summing gives the same bounds with \(1/r\) omitted. Inactive and large axial inputs also belong to at most one possible interval of their sign. All steps after unfolding are nonnegative. In the narrow estimate sum §3.2 with the same weights, using \(\sum_i r_i |D_{\sigma i}|\le1\). This proves the last display. The tail of \(D_t^{-1}Z^{-2}\) past the list in §3.2 costs at most the original whole-map bound summed with weights \(r_i\), with \(\sum_i r_i\le1\). At \(s=2^j t\) the projection bound \(2P^\sigma_s/s\) there can be multiplied by \(2^{2\alpha}2^{-2j\alpha}\). The sum of \(2^{-2j\alpha}\) is less than 64, proving (D20).

For each index under consideration in \(B\), the residual lower bound on \(\mathcal P\) in §2.2 gives
\[
          7 r_i t^3
              \le36t\epsilon^2\mathbb E
                         \|C_i D_t^{-1/2} Z^{-1}\|_{\mathcal T,2}^2
\]
by (D19). Multiply by \(r_i\), sum and apply (D20). This costs at most \(2^{90}\lambda_*^{-2}\epsilon^{1/3}\) in the sum of \(R_i^2\), proving the desired bound on \(B\) including the shortest intervals already set aside.


### 8.2. Joint propagation on unequal intervals

For all remaining indices put \(M_i=m(I_i)\). Then \(\sum_i M_i\le2\) since a transfer can be at an endpoint shared by two intervals. Apply (D11) with
\[
 m_i=\sqrt{M_i} \quad(T\ge1/\epsilon),\qquad
 m_i=\epsilon^{-1/16}\sqrt{M_i}\quad(T<1/\epsilon).
\]
The shorter-time choice bounds the root squared mass on \(|u-2p_i|\le8r_i\) by \(D(q)\le1\). Thus the direct short-time bound and the full one-group estimates still apply. We detail why the joint estimates used in (D11) hold at the new resolutions.

* At one nonbottom band include just the indices requiring this band, so \(\phi\le8r_i\) for each of them and \(r_0=\max(\epsilon^{1/3},\phi/8)\) is a common lower bound. At any given scale the copies around \(\sigma p_i\) for different indices are still disjoint in their lists of centers since \(|p_i-p_j|\ge4(r_i+r_j)\). Also \(h\le2^{-24}\phi\) and \(4r_i+4h\le8r_i\). Bands terminate separately, each when \(\phi\ge4r_i\).
* In §5.1 the sum of endpoint probabilities is at most \(2l/r_0\). Indeed the two possible endpoint ranges for each interval have density \(1/r_i\) in each range. For one sign all these ranges over all indices have disjoint interiors. Integrate their total density on a neighborhood of length \(2l\). Thus §§5.1–5.2 apply with \(r_0\) in the joint error bound. For \(T\ge1/\epsilon\), \(r_0\ge T^{-1/3}\), giving \(h/r_0\le2^{-22}T^{-1/12}\), enough again to absorb \(\log_2(2+S)\) there for \(S\le T\). For \(T<1/\epsilon\) keep \(l_T=\sqrt\ell\).
* The dyadic sums in §§5.3–5.4 use the Euclidean norm over \(i\) at fixed band and group. Absent indices contribute zeros, and the remaining numerical series are unchanged. In particular zero \(M_i\) gives a zero strip interaction. Otherwise the transfer restriction in the definition of \(M_i\) is precisely the one in §4 with \(r_i\).

These facts prove the required (D11).

### 8.3. Summing both singular counts

Use the spectral rectangles of §6 for \(K,K'\). The tail past the list for either operator has norm at most
\[
                        2\epsilon t^{-1/2-\alpha}<1/32
\]
by the present bounds on \(\epsilon,t\). For each rectangle \(M=2^j t\), changing to the weights in \(K'\) costs at most \((2M/t)^\alpha\) in norm by multiplication by \(Z\) on the left and \(Z^{-1}\) on the right. Thus in the bounds of §6 for both costs we can use \((2M/t)^{2\alpha}\). For \(T<1/\epsilon\), the additional factor compared with using \(m_i=\sqrt{M_i},\ l_T=1\) is at most \(\epsilon^{-1/8}\sqrt{\ell}\) in either estimate.

For clarity, after extracting \(1/\sqrt t\), a bound for the resulting sum of factors over the rectangles is
\[
  4\sum_{j\ge0}(2j+1)2^{-15j/32}
     \left(1+\epsilon^{-1/8}\sqrt\ell\,
                         {\bf1}_{2^j t>\epsilon/4}\right)\le 2^{40}.
\]
Indeed the full unweighted series with factor four is below 128, and the tail with \(2^j t>\epsilon/4\) before its extra factor is at most \(2^{12}\ell (t/\epsilon)^{15/32}\) by geometry and \(t>\epsilon^2\). Since \(t/\epsilon\le\epsilon^{1/3}\), use \(\ell^{3/2}\epsilon^{1/32}\le2^{20}\), by elementary differentiation. As in §6, for the trace costs sum the vectors with coordinates \(a_i\) in Euclidean norm. Including the two cutoffs for each count as in that section we obtain
\[
       n_i+n'_i\le2^{224}\frac{\epsilon^2}{\sqrt t}
                   (M_i+\rho_i\sqrt{M_i}),\qquad
                    \rho_i\ge0,\quad\sum_i\rho_i^2\le1 .
\]
Take \(G\) to be the indices outside \(B\). For those indices the left side is at least \(r_i t\), so \(M_i>0\). Divide by \(t\sqrt{M_i}\), use \(\epsilon^2/t^{3/2}=2^{21}\lambda_*^{-3/2}\) and \(R_i=4r_i\), then square and sum as for (D2). This proves (D17).

**Numerical.** [variable.py](scripts/variable.py) checks the stronger projection order and rank inequalities with nondiagonal matrices, covering and overlap inequalities with unequal intervals and all the new power sums ([output](output/variable.txt)). No shift or spacing assumption is made on the reciprocal lattice. The weight in (D17) still allows detunings larger than \(\epsilon\).

