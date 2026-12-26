# Estimating the corrected residual

**Proved.** We prove (7) of [sharp.md](sharp.md). We use the notation, sizes and convention on negligible terms in that file, and estimates (G1)–(G16) of [gauge.md](gauge.md). We give the estimates on the adjoint of (7). For this purpose a bound on a product by the product of sizes works in either direction, since each factor has the same size as its adjoint and we will apply the dimension argument after taking adjoints.

We will repeatedly use
\[
             \|X\|_{\rm hs}=\|X\|_{2,\tau}/\sqrt s,\qquad
             \|X\|_{\rm tr}=\|X\|_{1,\tau}/s .
\]
Both are sizes in the sense of [sharp.md](sharp.md). In particular \(\|XY\|_{\rm tr}\le\|X\|_{\rm hs}\|Y\|_{\rm hs}\). The other available size is operator norm. We retain the dyadic scale and weight conventions of that file, \(W=H^\alpha,\ w=\sigma W,\ H\le R<U,\ b=1/2+\eta_c\). The factor
\[
                   (H/R)^{\theta_c}
\]
is implicit in all the following estimates of residuals. We put it back when checking summability.

## 1. Expansion of the residual (proved)

Use \(D_x=-\mathrm i\nabla\) as in [gauge.md](gauge.md). We must estimate
\[
         R^{-b} \mathcal W^{-1} T^* Z'\Pi_R^w/s,
                 \qquad Z'=\mathscr H T'-T'A^w .                 \tag{I1}
\]
In a component indexed by \(n\), suppress \(n\) in \(F=\nabla\psi,\ a,\ u=a e^{\mathrm i\psi},\ u^0=e^{\mathrm i\psi^0}\) and write \(P=P_n^w\). Denote by \(B_r,C_r\) the multipliers of (G5), using the same notation for functions and multiplication where clear. On input \(f_n\) put \(z=P(\overline{u^0}f_n)\). The output of this component of \(Z'\) is
\[
 \begin{split}
   & u[B_r,P](\overline{u^0} f_n)
        +u(C_r+V_{\rm long})z\\
   &\quad+u\left( |D_x-n|^2z+2 F\cdot(D_x-n)z
                                + (D_x\cdot F)z+ |F|^2z\right)\\
   &\quad+ e^{\mathrm i\psi}\left\{
           2(D_x a)\cdot(D_x-n)z+
          \big(2 n\cdot D_x a-\Delta a+2(D_x a)\cdot F\big)z\right\}.
 \end{split}                                                     \tag{I2}
\]
Indeed \(\overline{u^0} A_n^w u^0=2n\cdot D_x-2+B_r\) and conjugation of the physical operator by \(e^{\mathrm i\psi}\) replaces \(D_x\) by \(D_x+F\). Use (G5) to combine \(V+2n\cdot F\) and then differentiate the cutoff. The functions in (I2) are smooth except possibly \(V_{\rm long}\), which is bounded. All uses of \(T'\) have the low input restriction on the right.

We give some direct estimates. In a term \(f_n^{\rm mult} C_n\overline{u_n^0}\) in the synthesis, \(C_n\) denoting a width \(w\) cutoff as in §1 of [gauge.md](gauge.md), (G1) gives
\[
 \frac{1}{\sqrt s}
  \left\|\big(M_{f_n^{\rm mult}} C_n M_{\overline{u_n^0}}\big)_n
                                              \Pi_R^w\right\|_{2,\tau}
       \lesssim \sqrt R\, [f^{\rm mult}]_2.                     \tag{I3}
\]
Here \((\cdot)_n\) forms a row of operators. A scalar multiplication could also be immediately to the right of \(C_n\) in this estimate by the translated-base-point form of (G1). These estimates are used before the division by \(s\) in (I1).

* The term \(u|D_x-n|^2z\) has the form \(w^2\) times a corrected synthesis with a general cutoff. Its unmodified part in (I1) is the adjoint of the allowed \(E_{H,R} T\mathcal W^{-1}\), of size at most \(C W^2 R^{-b}\). The other part, by (G11), has size at most \(C\epsilon W^{3/2}R^{-b}\).
* For the terms with one \(D_x-n\) on \(z\), extract \(w\). By (G6), (G7), (I3) the size in (I1) is \(O(\epsilon R^{-\eta_c} W R^{-1/4})\). In particular \([\nabla a]_2\lesssim\epsilon\sigma R^{-1/4}\).
* Write \(F=F^0+F^1\) according to the two phases. For \(D_x\cdot F^0\), the bound \([D_x\cdot F^0]_2\lesssim w\epsilon\sigma\sqrt{W/R}\) follows from the support and (G6). This costs \(O(\epsilon R^{-\eta_c} W^{3/2}R^{-1/2})\).

All of these have the required summability since \(W\le R^\alpha\). We deal with the products of derivatives and the derivatives of the spatial cutoff next. The remaining **linear multipliers** will be \(C_r,\ V_{\rm long},\ D_x\cdot F^1\), and the commutator in the first line.

## 2. Products of derivatives (proved)

Consider the terms in (I2) with \(|F|^2,\ n\cdot D_x a,\ \Delta a,\ (D_x a)\cdot F\). In units of \(s\), expand the scalar factors by layers \(D,E\) of [gauge.md](gauge.md), including \(e^{\mathrm i\psi}\) in each. For two layers take \(D\ge E\), and for a second derivative or one parallel derivative on a single cutoff use \(E=D\). There are \(O(1)\) types of terms per \(D,E\). Denote one such normalized multiplier by \(G\) and put \(P_*=DE\). Thus \(R\le E\le D\lesssim1/s\). We have
\[
     [G]_1\lesssim\epsilon^2 P_*^{-1/4},\qquad
     \|G\|_\infty\lesssim\sqrt{P_*},\qquad
     [G]_2\lesssim\epsilon\sqrt E\,D^{-1/4}.                    \tag{I4}
\]
The supremum here includes all \(n\). In fact each \(F_D/\sigma\) or \(\nabla a_D/\sigma\) factor has mean square norm \(O(\epsilon D^{-1/4})\) and is bounded by \(C\sqrt D\) on the active part of its cutoff. In the case of \(F_D\) the term also contains either \(a_D\) or a derivative of \(a_D\). For single-layer cutoff terms, (G7) gives a bound \(C D\) on a set of mean measure \(O(\epsilon^2 D^{-3/2})\). This proves (I4) by Cauchy–Schwarz and the product rule.

For \(J=U\) in the fine weight (3), the direct estimate from (I3)–(I4) costs
\[
             C\epsilon R^{-\eta_c}\sqrt{\sigma}\sqrt E\,D^{-1/4}.
\]
This satisfies (4) since \(E\le D\lesssim\sigma^{-2}\) and \(\sqrt{\sigma}\sqrt E\,D^{-1/4}=(E/D)^{1/2}(\sigma^2 D)^{1/4}\). For all other \(J\), if \(E<D^{1/4}\) use \(C\epsilon R^{-\eta_c}J^{-\theta}D^{-1/8}\) by the same argument. Also, for \(J>P_*^2\), \(C\epsilon R^{-\eta_c}J^{-\theta}\sqrt{P_*}\) suffices. All satisfy (4).

It remains to take \(E\ge D^{1/4}\), \(J\le P_*^2,\ J<U\). Put \(d=P_*^{.44}\) and \(M=P_*^{.84}\), so \(D\le P_*^{.8}\le M\). Split \(G=G_{\rm lo}+G_{\rm hi}\) by the same smooth cutoff \(\chi(D_x/(\sigma d))\) as for \(B\). We have
\[
          [G_{\rm lo}]_1\lesssim\epsilon^2 P_*^{-1/4},
                \qquad [G_{\rm hi}]_2\lesssim\epsilon P_*^{-.12}.
                                                               \tag{I5}
\]
The first estimate uses the bounded integral norm of the convolution kernel. To verify the second, remove the cutoffs \(a_{D'}\) of layers \(D'>M\) from the product. Only undifferentiated cutoffs are removed. This costs at most
\(C\sqrt{P_*}\epsilon M^{-3/4}\)
in mean square norm by (G7), retaining all active cutoffs for \(D,E\). The resulting function is \(f g\) with \(f=\exp(\mathrm i\sum_{D'>M}\psi_{D'})\) and \(g\) involving just layers \(\le M\). By (G6),
\([\nabla f]_2\lesssim\epsilon\sigma M^{-1/4}\).
For every fixed \(k\ge0\),
\[
          \|g\|_\infty\lesssim\sqrt{P_*},\qquad
          [\nabla^k g]_2\lesssim_k
                    \epsilon\sqrt{P_*}\,(\sigma\sqrt M)^k .
\]
Here \(\nabla^k\) denotes all spatial derivatives of order \(k\). For detail, differentiating a layer cutoff \(j\) times costs \(C_j(\sigma\sqrt{D'})^j\) for \(j\ge1\), summable over layers up to \(M\) at cost \(C'_j(\sigma\sqrt M)^j\). The same bounds for positive order derivatives of the layer phases on active cutoffs follow from (G7). In an expanded derivative every layer retains its cutoff or a derivative of it, so these pointwise estimates always apply to nonzero terms. For the factor saving \(\epsilon\), use a higher derivative of \(F_D\) in mean square, bounded by its frequency support times the first bound in (G6), or a differentiated cutoff at \(D\) in mean square by (G7). This also covers the single parallel derivative of a cutoff, keeping its \(sD\) factor. All other factors use the pointwise estimates. This proves the bounds including when several derivatives occur on the same layer.

Commuting \(f\) through the smooth frequency cutoff on \(g\) costs at most \(C\|g\|_\infty [\nabla f]_2/(\sigma d)\) by its first kernel moment. By Parseval the high frequencies of \(g\) cost at most \(C\epsilon\sqrt{P_*}(\sqrt M/d)^{40}\) using 40 derivatives. Thus the three costs are bounded by \(C\epsilon\sqrt{P_*}\) times
\[
                     M^{-3/4}+M^{-1/4}/d+(\sqrt M/d)^{40}.
\]
This proves (I5). Hence the high term is summable by (I3).

For the low term there are at most \(C d\) choices of fine output \(m\) per \(n\), since \(|m-n|\lesssim d\sigma\) by Fourier supports and \(d\ge W\). Use the trace norm on the product, factoring \(G_{\rm lo}\) into two factors with modulus \(\sqrt{|G_{\rm lo}|}\). For the right factor, a diagonal in \(n\), use (I3), giving squared \(\|\cdot\|_{\rm hs}\) at most \(C R[G_{\rm lo}]_1\). For the left factor, with blocks \(\Pi_{m,J}P_m\) times the first multiplier and the indicated angular restriction, (U5) gives squared \(\|\cdot\|_{\rm hs}\) at most \(C J(d/W)[G_{\rm lo}]_1\), since there are \(O(d)\) choices of \(m\) and \(\sigma/w=1/W\). Including the weights gives
\[
       C\epsilon^2 R^{-\eta_c} J^\eta\sqrt{d/W}\,P_*^{-1/4}
                   \lesssim \epsilon^2 R^{-\eta_c} P_*^{-.028}.
\]
We used \(J\le P_*^2\). This is summable with any positive power, proving (4) for all the derivative products.

## 3. Reduction of the linear terms (proved)

For the fine projection \(\Pi_U\) use a direct bound on the full list before splitting. Each of \(C_r,\ D_x\cdot F^1,\ V_{\rm long},\ B_r\) has cell \(L^2\) norm \(O(\delta)\) at each \(n\). In fact their symbols acting on \(V\) are bounded, since for the divergence \(|q|^2/|n\cdot q|\lesssim1\) on the indicated support. By (I3), including its variant for a multiplier on the input side, the cost including \(U^{-1/2}\) is \(O(\epsilon R^{-\eta_c})\). This covers both terms of the commutator. Henceforth \(J<U\).

### 3.1 Short shifts

Except for \(V_{\rm long}\), the linear terms can be written as sums of
\[
             ( M_{C_I} T'_n\,c_n)_{n\in I,\ I}                 \tag{I6}
\]
on the directional inputs of the \(w\)-mesh. This denotes one synthesis, summing the outputs. The notation \(C_I\) in (I6) is for a scalar polynomial. The \(T'_n\) use the possibly translated cutoffs of §1 of [gauge.md](gauge.md), \(c_n\) are scalars of modulus at most 1, and the \(I\)'s partition the directions into arcs of length comparable to \(p\sigma\). We give the parameters and verify this representation. In all cases \(Q\) describes the support \(\sigma Q/2<|q|<2\sigma Q,\ |q|\le1\). The parameter \(P_0'\) in the following formulas is a positive number, unrelated to the far momentum cutoff.
\[
 \begin{array}{c|c|c|c}
    \text{term}& Q & P_0'&\kappa\\ \hline
    C_r        & Q\gtrsim W &\max(R,Q^2)&1\\
    D_x\cdot F^1 & Q\gtrsim W &D\gtrsim\max(R,Q^2)& Q^2/D\\
    {}[B_r,P] & Q\lesssim W & R & Q/W
 \end{array}
 \qquad p=\min(1/\sigma,\max(W,Q,P_0'/Q)).
                                                               \tag{I7}
\]
For the middle line sum over the phase layers \(D\). In the last line \(Q\) also ranges below 1. The constant mode cancels. Since \(Q\lesssim 1/\sigma\), one always has \(p\gtrsim W,Q,1\) with the convention that this means a lower bound by a fixed positive multiple of each. In this notation we have
\[
 \begin{split}
    \sum_I\|C_I\|_2^2&\lesssim \kappa^2\delta^2,\qquad
    \|C_I\|_\infty\lesssim\kappa\delta,\\
    |n\cdot q|&\lesssim sP_0'\quad
                   (n\in I,\ q\text{ in the support of }C_I).
 \end{split}                                                     \tag{I8}
\]
The series representation may have additional integer indices. In that case the norm bounds have an extra factor decreasing faster than any fixed power of these indices (squared for the squared estimate), while translation parameters grow at most linearly.

Here is a derivation. For \(C_r\) and \(D_x\cdot F^1\), (G5) and the layer decomposition give symbols supported on the specified annulus with \(|n\cdot q|\lesssim sP_0'\). For the divergence the additional symbol, apart from a constant, is \(|q|^2/(n\cdot q)\) on \(|n\cdot q|\asymp sD\), hence the stated factor. For the commutator split \(B_r\) into dyadic annuli as before. For input momentum \(p'\) before the shift \(q\), the commutator factor is
\[
                    P_n^w(p')-P_n^w(p'+q).
\]
It vanishes outside \(|p'-n|\le6w\). In coordinates \(\xi=\mathcal R_n^{-1}(p'-n)/w\) with \(\mathcal R_n\) the rotation taking \((1,0)\) to \(n\), this is the difference of a fixed smooth profile for the mesh at \(\xi\) and \(\xi+\mathcal R_n^{-1}q/w\). The profiles have uniformly bounded derivatives, by the cutoff construction. Expand in a Fourier series in \(\xi\) on a square containing the support in its interior. Multiply the expansion by a fixed smooth cutoff equal to one on the support and zero before the boundary. The resulting input multiplier is an allowed translated cutoff, with translation at most \(C|\ell|/w\) for Fourier index \(\ell\in\mathbb Z^2\). The series coefficients are \(O_k((Q/W)(1+|\ell|)^{-k})\) for all \(k\), by the mean value theorem and integration by parts. The same is true after any fixed number of derivatives in the scaled variables described next. The outside multiplication by \(u_n\) in (I2) commutes with the resulting scalar shift multipliers. At the input we keep the original \(\overline{u_n^0}\). This gives exactly the allowed form for \(T'_n\).

For each line of (I7) now expand the remaining symbol acting on \(\widehat V(q)\) in the angle of \(n\) on \(I\). Use an arc of comparable length, a smooth extension by cutoff equal to 1 on \(I\), and a Fourier series in the angle divided by \(p\sigma\) (a whole circle can also be used for \(p\sigma\) comparable to 1). The exponentials give the \(c_n\). The coefficients times \(\widehat V(q)\) give \(C_I\).

To justify uniform estimates in this step, take axes parallel and perpendicular to the center of \(I\). Use scales \(\min(\sigma Q,sP_0')\) and \(\sigma Q\) respectively for the coordinates of \(q\). Throughout an enlarged arc, the symbol is supported on a fixed multiple of this rectangle, and after division by \(\kappa\) all derivatives in the scaled angle and scaled \(q\) variables are bounded independently of the scales. Indeed \(p\sigma\cdot\sigma Q\lesssim sP_0'\) by (I7), using \(R\ge W^2\). Thus the arguments \(n\cdot q/(sP_0')\) vary with bounded derivatives. For the divergence, the cutoff removing small longitudinal frequencies is constant on the layer if \(D\) is much larger than \(\max(R,Q^2)\), and otherwise its scales are comparable. Derivatives on the annular and other radial cutoffs are bounded since a nonconstant radial cutoff must be at comparable radius. In the commutator difference, scaled derivatives of \(\mathcal R_n^{-1}q/w\) are \(O(Q/W)\), so the gain persists under differentiation. This proves the claimed derivative bounds directly by the product rule. Fourier series coefficients therefore have arbitrarily rapid decrease, including after any fixed number of scaled derivatives in \(q\). Their inverse Fourier kernels have bounded integral norms with the same factors by rescaling and integrating by parts. This proves the supremum estimate in (I8) by periodic convolution. For the squared estimate, a given \(q\) is used for only \(O(1)\) arcs \(I\), since \(|n\cdot q|\lesssim sP_0'\) selects arcs of total length \(O(p\sigma)\) (or the whole circle if \(p\sigma\) is bounded below). Use Parseval. The expansions are thus absolutely convergent with all polynomial translation losses allowed above. We suppress the rapidly summable extra indices.


### 3.2 Inserting a fine partition in (I6)

Insert \(T T^*=I\) between \(M_{C_I}\) and \(T'_n\) for every \(I\), with a separate copy of the fine direct sum for each \(I\). Split the intermediate space into \(\Pi_L,\ 1\le L\le U\). Also partition the labels of this space by the distance of the intermediate fine direction \(l\) from the central unit vector of \(I\). Use \(d=p\) for the part within \(C_1 p\sigma\), and \(d=2^j p,\ j\ge1\), for successive annuli with outer radius \(C_1 d\sigma\), where \(C_1\) is a sufficiently large absolute constant. In component 0 at \(L=U\), use the momentum itself in place of \(l\). This component can be restricted to \(|p_{\rm mom}|\le3\), by the support of \(P_m\) on the left and \(|q|\le1\). Denote the selection in copy \(I\) by \(S_{I,d}\). It commutes with \(\Pi_L\). All contributing \(d\) satisfy \(d\lesssim1/\sigma\).

For each \(J,L,d\) we factor the term in (I1) as \(A_*B_*\), with
\[
 \begin{split}
  A_* &: (v_I)_I\longmapsto
     s^{-1} J^{-\theta}\Pi_J T^*\sum_I M_{C_I} T\Pi_L S_{I,d} v_I,\\
  B_* &: (v_n)_n\longmapsto
     \left(R^{-b} S_{I,d}\Pi_L T^*
             \sum_{n\in I} c_n T'_n\Pi_{n,R}^w v_n\right)_I .
 \end{split}                                                     \tag{I9}
\]
All claims on these factors will use the same sizes as in §1 of [sharp.md](sharp.md).

We have, for all \(L\le U\),
\[
 B_*:\qquad
      \lesssim R^{-\eta_c}L^{-1/2}
       \min\{1,\sqrt{L/R},\ \sqrt L/d\ \text{if }d>p\}.
                                                               \tag{I10}
\]
For \(L>CR\) use (G13). For \(L\le CR\) use bounded operator norm on the unmodified part plus (G11) on the correction. When \(d>p\), (G12) gives the additional choice, valid also for the far momentum projection. Here \(d\gtrsim W\), and \(C_1\) was chosen large enough that the distances in (G12) apply. For \(L=U\) and that last choice, (G12) bounds both pieces separately and their sum. The estimates for copies of the output are justified at the end of [gauge.md](gauge.md). In particular the \(\sqrt L/d\) choice uses the spatial frequency tail of the corrected tests and requires no multiplicity estimate on the copies.

For \(A_*\) we have
\[
 A_*:\qquad
    \lesssim \epsilon\kappa J^\eta\sqrt L
       \begin{cases}
       \displaystyle
       \min\left(\sqrt{\frac{d}{\max(J,L)}},\
              \frac{1+\log(2+d)}{\sqrt Q}\right),
                                & d=p,\ L<U,\\
       \displaystyle\sqrt{\frac{d}{\max(J,L)}},&\text{otherwise}.
       \end{cases}                                               \tag{I11}
\]
For the first choice inside the minimum and the second line we only use (U5). Indeed each block between \(m,l\) in copy \(I\) can use just the portion of \(C_I\) with \(|q-(m-l)|\le8\sigma\). For fixed \(q,I\) there are \(O(d)\) choices of \(l\), and \(O(1)\) choices of \(m\) for each. On a block with polynomial \(f\), the squared Hilbert–Schmidt norm without weights is at most
\(C \sigma s\min(J,L)\|f\|_2^2\)
by applying (U5) at the smaller scale and using operator norm on the other side. For \(L=U\) apply this at \(J\) alone, including for component 0 where \(O(d)\) choices of \(m\) are possible since the intermediate momentum must be within \(C_1 d\sigma\) of the center of \(I\). Use Parseval in (I8), sum the squared estimates, multiply by \(J^{-2\theta}/s^3\) for the normalized squared norm and use \(\delta^2=\epsilon^2\sigma^3\). This proves the asserted choices.

We give the proof of the improved choice in (I11) and the counting estimate for long shifts in §4 below. First we finish the summations for the short shifts.

### 3.3 Dyadic summation for (I9)

In the following comparisons, multiplicities bounded by any fixed power of \(1+\log(2+R+Q+Q^{-1}+D+d)\) are harmless when the corresponding indices have strict geometric decay. We give the power estimates explicitly to check (4).

* For \(d>p,\ L\le U\), combine (I10) and the basic bound in (I11). After removing \(\epsilon\kappa R^{-\eta_c}\) the cost is at most a constant times
\[
      J^\eta\min\{ d^{-1/2}, \sqrt{d/\max(J,L)}\}
          \le d^{-.2}\max(J,L)^{-.09}.
                                                               \tag{I12}
\]
For the first choice use \(\sqrt L/d\) in (I10). For the last inequality split at \(\max(J,L)=d^2\). We have \(d\gtrsim Q,1\), so summation over \(d\) gives a negative power of \(Q\) at \(Q\ge1\). At \(Q<1\) the commutator factor \(Q/W\) gives convergence. At fixed \(Q\) the \(D\) weights \(Q^2/D\), starting at \(D\gtrsim\max(R,Q^2)\), sum with any positive power. The same is true of \(R^{-\eta_c}\) and the omitted \((H/R)^{\theta_c}\).
* For \(d=p,\ L=U\), the basic bound in (I11) and (I10) give \(C\epsilon\kappa R^{-\eta_c} J^\eta\sqrt{p\sigma}\). There is also an operator norm bound on \(A_*\) by Cauchy–Schwarz over \(O(1/(p\sigma))\) copies and (I8), namely \(C\kappa\delta s^{-1} J^{-\theta}/\sqrt{p\sigma}\). Thus the product can instead be estimated by \(C\epsilon\kappa R^{-\eta_c}J^{-\theta}/\sqrt{p\sigma}\). The smaller of the two estimates is bounded by
\[
             C\epsilon\kappa R^{-\eta_c}
                         (p\sigma)^{1/3} J^{-.05},               \tag{I13}
\]
using the powers \(5/6,1/6\) in the geometric mean. This choice uses the bounds to select the estimate, without interpolating any operator spaces. To see summability in \(Q\), first consider \(C_r\), where
\(p\sigma\lesssim\min(1,\sigma Q+\sigma R/Q)\).
The two terms give geometric sums for \(W\lesssim Q\lesssim1/\sigma\) since \(\sigma R\lesssim1\). For the divergence use
\[
    p\sigma\lesssim\min(1,\sigma Q+\sigma D/Q)
               \lesssim (\sigma Q)(D/Q^2),\qquad \kappa=Q^2/D,
\]
so the extra weight for the \(D\) sum is \((Q^2/D)^{2/3}\). The commutator has the summable factor \(Q/W\) for \(Q\lesssim W\).
* For \(d=p,\ L<U\) the product cost is at most
\[
       C\epsilon\kappa R^{-\eta_c}
       (1+\log(2+p))\,J^\eta
          \min\left(\frac1{\sqrt Q},\sqrt{\frac p{\max(J,L)}}\right).
                                                               \tag{I14}
\]
Put \(M_0=\max(1,pQ)\). For \(\max(J,L)\le M_0\) bound the last two factors beginning with \(J^\eta\) by \(M_0^\eta/\sqrt Q\), with \(O((1+\log M_0)^2)\) pairs. Above this threshold the same bound has the additional factor \((M_0/\max(J,L))^{1/2-\eta}\). Thus it suffices to sum \(\kappa R^{-\eta_c}(1+P_0')^\eta/\sqrt Q\) with logarithmic losses, since \(pQ\lesssim P_0'\) by (I7). The commutator gives at most \(C R^\lambda W^{-1/2}\) after summing in \(Q\) without logs. For the other two lines of (I7), if \(D\) occurs, first sum \(Q^2 D^{-1+\eta}\) from a fixed multiple of \(\max(R,Q^2)\), which is bounded by \(C\max(R,Q^2)^\eta\). The resulting bound summed in \(Q\gtrsim W\) is at most
\(C R^\lambda W^{-1/2+2\eta}\).
More explicitly the \(Q\) summand for \(C_r\) is bounded by this last expression times \(C(Q/W)^{-1/2+2\eta}\), and for the commutator by \(C R^\lambda W^{-1/2}(Q/W)^{1/2}\). The \(D\) terms also have geometric decay in \(D/\max(R,Q^2)\). Finally
\[
       (H/R)^{\theta_c} R^\lambda W^{-1/2+2\eta}
        =(H/R)^\theta H^{\lambda-\alpha(1/2-2\eta)}
\]
has strictly negative \(H\) exponent. These strict geometric estimates justify all the indicated logarithmic losses also after raising the original costs to any fixed positive power.

This proves the required summability for (I6) subject to the improved choice in (I11).

## 4. Two estimates for fine directions (proved)

Both estimates below exploit that on a fixed pair of actual energy bands of scales \(J,L<U\), inserting the transport evolutions into a time average at frequency scale \(\gtrsim s\max(J,L)\) preserves the corresponding block. This applies to either sums or differences of the two actual energies. Precisely, take a Schwartz function \(v\) with
\(\int v(t)e^{itx}dt=1\) for \(|x|\le1/10\), zero for \(|x|\ge1/2\). For \(\Omega\ge 40 s\max(J,L)\), insert
\[
        \int \Omega v(\Omega t)e^{it A_m} F e^{\pm it A_l}\,dt
                                                               \tag{I15}
\]
in place of \(F\) between \(\Pi_{m,J},\Pi_{l,L}\). This is exact by the spectral representation as in (U16) of [universal.md](universal.md). The \(F\) used here are products of cutoffs and polynomials, finite rank on the fibers before the projections.

We detail an estimate for moving the phases in (I15). Suppose a list has blocks \(P_m M_{f_{ml}}P_l\), possibly with copies of the input \(l\) as in (I9), with a separate polynomial per copy. In writing sums over entries, include all copies. For one of the signs suppose \(m\) and \(\mp l\) are at distance \(\lesssim a\), \(a\ge\sigma\), where the upper sign corresponds to \(-l\). Group the \(m\)'s into arcs of length comparable to \(a\), and the \(\mp l\)'s likewise. Each such arc has \(O(1)\) partner arcs. Suppose also each \(l\) appears in only \(O(1)\) copies. For each pair of arcs use a unit vector \(e\) at distance \(O(a)\) from both arcs. These enlarged arcs can be used with bounded overlap. Arcs of a smaller fixed multiple of \(a\) are allowed, including when \(a\asymp1\).

Write \(S_r=\mathcal S_{2tr}\) as in [gauge.md](gauge.md) and use the two phase conventions of (U4), dropping the common \(t\) argument. Apart from the constant exponential the middle expression is
\[
       S_m M_{\beta_m} P_m M_{f_{ml}} P_l
             M_{\beta_{\mp l}^{\,\pm1}} S_{\pm l}.
\]
For the plus sign this uses \(\exp(\mathrm i\phi_l(t))=\beta_{-l}(t)\). Replace the inside by
\[
                 P_m M_{\beta_e} M_{f_{ml}}
                                    M_{\beta_e^{\,\pm1}} P_l .
                                                               \tag{I16}
\]
With outside projections in place, the price of replacement, in **unnormalized** integrated trace norm, is at most
\[
 C\left(s(J+L)\delta^2
        (|t|/\sigma+\sigma t^2+a^2\sigma|t|^3)\right)^{1/2}
    \left(s(J+L)\sigma\sum_{m,l}\|f_{ml}\|_2^2\right)^{1/2}.
\]
In fact in the product of these square roots one can replace \(s(J+L)\) after taking the roots by \(s\sqrt{JL}\), up to an absolute factor. We use this **stronger** bound. To verify it, first change only the left phase and its position. Factor out the block diagonal matrix with entries
\(\Pi_{m,J} S_m (M_{\beta_m}P_m-P_m M_{\beta_e})\)
for each pair of arcs. Its summed squared Hilbert–Schmidt norm is bounded by
\[
      C sJ\delta^2(|t|/\sigma+\sigma t^2+a^2\sigma|t|^3).
\]
This follows exactly from (U6), the first line of (U8), and the angular derivative bound there by Cauchy–Schwarz on the enlarged arcs, as in (U17)–(U19). A point of the enlarged arc can be used instead of an averaged phase. The remaining matrix of right factors with the multiplications by \(f_{ml}\) has summed squared Hilbert–Schmidt norm bounded by \(C sL \sigma\sum_{m,l}\|f_{ml}\|_2^2\), by (U5) or (G1). Use the trace norm inequality and sum over arc pairs by Cauchy–Schwarz. When changing the other side the roles of \(sJ,sL\) are interchanged. There are only boundedly many copies per direction, and the multiplications by the reference phases have modulus one. This proves the bound
\[
            C s\sqrt{JL}\,\delta
             \left[(|t|/\sigma+\sigma t^2+a^2\sigma|t|^3)
                              \sigma\sum_{m,l}\|f_{ml}\|_2^2\right]^{1/2}.
                                                               \tag{I17}
\]
The factorization by a full row or column in a pair of arcs is important. No multiplier needs to be applied entry by entry to a matrix already estimated in trace norm.

### 4.1 Short shifts, improved bound in (I11)

Assume \(d=p,\ L<U\). Each intermediate direction \(l\) now appears in \(O(1)\) copies \(I\) since the arcs are of length comparable to \(p\sigma\). In (I9) restrict \(C_I\) at the pair \(m,l\) to shifts with \(|q-(m-l)|\le8\sigma\) as before. Put
\[
    \omega_m(q)=2m\cdot q-|q|^2,\qquad
    E=\max(1,J,L,Q).
\]
For all such entries \(|\omega_m(q)|\lesssim s p Q\). In fact \(m\) is within \(O(p\sigma)\) of \(I\), so this follows from (I8) and (I7) when \(p<1/\sigma\), and for the capped value simply use \(|q|\le 1\). Split the polynomial in each block by
\[
    |\omega_m|<10^4s E,\qquad
    sD'\le|\omega_m|<2sD',\qquad D'=10^4 E\cdot2^j,\ j\ge0 .
\]
There are \(O(1+\log(2+p))\) nonempty lists. Within a copy a given \(q\) occurs for only \(O(E/Q)\) pairs on the central list, and \(O(D'/Q)\) on the others. Indeed \(|q|\le1\), so the centers of the cosine intervals in the count are at most \(1/2\) in modulus. The arcs selected for \(m\) have length \(O(sD'/|q|)\), including when this exceeds one, and \(O(1)\) choices of \(l\) remain given \(m\). This is the count of §5.2 of [universal.md](universal.md).

For the central list, if \(E\lesssim\max(J,L)\) apply (U5) on the smaller scale as for (I11), but with \(E/Q\) in place of \(d\). This gives the improved bound. Otherwise \(E=Q\) is large. Use (U7) since \(|m-l|\asymp\sigma Q\) and \(|\det(m,l)|\gtrsim\sigma Q\) by \(|q|\le1\). The unweighted squared Hilbert–Schmidt norms are bounded in sum by
\(C s^2 J L \kappa^2\delta^2/(\sigma Q)\),
using the bounded multiplicity in this case. This again gives (I11) after including the normalization and the \(J\)-weight.

On any noncentral list write \(f_{ml}\) for the polynomials including the copy index as in (I17). We have
\(\sum\|f_{ml}\|_2^2\lesssim\kappa^2\delta^2 D'/Q\).
Use the minus sign in (I15) with \(\Omega=sD'\) and \(a=\sigma\max(1,Q)\) in (I16). After the common phases cancel, the free average is zero. Indeed, on a momentum entry from \(p'\) to \(p'+q\), the signed free difference differs from \(\omega_m(q)\) by
\[
          |q|^2-|m-l|^2+2(m-l)\cdot(p'-l).
\]
This has modulus at most \(500s\max(1,Q)\) by the supports. The free difference has modulus \(>\Omega/2\). Integrating (I17), with \(\Omega\ge\sigma a\), gives an integrated trace norm at most
\[
         C s\sqrt{JL}\,\delta
                \left(\kappa^2\delta^2 D'/(Q\Omega)\right)^{1/2}.
\]
Including \(J^{-\theta}/s^2\) this is bounded by \(C\epsilon^2\kappa J^\eta\sqrt{L/Q}\), as needed. This completes (I11).


### 4.2 Long shifts including near antipodes

Let \(V_{\rm long}\) be as in [gauge.md](gauge.md), supported in \(|q|\ge.9\) in reciprocal coordinates. With \(J,L<U\), split
\[
               \Pi_J T^* V_{\rm long} T\Pi_L/s
\]
into angular lists \(P\le |m+l|/\sigma<2P\), \(P\ge1\) dyadic, including \(|m+l|<\sigma\) at \(P=1\). We claim that each list has size
\[
              \lesssim\epsilon\sqrt{JL}
                  \min\!\left(P^{-1/4},
                                \sqrt{P/\max(J,L)}\right).
                                                               \tag{I18}
\]
All shifts outside radius 3 may be dropped in this calculation. Nonzero pairs satisfy \(|m-l|\ge .8\). For such pairs the direction of \(q\) must be within \(C\sigma\) of the direction of \(m-l\), and
\[
            |\det(m,l)|=|m-l|\,|m+l|/2 .
\]
Divide the possible \(q\) directions into bins of width comparable to \(\sigma\). Keep the polynomial \(V_i\) for a whole bin for all pairs matching it to within \(C\sigma\) as just described. This gives the same blocks by the cutoff supports. There are \(O(1)\) bins per pair. There are \(O(P)\) pairs for a bin, in fact \(O(1)\) whenever \(|m+l|\) is additionally specified to within \(\sigma\). Indeed \(m,-l\) are symmetric about the direction of \(m-l\), and the deviations have magnitude \(\arcsin(|m+l|/2)\) with bounded derivative in this range. Also \(\sum_i\|V_i\|_2^2\lesssim\delta^2\). Applying (U5) on the smaller energy side and using the multiplicity \(O(P)\) proves the second choice in (I18). This suffices for bounded \(P\), and also for \(\max(J,L)\ge P^{3/2}\).

Suppose then \(P\) is large and \(\max(J,L)\le P^{3/2}\). Use (I15) with the **plus** sign,
\[
                  a=P\sigma,\qquad \Omega=100sP^{3/2}.
\]
Take arcs for \(m\) and \(-l\) of length comparable to a small fixed multiple of \(a\). On each contributing arc pair choose a single unit vector \(e\), the direction of \(m-l\) for some pair in it. Thus
\[
 |m-e|+|l+e|\lesssim a,\qquad
                 e\cdot(m-l)/|m-l|\ge.9
\]
by taking the fixed multiple small enough, using \(|m-l|\ge.8\). For a fixed bin \(i\), at most \(O(1)\) pairs of arcs occur because both directions must be within \(O(a)\) of the bin. All arc enlargements needed for (I17) still have bounded overlap.

Sum all matching bins inside each block to apply (I17). The squared polynomial norms there sum to \(O(P\delta^2)\). The price of moving the phases in the average is, including the normalization \(s^{-2}\) for trace norm,
\[
        \lesssim s^{-1}\sqrt{JL}\,\delta^2\sqrt{P/\Omega}
                      \lesssim\epsilon^2\sqrt{JL}\,P^{-1/4}.
\]
The inside multiplier left after (I16) is now \(\beta_e^2 V_i\) for bin \(i\). Replace the exterior translations \(\mathcal S_{2tm},\mathcal S_{2tl}\) by \(\mathcal S_{2te},\mathcal S_{-2te}\) respectively, retaining the scalar phase for each translation difference at the center of its momentum cutoff. For example, on the left use
\[
         \mathcal S_{2tm}P_m
            \ \longrightarrow\
                e^{2\mathrm i t(m-e)\cdot m}\mathcal S_{2te}P_m .
\]
Each difference is a convolution of integral kernel norm at most \(C |t|\sigma a\). Indeed after removing the common translation and scalar, differentiate the translation along the segment from \(e\) to \(m\), with the generator \(2\mathrm i t(m-e)\cdot(D_x-m)\) on \(P_m\). Its kernel norm follows from (U3) for the rescaled cutoff. Thus (U7), whose proof uses only the integral norms of the convolutions, gives for these errors a **summed squared** Hilbert–Schmidt norm at fixed \(t\), before normalization, bounded by
\[
            C (|t|\sigma a)^2 s^2 J L\,
                                       \frac{P\delta^2}{P\sigma}.
\]
We used that the list is away from the first angular bin and that multiplying by \(\beta_e^2\) preserves the cell norm. After averaging and normalizing by \(s^{-3/2}\) on the norm, this costs at most \(C\epsilon\sqrt{JL}P^{-1/2}\).

It remains to estimate the new average. With all scalar phases included, it equals a block with the same cutoffs and projections but with \(V_i\) replaced by
\[
        f_{i,m,l}=\int \Omega v(\Omega t)
                   e^{\mathrm i t(\mathcal L_e-\lambda_{ml})}V_i\,dt,
      \quad \mathcal L_e=2e\cdot D_x+2B,\qquad
      \lambda_{ml}=2e\cdot(m-l).                                \tag{I19}
\]
Here \(B=B_\sigma\), and \(\mathcal L_e\) acts on the space of periodic functions on the cell, with the cell mean norm. The free part is self-adjoint by its real Fourier multiplier, and \(2B\) is a bounded real perturbation. The identity follows since conjugation of the multiplier \(\beta_e^2 V_i\) by \(\mathcal S_{2te}\) translates it by \(2te\), giving precisely transport under \(\mathcal L_e\) by (U4) without the constant \(-2\). The scalar phase from both centers and \(e^{-4\mathrm i t}\) is \(e^{-2\mathrm i t e\cdot(m-l)}\). This verifies (I19) with the indicated signs.

For fixed bin and pair of arcs, \(\mathcal L_e\) is **the same operator** for every such block. In its spectral representation (I19) is supported where the spectral parameter is within \(\Omega/2\) of \(\lambda_{ml}\) and the multiplier is bounded by \(\int|v|\). These intervals overlap at most \(C\sqrt P\) times. To see this let \(e_i\) be the bin center and \(z=|m+l|\). Then
\[
         \lambda_{ml}=2(e\cdot e_i)\sqrt{4-z^2}+O(sP).
\]
Indeed the unit direction of \(m-l\) is within \(C\sigma\) of \(e_i\), and both are within \(O(a)\) of \(e\), so their dot products with \(e\) differ by \(O(a\sigma)\) by the squared chord formula. Also \(e\cdot e_i\ge.8\) eventually. The main expression has derivative of modulus \(\gtrsim P\sigma\) throughout the list. A fixed spectral parameter can thus involve \(z\)'s in an interval of length \(O(\Omega/(P\sigma))=O(\sqrt P\,\sigma)\). Use the \(O(1)\) count per interval of length \(\sigma\) above. By the spectral representation and boundedly many arc pairs per bin,
\[
                 \sum_{i,m,l}\|f_{i,m,l}\|_2^2
                            \lesssim \sqrt P\,\delta^2 .
\]
No Fourier support assertion on the new periodic functions is needed. The kernel estimate (U7) applies with their mean square norms alone, by approximation or the same kernel argument. It gives a squared normalized estimate
\[
              C \frac{s^2 J L\sqrt P\,\delta^2}{s^3 P\sigma}
                         = C\epsilon^2 J L P^{-1/2}.
\]
This finishes the first choice in (I18).

### 4.3 Completion for long shifts

Insert \(T T^*\) on the right of \(V_{\rm long}\) as in (I9), using just one copy and no \(d\) restriction. For \(L<U\), combine (I18) and (I10), inserting \(J^{-\theta}\). The cost is bounded by
\[
      C\epsilon R^{-\eta_c} J^\eta
           \min(P^{-1/4},\sqrt{P/\max(J,L)})
              \le C\epsilon R^{-\eta_c} P^{-.1}\max(J,L)^{-.08}.
\]
The last inequality follows by splitting at \(\max(J,L)=P^{3/2}\). For \(L=U\), use directly \(\|V_{\rm long}\|_\infty\lesssim\delta\) for the first factor and (I10) for the second, giving at most
\(C\epsilon R^{-\eta_c}J^{-\theta}\).
All these satisfy (4) of [sharp.md](sharp.md), including the omitted \((H/R)^{\theta_c}\).

Together with §§1–3 this proves (7) there. In particular the argument has controlled both the possible very small shifts and the nearly tangent shifts. No reality condition on individual Fourier coefficients was used. The reality of the physical potential is needed for the transport phases and self-adjointness.

**Numerical checks.** [sharp.py](scripts/sharp.py) tests the differential identity (I2), the exponents in the splittings and products, the simultaneous shifts and multiplication evolution in (I19), and the angular and spectral multiplicities. See [output](output/sharp.txt). For further checks of the kernel, phase and angular estimates see [sector_upper.py](scripts/sector_upper.py).
