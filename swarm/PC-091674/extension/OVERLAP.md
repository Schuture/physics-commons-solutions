# Which visibility controls a high-order measurement?

**Theorem 20. Proved.** In the two-source passive model of [PASSIVE](PASSIVE.md), permit hidden wave-packet labels on the source photons. A single Hong–Ou–Mandel (HOM) visibility does not determine the leading count. Three pairwise visibilities suffice for the log formula under the hypotheses below. Opposite coherent wave-packet errors can change the critical overlap deficit from the first power of a tolerance to its square root.

## 1. Model and prediction

Keep C8 for pairs, including its assumptions on loss, detector noise, auxiliary cap and classical adaptation. Give each photon an extra internal Hilbert space of arbitrary finite dimension with designated reference vector $|0\rangle$. The network acts identically on every internal mode and all counts sum over the internal label. In particular the mode sorter can act on the pupil and on paths, with no frequency or polarization analysis of a label placed in that degree of freedom. Every auxiliary photon is in the reference. Only the source photons may differ. The label state $\sigma_{AB}$ in the two incoming rails is fixed, independent of all spatial variables, freshly supplied in each gate and known. We take it to be **any mixture of product states**, allowing classical correlations, independent pure mismatches or mixed wave packets. We do not allow entangled labels, label-selective filtering or auxiliary photons chosen in additional label modes.

Let $\Pi=|0\rangle\langle0|$, $S$ the swap of the two labels and define
$$
 \begin{split}
 V&=\operatorname{tr}(\sigma_{AB}S),\qquad
 F_A=\operatorname{tr}(\sigma_{AB}\Pi\otimes I),\quad
 F_B=\operatorname{tr}(\sigma_{AB} I\otimes\Pi),\\
 w&=\operatorname{tr}(\sigma_{AB}\Pi\otimes\Pi),\qquad
 z=\frac{1+V}{2}-w .
 \end{split}                                                      \tag{U1}
$$
Thus $z$ is the weight in the symmetric two-label space **orthogonal to** $|00\rangle$. For the $\eta,\zeta,D,q,F_1,G_j,L$ of (N1), in either geometry and for either C1 or C3,
$$
 \boxed{\displaystyle
   \log n_{\rm pass}=2L-\log\left(
        \frac{\eta}{F_1+D}+
        \eta^2\max_{0\le j\le q}
                \frac{\zeta^j}{G_j+D+z F_1}\right)+o(L).}         \tag{U2}
$$
The remainder is uniform over the labels, the other noise parameters and $q\le C_0m$ for fixed $C_0$. As in C8, polynomial caps work if $\zeta$ is bounded below. The upper bound uses only independent auxiliary single photons. We prove the leading law, without asserting a constant-factor count approximation.

### Measuring the relevant deficit

For two equally shaped spatial inputs on a balanced splitter, the probability of a split is $(1-\operatorname{tr}\sigma S)/2$, by subtracting the two swapped amplitudes, or linearly extending the pure-product formula of D4. Thus $V,F_A,F_B$ are the three visibilities obtained by interfering the two sources with each other and each source with the reference. Write $P=I-\Pi$ and $t_2=\operatorname{tr}(\sigma_{AB}P\otimes P)$. Then
$$
   z\ \le\ (1-F_A)+(1-F_B)-(1-V)/2\ = z+t_2\ \le 3z .             \tag{U3}
$$
Indeed the doubly off-reference part has symmetric weight at least $t_2/2$, since the swap expectation on each projected product is the squared overlap of the two unnormalized vectors. In particular $0\le V\le1$. The visibilities must be determined accurately enough to bound the small **difference** in (U3). The theorem uses known response parameters, including those for bias corrections. It assigns no free statistical accuracy to a finite overlap test.

### Identical source-to-source HOM visibility, different exponents

Take fixed $\Delta,\eta,\zeta>0$, no dark counts, shared Laplace motion without residuals and $q\ge l-1$ under a linear cap. Let $V=1-c$, $c=\exp(-\lambda L+o(L))$ with $\lambda>0$.

* With $B$ the reference and $A=\sqrt{1-c}|0\rangle+\sqrt c|1\rangle$ for an orthogonal $|1\rangle$, $w=1-c$ and $z=c/2$. The exponent is $2-\min(1,\lambda)$.
* For $A,B=\sqrt{1-t}|0\rangle\pm\sqrt t|1\rangle$ with $t=(1-\sqrt{1-c})/2$, one has $V=(1-2t)^2=1-c$, $w=(1-t)^2$, and $z=t^2$. The exponent is $2-\min(1,2\lambda)$.
* Even $V=1$ is compatible with exponents 1 and 2. Take both sources in the reference, or both in the same state orthogonal to it. The HOM trial of D4 has no auxiliary photons and still sees perfect internal visibility in both cases.

This last example requires keeping the stipulated auxiliary reference fixed. Ability to reshape the auxiliary waveform to the source would change the model.

## 2. A decomposition over the photons reaching the counters

We first explain the noise-free count expansion on a fixed branch. Keep the two signal photons and $h$ surviving auxiliary photons. Refine the **spatial** occupation list down to single modes (including discarded modes), without revealing any internal labels. Dark marks can be included separately for this optical argument. For feedforward freeze the reported path and use C8 §2. Write $n=h+2$. List all $n$ output slots, repeating modes for repeated counts. For a pure reference auxiliary input write
$$
 T_{ij}=f_i(x_1) g_j(x_2)c_{ij},\quad i\ne j,\qquad
             A=\sum_{i\ne j}T_{ij} ,\qquad c_{ij}=c_{ji}.          \tag{U4}
$$
Here $x_1,x_2$ are the actual spatial positions, $f_i,g_j$ are the propagated one-photon amplitudes into those slots, and $c_{ij}$ is the output amplitude from the other inputs with slots $i,j$ removed, including common occupation normalizations. $A$ is the fully matched amplitude. All formulas apply to general input waves by replacing $f_i,g_j$ by their linear functionals.

For precision, if the spatial output occupation is $(n_k)$, let $c_{ij}$ be the vacuum matrix element of the product of the remaining slot annihilations on the propagated auxiliary state, divided by $\sqrt{\prod_k n_k!}$. Annihilating the output slots with ordered label list $\ell_1,\ldots,\ell_n$, the amplitude for a pure incoming label matrix $\psi$ is
$$
        \sum_{i\ne j} T_{ij}\psi_{\ell_i\ell_j}
                           \prod_{k\ne i,j}{\bf1}_{\ell_k=0}.      \tag{U5}
$$
The probability is the sum of its squared modulus over the whole label list. Indeed for each spatial mode $k$ the number of ways to order its labels is $n_k!/\prod_\ell n_{k\ell}!$ for label occupations $n_{k\ell}$. Together with the normalization in $c_{ij}$ this gives exactly the usual normalized number probabilities. This verifies the formula also at collisions. Mixed auxiliary inputs can be treated by summing positive effects. For mixed labels use a sum of pure matrices with square roots of mixture weights included.

There is the all-zero contribution $w|A|^2$. Every other scalar amplitude $B_z$ in (U5), using $z$ here only as a list subscript, has **rank at most two** between the spatial inputs. With one nonzero label $k$ in slot $i$ it is
$$
             \psi_{k0}\sum_{j\ne i}T_{ij}
                 +\psi_{0k}\sum_{j\ne i}T_{ji}.
$$
With two nonzero labels $k,l$ in slots $i<j$ it is $\psi_{kl}T_{ij}+\psi_{lk}T_{ji}$. We use $B_\nu$ below for this whole collection, including the mixture index. The total record probability is
$$
                         w|A|^2+\sum_\nu |B_\nu|^2 .              \tag{U6}
$$

**A representation with controlled norm.** For $z>0$ in (U1) there are scalars independent of the spatial inputs such that
$$
             A=\sum_\nu b_\nu B_\nu,\qquad
                        \sum_\nu|b_\nu|^2\le n^2/z .              \tag{U7}
$$
In the one-label group, sum on the slot index. The vector at label $k$ and the mixture index becomes $(\psi_{k0}+\psi_{0k})A$. The sum map has norm at most $\sqrt n$. In the two-label group first project the ordered labels onto their symmetric part and sum over the unordered pair of slots. The resulting vector is $((\psi_{kl}+\psi_{lk})/2)A$ at each ordered label pair. The norm of this map is at most $\sqrt{\binom n2}$. Combined the output is a constant vector times $A$ of squared vector norm at least $z$, by the definition of the symmetric projection on the one- and two-label subspaces. Contracting with that vector divided by its squared norm proves (U7). This argument needs no lower bound on individual mixture weights.


## 3. Why the symmetric mismatch produces a floor

The ordinary bounds (N7), (N9) and (N10) still hold. Indeed for dark counts one can expand the designated extra photon in the enlarged mode basis of spatial and internal modes, conditional on a product-state decomposition of the labels, and sum (N5) within the same spatial registers. For the rank bound a refined row of (U5) has rank at most $h+2$. Unreported label sums preserve the closed cone. It therefore suffices to give one additional squared difference bound for the double-survival stratum $h$, with denominator $z F_1$. We can assume $z F_1> G_h$, hence $z\ge a^{2l}$.

First consider shared motion alone as in C1 with $R=R_Z>\Delta$, $w_1=R/m$, $\delta=\Delta/R$. For independent residual motion we can furnish both residuals, treating them as extra fixed local translations. This argument is needed only when the common radius dominates. For C3 we can reveal $p$ in proving just this additional bound. If $p\le1/2$, the common radius is comparable to $\sigma\sqrt m$ and we can again reveal the independent residuals. If it no longer dominates $\Delta$, the clean independent lower bound suffices within $e^{Cm}$. For $p>1/2$, two independent inputs already have displacement radius comparable to the marginal radius even after the common component is removed, so the unrestricted independent bound suffices. Thus the following shared calculation gives the required exponent in all cases. Constant changes of $R$ change the displayed estimates only by $e^{Cm}$.

Fix a shared center and use the notation of C4 §3 for each amplitude in (U6). Namely, after displacement by that center (and any fixed extra translations), scale both amplitude arguments by $R$. For the resulting entire function $H$ write $M_H$ for the absolute coefficient sum, $S_H$ for the norm from the corresponding translated $L\otimes L$ of C1, and $P_H$ for its rms on the common box with independent negative object draws as in (W4). All these amplitudes are linear functionals on the spatial pair. In the following write
$$
        M_B^2=\sum_\nu M_{B_\nu}^2,\quad
        S_B^2=\sum_\nu S_{B_\nu}^2,\quad
        P_B^2=\sum_\nu P_{B_\nu}^2 .
$$
For any fixed $0<\epsilon<1/4$ the rank-two estimate (W4) gives
$$
           P_B\ge e^{-C_\epsilon m}\delta\, M_B^{1+\epsilon} S_B^{-\epsilon}.
                                                                    \tag{U8}
$$
Indeed in (W4) we can make $\nu\le\epsilon$ by enlarging $C''_2$ and then the truncation constant. Since $M_H\le e^{Cm} S_H$, this gives the displayed power for each amplitude, including those with $M_H>S_H$. Sum the squares and apply Jensen with weights $S_{B_\nu}^2/S_B^2$. Zero amplitudes are discarded. The estimate has no factor depending on label dimension. By (U7), $M_A\le n M_B/\sqrt z$. If $S_B=0$ the contrast of $A$ is also zero.

Let $d_A$ denote the signed contrast of $|A|^2$ between the two hard image draws at the fixed center, as in (W5). The bound before (W5) uses only moment matching and the coefficient tail estimate, so it holds without any rank condition on $A$. With $k=m-l$,
$$
        |d_A|\le C\delta^m M_A\min(M_A,e^{Cm}w_1^k S_A).
$$
Divide by (U8) and use (U7). For $x,y\ge0$ use $x^{-\epsilon}\min(x,y)\le y^{1-\epsilon}$ by continuity at zero. This yields
$$
 \frac{|d_A|}{P_B}\le e^{C_\epsilon m}
       \delta^{m-1} (n/\sqrt z)^{1+\epsilon}
                   w_1^{k(1-\epsilon)} S_A^{1-\epsilon}S_B^\epsilon
 \le e^{C\epsilon L+o_\epsilon(L)}
           \frac{a^m}{\sqrt{zF_1}}\,(S_A+S_B).                    \tag{U9}
$$
Here $w_1,\delta\ge a$, $z\ge a^{2l}$ and $n$ is at most polynomial. All constants multiplying $\epsilon L$ are absolute. The argument with arbitrarily small fixed $\epsilon$ prevents a small label probability from changing the predicted power. The other contrasts together obey
$$
   \left|\sum_\nu d_{B_\nu}\right|
        \le e^{Cm}\delta^{m-1} w_1^k S_B P_B
$$
by (W5) and Cauchy–Schwarz. The combined signed contrast of (U6) therefore satisfies (U9) up to an absolute change of constants.

Integrate over the narrower center law and use the likelihood ratio and negative box comparison of (P6), or the shifted interior box for a uniform ball. The full negative probability dominates the integrated $P_B^2$ up to $e^{Cm}$, since the entire collection occurs in (U6). The other integrated squared factor is bounded by twice the integral of $(S_A^2+S_B^2)$ times the squared likelihood ratio. On summing over outcomes the $S_A^2$ use the **matched** network with the same decision rules and the $S_B^2$ use a subcollection of the true network's probabilities, both tested on translated $L\otimes L$ of bounded trace. This sum costs at most $2^q\zeta^h$ times that trace for each of the two networks, by (N8) on the $h$ stratum. A mixture of auxiliary states or a coarsening costs no more by Cauchy–Schwarz. The squared likelihood ratio has bounded integral. Nothing in this summation requires the observer to receive any label information.

Consequently the double contribution has the additional upper bound on divergence
$$
                  e^{o(L)} a^{2m}\eta^2\zeta^h/(z F_1)            \tag{U10}
$$
by letting $\epsilon$ decrease to zero after taking the limit. For polynomial caps and $\zeta$ bounded below, use the same proof summing all $h$ without the change of survival probability, as in C8. Combining (U10) with the two other bounds for the same contribution, then adding the singleton terms and applying the chain rule exactly as in C8 §3 proves the lower bound of (U2).


## 4. Designing for the mismatch

Use the one-member procedure when $z\ge1/4$ or $D>1$. Otherwise $w=(1+V)/2-z\ge1/4$. We will construct the double method for any $j\le\min(q,l-1)$. Set $r=j+2$. In C7 use a slightly smaller rank parameter by taking
$$
     b=\lceil\sqrt m\rceil,\qquad
     s=\max(0,r-1-3b),\qquad
     v=\max(F_{[s+1]},zF_1)^{1/(2l)} .                             \tag{U11}
$$
Here $v$ is a **scale** as in C7. Replacing $G_j$ by $F_{[s+1]}$ costs at most $e^{o(L)}$. For C1 the ratio is at most $a^{-6b}$. For C3 reducing the moment order by one costs at most $a^{-2}$. Indeed normalize the maximum in (J1) by $w_1^{2s}$. At any order $i$ its value lies in $[(a/w_1)^{2i},1]$ and the value at $i-1$ is at most its power $(i-1)/i$ by monotonicity of moment norms. If $s=0$ or $v\ge e^{-S_0}$, a single member suffices at the claimed log precision for this $j$. Assume the other case.

Use C7 §§3–4 with (U11). Enlarging $v$ preserves (J7) and (J10), hence (J4) and all bias estimates. For clarity (J10) for $h\le l$ follows first at the smaller scale in C7, and for $h>l$ at its $l$-th power. In particular the projectors before normalization in that proof come from vectors whose amplitudes are finite sums
$$
                    A=\sum_{i=1}^{d'} f_i g_i,\qquad d'\le s+1 ,  \tag{U12}
$$
as functions of the two waves. In a degree-$h$ factor of (J8)–(J10), each $f_i,g_i$ has norm at most $e^{Cm}$, absorbing scalar monomial coefficients. The individual responses, apart from $e^{Cm}$, are bounded by
$$
        (|x_1+Z_1|/m)^{a_i},\qquad (|x_2+Z_2|/m)^{h-a_i},
$$
by integration by parts, where the $a_i$ lie in an interval of at most $u+2$ consecutive integers with $u=\min(s,h)$. Indeed these are the monomial degrees in the first variable of $B$ in (J9). Include zero monomials within the interval for counting slots if needed, at a cost of at most one extra place. The exact Gram corrections have product vectors of this type at $h=0$. Both pupils are restricted as in C7. Below we retain the unnormalized vectors, charging the norm through the optical coupling strength.

### Put nearby powers in one group

Sort the terms in (U12) by exponent and group in intervals of at most $b$ consecutive exponents, discarding empty groups. If there are $t$ groups, each of size $d_\alpha$, use $n_\alpha=d_\alpha+1$ slots in group $\alpha$. There are at most $\lceil(s+2)/b\rceil$ groups and $n=\sum n_\alpha\le r$ slots for all large $m$ by (U11). The actual auxiliary count is $n-2\le j$.

In each group use a real isometry from $\mathbb R^{d_\alpha}$ onto the zero-sum subspace of $\mathbb R^{n_\alpha}$. Apply it to both lists of one-rail functionals, retaining complex coefficients by linearity. Write the resulting lists $F_i,G_i$. Then
$$
 \sum_{i\in\alpha} F_i=\sum_{i\in\alpha} G_i=0,\qquad
              \sum_i F_iG_i=A .                                  \tag{U13}
$$
Since nearby exponents differ by at most $b$, any product $F_iG_k$ in a common group, even with either factor replaced by a sum or difference with phases from its group, has rms at most
$$
            e^{Cm} w_1^{(h-b)_+} .                                \tag{U14}
$$
Indeed every term has at least $(h-b)_+$ derivatives altogether. The order of the absolute moment required is $O(m)$, and each actual argument has root moments bounded by $Cm w_1$ through those orders by C1 or conditional Gaussian integration in C3. The number of terms and vector norms are within the stated exponential.

### Make the two empty slots belong to one group

Use $n-2$ **separate** single photons, all in the reference wave. Let $y_i$ denote a creation operator in an auxiliary path at slot $i$, and $Y_\alpha=\sum_{i\in\alpha}y_i$. Use the following linear forms in these operators as the useful parts of the columns of a passive network. Their product, one column per photon, is
$$
   \prod_{\alpha=1}^t \left(\frac{Y_\alpha}{4n_\alpha}\right)^{n_\alpha-2}
   \prod_{\alpha=1}^{t-1}
    \frac{(Y_\alpha+Y_{\alpha+1})(Y_\alpha-Y_{\alpha+1})}{(4n_*)^2},
                \qquad n_*=\max_\alpha n_\alpha .                 \tag{U15}
$$
Use each of the last two factors separately at field denominator $4n_*$. The absolute column sums are at most $1/2$ and the absolute row sums at most $1/4+1/n_*\le3/4$. Hence the matrix is a contraction by weighted Cauchy–Schwarz. Complete it to a unitary with unused outputs going to the dump.

Only products with no repeated $y_i$ can reach unit occupancy of all slots. Each edge between neighboring groups supplies two powers to one endpoint, since its product is $Y_\alpha^2-Y_{\alpha+1}^2$. No group can take two edges. Exactly one group $\alpha$ therefore receives no edge, and every other group receives one. For a prescribed such group the assignment is unique, directing every edge away from it. Thus the only permitted two holes are **inside the same group**. The coefficient for any two specified holes in that group is, up to sign,
$$
   |c_\alpha|=
     \frac{1}{n_\alpha(n_\alpha-1)(4n_*)^{2(t-1)}}
          \prod_{\beta=1}^t\frac{n_\beta!}{(4n_\beta)^{n_\beta-2}}
                       \ge e^{-Cm}.                               \tag{U16}
$$
For the bound use the factorial lower estimate of (N12) and $t=O(\sqrt m)$, $n_*\le b+1$. This is an explicit cost including the probability of producing the useful terms. No entangled state preparation is assumed.


## 5. Separating a true product signal from the wrong label events

As in (N11), combine the two rails and auxiliary path at each slot, keeping one designated output. Map the two pupil inputs by passive contractions to their lists $F_i,G_i$, with the signed factor $\min_\alpha|c_\alpha|/c_\alpha$ included on the first list in group $\alpha$. All row norms before common rescaling are at most $e^{Cm}$, so common field factors at least $e^{-Cm}$ suffice for contractions. Include all unused outputs in the dump. Then apart from a common known amplitude factor at least $e^{-Cm}$, in (U4)
$$
           T_{ik}=F_iG_k\quad(i\ne k\text{ in the same group}),
                   \qquad T_{ik}=0\quad\text{otherwise}.
$$
Both the row sum and the column sum at slot $i$ are $-F_iG_i$ by (U13). In particular the all-matched amplitude is $-A$ with $A$ as in (U12).

Put $z_1$ equal to the symmetric weight in the sector with exactly one off-reference label. Put $v_2=\operatorname{tr}(\sigma_{AB}(P\otimes P)S)$, so $|v_2|\le t_2\le 2z$. Write $\mathcal E$ for unordered within-group pairs. By (U5)–(U6) the success probability with the common squared factor removed is
$$
 \begin{split}
  w|A|^2 &+ 2z_1\sum_i |F_iG_i|^2\\
   &+\sum_{\{i,k\}\in\mathcal E}
       \big[t_2(|F_iG_k|^2+|F_kG_i|^2)
            +2v_2\,\operatorname{Re}(F_iG_k\overline{F_kG_i})\big].
 \end{split}                                                       \tag{U17}
$$
In the one-label sector equality of the two sums keeps only $\psi_{k0}+\psi_{0k}$. This is the cancellation of **antisymmetric** mismatch. Using a nonzero sum on either list could incur a penalty proportional to the entire weight in that sector.

Measure (U17) with (N13) and the loss correction of C8. In separate settings estimate each unwanted term by a product test on the two rails, with local polarization of the last cross terms. Each factor is a one-particle functional or a sum of two such functionals in a common group. Product tests have no dependence on the labels. Normalize factors with the same $e^{Cm}$ norm bound and charge the two pupil restrictions. One can implement these tests in the form of (N13) with two specified slots, each fed from just its own source rail, no auxiliary photons, and the remaining modes in the dump. Each error coefficient multiplying these tests in (U17) is at most $Cz$. Subtract the estimates and divide by $w\ge1/4$. This gives an unbiased estimate of the original unnormalized projection mean. The procedure uses polynomially many settings.

For each such degree-$h$ target its root statistical error times the square root of the number of attempted pairs is at most
$$
      \frac{e^{Cm}}{\eta\zeta^{j/2}}
       \left[v^{\min(h,l)}+\sqrt z\,w_1^{(h-b)_+}+\sqrt D\right].
                                                                    \tag{U18}
$$
Indeed the first term comes from (J10), the second from (U14) and the nonnegative probability (U17) bounded term by term in absolute value, and the third from (N14). Separate product tests in the subtraction have coefficients $O(z)$ and hence obey the same bound, even after local polarization. The common squared optical multiplier is at least $e^{-Cm}$ and is fully included. We used $n-2\le j$ and $D\le1$.

Since $v^{2l}\ge z w_1^{2l}$, one has $\sqrt z\,w_1^{(h-b)_+}\le a^{-b}v^{\min(h,l)}$. Also $a^{-b}=e^{o(L)}$. Summing (U18) with the multipliers in (J8), including the harmless powers of $1/\lambda$ for the restricted pupil, yields (J5)'s statistical bounds with an extra $e^{o(L)}$ and with dark floor $D$. The projection weights outside (J8) in the Gram corrections have total absolute value at most $e^{Cm}v^{l-t'}$ with $t'=\lfloor Bm/L_0\rfloor$ as in C7. Thus (U18) at $h=0$ suffices there too. There is **no** extra error factor on the mean. Use exactly the parity and bias bounds of C7 §4 for this enlarged $v$. A budget
$$
       e^{o(L)}a^{-2m}(G_j+z F_1+D)/(\eta^2\zeta^j)
$$
suffices by (U11) and (J11). Taking the cheaper of the optimal double method and a single member proves (U2).

**Scope.** This theorem requires that auxiliary photons have the designated pure label, spatial processing is blind to it, and losses and the count model are as in C8. It is a log theorem with an explicit optical network, not a proposal for using a large apparatus in the finite trials. Pulse-dependent spatial response, entangled labels, reference-shaping control and drift of overlap during a run would need separate analysis.

