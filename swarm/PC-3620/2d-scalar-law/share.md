# Fourier power and the number of wide gaps

**Proved.** For every fixed \(c>0\), a single periodic scalar medium in two dimensions can have at most \(N_c\) gaps of relative width \(\ge c\delta^{4/3}\), over **all** energies, for all sufficiently small \(\delta>0\). The bound is uniform over periods. It complements the [construction of several gaps](multiple.md), where the width constant depends on the list of energies. We also give a necessary condition on the Fourier power near the backscattering circle. This supplement uses the unrestricted upper proof. It gives no numerical thresholds.

## 1. Necessary power (proved)

Put \(h=\delta^{2/3}\). Take a gap as above and write \(k=\sqrt{\lambda_{\rm mid}}\). By a common change of length unit we may put any one octave of interest at \(1\le k<2\). Work in these coordinates \(x\), keeping the same periodic medium throughout that octave. Let
\[
       A(x)=-\delta V_{\rm orig}(x),\qquad
       B=\chi(D_x/h)A
\]
where \(V_{\rm orig}\) is the medium of the question in these coordinates and \(\chi\) is the low cutoff of [sharp.md](sharp.md). Thus \(\|B\|_\infty\lesssim\delta\). Split the unit circle into \(2\lceil\pi/h\rceil\) equal half-open bins with centers \(e_i\), using the same bins for the octave. Denote by \(V_i\) the part of \(A\) with Fourier frequencies \(1\le |q|\le 5\) directed into bin \(i\). All periodic functions in this file use the cell mean norm. Define self-adjoint operators and projections on this periodic space by
\[
 \mathcal L_{i,k}=2 e_i\cdot D_x+2k B,\qquad
 E_{i,k}(C)=\mathbf1_{[-Ch^2,Ch^2]}(\mathcal L_{i,k}-4k).
\]
The domain is that of the indicated free multiplier, by bounded perturbation. Complex conjugation interchanges all these data on opposite bins since the density is real.

Here is the power estimate in a form that allows angular localization. Fix \(0<\gamma<.498\), for example \(1/3\), and \(0<d\le2\pi\). Take **any** measurable set \(S\) of directions of length at least \(d\), allowed to depend on the medium and contrast. Write \(S[r]\) for the closed angular \(r\)-neighborhood of \(S\). There exist \(C,c_1>0\), depending only on \(c,\gamma,d\) with the cutoffs fixed, such that
\[
          \sqrt h\sum_{e_i\in S[h^\gamma]}
                     \|E_{i,k}(C)V_i\|_2\ \ge\ c_1\delta        \tag{F1}
\]
for all sufficiently small \(\delta\).

One consequence in terms of the ordinary coefficients is
\[
 \sqrt h\sum_{e_i\in S[h^\gamma]}
    \left(\sum_{\substack{q\ {\rm in\ bin}\ i\\ ||q|-2k|\le C'\delta}}
                     |\widehat V_{\rm orig}(q)|^2\right)^{1/2}
                         \ \ge\ c_1/2 .                         \tag{F2}
\]
To see this, on the range of \(E_{i,k}(C)\) the free multiplier \(2e_i\cdot D_x-4k\) has norm as a map from this subspace at most \(Ch^2+4\|B\|_\infty\). On the part of bin \(i\) with \(1\le|q|\le5,\ ||q|-2k|>C'\delta\) the same symbol has modulus at least \(C'\delta\) eventually, by \(1-\cos(h/2)\le h^2/8\). Thus the projection from the range into these far frequencies, and its adjoint, have norm \(O(1/C')\). Apply this to the far part of \(V_i\), sum by Cauchy–Schwarz with \(h\#\{i\}=O(1)\), and take \(C'\) sufficiently large. For the rest use contractivity and divide by \(\delta\).

In particular a positive amount of mean square of the original medium is required within relative radial tolerance \(O(\delta)\) of \(2k\), and \(\gtrsim1/h\) bins of width comparable to \(h\) there must be occupied. Both conclusions follow from (F2) by Cauchy–Schwarz and Parseval. They hold also with the indicated angular restriction. For example, partition the circle into equal intervals of length between \(8h^\gamma\) and \(16h^\gamma\). For any fixed fraction \(a>0\), all but at most that fraction of the intervals must each carry at least \(b h^\gamma\) mean square in the indicated radial band, with \(b>0\) sufficiently small and \(C'\) sufficiently large depending also on \(a\). Otherwise use as \(S\) the middle halves of the deficient intervals. Its length is at least \(\pi a\), and all the bins in (F2) stay within those intervals. Their total mean square would be at most \(2\pi b/8\), a contradiction.

## 2. Counting gaps from (F1) (proved)

Take the whole circle in (F1). For some \(b_0>0\), each qualifying gap has
\[
                  \sum_i\|E_{i,k}(C)V_i\|_2^2\ge b_0\delta^2 .   \tag{F3}
\]
Only boundedly many dyadic octaves can contain such gaps. In the original coordinates the source in octave \([u,2u)\), with \(u\) a power of two, uses only \(u\le |q|\le5u\). These annuli overlap at most three times. Sum (F3) for one gap from each occupied octave and apply contractivity and Parseval.

Within an octave, two different centers obey
\[
  \|E_{i,k}(C)E_{i,k'}(C)\|\le
             \frac{2Ch^2}{4|k-k'|}+\frac{\|B\|_\infty}{2}.       \tag{F4}
\]
Indeed test the difference of the two shifted generators between unit vectors of the two ranges. The free derivative cancels by self-adjointness. This is why the same cutoff for \(B\) is used in a whole octave.

Fix an integer \(n>2/b_0\). For \(n\) centers separated by \(Lh^2\), choosing \(L\) sufficiently large and then \(\delta\) sufficiently small makes (F4) at most \(1/n\). Therefore
\(\sum_k\|E_{i,k}(C)f\|^2\le2\|f\|^2\)
over the selected centers. In fact the map to the list of projected vectors times its adjoint has block norms with row and column sums at most 2, and Cauchy–Schwarz gives the bound. Apply this to \(V_i\), sum in \(i\) and contradict (F3). Finally distinct qualifying centers satisfy \(|k-k'|\ge c h^2/4\) by disjointness in squared frequency and \(k+k'\le4\). Each interval of length \(2Lh^2\) thus contains only boundedly many. Greedy selection proves the bound on the count.

The use of the transport projection in (F1) matters here. Bands of ordinary frequencies of thickness \(O(\delta)\) alone would leave room for a growing number of gaps within one octave.

## 3. Weighted estimate at fixed contrast ratio (proved)

Suppose (F1) fails. By taking successively larger \(C\) and smaller lower constants, along a sequence \(\delta\to0\) we have
\[
       \sqrt h\sum_{e_i\in S[h^\gamma]}\|E_{i,k}(C)V_i\|_2
                      =o(\delta)\qquad\text{for each fixed } C. \tag{F5}
\]
It holds on the reflected set of opposite directions too. Normalize each midpoint to 1 by \(y=kx\). Use
\[
 \mathscr H=|D_y|^2-1+V(y),\quad V(y)=A(y/k),\qquad
 \sigma=h/k,\quad s=\sigma^2,\quad \epsilon=\delta/\sigma^{3/2}=k^{3/2}.
\]
Thus \(1\le\epsilon\le3\), the slow cutoff \(B_\sigma(y)\) of [sharp.md](sharp.md) is exactly \(B(y/k)\), and the distance from 0 to the spectrum of \(\mathscr H\) is at least \(c h^2/4\) by (2) of [NOTES.md](NOTES.md). From now on use the notation, integrated trace \(\tau\), scales and sizes in §§1–2 of [sharp.md](sharp.md), including \(U,\eta=.001,\theta=.499,\mathcal W,T\). In particular \(\mathcal W\) is the fine energy weight in (3) there, and \(T\) is synthesis by the fine momentum cutoffs. We suppress \(y\) on \(D_y\).

We first need the following version of the first part of (D5) in [density.md](density.md). Given a linear image \(v\) of a fiber input \(f\) with
\[
             \|v\|+\|\mathscr H v\|/s\le C_0\|f\|,
\]
for any fixed \(\zeta>0\), outside subspaces of inputs of total integrated codimension cost at most \(\zeta s\), we have
\[
                        \|\mathcal W T^*v\|\le C_{\zeta,C_0}\|f\| .
                                                               \tag{F6}
\]
Here and below we impose linear conditions leaving a subspace of the stated codimension. We give details since \(\epsilon\) now stays bounded away from zero.

Use the proof of (8) in [sharp.md](sharp.md) only for \(J>J_0\), and bound all \(J\le J_0\) by \(O_{J_0}(\|v\|)\). Then only \(H\ge J_0^{1-\beta}/2\) is needed on its right. On this range the errors of (8) and both (6) and (7) there, except the allowed bounded curvature terms, have product size bounds \(d_j\) such that for every \(\nu>0\)
\[
              \lim_{J_0\to\infty}\limsup_{\sigma\to0}
                             \sum_j d_j^\nu=0.                  \tag{F7}
\]
To verify this use the estimates before factoring out a small \(\epsilon\), keeping also \(\epsilon^2\) in (I11) and (I18). All constants stay bounded as \(1\le\epsilon\le3\). Specifically,

* For (8) use the powers \(J^{-\eta+\alpha}\) and \(J^{-\beta\eta}\) times logarithmic multiplicities. For (6) use (G11) of [gauge.md](gauge.md) and the paragraph following it, with \(R^\lambda/\sqrt W\) times \((H/R)^{\theta_c}\) summable since \(\lambda<\alpha/2\).
* For (7) see [interaction.md](interaction.md). The terms after (I3) decay by strict powers of \(R\). In (I4)–(I5) the derivative products have \(R^{-\eta_c}\) outside sums bounded for every positive power. This includes \(J=U\) in that calculation, where \((E/D)^{1/2}(sD)^{1/4}\) is summed for \(E\le D\lesssim1/s\). The direct linear estimate at \(J=U\) has the same \(R\) decay.
* For the rest of (7), (I12) and (I13) have \(R^{-\eta_c}\) times uniformly summable bounds as checked there, including the moving endpoint \(\sigma Q\asymp1\) in (I13). In (I14) the summed powers are controlled by the strictly decreasing powers of \(R/H,H\) at the end of §3.3 there, absorbing the logarithms. The long shifts in §4.3 also have \(R^{-\eta_c}\) times uniformly summable bounds. In each case restore the factor \((H/R)^{\theta_c}\). These are tails in **test** scales alone, so no smallness at fixed test scales is needed.

Write \(Y=\mathcal W T^*v\), \(z=\mathscr H v/s\). Apply the dimension argument of (4) there on inputs \(Y,z\), pulled back to \(f\). More explicitly, for products of length at most \(m_0\) use the individual size bounds times \(d_j^{-1/(2m_0)}\) as thresholds, omitting zero terms. This costs at most \(m_0s\sum_j d_j^{1/(2m_0)}\) dimensions in the integrated bound, and gives total norm at most \(\sum_j\sqrt{d_j}(\|Y\|+\|z\|)\) for those errors. Both coefficients can be taken arbitrarily small by (F7). The far terms of (8) are \(O(\|f\|)\) by the estimate in §4 there since \(\sqrt U\,\delta/\sigma=O(1)\). Apply (9) there with \(Tf\) replaced by \(z\), dividing by \(sR\) and multiplying by \(H^{\theta_c}\). The source without corrections and the allowed curvature terms cost \(O(\|z\|+\|v\|)\) in sum. Thus (8) bounds \(\|Y\|\) by \(O_{J_0,C_0}(\|f\|)\) plus a term at most \(\|Y\|/2\) for \(J_0\) sufficiently large. This proves (F6).

## 4. An angular commutator on low energies (proved)

Let \(b=b_\sigma\) be a smooth real function on momentum space, supported in \(1/2<|p|<2\) and directions in \(S[h^\gamma/2]\). Require \(\|\partial^j b\|_\infty=O_j(\sigma^{-j\gamma})\), including \(j=0\). For two prescribed linear images \(v,w\) of the same input satisfying the hypotheses of (F6), we claim, under (F5), that after exclusions of integrated cost at most \(\zeta s\),
\[
             |\langle w,[\mathscr H,b(D)]v\rangle|
                         \le o_\zeta(s)\|f\|^2 .                \tag{F8}
\]
Here the subscript allows dependence on the fixed \(\zeta>0\). We suppress other fixed constants. The free part commutes, so use
\[
      s^{-1}\mathcal W^{-1}T^*[V,b(D)]T\mathcal W^{-1}            \tag{F9}
\]
between \(Z=\mathcal W T^*w\) and \(Y=\mathcal W T^*v\). Use (F6) for both with a combined cost \(\zeta s/2\). We will have errors tending to zero in norm on these inputs, after further exclusions of integrated cost \(o(s)\). For estimates of size tending to zero summed with all sufficiently small positive powers use exactly (N4) of [complexity.md](complexity.md), pulling the conditions back through \(Y\) or \(Z\). In the computations below normalization of an unscaled block of \(T^*[V,b(D)]T\) for (F9) costs \(s^{-2}\) on integrated trace norm or \(s^{-3}\) on integrated **squared** Hilbert–Schmidt norm, in addition to the two inverse weights.

### 4.1 Two directional scales \(J,L<U\)

Replace the multipliers \(b(D)\) adjoining \(P_m,P_l\) by \(b(m),b(l)\). The total cost is \(O(\sigma^{1-\gamma}\delta/s)=o(1)\) in operator norm since the cutoff squares sum to at most one, both inverse weights are contractions and the cutoffs have radius \(4\sigma\). The remaining blocks have scalar differences \(b(l)-b(m)\).

Use the dyadic lists of (I18) in [interaction.md](interaction.md) with \(P\sigma\le .4\) for the antipodal part. All other pairs have \(|m+l|\ge .4\). Of those, \(|m-l|\le 32\sigma\) costs \(O(\sigma^{1-\gamma}\delta/s)\) by boundedly many partners per row and column, taking all directional energy labels together. Split the rest by \(|m-l|\asymp r\) dyadically. For fixed \(q\) there are \(O(1/r)\) pairs with \(|q-(m-l)|\le8\sigma\). Indeed \(|q|\asymp r\), and the condition \(\big||m-q|-1\big|\le8\sigma\) selects cosine intervals of width \(O(\sigma/r)\) about \(|q|/2\). Their centers stay bounded away from 1 since \(|m+l|\ge.4\) and \(\sigma\) is sufficiently small. The arcs have length \(O(\sigma/r)\), also when this ratio is bounded below, and there are boundedly many choices of \(l\) per \(m\). We may restrict the middle multiplier to precisely these shifts for each pair before estimation. Use (U7) of [universal.md](universal.md) since \(|\det(m,l)|\gtrsim r\), and \(|b(l)-b(m)|=O(r\sigma^{-\gamma})\). The sum of normalized squared Hilbert–Schmidt bounds for this list is
\[
       O\left(s^{-3}(JL)^{-2\theta}r^2\sigma^{-2\gamma}
                     \frac{s^2JL}{r}\frac{\delta^2}{r}\right)
            =O(\sigma^{1-2\gamma-4\eta}).
\]
The exponent is strictly positive, enough for all logarithmic multiplicities.

On the antipodal lists all contributing shifts have normalized radius \(>.99\) and in fact \(>1.7\) for small \(\sigma\). We may use \(V_{\rm long}\) there. The scalar differences use just left and right diagonal multiplications of bounded norm. Thus (I18) gives sizes
\[
        O\left((JL)^\eta\min(P^{-1/4},\sqrt{P/\max(J,L)})\right)
                      \lesssim P^{-.1}\max(J,L)^{-.08}.
\]
For the last inequality split at \(\max(J,L)=P^{3/2}\). The estimate sums with every positive power, so by (N4) it remains to get \(o(1)\) at each fixed \(P,J,L\).

At such fixed scales keep a whole polynomial \(V_i(y/k)\) on every pair matching its bin to angular accuracy \(O(\sigma)\) at the direction of \(m-l\), with the constant chosen to cover all contributing bins. In fact \(k(m-l)+O(k\sigma)\) lies at radius between 1 and 5. By cutoff supports this gives the same blocks. There are boundedly many bins per pair, pairs per bin and partners per direction with bounds now depending on \(P\), as in (I18). We can drop pairs with zero scalar difference first. Then all retained \(e_i\) belong to \(S[h^\gamma]\) or its opposite, since \(m,-l,e_i\) are within \(O_P(\sigma)\) of each other.

Use the **plus** sign of (I15) with \(\Omega=M s\) for any fixed \(M\ge40\max(J,L)\). Use \(e=e_i\) in (I16) for this bin. The error (I17) applies with \(a=O_P(\sigma)\), by using separate entries and summing by Cauchy–Schwarz, since the multiplicities are bounded. In particular the enlarged angular arcs of length \(O_P(\sigma)\) in the derivative estimate overlap boundedly. With \(\sum_{i,m,l}\|V_i\|_2^2=O_P(\delta^2)\), after integrating with the Schwartz time weight, the normalized trace size of the error is bounded by
\[
 C_{P,J,L}\frac{\delta^2}s
      \left(\frac1{\Omega}+\frac{\sigma^2}{\Omega^2}
                                      +\frac{\sigma^4}{\Omega^3}\right)^{1/2}
                  \le C'_{P,J,L}/\sqrt M.
\]
Replace the two exterior translations as just before (I19), keeping the scalar phases at the centers. Each difference at a cutoff has norm at most \(C_P |t|s\) by the multiplier support. For the other cutoff use (U5), with its translation, and the unchanged mean norm of \(\beta_{e_i}^2 V_i(y/k)\) in the middle. Thus the normalized squared Hilbert–Schmidt estimate at time \(t\) is bounded by \(C_{P,J,L}s^{-3}(|t|s)^2\sigma s\delta^2\). Here the two replacements can be made successively. Average the norm to obtain size \(O_{P,J,L}(1/M)\), including at exact antipodes.

The remaining multiplier from (I19), written back in the periodic \(x\) variable, is
\[
     F_{i,m,l}=\int \Omega v_0(\Omega t)
              \exp\big(it(\mathcal L_{i,k}/k-2e_i\cdot(m-l))\big)
                       V_i\,dt
\]
where \(v_0\) is the Schwartz function called \(v\) in (I15). Indeed \(D_y=D_x/k\) under the identification and \(B_\sigma(y)=B(x)\). Since \(2e_i\cdot(m-l)=4+O_P(\sigma^2)\) by the unit vector identities, the spectral support of the averaging function gives
\[
              \|F_{i,m,l}\|_2\lesssim\|E_{i,k}(C_{P,M})V_i\|_2 .
\]
By (N9) of [complexity.md](complexity.md), using (U5) on each side, each entry has unnormalized trace norm \(O_{J,L}(\sigma s\|F_{i,m,l}\|_2)\). The total normalized trace size tends to zero for fixed \(M\), by (F5) and \((\sigma/s)\delta/\sqrt h=O(1)\). Taking \(M\) arbitrarily large proves smallness of the fixed list. More explicitly one can take \(M\to\infty\) sufficiently slowly along the sequence, and retain finitely many lists growing sufficiently slowly, using the summable bounds on the remaining tails. This justifies the use of (N4).

### 4.2 At least one high scale

The two high labels \(J=L=U\) cost \(O(\delta/(sU))=o(1)\) in norm. With one high label and the other \(L<U\), the norm bound is \(O(L^{-\theta}\delta/(s\sqrt U))=O(L^{-\theta})\). Thus it suffices to prove smallness at fixed \(L\) in the bilinear form. Take the high label on the left by adjoint symmetry. Choose
\[
                 2\gamma<\xi<\xi'<1,\qquad
                  a=\sigma^\xi,\qquad r=\sigma^{\xi'} .
\]
The distant part of \(\Pi_U Z\) in component 0 with \(\big||p|-1\big|>r\) has norm \(O(\sqrt U(s+\delta)/r)\|f\|=o(1)\|f\|\) by the equation bound for \(w\). All other high inputs synthesize to momenta with \(\big||p|-1\big|\le r\), since \(4\sigma<r\).

Split \(V\) smoothly at frequencies \(a\) using \(\chi(D/a)\). For the slow part the commutator has unscaled norm \(O(a\delta\sigma^{-2\gamma})\) by the gradient bound \(O(a\delta)\) and the first absolute moment of the kernel of \(b(D)\). For this moment put \(L_0=\sigma^{-\gamma}\). On \(|z|\le L_0\) use Cauchy–Schwarz with the \(L^2\) norm of the kernel, \(O(1)\), obtaining \(O(L_0^2)\). On the complement use the \(L^2\) norm with weight \(|z|^3\), bounded by \(O(L_0^3)\) by Plancherel, times the norm of \(|z|^{-2}\) there, \(O(1/L_0)\). The factor \(1/(s\sqrt U)\) therefore still gives \(o(1)\).

For each remaining shift \(|q|\ge a\) only directions \(l\) with \(\big||l+q|-1\big|\le 2r\) are needed for near output. Such a shift is used for \(O(1+\sqrt{r/a}/\sigma)=o(1/\sigma)\) directions, by the cosine interval estimate including its endpoints. Indeed the cosine lies in an interval of length \(O(r/a)\), and changing the angle by \(u\) within a monotonicity half-circle changes the cosine by at least \(2u^2/\pi^2\). Use (U5) on the \(L\) side with the polynomial of allowed shifts for each \(l\). If \(b(D)\) occurs there, \(b P_l\) is still an allowed cutoff since \(\sigma^{1-\gamma}\le1\). The left physical restriction to the near annulus and its subsequent analysis have bounded operator norm. Summing the squared Hilbert–Schmidt estimates by input direction and using Parseval gives normalized bound
\[
               O(s^{-3}U^{-1}\sigma s L\delta^2)\,o(1/\sigma)
                         =o(1)\qquad(L\text{ fixed}).
\]
This proves (F8) by the dimension convention and the summable operator norm tail, taking a slowly growing truncation as above.

## 5. Finding a low state and translating the fiber (proved)

We show first that for some fixed \(M_1\ge1\) and some smooth \(b_0=b_{0,\sigma}\) with the hypotheses on \(b\) in §4 and \(0\le b_0\le1\),
\[
          \big\|b_0(D)\mathbf1_{[-M_1s,M_1s]}(\mathscr H)
                                      \big\|_{2,\tau}^2\ge s      \tag{F10}
\]
along a subsequence. Take \(b_0=1\) on \(\big||p|-1\big|\le.05\) with direction in \(S[h^\gamma/8]\), supported in \(\big||p|-1\big|<.1\) with direction in \(S[h^\gamma/2]\). For example convolve the indicator of \(S[h^\gamma/4]\) in angle with a nonnegative smooth integral-one kernel of radius \(h^\gamma/16\), and use a fixed radial cutoff.

If no fixed integer \(M_1\) works along a subsequence, choose \(M_1\to\infty\) so slowly that the left side stays below \(s\), and \(\sqrt{M_1s}=o(h^\gamma)\). Put \(g_1=M_1s\), \(L_1=\mathbf1_{[-g_1,g_1]}(\mathscr H)\). Use a new mesh scale \(s_0=g_1/D_0\), \(\sigma_0=\sqrt{s_0}\), with \(D_0>1\) a large fixed constant. At this scale \(\delta/\sigma_0^{3/2}\to0\). Write \(T_0\) for synthesis on this mesh and \(\Pi_*\) for its low directional projection at energy \(s_0\) as in (U9), restricted further to directions within \(\sigma_0\) of \(S\). There are \(\gtrsim d/\sigma_0\) such directions by nearest-point covering. For small enough \(\sigma\),
\[
       b_0(D)T_0\Pi_*=T_0\Pi_* .
\]
The compression \(\Pi_*T_0^*T_0\Pi_*\) has trace \(O(s_0)\) and trace of the square \(\gtrsim_d s_0\). Indeed in (U9) retain the diagonal blocks just of the selected directions. Each free rectangle contributes \(\gtrsim \sigma_0 s_0\), and the sum of the absolute error bounds over all directions is \(o(s_0)\) by the calculation following (U9), with \(\sigma=\sigma_0\) there. Thus some fixed \(b_*>0\) depending only on \(d\) gives integrated dimension at least \(b_*s_0\) in eigenvalues \(\ge b_*\), since this is a positive contraction. These bounds do not depend on \(D_0\).

But \(\|L_1 T_0\Pi_*\|_{2,\tau}^2\le\|L_1 b_0(D)\|_{2,\tau}^2<s=o(s_0)\). Impose the condition that \(L_1T_0\) have norm \(o(1)\) on the remaining compression inputs by removing \(o(s_0)\) dimensions in the integrated bound, using a slowly decreasing singular value threshold. For \(f\) in this input space use
\[
        v=s_0\mathscr H^{-1}(1-L_1)T_0 f
\]
with inverse on the complement. Then \(\|v\|\le\|f\|/D_0\). Apply (D5) in [density.md](density.md) at \(s_0\), with its projection \(Q_2\) further restricted to \(\Pi_*\). It costs only another \(o(s_0)\) in integrated dimension. A unit \(f\) remains on some fiber, giving
\[
  b_*\le\|\Pi_*T_0^*T_0 f\|
       \le (1+16)\|v\|+o(1)\le17/D_0+o(1).
\]
Indeed \(\mathscr H v/s_0=(1-L_1)T_0 f\) and the directional generator on \(\Pi_*\) has norm at most \(s_0\). This contradicts the choice \(D_0>34/b_*\), proving (F10).

Return to \(\sigma,s\), fixing \(M_1\) from (F10). Along this subsequence the projection in (F10) has integrated dimension \(O(s)\). To verify this, if the ratio to \(s\) tends to infinity on a subsequence, enlarge \(M_1\) to numbers tending to infinity more slowly than that ratio, with the enlarged radius still tending to zero. This contradicts (D1) in [density.md](density.md) for the enlarged windows. We can replace \(b_0\) by a cutoff to an arbitrarily thin **fixed** annulus about the unit circle, multiplying by a function identically 1 on a smaller such annulus. The loss in the squared norm is \(o(s)\) since on this spectral subspace \(\|(|D|^2-1)v\|\le(M_1s+\delta)\|v\|\).

Take \(0<r_1<\min(.01,c/(32M_1))\), and choose the last annulus sufficiently thin to cover by finitely many balls of radius \(r_1\) centered at unit vectors \(n\). Multiply the new \(b_0\) by separate smooth real cutoffs bounded by 1 on these balls, supported there, whose squares sum to at least 1 on the annulus. This can be done by using a covering with half the radii. One such product \(b\) has the squared norm in (F10) at least \(c_2s\) along a subsequence, with \(c_2>0\). We may keep \(n\) fixed. Thus for some \(\kappa>0\) independent of the following subdivision, a spectral slice of \(\mathscr H\) with midpoint \(a_1 s\), \(|a_1|\le M_1\), radius at most \(\tau_1s\), has a subspace of integrated dimension \(\gtrsim_{\tau_1}s\) on which
\[
                       \|b(D)v\|\ge\kappa\|v\| .
\]
In detail, subdivide the window disjointly into finitely many such slices, with \(\tau_1>0\) fixed. On each compress \(b(D)^2\) and keep eigenvalues at least \(\kappa^2\). The smaller eigenvalues contribute to the trace in total at most \(\kappa^2 O(s)\le c_2s/2\) if \(\kappa\) is sufficiently small. The eigenvalues are at most 1, proving the assertion by selecting a slice. This slice is selected for the integrated count, the same for all fibers at each contrast.

Now choose \(\tau_1<c\kappa/32\). With the chosen \(v\) as the variable fiber input, put
\[
   q_0=-a_1 s n/2,\qquad
   \mathscr H'=\mathscr H+2q_0\cdot D+|q_0|^2,\qquad
                    w=s(\mathscr H')^{-1}b(D)v .
\]
The prime corresponds exactly to translating the fiber momentum by \(q_0\), identifying reciprocal coefficient lists. The inverse bound is valid almost everywhere since translation preserves null sets and the fiber family repeats up to relabeling. Thus \(\|w\|\le(4/c)\|b(D)v\|\). Also \(\|Dw\|\lesssim_c\|v\|\) by the equation for \(\mathscr H'\) and its free diagonal. In particular \(\|\mathscr H w\|\lesssim_{c,M_1}s\|v\|\), so both \(v,w\) meet the conditions of (F8) as linear images on the chosen subspace. Take \(\zeta\) smaller than its integrated dimension lower constant, leaving a unit \(v\) on some fiber. Move \(\mathscr H'\) to the other side of the inner product to get
\[
 \begin{split}
       s\|b(D)v\|^2
       &=\langle w,b(D)(\mathscr H-a_1s)v\rangle
              +\langle w,[\mathscr H,b(D)]v\rangle\\
       &\quad+\langle w,(a_1s+2q_0\cdot D+|q_0|^2)b(D)v\rangle .
 \end{split}
\]
The three terms in modulus sum to at most
\[
       \frac4c\|b(D)v\|\tau_1s +o(s)
          +\frac4c(M_1r_1+o(1))s\|b(D)v\|^2 .
\]
Here \(|1-n\cdot p|\le r_1\) on the support of \(b\). Divide by \(s\|b(D)v\|^2\ge s\kappa^2\). The right side is at most \(1/4+o(1)\), a contradiction. This proves (F1) and all stated consequences.

**Numerical.** [share.py](scripts/share.py) and its [output](output/share.txt) sample the dyadic powers, angular counts, projection estimates, cutoffs, count comparisons and translated fiber identity. The imported estimates have tests in the respective files. The argument here uses no numerical premise.
