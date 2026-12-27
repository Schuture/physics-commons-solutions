# A count down to widths just above the square of contrast

**Proved.** For one medium, the global inverse-cube bound up to logarithms extends down to a width threshold \(C\epsilon^2\log^2(2/\epsilon)\). This is a smaller power scale than the previous \(\epsilon^{3/2}\) times a logarithmic factor. The main change is to cover the whole energy circle by small sectors, with a separate axial coordinate for each pair of groups of sectors. In particular there is no need to approximate the effect of exiting a single strip by a free resolvent. We use the idea of changing coordinates in the supplied `wg2-upper/uniform.md` §§1,10–11. Here the number of sectors can grow as an inverse power of contrast. Pairing the sectors one at a time in the error estimates would be too expensive. We prove estimates for the entire change of coordinates at once. The angular endpoint average and an axial translation together remove a logarithm from its squared cost. The status **proved** applies through §6.

## 1. Statement and normalization

Use \(N(w)\) for the number of gaps of relative width at least \(w\) in any **one** of the spectra TM, TE or their union for a single medium, over the whole positive axis. Take
\[
   \epsilon=\delta/(2+\delta),\qquad
          0<\epsilon\le2^{-2000000},\qquad \ell=\log_2(2/\epsilon).
\]

**Theorem K.** For \(2^{1200}\epsilon^2\ell^2\le t\le\epsilon\),
\[
                     N(2^{14}t)
                       \le2^{1800}\frac{\epsilon^4\ell^4}{t^3}.
                                                                    \tag{K1}
\]
In particular put \(t=2^{-14}\lambda_*\epsilon^{4/3}\). For \(2^{1214}\ell^2\epsilon^{2/3}\le\lambda_*\le1\) we have
\[
       N(\lambda_*\epsilon^{4/3})
           \le 2^{2200}\lambda_*^{-3}\log_2^6(2/\lambda_*) .
                                                                    \tag{K2}
\]
Indeed for \(\lambda_*\le\epsilon^{1/40}\) use \(\ell\le41\log_2(2/\lambda_*)\) in (K1), and otherwise use Theorem G of [count.md](count.md). We do not assume any bound on the number of smaller gaps. It suffices to prove the counts for arbitrary finite lists with the given lower width bound.

Group the midpoints by
\[
        E_0\le\lambda_{\rm mid}<(1+1/32)E_0,\qquad
            E_0=(1+1/32)^l,\qquad s=\lambda_{\rm mid}/E_0-1 .
\]
Use the normalization of [NOTES.md](NOTES.md) §2 at \(E_0\), working in this group's momentum coordinates throughout. Use its full integrated trace \(\mathcal T\), and the transverse trace and the norms of [strip.md](strip.md) §1. We abbreviate an integrated rank as \(\mathcal T(\operatorname{rank}X)\), meaning the integrated trace of the range projection.

In each fiber compress to the annulus
\[
            \big||\xi|^2-1-s\big|\le .01
\]
and to the parallel component for TE. Identify that component with scalars using \(R(\xi)=\xi/|\xi|\), and use \(R=1\) in TM. On this compression the matrix is
\[
           C=|\xi|^2-1-s-\epsilon(1+s)R^* V R .
\]
At a gap midpoint in our list, on every fiber,
\[
                     \|Cx\|\ge 2^{11}t\|x\|.                    \tag{K3}
\]
To see this take either applicable polarization. In the whole pencil the lower bound at \(1+s\) is at least \((1-\epsilon)2^{13}t\) by the residual argument of (3) of NOTES.md. The added zero for TE is immaterial. Off the compression the diagonal has modulus \(\ge .01\), including on the perpendicular component. The perturbed complementary compression has inverse norm at most 200 by a geometric series. Add to \(x\) the vector there canceling the outside residual. The new norm is at least \(\|x\|\) and the feedback into the annulus costs at most \(800\epsilon^2\|x\|\). This proves (K3).


## 2. Angular intervals and common coordinates

Set
\[
 h_0=2^{800}\epsilon^2\ell^2/t,\qquad
 h=\frac{2\pi/256}{\lceil(2\pi/256)/h_0\rceil},\qquad g=2^{28}\epsilon .
\]
Thus \(h_0/2\le h\le h_0\le2^{-400}\) and \(h\ge2^{799}\epsilon\). Divide the circle into sectors at angles
\[
                 \theta_j=jh+U_jh,\qquad
        U_j\ \text{independent uniform on }[-1/8,1/8]
\]
for \(0\le j<2\pi/h\), using circular order. Include only one of each pair of coincident boundary assignments. Group successive sectors in 256 groups with the same number in each. Write \(w_G\) for the unperturbed central unit vector of group \(G\). Every direction in it has angular distance at most .013 from \(w_G\).

For each ordered pair of groups \(G,H\), possibly equal, choose a chart, meaning fixed orthogonal coordinates \((p,z)\) in the plane. Choose the axial direction to bisect \(w_G\) and the nearer of \(w_H,-w_H\), resolving ties either way. In case \(-w_H\) was chosen and its angle with \(w_G\) is \(\le.1\), rotate the axis by .2 radians. For every sector of either group the axial sign \(\sigma\) is constant. On the unit circle the absolute axial cosine is \(\ge.68\) since the angle up to sign is at most \(\pi/4+.013\). Even on the annulus we have \(|p|\le.74\), by the sine bound at that angle and \(1+s+.01<1.042\).

Project each sector \(i\) on the circle of radius \(\sqrt{1+s}\) to its transverse interval. Let \(I_i\) be this interval **shortened by \(g\) at both ends**. The physical sector of the annulus is \(J_i\). Write \(\sigma_i\) for its axial sign. The projected interval has absolute derivative between .68 and 1.02 with respect to angle, meaning the derivative of the transverse coordinate on the circle. Thus \(I_i\) has length in \([.4h,2h]\). Within a group and also across the two groups if the signs are equal, all unshortened projections of distinct sectors have disjoint interiors, since the circle is a graph on each sign. Each projected random endpoint before shortening has density \(\le8/h\), on a range disjoint in its interior from those of the other endpoints on that sign.

On each \(i\) take a copy of the cylinder \(|p|\le.76\) with all axial coordinates \(z\). As in [blocks.md](blocks.md), use
\[
 \begin{split}
  d_s(p)&=\sqrt{1+s-p^2},\qquad G_s=(2d_s)^{-1/2},\\
  R^0_\sigma(p)&=R(p,\sigma d_s(p)),\qquad A_i=\sigma_i z-d_s(p),\\
  M_i&={\bf1}_{I_i}(p)G_s R^0_{\sigma_i}(p),\\
  W_i&={\bf1}_{J_i}(\sigma_i z+d_s(p))^{-1/2}R(\xi),\\
  L_i&=A_i-\epsilon B_i,\qquad B_i=(1+s)M_i^* V M_i,\qquad
                            D_i=|L_i|+t,\\
  C_i^\#&=A_i-\epsilon(1+s)W_i^* V W_i .
 \end{split}                                                       \tag{K4}
\]
Maps \(M_i,W_i\) include extension by zero into the full momentum space with the physical number of components. The fractional power in \(W_i\) is only used on \(J_i\). We have \(\|B_i\|\le2\), and \(\|M_i\|,\|W_i\|\le1\). The sums of the respective maps from all the copies of **one** group still have norm \(\le1\) by disjointness. As operators on one cylinder, the free and perturbed operators in (K4) have the domains and finite windows of strip.md §1. In particular (U2) applies with \(H_i=\sigma_i L_i\), also on each strip \(I_i\), since its dependence on common \(z\) is additive. These statements and the measurability proofs there apply at the variable group and sector endpoints.

Let \(C_i\) be the physical diagonal block of \(C\) on \(J_i\), \(C_{ij}\) its off-diagonal blocks. The map \(Z_i\) multiplies the scalar physical coordinate by \((\sigma_i z+d_s)^{1/2}\) into the cylinder, supported in \(J_i\). Its norm and the norm of its inverse on this support are \(\le2\). The free factorization and \(W_iZ_i=R\) on the sector give
\[
 \begin{split}
 C_i&=Z_i^* C_i^\# Z_i,\qquad C_i^\# Z_i=W_i^* R C_i,\\
 C_{ij}&=-\epsilon(1+s)Z_i^*W_i^* V W_j Z_j\quad(i\ne j).
 \end{split}                                                       \tag{K5}
\]
On the complement of \(J_i\) in its cylinder \(C_i^\#\) is free.


## 3. Errors in going from the cylinders to the sectors

Fix one pair of groups. We use direct sums of the indicated copies, with the ranges of indices clear from the pair. In particular \(L,D\) are diagonal sums. Consider the block matrix
\[
   E_{ij}=\epsilon(1+s)D_i^{-1/2}
                   (W_i^* V W_j-M_i^* V M_j)D_j^{-1/2}.
\]
The following bounds hold for the whole rectangular matrix \(E\), and also if the groups agree and one keeps just its block diagonal:
\[
 \begin{split}
      E&=E_\infty+E_2+E_r,\qquad
              \|E_\infty\|\le 2^{60}\epsilon/\sqrt t,\\
      \mathbb E\big(\|E_2\|_{\mathcal T,2}^2+
                  \mathcal T(\operatorname{rank}E_r)\big)
                  &\le 2^{140}\epsilon^2\ell/h .                 \tag{K6}
 \end{split}
\]
Here the expectation is over the angles. Pinching to the diagonal does not increase the operator or squared 2-norm, by averaging diagonal signs or by orthogonality. For the rank part we specify why this variant works below.

### 3.1. A weighted estimate at the edges

We use spectral windows of widths \(a=t,2t,\ldots\) as in (U4), through the first \(a\ge1\). Write \(P_a^j\) for the corresponding projection of \(|L_j|\). The first window is \([0,t)\), each later one \([a/2,a)\). For
\[
       m=4\epsilon,8\epsilon,\ldots
          \quad\text{through the first }m\ge2^{-12},
\]
let \(S_{im}\) be the transverse set in the cylinder within \(2^{30}m\) of either **unshortened** projected endpoint of sector \(i\). Let
\[
               \Pi_{im}={\bf1}_{S_{im}}{\bf1}_{m/2\le |A_i|<m}.
\]
These multipliers can also act on vector entries. For a fixed transverse point,
\[
        \sum_i\mathbb E{\bf1}_{S_{im}}(p)\le2^{40}m/h,\qquad
                         \sum_i |S_{im}|\le2^{40}m/h.             \tag{K7}
\]
For the first use the disjoint density ranges and multiplicity at most two of each endpoint in the sum. For the second use the number of sectors \(\le 2\pi/h\). Each of the two scale lists \(a,m\) has at most \(4\ell\) terms.

We claim
\[
   \mathbb E\sum_{i,j,m} \frac1m
      \|\Pi_{im} V M_j P_a^j\|_{\mathcal T,2}^2
                                      \le 2^{60}a/h .            \tag{K8}
\]
First let \(a\ge\epsilon\). We have \(P_a^j\le 2 f_{3a}(A_j)\), where \(f_b(x)=b^2/(x^2+b^2)\). Indeed \(\|A_j P_a^j\|\le a+2\epsilon\) and the order argument of (9) in NOTES.md applies. Use this in the squared norm before unfolding the trace.

If \(a<\epsilon\), translate the base axial variable by \(|x|\le\epsilon/4\). The full trace is unchanged by such translation, by periodicity after relabeling. The shifted \(\Pi_{im}\) is bounded by the enlargement \(\Pi'_{im}\) using \(m/4\le |A_i|\le2m\), since \(m\ge4\epsilon\). The maps \(V,M_j\) are unchanged. Average the shifted \(P_a^j\) after replacing the output projection by that enlargement. Since \(\sigma_j L_j\) gains just \(x\), the average is at most
\[
         (4a/\epsilon){\bf1}_{|L_j|\le2\epsilon}
                         \le (8a/\epsilon) f_{4\epsilon}(A_j).
\]
This uses the scalar interval length in the spectral representation, then the same order inequality.

Put \(b=\max(a,\epsilon)\). Thus the cost in each case is bounded by unfolding the free projection estimate with input weight \((8a/b) f_{4b}(A_j)\) and output \(\Pi'_{im}\). For a transfer \(q\) out of \(\xi=(p,z)\), sum first over \(j\). Its strip restriction occurs at most once since \(p\in I_j\) and the input group has just one sign. Bound its squared multiplier by one. In the remaining expectation each \({\bf1}_{S_{im}}\) summed over \(i\) costs at most \(2^{40}m/h\), and at \(\xi+q\) the enlarged axial conditions overlap at most five times in \(m\), again with a single output sign. This cancels the \(1/m\) without a logarithm. The integral of \(f_{4b}(\sigma_j z-d_s(p))\) over the input cylinder is at most \(8\pi b\). Summing \(|V_q|^2\) proves (K8). In particular it also bounds the sum with \(j=i\) in the diagonal case, and with \(B_i P_a^i\) in place of \(V M_i P_a^i\) there at cost a factor four, by dropping the output multiplier \(M_i^*\).

### 3.2. Decomposition of \(W_i-M_i\)

On the common support the difference in the multipliers has length at most \(2^{16}\min(|A_i|,1)\), by the difference of the inverse square roots and the inequality
\[
      |R(\xi)-R^0_{\sigma_i}(p)|\le2|A_i|
\]
in TE. This follows by normalizing relative to the vector of length \(\sqrt{1+s}\). On \(|A_i|\ge2^{-12}\) the same multiplier bound holds everywhere. Call these terms the smooth error. Its product on the right by \(D_i^{-1/2}\) has norm at most \(2^{23}\). In fact on a window \(a\) it costs at most \(2^{16}\sqrt{2/a}(a+2\epsilon)\) by (K4), and the sum is bounded by two geometric series using \(\epsilon/\sqrt t\le1\). Add the high tail directly. On summing the maps from the copies, the norm increases by at most \(\sqrt2\), since the union of the supports of \(M_i,W_i\) has multiplicity at most two. Products in \(E\) containing a smooth error therefore go into \(E_\infty\), expanding one difference at a time and using the other unweighted map of norm at most two.

The remaining errors are mismatches of the indicators when \(|A_i|<2^{-12}\). Here the axial sign is correct and the momentum belongs to the annulus by \(|\,|\xi|^2-1-s\,|=|A_i||\sigma_i z+d_s|\). Radial projection to the circle of radius \(\sqrt{1+s}\) changes the transverse coordinate by at most \(3|A_i|\), by the same factorization. Thus a mismatch requires distance to a projected endpoint at most \(g+3|A_i|\). For \(|A_i|<2\epsilon\) discard the entire corresponding error by rank. Its integrated rank summed over \(i\) is at most \(2^{40}\epsilon^2/h\), by the transverse length, axial length \(4\epsilon\), unfolding, and at most \(2\pi/h\) sectors.

For the other mismatches the support at width \(m\) is contained in \(\Pi_{im}\). Write \(F_{im}\) for the multiplier of the error there, zero outside the actual mismatch, so \(|F_{im}|\le2\) and the supports at different \(m\) are disjoint. Define
\[
           Y_i x=(\sqrt m\,\Pi_{im} D_i^{-1/2} x)_m .
\]
The remaining weighted error is \(Y_i\) followed by the row of multipliers \(F_{im}/\sqrt m\). We split \(\bigoplus_iY_i\) as a part of norm \(\le2^{10}\) plus rank of expected integrated size \(\le2^{76}\epsilon^2\ell/h\), keeping the copies separate.

On input windows \(a\ge\epsilon\),
\[
   \|\sqrt m\,\Pi_{im}D_i^{-1/2}P_a^i\|
      \le\sqrt{2m/a}\min(1,6a/m).
\]
This uses \(\|A_i P_a^i\|\le3a\) and the lower bound \(m/2\) on the output. Both row and column sums of this numerical matrix are at most 128 by geometric summation. This bounds the norm by Cauchy–Schwarz. For the tail past the list simply use the disjoint \(m\)-supports. On windows \(a<\epsilon\),
\[
 \|Y_i P_a^i\|_{\mathcal T,2}^2
   \le\frac{16}{a}\sum_m\frac1m
       \left(a^2\|{\bf1}_{S_{im}} P_a^i\|_{\mathcal T,2}^2+
             \epsilon^2\|\Pi_{im} B_i P_a^i\|_{\mathcal T,2}^2\right).
\]
Indeed insert \(A_i=L_i+\epsilon B_i\) after using the lower bound on \(|A_i|\). Use \(\|{\bf1}_{S_{im}}P_a^i\|_{\mathcal T,2}^2\le2a |S_{im}|\) from (U2). With (K7) this first cost sums, over \(i,m,a\) with \(a<\epsilon\), to at most \(2^{52}\epsilon^2\ell/h\) by geometric summation in \(a\). For the other term use (K8) on each \(a\), with the factor four. Squared norms add over the disjoint input windows. Cutting the sum of low windows at singular value one proves the asserted rank split.

### 3.3. Completion of (K6)

In expanding the difference with the smooth errors already accounted for, we have one mismatch and one \(M\), in either order, or two mismatches. For one mismatch we can discard the input beyond the last spectral window on the model \(M\) side into \(E_\infty\), since its weighted norm there is at most one, and the whole weighted mismatch has norm \(\le4/\sqrt t\). Apply the two rank removals in §3.2. For either removal the rank cost is paid per factor, summed over sectors, **also** if only the diagonal blocks are retained. In the latter case each removed factor with sector index \(i\) occurs only in the block with that index. In the full matrix the rank of the corresponding product using the removed map from all the copies is bounded by the sum of the ranks. These arguments use no bound on the norms of the removed pieces.

For one remaining mismatch pull out the bounded part of the sum of the \(Y_i\)'s. What remains on the corresponding side is the column of multipliers \(F_{im}^*/\sqrt m\) or its adjoint. Its product with \(V\) and the model factors on the other side has expected squared norm, including their weights, bounded by
\[
        \sum_a\frac8a\,\mathbb E\sum_{i,j,m}
                     \frac{\|\Pi_{im} V M_j P_a^j\|_{\mathcal T,2}^2}{m}
                      \le2^{66}\ell/h .
\]
Here use \(|F_{im}|\le2\), (K8) and orthogonal input windows.

For two remaining mismatches take out both bounded factors. For fixed \(m,n\) the squared norm between the two remaining lists of multipliers with \(V\) in between is bounded by
\[
                     \frac{2^{50}}{h}\frac{\min(m^2,n^2)}{mn}.
\]
Indeed the list of \(F_{im}\)'s without \(1/\sqrt m\) has operator norm at most four by the support multiplicity and integrated squared norm at most \(2^{44}m^2/h\) by (K7) and the axial lengths. Use the ideal inequality on the smaller side. Sum over the orthogonal \(m,n\) rectangles, costing at most \(2^{56}\ell/h\). These estimates still hold on the diagonal by pinching the final bounded and squared-norm pieces. Restoring the bounded factors and \(\epsilon(1+s)\), taking the triangle inequality and including the ranks gives (K6).


## 4. A necessary amount of interaction in the models

For the cylinders in each chart let \(K_{GH}\) be the matrix of the following blocks with \(i\in G,\ j\in H,\ i\ne j\), set to zero on the block diagonal:
\[
       \epsilon(1+s)D_i^{-1/2}M_i^* V M_j D_j^{-1/2}.
\]
Let \(P_i\) keep just the spectral windows of \(|L_i|\) from §3.1. Use \(P\) for the sums of these projections on either group, including all their free parts. We claim at a midpoint subject to (K3) that
\[
           \sum_{G,H}\mathbb E\|P K_{GH} P\|_{\mathcal T,2}^2
                                           \ge2^{-200}t.         \tag{K9}
\]

### 4.1. Diagonal dimensions

In any chart the block diagonal version of (K6) gives the estimate for \(D^{-1/2}(L-C^\#)D^{-1/2}\) on a group. We may also take the three pieces in (K6) block diagonal, by the proof. Cut the squared-norm piece at \(1/16\), adding the rest to the rank term. Then the operator left has norm at most \(1/8\), since \(2^{60}\epsilon/\sqrt t\le2^{-540}/\ell\). The rank cost in integrated expectation is at most \(2^{150}\epsilon^2\ell/h\).

Use the chart \((G,G)\) for each group. In (U5) take the low trial vectors from \(|L_i|<t\) supported on \(I_i\), an invariant strip. On the other side \(C_i^\#\) has its free complement off \(J_i\). The trial vectors are automatically orthogonal to this complement's small window \(|A_i|<4t\). In fact there are no such free points with \(p\in I_i\) outside \(J_i\), since the transverse margin \(g\) exceeds \(12t\), by §3.2. The dimension argument of (U5) therefore counts only the part on \(J_i\) in the \((-4t,4t)\) window of \(C_i^\#\), with just the rank cost above. By (K5) its image under the inverse of \(Z_i\) has \(\|C_i x\|<16t\|x\|\) on nonzero vectors. Thus the dimension of this image is bounded by the corresponding spectral count of \(C_i\), by intersection with the orthogonal complement of that window. The trial dimensions integrate to \(2t |I_i|\) by (U2). For \(C_d=\bigoplus C_i\) this proves
\[
     \mathbb E\mathcal T({\bf1}_{(-16t,16t)}(C_d))
                 \ge 2t\cdot .4h\cdot(2\pi/h)
                      -256\cdot2^{150}\epsilon^2\ell/h\ge2t .    \tag{K10}
\]

### 4.2. Changing weights in the cross terms

For one of the two groups in any of its charts use
\[
       D^p=|C_d|+t,\qquad T=D^{1/2}Z(D^p)^{-1/2},
\]
where the operators are restricted to the group and \(Z=\bigoplus Z_i\). Here (K6) on the diagonal applies in this chart as well, since the proof used only its geometric bounds. We show that \(T\) can be reduced to norm \(2^{12}\) at an expected integrated rank cost \(\le2^{180}\epsilon^2\ell^2/h\). All products involving \(Z\) are well defined as it lands in bounded momentum sets.

Use the decomposition
\[
 D^{-1/2}(L-C^\#)D^{-1/2}=E_\infty+E_2+E_r
\]
after the cutoff at \(1/16\) as in §4.1. Divide the inputs by \(|C_d|\) into windows of widths \(a\) as in §3.1, exhausting the input since \(\|C_d\|<1\). In each window impose \(E_r T x=0\). These linear constraints cost the rank bound from §4.1 times at most \(4\ell\). Write \(Q_a\) for the orthogonal projection onto the subspace left in the window. For \(x=Q_a x,\ v=(D^p)^{-1/2}x,\ D(a)=|L|+a\), we have
\[
 \begin{split}
 \|D(a)^{1/2}Zv\|
   &\le\|D(a)^{-1/2}LZv\|+\sqrt a\|Zv\|\\
   &\le4\sqrt a\|v\|+\tfrac18\|Tx\|.
 \end{split}
\]
Indeed \(C^\# Zv=W^*RC_dv\) in the diagonal notation of (K5), and the difference of the two central matrices contributes \(D(a)^{-1/2}D^{1/2}(E_\infty+E_2)Tx\). As \(\|Tx\|\le\|D(a)^{1/2}Zv\|\), we get \(\|TQ_a\|\le20\).

Use output windows \(P_b\) of \(|L|\) with the same widths but including the unbounded tail in the last one. For \(b\le a\) the block \(P_b TQ_a\) has norm \(\le 8\sqrt{b/a}\) directly, using \(\|Z\|\le2\) and \(\|P_bD^{1/2}\|\le\sqrt{2b}\). The last output window with tail, if paired with equal \(a\), uses the preceding bound 20 instead. For \(b>a\), insert \(L^{-1}L\) after \(P_b D^{1/2}\) on its output space. As
\[
      \|P_bD^{1/2}L^{-1}\|\le\sqrt{6/b},
                     \qquad \|P_b D L^{-1}\|\le3 ,
\]
the term from \(C^\# Zv\) has norm \(\le32\sqrt{a/b}\) and that from \(E_\infty\) costs at most \(60\|E_\infty\|\) per block. These pieces give a norm \(\le2^{10}\) overall. Indeed the matrix of bounds has row and column sums at most
\[
              32\big(1+2\sum_{j\ge1}2^{-j/2}\big)
                     +240\ell\|E_\infty\|<2^{10}.
\]
For the last piece, with \(E_2\), add squared norms over the orthogonal rectangles. For each fixed \(a\), summing over \(b>a\) costs at most \(9\|E_2 TQ_a\|_{\mathcal T,2}^2\le3600\|E_2\|_{\mathcal T,2}^2\). Thus a singular cutoff at one of this entire last piece costs at most \(2^{160}\epsilon^2\ell^2/h\) in expected integrated rank by (K6). This proves the reduction of \(T\). The use of squared norm here avoids multiplying the threshold in the diagonal cutoff by an inverse logarithm.

### 4.3. Proof of (K9)

The physical interaction
\[
       (D^p)^{-1/2}(C-C_d)(D^p)^{-1/2}
\]
on any group pair is the negative of \(K_{GH}\) plus its model error, between the two maps from §4.2 (the left one adjointed), by (K5). More explicitly it is
\(-T_G^*(K_{GH}+E_{\rm off})T_H\), with \(E_{\rm off}\) the error (K6) excluding identical sectors. When \(G=H\) subtract the diagonal estimate from the full one, at most doubling each norm and adding the ranks. Replace each \(T\) by its norm part, accumulating the rank costs. Replacing \(K_{GH}\) by \(PK_{GH}P\) costs at most \(8\epsilon/\sqrt t\) in operator norm before the outside maps. Indeed disjointness within each group bounds the unweighted interaction by \(4\epsilon\), including the possible subtraction of the diagonal. Take the high projection first on the left and then on the right.

Cut the squared-norm error and the remaining model \(PK_{GH}P\) separately at \(2^{-50}\), paying rank bounded by \(2^{100}\) times each squared norm. After the outside maps the remaining norm per pair is at most
\[
        2^{24}\big((8+2^{61})\epsilon/\sqrt t+2^{-49}\big)
             \le 2^{-24}.
\]
The total norm is then \(\le2^{-8}\) even by adding over the \(2^{16}\) pairs. The total expected integrated rank cost is at most
\[
     2^{280}\epsilon^2\ell^2/h+
             2^{100}\sum_{G,H}\mathbb E\|PK_{GH}P\|_{\mathcal T,2}^2 .
\]
The same norm and rank bounds apply with \(|C_d|+16t\) in place of \(D^p\) by multiplying by contractions. By (U5) at \(16t\) with diagonal \(C_d\), this rank cost must be at least \(2t\) by (K10) and the empty \((-64t,64t)\) window in (K3). The first term costs less than \(t/2\), proving (K9).


## 5. Averaging on pairs of sectors

We use (B2),(B6) of blocks.md with the physical vector factors of (K4), on the strips \(I_i,I_j\). Their complements are free, and the model signals are zero there. Use one ordered group pair and a pair of spectral widths \(a,c\), \(M=\max(a,c)\). With \(H_i=\sigma_i L_i\) restricted to \(I_i\), take
\[
 X=(1+s)M_i^* V M_j,\qquad
 \mathcal A Y=\pm(H_iY-Y H_j),\qquad
                 P_M=M\|(\mathcal A+iM)^{-1}X\|_2^2 .
\]
The sign is freely chosen for real parameters. In the kernel space \(p\in I_j\) is the input and \(p'=p+u\in I_i\) the output at transfer \(q=(u,v)\). Thus the diagonal is \(\pm(v-\sigma_i d_s(p')+\sigma_j d_s(p))\). The remaining terms act by left and right multiplication as in blocks.md §3. That proof of (B6), using (U2) and the exponentially weighted time average, bounds the squared full 2-norm of the spectral rectangle for this sector pair by \(40\epsilon^2 P_M\).

Write \(\alpha,\beta\) for the transverse centers of \(I_i,I_j\), \(d_1,d_2\) for their lengths, and
\[
                 B_0=\int_{I_j}\sum_{q:p+u\in I_i}|V_q|^2\,dp .
\]
For the opposite signs define the group mass, in this chart and energy group, by
\[
                     m_l^{GH}=\sum_{.1\le|u|\le.8}|V_q|^2 .
\]
With axes fixed, \(\sum_l m_l^{GH}\le512\) by Parseval and \(2\log8/\log(1+1/32)<511\), as in (B3).

For any fixed \(s\), the following bounds on the densities of projected endpoints hold.
* For ordered pairs with no common endpoint, summed over the allowed sector indices of the two groups, the density in \((\alpha,\beta,d_1,d_2)\) is at most \((8/h)^4\). For a single pair this is the independent endpoint bound of §2, since passage to lengths and centers has Jacobian one and the shortening just translates endpoints. For fixed \(s\) the unshortened endpoints recover the sector indices by their disjoint ranges within the respective signs, so the densities do not add on a common open set.
* For sectors sharing an endpoint the signs must be the same. Their unshortened projections have that same endpoint \(b\). With one of the two transverse orders fixed, the summed density of \((b,d_1,d_2)\) is at most \((8/h)^3\) by the same argument. The shortened intervals stop at \(b-g\) and begin at \(b+g\). Nonadjacent intervals of the same sign are separated by at least \(.4h\).

### 5.1. Analytic estimates used for these densities

As in blocks.md §4, identify spaces by translating \(p,p'\) by a common amount when both centers change together. This leaves differences and the convolution actions fixed. For complex continuations of the real-axis multipliers use the transpose instead of conjugating the varied arguments in any left or right actions. The following bounds suffice:
\[
 \begin{split}
       |X_q(p)|&\le 2^{10}|V_q|,\qquad
               |\partial_s X_q(p)|\le 2^{14}|V_q|,\\
       \operatorname{Re}\frac1{2d_s(p)}&\ge .30,\qquad
      \operatorname{Re}\partial_p\frac p{d_s(p)}\ge .25
                          \quad\text{for real }s\text{ in the latter}.
 \end{split}                                                       \tag{K11}
\]
Use \(|\operatorname{Re} p|\le .80,\ |\operatorname{Im}p|\le .01,\ |s|\le .1\). Indeed \(|s-p^2|\le .741\), \(\operatorname{Re}(1+s-p^2)\ge .26\), \(|\operatorname{Im}(1+s-p^2)|\le .116\), and the root is positive at the real arguments. For the energy derivative bound use \(|d_s|\le1.33\) and \(|\arg d_s|\le .22\). For real \(0\le s\le1/32\), \(\partial_p(p/d_s)=(1+s)/d_s^3\), with \(|d_s|\le1.03\) by the real and imaginary parts and \(|\arg d_s|<.03\). The vector multipliers \(G_s R^0_\sigma\) have length at most 5 and their derivatives in either parameter have length at most 64, by the formulas with \(|d_s|\ge.5,\ |1+s|\ge.9\). This gives the first line and bounds the derivative in operator norm of the two potential terms in \(\mathcal A\) together by \(2^{14}\epsilon\). All continuations are bounded analytic perturbations of the same real diagonal \(\pm v\) by the convergent local multiplier series. Thus (B2) applies as soon as we verify the signed imaginary part. We will integrate in a real translation variable on short intervals by taking the complex disk with the same center and twice the half-length.

### 5.2. Equal signs

For fixed lengths and relative position integrate in the common translation of the two intervals, using coordinates \((\alpha-\beta,\beta)\) in the nonadjacent case, or \(b\) in the adjacent case. Use all translations keeping the strips in \([-.74,.74]\). Divide that range into at most \(2^{14}\) intervals of length \(\le .001\), so (K11) holds on the disks. On each pair the sign of \(u=p'-p\) is fixed and \(|u|\ge2g\). At each complex translation the real part of the derivative of the free diagonal in this variable is up to sign
\[
              \operatorname{Re}\big(p'/d_s(p')-p/d_s(p)\big).
\]
The common imaginary part and (K11) give the desired sign and a lower bound \(|u|/4\) in modulus. Choose the sign accordingly. The \(2^{14}\epsilon\) allowance leaves \(D=|u|/8\) in (B2), by integrating vertically. Applying it on all translation intervals bounds the integral of \(P_M\) in this variable by
\[
                     2^{46}\int_{I_j}
                      \sum_{q:p+u\in I_i}|V_q|^2/|u|\,dp .       \tag{K12}
\]
The right side is independent of the common translation.

For adjacent sectors the input length for each transfer is at most \(|u|\) since it crosses the endpoint. Integrate the lengths, at cost \(4h^2\), and multiply by the summed density \((8/h)^3\) and the two orders. For nonadjacent sectors and a given \(u\), the difference \(\alpha-\beta\) must be within \(2h\) of \(u\), the input length is at most \(2h\), and \(|u|\ge.4h\). Integrate these lengths together with \(d_1,d_2\) and multiply by \((8/h)^4\). Summing \(|V_q|^2\le1\) in the sense of Parseval yields
\[
                \mathbb E\sum_{i\ne j,\ \sigma_i=\sigma_j}P_M
                                                  \le 2^{70}/h . \tag{K13}
\]
Here and in the next estimates the sectors belong to the fixed ordered pair of groups.


### 5.3. Opposite signs

Put \(z_0=(\alpha+\beta)/2,\ r=(\alpha-\beta)/2\), so the Jacobian from these variables is two. In the range \(|z_0|\ge 8h\) use dyadic groups \(R\le|z_0|\le 2R\) starting at \(R=8h\), splitting by the sign of \(z_0\). At fixed \(r,d_1,d_2\), integrate \(z_0\) on such an interval where the transverse strips are within \([-.74,.74]\). Subdivide into at most \(2^{14}\) intervals of length at most \(\min(.001,R/4)\). On the complex disks we have \(|\operatorname{Re}(p+p')|\ge R\), since the center sum at the midpoint is of magnitude at least \(2R\), the two half-lengths together are at most \(2h\), and the real shift of the sum costs at most \(R/2\). Now the derivative of the free diagonal is up to sign \(p'/d_s(p')+p/d_s(p)\). For any fixed common imaginary part the real part of \(p/d_s(p)\) is odd in the real part of \(p\). Thus we can choose the sign for real part of the derivative at least \(R/4\) by (K11). This gives (B2) with \(D=R/8\), hence a bound \(2^{46}B_0/R\) on the integral.

We have \(\int B_0\,dr\le4h^2\) over all real \(r\) at fixed lengths. Indeed the input length is at most \(2h\) for each \(u\) and \(|2r-u|\le2h\). Integrate also in the two lengths, use the density \((8/h)^4\) and Jacobian, and sum the two signs and the reciprocal dyadic series. This proves
\[
         \mathbb E\sum_{\sigma_i\ne\sigma_j,\ |z_0|\ge8h}P_M
                                                \le 2^{70}/h.    \tag{K14}
\]

When \(|z_0|<8h\), every occurring transfer satisfies \(.1\le |u|\le.8\). To check this, represent the two centers by points on the arcs, the second flipped to the first hemisphere. Their transverse coordinates then differ by at most \(16h\), so the angles differ by at most \(16h/.68\) by the sine derivative between them. Thus the group directions after the flip are separated by at most \(2\cdot.013+16h/.68<.1\). The chart axis was therefore rotated by .2. Every direction on those two arcs after flipping makes an angle between .137 and .263 with the new axis, all on the same side of it. This proves the restriction by the sine formula.

For this last range sum over the midpoints \(s_i'\) in the energy group. The densities for the projected centers and lengths may depend on \(s\). First dominate **each** by the same bound \((8/h)^4\), on the same domain of lengths in \([.4h,2h]\), \(|z_0|<8h\), and intervals in \([-.74,.74]\). Replace the signal by one using only transfers with \(.1\le |u|\le.8\), leaving the generators unchanged. This agrees at every original choice. On the enlarged domain we are bounding a nonnegative expression on the Hilbert space of kernels, so boundedness of the resulting sharp transfer restriction as an operator between strip spaces is not needed. In the definition of \(B_0\) keep this transfer restriction as well.

Now fix the two intervals in this domain. For opposite signs the derivative in \(s\) of the free diagonal is up to sign \(1/(2d_s(p'))+1/(2d_s(p))\). Choose its positive sign. By (K11) use (B2) with center \(1/64,\ L=1/32\) in its notation and \(D=1/2\). The result is
\[
        \int_{-1/64}^{3/64}P_M(s)\,ds\le2^{26} B_0 .
\]
For \(|x-s_i'|\le t/2\) use the resolvent identity as in blocks.md §4.3. The bounded derivative of \(\mathcal A\) has norm at most 8 on this real interval and the derivative of \(X\) costs at most \(2^{14}\sqrt{B_0}\) in the kernel space. Hence
\[
  \|(\mathcal A(s_i')+iM)^{-1}X(s_i')\|_2
     \le5\|(\mathcal A(x)+iM)^{-1}X(x)\|_2+
                                       2^{13}t\sqrt{B_0}/M
\]
since \(M\ge t\). The midpoints are separated in \(s\) by at least \(t\) by disjointness. Squaring, multiplying by \(M\) and averaging on their disjoint intervals gives
\(\sum_{s_i'} P_M(s_i')\le2^{36}B_0/t\).
Integrate in the lengths and \(r\) as for (K14), now with \(\int B_0\,dr\le4h^2 m_l^{GH}\), and over \(z_0\) of length \(16h\). Restoring the density and Jacobian bounds proves
\[
             \sum_{s_i'} \mathbb E
                \sum_{\sigma_i\ne\sigma_j,\ |z_0|<8h}P_M
                             \le 2^{70}h m_l^{GH}/t.              \tag{K15}
\]
We have used the generator and the spectral width \(M\) in the **same** units at every midpoint of the group. The imposed margin \(g\) and scale \(h\) are fixed in these units.

## 6. Conclusion

The squared full norms in (K9) add over the orthogonal sectors and spectral rectangles. There are at most \(16\ell^2\) rectangles per sector pair, using the same window list for all. By (K13),(K14) their total cost outside (K15), with the \(40\epsilon^2\) factor of §5 and all ordered group pairs, is at most
\[
                       2^{110}\epsilon^2\ell^2/h\le2^{-202}t
\]
at each midpoint. Thus (K9) forces at least \(2^{-201}t\) from the remaining rectangles. Sum first within the energy group by (K15), then over all groups, using \(\sum_l m_l^{GH}\le512\) for each of the \(2^{16}\) charts. This yields
\[
                 2^{-201}t N(2^{14}t)
                        \le2^{120}\epsilon^2\ell^2 h/t .
\]
Substitution of \(h\le h_0\) proves (K1).

## 7. Checks and limitations

**Numerical.** [sectors.py](scripts/sectors.py) checks the frame, indicator and projection geometry for every group separation, moving endpoints, angular density sums, integrated transverse lengths, both polarizations in small complex contours, the axial average, the weight transfer in finite matrices, dimensions, and the power and logarithm estimates ([output](output/sectors.txt)). The original test with just three sectors per group failed the inference from a small center sum to group separation \(\le.1\), because \(16h\) was then too large. The displayed proof uses \(h\le2^{-400}\). The geometry trials with 13, 37 and 78 sectors per group passed. The argument uses (U2),(U5),(B2),(B6), also tested separately in strip.md and blocks.md.

**Scope.** The logarithms in (K1) arise from two spectral widths. The threshold \(2^{1200}\epsilon^2\ell^2\) also ensures there is room for sectors small in radians but wide enough to control all errors in (K6). The proof gives no count over the whole positive axis below its threshold. The width bound (1) of NOTES.md is independent of this argument.

