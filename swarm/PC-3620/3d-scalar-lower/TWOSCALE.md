# A two-scale obstruction for general three-dimensional scalar media

**Summary [proved].** For the scalar problem in the question, without separability or restrictions on the lattice, I obtain
\[
  \boxed{\quad W_3(\delta)\le10^{51}\delta^{8/5}(1+\log(1/\delta))^3
               \qquad(0<\delta\le1/2).\quad}                              \tag{B1}
\]
This gives \(W_3=o(\delta^p)\) for all \(p<8/5\). The constants in this additional obstruction are very conservative. The proof counts near-zero eigenvalues in small regions of momentum space. The change in the count on reconnecting those regions is bounded by a combination of Hilbert-Schmidt and trace norms. A second, finer subdivision permits the two-parameter estimate of [AVERAGING.md](AVERAGING.md). The error in this subdivision is estimated using a commutator, with a different norm from the main term.

## 1. Reduction and the large cubes [proved]

Use (U2) and §1 of CROSSINGS.md. In particular normalize the gap midpoint to 1, write \(b\) for relative width and \(g=(1-\delta)b/2\). On momenta \(p\in\kappa+\Gamma^*\) every operator
\[
 H(k)=\operatorname{diag}(|p+k|^2-1)+\delta A,\qquad A_{pp'}=-\widehat V(p-p')
\]
has distance at least \(g\) from zero to its spectrum. We use \(\|A\|\le1\), \(\sum_q|\widehat V(q)|^2\le1\). The base variable \(\kappa\) runs over one reciprocal fundamental domain and the shift \(k\) over \(Q=[-.01,.01]^3\).

Suppose \(\delta\le10^{-32}\) and define
\[
 L=1+\log(1/\delta),\qquad r=\delta^{3/5},\qquad s=r^2=\delta^{6/5},\qquad
 t=10^{50} L^3\delta^{8/5}.
\]
We will show \(g\le2t\). When \(t\ge s\), this already follows from (U1) in CROSSINGS.md, since \(8000\delta^{3/2}<s\) in the indicated range. Thus assume \(t<s\), and suppose to the contrary that \(g>2t\).

Compress \(H(k)\) to the finite set
\(\mathcal A=\{p:.75\le|p|\le1.25\}\). Its outside block has inverse of norm at most 4. Indeed the outside free entries have magnitudes at least .35 and the perturbation has norm at most \(\delta\). The compressed operator must have no eigenvalue of magnitude \(\le t\). Otherwise extend its unit eigenvector by the unique outside component solving the outside equation with residual zero, using that block inverse. The extended vector has norm at least one, is in the diagonal domain, and has residual norm at most \(t+4\delta^2<2t\).

Partition the fixed momenta \(p\) in the annulus by half-open cubes of side .01, translated by a random offset uniform in one such cube. Keep this partition fixed as \(k\) varies. The finite compression just considered is
\[
                    D+W_0+W ,
\]
where \(D\) is the direct sum of its compressions to the individual large cubes, denoted by \(D_J\). Write \(R\) for the projection onto momenta within distance \(10^5r\) of a cube boundary, and set
\[
 W_{\rm all}=\delta(A_{\mathcal A}-\bigoplus_J A_J),\qquad
 W_0=R W_{\rm all}R,\qquad W=W_{\rm all}-W_0 .
\]
Thus \(\|W_0\|\le2\delta\) and every nonzero entry of \(W\) has \(|p-p'|\ge10^5r\). A shorter segment crossing a boundary would have both ends in the boundary strip.

Write \(\langle\cdot\rangle_U\) for the expectation over the offset and the integrals in \(\kappa\) over its fundamental domain and \(k\) over \(U\), with Lebesgue measure unnormalized in both. Use \(\langle\cdot\rangle\) for \(U=Q\). Integrals with the shift omitted will be denoted by \(\langle\cdot\rangle_*\). All the annulus sums are finite for each lattice. The measurable projections and matrices can equivalently be evaluated after indexing each possible finite set in lattice order. We have
\[
 \left\langle \operatorname{tr} R\right\rangle_*\le 10^9r,\qquad
 \left\langle M(W)\right\rangle_*\le 2000\delta^2 .                       \tag{B2}
\]
Here \(M\) is (A2) of AVERAGING.md. In fact the boundary probability is at most \(6\cdot10^7 r\), and two points at distance \(l\) are separated with probability at most \(200l\), by summing the coordinate estimates. Integrating a lattice sum over \(\kappa\) gives the corresponding ordinary momentum integral by tiling. The annulus has volume less than 9, and for each momentum the sum of \(|\widehat V(p-p')|^2\) over partners is at most 1. This proves (B2), using only the positions of entries and their absolute values.

### A supply of eigenvalues [proved]

With \(N_D(a)\) counting eigenvalues of \(D\) in \((-a,a)\), including multiplicity, we have
\[
                         \langle N_D(t/3)\rangle\ge10^{-9}t.             \tag{B3}
\]
For each large cube use its own direction \(e\) from AVERAGING.md §1, and integrate over the cylinder \(k=y+xe\) with \(y\perp e\), \(|y|\le.001\), \(|x|\le.005\), contained in \(Q\). Each free diagonal entry with \(\big||p|-1\big|\le.001\) goes from below \(-.002\) to above \(.002\). Indeed \(p\cdot e\ge.75-\sqrt3\cdot.01\), and for these entries \(|2y\cdot p|\le .002002\). All entries increase, and the ordered eigenvalues of the large cube compression are within \(\delta\) of the ordered free entries at each endpoint. Thus at least as many eigenvalues traverse the window as there are such momenta. Explicitly use the difference between the counts below \(-t/3\) at the initial endpoint and below or equal to \(t/3\) at the final endpoint. Each traversing ordered eigenvalue spends length at least \(.2t\) in the window by the slope bounds. The shell in \(p\) used here has volume above .02, so integration gives (B3).

## 2. The count to be bounded [proved]

Set
\[
 J_t=(|D|+t)^{-1/2},\qquad K=J_t(W_0+W)J_t .
\]
Let \(m\) count singular values of \(K\) greater than \(1/2\). Then
\[
                              N_D(t/3)\le 2m.                              \tag{B4}
\]
Indeed for either sign the inertia of the compressed operator shifted by \(\mp t\) equals that of
\((D\mp t)/(|D|+t)+K\), by congruence. Split off the part of \(K\) of rank \(m\) with large singular values. Changing a Hermitian matrix by rank \(m\) alters any cumulative count by at most \(m\), by intersecting test subspaces with the kernel. The remaining perturbation has norm at most \(1/2\). Therefore the negative count for the minus shift is at least the number of eigenvalues of \(D\) below \(t/3\), less \(m\). The nonpositive count for the plus shift is at most the number at or below \(-t/3\), plus \(m\). Their difference for the compressed operator is zero by §1, proving (B4).

Use the Hilbert-Schmidt norm \(\|\cdot\|_2\) and the trace norm \(\|\cdot\|_1\) (sum of singular values). For any decomposition \(K=X+Y\),
\[
                      m\le16\|X\|_2^2+4\|Y\|_1 .                           \tag{B5}
\]
Intersect the two right singular subspaces with singular values \(\le1/4\) for \(X,Y\). On their intersection the norm ratio of \(K\) is at most \(1/2\). We will freely use \(\|UV\|_1\le\|U\|_2\|V\|_2\), which follows by taking a trace against the unitary from a singular value decomposition and applying Cauchy-Schwarz. The same argument gives the triangle inequality by the characterization of the trace norm as the maximum absolute pairing with a unitary.

For the term \(W_0\), we have
\[
                 \langle\|J_t W_0 J_t\|_1\rangle\le10^{13}L\delta r .     \tag{B6}
\]
Indeed the trace norm is at most \(2\delta\|R J_t\|_2^2\). Let
\(u=t,2t,4t,\ldots\) up to the first \(u\ge1\), at most \(4L\) scales since \(t>\delta^2\). Then \(J_t^2\le2\sum_u P_u(D)/u\). Integrating (A3) over transverse lines intersecting \(Q\) gives \(\int_Q P_u(D_J)dk\le4uI\) on each large cube (the projected area is below 1). Use (B2).

## 3. Smooth localization and its commutator [proved]

Subdivide smoothly at scale \(r\), using on each large cube the restrictions of the functions
\[
 \chi_a(p)=\prod_{j=1}^3 f(p_j/r-a_j),\qquad a\in\mathbb Z^3,\qquad
 f(x)=\begin{cases}\cos(\pi x/2)& |x|\le1,\\ 0& |x|>1.\end{cases}
\]
Treat different large cubes separately in this indexing. Keep nonempty supports only. In one large cube
\[
 \sum_a\chi_a^2=1,\qquad
 \sum_a|\chi_a(p)-\chi_a(p')|^2\le100\min(1,|p-p'|^2/r^2).                 \tag{B7}
\]
The one-dimensional pair on each unit interval has norm 1 and speed \(\pi/2\). For the product use a telescoping difference in the three coordinates and Cauchy-Schwarz. Let \(C\) be the isometry stacking the maps \(C_a\) of multiplication by \(\chi_a\) and restriction to its support. In their direct sum let \(D_f\) be block diagonal, each block compressed to that support. Each support has diameter at most \(4r\). Put
\[
             Z=D_f C-C D,\qquad W_f=C W C^* .
\]
These matrices are independent of \(k\). The entries of \(Z\) are
\(\delta A_{pp'}(\chi_a(p')-\chi_a(p))\) inside the corresponding large cube, zero otherwise. For matrices between direct sums we sum (A2) over all their blocks. By (B7), tiling and \(\min(1,l^2/r^2)/l\le1/r\),
\[
 \left\langle M(Z)\right\rangle_*\le10^3\delta^2/r,\qquad
 M(W_f)=M(W),\qquad C^* W_f C=W .                                         \tag{B8}
\]
The identities follow by summing the squared cutoff functions on each index.

We use (A8) also with \(F_z\) in place of \(F_s\), whenever \(r^2\le z\le1\). This follows from precisely the same proof, since all projection windows in its dyadic expansion start at \(z\ge r^2\). For each nonzero block of \(W_f\) there is a pair separated by at least \(10^5r\). Thus any two representative points from the two supports are at least \(10^4r\) apart and the separation hypothesis holds. Write
\[
               Q_z=F_z(D_f)^{1/2},\qquad P_u=P_u(D).
\]
By (A8), (B2) and (B8), for the enlarged shift box \(Q^+\) of (A4) we have
\[
             \left\langle\|Q_z W_f Q_z\|_2^2\right\rangle_{Q^+}
                \le 2\cdot10^{15}\delta^2 z^2
                      \quad(s\le z\le1).                                 \tag{B9}
\]

## 4. A telescoping comparison [proved]

For \(0<u\le z\le2\) define
\[
 T_z(u)=
 \begin{cases}
 F_z(D_f) C(1+D^2/z^2)P_u,& z<1,\\
 C P_u,&z\ge1.
 \end{cases}
\]
Then \(\|Q_z^{-1}T_z(u)\|\le2\), since the spectra lie in \([-1,1]\). We need two estimates, one for a difference of these maps and one for their coupling by \(W_f\).

**The difference.** For \(s\le z<1\) and \(0<u\le z\), set \(\Delta_z(u)=T_{2z}(u)-T_z(u)\). We claim
\[
 \left\langle\|Q_z^{-1}\Delta_z(u)\|_2^2\right\rangle
          \le 10^{16} \frac{\delta^2 u\max(z,\delta)}{r z^2}.              \tag{B10}
\]
Expanding \(D_f^2 C-C D^2=D_f Z+Z D\) gives
\[
 C P_u-T_z(u)=(D_f^2+z^2)^{-1}(D_f Z+Z D)P_u .
\]
Thus for \(\Delta_z\) the scalar multiplier on the right is replaced by
\[
 h_z(x)=(x^2+z^2)^{-1}-\mathbf1_{2z<1}(x^2+4z^2)^{-1}.
\]
For \(|x|\le1\), \(j=0,1\),
\[
 |x|^j h_z(x)\le 3z^{j-2} F_z(x).
\]
Indeed when \(2z<1\) use the numerator \(3z^2\) of the difference over the common denominator. In the terminal case use \(|x|\le2z\). Since \(\|DP_u\|\le u\le z\), it follows that
\[
           \|Q_z^{-1}\Delta_z(u)\|_2\le(6/z)\|Q_z Z P_u\|_2 .
\]
On each small block the comparison in AVERAGING.md §3 gives \(Q_z^2\le4G_{\max(z,\delta)}^2\). Apply (A5) to the adjoint, use (B8), and note that \(36\cdot4\cdot10^9\cdot10^3<10^{16}\).

**Coupling.** For \(s\le z\le1\), \(0<v\le z\), and \(w=z\) or \(2z\), we have
\[
                 \left\langle\|Q_z W_f T_w(v)\|_2^2\right\rangle
                         \le10^{26}\delta^2 z v .                         \tag{B11}
\]
The same estimate holds with \(z\in[1,2]\) and \(w=z\), by the proof below with the two outer filters taken as the identity, or directly by (A5) using \(C^* C=I\), \(W_f C=CW\) and an identity projection at width 1. In that case the (A5) bound is already at most \(10^{10}v\langle M(W)\rangle_*\).

For the proof when \(z\le1\), use the resolvent \(R_z=z(D_f+i z)^{-1}\) so that \(R_z^*R_z=Q_z^2\). Set \(H_w=F_w(D_f)\) for \(w<1\), and \(H_w=I\) otherwise. The norm in (B11) is at most \(2\|P_v Y\|_2\) for
\[
                  Y=C^* H_w W_f R_z^* .
\]
This uses \(\|(1+D^2/w^2)P_v\|\le2\). Apply (A4) with length parameter \(z\) on each output large cube. In any unit direction,
\[
 \|H_w Q_z^{-1}\|\le 3,\qquad
 z\|(\partial H_w)Q_z^{-1}\|\le12,\qquad
 \|Q_z^{-1}R_z^*\|=1,\qquad
 z\|Q_z^{-1}(\partial R_z^*)\|\le3 .
\]
For the first bound use \(F_w^{1/2}\le2F_z^{1/2}\) when \(w\le2z\), and \(|x|\le1\le 2z\) on the terminal case. For the derivative write
\(w\partial F_w(D_f)=F_w(D_f)^{1/2} M F_w(D_f)^{1/2}\)
where \(\|M\|\le6\). This follows by differentiating the inverse, using \(\|D_f F_w(D_f)^{1/2}\|\le w\) and \(\|\partial D_f\|\le3\). Finally \(z\partial R_z^*=-R_z^*(\partial D_f)R_z^*\). Consequently
\[
 \|Y\|_2^2+z^2\|\partial Y\|_2^2
        \le 10^3\|Q_z W_f Q_z\|_2^2 .
\]
These inequalities apply also between individual large cubes because all the factors except \(W_f\) preserve the large cube indices. Thus directions depending on the output large cube give the same estimate after summing squares. Use (A4) and (B9). The multiplier on \(\delta^2 z v\) is at most \(4\cdot10^5\cdot10^3\cdot2\cdot10^{15}<10^{26}\), proving (B11).

## 5. The two norms and the exponent [proved]

Take dyadic windows \(t\le u\le v\le2\) as in (B6). Start at \(a=\max(v,s)\), double up to the first scale at least 1, and telescope
\[
 \begin{split}
 P_u W P_v&=T_a(u)^* W_f T_a(v)\\
 &\quad+\sum_{z=a,2a,4a,\ldots\,;\ z<1}
 \left(\Delta_z(u)^*W_f T_{2z}(v)+T_z(u)^* W_f \Delta_z(v)\right).
 \end{split}                                                              \tag{B12}
\]
The identity follows since the last product is \(P_u C^* W_f C P_v\).

For the first term, (B11) with the smaller window on the right after taking adjoints gives
\[
 \left\langle\|T_a(u)^* W_f T_a(v)\|_2^2\right\rangle
                    \le4\cdot10^{26}\delta^2 a u                         \tag{B13}
\]
by \(\|Q_a^{-1}T_a(v)\|\le2\). For each term at scale \(z\) in the sum, insert \(Q_z^{-1}\) on the difference and \(Q_z\) on the adjacent factor. Use the product inequality of §2, Cauchy-Schwarz in the averaging measure, (B10) and (B11). For instance
\[
 \begin{split}
 \left\langle\|\Delta_z(u)^* W_f T_{2z}(v)\|_1\right\rangle
 &\le \left\langle\|Q_z^{-1}\Delta_z(u)\|_2^2\right\rangle^{1/2}
       \left\langle\|Q_z W_f T_{2z}(v)\|_2^2\right\rangle^{1/2}\\
 &\le10^{21}\delta^2\sqrt{uv}\sqrt{\frac{\max(z,\delta)}{r z}}
 \le10^{21}\sqrt{uv}\,\frac{\delta^{5/2}}{\sqrt{r s}}.                  \tag{B14}
 \end{split}
\]
For the other term use the adjoint and reverse \(u,v\). In particular, the estimate for the difference at each scale uses a coupling estimate resolved at that **same** scale.

Use the first spectral block \(|D|\le t\) and subsequent ones \(u/2<|D|\le u\). On the block of scale \(u\), \(\|J_t\|\le\sqrt{2/u}\). Decompose \(J_t W J_t\) into these row and column blocks. We can restrict (B12) to the corresponding blocks, with \(2/\sqrt{uv}\) for the two weights. Use adjoints when \(v<u\).

In (B5) take \(X\) to be the weighted first term in each block, and put the rest in \(Y\), including \(J_t W_0 J_t\). By (B13) each block of \(X\) costs at most \(16\cdot10^{26}\delta^2 s/t\) in averaged squared Hilbert-Schmidt norm since \(a/v\le s/t\). Each error block in the sum costs at most \(4\cdot10^{21}\delta^{5/2}/\sqrt{r s}\) in averaged trace norm per scale by (B14). Squared Hilbert-Schmidt norms add over blocks, and trace norms are subadditive. With at most \(16 L^2\) blocks and \(4L\) scales in each, (B5) and (B6) give
\[
 \langle m\rangle\le10^{31} L^3
     \left(\delta^2 s/t+\delta^{5/2}/\sqrt{r s}+\delta r\right)
    \le3\cdot10^{31} L^3\delta^{8/5}.                                     \tag{B15}
\]
The choice \(r=\delta^{3/5}\) balances the second and third expressions. This contradicts (B3)–(B4) since \(t=10^{50}L^3\delta^{8/5}\). Thus \(g\le2t\), giving \(b\le8t\). When \(\delta\ge10^{-32}\) use \(b\le4\delta\) from CROSSINGS.md §1. This proves (B1).

## 6. Audit

**Numerical.** Scripts joint_frames.py, two_scale.py and telescope.py in scripts/ test the matrix and integration estimates. The first two check the frames, derivatives and trace inequalities, the rank and Schur arguments, endpoint counts and boundary probabilities, free overlap for unequal widths and dyadic bounds. The second includes tests for an earlier single subdivision. The third checks the sharper telescoping argument, terminal filters, scalar constants and the product expansion (B12). The tests use model matrices and wider windows so that the projections are numerically resolved. See the corresponding .out files. They do not prove the bounds for general matrices.

**Dependencies [proved as used].** The inertia idea and weights of §2 come from attempt-C, §1 Lemma 1. Its finite-dimensional argument is given here. The transfer to each momentum lattice and (U1) are proved in CROSSINGS.md. The new spectral averaging estimates are proved in AVERAGING.md. The only external spectral inputs are those in NOTES.md. No integrated density of states estimate is assumed.

**Limit [heuristic].** In (B10) the error for the second subdivision is estimated with one free weight at resolution \(\delta\) if \(z<\delta\). This is costly for modes with transfers of order \(r\). The present argument does not yield a quadratic obstruction in the unrestricted class.
