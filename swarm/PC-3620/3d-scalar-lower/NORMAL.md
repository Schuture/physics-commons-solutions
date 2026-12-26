# A further obstruction using the scalar convolution structure

**Summary [proved].** For every admissible lattice and every measurable scalar medium of the problem,
\[
                 W_3(\delta)\le10^{64}(1+\log(1/\delta))^6\delta^{13/8}.
                                                                         \tag{N1}
\]
The relevance of this large-constant bound is the exponent. The proof modifies TWOSCALE.md. In the finer subdivision use only a low-frequency part of the potential. Before comparing spectral projections, make unitary changes of basis, treating successive ranges of momentum transfers in decreasing order. The key cancellation in (N11) below uses commutativity of convolution operators on the *full* momentum lattice. The compressed matrices have an additional boundary term, estimated separately.

This section is independent of the lower bound and the additive-class obstruction.

## 1. Setup and the estimate we need [proved]

Write
\[
 \epsilon=27\delta,\quad L=1+\log(1/\epsilon),\quad
 r=\epsilon^{5/8},\quad s=r^2,\quad h=\epsilon^{3/4},\quad
 t=10^{60} L^6\epsilon^{13/8}.                                            \tag{N2}
\]
Work first with \(\epsilon\le10^{-32}\) and \(t<s\). Use the notation and arguments of TWOSCALE.md through (B7), using \(\epsilon\) in place of the perturbation bound and the new scales (N2). The actual perturbation is still \(-\delta V\) after normalization at the gap midpoint. We have \(g=(1-\delta)b/2\), with \(b\) the relative width. The contradiction assumption is \(g>2t\). All the same bounds (B2)–(B7) apply because \(t>\epsilon^2\), the number of dyadic scales is at most \(4L\), and the closeness of the compression to the full operator costs at most \(4\epsilon^2\). We keep the large cubes, their annulus truncation, and the isometry \(C\) for subdivision at scale \(r\).

Let \(d=d(k)\) be the diagonal of free energies. Denote the perturbation on the whole shifted lattice by \(B\), a convolution with coefficients \(-\delta\widehat V(q)\). Its compression to each large cube, with direct sum understood, will also be written \(B\), so that \(D=d+B\) in the large cubes. We will specify the use of a full-lattice convolution whenever it matters. In particular \(W,W_0\) of TWOSCALE.md still use the entire perturbation on the relevant entries between different large cubes.

### 1.1 Fourier cutoffs

Use \(j(x)=(1-|x|)_+\), \(f(x)=2j(x/2)-j(x)\). Define \(B_a\) by multiplying each Fourier coefficient at transfer \(q\) by
\[
                           \prod_{i=1}^3 f(q_i/a).
\]
This multiplier is between 0 and 1, equals 1 for \(|q|\le a\), and vanishes for \(|q|\ge4a\). In the physical variables the multiplier \(j(q_i/a)\) averages translations in direction \(i\) with a probability density. Indeed \(j\) is the Fourier transform of \((\sin(x/2)/(x/2))^2/(2\pi)\) by convolution of two interval indicators and Fourier inversion, and one can then rescale. Thus the operator norm of \(B_a\) on the whole lattice or any compression is at most \(3^3\delta=\epsilon\). This argument uses the periodic extension and applies to the rectangular cutoffs in fixed Cartesian coordinates for any lattice.

Use as \(D_f\) the direct sum of the compressions of \(d+B_h\) to the supports of \(C\) in the individual large cubes. As before, \(W_f=C W C^*\). The estimates (B9), (B11) and (B13) are unchanged with \(\delta\) replaced by \(\epsilon\), since (A1) applies and the support, separation and norm bounds used there still hold. In particular \(D_f\) is fixed apart from the shift of the diagonal. We keep exactly the definitions of \(Q_z,P_u,T_z(u),\Delta_z(u)\) in TWOSCALE.md, using this new \(D_f\).

We will replace the difference estimate (B10) by
\[
 \boxed{\quad
  \big\langle\|Q_z^{-1}\Delta_z(u)\|_2^2\big\rangle
  \le 10^{48} L^6\,\frac{\epsilon^2 u}{h z},
  \qquad s\le z<1,\quad 0<u\le z .\quad}                                 \tag{N3}
\]
As in TWOSCALE.md, \(\|\cdot\|_2\) denotes Hilbert-Schmidt norm and \(\|\cdot\|\) operator norm. The brackets integrate over the reciprocal fundamental domain and the shift box \(Q=[-.01,.01]^3\) and average the large-cube offset. Use \(Q^+=[-.013,.013]^3\) for the enlarged box.

### 1.2 Reduction to medium transfers

Put
\[
 L_0=D_f C-C(d+B_h).
\]
As in (B8), only entries within a single large cube occur, and cutoff differences contribute a factor bounded in sum of squares by \(100|q|^2/r^2\). Thus
\[
 \langle M(L_0)\rangle_*\le 10^4\epsilon^2 h/r^2.                         \tag{N4}
\]
Here \(M\) is (A2), summed over blocks, and the brackets with a star omit the shift integral. Use \(|q|\le4h\), the annulus volume below 9 and Parseval. Also
\(\langle M(B-B_a)\rangle_*\le9\epsilon^2/a\), since transfers have length at least \(a\).

For \(z\ge\epsilon\), use the proof of (B10) with \(Z=L_0-C(B-B_h)\). Indeed
\(\langle M(Z)\rangle_*\le 3\cdot 10^4\epsilon^2/h\) by (N4) and the isometry. Use (A5) with the larger scale \(z\) on the fine side, where \(Q_z^2\le4 G_z^2\) and \(G_z=F_z(d)^{1/2}\) as in AVERAGING.md. This gives (N3). Assume henceforth \(s\le z\le\epsilon\), and abbreviate
\[
              H_z=\epsilon^2 z/h\ge\epsilon^{5/2}.
\]
Let \(a_j=2^j h\) for \(j=0,\ldots,m\), stopping at the first \(a_m\ge\sqrt\epsilon\), so \(m\le L\). The part \(B-B_{a_m}\) will still be treated with (A5). For the intermediate part \(B_{a_m}-B_h\) we construct a unitary \(U\), block diagonal in the large cubes, with
\[
                 U^*(d+B_{a_m})U=d+B_h+E .                               \tag{N5}
\]
The matrix \(E\) and the difference \(U-I\) will be estimated on average in weighted Hilbert-Schmidt norms.

## 2. Weights and averaging [proved]

For \(l=h\) or \(l=\epsilon\), let \(G_l=(1+d^2/l^2)^{-1/2}\). For matrices \(M_1\) depending smoothly on \(k\), with columns on the large cubes, define
\[
 \mathcal N_l(M_1)^2=\frac1l\left\langle
  \|M_1 G_l\|_2^2+l^2\sum_{j=1}^3\|(\partial_{k_j}M_1)G_l\|_2^2
                             \right\rangle_{Q^+}.
\]
The same formula is used with indices extending slightly outside the annulus when specified. Write \(\mathcal N=\mathcal N_h\). These norms satisfy the triangle inequality. We have
\[
 \big\langle\|M_1 P_u(D)\|_2^2\big\rangle\le10^8 u\,\mathcal N_l(M_1)^2,
                    \qquad 0<u\le l.                                    \tag{N6}
\]
To see this apply (A4) on each large cube to \(Y=(l+iD)^{-1}M_1^*\). In the direction of that cube,
\[
 \begin{split}
 \|P_u M_1^*\|_2&\le\sqrt2 l\|P_uY\|_2,\qquad
 \|Y\|_2\le(2/l)\|M_1G_l\|_2,\\
 \|\partial Y\|_2&\le(6/l^2)\|M_1 G_l\|_2+(2/l)\|(\partial M_1)G_l\|_2 .
 \end{split}
\]
These follow from \(\|(l+iD)^{-1}(l+i d)\|\le2\) and \(\|\partial D\|\le3\). The squared derivative in a unit direction is bounded by the sum of the three coordinate squares. Summing (A4) gives (N6).

For a nonzero transfer \(q\), the second free weight we need is a function of the *difference* of the two energies. For any fixed \(p\) and \(\tau>0\),
\[
 \int_{\mathbb R^3}
 \frac{G_h(p)^2}{\tau^2+(d_{p+q}-d_p)^2}\,dk
           \le\frac{\pi^3 h}{2|q|\tau}.                                \tag{N7}
\]
This follows by the same cylindrical change of variables as (A6), followed by replacing the second energy by the difference. Keeping the column weight is important. Without it the factor \(1/h\) in \(\mathcal N^2\) would lose a power.

## 3. One interval of transfers [proved]

Fix \(a=a_j\) with \(0\le j<m\), so \(h\le a\le\sqrt\epsilon\). Write
\[
    W_a=B_{2a}-B_a,\qquad
    \tau=10^5\max\{z,a\sqrt\epsilon\},\qquad
    (F_a)_{p',p}=\frac{(W_a)_{p',p}}{\tau-i(d_{p'}-d_p)} .                 \tag{N8}
\]
Here \(F_a\) with no matrix argument is the generator in this section, distinct from the scalar filter \(F_z(D_f)\). We have \(a\le|p'-p|\le7a\) on the support of \(W_a\). The generator is Hermitian and
\[
 i[d,F_a]=-W_a+\tau F_a,\qquad
 F_a=\int_0^\infty e^{-\tau v} e^{ivd} W_a e^{-ivd}\,dv .
\]
These identities hold for the full lattice and the large-cube compressions. For a compression the exponential formula uses the compressed \(W_a\) and the diagonal on that cube.

### 3.1 Operator bounds

For a matrix \(B'\) supported on transfers \(|q|\le7a\), and \(P_j=\operatorname{diag}p_j\), one has
\[
                        \|[P_j,B']\|\le50a\|B'\|.
\]
Partition momentum by strips of width \(8a\) in coordinate \(j\). There are only the diagonal and two adjacent block diagonals. On each block subtract the common midpoint of the two strip centers from \(P_j\), leaving operator norm \(\le8a\) on both sides. The norm on each block diagonal is the supremum of its block norms. This proves the bound, including on the full lattice by finite restrictions. It can be iterated since support does not increase.

It follows from (N8) for each coordinate derivative that
\[
 \|F_a\|\le2\epsilon/\tau,\qquad
 \|\partial F_a\|\le200\epsilon a/\tau^2\le200/a,\qquad
 \|[d,F_a]\|\le4\epsilon,\qquad
 \|\partial[d,F_a]\|\le200\epsilon a/\tau .
                                                                         \tag{N9}
\]
Indeed differentiation of the conjugations in (N8) inserts \(2iv[P_j,W_a]\) between them. The last bound uses the first identity in (N8)'s discussion.

### 3.2 Weighted estimates

We will use
\[
 \begin{split}
 \mathcal N(F_a)&\le10^3\epsilon/(\tau a)^{1/2},\\
 \mathcal N([B',F_a])&\le10^{10}\sqrt{H_z}
                  \qquad (B'=B_{2a}\text{ or }W_a).
 \end{split}                                                            \tag{N10}
\]
All matrices here are compressed. We prove the estimates first on the full lattice with inputs restricted to the annulus, allowing all outputs. For \(F_a\) each entry of its derivative is bounded by \((14a/\tau)\) times the absolute entry. Use \(ha/\tau\le1\), (N7), \(\sum_q|\widehat W_a(q)|^2\le4\epsilon^2\) where the hats denote convolution coefficients, and integrate the input indices over \(\kappa\) to obtain a volume below 9. This gives the first bound with room, since \(\sqrt{(1+3\cdot14^2)\cdot9\cdot4\pi^3/2}<10^3\).

Here is the cancellation in the commutator. Write \(b_\ell,w_q\) for the entries of the full convolutions \(B',W_a\) at transfers \(\ell,q\). With input \(p\), the contribution at output \(p+q+\ell\) to \([F_a,B']\) is
\[
 w_q b_\ell\left(\frac1{D_q(p)-2i q\cdot\ell}-\frac1{D_q(p)}\right)
   =w_q b_\ell\sum_{v\ge1}\frac{(2i q\cdot\ell)^v}{D_q(p)^{v+1}},
 \qquad D_q(p)=\tau-i(d_{p+q}-d_p).                                      \tag{N11}
\]
This requires both orders of multiplication to use the same coefficients, which is why the full lattice is used first. The series converges since \(98a^2/\tau<1\). For each \(v\), expand \((q\cdot\ell)^v\) as a sum over \(3^v\) ordered choices of coordinates. In each product the left factor is \(B'\) with \(v\) iterated momentum commutators, of norm at most \(2\epsilon(50a)^v\). The right factor has entries \(w_q q_{i_1}\cdots q_{i_v}/D_q(p)^{v+1}\). By the proof of the first estimate in (N10) it has \(\mathcal N\) at most
\[
       10^3(v+1)(7a/\tau)^v\epsilon/(\tau a)^{1/2}.
\]
The derivative incurs the factor \(v+1\), and the left factor has no shift dependence. Including \(2^v\) and summing gives a bound
\[
 2\cdot10^3\frac{\epsilon^2}{(\tau a)^{1/2}}
     \sum_{v\ge1}(v+1)(2100 a^2/\tau)^v
          \le 10^8\frac{\epsilon^2 a^2}{\tau(\tau a)^{1/2}} .
\]
The ratio is at most .021. The square of the last fraction without its constant is at most \(\epsilon^{5/2}\), since \(\tau\ge a\sqrt\epsilon\).

### 3.3 Compression error

Let \(\Pi\) project to one large cube intersected with the annulus. In passing from the full commutator to the commutator of the compressions we have terms of the two forms
\[
         \Pi B'(I-\Pi)F_a\Pi,\qquad
         \Pi F_a(I-\Pi) B'\Pi .                                          \tag{N12}
\]
For each form sum squared norms over cubes. The corresponding restricted matrices \((I-\Pi)F_a\Pi\) and \(\Pi F_a(I-\Pi)\) each have \(\mathcal N\), with this summation, at most
\[
                              10^5\epsilon/\sqrt\tau.                     \tag{N13}
\]
Indeed for each fixed transfer \(|q|\le7a\), the input volume after tiling and averaging the offset for an entry crossing such a boundary is at most \(10^5 a\), in place of 9 in the proof of (N10). To see this, inside to outside has probability at most \(200|q|\) for a crossing of cube boundaries, plus the volume of two annulus rims of thickness \(|q|\) where a radial boundary can be crossed. The latter volume is at most \(100|q|\). Outside to inside uses the same estimate by translation. For the latter case the sum counts the cube of the output, which is unique. The estimate (N7) is uniform even for inputs just outside the annulus. The numerical constant in (N13) may be checked using the sharper total volume \((9\cdot200+100)7a<14000a\), for which \((1+3\cdot14^2)14000\cdot4\pi^3/2<10^{10}\).

For the first term of (N12) left multiplication costs \(2\epsilon\). On the right of the second term we need
\[
                \|G_h^{-1}(I-\Pi)B'\Pi G_h\|\le10^3 (a/h)\epsilon .
\]
Indeed \(G_h^{-1}\) is the modulus of \((d+ih)/h\), so the cost is at most \(\|B'\|+\|[d,B']\|/h\) with the indicated row and column restrictions on the commutator. On the indices in use \(|p+k|\le1.4\). Expand \([d,B']\) by the three squares and use the strip estimate to bound the restricted commutator by \(3\cdot2\cdot1.4\cdot50 a\cdot2\epsilon\). This also bounds multiplication in the derivative terms of \(\mathcal N\) because \(B'\) is fixed. The resulting cost from (N12) is at most \(2\cdot10^8\epsilon^2(a/h)/\sqrt\tau\). We have
\[
            \epsilon^4 a^2/(h^2\tau)\le\epsilon^{7/2}a/h^2
                         \le\epsilon^{5/2}.
\]
This finishes (N10).

## 4. Unitary transformations and the accumulated error [proved]

Put \(R_a(v)=e^{iv F_a}\) for \(|v|\le1\), using the compressions. Products \(Y\) of at most \(4L\) of these unitaries, for any of the scales \(a\), obey
\[
 \begin{split}
   \|\partial Y\|&\le10^3 L/h,\qquad \|[d,Y]\|\le16L\epsilon,\\
   \|G_l^{-1}Y G_l\|&\le20 L,\qquad
   l\|G_l^{-1}(\partial Y)G_l\|\le10^6 L^2 \qquad(l=h,\epsilon).
 \end{split}                                                            \tag{N14}
\]
Here \(\partial\) is any coordinate derivative. For the first line use (N9), the product rule and the derivative formula
\[
 \partial R_a(v)=i\int_0^v R_a(v-w)(\partial F_a)R_a(w)\,dw
\]
with its commutator counterpart. These follow by differentiating the matrix exponential, or by solving the differentiated evolution equation. For the weight use \(\|G_l^{-1}M_1G_l\|\le\|M_1\|+\|[d,M_1]\|/l\). To see the derivative estimate, each commutator \([d,R_a(v)]\) is an integral with the middle factor \([d,F_a]\) and two unitary factors. Its derivative has norm at most
\(200\epsilon a/\tau+2(200/h)4\epsilon\le1800\). Thus differentiation of the sum for \([d,Y]\) costs at most
\(4L(1800+2(10^3L/h)4\epsilon)\). Subtract \([\partial d,Y]\) of norm at most 6 to bound \([d,\partial Y]\). These bounds imply (N14). They apply also to adjoints and hence to the reverse conjugation of the weights.

For \(X,Y\) any such products, the ordinary product rule now gives
\[
                      \mathcal N_l(XM_1Y)\le10^7 L^2\mathcal N_l(M_1).
                                                                         \tag{N15}
\]
In fact the unweighted and middle derivative terms cost \(20L\), the left derivatives at most \(\sqrt3\,10^3 L\cdot20 L\), and the right derivatives at most \(\sqrt3\,10^6L^2\). We use these bounds on whole products, without multiplying the constant once per scale.

### 4.1 The one-step identity

Let \(R=R_a(1)\) and \(R_v=R_a(v)\). Then
\[
 \begin{split}
 R^*(d+B_{2a})R&=d+B_a+E_a,\\
 E_a&=\tau F_a+\int_0^1 R_v^*
          \big(i[B_{2a},F_a]-(1-v)i[W_a,F_a]\big)R_v\,dv .               \tag{N16}
 \end{split}
\]
Indeed differentiate \(R_v^*(d+B_{2a})R_v\) in \(v\) and integrate using (N8). Expand \(R_v^* W_a R_v\) by one more integral of its derivative, giving \(1-v\) after changing order. The two estimates (N10) at all these scales suffice since
\[
 \epsilon^2 \tau/a\le10^5 H_z,qquad
 \epsilon^2/(\tau a)\le H_z/z^2.                                        \tag{N17}
\]
Use \(a\ge h\), \(z/h\ge\sqrt\epsilon\) and \(\tau\ge z\).

### 4.2 The full product

Take \(U=R_{a_{m-1}}(1)\cdots R_{a_0}(1)\). The largest transfers are treated first in the conjugation. By (N16), (N5) holds with \(E\) the sum of the \(E_a\) conjugated by the remaining products of smaller scales. We have
\[
 \mathcal N(U^*-I)\le10^{11}L^3\sqrt{H_z}/z,\qquad
 \mathcal N(EU^*)\le10^{18}L^3\sqrt{H_z}.                                \tag{N18}
\]
Indeed telescope \(U^*-I\) into at most \(L\) terms and express a single difference from the identity by integrating the exponential times \(-i F_a\). Use (N10), (N15), (N17). For the second bound expand (N16) inside the full sum. Each individual integrand has left and right products of at most \(4L\) factors even after multiplying by \(U^*\). Thus (N15) is used just once per integrand. Before that multiplication cost, the three terms have \(\mathcal N\) bounded by \(10^6\sqrt{H_z},10^{10}\sqrt{H_z},10^{10}\sqrt{H_z}\) respectively. Summation proves (N18).

## 5. Proof of the filtered estimate [proved]

The difference \(\Delta_z(u)\) is linear in the intervening matrix \(C\). For this estimate only, split \(C=CU^*+C(I-U^*)\). The matrix \(U\) may depend on \(z\). No telescoping between different unitaries will be needed.

For the second part the norm after applying \(Q_z^{-1}\) is bounded by
\[
                           6\|(I-U^*)P_u(D)\|_2.
\]
Indeed \(2z<1\) here, \(\|Q_z^{-1}F_w(D_f)\|\le2\) for \(w=z,2z\), and \(\|(1+D^2/w^2)P_u\|\le2\), with a factor 1 in the first estimate at \(w=z\). Its averaged square is therefore bounded by (N6) and (N18).

For \(CU^*\) repeat the algebra in the proof of (B10). This gives a bound on the norm after applying \(Q_z^{-1}\) of
\[
   (6/z)\|Q_z Z'P_u\|_2,\qquad
   Z'=D_f CU^*-CU^*D=L_0 U^*-C E U^*-C U^*(B-B_{a_m}).
                                                                         \tag{N19}
\]
The equality uses (N5). The middle term of the last expression, when sandwiched by \(Q_z,P_u\), has averaged squared norm at most \(10^{44}L^6 u H_z\) by (N6), (N18) and contraction on the left.

For the last term use \(Q_z^2\le4G_{\epsilon,f}^2\) on the fine cubes, where the latter weight uses their free diagonals. This follows from monotonicity of the scalar filter and the comparison in AVERAGING.md §3. Since \(G_{\epsilon,f} C=C G_\epsilon\), (N14) gives
\[
 \|Q_z C U^*(B-B_{a_m})P_u\|_2
 \le 40 L\|G_\epsilon (B-B_{a_m})P_u\|_2 .
\]
Thus the averaged square is at most
\(1600 L^2\cdot10^9u\epsilon\cdot9\epsilon^2/a_m\le10^{14} L^2 u H_z\)
by (A5) and \(a_m\ge\sqrt\epsilon\).

For the first term use (N6) with \(l=\epsilon\) and \(M_1=G_{\epsilon,f} L_0 U^*\), paying 2 on the left for \(Q_z\). By (N14) and \(|\partial G_{\epsilon,f}|\le3G_{\epsilon,f}/\epsilon\) entrywise,
\[
 \mathcal N_\epsilon(M_1)^2\le
 \frac{10^{14}L^4}{\epsilon}\big\langle
     \|G_{\epsilon,f}L_0 G_\epsilon\|_2^2\big\rangle_{Q^+}.
\]
Use (A6) and (N4) to bound the right side by
\(10^{14}L^4(\pi^3/2)\epsilon\cdot10^4\epsilon^2 h/r^2\le10^{20}L^4H_z\), since \(\epsilon^3 h/r^2=\epsilon^{5/2}\). Including (N6) and the comparison factor, this part costs at most \(10^{29} L^4 u H_z\).

Finally square the sum of the four bounds by four times the sum of squares. Including the factor \(6/z\) in (N19) and the first split, the result is below \(10^{48} L^6 u H_z/z^2\), proving (N3).

## 6. Counting and conclusion [proved]

The product telescope (B12) and (B13) are unchanged. Pairing (N3) with (B11) in the averaged trace-norm argument of (B14) now costs, per term,
\[
     10^{37}L^3\sqrt{uv}\,\frac{\epsilon^2}{\sqrt h}
         =10^{37}L^3\sqrt{uv}\,\epsilon^{13/8}.
\]
In the other two contributions to (B15) we have
\[
             \epsilon^2 s/t\le\epsilon^{13/8},\qquad
             \epsilon r=\epsilon^{13/8}.
\]
There are at most \(16L^2\) pairs of dyadic windows and \(4L\) scales per pair. With the two weights costing \(2/\sqrt{uv}\), two error terms per scale and the factor 4 in (B5), the error contribution to the average count of large singular values is at most \(16\cdot64\cdot10^{37}L^6\epsilon^{13/8}\). Adding (B6) and the squared Hilbert-Schmidt contribution as in §5 of TWOSCALE.md gives an average count at most \(10^{43}L^6\epsilon^{13/8}\). This contradicts (B3) and (B4), which require at least \(10^{-9}t/2\). Thus \(g\le2t\), giving \(b\le8t\).

If \(\epsilon\le10^{-32}\) and \(t\ge s\), use (U1) directly since \(8000\epsilon^{3/2}<s\) there. Finally \(8\cdot27^{13/8}<10^4\), and the remaining range \(27\delta>10^{-32}\) satisfies (N1) by \(b\le4\delta\). This proves (N1).

## 7. Checks and dependencies

**Numerical.** Scripts normalform.py and normal_weights.py and their matching outputs test the frequency cutoff, strip estimate, conjugation formulas and derivatives, ordered scale product, weighted difference estimate, the full-lattice commutator series, cylindrical integral, both compression terms, averaging with a moving matrix, and the scale arithmetic. In the 45-mode examples the discrepancy in (N16) evaluated by quadrature was below \(7\cdot10^{-17}\) in Hilbert-Schmidt norm. A naive numerical derivative at small scales was sensitive to subtracting the unit energy in the diagonal. Evaluating that diagonal as \(p_1^2+p_2^2+(p_3-1)(p_3+1)\) gave the errors in the output. Test constants and windows are chosen to avoid underflow or vacuous small-matrix projections.

**Audit [proved as used].** All dependencies are as in TWOSCALE.md. The additional arguments use only Fourier series, elementary Fourier inversion on the line, and matrix calculus. Two points that matter in this refinement are the order of conjugation in (N16)–(N18), which ensures that the remaining convolution always has range at most \(7a\), and the weighted boundary estimate (N12)–(N13). A product of two compressed convolutions need not commute.

**Limit [heuristic].** The scales in (N2) allow the total intermediate error in squared norm per energy to be of order \(\epsilon^{5/2}\). The commutator calculation pays this much already when \(\tau\) is of order \(a\sqrt\epsilon\). This proof leaves the unrestricted square-law upper bound open.
