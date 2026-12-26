# Which Fourier modes can improve the exponent?

**Summary [proved].** For a scalar gap with midpoint \(\Lambda\), relative width \(b\), put
\[
 L=1+\log(1/\delta),\qquad
 B=1+\left(\sum_{q\in\Gamma^*}
       \frac{|\widehat V(q)|^2}
       {\max(\delta,\big||q|/\sqrt\Lambda-2\big|)^{2/3}}\right)^{1/2}.
\]
Then for every lattice and \(0<\delta\le1/2\),
\[
                      \boxed{b\le10^{150}L^{12}\delta^2 B.}                \tag{R1}
\]
In particular if the Fourier modes stay away from length \(2\sqrt\Lambda\) by a fixed fraction of \(\sqrt\Lambda\), **no exponent below 2 is possible**. This includes arbitrarily large amounts of low-frequency power. The same conclusion holds if the power within \(h\sqrt\Lambda\) of that length is bounded by \(C h^{2/3}\) for \(\delta\le h\le1\), with a common \(C\). In that case \(B=O(1+\sqrt{CL})\) by dyadic summation and Parseval. With no assumption, (R1) gives the exponent \(5/3\) with larger logarithmic and constant losses than [DETUNING.md](DETUNING.md).

The central estimate is a bound for the error of **smooth** momentum subdivision in one large cube. Subdivide again, at a scale chosen for each transfer separately. The new error enters through its square root. Iterating closes an estimate uniform in the transfer size. For two nearly opposite directions we combine this estimate with a radial cutoff. This proof uses [AVERAGING.md](AVERAGING.md), [TWOSCALE.md](TWOSCALE.md) and the initial reduction of [CROSSINGS.md](CROSSINGS.md). It is independent of NORMAL.md and DETUNING.md.

## 1. Notation and an estimate to be iterated [proved]

As in (U2), dilate the gap midpoint to 1. Now \(q\) denotes the rescaled transfer and the denominator in \(B\) uses \(\big||q|-2\big|\). Assume \(\delta\le10^{-40}\), since \(b\le4\delta\) suffices for larger contrasts.

We use matrices \(D\) as in (A1), including arbitrary direct sums thereof. Each block has momenta of lengths between .75 and 1.25 in one cube of side .01. The perturbation in each block is independent of the shift \(k\), Hermitian of norm at most \(\delta\). The same momentum may occur in different blocks. With \(N\) the total dimension, in particular the sum of the squared entries of the perturbation is at most \(N\delta^2\). Let \(C\) be the stacked smooth subdivision of (B7) at mesh \(r\), \(0<r\le1\), separately on each block. Keep only nonzero rows. Write \(D_f\) for the direct sum of the corresponding compressions. Thus \(C^*C=I\), \(\dim D_f\le8N\), and
\[
 Z=D_f C-CD
\]
is independent of \(k\), with no same-momentum entries. In this note \(M\) always denotes the sum of (A2), including over all blocks. Define
\[
 S_z(D)=z(D+\mathrm i z)^{-1},\qquad X_z=S_z(D_f)C-C S_z(D).
\]
Use the boxes \(Q_j\) centered at zero of coordinate half-length \(.01+.01j/H\), \(0\le j\le H=\lceil2L\rceil\). Write \(\langle\ \rangle_j\) for integration over \(Q_j\) in \(k\) only. The estimate (A4) from \(Q_j\) to \(Q_{j+1}\) holds with multiplier \(10^5 H\) in place of \(10^5\), by tiling with length \(.001l/H\) instead of \(.001l\).

Let \(A_j\) be the least constant at least 1, uniform in all these matrices of positive dimension, mesh sizes and \(\delta^2\le z\le1\), such that
\[
                \langle\|X_z\|_2^2\rangle_j\le A_j N\delta^2/r .          \tag{R2}
\]
Trivially \(A_j\le4/\delta^2\), by the operator bound 2 for \(X_z\). We will prove
\[
             A_j\le 10^{35}L^7\sqrt{A_{j+1}},\qquad
             A_0,A_1\le10^{72} L^{14}.                                    \tag{R3}
\]
As in TWOSCALE.md the subscripts 1 and 2 on matrix norms denote trace and Hilbert-Schmidt norms, respectively.

## 2. Using the next constant [proved]

Let \(D_1,D_2\) be two such direct sums with dimensions at most \(N'\). A fixed matrix \(W\) sends the second space to the first, with entries zero at equal momenta. Choose another mesh \(a\) for their two smooth subdivisions, now denoted by \(C_i,D_{i,f}\). Write \(W_f=C_1 W C_2^*\), so \(M(W_f)=M(W)\). As in (B9) suppose
\[
 \left\langle\|F_w(D_{1,f})^{1/2} W_f F_w(D_{2,f})^{1/2}\|_2^2
  \right\rangle_{j+1}\le 10^{12}K w^2 M(W),\qquad s\le w\le1,              \tag{R4}
\]
for some \(0\le s\le1\), \(K\ge1\), where \(F_w(x)=w^2/(x^2+w^2)\). Only positive \(w\) are considered. For \(\delta^2\le u\le v\le2\) we claim a decomposition
\[
 P_u(D_1) W P_v(D_2)=U+Y,
\quad
 \begin{split}
 \langle\|U\|_2^2\rangle_j
       &\le 10^{24} K H u\max(v,s) M(W),\\
 \langle\|Y\|_1\rangle_j
       &\le 10^{19}\sqrt K L H
            \sqrt{uv N'\delta^2 A_{j+1}M(W)/a}.
 \end{split}                                                             \tag{R5}
\]
Here \(P_u\) is the projection on \([-u,u]\). If \(v<u\), interchange by adjoints.

For clarity we check the changes needed to (B10)–(B14). With one of these two matrices, at \(u\le w<1\) use \(X_w,S_w,Z\) as in §1 for mesh \(a\), and \(Q_w'=F_w(D_f)^{1/2}\). We have
\[
 X_w=-S_w(D_f) Z S_w(D)/w,\qquad
 w\partial X_w=-S_w(D_f)(\partial D_f)X_w-X_w(\partial D)S_w(D).
\]
The last identity uses \((\partial D_f)C=C(\partial D)\). In any unit direction this gives \(w\|\partial X_w\|_2\le6\|X_w\|_2\), and
\[
     \|Q_w' Z P_u(D)\|_2\le\sqrt2 w\|X_w P_u(D)\|_2.
\]
Use (A4) at length \(w\) on \(X_w^*\) and (R2) on \(Q_{j+1}\). For the difference \(\Delta_w(u)=T_{2w}(u)-T_w(u)\) of the maps defined in TWOSCALE.md §4, the algebra preceding (B10) gives
\[
 \left\langle \|(Q_w')^{-1}\Delta_w(u)\|_2^2\right\rangle_j
 \le 10^9 H\,(u/w) A_{j+1} N'\delta^2/a .                               \tag{R6}
\]
Here \(72\cdot 37\cdot10^5<10^9\). The directions in (A4) may depend on the starting block of \(D\), since \(X_w\) maps each such block to its own subdivision.

The calculation in (B11) now gives
\[
 \left\langle\|F_w(D_{1,f})^{1/2} W_f T_{w'}(v)\|_2^2\right\rangle_j
                 \le 10^{22}HK w v M(W)
\]
for \(s,v\le w\le1\) and \(w'=w,2w\). In fact the multipliers there are \(4\cdot10^5 H\), \(10^3\) and the coefficient in (R4). The same estimate for the reversed matrix holds using \(W^*\). If the starting scale is at least 1 we just use (A5) with the larger window at that scale on the original matrices. Telescope as in (B12), starting at \(\max(v,s)\) and stopping at the first scale at least 1. Its initial product gives \(U\) by (B13), using the smaller window for the coupling estimate. Each of the two terms per scale in the remaining sum costs in trace norm the product of the square roots of (R6) and the coupling estimate, with the matching intermediate weight. This is exactly the calculation of (B14). There are at most \(4L\) scales. This proves (R5).

### When no transverse degeneracy occurs

If every nonzero block in \(W_f\) has representative momenta at distance \(d\) with
\[
 \delta\le a\le10^{-8},\qquad d\ge10^4 a,\qquad d\le .1,
\]
then (R4) holds with \(K=1,s=0\). Indeed the proof of (A8) applies with \(r=a\). The only use of the lower bound \(w\ge a^2\) is in the narrow cylinder of §4.1 there, where contribution from windows of widths below \(\delta\) forces \(d>1\), an impossibility here. In the proof of the frame the inequalities use \(\delta\le a\) and \(a\le10^{-8}\), and (A5) is used whenever one window is at least \(\delta\). These observations also show that the assumption \(a^2\le\delta\) may be omitted when using (A8) for \(w\ge a^2\), since in the opposite case (A5) suffices.

## 3. Proof of (R3) [proved]

Return to (R2). For \(z\le\delta^2/r\) use \(\|X_z\|_2^2\le
2\|S_z(D_f)\|_2^2+2\|S_z(D)\|_2^2\). The integral is at most \(10^4 z N\) by (A3) applied to the projections in the dyadic bound for \(F_z\) following (A7). Assume henceforth \(z>\delta^2/r\).

Split \(Z\) by lengths \(l\) of the transfers. The first group \(Z_0\) uses \(l\le q_0=10^{10}\delta\). The others \(Z_q\) use \(q/2<l\le q\) with successive upper endpoints \(2q_0,4q_0,\ldots\), stopping as soon as .02 is reached. Only transfers in a single original cube occur. From (B7),
\[
 M(Z_0)\le10^{12}N\delta^3/r^2,\qquad
 M(Z_q)\le200 N\delta^2\min(1,q^2/r^2)/q.                               \tag{R7}
\]
Indeed each squared perturbation entry at length \(l\) is multiplied in the sum by at most \(100\min(1,l^2/r^2)/l\).

For \(z\le u\le v\le2\), (A5) at widths \(u,\max(v,\delta)\) gives
\[
 \langle\|P_u(D_f) Z_0 P_v(D)\|_2^2\rangle_j
                          \le10^{22}uv N\delta^2/r .
\]
Here \(z>\delta^2/r\) and \(z\le1\). If \(r<\delta\), use instead \(M(Z_0)\le100 N\delta^2/r\) and \(z>\delta\), which give the same conclusion. For each other group take
\(a=10^{-10}q\) in (R5). This is at least \(\delta\). If a block of \((Z_q)_f\) is nonzero, representatives in that pair of supports are separated by at least \(q/2-8a\) and at most .02 since they are in the original large cube. Hence \(K=1,s=0\) work in (R4). Use \(N'=8N\) and (R7). For **each** group this gives (with \(Y=0\) for the first group)
\[
 \langle\|U\|_2^2\rangle_j\le10^{27}Huv N\delta^2/r,\qquad
 \langle\|Y\|_1\rangle_j\le10^{26}LH\sqrt{uv A_{j+1}}\,N\delta^2/r.      \tag{R8}
\]
In the second inequality the extra \(1/q\) from \(1/a\) is compensated by the square of the cutoff difference in (R7). The estimate also applies to \(v<u\) by adjoints.

Use the dyadic spectral blocks with endpoints \(u=z,2z,\ldots\) up to the first \(u\ge1\), and similarly for \(v\). They consist of the entire initial window and the subsequent differences of nested windows. Restrict (R8) to the appropriate blocks. From \(X_z=-S_z(D_f) Z S_z(D)/z\), the two outer multipliers cost at most \(4z/(uv)\) combined. Thus for a decomposition \(X_z=U_*+Y_*\) obtained by summation, the triangle inequality in the integrated square norm and the integrated trace norm gives
\[
 \langle\|U_*\|_2^2\rangle_j\le10^{34}L^7 N\delta^2/r,\qquad
 \langle\|Y_*\|_1\rangle_j\le10^{31}L^5\sqrt{A_{j+1}}\,N\delta^2/r .
\]
We used \(z/\sqrt{uv}\le1\), \(H\le3L\), and at most \((4L)^3\) triples. Finally pair both terms against \(X_z\). Pointwise
\[
 \|X_z\|_2^2\le\tfrac12\|X_z\|_2^2+\tfrac12\|U_*\|_2^2+2\|Y_*\|_1,
\]
as \(\|X_z\|\le2\). This proves the first claim in (R3). The sum of the powers of the coefficient on iteration is below 2, and \((4/\delta^2)^{2^{1-H}}\le2\) for \(L\ge90\). This proves (R3).

## 4. Nearly opposite momenta [proved]

We give a version of (R4) for a radial group. Suppose all the nonzero entries of \(W\) have lengths \(l\ge1/16\) with
\[
      h/2\le |l-2|\le h,\qquad \delta\le h\le2 .
\]
Take
\[
 a=10^{-10}h^{2/3},\quad s=a^2\delta^2/h^2,\quad K=10^{16}.               \tag{R9}
\]
Then (R4) holds. It also holds for \(|l-2|\le h\) when \(h=\delta\), without the lower bound on \(|l-2|\). In this last case use (A8) directly, as \(s=a^2\). In all cases \(a\ge\delta\) and \(a\le10^{-8}\).

To verify the first assertion let \(J,G\) be two subdivided supports with nonzero block \(Z\) of \(W_f\), and denote the matrices there by \(D,E\). Write \(d\) for the distance of the representative momenta. Then \(d\ge 1/16-8a\ge10^4a\). Use the proof of (A8) on this pair, with mesh \(a\). As before, for spectral windows of widths \(s\le u,v\le2\), if either width is at least \(\delta\), (A5) already suffices. For smaller widths the transverse region outside the narrow cylinder is covered by (A9)–(A11). We need only bound
\[
                    \|P_u(D)ZP_v(E)\|_2^2
\]
integrated over the cylinder \(0\le\rho<1000a/d\), in the coordinates \((z,\rho,\varphi)\) of AVERAGING.md §4.1. For there to be a contribution one needs \(d>1, |z+d/2|\le18a/d\), and both \(z,z+d\) have absolute values between .8 and 1.4 with opposite signs. Indeed both representative free energies are within \(18a\) of zero, and \(\rho\le1000a\).

**Radial cutoff.** On this contributing region each nonzero entry of \(Z\) has at least one free energy of magnitude \(\ge h/10\). Otherwise, the two shifted momenta have transverse lengths at most \(1004a\), and their longitudinal components have opposite signs and absolute values differing from 1 by at most
\[
            (h/10+(1004a)^2)/(1+.79) < .06h .
\]
Their distance then differs from 2 by at most
\(.12h+(2008a)^2/1.5<h/2\), since the transverse part enters quadratically. This contradicts the support assumption.

Let \(f\) be a differentiable cutoff between 0 and 1, zero for \(|x|\le h/20\), 1 for \(|x|\ge h/10\), with \(|f'|\le40/h\) (a sine squared on each transition). Write \(F,G'\) for the corresponding free-energy diagonal cutoffs on the two supports. Thus
\[
 Z=F Z+Z G'-F Z G',\qquad
 \|P_u(D)F\|,\|G'P_v(E)\|\le 40\delta/h .                               \tag{R10}
\]
The latter bounds follow by multiplying by the free diagonal on the spectral subspaces, of norm there at most \(2\delta\), and dividing on the support of the cutoff.

For fixed transverse variables integrate in \(z\) on the contributing region. The integral of \(\|ZP_v(E)\|_2^2\) is at most \(10v\|Z\|_2^2\), by the one-dimensional argument in AVERAGING.md §4.1 in the longitudinal coordinate \(z+d\). The other side has the bound \(10u\|Z\|_2^2\). We also have
\[
             \int\|Z G' P_v(E)\|_2^2\,dz\le10^{10}v\|Z\|_2^2.              \tag{R11}
\]
Indeed tile on this line with length \(.001h\) and retain intervals meeting the contributing region. On them the longitudinal parameter \(z+d\) has constant sign, absolute value in \([.79,1.41]\), and total length less than 2. The argument of §4.1 there still bounds the integral of the projection on either such segment by \(10v I\), since \((2\cdot.79-8a)\|X\|^2\le3\) in the frame calculation. As in (A4), in the integral of the squared norm this costs at most
\[
 20v\int \left(\frac{\|ZG'\|_2^2}{.001h}
            +.001h\,\|Z\partial_z G'\|_2^2\right)dz.
\]
Applying this directly could lose a factor \(1/h\). We use the cutoff support to avoid that loss.

For each column momentum of \(Z\) the scalar function \(g(z)\) on the diagonal of \(G'\) is 1 except on an interval of length at most \(h/4\), on the retained longitudinal range. Its free energy is strictly increasing with derivative at least 1 there and the region \(|x|<h/10\) has length at most \(h/5\). Write \(ZG'=Z+Z(G'-I)\). Apply the displayed moving bound just to the second part. The two integrated squared norms before their length weights are bounded by \((h/4)\|Z\|_2^2\) and \((h/4)(120/h)^2\|Z\|_2^2\), by summing over columns. The constant part uses the projection integral directly. Twice the sum of the resulting bounds is below (R11). This also proves (R11) on subsets by positivity.

Using (R10) on one side of each term and integrating these bounds on the other side costs at most \(10^{14}(\delta/h)^2(u+v)\|Z\|_2^2\). The transverse disk has area at most \(\pi 10^6a^2\), so the integral on the cylinder is bounded by
\[
              10^{22}uv M(Z)
\]
since \(u,v\ge a^2\delta^2/h^2\) and \(\|Z\|_2^2\le2.5 M(Z)\). Adding the other regions, forming the dyadic resolvent weights as in (A8), and summing over the blocks gives (R4) with (R9).

## 5. Compressing an annulus with overlapping pieces [proved]

Let \(H_{\mathcal A}\) be the compression of the true pencil at midpoint 1 to the annulus of TWOSCALE.md §1. The momenta \(p\) run over \(\kappa+\Gamma^*\) in the annulus. Write \(N_0\) for their number. For now keep \(\kappa\) fixed. Make a smooth partition \(C\) with plateau as follows. Use a cubic grid of side .005 with a uniformly random offset. In each coordinate use 1 in the interval assigned to that grid cell except for distance \(\beta=10^{-22}\) of its endpoints. Across the strip of width \(2\beta\) centered at a common endpoint interpolate the two adjacent functions by \((\cos\theta,\sin\theta)\), with \(\theta\) linear from 0 to \(\pi/2\). Outside the enlarged interval the function is zero. Take products in the three coordinates and stack restrictions to the nonzero supports, obtaining an isometry \(C\). Each support is within a cube of side .01. The sum over functions of squared differences between momenta at distance \(l\) is at most \(10^{46}\min(1,l^2)\), by the same telescoping estimate as for (B7).

Let \(D\) be the direct sum of the compressions of \(H_{\mathcal A}\) to these supports. Put
\[
 Z=DC-C H_{\mathcal A},\qquad W=Z C^*,\qquad
 J=(|D|+t)^{-1/2},\qquad K_t=J W J.
\]
Here \(\delta^2\le t<.001\) is to be chosen. Neither \(Z\) nor \(W\) depends on the shift \(k\). They need not be Hermitian. When summing squared entries at transfers in any prescribed subset, multiplying by \(C^*\) preserves the total, since each input position maps into copies of that position. The commutator formula of (B8) gives the bound
\[
 M(W_{\mathcal T})\le10^{46}N_0\delta^2
           \sum_{q\in\mathcal T,\ q\ne0}|\widehat V(q)|^2
                                     \min(|q|,1/|q|)                      \tag{R12}
\]
for restriction to any transfer set \(\mathcal T\). There are no same-momentum entries. This construction replaces the sharp initial partition of TWOSCALE.md, so there is no separate error from small transfers across a sharp boundary.

### 5.1 Large singular values

We prove for the number \(m\) of singular values of \(K_t\) greater than \(10^{-10}\),
\[
      \langle m\rangle_0\le10^{125} N_0 L^{12}\delta^2 B
                         \qquad (t\ge\delta^2 B).                       \tag{R13}
\]
As in §3, use dyadic windows with endpoints \(t,2t,\ldots\) through the first at least 1. For outer projections \(P_u,P_v\) with \(u\le v\), split \(W\) into the following groups.

1. For \(|q|\le10^{10}\delta\), use (A5) at \(u,\max(v,\delta)\). As \(v\ge\delta^2\), the integrated squared Hilbert-Schmidt norm of this term between the two projections is at most \(10^{66}uv N_0\delta^2\), by (R12).
2. For the remaining transfers of length less than \(1/16\), group dyadically as in §3, truncating at \(1/16\). For a bin with upper scale \(q_*\) use \(a=10^{-10}q_*\) and apply (R5) with \(N'=8N_0\), \(K=1,s=0\). The representative distances lie between \(q_*/2-8a\) and \(1/16+8a\), so §2 applies. Here \(M(W_{\mathcal T})\le10^{46}N_0\delta^2 q_*\).
3. For all longer transfers use \(|\,|q|-2|\le\delta\), then dyadic radial bins \(h/2<|\,|q|-2|\le h\), with \(h=2\delta,4\delta,\ldots\) through 1. For the last bin one can truncate the upper endpoint to 2 and include all remaining distances up to 2, using \(h=2\) for lengths not yet covered with radial distance greater than 1. Equivalently, stop at the first dyadic upper bound at least 1, then if necessary add the rest with \(h=2\). Use (R9) and (R5) with \(N'=8N_0\). For bin power \(\mu=\sum_{q\in\mathcal T}|\widehat V(q)|^2\), one has
\[
 \begin{split}
 M(W_{\mathcal T})&\le10^{46} N_0\delta^2\mu,\qquad
 \sqrt{\mu}/h^{1/3}\le B,\\
 \mu s/v &\le \delta^2 B^2/t\le B,\qquad
 \sqrt{\mu/a}\le10^5 B .
 \end{split}
\]
Consequently each group admits (R5)'s decomposition or the first group's direct estimate, with bounds
\[
 \langle\|U\|_2^2\rangle_0\le10^{88} L uv N_0\delta^2 B,\qquad
 \langle\|Y\|_1\rangle_0\le10^{95} L^9\sqrt{uv}\,N_0\delta^2 B.
\]
Here use \(A_1\le10^{72}L^{14}\) and \(H\le3L\). Use adjoints for reversed window sizes. Restrict to the dyadic spectral blocks and multiply on both sides by \(J\), at cost \(2/\sqrt{uv}\). Summing over at most \(8L(4L)^2\) triples gives \(K_t=U_*+Y_*\) with
\[
 \langle\|U_*\|_2^2\rangle_0\le10^{94} L^7 N_0\delta^2 B,\qquad
 \langle\|Y_*\|_1\rangle_0\le10^{98} L^{12} N_0\delta^2 B .
\]
The singular subspace argument of (B5), with threshold \(10^{-10}\), gives
\(m\le4\cdot10^{20}\|U_*\|_2^2+2\cdot10^{10}\|Y_*\|_1\). This proves (R13).

### 5.2 A lower count in a gap

Take
\[
                       t=10^{138} L^{12}\delta^2 B .
\]
If \(t\ge.001\), the elementary \(b\le4\delta\) gives (R1). Suppose that \(g=(1-\delta)b/2>2\cdot10^9t\). Then as in TWOSCALE.md §1, \(H_{\mathcal A}\) has no eigenvalue of magnitude at most \(10^9 t\), since the omitted block costs at most \(4\delta^2\). Thus
\(\|S_t(H_{\mathcal A})\|\le10^{-9}\).

Set \(U=J(D+\mathrm i t)J\), so \(\|U^{-1}\|\le\sqrt2\). By the singular value decomposition write \(K_t=K_0+K_1\) with \(\|K_0\|\le10^{-10}\) and \(K_1\) of rank \(m\). The identity \((D+\mathrm i t-W)C=C(H_{\mathcal A}+\mathrm i t)\) gives
\[
       (U-K_t)J^{-1}C S_t(H_{\mathcal A})=t J C .
\]
Since \(T=(U-K_0)^{-1}\) exists, this yields
\[
    C S_t(H_{\mathcal A})
      =t J T J C+J T K_1 J^{-1} C S_t(H_{\mathcal A}).
\]
The second term has rank at most \(m\). The first differs from \(S_t(D)C\) by norm at most \(4\cdot10^{-10}\), since \(\|T-U^{-1}\|\le4\cdot10^{-10}\). Thus \(S_t(D)C\) has at most \(m\) singular values above \(2\cdot10^{-9}\). On the window \(P=P_{t/3}(D)\) the resolvent multiplier has modulus above .9. It follows by testing right singular subspaces that \(PC\) has at most \(m\) singular values above \(10^{-7}\). In particular
\[
                         \|PC\|_2^2\le m+10^{-14}\operatorname{tr}P.       \tag{R14}
\]

Now also integrate over \(\kappa\) in the reciprocal cell, and average over the offset. Denote the resulting full brackets by \(\langle\ \rangle\) as in TWOSCALE.md. By tiling, the integrated \(N_0\) before the shift average is at most 9, so \(\langle\operatorname{tr}P\rangle\le 288 t\) by (A3) and the factor 8 for duplication. The cylinder count proving (B3) gives \(\langle\operatorname{tr}P\rangle\ge10^{-9}t\), since every original index occurs at least once. Closed projection endpoints cause no problem for that lower estimate.

Let \(R\) project onto all copies of momenta within \(\beta\) of any grid face. Then \(CC^*\ge I-R\), since off the strips the index has just one copy with multiplier 1. Hence
\[
               \langle\|PC\|_2^2\rangle\ge
               \langle\operatorname{tr}P\rangle-\langle\operatorname{tr}(PR)\rangle
                             \ge10^{-9}t-4\cdot10^5\beta t .
\]
Indeed the probability for an index to be in the strips is at most \(6\beta/.005\), giving an offset and cell integrated rank of \(R\) at most \(10^5\beta\) before the shift integral. Apply (A3). With \(\beta=10^{-22}\), (R14) forces \(\langle m\rangle\ge10^{-10}t\), contradicting (R13), which gives at most \(9\cdot10^{125} L^{12}\delta^2 B\). Thus \(g\le2\cdot10^9 t\), proving (R1).

## 6. Checks

**Numerical.** Run scripts/recursive.py for the smooth subdivisions, moving resolvent identities, dyadic block expansion, nearly opposite geometry, free-energy cutoffs, rank calculation and parameter arithmetic. These tests include direct integration of the resolvent comparison along a longitudinal line, and examples where the full resolvent is small but the compressions have zero eigenvalues. See scripts/recursive.out. The tests for (A8) and (B10)–(B14) are in joint_frames.py, two_scale.py and telescope.py. All are small-case tests only.

**Dependencies [proved as used].** The estimates in this proof descend from the companion notes listed in the summary. No new published theorems are used.

**Limitation [heuristic].** The proof allows substantial power in a radial window of width \(\delta\) around 2. In this case the narrow cylinder can cost the full transverse area, and the recursive estimate still pays for a mesh of size \(\delta^{2/3}\). The argument alone does not rule out a wider gap using such modes.
