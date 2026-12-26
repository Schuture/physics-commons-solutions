# Angular concentration near twice the wavenumber

**Summary [proved].** This is a further obstruction for three-dimensional scalar media. An improvement on the power 2 requires a spread of the relevant Fourier modes over many directions. For example, if the transfers near twice the gap wavenumber approach a fixed finite set of directions to within the square root of their radial tolerance, then no power below 2 is possible, even with unrestricted power near zero and near twice the wavenumber. The directions can depend on the medium. I use a version of the recursive estimate that keeps track of the area in the shift variables. There is also a direct trace estimate in the region where the two unperturbed energies cannot both be small.

## 1. Statement and notation [proved]

Let \(b\) be the relative width of a gap and \(\Lambda\) its midpoint. As in RECURSION.md, dilate to midpoint 1, writing \(q\) for a reciprocal vector divided by \(\sqrt\Lambda\), and \(\mu(q)\) for the corresponding \(|\widehat V|^2\). Put \(L=1+\log(1/\delta)\). For \(|q|\ge1/16\) let \(d_q=\big||q|-2\big|\). Only lengths up to 2.5 enter. Group the transfers of length in \([1/16,2.5]\) as follows.

* Take \(d_q\le\delta\) with \(h=\delta\), then \(h/2<d_q\le h\) with \(h=2\delta,4\delta,\ldots\) up to the first scale at least 1. If necessary add all remaining transfers with \(h=2\).
* In each group at scale \(h\), partition the directions into finitely many subsets each contained in a ball of Euclidean radius \(\sqrt h\) on the unit sphere (distance in the ambient space). Partitions of just the directions with positive mass suffice. Write \(\mu_{hi}\) for the mass in subset \(i\) at that scale.

Then with \(D_{\rm ang}=1+\sum_{h,i}\sqrt{\mu_{hi}}\), for \(0<\delta\le 1/2\),
\[
                    b\le 10^{250} L^{14}\delta^2 D_{\rm ang}.           \tag{Y1}
\]
In particular \(D_{\rm ang}\le1+\sum_{1/16\le |q|\le2.5}|\widehat V(q)|\), where the notation for the coefficients uses the same relabeling. The bound with directional masses can be much smaller. If the number of subsets needed at each scale is at most \(C h^{-d/2}\) and the mass in the radial group is at most \(C h^\beta\) for \(0\le d\le2,\ 0\le\beta\), then
\[
       b\le 10^{252}(1+C) L^{15}\delta^{2-\max(0,d/4-\beta/2)} .         \tag{Y2}
\]
Indeed apply Cauchy-Schwarz within each group, taking the constant \(C\) in the hypotheses at least 1. For the finitely many possible scales \(h>1\) one may use the total mass bound 1. In particular \(d=0,\beta=0\) work for uniformly bounded numbers of caps with the indicated radii. For a fixed number of rectifiable curves of bounded total length, take \(d=1\) when the directions on each radial group are within \(O(\sqrt h)\) of these curves. Cover each curve by arcs of length at most \(\sqrt h\) and subdivide the enlarged balls by a fixed factor. The constants are uniform if the stated bounds are uniform. Groups bounded a fixed distance away from length 2 always fit these conditions after increasing \(C\), by covering the whole unit sphere at a fixed scale.

Use [AVERAGING.md](AVERAGING.md) (A1)–(A11), the matrices and telescoping identity of [TWOSCALE.md](TWOSCALE.md) §§3–5, and [RECURSION.md](RECURSION.md) §§1–3,5. We specify the changes in detail. Assume \(\delta\le10^{-40}\), since \(b\le4\delta\) suffices otherwise. All matrix norms with subscripts 1 and 2 denote trace and Hilbert-Schmidt norms. Each \(D\) is a finite direct sum as in RECURSION.md §1. In each block all momenta \(p\) are in the annulus \(.75\le |p|\le1.25\) and in one cube of side .01, and
\[
                 D=\operatorname{diag}(d_p)+E,\qquad
                 d_p=|p+k|^2-1,\qquad \|E\|\le\delta ,
\]
with fixed Hermitian \(E\) independent of the shift \(k\). The shift boxes \(Q_j\) have half-length \(.01+.01j/H,\ 0\le j\le H=\lceil2L\rceil\), and \(\langle\cdot\rangle_j\) integrates there. In particular (A4) applies from \(Q_j\) to \(Q_{j+1}\) with constant \(10^5 H\), by tiling with length \(.001 l/H\). Write
\[
 P_u(D)=\mathbf1_{[-u,u]}(D),\quad S_w(D)=w(D+\mathrm i w)^{-1},\quad
 Q_w(D)=|S_w(D)|,\quad M(W)=\sum_{p,p'} |W_{pp'}|^2/|p-p'|
\]
using the last expression only with zero entries at equal momenta. The two uses of \(Q\) will be distinguished by the matrix argument or specified by name.

## 2. Estimates in a ball of shifts [proved]

For this section let a pair of momentum sets be in the **same** large cube. Integrate over any of the shift boxes intersected with a ball of radius \(R>0\) in \(k\), with arbitrary center. The following versions of (A5) and (A8) hold.
\[
 \begin{split}
 \int\|P_u(D) W P_v(E_1)\|_2^2\,dk &\le10^{15} R u v M(W)
               &&(\max(u,v)\ge\delta),\\
 \int\|Q_w(D) W Q_w(E_1)\|_2^2\,dk &\le10^{18} R w^2 M(W)
               &&(\text{separated small pieces}).
 \end{split}                                                           \tag{Y3}
\]
Here \(E_1\) denotes a second matrix of the same type, the windows are in \((0,2]\), and in the second line the two supports lie within \(4a\) of representatives in them, at distance \(d\ge10^4a\) from one another, with \(\delta\le a\le10^{-8}\).

For the first line label the larger width \(v\). If \(v\ge R\), use (A3) in one direction and transverse area at most \(\pi R^2\), giving \(4\pi u R^2\|W\|_2^2\). Otherwise use the proof of (A5) with the tiling for (A4) enlarged in shifts by at most \(.003v\), within the allowed larger boxes of AVERAGING.md. The free integral (A6) on this enlarged set gains a factor proportional to \(R\). Indeed for each pair \(p,p'\), write \(p+k=z e+\rho e_2\) along \(e=(p'-p)/|p'-p|\) and the orthogonal plane. If \(\rho\ge.3\), the azimuth of the intersection with a ball of radius \(2R\) has length at most \(20\pi R\) by the chord formula.

**Close to the axis.** Here we use the difference of free energies. For \(l=|p'-p|<.02,\ \rho<.3\) in the enlarged box, \(|z|\ge.5\) since \(|p+k|>.67\). Thus \(|d_{p'}-d_p|\ge .9l\). For the free weights of common width \(v\) in the proof of (A5) the product of squared weights is at most
\[
   6\min(1,v^2/l^2)\left(
          \frac{v^2}{v^2+d_p^2}+\frac{v^2}{v^2+d_{p'}^2}\right).
\]
The integral of either weight along the axis over this region is at most \(10v\) by changing variables on the two signs of \(z\). The transverse area is at most \(4\pi R^2\). Thus this part costs at most \(2000 R v^2/l\) using \(R\le1\) and \(\min(1,v^2/l^2)\le v/l\). When \(R>1\) simply use the unlocalized estimate. Together these estimates give the free integral bound \(3000 R v^2/l\) on the enlarged set. Using the multipliers \(2\cdot10^5(4+144)\) and 8 from (A5) proves the first line.

For the second line, use dyadic projections as in (A8). Whenever either projection width is at least \(\delta\) the first estimate applies. For both widths below \(\delta\), at any contributing shift the representative free energies have magnitudes \(\le18a\). Thus the longitudinal coordinate relative to the first representative satisfies \(|z+d/2|\le18a/d\), so \(\rho\ge .3\). The frame (A9) applies as \(1000a/d\le .1\), and the azimuth gains the factor \(10R\) exactly as above. Indeed the set of angles whose rays intersect a ball of radius \(R\) at transverse distance \(\rho\ge.3\) has this bound, by comparing any two such intersection points and projecting to the transverse plane. Sum the dyadic weights with factor at most 64 to get (Y3).

## 3. A localized comparison and how to use it [proved]

For a fine subdivision of mesh \(a\) use the smooth stacked isometry \(C\), fine compression \(D_f\), and defect \(Z=D_f C-CD\) of (B7)–(B8) in TWOSCALE.md. Choose one representative momentum in each nonempty fine block. Let
\[
       X_z=S_z(D_f)C-C S_z(D).
\]
For any center \(c\in\mathbb R^3\), let \(\Pi_R(k)\) retain the entire fine blocks whose representatives satisfy \(|p+k-c|\le R\). Let \(A_j\) be the least constant at least 1 such that
\[
 \left\langle\|\Pi_R X_z\|_2^2\right\rangle_j
             \le A_j N\delta^2 R/a
       \quad(\delta\le a\le1,\quad R\ge a,\quad \delta^2\le z\le1)         \tag{Y4}
\]
for every center and system of dimension \(N>0\). We will prove
\[
                  A_j\le10^{60}L^7\sqrt{A_{j+1}},\qquad
                  A_0,A_1\le10^{122}L^{14}.                              \tag{Y5}
\]
Trivially \(A_j\le4/\delta^2\) since \(R\ge a,\ \|X_z\|\le2\).

Here is a coupling estimate using the next constant. For two such systems \(D_1,D_2\) of dimensions at most \(N'\), use subdivisions \(C_1,C_2\) with a common mesh \(a\ge\delta\), \(a\le1\). Let \(W\) be a fixed matrix from the second original space to the first, with no equal-momentum entries. Write \(W_f=C_1 W C_2^*\), so \(M(W_f)=M(W)\). Multiply its blocks between fine pieces \(I,J\) by scalar factors \(\chi_{IJ}(k)\) to form \(B(k)\). Suppose the following hold for some \(R>0,\ B_*\ge\max(a,R)\), and \(G\ge \min(R,1),\ G>0\).

1. Each factor has magnitude at most 1, is \(C^1\) with gradient bounded by \(100/R\), and vanishes outside a ball of shifts of radius \(10R\), which may depend on \(I,J\).
2. Wherever the block is active, its two fine representatives plus \(k\) are in balls of radii \(B_*\) about fixed centers, one center for each **whole** system.
3. For \(0<w\le1,\ w\le R\), on the support of each factor the integral over the next box of
\[
       \|Q_w(D_{1,I})(W_f)_{IJ}Q_w(D_{2,J})\|_2^2
\]
is at most \(10^{21}G w^2 M((W_f)_{IJ})\). Here \(D_{i,I}\) denotes the relevant fine block.

It suffices to impose these conditions on nonzero blocks of \(W_f\). In the applications \(G=R\) or \(G=1\). For \(\delta^2\le u\le v<1\), the telescoping decomposition gives
\[
 \begin{split}
 P_u(D_1) C_1^* B C_2 P_v(D_2)&=U+Y,\\
 \langle\|U\|_2^2\rangle_j
       &\le10^{40} H G u v\, M(W),\\
 \langle\|Y\|_1\rangle_j
       &\le10^{32}L H
                \sqrt{uv N'\delta^2 A_{j+1} (B_*/a)\,G M(W)} .           \tag{Y6}
 \end{split}
\]
For the reversed window order take adjoints.

**Coupling calculation.** Use the maps \(T_w(v_0)\) and differences \(\Delta_w(v_0)\) of TWOSCALE.md §4, separately on each system, and \(Q_w\) for the corresponding fine resolvent magnitudes. For \(0<v_0\le w<1\), \(w'=w,2w\), we have
\[
 \left\langle\|Q_w B T_{w'}(v_0)\|_2^2\right\rangle_j
       \le10^{38}H G w v_0\, M(W)\min(1,R/w).                            \tag{Y7}
\]
Indeed use (B11)'s proof with \(Y_0=C_2^*H_{w'} B^* S_w(D_{1,f})^*\), where \(H_{w'}=F_{w'}(D_{2,f})\) if \(w'<1\), otherwise \(I\), and \(F_{w'}=Q_{w'}^2\). The desired norm is at most \(2\|P_{v_0}(D_2)Y_0\|_2\). Apply (A4) with length \(l=\min(w,R)\). As in (B11), for the squared norm of \(Y_0\) plus \(l^2\) times the squared norm of its derivative we can use, summed over active pairs including the supports of derivatives,
\[
       10^6\sum_{I,J}
          \|Q_w(D_{1,I})(W_f)_{IJ}Q_w(D_{2,J})\|_2^2 .
\]
Here \(C_2^*\) is a contraction, the resolvent factors preserve the blocks, and the extra differentiated scalar costs at most \(100\) times the product bound 3 of (B11). One can use the specified derivatives separately for each original output block before summing. When \(w\le R\) assumption 3 suffices. For \(w>R\) bound the integrals instead by \(5000 R^3\|(W_f)_{IJ}\|_2^2\) by volume. This costs at most \(10^{16} H v_0 R^2 M(W)\) up to an additional factor 10 for the numerical constants, using \(|p-p'|\le2.5\). Since \(w<1\) now implies \(G\ge R\), (Y7) follows. The same proof works for \(B^*\).

**Difference calculation.** On either side, keeping the blocks in the ball of condition 2, we have
\[
 \left\langle\|\Pi_{B_*} Q_w^{-1}\Delta_w(v_0)\|_2^2\right\rangle_j
 \le 10^{11} H (v_0/w)\max(1,w/B_*) A_{j+1} N'\delta^2 B_*/a .             \tag{Y8}
\]
In fact the algebra before (B10) and in (R6) works on each individual fine output block. It gives
\[
 \|\Pi_{B_*} Q_w^{-1}\Delta_w(v_0)\|_2
                      \le 6\sqrt2\|\Pi_{B_*} X_w P_{v_0}(D)\|_2.
\]
Here the factor \(\sqrt2\) uses \(v_0\le w\), and \(X_w=-S_w(D_f) Z S_w(D)/w\). The derivative bound \(w\|\partial X_w\|_2\le6\|X_w\|_2\) from (R6) holds separately on each fine output block because the derivative of \(D_f\) intertwines with that of \(D\) through \(C\). Use (A4) on the adjoint separately for each such block with length \(\min(w,B_*)\), retaining tiles meeting the selected region. The enlargement of the ball to radius \(2B_*\) contains all these tiles. This handles the sharp selection without differentiating it. Apply (Y4) on \(Q_{j+1}\) with the doubled radius to obtain (Y8).

Telescope as in (B12), with \(B(k)\) in place of \(W_f\), starting at \(v\) and doubling up to the first scale at least 1. For the first product use \(\|Q_v^{-1}T_v(v)\|\le2\) and (Y7) at \(v_0=u\) after taking adjoints. In each remaining product, use Cauchy-Schwarz between (Y7) and (Y8), inserting the selection in (Y8) by condition 2. The extra factors satisfy \(\min(1,R/w)\max(1,w/B_*)\le1\). With at most \(4L\) scales and two terms per scale this proves (Y6).

## 4. Proof of the localized comparison [proved]

Return to (Y4), writing \(r\) for its mesh to distinguish the new subdivision scale. At \(z\le\delta^2/r\) use the two terms of \(X_z\) directly. For every selected output row the integral of the squared row norm of \(S_z(D_f)\) is at most \(10^3 z\min(1,R^2)\), by (A3), the dyadic expansion of \(Q_z^2\) and the transverse area bound in the ball of shifts. The same bound holds for the corresponding row of \(C S_z(D)\), since a row of \(C\) uses just one original index with coefficient at most 1. There are at most \(8N\) rows. This gives \(10^5N\delta^2 R/r\) as an upper bound.

Suppose \(z>\delta^2/r\). Use \(Z=D_f C-CD\) grouped into transfers of length at most \(10^{10}\delta\) and dyadic groups of lengths \((q/2,q]\) thereafter as in (R7). Write \(Z_0,Z_q\) for these groups. For \(z\le u\le v\le2\), apply the first line of (Y3) to each pair of blocks with \(Z_0\), taking width \(\max(v,\delta)\) on the second. We have
\[
 \left\langle\|\Pi_R P_u(D_f)Z_0 P_v(D)\|_2^2\right\rangle_j
      \le 10^{27} R u v\,N\delta^2/r.
\]
Indeed \(M(Z_0)\le10^{12}N\delta^3/r^2\) and \((\delta/r)\max(v,\delta)\le v\). For each \(Z_q\),
\[
                    M(Z_q)\le200N\delta^2\min(1,q^2/r^2)/q .             \tag{Y9}
\]
If \(v\ge1\) simply apply the first line of (Y3) again with widths \(u,v\). For \(v<1\) apply (Y6) with \(D_1=D_f,\ D_2=D,\ N'=8N,\ W=Z_q,\ a=10^{-10}q\ge\delta\). On every original block of \(D_1\) use a scalar cutoff equal to 1 when its representative plus \(k\) is in the selected ball, supported in the doubled ball. This factor is inherited by all its finer pieces. Use a cosine squared on the rescaled transition, giving the derivative in condition 1. Thus \(C_1^* B C_2\) is just \(Z_q\) with this smooth multiplier on the left, commuting with \(P_u(D_1)\). After applying (Y6) we can restrict on the left to \(\Pi_R\).

Use \(B_*=50(R+q)\) about the given center on both sides. This contains the new selected representatives, since in an active block there is a transfer of length at most \(q\), the first mesh had diameter at most \(4r\le4R\), and both new pieces have diameter at most \(4a\). The representatives of the two new pieces are separated by at least \(q/2-8a>10^4a\) and are in the same original large cube. Thus (Y3) on the doubled ball gives condition 3 with \(G=R\). By (Y9) we have
\[
 \frac{\sqrt{R(R+q)}}q\min(1,q/r)\le\frac{2R}{r}.
\]
Consequently for **each** group there is a decomposition into two terms, the first bounded in integrated squared Hilbert-Schmidt norm by \(10^{44}HuvN\delta^2 R/r\), the second in integrated trace norm by \(10^{43}LH\sqrt{uv A_{j+1}}N\delta^2 R/r\). The reversed order of windows follows by adjoints, keeping the selection on the fine side.

Use \(X_z=-S_z(D_f)Z S_z(D)/z\) with dyadic spectral blocks \(u,v\) starting at \(z\) up to the first scale at least 1 as in (R8). Selection commutes with the left spectral multipliers. Restricting to the blocks costs at most \(4z/(uv)\) for the two resolvent factors and \(1/z\) together. Sum at most \((4L)^3\) terms using \(H\le3L,\ z\le\sqrt{uv}\). The decomposition \(\Pi_R X_z=U_*+Y_*\) satisfies
\[
 \begin{split}
 \langle\|U_*\|_2^2\rangle_j&\le 10^{51}L^7 N\delta^2 R/r,\\
 \langle\|Y_*\|_1\rangle_j&\le 10^{48}L^5\sqrt{A_{j+1}}N\delta^2 R/r .
 \end{split}
\]
Pairing with \(\Pi_R X_z\), whose operator norm is at most 2, gives \(\|\Pi_R X_z\|_2^2\le\|U_*\|_2^2+4\|Y_*\|_1\). Thus \(A_j\le10^{60}L^7\sqrt{A_{j+1}}\). The geometric sum of powers on iteration is below 2 and \((4/\delta^2)^{2^{1-H}}\le2\), which proves (Y5).

## 5. One patch of directions at the long transfers [proved]

Take the original overlapping plateau partition of RECURSION.md §5 and use its \(D,W\), keeping the base parameter \(\kappa\) and the grid offset fixed. Fix one subset of directions at scale \(h\) in §1, with a unit vector \(e\) as center, and let \(W_0\) denote the corresponding part of \(W\). Here transfer is taken from column momentum to row momentum. Write \(m\) for the power \(\mu_{hi}\) of this subset. Then
\[
             M(W_0)\le 10^{46} N_0\delta^2 m,\qquad \dim D\le 8N_0       \tag{Y10}
\]
by (R12). For \(\delta^2\le u\le v\le2\) we show a decomposition
\[
 \begin{split}
   P_u(D) W_0 P_v(D)&=U+Y,\\
   \langle\|U\|_2^2\rangle_0&\le10^{90} L uv N_0\delta^2 m,\\
   \langle\|Y\|_1\rangle_0&\le10^{135} L^9\sqrt{uv}\,N_0\delta^2\sqrt m .
 \end{split}                                                           \tag{Y11}
\]
If \(v\ge\delta\), (A5) suffices with \(Y=0\). Assume \(v<\delta\) hereafter.

### 5.1 The transverse part

Put \(R=\sqrt h\). For \(h>\delta\) we have \(h/2\le d_q\le h\). Subdivide both copies of \(D\) at mesh \(a=10^{-10}R\), which is at least \(\delta\). Take a pair of fine blocks of \(C W_0 C^*\) with a nonzero entry. Write \(p_1,p_2\) for their representatives, \(d=|p_1-p_2|\), \(m_0=(p_1+p_2)/2\), and \(\rho\) for the distance of \(m_0+k\) from the line through 0 parallel to \(p_1-p_2\). Use the product of two factors in (Y6).

* The first equals 1 on \(|m_0+k|\le 5R\) and vanishes for \(|m_0+k|\ge10R\).
* The second vanishes on \(\rho\le .05R\) and equals 1 for \(\rho\ge .1R\).

Use cosine squared or sine squared transitions as in §4. The product has gradient bounded by \(100/R\). On its support both representatives plus \(k\) are in the balls of radii \(20R\) about \(e,-e\) respectively, since \(|q/2-e|\le R+h/2\) for the given transfer \(q\), and the representative offsets cost at most \(8a\). Also \(d\ge1/16-8a\) and \(\rho\ge .05R>1000a/d\). Therefore the estimate in condition 3 of (Y6) holds with \(G=1\) at **all** the required scales. Use (A5) if either dyadic projection width is at least \(\delta\), and the transverse frame proof (A9)–(A11) otherwise, restricted to this region. That proof only needs the hypotheses on mesh and separation and \(\rho\ge1000a/d\). In particular no minimum window \(a^2\) is needed.

Apply (Y6) with \(B_*=20R\), \(j=0\), \(N'=8N_0\) and these factors. By (Y5) and (Y10) the contribution \(P_u C^* B C P_v\) satisfies (Y11) with constants \(10^{89},10^{130}\). When \(h=\delta\) take this contribution and \(B\) to be zero.

### 5.2 The remaining matrix and its support

Write \(W_{\rm rem}=W_0-C^* B C\), taking simply \(W_0\) when \(h=\delta\). Each entry is the corresponding entry of \(W_0\) multiplied by a number between 0 and 1. Indeed the multiplier subtracted from 1 is a sum of products of squared partition functions times the scalar factors. The products used as weights sum to 1. They are fixed in \(k\). Thus the gradient of each multiplier is bounded by \(100/R\).

For an entry between momenta \(p,p'\) put \(q=p-p'\), \(c=(p+p')/2+k\). When \(h>\delta\), the remainder vanishes at this entry if \(\max(|d_p|,|d_{p'}|)\le h/100\). To see this note
\[
               |c|^2=1-|q|^2/4+(d_p+d_{p'})/2,\qquad
               2 c\cdot q=d_p-d_{p'} .
\]
A length at least \(2+h/2\) is impossible. For \(|q|\le2-h/2\) this yields \(.36 h\le |c|^2\le1.01h\), with longitudinal component at most \(.16 h\le.23 R\) since \(|q|\ge1/16\). Hence the transverse length exceeds \(.5R\). Replacing the two momenta by their representatives changes \(c\) by at most \(4a\) and the unit axis by at most \(16a/|q|\). Both factors of §5.1 are therefore 1 on every pair used in this entry, as claimed. In the opposite direction, where the multiplier has nonzero gradient, the representative midpoint is within \(10R\) of zero after shifting. The two identities above imply \(\max(|d_p|,|d_{p'}|)\le 300R\), using \(|c|\le 11R,\ |q|\le2.5,\ R\le\sqrt2\).

Let \(\phi\) be a \(C^1\) cutoff of magnitude at most 1 equal to 1 on \([-1,1]\), zero off \([-2,2]\), between 0 and 1 with derivative at most 2 in magnitude. Resolve the remainder by multiplying its entries first by \(\phi(d_p/h)\phi(d_{p'}/h)\), then using differences of such products at scales \(s, s/2\) for \(s=2h,4h,\ldots\) up to the first scale at least 1. If \(h\ge1\) only the initial term occurs. This is a partition because \(|d_p|,|d_{p'}|\le1\). For the initial term use \(s=h\).

Every piece is supported where both free energies are at most \(2s\) in magnitude, and, except for the initial term at \(h=\delta\), at least one has magnitude \(\ge s/100\). Split each such piece into a row part and a column part by a multiplier zero for \(|d_p|\le s/200\), one for \(|d_p|\ge s/100\), with derivative in \(d_p\) bounded by \(400/s\), and its complement. The column part then requires \(|d_{p'}|\ge s/100\) up to its boundary. Denote any resulting piece by \(A(k)\), including the unsplit initial piece for \(h=\delta\). For all entries and every unit shift derivative we have
\[
         |A_{pp'}|+s|\partial A_{pp'}|\le10^6 |(W_0)_{pp'}| .            \tag{Y12}
\]
In fact \(|\partial d_p|\le3\). The derivative of the multiplier for \(W_{\rm rem}\) matters only when \(s\le600R\), by the preceding support calculation for differences, and \(h\le 2R\) for the initial term. The other factors satisfy the indicated bounds by construction.

There is an important restriction in ordinary momentum as well. On the support of any such piece the two momenta shifted by \(k\) are within \(10\sqrt s\) of \(e,-e\), respectively. Indeed \(|1-|q|^2/4|\le 2h\), so \(|c|\le2\sqrt s\), and \(|q/2-e|\le R+h/2\le 2\sqrt s\).

### 5.3 Trace cost of these pieces

For a row part \(A\) or the unsplit term, first
\[
                 \langle\|A P_v(D)\|_2^2\rangle_0
                        \le10^{26} H v s\, M(W_0).                        \tag{Y13}
\]
Use (A4) on the adjoint, with length \(s\), and (Y12). Indeed the integral of \(\|A\|_2^2+s^2\|\partial A\|_2^2\) over the next box is bounded by \(10^{16}s^2 M(W_0)\), since on the support of each entry or its derivative both free energies are in \([-2s,2s]\). The volume with this property is at most \(8\pi s^2/|q|\) by (A6)'s change of variables, before enlarging constants. This proves (Y13) and similarly the reversed bound on a column part.

Let \(J(k)\) denote the diagonal projection on the momenta \(p\) with \(|p+k-e|\le10\sqrt s\). For the fixed perturbation \(E=D-\operatorname{diag}(d_p)\),
\[
 \begin{split}
  \langle\|P_u(D)J\|_2^2\rangle_0 &\le10^5 N_0 u s,\\
  \langle\|P_u(D) E J\|_2^2\rangle_0 &\le10^5 N_0 u s\,\delta^2 .
 \end{split}                                                           \tag{Y14}
\]
Apply (A3) for each column separately on the restricted ball of shifts, whose transverse area is at most \(100\pi s\), and use dimension at most \(8N_0\). In the second line the fixed column has squared length at most \(\delta^2\). Each column is in its original block.

For a row part, take the diagonal \(T\) equal to \(1/d_p\) on the selected momenta with \(|d_p|\ge s/200\), zero elsewhere. We have
\[
       P_u(D) A P_v(D)=(P_u(D) D J-P_u(D) E J)\,T A P_v(D).
\]
Consequently the integral of the trace norm is at most
\[
       (u+\delta)(10^5 N_0 u s)^{1/2}
           \frac{200}s (10^{26} H v s\,M(W_0))^{1/2}
                 \le10^{45}\sqrt{Huv}\,N_0\delta^2\sqrt m .               \tag{Y15}
\]
Use (Y13)–(Y14), Cauchy-Schwarz and \(u\le\delta\). For a column part interchange the sides, using \(v\le\delta\). For the unsplit piece at \(s=h=\delta\), pair \(P_u(D)J\) directly with \(A P_v(D)\). The factor \(s\) from the two square roots then supplies the other \(\delta\) in (Y15). Summing at most \(8L\) pieces proves (Y11) with the transverse part of §5.1 included.

## 6. Count and conclusions [proved]

The shorter transfers \(|q|<1/16\) in \(W\) have the bounds for the first two groups of (R13), independently of the long transfers. Specifically, for \(u,v\ge t\ge\delta^2\), in the case \(v\ge u\) use (A5) at \(u,\max(v,\delta)\) and (R12) for lengths \(\le10^{10}\delta\). For dyadic groups thereafter use (R5) with \(s=0,\ a=10^{-10}q_*\) at the upper length \(q_*\), as in RECURSION.md §5.1. The power bounds needed there are \(M\le10^{56}N_0\delta^3\) in the first group and \(M\le10^{46}N_0\delta^2 q_*\) in a subsequent group, directly from (R12). Thus each shorter group has (Y11) with \(m=1\). Use adjoints when \(v<u\).

**Summing the angular pieces.** In (Y11), the second terms \(Y\) can be summed in integrated trace norm using \(\sum_{h,i}\sqrt{\mu_{hi}}\). For the first terms \(U\) at each fixed \(h\), the **sum** of these terms has the first bound of (Y11) with \(m=\sum_i\mu_{hi}\le1\). Indeed if \(v\ge\delta\) use (A5) on the whole radial group. For \(v<\delta\), \(U\) comes only from the initial product \(T_v(u)^* B T_v(v)\) in (Y6), or is zero for \(h=\delta\). The mesh, representatives and scalar factors of §5.1 are identical for all caps at fixed \(h\). Hence that same product for the combined matrix is the sum in question. Its estimate uses only (Y7), which requires conditions 1 and 3 of §3, both valid pair by pair without any common angular center. The center in condition 2 was used only in (Y8), for the trace norm terms. The transfer sets are disjoint so the \(M\) values in (Y10) add.

With \(J_t=(|D|+t)^{-1/2}\), take the dyadic spectral blocks of (R13) and decompose \(J_t W J_t=U_*+Y_*\). There are at most \((4L)^2\) window pairs, the multiplier cost on each is at most \(2/\sqrt{uv}\), and there are at most \(8L\) length or radial groups. Triangle inequalities now give
\[
 \langle\|U_*\|_2^2\rangle_0\le10^{96} L^7 N_0\delta^2,\qquad
 \langle\|Y_*\|_1\rangle_0\le10^{139} L^{12} N_0\delta^2 D_{\rm ang}.
\]
Use the singular value count at threshold \(10^{-10}\) as in (R13). Its shift integral is at most \(10^{151} L^{12} N_0\delta^2 D_{\rm ang}\). Take
\[
                         t=10^{185} L^{12}\delta^2 D_{\rm ang}.
\]
If \(t\ge.001\) the elementary bound suffices. Otherwise suppose \((1-\delta)b/2>2\cdot10^9 t\). By (R14) and the calculation following it the singular value count must be at least \(10^{-10}t\) after further integration in the base variable and averaging over the offset. This contradicts the upper estimate since the base integral of \(N_0\) is at most 9. This proves (Y1).

## 7. Audit

**Numerical.** scripts/directional.py and scripts/directional.out test the geometry in both regions, the near-axis free bound, the localized resolvent norm in shift balls, block masks and reconstruction, off-shell support, factorization, trace inequalities, scale choices and angular aggregation. In the first small tests the projected off-shell terms were zero, so the included tests also take wider windows and a larger perturbation. The measured ratio in a trace versus two Hilbert-Schmidt norm bound reaches .72 in those cases. The underlying resolvent, frame and counting estimates have the independent tests specified in RECURSION.md and AVERAGING.md.

**Dependencies [proved as used].** This uses the cited reductions and estimates in the submission. No additional external results are used.

**Remaining limitation [heuristic].** Uniform angular spread can make the cap bound worse than the radial estimate in PROFILE.md. Concentration onto a curve, even with all the mass allowed there, gives the exponent \(7/4\) in (Y2). For the full sphere with unrestricted mass the present argument leaves the exponent \(5/3\) of the other proofs unimproved. A naive triangle inequality summing the first terms of (Y11) cap by cap before squaring would lose an additional power of the angular sum. The common transverse mask at fixed radial scale is important to avoid that loss.
