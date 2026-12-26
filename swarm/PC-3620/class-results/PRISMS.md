# Backscattering in cones with arbitrary radial spread

**Theorem 15 (proved).** Use the 3D mid-gap coordinates of [NOTES.md](NOTES.md) and either equation. Let \(0<\delta\le1/2,\ 0<h_0\le1/4,\ K\ge1,\ Y=\log(2/\delta),\ A=10^{40}/h_0\). In the annulus
\[
                        \big||q|-2\big|<h_0
\]
select any \(N\ge0\) lines through zero. Let \(Z^2\) be the squared Fourier mass \(\sum |v_q|^2\) there at points farther than \(K\sqrt\delta\) from **all** selected lines. Then
\[
          w\le A^{1000}Y^{120}
            \left[(1+N^2(1+K)^2)\delta^2+\delta^{3/2}Z\right].        \tag{P1}
\]
In particular for fixed \(N,K,h_0\) the square bound up to logs holds if \(Z^2\le K\delta\). There is **no** condition on frequencies outside the annulus. This treats any finite number of grating directions, even if their reflections generate an infinite group, with arbitrary harmonics and arbitrary further structure off the annulus. Theorem 5 gives a lower log power for its more special direction systems. Here inside the annulus each line can also carry a tube of Fourier frequencies, with no restriction on how power is distributed radially.

**Idea.** For a pair of waves backscattered along the third axis, their momenta projected to the first two coordinates are equal. If this transverse momentum has size \(d\), the two velocities have determinant of order \(d\) in their plane. A spectral average with one displacement of order \(d\) and one of fixed size then costs \(1/d^2\), canceled by the area \(O(d^2)\). The slow couplings still have to be controlled. For this we refine angular cells only near the two poles, using prisms whose transverse bases have total boundary length of order \(d\) up to logarithms at distance \(d\) from the axis. The boundary cost cancels a \(1/d\) loss in the slow interaction estimate. We use random offsets of nested squares and integrate jointly with the momentum displacements. This permits the cells in any given estimate to be held fixed, even for an arbitrarily skew lattice. All claims in P.1–P.7 are **proved**.

## P.1. Setup and reduction

Suppose (P1) fails. Take \(h=10^5/A\) and use [CURVED.md](CURVED.md) C.1–C.7 with this \(h\) (so its \(A\) agrees with ours). In particular
\[
 b=h^2/1000,\quad l=A^{-12},\quad t=w/64,\quad r=10\delta,\quad
 M=10^{20},\quad L_*=100M.
\]
Here \(w\le4\delta,\ \delta<4 A^{-1000},\ \delta^2<t\le\delta/16\), and \(Y>100\). When \(N\ge1\), also \(K\sqrt\delta<2 A^{-500}\). Use \(\mathcal A\) from C.6, with \(p\in k+\Gamma^*\), \(||p|^2-1|\le b\), \(|s|\le l,\ |y|\le r\). Write \(D_0\) for the matrix \(D\) of C.1, \(R_0=(|D_0|+t)^{-1/2}\). We call its angular cells the coarse cells. These have diameter at most \(2 A^{-2}\) by C.2, including the exceptional cells (use the initial squares there). Only this diameter and independence of \(s,y\) are used for the refinement below. The compression of \(V\) in the frames of [MULTISCALE.md](MULTISCALE.md) M.1 is \(\mathcal V(s)\), and \(H=F-\delta\mathcal V(s)\) with \(F_p=|p+s|^2-1+2(p+s)\cdot y\).

Recall \(n(X)=\sum\min(1,\sigma_j(X)^2)\) for singular values \(\sigma_j\). We use (M8), (M9) of MULTISCALE.md including
\[
 n\left(\sum_{j=1}^m X_j\right)\le m\sum_{j=1}^m n(X_j),             \tag{P2}
\]
by the rank plus squared Hilbert–Schmidt characterization there and Cauchy–Schwarz. By (C2) and the full gap,
\[
               t/100\le8\mathcal A n(R_0(H-D_0)R_0).
\]
The slow transfers \(|q|<h\) here cost at most \(A^{60}Y^{80}\delta^2\) in integrated \(n\) by C.7. Transfers \(|q|\ge h\) away from \(||q|-2|<h\), and the transfers in that smaller annulus outside all tubes, cost at most \(A^{12}Y^6(\delta^2+\delta^3 Z^2/t)\) by (C3) with the tubes omitted from the matrix being estimated. Those estimates apply to the selections since the sums of squared coefficients do not increase, as in S.4–S.5 of [SECTORS.md](SECTORS.md).

Assign each remaining transfer to one eligible tube, with any fixed tie rule. For a single tube with unit direction \(e\) write \(\xi^\flat=\xi-(\xi\cdot e)e\), identified with two coordinates in a fixed orthonormal frame. Then \(|q^\flat|\le K\sqrt\delta\). We will show that the tube part \(U(s)\) of \(\mathcal V(s)\) obeys
\[
                    \mathcal A n(\delta R_0 U(s)R_0)
                      \le A^{200}Y^{100}(1+K)^2\delta^2.             \tag{P3}
\]
All these transfers cross coarse cells because of their length.

Put \(d_0=A^{-1}\). Select coarse cells meeting \(|\theta^\flat|\le d_0/10\) on the unit sphere of unshifted directions \(\theta\). In each selected cell the axial sign is fixed, \(|p^\flat|\le d_0/5\) and \(.99<|p\cdot e|<1.01\). We need only estimate \(U(s)\) between two selected cells. Call this part \(U_*(s)\) in this file. The symbol \(\mathcal U_{\rm phys}\) below will denote unrotated entries, to distinguish them from this restriction.

Indeed for any contributing pair in a coarse cell pair with at least one unselected end we have \(|p\times p'|\ge d_0/10\), by taking the cross product at the unselected end with \(q\), using \(|q\cdot e|\ge1.9\). Choose the parameter plane of this pair and orient for positive determinant. The projected determinant of \(2p,2p'\) is then at least \(d_0/4\) throughout the two cells by their angular diameter and the radial bounds. The secant change on the \(s\)-ball has representation bound \(\le100(l+r)+10^{11}\delta<d_0/8\) by M.2. The two-parameter estimate (M4), including the frame expansion as in (M6), gives
\[
 \mathbb E_s\|R_0(U-U_*)R_0\|_{\rm HS}^2
       \le 10^{14}Y^2(l^2d_0)^{-1}\|\mathcal U_{\rm phys}\|_{\rm HS}^2
\]
for the corresponding unrotated entries. This sums over blocks because \(R_0\) respects them. The \(k\) integral of the latter squared norm is at most 100 by unfolding the shell and Parseval, allowing three matrix components. Thus this part with factor \(\delta\) costs at most \(A^{30}Y^2\delta^2\) in integrated \(n\).

## P.2. The refinement

For the chosen \(e\) let \(d_i=2^{-i}d_0\), stopping at \(I\) with
\[
          10^5(1+K)\sqrt\delta\le d_I<2\cdot10^5(1+K)\sqrt\delta .
\]
We have \(1\le I\le 2Y\). For each \(i\) take an independent uniform offset \(\beta_i\) on the planar square \([-\epsilon d_i,\epsilon d_i]^2\), \(\epsilon=10^{-4}\). At displacement \(s\) use the squares in the **unshifted** transverse variables
\[
        B_i=b_i+[-d_i,d_i]^2,\qquad b_i=-s^\flat+\beta_i .
\]
They are nested, and \(B_0\) covers all the selected projections. Each region \(B_i\setminus B_{i+1}\) is called ring \(i\). Split it into four rectangles by extending the top and bottom horizontal sides of \(B_{i+1}\) to the sides of \(B_i\). In each take a partition into good planar cells and exceptional remainder as specified next. Take the entire central square \(B_I\) as exceptional. The construction in each ring uses only \(b_i,b_{i+1}\) and is equivariant under a common translation of both. In each selected coarse cell divide the momenta according to the planar cell of \(p^\flat\). Exceptional remainders may be kept together within each rectangle. Use consistent ties in all boundary assignments. The resulting three-dimensional cuts are by prisms parallel to \(e\). Leave the unselected cells unchanged. Let \(D_1\) be \(D_0\) with the couplings across these new subdivisions deleted, and \(R_1=(|D_1|+t)^{-1/2}\).

Here are the planar facts we need. Write \(\mathcal P=A^{10}Y^{70}\). In ring \(i\) the good cells are disjoint compact convex sets of diameter at most \(10^{-3}d_i\), with
\[
 \begin{array}{ll}
   \text{area of the exceptional part} &\le 10^9\mathcal P d_i^2\delta,\\
   \text{area inside good cells within }u\text{ of their complements}
                                    &\le 10^9\mathcal P d_i u .
 \end{array}                                                        \tag{P4}
\]
For any two points \(X,Z\) of one good cell, the disk of radius \(10^{-4}|X-Z|^2/d_i\) about their midpoint is in the cell. At each of at most \(1+J\) levels, \(J\le1+\log_2 Y\), the good cells come from a rectangular grid with bounded aspect ratio. A cell's scale is \(d_i R_j\) where \(R_j\) is the side in C.2. Its diameter is at most twice this scale. At most 20 cells arise in each grid rectangle, of side lengths between \(.2d_iR_j\) and \(d_i R_j\). The sum of the cell scales in the ring is at most \(80\mathcal P d_i\).

To verify the facts, run C.2 on the single face \([-1,1]^2\) and use its **planar coordinates**, scaling this square affinely to each rectangle. The construction and recurrence there work unchanged for one face. Alternatively take the fixed partition restricted to that face since every installed core lies inside its own triangle. The two coordinate scale factors are between \(.2 d_i\) and \(d_i\) by the square sizes and offsets. The diameter, number, sum of scales and (P4) now follow from C.2 using the face area Jacobian \(\ge1/6\), Lipschitz constant one of the chart to the sphere, and four rectangles. For the collar, a planar displacement \(u\) costs at most \(5u/d_i\) in the face. One can stop the segment on the first cell boundary. These estimates also follow by using the tube bounds in C.2.

For the disk assertion, a face cell is given by three inequalities
\[
                  z_\ell\cdot(1,x)-\tau_\ell |(1,x)|\ge0
\]
with \(|z_\ell|=1,\ \tau_\ell\ge1/2\). These conditions imply containment in the original triangle by the core construction, including when interpreted on the whole coordinate plane. Each left side is concave and 2-Lipschitz. On the face its negative Hessian is at least \(I_2/(2\cdot3^{3/2})\), by direct differentiation of the norm. Thus a midpoint of two points in the cell has slack at least \(.01\) times the squared coordinate distance in each inequality, by the quadratic midpoint bound. This gives a disk of radius .005 times the square of that distance before the affine scaling, more than sufficient after it. The same proof applies to a cell arbitrarily close to a rectangle boundary.

In this proof all per-cell estimates on transverse positions will use these entire planar cells before intersection with a coarse cell or with the kept shell. This is legitimate for the geometric bounds, and the actual matrices are compressions to the intersections.

## P.3. Averaging with the cells held fixed

Write \(\mathcal A_*\) for \(\mathcal A\) including the independent offsets. We detail two changes of variables.

1. At fixed \(s\), for a prescribed transverse position \(p^\flat\), the probability that it is in a good cell of ring \(i\) and within distance \(u\) of its exterior is at most
\[
                         10^{20}\mathcal P\,u/d_i .                  \tag{P5}
\]
In fact integrate first over \(\beta_i-\beta_{i+1}\), whose support has area at most \(16\epsilon^2d_i^2\). At fixed difference the construction translates with \(\beta_{i+1}\), so (P4) bounds the integral in that coordinate. Divide by the two square areas. This proves (P5), even for arbitrarily small \(u\).
2. For a pair of good rings \(i,j\), we may hold their geometry fixed while integrating in \(s\). Use the distinct indices in \(\mathcal J=\{i,i+1,j,j+1\}\), and put \(d=\min(d_i,d_j)\). For these offsets change variables to the \(b_m\), \(m\in\mathcal J\), with \(s\) unchanged. The Jacobian is 1. For fixed centres the admissible transverse shifts have diameter \(\le 3\epsilon d\), because the smallest square used for the offsets has half-side \(\epsilon d/2\). The axial length is at most \(2l\). With the centre integrals weighted by \(\prod_{m\in\mathcal J}(2\epsilon d_m)^{-2}\), the set where some admissible shift exists has weighted volume at most
\[
                                 10^{14}/d^2.                       \tag{P6}
\]
Indeed the centre of smallest scale ranges in \([-2,2]^2\). Every other centre is within \(2\epsilon d_m\) of it in maximum norm. Integrate those other centres first. We also pay \(\le l^{-3}\) for normalizing the \(s\)-ball. In particular, if a two-variable estimate for the unnormalized \(s\) integration costs \(B\) at a fixed third parameter ranging over an interval of length \(\le10d\), the combined cost is at most \(10^{15}l^{-3} B/d\), provided the same bound works at all admissible centres. We will sum the estimates for each ring pair before using (P6).

The centres of any other rings can be ignored in the pair estimates. Each matrix and weight on a refined good block depends only on its own ring centres, besides the coarse partition, \(k,s,y\). No conditional probability density obtained by dividing by the size of a small intersection of offset squares is needed.

## P.4. Restoring the slow couplings of two prisms

We prove
\[
        \mathcal A_* n(R_1(D_0-D_1)R_1)
                     \le A^{150}Y^{90}(1+K)^2\delta^2 .              \tag{P7}
\]
These transfers join different refined blocks of a **single** selected coarse cell, hence have length \(<h\) by C.1. First consider pairs with both ends good.

Let \(C,C'\) be the two disjoint good planar cells, in rings \(i,j\). Use closest points \(x_1,x_2\) in the plane, midpoint \(x_0\), \(n=(x_1-x_2)/|x_1-x_2|\) and planar perpendicular unit vector \(v\). The axial direction \(u\) here is \(e\) or \(-e\) chosen for positive axial coordinates in this coarse cell. Put
\[
           \zeta=(p^\flat-x_0)\cdot n,\quad
           B=(p^\flat-x_0)\cdot v
\]
and use the same definitions with primes. We have on the entire pair
\[
     \zeta>0,\quad -\zeta'>0,\quad B^2\le10^4\zeta,\quad
                         (B')^2\le10^4(-\zeta').                    \tag{P8}
\]
Indeed the line at \(x_1\) normal to \(n\) supports \(C\), by minimizing distance along segments. The disk in P.2 for \(p^\flat,x_1\) lies in this half-plane, so \(n\cdot(p^\flat-x_1)\ge 2\cdot10^{-4}|p^\flat-x_1|^2/d_i\). The assertion on the first side follows since \(B=(p^\flat-x_1)\cdot v\) and \(d_i<1\). Use the reverse normal on the other. The closest pair must be unique. If there were two, the midpoints of the corresponding endpoints would be at most as far apart, and the disk at a nontrivial midpoint would allow a further decrease.

Use four signed unit axes \(a_0\) of the transverse coordinate plane. On each good block let \(P_C\) project to \(p^\flat\)'s at distance at most \(L_*\delta\) from the complement of this **planar** cell, with zero projection on other blocks. Write \(P\) for their sum and set
\[
        D^a=D_1+M\delta(a\cdot s)P,\qquad R^a=(|D^a|+t)^{-1/2}
\]
for one of the axes \(a\) or zero. For the ordered pair assign a fixed axis \(a_0\cdot n\ge1/2\), using the first one in a fixed list. The two weights for the estimate will be \(R^{a_0}, R^{-a_0}\), with subscripts \(l,h\) as in C.4 and C.6 denoting spectral parts at absolute energies \(\le\delta\) and \(>\delta\), respectively. The letter \(l\) on a weight does not refer to a length. On this pair \(\zeta\le M\delta\) implies \(P_C=1\) because the midline already misses \(C\), and likewise for \(-\zeta'\). Thus (C8) applies with the present \(\zeta,\zeta'\), \(u,a_0\).

**Two-variable estimate.** Fix the ring centres as in P.3, also \(k,y\) and the coarse partition. Each of these matrices is now on a fixed block. For the two energy variables in C.4 use the translated parameters
\[
   s=\sqrt{1-z^2}\,e_\omega+zn-(1+x)u-x_0,\qquad
                  e_\omega=\cos\omega\,u+\sin\omega\,v .
\]
Here \(x_0\) is regarded as a transverse vector in space. This has the same Jacobian factor as C.4. On the admissible set \(|x_0|\le 3d_0,\ |x|,|z|,|\omega|\le 10d_0\), using
\[
 z=(s^\flat+x_0)\cdot n,\quad
 \sin\omega=(s^\flat+x_0)\cdot v/\sqrt{1-z^2},\quad
 x=\sqrt{1-z^2}\cos\omega-1-s\cdot u .
\]
At fixed centres the \(\omega\) range has length \(\le10d\) by P.3 and the derivative of these formulas on the small transverse set.

For any block \(U_{CC'}(s)\) of fixed selected entries of \(\mathcal V(s)\) on these two prisms we have
\[
 \int_{\text{admissible }s}
          \|R^{a_0}_{l,C} U_{CC'}(s) R^{-a_0}_{l,C'}\|_{\rm HS}^2\,ds
      \le 10^{15}dY^2\!
            \sum_{p,p'}\frac{|v_{p-p'}|^2}{\zeta-\zeta'+M\delta} ,     \tag{P9}
\]
where the sum uses the selected entries. We detail the applicability of (C9). Extend the two \(x,z\) variables to the box \(|x|,|z|\le10d_0\) at fixed such \(\omega\). In the two kinetic formulas (C10) the only change is precisely that \(B,\zeta\) now subtract the transverse midpoint. The quantities \(d_m=p\cdot u-1-x_m,\ T_m=\sqrt{1-z_m^2}\), using \(m\) as preimage index, are unchanged. This follows by writing \(p+s=T_m e_\omega+d_m u+Bv+\zeta n\). The potential and frame terms still use the actual \(s\) and its differences, in which \(x_0\) cancels. Thus (C11) holds without further changes. In the representation bounds use \(10d_0\) in place of \(l\). \(|s|\le 100 d_0\), \(|d_m|<.06\), \(|B|,|\zeta|\le1\), \(M\cdot100d_0<1\). The frame power series radius \(10^{-3}\) in M.2 allows this size. By (P8) the ratios \(B^2/|\zeta|,(B')^2/|\zeta'|\) used in C.4 are still bounded by \(10^4\). All errors in (C12) thus have the same bounds with \(10d_0\) in place of \(l\). In particular \(10^{12}\cdot 10d_0+4\cdot10^{12}/M<1/2\). Apply (C13) and the energy and frame estimates following it **before** the normalization in (C9). The factor is bounded by \(8Y^2\cdot10^8\) at a fixed \(\omega\), times 4 from (C8) and at most 3 from physical components. The Jacobian factor is at most 1 and the \(\omega\) length at most \(10d\). This proves (P9). The choice of axes and all projected-cell assignments in this use are fixed under the two-variable integration.

**Area summation.** For fixed \(q=p-p'\) and fixed axial coordinate of \(p\), \(p^\flat\mapsto(p')^\flat\) is a translation. The two-cell contribution is in a strip \(0<\zeta<n\cdot q=\zeta-\zeta'\), and has transverse diameter at most twice the smaller cell scale. Its planar area divided by \(n\cdot q+M\delta\) is at most twice that scale. As in C.5, for a fixed smaller cell the translate or inverse translate meets at most \(10^5\) partners at any fixed larger scale within the other ring. Indeed there are four grids, the side lengths are at least .2 times the larger scale, and each grid rectangle has at most 20 cells. At ring sizes \(d_i,d_j\) the sum of these bounds costs at most
\[
                             A^{20}Y^{72} d,\qquad d=\min(d_i,d_j).
                                                                    \tag{P10}
\]
For \(\max(d_i,d_j)\le 4d\) use the cell scale sums in P.2 in both rings, allowing \(J+1\) choices of the partner level. When \(D=\max(d_i,d_j)>4d\), **all** cells in the two rings have mutual distance at least \(.2D\), by the half-sides and the bounds on their offsets from \(-s^\flat\). Thus \(n\cdot q\ge .2D\) on every contributing pair. The total available planar area before this division is at most \(4d^2\) for a fixed translation, by using the smaller ring and disjointness. This proves (P10) also when one ring has many more geometrically small cells than the other.

The estimates in (P10) can be summed before intersection with coarse cells because the underlying two planar cells determine \(n\) independently of the coarse cell, and at a fixed pair of momenta the coarse-cell indicators have sum at most one. Allow both axial signs. Unfolding \(k\) amounts to integration in \(p\). The axial interval has length at most 4. Thus by (P9), (P10) and \(\sum |v_q|^2\le1\), the unnormalized integral for any fixed ring pair and centres costs at most \(A^{25}d^2Y^{74}\). By (P6) and \(l^{-3}=A^{36}\), summing over the \(I^2\) ring pairs gives, for the selection \(U^a\) of slow couplings assigned to axis \(a\),
\[
       \mathcal A_* \|R^a_l U^a(s)R^{-a}_l\|_{\rm HS}^2
                          \le A^{70}Y^{76}.                         \tag{P11}
\]
We have included the \(y\) integration of mass \(4\pi/3\). The off-diagonal entries of \(D_0-D_1\) on this selection are \(-\delta U^a\).

## P.5. The rest of the slow estimate

For the high spectral parts we use the \(y\) integration, as in (C16). At fixed \(s\) the partition, axes and projections are independent of \(y\). The total potential term in the modified blocks still has norm at most \(2\delta\). Thus for a radial pair \(\Pi_L,\Pi_{J'}\) of S.3, relative to \(|p+s|^2-1\), the \(y\)-integrated squared norm of
\[
        R^a_h\Pi_L U^a(s)\Pi_{J'} R^{-a}
       \quad\text{or}\quad R^a_l\Pi_L U^a(s)\Pi_{J'} R^{-a}_h
\]
is bounded by \(A^9Y/(LJ')\) times \(\|\Pi_L U^a(s)\Pi_{J'}\|_{\rm HS}^2\), as proved in C.6. Here \(J'\) is a radial label, independent of the grid depth.

Fix a transfer \(q\) of length \(0<Q<h\) and the ring \(i\) of the first end. The probability that this end is in a good cell of that ring while the second is outside the same planar cell is at most \(10^{20}\mathcal P Q/d_i\) by (P5). For this end also \(|(p+s)^\flat|\le2d_i\). The volume in \(\xi=p+s\) of
\[
  ||\xi|^2-1|\le L,\quad ||\xi-q|^2-1|\le J',\quad
                   |\xi^\flat|\le 2d_i
\]
is at most \(10^5 d_i L J'/Q\), using the kept radial range (in particular \(L,J'\le 4b\)). Indeed if \(\max(L,J')\ge Q/100\), use the thinner shell, integrate in the axial coordinate, and use transverse area \(\le4\pi d_i^2\). The absolute axial components are at least .9 on this set. If both labels are smaller than \(Q/100\), the coordinate along \(q\) has modulus below .03, so at fixed two squared lengths the circle in (S7) has radius \(\ge.9\). At fixed first radius the points allowed by the transverse constraint are in two balls of radius \(4d_i\) around the axial poles of that sphere. The azimuth length is at most \(100d_i\) by the chord formula. This proves the volume bound by (S7).

Multiply by the collar probability before summing over \(q\), using Parseval and at most two polarization components. Sum over the \(I\) possible row rings, then over the at most \((4Y)^2\) radial pairs as in (C16), including the factor for squaring the sum. This gives
\[
 \mathcal A_*\left(
     \|R^a_h U^a(s)R^{-a}\|_{\rm HS}^2+
     \|R^a_l U^a(s)R^{-a}_h\|_{\rm HS}^2\right)
                           \le A^{35}Y^{78}.                        \tag{P12}
\]

For the velocity changes and exceptional parts use just the axial displacement \(s\cdot e\). At fixed \(s^\flat\) and offsets the cuts are fixed. On selected blocks the axial velocity in the sign of the block is bounded below by 1, with the one-dimensional secant error bound in M.2. The artificial velocity change is independent of \(s\cdot e\) since \(a\perp e\). Hence, on these blocks, integration over the axial interval of \((R^a)^2\) has norm at most \(100Y\) before the ball normalization. The integral of \(\|R_1 U R_1\|_1\) for fixed pair selections \(U\) within these blocks is bounded by \(10^8Y\) times the trace norm of the unrotated entries, by (M7)'s factorization and frame argument (the larger \(10^{12}Y\) also suffices). In both assertions after normalizing and integrating in \(s^\flat\) the cost factor may be bounded by \(A^{15}Y\) against a uniform bound on the remaining integrals, since the planar area is at most \(\pi l^2\).

By (P4) the \(k\)-integrated rank of \(P\) is at most \(A^{20} Y^{71}\delta\), using \(L_*\delta\) for the collar size and axial length \(\le4\). For the exceptional remainder including the central square this rank bound becomes \(A^{20}Y^{71}(1+K)^2\delta\), using \(4d_I^2\) in the centre. Split the exceptional interactions into two pieces having the exceptional end on a specified side, assigning any with both ends exceptional once. For either piece the same estimate applies to unrotated rank and to squared Hilbert–Schmidt norm integrated in \(k\), by Parseval, including up to three components in the constants. The trace norm integral thus has this bound by Cauchy–Schwarz. Therefore
\[
 \begin{split}
 \mathcal A_* n(R^a M\delta(a\cdot s)P R^a)&\le A^{40}Y^{72}\delta^2,\\
 \mathcal A_*\|\delta R_1 U_{\rm exc}(s)R_1\|_1
                     &\le A^{40}Y^{72}(1+K)^2\delta^2 ,
 \end{split}                                                       \tag{P13}
\]
where \(U_{\rm exc}\) selects the exceptional slow interactions. In the first line use \(Ml\le1\) and the trace norm bound by \(\delta\,{\rm tr}(P(R^a)^2)\).

Exactly (C17), i.e. (M9) with every nested projection the identity, compares \(n(\delta R_1 U^a R_1)\) to the first counts in (P13) for \(a,-a\) and \(n(\delta R^a U^a R^{-a})\), with factor \(10^5Y^2\). Bound the latter count by the squared norm from (P11),(P12) with factor \(3\delta^2\). Use (P2) over four axes and the exceptional remainder. This proves (P7).

## P.6. The backscattering term on the refined blocks

We show
\[
           \mathcal A_* n(\delta R_1 U_*(s) R_1)
                        \le A^{80}Y^{80}(1+K)^2\delta^2.             \tag{P14}
\]
The exceptional terms cost at most the second bound in (P13) by exactly the same rank and Parseval estimates. In the axial integration the two ends now have opposite signs. The one-variable estimate needed for each separately can reverse the orientation, and the trace factorization in (S10) uses Cauchy–Schwarz, so this change has no effect.

Consider good cells in rings \(i,j\) at fixed centres as in P.3, \(d=\min(d_i,d_j)\). For any contributing pair, \(p\cdot e\) and \(p'\cdot e\) have opposite signs. At an admissible \(s\) the transverse positions \(x=p^\flat+s^\flat,\ x'=p'^\flat+s^\flat\) satisfy
\[
 .49 d_i\le |x|\le 1.5 d_i,\quad .49 d_j\le |x'|\le1.5 d_j,\quad
                           |x-x'|\le K\sqrt\delta\le 10^{-5}d .       \tag{P15}
\]
Thus the ring sizes are within a factor 4 of one another. Hold a pair of refined blocks fixed and take any one contributing pair and admissible \(s^0\) for them. Use \(u=e\) or \(-e\) oriented by the first end, and the unit vector \(n\) in the direction of the first transverse position at \(s^0\). By the cell diameter bound of P.2 and (P15), **all** momenta of these two blocks have components along \(n\) after the displacement \(s^0\) at least \(.47d\) and at most \(7d\). Here and below each assertion on blocks with no entries can be omitted.

Apply (M4) in the parameter plane \(u,n\), using the remaining perpendicular displacement as the third variable. The determinant of the two kinetic velocities at \(s^0\) (without \(y\)) is diagonal on the tensor product, bounded below by \(3d\), by the opposite axial signs and the transverse components just shown. The secants differ from their base velocities by the common addition \(s+s'-2s^0+2y\) in the two compared parameters and the derivative of the potential term. In the projected determinant the kinetic correction is linear in that common addition and in the difference of the base velocities. Its separated representation bound is at most
\[
             5(6\epsilon d+2r)+30d(4l+2r)<.1d .
\]
Indeed each of the transverse shifts moves by at most \(3\epsilon d\), axial ones by at most \(2l\). Apply the bounds on the two components of the base velocities. The terms containing the derivative of the potential cost at most \(10^{11}\delta<.1d\) by M.2. These estimates hold for all preimage pairs in the admissible domain. The proof of (M4) works on this intersection of a disk with offset squares since the secants are taken on the enclosing ball, only the actual preimages enter the Bessel estimate, and simple-spectrum approximations can be made on the enclosing disk. Consequently, after including the frame expansion, the two-variable integral of the squared weighted block norm is at most \(10^{14}Y^2/d\) times the sum of \(|v_{p-p'}|^2\) on its entries, using the full weights. The third variable ranges over length at most \(3\epsilon d\).

For every fixed \(q\), at fixed centres, the volume of available \(p\)'s in this ring pair is bounded by \(16d^2\) using the smaller square, translation by \(q\), and axial length at most 4. Add the squared norms across distinct blocks, unfold \(k\), and use Parseval. Thus the cost **before** normalization and centre integration is at most \(10^{16}Y^2 d^2\). By (P6) and the \(s\) normalization it is at most \(A^{40}Y^2\) per pair afterwards, independent of \(d\). Integrate also \(y\) and sum over \(I^2\) pairs, then include the \(\delta\) prefactor. Together with the exceptional estimate and (P2) this proves (P14).

## P.7. Completion

Use (M9) on the whole shell, with both reference matrices \(D_1\), both actual matrices \(D_0\), and every nested projection the identity. The norm hypotheses hold since both operators are block compressions of \(F-\delta\mathcal V(s)\) on the thin shell. This gives
\[
 n(\delta R_0 U_* R_0)\le 10^5Y^2\big[
         2n(R_1(D_0-D_1)R_1)+n(\delta R_1 U_* R_1)\big].
\]
The left side does not involve the auxiliary offsets. Integrate using (P7),(P14) and include the unselected interactions of P.1 by (P2). This proves (P3). In particular one comparison suffices per tube regardless of the number of radial scales.

Apply (P2) first to the \(N\) tube parts and then to the three groups of P.1, omitting an empty group. With \(t\ge\delta^{3/2}Z\) under the failure hypothesis, this yields
\[
       t/100 \le
         24\left[A^{60}Y^{80}\delta^2+
                 A^{12}Y^6(\delta^2+\delta^{3/2}Z)
                +N^2 A^{200}Y^{100}(1+K)^2\delta^2\right].
\]
This contradicts failure of (P1).

## P.8. Tests and scope

**Numerical.** The tests in CURVED.md, MULTISCALE.md and SECTORS.md are used for their respective intermediate estimates. In addition prism_geometry.py tests the planar midpoint slack, the change of variables in the joint average including very small intersections, the area estimates, and the two velocity signs near a tube. A first oversized triangle in the planar simulation had no core. This is allowed in C.2, and I reduced the test scale to sample nonempty cores. prism_secants.py tests the translated identities and the opposite-velocity determinant using small scalar and transverse matrices. The largest observed mixed determinant between distinct roots in the opposite-velocity test was below \(2\cdot10^{-9}\). The weighted Gram error in the translated test was below .004. The test parameters are enlarged to make them distinguishable in double precision. See the outputs with these stems.

**Limitation (proved about the estimate).** The comparison cost is charged separately for each tube. Covering a whole spherical annulus of fixed thickness with tubes of radius \(K\sqrt\delta\) at fixed \(K\) would require at least a constant times \(\delta^{-1}\) tubes, since on the sphere of radius 2 each tube meets two caps of total area at most \(10\pi K^2\delta\) for \(K\sqrt\delta\le1\), by the cap area formula. Thus applying (P1) with such a covering does not yield the unrestricted square law.

## P.9. Enlarging the tubes away from tangency

**Theorem 15a (proved).** Keep the constants of Theorem 15 and split \(0\le\big||q|-2\big|<h_0\) into one bin below \(\delta\) and dyadic bins \([\rho,2\rho)\), \(\rho=\delta,2\delta,\ldots\), intersected with that range. In the first bin put \(\rho=\delta\) as well. In **each** bin take at most \(N\) lines through the origin and allow the distance to this bin's lines to be \(K\sqrt\rho\). Let \(Z^2\) be the remaining squared Fourier mass in the entire annulus. Then
\[
       w\le A^{1000}Y^{120}
          \left[(1+N^2(1+K)^4)\delta^2+\delta^{3/2}Z\right].         \tag{P16}
\]
This allows the axes to change at every radial scale. The extra power of \(K\) here comes from using a covering within each tube. In particular with fixed axes it suffices that
\[
 \min_j \operatorname{dist}(q,\mathbb R e_j)
                  \le K\sqrt{\max(\delta,||q|-2|)}
\]
for occupied vectors in the annulus. No slow support assumption is needed.

**Proof.** Argue as in P.1 under failure, including the same reduction to \(h=10^5/A\). If \(N=0\), (C1) suffices. For each bin, split the allowed directions further by covering them with pieces such that \(|q^\flat|\le A^{-2}\sqrt\rho\) relative to the new axis on a piece. This takes at most \(A^6 N(1+K)^2\) pieces per bin. Indeed the initial unit directions lie in two spherical caps of chordal radius at most \(2K\sqrt\rho\) for each line, or the entire sphere if that radius exceeds 2. Take maximal separated sets of chordal spacing \(A^{-2}\sqrt\rho/4\), and compare areas of disjoint half-spacing caps to the enclosing enlarged caps, using area \(\pi R'^2\) for chordal radius \(R'\le2\) and total area \(4\pi\). This gives the count and the claimed transverse bound since \(|q|\le3\).

For each resulting piece repeat P.1–P.6 with the stopping scale for \(K=1\). In P.1's nonselected estimate the only needed tube size bound is \(|q^\flat|\ll d_0\), which holds. Through P.5 all estimates are unchanged, since they concern slow interactions. In the first bin (P15) still holds. For a dyadic bin with \(\big||q|-2\big|\ge\rho\), the good ring pairs with \(d\ge .001\sqrt\rho\) still obey (P15), hence the same estimate. It remains to treat the part on good ring pairs with \(d<.001\sqrt\rho\).

For these pairs, \(\xi=p+s,\ \xi'=p'+s\) satisfy
\[
    |\xi^\flat|,\ |(\xi')^\flat|\le .002\sqrt\rho,\qquad
       \max\big(||\xi|^2-1|,||\xi'|^2-1|\big)\ge\rho/100.            \tag{P17}
\]
Indeed the smaller ring gives the first bound for one end and \(|q^\flat|\le A^{-2}\sqrt\rho\) gives it at the other. If both detunings are below \(\rho/100\), each axial absolute component is within \(.011\rho\) of 1, with opposite signs. Thus \(\big||q\cdot e|-2\big|\le .022\rho\) and \(|q|-|q\cdot e|\le |q^\flat|^2\), contradicting the bin.

Use the \(y\) average at fixed \(s\), cells and offsets. For the high spectral parts of \(R_1\), use (S13) unchanged since \(|q|\ge1\), the matrix is a fixed selection for this average, and the volume bound (S7) is only increased by ignoring selections. For the low-low part make the dyadic radial split \(\Pi_L,\Pi_{J'}\) of P.5. Both the physical rank integral in \(k\) and the corresponding squared Hilbert–Schmidt integral before weighting are at most \(100\rho\min(L,J')\) on each radial pair. For rank use the smaller of the two available transverse disk times radial shell volumes from (P17), by integration on axial lines. For the squared norm use Parseval at each possible row or column. Hence the integrated trace norm has the same bound. By the second estimate of (S10), including the prefactor \(\delta\), the cost in integrated trace norm of the weighted low-low part on these radial pieces is at most
\[
         100 A^3Y\delta^2\,\rho\min(L,J')/(LJ')
                                      \le 10^4 A^3 Y\delta^2
\]
by the second part of (P17). These estimates hold for the whole indicated selection at once. Sum over the radial pairs as in S.5, then use (P2). This fits inside (P14) for \(K=1\) with the same slack, hence gives (P3) with \(K=1\) for each piece. The total number of pieces is at most \(4Y A^6N(1+K)^2\). Use (P2) and P.7 with that count. The resulting upper bound on \(t/100\) is at most
\[
       A^{220}Y^{105}\big[(1+N^2(1+K)^4)\delta^2+
                                                     \delta^{3/2}Z\big],
\]
contradicting failure of (P16).

**Numerical.** prism_radii.py tests (P17), the weight cancellation, the cap covering and the inequality converting rank and squared norm to trace norm. Its smallest sampled larger detuning divided by \(\rho\) was above .99, including a test at \(\rho=10^{-8}\).
