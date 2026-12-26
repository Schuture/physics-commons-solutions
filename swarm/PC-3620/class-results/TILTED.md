# Averaging near two opposite angular cells

**Theorem 42 (proved).** Use either 3D problem as in [NOTES.md](NOTES.md). Take \(0<\delta\le1/2,\ 0<h\le1/4,\ A=10^5/h,\ Y=\log(2/\delta)\). On the annulus \(\big||q|-2\big|<h\) put
\[
    B=\sup_{\delta\le r\le1}
         r^{-1/3}\left(\sum_{||q|-2|<h,\ ||q|-2|\le r}|v_q|^2\right)^{1/2}.
\]
Then
\[
                          w\le A^{700}Y^{135}\delta^2(1+B).        \tag{T42}
\]
As in Theorem 38 one can use just a subset \(Z\) of the annulus in the definition of \(B\) if one adds \(B_0\) in the parentheses, for the cluster groups of [CURVED.md](CURVED.md) comprising the rest.

In particular **squared mass at most \(K r^{2/3}\) at radial distance at most \(r\) from 2**, for \(\delta\le r\le1/4\), suffices for a square bound up to logs. No slow structure or angular distribution is excluded. Without any hypotheses take \(h=1/4\) and \(B\le\delta^{-1/3}\), giving
\[
               W_3(\delta),\ W_{\rm M}(\delta)
                 \ \le\ 2(4\cdot10^5)^{700}Y^{135}\delta^{5/3}.     \tag{T43}
\]
This strengthens the powers in both [Theorem 38](RADIAL.md) and [Theorem 26](FILTER.md) by a method independent of time propagation.

**Idea.** As in Theorem 38, measure the error from a fine angular partition by a first moment. We improve its interaction estimate (H41). For two fine cells we locate their unit energy directions after a common momentum shift. When the sum of the two directions has size \(u\), the determinant of two velocities is of order \(u\). Average in boxes of transverse width proportional to \(u\) and normal width proportional to \(\omega=\max(\delta,u^2)\). A Jacobian loss together with the averaging volume costs \(1/(u^2\omega)\). The volume of momentum labels is also of order \(u^2\omega\) for each transfer in the main shells. This cancellation continues **below** \(u=\sqrt\delta\). It leaves only pairs even closer to opposite, which we estimate by the small area of a disk and the necessary free radial detuning. We give the changes to Theorem 38 in full. All statements through §5 are **proved**.

## 1. One group at radial scale \(r\)

Assume \(\delta<4 A^{-700},\ \delta^2<t\le\delta/16\). For now we do not need a gap. Use the setting and notation of [RADIAL.md](RADIAL.md) §1, through the definition of the two averages. Group the transfers in \(Z\) by \(r=\delta,2\delta,4\delta,\ldots\) through the first radius at least \(h\). Take the first group up to distance \(\delta\) from length 2, then distances in \((r/2,r]\). Thus \(r\le 1/2\) for the needed groups. Write \(Z_r^2\) for the squared mass in one group, \(\mathcal W(s)\) for its compressed matrix, and set
\[
          a=10^{-4} r^{2/3},\qquad 1\le K\le1/a,\qquad \rho=Kt .
\]
In particular \(\delta\le10^{-30} a\) and \(\rho\le\delta/(16a)<1\).

Use [RADIAL §2](RADIAL.md) with \(d\) replaced by \(a\) to form the finer reference \(F\), with \(R_F=(|F|+\rho)^{-1/2}\). Its cells have diameter at most \(2 A^{-3}a\) on the unshifted sphere. Both (H40) and (H44) hold with this replacement. Those arguments require only the upper bound on the starting side, the estimate \(\mathcal P\le A^{15}Y^{70}/a\), and \(\delta^2<t\le\delta/16,\ t\le\rho\le1\). In particular the construction in C.2 can have \(J=0\) when the starting side is already below \(\sqrt\delta\). The uncovered area then satisfies the same bound, by the estimate for uncovered area of the first squares. Neither (H40) nor (H44) uses (H41).

We show
\[
 \mathcal A_2\|R_F\delta\mathcal W(s) R_F\|_{\rm HS}^2
      \le A^{150}Y^{14}\delta^2 Z_r^2
                     \left[1+\frac{\delta^2}{\rho a}\right].        \tag{T44}
\]
It suffices to treat the two low ends \(|F|\le\delta\), writing \(R_l=R_F\mathbf1_{|F|\le\delta}\). With one high end use (S13) of [SECTORS.md](SECTORS.md) in \(y\) at fixed \(s\), as in the proof of (H41), with cost \(A^{20}Y^6\delta^2 Z_r^2\) including the sum over radial labels. In proving the rest of (T44) we omit the common \(\delta\) in the matrix.

For each fine cell \(C\) choose a fixed unit direction \(\theta_C\) in it, independent of \(s,y\). For instance one may use the direction of a first label assigned to the cell and omit empty cells. For \(|s|\le3l\) define
\[
 m_C(s)= -s\cdot\theta_C+
       \sqrt{1-|s|^2+(s\cdot\theta_C)^2},\qquad
 n_C(s)=m_C(s)\theta_C+s,\qquad
                  u_{CC'}(s)=|n_C(s)+n_{C'}(s)|.
\]
These are respectively the unshifted radius giving physical length one, the resulting unit vector, and a measure of the separation from opposite incidence. The functions \(n_C\) are 3-Lipschitz. For any \(p\) in the cell, \(f_p(s)=|p+s|^2-1\), one has
\[
             |p+s-n_C(s)|\le |f_p(s)|+10 A^{-3}a.                  \tag{T45}
\]
Indeed factor the difference of squared lengths along the unshifted radius, whose coefficient \(|p|+m_C+2s\cdot\theta_C\) is at least 1.9. Changing the unshifted direction costs at most \(2 A^{-3}a\) in unit norm. Throughout the large shell used here \(|f_p(s)|\le2b,\ b=h^2/1000\), with \(l=A^{-12}\). For contributing cell pairs \(u_{CC'}(s)<1.1\), since the chord between the two unit vectors is at least \(1.75-4b-20 A^{-3}a>1.74\).

## 2. Very close to opposite

At each fixed \(s\) take the whole matrix blocks with \(u_{CC'}(s)\le a\). They are independent of \(y\) before weighting. Use the radial indices \(L,J\) of S.3 at \(f_p(s),f_{p'}(s)\), starting at \(\delta\). Assume \(L\ge J\) by swapping the two ends if needed. For any contributing pair, with \(P=p+s,\ P'=p'+s,\ q=P-P'\), we have
\[
            |P+P'|\le2a+4L,\qquad L\ge r/10 .                      \tag{T46}
\]
The first follows by (T45). For groups after the first,
\[
      3r/2\le|4-|q|^2|\le4L+|P+P'|^2\le4L+8a^2+32L^2,
\]
which implies the second since \(L\le4b\), \(a^2\le10^{-8}r\). In the first group use \(L\ge\delta=r\).

At fixed transfer, the volume in \(P'\) is at most \(10^5 J (a+L)^2\). Indeed \(\big||P'|^2-1\big|\le J\) and \(2P'=P+P'-q\) place the direction in a cap about \(-\hat q\) of chordal radius at most \(20(a+L)\), by normalization. Use cap area and radial integration. This volume estimate bounds the integrated squared Hilbert–Schmidt norm of the unweighted selected matrix by \(2\cdot10^5 J(a+L)^2 Z_r^2\), by summing over transfers and unfolding in \(k\). The cap bound applies to all momentum labels even if the selection used the other cells in a fibre.

Use \(\|R_l\Pi_L\|^2\le10^6\delta^2/(\rho L^2)\) on the first side by S.3, using the trivial bound \(1/\rho\) if \(L<512\delta\). On the other use the \(y\)-averaged bound \(A^4Y/J\) from (S5). We obtain, for this radial pair and before the common \(\delta^2\) factor,
\[
            A^{10}Y Z_r^2\frac{\delta^2}{\rho}
                         (1+a^2/r^2)\le 2 A^{10}Y Z_r^2
                                            \frac{\delta^2}{\rho a}.
\]
Here \(a^3=10^{-12} r^2\). Summing at most \((5Y)^2\) radial pairs by Cauchy–Schwarz proves the required part of (T44).

## 3. Boxes following the two directions

For the rest take dyadic numbers \(u=a,2a,4a,\ldots\), with \(u<u_{CC'}(s)\le2u\). Thus \(u\le1.1\). Put
\[
                  \omega=\max(\delta,u^2),\qquad \epsilon=A^{-20}.
\]
One has \(\omega\le 2u\). Work on a **fixed** ordered cell pair at fixed \(k,y\) and rotations with a possible entry of the group. Partition the displacement space for this pair in the coordinates \((m_C(s),s_\perp)\), where the two perpendicular coordinates are relative to \(\theta_C\). The inverse is
\[
        s=s_\perp+
                 (\sqrt{1-|s_\perp|^2}-m_C)\theta_C .
\]
The absolute Jacobian is 1. Use a rectangular grid in those coordinates of side lengths \(\epsilon\omega,\epsilon u,\epsilon u\). Keep each whole region meeting the required set in \(|s|\le2l\). These regions are disjoint up to boundaries for each pair and \(u\), and lie in \(|s|\le3l\) since \(\epsilon\ll l\).

At its centre \(z\) in the grid coordinates put \(n=n_C(z),\ n'=n_{C'}(z)\). Each region has
\[
   |s-z|\le 5\epsilon u,\qquad |(s-z)\cdot n|\le5\epsilon\omega ,
   \qquad .99u\le |n+n'|\le 2.01u.                                \tag{T47}
\]
For the axial bound use
\(n_C(s)-n=(s-z)+(m_C(s)-m_C(z))\theta_C\) and
\(n\cdot(n_C(s)-n)=-|n_C(s)-n|^2/2\).
The last two-sided comparison uses Lipschitz continuity from a point of the required set. Take the orthonormal coordinates \(n,e,e'\), where \(e\) is the normalized component of \(n'\) perpendicular to \(n\). Since \(|n+n'|<1.1\),
\[
                    j_0=4 n'\cdot e=4|n\times n'|\ge2u .          \tag{T48}
\]
For upper bounds on nonnegative integrals over this region use its containing rectangular box in these new coordinates around \(z\), with half-sides \(10\epsilon\omega,10\epsilon u,10\epsilon u\). This box too lies in \(|s|\le3l\). The normalization by original region volume \(\epsilon^3 u^2\omega\) is retained.

### Two spectral variables

For the two blocks of \(F\) with \(s\) in the containing box, fix the displacement along \(e'\), then use the two spectral variables of M.2 of MULTISCALE and C.4 of CURVED on the other two coordinates. We give the details of transversality since it can fail on the full product space. The secant in direction \(v=n,e\), between positions \(s_i,s_j\), is
\[
  (2p+s_i+s_j+2y)\cdot v
            -\delta\int_0^1\partial_v \mathcal V_C
                             ((1-x)s_i+x s_j)\,dx .                \tag{T49}
\]
The integral has separated representation bound \(10^9\) by M.2, throughout this small box. For \(p=m\theta\) in \(C\), on an eigenvector \(v_i\) in this block at \(s_i\) with fixed energy \(|\lambda|\le2\delta\), insert
\[
 \begin{split}
 (m-m_C(z))v_i=(m+m_C(z)+2z\cdot\theta_C)^{-1}
  \big[&\lambda-2(p+s_i)\cdot y+\delta\mathcal V_C(s_i)-E\\
       &-2(p+z)\cdot(s_i-z)-|s_i-z|^2
                     -2m(\theta-\theta_C)\cdot z\big]v_i .         \tag{T50}
 \end{split}
\]
Here \(E\) is an optional constant splitting of norm at most \(\delta\). This is the identity for \(f_p(z)\) of (H43) and the difference between \(f_p(z)\) and \(f_p(s_i)\). Its denominator is at least 1.9. The bracket has representation bound at most \(10^5\delta+10^3\epsilon u+10 A^{-3}a\), by the frame series of M.2, expansion of the three coordinates and \(|s_i-z|\le40\epsilon u\). Use (T50) on the right at \(s_j\) in (T49), and the primed version in the other block. Thus in mixed elements, the velocities differ from \(2n\) and \(2n'\), respectively, by terms of representation bound at most
\[
                 10^{10}\delta+10^4\epsilon u+100 A^{-3}a
                                                   \le10^{-4}u .
\]
This proves the hypothesis of (C12) on those mixed elements with weight \(j_0 I\), since products in the two-velocity determinant have total error of bound at most \(.01u\). As in (H42), subtraction at two preimages gives orthogonality for the original mixed determinant and the normalized columns give squared Bessel bound \(2/j_0\le1/u\). The argument applies on open rectangles by the same local change of variables, or directly on smaller disks covering the regular points disjointly by inverse charts. There is only one Bessel sum over the preimages in the rectangle. Use arbitrarily small constant splittings making the spectra simple at the centre for the fixed third coordinate, and continuous weight majorants in \([-2\delta,2\delta]\), as in C.4.

For any constant matrix \(M\) between these cells the resulting bound is
\[
 \frac1{\epsilon^3 u^2\omega}\int_{\rm box}
              \|R_{l,C} M R_{l,C'}\|_{\rm HS}^2\,ds
        \le\frac{10^4Y^2}{\epsilon^2 u^2\omega}\|M\|_{\rm HS}^2 .  \tag{T51}
\]
Indeed integrate weights of integral \(\le2Y\) on each side and a third parameter of length \(20\epsilon u\). The display holds after removing the constant splittings. As in (S6) we can then apply it with scalar contractions on the eigenvector entries that depend on the eigenvalue or on \(s\). Drop such factors before applying the bound and sum in the square root of the integral.

## 4. Radial labels in a box and summation

Within the containing box take dyadic radial labels \(L,J\) at \(|f_p(z)|, |f_{p'}(z)|\), starting at \(\omega\) instead of \(\delta\), up to the first radius at least 1, with just the initial label if \(\omega\ge1\). Only these labels, fixed on the box, are used in (T51).

For any momentum of either cell the polynomial \(f_p(s)-f_p(z)\) in box coordinates has sum of absolute coefficients, after rescaling the variables to \([-1,1]\), bounded by
\[
                       10^4\epsilon (\omega+u|f_p(z)|).             \tag{T52}
\]
Indeed it equals \(2(p+z)\cdot(s-z)+|s-z|^2\). The axial term has size in this norm at most \(40\epsilon\omega\). The two transverse coefficients use (T45) at \(z\) and the fact that the component perpendicular to \(n\) of either \(n\) or \(n'\) has length at most \(2.01u\). Use \(a\le u\) and \(u^2\le\omega\). This also proves (T52) with a common bound on the sum of **operator** norms over a radial label, replacing \(|f_p(z)|\) by its maximum, by bounding each of the at most six coefficients before summing.

For \(L\ge10^6\omega\), the eigenvector equation at \(|\lambda|\le\delta\) gives for each selected row
\[
 (v_i)_p=\frac{\delta}{f_p(z)}
    \sum_{j\ge0}\left(\frac{\lambda-2(p+s)\cdot y-
                     (f_p(s)-f_p(z))}{f_p(z)}\right)^j
                           (\mathcal V_C(s)v_i)_p .
\]
Use the unsplit reference as in (T51). The sum of coefficient norms for the parenthesized diagonal on these labels, in rescaled box coordinates and \(\lambda/\delta\), is below \(1/2\) by (T52), \(|y|\le10\delta\), and \(|f_p(z)|> L/2\). The frame expansion of M.2 has the same bounds after translation and rescaling to the box, since the sums of the absolute coefficients for each coordinate of \(s\) are below \(10^{-3}\). Hence this radial projection of the eigenvector can be written as a sum of scalar contractions times fixed operators applied to the eigenvector with summed norms at most \(4\cdot10^4\delta/L\). On smaller labels just use the projection. A common bound is \(10^6\omega/L\). The analogous bound on the other end is \(10^6\omega/J\).

Let \(M_*\) consist of the unrotated entries \(v_q I\) from the chosen group on the fixed pair of cells and radial labels. Including the frame expansions of this interaction itself costs at most \(10^4\) in summed Hilbert–Schmidt norms relative to \(\|M_*\|_{\rm HS}\). In particular the estimates for the two radial projections are used on the two eigenvectors **before** pairing with this matrix. The resulting fixed matrices have summed Hilbert–Schmidt norms at most \(10^{16}\omega^2\|M_*\|_{\rm HS}/(LJ)\). By the triangle inequality explained after (T51), the bound on the original region, divided by its volume, for this part of the squared norm is at most
\[
              \frac{10^{36}Y^2}{\epsilon^2 u^2\omega}
                  \frac{\omega^4}{L^2J^2}\|M_*\|_{\rm HS}^2 .       \tag{T53}
\]

Return to the disjoint grid regions, **not** the containing boxes, for summation. For every \(s\) in the original region, its frozen labels necessarily obey
\[
       |f_p(s)|\le2L,\qquad |f_{p'}(s)|\le2J,\qquad
                    |p+p'+2s|\le 10(u+L+J).                        \tag{T54}
\]
This uses (T52), (T45) and (T47). In summing (T53) multiplied by region volume we can use the conditions (T54) at the variable \(s\) to enlarge the selection in \(\|M_*\|_{\rm HS}^2\). Indeed integrate that upper bound in \(s\) on the **original** region. For fixed \(u,k,y\) and rotations a pair of momentum labels belongs to only one ordered cell pair, and for that pair the grid regions are disjoint. Thus the resulting integral can be taken over \(|s|\le3l\) with all pairs satisfying (T54) and the group condition on \(q\). There is no loss depending on the number or the relative orientations of the grids.

Suppose \(L\ge J\). At each fixed \(s,q\) the volume of contributing \(p'\)'s in the unfolded integral is at most
\[
                              10^6 J (u+L)^2 .                      \tag{T55}
\]
Indeed \(p'+s\) has radial thickness at most \(10J\) within the shell, and its direction has chordal distance \(\le100(u+L)\) from \(-\hat q\) by the last bound of (T54), as in §2. Interchange the labels for the other ordering. Summing the physical squared entries now costs at most \(3\cdot10^6 J(u+L)^2 Z_r^2\) after integration in \(k\). The product in (T53) is harmless because
\[
   \frac{\omega^4}{L^2J^2}\frac{J(u+L)^2}{u^2\omega}
       =\frac\omega J\left(\frac\omega L\right)^2(1+L/u)^2
                                  \le9 ,                           \tag{T56}
\]
using \(\omega\le 2u\) and \(L,J\ge\omega\). This is the promised volume cancellation. It applies also to the bottom radial group \(r=\delta\).

There are at most \((5Y)^2\) label pairs on each region. For their sum in the matrix take a squared-norm loss of at most this number. Sum the resulting bounds, and sum over at most \(5Y\) transverse scales, using that different blocks have additive squared norms at each \(s\) and the scale membership of a given block is unique up to ties. The ball of radius \(3l\) costs the volume factor 27, the \(y\) integration factor \(4\pi/3\), and \(\epsilon^{-2}=A^{40}\). The low-low estimate of this section is therefore at most \(A^{100}Y^{10}Z_r^2\), before restoring the common factor \(\delta^2\). Combined with §2 and the high ends this proves (T44).

## 5. Budget at the trial width

Apply [RADIAL §5](RADIAL.md) with (H44) at scale \(a\) instead of \(d\), and the interaction estimate (T44) instead of (H41). Specifically, the removed ranks cost twice the sum of (H44), and the cube estimate there for each pair of retained layers and each rational term costs at most
\[
  10^{16}Y K A^{16}\mathcal A_2\|R_F\delta\mathcal W(s) R_F\|_{\rm HS}^2
                      +10^{42}K \delta^2 Z_r^2
\]
after integration. This uses \(p/d_p\le A^{16}\) for a rational radius \(p\) and \(\rho=Kt\). No grid or box of §§3–4 enters the layer comparison, which only uses the resulting **integrated** estimate (T44) for the whole group. Thus, after summing as in RADIAL §5,
\[
    \mathcal A n(\delta R_D\mathcal W(s)R_D)
      \le A^{300}Y^{115}\delta^2
            \left[\frac1{aK}+K Z_r^2+\frac{\delta^2 Z_r^2}{t a}\right].
                                                                    \tag{T57}
\]
Take \(K=1/(\sqrt a\max(\sqrt a,Z_r))\) which lies in \([1,1/a]\) since \(Z_r\le1\). The first two terms in brackets sum to at most \(1+2Z_r/\sqrt a\le1+200 B\). The last term is at most \(10^4\delta^2 B^2/t\). On all other transfers use C.7 and (C3) of CURVED, deleting just the groups already bounded. As in (H47) we conclude
\[
 \mathcal A n(R_D(H-D)R_D)
       \le A^{350}Y^{120}
           [\delta^2(1+B_0+B)+\delta^4 B^2/t].                    \tag{T58}
\]
In particular, (T58) holds without using that \(t\) is smaller than a gap. All selections of transfers in \(Z\) are permitted, since one may apply (T57) separately to any subset of one group.

Under failure of (T42) with the cluster term included, \(w\le4\delta\) gives the required parameter bounds with \(t=w/64>\delta^2(1+B_0+B)\). The comparison (C2) of CURVED contradicts (T58). This completes the proof.

## 6. Tests and limitations

**Numerical.** The scripts tilted_boxes.py and tilted_weights.py test the curved grid, normal and transverse side lengths, radial expansions and the mixed eigenvector calculation for shifts larger than a fine angular cell. In an example with \(u=.003,\ \delta=10^{-6}\) and transverse components there were eight common preimages in the direct test. The mixed Gram discrepancy was below \(7\cdot10^{-10}\). Smaller angles, including \(u<\sqrt\delta\), and one- and two-component numerical integrations are included. The normalized product in (T56) in the tests was below 3.44. A first cap-area calculation at small radii had cancellation in \(1-\cos\theta\), replaced by the squared chord formula. The remaining tests are those of Theorem 38.

**Limitations.** The very-close case in §2 still uses a disk of radius \(a\) on which no transverse spectral average is proved. Refining further would increase (H44)'s rank cost. This does not prove the unrestricted square law. As shown in [TRAP.md](TRAP.md), an unrestricted square bound on even the truncated singular-value count itself would be false.
