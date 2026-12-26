# A bound using only the radial distribution at backscattering

**Theorem 38 (proved).** Use either 3D problem in the mid-gap variables of [NOTES.md](NOTES.md). Put \(0<\delta\le1/2,\ 0<h\le1/4,\ A=10^5/h,\ Y=\log(2/\delta)\). For the Fourier coefficients of the normalized profile define
\[
   B=\sup_{\delta\le r\le1}\left(\frac1r
         \sum_{||q|-2|<h,\ ||q|-2|\le r}|v_q|^2\right)^{1/2}.
\]
Then
\[
                   w\le A^{600}Y^{135}\delta^2(1+B).               \tag{H38}
\]
More generally, partition the annulus \(||q|-2|<h\) into \(Z\) and the groups defining \(B_0\) in [CURVED.md](CURVED.md). Use just the modes in \(Z\) for \(B\), and add \(B_0\) inside the parentheses of (H38).

In particular **squared power at most \(K r\) within distance \(r\) of 2** for \(\delta\le r\le h\) suffices for the square bound up to logs, at fixed \(K,h\). This allows order-one power throughout the fixed annulus and has **no angular or slow condition**. For \(\delta>h\) the coarse bound \(w\le4\delta\) suffices. The [applications](DIFFUSE.md) include profiles with individual Fourier intensities bounded by a constant divided by the cell volume in that annulus.

**Idea.** For a dyadic group at radial distance \(d^2\) from backscattering, we use angular cells of diameter much less than \(d\). The weighted interaction across their boundaries costs about \(\delta^2/d\), even for a group with very little Fourier power. We use these finer cells only to measure a first moment on the original spectral subspaces. Discarding a part of each subspace reduces the boundary cost by an adjustable factor \(K\). The cost for the group with squared power \(Z_d^2\) is then about \(\delta^2 K Z_d^2/d\) near the energy shells. Off those shells we also get a term inversely proportional to the trial width. Taking \(K=1/\max(d,Z_d)\) suffices. All statements through §5 are **proved**.

## 1. Setup

Use C.1–C.7 of [CURVED.md](CURVED.md) and the rational weights of §§3–5 of [FILTER.md](FILTER.md). This proof does not use the propagator estimates of Theorems 14 or 26. Letter conventions in this file take precedence, in particular \(r\) in the statement is unrelated to the radius \(10\delta\) of the small displacement. In the nontrivial range assume
\[
         \delta<4 A^{-600},\qquad \delta^2<t\le\delta/16 .
\]
In using the result for gaps we will take \(t=w/64\) under failure of (H38). We first estimate matrix counts without using a gap. As in C.1 use the fixed shell \(\big||p|^2-1\big|\le b=h^2/1000,\ p\in k+\Gamma^*\), and
\[
   H=D_f-\delta\mathcal V(s),\qquad
   (D_f)_p=|p+s|^2-1+2(p+s)\cdot y,\qquad
           |s|\le l=A^{-12},\quad |y|\le10\delta .
\]
Use the physical scalar or transverse frames at \(p+s\). Write \(D\) for the block diagonal of \(H\) in the original angular partition and \(R_D=(|D|+t)^{-1/2}\). Use \(\mathcal A\) for Lebesgue integration in \(k\) over a reciprocal cell, \((10\delta)^{-3}dy\) in its ball, probability average in \(s\) and the rotation average of C.6. Use \(\mathcal A_2\) for the same integration with the doubled \(s\)-ball with unchanged density. As in FILTER §1 the bounds for this enlargement cost at most a factor \(10^6\). We include an additional independent rotation below when used. Write \(n(X)=\sum_i\min(1,\sigma_i(X)^2)\) as in (M8) of [MULTISCALE.md](MULTISCALE.md).

Use \(d_*=10^6\sqrt\delta\). On \(Z\) with \(\big||q|-2\big|\ge d_*^2\) take groups
\[
      d^2\le\big||q|-2\big|<4d^2,\qquad d=2^j d_*,\quad j\ge0 .
\]
There are at most \(2Y\) nonempty groups and \(d\le1/2\). Denote the compressed matrix of one group by \(\mathcal W(s)\), its squared mass by \(Z_d^2\). Take
\[
            1\le K\le 1/d,\qquad \rho=Kt\le\delta/(16d)<1.
\]
We will prove
\[
 \mathcal A n(\delta R_D\mathcal W(s)R_D)
   \le A^{300}Y^{115}\delta^2\left[
       \frac1{d K}+\frac{K Z_d^2}{d}
                         +\frac{\delta^2 Z_d^2}{t d^2}\right].    \tag{H39}
\]
No cancellation between different groups is needed.

## 2. A finer reference and its interfaces

Independently of the original partition, use C.2 starting at the largest dyadic side \(R_0\le A^{-3} d\), with the same recursion and stopping rule. Thus the diameter of every cell is at most \(2A^{-3}d\) and \(\mathcal P\le A^{15}Y^{70}/d\) in (C6). Indeed \(N_0 R_0\le48 A^3/d\), the growth factor is still at most \(10^{12}\) per step and the number of steps at most \(1+\log_2Y\). As in [ROWS.md](ROWS.md) §1, remove the inner collar of width \(10^{22}\delta\) from each good cell and put it in separate exceptional cells. Keep old exceptional cells too. By (C6) and the collar bound of C.2,
\[
    \operatorname{area}(\text{exceptional})\le A^{22}Y^{70}\delta/d .
\]
Rotate the new partition as in C.6. Intersect its cells with those of \(D\), calling the resulting sets fine cells. Let \(F\) be the block diagonal of \(H\) on this refinement, \(R_F=(|F|+\rho)^{-1/2}\). In particular it is formed by compressing the whole potential on each fine cell, and
\[
 F-D=V_g+V_e
\]
uses only pairs from the same original cell in distinct new cells, hence lengths \(<h\). Here \(V_e\) contains pairs with at least one exceptional end in the new partition. Both matrices include \(\delta\). Selection of entries in this proof is by momenta, so that both components are included for Maxwell.

The following are the two interface estimates we need. A star subscript denotes the matrix with unrotated physical entries, using identity blocks of size one or three.
\[
 \begin{split}
  \mathcal A_2\|R_F V_g R_F\|_{\rm HS}^2
        &\le A^{80}Y^{80}\delta^2/d,\\
  \int_{\mathcal B}\|(V_e)_*\|_1\,dk
        &\le A^{25}Y^{70}\delta^2/d .                               \tag{H40}
 \end{split}
\]
For the first estimate one can decrease \(\rho\) to \(t\) by contraction on both sides. Apply (C9) to the two fine cells, using the facing normal of the **original good patches of the new partition**, before collar removal or intersection. All the geometric inequalities (C7) continue to hold. The projections \(P_C,P_{C'}\) of (C8) vanish on the retained momenta since their directions are away from the boundary of those patches. Thus the velocity corrections in (C10) vanish and (C9) uses the actual \(F\). The weighted summation (C14) is over pairs of patches before intersection. For each pair it suffices to add squared matrix entries on the disjoint intersections with the old cells. There is no additional count of partners. The high spectral parts use (C16) with the probability of crossing between the new good patches bounded by \(10^8 |q|\mathcal P\), since we can drop the same-old-cell restriction in that upper bound. These estimates, including the enlargement of the \(s\)-ball, give the first line. For the second line split by exceptional row and exceptional column, assigning pairs with both ends exceptional just once. For each piece before multiplication by \(\delta\), the integrated rank and integrated squared Hilbert–Schmidt norm are both bounded by 10 times the exceptional area, by unfolding and the squared row or column sum bound of 1 per physical component. Apply trace Cauchy–Schwarz as in (S10) of [SECTORS.md](SECTORS.md).

## 3. The near-diameter interaction on fine cells

We claim
\[
   \mathcal A_2\|R_F\delta\mathcal W(s)R_F\|_{\rm HS}^2
       \le A^{60}Y^8\delta^2 Z_d^2
                   \left(\frac1d+\frac{\delta^2}{\rho d^2}\right). \tag{H41}
\]
Fix \(s\) and both partitions. Use the radial decomposition of S.3 of SECTORS with \(f_p=|p+s|^2-1\), shell indices \(L,J\) starting at \(\delta\), and the low and high spectral splitting of \(F\) at \(\delta\). Use (S5) for the \(y\) displacement, as in C.6. The weight with \(\rho\ge t\) is smaller and \(\rho\) need not be below \(\delta\). Terms with at least one high spectral end already have the required bound by (S13) and summation over \(L,J\). In (S7) the right side can be multiplied by \(Z_d^2\) because only this group is used.

Suppose both spectral ends are low. If \(L=\max(L,J)>10^{-7} d^2\), then \(L\ge512\delta\). By the projection estimate in the proof of (S5),
\[
         \|R_{F,\rm low}\Pi_L\|^2\le 64\delta^2/(\rho L^2).
\]
Indeed the projection onto \(|F|\le L/4\) has norm at most \(8\delta/L\) after restriction to these rows. Use (S5)'s averaged bound \(A^4Y/J\) on the other end. After (S7) and restoring \(\delta^2\) this costs at most \(10^{11}A^5 Y\delta^4 Z_d^2/(\rho d^2)\). The reversed case uses the adjoint.

For the remaining pairs \(L,J\le10^{-7}d^2\) we prove the following substitute for (S6) on each contributing pair of fine cells, for any fixed matrix \(M=\Pi_L M\Pi_J\) between them
\[
 (10\delta)^{-3}\int_{|y|\le10\delta}
       \|R_{F,\rm low} M R_{F,\rm low}\|_{\rm HS}^2dy
     \le \frac{10^{15}Y^2}{d}\frac{\delta^2}{L^2J^2}\|M\|_{\rm HS}^2.
                                                                    \tag{H42}
\]
Choose a contributing pair \(p_0,p'_0\) for the group, and put \(a=p_0+s,\ a'=p'_0+s\). Their lengths differ from 1 by at most \(10^{-7}d^2\), so the transfer must have length at most \(2-d^2\) and at least \(2-h\). The unit chord \(c\) thus lies between \(1.7\) and \(2-.99d^2\). In their plane orient the two varying \(y\) coordinates for a positive determinant
\[
                    j_0=4|a||a'|c\sqrt{1-c^2/4}\ge2d .
\]
We cannot assume this determinant bound for all other radial labels in these cells at nonzero \(s\). Instead we check it in the mixed inner products used in (C12).

Let \(p=m\theta\) range in the first cell, \(p_0=m_0\theta_0\). On a unit eigenvector \(u_i\) of that block at \(y_i\) with eigenvalue \(|\lambda|\le2\delta\), use
\[
 \begin{split}
  (m-m_0)u_i
     &=(m+m_0+2s\cdot\theta_0)^{-1}
        \left[\lambda-f_{p_0}-2(p+s)\cdot y_i+
            \delta\mathcal V_{\rm cell}(s)-E
                     -2m(\theta-\theta_0)\cdot s\right]u_i .       \tag{H43}
 \end{split}
\]
Here functions of \(p\) are diagonal, \(E\) is an optional constant Hermitian splitting of norm at most \(\delta\). This is the eigenvector equation after subtracting the two free squares. In the separated-representation convention of M.2, with \(y_i\) varying and \(s\) fixed, the bracket has bound \(100\delta+10^{-7}d^2+10 A^{-3}d\). The denominator is at least 1.9. Hence each component of \(2(p+s)\) acting on \(u_i\) differs from \(2a\) acting there by an operator of representation bound at most \(10^{-4}d\). This uses \(p-p_0=(m-m_0)\theta_0+m(\theta-\theta_0)\). The same estimate holds in the other cell.

In the two-velocity tensor determinant of (S3) use (H43) on the right at each preimage, in both tensor factors. Its mixed matrix elements are those of \(j_0 I\) plus terms of representation bound at most \(.01d\), by multiplying the bounds and using \(|2a|,|2a'|<3\). Thus (C12)–(C13) apply with constant weight \(j_0 I\), yielding squared Bessel bound \(2/j_0\le1/d\). For clarity, the off-diagonal mixed elements of the **original** determinant vanish by subtracting the affine eigenvalue equations. On the diagonal the determinant is the positive Jacobian. In the normalized Gram matrix the error has norm at most \(.01d\) times the squared norm of the matrix of normalized columns, proving the bound by absorption. Work on each disk in the two coordinates at fixed third coordinate, adding arbitrarily small constant splittings for simplicity and using continuous majorants in \([-2\delta,2\delta]\) as in C.4. Integrate the two weights of integral at most \(2Y\) each and the third coordinate of length at most \(20\delta\). Finally insert the radial eigenvector expansions from S.3 at both ends, with summed norms \(512\delta/L,512\delta/J\) in the limit without splittings. Equivalently first establish the averaged estimate for every fixed matrix without radial factors by the limit, then apply it to every term in the expansions for the unperturbed matrices. This proves (H42).

Sum the squares over the fine cell pairs and use (S7) on \(M\) from the group. Since \(\delta^2/(LJ)\le1\) the term with \(1/d\) in (H41) suffices. There are at most \((5Y)^2\) radial pairs and three spectral parts. Summing by Cauchy–Schwarz and integrating also in \(s\) proves (H41).

## 4. Cost of the first moment

We transfer (H41) to \(D\). We give the estimates including the exceptional term of (H40), which enters differently from the squared norm in FILTER. For \(t\le u\le2\), put \(E_u=\mathbf1_{|D|\le u}\). On a spectral layer contained in \(E_u\) split into projections \(G_u,B_u\) according as the compression of \(|F|\) to the layer has eigenvalue at most \(100Ku\) or larger. We claim
\[
      \||F|^{1/2}G_u\|^2\le100K u,\qquad
      \mathcal A\operatorname{rank}B_u\le
                            A^{180}Y^{90}\delta^2/(dK).             \tag{H44}
\]
Only the rank bound needs proof. Assume \(Ku\le1\), as otherwise \(B_u=0\).

Use (G33)–(G34) of FILTER with bottom radius \(p_0=Ku\ge\rho\), writing \(p,q\) temporarily for dyadic **radii**. Those estimates require just the one-parameter spectral average of \(D\), the frame series and a perturbation of the diagonal for \(F\) that is small with its Taylor series. Here the matrices of the potential in both \(D,F\) are block compressions of a contraction, so the estimates there hold on all the stated cubes, with
\[
          d_p=10^{-12}\min(p,l),\qquad p/d_p\le A^{16}
                      \quad(\rho\le p\le2).
\]
We use also \(\|\mathbb E_s E_u\|\le100u/l\) and the analogous single-weight integral on the enlarged ball for \(F\), by M.2.

For the exceptional term we need
\[
      \left\|\mathbb E_s\, s_*(F) E_u s_*(F)\right\|
                                      \le A^{30}Y^2 u .             \tag{H45}
\]
Recall \(s_*=\sum_p s_p\) with \(s_p(x)=px/(x^2+p^2)\). For \(b_p(x)=p/(x+ip)\), freeze \(F_c=F(z)\) on the cube of side \(d_p\). Write
\[
      b_p(F(s))=
      [I+(F_c+ip)^{-1}(F(s)-F_c)]^{-1} b_p(F_c).
\]
The first factor has series bound 2 on the cube by FILTER §3. Thus (G34), applied to a single column, gives
\[
  \fint_{\rm cube}\|E_u(s)b_p(F(s))v\|^2ds
                         \le 400(u/d_p)\|b_p(F_c)v\|^2 .
\]
Average in \(z\) on that cube and add with the cube volumes. Since the scalar integral of \(|b_p|^2\) over the line is \(\pi p\), M.2 for \(F\) bounds the resulting normalized average of the last squared norm by \(100p\|v\|^2/l\) on the enlarged ball, using the original density. The same holds with \(\bar b_p\). Take their half-sum and sum in the integrated norm over at most \(5Y\) radii. This gives (H45). For example \(p/d_p\le 2\cdot10^{12}/l\), so \(10^6(p/d_p)/l\le A^{30}\).

For a projection \(E\le E_u\), even depending on the parameters, the rank-one expansion of \((V_e)_*\) and (H45) give
\[
  \mathcal A\,|\operatorname{tr} E s_*(F) V_e E|
                      \le A^{60}Y^{72}u\delta^2/d .                \tag{H46}
\]
Indeed, for each pair of fixed unit columns in the expansion, take the product of the norms after \(E_u s_*(F)\) and \(E_u\) respectively, and use Cauchy–Schwarz in \(s\). The two frame series cost at most \(100^2\) by M.2 and the triangle inequality. Apply (H40)'s second line.

Now take \(E=B_u\), \(m=\operatorname{rank}E,\ Q_E=\operatorname{tr}E|F|E\). As in FILTER §4, (G33) gives
\[
 Q_E\le (p_0+15u)m+
       3|\operatorname{tr} E s_*(F)V_g E|+
       3|\operatorname{tr} E s_*(F)V_e E|.
\]
Use (G36)'s argument **only on the middle term**. After absorption the result is
\[
 Q_E\le 40p_0m+
       10^8Y\sum_{q\ge p} q^{-1}Z_{qp}
                 +6|\operatorname{tr} E s_*(F)V_e E| ,
\]
where \(Z_{qp}=\|b_q(F)V_g g_p(F)E_u\|_{\rm HS}^2\) with the same two choices of \(g_p\) from (G36). The argument is Hilbert–Schmidt Cauchy–Schwarz after expanding the identity by the dyadic \(f_p\), using the larger radius on the divided left factor and (G33) for the sum of its squared norms. It only uses Hermiticity of \(V_g\) to exchange the two ends.

In (G37)'s freezing proof use \(X=R_F(z)V_g(z)R_F(z)\) and use (H40)'s first line. For explicit bounds, the normalized cube cost is at most
\[
     10^{36}(u/d_p)
       [q p\|X\|_{\rm HS}^2+d_p^2\|(V_g)_*\|_{\rm HS}^2] .
\]
This follows by (G34) with the two series bounds \(10^4\sqrt{qp}\|X\|_{\rm HS}\) and \(10^{16}d_p\|(V_g)_*\|_{\rm HS}\) from FILTER §4. Entry selection does not vary in \(s\). The integrated squared physical norm is at most \(100\delta^2\) by unfolding. Average in \(z\) and sum over cubes as there, using \(p/d_p\le A^{16},\ d_p\le q\), to get
\[
                 \mathcal A Z_{qp}\le A^{120}Y^{80} u q\delta^2/d .
\]
Since \(Q_E\ge100p_0 m\) and there are at most \(50Y^2\) terms, (H46) now proves (H44).

## 5. Transfer and conclusion

Use the spectral layers of \(|D|\) of outer radii \(t,2t,\ldots\) through the first radius at least 1, starting at zero, as in FILTER §5. Removing \(B_u\) adjacent to the group matrix on both ends costs at most twice the sum of the bad ranks. On each remaining pair of layers (M8) bounds the count by
\[
       n\left(\frac2{\sqrt{uv}}G_u\delta\mathcal W(s)G_v\right).
\]
In (G38)–(G39) use (H41) in place of the second bound of (G29), with zero rank part. More explicitly expand the interaction into at most \(10Y\) terms, placing \(f_p(F)\) on one side and the appropriate sum of higher terms \(h(F)\) on the other, using the common bottom \(\rho\). Either orientation is allowed. For the term with \(f_p\) on the left, (G39) uses \(\rho\le K v\), \(\|F(s)-F_c\|\le p\) and (H44) to give
\[
   \|h(F)G_v\|^2\le400Kv/p,\qquad
   \|(|F_c|+\rho)^{1/2}h(F)G_v\|^2\le10^6Y K v .
\]
Thus, by the same (G34) on the left as in FILTER §5, the normalized integral on the cube of the squared norm, including the layer factors, is at most
\[
 10^{16}Y K(p/d_p)\|R_F(z)\delta\mathcal W(z) R_F(z)\|_{\rm HS}^2
                 +10^{38}K\delta^2(d_p/p)\|\mathcal W_*\|_{\rm HS}^2 .
\]
Here the first term estimates the interaction frozen at \(z\), and the second its change in the Maxwell frames. The integrated squared norm in the second term, before its prefactor, is at most \(100Z_d^2\). Average the first in \(z\), integrate with the cube volumes and apply (H41). Summing the squared bounds with Cauchy–Schwarz on rational terms and using (M8) on the layer sums costs at most \(10^6Y^6\) including the number of terms. Together with (H44) this proves (H39), using \(K/\rho=1/t\).

Take \(K=1/\max(d,Z_d)\). Then
\[
  \frac1{dK}+\frac{K Z_d^2}d\le 1+2 Z_d/d\le1+4B,
             \qquad Z_d^2/d^2\le4B^2 .
\]
The remaining innermost group of \(Z\) has squared mass at most \(10^{12}\delta B^2\). Apply (C3) on this group along with the other fast transfers outside the annulus and the \(B_0\) groups. Use C.7 on the original slow interfaces. By \(n(\sum_{i=1}^m X_i)\le m\sum_i n(X_i)\) from (M8), this gives the estimate, independent of a gap,
\[
  \mathcal A n(R_D(H-D)R_D)\le
       A^{350}Y^{120}\left[\delta^2(1+B_0+B)
                                 +\delta^4 B^2/t\right] .          \tag{H47}
\]
The independent rotation of the fine partition for each group leaves the left side unchanged.

Finally suppose (H38), with \(B_0\) included, fails. The bound \(w\le4\delta\) gives the parameter range of §1 at \(t=w/64\). In particular \(t>\delta^2(1+B_0+B)\). By (C2) we have \(t/100\le 8\mathcal A n(R_D(H-D)R_D)\), contradicting (H47).

## 6. Tests and limits

**Numerical.** In radial_pairs.py the full tensor determinant in the smallest-angle trial has minimum divided by \(d\) below \(-15\). The Jacobian on the simultaneous low-energy eigenstates divided by \(d\) is about 8. The script checks (H43), the mixed Gram inequality, the distant radial projection, the chord margins and the final balance. The largest mixed Gram defect is below \(1.4\cdot10^{-5}\). Initial tests with both energies fixed at zero sometimes had no preimages in the small disk. The recorded test uses energies from a common preimage. Near-degenerate transverse pairs also required a small constant splitting for the numerical check, as allowed in the proof. The shift and radial ranges are enlarged to test loss of transversality on whole blocks. In radial_trace.py the normalized ratios for factorization of the exceptional term are below .5, with additional checks of the rational factors before and after freezing, compression of the moment, and further subdivisions. The remaining matrix tests are those of C.1–C.7, S.1–S.5 and FILTER §§3–5.

**Limitation.** If the mass is concentrated exactly at length 2, (H38) by itself recovers only the power \(3/2\) unless groups can be removed. The estimate uses a radial restriction down to scale \(\delta\), and gives a necessary concentration for a violation of the square law up to logs. It gives no example of such a violation.
