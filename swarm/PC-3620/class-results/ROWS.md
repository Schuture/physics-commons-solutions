# A gain from the root mean square of the modulation

**Theorem 31 (proved).** For either 3D problem of [NOTES.md](NOTES.md) put
\[
 S^2=\sum_{q\ne0}|v_q|^2,\qquad A_b=\sum_{||q|-2|<1/4}|v_q|,
                \qquad Y=\log(2/(\delta S)).
\]
If \(S=0\) there is no gap. If \(S>0\), for \(0<\delta\le1/2\),
\[
            w\le10^{4000}\delta^2 Y^{100} S(1+A_b).                \tag{R31}
\]
The assumption for a square estimate up to logs is just a bound on the **product** \(S A_b\). For instance if there are at most \(N\) modes in this annulus and the total mean square of the nonconstant part is at most \(K/\sqrt N\), then \(S A_b\le K\) by Cauchy–Schwarz. The logarithm in the square estimate can always be taken as \(\log(2/\delta)\) at the cost of a factor \(2^{100}\), since \(S<\delta\) already implies \(w\le4\delta^2\) by a plane wave. More significantly, if the absolute sum is bounded and \(S\le\delta^\alpha\) for fixed \(\alpha>0\), the estimate gives power \(2+\alpha\) up to logs as \(\delta\to0\). Indeed \(S\log^{100}(2/(\delta S))\) increases with \(S\) when \(Y>100\). This last class permits a growing number of carriers even with no uniformly small tail in Theorem 30.

**Idea.** Estimate separately the spectral mass in each Fourier row, using the exact sum of squared couplings to that row. For both ends of a diameter transfer the effective thickness in the trace bound then becomes \(\delta S\). A third issue is the interface cost for the slow part. In the partition of Theorem 11 we remove the inner collars completely and charge transfers to them in trace norm. Finally we eliminate the exterior exactly and use a single momentum displacement to reach estimates below the square scale. All assertions through §5 are **proved**. Use C.1–C.5 of [CURVED.md](CURVED.md), including the dependencies cited there.

## 1. The setting for the count

A free wave with squared momentum \(1+\delta v_0\), transversely polarized for Maxwell, has relative residual \(\delta S\) before weighting. Thus (4) gives \(w\le4\delta S\), covering also \(S=0\). Suppose (R31) fails. Then
\[
  \delta<4\cdot10^{-4000},\quad Y>100,\quad
   t=w/64,\qquad (\delta S)^2<t\le\delta S/16.
\]
In particular logs of \(1/t\) cost at most \(2Y\). Set
\[
   h=1/4,\quad A=10^5/h,\quad b=h^2/1000,\quad l=A^{-12},\quad
               s_0=\delta S .
\]
Here \(A\) is a geometric constant. Keep the shell \(\big||p|^2-1\big|\le b\) at \(p\in k+\Gamma^*\), using C.1 with \(|s|\le l,\ y=0\) and transverse frames at \(p+s\) if required. Integrate by
\[
                    \mathcal A=\mathbb E_{\rm rot}\int_{\mathcal B}
                                     dk\,\mathbb E_s
\]
with probability averages on the \(s\)-ball and for rotation of the angular partition. The latter is the partition of C.2, with one change. Inside each good cell remove from it the inner collar of width \(10^{22}\delta\), calling the remaining set its core. Treat the removed part as an additional exceptional cell, leaving all the original exceptional cells as well. Empty cores may be discarded. Rotate all these sets together. Each cell still has diameter less than \(h/100\). By (C6), the following bounds hold with \(P_0=A^{10}Y^{70}\).
* The total area of exceptional cells is at most \(10^{30}P_0\delta\).
* Fixed momenta of distance \(0<Q<h\) are in distinct cores with probability at most \(10^8P_0 Q\), by the collar estimate on the original cells, as in C.6.

Write \(J_s\) for the isometric embedding in the full fibre at \(k+s\). Let \(T(s)\) be the compression of multiplication by \(V-v_0\) by this embedding. Put
\[
  f_p(s)=|p+s|^2-1-\delta v_0,\qquad F=\operatorname{diag}(f_p(s)),\qquad
          D=F-\delta T_d(s),\quad R=(|D|+t)^{-1/2},                  \tag{R32}
\]
where the subscript \(d\) means retain only within-cell blocks. Thus \(D\) is a direct sum over the cells. On every cell and in its central direction, the secant of \(D\) is \(\ge I\), with norm \(\le 3\), and satisfies the one-parameter hypothesis of M.2 in [MULTISCALE.md](MULTISCALE.md). Indeed the constant velocity \(2p\cdot n\) in the direction \(n\) of any member of the cell lies in \([1.9,2.1]\), and the remainder has separated bound at most \(4l+10^{10}\delta\) on the doubled ball. These conclusions use the frame expansion there, also for subsets of the original cells. In particular
\[
                 \|\mathbb E_s R^2\|\le 100Y/l.                      \tag{R33}
\]
For a cube of side \(d'\) in the doubled ball and \(E_v=\mathbf1_{|D|\le v}\), integration on these lines gives
\[
              \left\|\fint_{\rm cube} E_v\,ds\right\|\le 100 v/d'.   \tag{R34}
\]
Use the bound \(4v\) on each line from M.2 and transverse area \(\le4(d')^2\), taking the supremum over the direct sum. All these estimates for fixed vectors also apply to convergent sums of constant vectors times scalar functions bounded by one, by summing in the square root of the integrated squared norm, as in M.2. The sums of coefficient norms of frame expansions are at most 100 at radius \(10^{-3}\) in \(s\).

We have
\[
              \mathcal A N_D(-t/3,t/3)\ge 10^{-4} t.                \tag{R35}
\]
Indeed for each cell use the lines \(s=x n+s_\perp\), \(|s_\perp|\le l/8\), \(|x|\le l/2\) as in (S4) of [SECTORS.md](SECTORS.md). The full number of labels with \(\big||p|^2-1\big|\le l/8\) contributes crossings, by the two endpoint form tests there. The transverse change in squared length at either endpoint is bounded by \(.01l+l^2\), and the potential costs at most \(\delta\). Each such crossing spends length at least \(2t/9\) in the interval, since the ordered eigenvalue slopes lie in \([1,3]\). Unfolding in \(k\) gives at least \(l\) labels in the integrated count by radial integration. With the disk area \(\pi l^2/64\) and normalization by \(4\pi l^3/3\) this proves (R35).

## 2. Exact elimination and the exceptional set

The free operator minus 1 at momentum \(p+s\) has inverse norm at most \(2/b\) on the complement of \(J_s\), including all longitudinal components. Thus the full exterior compression of the equation at 1 has inverse \(G\) of norm at most \(4/b\), by the geometric series. Write \(U=(I-J_s J_s^*)(V-v_0)J_s\), and use the finite Schur complement
\[
             H=F-\delta T(s)-\delta^2 U^*G U .
\]
It has no spectrum in \((-t,t)\). Lift a shell vector \(v\) by adding \(\delta G U v\) to \(J_s v\), leaving residual \(J_s H v\) with no exterior part. The norm cannot decrease, so use (4) with the graph truncation argument of S.2. The constant mean does not contribute to the off-diagonal compression. The inertia argument of (C2) gives
\[
              10^{-4}t\le 8\mathcal A n(R(H-D)R),                   \tag{R36}
\]
where \(n(X)=\sum_i\min(1,\sigma_i(X)^2)\) as in (M8). In particular it suffices to estimate terms in either trace norm or squared Hilbert–Schmidt norm.

The integrated trace norm of the exterior correction after multiplication by \(R\) on both sides is at most
\[
          (4/b)\delta^2\mathcal A\|(V-v_0)J_s R\|_{\rm HS}^2
                             \le 10^{110}\delta^2 Y S^2.            \tag{R37}
\]
In fact \(J_s\) is a frame series on the retained labels. The fixed multiplication from these labels to **all** physical Fourier labels has integrated squared Hilbert–Schmidt norm \(\le100S^2\) by unfolding and Parseval on each retained column. Expand the frames, apply (R33) and sum by the triangle inequality as above. No derivative of a frame at zero momentum is needed.

For \(0<|q|<h\), consider first the part between distinct cells with an exceptional end. As in (C19), split by whether the row is exceptional or just the column. The integrated rank of each fixed unrotated matrix of physical Fourier entries is at most \(10^{32}P_0\delta\) by the area bound. Its integrated squared Hilbert–Schmidt norm is at most \(10^{32}P_0\delta S^2\), using the row or column sum of squared coefficients. Thus its integrated trace norm is at most \(10^{32}P_0\delta S\). Apply (C5) for \(a=a'=0\), which follows from (R33), (S10)'s factorization and the frame series. The integrated trace norm after including \(\delta\) and the two weights \(R\) is at most \(10^{150}P_0 Y\delta^2 S\).

## 3. Nonparallel and nearly parallel velocities

Write \(U_*(p,p')=v_{p-p'} I\) on any selection of pairs with \(p\ne p'\), zero elsewhere. The fixed identity is on one or three physical components, and \(U(s)\) denotes the matrix after the two frame embeddings, suppressing the earlier use of \(U\) in §2. Use the following two estimates.
* For \(|q|\ge h,\ ||q|-2|\ge h\), the integrated squared Hilbert–Schmidt norm of \(R U(s) R\) is at most \(10^{200}Y^2 S^2\). Indeed (S15)'s geometry gives two directions per contributing pair of angular cells with determinant \(\ge h/2\) for all unshifted velocities in them. For the nonlinear family in \(s\) the secants meet (M4), since the common change in the velocity is of size \(\le 2l\) with the same separated bound, and the potential derivatives cost \(10^{10}\delta\), giving determinant error below \(h/4\). Apply M.2 with energy weights \(\mathbf1_{[-1,1]}(x)/(|x|+t)\) of integral \(\le6Y\). The third coordinate costs \(2l\) and the normalization at most \(l^{-3}\). The two frame series cost \(10^8\) after squaring. Add squared norms on distinct cell pairs, then use \(\int_{\mathcal B}\|U_*\|_{\rm HS}^2dk\le100 S^2\).
* For \(0<|q|<h\) between distinct cores and both absolute spectral values of \(D\) at most \(\delta\), the corresponding integrated squared norm is at most \(10^{400}Y^{74} S^2\). Use (C7)–(C15) for the **original** good cells, restricting all operators and labels in the calculation to their cores. Every such label in the first core has \(\zeta>10^{20}\delta\), since otherwise C.3 places it in the removed collar. Similarly \(-\zeta'>10^{20}\delta\). Thus the strip projections in (C8)–(C13) are zero on the retained labels, with all the bounds unchanged. This gives (C9) directly for \(D\) of (R32). Here \(y=0\), and the integral of the low weight is at most \(4Y\) in place of \(2Y\), using \(t>(\delta S)^2\). The common-energy substitutions and the constant splitting limit are unchanged. Finally (C14)'s sum over pairs is an upper bound also on the smaller sets, and the sum of squared coefficients now contributes \(S^2\).

The rest of the second case, together with a part of the near-diameter transfers, is estimated next.

## 4. A larger spectral value on one end

For a spectral cutoff \(E_u=\mathbf1_{|D|\le u}\) take \(t\le v\le u\le 2\), put \(d=\max(u,\delta)\), and let \(U(s)\) select either all near-diameter transfers \(||q|-2|<h\), or transfers of length in \((0,h)\) between distinct cores. We show
\[
                \mathcal A\|E_u U(s) E_v\|_{\rm HS}^2
                      \le 10^{200}P_0 Y^4 v d S^2 .                  \tag{R38}
\]
The estimate holds for either orientation. Tile the \(s\)-ball by its intersections with cubes of side \(d'=10^{-6}\min(d,l)\), using the whole cubes for upper bounds. The cubes all lie in the doubled ball, with total volume at most eight times the original volume. At a cube centre \(z\) use fixed projections \(\Pi_L\) cutting \(|f_p(z)|\) into dyadic shells with outer radii \(L=512 d,1024d,\ldots\) up to the first \(L\ge1\), beginning at zero. There are at most \(5Y\) shells. They satisfy on the cube
\[
 \|E_u\Pi_L\|\le 10^3 d/L,\quad
      \left\|\fint_{\rm cube} \Pi_L E_v\Pi_L\,ds\right\|
                   \le 10^9 (d/L)^2 v/d'.                          \tag{R39}
\]
For the bottom shell use (R34). For larger \(L\), \(|f_p(s)-f_p(z)|\le10 d'\). The first bound follows from \(F E_u=D E_u+\delta T_d E_u\), since \(\|T_d\|\le2\). For the second, for an eigenvector \(e\) of \(D\) of energy \(|\lambda|\le v\) use
\[
    e_p=\frac{\delta}{f_p(z)}
       \sum_{m\ge0}\left(\frac{\lambda+f_p(z)-f_p(s)}{f_p(z)}\right)^m
                                                            (T_d(s)e)_p.
\]
As in (S5), expand in \(\lambda/v\) and \((s-z)_i/d'\) with scalar factors bounded by one. The coefficient norm sum of \(f_p(s)-f_p(z)\) on the cube is \(\le20d'\) by its polynomial formula. The series for \(T_d(s)\) about \(z\) has sum of coefficient norms \(\le4\) on the cube with these weights. To see the last bound take the constant term of norm at most 2 and use the derivative series estimate \(10^{10}\) of M.2 along the short displacement, multiplied by \(3d'\). Thus the sum of operator norms in the expansion for \(\Pi_L e\) is at most \(16\delta/L\), since the series ratio is bounded by \(2(d+20d')/L\). Drop the scalar contractions in the square root of the integrated sum of squares and use (R34), proving (R39).

For each \(L,J\), apply the operator bound of (R39) on the left and the averaged bound on the right. The matrix between \(\Pi_L,\Pi_J\) uses the original frame series, whose summed Hilbert–Schmidt norms are at most \(10^4\|\Pi_L U_*\Pi_J\|_{\rm HS}\), with projections interpreted on physical labels as well. The resulting normalized average of the squared norm of this term is bounded by
\[
          10^{24}(d/L)^2(d/J)^2(v/d')\|\Pi_L U_*\Pi_J\|_{\rm HS}^2 .
\]
At fixed transfer \(q\ne0\), imposing both enlarged shell conditions at \(z\) costs volume \(\le 2\pi L J/|q|\) by the cylindrical formula of (S7), after translating momentum by \(z\). In the second case of (R38) the factor \(1/|q|\) is canceled by the probability of distinct cores in §1, using the original unshifted directions. In the first case \(|q|\ge1\). Therefore integrating the last squared matrix norm over \(k\) and rotations costs at most \(10^{10}P_0 L J S^2\). Since
\[
             (d/L)^2(d/J)^2 L J\le d^2,\qquad
                                      d/d'\le 10^7/l ,
\]
summing the shell terms by the triangle inequality and summing the cubes with their volumes proves (R38).

Split the two spectral sides of each weighted interaction into dyadic layers, of outer radii \(t,2t,\ldots\) up to the first one at least 1, starting at zero. Intersect with the required energy cutoffs as needed. There are at most \(5Y\) layers per side and a weight costs \(\sqrt{2/u}\) on its layer. Thus for \(u\ge v\) the integrated squared cost per layer pair from (R38), including the prefactor \(\delta\), is at most
\[
                4\cdot10^{200} P_0 Y^4\delta^2 (d/u) S^2.
\]
For the remaining slow case of §3 we have \(u\ge\delta\), hence \(d/u=1\). For near-diameter transfers we apply this whenever the larger label \(u\ge s_0\), so that \(d/u\le 1/S\). The reversed order follows by adjoints. The layer pairs are disjoint rectangular blocks, so squared norms add.

## 5. Small energies at both ends of a near-diameter transfer

Fix \(q\) with \(||q|-2|<h\), and \(u,v\le s_0\). Use dyadic radii \(L=s_0,2s_0,\ldots\) up to the first one at least 1, starting at zero. Now assign labels by the **moving** quantities \(|f_p(s)|\). Write \(\mathcal R_{LJ}\) for the rows \(p\) bearing label \(L\) with \(p'=p-q\) in the shell bearing label \(J\). Write \(I_p\) for the isometric insertion of the one or two components of a mode. The row estimate is
\[
   \mathcal A\sum_{p\in\mathcal R_{LJ}}\|E_u I_p\|_{\rm HS}^2
           \le 10^{150} u\max(L,J)\min(1,s_0^2/L^2).                 \tag{R40}
\]
To prove it take cubes as above with \(d'=10^{-6}\min(L,J,l)\). Enlarge the two conditions at their centre to \(|f_p(z)|\le2L,\ |f_{p'}(z)|\le2J\). After unfolding in \(k\) these allow volume at most \(10^2 L J\). Each admitted row has normalized integrated cost on the cube at most \(200u/d'\) by (R34). When \(L\ge 4 s_0\), use a sharper bound on the original set. For \(|\lambda|\le u,\ |f_p(s)|>L/2\) one has \(|f_p(s)-\lambda|\ge L/4\). The eigenvector equation thus gives
\[
           \|E_u I_p\|_{\rm HS}^2
               \le (4\delta/L)^2\|E_u T_d(s) I_p\|_{\rm HS}^2 .       \tag{R41}
\]
This is a sum over the eigenvectors, so it holds also for multiple eigenvalues. The sum of Hilbert–Schmidt norms of the frame series for \(T_d(s) I_p\) is at most \(2\cdot10^4 S\), since the unrotated physical column has at most three components and squared Fourier sum \(S^2\) after removal of the mean. We may now integrate over the whole cube and apply (R34) to these fixed coefficients. This gives the extra factor \((\delta S/L)^2\) up to \(10^{12}\). For \(L<4s_0\) the factor in (R40) is at least \(1/16\). Use \(L J/d'\le(10^7/l)\max(L,J)\), and sum the cube volumes as before to obtain (R40). For column costs use the same argument on the other end with \(-q\).

For a single Fourier coefficient, the unweighted block for each row and corresponding column has norm \(\le |v_q|\). Hence, between \(E_u,E_v\), the trace norm for the indicated rows and columns costs at most
\[
       |v_q|\sum_{p\in\mathcal R_{LJ}}
                  \|E_u I_p\|_{\rm HS}\|E_v I_{p'}\|_{\rm HS}.
\]
This follows from the two-factor Hilbert–Schmidt inequality for each term. Intersecting the outer projections with the desired spectral layers and inserting the weights and \(\delta\) costs at most \(2\delta/\sqrt{uv}\) times this bound. Integrate, use Cauchy–Schwarz and (R40) at both ends, and observe
\[
                \max(L,J)\min(1,s_0/L)\min(1,s_0/J)\le s_0 .
\]
The result is bounded by \(2\cdot10^{150}\delta^2 S|v_q|\) per choice of the four dyadic labels. Summing over those labels and the near-diameter transfers costs at most \(10^{155}Y^4\delta^2 S A_b\) in trace norm.

Together §§2–5 bound (R36)'s right side by \(10^{600}Y^{90}\delta^2 S(1+A_b)\), using \(S\le1\) and (M8) for the sum of the pieces. This contradicts failure of (R31), proving Theorem 31.

## 6. Tests and limits

**Numerical.** [row_power.py](scripts/row_power.py) tests the spectral row inequality, integration, the trace bound for the matched rows of a single transfer, exact exterior elimination, a frozen radial decomposition, the volume at an antipodal tangency and the two elementary compensations of radii. It uses three different root mean squares on the same matrices. The largest observed ratio in the pointwise row bound with denominator twice the spectral width was below .97. The matched-row trace estimates bounded the observed mean trace norms at all three contrasts. See [output](output/row_power.txt), with the curvature and spectral-averaging tests of Theorems 7, 9 and 11.

**Limit.** The improvement still involves the entire off-mean power \(S^2\), and an absolute sum on the annulus. In particular a large slow component superimposed on a diffuse short-wave one may make the product large.
