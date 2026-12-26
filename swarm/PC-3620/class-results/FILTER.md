# Filtering a general slow background at a larger spectral width

**Theorem 26 (proved).** For either 3D problem use the mid-gap normalization of [NOTES.md](NOTES.md) and the annular quantities \(B_0,Z_0\) of [CURVED.md](CURVED.md). Thus \(0<h\le1/4\), the annulus \(\big||q|-2\big|<h\) is split into finitely many groups \(B_j\) with centres \(1\le|\xi_j|\le3\) and an exceptional set \(Z\), and
\[
 Z_0^2=\sum_{q\in Z}|v_q|^2,\qquad
 B_0=\sum_j\left[\sum_{q\in B_j}(1+|q-\xi_j|/\delta)|v_q|^2\right]^{1/2}.
\]
Let \(Y=\log(2/\delta),\ A=10^5/h,\ M_0=A^{10^{10}},\ M_{j+1}=M_j^{10^6}\). At \(0<\delta\le1/2\),
\[
                w\le M_{10000}Y^{150}
                      [\delta^2(1+B_0)+\delta^{13/8}Z_0].            \tag{G26}
\]
In particular the square upper bound up to logarithms requires **no restriction whatever on the slow part** when \(B_0\) is bounded and the remaining squared Fourier mass on the annulus is \(O(\delta^{3/4})\). With no assumptions on the medium, take \(h=1/4\) and the entire annulus as \(Z\). Then both suprema are bounded by \(2 M_{10000}Y^{150}\delta^{13/8}\).

**Strategy.** The comparison from Theorem 24 can be made relative to a low-pass filtered operator in place of the free kinetic energy. Time propagation for this operator is needed only at width \(\rho\) of order \(\delta^{5/4}\), much larger than the trial gap. At that width [FOCUS.md](FOCUS.md) controls two interactions. The cost of the part above the filter at \(a=\delta^{3/4}\) is proportional to \(1/a\), and the cost of the annulus around length two is proportional to \(Z_0^2\). To recover the true width, one needs to divide the first cost by an adjustable factor \(K\) at the price of multiplying the second cost by just \(K\). This is done below by a first absolute moment and a one-dimensional spectral average with rational functions of the filtered operator. In particular we pay only one factor \(K\) even though there are two spectral weights. The notation G26–G39 is local here. All estimates through §6 are **proved**.

## 1. Angular references

Argue under failure of (G26), so \(w\le4\delta,\ \delta<4/M_{10000},\ Y>100\). Use C.1–C.7 of CURVED.md with
\[
      b=h^2/1000,\quad l=A^{-12},\quad r=10\delta,\quad t=w/64,
          \qquad a=\delta^{3/4},\quad \rho=M_{4000}\delta^{5/4}.
\]
In particular \(M_{9000}\delta^2<t\le\delta/16,\ \delta^2<\rho<\delta/16\). Use the momenta \(p\in k+\Gamma^*\) with \(\big||p|^2-1\big|\le b\), the same angular partition, and \(|s|\le l,\ |y|\le r\) as in C.1. The average \(\mathcal A\) includes Lebesgue measure over a reciprocal cell in \(k\), probability for the rotation and \(s\), and \(r^{-3}dy\) in the small ball. For some **upper** estimates we enlarge the \(s\)-ball to \(2l\) with the same density, writing \(\mathcal A_2\). This changes the constants of C.1–C.7 by at most \(10^6\). Indeed all their smallness conditions on \(l\) hold also at \(2l\), the unnormalized mass factor is eight, (C9)'s secant error still satisfies \(2\cdot 10^{12} l+4\cdot10^{12}/10^{20}<1/2\), and the normalization in that estimate only decreases before including this mass factor.

Use \(U\) obtained by a real even smooth Fourier cutoff of \(V\), one on \(|q|\le a\), zero on \(|q|\ge2a\), with values in \([0,1]\). This gives \(\|\partial^\gamma U\|_\infty\le (M_0/2)a^{|\gamma|}\) through order 200 by the kernel bound of F.2 in [CONES.md](CONES.md), after rescaling the differentiated symbol. For example interpolate in the squared radius using the normalized integral of \(v^{300}(1-v)^{300}\) on \([0,1]\), with constant extensions. Through order four of the rescaled differentiated symbols the resulting constants are below \(10^{10000}\) by expansion and the product rule. Write \(T=V-U\), and \(W=\sum_{q\in Z} v_q e^{iq\cdot x}\). We have \(\|T\|_\infty\le M_0\). For \(W\) we use only \(\|W\|_2=Z_0\).

The notation \(\mathcal V(s)\), or a similar calligraphic letter, means compression in the frames at \(p+s\), scalar or rotated transverse as in (M2) of [MULTISCALE.md](MULTISCALE.md). A subscript \(d\) on a matrix means its block diagonal part in the angular cells. Define
\[
 \begin{split}
  D&=D_f-\delta\mathcal V_d(s),\qquad
        (D_f)_p=|p+s|^2-1+2(p+s)\cdot y,\\
  F&=D_f-\delta\mathcal U_d(s),\qquad F_1=D_f-\delta\mathcal U(s),
                    \qquad D=F-\delta\mathcal T_d(s),\\
  R_D&=(|D|+t)^{-1/2},\qquad R_F=(|F|+\rho)^{-1/2},\qquad
                  R_1=(|F_1|+\rho)^{-1/2}.
 \end{split}                                                       \tag{G27}
\]
The operators have norm below 1 before taking weights, including on the enlarged domain. We need only prove
\[
   \mathcal A n(\delta R_D \mathcal W(s) R_D)
             \le M_{8000}Y^{120}(\delta^2+\delta^{13/8}Z_0)
                             +t/10^6 .                             \tag{G28}
\]
Indeed by (C2) we have \(t/100\le8\mathcal A n(R_D(H_{\rm full}-D)R_D)\). The slow part costs \(A^{60}Y^{80}\delta^2\) by C.7, the other fast parts besides \(W\) cost \(A^{11}Y^4\delta^2 B_0\) in trace norm and \(A^{12}Y^6\delta^2\) in squared Hilbert–Schmidt norm by (C3) with the exceptional entries omitted. Sum using (M8), or \(n(\sum_{j=1}^m X_j)\le m\sum n(X_j)\) by the same rank plus squared-norm splitting. This would contradict failure of (G26).

## 2. Bounds at the larger width

We show the following, with integrals for the enlarged ball
\[
 \begin{split}
   \mathcal A_2\|R_F\delta\mathcal T_d(s) R_F\|_{\rm HS}^2
                         &\le M_{5000}Y^{90}\delta^2/a,\\
       R_F\delta\mathcal W(s) R_F&=X_b+X_g,\\
      \mathcal A_2\operatorname{rank}X_b&\le M_{5000}Y^{90}\delta^2,\qquad
      \mathcal A_2\|X_g\|_{\rm HS}^2\le M_{5000}Y^{90}\delta^2 Z_0^2 .
 \end{split}                                                       \tag{G29}
\]
It matters in the second estimate that the rank contribution need not have a factor \(Z_0^2\).

First, by C.7 applied at scale \(\rho\) with the low profile \(U\),
\[
       \mathcal A_2 n(R_F(F_1-F)R_F)\le M_{100}Y^{80}\delta^2 .
\]
For precision one can apply C.1–C.7 with normalized profile \(U/M_0\), contrast \(M_0\delta\), and width parameter \(\rho\). Use the partition constructed at the original \(\delta\) and the original \(y\) radius. Here are the details avoiding changes of those scales. No use is made of absence of spectrum for this estimate. In C.3–C.6 the changes are potential norm \(M_0\), dyadic high threshold \(M_0\delta\), artificial velocity coefficient \(M'=10^{20} M_0\) and collar thickness \(100 M'\delta\). The low energy calculation (C10)–(C13) uses \(M_0\delta\) in place of \(\delta\) in its spectral and potential errors and \(10^{20} M_0\delta\) in its lower bound, retaining the ratio. The shift coefficient in (C10) contributes at most \(10^{20}M_0\delta\,2l\). The \(10^9\) bound on the derivative expansion of the potential is multiplied by at most \(M_0\). The high estimates (C16) can be integrated in a ball \(|y|\le 10M_0\delta\) and restricted back by positivity, with cost \(M_0^3\). The same enlargement works in that proof for each weighted squared norm. The partition estimates (C6) still hold with the original \(\delta\). The larger collar costs an extra \(M_0\) by the collar bound for arbitrary widths. The Fourier powers remain bounded by one. All these estimates use \((M_0\delta)^2<\rho<M_0\delta/16\) and \(\log(2/\rho)\le2Y\). Thus the bound follows with room in \(M_{100}\), in either scalar or vector frames, also for real \(U\) of either sign.

Use the reverse comparison (J7) of [PATCH.md](PATCH.md) with \(F,F_1,\rho\) in place of \(D,H_s,t\). It gives
\[
                R_1^{-1}R_F=C_1+C_2,\qquad
   \|C_1\|\le40\sqrt Y,\qquad
         \mathcal A_2\operatorname{rank}C_2\le M_{110}Y^{82}\delta^2 .
                                                                    \tag{G30}
\]
All uses of (M9) there are at \(\rho\ge\delta^2\), with the same choice \(\lceil4Y\rceil\) of iteration depth. Also \(\|\mathbb E_s R_F^2\|\le M_{100}Y\) for the enlarged ball, by the one-variable estimate (M5) in the central cell direction, as in (C4).

Here is the passage from the unpartitioned operator to the full-space estimate of Lemma 26a. Let \(J_0\) embed the shell in the physical fibre at \(k+s+y\), rotating the frames from \(p+s\) by shortest rotations. Take \(\chi\) a smooth momentum cutoff equal to 1 on \(\big||p|^2-1\big|\le b/4\) and zero beyond \(b/2\), and put \(J_1=\chi J_0\). Use the operator \(H\) and weight \(R_H\) in Lemma 26a with the specified \(U\), on three copies for Maxwell. We have
\[
           \|H J_1-J_1 F_1\|\le M_{10}(\delta a+\delta^2),\qquad
                       \|R_H^{-1}J_1 R_1\|\le 20\sqrt Y .            \tag{G31}
\]
In fact the commutator with \(\chi P(D_x)\), \(P\) the transverse projection or 1 as in R.7 of [RAYS.md](RAYS.md), costs at most \(M_{5}\delta a\) as in (R21). The full support of the cutoff is inside the shell in the physical labels. The kinetic error \(|y|^2\) and the change of frames cost at most \((100+60M_0)\delta^2\). The second assertion follows by (R21)'s dyadic argument since the first error is \(<\rho\). The trace per volume bound used below holds in almost all fibres, which suffices for integration.

For \(P=T\) or \(W\), write \(P_*\) for its fixed matrix of physical Fourier entries on the retained labels (one or three components), before changing frames. The integral over \(k\) of \(\|P_*\|_{\rm HS}^2\) is at most \(100\|P\|_2^2\) by unfolding. We claim
\[
 \mathcal A_2\|R_F(\mathcal P(s)-J_1^* P J_1)R_F\|_{\rm HS}^2
                           \le M_{200} Y\|P\|_2^2 .                 \tag{G32}
\]
To verify it, denote the frame embedding before rotation to \(p+s+y\) by \(J_s\), using the same labels. The rotation error has operator norm at most \(3r\), and
\(\|(J_s-J_1)R_F\|\le M_{5}\).
Indeed for a discarded mode or one on the cutoff transition, \(|(D_f)_p|\ge b/5\), and \(\|D_f R_F\|\le1+M_0\delta/\sqrt\rho\le2\), while \(3r/\sqrt\rho\le1\). Thus in the difference of the two products this factor can be taken in operator norm on one side. On the other use \(P_* J_s R_F\) or its counterpart with \(P_*^*\). Its integrated squared norm is bounded by \(M_{150} Y\|P\|_2^2\) by expanding the frame in its series at zero as in M.2 and using the preceding averaged bound on \(R_F^2\). Replacing \(J_s\) by \(J_1\) on that side costs at most \(M_5\|P_*\|_{\rm HS}\) in Hilbert–Schmidt norm. This proves (G32).

For \(R_F J_1^*\delta P J_1 R_F\), insert \(R_1 R_1^{-1}\) on each side and use (G30). Removal of terms involving \(C_2\) costs rank at most twice its rank. For the rest, factor through (G31) and \(R_H\delta P R_H\). The latter integrated squared norm is bounded by (O1) of Lemma 26a, including the extension for an arbitrary finite sum supported at lengths at least 1. For \(T\), use the first case, and for \(W\) the sharper second case proportional to \(Z_0^2\). At each fixed \(s,y\) translation of the physical fibre parameter leaves the integral unchanged, and \(\tau\) differs by the single factor \((2\pi)^{-3}\). Combining with (G32) proves the last two bounds of (G29) for \(W\). For \(T\) we obtain a rank error as in (G30) and remaining integrated squared norm at most \(M_{4500}Y^{10}\delta^2/a\). For the rank error use the **original matrix** norm \(\le M_0\delta/\rho\). In general \(\|X\|_{\rm HS}^2\le\|X-Y_1\|_{\rm HS}^2+\operatorname{rank}(Y_1)\|X\|^2\), by splitting on the kernel of \(Y_1\) and its orthogonal complement. Since \((\delta/\rho)^2\le1/a\), this gives the claimed full squared norm for \(T\). Restriction to the block diagonal can only decrease it, since \(R_F\) respects the cells.

## 3. Rational factors and local averages

Here are details for estimates in which the displacement \(s\) moves the reference as well as the spectral projection. Throughout §§3–5 fix \(k,y\) and the partition except when integrating. Dyadic lists of radii will be \(p=p_0,2p_0,\ldots\) up to and including the first radius \(\ge1\), where \(\rho\le p_0\le1\). They have at most \(5Y\) elements. For \(x\in[-1,1]\) put
\[
     b_p(x)=p/(x+i p),\qquad c_p(x)=|b_p(x)|^2,
                  \qquad s_p(x)=p x/(x^2+p^2).
\]
Let \(f_p\) be the differences \(c_p-c_{p/2}\) along this list, using zero for the preceding term in the bottom difference and replacing \(c_p\) by 1 in the **top difference only**. Thus the \(f_p\) are nonnegative and sum to 1, also if the list has one member. Write \(s_*(x)=\sum_p s_p(x)\). The following estimates hold
\[
  |s_*(x)|\le5,\quad x s_*(x)\ge (|x|-p_0)/3,\qquad
   \sum_p p\big(|s_p(x)/b_p(x)|^2+|f_p(x)/b_p(x)|^2\big)
                       \le 100(|x|+p_0).                           \tag{G33}
\]
For the first bound sum \(\min(|x|/p,p/|x|)\), with zero terms at zero. For \(|x|\ge p_0\) the first radius at least \(|x|\) gives the second bound by itself. For the third, \(|s_p/b_p|\le\min(1,|x|/p)\). For interior differences \(|f_p/b_p|\le 4\min(1,x^2/p^2)\) and also \(\le1\), directly by subtraction. At the bottom it is at most 1 unless the list has one element, in which case it is \(\le2\). At the top of a longer list it is at most \(6 x^2/p^2\) and \(\le2\). The geometric sums give (G33).

For \(p\ge\rho\), tile the \(s\)-ball of radius \(l\) by intersecting it with disjoint cubes of side
\[
                d_p=10^{-12}\min(p,l).
\]
Every whole cube used is inside the enlarged ball. Its centre for **freezing** can be any point \(z\) of that cube. Put \(F_c=F(z)\), \(Q_c=(|F_c|+\rho)^{1/2}\) and \(E_u(s)=\mathbf1_{|D(s)|\le u}\) with \(t\le u\le2\). We use the following facts.

* The Taylor series of \(F(s)-F_c\) on the cube in \(s-z\) has sum of coefficient norms times \(d_p^{|\gamma|}\) at most \(100d_p\). The series of \(\mathcal P(s)-\mathcal P(z)\) for a fixed set of entries of a multiplier \(P\) has sum of **Hilbert–Schmidt** norms with the same weights at most \(10^{12}d_p\|P_*\|_{\rm HS}\), including the same entry selection in \(P_*\). Indeed use the frame series at radius \(10^{-3}\) in M.2, expanding each monomial after translation by \(z\), then subtract the constant. The loss for the derivative on the much smaller ball is at most \(2\cdot10^3\) per variable by the geometric bound in M.2. The unrotated potential norm \(M_0\) in \(F\) is multiplied by \(\delta\), and the kinetic terms are explicit quadratic polynomials. The bounds also hold along a rotated parameter line by the same expansions in the original three coordinates.
* For any scale \(q\ge p\) in a list and \(g_q=b_q,\overline{b_q},s_q\) or \(f_q\), both
  \[
           Q_c g_q(F(s)),\qquad g_q(F(s))Q_c
  \]
  have such series with summed norms at most \(100\sqrt q\). Without \(Q_c\) the bound is 100. Indeed expand the inverses at \(F_c\) by the geometric series with ratio at most \(200 d_p/q\), using \(q/2\) also for differences. On the fixed outside factor use \(\|Q_c b_q(F_c)\|\le2\sqrt q\), by the scalar formula. The functions \(s_q,c_q\) are sums or differences of \(b_q,\overline{b_q}\) divided by 2 or \(2i\) up to sign. A constant term at the top is allowed since \(q\ge1\).
* On a whole cube the normalized integral of \(E_u(s)\) has operator norm at most \(100u/d_p\). In each angular cell integrate in its central direction first. The secant of \(D\) is a diagonal velocity greater than 1 with error of separated bound \(<1/2\), as in (M5), now on the enlarged ball. The one-parameter spectral average of M.2 on a line costs \(4u\), and the transverse area is at most \(4d_p^2\). The direct sum has the asserted bound. Consequently for a matrix \(C(s)\) with a series as above, summed Hilbert–Schmidt norm at most \(L\),
  \[
     \fint_{\rm cube}\|C(s) E_u(s)\|_{\rm HS}^2ds
                                   \le (100u/d_p)L^2 .             \tag{G34}
  \]
  Expand, drop the scalar monomials bounded by one after rescaling, and use the triangle inequality in the square root of the integral. There is no dimension factor. It is also valid if \(E_u\) on the right is replaced by any of its subprojections.

When freezing a quantity such as the cost in (G29), we can integrate the subsequent inequality in \(z\) over the cube with probability measure. Thus that cost is charged over the original cube volume after the \(s\)-integration, with no point selection issue. There is no loss for the number of cubes. We use \(p/d_p\le M_0\) for \(\rho\le p\le2\). If a decomposition of a matrix into rank and Hilbert–Schmidt parts is needed, spectral cutoffs and range projections can be taken measurably in finite dimensions. Equivalently use the smallest possible squared norm remainder at each allowed rank, obtained by removing that many largest singular values.

## 4. The first moment relative to the filtered background

Fix \(K\ge1\) with \(Kt\ge\rho\). In a spectral layer inside \(E_u\), compress \(|F|\) to this layer and let \(G_u\) project onto the part with eigenvalues \(\le100K u\), \(B_u\) onto the rest. We prove
\[
        \mathcal A\operatorname{rank}B_u
                 \le M_{6000}Y^{96}\frac{\delta^2}{a K},
               \qquad \||F|^{1/2}G_u\|^2\le100K u .                 \tag{G35}
\]
The second is the definition. For the first assume \(Ku\le1\), since otherwise there is no bad part. Use (G33) at \(p_0=K u\). For a subprojection \(E\) of the layer, \(m=\operatorname{rank}E\), \(Q_E={\rm tr}\ E|F|E\), set \(V_1=\delta\mathcal T_d(s)\). Then
\[
          Q_E\le (p_0+15u)m+
                       3\left|{\rm tr}\, E s_*(F) V_1 E\right|.
\]
Indeed \(F=D+V_1\) and \(\|DE\|\le u\). Expand \(s_*\) on one side and the identity on the other by (G33). In each summand put the larger radius \(q\) on the left and the smaller radius \(p\) on the right, taking the adjoint if needed since \(V_1\) is Hermitian. Split the left factor by dividing by \(b_q\). Each absolute trace is at most
\[
      \|(g_q/b_q)(F) E\|_{\rm HS}
                 \ \|b_q(F) V_1 g_p(F) E_u\|_{\rm HS},
\]
with \(g_q,g_p\) one each of \(s\) and \(f\) at the indicated scales. This is Hilbert–Schmidt Cauchy–Schwarz, with the conjugate needed on the first factor immaterial for its norm since the functions are diagonal in the same basis. Denote the squared second norm by \(Z_{qp}\), including the choice of factors in the sum. Using (G33) and \(ab\le 10^{-6} a^2/Y+10^6Y b^2\) with \(\sqrt q\) on the first factor gives
\[
          Q_E\le 40 p_0 m+10^8 Y\sum_{q\ge p} q^{-1} Z_{qp}.         \tag{G36}
\]
For instance each left factor occurs at most \(10Y\) times, so the part in \(Q_E+p_0m\) costs at most .003 times that sum before absorption.

We show
\[
                 \mathcal A Z_{qp}
                        \le M_{5500} Y^{90} u q\delta^2/a.           \tag{G37}
\]
Use cubes of side \(d_p\). At the freezing point \(z\) write
\[
 V_1(z)=Q_c X Q_c,\qquad
                X=R_F(z)V_1(z)R_F(z).
\]
The series bound in §3 gives summed Hilbert–Schmidt norm at most
\(10^4\sqrt{qp}\|X\|_{\rm HS}\)
for \(b_q(F(s)) V_1(z) g_p(F(s))\). For the difference replacing \(V_1(z)\) by \(V_1(s)\), it is at most \(10^{16}\delta d_p\|T_*\|_{\rm HS}\) by §3, where the entry selection can be dropped in the last norm. Thus (G34) yields a bound for the normalized integral on this cube by
\[
      10^{36}(u/d_p)
              \big[ q p\|X\|_{\rm HS}^2+
                                \delta^2 d_p^2\|T_*\|_{\rm HS}^2\big].
\]
Average in \(z\), sum over cubes with their volumes and apply the first estimate of (G29) and the bound on the integrated squared norm of \(T_*\) in §2. As \(p/d_p\le M_0\) and \(d_p\le q\), this proves (G37). In particular the use of an averaging length given by the smaller scale here costs exactly the smaller of the two factors in \(qp\).

Apply (G36) to \(E=B_u\), so \(Q_E\ge100p_0 m\). Absorb the first term, integrate and use (G37), with at most \(50Y^2\) terms and \(p_0=K u\). This proves (G35). As in Theorem 24 the rank bound is on a subspace selected by the compressed moment. It would not suffice merely to bound the number of original eigenvectors with large diagonal entries of that moment.

## 5. The interaction measured at the trial width

Split the entire spectrum of \(|D|\) at radii \(t,2t,\ldots\) up to the first one \(\ge1\), taking the bottom interval \([0,t]\) and then \((u/2,u]\). Use the projections \(G_u,B_u\) of (G35) on each layer. They need not commute with \(D\), but each is inside its respective layer. In the matrix of (G28) insert \(\sum G_u\) on both sides next to \(\delta\mathcal W(s)\), paying at most twice the sum of the bad ranks. There are at most \(5Y\) layers and \(\|R_D\|\le \sqrt{2/u}\) on a layer. We prove for each pair
\[
   \mathcal A n\left(\frac{2}{\sqrt{uv}}G_u\delta\mathcal W(s)G_v\right)
                   \le M_{6500}Y^{100}\delta^2(1+K Z_0^2).         \tag{G38}
\]
This controls the weighted blocks by the product inequality of (M8).

Use a **common** rational list from §3 at \(p_0=\rho\). For a matrix \(V_2=\delta\mathcal W(s)\), write the identity on both ends using \(f_p\) and group the pairs by their smaller radius. Thus
\[
 V_2=\sum_p f_p(F)V_2 h_p(F)+
             \sum_p \tilde h_p(F)V_2 f_p(F),
\]
where \(h_p=\sum_{q\ge p} f_q\), \(\tilde h_p=\sum_{q>p}f_q\). Hence \(h_{p_0}=1\), otherwise \(h_p=1-c_{p/2}\), while \(\tilde h_p=1-c_p\) except for the top where it vanishes. For a term in the second sum take adjoints and exchange the roles of \(u,v\). Thus take a term
\[
                G_u f_p(F) V_2 h(F) G_v
\]
where \(h\) is one of the two indicated functions, using the symbol locally. They have norm at most one. On each cube of side \(d_p\) with freezing point \(z\) we have
\[
    \|h(F)G_v\|^2\le \min(1,400K v/p),\qquad
                   \|Q_c h(F) G_v\|^2\le 10^6Y K v .                \tag{G39}
\]
For the first use \(|h(x)|^2\le4|x|/p\) and (G35), or \(p=\rho\le K v\) in the identity case. For the second use \(\|F_c-F\|\le p\). On each dyadic layer of \(|F|\) of outer radius \(q\ge p\), starting with all \(|F|\le p\), one has \(\|Q_c v_0\|^2\le3q\|v_0\|^2\) by \(\|F_c v_0\|\le2q\|v_0\|\) and Cauchy–Schwarz. Thus for arbitrary \(v_0\), summing by Cauchy–Schwarz,
\[
              \|Q_c v_0\|^2\le 40Y\langle v_0,(|F|+p)v_0\rangle .
\]
Use both (G35) and the first part of (G39) on \(v_0=h(F)G_v f\). No Lipschitz estimate on the matrix absolute value is needed.

Use \(V_2(z)=Q_c(X_b(z)+X_g(z))Q_c\) as in (G29). Its rank part costs at most \(\operatorname{rank}X_b(z)\) for the entire product, unchanged after multiplication by \(2/\sqrt{uv}\). For the other part use (G39) on the right and then (G34) on the left after taking adjoints. In fact \(f_p(F(s))Q_c X_g(z)\) has summed Hilbert–Schmidt norm of coefficients at most \(100\sqrt p\|X_g(z)\|_{\rm HS}\). Consequently the normalized integral of squared norms of this term, **including** \(2/\sqrt{uv}\), is at most
\[
            10^{14} Y K (p/d_p)\|X_g(z)\|_{\rm HS}^2 .
\]
For the change of \(V_2(z)\) to \(V_2(s)\), use (G39)'s first estimate on the right and (G34) with summed coefficient bound \(10^{14}\delta d_p\|W_*\|_{\rm HS}\) for \(f_p(F(s))(V_2(s)-V_2(z))\). This costs at most
\[
                     10^{36} K\delta^2(d_p/p)\|W_*\|_{\rm HS}^2
\]
including that same factor in the norm. The argument for a term with adjoints uses the adjoint of the very same frozen decomposition. It is important that the rank term was frozen before averaging, and that the variation was estimated directly on the original Fourier matrix.

Combine the two squared bounds with a factor two after splitting off the rank. This bounds the integrated \(n\) on this cube, since pointwise \(n(X)\le\operatorname{rank} X_1+\|X-X_1\|_{\rm HS}^2\). Average in \(z\), sum with cube volumes, use (G29) for the rank and squared norm terms, and integrate the squared norm of \(W_*\) by unfolding. Summing by (M8) over the at most \(10Y\) rational terms proves (G38).

## 6. Optimization

Use (G35) for the removed ranks and (G38) for each pair of layers, combining by (M8). Thus
\[
 \mathcal A n(\delta R_D\mathcal W(s)R_D)
        \le M_{7000}Y^{110}\delta^2
                        \big(1+1/(a K)+K Z_0^2\big).
\]
Take
\[
        K=\max\left(1,\frac\rho t,
                        \frac1{\sqrt a\max(Z_0,\sqrt a)}\right) .
\]
Then the expression in parentheses is at most
\(4(1+Z_0/\sqrt a)+(\rho/t) Z_0^2\). Since \(\delta^2/\sqrt a=\delta^{13/8}\) and \(\delta^2\rho=M_{4000}\delta^{13/4}\), the last term after multiplication by \(M_{7000}Y^{110}\delta^2\) is at most \(t/10^6\) by the assumed failure of (G26). This proves (G28), and with it Theorem 26.

## 7. Tests and limitations

**Numerical.** In filtered_matrix.py the rational decomposition is tested down to bottom scale \(10^{-12}\). The maximum moment envelope ratio in (G33) is below 2.84, before the factor 100. The two-scale rank tests use matrices with noncommuting perturbations. In the first small-window test for (G34) the projection was zero, so I subtracted a common energy placing a level at the centre of the window. In the resulting three tests the normalized averaged norm divided by the product of the rational and spectral scales was between .84 and 1. Other tests check the graph and frame comparisons, the upper and lower width parameters, and the weights and propagation estimates as documented with Lemma 26a, Theorems 11, 14, 17 and 24. Numerical examples use much smaller ratios of scales to fit in ordinary precision.

**Limit of the argument.** The first cost in (G29) controls the full inner-cell perturbation above lengths of order \(a\), while the fast term is estimated by the broadening \(\rho\) against the filtered operator. The optimization loses a power at order-one diffuse mass in the annulus. The example in TRAP.md also prevents a direct uniform square estimate for a count like (G28) on arbitrary media.
