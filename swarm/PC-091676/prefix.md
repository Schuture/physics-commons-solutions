# A launch test with a single fixed endpoint

**Status. Proof.** One can replace *all pairs of rational cuts* in the input condition of [transfer.md §9](transfer.md) by one **nested** family. Scan in just one direction. No window-by-window intensity calibration or measurement on the complementary intervals is required. The measurement is ordinary scalar scattering of the complex field. Measure total energy once.

This result also identifies why such a scan works despite interference. On a set of probes where one component is exponentially suppressed, the transfer between nearby cuts with that suppression must be almost diagonal. Analyticity carries that conclusion to a region arbitrarily high in the spectral plane. A sum over many short pieces then forces the **same** scalar log at high probes on an entire spatial interval. This contradicts a change in the requested spectrum there, detectable by a height moment. The unobserved column is recovered by a separate monotonicity argument.

## 1. Statement

Use the target and scaling of [transfer.md §1](transfer.md). In particular
\[
 V=Gm,\qquad \Phi_U=G F_0(U),\qquad
 0\le \partial_U\Phi_U=G f_0(U)\le (1-c)\eta\quad (c>0).
\]
The last bound on the whole upper half-plane follows from the bound on \(S\) by the harmonic maximum principle off it. Let \(a<b\) be two fixed real numbers with the spatial support strictly between them. No lower bound depending on the target mass is required for the two margins. Let \(J\) be any fixed countable dense set in \((a,b)\), augmented by \(b\).

Take any sequence of full-line \(L^2\) initial fields \(q^{(L)}\), \(L\to\infty\). Suppose
\[
 \begin{split}
 \limsup L^{-1}\int_{\mathbb R}|q^{(L)}|^2\,dx
                &\le 4\int \eta m\,dA ,\\
 L^{-1}\sum_{a_{[La,LU]}(w)=0,\ \Im w>0}\delta_w
                &\longrightarrow F_0(U,z)\,dA(z)
                 \qquad (U\in J).
 \end{split}                                                        \tag{Y1}
\]
Convergence is vague on the **whole open upper half-plane**, with multiplicity. Off-target zeros matter in this test. As usual this is a convergence assumption at each fixed window and probe test, with no required rate or uniformity. The first condition is for the untruncated input.

**Theorem.** Then (R2) of [transfer.md](transfer.md) holds. Consequently all the macroscopic spectra and intensities (R3)–(R4) follow, at launch and after actual fNLS evolution on the scale \(L\). This includes bounded varying parameters with distinct limiting ends. It also holds in probability with the corresponding hypotheses in probability, by the countable subsequence argument of the transfer theorem. One can reflect the test, fixing the right end instead, by reversing space and switching the two column roles.

On a mesh of \(n\) slow cuts, a scan from one end has only \(n\) intervals and uses a single pass of the first column at each probe. For the limiting statement the mesh must allow the observations in (Y1), for instance by eventually including each of a nested dense sequence of cuts. The theorem gives no accuracy guarantee from a fixed finite \(n\).

## 2. Limits on the record

First restrict the initial field to \([La,Lb]\). Use \(S(A,B)\) for the **unnormalized** spatial transfer from \(LA\) to \(LB\), \(T(A,B)=e^{izL(B-A)}S(A,B)\), and \(a_{AB}=T(A,B)_{11}\). Then
\[
 \det S=1,\quad \|S(A,B;z)\|\le e^{|\Im z|L(B-A)}
                    \quad(z\in\mathbb C,\ B\ge A).
\]
Indeed the potential part of the generator is anti-Hermitian and traceless. These matrices are entire by finite-interval iteration. On the real line \(S\) is special unitary, so \(S_{21}(z)=-\overline{S_{12}(\bar z)}\) everywhere. Use the normalized columns on this record,
\[
      l(U)=T(a,U)e_1,\qquad r(U)=\operatorname{adj}(T(U,b))e_2 .
\]
Their norms are at most one and \(\det(l(U),r(U))=a_{ab}\).

Call \(-L^{-1}\log\) of a modulus or norm its negative log. Take any subsequence. By the budget (R5) and compactness from §§2–3 of the transfer proof pass to a further subsequence with simultaneous local \(L^1\) and a.e. limits at each \(U\in J\cup\{a\}\),
\[
 \lambda_U=\lim -L^{-1}\log|l_1(U)|,\qquad
 p_U=\lim -L^{-1}\log\|l(U)\|,\qquad
 q_U=\lim -L^{-1}\log\|r(U)\|.
\]
Here \(q_U\) denotes a log, distinguished from the physical field \(q^{(L)}\). From the Riesz measures in (Y1) and positive Green decomposition,
\[
                  \lambda_U=\Phi_U+h_U ,
                  \qquad h_U\ge0\text{ harmonic}.                      \tag{Y2}
\]
Each harmonic function has horizontal integrals bounded by a common constant for almost all heights, by (R5), Fatou and the energy bound. The same holds for the nonnegative \(\lambda_U\). At \(b\), integration on horizontal lines above \(S\) already gives \(2\pi\int\eta m\) from \(V\). This exhausts the full budget, so the scaled energy on the record and the total energy both tend to \(4\int\eta m\), and \(h_b=0\). In particular the off-record energy is \(o(L)\).

The finite column logs as functions of \(U\) are \(2\eta\)-Lipschitz, the first nondecreasing, the second nonincreasing, by contractivity and the determinant of \(T\). Thus at almost every probe they converge uniformly in \(U\) on the entire record to the corresponding continuous extensions \(p_U,q_U\). We have
\[
 0\le p_U,\quad 0\le q_U,\quad p_U+q_U\le V,\qquad
                 p_U\le\lambda_U\quad(U\in J).                        \tag{Y3}
\]
Only the last inequality needs the restriction to measured cuts.

## 3. Persistent projection loss implies an empty target interval

We prove the following implication. Suppose on an open spatial interval \(I\subset(a,b)\) there is a dense subset \(J_1\subset J\cap I\), a bounded measurable spectral set \(E\Subset\mathbb H\) of positive area, and \(\delta>0\) such that
\[
                     \lambda_U-p_U\ge 8\delta\quad
                      \text{a.e. on }E,\quad U\in J_1.                \tag{Y4}
\]
Then \(f_0=0\) a.e. on \(I\times\mathbb H\). We give the details because taking a scalar in place of a matrix norm without a check could lose an exponential factor.

### A small entry on a large disk

Fix \(A<B\) in \(J_1\). For all sufficiently large \(L\) on this subsequence, on a subset of \(E\) of area at least \(|E|/2\) both ratios \(|l_1|/\|l\|\) at \(A,B\) are at most \(e^{-6\delta L}\). This follows by a.e. convergence, and the subset need not be fixed. The first entry of \(l(B)=T(A,B)l(A)\) gives
\[
 |T(A,B)_{12}|
 \le \frac{|l_1(B)|+|l_1(A)|}{|l_2(A)|}
 \le 4 e^{-6\delta L}
\]
there, since \(\|l(B)\|\le\|l(A)\|\). For sufficiently small \(B-A\), the unnormalized \(S_{12}\) is therefore bounded there by \(e^{-4\delta L}\).

Take \(r_0>2\) with \(E\subset\{|z|<r_0\}\). At any point in this disk apply the disk submean inequality to \(L^{-1}\log|S_{12}|\) on the centered disk of radius \(2r_0\). It contains the preceding good subset, of relative area at least \(\theta=|E|/(8\pi r_0^2)>0\). The upper bound elsewhere is \(3r_0(B-A)\). For sufficiently short intervals we get \(L^{-1}\log|S_{12}|\le-2\theta\delta\) throughout \(|z|\le r_0\). The identically zero entry poses no problem.

There exists \(\gamma>0\) independent of \(R\) such that for each \(R>2r_0\), by requiring \(B-A\le d_R\) for some \(d_R>0\),
\[
  \max_{|z|\le R}(|S_{12}|+|S_{21}|)\le e^{-\gamma L},
                \qquad R d_R<\gamma/8 .                              \tag{Y5}
\]
Indeed the growth bound out to \(R^2/r_0\) gives an upper bound \(\theta\delta/2\) on the scaled log there if \(d_R\) is small enough. Apply the three-circles inequality at the geometric mean \(R\) and use the reflection symmetry. For example take \(\gamma=\theta\delta/2\). The onset in \(L\) may depend on the finite collection of intervals used. The rate \(\gamma\) does not deteriorate as \(R\) increases.

### The scalar at high probes

All \(\lambda_U\) are harmonic above the fixed spectral support with common horizontal integral bound. By the area mean on a disk of radius \(\eta/2\), they are bounded by \(C/\eta\) at heights exceeding twice the maximum height in \(S\). Fix one open disk \(D\) so high that \(\lambda_U<\gamma/8\) there for every \(U\in J\).

Fix \(A_0<B_0\) in \(J_1\). For each sufficiently large \(R\) with \(D\subset\{|z|<R/4\}\), make a **fixed finite** subdivision from \(A_0\) to \(B_0\) at points of \(J_1\) with gaps at most \(d_R\). Write \(S_j,T_j\) for the corresponding transfers and \(h_j\) for the gap lengths in slow units. From (Y5) and determinant one,
\[
                 |(S_j)_{11}(S_j)_{22}-1|\le e^{-2\gamma L}
                     \quad (|z|\le R).
\]
In particular the 11 entry is zero free there. On \(D\), \(|(T_j)_{11}|\ge \tfrac12 e^{-2\eta h_j L}\), and at almost every probe the incoming \(l_1\) has modulus at least \(e^{-\gamma L/4}\) for large \(L\). Thus in propagating \(l_1\), the term involving \((T_j)_{12}\) is exponentially negligible. For almost every \(z\in D\) we obtain
\[
          \lambda_{B_0}(z)-\lambda_{A_0}(z)
               =\lim_{L\to\infty} H_R^{(L)}(z),\qquad
           H_R^{(L)}=\sum_j -L^{-1}\log |(T_j)_{11}| .               \tag{Y6}
\]
These analytic logs of moduli are harmonic on \(|z|<R\) and nonnegative in the upper half of this disk. On the lower half the sum is at most \(o(1)\) for fixed \(R\). In fact \(|(S_j)_{22}|\le e^{|\eta|h_j L}\) and the determinant comparison give \(|(T_j)_{11}|\ge 1-e^{-2\gamma L}\) for \(\eta\le0\).

Apply the area mean to \(H_R^{(L)}\) at a point of \(D\) in radius \(R/2\). Upstairs, (R5) bounds its integral on any horizontal slice by \(\pi/(2L)\) times the **sum** of the energies of the pieces. This is uniformly bounded because the pieces are disjoint. Downstairs use the preceding \(o(1)\) bound. The mean is therefore at most \(C/R+o(1)\). Let \(L\to\infty\) then \(R\to\infty\) through integers in (Y6). It follows that \(\lambda_{B_0}=\lambda_{A_0}\) on \(D\).

By (Y2), the signed difference of the two \(h\)'s equals \(\Phi_{A_0}-\Phi_{B_0}\) throughout the unbounded exterior component of \(\mathbb H\setminus S\) by harmonic continuation. In particular it extends continuously as zero on the whole real line and decays to zero at infinity, by the compact Green sources. Being harmonic everywhere upstairs it vanishes by the maximum principle. The potential of the nonnegative density \(F_0(B_0)-F_0(A_0)\) is consequently zero on \(D\), which forces that density to vanish. This holds between any two points of \(J_1\), proving the implication.


## 4. Determining the norm from the fixed-end scan

Write \(g(U)=\int f_0(U,z)\,dA(z)\), continuous and nonnegative. We show \(p_U=\Phi_U\) at every \(U\) where \(g(U)>0\). It suffices first to check the countable dense set of such points in \(J\).

* If \(p_U<\Phi_U\) on a set of positive area, choose a compact part with a uniform strict gap. By the Lipschitz bounds on \(p,\Phi\) the same holds with a smaller gap throughout a spatial neighborhood where \(g>0\). Since \(\lambda\ge\Phi\), (Y4) holds at all the observed cuts there, a contradiction.
* If \(p_U>\Phi_U\) on a set of positive area, the same argument gives a bounded compact set \(K\Subset\mathbb H\) of positive area, a number \(\epsilon>0\) and a spatial interval where \(g>0\) and \(p_W-\Phi_W\ge\epsilon\) a.e. on \(K\). At its observed cuts \(W\), therefore, \(h_W\ge\epsilon\) a.e. on \(K\).

For the second case, take the closure of this family of harmonic functions in locally uniform convergence. It is compact by the horizontal integral bound, local mean estimates and harmonic interior estimates. Every member is nonnegative and nonzero, since the bound on \(K\) persists. **No such harmonic function \(h\) is dominated throughout by \(V\)**. Indeed \(0\le h\le V\) would imply continuous zero boundary values and decay at infinity, implying \(h=0\). For each member there is thus a closed spectral disk of positive area on which \(h>V\) by a strict margin, persisting with half the margin in a neighborhood of that member. Take a finite subcover. Color each observed cut in the spatial interval by one covering neighborhood. For every color its cuts satisfy (Y4) on the corresponding disk by \(p_W\le V,\ \lambda_W\ge h_W\). At least one color is dense in some open subinterval, since finitely many closed sets of empty interior cannot cover an interval. Section 3 contradicts \(g>0\) there. This excludes the second case as well.

By continuity in \(U\) we have proved equality also on the closure of \(\{g>0\}\), simultaneously at a.e. probe. On complementary intervals \(\Phi\) is constant, and monotonicity extends equality across each one. At the outer ends use \(p_a=0,\ p_b\le V\) and \(\Phi_b=V\). We conclude \(p_U=\Phi_U\) throughout.

## 5. Why there is no need for the complementary scan

The other column log \(q_U\) is bounded **above** by \(V-\Phi_U\). To get equality, at a fixed typical probe consider
\[
                       D(U)=V-p_U-q_U\ge0 .
\]
This continuous function vanishes at \(b\). On compact subintervals of \(\{D>0\}\) the two unit columns at the same cut have determinant tending uniformly to zero exponentially. This follows from the finite determinant identity and uniform convergence of the two norm logs. The corresponding unit directions therefore have the same squared component moduli up to \(o(1)\), by orthogonal projection. At finite \(L\) the two negative column logs \(p^{(L)},q^{(L)}\) have a.e. derivatives
\[
 (p^{(L)})'=2\eta |l_2|^2/\|l\|^2,\qquad
 (q^{(L)})'=-2\eta |r_1|^2/\|r\|^2 .
\]
These follow directly from the two column equations since the potential parts are anti-Hermitian. Thus on that open set, by integration on compact subintervals,
\[
             D'=2\eta-2p'=2(\eta-G f_0(U))\ge 2c\eta .
\]
A component of \(\{D>0\}\) cannot end in a zero on its right. This contradicts \(D(b)=0\) if the set is nonempty. Hence \(D=0\), giving the second column.

## 6. Removing the truncation

We detail this last step to allow the anchor \(a\) to be arbitrarily close to the target. For \(a\le A<B\le b\) the limits just proved imply
\[
         \lim -L^{-1}\log\|T(A,B)\|=\Phi_B-\Phi_A                  \tag{Y7}
\]
at almost every probe. In fact apply the transfer to \(l(A)\) for one inequality. For the other, write \(\mathcal D=(l,r)\) on the truncated record and use
\[
       T(A,B)=\mathcal D(B)\operatorname{diag}
           (1,e^{2izL(B-A)})\mathcal D(A)^{-1} .
\]
In the two rank-one terms the limiting negative logs of the norms are \(\Phi_B-\Phi_A\) and \(2\eta(B-A)-(\Phi_B-\Phi_A)\), the latter larger. This uses \(\det\mathcal D=a_{ab}\) and the already established column limits. The adjugate has the same norm.

Choose \(a<a_0<b_0<b\) with all target positions strictly between \(a_0,b_0\). The record energy on either margin is \(o(L)\). For example, (Y7) on \([a_0,b_0]\) gives a lower bound \(V\) on the limiting inferior of the negative log of its scalar. Fatou on a line above the support and (R5) force the full energy there. This argument uses no scalar measurement on that middle interval.

At \(a_0\) both the true and the truncated left columns have norms \(\exp(o(L))\) at almost every probe after a further extraction, by (R5) and the vanishing scaled left tail energy. Their determinant is bounded by \(\exp(-2\eta L(a_0-a))\) by passage through the common pad from \(a\). Projecting the true column onto the truncated one thus gives a scalar multiple with modulus \(\exp(o(L))\) and residual of norm at most \(\exp(-2\eta L(a_0-a)+o(L))\). At an inner position \(U\) that residual acquires the **additional** factor \(\exp(-L\Phi_U+o(L))\) by (Y7). It is exponentially small relative to the truncated column. The right comparison uses the adjugate and the pad \(b-b_0\), giving the corresponding relative bound. At every inner point the product of truncated column norms has the same leading exponent as their determinant. Thus the determinant comparison survives as well, and the true determinant has negative log tending to \(V\). This is why an arbitrarily short fixed margin suffices.

Outside the inner interval the left or right column in the corresponding exterior has zero limiting negative log by the tail energy. Monotonicity and the determinant bound give the complementary limit for the other column there. Compactness of the logs gives local \(L^1\) convergence. All subsequences have the same limits. This gives precisely (R2) and proves the theorem.

For reflection of the observation convention one may use the field \(\overline{q^{(L)}(-x,0)}\) at launch. Reversing the spatial ODE and interchanging components converts its transfer to the adjugate of the original transfer conjugated by the interchange matrix. The normalized 11 entries on reflected intervals coincide. Apply the input implication to get all launch intervals, then the transfer theorem in the original coordinates.

**Scope.** A lower bound on zeros only near the target, which is sufficient for the full two-endpoint family with the energy bound, was not used as a replacement for vague convergence in (Y1). The harmonic remainder in (Y2) uses the full open-half-plane test. The result is also different from using a single *length* at all translations. The length here changes continuously on the macroscopic scale while the starting point is fixed.

