# Counting states with weak and dilute perturbations together

**Proved.** There is a log-free upper bound proportional to the mean absolute variation of the dielectric, in both polarizations. More generally, for a sum of two perturbations we can charge the first by the \(4/3\) power of its root-mean-square size and the second by its mean absolute size. The same threshold suffices for a two-sided bound on the number of states in an interval, proportional to its length. This gives another proof of the upper exponent and an improvement for dilute media. The key to the first-moment estimate is to keep the sign of the axial resolvent. We average its singular count by an exact finite-dimensional identity. To allow a weak background at the same time we use slightly larger spectral weights on **both** sides of the coupling, and a projection estimate for changing angular coordinates. Section 8 gives the free leading term with vanishing relative error above the threshold. Section 9 proves the corresponding count in large finite squares and the upper exponent without periodicity. All statements through §9 are **proved**.

## 1. The bound

For any \(1\le\varepsilon\le3/2\) as in [NOTES.md](NOTES.md), choose any \(a\in[1,3/2]\) and real periodic functions on its period cell satisfying
\[
 \rho=\varepsilon/a=1+V+U,\qquad |V|\le1/2,\qquad
         \tau^2=\langle V^2\rangle,\qquad r=\langle |U|\rangle .
\]
Cell brackets denote averages. Then \(|U|\le1\). Both functions include their full amplitudes. We use the normalization \(y=\sqrt{a\lambda_0}\,x\) at any energy \(\lambda_0>0\), so that the test energy is 1. Denote by \(\mathcal N_i(J)\) the integral against **unnormalized** \(dk\) in a reciprocal cell in these coordinates of the number of states in \(J\), counted with multiplicity, for \(i=\mathrm{TM},\mathrm{TE}\) separately. Here \(J\) is in the normalized energy units \(\lambda/\lambda_0\).

**Theorem Z.** For
\[
                 2^{900}\big(r+\tau^{4/3}\big)\le t<2^{-100},
                       \qquad t>0 ,
\]
we have
\[
         t/4\le\mathcal N_i\big((1-512t,1+512t)\big)
                                  \le 2^{70}t .                  \tag{Z1}
\]
Consequently for each individual gap or complete gap,
\[
                         w\le2^{1100}\big(r+\tau^{4/3}\big).      \tag{Z2}
\]
Indeed take \(\lambda_0\) at its midpoint and the smallest allowed \(t\) when that is positive and in range. Use \(w<2\) for larger thresholds and the constant-medium spectrum when both moments vanish.

Taking \(V=0\) gives the first-moment bound. In particular for binary media with minority fraction \(p\) and contrast \(\delta\) take \(a\) to be the majority dielectric value. This gives \(w\le 2^{1100}p\delta\), a better power in \(p\) than the variance bound for \(p\ll\delta^2\). Also, for \(1\le j\le2\), putting \(m_j=\langle|\rho-1|^j\rangle\),
\[
                       w\le 2^{1101}m_j^{2/(j+1)} .              \tag{Z3}
\]
In fact use \(V=\rho-1\) where \(|\rho-1|\le m_j^{1/(j+1)}\), zero elsewhere. Then \(r\le m_j^{2/(j+1)}\), \(\tau^2\le m_j^{3/(j+1)}\). The \(j=2\) case agrees in power with [Theorem F](variance.md). We do not establish sharpness at \(j<2\).

Use the integrated full trace \(\mathcal T\), the transverse trace, both sets of norms, measurability and ideal bounds of [strip.md](strip.md) §1. We write \(\mathcal T(\operatorname{rank}X)\) for the integral of the fiber ranks. A singular count at \(b>0\) means the dimension of the right singular space with singular values **greater than** \(b\), equivalently the least codimension needed for a restriction of norm at most \(b\). The latter statement follows by intersection with that singular space. Consequently we can estimate these counts for sums by adding thresholds and counts. An unspecified rank in a fiber can also be paid as that many linear constraints on the input. Projections onto constraint kernels are measurable by taking the zero projection in the spectral calculus of the sum of squares of the constraint maps, first on the finite trial space.

## 2. Reduction to a fixed finite list and a sparse term

Use the mass pencil \(H=A-\rho\) at 1 from NOTES.md §2. Project onto momenta \(|\xi|\le2\), retaining just the parallel component of the reversed TE pencil and a single component in TM. Call this projection \(P\). Use any measurable unit parallel vector, with its sign chosen in §3, and at zero any unit vector. On the complement the free diagonal has modulus at least one. Thus the complementary block of \(H\) has inverse of norm at most two. Form the Schur complement \(S\) on \(P\). With \(E(\xi)=|\xi|^2-1\), we have
\[
 S= E-P V P+P\sqrt u\,B_*\sqrt u\,P,\quad
       u=|U|+4(V^2+U^2),\quad \|B_*\|\le1,\quad
                         m=\langle u\rangle\le5r+4\tau^2.          \tag{Z4}
\]
Indeed the feedback is bounded in absolute quadratic form by \(2P(V+U)^2P\). With \(PUP\) this gives domination by \(P u P\). Factor the dominated form on the range of \(\sqrt u P\) by its value on preimages. The absolute bound makes this well defined by polarization, and the representing Hermitian operator has norm at most one. Extend by zero off that range. It is measurable, for instance by taking the inverse on the positive eigenvalues of \(P u P\) to choose the preimages. The domain assertions for the high solution follow from the complementary inverse as in NOTES.md §3. We will keep this possibly nonlocal \(B_*\) inside a product with the two outside factors. We need no covariance of \(B_*\) under axial shifts of the base point.

## 3. Twelve sectors and six pairs of strips

Write \(\theta_i=i\pi/6,\ 0\le i<12\), and choose \(\beta\) uniform on \([-.01,.01]\). Use the half-open sectors of angles
\[
                    \theta_i+\beta+[-\pi/12,\pi/12).
\]
The origin is assigned once, say to sector zero. For the pair \(i,i+6,\ i<6\), use a common axial unit vector in direction \(\theta_i\) and the transverse unit vector obtained by rotating it through \(\pi/2\). Use coordinates \((p,z)\), transverse then axial, within each pair. The sign \(\sigma_i\) is \(+1\) for \(i<6\), \(-1\) otherwise. In each copy take the whole cylinder \(|p|\le .6\) with maximal axial domain. Its physical subset \(J_i\) consists of the part of \(|\xi|\le2\) in sector \(i\), which fits since \(2\sin(\pi/12+.01)<.6\). The transverse interval \(I_i\) projected from the unit circle in that sector consists of
\(p=\sigma_i\sin(\beta+\theta),\ -\pi/12\le\theta<\pi/12\).
Thus \(I_i\subset[-1/3,1/3]\), \(|I_i|\ge.5\), and each endpoint has density \(\le60\).

Use the following multipliers in each copy, with extension by zero to the full momentum space when mapping out of the cylinder:
\[
 \begin{split}
 d(p)&=\sqrt{1-p^2},\qquad G=(2d)^{-1/2},\qquad
                 \mathbb A_i=\sigma_i z-d(p),\\
 M_i&={\bf1}_{I_i}G,\qquad M_i^0={\bf1}_{I_i}G R_i^0(p),\\
 W_i&={\bf1}_{J_i}(|z|+d)^{-1/2} R_i(\xi),\qquad
                   R_i^0(p)=R_i(p,\sigma_i d(p)).
 \end{split}                                                       \tag{Z5}
\]
For TE use \(R_i(\xi)=\sigma_i \xi/|\xi|\) in global vector coordinates, and the chosen unit convention at zero. In TM both directions are 1. Let \(W\) and \(M^0\) sum the corresponding maps from the twelve copies. Let \(W_{\rm ph}\) denote \(W\) restricted to the physical inputs, which maps bijectively to \(P\). On the physical labels \(E=(|z|+d)\mathbb A_i\) and \(R_i\) supplies the parallel sign in (Z4). Consequently the operator
\[
 \begin{split}
 H_e&=\mathbb A-W^* V W+X^* B_* X,\quad
          \mathbb A=\bigoplus_i\mathbb A_i,\qquad X=\sqrt u\, W
 \end{split}
\]
is the direct sum of \(W_{\rm ph}^* S W_{\rm ph}\) on physical labels and the free \(\mathbb A_i\) on their respective complements. Both norms of \(W_{\rm ph}\) and its inverse are at most \(\sqrt3\).

Use the single-sign models and weights
\[
 \begin{split}
  B_i&=M_i^* V M_i,\qquad L_i=\mathbb A_i-B_i,\qquad
      L=\bigoplus_i L_i,\qquad D=|L|+t,\qquad
      Z=(D/t)^\alpha,\quad \alpha=1/64,\\
  K&=ZD^{-1/2}\big(\bigoplus_i B_i-W^* V W\big)D^{-1/2}Z ,\\
  G_t&=(L+\mathrm i t)^{-1},\qquad
      Y=XD^{-1/2}Z^{-1},\qquad T=X G_t X^* .
 \end{split}                                                       \tag{Z6}
\]
All these operators refer to the same base point \(k\) and period lattice. The free and single-sign operators use the same domains as in strip.md §1, with finite windows on each fiber, and the added terms in \(H_e\) are bounded. In particular \(K\) is compact fiberwise by the decay of its two outside weights and \(Y,T\) have finite rank there. In the proof below the counts at \(1/100\) of \(K,Y,Y^*,T\), denoted \(n_K,n_Y,n_Y,n_T\), will satisfy
\[
      \mathbb E_\beta\int ( n_K+4n_Y+n_T )\,dk\le t/16 .           \tag{Z7}
\]
The two weights in \(K\) are larger than in (U4), which makes the weights in \(Y\) smaller. In \(T\) we must estimate the resolvent itself with its real part of either sign.

## 4. Projection estimates and the cost of the weak part

### 4.1. Good subspaces in each spectral window

For each \(a=t,2t,4t,\ldots\) let \(P_a\) select \(|L|<t\) at the first width and \(a/2\le |L|<a\) at subsequent widths. Call widths through the first \(a\ge1\) low. For each low width cut within \(P_a\) in each copy by removing the right singular space of \(B_i P_a\) above
\[
            v_a=t^{1/8}a^{5/8},\qquad b_a=a+v_a .
\]
Let \(Q_a\) be the retained projection summed over copies. Suppress copy indices on restrictions of \(P_a,Q_a\). On higher widths take \(Q_a=P_a,\ b_a=2a\). By (U2),
\[
 \begin{split}
        \mathcal T(\operatorname{rank}(1-Q))
              &\le 2^{12}\tau^2/\sqrt t,\qquad Q=\sum_a Q_a,\\
            Q_a &\le 2 f_{b_a}(\mathbb A),\qquad
                       f_b(y)= b^2/(b^2+y^2).                   \tag{Z8}
 \end{split}
\]
Indeed \(\|B_i\|_2^2\le\tau^2\) in transverse norm from its entries. Thus the cost is at most \(24\tau^2\sum_{\rm low} a/v_a^2\le 2^{12}\tau^2/\sqrt t\). On the retained space \(\|\mathbb A y\|\le b_a\|y\|\) by \(\mathbb A_i=L_i+B_i\) and \(\|B_i\|\le1/2\) on the high windows. Use (9)'s order argument in NOTES.md. No commutation of \(Q_a\) and \(L\) within the window is needed.

### 4.2. Facing sectors

On each of the six pairs take the matrix with off-diagonal entries \(M_i^*V M_{i+6}\) and adjoint, zero diagonal. With weight \(ZD^{-1/2}\) on both sides, the singular counts above \(1/400\) of their direct sum cost in integrated expectation at most \(2^{180}\tau^2/\sqrt t\).

Here are the details of the use of (F2)–(F3) in [variance.md](variance.md), which in turn use (U3) in strip.md. We use (F3) for arbitrary \(t\) in the range of §1 here. Its proof contains no relation between \(t\) and \(\tau\), and the final substitution for \(\tau^2\) in (F2) is not used. The two signs may now have different intervals \(I_i,I_{i+6}\). The generators on the respective intervals are still \(H_\sigma=\sigma L_i\) with additive common \(z\) and the signal is \(M_i^*V M_{i+6}\). The integral proof of (U3) applies with the following changes.

* In §§3,6 of strip.md each cosine partition restricts to its own interval, still inside \([-1/3,1/3]\). Use the same extensions on both sides. The length bounds for \(|p+p'|\), the extension estimate, the potential actions in (U17) and the entire positive commutator proof are unchanged.
* In §4 there the probability of being within distance \(a_1\) of a boundary is now at most \(240a_1\). In §5 the exit probability for either interval at a fixed input and with transfer \(u_1\) is at most \(120|u_1|\), by the two endpoint densities. The estimates are one-sign bounds, so independence of the two intervals is unnecessary. The commutator and (U14) constants increase by at most a factor 16. The two small-time estimates in trace norm in variance.md §2 are unchanged.

Thus (F3) holds with an extra factor \(2^{10}\) in both bounds, using the same geometric summations. In the rectangle sum as in (U4), with larger width \(M=2^j t\), use the extra factor \((2M/t)^{4\alpha}\) for the two enlarged weights in the squared estimate, which suffices also in the trace estimate. Sum using
\(\sum_{j\ge0}(2j+1)2^{-j(1/2-4\alpha)}<64\).
One may truncate at any sufficiently large width before summing, since the tail tends to zero in operator norm with \(t\) fixed by the outside powers \(-1/2+\alpha\). Cutting the two resulting pieces at \(1/1600\) each and taking the tail smaller than \(1/1600\) gives the asserted count by (U4)'s calculation, including both signs and all pairs.


### 4.3. All other terms

For this comparison let \(M_{\rm pair}\) sum the two \(M_i\) in each pair to its own scalar plane, and use a copy of \(V\) on each of the six planes. The remaining central matrix is
\[
                      C=M_{\rm pair}^* V M_{\rm pair}-W^* V W .
\]
For any two widths \(b,d'>0\) we have
\[
 \begin{split}
  &\mathbb E_\beta\|f_b(\mathbb A)^{1/2} C
                         f_{d'}(\mathbb A)^{1/2}\|_{\mathcal T,2}^2\\
  &\hspace{20mm}\le 2^{40}\tau^2\min(bd',b,d').
 \end{split}                                                       \tag{Z9}
\]
To prove the one-width bounds, drop the other weight, unfold the full trace, and integrate the one retained free weight over the cylinder, at most \(2\pi b\) or \(2\pi d'\). The scalar coefficient factor before \(V_q\) has modulus at most four, and we have just \(12^2\) copy pairs.

For the product bound assume both widths at most one. At output \(\eta=\xi+q\), input \(\xi\), use the two coordinate systems of their copies, which may differ. If either axial energy \(|\mathbb A_i|\ge1/10\), the respective squared weight is at most 100 times its width squared. Use the one-width bound on the other side. This step includes every wrong sign. On the remaining set both momenta are on their active signs and
\[
      E=(|z|+d(p))\mathbb A_i,\qquad .8\le |z|+d(p)\le3,
\]
so both weights are bounded by the radial weights at triple widths. For each fixed pair of copies the mean squared discrepancy of scalar coefficients there, before \(V_q\), is at most
\[
        2^{18}\big(|E(\xi)|+|E(\eta)|+|\det(\xi,\eta)|\big).
\]
Here are direct checks.

* On either side the angular selection in \(J_i\) differs from the projected selection in \(I_i\) with probability at most \(240|E|\). Indeed radial projection onto the unit circle changes the transverse coordinate by at most \(|E|\) since it moves the point by at most this amount. In the correct hemisphere the projected coordinate is one-to-one on the circle, and the endpoints have the stated densities. The amplitude change from \((|z|+d)^{-1/2}\) to \(G\) is at most \(2|\mathbb A_i|\).
* In the same pair of sectors with both physical indicators present, the oriented vectors for TE form the smaller angle up to a reversal. Its size is at most \(2(\pi/12+.01)<\pi/2\). The squared error of the dot product from one is at most the sine of that angle, bounded by \(2|\det(\xi,\eta)|\) since both radii are \(\ge\sqrt{.7}\). For TM there is no such error.
* In different pairs the model entry vanishes. For both physical indicators to be present the two angles modulo \(\pi\) must be separated by at least one of the six moving boundaries on that circle, up to endpoints. The probability is at most 300 times the circular distance modulo \(\pi\), which is at most \(3|\det(\xi,\eta)|\) by the lower radius bounds and the sine inequality.

These estimates with the amplitude bounds give the asserted discrepancy. Now apply (15) of NOTES.md at unequal widths as in (F13), with integral bound \(2\pi^2(3b)(3d')\), and sum \(|V_q|^2=\tau^2\) in the sense of Parseval. Including all pairs gives (Z9).

Replace \(C\) by \(Q C Q\) inside the two outside weights of (Z6). This costs rank at most twice (Z8)'s loss. On the remaining matrix \(Z D^{-1/2} Q C Q D^{-1/2} Z\) sum the squared norms over the orthogonal input and output windows. By (Z8),(Z9) the expected full squared norm is bounded by
\[
       2^{48}\tau^2\sum_{a,c}
       \frac{(a/t)^{2\alpha}(c/t)^{2\alpha}}{a c}
                      \min(b_a b_c,b_a,b_c)
              \ \le\ 2^{70}\tau^2/\sqrt t .                     \tag{Z10}
\]
In the rectangle one first bounds the norm of each outside weight on its window, leaving \(Q_a C Q_c\) to which the two order bounds apply by trace positivity. For the sum use
\[
 \begin{split}
    \sum_{a\ {\rm low}}(a/t)^{2\alpha} b_a/a
       &\le 100 t^{-1/4},\\
    \sum_{a\ {\rm high}}(a/t)^{2\alpha}/a
       &\le 4t^{-2\alpha}.
 \end{split}
\]
Indeed \(v_a/a=t^{-1/4}(a/t)^{-3/8}\), giving geometric sums. These inequalities handle both low and mixed pairs, using \(b_a\) for the low side in the mixed case. On high pairs take \(a\le c\), use \(b_a=2a\) and sum in \(c\) then \(a\), at cost \(\le 32t^{-4\alpha}\) including the reverse order. This proves (Z10). Cutting it at \(1/400\) and adding §4.2 proves
\[
                          \mathbb E\int n_K\,dk
                              \le2^{200}\tau^2/\sqrt t .          \tag{Z11}
\]

## 5. The sparse factors and the signed resolvent

### 5.1. Replacing the outside multipliers

Let \(X_0=\sqrt u\, M^0\) with \(u\) as in (Z4). All copies of \(M_i^0\) are independent of their own common axial coordinate. In the following estimates only one chart at a time occurs in a squared norm summed over inputs. For every low width,
\[
 \begin{split}
       \|X_0 P_a\|_{\mathcal T,2}^2&\le 2^6 m a,\\
    \mathbb E_\beta\|(X-X_0)Q_a\|_{\mathcal T,2}^2
                                &\le 2^{30} m a^{9/8}.            \tag{Z12}
 \end{split}
\]
The first is (U2), using the transverse squared norm at most \(m\) for each of twelve maps by summing the squared Fourier coefficients of \(\sqrt u\). For the second use (Z8), then unfold. At a fixed point in a cylinder
\[
           \mathbb E_\beta |W_i-M_i^0|^2
                         \le 2^{12}\min(1,|\mathbb A_i|).
\]
For \(|\mathbb A_i|<.1\) use the indicator and amplitude comparisons of §4.3 and the unit-vector comparison to the circle, at most \(2|\mathbb A_i|\) as in (F7). Outside this range boundedness suffices. Thus the axial integral with the weight \(f_{b_a}\) costs at most \(2^{16}b_a^{3/2}\), by \(\min(1,|x|)\le |x|^{1/2}\) and splitting at \(b_a\). The remaining transverse length per copy is at most two. Since \(b_a\le3a^{3/4}\) for low widths, this proves (Z12).

Let \(P_0\) denote the sum of the low windows **in this section**. We have \(\|X\|_{\mathcal T,2}^2\le 64m\) since \(W\) is supported on the physical ball with squared multiplier at most two. On \(Y\) from (Z6), first discard \(X(P_0-QP_0)D^{-1/2}Z^{-1}\) by rank using (Z8). For the low part left, the sum of the expected squared norms is bounded via (Z12) by
\[
      2^{35}m\sum_{a\ {\rm low}} (t/a)^{2\alpha}
                                    (1+a^{1/8})\le2^{46}m.
\]
The high part has squared norm at most \(64m\) since its weight is at most one. This proves
\[
                    \mathbb E\int n_Y\,dk
                  \le 2^{65}(m+\tau^2/\sqrt t).                  \tag{Z13}
\]

For \(T\), remove the high part of \(G_t\) at full trace-norm cost at most \(64m\) by the same bound on \(X\). In the rest insert \(Q_a\) on both sides of \(P_a G_t P_a\) at rank cost at most twice (Z8)'s loss. Now replace \(X\) on both sides by \(X_0\). By (U1), the triangle inequality, Cauchy–Schwarz in \(\beta\), and (Z12), this costs in expected full trace norm at most
\[
          2^{36}m\sum_{a\ {\rm low}}
                           (a^{1/16}+a^{1/8})\le 2^{44}m .
\]
Indeed the window resolvent norm is at most \(2/a\), one factor in each difference has root mean squared norm at most \(2^{15}\sqrt m\,a^{9/16}\) and the other at most \(2^{16}\sqrt m(a^{1/2}+a^{9/16})\). Undo the \(Q_a\)'s at the same rank cost. We have reduced to \(X_0 P_0 G_t X_0^*\) with no loss depending on the number of scales.

### 5.2. A counting identity

For a finite Hermitian matrix \(D_0\) and a map \(J\) from its space to any Hilbert space, write \(n_b(F)\) for the singular count of \(F\) at \(b>0\). Then
\[
  \int_{\mathbb R} n_b\big(J(D_0-x)^{-1}J^*\big)\,dx
                                 =\frac2b \operatorname{tr} J^*J . \tag{Z14}
\]
Work off the finite set of poles and restrict the other space to the range of \(J\). For eigenvalues above \(b\), the count equals the number of eigenvalues below \(x\) of \(D_0-J^*J/b\) minus that for \(D_0\). Indeed eliminate either diagonal block from the Hermitian two-by-two block matrix with diagonal \(D_0-x,bI\) and lower off-diagonal \(J\), preserving the negative dimension by invertible congruence. For eigenvalues below \(-b\) use the corresponding difference for \(D_0,D_0+J^*J/b\), ignoring a finite number of equalities. Integrating these differences of step functions gives the difference of the two extreme traces, as claimed. In particular there is no logarithm from summing sizes of the real denominators.

### 5.3. Axial averaging of the resolvent

Sum \(X_0 P_0 G_t X_0^*\) over the twelve copies, estimating counts separately at \(2^{-16}\). Fix one of them with operator \(L_i\). In the integrated count translate the base point axially so \(L_i\) changes by \(-x I\), \(x\) uniform in \([-1/4,1/4]\), making the translation with sign \(-\sigma_i\). The integral is unchanged by periodicity and relabeling. The outside multiplier \(X_{0,i}\) is unchanged at fixed labels.

On the shifted family replace the moving window \(P_0\) by the fixed projection \(P_*={\bf1}_{|L_i|\le3}\). The fixed projection contains every moved window, and on the difference \(|L_i-x|\ge1\). Thus the expected full trace-norm loss is at most \(6m\) by (U2), which gives
\[
           \|X_{0,i}P_*\|_{\mathcal T,2}^2\le 6m .
\]
We must estimate in this fixed projection the inverse of \(L_i-x+\mathrm i t\) between \(J=X_{0,i}P_*\) and \(J^*\). Replace it by the real inverse. On \(|L_i-x|<\zeta t\), \(\zeta=2^{-30}\), pay the whole difference by rank, integrated at most \(4\zeta t\) by (U2) and the cylinder length. On the rest the modulus of the scalar difference is at most \(t/|L_i-x|^2\). Its average in \(x\), with this restriction, is at most \(4/\zeta\) by integrating on the full line with density two. The cost in expected full trace norm is therefore at most \(24m/\zeta\), by spectral decomposition and the trace norms of the rank-one sandwiches.

Finally apply (Z14) at \(2^{-18}\) to the compression of \(L_i\) to \(P_*\). The mean count costs at most \(2^{23}m\) after integration, using \(x\)-density two. Cutting each trace-norm error in this axial comparison at \(2^{-18}\) now bounds the count at \(2^{-16}\) for the original copy. All these operations concern measurable finite projections or their sandwiches, and poles on sets of axial measure zero have no effect. Sum the twelve counts, then include the rank costs of §5.1 and its trace-norm errors cut together at \(1/400\). This gives
\[
                  \mathbb E\int n_T\,dk
                 \le 2^{90}(m+\tau^2/\sqrt t)+48\zeta t.          \tag{Z15}
\]
By (Z11),(Z13),(Z15) and \(m\le 5r+4\tau^2\), the threshold of §1 proves (Z7).


## 6. A rank comparison in both directions

All rank arguments are fiberwise. Write \(\mathcal D= D^{1/2} Z^{-1}\) and \(\nu=.01\). Suppose \(H_e y=x\), with \(y\) in its domain. Set \(f=\mathcal D y,\ z=Xy,\ b=x+\mathrm i t y\). We have
\[
       y=G_t\big(b-\mathcal D K f-X^* B_* z\big).
\]
This is a domain identity since \(K\) has the outside factor \(\mathcal D^{-1}\) on each side. Impose the following homogeneous linear conditions on the trial vectors that determine \(x,y\).
* \(f\) avoids the right singular space of \(K\) above \(\nu\).
* \(B_*z\) avoids the right singular spaces of \(Y^*\) and \(T\) above \(\nu\).
* Both \(ZD^{1/2}G_t b\) and \(D G_t K f\) avoid the right singular space of \(Y\) above \(\nu\).

Here avoiding means being orthogonal. Using \(D,Z\) as functions of \(L\), we have
\[
        \|D G_t\|\le\sqrt2,\qquad
        \|Z D^{1/2}G_t\|\le 2/\sqrt t .
\]
For the second use \(Z D^{-1/2}\le1/\sqrt t\). Apply \(\mathcal D\) and \(X\) to the identity for \(y\). In the first use
\(\mathcal D G_t X^*=D G_t Y^*\), and in the second use \(XG_t\mathcal D=Y D G_t\). It follows that
\[
 \begin{split}
   \|f\|&\le2\|b\|/\sqrt t+2\nu\|f\|+2\nu\|z\|,\\
   \|z\|&\le2\nu\|b\|/\sqrt t+2\nu^2\|f\|+\nu\|z\| .
 \end{split}                                                       \tag{Z16}
\]
Consequently \(\|f\|\le3\|b\|/\sqrt t\) and \(\|z\|\le .1\|b\|/\sqrt t\), by adding and substituting. A fourth constraint of cost \(n_Y\) is still available in (Z7).

### 6.1. Enough physical states

Use as trial subspace for \(x\) the range of \({\bf1}_{|L_0|< t}\) on the invariant strip \(I_0\) of copy \(i=0\) alone. Here \(L_0\) refers to the copy, not a free operator. The integrated dimension is \(2t |I_0|\ge t\) by (U2). Require \(x\) orthogonal to \({\bf1}_{|H_e|<64t}\) and take \(y\) by inverting \(H_e\) on its complement. In counting the cost of orthogonality, in addition to the **physical** spectral count at \(64t\), the free complement costs integrated rank at most \(2^{22}t^2\). In fact only the free labels outside \(J_0\) with \(p\in I_0,\ |\mathbb A_0|<64t\) can matter. They have the correct sign and lie in the ball. Projecting radially to the circle changes their transverse coordinate by at most \(192t\), so \(p\) must be this close to an endpoint of \(I_0\). Multiply that length bound at the two endpoints by \(128t\).

Impose the constraints of (Z16) and also require \(ZD^{1/2}x\) orthogonal to the right singular space of \(Y\) above \(\nu\). If there were a unit \(x\) left, \(\|y\|\le1/(64t)\), so (Z16) gives \(\|f\|\le4/\sqrt t,\ \|z\|\le1/\sqrt t\). Also \(\|\mathcal D x\|\le2\sqrt t\) and \(\|X x\|\le 2\nu\sqrt t\). But then
\[
 \begin{split}
 1=|\langle x,H_e y\rangle|
    &\le \|Lx\|\|y\|+\|\mathcal D x\|\|K f\|+\|X x\|\|z\|\\
    &\le 1/64+8\nu+2\nu<1.
 \end{split}
\]
Thus by (Z7) the mean integrated dimension of the physical part of \({\bf1}_{|H_e|<64t}\) is at least \(t-t/16-2^{22}t^2\ge t/2\).

Send this physical subspace by \(W_{\rm ph}\) to the low coordinates of \(H\) and extend by solving for zero residual on the high coordinates as in (Z4). The low residual in norm divided by the low vector norm is at most \(3\cdot64t\) by the two inverse norms of \(W_{\rm ph}\) in the congruence. The extended vector has at least that low vector norm. The mass conjugation of NOTES.md §2 costs at most two in the ratio. Thus we have a subspace with unit residuals \(<512t\) at normalized energy 1. Projection into that spectral window is injective by the spectral theorem. The window excludes zero, so the TE reversal preserves its dimension. Integrating and using independence of the final physical count from \(\beta\) gives the lower bound of (Z1).

### 6.2. No excess of states on the same scale

For the reverse comparison take \(y\) in the range of \({\bf1}_{|H_e|<2^{16}t}\), \(x=H_e y\), and impose the constraints of (Z16). If a nonzero vector left there were orthogonal to \({\bf1}_{|L|<2^{60}t}\), we would have
\[
        2^{60(1/2-\alpha)}\sqrt t\,\|y\|\le\|\mathcal D y\|
              \le 3(2^{16}+1)\sqrt t\,\|y\|,
\]
which is impossible. By (U2) on the twelve cylinders and (Z7), the expected integrated dimension in this window for \(H_e\) is at most \(12\cdot 1.2\cdot 2^{61} t+t/16\).

For any vector \(v\) in the spectral window in (Z1) of the mass-conjugated problem, put \(z=\rho^{-1/2}v\). We may use the reversed TE problem as above. Then \(\|Hz\|\le 2\cdot512t\|z\|\). With \(z_l=Pz,\ z_h=(1-P)z\), the high equation gives
\[
  \|z_h\|\le2\|Hz\|+\|z_l\|,\qquad
            \|z\|\le3\|z_l\|,\qquad
   \|S z_l\|\le 2\|Hz\|.
\]
Here the cross block of \(H\) has norm at most \(1/2\), and for the last inequality substitute the high equation into the low one. Hence \(z_l\) determines \(v\) injectively on the spectral subspace. Taking \(W_{\rm ph}^{-1} z_l\) gives unit residuals below \(2^{16}t\) for \(H_e\), using the two factors bounded by \(\sqrt3\). Project onto the latter window as before. The integrated estimate just proved gives the upper bound of (Z1).

## 7. Scope and units

In the original momentum coordinates, divide the integrated count by \((2\pi)^2\) to count per physical area. Thus (Z1) gives bounds \(a\lambda_0 t/(4(2\pi)^2)\) and \(2^{70}a\lambda_0 t/(2\pi)^2\) for the corresponding count per area around energy \(\lambda_0\). In comparing this to a complete gap one may use either spectrum alone. One can also add the two counts to count both polarizations with multiplicity. The estimate is uniform in the period cell. The lower construction in NOTES.md shows why a two-sided estimate of this type for all contrasts cannot be continued uniformly to widths \(o(\delta^{4/3})\).

## 8. A local asymptotic with a sharp threshold power

We strengthen (Z1) to give the **free leading term** when the width is large compared with the threshold. With the same normalization, suppose that \(0<e\le 1/128,\ t>0\) and
\[
                t+\frac{r}{t}+\frac{\tau^2}{t^{3/2}}
                                    \le 2^{-2000}e^{100}.          \tag{Z17}
\]
Then for \(i=\mathrm{TM},\mathrm{TE}\),
\[
        \left|\mathcal N_i((1-t,1+t))-2\pi t\right|
                                      \le 100 e^2 t .              \tag{Z18}
\]
In particular at \(t\to0\) with \(t/\delta^{4/3}\to\infty\) the ratio to the free count tends uniformly to one. The factor \(2\pi\) is the area of the free annulus divided by \(t\). The simultaneous examples in (1) of NOTES.md preclude any larger exponent of \(\delta\) in this last sufficient condition. One can center in the actual gap and take an interval inside it of a fixed small constant times \(\delta^{4/3}\).

### 8.1. Scaling the singular counts

Use \(n=2\lceil10/e\rceil\) sectors with centers \(2\pi j/n\), half-width \(\pi/n\), \(\beta\) uniform on \([-.1/n,.1/n]\) and the same cylinders on the \(n/2\) axes. In particular the maximum angle to the corresponding direction is \(<4/n\). Keep \(t\) as in (Z17). Replace the singular threshold \(\nu\) in (Z7),(Z16) by \(2^{-20}e^3\), and \(\zeta\) in §5.3 by \(2^{-30}e^4\).

Here we spell out the losses with these choices. The endpoint densities are at most \(10n\). All the support, slope and cylinder bounds persist except that only the upper bound on \(|I_i|\) is used. With these parameters the left side of (Z7) is at most
\[
    2^{400} n^{12}\nu^{-4}\zeta^{-2}(m+\tau^2/\sqrt t)
                                 +4n\zeta t \ \le 2^{-12}e^2 t .  \tag{Z19}
\]
Indeed (Z8)'s rank bound gains at most \(n\). In §4.2 the mean commutator and squared intertwining bounds from the boundary errors increase by at most \(16n\) before the time summations. The only such factors are in (U9),(U14), with (U12) linear in the former and (U13) using their square roots. Allow \(2^{16}n^2\) extra in (F3) for one pair and sum over \(\le n\) pairs. In (Z9) allow \(n^2\) extra for pairs and \(n^2\) for the discrepancy. The sum of the angular boundary densities modulo \(\pi\) is at most \(5n^2\), and a single transverse endpoint has density \(\le 10n\). Thus \(n^4\) suffices as extra factor also for (Z10). In (Z12) there is only the single-copy endpoint comparison and a sum over \(n\) copies, so an extra \(n^2\) suffices. These estimates, cut at fixed fractions of \(\nu\) in place of the fixed fractions of \(.01\), cost an extra \(\le 2^{20}\nu^{-2}\) in singular counts through §5.1. In §5.3 allocate \(\nu/(4n)\) per copy, with each of the three cuts there at \(\nu/(16n)\). Formula (Z14) and both trace-norm cuts then cost at most \(2^{16} n^2 m/(\nu\zeta)\) in total, plus the displayed rank from the near poles. These bounds give the first inequality of (Z19) with room, and the second follows by \(n\le22/e\), \(m\le5r+4\tau^2\) and (Z17).

For any self-adjoint operator \(B\) under consideration write \(N(B,a)\) for the fiber count in \((-a t,a t)\). After imposing at most the rank loss in (Z19) we have operator norm at most \(7\nu\) on the remaining domain for the difference
\[
                       t(H_e+\mathrm i t)^{-1}-tG_t .
\]
In fact for a unit source \(b\) put \(y=(H_e+\mathrm i t)^{-1} b\), with \(x=H_e y\) in §6. Impose the constraints before (Z16). Then \(\|f\|\le3/\sqrt t,\ \|z\|\le .1/\sqrt t\) by (Z16). Use the identity for \(y-G_t b\), with \(\|G_t\mathcal D\|\le2/\sqrt t\) and \(G_t X^*=G_t D^{1/2} Z Y^*\), giving the claim.

The singular count of \(t(B+\mathrm i t)^{-1}\) above \((1+a^2)^{-1/2}\) is exactly \(N(B,a)\), and the magnitude of the derivative of this threshold is at least .15 on \([1/4,1]\). Hence for \(.4\le a\le .6\), \(N(H_e,a)\) is bounded by \(N(L,a\pm80\nu)\) on the corresponding sides, allowing that same loss in dimension. Indeed intersect the subspace above the larger singular threshold with the good domain of the difference and use the triangle inequality in the other operator. This works for strict intervals without deleting possible eigenvalues at their endpoints.

The integrated count for \(L\) is precisely \(2a t\cdot1.2 n\) by (U2). Subtract the spurious free count for \(H_e\), the part outside the physical labels at the actual width \(a t\). The result compares \(N(H_{\rm ph},a)\), \(H_{\rm ph}=W_{\rm ph}^* S W_{\rm ph}\), with the free count on the physical sectors. At each fixed \(\beta\) this free count integrated over \(k\) differs from
\[
                  2at\sum_i |I_i|=2at\cdot 2n\sin(\pi/n)\cos\beta
\]
by at most \(2^{10}nt^2\). Indeed on \(|\mathbb A_i|<a t\) the sign is correct, the point is in the ball, and a difference of indicator requires \(p\) within \(3t\) of an endpoint as in §6.1. Also \(|2n\sin(\pi/n)\cos\beta-2\pi|\le100/n^2\) by the Taylor bounds for sine and cosine. Including (Z19) and \(2\cdot1.2nt\cdot80\nu\) from the displaced widths gives
\[
      \left|\mathbb E\int N(H_{\rm ph},a)\,dk-4\pi at\right|
                       \le 2e^2 t,\qquad .4\le a\le .6 .         \tag{Z20}
\]

### 8.2. Removing the congruences to leading order

Use \(d_0=e^2/1000\). When testing a vector \(v\) in the low coordinates, we may require \(\|(\rho-1)v\|\le d_0\|v\|\) by excluding the right singular space of \((\rho-1)P\) above \(d_0\). The integrated rank per constraint is at most
\[
            8\pi(\tau^2+r)/d_0^2\le 2^{-40}e^2 t
\]
by the squared coefficient sum on the ball and (Z17). The same cost applies to this condition on any linear image of the trial subspace. We use at most four such conditions per direction.

First compare the mass count with \(N(S,1\pm24d_0)\), allowing the rank losses. For the upper bound take \(v\) in the normalized mass-conjugated window of (Z18), set \(v'\) equal to the mass-conjugated operator minus one applied to \(v\), and let \(z=\rho^{-1/2}v,\ z'=\rho^{-1/2}v'\). Then \(\|v'\|\le t\|v\|\), \(H z=\rho z'\) and both \(z,z'\) have residuals for \(H\) bounded by \(2t\) times their norms. Impose the constraint on \(P z,P z'\). By the complementary equation
\[
   \|(1-P)z\|\le(4t+2d_0)\|z\|\le3d_0\|z\|,\qquad
                    \|(\rho-1)z\|\le3d_0\|z\| ,
\]
also for \(z'\). Thus \(\|v\|/\|z\|\) and the analogous primed ratio on nonzero vectors lie in \(1\pm 3d_0\) by taking the mass norm. Eliminating the high components gives
\[
    \|S P z\|\le\|\rho z'\|+\|(1-P)\rho z'\|
            \le(1+9d_0)\|z'\|
            \le(1+24d_0)t\|P z\| .
\]
There is slack in the last bound for nonzero input. For the lower comparison take \(z_l\) in the \(S\) window at \(1-24d_0\), imposing the constraint on it and \(S z_l\). Extend to \(z\) with zero high residual. The high vector has norm at most \(2d_0\|z_l\|\), so \(\|\rho^{1/2} z\|\ge(1-2d_0)\|z_l\|\) using \(\|(\rho-1)z\|\le2d_0\|z_l\|\). The output norm \(\|\rho^{-1/2} S z_l\|\le (1+2d_0)\|S z_l\|\) follows from \(|x^{-1/2}-1|\le 2|x-1|\) on the mass range. This proves the stated comparison by the injective projections as in §6.

Use the unitary identification of the physical labels with low coordinates given by the chosen parallel directions (just the scalar identification for TM). Now \(W_{\rm ph}\) is positive self-adjoint, multiplication by \(D_0^{-1/2}\), \(D_0=|z|+d(p)\) using the **axial momentum** \(z\) again. Then \(.8\le D_0\le3\) and
\[
              |D_0-2|\le 2|E|+128/n^2
\]
by \(D_0-2=(|z|-d)+2(d-1)\), \(|p|\le8/n\). For a constrained \(v\), (Z4) in its Schur form before taking the absolute majorant gives \(\|(S-E)v\|\le2d_0\|v\|\). Indeed the compressed perturbation costs \(d_0\) and the high feedback at most \((1/2)\cdot2d_0\).

Take first the \(S\) window at \(1+24d_0\) and impose the constraints on \(v,Sv\). For either vector \(b\) the preceding estimate gives \(\|E b\|\le(2t+2d_0)\|b\|\). Conversely on the \(H_{\rm ph}\) window at \(.5-4e^2\) impose the constraints on \(W_{\rm ph}v,W_{\rm ph}H_{\rm ph}v\). For \(b=v,H_{\rm ph}v\) use the same estimate on \(W_{\rm ph} b\), with \(S W_{\rm ph} b=W_{\rm ph}^{-1} H_{\rm ph} b\), to get \(\|E b\|\le(3t+6d_0)\|b\|\) by commutation with the multiplier. In both cases
\[
     \|(D_0^{\pm1/2}-2^{\pm1/2})b\|
           \le\|(D_0-2)b\|\le(e^2/2)\|b\|
\]
by the scalar derivatives and \(n\ge20/e\). Thus sending \(v\) to \(W_{\rm ph}^{-1}v\) in the first comparison gives the unit-residual bound for \(H_{\rm ph}\)
\[
        \frac{1/\sqrt2+e^2/2}{\sqrt2-e^2/2}(1+24d_0)t
                                 <(.5+4e^2)t.
\]
In the other direction send \(v\) to \(W_{\rm ph}v\). The bound for \(S\) is
\[
         \frac{\sqrt2+e^2/2}{1/\sqrt2-e^2/2}(.5-4e^2)t
                                 <(1-24d_0)t .
\]
These prove the comparisons by projection. Apply (Z20) at \(.5\pm4e^2\) and include the four rank costs per direction. This proves (Z18).

## 9. Large finite samples and arbitrary nonperiodic coefficients

**Proved.** The state count also gives many approximate modes supported inside **any** sufficiently large square. Its side need only be a constant times the reciprocal of the desired spectral resolution, in wavelengths. The proof uses the upper count in two boundary strips and the lower count in the whole square. We also get the free asymptotic in finite squares with either Dirichlet or Neumann boundary conditions.

### 9.1. Statement in frequency and the first-order operator

Here take \(a=1\), use \(y=\sqrt{\lambda_0}x\) for any test energy \(\lambda_0>0\), and write \(\rho=\varepsilon\) in these coordinates. Assume only \(1\le\rho\le1+\delta,\ 0<\delta\le1/2\), measurable. Here \(t\) denotes a half-width in normalized **frequency** \(\sqrt{\lambda/\lambda_0}\) in this section. Let \(D=-\mathrm i\nabla\) be the column operator and put
\[
  T_{\rm TM}=D\rho^{-1/2},\qquad T_{\rm TE}=\rho^{-1/2}D,\qquad
  \mathcal B=\begin{pmatrix}0&T^*\\ T&0\end{pmatrix}
\]
for the respective \(T\). On the plane, or on a rectangle with periodic identification, use the maximal gradient domain for \(D\), and the domain of the product for \(T\). Thus \(T\) is closed, densely defined, and \(T^*\) is the reversed product of the adjoints on the product domain, as in NOTES.md §2. The same block argument gives self-adjointness. All norms here use ordinary area measure without cell normalization.

The positive spectral counts of \(\mathcal B\) are precisely those of \(T^*T\) in the squared intervals. Indeed on squaring, both blocks have these same counts away from zero by the sign argument in NOTES.md §2. And conjugation by the grading exchanges the negative and positive intervals. The same argument gives the spectral correspondence on the plane using projections, whether finite rank or not. The first block of the square is precisely the mass-conjugated TM or the usual TE operator.

For a square \(\Omega\) of side \(L\) in the \(y\) variables, write \(M(L,t)\) for the largest dimension of a subspace of domain vectors for \(\mathcal B\) compactly supported inside \(\Omega\) such that
\[
       \|(\mathcal B-1)u\|<t\|u\|\qquad (u\ne0)
\]
on the entire subspace. These vectors and residuals are independent of how the medium is continued beyond the square. Write \(N_D,N_N\) for the scalar counts on the square with Dirichlet or Neumann conditions, in the squared interval \(((1-t)^2,(1+t)^2)\). For TM these conditions refer to the original field before mass conjugation. Use the form domains \(H^1_0,H^1\) in the original fields, where \(H^1_0\) is the closure of compactly supported smooth functions in \(H^1\). Suppressing the medium and polarization, we have the following bounds.
\[
 \begin{gathered}
       2^{930}\delta^{4/3}\le t<2^{-120},\qquad Lt\ge2^{130}
       \quad\Longrightarrow\\
       2^{-22} L^2t\le M(L,t)\le \min(N_D,N_N)
                   \le\max(N_D,N_N)\le 2^{82}L^2t .              \tag{Z21}
 \end{gathered}
\]
Moreover as \(t\to0,\ t/\delta^{4/3}\to\infty,\ Lt\to\infty\), each count \(C\) in \(\{M(L,t),N_D,N_N\}\) satisfies, uniformly over all such samples,
\[
                             C\sim L^2t/\pi .                    \tag{Z22}
\]
Equivalently for the energy window \(1\pm w\) the Dirichlet and Neumann counts are asymptotic to \(L^2 w/(2\pi)\) in the analogous limit. Sandwich with the two symmetric frequency windows of half-widths \(\sqrt{1+w}-1\) and \(1-\sqrt{1-w}\). The number of test wavelengths along the side is \(L/(2\pi)\).

### 9.2. Periodic rectangles at fixed quasi-momentum

For a rectangle \(R\), periodize its restriction of \(\rho\), and let \(N_R(t)\) be the frequency count for periodic conditions, the single fiber at zero. It is finite. For example the scalar spectral windows in a bounded energy range give bounded \(H^1\) norm of the original fields for unit vectors, hence inject into a finite Fourier sum, since the Fourier square tail above radius \(R_0\) costs \(O(R_0^{-2})\) of the squared norm. For TM the original fields have \(L^2\) norm comparable to the norm of the conjugated vectors. The frequency count at quasi-momentum \(k\) is also finite. The operator \(\mathcal B(k)\) on periodic functions changes \(D\) to \(D+k\). Its domain is independent of \(k\), and the norm of the difference from \(\mathcal B(0)\) is at most \(|k|\) by the block formula. On a centered reciprocal cell \(|k|\le5/l\), where \(l\) is the shorter side of \(R\). Consequently \(N_R(t)\) lies between the averages of the fiber counts at \(t-5/l\) and \(t+5/l\) when these radii are positive and less than 1. This follows by the residual bound on each spectral subspace and injectivity of the projection onto the larger window.

Taking \(V=\rho-1,\ U=0\) in Theorem Z gives
\[
 \begin{split}
     2^{-20}|R|t\le N_R(t)\le 2^{80}|R|t\qquad
       &(2^{920}\delta^{4/3}\le t<2^{-110},\ lt\ge16),\\
     N_R(t)\sim |R|t/\pi\qquad
       &(t\to0,\ t/\delta^{4/3}\to\infty,\ lt\to\infty).         \tag{Z23}
 \end{split}
\]
Indeed the average is the integrated count times \(|R|/(2\pi)^2\). The square of a frequency window of half-width \(v<1/2\) contains the energy window of half-width \(v/2\) and lies in that of half-width \(3v\) about 1. Use (Z1) with its parameter \(t/2048\) for the lower comparison at frequency half-width \(t/2\) and \(2t\) for the upper at frequency half-width \(2t\). For the asymptotic use (Z18) at energy half-widths \(2v\pm v^2\), with \(v=t\pm5/l\). Condition (Z17) holds eventually for every fixed allowed \(e\), so we may take the relative error to zero.

### 9.3. Removing the boundary layers

For multiplication by a scalar Lipschitz cutoff \(\chi\), the domain is preserved and
\[
                     \|[\mathcal B,\chi]\|\le\|\nabla\chi\|_\infty .
\]
Indeed the lower off-diagonal commutator is multiplication by \(-\mathrm i\rho^{-1/2}\nabla\chi\), and the upper has the same norm by adjoints for real \(\chi\). This follows directly from the product rule on \(H^1\) and testing the adjoint equation. For the piecewise linear cutoffs used here the rule also follows by smoothing and dominated convergence of the gradients. Cutting to zero in a neighborhood of the edge allows transfer across that edge by zero extension, by the same distributional identities. This first-order calculation needs no derivative of the dielectric.

Fix \(0<\eta\le1/4\) and set \(b=16/(\eta t),\ v=16t/\eta\). Assume \(L\ge16b\) and that the first bound of (Z23) is applicable on the square at \((1-\eta)t\) and on the rectangles of sides \(8b,L\) at \(v\). Work first on the periodic square and take its subspace at half-width \((1-\eta)t\). A flat torus of side \(L\) has two seams where one of the coordinates is zero modulo \(L\). At each seam take a cutoff \(\chi_j\), \(j=1,2\), equal to 1 within distance \(2b\), zero from \(3b\) onwards and linear in between. Regard \(\chi_j u\) as periodic on the rectangle \(R_j\) of half-width \(4b\) across the seam and length \(L\) along it. Use the restriction of the square's periodized medium and identify opposite edges on this new rectangle. The cutoff vanishes near the edges across the short dimension. Impose orthogonality of \(\chi_j u\) to the frequency window at \(v\) of this rectangle. The two linear conditions together cost at most
\[
             2\cdot 2^{80}\cdot 8bL v=2^{92}L/\eta^2
\]
dimensions. By the spectral theorem and the commutator bound, on the remaining space
\[
             \|\chi_j u\|\le(t+1/b)\|u\|/v\le(\eta/8)\|u\| .
\]

Now take \(\psi\) the product of two cutoffs, one for each seam, zero within \(b\), one from \(2b\) onwards and linear in between. Then \(1-\psi\le\chi_1+\chi_2,\ \|\nabla\psi\|_\infty\le2/b\). Thus \(\|\psi u\|\ge(1-\eta/4)\|u\|\) and
\[
          \|(\mathcal B-1)\psi u\|\le ((1-\eta)t+2/b)\|u\|
                                     <t\|\psi u\|\qquad(u\ne0).
\]
These vectors are supported in the interior. In the other direction compactly supported vectors transfer back to the periodic square and project injectively to its frequency window. We have proved
\[
 N_\Omega((1-\eta)t)-2^{92}L/\eta^2
                      \le M(L,t)\le N_\Omega(t).                 \tag{Z24}
\]
In (Z21) take \(\eta=1/4\). Then \(v=64t\), all the applications of (Z23) are in range, and \(2^{96}L\le2^{-34}L^2t\). This proves the bounds for \(M\). For (Z22) keep \(\eta\) fixed first. The hypotheses here hold eventually and \(L/\eta^2=o(L^2t)\). Apply (Z23) on the square and send \(\eta\) to zero.

### 9.4. Boundary conditions and the whole plane

Extend the square by even reflection in both axes to the torus of side \(2L\) (use the corner as origin). The scalar operator for the reflected coefficient decomposes by the four parities, since the forms are invariant under both reflections. The even-even and odd-odd parts give exactly the Neumann and Dirichlet scalar problems, respectively, by restriction and normalization. To check the form domains, smooth functions up to the boundary are dense in \(H^1\) on this square. Indeed dilate a function from the center to a slightly larger square, then convolve on the original square with smooth mollifiers of smaller support than the margin. Dilation gives convergence in \(L^2\) for the function and each weak derivative by continuous approximation and the bounded change of area, while mollification gives convergence by continuity of translations. Even reflections of these smooth functions belong to \(H^1\) on the doubled torus by continuity across seams and integration by parts. The same is true for odd reflection of functions supported in the interior. Pass to the respective closures by the reflected norm identity. Conversely the odd-odd torus space is approximated in \(H^1\) by odd-odd Fourier polynomials. Their restrictions vanish on the boundary, hence belong to \(H^1_0\) by cutting off in a layer of thickness \(s\to0\). There the functions are \(O(s)\), so a cutoff gradient \(O(1/s)\) still gives vanishing \(L^2\) error. The scalar mass factors preserve the parity decompositions. These facts identify the two forms.

For the block operator reflect vectors by the same spatial reflection acting also on their two components, so that \(T\) intertwines the scalar and vector actions by the gradient rule. Thus the positive frequency count in each parity equals the corresponding scalar count by §9.1. Extend any interior trial space for \(M\) with each of the four parity choices, multiplying the reflected copies by the prescribed signs. Norms of inputs and residuals both double, by disjoint supports. Injective projection therefore gives at least \(M\) states in each parity. Their sum is the periodic count on the doubled square, at most \(2^{82}L^2t\) in (Z21) and asymptotic to \(4L^2t/\pi\) in (Z22) by (Z23). This proves both assertions, using subtraction of the other three lower bounds for the asymptotic upper bound.

Finally let \(\varepsilon\) be arbitrary measurable on the **plane** in the same range. For \(t=2^{930}\delta^{4/3}<2^{-120}\), take any square satisfying (Z21) in normalized coordinates. The compactly supported approximate modes give spectrum for \(\mathcal B\) within \(t\) of 1, hence physical spectral distance at most \(3t\lambda_0\) at **every** \(\lambda_0>0\). Applying this at gap midpoints and using \(w<2\) for the remaining contrasts gives, without periodicity,
\[
               w\le 2^{1052}\delta^{4/3}
\]
for either spectrum and their union. The periodic examples prove sharpness of the exponent in this larger class. They also show why the interior mode lower bound cannot persist for arbitrarily fine resolutions below the critical scale, even on squares of unbounded side. A gap containing the squared frequency window excludes any such mode by the spectral theorem.

### 9.5. Variation required in every square

There is also a local version of the mixed-moment obstruction. Suppose a gap of either polarization or their union has midpoint \(\lambda_0\) and relative width \(w\). The medium on the plane need not be periodic. Let \(\Omega\) be **any** square of side at least \(2^{290}/w\) in midgap wavelengths. For any \(a\in[1,3/2]\) and decomposition as in §1 on this square alone we have
\[
  \langle |U|\rangle_\Omega+\langle V^2\rangle_\Omega^{2/3}
                                    > 2^{-1200}w .                \tag{Z25}
\]
In particular, taking \(a\) to be the local mean, the root-mean-square variation of \(\varepsilon/a\) on each such square is \(>2^{-900}w^{3/4}\). This power is sharp along the examples in NOTES.md since the variation there is at most \(\delta\). For a binary medium with values \(1,1+\delta\), the **local** minority fraction satisfies
\[
 p_\Omega>\max\left(2^{-1200}w/\delta,\,
                             2^{-1800}w^{3/2}/\delta^2\right).
\]
Use also the local majority value for \(a\), taking \(V=0\), and for the second bound use the local variance formula of variance.md.

To prove (Z25), suppose its left side is at most \(2^{-1200}w\). Work with \(y=\sqrt{a\lambda_0}x,\ \rho=\varepsilon/a\), so the side \(L\) obeys \(Lw\ge2^{290}\). In (Z23)'s first bound we may use the quantity \(r+\tau^{4/3}\) from the particular rectangle in place of \(\delta^{4/3}\). Indeed periodize all three functions from that rectangle and use (Z1) exactly as in §9.2. The tilt now costs at most \(8/l\) since \(\rho^{-1/2}\le\sqrt{3/2}\), still at most half the window size. For the same reason the cutoff commutator costs at most twice the gradient norm.

In §9.3 take
\[
                 t=2^{-128}w,\quad b=2^{-130}L,\quad
                   v=64t,\quad \eta=1/4.
\]
The two rectangles there have area fraction \(2^{-127}\), so their individual \(r+\tau^{4/3}\) are at most \(2^{127}\) times the square's value by positivity of the two integrands. Thus (Z23)'s first estimate applies on the square at \(3t/4\) and on the two rectangles at \(v\), since \(bt\ge2^{32}\) and \(2^{920+127-1200}w<v<2^{-110}\). Removing their two spectral windows costs at most \(2^{80}\cdot16bLv=2^{-40}L^2t\), less than the available \(2^{-20}L^2(3t/4)\). On the remaining space the strip norm ratios are at most \((t+2/b)/v<1/32\). The interior cutoff therefore retains at least \(15/16\) of the norm and gives residual at most \((3t/4+4/b)\|u\|<.9t\|u\|\). As in §9.4 there is physical spectrum within \(3t\lambda_0\) of the midpoint, contradicting \(3t<w/2\). This proves (Z25).

## 10. Numerical checks and failed comparisons

**Numerical.** [dilute.py](scripts/dilute.py) tests the sparse form bound and factorization, the singular counts and both rank directions, exact integration of (Z14) on intervals between poles and perturbed eigenvalues, the regularization bound, sector geometry, Jacobian integral and sums over widths ([output](output/dilute.txt)). In an initial test the angular estimate without the axial-sign hypothesis failed, with a squared error about \(.25\) at an attempted bound of \(.12\). This is why §4.3 separates the wrong sign, where the free weight is small even at zero radial energy. [local_count.py](scripts/local_count.py) tests the sector slopes, physical subspaces, resolvent comparison and parameter powers for (Z18) ([output](output/local_count.txt)). See also the time comparisons of [variance.md](variance.md) and the projection tests in [strip.md](strip.md).

**Numerical.** [finite_sample.py](scripts/finite_sample.py) tests the factorization, changes of quasi-momentum, cutoff and strip restrictions, powers in the boundary loss, the local moment bounds and the four reflection counts ([output](output/finite_sample.txt)). The strip check uses the positive axial branch at zero transverse momentum in a constant medium. I corrected a factor of two in a test Fourier transform of the trapezoid by comparing it with the convolution of intervals of lengths \(5b\) and \(b\), and included a separate quadrature check. The proof only uses the slope of the cutoff.

**Unsuccessful approach.** Taking absolute values of the denominators in (Z14) before integrating does not give this estimate. Already a scalar pole gives an unbounded integral near the pole, or a logarithm with a small imaginary part retained. The dimension estimate instead uses the signed inverse for the main term and integrates absolute values only for its replacement errors.

