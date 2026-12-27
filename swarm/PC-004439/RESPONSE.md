# Local memory on every finite matrix algebra

**Proved.** In both Theorem B of BOOTSTRAP and Theorem J of INDEPENDENT there is a further almost sure conclusion. For **every** strictly local observable \(O\ne0\), simultaneously,
\[
  \lim_{N\to\infty}\frac1N\sum_{t=0}^{N-1}
           \tau\!\left(O^*\alpha^t(O)\right)
                         =\|E(O)\|_{2,\tau}^2>0 .                 \tag{Y1}
\]
Here \(E\) is (B2) and the dynamics and trace are on the infinite chain. Equivalently the memory form is positive definite on every fixed finite matrix algebra. In particular this includes observables of zero trace. No strictly local nonscalar operator commutes with the invariant algebra. We also give a simpler, separate exclusion of strictly local fixed observables for the original kicked chain in §5.

The idea is to study the response of the entire averaging map on a possible rank stratum. Only first derivatives are needed. We cannot just approximate the map itself by its finite-volume versions, since injectivity need not pass to a limit. We will show that the dimensionality of a finite image would be incompatible with the responses of any member of its kernel.

## 1. Finite-volume response — **proved**

Let \(\Pi_U\) mean finite-dimensional time averaging for conjugation by \(U\). At simple spectrum put
\[
   R_U(A,O)=\left.\frac{d}{ds}
                     \Pi_{\exp(-is A)U}(O)\right|_{s=0}
\]
for \(A\) Hermitian. This is real linear in \(A\) and complex linear in \(O\). If the dimension is \(D\) and \(0<\xi\le1\) is a lower bound on the chord spacings, for \(\|A\|,\|O\|\le1\) and \(|s|\le\xi/8\),
\[
 \begin{split}
        \|R_U(A,O)\|&\le16D/\xi,\\
  \|\Pi_{\exp(-is A)U}(O)-\Pi_U(O)-sR_U(A,O)\|
                                          &\le 500 D s^2/\xi^2.   \tag{Y2}
 \end{split}
\]
Indeed write the averaging map as \(\sum_i P_i O P_i\) in rank-one projections. Integrate each resolvent on the fixed circle of radius \(\xi/2\) about the original eigenvalue. Along the indicated path the resolvent has norm at most \(3/\xi\), by normality and the bound on eigenvalue movement, and the circle continues to contain exactly one level. Differentiating once and twice bounds the first and second derivatives of the projection by \(5/\xi,32/\xi^2\) respectively, using \(\xi\le1\) and the two derivatives of the unitary of norm at most one. Differentiation of the finite sum and Taylor's formula give (Y2). This also proves the linearity and that only the tangent of the unitary path matters at first order.

In particular for any Hermitian \(X\), a path with tangent generated on the left by \(X-U X U^*\) is \(e^{-isX}U e^{isX}\). Conjugating the finite averaging map gives the identity
\[
       R_U(X-U X U^*,O)=-i[X,\Pi_U(O)]+i\Pi_U([X,O]).              \tag{Y3}
\]

## 2. A comparison of the responses — **proved**

Use \(D_r=[-r,r]\), \(r\) dyadic, and \(U_r\) the physical periods of the respective theorem. Write \(\Pi_r=\Pi_{U_r}\), \(R_r=R_{U_r}\), and
\[
                         L=\frac{T}{10^4 K}.
\]
On the full measure event of BOOTSTRAP §8.1 take \(r\) sufficiently large after its random onset. Thus \(D_r,D_{2r}\) have spacings at least \(\xi_r=\gamma^{p(4r+1)}\), their localization and coverage estimates hold, and the norm difference of the two orbits for each contraction supported in \([-r/10,r/10]\) is at most \(e^{-10 L r}\) up to \(N_r=\lceil e^{Lr}\rceil\). The last bound was proved before (B30) uniformly on this unit ball. By the same proof and the constants of INTERVALS §4.4 we have, for sufficiently large \(T\),
\[
                    500\cdot 2^{4r+1}\xi_r^{-2}
                                              \le e^{L r/1000}.    \tag{Y4}
\]
In fact \(10p/(1/(10^4K))\le 10/(64K^2)\) from \(s_*<1/(32K)\); the dimension cost has coefficient \(5\log 2/T\) after factoring out \(T\). We increase the smallness requirement on \(\gamma\) throughout this appendix.

For any two contractions \(A=A^*,O\) supported in \([-r/10,r/10]\),
\[
                  \|R_r(A,O)-R_{2r}(A,O)\|\le e^{-L r/10}.        \tag{Y5}
\]
To prove this set \(s=e^{-L r/8}\), which is at most \(\xi_r/8\). For the periods with \(e^{-is A}\) inserted on the left in both volumes, the norm comparison of the orbits of \(O\) through \(N_r\) is at most \((1+2N_r)e^{-10 L r}\), by (D6) of PROPAGATION applied also to the unperturbed orbit of the insertion. Both new spacings are at least \(\xi_r/2\). Thus at \(N_r\) both means are within \(4\cdot 2^{4r+1}/(N_r\xi_r)\) of their own infinite means. The perturbed infinite means therefore differ by at most \(e^{-Lr/4}\); this holds also for the unperturbed ones. Use the difference quotient with (Y2), (Y4). The bound is \(2 e^{-Lr/4}/s+2s e^{Lr/1000}\le e^{-L r/10}\) eventually. This proof does not assume any gap hypothesis for perturbed parameters.

We record what is needed for generators with tails. If \(A_r=A_r^*\) are uniformly bounded and for all sufficiently large dyadic \(r\) there is a common \(B_r=B_r^*\) supported within \([-r/10,r/10]\) such that
\[
             \|A_r-B_r\|+\|A_{2r}-B_r\|\le C e^{-2 L r},           \tag{Y6}
\]
then for a fixed local \(O\) the responses \(R_r(A_r,O)\) have a limit \(R((A_r),O)\). The norm difference from that limit at large \(r\) is at most \(C' e^{-L r/10}\), by (Y2), (Y4), (Y5) and summing successive differences. The constant can use common bounds for \(C,\sup_r\|A_r\|,\|O\|\). The assertion for a sequence only required from some onset uses just radii beyond that onset. This permits the following applications.
* For any one pulse coordinate \(y\) of (B6) or (J1), let \(A_{y,r}\) be its left generator in \(D_r\) once present. Equation (Y6) holds by the one-period proof of BOOTSTRAP §5.1. For example for \(r\) so large that the fixed support lies in \([-r/100,r/100]\), truncate the suffix action at distance \(\lfloor r/30\rfloor\). The interval estimate with weight \(e^{T|J\setminus I|}\) bounds this error by \(C e^{-T\lfloor r/30\rfloor}\). Compare the two suffixes by the relative unitaries at the cuts, localized at distance \(\lfloor r/10\rfloor\) as before (B30). They commute with the central approximant. These costs are smaller than the bound in (Y6).
* For \(A_r^X=X-U_r X U_r^*\) with fixed local Hermitian \(X\), the same proof gives (Y6) and by (Y3)
\[
             R((A_r^X),O)=-i[X,E(O)]+i E([X,O]).                 \tag{Y7}
\]
  Here one first accounts for the nearest-neighbor and on-site layers which enlarge support by at most one.
* Let \(q\) be a large dyadic radius, \(A_q^X\) as just defined and \(S_{q,r}\) the common suffix of a complete spanning list on \(D_q\) in \(D_r\), \(r\ge q\). In Theorem B use its second list, and in Theorem J use the standalone \(F(2q+1)\). Define
\[
                        B_{q,r}=S_{q,r} A_q^X S_{q,r}^* .
\]
  Uniformly for \(r\ge128q\), (Y6) holds for this sequence in \(r\) with the same truncation proof as for a pulse coordinate. The initial support \(D_q\) is then within \([-r/100,r/100]\), and the weighted endpoint estimate is independent of the initial length. At \(r=128q\) we have
\[
                     \|B_{q,r}-A_r^X\|\le C_X e^{-T q/100}.       \tag{Y8}
\]
  For the suffix use (B8) or (J2), with length \(2q+1\). For \(U_q X U_q^*\) compared with \(U_r X U_r^*\), use the cut insertion estimates at the ends of \(D_q\), as in (Y6) with \(q\) in place of \(r\). The outside may have arbitrary length since the estimate for each boundary is local, with constants independent of the outside length. The two suffixes acting in the comparison satisfy the same estimates. By (Y4), (Y8) and the uniform summed bounds following (Y6),
\[
                    \lim_{q\to\infty} R((B_{q,r})_r,O)
                                              = R((A_r^X),O).     \tag{Y9}
\]
  Indeed \(128 L/1000<T/100\).

For each fixed \(q\) with a spanning list, (B8) or (J3) implies \(B_{q,r}\) is a real linear combination of \(1\) and the \(A_{y,r}\)'s for the slots of that list, with coefficients common to every \(r\ge q\). Reality follows from the real Hermitian spanning proof, or by taking Hermitian parts. In Theorem J this holds for all sufficiently large \(q\) almost surely by the summable failures in (J3). For the constant generator the response is zero. We can take \(r\to\infty\) at fixed \(q\) in the linear combination, irrespective of the coefficient cost. Equation (Y9) implies that the right side of (Y7) belongs to the closed real span of the individual pulse responses for \(O\). No quantitative condition uniform in \(q\) on the inverse differential of a finite region is needed for this last passage.

## 3. A rank argument on the disorder space — **proved**

Fix a finite interval \(I\). Regard \(E\) on its finite matrix algebra \(\mathcal A_I\) as a linear map to the norm closure of local observables. Put
\[
                 K_I=\ker(E|_{\mathcal A_I}),\qquad
                 V_I=E(\mathcal A_I).
\]
We use the fact that for almost every sample and each pulse coordinate \(y\),
\[
              R((A_{y,r}),O)\in V_I\qquad(O\in K_I).              \tag{Y10}
\]

For details, split the full-measure set into countably many measurable pieces with a common onset for all the dyadic gap and propagation bounds in §2, and constant rank for \(E|_{\mathcal A_I}\). The rank is measurable by testing linear independence of subsets of a fixed basis's images, for instance by their tracial Gram determinants. The trace is faithful, also seen by taking conditional expectations onto larger and larger local algebras. These converge to the identity in norm by contractivity and local density. We may require the estimates following (B30) on the pieces uniformly for each norm-one observable on \(\mathcal A_I\), enlarging the onset for \(I\). The construction and (B30) hold with this uniformity. As in §3.2 of BOOTSTRAP, on almost every coordinate section almost every sample in each piece is an accumulation point of that same piece. Take a countable intersection over the pulse coordinates.

Take such a sample and any sequence of nonzero displacements \(h\to0\) in the coordinate remaining on the piece. Let \(E_h\) be its map. Then in operator norm on maps from \(\mathcal A_I\),
\[
           (E_h-E)/h\ \longrightarrow\ R((A_{y,r}),\,\cdot\,).     \tag{Y11}
\]
Indeed choose \(r\) the first dyadic radius with \(L r\ge 10\log(1/|h|)\), so \(L r<20\log(1/|h|)\). In both samples the error of replacing \(E\) or \(E_h\) by its finite mean is at most \(C e^{-L r/4}\) by summing (B30), which is \(o(|h|)\). In finite volume the change is the exact left rotation by \(h A_{y,r}\). Now \(|h|\le\xi_r/8\) eventually by (Y4), and the divided Taylor error is bounded by \(e^{L r/1000}|h|\to0\). Use (Y6) for the generator and finite dimensionality of the domain. This proves (Y11) even though the whole coordinate segment need not stay on the piece.

Choose a basis of \(V_I\) from the images of some fixed local matrices. The same matrices have independent images under \(E_h\) along the sequence for small \(h\), by norm convergence. Those images span the new image because the rank is unchanged. If \(O\in K_I\), the vector \(E_h(O)/h\) is in that image and remains bounded by (Y11). Its coefficients in this moving basis remain bounded since the basis converges to a linearly independent list, by compactness of the coefficient unit sphere. Every limit therefore belongs to \(V_I\), proving (Y10). The reasoning is simultaneous for all kernel vectors at the chosen sample.

## 4. Completing the proof — **proved**

By (Y7), (Y9), (Y10) and closedness of \(V_I\),
\[
                 E([X,O])\in V_I\qquad(O\in K_I)                 \tag{Y12}
\]
for every local Hermitian \(X\). By complex linearity and continuity it holds for all quasi-local \(X\).

By (B2) write \(Y=\mathcal W^{-1}(O)\) and take \(O\in K_I\) nonzero for a contradiction. Then \(\mathcal D(Y)=0\). The image of \(X\mapsto\mathcal D([X,Y])\) is infinite dimensional, as we now verify. View the diagonal algebra as continuous functions on the space of all sign configurations, by completion of cylinder functions in sup norm. For some nonempty finite set \(F\), the continuous function
\[
                     y_F=\mathcal D(Y X_F),\qquad
                       X_F=\prod_{x\in F}X_x ,
\]
is nonzero: otherwise all tracial Pauli coefficients would vanish (use \(\mathcal D(Y)=0\) for the empty set), contradicting density and faithfulness. Here \(X_x\) are the original Pauli flips. For a diagonal continuous function \(f\),
\[
          \mathcal D([f X_F,Y])(s)
                         =f(s)y_F(s^F)-y_F(s)f(s^F).              \tag{Y13}
\]
This is matrix multiplication on local approximants and extends by continuity. Choose a cylinder \(C\) on which \(|y_F(s^F)|\) is bounded below and \(C\) is disjoint from \(C^F\), by fixing also a sign on \(F\). For any \(f\) supported in \(C\) the restriction of (Y13) there is \(f(s)y_F(s^F)\). Such functions form an infinite-dimensional space since there are infinitely many unconstrained sites. Thus (Y12) after conjugation by \(\mathcal W^{-1}\) is impossible. We have \(K_I=0\), simultaneously on all finite intervals.

This proves (Y1) by the orthogonal projection formula of NOTES §1. If a nonscalar strictly local operator commuted with the invariant algebra, it would be in that algebra by (B2): a matrix commuting with every \(Z_x\) has only its diagonal Pauli coefficients. Its commutator with some strictly local matrix on the same interval is nonzero and has zero \(E\) by the diagonal bimodule property of \(\mathcal D\). This contradicts (Y1).

## 5. The two-layer model — **proved**

In the original two-layer model there is a different elementary obstruction to *strictly* local integrals. Assume
\(\sin(2g_x)\ne0,\ \sin(2J_x)\ne0\) at every site and edge on the infinite line, including almost surely in the continuous example of Theorem P with uniform \(0<g<1\). If \(O\) supported in \([a,b]\) commutes with the step, the kick conjugation of \(O\) must equal a diagonal-layer conjugation of \(O\) (with the respective inverse convention). The former has no support beyond the endpoints. Conjugation by the left crossing bond splits \(O\) into its parts commuting and anticommuting with \(Z_a\); the latter creates a term with \(Z_{a-1}\) having coefficient an isometric multiple of that part times \(\sin(2J_{a-1})\). All other relevant diagonal gates can be applied afterward and cannot remove that exterior Pauli. Thus \(O\) commutes with \(Z_a\). The diagonal conjugate then does too, and hence so does the kick conjugate. This forces \(O\) to commute with a second axis \(Z_a\cos(2g_a)\pm Y_a\sin(2g_a)\), so it is the identity on \(a\) tensored with an operator on the remaining interval. Repeating proves scalarity.

For this model (Y1) on the **whole** local algebra would be false. For instance \(O=Z_j-\alpha(Z_j)\ne0\) is strictly local and its means vanish by telescoping. RANK gives a positive-definite result on specific subspaces. The support statement here is about exact compact support and is compatible with quasi-local integrals in all these results.

**Numerical.** verify_response.py tests the finite projection derivatives, comparison factors, the conjugation identity, a constant-rank example and finite cylinder subspaces of increasing dimension. verify_boundary.py tests the last endpoint identities and the telescoping obstruction. The infinite-dimensional rank contradiction uses no finite-size extrapolation.
