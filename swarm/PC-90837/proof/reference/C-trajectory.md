# C. Uniform admission and matching at different depths

**Proved.** This is the ordinary-axis argument of [C3, (12.12)–(12.17), Proposition 12.3, Lemma 12.4 and Proposition 13.3] for the estimates A–B. In particular the two precise terminal parameters in the comparison agree exactly.

Put
\[
 \vartheta_j=H_j+\frac1{2\pi}\log(H_j/H),\qquad
 R_{\rm off}>4(\gamma+1),\qquad
 R_+>R_{\rm off}+2\sum_{h\ge0}|\alpha_h+\gamma|+2 .
                                                               \tag{C.1}
\]
The radii are fixed before \(H\) is increased. On an ordinary trajectory of depth \(N\ge1\) starting at \(b_N=\vartheta_N+s\) with \(|s|\le R_+\), all steps of A are strictly admitted once \(H\) is sufficiently large, and
\[
 b_j=\vartheta_j+O_{L,R_+}(1),\qquad
 b_0=H+s+\sum_{h<N}(\alpha_h+\gamma)+o_H(1).                  \tag{C.2}
\]
The bounds are uniform over \(N,s\) and all admitted periods. To prove this let \(D_j=b_j-\vartheta_j\). Since
\[
 \vartheta_j-\vartheta_{j-1}
     =\gamma+\frac{\gamma}{2\pi H_j}+O_L(H_j^{-2}),
\]
(A.2), (B.1) give on every step with admitted input
\[
 |D_{j-1}-D_j-(\alpha_{N-j}+\gamma)|
 \le C_L\big[H_j^{-5/4}+\theta^{N-j}/H_j+
               H_j^{-2}(1+\log(H_j/H)+|D_j|)\big].
\]
The first two terms sum to \(O_L(H^{-1/4}+H^{-1})\) by integral comparison and geometric summation. The last sum is \(\le C_L(1+\max|D_j|)/H\), since \(\int_1^\infty (1+\log x)x^{-2}\,dx<\infty\). The initial parameter lies strictly in band since \((1+\log(H_j/H))/H_j\) is uniformly \(O(H^{-1})\). Sum to a possible first exit, including its output in the maximum. Absorbing the term \(C_L\max |D_j|/H\) bounds that maximum uniformly. Every such output is thus strictly in band, excluding an exit. Summing to \(j=0\) gives (C.2). In particular \(|b_{j-1}-b_j|\le C_L\) after fixing the radii.

For each fixed depth all \(b_j\) are continuous in \(s\) by A. A terminal value for any depth \(N\) and \(|s|\le R_{\rm off}\) can be attained at every other depth \(K\ge1\) using some \(|s_K|\le R_+\). Indeed the values at \(-R_+,R_+\) in (C.2) bracket it strictly, so continuity suffices. This conclusion concerns the bulk parameters and does not require matching on one chosen torus before considering the other.

Consider two admitted ordinary runs of depths \(N\ge K\) with common terminal \(b_0\), on the same final square. Use \(u_j\) from (A.3) and \(\lambda_j\) for the difference of precise couplings at layer \(j\), \(0\le j\le K\). The free histories share at least the last \(K-j\) steps, so for any sufficiently small fixed \(\upsilon>0\) we can take
\[
                 \max(q,r_0)<\rho<L^{-2+\upsilon}
\]
with \(r_0=C/L^2\) the free contraction. Set
\(e_*=\sup_{j\ge1} C_L(1+\log H_j)^C/H_j=o_H(1)\),
\(a_*=(1-e_*)^{-1}\). Inequalities (A.3) imply
\[
 \begin{split}
 u_{j-1}&\le q u_j+e_*|\lambda_j|+F_K \rho^{K-j},\\
 |\lambda_j|&\le a_*|\lambda_{j-1}|+a_* C_L u_j+
                                          a_* F_K\rho^{K-j},
 \end{split}
\]
where \(F_K=C_H(1+K)^C\) suffices since \(H_j\le H+\gamma K\). Here and below \(C_H\) allows dependence on the earlier fixed parameters as well. Let \(U,W\) be the maxima of \(u_j/\rho^{K-j}\), \(|\lambda_j|/\rho^{K-j}\) respectively. Iterating the first inequality from \(u_K\), and the second from \(\lambda_0=0\), gives
\[
 U\le u_K+(e_*W+F_K)/(\rho-q),\qquad
 W\le a_*(C_L U+F_K)/(1-a_*\rho).
\]
Choose \(H\) so large that \(a_*\rho<1\) and substitution of the second bound into the first costs less than \(U/2\) on its right. The individual caps bound \(u_K\) even though the starting histories there may be completely different. Consequently \(u_0\le C_H(1+K)^C\rho^K\). The polynomial is absorbed by the slack between \(\rho\) and \(L^{-2+\upsilon}\).

On a common terminal torus of volume \(v_0\) with normalized area measure write the two densities with bulk constants removed as \(e^{X_i}\Xi_i\), \(i=1,2\). With \(\varepsilon_K=L^{-(2-\upsilon)K}\) we have
\[
 \|X_1-X_2\|_\infty\le C_H v_0\varepsilon_K,\qquad
 \sup_x\sum_{\ell:x\in P_\ell}e^{A s_\ell}
                      \|k_{1,\ell}-k_{2,\ell}\|_\infty
               \le C_H\varepsilon_K .                         \tag{C.3}
\]
The direct kinetic term agrees, the truncated kernel discrepancy is \(O_L(r_0^K)\) in row sums, and the masks and cutoffs are common. The other estimates follow by summing the coefficient norms, the regular graph bounds at the anchors, and the gas discrepancy norm. These are common-list estimates as in IV, with the same choices of geometry for the last \(K\) observations, and union with zero weights whenever the two previous histories use different old lists. The terminal volume may be large, so an absolute bound on the difference of the two integrals would not suffice. Section D gives the relative version for these positive base laws.
