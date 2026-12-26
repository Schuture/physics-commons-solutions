# E. A fixed square with a small doubling defect

**Proved using the preliminary bound (E.1).** The following is the square specialization of the argument of [C3, Lemma 13.4]. All constants from A–D are independent of the periods and the depth. In particular the integer chosen here will not depend on the spin.

The preliminary input for a homogeneous nearest-neighbor classical square, in the notation of B, is the existence of constants \(\eta,c,C>0\), \(a<\infty\), such that, for all sufficiently large \(b\), with \(X(b)=C\exp((4\pi-\eta)b)\) and even \(n\ge C X(b)\),
\[
       4\log Z_b(n)-\log Z_b(2n)
          \le C(1+b+n)^a \exp[-c n/X(b)] .                   \tag{E.1}
\]
This is [C3, Proposition 2.1(ii), (2.1), (2.3)]. We include a proof for this case in F–G. Only the upper bound is needed for this step. The lower bound zero follows by the two positive transfer operators of the square model, or by the power-sum argument in XII using the real symmetric row kernel
\(\exp(b\sum_i q_i\cdot q'_i+\frac b2\sum_i(q_i\cdot q_{i+1}+q'_i\cdot q'_{i+1}))\).
For example, approximate product area by finite discrete quadratures with positive weights and use both even periods. The finite sums obey the inequalities and converge by continuity.

Choose \(0<z_0<\min(1,\eta/(2\pi))\) and \(0<\upsilon<2z_0\) sufficiently small. Use this slack in A and C. All lower size requirements in D and all the admissibility conditions of IV can now be fixed. For each \(K\) choose a terminal side \(m_K\), divisible by \(2B_T\) and any additional fixed requested integer, satisfying the lower bounds and
\[
                        \log_L m_K=(1-z_0)K+O(1).
\]
For instance multiply a rounded dyadic power by an appropriate fixed multiple. For \(N\ge K\) and \(|s|\le R_{\rm off}\) use C to choose a second run of depth \(K\) with the same terminal coupling. Its bare coupling \(b^{\rm short}=\vartheta_K+s_K\) is \(H+\gamma K+O_H(\log(2+K))\). Thus, uniformly in these choices,
\[
 X(b^{\rm short})\le C_H(1+K)^C L^{(2-\eta/(2\pi))K},\qquad
                  m_K L^K=L^{(2-z_0)K+O(1)} .
\]
The ratio of the latter to the former grows exponentially in \(K\). The right side of (E.1) tends to zero even with its polynomial factor.

Compare the two runs on terminal sides \(m_K,2m_K\). By (C.3), (D.1) the two log integrals on each side with their bulk scalars removed differ by at most \(C_H m_K^2\varepsilon_K\), tending to zero since
\[
                m_K^2\varepsilon_K=L^{(\upsilon-2z_0)K+O(1)} .
\]
For each run separately the bulk scalars cancel exactly in the doubling test. Thus for any prescribed positive tolerance one sufficiently large \(K=K_0\) works for all \(N\ge K_0\) and all \(|s|\le R_{\rm off}\). Take the tolerance \(2^{-10}\) and \(m=m_{K_0}\). We have proved (XI.2), using (C.1) in (XI.1), with arbitrary additional fixed divisibility and lower bounds on \(m\).
